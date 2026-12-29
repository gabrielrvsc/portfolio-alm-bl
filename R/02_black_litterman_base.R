# ==============================================================================
# 02_black_litterman_base.R
# Modulo Black-Litterman Purista em USD Real (Sem ALM):
# - Equilibrio global CAPM ponderado por Market Cap oficial em USD (Pi = delta*Sigma*w_m)
# - Calibracao de Omega via Idzorek (principal, confiancas c_k) e He-Litterman
# - Posterior bayesiano de retornos (mu_BL) e covariancia preditiva (Sigma_BL)
# - Otimizacao analitica irrestrita (Lagrange) e restrita Long-Only via quadprog
# - Tres estudos didaticos de sensibilidade (Q_2, confianca/incerteza c_2, delta)
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(quadprog)
})

source("R/00_utils.R")

#' Calcula retornos de equilibrio de mercado (em excesso ao rf_real_usd).
#' Pi = delta * Sigma * w_m
compute_equilibrium_returns <- function(Sigma, w_m, delta) {
  Sigma <- validate_psd_matrix(Sigma, "Sigma")
  w_m <- as.numeric(w_m)
  validate_weights_sum(w_m, "w_m")
  pi_vec <- as.numeric(delta * (Sigma %*% w_m))
  names(pi_vec) <- colnames(Sigma)
  pi_vec
}

#' Calcula matriz diagonal Omega pelo metodo He-Litterman:
#' Omega = diag(diag(P %*% (tau * Sigma) %*% t(P)))
compute_omega_he_litterman <- function(P, Sigma, tau) {
  if (nrow(P) == 0L) return(matrix(0, nrow = 0L, ncol = 0L))
  mat <- P %*% (tau * Sigma) %*% t(P)
  d <- diag(mat)
  if (any(d <= 0)) stop("Variancia de view nao positiva ao montar Omega (He-Litterman).")
  Omega <- diag(d, nrow = length(d), ncol = length(d))
  dimnames(Omega) <- list(rownames(P), rownames(P))
  Omega
}

#' Calcula matriz diagonal Omega pelo metodo de Idzorek (2005) dado vetor de
#' confiancas c_k in (0, 1). Para c_k = 0.5, coincide com He-Litterman.
#' omega_k = ((1 - c_k) / c_k) * tau * (p_k * Sigma * p_k^T)
compute_omega_idzorek <- function(P, Sigma, tau, confidences) {
  if (nrow(P) == 0L) return(matrix(0, nrow = 0L, ncol = 0L))
  c_clamped <- pmin(pmax(as.numeric(confidences), 1e-4), 1 - 1e-4)
  view_var <- diag(P %*% (tau * Sigma) %*% t(P))
  d <- ((1 - c_clamped) / c_clamped) * view_var
  Omega <- diag(d, nrow = length(d), ncol = length(d))
  dimnames(Omega) <- list(rownames(P), rownames(P))
  Omega
}

#' Atualiza o prior de equilibrio com as views pelo modelo Black-Litterman.
#' Verifica a equivalencia exata entre a forma de precisao e a forma de Kalman/Woodbury.
compute_bl_posterior <- function(Pi, Sigma, P, Q, Omega, tau) {
  Sigma <- validate_psd_matrix(Sigma, "Sigma")
  asset_names <- colnames(Sigma)
  Pi <- as.numeric(Pi)

  if (nrow(P) == 0L) {
    names(Pi) <- asset_names
    return(list(
      mu_bl                     = Pi,
      Sigma_bl                  = validate_psd_matrix(Sigma * (1 + tau), "Sigma_BL"),
      M                         = tau * Sigma,
      max_diff_prec_vs_woodbury = 0
    ))
  }

  tau_Sigma <- tau * Sigma
  tau_Sigma_inv <- solve(tau_Sigma)
  Omega_inv <- solve(Omega)

  # 1. Forma de precisao (Theil / Bayesiano direto)
  M <- solve(tau_Sigma_inv + t(P) %*% Omega_inv %*% P)
  M <- 0.5 * (M + t(M))
  mu_prec <- as.numeric(M %*% (tau_Sigma_inv %*% Pi + t(P) %*% Omega_inv %*% Q))

  # 2. Forma de Kalman / Woodbury (equivalente algebrico exato)
  middle <- tau * P %*% Sigma %*% t(P) + Omega
  Q_diff <- Q - as.numeric(P %*% Pi)
  mu_wood <- as.numeric(Pi + tau_Sigma %*% t(P) %*% solve(middle, Q_diff))

  max_diff <- max(abs(mu_prec - mu_wood))
  if (max_diff > 1e-10) {
    stop(sprintf("Divergencia numerica entre formas BL (max_diff = %.3e).", max_diff))
  }

  names(mu_prec) <- asset_names
  Sigma_bl <- validate_psd_matrix(Sigma + M, "Sigma_BL")

  list(
    mu_bl                     = mu_prec,
    Sigma_bl                  = Sigma_bl,
    M                         = M,
    max_diff_prec_vs_woodbury = max_diff
  )
}

#' Solucao analitica media-variancia irrestrita (com ou sem restricao 1'w = 1).
solve_bl_unconstrained <- function(mu, Sigma, delta, budget_constraint = TRUE) {
  Sigma <- validate_psd_matrix(Sigma, "Sigma")
  Sigma_inv <- solve(Sigma)
  mu <- as.numeric(mu)
  ones <- rep(1, length(mu))

  if (!budget_constraint) {
    w <- as.numeric((1 / delta) * (Sigma_inv %*% mu))
  } else {
    S_inv_mu <- as.numeric(Sigma_inv %*% mu)
    S_inv_1  <- as.numeric(Sigma_inv %*% ones)
    lambda <- (sum(S_inv_mu) - delta) / sum(S_inv_1)
    w <- (1 / delta) * (S_inv_mu - lambda * S_inv_1)
    validate_weights_sum(w, "solve_bl_unconstrained")
  }

  names(w) <- colnames(Sigma)
  w
}

#' Solucao quadratica via quadprog::solve.QP maximizando mu'w - (delta/2) w'Sigma w
#' sujeito a sum(w) = 1 e long-only opcional (w >= 0).
solve_bl_qp <- function(mu, Sigma, delta, long_only = TRUE) {
  Sigma <- validate_psd_matrix(Sigma, "Sigma")
  n <- ncol(Sigma)
  asset_names <- colnames(Sigma)

  Dmat <- delta * Sigma
  dvec <- as.numeric(mu)

  Amat <- matrix(1, nrow = n, ncol = 1L)
  bvec <- 1
  meq <- 1L

  if (long_only) {
    Amat <- cbind(Amat, diag(n))
    bvec <- c(bvec, rep(0, n))
  }

  sol <- quadprog::solve.QP(Dmat = Dmat, dvec = dvec, Amat = Amat, bvec = bvec, meq = meq)
  w <- sol$solution
  if (long_only) {
    w[abs(w) < 1e-10 & w < 0] <- 0
  }
  w <- w / sum(w)
  names(w) <- asset_names
  validate_weights_sum(w, "solve_bl_qp")
  w
}

#' Executa o modulo Black-Litterman Purista em USD Real e salva os resultados em .rda.
run_black_litterman_base <- function(
    config_path = "config/assumptions.yaml",
    data_path   = "data/retornos_usd_real.rda",
    output_path = "data/resultados_bl_base.rda"
) {
  if (!file.exists(data_path)) {
    stop(sprintf("Base historica nao encontrada: %s. Execute R/00_coleta_dados.R antes.", data_path))
  }

  cfg <- load_assumptions(config_path)
  load(data_path) # Carrega market_caps_usd, diagnosticos_coleta, etc.

  ativos          <- cfg$universo$ativos_vec
  rf_real_usd     <- cfg$universo$rf_real_usd
  rf_real_brl_ref <- cfg$universo$rf_real_brl_ref
  freq_cov        <- cfg$universo$frequencia_cov %||% "mensal"

  Sigma_raw <- if (freq_cov == "mensal") {
    diagnosticos_coleta$cov_anual_mensal
  } else if (freq_cov == "diaria") {
    diagnosticos_coleta$cov_anual_diaria
  } else {
    stop("frequencia_cov deve ser 'mensal' ou 'diaria'.")
  }
  Sigma <- validate_psd_matrix(Sigma_raw[ativos, ativos], name = "Sigma")

  mcap_ordered <- market_caps_usd[match(ativos, market_caps_usd$Ativo), , drop = FALSE]
  rownames(mcap_ordered) <- NULL
  w_m <- stats::setNames(mcap_ordered$Peso_Mkt, mcap_ordered$Ativo)
  validate_weights_sum(w_m, "w_m_market_cap")
  rc_wm <- compute_risk_contributions(w_m, Sigma)

  bl_cfg       <- cfg$black_litterman
  delta        <- as.numeric(bl_cfg$delta)
  tau          <- as.numeric(bl_cfg$tau)
  omega_method <- bl_cfg$omega_method %||% "idzorek"

  message("[1/4] Calculando retornos de equilibrio Pi = delta * Sigma * w_m (Market Cap USD) e validando reversao...")
  Pi <- compute_equilibrium_returns(Sigma, w_m, delta)

  # Validacao rigorosa: sem views, otimizacao com Sigma e mu = Pi deve recuperar w_m
  w_check_uncon <- solve_bl_unconstrained(Pi, Sigma, delta, budget_constraint = TRUE)
  w_check_qp    <- solve_bl_qp(Pi, Sigma, delta, long_only = TRUE)
  err_uncon <- max(abs(w_check_uncon - w_m))
  err_qp    <- max(abs(w_check_qp - w_m))
  stopifnot(err_uncon < 1e-8, err_qp < 1e-8)

  message("[2/4] Montando matrizes de views (P, Q, Omega) e calculando posterior BL...")
  views <- build_views_matrices(bl_cfg$views, ativos)
  Omega_hl <- compute_omega_he_litterman(views$P, Sigma, tau)
  Omega_id <- compute_omega_idzorek(views$P, Sigma, tau, views$confidences)

  post_hl <- compute_bl_posterior(Pi, Sigma, views$P, views$Q, Omega_hl, tau)
  post_id <- compute_bl_posterior(Pi, Sigma, views$P, views$Q, Omega_id, tau)

  Omega_main <- if (omega_method == "idzorek") Omega_id else Omega_hl
  post_main  <- if (omega_method == "idzorek") post_id else post_hl

  message("[3/4] Otimizando as 4 carteiras de referencia (sem ALM)...")
  w_bl_irrestrito <- solve_bl_unconstrained(post_main$mu_bl, post_main$Sigma_bl, delta, budget_constraint = TRUE)
  w_bl_longonly   <- solve_bl_qp(post_main$mu_bl, post_main$Sigma_bl, delta, long_only = TRUE)

  alt_name <- if (omega_method == "idzorek") "BL_HeLitterman_LongOnly" else "BL_Idzorek_LongOnly"
  post_alt <- if (omega_method == "idzorek") post_hl else post_id
  w_bl_alt <- solve_bl_qp(post_alt$mu_bl, post_alt$Sigma_bl, delta, long_only = TRUE)

  carteiras_lista <- list(
    Equilibrio_wm = w_m,
    BL_Irrestrito = w_bl_irrestrito,
    BL_LongOnly   = w_bl_longonly
  )
  carteiras_lista[[alt_name]] <- w_bl_alt

  pesos_df <- dplyr::bind_rows(lapply(names(carteiras_lista), function(nm) {
    as.data.frame(as.list(carteiras_lista[[nm]]), row.names = NULL) |>
      dplyr::mutate(Carteira = nm, .before = 1L)
  }))
  rownames(pesos_df) <- NULL

  metricas_df <- dplyr::bind_rows(lapply(names(carteiras_lista), function(nm) {
    w <- carteiras_lista[[nm]]
    st <- portfolio_stats(w, post_main$mu_bl, post_main$Sigma_bl, rf_real_usd)
    data.frame(
      Carteira           = nm,
      Retorno_Excesso_aa = st$retorno_excesso,
      Retorno_Real_aa    = st$retorno_total_real,
      Volatilidade_aa    = st$volatilidade,
      Sharpe_Real        = st$sharpe_real,
      Peso_Max           = max(w),
      Peso_Min           = min(w),
      row.names          = NULL,
      stringsAsFactors   = FALSE
    )
  }))

  # Equivalencia auxiliar para IPCA+: rf_real_brl_ref + (mu_BL[i] - mu_BL["CDI"])
  mu_main_exc <- post_main$mu_bl
  mu_equiv_ipca <- rf_real_brl_ref + (unname(as.numeric(mu_main_exc)) - unname(mu_main_exc["CDI"]))

  tabela_retornos <- data.frame(
    Ativo              = ativos,
    Market_Cap_USD_Tri = mcap_ordered$Market_Cap_USD / 1e12,
    Peso_Mkt_wm        = unname(as.numeric(w_m)),
    Vol_Amostral_aa    = unname(sqrt(diag(Sigma))),
    Vol_Posterior_aa   = unname(sqrt(diag(post_main$Sigma_bl))),
    Pi_Excesso         = unname(as.numeric(Pi)),
    Mu_BL_HL_Excesso   = unname(as.numeric(post_hl$mu_bl)),
    Mu_BL_Idz_Excesso  = unname(as.numeric(post_id$mu_bl)),
    Pi_Total_Real      = rf_real_usd + unname(as.numeric(Pi)),
    Mu_BL_HL_Real      = rf_real_usd + unname(as.numeric(post_hl$mu_bl)),
    Mu_BL_Idz_Real     = rf_real_usd + unname(as.numeric(post_id$mu_bl)),
    Mu_BL_Equiv_IPCA   = mu_equiv_ipca,
    row.names          = NULL,
    stringsAsFactors   = FALSE
  )

  message("[4/4] Executando estudos de sensibilidade (Q_2, confianca/incerteza c_2, delta)...")

  # --- Sensibilidade 1: View relativa Q_2 (Mag7 - SP500_ex_Mag7) ---
  q2_seq <- sort(unique(c(seq(-0.04, 0.06, by = 0.01), unname(views$Q[2L]))))
  sensibilidade_Q <- dplyr::bind_rows(lapply(q2_seq, function(q2_val) {
    Q_i <- views$Q
    Q_i[2L] <- q2_val
    post_i <- compute_bl_posterior(Pi, Sigma, views$P, Q_i, Omega_main, tau)
    w_i <- solve_bl_qp(post_i$mu_bl, post_i$Sigma_bl, delta, long_only = TRUE)
    data.frame(
      Q2               = q2_val,
      Ativo            = ativos,
      Mu_BL_Excesso    = unname(as.numeric(post_i$mu_bl)),
      Peso_LongOnly    = unname(as.numeric(w_i)),
      row.names        = NULL,
      stringsAsFactors = FALSE
    )
  }))

  # --- Sensibilidade 2: Incerteza / Confianca de Idzorek (c_2) em Mag7 vs SP500_ex_Mag7 ---
  c2_seq <- c(0.001, 0.10, 0.20, 0.30, 0.45, 0.60, 0.75, 0.90, 0.99)
  sensibilidade_incerteza <- dplyr::bind_rows(lapply(c2_seq, function(c2_val) {
    conf_i <- views$confidences
    conf_i[2L] <- c2_val
    Omega_c <- compute_omega_idzorek(views$P, Sigma, tau, conf_i)
    post_c  <- compute_bl_posterior(Pi, Sigma, views$P, views$Q, Omega_c, tau)
    w_c     <- solve_bl_qp(post_c$mu_bl, post_c$Sigma_bl, delta, long_only = TRUE)
    data.frame(
      Confianca_c2     = c2_val,
      Desvio_Omega_v2  = sqrt(Omega_c[2L, 2L]),
      Ativo            = ativos,
      Mu_BL_Excesso    = unname(as.numeric(post_c$mu_bl)),
      Peso_LongOnly    = unname(as.numeric(w_c)),
      row.names        = NULL,
      stringsAsFactors = FALSE
    )
  }))

  # --- Sensibilidade 3: Aversao ao risco delta (preferencia do investidor vs equilibrio) ---
  delta_seq <- seq(1.5, 5.5, by = 0.5)
  sens_delta_inv <- dplyr::bind_rows(lapply(delta_seq, function(d_inv) {
    w_d <- solve_bl_qp(post_main$mu_bl, post_main$Sigma_bl, d_inv, long_only = TRUE)
    st_d <- portfolio_stats(w_d, post_main$mu_bl, post_main$Sigma_bl, rf_real_usd)
    data.frame(
      delta              = d_inv,
      Ativo              = ativos,
      Peso_LongOnly      = unname(as.numeric(w_d)),
      Vol_Portfolio      = st_d$volatilidade,
      Ret_Real_Portfolio = st_d$retorno_total_real,
      row.names          = NULL,
      stringsAsFactors   = FALSE
    )
  }))

  sens_delta_mkt <- dplyr::bind_rows(lapply(delta_seq, function(d_mkt) {
    Pi_d <- compute_equilibrium_returns(Sigma, w_m, d_mkt)
    post_d <- compute_bl_posterior(Pi_d, Sigma, views$P, views$Q, Omega_main, tau)
    data.frame(
      delta            = d_mkt,
      Ativo            = ativos,
      Pi_Excesso       = unname(as.numeric(Pi_d)),
      Mu_BL_Excesso    = unname(as.numeric(post_d$mu_bl)),
      row.names        = NULL,
      stringsAsFactors = FALSE
    )
  }))

  resultados_bl <- list(
    config                  = cfg,
    ativos                  = ativos,
    base_monetaria          = cfg$universo$base_monetaria,
    rf_real_usd             = rf_real_usd,
    rf_real_brl_ref         = rf_real_brl_ref,
    frequencia_cov          = freq_cov,
    benchmark_method        = "market_cap",
    delta                   = delta,
    tau                     = tau,
    omega_method            = omega_method,
    market_caps_usd         = mcap_ordered,
    w_m                     = w_m,
    risk_contributions_wm   = rc_wm,
    Sigma                   = Sigma,
    Pi                      = Pi,
    views                   = views,
    Omega_hl                = Omega_hl,
    Omega_id                = Omega_id,
    post_hl                 = post_hl,
    post_id                 = post_id,
    post_main               = post_main,
    carteiras               = carteiras_lista,
    pesos_df                = pesos_df,
    metricas_df             = metricas_df,
    tabela_retornos         = tabela_retornos,
    sensibilidade_Q         = sensibilidade_Q,
    sensibilidade_incerteza = sensibilidade_incerteza,
    sens_delta_inv          = sens_delta_inv,
    sens_delta_mkt          = sens_delta_mkt,
    validacoes = list(
      erro_reversao_wm_irrestrito = err_uncon,
      erro_reversao_wm_qp         = err_qp,
      max_diff_prec_vs_woodbury   = post_main$max_diff_prec_vs_woodbury
    )
  )

  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  save(resultados_bl, file = output_path, compress = "xz")
  message(sprintf("Concluido! Resultados BL Purista salvos em: %s", output_path))
  invisible(resultados_bl)
}

if (sys.nframe() == 0L) {
  run_black_litterman_base()
}
