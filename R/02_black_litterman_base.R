# ==============================================================================
# 02_black_litterman_base.R
# Modulo Black-Litterman Puro (sem ALM):
# - Retornos implicitos de equilibrio (Pi = delta * Sigma * w_m)
# - Calibracao de Omega via He-Litterman (tau_1) e Idzorek (confiancas c_i)
# - Posterior bayesiano de retornos (mu_BL) e covariancia preditiva (Sigma_BL)
# - Otimizacao analitica irrestrita (Lagrange) e restrita via quadprog
# - Tres estudos didaticos de sensibilidade (Q, tau_2 vs Markowitz, delta)
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(quadprog)
})

source("R/00_utils.R")

#' Calcula retornos implicitos de equilibrio de mercado (em excesso ao rf_real).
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
#' Omega = diag(diag(P %*% (tau_1 * Sigma) %*% t(P)))
compute_omega_he_litterman <- function(P, Sigma, tau_1) {
  if (nrow(P) == 0L) return(matrix(0, nrow = 0L, ncol = 0L))
  mat <- P %*% (tau_1 * Sigma) %*% t(P)
  d <- diag(mat)
  if (any(d <= 0)) stop("Variancia de view nao positiva ao montar Omega (He-Litterman).")
  Omega <- diag(d, nrow = length(d), ncol = length(d))
  dimnames(Omega) <- list(rownames(P), rownames(P))
  Omega
}

#' Calcula matriz diagonal Omega pelo metodo de Idzorek (2005) dado vetor de
#' confiancas c_k in (0, 1). Para c_k = 0.5 e tau_1 = tau_2, coincide com He-Litterman.
#' omega_k = ((1 - c_k) / c_k) * tau_2 * (p_k * Sigma * p_k^T)
compute_omega_idzorek <- function(P, Sigma, tau_2, confidences) {
  if (nrow(P) == 0L) return(matrix(0, nrow = 0L, ncol = 0L))
  c_clamped <- pmin(pmax(as.numeric(confidences), 1e-4), 1 - 1e-4)
  view_var <- diag(P %*% (tau_2 * Sigma) %*% t(P))
  d <- ((1 - c_clamped) / c_clamped) * view_var
  Omega <- diag(d, nrow = length(d), ncol = length(d))
  dimnames(Omega) <- list(rownames(P), rownames(P))
  Omega
}

#' Atualiza o prior de equilibrio com as views pelo modelo Black-Litterman.
#' Verifica a equivalencia exata entre a forma de precisao e a forma de Kalman/Woodbury.
compute_bl_posterior <- function(Pi, Sigma, P, Q, Omega, tau_2) {
  Sigma <- validate_psd_matrix(Sigma, "Sigma")
  asset_names <- colnames(Sigma)
  Pi <- as.numeric(Pi)

  if (nrow(P) == 0L) {
    names(Pi) <- asset_names
    return(list(
      mu_bl    = Pi,
      Sigma_bl = validate_psd_matrix(Sigma * (1 + tau_2), "Sigma_BL"),
      M        = tau_2 * Sigma
    ))
  }

  tau_Sigma <- tau_2 * Sigma
  tau_Sigma_inv <- solve(tau_Sigma)
  Omega_inv <- solve(Omega)

  # 1. Forma de precisao (Theil / Bayesiano direto)
  M <- solve(tau_Sigma_inv + t(P) %*% Omega_inv %*% P)
  M <- 0.5 * (M + t(M))
  mu_prec <- as.numeric(M %*% (tau_Sigma_inv %*% Pi + t(P) %*% Omega_inv %*% Q))

  # 2. Forma de Kalman / Woodbury (equivalente algebrico exato)
  middle <- tau_2 * P %*% Sigma %*% t(P) + Omega
  Q_diff <- Q - as.numeric(P %*% Pi)
  mu_wood <- as.numeric(Pi + tau_Sigma %*% t(P) %*% solve(middle, Q_diff))

  max_diff <- max(abs(mu_prec - mu_wood))
  if (max_diff > 1e-10) {
    stop(sprintf("Divergencia numerica entre formas BL (max_diff = %.3e).", max_diff))
  }

  names(mu_prec) <- asset_names
  Sigma_bl <- validate_psd_matrix(Sigma + M, "Sigma_BL")

  list(
    mu_bl    = mu_prec,
    Sigma_bl = Sigma_bl,
    M        = M,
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
#' sujeito a sum(w) = 1, long-only opcional e tetos superiores opcionais.
solve_bl_qp <- function(mu, Sigma, delta, long_only = TRUE, upper_bounds = NULL) {
  Sigma <- validate_psd_matrix(Sigma, "Sigma")
  n <- ncol(Sigma)
  asset_names <- colnames(Sigma)

  Dmat <- delta * Sigma
  dvec <- as.numeric(mu)

  # Primeira restricao: igualdade sum(w) = 1
  Amat <- matrix(1, nrow = n, ncol = 1L)
  bvec <- 1
  meq <- 1L

  if (long_only) {
    Amat <- cbind(Amat, diag(n))
    bvec <- c(bvec, rep(0, n))
  }

  if (!is.null(upper_bounds)) {
    ub <- as.numeric(upper_bounds[asset_names])
    if (anyNA(ub)) stop("upper_bounds contem nomes ausentes ou NAs.")
    # Se long_only = TRUE, w_i <= 1 ja eh implicito quando sum(w)=1 e w>=0
    idx <- if (long_only) which(ub < 1.0 - 1e-12) else seq_len(n)
    if (length(idx) > 0L) {
      U_mat <- -diag(n)[, idx, drop = FALSE]
      Amat <- cbind(Amat, U_mat)
      bvec <- c(bvec, -ub[idx])
    }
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

#' Executa o modulo completo Black-Litterman Puro e salva os resultados em .rda.
run_black_litterman_base <- function(
    config_path         = "config/assumptions.yaml",
    data_path           = "data/retornos_brl_real.rda",
    output_path         = "data/resultados_bl_base.rda",
    benchmark_method    = NULL,
    peso_brl            = NULL,
    usar_risco_soberano = NULL
) {
  if (!file.exists(data_path)) {
    stop(sprintf("Base historica nao encontrada: %s. Execute R/00_coleta_dados.R antes.", data_path))
  }

  cfg <- load_assumptions(config_path)
  load(data_path) # Carrega diagnosticos_coleta, retornos_mensais, etc.

  ativos <- cfg$universo$ativos_vec
  rf_real <- as.numeric(cfg$universo$rf_real)
  freq_cov <- cfg$universo$frequencia_cov %||% "mensal"

  Sigma_raw <- if (freq_cov == "mensal") {
    diagnosticos_coleta$cov_anual_mensal
  } else if (freq_cov == "diaria") {
    diagnosticos_coleta$cov_anual_diaria
  } else {
    stop("frequencia_cov deve ser 'mensal' ou 'diaria'.")
  }
  Sigma_hist <- validate_psd_matrix(Sigma_raw[ativos, ativos], name = "Sigma_hist")
  sov_res <- apply_sovereign_risk_adjustment(
    Sigma_hist = Sigma_hist,
    sov_cfg    = cfg$risco_soberano_br,
    ativos     = ativos,
    active     = usar_risco_soberano
  )
  Sigma <- sov_res$Sigma

  bl_cfg <- cfg$black_litterman
  delta  <- as.numeric(bl_cfg$delta)
  tau_1  <- as.numeric(bl_cfg$tau_1)
  tau_2  <- as.numeric(bl_cfg$tau_2)
  ub     <- cfg$otimizacao$upper_bounds_vec[ativos]

  bm_method_eff <- benchmark_method %||% bl_cfg$benchmark$method
  peso_brl_eff  <- if (is.null(peso_brl)) bl_cfg$benchmark$peso_brl else as.numeric(peso_brl)
  peso_cesta    <- bl_cfg$benchmark$peso_consumo_brl

  # 4a candidata: Cesta de poder de compra (65% Real / 35% Dolar)
  cesta_res <- compute_basket_covariance(
    retornos_mensais      = retornos_mensais,
    fatores_macro_mensais = diagnosticos_coleta$fatores_macro_mensais,
    ativos                = ativos,
    peso_consumo_brl      = peso_cesta
  )

  # 4 candidatas de benchmark para comparacao didatica
  w_m_split  <- build_benchmark_weights(Sigma, cfg, method = "brl_usd_split", peso_brl = peso_brl_eff)
  w_m_rp0    <- build_benchmark_weights(Sigma_hist, cfg, method = "risk_parity")
  w_m_rp_cds <- build_benchmark_weights(sov_res$Sigma_adj, cfg, method = "risk_parity")
  w_m_cesta  <- compute_risk_parity_weights(cesta_res$Sigma_cesta)

  # Benchmark ativo no modelo (calculado sobre a matriz Sigma ativa)
  w_m <- build_benchmark_weights(Sigma, cfg, method = bm_method_eff, peso_brl = peso_brl_eff)

  rc_rp0    <- compute_risk_contributions(w_m_rp0, Sigma_hist)
  rc_rp_cds <- compute_risk_contributions(w_m_rp_cds, sov_res$Sigma_adj)
  rc_cesta  <- compute_risk_contributions(w_m_cesta, cesta_res$Sigma_cesta)
  rc_split  <- compute_risk_contributions(w_m_split, Sigma)
  rc_wm     <- compute_risk_contributions(w_m, Sigma)
  max_err_erc <- max(
    max(abs(rc_rp0 - (1 / length(ativos)))),
    max(abs(rc_rp_cds - (1 / length(ativos)))),
    max(abs(rc_cesta - (1 / length(ativos))))
  )
  stopifnot(max_err_erc < 1e-6)

  candidatos_benchmark <- data.frame(
    Ativo             = ativos,
    Split_BRL_USD     = unname(as.numeric(w_m_split)),
    Risk_Parity_Puro  = unname(as.numeric(w_m_rp0)),
    Risk_Parity_CDS   = unname(as.numeric(w_m_rp_cds)),
    Risk_Parity_Cesta = unname(as.numeric(w_m_cesta)),
    row.names         = NULL,
    stringsAsFactors  = FALSE
  )

  Pi_rp_ativo <- compute_equilibrium_returns(Sigma, if (sov_res$ativo) w_m_rp_cds else w_m_rp0, delta)
  Pi_split    <- compute_equilibrium_returns(Sigma, w_m_split, delta)

  benchmarks_comparacao <- data.frame(
    Ativo               = ativos,
    Peso_RiskParity     = unname(as.numeric(if (sov_res$ativo) w_m_rp_cds else w_m_rp0)),
    RC_RiskParity       = unname(as.numeric(if (sov_res$ativo) rc_rp_cds else rc_rp0)),
    Pi_RiskParity       = unname(as.numeric(Pi_rp_ativo)),
    Peso_Split_BRL_USD  = unname(as.numeric(w_m_split)),
    RC_Split_BRL_USD    = unname(as.numeric(rc_split)),
    Pi_Split_BRL_USD    = unname(as.numeric(Pi_split)),
    row.names           = NULL,
    stringsAsFactors    = FALSE
  )

  message(sprintf("[1/4] Calculando Pi (benchmark = %s, risco_soberano_br = %s) e validando reversao...",
                  bm_method_eff, sov_res$ativo))
  Pi <- compute_equilibrium_returns(Sigma, w_m, delta)

  # Validacao rigorosa: sem views, otimizacao com Sigma e mu = Pi deve recuperar w_m
  w_check_uncon <- solve_bl_unconstrained(Pi, Sigma, delta, budget_constraint = TRUE)
  w_check_qp    <- solve_bl_qp(Pi, Sigma, delta, long_only = TRUE, upper_bounds = NULL)
  err_uncon <- max(abs(w_check_uncon - w_m))
  err_qp    <- max(abs(w_check_qp - w_m))
  stopifnot(err_uncon < 1e-8, err_qp < 1e-8)

  message("[2/4] Montando matrizes de views (P, Q, Omega) e calculando posterior BL...")
  views <- build_views_matrices(bl_cfg$views, ativos)
  Omega_hl <- compute_omega_he_litterman(views$P, Sigma, tau_1)
  Omega_id <- compute_omega_idzorek(views$P, Sigma, tau_2, views$confidences)

  post_hl <- compute_bl_posterior(Pi, Sigma, views$P, views$Q, Omega_hl, tau_2)
  post_id <- compute_bl_posterior(Pi, Sigma, views$P, views$Q, Omega_id, tau_2)

  # Selecao principal conforme YAML ("idzorek" ou "he_litterman")
  omega_method <- bl_cfg$omega_method %||% "idzorek"
  Omega_main <- if (omega_method == "idzorek") Omega_id else Omega_hl
  post_main  <- if (omega_method == "idzorek") post_id else post_hl

  message("[3/4] Otimizando as 5 carteiras de referencia (sem ALM)...")
  w_bl_irrestrito <- solve_bl_unconstrained(post_main$mu_bl, post_main$Sigma_bl, delta, budget_constraint = TRUE)
  w_bl_longonly   <- solve_bl_qp(post_main$mu_bl, post_main$Sigma_bl, delta, long_only = TRUE, upper_bounds = NULL)
  w_bl_tetos      <- solve_bl_qp(post_main$mu_bl, post_main$Sigma_bl, delta, long_only = TRUE, upper_bounds = ub)

  alt_name <- if (omega_method == "idzorek") "BL_HeLitterman_LongOnly" else "BL_Idzorek_LongOnly"
  post_alt <- if (omega_method == "idzorek") post_hl else post_id
  w_bl_alt <- solve_bl_qp(post_alt$mu_bl, post_alt$Sigma_bl, delta, long_only = TRUE, upper_bounds = NULL)

  carteiras_lista <- list(
    Equilibrio_wm     = w_m,
    BL_Irrestrito     = w_bl_irrestrito,
    BL_LongOnly       = w_bl_longonly,
    BL_LongOnly_Tetos = w_bl_tetos
  )
  carteiras_lista[[alt_name]] <- w_bl_alt

  # Tabela consolidada de pesos e metricas
  pesos_df <- dplyr::bind_rows(lapply(names(carteiras_lista), function(nm) {
    as.data.frame(as.list(carteiras_lista[[nm]])) |>
      dplyr::mutate(Carteira = nm, .before = 1L)
  }))

  # Metricas de cada carteira avaliadas sobre o modelo posterior principal (mu_bl, Sigma_bl)
  metricas_df <- dplyr::bind_rows(lapply(names(carteiras_lista), function(nm) {
    w <- carteiras_lista[[nm]]
    st <- portfolio_stats(w, post_main$mu_bl, post_main$Sigma_bl, rf_real)
    data.frame(
      Carteira           = nm,
      Retorno_Excesso_aa = st$retorno_excesso,
      Retorno_Real_aa    = st$retorno_total_real,
      Volatilidade_aa    = st$volatilidade,
      Sharpe_Real        = st$sharpe_real,
      Peso_Max           = max(w),
      Peso_Min           = min(w),
      stringsAsFactors   = FALSE
    )
  }))

  tabela_retornos <- data.frame(
    Ativo              = ativos,
    Peso_Mkt_wm        = unname(as.numeric(w_m)),
    Vol_Amostral_aa    = unname(sqrt(diag(Sigma))),
    Vol_Posterior_aa   = unname(sqrt(diag(post_main$Sigma_bl))),
    Pi_Excesso         = unname(as.numeric(Pi)),
    Mu_BL_HL_Excesso   = unname(as.numeric(post_hl$mu_bl)),
    Mu_BL_Idz_Excesso  = unname(as.numeric(post_id$mu_bl)),
    Pi_Total_Real      = rf_real + unname(as.numeric(Pi)),
    Mu_BL_HL_Real      = rf_real + unname(as.numeric(post_hl$mu_bl)),
    Mu_BL_Idz_Real     = rf_real + unname(as.numeric(post_id$mu_bl)),
    row.names          = NULL,
    stringsAsFactors   = FALSE
  )

  message("[4/4] Executando estudos de sensibilidade (Q, tau_2 vs Markowitz, delta)...")

  # --- Sensibilidade 1: View relativa Q_2 (Mag7 - SP500_ex_Mag7) ---
  q2_seq <- seq(-0.04, 0.06, by = 0.01)
  sens_q_list <- lapply(q2_seq, function(q2_val) {
    Q_i <- views$Q
    Q_i[2L] <- q2_val
    post_i <- compute_bl_posterior(Pi, Sigma, views$P, Q_i, Omega_main, tau_2)
    w_i <- solve_bl_qp(post_i$mu_bl, post_i$Sigma_bl, delta, long_only = TRUE, upper_bounds = NULL)
    data.frame(
      Q2 = q2_val,
      Ativo = ativos,
      Mu_BL_Excesso = as.numeric(post_i$mu_bl),
      Peso_LongOnly = as.numeric(w_i),
      stringsAsFactors = FALSE
    )
  })
  sensibilidade_Q <- dplyr::bind_rows(sens_q_list)

  # --- Sensibilidade 2: Perturbacao +0.5% no SP500_ex_Mag7 (tau_2 vs Markowitz) ---
  pert_vec <- numeric(length(ativos))
  names(pert_vec) <- ativos
  pert_vec["SP500_ex_Mag7"] <- 0.005
  Pi_pert <- Pi + pert_vec

  w_mv_base <- solve_bl_qp(Pi,      Sigma, delta, long_only = TRUE, upper_bounds = NULL)
  w_mv_pert <- solve_bl_qp(Pi_pert, Sigma, delta, long_only = TRUE, upper_bounds = NULL)

  tau2_seq <- c(0.01, 0.05, 0.10, 0.25, 0.50, 1.00)
  sens_tau_list <- lapply(tau2_seq, function(t2) {
    p1 <- compute_bl_posterior(Pi,      Sigma, views$P, views$Q, Omega_main, t2)
    p2 <- compute_bl_posterior(Pi_pert, Sigma, views$P, views$Q, Omega_main, t2)
    w1 <- solve_bl_qp(p1$mu_bl, p1$Sigma_bl, delta, long_only = TRUE, upper_bounds = NULL)
    w2 <- solve_bl_qp(p2$mu_bl, p2$Sigma_bl, delta, long_only = TRUE, upper_bounds = NULL)
    data.frame(
      tau_2        = t2,
      Ativo        = ativos,
      Peso_Base    = as.numeric(w1),
      Peso_Pert    = as.numeric(w2),
      Delta_Peso   = as.numeric(w2 - w1),
      stringsAsFactors = FALSE
    )
  })
  sensibilidade_tau <- list(
    curva_bl = dplyr::bind_rows(sens_tau_list),
    markowitz_puro = data.frame(
      Ativo      = ativos,
      Peso_Base  = as.numeric(w_mv_base),
      Peso_Pert  = as.numeric(w_mv_pert),
      Delta_Peso = as.numeric(w_mv_pert - w_mv_base),
      stringsAsFactors = FALSE
    )
  )

  # --- Sensibilidade 3: Aversao ao risco delta (preferencia do investidor vs equilibrio) ---
  delta_seq <- seq(1.5, 5.5, by = 0.5)
  sens_delta_inv <- dplyr::bind_rows(lapply(delta_seq, function(d_inv) {
    w_d <- solve_bl_qp(post_main$mu_bl, post_main$Sigma_bl, d_inv, long_only = TRUE, upper_bounds = NULL)
    st_d <- portfolio_stats(w_d, post_main$mu_bl, post_main$Sigma_bl, rf_real)
    data.frame(
      delta = d_inv,
      Ativo = ativos,
      Peso_LongOnly = as.numeric(w_d),
      Vol_Portfolio = st_d$volatilidade,
      Ret_Real_Portfolio = st_d$retorno_total_real,
      stringsAsFactors = FALSE
    )
  }))

  sens_delta_mkt <- dplyr::bind_rows(lapply(delta_seq, function(d_mkt) {
    Pi_d <- compute_equilibrium_returns(Sigma, w_m, d_mkt)
    post_d <- compute_bl_posterior(Pi_d, Sigma, views$P, views$Q, Omega_main, tau_2)
    data.frame(
      delta = d_mkt,
      Ativo = ativos,
      Pi_Excesso = as.numeric(Pi_d),
      Mu_BL_Excesso = as.numeric(post_d$mu_bl),
      stringsAsFactors = FALSE
    )
  }))

  resultados_bl <- list(
    config                 = cfg,
    ativos                 = ativos,
    rf_real                = rf_real,
    frequencia_cov         = freq_cov,
    benchmark_method       = bm_method_eff,
    peso_brl_cfg           = peso_brl_eff,
    delta                  = delta,
    tau_1                  = tau_1,
    tau_2                  = tau_2,
    omega_method           = omega_method,
    w_m                    = w_m,
    risk_contributions_wm  = rc_wm,
    candidatos_benchmark   = candidatos_benchmark,
    benchmarks_comparacao  = benchmarks_comparacao,
    sovereign_risk         = sov_res,
    cesta_consumo          = cesta_res,
    Sigma                  = Sigma,
    Pi                     = Pi,
    views                  = views,
    Omega_hl               = Omega_hl,
    Omega_id               = Omega_id,
    post_hl                = post_hl,
    post_id                = post_id,
    post_main              = post_main,
    carteiras              = carteiras_lista,
    pesos_df               = pesos_df,
    metricas_df            = metricas_df,
    tabela_retornos        = tabela_retornos,
    sensibilidade_Q        = sensibilidade_Q,
    sensibilidade_tau      = sensibilidade_tau,
    sens_delta_inv         = sens_delta_inv,
    sens_delta_mkt         = sens_delta_mkt,
    validacoes = list(
      erro_reversao_wm_irrestrito = err_uncon,
      erro_reversao_wm_qp         = err_qp,
      max_diff_prec_vs_woodbury   = post_main$max_diff_prec_vs_woodbury,
      max_err_erc                 = max_err_erc
    )
  )

  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  save(resultados_bl, file = output_path, compress = "xz")
  message(sprintf("Concluido! Resultados Black-Litterman Puro salvos em: %s", output_path))
  invisible(resultados_bl)
}

if (sys.nframe() == 0L) {
  run_black_litterman_base()
}
