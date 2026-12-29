# ==============================================================================
# 04_otimizacao_restrita.R
# Otimizacao Quadratica Livre sobre o Patrimonio Investivel W_inv = W_fin - E_0
# (sem piso artificial de CDI no otimizador — liquidez entra via Cash Bucket E_0),
# comparacao Asset Vol vs. Net Surplus Vol e 3 sensibilidades para os 5 perfis.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(quadprog)
})

source("R/01_balanco_patrimonial.R")
source("R/03_alm_decomposicao.R")

#' Resolve o problema quadratico livre (apenas long-only opcional, sem piso em CDI)
#' sobre o patrimonio investivel W_inv = W_fin - E_0 e retorna w_inv e w_total.
solve_surplus_qp <- function(
    mu_bl,
    Sigma_bl,
    delta,
    bs,
    beta_L,
    beta_H,
    long_only = TRUE
) {
  if (!isTRUE(bs$solvente) || bs$S0 <= 0) {
    stop(sprintf("Regime '%s' insolvente (S_0 <= 0).", bs$regime_key))
  }
  Sigma_bl <- validate_psd_matrix(Sigma_bl, "Sigma_BL")
  ativos <- colnames(Sigma_bl)
  n <- length(ativos)
  e_cdi <- as.numeric(ativos == "CDI")
  names(e_cdi) <- ativos

  # Caso extremo em que a reserva E_0 consome 100% de W_fin
  if (bs$W_inv <= 0) {
    w_zero <- stats::setNames(numeric(n), ativos)
    return(list(w_inv = w_zero, w_total = e_cdi))
  }

  delta_ef <- delta / bs$s_inv
  w_hedge_inv <- bs$l_inv * as.numeric(beta_L[ativos]) -
                 bs$h_inv * as.numeric(beta_H[ativos]) -
                 bs$e_inv * e_cdi

  Dmat <- delta_ef * Sigma_bl
  dvec <- as.numeric(mu_bl) + delta_ef * as.numeric(Sigma_bl %*% w_hedge_inv)

  Amat <- matrix(1, nrow = n, ncol = 1L)
  bvec <- 1
  meq <- 1L

  if (long_only) {
    Amat <- cbind(Amat, diag(n))
    bvec <- c(bvec, rep(0, n))
  }

  sol <- quadprog::solve.QP(Dmat = Dmat, dvec = dvec, Amat = Amat, bvec = bvec, meq = meq)
  w_inv <- sol$solution
  if (long_only) {
    w_inv[abs(w_inv) < 1e-10 & w_inv < 0] <- 0
  }
  w_inv <- w_inv / sum(w_inv)
  names(w_inv) <- ativos
  validate_weights_sum(w_inv, "w_inv")

  w_total <- bs$frac_E0 * e_cdi + bs$frac_Winv * w_inv
  names(w_total) <- ativos
  validate_weights_sum(w_total, "w_total")

  list(w_inv = w_inv, w_total = w_total)
}

#' Avalia metricas financeiras isoladas (Asset Vol) e do balanco consolidado (Net Vol).
evaluate_alm_portfolio <- function(
    w_total,
    mu_bl,
    Sigma_bl,
    rf_real_usd,
    bs,
    beta_L,
    beta_H,
    eps_L,
    eps_H
) {
  ativos <- colnames(Sigma_bl)
  w <- as.numeric(w_total[ativos])
  bL <- as.numeric(beta_L[ativos])
  bH <- as.numeric(beta_H[ativos])

  st_fin <- portfolio_stats(w, mu_bl, Sigma_bl, rf_real_usd)

  w_net <- w + bs$h * bH - bs$l * bL
  var_net_sist <- as.numeric(crossprod(w_net, Sigma_bl %*% w_net))
  var_net_idio <- (bs$h * eps_H)^2 + (bs$l * eps_L)^2
  net_vol_W <- sqrt(max(0, var_net_sist + var_net_idio))
  net_vol_S <- net_vol_W / bs$s

  w_hedge_tot <- bs$l * bL - bs$h * bH
  te_hedge <- sqrt(max(0, as.numeric(crossprod(w - w_hedge_tot, Sigma_bl %*% (w - w_hedge_tot)))))

  list(
    ret_excesso_fin   = st_fin$retorno_excesso,
    ret_real_fin      = st_fin$retorno_total_real,
    asset_volatility  = st_fin$volatilidade,
    sharpe_fin        = st_fin$sharpe_real,
    net_vol_sobre_W   = net_vol_W,
    net_vol_sobre_S   = net_vol_S,
    te_hedge          = te_hedge
  )
}

#' Executa o pipeline completo de ALM (Cash Bucket + 5 perfis) e salva em .rda.
run_alm_pipeline <- function(
    bl_results_path = "data/resultados_bl_base.rda",
    data_path       = "data/retornos_usd_real.rda",
    alm_config_path = "config/alm_scenarios.yaml",
    output_path     = "data/resultados_alm.rda"
) {
  if (!file.exists(bl_results_path) || !file.exists(data_path)) {
    stop("Arquivos de entrada da Etapa 1/2 nao encontrados. Execute 00_coleta_dados.R e 02_black_litterman_base.R.")
  }

  load(bl_results_path) # resultados_bl
  load(data_path)       # retornos_mensais, diagnosticos_coleta

  ativos      <- resultados_bl$ativos
  mu_bl       <- resultados_bl$post_main$mu_bl
  Sigma_bl    <- validate_psd_matrix(resultados_bl$post_main$Sigma_bl[ativos, ativos], "Sigma_BL")
  delta       <- resultados_bl$delta
  rf_real_usd <- resultados_bl$rf_real_usd
  w_bl_puro   <- resultados_bl$carteiras$BL_LongOnly

  alm_cfg   <- load_alm_config(alm_config_path, ativos)
  bal_cfg   <- alm_cfg$balanco_base
  long_only <- isTRUE(alm_cfg$otimizacao_alm$long_only)

  message("[1/4] Auditando fator empirico de consumo BRL em USD Real (r_brl_usd_real)...")
  audit_fator <- audit_brl_consumption_factor(
    retornos_mensais      = retornos_mensais,
    fatores_macro_mensais = diagnosticos_coleta$fatores_macro_mensais,
    ativos                = ativos
  )

  message("[2/4] Calculando balancos (Cash Bucket E_0 + W_inv), decomposicao e carteiras otimas...")
  regime_keys   <- names(alm_cfg$regimes)
  regimes_res   <- list()
  balanco_rows  <- list()
  decomp_rows   <- list()
  pesos_rows    <- list()
  pesos_inv_rows <- list()
  metricas_rows <- list()
  fluxos_list   <- list()

  max_err_decomp_vs_qp <- 0

  pesos_rows[["BL_Puro"]] <- as.data.frame(as.list(w_bl_puro), row.names = NULL) |>
    dplyr::mutate(Carteira = "BL_Puro", Regime = "Sem ALM (BL Global)", .before = 1L)

  for (rk in regime_keys) {
    reg_cfg <- alm_cfg$regimes[[rk]]
    bs <- compute_balance_sheet(rk, reg_cfg, bal_cfg, ativos)
    stopifnot(isTRUE(bs$solvente), bs$W_inv > 0)

    fac_cov <- compute_factor_covariance(Sigma_bl, bs$beta_L, bs$beta_H, bs$eps_L, bs$eps_H)
    decomp  <- compute_surplus_decomposition(mu_bl, Sigma_bl, delta, bs, bs$beta_L, bs$beta_H)

    qp_uncon <- solve_surplus_qp(mu_bl, Sigma_bl, delta, bs, bs$beta_L, bs$beta_H, long_only = FALSE)
    err_qp <- max(abs(qp_uncon$w_inv - decomp$w_inv_irrestrito))
    err_qp_rel <- err_qp / max(1, max(abs(decomp$w_inv_irrestrito)))
    stopifnot(err_qp_rel < 1e-10)
    max_err_decomp_vs_qp <- max(max_err_decomp_vs_qp, decomp$err_decomp, err_qp_rel)

    qp_res <- solve_surplus_qp(mu_bl, Sigma_bl, delta, bs, bs$beta_L, bs$beta_H, long_only = long_only)
    w_inv   <- qp_res$w_inv
    w_total <- qp_res$w_total

    ev_bl  <- evaluate_alm_portfolio(w_bl_puro, mu_bl, Sigma_bl, rf_real_usd, bs, bs$beta_L, bs$beta_H, bs$eps_L, bs$eps_H)
    ev_alm <- evaluate_alm_portfolio(w_total,   mu_bl, Sigma_bl, rf_real_usd, bs, bs$beta_L, bs$beta_H, bs$eps_L, bs$eps_H)

    regimes_res[[rk]] <- list(
      bs       = bs,
      fac_cov  = fac_cov,
      decomp   = decomp,
      w_inv    = w_inv,
      w_total  = w_total,
      ev_bl    = ev_bl,
      ev_alm   = ev_alm
    )

    balanco_rows[[rk]] <- data.frame(
      Regime_Key         = rk,
      Regime             = bs$regime_nome,
      Idade              = bs$idade_atual,
      Consumo_Mensal_BRL = bs$C_bar_anual / 12,
      Peso_BRL_Consumo   = bs$peso_consumo_brl,
      W_fin_BRL_Mi       = bs$W_fin / 1e6,
      E0_CDI_Mil         = bs$E0 / 1e3,
      Frac_E0            = bs$frac_E0,
      W_inv_BRL_Mi       = bs$W_inv / 1e6,
      H0_BRL_Mi          = bs$H0 / 1e6,
      L0_BRL_Mi          = bs$L0 / 1e6,
      Superavit_S0_Mi    = bs$S0 / 1e6,
      Razao_h_inv        = bs$h_inv,
      Razao_l_inv        = bs$l_inv,
      Razao_s_inv        = bs$s_inv,
      Delta_Efetivo      = decomp$delta_efetivo,
      Vol_L_USD_Real     = fac_cov$vol_L_aa,
      Vol_H_USD_Real     = fac_cov$vol_H_aa,
      row.names          = NULL,
      stringsAsFactors   = FALSE
    )

    decomp_rows[[rk]] <- data.frame(
      Regime_Key       = rk,
      Regime           = bs$regime_nome,
      Ativo            = ativos,
      Superavit_BL     = unname(as.numeric(decomp$v_superavit)),
      Hedge_Consumo_L0 = unname(as.numeric(decomp$v_hedge_L)),
      Hedge_Renda_H0   = unname(as.numeric(decomp$v_hedge_H)),
      Reserva_E0_CDI   = unname(as.numeric(decomp$v_reserva_E)),
      ALM_Irrestrito   = unname(as.numeric(decomp$w_inv_irrestrito)),
      ALM_Investivel   = unname(as.numeric(w_inv)),
      row.names        = NULL,
      stringsAsFactors = FALSE
    )

    pesos_rows[[rk]] <- as.data.frame(as.list(w_total), row.names = NULL) |>
      dplyr::mutate(Carteira = rk, Regime = bs$regime_nome, .before = 1L)
    pesos_inv_rows[[rk]] <- as.data.frame(as.list(w_inv), row.names = NULL) |>
      dplyr::mutate(Carteira = rk, Regime = bs$regime_nome, .before = 1L)

    metricas_rows[[paste0(rk, "_bl")]] <- data.frame(
      Regime          = bs$regime_nome,
      Estrategia      = "BL Puro",
      Ret_Excesso_Fin = ev_bl$ret_excesso_fin,
      Ret_Real_Fin    = ev_bl$ret_real_fin,
      Asset_Vol_aa    = ev_bl$asset_volatility,
      Sharpe_Fin      = ev_bl$sharpe_fin,
      Net_Vol_sobre_W = ev_bl$net_vol_sobre_W,
      Net_Vol_sobre_S = ev_bl$net_vol_sobre_S,
      TE_vs_Hedge     = ev_bl$te_hedge,
      row.names       = NULL,
      stringsAsFactors = FALSE
    )
    metricas_rows[[paste0(rk, "_alm")]] <- data.frame(
      Regime          = bs$regime_nome,
      Estrategia      = "ALM (E0 + W_inv)",
      Ret_Excesso_Fin = ev_alm$ret_excesso_fin,
      Ret_Real_Fin    = ev_alm$ret_real_fin,
      Asset_Vol_aa    = ev_alm$asset_volatility,
      Sharpe_Fin      = ev_alm$sharpe_fin,
      Net_Vol_sobre_W = ev_alm$net_vol_sobre_W,
      Net_Vol_sobre_S = ev_alm$net_vol_sobre_S,
      TE_vs_Hedge     = ev_alm$te_hedge,
      row.names       = NULL,
      stringsAsFactors = FALSE
    )

    if (bs$T_H > 0L) fluxos_list[[rk]] <- bs$fluxos_df
  }

  balanco_df      <- dplyr::bind_rows(balanco_rows)
  decomposicao_df <- dplyr::bind_rows(decomp_rows)
  pesos_alm_df    <- dplyr::bind_rows(pesos_rows)
  pesos_inv_df    <- dplyr::bind_rows(pesos_inv_rows)
  metricas_alm_df <- dplyr::bind_rows(metricas_rows)
  fluxos_df       <- dplyr::bind_rows(fluxos_list)
  rownames(balanco_df) <- rownames(decomposicao_df) <- rownames(pesos_alm_df) <- NULL
  rownames(pesos_inv_df) <- rownames(metricas_alm_df) <- rownames(fluxos_df) <- NULL

  delta_regimes_df <- data.frame(
    Ativo                     = ativos,
    JovemEmp_menos_JovemCLT   = unname(as.numeric(regimes_res$jovem_empreendedor$w_total - regimes_res$jovem_clt$w_total)),
    EmpMaduro_menos_SeniorCLT = unname(as.numeric(regimes_res$empresario_maduro$w_total - regimes_res$senior_clt$w_total)),
    Aposentado_menos_BL       = unname(as.numeric(regimes_res$aposentado$w_total - w_bl_puro)),
    row.names                 = NULL,
    stringsAsFactors          = FALSE
  )

  message("[3/4] Executando estudos de sensibilidade (Patrimonio Maduros, Reserva Jovem Emp., Dolarizacao)...")

  w_mad_seq <- as.numeric(unlist(alm_cfg$sensibilidades$w_fin_maduros_seq_brl))
  sens_patrimonio_maduros <- dplyr::bind_rows(lapply(c("senior_clt", "empresario_maduro"), function(rk) {
    reg_cfg <- alm_cfg$regimes[[rk]]
    dplyr::bind_rows(lapply(w_mad_seq, function(w_val) {
      bs_i <- compute_balance_sheet(rk, reg_cfg, bal_cfg, ativos, w_fin_override = w_val)
      if (!isTRUE(bs_i$solvente)) return(NULL)
      qp_i <- solve_surplus_qp(mu_bl, Sigma_bl, delta, bs_i, bs_i$beta_L, bs_i$beta_H, long_only = long_only)
      data.frame(
        Regime_Key = rk,
        Regime     = bs_i$regime_nome,
        W_fin_Mi   = w_val / 1e6,
        Ativo      = ativos,
        Peso       = unname(as.numeric(qp_i$w_total)),
        row.names  = NULL,
        stringsAsFactors = FALSE
      )
    }))
  }))

  w_je_seq <- as.numeric(unlist(alm_cfg$sensibilidades$w_fin_jovem_emp_seq_brl))
  sens_patrimonio_jovem_emp <- dplyr::bind_rows(lapply(w_je_seq, function(w_val) {
    bs_i <- compute_balance_sheet(
      "jovem_empreendedor", alm_cfg$regimes$jovem_empreendedor, bal_cfg, ativos, w_fin_override = w_val
    )
    if (!isTRUE(bs_i$solvente)) return(NULL)
    qp_i <- solve_surplus_qp(mu_bl, Sigma_bl, delta, bs_i, bs_i$beta_L, bs_i$beta_H, long_only = long_only)
    data.frame(
      W_fin_Mil = w_val / 1e3,
      Frac_E0   = bs_i$frac_E0,
      Ativo     = ativos,
      Peso      = unname(as.numeric(qp_i$w_total)),
      row.names = NULL,
      stringsAsFactors = FALSE
    )
  }))

  usd_seq <- as.numeric(unlist(alm_cfg$sensibilidades$peso_consumo_usd_seq))
  sens_dolarizacao <- dplyr::bind_rows(lapply(c("senior_clt", "empresario_maduro", "aposentado"), function(rk) {
    reg_cfg <- alm_cfg$regimes[[rk]]
    dplyr::bind_rows(lapply(usd_seq, function(p_usd) {
      bs_i <- compute_balance_sheet(
        rk, reg_cfg, bal_cfg, ativos, peso_consumo_brl_override = 1 - p_usd
      )
      if (!isTRUE(bs_i$solvente)) return(NULL)
      qp_i <- solve_surplus_qp(mu_bl, Sigma_bl, delta, bs_i, bs_i$beta_L, bs_i$beta_H, long_only = long_only)
      data.frame(
        Regime_Key       = rk,
        Regime           = bs_i$regime_nome,
        Peso_Consumo_USD = p_usd,
        Ativo            = ativos,
        Peso             = unname(as.numeric(qp_i$w_total)),
        row.names        = NULL,
        stringsAsFactors = FALSE
      )
    }))
  }))

  message("[4/4] Salvando data/resultados_alm.rda...")
  resultados_alm <- list(
    config                    = alm_cfg,
    ativos                    = ativos,
    rf_real_usd               = rf_real_usd,
    delta                     = delta,
    w_bl_puro                 = w_bl_puro,
    audit_fator_consumo       = audit_fator,
    regimes                   = regimes_res,
    balanco_df                = balanco_df,
    decomposicao_df           = decomposicao_df,
    pesos_alm_df              = pesos_alm_df,
    pesos_inv_df              = pesos_inv_df,
    delta_regimes_df          = delta_regimes_df,
    metricas_alm_df           = metricas_alm_df,
    fluxos_df                 = fluxos_df,
    sens_patrimonio_maduros   = sens_patrimonio_maduros,
    sens_patrimonio_jovem_emp = sens_patrimonio_jovem_emp,
    sens_dolarizacao          = sens_dolarizacao,
    max_err_decomp_vs_qp      = max_err_decomp_vs_qp
  )

  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  save(resultados_alm, file = output_path, compress = "xz")
  message(sprintf("Concluido! Resultados ALM (Cash Bucket, 5 perfis) salvos em: %s", output_path))
  invisible(resultados_alm)
}

if (sys.nframe() == 0L) {
  run_alm_pipeline()
}
