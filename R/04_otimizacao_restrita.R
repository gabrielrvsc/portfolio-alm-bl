# ==============================================================================
# 04_otimizacao_restrita.R
# Otimizacao Quadratica Restrita do Superavit (Long-Only + Piso de Liquidez),
# comparacao entre Asset Volatility vs. Net Surplus Volatility e geracao
# de todos os estudos de sensibilidade da Etapa 3 (ALM).
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(quadprog)
})

source("R/01_balanco_patrimonial.R")
source("R/03_alm_decomposicao.R")

#' Resolve o problema quadratico do superavit ALM:
#'   max_w  mu_BL' w - (delta_ef / 2) * (w - w_hedge)' Sigma_BL (w - w_hedge)
#' sujeito a sum(w) = 1, w >= 0 (se long_only) e w["CDI"] >= piso_liquidez.
solve_surplus_qp <- function(
    mu_bl,
    Sigma_bl,
    delta,
    bs,
    beta_L,
    beta_H,
    long_only           = TRUE,
    liquidity_floor_cdi = 0
) {
  if (!isTRUE(bs$solvente) || bs$s <= 0) {
    stop(sprintf("Regime '%s' insolvente (S_0 <= 0).", bs$regime_key))
  }
  if (!is.finite(liquidity_floor_cdi) || liquidity_floor_cdi < 0 || liquidity_floor_cdi > 1) {
    stop(sprintf("Piso de liquidez em CDI fora de [0, 1]: %.4f", liquidity_floor_cdi))
  }

  Sigma_bl <- validate_psd_matrix(Sigma_bl, "Sigma_BL")
  ativos <- colnames(Sigma_bl)
  n <- length(ativos)

  delta_ef <- delta / bs$s
  w_hedge <- bs$l * as.numeric(beta_L[ativos]) - bs$h * as.numeric(beta_H[ativos])

  Dmat <- delta_ef * Sigma_bl
  dvec <- as.numeric(mu_bl) + delta_ef * as.numeric(Sigma_bl %*% w_hedge)

  Amat <- matrix(1, nrow = n, ncol = 1L)
  bvec <- 1
  meq <- 1L

  if (long_only) {
    Amat <- cbind(Amat, diag(n))
    bvec <- c(bvec, rep(0, n))
  }

  if (liquidity_floor_cdi > 0) {
    cdi_idx <- match("CDI", ativos)
    if (is.na(cdi_idx)) stop("Ativo 'CDI' nao encontrado para aplicar piso de liquidez.")
    v_cdi <- numeric(n)
    v_cdi[cdi_idx] <- 1
    Amat <- cbind(Amat, v_cdi)
    bvec <- c(bvec, liquidity_floor_cdi)
  }

  sol <- quadprog::solve.QP(Dmat = Dmat, dvec = dvec, Amat = Amat, bvec = bvec, meq = meq)
  w <- sol$solution
  if (long_only) {
    w[abs(w) < 1e-10 & w < 0] <- 0
  }
  w <- w / sum(w)
  names(w) <- ativos
  validate_weights_sum(w, "solve_surplus_qp")

  if (liquidity_floor_cdi > 0 && w["CDI"] < liquidity_floor_cdi - 1e-6) {
    stop("Piso de liquidez em CDI violado na solucao QP.")
  }
  w
}

#' Avalia metricas financeiras isoladas (Asset Vol) e do balanco economico (Net Vol).
evaluate_alm_portfolio <- function(
    w,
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
  w <- as.numeric(w[ativos])
  bL <- as.numeric(beta_L[ativos])
  bH <- as.numeric(beta_H[ativos])

  st_fin <- portfolio_stats(w, mu_bl, Sigma_bl, rf_real_usd)

  # Exposicao liquida total do superavit: W_fin*w + H_0*beta_H - L_0*beta_L (dividido por W_fin)
  w_net <- w + bs$h * bH - bs$l * bL
  var_net_sist <- as.numeric(crossprod(w_net, Sigma_bl %*% w_net))
  var_net_idio <- (bs$h * eps_H)^2 + (bs$l * eps_L)^2
  net_vol_W <- sqrt(max(0, var_net_sist + var_net_idio))
  net_vol_S <- net_vol_W / bs$s

  # Tracking error em relacao ao hedge puro (l*beta_L - h*beta_H)
  w_hedge <- bs$l * bL - bs$h * bH
  te_hedge <- sqrt(max(0, as.numeric(crossprod(w - w_hedge, Sigma_bl %*% (w - w_hedge)))))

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

#' Executa o pipeline completo de ALM (Etapa 3) e salva em data/resultados_alm.rda.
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

  alm_cfg <- load_alm_config(alm_config_path, ativos)
  bal_cfg <- alm_cfg$balanco_base
  long_only <- isTRUE(alm_cfg$otimizacao_alm$long_only)
  usar_piso <- isTRUE(alm_cfg$otimizacao_alm$aplicar_piso_liquidez)

  message("[1/4] Auditando fator empirico de consumo BRL em USD Real (r_brl_usd_real)...")
  audit_fator <- audit_brl_consumption_factor(
    retornos_mensais      = retornos_mensais,
    fatores_macro_mensais = diagnosticos_coleta$fatores_macro_mensais,
    ativos                = ativos
  )

  message("[2/4] Calculando balancos patrimoniais, decomposicao fechada e carteiras otimas...")
  regime_keys <- names(alm_cfg$regimes)
  regimes_res <- list()
  balanco_rows <- list()
  decomp_rows  <- list()
  pesos_rows   <- list()
  metricas_rows <- list()
  fluxos_list  <- list()

  max_err_decomp_vs_qp <- 0

  # Linha baseline: BL Puro (sem ALM)
  pesos_rows[["BL_Puro"]] <- as.data.frame(as.list(w_bl_puro), row.names = NULL) |>
    dplyr::mutate(Carteira = "BL_Puro", Regime = "Sem ALM (Mercado Global)", .before = 1L)

  for (rk in regime_keys) {
    reg_cfg <- alm_cfg$regimes[[rk]]
    bs <- compute_balance_sheet(rk, reg_cfg, bal_cfg, ativos)
    stopifnot(isTRUE(bs$solvente), bs$piso_liquidez <= 1)

    fac_cov <- compute_factor_covariance(Sigma_bl, bs$beta_L, bs$beta_H, bs$eps_L, bs$eps_H)
    decomp <- compute_surplus_decomposition(mu_bl, Sigma_bl, delta, bs, bs$beta_L, bs$beta_H)

    # Validacao independente: QP irrestrito sem piso == decomposicao analitica em 3 vetores
    w_qp_uncon <- solve_surplus_qp(
      mu_bl, Sigma_bl, delta, bs, bs$beta_L, bs$beta_H,
      long_only = FALSE, liquidity_floor_cdi = 0
    )
    err_qp <- max(abs(w_qp_uncon - decomp$w_alm_irrestrito))
    stopifnot(err_qp < 1e-10)
    max_err_decomp_vs_qp <- max(max_err_decomp_vs_qp, decomp$err_decomp, err_qp)

    piso_ef <- if (usar_piso) bs$piso_liquidez else 0
    w_alm_qp <- solve_surplus_qp(
      mu_bl, Sigma_bl, delta, bs, bs$beta_L, bs$beta_H,
      long_only = long_only, liquidity_floor_cdi = piso_ef
    )

    ev_bl_no_bal <- evaluate_alm_portfolio(
      w_bl_puro, mu_bl, Sigma_bl, rf_real_usd, bs, bs$beta_L, bs$beta_H, bs$eps_L, bs$eps_H
    )
    ev_alm <- evaluate_alm_portfolio(
      w_alm_qp, mu_bl, Sigma_bl, rf_real_usd, bs, bs$beta_L, bs$beta_H, bs$eps_L, bs$eps_H
    )

    regimes_res[[rk]] <- list(
      bs       = bs,
      fac_cov  = fac_cov,
      decomp   = decomp,
      w_alm_qp = w_alm_qp,
      ev_bl    = ev_bl_no_bal,
      ev_alm   = ev_alm
    )

    balanco_rows[[rk]] <- data.frame(
      Regime_Key        = rk,
      Regime            = bs$regime_nome,
      W_fin_BRL_Mi      = bs$W_fin / 1e6,
      H0_BRL_Mi         = bs$H0 / 1e6,
      L0_BRL_Mi         = bs$L0 / 1e6,
      Superavit_S0_Mi   = bs$S0 / 1e6,
      Razao_h_H_sobre_W = bs$h,
      Razao_l_L_sobre_W = bs$l,
      Razao_s_S_sobre_W = bs$s,
      Gap_JCurve_Mi     = bs$Gap_k / 1e6,
      Piso_CDI          = bs$piso_liquidez,
      Delta_Efetivo     = decomp$delta_efetivo,
      Vol_L_USD_Real    = fac_cov$vol_L_aa,
      Vol_H_USD_Real    = fac_cov$vol_H_aa,
      row.names         = NULL,
      stringsAsFactors  = FALSE
    )

    decomp_rows[[rk]] <- data.frame(
      Regime_Key       = rk,
      Regime           = bs$regime_nome,
      Ativo            = ativos,
      Superavit_BL     = unname(as.numeric(decomp$v_superavit)),
      Hedge_Consumo_L0 = unname(as.numeric(decomp$v_hedge_L)),
      Hedge_Renda_H0   = unname(as.numeric(decomp$v_hedge_H)),
      ALM_Irrestrito   = unname(as.numeric(decomp$w_alm_irrestrito)),
      ALM_Restrito_QP  = unname(as.numeric(w_alm_qp)),
      row.names        = NULL,
      stringsAsFactors = FALSE
    )

    pesos_rows[[rk]] <- as.data.frame(as.list(w_alm_qp), row.names = NULL) |>
      dplyr::mutate(Carteira = paste0("ALM_", rk), Regime = bs$regime_nome, .before = 1L)

    metricas_rows[[paste0(rk, "_bl")]] <- data.frame(
      Regime            = bs$regime_nome,
      Estrategia        = "BL Puro (Sem ALM)",
      Ret_Excesso_Fin   = ev_bl_no_bal$ret_excesso_fin,
      Ret_Real_Fin      = ev_bl_no_bal$ret_real_fin,
      Asset_Vol_aa      = ev_bl_no_bal$asset_volatility,
      Sharpe_Fin        = ev_bl_no_bal$sharpe_fin,
      Net_Vol_sobre_W   = ev_bl_no_bal$net_vol_sobre_W,
      Net_Vol_sobre_S   = ev_bl_no_bal$net_vol_sobre_S,
      TE_vs_Hedge       = ev_bl_no_bal$te_hedge,
      row.names         = NULL,
      stringsAsFactors  = FALSE
    )
    metricas_rows[[paste0(rk, "_alm")]] <- data.frame(
      Regime            = bs$regime_nome,
      Estrategia        = "ALM Otimo (Restrito)",
      Ret_Excesso_Fin   = ev_alm$ret_excesso_fin,
      Ret_Real_Fin      = ev_alm$ret_real_fin,
      Asset_Vol_aa      = ev_alm$asset_volatility,
      Sharpe_Fin        = ev_alm$sharpe_fin,
      Net_Vol_sobre_W   = ev_alm$net_vol_sobre_W,
      Net_Vol_sobre_S   = ev_alm$net_vol_sobre_S,
      TE_vs_Hedge       = ev_alm$te_hedge,
      row.names         = NULL,
      stringsAsFactors  = FALSE
    )

    if (bs$T_H > 0L) {
      fluxos_list[[rk]] <- bs$fluxos_df
    }
  }

  balanco_df    <- dplyr::bind_rows(balanco_rows)
  decomposicao_df <- dplyr::bind_rows(decomp_rows)
  pesos_alm_df  <- dplyr::bind_rows(pesos_rows)
  metricas_alm_df <- dplyr::bind_rows(metricas_rows)
  fluxos_df     <- dplyr::bind_rows(fluxos_list)
  rownames(balanco_df) <- rownames(decomposicao_df) <- rownames(pesos_alm_df) <- NULL
  rownames(metricas_alm_df) <- rownames(fluxos_df) <- NULL

  # Delta-bars: Empreender vs Salario e Salario vs BL Puro
  w_sal <- regimes_res$salario$w_alm_qp
  w_emp <- regimes_res$empreender$w_alm_qp
  delta_regimes_df <- data.frame(
    Ativo               = ativos,
    Salario_menos_BL    = unname(as.numeric(w_sal - w_bl_puro)),
    Empreender_menos_BL = unname(as.numeric(w_emp - w_bl_puro)),
    Empreender_menos_Sal = unname(as.numeric(w_emp - w_sal)),
    row.names           = NULL,
    stringsAsFactors    = FALSE
  )

  message("[3/4] Executando estudos de sensibilidade (Patrimonio, Dolarizacao do Consumo, J-curve)...")

  # --- Sensibilidade 1: Patrimonio Financeiro W_fin ---
  w_seq <- as.numeric(unlist(alm_cfg$sensibilidades$w_fin_seq_brl))
  sens_patrimonio <- dplyr::bind_rows(lapply(c("salario", "empreender"), function(rk) {
    reg_cfg <- alm_cfg$regimes[[rk]]
    dplyr::bind_rows(lapply(w_seq, function(w_val) {
      bs_i <- compute_balance_sheet(rk, reg_cfg, bal_cfg, ativos, w_fin_override = w_val)
      piso_i <- if (usar_piso) bs_i$piso_liquidez else 0
      if (!isTRUE(bs_i$solvente) || piso_i > 1) {
        return(NULL)
      }
      w_i <- solve_surplus_qp(
        mu_bl, Sigma_bl, delta, bs_i, bs_i$beta_L, bs_i$beta_H,
        long_only = long_only, liquidity_floor_cdi = piso_i
      )
      ev_i <- evaluate_alm_portfolio(
        w_i, mu_bl, Sigma_bl, rf_real_usd, bs_i, bs_i$beta_L, bs_i$beta_H, bs_i$eps_L, bs_i$eps_H
      )
      data.frame(
        Regime_Key  = rk,
        Regime      = bs_i$regime_nome,
        W_fin_Mi    = w_val / 1e6,
        Razao_s     = bs_i$s,
        Piso_CDI    = piso_i,
        Net_Vol_S   = ev_i$net_vol_sobre_S,
        Ativo       = ativos,
        Peso        = unname(as.numeric(w_i)),
        row.names   = NULL,
        stringsAsFactors = FALSE
      )
    }))
  }))

  # --- Sensibilidade 2: Dolarizacao do Consumo Minimo (peso USD no passivo L_0) ---
  usd_seq <- as.numeric(unlist(alm_cfg$sensibilidades$peso_consumo_usd_seq))
  sens_dolarizacao <- dplyr::bind_rows(lapply(regime_keys, function(rk) {
    reg_cfg <- alm_cfg$regimes[[rk]]
    dplyr::bind_rows(lapply(usd_seq, function(p_usd) {
      bs_i <- compute_balance_sheet(
        rk, reg_cfg, bal_cfg, ativos, peso_consumo_brl_override = 1 - p_usd
      )
      if (!isTRUE(bs_i$solvente)) return(NULL)
      piso_i <- if (usar_piso) bs_i$piso_liquidez else 0
      w_i <- solve_surplus_qp(
        mu_bl, Sigma_bl, delta, bs_i, bs_i$beta_L, bs_i$beta_H,
        long_only = long_only, liquidity_floor_cdi = piso_i
      )
      data.frame(
        Regime_Key       = rk,
        Regime           = bs_i$regime_nome,
        Peso_Consumo_USD = p_usd,
        Ativo            = ativos,
        Peso             = unname(as.numeric(w_i)),
        row.names        = NULL,
        stringsAsFactors = FALSE
      )
    }))
  }))

  # --- Sensibilidade 3: Duracao da J-curve no regime Empreender (k = 0..4 anos) ---
  j_seq <- as.integer(unlist(alm_cfg$sensibilidades$j_curve_anos_seq))
  sens_jcurve <- dplyr::bind_rows(lapply(j_seq, function(k_val) {
    bs_i <- compute_balance_sheet(
      "empreender", alm_cfg$regimes$empreender, bal_cfg, ativos, j_curve_anos_override = k_val
    )
    piso_i <- if (usar_piso) bs_i$piso_liquidez else 0
    w_i <- solve_surplus_qp(
      mu_bl, Sigma_bl, delta, bs_i, bs_i$beta_L, bs_i$beta_H,
      long_only = long_only, liquidity_floor_cdi = piso_i
    )
    ev_i <- evaluate_alm_portfolio(
      w_i, mu_bl, Sigma_bl, rf_real_usd, bs_i, bs_i$beta_L, bs_i$beta_H, bs_i$eps_L, bs_i$eps_H
    )
    data.frame(
      J_Curve_Anos = k_val,
      H0_Mi        = bs_i$H0 / 1e6,
      S0_Mi        = bs_i$S0 / 1e6,
      Gap_Mi       = bs_i$Gap_k / 1e6,
      Piso_CDI     = piso_i,
      Asset_Vol    = ev_i$asset_volatility,
      Net_Vol_S    = ev_i$net_vol_sobre_S,
      Ativo        = ativos,
      Peso         = unname(as.numeric(w_i)),
      row.names    = NULL,
      stringsAsFactors = FALSE
    )
  }))

  message("[4/4] Salvando data/resultados_alm.rda...")
  resultados_alm <- list(
    config               = alm_cfg,
    ativos               = ativos,
    rf_real_usd          = rf_real_usd,
    delta                = delta,
    w_bl_puro            = w_bl_puro,
    audit_fator_consumo  = audit_fator,
    regimes              = regimes_res,
    balanco_df           = balanco_df,
    decomposicao_df      = decomposicao_df,
    pesos_alm_df         = pesos_alm_df,
    delta_regimes_df     = delta_regimes_df,
    metricas_alm_df      = metricas_alm_df,
    fluxos_df            = fluxos_df,
    sens_patrimonio      = sens_patrimonio,
    sens_dolarizacao     = sens_dolarizacao,
    sens_jcurve          = sens_jcurve,
    max_err_decomp_vs_qp = max_err_decomp_vs_qp
  )

  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  save(resultados_alm, file = output_path, compress = "xz")
  message(sprintf("Concluido! Resultados ALM salvos em: %s", output_path))
  invisible(resultados_alm)
}

if (sys.nframe() == 0L) {
  run_alm_pipeline()
}
