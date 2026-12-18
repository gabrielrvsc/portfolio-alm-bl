# ==============================================================================
# 01_balanco_patrimonial.R
# Modulo de Balanco Patrimonial Ampliado para Personal ALM:
# - Valor presente do passivo de consumo minimo L_0 (BRL + USD) e vetor beta_L
# - Valor presente do capital humano H_0 nos regimes (Salario vs. Empreender)
# - Superavit economico S_0 = W_fin + H_0 - L_0 (com verificacao de solvencia)
# - Deficit da J-curve (Gap_k) e piso minimo de liquidez em CDI (Gap_k / W_fin)
# ==============================================================================

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
})

source("R/00_utils.R")

#' Carrega e valida as premissas de ALM a partir de config/alm_scenarios.yaml.
load_alm_config <- function(path = "config/alm_scenarios.yaml", ativos) {
  if (!file.exists(path)) {
    stop(sprintf("Arquivo de cenarios ALM nao encontrado: %s", path))
  }
  cfg <- yaml::read_yaml(path)

  bal <- cfg$balanco_base
  if (is.null(bal) || as.numeric(bal$w_fin_brl) <= 0 || as.numeric(bal$consumo_mensal_brl) <= 0) {
    stop("balanco_base invalido: w_fin_brl e consumo_mensal_brl devem ser positivos.")
  }
  p_brl <- as.numeric(bal$peso_consumo_brl)
  if (!is.finite(p_brl) || p_brl < 0 || p_brl > 1) {
    stop("balanco_base$peso_consumo_brl deve estar entre 0 e 1.")
  }
  frac_cdi <- as.numeric(bal$passivo_consumo$fracao_cdi_na_parcela_brl)
  frac_ntnb <- as.numeric(bal$passivo_consumo$fracao_ntnb_na_parcela_brl)
  if (abs((frac_cdi + frac_ntnb) - 1) > 1e-6) {
    stop("fracao_cdi_na_parcela_brl + fracao_ntnb_na_parcela_brl deve somar 1.")
  }

  for (reg_name in names(cfg$regimes)) {
    reg <- cfg$regimes[[reg_name]]
    bh <- unlist(reg$beta_H)
    if (!setequal(names(bh), ativos)) {
      stop(sprintf("beta_H do regime '%s' deve conter exatamente os 7 ativos canonicos.", reg_name))
    }
    cfg$regimes[[reg_name]]$beta_H_vec <- as.numeric(bh[ativos])
    names(cfg$regimes[[reg_name]]$beta_H_vec) <- ativos
  }

  cfg
}

#' Calcula o valor presente de um fluxo de caixa anual (t = 1..T) a taxa real r.
pv_cashflows <- function(cf, rate) {
  if (length(cf) == 0L) return(0)
  t_idx <- seq_along(cf)
  sum(as.numeric(cf) / (1 + as.numeric(rate))^t_idx)
}

#' Constroi a serie anual de renda liquida do trabalho Y_1..Y_TH.
build_income_stream <- function(regime_cfg, bal_cfg = NULL, j_curve_anos_override = NULL) {
  T_H <- as.integer(regime_cfg$horizonte_anos)
  if (T_H <= 0L) return(numeric(0))

  steady <- as.numeric(regime_cfg$renda_anual_steady_brl)

  if (is.null(j_curve_anos_override)) {
    j_cf <- as.numeric(unlist(regime_cfg$fluxo_j_curve_brl))
    if (length(j_cf) == 0L) return(rep(steady, T_H))
    if (length(j_cf) >= T_H) return(j_cf[seq_len(T_H)])
    return(c(j_cf, rep(steady, T_H - length(j_cf))))
  }

  k <- as.integer(j_curve_anos_override)
  if (k <= 0L) return(rep(steady, T_H))

  c_bar <- as.numeric(bal_cfg$consumo_mensal_brl) * 12
  j_phase <- if (k == 1L) 0 else seq(0, 0.75 * c_bar, length.out = k)
  cf <- rep(steady, T_H)
  n_j <- min(k, T_H)
  cf[seq_len(n_j)] <- j_phase[seq_len(n_j)]
  if (T_H > k) {
    cf[k + 1L] <- min(steady, 0.57 * steady)
  }
  cf
}

#' Calcula o valor presente do passivo de consumo L_0 e o vetor de hedge beta_L.
compute_liability_pv <- function(bal_cfg, ativos, peso_consumo_brl_override = NULL) {
  c_bar_anual <- as.numeric(bal_cfg$consumo_mensal_brl) * 12
  T_L <- as.integer(bal_cfg$horizonte_consumo_anos)
  w_brl_nom <- if (is.null(peso_consumo_brl_override)) {
    as.numeric(bal_cfg$peso_consumo_brl)
  } else {
    as.numeric(peso_consumo_brl_override)
  }
  if (!is.finite(w_brl_nom) || w_brl_nom < 0 || w_brl_nom > 1) {
    stop("peso_consumo_brl deve estar entre 0 e 1.")
  }

  L_brl <- pv_cashflows(rep(w_brl_nom * c_bar_anual, T_L), as.numeric(bal_cfg$taxa_desconto_L_brl))
  L_usd <- pv_cashflows(rep((1 - w_brl_nom) * c_bar_anual, T_L), as.numeric(bal_cfg$taxa_desconto_L_usd))
  L0 <- L_brl + L_usd
  w_L_brl <- L_brl / L0

  frac_cdi  <- as.numeric(bal_cfg$passivo_consumo$fracao_cdi_na_parcela_brl)
  frac_ntnb <- as.numeric(bal_cfg$passivo_consumo$fracao_ntnb_na_parcela_brl)

  beta_L <- stats::setNames(numeric(length(ativos)), ativos)
  beta_L["CDI"]      <- frac_cdi * w_L_brl
  beta_L["NTNB"]     <- frac_ntnb * w_L_brl
  beta_L["US_Bonds"] <- 1 - w_L_brl
  validate_weights_sum(beta_L, "beta_L")

  list(
    C_bar_anual      = c_bar_anual,
    T_L              = T_L,
    peso_consumo_brl = w_brl_nom,
    L_brl            = L_brl,
    L_usd            = L_usd,
    L0               = L0,
    w_L_brl          = w_L_brl,
    beta_L           = beta_L,
    eps_L            = as.numeric(bal_cfg$passivo_consumo$vol_idiossincratica_L)
  )
}

#' Calcula o balanco patrimonial completo (W_fin, H_0, L_0, S_0 e Gap_k) para um regime.
compute_balance_sheet <- function(
    regime_key,
    regime_cfg,
    bal_cfg,
    ativos,
    w_fin_override            = NULL,
    peso_consumo_brl_override = NULL,
    j_curve_anos_override     = NULL
) {
  liab <- compute_liability_pv(bal_cfg, ativos, peso_consumo_brl_override)

  W_fin <- if (!is.null(w_fin_override)) {
    as.numeric(w_fin_override)
  } else if (!is.null(regime_cfg$w_fin_override_brl)) {
    as.numeric(regime_cfg$w_fin_override_brl)
  } else {
    as.numeric(bal_cfg$w_fin_brl)
  }

  cf_H <- build_income_stream(regime_cfg, bal_cfg, j_curve_anos_override)
  T_H <- length(cf_H)
  H0 <- pv_cashflows(cf_H, as.numeric(regime_cfg$taxa_desconto_H))

  S0 <- W_fin + H0 - liab$L0
  l <- liab$L0 / W_fin
  h <- H0 / W_fin
  s <- S0 / W_fin

  # Deficit da J-curve: soma descontada de max(0, C_bar - Y_t) durante fase de renda baixa
  if (T_H > 0L) {
    deficits <- pmax(0, liab$C_bar_anual - cf_H)
    Gap_k <- pv_cashflows(deficits, as.numeric(regime_cfg$taxa_desconto_gap))
  } else {
    deficits <- numeric(0)
    Gap_k <- 0
  }
  piso_liquidez <- Gap_k / W_fin

  T_max <- max(liab$T_L, T_H)
  y_vec <- numeric(T_max)
  if (T_H > 0L) y_vec[seq_len(T_H)] <- cf_H
  c_vec <- rep(liab$C_bar_anual, T_max)

  fluxos_df <- data.frame(
    Regime_Key = regime_key,
    Regime     = regime_cfg$nome,
    Ano        = seq_len(T_max),
    Renda_BRL  = y_vec,
    Consumo_BRL = c_vec,
    Fluxo_Liq  = y_vec - c_vec,
    row.names  = NULL,
    stringsAsFactors = FALSE
  )

  list(
    regime_key       = regime_key,
    regime_nome      = regime_cfg$nome,
    W_fin            = W_fin,
    C_bar_anual      = liab$C_bar_anual,
    T_L              = liab$T_L,
    T_H              = T_H,
    peso_consumo_brl = liab$peso_consumo_brl,
    L_brl            = liab$L_brl,
    L_usd            = liab$L_usd,
    L0               = liab$L0,
    w_L_brl          = liab$w_L_brl,
    beta_L           = liab$beta_L,
    eps_L            = liab$eps_L,
    H0               = H0,
    beta_H           = regime_cfg$beta_H_vec,
    eps_H            = as.numeric(regime_cfg$vol_idiossincratica_H),
    S0               = S0,
    l                = l,
    h                = h,
    s                = s,
    Gap_k            = Gap_k,
    piso_liquidez    = piso_liquidez,
    solvente         = (S0 > 0),
    fluxos_df        = fluxos_df
  )
}
