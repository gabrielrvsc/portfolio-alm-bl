# ==============================================================================
# 01_balanco_patrimonial.R
# Modulo de Balanco Patrimonial Ampliado para Personal ALM (Ciclo de Vida):
# - Curvas flexiveis de renda real por idade (J-curve + rampa, 2 estagios, g constante)
# - Passivo de consumo minimo L_0 (peso BRL configuravel por perfil) e vetor beta_L
# - Separacao Cash Bucket: W_fin = E_0 (Reserva CDI) + W_inv (patrimonio investivel)
# - Superavit economico S_0 = W_fin + H_0 - L_0 (com verificacao de solvencia)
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

    rp_brl <- as.numeric(reg$peso_consumo_brl %||% p_brl)
    if (!is.finite(rp_brl) || rp_brl < 0 || rp_brl > 1) {
      stop(sprintf("peso_consumo_brl invalido no regime '%s'.", reg_name))
    }
    cfg$regimes[[reg_name]]$peso_consumo_brl <- rp_brl
  }

  cfg
}

#' Calcula o valor presente de um fluxo de caixa anual (t = 1..T) a taxa real r.
pv_cashflows <- function(cf, rate) {
  if (length(cf) == 0L) return(0)
  t_idx <- seq_along(cf)
  sum(as.numeric(cf) / (1 + as.numeric(rate))^t_idx)
}

#' Constroi a serie anual de renda liquida do trabalho conforme o tipo de curva do perfil.
build_income_stream <- function(regime_cfg) {
  idade_atual <- as.integer(regime_cfg$idade_atual)
  idade_apos  <- as.integer(regime_cfg$idade_aposentadoria)
  T_H <- max(0L, idade_apos - idade_atual)
  tipo <- regime_cfg$tipo_curva %||% "aposentado"

  if (T_H <= 0L || identical(tipo, "aposentado")) {
    return(numeric(0))
  }

  if (identical(tipo, "crescimento_constante")) {
    y0 <- as.numeric(regime_cfg$renda_inicial_anual_brl)
    g  <- as.numeric(regime_cfg$crescimento_real_anual %||% 0)
    return(y0 * (1 + g)^(seq_len(T_H) - 1L))
  }

  if (identical(tipo, "exponencial_dois_estagios")) {
    y0    <- as.numeric(regime_cfg$renda_inicial_anual_brl)
    y1    <- as.numeric(regime_cfg$renda_alvo_transicao_brl)
    g_pos <- as.numeric(regime_cfg$crescimento_real_pos_transicao %||% 0)
    id_tr <- as.integer(regime_cfg$idade_transicao)

    n1 <- min(T_H, max(1L, id_tr - idade_atual))
    n2 <- T_H - n1
    part1 <- if (n1 == 1L) y0 else y0 * (y1 / y0)^((seq_len(n1) - 1L) / (n1 - 1L))
    part2 <- if (n2 > 0L) y1 * (1 + g_pos)^seq_len(n2) else numeric(0)
    return(c(part1, part2))
  }

  if (identical(tipo, "j_curve_rampa_crescimento")) {
    j_cf  <- as.numeric(unlist(regime_cfg$fluxo_j_curve_brl))
    y1    <- as.numeric(regime_cfg$renda_alvo_transicao_brl)
    g_pos <- as.numeric(regime_cfg$crescimento_real_pos_transicao %||% 0)
    id_tr <- as.integer(regime_cfg$idade_transicao)

    n1 <- min(T_H, max(length(j_cf), id_tr - idade_atual))
    n2 <- T_H - n1
    n_ramp <- max(0L, n1 - length(j_cf))
    if (n_ramp > 0L) {
      y_last_j <- if (length(j_cf) > 0L) tail(j_cf, 1L) else 0
      step <- (y1 - y_last_j) / (n_ramp + 1L)
      ramp <- seq(from = y_last_j + step, to = y1, length.out = n_ramp)
    } else {
      ramp <- numeric(0)
    }
    part1 <- c(j_cf, ramp)[seq_len(n1)]
    part2 <- if (n2 > 0L) y1 * (1 + g_pos)^seq_len(n2) else numeric(0)
    return(c(part1, part2))
  }

  stop(sprintf("tipo_curva desconhecido: '%s'.", tipo))
}

#' Constroi a serie anual de consumo minimo real (C_t) com interpolacao por ciclo de vida.
build_consumption_stream <- function(regime_cfg) {
  idade_atual <- as.integer(regime_cfg$idade_atual)
  idade_apos  <- as.integer(regime_cfg$idade_aposentadoria)
  idade_vida  <- as.integer(regime_cfg$idade_horizonte_vida)
  T_L <- max(1L, idade_vida - idade_atual)
  idades <- idade_atual + seq_len(T_L) - 1L

  c_ini  <- as.numeric(regime_cfg$consumo_mensal_brl)
  c_apos <- as.numeric(regime_cfg$consumo_mensal_aposentadoria_brl %||% c_ini)
  id_pico <- regime_cfg$idade_pico_consumo
  c_pico  <- regime_cfg$consumo_mensal_pico_brl

  if (!is.null(id_pico) && !is.null(c_pico) && idade_atual < as.integer(id_pico)) {
    id_pico <- as.integer(id_pico)
    c_pico  <- as.numeric(c_pico)
    c_mensal <- ifelse(
      idades <= id_pico,
      c_ini + (c_pico - c_ini) * (idades - idade_atual) / (id_pico - idade_atual),
      ifelse(
        idades <= idade_apos & idade_apos > id_pico,
        c_pico + (c_apos - c_pico) * (idades - id_pico) / (idade_apos - id_pico),
        c_apos
      )
    )
  } else if (idade_atual < idade_apos) {
    c_mensal <- ifelse(
      idades <= idade_apos,
      c_ini + (c_apos - c_ini) * (idades - idade_atual) / (idade_apos - idade_atual),
      c_apos
    )
  } else {
    c_mensal <- rep(c_apos, T_L)
  }

  as.numeric(c_mensal) * 12
}

#' Calcula o valor presente do passivo de consumo L_0 (curva C_t) e o vetor de hedge beta_L.
compute_liability_pv <- function(bal_cfg, regime_cfg, ativos, peso_consumo_brl_override = NULL) {
  cf_C <- build_consumption_stream(regime_cfg)
  T_L <- length(cf_C)
  c_ini_anual <- cf_C[1L]

  w_brl_nom <- if (is.null(peso_consumo_brl_override)) {
    as.numeric(regime_cfg$peso_consumo_brl %||% bal_cfg$peso_consumo_brl)
  } else {
    as.numeric(peso_consumo_brl_override)
  }
  if (!is.finite(w_brl_nom) || w_brl_nom < 0 || w_brl_nom > 1) {
    stop("peso_consumo_brl deve estar entre 0 e 1.")
  }

  L_brl <- pv_cashflows(w_brl_nom * cf_C, as.numeric(bal_cfg$taxa_desconto_L_brl))
  L_usd <- pv_cashflows((1 - w_brl_nom) * cf_C, as.numeric(bal_cfg$taxa_desconto_L_usd))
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
    cf_C             = cf_C,
    C_inicial_anual  = c_ini_anual,
    C_bar_anual      = c_ini_anual,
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

#' Calcula o balanco patrimonial completo com Cash Bucket (W_fin = E_0 + W_inv).
compute_balance_sheet <- function(
    regime_key,
    regime_cfg,
    bal_cfg,
    ativos,
    w_fin_override            = NULL,
    peso_consumo_brl_override = NULL
) {
  liab <- compute_liability_pv(bal_cfg, regime_cfg, ativos, peso_consumo_brl_override)

  W_fin <- if (!is.null(w_fin_override)) {
    as.numeric(w_fin_override)
  } else {
    as.numeric(regime_cfg$w_fin_brl)
  }

  idade_atual <- as.integer(regime_cfg$idade_atual)
  cf_H <- build_income_stream(regime_cfg)
  T_H <- length(cf_H)
  H0 <- pv_cashflows(cf_H, as.numeric(regime_cfg$taxa_desconto_H))

  S0 <- W_fin + H0 - liab$L0

  # Deficit da J-curve e Reserva de Emergencia em CDI (Cash Bucket E_0)
  if (T_H > 0L) {
    c_for_H <- liab$cf_C[seq_len(min(T_H, length(liab$cf_C)))]
    if (length(c_for_H) < T_H) {
      c_for_H <- c(c_for_H, rep(tail(liab$cf_C, 1L), T_H - length(c_for_H)))
    }
    deficits <- pmax(0, c_for_H - cf_H)
    Gap_k <- pv_cashflows(deficits, as.numeric(regime_cfg$taxa_desconto_gap))
  } else {
    Gap_k <- 0
  }
  meses_emerg <- as.numeric(regime_cfg$meses_reserva_emergencia %||% 0)
  Reserva_Emerg <- meses_emerg * (liab$cf_C[1L] / 12)
  E0 <- max(Gap_k, Reserva_Emerg)
  W_inv <- W_fin - E0

  # Razoes sobre W_fin (consolidado) e sobre W_inv (patrimonio investivel)
  l <- liab$L0 / W_fin
  h <- H0 / W_fin
  s <- S0 / W_fin
  frac_E0 <- min(1, max(0, E0 / W_fin))
  frac_Winv <- 1 - frac_E0

  if (W_inv > 0) {
    l_inv <- liab$L0 / W_inv
    h_inv <- H0 / W_inv
    e_inv <- E0 / W_inv
    s_inv <- S0 / W_inv
  } else {
    l_inv <- h_inv <- e_inv <- s_inv <- NA_real_
  }

  T_max <- max(liab$T_L, T_H)
  y_vec <- numeric(T_max)
  if (T_H > 0L) y_vec[seq_len(T_H)] <- cf_H
  c_vec <- numeric(T_max)
  c_vec[seq_len(length(liab$cf_C))] <- liab$cf_C
  if (T_max > length(liab$cf_C)) {
    c_vec[(length(liab$cf_C) + 1L):T_max] <- tail(liab$cf_C, 1L)
  }

  fluxos_df <- data.frame(
    Regime_Key  = regime_key,
    Regime      = regime_cfg$nome,
    Ano         = seq_len(T_max),
    Idade       = idade_atual + seq_len(T_max) - 1L,
    Renda_BRL   = y_vec,
    Consumo_BRL = c_vec,
    Fluxo_Liq   = y_vec - c_vec,
    row.names   = NULL,
    stringsAsFactors = FALSE
  )

  list(
    regime_key       = regime_key,
    regime_nome      = regime_cfg$nome,
    idade_atual      = idade_atual,
    W_fin            = W_fin,
    E0               = E0,
    W_inv            = W_inv,
    frac_E0          = frac_E0,
    frac_Winv        = frac_Winv,
    meses_emerg      = meses_emerg,
    Reserva_Emerg    = Reserva_Emerg,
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
    l_inv            = l_inv,
    h_inv            = h_inv,
    e_inv            = e_inv,
    s_inv            = s_inv,
    Gap_k            = Gap_k,
    solvente         = (S0 > 0),
    fluxos_df        = fluxos_df
  )
}
