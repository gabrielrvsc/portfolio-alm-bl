# ==============================================================================
# 03_alm_decomposicao.R
# Modelo Fatorial em USD Real (H_0, L_0 e Reserva E_0 em CDI) e Decomposicao
# Analitica Fechada sobre o Patrimonio Investivel W_inv = W_fin - E_0:
#   w_inv* = (S_0/W_inv) w_tan^BL + (L_0/W_inv) beta_L - (H_0/W_inv) beta_H - (E_0/W_inv) e_CDI
# Inclui auditoria empirica do fator cambial-inflacionario r_brl_usd_real.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
})

source("R/02_black_litterman_base.R")

#' Audita o poder explicativo dos 7 ativos negociaveis sobre o fator mensal
#' de consumo brasileiro em USD Real (r_brl_usd_real = (1+IPCA)/((1+PTAX)*(1+CPI_US)) - 1).
audit_brl_consumption_factor <- function(retornos_mensais, fatores_macro_mensais, ativos) {
  df <- dplyr::inner_join(
    retornos_mensais[, c("date", ativos)],
    fatores_macro_mensais[, c("date", "r_brl_usd_real")],
    by = "date"
  )
  stopifnot(nrow(df) == nrow(retornos_mensais), !anyNA(df))

  fml <- stats::as.formula(paste("r_brl_usd_real ~", paste(ativos, collapse = " + ")))
  fit <- stats::lm(fml, data = df)
  sm <- summary(fit)

  list(
    r_squared           = sm$r.squared,
    adj_r_squared       = sm$adj.r.squared,
    coefs               = stats::coef(fit),
    residual_vol_aa     = sm$sigma * sqrt(12),
    vol_brl_usd_real_aa = stats::sd(df$r_brl_usd_real) * sqrt(12)
  )
}

#' Constroi a matriz de covariancia aumentada (n+2) x (n+2) para (ativos, L_consumo, H_humano).
compute_factor_covariance <- function(Sigma_bl, beta_L, beta_H, eps_L, eps_H) {
  Sigma_bl <- validate_psd_matrix(Sigma_bl, "Sigma_BL")
  ativos <- colnames(Sigma_bl)
  bL <- as.numeric(beta_L[ativos])
  bH <- as.numeric(beta_H[ativos])

  cov_fin_L <- as.numeric(Sigma_bl %*% bL)
  cov_fin_H <- as.numeric(Sigma_bl %*% bH)
  var_L <- as.numeric(crossprod(bL, Sigma_bl %*% bL)) + eps_L^2
  var_H <- as.numeric(crossprod(bH, Sigma_bl %*% bH)) + eps_H^2
  cov_LH <- as.numeric(crossprod(bL, Sigma_bl %*% bH))

  n <- length(ativos)
  Sigma_aug <- matrix(0, nrow = n + 2L, ncol = n + 2L)
  Sigma_aug[seq_len(n), seq_len(n)] <- Sigma_bl
  Sigma_aug[seq_len(n), n + 1L] <- cov_fin_L
  Sigma_aug[n + 1L, seq_len(n)] <- cov_fin_L
  Sigma_aug[seq_len(n), n + 2L] <- cov_fin_H
  Sigma_aug[n + 2L, seq_len(n)] <- cov_fin_H
  Sigma_aug[n + 1L, n + 1L] <- var_L
  Sigma_aug[n + 2L, n + 2L] <- var_H
  Sigma_aug[n + 1L, n + 2L] <- cov_LH
  Sigma_aug[n + 2L, n + 1L] <- cov_LH

  nomes <- c(ativos, "L_consumo", "H_humano")
  dimnames(Sigma_aug) <- list(nomes, nomes)

  active_idx <- if (var_H > 1e-12) seq_len(n + 2L) else seq_len(n + 1L)
  validate_psd_matrix(Sigma_aug[active_idx, active_idx, drop = FALSE], "Sigma_aug")

  vol_L <- sqrt(var_L)
  vol_H <- sqrt(var_H)
  corr_LH <- if (vol_L > 1e-12 && vol_H > 1e-12) cov_LH / (vol_L * vol_H) else 0

  list(
    Sigma_aug = Sigma_aug,
    vol_L_aa  = vol_L,
    vol_H_aa  = vol_H,
    corr_LH   = corr_LH
  )
}

#' Calcula a decomposicao analitica fechada sobre o patrimonio investivel W_inv = W_fin - E_0:
#'   w_inv* = s_inv * w_tan^BL + l_inv * beta_L - h_inv * beta_H - e_inv * e_CDI
compute_surplus_decomposition <- function(mu_bl, Sigma_bl, delta, bs, beta_L, beta_H) {
  if (!isTRUE(bs$solvente) || bs$S0 <= 0) {
    stop(sprintf("Regime '%s' insolvente (S_0 <= 0).", bs$regime_key))
  }
  if (bs$W_inv <= 0) {
    stop(sprintf("Regime '%s' sem patrimonio investivel positivo (W_inv <= 0).", bs$regime_key))
  }

  Sigma_bl <- validate_psd_matrix(Sigma_bl, "Sigma_BL")
  ativos <- colnames(Sigma_bl)
  bL <- as.numeric(beta_L[ativos])
  bH <- as.numeric(beta_H[ativos])
  e_cdi <- as.numeric(ativos == "CDI")
  names(bL) <- names(bH) <- names(e_cdi) <- ativos

  # 1. Carteira tangente Black-Litterman (1'w = 1)
  w_tan_bl <- solve_bl_unconstrained(mu_bl, Sigma_bl, delta, budget_constraint = TRUE)

  # 2. Os 4 vetores da decomposicao sobre W_inv
  v_superavit <- bs$s_inv * w_tan_bl
  v_hedge_L   <- bs$l_inv * bL
  v_hedge_H   <- -bs$h_inv * bH
  v_reserva_E <- -bs$e_inv * e_cdi

  Sigma_inv <- solve(Sigma_bl)
  ones <- rep(1, length(ativos))
  S_inv_1 <- as.numeric(Sigma_inv %*% ones)
  w_min_var <- S_inv_1 / sum(S_inv_1)
  names(w_min_var) <- ativos

  soma_parcial <- sum(v_superavit + v_hedge_L + v_hedge_H + v_reserva_E)
  v_ajuste_orc <- (1 - soma_parcial) * w_min_var

  w_inv_irrestrito <- v_superavit + v_hedge_L + v_hedge_H + v_reserva_E + v_ajuste_orc
  validate_weights_sum(w_inv_irrestrito, "w_inv_irrestrito")

  # 3. Validacao independente direta via Lagrange sobre W_inv (delta_ef = delta / s_inv)
  delta_ef <- delta / bs$s_inv
  w_hedge_inv <- bs$l_inv * bL - bs$h_inv * bH - bs$e_inv * e_cdi
  mu_eff <- as.numeric(mu_bl) + delta_ef * as.numeric(Sigma_bl %*% w_hedge_inv)
  w_lagrange_direto <- solve_bl_unconstrained(mu_eff, Sigma_bl, delta_ef, budget_constraint = TRUE)
  err_decomp <- max(abs(w_inv_irrestrito - w_lagrange_direto))
  if (err_decomp > 1e-10) {
    stop(sprintf("Divergencia entre decomposicao analitica e Lagrange direto (%.3e).", err_decomp))
  }

  list(
    w_tan_bl         = w_tan_bl,
    v_superavit      = v_superavit,
    v_hedge_L        = v_hedge_L,
    v_hedge_H        = v_hedge_H,
    v_reserva_E      = v_reserva_E,
    v_ajuste_orc     = v_ajuste_orc,
    w_inv_irrestrito = w_inv_irrestrito,
    w_hedge_inv      = w_hedge_inv,
    delta_efetivo    = delta_ef,
    err_decomp       = err_decomp
  )
}
