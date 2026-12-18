# ==============================================================================
# 03_alm_decomposicao.R
# Modelo Fatorial em USD Real (H_0 e L_0) e Decomposicao Analitica Fechada:
#   w_ALM* = (S_0 / W_fin) w_tan^BL + (L_0 / W_fin) beta_L - (H_0 / W_fin) beta_H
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
    r_squared          = sm$r.squared,
    adj_r_squared      = sm$adj.r.squared,
    coefs              = stats::coef(fit),
    residual_vol_aa    = sm$sigma * sqrt(12),
    vol_brl_usd_real_aa = stats::sd(df$r_brl_usd_real) * sqrt(12)
  )
}

#' Constroi a matriz de covariancia aumentada (n+2) x (n+2) para (ativos, L_consumo, H_humano)
#' assumindo R_L = beta_L' R_fin + eps_L e R_H = beta_H' R_fin + eps_H com choques ortogonais.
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

  # Validar bloco ativo positivo-definido (H_humano pode ser exatamente zero quando H_0 = 0)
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

#' Calcula a decomposicao analitica fechada do Surplus Black-Litterman em 3 vetores:
#' w_ALM* = s * w_tan^BL + l * beta_L - h * beta_H (+ ajuste orcamentario exato se sum != 1)
compute_surplus_decomposition <- function(mu_bl, Sigma_bl, delta, bs, beta_L, beta_H) {
  if (!isTRUE(bs$solvente) || bs$s <= 0) {
    stop(sprintf("Regime '%s' insolvente (S_0 <= 0); otimizacao de superavit indefinida.", bs$regime_key))
  }
  Sigma_bl <- validate_psd_matrix(Sigma_bl, "Sigma_BL")
  ativos <- colnames(Sigma_bl)
  bL <- as.numeric(beta_L[ativos])
  bH <- as.numeric(beta_H[ativos])
  names(bL) <- ativos
  names(bH) <- ativos

  # 1. Carteira tangente Black-Litterman (1'w = 1)
  w_tan_bl <- solve_bl_unconstrained(mu_bl, Sigma_bl, delta, budget_constraint = TRUE)

  # 2. Os 3 vetores da decomposicao economica
  v_superavit <- bs$s * w_tan_bl
  v_hedge_L   <- bs$l * bL
  v_hedge_H   <- -bs$h * bH

  # Termo de ajuste orcamentario (exatamente zero quando sum(bL) == sum(bH) == 1)
  Sigma_inv <- solve(Sigma_bl)
  ones <- rep(1, length(ativos))
  S_inv_1 <- as.numeric(Sigma_inv %*% ones)
  w_min_var <- S_inv_1 / sum(S_inv_1)
  names(w_min_var) <- ativos

  soma_parcial <- sum(v_superavit + v_hedge_L + v_hedge_H)
  v_ajuste_orc <- (1 - soma_parcial) * w_min_var

  w_alm_irrestrito <- v_superavit + v_hedge_L + v_hedge_H + v_ajuste_orc
  validate_weights_sum(w_alm_irrestrito, "w_alm_irrestrito")

  # 3. Verificacao independente direta via Lagrange da utilidade do superavit (delta_ef = delta / s)
  delta_ef <- delta / bs$s
  w_hedge <- bs$l * bL - bs$h * bH
  mu_eff <- as.numeric(mu_bl) + delta_ef * as.numeric(Sigma_bl %*% w_hedge)
  w_lagrange_direto <- solve_bl_unconstrained(mu_eff, Sigma_bl, delta_ef, budget_constraint = TRUE)
  err_decomp <- max(abs(w_alm_irrestrito - w_lagrange_direto))
  if (err_decomp > 1e-10) {
    stop(sprintf("Divergencia entre decomposicao em 3 vetores e Lagrange direto (%.3e).", err_decomp))
  }

  list(
    w_tan_bl         = w_tan_bl,
    v_superavit      = v_superavit,
    v_hedge_L        = v_hedge_L,
    v_hedge_H        = v_hedge_H,
    v_ajuste_orc     = v_ajuste_orc,
    w_alm_irrestrito = w_alm_irrestrito,
    delta_efetivo    = delta_ef,
    err_decomp       = err_decomp
  )
}
