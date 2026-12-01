# ==============================================================================
# ==============================================================================
# 00_utils.R
# Funcoes auxiliares compartilhadas de validacao matricial, leitura de YAML,
# estatisticas de portfolio e paleta institucional.
# ==============================================================================

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
})

# Paleta institucional alinhada a referencia historica (report.html)
BBM_PALETTE <- c(
  CDI           = "#58595b",
  NTNB          = "#308155",
  Bolsa_BR      = "#9e1b32",
  SP500_ex_Mag7 = "#8594bc",
  Mag7          = "#003b77",
  US_Bonds      = "#6c4f8c",
  Bitcoin       = "#d68d2a"
)

#' Valida simetria e positividade-definida de uma matriz de covariancia.
#'
#' @param mat Matriz quadrada numerica.
#' @param name Nome descritivo para mensagens de erro.
#' @param tol Tolerancia minima para o menor autovalor e assimetria numerica.
#' @return Matriz exatamente simetrizada: (mat + t(mat)) / 2.
validate_psd_matrix <- function(mat, name = "Sigma", tol = 1e-10) {
  if (!is.matrix(mat) || nrow(mat) != ncol(mat)) {
    stop(sprintf("Matriz '%s' deve ser quadrada.", name))
  }
  if (anyNA(mat) || any(!is.finite(mat))) {
    stop(sprintf("Matriz '%s' contem NAs ou valores nao finitos.", name))
  }
  asym <- max(abs(mat - t(mat)))
  if (asym > 1e-6) {
    stop(sprintf("Matriz '%s' nao eh simetrica (assimetria maxima = %.3e).", name, asym))
  }
  mat_sym <- 0.5 * (mat + t(mat))
  eigs <- eigen(mat_sym, symmetric = TRUE, only.values = TRUE)$values
  if (min(eigs) <= tol) {
    stop(sprintf("Matriz '%s' nao eh positiva-definida (menor autovalor = %.3e).", name, min(eigs)))
  }
  mat_sym
}

#' Valida que um vetor de pesos soma exatamente 1 dentro da tolerancia.
validate_weights_sum <- function(w, name = "w", tol = 1e-8) {
  s <- sum(w)
  if (abs(s - 1) > tol) {
    stop(sprintf("Vetor de pesos '%s' soma %.10f (esperado = 1).", name, s))
  }
  invisible(TRUE)
}

#' Carrega e valida as premissas do arquivo YAML.
#'
#' @param path Caminho para config/assumptions.yaml.
#' @return Lista validada com premissas do projeto.
load_assumptions <- function(path = "config/assumptions.yaml") {
  if (!file.exists(path)) {
    stop(sprintf("Arquivo de premissas nao encontrado: %s", path))
  }
  cfg <- yaml::read_yaml(path)

  ativos <- unlist(cfg$universo$ativos, use.names = FALSE)
  if (length(ativos) < 2L) {
    stop("Configuracao 'universo$ativos' deve conter pelo menos 2 ativos.")
  }

  bm <- cfg$black_litterman$benchmark
  if (is.null(bm) || is.null(bm$method)) {
    stop("Configuracao 'black_litterman$benchmark' deve estar definida.")
  }
  if (!bm$method %in% c("risk_parity", "brl_usd_split")) {
    stop("benchmark$method deve ser 'risk_parity' ou 'brl_usd_split'.")
  }
  peso_brl <- as.numeric(bm$peso_brl %||% 0.70)
  if (!is.finite(peso_brl) || peso_brl < 0 || peso_brl > 1) {
    stop("benchmark$peso_brl deve estar entre 0 e 1.")
  }
  peso_consumo_brl <- as.numeric(bm$peso_consumo_brl %||% 0.65)
  if (!is.finite(peso_consumo_brl) || peso_consumo_brl < 0 || peso_consumo_brl > 1) {
    stop("benchmark$peso_consumo_brl deve estar entre 0 e 1.")
  }
  ativos_brl <- unlist(bm$ativos_brl, use.names = FALSE)
  ativos_usd <- unlist(bm$ativos_usd, use.names = FALSE)
  if (length(intersect(ativos_brl, ativos_usd)) > 0L ||
      !setequal(c(ativos_brl, ativos_usd), ativos)) {
    stop("ativos_brl e ativos_usd devem formar uma particao exata de 'universo$ativos'.")
  }

  if (!is.null(cfg$otimizacao$upper_bounds)) {
    ub <- unlist(cfg$otimizacao$upper_bounds)
    if (!setequal(names(ub), ativos)) {
      stop("Nomes em 'otimizacao$upper_bounds' devem coincidir com 'universo$ativos'.")
    }
    ub <- ub[ativos]
    if (sum(ub) < 1) {
      stop("Soma de 'upper_bounds' eh menor que 1; problema de otimizacao seria infactivel.")
    }
    cfg$otimizacao$upper_bounds_vec <- ub
  }

  cfg$universo$ativos_vec <- ativos
  cfg$black_litterman$benchmark$peso_brl <- peso_brl
  cfg$black_litterman$benchmark$peso_consumo_brl <- peso_consumo_brl
  cfg$black_litterman$benchmark$ativos_brl_vec <- ativos_brl
  cfg$black_litterman$benchmark$ativos_usd_vec <- ativos_usd

  # Validacao opcional do fator soberano Brasil (CDS)
  sov <- cfg$risco_soberano_br
  if (is.null(sov)) {
    cfg$risco_soberano_br <- list(
      ativo        = FALSE,
      cds_5y_bps   = 0,
      lgd_local    = 0.25,
      kappa_fisico = 0.50,
      cargas_vec   = stats::setNames(numeric(length(ativos)), ativos)
    )
  } else {
    cargas <- unlist(sov$cargas)
    if (!setequal(names(cargas), ativos)) {
      stop("Nomes em 'risco_soberano_br$cargas' devem coincidir com 'universo$ativos'.")
    }
    cds_bps <- as.numeric(sov$cds_5y_bps %||% 0)
    lgd <- as.numeric(sov$lgd_local %||% 0.25)
    kappa <- as.numeric(sov$kappa_fisico %||% 0.50)
    if (cds_bps < 0 || lgd <= 0 || lgd > 1 || kappa <= 0 || kappa > 1) {
      stop("Parametros de 'risco_soberano_br' fora do intervalo valido.")
    }
    cfg$risco_soberano_br$ativo <- isTRUE(sov$ativo)
    cfg$risco_soberano_br$cds_5y_bps <- cds_bps
    cfg$risco_soberano_br$lgd_local <- lgd
    cfg$risco_soberano_br$kappa_fisico <- kappa
    cfg$risco_soberano_br$cargas_vec <- as.numeric(cargas[ativos])
    names(cfg$risco_soberano_br$cargas_vec) <- ativos
  }

  cfg
}

#' Aplica ajuste opcional de risco soberano Brasil calibrado pelo CDS 5 anos:
#' sigma_sov = sqrt(kappa_fisico * (cds_5y_bps / 10000) * lgd_local)
#' Sigma_adj = Sigma_hist + sigma_sov^2 * (cargas %*% t(cargas))
apply_sovereign_risk_adjustment <- function(Sigma_hist, sov_cfg, ativos, active = NULL) {
  Sigma_hist <- validate_psd_matrix(Sigma_hist[ativos, ativos], "Sigma_hist")
  use_sov <- if (is.null(active)) isTRUE(sov_cfg$ativo) else isTRUE(active)

  loads <- as.numeric(sov_cfg$cargas_vec[ativos])
  names(loads) <- ativos
  s_cds <- as.numeric(sov_cfg$cds_5y_bps) / 10000
  sigma_sov <- sqrt(as.numeric(sov_cfg$kappa_fisico) * s_cds * as.numeric(sov_cfg$lgd_local))

  Sigma_adj <- validate_psd_matrix(
    Sigma_hist + (sigma_sov^2) * tcrossprod(loads),
    name = "Sigma_adj"
  )
  Sigma_out <- if (use_sov) Sigma_adj else Sigma_hist

  list(
    Sigma        = Sigma_out,
    Sigma_hist   = Sigma_hist,
    Sigma_adj    = Sigma_adj,
    ativo        = use_sov,
    sigma_sov    = sigma_sov,
    cds_5y_bps   = as.numeric(sov_cfg$cds_5y_bps),
    lgd_local    = as.numeric(sov_cfg$lgd_local),
    kappa_fisico = as.numeric(sov_cfg$kappa_fisico),
    cargas       = loads
  )
}

#' Calcula contribuicao percentual de cada ativo ao risco total do portfolio.
#' RC_i = w_i * (Sigma %*% w)_i / (w^T %*% Sigma %*% w)
compute_risk_contributions <- function(w, Sigma) {
  Sigma <- validate_psd_matrix(Sigma, "Sigma")
  w <- as.numeric(w)
  sigma_w <- as.numeric(Sigma %*% w)
  port_var <- sum(w * sigma_w)
  if (port_var <= 0) stop("Variancia do portfolio nao positiva ao calcular contribuicao de risco.")
  rc <- (w * sigma_w) / port_var
  names(rc) <- colnames(Sigma)
  rc
}

#' Calcula pesos de Paridade de Risco (Equal Risk Contribution - ERC) via
#' formulacao estritamente convexa de Spinu (2013):
#' min_x 0.5 * exp(x)' Sigma exp(x) - (1/n) * sum(x)
compute_risk_parity_weights <- function(Sigma, tol = 1e-6) {
  Sigma <- validate_psd_matrix(Sigma, "Sigma")
  n <- ncol(Sigma)
  fn <- function(x) {
    y <- exp(x)
    0.5 * as.numeric(crossprod(y, Sigma %*% y)) - mean(x)
  }
  gr <- function(x) {
    y <- exp(x)
    as.numeric(Sigma %*% y) * y - (1 / n)
  }
  opt <- stats::optim(
    par     = rep(0, n),
    fn      = fn,
    gr      = gr,
    method  = "BFGS",
    control = list(reltol = 1e-14, maxit = 1000L)
  )
  if (opt$convergence != 0L) {
    stop(sprintf("Otimizador ERC nao convergiu (codigo %d).", opt$convergence))
  }
  w <- exp(opt$par)
  w <- w / sum(w)
  names(w) <- colnames(Sigma)
  validate_weights_sum(w, "risk_parity")

  rc <- compute_risk_contributions(w, Sigma)
  max_err <- max(abs(rc - (1 / n)))
  if (max_err > tol) {
    stop(sprintf("Erro na paridade de risco (max |RC - 1/n| = %.3e).", max_err))
  }
  w
}

#' Calcula pesos de benchmark por split Brasil / Exterior parametrizado apenas
#' por peso_brl, aplicando Risk Parity (ERC) dentro de cada bloco separadamente.
compute_brl_usd_split_weights <- function(
  Sigma,
  peso_brl = 0.70,
  ativos_brl,
  ativos_usd,
  asset_names
) {
  if (!is.finite(peso_brl) || peso_brl < 0 || peso_brl > 1) {
    stop("peso_brl deve estar entre 0 e 1.")
  }
  Sigma <- validate_psd_matrix(Sigma, "Sigma")
  w_intra_brl <- compute_risk_parity_weights(Sigma[ativos_brl, ativos_brl, drop = FALSE])
  w_intra_usd <- compute_risk_parity_weights(Sigma[ativos_usd, ativos_usd, drop = FALSE])

  w_brl <- peso_brl * w_intra_brl
  w_usd <- (1 - peso_brl) * w_intra_usd
  w <- c(w_brl, w_usd)[asset_names]
  names(w) <- asset_names
  validate_weights_sum(w, "brl_usd_split")
  w
}

#' Re-precifica retornos mensais para uma cesta de poder de compra
#' (peso_consumo_brl BRL Real + (1 - peso_consumo_brl) USD Real)
#' e retorna a matriz de covariancia anualizada nessa unidade de conta.
compute_basket_covariance <- function(
  retornos_mensais,
  fatores_macro_mensais,
  ativos,
  peso_consumo_brl = 0.65
) {
  if (!is.finite(peso_consumo_brl) || peso_consumo_brl < 0 || peso_consumo_brl > 1) {
    stop("peso_consumo_brl deve estar entre 0 e 1.")
  }
  if (is.null(fatores_macro_mensais)) {
    stop("fatores_macro_mensais ausente em diagnosticos_coleta. Reexecute R/00_coleta_dados.R.")
  }

  df <- dplyr::inner_join(retornos_mensais, fatores_macro_mensais, by = "date")
  if (nrow(df) != nrow(retornos_mensais) || anyNA(df$r_usd_brl_real)) {
    stop("Falha ao alinhar retornos_mensais com fatores_macro_mensais.")
  }

  denom <- 1 + (1 - peso_consumo_brl) * df$r_usd_brl_real
  R_cesta <- sapply(ativos, function(a) (1 + df[[a]]) / denom - 1)
  colnames(R_cesta) <- ativos

  Sigma_cesta <- validate_psd_matrix(stats::cov(R_cesta) * 12, "Sigma_cesta")
  list(
    Sigma_cesta      = Sigma_cesta,
    vols_cesta       = sqrt(diag(Sigma_cesta)),
    peso_consumo_brl = peso_consumo_brl
  )
}

#' Constroi o vetor de pesos benchmark w_m conforme metodo e parametro peso_brl.
build_benchmark_weights <- function(Sigma, cfg, method = NULL, peso_brl = NULL) {
  bm <- cfg$black_litterman$benchmark
  ativos <- cfg$universo$ativos_vec
  m <- method %||% bm$method
  p_brl_arg <- if (is.null(peso_brl)) bm$peso_brl else as.numeric(peso_brl)

  if (m == "risk_parity") {
    return(compute_risk_parity_weights(Sigma))
  }
  if (m == "brl_usd_split") {
    return(compute_brl_usd_split_weights(
      Sigma       = Sigma,
      peso_brl    = p_brl_arg,
      ativos_brl  = bm$ativos_brl_vec,
      ativos_usd  = bm$ativos_usd_vec,
      asset_names = ativos
    ))
  }
  stop(sprintf("Metodo de benchmark desconhecido: '%s'. Use 'risk_parity' ou 'brl_usd_split'.", m))
}

#' Constroi matriz P (k x n), vetor Q (k) e confidences (k) a partir das views do YAML.
#'
#' @param views_cfg Lista de views vinda de assumptions.yaml.
#' @param asset_names Vetor canonico com os nomes dos n ativos.
#' @return Lista com `P`, `Q`, `confidences`, `view_names` e `descriptions`.
build_views_matrices <- function(views_cfg, asset_names) {
  n <- length(asset_names)
  k <- length(views_cfg)
  if (k == 0L) {
    return(list(
      P            = matrix(0, nrow = 0L, ncol = n, dimnames = list(NULL, asset_names)),
      Q            = numeric(0),
      confidences  = numeric(0),
      view_names   = character(0),
      descriptions = character(0)
    ))
  }

  P <- matrix(0, nrow = k, ncol = n)
  colnames(P) <- asset_names
  Q <- numeric(k)
  confidences <- numeric(k)
  view_names <- character(k)
  descriptions <- character(k)

  for (i in seq_len(k)) {
    v <- views_cfg[[i]]
    view_names[i] <- v$name %||% paste0("View_", i)
    descriptions[i] <- v$description %||% ""
    Q[i] <- as.numeric(v$expected_excess_return)
    confidences[i] <- as.numeric(v$confidence %||% 0.5)

    picks <- unlist(v$picking)
    unknown <- setdiff(names(picks), asset_names)
    if (length(unknown) > 0L) {
      stop(sprintf(
        "View '%s' referencia ativo desconhecido: %s",
        view_names[i], paste(unknown, collapse = ", ")
      ))
    }
    P[i, names(picks)] <- as.numeric(picks)
  }
  rownames(P) <- view_names

  list(
    P            = P,
    Q            = Q,
    confidences  = confidences,
    view_names   = view_names,
    descriptions = descriptions
  )
}

`%||%` <- function(x, y) if (is.null(x)) y else x

#' Calcula estatisticas anualizadas de risco e retorno real de um portfolio.
#'
#' @param w Vetor numerico de pesos (comprimento n).
#' @param mu_excess Vetor de retornos esperados em excesso ao CDI real.
#' @param Sigma Matriz de covariancia anualizada (n x n).
#' @param rf_real Taxa livre de risco real (CDI real prospectivo).
#' @return Lista com `retorno_excesso`, `retorno_total_real`, `volatilidade` e `sharpe_real`.
portfolio_stats <- function(w, mu_excess, Sigma, rf_real) {
  w <- as.numeric(w)
  mu_excess <- as.numeric(mu_excess)
  ex_ret <- sum(w * mu_excess)
  tot_ret <- rf_real + ex_ret
  vol <- sqrt(max(0, as.numeric(crossprod(w, Sigma %*% w))))
  sharpe <- if (vol > 1e-12) ex_ret / vol else NA_real_

  list(
    retorno_excesso    = ex_ret,
    retorno_total_real = tot_ret,
    volatilidade       = vol,
    sharpe_real        = sharpe
  )
}
