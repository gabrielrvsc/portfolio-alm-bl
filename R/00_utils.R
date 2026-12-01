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

  w_m <- unlist(cfg$black_litterman$w_m)
  if (!setequal(names(w_m), ativos)) {
    stop("Nomes em 'black_litterman$w_m' devem coincidir exatamente com 'universo$ativos'.")
  }
  w_m <- w_m[ativos]
  validate_weights_sum(w_m, name = "w_m")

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
  cfg$black_litterman$w_m_vec <- w_m
  cfg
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
      stop(sprintf("View '%s' referencia ativo desconhecido: %s",
                   view_names[i], paste(unknown, collapse = ", ")))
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
