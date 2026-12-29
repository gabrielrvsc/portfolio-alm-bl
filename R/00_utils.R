# ==============================================================================
# 00_utils.R
# Funcoes auxiliares compartilhadas de validacao matricial, leitura de YAML,
# estatisticas de portfolio e paleta institucional.
# ==============================================================================

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
})

# Paleta de alto contraste (7 familias cromaticas bem separadas)
BBM_PALETTE <- c(
  CDI           = "#6B7280", # Cinza medio neutro (liquidez)
  NTNB          = "#059669", # Verde esmeralda vibrante
  Bolsa_BR      = "#DC2626", # Vermelho vivo
  SP500_ex_Mag7 = "#0EA5E9", # Azul-celeste / ciano brilhante
  Mag7          = "#1E3A8A", # Azul-marinho profundo
  US_Bonds      = "#A21CAF", # Roxo-magenta vibrante
  Bitcoin       = "#F59E0B"  # Dourado / ambar vibrante
)

# Formas distintas por ativo para redundancia visual (cor + forma) em graficos de linhas
BBM_SHAPES <- c(
  CDI           = 15, # quadrado cheio
  NTNB          = 17, # triangulo cheio
  Bolsa_BR      = 18, # losango cheio
  SP500_ex_Mag7 = 16, # circulo cheio
  Mag7          = 1,  # circulo aberto
  US_Bonds      = 2,  # triangulo aberto
  Bitcoin       = 8   # estrela
)

# Espaca rotulos diretos no eixo Y sem sobreposicao (zero dependencias extras)
spread_label_y <- function(y, min_gap = 0.045, lower = 0, upper = Inf) {
  if (length(y) <= 1L) return(y)
  ord <- order(y)
  ys <- y[ord]
  for (iter in seq_len(25L)) {
    for (i in seq_len(length(ys) - 1L)) {
      d <- ys[i + 1L] - ys[i]
      if (d < min_gap) {
        shift <- 0.5 * (min_gap - d)
        ys[i] <- ys[i] - shift
        ys[i + 1L] <- ys[i + 1L] + shift
      }
    }
    ys <- pmax(lower, pmin(upper, ys))
  }
  out <- numeric(length(y))
  out[ord] <- ys
  out
}

`%||%` <- function(x, y) if (is.null(x)) y else x

#' Valida simetria e positividade-definida de uma matriz de covariancia.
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

#' Carrega e valida as premissas do arquivo YAML para o Black-Litterman Purista.
load_assumptions <- function(path = "config/assumptions.yaml") {
  if (!file.exists(path)) {
    stop(sprintf("Arquivo de premissas nao encontrado: %s", path))
  }
  cfg <- yaml::read_yaml(path)

  ativos <- unlist(cfg$universo$ativos, use.names = FALSE)
  if (length(ativos) < 2L) {
    stop("Configuracao 'universo$ativos' deve conter pelo menos 2 ativos.")
  }

  rf_real_usd <- as.numeric(cfg$universo$rf_real_usd %||% 0.020)
  rf_real_brl_ref <- as.numeric(cfg$universo$rf_real_brl_ref %||% 0.055)
  if (!is.finite(rf_real_usd) || !is.finite(rf_real_brl_ref)) {
    stop("Taxas reais de referencia (rf_real_usd / rf_real_brl_ref) invalidas no YAML.")
  }

  bm <- cfg$black_litterman$benchmark
  if (is.null(bm) || !identical(bm$method, "market_cap")) {
    stop("No modelo purista, 'black_litterman$benchmark$method' deve ser 'market_cap'.")
  }

  cfg$universo$ativos_vec <- ativos
  cfg$universo$rf_real_usd <- rf_real_usd
  cfg$universo$rf_real_brl_ref <- rf_real_brl_ref
  cfg
}

#' Calcula contribuicao percentual de cada ativo ao risco total do portfolio.
#' RC_i = w_i * (Sigma %*% w)_i / (w^T %*% Sigma %*% w)
compute_risk_contributions <- function(w, Sigma) {
  Sigma <- validate_psd_matrix(Sigma, "Sigma")
  w <- as.numeric(w)
  sigma_w <- as.numeric(Sigma %*% w)
  port_var <- sum(w * sigma_w)
  if (port_var <= 0) {
    stop("Variancia do portfolio nao positiva ao calcular contribuicao de risco.")
  }
  rc <- (w * sigma_w) / port_var
  names(rc) <- colnames(Sigma)
  rc
}

#' Constroi matriz P (k x n), vetor Q (k) e confidences (k) a partir das views do YAML.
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

#' Calcula estatisticas anualizadas de risco e retorno real de um portfolio.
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
