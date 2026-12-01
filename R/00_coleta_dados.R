# ==============================================================================
# 00_coleta_dados.R
# Coleta auditavel, harmonizacao de calendarios, conversao para BRL Real
# (IPCA+) e salvamento da base historica para Black-Litterman + ALM.
# ==============================================================================

suppressPackageStartupMessages({
  library(jsonlite)
  library(readr)
  library(quantmod)
  library(zoo)
  library(xts)
  library(dplyr)
  library(tidyr)
  library(lubridate)
})

# Ordem canonica das colunas de ativos no projeto
ASSET_COLS <- c(
  "CDI",
  "NTNB",
  "Bolsa_BR",
  "SP500_ex_Mag7",
  "Mag7",
  "US_Bonds",
  "Bitcoin"
)

MAG7_TICKERS <- c("AAPL", "MSFT", "GOOGL", "AMZN", "NVDA", "META", "TSLA")

# Fallback caso getQuote fique indisponivel/rate-limited (valores USD observados)
MAG7_MCAP_FALLBACK <- c(
  AAPL  = 5.130805e12,
  MSFT  = 3.668800e12,
  GOOGL = 3.413245e12,
  AMZN  = 2.723397e12,
  NVDA  = 3.687971e12,
  META  = 1.514241e12,
  TSLA  = 1.517068e12
)

#' Busca serie da API SGS do Banco Central do Brasil em janelas de ate 5 anos.
#'
#' @param serie_id Codigo numerico da serie no SGS/BCB.
#' @param start_date Date inicial.
#' @param end_date Date final.
#' @param chunk_years Tamanho maximo da janela em anos (API SGS limita a 10 anos).
#' @return data.frame com colunas `date` (Date) e `value` (numeric).
fetch_bcb_sgs <- function(serie_id, start_date, end_date, chunk_years = 5L, max_retries = 4L) {
  starts <- seq.Date(as.Date(start_date), as.Date(end_date), by = paste(chunk_years, "years"))
  chunks <- vector("list", length(starts))

  for (i in seq_along(starts)) {
    d_ini <- starts[i]
    d_fim <- if (i < length(starts)) starts[i + 1L] - 1L else as.Date(end_date)
    url <- sprintf(
      "https://api.bcb.gov.br/dados/serie/bcdata.sgs.%d/dados?formato=json&dataInicial=%s&dataFinal=%s",
      as.integer(serie_id),
      format(d_ini, "%d/%m/%Y"),
      format(d_fim, "%d/%m/%Y")
    )

    raw <- NULL
    last_err <- NULL
    for (attempt in seq_len(max_retries)) {
      res <- tryCatch(jsonlite::fromJSON(url), error = function(e) e)
      if (!inherits(res, "error") && is.data.frame(res)) {
        raw <- res
        break
      }
      last_err <- res
      Sys.sleep(2^(attempt - 1L))
    }

    if (is.null(raw)) {
      stop(sprintf("Falha na API SGS serie %d (%s a %s): %s",
                   serie_id, d_ini, d_fim, conditionMessage(last_err)))
    }
    if (nrow(raw) > 0L) {
      chunks[[i]] <- data.frame(
        date  = as.Date(raw$data, format = "%d/%m/%Y"),
        value = as.numeric(raw$valor),
        stringsAsFactors = FALSE
      )
    }
    Sys.sleep(0.3)
  }

  out <- dplyr::bind_rows(chunks) |>
    dplyr::filter(!is.na(.data$date), !is.na(.data$value)) |>
    dplyr::arrange(.data$date) |>
    dplyr::distinct(.data$date, .keep_all = TRUE)

  if (nrow(out) == 0L) {
    stop(sprintf("Nenhum dado retornado pela API SGS para a serie %d.", serie_id))
  }
  out
}

#' Baixa multiplas series do Yahoo Finance em ambiente isolado.
#'
#' @param tickers Vetor de tickers Yahoo Finance.
#' @param from Data inicial (character ou Date).
#' @param to Data final (character ou Date).
#' @return environment contendo objetos xts nomeados pelos simbolos do quantmod.
fetch_yahoo_env <- function(tickers, from = "2014-01-01", to = Sys.Date()) {
  env <- new.env(parent = emptyenv())
  quantmod::getSymbols(
    Symbols     = tickers,
    env         = env,
    from        = as.Date(from),
    to          = as.Date(to) + 1L,
    warnings    = FALSE,
    auto.assign = TRUE
  )
  env
}

#' Constroi indice diario oficial de Tesouro IPCA+ (4 a 12 anos, sem cupons)
#' usando o CSV publico do Tesouro Transparente.
#'
#' Alinhamento temporal: o PU Base Manha da Data Base d_{k+1} incorpora o
#' fechamento do pregao d_k. Por isso o retorno de d_k eh PU[k+1]/PU[k] - 1.
#'
#' @param start_date Data inicial do filtro.
#' @return Objeto xts com numero-indice diario (base 100).
fetch_tesouro_ipca_index <- function(start_date = "2019-01-01") {
  td_url <- paste0(
    "https://www.tesourotransparente.gov.br/ckan/dataset/",
    "df56aa42-484a-4a59-8184-7676580c81e3/resource/",
    "796d2059-14e9-44e3-80c9-2d9e30b405c1/download/precotaxatesourodireto.csv"
  )

  td_raw <- readr::read_delim(
    file   = td_url,
    delim  = ";",
    locale = readr::locale(decimal_mark = ","),
    col_types = readr::cols_only(
      `Tipo Titulo`     = readr::col_character(),
      `Data Vencimento` = readr::col_character(),
      `Data Base`       = readr::col_character(),
      `PU Base Manha`   = readr::col_double()
    ),
    show_col_types = FALSE
  )

  td_daily <- td_raw |>
    dplyr::filter(.data$`Tipo Titulo` == "Tesouro IPCA+") |>
    dplyr::transmute(
      date = as.Date(.data$`Data Base`, "%d/%m/%Y"),
      venc = as.Date(.data$`Data Vencimento`, "%d/%m/%Y"),
      pu   = .data$`PU Base Manha`
    ) |>
    dplyr::filter(
      !is.na(.data$date), !is.na(.data$venc), !is.na(.data$pu),
      .data$pu > 0, .data$date >= as.Date(start_date)
    ) |>
    dplyr::arrange(.data$venc, .data$date) |>
    dplyr::distinct(.data$venc, .data$date, .keep_all = TRUE) |>
    dplyr::group_by(.data$venc) |>
    dplyr::mutate(
      date_next = dplyr::lead(.data$date),
      pu_next   = dplyr::lead(.data$pu),
      gap_days  = as.numeric(.data$date_next - .data$date),
      r_close   = dplyr::if_else(!is.na(.data$gap_days) & .data$gap_days <= 7,
                                 .data$pu_next / .data$pu - 1, NA_real_),
      rem_years = as.numeric(.data$venc - .data$date) / 365.25
    ) |>
    dplyr::ungroup() |>
    dplyr::filter(!is.na(.data$r_close), .data$rem_years >= 4, .data$rem_years <= 12) |>
    dplyr::group_by(.data$date) |>
    dplyr::summarise(r = mean(.data$r_close), .groups = "drop") |>
    dplyr::arrange(.data$date)

  if (nrow(td_daily) == 0L) {
    stop("Nenhum retorno valido extraido da base do Tesouro Direto.")
  }

  xts::xts(100 * cumprod(1 + td_daily$r), order.by = td_daily$date)
}

#' Extrai coluna Adjusted ou Close de um objeto xts removendo NAs e duplicatas.
extract_clean_xts_col <- function(xts_obj, type = c("Ad", "Cl")) {
  type <- match.arg(type)
  vec <- if (type == "Ad") quantmod::Ad(xts_obj) else quantmod::Cl(xts_obj)
  idx <- as.Date(zoo::index(vec))
  val <- as.numeric(vec)
  df <- data.frame(date = idx, value = val, stringsAsFactors = FALSE) |>
    dplyr::filter(!is.na(.data$date), !is.na(.data$value), .data$value > 0) |>
    dplyr::arrange(.data$date) |>
    dplyr::distinct(.data$date, .keep_all = TRUE)
  xts::xts(df$value, order.by = df$date)
}

#' Alinha uma serie xts a grade de datas com forward-fill (e zero-fill inicial opcional).
align_to_grid <- function(xts_series, grid_dates) {
  merged <- merge(xts::xts(order.by = grid_dates), xts_series, join = "left")
  filled <- zoo::na.locf(merged, na.rm = FALSE)
  out <- as.numeric(filled[grid_dates])
  if (anyNA(out)) {
    first_bad <- grid_dates[which(is.na(out))[1L]]
    stop(sprintf("NAs remanescentes apos alinhamento na grade (primeiro em %s).", first_bad))
  }
  out
}

#' Calcula metricas de resumo anualizadas em BRL Real para uma matriz/df de retornos.
compute_summary_metrics <- function(df_diario, df_mensal, asset_cols = ASSET_COLS) {
  rows <- lapply(asset_cols, function(col) {
    r_d <- df_diario[[col]]
    r_m <- df_mensal[[col]]
    cdi_d <- df_diario[["CDI"]]
    cdi_m <- df_mensal[["CDI"]]

    # Riqueza acumulada e CAGR exato pela janela diaria completa
    wealth <- cumprod(1 + r_d)
    n_years <- nrow(df_diario) / 252
    cagr <- tail(wealth, 1L)^(1 / n_years) - 1

    ret_arit_d <- mean(r_d) * 252
    ret_arit_m <- mean(r_m) * 12
    vol_d <- stats::sd(r_d) * sqrt(252)
    vol_m <- stats::sd(r_m) * sqrt(12)

    ex_d <- r_d - cdi_d
    ex_m <- r_m - cdi_m
    sharpe_d <- if (stats::sd(ex_d) > 0) (mean(ex_d) * 252) / (stats::sd(ex_d) * sqrt(252)) else 0
    sharpe_m <- if (stats::sd(ex_m) > 0) (mean(ex_m) * 12) / (stats::sd(ex_m) * sqrt(12)) else 0

    peak <- cummax(c(1, wealth))[-1L]
    max_dd <- min(wealth / peak - 1)

    data.frame(
      Ativo               = col,
      CAGR_Real_aa        = cagr,
      Ret_Arit_Diario_aa  = ret_arit_d,
      Ret_Arit_Mensal_aa  = ret_arit_m,
      Vol_Diaria_aa       = vol_d,
      Vol_Mensal_aa       = vol_m,
      Sharpe_Real_Diario  = sharpe_d,
      Sharpe_Real_Mensal  = sharpe_m,
      Max_Drawdown_Real   = max_dd,
      stringsAsFactors    = FALSE
    )
  })
  dplyr::bind_rows(rows)
}

#' Executa toda a coleta, harmonizacao, conversao para BRL Real e salva o .rda.
run_data_pipeline <- function(output_path = "data/retornos_brl_real.rda") {
  message("[1/6] Coletando series do SGS/BCB (IPCA, CDI, PTAX, IMA-B)...")

  # Primeiro buscamos o IPCA para definir o fechamento exato da janela sem extrapolar inflacao
  ipca_raw <- fetch_bcb_sgs(433L, as.Date("2014-01-01"), Sys.Date(), chunk_years = 10L) |>
    dplyr::mutate(
      ym = format(.data$date, "%Y-%m"),
      pi_m = .data$value / 100
    )

  last_ipca_month_start <- max(ipca_raw$date)
  end_date_limit <- lubridate::ceiling_date(last_ipca_month_start, "month") - 1L
  message(sprintf("  -> Ultimo IPCA fechado: %s (corte da grade em %s)",
                  format(last_ipca_month_start, "%Y-%m"), end_date_limit))

  cdi_raw  <- fetch_bcb_sgs(12L, as.Date("2014-01-01"), end_date_limit, chunk_years = 5L)
  ptax_raw <- fetch_bcb_sgs(1L,  as.Date("2014-01-01"), end_date_limit, chunk_years = 5L)
  imab_raw <- fetch_bcb_sgs(12466L, as.Date("2014-01-01"), as.Date("2023-05-22"), chunk_years = 5L)

  message("[2/6] Coletando series do Yahoo Finance e Tesouro Transparente...")
  yahoo_tickers <- c(
    "^BVSP", "SPY", "^GSPC", "XMAG", "IEF", "BTC-USD", MAG7_TICKERS
  )
  y_env <- fetch_yahoo_env(yahoo_tickers, from = "2014-01-01", to = end_date_limit)
  td_ipca_xts <- fetch_tesouro_ipca_index(start_date = "2019-01-01")

  # Market caps atuais das Mag7 (com fallback seguro)
  mcap_now <- MAG7_MCAP_FALLBACK
  quote_df <- tryCatch(
    quantmod::getQuote(MAG7_TICKERS, what = quantmod::yahooQF("Market Capitalization")),
    error = function(e) NULL
  )
  if (!is.null(quote_df) && "Market Capitalization" %in% names(quote_df)) {
    fetched <- as.numeric(quote_df[["Market Capitalization"]])
    names(fetched) <- rownames(quote_df)
    valid <- !is.na(fetched) & fetched > 0
    mcap_now[names(fetched)[valid]] <- fetched[valid]
  }

  # Definir grade de dias uteis (segunda a sexta)
  btc_ad <- extract_clean_xts_col(y_env[["BTC-USD"]], "Ad")
  btc_start <- min(zoo::index(btc_ad))
  all_cal <- seq.Date(btc_start, end_date_limit, by = "day")
  grid_dates <- all_cal[lubridate::wday(all_cal) %in% 2:6]
  last_grid_date <- max(grid_dates)

  message(sprintf("[3/6] Construindo indices na grade de dias uteis (%s a %s, n = %d dias)...",
                  min(grid_dates), last_grid_date, length(grid_dates)))

  # 3a. CDI: compor taxa diaria % ao dia antes de alinhar na grade
  cdi_idx_raw <- xts::xts(100 * cumprod(1 + cdi_raw$value / 100), order.by = cdi_raw$date)
  idx_cdi <- align_to_grid(cdi_idx_raw, grid_dates)

  # 3b. PTAX
  ptax_xts <- xts::xts(ptax_raw$value, order.by = ptax_raw$date)
  idx_ptax <- align_to_grid(ptax_xts, grid_dates)

  # 3c. NTNB: emenda auditada SGS 12466 (ate 2023-05-22) + Tesouro IPCA+ 4-12a (2023-05-23+)
  imab_sgs_xts <- xts::xts(imab_raw$value, order.by = imab_raw$date)
  imab_splice_date <- max(imab_raw$date)

  # Auditoria da sobreposicao SGS 12466 vs cesta oficial Tesouro IPCA+ (4-12a)
  overlap_start <- max(as.Date("2019-05-02"), min(zoo::index(td_ipca_xts)))
  overlap_grid <- grid_dates[grid_dates >= overlap_start & grid_dates <= imab_splice_date]
  imab_ov_sgs <- align_to_grid(imab_sgs_xts, overlap_grid)
  imab_ov_td  <- align_to_grid(td_ipca_xts, overlap_grid)
  r_ov_sgs <- diff(imab_ov_sgs) / head(imab_ov_sgs, -1L)
  r_ov_td  <- diff(imab_ov_td) / head(imab_ov_td, -1L)

  ov_df <- data.frame(
    date    = overlap_grid[-1L],
    ym      = format(overlap_grid[-1L], "%Y-%m"),
    r_imab  = r_ov_sgs,
    r_td    = r_ov_td,
    idx_imab = 100 * cumprod(1 + r_ov_sgs),
    idx_td   = 100 * cumprod(1 + r_ov_td),
    stringsAsFactors = FALSE
  )
  ov_m <- ov_df |>
    dplyr::group_by(.data$ym) |>
    dplyr::summarise(
      r_imab  = prod(1 + .data$r_imab) - 1,
      r_td    = prod(1 + .data$r_td) - 1,
      .groups = "drop"
    )

  auditoria_ntnb <- list(
    data_emenda         = imab_splice_date,
    overlap_inicio      = min(overlap_grid),
    overlap_fim         = max(overlap_grid),
    n_dias_sobreposicao = nrow(ov_df),
    n_meses_sobreposicao = nrow(ov_m),
    corr_diaria         = stats::cor(ov_df$r_imab, ov_df$r_td),
    corr_mensal         = stats::cor(ov_m$r_imab, ov_m$r_td),
    te_anual            = stats::sd(ov_df$r_imab - ov_df$r_td) * sqrt(252),
    te_mensal_anual     = stats::sd(ov_m$r_imab - ov_m$r_td) * sqrt(12),
    diff_ret_anual      = (mean(ov_df$r_td) - mean(ov_df$r_imab)) * 252,
    serie_sobreposicao  = ov_df,
    serie_sobreposicao_mensal = ov_m
  )

  # Construir indice continuo NTNB
  imab_before_dates <- grid_dates[grid_dates <= imab_splice_date]
  idx_ntnb_before <- align_to_grid(imab_sgs_xts, imab_before_dates)
  td_after_dates <- grid_dates[grid_dates >= imab_splice_date]
  idx_td_after <- align_to_grid(td_ipca_xts, td_after_dates)
  scale_imab <- tail(idx_ntnb_before, 1L) / idx_td_after[1L]
  idx_ntnb <- c(idx_ntnb_before, idx_td_after[-1L] * scale_imab)

  # 3d. Bolsa_BR, SPY, GSPC, IEF, Bitcoin
  idx_bvsp <- align_to_grid(extract_clean_xts_col(y_env[["BVSP"]], "Ad"), grid_dates)
  idx_spy  <- align_to_grid(extract_clean_xts_col(y_env[["SPY"]], "Ad"), grid_dates)
  idx_gspc <- align_to_grid(extract_clean_xts_col(y_env[["GSPC"]], "Cl"), grid_dates)
  idx_ief  <- align_to_grid(extract_clean_xts_col(y_env[["IEF"]], "Ad"), grid_dates)
  idx_btc  <- align_to_grid(btc_ad, grid_dates)

  message("[4/6] Construindo Mag7 e extraindo SP500_ex_Mag7 sem sobreposicao...")
  mag7_ad_mat <- sapply(MAG7_TICKERS, function(tk) {
    align_to_grid(extract_clean_xts_col(y_env[[tk]], "Ad"), grid_dates)
  })
  mag7_cl_mat <- sapply(MAG7_TICKERS, function(tk) {
    align_to_grid(extract_clean_xts_col(y_env[[tk]], "Cl"), grid_dates)
  })

  # Retroagir Market Cap de cada acao da Mag7 usando Close split-adjusted
  cl_T <- mag7_cl_mat[nrow(mag7_cl_mat), ]
  mcap_mat <- sweep(mag7_cl_mat, 2L, cl_T, "/")
  mcap_mat <- sweep(mcap_mat, 2L, mcap_now[MAG7_TICKERS], "*")
  mcap_mag7_total <- rowSums(mcap_mat)

  # Retornos diarios das 7 acoes (t = 2..N) e pesos defasados v_{i,t-1}
  mag7_ret_mat <- mag7_ad_mat[-1L, , drop = FALSE] / mag7_ad_mat[-nrow(mag7_ad_mat), , drop = FALSE] - 1
  mcap_lag <- mcap_mat[-nrow(mcap_mat), , drop = FALSE]
  weights_mag7 <- sweep(mcap_lag, 1L, rowSums(mcap_lag), "/")
  r_mag7_usd <- rowSums(weights_mag7 * mag7_ret_mat)

  r_spy_usd <- idx_spy[-1L] / head(idx_spy, -1L) - 1
  ret_dates <- grid_dates[-1L]

  # Calibracao do peso float-adjusted das Mag7 no SPY via ETF XMAG (nov/2024+)
  xmag_xts <- extract_clean_xts_col(y_env[["XMAG"]], "Ad")
  xmag_calib_start <- as.Date("2024-11-01")
  xmag_grid <- grid_dates[grid_dates >= xmag_calib_start]
  idx_xmag_ov <- align_to_grid(xmag_xts, xmag_grid)
  r_xmag_ov <- idx_xmag_ov[-1L] / head(idx_xmag_ov, -1L) - 1
  ov_mask <- ret_dates %in% xmag_grid[-1L]

  fit_omega <- stats::lm(
    I(r_spy_usd[ov_mask] - r_xmag_ov) ~ 0 + I(r_mag7_usd[ov_mask] - r_xmag_ov)
  )
  omega_ref <- as.numeric(stats::coef(fit_omega)[1L])

  # Retroagir peso omega_t ao longo da historia usando M_SP500_t proporcional ao GSPC
  mcap_sp500_T <- tail(mcap_mag7_total, 1L) / omega_ref
  mcap_sp500_t <- mcap_sp500_T * (idx_gspc / tail(idx_gspc, 1L))
  omega_t <- pmin(pmax(mcap_mag7_total / mcap_sp500_t, 0.05), 0.45)
  omega_lag <- head(omega_t, -1L)

  r_sp500_ex_mag7_usd <- (r_spy_usd - omega_lag * r_mag7_usd) / (1 - omega_lag)

  # Auditoria SP500_ex_Mag7 vs XMAG na janela 2024-11+
  r_ex_ov <- r_sp500_ex_mag7_usd[ov_mask]
  xmag_ov_df <- data.frame(
    date          = ret_dates[ov_mask],
    ym            = format(ret_dates[ov_mask], "%Y-%m"),
    r_sintetico   = r_ex_ov,
    r_xmag        = r_xmag_ov,
    idx_sintetico = 100 * cumprod(1 + r_ex_ov),
    idx_xmag      = 100 * cumprod(1 + r_xmag_ov),
    stringsAsFactors = FALSE
  )
  xmag_m <- xmag_ov_df |>
    dplyr::group_by(.data$ym) |>
    dplyr::summarise(
      r_sintetico = prod(1 + .data$r_sintetico) - 1,
      r_xmag      = prod(1 + .data$r_xmag) - 1,
      .groups     = "drop"
    )

  auditoria_ex_mag7 <- list(
    omega_ref_estimado  = omega_ref,
    omega_min           = min(omega_t),
    omega_max           = max(omega_t),
    omega_inicial       = omega_t[1L],
    omega_final         = tail(omega_t, 1L),
    serie_omega         = data.frame(date = grid_dates, omega = omega_t),
    overlap_inicio      = min(xmag_ov_df$date),
    overlap_fim         = max(xmag_ov_df$date),
    n_dias_sobreposicao = nrow(xmag_ov_df),
    corr_diaria_xmag    = stats::cor(xmag_ov_df$r_sintetico, xmag_ov_df$r_xmag),
    corr_mensal_xmag    = stats::cor(xmag_m$r_sintetico, xmag_m$r_xmag),
    te_anual_xmag       = stats::sd(xmag_ov_df$r_sintetico - xmag_ov_df$r_xmag) * sqrt(252),
    diff_ret_anual_xmag = (mean(xmag_ov_df$r_sintetico) - mean(xmag_ov_df$r_xmag)) * 252,
    serie_xmag          = xmag_ov_df
  )

  message("[5/6] Convertendo ativos USD->BRL e deflacionando pelo IPCA...")

  # Retornos diarios nominais em moeda original
  r_cdi_brl   <- idx_cdi[-1L] / head(idx_cdi, -1L) - 1
  r_ntnb_brl  <- idx_ntnb[-1L] / head(idx_ntnb, -1L) - 1
  r_bvsp_brl  <- idx_bvsp[-1L] / head(idx_bvsp, -1L) - 1
  r_ptax      <- idx_ptax[-1L] / head(idx_ptax, -1L) - 1
  r_ief_usd   <- idx_ief[-1L] / head(idx_ief, -1L) - 1
  r_btc_usd   <- idx_btc[-1L] / head(idx_btc, -1L) - 1

  # Conversao de ativos USD para BRL nominal: (1 + r_usd) * (1 + r_ptax) - 1
  r_ex_brl   <- (1 + r_sp500_ex_mag7_usd) * (1 + r_ptax) - 1
  r_mag7_brl <- (1 + r_mag7_usd) * (1 + r_ptax) - 1
  r_ief_brl  <- (1 + r_ief_usd) * (1 + r_ptax) - 1
  r_btc_brl  <- (1 + r_btc_usd) * (1 + r_ptax) - 1

  nom_brl <- data.frame(
    date          = ret_dates,
    ym            = format(ret_dates, "%Y-%m"),
    CDI           = r_cdi_brl,
    NTNB          = r_ntnb_brl,
    Bolsa_BR      = r_bvsp_brl,
    SP500_ex_Mag7 = r_ex_brl,
    Mag7          = r_mag7_brl,
    US_Bonds      = r_ief_brl,
    Bitcoin       = r_btc_brl,
    PTAX          = r_ptax,
    stringsAsFactors = FALSE
  )

  # Para cada mes YYYY-MM, N_m = total de dias uteis do mes completo no calendario
  first_ym_date <- lubridate::floor_date(min(ret_dates), "month")
  full_cal <- seq.Date(first_ym_date, end_date_limit, by = "day")
  full_bdays <- full_cal[lubridate::wday(full_cal) %in% 2:6]
  ym_counts <- data.frame(ym = format(full_bdays, "%Y-%m")) |>
    dplyr::count(.data$ym, name = "n_bdays_month")

  ipca_map <- ipca_raw |>
    dplyr::select("ym", "pi_m") |>
    dplyr::inner_join(ym_counts, by = "ym") |>
    dplyr::mutate(ipca_daily_factor = (1 + .data$pi_m)^(1 / .data$n_bdays_month))

  nom_with_ipca <- nom_brl |>
    dplyr::left_join(ipca_map, by = "ym")

  if (anyNA(nom_with_ipca$ipca_daily_factor)) {
    stop("Meses sem correspondencia de IPCA encontrados na grade.")
  }

  # Retornos diarios em BRL Real: (1 + r_BRL_nom) / (1 + pi_m)^(1/N_m) - 1
  retornos_diarios <- nom_with_ipca |>
    dplyr::transmute(
      date = .data$date,
      dplyr::across(dplyr::all_of(ASSET_COLS), ~ (1 + .x) / .data$ipca_daily_factor - 1)
    )

  # Retornos mensais exatos em BRL Real (apenas meses completos: a partir de 2014-10)
  first_full_ym <- format(lubridate::ceiling_date(min(grid_dates), "month"), "%Y-%m")
  retornos_mensais <- nom_with_ipca |>
    dplyr::filter(.data$ym >= first_full_ym) |>
    dplyr::group_by(.data$ym) |>
    dplyr::summarise(
      date = max(.data$date),
      dplyr::across(
        dplyr::all_of(ASSET_COLS),
        ~ prod(1 + .x) / (1 + dplyr::first(.data$pi_m)) - 1
      ),
      .groups = "drop"
    ) |>
    dplyr::select("date", dplyr::all_of(ASSET_COLS)) |>
    as.data.frame()

  # Fatores macro mensais (PTAX nominal, IPCA e USD/BRL real) para numerarios alternativos
  fatores_macro_mensais <- nom_with_ipca |>
    dplyr::filter(.data$ym >= first_full_ym) |>
    dplyr::group_by(.data$ym) |>
    dplyr::summarise(
      date           = max(.data$date),
      r_ptax_nom     = prod(1 + .data$PTAX) - 1,
      ipca           = dplyr::first(.data$pi_m),
      r_usd_brl_real = (1 + .data$r_ptax_nom) / (1 + .data$ipca) - 1,
      .groups        = "drop"
    ) |>
    dplyr::select("date", "r_ptax_nom", "ipca", "r_usd_brl_real") |>
    as.data.frame()
  stopifnot(nrow(fatores_macro_mensais) == nrow(retornos_mensais), !anyNA(fatores_macro_mensais))

  # Validacao matematica rigorosa: composicao diaria dentro do mes == calculo mensal fechado
  comp_check <- retornos_diarios |>
    dplyr::mutate(ym = format(.data$date, "%Y-%m")) |>
    dplyr::filter(.data$ym >= first_full_ym) |>
    dplyr::group_by(.data$ym) |>
    dplyr::summarise(
      dplyr::across(dplyr::all_of(ASSET_COLS), ~ prod(1 + .x) - 1),
      .groups = "drop"
    ) |>
    dplyr::select(dplyr::all_of(ASSET_COLS))

  max_diff_consistencia <- max(abs(as.matrix(comp_check) - as.matrix(retornos_mensais[, ASSET_COLS])))
  stopifnot(max_diff_consistencia < 1e-10)

  # Versoes anualizadas prontas para modelagem e visualizacao
  retornos_diarios_anualizados <- retornos_diarios |>
    dplyr::mutate(dplyr::across(dplyr::all_of(ASSET_COLS), ~ .x * 252))

  retornos_mensais_anualizados <- retornos_mensais |>
    dplyr::mutate(dplyr::across(dplyr::all_of(ASSET_COLS), ~ .x * 12))

  # Checagens finais de integridade
  stopifnot(
    !anyNA(retornos_diarios),
    !anyNA(retornos_mensais),
    !anyNA(retornos_diarios_anualizados),
    !anyNA(retornos_mensais_anualizados)
  )

  message("[6/6] Calculando diagnosticos e salvando .rda...")
  resumo_metricas <- compute_summary_metrics(retornos_diarios, retornos_mensais)
  cov_anual_diaria <- stats::cov(retornos_diarios[, ASSET_COLS]) * 252
  cov_anual_mensal <- stats::cov(retornos_mensais[, ASSET_COLS]) * 12
  cor_diaria <- stats::cor(retornos_diarios[, ASSET_COLS])
  cor_mensal <- stats::cor(retornos_mensais[, ASSET_COLS])

  diagnosticos_coleta <- list(
    data_execucao = Sys.time(),
    moeda_base    = "BRL Real (descontado do IPCA)",
    janela = list(
      inicio_indices    = min(grid_dates),
      inicio_diario     = min(retornos_diarios$date),
      inicio_mensal     = min(retornos_mensais$date),
      fim               = max(retornos_diarios$date),
      ultimo_ipca       = format(last_ipca_month_start, "%Y-%m"),
      n_dias_uteis      = nrow(retornos_diarios),
      n_meses_completos = nrow(retornos_mensais),
      max_diff_diario_vs_mensal = max_diff_consistencia
    ),
    fontes = data.frame(
      Serie = c(ASSET_COLS, "PTAX_USD_BRL", "IPCA"),
      Fonte = c(
        "BCB SGS 12",
        "BCB SGS 12466 (ate 2023-05-22) + Tesouro Transparente IPCA+ 4-12a (2023-05-23+)",
        "Yahoo Finance (^BVSP)",
        "Sintetico: (SPY - omega*Mag7)/(1 - omega), calibrado com XMAG",
        "Cesta Market-Cap Weighted (AAPL, MSFT, GOOGL, AMZN, NVDA, META, TSLA)",
        "Yahoo Finance (IEF - US 7-10Y Treasury ETF)",
        "Yahoo Finance (BTC-USD)",
        "BCB SGS 1 (Dolar venda PTAX)",
        "BCB SGS 433 (IPCA variacao mensal %)"
      ),
      Moeda_Original = c("BRL", "BRL", "BRL", "USD", "USD", "USD", "USD", "BRL/USD", "Indice BR"),
      Frequencia_Nativa = c("Diaria", "Diaria", "Diaria", "Diaria", "Diaria", "Diaria", "Diaria 24/7", "Diaria", "Mensal"),
      stringsAsFactors = FALSE
    ),
    auditoria_ntnb         = auditoria_ntnb,
    auditoria_ex_mag7      = auditoria_ex_mag7,
    resumo_metricas        = resumo_metricas,
    fatores_macro_mensais  = fatores_macro_mensais,
    cov_anual_diaria       = cov_anual_diaria,
    cov_anual_mensal    = cov_anual_mensal,
    cor_diaria          = cor_diaria,
    cor_mensal          = cor_mensal
  )

  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  save(
    retornos_diarios_anualizados,
    retornos_mensais_anualizados,
    retornos_diarios,
    retornos_mensais,
    diagnosticos_coleta,
    file     = output_path,
    compress = "xz"
  )

  message(sprintf("Concluido! Base salva em: %s", output_path))
  invisible(output_path)
}

if (sys.nframe() == 0L) {
  run_data_pipeline()
}
