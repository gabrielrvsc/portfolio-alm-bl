# ==============================================================================
# 00_coleta_dados.R
# Coleta auditavel, harmonizacao de calendarios, conversao para USD Real
# (descontado do US CPI), coleta de Market Caps globais e salvamento da base
# historica para o modelo Black-Litterman Purista + ALM.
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

# Fallbacks seguros apenas para contingencia de rede (valores USD observados)
MAG7_MCAP_FALLBACK <- c(
  AAPL  = 5.075655e12,
  MSFT  = 3.371492e12,
  GOOGL = 3.609733e12,
  AMZN  = 2.794439e12,
  NVDA  = 3.367299e12,
  META  = 1.659614e12,
  TSLA  = 1.672076e12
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

#' Busca serie historica publica do FRED via endpoint CSV (fredgraph.csv).
#'
#' @param series_id Codigo da serie no FRED (ex.: "CPIAUCNS", "DFII10", "DTB3").
#' @return data.frame com colunas `date` (Date) e `value` (numeric).
fetch_fred_csv <- function(series_id, max_retries = 4L) {
  url <- sprintf("https://fred.stlouisfed.org/graph/fredgraph.csv?id=%s", series_id)
  raw <- NULL
  last_err <- NULL

  for (attempt in seq_len(max_retries)) {
    res <- tryCatch(
      readr::read_csv(url, show_col_types = FALSE, na = c("", "NA", ".")),
      error = function(e) e
    )
    if (!inherits(res, "error") && is.data.frame(res) && ncol(res) >= 2L) {
      raw <- res
      break
    }
    last_err <- res
    Sys.sleep(2^(attempt - 1L))
  }

  if (is.null(raw)) {
    stop(sprintf("Falha ao baixar serie '%s' do FRED: %s", series_id, conditionMessage(last_err)))
  }

  out <- data.frame(
    date  = as.Date(raw[[1L]]),
    value = suppressWarnings(as.numeric(raw[[2L]])),
    stringsAsFactors = FALSE
  ) |>
    dplyr::filter(!is.na(.data$date)) |>
    dplyr::arrange(.data$date) |>
    dplyr::distinct(.data$date, .keep_all = TRUE)

  if (nrow(out) == 0L) {
    stop(sprintf("Serie '%s' vazia no FRED.", series_id))
  }
  out
}

#' Baixa multiplas series do Yahoo Finance em ambiente isolado.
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

#' Alinha uma serie xts a grade de datas com forward-fill.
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

#' Coleta Market Caps oficiais em USD dos 7 ativos com fontes publicas auditaveis.
#'
#' @param end_date_limit Data final da amostra de retornos.
#' @param grid_dates Vetor Date da grade diaria.
#' @param idx_ptax Vetor numerico da PTAX alinhada a grid_dates.
#' @param idx_bvsp Vetor numerico do Ibovespa alinhado a grid_dates.
#' @param mcap_mag7_vec Vetor nomeado com os Market Caps das 7 acoes Mag7 em USD.
#' @param omega_ref Peso float-adjusted estimado das Mag7 no SPY via XMAG.
#' @return data.frame com Market Cap em USD, peso de equilibrio e trilha de auditoria.
fetch_market_caps_usd <- function(
    end_date_limit,
    grid_dates,
    idx_ptax,
    idx_bvsp,
    mcap_mag7_vec,
    omega_ref
) {
  ptax_end <- tail(idx_ptax, 1L)
  end_str  <- as.character(end_date_limit)

  # 1. Mag7 e SP500_ex_Mag7
  mcap_mag7_total <- sum(mcap_mag7_vec[MAG7_TICKERS])
  mcap_sp500_total <- mcap_mag7_total / omega_ref
  mcap_sp493 <- mcap_sp500_total - mcap_mag7_total

  # 2. US_Bonds: US Treasury Fiscal Data API (MSPD Table 1: Notes + Bonds + TIPS + FRN)
  us_bonds_info <- tryCatch({
    mspd_url <- "https://api.fiscaldata.treasury.gov/services/api/fiscal_service/v1/debt/mspd/mspd_table_1?sort=-record_date&page[size]=40"
    res <- jsonlite::fromJSON(mspd_url)$data
    res$rec_date <- as.Date(res$record_date)
    res <- res[!is.na(res$rec_date) & res$rec_date <= end_date_limit, , drop = FALSE]
    latest_date <- max(res$rec_date)
    classes_rf <- c("Notes", "Bonds", "Treasury Inflation-Protected Securities", "Floating Rate Notes")
    sub <- res[res$rec_date == latest_date &
                 res$security_type_desc == "Marketable" &
                 res$security_class_desc %in% classes_rf, , drop = FALSE]
    val_usd <- sum(as.numeric(sub$total_mil_amt), na.rm = TRUE) * 1e6
    stopifnot(is.finite(val_usd), val_usd > 1e12)
    list(val = val_usd, date_ref = as.character(latest_date), fallback = FALSE)
  }, error = function(e) {
    warning("Falha ao consultar Fiscal Data Treasury API; usando fallback de US_Bonds: ", conditionMessage(e))
    list(val = 24.765e12, date_ref = end_str, fallback = TRUE)
  })

  # 3. Bitcoin: Yahoo Finance Market Capitalization
  btc_info <- tryCatch({
    q_btc <- quantmod::getQuote("BTC-USD", what = quantmod::yahooQF("Market Capitalization"))
    val_usd <- as.numeric(q_btc[["Market Capitalization"]][1L])
    stopifnot(is.finite(val_usd), val_usd > 1e11)
    dt_ref <- tryCatch(as.character(as.Date(q_btc[["Trade Time"]][1L])), error = function(e) as.character(Sys.Date()))
    list(val = val_usd, date_ref = dt_ref, fallback = FALSE)
  }, error = function(e) {
    warning("Falha ao consultar Market Cap de BTC-USD; usando fallback: ", conditionMessage(e))
    list(val = 1.042e12, date_ref = as.character(Sys.Date()), fallback = TRUE)
  })

  # 4. CDI e NTNB: BCB SGS 4154 (DPMFi Total), 4177 (% Over/Selic), 10642 (Saldo NTN-B)
  dpmfi_start <- end_date_limit - 180L
  cdi_info <- tryCatch({
    s4154 <- fetch_bcb_sgs(4154L, dpmfi_start, end_date_limit, chunk_years = 2L)
    s4177 <- fetch_bcb_sgs(4177L, dpmfi_start, end_date_limit, chunk_years = 2L)
    df_j <- dplyr::inner_join(
      s4154 |> dplyr::rename(total_mi = "value"),
      s4177 |> dplyr::rename(pct_selic = "value"),
      by = "date"
    ) |>
      dplyr::arrange(.data$date)
    last_row <- tail(df_j, 1L)
    val_usd <- (last_row$total_mi * (last_row$pct_selic / 100) * 1e6) / ptax_end
    list(val = val_usd, date_ref = format(last_row$date, "%Y-%m-%d"), fallback = FALSE)
  }, error = function(e) {
    warning("Falha ao consultar BCB SGS 4154/4177; usando fallback de CDI: ", conditionMessage(e))
    list(val = 0.88e12, date_ref = end_str, fallback = TRUE)
  })

  ntnb_info <- tryCatch({
    s10642 <- fetch_bcb_sgs(10642L, dpmfi_start, end_date_limit, chunk_years = 2L) |>
      dplyr::arrange(.data$date)
    last_row <- tail(s10642, 1L)
    val_usd <- (last_row$value * 1e6) / ptax_end
    list(val = val_usd, date_ref = format(last_row$date, "%Y-%m-%d"), fallback = FALSE)
  }, error = function(e) {
    warning("Falha ao consultar BCB SGS 10642; usando fallback de NTNB: ", conditionMessage(e))
    list(val = 0.38e12, date_ref = end_str, fallback = TRUE)
  })

  # 5. Bolsa_BR: World Bank CM.MKT.LCAP.CD atualizado mark-to-market pelo ^BVSP em USD
  bolsa_br_info <- tryCatch({
    wb_url <- "https://api.worldbank.org/v2/country/BRA/indicator/CM.MKT.LCAP.CD?format=json&per_page=10"
    wb_raw <- jsonlite::fromJSON(wb_url)[[2L]]
    wb_clean <- wb_raw |>
      dplyr::transmute(year = as.integer(.data$date), val = as.numeric(.data$value)) |>
      dplyr::filter(!is.na(.data$val), .data$val > 0) |>
      dplyr::arrange(dplyr::desc(.data$year))
    top_wb <- wb_clean[1L, ]
    idx_yr <- which(lubridate::year(grid_dates) == top_wb$year)
    stopifnot(length(idx_yr) > 0L)
    pos_ref <- max(idx_yr)
    bvsp_usd_ref <- idx_bvsp[pos_ref] / idx_ptax[pos_ref]
    bvsp_usd_end <- tail(idx_bvsp, 1L) / ptax_end
    ratio_mtm <- bvsp_usd_end / bvsp_usd_ref
    val_usd <- top_wb$val * ratio_mtm
    list(
      val      = val_usd,
      date_ref = sprintf("%d -> %s", top_wb$year, end_str),
      metodo   = sprintf("World Bank CM.MKT.LCAP.CD (%d = US$ %.1f bi) ajustado por ^BVSP em USD (%.3fx)",
                         top_wb$year, top_wb$val / 1e9, ratio_mtm),
      fallback = FALSE
    )
  }, error = function(e) {
    warning("Falha ao consultar World Bank CM.MKT.LCAP.CD; usando fallback de Bolsa_BR: ", conditionMessage(e))
    list(
      val      = 0.95e12,
      date_ref = end_str,
      metodo   = "Fallback estatico B3 em USD",
      fallback = TRUE
    )
  })

  df_mcap <- data.frame(
    Ativo = c("CDI", "NTNB", "Bolsa_BR", "SP500_ex_Mag7", "Mag7", "US_Bonds", "Bitcoin"),
    Market_Cap_USD = c(
      cdi_info$val,
      ntnb_info$val,
      bolsa_br_info$val,
      mcap_sp493,
      mcap_mag7_total,
      us_bonds_info$val,
      btc_info$val
    ),
    Data_Ref = c(
      cdi_info$date_ref,
      ntnb_info$date_ref,
      bolsa_br_info$date_ref,
      as.character(Sys.Date()),
      as.character(Sys.Date()),
      us_bonds_info$date_ref,
      btc_info$date_ref
    ),
    Fonte = c(
      "BCB SGS 4154 x SGS 4177 / PTAX",
      "BCB SGS 10642 / PTAX",
      "World Bank (CM.MKT.LCAP.CD) + ^BVSP/PTAX",
      "S&P 500 implícito (Mag7 / omega_XMAG) - Mag7",
      "Yahoo Finance (getQuote: 7 ações Mag7)",
      "US Treasury Fiscal Data (MSPD Table 1)",
      "Yahoo Finance (BTC-USD getQuote)"
    ),
    Metodologia = c(
      "DPMFi mercado * % Selic convertida pela PTAX de fechamento",
      "Saldo DPMFi em mercado indexado ao IPCA (NTN-B) / PTAX",
      bolsa_br_info$metodo,
      sprintf("Capitalização total estimada do S&P 500 (omega=%.2f%%) menos Mag7", omega_ref * 100),
      "Soma direta dos Market Caps atuais das 7 empresas",
      "Treasuries negociáveis (Notes + Bonds + TIPS + FRNs), excluindo T-Bills (rf)",
      "Capitalização circulante total do Bitcoin em USD"
    ),
    row.names = NULL,
    stringsAsFactors = FALSE
  )

  # Garantir ordenacao canonica exatamente igual a ASSET_COLS
  df_mcap <- df_mcap[match(ASSET_COLS, df_mcap$Ativo), , drop = FALSE]
  rownames(df_mcap) <- NULL
  df_mcap$Peso_Mkt <- df_mcap$Market_Cap_USD / sum(df_mcap$Market_Cap_USD)
  stopifnot(abs(sum(df_mcap$Peso_Mkt) - 1) < 1e-10, all(df_mcap$Market_Cap_USD > 0))
  df_mcap
}

#' Calcula metricas de resumo anualizadas em USD Real (excesso sobre rf_real_usd).
compute_summary_metrics <- function(df_diario, df_mensal, asset_cols = ASSET_COLS, rf_real_usd = 0.02) {
  rf_d <- (1 + rf_real_usd)^(1 / 252) - 1
  rf_m <- (1 + rf_real_usd)^(1 / 12) - 1

  rows <- lapply(asset_cols, function(col) {
    r_d <- df_diario[[col]]
    r_m <- df_mensal[[col]]

    wealth <- cumprod(1 + r_d)
    n_years <- nrow(df_diario) / 252
    cagr <- tail(wealth, 1L)^(1 / n_years) - 1

    ret_arit_d <- mean(r_d) * 252
    ret_arit_m <- mean(r_m) * 12
    vol_d <- stats::sd(r_d) * sqrt(252)
    vol_m <- stats::sd(r_m) * sqrt(12)

    ex_d <- r_d - rf_d
    ex_m <- r_m - rf_m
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
      row.names           = NULL,
      stringsAsFactors    = FALSE
    )
  })
  dplyr::bind_rows(rows)
}

#' Executa coleta, harmonizacao, conversao para USD Real, coleta de Market Caps e salva .rda.
run_data_pipeline <- function(output_path = "data/retornos_usd_real.rda", rf_real_usd_ref = 0.02) {
  message("[1/6] Coletando IPCA (SGS/BCB) e US CPI / Juros EUA (FRED)...")

  ipca_raw <- fetch_bcb_sgs(433L, as.Date("2014-01-01"), Sys.Date(), chunk_years = 10L) |>
    dplyr::mutate(
      ym   = format(.data$date, "%Y-%m"),
      pi_m = .data$value / 100
    )

  cpi_raw <- fetch_fred_csv("CPIAUCNS") |>
    dplyr::filter(.data$date >= as.Date("2013-01-01"))
  # Remover eventuais NAs na ponta final para nao extrapolar inflacao americana
  last_non_na_cpi <- max(which(!is.na(cpi_raw$value)))
  cpi_raw <- cpi_raw[seq_len(last_non_na_cpi), , drop = FALSE]

  # Registrar e interpolar geometricamente eventuais lacunas internas (ex.: 2025-10 no BLS)
  na_mask <- is.na(cpi_raw$value) & cpi_raw$date >= as.Date("2014-01-01")
  cpi_interp_dates <- format(cpi_raw$date[na_mask], "%Y-%m")
  if (any(is.na(cpi_raw$value))) {
    cpi_raw$value <- exp(zoo::na.approx(log(cpi_raw$value), na.rm = FALSE))
  }
  stopifnot(!anyNA(cpi_raw$value))

  cpi_clean <- cpi_raw |>
    dplyr::arrange(.data$date) |>
    dplyr::mutate(
      ym      = format(.data$date, "%Y-%m"),
      pi_us_m = .data$value / dplyr::lag(.data$value) - 1
    ) |>
    dplyr::filter(.data$date >= as.Date("2014-01-01"), !is.na(.data$pi_us_m))

  last_ipca_month_start <- max(ipca_raw$date)
  last_cpi_month_start  <- max(cpi_clean$date)
  common_last_month     <- min(last_ipca_month_start, last_cpi_month_start)
  end_date_limit        <- lubridate::ceiling_date(common_last_month, "month") - 1L

  message(sprintf("  -> Ultimo IPCA: %s | Ultimo US CPI: %s | Corte comum: %s",
                  format(last_ipca_month_start, "%Y-%m"),
                  format(last_cpi_month_start, "%Y-%m"),
                  end_date_limit))
  if (length(cpi_interp_dates) > 0L) {
    message(sprintf("  -> US CPI interpolado geometricamente em: %s", paste(cpi_interp_dates, collapse = ", ")))
  }

  # Referencias de juros reais/nominais EUA (TIPS 10Y e T-Bill 3M)
  dfii10_clean <- fetch_fred_csv("DFII10") |> dplyr::filter(!is.na(.data$value))
  dtb3_clean   <- fetch_fred_csv("DTB3")   |> dplyr::filter(!is.na(.data$value))
  referencia_juros_eua <- list(
    tips_10y_real = tail(dfii10_clean$value, 1L) / 100,
    tips_10y_data = tail(dfii10_clean$date, 1L),
    tbill_3m_nom  = tail(dtb3_clean$value, 1L) / 100,
    tbill_3m_data = tail(dtb3_clean$date, 1L)
  )

  cdi_raw  <- fetch_bcb_sgs(12L, as.Date("2014-01-01"), end_date_limit, chunk_years = 5L)
  ptax_raw <- fetch_bcb_sgs(1L,  as.Date("2014-01-01"), end_date_limit, chunk_years = 5L)
  imab_raw <- fetch_bcb_sgs(12466L, as.Date("2014-01-01"), as.Date("2023-05-22"), chunk_years = 5L)

  message("[2/6] Coletando series do Yahoo Finance e Tesouro Transparente...")
  yahoo_tickers <- c("^BVSP", "SPY", "^GSPC", "XMAG", "IEF", "BTC-USD", MAG7_TICKERS)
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

  # Grade de dias uteis (segunda a sexta)
  btc_ad <- extract_clean_xts_col(y_env[["BTC-USD"]], "Ad")
  btc_start <- min(zoo::index(btc_ad))
  all_cal <- seq.Date(btc_start, end_date_limit, by = "day")
  grid_dates <- all_cal[lubridate::wday(all_cal) %in% 2:6]
  last_grid_date <- max(grid_dates)

  message(sprintf("[3/6] Construindo indices na grade de dias uteis (%s a %s, n = %d dias)...",
                  min(grid_dates), last_grid_date, length(grid_dates)))

  idx_cdi  <- align_to_grid(xts::xts(100 * cumprod(1 + cdi_raw$value / 100), order.by = cdi_raw$date), grid_dates)
  idx_ptax <- align_to_grid(xts::xts(ptax_raw$value, order.by = ptax_raw$date), grid_dates)

  # NTNB: emenda auditada SGS 12466 (ate 2023-05-22) + Tesouro IPCA+ 4-12a (2023-05-23+)
  imab_sgs_xts <- xts::xts(imab_raw$value, order.by = imab_raw$date)
  imab_splice_date <- max(imab_raw$date)

  overlap_start <- max(as.Date("2019-05-02"), min(zoo::index(td_ipca_xts)))
  overlap_grid <- grid_dates[grid_dates >= overlap_start & grid_dates <= imab_splice_date]
  imab_ov_sgs <- align_to_grid(imab_sgs_xts, overlap_grid)
  imab_ov_td  <- align_to_grid(td_ipca_xts, overlap_grid)
  r_ov_sgs <- diff(imab_ov_sgs) / head(imab_ov_sgs, -1L)
  r_ov_td  <- diff(imab_ov_td) / head(imab_ov_td, -1L)

  ov_df <- data.frame(
    date     = overlap_grid[-1L],
    ym       = format(overlap_grid[-1L], "%Y-%m"),
    r_imab   = r_ov_sgs,
    r_td     = r_ov_td,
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
    data_emenda               = imab_splice_date,
    overlap_inicio            = min(overlap_grid),
    overlap_fim               = max(overlap_grid),
    n_dias_sobreposicao       = nrow(ov_df),
    n_meses_sobreposicao      = nrow(ov_m),
    corr_diaria               = stats::cor(ov_df$r_imab, ov_df$r_td),
    corr_mensal               = stats::cor(ov_m$r_imab, ov_m$r_td),
    te_anual                  = stats::sd(ov_df$r_imab - ov_df$r_td) * sqrt(252),
    te_mensal_anual           = stats::sd(ov_m$r_imab - ov_m$r_td) * sqrt(12),
    diff_ret_anual            = (mean(ov_df$r_td) - mean(ov_df$r_imab)) * 252,
    serie_sobreposicao        = ov_df,
    serie_sobreposicao_mensal = ov_m
  )

  imab_before_dates <- grid_dates[grid_dates <= imab_splice_date]
  idx_ntnb_before <- align_to_grid(imab_sgs_xts, imab_before_dates)
  td_after_dates <- grid_dates[grid_dates >= imab_splice_date]
  idx_td_after <- align_to_grid(td_ipca_xts, td_after_dates)
  scale_imab <- tail(idx_ntnb_before, 1L) / idx_td_after[1L]
  idx_ntnb <- c(idx_ntnb_before, idx_td_after[-1L] * scale_imab)

  idx_bvsp <- align_to_grid(extract_clean_xts_col(y_env[["BVSP"]], "Ad"), grid_dates)
  idx_spy  <- align_to_grid(extract_clean_xts_col(y_env[["SPY"]], "Ad"), grid_dates)
  idx_gspc <- align_to_grid(extract_clean_xts_col(y_env[["GSPC"]], "Cl"), grid_dates)
  idx_ief  <- align_to_grid(extract_clean_xts_col(y_env[["IEF"]], "Ad"), grid_dates)
  idx_btc  <- align_to_grid(btc_ad, grid_dates)

  message("[4/6] Construindo Mag7, extraindo SP500_ex_Mag7 e coletando Market Caps em USD...")
  mag7_ad_mat <- sapply(MAG7_TICKERS, function(tk) {
    align_to_grid(extract_clean_xts_col(y_env[[tk]], "Ad"), grid_dates)
  })
  mag7_cl_mat <- sapply(MAG7_TICKERS, function(tk) {
    align_to_grid(extract_clean_xts_col(y_env[[tk]], "Cl"), grid_dates)
  })

  cl_T <- mag7_cl_mat[nrow(mag7_cl_mat), ]
  mcap_mat <- sweep(mag7_cl_mat, 2L, cl_T, "/")
  mcap_mat <- sweep(mcap_mat, 2L, mcap_now[MAG7_TICKERS], "*")
  mcap_mag7_total <- rowSums(mcap_mat)

  mag7_ret_mat <- mag7_ad_mat[-1L, , drop = FALSE] / mag7_ad_mat[-nrow(mag7_ad_mat), , drop = FALSE] - 1
  mcap_lag <- mcap_mat[-nrow(mcap_mat), , drop = FALSE]
  weights_mag7 <- sweep(mcap_lag, 1L, rowSums(mcap_lag), "/")
  r_mag7_usd <- rowSums(weights_mag7 * mag7_ret_mat)

  r_spy_usd <- idx_spy[-1L] / head(idx_spy, -1L) - 1
  ret_dates <- grid_dates[-1L]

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

  mcap_sp500_T <- tail(mcap_mag7_total, 1L) / omega_ref
  mcap_sp500_t <- mcap_sp500_T * (idx_gspc / tail(idx_gspc, 1L))
  omega_t <- pmin(pmax(mcap_mag7_total / mcap_sp500_t, 0.05), 0.45)
  omega_lag <- head(omega_t, -1L)

  r_sp500_ex_mag7_usd <- (r_spy_usd - omega_lag * r_mag7_usd) / (1 - omega_lag)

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

  market_caps_usd <- fetch_market_caps_usd(
    end_date_limit = end_date_limit,
    grid_dates     = grid_dates,
    idx_ptax       = idx_ptax,
    idx_bvsp       = idx_bvsp,
    mcap_mag7_vec  = mcap_now,
    omega_ref      = omega_ref
  )

  message("[5/6] Convertendo ativos BRL->USD e deflacionando pelo US CPI...")

  r_cdi_brl  <- idx_cdi[-1L] / head(idx_cdi, -1L) - 1
  r_ntnb_brl <- idx_ntnb[-1L] / head(idx_ntnb, -1L) - 1
  r_bvsp_brl <- idx_bvsp[-1L] / head(idx_bvsp, -1L) - 1
  r_ptax     <- idx_ptax[-1L] / head(idx_ptax, -1L) - 1
  r_ief_usd  <- idx_ief[-1L] / head(idx_ief, -1L) - 1
  r_btc_usd  <- idx_btc[-1L] / head(idx_btc, -1L) - 1

  # Conversao exata BRL nominal -> USD nominal: (1 + r_BRL) / (1 + r_PTAX) - 1
  r_cdi_usd  <- (1 + r_cdi_brl)  / (1 + r_ptax) - 1
  r_ntnb_usd <- (1 + r_ntnb_brl) / (1 + r_ptax) - 1
  r_bvsp_usd <- (1 + r_bvsp_brl) / (1 + r_ptax) - 1

  nom_usd <- data.frame(
    date          = ret_dates,
    ym            = format(ret_dates, "%Y-%m"),
    CDI           = r_cdi_usd,
    NTNB          = r_ntnb_usd,
    Bolsa_BR      = r_bvsp_usd,
    SP500_ex_Mag7 = r_sp500_ex_mag7_usd,
    Mag7          = r_mag7_usd,
    US_Bonds      = r_ief_usd,
    Bitcoin       = r_btc_usd,
    PTAX          = r_ptax,
    stringsAsFactors = FALSE
  )

  # Fator diario pro-rata de US CPI e IPCA
  first_ym_date <- lubridate::floor_date(min(ret_dates), "month")
  full_cal <- seq.Date(first_ym_date, end_date_limit, by = "day")
  full_bdays <- full_cal[lubridate::wday(full_cal) %in% 2:6]
  ym_counts <- data.frame(ym = format(full_bdays, "%Y-%m")) |>
    dplyr::count(.data$ym, name = "n_bdays_month")

  cpi_map <- cpi_clean |>
    dplyr::select("ym", "pi_us_m") |>
    dplyr::inner_join(ipca_raw |> dplyr::select("ym", "pi_m"), by = "ym") |>
    dplyr::inner_join(ym_counts, by = "ym") |>
    dplyr::mutate(cpi_daily_factor = (1 + .data$pi_us_m)^(1 / .data$n_bdays_month))

  nom_with_infl <- nom_usd |>
    dplyr::left_join(cpi_map, by = "ym")

  if (anyNA(nom_with_infl$cpi_daily_factor) || anyNA(nom_with_infl$pi_m)) {
    stop("Meses sem correspondencia de US CPI ou IPCA encontrados na grade.")
  }

  # Retornos diarios em USD Real: (1 + r_USD_nom) / (1 + pi_us_m)^(1/N_m) - 1
  retornos_diarios <- nom_with_infl |>
    dplyr::transmute(
      date = .data$date,
      dplyr::across(dplyr::all_of(ASSET_COLS), ~ (1 + .x) / .data$cpi_daily_factor - 1)
    )

  # Retornos mensais exatos em USD Real (meses completos a partir de 2014-10)
  first_full_ym <- format(lubridate::ceiling_date(min(grid_dates), "month"), "%Y-%m")
  retornos_mensais <- nom_with_infl |>
    dplyr::filter(.data$ym >= first_full_ym) |>
    dplyr::group_by(.data$ym) |>
    dplyr::summarise(
      date = max(.data$date),
      dplyr::across(
        dplyr::all_of(ASSET_COLS),
        ~ prod(1 + .x) / (1 + dplyr::first(.data$pi_us_m)) - 1
      ),
      .groups = "drop"
    ) |>
    dplyr::select("date", dplyr::all_of(ASSET_COLS)) |>
    as.data.frame()

  # Fatores macro mensais (PTAX, IPCA, US CPI, USD/BRL real e BRL/USD real para ALM)
  fatores_macro_mensais <- nom_with_infl |>
    dplyr::filter(.data$ym >= first_full_ym) |>
    dplyr::group_by(.data$ym) |>
    dplyr::summarise(
      date           = max(.data$date),
      r_ptax_nom     = prod(1 + .data$PTAX) - 1,
      ipca           = dplyr::first(.data$pi_m),
      cpi_us         = dplyr::first(.data$pi_us_m),
      r_usd_brl_real = (1 + .data$r_ptax_nom) / (1 + .data$ipca) - 1,
      r_brl_usd_real = (1 + .data$ipca) / ((1 + .data$r_ptax_nom) * (1 + .data$cpi_us)) - 1,
      .groups        = "drop"
    ) |>
    dplyr::select("date", "r_ptax_nom", "ipca", "cpi_us", "r_usd_brl_real", "r_brl_usd_real") |>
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

  retornos_diarios_anualizados <- retornos_diarios |>
    dplyr::mutate(dplyr::across(dplyr::all_of(ASSET_COLS), ~ .x * 252))

  retornos_mensais_anualizados <- retornos_mensais |>
    dplyr::mutate(dplyr::across(dplyr::all_of(ASSET_COLS), ~ .x * 12))

  stopifnot(
    !anyNA(retornos_diarios),
    !anyNA(retornos_mensais),
    !anyNA(retornos_diarios_anualizados),
    !anyNA(retornos_mensais_anualizados)
  )

  message("[6/6] Calculando diagnosticos em USD Real e salvando .rda...")
  resumo_metricas <- compute_summary_metrics(
    df_diario   = retornos_diarios,
    df_mensal   = retornos_mensais,
    asset_cols  = ASSET_COLS,
    rf_real_usd = rf_real_usd_ref
  )
  cov_anual_diaria <- stats::cov(retornos_diarios[, ASSET_COLS]) * 252
  cov_anual_mensal <- stats::cov(retornos_mensais[, ASSET_COLS]) * 12
  cor_diaria <- stats::cor(retornos_diarios[, ASSET_COLS])
  cor_mensal <- stats::cor(retornos_mensais[, ASSET_COLS])

  diagnosticos_coleta <- list(
    data_execucao   = Sys.time(),
    moeda_base      = "USD Real (descontado do US CPI)",
    rf_real_usd_ref = rf_real_usd_ref,
    janela = list(
      inicio_indices            = min(grid_dates),
      inicio_diario             = min(retornos_diarios$date),
      inicio_mensal             = min(retornos_mensais$date),
      fim                       = max(retornos_diarios$date),
      ultimo_ipca               = format(last_ipca_month_start, "%Y-%m"),
      ultimo_cpi_us             = format(last_cpi_month_start, "%Y-%m"),
      n_dias_uteis              = nrow(retornos_diarios),
      n_meses_completos         = nrow(retornos_mensais),
      max_diff_diario_vs_mensal = max_diff_consistencia
    ),
    auditoria_cpi_us = list(
      serie_fred          = "CPIAUCNS",
      meses_interpolados  = cpi_interp_dates,
      n_meses_interpolados = length(cpi_interp_dates),
      metodo              = "Interpolacao log-linear (geometrica) em lacuna oficial do BLS"
    ),
    referencia_juros_eua = referencia_juros_eua,
    fontes = data.frame(
      Serie = c(ASSET_COLS, "PTAX_USD_BRL", "US_CPI", "IPCA_BR"),
      Fonte = c(
        "BCB SGS 12 (convertido via PTAX para USD)",
        "BCB SGS 12466 (ate 2023-05-22) + Tesouro Transparente IPCA+ 4-12a (2023-05-23+), via PTAX",
        "Yahoo Finance (^BVSP, convertido via PTAX para USD)",
        "Sintetico: (SPY - omega*Mag7)/(1 - omega), calibrado com XMAG",
        "Cesta Market-Cap Weighted (AAPL, MSFT, GOOGL, AMZN, NVDA, META, TSLA)",
        "Yahoo Finance (IEF - US 7-10Y Treasury ETF)",
        "Yahoo Finance (BTC-USD)",
        "BCB SGS 1 (Dolar venda PTAX)",
        "FRED CPIAUCNS (US CPI-U NSA)",
        "BCB SGS 433 (IPCA variacao mensal %, fator para ALM BR)"
      ),
      Moeda_Original = c("BRL", "BRL", "BRL", "USD", "USD", "USD", "USD", "BRL/USD", "Indice EUA", "Indice BR"),
      Frequencia_Nativa = c("Diaria", "Diaria", "Diaria", "Diaria", "Diaria", "Diaria", "Diaria 24/7", "Diaria", "Mensal", "Mensal"),
      row.names = NULL,
      stringsAsFactors = FALSE
    ),
    auditoria_ntnb        = auditoria_ntnb,
    auditoria_ex_mag7     = auditoria_ex_mag7,
    market_caps_usd       = market_caps_usd,
    resumo_metricas       = resumo_metricas,
    fatores_macro_mensais = fatores_macro_mensais,
    cov_anual_diaria      = cov_anual_diaria,
    cov_anual_mensal      = cov_anual_mensal,
    cor_diaria            = cor_diaria,
    cor_mensal            = cor_mensal
  )

  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  save(
    retornos_diarios_anualizados,
    retornos_mensais_anualizados,
    retornos_diarios,
    retornos_mensais,
    market_caps_usd,
    diagnosticos_coleta,
    file     = output_path,
    compress = "xz"
  )

  message(sprintf("Concluido! Base USD Real salva em: %s", output_path))
  invisible(output_path)
}

if (sys.nframe() == 0L) {
  run_data_pipeline()
}
