# Monthly price acquisition with a documented simulation fallback.
#
# Primary source: Yahoo Finance chart API (monthly adjusted close). Stooq
# was attempted during reconstruction but its download endpoint presented
# a JavaScript browser check. Prices are cached under data/raw/
# (git-ignored). If a download fails, monthly returns are simulated from a
# documented copula/marginal specification and results are labelled as
# simulated.

#' Download adjusted prices for one symbol from Yahoo Finance
download_yahoo_prices <- function(symbol, range = "20y", interval = "1mo") {
  if (!requireNamespace("jsonlite", quietly = TRUE)) return(NULL)
  url <- sprintf(
    "https://query1.finance.yahoo.com/v8/finance/chart/%s?range=%s&interval=%s&events=div,splits",
    symbol, range, interval)
  tmp <- tempfile(fileext = ".json")
  ok <- tryCatch({
    download.file(url, tmp, quiet = TRUE, method = "libcurl",
                  headers = c("User-Agent" = "Mozilla/5.0"))
    TRUE
  }, error = function(e) FALSE, warning = function(w) FALSE)
  if (!ok || !file.exists(tmp) || file.info(tmp)$size < 100) return(NULL)
  parsed <- tryCatch(jsonlite::fromJSON(tmp), error = function(e) NULL)
  if (is.null(parsed)) return(NULL)
  result <- parsed$chart$result
  if (is.null(result) || length(result) == 0L) return(NULL)
  ts <- result$timestamp[[1L]]
  adj <- result$indicators$adjclose[[1L]]$adjclose[[1L]]
  if (is.null(ts) || is.null(adj)) return(NULL)
  out <- data.frame(
    date = as.Date(as.POSIXct(ts, origin = "1970-01-01", tz = "UTC")),
    adj_close = as.numeric(adj)
  )
  out <- out[is.finite(out$adj_close) & out$adj_close > 0, ]
  # One observation per calendar month (keep the last).
  out$month <- format(out$date, "%Y-%m")
  out <- out[!duplicated(out$month, fromLast = TRUE), ]
  out[order(out$date), c("date", "adj_close")]
}

#' Load monthly prices for any number of symbols, from cache or download.
#'
#' Series are aligned by calendar month (not exact bar date): the final,
#' in-progress monthly bar carries the download date, which differs
#' across symbols downloaded on different days, and an exact-date merge
#' would silently drop that month. The returned `date` is the first of
#' each month; the last month is partial if downloaded mid-month.
load_monthly_assets <- function(symbols,
                                cache_dir = file.path("data", "raw")) {
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  series <- lapply(symbols, function(sym) {
    cache <- file.path(cache_dir, paste0(sym, "_monthly.csv"))
    if (file.exists(cache)) {
      d <- read.csv(cache, stringsAsFactors = FALSE)
      d$date <- as.Date(d$date)
      return(d)
    }
    d <- download_yahoo_prices(sym)
    if (!is.null(d)) write.csv(d, cache, row.names = FALSE)
    d
  })
  if (any(vapply(series, is.null, logical(1)))) return(NULL)
  merged <- NULL
  for (j in seq_along(symbols)) {
    d <- series[[j]]
    d$month <- format(d$date, "%Y-%m")
    d <- d[!duplicated(d$month, fromLast = TRUE), ]
    d <- data.frame(month = d$month, price = d$adj_close,
                    stringsAsFactors = FALSE)
    names(d)[2L] <- symbols[j]
    merged <- if (is.null(merged)) d else merge(merged, d, by = "month")
  }
  merged <- merged[order(merged$month), ]
  prices <- data.frame(date = as.Date(paste0(merged$month, "-01")),
                       merged[, symbols, drop = FALSE],
                       check.names = FALSE)
  rownames(prices) <- NULL
  list(prices = prices,
       source = sprintf("Yahoo Finance monthly adjusted close, %s",
                        paste(symbols, collapse = ", ")))
}

#' Load monthly prices for a pair (columns renamed asset1/asset2)
load_monthly_pair <- function(symbols,
                              cache_dir = file.path("data", "raw")) {
  loaded <- load_monthly_assets(symbols, cache_dir = cache_dir)
  if (is.null(loaded)) return(NULL)
  names(loaded$prices) <- c("date", "asset1", "asset2")
  loaded
}

#' Percentage monthly log returns for every non-date price column
monthly_log_returns_pct <- function(prices) {
  assets <- setdiff(names(prices), "date")
  out <- data.frame(date = prices$date[-1L])
  for (a in assets) out[[a]] <- 100 * diff(log(prices[[a]]))
  out
}

#' Documented simulation fallback for one pair: Student-t copula with
#' scaled-t marginals at illustrative monthly magnitudes. NOT estimates
#' from the original project.
simulate_fallback_pair <- function(n = 240L, rho = 0.55, nu_copula = 6,
                                   seed = 20261214L) {
  set.seed(seed)
  u <- simulate_copula(n, "student_t", rho = rho, nu = nu_copula)
  # Monthly % returns: location 0.8, scale 4.5, df 6 (asset 1);
  # location 0.7, scale 3.8, df 7 (asset 2).
  data.frame(
    date = seq.Date(as.Date("2006-01-31"), by = "month", length.out = n),
    asset1 = 0.8 + 4.5 * qt(u[, 1L], df = 6),
    asset2 = 0.7 + 3.8 * qt(u[, 2L], df = 7)
  )
}
