#!/usr/bin/env Rscript
# Copula dependence case studies on monthly equity returns:
#   Case study 1: AAPL / MSFT
#   Case study 2: CTAS / FAST
# For each pair: marginal fits (normal / Student-t / skew-normal), PIT,
# five copula families compared by AIC, tail-dependence coefficients, and
# joint simulation checked against empirical joint exceedances.
#
# Usage (from the repository root):  Rscript scripts/run_case_studies.R
# Outputs: results/summary.md and figures in results/ (PNG + SVG).
# Data: Yahoo Finance monthly adjusted close (cached in data/raw/).
# If a download fails, that case study uses a documented simulation and
# its results are labelled as simulated.

set.seed(20261214L)
source(file.path("R", "copulas.R"))
source(file.path("R", "marginals.R"))
source(file.path("R", "data.R"))

dir.create("results", showWarnings = FALSE)

case_studies <- list(
  list(symbols = c("AAPL", "MSFT"), slug = "aapl_msft",
       title = "Case study 1: AAPL / MSFT"),
  list(symbols = c("CTAS", "FAST"), slug = "ctas_fast",
       title = "Case study 2: CTAS / FAST")
)

plot_both <- function(filename, width, height, draw) {
  png(file.path("results", paste0(filename, ".png")),
      width = width, height = height, res = 130)
  draw(); dev.off()
  svg(file.path("results", paste0(filename, ".svg")),
      width = width / 130, height = height / 130)
  draw(); dev.off()
}

run_case_study <- function(case) {
  loaded <- load_monthly_pair(case$symbols)
  if (!is.null(loaded)) {
    returns <- monthly_log_returns_pct(loaded$prices)
    provenance <- sprintf(
      "Historical market data: %s, %s to %s (%d monthly returns).",
      loaded$source, format(min(returns$date), "%Y-%m"),
      format(max(returns$date), "%Y-%m"), nrow(returns))
  } else {
    returns <- simulate_fallback_pair()
    provenance <- paste(
      "SIMULATED data (download unavailable): Student-t copula with",
      "scaled-t marginals, documented parameters in R/data.R. Results",
      "describe the simulation, not market history.")
  }
  cat(case$title, "-", provenance, "\n")

  x <- returns$asset1; y <- returns$asset2
  marg_x <- fit_marginals(x)
  marg_y <- fit_marginals(y)
  # PIT under each asset's AIC-selected marginal.
  u <- pit_marginal(x, marg_x$best)
  v <- pit_marginal(y, marg_y$best)

  fits <- fit_all_copulas(u, v)
  best <- fits[[1L]]

  # Joint simulation from the selected copula + selected marginals.
  n_sim <- 100000L
  u_sim <- simulate_fit(n_sim, best)
  x_sim <- quantile_marginal(u_sim[, 1L], marg_x$best)
  y_sim <- quantile_marginal(u_sim[, 2L], marg_y$best)

  # Empirical vs simulated joint exceedances.
  q05_x <- quantile(x, 0.05, names = FALSE)
  q05_y <- quantile(y, 0.05, names = FALSE)
  q95_x <- quantile(x, 0.95, names = FALSE)
  q95_y <- quantile(y, 0.95, names = FALSE)
  exceed <- data.frame(
    event = c("Both below own 5th percentile",
              "Both above own 95th percentile",
              "Both negative"),
    empirical = c(mean(x <= q05_x & y <= q05_y),
                  mean(x >= q95_x & y >= q95_y),
                  mean(x < 0 & y < 0)),
    simulated = c(mean(x_sim <= q05_x & y_sim <= q05_y),
                  mean(x_sim >= q95_x & y_sim >= q95_y),
                  mean(x_sim < 0 & y_sim < 0))
  )

  plot_both(paste0(case$slug, "_returns"), 1100, 650, function() {
    par(mfrow = c(2L, 1L), mar = c(3, 4, 2, 1))
    plot(returns$date, x, type = "h", col = "steelblue",
         xlab = "", ylab = "Return (%)",
         main = sprintf("%s monthly log returns", case$symbols[1L]))
    plot(returns$date, y, type = "h", col = "darkorange",
         xlab = "", ylab = "Return (%)",
         main = sprintf("%s monthly log returns", case$symbols[2L]))
  })

  plot_both(paste0(case$slug, "_pit_scatter"), 1100, 600, function() {
    par(mfrow = c(1L, 2L), mar = c(4, 4, 3, 1))
    plot(u, v, pch = 16L, cex = 0.6, col = rgb(0.1, 0.25, 0.55, 0.55),
         xlab = sprintf("PIT, %s", case$symbols[1L]),
         ylab = sprintf("PIT, %s", case$symbols[2L]),
         main = "Observed copula data")
    idx <- sample.int(n_sim, 2000L)
    plot(u_sim[idx, 1L], u_sim[idx, 2L], pch = 16L, cex = 0.6,
         col = rgb(0.65, 0.2, 0.1, 0.4),
         xlab = sprintf("PIT, %s", case$symbols[1L]),
         ylab = sprintf("PIT, %s", case$symbols[2L]),
         main = sprintf("Simulated from fitted %s copula", best$family))
  })

  list(case = case, returns = returns, provenance = provenance,
       marg_x = marg_x, marg_y = marg_y, fits = fits, best = best,
       exceed = exceed,
       tau_empirical = cor(x, y, method = "kendall"),
       rho_spearman = cor(x, y, method = "spearman"),
       pearson = cor(x, y))
}

results <- lapply(case_studies, run_case_study)

# ---- Summary ---------------------------------------------------------------
marginal_table <- function(res) {
  rows <- c()
  for (j in 1:2) {
    marg <- list(res$marg_x, res$marg_y)[[j]]
    for (fam in c("normal", "student_t", "skew_normal")) {
      f <- marg[[fam]]
      rows <- c(rows, sprintf("| %s | %s | %s | %.1f |%s",
                              res$case$symbols[j], fam,
                              marginal_params(f), f$aic,
                              if (identical(marg$best$family, fam))
                                " **selected** |" else " |"))
    }
  }
  rows
}

copula_table <- function(res) {
  vapply(res$fits, function(f) {
    param <- if (f$family %in% c("gaussian", "student_t")) {
      sprintf("rho=%.4f%s", f$rho,
              if (is.finite(f$nu)) sprintf(", nu=%.2f", f$nu) else "")
    } else {
      sprintf("theta=%.4f", f$theta)
    }
    sprintf("| %s | %s | %.2f | %.1f | %.3f | %.3f | %.3f |",
            f$family, param, f$loglik, f$aic, f$kendall_tau_implied,
            f$tail_dep_lower, f$tail_dep_upper)
  }, character(1))
}

lines <- c("# Results summary", "")
for (res in results) {
  lines <- c(lines,
    sprintf("## %s", res$case$title), "",
    sprintf("**Data provenance:** %s", res$provenance), "",
    sprintf(paste0("Monthly percentage log returns. Empirical dependence: ",
                   "Pearson %.3f, Spearman %.3f, Kendall tau %.3f."),
            res$pearson, res$rho_spearman, res$tau_empirical), "",
    "### Marginal fits", "",
    "| Asset | Family | Parameters | AIC | |",
    "|---|---|---|---:|---|",
    marginal_table(res), "",
    "### Copula fits (PIT under selected marginals), sorted by AIC", "",
    "| Copula | Parameters | Log-likelihood | AIC | Implied tau | Lower tail dep. | Upper tail dep. |",
    "|---|---|---:|---:|---:|---:|---:|",
    copula_table(res), "",
    sprintf("Selected copula by AIC: **%s**.", res$best$family), "",
    "### Joint exceedances: empirical vs simulated", "",
    "Simulated from the selected copula and selected marginals",
    "(100,000 draws).", "",
    "| Event | Empirical | Simulated |",
    "|---|---:|---:|",
    sprintf("| %s | %.4f | %.4f |", res$exceed$event,
            res$exceed$empirical, res$exceed$simulated), "")
}
lines <- c(lines, sprintf("Generated %s with %s.",
                          format(Sys.Date(), "%Y-%m-%d"), R.version.string))
writeLines(lines, file.path("results", "summary.md"))
cat(paste(lines, collapse = "\n"), "\n")
