#!/usr/bin/env Rscript
# Copula dependence case studies on monthly equity returns:
#   Case study 1: AAPL / MSFT
#   Case study 2: CTAS / FAST
#   Three-asset extension: AAPL / MSFT / NVDA (Gaussian C-vine)
#
# For each pair: marginal fits (normal / Student-t / skew-normal), PIT,
# five copula families compared by AIC, tail-dependence coefficients,
# joint simulation checked against empirical joint exceedances, plus:
#   * rolling 60-month Kendall tau and empirical chi (tail dependence)
#   * conditional exceedance probabilities P(Y in lower tail | X in
#     lower tail) under each fitted copula vs empirical
#   * pre-2020 vs post-2020 regime split of copula fits
#   * pairs-bootstrap confidence intervals (500 replicates) for the
#     AIC-selected copula
# The three-asset extension fits all three pairwise copula sets and a
# simplified Gaussian C-vine (root AAPL), and checks vine-simulated joint
# exceedances against empirical ones.
#
# Usage (from the repository root):  Rscript scripts/run_case_studies.R
# Outputs: results/summary.md and figures in results/ (PNG + SVG).
# Data: Yahoo Finance monthly adjusted close (cached in data/raw/).
# If a pair download fails, that case study uses a documented simulation
# and its results are labeled as simulated. If the NVDA download fails,
# the third asset falls back to CTAS (already cached for case study 2)
# and the summary says so.

started <- proc.time()[["elapsed"]]
set.seed(20261214L)
source(file.path("R", "copulas.R"))
source(file.path("R", "marginals.R"))
source(file.path("R", "data.R"))
source(file.path("R", "dynamics.R"))
source(file.path("R", "vine.R"))
source(file.path("R", "bootstrap.R"))

dir.create("results", showWarnings = FALSE)

case_studies <- list(
  list(symbols = c("AAPL", "MSFT"), slug = "aapl_msft",
       title = "Case study 1: AAPL / MSFT", boot_seed = 20261215L),
  list(symbols = c("CTAS", "FAST"), slug = "ctas_fast",
       title = "Case study 2: CTAS / FAST", boot_seed = 20261216L)
)

plot_both <- function(filename, width, height, draw) {
  png(file.path("results", paste0(filename, ".png")),
      width = width, height = height, res = 130)
  draw(); dev.off()
  svg(file.path("results", paste0(filename, ".svg")),
      width = width / 130, height = height / 130)
  draw(); dev.off()
}

param_string <- function(f) {
  if (f$family %in% c("gaussian", "student_t")) {
    sprintf("rho=%.4f%s", f$rho,
            if (is.finite(f$nu)) sprintf(", nu=%.2f", f$nu) else "")
  } else {
    sprintf("theta=%.4f", f$theta)
  }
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

  # --- Rolling dependence dynamics (60-month windows) ---
  roll <- rolling_dependence(returns$date, x, y, window = 60L,
                             tail_q = 0.10)

  # --- Conditional exceedance: empirical vs each fitted copula ---
  cond_rows <- lapply(c(0.05, 0.10), function(q) {
    emp <- empirical_conditional_exceedance(x, y, q)
    model <- vapply(fits, function(f) conditional_exceedance_fit(q, f),
                    numeric(1))
    list(q = q, empirical = emp, model = model)
  })
  names(cond_rows) <- c("q05", "q10")

  # --- Regime split: pre-2020 vs post-2020 ---
  regime <- regime_copula_comparison(returns$date, x, y,
                                     cutoff = as.Date("2020-01-01"))

  # --- Pairs bootstrap for the selected copula ---
  boot <- bootstrap_copula(u, v, best$family, B = 500L,
                           seed = case$boot_seed)
  cat(sprintf("%s bootstrap: %d replicates, %d failures\n",
              case$title, boot$B, boot$failures))

  # --- Figures ---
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
    idx <- sample.int(n_sim, 900L)
    plot(u_sim[idx, 1L], u_sim[idx, 2L], pch = 16L, cex = 0.6,
         col = rgb(0.65, 0.2, 0.1, 0.4),
         xlab = sprintf("PIT, %s", case$symbols[1L]),
         ylab = sprintf("PIT, %s", case$symbols[2L]),
         main = sprintf("Simulated from fitted %s copula", best$family))
  })

  episodes <- dependence_episodes()
  episodes <- episodes[episodes$date >= min(roll$date) &
                         episodes$date <= max(roll$date), ]
  plot_both(paste0(case$slug, "_rolling_dependence"), 1100, 700,
            function() {
    par(mfrow = c(2L, 1L), mar = c(3, 4, 2.5, 1))
    plot(roll$date, roll$tau, type = "l", lwd = 2, col = "steelblue",
         ylim = range(c(roll$tau, 0), na.rm = TRUE),
         xlab = "", ylab = "Kendall tau",
         main = sprintf("%s / %s: rolling 60-month Kendall tau",
                        case$symbols[1L], case$symbols[2L]))
    abline(h = cor(x, y, method = "kendall"), lty = 2, col = "gray40")
    abline(v = episodes$date, lty = 3, col = "firebrick")
    text(episodes$date, par("usr")[4L], labels = episodes$label,
         pos = 1, cex = 0.62, col = "firebrick")
    plot(roll$date, roll$chi_lower, type = "l", lwd = 2,
         col = "firebrick", ylim = c(0, 0.9),
         xlab = "Window end month", ylab = "Empirical chi(0.10)",
         main = "Rolling empirical tail dependence (chi at q = 0.10)")
    lines(roll$date, roll$chi_upper, lwd = 2, col = "darkorange")
    abline(h = 0.10, lty = 2, col = "gray40")
    abline(v = episodes$date, lty = 3, col = "firebrick")
    legend("topleft", legend = c("Lower tail", "Upper tail",
                                 "Independence (0.10)"),
           col = c("firebrick", "darkorange", "gray40"),
           lty = c(1, 1, 2), lwd = 2, bty = "n", cex = 0.8)
  })

  cond_mat <- rbind(
    "q = 0.05" = c(empirical = cond_rows$q05$empirical$conditional_rate,
                   cond_rows$q05$model),
    "q = 0.10" = c(empirical = cond_rows$q10$empirical$conditional_rate,
                   cond_rows$q10$model)
  )
  plot_both(paste0(case$slug, "_conditional_exceedance"), 1100, 600,
            function() {
    par(mar = c(5, 4, 3, 1))
    barplot(cond_mat, beside = TRUE,
            col = c("firebrick", "steelblue"),
            ylim = c(0, max(cond_mat) * 1.25),
            ylab = "P(Y in lower tail | X in lower tail)",
            main = sprintf("%s / %s: conditional exceedance, empirical vs fitted copulas",
                           case$symbols[1L], case$symbols[2L]),
            legend.text = rownames(cond_mat),
            args.legend = list(bty = "n", cex = 0.85), las = 2)
    abline(h = c(0.05, 0.10), lty = 3, col = "gray40")
  })

  boot_param <- if (best$family %in% c("gaussian", "student_t")) "rho"
                else "theta"
  boot_ci_row <- boot$ci[boot$ci$quantity == boot_param, ]
  plot_both(paste0(case$slug, "_bootstrap"), 900, 550, function() {
    par(mar = c(4, 4, 3, 1))
    vals <- boot$replicates[, boot_param]
    hist(vals[is.finite(vals)], breaks = 30, col = "steelblue",
         border = "white",
         xlab = sprintf("Bootstrap %s (%s copula)", boot_param,
                        best$family),
         main = sprintf("%s / %s: pairs-bootstrap distribution (B = %d)",
                        case$symbols[1L], case$symbols[2L], boot$B))
    abline(v = boot_ci_row$estimate, lwd = 2, col = "firebrick")
    abline(v = c(boot_ci_row$lower, boot_ci_row$upper), lwd = 2,
           lty = 2, col = "firebrick")
    legend("topright",
           legend = c("Estimate", "95% percentile CI"),
           col = "firebrick", lty = c(1, 2), lwd = 2, bty = "n",
           cex = 0.85)
  })

  list(case = case, returns = returns, provenance = provenance,
       marg_x = marg_x, marg_y = marg_y, fits = fits, best = best,
       exceed = exceed, roll = roll, cond_rows = cond_rows,
       regime = regime, boot = boot,
       tau_empirical = cor(x, y, method = "kendall"),
       rho_spearman = cor(x, y, method = "spearman"),
       pearson = cor(x, y))
}

# ---- Three-asset extension ---------------------------------------------------
run_three_asset <- function() {
  symbols <- c("AAPL", "MSFT", "NVDA")
  loaded <- load_monthly_assets(symbols)
  third_note <- "NVDA downloaded via the Yahoo Finance pipeline in R/data.R."
  if (is.null(loaded)) {
    # Fall back to an already-cached ticker and say so in the summary.
    symbols <- c("AAPL", "MSFT", "CTAS")
    loaded <- load_monthly_assets(symbols)
    third_note <- paste("NVDA download failed; third asset is CTAS,",
                        "already cached for case study 2.")
  }
  if (is.null(loaded)) {
    cat("Three-asset extension skipped: data unavailable\n")
    return(NULL)
  }
  returns <- monthly_log_returns_pct(loaded$prices)
  provenance <- sprintf(
    "Historical market data: %s, %s to %s (%d monthly returns). %s",
    loaded$source, format(min(returns$date), "%Y-%m"),
    format(max(returns$date), "%Y-%m"), nrow(returns), third_note)
  cat("Three-asset extension -", provenance, "\n")

  # Marginals + PIT per asset (same pipeline as the pair studies).
  margs <- lapply(symbols, function(s) fit_marginals(returns[[s]]))
  names(margs) <- symbols
  U <- sapply(symbols, function(s)
    pit_marginal(returns[[s]], margs[[s]]$best))
  colnames(U) <- symbols

  # Pairwise copula fits for all three pairs.
  pair_idx <- combn(3L, 2L, simplify = FALSE)
  pairwise <- lapply(pair_idx, function(idx) {
    fits <- fit_all_copulas(U[, idx[1L]], U[, idx[2L]])
    list(symbols = symbols[idx], fits = fits, best = fits[[1L]],
         tau_empirical = cor(returns[[symbols[idx[1L]]]],
                             returns[[symbols[idx[2L]]]],
                             method = "kendall"))
  })

  # Simplified Gaussian C-vine, root = first asset (AAPL).
  vine <- fit_cvine_gaussian(U, root = 1L)
  n_sim <- 100000L
  U_vine_sim <- simulate_cvine_gaussian(n_sim, vine)
  joint <- vine_joint_exceedance(U, U_vine_sim, qs = c(0.05, 0.10))
  tau_empirical_pairs <- vapply(pairwise, function(p) p$tau_empirical,
                                numeric(1))
  # Vine implied taus are ordered (root/2, root/3, 2/3 implied), which
  # matches combn order (1-2, 1-3, 2-3) for root = 1.
  tau_vine_pairs <- unname(vine$implied_taus)

  slug <- sprintf("three_asset_%s", tolower(symbols[3L]))
  plot_both(paste0(slug, "_vine"), 1100, 600, function() {
    par(mfrow = c(1L, 2L), mar = c(7, 4, 3, 1))
    barplot(rbind(empirical = joint$empirical,
                  simulated = joint$simulated),
            beside = TRUE, col = c("firebrick", "steelblue"),
            names.arg = c("All <5th", ">=2 <5th", "All <10th",
                          ">=2 <10th"),
            ylim = c(0, max(joint$empirical, joint$simulated) * 1.45),
            ylab = "Rate", las = 2,
            main = "Joint lower-tail exceedance:\nempirical vs C-vine",
            legend.text = c("Empirical", "Vine simulated"),
            args.legend = list(bty = "n", cex = 0.8))
    pair_labels <- vapply(pairwise, function(p)
      paste(p$symbols, collapse = "/"), character(1))
    barplot(rbind(empirical = tau_empirical_pairs,
                  vine = tau_vine_pairs),
            beside = TRUE, col = c("firebrick", "steelblue"),
            names.arg = pair_labels, ylab = "Kendall tau", las = 2,
            ylim = c(0, max(tau_empirical_pairs, tau_vine_pairs) * 1.3),
            main = "Pairwise Kendall tau:\nempirical vs vine-implied",
            legend.text = c("Empirical", "Vine-implied"),
            args.legend = list(bty = "n", cex = 0.8))
  })

  list(symbols = symbols, slug = slug, returns = returns,
       provenance = provenance, margs = margs, pairwise = pairwise,
       vine = vine, joint = joint,
       tau_empirical_pairs = tau_empirical_pairs,
       tau_vine_pairs = tau_vine_pairs)
}

results <- lapply(case_studies, run_case_study)
three <- run_three_asset()

# ---- Summary -----------------------------------------------------------------
# Display labels for internal family identifiers in the generated summary.
family_label <- function(family) {
  labels <- c(normal = "Normal", student_t = "Student-t",
              skew_normal = "Skew-normal", gaussian = "Gaussian",
              clayton = "Clayton", gumbel = "Gumbel", frank = "Frank")
  unname(labels[family])
}
marginal_table <- function(res) {
  rows <- c()
  for (j in 1:2) {
    marg <- list(res$marg_x, res$marg_y)[[j]]
    for (fam in c("normal", "student_t", "skew_normal")) {
      f <- marg[[fam]]
      rows <- c(rows, sprintf("| %s | %s | %s | %.1f |%s",
                              res$case$symbols[j], family_label(fam),
                              marginal_params(f), f$aic,
                              if (identical(marg$best$family, fam))
                                " **selected** |" else " |"))
    }
  }
  rows
}

copula_table <- function(fits) {
  vapply(fits, function(f) {
    sprintf("| %s | %s | %.2f | %.1f | %.3f | %.3f | %.3f |",
            family_label(f$family), param_string(f), f$loglik, f$aic,
            f$kendall_tau_implied, f$tail_dep_lower, f$tail_dep_upper)
  }, character(1))
}

rolling_lines <- function(res) {
  roll <- res$roll
  i_min <- which.min(roll$tau); i_max <- which.max(roll$tau)
  c("### Rolling dependence dynamics (60-month windows)", "",
    sprintf(paste0("Rolling Kendall tau ranges from %.3f (window ending ",
                   "%s) to %.3f (window ending %s); first window %.3f, ",
                   "last window %.3f, full-sample tau %.3f. Empirical ",
                   "chi(0.10) averages %.3f in the lower tail (range ",
                   "%.3f-%.3f) and %.3f in the upper tail (range ",
                   "%.3f-%.3f), against 0.10 under independence. ",
                   "Each 60-month window contains only about 6 ",
                   "observations beyond the 10th percentile, so chi ",
                   "moves in steps of roughly 1/6 and is a noisy ",
                   "diagnostic, not a precise tail-dependence estimate. ",
                   "Episode markers in the figure show when a crisis ",
                   "month enters the window; it then remains in the ",
                   "window for 60 months. The first window (%s to %s) ",
                   "already contains the 2008-09 financial crisis and ",
                   "the 2011 euro-area debt crisis, which therefore ",
                   "have no separate marker."),
            roll$tau[i_min], format(roll$date[i_min], "%Y-%m"),
            roll$tau[i_max], format(roll$date[i_max], "%Y-%m"),
            roll$tau[1L], roll$tau[nrow(roll)], res$tau_empirical,
            mean(roll$chi_lower), min(roll$chi_lower),
            max(roll$chi_lower), mean(roll$chi_upper),
            min(roll$chi_upper), max(roll$chi_upper),
            format(roll$start_date[1L], "%Y-%m"),
            format(roll$date[1L], "%Y-%m")), "",
    sprintf("Figure: `results/%s_rolling_dependence.png` (SVG alongside).",
            res$case$slug), "")
}

conditional_lines <- function(res) {
  rows <- c()
  for (key in c("q05", "q10")) {
    cr <- res$cond_rows[[key]]
    rows <- c(rows, sprintf(
      "| %.2f | %.3f (%d/%d months) | %s | %.2f |",
      cr$q, cr$empirical$conditional_rate, cr$empirical$n_joint,
      cr$empirical$n_condition,
      paste(sprintf("%.3f", cr$model), collapse = " | "), cr$q))
  }
  fam_names <- names(res$cond_rows$q05$model)
  sel05 <- res$cond_rows$q05$model[res$best$family]
  emp05 <- res$cond_rows$q05$empirical$conditional_rate
  c("### Conditional exceedance probabilities (joint lower-tail risk)", "",
    sprintf(paste0("P(%s below its q-quantile | %s below its ",
                   "q-quantile). Model values are C(q, q)/q under each ",
                   "fitted copula; empirical values condition on the ",
                   "%s tail. Under independence the value equals q; ",
                   "under comonotonicity it equals 1."),
            res$case$symbols[2L], res$case$symbols[1L],
            res$case$symbols[1L]), "",
    sprintf("| q | Empirical | %s | Independence |",
            paste(family_label(fam_names), collapse = " | ")),
    sprintf("|---:|---:|%s---:|",
            paste(rep("---:|", length(fam_names)), collapse = "")),
    rows, "",
    sprintf(paste0("At q = 0.05 the empirical conditional probability is ",
                   "%.3f, i.e. %.1fx the independence benchmark; the ",
                   "AIC-selected %s copula implies %.3f. Empirical ",
                   "values rest on %d conditioning months at q = 0.05, ",
                   "so they carry wide binomial uncertainty and should ",
                   "be read as orders of magnitude."),
            emp05, emp05 / 0.05, family_label(res$best$family), sel05,
            res$cond_rows$q05$empirical$n_condition), "",
    sprintf("Figure: `results/%s_conditional_exceedance.png` (SVG alongside).",
            res$case$slug), "")
}

regime_lines <- function(res) {
  reg <- res$regime
  fams <- c("gaussian", "student_t", "clayton", "gumbel", "frank")
  rows <- vapply(fams, function(fam) {
    pre <- reg$pre$fits[[fam]]; post <- reg$post$fits[[fam]]
    sprintf("| %s | %s | %.1f | %.3f | %s | %.1f | %.3f |",
            family_label(fam), param_string(pre), pre$aic, pre$kendall_tau_implied,
            param_string(post), post$aic, post$kendall_tau_implied)
  }, character(1))
  c("### Regime split: pre-2020 vs post-2020", "",
    sprintf(paste0("Rank-based pseudo-observations recomputed within ",
                   "each regime; all five families refitted. Pre-2020: ",
                   "%d months (%s to %s), empirical tau %.3f, best by ",
                   "AIC: %s. Post-2020: %d months (%s to %s), empirical ",
                   "tau %.3f, best by AIC: %s. AIC is comparable across ",
                   "families within a regime only (sample sizes ",
                   "differ). The post-2020 regime has %d monthly ",
                   "observations, so its parameters — tail-dependence ",
                   "parameters especially — are imprecise; differences ",
                   "are descriptive, not tested."),
            reg$pre$n, format(reg$pre$from, "%Y-%m"),
            format(reg$pre$to, "%Y-%m"), reg$pre$tau_empirical,
            family_label(reg$pre$best$family),
            reg$post$n, format(reg$post$from, "%Y-%m"),
            format(reg$post$to, "%Y-%m"), reg$post$tau_empirical,
            family_label(reg$post$best$family), reg$post$n), "",
    "| Copula | Pre-2020 params | Pre AIC | Pre implied tau | Post-2020 params | Post AIC | Post implied tau |",
    "|---|---|---:|---:|---|---:|---:|",
    rows, "")
}

bootstrap_lines <- function(res) {
  boot <- res$boot
  labels <- c(rho = "rho", theta = "theta", nu = "nu",
              implied_tau = "Implied Kendall tau",
              tail_dep_lower = "Lower tail dependence",
              tail_dep_upper = "Upper tail dependence",
              cond_exceed_05 = "Cond. exceedance q=0.05",
              cond_exceed_10 = "Cond. exceedance q=0.10")
  rows <- vapply(seq_len(nrow(boot$ci)), function(i) {
    r <- boot$ci[i, ]
    sprintf("| %s | %.4f | [%.4f, %.4f] | %.4f |",
            labels[[r$quantity]], r$estimate, r$lower, r$upper,
            r$bootstrap_se)
  }, character(1))
  c(sprintf("### Bootstrap confidence intervals (%s copula)",
            family_label(res$best$family)), "",
    sprintf(paste0("Pairs bootstrap over PIT rows, B = %d replicates, ",
                   "%d failures, 95%% percentile intervals. Marginal ",
                   "estimation uncertainty is not propagated and months ",
                   "are treated as exchangeable. Tail-dependence ",
                   "intervals of [0, 0] are structural (the selected ",
                   "family imposes zero tail dependence), not evidence ",
                   "that tail dependence is absent."),
            boot$B, boot$failures), "",
    "| Quantity | Estimate | 95% CI | Bootstrap SE |",
    "|---|---:|---:|---:|",
    rows, "",
    sprintf("Figure: `results/%s_bootstrap.png` (SVG alongside).",
            res$case$slug), "")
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
    copula_table(res$fits), "",
    sprintf("Selected copula by AIC: **%s**.", family_label(res$best$family)), "",
    "### Joint exceedances: empirical vs simulated", "",
    "Simulated from the selected copula and selected marginals",
    "(100,000 draws).", "",
    "| Event | Empirical | Simulated |",
    "|---|---:|---:|",
    sprintf("| %s | %.4f | %.4f |", res$exceed$event,
            res$exceed$empirical, res$exceed$simulated), "",
    rolling_lines(res),
    conditional_lines(res),
    regime_lines(res),
    bootstrap_lines(res))
}

if (!is.null(three)) {
  vine <- three$vine
  pair_rows <- vapply(three$pairwise, function(p) {
    sprintf("| %s / %s | %.3f | %s | %s | %.1f | %.3f |",
            p$symbols[1L], p$symbols[2L], p$tau_empirical,
            family_label(p$best$family), param_string(p$best), p$best$aic,
            p$best$kendall_tau_implied)
  }, character(1))
  marg_rows <- vapply(three$symbols, function(s) {
    sprintf("| %s | %s | %s |", s, family_label(three$margs[[s]]$best$family),
            marginal_params(three$margs[[s]]$best))
  }, character(1))
  lines <- c(lines,
    sprintf("## Three-asset extension: %s",
            paste(three$symbols, collapse = " / ")), "",
    sprintf("**Data provenance:** %s", three$provenance), "",
    "### Selected marginals", "",
    "| Asset | Family | Parameters |",
    "|---|---|---|",
    marg_rows, "",
    "### Pairwise copula fits (best of five families by AIC, per pair)", "",
    "| Pair | Empirical tau | Best copula | Parameters | AIC | Implied tau |",
    "|---|---:|---|---|---:|---:|",
    pair_rows, "",
    "### Simplified Gaussian C-vine (root: AAPL)", "",
    sprintf(paste0("Tree 1: rho(%s,%s) = %.4f, rho(%s,%s) = %.4f. ",
                   "Tree 2 conditional pair: rho(%s,%s | %s) = %.4f, ",
                   "estimated on Rosenblatt transforms ",
                   "u2|1 = C(u2|u1), u3|1 = C(u3|u1) under the ",
                   "simplified-vine assumption. Implied unconditional ",
                   "rho(%s,%s) = %.4f. Vine log-likelihood %.2f, ",
                   "AIC %.1f (k = 3). With Gaussian pair copulas the ",
                   "vine is equivalent to a trivariate Gaussian copula ",
                   "and has zero tail dependence; the joint-exceedance ",
                   "check below shows what that costs in the lower tail."),
            three$symbols[1L], three$symbols[2L], vine$rho_12,
            three$symbols[1L], three$symbols[3L], vine$rho_13,
            three$symbols[2L], three$symbols[3L], three$symbols[1L],
            vine$rho_23_given_1,
            three$symbols[2L], three$symbols[3L],
            vine$rho_23_implied, vine$loglik, vine$aic), "",
    "| Pair | Empirical tau | Vine-implied tau |",
    "|---|---:|---:|",
    sprintf("| %s | %.3f | %.3f |",
            vapply(three$pairwise, function(p)
              paste(p$symbols, collapse = " / "), character(1)),
            three$tau_empirical_pairs, three$tau_vine_pairs), "",
    "### Joint exceedances: empirical vs vine-simulated", "",
    "Simulated from the fitted C-vine (100,000 draws) on the PIT scale;",
    "empirical counts in parentheses.", "",
    "| Event | Empirical | Vine simulated |",
    "|---|---:|---:|",
    sprintf("| %s | %.4f (%d %s) | %.4f |", three$joint$event,
            three$joint$empirical, three$joint$empirical_count,
            ifelse(three$joint$empirical_count == 1L, "month", "months"),
            three$joint$simulated), "",
    sprintf("Figure: `results/%s_vine.png` (SVG alongside).",
            three$slug), "")
}

elapsed <- proc.time()[["elapsed"]] - started
lines <- c(lines,
  sprintf("Generated %s with %s. Script runtime %.1f seconds.",
          format(Sys.Date(), "%Y-%m-%d"), R.version.string, elapsed))
writeLines(lines, file.path("results", "summary.md"))
cat(paste(lines, collapse = "\n"), "\n")
cat(sprintf("Runtime: %.1f seconds\n", elapsed))
