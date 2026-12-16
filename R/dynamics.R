# Dependence dynamics and regime comparisons.
#
# Rolling Kendall tau and empirical tail-dependence (chi) estimates over
# fixed-length windows, empirical conditional exceedance probabilities, and
# a pre/post regime split of copula fits. Rank-based pseudo-observations
# are used inside each window/regime so that these diagnostics describe
# dependence alone, without marginal-model assumptions.
#
# Requires R/copulas.R to be sourced first (fit_all_copulas).

#' Rank-based pseudo-observations in (0, 1)
pseudo_obs <- function(x) {
  rank(x, ties.method = "average") / (length(x) + 1)
}

#' Empirical chi(q): P(V <= q | U <= q) (lower) or P(V >= 1-q | U >= 1-q)
#' (upper), for pseudo-observations u, v. As q -> 0, chi(q) tends to the
#' tail-dependence coefficient; at the q values usable in a 60-month
#' window (q = 0.10 gives about 6 conditioning observations) it is a noisy,
#' discrete diagnostic, not a precise estimate of the limit.
empirical_chi <- function(u, v, q = 0.10, lower = TRUE) {
  if (lower) {
    denom <- mean(u <= q)
    if (denom == 0) return(NA_real_)
    mean(u <= q & v <= q) / denom
  } else {
    denom <- mean(u >= 1 - q)
    if (denom == 0) return(NA_real_)
    mean(u >= 1 - q & v >= 1 - q) / denom
  }
}

#' Rolling-window dependence diagnostics
#'
#' For each window of `window` consecutive observations (dated by the
#' window's final month): Kendall's tau, Spearman's rho, and empirical
#' lower/upper chi at level `tail_q`, computed from within-window ranks.
rolling_dependence <- function(dates, x, y, window = 60L, tail_q = 0.10) {
  n <- length(x)
  stopifnot(length(y) == n, length(dates) == n, window >= 12L,
            window <= n)
  ends <- window:n
  rows <- lapply(ends, function(i) {
    idx <- (i - window + 1L):i
    u <- pseudo_obs(x[idx])
    v <- pseudo_obs(y[idx])
    data.frame(
      date = dates[i],
      start_date = dates[i - window + 1L],
      tau = cor(x[idx], y[idx], method = "kendall"),
      spearman = cor(x[idx], y[idx], method = "spearman"),
      chi_lower = empirical_chi(u, v, tail_q, lower = TRUE),
      chi_upper = empirical_chi(u, v, tail_q, lower = FALSE)
    )
  })
  do.call(rbind, rows)
}

#' Market episodes used to annotate rolling-dependence figures. Dates are
#' the episode months; a rolling window ending after an episode still
#' contains it for `window` months, so annotations mark when an episode
#' enters the window, not a window that isolates it.
dependence_episodes <- function() {
  data.frame(
    date = as.Date(c("2008-09-01", "2011-08-01", "2020-03-01",
                     "2022-06-01")),
    label = c("2008-09\nfinancial crisis", "2011-08\neuro-area debt crisis",
              "2020-03\nCOVID crash", "2022\ninflation bear market"),
    stringsAsFactors = FALSE
  )
}

#' Empirical conditional exceedance P(Y <= q_Y | X <= q_X), where q_X, q_Y
#' are the empirical q-quantiles of x and y. Returns the joint rate, the
#' conditional rate, and the counts behind them so small-sample noise is
#' visible (at q = 0.05 with 239 months, conditioning is on ~12 months).
empirical_conditional_exceedance <- function(x, y, q) {
  qx <- quantile(x, q, names = FALSE)
  qy <- quantile(y, q, names = FALSE)
  cond <- x <= qx
  joint <- cond & y <= qy
  list(q = q, threshold_x = qx, threshold_y = qy,
       n_condition = sum(cond), n_joint = sum(joint),
       joint_rate = mean(joint),
       conditional_rate = if (sum(cond) > 0) mean(y[cond] <= qy)
                          else NA_real_)
}

#' Regime split: copula fits before vs from `cutoff`
#'
#' Pseudo-observations are recomputed within each regime (rank-based, so
#' no marginal model is imposed) and all five families are refitted.
#' AIC values are comparable across families *within* a regime only:
#' the regimes have different sample sizes, so AIC levels must not be
#' compared across regimes. Parameter and implied-tau comparisons across
#' regimes are descriptive; with ~84 post-2020 monthly observations,
#' tail-dependence differences are estimated very imprecisely.
regime_copula_comparison <- function(dates, x, y,
                                     cutoff = as.Date("2020-01-01")) {
  fit_regime <- function(idx) {
    u <- pseudo_obs(x[idx])
    v <- pseudo_obs(y[idx])
    fits <- fit_all_copulas(u, v)
    list(n = length(idx), from = min(dates[idx]), to = max(dates[idx]),
         tau_empirical = cor(x[idx], y[idx], method = "kendall"),
         fits = fits, best = fits[[1L]])
  }
  list(cutoff = cutoff,
       pre = fit_regime(which(dates < cutoff)),
       post = fit_regime(which(dates >= cutoff)))
}
