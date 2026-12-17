# Pairs-bootstrap confidence intervals for fitted copula parameters.
#
# Rows of the PIT pair (u, v) are resampled with replacement and the
# selected copula family is refitted by MLE on each replicate. Percentile
# intervals are reported for the parameter(s), implied Kendall tau,
# tail-dependence coefficients, and conditional exceedance probabilities
# at q = 0.05 and q = 0.10, so parameter uncertainty is translated into
# the joint lower-tail quantities the case studies interpret.
#
# Scope: this is a pairs bootstrap conditional on the PIT values. It does
# not propagate first-stage marginal estimation uncertainty, and it treats
# monthly observations as exchangeable (no block structure for serial
# dependence). Both are stated limitations in the README.
#
# Requires R/copulas.R to be sourced first.

#' Quantities tracked across bootstrap replicates for one fit
copula_quantities <- function(fit) {
  c(rho = if (is.null(fit$rho) || is.na(fit$rho)) NA_real_ else fit$rho,
    theta = if (is.null(fit$theta) || is.na(fit$theta)) NA_real_
            else fit$theta,
    nu = if (is.null(fit$nu) || !is.finite(fit$nu)) NA_real_ else fit$nu,
    implied_tau = fit$kendall_tau_implied,
    tail_dep_lower = fit$tail_dep_lower,
    tail_dep_upper = fit$tail_dep_upper,
    cond_exceed_05 = conditional_exceedance_fit(0.05, fit),
    cond_exceed_10 = conditional_exceedance_fit(0.10, fit))
}

#' Pairs bootstrap for one copula family fitted to PIT pair (u, v)
#'
#' Returns the original fit, the B x quantities matrix of replicate
#' estimates, a percentile-CI summary data frame (quantities that are
#' structurally absent for the family, e.g. theta for Gaussian, are
#' dropped), and the number of failed replicates.
bootstrap_copula <- function(u, v, family, B = 500L, seed = 20261215L,
                             level = 0.95) {
  stopifnot(length(u) == length(v), B >= 50L)
  n <- length(u)
  original <- fit_copula(u, v, family)
  estimate <- copula_quantities(original)
  set.seed(seed)
  replicates <- matrix(NA_real_, nrow = B, ncol = length(estimate),
                       dimnames = list(NULL, names(estimate)))
  failures <- 0L
  for (b in seq_len(B)) {
    idx <- sample.int(n, n, replace = TRUE)
    fit_b <- tryCatch(fit_copula(u[idx], v[idx], family),
                      error = function(e) NULL)
    if (is.null(fit_b) || !is.finite(fit_b$loglik)) {
      failures <- failures + 1L
      next
    }
    replicates[b, ] <- copula_quantities(fit_b)
  }
  alpha <- 1 - level
  keep <- !is.na(estimate)
  ci <- do.call(rbind, lapply(names(estimate)[keep], function(qty) {
    vals <- replicates[, qty]
    vals <- vals[is.finite(vals)]
    data.frame(
      quantity = qty,
      estimate = unname(estimate[qty]),
      lower = unname(quantile(vals, alpha / 2, names = FALSE)),
      upper = unname(quantile(vals, 1 - alpha / 2, names = FALSE)),
      bootstrap_se = sd(vals),
      replicates_used = length(vals),
      stringsAsFactors = FALSE
    )
  }))
  rownames(ci) <- NULL
  list(family = family, B = B, level = level, seed = seed,
       original_fit = original, estimate = estimate,
       replicates = replicates, ci = ci, failures = failures,
       method = paste("Pairs bootstrap over PIT rows, percentile",
                      "intervals; marginal estimation uncertainty not",
                      "propagated."))
}
