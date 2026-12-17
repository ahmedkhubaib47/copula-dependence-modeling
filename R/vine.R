# Three-asset C-vine copula with Gaussian pair copulas.
#
# Structure (root asset 1, the first column after ordering):
#   Tree 1: c12(u1, u2), c13(u1, u3)          -- unconditional pairs
#   Tree 2: c23|1(u2|1, u3|1)                 -- conditional pair, where
#           u2|1 = C(u2 | u1), u3|1 = C(u3 | u1) are h-function
#           (Rosenblatt) transforms under the tree-1 pair copulas.
# Estimation is sequential (tree by tree) by Gaussian-copula MLE, and the
# simplified-vine assumption is imposed: the conditional pair copula does
# not depend on the realized value of u1 beyond the transforms.
#
# With all-Gaussian pair copulas the C-vine is equivalent to a
# trivariate Gaussian copula whose correlation matrix is built from the
# three pair parameters (see `implied_rho_23` below). The construction is
# implemented explicitly -- h-functions, Rosenblatt transform, inverse
# simulation -- because it is the same machinery a non-Gaussian vine
# (e.g. Clayton/Student-t pairs, which can carry tail dependence) uses;
# the Gaussian special case is the tractable, testable baseline and its
# zero tail dependence is a stated limitation, checked against empirical
# joint exceedances in the case study.
#
# Requires R/copulas.R to be sourced first.

#' Gaussian copula h-function: C(u | v) = P(U <= u | V = v)
gaussian_h <- function(u, v, rho) {
  pnorm((qnorm(clip_u(u)) - rho * qnorm(clip_u(v))) / sqrt(1 - rho^2))
}

#' Inverse h-function: u such that C(u | v) = w (simulation step)
gaussian_hinv <- function(w, v, rho) {
  pnorm(rho * qnorm(clip_u(v)) +
          sqrt(1 - rho^2) * qnorm(clip_u(w)))
}

#' Fit a 3-asset Gaussian C-vine to pseudo-observations U (n x 3)
#'
#' `root` selects the root column; the other two keep their order.
#' Returns the three pair parameters, sequential log-likelihood
#' (sum of the three pair-copula log-densities), AIC (k = 3), the implied
#' unconditional correlation/tau for the non-root pair, and labels.
fit_cvine_gaussian <- function(U, root = 1L) {
  U <- as.matrix(U)
  stopifnot(ncol(U) == 3L, root %in% 1:3)
  labels <- colnames(U)
  if (is.null(labels)) labels <- c("asset1", "asset2", "asset3")
  ord <- c(root, setdiff(1:3, root))
  W <- U[, ord, drop = FALSE]
  colnames(W) <- labels[ord]

  fit12 <- fit_copula(W[, 1L], W[, 2L], "gaussian")
  fit13 <- fit_copula(W[, 1L], W[, 3L], "gaussian")
  # Rosenblatt transforms into tree 2.
  u2_given_1 <- gaussian_h(W[, 2L], W[, 1L], fit12$rho)
  u3_given_1 <- gaussian_h(W[, 3L], W[, 1L], fit13$rho)
  fit23 <- fit_copula(u2_given_1, u3_given_1, "gaussian")

  rho12 <- fit12$rho; rho13 <- fit13$rho; rho23_cond <- fit23$rho
  # Implied unconditional correlation of the non-root pair under the
  # Gaussian vine (partial-correlation identity).
  rho23 <- rho12 * rho13 +
    rho23_cond * sqrt((1 - rho12^2) * (1 - rho13^2))
  loglik <- sum(dgaussian_copula(W[, 1L], W[, 2L], rho12)) +
    sum(dgaussian_copula(W[, 1L], W[, 3L], rho13)) +
    sum(dgaussian_copula(u2_given_1, u3_given_1, rho23_cond))
  taus <- c(tau_12 = 2 / pi * asin(rho12),
            tau_13 = 2 / pi * asin(rho13),
            tau_23_implied = 2 / pi * asin(rho23))
  names(taus) <- c(sprintf("%s/%s", labels[ord[1L]], labels[ord[2L]]),
                   sprintf("%s/%s", labels[ord[1L]], labels[ord[3L]]),
                   sprintf("%s/%s (implied)", labels[ord[2L]],
                           labels[ord[3L]]))
  list(labels = labels, order = ord, root_label = labels[root],
       rho_12 = rho12, rho_13 = rho13, rho_23_given_1 = rho23_cond,
       rho_23_implied = rho23, implied_taus = taus,
       loglik = loglik, aic = -2 * loglik + 2 * 3L, n = nrow(U),
       pair_fits = list(fit12 = fit12, fit13 = fit13,
                        fit23_conditional = fit23))
}

#' Rosenblatt transform of U under a fitted vine: if the vine is the true
#' model, the three columns are iid Uniform(0, 1).
rosenblatt_cvine <- function(U, fit) {
  W <- as.matrix(U)[, fit$order, drop = FALSE]
  w1 <- W[, 1L]
  w2 <- gaussian_h(W[, 2L], W[, 1L], fit$rho_12)
  u3_given_1 <- gaussian_h(W[, 3L], W[, 1L], fit$rho_13)
  w3 <- gaussian_h(u3_given_1, w2, fit$rho_23_given_1)
  out <- cbind(w1, w2, w3)
  colnames(out) <- fit$labels[fit$order]
  out
}

#' Simulate n draws from a fitted Gaussian C-vine by inverse Rosenblatt:
#' draw iid uniforms, then invert the h-functions tree by tree.
#' Columns are returned in the original asset order.
simulate_cvine_gaussian <- function(n, fit) {
  w1 <- runif(n); w2 <- runif(n); w3 <- runif(n)
  u1 <- w1
  u2 <- gaussian_hinv(w2, u1, fit$rho_12)
  # u2|1 equals w2 by construction, so the conditional pair is inverted
  # against w2 to get u3|1, then against u1 to get u3.
  u3_given_1 <- gaussian_hinv(w3, w2, fit$rho_23_given_1)
  u3 <- gaussian_hinv(u3_given_1, u1, fit$rho_13)
  W <- cbind(u1, u2, u3)
  out <- W[, order(fit$order), drop = FALSE]
  colnames(out) <- fit$labels
  out
}

#' Empirical vs simulated joint lower-tail exceedances for 3 assets on
#' the pseudo-observation scale: all three below q, and at least two
#' below q, for each q in `qs`.
vine_joint_exceedance <- function(U_empirical, U_simulated,
                                  qs = c(0.05, 0.10)) {
  rows <- lapply(qs, function(q) {
    emp_below <- rowSums(U_empirical <= q)
    sim_below <- rowSums(U_simulated <= q)
    data.frame(
      event = c(sprintf("All three below %.0fth percentile", 100 * q),
                sprintf("At least two below %.0fth percentile", 100 * q)),
      empirical = c(mean(emp_below == 3L), mean(emp_below >= 2L)),
      simulated = c(mean(sim_below == 3L), mean(sim_below >= 2L)),
      empirical_count = c(sum(emp_below == 3L), sum(emp_below >= 2L)),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}
