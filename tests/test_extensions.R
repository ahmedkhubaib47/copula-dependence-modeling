#!/usr/bin/env Rscript
# Tests for the extension modules: copula CDFs / conditional exceedance,
# rolling dependence and regime split (R/dynamics.R), the Gaussian C-vine
# (R/vine.R), and pairs-bootstrap intervals (R/bootstrap.R). All checks
# use simulated data with known truth or closed-form values.
# Run from the repository root:  Rscript tests/test_extensions.R
# Exits with a non-zero status if any check fails.

source(file.path("R", "copulas.R"))
source(file.path("R", "dynamics.R"))
source(file.path("R", "vine.R"))
source(file.path("R", "bootstrap.R"))

failures <- 0L
n_checks <- 0L
check <- function(name, condition) {
  n_checks <<- n_checks + 1L
  cat(sprintf("[%s] %s\n", if (isTRUE(condition)) "PASS" else "FAIL", name))
  if (!isTRUE(condition)) failures <<- failures + 1L
}
near <- function(estimate, truth, tol) abs(estimate - truth) < tol

# --- Copula CDF closed forms -------------------------------------------------
# Gaussian: C(0.5, 0.5; rho) = 1/4 + asin(rho) / (2 pi).
check("Gaussian CDF at median (closed form)",
      near(copula_cdf(0.5, 0.5, "gaussian", rho = 0.5),
           0.25 + asin(0.5) / (2 * pi), 1e-7))
check("Gaussian CDF at rho = 0 is independence",
      near(copula_cdf(0.3, 0.7, "gaussian", rho = 0), 0.21, 1e-8))
# NB: a Student-t copula at rho = 0 is NOT independence (the common
# mixing variable still induces tail dependence); it tends to
# independence only as nu -> Inf, and to the Gaussian copula in general.
check("Student-t CDF tends to independence as nu -> Inf (rho = 0)",
      near(copula_cdf(0.3, 0.7, "student_t", rho = 0, nu = 200), 0.21,
           1e-3))
check("Student-t CDF at rho = 0 still has joint lower-tail mass",
      copula_cdf(0.05, 0.05, "student_t", rho = 0, nu = 5) > 0.05^2)
check("Student-t CDF exceeds independence for rho > 0 in lower tail",
      copula_cdf(0.05, 0.05, "student_t", rho = 0.5, nu = 5) > 0.05^2)
# Archimedean CDFs at the diagonal against hand-computed values.
check("Clayton CDF diagonal",
      near(copula_cdf(0.1, 0.1, "clayton", theta = 1),
           (2 * 0.1^-1 - 1)^-1, 1e-12))
check("Gumbel CDF diagonal",
      near(copula_cdf(0.1, 0.1, "gumbel", theta = 2),
           exp(-sqrt(2) * (-log(0.1))), 1e-12))
check("Frank CDF tends to independence as theta -> 0",
      near(copula_cdf(0.3, 0.7, "frank", theta = 0.02), 0.21, 0.005))

# Densities are mixed partial derivatives of the CDFs (finite differences).
mixed_partial <- function(u, v, family, ...) {
  h <- 1e-4
  (copula_cdf(u + h, v + h, family, ...) -
     copula_cdf(u + h, v - h, family, ...) -
     copula_cdf(u - h, v + h, family, ...) +
     copula_cdf(u - h, v - h, family, ...)) / (4 * h^2)
}
check("Gaussian density = d2C/dudv",
      near(exp(dgaussian_copula(0.3, 0.7, 0.5)),
           mixed_partial(0.3, 0.7, "gaussian", rho = 0.5), 0.01))
check("Clayton density = d2C/dudv",
      near(exp(dclayton_copula(0.3, 0.7, 1.2)),
           mixed_partial(0.3, 0.7, "clayton", theta = 1.2), 0.01))
check("Gumbel density = d2C/dudv",
      near(exp(dgumbel_copula(0.3, 0.7, 1.6)),
           mixed_partial(0.3, 0.7, "gumbel", theta = 1.6), 0.01))
check("Frank density = d2C/dudv",
      near(exp(dfrank_copula(0.3, 0.7, 4)),
           mixed_partial(0.3, 0.7, "frank", theta = 4), 0.01))

# --- Conditional exceedance closed-form checks --------------------------------
for (q in c(0.05, 0.10)) {
  check(sprintf("Conditional exceedance under independence = q (q=%.2f)", q),
        near(conditional_exceedance(q, "independence"), q, 1e-12))
  check(sprintf("Conditional exceedance under comonotonicity = 1 (q=%.2f)",
                q),
        near(conditional_exceedance(q, "comonotonic"), 1, 1e-12))
}
check("Upper conditional exceedance under independence = 1 - q",
      near(conditional_exceedance_upper(0.95, "independence"), 0.05, 1e-12))
check("Upper conditional exceedance under comonotonicity = 1",
      near(conditional_exceedance_upper(0.95, "comonotonic"), 1, 1e-12))
# At matched Kendall tau = 0.38, Clayton (lower tail dependence) must give
# a higher joint lower-tail conditional probability than Gaussian (none).
tau0 <- 0.38
ce_clayton <- conditional_exceedance(0.05, "clayton",
                                     theta = 2 * tau0 / (1 - tau0))
ce_gaussian <- conditional_exceedance(0.05, "gaussian",
                                      rho = sin(pi * tau0 / 2))
cat(sprintf("Cond. exceedance q=0.05 at tau=0.38: Clayton %.3f, Gaussian %.3f\n",
            ce_clayton, ce_gaussian))
check("Clayton joint lower-tail probability exceeds Gaussian at matched tau",
      ce_clayton > ce_gaussian + 0.05)
# Gumbel asymmetry: upper-tail conditional exceedance exceeds lower-tail.
check("Gumbel upper exceedance exceeds lower at symmetric levels",
      conditional_exceedance_upper(0.95, "gumbel", theta = 1.6) >
        conditional_exceedance(0.05, "gumbel", theta = 1.6))

# --- Rolling dependence --------------------------------------------------------
set.seed(11L)
dates <- seq.Date(as.Date("2007-02-01"), by = "month", length.out = 239L)
x_same <- rnorm(239L)
roll_same <- rolling_dependence(dates, x_same, x_same, window = 60L)
check("Rolling tau = 1 for identical series",
      all(abs(roll_same$tau - 1) < 1e-12))
check("Rolling chi = 1 for identical series",
      all(abs(roll_same$chi_lower - 1) < 1e-12) &&
        all(abs(roll_same$chi_upper - 1) < 1e-12))
check("Rolling output rows and end dates",
      nrow(roll_same) == 239L - 60L + 1L &&
        roll_same$date[1L] == dates[60L] &&
        roll_same$date[nrow(roll_same)] == dates[239L])
set.seed(12L)
roll_ind <- rolling_dependence(dates, rnorm(239L), rnorm(239L),
                               window = 60L)
cat(sprintf("Rolling tau under independence: mean %.3f, range [%.3f, %.3f]\n",
            mean(roll_ind$tau), min(roll_ind$tau), max(roll_ind$tau)))
check("Rolling tau centered near 0 under independence",
      abs(mean(roll_ind$tau)) < 0.08)
check("Empirical chi under independence near q on average",
      abs(mean(roll_ind$chi_lower) - 0.10) < 0.08)

# Empirical conditional exceedance counts.
ece <- empirical_conditional_exceedance(x_same, x_same, 0.05)
check("Empirical conditional exceedance = 1 for identical series",
      near(ece$conditional_rate, 1, 1e-12) && ece$n_joint == ece$n_condition)

# --- Regime split ---------------------------------------------------------------
set.seed(13L)
n_pre <- 155L; n_post <- 84L
u_pre <- simulate_copula(n_pre, "gaussian", rho = 0)
u_post <- simulate_copula(n_post, "gaussian", rho = 0.8)
reg_dates <- seq.Date(as.Date("2007-02-01"), by = "month",
                      length.out = n_pre + n_post)
reg_x <- qnorm(c(u_pre[, 1L], u_post[, 1L]))
reg_y <- qnorm(c(u_pre[, 2L], u_post[, 2L]))
regime <- regime_copula_comparison(reg_dates, reg_x, reg_y,
                                   cutoff = reg_dates[n_pre + 1L])
cat(sprintf("Regime tau: pre %.3f (n=%d), post %.3f (n=%d)\n",
            regime$pre$tau_empirical, regime$pre$n,
            regime$post$tau_empirical, regime$post$n))
check("Regime sample sizes", regime$pre$n == n_pre &&
        regime$post$n == n_post)
check("Regime split detects dependence increase",
      regime$post$tau_empirical > regime$pre$tau_empirical + 0.3)

# --- C-vine ----------------------------------------------------------------------
# h-function round trip.
uu <- c(0.05, 0.3, 0.5, 0.9); vv <- c(0.8, 0.2, 0.5, 0.1)
check("Gaussian h / inverse-h round trip",
      max(abs(gaussian_hinv(gaussian_h(uu, vv, 0.6), vv, 0.6) - uu)) < 1e-10)

true_vine <- list(labels = c("A", "B", "C"), order = 1:3,
                  rho_12 = 0.55, rho_13 = 0.45, rho_23_given_1 = 0.35)
set.seed(21L)
U_sim <- simulate_cvine_gaussian(20000L, true_vine)
check("Vine simulated margins uniform",
      all(abs(colMeans(U_sim) - 0.5) < 0.01))
# Empirical taus on a 6,000-draw subset: base R Kendall tau is O(n^2).
U_tau <- U_sim[seq_len(6000L), ]
emp_taus <- c(cor(U_tau[, 1L], U_tau[, 2L], method = "kendall"),
              cor(U_tau[, 1L], U_tau[, 3L], method = "kendall"),
              cor(U_tau[, 2L], U_tau[, 3L], method = "kendall"))
true_taus <- 2 / pi * asin(c(0.55, 0.45,
                             0.55 * 0.45 + 0.35 * sqrt((1 - 0.55^2) *
                                                         (1 - 0.45^2))))
cat(sprintf("Vine pairwise taus simulated: %s (true %s)\n",
            paste(sprintf("%.3f", emp_taus), collapse = ", "),
            paste(sprintf("%.3f", true_taus), collapse = ", ")))
check("Vine simulation recovers pairwise taus",
      all(abs(emp_taus - true_taus) < 0.03))

# Fit on a 4,000-draw subset (fit_copula's Kendall-tau start is O(n^2)).
fit_vine <- fit_cvine_gaussian(U_sim[seq_len(4000L), ])
cat(sprintf("Vine fit: rho12=%.3f rho13=%.3f rho23|1=%.3f (true 0.55/0.45/0.35)\n",
            fit_vine$rho_12, fit_vine$rho_13, fit_vine$rho_23_given_1))
check("Vine fit recovers tree-1 parameters",
      near(fit_vine$rho_12, 0.55, 0.04) && near(fit_vine$rho_13, 0.45, 0.04))
check("Vine fit recovers conditional parameter",
      near(fit_vine$rho_23_given_1, 0.35, 0.04))
check("Vine implied non-root tau matches empirical",
      near(unname(fit_vine$implied_taus[3L]), emp_taus[3L], 0.03))

# Rosenblatt transform under the true vine: iid uniform.
W <- rosenblatt_cvine(U_sim, true_vine)
check("Rosenblatt transform margins uniform under true vine",
      all(abs(colMeans(W) - 0.5) < 0.01))
check("Rosenblatt transform columns uncorrelated under true vine",
      max(abs(cor(W)[upper.tri(cor(W))])) < 0.03)

# Independence vine: joint exceedances match closed forms.
indep_vine <- list(labels = c("A", "B", "C"), order = 1:3,
                   rho_12 = 0, rho_13 = 0, rho_23_given_1 = 0)
set.seed(22L)
U_indep <- simulate_cvine_gaussian(60000L, indep_vine)
jex <- vine_joint_exceedance(U_indep, U_indep, qs = 0.10)
cat(sprintf("Independence vine: all-below-10th %.4f (true 0.001), at-least-two %.4f (true 0.028)\n",
            jex$empirical[1L], jex$empirical[2L]))
check("Independence vine all-below rate = q^3",
      near(jex$empirical[1L], 0.001, 0.0008))
check("Independence vine at-least-two rate = 3q^2(1-q) + q^3",
      near(jex$empirical[2L], 3 * 0.01 * 0.9 + 0.001, 0.006))

# --- Bootstrap -------------------------------------------------------------------
set.seed(31L)
u_boot <- simulate_copula(400L, "gaussian", rho = 0.6)
boot <- bootstrap_copula(u_boot[, 1L], u_boot[, 2L], "gaussian",
                         B = 200L, seed = 32L)
rho_ci <- boot$ci[boot$ci$quantity == "rho", ]
cat(sprintf("Bootstrap rho: estimate %.3f, 95%% CI [%.3f, %.3f] (true 0.60)\n",
            rho_ci$estimate, rho_ci$lower, rho_ci$upper))
check("Bootstrap CI contains true rho",
      rho_ci$lower < 0.6 && rho_ci$upper > 0.6)
check("Bootstrap CI width sane",
      (rho_ci$upper - rho_ci$lower) > 0.04 &&
        (rho_ci$upper - rho_ci$lower) < 0.35)
check("Bootstrap no failed replicates", boot$failures == 0L)
check("Bootstrap conditional-exceedance CI ordered",
      all(boot$ci$lower <= boot$ci$estimate + 1e-9) &&
        all(boot$ci$upper >= boot$ci$lower))

# Coverage sanity: repeated simulated datasets, nominal 90% intervals.
# 24 repetitions is too few to verify 90% coverage precisely; the check is
# that coverage is not grossly below nominal (>= 15/24 would be a >4 sd
# event under true 90% coverage if intervals were badly anti-conservative
# in the other direction -- this guards against broken resampling).
set.seed(33L)
reps <- 24L
covered <- 0L
for (r in seq_len(reps)) {
  u_r <- simulate_copula(250L, "gaussian", rho = 0.55)
  boot_r <- bootstrap_copula(u_r[, 1L], u_r[, 2L], "gaussian",
                             B = 80L, seed = 1000L + r, level = 0.90)
  ci_r <- boot_r$ci[boot_r$ci$quantity == "rho", ]
  if (ci_r$lower <= 0.55 && ci_r$upper >= 0.55) covered <- covered + 1L
}
cat(sprintf("Bootstrap 90%% CI coverage sanity: %d/%d covered\n",
            covered, reps))
check("Bootstrap coverage not grossly below nominal", covered >= 15L)

cat(sprintf("\n%d checks, %d failure(s)\n", n_checks, failures))
if (failures > 0L) quit(status = 1L)
