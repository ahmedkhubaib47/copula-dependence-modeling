#!/usr/bin/env Rscript
# Estimator tests: parameter recovery on simulated data with known truth,
# for all five copula families and the marginal fits.
# Run from the repository root:  Rscript tests/test_copulas.R
# Exits with a non-zero status if any check fails.

source(file.path("R", "copulas.R"))
source(file.path("R", "marginals.R"))

failures <- 0L
check <- function(name, condition) {
  cat(sprintf("[%s] %s\n", if (isTRUE(condition)) "PASS" else "FAIL", name))
  if (!isTRUE(condition)) failures <<- failures + 1L
}
near <- function(estimate, truth, tol) abs(estimate - truth) < tol

set.seed(42L)
n <- 15000L

# --- Gaussian ---------------------------------------------------------------
u <- simulate_copula(n, "gaussian", rho = 0.65)
f <- fit_copula(u[, 1L], u[, 2L], "gaussian")
cat(sprintf("Gaussian recovery: rho=%.4f (true 0.65)\n", f$rho))
check("Gaussian rho recovered", near(f$rho, 0.65, 0.03))
check("Gaussian implied tau", near(f$kendall_tau_implied,
                                   2 / pi * asin(0.65), 0.03))

# --- Student-t ---------------------------------------------------------------
u <- simulate_copula(n, "student_t", rho = 0.55, nu = 6)
f <- fit_copula(u[, 1L], u[, 2L], "student_t")
cat(sprintf("Student-t recovery: rho=%.4f nu=%.2f (true 0.55, 6)\n",
            f$rho, f$nu))
check("Student-t rho recovered", near(f$rho, 0.55, 0.04))
check("Student-t nu recovered", near(f$nu, 6, 2))
check("Student-t tail dependence positive", f$tail_dep_lower > 0.05)

# --- Clayton ------------------------------------------------------------------
u <- simulate_copula(n, "clayton", theta = 1.5)
f <- fit_copula(u[, 1L], u[, 2L], "clayton")
cat(sprintf("Clayton recovery: theta=%.4f (true 1.50)\n", f$theta))
check("Clayton theta recovered", near(f$theta, 1.5, 0.15))
check("Clayton lower tail dependence",
      near(f$tail_dep_lower, 2^(-1 / 1.5), 0.06))
check("Clayton upper tail dependence zero", f$tail_dep_upper == 0)

# --- Gumbel -------------------------------------------------------------------
u <- simulate_copula(n, "gumbel", theta = 1.8)
f <- fit_copula(u[, 1L], u[, 2L], "gumbel")
cat(sprintf("Gumbel recovery: theta=%.4f (true 1.80)\n", f$theta))
check("Gumbel theta recovered", near(f$theta, 1.8, 0.12))
check("Gumbel upper tail dependence",
      near(f$tail_dep_upper, 2 - 2^(1 / 1.8), 0.06))
check("Gumbel lower tail dependence zero", f$tail_dep_lower == 0)
# Simulated margins must be uniform.
check("Gumbel simulated margins uniform",
      near(mean(u[, 1L]), 0.5, 0.015) && near(mean(u[, 2L]), 0.5, 0.015))

# --- Frank --------------------------------------------------------------------
u <- simulate_copula(n, "frank", theta = 5)
f <- fit_copula(u[, 1L], u[, 2L], "frank")
cat(sprintf("Frank recovery: theta=%.4f (true 5.00)\n", f$theta))
check("Frank theta recovered", near(f$theta, 5, 0.6))
check("Frank simulated margins uniform",
      near(mean(u[, 1L]), 0.5, 0.015) && near(mean(u[, 2L]), 0.5, 0.015))

# --- Model selection picks the generating family ------------------------------
set.seed(99L)
u_clayton <- simulate_copula(8000L, "clayton", theta = 2)
fits <- fit_all_copulas(u_clayton[, 1L], u_clayton[, 2L])
cat(sprintf("AIC ranking on Clayton data: %s\n",
            paste(names(fits), collapse = " < ")))
check("Clayton selected by AIC on Clayton data",
      identical(fits[[1L]]$family, "clayton"))

set.seed(100L)
u_gumbel <- simulate_copula(8000L, "gumbel", theta = 2)
fits_g <- fit_all_copulas(u_gumbel[, 1L], u_gumbel[, 2L])
cat(sprintf("AIC ranking on Gumbel data: %s\n",
            paste(names(fits_g), collapse = " < ")))
check("Gumbel selected by AIC on Gumbel data",
      identical(fits_g[[1L]]$family, "gumbel"))

# --- Marginals ------------------------------------------------------------------
set.seed(5L)
x_t <- 0.5 + 3 * rt(10000L, df = 5)
marg <- fit_marginals(x_t)
cat(sprintf("Marginal recovery (t data): selected=%s df=%.2f (true 5)\n",
            marg$best$family, marg$student_t$nu))
check("Student-t marginal selected on t data",
      identical(marg$best$family, "student_t"))
check("Student-t marginal df recovered", near(marg$student_t$nu, 5, 1.5))

# Skew-normal: simulate by the conditioning construction.
set.seed(6L)
alpha_true <- -4
delta <- alpha_true / sqrt(1 + alpha_true^2)
u0 <- rnorm(10000L); u1 <- rnorm(10000L)
x_sn <- 1 + 2 * (delta * abs(u0) + sqrt(1 - delta^2) * u1)
marg_sn <- fit_marginals(x_sn)
cat(sprintf("Marginal recovery (skew-normal data): selected=%s alpha=%.2f (true -4)\n",
            marg_sn$best$family, marg_sn$skew_normal$alpha))
check("Skew-normal marginal selected on skew-normal data",
      identical(marg_sn$best$family, "skew_normal"))
check("Skew-normal alpha sign and magnitude recovered",
      marg_sn$skew_normal$alpha < -1.5)

# PIT / quantile round trip under the fitted skew-normal.
p_grid <- c(0.05, 0.25, 0.5, 0.75, 0.95)
q_grid <- quantile_marginal(p_grid, marg_sn$skew_normal)
check("Skew-normal PIT/quantile round trip",
      max(abs(pit_marginal(q_grid, marg_sn$skew_normal) - p_grid)) < 1e-4)

cat(sprintf("\n%d failure(s)\n", failures))
if (failures > 0L) quit(status = 1L)
