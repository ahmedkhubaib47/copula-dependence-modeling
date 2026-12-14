# Marginal distribution fits for monthly returns: normal, scaled
# Student-t, and Azzalini skew-normal (density implemented directly).
# Each fit provides MLEs, AIC, PIT (CDF) and quantile functions so the
# copula stage and joint simulation can use the selected marginal.

#' Azzalini skew-normal density / CDF
#'
#' f(z) = (2/omega) phi((z-xi)/omega) Phi(alpha (z-xi)/omega).
#' The CDF uses Owen's T function via numerical integration of its
#' defining integral, which is adequate at monthly sample sizes.
dsn <- function(x, xi, omega, alpha, log = FALSE) {
  z <- (x - xi) / omega
  ll <- log(2) - log(omega) + dnorm(z, log = TRUE) +
    pnorm(alpha * z, log.p = TRUE)
  if (log) ll else exp(ll)
}

owens_t <- function(h, a) {
  if (a == 0) return(0)
  integrand <- function(t) exp(-0.5 * h^2 * (1 + t^2)) / (1 + t^2)
  (1 / (2 * pi)) * integrate(integrand, 0, a,
                             rel.tol = 1e-9, subdivisions = 200L)$value
}

psn <- function(x, xi, omega, alpha) {
  z <- (x - xi) / omega
  vapply(z, function(zz) pnorm(zz) - 2 * owens_t(zz, alpha), numeric(1))
}

qsn <- function(p, xi, omega, alpha) {
  vapply(p, function(pp) {
    lo <- xi - 12 * omega; hi <- xi + 12 * omega
    uniroot(function(x) psn(x, xi, omega, alpha) - pp,
            interval = c(lo, hi), tol = 1e-8)$root
  }, numeric(1))
}

#' Fit normal / scaled-t / skew-normal marginals by MLE and compare by AIC
fit_marginals <- function(x) {
  x <- x[is.finite(x)]
  mu <- mean(x); sd_mle <- sqrt(mean((x - mu)^2))
  ll_norm <- sum(dnorm(x, mu, sd_mle, log = TRUE))

  nll_t <- function(theta) {
    -sum(dt((x - theta[1L]) / exp(theta[2L]),
            df = 2.05 + exp(theta[3L]), log = TRUE) - theta[2L])
  }
  opt_t <- optim(c(mu, log(sd_mle), log(6)), nll_t, method = "BFGS")

  nll_sn <- function(theta) {
    val <- -sum(dsn(x, theta[1L], exp(theta[2L]), theta[3L], log = TRUE))
    if (is.finite(val)) val else 1e10
  }
  # Start near normality with a small skewness tilt in the sample direction.
  skew_sign <- sign(mean((x - mu)^3))
  opt_sn <- optim(c(mu, log(sd_mle), skew_sign * 0.5), nll_sn,
                  method = "BFGS", control = list(maxit = 500L))

  fits <- list(
    normal = list(family = "normal", mu = mu, sd = sd_mle,
                  loglik = ll_norm, aic = -2 * ll_norm + 4),
    student_t = list(family = "student_t", mu = opt_t$par[1L],
                     scale = exp(opt_t$par[2L]),
                     nu = 2.05 + exp(opt_t$par[3L]),
                     loglik = -opt_t$value, aic = 2 * opt_t$value + 6),
    skew_normal = list(family = "skew_normal", xi = opt_sn$par[1L],
                       omega = exp(opt_sn$par[2L]), alpha = opt_sn$par[3L],
                       loglik = -opt_sn$value, aic = 2 * opt_sn$value + 6)
  )
  fits$best <- fits[[which.min(vapply(fits, function(f) f$aic, numeric(1)))]]
  fits
}

#' PIT (CDF) and quantile under a fitted marginal
pit_marginal <- function(x, fit) {
  switch(fit$family,
    normal = pnorm(x, fit$mu, fit$sd),
    student_t = pt((x - fit$mu) / fit$scale, df = fit$nu),
    skew_normal = psn(x, fit$xi, fit$omega, fit$alpha)
  )
}

quantile_marginal <- function(p, fit) {
  switch(fit$family,
    normal = qnorm(p, fit$mu, fit$sd),
    student_t = fit$mu + fit$scale * qt(p, df = fit$nu),
    skew_normal = qsn(p, fit$xi, fit$omega, fit$alpha)
  )
}

#' Human-readable parameter string for tables
marginal_params <- function(fit) {
  switch(fit$family,
    normal = sprintf("mu=%.3f, sd=%.3f", fit$mu, fit$sd),
    student_t = sprintf("mu=%.3f, scale=%.3f, df=%.2f",
                        fit$mu, fit$scale, fit$nu),
    skew_normal = sprintf("xi=%.3f, omega=%.3f, alpha=%.3f",
                          fit$xi, fit$omega, fit$alpha)
  )
}
