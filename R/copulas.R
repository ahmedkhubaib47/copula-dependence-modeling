# Bivariate copula families implemented in base R: Gaussian, Student-t,
# Clayton, Gumbel and Frank. Each family provides a log-density, an MLE
# fit, a simulator, and lower/upper tail-dependence coefficients.
# Densities were verified against numerical mixed partial derivatives of
# the corresponding CDFs, and estimators are tested by parameter recovery
# on simulated data (tests/test_copulas.R).

clip_u <- function(u, eps = 1e-10) pmin(pmax(u, eps), 1 - eps)

# ---- Log-densities ---------------------------------------------------------

dgaussian_copula <- function(u, v, rho) {
  z1 <- qnorm(clip_u(u)); z2 <- qnorm(clip_u(v))
  -0.5 * log(1 - rho^2) -
    (rho^2 * (z1^2 + z2^2) - 2 * rho * z1 * z2) / (2 * (1 - rho^2))
}

dt_copula <- function(u, v, rho, nu) {
  x1 <- qt(clip_u(u), df = nu); x2 <- qt(clip_u(v), df = nu)
  lgamma((nu + 2) / 2) + lgamma(nu / 2) - 2 * lgamma((nu + 1) / 2) -
    0.5 * log(1 - rho^2) -
    ((nu + 2) / 2) * log1p((x1^2 + x2^2 - 2 * rho * x1 * x2) /
                             (nu * (1 - rho^2))) +
    ((nu + 1) / 2) * (log1p(x1^2 / nu) + log1p(x2^2 / nu))
}

dclayton_copula <- function(u, v, theta) {
  u <- clip_u(u); v <- clip_u(v)
  # log(u^-theta + v^-theta - 1) written with expm1/log1p so it stays
  # accurate for small theta, where the naive form cancels catastrophically.
  log_sum <- log1p(expm1(-theta * log(u)) + expm1(-theta * log(v)))
  log1p(theta) - (1 + theta) * (log(u) + log(v)) +
    (-2 - 1 / theta) * log_sum
}

dgumbel_copula <- function(u, v, theta) {
  u <- clip_u(u); v <- clip_u(v)
  x <- -log(u); y <- -log(v)
  s <- (x^theta + y^theta)^(1 / theta)
  # log c = -s - log(u) - log(v) + (theta-1)(log x + log y)
  #         + (1 - 2 theta) log s + log(s + theta - 1)
  -s - log(u) - log(v) + (theta - 1) * (log(x) + log(y)) +
    (1 - 2 * theta) * log(s) + log(s + theta - 1)
}

dfrank_copula <- function(u, v, theta) {
  u <- clip_u(u); v <- clip_u(v)
  log(theta) + log1p(-exp(-theta)) - theta * (u + v) -
    2 * log((1 - exp(-theta)) -
              (1 - exp(-theta * u)) * (1 - exp(-theta * v)))
}

# ---- Fitting ----------------------------------------------------------------
# One-parameter Archimedean families are fitted on a log scale (Clayton,
# Frank: theta > 0; Gumbel: theta = 1 + exp(.)). Positive dependence is
# assumed for the Archimedean families, which matches equity return pairs;
# the Gaussian/t rho parameters are unrestricted in (-1, 1).

fit_copula <- function(u, v, family = c("gaussian", "student_t", "clayton",
                                        "gumbel", "frank")) {
  family <- match.arg(family)
  rho_start <- max(min(cor(qnorm(clip_u(u)), qnorm(clip_u(v))), 0.95), -0.95)
  tau <- cor(u, v, method = "kendall")
  spec <- switch(family,
    gaussian = list(
      start = atanh(rho_start),
      nll = function(th) -sum(dgaussian_copula(u, v, tanh(th))),
      unpack = function(th) list(rho = tanh(th), theta = NA_real_, nu = Inf),
      k = 1L),
    student_t = list(
      start = c(atanh(rho_start), log(6)),
      nll = function(th) {
        val <- -sum(dt_copula(u, v, tanh(th[1L]), 2.05 + exp(th[2L])))
        if (is.finite(val)) val else 1e10
      },
      unpack = function(th) list(rho = tanh(th[1L]), theta = NA_real_,
                                 nu = 2.05 + exp(th[2L])),
      k = 2L),
    clayton = list(
      # theta bounded below by 0.02 (independence limit) for stability.
      start = log(max(2 * tau / max(1 - tau, 0.05) - 0.02, 0.03)),
      nll = function(th) -sum(dclayton_copula(u, v, 0.02 + exp(th))),
      unpack = function(th) list(rho = NA_real_, theta = 0.02 + exp(th),
                                 nu = Inf),
      k = 1L),
    gumbel = list(
      start = log(max(1 / max(1 - tau, 0.05) - 1, 0.02)),
      nll = function(th) -sum(dgumbel_copula(u, v, 1 + exp(th))),
      unpack = function(th) list(rho = NA_real_, theta = 1 + exp(th),
                                 nu = Inf),
      k = 1L),
    frank = list(
      start = log(4),
      nll = function(th) -sum(dfrank_copula(u, v, 0.02 + exp(th))),
      unpack = function(th) list(rho = NA_real_, theta = 0.02 + exp(th),
                                 nu = Inf),
      k = 1L)
  )
  opt <- optim(spec$start, spec$nll, method = "BFGS",
               control = list(maxit = 500L, reltol = 1e-10))
  pars <- spec$unpack(opt$par)
  td <- tail_dependence(family, pars)
  list(family = family, rho = pars$rho, theta = pars$theta, nu = pars$nu,
       loglik = -opt$value, aic = 2 * opt$value + 2 * spec$k,
       kendall_tau_implied = implied_tau(family, pars),
       tail_dep_lower = td[["lower"]], tail_dep_upper = td[["upper"]],
       convergence = opt$convergence)
}

#' Fit all five families and return them sorted by AIC
fit_all_copulas <- function(u, v) {
  families <- c("gaussian", "student_t", "clayton", "gumbel", "frank")
  fits <- lapply(families, function(f) fit_copula(u, v, f))
  names(fits) <- families
  fits[order(vapply(fits, function(f) f$aic, numeric(1)))]
}

#' Lower/upper tail-dependence coefficients by family
tail_dependence <- function(family, pars) {
  switch(family,
    gaussian = c(lower = 0, upper = 0),
    student_t = {
      lambda <- 2 * pt(-sqrt((pars$nu + 1) * (1 - pars$rho) /
                               (1 + pars$rho)), df = pars$nu + 1)
      c(lower = lambda, upper = lambda)
    },
    clayton = c(lower = 2^(-1 / pars$theta), upper = 0),
    gumbel = c(lower = 0, upper = 2 - 2^(1 / pars$theta)),
    frank = c(lower = 0, upper = 0)
  )
}

#' Kendall's tau implied by fitted parameters (Frank via Debye function
#' approximated by numerical integration)
implied_tau <- function(family, pars) {
  switch(family,
    gaussian = 2 / pi * asin(pars$rho),
    student_t = 2 / pi * asin(pars$rho),
    clayton = pars$theta / (pars$theta + 2),
    gumbel = 1 - 1 / pars$theta,
    frank = {
      theta <- pars$theta
      debye <- integrate(function(t) t / (exp(t) - 1), 0, theta)$value / theta
      1 - 4 / theta * (1 - debye)
    }
  )
}

# ---- Simulation --------------------------------------------------------------

#' Simulate from a copula family with given parameters
simulate_copula <- function(n, family, rho = NULL, theta = NULL, nu = 8) {
  switch(family,
    gaussian = , student_t = {
      z1 <- rnorm(n)
      z2 <- rho * z1 + sqrt(1 - rho^2) * rnorm(n)
      if (family == "gaussian") {
        cbind(u = pnorm(z1), v = pnorm(z2))
      } else {
        w <- sqrt(rchisq(n, df = nu) / nu)
        cbind(u = pt(z1 / w, df = nu), v = pt(z2 / w, df = nu))
      }
    },
    clayton = {
      # Gamma frailty representation.
      g <- rgamma(n, shape = 1 / theta, scale = 1)
      e1 <- rexp(n); e2 <- rexp(n)
      cbind(u = (1 + e1 / g)^(-1 / theta),
            v = (1 + e2 / g)^(-1 / theta))
    },
    gumbel = , frank = {
      # Conditional inversion: draw u, then solve C(v | u) = w for v by
      # bisection on the conditional CDF (vectorized over draws).
      u <- runif(n); w <- runif(n)
      cond_cdf <- if (family == "gumbel") {
        function(u, v) {
          x <- -log(u); y <- -log(v)
          s <- (x^theta + y^theta)^(1 / theta)
          exp(-s) / u * s^(1 - theta) * x^(theta - 1)
        }
      } else {
        function(u, v) {
          exp(-theta * u) * (1 - exp(-theta * v)) /
            ((1 - exp(-theta)) -
               (1 - exp(-theta * u)) * (1 - exp(-theta * v)))
        }
      }
      lo <- rep(1e-10, n); hi <- rep(1 - 1e-10, n)
      for (iter in seq_len(60L)) {
        mid <- (lo + hi) / 2
        below <- cond_cdf(u, mid) < w
        lo[below] <- mid[below]
        hi[!below] <- mid[!below]
      }
      cbind(u = u, v = (lo + hi) / 2)
    }
  )
}

#' Simulate from a fit object returned by fit_copula()
simulate_fit <- function(n, fit) {
  simulate_copula(n, fit$family, rho = fit$rho, theta = fit$theta,
                  nu = if (is.finite(fit$nu)) fit$nu else 8)
}

# ---- CDFs and conditional exceedance ---------------------------------------
# Scalar CDF C(u, v) per family, plus the independence and comonotonicity
# bounds. Gaussian/Student-t CDFs are one-dimensional integrals of the
# conditional CDF against the first margin; Archimedean CDFs are closed
# form. Conditional exceedance P(V <= q | U <= q) = C(q, q) / q is the
# joint lower-tail quantity reported in the case studies: under independence
# it equals q, under comonotonicity it equals 1.

copula_cdf <- function(u, v, family, rho = NULL, theta = NULL, nu = 8) {
  stopifnot(length(u) == 1L, length(v) == 1L, u > 0, u < 1, v > 0, v < 1)
  switch(family,
    independence = u * v,
    comonotonic = min(u, v),
    gaussian = {
      z1 <- qnorm(u); z2 <- qnorm(v)
      integrate(function(t) dnorm(t) *
                  pnorm((z2 - rho * t) / sqrt(1 - rho^2)),
                lower = -Inf, upper = z1, rel.tol = 1e-10)$value
    },
    student_t = {
      x1 <- qt(u, df = nu); x2 <- qt(v, df = nu)
      # X2 | X1 = t is Student-t(nu + 1), location rho * t, scale
      # sqrt((1 - rho^2) (nu + t^2) / (nu + 1)).
      integrate(function(t) dt(t, df = nu) *
                  pt((x2 - rho * t) /
                       sqrt((1 - rho^2) * (nu + t^2) / (nu + 1)),
                     df = nu + 1),
                lower = -Inf, upper = x1, rel.tol = 1e-10)$value
    },
    clayton = (u^(-theta) + v^(-theta) - 1)^(-1 / theta),
    gumbel = exp(-((-log(u))^theta + (-log(v))^theta)^(1 / theta)),
    frank = -log1p((exp(-theta * u) - 1) * (exp(-theta * v) - 1) /
                     (exp(-theta) - 1)) / theta,
    stop("unknown copula family: ", family)
  )
}

#' P(V <= q | U <= q) under a copula family
conditional_exceedance <- function(q, family, rho = NULL, theta = NULL,
                                   nu = 8) {
  copula_cdf(q, q, family, rho = rho, theta = theta, nu = nu) / q
}

#' P(V > q | U > q) under a copula family
conditional_exceedance_upper <- function(q, family, rho = NULL,
                                         theta = NULL, nu = 8) {
  (1 - 2 * q + copula_cdf(q, q, family, rho = rho, theta = theta,
                          nu = nu)) / (1 - q)
}

#' Conditional exceedance under a fit object from fit_copula()
conditional_exceedance_fit <- function(q, fit) {
  conditional_exceedance(q, fit$family, rho = fit$rho, theta = fit$theta,
                         nu = if (is.finite(fit$nu)) fit$nu else 8)
}
