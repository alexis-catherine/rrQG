ped <- small_pedigree()

test_that("the marginal deviance matches a dense multivariate normal", {
  dat <- small_records(ped, groups = c("F", "M"),
                       VA = diag(c(0.3, 0.3, 0.1, 0.1)), VPE = diag(0.1, 2),
                       random = c(plate = 0.1))
  fit <- quick_fit(dat, "y", pedigree = ped, repeated = TRUE, age = "age",
                   by = "group", random = "plate")
  parts <- marginal_parts(fit)
  s <- 3
  V <- draw_covariances(fit$model, s, fit$structures)
  b <- fit$model$Sol[s, seq_along(fit$fixed_columns)]

  n_terms <- length(parts$levels_per_term)
  G <- Matrix::bdiag(lapply(seq_len(n_terms), function(j) {
    kronecker(V[[j]], as.matrix(solve(parts$Ainv[[j]])))
  }))
  residual <- V[n_terms + seq_along(parts$residual_levels)]
  S <- Matrix::bdiag(lapply(seq_along(residual), function(j) {
    kronecker(residual[[j]], diag(parts$residual_levels[j]))
  }))
  covariance <- as.matrix(parts$Z %*% G %*% Matrix::t(parts$Z) +
                            parts$ZR %*% S %*% Matrix::t(parts$ZR))
  r <- parts$y - as.numeric(parts$X %*% b)
  dense <- -2 * mvtnorm_density(r, covariance)
  expect_equal(marginal_deviance(parts, b, V), dense, tolerance = 1e-8)
})

test_that("rr_age_models ranks Gaussian fits and refuses others", {
  dat <- small_records(ped, VPE = diag(0.1, 2))
  fit <- quick_fit(dat, "y", pedigree = ped, repeated = TRUE, age = "age")
  comparison <- rr_age_models(fit, orders = 0:1, permanent_orders = 0,
                              n_draws = 5, seed = 1)
  expect_equal(nrow(comparison$table), 2)
  expect_equal(comparison$table$dDIC[1], 0)
  expect_output(print(comparison), "marginal DIC")

  # Joint models with a non-Gaussian trait cannot be compared.
  two <- small_records(ped, family = "poisson")
  two$z <- stats::rnorm(nrow(two))
  joint_fit <- quick_fit(two, c("y", "z"), pedigree = ped,
                         family = c("poisson", "gaussian"), age = "age",
                         repeated = TRUE)
  expect_error(rr_age_models(joint_fit), "single Poisson")
})

test_that("record likelihoods for Poisson and threshold traits are right", {
  y <- c(0, 2, 7)
  m <- c(-0.5, 0.3, 1.8)
  sigma <- c(0.4, 0.7, 0.2)
  # Poisson-lognormal against numerical integration.
  direct <- vapply(seq_along(y), function(i) {
    log(stats::integrate(function(e) stats::dpois(y[i], exp(e)) *
                           stats::dnorm(e, m[i], sigma[i]), -Inf, Inf)$value)
  }, numeric(1))
  p <- poisson_lognormal(y, m, sigma)
  expect_equal(p$value, direct, tolerance = 1e-6)
  h <- 1e-4
  for (f in list(poisson_lognormal, threshold_probit)) {
    yy <- if (identical(f, threshold_probit)) c(0, 1, 1) else y
    l <- f(yy, m, sigma)
    up <- f(yy, m + h, sigma)$value
    down <- f(yy, m - h, sigma)$value
    expect_equal(l$first, (up - down) / (2 * h), tolerance = 1e-5)
    expect_equal(l$second, (up - 2 * l$value + down) / h^2, tolerance = 1e-3)
  }
  expect_equal(threshold_probit(1, 0.5, 1)$value, stats::pnorm(0.5, log.p = TRUE))
})

test_that("the Laplace marginal DIC runs for a Poisson fit", {
  ped <- small_pedigree()
  dat <- small_records(ped, family = "poisson", exposure = c(1, 5),
                       VPE = 0.1)
  fit <- quick_fit(dat, "y", pedigree = ped, family = "poisson",
                   offset = "exposure", age = "age", repeated = TRUE)
  dic <- marginal_dic(fit, n_draws = 5)
  expect_true(all(is.finite(dic)))
})
