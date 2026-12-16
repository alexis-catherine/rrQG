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

  counts <- small_records(ped, family = "poisson")
  poisson_fit <- quick_fit(counts, "y", pedigree = ped, family = "poisson",
                           repeated = TRUE, age = "age")
  expect_error(rr_age_models(poisson_fit), "Gaussian")
})
