ped <- small_pedigree()

test_that("summaries by age add up", {
  dat <- small_records(ped, VPE = diag(0.1, 2))
  fit <- quick_fit(dat, "y", pedigree = ped, repeated = TRUE, age = "age")
  post <- rr_posterior(fit, ages = c(1, 5))
  expect_s3_class(post, "mcmc")
  p <- attr(post, "parameters")
  expect_true(all(c("VA", "VPE", "VR", "VP", "h2", "rep", "rG_age") %in%
                    p$stat))
  expect_equal(unname(post[, "VP[age=1]"]),
               unname(post[, "VA[age=1]"] + post[, "VPE[age=1]"] +
                        post[, "VR[age=1]"]))
  expect_equal(unname(post[, "h2[age=5]"]),
               unname(post[, "VA[age=5]"] / post[, "VP[age=5]"]))
  expect_true(all(abs(post[, "rG_age[age=1~5]"]) <= 1 + 1e-12))
})

test_that("VA at an age is phi' K phi", {
  dat <- small_records(ped, VPE = diag(0.1, 2))
  fit <- quick_fit(dat, "y", pedigree = ped, repeated = TRUE, age = "age")
  K <- draw_covariances(fit$model, 1, fit$structures)$animal
  phi <- legendre_basis(4, fit$age)[1, ]
  post <- rr_posterior(fit, ages = 4)
  expect_equal(unname(post[1, "VA[age=4]"]),
               as.numeric(t(phi) %*% K %*% phi))
})

test_that("random_variance = 'exclude' leaves extra effects out of VP", {
  dat <- small_records(ped, VPE = diag(0.1, 2), random = c(plate = 0.2))
  fit <- quick_fit(dat, "y", pedigree = ped, repeated = TRUE, age = "age",
                   random = "plate")
  with_plate <- rr_posterior(fit, ages = 3)
  without <- rr_posterior(fit, ages = 3, random_variance = "exclude")
  expect_equal(unname(without[, "VP[age=3]"]),
               unname(with_plate[, "VP[age=3]"] -
                        with_plate[, "V_plate[age=3]"]))
})

test_that("fixed-effect variance is added only with 'include'", {
  dat <- small_records(ped, VPE = diag(0.1, 2))
  dat$weight <- withr::with_seed(4, stats::rnorm(nrow(dat)))
  dat$y <- dat$y + dat$weight
  fit <- quick_fit(dat, "y", pedigree = ped, repeated = TRUE, age = "age",
                   covariates = "weight")
  post <- rr_posterior(fit, ages = 3, fixed_variance = c("exclude", "include"))
  expect_true(all(post[, "VF[age=3, incl. fixed]"] > 0))
  expect_equal(unname(post[, "VP[age=3, incl. fixed]"]),
               unname(post[, "VP[age=3]"] + post[, "VF[age=3, incl. fixed]"]))
  at_zero <- rr_posterior(fit, ages = 3, at = list(weight = 0), n_draws = 5)
  expect_equal(ncol(at_zero), ncol(rr_posterior(fit, ages = 3, n_draws = 5)))
  expect_error(rr_posterior(fit, at = list(height = 1)), "named list")
})

test_that("observed-scale numbers match QGglmm at the stated exposure", {
  skip_if_not_installed("QGglmm")
  dat <- small_records(ped, family = "poisson", exposure = c(1, 10),
                       VPE = diag(0.1, 2))
  fit <- quick_fit(dat, "y", pedigree = ped, family = "poisson",
                   offset = "exposure", repeated = TRUE, age = "age")
  post <- rr_posterior(fit, ages = 2, exposure = 4, n_draws = 3)
  s <- 1
  V <- draw_covariances(fit$model, s, fit$structures)
  components <- components_at(fit, V, 1, NA, 2)
  X <- prediction_design(fit, 1, NA, 2, NULL, 4)
  mu <- mean(X %*% fit$model$Sol[s, seq_along(fit$fixed_columns)])
  direct <- QGglmm::QGparams(mu = mu, var.a = components[["VA"]],
                             var.p = sum(components), model = "Poisson.log",
                             verbose = FALSE)
  expect_equal(unname(post[1, "h2_obs[age=2]"]), direct$h2.obs)
  expect_equal(unname(post[1, "mean_obs[age=2]"]), direct$mean.obs)
  # Doubling the exposure doubles the expected count (up to the tiny
  # prior variance of the offset coefficient).
  doubled <- rr_posterior(fit, ages = 2, exposure = 8, n_draws = 3)
  expect_equal(unname(doubled[, "mean_obs[age=2]"]),
               2 * unname(post[, "mean_obs[age=2]"]), tolerance = 0.005)
})

test_that("rrQG() prints and tidies by group and trait", {
  dat <- small_records(ped, groups = c("F", "M"),
                       VA = diag(c(0.3, 0.3, 0.1, 0.1)), VPE = diag(0.1, 2))
  dat$z <- withr::with_seed(2, stats::rnorm(nrow(dat)))
  fit <- quick_fit(dat, c("y", "z"), pedigree = ped, repeated = TRUE,
                   age = "age", by = "group")
  s <- rrQG(fit, ages = c(1, 5), n_draws = 20)
  expect_s3_class(s, "rrQG_summary")
  expect_true(all(c("rG_groups", "rG_traits", "rG_age") %in% s$stat))
  expect_true(all(s$n[s$stat == "h2"] > 0))
  expect_output(print(s), "Genetic correlation between traits")
  modes <- rrQG(fit, ages = 1, estimate = "mode", n_draws = 20)
  expect_equal(attr(modes, "estimate"), "mode")
  coefficients <- rr_coefficients(fit, which = "animal")
  expect_true("r[y:F:intercept~y:M:intercept]" %in% coefficients$parameter)
  pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_silent(plot(s, stats = c("h2", "rG_groups")))
  expect_silent(plot(s, type = "partition", age = 5))
})

test_that("spread_predictions keeps the spread without random draws", {
  x <- 1:1000
  q <- spread_predictions(x, 10)
  expect_length(q, 10)
  expect_equal(mean(q), mean(x), tolerance = 0.01)
  expect_identical(spread_predictions(x), x)
})

test_that("observed repeatability of a threshold trait gives no QGglmm warnings", {
  skip_if_not_installed("QGglmm")
  ped <- small_pedigree()
  dat <- small_records(ped, family = "threshold", VR = 1, VPE = 0.2)
  fit <- quick_fit(dat, trait = "y", pedigree = ped, family = "threshold",
                   age = "age", repeated = TRUE)
  expect_no_warning(s <- rrQG(fit, ages = 3, n_draws = 5))
  expect_true("rep_obs" %in% s$stat)
})
