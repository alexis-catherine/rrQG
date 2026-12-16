ped <- small_pedigree()

test_that("simulate_rr returns records and the truth", {
  dat <- small_records(ped, groups = c("F", "M"),
                       VA = diag(c(0.3, 0.3, 0.1, 0.1)),
                       family = "poisson", exposure = c(1, 3),
                       random = c(plate = 0.1))
  expect_equal(nrow(dat), 3 * nrow(ped))
  expect_true(all(c("animal", "group", "age", "exposure", "plate", "y") %in%
                    names(dat)))
  expect_equal(attr(dat, "truth")$groups, c("F", "M"))
  expect_true(all(dat$y >= 0 & dat$y == round(dat$y)))
  expect_error(simulate_rr(ped, VA = diag(3), groups = c("F", "M")),
               "rows per group")
})

test_that("diagnostics, posterior predictive checks and Gelman run", {
  dat <- small_records(ped, family = "poisson", exposure = c(1, 5),
                       VPE = diag(0.1, 2))
  fit <- quick_fit(dat, "y", pedigree = ped, family = "poisson",
                   offset = "exposure", repeated = TRUE, age = "age")
  d <- rr_diagnostics(fit)
  expect_s3_class(d, "rr_diagnostics")
  expect_true(any(grepl("Offset coefficient", d$verdict)))
  ppc <- rr_ppc(fit, n_sims = 5, seed = 1)
  expect_equal(nrow(ppc$replicates$y), 5)
  expect_true(all(c("mean", "var", "max", "q99") %in% ppc$table$statistic))
  expect_equal(rr_ppc(fit, n_sims = 5, seed = 1)$table, ppc$table)
  g <- rr_gelman(fit, chains = 2, cores = 1, seed = 1)
  expect_s3_class(g, "rr_gelman")
  expect_equal(nrow(g$pooled$model$VCV), 2 * nrow(fit$model$VCV))
})

test_that("a fixed residual block keeps its value when spread", {
  M <- matrix(c(2, 0.5, 0.5, 3), 2)
  out <- keep_fixed_block(M, diag(2), fix = 2)
  expect_equal(out[2, 2], 1)
  expect_gt(min(eigen(out)$values), 0)
})

test_that("the prior check compares prior and posterior", {
  dat <- small_records(ped, VPE = diag(0.1, 2))
  fit <- quick_fit(dat, "y", pedigree = ped, repeated = TRUE, age = "age")
  check <- rr_prior_check(fit, n_draws = 50, seed = 1, ages = c(1, 5))
  expect_s3_class(check, "rr_prior_check")
  expect_true(all(c("h2[age=1]", "rep[age=5]") %in% check$parameter))
  expect_true(all(check$prior_lower <= check$prior_upper))
  expect_output(print(check), "Prior")
})
