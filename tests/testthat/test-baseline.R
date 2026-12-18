test_that("the baseline puts age in the fixed effects only", {
  ped <- small_pedigree()
  dat <- small_records(ped, family = "poisson", exposure = c(1, 5),
                       VPE = 0.1)
  base <- withr::with_seed(1, fit_age_baseline(
    dat, "y", pedigree = ped, age = "age", family = "poisson",
    offset = "exposure", age_effect = "quadratic", nitt = 600,
    burnin = 100, thin = 10, progress = FALSE))
  expect_s3_class(base, "rr_animal")
  expect_equal(base$structures$dim, c(1, 1, 1))
  expect_equal(base$age$orders[["mean"]], 2)
  expect_true(all(c("L1", "L2") %in% base$fixed_columns))
  expect_output(print(base), "fixed effects only: quadratic curve")
  expect_s3_class(rrQG(base, ages = c(1, 5)), "rrQG_summary")

  by_age <- withr::with_seed(1, fit_age_baseline(
    dat, "y", pedigree = ped, age = "age", family = "poisson",
    offset = "exposure", age_effect = "factor", nitt = 600, burnin = 100,
    thin = 10, progress = FALSE))
  expect_null(by_age$age)
  expect_equal(nlevels(by_age$model_data$age_factor), 5)
  expect_output(print(by_age), "one mean per age \\(5 ages\\)")
})

test_that("age classes for a factor age effect are binned and checked", {
  classes <- age_factor(rep(c(1, 2, 6, 7), each = 5), age_bin = 5)
  expect_equal(levels(classes), c("0", "5"))
  expect_warning(age_factor(c(1, 1, 2)), "Fewer than 5 records")
  expect_error(age_factor(1:10, age_bin = -1), "positive")
})

test_that("models are compared on the same records only", {
  ped <- small_pedigree()
  dat <- small_records(ped, VPE = diag(0.1, 2))
  base <- withr::with_seed(1, fit_age_baseline(
    dat, "y", pedigree = ped, age = "age", nitt = 600, burnin = 100,
    thin = 10, progress = FALSE))
  rr <- quick_fit(dat, "y", pedigree = ped, age = "age", repeated = TRUE)
  comparison <- rr_compare_models(baseline = base, rr = rr, n_draws = 5)
  expect_s3_class(comparison, "rr_model_comparison")
  expect_setequal(comparison$model, c("baseline", "rr"))
  expect_equal(min(comparison$dDIC), 0)
  expect_output(print(comparison), "marginal DIC")

  fewer <- quick_fit(dat[-1, ], "y", pedigree = ped, age = "age",
                     repeated = TRUE)
  expect_error(rr_compare_models(base, fewer, n_draws = 5),
               "same records")
  expect_error(rr_compare_models(base), "at least two")
})
