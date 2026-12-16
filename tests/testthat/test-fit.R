ped <- small_pedigree()

test_that("bad inputs give one clear error", {
  dat <- small_records(ped, family = "poisson", exposure = c(1, 5))
  expect_error(fit_rr_animal(dat, "y", pedigree = ped, repeated = TRUE,
                             covariates = "offset(log(exposure))"),
               "offset = ")
  expect_error(fit_rr_animal(dat, "y", pedigree = ped, repeated = TRUE,
                             offset = "exposure"),
               "Poisson traits")
  bad <- dat
  bad$exposure <- log(bad$exposure) - 2
  expect_error(fit_rr_animal(bad, "y", pedigree = ped, family = "poisson",
                             repeated = TRUE, offset = "exposure"),
               "not their logs")
  expect_error(fit_rr_animal(dat, "y", pedigree = ped), "repeated = TRUE")
  expect_error(fit_rr_animal(dat, "y", pedigree = ped, repeated = TRUE,
                             family = "threshold"), "binary")
  expect_error(fit_rr_animal(dat, "y", pedigree = ped, repeated = TRUE,
                             age_order = 2), "need `age`")
  expect_error(fit_rr_animal(dat, "y", pedigree = ped, repeated = TRUE,
                             age = "age", by = "animal"),
               "Columns not found|rename")
})

test_that("a Poisson fit with an offset holds its coefficient at 1", {
  dat <- small_records(ped, family = "poisson", exposure = c(1, 10),
                       VPE = diag(0.1, 2))
  fit <- quick_fit(dat, "y", pedigree = ped, family = "poisson",
                   offset = "exposure", repeated = TRUE, age = "age")
  expect_s3_class(fit, "rr_animal")
  coefficient <- fit$model$Sol[, "log_exposure"]
  expect_lt(max(abs(coefficient - 1)), 0.01)
  expect_equal(fit$structures$name, c("animal", "permanent", "units"))
  expect_output(print(fit), "Offset: log")
})

test_that("age_bin rounds ages before fitting", {
  dat <- small_records(ped, VPE = diag(0.1, 2))
  dat$age <- dat$age + 0.3
  fit <- quick_fit(dat, "y", pedigree = ped, repeated = TRUE, age = "age",
                   age_bin = 1)
  expect_setequal(unique(fit$age$values), 1:5)
})

test_that("by-group random regression has per-group PE and residuals", {
  dat <- small_records(ped, groups = c("F", "M"),
                       VA = diag(c(0.3, 0.3, 0.1, 0.1)), VPE = diag(0.1, 2))
  fit <- quick_fit(dat, "y", pedigree = ped, repeated = TRUE, age = "age",
                   by = "group", age_order = c(1, 1))
  expect_equal(fit$structures$name, c("animal", "permanent:F",
                                      "permanent:M", "units:F", "units:M"))
  expect_equal(fit$structures$dim, c(4, 2, 2, 1, 1))
  expect_equal(ncol(fit$model$VCV), 16 + 4 + 4 + 1 + 1)
})

test_that("several traits with mixed families fit jointly", {
  dat <- small_records(ped, family = "poisson", exposure = c(1, 5),
                       groups = c("F", "M"), VA = diag(c(0.2, 0.2, 0.05, 0.05)))
  dat$z <- withr::with_seed(2, stats::rnorm(nrow(dat)))
  dat$b <- withr::with_seed(3, stats::rbinom(nrow(dat), 1, 0.4))
  dat$z[1:5] <- NA
  fit <- quick_fit(dat, c("y", "b", "z"), pedigree = ped,
                   family = c("poisson", "threshold", "gaussian"),
                   offset = "exposure", repeated = TRUE, age = "age",
                   by = "group")
  # Gaussian first, threshold last.
  expect_equal(fit$traits, c("z", "y", "b"))
  sol <- fit$model$Sol
  expect_lt(max(abs(sol[, "traity:log_exposure"] - 1)), 0.01)
  expect_lt(max(abs(sol[, "traitz:log_exposure"])), 0.01)
  # Threshold residual variance stays at 1.
  vcv <- fit$model$VCV
  fixed <- grep("traitb:.*traitb.units", colnames(vcv), value = TRUE)
  expect_equal(unname(colMeans(vcv[, fixed, drop = FALSE])), c(1, 1))
})

test_that("a prior list written by hand must match the model's blocks", {
  built <- list(G = list(G1 = list(V = diag(2), nu = 2)),
                R = list(V = 1, nu = 1), B = list(mu = 0, V = 1))
  good <- list(G = list(G1 = list(V = diag(2), nu = 3)),
               R = list(V = 1, nu = 2))
  used <- use_user_prior(good, built)
  expect_equal(used$G$G1$nu, 3)
  expect_equal(used$B, built$B)
  bad <- list(G = list(G1 = list(V = 1, nu = 1)), R = list(V = 1, nu = 2))
  expect_error(use_user_prior(bad, built), "blocks of size 1")
})
