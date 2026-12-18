# Inputs at the edges: each should give a clear error, a warning, or a
# sensible fit.

test_that("trait values with too little variation give clear errors", {
  expect_error(check_trait_values(c(NA, NA), "z", "gaussian"), "has no values")
  expect_error(check_trait_values(rep(2, 5), "y", "gaussian"),
               "same value \\(2\\) in every record")
  expect_error(check_trait_values(c(0, 1, 0), "y", "gaussian"),
               "family = \"threshold\"")
  expect_error(check_trait_values(c(0L, 0L), "y", "threshold"),
               "only one category \\(all 0\\)")
  one_level <- factor(c("no", "no"), levels = c("no", "yes"))
  expect_error(check_trait_values(one_level, "y", "threshold"),
               "only one category")
  expect_error(check_trait_values(c(0, 1, 2), "y", "threshold"), "binary")
  # Rare events: counts of 0 and 1 only are fine.
  expect_equal(check_trait_values(c(0, 1, 0, 0), "y", "poisson"),
               c(0, 1, 0, 0))
  expect_error(check_trait_values(c(0, 0), "y", "poisson"), "same value")
})

test_that("Poisson counts of 0 and 1 can be fitted", {
  ped <- small_pedigree()
  dat <- small_records(ped, family = "poisson", VPE = 0.1)
  dat$y <- as.integer(dat$y > 0)
  fit <- quick_fit(dat, "y", pedigree = ped, family = "poisson",
                   repeated = TRUE)
  expect_s3_class(fit, "rr_animal")
})

test_that("odd exposures are refused or flagged", {
  expect_error(check_exposure(rep(2, 4), "exposure"), "same for every record")
  expect_warning(check_exposure(log(c(1.5, 2, 3.5)), "exposure"),
                 "already logs")
  expect_silent(check_exposure(c(1.5, 2, 3.5), "exposure"))
  expect_silent(check_exposure(c(0.5, 10, 30), "exposure"))
})

test_that("a pedigree without parents is refused", {
  ped <- small_pedigree()
  ped$dam <- NA
  ped$sire <- NA
  expect_error(read_relationships(ped, NULL, FALSE), "no known parents")
})

test_that("chains that keep fewer than two draws are refused", {
  expect_error(check_chain_length(200, 100, 100), "keeps 1 draws")
  expect_error(check_chain_length(100, 100, 1), "keeps 0 draws")
  expect_silent(check_chain_length(600, 100, 10))
})

test_that("extra random effects need several levels and some repeats", {
  records <- data.frame(plate = rep("p1", 4))
  expect_error(check_random_levels(records, "plate"), "only one level")
  records <- data.frame(plate = paste0("p", 1:4))
  expect_warning(check_random_levels(records, "plate"),
                 "one record per level")
  records <- data.frame(plate = rep(c("p1", "p2"), 2))
  expect_silent(check_random_levels(records, "plate"))
})

test_that("small or invariant groups are flagged", {
  traits <- data.frame(name = "y", family = "poisson")
  records <- data.frame(y = c(rpois(30, 2), rep(0L, 25)))
  groups <- factor(rep(c("F", "M"), c(30, 25)))
  expect_warning(check_groups(records, traits, groups, "sex"),
                 "`y` is 0 in every record with `sex` = M")
  small <- factor(rep(c("F", "M"), c(52, 3)))
  records$y <- rpois(55, 2)
  expect_warning(check_groups(records, traits, small, "sex"),
                 "`sex` = M has 3 records")
})

test_that("summaries of a tiny group run, with NA where draws fail", {
  ped <- small_pedigree()
  dat <- small_records(ped, family = "poisson", exposure = c(1, 5),
                       VPE = diag(0.1, 2), groups = c("F", "M"),
                       VA = diag(c(0.3, 0.3, 0.1, 0.1)))
  males <- which(dat$group == "M")
  dat <- dat[-males[-(1:3)], ]
  expect_warning(fit <- quick_fit(dat, "y", pedigree = ped,
                                  family = "poisson", by = "group",
                                  age = "age", repeated = TRUE),
                 "3 records")
  summary <- suppressWarnings(rrQG(fit))
  expect_s3_class(summary, "rrQG_summary")
})

test_that("summaries skip non-finite draws instead of failing", {
  draws <- cbind(a = c(1, 2, 3, NaN, 5), b = c(Inf, 1, 2, 3, 4),
                 c = c(NA, NA, NA, NA, 1))
  expect_warning(table <- interval_table(draws, 0.95), "non-finite draws")
  expect_equal(table$estimate[1:2], c(2.5, 2.5))
  expect_true(is.na(table$estimate[3]))
})

test_that("the factor baseline refuses a clashing column and a single age", {
  ped <- small_pedigree()
  dat <- small_records(ped, VPE = 0.1)
  dat$age_factor <- 1
  expect_error(fit_age_baseline(dat, "y", pedigree = ped, age = "age",
                                age_effect = "factor"),
               "already has a column `age_factor`")
  expect_error(age_factor(rep(3, 10)), "same age")
})

test_that("model comparison matches records by individual, in any order", {
  ped <- small_pedigree()
  dat <- small_records(ped, VPE = 0.1)
  a <- quick_fit(dat, "y", pedigree = ped, repeated = TRUE)
  b <- quick_fit(dat[nrow(dat):1, ], "y", pedigree = ped, repeated = TRUE)
  expect_silent(check_same_records(list(a, b), c("a", "b")))
  swapped <- dat
  swapped$y <- rev(swapped$y)
  c <- quick_fit(swapped, "y", pedigree = ped, repeated = TRUE)
  expect_error(check_same_records(list(a, c), c("a", "c")), "same records")
})
