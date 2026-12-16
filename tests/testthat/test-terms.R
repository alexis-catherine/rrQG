test_that("with_trait drops the trait factor for one trait", {
  expect_equal(with_trait("trait", FALSE), "1")
  expect_equal(with_trait("trait:sex", FALSE), "sex")
  expect_equal(with_trait('at.level(sex, "F"):trait', FALSE),
               'at.level(sex, "F")')
  expect_equal(with_trait("trait:sex", TRUE), "trait:sex")
})

test_that("regression terms are written as MCMCglmm expects", {
  expect_equal(regression_term("animal", 0, "trait", FALSE), "animal")
  expect_equal(regression_term("animal", 2, "trait", FALSE),
               "us(1 + L1 + L2):animal")
  expect_equal(regression_term("animal", 1, "trait:sex", FALSE),
               "us(sex + sex:L1):animal")
  expect_equal(regression_term("animal", 1, "trait:sex", TRUE),
               "us(trait:sex + trait:sex:L1):animal")
  expect_equal(regression_term("units", 0, "trait", TRUE), "us(trait):units")
})

test_that("formulas cover one trait, groups and several traits", {
  layout <- list(traits = "y", by = NULL, levels = NULL,
                 orders = c(mean = 1, genetic = 1, permanent = 0),
                 residual_factor = NULL, residual_levels = NULL)
  s <- variance_structures(layout, repeated = TRUE, random = "plate")
  f <- model_formulas(layout, "cov", has_offset = TRUE, s)
  expect_equal(deparse(f$fixed), "y ~ 1 + cov + L1 + log_exposure")
  expect_equal(s$term, c("us(1 + L1):animal", "permanent", "plate", "units"))

  layout$traits <- c("y", "z")
  layout$by <- "sex"
  layout$levels <- c("F", "M")
  layout$residual_factor <- "sex"
  layout$residual_levels <- c("F", "M")
  s <- variance_structures(layout, repeated = TRUE, random = NULL)
  f <- model_formulas(layout, NULL, has_offset = FALSE, s)
  expect_equal(deparse(f$fixed), "cbind(y, z) ~ trait:sex - 1 + trait:sex:L1")
  expect_equal(s$dim, c(8, 2, 2, 2, 2))
  expect_equal(s$name, c("animal", "permanent:F", "permanent:M", "units:F",
                         "units:M"))
})

test_that("Legendre columns are orthonormal on [-1, 1]", {
  info <- list(range = c(-1, 1), order = 3)
  x <- seq(-1, 1, length.out = 20001)
  P <- legendre_basis(x, info)
  inner <- crossprod(P[, -1]) * diff(x[1:2])
  expect_equal(unname(inner), diag(3), tolerance = 1e-3)
  expect_equal(P[, 1], rep(1, length(x)))
})

test_that("age classes and genetic labels follow MCMCglmm's order", {
  expect_equal(as.character(age_class(c(0, 2, 5), c(1, 3))),
               c("<1", "1-3", ">=3"))
  layout <- list(traits = c("y", "z"), by = "sex", levels = c("F", "M"),
                 orders = c(mean = 1, genetic = 1, permanent = 0))
  expect_equal(genetic_labels(layout)[c(1, 2, 3, 5)],
               c("traity:sexF", "traitz:sexF", "traity:sexM",
                 "traity:sexF:L1"))
})

test_that("the offset prior fixes Poisson coefficients at 1, others at 0", {
  traits <- data.frame(name = c("z", "y"), family = c("gaussian", "poisson"))
  layout <- list(by = NULL)
  columns <- c("traitz", "traity", "traitz:log_exposure",
               "traity:log_exposure")
  B <- fixed_effect_prior(columns, traits, layout, n_variance_terms = 2)
  expect_equal(B$mu, c(0, 0, 0, 1))
  expect_equal(diag(B$V), c(1e8, 1e8, 1e-6, 1e-6))
  expect_gt(min(eigen(B$V)$values), 0)
})
