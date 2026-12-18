# Baseline model: age only in the fixed effects, with one genetic and one
# permanent-environment value per individual. A reference for the random
# regressions, and a fallback when they are not supported by the data.

#' Fit an animal model with age as a fixed effect only
#'
#' Fits the usual repeated-measures animal model: age enters the fixed
#' effects only, and each individual has one additive genetic value and one
#' permanent-environment value that apply at every age. Variances,
#' heritability and repeatability therefore do not change with age (unless
#' residual variances differ by age class through `age_breaks`).
#'
#' Use it as a baseline before a random regression: compare the two with
#' [rr_compare_models()], and keep the random regression only if it fits
#' clearly better. The fit is an ordinary `rr_animal` object, so [rrQG()],
#' [rr_diagnostics()], [rr_ppc()] and the other tools work on it.
#'
#' With `age_effect = "linear"`, `"quadratic"` or `"cubic"`, the fixed
#' effect of age is a polynomial (Legendre polynomials of age rescaled to
#' \[-1, 1\], which give the same fit as raw powers of age). With `"factor"`,
#' every age (after `age_bin`) gets its own mean, which makes no assumption
#' about the shape of the age curve but needs records at every age.
#'
#' @inheritParams fit_rr_animal
#' @param age Numeric column of `data` holding age.
#' @param age_effect How age enters the fixed effects: `"linear"`,
#'   `"quadratic"`, `"cubic"` or `"factor"`.
#' @param age_bin Bin width for `age`, such as 1, 5 or 10. Ages are rounded
#'   to the nearest multiple before fitting; with `age_effect = "factor"`,
#'   this sets the age classes.
#' @param age_breaks Break points splitting `age` into classes with their
#'   own residual variances. Not with `by` or `age_effect = "factor"`.
#' @param repeated If `TRUE` (default), add a permanent-environment effect.
#' @param ... Passed to [fit_rr_animal()], such as `nitt`, `burnin`,
#'   `thin`, `prior` or `relmat`.
#' @return An `rr_animal` fit (see [fit_rr_animal()]), with `baseline`
#'   describing the age effect.
#' @seealso [fit_rr_animal()] for the random regression, and
#'   [rr_compare_models()] to compare the two.
#' @export
#' @examples
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_rr(ped, n_records = 3, ages = 1:4, VPE = 0.2,
#'                    family = "poisson", exposure = c(1, 10))
#' base <- fit_age_baseline(dat, trait = "y", pedigree = ped, age = "age",
#'                          family = "poisson", offset = "exposure",
#'                          nitt = 1500, burnin = 500, thin = 5)
#' base
#' rrQG(base)
fit_age_baseline <- function(data, trait, pedigree = NULL, id = "animal",
                             family = "gaussian", offset = NULL, age,
                             age_effect = c("linear", "quadratic", "cubic",
                                            "factor"),
                             age_bin = NULL, age_breaks = NULL,
                             covariates = NULL, random = NULL, by = NULL,
                             repeated = TRUE, ...) {
  age_effect <- match.arg(age_effect)
  check_name(age, "age", null_ok = FALSE)
  if (!age %in% names(data)) {
    stop("Column `", age, "` not found in `data`.", call. = FALSE)
  }
  if (!is.numeric(data[[age]])) {
    stop("`", age, "` must be numeric.", call. = FALSE)
  }

  if (age_effect == "factor") {
    if (!is.null(age_breaks)) {
      stop("`age_breaks` cannot be used with `age_effect = \"factor\"`.",
           call. = FALSE)
    }
    # One mean per age class, as an ordinary factor covariate.
    class_column <- paste0(age, "_factor")
    if (class_column %in% names(data)) {
      stop("`data` already has a column `", class_column, "`; rename it.",
           call. = FALSE)
    }
    data[[class_column]] <- age_factor(data[[age]], age_bin)
    fit <- fit_rr_animal(data, trait = trait, pedigree = pedigree, id = id,
                         family = family, offset = offset,
                         covariates = c(covariates, class_column),
                         random = random, by = by, repeated = repeated, ...)
  } else {
    # A random regression of degree 0 is the baseline model: one genetic
    # and one permanent-environment value per individual, with a fixed
    # polynomial in age.
    degree <- match(age_effect, c("linear", "quadratic", "cubic"))
    fit <- fit_rr_animal(data, trait = trait, pedigree = pedigree, id = id,
                         family = family, offset = offset,
                         covariates = covariates, random = random, by = by,
                         repeated = repeated, age = age, age_order = 0,
                         age_mean_order = degree, age_bin = age_bin,
                         age_breaks = age_breaks, ...)
  }
  fit$baseline <- list(age = age, age_effect = age_effect, age_bin = age_bin,
                       n_age_classes = if (age_effect == "factor") {
                         nlevels(fit$model_data[[paste0(age, "_factor")]])
                       })
  fit$call <- match.call()
  fit
}

# Age classes for a factor age effect, in age order.
age_factor <- function(age_values, age_bin = NULL) {
  if (!is.null(age_bin)) {
    if (!is.numeric(age_bin) || length(age_bin) != 1 || !(age_bin > 0)) {
      stop("`age_bin` must be one positive number.", call. = FALSE)
    }
    age_values <- round(age_values / age_bin) * age_bin
  }
  classes <- factor(age_values, levels = sort(unique(age_values)))
  if (nlevels(classes) < 2) {
    stop("Every record has the same age, so there is no age effect to fit.",
         call. = FALSE)
  }
  sparse <- names(which(table(classes) < 5))
  if (length(sparse)) {
    warning("Fewer than 5 records at age ", paste(sparse, collapse = ", "),
            "; consider `age_bin` or `age_effect = \"quadratic\"`.",
            call. = FALSE)
  }
  classes
}
