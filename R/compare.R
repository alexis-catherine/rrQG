# Choosing the polynomial degrees: refit with each combination and rank the
# fits by a DIC that integrates out the random effects.

#' Compare random regression models of different degree
#'
#' Refits a random regression model for every combination of genetic and
#' permanent-environment polynomial degree, with and without residual
#' variances by age class, and ranks the fits by DIC. All fits share the
#' same fixed mean curve, of degree `max(orders, permanent_orders)` unless
#' the fit already has a higher one, so their DIC values are comparable.
#'
#' The DIC here integrates out the random effects (the marginal likelihood,
#' as in REML-based comparisons). The DIC that MCMCglmm reports conditions
#' on the random effects instead and picks overly rich random regressions.
#' Treat differences under about 5 as ties and prefer the simpler model.
#' For Gaussian traits the marginal likelihood is exact. For a single
#' Poisson or threshold trait it is a Laplace approximation over the random
#' effects, with the record-level residual integrated exactly (threshold)
#' or by quadrature (Poisson); this is slower, as each posterior draw needs
#' its own optimisation. Records must be complete, and joint models with a
#' non-Gaussian trait cannot be compared.
#'
#' @param fit A random regression fit from [fit_rr_animal()] with `age`.
#' @param orders Genetic polynomial degrees to try (0 to 3).
#' @param permanent_orders Permanent-environment degrees to try, for fits
#'   with `repeated = TRUE`.
#' @param residual Also compare one residual variance against residual
#'   variances by age class (`age_breaks`). Not with `by` or threshold
#'   traits.
#' @param age_breaks Break points for the residual age classes. Default:
#'   those of `fit`.
#' @param n_draws Number of posterior draws used for each DIC.
#' @param cores Number of models to fit at once (forked processes, so one
#'   at a time on Windows).
#' @param seed Random seed for the refits. With `NULL`, one is drawn and
#'   stored in the result.
#' @return An object of class `rr_age_models`: a list with `table` (one row
#'   per model, best first, with the degrees, residual structure, number of
#'   covariance parameters, marginal DIC, pD and the difference from the
#'   lowest DIC), `best` (the fit with the lowest DIC) and `fits`.
#' @export
#' @examples
#' \donttest{
#' # Tiny chains and few draws, so the example runs in seconds; use the
#' # defaults for real data.
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_rr(ped, n_records = 3, ages = 1:5, VPE = diag(0.1, 2))
#' fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
#'                      repeated = TRUE, nitt = 1500, burnin = 500, thin = 5)
#' rr_age_models(fit, orders = 0:1, permanent_orders = 0, n_draws = 20)
#' }
rr_age_models <- function(fit, orders = 0:2, permanent_orders = orders,
                          residual = TRUE, age_breaks = fit$age$breaks,
                          n_draws = 100, cores = 1, seed = NULL) {
  check_fit(fit)
  if (is.null(fit$age)) {
    stop("`fit` is not a random regression model; fit it with `age`.",
         call. = FALSE)
  }
  if (!all(c(orders, permanent_orders) %in% 0:3)) {
    stop("Degrees must be 0, 1, 2 or 3.", call. = FALSE)
  }
  marginal_parts(fit)  # stops early for models it cannot compare
  seed <- pick_seed(seed)
  if (!fit$repeated) permanent_orders <- NA
  # Threshold residuals are fixed at 1, so age classes would change nothing.
  no_classes <- is.null(age_breaks) || !is.null(fit$by) ||
    all(fit$family == "threshold")
  breaks <- if (no_classes) list(NULL) else
    if (residual) list(NULL, age_breaks) else list(age_breaks)
  grid <- expand.grid(genetic = sort(unique(orders)),
                      permanent = sort(unique(permanent_orders)),
                      classes = seq_along(breaks))
  mean_order <- max(c(orders, permanent_orders, fit$age$orders[["mean"]], 1),
                    na.rm = TRUE)

  results <- run_parallel(nrow(grid), function(i) {
    degrees <- if (fit$repeated) c(grid$genetic[i], grid$permanent[i]) else
      grid$genetic[i]
    refitted <- withr::with_seed(
      (seed + i) %% .Machine$integer.max,
      refit(fit, age_order = degrees, age_mean_order = mean_order,
            age_breaks = breaks[[grid$classes[i]]]))
    list(fit = refitted, dic = marginal_dic(refitted, n_draws))
  }, cores)
  fits <- lapply(results, `[[`, "fit")

  n_parameters <- vapply(fits, function(f) {
    sum(f$structures$dim * (f$structures$dim + 1) / 2)
  }, numeric(1))
  dic <- vapply(results, function(r) r$dic[["DIC"]], numeric(1))
  table <- data.frame(
    genetic = grid$genetic, permanent = grid$permanent,
    residual = vapply(grid$classes, function(k) {
      if (is.null(breaks[[k]])) "one" else "by age class"
    }, character(1)),
    n_par = n_parameters, DIC = dic,
    pD = vapply(results, function(r) r$dic[["pD"]], numeric(1)),
    dDIC = dic - min(dic), stringsAsFactors = FALSE)
  if (!fit$repeated) table$permanent <- NULL
  best_first <- order(table$DIC)
  table <- table[best_first, ]
  rownames(table) <- NULL
  out <- list(table = table, best = fits[[best_first[1]]],
              fits = fits[best_first], mean_order = mean_order, seed = seed)
  class(out) <- "rr_age_models"
  out
}

#' @export
print.rr_age_models <- function(x, digits = 1, ...) {
  cat("Random regression models ranked by marginal DIC (mean curve of ",
      "degree ", x$mean_order, ")\n\n", sep = "")
  table <- x$table
  table[c("DIC", "pD", "dDIC")] <- round(table[c("DIC", "pD", "dDIC")],
                                         digits)
  print.data.frame(table, row.names = FALSE)
  cat("\nSeed: ", x$seed, "\n", sep = "")
  invisible(x)
}

#' Compare fitted models by marginal DIC
#'
#' Ranks models already fitted to the same records, such as a baseline from
#' [fit_age_baseline()] and random regressions from [fit_rr_animal()], by a
#' DIC that integrates out the random effects (see [rr_age_models()] for
#' why MCMCglmm's own DIC is not used). The models may differ in their
#' fixed effects as well as their random effects.
#'
#' Treat differences under about 5 as ties and prefer the simpler model,
#' the one with fewer covariance parameters (`n_par`). A random regression
#' that does not beat the baseline by more than that is not supported by
#' the data.
#'
#' @param ... Fits to compare, named (`baseline = base, rr = fit`) or not.
#' @param n_draws Number of posterior draws used for each DIC.
#' @return An object of class `rr_model_comparison`: a data frame with one
#'   row per model, best first, giving its description, number of
#'   covariance parameters, marginal DIC, pD and the difference from the
#'   lowest DIC.
#' @export
#' @examples
#' \donttest{
#' # Tiny chains and few draws, so the example runs in seconds.
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_rr(ped, n_records = 3, ages = 1:5, VPE = 0.2)
#' base <- fit_age_baseline(dat, trait = "y", pedigree = ped, age = "age",
#'                          nitt = 1500, burnin = 500, thin = 5)
#' rr <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
#'                     repeated = TRUE, nitt = 1500, burnin = 500, thin = 5)
#' rr_compare_models(baseline = base, random_regression = rr, n_draws = 20)
#' }
rr_compare_models <- function(..., n_draws = 100) {
  fits <- list(...)
  if (length(fits) < 2) stop("Give at least two fits.", call. = FALSE)
  for (fit in fits) check_fit(fit)
  labels <- names(fits)
  if (is.null(labels)) labels <- rep("", length(fits))
  labels[labels == ""] <- paste0("model ", which(labels == ""))
  check_same_records(fits, labels)

  dic <- lapply(fits, marginal_dic, n_draws = n_draws)
  table <- data.frame(
    model = labels,
    description = vapply(fits, describe_model, character(1)),
    n_par = vapply(fits, function(f) {
      sum(f$structures$dim * (f$structures$dim + 1) / 2)
    }, numeric(1)),
    DIC = vapply(dic, function(d) d[["DIC"]], numeric(1)),
    pD = vapply(dic, function(d) d[["pD"]], numeric(1)),
    stringsAsFactors = FALSE)
  table$dDIC <- table$DIC - min(table$DIC)
  table <- table[order(table$DIC), ]
  rownames(table) <- NULL
  class(table) <- c("rr_model_comparison", "data.frame")
  table
}

#' @export
print.rr_model_comparison <- function(x, digits = 1, ...) {
  cat("Models ranked by marginal DIC (random effects integrated out)\n\n")
  table <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  table[c("DIC", "pD", "dDIC")] <- round(table[c("DIC", "pD", "dDIC")],
                                         digits)
  print.data.frame(table, row.names = FALSE, right = FALSE)
  cat("\nDifferences under about 5 are ties: prefer the model with fewer",
      "parameters.\n")
  invisible(x)
}

# Marginal DICs are only comparable when every model saw the same records
# of the same traits. Records are matched by individual and trait values,
# in any order.
check_same_records <- function(fits, labels) {
  record_keys <- function(fit) {
    values <- fit$model_data[sort(fit$traits)]
    sort(do.call(paste, c(list(fit$model_data$animal), values, sep = "|")))
  }
  first <- record_keys(fits[[1]])
  for (i in seq_along(fits)[-1]) {
    same <- identical(sort(fits[[i]]$traits), sort(fits[[1]]$traits)) &&
      identical(record_keys(fits[[i]]), first)
    if (!same) {
      stop("`", labels[i], "` was not fitted to the same records as `",
           labels[1], "`; DICs are only comparable on the same data.",
           call. = FALSE)
    }
  }
  invisible(TRUE)
}

# A one-line description of a fit's age model, such as "random regression,
# genetic degree 1, PE degree 0, mean degree 2".
describe_model <- function(fit) {
  b <- fit$baseline
  if (!is.null(b)) {
    return(if (b$age_effect == "factor") "age as factor (fixed)" else
      paste0("age ", b$age_effect, " (fixed)"))
  }
  if (is.null(fit$age)) return("no age")
  orders <- fit$age$orders
  paste0("random regression, genetic degree ", orders[["genetic"]],
         if (fit$repeated) paste0(", PE degree ", orders[["permanent"]]),
         ", mean degree ", orders[["mean"]])
}

# Refit a model with changed settings, from the inputs stored in the fit.
# Progress bars are off, since refits often run in parallel.
refit <- function(fit, ...) {
  check_fit(fit)
  args <- utils::modifyList(fit$inputs, list(..., progress = FALSE),
                            keep.null = TRUE)
  suppressMessages(do.call(fit_rr_animal, args))
}

# A seed to use: `seed` itself, or one drawn at random without changing the
# session's random number stream.
pick_seed <- function(seed = NULL) {
  if (is.null(seed)) {
    seed <- withr::with_preserve_seed(sample.int(.Machine$integer.max, 1))
  }
  seed
}
