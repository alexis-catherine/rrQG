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
#' Only Gaussian traits with complete records can be compared this way.
#'
#' @param fit A random regression fit from [fit_rr_animal()] with `age`.
#' @param orders Genetic polynomial degrees to try (0 to 3).
#' @param permanent_orders Permanent-environment degrees to try, for fits
#'   with `repeated = TRUE`.
#' @param residual Also compare one residual variance against residual
#'   variances by age class (`age_breaks`). Not with `by`.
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
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 150, n_sires = 15)
#' dat <- simulate_rr(ped, n_records = 3, ages = 1:5, VPE = diag(0.1, 2))
#' fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
#'                      repeated = TRUE, nitt = 3000, burnin = 1000, thin = 2)
#' rr_age_models(fit, orders = 0:1, permanent_orders = 0:1)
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
  breaks <- if (is.null(age_breaks) || !is.null(fit$by)) list(NULL) else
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
