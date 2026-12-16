# Posterior predictive checks: simulate whole data sets from the fitted
# model and compare summary statistics with the data.

#' Posterior predictive checks
#'
#' Simulates `n_sims` replicate data sets, each from one posterior draw, and
#' compares the mean, variance, maximum and upper quantiles of each trait
#' with the observed ones. For Poisson traits, an observed maximum or upper
#' quantile far in the tail of the replicates points to overdispersion or
#' zero-inflation that the model does not capture.
#'
#' Each replicate keeps the design of the data (the same individuals,
#' pedigree, ages, groups, covariates and exposures) and draws new genetic
#' values (correlated through the pedigree or `relmat`), new
#' permanent-environment and extra random effects, and new residuals from
#' the variances of that posterior draw. The offset enters each record's
#' mean with each record's own exposure. Replicates are therefore new
#' realisations of the population, not of the same individuals.
#'
#' @param fit An `rr_animal` fit.
#' @param n_sims Number of replicate data sets.
#' @param probs Upper quantiles to compare.
#' @param seed Random seed. With `NULL`, one is drawn and stored in the
#'   result.
#' @return An object of class `rr_ppc`: a list with `table` (per trait and
#'   statistic: the observed value, the median and 95% interval of the
#'   replicates, and `p`, the share of replicates at least as large as the
#'   observed value), `replicates` (one matrix per trait, one row per
#'   replicate) and the `seed`. `plot()` shows the replicates of one
#'   statistic against the observed value.
#' @export
#' @examples
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_rr(ped, n_records = 3, ages = 1:4, family = "poisson",
#'                    exposure = c(1, 5))
#' fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, family = "poisson",
#'                      offset = "exposure", age = "age", repeated = TRUE,
#'                      nitt = 2000, burnin = 500, thin = 5)
#' ppc <- rr_ppc(fit, n_sims = 50)
#' ppc
#' plot(ppc, statistic = "max")
rr_ppc <- function(fit, n_sims = 200, probs = c(0.9, 0.95, 0.99, 0.999),
                   seed = NULL) {
  check_fit(fit)
  seed <- pick_seed(seed)
  n_samples <- nrow(fit$model$VCV)
  draws <- unique(round(seq(1, n_samples, length.out = min(n_sims,
                                                           n_samples))))
  statistics <- function(y, family) {
    y <- y[!is.na(y)]
    if (family == "threshold") return(c(mean = mean(y)))
    c(mean = mean(y), var = stats::var(y), max = max(y),
      stats::setNames(stats::quantile(y, probs, names = FALSE),
                      paste0("q", 100 * probs)))
  }
  replicates <- withr::with_seed(seed, lapply(draws, function(s) {
    simulated <- simulate_records(fit, s)
    lapply(seq_along(fit$traits), function(t) {
      statistics(simulated[, t], fit$family[t])
    })
  }))

  table <- list()
  replicate_matrices <- list()
  for (t in seq_along(fit$traits)) {
    trait <- fit$traits[t]
    observed <- statistics(fit$model_data[[trait]], fit$family[t])
    replicated <- do.call(rbind, lapply(replicates, `[[`, t))
    replicate_matrices[[trait]] <- replicated
    table[[trait]] <- data.frame(
      trait = trait, statistic = names(observed), observed = unname(observed),
      median = apply(replicated, 2, stats::median),
      lower = apply(replicated, 2, stats::quantile, 0.025),
      upper = apply(replicated, 2, stats::quantile, 0.975),
      p = colMeans(sweep(replicated, 2, observed, `>=`)),
      stringsAsFactors = FALSE)
  }
  table <- do.call(rbind, table)
  rownames(table) <- NULL
  out <- list(table = table, replicates = replicate_matrices,
              n_sims = length(draws), seed = seed)
  class(out) <- "rr_ppc"
  out
}

#' @export
print.rr_ppc <- function(x, digits = 3, ...) {
  cat("Posterior predictive check, ", x$n_sims, " replicate data sets\n",
      sep = "")
  cat("p: share of replicates at least as large as the observed value; ",
      "values near 0 or 1 flag misfit.\n\n", sep = "")
  print.data.frame(x$table, digits = digits, row.names = FALSE)
  cat("\nSeed: ", x$seed, "\n", sep = "")
  invisible(x)
}

#' @export
plot.rr_ppc <- function(x, statistic = "max", trait = NULL, ...) {
  if (is.null(trait)) trait <- names(x$replicates)[1]
  replicated <- x$replicates[[trait]]
  if (!statistic %in% colnames(replicated)) {
    stop("`statistic` must be one of ",
         paste(colnames(replicated), collapse = ", "), ".", call. = FALSE)
  }
  observed <- x$table$observed[x$table$trait == trait &
                                 x$table$statistic == statistic]
  values <- replicated[, statistic]
  graphics::hist(values, breaks = 40, col = "grey85", border = "white",
                 xlim = range(c(values, observed)),
                 main = paste0(statistic, " of `", trait, "`: replicates and ",
                               "data"),
                 xlab = statistic, font.main = 1, cex.main = 0.95, ...)
  graphics::abline(v = observed, col = "#D55E00", lwd = 2)
  invisible(x)
}

# One replicate of every trait value, from posterior draw `s`. Returns a
# records x traits matrix, NA where the data are missing.
simulate_records <- function(fit, s) {
  model <- fit$model
  records <- fit$model_data
  n <- nrow(records)
  traits <- fit$traits
  n_traits <- length(traits)
  V <- draw_covariances(model, s, fit$structures)
  beta <- model$Sol[s, seq_along(fit$fixed_columns)]

  # Fixed part, with each record's own exposure.
  long <- if (n_traits > 1) long_records(records, traits) else records
  latent <- matrix(as.numeric(fixed_design(model$Fixed$formula, long)[
    , fit$fixed_columns, drop = FALSE] %*% beta), n, n_traits)

  phi <- if (is.null(fit$age)) matrix(1, n, 1) else
    legendre_basis(fit$age$values, fit$age)
  groups <- if (is.null(fit$by)) rep(NA, n) else as.character(records[[fit$by]])

  # Genetic values: one coefficient vector per individual.
  coefficients <- draw_breeding_values(fit, V$animal)
  coefficients <- coefficients[match(records$animal,
                                     rownames(coefficients)), , drop = FALSE]
  for (t in seq_len(n_traits)) {
    for (g in unique(groups)) {
      rows <- if (is.na(g)) seq_len(n) else which(groups == g)
      index <- genetic_index(fit, t, g)
      latent[rows, t] <- latent[rows, t] +
        rowSums(coefficients[rows, index, drop = FALSE] *
                  phi[rows, seq_along(index), drop = FALSE])
    }
  }

  # Permanent environment: independent between individuals.
  if (fit$repeated) {
    individuals <- unique(records$animal)
    for (g in unique(groups)) {
      name <- if (is.na(g)) "permanent" else paste0("permanent:", g)
      rows <- if (is.na(g)) seq_len(n) else which(groups == g)
      effects <- MASS::mvrnorm(length(individuals), rep(0, nrow(V[[name]])),
                               V[[name]])
      effects <- matrix(effects, length(individuals))
      effects <- effects[match(records$animal[rows], individuals), ,
                         drop = FALSE]
      for (t in seq_len(n_traits)) {
        index <- permanent_index(fit, t)
        latent[rows, t] <- latent[rows, t] +
          rowSums(effects[, index, drop = FALSE] *
                    phi[rows, seq_along(index), drop = FALSE])
      }
    }
  }

  for (effect in fit$random) {
    levels <- unique(records[[effect]])
    effects <- matrix(MASS::mvrnorm(length(levels), rep(0, n_traits),
                                    V[[effect]]), length(levels))
    latent <- latent + effects[match(records[[effect]], levels), ,
                               drop = FALSE]
  }

  residual_level <- if (!is.null(fit$by)) groups else
    if (!is.null(fit$age$breaks)) as.character(records$age_class) else
      rep(NA, n)
  for (level in unique(residual_level)) {
    rows <- if (is.na(level)) seq_len(n) else which(residual_level == level)
    R <- V[[if (is.na(level)) "units" else paste0("units:", level)]]
    latent[rows, ] <- latent[rows, ] +
      matrix(MASS::mvrnorm(length(rows), rep(0, n_traits), R), length(rows))
  }

  y <- latent
  for (t in seq_len(n_traits)) {
    y[, t] <- switch(fit$family[t],
                     gaussian = latent[, t],
                     poisson = stats::rpois(n, exp(latent[, t])),
                     threshold = as.numeric(latent[, t] > 0))
    y[is.na(records[[traits[t]]]), t] <- NA
  }
  y
}

# Breeding values for every coefficient of a genetic covariance matrix G,
# correlated through the pedigree or relationship matrix. Rows are named by
# individual.
draw_breeding_values <- function(fit, G) {
  if (!is.null(fit$pedigree)) {
    values <- MCMCglmm::rbv(fit$pedigree[c("animal", "dam", "sire")], G)
    rownames(values) <- fit$pedigree$animal
    return(values)
  }
  # With A^-1 = U'U, U^-1 z has covariance A.
  upper <- Matrix::chol(fit$ginverse)
  z <- matrix(stats::rnorm(nrow(upper) * nrow(G)), nrow(upper))
  values <- as.matrix(Matrix::solve(upper, z)) %*% chol(G)
  rownames(values) <- rownames(fit$ginverse)
  values
}
