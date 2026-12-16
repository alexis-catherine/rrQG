# Prior check: the summaries implied by the prior alone, next to the
# posterior, to see where the data say little.

#' Compare prior and posterior of the main summaries
#'
#' Draws covariance matrices from the prior of a fit, turns them into the
#' same latent-scale summaries as [rrQG()] (variances, heritability,
#' repeatability, genetic correlations at each age), and sets the prior
#' and posterior intervals side by side. Where the posterior interval is
#' not much narrower than the prior one, the data say little and the
#' estimate mostly reflects the prior; try another `prior` in
#' [fit_rr_animal()] and compare.
#'
#' @param fit An `rr_animal` fit.
#' @param n_draws Number of prior draws.
#' @param width_max Summaries whose posterior interval is wider than this
#'   share of the prior interval are flagged.
#' @param seed Random seed. With `NULL`, one is drawn and stored in the
#'   result.
#' @param ... Passed to [rr_posterior()], such as `ages`.
#' @return An object of class `rr_prior_check`: a data frame with, for each
#'   summary, the prior and posterior median and 95% interval, the ratio of
#'   their widths and a flag.
#' @export
#' @examples
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_rr(ped, n_records = 3, ages = 1:4)
#' fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
#'                      repeated = TRUE, nitt = 2000, burnin = 500, thin = 5)
#' rr_prior_check(fit, n_draws = 200, ages = c(1, 4))
rr_prior_check <- function(fit, n_draws = 1000, width_max = 0.5, seed = NULL,
                           ...) {
  check_fit(fit)
  seed <- pick_seed(seed)
  prior_fit <- fit
  prior_draws <- withr::with_seed(seed, prior_covariance_draws(fit, n_draws))
  usable <- stats::complete.cases(prior_draws)
  if (sum(usable) < 10) {
    stop("Too few prior draws could be used (", sum(usable), " of ",
         n_draws, "); the prior is too weak to sample from.", call. = FALSE)
  }
  n_dropped <- n_draws - sum(usable)
  n_draws <- sum(usable)
  prior_fit$model$VCV <- prior_draws[usable, , drop = FALSE]
  # The latent summaries here do not depend on the fixed effects, so every
  # prior draw uses the posterior mean of the fixed effects.
  mean_fixed <- colMeans(fit$model$Sol)
  prior_fit$model$Sol <- matrix(mean_fixed, n_draws, length(mean_fixed),
                                byrow = TRUE,
                                dimnames = list(NULL, names(mean_fixed)))

  prior <- rr_posterior(prior_fit, observed = FALSE, ...)
  posterior <- rr_posterior(fit, observed = FALSE, ...)
  keep <- !attr(prior, "parameters")$stat %in% c("mean", "IA", "CVA")
  summarise_draws <- function(draws) {
    draws <- as.matrix(draws)[, keep, drop = FALSE]
    data.frame(median = apply(draws, 2, stats::median, na.rm = TRUE),
               lower = apply(draws, 2, stats::quantile, 0.025, na.rm = TRUE),
               upper = apply(draws, 2, stats::quantile, 0.975, na.rm = TRUE))
  }
  p <- summarise_draws(prior)
  q <- summarise_draws(posterior)
  out <- data.frame(parameter = colnames(prior)[keep],
                    prior_median = p$median, prior_lower = p$lower,
                    prior_upper = p$upper, posterior_median = q$median,
                    posterior_lower = q$lower, posterior_upper = q$upper,
                    stringsAsFactors = FALSE)
  out$width_ratio <- (out$posterior_upper - out$posterior_lower) /
    (out$prior_upper - out$prior_lower)
  out$flag <- out$width_ratio > width_max
  rownames(out) <- NULL
  attr(out, "prior") <- fit$prior
  attr(out, "seed") <- seed
  attr(out, "n_dropped") <- n_dropped
  attr(out, "width_max") <- width_max
  class(out) <- c("rr_prior_check", "data.frame")
  out
}

#' @export
print.rr_prior_check <- function(x, digits = 3, ...) {
  cat("Prior (\"", attr(x, "prior"), "\") and posterior, median [95% ",
      "interval]\n", sep = "")
  table <- data.frame(
    parameter = x$parameter,
    prior = format_cell(x$prior_median, x$prior_lower, x$prior_upper, digits),
    posterior = format_cell(x$posterior_median, x$posterior_lower,
                            x$posterior_upper, digits),
    width_ratio = round(x$width_ratio, 2),
    stringsAsFactors = FALSE)
  table$flag <- ifelse(x$flag, "*", "")
  print.data.frame(table, row.names = FALSE, right = FALSE)
  if (any(x$flag)) {
    cat("\n* posterior interval wider than ", attr(x, "width_max"),
        " of the prior's: the data say little here.\n", sep = "")
  }
  if (isTRUE(attr(x, "n_dropped") > 0)) {
    cat(attr(x, "n_dropped"), " prior draws were too extreme to use and ",
        "were dropped.\n", sep = "")
  }
  if (identical(attr(x, "prior"), "iw")) {
    cat("The \"iw\" prior puts much of its mass on variances near 0 or ",
        "beyond double precision;\nits draws were cut to finite values.\n",
        sep = "")
  }
  cat("Seed: ", attr(x, "seed"), "\n", sep = "")
  invisible(x)
}

# Draws of every covariance matrix from the prior of a fit, laid out as
# MCMCglmm's VCV (one row per draw).
prior_covariance_draws <- function(fit, n) {
  spec <- fit$prior_spec
  residual_priors <- if (!is.null(spec$R$V)) list(spec$R) else spec$R
  priors <- c(spec$G, residual_priors)
  t(vapply(seq_len(n), function(i) {
    unlist(lapply(priors, function(p) as.vector(draw_from_prior(p))))
  }, numeric(sum(fit$structures$dim^2))))
}

# One covariance matrix from an MCMCglmm prior: inverse-Wishart, scaled
# by working parameters alpha for a parameter-expanded prior, with any
# fixed block (threshold traits) held at its value.
draw_from_prior <- function(p) {
  d <- nrow(as.matrix(p$V))
  # Weak priors such as nu = d - 1 + 0.002 put much of their mass beyond
  # the range of double precision; such draws are redrawn, so the prior
  # used here is cut to finite values.
  for (attempt in 1:1000) {
    M <- draw_inverse_wishart(as.matrix(p$V), p$nu)
    if (!anyNA(M)) break
  }
  if (!is.null(p$alpha.V)) {
    alpha <- MASS::mvrnorm(1, p$alpha.mu, as.matrix(p$alpha.V))
    M <- diag(alpha, d) %*% M %*% diag(alpha, d)
  }
  if (!is.null(p$fix)) M <- keep_fixed_block(M, as.matrix(p$V), p$fix)
  M
}

# One draw from MCMCglmm's inverse-Wishart(V, nu), whose scale matrix is
# V * nu. The precision is drawn as a Wishart by the Bartlett
# decomposition, which works for any nu > d - 1 (stats::rWishart needs
# nu >= d). Draws too extreme to invert come back as NA.
draw_inverse_wishart <- function(V, nu) {
  d <- nrow(V)
  L <- t(chol(solve(V * nu)))
  A <- matrix(0, d, d)
  for (i in seq_len(d)) {
    A[i, i] <- sqrt(stats::rchisq(1, nu - i + 1))
    if (i > 1) A[i, seq_len(i - 1)] <- stats::rnorm(i - 1)
  }
  precision <- L %*% A %*% t(A) %*% t(L)
  covariance <- tryCatch(solve(precision), error = function(e) NULL)
  if (is.null(covariance) || any(!is.finite(covariance))) {
    return(matrix(NA_real_, d, d))
  }
  covariance
}
