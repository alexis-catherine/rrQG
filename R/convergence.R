# Convergence checks: effective sample sizes and autocorrelation of one
# chain, and the Gelman-Rubin statistic across several.

#' Convergence diagnostics of a fit
#'
#' Effective sample size and autocorrelation between successive kept draws
#' for every variance parameter and fixed effect of the model, with a short
#' verdict. Run longer chains (larger `nitt`, `burnin` and `thin`) when any
#' are flagged. With an offset, also checks that its coefficient stayed at
#' 1.
#'
#' @param fit An `rr_animal` fit.
#' @param ess_min Effective sample sizes below this are flagged.
#' @param autocorr_max Lag-1 autocorrelations (between kept draws) above
#'   this are flagged.
#' @return An object of class `rr_diagnostics`: a list with `table` (one row
#'   per parameter: `part` (`"VCV"` or `"Sol"`), `parameter`, `ess`,
#'   `autocorr`, `flag`) and `verdict`.
#' @export
#' @examples
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_rr(ped, n_records = 3, ages = 1:4)
#' fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
#'                      repeated = TRUE, nitt = 2000, burnin = 500, thin = 5)
#' rr_diagnostics(fit)
rr_diagnostics <- function(fit, ess_min = 400, autocorr_max = 0.1) {
  check_fit(fit)
  rows <- list()
  for (part in c("VCV", "Sol")) {
    draws <- as.matrix(fit$model[[part]])
    if (part == "Sol") draws <- draws[, fit$fixed_columns, drop = FALSE]
    # Fixed parameters (the threshold residual, the offset) do not mix.
    moving <- apply(draws, 2, stats::sd) > 1e-3 * abs(colMeans(draws)) &
      !grepl("log_exposure", colnames(draws))
    draws <- draws[, moving, drop = FALSE]
    autocorr <- apply(draws, 2, function(x) stats::acf(x, lag.max = 1,
                                                        plot = FALSE)$acf[2])
    rows[[part]] <- data.frame(
      part = part, parameter = colnames(draws),
      ess = unname(coda::effectiveSize(coda::mcmc(draws))),
      autocorr = unname(autocorr), stringsAsFactors = FALSE)
  }
  table <- do.call(rbind, rows)
  rownames(table) <- NULL
  table$flag <- table$ess < ess_min | abs(table$autocorr) > autocorr_max

  notes <- character()
  if (any(table$flag)) {
    notes <- c(notes, paste0(sum(table$flag), " of ", nrow(table),
                             " parameters have ESS below ", ess_min,
                             " or autocorrelation above ", autocorr_max,
                             "; run a longer chain."))
  } else {
    notes <- c(notes, paste0("All ", nrow(table), " parameters have ESS of ",
                             "at least ", ess_min, " and autocorrelation ",
                             "below ", autocorr_max, "."))
  }
  if (!is.null(fit$offset)) {
    coefficients <- as.matrix(fit$model$Sol)[, grepl("log_exposure",
                                                     fit$fixed_columns),
                                             drop = FALSE]
    poisson <- fit$family[match(sub("^trait", "",
                                    sub(":log_exposure$", "",
                                        colnames(coefficients))),
                                fit$traits)]
    target <- ifelse(is.na(poisson) | poisson == "poisson", 1, 0)
    drift <- max(abs(sweep(coefficients, 2, target)))
    notes <- c(notes, paste0("Offset coefficient within ",
                             signif(drift, 2), " of its fixed value."))
  }
  out <- list(table = table, verdict = notes, ess_min = ess_min,
              autocorr_max = autocorr_max)
  class(out) <- "rr_diagnostics"
  out
}

#' @export
print.rr_diagnostics <- function(x, digits = 3, ...) {
  for (line in x$verdict) cat(line, "\n", sep = "")
  flagged <- x$table[x$table$flag, , drop = FALSE]
  if (nrow(flagged)) {
    cat("\nFlagged parameters\n")
    flagged <- flagged[order(flagged$ess), c("part", "parameter", "ess",
                                             "autocorr")]
    print.data.frame(flagged, digits = digits, row.names = FALSE)
  }
  invisible(x)
}

#' Gelman-Rubin convergence check with several chains
#'
#' Runs extra chains of the model from dispersed starting values and
#' computes the Gelman-Rubin statistic (R-hat; Gelman and Rubin 1992) for
#' every variance parameter and fixed effect.
#'
#' MCMCglmm starts every chain from the same place by default, which makes
#' R-hat look better than it is. Each extra chain here starts from the
#' first chain's posterior mean covariance matrices with variances scaled
#' by a random factor between `1 / disperse` and `disperse` and
#' correlations moved halfway toward a random correlation matrix. The
#' chains are pooled into one fit, `pooled`, which [rrQG()] accepts.
#'
#' @param fit An `rr_animal` fit. It counts as the first chain.
#' @param chains Total number of chains, including `fit`.
#' @param cores Number of chains to run at once (one at a time on Windows).
#' @param rhat_max R-hat values above this are flagged.
#' @param disperse Spread of the starting variances of the extra chains.
#' @param seed Random seed for the extra chains. With `NULL`, one is drawn
#'   and stored in the result.
#' @return An object of class `rr_gelman`: a list with `psrf` (point
#'   estimate and upper limit for every parameter, and a `flag`), the
#'   `fits` (one per chain) and `pooled`.
#' @references
#' Gelman A, Rubin DB (1992). Inference from iterative simulation using
#' multiple sequences. Statistical Science 7:457-472.
#' \doi{10.1214/ss/1177011136}
#' @export
#' @examples
#' \donttest{
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_rr(ped, n_records = 3, ages = 1:4)
#' fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
#'                      repeated = TRUE, nitt = 3000, burnin = 1000, thin = 2)
#' g <- rr_gelman(fit, chains = 2, cores = 1)
#' g
#' }
rr_gelman <- function(fit, chains = 4, cores = getOption("mc.cores", 2L),
                      rhat_max = 1.1, disperse = 5, seed = NULL) {
  check_fit(fit)
  if (chains < 2) stop("`chains` must be at least 2.", call. = FALSE)
  seed <- pick_seed(seed)
  n_extra <- chains - 1
  chain_seeds <- withr::with_seed(seed, sample.int(.Machine$integer.max,
                                                   n_extra))
  starts <- withr::with_seed(seed, lapply(seq_len(n_extra), function(i) {
    dispersed_start(fit, disperse)
  }))
  extra <- withr::with_preserve_seed(run_parallel(n_extra, function(i) {
    set.seed(chain_seeds[i])
    refit(fit, start = starts[[i]])
  }, cores = cores))
  fits <- c(list(fit), extra)

  psrf <- do.call(rbind, lapply(c("VCV", "Sol"), function(part) {
    draws <- lapply(fits, function(f) as.matrix(f$model[[part]]))
    if (part == "Sol") {
      draws <- lapply(draws, function(d) d[, fit$fixed_columns, drop = FALSE])
    }
    moving <- Reduce(`&`, lapply(draws, function(d) {
      apply(d, 2, stats::sd) > 1e-3 * abs(colMeans(d)) &
        !grepl("log_exposure", colnames(d))
    }))
    chains_list <- coda::mcmc.list(lapply(draws, function(d) {
      coda::mcmc(d[, moving, drop = FALSE])
    }))
    g <- coda::gelman.diag(chains_list, autoburnin = FALSE,
                           multivariate = FALSE)$psrf
    data.frame(part = part, parameter = rownames(g), psrf = g[, 1],
               upper = g[, 2], stringsAsFactors = FALSE)
  }))
  rownames(psrf) <- NULL
  psrf$flag <- psrf$psrf > rhat_max

  pooled <- fit
  pooled$model$Sol <- coda::mcmc(do.call(rbind, lapply(fits, function(f) {
    as.matrix(f$model$Sol)
  })))
  pooled$model$VCV <- coda::mcmc(do.call(rbind, lapply(fits, function(f) {
    as.matrix(f$model$VCV)
  })))
  pooled$chains <- chains

  out <- list(psrf = psrf, fits = fits, pooled = pooled, chains = chains,
              rhat_max = rhat_max, seed = seed)
  class(out) <- "rr_gelman"
  out
}

#' @export
print.rr_gelman <- function(x, digits = 3, ...) {
  worst <- x$psrf[which.max(x$psrf$psrf), ]
  cat("Gelman-Rubin R-hat over ", x$chains, " chains: largest ",
      signif(worst$psrf, 4), " (", worst$parameter, ")\n", sep = "")
  if (any(x$psrf$flag)) {
    cat(sum(x$psrf$flag), " parameter(s) above ", x$rhat_max,
        "; run longer chains.\n", sep = "")
    print.data.frame(x$psrf[x$psrf$flag, c("part", "parameter", "psrf",
                                           "upper")],
                     digits = digits, row.names = FALSE)
  } else {
    cat("All parameters at or below ", x$rhat_max, ".\n", sep = "")
  }
  cat("Seed: ", x$seed, "\n", sep = "")
  invisible(x)
}

# Starting covariance matrices for an extra chain, spread around the first
# chain's posterior means (see rr_gelman()).
dispersed_start <- function(fit, disperse = 5) {
  mean_model <- list(VCV = matrix(colMeans(fit$model$VCV), 1))
  V <- draw_covariances(mean_model, 1, fit$structures)
  is_residual <- fit$structures$variable == "units"
  G <- lapply(V[!is_residual], function(M) spread_matrix(M, disperse))
  names(G) <- paste0("G", seq_along(G))
  residual_priors <- if (!is.null(fit$prior_spec$R$V)) {
    list(fit$prior_spec$R)
  } else {
    fit$prior_spec$R
  }
  R <- lapply(seq_len(sum(is_residual)), function(j) {
    M <- spread_matrix(V[is_residual][[j]], disperse)
    prior <- residual_priors[[j]]
    if (!is.null(prior$fix)) M <- keep_fixed_block(M, prior$V, prior$fix)
    M
  })
  names(R) <- paste0("R", seq_along(R))
  list(G = G, R = R)
}

# A covariance matrix with each variance scaled by a random factor in
# [1 / disperse, disperse] and its correlations moved halfway toward a
# random correlation matrix.
spread_matrix <- function(M, disperse) {
  d <- nrow(M)
  factors <- exp(stats::runif(d, -log(disperse), log(disperse)))
  sds <- sqrt(diag(M) * factors)
  random_correlation <- stats::cov2cor(matrix(
    MCMCglmm::rIW(diag(d), d + 1, n = 1), d, d))
  correlation <- 0.5 * stats::cov2cor(M) + 0.5 * random_correlation
  out <- correlation * outer(sds, sds)
  (out + t(out)) / 2
}

# MCMCglmm needs the fixed block of a residual matrix (threshold traits)
# to start at its fixed value. Rescale that block to `V`, keeping the
# matrix positive definite.
keep_fixed_block <- function(M, V, fix) {
  d <- nrow(M)
  block <- fix:d
  matrix_sqrt <- function(A, power) {
    e <- eigen(A, symmetric = TRUE)
    e$vectors %*% diag(e$values^power, length(e$values)) %*% t(e$vectors)
  }
  transform <- diag(d)
  transform[block, block] <- matrix_sqrt(V[block, block, drop = FALSE], 0.5) %*%
    matrix_sqrt(M[block, block, drop = FALSE], -0.5)
  out <- transform %*% M %*% t(transform)
  out[block, block] <- V[block, block]
  (out + t(out)) / 2
}
