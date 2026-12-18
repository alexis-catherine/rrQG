# Convergence checks: effective sample sizes, autocorrelation and the
# Heidelberger-Welch test within chains, and the Gelman-Rubin statistic
# across several.

#' Convergence diagnostics of a fit
#'
#' Effective sample size, autocorrelation between kept draws
#' (`coda::autocorr.diag()`) and the Heidelberger-Welch test
#' (`coda::heidel.diag()`) for every variance parameter and fixed effect
#' of the model, with a short verdict. Run longer chains (larger `nitt`,
#' `burnin` and `thin`) when any are flagged. With an offset, also checks
#' that its coefficient stayed at 1.
#'
#' The Heidelberger-Welch test has two parts. The stationarity test asks
#' whether the chain still drifts at its start; a failure means the
#' burn-in was too short. The half-width test asks whether the chain is
#' long enough to estimate the posterior mean to within `heidel_eps` of
#' its size; it can fail for parameters whose mean is close to 0 even when
#' the chain mixes well, so read those failures alongside the ESS.
#'
#' A pooled fit from [rr_gelman()] is split back into its chains first:
#' effective sample sizes are summed over chains, autocorrelations are
#' averaged over chains, and the Heidelberger-Welch tests are run on each
#' chain.
#'
#' @param fit An `rr_animal` fit, or the `pooled` fit from [rr_gelman()].
#' @param ess_min Effective sample sizes below this are flagged.
#' @param autocorr_max Lag-1 autocorrelations (between kept draws) above
#'   this are flagged.
#' @param lags Lags, in kept draws, at which autocorrelations are reported
#'   in `autocorr`. Lags as long as the chain are dropped. Lag 1 is always
#'   included because the flags use it.
#' @param heidel_eps,heidel_pvalue Passed to `coda::heidel.diag()` as `eps`
#'   (the target ratio of the half-width to the mean) and `pvalue` (the
#'   level of the stationarity test).
#' @return An object of class `rr_diagnostics`: a list with
#'   * `table`: one row per parameter with `part` (`"VCV"` or `"Sol"`),
#'     `parameter`, `ess`, `autocorr` (lag 1), `stationarity` and
#'     `halfwidth_test` (`"passed"`, `"failed"` or `"not run"`; a
#'     parameter fails if it fails in any chain) and `flag`;
#'   * `autocorr`: `part`, `parameter` and one column per lag (`lag_1`,
#'     `lag_5`, ...);
#'   * `heidel`: the Heidelberger-Welch tests, with `part`, `parameter`,
#'     `chain` (pooled fits only), `stationarity`, `start_draw` (first kept
#'     draw of the stationary part), `p_value`, `halfwidth_test`, `mean`
#'     and `halfwidth`;
#'   * `verdict`: the summary lines that are printed first.
#'
#'   A parameter is flagged when its ESS is low, its lag-1 autocorrelation
#'   is high or it fails the stationarity test. Half-width failures are
#'   reported but not flagged.
#' @references
#' Heidelberger P, Welch PD (1983). Simulation run length control in the
#' presence of an initial transient. Operations Research 31:1109-1144.
#' \doi{10.1287/opre.31.6.1109}
#' @export
#' @examples
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_rr(ped, n_records = 3, ages = 1:4)
#' fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
#'                      repeated = TRUE, nitt = 2000, burnin = 500, thin = 5)
#' d <- rr_diagnostics(fit)
#' d
#' d$heidel
rr_diagnostics <- function(fit, ess_min = 400, autocorr_max = 0.1,
                           lags = c(1, 5, 10, 50), heidel_eps = 0.1,
                           heidel_pvalue = 0.05) {
  check_fit(fit)
  chains <- list(VCV = checked_chains(fit, "VCV"),
                 Sol = checked_chains(fit, "Sol"))
  autocorr <- autocorr_by_lag(chains, lags)
  heidel <- heidel_tests(chains, eps = heidel_eps, pvalue = heidel_pvalue)

  table <- autocorr[, c("part", "parameter"), drop = FALSE]
  table$ess <- unname(unlist(lapply(chains, coda::effectiveSize)))
  table$autocorr <- autocorr$lag_1
  table$stationarity <- worst_result(heidel, table, "stationarity")
  table$halfwidth_test <- worst_result(heidel, table, "halfwidth_test")
  table$flag <- table$ess < ess_min | abs(table$autocorr) > autocorr_max |
    table$stationarity == "failed"

  notes <- c(mixing_note(table, ess_min, autocorr_max),
             heidel_note(table))
  if (!is.null(fit$offset)) notes <- c(notes, offset_note(fit))
  out <- list(table = table, autocorr = autocorr, heidel = heidel,
              verdict = notes, ess_min = ess_min,
              autocorr_max = autocorr_max,
              n_chains = chain_count(fit))
  class(out) <- "rr_diagnostics"
  out
}

# The draws of one part of the model ("VCV" or "Sol") that are worth
# checking, as an mcmc.list with one element per chain.
checked_chains <- function(fit, part) {
  draws <- as.matrix(fit$model[[part]])
  if (part == "Sol") draws <- draws[, fit$fixed_columns, drop = FALSE]
  # Fixed parameters (the threshold residual, the offset) do not mix.
  # An unstructured covariance appears twice in VCV (a:b and b:a): keep
  # the first copy. Rounding hides floating-point noise between copies.
  keep <- apply(draws, 2, stats::sd) > 1e-3 * abs(colMeans(draws)) &
    !grepl("log_exposure", colnames(draws)) &
    !duplicated(t(signif(draws, 10)))
  draws <- draws[, keep, drop = FALSE]
  # rr_gelman() stacks equally long chains in its pooled fit.
  n_chains <- chain_count(fit)
  chain <- rep(seq_len(n_chains), each = nrow(draws) / n_chains)
  coda::mcmc.list(lapply(seq_len(n_chains), function(k) {
    coda::mcmc(draws[chain == k, , drop = FALSE])
  }))
}

# Number of chains in a fit: more than 1 only for rr_gelman()'s pooled fit.
chain_count <- function(fit) {
  if (is.null(fit$chains)) 1 else fit$chains
}

# Autocorrelations at the chosen lags, one row per parameter, averaged
# over chains by coda::autocorr.diag().
autocorr_by_lag <- function(chains, lags) {
  n_per_chain <- coda::niter(chains$VCV)
  lags <- sort(unique(c(1, lags)))
  lags <- lags[lags >= 1 & lags < n_per_chain]
  rows <- list()
  for (part in names(chains)) {
    ac <- coda::autocorr.diag(chains[[part]], lags = lags)
    table <- data.frame(part = part, parameter = colnames(ac),
                        stringsAsFactors = FALSE)
    for (i in seq_along(lags)) {
      table[[paste0("lag_", lags[i])]] <- unname(ac[i, ])
    }
    rows[[part]] <- table
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# Heidelberger-Welch tests, one row per parameter and chain.
heidel_tests <- function(chains, eps, pvalue) {
  rows <- list()
  for (part in names(chains)) {
    for (k in seq_along(chains[[part]])) {
      h <- coda::heidel.diag(chains[[part]][[k]], eps = eps, pvalue = pvalue)
      rows[[length(rows) + 1]] <- data.frame(
        part = part, parameter = rownames(h), chain = k,
        stationarity = ifelse(h[, "stest"] %in% 1, "passed", "failed"),
        start_draw = unname(h[, "start"]),
        p_value = unname(h[, "pvalue"]),
        # The half-width test is only run on chains that pass the
        # stationarity test.
        halfwidth_test = ifelse(is.na(h[, "htest"]), "not run",
                                ifelse(h[, "htest"] %in% 1, "passed",
                                       "failed")),
        mean = unname(h[, "mean"]),
        halfwidth = unname(h[, "halfwidth"]),
        stringsAsFactors = FALSE)
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  if (length(unique(out$chain)) == 1) out$chain <- NULL
  out
}

# For each parameter of `table`, the worst result of one Heidelberger-Welch
# test over chains: "failed" if any chain failed, then "not run", then
# "passed".
worst_result <- function(heidel, table, column) {
  result <- character(nrow(table))
  for (i in seq_len(nrow(table))) {
    rows <- heidel$part == table$part[i] &
      heidel$parameter == table$parameter[i]
    values <- heidel[[column]][rows]
    result[i] <- if (any(values == "failed")) "failed" else
      if (any(values == "not run")) "not run" else "passed"
  }
  result
}

# Verdict line on effective sample size and autocorrelation.
mixing_note <- function(table, ess_min, autocorr_max) {
  poor <- table$ess < ess_min | abs(table$autocorr) > autocorr_max
  if (any(poor)) {
    paste0(sum(poor), " of ", nrow(table), " parameters have ESS below ",
           ess_min, " or autocorrelation above ", autocorr_max,
           "; run a longer chain.")
  } else {
    paste0("All ", nrow(table), " parameters have ESS of at least ",
           ess_min, " and autocorrelation below ", autocorr_max, ".")
  }
}

# Verdict line on the Heidelberger-Welch tests.
heidel_note <- function(table) {
  not_stationary <- sum(table$stationarity == "failed")
  too_short <- sum(table$halfwidth_test == "failed")
  if (not_stationary == 0 && too_short == 0) {
    return(paste0("Heidelberger-Welch: all ", nrow(table),
                  " parameters pass the stationarity and half-width tests."))
  }
  paste0("Heidelberger-Welch: ", not_stationary, " of ", nrow(table),
         " parameters fail the stationarity test (lengthen the burn-in) ",
         "and ", too_short, " the half-width test (run longer; harmless ",
         "for a mean near 0 if its ESS is fine).")
}

# Verdict line on how far the offset coefficient moved from its fixed
# value (1 for Poisson traits, 0 for the others).
offset_note <- function(fit) {
  coefficients <- as.matrix(fit$model$Sol)[, grepl("log_exposure",
                                                   fit$fixed_columns),
                                           drop = FALSE]
  poisson <- fit$family[match(sub("^trait", "",
                                  sub(":log_exposure$", "",
                                      colnames(coefficients))),
                              fit$traits)]
  target <- ifelse(is.na(poisson) | poisson == "poisson", 1, 0)
  drift <- max(abs(sweep(coefficients, 2, target)))
  paste0("Offset coefficient within ", signif(drift, 2),
         " of its fixed value.")
}

#' @export
print.rr_diagnostics <- function(x, digits = 3, ...) {
  if (isTRUE(x$n_chains > 1)) {
    cat("Diagnostics within each of ", x$n_chains, " chains\n", sep = "")
  }
  for (line in x$verdict) cat(line, "\n", sep = "")
  flagged <- x$table[x$table$flag, , drop = FALSE]
  if (nrow(flagged)) {
    cat("\nFlagged parameters\n")
    flagged <- flagged[order(flagged$ess),
                       c("part", "parameter", "ess", "autocorr",
                         "stationarity", "halfwidth_test")]
    print.data.frame(flagged, digits = digits, row.names = FALSE)
  }
  cat("\nAll autocorrelations are in $autocorr and all Heidelberger-Welch",
      "tests in $heidel.\n")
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
