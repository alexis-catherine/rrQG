# Printing and summarising fits: print() and summary() for the fit, rrQG()
# for the genetic results, rr_coefficients() for the polynomial
# coefficients.

#' @export
print.rr_animal <- function(x, ...) {
  cat("Animal model for ", trait_list(x$traits, x$family),
      ", fitted with MCMCglmm\n", sep = "")
  cat("  Records: ", x$n_records, " on ", x$n_individuals, " individuals\n",
      sep = "")
  if (!is.null(x$baseline)) {
    b <- x$baseline
    effect <- if (b$age_effect == "factor") {
      paste0("one mean per age (", b$n_age_classes, " ages)")
    } else {
      paste(b$age_effect, "curve")
    }
    cat("  Age `", b$age, "` in the fixed effects only: ", effect,
        "; one genetic", if (x$repeated) " and one permanent-environment",
        " value per individual\n", sep = "")
  } else if (!is.null(x$age)) {
    cat("  Random regression on `", x$age$column, "` (", x$age$range[1],
        " to ", x$age$range[2], "): Legendre degree ",
        x$age$orders[["genetic"]], " genetic",
        if (x$repeated) paste0(", ", x$age$orders[["permanent"]],
                               " permanent environment"),
        ", ", x$age$orders[["mean"]], " mean curve\n", sep = "")
  }
  if (!is.null(x$by)) {
    counts <- table(x$groups)
    cat("  Groups (", x$by, "): ",
        paste0(names(counts), " (", counts, ")", collapse = ", "), "\n",
        sep = "")
  }
  if (!is.null(x$offset)) {
    cat("  Offset: log(`", x$offset$column, "`), exposures ",
        signif(min(x$offset$exposure), 3), " to ",
        signif(max(x$offset$exposure), 3), "\n", sep = "")
  }
  if (length(x$covariates)) {
    cat("  Covariates: ", paste(x$covariates, collapse = ", "), "\n", sep = "")
  }
  cat("  Variance components: ", paste(x$structures$name, collapse = ", "),
      "\n", sep = "")
  cat("  Posterior draws kept: ", nrow(x$model$VCV), "\n", sep = "")
  invisible(x)
}

# "`y` (Poisson, log link) and `z` (Gaussian)".
trait_list <- function(traits, family) {
  items <- paste0("`", traits, "` (", vapply(family, family_label, ""), ")")
  if (length(items) == 1) return(items)
  paste(paste(items[-length(items)], collapse = ", "), "and",
        items[length(items)])
}

family_label <- function(family) {
  switch(family, gaussian = "Gaussian", poisson = "Poisson, log link",
         threshold = "binary threshold, probit link")
}

#' MCMCglmm summary of a random regression fit
#'
#' What `summary()` gives for the underlying MCMCglmm model: DIC, variance
#' components and fixed effects, with intervals and effective sample sizes.
#' In it, `L1`, `L2`, ... are the Legendre polynomials of rescaled age, and
#' `log_exposure` is the offset, whose coefficient should be 1. For
#' heritability and repeatability by age, use [rrQG()].
#'
#' @param object An `rr_animal` fit.
#' @param ... Passed to MCMCglmm's summary method.
#' @return MCMCglmm's summary object.
#' @export
summary.rr_animal <- function(object, ...) {
  summary(object$model, ...)
}

#' Heritability, repeatability and genetic correlations by age
#'
#' The main results of a [fit_rr_animal()] fit: posterior median (or mode),
#' highest posterior density interval and effective sample size of every
#' summary from [rr_posterior()].
#'
#' For each trait, at each age (and in each group), on the latent scale: `mean` (latent mean
#' at the conditioning values), `VA`, `VPE`, `V_<effect>` for extra random
#' effects, `VR`, `VF` (variance of the fixed-effect predictions, with
#' `fixed_variance = "include"`), `VP`, `h2 = VA / VP`, `rep = (VA + VPE) /
#' VP`, `share_<effect>`, and for positive Gaussian traits the evolvability
#' `IA = VA / mean^2` and `CVA = 100 sqrt(VA) / mean`. On the observed
#' scale (Poisson and threshold traits): `mean_obs`, `VP_obs`, `VA_obs`,
#' `h2_obs`, `rep_obs`, and for Poisson traits `IA_obs`. Genetic
#' correlations: `rG_age` between pairs of ages within a group,
#' `rG_groups` between groups at each age, and `rG_traits` between traits
#' at each age.
#'
#' @param fit An `rr_animal` fit.
#' @param prob Probability mass of the credible interval.
#' @param estimate Point estimate: `"median"` or `"mode"`
#'   ([MCMCglmm::posterior.mode()]).
#' @param ... Passed to [rr_posterior()], for example `ages`,
#'   `fixed_variance`, `at`, `exposure` or `random_variance`.
#' @return A data frame of class `rrQG_summary`, one row per summary, with
#'   `parameter`, `stat`, `scale` (`"latent"`, `"observed"` or `"both"`),
#'   `trait`, `group`, `age` (and `age2` for correlations between ages), `fixed`
#'   (`"exclude"` or `"include"`), `n` (individuals with records at that age
#'   and group), `estimate`, `lower`, `upper` and `ess`. The settings are
#'   attributes.
#' @seealso [plot.rrQG_summary()], `vignette("rrQG")`.
#' @export
#' @examples
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_rr(ped, n_records = 3, ages = 1:4, VPE = diag(0.1, 2))
#' fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
#'                      repeated = TRUE, nitt = 2000, burnin = 500, thin = 5)
#' rrQG(fit, ages = 1:4)
rrQG <- function(fit, prob = 0.95, estimate = c("median", "mode"), ...) {
  check_fit(fit)
  estimate <- match.arg(estimate)
  post <- rr_posterior(fit, ...)
  out <- interval_table(post, prob, estimate)
  out <- cbind(attr(post, "parameters")[c("parameter", "stat", "scale",
                                          "trait", "group", "age", "age2",
                                          "fixed")],
               n = individuals_at(fit, attr(post, "parameters")),
               out[c("estimate", "lower", "upper", "ess")])
  rownames(out) <- NULL
  for (setting in c("ages", "fixed_variance", "at", "exposure",
                    "random_variance", "n_predict")) {
    attr(out, setting) <- attr(post, setting)
  }
  attr(out, "prob") <- prob
  attr(out, "estimate") <- estimate
  attr(out, "fit_info") <- list(
    traits = fit$traits, family = fit$family, age = fit$age$column,
    by = fit$by, random = fit$random,
    offset = fit$offset$column, covariates = fit$covariates)
  class(out) <- c("rrQG_summary", "data.frame")
  out
}

# Point estimate, HPD interval and effective sample size of each column.
interval_table <- function(draws, prob, estimate = "median") {
  draws <- as.matrix(draws)
  # A few draws can be non-finite on the observed scale (QGglmm at extreme
  # latent values); each summary uses its finite draws only.
  n_finite <- colSums(is.finite(draws))
  out <- data.frame(parameter = colnames(draws), estimate = NA_real_,
                    lower = NA_real_, upper = NA_real_, ess = NA_real_,
                    stringsAsFactors = FALSE)
  for (j in which(n_finite >= 2)) {
    column <- coda::as.mcmc(draws[is.finite(draws[, j]), j])
    hpd <- coda::HPDinterval(column, prob = prob)
    out$estimate[j] <- if (estimate == "median") stats::median(column) else
      MCMCglmm::posterior.mode(column)
    out$lower[j] <- hpd[1, "lower"]
    out$upper[j] <- hpd[1, "upper"]
    # coda's ESS fails on draws with extreme values; report NA there.
    out$ess[j] <- tryCatch(coda::effectiveSize(column),
                           error = function(e) NA_real_)
  }
  dropped <- n_finite < nrow(draws)
  if (any(dropped)) {
    warning(sum(nrow(draws) - n_finite), " non-finite draws left out of ",
            sum(dropped), " summaries, such as ",
            colnames(draws)[which(dropped)[1]], ".", call. = FALSE)
  }
  out
}

# Number of individuals with a record of the trait at each summary's age
# and group. For correlations between groups, ages or traits, the smaller
# count of the two.
individuals_at <- function(fit, parameters) {
  records <- fit$model_data
  age_values <- if (is.null(fit$age)) NA else fit$age$values
  count <- function(trait, group, age) {
    keep <- !is.na(records[[trait]])
    if (!is.na(group)) keep <- keep & records[[fit$by]] == group
    if (!is.na(age)) keep <- keep & age_values == age
    length(unique(records$animal[keep]))
  }
  vapply(seq_len(nrow(parameters)), function(i) {
    p <- parameters[i, ]
    traits <- strsplit(p$trait, "~", fixed = TRUE)[[1]]
    groups <- if (is.na(p$group)) NA else
      strsplit(p$group, "~", fixed = TRUE)[[1]]
    ages <- if (is.na(p$age2)) p$age else c(p$age, p$age2)
    counts <- numeric()
    for (trait in traits) for (group in groups) for (age in ages) {
      counts <- c(counts, count(trait, group, age))
    }
    as.integer(min(counts))
  }, integer(1))
}

#' @export
print.rrQG_summary <- function(x, digits = 3, ...) {
  info <- attr(x, "fit_info")
  cat("Animal model for ", trait_list(info$traits, info$family),
      ": posterior ", attr(x, "estimate"), " [", 100 * attr(x, "prob"),
      "% HPD interval]\n", sep = "")
  for (line in setting_notes(x)) cat(line, "\n", sep = "")

  per_trait <- !x$stat %in% c("rG_age", "rG_groups", "rG_traits")
  multi <- length(info$traits) > 1
  for (trait in info$traits) {
    for (scale in c("latent", "observed")) {
      rows <- x[per_trait & x$trait == trait & x$scale == scale, ,
                drop = FALSE]
      for (group in unique(rows$group)) {
        block <- rows[same_group(rows$group, group), , drop = FALSE]
        cat("\n", block_title(trait, multi, scale, group, info$by), "\n",
            sep = "")
        print_wide(block, key_stats[[scale]], info$age, digits)
      }
    }
  }
  cat("\nAll statistics (variances, means, evolvability): ",
      "as.data.frame(x).\n", sep = "")
  print_age_correlations(x, info, digits)
  print_pair_correlations(x, "rG_groups", "Genetic correlation between groups",
                          info, digits)
  print_pair_correlations(x, "rG_traits", "Genetic correlation between traits",
                          info, digits)
  if (any(x$ess < 400, na.rm = TRUE)) {
    cat("\nSome effective sample sizes are below 400.\n")
  }
  invisible(x)
}

# Lines saying how fixed effects, extra random effects and the offset were
# handled.
setting_notes <- function(x) {
  info <- attr(x, "fit_info")
  notes <- character()
  if ("exclude" %in% attr(x, "fixed_variance")) {
    at <- attr(x, "at")
    where <- if (is.null(at)) "the records' average fixed-effect prediction" else
      paste0("the average prediction with ",
             paste0(names(at), " = ", unlist(at), collapse = ", "))
    notes <- c(notes, paste0("Conditional on fixed effects: latent mean set ",
                             "to ", where, "."))
  }
  if ("include" %in% attr(x, "fixed_variance")) {
    notes <- c(notes, paste0(
      "\"incl. fixed\": variance of the fixed-effect predictions counts in ",
      "V_P; observed scale averaged over the predictions",
      if (!is.null(attr(x, "n_predict")))
        paste0(" (", attr(x, "n_predict"), " quantiles)"), "."))
  }
  if (length(info$random)) {
    notes <- c(notes, paste0(
      "Extra random effects (", paste(info$random, collapse = ", "), ") are ",
      if (attr(x, "random_variance") == "include") "counted in" else
        "left out of", " V_P."))
  }
  if (!is.null(info$offset)) {
    exposure <- attr(x, "exposure")
    notes <- c(notes, paste0(
      "Offset log(`", info$offset, "`): summaries are for ",
      if (identical(exposure, "observed")) "each record's own exposure" else
        paste0("exposure = ", format(exposure, digits = 4)), "."))
  }
  if (any(info$family != "gaussian")) {
    notes <- c(notes, paste0("Latent scale of Poisson traits is the log ",
                             "scale, of threshold traits the probit scale; ",
                             "genetic correlations are the same on both ",
                             "scales."))
  }
  notes
}

same_group <- function(x, value) {
  if (is.na(value)) is.na(x) else !is.na(x) & x == value
}

# Statistics shown by print(); the data frame has them all.
key_stats <- list(latent = c("VA", "VP", "h2", "rep"),
                  observed = c("mean_obs", "VA_obs", "h2_obs", "rep_obs"))

block_title <- function(trait, multi, scale, group, by) {
  paste0(if (multi) paste0("`", trait, "`, ") else "",
         if (scale == "latent") "Latent scale" else "Observed scale",
         if (!is.na(group)) paste0(", ", by, " = ", group) else "")
}

# Point estimate with interval, as "0.312 [0.201, 0.452]".
format_cell <- function(estimate, lower, upper, digits) {
  # Very small or very large numbers (such as prior draws) in e-notation.
  f <- function(v) {
    tiny_or_huge <- !is.na(v) & v != 0 & (abs(v) < 1e-4 | abs(v) >= 1e6)
    out <- trimws(formatC(signif(v, digits), digits = digits, format = "fg"))
    out[tiny_or_huge] <- formatC(v[tiny_or_huge], digits = digits - 1,
                                 format = "e")
    out
  }
  paste0(f(estimate), " [", f(lower), ", ", f(upper), "]")
}

# One row per age, one column per statistic (and fixed-effect handling),
# four columns at a time.
print_wide <- function(block, stats, age_name, digits) {
  ages <- unique(block$age)
  columns <- expand.grid(fixed = unique(block$fixed),
                         stat = intersect(stats, block$stat),
                         stringsAsFactors = FALSE)
  if (!nrow(columns)) return(invisible())
  for (chunk in split(seq_len(nrow(columns)),
                      ceiling(seq_len(nrow(columns)) / 4))) {
    table <- data.frame(row.names = if (all(is.na(ages))) "" else
      paste0(age_name, " = ", ages))
    if (!all(is.na(ages))) table$n <- block$n[match(ages, block$age)]
    for (j in chunk) {
      rows <- block[block$stat == columns$stat[j] &
                      block$fixed == columns$fixed[j], , drop = FALSE]
      rows <- rows[match(ages, rows$age), , drop = FALSE]
      name <- paste0(columns$stat[j],
                     if (columns$fixed[j] == "include") " (incl. fixed)")
      table[[name]] <- format_cell(rows$estimate, rows$lower, rows$upper,
                                   digits)
    }
    print(table, right = FALSE)
  }
  invisible()
}

print_age_correlations <- function(x, info, digits) {
  rows <- x[x$stat == "rG_age", , drop = FALSE]
  for (trait in unique(rows$trait)) {
    for (group in unique(rows$group)) {
      block <- rows[rows$trait == trait & same_group(rows$group, group), ,
                    drop = FALSE]
      ages <- sort(unique(c(block$age, block$age2)))
      R <- matrix(NA_real_, length(ages), length(ages),
                  dimnames = list(ages, ages))
      diag(R) <- 1
      R[cbind(match(block$age2, ages), match(block$age, ages))] <-
        block$estimate
      cat("\nGenetic correlations between ages",
          if (length(info$traits) > 1) paste0(", `", trait, "`"),
          if (!is.na(group)) paste0(", ", info$by, " = ", group),
          " (intervals in the data frame)\n", sep = "")
      print(round(R, digits), na.print = "")
    }
  }
  invisible()
}

# Correlations between groups or between traits, one column per pair, one
# row per age.
print_pair_correlations <- function(x, stat, title, info, digits) {
  rows <- x[x$stat == stat, , drop = FALSE]
  if (!nrow(rows)) return(invisible())
  # Between groups the pairs are groups within each trait; between traits
  # they are trait pairs within each group.
  outer_key <- if (stat == "rG_groups") rows$trait else rows$group
  pair_key <- if (stat == "rG_groups") rows$group else rows$trait
  for (key in unique(outer_key)) {
    block <- rows[same_group(outer_key, key), , drop = FALSE]
    pairs <- pair_key[same_group(outer_key, key)]
    ages <- unique(block$age)
    table <- data.frame(row.names = if (all(is.na(ages))) "" else
      paste0(info$age, " = ", ages))
    for (pair in unique(pairs)) {
      cells <- block[pairs == pair, , drop = FALSE]
      table[[pair]] <- format_cell(cells$estimate, cells$lower, cells$upper,
                                   digits)
      table[[paste("n", pair)]] <- cells$n
    }
    label <- if (is.na(key)) "" else if (stat == "rG_groups" &&
                                         length(info$traits) == 1) "" else
      paste0(", ", if (stat == "rG_groups") "`" else paste0(info$by, " = "),
             key, if (stat == "rG_groups") "`" else "")
    cat("\n", title, label, "\n", sep = "")
    print(table, right = FALSE)
  }
  invisible()
}

#' Variances and correlations of the random regression coefficients
#'
#' The covariance matrices of the polynomial coefficients, as correlations:
#' for a degree-1 model with two sexes, the variance of each sex's intercept
#' and slope, the intercept-slope correlation within each sex, and the
#' cross-sex correlations of intercepts and of slopes. The intercept is the
#' value at the middle of the age range (rescaled age 0); `L1`, `L2` are the
#' Legendre coefficients.
#'
#' @inheritParams rrQG
#' @param which Covariance structures to report: `"animal"` (genetic) and
#'   any permanent-environment structures (`"permanent"`, or
#'   `"permanent:F"` with groups). Default: all of them.
#' @return A data frame with `structure`, `parameter` (`"var[F:L1]"` or
#'   `"r[F:intercept~F:L1]"`), `median`, `mode`, `lower`, `upper`
#'   (HPD interval) and `ess`.
#' @export
#' @examples
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_rr(ped, n_records = 3, ages = 1:4, groups = c("F", "M"),
#'                    VA = diag(c(0.3, 0.3, 0.1, 0.1)))
#' fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
#'                      by = "group", repeated = TRUE,
#'                      nitt = 2000, burnin = 500, thin = 5)
#' rr_coefficients(fit, which = "animal")
rr_coefficients <- function(fit, prob = 0.95, which = NULL) {
  check_fit(fit)
  structures <- fit$structures
  candidates <- structures$name[structures$variable %in%
                                  c("animal", "permanent") &
                                  structures$dim > 1]
  if (is.null(which)) which <- candidates
  unknown <- setdiff(which, candidates)
  if (length(unknown)) {
    stop("No coefficient matrix called ", paste(unknown, collapse = ", "),
         "; choose from ", paste(candidates, collapse = ", "), ".",
         call. = FALSE)
  }
  model <- fit$model
  rows <- list()
  for (name in which) {
    labels <- coefficient_labels(fit, name)
    d <- length(labels)
    draws <- t(vapply(seq_len(nrow(model$VCV)), function(s) {
      K <- draw_covariances(model, s, structures)[[name]]
      R <- stats::cov2cor(K)
      c(diag(K), R[lower.tri(R)])
    }, numeric(d + d * (d - 1) / 2)))
    pairs <- which(lower.tri(diag(d)), arr.ind = TRUE)
    colnames(draws) <- c(paste0("var[", labels, "]"),
                         paste0("r[", labels[pairs[, 2]], "~",
                                labels[pairs[, 1]], "]"))
    medians <- interval_table(draws, prob, "median")
    modes <- interval_table(draws, prob, "mode")
    rows[[name]] <- data.frame(structure = name,
                               parameter = medians$parameter,
                               median = medians$estimate,
                               mode = modes$estimate, lower = medians$lower,
                               upper = medians$upper, ess = medians$ess,
                               stringsAsFactors = FALSE)
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# Labels of the coefficients of a structure, in MCMCglmm's order (trait
# fastest, then group, then degree), such as "y:F:intercept" or "F:L1".
# The trait is named only in joint models.
coefficient_labels <- function(fit, name) {
  degree <- if (name == "animal") fit$age$orders[["genetic"]] else
    fit$age$orders[["permanent"]]
  terms <- c("intercept", if (degree > 0) paste0("L", seq_len(degree)))
  traits <- if (length(fit$traits) > 1) fit$traits else NA
  groups <- if (name == "animal" && !is.null(fit$by)) fit$levels else
    fit$structures$group[fit$structures$name == name]
  grid <- expand.grid(trait = traits, group = groups, term = terms,
                      stringsAsFactors = FALSE)
  apply(grid, 1, function(cell) paste(stats::na.omit(cell), collapse = ":"))
}

# Subsets of a summary are plain data frames: the printed layout needs
# every row.
#' @export
`[.rrQG_summary` <- function(x, ...) {
  as.data.frame(unclass(x), stringsAsFactors = FALSE)[...]
}
