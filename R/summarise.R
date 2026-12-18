# Posterior summaries. For each posterior draw, the variance components are
# turned into variances at each age (and group), then into heritability,
# repeatability and genetic correlations, on the latent scale and, for
# Poisson and threshold traits, on the observed scale.

#' Posterior distribution of heritability, repeatability and correlations
#'
#' Computes every summary reported by [rrQG()] for each posterior draw of a
#' [fit_rr_animal()] model. [rrQG()] lists the summaries.
#'
#' The variance of a random regression term at age \eqn{t} is
#' \eqn{\phi(t)' K \phi(t)}, where \eqn{K} is the covariance matrix of the
#' polynomial coefficients and \eqn{\phi(t)} the Legendre polynomials at
#' \eqn{t}; covariances between ages, groups or traits use the same form.
#' Genetic correlations are the same on the latent and observed scales,
#' because the observed-scale genetic covariances are the latent ones times
#' one factor per trait and age (de Villemereuil et al. 2016).
#'
#' Fixed effects can be handled two ways, chosen with `fixed_variance`.
#' `"exclude"` conditions on one latent mean: the average fixed-effect
#' prediction of the records (at each age and group), with covariates set to
#' the values in `at` if given. The phenotypic variance is the sum of the
#' variance components. `"include"` treats the spread of the fixed-effect
#' predictions as phenotypic variance too. On the latent scale this adds
#' their variance to the phenotypic variance. On the observed scale the
#' link is not linear, so the observed mean and variances are averaged over
#' the predictions instead (QGglmm's `predict`; de Villemereuil et al.
#' 2016). Give both to get both.
#'
#' With an offset, `exposure` sets the exposure for every record before
#' predicting, so the observed-scale numbers are those of a record observed
#' for that exposure. With `exposure = "observed"`, each record keeps its
#' own exposure, and under `"include"` the spread of exposures counts as
#' phenotypic variance.
#'
#' @param fit An `rr_animal` fit.
#' @param ages For random regression fits, the ages at which to report.
#'   Default: each distinct age if there are at most eight, otherwise six
#'   evenly spaced ages.
#' @param fixed_variance `"exclude"`, `"include"` or both; see Details.
#' @param at Named list of covariate values at which to predict, such as
#'   `list(year = 2010)`. Covariates not named keep their recorded values,
#'   and the predictions are averaged over the records.
#' @param exposure For fits with an offset: the exposure at which to report,
#'   or `"observed"` for each record's own. Default: the median exposure.
#' @param random_variance `"include"` counts the extra random effects of
#'   `random` (such as sample or plate) in the phenotypic variance on both
#'   scales; `"exclude"` leaves them out of it, for heritability among
#'   records of the same sample.
#' @param observed If `TRUE`, add observed-scale summaries for Poisson and
#'   threshold traits (needs QGglmm). Ignored for Gaussian traits.
#' @param n_predict With `fixed_variance = "include"`, the number of
#'   fixed-effect predictions passed to QGglmm per group and age, taken as
#'   evenly spaced quantiles of the records' predictions. Default: all.
#' @param n_draws Number of evenly spaced posterior draws to use. Default:
#'   all.
#' @param cores Number of forked processes for the loop over draws (one on
#'   Windows). Results do not depend on it.
#' @return A [coda::mcmc] object, one row per posterior draw used and one
#'   column per summary. `attr(x, "parameters")` describes each column
#'   (statistic, trait, group, age, fixed-effect handling, scale), and the settings
#'   are attributes too.
#' @references
#' de Villemereuil P, Schielzeth H, Nakagawa S, Morrissey M (2016). General
#' methods for evolutionary quantitative genetic inference from generalized
#' mixed models. Genetics 204:1281-1294. \doi{10.1534/genetics.115.186536}
#' @seealso [rrQG()].
#' @export
#' @examples
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_rr(ped, n_records = 3, ages = 1:4)
#' fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
#'                      repeated = TRUE, nitt = 2000, burnin = 500, thin = 5)
#' post <- rr_posterior(fit, ages = c(1, 4))
#' # Posterior probability that h2 is higher at age 4 than at age 1
#' mean(post[, "h2[age=4]"] > post[, "h2[age=1]"])
rr_posterior <- function(fit, ages = NULL, fixed_variance = "exclude",
                         at = NULL, exposure = NULL,
                         random_variance = c("include", "exclude"),
                         observed = TRUE, n_predict = NULL, n_draws = NULL,
                         cores = getOption("mc.cores", 1L)) {
  check_fit(fit)
  if (!length(fixed_variance) ||
      !all(fixed_variance %in% c("exclude", "include"))) {
    stop("`fixed_variance` must be \"exclude\", \"include\" or both.",
         call. = FALSE)
  }
  fixed_variance <- unique(fixed_variance)
  random_variance <- match.arg(random_variance)
  observed <- isTRUE(observed) && any(fit$family != "gaussian")
  if (observed && !requireNamespace("QGglmm", quietly = TRUE)) {
    stop("Observed-scale summaries need the QGglmm package; install it or ",
         "set `observed = FALSE`.", call. = FALSE)
  }
  ages <- report_ages(fit, ages)
  exposure <- report_exposure(fit, exposure)
  groups <- if (is.null(fit$by)) NA_character_ else fit$levels

  # One design matrix per trait, group and age: the records' fixed-effect
  # columns, with the age curve, covariates in `at`, and exposure replaced.
  cells <- expand.grid(trait = seq_along(fit$traits), group = groups,
                       age = ages, stringsAsFactors = FALSE)
  designs <- lapply(seq_len(nrow(cells)), function(i) {
    prediction_design(fit, cells$trait[i], cells$group[i], cells$age[i], at,
                      exposure)
  })

  model <- fit$model
  n_samples <- nrow(model$VCV)
  draws <- if (is.null(n_draws)) seq_len(n_samples) else
    unique(round(seq(1, n_samples, length.out = min(n_draws, n_samples))))
  n_fixed <- length(fit$fixed_columns)

  one_draw <- function(s) {
    V <- draw_covariances(model, s, fit$structures)
    beta <- model$Sol[s, seq_len(n_fixed)]
    rows <- list()
    for (i in seq_len(nrow(cells))) {
      trait <- cells$trait[i]
      components <- components_at(fit, V, trait, cells$group[i], cells$age[i])
      in_vp <- phenotypic_components(components, random_variance)
      predictions <- as.numeric(designs[[i]] %*% beta)
      family <- fit$family[trait]
      for (fixed in fixed_variance) {
        stats <- latent_stats(components, in_vp, predictions, fixed,
                              fit$random, fit$positive_trait[trait])
        if (observed && family != "gaussian") {
          stats <- rbind(stats, observed_stats(components, in_vp, predictions,
                                               fixed, family, n_predict))
        }
        rows[[length(rows) + 1]] <- data.frame(
          trait = fit$traits[trait], group = cells$group[i],
          age = cells$age[i], age2 = NA_real_, fixed = fixed, stats,
          stringsAsFactors = FALSE)
      }
    }
    rows <- c(rows, list(age_correlations(fit, V, groups, ages),
                         group_correlations(fit, V, groups, ages),
                         trait_correlations(fit, V, groups, ages)))
    do.call(rbind, rows)
  }

  per_draw <- run_parallel(length(draws), function(i) one_draw(draws[i]),
                           cores)
  parameters <- per_draw[[1]][setdiff(names(per_draw[[1]]), "value")]
  rownames(parameters) <- NULL
  parameters$parameter <- parameter_labels(parameters, fit)
  values <- do.call(rbind, lapply(per_draw, function(d) d$value))
  colnames(values) <- parameters$parameter

  out <- coda::mcmc(values)
  attr(out, "parameters") <- parameters
  attr(out, "ages") <- ages
  attr(out, "fixed_variance") <- fixed_variance
  attr(out, "at") <- at
  attr(out, "exposure") <- exposure
  attr(out, "random_variance") <- random_variance
  attr(out, "n_predict") <- n_predict
  out
}

# ---- Settings --------------------------------------------------------------

# Ages at which to report, or NA for a fit without age.
report_ages <- function(fit, ages) {
  info <- fit$age
  if (is.null(info)) {
    if (!is.null(ages)) stop("`ages` needs a fit with `age`.", call. = FALSE)
    return(NA_real_)
  }
  if (is.null(ages)) {
    seen <- sort(unique(info$values))
    ages <- if (length(seen) <= 8) seen else
      signif(seq(info$range[1], info$range[2], length.out = 6), 3)
  }
  if (!is.numeric(ages) || anyNA(ages)) {
    stop("`ages` must be numbers.", call. = FALSE)
  }
  ages <- sort(unique(ages))
  outside <- ages < info$range[1] | ages > info$range[2]
  if (any(outside)) {
    warning("Ages outside the observed range (", info$range[1], " to ",
            info$range[2], ") are extrapolations: ",
            paste(ages[outside], collapse = ", "), call. = FALSE)
  }
  ages
}

# Exposure at which to report: one number, "observed", or NULL without an
# offset.
report_exposure <- function(fit, exposure) {
  if (is.null(fit$offset)) {
    if (!is.null(exposure)) {
      stop("`exposure` needs a fit with an `offset`.", call. = FALSE)
    }
    return(NULL)
  }
  if (is.null(exposure)) return(stats::median(fit$offset$exposure))
  if (identical(exposure, "observed")) return(exposure)
  if (!is.numeric(exposure) || length(exposure) != 1 || !(exposure > 0)) {
    stop("`exposure` must be one positive number or \"observed\".",
         call. = FALSE)
  }
  exposure
}

# Fixed-effect design matrix of one trait's records in one group at one
# age: each record's age columns are set to the Legendre values at `age`,
# covariates named in `at` to the given values, and log(exposure) to the
# chosen exposure. Rows are the records with a value for the trait.
prediction_design <- function(fit, trait, group, age, at, exposure) {
  records <- fit$model_data
  keep <- !is.na(records[[fit$traits[trait]]])
  if (!is.na(group)) keep <- keep & records[[fit$by]] == group
  records <- records[keep, , drop = FALSE]
  if (!is.na(age)) {
    phi <- legendre_basis(age, fit$age)
    for (j in seq_len(fit$age$order)) {
      records[[paste0("L", j)]] <- phi[1, j + 1]
    }
  }
  records <- set_covariates(records, at, fit)
  if (!is.null(exposure) && !identical(exposure, "observed")) {
    records$log_exposure <- log(exposure)
  }
  if (length(fit$traits) > 1) {
    records$trait <- factor(fit$traits[trait], levels = fit$traits)
  }
  X <- fixed_design(fit$model$Fixed$formula, records)
  X[, fit$fixed_columns, drop = FALSE]
}

# Records with the covariates named in `at` set to the given values, on the
# scale used for fitting.
set_covariates <- function(records, at, fit) {
  if (is.null(at)) return(records)
  if (!is.list(at) || is.null(names(at)) ||
      !all(names(at) %in% fit$covariates)) {
    stop("`at` must be a named list of covariates of the fit (",
         paste(fit$covariates, collapse = ", "), ").", call. = FALSE)
  }
  for (v in names(at)) {
    value <- at[[v]]
    if (length(value) != 1) {
      stop("`at` must give one value per covariate.", call. = FALSE)
    }
    if (is.factor(records[[v]]) || is.character(records[[v]])) {
      if (!as.character(value) %in% unique(as.character(fit$model_data[[v]]))) {
        stop("`", value, "` is not a level of `", v, "`.", call. = FALSE)
      }
      records[[v]][] <- as.character(value)
    } else {
      scaling <- fit$covariate_scaling[[v]]
      if (!is.null(scaling)) {
        value <- (value - scaling[["centre"]]) / scaling[["scale"]]
      }
      records[[v]] <- value
    }
  }
  records
}

# ---- Variance components at one age ---------------------------------------

# Legendre values at one age (just the intercept for a fit without age).
legendre_at <- function(fit, age) {
  if (is.na(age)) return(1)
  legendre_basis(age, fit$age)[1, ]
}

# Variance components of one trait in one group at one age, from the
# covariance matrices of one draw: genetic (VA), permanent environment
# (VPE), one per extra random effect, and residual (VR).
components_at <- function(fit, V, trait, group, age) {
  phi <- legendre_at(fit, age)
  index <- genetic_index(fit, trait, group)
  out <- c(VA = curve_covariance(V$animal, phi, index, index))
  if (fit$repeated) {
    name <- if (is.na(group)) "permanent" else paste0("permanent:", group)
    index <- permanent_index(fit, trait)
    out["VPE"] <- curve_covariance(V[[name]], phi, index, index)
  }
  for (effect in fit$random) {
    out[paste0("V_", effect)] <- V[[effect]][trait, trait]
  }
  out["VR"] <- V[[residual_name(fit, group, age)]][trait, trait]
  out
}

# Covariance at one age between the coefficients `index_1` and `index_2` of
# covariance matrix K: phi' K[index_1, index_2] phi. With the same indices
# it is a variance.
curve_covariance <- function(K, phi, index_1, index_2) {
  phi <- phi[seq_along(index_1)]
  as.numeric(t(phi) %*% K[index_1, index_2, drop = FALSE] %*% phi)
}

# Positions of one trait's coefficients in one group's genetic matrix.
# They run trait fastest, then group, then degree.
genetic_index <- function(fit, trait, group) {
  n_traits <- length(fit$traits)
  n_groups <- max(1, length(fit$levels))
  degree <- if (is.null(fit$age)) 0 else fit$age$orders[["genetic"]]
  g <- if (is.na(group)) 1 else match(group, fit$levels)
  trait + n_traits * (g - 1) + n_traits * n_groups * (0:degree)
}

# Positions of one trait's coefficients in a permanent-environment matrix.
permanent_index <- function(fit, trait) {
  degree <- if (is.null(fit$age)) 0 else fit$age$orders[["permanent"]]
  trait + length(fit$traits) * (0:degree)
}

# The residual structure that applies: the group's, the age class's, or the
# only one.
residual_name <- function(fit, group, age) {
  if (!is.na(group)) return(paste0("units:", group))
  if (!is.null(fit$age$breaks)) {
    return(paste0("units:", as.character(age_class(age, fit$age$breaks))))
  }
  "units"
}

# ---- Latent and observed scale --------------------------------------------

# Names of the components that make up the phenotypic variance.
phenotypic_components <- function(components, random_variance) {
  extra <- startsWith(names(components), "V_")
  if (random_variance == "exclude") names(components)[!extra] else
    names(components)
}

# Latent-scale summaries from the variance components and the records'
# fixed-effect predictions.
latent_stats <- function(components, in_vp, predictions, fixed, random,
                         positive_trait) {
  VA <- components[["VA"]]
  VP <- sum(components[in_vp])
  VF <- if (fixed == "include") population_variance(predictions) else 0
  out <- c(mean = mean(predictions), components)
  if (fixed == "include") out["VF"] <- VF
  out["VP"] <- VP + VF
  out["h2"] <- VA / (VP + VF)
  if ("VPE" %in% names(components)) {
    out["rep"] <- (VA + components[["VPE"]]) / (VP + VF)
  }
  for (effect in random) {
    out[paste0("share_", effect)] <- components[[paste0("V_", effect)]] /
      (VP + VF)
  }
  # Mean-standardised evolvability (Houle 1992), for traits on a ratio
  # scale.
  if (fixed == "exclude" && positive_trait) {
    out["IA"] <- VA / mean(predictions)^2
    out["CVA"] <- 100 * sqrt(VA) / mean(predictions)
  }
  data.frame(stat = names(out), scale = "latent", value = unname(out),
             stringsAsFactors = FALSE)
}

# Variance of the predictions, dividing by n: they are the whole population
# of records, not a sample.
population_variance <- function(x) mean((x - mean(x))^2)

# Observed-scale summaries with QGglmm. "exclude" conditions on the mean
# latent prediction; "include" averages over the predictions (QGglmm's
# `predict`), so their spread is part of the observed variance.
observed_stats <- function(components, in_vp, predictions, fixed, family,
                           n_predict = NULL) {
  model <- if (family == "poisson") "Poisson.log" else "binom1.probit"
  VA <- components[["VA"]]
  latent_VP <- sum(components[in_vp])
  # For the probit model QGglmm adds the residual variance of 1 itself.
  if (family == "threshold") latent_VP <- latent_VP - components[["VR"]]
  mu <- if (fixed == "exclude") mean(predictions)
  predict <- if (fixed == "include") spread_predictions(predictions, n_predict)

  genetic <- QGglmm::QGparams(mu = mu, predict = predict, var.a = VA,
                              var.p = latent_VP, model = model,
                              verbose = FALSE)
  out <- c(mean_obs = genetic$mean.obs, VP_obs = genetic$var.obs,
           VA_obs = genetic$var.a.obs, h2_obs = genetic$h2.obs)
  if ("VPE" %in% names(components)) {
    # For binom1.probit, QGicc() warns on every call that part of its
    # answer comes from an integral; that is expected, not a problem.
    individual <- withCallingHandlers(
      QGglmm::QGicc(mu = mu, predict = predict,
                    var.comp = VA + components[["VPE"]],
                    var.p = latent_VP, model = model, verbose = FALSE),
      warning = function(w) {
        if (grepl("not totally", conditionMessage(w))) {
          invokeRestart("muffleWarning")
        }
      })
    out["rep_obs"] <- individual$icc.obs
  }
  if (family == "poisson" && fixed == "exclude") {
    out["IA_obs"] <- out[["VA_obs"]] / out[["mean_obs"]]^2
  }
  data.frame(stat = names(out), scale = "observed", value = unname(out),
             stringsAsFactors = FALSE)
}

# All predictions, or `n_predict` evenly spaced quantiles of them, which
# keeps QGglmm fast for large data without random subsampling.
spread_predictions <- function(predictions, n_predict = NULL) {
  if (is.null(n_predict) || n_predict >= length(predictions)) {
    return(predictions)
  }
  probabilities <- (seq_len(n_predict) - 0.5) / n_predict
  as.numeric(stats::quantile(predictions, probabilities, type = 1))
}

# ---- Genetic correlations --------------------------------------------------

correlation_rows <- function(trait, group, age, age2, stat, value) {
  data.frame(trait = trait, group = group, age = age, age2 = age2,
             fixed = NA_character_, stat = stat, scale = "both",
             value = value, stringsAsFactors = FALSE)
}

# Genetic correlation of each trait between every pair of ages, within
# each group.
age_correlations <- function(fit, V, groups, ages) {
  if (is.null(fit$age) || fit$age$orders[["genetic"]] == 0 ||
      length(ages) < 2) {
    return(NULL)
  }
  pairs <- utils::combn(length(ages), 2)
  rows <- list()
  for (trait in seq_along(fit$traits)) {
    for (group in groups) {
      index <- genetic_index(fit, trait, group)
      Phi <- legendre_basis(ages, fit$age)[, seq_along(index), drop = FALSE]
      R <- stats::cov2cor(Phi %*% V$animal[index, index] %*% t(Phi))
      rows[[length(rows) + 1]] <- correlation_rows(
        fit$traits[trait], group, ages[pairs[1, ]], ages[pairs[2, ]],
        "rG_age", R[t(pairs)])
    }
  }
  do.call(rbind, rows)
}

# Genetic correlation between two sets of coefficients at one age.
correlation_at <- function(K, phi, index_1, index_2) {
  curve_covariance(K, phi, index_1, index_2) /
    sqrt(curve_covariance(K, phi, index_1, index_1) *
           curve_covariance(K, phi, index_2, index_2))
}

# Genetic correlation of each trait between groups (such as the sexes) at
# each age.
group_correlations <- function(fit, V, groups, ages) {
  if (length(groups) < 2) return(NULL)
  pairs <- utils::combn(length(groups), 2)
  rows <- list()
  for (trait in seq_along(fit$traits)) {
    for (age in ages) {
      phi <- legendre_at(fit, age)
      for (p in seq_len(ncol(pairs))) {
        g1 <- groups[pairs[1, p]]
        g2 <- groups[pairs[2, p]]
        r <- correlation_at(V$animal, phi, genetic_index(fit, trait, g1),
                            genetic_index(fit, trait, g2))
        rows[[length(rows) + 1]] <- correlation_rows(
          fit$traits[trait], paste0(g1, "~", g2), age, NA_real_,
          "rG_groups", r)
      }
    }
  }
  do.call(rbind, rows)
}

# Genetic correlation between every pair of traits, in each group at each
# age.
trait_correlations <- function(fit, V, groups, ages) {
  if (length(fit$traits) < 2) return(NULL)
  pairs <- utils::combn(length(fit$traits), 2)
  rows <- list()
  for (group in groups) {
    for (age in ages) {
      phi <- legendre_at(fit, age)
      for (p in seq_len(ncol(pairs))) {
        t1 <- pairs[1, p]
        t2 <- pairs[2, p]
        r <- correlation_at(V$animal, phi, genetic_index(fit, t1, group),
                            genetic_index(fit, t2, group))
        rows[[length(rows) + 1]] <- correlation_rows(
          paste0(fit$traits[t1], "~", fit$traits[t2]), group, age, NA_real_,
          "rG_traits", r)
      }
    }
  }
  do.call(rbind, rows)
}

# ---- Labels ----------------------------------------------------------------

# Column names such as "h2", "h2[y, F, age=3]" or "h2[age=3, incl. fixed]".
# The trait is named only in joint models.
parameter_labels <- function(parameters, fit) {
  age_name <- if (is.null(fit$age)) "age" else fit$age$column
  multi <- length(fit$traits) > 1
  vapply(seq_len(nrow(parameters)), function(i) {
    p <- parameters[i, ]
    parts <- character()
    if (multi || p$stat == "rG_traits") parts <- c(parts, p$trait)
    if (!is.na(p$group)) parts <- c(parts, p$group)
    if (!is.na(p$age2)) {
      parts <- c(parts, paste0(age_name, "=", p$age, "~", p$age2))
    } else if (!is.na(p$age)) {
      parts <- c(parts, paste0(age_name, "=", p$age))
    }
    if (identical(p$fixed, "include")) parts <- c(parts, "incl. fixed")
    if (length(parts)) {
      paste0(p$stat, "[", paste(parts, collapse = ", "), "]")
    } else {
      p$stat
    }
  }, character(1))
}

# Run `f(i)` for i in seq_len(n), in parallel where possible. Forking is
# not available on Windows, so there it runs one at a time.
run_parallel <- function(n, f, cores = 1) {
  cores <- max(1, min(n, cores), na.rm = TRUE)
  if (cores == 1 || .Platform$OS.type == "windows") {
    return(lapply(seq_len(n), f))
  }
  out <- parallel::mclapply(seq_len(n), f, mc.cores = cores,
                            mc.set.seed = FALSE)
  failed <- vapply(out, inherits, logical(1), "try-error")
  if (any(failed)) {
    stop("A parallel job failed: ",
         conditionMessage(attr(out[[which(failed)[1]]], "condition")),
         call. = FALSE)
  }
  out
}
