# Model fitting. fit_rr_animal() checks the inputs, builds the MCMCglmm
# formulas and prior, runs the chain and keeps what the summaries need to
# map the variance components back to ages and groups.

#' Fit a random regression animal model
#'
#' Fits an animal model to one or more traits with [MCMCglmm::MCMCglmm()].
#' With
#' `age`, the additive genetic value of each individual, and with
#' `repeated = TRUE` its permanent-environment value, follow a Legendre
#' polynomial in age (a random regression; Kirkpatrick et al. 1990), so
#' variances, heritability and repeatability can change with age.
#'
#' Age is rescaled to \[-1, 1\] over the observed range and the random
#' regression uses normalised Legendre polynomials of that rescaled age.
#' The fixed mean curve uses the same columns. `vignette("rrQG")` shows the
#' MCMCglmm formulas that each option produces.
#'
#' The default chain is for a first look only; check convergence with
#' [rr_diagnostics()] and run longer chains for results.
#'
#' @param data Data frame with one row per record.
#' @param trait Column(s) of `data` holding the trait(s). With several
#'   traits, a joint model estimates genetic, permanent-environment and
#'   residual covariances between them; missing values are allowed.
#' @param pedigree Data frame of id, dam and sire. Columns named `dam` and
#'   `sire` are found by name; otherwise the first three columns are used.
#'   Unknown parents are `0`, `""` or `NA`. Leave `NULL` when you give
#'   `relmat`.
#' @param relmat Instead of a pedigree: a relationship matrix with the ids
#'   as row and column names (such as a genomic relationship matrix), or an
#'   `ape` phylogeny whose tip labels are the ids.
#' @param id Column of `data` holding the individual ids.
#' @param family `"gaussian"`, `"poisson"` (log link) or `"threshold"`
#'   (binary trait, probit link, residual variance fixed at 1). One value,
#'   or one per trait. Traits are fitted in the order Gaussian, Poisson,
#'   threshold.
#' @param offset For Poisson traits, a column of `data` holding each
#'   record's exposure (observation time, area, effort), not its log. The
#'   model adds log(exposure) to the linear predictor of every Poisson
#'   trait, with its coefficient fixed at 1 through the prior (MCMCglmm
#'   ignores `offset()` terms).
#' @param covariates Columns of `data` to fit as fixed effects.
#' @param scale_covariates If `TRUE`, numeric covariates are centred and
#'   scaled before fitting (kept in `fit$covariate_scaling`).
#' @param random Columns of `data` to fit as extra random effects, one
#'   variance each (sample, plate, year). They are not linked to the
#'   pedigree.
#' @param by Column of `data`, usually sex, splitting records into groups
#'   with their own means, genetic curves, permanent-environment curves and
#'   residual variances. Genetic covariances between groups are estimated.
#' @param repeated If `TRUE`, add a permanent-environment effect for
#'   individuals with several records and report repeatability.
#' @param age Numeric column (age, days in milk) for a random regression.
#' @param age_order Degree of the Legendre polynomial: 0 (no change with
#'   age), 1, 2 or 3. Give two values, such as `c(2, 1)`, for different
#'   genetic and permanent-environment degrees.
#' @param age_bin Bin width for `age`, such as 1, 5 or 10. Ages are rounded
#'   to the nearest multiple of `age_bin` before fitting.
#' @param age_mean_order Degree of the fixed mean curve. Default: the
#'   largest of `age_order`, and at least 1.
#' @param age_breaks Break points splitting `age` into classes with their
#'   own residual variances, such as `c(1, 3, 5)`. Not with `by`, which
#'   already gives each group its own residual variance.
#' @param prune If `TRUE`, drop pedigree members that carry no information
#'   ([MCMCglmm::prunePed()]). Results are unchanged.
#' @param drop_incomplete If `TRUE`, drop records with missing values or
#'   ids not in the pedigree; if `FALSE`, stop.
#' @param prior Prior on each covariance matrix of size `d`. `"px"`
#'   (default) is parameter expanded with `alpha.V = 1` and `nu = d + 1`,
#'   which makes every correlation uniform on (-1, 1). `"iw"` is
#'   inverse-Wishart with `nu = d - 1 + 0.002`, so that each variance has
#'   the usual weak inverse-gamma(0.001, 0.001) prior; it ties variances
#'   and correlations together, and in simulations of sex-specific curves
#'   it shrank the genetic correlation between the sexes toward zero and
#'   pushed small variances up. `"px_wide"` is parameter expanded with
#'   `alpha.V = 1000` and `nu = d`, as in many published MCMCglmm scripts;
#'   before seeing data it puts heritability near 0 or 1 and repeatability
#'   near 1, so it matters more in small data sets than `"px"` does.
#'   All use a scale of half the trait variance (1 on the latent scale of
#'   Poisson and threshold traits). Compare priors with [rr_prior_check()].
#'   A list with elements `G` and `R`, written as for [MCMCglmm::MCMCglmm()],
#'   is used as given; its blocks must match the model's terms (see
#'   `fit$structures`, and `fit$prior_spec` of a fit with a named prior).
#'   The offset prior is added to it.
#' @param nitt,burnin,thin MCMC iterations, burn-in and thinning interval.
#' @param progress Show a progress bar? Runs the chain in a background
#'   process and needs 'callr' and 'cli'. Results are the same. Off by
#'   default while knitr runs, so the bar stays out of knitted documents.
#' @param verbose Print MCMCglmm's iteration counter? Ignored with
#'   `progress = TRUE`.
#' @param ... Passed to [MCMCglmm::MCMCglmm()].
#' @return An object of class `rr_animal`: a list with the MCMCglmm fit
#'   (`model`), the variance `structures` in MCMCglmm's order, the `age`
#'   settings, the `offset` settings, the records as fitted
#'   (`model_data`), the `inputs` used to refit, and the `call`.
#' @references
#' Hadfield JD (2010). MCMC methods for multi-response generalized linear
#' mixed models: the MCMCglmm R package. Journal of Statistical Software
#' 33(2):1-22. \doi{10.18637/jss.v033.i02}
#'
#' Kirkpatrick M, Lofsvold D, Bulmer M (1990). Analysis of the inheritance,
#' selection and evolution of growth trajectories. Genetics 124:979-993.
#' \doi{10.1093/genetics/124.4.979}
#' @seealso [rrQG()] for the results, [rr_age_models()] to choose the
#'   polynomial degrees, [rr_diagnostics()] for convergence.
#' @export
#' @examples
#' # A tiny chain, so the example runs in a few seconds.
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_rr(ped, n_records = 3, ages = 1:4)
#' fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
#'                      repeated = TRUE, nitt = 2000, burnin = 500, thin = 5)
#' fit
#' rrQG(fit)
fit_rr_animal <- function(data, trait, pedigree = NULL, relmat = NULL,
                          id = "animal", family = "gaussian",
                          offset = NULL, covariates = NULL,
                          scale_covariates = FALSE, random = NULL, by = NULL,
                          repeated = FALSE, age = NULL, age_order = 1,
                          age_bin = NULL, age_mean_order = NULL,
                          age_breaks = NULL, prune = FALSE,
                          drop_incomplete = FALSE,
                          prior = c("px", "iw", "px_wide"),
                          nitt = 13000, burnin = 3000, thin = 10,
                          progress = interactive() &&
                            !isTRUE(getOption("knitr.in.progress")),
                          verbose = FALSE, ...) {
  # A list is an MCMCglmm prior written by hand (G and R parts).
  user_prior <- if (is.list(prior)) prior else NULL
  prior <- if (is.list(prior)) "user" else match.arg(prior)
  # Keep every input, so rr_age_models() and rr_gelman() can refit the
  # same model.
  inputs <- c(mget(setdiff(names(formals()), "..."), envir = environment()),
              list(...))

  check_arguments(data, trait, id, family, offset, covariates, random, by,
                  age, age_order, age_bin, age_breaks, repeated, list(...))
  check_chain_length(nitt, burnin, thin)
  traits <- order_traits(trait, family)
  if (!is.null(age) && is.null(age_mean_order)) {
    age_mean_order <- max(1, age_order)
  }
  if (!is.null(age) && !age_mean_order %in% 0:3) {
    stop("`age_mean_order` must be 0, 1, 2 or 3.", call. = FALSE)
  }

  relationships <- read_relationships(pedigree, relmat, prune)
  data <- usable_records(data, traits$name,
                         unique(c(covariates, random, by, age, offset)), id,
                         relationships$ids, drop_incomplete)
  for (i in seq_len(nrow(traits))) {
    data[[traits$name[i]]] <- check_trait_values(data[[traits$name[i]]],
                                                 traits$name[i],
                                                 traits$family[i])
  }
  if (!is.null(offset)) check_exposure(data[[offset]], offset)
  check_repeats(data[[id]], repeated)
  if (prune) {
    relationships$pedigree <- prune_pedigree(relationships$pedigree,
                                             data[[id]])
  }

  model_data <- data.frame(animal = data[[id]], stringsAsFactors = FALSE)
  model_data[c(traits$name, covariates, random)] <-
    data[c(traits$name, covariates, random)]
  check_covariates(model_data, covariates,
                   by_values = if (!is.null(by)) data[[by]],
                   scaled = scale_covariates)
  covariate_scaling <- NULL
  if (scale_covariates) {
    scaled <- scale_numeric_columns(model_data, covariates)
    model_data <- scaled$data
    covariate_scaling <- scaled$scaling
  }
  # A second copy of the id, not linked to the pedigree, carries the
  # permanent-environment effect.
  if (repeated) model_data$permanent <- model_data$animal
  if (!is.null(offset)) model_data$log_exposure <- log(data[[offset]])

  age_info <- NULL
  if (!is.null(age)) {
    age_info <- describe_age(data[[age]], age, age_order, age_mean_order,
                             age_bin, age_breaks, repeated)
    legendre <- legendre_basis(age_info$values, age_info)
    for (j in seq_len(age_info$order)) {
      model_data[[paste0("L", j)]] <- legendre[, j + 1]
    }
    if (!is.null(age_breaks)) {
      model_data$age_class <- age_class(age_info$values, age_breaks)
    }
  }

  groups <- NULL
  if (!is.null(by)) {
    groups <- factor(data[[by]])
    if (nlevels(groups) < 2) {
      stop("`by` needs at least two groups.", call. = FALSE)
    }
    model_data[[by]] <- groups
  }

  check_random_levels(model_data, random)
  check_groups(model_data, traits, groups, by)

  layout <- list(traits = traits$name, by = by, levels = levels(groups),
                 orders = if (is.null(age_info)) {
                   c(mean = 0, genetic = 0, permanent = 0)
                 } else age_info$orders,
                 residual_factor = if (!is.null(by)) by else
                   if (!is.null(age_breaks)) "age_class",
                 residual_levels = if (!is.null(by)) levels(groups) else
                   if (!is.null(age_breaks)) age_info$classes)
  structures <- variance_structures(layout, repeated, random)
  formulas <- model_formulas(layout, covariates, has_offset = !is.null(offset),
                             structures)
  fixed_columns <- fixed_effect_columns(formulas$fixed, model_data,
                                        traits$name)
  mcmc_prior <- build_prior(structures, if (is.null(user_prior)) prior else
                              "px", traits, model_data, fixed_columns, layout)
  if (!is.null(user_prior)) {
    mcmc_prior <- use_user_prior(user_prior, mcmc_prior)
  }

  mcmc_args <- c(
    list(fixed = formulas$fixed, random = formulas$random,
         rcov = formulas$residual, family = traits$family, data = model_data,
         prior = mcmc_prior, nitt = nitt, burnin = burnin, thin = thin),
    if (is.null(relationships$ginverse)) {
      list(pedigree = relationships$pedigree)
    } else {
      list(ginverse = list(animal = relationships$ginverse))
    },
    list(...))
  # Draw the chain's seed from the session's random stream, so set.seed()
  # before this call makes the fit reproducible, with or without the
  # background process of the progress bar.
  seed <- sample.int(.Machine$integer.max, 1)
  model <- run_mcmcglmm(mcmc_args, seed, progress = progress,
                        verbose = verbose, scaled = scale_covariates)
  check_model_layout(model, structures, fixed_columns, layout)

  out <- list(model = model, traits = traits$name, family = traits$family,
              structures = structures, layout = layout, age = age_info,
              by = by, levels = levels(groups), groups = groups,
              repeated = repeated, random = random, covariates = covariates,
              covariate_scaling = covariate_scaling,
              offset = if (!is.null(offset)) {
                list(column = offset, exposure = data[[offset]])
              },
              positive_trait = vapply(seq_len(nrow(traits)), function(i) {
                traits$family[i] == "gaussian" &&
                  all(model_data[[traits$name[i]]] > 0, na.rm = TRUE)
              }, logical(1)),
              model_data = model_data, fixed_columns = fixed_columns,
              n_records = nrow(model_data),
              n_individuals = length(unique(model_data$animal)),
              prior = prior, prior_spec = mcmc_prior,
              relationship = relationships$type,
              pedigree = relationships$pedigree,
              ginverse = relationships$ginverse,
              inputs = inputs, call = match.call())
  class(out) <- "rr_animal"
  out
}

# ---- Argument checks -------------------------------------------------------

# Checks of the arguments themselves, before any data are touched.
check_arguments <- function(data, trait, id, family, offset, covariates,
                            random, by, age, age_order, age_bin, age_breaks,
                            repeated, dots) {
  if (!is.data.frame(data)) stop("`data` must be a data frame.", call. = FALSE)
  if (!is.character(trait) || !length(trait) || anyDuplicated(trait)) {
    stop("`trait` must be one or more distinct column names.", call. = FALSE)
  }
  families <- c("gaussian", "poisson", "threshold")
  if (!length(family) %in% c(1, length(trait)) || !all(family %in% families)) {
    stop("`family` must be \"gaussian\", \"poisson\" or \"threshold\", ",
         "once or once per trait.", call. = FALSE)
  }
  check_name(id, "id", null_ok = FALSE)
  check_name(offset, "offset")
  check_name(by, "by")
  check_name(age, "age")
  # MCMCglmm drops offset() terms without a warning, so catch them here.
  if ("offset" %in% names(dots) || any(grepl("offset(", covariates,
                                              fixed = TRUE))) {
    stop("Give the exposure column as `offset = \"column\"`; MCMCglmm ",
         "ignores offset() terms.", call. = FALSE)
  }
  if (!is.null(offset) && !"poisson" %in% family) {
    stop("`offset` is for Poisson traits.", call. = FALSE)
  }
  if (!id %in% names(data)) {
    stop("`data` has no id column `", id, "`; set `id`.", call. = FALSE)
  }
  missing_columns <- setdiff(c(trait, covariates, random, by, age, offset),
                             names(data))
  if (length(missing_columns)) {
    stop("Columns not found in `data`: ",
         paste(missing_columns, collapse = ", "), call. = FALSE)
  }
  reserved <- intersect(c(trait, covariates, random, by),
                        c("animal", "permanent", "units", "log_exposure",
                          "age_class", "trait", "L1", "L2", "L3"))
  if (length(reserved)) {
    stop("Please rename these columns, whose names rrQG uses internally: ",
         paste(reserved, collapse = ", "), call. = FALSE)
  }
  plain <- c(trait, by, random)
  if (any(make.names(plain) != plain)) {
    stop("`trait`, `by` and `random` must be plain R names (letters, digits, dots ",
         "and underscores, not starting with a digit).", call. = FALSE)
  }
  if (!is.null(by) && by %in% c(covariates, random)) {
    stop("`by` cannot also be a covariate or random effect.", call. = FALSE)
  }
  if (is.null(age)) {
    if (!is.null(age_breaks) || !is.null(age_bin) ||
        !isTRUE(all.equal(as.numeric(age_order), 1))) {
      stop("`age_order`, `age_bin` and `age_breaks` need `age`.",
           call. = FALSE)
    }
    return(invisible(TRUE))
  }
  if (age %in% covariates) {
    stop("Leave `age` out of `covariates`; it gets a mean curve.",
         call. = FALSE)
  }
  if (!is.numeric(age_order) || !length(age_order) %in% 1:2 ||
      !all(age_order %in% 0:3)) {
    stop("`age_order` must be one or two of 0, 1, 2, 3.", call. = FALSE)
  }
  if (length(age_order) == 2 && !repeated) {
    stop("A second `age_order` is for the permanent-environment effect; ",
         "set `repeated = TRUE`.", call. = FALSE)
  }
  if (!is.null(age_breaks) && !is.null(by)) {
    stop("`age_breaks` cannot be combined with `by`; each group already ",
         "has its own residual variance.", call. = FALSE)
  }
  invisible(TRUE)
}


# Traits with their families, in the order MCMCglmm fits them: Gaussian,
# then Poisson, then threshold, so the fixed residual variances of
# threshold traits form the last block of each residual matrix.
order_traits <- function(trait, family) {
  family <- rep_len(family, length(trait))
  traits <- data.frame(name = trait, family = family,
                       stringsAsFactors = FALSE)
  rank <- match(traits$family, c("gaussian", "poisson", "threshold"))
  traits <- traits[order(rank), , drop = FALSE]
  rownames(traits) <- NULL
  traits
}

# The pedigree (or relationship matrix) as MCMCglmm needs it, with the ids
# that records may use.
read_relationships <- function(pedigree, relmat, prune) {
  if (is.null(pedigree) == is.null(relmat)) {
    stop("Give either `pedigree` or `relmat`.", call. = FALSE)
  }
  if (!is.null(relmat)) {
    if (prune) stop("`prune` needs a pedigree.", call. = FALSE)
    rel <- check_relmat(relmat)
    return(list(pedigree = NULL, ginverse = rel$Ainv, ids = rel$ids,
                type = rel$type))
  }
  ped <- check_pedigree(pedigree)
  if (all(is.na(ped$dam) & is.na(ped$sire))) {
    stop("`pedigree` has no known parents, so nobody is related and ",
         "heritability cannot be estimated.", call. = FALSE)
  }
  list(pedigree = ped, ginverse = NULL, ids = ped$animal, type = "pedigree")
}

# Pedigree without members that carry no information about the records.
prune_pedigree <- function(pedigree, ids) {
  n_before <- nrow(pedigree)
  pedigree <- MCMCglmm::prunePed(pedigree, keep = unique(ids))
  names(pedigree)[1:3] <- c("animal", "dam", "sire")
  message("Pruned the pedigree from ", n_before, " to ", nrow(pedigree),
          " individuals.")
  pedigree
}

# Records with everything the model needs. With one trait, its value must
# be present; with several, at least one of them (MCMCglmm fills in the
# others). Other records are reported, and dropped when `drop_incomplete`
# is TRUE.
usable_records <- function(data, traits, columns, id, known_ids,
                           drop_incomplete) {
  data[[id]] <- as_id(data[[id]])
  observed <- !is.na(as.matrix(data[traits]))
  problems <- list(
    "no trait value" = rowSums(observed) == 0,
    "missing covariate, random-effect, `by`, `age` or `offset` values" =
      if (length(columns)) !stats::complete.cases(data[columns]) else
        rep(FALSE, nrow(data)),
    "missing id" = is.na(data[[id]]),
    "id not in the pedigree or `relmat`" =
      !is.na(data[[id]]) & !data[[id]] %in% known_ids)
  bad <- Reduce(`|`, problems)
  if (!any(bad)) return(data)
  counts <- vapply(problems, sum, numeric(1))
  counts <- counts[counts > 0]
  detail <- paste0(counts, " with ", names(counts), collapse = "; ")
  if (!drop_incomplete) {
    stop(sum(bad), " of ", nrow(data), " records cannot be used: ", detail,
         ". Set `drop_incomplete = TRUE` to drop them.", call. = FALSE)
  }
  message("Dropped ", sum(bad), " of ", nrow(data), " records: ", detail, ".")
  data <- data[!bad, , drop = FALSE]
  if (nrow(data) == 0) stop("No records left.", call. = FALSE)
  data
}

# A trait as MCMCglmm needs it: counts for Poisson, 0/1 for threshold.
# Missing values stay missing.
check_trait_values <- function(x, trait, family) {
  values <- unique(stats::na.omit(x))
  if (!length(values)) {
    stop("Trait `", trait, "` has no values.", call. = FALSE)
  }
  if (family == "threshold") {
    if (is.logical(x)) x <- as.integer(x)
    if (is.factor(x)) x <- as.integer(x) - 1L
    values <- unique(stats::na.omit(x))
    if (!is.numeric(x) || !all(values %in% c(0, 1))) {
      stop("Threshold trait `", trait, "` must be binary (0/1, logical, or ",
           "a factor with two levels).", call. = FALSE)
    }
    if (length(values) < 2) {
      stop("Threshold trait `", trait, "` has only one category (all ",
           values, ").", call. = FALSE)
    }
    return(x)
  }
  if (!is.numeric(x)) {
    stop("Trait `", trait, "` must be numeric.", call. = FALSE)
  }
  if (family == "poisson" && any(x < 0 | x != round(x), na.rm = TRUE)) {
    stop("Poisson trait `", trait, "` must hold counts (non-negative whole ",
         "numbers).", call. = FALSE)
  }
  if (length(values) < 2) {
    stop("Trait `", trait, "` has the same value (", values[1], ") in every ",
         "record.", call. = FALSE)
  }
  # Counts of rare events can be only 0 and 1; a Gaussian trait with two
  # values is almost always a binary trait.
  if (family == "gaussian" && length(values) < 3) {
    stop("Trait `", trait, "` has only two values; for a binary trait use ",
         "`family = \"threshold\"`.", call. = FALSE)
  }
  x
}

check_exposure <- function(x, offset) {
  if (!is.numeric(x) || any(!is.finite(x)) || any(x <= 0)) {
    stop("`offset` takes exposures (such as observation time), not their ",
         "logs, so `", offset, "` must be positive.", call. = FALSE)
  }
  if (length(unique(x)) == 1) {
    stop("`", offset, "` is the same for every record, so it would only ",
         "shift the intercept; leave out `offset`.", call. = FALSE)
  }
  # Logged exposures are small and fractional, with some below 1. Real
  # exposures can look like that too, so this is a warning only.
  if (max(x) < 5 && min(x) < 1 && any(x != round(x))) {
    warning("Every value of `", offset, "` is below 5 (range ",
            signif(min(x), 3), " to ", signif(max(x), 3), "). If these are ",
            "already logs, pass the exposures themselves.", call. = FALSE)
  }
  invisible(TRUE)
}

check_repeats <- function(ids, repeated) {
  has_repeats <- anyDuplicated(ids) > 0
  if (has_repeats && !repeated) {
    stop("Some individuals have more than one record. Set `repeated = TRUE` ",
         "to add a permanent-environment effect.", call. = FALSE)
  }
  if (repeated && !has_repeats) {
    stop("`repeated = TRUE`, but every individual has a single record.",
         call. = FALSE)
  }
  invisible(TRUE)
}

# Stop on constant or confounded covariates; without scaling, warn about
# covariates nearly collinear with the intercept (such as birth year).
check_covariates <- function(model_data, covariates, by_values = NULL,
                             scaled = FALSE) {
  if (!length(covariates)) return(invisible(TRUE))
  for (v in covariates) {
    if (length(unique(model_data[[v]])) < 2) {
      stop("Covariate `", v, "` has the same value in every record.",
           call. = FALSE)
    }
  }
  numeric_covariates <- covariates[vapply(model_data[covariates], is.numeric,
                                          logical(1))]
  if (!scaled) {
    spread <- vapply(numeric_covariates, function(v) {
      abs(mean(model_data[[v]])) / stats::sd(model_data[[v]])
    }, numeric(1))
    risky <- numeric_covariates[spread > 100]
    if (length(risky)) {
      warning("Covariate(s) ", paste0("`", risky, "`", collapse = ", "),
              " have a large mean for their spread; consider ",
              "`scale_covariates = TRUE`.", call. = FALSE)
    }
  }
  design_data <- model_data[covariates]
  for (v in numeric_covariates) {
    design_data[[v]] <- as.numeric(scale(design_data[[v]]))
  }
  if (!is.null(by_values)) design_data$by_group <- factor(by_values)
  X <- stats::model.matrix(stats::reformulate(names(design_data)),
                           design_data)
  decomposition <- qr(X)
  if (decomposition$rank < ncol(X)) {
    aliased <- colnames(X)[decomposition$pivot[
      seq(decomposition$rank + 1, ncol(X))]]
    stop("The fixed effects are confounded: ",
         paste(aliased, collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

# Centre and scale the numeric columns among `columns`.
scale_numeric_columns <- function(data, columns) {
  scaling <- list()
  for (v in columns) {
    if (!is.numeric(data[[v]])) next
    x <- scale(data[[v]])
    scaling[[v]] <- c(centre = attr(x, "scaled:center"),
                      scale = attr(x, "scaled:scale"))
    data[[v]] <- as.numeric(x)
  }
  list(data = data, scaling = scaling)
}


# Check a prior written by hand against the one built for the model (same
# number and size of G and R blocks), and keep the built fixed-effect
# prior, which holds the offset at 1.
use_user_prior <- function(user_prior, built) {
  block_sizes <- function(blocks) {
    if (!is.null(blocks$V)) blocks <- list(blocks)
    vapply(blocks, function(b) nrow(as.matrix(b$V)), numeric(1))
  }
  for (part in c("G", "R")) {
    expected <- block_sizes(built[[part]])
    given <- block_sizes(user_prior[[part]])
    if (!identical(unname(given), unname(expected))) {
      stop("`prior$", part, "` has blocks of size ",
           paste(given, collapse = ", "), " but the model needs ",
           paste(expected, collapse = ", "), ".", call. = FALSE)
    }
  }
  out <- list(G = user_prior$G, R = user_prior$R)
  if (!is.null(built$B)) out$B <- built$B
  out
}

# MCMCglmm keeps floor((nitt - burnin) / thin) draws; the summaries need at
# least two.
check_chain_length <- function(nitt, burnin, thin) {
  kept <- floor((nitt - burnin) / thin)
  if (kept < 2) {
    stop("The chain keeps ", max(kept, 0), " draws (nitt = ", nitt,
         ", burnin = ", burnin, ", thin = ", thin, "); raise `nitt` or ",
         "lower `thin`.", call. = FALSE)
  }
  invisible(TRUE)
}

# An extra random effect needs several levels, and its variance can only be
# told apart from the residual when some levels have several records.
check_random_levels <- function(model_data, random) {
  for (v in random) {
    counts <- table(model_data[[v]])
    if (length(counts) < 2) {
      stop("Random effect `", v, "` has only one level.", call. = FALSE)
    }
    if (all(counts == 1)) {
      warning("Random effect `", v, "` has one record per level, so its ",
              "variance cannot be told apart from the residual.",
              call. = FALSE)
    }
  }
  invisible(TRUE)
}

# Groups (`by`) with few records, or with no variation in a trait, give
# estimates that mostly reflect the prior.
check_groups <- function(model_data, traits, groups, by) {
  if (is.null(groups)) return(invisible(TRUE))
  for (level in levels(groups)) {
    in_group <- groups == level
    if (sum(in_group) < 20) {
      warning("`", by, "` = ", level, " has ", sum(in_group),
              " records; its estimates will mostly reflect the prior.",
              call. = FALSE)
      next
    }
    for (i in seq_len(nrow(traits))) {
      values <- unique(stats::na.omit(model_data[[traits$name[i]]][in_group]))
      if (length(values) == 1) {
        warning("Trait `", traits$name[i], "` is ", values, " in every ",
                "record with `", by, "` = ", level, "; its estimates there ",
                "will mostly reflect the prior.", call. = FALSE)
      }
    }
  }
  invisible(TRUE)
}
