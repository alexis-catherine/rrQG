# Simulation of pedigrees and longitudinal phenotypes with known parameters.

#' Simulate a pedigree
#'
#' Non-overlapping generations with random mating and nested full- and
#' half-sib families: each generation, `n_sires` sires are each mated to
#' `dams_per_sire` dams.
#'
#' @param n_gen Number of generations after the founders.
#' @param n_per_gen Individuals per generation (founders included).
#' @param n_sires Sires used per generation.
#' @param dams_per_sire Dams mated to each sire.
#' @return A data frame with columns `animal`, `dam`, `sire` and `gen`,
#'   parents before offspring. Founders have `NA` parents.
#' @export
#' @examples
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' head(ped)
simulate_pedigree <- function(n_gen = 4, n_per_gen = 500, n_sires = 50,
                              dams_per_sire = 2) {
  ids <- paste0("g0_", seq_len(n_per_gen))
  pedigree <- data.frame(animal = ids, dam = NA_character_,
                         sire = NA_character_, gen = 0L,
                         stringsAsFactors = FALSE)
  sexes <- sample(c("M", "F"), n_per_gen, replace = TRUE)
  for (g in seq_len(n_gen)) {
    males <- ids[sexes == "M"]
    females <- ids[sexes == "F"]
    if (length(males) < n_sires || length(females) < n_sires * dams_per_sire) {
      stop("Not enough males or females for the mating design; increase ",
           "`n_per_gen` or reduce `n_sires`.", call. = FALSE)
    }
    families <- data.frame(
      sire = rep(sample(males, n_sires), each = dams_per_sire),
      dam = sample(females, n_sires * dams_per_sire))
    per_family <- ceiling(n_per_gen / nrow(families))
    parents <- families[rep(seq_len(nrow(families)), each = per_family), ]
    parents <- parents[seq_len(n_per_gen), ]
    ids <- paste0("g", g, "_", seq_len(n_per_gen))
    pedigree <- rbind(pedigree, data.frame(
      animal = ids, dam = parents$dam, sire = parents$sire, gen = g,
      stringsAsFactors = FALSE))
    sexes <- sample(c("M", "F"), n_per_gen, replace = TRUE)
  }
  rownames(pedigree) <- NULL
  pedigree
}

#' Simulate longitudinal records with known genetic parameters
#'
#' Each individual in `pedigree` gets `n_records` records at distinct ages
#' drawn from `ages`. The latent value of a record is the mean curve plus
#' genetic and permanent-environment curves (Legendre polynomials in age,
#' as in [fit_rr_animal()]), extra random effects and a residual. Poisson
#' traits are counts with that log mean (plus log exposure); threshold
#' traits are 1 when it is above zero.
#'
#' Polynomials use age rescaled to \[-1, 1\] over `range(ages)`. Fits
#' rescale over the ages in the data, so the true coefficient matrices
#' apply to a fit when the records span the same range.
#'
#' @param pedigree Data frame of id, dam and sire.
#' @param n_records Records per individual.
#' @param ages Ages to draw from. `NULL` for no age.
#' @param VA Covariance matrix of the genetic polynomial coefficients
#'   (intercept, then degree 1, 2, ...). With `groups`, group runs fastest:
#'   for two groups and degree 1, the order is (F, M, F:L1, M:L1). A single
#'   number is a variance that does not change with age.
#' @param VPE Covariance matrix of the permanent-environment coefficients,
#'   the same for every group; 0 for none.
#' @param VR Residual variance, one value or one per group. For threshold
#'   traits it must be 1.
#' @param mean Latent mean at the middle of the age range, one value or one
#'   per group.
#' @param age_slope Coefficient of the first Legendre polynomial in the mean
#'   curve.
#' @param family `"gaussian"`, `"poisson"` or `"threshold"`.
#' @param exposure For Poisson traits, a range `c(low, high)` from which each
#'   record's exposure is drawn uniformly. The log exposure is added to the
#'   linear predictor.
#' @param groups Group labels, such as `c("F", "M")`. Individuals are
#'   assigned to them at random, in column `group`.
#' @param random Named variances of extra random effects, such as
#'   `c(sample_id = 0.1)`. Each gets a column of 20 levels assigned to
#'   records at random.
#' @return A data frame with `animal`, `age`, `group`, `exposure` and the
#'   `random` columns where used, and the trait `y`. The true parameters
#'   are in `attr(x, "truth")`.
#' @export
#' @examples
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_rr(ped, n_records = 3, ages = 1:5,
#'                    VA = diag(c(0.3, 0.1)), VPE = diag(c(0.2, 0.05)),
#'                    family = "poisson", exposure = c(1, 10))
#' head(dat)
simulate_rr <- function(pedigree, n_records = 1, ages = NULL,
                        VA = diag(c(0.3, 0.1)), VPE = 0, VR = 0.5,
                        mean = 0, age_slope = 0,
                        family = c("gaussian", "poisson", "threshold"),
                        exposure = NULL, groups = NULL, random = NULL) {
  family <- match.arg(family)
  pedigree <- check_pedigree(pedigree)
  n_groups <- max(1, length(groups))
  VA <- as.matrix(VA)
  VPE <- as.matrix(VPE)
  genetic_order <- nrow(VA) / n_groups - 1
  permanent_order <- nrow(VPE) - 1
  if (genetic_order != round(genetic_order)) {
    stop("`VA` must have (degree + 1) rows per group.", call. = FALSE)
  }
  if (is.null(ages) && (genetic_order > 0 || permanent_order > 0)) {
    stop("Coefficients beyond the intercept need `ages`.", call. = FALSE)
  }
  if (!is.null(ages) && n_records > length(unique(ages))) {
    stop("`n_records` is larger than the number of distinct `ages`.",
         call. = FALSE)
  }
  if (family == "threshold" && any(VR != 1)) {
    stop("Threshold traits need `VR = 1`.", call. = FALSE)
  }
  VR <- rep_len(VR, n_groups)
  mean <- rep_len(mean, n_groups)
  age_slope <- rep_len(age_slope, n_groups)

  # One row per record.
  ids <- pedigree$animal
  records <- data.frame(animal = rep(ids, each = n_records),
                        stringsAsFactors = FALSE)
  group_of <- if (is.null(groups)) rep(1L, length(ids)) else
    sample(n_groups, length(ids), replace = TRUE)
  record_group <- rep(group_of, each = n_records)
  if (!is.null(groups)) records$group <- groups[record_group]
  if (!is.null(ages)) {
    records$age <- as.vector(vapply(ids, function(i) {
      sort(sample(unique(ages), n_records))
    }, numeric(n_records)))
  }

  # Legendre values of each record's age (just the intercept without age).
  max_order <- max(genetic_order, permanent_order, 1)
  info <- list(range = range(if (is.null(ages)) 0:1 else ages),
               order = max_order)
  phi <- if (is.null(ages)) {
    matrix(c(1, rep(0, max_order)), nrow(records), max_order + 1,
           byrow = TRUE)
  } else {
    legendre_basis(records$age, info)
  }

  # Genetic curves: breeding values for every coefficient, correlated
  # through the pedigree.
  breeding <- MCMCglmm::rbv(pedigree[c("animal", "dam", "sire")], VA)
  breeding <- breeding[match(records$animal, pedigree$animal), , drop = FALSE]
  genetic <- numeric(nrow(records))
  for (j in 0:genetic_order) {
    column <- record_group + n_groups * j
    genetic <- genetic + breeding[cbind(seq_len(nrow(records)), column)] *
      phi[, j + 1]
  }

  permanent <- numeric(nrow(records))
  if (any(VPE != 0)) {
    effects <- MASS::mvrnorm(length(ids), rep(0, nrow(VPE)), VPE)
    effects <- matrix(effects, length(ids))[rep(seq_along(ids),
                                                each = n_records), ,
                                            drop = FALSE]
    for (j in 0:permanent_order) {
      permanent <- permanent + effects[, j + 1] * phi[, j + 1]
    }
  }

  extra <- numeric(nrow(records))
  for (effect in names(random)) {
    levels <- sample(20, nrow(records), replace = TRUE)
    records[[effect]] <- paste0(effect, levels)
    extra <- extra + stats::rnorm(20, 0, sqrt(random[[effect]]))[levels]
  }

  latent <- mean[record_group] + age_slope[record_group] * phi[, 2] +
    genetic + permanent + extra +
    stats::rnorm(nrow(records), 0, sqrt(VR[record_group]))
  if (!is.null(exposure)) {
    if (family != "poisson") {
      stop("`exposure` is for Poisson traits.", call. = FALSE)
    }
    records$exposure <- stats::runif(nrow(records), exposure[1], exposure[2])
    latent <- latent + log(records$exposure)
  }
  records$y <- switch(family,
                      gaussian = latent,
                      poisson = stats::rpois(nrow(records), exp(latent)),
                      threshold = as.integer(latent > 0))
  attr(records, "truth") <- list(VA = VA, VPE = VPE, VR = VR, mean = mean,
                                 age_slope = age_slope, random = random,
                                 groups = groups, family = family,
                                 age_range = info$range)
  records
}
