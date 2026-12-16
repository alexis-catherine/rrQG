# Model structure: Legendre polynomials of age, the MCMCglmm formulas and
# the prior.

# ---- Age -------------------------------------------------------------------

# Ages as fitted (binned if asked), their range, and the polynomial degrees
# of the mean curve and of the genetic and permanent-environment curves.
describe_age <- function(age_values, column, age_order, age_mean_order,
                         age_bin, age_breaks, repeated) {
  if (!is.numeric(age_values)) {
    stop("`age` must be a numeric column.", call. = FALSE)
  }
  if (!is.null(age_bin)) {
    if (!is.numeric(age_bin) || length(age_bin) != 1 || !(age_bin > 0)) {
      stop("`age_bin` must be one positive number.", call. = FALSE)
    }
    age_values <- round(age_values / age_bin) * age_bin
  }
  orders <- c(mean = age_mean_order, genetic = age_order[1],
              permanent = if (repeated) age_order[length(age_order)] else 0)
  if (length(unique(age_values)) <= max(orders)) {
    stop("`age` needs at least ", max(orders) + 1, " distinct values for ",
         "polynomials of degree ", max(orders), ".", call. = FALSE)
  }
  warn_thin_age_ends(age_values)
  if (!is.null(age_breaks)) check_age_breaks(age_values, age_breaks)
  list(column = column, values = age_values, range = range(age_values),
       orders = orders, order = max(orders), bin = age_bin,
       breaks = if (!is.null(age_breaks)) sort(age_breaks),
       classes = if (!is.null(age_breaks))
         levels(age_class(age_values, age_breaks)),
       counts = table(age_values))
}

# Few records near the ends of the age range leave the ends of the curves
# to the polynomial alone.
warn_thin_age_ends <- function(a) {
  fifth <- diff(range(a)) / 5
  share <- c(lowest = mean(a <= min(a) + fifth),
             highest = mean(a >= max(a) - fifth))
  thin <- names(share)[share < 0.05]
  if (length(thin)) {
    warning("Under 5% of records in the ", paste(thin, collapse = " and "),
            " fifth of the `age` range.", call. = FALSE)
  }
  invisible(TRUE)
}

check_age_breaks <- function(a, breaks) {
  if (!is.numeric(breaks) || anyNA(breaks) || anyDuplicated(breaks)) {
    stop("`age_breaks` must be distinct numbers.", call. = FALSE)
  }
  classes <- age_class(a, breaks)
  empty <- levels(classes)[table(classes) == 0]
  if (length(empty)) {
    stop("No records in age class(es) ", paste(empty, collapse = ", "),
         "; change `age_breaks`.", call. = FALSE)
  }
  if (min(table(classes)) < 20) {
    warning("Some classes of `age_breaks` have fewer than 20 records; ",
            "their residual variances will be poorly estimated.",
            call. = FALSE)
  }
  invisible(TRUE)
}

# Normalised Legendre polynomials of degree 0 to `info$order` at ages `a`,
# after rescaling the observed age range to [-1, 1], where the polynomials
# are orthogonal. Degree 0 is the constant 1, so the intercept variance is
# the variance at the middle of the age range when higher terms are zero.
legendre_basis <- function(a, info) {
  x <- -1 + 2 * (a - info$range[1]) / diff(info$range)
  polynomials <- cbind(1, x, (3 * x^2 - 1) / 2, (5 * x^3 - 3 * x) / 2)
  normalising <- c(1, sqrt((2 * (1:3) + 1) / 2))
  keep <- seq_len(info$order + 1)
  polynomials[, keep, drop = FALSE] *
    rep(normalising[keep], each = length(a))
}

# Residual age class of each age, labelled like "<1", "1-3", ">=3".
age_class <- function(a, breaks) {
  breaks <- sort(breaks)
  labels <- c(paste0("<", breaks[1]),
              if (length(breaks) > 1) {
                paste0(breaks[-length(breaks)], "-", breaks[-1])
              },
              paste0(">=", breaks[length(breaks)]))
  factor(labels[findInterval(a, breaks) + 1], levels = labels)
}

# ---- Model terms -----------------------------------------------------------

# With one trait, MCMCglmm's formulas are written without `trait` (it
# refuses a one-level trait factor), so every term goes through here:
# "trait:sex" becomes "sex", and a bare "trait" becomes "1".
with_trait <- function(term, multi) {
  if (multi) return(term)
  term <- sub("^trait:", "", sub(":trait(:|$)", "\\1", term))
  ifelse(term == "trait", "1", term)
}

# A random regression term such as "us(trait + trait:L1):animal" or
# "us(sex + sex:L1):animal". `prefix` is what each coefficient is crossed
# with (trait, trait:sex, at.level(sex, "F"):trait). With one trait and
# degree 0 the term is just the variable.
regression_term <- function(variable, order, prefix, multi) {
  base <- with_trait(prefix, multi)
  if (base == "1" && order == 0) return(variable)
  slopes <- if (order > 0) {
    if (base == "1") paste0("L", seq_len(order)) else
      paste0(base, ":L", seq_len(order))
  }
  paste0("us(", paste(c(base, slopes), collapse = " + "), "):", variable)
}

at_level <- function(factor_name, level) {
  paste0("at.level(", factor_name, ", ", deparse(level), ")")
}

# One row per variance structure, in the order MCMCglmm stores them in
# `VCV`: the genetic term, the permanent-environment term(s), extra random
# effects, then one residual structure per residual level. `dim` is the
# size of the covariance matrix, `group` the group of a per-group
# structure, `level` the residual level, and `term` the MCMCglmm formula
# term. Within a matrix, coefficients run trait fastest, then group, then
# polynomial degree.
variance_structures <- function(layout, repeated, random) {
  multi <- length(layout$traits) > 1
  n_traits <- length(layout$traits)
  n_groups <- max(1, length(layout$levels))
  by <- layout$by
  orders <- layout$orders

  row <- function(name, variable, dim, term, group = NA, level = NA) {
    data.frame(name = name, variable = variable, dim = dim, group = group,
               level = level, term = term, stringsAsFactors = FALSE)
  }

  genetic <- row("animal", "animal",
                 n_traits * n_groups * (orders[["genetic"]] + 1),
                 regression_term("animal", orders[["genetic"]],
                                 if (is.null(by)) "trait" else
                                   paste0("trait:", by), multi))

  # An individual belongs to one group, so each group gets its own
  # permanent-environment matrix, with no covariances between groups.
  permanent <- NULL
  if (repeated && is.null(by)) {
    permanent <- row("permanent", "permanent",
                     n_traits * (orders[["permanent"]] + 1),
                     regression_term("permanent", orders[["permanent"]],
                                     "trait", multi))
  } else if (repeated) {
    permanent <- do.call(rbind, lapply(layout$levels, function(level) {
      row(paste0("permanent:", level), "permanent",
          n_traits * (orders[["permanent"]] + 1),
          regression_term("permanent", orders[["permanent"]],
                          paste0(at_level(by, level), ":trait"), multi),
          group = level)
    }))
  }

  extra <- NULL
  for (effect in random) {
    extra <- rbind(extra, row(effect, effect, n_traits,
                              regression_term(effect, 0, "trait", multi)))
  }

  residual <- if (is.null(layout$residual_factor)) {
    row("units", "units", n_traits,
        regression_term("units", 0, "trait", multi))
  } else {
    do.call(rbind, lapply(layout$residual_levels, function(level) {
      row(paste0("units:", level), "units", n_traits,
          regression_term("units", 0,
                          paste0(at_level(layout$residual_factor, level),
                                 ":trait"), multi),
          level = level)
    }))
  }
  rbind(genetic, permanent, extra, residual)
}

# Fixed, random and residual formulas. The fixed part has one mean per
# trait (and group), the covariates, the Legendre mean curve and, with an
# offset, log(exposure), whose coefficients the prior fixes.
model_formulas <- function(layout, covariates, has_offset, structures) {
  multi <- length(layout$traits) > 1
  by <- layout$by
  # What every fixed term is crossed with: trait, sex, trait:sex, or nothing.
  crossed <- with_trait(if (is.null(by)) "trait" else paste0("trait:", by),
                        multi)
  means <- if (crossed == "1") "1" else paste(crossed, "- 1")
  per_trait <- function(term) {
    if (multi) paste0("trait:", term) else term
  }
  mean_order <- layout$orders[["mean"]]
  curve <- NULL
  if (mean_order > 0) {
    curve <- paste0("L", seq_len(mean_order))
    if (crossed != "1") curve <- paste0(crossed, ":", curve)
  }
  rhs <- c(means,
           if (length(covariates)) per_trait(covariates),
           curve,
           if (has_offset) per_trait("log_exposure"))

  response <- if (multi) {
    paste0("cbind(", paste(layout$traits, collapse = ", "), ")")
  } else {
    layout$traits
  }
  is_residual <- structures$variable == "units"
  list(
    fixed = stats::as.formula(paste(response, "~",
                                    paste(rhs, collapse = " + "))),
    random = stats::as.formula(paste("~", paste(structures$term[!is_residual],
                                                collapse = " + "))),
    residual = stats::as.formula(paste("~", paste(structures$term[is_residual],
                                                  collapse = " + "))))
}

# Records in MCMCglmm's long layout: one copy of the records per trait,
# stacked trait by trait, with a factor `trait`.
long_records <- function(model_data, traits) {
  long <- do.call(rbind, lapply(traits, function(trait) {
    copy <- model_data
    copy$trait <- trait
    copy
  }))
  long$trait <- factor(long$trait, levels = traits)
  long
}

# The fixed-effect design matrix as MCMCglmm builds it.
fixed_design <- function(fixed, records) {
  stats::model.matrix(stats::delete.response(stats::terms(fixed)), records)
}

fixed_effect_columns <- function(fixed, model_data, traits) {
  records <- if (length(traits) > 1) long_records(model_data, traits) else
    model_data
  colnames(fixed_design(fixed, records))
}

# ---- Prior -----------------------------------------------------------------

# Prior for MCMCglmm. Every covariance matrix gets a diagonal scale: half
# the trait variance for a Gaussian trait, 1 on the latent scale of a
# Poisson or threshold trait.
build_prior <- function(structures, prior, traits, model_data, fixed_columns,
                        layout) {
  scale <- vapply(seq_len(nrow(traits)), function(i) {
    if (traits$family[i] == "gaussian") {
      stats::var(model_data[[traits$name[i]]], na.rm = TRUE) / 2
    } else {
      1
    }
  }, numeric(1))
  is_threshold <- traits$family == "threshold"
  # Degree of belief nu = d + extra_nu. For "iw", nu = d - 1 + 0.002 makes
  # each variance's marginal prior the usual weak inverse-gamma(0.001,
  # 0.001); for "px", nu = d + 1 gives uniform priors on the correlations.
  extra_nu <- switch(prior, iw = -0.998, px = 1, px_wide = 0)
  is_residual <- structures$variable == "units"

  # Coefficients run trait fastest, so the trait scales repeat.
  G <- lapply(structures$dim[!is_residual], function(d) {
    g <- list(V = diag(rep_len(scale, d), d), nu = d + extra_nu)
    if (prior != "iw") {
      # Threshold traits keep a working variance of 1 in every prior.
      width <- if (prior == "px") 1 else 1000
      g$alpha.mu <- rep(0, d)
      g$alpha.V <- diag(ifelse(rep_len(is_threshold, d), 1, width), d)
    }
    g
  })
  names(G) <- paste0("G", seq_along(G))

  # The residual variance of a threshold trait is not identified, so it is
  # fixed at 1, with the threshold traits as the last block.
  R <- lapply(structures$dim[is_residual], function(d) {
    r <- list(V = diag(scale, d), nu = d + extra_nu)
    if (any(is_threshold)) {
      r$V <- diag(ifelse(is_threshold, 1, scale), d)
      r$fix <- which(is_threshold)[1]
    }
    r
  })
  R <- if (length(R) == 1) R[[1]] else stats::setNames(R, paste0("R", seq_along(R)))

  out <- list(G = G, R = R)
  B <- fixed_effect_prior(fixed_columns, traits, layout,
                          n_variance_terms = length(G) + 1)
  if (!is.null(B)) out$B <- B
  out
}

# Normal prior on the fixed effects, or NULL for MCMCglmm's default.
#
# An offset is a fixed effect whose coefficient is known: 1 for Poisson
# traits, and 0 for any other trait in a joint model. A prior with that
# mean and a tiny variance holds it there, because MCMCglmm has no
# offset() of its own. The other effects then get a flat prior of 1e8
# (MCMCglmm's default is 1e10, which with the tiny offset variance fails
# its positive-definiteness check).
#
# Threshold means get N(0, 1 + number of variance components), which keeps
# them from drifting on the probit scale.
fixed_effect_prior <- function(columns, traits, layout, n_variance_terms) {
  multi <- nrow(traits) > 1
  offset_columns <- if (multi) paste0("trait", traits$name, ":log_exposure")
    else "log_exposure"
  has_offset <- any(offset_columns %in% columns)
  has_threshold <- any(traits$family == "threshold")
  if (!has_offset && !has_threshold) return(NULL)

  mu <- rep(0, length(columns))
  V <- rep(if (has_offset) 1e8 else 1e10, length(columns))
  for (i in seq_len(nrow(traits))) {
    if (traits$family[i] == "threshold") {
      means <- mean_columns(traits$name[i], layout, multi)
      V[columns %in% means] <- 1 + n_variance_terms
    }
    if (has_offset) {
      column <- columns == offset_columns[i]
      mu[column] <- if (traits$family[i] == "poisson") 1 else 0
      V[column] <- 1e-6
    }
  }
  list(mu = mu, V = diag(V, length(columns)))
}

# Fixed-effect columns that are the means of one trait.
mean_columns <- function(trait, layout, multi) {
  by <- layout$by
  if (multi) {
    base <- paste0("trait", trait)
    if (is.null(by)) base else paste0(base, ":", by, layout$levels)
  } else {
    if (is.null(by)) "(Intercept)" else paste0(by, layout$levels)
  }
}
