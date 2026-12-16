# Plots of rrQG() summaries, in base graphics, and tidy() methods for users
# who prefer ggplot2.

#' Plot heritability, repeatability and variances by age
#'
#' `type = "age"` draws one panel per statistic, with the estimate by age
#' and its interval as a ribbon, one colour per group. Correlations between
#' groups (`"rG_groups"`) and traits (`"rG_traits"`) can be panels too;
#' they are drawn only at ages where both groups (or traits) have records.
#' `type = "partition"` draws the share of phenotypic variance of each
#' component at one age, as stacked bars per group.
#'
#' For your own figures, `as.data.frame(x)` (or `tidy(x)` with 'generics')
#' gives the same numbers.
#'
#' @param x An `rrQG_summary` from [rrQG()].
#' @param type `"age"` or `"partition"`.
#' @param stats Statistics to draw with `type = "age"`, such as
#'   `c("VA", "h2", "rep", "h2_obs", "rG_groups")`.
#' @param trait Trait to draw, for joint models. Default: the first.
#' @param fixed Fixed-effect handling to draw, when the summary has both.
#' @param age For `type = "partition"`, the age at which to partition.
#'   Default: the middle of the ages in `x`.
#' @param colours Colours, one per group (named by group to match them).
#'   Default: the Okabe-Ito palette.
#' @param show_n Print the number of individuals at each age along the top
#'   of each panel.
#' @param ... Passed to [graphics::plot.default()].
#' @return `x`, invisibly.
#' @export
#' @examples
#' set.seed(1)
#' ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
#' dat <- simulate_rr(ped, n_records = 3, ages = 1:4, VPE = diag(0.1, 2))
#' fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
#'                      repeated = TRUE, nitt = 2000, burnin = 500, thin = 5)
#' s <- rrQG(fit)
#' plot(s, stats = c("VA", "h2", "rep"))
#' plot(s, type = "partition")
plot.rrQG_summary <- function(x, type = c("age", "partition"),
                              stats = c("VA", "h2", "rep"), trait = NULL,
                              fixed = NULL, age = NULL, colours = NULL,
                              show_n = TRUE, ...) {
  type <- match.arg(type)
  info <- attr(x, "fit_info")
  if (is.null(trait)) trait <- info$traits[1]
  if (!trait %in% info$traits) {
    stop("`trait` must be one of ", paste(info$traits, collapse = ", "), ".",
         call. = FALSE)
  }
  if (is.null(fixed)) fixed <- attr(x, "fixed_variance")[1]
  rows <- x[(x$trait == trait | grepl(paste0("(^|~)", trait, "($|~)"),
                                      x$trait)) &
              (is.na(x$fixed) | x$fixed == fixed), , drop = FALSE]
  if (type == "age") {
    if (is.null(info$age)) {
      stop("`type = \"age\"` needs a random regression fit; use ",
           "`type = \"partition\"`.", call. = FALSE)
    }
    plot_by_age(rows, stats, info, colours, show_n, ...)
  } else {
    plot_partition(rows, age, info, colours, ...)
  }
  invisible(x)
}

okabe_ito <- function(n) {
  palette <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9",
               "#D55E00", "#F0E442", "#000000")
  rep_len(palette, n)
}

# One colour per series, from `colours` (matched by name if named) or the
# Okabe-Ito palette.
series_colours <- function(series, colours) {
  if (is.null(colours)) return(stats::setNames(okabe_ito(length(series)),
                                               series))
  if (!is.null(names(colours))) {
    missing <- setdiff(series, names(colours))
    if (length(missing)) {
      stop("`colours` has no colour for ", paste(missing, collapse = ", "),
           ".", call. = FALSE)
    }
    return(colours[series])
  }
  stats::setNames(rep_len(colours, length(series)), series)
}

stat_labels <- c(
  VA = "Additive genetic variance", VPE = "Permanent-environment variance",
  VR = "Residual variance", VP = "Phenotypic variance", VF =
    "Fixed-effect variance", h2 = "Heritability", rep = "Repeatability",
  mean = "Latent mean", mean_obs = "Mean (observed scale)",
  VA_obs = "Additive genetic variance (observed)",
  VP_obs = "Phenotypic variance (observed)",
  h2_obs = "Heritability (observed)", rep_obs = "Repeatability (observed)",
  rG_groups = "Genetic correlation between groups",
  rG_traits = "Genetic correlation between traits")

plot_by_age <- function(rows, stats, info, colours, show_n, ...) {
  available <- unique(rows$stat)
  unknown <- setdiff(stats, available)
  if (length(unknown)) {
    stop("Not in the summary: ", paste(unknown, collapse = ", "),
         ". Available: ", paste(setdiff(available, "rG_age"), collapse = ", "),
         ".", call. = FALSE)
  }
  n_panels <- length(stats)
  n_columns <- min(3, n_panels)
  old <- graphics::par(mfrow = c(ceiling(n_panels / n_columns), n_columns),
                       mar = c(3.5, 4, 2.5, 1), mgp = c(2, 0.5, 0), las = 1,
                       tcl = -0.3)
  on.exit(graphics::par(old))
  for (stat in stats) {
    block <- rows[rows$stat == stat, , drop = FALSE]
    # Correlations between groups or traits only where both have records.
    if (stat %in% c("rG_groups", "rG_traits")) block <- block[block$n > 0, ]
    series <- unique(if (stat == "rG_traits") block$trait else block$group)
    series_key <- if (stat == "rG_traits") block$trait else block$group
    cols <- series_colours(ifelse(is.na(series), "all", series),
                           if (stat %in% c("rG_groups", "rG_traits") &&
                               !is.null(names(colours))) NULL else colours)
    ylim <- range(c(block$lower, block$upper), na.rm = TRUE)
    if (!stat %in% c("rG_groups", "rG_traits", "mean")) {
      ylim[1] <- min(0, ylim[1])
    }
    if (show_n) ylim[2] <- ylim[2] + 0.1 * diff(ylim)
    graphics::plot.default(NA, xlim = range(block$age), ylim = ylim,
                           xlab = info$age, ylab = "", bty = "l", ...)
    graphics::title(main = if (stat %in% names(stat_labels)) {
      stat_labels[[stat]]
    } else stat, font.main = 1, cex.main = 0.95)
    for (i in seq_along(series)) {
      r <- block[same_group(series_key, series[i]), , drop = FALSE]
      r <- r[order(r$age), ]
      colour <- cols[[i]]
      graphics::polygon(c(r$age, rev(r$age)), c(r$lower, rev(r$upper)),
                        col = grDevices::adjustcolor(colour, 0.2),
                        border = NA)
      graphics::lines(r$age, r$estimate, col = colour, lwd = 2)
      graphics::points(r$age, r$estimate, col = colour, pch = 19)
      if (show_n) {
        graphics::text(r$age, ylim[2] - i * 0.04 * diff(ylim), r$n,
                       cex = 0.65, col = colour)
      }
    }
    if (length(series) > 1 || !all(is.na(series))) {
      graphics::legend("topleft", legend = series, col = cols, lwd = 2,
                       pch = 19, bty = "n", cex = 0.75, inset = c(0, 0.12))
    }
  }
}

# Share of the phenotypic variance of each component at one age, one bar
# per group.
plot_partition <- function(rows, age, info, colours, ...) {
  ages <- sort(unique(rows$age))
  if (is.null(age)) age <- ages[ceiling(length(ages) / 2)]
  if (!all(is.na(ages)) && !age %in% ages) {
    stop("`age` must be one of the ages in the summary: ",
         paste(ages, collapse = ", "), ".", call. = FALSE)
  }
  at_age <- rows[rows$scale == "latent" &
                   (is.na(rows$age) | rows$age == age), , drop = FALSE]
  components <- intersect(c("VA", "VPE",
                            grep("^V_", unique(at_age$stat), value = TRUE),
                            "VF", "VR"), at_age$stat)
  groups <- unique(at_age$group)
  shares <- vapply(groups, function(g) {
    block <- at_age[same_group(at_age$group, g), , drop = FALSE]
    values <- block$estimate[match(components, block$stat)]
    values / sum(values)
  }, numeric(length(components)))
  shares <- matrix(shares, nrow = length(components),
                   dimnames = list(components,
                                   ifelse(is.na(groups), "", groups)))
  names_shown <- c(VA = "Genetic", VPE = "Permanent environment",
                   VF = "Fixed effects", VR = "Residual")
  labels <- ifelse(components %in% names(names_shown),
                   names_shown[components], sub("^V_", "", components))
  cols <- series_colours(components, colours)
  old <- graphics::par(mar = c(3.5, 4, 2.5, 10), las = 1, xpd = NA)
  on.exit(graphics::par(old))
  graphics::barplot(shares, col = cols, border = NA, ylim = c(0, 1),
                    ylab = "Share of phenotypic variance",
                    main = if (is.na(age)) "" else
                      paste0(info$age, " = ", age),
                    font.main = 1, cex.main = 0.95, ...)
  graphics::legend("topright", inset = c(-0.45, 0), legend = rev(labels),
                   fill = rev(cols), border = NA, bty = "n", cex = 0.8)
  invisible(shares)
}

#' Tidy an rrQG summary
#'
#' @param x An `rrQG_summary` from [rrQG()].
#' @param ... Ignored.
#' @return A data frame (a tibble if 'tibble' is installed) with one row
#'   per summary.
#' @name tidy.rrQG_summary
#' @rawNamespace if (getRversion() >= "3.6.0") S3method(generics::tidy, rrQG_summary)
tidy.rrQG_summary <- function(x, ...) {
  out <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  attributes(out)[setdiff(names(attributes(out)),
                          c("names", "row.names", "class"))] <- NULL
  if (requireNamespace("tibble", quietly = TRUE)) tibble::as_tibble(out) else
    out
}
