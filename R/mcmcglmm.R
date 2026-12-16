# The one place MCMCglmm is run, and reading its variance components.

# Run MCMCglmm with `args` under `seed`. This is the only place that calls
# MCMCglmm. With `progress`, the chain runs in a background R process and a
# cli progress bar follows the iteration counter that MCMCglmm prints every
# 1,000 iterations.
run_mcmcglmm <- function(args, seed, progress = FALSE, verbose = FALSE,
                         scaled = TRUE) {
  on_error <- function(e) mcmcglmm_error(e, scaled)
  if (progress && !(requireNamespace("callr", quietly = TRUE) &&
                    requireNamespace("cli", quietly = TRUE))) {
    message("Install the 'callr' and 'cli' packages for a progress bar. ",
            "Showing MCMCglmm's iteration counter instead.")
    progress <- FALSE
    verbose <- TRUE
  }
  if (!progress) {
    return(tryCatch(
      withr::with_seed(seed, do.call(MCMCglmm::MCMCglmm,
                                     c(args, verbose = verbose))),
      error = on_error))
  }

  process <- callr::r_bg(
    function(args, seed) {
      set.seed(seed)
      do.call(MCMCglmm::MCMCglmm, c(args, verbose = TRUE))
    },
    args = list(args = args, seed = seed),
    stdout = "|", stderr = "|", package = FALSE)
  # Stop the background chain if the user interrupts or anything fails.
  on.exit(if (process$is_alive()) process$kill(), add = TRUE)

  bar <- cli::cli_progress_bar(
    "Sampling", total = args$nitt, clear = TRUE,
    format = paste("Sampling {cli::pb_bar} {cli::pb_current}/{cli::pb_total}",
                   "iterations | ETA {cli::pb_eta}"))
  done <- 0
  while (process$is_alive()) {
    process$poll_io(500)
    done <- max(done, parse_iterations(process$read_output_lines()))
    # cli closes a bar once it reaches its total, so stay one short of it
    # until the chain has finished.
    cli::cli_progress_update(id = bar, set = min(done, args$nitt - 1))
  }
  cli::cli_progress_done(id = bar)
  # get_result() re-raises any error from the background process.
  tryCatch(process$get_result(), error = on_error)
}

# Largest "MCMC iteration = N" count in MCMCglmm's printed output.
parse_iterations <- function(lines) {
  hits <- regmatches(lines, regexpr("MCMC iteration = [0-9]+", lines))
  if (length(hits) == 0) return(0)
  max(as.numeric(sub("MCMC iteration = ", "", hits)))
}

# Rethrow an MCMCglmm error, unwrapped from the background process.
mcmcglmm_error <- function(e, scaled = TRUE) {
  while (inherits(e, "callr_error") && !is.null(e$parent)) e <- e$parent
  message_text <- conditionMessage(e)
  if (grepl("singular", message_text, ignore.case = TRUE) && !scaled) {
    stop("MCMCglmm: ", message_text, "; try `scale_covariates = TRUE`.",
         call. = FALSE)
  }
  stop("MCMCglmm stopped with an error: ", message_text, call. = FALSE)
}

# The summaries read the variance components by position. Check the
# positions against MCMCglmm's own column names, so a change in MCMCglmm
# cannot silently scramble them.
check_model_layout <- function(model, structures, fixed_columns, layout) {
  if (ncol(model$VCV) != sum(structures$dim^2)) {
    stop("Unexpected number of variance parameters in the fitted model; ",
         "please report this.", call. = FALSE)
  }
  if (!identical(colnames(model$X), fixed_columns)) {
    stop("MCMCglmm built the fixed effects in an unexpected order; please ",
         "report this.", call. = FALSE)
  }
  labels <- genetic_labels(layout)
  if (length(labels) == 1) return(invisible(TRUE))
  expected <- paste0(rep(labels, times = length(labels)), ":",
                     rep(labels, each = length(labels)), ".animal")
  if (!identical(colnames(model$VCV)[seq_along(expected)], expected)) {
    stop("MCMCglmm returned the genetic coefficients in an unexpected ",
         "order; please report this.", call. = FALSE)
  }
  invisible(TRUE)
}

# MCMCglmm's names for the genetic coefficients, trait fastest, then group,
# then degree: traitx:sexF, traity:sexF, traitx:sexM, ..., traitx:sexF:L1.
genetic_labels <- function(layout) {
  multi <- length(layout$traits) > 1
  labels <- if (multi) paste0("trait", layout$traits) else ""
  if (!is.null(layout$by)) {
    labels <- as.vector(outer(labels, paste0(layout$by, layout$levels),
                              function(t, g) ifelse(t == "", g,
                                                    paste0(t, ":", g))))
  }
  out <- labels
  for (j in seq_len(layout$orders[["genetic"]])) {
    out <- c(out, ifelse(labels == "", paste0("L", j),
                         paste0(labels, ":L", j)))
  }
  out[out == ""] <- "(Intercept)"
  out
}

# Covariance matrices of posterior draw `s`, one per variance structure
# (named as in `structures$name`).
draw_covariances <- function(model, s, structures) {
  ends <- cumsum(structures$dim^2)
  out <- lapply(seq_len(nrow(structures)), function(j) {
    d <- structures$dim[j]
    matrix(model$VCV[s, ends[j] - d^2 + seq_len(d^2)], d, d)
  })
  names(out) <- structures$name
  out
}
