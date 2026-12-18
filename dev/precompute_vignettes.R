# Precompute the vignettes that fit MCMC models.
#
# Vignettes that run MCMCglmm are written as vignettes/<name>.Rmd.orig.
# This script knits each one to vignettes/<name>.Rmd, with every result and
# figure baked in, so that R CMD check, CRAN and pkgdown only render
# Markdown and the vignettes build in seconds. The numbers in the shipped
# vignettes therefore stay the same from build to build.
#
# Rerun it after any change that affects vignette output:
#
#   source("dev/precompute_vignettes.R")
#   precompute()                     # all of them (about 12 minutes on 4 cores)
#   precompute("counts-offsets")     # just one
#
# Run it from the package root, with the development version installed
# (devtools::install() first), because the vignettes call library(rrQG).
# Figures go to vignettes/figures/, which is shipped with the package.

precompute <- function(names = NULL, dir = "vignettes") {
  origs <- list.files(dir, pattern = "\\.Rmd\\.orig$", full.names = FALSE)
  if (!is.null(names)) origs <- origs[sub("\\.Rmd\\.orig$", "", origs) %in% names]
  if (!length(origs)) stop("No matching .Rmd.orig files in ", dir)
  old <- setwd(dir)
  on.exit(setwd(old))
  dir.create("figures", showWarnings = FALSE)
  for (f in origs) {
    out <- sub("\\.orig$", "", f)
    stem <- sub("\\.Rmd$", "", out)
    message("Knitting ", f, " -> ", out)
    t0 <- Sys.time()
    knitr::opts_chunk$set(fig.path = paste0("figures/", stem, "-"),
                          dpi = 96, fig.retina = 2, dev = "png")
    # A fresh environment per vignette, so one cannot lean on another.
    knitr::knit(f, out, envir = new.env(parent = globalenv()), quiet = TRUE)
    # Drop knitr's automatic "plot of chunk ..." captions.
    txt <- readLines(out)
    writeLines(txt[!grepl('^<p class="caption">plot of chunk ', txt)], out)
    message("  done in ", format(round(difftime(Sys.time(), t0, units = "mins"), 1)))
  }
  invisible(origs)
}
