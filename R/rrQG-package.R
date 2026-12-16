#' rrQG: random regression animal models
#'
#' Fits animal models with random regressions on age through 'MCMCglmm' and
#' reports genetic variance, heritability and repeatability as functions of
#' age, on the latent scale and, for Poisson and binary traits, on the
#' observed scale. Start with `vignette("rrQG")`.
#'
#' The main functions: [fit_rr_animal()] fits a model; [rrQG()] summarises
#' it; [rr_age_models()] compares polynomial degrees; [rr_coefficients()]
#' gives the variances and correlations of the polynomial coefficients;
#' [rr_diagnostics()], [rr_gelman()] and [rr_ppc()] check the fit;
#' [simulate_pedigree()] and [simulate_rr()] simulate data.
#'
#' @keywords internal
"_PACKAGE"
