# rrQG: random regression animal models

Fits animal models with random regressions on age through 'MCMCglmm' and
reports genetic variance, heritability and repeatability as functions of
age, on the latent scale and, for Poisson and binary traits, on the
observed scale. Start with
[`vignette("rrQG")`](http://alexisgarretson.com/rrQG/articles/rrQG.md).

## Details

The main functions:
[`fit_rr_animal()`](http://alexisgarretson.com/rrQG/reference/fit_rr_animal.md)
fits a model;
[`rrQG()`](http://alexisgarretson.com/rrQG/reference/rrQG.md) summarises
it;
[`rr_age_models()`](http://alexisgarretson.com/rrQG/reference/rr_age_models.md)
compares polynomial degrees;
[`rr_coefficients()`](http://alexisgarretson.com/rrQG/reference/rr_coefficients.md)
gives the variances and correlations of the polynomial coefficients;
[`rr_diagnostics()`](http://alexisgarretson.com/rrQG/reference/rr_diagnostics.md),
[`rr_gelman()`](http://alexisgarretson.com/rrQG/reference/rr_gelman.md)
and [`rr_ppc()`](http://alexisgarretson.com/rrQG/reference/rr_ppc.md)
check the fit;
[`simulate_pedigree()`](http://alexisgarretson.com/rrQG/reference/simulate_pedigree.md)
and
[`simulate_rr()`](http://alexisgarretson.com/rrQG/reference/simulate_rr.md)
simulate data.

## Author

**Maintainer**: Alexis Garretson <alexis.garretson@genetics.utah.edu>

Authors:

- Alexis Garretson <alexis.garretson@genetics.utah.edu>
