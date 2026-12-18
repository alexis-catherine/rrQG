# rrQG: random regression animal models

Fits animal models with random regressions on age through 'MCMCglmm' and
reports genetic variance, heritability and repeatability as functions of
age, on the latent scale and, for Poisson and binary traits, on the
observed scale. Start with
[`vignette("rrQG")`](https://alexisgarretson.com/rrQG/articles/rrQG.md).

## Details

The main functions:
[`fit_rr_animal()`](https://alexisgarretson.com/rrQG/reference/fit_rr_animal.md)
fits a model;
[`rrQG()`](https://alexisgarretson.com/rrQG/reference/rrQG.md)
summarises it;
[`fit_age_baseline()`](https://alexisgarretson.com/rrQG/reference/fit_age_baseline.md)
fits the baseline with age as a fixed effect only, and
[`rr_compare_models()`](https://alexisgarretson.com/rrQG/reference/rr_compare_models.md)
compares it with random regressions;
[`rr_age_models()`](https://alexisgarretson.com/rrQG/reference/rr_age_models.md)
compares polynomial degrees;
[`rr_coefficients()`](https://alexisgarretson.com/rrQG/reference/rr_coefficients.md)
gives the variances and correlations of the polynomial coefficients;
[`rr_diagnostics()`](https://alexisgarretson.com/rrQG/reference/rr_diagnostics.md),
[`rr_gelman()`](https://alexisgarretson.com/rrQG/reference/rr_gelman.md)
and [`rr_ppc()`](https://alexisgarretson.com/rrQG/reference/rr_ppc.md)
check the fit;
[`simulate_pedigree()`](https://alexisgarretson.com/rrQG/reference/simulate_pedigree.md)
and
[`simulate_rr()`](https://alexisgarretson.com/rrQG/reference/simulate_rr.md)
simulate data.

## Author

**Maintainer**: Alexis Garretson <alexis.garretson@genetics.utah.edu>

Authors:

- Alexis Garretson <alexis.garretson@genetics.utah.edu>
