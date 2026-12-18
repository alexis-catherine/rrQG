# Package index

## Fit a model

Fit an animal model with genetic and permanent-environment curves over
age, for one or more Gaussian, Poisson or binary traits, and choose the
polynomial degrees.

- [`fit_rr_animal()`](https://alexisgarretson.com/rrQG/reference/fit_rr_animal.md)
  : Fit a random regression animal model
- [`fit_age_baseline()`](https://alexisgarretson.com/rrQG/reference/fit_age_baseline.md)
  : Fit an animal model with age as a fixed effect only
- [`rr_age_models()`](https://alexisgarretson.com/rrQG/reference/rr_age_models.md)
  : Compare random regression models of different degree
- [`rr_compare_models()`](https://alexisgarretson.com/rrQG/reference/rr_compare_models.md)
  : Compare fitted models by marginal DIC

## Results

Variances, heritability, repeatability and genetic correlations by age,
on the latent and observed scales.

- [`rrQG()`](https://alexisgarretson.com/rrQG/reference/rrQG.md) :
  Heritability, repeatability and genetic correlations by age
- [`rr_posterior()`](https://alexisgarretson.com/rrQG/reference/rr_posterior.md)
  : Posterior distribution of heritability, repeatability and
  correlations
- [`rr_coefficients()`](https://alexisgarretson.com/rrQG/reference/rr_coefficients.md)
  : Variances and correlations of the random regression coefficients
- [`summary(`*`<rr_animal>`*`)`](https://alexisgarretson.com/rrQG/reference/summary.rr_animal.md)
  : MCMCglmm summary of a random regression fit
- [`plot(`*`<rrQG_summary>`*`)`](https://alexisgarretson.com/rrQG/reference/plot.rrQG_summary.md)
  : Plot heritability, repeatability and variances by age
- [`tidy.rrQG_summary()`](https://alexisgarretson.com/rrQG/reference/tidy.rrQG_summary.md)
  : Tidy an rrQG summary

## Checks

Convergence, the influence of the prior, and the fit to the data.

- [`rr_diagnostics()`](https://alexisgarretson.com/rrQG/reference/rr_diagnostics.md)
  : Convergence diagnostics of a fit
- [`rr_gelman()`](https://alexisgarretson.com/rrQG/reference/rr_gelman.md)
  : Gelman-Rubin convergence check with several chains
- [`rr_prior_check()`](https://alexisgarretson.com/rrQG/reference/rr_prior_check.md)
  : Compare prior and posterior of the main summaries
- [`rr_ppc()`](https://alexisgarretson.com/rrQG/reference/rr_ppc.md) :
  Posterior predictive checks

## Simulation

Simulate pedigrees and longitudinal records with known parameters.

- [`simulate_pedigree()`](https://alexisgarretson.com/rrQG/reference/simulate_pedigree.md)
  : Simulate a pedigree
- [`simulate_rr()`](https://alexisgarretson.com/rrQG/reference/simulate_rr.md)
  : Simulate longitudinal records with known genetic parameters

## Package

- [`rrQG-package`](https://alexisgarretson.com/rrQG/reference/rrQG-package.md)
  : rrQG: random regression animal models
