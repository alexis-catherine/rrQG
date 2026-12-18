# rrQG

Random regression animal models in MCMCglmm, and the quantitative
genetic summaries that come out of them, for traits that are not
compositions (see compQG for those).

rrQG fits genetic and permanent environment curves over age with
normalised Legendre polynomials on age rescaled to \[-1, 1\], and
reports additive genetic variance, heritability and repeatability at
each age on the latent scale and, for Poisson and binary traits, on the
observed scale (QGglmm). It handles

- a Poisson offset (`offset =`, exposures on the count scale), fitted
  with its coefficient held at 1 through the fixed-effect prior, since
  MCMCglmm drops [`offset()`](https://rdrr.io/r/stats/offset.html) from
  formulas;
- sex-specific (or any grouping) curves with `by =`, including the
  covariance between groups, per-group permanent environment and
  residuals, and the cross-group genetic correlation at each age;
- several traits at once, Gaussian, Poisson or binary (threshold);
- extra random effects such as a sample or batch, with the choice of
  keeping them in the phenotypic variance or not;
- fixed effects in or out of the variance used for h2 and repeatability,
  side by side and labelled;
- ages binned into classes (`age_bin`), age classes for the residual,
  and choice of polynomial degree by marginal DIC
  ([`rr_age_models()`](https://alexisgarretson.com/rrQG/reference/rr_age_models.md));
- a baseline with age in the fixed effects only
  ([`fit_age_baseline()`](https://alexisgarretson.com/rrQG/reference/fit_age_baseline.md)),
  to check with
  [`rr_compare_models()`](https://alexisgarretson.com/rrQG/reference/rr_compare_models.md)
  that a random regression is worth having;
- a pedigree, a relationship matrix (GRM) or a phylogeny.

Checks:
[`rr_diagnostics()`](https://alexisgarretson.com/rrQG/reference/rr_diagnostics.md)
(ESS, autocorrelation, Heidelberger-Welch),
[`rr_gelman()`](https://alexisgarretson.com/rrQG/reference/rr_gelman.md)
(chains from dispersed starting values),
[`rr_ppc()`](https://alexisgarretson.com/rrQG/reference/rr_ppc.md)
(posterior predictive checks that use each record’s own exposure) and
[`rr_prior_check()`](https://alexisgarretson.com/rrQG/reference/rr_prior_check.md)
(prior next to posterior).

## Installation

``` r

# install.packages("remotes")
remotes::install_github("alexis-catherine/rrQG")
```

QGglmm is needed for observed-scale summaries:
`install.packages("QGglmm")`.

## Example

``` r

library(rrQG)
set.seed(1)
ped <- simulate_pedigree(n_gen = 3, n_per_gen = 300, n_sires = 30)
VA <- diag(c(0.3, 0.3, 0.1, 0.1))   # F, M, F:slope, M:slope
VA[1, 2] <- VA[2, 1] <- 0.2           # covariance between the sexes
dat <- simulate_rr(ped, n_records = 3, ages = 1:6, VA = VA,
                   VPE = diag(c(0.2, 0.05)), VR = 0.2, family = "poisson",
                   exposure = c(1, 20), groups = c("F", "M"))
fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, family = "poisson",
                     offset = "exposure", by = "group", age = "age",
                     repeated = TRUE, nitt = 23000, burnin = 3000, thin = 20)
res <- rrQG(fit, ages = 1:6, fixed_variance = c("exclude", "include"))
res
plot(res)
```

[`vignette("rrQG")`](https://alexisgarretson.com/rrQG/articles/rrQG.md)
goes through a sex-specific Poisson model step by step. The other
articles, also at <https://alexisgarretson.com/rrQG/>, cover the random
regression model itself, choosing the polynomial degrees, sex-specific
curves, counts and offsets, latent and observed scales, joint models,
translating an MCMCglmm script, priors and convergence, and
troubleshooting.

## Possible future additions

- Maternal effects and direct-maternal covariance.
- Random regression on a second covariate (such as condition) as well as
  age.
- Ordinal (multi-category threshold) traits on the observed scale.
- Inbreeding as a covariate.
