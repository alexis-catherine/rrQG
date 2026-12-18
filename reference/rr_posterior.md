# Posterior distribution of heritability, repeatability and correlations

Computes every summary reported by
[`rrQG()`](https://alexisgarretson.com/rrQG/reference/rrQG.md) for each
posterior draw of a
[`fit_rr_animal()`](https://alexisgarretson.com/rrQG/reference/fit_rr_animal.md)
model. [`rrQG()`](https://alexisgarretson.com/rrQG/reference/rrQG.md)
lists the summaries.

## Usage

``` r
rr_posterior(
  fit,
  ages = NULL,
  fixed_variance = "exclude",
  at = NULL,
  exposure = NULL,
  random_variance = c("include", "exclude"),
  observed = TRUE,
  n_predict = NULL,
  n_draws = NULL,
  cores = getOption("mc.cores", 1L)
)
```

## Arguments

- fit:

  An `rr_animal` fit.

- ages:

  For random regression fits, the ages at which to report. Default: each
  distinct age if there are at most eight, otherwise six evenly spaced
  ages.

- fixed_variance:

  `"exclude"`, `"include"` or both; see Details.

- at:

  Named list of covariate values at which to predict, such as
  `list(year = 2010)`. Covariates not named keep their recorded values,
  and the predictions are averaged over the records.

- exposure:

  For fits with an offset: the exposure at which to report, or
  `"observed"` for each record's own. Default: the median exposure.

- random_variance:

  `"include"` counts the extra random effects of `random` (such as
  sample or plate) in the phenotypic variance on both scales;
  `"exclude"` leaves them out of it, for heritability among records of
  the same sample.

- observed:

  If `TRUE`, add observed-scale summaries for Poisson and threshold
  traits (needs QGglmm). Ignored for Gaussian traits.

- n_predict:

  With `fixed_variance = "include"`, the number of fixed-effect
  predictions passed to QGglmm per group and age, taken as evenly spaced
  quantiles of the records' predictions. Default: all.

- n_draws:

  Number of evenly spaced posterior draws to use. Default: all.

- cores:

  Number of forked processes for the loop over draws (one on Windows).
  Results do not depend on it.

## Value

A [coda::mcmc](https://rdrr.io/pkg/coda/man/mcmc.html) object, one row
per posterior draw used and one column per summary.
`attr(x, "parameters")` describes each column (statistic, trait, group,
age, fixed-effect handling, scale), and the settings are attributes too.

## Details

The variance of a random regression term at age \\t\\ is \\\phi(t)' K
\phi(t)\\, where \\K\\ is the covariance matrix of the polynomial
coefficients and \\\phi(t)\\ the Legendre polynomials at \\t\\;
covariances between ages, groups or traits use the same form. Genetic
correlations are the same on the latent and observed scales, because the
observed-scale genetic covariances are the latent ones times one factor
per trait and age (de Villemereuil et al. 2016).

Fixed effects can be handled two ways, chosen with `fixed_variance`.
`"exclude"` conditions on one latent mean: the average fixed-effect
prediction of the records (at each age and group), with covariates set
to the values in `at` if given. The phenotypic variance is the sum of
the variance components. `"include"` treats the spread of the
fixed-effect predictions as phenotypic variance too. On the latent scale
this adds their variance to the phenotypic variance. On the observed
scale the link is not linear, so the observed mean and variances are
averaged over the predictions instead (QGglmm's `predict`; de
Villemereuil et al. 2016). Give both to get both.

With an offset, `exposure` sets the exposure for every record before
predicting, so the observed-scale numbers are those of a record observed
for that exposure. With `exposure = "observed"`, each record keeps its
own exposure, and under `"include"` the spread of exposures counts as
phenotypic variance.

## References

de Villemereuil P, Schielzeth H, Nakagawa S, Morrissey M (2016). General
methods for evolutionary quantitative genetic inference from generalized
mixed models. Genetics 204:1281-1294.
[doi:10.1534/genetics.115.186536](https://doi.org/10.1534/genetics.115.186536)

## See also

[`rrQG()`](https://alexisgarretson.com/rrQG/reference/rrQG.md).

## Examples

``` r
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_rr(ped, n_records = 3, ages = 1:4)
fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
                     repeated = TRUE, nitt = 2000, burnin = 500, thin = 5)
post <- rr_posterior(fit, ages = c(1, 4))
# Posterior probability that h2 is higher at age 4 than at age 1
mean(post[, "h2[age=4]"] > post[, "h2[age=1]"])
#> [1] 0.47
```
