# Posterior predictive checks

Simulates `n_sims` replicate data sets, each from one posterior draw,
and compares the mean, variance, maximum and upper quantiles of each
trait with the observed ones. For Poisson traits, an observed maximum or
upper quantile far in the tail of the replicates points to
overdispersion or zero-inflation that the model does not capture.

## Usage

``` r
rr_ppc(fit, n_sims = 200, probs = c(0.9, 0.95, 0.99, 0.999), seed = NULL)
```

## Arguments

- fit:

  An `rr_animal` fit.

- n_sims:

  Number of replicate data sets.

- probs:

  Upper quantiles to compare.

- seed:

  Random seed. With `NULL`, one is drawn and stored in the result.

## Value

An object of class `rr_ppc`: a list with `table` (per trait and
statistic: the observed value, the median and 95% interval of the
replicates, and `p`, the share of replicates at least as large as the
observed value), `replicates` (one matrix per trait, one row per
replicate) and the `seed`.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows the
replicates of one statistic against the observed value.

## Details

Each replicate keeps the design of the data (the same individuals,
pedigree, ages, groups, covariates and exposures) and draws new genetic
values (correlated through the pedigree or `relmat`), new
permanent-environment and extra random effects, and new residuals from
the variances of that posterior draw. The offset enters each record's
mean with each record's own exposure. Replicates are therefore new
realisations of the population, not of the same individuals.

## Examples

``` r
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_rr(ped, n_records = 3, ages = 1:4, family = "poisson",
                   exposure = c(1, 5))
fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, family = "poisson",
                     offset = "exposure", age = "age", repeated = TRUE,
                     nitt = 2000, burnin = 500, thin = 5)
ppc <- rr_ppc(fit, n_sims = 50)
ppc
#> Posterior predictive check, 50 replicate data sets
#> p: share of replicates at least as large as the observed value; values near 0 or 1 flag misfit.
#> 
#>  trait statistic observed median lower  upper    p
#>      y      mean     5.04   4.69  3.77   6.25 0.34
#>      y       var    54.00  45.08 25.81 155.50 0.36
#>      y       max    83.00  79.50 45.67 281.05 0.46
#>      y       q90    12.00  11.00  9.00  14.00 0.40
#>      y       q95    18.00  16.00 13.00  21.77 0.32
#>      y       q99    30.04  31.01 24.01  53.11 0.58
#>      y     q99.9    75.81  58.80 40.01 142.39 0.32
#> 
#> Seed: 2130836793
plot(ppc, statistic = "max")
```
