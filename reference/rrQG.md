# Heritability, repeatability and genetic correlations by age

The main results of a
[`fit_rr_animal()`](https://alexisgarretson.com/rrQG/reference/fit_rr_animal.md)
fit: posterior median (or mode), highest posterior density interval and
effective sample size of every summary from
[`rr_posterior()`](https://alexisgarretson.com/rrQG/reference/rr_posterior.md).

## Usage

``` r
rrQG(fit, prob = 0.95, estimate = c("median", "mode"), ...)
```

## Arguments

- fit:

  An `rr_animal` fit.

- prob:

  Probability mass of the credible interval.

- estimate:

  Point estimate: `"median"` or `"mode"`
  ([`MCMCglmm::posterior.mode()`](https://rdrr.io/pkg/MCMCglmm/man/posterior.mode.html)).

- ...:

  Passed to
  [`rr_posterior()`](https://alexisgarretson.com/rrQG/reference/rr_posterior.md),
  for example `ages`, `fixed_variance`, `at`, `exposure` or
  `random_variance`.

## Value

A data frame of class `rrQG_summary`, one row per summary, with
`parameter`, `stat`, `scale` (`"latent"`, `"observed"` or `"both"`),
`trait`, `group`, `age` (and `age2` for correlations between ages),
`fixed` (`"exclude"` or `"include"`), `n` (individuals with records at
that age and group), `estimate`, `lower`, `upper` and `ess`. The
settings are attributes.

## Details

For each trait, at each age (and in each group), on the latent scale:
`mean` (latent mean at the conditioning values), `VA`, `VPE`,
`V_<effect>` for extra random effects, `VR`, `VF` (variance of the
fixed-effect predictions, with `fixed_variance = "include"`), `VP`,
`h2 = VA / VP`, `rep = (VA + VPE) / VP`, `share_<effect>`, and for
positive Gaussian traits the evolvability `IA = VA / mean^2` and
`CVA = 100 sqrt(VA) / mean`. On the observed scale (Poisson and
threshold traits): `mean_obs`, `VP_obs`, `VA_obs`, `h2_obs`, `rep_obs`,
and for Poisson traits `IA_obs`. Genetic correlations: `rG_age` between
pairs of ages within a group, `rG_groups` between groups at each age,
and `rG_traits` between traits at each age.

## See also

[`plot.rrQG_summary()`](https://alexisgarretson.com/rrQG/reference/plot.rrQG_summary.md),
[`vignette("rrQG")`](https://alexisgarretson.com/rrQG/articles/rrQG.md).

## Examples

``` r
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_rr(ped, n_records = 3, ages = 1:4, VPE = diag(0.1, 2))
fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
                     repeated = TRUE, nitt = 2000, burnin = 500, thin = 5)
rrQG(fit, ages = 1:4)
#> Animal model for `y` (Gaussian): posterior median [95% HPD interval]
#> Conditional on fixed effects: latent mean set to the records' average fixed-effect prediction.
#> 
#> Latent scale
#>         n   VA                   VP                  h2                  
#> age = 1 222 0.576 [0.347, 0.826] 1.18 [1.01, 1.44]   0.493 [0.333, 0.612]
#> age = 2 226 0.398 [0.262, 0.557] 0.91 [0.796, 1.06]  0.438 [0.327, 0.546]
#> age = 3 232 0.355 [0.206, 0.516] 0.914 [0.814, 1.04] 0.389 [0.238, 0.512]
#> age = 4 220 0.426 [0.204, 0.716] 1.18 [0.974, 1.37]  0.367 [0.212, 0.574]
#>         rep                 
#> age = 1 0.588 [0.496, 0.678]
#> age = 2 0.469 [0.381, 0.561]
#> age = 3 0.469 [0.384, 0.561]
#> age = 4 0.589 [0.501, 0.686]
#> 
#> All statistics (variances, means, evolvability): as.data.frame(x).
#> 
#> Genetic correlations between ages (intervals in the data frame)
#>       1     2     3 4
#> 1 1.000              
#> 2 0.953 1.000        
#> 3 0.751 0.917 1.000  
#> 4 0.417 0.693 0.927 1
#> 
#> Some effective sample sizes are below 400.
```
