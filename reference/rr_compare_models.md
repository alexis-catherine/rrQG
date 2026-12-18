# Compare fitted models by marginal DIC

Ranks models already fitted to the same records, such as a baseline from
[`fit_age_baseline()`](https://alexisgarretson.com/rrQG/reference/fit_age_baseline.md)
and random regressions from
[`fit_rr_animal()`](https://alexisgarretson.com/rrQG/reference/fit_rr_animal.md),
by a DIC that integrates out the random effects (see
[`rr_age_models()`](https://alexisgarretson.com/rrQG/reference/rr_age_models.md)
for why MCMCglmm's own DIC is not used). The models may differ in their
fixed effects as well as their random effects.

## Usage

``` r
rr_compare_models(..., n_draws = 100)
```

## Arguments

- ...:

  Fits to compare, named (`baseline = base, rr = fit`) or not.

- n_draws:

  Number of posterior draws used for each DIC.

## Value

An object of class `rr_model_comparison`: a data frame with one row per
model, best first, giving its description, number of covariance
parameters, marginal DIC, pD and the difference from the lowest DIC.

## Details

Treat differences under about 5 as ties and prefer the simpler model,
the one with fewer covariance parameters (`n_par`). A random regression
that does not beat the baseline by more than that is not supported by
the data.

## Examples

``` r
# \donttest{
# Tiny chains and few draws, so the example runs in seconds.
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_rr(ped, n_records = 3, ages = 1:5, VPE = 0.2)
base <- fit_age_baseline(dat, trait = "y", pedigree = ped, age = "age",
                         nitt = 1500, burnin = 500, thin = 5)
rr <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
                    repeated = TRUE, nitt = 1500, burnin = 500, thin = 5)
rr_compare_models(baseline = base, random_regression = rr, n_draws = 20)
#> Models ranked by marginal DIC (random effects integrated out)
#> 
#>  model            
#>  random_regression
#>  baseline         
#>  description                                                     n_par DIC   
#>  random regression, genetic degree 1, PE degree 1, mean degree 1 7     2411.5
#>  age linear (fixed)                                              3     2412.4
#>  pD  dDIC
#>  6.8 0.0 
#>  3.6 0.9 
#> 
#> Differences under about 5 are ties: prefer the model with fewer parameters.
# }
```
