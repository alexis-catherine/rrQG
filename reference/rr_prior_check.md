# Compare prior and posterior of the main summaries

Draws covariance matrices from the prior of a fit, turns them into the
same latent-scale summaries as
[`rrQG()`](https://alexisgarretson.com/rrQG/reference/rrQG.md)
(variances, heritability, repeatability, genetic correlations at each
age), and sets the prior and posterior intervals side by side. Where the
posterior interval is not much narrower than the prior one, the data say
little and the estimate mostly reflects the prior; try another `prior`
in
[`fit_rr_animal()`](https://alexisgarretson.com/rrQG/reference/fit_rr_animal.md)
and compare.

## Usage

``` r
rr_prior_check(fit, n_draws = 1000, width_max = 0.5, seed = NULL, ...)
```

## Arguments

- fit:

  An `rr_animal` fit.

- n_draws:

  Number of prior draws.

- width_max:

  Summaries whose posterior interval is wider than this share of the
  prior interval are flagged.

- seed:

  Random seed. With `NULL`, one is drawn and stored in the result.

- ...:

  Passed to
  [`rr_posterior()`](https://alexisgarretson.com/rrQG/reference/rr_posterior.md),
  such as `ages`.

## Value

An object of class `rr_prior_check`: a data frame with, for each
summary, the prior and posterior median and 95% interval, the ratio of
their widths and a flag.

## Examples

``` r
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_rr(ped, n_records = 3, ages = 1:4)
fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
                     repeated = TRUE, nitt = 2000, burnin = 500, thin = 5)
rr_prior_check(fit, n_draws = 200, ages = c(1, 4))
#> Prior ("px") and posterior, median [95% interval]
#>  parameter       prior                  posterior                width_ratio
#>  VA[age=1]       2.18 [0.0851, 91.6]    0.446 [0.307, 0.644]     0.00       
#>  VPE[age=1]      1.28 [0.0315, 68.9]    0.0195 [0.000647, 0.111] 0.00       
#>  VR[age=1]       0.744 [0.111, 15.1]    0.544 [0.481, 0.619]     0.01       
#>  VP[age=1]       7.13 [1.16, 409]       1.03 [0.871, 1.21]       0.00       
#>  h2[age=1]       0.4 [0.00446, 0.955]   0.437 [0.337, 0.552]     0.23       
#>  rep[age=1]      0.869 [0.132, 0.997]   0.469 [0.361, 0.566]     0.24       
#>  VA[age=4]       2.03 [0.0918, 37.9]    0.442 [0.278, 0.647]     0.01       
#>  VPE[age=4]      1.41 [0.0193, 142]     0.0235 [0.000652, 0.136] 0.00       
#>  VR[age=4]       0.744 [0.111, 15.1]    0.544 [0.481, 0.619]     0.01       
#>  VP[age=4]       7.05 [0.94, 290]       1.02 [0.865, 1.21]       0.00       
#>  h2[age=4]       0.384 [0.00533, 0.954] 0.427 [0.294, 0.549]     0.27       
#>  rep[age=4]      0.871 [0.108, 0.998]   0.459 [0.364, 0.564]     0.22       
#>  rG_age[age=1~4] -0.158 [-0.999, 0.992] 0.341 [0.0568, 0.644]    0.30       
#>  flag
#>      
#>      
#>      
#>      
#>      
#>      
#>      
#>      
#>      
#>      
#>      
#>      
#>      
#> Seed: 1564985972
```
