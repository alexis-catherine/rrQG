# Variances and correlations of the random regression coefficients

The covariance matrices of the polynomial coefficients, as correlations:
for a degree-1 model with two sexes, the variance of each sex's
intercept and slope, the intercept-slope correlation within each sex,
and the cross-sex correlations of intercepts and of slopes. The
intercept is the value at the middle of the age range (rescaled age 0);
`L1`, `L2` are the Legendre coefficients.

## Usage

``` r
rr_coefficients(fit, prob = 0.95, which = NULL)
```

## Arguments

- fit:

  An `rr_animal` fit.

- prob:

  Probability mass of the credible interval.

- which:

  Covariance structures to report: `"animal"` (genetic) and any
  permanent-environment structures (`"permanent"`, or `"permanent:F"`
  with groups). Default: all of them.

## Value

A data frame with `structure`, `parameter` (`"var[F:L1]"` or
`"r[F:intercept~F:L1]"`), `median`, `mode`, `lower`, `upper` (HPD
interval) and `ess`.

## Examples

``` r
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_rr(ped, n_records = 3, ages = 1:4, groups = c("F", "M"),
                   VA = diag(c(0.3, 0.3, 0.1, 0.1)))
fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
                     by = "group", repeated = TRUE,
                     nitt = 2000, burnin = 500, thin = 5)
rr_coefficients(fit, which = "animal")
#>    structure                  parameter      median          mode         lower
#> 1     animal           var[F:intercept]  0.34967583  0.3190760449  2.104501e-01
#> 2     animal           var[M:intercept]  0.30009907  0.2891158283  1.498977e-01
#> 3     animal                  var[F:L1]  0.02335094  0.0008334191  1.768060e-06
#> 4     animal                  var[M:L1]  0.08342554  0.0830693828  2.632058e-03
#> 5     animal r[F:intercept~M:intercept] -0.15448624 -0.2822608437 -6.659619e-01
#> 6     animal        r[F:intercept~F:L1]  0.24299596  0.2788854358 -4.265599e-01
#> 7     animal        r[F:intercept~M:L1] -0.16443979 -0.0993115618 -6.049936e-01
#> 8     animal        r[M:intercept~F:L1] -0.37602228 -0.5358003919 -9.202111e-01
#> 9     animal        r[M:intercept~M:L1]  0.51111680  0.5321685297  1.620029e-01
#> 10    animal               r[F:L1~M:L1] -0.23268777 -0.5169079853 -7.294956e-01
#>         upper       ess
#> 1  0.53399341  61.42299
#> 2  0.46154645 105.12533
#> 3  0.08308026  94.14965
#> 4  0.16412314 196.36153
#> 5  0.33505789  22.76459
#> 6  0.77557963  68.57650
#> 7  0.31649567  41.57262
#> 8  0.38966378  19.58453
#> 9  0.78424518  48.26797
#> 10 0.46646606  11.98028
```
