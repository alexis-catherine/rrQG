# Choosing the age degree

A random regression needs a polynomial degree for the genetic curve and
another for the permanent-environment curve, and possibly residual
variances that change with age. Too low a degree forces a shape on
V_A(t) that the data may not have; too high a degree spends parameters
on the ends of the age range, where the curves bend to fit a few records
([`vignette("random-regression")`](https://alexisgarretson.com/rrQG/articles/random-regression.md)).
[`rr_age_models()`](https://alexisgarretson.com/rrQG/reference/rr_age_models.md)
refits a model at every combination of degrees and ranks them by DIC.

``` r

library(rrQG)
```

## Which DIC

MCMCglmm reports a DIC computed from the likelihood of the data given
the random effects: every individual’s genetic and permanent-environment
coefficients count as parameters. A richer random regression adds a few
covariance parameters but hundreds of random effects, and the
conditional DIC rewards the closer fit to each individual’s records more
than it penalises them. In simulations it picks models richer than the
truth most of the time.

[`rr_age_models()`](https://alexisgarretson.com/rrQG/reference/rr_age_models.md)
computes the DIC from the marginal likelihood instead, with the random
effects integrated out, as REML likelihood-ratio tests and AIC do. For
Gaussian traits the integral is exact. For a single Poisson or threshold
trait it is a Laplace approximation over the random effects, with the
record-level residual integrated exactly (threshold) or by Gauss-Hermite
quadrature (Poisson). Each posterior draw then needs its own
optimisation, so these take longer.

## A Gaussian example

Four records per individual at ages 1, 3, 5 and 7. The truth has a
degree-1 genetic curve, a constant permanent-environment variance
(degree 0) and one residual variance.

``` r

set.seed(2)
ped <- simulate_pedigree(n_gen = 3, n_per_gen = 250, n_sires = 25)
dat <- simulate_rr(ped, n_records = 4, ages = c(1, 3, 5, 7),
                   VA = matrix(c(0.30, 0.05,
                                 0.05, 0.10), 2),
                   VPE = 0.2, VR = 0.3)
fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
                     repeated = TRUE, nitt = 6000, burnin = 1000, thin = 5)
```

Genetic degrees 0 to 2, permanent-environment degrees 0 and 1, and one
residual variance against one per age class:

``` r

m <- rr_age_models(fit, orders = 0:2, permanent_orders = 0:1,
                   residual = TRUE, age_breaks = c(3, 5),
                   n_draws = 100, cores = 4, seed = 1)
m
#> Random regression models ranked by marginal DIC (mean curve of degree 2)
#> 
#>  genetic permanent     residual n_par    DIC   pD  dDIC
#>        1         0          one     5 8892.5  8.1   0.0
#>        1         1          one     7 8892.9  8.5   0.4
#>        2         0          one     8 8893.6  8.4   1.2
#>        1         0 by age class     7 8894.2  9.3   1.7
#>        2         1          one    10 8894.7  9.7   2.3
#>        2         1 by age class    12 8895.8 10.6   3.4
#>        1         1 by age class     9 8896.0 10.7   3.6
#>        2         0 by age class    10 8897.7 11.1   5.3
#>        0         1          one     5 9073.1  8.2 180.7
#>        0         1 by age class     7 9076.8 10.4 184.3
#>        0         0 by age class     5 9235.0  7.7 342.6
#>        0         0          one     3 9259.5  6.3 367.0
#> 
#> Seed: 1
```

`n_par` counts covariance parameters. All the models share a mean curve
of the highest degree tried, so their DIC values are comparable. The
true model is first, but the next seven are within about 5 DIC units of
it. Differences that small are ties: the data cannot tell these models
apart, and the simpler one is the better choice. Models without a
genetic slope (degree 0) are far behind.

MCMCglmm’s own DIC for the same fits orders them differently:

``` r

conditional <- vapply(m$fits, function(f) f$model$DIC, numeric(1))
cbind(m$table[, c("genetic", "permanent", "residual")],
      marginal = round(m$table$DIC - min(m$table$DIC), 1),
      conditional = round(conditional - min(conditional), 1))
#>    genetic permanent     residual marginal conditional
#> 1        1         0          one      0.0        15.0
#> 2        1         1          one      0.4        12.1
#> 3        2         0          one      1.2        12.2
#> 4        1         0 by age class      1.7         5.0
#> 5        2         1          one      2.3        12.1
#> 6        2         1 by age class      3.4         0.0
#> 7        1         1 by age class      3.6         0.2
#> 8        2         0 by age class      5.3         9.6
#> 9        0         1          one    180.7       162.9
#> 10       0         1 by age class    184.3       139.8
#> 11       0         0 by age class    342.6       727.2
#> 12       0         0          one    367.0       781.5
```

The conditional DIC puts the richest model first and the true one 15
units behind it.

`m$best` is the selected fit, ready for
[`rrQG()`](https://alexisgarretson.com/rrQG/reference/rrQG.md):

``` r

rrQG(m$best, ages = c(1, 4, 7))
#> Animal model for `y` (Gaussian): posterior median [95% HPD interval]
#> Conditional on fixed effects: latent mean set to the records' average fixed-effect prediction.
#> 
#> Latent scale
#>         n    VA                   VP                   h2                  
#> age = 1 1000 0.293 [0.212, 0.39]  0.765 [0.71, 0.849]  0.383 [0.294, 0.469]
#> age = 4    0 0.268 [0.197, 0.352] 0.742 [0.689, 0.793] 0.364 [0.279, 0.448]
#> age = 7 1000 0.521 [0.417, 0.633] 0.992 [0.917, 1.1]   0.525 [0.448, 0.589]
#>         rep                 
#> age = 1 0.604 [0.563, 0.643]
#> age = 4 0.591 [0.556, 0.624]
#> age = 7 0.694 [0.658, 0.727]
#> 
#> All statistics (variances, means, evolvability): as.data.frame(x).
#> 
#> Genetic correlations between ages (intervals in the data frame)
#>       1    4 7
#> 1 1.000       
#> 4 0.754 1.00  
#> 7 0.329 0.87 1
#> 
#> Some effective sample sizes are below 400.
```

The chains here are short. In a real analysis, run the comparison with
chains long enough for each fit
([`rr_age_models()`](https://alexisgarretson.com/rrQG/reference/rr_age_models.md)
refits with the `nitt`, `burnin` and `thin` of `fit`), then refit the
chosen model with a longer chain before reporting it.

## How often it picks the truth

Simulations with a design like the one above (1,200 individuals, four
records at ages 1, 3, 5 and 7; true genetic degree 1,
permanent-environment degree 0, one residual; 20 data sets per trait
type):

| Trait | Models compared | Marginal DIC picks the truth | Truth within 2 units | MCMCglmm DIC picks the truth |
|----|----|----|----|----|
| Gaussian | 12 | 11 / 20 | 17 / 20 | 0 / 20 |
| Poisson | 12 | 12 / 20 | 17 / 20 | 3 / 20 |
| Threshold | 6 | 17 / 20 | 19 / 20 | not reported |

When the marginal DIC missed, it chose a richer model (genetic degree 2
or a permanent-environment slope) within a few units of the truth, never
a model without a genetic slope. Threshold traits have fewer candidate
models because their residual variance is fixed at 1, so residual age
classes are not compared.

## Count and binary traits

The call is the same. A Poisson trait with an offset:

``` r

fit_counts <- fit_rr_animal(dat_counts, trait = "count", pedigree = ped,
                            family = "poisson", offset = "exposure",
                            age = "age", repeated = TRUE)
rr_age_models(fit_counts, orders = 0:2, permanent_orders = 0:1,
              n_draws = 100, cores = 4)
```

With 1,200 individuals and twelve models this took about 3.5 minutes on
four cores; each extra draw costs an optimisation per model. `n_draws`
trades precision of each DIC for time. Joint models with a non-Gaussian
trait cannot be compared this way, and records with missing trait values
must be dropped first.

## Other age settings

`age_mean_order` sets the degree of the fixed mean curve separately from
the random curves. By default it is the largest random degree, and at
least 1. A mean curve that is too simple pushes the misfit into the
random curves, so if the mean trajectory is clearly curved, raise it
before comparing random degrees.

`age_bin` rounds ages to a multiple of the bin width before fitting:

``` r

fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age_days",
              age_bin = 30, repeated = TRUE)
```

This makes the age classes for summaries coarser and removes spurious
precision in recorded ages; the polynomial is still fitted to the binned
ages, so the number of parameters is unchanged.

`age_breaks` splits the residual variance into age classes. It cannot be
combined with `by`, which already gives each group its own residual.
Classes with fewer than 20 records give a warning, since their residual
variance is then poorly estimated and absorbs variation that belongs to
the curves.

## A baseline without random regression

Before trusting any random regression, fit the plain repeated-measures
animal model, with age in the fixed effects only and one genetic and one
permanent-environment value per individual.
[`fit_age_baseline()`](https://alexisgarretson.com/rrQG/reference/fit_age_baseline.md)
fits it, with the same options for offsets, `by`, extra random effects
and priors:

``` r

base <- fit_age_baseline(dat, trait = "y", pedigree = ped, age = "age",
                         age_effect = "quadratic")
rr <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
                    age_order = 1, repeated = TRUE)
rr_compare_models(baseline = base, random_regression = rr)
```

`age_effect` is `"linear"`, `"quadratic"`, `"cubic"` or `"factor"`; the
last gives every age (after `age_bin`) its own mean, which assumes
nothing about the shape of the age curve.
[`rr_compare_models()`](https://alexisgarretson.com/rrQG/reference/rr_compare_models.md)
ranks any fits to the same records by marginal DIC, so the baseline’s
fixed age effect can differ from the random regression’s mean curve. If
the random regression does not beat the baseline by more than about 5,
the data do not support variances that change with age, and the baseline
is the model to report. With the same mean degree, the polynomial
baseline is the same model as the genetic-degree-0, PE-degree-0 row of
[`rr_age_models()`](https://alexisgarretson.com/rrQG/reference/rr_age_models.md).
