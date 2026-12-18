# Compare random regression models of different degree

Refits a random regression model for every combination of genetic and
permanent-environment polynomial degree, with and without residual
variances by age class, and ranks the fits by DIC. All fits share the
same fixed mean curve, of degree `max(orders, permanent_orders)` unless
the fit already has a higher one, so their DIC values are comparable.

## Usage

``` r
rr_age_models(
  fit,
  orders = 0:2,
  permanent_orders = orders,
  residual = TRUE,
  age_breaks = fit$age$breaks,
  n_draws = 100,
  cores = 1,
  seed = NULL
)
```

## Arguments

- fit:

  A random regression fit from
  [`fit_rr_animal()`](https://alexisgarretson.com/rrQG/reference/fit_rr_animal.md)
  with `age`.

- orders:

  Genetic polynomial degrees to try (0 to 3).

- permanent_orders:

  Permanent-environment degrees to try, for fits with `repeated = TRUE`.

- residual:

  Also compare one residual variance against residual variances by age
  class (`age_breaks`). Not with `by` or threshold traits.

- age_breaks:

  Break points for the residual age classes. Default: those of `fit`.

- n_draws:

  Number of posterior draws used for each DIC.

- cores:

  Number of models to fit at once (forked processes, so one at a time on
  Windows).

- seed:

  Random seed for the refits. With `NULL`, one is drawn and stored in
  the result.

## Value

An object of class `rr_age_models`: a list with `table` (one row per
model, best first, with the degrees, residual structure, number of
covariance parameters, marginal DIC, pD and the difference from the
lowest DIC), `best` (the fit with the lowest DIC) and `fits`.

## Details

The DIC here integrates out the random effects (the marginal likelihood,
as in REML-based comparisons). The DIC that MCMCglmm reports conditions
on the random effects instead and picks overly rich random regressions.
Treat differences under about 5 as ties and prefer the simpler model.
For Gaussian traits the marginal likelihood is exact. For a single
Poisson or threshold trait it is a Laplace approximation over the random
effects, with the record-level residual integrated exactly (threshold)
or by quadrature (Poisson); this is slower, as each posterior draw needs
its own optimisation. Records must be complete, and joint models with a
non-Gaussian trait cannot be compared.

## Examples

``` r
# \donttest{
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 150, n_sires = 15)
dat <- simulate_rr(ped, n_records = 3, ages = 1:5, VPE = diag(0.1, 2))
fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
                     repeated = TRUE, nitt = 3000, burnin = 1000, thin = 2)
rr_age_models(fit, orders = 0:1, permanent_orders = 0:1)
#> Random regression models ranked by marginal DIC (mean curve of degree 1)
#> 
#>  genetic permanent residual n_par    DIC  pD dDIC
#>        1         1      one     7 3571.7 7.4  0.0
#>        1         0      one     5 3574.0 6.1  2.3
#>        0         1      one     5 3582.8 6.3 11.0
#>        0         0      one     3 3631.0 4.5 59.3
#> 
#> Seed: 1076847753
# }
```
