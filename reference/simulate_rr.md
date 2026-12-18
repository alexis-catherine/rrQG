# Simulate longitudinal records with known genetic parameters

Each individual in `pedigree` gets `n_records` records at distinct ages
drawn from `ages`. The latent value of a record is the mean curve plus
genetic and permanent-environment curves (Legendre polynomials in age,
as in
[`fit_rr_animal()`](https://alexisgarretson.com/rrQG/reference/fit_rr_animal.md)),
extra random effects and a residual. Poisson traits are counts with that
log mean (plus log exposure); threshold traits are 1 when it is above
zero.

## Usage

``` r
simulate_rr(
  pedigree,
  n_records = 1,
  ages = NULL,
  VA = diag(c(0.3, 0.1)),
  VPE = 0,
  VR = 0.5,
  mean = 0,
  age_slope = 0,
  family = c("gaussian", "poisson", "threshold"),
  exposure = NULL,
  groups = NULL,
  random = NULL
)
```

## Arguments

- pedigree:

  Data frame of id, dam and sire.

- n_records:

  Records per individual.

- ages:

  Ages to draw from. `NULL` for no age.

- VA:

  Covariance matrix of the genetic polynomial coefficients (intercept,
  then degree 1, 2, ...). With `groups`, group runs fastest: for two
  groups and degree 1, the order is (F, M, F:L1, M:L1). A single number
  is a variance that does not change with age.

- VPE:

  Covariance matrix of the permanent-environment coefficients, the same
  for every group; 0 for none.

- VR:

  Residual variance, one value or one per group. For threshold traits it
  must be 1.

- mean:

  Latent mean at the middle of the age range, one value or one per
  group.

- age_slope:

  Coefficient of the first Legendre polynomial in the mean curve.

- family:

  `"gaussian"`, `"poisson"` or `"threshold"`.

- exposure:

  For Poisson traits, a range `c(low, high)` from which each record's
  exposure is drawn uniformly. The log exposure is added to the linear
  predictor.

- groups:

  Group labels, such as `c("F", "M")`. Individuals are assigned to them
  at random, in column `group`.

- random:

  Named variances of extra random effects, such as `c(sample_id = 0.1)`.
  Each gets a column of 20 levels assigned to records at random.

## Value

A data frame with `animal`, `age`, `group`, `exposure` and the `random`
columns where used, and the trait `y`. The true parameters are in
`attr(x, "truth")`.

## Details

Polynomials use age rescaled to \[-1, 1\] over `range(ages)`. Fits
rescale over the ages in the data, so the true coefficient matrices
apply to a fit when the records span the same range.

## Examples

``` r
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_rr(ped, n_records = 3, ages = 1:5,
                   VA = diag(c(0.3, 0.1)), VPE = diag(c(0.2, 0.05)),
                   family = "poisson", exposure = c(1, 10))
head(dat)
#>   animal age exposure y
#> 1   g0_1   1 6.340607 1
#> 2   g0_1   3 7.834918 5
#> 3   g0_1   4 1.603697 7
#> 4   g0_2   1 9.373251 7
#> 5   g0_2   3 6.707450 4
#> 6   g0_2   5 6.719730 5
```
