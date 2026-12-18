# Plot heritability, repeatability and variances by age

`type = "age"` draws one panel per statistic, with the estimate by age
and its interval as a ribbon, one colour per group. Correlations between
groups (`"rG_groups"`) and traits (`"rG_traits"`) can be panels too;
they are drawn only at ages where both groups (or traits) have records.
`type = "partition"` draws the share of phenotypic variance of each
component at one age, as stacked bars per group.

## Usage

``` r
# S3 method for class 'rrQG_summary'
plot(
  x,
  type = c("age", "partition"),
  stats = c("VA", "h2", "rep"),
  trait = NULL,
  fixed = NULL,
  age = NULL,
  colours = NULL,
  show_n = TRUE,
  ...
)
```

## Arguments

- x:

  An `rrQG_summary` from
  [`rrQG()`](https://alexisgarretson.com/rrQG/reference/rrQG.md).

- type:

  `"age"` or `"partition"`.

- stats:

  Statistics to draw with `type = "age"`, such as
  `c("VA", "h2", "rep", "h2_obs", "rG_groups")`.

- trait:

  Trait to draw, for joint models. Default: the first.

- fixed:

  Fixed-effect handling to draw, when the summary has both.

- age:

  For `type = "partition"`, the age at which to partition. Default: the
  middle of the ages in `x`.

- colours:

  Colours, one per group (named by group to match them). Default: the
  Okabe-Ito palette.

- show_n:

  Print the number of individuals at each age along the top of each
  panel.

- ...:

  Passed to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

`x`, invisibly.

## Details

For your own figures, `as.data.frame(x)` (or `tidy(x)` with 'generics')
gives the same numbers.

## Examples

``` r
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_rr(ped, n_records = 3, ages = 1:4, VPE = diag(0.1, 2))
fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
                     repeated = TRUE, nitt = 2000, burnin = 500, thin = 5)
s <- rrQG(fit)
plot(s, stats = c("VA", "h2", "rep"))

plot(s, type = "partition")
```
