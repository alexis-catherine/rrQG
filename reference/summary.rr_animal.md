# MCMCglmm summary of a random regression fit

What [`summary()`](https://rdrr.io/r/base/summary.html) gives for the
underlying MCMCglmm model: DIC, variance components and fixed effects,
with intervals and effective sample sizes. In it, `L1`, `L2`, ... are
the Legendre polynomials of rescaled age, and `log_exposure` is the
offset, whose coefficient should be 1. For heritability and
repeatability by age, use
[`rrQG()`](https://alexisgarretson.com/rrQG/reference/rrQG.md).

## Usage

``` r
# S3 method for class 'rr_animal'
summary(object, ...)
```

## Arguments

- object:

  An `rr_animal` fit.

- ...:

  Passed to MCMCglmm's summary method.

## Value

MCMCglmm's summary object.
