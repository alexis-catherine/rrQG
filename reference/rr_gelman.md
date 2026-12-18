# Gelman-Rubin convergence check with several chains

Runs extra chains of the model from dispersed starting values and
computes the Gelman-Rubin statistic (R-hat; Gelman and Rubin 1992) for
every variance parameter and fixed effect.

## Usage

``` r
rr_gelman(
  fit,
  chains = 4,
  cores = getOption("mc.cores", 2L),
  rhat_max = 1.1,
  disperse = 5,
  seed = NULL
)
```

## Arguments

- fit:

  An `rr_animal` fit. It counts as the first chain.

- chains:

  Total number of chains, including `fit`.

- cores:

  Number of chains to run at once (one at a time on Windows).

- rhat_max:

  R-hat values above this are flagged.

- disperse:

  Spread of the starting variances of the extra chains.

- seed:

  Random seed for the extra chains. With `NULL`, one is drawn and stored
  in the result.

## Value

An object of class `rr_gelman`: a list with `psrf` (point estimate and
upper limit for every parameter, and a `flag`), the `fits` (one per
chain) and `pooled`.

## Details

MCMCglmm starts every chain from the same place by default, which makes
R-hat look better than it is. Each extra chain here starts from the
first chain's posterior mean covariance matrices with variances scaled
by a random factor between `1 / disperse` and `disperse` and
correlations moved halfway toward a random correlation matrix. The
chains are pooled into one fit, `pooled`, which
[`rrQG()`](https://alexisgarretson.com/rrQG/reference/rrQG.md) accepts.

## References

Gelman A, Rubin DB (1992). Inference from iterative simulation using
multiple sequences. Statistical Science 7:457-472.
[doi:10.1214/ss/1177011136](https://doi.org/10.1214/ss/1177011136)

## Examples

``` r
# \donttest{
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_rr(ped, n_records = 3, ages = 1:4)
fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
                     repeated = TRUE, nitt = 3000, burnin = 1000, thin = 2)
g <- rr_gelman(fit, chains = 2, cores = 1)
g
#> Gelman-Rubin R-hat over 2 chains: largest 1.006 (L1:(Intercept).permanent)
#> All parameters at or below 1.1.
#> Seed: 1564985972
# }
```
