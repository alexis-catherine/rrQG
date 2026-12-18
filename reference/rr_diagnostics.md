# Convergence diagnostics of a fit

Effective sample size, autocorrelation between kept draws
([`coda::autocorr.diag()`](https://rdrr.io/pkg/coda/man/autocorr.diag.html))
and the Heidelberger-Welch test
([`coda::heidel.diag()`](https://rdrr.io/pkg/coda/man/heidel.diag.html))
for every variance parameter and fixed effect of the model, with a short
verdict. Run longer chains (larger `nitt`, `burnin` and `thin`) when any
are flagged. With an offset, also checks that its coefficient stayed at
1.

## Usage

``` r
rr_diagnostics(
  fit,
  ess_min = 400,
  autocorr_max = 0.1,
  lags = c(1, 5, 10, 50),
  heidel_eps = 0.1,
  heidel_pvalue = 0.05
)
```

## Arguments

- fit:

  An `rr_animal` fit, or the `pooled` fit from
  [`rr_gelman()`](https://alexisgarretson.com/rrQG/reference/rr_gelman.md).

- ess_min:

  Effective sample sizes below this are flagged.

- autocorr_max:

  Lag-1 autocorrelations (between kept draws) above this are flagged.

- lags:

  Lags, in kept draws, at which autocorrelations are reported in
  `autocorr`. Lags as long as the chain are dropped. Lag 1 is always
  included because the flags use it.

- heidel_eps, heidel_pvalue:

  Passed to
  [`coda::heidel.diag()`](https://rdrr.io/pkg/coda/man/heidel.diag.html)
  as `eps` (the target ratio of the half-width to the mean) and `pvalue`
  (the level of the stationarity test).

## Value

An object of class `rr_diagnostics`: a list with

- `table`: one row per parameter with `part` (`"VCV"` or `"Sol"`),
  `parameter`, `ess`, `autocorr` (lag 1), `stationarity` and
  `halfwidth_test` (`"passed"`, `"failed"` or `"not run"`; a parameter
  fails if it fails in any chain) and `flag`;

- `autocorr`: `part`, `parameter` and one column per lag (`lag_1`,
  `lag_5`, ...);

- `heidel`: the Heidelberger-Welch tests, with `part`, `parameter`,
  `chain` (pooled fits only), `stationarity`, `start_draw` (first kept
  draw of the stationary part), `p_value`, `halfwidth_test`, `mean` and
  `halfwidth`;

- `verdict`: the summary lines that are printed first.

A parameter is flagged when its ESS is low, its lag-1 autocorrelation is
high or it fails the stationarity test. Half-width failures are reported
but not flagged.

## Details

The Heidelberger-Welch test has two parts. The stationarity test asks
whether the chain still drifts at its start; a failure means the burn-in
was too short. The half-width test asks whether the chain is long enough
to estimate the posterior mean to within `heidel_eps` of its size; it
can fail for parameters whose mean is close to 0 even when the chain
mixes well, so read those failures alongside the ESS.

A pooled fit from
[`rr_gelman()`](https://alexisgarretson.com/rrQG/reference/rr_gelman.md)
is split back into its chains first: effective sample sizes are summed
over chains, autocorrelations are averaged over chains, and the
Heidelberger-Welch tests are run on each chain.

## References

Heidelberger P, Welch PD (1983). Simulation run length control in the
presence of an initial transient. Operations Research 31:1109-1144.
[doi:10.1287/opre.31.6.1109](https://doi.org/10.1287/opre.31.6.1109)

## Examples

``` r
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_rr(ped, n_records = 3, ages = 1:4)
fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
                     repeated = TRUE, nitt = 2000, burnin = 500, thin = 5)
d <- rr_diagnostics(fit)
d
#> 9 of 9 parameters have ESS below 400 or autocorrelation above 0.1; run a longer chain.
#> Heidelberger-Welch: 0 of 9 parameters fail the stationarity test (lengthen the burn-in) and 6 the half-width test (run longer; harmless for a mean near 0 if its ESS is fine).
#> 
#> Flagged parameters
#>  part                         parameter   ess autocorr stationarity
#>   VCV                   L1:L1.permanent  53.0  0.59034       passed
#>   VCV (Intercept):(Intercept).permanent  89.8  0.59391       passed
#>   VCV          L1:(Intercept).permanent  98.3  0.62819       passed
#>   VCV             L1:(Intercept).animal 139.9  0.36250       passed
#>   VCV                      L1:L1.animal 147.5  0.15603       passed
#>   VCV    (Intercept):(Intercept).animal 178.8  0.10708       passed
#>   Sol                       (Intercept) 197.9  0.08935       passed
#>   VCV                             units 300.0  0.00401       passed
#>   Sol                                L1 300.0  0.03613       passed
#>  halfwidth_test
#>          failed
#>          failed
#>          failed
#>          failed
#>          passed
#>          passed
#>          failed
#>          passed
#>          failed
#> 
#> All autocorrelations are in $autocorr and all Heidelberger-Welch tests in $heidel.
d$heidel
#>   part                         parameter stationarity start_draw    p_value
#> 1  VCV    (Intercept):(Intercept).animal       passed          1 0.81844665
#> 2  VCV             L1:(Intercept).animal       passed          1 0.28311301
#> 3  VCV                      L1:L1.animal       passed          1 0.10488674
#> 4  VCV (Intercept):(Intercept).permanent       passed          1 0.19751993
#> 5  VCV          L1:(Intercept).permanent       passed          1 0.49183534
#> 6  VCV                   L1:L1.permanent       passed          1 0.32701303
#> 7  VCV                             units       passed          1 0.13626832
#> 8  Sol                       (Intercept)       passed         61 0.05467853
#> 9  Sol                                L1       passed          1 0.06075405
#>   halfwidth_test         mean   halfwidth
#> 1         passed  0.300964297 0.007820620
#> 2         failed -0.003031207 0.004069174
#> 3         passed  0.099460992 0.004998433
#> 4         failed  0.014685452 0.004239933
#> 5         failed  0.001220956 0.001148034
#> 6         failed  0.012566424 0.004424827
#> 7         passed  0.546464383 0.004114434
#> 8         failed -0.042034389 0.011088969
#> 9         failed  0.020868008 0.005747828
```
