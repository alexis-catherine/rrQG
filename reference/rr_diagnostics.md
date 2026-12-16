# Convergence diagnostics of a fit

Effective sample size and autocorrelation between successive kept draws
for every variance parameter and fixed effect of the model, with a short
verdict. Run longer chains (larger `nitt`, `burnin` and `thin`) when any
are flagged. With an offset, also checks that its coefficient stayed at
1.

## Usage

``` r
rr_diagnostics(fit, ess_min = 400, autocorr_max = 0.1)
```

## Arguments

- fit:

  An `rr_animal` fit.

- ess_min:

  Effective sample sizes below this are flagged.

- autocorr_max:

  Lag-1 autocorrelations (between kept draws) above this are flagged.

## Value

An object of class `rr_diagnostics`: a list with `table` (one row per
parameter: `part` (`"VCV"` or `"Sol"`), `parameter`, `ess`, `autocorr`,
`flag`) and `verdict`.

## Examples

``` r
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_rr(ped, n_records = 3, ages = 1:4)
fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
                     repeated = TRUE, nitt = 2000, burnin = 500, thin = 5)
rr_diagnostics(fit)
#> 11 of 11 parameters have ESS below 400 or autocorrelation above 0.1; run a longer chain.
#> 
#> Flagged parameters
#>  part                         parameter   ess autocorr
#>   VCV                   L1:L1.permanent  53.0  0.59034
#>   VCV (Intercept):(Intercept).permanent  89.8  0.59391
#>   VCV          (Intercept):L1.permanent  98.3  0.62819
#>   VCV          L1:(Intercept).permanent  98.3  0.62819
#>   VCV             L1:(Intercept).animal 139.9  0.36250
#>   VCV             (Intercept):L1.animal 139.9  0.36250
#>   VCV                      L1:L1.animal 147.5  0.15603
#>   VCV    (Intercept):(Intercept).animal 178.8  0.10708
#>   Sol                       (Intercept) 197.9  0.08935
#>   VCV                             units 300.0  0.00401
#>   Sol                                L1 300.0  0.03613
```
