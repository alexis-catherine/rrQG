# Priors and convergence

Random regression models have many covariance parameters, and the
summaries people report (heritability at the youngest age, cross-sex
correlations, correlations between distant ages) depend on the
least-informed of them. This article covers the three priors rrQG
offers, how to see where the prior is doing the work, and how to check
that a chain has converged.

``` r

library(rrQG)
```

## The priors

Every covariance matrix in the model gets the same kind of prior, chosen
with `prior`:

`"px"` (the default) is parameter expanded, with `alpha.V = 1` and \nu =
d + 1 for a d \times d matrix. Each correlation has a uniform prior on
(-1, 1), and each standard deviation a half-t prior whose density does
not vanish at zero, so variances can be estimated close to zero.

`"iw"` is the inverse-Wishart with \nu = d - 1 + 0.002, so that each
variance has the inverse-gamma(0.001, 0.001) prior that many papers use.
Variances and correlations are tied together: small variances drag their
correlations toward zero, and the prior pushes small variances away from
zero.

`"px_wide"` is parameter expanded with `alpha.V = 1000` and \nu = d,
common in published MCMCglmm scripts. It is the least informative about
each variance, but taken together it says that one component dominates
the others.

The scale of each prior is half the trait variance for Gaussian traits,
and 1 on the latent scale of Poisson and threshold traits.

## What they imply before seeing data

Prior draws of heritability and repeatability at the youngest and oldest
ages, for a sex-specific Poisson model of degree 1 with permanent
environment and a sample effect:

| Prior | h^2, median (95% interval) | Repeatability, median (95% interval) | Cross-sex r_G, 95% interval |
|----|----|----|----|
| `"px"` | 0.35 (0.005 to 0.97) | 0.81 (0.07 to 0.99) | -0.95 to 0.95 |
| `"px_wide"` | 0.50 (0.001 to 0.999) | 0.98 (0.04 to 1) | -0.997 to 0.997 |
| `"iw"` | near 0 | near 0 | -1 to 1 |

The wide prior piles heritability at 0 and 1 and puts repeatability near
1, because one of the wide components almost always dwarfs the rest. The
inverse-Wishart, with its tiny \nu, puts most of its mass on variances
near zero.

## What they do with data

In four simulated data sets of the sex-specific design above (1,200
individuals, three records each), the 95% intervals of the main
summaries covered the truth 93% of the time under `"px"`, 93% under
`"px_wide"` and 63% under `"iw"`. `"px"` and `"px_wide"` gave nearly the
same estimates and widths. `"iw"` pushed repeatability up (25% coverage)
and pulled the cross-sex genetic correlation toward zero (17% coverage).
With a few thousand records the choice between the two
parameter-expanded priors rarely matters; with a few hundred it can.

## A small data set

Four hundred individuals with two records each give the prior more room:

``` r

set.seed(9)
ped <- simulate_pedigree(n_gen = 3, n_per_gen = 100, n_sires = 10)
dat <- simulate_rr(ped, n_records = 2, ages = 1:5,
                   VA = matrix(c(0.30, 0.05,
                                 0.05, 0.10), 2),
                   VPE = 0.15, VR = 0.3)
fits <- lapply(c(px = "px", iw = "iw", px_wide = "px_wide"), function(p)
  fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
                repeated = TRUE, prior = p,
                nitt = 13000, burnin = 3000, thin = 10))
```

``` r

pick <- function(fit) {
  s <- rrQG(fit, ages = c(1, 5))
  s <- s[s$stat %in% c("h2", "rep", "rG_age"), ]
  setNames(round(s$estimate, 2), s$parameter)
}
do.call(rbind, lapply(fits, pick))
#>         h2[age=1] rep[age=1] h2[age=5] rep[age=5] rG_age[age=1~5]
#> px           0.52       0.69      0.51       0.72            0.36
#> iw           0.49       0.72      0.43       0.76            0.38
#> px_wide      0.53       0.69      0.49       0.73            0.35
```

The two parameter-expanded priors agree to within a few hundredths. The
inverse-Wishart gives a lower heritability at age 5 and a slightly
higher repeatability, the direction seen in the simulations.

[`rr_prior_check()`](https://alexisgarretson.com/rrQG/reference/rr_prior_check.md)
draws from the prior of a fit, computes the same summaries, and sets
prior and posterior intervals side by side. A summary whose posterior
interval is more than half as wide as its prior interval is flagged: the
data have not said much about it.

``` r

rr_prior_check(fits$px, ages = c(1, 5), seed = 1)
#> Prior ("px") and posterior, median [95% interval]
#>  parameter       prior                  posterior               width_ratio
#>  VA[age=1]       1.5 [0.046, 49.8]      0.446 [0.275, 0.677]    0.01       
#>  VPE[age=1]      1.59 [0.0433, 48.6]    0.142 [0.0438, 0.273]   0.00       
#>  VR[age=1]       0.596 [0.117, 17.6]    0.275 [0.227, 0.332]    0.01       
#>  VP[age=1]       6.71 [0.849, 109]      0.873 [0.731, 1.08]     0.00       
#>  h2[age=1]       0.319 [0.00505, 0.969] 0.519 [0.344, 0.665]    0.33       
#>  rep[age=1]      0.88 [0.0822, 0.996]   0.685 [0.585, 0.76]     0.19       
#>  VA[age=5]       1.43 [0.0401, 59.8]    0.502 [0.243, 0.787]    0.01       
#>  VPE[age=5]      1.66 [0.046, 52.6]     0.205 [0.0686, 0.447]   0.01       
#>  VR[age=5]       0.596 [0.117, 17.6]    0.275 [0.227, 0.332]    0.01       
#>  VP[age=5]       6.39 [0.89, 150]       0.997 [0.819, 1.24]     0.00       
#>  h2[age=5]       0.314 [0.00315, 0.975] 0.511 [0.268, 0.679]    0.42       
#>  rep[age=5]      0.879 [0.0915, 0.996]  0.724 [0.626, 0.8]      0.19       
#>  rG_age[age=1~5] -0.137 [-0.999, 0.998] 0.364 [-0.00628, 0.664] 0.34       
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
#> Seed: 1
```

Nothing is flagged here: the posterior of every summary is less than
half as wide as its prior, though heritability and the correlation
between ages 1 and 5 come closest. When a summary that matters to the
conclusions is flagged, refit with another prior and report how much it
changes.

## Convergence within a chain

[`rr_diagnostics()`](https://alexisgarretson.com/rrQG/reference/rr_diagnostics.md)
reports, for every variance component and fixed effect, the effective
sample size, the autocorrelation between kept draws, and the
Heidelberger-Welch test (Heidelberger and Welch 1983):

``` r

d <- rr_diagnostics(fits$px)
d
#> 7 of 9 parameters have ESS below 400 or autocorrelation above 0.1; run a longer chain.
#> Heidelberger-Welch: 0 of 9 parameters fail the stationarity test (lengthen the burn-in) and 3 the half-width test (run longer; harmless for a mean near 0 if its ESS is fine).
#> 
#> Flagged parameters
#>  part                         parameter ess autocorr stationarity
#>   VCV          L1:(Intercept).permanent 138    0.636       passed
#>   VCV             L1:(Intercept).animal 272    0.490       passed
#>   VCV    (Intercept):(Intercept).animal 297    0.414       passed
#>   VCV                   L1:L1.permanent 321    0.514       passed
#>   VCV (Intercept):(Intercept).permanent 356    0.475       passed
#>   VCV                      L1:L1.animal 747    0.145       passed
#>   VCV                             units 773    0.128       passed
#>  halfwidth_test
#>          failed
#>          failed
#>          passed
#>          failed
#>          passed
#>          passed
#>          passed
#> 
#> All autocorrelations are in $autocorr and all Heidelberger-Welch tests in $heidel.
```

The stationarity part of the Heidelberger-Welch test asks whether the
start of the chain still drifts, which means the burn-in was too short.
The half-width part asks whether the chain is long enough to estimate
the posterior mean to within 10% of its size; it can fail for parameters
near zero (covariances, small variances) even when the chain mixes well,
so half-width failures are reported but not flagged. `d$autocorr` has
autocorrelations at longer lags, and `d$heidel` the full test results.

Effective sample sizes below 400 for variance components are common with
the default chain (13,000 iterations). For results, 100,000 to 500,000
iterations with `thin` set so that around 1,000 to 2,000 draws are kept
are typical for random regression models; slope variances and
covariances mix slowest.

## Convergence across chains

The Gelman-Rubin statistic compares chains started from different
places. MCMCglmm starts every chain from the same values unless told
otherwise, which makes \hat{R} look better than it is.
[`rr_gelman()`](https://alexisgarretson.com/rrQG/reference/rr_gelman.md)
runs extra chains from dispersed starting values: variances scaled by a
random factor between 1/5 and 5 and correlations moved halfway toward a
random correlation matrix.

``` r

g <- rr_gelman(fits$px, chains = 3, cores = 3, seed = 1)
g
#> Gelman-Rubin R-hat over 3 chains: largest 1.002 ((Intercept):(Intercept).permanent)
#> All parameters at or below 1.1.
#> Seed: 1
```

`g$pooled` combines the chains into one fit that
[`rrQG()`](https://alexisgarretson.com/rrQG/reference/rrQG.md) and
[`rr_diagnostics()`](https://alexisgarretson.com/rrQG/reference/rr_diagnostics.md)
accept; the diagnostics then split it back into its chains.

## Checks on the data

A model can converge and still fail to describe the data.
[`rr_ppc()`](https://alexisgarretson.com/rrQG/reference/rr_ppc.md)
simulates replicate data sets from posterior draws and compares the
mean, variance, maximum and upper quantiles with those of the data
([`vignette("counts-offsets")`](https://alexisgarretson.com/rrQG/articles/counts-offsets.md)
shows it on counts).

## References

Gelman A, Rubin DB (1992). Inference from iterative simulation using
multiple sequences. Statistical Science 7:457-472.

Heidelberger P, Welch PD (1983). Simulation run length control in the
presence of an initial transient. Operations Research 31:1109-1144.
