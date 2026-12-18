# Fit a random regression animal model

Fits an animal model to one or more traits with
[`MCMCglmm::MCMCglmm()`](https://rdrr.io/pkg/MCMCglmm/man/MCMCglmm.html).
With `age`, the additive genetic value of each individual, and with
`repeated = TRUE` its permanent-environment value, follow a Legendre
polynomial in age (a random regression; Kirkpatrick et al. 1990), so
variances, heritability and repeatability can change with age.

## Usage

``` r
fit_rr_animal(
  data,
  trait,
  pedigree = NULL,
  relmat = NULL,
  id = "animal",
  family = "gaussian",
  offset = NULL,
  covariates = NULL,
  scale_covariates = FALSE,
  random = NULL,
  by = NULL,
  repeated = FALSE,
  age = NULL,
  age_order = 1,
  age_bin = NULL,
  age_mean_order = NULL,
  age_breaks = NULL,
  prune = FALSE,
  drop_incomplete = FALSE,
  prior = c("px", "iw", "px_wide"),
  nitt = 13000,
  burnin = 3000,
  thin = 10,
  progress = interactive() && !isTRUE(getOption("knitr.in.progress")),
  verbose = FALSE,
  ...
)
```

## Arguments

- data:

  Data frame with one row per record.

- trait:

  Column(s) of `data` holding the trait(s). With several traits, a joint
  model estimates genetic, permanent-environment and residual
  covariances between them; missing values are allowed.

- pedigree:

  Data frame of id, dam and sire. Columns named `dam` and `sire` are
  found by name; otherwise the first three columns are used. Unknown
  parents are `0`, `""` or `NA`. Leave `NULL` when you give `relmat`.

- relmat:

  Instead of a pedigree: a relationship matrix with the ids as row and
  column names (such as a genomic relationship matrix), or an `ape`
  phylogeny whose tip labels are the ids.

- id:

  Column of `data` holding the individual ids.

- family:

  `"gaussian"`, `"poisson"` (log link) or `"threshold"` (binary trait,
  probit link, residual variance fixed at 1). One value, or one per
  trait. Traits are fitted in the order Gaussian, Poisson, threshold.

- offset:

  For Poisson traits, a column of `data` holding each record's exposure
  (observation time, area, effort), not its log. The model adds
  log(exposure) to the linear predictor of every Poisson trait, with its
  coefficient fixed at 1 through the prior (MCMCglmm ignores
  [`offset()`](https://rdrr.io/r/stats/offset.html) terms).

- covariates:

  Columns of `data` to fit as fixed effects.

- scale_covariates:

  If `TRUE`, numeric covariates are centred and scaled before fitting
  (kept in `fit$covariate_scaling`).

- random:

  Columns of `data` to fit as extra random effects, one variance each
  (sample, plate, year). They are not linked to the pedigree.

- by:

  Column of `data`, usually sex, splitting records into groups with
  their own means, genetic curves, permanent-environment curves and
  residual variances. Genetic covariances between groups are estimated.

- repeated:

  If `TRUE`, add a permanent-environment effect for individuals with
  several records and report repeatability.

- age:

  Numeric column (age, days in milk) for a random regression.

- age_order:

  Degree of the Legendre polynomial: 0 (no change with age), 1, 2 or 3.
  Give two values, such as `c(2, 1)`, for different genetic and
  permanent-environment degrees.

- age_bin:

  Bin width for `age`, such as 1, 5 or 10. Ages are rounded to the
  nearest multiple of `age_bin` before fitting.

- age_mean_order:

  Degree of the fixed mean curve. Default: the largest of `age_order`,
  and at least 1.

- age_breaks:

  Break points splitting `age` into classes with their own residual
  variances, such as `c(1, 3, 5)`. Not with `by`, which already gives
  each group its own residual variance.

- prune:

  If `TRUE`, drop pedigree members that carry no information
  ([`MCMCglmm::prunePed()`](https://rdrr.io/pkg/MCMCglmm/man/prunePed.html)).
  Results are unchanged.

- drop_incomplete:

  If `TRUE`, drop records with missing values or ids not in the
  pedigree; if `FALSE`, stop.

- prior:

  Prior on each covariance matrix of size `d`. `"px"` (default) is
  parameter expanded with `alpha.V = 1` and `nu = d + 1`, which makes
  every correlation uniform on (-1, 1). `"iw"` is inverse-Wishart with
  `nu = d - 1 + 0.002`, so that each variance has the usual weak
  inverse-gamma(0.001, 0.001) prior; it ties variances and correlations
  together, and in simulations of sex-specific curves it shrank the
  genetic correlation between the sexes toward zero and pushed small
  variances up. `"px_wide"` is parameter expanded with `alpha.V = 1000`
  and `nu = d`, as in many published MCMCglmm scripts; before seeing
  data it puts heritability near 0 or 1 and repeatability near 1, so it
  matters more in small data sets than `"px"` does. All use a scale of
  half the trait variance (1 on the latent scale of Poisson and
  threshold traits). Compare priors with
  [`rr_prior_check()`](https://alexisgarretson.com/rrQG/reference/rr_prior_check.md).
  A list with elements `G` and `R`, written as for
  [`MCMCglmm::MCMCglmm()`](https://rdrr.io/pkg/MCMCglmm/man/MCMCglmm.html),
  is used as given; its blocks must match the model's terms (see
  `fit$structures`, and `fit$prior_spec` of a fit with a named prior).
  The offset prior is added to it.

- nitt, burnin, thin:

  MCMC iterations, burn-in and thinning interval.

- progress:

  Show a progress bar? Runs the chain in a background process and needs
  'callr' and 'cli'. Results are the same. Off by default while knitr
  runs, so the bar stays out of knitted documents.

- verbose:

  Print MCMCglmm's iteration counter? Ignored with `progress = TRUE`.

- ...:

  Passed to
  [`MCMCglmm::MCMCglmm()`](https://rdrr.io/pkg/MCMCglmm/man/MCMCglmm.html).

## Value

An object of class `rr_animal`: a list with the MCMCglmm fit (`model`),
the variance `structures` in MCMCglmm's order, the `age` settings, the
`offset` settings, the records as fitted (`model_data`), the `inputs`
used to refit, and the `call`.

## Details

Age is rescaled to \[-1, 1\] over the observed range and the random
regression uses normalised Legendre polynomials of that rescaled age.
The fixed mean curve uses the same columns.
[`vignette("rrQG")`](https://alexisgarretson.com/rrQG/articles/rrQG.md)
shows the MCMCglmm formulas that each option produces.

The default chain is for a first look only; check convergence with
[`rr_diagnostics()`](https://alexisgarretson.com/rrQG/reference/rr_diagnostics.md)
and run longer chains for results.

## References

Hadfield JD (2010). MCMC methods for multi-response generalized linear
mixed models: the MCMCglmm R package. Journal of Statistical Software
33(2):1-22.
[doi:10.18637/jss.v033.i02](https://doi.org/10.18637/jss.v033.i02)

Kirkpatrick M, Lofsvold D, Bulmer M (1990). Analysis of the inheritance,
selection and evolution of growth trajectories. Genetics 124:979-993.
[doi:10.1093/genetics/124.4.979](https://doi.org/10.1093/genetics/124.4.979)

## See also

[`rrQG()`](https://alexisgarretson.com/rrQG/reference/rrQG.md) for the
results,
[`rr_age_models()`](https://alexisgarretson.com/rrQG/reference/rr_age_models.md)
to choose the polynomial degrees,
[`rr_diagnostics()`](https://alexisgarretson.com/rrQG/reference/rr_diagnostics.md)
for convergence.

## Examples

``` r
# A tiny chain, so the example runs in a few seconds.
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_rr(ped, n_records = 3, ages = 1:4)
fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
                     repeated = TRUE, nitt = 2000, burnin = 500, thin = 5)
fit
#> Animal model for `y` (Gaussian), fitted with MCMCglmm
#>   Records: 900 on 300 individuals
#>   Random regression on `age` (1 to 4): Legendre degree 1 genetic, 1 permanent environment, 1 mean curve
#>   Variance components: animal, permanent, units
#>   Posterior draws kept: 300
rrQG(fit)
#> Animal model for `y` (Gaussian): posterior median [95% HPD interval]
#> Conditional on fixed effects: latent mean set to the records' average fixed-effect prediction.
#> 
#> Latent scale
#>         n   VA                   VP                   h2                  
#> age = 1 222 0.446 [0.315, 0.651] 1.03 [0.864, 1.2]    0.437 [0.346, 0.563]
#> age = 2 226 0.315 [0.209, 0.427] 0.882 [0.789, 0.995] 0.36 [0.251, 0.445] 
#> age = 3 232 0.313 [0.188, 0.414] 0.878 [0.771, 0.998] 0.357 [0.268, 0.471]
#> age = 4 220 0.442 [0.278, 0.65]  1.02 [0.848, 1.19]   0.427 [0.31, 0.557] 
#>         rep                 
#> age = 1 0.469 [0.361, 0.566]
#> age = 2 0.378 [0.294, 0.465]
#> age = 3 0.375 [0.283, 0.464]
#> age = 4 0.459 [0.364, 0.565]
#> 
#> All statistics (variances, means, evolvability): as.data.frame(x).
#> 
#> Genetic correlations between ages (intervals in the data frame)
#>       1     2     3 4
#> 1 1.000              
#> 2 0.932 1.000        
#> 3 0.669 0.898 1.000  
#> 4 0.341 0.665 0.928 1
#> 
#> Some effective sample sizes are below 400.
```
