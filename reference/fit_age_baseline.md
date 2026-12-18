# Fit an animal model with age as a fixed effect only

Fits the usual repeated-measures animal model: age enters the fixed
effects only, and each individual has one additive genetic value and one
permanent-environment value that apply at every age. Variances,
heritability and repeatability therefore do not change with age (unless
residual variances differ by age class through `age_breaks`).

## Usage

``` r
fit_age_baseline(
  data,
  trait,
  pedigree = NULL,
  id = "animal",
  family = "gaussian",
  offset = NULL,
  age,
  age_effect = c("linear", "quadratic", "cubic", "factor"),
  age_bin = NULL,
  age_breaks = NULL,
  covariates = NULL,
  random = NULL,
  by = NULL,
  repeated = TRUE,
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

- age:

  Numeric column of `data` holding age.

- age_effect:

  How age enters the fixed effects: `"linear"`, `"quadratic"`, `"cubic"`
  or `"factor"`.

- age_bin:

  Bin width for `age`, such as 1, 5 or 10. Ages are rounded to the
  nearest multiple before fitting; with `age_effect = "factor"`, this
  sets the age classes.

- age_breaks:

  Break points splitting `age` into classes with their own residual
  variances. Not with `by` or `age_effect = "factor"`.

- covariates:

  Columns of `data` to fit as fixed effects.

- random:

  Columns of `data` to fit as extra random effects, one variance each
  (sample, plate, year). They are not linked to the pedigree.

- by:

  Column of `data`, usually sex, splitting records into groups with
  their own means, genetic curves, permanent-environment curves and
  residual variances. Genetic covariances between groups are estimated.

- repeated:

  If `TRUE` (default), add a permanent-environment effect.

- ...:

  Passed to
  [`fit_rr_animal()`](https://alexisgarretson.com/rrQG/reference/fit_rr_animal.md),
  such as `nitt`, `burnin`, `thin`, `prior` or `relmat`.

## Value

An `rr_animal` fit (see
[`fit_rr_animal()`](https://alexisgarretson.com/rrQG/reference/fit_rr_animal.md)),
with `baseline` describing the age effect.

## Details

Use it as a baseline before a random regression: compare the two with
[`rr_compare_models()`](https://alexisgarretson.com/rrQG/reference/rr_compare_models.md),
and keep the random regression only if it fits clearly better. The fit
is an ordinary `rr_animal` object, so
[`rrQG()`](https://alexisgarretson.com/rrQG/reference/rrQG.md),
[`rr_diagnostics()`](https://alexisgarretson.com/rrQG/reference/rr_diagnostics.md),
[`rr_ppc()`](https://alexisgarretson.com/rrQG/reference/rr_ppc.md) and
the other tools work on it.

With `age_effect = "linear"`, `"quadratic"` or `"cubic"`, the fixed
effect of age is a polynomial (Legendre polynomials of age rescaled to
\[-1, 1\], which give the same fit as raw powers of age). With
`"factor"`, every age (after `age_bin`) gets its own mean, which makes
no assumption about the shape of the age curve but needs records at
every age.

## See also

[`fit_rr_animal()`](https://alexisgarretson.com/rrQG/reference/fit_rr_animal.md)
for the random regression, and
[`rr_compare_models()`](https://alexisgarretson.com/rrQG/reference/rr_compare_models.md)
to compare the two.

## Examples

``` r
set.seed(1)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_rr(ped, n_records = 3, ages = 1:4, VPE = 0.2,
                   family = "poisson", exposure = c(1, 10))
base <- fit_age_baseline(dat, trait = "y", pedigree = ped, age = "age",
                         family = "poisson", offset = "exposure",
                         nitt = 1500, burnin = 500, thin = 5)
base
#> Animal model for `y` (Poisson, log link), fitted with MCMCglmm
#>   Records: 900 on 300 individuals
#>   Age `age` in the fixed effects only: linear curve; one genetic and one permanent-environment value per individual
#>   Offset: log(`exposure`), exposures 1.02 to 9.98
#>   Variance components: animal, permanent, units
#>   Posterior draws kept: 200
rrQG(base)
#> Animal model for `y` (Poisson, log link): posterior median [95% HPD interval]
#> Conditional on fixed effects: latent mean set to the records' average fixed-effect prediction.
#> Offset log(`exposure`): summaries are for exposure = 5.705.
#> Latent scale of Poisson traits is the log scale, of threshold traits the probit scale; genetic correlations are the same on both scales.
#> 
#> Latent scale
#>         n   VA                    VP                 h2                   
#> age = 1 222 0.305 [0.0734, 0.551] 1.11 [0.963, 1.28] 0.272 [0.0698, 0.452]
#> age = 2 226 0.305 [0.0734, 0.551] 1.11 [0.963, 1.28] 0.272 [0.0698, 0.452]
#> age = 3 232 0.305 [0.0734, 0.551] 1.11 [0.963, 1.28] 0.272 [0.0698, 0.452]
#> age = 4 220 0.305 [0.0734, 0.551] 1.11 [0.963, 1.28] 0.272 [0.0698, 0.452]
#>         rep                
#> age = 1 0.438 [0.356, 0.52]
#> age = 2 0.438 [0.356, 0.52]
#> age = 3 0.438 [0.356, 0.52]
#> age = 4 0.438 [0.356, 0.52]
#> 
#> Observed scale
#>         n   mean_obs          VA_obs            h2_obs               
#> age = 1 222 8.63 [6.99, 9.98] 22.1 [4.22, 49.3] 0.139 [0.0483, 0.233]
#> age = 2 226 9.59 [8.02, 11.3] 27 [5.72, 61.5]   0.14 [0.0459, 0.231] 
#> age = 3 232 10.6 [8.33, 12.2] 33.2 [6.72, 74.3] 0.141 [0.0461, 0.232]
#> age = 4 220 11.8 [9.53, 14.2] 40.5 [8.48, 92.1] 0.141 [0.0489, 0.235]
#>         rep_obs             
#> age = 1 0.288 [0.222, 0.346]
#> age = 2 0.29 [0.232, 0.357] 
#> age = 3 0.292 [0.233, 0.358]
#> age = 4 0.293 [0.234, 0.359]
#> 
#> All statistics (variances, means, evolvability): as.data.frame(x).
#> 
#> Some effective sample sizes are below 400.
```
