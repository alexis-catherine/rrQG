# From an MCMCglmm script

Many random regression analyses already exist as MCMCglmm scripts. This
article maps such a script onto
[`fit_rr_animal()`](https://alexisgarretson.com/rrQG/reference/fit_rr_animal.md),
lists where the two differ, and shows how to carry a hand-written prior
across. The chains are a few hundred iterations, enough to build the
model, not to estimate it.

``` r

library(rrQG)
set.seed(8)
ped <- simulate_pedigree(n_gen = 3, n_per_gen = 200, n_sires = 20)
dat <- simulate_rr(ped, n_records = 3, ages = 1:6,
                   VA = diag(c(0.3, 0.3, 0.1, 0.1)),
                   VPE = diag(c(0.1, 0.02)), family = "poisson",
                   exposure = c(1, 10), groups = c("F", "M"),
                   random = c(sample_id = 0.05))
names(dat)[names(dat) == "group"] <- "sex"
```

## A typical script

A sex-specific random regression for a count, with an exposure offset, a
permanent environment per sex, a sample effect and a residual per sex:

``` r

prior <- list(
  G = list(G1 = list(V = diag(4), nu = 4, alpha.mu = rep(0, 4),
                     alpha.V = diag(1000, 4)),
           G2 = list(V = diag(2), nu = 2, alpha.mu = rep(0, 2),
                     alpha.V = diag(1000, 2)),
           G3 = list(V = diag(2), nu = 2, alpha.mu = rep(0, 2),
                     alpha.V = diag(1000, 2)),
           G4 = list(V = 1, nu = 1, alpha.mu = 0, alpha.V = 1000)),
  R = list(V = diag(2), nu = 0.002))
MCMCglmm(count ~ age + sex + offset(log(exposure)),
         random = ~ us(sex + sex:age):animal +
           us(at.level(sex, 1) + at.level(sex, 1):age):pe +
           us(at.level(sex, 2) + at.level(sex, 2):age):pe + sample_id,
         rcov = ~ idh(sex):units, family = "poisson",
         pedigree = ped, data = dat, prior = prior)
```

## The same model in rrQG

``` r

fit <- fit_rr_animal(dat, trait = "y", family = "poisson",
                     offset = "exposure", pedigree = ped,
                     age = "age", age_order = 1, by = "sex",
                     repeated = TRUE, random = "sample_id",
                     prior = "px_wide", nitt = 600, burnin = 100, thin = 1)
print(fit$model$Fixed$formula, showEnv = FALSE)
#> y ~ sex - 1 + sex:L1 + log_exposure
print(fit$model$Random$formula, showEnv = FALSE)
#> ~us(sex + sex:L1):animal + us(at.level(sex, "F") + at.level(sex, 
#>     "F"):L1):permanent + us(at.level(sex, "M") + at.level(sex, 
#>     "M"):L1):permanent + sample_id
print(fit$model$Residual$formula, showEnv = FALSE)
#> ~us(at.level(sex, "F")):units + us(at.level(sex, "M")):units
```

Line by line: `us(sex + sex:age):animal` is `by = "sex"` with
`age_order = 1`; the two `at.level(sex, k)` permanent-environment terms
are `repeated = TRUE` with `by`; `sample_id` is `random = "sample_id"`;
`idh(sex):units` is the per-sex residual that `by` always gives (written
as one `us(at.level())` term per sex, which is the same model).

## Where they differ

The offset. `offset(log(exposure))` is dropped by MCMCglmm without a
message, so the script above has no offset at all. rrQG puts log
exposure in the fixed effects with its coefficient held at 1 by the
prior
([`vignette("counts-offsets")`](https://alexisgarretson.com/rrQG/articles/counts-offsets.md)).

Age. The script uses age as recorded, or centred, in the fixed part and
often a rescaled age in the random part. rrQG rescales age to \[-1, 1\]
over the observed range and uses the same normalised Legendre columns
(`L1`, `L2`, …) in both. With degree 1 the fit is the same model as one
with any linear transformation of age, but the coefficient matrices are
on a different scale, and the intercept is the value at mid-age. Compare
results through V_A(t), h^2(t) and correlations at given ages, not
through the coefficient matrices.

The mean curve. In the script the sexes share an age slope in the mean
(`count ~ age + sex`). With `by`, rrQG fits a separate mean curve per
sex (`sex - 1 + sex:L1`). For a shared slope, use `covariates = "sex"`
without `by`, which also shares the random curves
([`vignette("by-sex")`](https://alexisgarretson.com/rrQG/articles/by-sex.md)).

Downstream calculations. Scripts often compute heritability with
[`QGglmm::QGparams()`](https://rdrr.io/pkg/QGglmm/man/QGparams.html) on
a set of random predictions, with the sample variance in one denominator
and not the other, or the fixed effects on one scale and not the other.
[`rrQG()`](https://alexisgarretson.com/rrQG/reference/rrQG.md) applies
the same choices to both scales and prints them in the header
([`vignette("latent-observed")`](https://alexisgarretson.com/rrQG/articles/latent-observed.md)).

## Priors

`prior = "px_wide"` is the parameter-expanded prior in the script:
`alpha.V = 1000` and `nu` equal to the dimension on every G term. The
default `prior = "px"` uses `alpha.V = 1` and `nu = d + 1`. With a few
thousand records the two gave the same answers in simulation, but before
seeing data the wide prior puts heritability near 0 or 1 and
repeatability near 1
([`vignette("priors-convergence")`](https://alexisgarretson.com/rrQG/articles/priors-convergence.md)).

The prior rrQG built is in `fit$prior_spec`, and the structures it
belongs to, in MCMCglmm’s order, in `fit$structures`:

``` r

fit$structures[c("name", "dim", "term")]
#>          name dim                                                     term
#> 1      animal   4                                  us(sex + sex:L1):animal
#> 2 permanent:F   2 us(at.level(sex, "F") + at.level(sex, "F"):L1):permanent
#> 3 permanent:M   2 us(at.level(sex, "M") + at.level(sex, "M"):L1):permanent
#> 4   sample_id   1                                                sample_id
#> 5     units:F   1                             us(at.level(sex, "F")):units
#> 6     units:M   1                             us(at.level(sex, "M")):units
str(fit$prior_spec$G$G1)
#> List of 4
#>  $ V       : num [1:4, 1:4] 1 0 0 0 0 1 0 0 0 0 ...
#>  $ nu      : num 4
#>  $ alpha.mu: num [1:4] 0 0 0 0
#>  $ alpha.V : num [1:4, 1:4] 1000 0 0 0 0 1000 0 0 0 0 ...
```

A hand-written prior list can be passed to `prior` as it is, as long as
its G and R blocks match `fit$structures` in number, order and size.
rrQG adds the offset prior to it.

``` r

my_prior <- list(
  G = list(G1 = list(V = diag(4), nu = 4, alpha.mu = rep(0, 4),
                     alpha.V = diag(1000, 4)),
           G2 = list(V = diag(2), nu = 2, alpha.mu = rep(0, 2),
                     alpha.V = diag(1000, 2)),
           G3 = list(V = diag(2), nu = 2, alpha.mu = rep(0, 2),
                     alpha.V = diag(1000, 2)),
           G4 = list(V = 1, nu = 1, alpha.mu = 0, alpha.V = 1000)),
  R = list(R1 = list(V = 1, nu = 0.002), R2 = list(V = 1, nu = 0.002)))
fit_own <- fit_rr_animal(dat, trait = "y", family = "poisson",
                         offset = "exposure", pedigree = ped,
                         age = "age", by = "sex", repeated = TRUE,
                         random = "sample_id", prior = my_prior,
                         nitt = 600, burnin = 100, thin = 1)
fit_own$prior_spec$B$mu
#> [1] 0 0 1 0 0
```

A list whose blocks do not match stops before any MCMC, naming the
expected sizes:

``` r

bad <- my_prior
bad$G$G1 <- list(V = diag(2), nu = 2)
fit_rr_animal(dat, trait = "y", family = "poisson", offset = "exposure",
              pedigree = ped, age = "age", by = "sex", repeated = TRUE,
              random = "sample_id", prior = bad)
#> Error: `prior$G` has blocks of size 2, 2, 2, 1 but the model needs 4, 2, 2, 1.
```

## Arguments passed through

Anything in `...` goes to `MCMCglmm()`, such as `pr = TRUE` to keep the
random effects or `start` for starting values. `fit$model` is the
MCMCglmm object itself, so any code written for MCMCglmm output works on
it.
