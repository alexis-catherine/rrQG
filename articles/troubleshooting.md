# Troubleshooting

This page collects the messages rrQG gives, what causes them and what to
do. Most checks run before any MCMC, so problems show up in seconds.
Each example triggers the message on a small simulated data set.

``` r

library(rrQG)
set.seed(10)
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
dat <- simulate_rr(ped, n_records = 3, ages = 1:5, VPE = diag(0.1, 2))
counts <- simulate_rr(ped, n_records = 3, ages = 1:5, VPE = diag(0.1, 2),
                      family = "poisson", exposure = c(1, 10))
quick <- function(...) fit_rr_animal(..., nitt = 300, burnin = 100,
                                     thin = 1)
```

## Records

### Several records per individual

``` r

quick(dat, trait = "y", pedigree = ped, age = "age")
#> Error: Some individuals have more than one record. Set `repeated = TRUE` to add a permanent-environment effect.
```

Repeated records of an individual share more than its genes: without a
permanent-environment effect, that shared part inflates V_A. Add
`repeated = TRUE`. The reverse, `repeated = TRUE` with one record per
individual, is also an error, because the permanent environment cannot
be separated from the residual.

### Missing values and ids not in the pedigree

``` r

dm <- dat
dm$y[1:3] <- NA
dm$animal[4] <- "not_in_pedigree"
quick(dm, trait = "y", pedigree = ped, age = "age", repeated = TRUE)
#> Error: 4 of 900 records cannot be used: 3 with no trait value; 1 with id not in the pedigree or `relmat`. Set `drop_incomplete = TRUE` to drop them.
```

Nothing is dropped silently. `drop_incomplete = TRUE` drops those
records and reports how many. In joint models (several traits) missing
trait values are allowed and imputed by MCMCglmm; missing ids, ages or
covariates are not.

### Column names that rrQG uses

``` r

dr <- dat
dr$units <- dr$y
quick(dr, trait = "units", pedigree = ped, age = "age", repeated = TRUE)
#> Error: Please rename these columns, whose names rrQG uses internally: units
```

`animal`, `permanent`, `units`, `trait`, `log_exposure`, `age_class` and
`L1` to `L3` are names in the MCMCglmm model that rrQG builds. Rename
the column. The id column can be called anything, with `id =`.

### Counts and binary traits

``` r

dc <- counts
dc$y <- dc$y + 0.5
quick(dc, trait = "y", pedigree = ped, family = "poisson", age = "age",
      repeated = TRUE)
#> Error: Poisson trait `y` must hold counts (non-negative whole numbers).
```

Poisson traits must be whole numbers of zero or more, and threshold
traits 0/1, `TRUE`/`FALSE` or a two-level factor. A proportion of
successes out of trials is not a threshold trait; fit the successes as a
count with the trials as `offset`, or analyse the proportion’s logit as
Gaussian.

## Offsets

### `offset()` in a formula term

``` r

quick(counts, trait = "y", pedigree = ped, family = "poisson",
      covariates = "offset(log(exposure))", age = "age", repeated = TRUE)
#> Error: Give the exposure column as `offset = "column"`; MCMCglmm ignores offset() terms.
```

MCMCglmm drops [`offset()`](https://rdrr.io/r/stats/offset.html) terms
without a message, so rrQG refuses them. Give the exposure column as
`offset = "exposure"`
([`vignette("counts-offsets")`](https://alexisgarretson.com/rrQG/articles/counts-offsets.md)).

### Log exposures

``` r

dl <- counts
dl$log_exp <- log(dl$exposure) - 1
quick(dl, trait = "y", pedigree = ped, family = "poisson",
      offset = "log_exp", age = "age", repeated = TRUE)
#> Error: `offset` takes exposures (such as observation time), not their logs, so `log_exp` must be positive.
```

`offset` takes exposures, which must be positive. If the column holds
logs, pass [`exp()`](https://rdrr.io/r/base/Log.html) of it. A column of
exposures that happens to be all positive cannot be told apart from
logs, so check which one you have.

## Age

### Too few distinct ages

``` r

quick(dat[dat$age %in% c(1, 5), ], trait = "y", pedigree = ped,
      age = "age", age_order = 2, repeated = TRUE)
#> Error: `age` needs at least 3 distinct values for polynomials of degree 2.
```

A polynomial of degree k needs at least k + 1 distinct ages, and in
practice many more. With two or three ages, a degree-1 model is the most
the data can support.

### Few records at one end of the age range

``` r

dt <- dat[dat$age > 1 | seq_len(nrow(dat)) %% 10 == 0, ]
fit <- quick(dt, trait = "y", pedigree = ped, age = "age",
             repeated = TRUE)
#> Warning: Under 5% of records in the lowest fifth of the `age` range.
```

The curves at that end rest on a handful of records and on the
polynomial. Results there will have wide intervals at best and be
artefacts at worst. Consider dropping those ages, binning them with
their neighbours (`age_bin`), or reporting only the well-covered range.
[`rrQG()`](https://alexisgarretson.com/rrQG/reference/rrQG.md) prints
the number of individuals at each age.

### Residual age classes with groups

``` r

ds <- simulate_rr(ped, n_records = 3, ages = 1:5, VPE = diag(0.1, 2),
                  VA = diag(c(0.3, 0.3, 0.1, 0.1)), groups = c("F", "M"))
quick(ds, trait = "y", pedigree = ped, age = "age", by = "group",
      age_breaks = 3, repeated = TRUE)
#> Error: `age_breaks` cannot be combined with `by`; each group already has its own residual variance.
```

`by` already gives each group its own residual variance; residuals by
age class and group at once are not supported.

### Ages outside the data

``` r

fit <- quick(dat, trait = "y", pedigree = ped, age = "age",
             repeated = TRUE)
s <- rrQG(fit, ages = c(1, 8))
#> Warning: Ages outside the observed range (1 to 5) are extrapolations: 8
```

Polynomials grow fast outside \[-1, 1\]. Do not report values outside
the observed range.

## Fixed effects

### Covariates that cannot be separated

``` r

dd <- dat
dd$cohort <- ifelse(dd$age > 3, "late", "early")
dd$block <- dd$cohort
quick(dd, trait = "y", pedigree = ped, age = "age",
      covariates = c("cohort", "block"), repeated = TRUE)
#> Error: The fixed effects are confounded: blocklate
```

Two covariates carry the same information. Drop one of them.

### Covariates with a large mean

``` r

dy <- dat
dy$year <- 2000 + sample(0:9, nrow(dy), replace = TRUE)
fit <- quick(dy, trait = "y", pedigree = ped, age = "age",
             covariates = "year", repeated = TRUE)
#> Warning: Covariate(s) `year` have a large mean for their spread; consider
#> `scale_covariates = TRUE`.
```

A covariate like calendar year is nearly collinear with the intercept,
which slows mixing of both. `scale_covariates = TRUE` centres and scales
numeric covariates before fitting; the scaling is stored in
`fit$covariate_scaling`, and `at =` in
[`rrQG()`](https://alexisgarretson.com/rrQG/reference/rrQG.md) takes
values on the original scale.

## Pedigrees and relationship matrices

### Parents missing from the pedigree

``` r

pm <- ped[ped$gen > 0, ]   # founders left out
fit <- quick(dat[dat$animal %in% pm$animal, ], trait = "y",
             pedigree = pm, age = "age", repeated = TRUE)
#> Added 30 parent(s) that were not listed as individuals in `pedigree` as founders.
```

Parents that appear only as dam or sire are added as founders, with a
message. That is usually right, but check that the ids match: a parent
coded `12` in one column and `"012"` in another is two individuals.

### Genomic relationship matrices

A GRM that is not positive definite stops with a message suggesting a
small addition to the diagonal, such as `relmat + diag(0.01, n)`. A GRM
with ids as row and column names can replace the pedigree throughout
(`relmat =`), and so can an `ape` phylogeny with branch lengths.

## Results

### Observed-scale summaries without QGglmm

[`rrQG()`](https://alexisgarretson.com/rrQG/reference/rrQG.md) on a
Poisson or threshold fit needs the QGglmm package for observed-scale
summaries, and says so. Install it, or use `observed = FALSE` for
latent-scale results only.

### Comparing degrees for a joint non-Gaussian model

``` r

counts$z <- counts$y + rnorm(nrow(counts))
fit2 <- quick(counts, trait = c("y", "z"), family = c("poisson", "gaussian"),
              pedigree = ped, age = "age", repeated = TRUE)
rr_age_models(fit2, orders = 0:1)
#> Error: The marginal DIC needs Gaussian traits, or a single Poisson or threshold trait.
```

The marginal DIC is available for Gaussian traits (alone or jointly) and
for a single Poisson or threshold trait. Choose degrees for each trait
alone, then fit the joint model
([`vignette("age-degree")`](https://alexisgarretson.com/rrQG/articles/age-degree.md)).

## Chains

### Low effective sample sizes

[`rrQG()`](https://alexisgarretson.com/rrQG/reference/rrQG.md) ends with
“Some effective sample sizes are below 400” when any summary has fewer
effective draws than that. Run a longer chain, with `thin` set to keep
1,000 to 2,000 draws, and check with
[`rr_diagnostics()`](https://alexisgarretson.com/rrQG/reference/rr_diagnostics.md)
([`vignette("priors-convergence")`](https://alexisgarretson.com/rrQG/articles/priors-convergence.md)).
Slope variances and correlations between distant ages mix slowest.

### No progress bar

The progress bar needs the callr and cli packages and runs MCMCglmm in a
background R process. It is off when R is not interactive and while
knitr runs, so it never ends up in a report. `progress = FALSE` turns it
off; `verbose = TRUE` prints MCMCglmm’s own iteration counter instead.
