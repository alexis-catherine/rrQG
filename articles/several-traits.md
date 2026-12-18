# Several traits

Two traits measured on the same individuals over their lives, such as
yearly breeding success and body mass, can share genes at some ages and
not others. A joint model estimates the genetic covariance between their
curves, and rrQG reports the genetic correlation between the traits at
each age. Traits can be Gaussian, Poisson or threshold in any
combination.

``` r

library(rrQG)
```

## Simulated data

A count with an offset and a Gaussian trait, recorded together at ages 1
to 6. The genetic intercepts of the two traits are correlated (0.35),
and so are the slopes (0.22).
[`simulate_rr()`](https://alexisgarretson.com/rrQG/reference/simulate_rr.md)
simulates one trait, so the second is built from breeding values drawn
with MCMCglmm.

``` r

set.seed(7)
ped <- simulate_pedigree(n_gen = 3, n_per_gen = 300, n_sires = 30)
# Order: count intercept, mass intercept, count slope, mass slope.
VA <- matrix(c(0.30, 0.12, 0.03, 0.00,
               0.12, 0.40, 0.00, 0.04,
               0.03, 0.00, 0.08, 0.02,
               0.00, 0.04, 0.02, 0.10), 4)
dat <- simulate_rr(ped, n_records = 3, ages = 1:6, VA = 0.01, VR = 0.2,
                   family = "poisson", exposure = c(1, 10))
bv <- MCMCglmm::rbv(ped[c("animal", "dam", "sire")], VA)
rownames(bv) <- ped$animal
x <- -1 + 2 * (dat$age - 1) / 5          # age rescaled to [-1, 1]
phi <- cbind(1, sqrt(3 / 2) * x)         # Legendre degree 0 and 1
u <- bv[as.character(dat$animal), ]
pe <- matrix(rnorm(2 * nrow(ped), 0, sqrt(0.15)), nrow(ped),
             dimnames = list(ped$animal, NULL))
eta <- rowSums(u[, c(1, 3)] * phi) + pe[as.character(dat$animal), 1] +
  rnorm(nrow(dat), 0, sqrt(0.2)) + log(dat$exposure)
dat$count <- rpois(nrow(dat), exp(eta))
dat$mass <- 10 + rowSums(u[, c(2, 4)] * phi) +
  pe[as.character(dat$animal), 2] + rnorm(nrow(dat), 0, sqrt(0.4))
# Mass was not recorded for a tenth of the records.
dat$mass[sample(nrow(dat), nrow(dat) / 10)] <- NA
head(dat[c("animal", "age", "exposure", "count", "mass")])
#>   animal age exposure count      mass
#> 1   g0_1   3 1.899370     8 11.790513
#> 2   g0_1   4 3.913106    17 10.188884
#> 3   g0_1   5 6.628311    29 11.822907
#> 4   g0_2   3 6.041852     1  8.787060
#> 5   g0_2   5 4.203985     5  8.854342
#> 6   g0_2   6 5.834608     9  8.978715
```

## Fitting

Give the traits and one family per trait:

``` r

fit <- fit_rr_animal(dat, trait = c("count", "mass"),
                     family = c("poisson", "gaussian"), pedigree = ped,
                     offset = "exposure", age = "age", age_order = c(1, 0),
                     repeated = TRUE, nitt = 10000, burnin = 2000, thin = 8)
fit
#> Animal model for `mass` (Gaussian) and `count` (Poisson, log link), fitted with MCMCglmm
#>   Records: 3600 on 1200 individuals
#>   Random regression on `age` (1 to 6): Legendre degree 1 genetic, 0 permanent environment, 1 mean curve
#>   Offset: log(`exposure`)
#>   Variance components: animal, permanent, units
#>   Posterior draws kept: 1000
print(fit$model$Random$formula, showEnv = FALSE)
#> ~us(trait + trait:L1):animal + us(trait):permanent
```

The genetic matrix covers both traits’ coefficients, so it is 4 \times 4
at degree 1. MCMCglmm orders traits Gaussian first, then Poisson, then
threshold, and rrQG follows that order. The permanent-environment
effects are degree 0 here (`age_order = c(1, 0)`), one per trait, with a
covariance between them. The residuals are correlated within a record
too. The offset enters the count only, with its coefficient held at 1
([`vignette("counts-offsets")`](https://alexisgarretson.com/rrQG/articles/counts-offsets.md)).
Missing mass values are allowed; MCMCglmm imputes them from the model.

## The cross-trait genetic correlation

``` r

s <- rrQG(fit, ages = 1:6, n_draws = 300)
s[s$stat == "rG_traits", c("parameter", "estimate", "lower", "upper")]
#>                        parameter  estimate     lower     upper
#> 163 rG_traits[mass~count, age=1] 0.3357743 0.1467743 0.5316622
#> 164 rG_traits[mass~count, age=2] 0.3798390 0.1843784 0.5565228
#> 165 rG_traits[mass~count, age=3] 0.4170227 0.2434783 0.5894005
#> 166 rG_traits[mass~count, age=4] 0.4295628 0.2604088 0.5964758
#> 167 rG_traits[mass~count, age=5] 0.4264618 0.2663462 0.5810854
#> 168 rG_traits[mass~count, age=6] 0.4090989 0.2551998 0.5666378
```

`rG_traits` is the genetic correlation between the two traits’ breeding
values at the same age. It is the same on the latent and observed
scales. True values for comparison:

``` r

p <- cbind(1, sqrt(3 / 2) * (-1 + 2 * (1:6 - 1) / 5))
round(rowSums((p %*% VA[c(1, 3), c(2, 4)]) * p) /
        sqrt(rowSums((p %*% VA[c(1, 3), c(1, 3)]) * p) *
               rowSums((p %*% VA[c(2, 4), c(2, 4)]) * p)), 2)
#> [1] 0.38 0.38 0.36 0.33 0.29 0.27
```

``` r

plot(s, stats = c("h2", "rG_traits"), trait = "count")
```

![plot of chunk rg-plot](figures/several-traits-rg-plot-1.png)

`trait` picks which trait’s panels to draw; the correlation panel is
shared. The summary has every single-trait statistic for both traits, in
the `trait` column of `as.data.frame(s)`.

## What to expect

Cross-trait genetic correlations need more data than either trait’s
heritability. In simulations of this design (1,200 individuals, three
records each), 81% of the 95% intervals covered the truth across all
summaries, and the cross-trait correlations were pulled toward zero.
That run used the inverse-Wishart prior, which shrinks correlations; the
default parameter-expanded prior puts a uniform prior on each
correlation
([`vignette("priors-convergence")`](https://alexisgarretson.com/rrQG/articles/priors-convergence.md)).
Run
[`rr_prior_check()`](https://alexisgarretson.com/rrQG/reference/rr_prior_check.md)
on a joint fit to see how far the posterior of `rG_traits` moved from
its prior.

Two Poisson traits share one offset column. With a threshold trait,
[`rr_age_models()`](https://alexisgarretson.com/rrQG/reference/rr_age_models.md)
cannot compare degrees in a joint model; choose them for each trait
alone first
([`vignette("age-degree")`](https://alexisgarretson.com/rrQG/articles/age-degree.md)).
