# Latent and observed scales

For Poisson and binary traits the variance components of the model live
on a latent scale: the log of the expected count, or the probit-scale
liability. Heritability on that scale is a property of the model. On the
scale of the data, the counts or the 0/1 outcomes, heritability also
depends on the mean, because the variance added by Poisson or binomial
sampling depends on it. rrQG reports both; the observed-scale numbers
come from QGglmm (de Villemereuil et al. 2016). This article uses a
binary trait, which shows the issues most clearly. The same settings
apply to Poisson traits, with exposure as one more
([`vignette("counts-offsets")`](https://alexisgarretson.com/rrQG/articles/counts-offsets.md)).

``` r

library(rrQG)
```

## A binary trait

Whether an individual bred in a given year, recorded at ages 1 to 6. The
liability has a genetic curve, a permanent environment, a nest effect,
and a covariate, body condition, which raises the probability of
breeding. Liabilities are simulated as a Gaussian trait with residual
variance 1 and turned into 0/1 by a threshold at zero:

``` r

set.seed(6)
ped <- simulate_pedigree(n_gen = 3, n_per_gen = 300, n_sires = 30)
dat <- simulate_rr(ped, n_records = 3, ages = 1:6,
                   VA = matrix(c(0.40, 0.05,
                                 0.05, 0.10), 2),
                   VPE = 0.2, VR = 1, mean = -0.3,
                   random = c(nest = 0.2))
dat$condition <- rnorm(nrow(dat))
dat$bred <- as.integer(dat$y + 0.5 * dat$condition > 0)
mean(dat$bred)
#> [1] 0.4172222
```

``` r

fit <- fit_rr_animal(dat, trait = "bred", pedigree = ped,
                     family = "threshold", age = "age",
                     covariates = "condition", random = "nest",
                     repeated = TRUE, nitt = 8000, burnin = 1000, thin = 7)
```

The residual variance of a threshold trait is not identifiable and is
fixed at 1. The fixed effects get a prior with variance \$1 + \$ the
number of variance components, which keeps the intercept from drifting
to extreme probits.

## The default summary

``` r

s <- rrQG(fit, ages = c(1, 3.5, 6), n_draws = 300)
s
#> Animal model for `bred` (binary threshold, probit link): posterior median [95% HPD interval]
#> Conditional on fixed effects: latent mean set to the records' average fixed-effect prediction.
#> Extra random effects (nest) are counted in V_P.
#> Latent scale of Poisson traits is the log scale, of threshold traits the probit scale; genetic correlations are the same on both scales.
#> 
#> Latent scale
#>           n   VA                   VP                h2                 
#> age = 1   584 0.372 [0.168, 0.607] 1.86 [1.56, 2.29] 0.197 [0.0982, 0.3]
#> age = 3.5   0 0.416 [0.247, 0.616] 1.94 [1.65, 2.24] 0.211 [0.129, 0.31]
#> age = 6   594 0.882 [0.404, 1.37]  2.59 [2.07, 3.17] 0.342 [0.18, 0.479]
#>           rep                 
#> age = 1   0.299 [0.209, 0.404]
#> age = 3.5 0.325 [0.26, 0.386] 
#> age = 6   0.492 [0.403, 0.596]
#> 
#> Observed scale
#>           n   mean_obs             VA_obs                 
#> age = 1   584 0.387 [0.321, 0.47]  0.0291 [0.0145, 0.0438]
#> age = 3.5   0 0.408 [0.335, 0.478] 0.0315 [0.0184, 0.0448]
#> age = 6   594 0.434 [0.354, 0.497] 0.052 [0.0282, 0.0761] 
#>           h2_obs                rep_obs             
#> age = 1   0.121 [0.0596, 0.185] 0.189 [0.128, 0.258]
#> age = 3.5 0.131 [0.0777, 0.189] 0.208 [0.164, 0.249]
#> age = 6   0.215 [0.118, 0.31]   0.326 [0.264, 0.405]
#> 
#> All statistics (variances, means, evolvability): as.data.frame(x).
#> 
#> Genetic correlations between ages (intervals in the data frame)
#>         1   3.5 6
#> 1   1.000        
#> 3.5 0.732 1.000  
#> 6   0.338 0.896 1
#> 
#> Some effective sample sizes are below 400.
```

`mean_obs` is the predicted proportion breeding, `h2_obs` the
heritability of the 0/1 outcome, and `rep_obs` its repeatability. The
observed-scale values are lower than the latent ones, as they must be
for a binary trait: the binomial sampling variance p(1 - p) is added on
the observed scale and has no genetic part. The gap is largest when p is
far from 0.5. Genetic correlations are the same on both scales, because
the observed-scale genetic covariances are the latent ones multiplied by
one factor per trait and age.

`n_draws = 300` uses 300 evenly spaced posterior draws instead of all of
them. Each observed-scale summary needs an integral per draw, so this
speeds things up; use all draws for final numbers.

## Which mean

The observed-scale numbers depend on the latent mean. With
`fixed_variance = "exclude"` (the default) they are computed at one
latent mean per age: the average fixed-effect prediction of the records
at that age. Covariates can be set to chosen values with `at`, which
answers the question “what is the heritability of breeding for an
individual in average condition”, or in good condition:

``` r

at_values <- lapply(c(-1, 0, 1), function(x) {
  r <- rrQG(fit, ages = 3.5, at = list(condition = x), n_draws = 300)
  r <- r[r$stat %in% c("mean_obs", "h2", "h2_obs"), ]
  setNames(round(r$estimate, 3), r$stat)
})
cbind(condition = c(-1, 0, 1), do.call(rbind, at_values))
#>      condition    h2 mean_obs h2_obs
#> [1,]        -1 0.211    0.283  0.119
#> [2,]         0 0.211    0.407  0.131
#> [3,]         1 0.211    0.541  0.134
```

The latent heritability does not change with condition; the observed one
follows the predicted proportion.

## Fixed effects in or out of V_P

`fixed_variance = "include"` treats the variation among the records’
fixed-effect predictions (here, mostly condition) as part of the
phenotypic variance. On the latent scale their variance V_F is added to
V_P (Nakagawa and Schielzeth 2013). On the observed scale the link is
not linear, so QGglmm averages over the predictions instead (its
`predict` argument). Both can be shown side by side; each row is
labelled in the `fixed` column:

``` r

both <- rrQG(fit, ages = 3.5, fixed_variance = c("exclude", "include"),
             n_draws = 300)
both[both$stat %in% c("VF", "h2", "h2_obs", "rep"),
     c("parameter", "fixed", "estimate", "lower", "upper")]
#>                       parameter   fixed  estimate      lower     upper
#> 7                   h2[age=3.5] exclude 0.2106825 0.12940640 0.3095581
#> 8                  rep[age=3.5] exclude 0.3254366 0.25953283 0.3864088
#> 13              h2_obs[age=3.5] exclude 0.1310661 0.07767819 0.1889181
#> 20     VF[age=3.5, incl. fixed] include 0.2295577 0.17543379 0.2962683
#> 22     h2[age=3.5, incl. fixed] include 0.1893152 0.11319479 0.2762773
#> 23    rep[age=3.5, incl. fixed] include 0.2903493 0.23535448 0.3503635
#> 28 h2_obs[age=3.5, incl. fixed] include 0.1184405 0.06648390 0.1668475
```

“exclude” answers a question about individuals that share the same
predicted mean; “include” describes the population as sampled, and its
answer changes if the spread of the covariates changes. Neither is the
right one in general. For age, the choice matters less in rrQG than in a
model with age as a covariate, because each age is summarised
separately: the fixed-effect variance at one age comes only from the
covariates.

With many records, `n_predict` limits the number of fixed-effect
predictions passed to QGglmm at each age, taking evenly spaced quantiles
of them.

## Extra random effects in or out of V_P

Extra random effects such as `nest` count in V_P by default, on both
scales, and their share of V_P is reported as `share_nest`.
`random_variance = "exclude"` leaves them out, which gives heritability
among individuals from the same nest:

``` r

r_in <- rrQG(fit, ages = 3.5, n_draws = 300)
r_out <- rrQG(fit, ages = 3.5, random_variance = "exclude", n_draws = 300)
keep <- c("V_nest", "VP", "h2", "h2_obs")
rbind(include = setNames(r_in$estimate[match(keep, r_in$stat)], keep),
      exclude = setNames(r_out$estimate[match(keep, r_out$stat)], keep))
#>            V_nest       VP        h2    h2_obs
#> include 0.2959586 1.939808 0.2106825 0.1310661
#> exclude 0.2959586 1.634402 0.2562969 0.1580409
```

State which choice was made wherever a heritability is reported; the
header of every
[`rrQG()`](https://alexisgarretson.com/rrQG/reference/rrQG.md) printout
does.

## Latent-scale summaries only

`observed = FALSE` skips QGglmm, which is much faster, and is the way to
go when only latent-scale numbers are needed, as in model comparison or
simulation studies.

## References

de Villemereuil P, Schielzeth H, Nakagawa S, Morrissey M (2016). General
methods for evolutionary quantitative genetic inference from generalized
mixed models. Genetics 204:1281-1294.

Nakagawa S, Schielzeth H (2013). A general and simple method for
obtaining R² from generalized linear mixed-effects models. Methods in
Ecology and Evolution 4:133-142.
