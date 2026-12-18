# Sex-specific curves

Males and females can differ in the mean trajectory, in how much genetic
variance there is at each age, and in which genes act. The last is
measured by the cross-sex genetic correlation r\_{MF}: at 1, selection
on one sex moves the other by the same genetic amount; well below 1, the
sexes can evolve apart. With random regression, r\_{MF} is a function of
age. `by = "sex"` fits all of this in one model. Any grouping with two
or more levels works the same way (populations, morphs, treatments);
this article uses sex.

``` r

library(rrQG)
```

## The model

With `by`, each group gets its own mean curve, its own genetic curve and
its own residual variance, and with `repeated = TRUE` its own
permanent-environment curve. The genetic coefficients of the two sexes
share one covariance matrix, so the cross-sex covariances are estimated.
For degree 1 the genetic matrix is 4 \times 4, ordered female intercept,
male intercept, female slope, male slope:

K_A = \begin{pmatrix} \sigma^2\_{F0} & \sigma\_{F0,M0} & \sigma\_{F0,F1}
& \sigma\_{F0,M1} \\ & \sigma^2\_{M0} & \sigma\_{M0,F1} &
\sigma\_{M0,M1} \\ & & \sigma^2\_{F1} & \sigma\_{F1,M1} \\ & & &
\sigma^2\_{M1} \end{pmatrix}.

An individual has records in one sex only, but its genetic value for the
other sex is still defined: it is what it passes on to offspring of that
sex. That is why the cross-sex covariances can be estimated from
relatives of different sexes. Permanent-environment effects, by
contrast, belong to the individual’s own records, so each sex has a
separate permanent-environment matrix with no covariance between them.
The residual variance differs between the sexes (`idh(sex):units` in
MCMCglmm terms).

## Simulated data

The truth below has a high cross-sex correlation of intercepts (0.8) and
a low one of slopes (0.2): the sexes share the genes for overall size
but not those for change with age, so r\_{MF} falls toward the ends of
the age range.

``` r

set.seed(4)
ped <- simulate_pedigree(n_gen = 3, n_per_gen = 300, n_sires = 30)
VA <- matrix(c(0.30, 0.24, 0.03, 0.01,
               0.24, 0.30, 0.01, 0.03,
               0.03, 0.01, 0.12, 0.024,
               0.01, 0.03, 0.024, 0.12), 4)
round(cov2cor(VA), 2)
#>      [,1] [,2] [,3] [,4]
#> [1,] 1.00 0.80 0.16 0.05
#> [2,] 0.80 1.00 0.05 0.16
#> [3,] 0.16 0.05 1.00 0.20
#> [4,] 0.05 0.16 0.20 1.00
dat <- simulate_rr(ped, n_records = 3, ages = 1:6, VA = VA,
                   VPE = diag(c(0.15, 0.03)), VR = c(0.3, 0.4),
                   mean = c(5, 6), groups = c("F", "M"))
names(dat)[names(dat) == "group"] <- "sex"
```

``` r

fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
                     by = "sex", repeated = TRUE,
                     nitt = 8000, burnin = 1000, thin = 7)
print(fit$model$Random$formula, showEnv = FALSE)
#> ~us(sex + sex:L1):animal + us(at.level(sex, "F") + at.level(sex, 
#>     "F"):L1):permanent + us(at.level(sex, "M") + at.level(sex, 
#>     "M"):L1):permanent
print(fit$model$Residual$formula, showEnv = FALSE)
#> ~us(at.level(sex, "F")):units + us(at.level(sex, "M")):units
```

## The cross-sex correlation by age

``` r

s <- rrQG(fit, ages = 1:6)
s[s$stat == "rG_groups", c("parameter", "n", "estimate", "lower", "upper")]
#>                 parameter   n  estimate      lower     upper
#> 139 rG_groups[F~M, age=1] 285 0.4782782 0.18726854 0.7033526
#> 140 rG_groups[F~M, age=2] 286 0.6376276 0.41455286 0.8183505
#> 141 rG_groups[F~M, age=3] 284 0.7527601 0.56372919 0.9065174
#> 142 rG_groups[F~M, age=4] 291 0.7066348 0.48205069 0.8774657
#> 143 rG_groups[F~M, age=5] 286 0.5527397 0.29844944 0.7862491
#> 144 rG_groups[F~M, age=6] 294 0.3966168 0.06290769 0.6532264
```

`n` is the number of individuals of the less numerous sex with records
at that age. True values, from `VA`, for comparison:

``` r

legendre1 <- function(age) cbind(1, sqrt(3 / 2) * (-1 + 2 * (age - 1) / 5))
truth_rmf <- sapply(1:6, function(a) {
  p <- legendre1(a)
  cov_FM <- p %*% VA[c(1, 3), c(2, 4)] %*% t(p)
  v_F <- p %*% VA[c(1, 3), c(1, 3)] %*% t(p)
  v_M <- p %*% VA[c(2, 4), c(2, 4)] %*% t(p)
  cov_FM / sqrt(v_F * v_M)
})
round(setNames(truth_rmf, 1:6), 2)
#>    1    2    3    4    5    6 
#> 0.62 0.74 0.81 0.77 0.65 0.54
```

``` r

plot(s, stats = c("VA", "h2", "rG_groups"),
     colours = c(F = "#C2185B", M = "#1976D2"))
```

![plot of chunk rmf-plot](figures/by-sex-rmf-plot-1.png)

The intervals on r\_{MF} are wide even with 1,200 individuals, and
widest at the ends of the range, for the reason given in
[`vignette("random-regression")`](https://alexisgarretson.com/rrQG/articles/random-regression.md).
In simulations with four data sets of this size, the estimate at the
youngest age was 0.41 against a true 0.70 under the default prior, and
lower still (0.20) under the inverse-Wishart prior, so a low r\_{MF} at
one end of the age range is weak evidence on its own.

The posterior draws give direct probabilities. The probability that
r\_{MF} is below 0.9 at age 1 and at age 6, and the probability that it
is lower at age 6 than at mid-age:

``` r

post <- rr_posterior(fit, ages = c(1, 3.5, 6))
mean(post[, "rG_groups[F~M, age=1]"] < 0.9)
#> [1] 1
mean(post[, "rG_groups[F~M, age=6]"] < 0.9)
#> [1] 1
mean(post[, "rG_groups[F~M, age=6]"] < post[, "rG_groups[F~M, age=3.5]"])
#> [1] 1
```

## The coefficients

The correlations behind the curve:

``` r

cf <- rr_coefficients(fit, which = "animal")
cf[grepl("^r\\[", cf$parameter), c("parameter", "median", "lower", "upper")]
#>                     parameter      median      lower     upper
#> 5  r[F:intercept~M:intercept]  0.75044254  0.5394120 0.8981515
#> 6         r[F:intercept~F:L1]  0.09758679 -0.1387047 0.3541184
#> 7         r[F:intercept~M:L1] -0.07983654 -0.4880983 0.4043183
#> 8         r[M:intercept~F:L1] -0.01265026 -0.2657157 0.2641221
#> 9         r[M:intercept~M:L1] -0.02935430 -0.4565535 0.3074322
#> 10               r[F:L1~M:L1] -0.05105632 -0.4460215 0.3838880
```

`r[F:intercept~M:intercept]` is r\_{MF} at mid-age. `r[F:L1~M:L1]` is
the cross-sex correlation of the genetic slopes; when it is low, the
sexes differ genetically in how the trait changes with age even if they
agree at mid-age.

## Sex differences in variance and heritability

Differences between the sexes at each age are best taken draw by draw:

``` r

h2_diff <- post[, "h2[F, age=6]"] - post[, "h2[M, age=6]"]
c(median = median(h2_diff), coda::HPDinterval(h2_diff))
#>      median                         
#>  0.14243557 -0.08004565  0.34148095
```

## Shared curves with a sex difference in the mean

When the sexes differ only in the mean, sex can be a covariate instead.
The genetic and permanent-environment curves are then shared, there is
one residual variance, and the model has far fewer parameters (3 genetic
covariance parameters instead of 10 at degree 1):

``` r

fit_shared <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
                            covariates = "sex", repeated = TRUE,
                            nitt = 8000, burnin = 1000, thin = 7)
print(fit_shared$model$Fixed$formula, showEnv = FALSE)
#> y ~ 1 + sex + L1
rrQG(fit_shared, ages = c(1, 3.5, 6))
#> Animal model for `y` (Gaussian): posterior median [95% HPD interval]
#> Conditional on fixed effects: latent mean set to the records' average fixed-effect prediction.
#> 
#> Latent scale
#>           n   VA                   VP                 h2                  
#> age = 1   593 0.374 [0.236, 0.523] 0.998 [0.903, 1.1] 0.378 [0.264, 0.506]
#> age = 3.5   0 0.245 [0.173, 0.333] 0.81 [0.753, 0.87] 0.303 [0.222, 0.393]
#> age = 6   624 0.349 [0.222, 0.479] 1.06 [0.97, 1.17]  0.329 [0.219, 0.43] 
#>           rep                 
#> age = 1   0.649 [0.607, 0.694]
#> age = 3.5 0.567 [0.532, 0.606]
#> age = 6   0.67 [0.626, 0.706] 
#> 
#> All statistics (variances, means, evolvability): as.data.frame(x).
#> 
#> Genetic correlations between ages (intervals in the data frame)
#>         1   3.5 6
#> 1   1.000        
#> 3.5 0.838 1.000  
#> 6   0.372 0.822 1
#> 
#> Some effective sample sizes are below 400.
```

The shared model is a fair summary when r\_{MF} is near 1 at every age
and the sex-specific variances overlap. Here it is not. At ages 1 and 6
the shared heritability is below that of either sex, because a shared
curve can only hold the genetic variance the sexes have in common, and
r\_{MF} is lowest there. The rest goes into the permanent environment
and the residual. With `covariates = "sex"` the mean curve is shared in
shape too, shifted by sex; `by` fits a separate mean curve per sex.

## More than two groups

With three or more groups, `rG_groups` holds one correlation per pair of
groups at each age, and the genetic matrix grows quickly: degree 1 with
three groups has 21 covariance parameters. Consider degree 0 for the
genetic curve (one variance per group and constant correlations) before
fitting slopes for every group.
