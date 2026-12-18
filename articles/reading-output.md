# Reading the output

This article goes through what
[`rrQG()`](https://alexisgarretson.com/rrQG/reference/rrQG.md) prints
and returns, the posterior draws behind it, the coefficient matrices,
and the plots. The example is a Gaussian trait (body mass, say) measured
three times per individual between ages 1 and 6, with separate curves
for each sex.

``` r

library(rrQG)
set.seed(3)
ped <- simulate_pedigree(n_gen = 3, n_per_gen = 200, n_sires = 20)
VA <- matrix(c(0.40, 0.25, 0.05, 0.02,
               0.25, 0.30, 0.02, 0.04,
               0.05, 0.02, 0.10, 0.04,
               0.02, 0.04, 0.04, 0.08), 4)
dat <- simulate_rr(ped, n_records = 3, ages = 1:6, VA = VA,
                   VPE = diag(c(0.2, 0.05)), VR = c(0.3, 0.4),
                   mean = c(10, 11), groups = c("F", "M"))
names(dat)[names(dat) == "group"] <- "sex"
fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, age = "age",
                     by = "sex", repeated = TRUE,
                     nitt = 6000, burnin = 1000, thin = 5)
```

## The fit object

Printing the fit gives the model in one paragraph:

``` r

fit
#> Animal model for `y` (Gaussian), fitted with MCMCglmm
#>   Records: 2400 on 800 individuals
#>   Random regression on `age` (1 to 6): Legendre degree 1 genetic, 1 permanent environment, 1 mean curve
#>   Groups (sex): F (1233), M (1167)
#>   Variance components: animal, permanent:F, permanent:M, units:F, units:M
#>   Posterior draws kept: 1000
```

`summary(fit)` is MCMCglmm’s own summary of the same model: DIC,
posterior means and intervals for every variance component and fixed
effect. Its variance components are elements of K_A, K\_{PE} and the
residual, named by MCMCglmm (`sexM:L1:sexF.animal` is the genetic
covariance between the male slope and the female intercept, for
example), and each covariance appears twice. These are rarely the
quantities to report; they are useful for checking the chain and
comparing with other software.

``` r

summary(fit)
#> 
#>  Iterations = 1001:5996
#>  Thinning interval  = 5
#>  Sample size  = 1000 
#> 
#>  DIC: 5258.534 
#> 
#>  G-structure:  ~us(sex + sex:L1):animal
#> 
#>                        post.mean  l-95% CI u-95% CI eff.samp
#> sexF:sexF.animal         0.55915  0.377522  0.76529    75.80
#> sexM:sexF.animal         0.35410  0.205921  0.50706    96.67
#> sexF:L1:sexF.animal      0.07603  0.018307  0.14449   224.46
#> sexM:L1:sexF.animal      0.06433 -0.015495  0.14397    92.71
#> sexF:sexM.animal         0.35410  0.205921  0.50706    96.67
#> sexM:sexM.animal         0.40905  0.210759  0.59698   136.71
#> sexF:L1:sexM.animal      0.03063 -0.050457  0.11872    73.74
#> sexM:L1:sexM.animal      0.02572 -0.050393  0.08888    96.98
#> sexF:sexF:L1.animal      0.07603  0.018307  0.14449   224.46
#> sexM:sexF:L1.animal      0.03063 -0.050457  0.11872    73.74
#> sexF:L1:sexF:L1.animal   0.14703  0.081247  0.21145   291.97
#> sexM:L1:sexF:L1.animal   0.05023 -0.004485  0.10474    55.46
#> sexF:sexM:L1.animal      0.06433 -0.015495  0.14397    92.71
#> sexM:sexM:L1.animal      0.02572 -0.050393  0.08888    96.98
#> sexF:L1:sexM:L1.animal   0.05023 -0.004485  0.10474    55.46
#> sexM:L1:sexM:L1.animal   0.09995  0.030831  0.17589    72.39
#> 
#>                ~us(at.level(sex, "F") + at.level(sex, "F"):L1):permanent
#> 
#>                                                       post.mean   l-95% CI
#> at.level(sex, "F"):at.level(sex, "F").permanent        0.091422  9.278e-11
#> at.level(sex, "F"):L1:at.level(sex, "F").permanent    -0.002783 -3.538e-02
#> at.level(sex, "F"):at.level(sex, "F"):L1.permanent    -0.002783 -3.538e-02
#> at.level(sex, "F"):L1:at.level(sex, "F"):L1.permanent  0.014795  5.341e-08
#>                                                       u-95% CI eff.samp
#> at.level(sex, "F"):at.level(sex, "F").permanent        0.19599     57.2
#> at.level(sex, "F"):L1:at.level(sex, "F").permanent     0.01935    115.4
#> at.level(sex, "F"):at.level(sex, "F"):L1.permanent     0.01935    115.4
#> at.level(sex, "F"):L1:at.level(sex, "F"):L1.permanent  0.05517    141.2
#> 
#>                ~us(at.level(sex, "M") + at.level(sex, "M"):L1):permanent
#> 
#>                                                       post.mean   l-95% CI
#> at.level(sex, "M"):at.level(sex, "M").permanent        0.227482  8.876e-02
#> at.level(sex, "M"):L1:at.level(sex, "M").permanent    -0.006503 -6.019e-02
#> at.level(sex, "M"):at.level(sex, "M"):L1.permanent    -0.006503 -6.019e-02
#> at.level(sex, "M"):L1:at.level(sex, "M"):L1.permanent  0.026294  8.354e-08
#>                                                       u-95% CI eff.samp
#> at.level(sex, "M"):at.level(sex, "M").permanent        0.36950   149.45
#> at.level(sex, "M"):L1:at.level(sex, "M").permanent     0.03911   115.68
#> at.level(sex, "M"):at.level(sex, "M"):L1.permanent     0.03911   115.68
#> at.level(sex, "M"):L1:at.level(sex, "M"):L1.permanent  0.08894    54.45
#> 
#>  R-structure:  ~us(at.level(sex, "F")):units
#> 
#>                                             post.mean l-95% CI u-95% CI
#> at.level(sex, "F"):at.level(sex, "F").units    0.3181   0.2816   0.3556
#>                                             eff.samp
#> at.level(sex, "F"):at.level(sex, "F").units    806.1
#> 
#>                ~us(at.level(sex, "M")):units
#> 
#>                                             post.mean l-95% CI u-95% CI
#> at.level(sex, "M"):at.level(sex, "M").units    0.4185   0.3681    0.468
#>                                             eff.samp
#> at.level(sex, "M"):at.level(sex, "M").units    490.9
#> 
#>  Location effects: y ~ sex - 1 + sex:L1 
#> 
#>         post.mean l-95% CI u-95% CI eff.samp  pMCMC    
#> sexF      9.97917  9.82218 10.10228    740.7 <0.001 ***
#> sexM     10.97285 10.83073 11.10330   1000.0 <0.001 ***
#> sexF:L1  -0.02822 -0.12215  0.06073    902.1  0.556    
#> sexM:L1  -0.04980 -0.14175  0.03206   1000.0  0.284    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

## The summary table

``` r

s <- rrQG(fit)
s
#> Animal model for `y` (Gaussian): posterior median [95% HPD interval]
#> Conditional on fixed effects: latent mean set to the records' average fixed-effect prediction.
#> 
#> Latent scale, sex = F
#>         n   VA                   VP                  h2                  
#> age = 1 206 0.596 [0.354, 0.835] 1.03 [0.858, 1.21]  0.582 [0.39, 0.717] 
#> age = 2 217 0.527 [0.326, 0.749] 0.946 [0.803, 1.08] 0.556 [0.391, 0.703]
#> age = 3 205 0.526 [0.345, 0.735] 0.939 [0.827, 1.08] 0.561 [0.413, 0.7]  
#> age = 4 217 0.603 [0.402, 0.797] 1.01 [0.895, 1.16]  0.597 [0.464, 0.718]
#> age = 5 184 0.746 [0.522, 0.964] 1.16 [0.988, 1.34]  0.647 [0.521, 0.748]
#> age = 6 204 0.962 [0.683, 1.23]  1.39 [1.15, 1.62]   0.699 [0.585, 0.788]
#>         rep                 
#> age = 1 0.692 [0.622, 0.751]
#> age = 2 0.664 [0.603, 0.722]
#> age = 3 0.661 [0.611, 0.718]
#> age = 4 0.685 [0.629, 0.731]
#> age = 5 0.726 [0.674, 0.77] 
#> age = 6 0.771 [0.722, 0.812]
#> 
#> Latent scale, sex = M
#>         n   VA                   VP                 h2                  
#> age = 1 192 0.488 [0.258, 0.801] 1.2 [1, 1.38]      0.409 [0.224, 0.594]
#> age = 2 216 0.415 [0.23, 0.677]  1.09 [0.948, 1.23] 0.381 [0.219, 0.559]
#> age = 3 201 0.394 [0.216, 0.607] 1.05 [0.932, 1.18] 0.378 [0.233, 0.552]
#> age = 4 189 0.422 [0.235, 0.624] 1.07 [0.947, 1.21] 0.396 [0.246, 0.55] 
#> age = 5 183 0.495 [0.287, 0.712] 1.15 [0.997, 1.31] 0.43 [0.292, 0.581] 
#> age = 6 186 0.614 [0.363, 0.88]  1.28 [1.09, 1.5]   0.479 [0.324, 0.632]
#>         rep                 
#> age = 1 0.65 [0.576, 0.715] 
#> age = 2 0.617 [0.557, 0.682]
#> age = 3 0.602 [0.547, 0.664]
#> age = 4 0.609 [0.552, 0.669]
#> age = 5 0.637 [0.578, 0.699]
#> age = 6 0.676 [0.61, 0.738] 
#> 
#> All statistics (variances, means, evolvability): as.data.frame(x).
#> 
#> Genetic correlations between ages, sex = F (intervals in the data frame)
#>       1     2     3     4     5 6
#> 1 1.000                          
#> 2 0.971 1.000                    
#> 3 0.877 0.967 1.000              
#> 4 0.739 0.880 0.972 1.000        
#> 5 0.589 0.766 0.904 0.980 1.000  
#> 6 0.452 0.654 0.826 0.936 0.988 1
#> 
#> Genetic correlations between ages, sex = M (intervals in the data frame)
#>       1     2     3     4     5 6
#> 1 1.000                          
#> 2 0.978 1.000                    
#> 3 0.900 0.972 1.000              
#> 4 0.770 0.890 0.972 1.000        
#> 5 0.621 0.774 0.903 0.978 1.000  
#> 6 0.471 0.652 0.814 0.927 0.985 1
#> 
#> Genetic correlation between groups
#>         F~M                  n F~M
#> age = 1 0.59 [0.324, 0.85]   192  
#> age = 2 0.674 [0.428, 0.877] 216  
#> age = 3 0.745 [0.53, 0.927]  201  
#> age = 4 0.766 [0.552, 0.924] 189  
#> age = 5 0.746 [0.545, 0.904] 183  
#> age = 6 0.717 [0.504, 0.889] 186  
#> 
#> Some effective sample sizes are below 400.
```

The header states what the numbers condition on: which latent mean was
used, which variances are in V_P, and, for fits with an offset, the
exposure. For a Gaussian trait the latent scale is the trait scale, and
there are no observed-scale rows. Each estimate is the posterior median
with a 95% highest posterior density interval; `estimate = "mode"` and
`prob = 0.9` change both.

`n` is the number of individuals with a record at that age and sex. It
is the first thing to look at when a curve does something odd at one
end.

The correlation matrices are the genetic correlations between ages
within each sex. Under degree 1 they fall smoothly as ages move apart
([`vignette("random-regression")`](https://alexisgarretson.com/rrQG/articles/random-regression.md)).
The last block is the genetic correlation between the sexes at each age,
the quantity behind questions about sex-specific selection;
[`vignette("by-sex")`](https://alexisgarretson.com/rrQG/articles/by-sex.md)
discusses it.

`ages` sets where the curves are evaluated. Any ages inside the observed
range are allowed, not only those in the data; `n` is 0 at ages with no
records:

``` r

rrQG(fit, ages = c(1, 3.5, 6))
#> Animal model for `y` (Gaussian): posterior median [95% HPD interval]
#> Conditional on fixed effects: latent mean set to the records' average fixed-effect prediction.
#> 
#> Latent scale, sex = F
#>           n   VA                   VP                 h2                  
#> age = 1   206 0.596 [0.354, 0.835] 1.03 [0.858, 1.21] 0.582 [0.39, 0.717] 
#> age = 3.5   0 0.554 [0.378, 0.765] 0.966 [0.841, 1.1] 0.576 [0.435, 0.706]
#> age = 6   204 0.962 [0.683, 1.23]  1.39 [1.15, 1.62]  0.699 [0.585, 0.788]
#>           rep                 
#> age = 1   0.692 [0.622, 0.751]
#> age = 3.5 0.67 [0.615, 0.72]  
#> age = 6   0.771 [0.722, 0.812]
#> 
#> Latent scale, sex = M
#>           n   VA                   VP                 h2                  
#> age = 1   192 0.488 [0.258, 0.801] 1.2 [1, 1.38]      0.409 [0.224, 0.594]
#> age = 3.5   0 0.403 [0.211, 0.597] 1.05 [0.941, 1.19] 0.385 [0.225, 0.534]
#> age = 6   186 0.614 [0.363, 0.88]  1.28 [1.09, 1.5]   0.479 [0.324, 0.632]
#>           rep                 
#> age = 1   0.65 [0.576, 0.715] 
#> age = 3.5 0.603 [0.546, 0.662]
#> age = 6   0.676 [0.61, 0.738] 
#> 
#> All statistics (variances, means, evolvability): as.data.frame(x).
#> 
#> Genetic correlations between ages, sex = F (intervals in the data frame)
#>         1   3.5 6
#> 1   1.000        
#> 3.5 0.812 1.000  
#> 6   0.452 0.889 1
#> 
#> Genetic correlations between ages, sex = M (intervals in the data frame)
#>         1   3.5 6
#> 1   1.000        
#> 3.5 0.840 1.000  
#> 6   0.471 0.879 1
#> 
#> Genetic correlation between groups
#>           F~M                  n F~M
#> age = 1   0.59 [0.324, 0.85]   192  
#> age = 3.5 0.763 [0.548, 0.93]    0  
#> age = 6   0.717 [0.504, 0.889] 186  
#> 
#> Some effective sample sizes are below 400.
```

## The data frame

The printout shows a selection.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) has every
statistic, one row each:

``` r

d <- as.data.frame(s)
names(d)
#>  [1] "parameter" "stat"      "scale"     "trait"     "group"     "age"      
#>  [7] "age2"      "fixed"     "n"         "estimate"  "lower"     "upper"    
#> [13] "ess"
unique(d$stat)
#>  [1] "mean"      "VA"        "VPE"       "VR"        "VP"        "h2"       
#>  [7] "rep"       "IA"        "CVA"       "rG_age"    "rG_groups"
```

`VA`, `VPE` and `VR` are the variance components at each age; `VP` is
their sum; `h2` and `rep` are the ratios; `IA` and `CVA` are the
evolvability (V_A / \bar{z}^2) and the coefficient of additive genetic
variation (100 \sqrt{V_A} / \bar{z}), reported for Gaussian traits with
a positive mean; `rG_age` has the correlations between pairs of ages (in
columns `age` and `age2`); `rG_groups` the cross-sex correlations. `ess`
is the effective sample size of each summary.

``` r

d[d$stat == "h2" & d$group == "F",
  c("parameter", "age", "n", "estimate", "lower", "upper", "ess")]
#>       parameter age   n  estimate     lower     upper      ess
#> 6  h2[F, age=1]   1 206 0.5817177 0.3901631 0.7166823 59.06566
#> 24 h2[F, age=2]   2 217 0.5563384 0.3905305 0.7025142 55.31903
#> 42 h2[F, age=3]   3 205 0.5612429 0.4132413 0.7000919 59.35802
#> 60 h2[F, age=4]   4 217 0.5973405 0.4635253 0.7178288 65.55285
#> 78 h2[F, age=5]   5 184 0.6472189 0.5212926 0.7480601 82.10576
#> 96 h2[F, age=6]   6 204 0.6990207 0.5847329 0.7882807 88.47468
```

`tidy(s)` gives the same table as a tibble, for ggplot2 or a manuscript
table.

## Posterior draws

[`rrQG()`](https://alexisgarretson.com/rrQG/reference/rrQG.md)
summarises
[`rr_posterior()`](https://alexisgarretson.com/rrQG/reference/rr_posterior.md),
which returns every statistic for every posterior draw as a
[`coda::mcmc`](https://rdrr.io/pkg/coda/man/mcmc.html) object. Anything
that is a function of the statistics, such as a difference between ages
or sexes, should be computed draw by draw from it, not from the summary
table.

``` r

post <- rr_posterior(fit, ages = c(1, 6))
dim(post)
#> [1] 1000   40
head(colnames(post), 8)
#> [1] "mean[F, age=1]" "VA[F, age=1]"   "VPE[F, age=1]"  "VR[F, age=1]"  
#> [5] "VP[F, age=1]"   "h2[F, age=1]"   "rep[F, age=1]"  "IA[F, age=1]"
```

The posterior probability that female heritability is higher at age 6
than at age 1, and the posterior of the difference between the sexes in
V_A at age 6:

``` r

mean(post[, "h2[F, age=6]"] > post[, "h2[F, age=1]"])
#> [1] 0.976
diff_VA <- post[, "VA[F, age=6]"] - post[, "VA[M, age=6]"]
c(median = median(diff_VA), coda::HPDinterval(diff_VA))
#>      median                         
#>  0.33888433 -0.03504649  0.70524933
```

`attr(post, "parameters")` describes each column (statistic, group, age,
scale), so columns can be selected without parsing names.

## The coefficients

[`rr_coefficients()`](https://alexisgarretson.com/rrQG/reference/rr_coefficients.md)
reports the covariance matrices of the polynomial coefficients as
variances and correlations, with posterior median, mode and HPD
interval:

``` r

rr_coefficients(fit, which = "animal")
#>    structure                  parameter     median       mode       lower
#> 1     animal           var[F:intercept] 0.55368592 0.48952964  0.37752156
#> 2     animal           var[M:intercept] 0.40287837 0.40335319  0.21075936
#> 3     animal                  var[F:L1] 0.14648753 0.13269152  0.08124665
#> 4     animal                  var[M:L1] 0.09873649 0.08330814  0.03083107
#> 5     animal r[F:intercept~M:intercept] 0.76312279 0.81716897  0.54834408
#> 6     animal        r[F:intercept~F:L1] 0.26505541 0.24777601  0.08077927
#> 7     animal        r[F:intercept~M:L1] 0.28001696 0.23520525 -0.09310364
#> 8     animal        r[M:intercept~F:L1] 0.11863222 0.01926977 -0.20366336
#> 9     animal        r[M:intercept~M:L1] 0.13655487 0.18492509 -0.22503645
#> 10    animal               r[F:L1~M:L1] 0.43995224 0.51527012  0.03985893
#>        upper       ess
#> 1  0.7652860  75.80100
#> 2  0.5969833 136.71123
#> 3  0.2114455 291.96725
#> 4  0.1758877  72.39104
#> 5  0.9299259  43.03581
#> 6  0.5472394 155.39535
#> 7  0.6300337  57.28907
#> 8  0.4804285  78.50927
#> 9  0.5107147  77.36226
#> 10 0.8111455  44.03057
```

Within each sex, `r[F:intercept~F:L1]` is the genetic correlation
between the intercept (the value at mid-age) and the slope: positive
means individuals with high mid-age breeding values also gain most with
age, and V_A is larger at the old end of the range than at the young
end. Across sexes, `r[F:intercept~M:intercept]` is the cross-sex genetic
correlation at mid-age, and `r[F:L1~M:L1]` says whether the same genes
change the trait with age in both sexes. The slope correlations are
usually the least precise numbers in the model.

## Plots

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws one panel
per statistic, with a ribbon for the interval and one colour per group.
Colours can be named by group:

``` r

plot(s, stats = c("VA", "VPE", "h2", "rep", "rG_groups"),
     colours = c(F = "#C2185B", M = "#1976D2"))
```

![plot of chunk plot](figures/reading-output-plot-1.png)

`type = "partition"` shows how the phenotypic variance splits at one
age:

``` r

plot(s, type = "partition", age = 1)
```

![plot of chunk partition](figures/reading-output-partition-1.png)

For anything else, plot from `as.data.frame(s)`. A ggplot2 version of
the heritability panel:

``` r

library(ggplot2)
h2 <- subset(as.data.frame(s), stat == "h2")
ggplot(h2, aes(age, estimate, colour = group, fill = group)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, colour = NA) +
  geom_line() +
  scale_colour_manual(values = c(F = "#C2185B", M = "#1976D2")) +
  scale_fill_manual(values = c(F = "#C2185B", M = "#1976D2")) +
  labs(x = "Age", y = "Heritability")
```
