# Get started with rrQG

rrQG fits animal models in which genetic and permanent-environment
values change with age, and reports what these models are usually fitted
for: additive genetic variance, heritability and repeatability at each
age, and genetic correlations between ages, sexes and traits. Models are
fitted with MCMCglmm. Poisson and binary traits are reported on the
latent scale and on the observed scale (with QGglmm), and Poisson traits
can have an offset.

The chains below are far too short for real results; they keep this
vignette quick to build.

``` r

library(rrQG)
```

## The model

For a record of individual $`i`$ at age $`t`$,

``` math
\eta_{it} = \mu(t) + \sum_{k=0}^{K} \phi_k(t)\, a_{ik} +
\sum_{k=0}^{K'} \phi_k(t)\, p_{ik} + e_{it},
```

where $`\phi_k`$ are normalised Legendre polynomials of age rescaled to
$`[-1, 1]`$, $`a_{ik}`$ are genetic coefficients with covariance matrix
$`K_A`$ (correlated between relatives through the pedigree), $`p_{ik}`$
are permanent-environment coefficients with covariance $`K_{PE}`$, and
$`\mu(t)`$ is a fixed mean curve. For a Gaussian trait $`\eta`$ is the
trait; for a Poisson trait it is the log of the expected count; for a
binary trait it is the probit-scale liability. The genetic variance at
age $`t`$ is $`V_A(t) = \phi(t)' K_A \phi(t)`$, and the same form gives
covariances between ages, sexes and traits.

Legendre polynomials on $`[-1, 1]`$ are orthogonal, which keeps the
intercept and slope coefficients from being strongly correlated. With a
degree-0 term of 1, the intercept variance is the genetic variance at
the middle of the age range when the slope terms are zero.

## Simulated data

Counts recorded at ages 1 to 6, three records per individual, for two
sexes with their own genetic intercepts and slopes and a cross-sex
genetic covariance. Each record has its own exposure (observation time),
and records share samples that add variance.

``` r

set.seed(1)
ped <- simulate_pedigree(n_gen = 3, n_per_gen = 200, n_sires = 20)
# Genetic coefficients in the order F intercept, M intercept, F slope,
# M slope.
VA <- matrix(c(0.30, 0.15, 0.03, 0.00,
               0.15, 0.20, 0.00, 0.02,
               0.03, 0.00, 0.08, 0.03,
               0.00, 0.02, 0.03, 0.05), 4)
dat <- simulate_rr(ped, n_records = 3, ages = 1:6, VA = VA,
                   VPE = diag(c(0.15, 0.03)), VR = c(0.2, 0.3),
                   mean = c(0, 0.2), family = "poisson",
                   exposure = c(1, 10), groups = c("F", "M"),
                   random = c(sample_id = 0.05))
names(dat)[names(dat) == "group"] <- "sex"
head(dat)
#>   animal sex age   sample_id exposure y
#> 1   g0_1   M   1 sample_id17 6.910181 3
#> 2   g0_1   M   5  sample_id4 7.940123 9
#> 3   g0_1   M   6  sample_id3 4.201313 2
#> 4   g0_2   F   1 sample_id11 3.387961 9
#> 5   g0_2   F   3 sample_id14 2.880386 4
#> 6   g0_2   F   5  sample_id3 1.811428 2
```

## Fitting

``` r

fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, family = "poisson",
                     offset = "exposure", age = "age", by = "sex",
                     repeated = TRUE, random = "sample_id",
                     nitt = 6000, burnin = 1000, thin = 5, progress = FALSE)
fit
#> Animal model for `y` (Poisson, log link), fitted with MCMCglmm
#>   Records: 2400 on 800 individuals
#>   Random regression on `age` (1 to 6): Legendre degree 1 genetic, 1 permanent environment, 1 mean curve
#>   Groups (sex): F (1209), M (1191)
#>   Offset: log(`exposure`)
#>   Variance components: animal, permanent:F, permanent:M, sample_id, units:F, units:M
#>   Posterior draws kept: 1000
```

The MCMCglmm model behind it:

``` r

fit$model$Fixed$formula
#> y ~ sex - 1 + sex:L1 + log_exposure
#> <environment: 0x58befb09ae58>
fit$model$Random$formula
#> ~us(sex + sex:L1):animal + us(at.level(sex, "F") + at.level(sex, 
#>     "F"):L1):permanent + us(at.level(sex, "M") + at.level(sex, 
#>     "M"):L1):permanent + sample_id
#> <environment: 0x58befb09ae58>
fit$model$Residual$formula
#> ~us(at.level(sex, "F")):units + us(at.level(sex, "M")):units
#> <environment: 0x58befb09ae58>
```

`by = "sex"` gives a genetic matrix over sex-specific intercepts and
slopes, `us(sex + sex:L1):animal`, so cross-sex genetic covariances are
estimated; a permanent-environment curve for each sex,
`us(at.level(sex, "F") + at.level(sex, "F"):L1):permanent`; and a
residual variance for each sex. `L1` is the first Legendre polynomial of
rescaled age, used in both the fixed and the random parts. The genetic
and permanent-environment degrees can differ: `age_order = c(2, 1)`.
`age_bin = 5` rounds ages to multiples of 5 before fitting.

### The offset

MCMCglmm ignores [`offset()`](https://rdrr.io/r/stats/offset.html) terms
without a warning, so a formula such as
`y ~ age + offset(log(exposure))` fits a model with no offset. An offset
is a fixed effect whose coefficient is known to be 1, so rrQG adds
`log_exposure` as a covariate and gives its coefficient a prior with
mean 1 and variance $`10^{-6}`$ (other fixed effects get a flat prior).
The coefficient stays at 1:

``` r

summary(fit$model$Sol[, "log_exposure"])
#> 
#> Iterations = 1001:5996
#> Thinning interval = 5 
#> Number of chains = 1 
#> Sample size per chain = 1000 
#> 
#> 1. Empirical mean and standard deviation for each variable,
#>    plus standard error of the mean:
#> 
#>           Mean             SD       Naive SE Time-series SE 
#>      1.0000389      0.0009867      0.0000312      0.0000312 
#> 
#> 2. Quantiles for each variable:
#> 
#>   2.5%    25%    50%    75%  97.5% 
#> 0.9981 0.9994 1.0001 1.0007 1.0020
```

`offset` takes the exposures themselves, not their logs.

## Results

``` r

s <- rrQG(fit)
s
#> Animal model for `y` (Poisson, log link): posterior median [95% HPD interval]
#> Conditional on fixed effects: latent mean set to the records' average fixed-effect prediction.
#> Extra random effects (sample_id) are counted in V_P.
#> Offset log(`exposure`): summaries are for exposure = 5.429.
#> Latent scale of Poisson traits is the log scale, of threshold traits the probit scale; genetic correlations are the same on both scales.
#> 
#> Latent scale, sex = F
#>         n   VA                    VP                   h2                   
#> age = 1 190 0.361 [0.187, 0.563]  0.88 [0.716, 1.04]   0.409 [0.25, 0.582]  
#> age = 2 221 0.248 [0.128, 0.425]  0.77 [0.661, 0.9]    0.322 [0.186, 0.513] 
#> age = 3 199 0.185 [0.081, 0.331]  0.718 [0.62, 0.826]  0.258 [0.122, 0.434] 
#> age = 4 196 0.167 [0.0677, 0.316] 0.72 [0.619, 0.83]   0.231 [0.0913, 0.399]
#> age = 5 205 0.188 [0.0637, 0.349] 0.774 [0.663, 0.914] 0.248 [0.0991, 0.427]
#> age = 6 198 0.259 [0.087, 0.481]  0.885 [0.738, 1.08]  0.298 [0.116, 0.499] 
#>         rep                 
#> age = 1 0.682 [0.598, 0.76] 
#> age = 2 0.639 [0.555, 0.71] 
#> age = 3 0.613 [0.535, 0.687]
#> age = 4 0.612 [0.535, 0.686]
#> age = 5 0.64 [0.563, 0.721] 
#> age = 6 0.684 [0.6, 0.765]  
#> 
#> Latent scale, sex = M
#>         n   VA                    VP                   h2                  
#> age = 1 193 0.189 [0.0631, 0.378] 0.753 [0.614, 0.894] 0.252 [0.086, 0.458]
#> age = 2 211 0.173 [0.0751, 0.335] 0.7 [0.597, 0.818]   0.246 [0.108, 0.446]
#> age = 3 197 0.179 [0.0712, 0.33]  0.689 [0.598, 0.795] 0.261 [0.121, 0.469]
#> age = 4 203 0.203 [0.0824, 0.37]  0.72 [0.621, 0.825]  0.286 [0.104, 0.471]
#> age = 5 193 0.248 [0.1, 0.46]     0.795 [0.675, 0.911] 0.318 [0.145, 0.556]
#> age = 6 194 0.319 [0.106, 0.609]  0.907 [0.755, 1.09]  0.358 [0.14, 0.62]  
#>         rep                 
#> age = 1 0.589 [0.471, 0.688]
#> age = 2 0.558 [0.459, 0.649]
#> age = 3 0.55 [0.459, 0.63]  
#> age = 4 0.569 [0.494, 0.655]
#> age = 5 0.609 [0.523, 0.698]
#> age = 6 0.659 [0.559, 0.743]
#> 
#> Observed scale, sex = F
#>         n   mean_obs          VA_obs            h2_obs               
#> age = 1 190 10 [8.23, 12.2]   35.9 [13.9, 67.3] 0.238 [0.146, 0.33]  
#> age = 2 221 9.44 [8, 11.3]    22.2 [8.42, 42.8] 0.196 [0.109, 0.3]   
#> age = 3 199 9.16 [7.89, 10.8] 15.5 [5.35, 30.2] 0.16 [0.0642, 0.255] 
#> age = 4 196 9.16 [7.82, 10.7] 13.8 [4.74, 28.2] 0.143 [0.0584, 0.246]
#> age = 5 205 9.39 [7.82, 10.9] 16.4 [4.53, 33.2] 0.15 [0.0583, 0.253] 
#> age = 6 198 9.88 [8.1, 12]    24.5 [7.28, 55.3] 0.172 [0.0708, 0.285]
#>         rep_obs             
#> age = 1 0.544 [0.459, 0.623]
#> age = 2 0.501 [0.418, 0.573]
#> age = 3 0.476 [0.406, 0.552]
#> age = 4 0.475 [0.4, 0.544]  
#> age = 5 0.501 [0.428, 0.587]
#> age = 6 0.545 [0.46, 0.632] 
#> 
#> Observed scale, sex = M
#>         n   mean_obs          VA_obs            h2_obs               
#> age = 1 193 10.7 [9.01, 12.8] 21.3 [5.84, 49]   0.157 [0.0594, 0.283]
#> age = 2 211 10.3 [8.7, 12]    18.1 [5.08, 37.8] 0.155 [0.0709, 0.278]
#> age = 3 197 10.1 [8.45, 11.6] 18.1 [5.63, 36.3] 0.165 [0.0743, 0.289]
#> age = 4 203 10.1 [8.4, 11.6]  21 [7.83, 43.4]   0.179 [0.0674, 0.293]
#> age = 5 193 10.3 [8.55, 12.1] 26.7 [8.45, 56.9] 0.193 [0.0839, 0.33] 
#> age = 6 194 10.8 [8.76, 13.1] 35.9 [8.92, 85.6] 0.209 [0.0841, 0.35] 
#>         rep_obs             
#> age = 1 0.458 [0.35, 0.552] 
#> age = 2 0.43 [0.34, 0.516]  
#> age = 3 0.422 [0.339, 0.497]
#> age = 4 0.438 [0.361, 0.513]
#> age = 5 0.474 [0.396, 0.564]
#> age = 6 0.521 [0.427, 0.613]
#> 
#> All statistics (variances, means, evolvability): as.data.frame(x).
#> 
#> Genetic correlations between ages, sex = F (intervals in the data frame)
#>       1     2     3     4     5 6
#> 1 1.000                          
#> 2 0.980 1.000                    
#> 3 0.886 0.961 1.000              
#> 4 0.668 0.806 0.941 1.000        
#> 5 0.377 0.564 0.768 0.941 1.000  
#> 6 0.106 0.303 0.558 0.814 0.964 1
#> 
#> Genetic correlations between ages, sex = M (intervals in the data frame)
#>       1     2     3     4     5 6
#> 1 1.000                          
#> 2 0.977 1.000                    
#> 3 0.906 0.977 1.000              
#> 4 0.804 0.917 0.982 1.000        
#> 5 0.692 0.844 0.941 0.988 1.000  
#> 6 0.584 0.768 0.891 0.959 0.992 1
#> 
#> Genetic correlation between groups
#>         F~M                    n F~M
#> age = 1 0.311 [-0.119, 0.766]  190  
#> age = 2 0.391 [-0.0476, 0.791] 211  
#> age = 3 0.466 [0.0391, 0.848]  197  
#> age = 4 0.505 [0.0883, 0.862]  196  
#> age = 5 0.478 [0.0349, 0.854]  193  
#> age = 6 0.406 [-0.114, 0.792]  194  
#> 
#> Some effective sample sizes are below 400.
```

On the latent (log) scale, `h2` is $`V_A(t) / V_P(t)`$ and `rep` is
$`(V_A(t) + V_{PE}(t)) / V_P(t)`$, where $`V_P(t)`$ is the sum of the
variance components at age $`t`$. On the observed scale, QGglmm turns
the latent variances into the mean, variance and heritability of the
counts themselves (de Villemereuil et al. 2016); `rep_obs` is the
observed-scale repeatability from
[`QGglmm::QGicc()`](https://rdrr.io/pkg/QGglmm/man/QGicc.html). Genetic
correlations are the same on both scales.

The printed table shows the main statistics; the data frame has all of
them (variance components, the latent mean, the share of each extra
random effect, evolvability), with `n`, the number of individuals with a
record at that age:

``` r

head(as.data.frame(s)[, c("parameter", "n", "estimate", "lower", "upper")])
#>               parameter   n   estimate      lower     upper
#> 1        mean[F, age=1] 190 1.86468018 1.66127134 2.0340541
#> 2          VA[F, age=1] 190 0.36141082 0.18731829 0.5629816
#> 3         VPE[F, age=1] 190 0.23679033 0.09527647 0.3750055
#> 4 V_sample_id[F, age=1] 190 0.05435323 0.02200656 0.1047508
#> 5          VR[F, age=1] 190 0.22115985 0.17837106 0.2748800
#> 6          VP[F, age=1] 190 0.87992307 0.71604160 1.0415957
```

### Which records the observed scale describes

Observed-scale numbers depend on the latent mean, so they need to say
which mean. Three settings decide it.

`exposure`: with an offset, the expected count scales with exposure, and
so do the observed-scale variances and heritability. By default rrQG
reports at the median exposure, and says so in the header. Use
`exposure = 1` for numbers per unit of exposure, or
`exposure = "observed"` to keep each record’s own exposure.

`fixed_variance`: with `"exclude"` (the default), summaries are
conditional on the fixed effects: one latent mean per age and sex, the
average of the records’ fixed-effect predictions there (or at the
covariate values in `at`). With `"include"`, the spread of the
fixed-effect predictions counts as phenotypic variance: on the latent
scale their variance is added to $`V_P`$; on the observed scale the link
is not linear, so QGglmm averages over the predictions instead of adding
a variance (its `predict` argument). The two can differ a lot on the
observed scale. Ask for both to see them side by side:

``` r

both <- rrQG(fit, ages = c(1, 6), fixed_variance = c("exclude", "include"),
             exposure = "observed", n_draws = 100)
both[both$stat == "h2_obs", c("parameter", "estimate", "lower", "upper")]
#>                         parameter  estimate      lower     upper
#> 13               h2_obs[F, age=1] 0.2399277 0.14515237 0.3329510
#> 29  h2_obs[F, age=1, incl. fixed] 0.1795150 0.10850073 0.2453033
#> 43               h2_obs[M, age=1] 0.1580611 0.03694770 0.2695582
#> 59  h2_obs[M, age=1, incl. fixed] 0.1137812 0.02615489 0.1920806
#> 73               h2_obs[F, age=6] 0.1799339 0.05642766 0.2783013
#> 89  h2_obs[F, age=6, incl. fixed] 0.1346646 0.04169763 0.2092152
#> 103              h2_obs[M, age=6] 0.2044634 0.09634931 0.3571817
#> 119 h2_obs[M, age=6, incl. fixed] 0.1490906 0.05554443 0.2473933
```

`random_variance`: extra random effects such as `sample_id` count in
$`V_P`$ by default, on both scales. `random_variance = "exclude"` leaves
them out, for heritability among records from the same sample.

### Plots

``` r

plot(s, stats = c("VA", "h2", "rep", "h2_obs", "rep_obs", "rG_groups"),
     colours = c(F = "#C2185B", M = "#1976D2"))
```

![](rrQG_files/figure-html/unnamed-chunk-10-1.png)

The numbers along the top of each panel are the individuals with records
at each age. Cross-sex correlations are drawn only at ages where both
sexes have records. The partition of phenotypic variance at one age:

``` r

plot(s, type = "partition", age = 3)
```

![](rrQG_files/figure-html/unnamed-chunk-11-1.png)

For ggplot2 figures, start from `as.data.frame(s)`: one row per
statistic, sex and age, with the estimate, interval and `n`.

### The coefficients themselves

Variances of the intercepts and slopes, and their correlations: within
each sex between intercept and slope, and between the sexes for
intercepts and for slopes, with posterior median, mode and HPD interval.

``` r

rr_coefficients(fit, which = "animal")
#>    structure                  parameter      median          mode         lower
#> 1     animal           var[F:intercept]  0.16991681  0.1731381866  7.141454e-02
#> 2     animal           var[M:intercept]  0.18890396  0.1813714429  6.931155e-02
#> 3     animal                  var[F:L1]  0.09327327  0.0826727825  3.819351e-02
#> 4     animal                  var[M:L1]  0.04084094  0.0006481419  2.278693e-07
#> 5     animal r[F:intercept~M:intercept]  0.48838849  0.6092711573  5.186744e-02
#> 6     animal        r[F:intercept~F:L1] -0.15543274 -0.1234767528 -5.688693e-01
#> 7     animal        r[F:intercept~M:L1] -0.07528479 -0.0095046603 -7.343580e-01
#> 8     animal        r[M:intercept~F:L1]  0.14499738  0.2419819501 -3.121156e-01
#> 9     animal        r[M:intercept~M:L1]  0.32304500  0.4735832917 -2.902634e-01
#> 10    animal               r[F:L1~M:L1]  0.10848684  0.0678751875 -4.841542e-01
#>        upper       ess
#> 1  0.3150441  97.62204
#> 2  0.3417244  85.76627
#> 3  0.1587419 148.41980
#> 4  0.1058307  52.18751
#> 5  0.8491599  33.75187
#> 6  0.2220503  53.63817
#> 7  0.5027347  45.68588
#> 8  0.6133578  46.09113
#> 9  0.8174301  52.91417
#> 10 0.8276966  56.52607
```

## Choosing the degree

[`rr_age_models()`](http://alexisgarretson.com/rrQG/reference/rr_age_models.md)
refits the model for each combination of genetic and
permanent-environment degree (and residual variances by age class with
`age_breaks`) and ranks the fits by a DIC that integrates out the random
effects. MCMCglmm’s own DIC conditions on the random effects and favours
richer random regressions. This needs Gaussian traits.

``` r

gaussian_fit <- fit_rr_animal(gaussian_data, trait = "y", pedigree = ped,
                              age = "age", repeated = TRUE)
rr_age_models(gaussian_fit, orders = 0:2, permanent_orders = 0:2, cores = 4)
```

## Checking the fit

Effective sample sizes and autocorrelation, and whether the offset
stayed at 1:

``` r

rr_diagnostics(fit)
#> 29 of 31 parameters have ESS below 400 or autocorrelation above 0.1; run a longer chain.
#> Offset coefficient within 0.0036 of its fixed value.
#> 
#> Flagged parameters
#>  part                                             parameter   ess autocorr
#>   VCV                                   sexM:sexM:L1.animal  38.0    0.877
#>   VCV                                   sexM:L1:sexM.animal  38.0    0.877
#>   VCV                                sexF:L1:sexM:L1.animal  41.6    0.877
#>   VCV                                sexM:L1:sexF:L1.animal  41.6    0.877
#>   VCV                                   sexM:L1:sexF.animal  49.1    0.876
#>   VCV                                   sexF:sexM:L1.animal  49.1    0.876
#>   VCV at.level(sex, "M"):L1:at.level(sex, "M"):L1.permanent  49.2    0.829
#>   VCV                                sexM:L1:sexM:L1.animal  52.2    0.800
#>   VCV                                      sexF:sexM.animal  54.2    0.863
#>   VCV                                      sexM:sexF.animal  54.2    0.863
#>   VCV                                   sexM:sexF:L1.animal  54.3    0.885
#>   VCV                                   sexF:L1:sexM.animal  54.3    0.885
#>   VCV    at.level(sex, "M"):L1:at.level(sex, "M").permanent  55.9    0.836
#>   VCV    at.level(sex, "M"):at.level(sex, "M"):L1.permanent  55.9    0.836
#>   VCV                                   sexF:sexF:L1.animal  68.0    0.841
#>   VCV                                   sexF:L1:sexF.animal  68.0    0.841
#>   VCV                                      sexM:sexM.animal  85.8    0.791
#>   VCV    at.level(sex, "F"):L1:at.level(sex, "F").permanent  86.7    0.784
#>   VCV    at.level(sex, "F"):at.level(sex, "F"):L1.permanent  86.7    0.784
#>   VCV at.level(sex, "F"):L1:at.level(sex, "F"):L1.permanent  95.4    0.795
#>   VCV                                      sexF:sexF.animal  97.6    0.782
#>   VCV       at.level(sex, "M"):at.level(sex, "M").permanent 107.5    0.746
#>   VCV       at.level(sex, "F"):at.level(sex, "F").permanent 122.8    0.628
#>   VCV                                sexF:L1:sexF:L1.animal 148.4    0.624
#>   VCV           at.level(sex, "M"):at.level(sex, "M").units 208.5    0.604
#>   VCV           at.level(sex, "F"):at.level(sex, "F").units 228.1    0.564
#>   VCV                                             sample_id 303.6    0.111
#>   Sol                                               sexM:L1 630.5    0.121
#>   Sol                                               sexF:L1 793.1    0.115
```

Several chains from dispersed starting values, for the Gelman-Rubin
statistic. MCMCglmm starts every chain from the same values by default,
which makes R-hat look better than it is.

``` r

g <- rr_gelman(fit, chains = 4, cores = 4)
g
rrQG(g$pooled)
```

Posterior predictive checks compare the data with data sets simulated
from the fitted model. For counts, the maximum and upper quantiles show
whether the residual (overdispersion) variance captures the tail:

``` r

ppc <- rr_ppc(fit, n_sims = 100)
ppc
#> Posterior predictive check, 100 replicate data sets
#> p: share of replicates at least as large as the observed value; values near 0 or 1 flag misfit.
#> 
#>  trait statistic observed median lower upper    p
#>      y      mean     9.49   9.93   8.4  12.4 0.69
#>      y       var   130.78 178.23 112.9 333.1 0.86
#>      y       max   104.00 176.00 106.4 469.5 0.98
#>      y       q90    22.00  23.00  19.5  28.0 0.72
#>      y       q95    32.05  33.00  27.0  41.0 0.52
#>      y       q99    58.01  62.01  49.5  79.6 0.74
#>      y     q99.9    82.80 124.31  91.7 176.6 0.99
#> 
#> Seed: 205725537
plot(ppc, statistic = "max")
```

![](rrQG_files/figure-html/unnamed-chunk-16-1.png)

Prior against posterior, to see where the data say little. The default
prior is parameter expanded (`prior = "px"`), with uniform priors on the
correlations. `prior = "iw"` is the inverse-Wishart with
$`\nu = d - 1 + 0.002`$, whose variances each have the familiar
inverse-gamma(0.001, 0.001) prior. In simulations like this one it
shrank the genetic correlation between the sexes toward zero (0.20
against a true 0.70 at the youngest age) and pushed small variances and
repeatabilities up, so compare the two when the check flags the
summaries you report.

``` r

rr_prior_check(fit, n_draws = 300, ages = c(1, 6))
#> Prior ("px") and posterior, median [95% interval]
#>  parameter                 prior                    posterior             
#>  VA[F, age=1]              5.26 [0.191, 286]        0.361 [0.201, 0.581]  
#>  VPE[F, age=1]             3.9 [0.0797, 189]        0.237 [0.109, 0.396]  
#>  V_sample_id[F, age=1]     0.627 [0.00189, 42.3]    0.0544 [0.0274, 0.115]
#>  VR[F, age=1]              1.32 [0.311, 31.8]       0.221 [0.176, 0.274]  
#>  VP[F, age=1]              22.9 [3.92, 449]         0.88 [0.74, 1.07]     
#>  h2[F, age=1]              0.342 [0.00607, 0.971]   0.409 [0.244, 0.578]  
#>  rep[F, age=1]             0.831 [0.0822, 0.996]    0.682 [0.598, 0.76]   
#>  share_sample_id[F, age=1] 0.0245 [2.76e-05, 0.634] 0.062 [0.0303, 0.126] 
#>  VA[M, age=1]              7.26 [0.171, 249]        0.189 [0.0693, 0.39]  
#>  VPE[M, age=1]             3.12 [0.153, 134]        0.241 [0.102, 0.419]  
#>  V_sample_id[M, age=1]     0.627 [0.00189, 42.3]    0.0544 [0.0274, 0.115]
#>  VR[M, age=1]              1.57 [0.301, 37.1]       0.252 [0.202, 0.312]  
#>  VP[M, age=1]              23.3 [3.84, 810]         0.753 [0.628, 0.912]  
#>  h2[M, age=1]              0.404 [0.00801, 0.975]   0.252 [0.0929, 0.467] 
#>  rep[M, age=1]             0.822 [0.0759, 0.998]    0.589 [0.465, 0.685]  
#>  share_sample_id[M, age=1] 0.0291 [2.21e-05, 0.729] 0.0715 [0.0372, 0.144]
#>  VA[F, age=6]              6.6 [0.18, 394]          0.259 [0.105, 0.51]   
#>  VPE[F, age=6]             4.57 [0.0645, 294]       0.331 [0.17, 0.53]    
#>  V_sample_id[F, age=6]     0.627 [0.00189, 42.3]    0.0544 [0.0274, 0.115]
#>  VR[F, age=6]              1.32 [0.311, 31.8]       0.221 [0.176, 0.274]  
#>  VP[F, age=6]              25.6 [3.42, 905]         0.885 [0.734, 1.07]   
#>  h2[F, age=6]              0.339 [0.00663, 0.979]   0.298 [0.128, 0.519]  
#>  rep[F, age=6]             0.848 [0.124, 0.996]     0.684 [0.593, 0.76]   
#>  share_sample_id[F, age=6] 0.0238 [3.74e-05, 0.586] 0.062 [0.0309, 0.127] 
#>  VA[M, age=6]              6.84 [0.171, 327]        0.319 [0.125, 0.644]  
#>  VPE[M, age=6]             3.23 [0.148, 156]        0.262 [0.057, 0.517]  
#>  V_sample_id[M, age=6]     0.627 [0.00189, 42.3]    0.0544 [0.0274, 0.115]
#>  VR[M, age=6]              1.57 [0.301, 37.1]       0.252 [0.202, 0.312]  
#>  VP[M, age=6]              23.5 [3.2, 666]          0.907 [0.756, 1.1]    
#>  h2[M, age=6]              0.39 [0.00656, 0.975]    0.358 [0.149, 0.63]   
#>  rep[M, age=6]             0.827 [0.0832, 0.996]    0.659 [0.556, 0.743]  
#>  share_sample_id[M, age=6] 0.0266 [2.00e-05, 0.756] 0.0596 [0.0297, 0.124]
#>  rG_age[F, age=1~6]        -0.199 [-0.999, 0.998]   0.106 [-0.411, 0.564] 
#>  rG_age[M, age=1~6]        -0.339 [-1, 0.997]       0.584 [-0.135, 0.999] 
#>  rG_groups[F~M, age=1]     -0.0371 [-0.945, 0.981]  0.311 [-0.171, 0.752] 
#>  rG_groups[F~M, age=6]     0.0038 [-0.963, 0.945]   0.406 [-0.0768, 0.838]
#>  width_ratio flag
#>  0.00            
#>  0.00            
#>  0.00            
#>  0.00            
#>  0.00            
#>  0.35            
#>  0.18            
#>  0.15            
#>  0.00            
#>  0.00            
#>  0.00            
#>  0.00            
#>  0.00            
#>  0.39            
#>  0.24            
#>  0.15            
#>  0.00            
#>  0.00            
#>  0.00            
#>  0.00            
#>  0.00            
#>  0.40            
#>  0.19            
#>  0.16            
#>  0.00            
#>  0.00            
#>  0.00            
#>  0.00            
#>  0.00            
#>  0.50            
#>  0.21            
#>  0.12            
#>  0.49            
#>  0.57        *   
#>  0.48            
#>  0.48            
#> 
#> * posterior interval wider than 0.5 of the prior's: the data say little here.
#> Seed: 205725537
```

## Several traits

Give several traits and a family for each. Gaussian, Poisson and
threshold traits can be mixed; missing values are allowed. The model
estimates genetic, permanent-environment and residual covariances
between the traits, and rrQG adds the genetic correlation between traits
at each age (`rG_traits`). With an offset, it enters the Poisson traits
only.

``` r

fit2 <- fit_rr_animal(dat, trait = c("count", "mass"),
                      family = c("poisson", "gaussian"), pedigree = ped,
                      offset = "exposure", age = "age", by = "sex",
                      repeated = TRUE)
rrQG(fit2)
```

## From an MCMCglmm script

A script such as

``` r

MCMCglmm(count ~ age + sex + offset(log(exposure)),
         random = ~ us(sex + sex:age):animal +
           us(at.level(sex, 1) + at.level(sex, 1):age):pe +
           us(at.level(sex, 2) + at.level(sex, 2):age):pe + sample_id,
         rcov = ~ idh(sex):units, family = "poisson", ...)
```

corresponds to

``` r

fit_rr_animal(data, trait = "count", family = "poisson",
              offset = "exposure", age = "age", age_order = 1, by = "sex",
              repeated = TRUE, random = "sample_id", prior = "px_wide")
```

`prior = "px_wide"` is close to a hand-written prior with
`alpha.V = 1000` and `nu` equal to the dimension on every G term. A
prior list written exactly as in the script (`list(G = ..., R = ...)`)
can also be passed to `prior`, as long as its blocks match
`fit$structures`. With a few thousand records the wide prior and the
default `"px"` gave the same answers in simulation, but on its own the
wide prior puts heritability near 0 or 1 and repeatability near 1, which
shows in small data sets.

with three differences: the offset is really in the model; the fixed age
effect is a separate curve for each sex, in the same Legendre columns as
the random part; and age is rescaled to $`[-1, 1]`$ before the
polynomials are taken.

## References

de Villemereuil P, Schielzeth H, Nakagawa S, Morrissey M (2016). General
methods for evolutionary quantitative genetic inference from generalized
mixed models. Genetics 204:1281-1294.

Hadfield JD (2010). MCMC methods for multi-response generalized linear
mixed models: the MCMCglmm R package. Journal of Statistical Software
33(2):1-22.

Kirkpatrick M, Lofsvold D, Bulmer M (1990). Analysis of the inheritance,
selection and evolution of growth trajectories. Genetics 124:979-993.
