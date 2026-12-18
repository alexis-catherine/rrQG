# Get started with rrQG

rrQG fits animal models in which genetic and permanent-environment
values change with age, and reports what these models are usually fitted
for: additive genetic variance, heritability and repeatability at each
age, and genetic correlations between ages, sexes and traits. Models are
fitted with MCMCglmm. Poisson and binary traits are reported on the
latent scale and on the observed scale (with QGglmm), and Poisson traits
can have an offset.

This page runs one model from start to finish. The other articles take
each step further. The chains here are far too short for real results;
they keep the page quick to build.

``` r

library(rrQG)
```

## The model

For a record of individual i at age t,

\eta\_{it} = \mu(t) + \sum\_{k=0}^{K} \phi_k(t)\\ a\_{ik} +
\sum\_{k=0}^{K'} \phi_k(t)\\ p\_{ik} + e\_{it},

where \phi_k are normalised Legendre polynomials of age rescaled to
\[-1, 1\], a\_{ik} are genetic coefficients with covariance matrix K_A
(correlated between relatives through the pedigree), p\_{ik} are
permanent-environment coefficients with covariance K\_{PE}, and \mu(t)
is a fixed mean curve. For a Gaussian trait \eta is the trait; for a
Poisson trait it is the log of the expected count; for a binary trait it
is the probit-scale liability. The genetic variance at age t is V_A(t) =
\phi(t)' K_A \phi(t), and the same form gives covariances between ages,
sexes and traits.
[`vignette("random-regression")`](https://alexisgarretson.com/rrQG/articles/random-regression.md)
works through what this means without fitting anything.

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
                     nitt = 6000, burnin = 1000, thin = 5)
fit
#> Animal model for `y` (Poisson, log link), fitted with MCMCglmm
#>   Records: 2400 on 800 individuals
#>   Random regression on `age` (1 to 6): Legendre degree 1 genetic, 1 permanent environment, 1 mean curve
#>   Groups (sex): F (1209), M (1191)
#>   Offset: log(`exposure`)
#>   Variance components: animal, permanent:F, permanent:M, sample_id, units:F, units:M
#>   Posterior draws kept: 1000
```

`age = "age"` makes the genetic and permanent-environment values linear
functions of age (`age_order = 1`, the default). `by = "sex"` gives each
sex its own curves and residual variance and estimates the genetic
covariance between the sexes. `repeated = TRUE` adds the
permanent-environment curve, and `random` adds `sample_id` as an extra
variance. `offset` takes each record’s exposure; MCMCglmm ignores
[`offset()`](https://rdrr.io/r/stats/offset.html) in a formula, so rrQG
fixes the coefficient of log exposure at 1 through the prior instead
([`vignette("counts-offsets")`](https://alexisgarretson.com/rrQG/articles/counts-offsets.md)).

The MCMCglmm model behind it:

``` r

print(fit$model$Fixed$formula, showEnv = FALSE)
#> y ~ sex - 1 + sex:L1 + log_exposure
print(fit$model$Random$formula, showEnv = FALSE)
#> ~us(sex + sex:L1):animal + us(at.level(sex, "F") + at.level(sex, 
#>     "F"):L1):permanent + us(at.level(sex, "M") + at.level(sex, 
#>     "M"):L1):permanent + sample_id
print(fit$model$Residual$formula, showEnv = FALSE)
#> ~us(at.level(sex, "F")):units + us(at.level(sex, "M")):units
```

`L1` is the first Legendre polynomial of rescaled age, used in the fixed
and the random parts alike.
[`vignette("from-mcmcglmm")`](https://alexisgarretson.com/rrQG/articles/from-mcmcglmm.md)
maps a hand-written MCMCglmm call onto these arguments.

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

On the latent (log) scale, `h2` is V_A(t) / V_P(t) and `rep` is
(V_A(t) + V\_{PE}(t)) / V_P(t), where V_P(t) is the sum of the variance
components at age t. The observed-scale rows are the same quantities for
the counts themselves, at the median exposure, computed with QGglmm.
[`vignette("latent-observed")`](https://alexisgarretson.com/rrQG/articles/latent-observed.md)
covers the choices behind them, and
[`vignette("reading-output")`](https://alexisgarretson.com/rrQG/articles/reading-output.md)
goes through the rest of the printout.

``` r

plot(s, stats = c("VA", "h2", "rep", "h2_obs", "rep_obs", "rG_groups"),
     colours = c(F = "#C2185B", M = "#1976D2"))
```

![plot of chunk plot](figures/rrQG-plot-1.png)

The numbers along the top of each panel are the individuals with records
at each age.

## Before trusting the numbers

A real analysis needs a longer chain, a check that it converged, a
choice of polynomial degree, and a look at how much the prior
contributes:

``` r

fit <- fit_rr_animal(..., nitt = 103000, burnin = 3000, thin = 100)
rr_diagnostics(fit)                       # ESS, autocorrelation, stationarity
rr_gelman(fit, chains = 4, cores = 4)     # chains from dispersed starts
rr_age_models(fit, orders = 0:2, permanent_orders = 0:2)
rr_prior_check(fit)                       # prior next to posterior
rr_ppc(fit)                               # does the model reproduce the data
```

[`vignette("age-degree")`](https://alexisgarretson.com/rrQG/articles/age-degree.md)
and
[`vignette("priors-convergence")`](https://alexisgarretson.com/rrQG/articles/priors-convergence.md)
show these on worked examples.

## Further reading

[`vignette("random-regression")`](https://alexisgarretson.com/rrQG/articles/random-regression.md)
explains Legendre polynomials, age scaling and V_A(t) without fitting
anything, and
[`vignette("reading-output")`](https://alexisgarretson.com/rrQG/articles/reading-output.md)
goes through the output, the posterior draws and the plots. For
particular models, see
[`vignette("age-degree")`](https://alexisgarretson.com/rrQG/articles/age-degree.md)
on choosing the degrees,
[`vignette("by-sex")`](https://alexisgarretson.com/rrQG/articles/by-sex.md)
on sex-specific curves,
[`vignette("counts-offsets")`](https://alexisgarretson.com/rrQG/articles/counts-offsets.md)
on Poisson traits and exposures,
[`vignette("latent-observed")`](https://alexisgarretson.com/rrQG/articles/latent-observed.md)
on observed-scale summaries and binary traits,
[`vignette("several-traits")`](https://alexisgarretson.com/rrQG/articles/several-traits.md)
on joint models, and
[`vignette("from-mcmcglmm")`](https://alexisgarretson.com/rrQG/articles/from-mcmcglmm.md)
on translating an existing script.
[`vignette("priors-convergence")`](https://alexisgarretson.com/rrQG/articles/priors-convergence.md)
and
[`vignette("troubleshooting")`](https://alexisgarretson.com/rrQG/articles/troubleshooting.md)
cover the checks and the messages.

## References

de Villemereuil P, Schielzeth H, Nakagawa S, Morrissey M (2016). General
methods for evolutionary quantitative genetic inference from generalized
mixed models. Genetics 204:1281-1294.

Hadfield JD (2010). MCMC methods for multi-response generalized linear
mixed models: the MCMCglmm R package. Journal of Statistical Software
33(2):1-22.

Kirkpatrick M, Lofsvold D, Bulmer M (1990). Analysis of the inheritance,
selection and evolution of growth trajectories. Genetics 124:979-993.
