# Counts and offsets

Counts (offspring, mutations, parasites, visits) are fitted as Poisson
traits with a log link. When records were observed for different lengths
of time or effort, the expected count scales with that exposure, and the
model needs an offset. This article covers the offset, what the residual
variance of a Poisson model means, and how to check that the model
reproduces the counts.

``` r

library(rrQG)
```

## The model for one record

For a record with exposure E,

y \sim \mathrm{Poisson}(\lambda), \qquad \log \lambda = \log E +
\mu(t) + a(t) + p(t) + e,

where a(t) and p(t) are the genetic and permanent-environment curves and
e is a record-level residual. MCMCglmm always fits e for Poisson traits.
It makes the counts overdispersed relative to a Poisson with the same
mean, and its variance V_R is part of the latent-scale V_P.

## The offset

An offset is a fixed effect whose coefficient is known to be 1. The
usual way to write it, `offset(log(exposure))` in the fixed formula,
does nothing in MCMCglmm: the term is dropped without a message, and the
model is fitted as if every record had the same exposure. rrQG refuses
[`offset()`](https://rdrr.io/r/stats/offset.html) terms and asks for the
column instead:

``` r

set.seed(5)
ped <- simulate_pedigree(n_gen = 3, n_per_gen = 250, n_sires = 25)
dat <- simulate_rr(ped, n_records = 3, ages = 1:6,
                   VA = matrix(c(0.30, 0.05,
                                 0.05, 0.10), 2),
                   VPE = 0.2, VR = 0.2, mean = 0,
                   family = "poisson", exposure = c(1, 20))
fit_rr_animal(dat, trait = "y", pedigree = ped, family = "poisson",
              covariates = "offset(log(exposure))", age = "age",
              repeated = TRUE)
#> Error: Give the exposure column as `offset = "column"`; MCMCglmm ignores offset() terms.
```

With `offset = "exposure"`, rrQG adds `log_exposure` as a covariate and
gives its coefficient a prior with mean 1 and variance 10^{-6}, so it
cannot move from 1. The other fixed effects get a prior with variance
10^8, flat for any practical purpose.

``` r

fit <- fit_rr_animal(dat, trait = "y", pedigree = ped, family = "poisson",
                     offset = "exposure", age = "age", repeated = TRUE,
                     nitt = 8000, burnin = 1000, thin = 7)
fit$prior_spec$B
#> $mu
#> [1] 0 0 1
#> 
#> $V
#>       [,1]  [,2]  [,3]
#> [1,] 1e+08 0e+00 0e+00
#> [2,] 0e+00 1e+08 0e+00
#> [3,] 0e+00 0e+00 1e-06
summary(fit$model$Sol[, "log_exposure"])
#> 
#> Iterations = 1001:7994
#> Thinning interval = 7 
#> Number of chains = 1 
#> Sample size per chain = 1000 
#> 
#> 1. Empirical mean and standard deviation for each variable,
#>    plus standard error of the mean:
#> 
#>           Mean             SD       Naive SE Time-series SE 
#>      9.999e-01      1.021e-03      3.229e-05      3.229e-05 
#> 
#> 2. Quantiles for each variable:
#> 
#>   2.5%    25%    50%    75%  97.5% 
#> 0.9979 0.9992 0.9998 1.0006 1.0020
```

`offset` takes the exposures themselves, not their logs; a column with
zeros or negative values gives an error. Records with zero exposure
carry no information about the rate and should be dropped.

## What happens without it

The same data fitted with no offset:

``` r

fit_none <- fit_rr_animal(dat, trait = "y", pedigree = ped,
                          family = "poisson", age = "age", repeated = TRUE,
                          nitt = 8000, burnin = 1000, thin = 7)
latent <- function(f) {
  x <- rrQG(f, ages = 3.5, observed = FALSE)
  x <- x[x$stat %in% c("VA", "VR", "h2", "rep"), ]
  setNames(round(x$estimate, 3), x$stat)
}
rbind(offset = latent(fit), none = latent(fit_none))
#>           VA    VR    h2   rep
#> offset 0.361 0.216 0.475 0.717
#> none   0.399 0.628 0.352 0.448
```

These are latent-scale values at mid-age. Without the offset the
variation in exposure has to go somewhere, and most of it lands in the
residual, so heritability and repeatability are biased down. In four
simulated data sets like this one (true intercept 0, h^2 0.43,
repeatability 0.71), fits without the offset gave an intercept of 2.16,
h^2 0.27 and repeatability 0.46, and no interval covered the truth; with
the offset the estimates were -0.0003, 0.44 and 0.72.

When exposure is correlated with genotype (longer-lived individuals
observed for longer, for example) the bias can go in either direction,
and it also moves the genetic covariances with age.

## Results at a given exposure

Latent-scale summaries do not depend on exposure: log exposure only
shifts the latent mean. Observed-scale summaries do, because the
variance of a count grows with its mean. By default rrQG reports them at
the median exposure and says so in the header:

``` r

s <- rrQG(fit, ages = c(1, 6))
s
#> Animal model for `y` (Poisson, log link): posterior median [95% HPD interval]
#> Conditional on fixed effects: latent mean set to the records' average fixed-effect prediction.
#> Offset log(`exposure`): summaries are for exposure = 10.65.
#> Latent scale of Poisson traits is the log scale, of threshold traits the probit scale; genetic correlations are the same on both scales.
#> 
#> Latent scale
#>         n   VA                   VP                   h2                  
#> age = 1 501 0.337 [0.235, 0.463] 0.743 [0.659, 0.832] 0.457 [0.342, 0.58] 
#> age = 6 509 0.653 [0.485, 0.825] 1.06 [0.941, 1.21]   0.616 [0.507, 0.706]
#>         rep                
#> age = 1 0.709 [0.66, 0.754]
#> age = 6 0.797 [0.759, 0.83]
#> 
#> Observed scale
#>         n   mean_obs          VA_obs           h2_obs              
#> age = 1 501 15 [13.3, 16.6]   76.2 [44.4, 112] 0.29 [0.22, 0.36]   
#> age = 6 509 16.7 [14.7, 19.3] 182 [112, 270]   0.335 [0.284, 0.373]
#>         rep_obs             
#> age = 1 0.593 [0.547, 0.644]
#> age = 6 0.681 [0.64, 0.719] 
#> 
#> All statistics (variances, means, evolvability): as.data.frame(x).
#> 
#> Genetic correlations between ages (intervals in the data frame)
#>       1 6
#> 1 1.000  
#> 6 0.486 1
#> 
#> Some effective sample sizes are below 400.
```

`exposure = 1` gives the numbers for one unit of exposure (one year, one
sampling night), the natural choice when comparing studies.
`exposure = "observed"` keeps each record’s own exposure and averages
over them:

``` r

e1 <- rrQG(fit, ages = c(1, 6), exposure = 1)
e_obs <- rrQG(fit, ages = c(1, 6), exposure = "observed")
keep <- c("mean_obs", "h2_obs", "rep_obs")
data.frame(parameter = s$parameter[s$stat %in% keep],
           median_exposure = round(s$estimate[s$stat %in% keep], 3),
           exposure_1 = round(e1$estimate[e1$stat %in% keep], 3),
           observed = round(e_obs$estimate[e_obs$stat %in% keep], 3))
#>         parameter median_exposure exposure_1 observed
#> 1 mean_obs[age=1]          15.028      1.412   12.156
#> 2   h2_obs[age=1]           0.290      0.186    0.286
#> 3  rep_obs[age=1]           0.593      0.383    0.585
#> 4 mean_obs[age=6]          16.703      1.567   13.510
#> 5   h2_obs[age=6]           0.335      0.258    0.332
#> 6  rep_obs[age=6]           0.681      0.526    0.676
```

Observed-scale heritability of counts rises with the mean count, since
the Poisson sampling noise becomes a smaller share of the variance.
Always report the exposure with an observed-scale number.
[`vignette("latent-observed")`](https://alexisgarretson.com/rrQG/articles/latent-observed.md)
has more on the two scales.

## Checking the fit to the counts

[`rr_ppc()`](https://alexisgarretson.com/rrQG/reference/rr_ppc.md)
simulates replicate data sets from posterior draws, with each record’s
own exposure, and compares summaries of the replicates with the data:

``` r

ppc <- rr_ppc(fit, n_sims = 200, seed = 1)
ppc
#> Posterior predictive check, 200 replicate data sets
#> p: share of replicates at least as large as the observed value; values near 0 or 1 flag misfit.
#> 
#>  trait statistic observed median lower upper     p
#>      y      mean     14.5   15.1  12.8  18.1 0.670
#>      y       var    387.1  453.5 282.1 804.7 0.750
#>      y       max    250.0  335.0 202.9 776.3 0.810
#>      y       q90     34.0   35.0  29.0  42.0 0.660
#>      y       q95     49.0   51.0  42.0  62.0 0.650
#>      y       q99     88.0   98.0  80.0 124.0 0.855
#>      y     q99.9    223.0  200.5 139.1 323.5 0.285
#> 
#> Seed: 1
```

`p` is the share of replicates at least as large as the observed value.
Values near 0 or 1 mean the model does not reproduce that feature of the
data. The maximum and upper quantiles are the most informative for
counts: they show whether the residual variance captures the tail.

Data with excess zeros (a fifth of the counts set to zero, as if some
individuals were missed):

``` r

dat_zi <- dat
dat_zi$y[sample(nrow(dat_zi), nrow(dat_zi) / 5)] <- 0
fit_zi <- fit_rr_animal(dat_zi, trait = "y", pedigree = ped,
                        family = "poisson", offset = "exposure",
                        age = "age", repeated = TRUE,
                        nitt = 8000, burnin = 1000, thin = 7)
ppc_zi <- rr_ppc(fit_zi, n_sims = 200, seed = 1)
ppc_zi
#> Posterior predictive check, 200 replicate data sets
#> p: share of replicates at least as large as the observed value; values near 0 or 1 flag misfit.
#> 
#>  trait statistic observed median lower  upper     p
#>      y      mean     11.6   15.1  12.1   19.3 0.990
#>      y       var    350.2 1722.7 766.0 5713.2 1.000
#>      y       max    250.0 1036.0 503.8 2989.1 1.000
#>      y       q90     29.0   34.0  27.0   43.0 0.940
#>      y       q95     45.0   59.0  48.0   77.0 0.995
#>      y       q99     82.0  167.0 124.0  218.1 1.000
#>      y     q99.9    205.0  497.1 321.3  870.3 1.000
#> 
#> Seed: 1
plot(ppc_zi, statistic = "max")
```

![plot of chunk ppc-zeros](figures/counts-offsets-ppc-zeros-1.png)

The model absorbs the extra zeros by inflating the residual variance,
which fattens the upper tail of the replicates beyond what the data
show. MCMCglmm has zero-inflated Poisson families (`zipoisson`), but
rrQG does not fit them; if zeros come from a separate process, such as
failure to detect, model that process directly or analyse the non-zero
records separately.

## Several Poisson traits, and Poisson with Gaussian

With several traits, the offset enters every Poisson trait and none of
the others.
[`vignette("several-traits")`](https://alexisgarretson.com/rrQG/articles/several-traits.md)
has an example.
