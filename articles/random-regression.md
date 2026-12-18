# Random regression on age

This article sets out the model behind rrQG with small calculations
only; nothing is fitted, so every chunk runs instantly. It uses a
covariance matrix chosen by hand where a real analysis would have a
posterior.

## Curves instead of variances

An ordinary animal model gives each individual one breeding value. A
random regression gives each individual a breeding value curve over age,

a_i(t) = \sum\_{k=0}^{K} \phi_k(t)\\ a\_{ik},

a weighted sum of fixed basis functions \phi_k with individual weights
a\_{ik}. The weights of all individuals are correlated through the
pedigree, with covariance matrix K_A between the weights of one
individual. Everything that rrQG reports comes from K_A (and the
matching K\_{PE} for the permanent environment) and the basis.

The covariance of breeding values at ages s and t is

\mathrm{Cov}\\a(s), a(t)\\ = \phi(s)' K_A\\ \phi(t),

so V_A(t) = \phi(t)' K_A \phi(t), and the genetic correlation between
two ages is the covariance over the square root of the product of the
variances. This function of two ages is the genetic covariance function
of Kirkpatrick et al. (1990).

## The basis

rrQG uses Legendre polynomials of age rescaled to \[-1, 1\] over the
observed range: the youngest age in the data maps to -1, the oldest to
1, and the midpoint to 0. Degree 0 is the constant 1; degrees 1 to 3 are
scaled by \sqrt{(2k + 1)/2}, which gives them unit norm on \[-1, 1\].
Degree 0 is left at 1 rather than 1/\sqrt{2}, so that the intercept
coefficient is on the scale of the trait.

``` r

legendre <- function(age, limits = range(age), order = 2) {
  x <- -1 + 2 * (age - limits[1]) / diff(limits)
  p <- cbind(1, x, (3 * x^2 - 1) / 2, (5 * x^3 - 3 * x) / 2)
  scale <- c(1, sqrt((2 * (1:3) + 1) / 2))
  p[, 1:(order + 1), drop = FALSE] *
    rep(scale[1:(order + 1)], each = length(age))
}
ages <- seq(1, 6, by = 0.1)
Phi <- legendre(ages, order = 2)
matplot(ages, Phi, type = "l", lty = 1, lwd = 2,
        col = c("#000000", "#0072B2", "#D55E00"),
        xlab = "Age", ylab = expression(phi[k](t)))
legend("bottom", c("degree 0", "degree 1", "degree 2"), lwd = 2,
       col = c("#000000", "#0072B2", "#D55E00"), bty = "n", horiz = TRUE)
```

![](random-regression_files/figure-html/basis-1.png)

Two consequences follow from the rescaling. First, the intercept
coefficient is the value at the middle of the age range, not at age 0,
so the intercept variance in K_A is V_A at the mid-age when the slope
terms are zero, and the intercept-slope covariance says whether genetic
variance rises or falls away from the middle. Second, K_A depends on the
age range of the data. Two studies with different age ranges cannot
compare their K_A directly; compare V_A(t) and the genetic correlations
at the same ages instead. rrQG reports those.

The polynomials are orthogonal on \[-1, 1\], which keeps the intercept
and slope columns of the design close to uncorrelated when ages are
spread evenly. Raw powers of age (age, age²) do not have this property
and mix poorly in MCMC.

## From K_A to V_A(t)

A degree-1 model with a positive intercept-slope covariance:

``` r

KA <- matrix(c(0.30, 0.05,
               0.05, 0.10), 2,
             dimnames = list(c("intercept", "L1"), c("intercept", "L1")))
Phi1 <- legendre(ages, order = 1)
VA_t <- rowSums((Phi1 %*% KA) * Phi1)
plot(ages, VA_t, type = "l", lwd = 2, ylim = c(0, max(VA_t)),
     xlab = "Age", ylab = expression(V[A](t)))
```

![](random-regression_files/figure-html/va-1.png)

With degree 1, V_A(t) is a quadratic in age. Its minimum lies where
\phi_1(t) = -K\_{01}/K\_{11}; with a positive covariance that is below
the mid-age, here at

``` r

x_min <- -KA[1, 2] / KA[2, 2] / sqrt(3 / 2)  # rescaled age of the minimum
1 + (x_min + 1) / 2 * 5                      # back to the age scale
#> [1] 2.479379
```

A degree-1 model therefore cannot make V_A rise monotonically with age
while staying flat at young ages, or show a peak in the middle: it can
only make a U, or the arm of one. Degree 2 adds that flexibility, at the
cost of six covariance parameters instead of three (ten for degree 3).

The genetic correlation between ages:

``` r

at <- c(1, 2, 3, 4, 5, 6)
P <- legendre(at, limits = c(1, 6), order = 1)
G_ages <- P %*% KA %*% t(P)
dimnames(G_ages) <- list(at, at)
round(cov2cor(G_ages), 2)
#>      1    2    3    4    5    6
#> 1 1.00 0.96 0.84 0.67 0.50 0.35
#> 2 0.96 1.00 0.96 0.85 0.71 0.59
#> 3 0.84 0.96 1.00 0.96 0.88 0.79
#> 4 0.67 0.85 0.96 1.00 0.98 0.93
#> 5 0.50 0.71 0.88 0.98 1.00 0.99
#> 6 0.35 0.59 0.79 0.93 0.99 1.00
```

Under degree 1 the correlation between two ages can only fall as they
move apart, and reaches its lowest between the two ends of the range.
Under degree 0 (intercept only) every correlation is 1: the same genes
act at every age, with the same variance.

## Eigenfunctions

The eigenvectors of K_A define curves \phi(t)' v_j, the eigenfunctions
of the covariance function. The first is the direction of age-specific
change with the most genetic variance.

``` r

e <- eigen(KA)
e$values / sum(e$values)   # share of genetic variance
#> [1] 0.7795085 0.2204915
matplot(ages, Phi1 %*% e$vectors, type = "l", lty = 1, lwd = 2,
        col = c("#0072B2", "#D55E00"), xlab = "Age", ylab = "Eigenfunction")
abline(h = 0, lty = 3)
```

![](random-regression_files/figure-html/eigen-1.png)

Here the first eigenfunction is positive at every age: genetic variation
mostly moves the whole curve up or down. The second crosses zero:
individuals that are high early and low late, or the reverse. A second
eigenvalue near zero means there is little genetic variation in the
shape of the curve, whatever the degree fitted.

## Why the ends are uncertain

V_A(t) at the middle of the range rests on the intercept variance alone,
because \phi_1 is zero there. Away from the middle,

V_A(t) = K\_{00} + 2\phi_1(t) K\_{01} + \phi_1(t)^2 K\_{11},

so the errors in the covariance and the slope variance enter too, the
latter with weight \phi_1(t)^2, which is largest at the ends. Slope
variances are also the hardest elements to estimate, since only the
spread of each individual’s own records over age informs them. Suppose
the posterior standard deviations of K\_{00}, K\_{01} and K\_{11} are
0.04, 0.03 and 0.05 (independent, for simplicity):

``` r

set.seed(1)
K_draws <- cbind(rnorm(4000, KA[1, 1], 0.04), rnorm(4000, KA[1, 2], 0.03),
                 rnorm(4000, KA[2, 2], 0.05))
VA_draws <- K_draws[, 1] + 2 * Phi1[, 2] %o% K_draws[, 2] +
  Phi1[, 2]^2 %o% K_draws[, 3]
band <- apply(VA_draws, 1, quantile, c(0.025, 0.975))
plot(ages, VA_t, type = "l", lwd = 2, ylim = range(band),
     xlab = "Age", ylab = expression(V[A](t)))
polygon(c(ages, rev(ages)), c(band[1, ], rev(band[2, ])),
        col = "#0072B233", border = NA)
```

![](random-regression_files/figure-html/ends-1.png)

The interval is nearly three times as wide at the ends as in the middle,
with no shortage of data at the ends. Real data usually make it worse,
since the youngest and oldest ages often have fewer records.
[`fit_rr_animal()`](https://alexisgarretson.com/rrQG/reference/fit_rr_animal.md)
warns when fewer than 5% of records fall in the lowest or highest fifth
of the age range, and
[`rrQG()`](https://alexisgarretson.com/rrQG/reference/rrQG.md) prints
the number of individuals at each age. Ages outside the observed range
are extrapolation and give a warning.

Degree 2 and 3 polynomials make this worse: the curves bend at the ends
to fit a few records, and V_A(t) can turn up at both ends of the range
for no biological reason. Prefer the lowest degree that the data
support;
[`vignette("age-degree")`](https://alexisgarretson.com/rrQG/articles/age-degree.md)
shows how to choose it.

## Heritability and repeatability

Heritability at age t is V_A(t) / V_P(t), with

V_P(t) = V_A(t) + V\_{PE}(t) + V_R(t) + \textstyle\sum
V\_{\text{other}},

and repeatability is (V_A(t) + V\_{PE}(t)) / V_P(t). V\_{PE}(t) comes
from K\_{PE} in the same way as V_A(t), possibly with a different degree
(`age_order = c(2, 1)`). The residual variance V_R is constant unless
`age_breaks` gives it one value per age class, or `by` gives one per
group.

Because V_P(t) changes with age too, the shape of h^2(t) need not follow
the shape of V_A(t):

``` r

KPE <- matrix(c(0.20, -0.03,
                -0.03, 0.05), 2)
VPE_t <- rowSums((Phi1 %*% KPE) * Phi1)
VR <- 0.3
h2_t <- VA_t / (VA_t + VPE_t + VR)
rep_t <- (VA_t + VPE_t) / (VA_t + VPE_t + VR)
matplot(ages, cbind(h2_t, rep_t), type = "l", lty = 1, lwd = 2,
        col = c("#0072B2", "#D55E00"), ylim = c(0, 1),
        xlab = "Age", ylab = "")
legend("topleft", c("h2", "rep"), lwd = 2, col = c("#0072B2", "#D55E00"),
       bty = "n")
```

![](random-regression_files/figure-html/h2-1.png)

## Random regression and age classes

With records at k distinct ages, a random regression of degree k - 1 is
a reparametrisation of a k-trait model with one trait per age: both have
k(k+1)/2 covariance parameters, and \Phi K_A \Phi' can be any covariance
matrix between the ages. Lower degrees impose smoothness, and that is
where the gain in precision comes from. A model with one trait per age
class estimates each age’s variance mainly from records at that age; a
degree-1 regression borrows from every age.

Ages can also be rounded into classes before fitting, with `age_bin = 5`
for example. This reduces the number of distinct ages that need a row in
the summaries and can help when ages are recorded with spurious
precision. It does not change the number of parameters.

## References

Kirkpatrick M, Lofsvold D, Bulmer M (1990). Analysis of the inheritance,
selection and evolution of growth trajectories. Genetics 124:979-993.

Meyer K, Hill WG (1997). Estimation of genetic and phenotypic covariance
functions for longitudinal or ‘repeated’ records by restricted maximum
likelihood. Livestock Production Science 47:185-200.

Schaeffer LR (2004). Application of random regression models in animal
breeding. Livestock Production Science 86:35-45.
