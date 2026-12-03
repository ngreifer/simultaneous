# *simultaneous*: Sup-t Simultaneous Confidence Bands and P-Values

## Overview

*simultaneous* computes sup-t simultaneous confidence intervals for a
vector of estimates, which jointly contain all the true parameter values
at the desired confidence level, and the simultaneous p-values that
invert them. Pointwise 95% confidence intervals each contain their own
parameter 95% of the time, but when several estimates are reported
together (e.g., multiple outcomes, the effects in several subgroups, or
the points along a dose-response curve), all of the intervals contain
their parameters less often than that. Sup-t intervals widen each
pointwise interval by the same factor, chosen to be just large enough
that all of them contain their parameters at the desired rate,
accounting for the correlation between the estimates ([Montiel Olea and
Plagborg-Møller 2019](#ref-montieloleaSimultaneousConfidenceBands2019);
[Zivich et al. 2026](#ref-zivichConfidenceRegionsMultiple2026a)). The
Bonferroni and Šidák corrections ignore this correlation, so they are
conservative when the estimates are correlated; sup-t intervals are the
same as Šidák intervals when the estimates are independent and approach
the pointwise intervals as the estimates become perfectly correlated.

The main functions are
[`simultaneous_ci()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_ci.md)
and
[`simultaneous_p_value()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_p_value.md),
which take a vector of estimates and either their covariance matrix,
which may be singular, or a matrix of bootstrap or posterior draws.
[`calibrate_level()`](https://ngreifer.github.io/simultaneous/reference/calibrate_level.md)
and
[`calibrate_p_value()`](https://ngreifer.github.io/simultaneous/reference/calibrate_level.md)
calibrate pointwise intervals and p-values computed by other functions
so that they are simultaneous. *simultaneous* is meant to be used
directly and as the back end for simultaneous inference in other
packages, such as *adrftools*, *fwb*, and *clarify*.

## Installation

You can install the current stable version of *simultaneous* from CRAN
with:

``` r

install.packages("simultaneous")
```

You can install the development version of *simultaneous* from
[GitHub](https://github.com/ngreifer/simultaneous) with:

``` r

# install.packages("pak")
pak::pak("ngreifer/simultaneous")
```

## Examples

``` r

library("simultaneous")
set.seed(123)
```

### A confidence band for a regression curve

Below, we fit a regression of fuel efficiency on a cubic polynomial in
car weight and compute the predicted fuel efficiency along a grid of 41
weights. The predictions are linear in the five model coefficients, so
their covariance matrix has rank 5 and is singular; *simultaneous*
handles this without any adjustment. We supply the residual degrees of
freedom so that the multivariate t distribution is used.

``` r

fit <- lm(mpg ~ poly(wt, 3) + hp, data = mtcars)

nd <- data.frame(wt = seq(1.5, 5.5, by = .1),
                 hp = mean(mtcars$hp))
X <- model.matrix(delete.response(terms(fit)), data = nd)

est <- drop(X %*% coef(fit))
V <- X %*% vcov(fit) %*% t(X)

# Pointwise bands
pointwise <- simultaneous_ci(est, vcov = V, df = df.residual(fit),
                             simultaneous = FALSE)
# Simultaneous bands
band <- simultaneous_ci(est, vcov = V, df = df.residual(fit))

# Simultaneous critical value
attr(band, "crit")
#> [1] 2.884037
```

The simultaneous band multiplies each standard error by 2.88 rather than
by 2.05, the critical value of the pointwise intervals. It is wider than
the pointwise band, but far narrower than a Bonferroni band for 41
estimates, which would use 3.61, because the predictions at nearby
weights are highly correlated.

``` r

library("ggplot2")

ggplot(data.frame(nd, est, band, pw = pointwise), aes(x = wt)) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = .25) +
  geom_ribbon(aes(ymin = pw.conf.low, ymax = pw.conf.high), alpha = .35) +
  geom_line(aes(y = est)) +
  labs(x = "Weight (1000 lbs)", y = "Predicted MPG") +
  theme_bw()
```

![](reference/figures/README-band-plot-1.png)

### Inference from bootstrap or posterior draws

With bootstrap or posterior draws, the simultaneous band is the product
of the equal-tailed percentile intervals, with the tail probability
calibrated so that the band contains the desired proportion of the draws
([Montiel Olea and Plagborg-Møller
2019](#ref-montieloleaSimultaneousConfidenceBands2019), Algorithm 2).
Below, we bootstrap the same predictions.

``` r

boot_est <- t(replicate(1000, {
  i <- sample.int(nrow(mtcars), replace = TRUE)
  fit_b <- update(fit, data = mtcars[i, ])
  predict(fit_b, newdata = nd)
}))

# Simultaneous band
boot_band <- simultaneous_ci(est, draws = boot_est)

head(boot_band)
#>   conf.low conf.high
#> 1 26.47784  40.00223
#> 2 26.12198  37.45392
#> 3 25.37549  34.86510
#> 4 24.35597  32.73889
#> 5 23.49601  31.30730
#> 6 22.85216  29.71772

attr(boot_band, "pointwise_level")
#> [1] 0.98999

# The proportion of bootstrap draws inside the band
inside <- boot_est >= rep(boot_band[, "conf.low"], each = nrow(boot_est)) &
  boot_est <= rep(boot_band[, "conf.high"], each = nrow(boot_est))

mean(rowSums(inside) == ncol(boot_est))
#> [1] 0.95
```

Each interval is a percentile interval at the 99% level, and together
they contain 95% of the bootstrap draws. The band is the narrowest one
containing at least 95% of the draws; it contains slightly more here
because several draws reach its edges at the same tail probability, so
any narrower band would exclude all of them at once. The calibration is
computed exactly from the ranks of the draws, so no search or random
numbers are involved.

### Simultaneous p-values

Simultaneous p-values are inversions of the simultaneous confidence
intervals: the null value for a parameter lies outside its simultaneous
interval at level \\1 - \alpha\\ when its simultaneous p-value is less
than \\\alpha\\ and inside it when the p-value is greater. With Wald
inference, these are the single-step adjusted p-values of Hothorn et al.
([2008](#ref-hothornSimultaneousInferenceGeneral2008)). Below, we test
the coefficients of a regression model.

``` r

fit2 <- lm(mpg ~ wt + hp + qsec + am + gear, data = mtcars)

# Pointwise p-values, as in summary(fit2)
(p <- simultaneous_p_value(coef(fit2)[-1], vcov = vcov(fit2)[-1, -1],
                           df = df.residual(fit2), simultaneous = FALSE))
#>          wt          hp        qsec          am        gear 
#> 0.002048918 0.230593921 0.087074588 0.135644200 0.868809914

# Bonferroni adjusted p-values
p.adjust(p, "bonferroni")
#>         wt         hp       qsec         am       gear 
#> 0.01024459 1.00000000 0.43537294 0.67822100 1.00000000

# Simultaneous p-values
simultaneous_p_value(coef(fit2)[-1], vcov = vcov(fit2)[-1, -1],
                     df = df.residual(fit2))
#>          wt          hp        qsec          am        gear 
#> 0.008867346 0.613050171 0.289915622 0.415683049 0.999795831
```

### Calibrating intervals and p-values computed elsewhere

[`simultaneous_ci()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_ci.md)
and
[`simultaneous_p_value()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_p_value.md)
compute intervals and p-values from the estimates and their covariance
matrix or draws, and they return them in their own format. Often another
function already computes intervals and p-values in the desired form,
such as [`confint()`](https://rdrr.io/r/stats/confint.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) for a regression
model, [`boot::boot.ci()`](https://rdrr.io/pkg/boot/man/boot.ci.html)
for a bootstrap, or the
[`summary()`](https://rdrr.io/r/base/summary.html) method of a package.
[`calibrate_level()`](https://ngreifer.github.io/simultaneous/reference/calibrate_level.md)
computes the pointwise confidence level at which intervals are
simultaneous, which can be supplied to any of these functions in place
of the usual level, and
[`calibrate_p_value()`](https://ngreifer.github.io/simultaneous/reference/calibrate_level.md)
converts the pointwise p-values they report into simultaneous ones. With
draws, the calibrated level can be supplied to any function that
computes percentile intervals from the same draws. Packages that already
compute intervals and p-values can use these two functions to add
simultaneous inference without changing how they compute them.

Below, we compute simultaneous 95% confidence intervals for the
coefficients of `fit2` by supplying the calibrated level to
[`confint()`](https://rdrr.io/r/stats/confint.html).

``` r

V2 <- vcov(fit2)[-1, -1]

level <- calibrate_level(.95, vcov = V2, df = df.residual(fit2))
level
#> [1] 0.9875493
#> attr(,"crit")
#> [1] 2.685289

confint(fit2, level = level)[-1, ]
#>          0.623 %   99.377 %
#> wt   -5.70908221 -0.6914994
#> hp   -0.05820339  0.0216827
#> qsec -0.40870944  2.0110414
#> am   -2.04235519  7.5348027
#> gear -2.60190249  2.9465740
```

Each interval is a pointwise 98.8% interval, and together they contain
all five coefficients with 95% confidence. These are the intervals
[`simultaneous_ci()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_ci.md)
computes, up to Monte Carlo error in the critical value. Note that
[`confint()`](https://rdrr.io/r/stats/confint.html) labels the columns
with the pointwise level rather than the simultaneous one.

Similarly, below we convert the pointwise p-values reported by
[`summary()`](https://rdrr.io/r/base/summary.html) into simultaneous
ones. The pointwise p-values must be the ones that invert the pointwise
intervals, so we supply the same covariance matrix and degrees of
freedom used to compute them.

``` r

p_lm <- coef(summary(fit2))[-1, "Pr(>|t|)"]

p_sim <- calibrate_p_value(p_lm, vcov = V2, df = df.residual(fit2))
p_sim
#>         wt         hp       qsec         am       gear 
#> 0.00885519 0.61301695 0.28981668 0.41560207 0.99979562
```

The coefficient on `wt`, for example, has a pointwise p-value of 0.002
and a simultaneous p-value of 0.009, so it remains significant at the
.05 level after accounting for the five tests. These are the
simultaneous p-values computed with
[`simultaneous_p_value()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_p_value.md)
above, again up to Monte Carlo error.

## Computational Details

With a covariance matrix, the critical value is the quantile of the
maximum of the absolute values of a multivariate t (or normal) vector
with the correlation matrix of the estimates. It is computed from a
factor of the correlation matrix, which can be singular, by integrating
over the length of the vector analytically and averaging over its
direction, which is much faster and more accurate than simulating the
vector itself. When the correlation matrix has rank 2, the average is
computed exactly by numerical integration. Otherwise, directions are
simulated (quasi-randomly when a few eigenvalues of the correlation
matrix dominate, as for estimates along a curve), with enough of them
that the Monte Carlo standard error of the critical value is at most
about .001. Because the simulation uses random numbers,
[`set.seed()`](https://rdrr.io/r/base/Random.html) should be called for
reproducible results.

With draws, no random numbers are used. The tail probability of the
percentile intervals is found exactly from two ranks per estimate and
one partial sort rather than by bisection, and it is never larger than
the pointwise one, so the simultaneous intervals are never narrower than
the pointwise ones. The continuous sample quantiles of
[`quantile()`](https://rdrr.io/r/stats/quantile.html) (types 4 to 9) are
supported.

## Citing *simultaneous*

Please cite *simultaneous* when using it for analysis presented in
publications. A citation can be generated using
`citation("simultaneous")` in R. For reproducibility purposes, it is
also important to include the version number for the version used.
Please also cite Montiel Olea and Plagborg-Møller
([2019](#ref-montieloleaSimultaneousConfidenceBands2019)) for the sup-t
method.

## Questions and Bug Reports

To report a bug, please use the GitHub
[Issues](https://github.com/ngreifer/simultaneous/issues) page. If
possible, please provide enough information to reproduce the bug,
including the version of the package you are using, the version of R you
are using, and the code you ran.

## References

Hothorn, Torsten, Frank Bretz, and Peter Westfall. 2008. “Simultaneous
Inference in General Parametric Models.” *Biometrical Journal* 50 (3):
346–63. <https://doi.org/10.1002/bimj.200810425>.

Montiel Olea, José Luis, and Mikkel Plagborg-Møller. 2019. “Simultaneous
Confidence Bands: Theory, Implementation, and an Application to SVARs.”
*Journal of Applied Econometrics* 34 (1): 1–17.
<https://doi.org/10.1002/jae.2656>.

Zivich, Paul N., Stephen R. Cole, Noah Greifer, Lina M. Montoya, Michael
R. Kosorok, and Jessie K. Edwards. 2026. “Confidence Regions for
Multiple Outcomes, Effect Modifiers, and Other Multiple Comparisons.”
*American Journal of Epidemiology* 195 (11): 2768–74.
<https://doi.org/10.1093/aje/kwag174>.
