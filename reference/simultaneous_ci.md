# Compute simultaneous confidence intervals

`simultaneous_ci()` computes sup-t simultaneous confidence intervals for
a vector of estimates, which jointly contain all the true parameter
values at the desired confidence level (i.e., they form a simultaneous
confidence band). The intervals can be computed from the covariance
matrix of the estimates or from a matrix of bootstrap or posterior
draws.

## Usage

``` r
simultaneous_ci(
  estimate = NULL,
  vcov = NULL,
  draws = NULL,
  conf_level = 0.95,
  method = NULL,
  df = Inf,
  quantile_type = 7,
  simultaneous = TRUE
)
```

## Arguments

- estimate:

  `numeric`; a vector of estimates. Required when `method = "wald"`.
  With `method = "perc"`, the estimates are not used except to name the
  output and can be omitted.

- vcov:

  the covariance matrix of the estimates, with one row and one column
  per estimate. It can be singular, as it is, for example, for estimates
  along a curve that are smooth functions of a few model coefficients.
  Only one of `vcov` or `draws` can be supplied.

- draws:

  a matrix or data frame of draws of the estimates, with one row per
  draw and one column per estimate. These can be bootstrap replicates,
  draws from a posterior distribution, or draws from a quasi-Bayesian
  (i.e., simulated) sampling distribution. Only one of `vcov` or `draws`
  can be supplied.

- conf_level:

  `numeric`; the desired simultaneous confidence level. Default is .95.

- method:

  string; the type of interval to compute. Allowable options include
  `"wald"` for Wald intervals, which add and subtract a multiple of each
  standard error from each estimate, and `"perc"` for percentile
  intervals, which are quantiles of the draws. Percentile intervals can
  only be computed when `draws` is supplied, in which case they are the
  default; otherwise, the default is `"wald"`. With `method = "wald"`
  and `draws` supplied, the covariance matrix of the draws is used as
  `vcov`. See Details.

- df:

  `numeric`; the degrees of freedom of the multivariate t distribution
  used with `method = "wald"`. Default is `Inf` to use the multivariate
  normal distribution. Any positive value is allowed, including
  non-integer values. Ignored with `method = "perc"`.

- quantile_type:

  the type of sample quantile used to compute percentile intervals with
  `method = "perc"`, numbered as in the `type` argument of
  [`stats::quantile()`](https://rdrr.io/r/stats/quantile.html).
  Allowable options include the integers from 4 to 9, which correspond
  to the continuous sample quantiles described in
  [`stats::quantile()`](https://rdrr.io/r/stats/quantile.html). Default
  is 7, the default of
  [`quantile()`](https://rdrr.io/r/stats/quantile.html). Ignored with
  `method = "wald"`. See
  [`calibrate_level()`](https://ngreifer.github.io/simultaneous/reference/calibrate_level.md)
  for using other quantile functions, which require only that the
  quantile function equal the order statistics of the draws at the same
  probabilities as one of these types.

- simultaneous:

  `logical`; whether to compute simultaneous intervals (`TRUE`) or
  pointwise intervals (`FALSE`), which each contain their own parameter
  at the desired confidence level but do not jointly contain all of them
  at that level. Default is `TRUE`. Setting `simultaneous = FALSE` makes
  it possible to compute both kinds of intervals in the same way,
  differing only in whether the level of the intervals is calibrated.

## Value

A matrix with one row per estimate and two columns, `conf.low` and
`conf.high`, containing the bounds of the confidence intervals. The rows
are named using the names of `estimate`, or, if it has none, the column
names of `draws` or `vcov`. The matrix has the following attributes:

- conf_level:

  The simultaneous confidence level requested.

- pointwise_level:

  The confidence level of each interval on its own, which is the same as
  `conf_level` when `simultaneous = FALSE`.

- crit:

  With `method = "wald"`, the critical value by which the standard
  errors are multiplied.

## Details

Simultaneous confidence intervals ensure all estimates, not just a given
individual one, are contained within their confidence intervals at the
given confidence level. These are wider than pointwise intervals to
reflect that they are covering multiple estimates, which otherwise would
decrease the true coverage rate from that specified. `simultaneous_ci()`
computes the "sup-t" simultaneous confidence intervals, which are the
narrowest intervals in the class of intervals that widen each pointwise
interval by the same factor and that jointly cover all the estimates at
the desired rate (Montiel Olea & Plagborg-Møller, 2019). Unlike
Bonferroni-adjusted intervals, which are also in this class, they
account for the correlation between the estimates, so highly correlated
estimates (e.g., estimates at nearby points along a curve) yield
intervals much narrower than the Bonferroni intervals and only slightly
wider than the pointwise intervals. See Zivich et al. (2026) for an
introduction.

### Wald intervals

With `method = "wald"`, the intervals are \\\hat{\theta}\_j \pm c
\hat{\sigma}\_j\\, where \\\hat{\theta}\_j\\ is the estimate,
\\\hat{\sigma}\_j\\ is its standard error (the square root of the
corresponding diagonal entry of `vcov`), and \\c\\ is the critical
value. For the simultaneous intervals, \\c\\ is the `conf_level`
quantile of \\\max_j \|T_j\|\\, where \\T\\ has a multivariate t
distribution with `df` degrees of freedom (or a multivariate normal
distribution when `df = Inf`) and the correlation matrix of the
estimates; this is the plug-in sup-t band of Montiel Olea and
Plagborg-Møller (2019, Algorithm 1). For the pointwise intervals, \\c\\
is the usual t or standard normal quantile.

The critical value is computed from a factor of the correlation matrix,
which can be singular, by integrating over the length of the
multivariate t vector analytically and averaging over its direction.
When the correlation matrix has rank 2 (e.g., with two estimates that
are not perfectly correlated, or with any number of estimates that are
linear in two coefficients), the average is computed exactly by
numerical integration. Otherwise, it is computed by simulating
directions, with enough of them that the Monte Carlo standard error of
the critical value is at most about .001. Quasi-random directions are
used when a few eigenvalues of the correlation matrix account for most
of their sum, as is typical for a few estimates, for highly correlated
estimates, and for estimates along a curve; this makes the error smaller
than the stated one (typically below .0002 for three estimates) or the
computation faster. The simulation uses random numbers, so the critical
value can differ slightly between calls; use
[`set.seed()`](https://rdrr.io/r/base/Random.html) for reproducible
results.

### Percentile intervals

With `method = "perc"`, the intervals are the equal-tailed percentile
intervals \\\[Q_j(\zeta), Q_j(1-\zeta)\]\\, where \\Q_j(p)\\ is the
\\p\\ quantile of the draws of the \\j\\th estimate. For the pointwise
intervals, \\\zeta = \alpha/2\\, where \\\alpha\\ is 1 minus
`conf_level`. For the simultaneous intervals, \\\zeta\\ is the largest
tail probability for which the intervals jointly contain a proportion
`conf_level` of the draws, as described by Montiel Olea and
Plagborg-Møller (2019, Algorithm 2). With posterior draws, this yields a
band with simultaneous posterior credibility equal to `conf_level`; with
bootstrap draws, it yields a bootstrap sup-t band that is asymptotically
equivalent to the Wald one. Rather than being searched for by bisection,
\\\zeta\\ is computed exactly from the ranks of the draws, so the band
contains at least the desired proportion of the draws (with the draws
that determine it on its edges) and no random numbers are used.
\\\zeta\\ is never larger than \\\alpha/2\\, so the simultaneous
intervals are never narrower than the pointwise ones.

### Estimates with no variance

Estimates with no variance (e.g., a contrast between a point on a curve
and itself) cannot contribute to the coverage of the band and are
excluded from the computation of the critical value or tail probability;
their intervals contain only the estimate itself (with
`method = "perc"`, only the value of the draws). An estimate is
considered to have no variance when its standard error is at most
`sqrt(.Machine$double.eps)` (about `1.5e-8`) times the largest standard
error or, with `method = "perc"`, when the range of its draws is at most
`sqrt(.Machine$double.eps)` times the largest range among the columns of
`draws`. Because these criteria compare the estimates to each other,
estimates on very different scales (e.g., a cost in dollars and a risk
difference) are all included unless their standard errors or ranges
differ by a factor of about \\10^8\\, in which case the estimates should
be rescaled. When only one estimate varies, the simultaneous and
pointwise intervals are the same; in particular, a percentile interval
for a single estimate is the usual one and is not calibrated to contain
a given proportion of the draws.

To compute the p-values that correspond to these intervals, use
[`simultaneous_p_value()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_p_value.md).
To compute intervals in another way (e.g., using a different quantile
function) at a calibrated level, use
[`calibrate_level()`](https://ngreifer.github.io/simultaneous/reference/calibrate_level.md).

## References

Montiel Olea, J. L., & Plagborg-Møller, M. (2019). Simultaneous
confidence bands: Theory, implementation, and an application to SVARs.
*Journal of Applied Econometrics*, 34(1), 1–17.
[doi:10.1002/jae.2656](https://doi.org/10.1002/jae.2656)

Zivich, P. N., Cole, S. R., Greifer, N., Montoya, L. M., Kosorok, M. R.,
& Edwards, J. K. (2026). Confidence regions for multiple outcomes,
effect modifiers, and other multiple comparisons. *American Journal of
Epidemiology*, 195(11), 2768–2774.
[doi:10.1093/aje/kwag174](https://doi.org/10.1093/aje/kwag174)

## See also

- [`simultaneous_p_value()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_p_value.md)
  for the p-values that invert these intervals

- [`calibrate_level()`](https://ngreifer.github.io/simultaneous/reference/calibrate_level.md)
  for the pointwise level that yields simultaneous coverage, for use
  with other interval functions

- [multcomp](https://CRAN.R-project.org/package=multcomp) for
  simultaneous inference on linear combinations of model coefficients,
  including step-down procedures

## Examples

``` r
# Predicted fuel efficiency along a grid of car weights
fit <- lm(mpg ~ poly(wt, 3) + hp, data = mtcars)

nd <- data.frame(wt = seq(1.5, 5.5, by = .25),
                 hp = mean(mtcars$hp))
X <- model.matrix(delete.response(terms(fit)), data = nd)

est <- drop(X %*% coef(fit))
V <- X %*% vcov(fit) %*% t(X) # singular: rank 5

# Simultaneous and pointwise Wald intervals
set.seed(123)
simultaneous_ci(est, vcov = V, df = df.residual(fit))
#>     conf.low conf.high
#> 1  25.724633  35.27168
#> 2  24.723257  31.29426
#> 3  23.112786  28.58585
#> 4  21.381828  26.59801
#> 5  19.945935  24.85541
#> 6  18.912506  23.19082
#> 7  18.183441  21.64255
#> 8  17.486973  20.42256
#> 9  16.491472  19.80266
#> 10 15.247300  19.67270
#> 11 14.011274  19.71604
#> 12 12.940133  19.71615
#> 13 12.109004  19.53809
#> 14 11.524239  19.11569
#> 15 11.063191  18.51181
#> 16 10.318827  18.07367
#> 17  8.587321  18.44528
#> attr(,"conf_level")
#> [1] 0.95
#> attr(,"pointwise_level")
#> [1] 0.9920783
#> attr(,"crit")
#> [1] 2.867935

simultaneous_ci(est, vcov = V, df = df.residual(fit),
                simultaneous = FALSE)
#>     conf.low conf.high
#> 1  27.082996  33.91332
#> 2  25.658186  30.35933
#> 3  23.891498  27.80713
#> 4  22.123991  25.85585
#> 5  20.644459  24.15688
#> 6  19.521229  22.58210
#> 7  18.675606  21.15039
#> 8  17.904651  20.00488
#> 9  16.962592  19.33154
#> 10 15.876950  19.04305
#> 11 14.822954  18.90436
#> 12 13.904231  18.75205
#> 13 13.166021  18.48107
#> 14 12.604358  18.03558
#> 15 12.122988  17.45202
#> 16 11.422193  16.97030
#> 17  9.989921  17.04268
#> attr(,"conf_level")
#> [1] 0.95
#> attr(,"pointwise_level")
#> [1] 0.95
#> attr(,"crit")
#> [1] 2.051831

# Percentile intervals from quasi-Bayesian draws
# of the coefficients
B <- matrix(rnorm(4000 * ncol(X)), ncol = ncol(X)) %*%
  chol(vcov(fit))
B <- B + rep(coef(fit), each = nrow(B))

draws <- B %*% t(X)

simultaneous_ci(est, draws = draws)
#>     conf.low conf.high
#> 1  26.241570  35.01012
#> 2  24.994221  31.06186
#> 3  23.103237  28.40342
#> 4  21.514534  26.53685
#> 5  20.149242  24.84355
#> 6  19.065850  23.13086
#> 7  18.311789  21.57505
#> 8  17.548954  20.34427
#> 9  16.587267  19.72596
#> 10 15.356705  19.49165
#> 11 14.155426  19.48620
#> 12 13.160463  19.52010
#> 13 12.317502  19.33534
#> 14 11.736284  18.89417
#> 15 11.178125  18.21931
#> 16 10.713414  17.76035
#> 17  8.837575  17.95824
#> attr(,"conf_level")
#> [1] 0.95
#> attr(,"pointwise_level")
#> [1] 0.9929982
```
