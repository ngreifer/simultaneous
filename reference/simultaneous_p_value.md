# Compute simultaneous p-values

`simultaneous_p_value()` computes sup-t simultaneous p-values for tests
of whether each parameter in a vector is equal to a null value. Each
p-value is the complement of the smallest confidence level at which the
simultaneous confidence interval for that parameter computed by
[`simultaneous_ci()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_ci.md)
contains the null value.

## Usage

``` r
simultaneous_p_value(
  estimate = NULL,
  vcov = NULL,
  draws = NULL,
  null = 0,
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

- null:

  `numeric`; the null value of each parameter, either a single value
  used for all parameters or one value per parameter. `NA` values yield
  `NA` p-values. Default is 0.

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

  `logical`; whether to compute simultaneous p-values (`TRUE`) or
  pointwise p-values (`FALSE`), which invert the corresponding pointwise
  intervals. Default is `TRUE`.

## Value

A numeric vector of p-values, one per estimate, named using the names of
`estimate`, or, if it has none, the column names of `draws` or `vcov`.
Estimates with no variance (see
[`simultaneous_ci()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_ci.md))
and those whose null value is `NA` have `NA` p-values.

## Details

Simultaneous hypothesis tests are performed by inverting the
simultaneous confidence intervals: the null value for a given parameter
lies outside its simultaneous confidence interval at level \\1 -
\alpha\\ when its simultaneous p-value is less than \\\alpha\\ and
inside it when its p-value is greater than \\\alpha\\; when the two are
equal, the null value is on an endpoint of the interval or just outside
it. Rejecting each null hypothesis whose simultaneous p-value is at most
\\\alpha\\ therefore controls the probability of rejecting any true null
hypothesis (i.e., the familywise error rate) at \\\alpha\\. The p-values
depend on how many and which estimates are included, just as the widths
of the intervals do. Simultaneous p-values are never smaller than the
corresponding pointwise p-values and never larger than their
Bonferroni-adjusted versions.

### Wald p-values

With `method = "wald"`, the simultaneous p-value for parameter \\j\\ is
\\P(\max_i \|T_i\| \ge \|t_j\|)\\, where \\t_j = (\hat{\theta}\_j -
\theta\_{0j}) / \hat{\sigma}\_j\\ is the test statistic and \\T\\ has a
multivariate t distribution with `df` degrees of freedom (or a
multivariate normal distribution when `df = Inf`) and the correlation
matrix of the estimates. These are the single-step adjusted p-values
described by Hothorn, Bretz, and Westfall (2008). When the correlation
matrix has rank 2, the p-values are computed exactly by numerical
integration. Otherwise, they are computed by the same simulation used
for the critical value in
[`simultaneous_ci()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_ci.md),
with enough directions that the Monte Carlo standard error of each
p-value is at most the larger of .0001 and .5% of the p-value. With
ranks up to 12, for which the simulation is accurate for estimates far
from their null values, the standard error is also at most 5% of the
p-value, so that small p-values are accurate in relative terms; a
p-value for which this fails by a factor of 2 is replaced by its
Bonferroni bound (i.e., the pointwise p-value multiplied by the number
of estimates). With higher ranks, the simulation is less accurate for
estimates far from their null values, so the Bonferroni bound is used
whenever it is within .0001 of the pointwise p-value. The simulation
uses random numbers, so the p-values can differ slightly between calls;
use [`set.seed()`](https://rdrr.io/r/base/Random.html) for reproducible
results. For the same reason, the correspondence between the p-values
and the intervals holds only up to Monte Carlo error.

### Percentile p-values

With `method = "perc"`, the pointwise p-value for parameter \\j\\ is
\\2\zeta\_{0j}\\, where \\\zeta\_{0j}\\ is the largest tail probability
at which the equal-tailed percentile interval \\\[Q_j(\zeta),
Q_j(1-\zeta)\]\\ contains the null value, found by inverting the
quantile function directly. The simultaneous p-value is the value of
\\\alpha\\ above which the simultaneous interval computed by
[`simultaneous_ci()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_ci.md)
at level \\1 - \alpha\\ (with the same `quantile_type`) excludes the
null value and below which it contains it, which is computed exactly
from the ranks of the draws. The correspondence between the p-values and
the intervals is therefore exact, and no random numbers are used. When
the null value is outside the range of the draws, the p-value is 0.

To convert pointwise p-values computed another way into simultaneous
p-values, use
[`calibrate_p_value()`](https://ngreifer.github.io/simultaneous/reference/calibrate_level.md).

## References

Hothorn, T., Bretz, F., & Westfall, P. (2008). Simultaneous inference in
general parametric models. *Biometrical Journal*, 50(3), 346–363.
[doi:10.1002/bimj.200810425](https://doi.org/10.1002/bimj.200810425)

Montiel Olea, J. L., & Plagborg-Møller, M. (2019). Simultaneous
confidence bands: Theory, implementation, and an application to SVARs.
*Journal of Applied Econometrics*, 34(1), 1–17.
[doi:10.1002/jae.2656](https://doi.org/10.1002/jae.2656)

## See also

- [`simultaneous_ci()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_ci.md)
  for the simultaneous confidence intervals these p-values invert

- [`calibrate_p_value()`](https://ngreifer.github.io/simultaneous/reference/calibrate_level.md)
  for converting pointwise p-values into simultaneous p-values

## Examples

``` r
# Coefficients on several predictors of fuel efficiency
fit <- lm(mpg ~ wt + hp + qsec + am + gear, data = mtcars)

est <- coef(fit)[-1]
V <- vcov(fit)[-1, -1]

# Pointwise p-values, as in summary(fit)
simultaneous_p_value(est, vcov = V, df = df.residual(fit),
                     simultaneous = FALSE)
#>          wt          hp        qsec          am        gear 
#> 0.002048918 0.230593921 0.087074588 0.135644200 0.868809914 

# Simultaneous p-values
set.seed(123)
simultaneous_p_value(est, vcov = V, df = df.residual(fit))
#>          wt          hp        qsec          am        gear 
#> 0.008854219 0.612961001 0.289779308 0.415551400 0.999796406 

# Percentile p-values from quasi-Bayesian draws
draws <- matrix(rnorm(5000 * length(est)), ncol = length(est)) %*%
  chol(V)
draws <- draws + rep(est, each = nrow(draws))

(p <- simultaneous_p_value(est, draws = draws))
#>     wt     hp   qsec     am   gear 
#> 0.0020 0.6162 0.2718 0.4254 0.9992 

# The simultaneous 90% intervals exclude 0 exactly
# for the estimates with p-values at most .1
ci <- simultaneous_ci(est, draws = draws, conf_level = .9)

stopifnot(all((p <= .1) == (ci[, "conf.low"] > 0 | ci[, "conf.high"] < 0)))
```
