# Calibrate pointwise inference to be simultaneous

`calibrate_level()` computes the confidence level at which pointwise
confidence intervals jointly contain all the parameters at a desired
simultaneous confidence level. `calibrate_p_value()` converts pointwise
p-values into simultaneous p-values.

## Usage

``` r
calibrate_level(
  conf_level = 0.95,
  vcov = NULL,
  draws = NULL,
  method = NULL,
  df = Inf,
  quantile_type = 7
)

calibrate_p_value(
  p,
  vcov = NULL,
  draws = NULL,
  method = NULL,
  df = Inf,
  quantile_type = 7
)
```

## Arguments

- conf_level:

  `numeric`; the desired simultaneous confidence level. Default is .95.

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
  normal distribution. Non-integer degrees of freedom above 1 are
  rounded down for simultaneous inference, which is conservative.
  Ignored with `method = "perc"`.

- quantile_type:

  the type of sample quantile used to compute percentile intervals with
  `method = "perc"`, passed to the `type` argument of
  [`stats::quantile()`](https://rdrr.io/r/stats/quantile.html).
  Allowable options include the integers from 4 to 9, which correspond
  to the continuous sample quantiles described in
  [`stats::quantile()`](https://rdrr.io/r/stats/quantile.html). Default
  is 7, the default of
  [`quantile()`](https://rdrr.io/r/stats/quantile.html). Ignored with
  `method = "wald"`. See `calibrate_level()` for using other quantile
  functions, which require only that the quantile function equal the
  order statistics of the draws at the same probabilities as one of
  these types.

- p:

  `numeric`; a vector of pointwise two-sided p-values, one per estimate
  (i.e., one per column of `draws` or row of `vcov`). These should be
  the p-values that invert the pointwise intervals that
  `calibrate_level()` calibrates: with `method = "wald"`, those computed
  from the t distribution with `df` degrees of freedom (or the standard
  normal distribution when `df = Inf`), and with `method = "perc"`,
  those equal to twice the largest tail probability at which the
  equal-tailed percentile interval contains the null value. `NA` values
  yield `NA` p-values.

## Value

For `calibrate_level()`, a single number containing the pointwise
confidence level. With `method = "wald"`, it has an attribute `crit`
containing the corresponding critical value, the same one used by
[`simultaneous_ci()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_ci.md).

For `calibrate_p_value()`, a numeric vector of simultaneous p-values,
named using the names of `p`, or, if it has none, the column names of
`draws` or `vcov`. The p-values for estimates with no variance (see
[`simultaneous_ci()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_ci.md))
are returned unchanged.

## Details

The sup-t simultaneous confidence intervals computed by
[`simultaneous_ci()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_ci.md)
are pointwise intervals at a calibrated confidence level, so other
functions that compute pointwise intervals (e.g., using a different
quantile function than
[`stats::quantile()`](https://rdrr.io/r/stats/quantile.html)) can
produce the same simultaneous intervals when supplied with that level.
`calibrate_level()` returns this level. With `method = "wald"`, it is
\\1 - 2P(T \> c)\\, where \\c\\ is the sup-t critical value and \\T\\
has a t distribution with `df` degrees of freedom (rounded down when
above 1, as for the critical value) or a standard normal distribution;
Wald intervals computed at this level are the simultaneous ones. With
`method = "perc"`, it is \\1 - 2\zeta\\, where \\\zeta\\ is the
calibrated tail probability; equal-tailed percentile intervals computed
at this level using
[`stats::quantile()`](https://rdrr.io/r/stats/quantile.html) with
`type = quantile_type` are the simultaneous ones, and the level is
increased by a negligible amount (on the order of `1e-15`) so that the
endpoints recomputed from it cannot land a rounding error inside the
draws that determine them.

### Other quantile functions

With `method = "perc"`, the calibration depends on the quantile function
only through the probabilities at which it equals each order statistic
of the draws, not on how it interpolates between them. A draw is above
the lower endpoint of an interval exactly when the tail probability is
at most the probability at which the quantile function reaches that
draw, and at the calibrated level, every endpoint is itself an order
statistic. For the types allowed in `quantile_type`, the \\k\\th of
\\R\\ order statistics is reached at a probability that depends only on
\\k\\ and \\R\\: \\k/(R+1)\\ for type 6 and \\(k-1)/(R-1)\\ for type 7,
for example (see
[`stats::quantile()`](https://rdrr.io/r/stats/quantile.html) for the
others). As a result, any increasing quantile function that equals the
order statistics at the same probabilities as one of these types can be
used with `calibrate_level()`, with `quantile_type` set to that type,
and the intervals it computes at the calibrated level will be exactly
the simultaneous ones, however it interpolates between the order
statistics. For example, the interpolation on the standard normal scale
that [boot](https://CRAN.R-project.org/package=boot) and
[fwb](https://CRAN.R-project.org/package=fwb) use for percentile
intervals reaches the \\k\\th order statistic at \\k/(R+1)\\, so
`quantile_type = 6` should be used with it.

The same is true of `calibrate_p_value()`: the pointwise p-values can
invert intervals computed by any such quantile function. The
simultaneous p-value depends on the pointwise one only through which two
adjacent draws the null value falls between, except that it is never
smaller than the pointwise p-value, so each simultaneous p-value is the
one that inverts the simultaneous intervals computed by the same
quantile function.

Quantile functions that do not equal the order statistics at any of
these sets of probabilities, such as the Harrell-Davis estimator (a
weighted average of all the order statistics), cannot be calibrated this
way; intervals computed with them at the calibrated level will generally
not contain the desired proportion of the draws.

`calibrate_p_value()` converts each pointwise p-value into the
simultaneous p-value for the same test. With `method = "wald"`, the
pointwise p-value is converted into the absolute value of a test
statistic using the t distribution with `df` degrees of freedom (or the
standard normal distribution), and the simultaneous p-value is computed
from it as described in
[`simultaneous_p_value()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_p_value.md).
With `method = "perc"`, the simultaneous p-value is one minus the
proportion of draws that lie strictly inside the band formed by the
pointwise intervals at level \\1 - p\\, or the pointwise p-value \\p\\
if that is larger. In both cases, the result is the same as that of
[`simultaneous_p_value()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_p_value.md)
when the pointwise p-values are those it computes with
`simultaneous = FALSE` (up to Monte Carlo error with `method = "wald"`).
The one exception is a null value equal to the smallest or largest draw
when its pointwise p-value is 0, which can happen with
`quantile_type = 7` (at either end) and `quantile_type = 4` (at the
largest draw). Such a p-value cannot be distinguished from that of a
null value outside the range of the draws, so `calibrate_p_value()`
returns a simultaneous p-value of 0, whereas
[`simultaneous_p_value()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_p_value.md),
which has the null value itself, returns a small positive p-value.

When only one estimate varies, the pointwise and simultaneous levels and
p-values are the same.

## References

Montiel Olea, J. L., & Plagborg-Møller, M. (2019). Simultaneous
confidence bands: Theory, implementation, and an application to SVARs.
*Journal of Applied Econometrics*, 34(1), 1–17.
[doi:10.1002/jae.2656](https://doi.org/10.1002/jae.2656)

## See also

- [`simultaneous_ci()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_ci.md)
  and
  [`simultaneous_p_value()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_p_value.md)
  for computing simultaneous intervals and p-values directly

- [`stats::quantile()`](https://rdrr.io/r/stats/quantile.html) for the
  definitions of the sample quantiles

## Examples

``` r
# Bootstrap the coefficients of a regression model
set.seed(123)
boot_coefs <- t(replicate(1000, {
  i <- sample.int(nrow(mtcars), replace = TRUE)
  coef(lm(mpg ~ wt + hp + qsec, data = mtcars[i, ]))
}))

# The pointwise level that yields 95% simultaneous coverage
(level <- calibrate_level(.95, draws = boot_coefs))
#> [1] 0.977978

# Percentile intervals at that level are the simultaneous ones
probs <- c((1 - level) / 2, (1 + level) / 2)
t(apply(boot_coefs, 2, quantile, probs = probs))
#>               1.101101%    98.8989%
#> (Intercept)  1.18598516 44.52665676
#> wt          -6.74438799 -2.38872424
#> hp          -0.05053496  0.01646311
#> qsec        -0.48091108  2.04758397

simultaneous_ci(draws = boot_coefs)
#>                conf.low   conf.high
#> (Intercept)  1.18598516 44.52665676
#> wt          -6.74438799 -2.38872424
#> hp          -0.05053496  0.01646311
#> qsec        -0.48091108  2.04758397
#> attr(,"conf_level")
#> [1] 0.95
#> attr(,"pointwise_level")
#> [1] 0.977978

# Converting pointwise p-values into simultaneous ones
(p <- simultaneous_p_value(draws = boot_coefs,
                           simultaneous = FALSE))
#> (Intercept)          wt          hp        qsec 
#>  0.01879727  0.00000000  0.15036155  0.17551581 

calibrate_p_value(p, draws = boot_coefs)
#> (Intercept)          wt          hp        qsec 
#>       0.044       0.000       0.283       0.322 
```
