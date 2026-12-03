#' Compute simultaneous p-values
#'
#' @description
#' `simultaneous_p_value()` computes sup-t simultaneous p-values for tests of whether each parameter in a vector is equal to a null value. Each p-value is the complement of the smallest confidence level at which the simultaneous confidence interval for that parameter computed by [simultaneous_ci()] contains the null value.
#'
#' @inheritParams simultaneous_ci
#' @param null `numeric`; the null value of each parameter, either a single value used for all parameters or one value per parameter. `NA` values yield `NA` p-values. Default is 0.
#' @param simultaneous `logical`; whether to compute simultaneous p-values (`TRUE`) or pointwise p-values (`FALSE`), which invert the corresponding pointwise intervals. Default is `TRUE`.
#'
#' @returns
#' A numeric vector of p-values, one per estimate, named using the names of `estimate`, or, if it has none, the column names of `draws` or `vcov`. Estimates with no variance (see [simultaneous_ci()]) and those whose null value is `NA` have `NA` p-values.
#'
#' @details
#' Simultaneous hypothesis tests are performed by inverting the simultaneous confidence intervals: the null value for a given parameter lies outside its simultaneous confidence interval at level \eqn{1 - \alpha} when its simultaneous p-value is less than \eqn{\alpha} and inside it when its p-value is greater than \eqn{\alpha}; when the two are equal, the null value is on an endpoint of the interval or just outside it. Rejecting each null hypothesis whose simultaneous p-value is at most \eqn{\alpha} therefore controls the probability of rejecting any true null hypothesis (i.e., the familywise error rate) at \eqn{\alpha}. The p-values depend on how many and which estimates are included, just as the widths of the intervals do. Simultaneous p-values are never smaller than the corresponding pointwise p-values and never larger than their Bonferroni-adjusted versions.
#'
#' ## Wald p-values
#'
#' With `method = "wald"`, the simultaneous p-value for parameter \eqn{j} is \eqn{P(\max_i |T_i| \ge |t_j|)}{P(max_i |T_i| >= |t_j|)}, where \eqn{t_j = (\hat{\theta}_j - \theta_{0j}) / \hat{\sigma}_j}{t_j = (theta_j - theta_0j) / sigma_j} is the test statistic and \eqn{T} has a multivariate t distribution with `df` degrees of freedom (or a multivariate normal distribution when `df = Inf`) and the correlation matrix of the estimates. These are the single-step adjusted p-values described by Hothorn, Bretz, and Westfall (2008). When the correlation matrix has rank 2, the p-values are computed exactly by numerical integration. Otherwise, they are computed by the same simulation used for the critical value in [simultaneous_ci()], with enough directions that the Monte Carlo standard error of each p-value is at most the larger of .0001 and .5% of the p-value. With ranks up to 12, for which the simulation is accurate for estimates far from their null values, the standard error is also at most 5% of the p-value, so that small p-values are accurate in relative terms; a p-value for which this fails by a factor of 2 is replaced by its Bonferroni bound (i.e., the pointwise p-value multiplied by the number of estimates). With higher ranks, the simulation is less accurate for estimates far from their null values, so the Bonferroni bound is used whenever it is within .0001 of the pointwise p-value. The simulation uses random numbers, so the p-values can differ slightly between calls; use [set.seed()] for reproducible results. For the same reason, the correspondence between the p-values and the intervals holds only up to Monte Carlo error.
#'
#' ## Percentile p-values
#'
#' With `method = "perc"`, the pointwise p-value for parameter \eqn{j} is \eqn{2\zeta_{0j}}{2 * zeta_0j}, where \eqn{\zeta_{0j}}{zeta_0j} is the largest tail probability at which the equal-tailed percentile interval \eqn{[Q_j(\zeta), Q_j(1-\zeta)]} contains the null value, found by inverting the quantile function directly. The simultaneous p-value is the value of \eqn{\alpha} above which the simultaneous interval computed by [simultaneous_ci()] at level \eqn{1 - \alpha} (with the same `quantile_type`) excludes the null value and below which it contains it, which is computed exactly from the ranks of the draws. The correspondence between the p-values and the intervals is therefore exact, and no random numbers are used. When the null value is outside the range of the draws, the p-value is 0.
#'
#' To convert pointwise p-values computed another way into simultaneous p-values, use [calibrate_p_value()].
#'
#' @seealso
#' * [simultaneous_ci()] for the simultaneous confidence intervals these p-values invert
#' * [calibrate_p_value()] for converting pointwise p-values into simultaneous p-values
#'
#' @references
#' Hothorn, T., Bretz, F., & Westfall, P. (2008). Simultaneous inference in general parametric models. *Biometrical Journal*, 50(3), 346–363. \doi{10.1002/bimj.200810425}
#'
#' Montiel Olea, J. L., & Plagborg-Møller, M. (2019). Simultaneous confidence bands: Theory, implementation, and an application to SVARs. *Journal of Applied Econometrics*, 34(1), 1–17. \doi{10.1002/jae.2656}
#'
#' @examples
#' # Coefficients on several predictors of fuel efficiency
#' fit <- lm(mpg ~ wt + hp + qsec + am + gear, data = mtcars)
#'
#' est <- coef(fit)[-1]
#' V <- vcov(fit)[-1, -1]
#'
#' # Pointwise p-values, as in summary(fit)
#' simultaneous_p_value(est, vcov = V, df = df.residual(fit),
#'                      simultaneous = FALSE)
#'
#' # Simultaneous p-values
#' set.seed(123)
#' simultaneous_p_value(est, vcov = V, df = df.residual(fit))
#'
#' # Percentile p-values from quasi-Bayesian draws
#' draws <- matrix(rnorm(5000 * length(est)), ncol = length(est)) %*%
#'   chol(V)
#' draws <- draws + rep(est, each = nrow(draws))
#'
#' (p <- simultaneous_p_value(est, draws = draws))
#'
#' # The simultaneous 90% intervals exclude 0 exactly
#' # for the estimates with p-values at most .1
#' ci <- simultaneous_ci(est, draws = draws, conf_level = .9)
#'
#' stopifnot(all((p <= .1) == (ci[, "conf.low"] > 0 | ci[, "conf.high"] < 0)))
#'
#' @export
simultaneous_p_value <- function(estimate = NULL, vcov = NULL, draws = NULL,
                                 null = 0, method = NULL, df = Inf,
                                 quantile_type = 7, simultaneous = TRUE) {
  spec <- .make_spec(estimate, vcov, draws,
                     method = method, df = df,
                     quantile_type = quantile_type,
                     need_estimate = TRUE)

  null <- .process_null(null, spec$k)
  arg::arg_flag(simultaneous)

  p <- {
    if (spec$method == "wald") .wald_p_value(spec, null, simultaneous)
    else .perc_p_value(spec, null, simultaneous)
  }

  names(p) <- spec$names

  p
}
