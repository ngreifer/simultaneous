#' Calibrate pointwise inference to be simultaneous
#'
#' @description
#' `calibrate_level()` computes the confidence level at which pointwise confidence intervals jointly contain all the parameters at a desired simultaneous confidence level. `calibrate_p_value()` converts pointwise p-values into simultaneous p-values.
#'
#' @inheritParams simultaneous_ci
#' @param p `numeric`; a vector of pointwise two-sided p-values, one per estimate (i.e., one per column of `draws` or row of `vcov`). These should be the p-values that invert the pointwise intervals that [calibrate_level()] calibrates: with `method = "wald"`, those computed from the t distribution with `df` degrees of freedom (or the standard normal distribution when `df = Inf`), and with `method = "perc"`, those equal to twice the largest tail probability at which the equal-tailed percentile interval contains the null value. `NA` values yield `NA` p-values.
#'
#' @returns
#' For `calibrate_level()`, a single number containing the pointwise confidence level. With `method = "wald"`, it has an attribute `crit` containing the corresponding critical value, the same one used by [simultaneous_ci()].
#'
#' For `calibrate_p_value()`, a numeric vector of simultaneous p-values, named using the names of `p`, or, if it has none, the column names of `draws` or `vcov`. The p-values for estimates with no variance (see [simultaneous_ci()]) are returned unchanged.
#'
#' @details
#' The sup-t simultaneous confidence intervals computed by [simultaneous_ci()] are pointwise intervals at a calibrated confidence level, so other functions that compute pointwise intervals (e.g., using a different quantile function than [stats::quantile()]) can produce the same simultaneous intervals when supplied with that level. `calibrate_level()` returns this level. With `method = "wald"`, it is \eqn{1 - 2P(T > c)}{1 - 2 P(T > c)}, where \eqn{c} is the sup-t critical value and \eqn{T} has a t distribution with `df` degrees of freedom (rounded down when above 1, as for the critical value) or a standard normal distribution; Wald intervals computed at this level are the simultaneous ones. With `method = "perc"`, it is \eqn{1 - 2\zeta}{1 - 2 zeta}, where \eqn{\zeta} is the calibrated tail probability; equal-tailed percentile intervals computed at this level using [stats::quantile()] with `type = quantile_type` are the simultaneous ones, and the level is increased by a negligible amount (on the order of `1e-15`) so that the endpoints recomputed from it cannot land a rounding error inside the draws that determine them.
#'
#' ## Other quantile functions
#'
#' With `method = "perc"`, the calibration depends on the quantile function only through the probabilities at which it equals each order statistic of the draws, not on how it interpolates between them. A draw is above the lower endpoint of an interval exactly when the tail probability is at most the probability at which the quantile function reaches that draw, and at the calibrated level, every endpoint is itself an order statistic. For the types allowed in `quantile_type`, the \eqn{k}th of \eqn{R} order statistics is reached at a probability that depends only on \eqn{k} and \eqn{R}: \eqn{k/(R+1)} for type 6 and \eqn{(k-1)/(R-1)}{(k - 1)/(R - 1)} for type 7, for example (see [stats::quantile()] for the others). As a result, any increasing quantile function that equals the order statistics at the same probabilities as one of these types can be used with `calibrate_level()`, with `quantile_type` set to that type, and the intervals it computes at the calibrated level will be exactly the simultaneous ones, however it interpolates between the order statistics. For example, the interpolation on the standard normal scale that \CRANpkg{boot} and \CRANpkg{fwb} use for percentile intervals reaches the \eqn{k}th order statistic at \eqn{k/(R+1)}, so `quantile_type = 6` should be used with it.
#'
#' The same is true of `calibrate_p_value()`: the pointwise p-values can invert intervals computed by any such quantile function. The simultaneous p-value depends on the pointwise one only through which two adjacent draws the null value falls between, except that it is never smaller than the pointwise p-value, so each simultaneous p-value is the one that inverts the simultaneous intervals computed by the same quantile function.
#'
#' Quantile functions that do not equal the order statistics at any of these sets of probabilities, such as the Harrell-Davis estimator (a weighted average of all the order statistics), cannot be calibrated this way; intervals computed with them at the calibrated level will generally not contain the desired proportion of the draws.
#'
#' `calibrate_p_value()` converts each pointwise p-value into the simultaneous p-value for the same test. With `method = "wald"`, the pointwise p-value is converted into the absolute value of a test statistic using the t distribution with `df` degrees of freedom (or the standard normal distribution), and the simultaneous p-value is computed from it as described in [simultaneous_p_value()]. With `method = "perc"`, the simultaneous p-value is one minus the proportion of draws that lie strictly inside the band formed by the pointwise intervals at level \eqn{1 - p}, or the pointwise p-value \eqn{p} if that is larger. In both cases, the result is the same as that of `simultaneous_p_value()` when the pointwise p-values are those it computes with `simultaneous = FALSE` (up to Monte Carlo error with `method = "wald"`). The one exception is a null value equal to the smallest or largest draw when its pointwise p-value is 0, which can happen with `quantile_type = 7` (at either end) and `quantile_type = 4` (at the largest draw). Such a p-value cannot be distinguished from that of a null value outside the range of the draws, so `calibrate_p_value()` returns a simultaneous p-value of 0, whereas `simultaneous_p_value()`, which has the null value itself, returns a small positive p-value.
#'
#' When only one estimate varies, the pointwise and simultaneous levels and p-values are the same.
#'
#' @seealso
#' * [simultaneous_ci()] and [simultaneous_p_value()] for computing simultaneous intervals and p-values directly
#' * [stats::quantile()] for the definitions of the sample quantiles
#'
#' @references
#' Montiel Olea, J. L., & Plagborg-Møller, M. (2019). Simultaneous confidence bands: Theory, implementation, and an application to SVARs. *Journal of Applied Econometrics*, 34(1), 1–17. \doi{10.1002/jae.2656}
#'
#' @examples
#' # Bootstrap the coefficients of a regression model
#' set.seed(123)
#' boot_coefs <- t(replicate(1000, {
#'   i <- sample.int(nrow(mtcars), replace = TRUE)
#'   coef(lm(mpg ~ wt + hp + qsec, data = mtcars[i, ]))
#' }))
#'
#' # The pointwise level that yields 95% simultaneous coverage
#' (level <- calibrate_level(.95, draws = boot_coefs))
#'
#' # Percentile intervals at that level are the simultaneous ones
#' probs <- c((1 - level) / 2, (1 + level) / 2)
#' t(apply(boot_coefs, 2, quantile, probs = probs))
#'
#' simultaneous_ci(draws = boot_coefs)
#'
#' # Converting pointwise p-values into simultaneous ones
#' (p <- simultaneous_p_value(draws = boot_coefs,
#'                            simultaneous = FALSE))
#'
#' calibrate_p_value(p, draws = boot_coefs)
#'
#' @export
calibrate_level <- function(conf_level = .95, vcov = NULL, draws = NULL,
                            method = NULL, df = Inf, quantile_type = 7) {
  spec <- .make_spec(vcov = vcov, draws = draws,
                     method = method, df = df,
                     quantile_type = quantile_type)

  conf_level <- .process_conf_level(conf_level)

  if (spec$method == "wald") {
    out <- .wald_crit(spec, conf_level, simultaneous = TRUE)

    level <- out$pointwise_level
    attr(level, "crit") <- out$crit

    return(level)
  }

  perc <- spec$perc
  num <- .calibrated_num(perc, conf_level)

  if (num >= perc$coefs[["a"]] * (1 - conf_level) / 2) {
    return(conf_level)
  }

  # When the calibration binds, a draw sits on each endpoint. A caller that
  # recomputes the tail probability as (1 - level) / 2 loses about an ulp of
  # it, enough to move the quantile's position below a whole number and the
  # endpoint a hair inside that draw, leaving the band one draw short. Widening
  # the level by a few ulps puts the position on the right side and moves each
  # endpoint outward by about 8 * a * eps of the gap between adjacent order
  # statistics (about 2e-12 for 1000 draws).
  level <- 1 - 2 * num / perc$coefs[["a"]]

  min(level + 16 * .Machine$double.eps, 1)
}

#' @rdname calibrate_level
#' @export
calibrate_p_value <- function(p, vcov = NULL, draws = NULL,
                              method = NULL, df = Inf, quantile_type = 7) {
  spec <- .make_spec(vcov = vcov, draws = draws,
                     method = method, df = df,
                     quantile_type = quantile_type)

  nms <- names(p) %or% spec$names

  p <- .process_p(p, spec$k)

  ok <- .varies(spec) & !is.na(p)

  if (spec$method == "wald") {
    if (!is_null(spec$wald$L) && any(ok)) {
      z <- .q_t(p[ok] / 2, spec$df, lower.tail = FALSE)

      p[ok] <- .sup_t_p(z, spec$wald, spec$df)
    }
  }
  else if (!is_null(spec$perc$nums)) {
    # A pointwise p-value of 0 is taken to mean the null value is outside the
    # draws, in which case every band excludes it (see Details for the
    # exception)
    ok <- ok & p > 0

    if (any(ok)) {
      perc <- spec$perc

      # Recomputing a zeta from p loses an ulp or two, enough to fall just
      # below a draw's number when the null value equals a draw and miss the
      # draws tied with it, so it is snapped to the draws' numbers as they are
      num0 <- (perc$coefs[["a"]] * p[ok] / 2) |>
        .snap_num()

      p[ok] <- pmax(p[ok], findInterval(num0, perc$nums) / perc$R)
    }
  }

  names(p) <- nms

  p
}
