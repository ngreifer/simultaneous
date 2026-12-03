test_that("quantile() at the calibrated level reproduces the percentile band", {
  skip_if_not_installed("patrick")

  cs <- curve_setup()

  set.seed(1234)
  draws <- rmvn(2000, cs$est, cs$V)

  patrick::with_parameters_test_that("type = {type}", {
    level <- calibrate_level(.95, draws = draws, quantile_type = type)

    q <- t(apply(draws, 2L, quantile, type = type,
                 probs = c((1 - level) / 2, (1 + level) / 2)))

    ci <- simultaneous_ci(draws = draws, quantile_type = type)

    expect_equal(unname(q), unname(ci[, 1:2]), tolerance = 1e-10)
    expect_equal(level, attr(ci, "pointwise_level"), tolerance = 1e-12)

    # The intervals from quantile() contain every draw the band does
    expect_gte(n_inside(draws, q), ceiling(.95 * nrow(draws)))
  }, type = 4:9)
})

test_that("the calibrated Wald level corresponds to the critical value", {
  cs <- curve_setup()

  set.seed(1234)
  level <- calibrate_level(.9, vcov = cs$V, df = cs$df)

  set.seed(1234)
  ci <- simultaneous_ci(cs$est, cs$V, df = cs$df, conf_level = .9)

  expect_equal(attr(level, "crit"), attr(ci, "crit"))
  expect_equal(as.numeric(level), attr(ci, "pointwise_level"))
  expect_equal(qt((1 + as.numeric(level)) / 2, cs$df), attr(ci, "crit"))
})

test_that("calibrated percentile p-values match simultaneous_p_value()", {
  skip_if_not_installed("patrick")

  cs <- curve_setup()

  set.seed(1234)
  draws <- rmvn(999, cs$est, cs$V)
  null <- cs$est + rnorm(20, sd = sqrt(diag(cs$V)))

  patrick::with_parameters_test_that("type = {type}", {
    p0 <- simultaneous_p_value(draws = draws, null = null,
                               quantile_type = type, simultaneous = FALSE)
    p <- simultaneous_p_value(draws = draws, null = null,
                              quantile_type = type)

    expect_equal(calibrate_p_value(p0, draws = draws, quantile_type = type),
                 p, tolerance = 1e-12)
  }, type = 4:9)
})

test_that("calibrated Wald p-values match simultaneous_p_value()", {
  skip_if_not_installed("patrick")

  patrick::with_parameters_test_that("covariance matrix:", {
    est <- c(a = 1, b = 2, c = 1.5)

    p0 <- simultaneous_p_value(est, V, df = 15, simultaneous = FALSE)

    set.seed(1234)
    p <- simultaneous_p_value(est, V, df = 15)

    set.seed(1234)
    expect_equal(unname(calibrate_p_value(p0, V, df = 15)), unname(p),
                 tolerance = 1e-6)
  }, patrick::cases(
    full_rank = list(V = matrix(c(1, .5, .2, .5, 1, .3, .2, .3, 1), 3L)),
    singular = list(V = tcrossprod(cbind(c(1, 1, 1), c(-1, 0, 1))))
  ))
})

test_that("calibration works with other interpolation between the same order statistics", {
  # Interpolation on the standard normal scale between order statistics
  # reached at k / (R + 1), as in boot and fwb, which matches type 6
  norm_q <- function(x, p) {
    x <- sort(x)
    R <- length(x)
    k <- min(max(floor((R + 1) * p), 1), R - 1)
    w <- (qnorm(p) - qnorm(k / (R + 1))) /
      (qnorm((k + 1) / (R + 1)) - qnorm(k / (R + 1)))
    w <- min(max(w, 0), 1)
    x[k] + w * (x[k + 1] - x[k])
  }

  # Its pointwise p-value: twice the largest tail probability at which the
  # null is inside, found by root finding
  norm_p <- function(x, null) {
    if (null <= min(x) || null >= max(x)) {
      return(0)
    }

    a <- uniroot(function(z) norm_q(x, z) - null, c(0, 1), tol = 1e-14)$root
    2 * min(a, 1 - a)
  }

  S <- matrix(.6, 4L, 4L)
  diag(S) <- 1

  set.seed(1234)
  draws <- rmvn(499, rep(0, 4), S)
  nulls <- lapply(1:15, function(i) rnorm(4, sd = 1.5))

  for (conf_level in c(.8, .95)) {
    level <- calibrate_level(conf_level, draws = draws, quantile_type = 6)

    band <- t(vapply(1:4, function(j) {
      c(norm_q(draws[, j], (1 - level) / 2), norm_q(draws[, j], (1 + level) / 2))
    }, numeric(2L)))

    # The same band as with linear interpolation
    expect_equal(unname(band),
                 unname(simultaneous_ci(draws = draws, conf_level = conf_level,
                                        quantile_type = 6)[, 1:2]),
                 tolerance = 1e-10)

    expect_gte(n_inside(draws, band), ceiling(conf_level * nrow(draws)))

    # Calibrated p-values invert this band
    for (null in nulls) {
      p0 <- vapply(1:4, function(j) norm_p(draws[, j], null[j]), numeric(1L))
      p <- calibrate_p_value(p0, draws = draws, quantile_type = 6)

      outside <- null < band[, 1L] | null > band[, 2L]

      expect_identical(p <= 1 - conf_level, outside)
    }
  }
})

test_that("calibration leaves a single varying estimate and extreme p-values unchanged", {
  set.seed(1234)
  draws <- cbind(rnorm(200), 1)

  expect_identical(calibrate_level(.9, draws = draws), .9)
  expect_identical(calibrate_p_value(c(.3, NA), draws = draws), c(.3, NA))

  draws2 <- matrix(rnorm(600), ncol = 3L)

  expect_identical(calibrate_p_value(c(0, 1, NA), draws = draws2),
                   c(0, 1, NA))

  set.seed(1234)
  expect_equal(calibrate_p_value(c(0, 1, NA), vcov = diag(3)), c(0, 1, NA))
})

test_that("calibrated percentile p-values match simultaneous_p_value() for nulls equal to draws", {
  skip_if_not_installed("patrick")

  # A null equal to a draw has the same number as that draw, and tied numbers
  # computed in different ways once differed by an ulp, so the two functions
  # counted different numbers of draws
  set.seed(1234)
  draws <- matrix(rnorm(399 * 4), ncol = 4L)
  rounded <- round(draws, 1)

  # Each null equal to a draw of continuous draws, and each null equal to
  # many tied draws of rounded ones
  cases <- c(lapply(1:10, function(i) list(d = draws, null = draws[i, ])),
             lapply(seq(-1.5, 1.5, by = .1), function(v) list(d = rounded, null = rep(v, 4L))))

  patrick::with_parameters_test_that("type = {type}", {
    for (cs in cases) {
      p0 <- simultaneous_p_value(draws = cs$d, null = cs$null,
                                 quantile_type = type, simultaneous = FALSE)
      p <- simultaneous_p_value(draws = cs$d, null = cs$null,
                                quantile_type = type)

      # A pointwise p-value of 0 is the documented exception
      ok <- p0 > 0

      expect_equal(calibrate_p_value(p0, draws = cs$d, quantile_type = type)[ok],
                   p[ok], tolerance = 1e-12)
    }
  }, type = 4:9)
})

test_that("calibrate_p_value() treats a pointwise p-value of 0 as a null outside the draws", {
  # With type 7, a null on the smallest draw has a pointwise p-value of 0, like
  # one outside the draws, but simultaneous bands can contain it
  set.seed(1234)
  draws <- matrix(rnorm(500 * 3), ncol = 3L)
  null <- c(min(draws[, 1L]), 0, 0)

  p0 <- simultaneous_p_value(draws = draws, null = null, simultaneous = FALSE)

  expect_identical(p0[[1L]], 0)
  expect_gt(simultaneous_p_value(draws = draws, null = null)[[1L]], 0)
  expect_identical(calibrate_p_value(p0, draws = draws)[[1L]], 0)
})

test_that("calibrate_p_value() keeps the names of p", {
  V <- diag(2)

  expect_named(calibrate_p_value(c(a = .01, b = .2), vcov = V), c("a", "b"))

  dimnames(V) <- list(c("x", "y"), c("x", "y"))

  expect_named(calibrate_p_value(c(.01, .2), vcov = V), c("x", "y"))
})
