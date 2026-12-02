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
