test_that("Wald critical value matches the Sidak value for independent estimates", {
  skip_if_not_installed("patrick")

  # k = 3 uses mvtnorm::qmvt(); k = 15 is above .mvt_max_dim and uses the
  # simulation, whose standard error is about .001
  patrick::with_parameters_test_that("k = {k}", {
    # The simulation is slow to reach this accuracy
    if (k > .mvt_max_dim) skip_on_cran()

    set.seed(1234)
    ci <- simultaneous_ci(rep(0, k), vcov = diag(k))

    sidak <- qnorm(1 - (1 - .95^(1 / k)) / 2)

    expect_equal(attr(ci, "crit"), sidak, tolerance = tol)
  }, .cases = data.frame(k = c(3L, 15L), tol = c(1e-3, 5e-3)))
})

test_that("Wald critical value with a singular covariance matrix matches brute force", {
  # Slow; the brute-force comparison uses 2e5 draws
  skip_on_cran()

  cs <- curve_setup(40L)

  # Rank 5 of 40
  expect_lt(qr(cs$V)$rank, 40L)

  set.seed(1234)
  crit <- attr(simultaneous_ci(cs$est, cs$V), "crit")
  crit_t <- attr(simultaneous_ci(cs$est, cs$V, df = cs$df), "crit")

  expect_equal(crit, brute_crit(cs$V), tolerance = .01)
  expect_equal(crit_t, brute_crit(cs$V, df = cs$df), tolerance = .01)

  # Between the pointwise and Bonferroni critical values
  expect_gt(crit, qnorm(.975))
  expect_lt(crit, qnorm(1 - .025 / 40))
})

test_that("Wald critical value with finite df matches mvtnorm::qmvt()", {
  # Slow; the simulation and mvtnorm::qmvt() are both slower with finite df
  skip_on_cran()

  V <- matrix(c(1, .5, .2,
                .5, 1, .3,
                .2, .3, 1), 3L)

  # With finite df, the simulation is used even for a few estimates
  set.seed(1234)
  crit <- attr(simultaneous_ci(1:3, V, df = 10), "crit")

  set.seed(4321)
  q <- mvtnorm::qmvt(.95, tail = "both.tails", df = 10, corr = V)$quantile

  expect_equal(crit, q, tolerance = 2e-3)

  # Non-integer degrees of freedom are rounded down
  set.seed(1234)
  expect_equal(attr(simultaneous_ci(1:3, V, df = 10.7), "crit"), crit)
})

test_that("perfectly correlated estimates give the pointwise critical value", {
  s <- c(1, -2, 3)
  V <- outer(s, s)

  ci <- simultaneous_ci(1:3, V, df = 20)

  expect_equal(attr(ci, "crit"), qt(.975, 20))
  expect_equal(attr(ci, "pointwise_level"), .95)
})

test_that("Wald intervals are the estimates plus and minus crit standard errors", {
  cs <- curve_setup()

  set.seed(1234)
  ci <- simultaneous_ci(cs$est, cs$V, df = cs$df, conf_level = .9)

  crit <- attr(ci, "crit")
  se <- sqrt(diag(cs$V))

  expect_equal(unname(ci[, "conf.low"]), unname(cs$est - crit * se))
  expect_equal(unname(ci[, "conf.high"]), unname(cs$est + crit * se))

  expect_equal(attr(ci, "conf_level"), .9)
  expect_equal(attr(ci, "pointwise_level"), 1 - 2 * pt(-crit, cs$df))
})

test_that("pointwise Wald intervals and p-values match those of lm()", {
  fit <- lm(mpg ~ wt + hp + qsec + am, data = mtcars)

  ci <- simultaneous_ci(coef(fit), vcov(fit), df = df.residual(fit),
                        simultaneous = FALSE)

  expect_equal(unname(ci[, 1:2]), unname(confint(fit)))
  expect_identical(rownames(ci), names(coef(fit)))
  expect_identical(attr(ci, "pointwise_level"), .95)

  p <- simultaneous_p_value(coef(fit), vcov(fit), df = df.residual(fit),
                            simultaneous = FALSE)

  expect_equal(unname(p), unname(summary(fit)$coefficients[, 4L]))
})

test_that("simultaneous Wald p-values are between pointwise and Bonferroni and monotone", {
  cs <- curve_setup()

  set.seed(1234)
  p <- simultaneous_p_value(cs$est, cs$V, null = 20, df = cs$df)
  p0 <- simultaneous_p_value(cs$est, cs$V, null = 20, df = cs$df,
                             simultaneous = FALSE)

  expect_true(all(p >= p0))
  expect_true(all(p <= pmin(1, length(p) * p0)))

  # A larger test statistic never has a larger p-value
  z <- abs(cs$est - 20) / sqrt(diag(cs$V))
  expect_true(all(diff(p[order(z)]) <= 0))
})

test_that("Wald p-values with a singular covariance matrix match brute force", {
  # Slow; the brute-force comparison uses 2e5 draws
  skip_on_cran()

  cs <- curve_setup(30L)

  se <- sqrt(diag(cs$V))
  z <- c(.5, 1.5, 2.5, 3)

  # Test statistics z for the first four estimates
  est <- c(z * se[1:4], rep(0, 26))

  set.seed(1234)
  p <- simultaneous_p_value(est, cs$V)[1:4]

  Z <- rmvn(2e5, rep(0, 30), stats::cov2cor(cs$V))
  m <- apply(abs(Z), 1L, max)

  expect_equal(unname(p), vapply(z, function(zz) mean(m >= zz), numeric(1L)),
               tolerance = .01)
})

test_that("Wald p-values invert the intervals", {
  skip_if_not_installed("patrick")

  # Full rank uses mvtnorm; singular uses the simulation
  patrick::with_parameters_test_that("covariance matrix:", {
    est <- c(1, 2, 3)

    set.seed(1234)
    ci <- simultaneous_ci(est, V, conf_level = .9)

    # Each null on an endpoint of its interval has a p-value of about .1
    p_lo <- simultaneous_p_value(est, V, null = ci[, "conf.low"])
    p_hi <- simultaneous_p_value(est, V, null = ci[, "conf.high"])

    expect_equal(unname(p_lo), rep(.1, 3), tolerance = .02)
    expect_equal(unname(p_hi), rep(.1, 3), tolerance = .02)
  }, patrick::cases(
    full_rank = list(V = matrix(c(1, .5, .2, .5, 1, .3, .2, .3, 1), 3L)),
    singular = list(V = tcrossprod(cbind(c(1, 1, 1), c(-1, 0, 1))))
  ))
})

test_that("estimates with no variance are excluded from Wald inference", {
  V <- matrix(c(1, .5, 0, .5, 1, 0, 0, 0, 0), 3L)
  est <- c(a = 1, b = 2, c = 3)

  set.seed(1234)
  ci <- simultaneous_ci(est, V)
  p <- simultaneous_p_value(est, V)

  set.seed(1234)
  ci2 <- simultaneous_ci(est[1:2], V[1:2, 1:2])
  p2 <- simultaneous_p_value(est[1:2], V[1:2, 1:2])

  expect_equal(unname(ci["c", ]), c(3, 3))
  expect_equal(ci[1:2, ], ci2[, ], ignore_attr = TRUE)
  expect_equal(attr(ci, "crit"), attr(ci2, "crit"))

  expect_true(is.na(p[["c"]]))
  expect_equal(p[1:2], p2)

  # With one estimate varying, inference is pointwise
  V1 <- diag(c(1, 0, 0))
  expect_equal(attr(simultaneous_ci(est, V1), "crit"), qnorm(.975))
  expect_equal(unname(simultaneous_p_value(est, V1)),
               c(2 * pnorm(-1), NA, NA))
})

test_that("Wald inference with draws uses the covariance matrix of the draws", {
  cs <- curve_setup()

  set.seed(1234)
  draws <- rmvn(500, cs$est, cs$V)

  set.seed(99)
  ci <- simultaneous_ci(cs$est, draws = draws, method = "wald")
  p <- simultaneous_p_value(cs$est, draws = draws, method = "wald", null = 20)

  set.seed(99)
  ci2 <- simultaneous_ci(cs$est, vcov = cov(draws))
  p2 <- simultaneous_p_value(cs$est, vcov = cov(draws), null = 20)

  expect_equal(ci, ci2)
  expect_equal(p, p2)
})

test_that("Wald results are reproducible with a seed", {
  cs <- curve_setup()

  set.seed(42)
  ci1 <- simultaneous_ci(cs$est, cs$V)
  p1 <- simultaneous_p_value(cs$est, cs$V, null = 20)

  set.seed(42)
  ci2 <- simultaneous_ci(cs$est, cs$V)
  p2 <- simultaneous_p_value(cs$est, cs$V, null = 20)

  expect_equal(ci1, ci2)
  expect_equal(p1, p2)
})

test_that("NA nulls give NA Wald p-values without changing the others", {
  V <- matrix(c(1, .5, .5, 1), 2L)

  set.seed(1234)
  p <- simultaneous_p_value(c(1, 2), V, null = c(0, NA))

  set.seed(1234)
  p2 <- simultaneous_p_value(c(1, 2), V, null = c(0, 0))

  expect_true(is.na(p[2L]))
  expect_equal(p[1L], p2[1L])
})

test_that("estimates on very different scales are all included in Wald inference", {
  V <- diag(c(1e8, 1e-4, 1e-4))
  V[2L, 3L] <- V[3L, 2L] <- .5e-4

  set.seed(1234)
  p <- simultaneous_p_value(c(1e4, .02, .02), V)

  expect_false(anyNA(p))
})

test_that("p-values of perfectly correlated estimates are the pointwise ones", {
  s <- c(1, -2, 3)
  V <- outer(s, s)
  est <- c(1, 1, 6)

  expect_equal(simultaneous_p_value(est, V, df = 20),
               2 * pt(-abs(est / abs(s)), 20))
})

test_that("degrees of freedom below 1 are not rounded up", {
  # Rounding .5 up to 1 once used the much lighter tails of the t distribution
  # with 1 degree of freedom, which at the 95% level made the simultaneous
  # critical value smaller than the pointwise one
  set.seed(1234)
  ci <- simultaneous_ci(c(0, 0), diag(2), df = .5, conf_level = .5)
  crit <- attr(ci, "crit")

  expect_equal(crit, brute_crit(diag(2), level = .5, df = .5, n = 5e4),
               tolerance = .03)
  expect_gt(crit, qt(.75, .5))
  expect_equal(attr(ci, "pointwise_level"), 1 - 2 * pt(-crit, .5))

  set.seed(1234)
  p <- simultaneous_p_value(c(100, 300), diag(2), df = .5)

  expect_true(all(p >= 2 * pt(-c(100, 300), .5)))
})

test_that("the simulation is used for p-values of more than a few estimates", {
  # The simulation, starting small so that it must add draws, agrees with the
  # Sidak p-values for independent estimates
  local_mocked_bindings(.pmvt_tail = function(...) stop("mvtnorm::pmvt() used"),
                        .sim_start_p = 2000)

  k <- 12L
  z <- c(1.5, 2.5, 3, rep(0, k - 3L))

  set.seed(1234)
  p <- simultaneous_p_value(z, diag(k))

  sidak <- 1 - (1 - 2 * pnorm(-abs(z)))^k

  expect_lt(max(abs(p - sidak)), 2e-3)
})

test_that("the simulation is used when mvtnorm fails", {
  local_mocked_bindings(qmvt = function(...) stop("failed"),
                        pmvt = function(...) stop("failed"),
                        .package = "mvtnorm")

  set.seed(1234)
  ci <- simultaneous_ci(rep(0, 3), vcov = diag(3))
  p <- simultaneous_p_value(c(2.5, 0, 0), vcov = diag(3))

  expect_equal(attr(ci, "crit"), qnorm(1 - (1 - .95^(1 / 3)) / 2),
               tolerance = 1e-3)
  expect_equal(p[[1L]], 1 - (1 - 2 * pnorm(-2.5))^3, tolerance = 1e-2)
})

test_that("the simulated critical value is kept between its bounds", {
  # Bounds that the simulated tail probability lies outside of
  L <- .corr_factor(diag(3))

  set.seed(1234)
  expect_identical(.sim_crit(.05, L, Inf, lower = 1, upper = 1.5), 1.5)
  expect_identical(.sim_crit(.05, L, Inf, lower = 3, upper = 4), 3)
})
