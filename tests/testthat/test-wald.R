test_that("Wald critical value matches the Sidak value for independent estimates", {
  skip_if_not_installed("patrick")

  # Rank 2 is exact; rank 5 uses quasi-random directions and rank 40 random
  # ones (see .use_qmc()), whose standard error is at most about .001
  patrick::with_parameters_test_that("k = {k}", {
    set.seed(1234)
    ci <- simultaneous_ci(rep(0, k), vcov = diag(k))

    sidak <- qnorm(1 - (1 - .95^(1 / k)) / 2)

    expect_equal(attr(ci, "crit"), sidak, tolerance = tol)
  }, .cases = data.frame(k = c(2L, 5L, 40L), tol = c(1e-10, 5e-4, 2e-3)))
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

test_that("the simulation agrees with the exact integration when the rank is 2", {
  skip_if_not_installed("patrick")

  # Five estimates that are linear in two coefficients
  X <- cbind(1, c(-1, 0, .5, 1, 3))
  L <- .corr_factor(cov2cor(X %*% matrix(c(1, .3, .3, .5), 2L) %*% t(X)))

  expect_identical(ncol(L), 2L)

  patrick::with_parameters_test_that("df = {df}", {
    lower <- .q_t(.025, df, lower.tail = FALSE)
    upper <- .q_t(.005, df, lower.tail = FALSE)

    set.seed(1234)
    expect_equal(.sim_crit(.05, L, df, lower, upper),
                 .r2_crit(.05, L, df, lower, upper),
                 tolerance = 2e-4)

    u <- c(1, 2.5, 4, 6)

    set.seed(1234)
    expect_equal(.sim_tail(u, L, df)$p,
                 vapply(u, .r2_tail, numeric(1L), h = .r2_half_gaps(L), df = df),
                 tolerance = 2e-3)
  }, .cases = data.frame(df = c(Inf, 10, 2.5)))
})

test_that("quasi-random directions are used when a few eigenvalues dominate", {
  # A curve of rank 25 at 100 points, whose eigenvalues decay quickly
  X <- cbind(1, poly(seq(0, 1, length.out = 100L), 24L))
  B <- diag(.5^(0:24))
  L_curve <- .corr_factor(cov2cor(X %*% B %*% t(X)))

  expect_gt(ncol(L_curve), .sim_tail_max_rank)
  expect_true(.use_qmc(L_curve))

  # Independent estimates, whose dimensions all matter equally
  expect_true(.use_qmc(.corr_factor(diag(30L))))
  expect_false(.use_qmc(.corr_factor(diag(40L))))

  # Highly correlated estimates of full rank
  expect_true(.use_qmc(.corr_factor(matrix(.5, 60L, 60L) + diag(.5, 60L))))

  # The Halton sequence has one prime base per dimension
  expect_identical(.qmc_primes[1:6], c(2L, 3L, 5L, 7L, 11L, 13L))
  expect_identical(.qmc_primes[.qmc_max_rank], 719L)
})

test_that("non-integer degrees of freedom are not rounded", {
  V <- matrix(c(1, .5, .2,
                .5, 1, .3,
                .2, .3, 1), 3L)

  set.seed(1234)
  crit <- attr(simultaneous_ci(1:3, V, df = 10), "crit")

  # Non-integer degrees of freedom are used as they are rather than rounded
  # down: with the same simulated directions, the critical value is smaller
  # than that of the whole number below
  set.seed(1234)
  crit_frac <- attr(simultaneous_ci(1:3, V, df = 10.7), "crit")

  expect_lt(crit_frac, crit - 1e-4)
  expect_gt(crit_frac, qt(.975, 10.7))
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

  # Both use the simulation for the p-values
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

test_that("simulated Wald p-values match the Sidak values for independent estimates", {
  skip_if_not_installed("patrick")

  # The last statistic is far from the null: its p-value is simulated with
  # rank 12 and set to its Bonferroni bound with rank 15
  patrick::with_parameters_test_that("k = {k}", {
    z <- c(1.5, 2.5, 3, 6, rep(0, k - 4L))

    set.seed(1234)
    p <- simultaneous_p_value(z, diag(k))

    sidak <- -expm1(k * log1p(-2 * pnorm(-abs(z))))

    expect_equal(p[1:4], sidak[1:4], tolerance = tol)
  }, .cases = data.frame(k = c(12L, 15L), tol = c(.02, .02)))
})

# P(max_j |Z_j| >= u) for `k` standard normal variables with common
# correlation `rho`, by one-dimensional numerical integration
equicor_tail <- function(u, k, rho) {
  f <- function(x) {
    inside <- pnorm((u - sqrt(rho) * x) / sqrt(1 - rho)) -
      pnorm((-u - sqrt(rho) * x) / sqrt(1 - rho))

    dnorm(x) * (1 - inside^k)
  }

  integrate(f, -10, 10, rel.tol = 1e-10, subdivisions = 1000L)$value
}

test_that("Wald critical values at high confidence levels are accurate", {
  skip_if_not_installed("patrick")

  # The tail probability at the critical value is compared with the one
  # requested
  patrick::with_parameters_test_that("k = {k}", {
    V <- matrix(.9, k, k) + diag(.1, k)

    set.seed(1234)
    crit <- attr(simultaneous_ci(rep(0, k), V, conf_level = .9999), "crit")

    expect_equal(equicor_tail(crit, k, .9), 1e-4, tolerance = tol)
  }, .cases = data.frame(k = c(2L, 3L, 8L), tol = c(1e-8, .01, .05)))
})

test_that("with two estimates, Wald p-values and intervals correspond exactly", {
  V <- matrix(c(1, .6, .6, 1), 2L)

  ci <- simultaneous_ci(c(1, 2), V, df = 7, conf_level = .9)

  expect_equal(unname(simultaneous_p_value(c(1, 2), V, df = 7,
                                           null = ci[, "conf.low"])),
               c(.1, .1), tolerance = 1e-7)

  # No random numbers are used
  expect_identical(simultaneous_ci(c(1, 2), V, df = 7, conf_level = .9), ci)
})

test_that("small Wald p-values of highly correlated estimates are accurate", {
  skip_if_not_installed("patrick")

  patrick::with_parameters_test_that("k = {k}", {
    V <- matrix(.9, k, k) + diag(.1, k)
    z <- c(4, 3, rep(0, k - 2L))

    set.seed(1234)
    p <- simultaneous_p_value(z, V)

    expect_equal(p[1:2], c(equicor_tail(4, k, .9), equicor_tail(3, k, .9)),
                 tolerance = tol)
  }, .cases = data.frame(k = c(2L, 3L, 10L), tol = c(1e-8, .005, .05)))
})

test_that("Wald p-values accept non-integer and very large df", {
  V <- matrix(c(1, .5, .5, 1), 2L)
  z <- c(2, 1)

  expect_no_warning(p_big <- simultaneous_p_value(z, V, df = 2^31))
  expect_equal(p_big, simultaneous_p_value(z, V), tolerance = 1e-6)

  # Strictly between the p-values at the whole numbers on either side
  p_frac <- simultaneous_p_value(z, V, df = 3.5)

  expect_true(all(p_frac < simultaneous_p_value(z, V, df = 3)))
  expect_true(all(p_frac > simultaneous_p_value(z, V, df = 4)))
})

test_that("the exact integration with rank 2 handles many estimates and extreme statistics", {
  # 200 estimates along a line, so the rank is 2
  X <- cbind(1, seq(-1, 2, length.out = 200L))
  V <- X %*% matrix(c(1, .3, .3, .5), 2L) %*% t(X)
  se <- sqrt(diag(V))

  ci <- simultaneous_ci(rep(0, 200L), V, conf_level = .9)
  crit <- attr(ci, "crit")

  expect_gt(crit, qnorm(.95))
  expect_lt(crit, qnorm(1 - .05 / 200))

  # No random numbers are used, and the p-value at the critical value is
  # 1 - conf_level
  expect_identical(simultaneous_ci(rep(0, 200L), V, conf_level = .9), ci)
  expect_equal(simultaneous_p_value(crit * se, V)[[1L]], .1, tolerance = 1e-9)

  # Far from the null, the p-value stays between its bounds
  p <- simultaneous_p_value(c(8, 30, 50) * se[1:3], V[1:3, 1:3])

  expect_true(all(p >= 2 * pnorm(-c(8, 30, 50))))
  expect_true(all(p <= 3 * 2 * pnorm(-c(8, 30, 50))))
})

test_that("Wald output is named by the row names of vcov when it has no column names", {
  V <- diag(2)
  rownames(V) <- c("a", "b")

  expect_named(simultaneous_p_value(1:2, V, simultaneous = FALSE), c("a", "b"))
})

test_that("the simulated critical value is kept between its bounds", {
  # Bounds that the simulated tail probability lies outside of
  L <- .corr_factor(diag(3))

  set.seed(1234)
  expect_identical(.sim_crit(.05, L, Inf, lower = 1, upper = 1.5), 1.5)
  expect_identical(.sim_crit(.05, L, Inf, lower = 3, upper = 4), 3)
})
