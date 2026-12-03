# Calibration under known truth: bands computed from the true sampling
# distribution should contain the true parameter vector at the nominal rate,
# and rejecting nulls with simultaneous p-values at most alpha should reject a
# true null at most at rate alpha.

test_that("Wald sup-t bands have nominal simultaneous coverage", {
  # The replications are drawn using the eigenvectors of a singular matrix,
  # which differ between LAPACK builds, so the seed does not fix them across
  # platforms and the comparison can fail by chance
  skip_on_cran()

  cs <- curve_setup(30L)
  theta <- cs$est
  se <- sqrt(diag(cs$V))
  n <- 5000L

  set.seed(1234)
  crit <- attr(simultaneous_ci(theta, cs$V), "crit")

  # Each replication's band, est +/- crit * se, contains theta exactly when
  # its largest absolute test statistic is at most crit
  est <- rmvn(n, theta, cs$V)
  max_z <- apply(abs(est - rep(theta, each = n)) / rep(se, each = n), 1L, max)

  expect_lt(abs(mean(max_z <= crit) - .95), 3 * sqrt(.95 * .05 / n))

  # Pointwise intervals do not have simultaneous coverage
  expect_lt(mean(max_z <= qnorm(.975)), .92)
})

test_that("Wald sup-t bands with finite df have nominal simultaneous coverage", {
  # The replications are drawn using the eigenvectors of a singular matrix,
  # which differ between LAPACK builds, so the seed does not fix them across
  # platforms and the comparison can fail by chance
  skip_on_cran()

  cs <- curve_setup(30L)
  theta <- cs$est
  se <- sqrt(diag(cs$V))
  n <- 5000L
  df <- 8

  set.seed(1234)
  crit <- attr(simultaneous_ci(theta, cs$V, df = df), "crit")

  # Multivariate t replications: normal deviations over a common chi scale
  dev <- rmvn(n, rep(0, 30L), cs$V) / sqrt(rchisq(n, df) / df)
  max_z <- apply(abs(dev) / rep(se, each = n), 1L, max)

  expect_lt(abs(mean(max_z <= crit) - .95), 3 * sqrt(.95 * .05 / n))
})

test_that("percentile bands from draws contain new draws at the nominal rate", {
  # The replications are drawn using the eigenvectors of a singular matrix,
  # which differ between LAPACK builds, so the seed does not fix them across
  # platforms and the comparison can fail by chance
  skip_on_cran()

  cs <- curve_setup(30L)

  set.seed(1234)
  draws <- rmvn(2000, cs$est, cs$V)
  ci <- simultaneous_ci(draws = draws)

  fresh <- rmvn(20000, cs$est, cs$V)

  expect_lt(abs(n_inside(fresh, ci) / nrow(fresh) - .95), .015)
})

test_that("simultaneous percentile p-values control the familywise error rate", {
  # Slow; 300 replications
  skip_on_cran()

  cs <- curve_setup(10L)
  theta <- cs$est
  reps <- 300L

  reject <- reject0 <- logical(reps)

  set.seed(1234)
  for (i in seq_len(reps)) {
    # An estimate and draws from its sampling distribution, centered on it
    est <- drop(rmvn(1L, theta, cs$V))
    draws <- rmvn(500L, est, cs$V)

    p <- simultaneous_p_value(draws = draws, null = theta)
    p0 <- simultaneous_p_value(draws = draws, null = theta,
                               simultaneous = FALSE)

    reject[i] <- any(p <= .05)
    reject0[i] <- any(p0 <= .05)
  }

  expect_lt(abs(mean(reject) - .05), 3 * sqrt(.05 * .95 / reps))

  # Pointwise p-values do not control it
  expect_gt(mean(reject0), mean(reject) + .03)
})
