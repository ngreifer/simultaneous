test_that("pointwise percentile intervals match stats::quantile()", {
  skip_if_not_installed("patrick")

  set.seed(1234)
  draws <- matrix(rexp(999 * 4), ncol = 4L)

  patrick::with_parameters_test_that("type = {type}", {
    ci <- simultaneous_ci(draws = draws, conf_level = .9,
                          quantile_type = type, simultaneous = FALSE)

    q <- t(apply(draws, 2L, quantile, probs = c(.05, .95), type = type))

    expect_equal(unname(ci[, 1:2]), unname(q))
    expect_identical(attr(ci, "pointwise_level"), .9)
  }, type = 4:9)
})

test_that("simultaneous percentile bands contain the requested draws and no more", {
  skip_if_not_installed("patrick")

  cs <- curve_setup()

  set.seed(1234)
  draws <- rmvn(1000, cs$est, cs$V)

  patrick::with_parameters_test_that("type = {type}", {
    for (conf_level in c(.5, .8, .9, .95, .99)) {
      ci <- simultaneous_ci(draws = draws, conf_level = conf_level,
                            quantile_type = type)

      m <- ceiling(conf_level * nrow(draws))

      expect_gte(n_inside(draws, ci), m)

      # Any narrower band at the next draw's tail probability excludes the
      # draw on the edge, leaving fewer than m
      level <- attr(ci, "pointwise_level") - 1e-9

      q <- t(apply(draws, 2L, quantile, type = type,
                   probs = c((1 - level) / 2, (1 + level) / 2)))

      expect_lt(n_inside(draws, q), m)

      # Never narrower than the pointwise intervals
      ci0 <- simultaneous_ci(draws = draws, conf_level = conf_level,
                             quantile_type = type, simultaneous = FALSE)

      expect_true(all(ci[, "conf.low"] <= ci0[, "conf.low"]))
      expect_true(all(ci[, "conf.high"] >= ci0[, "conf.high"]))
    }
  }, type = 4:9)
})

test_that("percentile bands match a direct search over the tail probability", {
  cs <- curve_setup()

  set.seed(1234)
  draws <- rmvn(500, cs$est, cs$V)

  coverage <- function(zeta) {
    q <- t(apply(draws, 2L, quantile, probs = c(zeta, 1 - zeta)))
    n_inside(draws, q) / nrow(draws)
  }

  zeta <- uniroot(function(z) coverage(z) - .95 + 1e-9,
                  c(.0001, .025), tol = 1e-12)$root

  ci <- simultaneous_ci(draws = draws)

  expect_equal((1 - attr(ci, "pointwise_level")) / 2, zeta, tolerance = 1e-6)
})

test_that("with one estimate, simultaneous and pointwise percentile intervals are the same", {
  set.seed(1234)
  draws <- matrix(rnorm(1010), ncol = 1L)

  expect_equal(simultaneous_ci(draws = draws),
               simultaneous_ci(draws = draws, simultaneous = FALSE))

  expect_equal(simultaneous_p_value(draws = draws, null = .5),
               simultaneous_p_value(draws = draws, null = .5,
                                    simultaneous = FALSE))
})

test_that("percentile bands are never narrower than pointwise intervals", {
  # With two identical columns of 1000 draws, the largest tail probability at
  # which 950 draws are inside is 25/999 with type 7, above .025, so the
  # calibrated band would be narrower than the pointwise intervals
  set.seed(1234)
  x <- rnorm(1000)
  draws <- cbind(x, x)

  ci <- simultaneous_ci(draws = draws)
  ci0 <- simultaneous_ci(draws = draws, simultaneous = FALSE)

  expect_equal(ci, ci0)
  expect_identical(attr(ci, "pointwise_level"), .95)

  p <- simultaneous_p_value(draws = draws, null = c(-1.9, 1.9))
  p0 <- simultaneous_p_value(draws = draws, null = c(-1.9, 1.9),
                             simultaneous = FALSE)

  expect_true(all(p >= p0))
})

test_that("pointwise percentile p-values invert the pointwise intervals", {
  skip_if_not_installed("patrick")

  set.seed(1234)
  draws <- matrix(rnorm(500 * 3, mean = 1), ncol = 3L)
  null <- c(0, .5, 1.5)

  patrick::with_parameters_test_that("type = {type}", {
    p <- simultaneous_p_value(draws = draws, null = null,
                              quantile_type = type, simultaneous = FALSE)

    # Each null is on an endpoint of its interval at level 1 - p
    for (j in 1:3) {
      q <- quantile(draws[, j], c(p[j] / 2, 1 - p[j] / 2), type = type,
                    names = FALSE)

      expect_equal(min(abs(q - null[j])), 0, tolerance = 1e-10)
    }
  }, type = 4:9)
})

test_that("simultaneous percentile p-values invert the simultaneous intervals exactly", {
  skip_if_not_installed("patrick")

  cs <- curve_setup(10L)

  # 999 draws, so that no p-value, a multiple of 1/999 or a continuous value,
  # equals 1 - conf_level exactly
  set.seed(1234)
  draws <- rmvn(999, cs$est, cs$V)

  # Nulls spread across the range of the draws of each estimate
  nulls <- lapply(seq_len(25), function(i) {
    apply(draws, 2L, function(x) sample(x, 1L) + rnorm(1, sd = sd(x) / 10))
  })

  conf_levels <- c(.8, .9, .95, .99)

  patrick::with_parameters_test_that("type = {type}", {
    cis <- lapply(conf_levels, function(conf_level) {
      simultaneous_ci(draws = draws, conf_level = conf_level,
                      quantile_type = type)
    })

    for (null in nulls) {
      p <- simultaneous_p_value(draws = draws, null = null,
                                quantile_type = type)

      for (i in seq_along(conf_levels)) {
        outside <- null < cis[[i]][, "conf.low"] | null > cis[[i]][, "conf.high"]

        expect_identical(unname(p <= 1 - conf_levels[i]), unname(outside))
      }
    }
  }, type = 4:9)
})

test_that("percentile p-values handle nulls next to tied draws", {
  # The quantile function of these draws is 2 at positions 2 to 3 and rises
  # to 3 at position 4, so with type 7, 2.5 is at position 3.5, i.e., the
  # .375 and .625 quantiles are 2 and 2.5
  draws <- matrix(c(1, 2, 2, 3, 4), ncol = 1L)

  expect_equal(quantile(draws, c(.375, .625), names = FALSE), c(2, 2.5))

  expect_equal(simultaneous_p_value(draws = draws, null = 2.5), .75)

  # A null equal to the tied draws
  expect_equal(simultaneous_p_value(draws = draws, null = 2), 1)

  # Nulls outside the range of the draws
  expect_equal(simultaneous_p_value(draws = draws, null = 0), 0)
  expect_equal(simultaneous_p_value(draws = draws, null = 5), 0)
})

test_that("percentile draws with ties still invert exactly", {
  cs <- curve_setup(8L)

  # 401 draws, so that no p-value equals 1 - conf_level exactly
  set.seed(1234)
  draws <- round(rmvn(401, cs$est, cs$V))
  null <- round(cs$est) + .5

  for (conf_level in c(.8, .9, .95)) {
    ci <- simultaneous_ci(draws = draws, conf_level = conf_level)
    p <- simultaneous_p_value(draws = draws, null = null)

    outside <- null < ci[, "conf.low"] | null > ci[, "conf.high"]

    expect_identical(unname(p <= 1 - conf_level), unname(outside))
    expect_gte(n_inside(draws, ci), ceiling(conf_level * nrow(draws)))
  }
})

test_that("columns with no variance are excluded from percentile inference", {
  set.seed(1234)
  draws <- cbind(a = rnorm(400), b = rnorm(400), c = 3)

  ci <- simultaneous_ci(draws = draws)
  p <- simultaneous_p_value(draws = draws)

  ci2 <- simultaneous_ci(draws = draws[, 1:2])
  p2 <- simultaneous_p_value(draws = draws[, 1:2])

  expect_equal(unname(ci["c", ]), c(3, 3))
  expect_equal(ci[1:2, ], ci2[, ], ignore_attr = TRUE)
  expect_equal(attr(ci, "pointwise_level"), attr(ci2, "pointwise_level"))

  expect_true(is.na(p[["c"]]))
  expect_equal(p[1:2], p2)
})

test_that("percentile inference accepts data frames and vectors of draws and names the output", {
  set.seed(1234)
  draws <- matrix(rnorm(600), ncol = 3L,
                  dimnames = list(NULL, c("x", "y", "z")))

  ci <- simultaneous_ci(draws = draws)

  expect_identical(rownames(ci), c("x", "y", "z"))
  expect_equal(simultaneous_ci(draws = as.data.frame(draws)), ci)

  # Names of the estimates take precedence
  ci_named <- simultaneous_ci(c(a = 0, b = 0, c = 0), draws = draws)
  expect_identical(rownames(ci_named), c("a", "b", "c"))
  expect_equal(unname(ci_named), unname(ci), ignore_attr = TRUE)

  expect_equal(simultaneous_ci(draws = draws[, 1L]),
               simultaneous_ci(draws = draws[, 1L, drop = FALSE]),
               ignore_attr = TRUE)

  # No random numbers are used
  expect_identical(simultaneous_ci(draws = draws), ci)
})

test_that("columns on very different scales are all included in percentile inference", {
  # The large location of the first column once set the threshold below which
  # the other columns were treated as having no variance
  set.seed(1234)
  risk <- rnorm(400, .02, .005)
  draws <- cbind(total = rnorm(400, 5e7, 1e5),
                 risk = risk,
                 risk2 = risk + rnorm(400, sd = .001))

  p <- simultaneous_p_value(draws = draws, null = c(5e7, .02, .02))
  ci <- simultaneous_ci(draws = draws)

  expect_false(anyNA(p))
  expect_gt(attr(ci, "pointwise_level"), .95)
  expect_gte(n_inside(draws, ci), ceiling(.95 * nrow(draws)))
})

test_that("nulls on the endpoints of a percentile band are inside it for every type", {
  skip_if_not_installed("patrick")

  # The numbers of the draws are multiples of 1/24. For type 8 they were once
  # left a rounding error apart, which split ties between draws and gave a
  # null on an endpoint a p-value below 1 - conf_level.
  patrick::with_parameters_test_that("type = {type}, R = {R}", {
    set.seed(1234)
    draws <- matrix(rnorm(3 * R), ncol = 3L)

    nums <- .make_spec(draws = draws, quantile_type = type)$perc$nums
    expect_identical(24 * nums, round(24 * nums))

    ci <- simultaneous_ci(draws = draws, quantile_type = type)

    # The calibration binds, so each endpoint is a draw
    expect_gt(attr(ci, "pointwise_level"), .95)
    expect_gte(n_inside(draws, ci), ceiling(.95 * R))

    for (side in c("conf.low", "conf.high")) {
      p <- simultaneous_p_value(draws = draws, null = ci[, side],
                                quantile_type = type)
      p0 <- simultaneous_p_value(draws = draws, null = ci[, side],
                                 quantile_type = type, simultaneous = FALSE)

      expect_true(all(p > .05))

      # A pointwise p-value of 0 is the documented exception
      if (all(p0 > 0)) {
        expect_identical(calibrate_p_value(p0, draws = draws,
                                           quantile_type = type), p)
      }
    }
  }, .cases = expand.grid(type = 4:9, R = c(101L, 2000L)))
})
