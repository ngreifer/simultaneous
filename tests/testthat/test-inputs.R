test_that("invalid inputs throw informative errors", {
  skip_if_not_installed("patrick")

  V <- diag(3)
  draws <- matrix(rnorm(30), ncol = 3L)

  patrick::with_parameters_test_that("input:", {
    expect_error(eval(expr), regexp = msg, fixed = TRUE)
  }, patrick::cases(
    no_source = list(expr = quote(simultaneous_ci(1:3)),
                     msg = "must be supplied"),
    both_sources = list(expr = quote(simultaneous_ci(1:3, vcov = V, draws = draws)),
                        msg = "can be supplied"),
    perc_with_vcov = list(expr = quote(simultaneous_ci(1:3, vcov = V, method = "perc")),
                          msg = "can only be used when"),
    bad_method = list(expr = quote(simultaneous_ci(1:3, vcov = V, method = "bca")),
                      msg = "method"),
    wald_without_estimate = list(expr = quote(simultaneous_ci(vcov = V)),
                                 msg = "must be supplied when"),
    wald_draws_without_estimate = list(expr = quote(simultaneous_p_value(draws = draws, method = "wald")),
                                       msg = "must be supplied when"),
    vcov_wrong_size = list(expr = quote(simultaneous_ci(1:2, vcov = V)),
                           msg = "as many rows and columns"),
    draws_wrong_size = list(expr = quote(simultaneous_ci(1:2, draws = draws)),
                            msg = "as many columns"),
    vcov_not_symmetric = list(expr = quote(simultaneous_ci(1:2, vcov = matrix(c(1, 0, 1, 1), 2L))),
                              msg = "symmetric"),
    vcov_negative_variance = list(expr = quote(simultaneous_ci(1:2, vcov = diag(c(1, -1)))),
                                  msg = "non-negative"),
    vcov_indefinite = list(expr = quote(simultaneous_ci(1:2, vcov = matrix(c(1, 2, 2, 1), 2L))),
                           msg = "positive semidefinite"),
    vcov_na = list(expr = quote(simultaneous_ci(1:2, vcov = matrix(c(1, NA, NA, 1), 2L))),
                   msg = "finite"),
    estimate_na = list(expr = quote(simultaneous_ci(c(1, NA, 3), vcov = V)),
                       msg = "finite"),
    estimate_matrix = list(expr = quote(simultaneous_ci(matrix(1:4, 2L), vcov = diag(4))),
                           msg = "single row or column"),
    estimate_character = list(expr = quote(simultaneous_ci(c("a", "b", "c"), vcov = V)),
                              msg = "numeric"),
    draws_inf = list(expr = quote(simultaneous_ci(draws = rbind(draws, Inf))),
                     msg = "finite"),
    draws_one_row = list(expr = quote(simultaneous_ci(draws = draws[1L, , drop = FALSE])),
                         msg = "at least two rows"),
    draws_character = list(expr = quote(simultaneous_ci(draws = data.frame(x = c("a", "b")))),
                           msg = "numeric matrix"),
    conf_level_one = list(expr = quote(simultaneous_ci(1:3, vcov = V, conf_level = 1)),
                          msg = "conf_level"),
    conf_level_na = list(expr = quote(simultaneous_ci(1:3, vcov = V, conf_level = NA_real_)),
                         msg = "conf_level"),
    df_zero = list(expr = quote(simultaneous_ci(1:3, vcov = V, df = 0)),
                   msg = "df"),
    quantile_type_3 = list(expr = quote(simultaneous_ci(draws = draws, quantile_type = 3)),
                           msg = "quantile_type"),
    simultaneous_na = list(expr = quote(simultaneous_ci(1:3, vcov = V, simultaneous = NA)),
                           msg = "simultaneous"),
    null_wrong_length = list(expr = quote(simultaneous_p_value(1:3, vcov = V, null = 1:2)),
                             msg = "length 1 or one value per estimate"),
    p_out_of_range = list(expr = quote(calibrate_p_value(c(.1, .2, 1.5), vcov = V)),
                          msg = "between 0 and 1"),
    p_wrong_length = list(expr = quote(calibrate_p_value(.1, draws = draws)),
                          msg = "one value per estimate"),
    p_character = list(expr = quote(calibrate_p_value(c("a", "b", "c"), vcov = V)),
                       msg = "numeric vector"),
    null_character = list(expr = quote(simultaneous_p_value(1:3, vcov = V, null = "a")),
                          msg = "numeric vector"),
    # The checks are relative to the largest variance, not absolute
    vcov_small_not_symmetric = list(expr = quote(simultaneous_ci(1:2, vcov = 1e-10 * matrix(c(1, .5, .9, 1), 2L))),
                                    msg = "symmetric"),
    vcov_small_negative_variance = list(expr = quote(simultaneous_ci(1:2, vcov = diag(c(1e-10, -1e-11)))),
                                        msg = "non-negative")
  ))
})

test_that("errors name the user-facing function", {
  err <- tryCatch(simultaneous_ci(1:3), error = identity)
  expect_identical(deparse(conditionCall(err)[[1L]]), "simultaneous_ci")

  err <- tryCatch(calibrate_level(.95, vcov = matrix(c(1, 2, 2, 1), 2L)),
                  error = identity)
  expect_identical(deparse(conditionCall(err)[[1L]]), "calibrate_level")
})

test_that("a one-row matrix of estimates is treated as a vector", {
  V <- diag(3)

  expect_identical(simultaneous_ci(matrix(1:3, nrow = 1L), vcov = V,
                                   simultaneous = FALSE),
                   simultaneous_ci(1:3, vcov = V, simultaneous = FALSE))
})

test_that("all-NA nulls give all-NA p-values", {
  set.seed(1234)
  draws <- matrix(rnorm(300), ncol = 3L)

  expect_identical(simultaneous_p_value(1:3, vcov = diag(3), null = NA),
                   rep(NA_real_, 3L))
  expect_identical(simultaneous_p_value(draws = draws, null = NA),
                   rep(NA_real_, 3L))
})
