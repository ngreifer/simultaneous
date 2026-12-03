# Input processing shared by the user-facing functions. Each returns the
# processed input or throws an error that names the user-facing function.

.process_method <- function(method, vcov, draws) {
  if (!is_null(vcov) && !is_null(draws)) {
    arg::err("only one of {.arg vcov} or {.arg draws} can be supplied")
  }

  if (is_null(vcov) && is_null(draws)) {
    arg::err("one of {.arg vcov} or {.arg draws} must be supplied")
  }

  if (is_null(method)) {
    method <- {
      if (is_null(vcov)) "perc"
      else "wald"
    }

    return(method)
  }

  method <- arg::match_arg(method, c("wald", "perc"))

  if (method == "perc" && is_null(draws)) {
    arg::err('{.code method = "perc"} can only be used when {.arg draws} is supplied')
  }

  method
}

.process_estimate <- function(estimate) {
  arg::arg_numeric(estimate)

  if (!is_null(dim(estimate))) {
    if (sum(dim(estimate) > 1L) > 1L) {
      arg::err("{.arg estimate} must be a vector or a matrix with a single row or column")
    }

    estimate <- drop(estimate)
  }

  if (!all(is.finite(estimate))) {
    arg::err("{.arg estimate} must contain only finite values")
  }

  estimate
}

.process_vcov <- function(vcov, k = NULL) {
  if (is.matrix(vcov) && is.numeric(vcov) && !all(is.finite(vcov))) {
    arg::err("{.arg vcov} must contain only finite values")
  }

  # isSymmetric() compares absolute differences when the entries are smaller
  # than the tolerance, so the checks are made on the scale of the largest
  # variance
  scaled <- vcov

  if (is.matrix(vcov) && is.numeric(vcov) && nrow(vcov) > 0L &&
      max(abs(diag(vcov))) > 0) {
    scaled <- vcov / max(abs(diag(vcov)))
  }

  arg::arg_cov(scaled, tol = sqrt(.Machine$double.eps), .arg = "vcov")

  if (!is_null(k) && nrow(vcov) != k) {
    arg::err("{.arg vcov} must have as many rows and columns as there are values in {.arg estimate}")
  }

  # Remove any asymmetry within the tolerance allowed above
  (vcov + t(vcov)) / 2
}

.process_draws <- function(draws, k = NULL) {
  if (is.data.frame(draws)) {
    draws <- as.matrix(draws)
  }
  else if (is.numeric(draws) && is.null(dim(draws))) {
    draws <- matrix(draws, ncol = 1L)
  }

  if (!is.matrix(draws) || !is.numeric(draws)) {
    arg::err("{.arg draws} must be a numeric matrix or data frame with one column per estimate")
  }

  if (nrow(draws) < 2L) {
    arg::err("{.arg draws} must have at least two rows")
  }

  if (!all(is.finite(draws))) {
    arg::err("{.arg draws} must contain only finite values")
  }

  if (!is_null(k) && ncol(draws) != k) {
    arg::err("{.arg draws} must have as many columns as there are values in {.arg estimate}")
  }

  draws
}

.process_conf_level <- function(conf_level) {
  arg::arg_number(conf_level)
  arg::arg_no_NA(conf_level)
  arg::arg_between(conf_level, c(0, 1), inclusive = FALSE)

  conf_level
}

.process_df <- function(df) {
  arg::arg_number(df)
  arg::arg_no_NA(df)
  arg::arg_gt(df, 0)

  df
}

.process_quantile_type <- function(quantile_type) {
  arg::arg_whole_number(quantile_type)
  arg::arg_between(quantile_type, c(4, 9), inclusive = TRUE)

  as.integer(quantile_type)
}

.process_null <- function(null, k) {
  if (!is.numeric(null) && !all(is.na(null))) {
    arg::err("{.arg null} must be a numeric vector")
  }

  if (length(null) == 1L) {
    return(rep.int(as.numeric(null), k))
  }

  if (length(null) != k) {
    arg::err("{.arg null} must have length 1 or one value per estimate")
  }

  as.numeric(null)
}

.process_p <- function(p, k) {
  if (!is.numeric(p) && !all(is.na(p))) {
    arg::err("{.arg p} must be a numeric vector")
  }

  p <- as.numeric(p)

  if (length(p) != k) {
    arg::err("{.arg p} must have one value per estimate")
  }

  if (any(p[!is.na(p)] < 0 | p[!is.na(p)] > 1)) {
    arg::err("all values in {.arg p} must be between 0 and 1")
  }

  p
}

# Combines the processed inputs into a specification of the inference: the
# method, the number of estimates and their names, and what the method needs
# (see .wald_setup() and .perc_setup()). With `draws` and `method = "wald"`,
# the covariance matrix of the draws is used as `vcov`.
.make_spec <- function(estimate = NULL, vcov = NULL, draws = NULL,
                       method = NULL, df = Inf, quantile_type = 7L,
                       need_estimate = FALSE) {
  method <- .process_method(method, vcov, draws)

  if (!is_null(estimate)) {
    estimate <- .process_estimate(estimate)
  }
  else if (need_estimate && method == "wald") {
    arg::err('{.arg estimate} must be supplied when {.code method = "wald"}')
  }

  k <- {
    if (!is_null(estimate)) length(estimate)
    else NULL
  }

  if (!is_null(draws)) {
    draws <- .process_draws(draws, k)
    k <- ncol(draws)
  }

  if (!is_null(vcov)) {
    vcov <- .process_vcov(vcov, k)
    k <- nrow(vcov)
  }

  nms <- names(estimate) %or% colnames(draws) %or% colnames(vcov) %or%
    rownames(vcov)

  spec <- list(method = method,
               k = k,
               names = nms,
               estimate = estimate)

  if (method == "wald") {
    spec$df <- .process_df(df)

    if (is_null(vcov)) {
      vcov <- stats::cov(draws)
    }

    spec$wald <- .wald_setup(vcov)
  }
  else {
    spec$perc <- .perc_setup(draws, .process_quantile_type(quantile_type))
  }

  spec
}

# Which estimates vary, i.e., take part in the simultaneous inference
.varies <- function(spec) {
  if (spec$method == "wald") !spec$wald$zero
  else !spec$perc$zero
}
