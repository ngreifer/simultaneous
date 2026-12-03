# Percentile sup-t inference from draws
#
# The band is that of Montiel Olea and Plagborg-Moller (2019, Algorithm 2):
# the product of the equal-tailed percentile intervals [Q_j(zeta),
# Q_j(1 - zeta)] for each column j, with the tail probability zeta the largest
# for which the band contains a proportion `conf_level` of the draws. Rather
# than searching for zeta by bisection, it is found exactly.
#
# The continuous sample quantiles of `stats::quantile()` (types 4 to 9)
# interpolate linearly between order statistics, with the quantile at
# probability p found at position h(p) = a p + d among the sorted draws
# (positions below 1 or above R give the smallest or largest draw):
#
#   type 4: a = R,       d = 0
#   type 5: a = R,       d = 1/2
#   type 6: a = R + 1,   d = 0
#   type 7: a = R - 1,   d = 1
#   type 8: a = R + 1/3, d = 1/3
#   type 9: a = R + 1/4, d = 3/8
#
# A draw whose tied values in its column occupy positions lo to hi is above
# the lower endpoint exactly when h(zeta) <= hi and below the upper endpoint
# exactly when h(1 - zeta) >= lo, i.e., when a zeta <= min(hi - d, a + d - lo).
# Calling the right side the draw's "number" in that column, a draw is inside
# the band when a zeta is at most its smallest number across columns, so a
# zeta is an order statistic of these smallest numbers and the band needs only
# two ranks per column and one partial sort.
#
# Everything is computed on the scale of a zeta rather than zeta, which keeps
# the binding draw exactly on its endpoint: its position is a whole number,
# so the endpoint is that draw itself rather than an interpolation that can
# land a rounding error inside it.

.quantile_coefs <- function(R, type) {
  switch(as.character(type),
         "4" = c(a = R, d = 0),
         "5" = c(a = R, d = 1 / 2),
         "6" = c(a = R + 1, d = 0),
         "7" = c(a = R - 1, d = 1),
         "8" = c(a = R + 1 / 3, d = 1 / 3),
         "9" = c(a = R + 1 / 4, d = 3 / 8))
}

# The parts of the draws needed for inference: which columns do not vary
# (relative to the largest range among the columns, so that the location of
# one column cannot hide the variation in another), the sorted columns, and
# each draw's smallest number across the columns that vary, sorted
.perc_setup <- function(draws, quantile_type) {
  R <- nrow(draws)
  coefs <- .quantile_coefs(R, quantile_type)

  ranges <- apply(draws, 2L, max) - apply(draws, 2L, min)
  zero <- ranges <= sqrt(.Machine$double.eps) * max(ranges)

  sorted <- apply(draws, 2L, sort)
  dim(sorted) <- dim(draws)

  nums <- NULL

  if (sum(!zero) > 1L) {
    nums <- draws[, !zero, drop = FALSE] |>
      .draw_nums(coefs) |>
      sort()
  }

  list(R = R, coefs = coefs, zero = zero, sorted = sorted, nums = nums)
}

# The largest value of a zeta at which a draw (or null value) at positions
# `lo` to `hi` of its column is inside that column's equal-tailed percentile
# interval: min(hi - d, a + d - lo). Every such number is a multiple of 1/24
# when the positions are whole, since d and a + d are for every type, but d
# and a + d are not always representable (they are thirds for type 8), and
# computing hi - d and (a + d) - lo directly leaves two numbers that are
# equal in exact arithmetic a rounding error apart. That error is relative to
# the number of draws rather than to the number, so no tolerance relative to
# the number can remove it, and it would split a tie between draws (or between
# a draw and a null value equal to a draw). The numbers are therefore computed
# in units of 1/24, in which d and a + d are whole and the arithmetic is exact
# for whole positions, and divided by 24 at the end, so that equal numbers are
# identical.
.pos_num <- function(lo, hi, coefs) {
  d24 <- round(24 * coefs[["d"]])
  ad24 <- round(24 * (coefs[["a"]] + coefs[["d"]]))

  pmin(24 * hi - d24, ad24 - 24 * lo) / 24
}

# A number recomputed from a probability (e.g., a pointwise p-value) is off by
# an ulp or two, so values within rounding error of a multiple of 1/24 are set
# to it exactly, as the numbers of the draws are (see .pos_num()). Here the
# error is relative to the number itself.
.snap_num <- function(x) {
  x24 <- 24 * x
  near <- abs(x24 - round(x24)) <= 64 * .Machine$double.eps * abs(x24)

  x[near] <- round(x24[near]) / 24

  x
}

# For each draw, the largest value of a zeta at which it is inside the
# equal-tailed percentile intervals of every column
.draw_nums <- function(draws, coefs) {
  R <- nrow(draws)

  lo <- apply(draws, 2L, rank, ties.method = "min")
  hi <- apply(draws, 2L, rank, ties.method = "max")
  dim(lo) <- dim(hi) <- dim(draws)

  num <- .pos_num(lo, hi, coefs)

  # The minimum of each row
  num[cbind(seq_len(R), max.col(-num, ties.method = "first"))]
}

# The value of a zeta for the band at `conf_level`: the largest at which at
# least ceiling(conf_level * R) draws are inside (the small offset keeps
# conf_level * R from rounding up past a whole number), but never larger than
# the pointwise value, so that simultaneous intervals are never narrower than
# pointwise ones (as in Algorithm 2, whose search is confined to
# zeta <= alpha / 2)
.calibrated_num <- function(perc, conf_level) {
  pointwise <- perc$coefs[["a"]] * (1 - conf_level) / 2

  if (is_null(perc$nums)) {
    return(pointwise)
  }

  R <- perc$R

  m <- ceiling(conf_level * R - sqrt(.Machine$double.eps))
  m <- min(max(m, 1L), R)

  # The mth largest of the sorted numbers
  min(perc$nums[R - m + 1L], pointwise)
}

# The quantiles of each sorted column at position `h`, interpolating linearly
# as stats::quantile() does. A position within rounding error of a whole
# number is taken to be that number, so the quantile is that order statistic
# exactly.
.quantile_at <- function(sorted, h) {
  R <- nrow(sorted)

  h <- min(max(h, 1), R)

  hr <- round(h)

  if (abs(h - hr) <= 64 * .Machine$double.eps * h) {
    h <- hr
  }

  j <- floor(h)
  g <- h - j

  if (g == 0) {
    return(sorted[j, ])
  }

  q <- (1 - g) * sorted[j, ] + g * sorted[j + 1L, ]

  same <- sorted[j, ] == sorted[j + 1L, ]
  q[same] <- sorted[j, same]

  q
}

# Percentile intervals: the quantiles of each column at the positions of a
# zeta and 1 - zeta, with a zeta calibrated when `simultaneous = TRUE`
.perc_ci <- function(spec, conf_level, simultaneous) {
  perc <- spec$perc
  a <- perc$coefs[["a"]]
  d <- perc$coefs[["d"]]

  pointwise <- a * (1 - conf_level) / 2

  num <- {
    if (simultaneous) .calibrated_num(perc, conf_level)
    else pointwise
  }

  level <- {
    if (num < pointwise) 1 - 2 * num / a
    else conf_level
  }

  # The positions of the endpoints, num + d and (a + d) - num, computed in
  # units of 1/24 so that they are whole when they should be (see .pos_num())
  d24 <- round(24 * d)
  ad24 <- round(24 * (a + d))

  list(ci = cbind(.quantile_at(perc$sorted, (24 * num + d24) / 24),
                  .quantile_at(perc$sorted, (ad24 - 24 * num) / 24)),
       pointwise_level = level)
}

# The largest value of a zeta at which `null` is inside the equal-tailed
# percentile interval of the sorted column `s`, inverting the quantile
# function directly; -Inf when `null` is outside the range of the draws. When
# `null` is between two draws, it is found at a single position. When it
# equals one or more draws, it is the lower endpoint up to the last position of
# those draws and the upper endpoint from the first, as for a draw itself.
.null_num <- function(s, null, coefs) {
  R <- length(s)

  if (null < s[1L] || null > s[R]) {
    return(-Inf)
  }

  n_le <- findInterval(null, s)
  n_lt <- findInterval(null, s, left.open = TRUE)

  if (n_le > n_lt) {
    h_lo <- n_le
    h_hi <- n_lt + 1
  }
  else {
    h_lo <- h_hi <- n_le + (null - s[n_le]) / (s[n_le + 1L] - s[n_le])
  }

  .pos_num(h_hi, h_lo, coefs)
}

# Percentile p-values. The pointwise p-value is the smallest 1 - level at
# which the pointwise interval excludes the null, 2 * zeta0 for zeta0 the
# largest tail probability at which the null is inside. The band at a level L
# excludes the null in a column exactly when its zeta exceeds that column's
# zeta0, which happens when more than a proportion L of the draws have larger
# numbers, so the simultaneous p-value is the proportion of draws whose
# numbers are at most a zeta0, or the pointwise p-value if that is larger
# (since the band's zeta is never larger than the pointwise one). Columns that
# do not vary, and those with `NA` nulls, get `NA` p-values.
.perc_p_value <- function(spec, null, simultaneous) {
  perc <- spec$perc
  a <- perc$coefs[["a"]]

  p <- rep.int(NA_real_, spec$k)

  ok <- !perc$zero & !is.na(null)

  if (!any(ok)) {
    return(p)
  }

  num0 <- vapply(which(ok), function(j) {
    .null_num(perc$sorted[, j], null[j], perc$coefs)
  }, numeric(1L))

  p[ok] <- pmin(1, pmax(0, 2 * num0 / a))

  if (simultaneous && !is_null(perc$nums)) {
    p[ok] <- pmax(p[ok], findInterval(num0, perc$nums) / perc$R)
  }

  p
}
