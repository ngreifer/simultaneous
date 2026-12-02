is_null <- function(x) {length(unclass(x)) == 0L}

`%or%` <- function(x, y) {
  if (is_null(x)) y else x
}

# The quantile function of the t distribution, or of the standard normal
# distribution when `df` is infinite
.q_t <- function(p, df, lower.tail = TRUE) {
  if (is.finite(df)) stats::qt(p, df, lower.tail = lower.tail)
  else stats::qnorm(p, lower.tail = lower.tail)
}

# The distribution function of the t distribution, or of the standard normal
# distribution when `df` is infinite
.p_t <- function(q, df, lower.tail = TRUE) {
  if (is.finite(df)) stats::pt(q, df, lower.tail = lower.tail)
  else stats::pnorm(q, lower.tail = lower.tail)
}
