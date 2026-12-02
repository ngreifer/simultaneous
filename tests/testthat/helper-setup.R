# A regression of fuel efficiency on a cubic in car weight, the predictions
# along a grid of weights, and their covariance matrix, which is singular
# (rank 5) because the predictions are linear in the five coefficients
curve_setup <- function(n = 20L) {
  fit <- lm(mpg ~ poly(wt, 3) + hp, data = mtcars)

  nd <- data.frame(wt = seq(1.5, 5.5, length.out = n),
                   hp = mean(mtcars$hp))
  X <- model.matrix(delete.response(terms(fit)), data = nd)

  list(fit = fit,
       X = X,
       est = drop(X %*% coef(fit)),
       V = X %*% vcov(fit) %*% t(X),
       df = df.residual(fit))
}

# `n` draws from the multivariate normal distribution with mean `mu` and
# covariance matrix `V`, which can be singular, one row per draw
rmvn <- function(n, mu, V) {
  e <- eigen(V, symmetric = TRUE)
  A <- e$vectors * rep(sqrt(pmax(e$values, 0)), each = nrow(V))

  Z <- matrix(rnorm(n * nrow(V)), nrow = n)

  Z %*% t(A) + rep(mu, each = n)
}

# The number of rows of `draws` inside every interval in `ci`
n_inside <- function(draws, ci) {
  above <- draws >= rep(ci[, 1L], each = nrow(draws))
  below <- draws <= rep(ci[, 2L], each = nrow(draws))

  sum(rowSums(above & below) == ncol(draws))
}

# The `level` quantile of max_j |T_j| for T multivariate normal (or t) with
# covariance matrix `V`, by brute-force simulation
brute_crit <- function(V, level = .95, df = Inf, n = 2e5) {
  Z <- rmvn(n, rep(0, nrow(V)), stats::cov2cor(V))

  m <- apply(abs(Z), 1L, max)

  if (is.finite(df)) {
    m <- m / sqrt(rchisq(n, df) / df)
  }

  unname(quantile(m, level))
}
