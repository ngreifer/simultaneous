# Wald (multivariate t or normal) sup-t inference
#
# The simultaneous critical value is the `conf_level` quantile of
# max_j |T_j| for T multivariate t (or normal) with the correlation matrix of
# the estimates, and simultaneous p-values are tail probabilities of the same
# variable.
#
# Estimates along a curve are usually linear in a few model coefficients, so
# their correlation matrix often has a rank r far below its dimension k (e.g.,
# 12 for 306 estimates). T can then be written as L u / sqrt(W / df) with L a
# k x r factor of the correlation matrix with unit-length rows, u standard
# normal in r dimensions, and W chi-squared with df degrees of freedom.
# Writing u = R theta, with theta uniform on the unit sphere and R^2
# chi-squared with r degrees of freedom independent of it,
# max_j |T_j| = R m(theta) / sqrt(W / df) with m(theta) = max_j |l_j' theta|.
# Given theta, the probability that this exceeds c is the probability that an
# F(r, df) variable exceeds c^2 / (r m(theta)^2), or, when df is infinite,
# that a chi-squared variable with r degrees of freedom exceeds
# c^2 / m(theta)^2. The tail probability is the mean of these over the
# directions theta.
#
# With rank 2, the directions are the points of a circle, and the mean over
# them is a one-dimensional integral that is computed to machine precision by
# quadrature (see .r2_tail()). With higher ranks, it is the mean over
# simulated directions (see .sim_extend()). This is exact apart from Monte
# Carlo error, which is much smaller than that of simulating T directly
# because R and W are integrated analytically, and it stays accurate for small
# tail probabilities, which the conditional probabilities carry even when no
# simulated T would exceed c.
#
# mvtnorm is not used. Its Genz-Bretz integration over all k estimates has an
# absolute error of about 1e-5 at best (and more than it reports when the
# estimates are highly correlated), which is large relative to a small tail
# probability: against exact values for equicorrelated estimates, the p-values
# near 1e-4 of mvtnorm::pmvt() were off by up to 60% for 3 to 10 estimates
# with correlations of .5 to .99, and the critical values of mvtnorm::qmvt()
# were off by up to .1 at a confidence level of .999 and .2 at .9999. It is
# exact for two estimates, where the quadrature here agrees with it to 14
# digits, and it is slow or fails for many estimates or singular matrices (in
# adrftools, for 306 estimates, mvtnorm::qmvt() took 18 s with a standard
# error of about .005). Measured here for the simulation, against the same
# exact values over correlations of .2 to .99 and confidence levels of .9 to
# .9999: critical values within 2e-4 for 3 estimates, 8e-4 for 5, and .002 for
# 10; p-values down to 1e-8 within .15% for 3 estimates, 1% for 5, and 6% for
# 10.

# Settings of the simulation. Directions are drawn until the Monte Carlo
# standard error is at most its target or the largest number allowed has been
# drawn (see .sim_n_max()). The target is `.sim_crit_se` for a critical value
# and max(.sim_p_se_abs, .sim_p_se_rel * p) for a p-value p, so small p-values
# are estimated with small absolute error and large ones (whose exact value
# matters little) are not estimated more precisely than needed. With ranks up
# to `.sim_tail_max_rank`, for which the simulation is accurate far into the
# tail, the target for a p-value is also at most `.sim_p_se_tail * p`, so that small p-values
# have small relative error too, and a p-value whose standard error is still
# more than `.sim_p_se_bonf * p` when the directions run out is replaced by
# its Bonferroni bound.
.sim_crit_se <- 1e-3
.sim_p_se_abs <- 1e-4
.sim_p_se_rel <- .005
.sim_p_se_tail <- .05
.sim_p_se_bonf <- .1

# The largest number of directions is chosen so that the entries of L theta
# number about `.sim_max_work`, within these limits
.sim_max_work <- 4e9
.sim_max_min <- 1e6
.sim_max_max <- 1e7

# The number of directions drawn first is chosen so that the entries of
# L theta number about `.sim_start_work`, within these limits
.sim_start_work <- 1e8
.sim_start_min <- 5e4
.sim_start_max <- 2e5

# The number of directions drawn at once is chosen so that each chunk of
# L theta has about this many entries
.sim_chunk_size <- 1e6

# The directions are drawn in this many replicates, whose separate estimates
# give the Monte Carlo standard error (see .sim_extend())
.sim_reps <- 8L

# The values of m(theta) are summarized in this many bins of equal width on
# (0, 1] (see .sim_extend())
.sim_bins <- 2048L

# The directions are quasi-random rather than random when the rank is at most
# `.qmc_max_rank` and the effective rank is at most `.qmc_max_eff_rank` (see
# .use_qmc())
.qmc_max_rank <- 128L
.qmc_max_eff_rank <- 32

# The largest rank for which the simulation is relied on for estimates far
# from the null (see .sup_t_p())
.sim_tail_max_rank <- 12L

# A simultaneous p-value lies between the pointwise p-value and its Bonferroni
# bound, so when these are within this distance and the rank is above
# `.sim_tail_max_rank`, the bound is used (see .sup_t_p())
.bonf_tol <- 1e-4

# Eigenvalues of the correlation matrix at most this proportion of the largest
# are treated as zero. Numerical noise in the eigenvalues of a singular matrix
# is around k * .Machine$double.eps of the largest, far below this, and
# dropping the components that remain changes each row of the factor by an
# angle of order 1e-5 or less.
.rank_tol <- 1e-9

# The parts of a covariance matrix needed for inference: the standard errors,
# which estimates have none (relative to the largest), and, when at least two
# estimates vary, the correlation matrix of those estimates and a factor of it
.wald_setup <- function(vcov) {
  se <- sqrt(pmax(diag(vcov), 0))

  zero <- se <= sqrt(.Machine$double.eps) * max(se)

  out <- list(se = se, zero = zero, corr = NULL, L = NULL)

  if (sum(!zero) > 1L) {
    out$corr <- stats::cov2cor(vcov[!zero, !zero, drop = FALSE])
    out$L <- .corr_factor(out$corr)
  }

  out
}

# A factor L of a correlation matrix with tcrossprod(L) equal to it after
# dropping eigenvalues at most `.rank_tol` of the largest, with its rows
# rescaled to unit length so that each implied variance is 1
.corr_factor <- function(corr) {
  es <- eigen(corr, symmetric = TRUE)
  ev <- es$values

  if (ev[length(ev)] < -sqrt(.Machine$double.eps) * ev[1L]) {
    arg::err("{.arg vcov} must be positive semidefinite")
  }

  keep <- ev > .rank_tol * ev[1L]

  L <- es$vectors[, keep, drop = FALSE] *
    rep(sqrt(ev[keep]), each = nrow(corr))

  L / sqrt(rowSums(L^2))
}

# The nodes and weights of the Gauss-Legendre rule with `n` nodes on [-1, 1],
# from the eigenvalues and eigenvectors of its Jacobi matrix
.gauss_legendre <- function(n) {
  i <- seq_len(n - 1L)
  b <- i / sqrt(4 * i^2 - 1)

  J <- matrix(0, n, n)
  J[cbind(i, i + 1L)] <- b
  J[cbind(i + 1L, i)] <- b

  es <- eigen(J, symmetric = TRUE)

  list(x = es$values, w = 2 * es$vectors[1L, ]^2)
}

.gl_rule <- .gauss_legendre(16L)

# With rank 2, the rows of L are points on the unit circle, and m(theta) at
# the angle of theta is the cosine of its distance to the nearest row (taking
# angles modulo pi, since a row and its negative give the same absolute
# value). The circle is therefore divided into the gaps between adjacent rows,
# and within a gap of width w, m is cos(t) for t the distance to the nearer
# end, which runs from 0 to w / 2 and back. This returns the half-widths w / 2
# of the gaps, which sum to pi / 2.
.r2_half_gaps <- function(L) {
  a <- sort(atan2(L[, 2L], L[, 1L]) %% pi)

  gaps <- diff(c(a, a[1L] + pi))

  gaps[gaps > 0] / 2
}

# P(max_j |T_j| > crit) with rank 2, with `h` from .r2_half_gaps(): the mean
# over the circle of the probability given the direction, which is
# exp(-crit^2 / (2 m^2)) for the normal distribution and
# (1 + crit^2 / (df m^2))^(-df / 2) for the t distribution (the upper tails of
# the chi-squared distribution with 2 degrees of freedom and of the F
# distribution with 2 and df). The integral over each half-gap is computed
# with Gauss-Legendre quadrature on panels narrow enough to resolve the
# integrand, which, as a function of the angle, is close to a normal density
# with standard deviation sqrt(1 / crit^2 + 1 / df).
.r2_tail <- function(crit, h, df) {
  # So far out that even the pointwise tail probability is 0
  if (.p_t(crit, df, lower.tail = FALSE) == 0) {
    return(0)
  }

  width_max <- min(pi / 16, 4 * sqrt(1 / max(crit, 1)^2 + 1 / df))

  n_panels <- pmax(1L, ceiling(h / width_max))
  width <- rep(h / n_panels, n_panels)
  start <- (sequence(n_panels) - 1) * width

  # One row per panel, one column per node
  m2 <- cos(outer(width / 2, .gl_rule$x + 1) + start)^2

  g <- {
    if (is.finite(df)) (1 + crit^2 / (df * m2))^(-df / 2)
    else exp(-crit^2 / (2 * m2))
  }

  2 * sum(drop(g %*% .gl_rule$w) * width / 2) / pi
}

# The critical value with rank 2: the root of the difference between the tail
# probability and `alpha`
.r2_crit <- function(alpha, L, df, lower, upper) {
  h <- .r2_half_gaps(L)

  excess <- function(cr) {
    .r2_tail(cr, h, df) - alpha
  }

  # Outside the bounds only through rounding error
  if (excess(lower) <= 0) {
    return(lower)
  }

  if (excess(upper) >= 0) {
    return(upper)
  }

  stats::uniroot(excess, interval = c(lower, upper),
                 tol = 1e-12)$root
}

# The sup-t critical value for the estimates that vary. With a single
# dimension, every T_j is the same t variable up to sign, so the pointwise
# critical value is exact. Otherwise, the critical value lies between the
# pointwise and Bonferroni critical values; it is computed exactly with rank 2
# and by simulation otherwise.
.sup_t_crit <- function(conf_level, wald, df) {
  alpha <- 1 - conf_level
  L <- wald$L
  k <- nrow(L)
  r <- ncol(L)

  if (r == 1L) {
    return(.q_t(alpha / 2, df, lower.tail = FALSE))
  }

  lower <- .q_t(alpha / 2, df, lower.tail = FALSE)
  upper <- .q_t(alpha / (2 * k), df, lower.tail = FALSE)

  crit <- {
    if (r == 2L) .r2_crit(alpha, L, df, lower, upper)
    else .sim_crit(alpha, L, df, lower, upper)
  }

  min(max(crit, lower), upper)
}

# The `i`th elements of the radical-inverse (van der Corput) sequence in base
# `b`: the digits of i in base b, reflected about the radix point
.radical_inverse <- function(i, b) {
  x <- numeric(length(i))
  f <- 1

  while (any(i > 0)) {
    f <- f / b
    x <- x + f * (i %% b)
    i <- i %/% b
  }

  x
}

# The number of directions per replicate drawn first for a factor L
.sim_n_start <- function(L) {
  n <- min(.sim_start_max, max(.sim_start_min, .sim_start_work / length(L)))

  ceiling(n / .sim_reps)
}

# The largest number of directions in all drawn for a factor L
.sim_n_max <- function(L) {
  min(.sim_max_max, max(.sim_max_min, .sim_max_work / length(L)))
}

# The first `n` primes, the bases of the Halton sequence
.first_primes <- function(n) {
  p <- 2:(max(20, ceiling(1.3 * n * log(n + 1))))
  i <- 1L

  while (p[i]^2 <= p[length(p)]) {
    p <- p[p == p[i] | p %% p[i] != 0]
    i <- i + 1L
  }

  p[seq_len(n)]
}

.qmc_primes <- .first_primes(.qmc_max_rank)

# Whether quasi-random directions are used for a factor L. A Halton sequence
# is most even in its first dimensions, and the columns of L are in order of
# decreasing eigenvalue, so the sequence helps when a few eigenvalues account
# for most of their sum, however many there are, as for estimates along a
# curve or highly correlated estimates. This is measured by the effective
# rank, (sum of the eigenvalues)^2 / (sum of their squares), computed from the
# squared lengths of the columns of L, which are proportional to the
# eigenvalues up to the rescaling of the rows.
#
# Measured as the standard deviation of the tail probability at the 95%
# critical value over repeated runs, relative to that of the same number of
# random directions: for average dose-response functions from adrftools at
# 201 points (logit, probit, and Poisson models with 60 to 103 coefficients;
# ranks 19 to 38, effective ranks under 5), 2 to 4.4 times smaller; for a
# spline curve of rank 60, 2.3 to 2.9 times smaller; for 30 to 100 estimates
# with a common correlation of .5 or .9 (effective ranks under 4), .9 to 7
# times smaller. With independent estimates, all of whose dimensions matter
# equally, it was 1.1 to 2.5 times smaller for 30 but 2 to 5 times larger for
# 45 to 100, so the sequence is not used when the effective rank is high.
.use_qmc <- function(L) {
  if (ncol(L) > .qmc_max_rank) {
    return(FALSE)
  }

  ev <- colSums(L^2)

  sum(ev)^2 / sum(ev^2) <= .qmc_max_eff_rank
}

# An empty simulation for a factor L. With quasi-random directions, each
# replicate has its own random shift.
.sim_new <- function(L) {
  r <- ncol(L)
  qmc <- .use_qmc(L)

  shifts <- NULL

  if (qmc) {
    shifts <- matrix(stats::runif(.sim_reps * r), nrow = .sim_reps)
  }

  list(tL = t(L),
       qmc = qmc,
       shifts = shifts,
       n = 0,
       counts = matrix(0, nrow = .sim_reps, ncol = .sim_bins),
       sums = numeric(.sim_bins))
}

# Adds `n_new` directions theta, uniform on the unit sphere, to each replicate
# of a simulation, keeping only a summary of m(theta) = max_j |l_j' theta|.
#
# Directions are standard normal vectors scaled to unit length. When
# .use_qmc() allows, the normal vectors are the normal quantiles of a
# Halton sequence rather than random draws: the sequence fills the unit cube
# more evenly than random points, so the mean over it converges faster (its
# error was 4 to 40 times smaller than that of the same number of random
# directions with ranks 3 to 6, and 1.4 to 9 times smaller with rank 10). Each
# replicate adds its own uniform random shift to the sequence, modulo 1, which
# makes its estimate unbiased, and the replicates' estimates differ only
# through their shifts, so their standard deviation gives the standard error
# of their mean. Otherwise, the replicates are independent sets of random
# directions. The sequence
# continues where it left off when directions are added.
#
# The tail probability depends on a direction only through m(theta), and it is
# a smooth function of it, so the values of m(theta) are summarized by the
# number of each replicate's values in each of `.sim_bins` bins of equal width
# on (0, 1] and the mean of all the values in each bin. Evaluating a tail
# probability then costs one distribution function call per occupied bin
# rather than one per direction, which makes the directions cheap enough to
# draw many of them. Replacing the values in a bin by their mean is exact to
# first order; the relative error is about (crit^2 * w)^2 / 24 for bins of
# width w with the normal distribution (2e-6 for a critical value of 4), and
# smaller with the t distribution.
.sim_extend <- function(sim, n_new) {
  r <- nrow(sim$tL)
  k <- ncol(sim$tL)

  chunk <- max(100L, floor(.sim_chunk_size / k))

  done <- 0

  while (done < n_new) {
    b <- min(chunk, n_new - done)

    if (sim$qmc) {
      i <- sim$n + done + seq_len(b)

      H <- vapply(.qmc_primes[seq_len(r)], function(p) {
        .radical_inverse(i, p)
      }, numeric(b))

      dim(H) <- c(b, r)
    }

    for (j in seq_len(.sim_reps)) {
      if (sim$qmc) {
        U <- H + rep(sim$shifts[j, ], each = b)
        U <- U - floor(U)

        # Strictly inside (0, 1) so that the normal quantiles are finite
        U[U < .Machine$double.eps] <- .Machine$double.eps
        U[U > 1 - .Machine$double.eps] <- 1 - .Machine$double.eps

        Z <- stats::qnorm(U)
      }
      else {
        Z <- matrix(stats::rnorm(b * r), nrow = b, ncol = r)
      }

      Z <- Z / sqrt(rowSums(Z^2))

      # One row per direction; the largest absolute value in each row
      A <- abs(Z %*% sim$tL)
      m <- A[cbind(seq_len(b), max.col(A, ties.method = "first"))]

      bin <- pmin(.sim_bins, floor(m * .sim_bins) + 1L)

      sim$counts[j, ] <- sim$counts[j, ] + tabulate(bin, nbins = .sim_bins)

      bin_sums <- rowsum(m, bin)
      occupied <- as.integer(rownames(bin_sums))

      sim$sums[occupied] <- sim$sums[occupied] + bin_sums[, 1L]
    }

    done <- done + b
  }

  sim$n <- sim$n + n_new

  sim
}

# The summary of a simulation used to evaluate tail probabilities: the mean of
# m(theta) in each occupied bin and each replicate's proportion of directions
# in it (one row per replicate)
.sim_summary <- function(sim) {
  total <- colSums(sim$counts)
  occupied <- which(total > 0)

  list(m = sim$sums[occupied] / total[occupied],
       w = sim$counts[, occupied, drop = FALSE] / sim$n,
       n = sim$n * .sim_reps)
}

# P(max_j |T_j| > crit) given each direction, with `m` the values of m(theta)
.tail_given_dir <- function(crit, m, r, df) {
  if (is.finite(df)) stats::pf(crit^2 / (r * m^2), r, df, lower.tail = FALSE)
  else stats::pchisq(crit^2 / m^2, r, lower.tail = FALSE)
}

# The estimate of P(max_j |T_j| > crit) from a simulation summary, the mean of
# the replicates' estimates, and its Monte Carlo standard error
.sim_eval <- function(sim_summary, crit, r, df) {
  est <- drop(sim_summary$w %*% .tail_given_dir(crit, sim_summary$m, r, df))

  c(mean(est), stats::sd(est) / sqrt(length(est)))
}

# The derivative of the estimated tail probability with respect to `crit`,
# with its sign reversed
.sim_slope <- function(sim_summary, crit, r, df) {
  m <- sim_summary$m

  d <- {
    if (is.finite(df)) stats::df(crit^2 / (r * m^2), r, df) * 2 * crit / (r * m^2)
    else stats::dchisq(crit^2 / m^2, r) * 2 * crit / m^2
  }

  sum(colMeans(sim_summary$w) * d)
}

# The number of directions per replicate to add to a simulation with `n`
# directions in all, of at most `n_max`, so that a standard error `ratio`
# times its target reaches it, with a margin, assuming the error falls with
# the square root of the number of directions (it falls faster with
# quasi-random directions)
.sim_n_more <- function(n, ratio, n_max) {
  n_total <- min(n_max, ceiling(1.1 * n * ratio^2))

  ceiling((n_total - n) / .sim_reps)
}

# The critical value by simulation: the root of the difference between the
# estimated tail probability and `alpha`. Directions are added until the
# Monte Carlo standard error of the root, that of the tail probability divided
# by its derivative, is small enough.
.sim_crit <- function(alpha, L, df, lower, upper) {
  r <- ncol(L)
  n_max <- .sim_n_max(L)

  sim <- .sim_new(L) |>
    .sim_extend(.sim_n_start(L))

  repeat {
    sim_summary <- .sim_summary(sim)

    excess <- function(cr) {
      .sim_eval(sim_summary, cr, r, df)[1L] - alpha
    }

    # Outside the bounds only through Monte Carlo error
    if (excess(lower) <= 0) {
      return(lower)
    }

    if (excess(upper) >= 0) {
      return(upper)
    }

    crit <- stats::uniroot(excess, interval = c(lower, upper),
                           tol = 1e-8)$root

    se <- .sim_eval(sim_summary, crit, r, df)[2L] /
      .sim_slope(sim_summary, crit, r, df)

    if (se <= .sim_crit_se || sim_summary$n >= n_max) {
      break
    }

    sim <- .sim_extend(sim, .sim_n_more(sim_summary$n, se / .sim_crit_se,
                                        n_max))
  }

  crit
}

# P(max_j |T_j| >= |z|) for each value of `z`, the test statistics of the
# estimates that vary. The p-value is a decreasing function of |z|, so it is
# computed once per distinct value and made monotone. It lies between the
# pointwise p-value and its Bonferroni bound. With rank 2, it is computed
# exactly. Otherwise, the simulation is used, and the Bonferroni bound
# replaces a p-value the simulation cannot estimate well, which happens for
# estimates far from the null when the rank is high: their tail probability
# is determined by the directions near the rows of L, of which the simulation
# then has few, whether they are random or quasi-random. With ranks up to
# `.sim_tail_max_rank`, for which the simulation is accurate far into the tail
# (a relative error of about .001 for a p-value of 1e-10 with rank 3, and .05
# with rank 10), the bound is used only when the simulation's own standard
# error is large relative to the p-value. With higher ranks, the standard
# error is itself unreliable in the tail (for a statistic of 5.5, the relative
# error was 8% to 40% with ranks 19 to 38), so the bound is used whenever it
# is within `.bonf_tol` of the pointwise p-value.
.sup_t_p <- function(z, wald, df) {
  L <- wald$L
  k <- nrow(L)
  r <- ncol(L)

  az <- abs(z)
  u <- sort(unique(az))

  if (r == 1L) {
    p <- 2 * .p_t(u, df, lower.tail = FALSE)

    return(p[match(az, u)])
  }

  p_point <- 2 * .p_t(u, df, lower.tail = FALSE)
  p_bonf <- pmin(1, k * p_point)

  if (r == 2L) {
    h <- .r2_half_gaps(L)

    p <- vapply(u, .r2_tail, numeric(1L), h = h, df = df)
  }
  else if (r <= .sim_tail_max_rank) {
    out <- .sim_tail(u, L, df)

    p <- out$p

    unreliable <- out$se > .sim_p_se_bonf * p

    p[unreliable] <- p_bonf[unreliable]
  }
  else {
    p <- p_bonf

    todo <- which(p_bonf - p_point > .bonf_tol)

    if (!is_null(todo)) {
      p[todo] <- .sim_tail(u[todo], L, df)$p
    }
  }

  p <- pmin(pmax(p, p_point), p_bonf)

  p <- rev(cummax(rev(p)))

  p[match(az, u)]
}

# P(max_j |T_j| >= u) for each value of `u` by simulation, and its Monte Carlo
# standard error, with L a factor of the correlation matrix from
# .corr_factor(). The same directions are used for every value of `u`, and
# directions are added until the standard error of every p-value is at most
# its target.
.sim_tail <- function(u, L, df) {
  r <- ncol(L)
  n_max <- .sim_n_max(L)

  sim <- .sim_new(L) |>
    .sim_extend(.sim_n_start(L))

  repeat {
    sim_summary <- .sim_summary(sim)

    out <- vapply(u, function(.u) {
      .sim_eval(sim_summary, .u, r, df)
    }, numeric(2L))

    p <- out[1L, ]
    se <- out[2L, ]

    target <- {
      if (r <= .sim_tail_max_rank) pmax(.sim_p_se_rel * p, pmin(.sim_p_se_abs, .sim_p_se_tail * p))
      else pmax(.sim_p_se_rel * p, .sim_p_se_abs)
    }

    # A p-value of 0 has no error to reduce
    ratio <- max(0, (se / target)[target > 0])

    if (ratio <= 1 || sim_summary$n >= n_max) {
      break
    }

    sim <- .sim_extend(sim, .sim_n_more(sim_summary$n, ratio, n_max))
  }

  list(p = p, se = se)
}

# The critical value, which is the sup-t critical value when
# `simultaneous = TRUE` and at least two estimates vary, and the pointwise
# level it corresponds to
.wald_crit <- function(spec, conf_level, simultaneous) {
  wald <- spec$wald
  df <- spec$df

  if (!simultaneous || is_null(wald$L)) {
    return(list(crit = .q_t((1 - conf_level) / 2, df, lower.tail = FALSE),
                pointwise_level = conf_level))
  }

  crit <- .sup_t_crit(conf_level, wald, df)

  list(crit = crit,
       pointwise_level = 1 - 2 * .p_t(crit, df, lower.tail = FALSE))
}

# Wald intervals: the estimates plus and minus `crit` standard errors
.wald_ci <- function(spec, conf_level, simultaneous) {
  out <- .wald_crit(spec, conf_level, simultaneous)

  out$ci <- cbind(spec$estimate - out$crit * spec$wald$se,
                  spec$estimate + out$crit * spec$wald$se)

  out
}

# Wald p-values: the test statistics of the estimates that vary, referred to
# the distribution of max_j |T_j| when `simultaneous = TRUE` and at least two
# estimates vary. Estimates that do not vary, and those with `NA` nulls, get
# `NA` p-values.
.wald_p_value <- function(spec, null, simultaneous) {
  wald <- spec$wald
  df <- spec$df

  p <- rep.int(NA_real_, spec$k)

  z <- (spec$estimate - null) / wald$se

  ok <- !wald$zero & !is.na(z)

  if (!any(ok)) {
    return(p)
  }

  p[ok] <- {
    if (simultaneous && !is_null(wald$L)) .sup_t_p(z[ok], wald, df)
    else 2 * .p_t(abs(z[ok]), df, lower.tail = FALSE)
  }

  p
}
