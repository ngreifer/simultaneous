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
# c^2 / m(theta)^2. The tail probability is the mean of these over random
# directions theta. This is exact apart from Monte Carlo error, which is much
# smaller than that of simulating T directly because R and W are integrated
# analytically, and it is much faster than numerical integration over all k
# estimates: in adrftools, for 306 estimates, mvtnorm::qmvt() took 18 s with
# a standard error of about .005, and this took under 1 s with a standard
# error of .001.
#
# For a few estimates whose correlation matrix has full rank,
# mvtnorm::qmvt() and mvtnorm::pmvt() are as fast and more accurate, so they
# are used instead, except that mvtnorm::qmvt() is used only for the normal
# distribution: with finite df, its root search calls the slower multivariate
# t integration so many times that it took 2.9 s for three estimates (a
# standard error of 4e-5), against 0.3 s for the simulation (9e-4). For
# rank-deficient matrices they are much less accurate (a standard error of
# .002 to .006 even for five estimates) or fail. For more estimates, they are
# no more accurate than the simulation and slower: against exact values for
# equicorrelated estimates, mvtnorm::pmvt() had errors of 2e-4 to 8e-4 for 20
# to 50 estimates, as did the simulation, and because its cost is paid once
# per p-value rather than shared by all of them, 60 p-values for 100 and 200
# estimates took about 27 s and 77 s, against 12 s and 19 s for the
# simulation.

# Settings of the Genz-Bretz algorithm used by mvtnorm::qmvt() and
# mvtnorm::pmvt(). With 51 highly correlated estimates, these give p-values
# within about 1e-4 of their exact values.
.mvt_maxpts <- 1e5
.mvt_abseps <- 1e-5

# The largest number of estimates for which mvtnorm::qmvt() and
# mvtnorm::pmvt() are used when their correlation matrix has full rank. Above
# this, they are no more accurate than the simulation and slower.
.mvt_max_dim <- 10L

# Settings of the simulation used for critical values: directions are drawn
# until the Monte Carlo standard error of the critical value is at most
# `.sim_crit_se` or `.sim_max_draws` have been drawn, starting with
# `.sim_start`
.sim_crit_se <- 1e-3
.sim_start <- 2e4

# Settings of the simulation used for p-values (see .sim_tail()): the number
# of directions drawn first, and the target Monte Carlo standard error,
# max(.sim_p_se_abs, .sim_p_se_rel * p) for a p-value p
.sim_start_p <- 1e5
.sim_p_se_abs <- 1e-4
.sim_p_se_rel <- .005

.sim_max_draws <- 1e6

# The number of directions drawn at once is chosen so that each chunk of
# L theta has about this many entries
.sim_chunk_size <- 1e6

# A simultaneous p-value lies between the pointwise p-value and its Bonferroni
# bound, so when these are within this distance, the bound is used
.bonf_tol <- 1e-4

# Eigenvalues of the correlation matrix at most this proportion of the largest
# are treated as zero. Numerical noise in the eigenvalues of a singular matrix
# is around k * .Machine$double.eps of the largest, far below this, and
# dropping the components that remain changes each row of the factor by an
# angle of order 1e-5 or less.
.rank_tol <- 1e-9

# mvtnorm::pmvt() and mvtnorm::qmvt() require integer degrees of freedom (and
# treat 0 as infinite), so finite degrees of freedom are rounded down, which is
# conservative. The simulation uses the same rounding so that simultaneous
# intervals and p-values agree. Degrees of freedom below 1 cannot be rounded
# down, so they are left as they are, and only the simulation, which accepts
# any degrees of freedom, is used with them.
.mvt_df <- function(df) {
  if (!is.finite(df) || df < 1) df
  else floor(df)
}

# Whether mvtnorm can be used: a full-rank correlation matrix of at most
# `.mvt_max_dim` estimates and degrees of freedom it accepts (after .mvt_df())
.use_mvtnorm <- function(L, df) {
  ncol(L) == nrow(L) && nrow(L) <= .mvt_max_dim && (is.infinite(df) || df >= 1)
}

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

# The sup-t critical value for the estimates that vary. With a single
# dimension, every T_j is the same t variable up to sign, so the pointwise
# critical value is exact. Otherwise, the critical value lies between the
# pointwise and Bonferroni critical values.
.sup_t_crit <- function(conf_level, wald, df) {
  alpha <- 1 - conf_level
  L <- wald$L
  k <- nrow(L)
  r <- ncol(L)

  if (r == 1L) {
    return(.q_t(alpha / 2, df, lower.tail = FALSE))
  }

  df <- .mvt_df(df)

  lower <- .q_t(alpha / 2, df, lower.tail = FALSE)
  upper <- .q_t(alpha / (2 * k), df, lower.tail = FALSE)

  crit <- NULL

  if (.use_mvtnorm(L, df) && is.infinite(df)) {
    crit <- .qmvt_crit(conf_level, wald$corr, df)
  }

  if (is_null(crit)) {
    crit <- .sim_crit(alpha, L, df, lower, upper)
  }

  min(max(crit, lower), upper)
}

# The critical value from mvtnorm::qmvt(), or NULL if it fails, in which case
# the simulation is used instead
.qmvt_crit <- function(conf_level, corr, df) {
  crit <- try(mvtnorm::qmvt(conf_level,
                            tail = "both.tails",
                            df = if (is.finite(df)) df else 0,
                            corr = corr,
                            maxpts = .mvt_maxpts,
                            abseps = .mvt_abseps)$quantile,
              silent = TRUE)

  if (inherits(crit, "try-error") || length(crit) != 1L || !is.finite(crit)) {
    return(NULL)
  }

  crit
}

# The critical value by simulation: the root of the difference between the
# tail probability, averaged over random directions, and `alpha`. Directions
# are added until the Monte Carlo standard error of the root is small enough.
.sim_crit <- function(alpha, L, df, lower, upper) {
  r <- ncol(L)

  m <- .sim_sphere_max(L, .sim_start)

  repeat {
    excess <- function(cr) {
      mean(.tail_given_dir(cr, m, r, df)) - alpha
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

    se <- .crit_se(crit, m, r, df)

    if (se <= .sim_crit_se || length(m) >= .sim_max_draws) {
      break
    }

    # Enough further directions to reach the target, with a margin
    n_total <- min(.sim_max_draws,
                   ceiling(1.1 * length(m) * (se / .sim_crit_se)^2))

    m <- c(m, .sim_sphere_max(L, n_total - length(m)))
  }

  crit
}

# `n` draws of m(theta) = max_j |l_j' theta| for directions theta uniform on
# the unit sphere, made in chunks so that only one chunk of L theta is held at
# once. Each direction uses `r` consecutive normal draws, so the directions do
# not depend on the chunk size.
.sim_sphere_max <- function(L, n) {
  r <- ncol(L)
  tL <- t(L)

  chunk <- max(100L, floor(.sim_chunk_size / nrow(L)))

  out <- numeric(n)
  done <- 0L

  while (done < n) {
    b <- min(chunk, n - done)

    U <- matrix(stats::rnorm(r * b), nrow = r, ncol = b)
    U <- U / rep(sqrt(colSums(U^2)), each = r)

    # One row per direction; the largest absolute value in each row
    A <- abs(crossprod(U, tL))

    out[done + seq_len(b)] <- A[cbind(seq_len(b),
                                      max.col(A, ties.method = "first"))]

    done <- done + b
  }

  out
}

# P(max_j |T_j| > crit) given each direction, with `m` the values of m(theta)
.tail_given_dir <- function(crit, m, r, df) {
  if (is.finite(df)) stats::pf(crit^2 / (r * m^2), r, df, lower.tail = FALSE)
  else stats::pchisq(crit^2 / m^2, r, lower.tail = FALSE)
}

# The Monte Carlo standard error of the critical value: that of the estimated
# tail probability divided by the derivative of the tail probability
.crit_se <- function(crit, m, r, df) {
  se_p <- stats::sd(.tail_given_dir(crit, m, r, df)) / sqrt(length(m))

  d_p <- {
    if (is.finite(df)) mean(stats::df(crit^2 / (r * m^2), r, df) * 2 * crit / (r * m^2))
    else mean(stats::dchisq(crit^2 / m^2, r) * 2 * crit / m^2)
  }

  se_p / d_p
}

# P(max_j |T_j| >= |z|) for each value of `z`, the test statistics of the
# estimates that vary. The p-value is a decreasing function of |z|, so it is
# computed once per distinct value and made monotone. It lies between the
# pointwise p-value and its Bonferroni bound, so when these are within
# `.bonf_tol`, the bound is used; this skips the estimates far from the null.
# When the correlation matrix of a few estimates has full rank,
# mvtnorm::pmvt() is used: it is nearly exact for a few estimates (an error of
# about 1e-6 for three or four). Otherwise, the simulation is used, which was
# 2 to 10 times more accurate than mvtnorm::pmvt() for p-values below .05 and
# 10 to 40 times faster when the correlation matrix is singular (see also the
# comment at the top of this file).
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

  df <- .mvt_df(df)

  p_point <- 2 * .p_t(u, df, lower.tail = FALSE)
  p_bonf <- pmin(1, k * p_point)

  p <- p_bonf

  todo <- which(p_bonf - p_point > .bonf_tol)

  if (!is_null(todo)) {
    p_todo <- NULL

    if (.use_mvtnorm(L, df)) {
      p_todo <- .pmvt_tail(u[todo], wald$corr, df)
    }

    if (is_null(p_todo)) {
      p_todo <- .sim_tail(u[todo], L, df)
    }

    p[todo] <- pmin(pmax(p_todo, p_point[todo]), p_bonf[todo])
  }

  p <- rev(cummax(rev(p)))

  p[match(az, u)]
}

# P(max_j |T_j| >= u) for each value of `u` using mvtnorm::pmvt(), or NULL if
# it fails, in which case the simulation is used instead
.pmvt_tail <- function(u, corr, df) {
  k <- nrow(corr)

  p <- try(vapply(u, function(.u) {
    1 - mvtnorm::pmvt(lower = rep.int(-.u, k),
                      upper = rep.int(.u, k),
                      df = if (is.finite(df)) df else 0,
                      corr = corr,
                      maxpts = .mvt_maxpts,
                      abseps = .mvt_abseps)
  }, numeric(1L)), silent = TRUE)

  if (inherits(p, "try-error") || !all(is.finite(p))) {
    return(NULL)
  }

  p
}

# P(max_j |T_j| >= u) for each value of `u` by simulation, with L a factor of
# the correlation matrix from .corr_factor(): the mean over random directions
# of the probability given each direction, as in .sim_crit(). The same
# directions are used for every value of `u`. Directions are added until the
# Monte Carlo standard error of every p-value is at most
# max(.sim_p_se_abs, .sim_p_se_rel * p), so small p-values are estimated with
# small absolute error and large ones (whose exact value matters little) are
# not estimated more precisely than needed, or until `.sim_max_draws` have
# been drawn.
.sim_tail <- function(u, L, df) {
  r <- ncol(L)

  m <- .sim_sphere_max(L, .sim_start_p)

  repeat {
    n <- length(m)

    stats_u <- vapply(u, function(.u) {
      g <- .tail_given_dir(.u, m, r, df)
      c(mean(g), stats::sd(g) / sqrt(n))
    }, numeric(2L))

    p <- stats_u[1L, ]
    se <- stats_u[2L, ]
    target <- pmax(.sim_p_se_abs, .sim_p_se_rel * p)

    if (all(se <= target) || n >= .sim_max_draws) {
      break
    }

    # Enough further directions for the p-value farthest from its target,
    # with a margin
    n_total <- min(.sim_max_draws, ceiling(1.1 * n * max((se / target)^2)))

    m <- c(m, .sim_sphere_max(L, n_total - n))
  }

  p
}

# The critical value, which is the sup-t critical value when
# `simultaneous = TRUE` and at least two estimates vary, and the pointwise
# level it corresponds to, computed with the degrees of freedom the critical
# value was computed with (see .mvt_df())
.wald_crit <- function(spec, conf_level, simultaneous) {
  wald <- spec$wald
  df <- spec$df

  if (!simultaneous || is_null(wald$L)) {
    return(list(crit = .q_t((1 - conf_level) / 2, df, lower.tail = FALSE),
                pointwise_level = conf_level))
  }

  crit <- .sup_t_crit(conf_level, wald, df)

  df_crit <- {
    if (ncol(wald$L) > 1L) .mvt_df(df)
    else df
  }

  list(crit = crit,
       pointwise_level = 1 - 2 * .p_t(crit, df_crit, lower.tail = FALSE))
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
