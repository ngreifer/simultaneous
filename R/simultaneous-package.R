#' @keywords internal
#' @details
#' *simultaneous* computes sup-t simultaneous confidence intervals and the simultaneous p-values that invert them, for use in data analysis and by other packages. The main functions are [simultaneous_ci()] and [simultaneous_p_value()], which take a vector of estimates and either their covariance matrix or a matrix of bootstrap or posterior draws. [calibrate_level()] and [calibrate_p_value()] calibrate pointwise intervals and p-values computed by other functions so that they are simultaneous.
#'
#' @references
#' Montiel Olea, J. L., & Plagborg-Møller, M. (2019). Simultaneous confidence bands: Theory, implementation, and an application to SVARs. *Journal of Applied Econometrics*, 34(1), 1–17. \doi{10.1002/jae.2656}
#'
#' Zivich, P. N., Cole, S. R., Greifer, N., Montoya, L. M., Kosorok, M. R., & Edwards, J. K. (2026). Confidence regions for multiple outcomes, effect modifiers, and other multiple comparisons. *American Journal of Epidemiology*, 195(11), 2768–2774. \doi{10.1093/aje/kwag174}
"_PACKAGE"
