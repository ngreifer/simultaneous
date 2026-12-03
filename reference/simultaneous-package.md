# simultaneous: Sup-t Simultaneous Confidence Bands and P-Values

Computes sup-t simultaneous confidence intervals for a vector of
estimates, which jointly contain all the true parameter values at the
desired confidence level, and the simultaneous p-values that invert
them. Inference can be based on the covariance matrix of the estimates,
which may be singular, using the multivariate t or normal distribution,
or on a matrix of bootstrap or posterior draws using calibrated
percentile intervals. See Montiel Olea and Plagborg-Møller (2019)
[doi:10.1002/jae.2656](https://doi.org/10.1002/jae.2656) and Zivich et
al. (2026)
[doi:10.1093/aje/kwag174](https://doi.org/10.1093/aje/kwag174) for
details.

## Details

*simultaneous* computes sup-t simultaneous confidence intervals and the
simultaneous p-values that invert them, for use in data analysis and by
other packages. The main functions are
[`simultaneous_ci()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_ci.md)
and
[`simultaneous_p_value()`](https://ngreifer.github.io/simultaneous/reference/simultaneous_p_value.md),
which take a vector of estimates and either their covariance matrix or a
matrix of bootstrap or posterior draws.
[`calibrate_level()`](https://ngreifer.github.io/simultaneous/reference/calibrate_level.md)
and
[`calibrate_p_value()`](https://ngreifer.github.io/simultaneous/reference/calibrate_level.md)
calibrate pointwise intervals and p-values computed by other functions
so that they are simultaneous.

## References

Montiel Olea, J. L., & Plagborg-Møller, M. (2019). Simultaneous
confidence bands: Theory, implementation, and an application to SVARs.
*Journal of Applied Econometrics*, 34(1), 1–17.
[doi:10.1002/jae.2656](https://doi.org/10.1002/jae.2656)

Zivich, P. N., Cole, S. R., Greifer, N., Montoya, L. M., Kosorok, M. R.,
& Edwards, J. K. (2026). Confidence regions for multiple outcomes,
effect modifiers, and other multiple comparisons. *American Journal of
Epidemiology*, 195(11), 2768–2774.
[doi:10.1093/aje/kwag174](https://doi.org/10.1093/aje/kwag174)

## See also

Useful links:

- <https://github.com/ngreifer/simultaneous>

- <https://ngreifer.github.io/simultaneous/>

- Report bugs at <https://github.com/ngreifer/simultaneous/issues>

## Author

**Maintainer**: Noah Greifer <noah.greifer@gmail.com>
([ORCID](https://orcid.org/0000-0003-3067-7154))

Authors:

- Noah Greifer <noah.greifer@gmail.com>
  ([ORCID](https://orcid.org/0000-0003-3067-7154))
