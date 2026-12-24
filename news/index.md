# Changelog

## flexhaz 0.6.0

This version corrects several results that were wrong without an error
or a warning. Please read the list and recompute where it applies. It
requires `algebraic.dist` 1.1.0, `algebraic.mle` 2.1.0 and
`likelihood.model` 1.1.0.

- [`fit()`](https://generics.r-lib.org/reference/fit.html) could return
  its starting values, or stop short of the maximum, and report
  `converged = TRUE` when a parameter was large, such as a Weibull scale
  in hours or seconds. It now gives the same fit in every unit of time,
  checks how far the result is from the maximum, and warns when it did
  not get there. Recompute any fit with a parameter above about 100. The
  capacitor example in the reliability vignette was affected: its B10
  life is 207 hours, not 183.
- [`fit()`](https://generics.r-lib.org/reference/fit.html) also reported
  `converged = TRUE` when the Hessian at the solution was not finite,
  even if it had not moved from its starting value. It now reports
  `FALSE` with a warning, because the distance to the maximum is
  unknown.
- [`fit()`](https://generics.r-lib.org/reference/fit.html) ignored
  `lower` and `upper`, even with `method = "L-BFGS-B"`, and returned the
  unbounded estimate. It now takes both, and a bound at the edge of the
  parameter space, such as `lower = 0` for a rate, works. Recompute fits
  where a bound matters.
- For a hazard without analytical derivatives, the numerical score and
  Hessian failed for parameters below about 1e-5, so
  [`fit()`](https://generics.r-lib.org/reference/fit.html) returned its
  starting value without standard errors.
- A unit censored at time 0 stopped the fit at its starting values for
  [`dfr_weibull()`](https://queelius.github.io/flexhaz/reference/dfr_weibull.md)
  and
  [`dfr_loglogistic()`](https://queelius.github.io/flexhaz/reference/dfr_loglogistic.md).
  Recompute fits to data with a time of 0.
- [`surv()`](https://queelius.github.io/algebraic.dist/reference/surv.html)
  and
  [`cdf()`](https://queelius.github.io/algebraic.dist/reference/cdf.html)
  returned only the first value for a vector of times.
- [`inv_cdf()`](https://queelius.github.io/algebraic.dist/reference/inv_cdf.html)
  and
  [`sampler()`](https://queelius.github.io/algebraic.dist/reference/sampler.html)
  were wrong for distributions on a short time scale: with a rate of
  1e5, half of the samples were exactly 0. They also failed for hazards
  that are infinite at 0 or grow exponentially, unless `cum_haz_rate`
  was supplied. Recompute quantiles and simulations with a time scale
  below about 0.01.
- The likelihood was wrong when a hazard was given a covariate with one
  value per row. This was never supported, and is now an error. The
  description no longer suggests it. A covariate value shared by all
  rows still works.
- A narrow spike in a hazard without `cum_haz_rate` could be missed at
  later times, so that survival went back up. The hazard is now
  integrated in more pieces. Extremely narrow spikes still need
  `cum_haz_rate`, as
  [`cum_haz()`](https://queelius.github.io/flexhaz/reference/cum_haz.md)
  now explains.
- [`qqplot_residuals()`](https://queelius.github.io/flexhaz/reference/qqplot_residuals.md)
  showed a poor fit for a correct model when data were right-censored,
  because it ignored the censored units. It now takes them into account.
- New [`mean()`](https://rdrr.io/r/base/mean.html) and
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) methods.
  [`mean()`](https://rdrr.io/r/base/mean.html) stopped with an error for
  every `flexhaz` distribution. Both stop with a clear error when the
  moment is infinite, as for the variance of
  [`dfr_loglogistic()`](https://queelius.github.io/flexhaz/reference/dfr_loglogistic.md)
  with `beta <= 2`.
- [`hazard()`](https://queelius.github.io/algebraic.dist/reference/hazard.html)
  ignored its documented `log` argument, and
  [`density()`](https://rdrr.io/r/stats/density.html) was `NaN` far in
  the tail of a Gompertz distribution.
- The
  [`dfr_weibull()`](https://queelius.github.io/flexhaz/reference/dfr_weibull.md)
  example drew times and censoring indicators from different samples.
  The reliability vignette described the 63.2% quantile as the mean time
  to failure.

## flexhaz 0.5.3

CRAN release: 2026-10-28

- Likelihood, score, Hessian, and fitting methods now reject missing or
  invalid censoring codes and non-numeric, negative, or non-finite
  observation times. Previously, unrecognized or missing censoring codes
  silently dropped rows from the log-likelihood. A missing censoring
  column still denotes exact observations; logical event indicators and
  zero observation times are supported.

## flexhaz 0.5.2

CRAN release: 2026-05-23

- Prototype constructors
  ([`dfr_exponential()`](https://queelius.github.io/flexhaz/reference/dfr_exponential.md),
  [`dfr_weibull()`](https://queelius.github.io/flexhaz/reference/dfr_weibull.md),
  [`dfr_gompertz()`](https://queelius.github.io/flexhaz/reference/dfr_gompertz.md),
  [`dfr_loglogistic()`](https://queelius.github.io/flexhaz/reference/dfr_loglogistic.md))
  now prepend a family-specific S3 subclass (e.g. `"dfr_exponential"`)
  to the class chain. This enables downstream packages to dispatch on
  component type via [`inherits()`](https://rdrr.io/r/base/class.html)
  rather than maintaining parallel lookup tables. Existing
  `inherits(x, "dfr_dist")` checks are unaffected (additive change).

## flexhaz 0.5.1

CRAN release: 2026-03-19

- Initial CRAN release.
- Added JOSS paper (`paper.md`, `paper.bib`).
- Added community guidelines (`CONTRIBUTING.md`, `CODE_OF_CONDUCT.md`).
- Added Zenodo archive (DOI: 10.5281/zenodo.18757479).

## flexhaz 0.5.0

CRAN release: 2026-03-02

### Changes

- Added helper distribution constructors:
  [`dfr_exponential()`](https://queelius.github.io/flexhaz/reference/dfr_exponential.md),
  [`dfr_weibull()`](https://queelius.github.io/flexhaz/reference/dfr_weibull.md),
  [`dfr_gompertz()`](https://queelius.github.io/flexhaz/reference/dfr_gompertz.md),
  [`dfr_loglogistic()`](https://queelius.github.io/flexhaz/reference/dfr_loglogistic.md)
  with analytical hazard, cumulative hazard, score, and Hessian
  functions where available.
- Added diagnostic methods:
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) (Cox-Snell and
  Martingale), [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  (survival, hazard, cumulative hazard),
  [`qqplot_residuals()`](https://queelius.github.io/flexhaz/reference/qqplot_residuals.md).
- Added [`density()`](https://rdrr.io/r/stats/density.html) method
  (alias for pdf).
- Added
  [`assumptions()`](https://queelius.github.io/likelihood.model/reference/assumptions.html)
  method for listing model assumptions.
- Added
  [`kaplan_meier()`](https://queelius.github.io/flexhaz/reference/kaplan_meier.md)
  internal utility for empirical survival estimation.
- Added support for left-censored observations (delta = -1).
- Improved numerical stability in log-likelihood computation.
- Removed femtograd dependency — users supply their own derivative
  functions via `score_fn` and `hess_fn`, or the package falls back to
  numDeriv.

## flexhaz 0.1.0

Initial release.

### Features

- [`dfr_dist()`](https://queelius.github.io/flexhaz/reference/dfr_dist.md)
  constructor for creating distributions from hazard functions
- Complete distribution interface:
  [`hazard()`](https://queelius.github.io/algebraic.dist/reference/hazard.html),
  [`cum_haz()`](https://queelius.github.io/flexhaz/reference/cum_haz.md),
  [`surv()`](https://queelius.github.io/algebraic.dist/reference/surv.html),
  [`cdf()`](https://queelius.github.io/algebraic.dist/reference/cdf.html),
  [`pdf()`](https://rdrr.io/r/grDevices/pdf.html),
  [`inv_cdf()`](https://queelius.github.io/algebraic.dist/reference/inv_cdf.html),
  [`sampler()`](https://queelius.github.io/algebraic.dist/reference/sampler.html)
- Likelihood model interface:
  [`loglik()`](https://queelius.github.io/likelihood.model/reference/loglik.html),
  [`score()`](https://queelius.github.io/likelihood.model/reference/score.html),
  [`hess_loglik()`](https://queelius.github.io/likelihood.model/reference/hess_loglik.html),
  [`fit()`](https://generics.r-lib.org/reference/fit.html)
- Support for right-censored survival data
- Numerical integration for cumulative hazard
- Inverse CDF sampling

### Examples

Supports modeling complex hazard patterns:

- Exponential (constant hazard)
- Weibull (monotonic hazard)
- Bathtub curves (infant mortality + useful life + wear-out)
- Proportional hazards with covariates
