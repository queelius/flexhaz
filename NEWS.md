# flexhaz 0.6.0

This version corrects several results that were wrong without an error or a
warning. Please read the list and recompute where it applies. It requires
`algebraic.dist` 1.1.0, `algebraic.mle` 2.1.0 and `likelihood.model` 1.1.0.

* `fit()` could return its starting values, or stop short of the maximum, and
  report `converged = TRUE` when a parameter was large, such as a Weibull scale
  in hours or seconds. It now gives the same fit in every unit of time, checks
  how far the result is from the maximum, and warns when it did not get there.
  Recompute any fit with a parameter above about 100. The capacitor example in
  the reliability vignette was affected: its B10 life is 207 hours, not 183.
* `fit()` also reported `converged = TRUE` when the Hessian at the solution was not
  finite, even if it had not moved from its starting value. It now reports
  `FALSE` with a warning, because the distance to the maximum is unknown.
* `fit()` ignored `lower` and `upper`, even with `method = "L-BFGS-B"`, and
  returned the unbounded estimate. It now takes both, and a bound at the edge of
  the parameter space, such as `lower = 0` for a rate, works. Recompute fits where
  a bound matters.
* For a hazard without analytical derivatives, the numerical score and Hessian
  failed for parameters below about 1e-5, so `fit()` returned its starting value
  without standard errors.
* A unit censored at time 0 stopped the fit at its starting values for
  `dfr_weibull()` and `dfr_loglogistic()`. Recompute fits to data with a time
  of 0.
* `surv()` and `cdf()` returned only the first value for a vector of times.
* `inv_cdf()` and `sampler()` were wrong for distributions on a short time
  scale: with a rate of 1e5, half of the samples were exactly 0. They also failed
  for hazards that are infinite at 0 or grow exponentially, unless
  `cum_haz_rate` was supplied. Recompute quantiles and simulations with a time
  scale below about 0.01.
* The likelihood was wrong when a hazard was given a covariate with one value
  per row. This was never supported, and is now an error. The description no
  longer suggests it. A covariate value shared by all rows still works.
* A narrow spike in a hazard without `cum_haz_rate` could be missed at later
  times, so that survival went back up. The hazard is now integrated in more
  pieces. Extremely narrow spikes still need `cum_haz_rate`, as `cum_haz()` now
  explains.
* `qqplot_residuals()` showed a poor fit for a correct model when data were
  right-censored, because it ignored the censored units. It now takes them into
  account.
* New `mean()` and `vcov()` methods. `mean()` stopped with an error for every
  `flexhaz` distribution. Both stop with a clear error when the moment is
  infinite, as for the variance of `dfr_loglogistic()` with `beta <= 2`.
* `hazard()` ignored its documented `log` argument, and `density()` was `NaN` far
  in the tail of a Gompertz distribution.
* The `dfr_weibull()` example drew times and censoring indicators from different
  samples. The reliability vignette described the 63.2% quantile as the mean time
  to failure.

# flexhaz 0.5.3

* Likelihood, score, Hessian, and fitting methods now reject missing or invalid
  censoring codes and non-numeric, negative, or non-finite observation times.
  Previously, unrecognized or missing censoring codes silently dropped rows
  from the log-likelihood. A missing censoring column still denotes exact
  observations; logical event indicators and zero observation times are supported.

# flexhaz 0.5.2

* Prototype constructors (`dfr_exponential()`, `dfr_weibull()`,
  `dfr_gompertz()`, `dfr_loglogistic()`) now prepend a family-specific
  S3 subclass (e.g. `"dfr_exponential"`) to the class chain. This
  enables downstream packages to dispatch on component type via
  `inherits()` rather than maintaining parallel lookup tables. Existing
  `inherits(x, "dfr_dist")` checks are unaffected (additive change).

# flexhaz 0.5.1

* Initial CRAN release.
* Added JOSS paper (`paper.md`, `paper.bib`).
* Added community guidelines (`CONTRIBUTING.md`, `CODE_OF_CONDUCT.md`).
* Added Zenodo archive (DOI: 10.5281/zenodo.18757479).

# flexhaz 0.5.0

## Changes

* Added helper distribution constructors: `dfr_exponential()`, `dfr_weibull()`,
  `dfr_gompertz()`, `dfr_loglogistic()` with analytical hazard, cumulative
  hazard, score, and Hessian functions where available.
* Added diagnostic methods: `residuals()` (Cox-Snell and Martingale),
  `plot()` (survival, hazard, cumulative hazard), `qqplot_residuals()`.
* Added `density()` method (alias for pdf).
* Added `assumptions()` method for listing model assumptions.
* Added `kaplan_meier()` internal utility for empirical survival estimation.
* Added support for left-censored observations (delta = -1).
* Improved numerical stability in log-likelihood computation.
* Removed femtograd dependency — users supply their own derivative functions
  via `score_fn` and `hess_fn`, or the package falls back to numDeriv.

# flexhaz 0.1.0

Initial release.

## Features

* `dfr_dist()` constructor for creating distributions from hazard functions
* Complete distribution interface: `hazard()`, `cum_haz()`, `surv()`, `cdf()`, `pdf()`, `inv_cdf()`, `sampler()`
* Likelihood model interface: `loglik()`, `score()`, `hess_loglik()`, `fit()`
* Support for right-censored survival data
* Numerical integration for cumulative hazard
* Inverse CDF sampling

## Examples

Supports modeling complex hazard patterns:

* Exponential (constant hazard)
* Weibull (monotonic hazard)
* Bathtub curves (infant mortality + useful life + wear-out)
* Proportional hazards with covariates
