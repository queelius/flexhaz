# MLE solver for dfr_dist objects

Returns a solver function that fits a dfr_dist model to survival data
using maximum likelihood estimation. The solver uses gradient-based
optimization (BFGS by default) with analytical or numerical gradients.

## Usage

``` r
# S3 method for class 'dfr_dist'
fit(object, ...)
```

## Arguments

- object:

  A `dfr_dist` object

- ...:

  Additional arguments passed to the log-likelihood, score, and Hessian
  constructors (e.g., integration parameters for cum_haz)

## Value

A solver function that accepts:

- `df`: Data frame with observation times and censoring indicators

- `par`: Initial parameter values (uses object's params if NULL)

- `method`: Optimization method (default "BFGS")

- `control`: Control parameters for optim()

- `...`: Additional arguments passed to likelihood functions

- `lower`, `upper`: Bounds on the parameters, one for each or a single
  value for all. Only `"L-BFGS-B"` can use bounds, so it replaces any
  other method when a bound is given, with a warning if you chose that
  other method

## Details

The solver returns a `fisher_mle` object (from likelihood.model)
containing:

- Parameter estimates

- Log-likelihood value at MLE

- Variance-covariance matrix (from Hessian)

- Convergence status

Use methods like [`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`confint()`](https://rdrr.io/r/stats/confint.html),
[`summary()`](https://rdrr.io/r/base/summary.html) on the result.

Each parameter is scaled by the size of its starting value, so a fit
does not depend on the unit of time. The solver then checks how far the
solution is from the maximum, as the length of the Newton step in
standard errors. If it is more than 0.01, the search continues from
there. The search also continues if `optim` ran out of iterations,
unless `control` sets `maxit`. If the result is still more than 0.1
standard errors from the maximum, `converged` is `FALSE` and a warning
is given. The same happens if the score or the Hessian at the solution
is not finite, because the distance is then unknown.

For `SANN`, and where the information matrix is not positive definite,
`converged` is what `optim` reported. It then does not show that the
solution is a maximum.

Parameters held at a bound are left out of the distance, so `converged`
then refers to the maximum within the bounds. The usual standard errors
and confidence intervals do not apply to a fit with a parameter at a
bound.

## Examples

``` r
# \donttest{
# Exponential distribution
exp_dist <- dfr_dist(
  rate = function(t, par, ...) rep(par[1], length(t)),
  par = c(lambda = 1)
)

# Simulate data
set.seed(42)
df <- data.frame(t = rexp(100, rate = 2), delta = 1)

# Fit model
solver <- fit(exp_dist)
result <- solver(df, par = c(1))
summary(result)
#> Maximum Likelihood Estimate (Fisherian)
#> ----------------------------------------
#> 
#> Coefficients:
#>      Estimate Std. Error   2.5% 97.5%
#> [1,]   1.7789     0.1779 1.4302 2.128
#> 
#> Log-likelihood: -42.4 
#> AIC: 86.8 
#> Number of observations: 100 
confint(result)
#>          2.5%   97.5%
#> [1,] 1.430217 2.12752
# }
```
