# Hessian of log-likelihood for dfr_dist

Returns a function that computes the Hessian matrix of the
log-likelihood. Uses user-provided Hessian function if available,
otherwise falls back to
[`algebraic.mle::numerical_fim()`](https://queelius.github.io/algebraic.mle/reference/numerical_fim.html),
whose steps suit the scale of each parameter.

## Usage

``` r
# S3 method for class 'dfr_dist'
hess_loglik(model, ...)
```

## Arguments

- model:

  A dfr_dist object

- ...:

  Additional arguments passed to loglik

## Value

A function that computes the Hessian matrix
