# Mean and variance of a `dfr_dist` object

The mean is the integral of the survival function, and the variance is
an integral of the survival and distribution functions around the mean.
Both are computed between quantiles, so their accuracy does not depend
on the unit of time.

## Usage

``` r
# S3 method for class 'dfr_dist'
mean(x, par = NULL, ...)

# S3 method for class 'dfr_dist'
vcov(object, par = NULL, ...)
```

## Arguments

- x, object:

  The `dfr_dist` object.

- par:

  The parameters of the distribution. If `NULL`, the parameters of the
  object are used.

- ...:

  Additional arguments to pass into the `rate` function.

## Value

A number. If the moment is infinite, the function stops with an error.
This happens when the survival function falls too slowly: the mean of
[`dfr_loglogistic()`](https://queelius.github.io/flexhaz/reference/dfr_loglogistic.md)
is infinite for `beta <= 1`, and its variance for `beta <= 2`. It also
happens when the cumulative hazard levels off, so that some units never
fail.

## Details

Whether a moment is infinite is judged from how fast the survival
function falls at very large times, up to `1e100` times the 99.9%
quantile. Survival below 1e-100 is treated as 0. For some very heavy
tails the moment is finite but the integral cannot be computed, and that
is an error too.

A `cum_haz_rate` written as `-log(1 - cdf)` is lost to rounding once
survival is below about 1e-13, so the finite moment of a heavy tail may
be reported as infinite. Use a form that stays accurate, such as
`-plnorm(t, mu, sigma, lower.tail = FALSE, log.p = TRUE)`.

## Examples

``` r
mean(dfr_exponential(2))  # 1/2
#> [1] 0.5
vcov(dfr_exponential(2))  # 1/4
#> [1] 0.25
```
