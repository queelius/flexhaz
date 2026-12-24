# Method for obtaining the cumulative hazard function of a `dfr_dist` object.

Method for obtaining the cumulative hazard function of a `dfr_dist`
object.

## Usage

``` r
# S3 method for class 'dfr_dist'
cum_haz(x, ...)
```

## Arguments

- x:

  The object to obtain the cumulative hazard function of.

- ...:

  Additional arguments to pass into the `integrate` function (only used
  when no analytical cum_haz_rate is provided).

## Value

A function that computes the cumulative hazard H(t) of the distribution.
It accepts `t`, the time at which to compute the cumulative hazard, and
`par`, the parameters of the distribution. If `par` is `NULL`, then the
parameters of the `dfr_dist` object `x` are used. Finally, it passes any
additional arguments `...` to the rate function.

## Details

If the `dfr_dist` object has an analytical `cum_haz_rate` function, that
is used directly for fast, exact computation. Otherwise, the hazard
function is integrated numerically, piece by piece between powers of 4
and the requested times. `H(0)` is 0, and `H(t)` is `Inf` once the
hazard overflows.

Numerical integration looks at the hazard at a limited number of points.
It can miss a spike that is very narrow compared with the time at which
it occurs, and then the survival function is too high after the spike.
Supply `cum_haz_rate` to
[`dfr_dist()`](https://queelius.github.io/flexhaz/reference/dfr_dist.md)
for such a hazard.
