# Tests for bug fixes from left-censoring and vectorization review (v0.5.0)

# =============================================================================
# Cumulative hazard numerical path: vector t input
# =============================================================================

test_that("cum_haz numerical path accepts vector t", {
    # No cum_haz_rate forces numerical integration path
    dist <- dfr_dist(
        rate = function(t, par, ...) rep(par[1], length(t)),
        par = c(0.5)
    )
    H <- cum_haz(dist)

    t_vec <- c(1, 2, 3, 4, 5)
    result <- H(t_vec)

    expect_length(result, 5)

    for (i in seq_along(t_vec)) {
        expect_equal(result[i], H(t_vec[i]), tolerance = 1e-3,
                     info = paste("t =", t_vec[i]))
    }

    # Constant rate 0.5: H(t) = 0.5 * t
    expect_equal(result, 0.5 * t_vec, tolerance = 1e-3)
})

test_that("cum_haz numerical path matches analytical for vectors", {
    lambda <- 0.5

    # Analytical path
    dist_analytical <- dfr_dist(
        rate = function(t, par, ...) rep(par[1], length(t)),
        cum_haz_rate = function(t, par, ...) par[1] * t,
        par = c(lambda)
    )

    # Numerical path (no cum_haz_rate)
    dist_numerical <- dfr_dist(
        rate = function(t, par, ...) rep(par[1], length(t)),
        par = c(lambda)
    )

    H_analytical <- cum_haz(dist_analytical)
    H_numerical <- cum_haz(dist_numerical)

    t_vec <- c(0.5, 1, 2, 5, 10)
    expect_equal(H_numerical(t_vec), H_analytical(t_vec), tolerance = 1e-3)
})

# =============================================================================
# Score/Hessian with custom ob_col and delta_col
# =============================================================================

test_that("dfr_exponential score works with custom ob_col", {
    # Use "obs" (not "time") to avoid R's $ partial matching with "t"
    dist <- dfr_dist(
        rate = function(t, par, ...) rep(par[1], length(t)),
        cum_haz_rate = function(t, par, ...) par[1] * t,
        ob_col = "obs",
        score_fn = dfr_exponential()$score_fn
    )

    df <- data.frame(obs = c(1, 2, 3, 4, 5), delta = c(1, 1, 1, 0, 0))
    s <- score(dist)
    result <- s(df, par = c(0.5))

    expect_true(is.finite(result))
    # n_events/lambda - sum(obs) = 3/0.5 - 15 = -9
    expect_equal(result, c(3 / 0.5 - sum(df$obs)), tolerance = 1e-6)
})

test_that("dfr_exponential hessian works with custom ob_col", {
    dist <- dfr_dist(
        rate = function(t, par, ...) rep(par[1], length(t)),
        cum_haz_rate = function(t, par, ...) par[1] * t,
        ob_col = "obs",
        hess_fn = dfr_exponential()$hess_fn
    )

    df <- data.frame(obs = c(1, 2, 3, 4, 5), delta = c(1, 1, 1, 0, 0))
    H <- hess_loglik(dist)
    result <- H(df, par = c(0.5))

    # -n_events / lambda^2 = -3 / 0.25 = -12
    expect_equal(result[1, 1], -12, tolerance = 1e-6)
})

test_that("dfr_exponential score works with custom delta_col", {
    dist <- dfr_dist(
        rate = function(t, par, ...) rep(par[1], length(t)),
        cum_haz_rate = function(t, par, ...) par[1] * t,
        delta_col = "status",
        score_fn = dfr_exponential()$score_fn
    )

    df <- data.frame(t = c(1, 2, 3, 4, 5), status = c(1, 1, 1, 0, 0))
    s <- score(dist)

    result <- s(df, par = c(0.5))
    expect_true(is.finite(result))

    # n_events=3, lambda=0.5, sum_t=15 => 3/0.5 - 15 = -9
    expect_equal(result, c(-9), tolerance = 1e-6)
})

test_that("dfr_weibull score works with custom ob_col", {
    dist <- dfr_dist(
        rate = function(t, par, ...) {
            k <- par[[1]]; sigma <- par[[2]]
            (k / sigma) * (t / sigma)^(k - 1)
        },
        cum_haz_rate = function(t, par, ...) (t / par[[2]])^par[[1]],
        ob_col = "obs",
        score_fn = dfr_weibull()$score_fn
    )

    df <- data.frame(obs = c(1, 2, 3, 4, 5), delta = c(1, 1, 1, 0, 0))
    s <- score(dist)
    result <- s(df, par = c(2, 3))
    expect_length(result, 2)
    expect_true(all(is.finite(result)))
})

test_that("dfr_weibull hessian works with custom ob_col", {
    dist <- dfr_dist(
        rate = function(t, par, ...) {
            k <- par[[1]]; sigma <- par[[2]]
            (k / sigma) * (t / sigma)^(k - 1)
        },
        cum_haz_rate = function(t, par, ...) (t / par[[2]])^par[[1]],
        ob_col = "obs",
        hess_fn = dfr_weibull()$hess_fn
    )

    df <- data.frame(obs = c(1, 2, 3, 4, 5), delta = c(1, 1, 1, 0, 0))
    H <- hess_loglik(dist)
    result <- H(df, par = c(2, 3))

    expect_equal(dim(result), c(2, 2))
    expect_true(all(is.finite(result)))
})

test_that("dfr_gompertz score works with custom ob_col", {
    dist <- dfr_dist(
        rate = function(t, par, ...) par[[1]] * exp(par[[2]] * t),
        cum_haz_rate = function(t, par, ...) (par[[1]] / par[[2]]) * (exp(par[[2]] * t) - 1),
        ob_col = "obs",
        score_fn = dfr_gompertz()$score_fn
    )

    df <- data.frame(obs = c(1, 2, 3, 4, 5), delta = c(1, 1, 1, 0, 0))
    s <- score(dist)
    result <- s(df, par = c(0.1, 0.2))

    expect_length(result, 2)
    expect_true(all(is.finite(result)))
})

test_that("dfr_loglogistic score works with custom ob_col", {
    dist <- dfr_dist(
        rate = function(t, par, ...) {
            alpha <- par[[1]]; beta <- par[[2]]
            tr <- t / alpha
            (beta / alpha) * tr^(beta - 1) / (1 + tr^beta)
        },
        cum_haz_rate = function(t, par, ...) log(1 + (t / par[[1]])^par[[2]]),
        ob_col = "obs",
        score_fn = dfr_loglogistic()$score_fn
    )

    df <- data.frame(obs = c(1, 2, 3, 4, 5), delta = c(1, 1, 1, 0, 0))
    s <- score(dist)
    result <- s(df, par = c(3, 2))

    expect_length(result, 2)
    expect_true(all(is.finite(result)))
})

test_that("score at MLE is zero with custom ob_col and delta_col", {
    set.seed(42)
    n <- 100
    times <- rexp(n, rate = 0.5)
    df <- data.frame(obs = times, status = rep(1, n))

    dist <- dfr_dist(
        rate = function(t, par, ...) rep(par[1], length(t)),
        cum_haz_rate = function(t, par, ...) par[1] * t,
        ob_col = "obs",
        delta_col = "status",
        score_fn = dfr_exponential()$score_fn,
        hess_fn = dfr_exponential()$hess_fn
    )

    s <- score(dist)
    mle <- n / sum(times)

    expect_equal(s(df, par = c(mle)), 0, tolerance = 1e-6)
})

# =============================================================================
# inv_cdf: vector p input
# =============================================================================

test_that("inv_cdf accepts vector of probabilities", {
    dist <- dfr_exponential(lambda = 1)
    Q <- inv_cdf(dist)

    p_vec <- c(0.1, 0.25, 0.5, 0.75, 0.9)
    result <- Q(p_vec)

    # Should return a vector of same length
    expect_length(result, 5)

    # Each should match scalar call
    for (i in seq_along(p_vec)) {
        expect_equal(result[i], Q(p_vec[i]), tolerance = 1e-3,
                     info = paste("p =", p_vec[i]))
    }
})

test_that("inv_cdf vector result matches analytical quantiles", {
    lambda <- 2
    dist <- dfr_exponential(lambda = lambda)
    Q <- inv_cdf(dist)

    p_vec <- c(0.1, 0.5, 0.9)
    result <- Q(p_vec)

    # Exponential quantile: Q(p) = -log(1-p) / lambda
    expected <- -log(1 - p_vec) / lambda
    expect_equal(result, expected, tolerance = 1e-3)
})

test_that("inv_cdf vector works with Weibull", {
    dist <- dfr_weibull(shape = 2, scale = 3)
    Q <- inv_cdf(dist)

    p_vec <- c(0.25, 0.5, 0.75)
    result <- Q(p_vec)

    expect_length(result, 3)
    expect_true(all(diff(result) > 0))  # monotonically increasing
})

# =============================================================================
# loglik NaN guard for all censoring types
# =============================================================================

test_that("loglik returns -Inf (not NaN) for invalid params with right-censored data", {
    # cum_haz_rate includes log(par[1]) which produces NaN when par[1] < 0
    dist <- dfr_dist(
        rate = function(t, par, ...) rep(exp(par[1]), length(t)),
        cum_haz_rate = function(t, par, ...) exp(par[1]) * t + log(par[1])
    )

    df <- data.frame(t = c(1, 2, 3), delta = c(0, 0, 0))
    ll <- loglik(dist)

    result <- suppressWarnings(ll(df, par = c(-1)))
    expect_equal(result, -Inf)
})

test_that("loglik returns -Inf (not NaN) for invalid params with left-censored data", {
    dist <- dfr_dist(
        rate = function(t, par, ...) rep(par[1], length(t)),
        cum_haz_rate = function(t, par, ...) par[1] * t
    )

    df <- data.frame(t = c(1, 2, 3), delta = c(-1, -1, -1))
    ll <- loglik(dist)

    # Negative lambda -> H(t) < 0 -> log1p(-exp(positive)) -> NaN -> -Inf
    result <- ll(df, par = c(-1))
    expect_equal(result, -Inf)
})

test_that("loglik returns -Inf for NaN in mixed censoring", {
    dist <- dfr_dist(
        rate = function(t, par, ...) rep(par[1], length(t)),
        cum_haz_rate = function(t, par, ...) par[1] * t
    )

    df <- data.frame(
        t = c(1, 2, 3, 4),
        delta = c(1, 0, -1, 1)
    )
    ll <- loglik(dist)
    result <- ll(df, par = c(-1))
    expect_equal(result, -Inf)
})

# =============================================================================
# DESCRIPTION mentions left-censoring support
# =============================================================================

test_that("DESCRIPTION mentions left-censoring support", {
    desc <- packageDescription("flexhaz")
    expect_true(
        grepl("left.censored", desc$Description, ignore.case = TRUE),
        info = "DESCRIPTION should mention left-censored data support"
    )
})

# =============================================================================
# Results must not depend on the unit of time
# =============================================================================

test_that("a fit is the same in every unit and from a distant start", {
    set.seed(1)
    x <- rweibull(200, shape = 2, scale = 1)
    reference <- fit(dfr_weibull())(data.frame(t = x, delta = 1),
                                    par = c(2, 1))
    starts <- list(c(1.5, 1.3), c(1, 1e-2))
    for (unit in c(1e-6, 1e3, 3.6e6)) for (start in starts) {
        result <- fit(dfr_weibull())(data.frame(t = x * unit, delta = 1),
                                     par = start * c(1, unit))
        info <- paste("unit", unit, "start", start[2])
        expect_true(result$converged, info = info)
        expect_equal(coef(result) / c(1, unit), coef(reference),
                     tolerance = 1e-4, info = info)
        expect_equal(sqrt(diag(vcov(result))) / c(1, unit),
                     sqrt(diag(vcov(reference))), tolerance = 1e-4, info = info)
    }
})

test_that("a small rate is estimated when all derivatives are numerical", {
    set.seed(1)
    df <- data.frame(t = rexp(100, 1e-7), delta = 1)
    result <- fit(make_exponential_dfr())(df, par = 2e-7)
    mle <- 1 / mean(df$t)
    expect_equal(coef(result) / mle, 1, tolerance = 1e-4)
    expect_equal(sqrt(vcov(result)[1, 1]) / (mle / 10), 1, tolerance = 1e-4)
})

test_that("a unit censored at time 0 does not change the fit", {
    df <- data.frame(t = c(1, 2, 3), delta = 1)
    with_zero <- rbind(data.frame(t = 0, delta = 0), df)
    for (dist in list(dfr_weibull(), dfr_loglogistic())) {
        expect_equal(coef(fit(dist)(with_zero, par = c(2, 2))),
                     coef(fit(dist)(df, par = c(2, 2))), tolerance = 1e-6)
    }
})

test_that("distribution functions match base R for vectors in any unit", {
    p <- c(0.001, 0.1, 0.5, 0.999)
    shape <- 2
    for (scale in c(1e-6, 1, 1e6)) {
        dist <- dfr_weibull(shape, scale)
        q <- inv_cdf(dist)(p)
        expect_equal(q / scale, qweibull(p, shape), tolerance = 1e-8)
        expect_equal(cdf(dist)(q), p, tolerance = 1e-8)
        expect_equal(surv(dist)(q), 1 - p, tolerance = 1e-8)
        expect_equal(mean(dist) / scale, gamma(1 + 1 / shape), tolerance = 1e-6)
        expect_equal(vcov(dist) / scale^2, 1 - pi / 4, tolerance = 1e-6)
    }
})

test_that("an infinite mean or variance is an error and a finite one is exact", {
    expect_error(vcov(dfr_loglogistic(3, 2)))
    # Survival levels off at exp(-50), so a few units never fail.
    some_never_fail <- dfr_dist(rate = function(t, par, ...) 50 * exp(-t),
                                cum_haz_rate = function(t, par, ...) {
                                    -50 * expm1(-t)
                                }, par = 0)
    expect_error(mean(some_never_fail))

    relative_variance <- function(beta) {
        b <- pi / beta
        2 * b / sin(2 * b) - (b / sin(b))^2
    }
    expect_equal(vcov(dfr_loglogistic(1e-6, 2.01)) / 1e-12,
                 relative_variance(2.01), tolerance = 1e-6)
    # Far in the tail this rate, density / survival, drops to 0 by underflow. That
    # must not look like units that never fail.
    quotient <- dfr_dist(rate = function(t, par, ...) {
        (4 * t^3 / (1 + t^4)^2) / (1 / (1 + t^4))
    }, par = 0)
    expect_equal(vcov(quotient), relative_variance(4), tolerance = 1e-4)
})

# =============================================================================
# Bounds and the convergence flag
# =============================================================================

test_that("a fit stays within its bounds and finds the best point there", {
    set.seed(1)
    x <- rweibull(100, shape = 2, scale = 1)
    # With the shape fixed at 1.2 the best scale is known.
    best <- c(1.2, mean(x^1.2)^(1 / 1.2))
    for (unit in c(1, 1e6)) {
        df <- data.frame(t = x * unit, delta = 1)
        held <- fit(dfr_weibull())(df, par = c(1, unit), upper = c(1.2, Inf))
        expect_true(held$converged)
        expect_equal(coef(held) / c(1, unit), best, tolerance = 1e-5)
        # The likelihood is 0 at the bound itself.
        rate <- fit(dfr_exponential())(df, par = 5 / unit, lower = 0)
        expect_equal(coef(rate) * mean(df$t), 1, tolerance = 1e-5)
    }
    # Without any failure the best rate is the bound.
    no_failures <- suppressWarnings(  # There is no covariance matrix here.
        fit(dfr_exponential())(data.frame(t = x, delta = 0), par = 1, lower = 0)
    )
    expect_true(no_failures$converged)
    expect_equal(coef(no_failures), 0)
})

test_that("a parameter held at 0 gives the same fit in every unit", {
    makeham <- dfr_dist(
        rate = function(t, par, ...) par[1] * exp(par[2] * t) + par[3],
        cum_haz_rate = function(t, par, ...) {
            par[1] / par[2] * expm1(par[2] * t) + par[3] * t
        }
    )
    # The hazard of these data starts at 0, so the constant part is best at 0.
    q <- qweibull(ppoints(200), shape = 3)
    fits <- lapply(c(1, 1e6), function(unit) {
        result <- fit(makeham)(data.frame(t = q * unit, delta = 1),
                               par = c(0.2, 0.8, 0.1) / unit, lower = 0)
        expect_true(result$converged)
        expect_equal(coef(result)[3], 0)
        coef(result) * unit
    })
    expect_equal(fits[[2]], fits[[1]], tolerance = 1e-3)
})

test_that("a fit whose Hessian is not finite has not converged", {
    dist <- dfr_dist(rate = dfr_exponential()$rate,
                     hess_fn = function(df, par, ...) matrix(NaN, 1, 1))
    df <- data.frame(t = c(1, 2, 3), delta = 1)
    result <- suppressWarnings(fit(dist)(df, par = 1))
    expect_false(result$converged)
})

# =============================================================================
# Custom hazards without an analytical cumulative hazard
# =============================================================================

test_that("numerical integration handles poles, overflow and spikes", {
    custom <- function(h) dfr_dist(rate = function(t, par, ...) h(t), par = 0)

    infinite_at_0 <- custom(function(t) 0.5 * t^-0.5)
    expect_equal(inv_cdf(infinite_at_0)(0.5), qweibull(0.5, 0.5),
                 tolerance = 1e-4)

    exponential_growth <- custom(function(t) 0.01 * exp(t))
    expect_equal(inv_cdf(exponential_growth)(0.5), log(1 + log(2) / 0.01),
                 tolerance = 1e-4)
    # Warnings concern times at which survival is 0 in any case.
    total <- suppressWarnings(integrate(density(exponential_growth), 0, Inf))
    expect_equal(total$value, 1, tolerance = 1e-4)

    spike <- custom(function(t) 1e-4 + 2 * dnorm(t, 3, 0.05))
    H <- function(t) 1e-4 * t + 2 * pnorm(t, 3, 0.05)
    for (t in c(5, 50, 1000)) {
        expect_equal(cum_haz(spike)(t), H(t), tolerance = 1e-3)
    }
})

# =============================================================================
# Covariates
# =============================================================================

test_that("the likelihood takes one shared covariate value and rejects one per row", {
    dist <- dfr_dist(
        rate = function(t, par, x, ...) par[1] * exp(par[2] * x) + 0 * t,
        cum_haz_rate = function(t, par, x, ...) par[1] * exp(par[2] * x) * t
    )
    df <- data.frame(t = c(1, 2, 4), delta = 1)
    ll <- loglik(dist)
    expect_equal(ll(df, c(0.5, 1), x = 0.3),
                 sum(dexp(df$t, 0.5 * exp(0.3), log = TRUE)))
    expect_error(ll(df, c(0.5, 1), x = c(0, 0.3, 1)), "covariate")
})
