#' Constructor for `dfr_dist` objects
#'
#' We assume that the hazard rate is a function of time and any other
#' predictors. We also assume that integrate(rate(t), 0, Inf) = infinity
#' and that the support is (0, Inf).
#'
#' @param rate A function that computes the hazard rate at time `t`.
#' @param par The parameters of the distribution. Defaults to `NULL`,
#'            which means that the parameters are unknown.
#' @param ob_col The column name for observation times in data frames.
#'               Defaults to "t". Inference methods require finite,
#'               non-negative numeric times and reject missing values.
#' @param delta_col The column name for event indicators in data frames.
#'                  Uses standard survival analysis convention: 1 = event
#'                  observed (exact), 0 = right-censored, -1 = left-censored.
#'                  Defaults to "delta".
#'                  A missing column denotes all exact observations. An existing
#'                  column must contain non-missing numeric codes or logical
#'                  event indicators; other values are rejected.
#' @param cum_haz_rate Optional analytical cumulative hazard function H(t, par).
#'                     If provided, used for faster exact cumulative hazard
#'                     computation instead of numerical integration.
#'                     Should return the integral of rate from 0 to t.
#' @param score_fn Optional score function (gradient of log-likelihood).
#'                 Signature: score_fn(df, par, ob_col, delta_col, ...)
#'                 returning a numeric vector. The ob_col and delta_col arguments
#'                 indicate which columns in df contain observation times and event
#'                 indicators. If NULL, falls back to numerical gradient via
#'                 numDeriv::grad. Analytical score functions that only handle
#'                 delta in \{0, 1\} are automatically bypassed when left-censored
#'                 data (delta = -1) is present.
#' @param hess_fn Optional Hessian function (second derivatives of log-likelihood).
#'                Signature: hess_fn(df, par, ob_col, delta_col, ...) returning
#'                a matrix. The ob_col and delta_col arguments indicate which
#'                columns in df contain observation times and event indicators.
#'                If NULL, falls back to a numerical Hessian via
#'                [algebraic.mle::numerical_fim()].
#'                Analytical Hessian functions that only handle delta in \{0, 1\}
#'                are automatically bypassed when left-censored data (delta = -1)
#'                is present.
#' @return A `dfr_dist` object that inherits from `likelihood_model`.
#' @export
dfr_dist <- function(rate, par = NULL,
                     ob_col = "t", delta_col = "delta",
                     cum_haz_rate = NULL, score_fn = NULL,
                     hess_fn = NULL) {
    structure(
        list(rate = rate,
             par = par,
             ob_col = ob_col,
             delta_col = delta_col,
             cum_haz_rate = cum_haz_rate,
             score_fn = score_fn,
             hess_fn = hess_fn),
    class = c("dfr_dist", "likelihood_model", "univariate_dist", "dist"))
}

#' Function for determining whether an object is a `dfr_dist` object.
#' 
#' @param x The object to test.
#' @return A logical value indicating whether `x` is a `dfr_dist` 
#' object.
#' @export
is_dfr_dist <- function(x) {
    inherits(x, "dfr_dist")
}

#' Method for obtaining the hazard function of a `dfr_dist` object.
#'
#' @param x The object to obtain the hazard function of.
#' @param ... Additional arguments to pass into the `rate` function.
#' @return A function that computes the hazard function of the distribution.
#' It accepts `t`, the time at which to compute the hazard function, and
#' `par`, the parameters of the distribution. If `par` is `NULL`, then
#' the parameters of the `dfr_dist` object `x` are used. It also
#' accepts a `log` argument that determines whether to compute the log of
#' the hazard function. Finally, it passes any additional arguments to the
#' `rate` function of the `dfr_dist` object `x`.
#' @importFrom algebraic.dist hazard params
#' @export
hazard.dfr_dist <- function(x, ...) {
    function(t, par = NULL, ..., log = FALSE) {
        par <- get_params(par, x$par)
        h <- x$rate(t, par, ...)
        if (log) log(h) else h
    }
}

#' Method for obtaining the quantile (inverse cdf) of an object.
#'
#' @param x The object to obtain the inverse cdf of.
#' @param ... Additional arguments to pass into `cdf` constructor.
#' @return A function that computes the quantile of the distribution.
#' It accepts `p`, the probability at which to compute the quantile, 
#' `par`, the parameters of the distribution, and `...`, any additional
#' arguments to pass into the constructed cdf. A probability of 0 gives 0,
#' and a probability outside `[0, 1]` gives `NaN`. If the cumulative hazard
#' levels off, so that some units never fail, quantiles that are never reached
#' are `Inf`.
#' @details
#' The quantile solves `H(t) = -log(1 - p)`. The search runs on the logarithm
#' of time, so its accuracy does not depend on the unit of time.
#' @importFrom stats uniroot
#' @importFrom algebraic.dist params cdf inv_cdf
#' @export
inv_cdf.dfr_dist <- function(x, ...) {
    H <- cum_haz(x, ...)
    function(p, par = NULL, ...) {
        par <- get_params(par, x$par)
        quantile_at <- function(pi) {
            if (is.na(pi) || pi < 0 || pi > 1) return(NaN)
            if (pi == 0) return(0)
            if (pi == 1) return(Inf)
            # log H(t) is close to linear in y = log(t), and is a straight line
            # for a Weibull. The bounds only keep the endpoints finite.
            # Integration warnings matter only at the answer, checked below.
            excess <- function(y) {
                haz <- suppressWarnings(H(exp(y), par, ...))
                gap <- log(haz) - log(-log1p(-pi))
                min(max(gap, -1e3), 1e3)
            }
            y <- 0
            step <- if (excess(y) < 0) log(10) else -log(10)
            while (excess(y + step) * step < 0) {
                y <- y + step
                if (abs(y) > 700) return(if (step > 0) Inf else 0)
            }
            q <- exp(uniroot(excess, sort(c(y, y + step)), tol = 1e-10)$root)
            H(q, par, ...)
            q
        }
        vapply(p, quantile_at, numeric(1L))
    }
}

#' Method for obtaining the parameters of a `dfr_dist` object.
#'
#' @param x The object to obtain the parameters of.
#' @param ... Additional arguments (unused).
#' @return The parameters of the distribution.
#' @importFrom algebraic.dist params
#' @export
params.dfr_dist <- function(x, ...) {
    x$par
}

#' Sampling function for `dfr_dist` objects.
#'
#' Uses inverse CDF sampling: generates uniform random values and
#' transforms them through the quantile function (inverse CDF).
#'
#' @param x The object to obtain the sampler of.
#' @param ... Additional arguments to pass into the inverse CDF constructor.
#' @return A function that samples from the distribution. It accepts
#' `n`, the number of samples to take, `par`, the parameters of the
#' distribution, and `...`, additional arguments passed to the quantile
#' function.
#' @importFrom algebraic.dist params sampler
#' @importFrom stats runif
#' @export
sampler.dfr_dist <- function(x, ...) {
    # Use inverse CDF sampling for reliability
    Q <- inv_cdf(x, ...)
    function(n, par = NULL, ...) {
        par <- get_params(par, x$par)
        Q(runif(n), par, ...)
    }
}

#' Method for obtaining the cdf of a `dfr_dist` object.
#'
#' @param x The object to obtain the cdf of.
#' @param ... Additional arguments to pass into the `cum_haz`
#' constructor.
#' @return A function that computes the cdf of the distribution.
#' It accepts `t`, the time at which to compute the cdf, `par`,
#' the parameters of the distribution, `log.p` argument that
#' determines whether to compute the log of the cdf, `lower.limit`,
#' whether to compute the lower limit (F(t)) or upper limit
#' (S(t) = 1-F(t)). Finally, it passes any additional arguments `...`
#' to the `rate` function of the `dfr_dist` object `x`.
#' 
#' @importFrom algebraic.dist params cdf
#' @export
cdf.dfr_dist <- function(x, ...) {
    H <- cum_haz(x, ...)
    function(t, par = NULL, log.p = FALSE, lower.limit = TRUE, ...) {
        par <- get_params(par, x$par)
        haz <- H(t, par, ...)
        if (lower.limit) {
            p <- -expm1(-haz)
            if (log.p) log(p) else p
        } else {
            if (log.p) -haz else exp(-haz)
        }
    }
}

#' Method for obtaining the density (pdf) of a `dfr_dist` object.
#'
#' @param x The object to obtain the density of.
#' @param ... Additional arguments to pass.
#' @return A function that computes the density of the distribution.
#' It accepts `t`, the time at which to compute the density, `par` is
#' the parameters of the distribution, and `log` determines whether to
#' compute the log of the density. Finally, it passes any additional
#' arguments `...` to the `rate` function of the `dfr_dist` object `x`.
#' @importFrom stats density
#' @export
density.dfr_dist <- function(x, ...) {
    H <- cum_haz(x, ...)
    inner <- function(t, par, log, ...) {
        h <- x$rate(t, par, ...)
        haz <- H(t, par, ...)
        d <- if (log) log(h) - haz else h * exp(-haz)
        # Far in the tail the hazard can overflow together with its integral.
        d[haz == Inf] <- if (log) -Inf else 0
        d
    }
    function(t, par = NULL, log = FALSE, ...) {
        par <- get_params(par, x$par)
        sapply(t, function(ti) inner(ti, par, log, ...))
    }
}


#' Method for retrieving the support of an object `x`.
#'
#' @param x The object to obtain the support of.
#' @param ... Additional arguments to pass.
#' @return A support object for `x`, an interval (0,Inf).
#' @importFrom algebraic.dist interval sup
#' @export
sup.dfr_dist <- function(x, ...) {
    interval$new(0, Inf, FALSE, FALSE)
}

#' Mean and variance of a `dfr_dist` object
#'
#' The mean is the integral of the survival function, and the variance is an
#' integral of the survival and distribution functions around the mean. Both are
#' computed between quantiles, so their accuracy does not depend on the unit of
#' time.
#'
#' @param x,object The `dfr_dist` object.
#' @param par The parameters of the distribution. If `NULL`, the parameters of
#'   the object are used.
#' @param ... Additional arguments to pass into the `rate` function.
#' @return A number. An integral that diverges, such as the mean of
#'   `dfr_loglogistic()` with `beta <= 1`, stops with an error.
#' @examples
#' mean(dfr_exponential(2))  # 1/2
#' vcov(dfr_exponential(2))  # 1/4
#' @export
mean.dfr_dist <- function(x, par = NULL, ...) {
    par <- require_params(par, x$par)
    S <- surv(x)
    integrate_between_quantiles(x, function(t) S(t, par, ...), 0, Inf, par, ...)
}

#' @rdname mean.dfr_dist
#' @importFrom stats vcov
#' @export
vcov.dfr_dist <- function(object, par = NULL, ...) {
    par <- require_params(par, object$par)
    S <- surv(object)
    mu <- mean(object, par, ...)
    below <- integrate_between_quantiles(
        object, function(t) 2 * (mu - t) * (1 - S(t, par, ...)), 0, mu,
        par, ...)
    above <- integrate_between_quantiles(
        object, function(t) 2 * (t - mu) * S(t, par, ...), mu, Inf, par, ...)
    below + above
}

# Integral of f from `from` to `to`, in pieces that end at quantiles of x and
# are measured in units of its 99.9% quantile. integrate() alone looks for mass
# near 1 and returns 0 for a distribution on another scale.
integrate_between_quantiles <- function(x, f, from, to, par, ...) {
    q <- inv_cdf(x)(c(0.05, 0.5, 0.95, 0.999), par, ...)
    unit <- q[length(q)]
    breaks <- c(from, q[q > from & q < to], to) / unit
    pieces <- vapply(seq_along(breaks)[-1L], function(i) {
        integrate(function(u) f(u * unit), breaks[i - 1L], breaks[i],
                  subdivisions = 1000L, rel.tol = 1e-6)$value
    }, numeric(1L))
    sum(pieces) * unit
}

#' Method for obtaining the cumulative hazard function of a `dfr_dist` object.
#' @param x The object to obtain the cumulative hazard function of.
#' @param ... Additional arguments to pass into the `integrate` function
#'   (only used when no analytical cum_haz_rate is provided).
#' @return A function that computes the cumulative hazard H(t) of the distribution.
#' It accepts `t`, the time at which to compute the cumulative hazard, and
#' `par`, the parameters of the distribution. If `par` is `NULL`, then the
#' parameters of the `dfr_dist` object `x` are used. Finally, it passes any
#' additional arguments `...` to the rate function.
#' @details
#' If the `dfr_dist` object has an analytical `cum_haz_rate` function, that is
#' used directly for fast, exact computation. Otherwise, the hazard function is
#' integrated numerically, piece by piece between powers of 4 and the requested
#' times. `H(0)` is 0, and `H(t)` is `Inf` once the hazard overflows.
#'
#' Numerical integration looks at the hazard at a limited number of points. It
#' can miss a spike that is very narrow compared with the time at which it
#' occurs, and then the survival function is too high after the spike. Supply
#' `cum_haz_rate` to [dfr_dist()] for such a hazard.
#' @importFrom stats integrate
#' @importFrom utils modifyList
#' @export
cum_haz.dfr_dist <- function(x, ...) {
    if (!is.null(x$cum_haz_rate)) {
        return(function(t, par = NULL, ...) {
            par <- get_params(par, x$par)
            x$cum_haz_rate(t, par, ...)
        })
    }

    integrator_defaults <- list(subdivisions = 1000L, abs.tol = 1e-3)
    integrator <- modifyList(integrator_defaults, list(...))

    function(t, par = NULL, ...) {
        par <- get_params(par, x$par)
        overflow <- FALSE
        f <- function(u) {
            h <- x$rate(u, par, ...)
            infinite <- !is.na(h) & h == Inf
            if (any(infinite)) {
                overflow <<- TRUE
                h[infinite] <- 0
            }
            h
        }
        piece <- function(from, to) {
            overflow <<- FALSE
            res <- do.call(integrate,
                           c(list(f = f, lower = from, upper = to), integrator))
            if (res$message != "OK") {
                warning(res$message)
            }
            c(if (overflow) Inf else res$value, res$abs.error)
        }

        H <- ifelse(is.na(t), NA_real_, 0)
        times <- sort(unique(t[!is.na(t) & t > 0]))
        if (length(times) == 0L) return(H)
        # Sum the same pieces for every t, so that H never decreases.
        breaks <- hazard_breaks(times)
        pieces <- vapply(seq_along(breaks), function(i) {
            piece(if (i == 1L) 0 else breaks[i - 1L], breaks[i])
        }, numeric(2L))
        total <- cumsum(pieces[1L, ])
        if (any(pieces[2L, ] > integrator$abs.tol)) {
            warning("Absolute error in cumulative hazard is greater than tolerance")
        }
        positive <- !is.na(t) & t > 0
        H[positive] <- total[match(t[positive], breaks)]
        H
    }
}

# Upper ends of the pieces over which a hazard is integrated: the requested
# times, and the powers of 4 from a thousandth of the smallest time up to the
# largest. The powers do not depend on the times, so separate calls agree.
hazard_breaks <- function(times) {
    k <- floor(log(range(times), 4))
    if (!all(is.finite(k))) return(times)
    sort(unique(c(times, 4^seq(k[1L] - 4, k[2L]))))
}

#' Method for obtaining the survival function of a `dfr_dist` object.
#' @param x The object to obtain the survival function of.
#' @param ... Additional arguments to pass into the `cum_haz`
#' constructor.
#' @return A function that computes the survival function of the
#' distribution.
#' It accepts `t`, the time at which to compute the survival, `par`,
#' the parameters of the distribution, `log.p` argument that
#' determines whether to compute the log of the survival, and
#' it passes any additional arguments into the `rate` function of
#' the `dfr_dist` object `x`.
#' @importFrom algebraic.dist params surv
#' @export
surv.dfr_dist <- function(x, ...) {
    H <- cum_haz(x, ...)
    function(t = 0, par = NULL, log.p = FALSE, ...) {
        par <- get_params(par, x$par)
        haz <- H(t, par, ...)
        if (log.p) -haz else exp(-haz)
    }
}

#' Print method for `dfr_dist` objects.
#' @param x The `dfr_dist` object to print.
#' @param ... Additional arguments (not used)
#' @return Invisibly returns `x`.
#' @export
print.dfr_dist <- function(x, ...) {
    cat("Dynamic failure rate (DFR) distribution with failure rate:\n")
    print(x$rate)
    cat("It has a survival function given by:\n")
    cat("    S(t|rate) = exp(-H(t,...))\n")
    cat("where H(t,...) is the cumulative hazard function.\n")
    invisible(x)
}

#' Log-likelihood method for `dfr_dist` objects
#'
#' Returns a function that computes the log-likelihood of the data given
#' the distribution parameters. The log-likelihood for survival data is:
#'
#' For exact observations (uncensored): log(f(t)) = log(h(t)) - H(t)
#' For right-censored observations: log(S(t)) = -H(t)
#' For left-censored observations: log(F(t)) = log(1 - exp(-H(t)))
#'
#' where h(t) is the hazard function, H(t) is the cumulative hazard,
#' f(t) = h(t)*S(t) is the pdf, and S(t) = exp(-H(t)) is the survival function.
#'
#' @param model The `dfr_dist` object
#' @param ... Additional arguments to pass to the hazard and cumulative hazard
#' @return A function that computes the log-likelihood. It accepts:
#'         - `df`: A data frame with observation times and censoring indicators
#'           (delta: 1 = exact, 0 = right-censored, -1 = left-censored)
#'         - `par`: The parameters of the distribution
#'         - `...`: Additional arguments passed to the hazard. They are shared
#'           by every row of `df`, so a covariate must be a single value.
#'           Covariates that differ between rows are not supported, and stop
#'           with an error.
#' @importFrom likelihood.model loglik
#' @export
loglik.dfr_dist <- function(model, ...) {
    H <- cum_haz(model, ...)

    function(df, par = NULL, ...) {
        par <- get_params(par, model$par)

        observations <- get_observations(df, model$ob_col, model$delta_col)
        t <- observations$t
        delta <- observations$delta

        # A numerical cumulative hazard is faster for all the times at once. A
        # user-supplied one need not be vectorized.
        H_all <- if (is.null(model$cum_haz_rate)) {
            H(t, par, ...)
        } else {
            at_each_time(t, H, par, ...)
        }
        ll <- 0

        # Exact observations (delta = 1): log(h(t)) - H(t)
        exact_idx <- which(delta == 1)
        if (length(exact_idx) > 0) {
            t_exact <- t[exact_idx]
            h_exact <- at_each_time(t_exact, model$rate, par, ...)
            contrib <- sum(log(h_exact) - H_all[exact_idx])
            if (is.nan(contrib)) return(-Inf)
            ll <- ll + contrib
        }

        # Right-censored observations (delta = 0): -H(t)
        right_idx <- which(delta == 0)
        if (length(right_idx) > 0) {
            ll <- ll - sum(H_all[right_idx])
        }

        # Left-censored observations (delta = -1): log(1 - exp(-H(t)))
        left_idx <- which(delta == -1)
        if (length(left_idx) > 0) {
            ll <- ll + sum(log1p(-exp(-H_all[left_idx])))
        }

        if (is.nan(ll) || is.na(ll)) return(-Inf)
        ll
    }
}

#' Score function (gradient of log-likelihood) for dfr_dist
#'
#' Returns a function that computes the score (gradient of log-likelihood)
#' with respect to parameters. Uses user-provided score function if available,
#' otherwise falls back to numerical differentiation via numDeriv::grad, with
#' steps relative to the size of each parameter.
#'
#' @param model A dfr_dist object
#' @param ... Additional arguments passed to loglik
#' @return A function that computes the score vector
#' @importFrom likelihood.model score
#' @export
score.dfr_dist <- function(model, ...) {
    ll_fn <- loglik(model, ...)

    function(df, par = NULL, ...) {
        par <- get_params(par, model$par)
        observations <- get_observations(df, model$ob_col, model$delta_col)
        if (!is.null(model$score_fn)) {
            delta <- observations$delta
            if (!any(delta == -1)) {
                return(model$score_fn(df, par,
                    ob_col = model$ob_col, delta_col = model$delta_col, ...))
            }
        }
        # numDeriv takes fixed steps when a parameter is below about 1e-5, so
        # differentiate with respect to each parameter relative to its size.
        size <- parameter_size(par)
        numDeriv::grad(function(z) ll_fn(df, par = z * size, ...),
                       par / size) / size
    }
}

#' Hessian of log-likelihood for dfr_dist
#'
#' Returns a function that computes the Hessian matrix of the log-likelihood.
#' Uses user-provided Hessian function if available, otherwise falls back to
#' [algebraic.mle::numerical_fim()], whose steps suit the scale of each
#' parameter.
#'
#' @param model A dfr_dist object
#' @param ... Additional arguments passed to loglik
#' @return A function that computes the Hessian matrix
#' @importFrom likelihood.model hess_loglik
#' @export
hess_loglik.dfr_dist <- function(model, ...) {
    ll_fn <- loglik(model, ...)

    function(df, par = NULL, ...) {
        par <- get_params(par, model$par)
        observations <- get_observations(df, model$ob_col, model$delta_col)
        if (!is.null(model$hess_fn)) {
            delta <- observations$delta
            if (!any(delta == -1)) {
                return(model$hess_fn(df, par,
                    ob_col = model$ob_col, delta_col = model$delta_col, ...))
            }
        }
        information <- algebraic.mle::numerical_fim(
            function(p) ll_fn(df, par = p, ...), par)
        if (!is.null(information)) return(-information)
        # Not available where the log-likelihood is flat in some direction.
        size <- parameter_size(par)
        numDeriv::hessian(function(z) ll_fn(df, par = z * size, ...),
                          par / size) / outer(size, size)
    }
}

#' Retrieve the assumptions a DFR distribution makes about the data
#'
#' Returns a list of assumptions that the dynamic failure rate distribution
#' model makes about the underlying data and process.
#'
#' @param model A `dfr_dist` object
#' @param ... Additional arguments (ignored)
#' @return A character vector of model assumptions
#' @importFrom likelihood.model assumptions
#' @export
assumptions.dfr_dist <- function(model, ...) {
    c(
        "Non-negative hazard: h(t) >= 0 for all t > 0",
        "Cumulative hazard diverges: lim(t->Inf) H(t) = Inf",
        "Support is positive reals: t in (0, Inf)",
        "Observations are independent",
        "Censoring indicator convention: 1=exact, 0=right-censored, -1=left-censored",
        "Non-informative censoring: censoring mechanism independent of failure time"
    )
}

#' MLE solver for dfr_dist objects
#'
#' Returns a solver function that fits a dfr_dist model to survival data
#' using maximum likelihood estimation. The solver uses gradient-based
#' optimization (BFGS by default) with analytical or numerical gradients.
#'
#' @param object A `dfr_dist` object
#' @param ... Additional arguments passed to the log-likelihood, score, and
#'            Hessian constructors (e.g., integration parameters for cum_haz)
#' @return A solver function that accepts:
#'   - `df`: Data frame with observation times and censoring indicators
#'   - `par`: Initial parameter values (uses object's params if NULL)
#'   - `method`: Optimization method (default "BFGS")
#'   - `control`: Control parameters for optim()
#'   - `...`: Additional arguments passed to likelihood functions
#'
#' @details
#' The solver returns a `fisher_mle` object (from likelihood.model) containing:
#' - Parameter estimates
#' - Log-likelihood value at MLE
#' - Variance-covariance matrix (from Hessian)
#' - Convergence status
#'
#' Use methods like `coef()`, `vcov()`, `confint()`, `summary()` on the result.
#'
#' Each parameter is scaled by the size of its starting value, so a fit does not
#' depend on the unit of time. The solver then checks how far the solution is
#' from the maximum, as the length of the Newton step in standard errors. If it
#' is more than 0.01, the search continues from there. The search also continues
#' if `optim` ran out of iterations, unless `control` sets `maxit`. If the result
#' is still more than 0.1 standard errors from the maximum, `converged` is
#' `FALSE` and a warning is given. `SANN` results are not checked.
#'
#' @examples
#' \donttest{
#' # Exponential distribution
#' exp_dist <- dfr_dist(
#'   rate = function(t, par, ...) rep(par[1], length(t)),
#'   par = c(lambda = 1)
#' )
#'
#' # Simulate data
#' set.seed(42)
#' df <- data.frame(t = rexp(100, rate = 2), delta = 1)
#'
#' # Fit model
#' solver <- fit(exp_dist)
#' result <- solver(df, par = c(1))
#' summary(result)
#' confint(result)
#' }
#'
#' @importFrom generics fit
#' @importFrom stats optim
#' @importFrom utils modifyList
#' @export
fit.dfr_dist <- function(object, ...) {
    ll <- loglik(object, ...)
    s <- score(object, ...)
    H <- hess_loglik(object, ...)

    function(df, par = NULL,
             method = c("BFGS", "Nelder-Mead", "L-BFGS-B", "CG", "SANN"),
             control = list(), ...) {
        par <- require_params(par, params(object))

        method <- match.arg(method)
        maxit_given <- !is.null(control$maxit)
        parscale <- control$parscale
        control <- modifyList(list(fnscale = -1), control)
        control$parscale <- NULL

        # An error at the starting value is reported to the user. Later trial
        # points may leave the parameter space, which only means "worse".
        start_value <- ll(df, par, ...)
        trial <- function(p) {
            tryCatch(suppressWarnings(ll(df, p, ...)), error = function(e) -Inf)
        }
        # Subtracting `origin` keeps the relative tolerance of optim meaningful
        # when the log-likelihood itself is large.
        maximize <- function(par, parscale, origin) {
            sol <- optim(
                par = par,
                fn = function(p) trial(p) - origin,
                gr = if (method == "SANN") NULL else function(p) s(df, p, ...),
                method = method,
                control = c(control, list(parscale = parscale))
            )
            sol$value <- sol$value + origin
            c(list(optim = sol),
              distance_from_maximum(sol$par, s(df, sol$par, ...),
                                    H(df, sol$par, ...)))
        }

        if (is.null(parscale)) parscale <- parameter_size(par)
        best <- maximize(par, parscale,
                         if (is.finite(start_value)) start_value + 1 else 0)
        unfinished <- function(fit) {
            if (fit$optim$convergence != 0) return(!maxit_given)
            isTRUE(fit$distance > 0.01)
        }
        restart <- 0
        while (method != "SANN" && restart < 5 && unfinished(best)) {
            restart <- restart + 1
            candidate <- tryCatch(
                maximize(best$optim$par, best$unit, best$optim$value + 1),
                error = function(e) NULL)
            if (is.null(candidate) ||
                !isTRUE(candidate$optim$value > best$optim$value)) break
            best <- candidate
        }

        sol <- best$optim
        converged <- if (method == "SANN" || !best$regular) {
            sol$convergence == 0 && all(is.finite(best$score))
        } else {
            isTRUE(best$distance <= 0.1) && (sol$convergence == 0 || !maxit_given)
        }
        if (!converged) {
            warning("the fit did not reach the maximum of the likelihood; ",
                    "try other starting values", call. = FALSE)
        }

        likelihood.model::fisher_mle(
            par = sol$par,
            loglik_val = ll(df, sol$par, ...),
            hessian = best$hessian,
            score_val = best$score,
            nobs = nrow(df),
            converged = converged,
            optim_result = sol
        )
    }
}

# How far a solution is from the maximum: the length of the Newton step in
# standard errors. `unit` is about one standard error of each parameter.
# `regular` is FALSE where the information matrix is not positive definite, for
# example when only a combination of the parameters can be estimated.
distance_from_maximum <- function(par, score, hessian) {
    info <- -as.matrix(hessian)
    unit <- 1 / sqrt(abs(diag(info)))
    bad <- !is.finite(unit)
    unit[bad] <- parameter_size(par)[bad]
    out <- list(score = score, hessian = hessian, unit = unit,
                distance = NA_real_, regular = FALSE)
    slope <- score * unit
    scaled_info <- info * outer(unit, unit)
    if (all(is.finite(scaled_info), is.finite(slope))) {
        curvature <- eigen(scaled_info, symmetric = TRUE)
        step <- crossprod(curvature$vectors, slope)^2 /
            pmax(abs(curvature$values), 1e-6)
        out$distance <- sqrt(sum(step))
        out$regular <- all(curvature$values > 1e-6)
    }
    out
}
