get_params <- function(par, default = NULL) {
    if (is.null(par) || all(is.na(par))) {
        return(default)
    }
    if (!is.null(default) && length(par) != length(default)) {
        stop(sprintf(
            "Parameter length mismatch: got %d, expected %d",
            length(par), length(default)
        ))
    }
    if (!is.null(default)) {
        par[is.na(par)] <- default[is.na(par)]
    }
    par
}

require_params <- function(par, default) {
    par <- get_params(par, default)
    if (is.null(par)) {
        stop("Parameters required: provide via 'par' argument or in distribution object")
    }
    par
}

get_delta <- function(df, delta_col = "delta") {
    delta <- if (delta_col %in% names(df)) df[[delta_col]] else rep(1, nrow(df))
    if (!(is.numeric(delta) || is.logical(delta)) ||
        !is.null(dim(delta)) || length(delta) != nrow(df) ||
        anyNA(delta) || any(!delta %in% c(-1, 0, 1))) {
        stop("event indicators must be non-missing numeric or logical values ",
             "coded 1 (exact), 0 (right-censored), or -1 (left-censored)",
             call. = FALSE)
    }
    delta
}

# Validate once at each inference entry point, including analytical derivatives
# that bypass loglik(). A missing status column still means all events observed.
get_observations <- function(df, ob_col = "t", delta_col = "delta") {
    if (!is.data.frame(df)) {
        stop("observations must be a data frame", call. = FALSE)
    }
    t <- df[[ob_col]]
    if (!is.numeric(t) || !is.null(dim(t)) || length(t) != nrow(df) ||
        any(!is.finite(t)) || any(t < 0)) {
        stop("observation times in '", ob_col,
             "' must be finite, non-negative numeric values", call. = FALSE)
    }
    list(t = t, delta = get_delta(df, delta_col))
}

# Hazard or cumulative hazard at each observation time. Observations are
# evaluated one at a time because a user-supplied hazard need not be vectorized.
# A covariate with one value per row would give several hazards for each time,
# and adding those up would be a wrong likelihood.
at_each_time <- function(t, f, par, ...) {
    vapply(t, function(ti) {
        value <- f(ti, par, ...)
        if (length(value) != 1L) {
            stop("the hazard returned ", length(value), " values for one ",
                 "time. An additional argument such as a covariate must be a ",
                 "single value shared by every row; covariates that differ ",
                 "between rows are not supported", call. = FALSE)
        }
        as.numeric(value)
    }, numeric(1L))
}

# Magnitude of each parameter, for steps and scales relative to its size.
parameter_size <- function(par) {
    size <- abs(as.numeric(par))
    size[size == 0 | !is.finite(size)] <- 1
    size
}

# One bound for each parameter.
expand_bound <- function(bound, n) {
    if (!is.numeric(bound) || anyNA(bound) || !length(bound) %in% c(1L, n)) {
        stop("a bound must be a single number or one number for each parameter",
             call. = FALSE)
    }
    rep_len(bound, n)
}

# Move parameters to the nearest point within the bounds. optim() divides the
# bounds by the parameter scale, so a parameter at a bound can miss it by a
# rounding error, and is put exactly on it here.
within_bounds <- function(par, lower, upper) {
    slack <- 1e-14 * abs(par)
    at_lower <- which(par - lower <= slack)
    at_upper <- which(upper - par <= slack)
    par[at_lower] <- lower[at_lower]
    par[at_upper] <- upper[at_upper]
    par
}

# The part of a score or Hessian that n events contribute. Without events it is
# 0, also where the rate x is 0.
events_over <- function(n, x) {
    if (n == 0) 0 else n / x
}

# Terms such as t^k * log(t) tend to 0 as t goes to 0, but evaluate to NaN there.
zero_at_zero <- function(t, value) {
    value[t == 0] <- 0
    value
}
