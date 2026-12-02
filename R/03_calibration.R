# ==============================================================================
# 03_calibration.R -- Heston parameter calibration via Euler-discretized MLE
# ==============================================================================

#' Negative log-likelihood of the Heston model under an Euler discretization
#'
#' Treats (return, variance-increment) at each day as a bivariate Gaussian
#' with a mean and covariance implied by the Euler discretization of the
#' Heston SDE system. Used as the objective for `optim()` in the workflow
#' script to calibrate (mu, kappa, theta, xi, rho) from historical
#' returns and the realized-variance proxy.
#'
#' @param params  numeric vector of length 5: c(mu, kappa, theta, xi, rho).
#'   \item{mu}{drift / expected return of the underlying}
#'   \item{kappa}{mean-reversion speed of variance}
#'   \item{theta}{long-run variance level}
#'   \item{xi}{volatility of variance}
#'   \item{rho}{correlation between price and variance innovations}
#' @param dt      numeric. Time step between observations (1/252 for daily data).
#' @param ret_vec numeric vector. Daily log returns, aligned with v_vec.
#' @param v_vec   numeric vector. Realized-variance proxy series.
#'
#' @return numeric scalar: the negative log-likelihood (Inf / 1e10 for
#'   parameter values that violate positivity/definiteness constraints).
heston_mle_objective <- function(params, dt, ret_vec, v_vec) {

  mu    <- params[1]  # stock expected return
  kappa <- params[2]
  theta <- params[3]
  xi    <- params[4]
  rho   <- params[5]

  # Constraint
  if (kappa <= 0 || theta <= 0 || xi <= 0 || abs(rho) >= 1) return(Inf)

  n_days <- length(v_vec)
  neg_log_likelihood <- 0
  log_2pi <- log(2 * pi)

  for (t in 1:(n_days - 1)) {
    v_t      <- v_vec[t]
    v_next   <- v_vec[t + 1]
    dx_t     <- ret_vec[t]

    # residuals
    epsilon_S <- dx_t - (mu - 0.5 * v_t) * dt
    epsilon_v <- v_next - v_t - kappa * (theta - v_t) * dt

    # var and cov of residuals
    var_S <- v_t * dt
    var_v <- (xi^2) * v_t * dt
    cov_Sv <- rho * xi * v_t * dt

    # residual log likelihood
    det_Sigma <- var_S * var_v - cov_Sv^2
    if (det_Sigma <= 0) return(Inf)

    quad_form <- (var_v * epsilon_S^2 - 2 * cov_Sv * epsilon_S * epsilon_v +
                    var_S * epsilon_v^2) / det_Sigma
    daily_nll <- 0.5 * log(det_Sigma) + 0.5 * quad_form + log_2pi

    # sum daily likelihood
    neg_log_likelihood <- neg_log_likelihood + daily_nll
  }

  if (is.na(neg_log_likelihood) || is.nan(neg_log_likelihood) || is.infinite(neg_log_likelihood)) {
    return(1e10)
  }

  return(neg_log_likelihood)
}

#' Sanity-check a calibrated Heston fit before using it to price options
#'
#' Flags two common failure modes that silently produce near-zero option
#' prices without erroring: (1) a parameter landing exactly on its optim()
#' bound (calibration didn't really converge, it just got stopped at the
#' box constraint -- often happens when a date range has very low realized
#' volatility), and (2) v0/theta being small enough that the resulting
#' annualized vol is negligible. Run this right after optim() and before
#' pricing anything.
#'
#' @param par          named numeric vector, fit$par from the calibration optim().
#' @param lower,upper  the bounds passed to optim().
#' @param v0_final     numeric, the v0 used for pricing (tail(v_vec, 1)).
#' @param tol          relative tolerance for "on the bound". Default 1e-3.
#' @return invisibly, a list(ok = logical, messages = character vector);
#'   also prints a warning for each issue found.
sanity_check_calibration <- function(par, lower, upper, v0_final, tol = 1e-3) {
  msgs <- character(0)

  on_bound <- abs(par - lower) < tol * pmax(abs(lower), 1) |
              abs(par - upper) < tol * pmax(abs(upper), 1)
  if (any(on_bound)) {
    msgs <- c(msgs, sprintf(
      "Parameter(s) hit their optim() bound: %s. Calibration likely did not converge to an interior optimum for this date range -- widen the bound or inspect the return series.",
      paste(names(par)[on_bound], collapse = ", ")))
  }

  ann_vol_v0 <- sqrt(pmax(v0_final, 0))
  ann_vol_theta <- sqrt(pmax(par["theta"], 0))
  if (ann_vol_v0 < 0.03 || ann_vol_theta < 0.03) {
    msgs <- c(msgs, sprintf(
      "Very low calibrated volatility (sqrt(v0)=%.4f, sqrt(theta)=%.4f). Near-ATM, short-maturity option prices will be genuinely tiny (fractions of a cent) and can round to 0.0000 at 4 decimals even though the model isn't broken -- print with more digits before concluding prices are exactly zero.",
      ann_vol_v0, ann_vol_theta))
  }

  if (length(msgs) > 0) for (m in msgs) warning(m, call. = FALSE)
  invisible(list(ok = length(msgs) == 0, messages = msgs))
}
