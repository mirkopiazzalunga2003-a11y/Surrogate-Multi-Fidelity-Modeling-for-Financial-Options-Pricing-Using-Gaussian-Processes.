# ==============================================================================
# 02_heston_model.R -- Heston Monte Carlo option pricer + path plotting
# ==============================================================================

#' Price a European Call/Put under the Heston model via Monte Carlo
#'
#' Simulates correlated log-price / variance paths with a full-truncation
#' Euler scheme (variance clipped at 0 at every step) and discounts the
#' terminal payoff. Accepts pre-generated standard normals (Z1, Z2) so it
#' can be driven by Common Random Numbers across different n.steps.
#'
#' @param S            numeric. Spot price.
#' @param K            numeric. Strike price.
#' @param T            numeric. Time to maturity, in years.
#' @param r            numeric. Risk-free rate (annualized, continuously compounded).
#' @param v0           numeric. Instantaneous variance at t = 0.
#' @param kappa        numeric. Mean-reversion speed of variance.
#' @param theta        numeric. Long-run variance level.
#' @param xi           numeric. Volatility of variance ("vol of vol").
#' @param rho          numeric. Correlation between price and variance Brownian motions.
#' @param n.sim        integer. Number of Monte Carlo paths. Default 50000.
#' @param n.steps      integer. Number of time steps (discretization fidelity).
#' @param type         character. "Call" or "Put".
#' @param Z1, Z2       optional numeric matrices, n.sim x n.steps, of standard
#'                     normals. If NULL, drawn internally with rnorm() (no CRN).
#' @param return_paths logical. If TRUE, also returns full S/v path matrices
#'                     (memory-heavy). Default FALSE.
#'
#' @return list with:
#'   \item{option_price}{numeric, discounted MC price}
#'   \item{S, v}{n.sim x (n.steps+1) path matrices, only if return_paths = TRUE}
Heston.MC <- function(S, K, T, r,
                       v0, kappa, theta, xi, rho,
                       n.sim = 50000,
                       n.steps = 100,
                       type = "Call",
                       Z1 = NULL, Z2 = NULL,
                       return_paths = FALSE) {

  if (is.null(Z1)) Z1 <- matrix(rnorm(n.sim * n.steps), nrow = n.sim, ncol = n.steps)
  if (is.null(Z2)) Z2 <- matrix(rnorm(n.sim * n.steps), nrow = n.sim, ncol = n.steps)

  stopifnot(nrow(Z1) == n.sim, ncol(Z1) == n.steps,
            nrow(Z2) == n.sim, ncol(Z2) == n.steps)

  W_S <- Z1
  W_v <- rho * Z1 + sqrt(1 - rho^2) * Z2
  dt <- T / n.steps

  if (return_paths) {
    log_S <- matrix(0, nrow = n.sim, ncol = n.steps + 1)
    v     <- matrix(0, nrow = n.sim, ncol = n.steps + 1)
    log_S[, 1] <- log(S)
    v[, 1] <- v0

    for (t in 1:n.steps) {
      v_curr_pos <- pmax(v[, t], 0)
      log_S[, t + 1] <- log_S[, t] + (r - 0.5 * v_curr_pos) * dt +
        sqrt(v_curr_pos) * sqrt(dt) * W_S[, t]
      v[, t + 1] <- pmax(
        v[, t] + kappa * (theta - v_curr_pos) * dt +
          xi * sqrt(v_curr_pos) * sqrt(dt) * W_v[, t], 0)
    }
    S_T <- exp(log_S[, n.steps + 1])
  } else {
    log_S_curr <- rep(log(S), n.sim)
    v_curr <- rep(v0, n.sim)

    for (t in 1:n.steps) {
      v_curr_pos <- pmax(v_curr, 0)
      log_S_next <- log_S_curr + (r - 0.5 * v_curr_pos) * dt +
        sqrt(v_curr_pos) * sqrt(dt) * W_S[, t]
      v_next <- pmax(
        v_curr + kappa * (theta - v_curr_pos) * dt +
          xi * sqrt(v_curr_pos) * sqrt(dt) * W_v[, t], 0)
      log_S_curr <- log_S_next
      v_curr <- v_next
    }
    S_T <- exp(log_S_curr)
  }

  if (type == "Call") {
    payoffs <- pmax(S_T - K, 0)
  } else if (type == "Put") {
    payoffs <- pmax(K - S_T, 0)
  } else stop("type must be Call or Put")

  option_price <- exp(-r * T) * mean(payoffs)

  if (return_paths) {
    return(list(option_price = option_price, S = exp(log_S), v = v))
  } else {
    return(list(option_price = option_price))
  }
}
