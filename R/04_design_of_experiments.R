# ==============================================================================
# 04_design_of_experiments.R -- Nested LHS design + multifidelity responses
# ==============================================================================

#' Build a nested maximin-LHS design over (Strike, Maturity)
#'
#' Generates N_L low-fidelity points on a continuous [K_min,K_max] x
#' [T_min,T_max] grid via a maximin Latin Hypercube, then selects N_H of them
#' as the high-fidelity subset using k-medoids (PAM) on the scaled design so
#' the HF points are well spread out. X_H is guaranteed to be a *subset* of
#' X_L (a "nested" design), which is what fit_multifidelity_CK() requires.
#'
#' @param S0          numeric. Spot price, used to center the strike range.
#' @param N_L         integer. Number of low-fidelity design points. Default 200.
#' @param N_H         integer. Number of high-fidelity points to select
#'                    (must be <= N_L). Default 20.
#' @param K_perc_min  numeric. Lower bound of strike range as a fraction of S0.
#' @param K_perc_max  numeric. Upper bound of strike range as a fraction of S0.
#' @param T_min       numeric. Minimum maturity (years).
#' @param T_max       numeric. Maximum maturity (years).
#'
#' @return list with:
#'   \item{X_L}{data.frame(K, T), N_L rows -- low-fidelity design}
#'   \item{X_H}{data.frame(K, T), N_H rows, subset of X_L -- high-fidelity design}
generate_maximin_nested_design <- function(
    S0,
    N_L = 200,
    N_H = 20,
    K_perc_min = 0.9,
    K_perc_max = 1.1,
    T_min = 0.05,
    T_max = 1
) {

  # 1) Discrete strike levels
  K_min <- ceiling(S0 * K_perc_min)
  K_max <- floor(S0 * K_perc_max)
  K_levels <- K_min:K_max

  if (N_H > N_L) {
    stop("N_H cannot be greater than N_L")
  }

  # 2) Continuous LHS on [0,1]^2
  X_norm <- maximinLHS(n = N_L, k = 2)

  # 3) Map to the real domain
  K_idx <- floor(X_norm[, 1] * length(K_levels)) + 1
  K_idx[K_idx > length(K_levels)] <- length(K_levels)

  X_L <- data.frame(
    K = K_levels[K_idx],
    T = T_min + X_norm[, 2] * (T_max - T_min)
  )

  X_mat <- as.matrix(X_L)

  # 4) Scaling (needed for clustering)
  X_scaled <- scale(X_mat)

  # 5) Select HF points via k-medoids (PAM)
  pam_fit <- pam(X_scaled, k = N_H)

  selected <- pam_fit$id.med

  # 6) Nested HF design
  X_H <- X_L[selected, ]

  return(list(
    X_L = X_L,
    X_H = X_H
  ))
}

#' Evaluate low- and high-fidelity Heston MC responses over a design
#'
#' Prices every point in X_L at l.nsteps (coarse discretization, cheap) and
#' every point in X_H at h.nsteps (fine discretization, expensive), using
#' the SAME n.sim for both -- so the low/high discrepancy is driven purely
#' by time discretization, which is what the continuous multifidelity
#' model's fidelity parameter t = 1/n.steps is meant to capture. Also times
#' both evaluation passes (used by the sensitivity-analysis / benchmarking
#' scripts to report data-generation cost alongside fit/predict cost).
#'
#' Reads S0, risk_free_rate, v0_final, kappa_est, theta_est, xi_est, rho_est
#' from the calling environment (set by the calibration step in main.R).
#'
#' @param X_L,X_H     data.frame(K, T). Low/high-fidelity design points.
#' @param option_type character. "Call" or "Put".
#' @param h.nsteps    integer. Time steps for the high-fidelity evaluations.
#' @param l.nsteps    integer. Time steps for the low-fidelity evaluations.
#'
#' @return list with:
#'   \item{y_L, y_H}{numeric vectors, option prices at X_L / X_H}
#'   \item{time_L_ms, time_H_ms}{numeric, wall-clock time for each pass (ms)}
#'   \item{data_cost_ms}{numeric, time_L_ms + time_H_ms}
compute_multifidelity_responses <- function(X_L, X_H, option_type = "Call",
                                             h.nsteps = 100, l.nsteps = 30) {
  
  # Calcolo Low-Fidelity e tracciamento tempo (in ms)
  time_L <- system.time({
    y_L <- sapply(1:nrow(X_L), function(i) {
      Heston.MC(S = S0, K = X_L$K[i], T = X_L$T[i], r = risk_free_rate,
                v0 = v0_final, kappa = kappa_est, theta = theta_est,
                xi = xi_est, rho = rho_est, n.sim = 30000, n.steps = l.nsteps,
                type = option_type)$option_price
    })
  })[["elapsed"]] * 1000

  # Calcolo High-Fidelity e tracciamento tempo (in ms)
  time_H <- system.time({
    y_H <- sapply(1:nrow(X_H), function(i) {
      Heston.MC(S = S0, K = X_H$K[i], T = X_H$T[i], r = risk_free_rate,
                v0 = v0_final, kappa = kappa_est, theta = theta_est,
                xi = xi_est, rho = rho_est, n.sim = 30000, n.steps = h.nsteps,
                type = option_type)$option_price
    })
  })[["elapsed"]] * 1000

  list(
    y_L = y_L, 
    y_H = y_H,
    time_L_ms = time_L,
    time_H_ms = time_H,
    data_cost_ms = time_L + time_H
  )
}