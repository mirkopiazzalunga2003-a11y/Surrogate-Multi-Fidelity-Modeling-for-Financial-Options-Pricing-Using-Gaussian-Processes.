# ==============================================================================
# 09_continuous_constrained_projection.R -- Hard no-arbitrage projection for continuous MF
# ==============================================================================
# Projects the unconstrained continuous_MF prediction onto the no-arbitrage
# feasible set via QP (osqp). Uses predict_continuous_MF().
# ==============================================================================

#' Project continuous multifidelity model onto no-arbitrage constraints
#'
#' @param model_continuous_MF object from fit_continuous_MF() (unconstrained).
#' @param S0       spot price.
#' @param K_perc_min,K_perc_max strike range as fraction of S0.
#' @param T_min,T_max maturity range.
#' @param r        risk-free rate.
#' @param Nk,Nt    grid resolution.
#' @param use_variance logical: weight by variance (diagonal) or not.
#' @param corr     logical: use full covariance (only if use_variance=TRUE).
#' @param epsilon_margin slack for intrinsic lower bound.
#' @return data.frame(K, T, Price, Idx) of projected surface.
resolve_all_arbitrages_continuous_MF <- function(model_continuous_MF,
                                                  S0 = NULL,
                                                  K_perc_min = 0.75,
                                                  K_perc_max = 1.25,
                                                  T_min = 0.04,
                                                  T_max = 1.1,
                                                  r = 0.04,
                                                  Nk = 50,
                                                  Nt = 50,
                                                  use_variance = FALSE,
                                                  corr = FALSE,
                                                  epsilon_margin = 1e-4) {
  if (is.null(S0)) S0 <- get("S0", envir = parent.frame())

  K_test_seq <- seq(K_perc_min * S0, K_perc_max * S0, length.out = Nk)
  T_test_seq <- seq(T_min, T_max, length.out = Nt)
  X_test <- expand.grid(K = K_test_seq, T = T_test_seq)
  N <- nrow(X_test)

  pred <- predict_continuous_MF(model_continuous_MF, X_test, cov.compute = corr && use_variance)
  mu_raw <- pred$mean

  if (use_variance) {
    if (corr) {
      Sigma <- pred$cov
      Sigma_stable <- Sigma + diag(1e-6, nrow(Sigma))
      U <- chol(Sigma_stable)
      Sigma_inv <- chol2inv(U)
      P_mat <- 2 * Sigma_inv
      q_vec <- -2 * as.numeric(Sigma_inv %*% mu_raw)
    } else {
      sd_pred <- pmax(pred$sd, 1e-6)
      variance_H <- sd_pred^2 + 1e-6
      P_mat <- Diagonal(N, 2 / variance_H)
      q_vec <- -2 * mu_raw / variance_H
    }
  } else {
    P_mat <- Diagonal(N, 2)
    q_vec <- -2 * mu_raw
  }

  get_idx <- function(i, j) i + (j - 1) * Nk

  A_i <- integer(); A_j <- integer(); A_x <- numeric()
  l_list <- list(); u_list <- list()
  row_offset <- 0

  # Monotonicity in K
  rows_mono_K <- (Nk - 1) * Nt
  for (j in 1:Nt) {
    for (i in 1:(Nk - 1)) {
      r_idx <- row_offset + (i + (j - 1) * (Nk - 1))
      A_i <- c(A_i, r_idx, r_idx)
      A_j <- c(A_j, get_idx(i + 1, j), get_idx(i, j))
      A_x <- c(A_x, 1, -1)
    }
  }
  l_list[[1]] <- rep(-Inf, rows_mono_K)
  u_list[[1]] <- rep(0, rows_mono_K)
  row_offset <- row_offset + rows_mono_K

  # Convexity in K
  rows_conv_K <- (Nk - 2) * Nt
  for (j in 1:Nt) {
    for (i in 2:(Nk - 1)) {
      r_idx <- row_offset + ((i - 1) + (j - 1) * (Nk - 2))
      A_i <- c(A_i, r_idx, r_idx, r_idx)
      A_j <- c(A_j, get_idx(i + 1, j), get_idx(i, j), get_idx(i - 1, j))
      A_x <- c(A_x, 1, -2, 1)
    }
  }
  l_list[[2]] <- rep(0, rows_conv_K)
  u_list[[2]] <- rep(Inf, rows_conv_K)
  row_offset <- row_offset + rows_conv_K

  # Calendar monotonicity in T
  rows_cal_T <- Nk * (Nt - 1)
  for (j in 1:(Nt - 1)) {
    for (i in 1:Nk) {
      r_idx <- row_offset + (i + (j - 1) * Nk)
      A_i <- c(A_i, r_idx, r_idx)
      A_j <- c(A_j, get_idx(i, j + 1), get_idx(i, j))
      A_x <- c(A_x, 1, -1)
    }
  }
  l_list[[3]] <- rep(0, rows_cal_T)
  u_list[[3]] <- rep(Inf, rows_cal_T)
  row_offset <- row_offset + rows_cal_T

  # Intrinsic lower bound
  intrinsic_lower_bound <- pmax(S0 - X_test$K * exp(-r * X_test$T), 0) - epsilon_margin
  for (idx in 1:N) {
    r_idx <- row_offset + idx
    A_i <- c(A_i, r_idx)
    A_j <- c(A_j, idx)
    A_x <- c(A_x, 1)
  }
  l_list[[4]] <- intrinsic_lower_bound
  u_list[[4]] <- rep(Inf, N)
  row_offset <- row_offset + N

  A_global <- sparseMatrix(i = A_i, j = A_j, x = A_x, dims = c(row_offset, N))
  l_global <- unlist(l_list)
  u_global <- unlist(u_list)

  settings <- osqpSettings(verbose = FALSE, eps_abs = 1e-5, eps_rel = 1e-5)
  res <- solve_osqp(P = P_mat, q = q_vec, A = A_global, l = l_global, u = u_global, pars = settings)

  data.frame(
    K = X_test$K,
    T = X_test$T,
    Price = res$x,
    Idx = 1:N
  )
}

#' Bilinear interpolation of projected continuous MF surface
evaluate_constrained_points_continuous_MF <- function(X_new, model_continuous_MF,
                                                       use_variance = FALSE,
                                                       corr = FALSE,
                                                       ...) {
  global_surface <- resolve_all_arbitrages_continuous_MF(
    model_continuous_MF,
    use_variance = use_variance,
    corr = corr,
    ...
  )
  K_coords <- sort(unique(global_surface$K))
  T_coords <- sort(unique(global_surface$T))
  Z_matrix <- matrix(global_surface$Price,
                      nrow = length(K_coords),
                      ncol = length(T_coords),
                      byrow = FALSE)
  grid_obj <- list(x = K_coords, y = T_coords, z = Z_matrix)
  fields::interp.surface(grid_obj, as.matrix(X_new[, c("K", "T")]))
}