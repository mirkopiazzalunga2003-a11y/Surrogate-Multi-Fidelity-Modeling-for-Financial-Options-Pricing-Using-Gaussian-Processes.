# ==============================================================================
# 07_constrained_continuous_mf.R -- No-arbitrage-constrained continuous MF
# (soft virtual-target conditioning)
# ==============================================================================
#
# Conditions an already-fitted continuous_MF model on soft virtual
# observations encoding the 5 no-arbitrage constraints (positivity,
# monotonicity in K, convexity in K, monotonicity in T).
#
# Two target scaling modes:
#   - "local" (default): targets and tolerances derived from the unconstrained
#     model's own local behaviour.
#   - "global": flat scalar targets (original Option A/B).
# ==============================================================================

#' 1-D derivative kernel for separable RBF
univ_deriv_kernel <- function(p, q, a, b, ell) {
  u <- outer(a, b, "-")
  g <- exp(-0.5 * u^2 / ell^2)
  n <- p + q
  gn <- switch(
    n + 1,
    g,
    -u / ell^2 * g,
    (1 / ell^2) * (u^2 / ell^2 - 1) * g,
    (u / ell^4) * (3 - u^2 / ell^2) * g,
    (1 / ell^4) * (3 - 6 * u^2 / ell^2 + u^4 / ell^4) * g
  )
  ((-1)^q) * gn
}

#' Multi-dimensional derivative-covariance block
k_block <- function(X1, ord1, X2, ord2, ell, sigma2) {
  D <- ncol(X1)
  Kb <- matrix(sigma2, nrow = nrow(X1), ncol = nrow(X2))
  for (d in 1:D) {
    Kb <- Kb * univ_deriv_kernel(ord1[d], ord2[d], X1[, d], X2[, d], ell[d])
  }
  Kb
}

#' Build a regular grid of virtual points
build_virtual_grid <- function(K_range, T_range, n_per_dim = 7) {
  Kg <- seq(K_range[1], K_range[2], length.out = n_per_dim)
  Tg <- seq(T_range[1], T_range[2], length.out = n_per_dim)
  expand.grid(K = Kg, T = Tg)
}

#' Check if virtual-grid spacing is smaller than the fitted length-scale
check_grid_resolution <- function(model, K_range, T_range, n_grid) {
  spacing_K <- diff(K_range) / (n_grid - 1)
  spacing_T <- diff(T_range) / (n_grid - 1)
  data.frame(
    dim = c("K", "T"),
    ell_phi = model$ell_phi,
    grid_spacing = c(spacing_K, spacing_T),
    too_coarse = c(spacing_K > model$ell_phi[1], spacing_T > model$ell_phi[2])
  )
}

#' Estimate local targets from the unconstrained model's own predictions
estimate_local_targets <- function(model, Vgrid, h_frac = 0.05, h2_frac = 0.15) {
  ell_phi <- model$ell_phi
  hK  <- ell_phi[1] * h_frac
  hT  <- ell_phi[2] * h_frac
  hK2 <- ell_phi[1] * h2_frac
  n_V <- nrow(Vgrid)
  K <- Vgrid[, 1]; Tt <- Vgrid[, 2]

  query <- rbind(
    data.frame(K = K,       T = Tt),       # center
    data.frame(K = K - hK,  T = Tt),       # K minus
    data.frame(K = K + hK,  T = Tt),       # K plus
    data.frame(K = K - hK2, T = Tt),       # K minus (2nd)
    data.frame(K = K + hK2, T = Tt),       # K plus  (2nd)
    data.frame(K = K,       T = Tt - hT),  # T minus
    data.frame(K = K,       T = Tt + hT)   # T plus
  )
  pred <- predict_continuous_MF(model, query)$mean

  f0   <- pred[1:n_V]
  fKm  <- pred[(n_V + 1):(2 * n_V)]
  fKp  <- pred[(2 * n_V + 1):(3 * n_V)]
  fKm2 <- pred[(3 * n_V + 1):(4 * n_V)]
  fKp2 <- pred[(4 * n_V + 1):(5 * n_V)]
  fTm  <- pred[(5 * n_V + 1):(6 * n_V)]
  fTp  <- pred[(6 * n_V + 1):(7 * n_V)]

  list(
    f0  = f0,
    dK  = (fKp - fKm) / (2 * hK),
    d2K = (fKp2 - 2 * f0 + fKm2) / (hK2^2),
    dT  = (fTp - fTm) / (2 * hT),
    h   = c(K = hK, T = hT, K2 = hK2)
  )
}

#' Fit the no-arbitrage-constrained continuous multifidelity model
#'
#' @param model        fitted continuous_MF object.
#' @param S0, r        spot and risk-free rate.
#' @param K_range,T_range ranges for virtual grid.
#' @param n_grid       resolution per dimension.
#' @param include      named list of logicals: positivity, mono_K, conv_K, mono_T.
#' @param type         "fixed" or "optimize" (Option A/B).
#' @param target_scale "local" (recommended) or "global".
#' @param ...          additional parameters for tolerances and targets.
#' @return object of class "constrained_continuous_MF".
fit_constrained_continuous_MF <- function(model, S0, r,
                                           K_range = NULL, T_range = NULL,
                                           n_grid = 7,
                                           include = list(positivity = TRUE,
                                                          mono_K = TRUE,
                                                          conv_K = TRUE,
                                                          mono_T = TRUE),
                                           type = c("fixed", "optimize"),
                                           target_scale = c("local", "global"),
                                           eps_mono_K = 0.01,
                                           eps_conv_K = 1e-3,
                                           eps_mono_T = 0.01,
                                           sigma_pos2 = 1e-4,
                                           sigma_mk2  = 1e-4,
                                           sigma_ck2  = 1e-6,
                                           sigma_mt2  = 1e-4,
                                           h_frac = 0.05,
                                           relative_tol = 0.5,
                                           sigma2_floor = 1e-6,
                                           gamma_bounds = list(mono_K = c(0.1, 10),
                                                               conv_K = c(0.1, 10),
                                                               mono_T = c(0.1, 10)),
                                           jitter = 1e-8) {

  stopifnot(inherits(model, "continuous_MF"))
  type <- match.arg(type)
  target_scale <- match.arg(target_scale)

  X <- model$X; t <- model$t; y <- model$y
  ell_phi <- model$ell_phi; sigma_phi2 <- model$sigma_phi2
  ell_delta <- model$ell_delta; sigma_delta2 <- model$sigma_delta2
  alpha <- model$alpha; sigma_n2 <- model$sigma_n2

  if (is.null(K_range)) K_range <- range(X[, 1])
  if (is.null(T_range)) T_range <- range(X[, 2])

  Vgrid <- as.matrix(build_virtual_grid(K_range, T_range, n_grid))
  n_V <- nrow(Vgrid)

  intrinsic <- pmax(0, S0 - Vgrid[, 1] * exp(-r * Vgrid[, 2]))

  need_local <- (target_scale == "local") &&
    (isTRUE(include$mono_K) || isTRUE(include$conv_K) ||
       isTRUE(include$mono_T) || isTRUE(include$positivity))
  loc <- if (need_local) estimate_local_targets(model, Vgrid, h_frac) else NULL

  # Assemble constraint groups
  groups <- list(
    F = list(X = X, order = c(0, 0), y = y, sigma2 = rep(sigma_n2, nrow(X)), is_value = TRUE)
  )

  if (isTRUE(include$positivity)) {
    if (target_scale == "local") {
      margin <- pmax(loc$f0 - intrinsic, 0)
      sigma2_pos <- pmax((relative_tol * margin)^2, sigma2_floor)
    } else {
      sigma2_pos <- rep(sigma_pos2, n_V)
    }
    groups$POS <- list(X = Vgrid, order = c(0, 0), y = intrinsic,
                        sigma2 = sigma2_pos, is_value = TRUE)
  }

  add_deriv_group <- function(key, order, sign, eps_global, sigma_global, local_vec) {
    if (target_scale == "local") {
      base_profile <- abs(local_vec)
      sigma2 <- pmax((relative_tol * base_profile)^2, sigma2_floor)
    } else {
      base_profile <- rep(eps_global, n_V)
      sigma2 <- rep(sigma_global, n_V)
    }
    list(X = Vgrid, order = order, base_profile = base_profile, sign = sign,
         sigma2 = sigma2, is_value = FALSE, gamma_key = key)
  }

  if (isTRUE(include$mono_K)) {
    groups$MK <- add_deriv_group("mono_K", c(1, 0), -1, eps_mono_K, sigma_mk2,
                                  if (target_scale == "local") loc$dK else NULL)
  }
  if (isTRUE(include$conv_K)) {
    groups$CK <- add_deriv_group("conv_K", c(2, 0), +1, eps_conv_K, sigma_ck2,
                                  if (target_scale == "local") loc$d2K else NULL)
  }
  if (isTRUE(include$mono_T)) {
    groups$MT <- add_deriv_group("mono_T", c(0, 1), +1, eps_mono_T, sigma_mt2,
                                  if (target_scale == "local") loc$dT else NULL)
  }

  gnames <- names(groups)
  sizes  <- sapply(groups, function(g) nrow(g$X))
  n_tot  <- sum(sizes)

  idx_list <- list(); pos <- 1
  for (gi in gnames) {
    idx_list[[gi]] <- pos:(pos + sizes[[gi]] - 1)
    pos <- pos + sizes[[gi]]
  }

  K_aug <- matrix(0, n_tot, n_tot)
  H_aug <- unlist(lapply(groups, function(g) if (g$is_value) rep(1, nrow(g$X)) else rep(0, nrow(g$X))))

  for (gi in gnames) {
    for (gj in gnames) {
      idxi <- idx_list[[gi]]; idxj <- idx_list[[gj]]
      Kblock <- k_block(groups[[gi]]$X, groups[[gi]]$order,
                         groups[[gj]]$X, groups[[gj]]$order,
                         ell_phi, sigma_phi2)

      if (gi == "F" && gj == "F") {
        K_delta <- sigma_delta2 * rbf_aniso(groups$F$X, groups$F$X, ell_delta)
        Tmin_a  <- outer(t, t, pmin) ^ alpha
        Kblock  <- Kblock + K_delta * Tmin_a
      }

      K_aug[idxi, idxj] <- Kblock
    }
    diag(K_aug)[idx_list[[gi]]] <- diag(K_aug)[idx_list[[gi]]] + groups[[gi]]$sigma2 + jitter
  }

  R <- chol(K_aug)

  assemble_y_aug <- function(gamma_mult) {
    unlist(lapply(gnames, function(gi) {
      g <- groups[[gi]]
      if (isTRUE(g$is_value)) {
        g$y
      } else {
        g$sign * g$base_profile * gamma_mult[[g$gamma_key]]
      }
    }))
  }

  deriv_keys <- vapply(gnames, function(gi) {
    gk <- groups[[gi]]$gamma_key
    if (is.null(gk)) NA_character_ else gk
  }, character(1))
  deriv_keys <- deriv_keys[!is.na(deriv_keys)]

  if (type == "fixed" || length(deriv_keys) == 0) {
    gamma_used <- setNames(rep(1, length(deriv_keys)), deriv_keys)
    y_aug <- assemble_y_aug(gamma_used)
  } else {
    log_gamma0 <- setNames(rep(0, length(deriv_keys)), deriv_keys)
    bnds  <- gamma_bounds[deriv_keys]
    lower <- log(vapply(bnds, `[`, numeric(1), 1))
    upper <- log(vapply(bnds, `[`, numeric(1), 2))

    neg_log_marglik_gamma <- function(log_gamma) {
      gamma_mult <- exp(log_gamma); names(gamma_mult) <- deriv_keys
      y_aug_g <- assemble_y_aug(gamma_mult)
      Kinv_y <- solve_via_chol(R, y_aug_g)
      Kinv_H <- solve_via_chol(R, H_aug)
      mu_g   <- sum(H_aug * as.numeric(Kinv_y)) / sum(H_aug * as.numeric(Kinv_H))
      resid      <- y_aug_g - mu_g * H_aug
      Kinv_resid <- solve_via_chol(R, resid)
      quad       <- sum(resid * as.numeric(Kinv_resid))
      logdet     <- 2 * sum(log(diag(R)))
      nll <- 0.5 * quad + 0.5 * logdet + (length(y_aug_g) / 2) * log(2 * pi)
      if (!is.finite(nll)) return(1e10)
      nll
    }

    opt <- optim(par = log_gamma0, fn = neg_log_marglik_gamma,
                 method = "L-BFGS-B", lower = lower, upper = upper)
    gamma_used <- exp(opt$par); names(gamma_used) <- deriv_keys
    y_aug <- assemble_y_aug(gamma_used)
  }

  Kinv_y <- solve_via_chol(R, y_aug)
  Kinv_H <- solve_via_chol(R, H_aug)
  mu_hat <- sum(H_aug * as.numeric(Kinv_y)) / sum(H_aug * as.numeric(Kinv_H))

  cmodel <- list(
    groups = groups, idx_list = idx_list, gnames = gnames,
    ell_phi = ell_phi, sigma_phi2 = sigma_phi2,
    mu_hat = mu_hat, R = R, y_aug = y_aug, H_aug = H_aug,
    jitter = jitter, base_model = model,
    type = type, target_scale = target_scale, fitted_gamma = gamma_used
  )
  class(cmodel) <- "constrained_continuous_MF"
  cmodel
}

#' Predict from constrained continuous MF model
predict_constrained_continuous_MF <- function(model, newdata) {
  Xnew <- as.matrix(newdata[, c("K", "T"), drop = FALSE])
  n_new <- nrow(Xnew)

  K_star <- matrix(0, n_new, length(model$y_aug))
  for (gi in model$gnames) {
    idxi <- model$idx_list[[gi]]
    K_star[, idxi] <- k_block(Xnew, c(0, 0),
                               model$groups[[gi]]$X, model$groups[[gi]]$order,
                               model$ell_phi, model$sigma_phi2)
  }

  resid      <- model$y_aug - model$mu_hat * model$H_aug
  Kinv_resid <- solve_via_chol(model$R, resid)
  mean_pred  <- as.numeric(model$mu_hat + K_star %*% Kinv_resid)

  k_star_star <- model$sigma_phi2
  M <- solve_via_chol(model$R, t(K_star))
  var_pred <- k_star_star - colSums(t(K_star) * M)
  var_pred[var_pred < 0] <- 0

  list(mean = mean_pred, sd = sqrt(var_pred))
}