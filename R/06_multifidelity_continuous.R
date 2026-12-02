# ==============================================================================
# 06_multifidelity_continuous.R -- Continuous multifidelity GP
# ==============================================================================
#
# Model:  f(x, t) = phi(x) + delta(x, t)
#   phi(x)     ~ GP(mu, k_phi(x,x'))                        true zero-discretization process
#   delta(x,t) ~ GP(0, k_x^delta(x,x') * min(t,t')^alpha)    vanishes as t -> 0
#
# Fidelity mapping: t = 1 / n.steps (t -> 0 as n.steps -> infinity).
# k_phi, k_x^delta: pick any of rbf / exponential / matern32 / matern52
# (anisotropic, one length-scale per input dimension) via get_kernel().
#
# Hyperparameters estimated jointly by MLE in fit_continuous_MF() (unless
# alpha_fixed is supplied, e.g. from estimate_heston_convergence()):
#   ell_phi, sigma_phi2     length-scales / variance of phi
#   ell_delta, sigma_delta2 length-scales / variance of the discretization-error field
#   alpha                   error-scaling exponent, (0, 6]
#   sigma_n2                nugget
#   mu_hat                  constant mean of phi, profiled out via GLS
#
# File layout: 1) kernels  2) kernel selector  3) dataset builder
# 4) Cholesky solver  5-6) marginal likelihood (alpha free / fixed)
# 7) fit  8) predict  9) MC discretization-order estimator
# ==============================================================================

# ============================================================
# 1. KERNELS
# ============================================================

#' Anisotropic squared-exponential (Gaussian RBF) kernel matrix
#'
#' @param X1,X2 n1 x D / n2 x D coordinate matrices.
#' @param ell   length-D vector of per-dimension length-scales.
#' @return n1 x n2 matrix, exp(-0.5 * sum_d (x1_d-x2_d)^2/ell_d^2).
rbf_aniso <- function(X1, X2, ell) {
  X1s <- sweep(as.matrix(X1), 2, ell, "/")
  X2s <- sweep(as.matrix(X2), 2, ell, "/")
  sq1 <- rowSums(X1s^2)
  sq2 <- rowSums(X2s^2)
  D2 <- outer(sq1, sq2, "+") - 2 * X1s %*% t(X2s)
  D2[D2 < 0] <- 0
  exp(-0.5 * D2)
}

#' Anisotropic exponential (Ornstein-Uhlenbeck-style) kernel matrix
#'
#' Rougher / less smooth than the RBF kernel (not differentiable at r=0) --
#' an alternative kernel_phi/kernel_delta choice for fit_continuous_MF().
#'
#' @param X1,X2 n1 x D / n2 x D coordinate matrices.
#' @param ell   length-D vector of per-dimension length-scales.
#' @return n1 x n2 matrix, exp(-r) with r the scaled Euclidean distance.
exponential_aniso <- function(X1, X2, ell) {
  X1s <- sweep(as.matrix(X1), 2, ell, "/")
  X2s <- sweep(as.matrix(X2), 2, ell, "/")
  D2 <- outer(rowSums(X1s^2), rowSums(X2s^2), "+") -
    2 * X1s %*% t(X2s)
  D2[D2 < 0] <- 0
  exp(-sqrt(D2))
}

#' Anisotropic Matern 3/2 kernel matrix
#'
#' Intermediate smoothness between the exponential and RBF kernels (once
#' differentiable) -- an alternative kernel_phi/kernel_delta choice.
#'
#' @param X1,X2 n1 x D / n2 x D coordinate matrices.
#' @param ell   length-D vector of per-dimension length-scales.
#' @return n1 x n2 matrix.
matern32_aniso <- function(X1, X2, ell) {
  X1s <- sweep(as.matrix(X1), 2, ell, "/")
  X2s <- sweep(as.matrix(X2), 2, ell, "/")
  D2 <- outer(rowSums(X1s^2), rowSums(X2s^2), "+") -
    2 * X1s %*% t(X2s)
  D2[D2 < 0] <- 0
  r <- sqrt(D2)
  (1 + sqrt(3) * r) * exp(-sqrt(3) * r)
}

#' Anisotropic Matern 5/2 kernel matrix
#'
#' Twice differentiable, close to RBF smoothness -- the default kernel used
#' throughout this repo (matches the constrained-model derivative kernels
#' derived for RBF in 07_constrained_continuous_mf.R most closely).
#'
#' @param X1,X2 n1 x D / n2 x D coordinate matrices.
#' @param ell   length-D vector of per-dimension length-scales.
#' @return n1 x n2 matrix.
matern52_aniso <- function(X1, X2, ell) {
  X1s <- sweep(as.matrix(X1), 2, ell, "/")
  X2s <- sweep(as.matrix(X2), 2, ell, "/")
  D2 <- outer(rowSums(X1s^2), rowSums(X2s^2), "+") -
    2 * X1s %*% t(X2s)
  D2[D2 < 0] <- 0
  r <- sqrt(D2)
  (1 + sqrt(5) * r + 5 * r^2 / 3) * exp(-sqrt(5) * r)
}


# ============================================================
# 2. KERNEL SELECTOR
# ============================================================

#' Look up a kernel function by name
#'
#' @param type character: "rbf", "exponential", "matern3_2", or "matern5_2".
#' @return the corresponding *_aniso() kernel function.
get_kernel <- function(type) {

  switch(
    type,

    rbf = rbf_aniso,

    exp = exponential_aniso,

    matern3_2 = matern32_aniso,

    matern5_2 = matern52_aniso,

    stop("Unknown kernel: ", type)
  )
}


# ============================================================
# 3. CONTINUOUS MULTIFIDELITY DATASET
# ============================================================

#' Merge nested (X_L, y_L) / (X_H, y_H) designs into one (X, t, y) dataset
#'
#' @param X_L,y_L   low-fidelity design and responses.
#' @param X_H,y_H   high-fidelity design and responses.
#' @param n.steps_L integer. Time steps used to generate y_L (defines t_L = 1/n.steps_L).
#' @param n.steps_H integer. Time steps used to generate y_H (defines t_H = 1/n.steps_H).
#' @return list(X = matrix, t = numeric vector, y = numeric vector)
build_continuous_mf_dataset <- function(
    X_L, y_L, X_H, y_H,
    n.steps_L = 50, n.steps_H = 100) {

  X <- rbind(X_L, X_H)
  y <- c(y_L, y_H)

  t <- c(
    rep(1 / n.steps_L, nrow(X_L)),
    rep(1 / n.steps_H, nrow(X_H))
  )

  list(
    X = X,
    t = t,
    y = y
  )
}


# ============================================================
# 4. CHOLESKY SOLVER
# ============================================================

#' Solve K^{-1} %*% b given an existing Cholesky factor of K
#'
#' @param R upper-triangular matrix such that K = t(R) %*% R (i.e. chol(K)).
#' @param b numeric vector or matrix, right-hand side.
#' @return K^{-1} %*% b.
solve_via_chol <- function(R, b) {
  backsolve(R, forwardsolve(t(R), b))
}


# ============================================================
# 5. NEGATIVE LOG MARGINAL LIKELIHOOD
#    ALPHA FREE
# ============================================================

#' Negative log marginal likelihood of the continuous MF GP (alpha free)
#'
#' Log-transformed hyperparameters: c(log ell_phi (D), log sigma_phi,
#' log ell_delta (D), log sigma_delta, log alpha, log sigma_n). The constant
#' mean mu_hat is profiled out via GLS, not part of the optimized vector.
#'
#' @param log_par numeric vector of length 2D+4 (see above).
#' @param X       n x D design matrix (spatial inputs, e.g. K, T).
#' @param t       length-n vector of fidelity/discretization values.
#' @param y       length-n vector of observed responses.
#' @param D       integer, number of spatial input dimensions.
#' @param kernel_phi,kernel_delta character, kernel names (see get_kernel()).
#' @param jitter  small positive constant added to the diagonal of K_ff.
#' @return numeric scalar, the negative log marginal likelihood (1e10 if
#'   K_ff is not positive-definite at this theta).
neg_log_marglik_continuous_MF <- function(
    log_par, X, t, y, D,
    kernel_phi = "rbf",
    kernel_delta = "rbf",
    jitter = 1e-8) {

  ell_phi <- exp(log_par[1:D])
  sigma_phi2 <- exp(2 * log_par[D + 1])

  ell_delta <- exp(log_par[(D + 2):(2 * D + 1)])
  sigma_delta2 <- exp(2 * log_par[2 * D + 2])

  alpha <- exp(log_par[2 * D + 3])
  sigma_n2 <- exp(2 * log_par[2 * D + 4])

  k_phi <- get_kernel(kernel_phi)
  k_delta <- get_kernel(kernel_delta)

  K_phi <- sigma_phi2 * k_phi(X, X, ell_phi)
  K_delta <- sigma_delta2 * k_delta(X, X, ell_delta)

  T_min_a <- outer(t, t, pmin)^alpha

  n <- nrow(X)

  K_ff <- K_phi +
    K_delta * T_min_a +
    diag(sigma_n2 + jitter, n)

  R <- tryCatch(
    chol(K_ff),
    error = function(e) NULL
  )

  if (is.null(R)) return(1e10)

  Kinv_y <- solve_via_chol(R, y)
  Kinv_1 <- solve_via_chol(R, rep(1, n))

  mu_hat <- sum(Kinv_y) / sum(Kinv_1)

  resid <- y - mu_hat
  Kinv_resid <- solve_via_chol(R, resid)

  quad <- sum(resid * as.numeric(Kinv_resid))
  logdet <- 2 * sum(log(diag(R)))

  nll <- 0.5 * quad +
    0.5 * logdet +
    (n / 2) * log(2 * pi)

  if (!is.finite(nll)) return(1e10)

  nll
}


# ============================================================
# 6. NEGATIVE LOG MARGINAL LIKELIHOOD
#    ALPHA FIXED
# ============================================================

#' Negative log marginal likelihood of the continuous MF GP (alpha fixed)
#'
#' Same as neg_log_marglik_continuous_MF() but alpha is supplied externally
#' (e.g. from estimate_heston_convergence()) instead of optimized, so
#' log_par is one element shorter.
#'
#' @param log_par numeric vector, c(log ell_phi (D), log sigma_phi,
#'                log ell_delta (D), log sigma_delta, log sigma_n).
#' @param X,t,y,D see neg_log_marglik_continuous_MF().
#' @param kernel_phi,kernel_delta character, kernel names.
#' @param alpha_fixed numeric, the fixed error-scaling exponent.
#' @param jitter  small positive constant added to the diagonal of K_ff.
#' @return numeric scalar, the negative log marginal likelihood.
neg_log_marglik_continuous_MF_fixed_alpha <- function(
    log_par, X, t, y, D,
    kernel_phi = "rbf",
    kernel_delta = "rbf",
    alpha_fixed,
    jitter = 1e-8) {

  ell_phi <- exp(log_par[1:D])
  sigma_phi2 <- exp(2 * log_par[D + 1])

  ell_delta <- exp(log_par[(D + 2):(2 * D + 1)])
  sigma_delta2 <- exp(2 * log_par[2 * D + 2])

  sigma_n2 <- exp(2 * log_par[2 * D + 3])

  k_phi <- get_kernel(kernel_phi)
  k_delta <- get_kernel(kernel_delta)

  K_phi <- sigma_phi2 * k_phi(X, X, ell_phi)
  K_delta <- sigma_delta2 * k_delta(X, X, ell_delta)

  T_min_a <- outer(t, t, pmin)^alpha_fixed

  n <- nrow(X)

  K_ff <- K_phi +
    K_delta * T_min_a +
    diag(sigma_n2 + jitter, n)

  R <- tryCatch(
    chol(K_ff),
    error = function(e) NULL
  )

  if (is.null(R)) return(1e10)

  Kinv_y <- solve_via_chol(R, y)
  Kinv_1 <- solve_via_chol(R, rep(1, n))

  mu_hat <- sum(Kinv_y) / sum(Kinv_1)

  resid <- y - mu_hat
  Kinv_resid <- solve_via_chol(R, resid)

  quad <- sum(resid * as.numeric(Kinv_resid))
  logdet <- 2 * sum(log(diag(R)))

  nll <- 0.5 * quad +
    0.5 * logdet +
    (n / 2) * log(2 * pi)

  if (!is.finite(nll)) return(1e10)

  nll
}


# ============================================================
# 7. FIT CONTINUOUS MULTIFIDELITY
# ============================================================

#' Fit the continuous multifidelity GP model
#'
#' Merges the nested low/high-fidelity data into one (X, t, y) dataset and
#' maximizes the marginal likelihood (bounded L-BFGS-B on log-transformed
#' hyperparameters) to estimate ell_phi, sigma_phi2, ell_delta,
#' sigma_delta2, sigma_n2, and (unless alpha_fixed is supplied) alpha
#' jointly. The constant mean mu_hat is profiled out via GLS.
#'
#' @param X_L,y_L,X_H,y_H see build_continuous_mf_dataset().
#' @param n.steps_L,n.steps_H integer. Time-step counts defining t_L, t_H.
#' @param kernel_phi,kernel_delta character. Kernel choice for phi / delta
#'                (see get_kernel()); default "rbf" for both.
#' @param alpha_fixed NULL (default, alpha estimated by MLE) or a numeric
#'                value to hold alpha fixed at (e.g. from
#'                estimate_heston_convergence()).
#' @param jitter  numeric. Diagonal stabilizer added on top of sigma_n2.
#' @return an object of class "continuous_MF": a list holding the fitted
#'   hyperparameters, the training data, the Cholesky factor of K_ff at the
#'   optimum, and optim() diagnostics.
fit_continuous_MF <- function(
    X_L, y_L, X_H, y_H,
    n.steps_L = 50,
    n.steps_H = 100,
    kernel_phi = "rbf",
    kernel_delta = "rbf",
    alpha_fixed = NULL,
    jitter = 1e-8) {

  ds <- build_continuous_mf_dataset(
    X_L, y_L, X_H, y_H,
    n.steps_L, n.steps_H
  )

  X <- ds$X
  t <- ds$t
  y <- ds$y

  D <- ncol(X)
  n <- nrow(X)

  rng <- apply(X, 2, function(x) diff(range(x)))
  rng[rng <= 0] <- 1

  sdy <- sd(y)

  # Initial parameters
  init <- c(
    log(rng / 3),
    log(sdy),
    log(rng / 3),
    log(sdy * 0.5)
  )

  # Alpha is optimized only if not fixed
  if (is.null(alpha_fixed))
    init <- c(init, log(2))

  init <- c(init, log(1e-3 * sdy))

  # Bounds
  lower <- c(
    log(rng / 100),
    log(1e-6 * sdy),
    log(rng / 100),
    log(1e-6 * sdy)
  )

  if (is.null(alpha_fixed))
    lower <- c(lower, log(0.05))

  lower <- c(lower, log(1e-8 * sdy))

  upper <- c(
    log(rng * 10),
    log(10 * sdy),
    log(rng * 10),
    log(10 * sdy)
  )

  if (is.null(alpha_fixed))
    upper <- c(upper, log(6))

  upper <- c(upper, log(sdy))

  # Select likelihood
  if (is.null(alpha_fixed)) {

    objective <- function(par) {
      neg_log_marglik_continuous_MF(
        par, X, t, y, D,
        kernel_phi,
        kernel_delta,
        jitter
      )
    }

  } else {

    objective <- function(par) {
      neg_log_marglik_continuous_MF_fixed_alpha(
        par, X, t, y, D,
        kernel_phi,
        kernel_delta,
        alpha_fixed,
        jitter
      )
    }
  }

  # Optimization
  fit <- optim(
    par = init,
    fn = objective,
    method = "L-BFGS-B",
    lower = lower,
    upper = upper
  )

  lp <- fit$par

  # Extract parameters
  ell_phi <- exp(lp[1:D])
  sigma_phi2 <- exp(2 * lp[D + 1])

  ell_delta <- exp(lp[(D + 2):(2 * D + 1)])
  sigma_delta2 <- exp(2 * lp[2 * D + 2])

  if (is.null(alpha_fixed)) {

    alpha <- exp(lp[2 * D + 3])
    sigma_n2 <- exp(2 * lp[2 * D + 4])

  } else {

    alpha <- alpha_fixed
    sigma_n2 <- exp(2 * lp[2 * D + 3])
  }

  # Final covariance matrix
  k_phi <- get_kernel(kernel_phi)
  k_delta <- get_kernel(kernel_delta)

  K_phi <- sigma_phi2 * k_phi(X, X, ell_phi)
  K_delta <- sigma_delta2 * k_delta(X, X, ell_delta)

  T_min_a <- outer(t, t, pmin)^alpha

  K_ff <- K_phi +
    K_delta * T_min_a +
    diag(sigma_n2 + jitter, n)

  R <- chol(K_ff)

  # GLS mean
  Kinv_y <- solve_via_chol(R, y)
  Kinv_1 <- solve_via_chol(R, rep(1, n))

  mu_hat <- sum(Kinv_y) / sum(Kinv_1)

  model <- list(
    X = X,
    t = t,
    y = y,
    D = D,
    colnames_X = colnames(X),

    kernel_phi = kernel_phi,
    kernel_delta = kernel_delta,

    ell_phi = ell_phi,
    sigma_phi2 = sigma_phi2,

    ell_delta = ell_delta,
    sigma_delta2 = sigma_delta2,

    alpha = alpha,
    alpha_fixed = alpha_fixed,

    sigma_n2 = sigma_n2,
    jitter = jitter,

    mu_hat = mu_hat,
    R = R,

    neg_log_lik = fit$value,
    optim_convergence = fit$convergence
  )

  class(model) <- "continuous_MF"

  model
}


# ============================================================
# 8. PREDICTION
# ============================================================

#' Predict phi(x*) at zero discretization (t* = 0)
#'
#' @param model    object returned by fit_continuous_MF().
#' @param newdata  data.frame with the same spatial columns as X_L/X_H.
#' @param cov.compute logical. If TRUE, also returns the full n_new x n_new
#'                 posterior covariance matrix (needed for correlation-aware
#'                 downstream use, e.g. the QP projection's corr=TRUE path).
#'                 Expensive for large newdata. Default FALSE.
#' @return list(mean, sd), plus `cov` when cov.compute = TRUE.
predict_continuous_MF <- function(
    model, newdata, cov.compute = FALSE) {

  X <- model$X
  y <- model$y
  R <- model$R
  mu_hat <- model$mu_hat

  ell_phi <- model$ell_phi
  sigma_phi2 <- model$sigma_phi2

  Xnew <- as.matrix(
    newdata[, model$colnames_X, drop = FALSE]
  )

  k_phi <- get_kernel(model$kernel_phi)

  K_star <- sigma_phi2 *
    k_phi(Xnew, X, ell_phi)

  resid <- y - mu_hat

  Kinv_resid <- solve_via_chol(
    R,
    resid
  )

  mean_pred <- as.numeric(
    mu_hat +
      K_star %*% Kinv_resid
  )

  k_star_star <- sigma_phi2

  M <- solve_via_chol(
    R,
    t(K_star)
  )

  var_pred <- k_star_star -
    colSums(t(K_star) * M)

  var_pred[var_pred < 0] <- 0

  sd_pred <- sqrt(var_pred)

  out <- list(
    mean = mean_pred,
    sd = sd_pred
  )

  if (cov.compute) {

    K_star_star <- sigma_phi2 *
      k_phi(Xnew, Xnew, ell_phi)

    cov_mat <- K_star_star -
      K_star %*% M

    cov_mat <- (
      cov_mat + t(cov_mat)
    ) / 2

    out$cov <- cov_mat
  }

  out
}

#' Empirically estimate the Heston MC discretization convergence order
#'
#' Prices the same X_test points at several n_steps values (repeated n_rep
#' times each to average out Monte Carlo noise), treats the finest
#' discretization as the reference "truth", and regresses log(RMSE vs.
#' reference) on log(1/n_steps) to estimate the convergence order p (so
#' error ~ n_steps^-p). alpha = 2p is the corresponding continuous-MF
#' fidelity exponent (see 06's header), suitable as `alpha_fixed` in
#' fit_continuous_MF() instead of estimating alpha by MLE.
#'
#' @param X_test  data.frame(K, T), points to evaluate at each discretization.
#' @param n_steps numeric vector of n.steps values to compare (ascending;
#'                the largest is treated as ground truth).
#' @param n_rep   integer, MC repetitions averaged per (n_steps, point).
#' @param n.sim,S0,r,v0,kappa,theta,xi,rho  Heston MC settings/parameters,
#'                passed to evaluate_high_fidelity_points().
#' @return list with:
#'   \item{n_steps}{the n_steps values used (excludes the reference)}
#'   \item{errors}{RMSE vs. reference at each n_steps}
#'   \item{p}{estimated convergence order}
#'   \item{alpha}{2*p, suitable as alpha_fixed}
#'   \item{R2}{R^2 of the log-log regression}
#'   \item{regression}{the fitted lm object}
#'   \item{mean_prices}{matrix of MC-averaged prices per (n_steps, point)}
# ============================================================
# 9. MONTE CARLO DISCRETIZATION-ORDER ESTIMATOR
# ============================================================

estimate_heston_convergence <- function(
    X_test,
    n_steps,
    n_rep = 10,
    n.sim = 30000,
    S0,
    r,
    v0,
    kappa,
    theta,
    xi,
    rho
) {

  prices <- array(
    NA_real_,
    dim = c(length(n_steps), nrow(X_test), n_rep)
  )

  for (i in seq_along(n_steps)) {

    for (j in seq_len(n_rep)) {

      prices[i, , j] <- evaluate_high_fidelity_points(
        X_test,
        S0,
        r,
        v0,
        kappa,
        theta,
        xi,
        rho,
        n.sim = n.sim,
        n.steps = n_steps[i]
      )$prices
    }
  }

  # Average MC estimates for each discretization
  mean_prices <- apply(prices, c(1, 2), mean)

  # Use finest discretization as reference
  reference <- mean_prices[length(n_steps), ]

  # Discretization error
  errors <- apply(
    mean_prices[-length(n_steps), , drop = FALSE],
    1,
    function(x) sqrt(mean((x - reference)^2))
  )

  n_used <- n_steps[-length(n_steps)]

  # Estimate convergence order
  fit <- lm(
    log(errors) ~ log(1 / n_used)
  )

  p <- coef(fit)[2]
  alpha <- 2 * p

  list(
    n_steps = n_used,
    errors = errors,
    p = as.numeric(p),
    alpha = as.numeric(alpha),
    R2 = summary(fit)$r.squared,
    regression = fit,
    mean_prices = mean_prices
  )
}