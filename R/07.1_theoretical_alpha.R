# ==============================================================================
# 07.1_theoretical_alpha.R -- Convergence analysis and fidelity decay parameter (alpha)
# estimation for the Heston Monte Carlo simulator, using Common Random Numbers
# ==============================================================================


#' Aggregate fine-grid standard normals into coarse-grid standard normals
#'
#' Preserves the Brownian-motion covariance structure: the coarse increment
#' is the properly rescaled sum of the fine increments that compose it.
#' Required to build Common Random Numbers (CRN) across different n.steps.
#'
#' @param Z_fine          numeric matrix, n.sim x n_steps_fine, iid N(0,1).
#' @param n_steps_coarse  integer. Target (coarser) number of steps. Must
#'                        divide ncol(Z_fine) exactly.
#'
#' @return numeric matrix, n.sim x n_steps_coarse, of aggregated standard normals.
aggregate_normals <- function(Z_fine, n_steps_coarse) {
  n.sim <- nrow(Z_fine)
  n_steps_fine <- ncol(Z_fine)
  m <- n_steps_fine / n_steps_coarse

  if (m != round(m)) {
    stop(sprintf(
      "n_steps_fine (%d) must be an integer multiple of n_steps_coarse (%d).",
      n_steps_fine, n_steps_coarse
    ))
  }
  m <- as.integer(round(m))
  if (m == 1L) return(Z_fine)

  Z_coarse <- matrix(NA_real_, nrow = n.sim, ncol = n_steps_coarse)
  for (k in seq_len(n_steps_coarse)) {
    cols <- ((k - 1L) * m + 1L):(k * m)
    Z_coarse[, k] <- rowSums(Z_fine[, cols, drop = FALSE]) / sqrt(m)
  }
  Z_coarse
}

#' Run the Heston convergence experiment with Common Random Numbers
#'
#' For each (test point, replication), draws ONE fine-grid Brownian noise
#' realization and derives prices at every n.steps in the grid by
#' aggregating that same noise, so that MC noise is shared (correlated)
#' across resolutions instead of independent.
#'
#' @param X_test   data.frame(K, T). Test points at which to price.
#' @param n_steps  integer vector. Discretization levels to test. Every
#'                 value must divide max(n_steps) exactly.
#' @param n_rep    integer. Number of independent replications.
#' @param n.sim    integer. Number of MC paths per replication.
#' @param S0, r, v0, kappa, theta, xi, rho  numeric. Heston/model parameters.
#' @param type     character. "Call" or "Put".
#' @param seed     optional integer, for reproducibility.
#'
#' @return numeric array [n_steps, x_point, rep] of option prices.
simulate_heston_crn <- function(X_test, n_steps, n_rep = 10, n.sim = 30000,
                                 S0, r, v0, kappa, theta, xi, rho,
                                 type = "Call", seed = NULL) {

  if (!is.null(seed)) set.seed(seed)

  n_steps <- sort(unique(n_steps))
  n_steps_max <- max(n_steps)

  bad <- n_steps[n_steps_max %% n_steps != 0]
  if (length(bad) > 0) {
    stop("These n_steps do not divide n_steps_max exactly: ",
         paste(bad, collapse = ", "),
         ". Pick a grid where every value divides max(n_steps).")
  }

  n_x <- nrow(X_test)
  prices <- array(
    NA_real_, dim = c(length(n_steps), n_x, n_rep),
    dimnames = list(
      n_steps = as.character(n_steps),
      x_point = paste0("x", seq_len(n_x)),
      rep     = paste0("rep", seq_len(n_rep))
    )
  )

  for (j in seq_len(n_rep)) {
    for (x_idx in seq_len(n_x)) {

      Tp <- X_test$T[x_idx]
      Kp <- X_test$K[x_idx]

      Z1_fine <- matrix(rnorm(n.sim * n_steps_max), nrow = n.sim, ncol = n_steps_max)
      Z2_fine <- matrix(rnorm(n.sim * n_steps_max), nrow = n.sim, ncol = n_steps_max)

      for (i in seq_along(n_steps)) {
        Ns <- n_steps[i]
        Z1_c <- aggregate_normals(Z1_fine, Ns)
        Z2_c <- aggregate_normals(Z2_fine, Ns)

        res <- Heston.MC(
          S = S0, K = Kp, T = Tp, r = r,
          v0 = v0, kappa = kappa, theta = theta, xi = xi, rho = rho,
          n.sim = n.sim, n.steps = Ns, type = type,
          Z1 = Z1_c, Z2 = Z2_c, return_paths = FALSE
        )

        prices[i, x_idx, j] <- res$option_price
      }
    }
  }

  prices
}


#' Run the Heston convergence experiment WITHOUT Common Random Numbers
#'
#' Baseline / naive version: draws independent standard normals for every
#' (n.steps, replication) combination, exactly as a first attempt at the
#' convergence experiment would. Kept alongside simulate_heston_crn() so the
#' two can be run on the same X_test/parameters and compared directly --
#' this is what shows concretely why CRN is needed (independent noise means
#' Var[eps_N - eps_Nmax] = Var[eps_N] + Var[eps_Nmax], no cancellation).
#'
#' @param X_test   data.frame(K, T). Test points at which to price.
#' @param n_steps  integer vector. Discretization levels to test.
#' @param n_rep    integer. Number of independent replications.
#' @param n.sim    integer. Number of MC paths per replication.
#' @param S0, r, v0, kappa, theta, xi, rho  numeric. Heston/model parameters.
#' @param type     character. "Call" or "Put".
#' @param seed     optional integer, for reproducibility.
#'
#' @return numeric array [n_steps, x_point, rep] of option prices, same
#'   shape as simulate_heston_crn() for direct comparison.
simulate_heston_naive <- function(X_test, n_steps, n_rep = 10, n.sim = 30000,
                                   S0, r, v0, kappa, theta, xi, rho,
                                   type = "Call", seed = NULL) {

  if (!is.null(seed)) set.seed(seed)

  n_steps <- sort(unique(n_steps))
  n_x <- nrow(X_test)
  prices <- array(
    NA_real_, dim = c(length(n_steps), n_x, n_rep),
    dimnames = list(
      n_steps = as.character(n_steps),
      x_point = paste0("x", seq_len(n_x)),
      rep     = paste0("rep", seq_len(n_rep))
    )
  )

  for (j in seq_len(n_rep)) {
    for (x_idx in seq_len(n_x)) {

      Tp <- X_test$T[x_idx]
      Kp <- X_test$K[x_idx]

      for (i in seq_along(n_steps)) {
        Ns <- n_steps[i]

        # fresh, independent normals every single time -- no shared noise
        res <- Heston.MC(
          S = S0, K = Kp, T = Tp, r = r,
          v0 = v0, kappa = kappa, theta = theta, xi = xi, rho = rho,
          n.sim = n.sim, n.steps = Ns, type = type,
          Z1 = NULL, Z2 = NULL, return_paths = FALSE
        )

        prices[i, x_idx, j] <- res$option_price
      }
    }
  }

  prices
}

#' Check whether CRN produced correlated prices across resolutions
#'
#' Correlation between prices at consecutive n_steps, across replications,
#' should be high if CRN succeeded (shared noise dominates the difference).
#'
#' @param prices_array  array [n_steps, x_point, rep], from simulate_heston_crn().
#' @param x_index       integer. Which test point to check.
#'
#' @return data.frame(pair, correlation).
verify_crn <- function(prices_array, x_index = 1) {
  n_steps <- as.numeric(dimnames(prices_array)$n_steps)
  k <- length(n_steps)

  cors <- numeric(k - 1)
  for (i in seq_len(k - 1)) {
    a <- prices_array[i, x_index, ]
    b <- prices_array[i + 1, x_index, ]
    cors[i] <- cor(a, b)
  }

  data.frame(
    pair = paste0(n_steps[-k], "->", n_steps[-1]),
    correlation = cors
  )
}


#' Compute pairwise local convergence rates from an error curve
#'
#' p_{Ni,Ni+1} = log(e_Ni / e_Ni+1) / log(Ni+1 / Ni). Diagnostic for whether
#' a single global convergence order p is a reasonable description of the
#' error curve, or whether it varies (noise contamination, pre-asymptotic
#' regime, etc.).
#'
#' @param n_steps  numeric vector of discretization levels.
#' @param errors   numeric vector of errors, same length/order as n_steps.
#'
#' @return data.frame(pair, N_from, N_to, p_local, alpha_local).
local_convergence_rates <- function(n_steps, errors) {
  stopifnot(length(n_steps) == length(errors))
  ord <- order(n_steps)
  n_steps <- n_steps[ord]; errors <- errors[ord]

  k <- length(n_steps) - 1
  p_local <- numeric(k)
  pair_label <- character(k)

  for (i in seq_len(k)) {
    p_local[i] <- log(errors[i] / errors[i + 1]) / log(n_steps[i + 1] / n_steps[i])
    pair_label[i] <- paste0(n_steps[i], "->", n_steps[i + 1])
  }

  data.frame(pair = pair_label,
             N_from = n_steps[1:k], N_to = n_steps[2:(k + 1)],
             p_local = p_local, alpha_local = 2 * p_local)
}


#' Fit and compare a plain power law vs. a power law with a noise floor
#'
#' Model 1: e_N   = C * N^-p               (ordinary log-log regression)
#' Model 2: e_N^2 = C^2 * N^-2p + sigma^2   (nonlinear fit; sigma is the
#'          asymptotic noise floor, e.g. residual Monte Carlo noise)
#'
#' @param n_steps  numeric vector of discretization levels.
#' @param errors   numeric vector of errors, same length/order as n_steps.
#'
#' @return list(power_law, noise_floor, verdict). power_law and noise_floor
#'   each hold fit, p, C, (sigma), rss, aic_natural, pred.
compare_error_models <- function(n_steps, errors) {

  fit_power <- lm(log(errors) ~ log(1 / n_steps))
  p1 <- coef(fit_power)[2]
  C1 <- exp(coef(fit_power)[1])
  pred1 <- C1 * n_steps^(-p1)
  rss1 <- sum((errors - pred1)^2)
  n <- length(errors)
  aic1_natural <- n * log(rss1 / n) + 2 * 2

  start_list <- list(C = C1, p = as.numeric(p1), sigma = max(min(errors) / 2, 1e-4))

  fit_floor <- tryCatch(
    nls(errors ~ sqrt((C * n_steps^(-p))^2 + sigma^2),
        start = start_list,
        control = nls.control(maxiter = 200, warnOnly = TRUE)),
    error = function(e) e
  )

  if (inherits(fit_floor, "error")) {
    return(list(
      power_law = list(fit = fit_power, p = as.numeric(p1), C = C1,
                        rss = rss1, aic_natural = aic1_natural, pred = pred1),
      noise_floor = NULL,
    ))
  }

  coefs2 <- coef(fit_floor)
  pred2  <- predict(fit_floor)
  rss2   <- sum((errors - pred2)^2)
  aic2   <- n * log(rss2 / n) + 2 * 3

  list(
    power_law   = list(fit = fit_power, p = as.numeric(p1), C = C1,
                        rss = rss1, aic_natural = aic1_natural, pred = pred1),
    noise_floor = list(fit = fit_floor, p = coefs2["p"], C = coefs2["C"],
                        sigma = coefs2["sigma"], rss = rss2,
                        aic_natural = aic2, pred = pred2)
  )
}


#' Estimate alpha from a fitted convergence order p, with a sensitivity band
#'
#' alpha = 2p. The band is meant for sensitivity analysis of the downstream
#' GP, not as a rigorous confidence interval.
#'
#' @param p_hat  numeric. Point estimate of the convergence order p.
#' @param p_se   optional numeric. Standard error of p_hat, used to set delta.
#' @param delta  optional numeric. Half-width of the band. If NULL, derived
#'               from p_se, or falls back to 10% of alpha_hat.
#'
#' @return list(alpha_hat, alpha_low, alpha_high, delta).
estimate_alpha_with_sensitivity <- function(p_hat, p_se = NULL, delta = NULL) {
  if (is.null(delta)) {
    delta <- if (!is.null(p_se)) 2 * p_se else 0.1 * abs(2 * p_hat)
  }
  alpha_hat <- 2 * p_hat
  list(alpha_hat = alpha_hat, alpha_low = alpha_hat - delta,
       alpha_high = alpha_hat + delta, delta = delta)
}


# ==============================================================================
# EXAMPLE USAGE -- naive (no CRN) vs CRN, each block printed then plotted
# ==============================================================================

# to replicate the experiment, n_steps_grid must be multiples of the last value 
n_steps_grid <- c(10, 15, 20, 30, 40, 60, 84, 120, 168, 840)
n_steps <- n_steps_grid[-length(n_steps_grid)]

prices_naive <- simulate_heston_naive(
  X_test = X_hf_test, n_steps = n_steps_grid,
  n_rep = 10, n.sim = 30000,
  S0 = S0, r = risk_free_rate, v0 = v0_final,
  kappa = kappa_est, theta = theta_est, xi = xi_est, rho = rho_est,
  seed = 123
)

prices_crn <- simulate_heston_crn(
  X_test = X_hf_test, n_steps = n_steps_grid,
  n_rep = 10, n.sim = 30000,
  S0 = S0, r = risk_free_rate, v0 = v0_final,
  kappa = kappa_est, theta = theta_est, xi = xi_est, rho = rho_est,
  seed = 123
)

saveRDS(prices_naive, "theory/results/alpha/theoretical_alpha_prices_naive.rds")
saveRDS(prices_crn,   "theory/results/alpha/theoretical_alpha_prices_crn.rds")

prices_naive <- readRDS("theory/results/theoretical_alpha_prices_naive.rds")
prices_crn   <- readRDS("theory/results/theoretical_alpha_prices_crn.rds")

# ------------------------------------------------------------------
# correlation across resolutions -- naive and CRN
# ------------------------------------------------------------------
cat("\n=== correlation across resolutions -- NO CRN ===\n")
corr_naive <- verify_crn(prices_naive, x_index = 1)
print(corr_naive)
cat("\n=== correlation across resolutions -- WITH CRN ===\n")
corr_crn <- verify_crn(prices_crn, x_index = 1)
print(corr_crn)

par(mfrow = c(1,2))
barplot(corr_naive$correlation, names.arg = corr_naive$pair, las = 2,
        ylim = c(-1, 1), col = "firebrick",
        ylab = "correlation", main = "Price correlation across resolutions -- no CRN")
abline(h = 0, lty = 3)

barplot(corr_crn$correlation, names.arg = corr_crn$pair, las = 2,
        ylim = c(-1, 1), col = "steelblue",
        ylab = "correlation", main = "Price correlation across resolutions -- CRN")
abline(h = 0, lty = 3)
par(mfrow = c(1,1))

# ------------------------------------------------------------------
# sigma_mc directly from replicates -- naive and CRN
# ------------------------------------------------------------------
sigma_mc_naive <- apply(apply(prices_naive, c(1, 2), sd), 1, mean)

sigma_mc_crn <- apply(apply(prices_crn, c(1, 2), sd), 1, mean)

cat("\n=== side-by-side comparison ===\n")
sigma_mc_comparison <- data.frame(
  statistic = c("mean", "median", "sd", "min", "max", "CV"),
  naive = c(mean(sigma_mc_naive), median(sigma_mc_naive), sd(sigma_mc_naive),
            min(sigma_mc_naive), max(sigma_mc_naive), sd(sigma_mc_naive) / mean(sigma_mc_naive)),
  crn = c(mean(sigma_mc_crn), median(sigma_mc_crn), sd(sigma_mc_crn),
          min(sigma_mc_crn), max(sigma_mc_crn), sd(sigma_mc_crn) / mean(sigma_mc_crn))
)
print(sigma_mc_comparison, digits = 4)

# boxplot: distribution comparison, not a trend along n_steps
boxplot(list(naive = sigma_mc_naive, CRN = sigma_mc_crn),
        col = c("firebrick", "steelblue"),
        ylab = "sigma_mc",
        main = "MC noise level (sd across reps): distribution, naive vs CRN")
points(rep(1, length(sigma_mc_naive)), sigma_mc_naive, pch = 19, col = "grey30")
points(rep(2, length(sigma_mc_crn)), sigma_mc_crn, pch = 19, col = "grey30")


# ------------------------------------------------------------------
# error curve -- naive and CRN
# ------------------------------------------------------------------
mean_prices_naive <- apply(prices_naive, c(1, 2), mean)
reference_naive    <- mean_prices_naive[length(n_steps_grid), ]
errors_naive <- apply(
  mean_prices_naive[-length(n_steps_grid), , drop = FALSE], 1,
  function(x) sqrt(mean((x - reference_naive)^2))
)
if (length(errors_naive) == length(n_steps_grid)){
  errors_naive  <- errors_naive[-length(n_steps_grid)]
}

mean_prices_crn <- apply(prices_crn, c(1, 2), mean)
reference_crn    <- mean_prices_crn[length(n_steps_grid), ]
errors_crn <- apply(
  mean_prices_crn[-length(n_steps_grid), , drop = FALSE], 1,
  function(x) sqrt(mean((x - reference_crn)^2))
)
if (length(errors_crn) == length(n_steps_grid)){
  errors_crn  <- errors_crn[-length(n_steps_grid)]
}

par(mfrow=c(1,2))
cat("\n=== error vs n_steps -- NO CRN ===\n")
print(data.frame(n_steps = n_steps, error = errors_naive))

plot(n_steps, errors_naive, type = "b", pch = 19, col = "firebrick",
     xlab = "n_steps", ylab = "error e_N", main = "Error vs n_steps -- no CRN")

cat("\n=== error vs n_steps -- WITH CRN ===\n")
print(data.frame(n_steps = n_steps, error = errors_crn))

plot(n_steps, errors_crn, type = "b", pch = 19, col = "steelblue",
     xlab = "n_steps", ylab = "error e_N", main = "Error vs n_steps -- CRN")
par(mfrow = c(1,1)) 

# ------------------------------------------------------------------
# regression: power law fit -- naive
# ------------------------------------------------------------------
fit_power_naive <- lm(log(errors_naive) ~ log(1 / n_steps))

cat("\n=== power law regression summary -- NO CRN ===\n")
print(summary(fit_power_naive))


plot(log(1 / n_steps), log(errors_naive), pch = 19, col = "firebrick",
     xlab = "log(1/n_steps)", ylab = "log(error)",
     main = "Power law fit (log-log) -- no CRN")
abline(fit_power_naive, col = "black", lwd = 2)
legend("topleft",
       legend = c(sprintf("p = %.3f", coef(fit_power_naive)[2]),
                  sprintf("R^2 = %.3f", summary(fit_power_naive)$r.squared)),
       bty = "n")

# ------------------------------------------------------------------
# regression: power law fit -- CRN
# ------------------------------------------------------------------
fit_power_crn <- lm(log(errors_crn) ~ log(1 / n_steps))

cat("\n=== power law regression summary -- WITH CRN ===\n")
print(summary(fit_power_crn))

plot(log(1 / n_steps), log(errors_crn), pch = 19, col = "steelblue",
     xlab = "log(1/n_steps)", ylab = "log(error)",
     main = "Power law fit (log-log) -- CRN")
abline(fit_power_crn, col = "black", lwd = 2)
legend("topleft",
       legend = c(sprintf("p = %.3f", coef(fit_power_crn)[2]),
                  sprintf("R^2 = %.3f", summary(fit_power_crn)$r.squared)),
       bty = "n")

# ------------------------------------------------------------------
# local convergence rates -- naive
# ------------------------------------------------------------------
local_naive <- local_convergence_rates(n_steps, errors_naive)

cat("\n=== local convergence rates -- NO CRN ===\n")
print(local_naive)
cat(sprintf("mean p_local = %.4f   sd p_local = %.4f\n",
            mean(local_naive$p_local), sd(local_naive$p_local)))

par(mfrow = c(1,2))
plot(seq_len(nrow(local_naive)), local_naive$p_local, type = "b", pch = 19,
     col = "firebrick", xaxt = "n", xlab = "consecutive N pair", ylab = "local p estimate",
     main = "Local convergence rate stability -- no CRN")
axis(1, at = seq_len(nrow(local_naive)), labels = local_naive$pair, las = 2, cex.axis = 0.7)
abline(h = mean(local_naive$p_local), col = "red", lty = 2)

# ------------------------------------------------------------------
# local convergence rates -- CRN
# ------------------------------------------------------------------
local_crn <- local_convergence_rates(n_steps, errors_crn)

cat("\n=== local convergence rates -- WITH CRN ===\n")
print(local_crn)
cat(sprintf("mean p_local = %.4f   sd p_local = %.4f\n",
            mean(local_crn$p_local), sd(local_crn$p_local)))

plot(seq_len(nrow(local_crn)), local_crn$p_local, type = "b", pch = 19,
     col = "steelblue", xaxt = "n", xlab = "consecutive N pair", ylab = "local p estimate",
     main = "Local convergence rate stability -- CRN")
axis(1, at = seq_len(nrow(local_crn)), labels = local_crn$pair, las = 2, cex.axis = 0.7)
abline(h = mean(local_crn$p_local), col = "blue", lty = 2)

# ------------------------------------------------------------------
# regression: noise floor fit -- naive and CRN
# ------------------------------------------------------------------
cmp_naive <- compare_error_models(n_steps, errors_naive)

cmp_crn <- compare_error_models(n_steps, errors_crn)

cat("\n=== noise floor regression summary -- NO CRN ===\n")
print(summary(cmp_naive$noise_floor$fit))

cat("\n=== noise floor regression summary -- WITH CRN ===\n")
print(summary(cmp_crn$noise_floor$fit))

par(mfrow = c(1,2))
plot(n_steps[ord], errors_naive[ord], pch = 19, col = "firebrick",
    xlab = "n_steps", ylab = "error",
    main = "Power law vs noise floor -- no CRN")
lines(n_steps[ord], cmp_naive$power_law$pred[ord], col = "black", lwd = 2)
lines(n_steps[ord], cmp_naive$noise_floor$pred[ord], col = "darkorange", lwd = 2, lty = 2)
legend("topleft", legend = c("data", "power law", "power law + noise floor"),
      col = c("firebrick", "black", "darkorange"), pch = c(19, NA, NA),
      lty = c(NA, 1, 2), lwd = c(NA, 2, 2))

plot(n_steps[ord], errors_crn[ord], pch = 19, col = "steelblue",
      xlab = "n_steps", ylab = "error",
      main = "Power law vs noise floor -- CRN")
lines(n_steps[ord], cmp_crn$power_law$pred[ord], col = "black", lwd = 2)
lines(n_steps[ord], cmp_crn$noise_floor$pred[ord], col = "darkorange", lwd = 2, lty = 2)
legend("topleft", legend = c("data", "power law", "power law + noise floor"),
        col = c("steelblue", "black", "darkorange"), pch = c(19, NA, NA),
        lty = c(NA, 1, 2), lwd = c(NA, 2, 2))
par(mfrow = c(1,1))


# ------------------------------------------------------------------
# final alpha estimate -- naive vs CRN
# ------------------------------------------------------------------
p_se_naive <- summary(fit_power_naive)$coefficients[2, "Std. Error"]
alpha_naive <- estimate_alpha_with_sensitivity(coef(fit_power_naive)[2], p_se = p_se_naive)

p_se_crn <- summary(fit_power_crn)$coefficients[2, "Std. Error"]
alpha_crn <- estimate_alpha_with_sensitivity(coef(fit_power_crn)[2], p_se = p_se_crn)

df_alpha <- data.frame(
  method = c("No CRN", "With CRN"),
  alpha_hat = c(
    as.numeric(alpha_naive$alpha_hat),
    as.numeric(alpha_crn$alpha_hat)
  ),
  alpha_low = c(
    as.numeric(alpha_naive$alpha_low),
    as.numeric(alpha_crn$alpha_low)
  ),
  alpha_high = c(
    as.numeric(alpha_naive$alpha_high),
    as.numeric(alpha_crn$alpha_high)
  ),
  delta = c(
    alpha_naive$delta,
    alpha_crn$delta
  )
)

cat("\n=== alpha estimate ===\n")
print(df_alpha)


# ------------------------------------------------------------------
# Quadratic log-log fit: points + fitted curve, and the implied p_local(N)
# ------------------------------------------------------------------

fit_quad <- lm(log(errors_naive) ~ log(1 / n_steps) + I(log(1 / n_steps)^2) )
summary(fit_quad)

x_vals <- log(1 / n_steps)
y_vals <- log(errors_naive)

n_steps_grid_smooth <- exp(seq(log(min(n_steps)), log(max(n_steps)), length.out = 200))
x_grid <- log(1 / n_steps_grid_smooth)

y_pred <- predict(fit_quad, newdata = data.frame(n_steps = n_steps_grid_smooth))

par(mfrow = c(1, 2))

# --- panel 1: log-log points + quadratic fit ---
plot(x_vals, y_vals, pch = 19, col = "firebrick",
     xlab = "log(1/n_steps)", ylab = "log(error)",
     main = "Quadratic log-log fit -- no CRN")
lines(x_grid, y_pred, col = "black", lwd = 2)
legend("topleft",
       legend = c(sprintf("beta1 = %.3f", coef(fit_quad)[2]),
                  sprintf("beta2 = %.3f", coef(fit_quad)[3]),
                  sprintf("R^2 = %.3f", summary(fit_quad)$r.squared)),
       bty = "n")

# --- panel 2: implied local p(N) = beta1 + 2*beta2*x ---
beta1 <- coef(fit_quad)[2]
beta2 <- coef(fit_quad)[3]
p_local_quad <- beta1 + 2 * beta2 * x_vals

plot(n_steps, p_local_quad, type = "b", pch = 19, col = "steelblue",
     xlab = "n_steps", ylab = "implied local p(N)",
     main = "p(N) implied by the quadratic fit")
abline(h = 0, lty = 2, col = "grey40")

par(mfrow = c(1, 1))

# table version of the implied p(N), for reporting
p_local_quad_df <- data.frame(n_steps = n_steps, p_local_quad = p_local_quad)
print(p_local_quad_df)
knitr::kable(p_local_quad_df) 

#' For each seed: runs simulate_heston_crn(), verifies CRN correlation,
#' computes the error curve against the finest resolution, fits both the
#' power-law and noise-floor models, computes local convergence rates, and
#' derives alpha with a sensitivity band. Every quantity that could matter
#' when comparing seeds later is stored in the result (not just alpha),
#' plus timing per iteration and disk checkpointing after every seed so
#' an interrupted run keeps whatever completed so far.
#'
#' @param sim_seed     integer vector of seeds to replicate the experiment over.
#' @param X_test       data.frame(K, T). Passed through to simulate_heston_crn().
#' @param n_steps_grid integer vector of discretization levels (must all
#'                     divide max(n_steps_grid) exactly).
#' @param n_rep, n.sim, S0, r, v0, kappa, theta, xi, rho, type
#'                     passed through to simulate_heston_crn().
#' @param x_index      integer. Which test point verify_crn() checks. Default 1.
#' @param checkpoint_path optional character. If given, results are saved
#'                     to this .rds path after every seed (overwriting the
#'                     previous checkpoint), so an interrupted run is not lost.
#' @param verbose      logical. Print progress per seed. Default TRUE.
#'
#' @return data.frame, one row per seed, with (at least):
#'   seed, elapsed_sec, converged (logical, FALSE if that seed errored),
#'   p_hat, C_hat, p_se, R2_power, rss_power, aic_power,
#'   p_floor, C_floor, sigma_floor, rss_floor, aic_floor, floor_converged,
#'   alpha_hat, alpha_low, alpha_high, delta,
#'   corr_mean, corr_min, corr_max, corr_sd,
#'   p_local_mean, p_local_sd, p_local_min, p_local_max,
#'   sigma_mc_mean, error_min, error_max,
#'   plus list-columns local_df, errors, corr_df, mean_prices for
#'   deeper per-seed inspection (e.g. results_alpha$local_df[[3]]).
run_alpha_seed_experiment <- function(sim_seed, X_test, n_steps_grid,
                                       n_rep = 10, n.sim = 30000,
                                       S0, r, v0, kappa, theta, xi, rho,
                                       type = "Call", x_index = 1,
                                       checkpoint_path = NULL,
                                       verbose = TRUE) {

  n_steps <- n_steps_grid[-length(n_steps_grid)]
  n_seed <- length(sim_seed)

  results_alpha <- data.frame(
    seed = sim_seed,
    elapsed_sec = NA_real_,
    converged = FALSE,

    p_hat = NA_real_, C_hat = NA_real_, p_se = NA_real_,
    R2_power = NA_real_, rss_power = NA_real_, aic_power = NA_real_,

    p_floor = NA_real_, C_floor = NA_real_, sigma_floor = NA_real_,
    rss_floor = NA_real_, aic_floor = NA_real_, floor_converged = FALSE,

    alpha_hat = NA_real_, alpha_low = NA_real_, alpha_high = NA_real_, delta = NA_real_,

    corr_mean = NA_real_, corr_min = NA_real_, corr_max = NA_real_, corr_sd = NA_real_,

    p_local_mean = NA_real_, p_local_sd = NA_real_,
    p_local_min = NA_real_, p_local_max = NA_real_,

    sigma_mc_mean = NA_real_, error_min = NA_real_, error_max = NA_real_
  )

  # list-columns for deeper per-seed inspection, initialised as empty lists
  results_alpha$local_df    <- vector("list", n_seed)
  results_alpha$errors      <- vector("list", n_seed)
  results_alpha$corr_df     <- vector("list", n_seed)
  results_alpha$mean_prices <- vector("list", n_seed)

  for (i in seq_along(sim_seed)) {

    t0 <- Sys.time()
    if (verbose) cat(sprintf("[%d/%d] seed = %d ... ", i, n_seed, sim_seed[i]))

    res_i <- tryCatch({

      prices_crn_sim <- simulate_heston_crn(
        X_test = X_test, n_steps = n_steps_grid, n_rep = n_rep, n.sim = n.sim,
        S0 = S0, r = r, v0 = v0, kappa = kappa, theta = theta, xi = xi, rho = rho,
        type = type, seed = sim_seed[i]
      )

      corr_crn_sim <- verify_crn(prices_crn_sim, x_index = x_index)

      mean_prices_crn_sim <- apply(prices_crn_sim, c(1, 2), mean)
      reference_crn_sim <- mean_prices_crn_sim[length(n_steps_grid), ]

      errors_crn_sim <- apply(
        mean_prices_crn_sim[-length(n_steps_grid), , drop = FALSE], 1,
        function(x) sqrt(mean((x - reference_crn_sim)^2))
      )

      sigma_mc_by_N <- apply(prices_crn_sim, c(1, 2), sd)
      sigma_mc_mean <- mean(apply(sigma_mc_by_N, 1, mean))

      local_df_sim <- local_convergence_rates(n_steps, errors_crn_sim)

      cmp_sim <- compare_error_models(n_steps, errors_crn_sim)

      p_se_crn_sim <- summary(cmp_sim$power_law$fit)$coefficients[2, "Std. Error"]
      alpha_crn_sim <- estimate_alpha_with_sensitivity(cmp_sim$power_law$p, p_se = p_se_crn_sim)

      list(
        ok = TRUE,
        p_hat = cmp_sim$power_law$p, C_hat = cmp_sim$power_law$C, p_se = p_se_crn_sim,
        R2_power = summary(cmp_sim$power_law$fit)$r.squared,
        rss_power = cmp_sim$power_law$rss, aic_power = cmp_sim$power_law$aic_natural,

        p_floor = if (!is.null(cmp_sim$noise_floor)) cmp_sim$noise_floor$p else NA_real_,
        C_floor = if (!is.null(cmp_sim$noise_floor)) cmp_sim$noise_floor$C else NA_real_,
        sigma_floor = if (!is.null(cmp_sim$noise_floor)) cmp_sim$noise_floor$sigma else NA_real_,
        rss_floor = if (!is.null(cmp_sim$noise_floor)) cmp_sim$noise_floor$rss else NA_real_,
        aic_floor = if (!is.null(cmp_sim$noise_floor)) cmp_sim$noise_floor$aic_natural else NA_real_,
        floor_converged = !is.null(cmp_sim$noise_floor),

        alpha_hat = alpha_crn_sim$alpha_hat, alpha_low = alpha_crn_sim$alpha_low,
        alpha_high = alpha_crn_sim$alpha_high, delta = alpha_crn_sim$delta,

        corr_mean = mean(corr_crn_sim$correlation), corr_min = min(corr_crn_sim$correlation),
        corr_max = max(corr_crn_sim$correlation), corr_sd = sd(corr_crn_sim$correlation),

        p_local_mean = mean(local_df_sim$p_local), p_local_sd = sd(local_df_sim$p_local),
        p_local_min = min(local_df_sim$p_local), p_local_max = max(local_df_sim$p_local),

        sigma_mc_mean = sigma_mc_mean,
        error_min = min(errors_crn_sim), error_max = max(errors_crn_sim),

        local_df = local_df_sim, errors = errors_crn_sim,
        corr_df = corr_crn_sim, mean_prices = mean_prices_crn_sim
      )

    }, error = function(e) {
      list(ok = FALSE, error_msg = conditionMessage(e))
    })

    elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    results_alpha$elapsed_sec[i] <- elapsed

    if (isTRUE(res_i$ok)) {
      results_alpha$converged[i] <- TRUE
      for (nm in c("p_hat", "C_hat", "p_se", "R2_power", "rss_power", "aic_power",
                   "p_floor", "C_floor", "sigma_floor", "rss_floor", "aic_floor", "floor_converged",
                   "alpha_hat", "alpha_low", "alpha_high", "delta",
                   "corr_mean", "corr_min", "corr_max", "corr_sd",
                   "p_local_mean", "p_local_sd", "p_local_min", "p_local_max",
                   "sigma_mc_mean", "error_min", "error_max")) {
        results_alpha[i, nm] <- res_i[[nm]]
      }
      results_alpha$local_df[[i]]    <- res_i$local_df
      results_alpha$errors[[i]]      <- res_i$errors
      results_alpha$corr_df[[i]]     <- res_i$corr_df
      results_alpha$mean_prices[[i]] <- res_i$mean_prices

      if (verbose) cat(sprintf("done in %.1fs -- alpha_hat=%.4f, p_local_sd=%.4f\n",
                                elapsed, res_i$alpha_hat, res_i$p_local_sd))
    } else {
      if (verbose) cat(sprintf("FAILED after %.1fs -- %s\n", elapsed, res_i$error_msg))
    }

    if (!is.null(checkpoint_path)) {
      saveRDS(results_alpha, checkpoint_path)
    }
  }

  results_alpha
}

# ------------------------------------------------------------------
# EXAMPLE USAGE
# ------------------------------------------------------------------

sim_seed <- c(123,456,789,1011,1213,1415,1617,1819)

results_alpha <- run_alpha_seed_experiment(
  sim_seed = sim_seed,
  X_test = X_hf_test,
  n_steps_grid = n_steps_grid,
  n_rep = 10, n.sim = 30000,
  S0 = S0, r = risk_free_rate, v0 = v0_final,
  kappa = kappa_est, theta = theta_est, xi = xi_est, rho = rho_est,
  checkpoint_path = "theory/results/alpha/alpha_seed_checkpoint.rds",
  verbose = TRUE
)

results_alpha <- readRDS("theory/results/alpha/alpha_seed_checkpoint.rds")

# quick numeric view, excluding the list-columns
print(results_alpha[, !sapply(results_alpha, is.list)])

alpha_summary <- results_alpha[, c("seed","p_local_mean", "alpha_hat", "alpha_low", "alpha_high", "delta")]
print(alpha_summary)

# spread of alpha across seeds
cat(sprintf("alpha_hat: mean=%.4f  sd=%.4f  range=[%.4f, %.4f]\n",
            mean(results_alpha$alpha_hat, na.rm = TRUE),
            sd(results_alpha$alpha_hat, na.rm = TRUE),
            min(results_alpha$alpha_hat, na.rm = TRUE),
            max(results_alpha$alpha_hat, na.rm = TRUE)))

# deeper look at one specific seed's local convergence rates
results_alpha$local_df[[1]]

