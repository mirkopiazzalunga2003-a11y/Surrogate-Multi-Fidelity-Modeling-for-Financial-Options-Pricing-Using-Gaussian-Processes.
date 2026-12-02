# ==============================================================================
# main.R -- Full pipeline: calibrate Heston, build multifidelity designs,
# fit co-kriging vs. continuous multifidelity models, compare.
# ==============================================================================

source("R/00_setup.R")
source("R/01_data_prep.R")
source("R/02_heston_model.R")
source("R/03_calibration.R")
source("R/04_design_of_experiments.R")
source("R/05_multifidelity_cokriging.R")
source("R/06_multifidelity_continuous.R")
source("R/07_constrained_continuous_mf.R")
source("R/08_cokriging_constrained_projection.R")
source("R/09_continuous_constrained_projection.R")
source("R/10_performance_metrics.R")
source("R/11_evaluate_constrained.R")

source("R/13_replicated_experiment.R")
source("R/14_NH_NL_sensitive_analysis.R")

### Pipeline Initialization and Data Fetching ---------------------------------
ticker <- "AAPL"
market_data <- prepare_market_data(ticker = ticker,
                                    start_date = "2021-01-01",
                                    end_date = "2026-03-09")

prices      <- market_data$prices
returns_vec <- market_data$returns_vec
ret_vec     <- market_data$ret_vec
v_vec       <- market_data$v_vec
dt          <- market_data$dt
S0          <- market_data$S0
bs_sigma    <- market_data$bs_sigma

strikes_vector <- unique(floor(seq(S0 * 0.9, S0 * 1.1, length.out = 20)))
T_expiration   <- 0.25
risk_free_rate <- 0.04

### Calibrate Heston parameters via Euler-discretized MLE ----------------------
init_params  <- c(mu = 0.02, kappa = 1.5, theta = 0.06, xi = 0.4, rho = -0.9)
lower_bounds <- c(mu = -0.5, kappa = 1e-3, theta = 1e-4, xi = 1e-3, rho = -0.999)
upper_bounds <- c(mu = 0.5,  kappa = 10,   theta = 0.5,  xi = 2.0, rho = 0.5)

fit <- optim(
  par = init_params,
  fn = heston_mle_objective,
  dt = dt,
  ret_vec = ret_vec,
  v_vec = v_vec,
  method = "L-BFGS-B",
  lower = lower_bounds,
  upper = upper_bounds
)

par <- fit$par

v0_final  <- tail(v_vec, 1)
kappa_est <- par["kappa"]
theta_est <- par["theta"]
xi_est    <- par["xi"]
rho_est   <- par["rho"]

cat("\n--- Calibration diagnostics ---\n")
print(par)
cat(sprintf("v0_final = %.6f (sqrt = %.4f)\n", v0_final, sqrt(pmax(v0_final, 0))))
sanity_check_calibration(par, lower_bounds, upper_bounds, v0_final)

### Option Pricing Comparison Baseline -----------------------------------------
prices_Heston_low  <- numeric(length(strikes_vector))
prices_Heston_high <- numeric(length(strikes_vector))
option_type <- "Call"
h.nsteps <- 100
l.nsteps <- 30
n.sim    <- 30000

for (i in seq_along(strikes_vector)) {
  K_curr <- strikes_vector[i]
  prices_res <- Heston.MC(S = S0, K = K_curr, T = T_expiration, r = risk_free_rate,
                           v0 = v0_final, kappa = kappa_est, theta = theta_est,
                           xi = xi_est, rho = rho_est, n.sim = n.sim, n.steps = l.nsteps,
                           type = option_type)
  prices_Heston_low[i] <- prices_res$option_price
  prices_res <- Heston.MC(S = S0, K = K_curr, T = T_expiration, r = risk_free_rate,
                           v0 = v0_final, kappa = kappa_est, theta = theta_est,
                           xi = xi_est, rho = rho_est, n.sim = n.sim, n.steps = h.nsteps,
                           type = option_type)
  prices_Heston_high[i] <- prices_res$option_price
}

comparison_df <- data.frame(
  Strike               = round(strikes_vector, 2),
  Price_Heston_low     = round(prices_Heston_low, 4),
  Price_Heston_high    = round(prices_Heston_high, 4),
  Absolute_Difference  = round(prices_Heston_high - prices_Heston_low, 4)
)
print(comparison_df)

par(mfrow = c(1, 1))
plot(strikes_vector, prices_Heston_low, type = "b", col = "blue", pch = 16, lwd = 2,
     xlab = "Strike Price (K)", ylab = paste(option_type, "Option Price"),
     main = paste("Option Pricing for", ticker))
lines(strikes_vector, prices_Heston_high, type = "b", col = "red", pch = 17, lwd = 2)
abline(v = S0, lwd = 2)
grid(lwd = 0.5)
legend("topright",
       legend = c("Low fidelity Heston MC", "High fidelity Heston MC", "Stock Price"),
       col    = c("blue", "red", "black"),
       pch    = c(16, 17, NA),
       lty    = c(1, 1, 1),
       lwd    = 2)

### MULTI FIDELITY TRAINING -----------------------------------------------------------

K_perc_min <- 0.9; K_perc_max <- 1.1 
T_min <- 0.05; T_max <- 1                                      

N_L0 <- 100
N_H0 <- 20

data_points <- generate_maximin_nested_design(S0 = S0, N_L = N_L0, N_H = N_H0,
                                                K_perc_min = K_perc_min, K_perc_max = K_perc_max,
                                                T_min = T_min, T_max = T_max)
X_L <- data_points$X_L
X_H <- data_points$X_H

price_data <- compute_multifidelity_responses(X_L = X_L, X_H = X_H,
                                                h.nsteps = h.nsteps, l.nsteps = l.nsteps)
y_L <- price_data$y_L
y_H <- price_data$y_H
data_cost_ms <- price_data$data_cost_ms

# Co-kriging model 
model_CK_MF <- fit_multifidelity_CK(X_L = X_L, y_L = y_L, X_H = X_H, y_H = y_H,
                                     covtype_L = "gauss", covtype_H = "gauss")

# Continuous multifidelity model 
model_continuous_MF <- fit_continuous_MF(X_L, y_L, X_H, y_H,
                                          n.steps_L = l.nsteps, n.steps_H = h.nsteps,
                                          jitter = 1e-8)

# Prediction on a shared test grid
K_test_seq <- seq(min(X_L$K), max(X_L$K), length.out = 50)
T_test_seq <- seq(min(X_L$T), max(X_L$T), length.out = 50)
X_test     <- expand.grid(K = K_test_seq, T = T_test_seq)

pred_CK_MF   <- predict_multifidelity_CK(model_CK_MF, X_test)  
prices_CK_MF <- pred_CK_MF$mu_H
sd_CK_MF     <- pred_CK_MF$sd_H

pred_ContinuousMF <- predict_continuous_MF(model_continuous_MF, X_test)
prices_ContinuousMF <- pred_ContinuousMF$mean
sd_ContinuousMF      <- pred_ContinuousMF$sd

comparison_surface <- data.frame(
  X_test,
  Price_CK_MF          = round(prices_CK_MF, 4),
  Price_ContinuousMF   = round(prices_ContinuousMF, 4),
  SD_CK_MF             = round(sd_CK_MF, 4),
  SD_ContinuousMF      = round(sd_ContinuousMF, 4),
  Abs_Diff             = round(prices_CK_MF - prices_ContinuousMF, 4)
)
head(comparison_surface)

T_plot <- 0.25
plot_df <- comparison_surface[round(comparison_surface$T, 2) == T_plot, ]
plot_df <- plot_df[order(plot_df$K), ]

plot(plot_df$K, plot_df$Price_ContinuousMF, type = "b", pch = 16, col = "blue",
     lwd = 2, xlab = "Strike K", ylab = "Option Price",
     main = paste("Option Price Comparison (T =", T_plot, ")"))
lines(plot_df$K, plot_df$Price_CK_MF, type = "b", pch = 17, col = "red", lwd = 2)
legend("topright", c("Continuous MF", "CK MF"), col = c("blue", "red"),
       pch = c(16, 17), lwd = 2, bty = "n")
'''
plot(plot_df$K, plot_df$Abs_Diff, type = "b", pch = 16, lwd = 2,
     xlab = "Strike K", ylab = "CK MF - Continuous MF",
     main = paste("Model Price Difference (T =", T_plot, ")"))
abline(h = 0, lty = 2)
'''
### Constrained continuous MF (soft constraints) --------------------------------
model_constrained_fixed <- fit_constrained_continuous_MF(
  model_continuous_MF, S0 = S0, r = risk_free_rate,
  K_range = range(X_L$K), T_range = range(X_L$T), n_grid = 7,
  type = "fixed", target_scale = "local"
)
pred_constrained_cont_fix <- predict_constrained_continuous_MF(model_constrained_fixed, X_test)
prices_constrained_cont_fix <- pred_constrained_cont_fix$mean

model_constrained_opt <- fit_constrained_continuous_MF(
  model_continuous_MF, S0 = S0, r = risk_free_rate,
  K_range = range(X_L$K), T_range = range(X_L$T), n_grid = 7,
  type = "optimize", target_scale = "local"
)
pred_constrained_cont_opt <- predict_constrained_continuous_MF(model_constrained_opt, X_test)
prices_constrained_cont_opt <- pred_constrained_cont_opt$mean

### Hard projection: continuous MF and co-kriging --------------------------------
# K_perc/T range matches the training domain (K_perc_min/max, T_min/max above),
# not a wider hardcoded window -- extrapolating the QP projection outside the
# domain the GP was actually trained on produces unreliable edge behavior.

# Projection continuous mf 
projected_surface_var <- resolve_all_arbitrages_continuous_MF(
  model_continuous_MF, S0 = S0, r = risk_free_rate,
  K_perc_min = K_perc_min, K_perc_max = K_perc_max, T_min = T_min, T_max = T_max,
  Nk = 50, Nt = 50, use_variance = TRUE, corr = FALSE
)
prices_proj_cont_var <- projected_surface_var$Price

projected_surface_cov <- resolve_all_arbitrages_continuous_MF(
  model_continuous_MF, S0 = S0, r = risk_free_rate,
  K_perc_min = K_perc_min, K_perc_max = K_perc_max, T_min = T_min, T_max = T_max,
  Nk = 50, Nt = 50, use_variance = FALSE, corr = TRUE
)
prices_proj_cont_cov <- projected_surface_cov$Price

# Projection cokriging mf 
projected_surface_cokriging_var <- resolve_all_arbitrages_cokriging(
  model_CK_MF, S0 = S0, r = risk_free_rate,
  K_perc_min = K_perc_min, K_perc_max = K_perc_max, T_min = T_min, T_max = T_max,
  Nk = 50, Nt = 50, use_variance = TRUE, corr = FALSE
)
prices_proj_cokriging_var <- projected_surface_cokriging_var$Price

projected_surface_cokriging_cov <- resolve_all_arbitrages_cokriging(
  model_CK_MF, S0 = S0, r = risk_free_rate,
  K_perc_min = K_perc_min, K_perc_max = K_perc_max, T_min = T_min, T_max = T_max,
  Nk = 50, Nt = 50, use_variance = FALSE, corr = TRUE
)
prices_proj_cokriging_cov <- projected_surface_cokriging_cov$Price


### ARBITRAGE VIOLATIONS (percentages) ---------------------------------------------
# includes a high-fidelity reference row
# High fidelity uses its OWN small grid (build_hf_check_grid), not a subsample
# of X_test: each point is an independent Heston MC run (expensive), and the
# monotonicity/convexity/calendar checks need repeated K/T values to mean
# anything, which a random subsample of a 2500-point grid mostly doesn't have.
X_hf <- build_hf_check_grid(S0, K_perc_min, K_perc_max, T_min, T_max, Nk = 8, Nt = 8)
hf <- evaluate_high_fidelity_points(X_hf, S0, risk_free_rate,
                                     v0_final, kappa_est, theta_est, xi_est, rho_est,
                                     n.sim = 30000, n.steps = 100)

violations_df <- build_arbitrage_report(
  prediction_list = list(
    MF_Unconstrained   = prices_CK_MF,
    Cont_Unconstrained = prices_ContinuousMF,
    Cont_Soft_Fixed    = prices_constrained_cont_fix,
    Cont_Soft_Opt      = prices_constrained_cont_opt,
    Cont_Proj_var      = prices_proj_cont_var,
    Cokriging_Proj_var = prices_proj_cokriging_var,
    Cont_Proj_cov      = prices_proj_cont_cov,
    Cokriging_Proj_cov = prices_proj_cokriging_cov,
    HighFidelity       = hf$prices
  ),
  X_test = list(
    MF_Unconstrained = X_test, Cont_Unconstrained = X_test,
    Cont_Soft_Fixed = X_test, Cont_Soft_Opt = X_test,
    Cont_Proj_var = X_test, Cokriging_Proj_var = X_test,
    Cont_Proj_cov = X_test, Cokriging_Proj_cov = X_test,
    HighFidelity = X_hf
  ),
  S0 = S0, r = risk_free_rate
)
cat("\n=== Arbitrage violations (%) ===\n")
print(violations_df)

# Comparison against High Fidelity at a fixed maturity
T_plot <- 0.25
idx <- which(round(X_test$T, 2) == T_plot)
plot_df <- X_test[idx, ]
ord <- order(plot_df$K)
plot_df <- plot_df[ord, ]

# Recompute High Fidelity only on the selected maturity
hf_plot <- evaluate_high_fidelity_points(
  plot_df, S0, risk_free_rate, v0_final, kappa_est,
  theta_est, xi_est, rho_est, n.sim = 30000, n.steps = 100
)$prices

prices_plot <- list(
  MF_Unconstrained = prices_CK_MF[idx][ord],
  Cont_Unconstrained = prices_ContinuousMF[idx][ord],
  Cont_Soft_Fixed = prices_constrained_cont_fix[idx][ord],
  Cont_Soft_Opt = prices_constrained_cont_opt[idx][ord],
  Cont_Proj_var = prices_proj_cont_var[idx][ord],
  Cokriging_Proj_var = prices_proj_cokriging_var[idx][ord],
  Cont_Proj_cov = prices_proj_cont_cov[idx][ord],
  Cokriging_Proj_cov = prices_proj_cokriging_cov[idx][ord]
)


model_cols <- c("blue", "red", "darkgreen", "orange",
                "purple", "brown", "deeppink", "cyan")

# Price comparison
plot(plot_df$K, hf_plot, type = "l", lwd = 3, col = "black",
     xlab = "Strike K", ylab = "Option Price",
     main = paste("Model Comparison vs High Fidelity (T =", T_plot, ")"))

for (i in seq_along(prices_plot))
  lines(plot_df$K, prices_plot[[i]], col = model_cols[i], lwd = 1.5)

legend("topright", c("High Fidelity", names(prices_plot)),
       col = c("black", model_cols), lwd = c(3, rep(1.5, length(prices_plot))),
       bty = "n")

# Difference from High Fidelity
diff_plot <- lapply(prices_plot, function(x) x - hf_plot)
ylim_diff <- range(unlist(diff_plot))

plot(plot_df$K, diff_plot[[1]], type = "l", lwd = 2,
     col = model_cols[1], ylim = ylim_diff,
     xlab = "Strike K", ylab = "Model - High Fidelity",
     main = paste("Difference from High Fidelity (T =", T_plot, ")"))

for (i in 2:length(diff_plot))
  lines(plot_df$K, diff_plot[[i]], col = model_cols[i], lwd = 2)

abline(h = 0, lty = 2)

legend("topright", names(prices_plot),
       col = model_cols, lwd = 2, bty = "n")


# pricing difference between two models 
price_model_1 <- prices_plot$MF_Unconstrained
price_model_2 <- prices_plot$Cokriging_Proj_var
Abs_diff      <- round(abs(price_model_1 - price_model_2), 4)

plot(plot_df$K, price_model_1, type = "b", pch = 16, col = "blue",
     lwd = 2, xlab = "Strike K", ylab = "Option Price",
     main = paste("Option Price Comparison (T =", T_plot, ")"))
lines(plot_df$K, price_model_2, type = "b", pch = 17,
      col = "red", lwd = 2)
legend("bottomleft", c("price_model_1", "price_model_2"),
       col = c("blue", "red"), pch = c(16, 17), lwd = 2, bty = "n")
'''
plot(plot_df$K, Abs_diff, type = "b", pch = 16, lwd = 2,
     xlab = "Strike K", ylab = "price_model_1 - price_model_2",
     main = paste("Model Price Difference (T =", T_plot, ")"))
abline(h = 0, lty = 2)
'''
### Sensitivity analysis to kernel design --------------------------------------
# Builds a small independent high-fidelity test set once (X_hf_test/Y_hf_test),
# reused by every sub-analysis below: (1) co-kriging kernel choice, (2) MC
# discretization convergence order -> theoretical alpha, (3) continuous-MF
# kernel choice under theoretical vs. MLE-estimated alpha.

# sample for test dataset 
n <- 30
N_L0 <- n + 1 
X_hf_test <- generate_maximin_nested_design(S0 = S0, N_L = N_L0, N_H = n,
                                                K_perc_min = K_perc_min, K_perc_max = K_perc_max,
                                                T_min = T_min, T_max = T_max)

Y_hf_test <- compute_multifidelity_responses(X_L = X_hf_test$X_L, X_H = X_hf_test$X_H,
                                                h.nsteps = h.nsteps, l.nsteps = l.nsteps)$y_H

X_hf_test <- X_hf_test$X_H

### Sub-analysis 1: co-kriging kernel choice ------------------------------------
# cokriging kernel design
kernels <- c("gauss", "exp", "matern3_2", "matern5_2")

kernel_grid <- expand.grid(
  Kernel_L = kernels,
  Kernel_H = kernels,
  stringsAsFactors = FALSE
)

models <- setNames(lapply(seq_len(nrow(kernel_grid)), function(i) {
  
  fit_multifidelity_CK(
    X_L, y_L, X_H, y_H,
    covtype_L = kernel_grid$Kernel_L[i],
    covtype_H = kernel_grid$Kernel_H[i]
  )
  
}), paste(kernel_grid$Kernel_L, kernel_grid$Kernel_H, sep = "_"))

# co-kriging kernel comparison (sub-analysis 1) -- same result as your
# original code, just via the reusable function
kernel_results <- score_models_on_test(
  models = models, predict_fn = predict_multifidelity_CK,
  X_test = X_hf_test, Y_test = Y_hf_test,
  mu_field = "mu_H", sd_field = "sd_H"
)
rownames(kernel_results) <- NULL
kernel_results


### Sub-analysis 3: continuous-MF kernel choice (theoretical vs. MLE alpha) ----
# sensitive analysis to different kernel 
kernel_combinations <- list(
  RBF_RBF = c("rbf", "rbf"),
  M32_M32 = c("matern3_2", "matern_2"),
  M52_M52 = c("matern5_2", "matern5_2"),
  RBF_M32 = c("rbf", "matern3_2"),
  RBF_M52 = c("rbf", "matern5_2"),
  M32_RBF = c("matern3_2", "rbf"),
  M32_M52 = c("matern3_2", "matern5_2"),
  M52_M32 = c("matern5_2", "matern3_2"),
  M52_RBF = c("matern5_2", "rbf")
)

# using the theoretical information about alpha 
theor_alpha_no_crn <- 0.7178224
theor_alpha_crn <- 2.7806009

models_theor_alpha_crn <- lapply(kernel_combinations, function(k) {
  fit_continuous_MF(
    X_L, y_L, X_H, y_H,
    kernel_phi = k[1],
    kernel_delta = k[2],
    alpha_fixed = theor_alpha_crn
  )
})
names(models_theor_alpha_crn) <- names(kernel_combinations)

models_theor_alpha_no_crn <- lapply(kernel_combinations, function(k) {
  fit_continuous_MF(
    X_L, y_L, X_H, y_H,
    kernel_phi = k[1],
    kernel_delta = k[2],
    alpha_fixed = theor_alpha_no_crn
  )
})
names(models_theor_alpha_no_crn) <- names(kernel_combinations)

models_without_alpha <- lapply(kernel_combinations, function(k) {
  fit_continuous_MF(
    X_L, y_L, X_H, y_H,
    kernel_phi = k[1],
    kernel_delta = k[2],
    alpha_fixed = NULL
  )
})
names(models_without_alpha) <- names(kernel_combinations)

# continuous-MF kernel comparison with theoretical alpha,
# also reusable, now including the fitted Alpha as an extra column
kernel_results_theor_alpha_crn <- score_models_on_test(
  models = models_theor_alpha_crn, predict_fn = predict_continuous_MF,
  X_test = X_hf_test, Y_test = Y_hf_test,
  mu_field = "mean", sd_field = "sd",
  extra_cols = function(model) list(alpha_crn = model$alpha)
)
rownames(kernel_results_theor_alpha_crn) <- NULL

kernel_results_theor_alpha_no_crn <- score_models_on_test(
  models = models_theor_alpha_no_crn, predict_fn = predict_continuous_MF,
  X_test = X_hf_test, Y_test = Y_hf_test,
  mu_field = "mean", sd_field = "sd",
  extra_cols = function(model) list(alpha_no_crn = model$alpha)
)
rownames(kernel_results_theor_alpha_no_crn) <- NULL

kernel_results_without_alpha <- score_models_on_test(
  models = models_without_alpha, predict_fn = predict_continuous_MF,
  X_test = X_hf_test, Y_test = Y_hf_test,
  mu_field = "mean", sd_field = "sd",
  extra_cols = function(model) list(alpha_no_crn = model$alpha)
)
rownames(kernel_results_without_alpha) <- NULL

kernel_results_theor_alpha_crn
kernel_results_theor_alpha_no_crn
kernel_results_without_alpha


### registry to replicate the experiment different times ------------------------

# Co-kriging kernel registry: every (covtype_L, covtype_H) combination
ck_kernel_registry <- local({
  kernels <- c("gauss", "exp", "matern3_2", "matern5_2")
  kernel_grid <- expand.grid(Kernel_L = kernels, Kernel_H = kernels, stringsAsFactors = FALSE)

  setNames(
    lapply(seq_len(nrow(kernel_grid)), function(i) {
      force(i)
      function(X_L, y_L, X_H, y_H, ctx) {
        m <- fit_multifidelity_CK(X_L, y_L, X_H, y_H,
                                   covtype_L = kernel_grid$Kernel_L[i],
                                   covtype_H = kernel_grid$Kernel_H[i])
        function(X) { p <- predict_multifidelity_CK(m, X); list(mean = p$mu_H, sd = p$sd_H) }
      }
    }),
    paste(kernel_grid$Kernel_L, kernel_grid$Kernel_H, sep = "_")
  )
})



# Continuous-MF kernel registry -- theoretical alpha, ESTIMATED WITH CRN
# alpha is fixed to theor_alpha_crn for every kernel pair (isolates the
# effect of kernel choice alone, holding alpha constant across repeats).
cont_kernel_registry_theor_crn <- setNames(
  lapply(kernel_combinations, function(k) {
    force(k)
    function(X_L, y_L, X_H, y_H, ctx) {
      m <- fit_continuous_MF(X_L, y_L, X_H, y_H,
                              n.steps_L = ctx$l.nsteps, n.steps_H = ctx$h.nsteps,
                              kernel_phi = k[1], kernel_delta = k[2],
                              alpha_fixed = theor_alpha_crn)
      function(X) predict_continuous_MF(m, X)
    }
  }),
  names(kernel_combinations)
)

# Continuous-MF kernel registry -- theoretical alpha, ESTIMATED WITHOUT CRN
# Same as above but with the naive (non-CRN) convergence-experiment alpha,
# so the two can be compared against each other and against the MLE
# variant below.
cont_kernel_registry_theor_no_crn <- setNames(
  lapply(kernel_combinations, function(k) {
    force(k)
    function(X_L, y_L, X_H, y_H, ctx) {
      m <- fit_continuous_MF(X_L, y_L, X_H, y_H,
                              n.steps_L = ctx$l.nsteps, n.steps_H = ctx$h.nsteps,
                              kernel_phi = k[1], kernel_delta = k[2],
                              alpha_fixed = theor_alpha_no_crn)
      function(X) predict_continuous_MF(m, X)
    }
  }),
  names(kernel_combinations)
)

# Continuous-MF kernel registry -- OPTIMIZED (MLE-estimated) alpha
# alpha_fixed = NULL lets fit_continuous_MF estimate alpha jointly with
# the other hyperparameters via marginal likelihood, separately for each
# kernel pair and each design repeat (Strategy B from the alpha-estimation
# notebook, as opposed to the two Strategy-A registries above).
cont_kernel_registry_mle <- setNames(
  lapply(kernel_combinations, function(k) {
    force(k)
    function(X_L, y_L, X_H, y_H, ctx) {
      m <- fit_continuous_MF(X_L, y_L, X_H, y_H,
                              n.steps_L = ctx$l.nsteps, n.steps_H = ctx$h.nsteps,
                              kernel_phi = k[1], kernel_delta = k[2],
                              alpha_fixed = NULL)
      function(X) predict_continuous_MF(m, X)
    }
  }),
  names(kernel_combinations)
)

# Usage
N_design_repeats = 5 
n_test_repeats = 3
n_test_grid = 15

ck_kernel_replicated <- run_replicated_kernel_experiment(
  kernel_registry = ck_kernel_registry,
  n_design_repeats = N_design_repeats, n_test_repeats = n_test_repeats,
  N_L = 100, N_H = 20, n_test_grid = n_test_grid,
  S0 = S0, r = risk_free_rate, v0 = v0_final,
  kappa = kappa_est, theta = theta_est, xi = xi_est, rho = rho_est,
  l.nsteps = l.nsteps, h.nsteps = h.nsteps, n.sim = n.sim, option_type = "Call",
  K_perc_min = K_perc_min, K_perc_max = K_perc_max, T_min = T_min, T_max = T_max,
  coverage_level = 0.90, seed = 2026, verbose = TRUE
)
ck_kernel_replicated$summary[] <- lapply(
  ck_kernel_replicated$summary,
  function(x) if (is.numeric(x)) round(x, 3) else x
)

print(ck_kernel_replicated$summary)
write.csv(ck_kernel_replicated$long, "replicated_kernel_cokriging_long.csv", row.names = FALSE)
write.csv(ck_kernel_replicated$summary, "replicated_kernel_cokriging_summary.csv", row.names = FALSE)

cont_replicated_theor_crn <- run_replicated_kernel_experiment(
  kernel_registry = cont_kernel_registry_theor_crn,
  n_design_repeats = N_design_repeats, n_test_repeats = n_test_repeats,
  N_L = 100, N_H = 20, n_test_grid = n_test_grid,
  S0 = S0, r = risk_free_rate, v0 = v0_final,
  kappa = kappa_est, theta = theta_est, xi = xi_est, rho = rho_est,
  l.nsteps = l.nsteps, h.nsteps = h.nsteps, n.sim = n.sim, option_type = "Call",
  K_perc_min = K_perc_min, K_perc_max = K_perc_max, T_min = T_min, T_max = T_max,
  coverage_level = 0.90, seed = 2026, verbose = TRUE
)
cont_replicated_theor_crn$summary[] <- lapply(
  cont_replicated_theor_crn$summary,
  function(x) if (is.numeric(x)) round(x, 3) else x
)

print(cont_replicated_theor_crn$summary)
write.csv(cont_replicated_theor_crn$long, "replicated_kernel_theor_crn_long.csv", row.names = FALSE)
write.csv(cont_replicated_theor_crn$summary, "replicated_kernel_theor_crn_summary.csv", row.names = FALSE)

cont_replicated_theor_no_crn <- run_replicated_kernel_experiment(
  kernel_registry = cont_kernel_registry_theor_no_crn,
  n_design_repeats = N_design_repeats, n_test_repeats = n_test_repeats,
  N_L = 100, N_H = 20, n_test_grid = n_test_grid,
  S0 = S0, r = risk_free_rate, v0 = v0_final,
  kappa = kappa_est, theta = theta_est, xi = xi_est, rho = rho_est,
  l.nsteps = l.nsteps, h.nsteps = h.nsteps, n.sim = n.sim, option_type = "Call",
  K_perc_min = K_perc_min, K_perc_max = K_perc_max, T_min = T_min, T_max = T_max,
  coverage_level = 0.90, seed = 2026, verbose = TRUE
)
cont_replicated_theor_no_crn$summary[] <- lapply(
  cont_replicated_theor_no_crn$summary,
  function(x) if (is.numeric(x)) round(x, 3) else x
)

print(cont_replicated_theor_no_crn$summary)
write.csv(cont_replicated_theor_no_crn$long, "replicated_kernel_theor_no_crn_long.csv", row.names = FALSE)
write.csv(cont_replicated_theor_no_crn$summary, "replicated_kernel_theor_no_crn_summary.csv", row.names = FALSE)

cont_replicated_mle <- run_replicated_kernel_experiment(
  kernel_registry = cont_kernel_registry_mle,
  n_design_repeats = N_design_repeats, n_test_repeats = n_test_repeats,
  N_L = 100, N_H = 20, n_test_grid = n_test_grid,
  S0 = S0, r = risk_free_rate, v0 = v0_final,
  kappa = kappa_est, theta = theta_est, xi = xi_est, rho = rho_est,
  l.nsteps = l.nsteps, h.nsteps = h.nsteps, n.sim = n.sim, option_type = "Call",
  K_perc_min = K_perc_min, K_perc_max = K_perc_max, T_min = T_min, T_max = T_max,
  coverage_level = 0.90, seed = 2026, verbose = TRUE
)
cont_replicated_mle$summary[] <- lapply(
  cont_replicated_mle$summary,
  function(x) if (is.numeric(x)) round(x, 3) else x
)

print(cont_replicated_mle$summary)
write.csv(cont_replicated_mle$long, "replicated_kernel_mle_long.csv", row.names = FALSE)
write.csv(cont_replicated_mle$summary, "replicated_kernel_mle_summary.csv", row.names = FALSE)


### REPLICATED DESIGN-OF-EXPERIMENTS ROBUSTNESS STUDY -------------------------------------
# Retrains each of the 4 selected models on several independent X_L/X_H
# draws, evaluates each fit on several independent test grids, and reports
# mean/sd of RMSE, Coverage_90, and every arbitrage-% KPI per model.
#
# To test a DIFFERENT model, just swap keys here (see names(model_registry)
# in 13_replicated_experiment.R for all currently available options, or add
# a new registry entry with the same builder signature).
selected_models <- c("mf_unconstrained_mat52_mat52","mf_unconstrained_gauss_gauss" , "cont_unconstrained_rbf", "cont_unconstrained_matern52",
         "cont_unconstrained_ther_alpha_matern32_no_crn", "cont_unconstrained_ther_alpha_matern52_no_crn", 
         "cont_unconstrained_ther_alpha_matern52_crn", "cont_soft_fixed",
         "cont_soft_opt", "cont_proj_cov_mle_alpha","cont_proj_cov_no_crn_alpha", "cokriging_proj_cov", "high_fidelity" 
     )

replicated <- run_replicated_experiment(
  model_keys = selected_models,
  n_design_repeats = 5, 
  n_test_repeats = 3,
  N_L = 100, 
  N_H = 20, 
  n_test_grid = 15,
  S0 = S0, r = risk_free_rate, v0 = v0_final, kappa = kappa_est, theta = theta_est,
  xi = xi_est, rho = rho_est, l.nsteps = l.nsteps, h.nsteps = h.nsteps, n.sim = n.sim,
  option_type = option_type, K_perc_min = K_perc_min, K_perc_max = K_perc_max,
  T_min = T_min, T_max = T_max,
  coverage_level = 0.90,
  proj_Nk = 25, proj_Nt = 25,
  seed = 2026, verbose = TRUE
)


cat("\n=== Replicated experiment: mean +/- sd per model, across",
    5, "designs x", 3, "test sets ===\n")
print(replicated$summary)

write.csv(replicated$long, "replicated_experiment_long.csv", row.names = FALSE)
write.csv(replicated$summary, "replicated_experiment_summary.csv", row.names = FALSE)

### Sensitive analysis through N_H and N_L grid and KPI ------------------------------

result_npoints_sens <- run_experiment(
  model_key = "mf_unconstrained_gauss_gauss",
  
  N_L_grid = c(30,50,75,100,150),
  N_H_grid = c(10,15,20,25),
  
  n_design_repeats = 5,
  n_test_repeats = 5,
  n_test_grid = 15,
  
  S0 = S0, r = risk_free_rate, v0 = v0_final,
  kappa = kappa_est, theta = theta_est, xi = xi_est, rho = rho_est,
  l.nsteps = l.nsteps, h.nsteps = h.nsteps, n.sim = n.sim,
  option_type = option_type, K_perc_min = K_perc_min, K_perc_max = K_perc_max,
  T_min = T_min, T_max = T_max,
  coverage_level = 0.90,
  proj_Nk = 25, proj_Nt = 25,
  times_predict = 20,
  seed = 123, verbose = TRUE
)

result_df <- result_npoints_sens$summary[, c(
  "N_L",
  "N_H",
  "RMSE_mean",
  "RMSE_sd",
  "Fit_Time_ms_mean",
  "Prediction_Time_ms_mean",
  "Total_Time_ms_mean"
)]

# kpi 
kpi_df <- build_kpi(result_npoints_sens$summary, w_rmse = 0.5, w_cost = 0.5)

# pareto frontier
pareto_df <- find_pareto_frontier(
  kpi_df,
  rmse_col = "RMSE_mean",
  time_col = "Total_Time_ms"
)

# pareto frontier plot 
plot_pareto_frontier(
  pareto_df,
  rmse_col    = "RMSE_mean",
  time_col    = "Total_Time_ms",
  rmse_sd_col = "RMSE_sd",
  time_sd_col = "Total_Time_ms_sd",
  show_sd     = TRUE
)

# Best candidates
candidati <- pareto_df[pareto_df$Pareto == TRUE, ]

# Select best KPI models based on pareto frontier
best <- candidati[which.min(candidati$KPI), ]
