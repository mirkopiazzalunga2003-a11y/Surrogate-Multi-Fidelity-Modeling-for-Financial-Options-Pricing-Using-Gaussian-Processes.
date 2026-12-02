# ==============================================================================
# 13_replicated_experiment.R -- Repeated design-of-experiments robustness
# study: retrain each model on several independent X_L/X_H draws, evaluate
# each fit on several independent test sets, aggregate mean/sd per model.
# ==============================================================================

#' Swappable model registry
#'
#' Each entry: function(X_L, y_L, X_H, y_H, ctx) -> predict_fn(X) -> list(mean=, sd=).
#' ctx carries S0, r, v0, kappa, theta, xi, rho, l.nsteps, h.nsteps, n.sim,
#' option_type, K_perc_min, K_perc_max, T_min, T_max, proj_Nk, proj_Nt.
#' To test a different model in run_replicated_experiment(), either pick a
#' different key already here, or add a new entry with the same signature --
#' nothing else needs to change.
#' input values are already fitted to be the best possible models based on sensitive analyis about kernels
model_registry <- list(

  mf_unconstrained_mat52_mat52 = function(X_L, y_L, X_H, y_H, ctx) {
    m <- fit_multifidelity_CK(X_L, y_L, X_H, y_H, covtype_L = "matern5_2", covtype_H = "matern5_2")
    function(X) { p <- predict_multifidelity_CK(m, X); list(mean = p$mu_H, sd = p$sd_H) }
  },
  
  mf_unconstrained_gauss_gauss = function(X_L, y_L, X_H, y_H, ctx) {
    m <- fit_multifidelity_CK(X_L, y_L, X_H, y_H, covtype_L = "gauss", covtype_H = "gauss")
    function(X) { p <- predict_multifidelity_CK(m, X); list(mean = p$mu_H, sd = p$sd_H) }
  },

  cont_unconstrained_rbf = function(X_L, y_L, X_H, y_H, ctx) {
    m <- fit_continuous_MF(X_L, y_L, X_H, y_H, n.steps_L = ctx$l.nsteps, n.steps_H = ctx$h.nsteps,
            kernel_phi = "rbf", kernel_delta = "rbf", alpha_fixed = NULL)
    function(X) predict_continuous_MF(m, X)
  },

  cont_unconstrained_matern52 = function(X_L, y_L, X_H, y_H, ctx) {
    m <- fit_continuous_MF(X_L, y_L, X_H, y_H, n.steps_L = ctx$l.nsteps, n.steps_H = ctx$h.nsteps,
            kernel_phi = "matern5_2", kernel_delta = "matern5_2", alpha_fixed = NULL)
    function(X) predict_continuous_MF(m, X)
  },

  cont_unconstrained_ther_alpha_matern32_no_crn = function(X_L, y_L, X_H, y_H, ctx) {
    m <- fit_continuous_MF(X_L, y_L, X_H, y_H, n.steps_L = ctx$l.nsteps, n.steps_H = ctx$h.nsteps,
            kernel_phi = "matern3_2", kernel_delta = "matern3_2", alpha_fixed =  0.7178224)
    function(X) predict_continuous_MF(m, X)
  },
  cont_unconstrained_ther_alpha_matern52_no_crn = function(X_L, y_L, X_H, y_H, ctx) {
    m <- fit_continuous_MF(X_L, y_L, X_H, y_H, n.steps_L = ctx$l.nsteps, n.steps_H = ctx$h.nsteps,
            kernel_phi = "matern5_2", kernel_delta = "matern5_2", alpha_fixed =  0.7178224)
    function(X) predict_continuous_MF(m, X)
  },

  cont_unconstrained_ther_alpha_matern52_crn = function(X_L, y_L, X_H, y_H, ctx) {
    m <- fit_continuous_MF(X_L, y_L, X_H, y_H, n.steps_L = ctx$l.nsteps, n.steps_H = ctx$h.nsteps,
            kernel_phi = "matern5_2", kernel_delta = "matern5_2", alpha_fixed =  2.7806009)
    function(X) predict_continuous_MF(m, X)
  },

  cont_soft_fixed = function(X_L, y_L, X_H, y_H, ctx) {
    base <- fit_continuous_MF(X_L, y_L, X_H, y_H, n.steps_L = ctx$l.nsteps, n.steps_H = ctx$h.nsteps,
              kernel_phi = "rbf", kernel_delta = "rbf", alpha_fixed = NULL)
    m <- fit_constrained_continuous_MF(base, S0 = ctx$S0, r = ctx$r,
           K_range = range(X_L$K), T_range = range(X_L$T), n_grid = 7,
           type = "fixed", target_scale = "local")
    function(X) predict_constrained_continuous_MF(m, X)
  },

  cont_soft_opt = function(X_L, y_L, X_H, y_H, ctx) {
    base <- fit_continuous_MF(X_L, y_L, X_H, y_H, n.steps_L = ctx$l.nsteps, n.steps_H = ctx$h.nsteps,
              kernel_phi = "rbf", kernel_delta = "rbf", alpha_fixed = NULL)
    m <- fit_constrained_continuous_MF(base, S0 = ctx$S0, r = ctx$r,
           K_range = range(X_L$K), T_range = range(X_L$T), n_grid = 7,
           type = "optimize", target_scale = "local")
    function(X) predict_constrained_continuous_MF(m, X)
  },

  cont_proj_cov_no_crn_alpha = function(X_L, y_L, X_H, y_H, ctx) {
    base <- fit_continuous_MF(X_L, y_L, X_H, y_H, n.steps_L = ctx$l.nsteps, n.steps_H = ctx$h.nsteps,
              kernel_phi = "matern5_2", kernel_delta = "matern5_2", alpha_fixed = 0.7178224)
    surface <- resolve_all_arbitrages_continuous_MF(base, S0 = ctx$S0, r = ctx$r,
                 K_perc_min = ctx$K_perc_min, K_perc_max = ctx$K_perc_max,
                 T_min = ctx$T_min, T_max = ctx$T_max,
                 Nk = ctx$proj_Nk, Nt = ctx$proj_Nt, use_variance = FALSE, corr = TRUE)
    function(X) list(mean = interp_price_surface(X, surface), sd = NULL)
  },

  cont_proj_cov_mle_alpha = function(X_L, y_L, X_H, y_H, ctx) {
    base <- fit_continuous_MF(X_L, y_L, X_H, y_H, n.steps_L = ctx$l.nsteps, n.steps_H = ctx$h.nsteps,
              kernel_phi = "matern5_2", kernel_delta = "matern5_2", alpha_fixed = NULL)
    surface <- resolve_all_arbitrages_continuous_MF(base, S0 = ctx$S0, r = ctx$r,
                 K_perc_min = ctx$K_perc_min, K_perc_max = ctx$K_perc_max,
                 T_min = ctx$T_min, T_max = ctx$T_max,
                 Nk = ctx$proj_Nk, Nt = ctx$proj_Nt, use_variance = FALSE, corr = TRUE)
    function(X) list(mean = interp_price_surface(X, surface), sd = NULL)
  },

  cokriging_proj_cov = function(X_L, y_L, X_H, y_H, ctx) {
    m <- fit_multifidelity_CK(X_L, y_L, X_H, y_H, covtype_L = "gauss", covtype_H = "gauss")
    surface <- resolve_all_arbitrages_cokriging(m, S0 = ctx$S0, r = ctx$r,
                 K_perc_min = ctx$K_perc_min, K_perc_max = ctx$K_perc_max,
                 T_min = ctx$T_min, T_max = ctx$T_max,
                 Nk = ctx$proj_Nk, Nt = ctx$proj_Nt, use_variance = FALSE, corr = TRUE)
    function(X) list(mean = interp_price_surface(X, surface), sd = NULL)
  },

  high_fidelity = function(X_L, y_L, X_H, y_H, ctx) {
  function(X) {
    list(
      mean = evaluate_high_fidelity_points(
        X, ctx$S0, ctx$r,
        ctx$v0, ctx$kappa, ctx$theta, ctx$xi, ctx$rho,
        n.sim = ctx$n.sim,
        n.steps = ctx$h.nsteps,
        option_type = ctx$option_type
      )$prices,
      sd = NULL
    )
  }
}
)

coverage <- function(y, mu, sd, level) {
    alpha <- 1 - level
    lower <- mu + qnorm(alpha/2) * sd
    upper <- mu + qnorm(1 - alpha/2) * sd
    mean(y >= lower & y <= upper)
}

#' Repeated design-of-experiments robustness study
#'
#' For each of n_design_repeats: draw a fresh X_L/X_H (generate_maximin_nested_design),
#' fit every model in model_keys on it. For each fit, evaluate on
#' n_test_repeats independent test grids (fresh high-fidelity ground truth
#' each time), recording RMSE / Coverage / arbitrage-% per (design_rep,
#' test_rep, model). Finally aggregate to mean/sd per model across all
#' design_rep x test_rep combinations.
#'
#' @param model_keys character vector, keys into model_registry.
#' @param n_design_repeats integer, number of independent X_L/X_H draws (retrainings).
#' @param n_test_repeats   integer, number of independent test grids per fit.
#' @param N_L,N_H          low/high-fidelity design sizes per repeat.
#' @param n_test_grid      test grid resolution per dim (grid needed for the
#'                         arbitrage KPIs, not just RMSE/coverage).
#' @param S0,r,v0,kappa,theta,xi,rho  Heston parameters (v0/kappa/theta/xi/rho
#'                         held fixed across repeats -- only the sampled
#'                         designs and MC noise vary).
#' @param l.nsteps,h.nsteps,n.sim,option_type  Monte Carlo settings.
#' @param K_perc_min,K_perc_max,T_min,T_max    domain.
#' @param coverage_level   e.g. 0.90 for Coverage_90.
#' @param proj_Nk,proj_Nt  grid resolution used internally by *_proj_* models
#'                         (kept smaller than the main pipeline's 50x50 to
#'                         keep repeated QP solves fast).
#' @param seed             optional RNG seed (applied once, at the start).
#' @param verbose          print progress per design repeat.
#' @return list(long = data.frame, one row per design_rep x test_rep x model;
#'              summary = data.frame, one row per model, `<metric>_mean` and
#'              `<metric>_sd` columns).
run_replicated_experiment <- function(
    model_keys,
    n_design_repeats = 5, n_test_repeats = 3,
    N_L = 40, N_H = 8, n_test_grid = 6,
    S0, r, v0, kappa, theta, xi, rho,
    l.nsteps, h.nsteps, n.sim, option_type = "Call",
    K_perc_min, K_perc_max, T_min, T_max,
    coverage_level = 0.90,
    proj_Nk = 25, proj_Nt = 25,
    seed = NULL, verbose = TRUE) {

  ctx <- list(
    S0 = S0, r = r, v0 = v0, kappa = kappa,
    theta = theta, xi = xi, rho = rho,
    l.nsteps = l.nsteps, h.nsteps = h.nsteps,
    n.sim = n.sim, option_type = option_type,
    K_perc_min = K_perc_min, K_perc_max = K_perc_max,
    T_min = T_min, T_max = T_max,
    proj_Nk = proj_Nk, proj_Nt = proj_Nt
  )

  if (!is.null(seed)) set.seed(seed)

  results <- list()
  fit_models <- setdiff(model_keys, "high_fidelity")

  # prepare test datasets
  test_sets <- vector("list", n_test_repeats)

  for (i in seq_len(n_test_repeats)) {
    
    # Generate test set
    test_set <- generate_hf_test_set(
      S0 = S0,
      r = risk_free_rate,
      v0 = v0_final,
      kappa = kappa_est,
      theta = theta_est,
      xi = xi_est,
      rho = rho_est,
      K_perc_min = K_perc_min,
      K_perc_max = K_perc_max,
      T_min = T_min,
      T_max = T_max,
      n_test_grid = 5,
      h.nsteps = h.nsteps,
      n.sim = n.sim,
      option_type = "Call",
      seed = 1000 + i
    )
    
    X_test <- test_set$X_test
    
    # Measure HF evaluation time
    hf_time <- system.time({
      y_true <- evaluate_high_fidelity_points(
        X_test,
        S0, risk_free_rate, v0_final,
        kappa_est, theta_est, xi_est, rho_est,
        n.sim = n.sim,
        n.steps = h.nsteps,
        option_type = "Call"
      )$prices
    })["elapsed"]
    
    hf_time_ms <- as.numeric(hf_time) * 1000
    
    # Save everything
    test_sets[[i]] <- list(
      X_test = X_test,
      y_true = y_true,
      hf_time_ms = hf_time_ms
    )
  }

  for (d in seq_len(n_design_repeats)) {

    if (verbose)
      cat(sprintf(
        "[design %d/%d] sampling X_L/X_H, fitting %d model(s)...\n",
        d, n_design_repeats, length(fit_models)
      ))

    # ---- Design ----
    design <- generate_maximin_nested_design(
      S0 = S0, N_L = N_L, N_H = N_H,
      K_perc_min = K_perc_min, K_perc_max = K_perc_max,
      T_min = T_min, T_max = T_max
    )

    X_L_d <- design$X_L
    X_H_d <- design$X_H

    resp <- compute_multifidelity_responses(
      X_L = X_L_d, X_H = X_H_d,
      option_type = option_type,
      h.nsteps = h.nsteps, l.nsteps = l.nsteps
    )

    y_L_d <- resp$y_L
    y_H_d <- resp$y_H

    # ---- Fit models ----
    fit_times <- numeric(length(fit_models))
    names(fit_times) <- fit_models

    predict_fns <- setNames(lapply(fit_models, function(k) {

      builder <- model_registry[[k]]

      if (is.null(builder))
        stop("Unknown model key: '", k, "'")

      fit_time <- system.time({
        pred_fn <- builder(
          X_L_d, y_L_d,
          X_H_d, y_H_d,
          ctx
        )
      })["elapsed"]

      fit_times[k] <<- as.numeric(fit_time) * 1000
      pred_fn

    }), fit_models)

    # ---- Test sets ----
    for (te in seq_len(n_test_repeats)) {

      hf_time <- as.numeric(test_sets[[te]]$hf_time_ms) * 1000
      X_test_te <- test_sets[[te]]$X_test
      y_true_te <- test_sets[[te]]$y_true

      # ---- High-fidelity metrics ----
      if ("high_fidelity" %in% model_keys) {

        viol_hf <- check_all_arbitrages(
          X_test_te, y_true_te, S0, r
        )

        results[[length(results) + 1]] <- data.frame(
          design_rep = d,
          test_rep = te,
          Model = "high_fidelity",
          RMSE = NA_real_,
          Coverage = NA_real_,
          Any_Arbitrage_Rate =
            viol_hf$Any_Arbitrage_Rate,
          Average_Violations_per_Point =
            viol_hf$Average_Violations_per_Point,
          Fit_Time_ms = NA_real_,
          Prediction_Time_ms = hf_time,
          Total_Time_ms = hf_time,
          check.names = FALSE
        )
      }

      # ---- Predictions ----
      for (k in fit_models) {

        prediction_time <- system.time({
          pred <- predict_fns[[k]](X_test_te)
        })["elapsed"]

        prediction_time <- as.numeric(prediction_time) * 1000

        pred_mean <- if (is.list(pred)) pred$mean else pred
        pred_sd   <- if (is.list(pred)) pred$sd else NULL

        # Accuracy
        resid <- y_true_te - pred_mean
        rmse <- sqrt(mean(resid^2))

        cov_k <- if (!is.null(pred_sd)) {
          coverage(
            y_true_te,
            pred_mean,
            pred_sd,
            coverage_level
          )
        } else {
          NA_real_
        }

        # Arbitrage
        viol <- check_all_arbitrages(
          X_test_te, pred_mean, S0, r
        )

        # Total computational time
        total_time <- fit_times[k] + prediction_time

        results[[length(results) + 1]] <- data.frame(
          design_rep = d,
          test_rep = te,
          Model = k,
          RMSE = rmse,
          Coverage = cov_k,
          Any_Arbitrage_Rate =
            viol$Any_Arbitrage_Rate,
          Average_Violations_per_Point =
            viol$Average_Violations_per_Point,
          Fit_Time_ms = fit_times[k],
          Prediction_Time_ms = prediction_time,
          Total_Time_ms = total_time,
          check.names = FALSE
        )
      }
    }
  }

  # ---- Long results ----
  long_df <- do.call(rbind, results)

  names(long_df)[names(long_df) == "Coverage"] <-
    paste0("Coverage_", round(coverage_level * 100))

  # ---- Summary ----
  metric_cols <- setdiff(
    names(long_df),
    c("design_rep", "test_rep", "Model")
  )

  summary_df <- do.call(
    rbind,
    lapply(split(long_df, long_df$Model), function(sub) {

      out <- data.frame(Model = sub$Model[1])

      for (cn in metric_cols) {
        out[[paste0(cn, "_mean")]] <-
          mean(sub[[cn]], na.rm = TRUE)

        out[[paste0(cn, "_sd")]] <-
          sd(sub[[cn]], na.rm = TRUE)
      }

      out
    })
  )

  rownames(summary_df) <- NULL

  list(
    long = long_df,
    summary = summary_df
  )
}

selected_models <- c(
  "high_fidelity",
  "cont_unconstrained"
)

#' Replicated robustness study for kernel choice within one model family
#'
#' For each of n_design_repeats: draws a fresh X_L/X_H, fits every kernel
#' combination in kernel_registry on it. For each fit, evaluates on
#' n_test_repeats independent test grids, recording RMSE / Coverage /
#' arbitrage-% per (design_rep, test_rep, kernel). Aggregates to mean/sd
#' per kernel across all design_rep x test_rep combinations.
#'
#' @param kernel_registry  named list of builders, each
#'                         function(X_L, y_L, X_H, y_H, ctx) -> predict_fn(X),
#'                         where predict_fn returns list(mean=, sd=) (sd can
#'                         be NULL if the model gives no uncertainty).
#'                         Names become the "Kernel" column in the output.
#' @param n_design_repeats integer, number of independent X_L/X_H draws.
#' @param n_test_repeats   integer, number of independent test grids per fit.
#' @param N_L,N_H          low/high-fidelity design sizes per repeat.
#' @param n_test_grid      test grid resolution per dimension.
#' @param S0,r,v0,kappa,theta,xi,rho  Heston parameters (fixed across repeats).
#' @param l.nsteps,h.nsteps,n.sim,option_type  Monte Carlo settings.
#' @param K_perc_min,K_perc_max,T_min,T_max    domain.
#' @param coverage_level   e.g. 0.90 for Coverage_90.
#' @param seed             optional RNG seed.
#' @param verbose          print progress per design repeat.
#'
#' @return list(long, summary):
#'   long    -- one row per (design_rep, test_rep, Kernel).
#'   summary -- one row per Kernel, `<metric>_mean` / `<metric>_sd` columns
#'              for RMSE, Coverage_<level>, Any_Arbitrage_Rate,
#'              Average_Violations_per_Point, Fit_Time_ms,
#'              Prediction_Time_ms, Total_Time_ms.
run_replicated_kernel_experiment <- function(
    kernel_registry,
    n_design_repeats = 5, n_test_repeats = 3,
    N_L = 40, N_H = 8, n_test_grid = 6,
    S0, r, v0, kappa, theta, xi, rho,
    l.nsteps, h.nsteps, n.sim, option_type = "Call",
    K_perc_min, K_perc_max, T_min, T_max,
    coverage_level = 0.90,
    seed = NULL, verbose = TRUE) {

  ctx <- list(
    S0 = S0, r = r, v0 = v0, kappa = kappa,
    theta = theta, xi = xi, rho = rho,
    l.nsteps = l.nsteps, h.nsteps = h.nsteps,
    n.sim = n.sim, option_type = option_type,
    K_perc_min = K_perc_min, K_perc_max = K_perc_max,
    T_min = T_min, T_max = T_max
  )

  if (!is.null(seed)) set.seed(seed)

  kernel_keys <- names(kernel_registry)
  results <- list()

  # ---- test sets, generated once, reused across all design repeats ----
  test_sets <- vector("list", n_test_repeats)

  for (i in seq_len(n_test_repeats)) {

    test_set <- generate_hf_test_set(
      S0 = S0, r = r, v0 = v0, kappa = kappa, theta = theta, xi = xi, rho = rho,
      K_perc_min = K_perc_min, K_perc_max = K_perc_max, T_min = T_min, T_max = T_max,
      n_test_grid = n_test_grid, h.nsteps = h.nsteps, n.sim = n.sim,
      option_type = option_type, seed = 1000 + i
    )

    X_test <- test_set$X_test

    y_true <- evaluate_high_fidelity_points(
      X_test, S0, r, v0, kappa, theta, xi, rho,
      n.sim = n.sim, n.steps = h.nsteps, option_type = option_type
    )$prices

    test_sets[[i]] <- list(X_test = X_test, y_true = y_true)
  }

  # ---- design repeats ----
  for (d in seq_len(n_design_repeats)) {

    if (verbose)
      cat(sprintf("[design %d/%d] sampling X_L/X_H, fitting %d kernel combination(s)...\n",
                  d, n_design_repeats, length(kernel_keys)))

    design <- generate_maximin_nested_design(
      S0 = S0, N_L = N_L, N_H = N_H,
      K_perc_min = K_perc_min, K_perc_max = K_perc_max, T_min = T_min, T_max = T_max
    )
    X_L_d <- design$X_L
    X_H_d <- design$X_H

    resp <- compute_multifidelity_responses(
      X_L = X_L_d, X_H = X_H_d, option_type = option_type,
      h.nsteps = h.nsteps, l.nsteps = l.nsteps
    )
    y_L_d <- resp$y_L
    y_H_d <- resp$y_H

    fit_times <- numeric(length(kernel_keys))
    names(fit_times) <- kernel_keys

    predict_fns <- setNames(lapply(kernel_keys, function(k) {

      builder <- kernel_registry[[k]]

      fit_time <- system.time({
        pred_fn <- builder(X_L_d, y_L_d, X_H_d, y_H_d, ctx)
      })["elapsed"]

      fit_times[k] <<- as.numeric(fit_time) * 1000
      pred_fn

    }), kernel_keys)

    for (te in seq_len(n_test_repeats)) {

      X_test_te <- test_sets[[te]]$X_test
      y_true_te <- test_sets[[te]]$y_true

      for (k in kernel_keys) {

        prediction_time <- system.time({
          pred <- predict_fns[[k]](X_test_te)
        })["elapsed"]
        prediction_time <- as.numeric(prediction_time) * 1000

        pred_mean <- if (is.list(pred)) pred$mean else pred
        pred_sd   <- if (is.list(pred)) pred$sd else NULL

        resid <- y_true_te - pred_mean
        rmse <- sqrt(mean(resid^2))

        cov_k <- if (!is.null(pred_sd)) {
          coverage(y_true_te, pred_mean, pred_sd, coverage_level)
        } else NA_real_

        viol <- check_all_arbitrages(X_test_te, pred_mean, S0, r)
        total_time <- fit_times[k] + prediction_time

        results[[length(results) + 1]] <- data.frame(
          design_rep = d, test_rep = te, Kernel = k,
          RMSE = rmse, Coverage = cov_k,
          Any_Arbitrage_Rate = viol$Any_Arbitrage_Rate,
          Average_Violations_per_Point = viol$Average_Violations_per_Point,
          Fit_Time_ms = fit_times[k], Prediction_Time_ms = prediction_time,
          Total_Time_ms = total_time, check.names = FALSE
        )
      }
    }
  }

  long_df <- do.call(rbind, results)
  names(long_df)[names(long_df) == "Coverage"] <- paste0("Coverage_", round(coverage_level * 100))

  metric_cols <- setdiff(names(long_df), c("design_rep", "test_rep", "Kernel"))

  summary_df <- do.call(rbind, lapply(split(long_df, long_df$Kernel), function(sub) {
    out <- data.frame(Kernel = sub$Kernel[1])
    for (cn in metric_cols) {
      out[[paste0(cn, "_mean")]] <- mean(sub[[cn]], na.rm = TRUE)
      out[[paste0(cn, "_sd")]]   <- sd(sub[[cn]], na.rm = TRUE)
    }
    out
  }))
  rownames(summary_df) <- NULL

  list(long = long_df, summary = summary_df)
}
