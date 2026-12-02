# ==============================================================================
# 10_performance_metrics.R -- Validation metrics, arbitrage %, and timing,
# combined into one report
# ==============================================================================

#' Out-of-sample validation metrics
#'
#' @param pred numeric vector, model predictions.
#' @param true numeric vector, reference ("true") values (e.g. high-fidelity
#'             Heston MC prices).
#' @param sd   optional numeric vector, model predictive std dev (for Coverage_95).
#' @return named numeric vector:
#'   RMSE        root mean squared error (price units).
#'   Coverage_90 fraction of true values falling inside pred +/- 1.96*sd,
#'               NA if sd not supplied. Should be close to 95% if the model's
#'               uncertainty is well-calibrated; much lower = overconfident,
#'               much higher = underconfident.
compute_metrics <- function(pred, true, sd = NULL) {
  resid <- true - pred
  rmse <- sqrt(mean(resid^2))
  if (!is.null(sd)) {
    z <- resid / sd
    coverage <- mean(abs(z) <= 1.645) * 100
  } else {
    coverage <- NA
  }
  c(RMSE = rmse, Coverage_90 = coverage)
}

#' Generate random (K, T) test points (for timing benchmarks -- no grid
#' structure needed, unlike arbitrage checking)
#'
#' @param n     integer, number of points.
#' @param S0    spot price.
#' @param K_perc_min,K_perc_max,T_min,T_max range.
#' @param seed  optional RNG seed for reproducibility.
#' @return data.frame(K, T)
generate_random_test_points <- function(n, S0, K_perc_min = 0.9, K_perc_max = 1.1,
                                         T_min = 0.05, T_max = 1, seed = NULL) {
  K_min <- ceiling(S0 * K_perc_min)
  K_max <- floor(S0 * K_perc_max)
  K_levels <- K_min:K_max
  
  if (!is.null(seed)) set.seed(seed)
  values <- maximinLHS(n = n, k = 2)
  K_idx <- floor(values[, 1] * length(K_levels)) + 1
  K_idx[K_idx > length(K_levels)] <- length(K_levels)
  
  data.frame(
    K = K_levels[K_idx],
    T = T_min + values[, 2] * (T_max - T_min)
  )
}

#' Compute empirical coverage of predictive intervals
#'
#' Calculates the proportion of observed values that fall within the
#' predictive intervals defined by the specified confidence level.
#'
#' @param y       Numeric vector of observed/true values.
#' @param mu      Numeric vector of predictive means.
#' @param sd      Numeric vector of predictive standard deviations.
#' @param level   Confidence level of the predictive interval (e.g. 0.90).
#' @return Numeric value representing the empirical coverage proportion.
coverage <- function(y, mu, sd, level) {
    alpha <- 1 - level
    lower <- mu + qnorm(alpha/2) * sd
    upper <- mu + qnorm(1 - alpha/2) * sd
    mean(y >= lower & y <= upper)
}

#' Bilinear interpolation on an already-solved projection surface
#'
#' Use this for projection models' predict_fn instead of re-solving the QP
#' on every call (resolve_all_arbitrages_*() is expensive; solve it ONCE,
#' then interpolate cheaply for metrics/violations/timing).
#'
#' @param X_new     data.frame(K, T).
#' @param surface_df data.frame(K, T, Price) from resolve_all_arbitrages_*().
#' @return numeric vector, interpolated prices at X_new.
interp_price_surface <- function(X_new, surface_df) {
  K_coords <- sort(unique(surface_df$K))
  T_coords <- sort(unique(surface_df$T))
  Z_matrix <- matrix(surface_df$Price, nrow = length(K_coords), ncol = length(T_coords), byrow = FALSE)
  fields::interp.surface(list(x = K_coords, y = T_coords, z = Z_matrix),
                          as.matrix(X_new[, c("K", "T")]))
}

#' Score a list of fitted models against a held-out test set
#'
#' For each model in the list, generates predictions on X_test, then
#' computes RMSE, standardized-residual diagnostics (Mean_Z, SD_Z), and
#' coverage at several nominal levels against Y_test. Works with any
#' predict function that returns a mean and an sd, so the same function
#' scores co-kriging models, continuous-MF models, or anything else with
#' a compatible predict interface.
#'
#' @param models       named list of fitted model objects (e.g. one per
#'                     kernel combination). Names become the "Kernel"
#'                     column in the output.
#' @param predict_fn   function(model, X_test) -> a list/object containing
#'                     the predictive mean and sd (e.g. predict_multifidelity_CK
#'                     or predict_continuous_MF).
#' @param X_test       data.frame of test inputs, passed to predict_fn.
#' @param Y_test       numeric vector of true values at X_test, same order.
#' @param mu_field     character. Name of the mean field in predict_fn's
#'                     output (e.g. "mu_H" for CK, "mean" for continuous MF).
#' @param sd_field     character. Name of the sd field in predict_fn's
#'                     output (e.g. "sd_H" for CK, "sd" for continuous MF).
#' @param coverage_levels numeric vector of nominal coverage levels to report.
#'                     Default c(0.50, 0.80, 0.90, 0.95).
#' @param extra_cols   optional function(model) -> named list of extra
#'                     columns to attach per model (e.g. list(Alpha = model$alpha)).
#'                     Useful for the continuous-MF case where you also
#'                     want the fitted/fixed alpha value in the table.
#'
#' @return data.frame, one row per model, with columns:
#'   Kernel, RMSE, Mean_Z, SD_Z, Coverage_<level> for each requested level,
#'   plus any columns from extra_cols.
score_models_on_test <- function(models, predict_fn, X_test, Y_test,
                                  mu_field, sd_field,
                                  coverage_levels = c(0.50, 0.80, 0.90, 0.95),
                                  extra_cols = NULL) {

  do.call(rbind, lapply(names(models), function(k) {

    model <- models[[k]]
    pred  <- predict_fn(model, X_test)

    mu    <- pred[[mu_field]]
    sd_   <- pred[[sd_field]]
    error <- Y_test - mu
    z     <- error / sd_

    row <- data.frame(
      Kernel = k,
      RMSE   = sqrt(mean(error^2)),
      Mean_Z = mean(z),
      SD_Z   = sd(z)
    )

    for (lev in coverage_levels) {
      col_name <- paste0("Coverage_", round(lev * 100))
      row[[col_name]] <- coverage(Y_test, mu, sd_, lev)
    }

    if (!is.null(extra_cols)) {
      extra <- extra_cols(model)
      for (nm in names(extra)) row[[nm]] <- extra[[nm]]
    }

    row
  }))
}


#' Time a set of zero/one-argument calls via microbenchmark (falls back to
#' system.time if the package isn't installed)
#'
#' @param call_list named list of zero-argument closures, e.g.
#'                  list(Model_A = function() predict_A(X)).
#' @param times     repetitions per call.
#' @return data.frame(Model, min, lq, median, mean, uq, max, neval) -- all
#'         times in milliseconds.
time_calls <- function(call_list, times = 5) {
  if (length(call_list) == 0) return(NULL)
  if (requireNamespace("microbenchmark", quietly = TRUE)) {
    bench_exprs <- lapply(call_list, function(f) bquote(.(f)()))
    mb <- microbenchmark::microbenchmark(list = bench_exprs, times = times, unit = "ms")
    s <- summary(mb, unit = "ms")
    data.frame(Model = names(call_list), min = s$min, lq = s$lq, median = s$median,
               mean = s$mean, uq = s$uq, max = s$max, neval = s$neval)
  } else {
    do.call(rbind, lapply(names(call_list), function(nm) {
      elapsed_ms <- replicate(times, system.time(call_list[[nm]]())[3]) * 1000
      data.frame(Model = nm, min = min(elapsed_ms), lq = quantile(elapsed_ms, 0.25),
                 median = median(elapsed_ms), mean = mean(elapsed_ms),
                 uq = quantile(elapsed_ms, 0.75), max = max(elapsed_ms), neval = times)
    }))
  }
}

#' Run the full comparison: validation metrics + arbitrage KPIs + timing,
#' all in ONE table (one row per model)
#'
#' @param model_specs named list; each entry a list with:
#'   predict_fn  function(X) -> list(mean=, sd=) [required] -- used for
#'               metrics, violation KPIs, and predict-time benchmarking.
#'   fit_fn      function() -> refits the model from scratch [optional] --
#'               used for fit-time benchmarking. Omit to skip.
#'   projection_fn function() -> data.frame with a Price column (e.g. a call
#'               to resolve_all_arbitrages_continuous_MF()/_cokriging())
#'               [optional] -- grid-based, timed separately since it's not a
#'               per-point predict call. Omit to skip.
#'   skip_metrics logical [optional, default FALSE]. TRUE for a ground-truth/
#'               reference model (e.g. high fidelity itself) -- RMSE/
#'               Coverage_90 are meaningless comparing a series to itself,
#'               so they're reported as NA while arbitrage KPIs and timing
#'               still compute normally.
#' @param X_test  data.frame(K, T) -- validation set (also used for the
#'                predict-time benchmark unless X_bench is given). Needs a
#'                grid structure (repeated K or T values) for the arbitrage
#'                KPIs to be meaningful -- see build_hf_check_grid().
#' @param y_true  numeric vector, reference prices at X_test (e.g. from
#'                evaluate_high_fidelity_points()).
#' @param S0,r    spot price, risk-free rate.
#' @param X_bench data.frame(K, T), smaller point set for predict-time
#'                timing. Default: a 20-point random subsample of X_test.
#' @param times_predict,times_fit repetitions per timing
#'                category.
#' @param data_cost_ms time meauser about how much time I need to calculate
#'                high and low fidelity points 
#' @return data.frame, one row per model: RMSE, Coverage_90,
#'   Any_Arbitrage_Rate, Average_Violations_per_Point, N_points_checked,
#'   Predict_ms, Fit_ms, Total_ms.
run_performance_suite <- function(model_specs, X_test, y_true, S0, r,
                                   X_bench = NULL,
                                   times_predict = 10, times_fit = 2, data_cost_ms ) {

  if (is.null(X_bench)) {
    n_b <- min(20, nrow(X_test))
    X_bench <- X_test[sample(seq_len(nrow(X_test)), n_b), ]
  }

  nm <- names(model_specs)

  rows <- lapply(nm, function(m) {
    spec <- model_specs[[m]]
    pred <- spec$predict_fn(X_test)
    pred_mean <- if (is.list(pred)) pred$mean else pred
    pred_sd   <- if (is.list(pred)) pred$sd else NULL

    met <- if (isTRUE(spec$skip_metrics)) {
      c(RMSE = NA, Coverage_90 = NA)
    } else {
      compute_metrics(pred_mean, y_true, pred_sd)
    }

    viol <- check_all_arbitrages(X_test, pred_mean, S0, r)

    predict_ms <- time_calls(list(x = function() spec$predict_fn(X_bench)), times = times_predict)$median
    fit_ms <- if (!is.null(spec$fit_fn)) {
      time_calls(list(x = spec$fit_fn), times = times_fit)$median
    } else NA

    data.frame(
      Model = m,
      as.data.frame(t(met)),
      Aver_Violations_per_Point = viol$Average_Violations_per_Point,
      Any_Arbitrage_Rate = viol$Any_Arbitrage_Rate,
      N_points_checked = viol$N_points,
      Predict_ms = predict_ms,
      Fit_ms = fit_ms + data_cost_ms,
      Total_ms =  if(is.na(fit_ms)) predict_ms  else predict_ms + fit_ms +  data_cost_ms,
      check.names = FALSE
    )
  })

  do.call(rbind, rows)
}
