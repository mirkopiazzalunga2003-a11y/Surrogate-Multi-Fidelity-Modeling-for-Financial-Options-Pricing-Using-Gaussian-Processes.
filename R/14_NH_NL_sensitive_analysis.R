# ==============================================================================
# 14_NH_NL_sensitive_analysis.R -- Computational efficiency vs. accuracy
# sensitivity study over the design sizes (N_L, N_H)
# ==============================================================================
#
# Standalone script: not sourced by main.R. Run it AFTER main.R (or at least
# after sourcing R/00-R/11 and R/13_replicated_experiment.R), since it reuses
# `model_registry`/`coverage()` from 13 and the calibrated Heston parameters
# / domain settings (S0, risk_free_rate, v0_final, kappa_est, ... K_perc_min,
# K_perc_max, T_min, T_max) that main.R sets up.
#
# Answers: how much does prediction accuracy (RMSE, coverage, arbitrage KPIs)
# improve as the low/high-fidelity design grows, and at what fitting/
# prediction time cost? build_kpi()/find_pareto_frontier()/
# plot_pareto_frontier() turn run_experiment()'s output into a single
# accuracy-vs-cost trade-off view.
# ==============================================================================

#' Build a random high-fidelity test set (LHS points + Heston MC ground truth)
#'
#' @param S0,r,v0,kappa,theta,xi,rho  Heston parameters.
#' @param K_perc_min,K_perc_max,T_min,T_max domain.
#' @param n_test_grid integer, number of test points (maximin LHS, not a grid
#'               despite the name -- fine for RMSE/coverage, NOT sufficient
#'               for the arbitrage KPIs in check_all_arbitrages(), which need
#'               repeated K/T values; see build_hf_check_grid() for that).
#' @param h.nsteps,n.sim Monte Carlo settings for the ground truth.
#' @param option_type character. "Call" or "Put".
#' @param seed    optional RNG seed.
#' @return list(X_test = data.frame(K, T), y_true = numeric vector).
generate_hf_test_set <- function(
    S0, r, v0, kappa, theta, xi, rho,
    K_perc_min, K_perc_max,
    T_min, T_max,
    n_test_grid,
    h.nsteps, n.sim,
    option_type = "Call",
    seed = NULL
) {
  
  if (!is.null(seed)) set.seed(seed)
  
  K_min <- ceiling(S0 * K_perc_min)
  K_max <- floor(S0 * K_perc_max)
  K_levels <- K_min:K_max
  
  X_norm <- maximinLHS(n = n_test_grid, k = 2)
  
  K_idx <- floor(X_norm[, 1] * length(K_levels)) + 1
  K_idx[K_idx > length(K_levels)] <- length(K_levels)
  
  X_test <- data.frame(
    K = K_levels[K_idx],
    T = T_min + X_norm[, 2] * (T_max - T_min)
  )
  
  y_true <- sapply(seq_len(nrow(X_test)), function(i)
    Heston.MC(
      S     = S0,
      K     = X_test$K[i],
      T     = X_test$T[i],
      r     = r,
      v0    = v0,
      kappa = kappa,
      theta = theta,
      xi    = xi,
      rho   = rho,
      n.sim = n.sim,
      n.steps = h.nsteps,
      type  = option_type
    )$option_price
  )
  
  list(X_test = X_test, y_true = y_true)
}

# ------------------------------------------------------------------------------
# Prediction-time benchmark
# ------------------------------------------------------------------------------

#' Median wall-clock time (ms) of repeated predict_fn(X_test) calls
#'
#' Uses microbenchmark if available, falls back to system.time() otherwise.
#'
#' @param predict_fn function(X) -> predictions, the call to time.
#' @param X_test     data.frame(K, T), passed to predict_fn on every rep.
#' @param times      integer, number of repetitions.
#' @return numeric scalar, median time in milliseconds.
time_prediction <- function(predict_fn, X_test, times = 20) {
  
  f <- function() predict_fn(X_test)
  
  if (requireNamespace("microbenchmark", quietly = TRUE)) {
    
    mb <- microbenchmark::microbenchmark(
      f(),
      times = times,
      unit = "ms"
    )
    
    as.numeric(median(summary(mb, unit = "ms")$median))
    
  } else {
    
    times_ms <- replicate(
      times,
      system.time(f())[3] * 1000
    )
    
    median(times_ms)
  }
}

# ------------------------------------------------------------------------------
# Main experiment
# ------------------------------------------------------------------------------

#' Sensitivity of RMSE / coverage / arbitrage / timing to (N_L, N_H)
#'
#' For every (N_L, N_H) combination in the grid (N_L_grid x N_H_grid,
#' restricted to N_H < N_L): repeats a full design-fit-evaluate cycle
#' n_design_repeats times (fresh generate_maximin_nested_design() draw and
#' model fit each time), evaluating each fit on n_test_repeats independent
#' high-fidelity test sets (RMSE, coverage, arbitrage KPIs, timing). Reuses
#' `model_registry` from 13_replicated_experiment.R (must be sourced first)
#' to build the model for `model_key`.
#'
#' @param model_key  character, a key into model_registry (13_replicated_experiment.R).
#' @param N_L_grid,N_H_grid numeric vectors, the (N_L, N_H) values to sweep.
#' @param n_design_repeats,n_test_repeats,n_test_grid integers, replication counts.
#' @param S0,r,v0,kappa,theta,xi,rho  Heston parameters (fixed across repeats).
#' @param l.nsteps,h.nsteps,n.sim,option_type  Monte Carlo settings.
#' @param K_perc_min,K_perc_max,T_min,T_max    domain.
#' @param coverage_level numeric, e.g. 0.90 for Coverage_90.
#' @param proj_Nk,proj_Nt grid resolution for any *_proj_* model in model_registry.
#' @param times_predict  integer, repetitions per predict-time measurement.
#' @param seed     optional RNG seed (applied once, at the start).
#' @param verbose  print progress per (N_L, N_H) x design repeat.
#' @return list with:
#'   \item{long}{data.frame, one row per (N_L, N_H, design_rep, test_rep)}
#'   \item{summary}{data.frame, one row per (N_L, N_H): `<metric>_mean`/`_sd`}
#'   \item{grid}{the (N_L, N_H) combinations actually run}
run_experiment <- function(
    model_key,
    N_L_grid,
    N_H_grid,
    n_design_repeats = 5,
    n_test_repeats = 3,
    n_test_grid = 6,
    S0, r, v0, kappa, theta, xi, rho,
    l.nsteps, h.nsteps, n.sim,
    option_type = "Call",
    K_perc_min, K_perc_max,
    T_min, T_max,
    coverage_level = 0.90,
    proj_Nk = 25,
    proj_Nt = 25,
    times_predict = 20,
    seed = NULL,
    verbose = TRUE
) {
  
  # Checks
  if (!model_key %in% names(model_registry)) {
    stop(
      "Unknown model: ", model_key,
      ". Available models: ",
      paste(names(model_registry), collapse = ", ")
    )
  }
  
  grid <- expand.grid(
    N_L = N_L_grid,
    N_H = N_H_grid
  )
  
  # Required condition: N_H < N_L
  grid <- grid[grid$N_H < grid$N_L, , drop = FALSE]
  
  if (nrow(grid) == 0) {
    stop("No valid (N_L, N_H) combinations satisfy N_H < N_L.")
  }
  
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  ctx <- list(
    S0 = S0,
    r = r,
    v0 = v0,
    kappa = kappa,
    theta = theta,
    xi = xi,
    rho = rho,
    l.nsteps = l.nsteps,
    h.nsteps = h.nsteps,
    n.sim = n.sim,
    option_type = option_type,
    K_perc_min = K_perc_min,
    K_perc_max = K_perc_max,
    T_min = T_min,
    T_max = T_max,
    proj_Nk = proj_Nk,
    proj_Nt = proj_Nt
  )
  
  results <- list()
  counter <- 0

  # Prepare test datasets
  test_sets <- vector("list", n_test_repeats)

  for (i in seq_len(n_test_repeats)) {
    
    test_sets[[i]] <- generate_hf_test_set(
      S0 = S0,
      r = r,
      v0 = v0,
      kappa = kappa,
      theta = theta,
      xi = xi,
      rho = rho,
      K_perc_min = K_perc_min,
      K_perc_max = K_perc_max,
      T_min = T_min,
      T_max = T_max,
      n_test_grid = n_test_grid,
      h.nsteps = h.nsteps,
      n.sim = n.sim,
      option_type = "Call",
      seed = seed
    )
  }
  # Loop over N_L / N_H grid
  for (g in seq_len(nrow(grid))) {
    
    N_L <- grid$N_L[g]
    N_H <- grid$N_H[g]
    
    if (verbose) {
      cat(
        sprintf(
          "\n[%d/%d] N_L = %d | N_H = %d\n",
          g, nrow(grid), N_L, N_H
        )
      )
    }
    
    # Repeated experimental designs
    for (d in seq_len(n_design_repeats)) {
      
      if (verbose) {
        cat(
          sprintf(
            "  Design %d/%d\n",
            d, n_design_repeats
          )
        )
      }
      
      # Generate nested design
      design <- generate_maximin_nested_design(
        S0 = S0,
        N_L = N_L,
        N_H = N_H,
        K_perc_min = K_perc_min,
        K_perc_max = K_perc_max,
        T_min = T_min,
        T_max = T_max
      )
      
      X_L_d <- design$X_L
      X_H_d <- design$X_H
      
      # Generate multifidelity responses
      resp <- compute_multifidelity_responses(
        X_L = X_L_d,
        X_H = X_H_d,
        option_type = option_type,
        h.nsteps = h.nsteps,
        l.nsteps = l.nsteps
      )
      
      y_L_d <- resp$y_L
      y_H_d <- resp$y_H
      
      # FIT MODEL + measure fitting time
      builder <- model_registry[[model_key]]
      
      fit_start <- Sys.time()
      
      predict_fn <- builder(
        X_L_d,
        y_L_d,
        X_H_d,
        y_H_d,
        ctx
      )
      
      fit_time_ms <- as.numeric(
        difftime(
          Sys.time(),
          fit_start,
          units = "secs"
        )
      ) * 1000
      
      # Test repetitions
      for (te in seq_len(n_test_repeats)) {

        X_test_te <- test_sets[[te]]$X_test
        y_true_te <- test_sets[[te]]$y_true
        
        # Prediction
        pred <- predict_fn(X_test_te)
        
        pred_mean <- if (is.list(pred)) pred$mean else pred
        pred_sd <- if (is.list(pred)) pred$sd else NULL
        
        # RMSE
        resid <- y_true_te - pred_mean
        
        rmse <- sqrt(
          mean(resid^2)
        )
        # Coverage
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

        # Prediction time
        # measured independently from RMSE, using the same X_test_te.
        
        prediction_time_ms <- time_prediction(
          predict_fn,
          X_test_te,
          times = times_predict
        )
        
        prediction_time_per_point_ms <-
          prediction_time_ms / nrow(X_test_te)
        
        # Save result
        counter <- counter + 1
        
        results[[counter]] <- data.frame(
          
          N_L = N_L,
          N_H = N_H,
          
          design_rep = d,
          test_rep = te,
          
          Model = model_key,
          
          RMSE = rmse,
          
          Coverage = cov_k,
          
          Fit_Time_ms = fit_time_ms,
          
          Prediction_Time_ms = prediction_time_ms,
          
          Prediction_Time_per_Point_ms =
            prediction_time_per_point_ms,
          
          Total_Time_ms =
            fit_time_ms + prediction_time_ms,
          
          check.names = FALSE
        )
      }
    }
  }
  
  # LONG DATAFRAME
  long_df <- do.call(
    rbind,
    results
  )
  
  names(long_df)[
    names(long_df) == "Coverage"
  ] <- paste0(
    "Coverage_",
    round(coverage_level * 100)
  )
  
  # SUMMARY BY (N_L, N_H)
  metric_cols <- setdiff(
    names(long_df),
    c(
      "N_L",
      "N_H",
      "design_rep",
      "test_rep",
      "Model"
    )
  )
  
  
  summary_df <- do.call(
    rbind,
    lapply(
      split(
        long_df,
        interaction(
          long_df$N_L,
          long_df$N_H,
          drop = TRUE
        )
      ),
      function(sub) {
        
        out <- data.frame(
          N_L = sub$N_L[1],
          N_H = sub$N_H[1],
          Model = sub$Model[1]
        )
        
        for (cn in metric_cols) {
          
          out[[paste0(cn, "_mean")]] <-
            mean(
              sub[[cn]],
              na.rm = TRUE
            )
          
          out[[paste0(cn, "_sd")]] <-
            sd(
              sub[[cn]],
              na.rm = TRUE
            )
        }
        
        out
      }
    )
  )
  
  rownames(summary_df) <- NULL
  
  # RETURN
  list(
    long = long_df,
    summary = summary_df,
    grid = grid
  )
}


#' Combine RMSE and total runtime into one scalar KPI per (N_L, N_H)
#'
#' Min-max normalizes RMSE_mean and Total_Time_ms (= Fit_Time_ms_mean +
#' Prediction_Time_ms_mean) to [0,1] and takes a weighted sum, so smaller is
#' always better regardless of the two metrics' native scales.
#'
#' @param results_df data.frame, typically run_experiment()$summary.
#' @param w_rmse,w_cost numeric weights, must sum to 1.
#' @param rmse_min,rmse_max,time_min,time_max optional fixed normalization
#'              references (default: min/max observed in results_df) -- pass
#'              these explicitly to compare KPIs computed on different runs
#'              against the same reference scale.
#' @return results_df with added Total_Time_ms, RMSE_norm, Cost_norm, KPI,
#'   Rank columns, sorted by KPI ascending; weights/references stored as attributes.
build_kpi <- function(
    results_df,
    w_rmse = 0.5,
    w_cost = 0.5,
    rmse_min = NULL, rmse_max = NULL,
    time_min = NULL, time_max = NULL
) {
  
  stopifnot(abs(w_rmse + w_cost - 1) < 1e-8)
  
  df <- results_df
  df$Total_Time_ms <- df$Fit_Time_ms_mean + df$Prediction_Time_ms_mean
  

  rmse_min <- if (is.null(rmse_min)) min(df$RMSE_mean, na.rm = TRUE) else rmse_min
  rmse_max <- if (is.null(rmse_max)) max(df$RMSE_mean, na.rm = TRUE) else rmse_max
  time_min <- if (is.null(time_min)) min(df$Total_Time_ms, na.rm = TRUE) else time_min
  time_max <- if (is.null(time_max)) max(df$Total_Time_ms, na.rm = TRUE) else time_max
  
  # Normalization
  df$RMSE_norm <- (df$RMSE_mean   - rmse_min) / (rmse_max - rmse_min)
  df$Cost_norm <- (df$Total_Time_ms - time_min) / (time_max - time_min)
  
  df$KPI  <- w_rmse * df$RMSE_norm + w_cost * df$Cost_norm
  df$Rank <- rank(df$KPI, ties.method = "min")
  
  df <- df[order(df$KPI), ]
  rownames(df) <- NULL
  
  attr(df, "weights") <- c(RMSE = w_rmse, Cost = w_cost)
  attr(df, "references") <- c(
    rmse_min = rmse_min, rmse_max = rmse_max,
    time_min = time_min, time_max = time_max
  )
  
  df
}


#' Flag Pareto-optimal rows for (RMSE, runtime) trade-off
#'
#' A row is Pareto-optimal if no other row is at least as good on both
#' metrics and strictly better on at least one (standard Pareto dominance,
#' O(n^2) pairwise check -- fine at the scale of an (N_L, N_H) sweep).
#'
#' @param df data.frame containing rmse_col and time_col.
#' @param rmse_col,time_col character, column names to compare (lower = better).
#' @return df with an added logical Pareto column.
find_pareto_frontier <- function(df, rmse_col = "RMSE_mean", time_col = "Total_Time_ms") {
  
  stopifnot(rmse_col %in% names(df), time_col %in% names(df))
  
  n <- nrow(df)
  dominated <- rep(FALSE, n)
  
  rmse <- df[[rmse_col]]
  time <- df[[time_col]]
  
  for (i in seq_len(n)) {
    if (dominated[i]) next  
    
    for (j in seq_len(n)) {
      if (i == j || dominated[j]) next
      
      # is j dominated by i)ì?
      if (rmse[j] <= rmse[i] &&
          time[j] <= time[i] &&
          (rmse[j] < rmse[i] || time[j] < time[i])) {
        dominated[i] <- TRUE
        break
      }
    }
  }
  
  df$Pareto <- !dominated
  df
}
#' Plot RMSE vs. computational time with the Pareto frontier highlighted
#'
#' Base-R scatter plot: Pareto-optimal points as filled circles connected by
#' a step frontier, dominated points as red crosses, optional +/-1 SD error
#' bars, points labeled by (N_L, N_H).
#'
#' @param pareto_df data.frame, output of find_pareto_frontier().
#' @param rmse_col,time_col character, column names to plot.
#' @param rmse_sd_col,time_sd_col character, SD column names (for error bars).
#' @param show_sd   logical, draw the SD error bars if the columns are present.
#' @param title     character, plot title.
#' @return invisibly, the Pareto-optimal subset of pareto_df (also drawn as a
#'   side effect).
plot_pareto_frontier <- function(
    pareto_df,
    rmse_col   = "RMSE_mean",
    time_col   = "Total_Time_ms",
    rmse_sd_col = "RMSE_sd",
    time_sd_col = "Total_Time_ms_sd",
    show_sd     = TRUE,
    title       = "Pareto Frontier: RMSE vs Computational Time"
) {
  
  stopifnot(
    rmse_col  %in% names(pareto_df),
    time_col  %in% names(pareto_df),
    "Pareto"  %in% names(pareto_df),
    "N_L"     %in% names(pareto_df),
    "N_H"     %in% names(pareto_df)
  )
  
  df <- pareto_df
  df$label <- paste0("(", df$N_L, ", ", df$N_H, ")")
  
  # Oderd by rmse
  pareto_pts <- df[df$Pareto == TRUE, ]
  pareto_pts <- pareto_pts[order(pareto_pts[[rmse_col]]), ]
  
  # Limits
  x_range <- range(df[[rmse_col]], na.rm = TRUE)
  y_range <- range(df[[time_col]], na.rm = TRUE)
  
  x_pad <- diff(x_range) * 0.15
  y_pad <- diff(y_range) * 0.15
  
  xlim <- c(x_range[1] - x_pad, x_range[2] + x_pad)
  ylim <- c(y_range[1] - y_pad, y_range[2] + y_pad)
  
  # plot
  plot(
    df[[rmse_col]],
    df[[time_col]],
    type = "n",
    xlim = xlim,
    ylim = ylim,
    xlab = "RMSE (mean)",
    ylab = "Computational Time (ms)",
    main = title,
    las  = 1
  )
  
  grid(col = "grey90", lty = 1)
  
  # frontier stairs
  if (nrow(pareto_pts) >= 2) {
    lines(
      pareto_pts[[rmse_col]],
      pareto_pts[[time_col]],
      type = "s",       
      col  = "#2166AC",
      lwd  = 1.8,
      lty  = 2
    )
  }
  
  # dominants points
  dom_pts <- df[df$Pareto == FALSE, ]
  if (nrow(dom_pts) > 0) {
    points(
      dom_pts[[rmse_col]],
      dom_pts[[time_col]],
      pch = 4,      
      col = "#D73027",
      cex = 1.4,
      lwd = 2
    )
  }
  
  # Pareto points 
  points(
    pareto_pts[[rmse_col]],
    pareto_pts[[time_col]],
    pch = 19,
    col = "#2166AC",
    cex = 1.6
  )
  
  # labels
  text(
    df[[rmse_col]],
    df[[time_col]],
    labels = df$label,
    pos    = 1,       
    cex    = 0.78,
    col    = ifelse(df$Pareto, "#2166AC", "#D73027")
  )
  
  text(
    x      = xlim[2] - x_pad * 0.3,
    y      = ylim[2] - y_pad * 0.3,
    labels = "otpimal",
    cex    = 0.7,
    col    = "grey40"
  )
  
  # Legenda
  legend(
    "topright",
    legend = c("Pareto frontier", "Dominated"),
    pch    = c(19, 4),
    col    = c("#2166AC", "#D73027"),
    lty    = c(2, NA),
    lwd    = c(1.8, 2),
    pt.cex = c(1.4, 1.4),
    bty    = "n",
    cex    = 0.85
  )
  
  invisible(pareto_pts)
}




