# ==============================================================================
# 11_evaluate_constrained.R -- Arbitrage checks and high-fidelity evaluation
# ==============================================================================


#' Check all no-arbitrage conditions on a set of option prices
#'
#' Returns raw violation counts, category-specific percentages, and aggregate
#' KPIs. Percentages use the number of observations actually checked.
#'
#' @param X_test data.frame(K, T)
#' @param mu_H   numeric vector of option prices at X_test
#' @param S0     spot price
#' @param r      risk-free rate
#' @return named list of counts, percentages, KPIs, and checked observations
#' KPI interpretation:
#' - *_pct measures the proportion of checked observations violating
#'   each specific no-arbitrage condition. Values range from 0 to 1,
#'   with lower values indicating better arbitrage consistency.
#'
#' - Any_Arbitrage_Rate measures the proportion of option-price points
#'   involved in at least one arbitrage violation. Values range from 0
#'   to 1; 0 indicates no affected points, while 1 indicates that all
#'   points are involved in at least one violation.
#'
#' - Average_Violations_per_Point measures the average number of
#'   detected arbitrage violations per option-price point. It is not
#'   bounded by 1, since a single point may be involved in multiple
#'   violations across different no-arbitrage conditions.
#'
#' Lower values indicate better no-arbitrage consistency for all KPIs.
check_all_arbitrages <- function(X_test, mu_H, S0, r = 0.04) {
  df <- data.frame(K = X_test$K, T = X_test$T, Price = mu_H)
  N <- nrow(df)
  counts <- list(
    Negative_Prices = 0,
    Intrinsic_Value_Violations = 0,
    Vertical_Arbitrage_Monotonicity_K = 0,
    Butterfly_Arbitrage_Convexity_K = 0,
    Calendar_Arbitrage_Monotonicity_T = 0
  )

  intrinsic <- pmax(S0 - df$K * exp(-r * df$T), 0)
  negative_idx <- which(df$Price < 0)
  intrinsic_idx <- which(df$Price < intrinsic - 1e-5)

  counts$Negative_Prices <- length(negative_idx)
  counts$Intrinsic_Value_Violations <- length(intrinsic_idx)

  n_mono_k <- 0
  n_conv_k <- 0
  n_cal_t <- 0

  # Indices of points involved in arbitrage violations
  mono_k_idx <- c()
  conv_k_idx <- c()
  cal_t_idx <- c()

  unique_T <- unique(df$T)
  for (t in unique_T) {
    sub_idx <- which(df$T == t)
    sub_df <- df[sub_idx, ]
    ord_k <- order(sub_df$K)
    k_vals <- sub_df$K[ord_k]
    p_k <- sub_df$Price[ord_k]
    idx_k <- sub_idx[ord_k]

    if (length(p_k) < 3) next

    dK <- diff(k_vals)
    dC <- diff(p_k)
    violations <- which((dC / dK) > 1e-5)

    counts$Vertical_Arbitrage_Monotonicity_K <-
      counts$Vertical_Arbitrage_Monotonicity_K + length(violations)
    n_mono_k <- n_mono_k + length(dK)

    if (length(violations) > 0) {
      mono_k_idx <- c(mono_k_idx, idx_k[violations],
                      idx_k[violations + 1])
    }

    for (i in 2:(length(p_k) - 1)) {
      h1 <- k_vals[i] - k_vals[i - 1]
      h2 <- k_vals[i + 1] - k_vals[i]
      chord <- ((h2 * p_k[i - 1]) + (h1 * p_k[i + 1])) / (h1 + h2)

      if (p_k[i] > chord + 1e-5) {
        counts$Butterfly_Arbitrage_Convexity_K <-
          counts$Butterfly_Arbitrage_Convexity_K + 1
        conv_k_idx <- c(conv_k_idx, idx_k[i - 1], idx_k[i], idx_k[i + 1])
      }

      n_conv_k <- n_conv_k + 1
    }
  }

  unique_K <- unique(df$K)
  for (k in unique_K) {
    sub_idx <- which(df$K == k)
    sub_df <- df[sub_idx, ]
    ord_t <- order(sub_df$T)
    t_vals <- sub_df$T[ord_t]
    p_t <- sub_df$Price[ord_t]
    idx_t <- sub_idx[ord_t]

    if (length(p_t) < 2) next

    dT <- diff(t_vals)
    dC_t <- diff(p_t)
    violations <- which((dC_t / dT) < -1e-5)

    counts$Calendar_Arbitrage_Monotonicity_T <-
      counts$Calendar_Arbitrage_Monotonicity_T + length(violations)
    n_cal_t <- n_cal_t + length(dT)

    if (length(violations) > 0) {
      cal_t_idx <- c(cal_t_idx, idx_t[violations],
                     idx_t[violations + 1])
    }
  }

  pct <- list(
    Negative_Prices_pct = round(counts$Negative_Prices / N, 3),
    Intrinsic_Value_pct = round(counts$Intrinsic_Value_Violations / N, 3),
    Monotonicity_K_pct =
      if (n_mono_k > 0) round(counts$Vertical_Arbitrage_Monotonicity_K / n_mono_k, 3) else NA,
    Convexity_K_pct =
      if (n_conv_k > 0) round(counts$Butterfly_Arbitrage_Convexity_K / n_conv_k, 3) else NA,
    Monotonicity_T_pct =
      if (n_cal_t > 0) round(counts$Calendar_Arbitrage_Monotonicity_T / n_cal_t, 3) else NA
  )

  # Aggregate KPIs
  all_violation_idx <- unique(c(
    negative_idx, intrinsic_idx, mono_k_idx, conv_k_idx, cal_t_idx
  ))

  total_violations <- sum(unlist(counts))

  kpi <- list(
    Any_Arbitrage_Rate = round(length(all_violation_idx) / N, 3),
    Average_Violations_per_Point = round(total_violations / N, 3)
  )

  n_checked <- list(
    N_points = N,
    N_mono_K_pairs = n_mono_k,
    N_conv_K_triples = n_conv_k,
    N_cal_T_pairs = n_cal_t
  )

  c(counts, pct, kpi, n_checked)
}

#' Build a violations table (percentages) across several models at once
#'
#' @param prediction_list named list of numeric price vectors, each aligned
#'                with its own X_test (pass a matching list if X_test differs
#'                per model, e.g. a smaller grid for high fidelity).
#' @param X_test data.frame(K, T), OR a named list of data.frames matching
#'                prediction_list (use this when sample sizes differ, e.g.
#'                comparing a 2500-point GP grid against a smaller
#'                high-fidelity grid -- percentages are still comparable
#'                because they're normalized per category; see N_points in
#'                the output to see each model's actual sample size).
#' @param S0,r   spot price, risk-free rate.
#' @param pct_only logical. If TRUE (default), only the "_pct" columns and
#'                N_points are returned (cleaner for side-by-side comparison
#'                across different sample sizes). If FALSE, raw counts too.
#' @return data.frame, one row per model.
build_arbitrage_report <- function(prediction_list, X_test, S0, r = 0.04, pct_only = TRUE) {
  nm <- names(prediction_list)
  X_list <- if (is.data.frame(X_test)) setNames(replicate(length(nm), X_test, simplify = FALSE), nm) else X_test

  rows <- lapply(nm, function(m) {
    res <- check_all_arbitrages(X_list[[m]], prediction_list[[m]], S0, r)
     if (pct_only) {
      keep <- c(
        grep("_pct$", names(res), value = TRUE),
        "Any_Arbitrage_Rate",
        "Average_Violations_per_Point",
        "N_points")
      res <- res[keep]
    }
    data.frame(Model = m, as.data.frame(res), check.names = FALSE)
  })

  do.call(rbind, rows)
}

#' Evaluate arbitrage on high-fidelity (raw Heston MC) prices for given points
#'
#' Expensive: each point is its own independent Monte Carlo run (no
#' surrogate/smoothing), so keep X_test small (e.g. a coarse grid of ~50-100
#' points) rather than the full prediction grid. Monotonicity/convexity/
#' calendar checks additionally NEED a grid structure (repeated K or T
#' values) to be meaningful at all -- a purely random point set will show
#' those categories as NA (nothing to check pairwise). Use
#' build_hf_check_grid() below to build an appropriately small grid.
#'
#' @param X_test data.frame(K, T)
#' @param S0, r, v0, kappa, theta, xi, rho  calibrated Heston parameters.
#' @param n.sim, n.steps  Monte Carlo settings.
#' @return list(prices = numeric vector, violations = check_all_arbitrages() output)
evaluate_high_fidelity_points <- function(X_test, S0, r,
                                           v0, kappa, theta, xi, rho,
                                           n.sim = 60000, n.steps = 100,
                                           option_type = "Call") {
  prices <- sapply(1:nrow(X_test), function(i) {
    Heston.MC(S = S0, K = X_test$K[i], T = X_test$T[i], r = r,
              v0 = v0, kappa = kappa, theta = theta,
              xi = xi, rho = rho,
              n.sim = n.sim, n.steps = n.steps, type = option_type)$option_price
  })
  list(prices = prices, violations = check_all_arbitrages(X_test, prices, S0, r))
}

#' Build a small (K, T) grid sized for high-fidelity evaluation
#'
#' Deliberately coarse (default 8x8 = 64 points) since each point costs a
#' full Monte Carlo run. Grid (not random scatter) is required so the
#' monotonicity/convexity/calendar checks in check_all_arbitrages() have
#' repeated K/T values to compare against.
#'
#' @param S0 spot price.
#' @param K_perc_min,K_perc_max,T_min,T_max strike/maturity range.
#' @param Nk,Nt grid resolution per dimension. Default 8x8.
#' @return data.frame(K, T)
build_hf_check_grid <- function(S0, K_perc_min = 0.9, K_perc_max = 1.1,
                                 T_min = 0.05, T_max = 1, Nk = 8, Nt = 8) {
  expand.grid(
    K = seq(K_perc_min * S0, K_perc_max * S0, length.out = Nk),
    T = seq(T_min, T_max, length.out = Nt)
  )
}
