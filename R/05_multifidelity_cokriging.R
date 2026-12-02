# ==============================================================================
# 05_multifidelity_cokriging.R -- Two-level autoregressive co-kriging (Kennedy
# & O'Hagan style), fit with DiceKriging
# ==============================================================================

#' Fit a two-level autoregressive co-kriging multifidelity model
#'
#' Step 1: fits an ordinary kriging model gp_L to the low-fidelity data.
#' Step 2: predicts gp_L's mean at the high-fidelity design points and uses
#' that prediction as a *linear trend regressor* (with no intercept) for a
#' second kriging model gp_H_joint fit to the high-fidelity data, i.e. the
#' Kennedy & O'Hagan autoregressive model
#'   y_H(x) = p * y_L(x) + delta(x),
#' where `p` is estimated jointly with the GP hyperparameters via MLE
#' (`km(formula = ~ -1 + mu_L_at_H, ...)`), and delta(x) is a GP correction.
#'
#' @param X_L,X_H     data.frame(K, T). Low/high-fidelity designs (X_H should
#'                    be nested in X_L for this two-level scheme to make sense).
#' @param y_L,y_H     numeric vectors. Low/high-fidelity responses at X_L/X_H.
#' @param covtype_L   character. DiceKriging covariance kernel for gp_L.
#'                    Default "matern5_2".
#' @param covtype_H   character. DiceKriging covariance kernel for gp_H_joint.
#'                    Default "matern5_2".
#'
#' @return list with:
#'   \item{covtype_L, covtype_H}{the kernel names used, for reference}
#'   \item{gp_L}{fitted km object, low-fidelity GP}
#'   \item{gp_H_joint}{fitted km object, high-fidelity GP with the
#'         low-fidelity-trend regressor `mu_L_at_H`}
#'
#' NOTE: the autoregressive scale parameter `p` (coef(gp_H_joint)$trend) is
#' computed internally but was not previously exposed. Use
#' `coef(model$gp_H_joint)$trend` after fitting if you need it, or see
#' predict_multifidelity_CK() which re-derives it implicitly through
#' gp_H_joint's stored trend coefficients.
fit_multifidelity_CK <- function(X_L, y_L, X_H, y_H,
                                  covtype_L = "matern5_2",
                                  covtype_H = "matern5_2") {
  y_L <- as.numeric(y_L)
  y_H <- as.numeric(y_H)

  # 1. Fit the low-fidelity model
  gp_L <- km(design = X_L, response = y_L, covtype = covtype_L, nugget.estim = TRUE)

  # 2. Low-fidelity mean predicted at the high-fidelity points (the trend regressor)
  mu_L_at_H_vector <- predict(gp_L, newdata = X_H, type = "UK")$mean

  X_H_with_trend <- X_H
  X_H_with_trend$mu_L_at_H <- mu_L_at_H_vector

  # 3. Fit the joint high-fidelity model: y_H ~ p * mu_L_at_H + GP(delta)
  gp_H_joint <- km(formula = ~ -1 + mu_L_at_H,
                    design = X_H_with_trend,
                    response = y_H,
                    covtype = covtype_H,
                    nugget.estim = TRUE)

  return(list(
    covtype_L  = covtype_L,
    covtype_H  = covtype_H,
    gp_L       = gp_L,
    gp_H_joint = gp_H_joint
  ))
}

#' Predict from a fitted co-kriging multifidelity model
#'
#' @param model_multifidelity list returned by fit_multifidelity_CK().
#' @param X_test  data.frame(K, T).
#' @param cov.compute logical. If TRUE, also returns the full N x N
#'                predicted covariance matrix (cov_H). Expensive for large
#'                X_test -- leave FALSE unless you need it (e.g. for the
#'                corr=TRUE path in 11_constrained_projection_cokriging.R).
#'                Default FALSE.
#'
#' @return list with:
#'   \item{mu_H}{numeric vector, predicted high-fidelity mean}
#'   \item{sd_H}{numeric vector, predicted high-fidelity standard deviation}
#'   \item{cov_H}{matrix, only when cov.compute = TRUE}
predict_multifidelity_CK <- function(model_multifidelity,
                                      X_test,
                                      cov.compute = FALSE) {

  # 1. Low-fidelity prediction at the test points
  pred_L_test <- predict(model_multifidelity$gp_L, newdata = X_test, type = "UK")

  # 2. Trend regressor for the high-fidelity model
  new_trend_data <- data.frame(mu_L_at_H = as.numeric(pred_L_test$mean))

  X_test_with_trend <- X_test
  X_test_with_trend$mu_L_at_H <- as.numeric(pred_L_test$mean)

  # 3. High-fidelity prediction
  pred_H_test <- predict(model_multifidelity$gp_H_joint,
                          newdata = X_test_with_trend,
                          type = "UK",
                          trend.newdata = new_trend_data,
                          cov.compute = cov.compute)

  out <- list(mu_H = pred_H_test$mean, sd_H = pred_H_test$sd)
  if (cov.compute) out$cov_H <- pred_H_test$cov
  out
}
