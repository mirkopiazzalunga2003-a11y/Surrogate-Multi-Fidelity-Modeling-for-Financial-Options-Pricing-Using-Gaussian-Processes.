# ==============================================================================
# 01_data_prep.R -- Market data download and feature engineering
# ==============================================================================

#' Download market data and build the inputs the Heston calibration needs
#'
#' Downloads daily close prices for `ticker` from Yahoo Finance, computes log
#' returns, and builds a rolling realized-variance series used as a proxy for
#' the (unobserved) instantaneous variance path that the Heston MLE needs.
#'
#' @param ticker     character. Ticker symbol, e.g. "AAPL".
#' @param start_date character/Date. Start of the download window.
#' @param end_date   character/Date. End of the download window.
#'
#' @return list with:
#'   \item{prices}{xts series of close prices}
#'   \item{returns_vec}{numeric vector of daily log returns, full length}
#'   \item{ret_vec}{numeric vector of log returns, truncated to align with v_vec}
#'   \item{v_vec}{numeric vector, 20-day rolling annualized variance proxy}
#'   \item{dt}{numeric, trading time step = 1/252 (daily, annualized)}
#'   \item{S0}{numeric, last observed price (spot)}
#'   \item{bs_sigma}{numeric, full-sample annualized volatility (Black-Scholes proxy)}
#'
#' NOTE: `returns` was computed twice in the original version (redundant, not a
#' bug -- both computations are identical, so this simplifies to one call).
#' `plot(returns)` is kept as a quick sanity-check side effect when running
#' interactively; remove it if you use this function in a non-interactive job.
prepare_market_data <- function(ticker, start_date, end_date) {

  getSymbols(ticker, from = start_date, to = end_date, src = "yahoo")

  # close price
  prices <- Cl(get(ticker))

  # returns
  returns <- na.omit(diff(log(prices)))
  plot(returns)
  returns_vec <- as.numeric(returns)

  # Trading frequency (daily)
  dt <- 1 / 252

  # Proxy for Spot Variance: 20-day rolling annualized variance
  rolling_sd <- rollapply(returns, width = 20, FUN = sd, fill = NA) * sqrt(252)
  v_vec <- na.omit(as.numeric(rolling_sd^2))

  # Align the returns vector to match the length of our variance proxy
  n <- length(v_vec)
  ret_vec <- tail(returns_vec, n)

  # Last price
  S0 <- as.numeric(tail(prices, 1))

  # Calculate historical annual volatility for Black-Scholes
  bs_sigma <- sd(returns_vec) * sqrt(252)

  return(list(
    prices = prices,
    returns_vec = returns_vec,
    ret_vec = ret_vec,
    v_vec = v_vec,
    dt = dt,
    S0 = S0,
    bs_sigma = bs_sigma
  ))
}
