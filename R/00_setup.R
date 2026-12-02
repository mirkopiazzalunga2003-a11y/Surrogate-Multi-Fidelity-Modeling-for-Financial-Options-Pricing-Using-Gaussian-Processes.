# ==============================================================================
# 00_setup.R -- Package dependencies
# ==============================================================================

library(quantmod)     # market data download (getSymbols, Cl, ...)
library(lhs)           # maximinLHS() for the low-fidelity design
library(cluster)       # pam() k-medoids, used to nest the high-fidelity design
library(DiceKriging)   # km(), predict.km() for the co-kriging model
library(plotly)        # optional interactive plotting (not required by the core pipeline)
library(reshape2)      # optional data reshaping (not required by the core pipeline)
library(osqp)          # QP solver -- reserved for the constrained/monotone extension
library(Matrix)        # sparse matrix support -- reserved for the constrained extension
library(dplyr)         # data wrangling
library(ggplot2)        # required by PlotHestonPaths()
library(fields)         # interp.surface() used by the projection modules (09, 11)
library(microbenchmark) # timing, used by 10_performance_metrics.R
