# Multi-Fidelity Gaussian Process Surrogates for Option Pricing

Authors: Mirko Piazzalunga, Tommaso Moretti

## Overview

Pricing a European option under the Heston stochastic-volatility model requires a Monte Carlo simulation. A fine time discretization gives accurate prices but is slow, which makes it hard to use in calibration or risk analysis. A coarse discretization is fast but less accurate.

This project builds a **surrogate model** of the Heston Monte Carlo price, as a function of strike and maturity, using **multi-fidelity Gaussian Processes**. The surrogate combines:

- many cheap simulations on a coarse time grid (low fidelity)
- a few expensive simulations on a fine time grid (high fidelity)

The result is a fast model that approximates high-fidelity prices at a fraction of the cost, and that also provides an estimate of its own uncertainty.

## What was done

1. **Calibration.** The five Heston parameters were estimated by maximum likelihood on historical AAPL data.
2. **Low- and high-fidelity simulator.** The Heston Monte Carlo was run at two discretization levels. Training points come from a nested maximin design, so the high-fidelity points are a subset of the low-fidelity ones.
3. **Two multi-fidelity models were compared.**
   - *Co-kriging* (Kennedy and O'Hagan): two separate fidelity levels linked by an autoregressive model.
   - *Continuous multi-fidelity GP*: a single GP in which fidelity is a continuous parameter `t = 1 / n.steps`. The discretization error vanishes as `t` goes to 0, at a rate controlled by an exponent `alpha`.
4. **Estimating alpha.** The exponent was estimated from a numerical convergence experiment on the simulator, with and without Common Random Numbers, and compared with the maximum-likelihood estimate obtained inside the GP.
5. **No-arbitrage constraints.** Price surfaces should be positive, decreasing and convex in the strike, but neither Monte Carlo nor the surrogates guarantee this. Two strategies were added on top of both models:
   - *soft constraints*: virtual observations of derivatives and function values, with fixed or optimized targets
   - *projection*: the GP prediction is projected onto the set of arbitrage-free surfaces with quadratic programming, weighted by the marginal variances or by the full predictive covariance
6. **Evaluation.** All models were tested on repeated experiments with independent training designs and test sets, measuring accuracy (RMSE), reliability of the uncertainty (90% coverage), fitting and prediction time, and the frequency of arbitrage violations.
7. **Budget sensitivity.** The number of low- and high-fidelity points was varied, and a Pareto frontier together with a combined accuracy-cost score was used to find the best trade-off between simulation budget and pricing quality.

## Main findings

- Multi-fidelity surrogates approximate high-fidelity prices at a small fraction of the cost of direct simulation.
- Unconstrained co-kriging gives the best overall balance of accuracy, calibration and speed.
- The continuous model can be slightly more accurate, but it is much slower to fit and sensitive to the value of `alpha`, which is weakly identifiable with only two fidelity levels.
- Projection removes arbitrage violations and can improve accuracy, but it discards the predictive uncertainty. Soft constraints keep the uncertainty but were less stable across replications.

## Code structure

All the code is in the `R/` folder. Each file only defines functions, and `main.R` sources them and runs the full pipeline.

```
R/
├── 00_setup.R
├── 01_data_prep.R
├── 02_heston_model.R
├── 03_calibration.R
├── 04_design_of_experiments.R
├── 05_multifidelity_cokriging.R
├── 06_multifidelity_continuous.R
├── 07_constrained_continuous_mf.R
├── 07.1_theoretical_alpha.R
├── 08_cokriging_constrained_projection.R
├── 09_continuous_constrained_projection.R
├── 10_performance_metrics.R
├── 11_evaluate_constrained.R
├── 13_replicated_experiment.R
└── 14_NH_NL_sensitive_analysis.R
main.R
```

**Data and simulator**

- `00_setup.R` loads the required libraries.
- `01_data_prep.R` downloads the market data and prepares the inputs for calibration (returns and a proxy for the variance).
- `02_heston_model.R` contains the Heston Monte Carlo simulator and a function to plot simulated paths. The discretization level of the simulator is what defines low and high fidelity.
- `03_calibration.R` contains the likelihood used to estimate the Heston parameters.

**Experimental design**

- `04_design_of_experiments.R` builds the nested maximin design and generates the low- and high-fidelity responses.

**Multi-fidelity models**

- `05_multifidelity_cokriging.R` fits and predicts with the two-level co-kriging model.
- `06_multifidelity_continuous.R` fits and predicts with the continuous multi-fidelity GP.
- `07.1_theoretical_alpha.R` estimates `alpha` from the numerical convergence of the simulator.

**No-arbitrage constraints**

- `07_constrained_continuous_mf.R` implements the soft-constraint version of the continuous model, using virtual derivative and positivity observations.
- `08_cokriging_constrained_projection.R` projects the co-kriging predictions onto the arbitrage-free set.
- `09_continuous_constrained_projection.R` does the same for the continuous model.

**Evaluation**

- `10_performance_metrics.R` computes RMSE, 90% coverage and the arbitrage-violation indicators.
- `11_evaluate_constrained.R` evaluates and compares the constrained models.
- `13_replicated_experiment.R` repeats the whole comparison over independent designs and test sets, and records fitting and prediction times.
- `14_NH_NL_sensitive_analysis.R` studies the effect of the number of low- and high-fidelity points, with the accuracy-cost score and the Pareto frontier.
