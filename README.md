# MS-RankLRV

**Multiscale Distributional Change-Point Detection in Dependent Infinite-Variance Time Series via Local Rank-Cosine Projections**

This repository contains the C++ (`Rcpp`) implementation, unit tests, Monte Carlo benchmark scripts, and real-data reproduction pipeline for **Two-Stage `MS-RankLRV`**.

## Method Overview

`MS-RankLRV` detects and localizes multiple marginal distribution shifts (location, dispersion, skewness, and higher-order shape changes) in serially dependent time series without requiring finite moments on the raw observations:
- **Local Rank-Cosine Contrasts:** Maps observations inside each deterministic seeded interval to bounded within-interval mid-ranks and projects them onto an orthonormal cosine basis $\varphi_r(u) = \sqrt{2}\cos(\pi r u)$ ($r = 1, \dots, d_N$).
- **Gap-Separated Flat-Top LRV Calibration:** Calibrates each mode with a local block-pooled trapezoidal flat-top gap-separated difference LRV estimator to handle conditional heteroskedasticity and persistent GARCH bursts without variance inflation.
- **Two-Stage NOT Isolation:** Pass 1 controls family-wise error rate (FWER) under $H_0$. When Pass 1 detects at least one break, Pass 2 refines residual sub-segments using flanking Bartlett gap LRV denominators.

## Repository Structure

```text
ms-rank-lrv/
├── src/
│   └── ms_rank_lrv.cpp                 # Fast Rcpp core (seeded grid, local ranks, FlatTop-GapLRV, NOT)
├── R/
│   ├── 00_dgp_generators.R             # Piecewise AR(p)-GARCH(1,1) and pure dependence-switch DGPs
│   └── 01_ms_rank_lrv_wrapper.R        # Two-stage ms_rank_lrv() R interface
├── tests/
│   └── testthat/
│       └── test-core.R                 # Unit tests (Rcpp vs pure-R, invariance, covering, Lyapunov, two-stage)
├── scripts/
│   ├── 02_benchmark_H0_and_S5.R        # Table 1: H0 FWER (GARCH/AR-GARCH) and Scenario 5 (dependence switch)
│   ├── 03_benchmark_H1_and_ablation.R  # Baseline H1 competitor suite (S2b, S2c, S3)
│   ├── 04_finalize_H1_and_ablation.R   # Table 2 and Table 3: Two-stage H1 results and d_N ablation
│   └── 05_real_data_eth.R              # Section 6 and Figure 1: ETH-USD (2018-2025) analysis and Hill diagnostics
├── data/
│   └── eth_usd_2018_2025.csv           # Cached daily ETH-USD closing prices (2018-01-01 to 2025-12-31)
└── results/
    ├── table_H0_final.csv              # Reproducible Table 1 summary
    ├── table_H1_final.csv              # Reproducible Table 2 summary
    ├── table_ablation_final.csv        # Reproducible Table 3 summary
    └── fig_eth_real_data.pdf           # Reproducible Figure 1
```

## Prerequisites

- **R** ($\ge 4.3$) with a working C++ toolchain (Rtools on Windows, Xcode CLT on macOS, or `g++` on Linux).
- Required packages for core execution and unit tests:

```r
install.packages(c("Rcpp", "testthat"))
```

- Additional CRAN packages required only for competitor benchmarks and financial data retrieval:

```r
install.packages(c("CptNonPar", "SNSeg", "npwbs", "parallel", "quantmod"))
```

## Quick Start and Unit Tests

```r
Rcpp::sourceCpp("src/ms_rank_lrv.cpp")
source("R/00_dgp_generators.R")
source("R/01_ms_rank_lrv_wrapper.R")

# Run unit tests
testthat::test_file("tests/testthat/test-core.R")

# Example usage on a heavy-tailed GARCH(1,1) series with a pure scale break
r1 <- list(mu = 0, ar = numeric(0), omega = 0.1, alpha = 0.08, beta = 0.45,
           innov_fn = make_innov_fn("t", df = 1.5))
r2 <- list(mu = 0, ar = numeric(0), omega = 2.5, alpha = 0.08, beta = 0.45,
           innov_fn = make_innov_fn("t", df = 1.5))
sim <- generate_piecewise_argarch(2000L, cp = c(700L, 1400L), regimes = list(r1, r2, r1), seed = 42L)
fit <- ms_rank_lrv(sim$x, d_N = 4L, n_min = 320L, n_min2 = 240L, alpha = 0.05)
print(fit$cp)
print(fit$dominant_mode)
```

## Reproducing Paper Tables and Figures

1. **Table 1 ($H_0$ Calibration and Scenario 5):**

```r
source("scripts/02_benchmark_H0_and_S5.R")
```

2. **Tables 2 and 3 (Scenarios 2a, 2b, 2c, 3 and $d_N$ Ablation):**

```r
source("scripts/03_benchmark_H1_and_ablation.R")
source("scripts/04_finalize_H1_and_ablation.R")
```

3. **Real Data Analysis and Figure 1 (`ETH-USD` 2018-2025):**

```r
source("scripts/05_real_data_eth.R")
```

*(Uses the cached file `data/eth_usd_2018_2025.csv` if present, or downloads directly from Yahoo Finance via `quantmod`.)*

## License

