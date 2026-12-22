# ==============================================================================
# scripts/03_benchmark_H1_and_ablation.R
# Scenarios 2a/2b/2c (pure marginal shifts under infinite variance),
# Scenario 3 (heterogeneous spacings & GARCH regime shifts),
# and Scenario 4 (ablation: d_N = 1,2,4,6 and No-LRV)
# ==============================================================================

try(foreach::registerDoSEQ(), silent = TRUE)

Rcpp::sourceCpp("src/ms_rank_lrv.cpp")
source("R/00_dgp_generators.R")
source("R/01_ms_rank_lrv_wrapper.R")

req_pkgs <- c("CptNonPar", "SNSeg", "npwbs", "parallel")
stopifnot(all(sapply(req_pkgs, requireNamespace, quietly = TRUE)))

if (!dir.exists("results")) dir.create("results", recursive = TRUE)

# Pure skewness innovation with exact median = 0 and identical IQR to symmetric t_df
make_zero_med_skew_t <- function(df = 1.5, xi = 4.0, scale = 1.0) {
  c_norm <- 2.0 / (xi + 1.0 / xi)
  function(n) {
    u <- stats::runif(n)
    z <- abs(stats::rt(n, df = df)) * scale
    c_norm * ifelse(u < 0.5, -z / xi, z * xi)
  }
}

# Exact 1-to-1 greedy matching & Hausdorff metrics
eval_h1_metrics <- function(est, truth, N, tol = 60L) {
  M <- length(truth)
  M_hat <- length(est)
  exact_m <- as.numeric(M_hat == M)
  mae_m <- abs(M_hat - M)

  tp <- 0L
  if (M > 0L && M_hat > 0L) {
    dmat <- abs(outer(est, truth, "-"))
    used_e <- logical(M_hat)
    used_t <- logical(M)
    for (step in seq_len(min(M_hat, M))) {
      best_d <- Inf
      bi <- NA_integer_
      bj <- NA_integer_
      for (ii in seq_len(M_hat)) {
        if (used_e[ii]) next
        for (jj in seq_len(M)) {
          if (used_t[jj]) next
          if (dmat[ii, jj] < best_d) {
            best_d <- dmat[ii, jj]
            bi <- ii
            bj <- jj
          }
        }
      }
      if (is.finite(best_d) && best_d <= tol) {
        tp <- tp + 1L
        used_e[bi] <- TRUE
        used_t[bj] <- TRUE
      } else {
        break
      }
    }
  }

  det_rate <- if (M > 0L) tp / M else NA_real_
  false_pos <- M_hat - tp
  f1 <- if (M + M_hat == 0L) 1.0 else (2.0 * tp) / (M + M_hat)

  hausdorff <- if (M_hat > 0L && M > 0L) {
    dmat <- abs(outer(est, truth, "-"))
    d1 <- max(apply(dmat, 2L, min))
    d2 <- max(apply(dmat, 1L, min))
    max(d1, d2)
  } else {
    NA_real_
  }

  c(exact_m = exact_m, mae_m = mae_m, det_rate = det_rate,
    false_pos = false_pos, f1 = f1, hausdorff = hausdorff)
}

worker_eval_h1 <- function(xi, alpha_sig = 0.05) {
  cp_mojo <- tryCatch({
    r <- CptNonPar::multiscale.np.mojo(xi, G = c(160, 320), lags = 0, alpha = alpha_sig, reps = 100)
    if (is.data.frame(r$cpts) && nrow(r$cpts) > 0L) as.integer(r$cpts$cp) else integer(0)
  }, error = function(e) NA_integer_)

  cp_snq <- tryCatch({
    r <- SNSeg::SNSeg_Uni(ts = xi, paras_to_test = c(0.25, 0.5, 0.75),
                          confidence = 1 - alpha_sig, grid_size_scale = 0.10, plot_SN = FALSE)
    if (length(r$est_cp) > 0L) as.integer(r$est_cp) else integer(0)
  }, error = function(e) NA_integer_)

  cp_snmv <- tryCatch({
    r <- SNSeg::SNSeg_Uni(ts = xi, paras_to_test = c("mean", "variance"),
                          confidence = 1 - alpha_sig, grid_size_scale = 0.10, plot_SN = FALSE)
    if (length(r$est_cp) > 0L) as.integer(r$est_cp) else integer(0)
  }, error = function(e) NA_integer_)

  cp_npwbs <- tryCatch({
    r <- npwbs::detectChanges(y = xi, alpha = alpha_sig, method = "lepage", M = 1000L)
    if (length(r) > 0L) as.integer(r) else integer(0)
  }, error = function(e) NA_integer_)

  list(mojo = cp_mojo, snq = cp_snq, snmv = cp_snmv, npwbs = cp_npwbs)
}

alpha_sig <- 0.05
d_N <- 4L
R_ours <- 100L
R_comp <- 40L
chunk_size <- 10L
tol_match <- 60L

# Pre-calibrate zeta_N for N = 2000 and N = 2500
n_min_2000 <- 320L
om_fl_2000 <- min(0.05, 1.0 / log(2000))
set.seed(12345L + 2000L)
zeta_2000 <- as.numeric(stats::quantile(
  simulate_studentized_max_cpp(2000L, d_N, n_min_2000, 1000L, 2^(1/3), 0.15, 500L, om_fl_2000),
  1 - alpha_sig, names = FALSE
))

n_min_2500 <- 320L
om_fl_2500 <- min(0.05, 1.0 / log(2500))
set.seed(12345L + 2500L)
zeta_2500 <- as.numeric(stats::quantile(
  simulate_studentized_max_cpp(2500L, d_N, n_min_2500, 1000L, 2^(1/3), 0.15, 500L, om_fl_2500),
  1 - alpha_sig, names = FALSE
))
cat(sprintf("Thresholds calibrated: zeta_2000 = %.3f | zeta_2500 = %.3f\n", zeta_2000, zeta_2500))

# Define Scenarios 2a, 2b, 2c, 3
s2a_reg1 <- list(mu = 0, ar = numeric(0), omega = 0.1, alpha = 0.08, beta = 0.45,
                 innov_fn = make_innov_fn("t", df = 1.5, scale = 1.0))
s2a_reg2 <- list(mu = 0, ar = numeric(0), omega = 0.1, alpha = 0.08, beta = 0.45,
                 innov_fn = make_innov_fn("t", df = 1.5, scale = 3.5))

s2b_reg1 <- list(mu = 0, ar = numeric(0), omega = 0.1, alpha = 0.08, beta = 0.45,
                 innov_fn = make_zero_med_skew_t(df = 1.5, xi = 1.0))
s2b_reg2 <- list(mu = 0, ar = numeric(0), omega = 0.1, alpha = 0.08, beta = 0.45,
                 innov_fn = make_zero_med_skew_t(df = 1.5, xi = 4.0))

s2c_reg1 <- list(mu = 0, ar = numeric(0), omega = 0.1, alpha = 0.05, beta = 0.45,
                 innov_fn = make_innov_fn("cauchy", scale = 1.0))
s2c_reg2 <- list(mu = 3.0, ar = numeric(0), omega = 0.1, alpha = 0.05, beta = 0.45,
                 innov_fn = make_innov_fn("cauchy", scale = 1.0))

s3_reg1 <- list(mu = 0, ar = 0.5, omega = 0.1, alpha = 0.50, beta = 0.55, innov_fn = make_innov_fn("norm"))
s3_reg2 <- list(mu = 2.5, ar = 0.5, omega = 0.5, alpha = 0.50, beta = 0.55, innov_fn = make_innov_fn("norm"))
s3_reg3 <- list(mu = 0, ar = 0.5, omega = 0.1, alpha = 0.50, beta = 0.55, innov_fn = make_innov_fn("norm"))
s3_reg4 <- list(mu = 1.8, ar = 0.5, omega = 0.1, alpha = 0.50, beta = 0.55, innov_fn = make_innov_fn("norm"))

h1_scenarios <- list(
  S2a_PureScale_GARCH_t1.5 = list(
    N = 2000L, cp = c(700L, 1400L), zeta = zeta_2000, n_min = n_min_2000, om_fl = om_fl_2000,
    regimes = list(s2a_reg1, s2a_reg2, s2a_reg1)
  ),
  S2b_PureSkew_ZeroMed_t1.5 = list(
    N = 2000L, cp = c(700L, 1400L), zeta = zeta_2000, n_min = n_min_2000, om_fl = om_fl_2000,
    regimes = list(s2b_reg1, s2b_reg2, s2b_reg1)
  ),
  S2c_LocShift_GARCH_Cauchy = list(
    N = 2000L, cp = c(700L, 1400L), zeta = zeta_2000, n_min = n_min_2000, om_fl = om_fl_2000,
    regimes = list(s2c_reg1, s2c_reg2, s2c_reg1)
  ),
  S3_Hetero_AR1_GARCH_InfVar = list(
    N = 2500L, cp = c(480L, 860L, 1750L), zeta = zeta_2500, n_min = n_min_2500, om_fl = om_fl_2500,
    regimes = list(s3_reg1, s3_reg2, s3_reg3, s3_reg4)
  )
)

n_workers <- min(5L, max(1L, parallel::detectCores() - 1L))
cl <- parallel::makeCluster(n_workers)
h1_rows <- list()
row_idx <- 1L
t_start <- proc.time()[3L]

tryCatch({
  parallel::clusterExport(cl, varlist = c("worker_eval_h1", "alpha_sig"), envir = environment())
  parallel::clusterEvalQ(cl, {
    library(CptNonPar)
    library(SNSeg)
    library(npwbs)
    NULL
  })

  for (s_idx in seq_along(h1_scenarios)) {
    sname <- names(h1_scenarios)[s_idx]
    sc <- h1_scenarios[[sname]]
    cat(sprintf("\n=== [%d/%d] Running %s (N=%d, M=%d) ===\n",
                s_idx, length(h1_scenarios), sname, sc$N, length(sc$cp)))

    ours_mets <- matrix(NA_real_, nrow = R_ours, ncol = 6L)
    ours_modes <- integer(0)
    x_list <- vector("list", R_comp)

    for (i in seq_len(R_ours)) {
      sd_i <- 500000L + 10000L * s_idx + i
      sim <- generate_piecewise_argarch(sc$N, sc$cp, sc$regimes, burn_in = 1000L, seed = sd_i)
      if (i <= R_comp) x_list[[i]] <- sim$x
      fit <- ms_rank_lrv_cpp(
        x = sim$x, d_N = d_N, n_min = sc$n_min, zeta_N = sc$zeta,
        a = 2^(1/3), eps0 = 0.15, W_block = 500L, omega_floor_sq = sc$om_fl
      )
      ours_mets[i, ] <- eval_h1_metrics(fit$cp, sc$cp, sc$N, tol = tol_match)
      if (length(fit$dominant_mode) > 0L) ours_modes <- c(ours_modes, fit$dominant_mode)
    }

    chunks <- split(seq_len(R_comp), ceiling(seq_len(R_comp) / chunk_size))
    res_all <- list()
    for (ch in chunks) {
      res_ch <- parallel::parLapply(cl, x_list[ch], worker_eval_h1, alpha_sig = alpha_sig)
      res_all <- c(res_all, res_ch)
      cat(sprintf("  completed %d/%d (elapsed %.1fs)\n", max(ch), R_comp, proc.time()[3L] - t_start))
    }

    comp_names <- c("mojo", "snq", "snmv", "npwbs")
    comp_labels <- c("NP-MOJO(lag=0)", "SNSeg(Quantiles)", "SNSeg(Mean+Var)", "npwbs(Lepage)")

    # Store MS-RankLRV row
    om <- colMeans(ours_mets, na.rm = TRUE)
    h1_rows[[row_idx]] <- data.frame(
      Scenario = sname, Method = "MS-RankLRV",
      Exact_M = round(om[1], 3), MAE_M = round(om[2], 3),
      Det_Rate = round(om[3], 3), False_Pos = round(om[4], 3),
      F1 = round(om[5], 3), Hausdorff = round(om[6], 2),
      Valid_Reps = R_ours
    )
    row_idx <- row_idx + 1L

    for (k_c in seq_along(comp_names)) {
      cn <- comp_names[k_c]
      mets <- matrix(NA_real_, nrow = R_comp, ncol = 6L)
      valid <- logical(R_comp)
      for (i in seq_len(R_comp)) {
        cp_est <- res_all[[i]][[cn]]
        if (!(length(cp_est) == 1L && is.na(cp_est))) {
          valid[i] <- TRUE
          mets[i, ] <- eval_h1_metrics(cp_est, sc$cp, sc$N, tol = tol_match)
        }
      }
      cm <- if (any(valid)) colMeans(mets[valid, , drop = FALSE], na.rm = TRUE) else rep(NA_real_, 6L)
      h1_rows[[row_idx]] <- data.frame(
        Scenario = sname, Method = comp_labels[k_c],
        Exact_M = round(cm[1], 3), MAE_M = round(cm[2], 3),
        Det_Rate = round(cm[3], 3), False_Pos = round(cm[4], 3),
        F1 = round(cm[5], 3), Hausdorff = round(cm[6], 2),
        Valid_Reps = sum(valid)
      )
      row_idx <- row_idx + 1L
    }

    print(do.call(rbind, h1_rows[(row_idx - 5L):(row_idx - 1L)]))
    cat("  MS-RankLRV dominant mode counts (r=1..4):",
        paste(tabulate(ours_modes, nbins = d_N), collapse = ", "), "\n")
    saveRDS(do.call(rbind, h1_rows), "results/table_H1_partial.rds")
  }
}, finally = {
  try(parallel::stopCluster(cl), silent = TRUE)
})

h1_df <- do.call(rbind, h1_rows)
saveRDS(h1_df, "results/table_H1.rds")
utils::write.csv(h1_df, "results/table_H1.csv", row.names = FALSE)

# ==============================================================================
# Scenario 4: Ablation Study (d_N = 1, 2, 4, 6 and No-LRV)
# ==============================================================================
cat("\n=== Running Scenario 4: Ablation Study (fast C++ / R) ===\n")

# Fast No-LRV baseline (sets omega_sq = 1 identically on all intervals)
eval_no_lrv_max <- function(x, d_N = 4L, n_min = 320L, eps0 = 0.15) {
  N <- length(x)
  g <- build_seeded_grid_cpp(N, n_min, 2^(1/3))
  M <- length(g$s)
  max_stat <- 0.0
  for (idx in seq_len(M)) {
    s <- g$s[idx]
    e <- g$e[idx]
    nI <- e - s
    u <- rank(x[(s + 1L):e], ties.method = "average") / (nI + 1)
    m0 <- max(1L, as.integer(ceiling(eps0 * nI)))
    k_seq <- m0:(nI - m0)
    wt <- sqrt(k_seq * (nI - k_seq) / nI)
    for (r in seq_len(d_N)) {
      y <- sqrt(2) * cos(pi * r * u)
      pref <- c(0, cumsum(y))
      mean_L <- pref[k_seq + 1L] / k_seq
      mean_R <- (pref[nI + 1L] - pref[k_seq + 1L]) / (nI - k_seq)
      pk <- max(abs(wt * (mean_R - mean_L)))
      if (pk > max_stat) max_stat <- pk
    }
  }
  max_stat
}

ab_d_vals <- c(1L, 2L, 4L, 6L)
ab_zetas <- numeric(length(ab_d_vals))
for (k_d in seq_along(ab_d_vals)) {
  dk <- ab_d_vals[k_d]
  set.seed(12345L + 2000L + dk)
  ab_zetas[k_d] <- as.numeric(stats::quantile(
    simulate_studentized_max_cpp(2000L, dk, 320L, 600L, 2^(1/3), 0.15, 500L, om_fl_2000),
    1 - alpha_sig, names = FALSE
  ))
}
set.seed(12345L + 2000L + 99L)
zeta_nolrv <- as.numeric(stats::quantile(
  vapply(seq_len(200L), function(b) eval_no_lrv_max(stats::rnorm(2000L), d_N = 4L, n_min = 320L), numeric(1)),
  1 - alpha_sig, names = FALSE
))

ab_rows <- list()
ab_idx <- 1L
R_ab <- 80L

# Check No-LRV FWER under H0 (GARCH_Cauchy & AR1_GARCH_InfVar)
for (nm_h0 in c("GARCH_Cauchy", "AR1_GARCH_InfVar")) {
  reg <- if (nm_h0 == "GARCH_Cauchy") s2c_reg1 else s3_reg1
  fa_nolrv <- logical(40L)
  fa_d4 <- logical(40L)
  for (i in seq_len(40L)) {
    x <- generate_piecewise_argarch(2000L, integer(0), list(reg), seed = 90000L + i)$x
    fa_nolrv[i] <- (eval_no_lrv_max(x, d_N = 4L, n_min = 320L) > zeta_nolrv)
    fa_d4[i] <- (length(ms_rank_lrv_cpp(x, 4L, 320L, ab_zetas[3L], 2^(1/3), 0.15, 500L, om_fl_2000)$cp) > 0L)
  }
  cat(sprintf("Ablation H0 %-18s | FWER(MS-RankLRV d=4) = %.3f | FWER(No-LRV) = %.3f\n",
              nm_h0, mean(fa_d4), mean(fa_nolrv)))
}

# Check d_N = 1, 2, 4, 6 on S2a (Pure Scale), S2b (Pure Skew), S2c (Cauchy Loc)
for (sname in c("S2a_PureScale_GARCH_t1.5", "S2b_PureSkew_ZeroMed_t1.5", "S2c_LocShift_GARCH_Cauchy")) {
  sc <- h1_scenarios[[sname]]
  for (k_d in seq_along(ab_d_vals)) {
    dk <- ab_d_vals[k_d]
    mets <- matrix(NA_real_, nrow = R_ab, ncol = 6L)
    for (i in seq_len(R_ab)) {
      sim <- generate_piecewise_argarch(sc$N, sc$cp, sc$regimes, burn_in = 1000L, seed = 800000L + i)
      fit <- ms_rank_lrv_cpp(sim$x, dk, sc$n_min, ab_zetas[k_d], 2^(1/3), 0.15, 500L, sc$om_fl)
      mets[i, ] <- eval_h1_metrics(fit$cp, sc$cp, sc$N, tol = tol_match)
    }
    cm <- colMeans(mets, na.rm = TRUE)
    ab_rows[[ab_idx]] <- data.frame(
      Scenario = sname, d_N = dk,
      Exact_M = round(cm[1], 3), Det_Rate = round(cm[3], 3),
      False_Pos = round(cm[4], 3), F1 = round(cm[5], 3), Hausdorff = round(cm[6], 2)
    )
    ab_idx <- ab_idx + 1L
  }
}

ab_df <- do.call(rbind, ab_rows)
print(ab_df)
saveRDS(ab_df, "results/table_ablation.rds")
utils::write.csv(ab_df, "results/table_ablation.csv", row.names = FALSE)
cat("\nDONE! Saved results/table_H1.csv and results/table_ablation.csv\n")