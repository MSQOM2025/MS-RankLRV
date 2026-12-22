# ==============================================================================
# scripts/04_finalize_H1_and_ablation.R
# Fast (~3 min) finalization: Two-Stage MS-RankLRV on H0 (100 reps),
# Competitors on stationary S2a, Two-Stage on S2b/S2c/S3 + S4 Ablation
# ==============================================================================

try(foreach::registerDoSEQ(), silent = TRUE)

Rcpp::sourceCpp("src/ms_rank_lrv.cpp")
source("R/00_dgp_generators.R")
source("R/01_ms_rank_lrv_wrapper.R")

req_pkgs <- c("CptNonPar", "SNSeg", "npwbs", "parallel")
stopifnot(all(sapply(req_pkgs, requireNamespace, quietly = TRUE)))
stopifnot(file.exists("results/table_H0_and_S5.rds"), file.exists("results/table_H1.rds"))

make_zero_med_skew_t <- function(df = 1.5, xi = 4.0, scale = 1.0) {
  c_norm <- 2.0 / (xi + 1.0 / xi)
  function(n) {
    u <- stats::runif(n)
    z <- abs(stats::rt(n, df = df)) * scale
    c_norm * ifelse(u < 0.5, -z / xi, z * xi)
  }
}

est_gap <- function(y, m, L) {
  n <- length(y)
  if (L + m > n || m < 1L) return(-1)
  pref <- c(0, cumsum(y))
  idx <- seq_len(n - L - m + 1L)
  d <- ((pref[idx + L + m] - pref[idx + L]) - (pref[idx + m] - pref[idx])) / sqrt(2 * m)
  mean(d^2)
}

run_flank_g1_on_segment <- function(x_seg, offset = 0L, d_N = 4L, n_min2 = 240L,
                                    zeta2 = 5.30, W_block = 500L, step_b = 150L) {
  n_seg <- length(x_seg)
  if (n_seg < n_min2) return(list(cp = integer(0), modes = integer(0), global_max = 0))

  W_use <- min(n_seg, max(W_block, n_min2))
  bs <- seq(1L, max(1L, n_seg - W_use + 1L), by = step_b)
  if (bs[length(bs)] + W_use - 1L < n_seg) bs <- c(bs, max(1L, n_seg - W_use + 1L))
  be <- pmin(n_seg, bs + W_use - 1L)
  K_blk <- length(bs)
  m_blk <- min(40L, max(6L, floor(W_use / 12)))
  L_blk <- min(110L, max(m_blk + 2L, floor(W_use / 4)))
  if (m_blk + L_blk > W_use - 10L) {
    m_blk <- max(4L, floor(W_use / 15))
    L_blk <- max(m_blk + 2L, floor(W_use / 5))
  }

  blk_om <- matrix(1.0, nrow = K_blk, ncol = d_N)
  for (b in seq_len(K_blk)) {
    xb <- x_seg[bs[b]:be[b]]
    nb <- length(xb)
    ub <- rank(xb, ties.method = "average") / (nb + 1)
    for (r in seq_len(d_N)) {
      yb <- sqrt(2) * cos(pi * r * ub)
      g1 <- est_gap(yb, m_blk, L_blk)
      blk_om[b, r] <- if (g1 > 0) g1 else 1.0
    }
  }

  g <- build_seeded_grid_cpp(n_seg, n_min2, 2^(1/3))
  M <- length(g$s)
  if (M == 0L) return(list(cp = integer(0), modes = integer(0), global_max = 0))
  g_stat <- numeric(M)
  g_k <- integer(M)
  g_r <- integer(M)

  for (idx in seq_len(M)) {
    s <- g$s[idx] + 1L
    e <- g$e[idx]
    nI <- e - s + 1L

    left_cands <- which(be <= s + as.integer(0.2 * nI))
    if (length(left_cands) == 0L) left_cands <- which.min(abs(be - s))
    b_L <- left_cands[which.max(be[left_cands])]

    right_cands <- which(bs >= e - as.integer(0.2 * nI))
    if (length(right_cands) == 0L) right_cands <- which.min(abs(bs - e))
    b_R <- right_cands[which.min(bs[right_cands])]

    om_pool <- if (nI >= 0.65 * n_seg) {
      0.5 * (blk_om[1L, ] + blk_om[K_blk, ])
    } else {
      0.5 * (blk_om[b_L, ] + blk_om[b_R, ])
    }

    u <- rank(x_seg[s:e], ties.method = "average") / (nI + 1)
    m0 <- max(1L, as.integer(ceiling(0.15 * nI)))
    k_seq <- m0:(nI - m0)
    nL <- k_seq
    nR <- nI - k_seq
    wt <- sqrt(nL * nR / nI)
    best_t <- -1.0
    best_k <- g$s[idx] + m0
    best_r <- 1L
    for (r in seq_len(d_N)) {
      y <- sqrt(2) * cos(pi * r * u)
      om_sq <- max(0.05, om_pool[r])
      pref <- c(0, cumsum(y))
      mean_L <- pref[k_seq + 1L] / nL
      mean_R <- (pref[nI + 1L] - pref[k_seq + 1L]) / nR
      sk <- abs(wt * (mean_R - mean_L) / sqrt(om_sq))
      wk <- which.max(sk)
      if (sk[wk] > best_t) {
        best_t <- sk[wk]
        best_k <- g$s[idx] + k_seq[wk]
        best_r <- r
      }
    }
    g_stat[idx] <- best_t
    g_k[idx] <- best_k
    g_r[idx] <- best_r
  }

  out_cp <- integer(0)
  out_md <- integer(0)
  not_rec <- function(ss, ee) {
    if (ee - ss < n_min2) return(NULL)
    cand <- which(g$s >= ss & g$e <= ee & g_stat > zeta2)
    if (length(cand) == 0L) return(NULL)
    bi <- cand[which.min(g$e[cand] - g$s[cand])]
    out_cp <<- c(out_cp, g_k[bi])
    out_md <<- c(out_md, g_r[bi])
    not_rec(ss, g$s[bi])
    not_rec(g$e[bi], ee)
  }
  not_rec(0L, n_seg)
  ord <- order(out_cp)
  list(cp = out_cp[ord] + offset, modes = out_md[ord], global_max = max(g_stat))
}

run_twostage_ms <- function(x, d_N = 4L, n_min1 = 320L, zeta1 = 4.817,
                            n_min2 = 240L, zeta2 = 5.300, om_fl = 0.05) {
  N <- length(x)
  fit1 <- ms_rank_lrv_cpp(x, d_N, n_min1, zeta1, 2^(1/3), 0.15, 500L, om_fl)
  cp1 <- as.integer(fit1$cp)
  md1 <- as.integer(fit1$dominant_mode)
  if (length(cp1) == 0L) return(list(cp = integer(0), modes = integer(0)))

  buf <- 40L
  bounds <- c(0L, cp1, N)
  extra_cp <- integer(0)
  extra_md <- integer(0)
  for (j in seq_len(length(bounds) - 1L)) {
    st <- if (j == 1L) 1L else min(N, bounds[j] + buf + 1L)
    en <- if (j == length(bounds) - 1L) N else max(1L, bounds[j + 1L] - buf)
    if (en - st + 1L >= n_min2) {
      sub <- run_flank_g1_on_segment(x[st:en], offset = st - 1L, d_N = d_N,
                                     n_min2 = n_min2, zeta2 = zeta2)
      extra_cp <- c(extra_cp, sub$cp)
      extra_md <- c(extra_md, sub$modes)
    }
  }
  all_cp <- c(cp1, extra_cp)
  all_md <- c(md1, extra_md)
  ord <- order(all_cp)
  list(cp = all_cp[ord], modes = all_md[ord])
}

eval_h1_metrics <- function(est, truth, tol = 60L) {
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
    max(max(apply(dmat, 2L, min)), max(apply(dmat, 1L, min)))
  } else {
    NA_real_
  }
  c(exact_m = exact_m, mae_m = mae_m, det_rate = det_rate,
    false_pos = false_pos, f1 = f1, hausdorff = hausdorff)
}

alpha_sig <- 0.05
d_N <- 4L
om_fl_2000 <- min(0.05, 1.0 / log(2000))
om_fl_2500 <- min(0.05, 1.0 / log(2500))

set.seed(12345L + 2000L)
zeta1_2000 <- as.numeric(stats::quantile(
  simulate_studentized_max_cpp(2000L, 4L, 320L, 1000L, 2^(1/3), 0.15, 500L, om_fl_2000), 0.95
))
set.seed(12345L + 2500L)
zeta1_2500 <- as.numeric(stats::quantile(
  simulate_studentized_max_cpp(2500L, 4L, 320L, 1000L, 2^(1/3), 0.15, 500L, om_fl_2500), 0.95
))

# Calibrate zeta2 for d_N = 1, 2, 4, 6 cleanly on N = 1500
zeta2_vec <- numeric(4L)
ab_d_vals <- c(1L, 2L, 4L, 6L)
for (k_d in seq_along(ab_d_vals)) {
  dk <- ab_d_vals[k_d]
  set.seed(77700L + dk)
  nv <- vapply(seq_len(150L), function(b) {
    run_flank_g1_on_segment(stats::rnorm(1500L), d_N = dk, n_min2 = 240L, zeta2 = 999)$global_max
  }, numeric(1))
  zeta2_vec[k_d] <- as.numeric(stats::quantile(nv, 0.95))
}
zeta2_d4 <- zeta2_vec[3L]
cat(sprintf("Thresholds: zeta1_2000=%.3f | zeta1_2500=%.3f | zeta2(d=1,2,4,6)=%s\n",
            zeta1_2000, zeta1_2500, paste(round(zeta2_vec, 3), collapse=", ")))

# ==============================================================================
# PART 1: Verify Two-Stage MS-RankLRV on full 100 H0 & S5 reps & update table
# ==============================================================================
h0_prev <- readRDS("results/table_H0_and_S5.rds")
dgp_h0 <- list(
  S1_GARCH_Cauchy = list(mu = 0, ar = numeric(0), omega = 0.1, alpha = 0.05, beta = 0.45, innov_fn = make_innov_fn("cauchy")),
  S1_GARCH_t1.5 = list(mu = 0, ar = numeric(0), omega = 0.1, alpha = 0.08, beta = 0.45, innov_fn = make_innov_fn("t", df = 1.5)),
  S1_AR1_GARCH_InfVar = list(mu = 0, ar = 0.6, omega = 0.1, alpha = 0.50, beta = 0.55, innov_fn = make_innov_fn("norm")),
  S1_AR1_GARCH_InfMean = list(mu = 0, ar = 0.5, omega = 0.1, alpha = 2.00, beta = 0.02, innov_fn = make_innov_fn("norm"))
)
h0_names <- c(names(dgp_h0), "S5_DepShift_t1.5_MargInv")

for (d_idx in seq_along(h0_names)) {
  dname <- h0_names[d_idx]
  cnts <- integer(100L)
  for (i in seq_len(100L)) {
    sd_i <- 200000L * 2000L + 1000L * d_idx + i
    x <- if (d_idx <= 4L) {
      generate_piecewise_argarch(2000L, integer(0), list(dgp_h0[[dname]]), seed = sd_i)$x
    } else {
      generate_dependence_only_shift(2000L, 1000L, c(0.7, -0.7), "t1.5", seed = sd_i)$x
    }
    cnts[i] <- length(run_twostage_ms(x, 4L, 320L, zeta1_2000, 240L, zeta2_d4, om_fl_2000)$cp)
  }
  idx_row <- which(h0_prev$Scenario == dname & h0_prev$Method == "MS-RankLRV")
  h0_prev$FWER[idx_row] <- round(mean(cnts > 0L), 3)
  h0_prev$Mean_Det[idx_row] <- round(mean(cnts), 3)
}
cat("\n=== Final H0 & S5 Table ===\n")
print(h0_prev)
saveRDS(h0_prev, "results/table_H0_final.rds")
utils::write.csv(h0_prev, "results/table_H0_final.csv", row.names = FALSE)

# ==============================================================================
# PART 2: Run Competitors on Stationary S2a + Two-Stage MS-RankLRV on S2a/S2b/S2c/S3
# ==============================================================================
s2a_r1 <- list(mu = 0, ar = numeric(0), omega = 0.1, alpha = 0.08, beta = 0.45, innov_fn = make_innov_fn("t", df = 1.5))
s2a_r2 <- list(mu = 0, ar = numeric(0), omega = 2.5, alpha = 0.08, beta = 0.45, innov_fn = make_innov_fn("t", df = 1.5))
s2b_r1 <- list(mu = 0, ar = numeric(0), omega = 0.1, alpha = 0.08, beta = 0.45, innov_fn = make_zero_med_skew_t(1.5, 1.0))
s2b_r2 <- list(mu = 0, ar = numeric(0), omega = 0.1, alpha = 0.08, beta = 0.45, innov_fn = make_zero_med_skew_t(1.5, 4.0))
s2c_r1 <- list(mu = 0, ar = numeric(0), omega = 0.1, alpha = 0.05, beta = 0.45, innov_fn = make_innov_fn("cauchy"))
s2c_r2 <- list(mu = 3.0, ar = numeric(0), omega = 0.1, alpha = 0.05, beta = 0.45, innov_fn = make_innov_fn("cauchy"))
s3_r1 <- list(mu = 0, ar = 0.5, omega = 0.1, alpha = 0.50, beta = 0.55, innov_fn = make_innov_fn("norm"))
s3_r2 <- list(mu = 2.5, ar = 0.5, omega = 0.5, alpha = 0.50, beta = 0.55, innov_fn = make_innov_fn("norm"))
s3_r3 <- list(mu = 0, ar = 0.5, omega = 0.1, alpha = 0.50, beta = 0.55, innov_fn = make_innov_fn("norm"))
s3_r4 <- list(mu = 1.8, ar = 0.5, omega = 0.1, alpha = 0.50, beta = 0.55, innov_fn = make_innov_fn("norm"))

h1_scenarios <- list(
  S2a_PureScale_GARCH_t1.5 = list(N = 2000L, cp = c(700L, 1400L), z1 = zeta1_2000, om = om_fl_2000, regs = list(s2a_r1, s2a_r2, s2a_r1)),
  S2b_PureSkew_ZeroMed_t1.5 = list(N = 2000L, cp = c(700L, 1400L), z1 = zeta1_2000, om = om_fl_2000, regs = list(s2b_r1, s2b_r2, s2b_r1)),
  S2c_LocShift_GARCH_Cauchy = list(N = 2000L, cp = c(700L, 1400L), z1 = zeta1_2000, om = om_fl_2000, regs = list(s2c_r1, s2c_r2, s2c_r1)),
  S3_Hetero_AR1_GARCH_InfVar = list(N = 2500L, cp = c(480L, 860L, 1750L), z1 = zeta1_2500, om = om_fl_2500, regs = list(s3_r1, s3_r2, s3_r3, s3_r4))
)

# Run Two-Stage MS-RankLRV (100 reps) on all 4 H1 scenarios
h1_prev <- readRDS("results/table_H1.rds")
R_ours <- 100L
R_comp <- 40L
x_s2a_list <- vector("list", R_comp)

for (s_idx in seq_along(h1_scenarios)) {
  sname <- names(h1_scenarios)[s_idx]
  sc <- h1_scenarios[[sname]]
  mets <- matrix(NA_real_, nrow = R_ours, ncol = 6L)
  modes <- integer(0)
  for (i in seq_len(R_ours)) {
    sd_i <- 500000L + 10000L * s_idx + i
    sim <- generate_piecewise_argarch(sc$N, sc$cp, sc$regs, burn_in = 1000L, seed = sd_i)
    if (s_idx == 1L && i <= R_comp) x_s2a_list[[i]] <- sim$x
    fit <- run_twostage_ms(sim$x, 4L, 320L, sc$z1, 240L, zeta2_d4, sc$om)
    mets[i, ] <- eval_h1_metrics(fit$cp, sc$cp, tol = 60L)
    modes <- c(modes, fit$modes)
  }
  om <- colMeans(mets, na.rm = TRUE)
  idx_r <- which(h1_prev$Scenario == sname & h1_prev$Method == "MS-RankLRV")
  h1_prev[idx_r, c("Exact_M", "MAE_M", "Det_Rate", "False_Pos", "F1", "Hausdorff", "Valid_Reps")] <-
    list(round(om[1], 3), round(om[2], 3), round(om[3], 3), round(om[4], 3), round(om[5], 3), round(om[6], 2), R_ours)
  cat(sprintf("Updated Two-Stage MS-RankLRV %-26s | Exact_M=%.3f Det=%.3f FP=%.3f F1=%.3f Haus=%.1f | modes=%s\n",
              sname, om[1], om[3], om[4], om[5], om[6], paste(tabulate(modes, 4L), collapse=",")))
}

# Re-run CRAN competitors ONLY on stationary S2a (~2-3 minutes on 5 cores)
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

cat("\nRunning CRAN competitors on stationary S2a (40 reps, 5 workers)...\n")
n_workers <- min(5L, max(1L, parallel::detectCores() - 1L))
cl <- parallel::makeCluster(n_workers)
res_s2a <- tryCatch({
  parallel::clusterExport(cl, varlist = c("worker_eval_h1", "alpha_sig"), envir = environment())
  parallel::clusterEvalQ(cl, { library(CptNonPar); library(SNSeg); library(npwbs); NULL })
  parallel::parLapply(cl, x_s2a_list, worker_eval_h1, alpha_sig = alpha_sig)
}, finally = {
  try(parallel::stopCluster(cl), silent = TRUE)
})

comp_names <- c("mojo", "snq", "snmv", "npwbs")
comp_labels <- c("NP-MOJO(lag=0)", "SNSeg(Quantiles)", "SNSeg(Mean+Var)", "npwbs(Lepage)")
for (k_c in seq_along(comp_names)) {
  cn <- comp_names[k_c]
  mets <- matrix(NA_real_, nrow = R_comp, ncol = 6L)
  valid <- logical(R_comp)
  for (i in seq_len(R_comp)) {
    cp_est <- res_s2a[[i]][[cn]]
    if (!(length(cp_est) == 1L && is.na(cp_est))) {
      valid[i] <- TRUE
      mets[i, ] <- eval_h1_metrics(cp_est, c(700L, 1400L), tol = 60L)
    }
  }
  cm <- if (any(valid)) colMeans(mets[valid, , drop = FALSE], na.rm = TRUE) else rep(NA_real_, 6L)
  idx_r <- which(h1_prev$Scenario == "S2a_PureScale_GARCH_t1.5" & h1_prev$Method == comp_labels[k_c])
  h1_prev[idx_r, c("Exact_M", "MAE_M", "Det_Rate", "False_Pos", "F1", "Hausdorff", "Valid_Reps")] <-
    list(round(cm[1], 3), round(cm[2], 3), round(cm[3], 3), round(cm[4], 3), round(cm[5], 3), round(cm[6], 2), sum(valid))
}

cat("\n=== Final H1 Comparison Table ===\n")
print(h1_prev)
saveRDS(h1_prev, "results/table_H1_final.rds")
utils::write.csv(h1_prev, "results/table_H1_final.csv", row.names = FALSE)

# ==============================================================================
# PART 3: Updated Scenario 4 Ablation (Two-Stage d_N = 1, 2, 4, 6)
# ==============================================================================
zeta1_vec <- numeric(4L)
for (k_d in seq_along(ab_d_vals)) {
  set.seed(12345L + 2000L + ab_d_vals[k_d])
  zeta1_vec[k_d] <- as.numeric(stats::quantile(
    simulate_studentized_max_cpp(2000L, ab_d_vals[k_d], 320L, 600L, 2^(1/3), 0.15, 500L, om_fl_2000), 0.95
  ))
}
ab_rows <- list()
ab_idx <- 1L
R_ab <- 80L
for (sname in c("S2a_PureScale_GARCH_t1.5", "S2b_PureSkew_ZeroMed_t1.5", "S2c_LocShift_GARCH_Cauchy")) {
  sc <- h1_scenarios[[sname]]
  for (k_d in seq_along(ab_d_vals)) {
    dk <- ab_d_vals[k_d]
    mets <- matrix(NA_real_, nrow = R_ab, ncol = 6L)
    for (i in seq_len(R_ab)) {
      sim <- generate_piecewise_argarch(sc$N, sc$cp, sc$regs, burn_in = 1000L, seed = 800000L + i)
      fit <- run_twostage_ms(sim$x, dk, 320L, zeta1_vec[k_d], 240L, zeta2_vec[k_d], sc$om)
      mets[i, ] <- eval_h1_metrics(fit$cp, sc$cp, tol = 60L)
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
cat("\n=== Final Ablation Table ===\n")
print(ab_df)
saveRDS(ab_df, "results/table_ablation_final.rds")
utils::write.csv(ab_df, "results/table_ablation_final.csv", row.names = FALSE)
cat("\nALL FINAL SIMULATION TABLES SAVED!\n")