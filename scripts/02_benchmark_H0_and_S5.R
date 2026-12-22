# ==============================================================================
# scripts/02_benchmark_H0_and_S5.R
# Fast parallelized benchmark on Windows (5 workers): Scenario 1 (H0) & Scenario 5
# ==============================================================================
library(foreach)
library(doParallel)
# ==============================================================================
# scripts/02_benchmark_H0_and_S5.R
# Chunked parallel benchmark with live progress every 10 reps (5 workers)
# ==============================================================================

try(foreach::registerDoSEQ(), silent = TRUE)

Rcpp::sourceCpp("src/ms_rank_lrv.cpp")
source("R/00_dgp_generators.R")
source("R/01_ms_rank_lrv_wrapper.R")

req_pkgs <- c("CptNonPar", "SNSeg", "npwbs", "parallel")
stopifnot(all(sapply(req_pkgs, requireNamespace, quietly = TRUE)))

if (!dir.exists("results")) dir.create("results", recursive = TRUE)

N <- 2000L
R_ours <- 100L
R_comp <- 40L
chunk_size <- 10L
alpha_sig <- 0.05
d_N <- 4L
n_min <- 320L
omega_floor_sq <- min(0.05, 1.0 / log(N))

set.seed(12345L + N)
null_max <- simulate_studentized_max_cpp(
  N = N, d_N = d_N, n_min = n_min, B = 1000L,
  a = 2^(1/3), eps0 = 0.15, W_block = 500L, omega_floor_sq = omega_floor_sq
)
zeta_N <- as.numeric(stats::quantile(null_max, probs = 1 - alpha_sig, names = FALSE))
cat(sprintf("MS-RankLRV calibrated threshold (B=1000): zeta_N = %.3f\n", zeta_N))

dgp_specs <- list(
  S1_GARCH_Cauchy = list(mu = 0, ar = numeric(0), omega = 0.1, alpha = 0.05, beta = 0.45,
                         innov_fn = make_innov_fn("cauchy", scale = 1)),
  S1_GARCH_t1.5 = list(mu = 0, ar = numeric(0), omega = 0.1, alpha = 0.08, beta = 0.45,
                       innov_fn = make_innov_fn("t", df = 1.5)),
  S1_AR1_GARCH_InfVar = list(mu = 0, ar = 0.6, omega = 0.1, alpha = 0.50, beta = 0.55,
                             innov_fn = make_innov_fn("norm")),
  S1_AR1_GARCH_InfMean = list(mu = 0, ar = 0.5, omega = 0.1, alpha = 2.00, beta = 0.02,
                              innov_fn = make_innov_fn("norm"))
)
dgp_names <- c(names(dgp_specs), "S5_DepShift_t1.5_MargInv")

worker_eval <- function(xi, alpha_sig = 0.05, run_lags01 = TRUE) {
  c_mojo0 <- tryCatch({
    r <- CptNonPar::multiscale.np.mojo(xi, G = c(160, 320), lags = 0, alpha = alpha_sig, reps = 100)
    if (is.data.frame(r$cpts)) nrow(r$cpts) else 0L
  }, error = function(e) NA_integer_)

  c_mojo01 <- if (run_lags01) {
    tryCatch({
      r <- CptNonPar::multiscale.np.mojo(xi, G = c(160, 320), lags = c(0, 1), alpha = alpha_sig, reps = 100)
      if (is.data.frame(r$cpts)) nrow(r$cpts) else 0L
    }, error = function(e) NA_integer_)
  } else NA_integer_

  c_snq <- tryCatch({
    r <- SNSeg::SNSeg_Uni(ts = xi, paras_to_test = c(0.25, 0.5, 0.75),
                          confidence = 1 - alpha_sig, grid_size_scale = 0.10, plot_SN = FALSE)
    length(r$est_cp)
  }, error = function(e) NA_integer_)

  c_snmv <- tryCatch({
    r <- SNSeg::SNSeg_Uni(ts = xi, paras_to_test = c("mean", "variance"),
                          confidence = 1 - alpha_sig, grid_size_scale = 0.10, plot_SN = FALSE)
    length(r$est_cp)
  }, error = function(e) NA_integer_)

  c_npwbs <- tryCatch({
    r <- npwbs::detectChanges(y = xi, alpha = alpha_sig, method = "lepage", M = 1000L)
    length(r)
  }, error = function(e) NA_integer_)

  c(c_mojo0, c_mojo01, c_snq, c_snmv, c_npwbs)
}

n_workers <- min(5L, max(1L, parallel::detectCores() - 1L))
cl <- parallel::makeCluster(n_workers)
summary_rows <- list()
row_idx <- 1L
t_start <- proc.time()[3L]

tryCatch({
  parallel::clusterExport(cl, varlist = c("worker_eval", "alpha_sig"), envir = environment())
  parallel::clusterEvalQ(cl, {
    library(CptNonPar)
    library(SNSeg)
    library(npwbs)
    NULL
  })

  for (d_idx in seq_along(dgp_names)) {
    dname <- dgp_names[d_idx]
    run_01 <- dname %in% c("S1_GARCH_Cauchy", "S1_GARCH_t1.5", "S5_DepShift_t1.5_MargInv")
    cat(sprintf("\n=== [%d/%d] Running %s ===\n", d_idx, length(dgp_names), dname))

    ours_cnt <- integer(R_ours)
    x_list <- vector("list", R_comp)
    for (i in seq_len(R_ours)) {
      sd_i <- 200000L * N + 1000L * d_idx + i
      if (d_idx <= 4L) {
        x <- generate_piecewise_argarch(N, integer(0), list(dgp_specs[[dname]]), seed = sd_i)$x
      } else {
        x <- generate_dependence_only_shift(N, as.integer(N / 2), c(0.7, -0.7), "t1.5", seed = sd_i)$x
      }
      if (i <= R_comp) x_list[[i]] <- x
      fit <- ms_rank_lrv_cpp(
        x = x, d_N = d_N, n_min = n_min, zeta_N = zeta_N,
        a = 2^(1/3), eps0 = 0.15, W_block = 500L, omega_floor_sq = omega_floor_sq
      )
      ours_cnt[i] <- length(fit$cp)
    }

    chunks <- split(seq_len(R_comp), ceiling(seq_len(R_comp) / chunk_size))
    res_all <- list()
    for (ch in chunks) {
      res_ch <- parallel::parLapply(
        cl, x_list[ch], worker_eval,
        alpha_sig = alpha_sig, run_lags01 = run_01
      )
      res_all <- c(res_all, res_ch)
      cat(sprintf("  completed %d/%d (elapsed %.1fs)\n", max(ch), R_comp, proc.time()[3L] - t_start))
    }

    comp_mat <- do.call(rbind, res_all)
    colnames(comp_mat) <- c("NP-MOJO(lag=0)", "NP-MOJO(lags01)", "SNSeg(Quantiles)", "SNSeg(Mean+Var)", "npwbs(Lepage)")

    summary_rows[[row_idx]] <- data.frame(
      Scenario = dname, Method = "MS-RankLRV",
      FWER = round(mean(ours_cnt > 0L), 3),
      Mean_Det = round(mean(ours_cnt), 3),
      Valid_Reps = R_ours
    )
    row_idx <- row_idx + 1L

    for (m_name in colnames(comp_mat)) {
      cnt <- comp_mat[, m_name]
      v <- !is.na(cnt)
      summary_rows[[row_idx]] <- data.frame(
        Scenario = dname, Method = m_name,
        FWER = if (any(v)) round(mean(cnt[v] > 0L), 3) else NA_real_,
        Mean_Det = if (any(v)) round(mean(cnt[v]), 3) else NA_real_,
        Valid_Reps = sum(v)
      )
      row_idx <- row_idx + 1L
    }

    scen_df <- do.call(rbind, summary_rows[(row_idx - 6L):(row_idx - 1L)])
    print(scen_df)
    saveRDS(do.call(rbind, summary_rows), "results/table_H0_and_S5_partial.rds")
  }
}, finally = {
  try(parallel::stopCluster(cl), silent = TRUE)
})

res_df <- do.call(rbind, summary_rows)
saveRDS(res_df, "results/table_H0_and_S5.rds")
utils::write.csv(res_df, "results/table_H0_and_S5.csv", row.names = FALSE)
cat("\nDONE! Saved results/table_H0_and_S5.csv\n")