# ==============================================================================
# scripts/05_real_data_eth.R
# Real financial data study: ETH-USD daily log-returns (2018-01-01 to 2025-12-31)
# ==============================================================================

Rcpp::sourceCpp("src/ms_rank_lrv.cpp")
source("R/00_dgp_generators.R")
source("R/01_ms_rank_lrv_wrapper.R")

if (!dir.exists("data")) dir.create("data", recursive = TRUE)
if (!dir.exists("results")) dir.create("results", recursive = TRUE)

eth_csv <- "data/eth_usd_2018_2025.csv"
if (!file.exists(eth_csv)) {
  xt <- quantmod::getSymbols(
    "ETH-USD", src = "yahoo",
    from = "2018-01-01", to = "2025-12-31", auto.assign = FALSE
  )
  df_eth <- data.frame(
    Date = zoo::index(xt),
    Close = as.numeric(quantmod::Cl(xt))
  )
  df_eth <- df_eth[!is.na(df_eth$Close) & df_eth$Close > 0, ]
  utils::write.csv(df_eth, eth_csv, row.names = FALSE)
} else {
  df_eth <- utils::read.csv(eth_csv)
  df_eth$Date <- as.Date(df_eth$Date)
}

df_eth <- df_eth[order(df_eth$Date), ]
dates_all <- df_eth$Date[-1L]
ret <- 100.0 * diff(log(df_eth$Close))
N_real <- length(ret)
cat(sprintf("=== ETH-USD Daily Log-Returns (%%): %s to %s (N = %d) ===\n",
            as.character(dates_all[1L]), as.character(dates_all[N_real]), N_real))

hill_est <- function(x, frac = 0.05) {
  ax <- sort(abs(x[x != 0]), decreasing = TRUE)
  k <- max(10L, as.integer(floor(frac * length(ax))))
  logs <- log(ax[seq_len(k)]) - log(ax[k + 1L])
  alpha_hat <- 1.0 / mean(logs)
  c(k = k, alpha = alpha_hat, se = alpha_hat / sqrt(k))
}

cat("\n--- Hill Tail-Index Sensitivity on |Returns| ---\n")
for (fr in c(0.02, 0.03, 0.05, 0.08, 0.10)) {
  h <- hill_est(ret, frac = fr)
  cat(sprintf("  frac = %.2f (k = %3d): alpha_Hill = %.3f (SE = %.3f)\n", fr, h["k"], h["alpha"], h["se"]))
}
roll_starts <- seq(1L, N_real - 500L + 1L, by = 250L)
roll_alphas <- vapply(roll_starts, function(st) hill_est(ret[st:(st + 499L)], 0.05)["alpha"], numeric(1))
cat(sprintf("  Rolling 500-day Hill (5%%): min=%.3f, median=%.3f, max=%.3f\n",
            min(roll_alphas), stats::median(roll_alphas), max(roll_alphas)))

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
    om_pool <- if (nI >= 0.65 * n_seg) 0.5 * (blk_om[1L, ] + blk_om[K_blk, ]) else 0.5 * (blk_om[b_L, ] + blk_om[b_R, ])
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

d_N <- 4L
n_min1 <- 320L
n_min2 <- 240L
om_fl <- min(0.05, 1.0 / log(N_real))

set.seed(12345L + N_real)
zeta1 <- as.numeric(stats::quantile(
  simulate_studentized_max_cpp(N_real, d_N, n_min1, 1000L, 2^(1/3), 0.15, 500L, om_fl), 0.95
))
set.seed(77700L + N_real)
zeta2 <- as.numeric(stats::quantile(vapply(seq_len(200L), function(b) {
  run_flank_g1_on_segment(stats::rnorm(1700L), d_N = d_N, n_min2 = n_min2, zeta2 = 999)$global_max
}, numeric(1)), 0.95))

fit1 <- ms_rank_lrv_cpp(ret, d_N, n_min1, zeta1, 2^(1/3), 0.15, 500L, om_fl)
cp1 <- as.integer(fit1$cp)
md1 <- as.integer(fit1$dominant_mode)
extra_cp <- integer(0)
extra_md <- integer(0)
if (length(cp1) > 0L) {
  buf <- 40L
  bounds <- c(0L, cp1, N_real)
  for (j in seq_len(length(bounds) - 1L)) {
    st <- if (j == 1L) 1L else min(N_real, bounds[j] + buf + 1L)
    en <- if (j == length(bounds) - 1L) N_real else max(1L, bounds[j + 1L] - buf)
    if (en - st + 1L >= n_min2) {
      sub <- run_flank_g1_on_segment(ret[st:en], offset = st - 1L, d_N = d_N, n_min2 = n_min2, zeta2 = zeta2)
      extra_cp <- c(extra_cp, sub$cp)
      extra_md <- c(extra_md, sub$modes)
    }
  }
}
all_cp <- c(cp1, extra_cp)
all_md <- c(md1, extra_md)
ord <- order(all_cp)
cp_ms <- all_cp[ord]
md_ms <- all_md[ord]

cat(sprintf("\n--- MS-RankLRV (zeta1=%.3f, zeta2=%.3f): %d breakpoints ---\n", zeta1, zeta2, length(cp_ms)))
cat(sprintf("  Pass 1 cp: [%s]\n", paste(as.character(dates_all[cp1]), collapse = ", ")))
for (j in seq_along(cp_ms)) {
  idx <- cp_ms[j]
  cat(sprintf("  cp[%d] = %4d (%s) | dominant mode r_hat = %d\n",
              j, idx, as.character(dates_all[idx]), md_ms[j]))
}

bnds <- c(0L, cp_ms, N_real)
cat("\n--- Segment Diagnostics (MS-RankLRV) ---\n")
for (j in seq_len(length(bnds) - 1L)) {
  seg <- ret[(bnds[j] + 1L):bnds[j + 1L]]
  h_seg <- if (length(seg) >= 200L) hill_est(seg, 0.05)["alpha"] else NA_real_
  skew_seg <- mean((seg - mean(seg))^3) / (stats::sd(seg)^3)
  cat(sprintf("  Seg %d (%s to %s, n=%4d): med=%+.3f, IQR=%.3f, MAD=%.3f, skew=%+.2f, kurt=%.2f, Hill5%%=%.2f\n",
              j, as.character(dates_all[bnds[j] + 1L]), as.character(dates_all[bnds[j + 1L]]),
              length(seg), stats::median(seg), stats::IQR(seg), stats::mad(seg),
              skew_seg, mean((seg - mean(seg))^4) / (stats::var(seg)^2), h_seg))
}

cp_mojo <- tryCatch({
  r <- CptNonPar::multiscale.np.mojo(ret, G = c(160, 320), lags = 0, alpha = 0.05, reps = 200)
  if (is.data.frame(r$cpts) && nrow(r$cpts) > 0L) sort(as.integer(r$cpts$cp)) else integer(0)
}, error = function(e) integer(0))

cp_snq <- tryCatch({
  r <- SNSeg::SNSeg_Uni(ts = ret, paras_to_test = c(0.25, 0.5, 0.75),
                        confidence = 0.95, grid_size_scale = 0.10, plot_SN = FALSE)
  sort(as.integer(r$est_cp))
}, error = function(e) integer(0))

cp_snmv <- tryCatch({
  r <- SNSeg::SNSeg_Uni(ts = ret, paras_to_test = c("mean", "variance"),
                        confidence = 0.95, grid_size_scale = 0.10, plot_SN = FALSE)
  sort(as.integer(r$est_cp))
}, error = function(e) integer(0))

cp_npwbs <- tryCatch({
  sort(as.integer(npwbs::detectChanges(y = ret, alpha = 0.05, method = "lepage", M = 1000L)))
}, error = function(e) integer(0))

cat("\n--- Competitor Breakpoints on ETH-USD ---\n")
cat("NP-MOJO(lag=0)  :", length(cp_mojo), "->", paste(as.character(dates_all[cp_mojo]), collapse = ", "), "\n")
cat("SNSeg(Quantiles):", length(cp_snq),  "->", paste(as.character(dates_all[cp_snq]), collapse = ", "), "\n")
cat("SNSeg(Mean+Var) :", length(cp_snmv), "->", paste(as.character(dates_all[cp_snmv]), collapse = ", "), "\n")
cat("npwbs(Lepage)   :", length(cp_npwbs), "detections\n")

saveRDS(
  list(dates = dates_all, ret = ret, cp_ms = cp_ms, md_ms = md_ms,
       cp_mojo = cp_mojo, cp_snq = cp_snq, cp_snmv = cp_snmv, cp_npwbs = cp_npwbs),
  "results/eth_real_data_results.rds"
)

# Save publication-ready 2-panel figure
grDevices::pdf("results/fig_eth_real_data.pdf", width = 10.0, height = 6.2)
par(mfrow = c(2, 1), mar = c(3.2, 4.2, 2.2, 1.2), oma = c(1.0, 0, 0, 0))
plot(dates_all, ret, type = "l", col = "gray45", lwd = 0.55,
     xlab = "", ylab = "Daily Log-Return (%)",
     main = "ETH-USD Daily Log-Returns (2018-2025) and MS-RankLRV Breakpoints")
abline(h = 0, col = "gray80", lty = 3)
if (length(cp_ms) > 0L) {
  abline(v = dates_all[cp_ms], col = "firebrick3", lwd = 1.6, lty = 2)
  yl <- par("usr")[4] * 0.62
  for (j in seq_along(cp_ms)) {
    text(dates_all[cp_ms[j]], yl,
         labels = sprintf("%s\n(r=%d)", format(dates_all[cp_ms[j]], "%Y-%m-%d"), md_ms[j]),
         col = "firebrick3", pos = 4, cex = 0.78, font = 2)
  }
}

roll_iqr_idx <- seq(250L, N_real, by = 10L)
roll_iqr <- vapply(roll_iqr_idx, function(ii) stats::IQR(ret[(ii - 249L):ii]), numeric(1))
par(mar = c(4.2, 4.2, 2.2, 1.2))
plot(dates_all[roll_iqr_idx], roll_iqr, type = "l", col = "steelblue4", lwd = 1.5,
     xlab = "Date", ylab = "250-Day Rolling IQR (%)",
     main = "250-Day Rolling Interquartile Range Across Detected Regimes")
if (length(cp_ms) > 0L) {
  abline(v = dates_all[cp_ms], col = "firebrick3", lwd = 1.6, lty = 2)
}
grDevices::dev.off()
cat("\nSaved results/fig_eth_real_data.pdf and results/eth_real_data_results.rds\n")
