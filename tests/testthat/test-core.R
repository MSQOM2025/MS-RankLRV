# ==============================================================================
# tests/testthat/test-core.R
# Unit tests for DGPs, rank/cosine/FlatTop-GapLRV, invariance, and NOT recursion
# ==============================================================================
library(testthat)

# Naive pure-R reference implementation for a single interval (W_block = nI)
naive_interval_eval <- function(x_sub, d_N, eps0, omega_floor_sq) {
  nI <- length(x_sub)
  u <- rank(x_sub, ties.method = "average") / (nI + 1)
  m0 <- ceiling(eps0 * nI)
  m_blk <- min(40L, max(6L, floor(nI / 12)))
  L_blk <- min(110L, max(m_blk + 2L, floor(nI / 4)))

  gap_lrv <- function(y, m, L) {
    if (L + m > length(y)) return(-1)
    n_t <- length(y) - L - m + 1L
    mean(vapply(seq_len(n_t), function(t) {
      (sum(y[(t + L):(t + L + m - 1L)]) - sum(y[t:(t + m - 1L)])) / sqrt(2 * m)
    }, numeric(1))^2)
  }

  t_max <- -1
  best_k <- NA_integer_
  best_r <- NA_integer_
  for (r in seq_len(d_N)) {
    y <- sqrt(2) * cos(pi * r * u)
    g1 <- gap_lrv(y, m_blk, L_blk)
    g2 <- gap_lrv(y, 2L * m_blk, L_blk)
    om_ft <- if (g2 < 0) g1 else max(0.5 * g1, 2.0 * g2 - g1)
    omega_sq <- max(omega_floor_sq, om_ft)
    for (k in m0:(nI - m0)) {
      nL <- k
      nR <- nI - k
      stat <- abs(sqrt(nL * nR / nI) * (mean(y[(k + 1L):nI]) - mean(y[1:k])) / sqrt(omega_sq))
      if (stat > t_max) {
        t_max <- stat
        best_k <- k
        best_r <- r
      }
    }
  }
  list(t_max = t_max, k = best_k, r = best_r)
}

test_that("Rcpp core matches pure-R reference exactly on single interval", {
  set.seed(42)
  x <- c(rt(80, df = 1.5), rt(80, df = 1.5) * 3.0)
  nI <- length(x)
  ref <- naive_interval_eval(x, d_N = 4L, eps0 = 0.15, omega_floor_sq = 0.05)
  res <- ms_rank_lrv_cpp(
    x, d_N = 4L, n_min = nI, zeta_N = 0.0, a = 2^(1/3),
    eps0 = 0.15, W_block = nI, omega_floor_sq = 0.05
  )
  expect_equal(res$n_intervals, 1L)
  expect_equal(res$global_max, ref$t_max, tolerance = 1e-12)
  expect_equal(res$cp, ref$k)
  expect_equal(res$dominant_mode, ref$r)
})

test_that("Exact invariance under common strictly monotone transformations", {
  set.seed(101)
  x <- rcauchy(300)
  res1 <- ms_rank_lrv(x, d_N = 4L, n_min = 60L, zeta_N = 4.0)
  res2 <- ms_rank_lrv(asinh(x), d_N = 4L, n_min = 60L, zeta_N = 4.0)
  res3 <- ms_rank_lrv(7.5 * x - 12.0, d_N = 4L, n_min = 60L, zeta_N = 4.0)
  expect_equal(res1$global_max, res2$global_max, tolerance = 1e-12)
  expect_equal(res1$global_max, res3$global_max, tolerance = 1e-12)
  expect_equal(res1$cp, res2$cp)
  expect_equal(res1$cp, res3$cp)
})

test_that("Seeded grid satisfies covering property and size bound", {
  N <- 600L
  n_min <- 48L
  a <- 2^(1/3)
  g <- build_seeded_grid_cpp(N, n_min, a)
  expect_true(all(g$e - g$s >= n_min))
  expect_true(all(g$s >= 0L & g$e <= N))
  tau <- 237L
  L <- 280L
  a_eff <- (49 / 48) * a
  expect_true(L >= 4 * a_eff * n_min)
  lens <- g$e - g$s
  idx_cov <- which(lens <= L / 4 & g$s < tau & g$e >= tau & (tau - g$s) >= (5 / 12) * lens & (g$e - tau) >= (5 / 12) * lens)
  expect_true(length(idx_cov) >= 1L)
})

test_that("GARCH(1,1) Lyapunov check and Scenario 5 marginal invariance DGP", {
  lyap1 <- check_garch11_lyapunov(alpha = 2.0, beta = 0.02, r_innov_fn = stats::rnorm, B = 50000L, seed = 7)
  expect_lt(lyap1$lyapunov, 0)
  expect_gt(lyap1$half_moment, 1)

  lyap2 <- check_garch11_lyapunov(alpha = 0.50, beta = 0.55, r_innov_fn = stats::rnorm, B = 50000L, seed = 8)
  expect_lt(lyap2$lyapunov, 0)
  expect_gt(lyap2$second_moment, 1)

  dgp5 <- generate_dependence_only_shift(N = 4000L, cp = 2000L, phi_vec = c(0.7, -0.7), marg_type = "t1.5", seed = 11)
  expect_lt(stats::ks.test(dgp5$x[1:2000], dgp5$x[2001:4000])$statistic, 0.08)
  expect_gt(stats::cor(dgp5$z_latent[1:1999], dgp5$z_latent[2:2000]), 0.55)
  expect_lt(stats::cor(dgp5$z_latent[2001:3999], dgp5$z_latent[2002:4000]), -0.55)
})

test_that("Two-stage ms_rank_lrv wrapper recovers multiple scale breaks cleanly", {
  r1 <- list(mu = 0, ar = numeric(0), omega = 0.1, alpha = 0.08, beta = 0.45,
             innov_fn = make_innov_fn("t", df = 1.5))
  r2 <- list(mu = 0, ar = numeric(0), omega = 2.5, alpha = 0.08, beta = 0.45,
             innov_fn = make_innov_fn("t", df = 1.5))
  sim <- generate_piecewise_argarch(2000L, c(700L, 1400L), list(r1, r2, r1), seed = 510001L)
  fit <- ms_rank_lrv(sim$x, d_N = 4L, n_min = 320L, n_min2 = 240L, zeta_N = 4.817, zeta2 = 5.269, two_stage = TRUE)
  expect_equal(length(fit$cp), 2L)
  expect_true(all(abs(fit$cp - c(700L, 1400L)) <= 60L))
})