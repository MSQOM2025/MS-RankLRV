# ==============================================================================
# R/01_ms_rank_lrv_wrapper.R
# User-facing R wrapper implementing Two-Stage MS-RankLRV (Algorithm 1)
# ==============================================================================

est_gap_lrv_r <- function(y, m, L) {
  n <- length(y)
  if (L + m > n || m < 1L) return(-1)
  pref <- c(0, cumsum(y))
  idx <- seq_len(n - L - m + 1L)
  d <- ((pref[idx + L + m] - pref[idx + L]) - (pref[idx + m] - pref[idx])) / sqrt(2 * m)
  mean(d^2)
}

run_flank_g1_segment <- function(x_seg, offset = 0L, d_N = 4L, n_min2 = 240L,
                                 zeta2 = 5.269, W_block = 500L, step_b = 150L,
                                 a = 2^(1/3), eps0 = 0.15, omega_floor_sq = 0.05) {
  n_seg <- length(x_seg)
  if (n_seg < n_min2) return(list(cp = integer(0), modes = integer(0), stats = numeric(0), global_max = 0))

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
      g1 <- est_gap_lrv_r(yb, m_blk, L_blk)
      blk_om[b, r] <- if (g1 > 0) g1 else 1.0
    }
  }

  g <- build_seeded_grid_cpp(n_seg, n_min2, a)
  M <- length(g$s)
  if (M == 0L) return(list(cp = integer(0), modes = integer(0), stats = numeric(0), global_max = 0))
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
    m0 <- max(1L, as.integer(ceiling(eps0 * nI)))
    k_seq <- m0:(nI - m0)
    nL <- k_seq
    nR <- nI - k_seq
    wt <- sqrt(nL * nR / nI)
    best_t <- -1.0
    best_k <- g$s[idx] + m0
    best_r <- 1L
    for (r in seq_len(d_N)) {
      y <- sqrt(2) * cos(pi * r * u)
      om_sq <- max(omega_floor_sq, om_pool[r])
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
  out_st <- numeric(0)
  not_rec <- function(ss, ee) {
    if (ee - ss < n_min2) return(NULL)
    cand <- which(g$s >= ss & g$e <= ee & g_stat > zeta2)
    if (length(cand) == 0L) return(NULL)
    bi <- cand[which.min(g$e[cand] - g$s[cand])]
    out_cp <<- c(out_cp, g_k[bi])
    out_md <<- c(out_md, g_r[bi])
    out_st <<- c(out_st, g_stat[bi])
    not_rec(ss, g$s[bi])
    not_rec(g$e[bi], ee)
  }
  not_rec(0L, n_seg)
  ord <- order(out_cp)
  list(cp = out_cp[ord] + offset, modes = out_md[ord], stats = out_st[ord], global_max = max(g_stat))
}

ms_rank_lrv <- function(x,
                        d_N = 4L,
                        n_min = NULL,
                        n_min2 = 240L,
                        b_buf = 40L,
                        zeta_N = NULL,
                        zeta2 = NULL,
                        two_stage = TRUE,
                        alpha = 0.05,
                        B_cal = 400L,
                        cal_seed = 12345L,
                        a = 2^(1/3),
                        eps0 = 0.15,
                        W_block = 500L,
                        omega_floor_sq = NULL) {
  x <- as.numeric(x)
  N <- length(x)
  stopifnot(all(is.finite(x)), N >= 48L, d_N >= 1L)

  if (is.null(n_min)) {
    n_min <- max(48L, as.integer(ceiling(10 * d_N * log(N))))
  }
  if (is.null(omega_floor_sq)) {
    omega_floor_sq <- min(0.05, 1.0 / log(max(N, 20)))
  }

  if (is.null(zeta_N)) {
    old_seed <- if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv) else NULL
    on.exit({
      if (is.null(old_seed)) rm(".Random.seed", envir = .GlobalEnv) else assign(".Random.seed", old_seed, envir = .GlobalEnv)
    })
    set.seed(cal_seed)
    null_max <- simulate_studentized_max_cpp(
      N = N, d_N = as.integer(d_N), n_min = as.integer(n_min),
      B = as.integer(B_cal), a = as.numeric(a), eps0 = as.numeric(eps0),
      W_block = as.integer(W_block), omega_floor_sq = as.numeric(omega_floor_sq)
    )
    zeta_N <- as.numeric(stats::quantile(null_max, probs = 1 - alpha, names = FALSE))
  }

  res <- ms_rank_lrv_cpp(
    x = x, d_N = as.integer(d_N), n_min = as.integer(n_min),
    zeta_N = as.numeric(zeta_N), a = as.numeric(a), eps0 = as.numeric(eps0),
    W_block = as.integer(W_block), omega_floor_sq = as.numeric(omega_floor_sq)
  )
  cp1 <- as.integer(res$cp)
  md1 <- as.integer(res$dominant_mode)
  st1 <- as.numeric(res$peak_stat)

  if (!two_stage || length(cp1) == 0L) {
    res$pass1_cp <- cp1
    res$zeta_N <- zeta_N
    res$n_min <- n_min
    res$d_N <- d_N
    return(res)
  }

  if (is.null(zeta2)) {
    old_seed2 <- if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv) else NULL
    on.exit({
      if (is.null(old_seed2)) rm(".Random.seed", envir = .GlobalEnv) else assign(".Random.seed", old_seed2, envir = .GlobalEnv)
    }, add = TRUE)
    set.seed(cal_seed + 65355L + d_N)
    n_ref <- min(N, 1500L)
    if (n_ref >= n_min2) {
      nv2 <- vapply(seq_len(min(200L, B_cal)), function(b) {
        run_flank_g1_segment(
          stats::rnorm(n_ref), d_N = as.integer(d_N), n_min2 = as.integer(n_min2),
          zeta2 = 999, W_block = as.integer(W_block), a = as.numeric(a),
          eps0 = as.numeric(eps0), omega_floor_sq = as.numeric(omega_floor_sq)
        )$global_max
      }, numeric(1))
      zeta2 <- as.numeric(stats::quantile(nv2, probs = 1 - alpha, names = FALSE))
    } else {
      zeta2 <- zeta_N
    }
  }

  bounds <- c(0L, cp1, N)
  extra_cp <- integer(0)
  extra_md <- integer(0)
  extra_st <- numeric(0)
  for (j in seq_len(length(bounds) - 1L)) {
    st <- if (j == 1L) 1L else min(N, bounds[j] + as.integer(b_buf) + 1L)
    en <- if (j == length(bounds) - 1L) N else max(1L, bounds[j + 1L] - as.integer(b_buf))
    if (en - st + 1L >= n_min2) {
      sub <- run_flank_g1_segment(
        x[st:en], offset = st - 1L, d_N = as.integer(d_N), n_min2 = as.integer(n_min2),
        zeta2 = as.numeric(zeta2), W_block = as.integer(W_block), a = as.numeric(a),
        eps0 = as.numeric(eps0), omega_floor_sq = as.numeric(omega_floor_sq)
      )
      extra_cp <- c(extra_cp, sub$cp)
      extra_md <- c(extra_md, sub$modes)
      extra_st <- c(extra_st, sub$stats)
    }
  }

  all_cp <- c(cp1, extra_cp)
  all_md <- c(md1, extra_md)
  all_st <- c(st1, extra_st)
  ord <- order(all_cp)

  list(
    cp = all_cp[ord],
    dominant_mode = all_md[ord],
    peak_stat = all_st[ord],
    pass1_cp = cp1,
    global_max = res$global_max,
    n_intervals = res$n_intervals,
    zeta_N = zeta_N,
    zeta2 = zeta2,
    n_min = n_min,
    d_N = d_N
  )
}