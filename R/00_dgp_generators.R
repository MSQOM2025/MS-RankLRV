# ==============================================================================
# 00_dgp_generators.R
# Independent Data Generating Processes (DGPs) with explicit state carryover
# and isolated random number streams.
# ==============================================================================

#' Compute empirical Lyapunov exponent for GARCH(1,1) to verify strict stationarity
#' E[log(alpha * eta^2 + beta)] < 0
check_garch11_lyapunov <- function(alpha, beta, r_innov_fn, B = 100000L, seed = 999L) {
  old_seed <- if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    if (is.null(old_seed)) rm(".Random.seed", envir = .GlobalEnv) else assign(".Random.seed", old_seed, envir = .GlobalEnv)
  })
  set.seed(seed)
  eta <- r_innov_fn(B)
  vals <- log(alpha * eta^2 + beta)
  list(
    lyapunov = mean(vals),
    se = stats::sd(vals) / sqrt(B),
    half_moment = mean((alpha * eta^2 + beta)^0.5),
    second_moment = mean(alpha * eta^2 + beta)
  )
}

#' Innovation generator helper
make_innov_fn <- function(type = c("norm", "t", "cauchy", "skew_t"), df = 3, scale = 1, skew = 0) {
  type <- match.arg(type)
  if (type == "norm") {
    function(n) stats::rnorm(n, mean = 0, sd = scale)
  } else if (type == "cauchy") {
    function(n) stats::rcauchy(n, location = 0, scale = scale)
  } else if (type == "t") {
    function(n) scale * stats::rt(n, df = df)
  } else {
    # Piecewise asymmetric two-piece Student-t centered at median 0
    function(n) {
      u <- stats::runif(n)
      p_neg <- 0.5 - skew
      z <- abs(stats::rt(n, df = df)) * scale
      ifelse(u < p_neg, -z * (1 + skew), z * (1 - skew))
    }
  }
}

#' Piecewise AR(p)-GARCH(1,1) generator with continuous state carryover across breaks
#' @param N Total sample length
#' @param cp Integer vector of change-point indices (in 1..N-1), sorted ascending
#' @param regimes List of length length(cp) + 1. Each element is a list:
#'   list(mu = 0, ar = numeric(0), omega = 0.1, alpha = 0.15, beta = 0.8, innov_fn = ...)
#' @param burn_in Burn-in length before t = 1 to reach stationary regime 1
#' @param seed Isolated seed
generate_piecewise_argarch <- function(N, cp = integer(0), regimes, burn_in = 1000L, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  stopifnot(length(regimes) == length(cp) + 1L)
  if (length(cp) > 0L) stopifnot(all(diff(cp) > 0L), cp[1] >= 1L, cp[length(cp)] < N)

  p_max <- max(0L, vapply(regimes, function(r) length(r$ar), integer(1)))
  total_len <- burn_in + N

  # Map each time index t in 1..N to regime index 1..(M+1)
  bounds <- c(0L, cp, N)
  reg_idx <- integer(N)
  for (j in seq_along(regimes)) {
    reg_idx[(bounds[j] + 1L):bounds[j + 1L]] <- j
  }

  X <- numeric(total_len)
  eps <- numeric(total_len)
  sig2 <- numeric(total_len)

  # Initialize at regime 1 unconditional level proxy
  r1 <- regimes[[1L]]
  sig2_init <- r1$omega / max(1e-3, 1 - r1$beta)
  sig2[seq_len(max(1L, p_max))] <- sig2_init
  X[seq_len(max(1L, p_max))] <- r1$mu

  start_t <- max(2L, p_max + 1L)
  for (t in start_t:total_len) {
    j <- if (t <= burn_in) 1L else reg_idx[t - burn_in]
    reg <- regimes[[j]]

    sig2[t] <- reg$omega + reg$alpha * (eps[t - 1L]^2) + reg$beta * sig2[t - 1L]
    eta_t <- reg$innov_fn(1L)
    eps[t] <- sqrt(sig2[t]) * eta_t

    ar_part <- 0
    if (length(reg$ar) > 0L) {
      for (i in seq_along(reg$ar)) {
        ar_part <- ar_part + reg$ar[i] * (X[t - i] - reg$mu)
      }
    }
    X[t] <- reg$mu + ar_part + eps[t]
  }

  idx_keep <- (burn_in + 1L):total_len
  list(
    x = X[idx_keep],
    eps = eps[idx_keep],
    sigma = sqrt(sig2[idx_keep]),
    cp = cp
  )
}

#' Scenario 5 DGP: Pure dependence change without ANY marginal distribution shift
#' Latent Z_t is stationary N(0,1) AR(1) whose autocorrelation switches across cp,
#' mapped identically through quantile function F_marg^{-1}(Phi(Z_t)).
generate_dependence_only_shift <- function(N, cp, phi_vec, marg_type = c("t1.5", "cauchy", "norm"),
                                         burn_in = 500L, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  marg_type <- match.arg(marg_type)
  stopifnot(length(phi_vec) == length(cp) + 1L, all(abs(phi_vec) < 1))

  bounds <- c(0L, cp, N)
  reg_idx <- integer(N)
  for (j in seq_along(phi_vec)) {
    reg_idx[(bounds[j] + 1L):bounds[j + 1L]] <- j
  }

  Z <- numeric(burn_in + N)
  Z[1L] <- stats::rnorm(1L)
  for (t in 2:(burn_in + N)) {
    j <- if (t <= burn_in) 1L else reg_idx[t - burn_in]
    phi <- phi_vec[j]
    sd_innov <- sqrt(1 - phi^2)
    Z[t] <- phi * Z[t - 1L] + sd_innov * stats::rnorm(1L)
  }

  z_keep <- Z[(burn_in + 1L):(burn_in + N)]
  u_keep <- stats::pnorm(z_keep)
  x_keep <- switch(
    marg_type,
    "norm" = z_keep,
    "t1.5" = stats::qt(u_keep, df = 1.5),
    "cauchy" = stats::qcauchy(u_keep)
  )

  list(x = x_keep, cp = cp, z_latent = z_keep)
}