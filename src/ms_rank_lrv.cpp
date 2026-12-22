#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

using namespace Rcpp;

// Compute within-interval mid-ranks scaled to (0, 1): R_I(x_t) / (n_I + 1)
static void compute_local_ranks(const double* x_ptr, int s, int e, std::vector<double>& u_out) {
  int nI = e - s;
  u_out.resize(nI);
  std::vector<std::pair<double, int>> vals(nI);
  for (int i = 0; i < nI; ++i) {
    vals[i] = std::make_pair(x_ptr[s + i], i);
  }
  std::sort(vals.begin(), vals.end(),
            [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
              return a.first < b.first;
            });

  int i = 0;
  double denom = static_cast<double>(nI + 1);
  while (i < nI) {
    int j = i + 1;
    while (j < nI && vals[j].first == vals[i].first) {
      ++j;
    }
    double avg_rank = 0.5 * (static_cast<double>(i + 1) + static_cast<double>(j));
    double u_val = avg_rank / denom;
    for (int t = i; t < j; ++t) {
      u_out[vals[t].second] = u_val;
    }
    i = j;
  }
}

// Gap-separated block-difference LRV from prefix sums (length n + 1)
static double est_gap_lrv_pref(const std::vector<double>& pref, int n, int m, int L) {
  if (L + m > n || m < 1) return -1.0;
  int n_t = n - L - m + 1;
  double inv_sqrt_2m = 1.0 / std::sqrt(2.0 * static_cast<double>(m));
  double sum_sq = 0.0;
  for (int t = 0; t < n_t; ++t) {
    double left_s = pref[t + m] - pref[t];
    double right_s = pref[t + L + m] - pref[t + L];
    double delta = (right_s - left_s) * inv_sqrt_2m;
    sum_sq += delta * delta;
  }
  return sum_sq / static_cast<double>(n_t);
}

// Trapezoidal Flat-Top GapLRV: max(0.5 * g1, 2 * g2 - g1)
static double est_flattop_gap_lrv_pref(const std::vector<double>& pref, int n, int m, int L) {
  double g1 = est_gap_lrv_pref(pref, n, m, L);
  if (g1 < 0.0) return 1.0;
  double g2 = est_gap_lrv_pref(pref, n, 2 * m, L);
  if (g2 < 0.0) return g1;
  return std::max(0.5 * g1, 2.0 * g2 - g1);
}

// [[Rcpp::export]]
List build_seeded_grid_cpp(int N, int n_min, double a = 1.2599210498948732) {
  std::vector<int> s_vec;
  std::vector<int> e_vec;

  if (N < n_min) {
    return List::create(Named("s") = IntegerVector(0), Named("e") = IntegerVector(0));
  }

  int L_max = static_cast<int>(std::floor(std::log(static_cast<double>(N) / static_cast<double>(n_min)) / std::log(a))) + 1;
  for (int ell = 1; ell <= L_max; ++ell) {
    int n_ell = static_cast<int>(std::floor(static_cast<double>(N) * std::pow(a, -static_cast<double>(ell - 1))));
    if (n_ell < n_min) continue;
    int s_ell = std::max(1, n_ell / 8);

    int Q = (N - n_ell) / s_ell;
    for (int q = 0; q <= Q; ++q) {
      int st = q * s_ell;
      int en = st + n_ell;
      if (en <= N) {
        s_vec.push_back(st);
        e_vec.push_back(en);
      }
    }
    if (Q * s_ell != N - n_ell) {
      s_vec.push_back(N - n_ell);
      e_vec.push_back(N);
    }
  }

  return List::create(Named("s") = wrap(s_vec), Named("e") = wrap(e_vec));
}

struct BlockGrid {
  std::vector<int> bs;
  std::vector<int> be;
  std::vector<double> bmid;
  int W_use;
  int m_blk;
  int L_blk;
};

static BlockGrid make_block_grid(int N, int n_min, int W_target) {
  BlockGrid bg;
  bg.W_use = std::min(N, std::max(W_target, n_min));
  int step_b = std::max(1, bg.W_use / 2);

  for (int st = 0; st <= std::max(0, N - bg.W_use); st += step_b) {
    bg.bs.push_back(st);
    bg.be.push_back(std::min(N, st + bg.W_use));
  }
  if (bg.be.empty() || bg.be.back() < N) {
    int st = std::max(0, N - bg.W_use);
    bg.bs.push_back(st);
    bg.be.push_back(N);
  }
  for (size_t b = 0; b < bg.bs.size(); ++b) {
    bg.bmid.push_back(0.5 * static_cast<double>(bg.bs[b] + bg.be[b]));
  }
  bg.m_blk = std::min(40, std::max(6, bg.W_use / 12));
  bg.L_blk = std::min(110, std::max(bg.m_blk + 2, bg.W_use / 4));
  return bg;
}

static void not_search_rec(int seg_s, int seg_e, int n_min, double zeta_N,
                           const std::vector<int>& g_s, const std::vector<int>& g_e,
                           const std::vector<double>& g_stat, const std::vector<int>& g_k,
                           const std::vector<int>& g_r,
                           std::vector<int>& out_cp, std::vector<int>& out_mode,
                           std::vector<double>& out_stat) {
  if (seg_e - seg_s < n_min) return;

  int best_idx = -1;
  int min_len = seg_e - seg_s + 1;
  int M_grid = static_cast<int>(g_s.size());

  for (int idx = 0; idx < M_grid; ++idx) {
    if (g_s[idx] >= seg_s && g_e[idx] <= seg_e && g_stat[idx] > zeta_N) {
      int len = g_e[idx] - g_s[idx];
      if (len < min_len || (len == min_len && best_idx >= 0 && g_stat[idx] > g_stat[best_idx])) {
        min_len = len;
        best_idx = idx;
      }
    }
  }

  if (best_idx < 0) return;

  out_cp.push_back(g_k[best_idx]);
  out_mode.push_back(g_r[best_idx]);
  out_stat.push_back(g_stat[best_idx]);

  int s_star = g_s[best_idx];
  int e_star = g_e[best_idx];
  not_search_rec(seg_s, s_star, n_min, zeta_N, g_s, g_e, g_stat, g_k, g_r, out_cp, out_mode, out_stat);
  not_search_rec(e_star, seg_e, n_min, zeta_N, g_s, g_e, g_stat, g_k, g_r, out_cp, out_mode, out_stat);
}

// [[Rcpp::export]]
List ms_rank_lrv_cpp(NumericVector x, int d_N, int n_min, double zeta_N,
                     double a = 1.2599210498948732, double eps0 = 0.15,
                     int W_block = 500, double omega_floor_sq = 0.05) {
  int N = x.size();
  const double* x_ptr = REAL(x);
  const double pi = 3.14159265358979323846;
  const double sqrt2 = std::sqrt(2.0);

  // 1. Precompute local-block FlatTop-GapLRV estimates
  BlockGrid bg = make_block_grid(N, n_min, W_block);
  int K_blk = static_cast<int>(bg.bs.size());
  std::vector<double> blk_om(K_blk * d_N, 1.0);
  std::vector<double> ub, pref;

  for (int b = 0; b < K_blk; ++b) {
    int nb = bg.be[b] - bg.bs[b];
    compute_local_ranks(x_ptr, bg.bs[b], bg.be[b], ub);
    pref.resize(nb + 1);
    for (int r = 1; r <= d_N; ++r) {
      double freq = pi * static_cast<double>(r);
      pref[0] = 0.0;
      for (int i = 0; i < nb; ++i) {
        pref[i + 1] = pref[i] + sqrt2 * std::cos(freq * ub[i]);
      }
      blk_om[b * d_N + (r - 1)] = est_flattop_gap_lrv_pref(pref, nb, bg.m_blk, bg.L_blk);
    }
  }

  // 2. Evaluate seeded grid
  List grid = build_seeded_grid_cpp(N, n_min, a);
  IntegerVector gs_r = grid["s"];
  IntegerVector ge_r = grid["e"];
  int M_grid = gs_r.size();

  std::vector<int> g_s(M_grid), g_e(M_grid), g_k(M_grid), g_r(M_grid);
  std::vector<double> g_stat(M_grid);
  double global_max = 0.0;
  double neigh_pad = 0.5 * static_cast<double>(bg.W_use);
  std::vector<double> u;

  for (int idx = 0; idx < M_grid; ++idx) {
    int s = gs_r[idx];
    int e = ge_r[idx];
    int nI = e - s;
    g_s[idx] = s;
    g_e[idx] = e;

    // Pool nearby block LRV estimates
    std::vector<double> om_pool(d_N, 0.0);
    int cnt = 0;
    for (int b = 0; b < K_blk; ++b) {
      if (bg.bmid[b] >= static_cast<double>(s) - neigh_pad &&
          bg.bmid[b] <= static_cast<double>(e) + neigh_pad) {
        for (int r = 0; r < d_N; ++r) om_pool[r] += blk_om[b * d_N + r];
        ++cnt;
      }
    }
    if (cnt == 0) {
      for (int b = 0; b < K_blk; ++b) {
        for (int r = 0; r < d_N; ++r) om_pool[r] += blk_om[b * d_N + r];
      }
      cnt = K_blk;
    }
    for (int r = 0; r < d_N; ++r) om_pool[r] /= static_cast<double>(cnt);

    compute_local_ranks(x_ptr, s, e, u);
    pref.resize(nI + 1);
    int m0 = std::max(1, static_cast<int>(std::ceil(eps0 * static_cast<double>(nI))));
    int mI = std::max(bg.m_blk, static_cast<int>(std::floor(2.2 * std::cbrt(static_cast<double>(nI)))));
    int LI = std::max(bg.L_blk, static_cast<int>(std::floor(2.5 * static_cast<double>(mI))));
    bool do_wide = (nI > bg.W_use) && (2 * mI + LI < nI - 20);

    double best_t = -1.0;
    int best_k = s + m0;
    int best_r = 1;
    double inv_nI = 1.0 / static_cast<double>(nI);

    for (int r = 1; r <= d_N; ++r) {
      double freq = pi * static_cast<double>(r);
      pref[0] = 0.0;
      for (int i = 0; i < nI; ++i) {
        pref[i + 1] = pref[i] + sqrt2 * std::cos(freq * u[i]);
      }

      double om_sq = om_pool[r - 1];
      if (do_wide) {
        double om_wide = est_flattop_gap_lrv_pref(pref, nI, mI, LI);
        if (om_wide > om_sq) om_sq = om_wide;
      }
      if (om_sq < omega_floor_sq) om_sq = omega_floor_sq;
      double inv_om = 1.0 / std::sqrt(om_sq);

      double total_sum = pref[nI];
      for (int k_rel = m0; k_rel <= nI - m0; ++k_rel) {
        int nL = k_rel;
        int nR = nI - k_rel;
        double mean_L = pref[k_rel] / static_cast<double>(nL);
        double mean_R = (total_sum - pref[k_rel]) / static_cast<double>(nR);
        double wt = std::sqrt(static_cast<double>(nL) * static_cast<double>(nR) * inv_nI);
        double z_stat = std::abs(wt * (mean_R - mean_L) * inv_om);
        if (z_stat > best_t) {
          best_t = z_stat;
          best_k = s + k_rel;
          best_r = r;
        }
      }
    }

    g_stat[idx] = best_t;
    g_k[idx] = best_k;
    g_r[idx] = best_r;
    if (best_t > global_max) global_max = best_t;
  }

  std::vector<int> out_cp, out_mode;
  std::vector<double> out_stat;
  not_search_rec(0, N, n_min, zeta_N, g_s, g_e, g_stat, g_k, g_r, out_cp, out_mode, out_stat);

  std::vector<int> order_idx(out_cp.size());
  for (size_t i = 0; i < order_idx.size(); ++i) order_idx[i] = static_cast<int>(i);
  std::sort(order_idx.begin(), order_idx.end(), [&](int i, int j) { return out_cp[i] < out_cp[j]; });

  IntegerVector cp_sorted(order_idx.size()), mode_sorted(order_idx.size());
  NumericVector stat_sorted(order_idx.size());
  for (size_t i = 0; i < order_idx.size(); ++i) {
    cp_sorted[i] = out_cp[order_idx[i]];
    mode_sorted[i] = out_mode[order_idx[i]];
    stat_sorted[i] = out_stat[order_idx[i]];
  }

  return List::create(
    Named("cp") = cp_sorted,
    Named("dominant_mode") = mode_sorted,
    Named("peak_stat") = stat_sorted,
    Named("global_max") = global_max,
    Named("n_intervals") = M_grid
  );
}

// Fast studentized Gaussian null calibration matching the exact FlatTop-GapLRV pipeline
// [[Rcpp::export]]
NumericVector simulate_studentized_max_cpp(int N, int d_N, int n_min, int B,
                                           double a = 1.2599210498948732, double eps0 = 0.15,
                                           int W_block = 500, double omega_floor_sq = 0.05) {
  List grid = build_seeded_grid_cpp(N, n_min, a);
  IntegerVector gs_r = grid["s"];
  IntegerVector ge_r = grid["e"];
  int M_grid = gs_r.size();

  BlockGrid bg = make_block_grid(N, n_min, W_block);
  int K_blk = static_cast<int>(bg.bs.size());
  double neigh_pad = 0.5 * static_cast<double>(bg.W_use);

  NumericVector max_vals(B);
  std::vector<double> pref_full(N + 1, 0.0);
  std::vector<double> pref_sub;
  std::vector<double> blk_om(K_blk);

  for (int b_rep = 0; b_rep < B; ++b_rep) {
    double b_max = 0.0;
    for (int r = 0; r < d_N; ++r) {
      NumericVector z = Rcpp::rnorm(N);
      pref_full[0] = 0.0;
      for (int i = 0; i < N; ++i) pref_full[i + 1] = pref_full[i] + z[i];

      for (int b = 0; b < K_blk; ++b) {
        int nb = bg.be[b] - bg.bs[b];
        pref_sub.resize(nb + 1);
        double base = pref_full[bg.bs[b]];
        for (int i = 0; i <= nb; ++i) pref_sub[i] = pref_full[bg.bs[b] + i] - base;
        blk_om[b] = est_flattop_gap_lrv_pref(pref_sub, nb, bg.m_blk, bg.L_blk);
      }

      for (int idx = 0; idx < M_grid; ++idx) {
        int s = gs_r[idx];
        int e = ge_r[idx];
        int nI = e - s;

        double om_sq = 0.0;
        int cnt = 0;
        for (int b = 0; b < K_blk; ++b) {
          if (bg.bmid[b] >= static_cast<double>(s) - neigh_pad &&
              bg.bmid[b] <= static_cast<double>(e) + neigh_pad) {
            om_sq += blk_om[b];
            ++cnt;
          }
        }
        if (cnt == 0) {
          for (int b = 0; b < K_blk; ++b) om_sq += blk_om[b];
          cnt = K_blk;
        }
        om_sq /= static_cast<double>(cnt);

        int mI = std::max(bg.m_blk, static_cast<int>(std::floor(2.2 * std::cbrt(static_cast<double>(nI)))));
        int LI = std::max(bg.L_blk, static_cast<int>(std::floor(2.5 * static_cast<double>(mI))));
        if (nI > bg.W_use && 2 * mI + LI < nI - 20) {
          pref_sub.resize(nI + 1);
          double base = pref_full[s];
          for (int i = 0; i <= nI; ++i) pref_sub[i] = pref_full[s + i] - base;
          double om_wide = est_flattop_gap_lrv_pref(pref_sub, nI, mI, LI);
          if (om_wide > om_sq) om_sq = om_wide;
        }
        if (om_sq < omega_floor_sq) om_sq = omega_floor_sq;
        double inv_om = 1.0 / std::sqrt(om_sq);

        int m0 = std::max(1, static_cast<int>(std::ceil(eps0 * static_cast<double>(nI))));
        double sum_I = pref_full[e] - pref_full[s];
        double inv_nI = 1.0 / static_cast<double>(nI);

        for (int k_rel = m0; k_rel <= nI - m0; ++k_rel) {
          int nL = k_rel;
          int nR = nI - k_rel;
          double mean_L = (pref_full[s + k_rel] - pref_full[s]) / static_cast<double>(nL);
          double mean_R = (pref_full[e] - pref_full[s + k_rel]) / static_cast<double>(nR);
          double stat = std::abs(std::sqrt(static_cast<double>(nL) * static_cast<double>(nR) * inv_nI) *
                                 (mean_R - mean_L) * inv_om);
          if (stat > b_max) b_max = stat;
        }
      }
    }
    max_vals[b_rep] = b_max;
  }
  return max_vals;
}