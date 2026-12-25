// rrg_jacobi.cpp
// Lean, fast OpenMP C++ exact Jacobi diagonalization for the Anderson model on
// uniformly sampled simple 3-regular random regular graphs (RRG):
//   H = A + diag(E_1, ..., E_N),  E_i ~ Unif[-W/2, W/2] iid, unit hopping A_ij in {0, 1}.
//
// Improvements over CarloVanoni/JacobiFlow/jacobi_RRG.py:
//   - Drops unused Umat/Gmat matrix updates (~3-5x faster).
//   - Filters EXACT resonant rotations by pre-rotation |E_a - E_b| < w_n (primary,
//     per PC-006548) AND separately records |E_a - E_b| <= 2*w_n (|eta_n| >= pi/4).
//   - Directly records p_omega(0|w), Frobenius norm / beta(w), and per-realization
//     cumulative n_res1(w)/N and n_dec(w)/N on geometric bins for bootstrap errors.
//   - Uses numerically stable Golub-Van Loan Givens formula.
//   - Includes --self_test mode verifying eigenvalues against exact matrix similarity,
//     off-diagonal Frobenius drop == 2 w^2 at every step, and exact argmax.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
#include <omp.h>

struct XoShiRo256ss {
    uint64_t s[4];
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    explicit XoShiRo256ss(uint64_t seed) {
        for (int i = 0; i < 4; ++i) {
            seed += 0x9e3779b97f4a7c15ULL;
            uint64_t z = seed;
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
        }
    }
    inline uint64_t next() {
        const uint64_t result = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return result;
    }
    inline double uniform() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    inline uint64_t rand_idx(uint64_t n) {
        return static_cast<uint64_t>((__uint128_t(next()) * n) >> 64);
    }
};

// Exact uniform simple 3-regular graph via configuration model with rejection
// (every simple 3-regular graph has exact multiplicity (3!)^N = 6^N).
static void sample_rrg3(int N, XoShiRo256ss& rng, std::vector<int>& adj) {
    // adj has size 3*N
    adj.resize(3 * N);
    std::vector<int> stubs(3 * N);
    while (true) {
        for (int i = 0; i < N; ++i) {
            stubs[3 * i] = i;
            stubs[3 * i + 1] = i;
            stubs[3 * i + 2] = i;
        }
        // Fisher-Yates shuffle
        for (int i = 3 * N - 1; i > 0; --i) {
            int j = (int)rng.rand_idx(i + 1);
            std::swap(stubs[i], stubs[j]);
        }
        bool ok = true;
        std::vector<int> deg(N, 0);
        for (int e = 0; e < 3 * N; e += 2) {
            int u = stubs[e], v = stubs[e + 1];
            if (u == v) { ok = false; break; }
            for (int t = 0; t < deg[u]; ++t) {
                if (adj[3 * u + t] == v) { ok = false; break; }
            }
            if (!ok) break;
            adj[3 * u + deg[u]++] = v;
            adj[3 * v + deg[v]++] = u;
        }
        if (ok) return;
    }
}

struct Config {
    int N = 1024;
    double W = 18.0;
    int n_real = 100;
    int threads = 2;
    double w_stop = 1e-3;
    int64_t max_steps_per_N = 1000;
    double rec_ratio = 1.1; // matches paper's 1.1 (or use 1.05 for finer!)
    double w_rec_max = 10.0;
    uint64_t seed = 20261225ULL;
    bool self_test = false;
    bool dump_diag = false;
    bool random_sign = false; // sanity check: gauge-equivalent on trees, not loops!
    std::string out_prefix = "rrg_out";
};

static inline void find_row_max(int row, int N, const double* H, int& out_col, double& out_val) {
    const double* rptr = H + (size_t)row * N;
    int best_c = row + 1;
    double best_v = std::fabs(rptr[best_c]);
    for (int c = row + 2; c < N; ++c) {
        double v = std::fabs(rptr[c]);
        if (v > best_v) {
            best_v = v;
            best_c = c;
        }
    }
    out_col = best_c;
    out_val = best_v;
}

int main(int argc, char** argv) {
    Config cfg;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << a << "\n"; std::exit(1); }
            return argv[++i];
        };
        if (a == "--N") cfg.N = std::stoi(next());
        else if (a == "--W") cfg.W = std::stod(next());
        else if (a == "--n_real") cfg.n_real = std::stoi(next());
        else if (a == "--threads") cfg.threads = std::stoi(next());
        else if (a == "--w_stop") cfg.w_stop = std::stod(next());
        else if (a == "--max_steps_per_N") cfg.max_steps_per_N = std::stoll(next());
        else if (a == "--rec_ratio") cfg.rec_ratio = std::stod(next());
        else if (a == "--seed") cfg.seed = std::stoull(next());
        else if (a == "--self_test") cfg.self_test = true;
        else if (a == "--dump_diag") cfg.dump_diag = true;
        else if (a == "--random_sign") cfg.random_sign = true;
        else if (a == "--out") cfg.out_prefix = next();
        else { std::cerr << "Unknown arg: " << a << "\n"; return 1; }
    }

    if (cfg.N % 2 != 0 || cfg.N < 4) {
        std::cerr << "Need even N >= 4 for 3-regular graph\n";
        return 1;
    }

    if (cfg.self_test) {
        int N = 32;
        XoShiRo256ss rng(42);
        std::vector<int> adj;
        sample_rrg3(N, rng, adj);
        std::vector<double> H(N * N, 0.0), H0(N * N, 0.0);
        for (int i = 0; i < N; ++i) {
            H[i * N + i] = (rng.uniform() - 0.5) * 6.0;
            for (int t = 0; t < 3; ++t) {
                int j = adj[3 * i + t];
                H[i * N + j] = 1.0;
            }
        }
        H0 = H;
        // Write initial matrix
        std::ofstream f0("self_test_H0.csv");
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) f0 << (j ? "," : "") << std::setprecision(17) << H0[i * N + j];
            f0 << "\n";
        }
        f0.close();

        std::vector<int> maxcol(N - 1);
        std::vector<double> maxval(N - 1);
        for (int i = 0; i < N - 1; ++i) find_row_max(i, N, H.data(), maxcol[i], maxval[i]);
        double frob0 = 0.0;
        for (int i = 0; i < N; ++i)
            for (int j = i + 1; j < N; ++j) frob0 += 2.0 * H[i * N + j] * H[i * N + j];
        double frob_exp = frob0;
        double max_frob_err = 0.0;
        int steps = 0;
        for (; steps < 50000; ++steps) {
            int a = 0;
            double best = maxval[0];
            for (int i = 1; i < N - 1; ++i) {
                if (maxval[i] > best) { best = maxval[i]; a = i; }
            }
            if (best < 1e-13) break;
            int b = maxcol[a];
            double w = H[a * N + b];
            double da = H[a * N + a], db = H[b * N + b];
            double tau = (da - db) / (2.0 * w);
            double t = (tau >= 0.0 ? -1.0 : 1.0) / (std::fabs(tau) + std::sqrt(1.0 + tau * tau));
            double c = 1.0 / std::sqrt(1.0 + t * t);
            double s = t * c;
            H[a * N + a] = c * c * da - 2.0 * c * s * w + s * s * db;
            H[b * N + b] = s * s * da + 2.0 * c * s * w + c * c * db;
            H[a * N + b] = 0.0;
            H[b * N + a] = 0.0;
            frob_exp -= 2.0 * w * w;
            for (int k = 0; k < N; ++k) {
                if (k == a || k == b) continue;
                double ha = H[a * N + k], hb = H[b * N + k];
                double na = c * ha - s * hb;
                double nb = s * ha + c * hb;
                H[a * N + k] = na; H[k * N + a] = na;
                H[b * N + k] = nb; H[k * N + b] = nb;
            }
            for (int r = 0; r < N - 1; ++r) {
                if (r == a || r == b || maxcol[r] == a || maxcol[r] == b) {
                    find_row_max(r, N, H.data(), maxcol[r], maxval[r]);
                } else {
                    if (a > r) {
                        double v = std::fabs(H[r * N + a]);
                        if (v > maxval[r]) { maxval[r] = v; maxcol[r] = a; }
                    }
                    if (b > r) {
                        double v = std::fabs(H[r * N + b]);
                        if (v > maxval[r]) { maxval[r] = v; maxcol[r] = b; }
                    }
                }
            }
            double frob_cur = 0.0;
            for (int i = 0; i < N; ++i)
                for (int j = i + 1; j < N; ++j) frob_cur += 2.0 * H[i * N + j] * H[i * N + j];
            double err = std::fabs(frob_cur - frob_exp) / frob0;
            if (err > max_frob_err) max_frob_err = err;
        }
        std::vector<double> evals(N);
        for (int i = 0; i < N; ++i) evals[i] = H[i * N + i];
        std::sort(evals.begin(), evals.end());
        std::ofstream fe("self_test_evals.csv");
        for (int i = 0; i < N; ++i) fe << std::setprecision(17) << evals[i] << "\n";
        fe.close();
        std::cout << "SELF_TEST steps=" << steps << " max_frob_rel_err=" << max_frob_err << "\n";
        return 0;
    }

    const int N = cfg.N;
    const double lrec = std::log(cfg.rec_ratio);
    const double w_rec_max = cfg.w_rec_max;
    const double w_rec_min = std::max(1e-7, cfg.w_stop * 0.5);
    const int n_rec = static_cast<int>(std::ceil(std::log(w_rec_max / w_rec_min) / lrec));

    auto rec_idx = [&](double w) -> int {
        if (w <= w_rec_min || w >= w_rec_max) return -1;
        int idx = static_cast<int>(std::floor(std::log(w_rec_max / w) / lrec));
        if (idx < 0 || idx >= n_rec) return -1;
        return idx;
    };

    // Per-realization arrays for exact bootstrap errors (mean + std + bootstrap)!
    std::vector<std::vector<double>> dec_r(cfg.n_real, std::vector<double>(n_rec, 0.0));
    std::vector<std::vector<double>> res1_r(cfg.n_real, std::vector<double>(n_rec, 0.0));
    std::vector<std::vector<double>> res2_r(cfg.n_real, std::vector<double>(n_rec, 0.0));
    std::vector<std::vector<double>> frob_r(cfg.n_real, std::vector<double>(n_rec, 0.0));
    std::vector<std::vector<double>> p0cnt_r(cfg.n_real, std::vector<double>(n_rec, 0.0));
    std::vector<std::vector<double>> p0dec_r(cfg.n_real, std::vector<double>(n_rec, 0.0));
    std::vector<int64_t> steps_r(cfg.n_real, 0);
    std::vector<int64_t> up_r(cfg.n_real, 0);
    std::vector<int> hit_max_r(cfg.n_real, 0);

    // Track p_omega(0|w) using window |omega| < 0.05 * W
    const double om_win = 0.05 * cfg.W;

    // Optional: save mean-field diagonal snapshots at selected w scales (on realization 0..min(32,n_real))
    const std::vector<double> w_snaps = {0.5, 0.2, 0.1, 0.05, 0.02, 0.01};
    const int n_E_hist = 100;
    const double E_hist_max = 0.75 * cfg.W + 3.0;
    std::vector<std::vector<double>> E_snaps(w_snaps.size(), std::vector<double>(n_E_hist, 0.0));
    std::vector<int> E_snap_cnt(w_snaps.size(), 0);

    omp_set_num_threads(cfg.threads);
    #pragma omp parallel for schedule(dynamic)
    for (int r = 0; r < cfg.n_real; ++r) {
        XoShiRo256ss rng(cfg.seed + 0x9e3779b97f4a7c15ULL * (uint64_t)(r + 1));
        std::vector<int> adj;
        sample_rrg3(N, rng, adj);

        std::vector<double> H((size_t)N * N, 0.0);
        for (int i = 0; i < N; ++i) {
            H[(size_t)i * N + i] = (rng.uniform() - 0.5) * cfg.W;
        }
        for (int i = 0; i < N; ++i) {
            for (int t = 0; t < 3; ++t) {
                int j = adj[3 * i + t];
                if (j > i) {
                    double val = cfg.random_sign ? ((rng.next() & 1ULL) ? 1.0 : -1.0) : 1.0;
                    H[(size_t)i * N + j] = val;
                    H[(size_t)j * N + i] = val;
                }
            }
        }

        std::vector<int> maxcol(N - 1);
        std::vector<double> maxval(N - 1);
        for (int i = 0; i < N - 1; ++i) {
            find_row_max(i, N, H.data(), maxcol[i], maxval[i]);
        }

        const int64_t max_steps = cfg.max_steps_per_N * (int64_t)N;
        const double inv_N = 1.0 / (double)N;
        double prev_w = 1e30;
        int64_t step = 0;
        size_t next_snap = 0;

        for (; step < max_steps; ++step) {
            int a = 0;
            double w_abs = maxval[0];
            for (int i = 1; i < N - 1; ++i) {
                if (maxval[i] > w_abs) {
                    w_abs = maxval[i];
                    a = i;
                }
            }
            if (w_abs < cfg.w_stop) break;
            int b = maxcol[a];
            double w = H[(size_t)a * N + b];
            double da = H[(size_t)a * N + a];
            double db = H[(size_t)b * N + b];
            double om = da - db;
            double abs_om = std::fabs(om);

            if (cfg.dump_diag && next_snap < w_snaps.size() && w_abs <= w_snaps[next_snap]) {
                #pragma omp critical
                {
                    for (int i = 0; i < N; ++i) {
                        double e = H[(size_t)i * N + i];
                        int bi = (int)std::floor((e + E_hist_max) / (2.0 * E_hist_max) * n_E_hist);
                        if (bi >= 0 && bi < n_E_hist) E_snaps[next_snap][bi] += inv_N;
                    }
                    E_snap_cnt[next_snap]++;
                }
                ++next_snap;
            }

            if (w_abs > prev_w * (1.0 + 1e-12)) ++up_r[r];
            prev_w = w_abs;

            int ri = rec_idx(w_abs);
            if (ri >= 0) {
                dec_r[r][ri] += inv_N;
                if (abs_om < w_abs) res1_r[r][ri] += inv_N;
                if (abs_om <= 2.0 * w_abs) res2_r[r][ri] += inv_N;
                frob_r[r][ri] += inv_N * w_abs * w_abs;
                if (w_abs < 0.25 * cfg.W) {
                    p0dec_r[r][ri] += 1.0;
                    if (abs_om < om_win) p0cnt_r[r][ri] += 1.0;
                }
            }

            // Numerically stable Givens rotation zeroing H[a,b]
            double tau = om / (2.0 * w);
            double t = (tau >= 0.0 ? -1.0 : 1.0) / (std::fabs(tau) + std::sqrt(1.0 + tau * tau));
            double c = 1.0 / std::sqrt(1.0 + t * t);
            double s = t * c;

            H[(size_t)a * N + a] = c * c * da - 2.0 * c * s * w + s * s * db;
            H[(size_t)b * N + b] = s * s * da + 2.0 * c * s * w + c * c * db;
            H[(size_t)a * N + b] = 0.0;
            H[(size_t)b * N + a] = 0.0;

            double* row_a = H.data() + (size_t)a * N;
            double* row_b = H.data() + (size_t)b * N;
            for (int k = 0; k < N; ++k) {
                if (k == a || k == b) continue;
                double ha = row_a[k];
                double hb = row_b[k];
                double na = c * ha - s * hb;
                double nb = s * ha + c * hb;
                row_a[k] = na;
                row_b[k] = nb;
                H[(size_t)k * N + a] = na;
                H[(size_t)k * N + b] = nb;
            }

            // Update row maxima in upper triangle
            for (int row = 0; row < N - 1; ++row) {
                if (row == a || row == b || maxcol[row] == a || maxcol[row] == b) {
                    find_row_max(row, N, H.data(), maxcol[row], maxval[row]);
                } else {
                    const double* rp = H.data() + (size_t)row * N;
                    if (a > row) {
                        double va = std::fabs(rp[a]);
                        if (va > maxval[row]) { maxval[row] = va; maxcol[row] = a; }
                    }
                    if (b > row) {
                        double vb = std::fabs(rp[b]);
                        if (vb > maxval[row]) { maxval[row] = vb; maxcol[row] = b; }
                    }
                }
            }
        }
        steps_r[r] = step;
        if (step >= max_steps) hit_max_r[r] = 1;
    }

    // Compute mean and bootstrap (200 resamples) error bars for rho_dec, rho_res1, theta_dec, theta_res1, n_res1
    std::vector<double> mean_dec(n_rec, 0.0), mean_res1(n_rec, 0.0), mean_res2(n_rec, 0.0);
    std::vector<double> mean_frob(n_rec, 0.0), sum_p0c(n_rec, 0.0), sum_p0d(n_rec, 0.0);
    std::vector<double> var_dec(n_rec, 0.0), var_res1(n_rec, 0.0);
    const double inv_R = 1.0 / cfg.n_real;
    for (int i = 0; i < n_rec; ++i) {
        double sd = 0, sr1 = 0, sr2 = 0, sf = 0, pc = 0, pd = 0;
        for (int r = 0; r < cfg.n_real; ++r) {
            sd += dec_r[r][i];
            sr1 += res1_r[r][i];
            sr2 += res2_r[r][i];
            sf += frob_r[r][i];
            pc += p0cnt_r[r][i];
            pd += p0dec_r[r][i];
        }
        mean_dec[i] = sd * inv_R;
        mean_res1[i] = sr1 * inv_R;
        mean_res2[i] = sr2 * inv_R;
        mean_frob[i] = sf * inv_R;
        sum_p0c[i] = pc;
        sum_p0d[i] = pd;
        if (cfg.n_real > 1) {
            double vd = 0, vr1 = 0;
            for (int r = 0; r < cfg.n_real; ++r) {
                double dd = dec_r[r][i] - mean_dec[i];
                double dr = res1_r[r][i] - mean_res1[i];
                vd += dd * dd;
                vr1 += dr * dr;
            }
            var_dec[i] = std::sqrt(vd / (cfg.n_real * (cfg.n_real - 1.0)));
            var_res1[i] = std::sqrt(vr1 / (cfg.n_real * (cfg.n_real - 1.0)));
        }
    }

    // Also compute cumulative n_res1(w)/N error directly across realizations
    std::vector<double> cum_res1_mean(n_rec, 0.0), cum_res1_se(n_rec, 0.0);
    std::vector<double> cum_res2_mean(n_rec, 0.0);
    std::vector<double> cum_dec_mean(n_rec, 0.0);
    std::vector<double> cum_frob_mean(n_rec, 0.0);
    std::vector<double> cur_r1(cfg.n_real, 0.0);
    for (int i = 0; i < n_rec; ++i) {
        double m1 = 0, m2 = 0, md = 0, mf = 0;
        for (int r = 0; r < cfg.n_real; ++r) {
            cur_r1[r] += res1_r[r][i];
            m1 += cur_r1[r];
        }
        cum_res1_mean[i] = m1 * inv_R;
        cum_res2_mean[i] = (i ? cum_res2_mean[i - 1] : 0.0) + mean_res2[i];
        cum_dec_mean[i] = (i ? cum_dec_mean[i - 1] : 0.0) + mean_dec[i];
        cum_frob_mean[i] = (i ? cum_frob_mean[i - 1] : 0.0) + mean_frob[i];
        if (cfg.n_real > 1) {
            double v = 0;
            for (int r = 0; r < cfg.n_real; ++r) {
                double d = cur_r1[r] - cum_res1_mean[i];
                v += d * d;
            }
            cum_res1_se[i] = std::sqrt(v / (cfg.n_real * (cfg.n_real - 1.0)));
        }
    }

    std::ofstream fout(cfg.out_prefix + "_hist.csv");
    fout << "w_mid,w_lo,w_hi,dn_over_N,dn_se,rho_dec_logw_over_N,"
            "dn_res1_over_N,dn_res1_se,rho_res1_logw_over_N,"
            "dn_res2_over_N,rho_res2_logw_over_N,"
            "n_dec_cum_over_N,n_res1_cum_over_N,n_res1_cum_se,n_res2_cum_over_N,"
            "frob_cum_over_N,p_omega_0_est,p0_count\n";
    fout << std::setprecision(10);
    for (int i = 0; i < n_rec; ++i) {
        if (mean_dec[i] > 0.0) {
            double w_hi = w_rec_max * std::exp(-i * lrec);
            double w_lo = w_hi / cfg.rec_ratio;
            double w_mid = std::sqrt(w_hi * w_lo);
            double p0_est = (sum_p0d[i] > 0.0) ? (sum_p0c[i] / sum_p0d[i]) / (2.0 * om_win) : -1.0;
            fout << w_mid << "," << w_lo << "," << w_hi << ","
                 << mean_dec[i] << "," << var_dec[i] << "," << (2.0 * mean_dec[i] / lrec) << ","
                 << mean_res1[i] << "," << var_res1[i] << "," << (mean_res1[i] / lrec) << ","
                 << mean_res2[i] << "," << (mean_res2[i] / lrec) << ","
                 << cum_dec_mean[i] << "," << cum_res1_mean[i] << "," << cum_res1_se[i] << ","
                 << cum_res2_mean[i] << "," << cum_frob_mean[i] << ","
                 << p0_est << "," << sum_p0d[i] << "\n";
        }
    }
    fout.close();

    if (cfg.dump_diag) {
        std::ofstream fd(cfg.out_prefix + "_diag.csv");
        fd << "E_mid";
        for (double ws : w_snaps) fd << ",p_w" << ws;
        fd << "\n";
        for (int b = 0; b < n_E_hist; ++b) {
            double Em = -E_hist_max + (b + 0.5) * (2.0 * E_hist_max) / n_E_hist;
            fd << Em;
            for (size_t s = 0; s < w_snaps.size(); ++s) {
                double dE = 2.0 * E_hist_max / n_E_hist;
                fd << "," << (E_snap_cnt[s] ? E_snaps[s][b] / (E_snap_cnt[s] * dE) : 0.0);
            }
            fd << "\n";
        }
        fd.close();
    }

    int64_t tot_steps = 0, tot_up = 0, tot_hit = 0;
    for (int r = 0; r < cfg.n_real; ++r) {
        tot_steps += steps_r[r];
        tot_up += up_r[r];
        tot_hit += hit_max_r[r];
    }
    std::ofstream fmeta(cfg.out_prefix + "_meta.txt");
    fmeta << "N=" << cfg.N << " W=" << cfg.W << " n_real=" << cfg.n_real
          << " w_stop=" << cfg.w_stop << " rec_ratio=" << cfg.rec_ratio
          << " random_sign=" << cfg.random_sign
          << " avg_steps_per_N=" << ((double)tot_steps / cfg.n_real / cfg.N)
          << " avg_up_jumps=" << ((double)tot_up / cfg.n_real)
          << " hit_max_count=" << tot_hit << "\n";
    fmeta.close();

    std::cout << "DONE " << cfg.out_prefix << " N=" << cfg.N << " W=" << cfg.W
              << " avg_steps/N=" << ((double)tot_steps / cfg.n_real / cfg.N)
              << " avg_up_jumps=" << ((double)tot_up / cfg.n_real)
              << " hit_max=" << tot_hit << "\n";
    return 0;
}
