// full_sja_dsmc.cpp
// Direct Stochastic Population-Dynamics (DSMC) simulation of the exact FULL nonlinear
// statistical Jacobi approximation (SJA) update equation Eq. (eqn:FullFlow) of arXiv:2605.05445v2.
//
// Maintains M = N(N+1)/2 independent upper-triangular off-diagonal matrix elements H[0..M-1]
// and N+1 diagonal energies E[0..N]. At each rotation:
//   1. Find the exact largest-magnitude element w = H[idx_max] (non-monotonic w_n ALLOWED!).
//   2. Pick two random distinct diagonal energies E_a, E_b (either stationary Unif[-W/2, W/2]
//      or drawn from the evolving pool E[0..N] and updated by the exact 2x2 rotation!).
//   3. Compute eta = atan2(2*w, E_a - E_b), c = cos(eta/2), s = sin(eta/2).
//   4. Record decimation bin and exact resonance bins (|E_a - E_b| < |w| and <= 2*|w|).
//   5. Set H[idx_max] = 0.
//   6. Draw N-1 random pairs (i1, i2) from [0, M-1] \ {idx_max} and update:
//        (h1, h2) -> (c*h1 + s*h2, c*h2 - s*h1).
//      (This updates exactly 2(N-1) upper-triangular elements = 4(N-1) symmetric entries,
//       reproducing Eq. (eqn:FullFlow) with ZERO discretization/binning bias!)
//
// Uses a bucketed top-element heap (threshold w_thr) for O(log |top|) max lookup and lazy refresh.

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

struct Config {
    std::string mode = "lrp";
    int N = 1024;
    double theta0 = -0.1;
    double W = 1.0;
    double w0 = 1.0;
    double c_sparse = 0.2;
    double hmin_sparse = 1e-6;
    double w_stop = 1e-3;
    int64_t max_steps_per_N = 200;
    int n_real = 8;
    int n_threads = 2;
    bool evolve_E = false;
    bool check_frob = false;
    uint64_t seed = 123456789ULL;
    double rec_ratio = 1.05;
    std::string out_prefix = "dsmc_out";
};

struct HeapItem {
    double val;
    int64_t idx;
    bool operator<(const HeapItem& o) const { return val < o.val; }
};

int main(int argc, char** argv) {
    Config cfg;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << a << "\n"; std::exit(1); }
            return argv[++i];
        };
        if (a == "--mode") cfg.mode = next();
        else if (a == "--N") cfg.N = std::stoi(next());
        else if (a == "--theta0") cfg.theta0 = std::stod(next());
        else if (a == "--W") cfg.W = std::stod(next());
        else if (a == "--w0") cfg.w0 = std::stod(next());
        else if (a == "--c") cfg.c_sparse = std::stod(next());
        else if (a == "--hmin_sparse") cfg.hmin_sparse = std::stod(next());
        else if (a == "--w_stop") cfg.w_stop = std::stod(next());
        else if (a == "--max_steps_per_N") cfg.max_steps_per_N = std::stoll(next());
        else if (a == "--n_real") cfg.n_real = std::stoi(next());
        else if (a == "--threads") cfg.n_threads = std::stoi(next());
        else if (a == "--evolve_E") cfg.evolve_E = (std::stoi(next()) != 0);
        else if (a == "--check_frob") cfg.check_frob = (std::stoi(next()) != 0);
        else if (a == "--seed") cfg.seed = std::stoull(next());
        else if (a == "--rec_ratio") cfg.rec_ratio = std::stod(next());
        else if (a == "--out") cfg.out_prefix = next();
        else { std::cerr << "Unknown arg: " << a << "\n"; return 1; }
    }

    const int N = cfg.N;
    const int64_t M = (int64_t)N * (N + 1) / 2;
    const double lrec = std::log(cfg.rec_ratio);
    const double w_rec_max = 100.0;
    const double w_rec_min = std::max(1e-13, cfg.w_stop * 0.5);
    const int n_rec = static_cast<int>(std::ceil(std::log(w_rec_max / w_rec_min) / lrec));

    auto rec_idx = [&](double w) -> int {
        if (w <= w_rec_min || w >= w_rec_max) return -1;
        int idx = static_cast<int>(std::floor(std::log(w_rec_max / w) / lrec));
        if (idx < 0 || idx >= n_rec) return -1;
        return idx;
    };

    std::vector<std::vector<double>> dec_t(cfg.n_real, std::vector<double>(n_rec, 0.0));
    std::vector<std::vector<double>> res1_t(cfg.n_real, std::vector<double>(n_rec, 0.0));
    std::vector<std::vector<double>> res2_t(cfg.n_real, std::vector<double>(n_rec, 0.0));
    std::vector<std::vector<double>> frob_t(cfg.n_real, std::vector<double>(n_rec, 0.0));
    std::vector<double> max_frob_rel_err(cfg.n_real, 0.0);
    std::vector<int64_t> steps_done(cfg.n_real, 0);
    std::vector<int64_t> up_jumps(cfg.n_real, 0);

    omp_set_num_threads(cfg.n_threads);
    #pragma omp parallel for schedule(dynamic)
    for (int r = 0; r < cfg.n_real; ++r) {
        XoShiRo256ss rng(cfg.seed + 0x123456789ULL * (uint64_t)(r + 1));
        std::vector<double> H(M, 0.0);
        std::vector<double> E(N + 1, 0.0);
        for (int i = 0; i <= N; ++i) E[i] = (rng.uniform() - 0.5) * cfg.W;

        if (cfg.mode == "lrp") {
            double mu = 1.0 - cfg.theta0;
            double hmin_ic = cfg.w0 * std::pow((double)N, -1.0 / mu);
            double norm = 1.0 - std::pow(hmin_ic / cfg.w0, mu);
            for (int64_t k = 0; k < M; ++k) {
                double u = rng.uniform() * norm;
                double val = hmin_ic * std::pow(1.0 - u, -1.0 / mu);
                if (val > cfg.w0) val = cfg.w0;
                H[k] = (rng.next() & 1ULL) ? val : -val;
            }
        } else if (cfg.mode == "lrp_unbounded") {
            double mu = 1.0 - cfg.theta0;
            double hmin_ic = std::pow((double)N, -1.0 / mu);
            for (int64_t k = 0; k < M; ++k) {
                double u = rng.uniform();
                if (u >= 1.0) u = 1.0 - 1e-16;
                double val = hmin_ic * std::pow(1.0 - u, -1.0 / mu);
                H[k] = (rng.next() & 1ULL) ? val : -val;
            }
        } else if (cfg.mode == "sparse") {
            double mu = 1.0 - cfg.theta0;
            double m_tail = (cfg.c_sparse / mu) * (std::pow(cfg.hmin_sparse, -mu) - std::pow(cfg.w0, -mu));
            double p_nz = std::min(1.0, m_tail / (double)N);
            double norm = 1.0 - std::pow(cfg.hmin_sparse / cfg.w0, mu);
            for (int64_t k = 0; k < M; ++k) {
                if (rng.uniform() < p_nz) {
                    double u = rng.uniform() * norm;
                    double val = cfg.hmin_sparse * std::pow(1.0 - u, -1.0 / mu);
                    if (val > cfg.w0) val = cfg.w0;
                    H[k] = (rng.next() & 1ULL) ? val : -val;
                }
            }
        } else if (cfg.mode == "rrg") {
            int64_t n_edges = (int64_t)std::llround(1.5 * (N + 1));
            for (int64_t e = 0; e < n_edges; ++e) {
                int64_t k = rng.rand_idx(M);
                while (H[k] != 0.0) k = rng.rand_idx(M);
                H[k] = 1.0; // or +-1; test both? In Eq. (eqn:FullFlow) sign is +1 or random.
            }
        }

        double frob_sum = 0.0;
        if (cfg.check_frob) {
            for (int64_t k = 0; k < M; ++k) frob_sum += 2.0 * H[k] * H[k];
        }
        double frob_expected = frob_sum;

        // Bucketed max-heap with lazy verification of H[idx]
        std::vector<HeapItem> heap;
        heap.reserve(M / 8 + 1024);
        double w_thr = 0.0;

        auto rebuild_heap = [&]() {
            heap.clear();
            double mx = 0.0;
            for (int64_t k = 0; k < M; ++k) {
                double av = std::fabs(H[k]);
                if (av > mx) mx = av;
            }
            if (mx < cfg.w_stop) { w_thr = cfg.w_stop; return; }
            // Choose w_thr so roughly 1-5% of entries (capped at ~M/16) enter heap
            w_thr = std::max(cfg.w_stop, mx * 0.7);
            for (int64_t k = 0; k < M; ++k) {
                double av = std::fabs(H[k]);
                if (av >= w_thr) heap.push_back({av, k});
            }
            std::make_heap(heap.begin(), heap.end());
        };
        rebuild_heap();

        int64_t max_steps = cfg.max_steps_per_N * (int64_t)N;
        double prev_w = 1e30;
        int64_t step = 0;
        double inv_N = 1.0 / (double)N;
        // Track exact versioned validity: wait, since we update H[i1], H[i2], a stale entry in heap
        // could have |H[idx]| != item.val! Even if |H[idx]| became SMALLER, checking
        // fabs(fabs(H[idx]) - item.val) <= 0 filters it! What if |H[idx]| became LARGER >= w_thr?
        // We ALWAYS push the new larger value when updating, so the max entry will always be valid!
        for (; step < max_steps; ++step) {
            int64_t idx_max = -1;
            double w_abs = 0.0;
            while (true) {
                while (!heap.empty()) {
                    HeapItem top = heap.front();
                    std::pop_heap(heap.begin(), heap.end());
                    heap.pop_back();
                    if (std::fabs(H[top.idx]) == top.val) {
                        idx_max = top.idx;
                        w_abs = top.val;
                        break;
                    }
                }
                if (idx_max >= 0) break;
                rebuild_heap();
                if (heap.empty()) break;
            }
            if (idx_max < 0 || w_abs < cfg.w_stop) break;
            if (w_abs > prev_w * (1.0 + 1e-12)) ++up_jumps[r];
            prev_w = w_abs;

            double w = H[idx_max];
            H[idx_max] = 0.0;

            double Ea, Eb;
            int a = 0, b = 1;
            if (cfg.evolve_E) {
                a = (int)rng.rand_idx(N + 1);
                b = (int)rng.rand_idx(N);
                if (b >= a) ++b;
                Ea = E[a]; Eb = E[b];
            } else {
                Ea = (rng.uniform() - 0.5) * cfg.W;
                Eb = (rng.uniform() - 0.5) * cfg.W;
            }
            double om = Ea - Eb;
            double eta = std::atan2(2.0 * w, om);
            double c = std::cos(0.5 * eta);
            double s = std::sin(0.5 * eta);

            if (cfg.evolve_E) {
                double mid = 0.5 * (Ea + Eb);
                double rad = std::sqrt(0.25 * om * om + w * w);
                if (Ea >= Eb) { E[a] = mid + rad; E[b] = mid - rad; }
                else          { E[a] = mid - rad; E[b] = mid + rad; }
            }

            int ri = rec_idx(w_abs);
            if (ri >= 0) {
                dec_t[r][ri] += inv_N;
                if (std::fabs(om) < w_abs) res1_t[r][ri] += inv_N;
                if (std::fabs(om) <= 2.0 * w_abs) res2_t[r][ri] += inv_N;
                frob_t[r][ri] += inv_N * w_abs * w_abs;
            }
            if (cfg.check_frob) {
                frob_expected -= 2.0 * w_abs * w_abs;
                if ((step & 1023) == 0) {
                    double fs = 0.0;
                    for (int64_t k = 0; k < M; ++k) fs += 2.0 * H[k] * H[k];
                    double err = std::fabs(fs - frob_expected) / std::max(frob_sum, 1e-30);
                    if (err > max_frob_rel_err[r]) max_frob_rel_err[r] = err;
                }
            }

            // Update N-1 random pairs (2(N-1) upper-triangular elements)
            for (int p = 0; p < N - 1; ++p) {
                int64_t i1 = (int64_t)rng.rand_idx(M);
                while (i1 == idx_max) i1 = (int64_t)rng.rand_idx(M);
                int64_t i2 = (int64_t)rng.rand_idx(M);
                while (i2 == idx_max || i2 == i1) i2 = (int64_t)rng.rand_idx(M);
                double h1 = H[i1], h2 = H[i2];
                double nh1 = c * h1 + s * h2;
                double nh2 = c * h2 - s * h1;
                H[i1] = nh1;
                H[i2] = nh2;
                double a1 = std::fabs(nh1), a2 = std::fabs(nh2);
                if (a1 >= w_thr) {
                    heap.push_back({a1, i1});
                    std::push_heap(heap.begin(), heap.end());
                }
                if (a2 >= w_thr) {
                    heap.push_back({a2, i2});
                    std::push_heap(heap.begin(), heap.end());
                }
            }
            // Prevent heap from bloating with stale entries if many elements drop below w_thr
            if ((int64_t)heap.size() > M / 2 + 100000) rebuild_heap();
        }
        steps_done[r] = step;
    }

    // Aggregate and write CSV
    std::ofstream fout(cfg.out_prefix + "_hist.csv");
    fout << "w_mid,w_lo,w_hi,dn_over_N,rho_dec_logw_over_N,dn_res1_over_N,rho_res1_logw_over_N,"
            "dn_res2_over_N,rho_res2_logw_over_N,frob_bin_over_N\n";
    fout << std::setprecision(10);
    double inv_r = 1.0 / cfg.n_real;
    for (int i = 0; i < n_rec; ++i) {
        double w_hi = w_rec_max * std::exp(-i * lrec);
        double w_lo = w_hi / cfg.rec_ratio;
        double w_mid = std::sqrt(w_hi * w_lo);
        double d1 = 0, r1 = 0, r2 = 0, fb = 0;
        for (int r = 0; r < cfg.n_real; ++r) {
            d1 += dec_t[r][i];
            r1 += res1_t[r][i];
            r2 += res2_t[r][i];
            fb += frob_t[r][i];
        }
        d1 *= inv_r; r1 *= inv_r; r2 *= inv_r; fb *= inv_r;
        if (d1 > 0.0) {
            fout << w_mid << "," << w_lo << "," << w_hi << ","
                 << d1 << "," << (2.0 * d1 / lrec) << ","
                 << r1 << "," << (r1 / lrec) << ","
                 << r2 << "," << (r2 / lrec) << ","
                 << fb << "\n";
        }
    }
    int64_t tot_steps = 0, tot_up = 0;
    double worst_err = 0.0;
    for (int r = 0; r < cfg.n_real; ++r) {
        tot_steps += steps_done[r];
        tot_up += up_jumps[r];
        if (max_frob_rel_err[r] > worst_err) worst_err = max_frob_rel_err[r];
    }
    std::ofstream fmeta(cfg.out_prefix + "_meta.txt");
    fmeta << "mode=" << cfg.mode << " N=" << cfg.N << " theta0=" << cfg.theta0
          << " W=" << cfg.W << " w0=" << cfg.w0 << " n_real=" << cfg.n_real
          << " evolve_E=" << cfg.evolve_E << " avg_steps_per_N=" << ((double)tot_steps / cfg.n_real / cfg.N)
          << " avg_up_jumps=" << ((double)tot_up / cfg.n_real)
          << " worst_frob_rel_err=" << worst_err << "\n";
    std::cout << "DONE " << cfg.out_prefix << " avg_steps/N=" << ((double)tot_steps / cfg.n_real / cfg.N)
              << " avg_up_jumps=" << ((double)tot_up / cfg.n_real)
              << " worst_frob_err=" << worst_err << "\n";
    return 0;
}
