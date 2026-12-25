#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>

// Fast 2D spatial branching network simulator with periodic boundary conditions,
// exact Gaussian synaptic kernel, spiral coalescence compensation, simultaneous
// recording of:
//   - full population count A(t)
//   - sparse subsampled spike counts across nested sampling fractions f
//   - 8x8 electrode binary spike raster (single closest neuron per electrode)
//   - 8x8 virtual electrode continuous unfiltered LFP under multiple overlap kernels
//     (no_overlap box, screened 1/r with multiple lambda, unscreened 1/r, Gaussian)
//   - held-out global step+relaxation and localized Gaussian pulse perturbations
//
// Outputs raw binary files into --out_dir for Python analysis (filtering,
// thresholding, avalanches, crackling relation, collapse, MR estimator, ACF,
// DFA, susceptibility, perturbation prediction).

struct SplitMix64 {
    uint64_t x;
    explicit SplitMix64(uint64_t seed) : x(seed) {}
    inline uint64_t next() {
        uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    inline double uniform() {
        return (next() >> 11) * (1.0 / 9007199254740992.0);
    }
    inline int poisson(double lam) {
        if (lam <= 0.0) return 0;
        if (lam < 30.0) {
            double L = std::exp(-lam);
            double p = 1.0;
            int k = 0;
            do { k++; p *= uniform(); } while (p > L);
            return k - 1;
        }
        // Safe exact-sum / PTRS fallback for large lam (avoid exp(-lam) underflow!)
        // For lam >= 30, split into chunks of size 20 or use std::poisson_distribution
        // Wait: Knuth in chunks is exact and deterministic with SplitMix64!
        int total = 0;
        double rem = lam;
        while (rem > 20.0) {
            double L = std::exp(-20.0);
            double p = 1.0;
            int k = 0;
            do { k++; p *= uniform(); } while (p > L);
            total += k - 1;
            rem -= 20.0;
        }
        if (rem > 0.0) {
            double L = std::exp(-rem);
            double p = 1.0;
            int k = 0;
            do { k++; p *= uniform(); } while (p > L);
            total += k - 1;
        }
        return total;
    }
};

struct Offset {
    int dx, dy, d2;
};

struct Config {
    std::string mode = "lattice"; // "lattice" or "quenched_rg"
    int Lg = 200;                 // lattice linear size (N = Lg*Lg), dN = 0.1 mm => L = Lg * 0.1 mm
    double dN = 0.1;              // mm (100 um, density 100/mm^2)
    double sigma = 0.3;           // mm (synaptic Gaussian width, 300 um)
    double dE = 0.5;              // mm (electrode spacing, 500 um)
    double d0 = 0.01;             // mm (dead zone 10 um)
    int nE_side = 8;              // 8x8 = 64 electrodes
    double m = 0.95;              // branching ratio
    double rate_hz = 1.0;         // target stationary rate per neuron (Hz)
    double dt_ms = 2.0;           // time step (ms)
    int T_burn = 5000;
    int T_steps = 100000;
    uint64_t seed = 42;
    std::string out_dir = ".";
    std::string array_span = "local"; // "local" (dE spacing) or "full" (L/nE_side)
    int save_raster = 1;
    int save_lfp = 1;
    int run_perturb = 1;
    int n_trials = 200;
    int T_pre = 100;
    int T_on = 300;
    int T_off = 300;
    double dh_scale = 0.00005;    // additive delta_h per neuron per step (overridden if <= 0)
    int K_rg = 1000;              // for quenched_rg
    std::vector<double> lambdas = {0.05, 0.2, 0.5, 1.0, 2.0, 4.0}; // mm, plus unscreened 1/r
    int save_kernels_idx = -1;    // -1 = all (no_overlap, 6 screened, unscreened, gauss_0.5, gauss_1.0)
    int save_sub_counts = 1;
    int save_single_elec = 1;     // save individual 64-ch traces for selected kernels
};

static inline int wrap(int a, int L) {
    a %= L;
    return (a < 0) ? (a + L) : a;
}

static inline double torus_dist(double dx, double dy, double L) {
    dx = std::fabs(dx);
    dy = std::fabs(dy);
    if (dx > 0.5 * L) dx = L - dx;
    if (dy > 0.5 * L) dy = L - dy;
    return std::sqrt(dx * dx + dy * dy);
}

int main(int argc, char** argv) {
    Config cfg;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next_val = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << a << "\n"; std::exit(1); }
            return argv[++i];
        };
        if (a == "--mode") cfg.mode = next_val();
        else if (a == "--Lg") cfg.Lg = std::stoi(next_val());
        else if (a == "--sigma") cfg.sigma = std::stod(next_val());
        else if (a == "--dE") cfg.dE = std::stod(next_val());
        else if (a == "--m") cfg.m = std::stod(next_val());
        else if (a == "--rate") cfg.rate_hz = std::stod(next_val());
        else if (a == "--dt") cfg.dt_ms = std::stod(next_val());
        else if (a == "--T") cfg.T_steps = std::stoi(next_val());
        else if (a == "--burn") cfg.T_burn = std::stoi(next_val());
        else if (a == "--seed") cfg.seed = std::stoull(next_val());
        else if (a == "--out") cfg.out_dir = next_val();
        else if (a == "--array_span") cfg.array_span = next_val();
        else if (a == "--save_raster") cfg.save_raster = std::stoi(next_val());
        else if (a == "--save_lfp") cfg.save_lfp = std::stoi(next_val());
        else if (a == "--run_perturb") cfg.run_perturb = std::stoi(next_val());
        else if (a == "--n_trials") cfg.n_trials = std::stoi(next_val());
        else if (a == "--T_pre") cfg.T_pre = std::stoi(next_val());
        else if (a == "--T_on") cfg.T_on = std::stoi(next_val());
        else if (a == "--T_off") cfg.T_off = std::stoi(next_val());
        else if (a == "--dh") cfg.dh_scale = std::stod(next_val());
        else if (a == "--save_kernels_idx") cfg.save_kernels_idx = std::stoi(next_val());
        else if (a == "--K_rg") cfg.K_rg = std::stoi(next_val());
        else { std::cerr << "Unknown arg: " << a << "\n"; return 1; }
    }

    const int Lg = cfg.Lg;
    const int N = Lg * Lg;
    const double L = Lg * cfg.dN;
    const int nE_side = cfg.nE_side;
    const int NE = nE_side * nE_side;
    const double dE = (cfg.array_span == "full") ? (L / nE_side) : cfg.dE;

    // Stationary firing probability per step s_bar = rate_hz * (dt_ms/1000)
    // Branching equation: s_bar = m * s_bar + h => h = s_bar * (1 - m)
    const double s_bar = cfg.rate_hz * (cfg.dt_ms * 1e-3);
    const double h0 = (cfg.m < 1.0) ? s_bar * (1.0 - cfg.m) : 0.0;

    std::fprintf(stderr,
        "[sim_branching] mode=%s Lg=%d N=%d L=%.2fmm dE=%.3fmm m=%.5f rate=%.3fHz dt=%.2fms s_bar=%.6f h0=%.8f T=%d burn=%d seed=%llu\n",
        cfg.mode.c_str(), Lg, N, L, dE, cfg.m, cfg.rate_hz, cfg.dt_ms, s_bar, h0, cfg.T_steps, cfg.T_burn,
        (unsigned long long)cfg.seed);

    SplitMix64 rng(cfg.seed);

    // Neuron positions (mm)
    std::vector<double> nx(N), ny(N);
    // Electrode positions (mm), centered on torus with half-cell shift so lattice neurons aren't exactly on electrodes (d >= dN/sqrt(2) = 70.7 um > d0 = 10 um)
    std::vector<double> ex(NE), ey(NE);
    double x0 = 0.5 * L - 0.5 * (nE_side - 1) * dE;
    double y0 = 0.5 * L - 0.5 * (nE_side - 1) * dE;
    for (int iy = 0; iy < nE_side; ++iy) {
        for (int ix = 0; ix < nE_side; ++ix) {
            int k = iy * nE_side + ix;
            ex[k] = x0 + ix * dE;
            ey[k] = y0 + iy * dE;
        }
    }

    if (cfg.mode == "lattice") {
        // Place lattice sites at (i+0.5)*dN; shift electrodes by +0.5*dN if needed so min dist >= 0.05 mm
        for (int iy = 0; iy < Lg; ++iy) {
            for (int ix = 0; ix < Lg; ++ix) {
                int i = iy * Lg + ix;
                nx[i] = ix * cfg.dN;
                ny[i] = iy * cfg.dN;
            }
        }
        // Shift electrode center slightly to avoid landing exactly on a neuron
        double shift_x = 0.5 * cfg.dN - std::fmod(x0, cfg.dN);
        double shift_y = 0.5 * cfg.dN - std::fmod(y0, cfg.dN);
        for (int k = 0; k < NE; ++k) {
            ex[k] = std::fmod(ex[k] + shift_x + L, L);
            ey[k] = std::fmod(ey[k] + shift_y + L, L);
        }
    } else {
        // Random gas with forbidden dead-zone d0 around electrodes (PMC9733887)
        for (int i = 0; i < N; ++i) {
            while (true) {
                double px = rng.uniform() * L;
                double py = rng.uniform() * L;
                bool ok = true;
                for (int k = 0; k < NE; ++k) {
                    if (torus_dist(px - ex[k], py - ey[k], L) < cfg.d0) { ok = false; break; }
                }
                if (ok) { nx[i] = px; ny[i] = py; break; }
            }
        }
    }

    // Closest unique neuron per electrode (grid64 subsampling)
    std::vector<int> elec_neuron(NE, -1);
    std::vector<int> neuron_elec(N, -1);
    {
        std::vector<uint8_t> used(N, 0);
        for (int k = 0; k < NE; ++k) {
            double best_d = 1e30;
            int best_i = -1;
            for (int i = 0; i < N; ++i) {
                if (used[i]) continue;
                double d = torus_dist(nx[i] - ex[k], ny[i] - ey[k], L);
                if (d < best_d) { best_d = d; best_i = i; }
            }
            elec_neuron[k] = best_i;
            neuron_elec[best_i] = k;
            used[best_i] = 1;
        }
    }

    // Nested random subsampling subsets for spike sampling-fraction curve
    // Fractions: 64 (elec), 160, 640, 2560, 16000 (clamped to N)
    std::vector<int> sub_sizes = {64, 160, 640, 2560, 16000};
    for (int &ss : sub_sizes) if (ss > N) ss = N;
    const int n_sub = (int)sub_sizes.size();
    std::vector<int> sub_rank(N, n_sub); // neuron i belongs to subset s iff sub_rank[i] <= s
    {
        std::vector<int> perm(N);
        for (int i = 0; i < N; ++i) perm[i] = i;
        for (int i = N - 1; i > 0; --i) {
            int j = (int)(rng.next() % (uint64_t)(i + 1));
            std::swap(perm[i], perm[j]);
        }
        for (int pos = 0; pos < N; ++pos) {
            for (int s = 0; s < n_sub; ++s) {
                if (pos < sub_sizes[s]) { sub_rank[perm[pos]] = s; break; }
            }
        }
    }

    // Precompute spatial overlap kernels
    // Kernels list:
    //   0: no_overlap (nearest electrode Voronoi tile if within dE/2 in x and y, strictly disjoint!)
    //   1..6: screened 1/r * exp(-r/lambda) / sqrt(r^2 + d0^2) for lambda in cfg.lambdas
    //   7: unscreened 1/sqrt(r^2 + d0^2)
    //   8: gaussian lambda=0.5 mm
    //   9: gaussian lambda=1.0 mm
    //  10: box_local radius = dE/2 (flat weight inside circle, no overlap between adjacent tiles)
    const int n_lam = (int)cfg.lambdas.size();
    const int n_kern = 1 + n_lam + 1 + 2 + 1; // 11 kernels
    std::vector<std::string> kern_names;
    kern_names.push_back("no_overlap");
    for (double lam : cfg.lambdas) {
        char buf[64];
        std::snprintf(buf, sizeof(buf), "screened_%.2f", lam);
        kern_names.push_back(buf);
    }
    kern_names.push_back("unscreened_1r");
    kern_names.push_back("gauss_0.50");
    kern_names.push_back("gauss_1.00");
    kern_names.push_back("screened_0.10"); // replaced below cleanly
    kern_names.back() = "gauss_0.25";

    // Build neuron->electrode weight lookup (for lattice, compute distance table; for general, flat float[N*NE] only if requested)
    // Notice for lattice with N up to 360k, storing dist lookup by (ix, iy) directly is trivial:
    //   weight[k_idx][i * NE + e] would be 11 * 360k * 64 * 4 = 1 GB (too big!).
    // Instead, compute weights on-the-fly from a 1D distance lookup table? Wait: for 320 active neurons/step,
    // computing 64 distances per active neuron is 20k dists, and exp/sqrt takes ~0.1 ms/step => 10 s for 100k steps!
    // Even faster: precompute for each (dx_cell, dy_cell) in [0..Lg/2] x [0..Lg/2] the 11 kernel values!
    // Wait: electrodes in lattice mode sit at half-integer lattice coordinates ex_idx + 0.5, ey_idx + 0.5!
    // So |nx - ex| takes values (m + 0.5) * dN for m = 0..Lg/2!
    // Table size for Lg=600: 301 * 301 * 11 * 4 bytes = 3.9 MB (fits in L3 cache!).
    const bool use_dist_tab = (cfg.mode == "lattice");
    const int halfL = Lg / 2 + 1;
    std::vector<float> dist_tab;
    std::vector<int> e_ix(NE), e_iy(NE);
    std::vector<float> kern_row_sum(n_kern * NE, 0.0f);
    std::vector<float> kern_overlap_factor(n_kern, 0.0f);
    std::vector<double> kern_pair_corr0(n_kern, 0.0); // mean off-diag corr for independent Poisson neurons

    auto eval_kernel = [&](int kid, double r, double dx, double dy) -> double {
        double d0 = cfg.d0;
        if (kid == 0) {
            return (std::fabs(dx) < 0.5 * dE && std::fabs(dy) < 0.5 * dE) ? 1.0 : 0.0;
        } else if (kid >= 1 && kid <= n_lam) {
            double lam = cfg.lambdas[kid - 1];
            return std::exp(-r / lam) / std::sqrt(r * r + d0 * d0);
        } else if (kid == n_lam + 1) {
            return 1.0 / std::sqrt(r * r + d0 * d0);
        } else if (kid == n_lam + 2) {
            return std::exp(-0.5 * (r / 0.5) * (r / 0.5));
        } else if (kid == n_lam + 3) {
            return std::exp(-0.5 * (r / 1.0) * (r / 1.0));
        } else {
            return std::exp(-0.5 * (r / 0.25) * (r / 0.25));
        }
    };

    if (use_dist_tab) {
        // Compute integer cell indices such that ex[k] = (e_ix[k] + 0.5) * dN
        for (int k = 0; k < NE; ++k) {
            e_ix[k] = (int)std::llround(ex[k] / cfg.dN - 0.5);
            e_iy[k] = (int)std::llround(ey[k] / cfg.dN - 0.5);
            e_ix[k] = wrap(e_ix[k], Lg);
            e_iy[k] = wrap(e_iy[k], Lg);
            ex[k] = (e_ix[k] + 0.5) * cfg.dN;
            ey[k] = (e_iy[k] + 0.5) * cfg.dN;
        }
        dist_tab.assign((size_t)n_kern * halfL * halfL, 0.0f);
        for (int kid = 0; kid < n_kern; ++kid) {
            for (int mx = 0; mx < halfL; ++mx) {
                double dx = (mx + 0.5) * cfg.dN;
                for (int my = 0; my < halfL; ++my) {
                    double dy = (my + 0.5) * cfg.dN;
                    double r = std::sqrt(dx * dx + dy * dy);
                    dist_tab[((size_t)kid * halfL + mx) * halfL + my] = (float)eval_kernel(kid, r, dx, dy);
                }
            }
        }
    }

    auto get_w = [&](int kid, int i, int k) -> float {
        if (use_dist_tab) {
            int ix = i % Lg, iy = i / Lg;
            int dx = ix - e_ix[k];
            int dy = iy - e_iy[k];
            // Distance between ix and e_ix + 0.5 on periodic Lg:
            if (dx < 0) dx += Lg;
            if (dx >= Lg) dx -= Lg;
            int mx = (dx <= (Lg - 1) - dx) ? dx : ((Lg - 1) - dx);
            if (dy < 0) dy += Lg;
            if (dy >= Lg) dy -= Lg;
            int my = (dy <= (Lg - 1) - dy) ? dy : ((Lg - 1) - dy);
            return dist_tab[((size_t)kid * halfL + mx) * halfL + my];
        } else {
            double dx = std::fabs(nx[i] - ex[k]);
            double dy = std::fabs(ny[i] - ey[k]);
            if (dx > 0.5 * L) dx = L - dx;
            if (dy > 0.5 * L) dy = L - dy;
            return (float)eval_kernel(kid, std::sqrt(dx * dx + dy * dy), dx, dy);
        }
    };

    std::vector<int> full_kids;
    if (cfg.save_lfp) {
        if (cfg.save_kernels_idx >= 0 && cfg.save_kernels_idx < n_kern) {
            full_kids = {cfg.save_kernels_idx};
        } else {
            full_kids = {0, 2, 3, 4, 5, 7, 8};
        }
    }
    const int n_full = (int)full_kids.size();

    // Fast O(1) lookup for no_overlap (kid=0) and precomputed sum_k G_{ki} for all kernels
    std::vector<int16_t> tile_of(N, -1);
    std::vector<float> g_sum_tab((size_t)n_kern * N, 0.0f);
    std::vector<int> e_ix_v(NE), e_iy_v(NE);
    for (int k = 0; k < NE; ++k) { e_ix_v[k] = e_ix[k]; e_iy_v[k] = e_iy[k]; }

    // Fast inline weight accumulator for a single active neuron on full_kids
    auto accum_lfp_active = [&](int i, int n_full_use, float* lfp_base_ptrs[], float* ssum_out) {
        if (use_dist_tab) {
            int ix = i % Lg, iy = i / Lg;
            int mx_arr[64], my_arr[64];
            for (int k = 0; k < NE; ++k) {
                int dx = ix - e_ix_v[k];
                if (dx < 0) dx += Lg;
                if (dx >= Lg) dx -= Lg;
                int rx = Lg - 1 - dx;
                mx_arr[k] = (dx <= rx) ? dx : rx;
                int dy = iy - e_iy_v[k];
                if (dy < 0) dy += Lg;
                if (dy >= Lg) dy -= Lg;
                int ry = Lg - 1 - dy;
                my_arr[k] = (dy <= ry) ? dy : ry;
            }
            for (int fk = 0; fk < n_full_use; ++fk) {
                int kid = full_kids[fk];
                if (kid == 0) {
                    int16_t tk = tile_of[i];
                    if (tk >= 0) { lfp_base_ptrs[fk][tk] += 1.0f; ssum_out[0] += 1.0f; }
                } else {
                    const float* base = dist_tab.data() + (size_t)kid * halfL * halfL;
                    float* dst = lfp_base_ptrs[fk];
                    float ssum = 0.0f;
                    for (int k = 0; k < NE; ++k) {
                        float w = base[(size_t)mx_arr[k] * halfL + my_arr[k]];
                        dst[k] += w;
                        ssum += w;
                    }
                    ssum_out[kid] += ssum;
                }
            }
        } else {
            for (int fk = 0; fk < n_full_use; ++fk) {
                int kid = full_kids[fk];
                float* dst = lfp_base_ptrs[fk];
                float ssum = 0.0f;
                for (int k = 0; k < NE; ++k) {
                    float w = get_w(kid, i, k);
                    dst[k] += w;
                    ssum += w;
                }
                ssum_out[kid] += ssum;
            }
        }
        // Remaining kernels via O(1) g_sum_tab!
        for (int kid = 0; kid < n_kern; ++kid) {
            bool done = false;
            for (int fk = 0; fk < n_full_use; ++fk) if (full_kids[fk] == kid) { done = true; break; }
            if (!done) ssum_out[kid] += g_sum_tab[(size_t)kid * N + i];
        }
    };

    // Exact analytical overlap statistics for each kernel (for m=0 Poisson baseline!)
    // Compute sum_i g_i^2 / sum_i sum_k G_{ki}^2 and mean pairwise cosine similarity
    // Also save electrode-summed weight g_i = sum_k G_{ki} stats
    std::vector<double> kern_sum_g(n_kern, 0.0), kern_sum_g2(n_kern, 0.0), kern_sum_G2(n_kern, 0.0);
    std::vector<double> kern_diag_corr_nn(n_kern, 0.0); // nearest-neighbor electrode corr at m=0
    std::vector<double> kern_sum_G_per_e(n_kern, 0.0);
    {
        std::vector<double> GG(NE * NE, 0.0);
        for (int kid = 0; kid < n_kern; ++kid) {
            std::fill(GG.begin(), GG.end(), 0.0);
            double sg = 0.0, sg2 = 0.0, sG2 = 0.0;
            for (int i = 0; i < N; ++i) {
                double gi = 0.0;
                double wi[64];
                int nz_idx[64];
                int nnz = 0;
                for (int k = 0; k < NE; ++k) {
                    double w = get_w(kid, i, k);
                    wi[k] = w;
                    if (w != 0.0) {
                        nz_idx[nnz++] = k;
                        gi += w;
                        sG2 += w * w;
                        kern_row_sum[kid * NE + k] += (float)w;
                        if (kid == 0) tile_of[i] = (int16_t)k;
                    }
                }
                g_sum_tab[(size_t)kid * N + i] = (float)gi;
                sg += gi;
                sg2 += gi * gi;
                for (int a = 0; a < nnz; ++a) {
                    int k = nz_idx[a];
                    double wk = wi[k];
                    for (int b = a; b < nnz; ++b) {
                        int l = nz_idx[b];
                        GG[k * NE + l] += wk * wi[l];
                    }
                }
            }
            kern_sum_g[kid] = sg;
            kern_sum_g2[kid] = sg2;
            kern_sum_G2[kid] = sG2;
            kern_sum_G_per_e[kid] = sg / NE;
            kern_overlap_factor[kid] = (sG2 > 0.0) ? (float)(sg2 / sG2) : 0.0f;
            double csum = 0.0;
            int npair = 0;
            for (int k = 0; k < NE; ++k) {
                for (int l = k + 1; l < NE; ++l) {
                    double denom = std::sqrt(GG[k * NE + k] * GG[l * NE + l]);
                    if (denom > 0.0) csum += GG[k * NE + l] / denom;
                    npair++;
                }
            }
            kern_pair_corr0[kid] = csum / npair;
            double d01 = std::sqrt(GG[0] * GG[NE + 1]);
            kern_diag_corr_nn[kid] = (d01 > 0.0) ? (GG[1] / d01) : 0.0;
        }
    }

    // Also compute electrode-averaged spatial filter Fourier modes |g_hat(q)|^2? Better done in Python with exact formula!

    // Precompute spiral offsets for coalescence compensation (lattice mode)
    std::vector<Offset> spiral;
    if (cfg.mode == "lattice") {
        int rmax = std::min(Lg / 2, (int)std::ceil(6.0 * cfg.sigma / cfg.dN));
        for (int dx = -rmax; dx <= rmax; ++dx) {
            for (int dy = -rmax; dy <= rmax; ++dy) {
                int d2 = dx * dx + dy * dy;
                if (d2 <= rmax * rmax) spiral.push_back({dx, dy, d2});
            }
        }
        std::sort(spiral.begin(), spiral.end(), [](const Offset& a, const Offset& b) {
            if (a.d2 != b.d2) return a.d2 < b.d2;
            if (a.dx != b.dx) return a.dx < b.dx;
            return a.dy < b.dy;
        });
    }

    // Build quenched random-gas topology if mode == "quenched_rg" (PMC9733887 replica at N=40000!)
    // Store CSR: off[i..i+1], tgt[e], cdf[e] sorted by distance
    std::vector<int> rg_off;
    std::vector<int> rg_tgt;
    std::vector<float> rg_cdf;
    if (cfg.mode == "quenched_rg") {
        double rho = N / (L * L);
        double dmax = std::sqrt((double)cfg.K_rg / (M_PI * rho));
        // Spatial cell list for fast neighbor discovery
        double cell_sz = std::max(dmax, L / 64.0);
        int nc = std::max(1, (int)std::floor(L / cell_sz));
        cell_sz = L / nc;
        std::vector<std::vector<int>> cells(nc * nc);
        for (int i = 0; i < N; ++i) {
            int cx = std::min(nc - 1, (int)(nx[i] / cell_sz));
            int cy = std::min(nc - 1, (int)(ny[i] / cell_sz));
            cells[cy * nc + cx].push_back(i);
        }
        rg_off.resize(N + 1, 0);
        rg_tgt.reserve((size_t)N * (cfg.K_rg + 20));
        rg_cdf.reserve((size_t)N * (cfg.K_rg + 20));
        double inv2s2 = 0.5 / (cfg.sigma * cfg.sigma);
        std::vector<std::pair<double, int>> nbrs;
        nbrs.reserve(cfg.K_rg + 200);
        int dcell = (int)std::ceil(dmax / cell_sz);
        for (int i = 0; i < N; ++i) {
            nbrs.clear();
            int cx0 = std::min(nc - 1, (int)(nx[i] / cell_sz));
            int cy0 = std::min(nc - 1, (int)(ny[i] / cell_sz));
            for (int oy = -dcell; oy <= dcell; ++oy) {
                int cy = wrap(cy0 + oy, nc);
                for (int ox = -dcell; ox <= dcell; ++ox) {
                    int cx = wrap(cx0 + ox, nc);
                    for (int j : cells[cy * nc + cx]) {
                        if (j == i) continue;
                        double d = torus_dist(nx[j] - nx[i], ny[j] - ny[i], L);
                        if (d <= dmax) nbrs.push_back({d, j});
                    }
                }
            }
            std::sort(nbrs.begin(), nbrs.end());
            double wsum = 0.0;
            for (auto& pr : nbrs) wsum += std::exp(-pr.first * pr.first * inv2s2);
            double c = 0.0;
            for (auto& pr : nbrs) {
                c += std::exp(-pr.first * pr.first * inv2s2) / wsum;
                rg_tgt.push_back(pr.second);
                rg_cdf.push_back((float)c);
            }
            if (!rg_cdf.empty()) rg_cdf.back() = 1.0f;
            rg_off[i + 1] = (int)rg_tgt.size();
        }
        std::fprintf(stderr, "[sim_branching] Built quenched RG graph: avg deg = %.1f, dmax = %.3f mm\n",
                     (double)rg_tgt.size() / N, dmax);
    }

    // Normal Box-Muller helper for lattice Gaussian displacements
    bool has_spare = false;
    double spare = 0.0;
    auto randn = [&]() -> double {
        if (has_spare) { has_spare = false; return spare; }
        double u, v, s;
        do {
            u = 2.0 * rng.uniform() - 1.0;
            v = 2.0 * rng.uniform() - 1.0;
            s = u * u + v * v;
        } while (s >= 1.0 || s == 0.0);
        double mul = std::sqrt(-2.0 * std::log(s) / s);
        spare = v * mul;
        has_spare = true;
        return u * mul;
    };

    // Active-neuron double buffer
    std::vector<int> cur_active, nxt_active;
    cur_active.reserve(4096);
    nxt_active.reserve(4096);
    std::vector<uint8_t> nxt_mark(N, 0);

    // Initialize stationary-like activity
    for (int i = 0; i < N; ++i) {
        if (rng.uniform() < s_bar) cur_active.push_back(i);
    }

    // Step function with optional spatially varying additive drive dh_global or Gaussian pulse
    int64_t total_parent_spikes = 0;
    int64_t total_child_spikes = 0;
    int64_t total_spont_spikes = 0;
    const double sig_cells = cfg.sigma / cfg.dN;

    auto step_network = [&](double h_glob, bool pulse_on, double dh_amp, double w_stim_mm, double cx_mm, double cy_mm, bool track_m) {
        nxt_active.clear();
        // 1. Recurrent activations with coalescence compensation
        for (int src : cur_active) {
            int n_off = rng.poisson(cfg.m);
            if (cfg.mode == "lattice") {
                int sx = src % Lg, sy = src / Lg;
                for (int o = 0; o < n_off; ++o) {
                    int dx = (int)std::llround(randn() * sig_cells);
                    int dy = (int)std::llround(randn() * sig_cells);
                    int tx = wrap(sx + dx, Lg);
                    int ty = wrap(sy + dy, Lg);
                    int tgt = ty * Lg + tx;
                    if (!nxt_mark[tgt]) {
                        nxt_mark[tgt] = 1;
                        nxt_active.push_back(tgt);
                        if (track_m) total_child_spikes++;
                    } else {
                        // Coalescence compensation: nearest quiescent neighbor around target
                        for (const Offset& off : spiral) {
                            int nx2 = wrap(tx + off.dx, Lg);
                            int ny2 = wrap(ty + off.dy, Lg);
                            int t2 = ny2 * Lg + nx2;
                            if (!nxt_mark[t2]) {
                                nxt_mark[t2] = 1;
                                nxt_active.push_back(t2);
                                if (track_m) total_child_spikes++;
                                break;
                            }
                        }
                    }
                }
            } else {
                int beg = rg_off[src], end = rg_off[src + 1];
                int deg = end - beg;
                if (deg <= 0) continue;
                for (int o = 0; o < n_off; ++o) {
                    float u = (float)rng.uniform();
                    auto it = std::lower_bound(rg_cdf.begin() + beg, rg_cdf.begin() + end, u);
                    int pos = (int)(it - rg_cdf.begin());
                    if (pos >= end) pos = end - 1;
                    int tgt = rg_tgt[pos];
                    if (!nxt_mark[tgt]) {
                        nxt_mark[tgt] = 1;
                        nxt_active.push_back(tgt);
                        if (track_m) total_child_spikes++;
                    } else {
                        // Walk forward in distance-sorted neighbor list
                        for (int step = 1; step < deg; ++step) {
                            int p2 = pos + step;
                            if (p2 >= end) p2 = pos - (step - (end - 1 - pos));
                            if (p2 < beg || p2 >= end) continue;
                            int t2 = rg_tgt[p2];
                            if (!nxt_mark[t2]) {
                                nxt_mark[t2] = 1;
                                nxt_active.push_back(t2);
                                if (track_m) total_child_spikes++;
                                break;
                            }
                        }
                    }
                }
            }
        }
        if (track_m) total_parent_spikes += (int64_t)cur_active.size();

        // 2. Spontaneous external drive (Poisson(N * h_glob) random sites!)
        if (h_glob > 0.0) {
            int n_sp = rng.poisson((double)N * h_glob);
            for (int o = 0; o < n_sp; ++o) {
                int i = (int)(rng.next() % (uint64_t)N);
                if (!nxt_mark[i]) {
                    nxt_mark[i] = 1;
                    nxt_active.push_back(i);
                    if (track_m) total_spont_spikes++;
                }
            }
        }

        // 3. Optional localized Gaussian pulse around (cx_mm, cy_mm)
        if (pulse_on && dh_amp > 0.0) {
            // Total expected localized events = dh_amp * 2*pi*w^2 * rho
            double rho = N / (L * L);
            double lam_loc = dh_amp * 2.0 * M_PI * w_stim_mm * w_stim_mm * rho;
            int n_loc = rng.poisson(lam_loc);
            for (int o = 0; o < n_loc; ++o) {
                if (cfg.mode == "lattice") {
                    int tx = wrap((int)std::llround((cx_mm + randn() * w_stim_mm) / cfg.dN), Lg);
                    int ty = wrap((int)std::llround((cy_mm + randn() * w_stim_mm) / cfg.dN), Lg);
                    int i = ty * Lg + tx;
                    if (!nxt_mark[i]) {
                        nxt_mark[i] = 1;
                        nxt_active.push_back(i);
                    }
                } else {
                    // Rejection-free fallback on RG: draw nearest cell or uniform within disk — use lattice-like simple scan of random indices?
                    // For RG we rarely need pulse; sample from whole domain? No, just pick nearest to random Gaussian point via cell not saved, scan small subset or skip.
                    double px = std::fmod(cx_mm + randn() * w_stim_mm + L, L);
                    double py = std::fmod(cy_mm + randn() * w_stim_mm + L, L);
                    double best_d = 1e30; int best_i = 0;
                    for (int t = 0; t < 200; ++t) {
                        int j = (int)(rng.next() % (uint64_t)N);
                        double d = torus_dist(nx[j] - px, ny[j] - py, L);
                        if (d < best_d) { best_d = d; best_i = j; }
                    }
                    if (!nxt_mark[best_i]) { nxt_mark[best_i] = 1; nxt_active.push_back(best_i); }
                }
            }
        }

        // Swap and clear marks
        for (int i : nxt_active) nxt_mark[i] = 0;
        cur_active.swap(nxt_active);
    };

    // Burn-in
    for (int t = 0; t < cfg.T_burn; ++t) {
        step_network(h0, false, 0, 0, 0, 0, false);
    }

    // Main spontaneous recording arrays
    std::vector<int32_t> pop_A(cfg.T_steps, 0);
    std::vector<int32_t> sub_counts((size_t)cfg.T_steps * n_sub, 0);
    std::vector<uint8_t> raster64;
    if (cfg.save_raster) raster64.assign((size_t)cfg.T_steps * NE, 0);

    // Array-summed LFP for ALL 11 kernels: [T_steps * n_kern] float
    std::vector<float> lfp_sum((size_t)cfg.T_steps * n_kern, 0.0f);

    // Per-electrode 64-ch LFP for selected kernels (if save_lfp)
    std::vector<float> lfp_full;
    if (n_full > 0) lfp_full.assign((size_t)n_full * cfg.T_steps * NE, 0.0f);

    // Main loop
    std::vector<float> ssum_tmp(n_kern, 0.0f);
    std::vector<float*> ptrs_tmp(std::max(1, n_full), nullptr);
    for (int t = 0; t < cfg.T_steps; ++t) {
        step_network(h0, false, 0, 0, 0, 0, true);
        pop_A[t] = (int32_t)cur_active.size();

        int sc[5] = {0, 0, 0, 0, 0};
        for (int i : cur_active) {
            int rk = sub_rank[i];
            if (rk < n_sub) sc[rk]++;
            if (cfg.save_raster) {
                int ek = neuron_elec[i];
                if (ek >= 0) raster64[(size_t)t * NE + ek] = 1;
            }
        }
        int cum = 0;
        for (int s = 0; s < n_sub; ++s) {
            cum += sc[s];
            sub_counts[(size_t)t * n_sub + s] = cum;
        }

        if (!cur_active.empty()) {
            std::fill(ssum_tmp.begin(), ssum_tmp.end(), 0.0f);
            for (int fk = 0; fk < n_full; ++fk) {
                ptrs_tmp[fk] = &lfp_full[((size_t)fk * cfg.T_steps + t) * NE];
            }
            for (int i : cur_active) {
                accum_lfp_active(i, n_full, ptrs_tmp.data(), ssum_tmp.data());
            }
            float* lsd = &lfp_sum[(size_t)t * n_kern];
            for (int kid = 0; kid < n_kern; ++kid) lsd[kid] = ssum_tmp[kid];
        }
    }

    double m_hat_true = (total_parent_spikes > 0) ? (double)total_child_spikes / (double)total_parent_spikes : 0.0;
    double mean_A = 0.0;
    for (int t = 0; t < cfg.T_steps; ++t) mean_A += pop_A[t];
    mean_A /= cfg.T_steps;
    std::fprintf(stderr, "[sim_branching] Done spontaneous: mean_A=%.3f (target %.3f), m_hat_true=%.6f (target %.6f), spont_frac=%.5f\n",
                 mean_A, N * s_bar, m_hat_true, cfg.m,
                 (total_child_spikes + total_spont_spikes) > 0 ? (double)total_spont_spikes / (total_child_spikes + total_spont_spikes) : 0.0);

    // Held-out perturbation experiment (independent RNG seed!)
    const int T_pert = cfg.T_pre + cfg.T_on + cfg.T_off;
    double dh_glob = cfg.dh_scale;
    if (dh_glob <= 0.0) {
        // Keep response linear (~10-20% of baseline rate s_bar)
        dh_glob = 0.15 * s_bar * (1.0 - std::min(cfg.m, 0.998));
    }
    std::vector<double> p_glob_A(T_pert, 0.0), p_glob_sub64(T_pert, 0.0), p_glob_sub640(T_pert, 0.0);
    std::vector<double> p_glob_lfp_sum((size_t)T_pert * n_kern, 0.0);
    std::vector<double> p_glob_lfp_e((size_t)T_pert * n_full * NE, 0.0);

    std::vector<double> p_loc_A(T_pert, 0.0), p_loc_r2(T_pert, 0.0), p_loc_sub64(T_pert, 0.0);
    std::vector<double> p_loc_lfp_sum((size_t)T_pert * n_kern, 0.0);
    std::vector<double> p_loc_lfp_e((size_t)T_pert * n_full * NE, 0.0);
    // Localized pulse center = center of electrode array
    double cx_arr = 0.5 * (ex[0] + ex[NE - 1]);
    double cy_arr = 0.5 * (ey[0] + ey[NE - 1]);
    // For localized pulse, inject ~1.5 extra spikes/step at peak center for T_on steps
    double dh_loc = 1.5 / (2.0 * M_PI * 0.2 * 0.2 * (N / (L * L)));

    if (cfg.run_perturb) {
        rng = SplitMix64(cfg.seed ^ 0xA5A5F0F012345678ULL);
        // Save equilibrium snapshot not needed; burn in once then run trials continuously with T_off reset
        cur_active.clear();
        for (int i = 0; i < N; ++i) if (rng.uniform() < s_bar) cur_active.push_back(i);
        for (int t = 0; t < std::max(500, cfg.T_burn / 2); ++t) step_network(h0, false, 0, 0, 0, 0, false);

        // Global step+relaxation trials
        std::vector<float> tmp_buf((size_t)std::max(1, n_full) * NE, 0.0f);
        for (int fk = 0; fk < n_full; ++fk) ptrs_tmp[fk] = &tmp_buf[fk * NE];
        for (int tr = 0; tr < cfg.n_trials; ++tr) {
            for (int t = 0; t < T_pert; ++t) {
                bool on = (t >= cfg.T_pre && t < cfg.T_pre + cfg.T_on);
                step_network(h0 + (on ? dh_glob : 0.0), false, 0, 0, 0, 0, false);
                p_glob_A[t] += cur_active.size();
                int s64 = 0, s640 = 0;
                for (int i : cur_active) {
                    if (neuron_elec[i] >= 0) s64++;
                    if (sub_rank[i] <= 2) s640++;
                }
                p_glob_sub64[t] += s64;
                p_glob_sub640[t] += s640;
                if (!cur_active.empty()) {
                    std::fill(ssum_tmp.begin(), ssum_tmp.end(), 0.0f);
                    std::fill(tmp_buf.begin(), tmp_buf.end(), 0.0f);
                    for (int i : cur_active) accum_lfp_active(i, n_full, ptrs_tmp.data(), ssum_tmp.data());
                    for (int kid = 0; kid < n_kern; ++kid) p_glob_lfp_sum[(size_t)t * n_kern + kid] += ssum_tmp[kid];
                    for (int fk = 0; fk < n_full; ++fk) {
                        double* dst = &p_glob_lfp_e[((size_t)fk * T_pert + t) * NE];
                        const float* src = ptrs_tmp[fk];
                        for (int k = 0; k < NE; ++k) dst[k] += src[k];
                    }
                }
            }
        }
        // Normalize global trials
        double inv_tr = 1.0 / cfg.n_trials;
        for (double& v : p_glob_A) v *= inv_tr;
        for (double& v : p_glob_sub64) v *= inv_tr;
        for (double& v : p_glob_sub640) v *= inv_tr;
        for (double& v : p_glob_lfp_sum) v *= inv_tr;
        for (double& v : p_glob_lfp_e) v *= inv_tr;

        // Localized Gaussian pulse trials (at array center, w = 0.2 mm)
        for (int t = 0; t < std::max(500, cfg.T_burn / 2); ++t) step_network(h0, false, 0, 0, 0, 0, false);
        for (int tr = 0; tr < cfg.n_trials; ++tr) {
            for (int t = 0; t < T_pert; ++t) {
                bool on = (t >= cfg.T_pre && t < cfg.T_pre + cfg.T_on);
                step_network(h0, on, dh_loc, 0.2, cx_arr, cy_arr, false);
                p_loc_A[t] += cur_active.size();
                int s64 = 0;
                double r2s = 0.0;
                for (int i : cur_active) {
                    if (neuron_elec[i] >= 0) s64++;
                    double d = torus_dist(nx[i] - cx_arr, ny[i] - cy_arr, L);
                    r2s += d * d;
                }
                p_loc_sub64[t] += s64;
                p_loc_r2[t] += r2s;
                if (!cur_active.empty()) {
                    std::fill(ssum_tmp.begin(), ssum_tmp.end(), 0.0f);
                    std::fill(tmp_buf.begin(), tmp_buf.end(), 0.0f);
                    for (int i : cur_active) accum_lfp_active(i, n_full, ptrs_tmp.data(), ssum_tmp.data());
                    for (int kid = 0; kid < n_kern; ++kid) p_loc_lfp_sum[(size_t)t * n_kern + kid] += ssum_tmp[kid];
                    for (int fk = 0; fk < n_full; ++fk) {
                        double* dst = &p_loc_lfp_e[((size_t)fk * T_pert + t) * NE];
                        const float* src = ptrs_tmp[fk];
                        for (int k = 0; k < NE; ++k) dst[k] += src[k];
                    }
                }
            }
        }
        for (double& v : p_loc_A) v *= inv_tr;
        for (double& v : p_loc_sub64) v *= inv_tr;
        for (double& v : p_loc_r2) v *= inv_tr;
        for (double& v : p_loc_lfp_sum) v *= inv_tr;
        for (double& v : p_loc_lfp_e) v *= inv_tr;
        std::fprintf(stderr, "[sim_branching] Done perturbations (%d trials each, dh_glob=%.2e, dh_loc=%.2e)\n",
                     cfg.n_trials, dh_glob, dh_loc);
    }

    // Write binary outputs + JSON metadata
    auto write_bin = [&](const std::string& name, const void* ptr, size_t nbytes) {
        std::ofstream ofs(cfg.out_dir + "/" + name, std::ios::binary);
        ofs.write((const char*)ptr, nbytes);
        ofs.close();
    };
    write_bin("pop_A.i32", pop_A.data(), pop_A.size() * sizeof(int32_t));
    write_bin("sub_counts.i32", sub_counts.data(), sub_counts.size() * sizeof(int32_t));
    write_bin("lfp_sum.f32", lfp_sum.data(), lfp_sum.size() * sizeof(float));
    if (cfg.save_raster) write_bin("raster64.u8", raster64.data(), raster64.size());
    if (n_full > 0) write_bin("lfp_full.f32", lfp_full.data(), lfp_full.size() * sizeof(float));
    if (cfg.run_perturb) {
        write_bin("p_glob_A.f64", p_glob_A.data(), p_glob_A.size() * sizeof(double));
        write_bin("p_glob_sub64.f64", p_glob_sub64.data(), p_glob_sub64.size() * sizeof(double));
        write_bin("p_glob_sub640.f64", p_glob_sub640.data(), p_glob_sub640.size() * sizeof(double));
        write_bin("p_glob_lfp_sum.f64", p_glob_lfp_sum.data(), p_glob_lfp_sum.size() * sizeof(double));
        write_bin("p_glob_lfp_e.f64", p_glob_lfp_e.data(), p_glob_lfp_e.size() * sizeof(double));
        write_bin("p_loc_A.f64", p_loc_A.data(), p_loc_A.size() * sizeof(double));
        write_bin("p_loc_r2.f64", p_loc_r2.data(), p_loc_r2.size() * sizeof(double));
        write_bin("p_loc_sub64.f64", p_loc_sub64.data(), p_loc_sub64.size() * sizeof(double));
        write_bin("p_loc_lfp_sum.f64", p_loc_lfp_sum.data(), p_loc_lfp_sum.size() * sizeof(double));
        write_bin("p_loc_lfp_e.f64", p_loc_lfp_e.data(), p_loc_lfp_e.size() * sizeof(double));
    }

    // Write electrode positions
    write_bin("ex.f64", ex.data(), ex.size() * sizeof(double));
    write_bin("ey.f64", ey.data(), ey.size() * sizeof(double));

    // Write JSON metadata
    {
        std::ofstream mf(cfg.out_dir + "/meta.json");
        mf << "{\n";
        mf << "  \"mode\": \"" << cfg.mode << "\",\n";
        mf << "  \"Lg\": " << Lg << ", \"N\": " << N << ", \"L_mm\": " << L << ",\n";
        mf << "  \"dN_mm\": " << cfg.dN << ", \"sigma_mm\": " << cfg.sigma << ", \"dE_mm\": " << dE << ", \"d0_mm\": " << cfg.d0 << ",\n";
        mf << "  \"NE\": " << NE << ", \"nE_side\": " << nE_side << ", \"array_span\": \"" << cfg.array_span << "\",\n";
        mf << "  \"m_target\": " << cfg.m << ", \"m_hat_true\": " << m_hat_true << ",\n";
        mf << "  \"rate_hz\": " << cfg.rate_hz << ", \"dt_ms\": " << cfg.dt_ms << ", \"s_bar\": " << s_bar << ", \"h0\": " << h0 << ",\n";
        mf << "  \"T_steps\": " << cfg.T_steps << ", \"T_burn\": " << cfg.T_burn << ", \"seed\": " << cfg.seed << ",\n";
        mf << "  \"mean_A\": " << mean_A << ",\n";
        mf << "  \"sub_sizes\": [";
        for (int s = 0; s < n_sub; ++s) mf << (s ? "," : "") << sub_sizes[s];
        mf << "],\n";
        mf << "  \"kern_names\": [";
        for (int k = 0; k < n_kern; ++k) mf << (k ? "," : "") << "\"" << kern_names[k] << "\"";
        mf << "],\n";
        mf << "  \"full_kids\": [";
        for (int k = 0; k < n_full; ++k) mf << (k ? "," : "") << full_kids[k];
        mf << "],\n";
        mf << "  \"kern_sum_g\": [";
        for (int k = 0; k < n_kern; ++k) mf << (k ? "," : "") << kern_sum_g[k];
        mf << "],\n";
        mf << "  \"kern_sum_g2\": [";
        for (int k = 0; k < n_kern; ++k) mf << (k ? "," : "") << kern_sum_g2[k];
        mf << "],\n";
        mf << "  \"kern_sum_G2\": [";
        for (int k = 0; k < n_kern; ++k) mf << (k ? "," : "") << kern_sum_G2[k];
        mf << "],\n";
        mf << "  \"kern_overlap_factor\": [";
        for (int k = 0; k < n_kern; ++k) mf << (k ? "," : "") << kern_overlap_factor[k];
        mf << "],\n";
        mf << "  \"kern_pair_corr0\": [";
        for (int k = 0; k < n_kern; ++k) mf << (k ? "," : "") << kern_pair_corr0[k];
        mf << "],\n";
        mf << "  \"kern_diag_corr_nn\": [";
        for (int k = 0; k < n_kern; ++k) mf << (k ? "," : "") << kern_diag_corr_nn[k];
        mf << "],\n";
        mf << "  \"run_perturb\": " << cfg.run_perturb << ", \"n_trials\": " << cfg.n_trials << ",\n";
        mf << "  \"T_pre\": " << cfg.T_pre << ", \"T_on\": " << cfg.T_on << ", \"T_off\": " << cfg.T_off << ",\n";
        mf << "  \"dh_glob\": " << dh_glob << ", \"dh_loc\": " << dh_loc << "\n";
        mf << "}\n";
    }
    return 0;
}
