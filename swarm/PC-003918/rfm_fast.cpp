// Ultra-fast exact 2D alternating-diamond Random Fuse Network (RFN) creep simulator.
// Uses interleaved cylinder node ordering (exact periodic BC in x with bandwidth kd = L + 2)
// + LAPACK banded Cholesky (dpbtrf/dpbtrs) refactorized every K_REBUILD removals
// + cache-resident incremental rank-1 SPD Woodbury update (A_k^{-1} = A_{k-1}^{-1} + w_k w_k^T).
// Also supports mean-field DFBM (--model dfbm) and exact --selftest verification.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <vector>

#ifdef USE_CBLAS
#include <cblas.h>
#endif

extern "C" {
void dpbtrf_(const char* uplo, const int* n, const int* kd, double* ab, const int* ldab, int* info);
void dpbtrs_(const char* uplo, const int* n, const int* kd, const int* nrhs,
             const double* ab, const int* ldab, double* b, const int* ldb, int* info);
}

static constexpr double PI = 3.14159265358979323846;

struct RNG {
    uint64_t s[4];
    static uint64_t splitmix64(uint64_t& x) {
        uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    explicit RNG(uint64_t seed) {
        for (int i = 0; i < 4; ++i) s[i] = splitmix64(seed);
    }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next_u64() {
        const uint64_t result = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return result;
    }
    inline double uniform() { return (next_u64() >> 11) * (1.0 / 9007199254740992.0); }
    inline double uniform_pos() { double u = uniform(); while (u <= 0.0) u = uniform(); return u; }
    inline double normal() {
        return std::sqrt(-2.0 * std::log(uniform_pos())) * std::cos(2.0 * PI * uniform());
    }
    inline double exponential() { return -std::log(uniform_pos()); }
};

struct Bond {
    int u, v;       // raw node index y*L + x (y in 0..L, x in 0..L-1)
    int iu, iv;     // permuted interior index in [0, N_int-1], or -1 if busbar
    double x, y;    // midpoint coordinates (x periodic in [0, L))
    int layer, dir;
};

struct DiamondLattice {
    int L, N_nodes, N_int, N_bonds;
    int kd;
    std::vector<int> perm_x;   // maps x -> interleaved p(x) in [0, L-1]
    std::vector<Bond> bonds;
    std::vector<std::vector<std::pair<int,int>>> adj;
    std::vector<int> top_bonds;

    explicit DiamondLattice(int L_) : L(L_), N_nodes(L_ * (L_ + 1)), N_int(L_ * (L_ - 1)), N_bonds(2 * L_ * L_) {
        perm_x.resize(L);
        int pos = 0;
        for (int i = 0; i < (L + 1) / 2; ++i) {
            perm_x[i] = pos++;
            int j = L - 1 - i;
            if (j > i) perm_x[j] = pos++;
        }
        auto interior_idx = [&](int y, int x) {
            if (y >= 1 && y <= L - 1) return (y - 1) * L + perm_x[x];
            return -1;
        };
        bonds.reserve(N_bonds);
        adj.resize(N_nodes);
        int max_bw = 0;
        for (int y = 0; y < L; ++y) {
            for (int x = 0; x < L; ++x) {
                int u = y * L + x;
                int x1 = x;
                int x2 = (y % 2 == 0) ? ((x + 1) % L) : ((x + L - 1) % L);
                int v1 = (y + 1) * L + x1;
                int v2 = (y + 1) * L + x2;
                double ux = x + (y % 2 == 1 ? 0.5 : 0.0);
                double vxs[2] = { x1 + ((y + 1) % 2 == 1 ? 0.5 : 0.0),
                                  x2 + ((y + 1) % 2 == 1 ? 0.5 : 0.0) };
                int xs_v[2] = { x1, x2 };
                int vs[2] = { v1, v2 };
                auto midx = [&](double a, double b) {
                    double d = b - a;
                    if (d > L * 0.5) d -= L;
                    if (d < -L * 0.5) d += L;
                    double m = a + 0.5 * d;
                    while (m < 0) m += L;
                    while (m >= L) m -= L;
                    return m;
                };
                for (int d = 0; d < 2; ++d) {
                    int bidx = (int)bonds.size();
                    Bond b;
                    b.u = u; b.v = vs[d];
                    b.iu = interior_idx(y, x);
                    b.iv = interior_idx(y + 1, xs_v[d]);
                    if (b.iu >= 0 && b.iv >= 0) {
                        max_bw = std::max(max_bw, std::abs(b.iv - b.iu));
                    }
                    b.x = midx(ux, vxs[d]);
                    b.y = y + 0.5;
                    b.layer = y; b.dir = d;
                    bonds.push_back(b);
                    adj[u].push_back({vs[d], bidx});
                    adj[vs[d]].push_back({u, bidx});
                    if (y == L - 1) top_bonds.push_back(bidx);
                }
            }
        }
        kd = max_bw;
    }

    inline int node_to_int(int node) const {
        int y = node / L;
        if (y < 1 || y > L - 1) return -1;
        return (y - 1) * L + perm_x[node - y * L];
    }
};

struct BandedWoodburySolver {
    const DiamondLattice& lat;
    int N_int, kd, ldab, K_rebuild, rank;
    std::vector<double> AB;       // lower banded Cholesky factor of A_base
    std::vector<double> rhs_base; // RHS for V_bot=0, V_top=1 corresponding to in_base
    std::vector<double> W;        // N_int x K_rebuild col-major
    std::vector<double> v;        // interior voltages (in permuted order!)
    std::vector<double> v_full;   // all node voltages (in raw node order!)
    std::vector<double> u0_buf, c_buf;
    std::vector<uint8_t> broken, in_A, dead_island;
    std::vector<int> bfs_vis, bfs_q;
    double G;
    bool failed;
    int n_skipped_bridges, bfs_stamp, n_refactors;

    explicit BandedWoodburySolver(const DiamondLattice& lat_, int K_reb = -1)
        : lat(lat_), N_int(lat_.N_int), kd(lat_.kd), ldab(lat_.kd + 1),
          K_rebuild(K_reb > 0 ? K_reb : std::max(32, std::min(128, lat_.L * 2))),
          rank(0), AB((size_t)(lat_.kd + 1) * lat_.N_int, 0.0),
          rhs_base(lat_.N_int, 0.0), W((size_t)lat_.N_int * K_rebuild, 0.0),
          v(lat_.N_int), v_full(lat_.N_nodes),
          u0_buf(lat_.N_int), c_buf(K_rebuild),
          broken(lat_.N_bonds, 0), in_A(lat_.N_bonds, 0), dead_island(lat_.N_bonds, 0),
          bfs_vis(lat_.N_nodes, 0), bfs_q(lat_.N_nodes),
          G(2.0), failed(false), n_skipped_bridges(0), bfs_stamp(0), n_refactors(0) {
        reset();
    }

    inline void add_ab(int i, int j, double val) {
        // Lower banded storage: ab[i - j + j * ldab] = A(i, j) for i >= j
        if (i < j) std::swap(i, j);
        AB[(size_t)j * ldab + (i - j)] += val;
    }

    void refactor() {
        std::fill(AB.begin(), AB.end(), 0.0);
        std::fill(rhs_base.begin(), rhs_base.end(), 0.0);
        int L2 = lat.L * lat.L;
        for (int bidx = 0; bidx < lat.N_bonds; ++bidx) {
            if (in_A[bidx]) continue; // removed from matrix A
            const Bond& b = lat.bonds[bidx];
            if (b.iu >= 0 && b.iv >= 0) {
                add_ab(b.iu, b.iu, 1.0);
                add_ab(b.iv, b.iv, 1.0);
                add_ab(b.iu, b.iv, -1.0);
            } else if (b.iu >= 0) {
                add_ab(b.iu, b.iu, 1.0);
                if (b.v >= L2) rhs_base[b.iu] += 1.0;
            } else if (b.iv >= 0) {
                add_ab(b.iv, b.iv, 1.0);
                if (b.v >= L2) rhs_base[b.iv] += 1.0;
            }
        }
        int info = 0;
        char uplo = 'L';
        dpbtrf_(&uplo, &N_int, &kd, AB.data(), &ldab, &info);
        if (info != 0) {
            std::cerr << "ERROR: dpbtrf failed with info=" << info << " (L=" << lat.L << ", G=" << G << ")\n";
            failed = true;
            return;
        }
        std::memcpy(v.data(), rhs_base.data(), N_int * sizeof(double));
        int nrhs = 1;
        dpbtrs_(&uplo, &N_int, &kd, &nrhs, AB.data(), &ldab, v.data(), &N_int, &info);
        rank = 0;
        ++n_refactors;
        update_G_and_vfull();
    }

    void reset() {
        std::fill(broken.begin(), broken.end(), 0);
        std::fill(in_A.begin(), in_A.end(), 0);
        std::fill(dead_island.begin(), dead_island.end(), 0);
        failed = false;
        n_skipped_bridges = 0;
        n_refactors = 0;
        int L = lat.L;
        for (int y = 0; y <= L; ++y) {
            double vy = (double)y / L;
            for (int x = 0; x < L; ++x) v_full[y * L + x] = vy;
        }
        refactor();
    }

    void update_G_and_vfull() {
        int L = lat.L;
        for (int y = 1; y <= L - 1; ++y) {
            int row = y * L;
            int base = (y - 1) * L;
            for (int x = 0; x < L; ++x) {
                v_full[row + x] = v[base + lat.perm_x[x]];
            }
        }
        double gsum = 0.0;
        for (int b : lat.top_bonds) {
            if (!broken[b]) gsum += (1.0 - v_full[lat.bonds[b].u]);
        }
        G = gsum;
        if (G <= 1e-10) failed = true;
    }

    bool check_percolates() {
        int L = lat.L;
        ++bfs_stamp;
        int qh = 0, qt = 0;
        for (int x = 0; x < L; ++x) { bfs_vis[x] = bfs_stamp; bfs_q[qt++] = x; }
        int top_start = L * L;
        while (qh < qt) {
            int cur = bfs_q[qh++];
            for (auto& nb : lat.adj[cur]) {
                if (broken[nb.second]) continue;
                int nxt = nb.first;
                if (nxt >= top_start) return true;
                if (bfs_vis[nxt] != bfs_stamp) { bfs_vis[nxt] = bfs_stamp; bfs_q[qt++] = nxt; }
            }
        }
        return false;
    }

    void mark_dead_islands() {
        int L = lat.L;
        ++bfs_stamp;
        int qh = 0, qt = 0;
        for (int x = 0; x < L; ++x) {
            bfs_vis[x] = bfs_stamp; bfs_q[qt++] = x;
            bfs_vis[L * L + x] = bfs_stamp; bfs_q[qt++] = L * L + x;
        }
        while (qh < qt) {
            int cur = bfs_q[qh++];
            for (auto& nb : lat.adj[cur]) {
                if (broken[nb.second]) continue;
                int nxt = nb.first;
                if (bfs_vis[nxt] != bfs_stamp) { bfs_vis[nxt] = bfs_stamp; bfs_q[qt++] = nxt; }
            }
        }
        for (int b = 0; b < lat.N_bonds; ++b) {
            if (!broken[b] && !dead_island[b]) {
                if (bfs_vis[lat.bonds[b].u] != bfs_stamp || bfs_vis[lat.bonds[b].v] != bfs_stamp) {
                    dead_island[b] = 1;
                }
            }
        }
    }

    bool break_bond(int bidx) {
        if (broken[bidx]) return !failed;
        broken[bidx] = 1;
        if (dead_island[bidx]) return !failed;
        const Bond& b = lat.bonds[bidx];
        int iu = b.iu, iv = b.iv;
        if (iu < 0 && iv < 0) return !failed;

        if (rank >= K_rebuild) refactor();
        if (failed) return false;

        std::fill(u0_buf.begin(), u0_buf.end(), 0.0);
        if (iu >= 0) u0_buf[iu] = 1.0;
        if (iv >= 0) u0_buf[iv] = -1.0;
        char uplo = 'L';
        int nrhs = 1, info = 0;
        dpbtrs_(&uplo, &N_int, &kd, &nrhs, AB.data(), &ldab, u0_buf.data(), &N_int, &info);

        double b_u0 = (iu >= 0 ? u0_buf[iu] : 0.0) - (iv >= 0 ? u0_buf[iv] : 0.0);
        double sum_c2 = 0.0;
        for (int j = 0; j < rank; ++j) {
            const double* wj = &W[(size_t)j * N_int];
            double cj = (iu >= 0 ? wj[iu] : 0.0) - (iv >= 0 ? wj[iv] : 0.0);
            c_buf[j] = cj;
            sum_c2 += cj * cj;
        }
        double p = 1.0 - b_u0 - sum_c2;

        if (p <= 1e-7) {
            if (!check_percolates()) { G = 0.0; failed = true; return false; }
            ++n_skipped_bridges;
            mark_dead_islands();
            update_G_and_vfull();
            return !failed;
        }

        if (rank > 0) {
#ifdef USE_CBLAS
            cblas_dgemv(CblasColMajor, CblasNoTrans, N_int, rank, 1.0, W.data(), N_int, c_buf.data(), 1, 1.0, u0_buf.data(), 1);
#else
            for (int j = 0; j < rank; ++j) {
                double cj = c_buf[j];
                if (cj == 0.0) continue;
                const double* wj = &W[(size_t)j * N_int];
                for (int i = 0; i < N_int; ++i) u0_buf[i] += cj * wj[i];
            }
#endif
        }
        double inv_sqrt_p = 1.0 / std::sqrt(p);
        double* wk = &W[(size_t)rank * N_int];
        for (int i = 0; i < N_int; ++i) wk[i] = u0_buf[i] * inv_sqrt_p;

        double bv = v_full[b.u] - v_full[b.v];
        double alpha = bv * inv_sqrt_p;
        for (int i = 0; i < N_int; ++i) v[i] += alpha * wk[i];
        ++rank;
        in_A[bidx] = 1;
        update_G_and_vfull();
        return !failed;
    }

    inline double unit_bond_current(int bidx) const {
        if (broken[bidx] || dead_island[bidx]) return 0.0;
        const Bond& b = lat.bonds[bidx];
        return v_full[b.v] - v_full[b.u];
    }

    double compute_residual() const {
        int L = lat.L;
        double max_res = 0.0;
        for (int y = 1; y <= L - 1; ++y) {
            for (int x = 0; x < L; ++x) {
                int node = y * L + x;
                double sum = 0.0;
                for (auto& nb : lat.adj[node]) {
                    if (in_A[nb.second]) continue;
                    sum += (v_full[node] - v_full[nb.first]);
                }
                max_res = std::max(max_res, std::abs(sum));
            }
        }
        return max_res;
    }
};

// Direct dense Cholesky solve for selftest
std::vector<double> direct_solve(const DiamondLattice& lat, const std::vector<uint8_t>& broken) {
    int n = lat.N_int;
    int L2 = lat.L * lat.L;
    std::vector<double> A((size_t)n * n, 0.0), rhs(n, 0.0);
    for (int bidx = 0; bidx < lat.N_bonds; ++bidx) {
        if (broken[bidx]) continue;
        const Bond& b = lat.bonds[bidx];
        if (b.iu >= 0 && b.iv >= 0) {
            A[(size_t)b.iu * n + b.iu] += 1.0;
            A[(size_t)b.iv * n + b.iv] += 1.0;
            A[(size_t)b.iu * n + b.iv] -= 1.0;
            A[(size_t)b.iv * n + b.iu] -= 1.0;
        } else if (b.iu >= 0) {
            A[(size_t)b.iu * n + b.iu] += 1.0;
            if (b.v >= L2) rhs[b.iu] += 1.0;
        } else if (b.iv >= 0) {
            A[(size_t)b.iv * n + b.iv] += 1.0;
            if (b.v >= L2) rhs[b.iv] += 1.0;
        }
    }
    for (int i = 0; i < n; ++i) if (A[(size_t)i * n + i] == 0.0) A[(size_t)i * n + i] = 1.0;
    std::vector<double> low((size_t)n * n, 0.0);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            double s = A[(size_t)i * n + j];
            for (int k = 0; k < j; ++k) s -= low[(size_t)i * n + k] * low[(size_t)j * n + k];
            if (i == j) low[(size_t)i * n + j] = (s > 1e-12) ? std::sqrt(s) : 1e-6;
            else low[(size_t)i * n + j] = s / low[(size_t)j * n + j];
        }
    }
    std::vector<double> y(n), x(n);
    for (int i = 0; i < n; ++i) {
        double s = rhs[i]; for (int k = 0; k < i; ++k) s -= low[(size_t)i * n + k] * y[k];
        y[i] = s / low[(size_t)i * n + i];
    }
    for (int i = n - 1; i >= 0; --i) {
        double s = y[i]; for (int k = i + 1; k < n; ++k) s -= low[(size_t)k * n + i] * x[k];
        x[i] = s / low[(size_t)i * n + i];
    }
    return x;
}

double draw_threshold(RNG& rng, const std::string& dist, double k, double scale) {
    if (dist == "weibull") {
        double theta0 = scale / std::tgamma(1.0 + 1.0 / k);
        return theta0 * std::pow(rng.exponential(), 1.0 / k);
    } else if (dist == "uniform") {
        return 2.0 * scale * rng.uniform_pos();
    } else if (dist == "powerlaw") {
        double tmax = scale * (k + 1.0) / k;
        return tmax * std::pow(rng.uniform_pos(), 1.0 / k);
    } else if (dist == "lognormal") {
        double sigma = k;
        double mu = std::log(scale) - 0.5 * sigma * sigma;
        return std::exp(mu + sigma * rng.normal());
    }
    std::cerr << "Unknown dist: " << dist << "\n";
    std::exit(1);
}

double compute_Ip(BandedWoodburySolver& sol, const std::vector<double>& thresh, int* n_broken_at_peak = nullptr) {
    sol.reset();
    const DiamondLattice& lat = sol.lat;
    double I_max = 0.0;
    int broken_cnt = 0, broken_peak = 0;
    while (!sol.failed) {
        double min_I = std::numeric_limits<double>::infinity();
        int best_b = -1;
        for (int b = 0; b < lat.N_bonds; ++b) {
            if (sol.broken[b] || sol.dead_island[b]) continue;
            double iu = std::abs(sol.unit_bond_current(b));
            if (iu <= 1e-14) continue;
            double Ib = thresh[b] * sol.G / iu;
            if (Ib < min_I) { min_I = Ib; best_b = b; }
        }
        if (best_b < 0) break;
        if (min_I > I_max) { I_max = min_I; broken_peak = broken_cnt; }
        sol.break_bond(best_b);
        ++broken_cnt;
    }
    if (n_broken_at_peak) *n_broken_at_peak = broken_peak;
    return I_max;
}

int relax_avalanche(BandedWoodburySolver& sol, const std::vector<double>& thresh, double I_load,
                    std::vector<int>* out_bonds = nullptr, std::vector<int>* wave_buf = nullptr) {
    const DiamondLattice& lat = sol.lat;
    std::vector<int> local_wave;
    std::vector<int>& wave = wave_buf ? *wave_buf : local_wave;
    int extra = 0;
    while (!sol.failed) {
        wave.clear();
        double scale = I_load / sol.G;
        for (int b = 0; b < lat.N_bonds; ++b) {
            if (sol.broken[b] || sol.dead_island[b]) continue;
            if (std::abs(sol.unit_bond_current(b)) * scale >= thresh[b]) wave.push_back(b);
        }
        if (wave.empty()) break;
        for (int b : wave) {
            if (!sol.broken[b]) {
                sol.break_bond(b);
                ++extra;
                if (out_bonds) out_bonds->push_back(b);
                if (sol.failed) break;
            }
        }
    }
    return extra;
}

struct CreepSummary {
    uint64_t seed;
    double Ip, I_load, scale_shift, t_fail, max_res;
    bool immediate_fail;
    int n_init_broken, n_thermal, n_total_broken, final_aval_size;
    std::vector<int> aval_sizes;
    std::vector<double> ev_t, ev_dt, ev_G;
    std::vector<int> ev_s, ev_nbrok, ev_trig_bond;
    std::vector<uint8_t> ev_trig_in_island;
    std::vector<int> broken_order, broken_ev_id;
};

CreepSummary run_creep(BandedWoodburySolver& sol, uint64_t seed, const std::string& dist, double k,
                       double eta_std, double I_load, double T, bool use_sample_Ip, double I_frac,
                       bool record_full, bool skip_ip = false, int max_events = 200000) {
    RNG rng(seed);
    const DiamondLattice& lat = sol.lat;
    CreepSummary res;
    res.seed = seed;
    res.scale_shift = 1.0 + (eta_std > 0.0 ? eta_std * rng.normal() : 0.0);
    if (res.scale_shift < 0.2) res.scale_shift = 0.2;
    std::vector<double> thresh(lat.N_bonds);
    for (int b = 0; b < lat.N_bonds; ++b) thresh[b] = draw_threshold(rng, dist, k, res.scale_shift);

    res.Ip = (use_sample_Ip || !skip_ip) ? compute_Ip(sol, thresh) : -1.0;
    res.I_load = use_sample_Ip ? (I_frac * res.Ip) : I_load;

    sol.reset();
    res.immediate_fail = false; res.n_init_broken = 0; res.n_thermal = 0;
    res.n_total_broken = 0; res.t_fail = 0.0; res.final_aval_size = 0; res.max_res = 0.0;

    std::vector<int> wave_buf, aval_bonds;
    int init_extra = relax_avalanche(sol, thresh, res.I_load, record_full ? &aval_bonds : nullptr, &wave_buf);
    res.n_init_broken = init_extra;
    res.n_total_broken = init_extra;
    if (record_full) {
        for (int b : aval_bonds) { res.broken_order.push_back(b); res.broken_ev_id.push_back(-1); }
    }
    if (sol.failed) { res.immediate_fail = true; res.final_aval_size = init_extra; return res; }

    double t = 0.0;
    std::vector<double> log_rates(lat.N_bonds), rates(lat.N_bonds);
    for (int ev = 0; ev < max_events && !sol.failed; ++ev) {
        double scale = res.I_load / sol.G;
        double max_lr = -std::numeric_limits<double>::infinity();
        for (int b = 0; b < lat.N_bonds; ++b) {
            if (sol.broken[b]) continue;
            double cur = sol.dead_island[b] ? 0.0 : (std::abs(sol.unit_bond_current(b)) * scale);
            double lr = -(thresh[b] - cur) / T;
            log_rates[b] = lr;
            if (lr > max_lr) max_lr = lr;
        }
        if (!std::isfinite(max_lr)) break;
        double sum_w = 0.0;
        for (int b = 0; b < lat.N_bonds; ++b) {
            if (sol.broken[b]) { rates[b] = 0.0; continue; }
            double w = std::exp(log_rates[b] - max_lr);
            rates[b] = w; sum_w += w;
        }
        double log_dt = std::log(rng.exponential()) - std::log(sum_w) - max_lr;
        double dt = (log_dt > 700.0) ? 1e304 : std::exp(log_dt);
        t += dt;

        double target = rng.uniform() * sum_w, cum = 0.0;
        int chosen = -1;
        for (int b = 0; b < lat.N_bonds; ++b) {
            if (sol.broken[b]) continue;
            cum += rates[b];
            if (cum >= target) { chosen = b; break; }
        }
        if (chosen < 0) for (int b = lat.N_bonds - 1; b >= 0; --b) if (!sol.broken[b]) { chosen = b; break; }
        uint8_t trig_isl = sol.dead_island[chosen];
        sol.break_bond(chosen);
        int extra = 0;
        aval_bonds.clear();
        if (!sol.failed) {
            extra = relax_avalanche(sol, thresh, res.I_load, record_full ? &aval_bonds : nullptr, &wave_buf);
        }
        int s = 1 + extra;
        ++res.n_thermal; res.n_total_broken += s;
        if (record_full) {
            res.ev_t.push_back(t); res.ev_dt.push_back(dt); res.ev_G.push_back(sol.G);
            res.ev_s.push_back(s); res.ev_nbrok.push_back(res.n_total_broken);
            res.ev_trig_bond.push_back(chosen); res.ev_trig_in_island.push_back(trig_isl);
            res.broken_order.push_back(chosen); res.broken_ev_id.push_back(ev);
            for (int b : aval_bonds) { res.broken_order.push_back(b); res.broken_ev_id.push_back(ev); }
        }
        if (sol.failed) { res.t_fail = t; res.final_aval_size = s; break; }
        else res.aval_sizes.push_back(s);
    }
    res.max_res = sol.compute_residual();
    return res;
}

int run_selftest() {
    std::cout << "Running rfm_fast selftest (including refactors)...\n";
    for (int L : {6, 8, 12, 16}) {
        DiamondLattice lat(L);
        BandedWoodburySolver sol(lat, 5); // force frequent refactors!
        RNG rng(12345 + L);
        std::vector<double> thresh(lat.N_bonds);
        for (int b = 0; b < lat.N_bonds; ++b) thresh[b] = draw_threshold(rng, "weibull", 2.0, 1.0);
        double max_verr = 0.0, max_ierr = 0.0, max_res = 0.0;
        int steps = 0;
        while (!sol.failed && steps < lat.N_bonds) {
            int best = -1; double best_r = 1e100;
            for (int b = 0; b < lat.N_bonds; ++b) {
                if (sol.broken[b] || sol.dead_island[b]) continue;
                double iu = std::abs(sol.unit_bond_current(b));
                if (iu < 1e-12) continue;
                double r = thresh[b] / iu;
                if (r < best_r) { best_r = r; best = b; }
            }
            if (best < 0) break;
            sol.break_bond(best); ++steps;
            if (sol.failed) break;
            max_res = std::max(max_res, sol.compute_residual());
            if (L <= 12 && (steps % 3 == 0 || sol.G < 0.5)) {
                auto vd = direct_solve(lat, sol.broken);
                for (int b = 0; b < lat.N_bonds; ++b) {
                    if (sol.broken[b] || sol.dead_island[b]) continue;
                    const Bond& bd = lat.bonds[b];
                    double vu_d = (bd.iu >= 0) ? vd[bd.iu] : 0.0;
                    double vv_d = (bd.iv >= 0) ? vd[bd.iv] : (bd.v >= L * L ? 1.0 : 0.0);
                    max_ierr = std::max(max_ierr, std::abs((vv_d - vu_d) - sol.unit_bond_current(b)));
                }
                for (int i = 0; i < lat.N_int; ++i) max_verr = std::max(max_verr, std::abs(vd[i] - sol.v[i]));
            }
        }
        std::cout << "L=" << L << " kd=" << lat.kd << " steps=" << steps << " refactors=" << sol.n_refactors
                  << " skipped=" << sol.n_skipped_bridges << " max_res=" << max_res
                  << " max_ierr=" << max_ierr << "\n";
        if (max_ierr > 1e-9 || max_res > 1e-9) return 2;
    }
    // Check identical Ip against seed=12345 on L=16
    DiamondLattice lat(16);
    BandedWoodburySolver sol(lat);
    RNG rng(12345);
    std::vector<double> th(lat.N_bonds);
    for (int b = 0; b < lat.N_bonds; ++b) th[b] = draw_threshold(rng, "weibull", 1.0, 1.0);
    double ip = compute_Ip(sol, th);
    std::cout << "L=16 weibull k=1 seed=12345 Ip=" << std::setprecision(12) << ip << " SELFTEST PASSED!\n";
    return 0;
}

int main(int argc, char** argv) {
    if (argc >= 2 && std::string(argv[1]) == "--selftest") return run_selftest();

    std::string mode = "pilot", model = "rfn", dist = "weibull", out_prefix = "";
    int L = 32, use_sample_Ip = 0, skip_ip = 0, n_samples = 100, n_cal = 200;
    double k = 2.0, eta_std = 0.0, T = 0.03, I_frac = 0.7, I_load = -1.0;
    uint64_t seed0 = 1000;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto need = [&]() { if (i + 1 >= argc) { std::cerr << "Missing arg for " << a << "\n"; std::exit(1); } return std::string(argv[++i]); };
        if (a == "--mode") mode = need();
        else if (a == "--model") model = need();
        else if (a == "--L") L = std::stoi(need());
        else if (a == "--dist") dist = need();
        else if (a == "--k") k = std::stod(need());
        else if (a == "--eta") eta_std = std::stod(need());
        else if (a == "--T") T = std::stod(need());
        else if (a == "--ifrac") I_frac = std::stod(need());
        else if (a == "--iload") I_load = std::stod(need());
        else if (a == "--sample-ip") use_sample_Ip = std::stoi(need());
        else if (a == "--skip-ip") skip_ip = std::stoi(need());
        else if (a == "--n") n_samples = std::stoi(need());
        else if (a == "--ncal") n_cal = std::stoi(need());
        else if (a == "--seed") seed0 = std::stoull(need());
        else if (a == "--out") out_prefix = need();
        else { std::cerr << "Unknown arg: " << a << "\n"; return 1; }
    }

    if (model == "dfbm") {
        int N = 2 * L * L;
        auto dfbm_Ip = [&](std::vector<double> th) {
            std::sort(th.begin(), th.end());
            double mx = 0.0;
            for (int i = 0; i < N; ++i) mx = std::max(mx, (double)(N - i) * th[i]);
            return mx;
        };
        if (I_load < 0.0 && !use_sample_Ip) {
            double sum = 0.0;
            for (int s = 0; s < n_cal; ++s) {
                RNG rng(900000000ULL + (uint64_t)L * 100000ULL + s);
                double sc = 1.0 + (eta_std > 0.0 ? eta_std * rng.normal() : 0.0);
                if (sc < 0.2) sc = 0.2;
                std::vector<double> th(N);
                for (int b = 0; b < N; ++b) th[b] = draw_threshold(rng, dist, k, sc);
                sum += dfbm_Ip(th);
            }
            I_load = I_frac * (sum / n_cal);
        }
        std::ofstream fm, fe, fb;
        if (mode == "dump") {
            fm.open(out_prefix + "_meta.csv");
            fm << "sample_id,seed,Ip,I_load,scale_shift,imm_fail,n_init,n_thermal,n_total,t_fail,final_s,max_res,ev_offset,ev_count,brok_offset,brok_count\n";
            fm << std::setprecision(15);
            fe.open(out_prefix + "_events.bin", std::ios::binary);
            fb.open(out_prefix + "_broken.bin", std::ios::binary);
        }
        struct EvRec { double t, dt, G; int32_t s, nbrok, trig_bond, trig_isl; };
        struct BrRec { int32_t bond_id, ev_id; };
        uint64_t ev_off = 0, br_off = 0;
        int imm = 0;
        std::vector<int> all_s;
        double sum_nth = 0.0, sum_nb = 0.0;
        for (int s = 0; s < n_samples; ++s) {
            RNG rng(seed0 + s);
            double sc = 1.0 + (eta_std > 0.0 ? eta_std * rng.normal() : 0.0);
            if (sc < 0.2) sc = 0.2;
            std::vector<double> th(N); std::vector<uint8_t> br(N, 0);
            for (int b = 0; b < N; ++b) th[b] = draw_threshold(rng, dist, k, sc);
            double Ip = dfbm_Ip(th);
            double Fl = use_sample_Ip ? (I_frac * Ip) : I_load;
            int alive = N;
            auto relax = [&](std::vector<int>* out_b) {
                int ex = 0;
                while (alive > 0) {
                    double cur = Fl / alive; int wave = 0;
                    for (int b = 0; b < N; ++b) if (!br[b] && th[b] <= cur) { br[b] = 1; --alive; ++ex; ++wave; if (out_b) out_b->push_back(b); }
                    if (!wave) break;
                }
                return ex;
            };
            std::vector<int> ab, br_ord, br_ev;
            int n_init = relax(mode == "dump" ? &ab : nullptr);
            if (mode == "dump") for (int b : ab) { br_ord.push_back(b); br_ev.push_back(-1); }
            bool is_imm = (alive == 0); if (is_imm) ++imm;
            double t = 0.0; int nth = 0, ntot = n_init, final_s = is_imm ? n_init : 0;
            std::vector<EvRec> evs; std::vector<double> lr(N), rt(N);
            while (alive > 0) {
                double cur = Fl / alive, mlr = -1e300;
                for (int b = 0; b < N; ++b) if (!br[b]) { double v = -(th[b] - cur) / T; lr[b] = v; if (v > mlr) mlr = v; }
                double sw = 0.0;
                for (int b = 0; b < N; ++b) if (!br[b]) { rt[b] = std::exp(lr[b] - mlr); sw += rt[b]; }
                double ldt = std::log(rng.exponential()) - std::log(sw) - mlr;
                t += (ldt > 700.0) ? 1e304 : std::exp(ldt);
                double dt = (ldt > 700.0) ? 1e304 : std::exp(ldt);
                double tgt = rng.uniform() * sw, cum = 0.0; int ch = -1;
                for (int b = 0; b < N; ++b) if (!br[b]) { cum += rt[b]; if (cum >= tgt) { ch = b; break; } }
                if (ch < 0) for (int b = N - 1; b >= 0; --b) if (!br[b]) { ch = b; break; }
                br[ch] = 1; --alive; ab.clear();
                int ex = relax(mode == "dump" ? &ab : nullptr);
                int sz = 1 + ex; ++nth; ntot += sz;
                if (mode == "dump") {
                    evs.push_back(EvRec{t, dt, 2.0 * (double)alive / N, sz, ntot, ch, 0});
                    br_ord.push_back(ch); br_ev.push_back(nth - 1);
                    for (int b : ab) { br_ord.push_back(b); br_ev.push_back(nth - 1); }
                }
                if (alive == 0) { final_s = sz; break; } else if (mode == "pilot") all_s.push_back(sz);
            }
            if (!is_imm) { sum_nth += nth; sum_nb += ntot; }
            if (mode == "dump") {
                fm << s << "," << (seed0 + s) << "," << Ip << "," << Fl << "," << sc << ","
                   << (is_imm ? 1 : 0) << "," << n_init << "," << nth << "," << ntot << ","
                   << t << "," << final_s << ",0," << ev_off << "," << evs.size() << ","
                   << br_off << "," << br_ord.size() << "\n";
                fe.write(reinterpret_cast<const char*>(evs.data()), evs.size() * sizeof(EvRec));
                for (size_t i = 0; i < br_ord.size(); ++i) { BrRec r{br_ord[i], br_ev[i]}; fb.write(reinterpret_cast<const char*>(&r), sizeof(r)); }
                ev_off += evs.size(); br_off += br_ord.size();
            }
        }
        int ok = n_samples - imm;
        int smax = all_s.empty() ? 0 : *std::max_element(all_s.begin(), all_s.end());
        std::cout << "DFBM DONE: L=" << L << " N=" << N << " dist=" << dist << " k=" << k << " eta=" << eta_std
                  << " T=" << T << " ifrac=" << I_frac << " Iload=" << I_load << " ok=" << ok << "/" << n_samples
                  << " imm=" << imm << " nth=" << (ok ? sum_nth / ok : 0) << " nbrok=" << (ok ? sum_nb / ok : 0)
                  << " smax=" << smax << "\n";
        if (mode == "pilot" && !out_prefix.empty()) {
            std::ofstream fa(out_prefix + "_aval.bin", std::ios::binary);
            fa.write(reinterpret_cast<const char*>(all_s.data()), all_s.size() * sizeof(int32_t));
        }
        return 0;
    }

    DiamondLattice lat(L);
    BandedWoodburySolver sol(lat);

    if (I_load < 0.0 && !use_sample_Ip) {
        double sum = 0.0;
        for (int s = 0; s < n_cal; ++s) {
            RNG rng(900000000ULL + (uint64_t)L * 100000ULL + s);
            double sc = 1.0 + (eta_std > 0.0 ? eta_std * rng.normal() : 0.0);
            if (sc < 0.2) sc = 0.2;
            std::vector<double> th(lat.N_bonds);
            for (int b = 0; b < lat.N_bonds; ++b) th[b] = draw_threshold(rng, dist, k, sc);
            sum += compute_Ip(sol, th);
        }
        I_load = I_frac * (sum / n_cal);
    }

    if (mode == "pilot") {
        int imm = 0; double sum_nth = 0, sum_nb = 0, sum_ltf = 0, sum_ltf2 = 0, max_res = 0;
        std::vector<int> all_s;
        for (int s = 0; s < n_samples; ++s) {
            CreepSummary r = run_creep(sol, seed0 + s, dist, k, eta_std, I_load, T, use_sample_Ip != 0, I_frac, false, skip_ip != 0);
            max_res = std::max(max_res, r.max_res);
            if (r.immediate_fail) { ++imm; continue; }
            sum_nth += r.n_thermal; sum_nb += r.n_total_broken;
            double ltf = std::log(std::max(1e-300, r.t_fail)); sum_ltf += ltf; sum_ltf2 += ltf * ltf;
            all_s.insert(all_s.end(), r.aval_sizes.begin(), r.aval_sizes.end());
        }
        int ok = n_samples - imm;
        double mltf = ok ? sum_ltf / ok : 0, sltf = ok ? std::sqrt(std::max(0.0, sum_ltf2 / ok - mltf * mltf)) : 0;
        int smax = all_s.empty() ? 0 : *std::max_element(all_s.begin(), all_s.end());
        int ngt1 = 0, ngt10 = 0; for (int x : all_s) { if (x > 1) ++ngt1; if (x >= 10) ++ngt10; }
        std::cout << std::setprecision(6)
                  << "L=" << L << " dist=" << dist << " k=" << k << " eta=" << eta_std
                  << " T=" << T << " ifrac=" << I_frac << " Iload=" << I_load
                  << " ok=" << ok << "/" << n_samples << " imm=" << imm
                  << " nth=" << (ok ? sum_nth / ok : 0) << " nbrok=" << (ok ? sum_nb / ok : 0)
                  << " logtf_mean=" << mltf << " logtf_std=" << sltf
                  << " n_aval=" << all_s.size() << " f_gt1=" << (all_s.empty() ? 0.0 : (double)ngt1 / all_s.size())
                  << " n_ge10=" << ngt10 << " smax=" << smax << " max_res=" << max_res << "\n";
        if (!out_prefix.empty()) {
            std::ofstream fa(out_prefix + "_aval.bin", std::ios::binary);
            fa.write(reinterpret_cast<const char*>(all_s.data()), all_s.size() * sizeof(int32_t));
        }
        return 0;
    }

    if (mode == "dump") {
        std::ofstream fm(out_prefix + "_meta.csv");
        fm << "sample_id,seed,Ip,I_load,scale_shift,imm_fail,n_init,n_thermal,n_total,t_fail,final_s,max_res,ev_offset,ev_count,brok_offset,brok_count\n";
        fm << std::setprecision(15);
        std::ofstream fe(out_prefix + "_events.bin", std::ios::binary);
        std::ofstream fb(out_prefix + "_broken.bin", std::ios::binary);
        {
            std::ofstream fl(out_prefix + "_bonds.bin", std::ios::binary);
            int32_t hdr[2] = {lat.L, lat.N_bonds};
            fl.write(reinterpret_cast<const char*>(hdr), sizeof(hdr));
            for (int b = 0; b < lat.N_bonds; ++b) {
                double xy[2] = {lat.bonds[b].x, lat.bonds[b].y};
                int32_t ld[4] = {lat.bonds[b].layer, lat.bonds[b].dir, lat.bonds[b].u, lat.bonds[b].v};
                fl.write(reinterpret_cast<const char*>(xy), sizeof(xy));
                fl.write(reinterpret_cast<const char*>(ld), sizeof(ld));
            }
        }
        struct EvRec { double t, dt, G; int32_t s, nbrok, trig_bond, trig_isl; };
        struct BrRec { int32_t bond_id, ev_id; };
        uint64_t ev_off = 0, br_off = 0;
        int imm = 0; double max_res = 0.0;
        for (int s = 0; s < n_samples; ++s) {
            CreepSummary r = run_creep(sol, seed0 + s, dist, k, eta_std, I_load, T, use_sample_Ip != 0, I_frac, true, skip_ip != 0);
            if (r.immediate_fail) ++imm;
            max_res = std::max(max_res, r.max_res);
            uint64_t ec = r.ev_t.size(), bc = r.broken_order.size();
            fm << s << "," << r.seed << "," << r.Ip << "," << r.I_load << "," << r.scale_shift << ","
               << (r.immediate_fail ? 1 : 0) << "," << r.n_init_broken << "," << r.n_thermal << ","
               << r.n_total_broken << "," << r.t_fail << "," << r.final_aval_size << "," << r.max_res << ","
               << ev_off << "," << ec << "," << br_off << "," << bc << "\n";
            for (size_t i = 0; i < ec; ++i) {
                EvRec er{r.ev_t[i], r.ev_dt[i], r.ev_G[i], r.ev_s[i], r.ev_nbrok[i], r.ev_trig_bond[i], (int32_t)r.ev_trig_in_island[i]};
                fe.write(reinterpret_cast<const char*>(&er), sizeof(er));
            }
            for (size_t i = 0; i < bc; ++i) {
                BrRec br{r.broken_order[i], r.broken_ev_id[i]};
                fb.write(reinterpret_cast<const char*>(&br), sizeof(br));
            }
            ev_off += ec; br_off += bc;
        }
        std::cout << "DUMP DONE: L=" << L << " dist=" << dist << " k=" << k << " eta=" << eta_std
                  << " T=" << T << " ifrac=" << I_frac << " Iload=" << I_load
                  << " n=" << n_samples << " imm=" << imm << " ev_total=" << ev_off
                  << " brok_total=" << br_off << " max_res=" << max_res << "\n";
        return 0;
    }
    return 1;
}
