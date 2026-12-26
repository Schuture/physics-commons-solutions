// Fast exact 2D triangular central-force spring network creep rupture simulator.
// Linearized elasticity (small strain, unit stiffness k=1, rest length 1) with
// periodic BC in x, bottom row y=0 fixed (u=0), top row y=L pulled uniformly (ux=0, uy=Delta).
// Constant tensile force F is enforced by solving at Delta=1 and scaling by F / K_eff.
// Uses interleaved x-ordering (exact periodic bandwidth kd = 2*L + 5) + LAPACK dpbtrf/dpbtrs
// refactorized every K_REBUILD removals + cache-resident rank-1 SPD Woodbury update.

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
    explicit RNG(uint64_t seed) { for (int i = 0; i < 4; ++i) s[i] = splitmix64(seed); }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next_u64() {
        const uint64_t r = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return r;
    }
    inline double uniform() { return (next_u64() >> 11) * (1.0 / 9007199254740992.0); }
    inline double uniform_pos() { double u = uniform(); while (u <= 0.0) u = uniform(); return u; }
    inline double exponential() { return -std::log(uniform_pos()); }
};

struct SBond {
    int u, v;       // raw node index y*L + x (y in 0..L)
    int iu, iv;     // base DOF index (2*perm_node) or -1 if busbar
    double ex, ey;  // unit vector from u to v
    double x, y;    // midpoint (for feature extraction, x periodic in [0, L))
    int layer, dir; // layer = min(yu, yv), dir in {0=horiz, 1=+60, 2=+120}
};

struct TriLattice {
    int L, N_nodes, N_int_nodes, N_int, N_bonds, kd;
    std::vector<int> perm_x;
    std::vector<SBond> bonds;
    std::vector<std::vector<std::pair<int,int>>> adj;
    std::vector<int> top_bonds;

    explicit TriLattice(int L_) : L(L_), N_nodes(L_ * (L_ + 1)), N_int_nodes(L_ * (L_ - 1)), N_int(2 * L_ * (L_ - 1)) {
        perm_x.resize(L);
        int pos = 0;
        for (int i = 0; i < (L + 1) / 2; ++i) {
            perm_x[i] = pos++;
            int j = L - 1 - i;
            if (j > i) perm_x[j] = pos++;
        }
        auto dof_idx = [&](int y, int x) {
            if (y >= 1 && y <= L - 1) return 2 * ((y - 1) * L + perm_x[x]);
            return -1;
        };
        adj.resize(N_nodes);
        double sq32 = 0.5 * std::sqrt(3.0);
        int max_bw = 0;
        auto add_bond = [&](int y1, int x1, int y2, int x2, double ex, double ey, int dir) {
            int u = y1 * L + x1;
            int v = y2 * L + x2;
            int bidx = (int)bonds.size();
            SBond b;
            b.u = u; b.v = v;
            b.iu = dof_idx(y1, x1);
            b.iv = dof_idx(y2, x2);
            b.ex = ex; b.ey = ey;
            double ux = x1 + (y1 % 2 == 1 ? 0.5 : 0.0);
            double mx = ux + 0.5 * ex;
            while (mx < 0.0) mx += L;
            while (mx >= L) mx -= L;
            b.x = mx;
            b.y = sq32 * (y1 + 0.5 * (y2 - y1));
            b.layer = y1;
            b.dir = dir;
            if (b.iu >= 0 && b.iv >= 0) {
                for (int a = 0; a < 2; ++a)
                    for (int c = 0; c < 2; ++c)
                        max_bw = std::max(max_bw, std::abs((b.iv + c) - (b.iu + a)));
            }
            bonds.push_back(b);
            adj[u].push_back({v, bidx});
            adj[v].push_back({u, bidx});
            if (y2 == L) top_bonds.push_back(bidx);
        };
        for (int y = 0; y < L; ++y) {
            for (int x = 0; x < L; ++x) {
                // Horizontal bond for interior rows y=1..L-1 (boundary rows are rigid)
                if (y >= 1) {
                    add_bond(y, x, y, (x + 1) % L, 1.0, 0.0, 0);
                }
                // Upward bonds to row y+1:
                // Even row at x connects to odd row at x (x+0.5, +60 deg) and x-1 (x-0.5, +120 deg)
                // Odd row at x+0.5 connects to even row at x+1 (+60 deg) and x (+120 deg)
                int xr = (y % 2 == 0) ? x : ((x + 1) % L);
                int xl = (y % 2 == 0) ? ((x + L - 1) % L) : x;
                add_bond(y, x, y + 1, xr, +0.5, sq32, 1);
                add_bond(y, x, y + 1, xl, -0.5, sq32, 2);
            }
        }
        N_bonds = (int)bonds.size();
        kd = max_bw;
    }
};

struct SpringSolver {
    const TriLattice& lat;
    int N_int, kd, ldab, K_rebuild, rank;
    std::vector<double> AB, rhs_base, W, u, u0_buf, c_buf;
    std::vector<double> ux_full, uy_full;
    std::vector<uint8_t> broken, in_A, dead_island;
    std::vector<int> bfs_vis, bfs_q;
    double K_eff;
    bool failed;
    int n_skipped, bfs_stamp, n_refactors;

    explicit SpringSolver(const TriLattice& lat_, int K_reb = -1)
        : lat(lat_), N_int(lat_.N_int), kd(lat_.kd), ldab(lat_.kd + 1),
          K_rebuild(K_reb > 0 ? K_reb : std::max(32, std::min(96, lat_.L * 2))),
          rank(0), AB((size_t)(lat_.kd + 1) * lat_.N_int, 0.0),
          rhs_base(lat_.N_int, 0.0), W((size_t)lat_.N_int * K_rebuild, 0.0),
          u(lat_.N_int), u0_buf(lat_.N_int), c_buf(K_rebuild),
          ux_full(lat_.N_nodes), uy_full(lat_.N_nodes),
          broken(lat_.N_bonds, 0), in_A(lat_.N_bonds, 0), dead_island(lat_.N_bonds, 0),
          bfs_vis(lat_.N_nodes, 0), bfs_q(lat_.N_nodes),
          K_eff(0.0), failed(false), n_skipped(0), bfs_stamp(0), n_refactors(0) {
        reset();
    }

    inline void add_ab(int i, int j, double val) {
        if (i < j) std::swap(i, j);
        AB[(size_t)j * ldab + (i - j)] += val;
    }

    void add_bond_stiffness(const SBond& b, double s) {
        double kxx = s * b.ex * b.ex, kxy = s * b.ex * b.ey, kyy = s * b.ey * b.ey;
        if (b.iu >= 0) {
            add_ab(b.iu, b.iu, kxx); add_ab(b.iu + 1, b.iu, kxy); add_ab(b.iu + 1, b.iu + 1, kyy);
        }
        if (b.iv >= 0) {
            add_ab(b.iv, b.iv, kxx); add_ab(b.iv + 1, b.iv, kxy); add_ab(b.iv + 1, b.iv + 1, kyy);
        }
        if (b.iu >= 0 && b.iv >= 0) {
            add_ab(b.iu, b.iv, -kxx); add_ab(b.iu, b.iv + 1, -kxy);
            add_ab(b.iu + 1, b.iv, -kxy); add_ab(b.iu + 1, b.iv + 1, -kyy);
        }
    }

    void refactor() {
        std::fill(AB.begin(), AB.end(), 0.0);
        std::fill(rhs_base.begin(), rhs_base.end(), 0.0);
        int L2 = lat.L * lat.L;
        for (int bidx = 0; bidx < lat.N_bonds; ++bidx) {
            if (in_A[bidx]) continue;
            const SBond& b = lat.bonds[bidx];
            add_bond_stiffness(b, 1.0);
            if (b.v >= L2 && b.iu >= 0) {
                // Top node fixed at (0, 1): f_u += e (e . (0, 1)) = e * ey
                rhs_base[b.iu] += b.ex * b.ey;
                rhs_base[b.iu + 1] += b.ey * b.ey;
            }
        }
        int info = 0; char uplo = 'L';
        dpbtrf_(&uplo, &N_int, &kd, AB.data(), &ldab, &info);
        if (info != 0) {
            failed = true; K_eff = 0.0; return;
        }
        // Reject near-singular/floppy matrices (pivot L_jj < 1e-5) so displacements never blow up!
        for (int j = 0; j < N_int; ++j) {
            if (AB[(size_t)j * ldab] < 1e-5) {
                failed = true; K_eff = 0.0; return;
            }
        }
        std::memcpy(u.data(), rhs_base.data(), N_int * sizeof(double));
        int nrhs = 1;
        dpbtrs_(&uplo, &N_int, &kd, &nrhs, AB.data(), &ldab, u.data(), &N_int, &info);
        rank = 0; ++n_refactors;
        update_K_and_ufull();
    }

    void reset() {
        std::fill(broken.begin(), broken.end(), 0);
        std::fill(in_A.begin(), in_A.end(), 0);
        std::fill(dead_island.begin(), dead_island.end(), 0);
        failed = false; n_skipped = 0; n_refactors = 0;
        int L = lat.L;
        for (int y = 0; y <= L; ++y) {
            for (int x = 0; x < L; ++x) {
                ux_full[y * L + x] = 0.0;
                uy_full[y * L + x] = (double)y / L;
            }
        }
        refactor();
    }

    void update_K_and_ufull() {
        int L = lat.L;
        for (int y = 1; y <= L - 1; ++y) {
            int row = y * L;
            int base = (y - 1) * L;
            for (int x = 0; x < L; ++x) {
                int di = 2 * (base + lat.perm_x[x]);
                ux_full[row + x] = u[di];
                uy_full[row + x] = u[di + 1];
            }
        }
        double fsum = 0.0;
        for (int bidx : lat.top_bonds) {
            if (broken[bidx] || dead_island[bidx]) continue;
            const SBond& b = lat.bonds[bidx];
            double ext = b.ex * (ux_full[b.v] - ux_full[b.u]) + b.ey * (uy_full[b.v] - uy_full[b.u]);
            fsum += ext * b.ey;
        }
        K_eff = fsum;
        if (K_eff <= 1e-8) failed = true;
    }

    bool check_percolates() {
        int L = lat.L;
        ++bfs_stamp; int qh = 0, qt = 0;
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

    inline double unit_ext(int bidx) const {
        if (broken[bidx] || dead_island[bidx]) return 0.0;
        const SBond& b = lat.bonds[bidx];
        return b.ex * (ux_full[b.v] - ux_full[b.u]) + b.ey * (uy_full[b.v] - uy_full[b.u]);
    }

    inline double dot_b(const double* vec, const SBond& b) const {
        double val = 0.0;
        if (b.iu >= 0) val += b.ex * vec[b.iu] + b.ey * vec[b.iu + 1];
        if (b.iv >= 0) val -= b.ex * vec[b.iv] + b.ey * vec[b.iv + 1];
        return val;
    }

    bool break_bond(int bidx) {
        if (broken[bidx]) return !failed;
        broken[bidx] = 1;
        if (dead_island[bidx]) return !failed;
        const SBond& b = lat.bonds[bidx];
        if (b.iu < 0 && b.iv < 0) return !failed;
        if (rank >= K_rebuild) refactor();
        if (failed) return false;

        std::fill(u0_buf.begin(), u0_buf.end(), 0.0);
        if (b.iu >= 0) { u0_buf[b.iu] = b.ex; u0_buf[b.iu + 1] = b.ey; }
        if (b.iv >= 0) { u0_buf[b.iv] = -b.ex; u0_buf[b.iv + 1] = -b.ey; }
        char uplo = 'L'; int nrhs = 1, info = 0;
        dpbtrs_(&uplo, &N_int, &kd, &nrhs, AB.data(), &ldab, u0_buf.data(), &N_int, &info);

        double b_u0 = dot_b(u0_buf.data(), b);
        double sum_c2 = 0.0;
        for (int j = 0; j < rank; ++j) {
            double cj = dot_b(&W[(size_t)j * N_int], b);
            c_buf[j] = cj;
            sum_c2 += cj * cj;
        }
        double p = 1.0 - b_u0 - sum_c2;

        double raw_ext = b.ex * (ux_full[b.v] - ux_full[b.u]) + b.ey * (uy_full[b.v] - uy_full[b.u]);
        if (p <= 1e-5) {
            // Near-zero pivot: floppy mechanism / bridge / loss of rigidity!
            if (!check_percolates()) { K_eff = 0.0; failed = true; return false; }
            if (std::abs(raw_ext) > 1e-6) {
                K_eff = 0.0; failed = true; return false;
            }
            in_A[bidx] = 1;
            ++n_skipped;
            refactor();
            if (failed) return false;
            return true;
        }

        if (rank > 0) {
#ifdef USE_CBLAS
            cblas_dgemv(CblasColMajor, CblasNoTrans, N_int, rank, 1.0, W.data(), N_int, c_buf.data(), 1, 1.0, u0_buf.data(), 1);
#else
            for (int j = 0; j < rank; ++j) {
                double cj = c_buf[j]; if (cj == 0.0) continue;
                const double* wj = &W[(size_t)j * N_int];
                for (int i = 0; i < N_int; ++i) u0_buf[i] += cj * wj[i];
            }
#endif
        }
        double inv_sp = 1.0 / std::sqrt(p);
        double* wk = &W[(size_t)rank * N_int];
        for (int i = 0; i < N_int; ++i) wk[i] = u0_buf[i] * inv_sp;
        // bu_full = e . (u_u - u_v) = -raw_ext
        double bv = -raw_ext;
        double alpha = bv * inv_sp;
        for (int i = 0; i < N_int; ++i) u[i] += alpha * wk[i];
        ++rank;
        in_A[bidx] = 1;
        update_K_and_ufull();
        return !failed;
    }

    double compute_residual() const {
        int L = lat.L;
        std::vector<double> fx(lat.N_nodes, 0.0), fy(lat.N_nodes, 0.0);
        for (int bidx = 0; bidx < lat.N_bonds; ++bidx) {
            if (in_A[bidx]) continue;
            const SBond& b = lat.bonds[bidx];
            double ext = b.ex * (ux_full[b.v] - ux_full[b.u]) + b.ey * (uy_full[b.v] - uy_full[b.u]);
            fx[b.u] += ext * b.ex; fy[b.u] += ext * b.ey;
            fx[b.v] -= ext * b.ex; fy[b.v] -= ext * b.ey;
        }
        double mr = 0.0;
        for (int y = 1; y <= L - 1; ++y)
            for (int x = 0; x < L; ++x) {
                int n = y * L + x;
                mr = std::max(mr, std::max(std::abs(fx[n]), std::abs(fy[n])));
            }
        return mr;
    }
};

double draw_weibull(RNG& rng, double k) {
    double theta0 = 1.0 / std::tgamma(1.0 + 1.0 / k);
    return theta0 * std::pow(rng.exponential(), 1.0 / k);
}

double compute_Fp(SpringSolver& sol, const std::vector<double>& thresh) {
    sol.reset();
    double F_max = 0.0;
    while (!sol.failed) {
        double min_F = 1e300; int best_b = -1;
        for (int b = 0; b < sol.lat.N_bonds; ++b) {
            if (sol.broken[b] || sol.dead_island[b]) continue;
            double eu = sol.unit_ext(b);
            if (eu <= 1e-12) continue; // only tensile bonds break
            double Fb = thresh[b] * sol.K_eff / eu;
            if (Fb < min_F) { min_F = Fb; best_b = b; }
        }
        if (best_b < 0) break;
        if (min_F > F_max) F_max = min_F;
        sol.break_bond(best_b);
    }
    return F_max;
}

int relax_spring(SpringSolver& sol, const std::vector<double>& thresh, double F_load,
                 std::vector<int>* out_b, std::vector<int>& wave) {
    int extra = 0;
    while (!sol.failed) {
        wave.clear();
        double scale = F_load / sol.K_eff;
        for (int b = 0; b < sol.lat.N_bonds; ++b) {
            if (sol.broken[b] || sol.dead_island[b]) continue;
            if (sol.unit_ext(b) * scale >= thresh[b]) wave.push_back(b);
        }
        if (wave.empty()) break;
        for (int b : wave) {
            if (!sol.broken[b]) {
                sol.break_bond(b); ++extra;
                if (out_b) out_b->push_back(b);
                if (sol.failed) break;
            }
        }
    }
    return extra;
}

int main(int argc, char** argv) {
    if (argc >= 2 && std::string(argv[1]) == "--selftest") {
        TriLattice lat(8);
        SpringSolver sol(lat, 5);
        std::cout << "TriLattice L=8 N_bonds=" << lat.N_bonds << " N_int=" << lat.N_int << " kd=" << lat.kd
                  << " K_eff0=" << sol.K_eff << " res0=" << sol.compute_residual() << "\n";
        RNG rng(42);
        std::vector<double> th(lat.N_bonds);
        for (int b = 0; b < lat.N_bonds; ++b) th[b] = draw_weibull(rng, 1.0);
        double max_res = 0; int steps = 0;
        while (!sol.failed && steps < 100) {
            double mf = 1e300; int bb = -1;
            for (int b = 0; b < lat.N_bonds; ++b) {
                if (sol.broken[b]) continue;
                double eu = sol.unit_ext(b);
                if (eu <= 1e-12) continue;
                double f = th[b] * sol.K_eff / eu;
                if (f < mf) { mf = f; bb = b; }
            }
            if (bb < 0) break;
            sol.break_bond(bb); ++steps;
            if (!sol.failed) max_res = std::max(max_res, sol.compute_residual());
        }
        std::cout << "steps=" << steps << " refactors=" << sol.n_refactors << " skipped=" << sol.n_skipped
                  << " K_eff=" << sol.K_eff << " max_res=" << max_res << " SELFTEST " << (max_res < 1e-9 ? "PASSED!" : "FAILED!") << "\n";
        return max_res < 1e-9 ? 0 : 1;
    }

    std::string mode = "pilot", out_prefix = "";
    int L = 24, n_samples = 200, n_cal = 100;
    double k = 1.0, T = 0.05, F_frac = 0.85, F_load = -1.0;
    uint64_t seed0 = 10000;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto need = [&]() { return std::string(argv[++i]); };
        if (a == "--mode") mode = need();
        else if (a == "--L") L = std::stoi(need());
        else if (a == "--k") k = std::stod(need());
        else if (a == "--T") T = std::stod(need());
        else if (a == "--ffrac") F_frac = std::stod(need());
        else if (a == "--fload") F_load = std::stod(need());
        else if (a == "--n") n_samples = std::stoi(need());
        else if (a == "--ncal") n_cal = std::stoi(need());
        else if (a == "--seed") seed0 = std::stoull(need());
        else if (a == "--out") out_prefix = need();
    }

    TriLattice lat(L);
    SpringSolver sol(lat);
    double K0 = sol.K_eff;
    if (F_load < 0.0) {
        double sum = 0.0;
        for (int s = 0; s < n_cal; ++s) {
            RNG rng(950000000ULL + (uint64_t)L * 100000ULL + s);
            std::vector<double> th(lat.N_bonds);
            for (int b = 0; b < lat.N_bonds; ++b) th[b] = draw_weibull(rng, k);
            sum += compute_Fp(sol, th);
        }
        F_load = F_frac * (sum / n_cal);
    }

    struct EvRec { double t, dt, G; int32_t s, nbrok, trig_bond, trig_isl; };
    struct BrRec { int32_t bond_id, ev_id; };
    std::ofstream fm, fe, fb;
    if (mode == "dump") {
        fm.open(out_prefix + "_meta.csv");
        fm << "sample_id,seed,Ip,I_load,scale_shift,imm_fail,n_init,n_thermal,n_total,t_fail,final_s,max_res,ev_offset,ev_count,brok_offset,brok_count\n";
        fm << std::setprecision(15);
        fe.open(out_prefix + "_events.bin", std::ios::binary);
        fb.open(out_prefix + "_broken.bin", std::ios::binary);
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

    uint64_t ev_off = 0, br_off = 0;
    int imm = 0; double max_res = 0.0, sum_nth = 0.0, sum_nb = 0.0;
    std::vector<int> all_s, wave, ab;
    std::vector<double> lr(lat.N_bonds), rt(lat.N_bonds);
    for (int s = 0; s < n_samples; ++s) {
        RNG rng(seed0 + s);
        std::vector<double> th(lat.N_bonds);
        for (int b = 0; b < lat.N_bonds; ++b) th[b] = draw_weibull(rng, k);
        double Fp = (mode == "dump") ? compute_Fp(sol, th) : -1.0;
        sol.reset();
        ab.clear();
        int n_init = relax_spring(sol, th, F_load, mode == "dump" ? &ab : nullptr, wave);
        std::vector<int> br_ord, br_ev;
        if (mode == "dump") for (int b : ab) { br_ord.push_back(b); br_ev.push_back(-1); }
        bool is_imm = sol.failed; if (is_imm) ++imm;
        double t = 0.0; int nth = 0, ntot = n_init, final_s = is_imm ? n_init : 0;
        std::vector<EvRec> evs;
        while (!sol.failed && nth < 50000) {
            double scale = F_load / sol.K_eff;
            double mlr = -1e300;
            for (int b = 0; b < lat.N_bonds; ++b) {
                if (sol.broken[b]) continue;
                double f_b = std::max(0.0, sol.unit_ext(b) * scale);
                double v = -(th[b] - f_b) / T;
                lr[b] = v; if (v > mlr) mlr = v;
            }
            double sw = 0.0;
            for (int b = 0; b < lat.N_bonds; ++b) if (!sol.broken[b]) { rt[b] = std::exp(lr[b] - mlr); sw += rt[b]; }
            double ldt = std::log(rng.exponential()) - std::log(sw) - mlr;
            double dt = (ldt > 700.0) ? 1e304 : std::exp(ldt);
            t += dt;
            double tgt = rng.uniform() * sw, cum = 0.0; int ch = -1;
            for (int b = 0; b < lat.N_bonds; ++b) if (!sol.broken[b]) { cum += rt[b]; if (cum >= tgt) { ch = b; break; } }
            if (ch < 0) for (int b = lat.N_bonds - 1; b >= 0; --b) if (!sol.broken[b]) { ch = b; break; }
            sol.break_bond(ch);
            ab.clear();
            int ex = sol.failed ? 0 : relax_spring(sol, th, F_load, mode == "dump" ? &ab : nullptr, wave);
            int sz = 1 + ex; ++nth; ntot += sz;
            if (mode == "dump") {
                // Store normalized G = 2 * K_eff / K0 so analyze_v2.py works directly!
                evs.push_back(EvRec{t, dt, 2.0 * sol.K_eff / K0, sz, ntot, ch, 0});
                br_ord.push_back(ch); br_ev.push_back(nth - 1);
                for (int b : ab) { br_ord.push_back(b); br_ev.push_back(nth - 1); }
            }
            if (sol.failed) { final_s = sz; break; }
            else {
                if (nth % 10 == 1) max_res = std::max(max_res, sol.compute_residual());
                if (mode == "pilot") all_s.push_back(sz);
            }
        }
        if (!is_imm) { sum_nth += nth; sum_nb += ntot; }
        if (mode == "dump") {
            fm << s << "," << (seed0 + s) << "," << Fp << "," << F_load << ",1,"
               << (is_imm ? 1 : 0) << "," << n_init << "," << nth << "," << ntot << ","
               << t << "," << final_s << "," << max_res << "," << ev_off << "," << evs.size() << ","
               << br_off << "," << br_ord.size() << "\n";
            fe.write(reinterpret_cast<const char*>(evs.data()), evs.size() * sizeof(EvRec));
            for (size_t i = 0; i < br_ord.size(); ++i) { BrRec r{br_ord[i], br_ev[i]}; fb.write(reinterpret_cast<const char*>(&r), sizeof(r)); }
            ev_off += evs.size(); br_off += br_ord.size();
        }
    }
    int ok = n_samples - imm;
    int smax = all_s.empty() ? 0 : *std::max_element(all_s.begin(), all_s.end());
    int ng1 = 0, ng10 = 0; for (int x : all_s) { if (x > 1) ++ng1; if (x >= 10) ++ng10; }
    std::cout << "SPRING DONE: L=" << L << " K0=" << K0 << " k=" << k << " T=" << T << " ffrac=" << F_frac
              << " Fload=" << F_load << " ok=" << ok << "/" << n_samples << " imm=" << imm
              << " nth=" << (ok ? sum_nth / ok : 0) << " nbrok=" << (ok ? sum_nb / ok : 0)
              << " f_gt1=" << (all_s.empty() ? 0.0 : (double)ng1 / all_s.size())
              << " n_ge10=" << ng10 << " smax=" << smax << " max_res=" << max_res << "\n";
    if (mode == "pilot" && !out_prefix.empty()) {
        std::ofstream fa(out_prefix + "_aval.bin", std::ios::binary);
        fa.write(reinterpret_cast<const char*>(all_s.data()), all_s.size() * sizeof(int32_t));
    }
    return 0;
}
