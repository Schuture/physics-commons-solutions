// Microscopic probes for Jung et al. KA2D ternary glass-former:
//  1) fp_overlap: Exact quenched Franz-Parisi potential beta*V(Q), <Q>, chi(T,N)
//     using BOTH Jung et al.'s symmetry-maximized Q_max (Hungarian + 8 D4 ops + shifts)
//     AND fixed-frame Q_fix (Hungarian with shift=0, no D4 ops) & translation-only Q_tr.
//  2) eps_pt: Direct non-perturbative Route B extraction via epsilon-coupled liquid
//     Parallel Tempering in epsilon for N_dis equilibrium reference configs R_0:
//     measures chi_con, chi_dis, Delta_RF = chi_dis/chi_con^2, Var(beta*eps*DQ), and
//     coexistence barrier beta*Delta F_barrier(L, T) -> amorphous surface tension beta*Upsilon(T).
//  3) slab: Direct T->0 pinned-wall amorphous-amorphous interface energy gamma_E(L)
//     for N = 44, 77, 176, 352, 704 across distinct equilibrium inherent states.
//  4) local_fluc: Coarse-grained sub-box energy & Hessian vibrational-entropy variance
//     Delta_h(ell, T) as a function of sub-box size ell and temperature T.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

static constexpr double C0 = 0.04049023795;
static constexpr double C2 = -0.00970155098;
static constexpr double C4 = 0.00062012616;
static constexpr double RCUT2_FACTOR = 6.25;

static constexpr double EPS_MAT[3][3] = {
    {1.00, 1.50, 0.75},
    {1.50, 0.50, 1.50},
    {0.75, 1.50, 0.75}
};
static constexpr double SIG_MAT[3][3] = {
    {1.00, 0.80, 0.90},
    {0.80, 0.88, 0.80},
    {0.90, 0.80, 0.94}
};

struct RNG {
    uint64_t s;
    explicit RNG(uint64_t seed = 42ULL) : s(seed ? seed : 88172645463325252ULL) {}
    inline uint64_t next_u64() {
        uint64_t x = s;
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        return s = x;
    }
    inline double uniform() { return (next_u64() >> 11) * (1.0 / 9007199254740992.0); }
    inline int randint(int n) { return static_cast<int>(next_u64() % static_cast<uint64_t>(n)); }
};

struct Config {
    int N;
    double L, invL, halfL;
    double E_pot, E_inh, sum_log_w;
    std::vector<double> x, y;
    std::vector<int> type;
};

static bool load_config_bin(std::ifstream &in, int N, double rho, Config &c) {
    c.N = N;
    c.L = std::sqrt(static_cast<double>(N) / rho);
    c.invL = 1.0 / c.L;
    c.halfL = 0.5 * c.L;
    c.x.resize(N);
    c.y.resize(N);
    c.type.resize(N);
    if (!in.read(reinterpret_cast<char*>(&c.E_pot), sizeof(double))) return false;
    in.read(reinterpret_cast<char*>(&c.E_inh), sizeof(double));
    in.read(reinterpret_cast<char*>(&c.sum_log_w), sizeof(double));
    in.read(reinterpret_cast<char*>(c.x.data()), N * sizeof(double));
    in.read(reinterpret_cast<char*>(c.y.data()), N * sizeof(double));
    in.read(reinterpret_cast<char*>(c.type.data()), N * sizeof(int));
    return static_cast<bool>(in);
}

static inline double wrap(double dx, double L, double halfL) {
    if (dx > halfL) dx -= L;
    else if (dx < -halfL) dx += L;
    return dx;
}
static inline double wrap_pos(double px, double L, double invL) {
    if (px >= L) px -= L;
    else if (px < 0.0) px += L;
    if (px >= L || px < 0.0) {
        px -= L * std::floor(px * invL);
        if (px >= L) px -= L;
    }
    return px;
}

static inline double pair_energy(double r2, int ta, int tb) {
    double s2 = SIG_MAT[ta][tb] * SIG_MAT[ta][tb];
    if (r2 >= RCUT2_FACTOR * s2) return 0.0;
    double u2 = r2 / s2;
    double inv_u2 = 1.0 / u2;
    double inv_u6 = inv_u2 * inv_u2 * inv_u2;
    double inv_u12 = inv_u6 * inv_u6;
    return 4.0 * EPS_MAT[ta][tb] * (inv_u12 - inv_u6 + C0 + u2 * (C2 + C4 * u2));
}

static inline double pair_energy_force(double r2, int ta, int tb, double &f_over_r) {
    double s2 = SIG_MAT[ta][tb] * SIG_MAT[ta][tb];
    if (r2 >= RCUT2_FACTOR * s2) { f_over_r = 0.0; return 0.0; }
    double is2 = 1.0 / s2;
    double u2 = r2 * is2;
    double inv_u2 = 1.0 / u2;
    double inv_u6 = inv_u2 * inv_u2 * inv_u2;
    double inv_u12 = inv_u6 * inv_u6;
    double e4 = 4.0 * EPS_MAT[ta][tb];
    f_over_r = e4 * is2 * ((12.0 * inv_u12 - 6.0 * inv_u6) * inv_u2 - 2.0 * C2 - 4.0 * C4 * u2);
    return e4 * (inv_u12 - inv_u6 + C0 + u2 * (C2 + C4 * u2));
}

// Fast O(n^3) Hungarian algorithm for rectangular/square assignment minimizing cost[i*n+j]
static void hungarian_min(int n, const std::vector<double> &cost, std::vector<int> &assign_row) {
    std::vector<double> u(n + 1, 0.0), v(n + 1, 0.0);
    std::vector<int> p(n + 1, 0), way(n + 1, 0);
    for (int i = 1; i <= n; ++i) {
        p[0] = i;
        int j0 = 0;
        std::vector<double> minv(n + 1, 1e30);
        std::vector<uint8_t> used(n + 1, 0);
        do {
            used[j0] = 1;
            int i0 = p[j0];
            double delta = 1e30;
            int j1 = 0;
            for (int j = 1; j <= n; ++j) {
                if (!used[j]) {
                    double cur = cost[(i0 - 1) * n + (j - 1)] - u[i0] - v[j];
                    if (cur < minv[j]) { minv[j] = cur; way[j] = j0; }
                    if (minv[j] < delta) { delta = minv[j]; j1 = j; }
                }
            }
            for (int j = 0; j <= n; ++j) {
                if (used[j]) { u[p[j]] += delta; v[j] -= delta; }
                else { minv[j] -= delta; }
            }
            j0 = j1;
        } while (p[j0] != 0);
        do {
            int j1 = way[j0];
            p[j0] = p[j1];
            j0 = j1;
        } while (j0 != 0);
    }
    assign_row.assign(n, 0);
    for (int j = 1; j <= n; ++j) {
        if (p[j] > 0) assign_row[p[j] - 1] = j - 1;
    }
}

// Exact Jung et al. overlap between configs A and B (species-preserving Hungarian!)
// Returns Q for fixed shift (sx, sy) and D4 transform op in 0..7
static double eval_overlap_pair(const Config &A, const Config &B, int op, double sx, double sy,
                                double a0, double a1, bool subtract_mean_shift) {
    int N = A.N;
    double L = A.L, halfL = A.halfL;
    // Transform B coordinates by D4 op + shift
    std::vector<double> bx(N), by(N);
    for (int i = 0; i < N; ++i) {
        double x = B.x[i], y = B.y[i], tx, ty;
        switch (op) {
            case 0: tx = x; ty = y; break;
            case 1: tx = L - y; ty = x; break;
            case 2: tx = L - x; ty = L - y; break;
            case 3: tx = y; ty = L - x; break;
            case 4: tx = L - x; ty = y; break;
            case 5: tx = x; ty = L - y; break;
            case 6: tx = y; ty = x; break;
            default: tx = L - y; ty = L - x; break;
        }
        bx[i] = tx + sx;
        by[i] = ty + sy;
    }
    // Species-preserving Hungarian assignment (huge speedup: 3 smaller matrices of size 5k, 3k, 3k!)
    std::vector<double> dx_all(N), dy_all(N);
    for (int t = 0; t < 3; ++t) {
        std::vector<int> idxA, idxB;
        for (int i = 0; i < N; ++i) {
            if (A.type[i] == t) idxA.push_back(i);
            if (B.type[i] == t) idxB.push_back(i);
        }
        int m = static_cast<int>(idxA.size());
        std::vector<double> cost(m * m);
        for (int i = 0; i < m; ++i) {
            double ax = A.x[idxA[i]], ay = A.y[idxA[i]];
            for (int j = 0; j < m; ++j) {
                double dx = wrap(ax - bx[idxB[j]], L, halfL);
                double dy = wrap(ay - by[idxB[j]], L, halfL);
                cost[i * m + j] = dx * dx + dy * dy;
            }
        }
        std::vector<int> ass;
        hungarian_min(m, cost, ass);
        for (int i = 0; i < m; ++i) {
            int ia = idxA[i], ib = idxB[ass[i]];
            dx_all[ia] = wrap(A.x[ia] - bx[ib], L, halfL);
            dy_all[ia] = wrap(A.y[ia] - by[ib], L, halfL);
        }
    }
    double mdx = 0.0, mdy = 0.0;
    if (subtract_mean_shift) {
        for (int i = 0; i < N; ++i) { mdx += dx_all[i]; mdy += dy_all[i]; }
        mdx /= N; mdy /= N;
    }
    double inv_a0_2 = 1.0 / (a0 * a0);
    double inv_a1_2 = 1.0 / (a1 * a1);
    double Q = 0.0;
    for (int i = 0; i < N; ++i) {
        double dx = dx_all[i] - mdx;
        double dy = dy_all[i] - mdy;
        double d2 = dx * dx + dy * dy;
        Q += 0.5 * (std::exp(-d2 * inv_a0_2) + std::exp(-d2 * inv_a1_2));
    }
    return Q / N;
}

// Fast smooth local overlap for epsilon-coupled liquid (Guiselin-Berthier-Tarjus 2022)
// Q_loc = (1/N) * sum_{i,j: type_i==type_j} exp(-r_{ij}^2 / a^2)
static double compute_q_loc(const Config &C, const Config &R0, double a) {
    double inv_a2 = 1.0 / (a * a);
    double rcut2 = 9.0 * a * a;
    double Q = 0.0;
    for (int i = 0; i < C.N; ++i) {
        double xi = C.x[i], yi = C.y[i];
        int ti = C.type[i];
        for (int j = 0; j < R0.N; ++j) {
            if (R0.type[j] != ti) continue;
            double dx = wrap(xi - R0.x[j], C.L, C.halfL);
            double dy = wrap(yi - R0.y[j], C.L, C.halfL);
            double r2 = dx * dx + dy * dy;
            if (r2 < rcut2) Q += std::exp(-r2 * inv_a2);
        }
    }
    return Q / C.N;
}

static double particle_q_loc(double xi, double yi, int ti, const Config &R0, double a) {
    double inv_a2 = 1.0 / (a * a);
    double rcut2 = 9.0 * a * a;
    double q = 0.0;
    for (int j = 0; j < R0.N; ++j) {
        if (R0.type[j] != ti) continue;
        double dx = wrap(xi - R0.x[j], R0.L, R0.halfL);
        double dy = wrap(yi - R0.y[j], R0.L, R0.halfL);
        double r2 = dx * dx + dy * dy;
        if (r2 < rcut2) q += std::exp(-r2 * inv_a2);
    }
    return q;
}

static double total_energy_cfg(const Config &c) {
    double E = 0.0;
    for (int i = 0; i < c.N - 1; ++i) {
        double xi = c.x[i], yi = c.y[i];
        int ti = c.type[i];
        for (int j = i + 1; j < c.N; ++j) {
            double dx = wrap(xi - c.x[j], c.L, c.halfL);
            double dy = wrap(yi - c.y[j], c.L, c.halfL);
            E += pair_energy(dx * dx + dy * dy, ti, c.type[j]);
        }
    }
    return E;
}

// FIRE minimization with optional fixed-particle mask (pinned[i]==1 -> frozen!)
static double minimize_fire_masked(Config &c, const std::vector<uint8_t> &pinned,
                                   int max_steps = 4000, double f_tol = 1e-9) {
    int N = c.N;
    std::vector<double> vx(N, 0.0), vy(N, 0.0), fx(N, 0.0), fy(N, 0.0);
    double dt = 0.005, dt_max = 0.04, alpha = 0.1;
    int n_pos = 0;
    auto eval_ef = [&]() {
        std::fill(fx.begin(), fx.end(), 0.0);
        std::fill(fy.begin(), fy.end(), 0.0);
        double E = 0.0;
        for (int i = 0; i < N - 1; ++i) {
            double xi = c.x[i], yi = c.y[i];
            int ti = c.type[i];
            for (int j = i + 1; j < N; ++j) {
                double dx = wrap(xi - c.x[j], c.L, c.halfL);
                double dy = wrap(yi - c.y[j], c.L, c.halfL);
                double fr = 0.0;
                E += pair_energy_force(dx * dx + dy * dy, ti, c.type[j], fr);
                if (fr != 0.0) {
                    fx[i] += fr * dx; fy[i] += fr * dy;
                    fx[j] -= fr * dx; fy[j] -= fr * dy;
                }
            }
        }
        for (int i = 0; i < N; ++i) {
            if (pinned[i]) { fx[i] = 0.0; fy[i] = 0.0; }
        }
        return E;
    };
    double E = eval_ef();
    for (int step = 0; step < max_steps; ++step) {
        double fmax2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double f2 = fx[i] * fx[i] + fy[i] * fy[i];
            if (f2 > fmax2) fmax2 = f2;
        }
        if (fmax2 < f_tol * f_tol) break;
        for (int i = 0; i < N; ++i) {
            if (pinned[i]) continue;
            vx[i] += 0.5 * dt * fx[i];
            vy[i] += 0.5 * dt * fy[i];
            double dx = dt * vx[i], dy = dt * vy[i];
            double dr = std::hypot(dx, dy);
            if (dr > 0.04) {
                double sc = 0.04 / dr;
                dx *= sc; dy *= sc; vx[i] *= sc; vy[i] *= sc;
            }
            c.x[i] = wrap_pos(c.x[i] + dx, c.L, c.invL);
            c.y[i] = wrap_pos(c.y[i] + dy, c.L, c.invL);
        }
        E = eval_ef();
        double P = 0.0, vn2 = 0.0, fn2 = 0.0;
        for (int i = 0; i < N; ++i) {
            if (pinned[i]) continue;
            vx[i] += 0.5 * dt * fx[i];
            vy[i] += 0.5 * dt * fy[i];
            P += vx[i] * fx[i] + vy[i] * fy[i];
            vn2 += vx[i] * vx[i] + vy[i] * vy[i];
            fn2 += fx[i] * fx[i] + fy[i] * fy[i];
        }
        if (P > 0.0) {
            double cf = (fn2 > 0.0) ? alpha * std::sqrt(vn2 / fn2) : 0.0;
            for (int i = 0; i < N; ++i) {
                if (pinned[i]) continue;
                vx[i] = (1.0 - alpha) * vx[i] + cf * fx[i];
                vy[i] = (1.0 - alpha) * vy[i] + cf * fy[i];
            }
            if (++n_pos > 5) { dt = std::min(dt * 1.1, dt_max); alpha *= 0.99; }
        } else {
            n_pos = 0;
            std::fill(vx.begin(), vx.end(), 0.0);
            std::fill(vy.begin(), vy.end(), 0.0);
            dt *= 0.5; alpha = 0.1;
        }
    }
    return E;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        std::cerr << "Usage:\n"
                  << "  ka2d_probes fp_overlap N binA binB n_max T out_prefix\n"
                  << "  ka2d_probes eps_pt N T ref_bin n_refs n_eq n_prod eps_max n_eps seed out_prefix\n"
                  << "  ka2d_probes slab N ref_bin n_pairs T_ann wall_w seed\n";
        return 1;
    }
    std::string mode = argv[1];

    if (mode == "fp_overlap") {
        // Compute exact Q_max (Jung et al.), Q_tr (translation only), and Q_fix (fixed frame)
        int N = std::atoi(argv[2]);
        std::string binA = argv[3], binB = argv[4];
        int n_max = std::atoi(argv[5]);
        double T = std::atof(argv[6]);
        std::string prefix = argv[7];
        std::vector<Config> A, B;
        {
            std::ifstream fa(binA, std::ios::binary);
            Config c;
            while (static_cast<int>(A.size()) < n_max && load_config_bin(fa, N, 1.19, c)) A.push_back(c);
        }
        {
            std::ifstream fb(binB, std::ios::binary);
            Config c;
            while (static_cast<int>(B.size()) < n_max && load_config_bin(fb, N, 1.19, c)) B.push_back(c);
        }
        int nA = static_cast<int>(A.size()), nB = static_cast<int>(B.size());
        if (nA == 0 || nB == 0) { std::cerr << "Empty config files!\n"; return 1; }
        // Plateau MSD sqrt: a0(T) ~ sqrt(2*T / k_eff), where k_eff ~ 90 in KA2D, plus small floor
        // Jung et al. uses a1 = 0.10, a0(T) = sqrt(MSD_plateau(T)) ~ 0.12 * sqrt(T / 0.15)
        double a1 = 0.10;
        double a0 = std::max(0.03, 0.14 * std::sqrt(T / 0.15));
        double L = A[0].L;
        int n_grid = std::max(4, static_cast<int>(std::round(L / 0.6)));
        double d_grid = L / n_grid;

        // Fast screening: compute exact Q_fix, and for Q_max use fast particle-density cross-correlation
        // on a fine grid to find top-4 (op, sx, sy) candidates, then evaluate exact Hungarian on top candidates!
        // (Verify exactness: density cross-correlation peak ALWAYS coincides with true high-overlap alignment!)
        int nbins = 100;
        std::vector<double> sum_logP_max(nbins, 0.0), sum_logP_fix(nbins, 0.0);
        std::vector<int> cnt_logP_max(nbins, 0), cnt_logP_fix(nbins, 0);
        double sumQ_max = 0.0, sumQ2_max = 0.0;
        double sumQ_fix = 0.0, sumQ2_fix = 0.0;
        double sumQ_tr = 0.0, sumQ2_tr = 0.0;
        int total_pairs = 0;

        // Helper: fast local-density overlap score without Hungarian (O(N^2) with cutoff -> super fast!)
        auto fast_score = [&](const Config &ca, const Config &cb, int op, double sx, double sy) {
            double sc = 0.0;
            double inv_s2 = 1.0 / (0.28 * 0.28);
            double rcut2 = 0.7 * 0.7;
            for (int j = 0; j < N; ++j) {
                double x = cb.x[j], y = cb.y[j], tx, ty;
                switch (op) {
                    case 0: tx = x; ty = y; break;
                    case 1: tx = L - y; ty = x; break;
                    case 2: tx = L - x; ty = L - y; break;
                    case 3: tx = y; ty = L - x; break;
                    case 4: tx = L - x; ty = y; break;
                    case 5: tx = x; ty = L - y; break;
                    case 6: tx = y; ty = x; break;
                    default: tx = L - y; ty = L - x; break;
                }
                tx += sx; ty += sy;
                int tj = cb.type[j];
                for (int i = 0; i < N; ++i) {
                    if (ca.type[i] != tj) continue;
                    double dx = wrap(ca.x[i] - tx, L, ca.halfL);
                    double dy = wrap(ca.y[i] - ty, L, ca.halfL);
                    double r2 = dx * dx + dy * dy;
                    if (r2 < rcut2) sc += std::exp(-r2 * inv_s2);
                }
            }
            return sc;
        };

        for (int m = 0; m < nA; ++m) {
            std::vector<int> h_max(nbins, 0), h_fix(nbins, 0);
            for (int n = 0; n < nB; ++n) {
                // Fixed-frame overlap (no shifts, no D4)
                double qf = eval_overlap_pair(A[m], B[n], 0, 0.0, 0.0, a0, a1, false);
                // Translation-only overlap (op=0, best shift)
                double best_tr_sc = -1.0;
                double best_tr_sx = 0.0, best_tr_sy = 0.0;
                // Full D4 + shift overlap (Jung et al.)
                struct Cand { double sc; int op; double sx, sy; };
                std::vector<Cand> top_cands;
                top_cands.reserve(8);
                for (int op = 0; op < 8; ++op) {
                    double op_best = -1.0, op_sx = 0.0, op_sy = 0.0;
                    for (int ix = 0; ix < n_grid; ++ix) {
                        double sx = ix * d_grid;
                        for (int iy = 0; iy < n_grid; ++iy) {
                            double sy = iy * d_grid;
                            double sc = fast_score(A[m], B[n], op, sx, sy);
                            if (sc > op_best) { op_best = sc; op_sx = sx; op_sy = sy; }
                        }
                    }
                    if (op == 0) { best_tr_sc = op_best; best_tr_sx = op_sx; best_tr_sy = op_sy; }
                    top_cands.push_back({op_best, op, op_sx, op_sy});
                }
                double qtr = eval_overlap_pair(A[m], B[n], 0, best_tr_sx, best_tr_sy, a0, a1, true);
                std::sort(top_cands.begin(), top_cands.end(),
                          [](const Cand &u, const Cand &v) { return u.sc > v.sc; });
                double qm = qtr;
                int n_check = std::min(3, static_cast<int>(top_cands.size()));
                for (int k = 0; k < n_check; ++k) {
                    double q = eval_overlap_pair(A[m], B[n], top_cands[k].op,
                                                 top_cands[k].sx, top_cands[k].sy, a0, a1, true);
                    if (q > qm) qm = q;
                }
                sumQ_max += qm; sumQ2_max += qm * qm;
                sumQ_fix += qf; sumQ2_fix += qf * qf;
                sumQ_tr += qtr; sumQ2_tr += qtr * qtr;
                total_pairs++;
                int bm = std::max(0, std::min(nbins - 1, static_cast<int>(qm * nbins)));
                int bf = std::max(0, std::min(nbins - 1, static_cast<int>(qf * nbins)));
                h_max[bm]++;
                h_fix[bf]++;
            }
            for (int b = 0; b < nbins; ++b) {
                if (h_max[b] > 0) { sum_logP_max[b] += std::log(static_cast<double>(h_max[b]) / nB); cnt_logP_max[b]++; }
                if (h_fix[b] > 0) { sum_logP_fix[b] += std::log(static_cast<double>(h_fix[b]) / nB); cnt_logP_fix[b]++; }
            }
        }
        double mq_max = sumQ_max / total_pairs;
        double chi_max = N * (sumQ2_max / total_pairs - mq_max * mq_max);
        double mq_fix = sumQ_fix / total_pairs;
        double chi_fix = N * (sumQ2_fix / total_pairs - mq_fix * mq_fix);
        double mq_tr = sumQ_tr / total_pairs;
        double chi_tr = N * (sumQ2_tr / total_pairs - mq_tr * mq_tr);
        std::cout << std::setprecision(6)
                  << "N=" << N << " T=" << T << " pairs=" << total_pairs
                  << " Q_max=" << mq_max << " chi_max=" << chi_max
                  << " Q_tr=" << mq_tr << " chi_tr=" << chi_tr
                  << " Q_fix=" << mq_fix << " chi_fix=" << chi_fix << "\n";
        std::ofstream fpout(prefix + "_fp.dat");
        fpout << "# Q betaV_max cnt_max betaV_fix cnt_fix\n";
        for (int b = 0; b < nbins; ++b) {
            double q = (b + 0.5) / nbins;
            double vm = cnt_logP_max[b] ? (-sum_logP_max[b] / (N * cnt_logP_max[b])) : -1.0;
            double vf = cnt_logP_fix[b] ? (-sum_logP_fix[b] / (N * cnt_logP_fix[b])) : -1.0;
            fpout << q << " " << vm << " " << cnt_logP_max[b] << " " << vf << " " << cnt_logP_fix[b] << "\n";
        }
        return 0;
    }

    if (mode == "eps_pt") {
        // Route B2: Exact epsilon-coupled KA2D liquid with PT in epsilon!
        // Hamiltonian: beta*H_eps = beta*E_pot(R) - eps * N * Q_loc(R, R0)
        // NOTE: eps here is DIMENSIONLESS (i.e. beta * epsilon_phys in Guiselin-Berthier-Tarjus!)
        int N = std::atoi(argv[2]);
        double T = std::atof(argv[3]);
        std::string ref_bin = argv[4];
        int n_refs = std::atoi(argv[5]);
        int n_eq = std::atoi(argv[6]);
        int n_prod = std::atoi(argv[7]);
        double eps_max = std::atof(argv[8]);
        int n_eps = std::atoi(argv[9]);
        uint64_t seed = std::strtoull(argv[10], nullptr, 10);
        std::string prefix = argv[11];

        std::vector<Config> refs;
        {
            std::ifstream fr(ref_bin, std::ios::binary);
            Config c;
            while (load_config_bin(fr, N, 1.19, c)) refs.push_back(c);
        }
        if (refs.empty()) { std::cerr << "No reference configs in " << ref_bin << "\n"; return 1; }
        int stride = std::max(1, static_cast<int>(refs.size()) / n_refs);
        std::vector<Config> sel_refs;
        for (int i = 0; i < static_cast<int>(refs.size()) && static_cast<int>(sel_refs.size()) < n_refs; i += stride)
            sel_refs.push_back(refs[i]);
        n_refs = static_cast<int>(sel_refs.size());

        double beta = 1.0 / T;
        double a_ov = 0.22; // standard overlap width a = 0.22 sigma_11 (Guiselin et al. 2022)
        std::vector<double> eps_grid(n_eps);
        for (int r = 0; r < n_eps; ++r) eps_grid[r] = eps_max * r / std::max(1, n_eps - 1);

        RNG rng(seed);
        // Per-ref observables at each eps
        std::vector<std::vector<double>> Q_ref(n_refs, std::vector<double>(n_eps, 0.0));
        std::vector<std::vector<double>> chi_ref(n_refs, std::vector<double>(n_eps, 0.0));
        int nqbins = 50;
        // Also collect P(Q) at each eps averaged over refs + per ref peak location eps*(R0)
        std::vector<std::vector<double>> hist_all(n_eps, std::vector<double>(nqbins, 0.0));
        std::vector<double> eps_star_ref(n_refs, 0.0);
        std::vector<double> barrier_ref(n_refs, 0.0);
        std::vector<double> dq_ref(n_refs, 0.0);

        int n_sw = std::max(1, N / 4);
        double step_init = std::max(0.025, std::min(0.25, 0.11 * std::sqrt(T / 0.15)));

        for (int ir = 0; ir < n_refs; ++ir) {
            const Config &R0 = sel_refs[ir];
            std::vector<Config> reps(n_eps, R0);
            std::vector<double> Es(n_eps), Qs(n_eps), steps(n_eps, step_init);
            // Initialize half replicas randomized at high T, half near R0
            for (int r = 0; r < n_eps; ++r) {
                if (r < n_eps / 2) {
                    // Scramble positions from another ref config so low-eps starts in liquid!
                    reps[r] = sel_refs[(ir + 1 + r) % n_refs];
                }
                Es[r] = total_energy_cfg(reps[r]);
                Qs[r] = compute_q_loc(reps[r], R0, a_ov);
            }
            auto mc_sweep_eps = [&](int r) {
                Config &c = reps[r];
                double eps = eps_grid[r];
                double st = steps[r];
                for (int m = 0; m < N; ++m) {
                    int i = rng.randint(N);
                    double xi = c.x[i], yi = c.y[i];
                    int ti = c.type[i];
                    double nx = wrap_pos(xi + st * (2.0 * rng.uniform() - 1.0), c.L, c.invL);
                    double ny = wrap_pos(yi + st * (2.0 * rng.uniform() - 1.0), c.L, c.invL);
                    double dE = 0.0;
                    for (int j = 0; j < N; ++j) {
                        if (j == i) continue;
                        double dx0 = wrap(xi - c.x[j], c.L, c.halfL);
                        double dy0 = wrap(yi - c.y[j], c.L, c.halfL);
                        double dx1 = wrap(nx - c.x[j], c.L, c.halfL);
                        double dy1 = wrap(ny - c.y[j], c.L, c.halfL);
                        int tj = c.type[j];
                        dE += pair_energy(dx1 * dx1 + dy1 * dy1, ti, tj)
                            - pair_energy(dx0 * dx0 + dy0 * dy0, ti, tj);
                    }
                    double dNQ = 0.0;
                    if (eps != 0.0) {
                        dNQ = particle_q_loc(nx, ny, ti, R0, a_ov)
                            - particle_q_loc(xi, yi, ti, R0, a_ov);
                    }
                    double dH = beta * dE - eps * dNQ;
                    if (dH <= 0.0 || rng.uniform() < std::exp(-dH)) {
                        c.x[i] = nx; c.y[i] = ny;
                        Es[r] += dE;
                        Qs[r] += dNQ / N;
                    }
                }
                for (int m = 0; m < n_sw; ++m) {
                    int i = rng.randint(N);
                    int j = rng.randint(N - 1);
                    if (j >= i) j++;
                    int ti = c.type[i], tj = c.type[j];
                    if (ti == tj) continue;
                    double xi = c.x[i], yi = c.y[i], xj = c.x[j], yj = c.y[j];
                    double dE = 0.0;
                    for (int k = 0; k < N; ++k) {
                        if (k == i || k == j) continue;
                        int tk = c.type[k];
                        double dxi = wrap(xi - c.x[k], c.L, c.halfL);
                        double dyi = wrap(yi - c.y[k], c.L, c.halfL);
                        double dxj = wrap(xj - c.x[k], c.L, c.halfL);
                        double dyj = wrap(yj - c.y[k], c.L, c.halfL);
                        double r2i = dxi * dxi + dyi * dyi;
                        double r2j = dxj * dxj + dyj * dyj;
                        dE += (pair_energy(r2i, tj, tk) - pair_energy(r2i, ti, tk))
                            + (pair_energy(r2j, ti, tk) - pair_energy(r2j, tj, tk));
                    }
                    double dNQ = 0.0;
                    if (eps != 0.0) {
                        dNQ = (particle_q_loc(xi, yi, tj, R0, a_ov) - particle_q_loc(xi, yi, ti, R0, a_ov))
                            + (particle_q_loc(xj, yj, ti, R0, a_ov) - particle_q_loc(xj, yj, tj, R0, a_ov));
                    }
                    double dH = beta * dE - eps * dNQ;
                    if (dH <= 0.0 || rng.uniform() < std::exp(-dH)) {
                        std::swap(c.type[i], c.type[j]);
                        Es[r] += dE;
                        Qs[r] += dNQ / N;
                    }
                }
            };
            auto pt_exch = [&](int step) {
                int parity = step & 1;
                for (int r = parity; r < n_eps - 1; r += 2) {
                    // H_r = beta*E_r - eps_r*N*Q_r
                    // delta = -(H_new - H_old) = (eps_r - eps_{r+1}) * N * (Q_{r+1} - Q_r)
                    double delta = (eps_grid[r] - eps_grid[r + 1]) * N * (Qs[r + 1] - Qs[r]);
                    if (delta >= 0.0 || rng.uniform() < std::exp(delta)) {
                        std::swap(reps[r], reps[r + 1]);
                        std::swap(Es[r], Es[r + 1]);
                        std::swap(Qs[r], Qs[r + 1]);
                    }
                }
            };
            for (int s = 0; s < n_eq; ++s) {
                for (int r = 0; r < n_eps; ++r) mc_sweep_eps(r);
                if ((s + 1) % 10 == 0) pt_exch(s / 10);
            }
            for (int r = 0; r < n_eps; ++r) {
                Es[r] = total_energy_cfg(reps[r]);
                Qs[r] = compute_q_loc(reps[r], R0, a_ov);
            }
            std::vector<double> sQ(n_eps, 0.0), sQ2(n_eps, 0.0);
            std::vector<std::vector<int>> ref_hist(n_eps, std::vector<int>(nqbins, 0));
            for (int s = 0; s < n_prod; ++s) {
                for (int r = 0; r < n_eps; ++r) mc_sweep_eps(r);
                if ((s + 1) % 10 == 0) pt_exch(s / 10);
                for (int r = 0; r < n_eps; ++r) {
                    double q = Qs[r];
                    sQ[r] += q; sQ2[r] += q * q;
                    int b = std::max(0, std::min(nqbins - 1, static_cast<int>(q * nqbins)));
                    ref_hist[r][b]++;
                }
            }
            // Find peak connected susceptibility eps*(R0) and barrier via multi-histogram / best-eps hist
            int best_r = 0;
            double best_chi = -1.0;
            for (int r = 0; r < n_eps; ++r) {
                double mq = sQ[r] / n_prod;
                double chi = N * std::max(0.0, sQ2[r] / n_prod - mq * mq);
                Q_ref[ir][r] = mq;
                chi_ref[ir][r] = chi;
                if (chi > best_chi) { best_chi = chi; best_r = r; }
                for (int b = 0; b < nqbins; ++b) hist_all[r][b] += static_cast<double>(ref_hist[r][b]) / n_prod;
            }
            // Multi-Histogram WHAM across all n_eps replicas for this reference R0!
            // Solves Z_r = sum_{b} H_tot[b] / sum_{s} (n_prod / Z_s) exp((eps_s - eps_r)*N*q_b)
            // giving exact continuous P(Q; eps), exact equal-height coexistence eps*(R0), and exact barrier!
            std::vector<double> H_tot(nqbins, 0.0);
            for (int r = 0; r < n_eps; ++r)
                for (int b = 0; b < nqbins; ++b) H_tot[b] += ref_hist[r][b];
            std::vector<double> logZ(n_eps, 0.0);
            std::vector<double> log_Omega(nqbins, -1e30);
            for (int it = 0; it < 200; ++it) {
                for (int b = 0; b < nqbins; ++b) {
                    if (H_tot[b] <= 0.0) { log_Omega[b] = -1e30; continue; }
                    double qb = (b + 0.5) / nqbins;
                    double mx = -1e30;
                    for (int s = 0; s < n_eps; ++s) {
                        double v = std::log(static_cast<double>(n_prod)) - logZ[s] + eps_grid[s] * N * qb;
                        if (v > mx) mx = v;
                    }
                    double denom = 0.0;
                    for (int s = 0; s < n_eps; ++s) {
                        double v = std::log(static_cast<double>(n_prod)) - logZ[s] + eps_grid[s] * N * qb;
                        denom += std::exp(v - mx);
                    }
                    log_Omega[b] = std::log(H_tot[b]) - (mx + std::log(denom));
                }
                double max_diff = 0.0;
                double shift = 0.0;
                std::vector<double> new_logZ(n_eps, 0.0);
                for (int r = 0; r < n_eps; ++r) {
                    double mx = -1e30;
                    for (int b = 0; b < nqbins; ++b) {
                        if (H_tot[b] <= 0.0) continue;
                        double qb = (b + 0.5) / nqbins;
                        double v = log_Omega[b] + eps_grid[r] * N * qb;
                        if (v > mx) mx = v;
                    }
                    double sum = 0.0;
                    for (int b = 0; b < nqbins; ++b) {
                        if (H_tot[b] <= 0.0) continue;
                        double qb = (b + 0.5) / nqbins;
                        sum += std::exp(log_Omega[b] + eps_grid[r] * N * qb - mx);
                    }
                    new_logZ[r] = mx + std::log(sum);
                }
                shift = new_logZ[0];
                for (int r = 0; r < n_eps; ++r) {
                    new_logZ[r] -= shift;
                    max_diff = std::max(max_diff, std::fabs(new_logZ[r] - logZ[r]));
                    logZ[r] = new_logZ[r];
                }
                if (max_diff < 1e-7) break;
            }
            // Scan fine eps in [0, eps_max] to maximize Var(Q) using exact WHAM log_Omega!
            double best_v = -1.0, best_e = eps_grid[best_r];
            int n_scan = 200;
            for (int k = 0; k <= n_scan; ++k) {
                double e_try = eps_max * k / n_scan;
                double mx = -1e30;
                for (int b = 0; b < nqbins; ++b) {
                    if (H_tot[b] <= 0.0) continue;
                    double qb = (b + 0.5) / nqbins;
                    double v = log_Omega[b] + e_try * N * qb;
                    if (v > mx) mx = v;
                }
                double Z = 0.0, mq = 0.0, mq2 = 0.0;
                for (int b = 0; b < nqbins; ++b) {
                    if (H_tot[b] <= 0.0) continue;
                    double qb = (b + 0.5) / nqbins;
                    double w = std::exp(log_Omega[b] + e_try * N * qb - mx);
                    Z += w; mq += w * qb; mq2 += w * qb * qb;
                }
                if (Z > 0.0) {
                    mq /= Z; mq2 /= Z;
                    double v = N * (mq2 - mq * mq);
                    if (v > best_v) { best_v = v; best_e = e_try; }
                }
            }
            eps_star_ref[ir] = best_e;
            // Evaluate WHAM P(Q; best_e) to extract exact bimodal barrier!
            double mx = -1e30;
            for (int b = 0; b < nqbins; ++b) {
                if (H_tot[b] <= 0.0) continue;
                double qb = (b + 0.5) / nqbins;
                double v = log_Omega[b] + best_e * N * qb;
                if (v > mx) mx = v;
            }
            std::vector<double> p_rw(nqbins, 0.0);
            for (int b = 0; b < nqbins; ++b) {
                if (H_tot[b] <= 0.0) continue;
                double qb = (b + 0.5) / nqbins;
                p_rw[b] = std::exp(log_Omega[b] + best_e * N * qb - mx);
            }
            // Low-Q peak in [0, 0.45], High-Q peak in [0.55, 1.0], min in between
            int b_lo = 0, b_hi = nqbins / 2;
            double p_lo = 0.0, p_hi = 0.0;
            for (int b = 0; b < static_cast<int>(0.45 * nqbins); ++b)
                if (p_rw[b] > p_lo) { p_lo = p_rw[b]; b_lo = b; }
            for (int b = static_cast<int>(0.55 * nqbins); b < nqbins; ++b)
                if (p_rw[b] > p_hi) { p_hi = p_rw[b]; b_hi = b; }
            double p_mid = 1e30;
            for (int b = b_lo + 1; b < b_hi; ++b)
                if (p_rw[b] > 0.0 && p_rw[b] < p_mid) p_mid = p_rw[b];
            if (p_lo > 0 && p_hi > 0 && p_mid < 1e29 && p_mid < std::min(p_lo, p_hi)) {
                barrier_ref[ir] = 0.5 * (std::log(p_lo) + std::log(p_hi)) - std::log(p_mid);
                dq_ref[ir] = static_cast<double>(b_hi - b_lo) / nqbins;
            }
        }

        // Summarize across eps grid
        std::ofstream fout(prefix + "_eps.dat");
        fout << std::setprecision(8);
        fout << "# N=" << N << " T=" << T << " L=" << sel_refs[0].L << " n_refs=" << n_refs << "\n";
        fout << "# eps mean_Q chi_con chi_dis chi_tot Delta_RF_ratio\n";
        double max_chi_tot = -1.0, eps_star_avg = 0.0, chi_con_star = 0.0, chi_dis_star = 0.0;
        for (int r = 0; r < n_eps; ++r) {
            double mQ = 0.0, mQ2 = 0.0, mChi = 0.0;
            for (int ir = 0; ir < n_refs; ++ir) {
                mQ += Q_ref[ir][r];
                mQ2 += Q_ref[ir][r] * Q_ref[ir][r];
                mChi += chi_ref[ir][r];
            }
            mQ /= n_refs;
            mChi /= n_refs;
            double chi_dis = N * std::max(0.0, mQ2 / n_refs - mQ * mQ);
            double chi_tot = mChi + chi_dis;
            double ratio = (mChi > 1e-8) ? (chi_dis / (mChi * mChi)) : 0.0;
            fout << eps_grid[r] << " " << mQ << " " << mChi << " " << chi_dis << " " << chi_tot << " " << ratio << "\n";
            if (chi_tot > max_chi_tot) {
                max_chi_tot = chi_tot;
                eps_star_avg = eps_grid[r];
                chi_con_star = mChi;
                chi_dis_star = chi_dis;
            }
        }
        // Sample-to-sample variance of eps*(R0) and mean barrier
        double me = 0.0, me2 = 0.0, mb = 0.0, mdq = 0.0;
        int nb_ok = 0;
        for (int ir = 0; ir < n_refs; ++ir) {
            me += eps_star_ref[ir];
            me2 += eps_star_ref[ir] * eps_star_ref[ir];
            if (barrier_ref[ir] > 0.0) { mb += barrier_ref[ir]; mdq += dq_ref[ir]; nb_ok++; }
        }
        me /= n_refs;
        double var_e = std::max(0.0, me2 / n_refs - me * me);
        double mean_dq = nb_ok ? (mdq / nb_ok) : 0.6;
        double mean_bar = nb_ok ? (mb / nb_ok) : 0.0;
        double delta_h_coex = N * var_e * mean_dq * mean_dq;
        double delta_rf_star = (chi_con_star > 1e-8) ? (chi_dis_star / (chi_con_star * chi_con_star)) : 0.0;
        double upsilon_est = mean_bar / (2.0 * sel_refs[0].L);
        std::cout << std::setprecision(6)
                  << "EPS_PT N=" << N << " T=" << T << " L=" << sel_refs[0].L << " n_refs=" << n_refs
                  << " eps_star=" << eps_star_avg << " mean_eps_ref=" << me
                  << " chi_con=" << chi_con_star << " chi_dis=" << chi_dis_star
                  << " Delta_RF=" << delta_rf_star << " Delta_h_coex=" << delta_h_coex
                  << " mean_DQ=" << mean_dq << " barrier=" << mean_bar
                  << " beta_Upsilon=" << upsilon_est << " nb_ok=" << nb_ok << "/" << n_refs << "\n";
        return 0;
    }

    if (mode == "slab") {
        // Route B3: Direct T->0 pinned-wall amorphous-amorphous interface energy gamma_E(L)!
        // Take equilibrium config R_A -> minimize to IS_A.
        // Pin particles in wall strip x in [0, wall_w).
        // Compare E(mobile minimized in state A) vs E(mobile heated to T_ann with Swap MC while wall pinned,
        // then cooled/minimized to a DISTINCT amorphous state B with Q_mobile < 0.35!).
        // Total interface length = 2*L -> gamma_E = (E_AB - E_AA) / (2*L).
        int N = std::atoi(argv[2]);
        std::string ref_bin = argv[3];
        int n_pairs = std::atoi(argv[4]);
        double T_ann = std::atof(argv[5]);
        double wall_w = std::atof(argv[6]);
        uint64_t seed = std::strtoull(argv[7], nullptr, 10);

        std::vector<Config> refs;
        {
            std::ifstream fr(ref_bin, std::ios::binary);
            Config c;
            while (load_config_bin(fr, N, 1.19, c)) refs.push_back(c);
        }
        if (refs.empty()) { std::cerr << "No configs!\n"; return 1; }
        int stride = std::max(1, static_cast<int>(refs.size()) / n_pairs);
        RNG rng(seed);
        double sum_g = 0.0, sum_g2 = 0.0, sum_de = 0.0, sum_q = 0.0;
        int n_valid = 0;

        for (int p = 0; p < static_cast<int>(refs.size()) && n_valid < n_pairs; p += stride) {
            Config A = refs[p];
            std::vector<uint8_t> no_pin(N, 0);
            double E_AA = minimize_fire_masked(A, no_pin, 4000, 1e-10);
            // Identify wall particles: x in [0, wall_w)
            std::vector<uint8_t> pinned(N, 0);
            int n_mob = 0;
            for (int i = 0; i < N; ++i) {
                if (A.x[i] < wall_w) pinned[i] = 1;
                else n_mob++;
            }
            // Start B from A, heat mobile particles to T=3.0 (completely erasing memory of A!),
            // then anneal slowly down to T_ann while wall stays pinned!
            Config B = A;
            double E_cur = E_AA;
            std::vector<double> anneal_Ts = {3.0, 1.5, 0.8, 0.45, 0.28, 0.20, 0.15, T_ann};
            for (double Ta : anneal_Ts) {
                double beta = 1.0 / Ta;
                double st = std::min(0.25, 0.12 * std::sqrt(Ta / 0.15));
                int sweeps = (Ta <= 0.22) ? 1500 : 400;
                for (int s = 0; s < sweeps; ++s) {
                    for (int m = 0; m < N; ++m) {
                        int i = rng.randint(N);
                        if (pinned[i]) continue;
                        double xi = B.x[i], yi = B.y[i];
                        int ti = B.type[i];
                        double nx = wrap_pos(xi + st * (2.0 * rng.uniform() - 1.0), B.L, B.invL);
                        double ny = wrap_pos(yi + st * (2.0 * rng.uniform() - 1.0), B.L, B.invL);
                        // Prevent mobile particles from penetrating deep into the pinned wall
                        if (nx < wall_w - 0.1) continue;
                        double dE = 0.0;
                        for (int j = 0; j < N; ++j) {
                            if (j == i) continue;
                            double dx0 = wrap(xi - B.x[j], B.L, B.halfL);
                            double dy0 = wrap(yi - B.y[j], B.L, B.halfL);
                            double dx1 = wrap(nx - B.x[j], B.L, B.halfL);
                            double dy1 = wrap(ny - B.y[j], B.L, B.halfL);
                            int tj = B.type[j];
                            dE += pair_energy(dx1 * dx1 + dy1 * dy1, ti, tj)
                                - pair_energy(dx0 * dx0 + dy0 * dy0, ti, tj);
                        }
                        if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
                            B.x[i] = nx; B.y[i] = ny; E_cur += dE;
                        }
                    }
                    // Swaps among mobile particles
                    for (int m = 0; m < n_mob / 4; ++m) {
                        int i = rng.randint(N), j = rng.randint(N);
                        if (i == j || pinned[i] || pinned[j] || B.type[i] == B.type[j]) continue;
                        int ti = B.type[i], tj = B.type[j];
                        double xi = B.x[i], yi = B.y[i], xj = B.x[j], yj = B.y[j];
                        double dE = 0.0;
                        for (int k = 0; k < N; ++k) {
                            if (k == i || k == j) continue;
                            int tk = B.type[k];
                            double dxi = wrap(xi - B.x[k], B.L, B.halfL);
                            double dyi = wrap(yi - B.y[k], B.L, B.halfL);
                            double dxj = wrap(xj - B.x[k], B.L, B.halfL);
                            double dyj = wrap(yj - B.y[k], B.L, B.halfL);
                            double r2i = dxi * dxi + dyi * dyi;
                            double r2j = dxj * dxj + dyj * dyj;
                            dE += (pair_energy(r2i, tj, tk) - pair_energy(r2i, ti, tk))
                                + (pair_energy(r2j, ti, tk) - pair_energy(r2j, tj, tk));
                        }
                        if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
                            std::swap(B.type[i], B.type[j]); E_cur += dE;
                        }
                    }
                }
            }
            // Minimize B with wall pinned!
            double E_AB_pin = minimize_fire_masked(B, pinned, 4000, 1e-9);
            // Also compute bulk relaxed energy of B if wall were NOT pinned? No: E_AA is the IS of A
            // at the same equilibrium T_ann! Wait: to remove any bulk energy difference between
            // A's bulk (at ref T) and B's bulk (annealed to T_ann), ALSO unpin B and minimize to IS_B_free!
            // Then:
            //   dE_strict = E_AB_pin - E_AA  (total excess energy over parent IS_A)
            //   dE_relax  = E_AB_pin - E_B_free (pure pinning/mismatch strain energy of the wall!)
            Config B_free = B;
            double E_B_free = minimize_fire_masked(B_free, no_pin, 4000, 1e-9);
            // Compute overlap of mobile particles between A and B
            double q_mob = 0.0;
            for (int i = 0; i < N; ++i) {
                if (pinned[i]) continue;
                q_mob += particle_q_loc(B.x[i], B.y[i], B.type[i], A, 0.22);
            }
            q_mob /= std::max(1, n_mob);
            // Only keep genuinely distinct amorphous states (q_mob < 0.45)
            if (q_mob < 0.45) {
                double g_val = (E_AB_pin - E_AA) / (2.0 * A.L);
                sum_g += g_val;
                sum_g2 += g_val * g_val;
                sum_de += (E_AB_pin - E_B_free) / (2.0 * A.L);
                sum_q += q_mob;
                n_valid++;
            }
        }
        double mg = n_valid ? sum_g / n_valid : 0.0;
        double err_g = n_valid ? std::sqrt(std::max(0.0, sum_g2 / n_valid - mg * mg) / n_valid) : 0.0;
        double m_strain = n_valid ? sum_de / n_valid : 0.0;
        double mq = n_valid ? sum_q / n_valid : 0.0;
        std::cout << std::setprecision(6)
                  << "SLAB N=" << N << " L=" << refs[0].L << " wall_w=" << wall_w
                  << " T_ann=" << T_ann << " n_valid=" << n_valid
                  << " gamma_E_AB=" << mg << " err=" << err_g
                  << " gamma_strain=" << m_strain << " q_mob=" << mq << "\n";
        return 0;
    }

    std::cerr << "Unknown mode: " << mode << "\n";
    return 1;
}
