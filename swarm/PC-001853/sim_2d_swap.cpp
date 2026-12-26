// Fast 2D polydisperse soft-sphere hybrid swap-MC + MD + FIRE-IS simulator
// Model matches Scalliet, Guiselin & Berthier, PRX 12, 041028 (2022) [arXiv:2207.00491]
// and Ninarello, Berthier & Coslovich, PRX 7, 021039 (2017):
//   v(r) = eps * (sig_ij / r)^12 + c0 + c2*(r/sig_ij)^2 + c4*(r/sig_ij)^4, r/sig_ij < x_c=1.25
//   c0 = -28/x_c^12, c2 = 48/x_c^14, c4 = -21/x_c^16
//   sig_ij = 0.5*(sig_i + sig_j)*(1 - eta*|sig_i - sig_j|), eta=0.2
//   P(sig) = A / sig^3 on [0.73, 1.62], rho = N/L^2 = 1.0, m = 1, eps = 1, k_B = 1
//
// Modes:
//   --mode bench       : benchmark steps/s and NVE energy drift
//   --mode prod        : equilibrate via hybrid swap-MC/MD, then run production MD,
//                        writing compact binary trajectory snapshots + IS snapshots (optional)
//                        and computing C_B(t), F_s^CR(q,t), MSD_CR(t) online.
// Compile: g++ -O3 -march=native -std=c++17 sim_2d_swap.cpp -o sim_2d_swap

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <vector>
#include <chrono>

static constexpr double XC = 1.25;
static constexpr double XC2 = XC * XC;
static constexpr double XC12 = 1.0 / (XC*XC*XC*XC*XC*XC*XC*XC*XC*XC*XC*XC); // 1/1.25^12
static constexpr double C0 = -28.0 * XC12;
static constexpr double C2 = 48.0 * XC12 / XC2;
static constexpr double C4 = -21.0 * XC12 / (XC2 * XC2);
static constexpr double TWO_C2 = 2.0 * C2;
static constexpr double FOUR_C4 = 4.0 * C4;
static constexpr double ETA = 0.2;
static constexpr double SIG_MIN = 0.73;
static constexpr double SIG_MAX = 1.62;
static constexpr double MAX_SIG_IJ = SIG_MAX; // non-additive only reduces sig_ij when sig_i != sig_j
static constexpr double R_CUT_MAX = XC * MAX_SIG_IJ; // 2.025
static constexpr double SKIN = 0.60;
static constexpr double R_LIST_MAX = R_CUT_MAX + SKIN; // 2.625
static constexpr double R_LIST_MAX2 = R_LIST_MAX * R_LIST_MAX;
static constexpr double HALF_SKIN2 = (0.48 * SKIN) * (0.48 * SKIN); // safe rebuild margin

struct RNG {
    uint64_t s;
    explicit RNG(uint64_t seed) : s(seed ? seed : 0x9e3779b97f4a7c15ULL) {}
    inline uint64_t next() {
        uint64_t z = (s += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    inline double uniform() {
        return (next() >> 11) * (1.0 / 9007199254740992.0);
    }
    inline double gaussian() {
        double u1 = uniform();
        if (u1 < 1e-300) u1 = 1e-300;
        double u2 = uniform();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(6.2831853071795864769 * u2);
    }
    inline int uniform_int(int n) {
        return static_cast<int>((next() >> 32) * static_cast<uint64_t>(n) >> 32);
    }
};

struct System {
    int N;
    double rho, L, halfL, invL;
    double T;
    double dt;

    std::vector<double> x, y;       // wrapped positions in [0, L)
    std::vector<double> xu, yu;     // unwrapped positions
    std::vector<double> vx, vy;
    std::vector<double> fx, fy;
    std::vector<double> sig;
    // reference positions when Verlet list was built
    std::vector<double> x0, y0;

    // Cell list
    int ncell;
    double cell_size;
    std::vector<int> cell_head, cell_next;
    std::vector<int> pcell;

    // Verlet list (stored in CSR-like flat arrays: j > i) with cached sij2 and rc2!
    std::vector<int> nl_offset;
    std::vector<int> nl_j;
    std::vector<double> nl_inv_sij2, nl_rc2;
    int nl_rebuilds = 0;
    int nl_check_cnt = 0;

    // For fast swap-MC energy evaluation: list of neighbors (all j != i within R_LIST_MAX)
    // Built on demand during swap sweep (using cell list directly is already O(1) ~18 checks!)
    double pe = 0.0;

    // Scratch arrays for FIRE minimization
    std::vector<double> qx, qy, qvx, qvy, qfx, qfy;
    std::vector<double> sxx, syy, sxy; // per-particle virial stress tensor (IS)

    System(int N_, double rho_, double T_, double dt_)
        : N(N_), rho(rho_), T(T_), dt(dt_),
          x(N_), y(N_), xu(N_), yu(N_), vx(N_), vy(N_), fx(N_), fy(N_),
          sig(N_), x0(N_), y0(N_), pcell(N_), nl_offset(N_ + 1, 0),
          qx(N_), qy(N_), qvx(N_), qvy(N_), qfx(N_), qfy(N_),
          sxx(N_), syy(N_), sxy(N_) {
        L = std::sqrt(static_cast<double>(N) / rho);
        halfL = 0.5 * L;
        invL = 1.0 / L;
        ncell = std::max(3, static_cast<int>(std::floor(L / R_LIST_MAX)));
        cell_size = L / ncell;
        cell_head.assign(ncell * ncell, -1);
        cell_next.assign(N, -1);
    }

    inline double pbc(double d) const {
        if (d > halfL) d -= L;
        else if (d < -halfL) d += L;
        return d;
    }

    inline double wrap(double a) const {
        a -= L * std::floor(a * invL);
        if (a >= L) a -= L;
        if (a < 0.0) a += L;
        return a;
    }

    static inline double sig_ij(double si, double sj) {
        return 0.5 * (si + sj) * (1.0 - ETA * std::fabs(si - sj));
    }

    static inline void pair_eval(double r2, double sij, double& u, double& f_over_r) {
        double sij2 = sij * sij;
        double rc2 = XC2 * sij2;
        if (r2 >= rc2) {
            u = 0.0;
            f_over_r = 0.0;
            return;
        }
        double x2 = r2 / sij2;
        double inv_x2 = 1.0 / x2;
        double inv_x6 = inv_x2 * inv_x2 * inv_x2;
        double inv_x12 = inv_x6 * inv_x6;
        u = inv_x12 + C0 + C2 * x2 + C4 * x2 * x2;
        // F/r = (12*x^-12 - 2*c2*x^2 - 4*c4*x^4) / r^2
        f_over_r = (12.0 * inv_x12 - TWO_C2 * x2 - FOUR_C4 * x2 * x2) / r2;
    }

    static inline double pair_u(double r2, double sij) {
        double sij2 = sij * sij;
        double rc2 = XC2 * sij2;
        if (r2 >= rc2) return 0.0;
        double x2 = r2 / sij2;
        double inv_x2 = 1.0 / x2;
        double inv_x6 = inv_x2 * inv_x2 * inv_x2;
        double inv_x12 = inv_x6 * inv_x6;
        return inv_x12 + C0 + C2 * x2 + C4 * x2 * x2;
    }

    void init_random(RNG& rng) {
        // Stratified inverse-CDF draw from P(sig) = A / sig^3 on [SIG_MIN, SIG_MAX],
        // then rescale strictly so sample mean(sig) == 1.000000 across all seeds and N!
        // (Eliminates O(cv/sqrt(N)) packing-fraction variance; matches Ninarello17 normalization.)
        double imin2 = 1.0 / (SIG_MIN * SIG_MIN);
        double imax2 = 1.0 / (SIG_MAX * SIG_MAX);
        double smean = 0.0;
        for (int i = 0; i < N; ++i) {
            double u = (i + rng.uniform()) / N;
            double inv_s2 = imin2 - u * (imin2 - imax2);
            sig[i] = 1.0 / std::sqrt(inv_s2);
            smean += sig[i];
        }
        smean /= N;
        for (int i = 0; i < N; ++i) sig[i] /= smean;
        // Shuffle diameters randomly
        for (int i = N - 1; i > 0; --i) {
            int j = rng.uniform_int(i + 1);
            std::swap(sig[i], sig[j]);
        }
        // Place on perturbed square lattice to avoid catastrophic overlaps
        int m = static_cast<int>(std::ceil(std::sqrt(static_cast<double>(N))));
        double sp = L / m;
        for (int i = 0; i < N; ++i) {
            int gx = i % m;
            int gy = i / m;
            double px = (gx + 0.5 + 0.2 * (rng.uniform() - 0.5)) * sp;
            double py = (gy + 0.5 + 0.2 * (rng.uniform() - 0.5)) * sp;
            x[i] = wrap(px);
            y[i] = wrap(py);
            xu[i] = x[i];
            yu[i] = y[i];
        }
        draw_velocities(rng, T);
        build_cells_and_nlist();
        compute_forces();
        // Relax initial overlaps gently with FIRE briefly (keeping sig fixed)
        fire_minimize(x, y, fx, fy, 150, 1e-1, false);
        for (int i = 0; i < N; ++i) {
            xu[i] = x[i];
            yu[i] = y[i];
        }
        draw_velocities(rng, T);
        build_cells_and_nlist();
        compute_forces();
    }

    void draw_velocities(RNG& rng, double Temp) {
        double sv = std::sqrt(Temp);
        double vx_cm = 0.0, vy_cm = 0.0;
        for (int i = 0; i < N; ++i) {
            vx[i] = sv * rng.gaussian();
            vy[i] = sv * rng.gaussian();
            vx_cm += vx[i];
            vy_cm += vy[i];
        }
        vx_cm /= N; vy_cm /= N;
        double ke = 0.0;
        for (int i = 0; i < N; ++i) {
            vx[i] -= vx_cm;
            vy[i] -= vy_cm;
            ke += 0.5 * (vx[i] * vx[i] + vy[i] * vy[i]);
        }
        // Rescale to exact T (2N - 2 DOF)
        double target_ke = Temp * (N - 1);
        if (ke > 0.0) {
            double sc = std::sqrt(target_ke / ke);
            for (int i = 0; i < N; ++i) { vx[i] *= sc; vy[i] *= sc; }
        }
    }

    double kinetic_energy() const {
        double ke = 0.0;
        for (int i = 0; i < N; ++i) ke += vx[i] * vx[i] + vy[i] * vy[i];
        return 0.5 * ke;
    }

    double temperature() const {
        return kinetic_energy() / (N - 1);
    }

    void build_cell_list() {
        std::fill(cell_head.begin(), cell_head.end(), -1);
        double inv_cs = 1.0 / cell_size;
        for (int i = 0; i < N; ++i) {
            int cx = static_cast<int>(x[i] * inv_cs);
            int cy = static_cast<int>(y[i] * inv_cs);
            if (cx >= ncell) cx = ncell - 1;
            if (cy >= ncell) cy = ncell - 1;
            if (cx < 0) cx = 0;
            if (cy < 0) cy = 0;
            int c = cy * ncell + cx;
            pcell[i] = c;
            cell_next[i] = cell_head[c];
            cell_head[c] = i;
        }
    }

    void build_cells_and_nlist() {
        build_cell_list();
        nl_j.clear();
        nl_inv_sij2.clear();
        nl_rc2.clear();
        nl_j.reserve(N * 14);
        nl_inv_sij2.reserve(N * 14);
        nl_rc2.reserve(N * 14);
        nl_offset[0] = 0;
        double inv_cs = 1.0 / cell_size;
        for (int i = 0; i < N; ++i) {
            double xi = x[i], yi = y[i], si = sig[i];
            x0[i] = xi; y0[i] = yi;
            int cx = static_cast<int>(xi * inv_cs);
            int cy = static_cast<int>(yi * inv_cs);
            if (cx >= ncell) cx = ncell - 1;
            if (cy >= ncell) cy = ncell - 1;
            for (int dy = -1; dy <= 1; ++dy) {
                int ncy = cy + dy;
                if (ncy < 0) ncy += ncell;
                else if (ncy >= ncell) ncy -= ncell;
                int row = ncy * ncell;
                for (int dx = -1; dx <= 1; ++dx) {
                    int ncx = cx + dx;
                    if (ncx < 0) ncx += ncell;
                    else if (ncx >= ncell) ncx -= ncell;
                    for (int j = cell_head[row + ncx]; j != -1; j = cell_next[j]) {
                        if (j <= i) continue;
                        double rx = pbc(xi - x[j]);
                        double ry = pbc(yi - y[j]);
                        double r2 = rx * rx + ry * ry;
                        if (r2 < R_LIST_MAX2) {
                            double sij = sig_ij(si, sig[j]);
                            double sij2 = sij * sij;
                            nl_j.push_back(j);
                            nl_inv_sij2.push_back(1.0 / sij2);
                            nl_rc2.push_back(XC2 * sij2);
                        }
                    }
                }
            }
            nl_offset[i + 1] = static_cast<int>(nl_j.size());
        }
        nl_rebuilds++;
    }

    // Call after diameter swap-MC to refresh cached sij2/rc2
    void refresh_nlist_sig() {
        for (int i = 0; i < N; ++i) {
            double si = sig[i];
            for (int k = nl_offset[i]; k < nl_offset[i + 1]; ++k) {
                double sij = sig_ij(si, sig[nl_j[k]]);
                double sij2 = sij * sij;
                nl_inv_sij2[k] = 1.0 / sij2;
                nl_rc2[k] = XC2 * sij2;
            }
        }
    }

    inline bool need_rebuild() {
        // Check displacement criterion every 4 steps (safe for SKIN=0.60, max v*4*dt << 0.06)
        if ((++nl_check_cnt & 3) != 0) return false;
        const double* __restrict px = x.data();
        const double* __restrict py = y.data();
        const double* __restrict px0 = x0.data();
        const double* __restrict py0 = y0.data();
        for (int i = 0; i < N; ++i) {
            double dx = px[i] - px0[i];
            if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
            double dy = py[i] - py0[i];
            if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
            if (dx * dx + dy * dy > HALF_SKIN2) return true;
        }
        return false;
    }

    void compute_forces() {
        std::fill(fx.begin(), fx.end(), 0.0);
        std::fill(fy.begin(), fy.end(), 0.0);
        double u_tot = 0.0;
        const double* __restrict px = x.data();
        const double* __restrict py = y.data();
        double* __restrict pfx = fx.data();
        double* __restrict pfy = fy.data();
        const int* __restrict off = nl_offset.data();
        const int* __restrict nlj = nl_j.data();
        const double* __restrict isij2 = nl_inv_sij2.data();
        const double* __restrict rc2a = nl_rc2.data();
        for (int i = 0; i < N; ++i) {
            double xi = px[i], yi = py[i];
            double fxi = pfx[i], fyi = pfy[i];
            int start = off[i], end = off[i + 1];
            for (int k = start; k < end; ++k) {
                int j = nlj[k];
                double rx = xi - px[j];
                if (rx > halfL) rx -= L; else if (rx < -halfL) rx += L;
                double ry = yi - py[j];
                if (ry > halfL) ry -= L; else if (ry < -halfL) ry += L;
                double r2 = rx * rx + ry * ry;
                if (r2 < rc2a[k]) {
                    double x2 = r2 * isij2[k];
                    double inv_x2 = 1.0 / x2;
                    double inv_x6 = inv_x2 * inv_x2 * inv_x2;
                    double inv_x12 = inv_x6 * inv_x6;
                    double x4 = x2 * x2;
                    u_tot += inv_x12 + C0 + C2 * x2 + C4 * x4;
                    double fr = (12.0 * inv_x12 - TWO_C2 * x2 - FOUR_C4 * x4) / r2;
                    double dfx = fr * rx;
                    double dfy = fr * ry;
                    fxi += dfx;
                    fyi += dfy;
                    pfx[j] -= dfx;
                    pfy[j] -= dfy;
                }
            }
            pfx[i] = fxi;
            pfy[i] = fyi;
        }
        pe = u_tot;
    }

    // Compute forces and per-particle virial stress on arbitrary positions px, py
    double compute_forces_and_stress(const std::vector<double>& px,
                                     const std::vector<double>& py,
                                     std::vector<double>& pfx,
                                     std::vector<double>& pfy,
                                     bool do_stress) {
        // Use cell list built from px, py
        std::fill(cell_head.begin(), cell_head.end(), -1);
        double inv_cs = 1.0 / cell_size;
        for (int i = 0; i < N; ++i) {
            int cx = static_cast<int>(px[i] * inv_cs);
            int cy = static_cast<int>(py[i] * inv_cs);
            if (cx >= ncell) cx = ncell - 1;
            if (cy >= ncell) cy = ncell - 1;
            if (cx < 0) cx = 0;
            if (cy < 0) cy = 0;
            int c = cy * ncell + cx;
            cell_next[i] = cell_head[c];
            cell_head[c] = i;
        }
        std::fill(pfx.begin(), pfx.end(), 0.0);
        std::fill(pfy.begin(), pfy.end(), 0.0);
        if (do_stress) {
            std::fill(sxx.begin(), sxx.end(), 0.0);
            std::fill(syy.begin(), syy.end(), 0.0);
            std::fill(sxy.begin(), sxy.end(), 0.0);
        }
        double u_tot = 0.0;
        double rcmax2 = R_CUT_MAX * R_CUT_MAX;
        for (int i = 0; i < N; ++i) {
            double xi = px[i], yi = py[i], si = sig[i];
            int cx = static_cast<int>(xi * inv_cs);
            int cy = static_cast<int>(yi * inv_cs);
            if (cx >= ncell) cx = ncell - 1;
            if (cy >= ncell) cy = ncell - 1;
            for (int dy = -1; dy <= 1; ++dy) {
                int ncy = cy + dy;
                if (ncy < 0) ncy += ncell;
                else if (ncy >= ncell) ncy -= ncell;
                int row = ncy * ncell;
                for (int dx = -1; dx <= 1; ++dx) {
                    int ncx = cx + dx;
                    if (ncx < 0) ncx += ncell;
                    else if (ncx >= ncell) ncx -= ncell;
                    for (int j = cell_head[row + ncx]; j != -1; j = cell_next[j]) {
                        if (j <= i) continue;
                        double rx = pbc(xi - px[j]);
                        double ry = pbc(yi - py[j]);
                        double r2 = rx * rx + ry * ry;
                        if (r2 < rcmax2) {
                            double sij = sig_ij(si, sig[j]);
                            double u, fr;
                            pair_eval(r2, sij, u, fr);
                            if (fr != 0.0) {
                                double dfx = fr * rx;
                                double dfy = fr * ry;
                                pfx[i] += dfx; pfy[i] += dfy;
                                pfx[j] -= dfx; pfy[j] -= dfy;
                                u_tot += u;
                                if (do_stress) {
                                    // virial stress contribution: -0.5 * r_ij * f_ij (per unit area, rho=1)
                                    double wxx = -0.5 * rx * dfx;
                                    double wyy = -0.5 * ry * dfy;
                                    double wxy = -0.5 * rx * dfy;
                                    sxx[i] += wxx; sxx[j] += wxx;
                                    syy[i] += wyy; syy[j] += wyy;
                                    sxy[i] += wxy; sxy[j] += wxy;
                                }
                            }
                        }
                    }
                }
            }
        }
        return u_tot;
    }

    // Fast FIRE minimization (Bitzek et al., PRL 2006)
    int fire_minimize(std::vector<double>& px, std::vector<double>& py,
                      std::vector<double>& pfx, std::vector<double>& pfy,
                      int max_steps = 800, double f_tol = 1e-6, bool do_stress = true) {
        double dt_f = 0.02, dt_max = 0.08, alpha = 0.1;
        double f_inc = 1.1, f_dec = 0.5, f_alpha = 0.99;
        int n_min = 5, n_pos = 0;
        std::fill(qvx.begin(), qvx.end(), 0.0);
        std::fill(qvy.begin(), qvy.end(), 0.0);

        compute_forces_and_stress(px, py, pfx, pfy, false);
        double f2_tol = f_tol * f_tol;
        int step = 0;
        for (; step < max_steps; ++step) {
            double P = 0.0, f2 = 0.0, v2 = 0.0;
            for (int i = 0; i < N; ++i) {
                P += pfx[i] * qvx[i] + pfy[i] * qvy[i];
                f2 += pfx[i] * pfx[i] + pfy[i] * pfy[i];
                v2 += qvx[i] * qvx[i] + qvy[i] * qvy[i];
            }
            if (f2 / N < f2_tol) break;
            double fnorm = std::sqrt(f2);
            double vnorm = std::sqrt(v2);
            if (fnorm > 0.0) {
                double c1 = 1.0 - alpha;
                double c2 = alpha * vnorm / fnorm;
                for (int i = 0; i < N; ++i) {
                    qvx[i] = c1 * qvx[i] + c2 * pfx[i];
                    qvy[i] = c1 * qvy[i] + c2 * pfy[i];
                }
            }
            if (P > 0.0) {
                n_pos++;
                if (n_pos > n_min) {
                    dt_f = std::min(dt_f * f_inc, dt_max);
                    alpha *= f_alpha;
                }
            } else {
                n_pos = 0;
                dt_f *= f_dec;
                alpha = 0.1;
                std::fill(qvx.begin(), qvx.end(), 0.0);
                std::fill(qvy.begin(), qvy.end(), 0.0);
            }
            // Semi-implicit Euler step with max displacement cap for stability
            double max_dr = 0.05;
            double half_dt = 0.5 * dt_f;
            for (int i = 0; i < N; ++i) {
                qvx[i] += half_dt * pfx[i];
                qvy[i] += half_dt * pfy[i];
                double dx = dt_f * qvx[i];
                double dy = dt_f * qvy[i];
                double dr2 = dx * dx + dy * dy;
                if (dr2 > max_dr * max_dr) {
                    double sc = max_dr / std::sqrt(dr2);
                    dx *= sc; dy *= sc;
                    qvx[i] *= sc; qvy[i] *= sc;
                }
                px[i] = wrap(px[i] + dx);
                py[i] = wrap(py[i] + dy);
            }
            compute_forces_and_stress(px, py, pfx, pfy, false);
            for (int i = 0; i < N; ++i) {
                qvx[i] += half_dt * pfx[i];
                qvy[i] += half_dt * pfy[i];
            }
        }
        if (do_stress) {
            compute_forces_and_stress(px, py, pfx, pfy, true);
        }
        return step;
    }

    // Single Velocity-Verlet NVE step
    inline void step_nve() {
        double hdt = 0.5 * dt;
        for (int i = 0; i < N; ++i) {
            vx[i] += hdt * fx[i];
            vy[i] += hdt * fy[i];
            double dx = dt * vx[i];
            double dy = dt * vy[i];
            x[i] = wrap(x[i] + dx);
            y[i] = wrap(y[i] + dy);
            xu[i] += dx;
            yu[i] += dy;
        }
        if (need_rebuild()) build_cells_and_nlist();
        compute_forces();
        for (int i = 0; i < N; ++i) {
            vx[i] += hdt * fx[i];
            vy[i] += hdt * fy[i];
        }
    }

    // Single BAOAB Langevin step (used only during swap-MC equilibration, NOT production!)
    inline void step_langevin(RNG& rng, double gamma) {
        double hdt = 0.5 * dt;
        double c1 = std::exp(-gamma * dt);
        double c2 = std::sqrt((1.0 - c1 * c1) * T);
        for (int i = 0; i < N; ++i) {
            vx[i] += hdt * fx[i];
            vy[i] += hdt * fy[i];
            double dx = hdt * vx[i];
            double dy = hdt * vy[i];
            x[i] = wrap(x[i] + dx);
            y[i] = wrap(y[i] + dy);
            xu[i] += dx;
            yu[i] += dy;
        }
        for (int i = 0; i < N; ++i) {
            vx[i] = c1 * vx[i] + c2 * rng.gaussian();
            vy[i] = c1 * vy[i] + c2 * rng.gaussian();
            double dx = hdt * vx[i];
            double dy = hdt * vy[i];
            x[i] = wrap(x[i] + dx);
            y[i] = wrap(y[i] + dy);
            xu[i] += dx;
            yu[i] += dy;
        }
        if (need_rebuild()) build_cells_and_nlist();
        compute_forces();
        for (int i = 0; i < N; ++i) {
            vx[i] += hdt * fx[i];
            vy[i] += hdt * fy[i];
        }
    }

    // Local potential energy of particle i with diameter si (skipping optional particle skip_j)
    inline double local_energy(int i, double si, int skip_j) const {
        double xi = x[i], yi = y[i];
        double inv_cs = 1.0 / cell_size;
        int cx = static_cast<int>(xi * inv_cs);
        int cy = static_cast<int>(yi * inv_cs);
        if (cx >= ncell) cx = ncell - 1;
        if (cy >= ncell) cy = ncell - 1;
        double u = 0.0;
        double rcmax2 = R_CUT_MAX * R_CUT_MAX;
        for (int dy = -1; dy <= 1; ++dy) {
            int ncy = cy + dy;
            if (ncy < 0) ncy += ncell;
            else if (ncy >= ncell) ncy -= ncell;
            int row = ncy * ncell;
            for (int dx = -1; dx <= 1; ++dx) {
                int ncx = cx + dx;
                if (ncx < 0) ncx += ncell;
                else if (ncx >= ncell) ncx -= ncell;
                for (int j = cell_head[row + ncx]; j != -1; j = cell_next[j]) {
                    if (j == i || j == skip_j) continue;
                    double rx = pbc(xi - x[j]);
                    double ry = pbc(yi - y[j]);
                    double r2 = rx * rx + ry * ry;
                    if (r2 < rcmax2) {
                        u += pair_u(r2, sig_ij(si, sig[j]));
                    }
                }
            }
        }
        return u;
    }

    // Attempt n_attempts swap MC moves (exact Metropolis rule at T)
    int swap_mc(RNG& rng, int n_attempts) {
        build_cell_list();
        int accepted = 0;
        double beta = 1.0 / T;
        for (int a = 0; a < n_attempts; ++a) {
            int i = rng.uniform_int(N);
            int j = rng.uniform_int(N - 1);
            if (j >= i) j++;
            double si = sig[i], sj = sig[j];
            // Note: pair (i,j) energy is unchanged when swapping si <-> sj!
            double u_old = local_energy(i, si, j) + local_energy(j, sj, i);
            double u_new = local_energy(i, sj, j) + local_energy(j, si, i);
            double du = u_new - u_old;
            if (du <= 0.0 || rng.uniform() < std::exp(-beta * du)) {
                sig[i] = sj;
                sig[j] = si;
                pe += du;
                accepted++;
            }
        }
        return accepted;
    }

    void equilibrate_swap(RNG& rng, int n_cycles, int md_steps_per_cycle, int swap_mult,
                          double gamma, double& out_acc_rate) {
        long long tot_att = 0, tot_acc = 0;
        for (int c = 0; c < n_cycles; ++c) {
            for (int s = 0; s < md_steps_per_cycle; ++s) {
                step_langevin(rng, gamma);
            }
            int att = swap_mult * N;
            int acc = swap_mc(rng, att);
            tot_att += att;
            tot_acc += acc;
            refresh_nlist_sig();
            compute_forces(); // update forces after diameter swaps
        }
        out_acc_rate = tot_att ? static_cast<double>(tot_acc) / tot_att : 0.0;
    }

    // C_B(t,0) uses scaled cutoffs for both the reference and retained bonds.
    static double compute_cb(const System& sys,
                             const std::vector<int>& ref_off,
                             const std::vector<int>& ref_nbr,
                             const std::vector<double>& ref_sig,
                             double r_keep = 1.70) {
        double rk2 = r_keep * r_keep;
        double sum = 0.0;
        for (int i = 0; i < sys.N; ++i) {
            int s = ref_off[i], e = ref_off[i + 1];
            int ni = e - s;
            if (ni == 0) { sum += 1.0; continue; }
            int kept = 0;
            double xi = sys.x[i], yi = sys.y[i];
            for (int k = s; k < e; ++k) {
                int j = ref_nbr[k];
                double rx = sys.pbc(xi - sys.x[j]);
                double ry = sys.pbc(yi - sys.y[j]);
                double r2 = rx * rx + ry * ry;
                double sij = sig_ij(ref_sig[i], ref_sig[j]);
                if (r2 < rk2 * sij * sij) kept++;
            }
            sum += static_cast<double>(kept) / ni;
        }
        return sum / sys.N;
    }

    void build_reference_neighbors(std::vector<int>& off, std::vector<int>& nbr,
                                   double r_init, bool scaled) {
        build_cell_list();
        off.assign(N + 1, 0);
        nbr.clear();
        nbr.reserve(N * 8);
        double inv_cs = 1.0 / cell_size;
        for (int i = 0; i < N; ++i) {
            double xi = x[i], yi = y[i];
            int cx = static_cast<int>(xi * inv_cs);
            int cy = static_cast<int>(yi * inv_cs);
            if (cx >= ncell) cx = ncell - 1;
            if (cy >= ncell) cy = ncell - 1;
            for (int dy = -1; dy <= 1; ++dy) {
                int ncy = (cy + dy + ncell) % ncell;
                int row = ncy * ncell;
                for (int dx = -1; dx <= 1; ++dx) {
                    int ncx = (cx + dx + ncell) % ncell;
                    for (int j = cell_head[row + ncx]; j != -1; j = cell_next[j]) {
                        if (j == i) continue;
                        double rx = pbc(xi - x[j]);
                        double ry = pbc(yi - y[j]);
                        double sij = sig_ij(sig[i], sig[j]);
                        double ri = scaled ? r_init * sij : r_init;
                        if (rx * rx + ry * ry < ri * ri) {
                            nbr.push_back(j);
                        }
                    }
                }
            }
            off[i + 1] = static_cast<int>(nbr.size());
        }
    }
};

// Binary trajectory file format:
// Header: int32 magic(0x50433138), int32 N, int32 n_frames, int32 has_is (0 or 1),
//         double L, double T, double dt_frame, double dt_md, uint64 seed,
//         float sig[N]
// Per frame: float xu[N], float yu[N]
// If has_is: float qx_u[N], float qy_u[N], float sxx[N], float syy[N], float sxy[N]

static void write_float_vec(std::ofstream& ofs, const std::vector<double>& v) {
    std::vector<float> buf(v.size());
    for (size_t i = 0; i < v.size(); ++i) buf[i] = static_cast<float>(v[i]);
    ofs.write(reinterpret_cast<const char*>(buf.data()), buf.size() * sizeof(float));
}

int main(int argc, char** argv) {
    std::string mode = "bench";
    int N = 1000;
    double T = 0.15;
    double dt = 0.01;
    uint64_t seed = 42;
    int eq_cycles = 40;
    int eq_md = 100;
    int swap_mult = 10;
    int prod_steps = 10000;
    int frame_every = 100;
    int is_every = 0; // 0 = no FIRE quenching; >0 = quench every is_every frames
    int warm_steps = 2000; // NVE equilibration/decorrelation after swap-MC before recording
    double eq_gamma = 1.0;
    std::string out_path = "";
    std::string stat_path = "";
    int do_cb_log = 0; // print C_B, Fs_CR, MSD_CR at log-spaced times
    double q_wave = 6.9;
    std::string init_state_in = "";
    std::string init_state_out = "";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string { return (i + 1 < argc) ? argv[++i] : ""; };
        if (a == "--mode") mode = next();
        else if (a == "--N") N = std::stoi(next());
        else if (a == "--T") T = std::stod(next());
        else if (a == "--dt") dt = std::stod(next());
        else if (a == "--seed") seed = std::stoull(next());
        else if (a == "--eq_cycles") eq_cycles = std::stoi(next());
        else if (a == "--eq_md") eq_md = std::stoi(next());
        else if (a == "--swap_mult") swap_mult = std::stoi(next());
        else if (a == "--warm_steps") warm_steps = std::stoi(next());
        else if (a == "--prod_steps") prod_steps = std::stoi(next());
        else if (a == "--frame_every") frame_every = std::stoi(next());
        else if (a == "--is_every") is_every = std::stoi(next());
        else if (a == "--eq_gamma") eq_gamma = std::stod(next());
        else if (a == "--out") out_path = next();
        else if (a == "--stat") stat_path = next();
        else if (a == "--cb_log") do_cb_log = std::stoi(next());
        else if (a == "--q") q_wave = std::stod(next());
        else if (a == "--state_in") init_state_in = next();
        else if (a == "--state_out") init_state_out = next();
        else {
            std::cerr << "Unknown arg: " << a << "\n";
            return 1;
        }
    }

    RNG rng(seed);
    System sys(N, 1.0, T, dt);

    if (!init_state_in.empty()) {
        std::ifstream ifs(init_state_in, std::ios::binary);
        if (!ifs) { std::cerr << "Failed to open state_in\n"; return 1; }
        int32_t nin; ifs.read(reinterpret_cast<char*>(&nin), 4);
        if (nin != N) { std::cerr << "N mismatch in state_in\n"; return 1; }
        ifs.read(reinterpret_cast<char*>(sys.x.data()), N * 8);
        ifs.read(reinterpret_cast<char*>(sys.y.data()), N * 8);
        ifs.read(reinterpret_cast<char*>(sys.sig.data()), N * 8);
        for (int i = 0; i < N; ++i) { sys.xu[i] = sys.x[i]; sys.yu[i] = sys.y[i]; }
        sys.draw_velocities(rng, T);
        sys.build_cells_and_nlist();
        sys.compute_forces();
    } else {
        sys.init_random(rng);
    }

    // Equilibrate via hybrid swap-MC + Langevin MD
    double acc_rate = 0.0;
    auto t0 = std::chrono::steady_clock::now();
    if (eq_cycles > 0) {
        sys.equilibrate_swap(rng, eq_cycles, eq_md, swap_mult, eq_gamma, acc_rate);
    }
    auto t1 = std::chrono::steady_clock::now();
    double eq_sec = std::chrono::duration<double>(t1 - t0).count();

    // Save equilibrated state if requested
    if (!init_state_out.empty()) {
        std::ofstream ofs(init_state_out, std::ios::binary);
        int32_t nout = N; ofs.write(reinterpret_cast<const char*>(&nout), 4);
        ofs.write(reinterpret_cast<const char*>(sys.x.data()), N * 8);
        ofs.write(reinterpret_cast<const char*>(sys.y.data()), N * 8);
        ofs.write(reinterpret_cast<const char*>(sys.sig.data()), N * 8);
    }

    // Print mean/std of sigma and equilibrated PE
    double sm = 0, sm2 = 0;
    for (double s : sys.sig) { sm += s; sm2 += s * s; }
    sm /= N; sm2 = std::sqrt(sm2 / N - sm * sm);

    // Draw fresh Maxwell-Boltzmann velocities at target T, run short Langevin warm-up, then pure NVE
    if (warm_steps > 0) {
        sys.draw_velocities(rng, T);
        for (int s = 0; s < warm_steps; ++s) {
            sys.step_langevin(rng, eq_gamma);
        }
    }
    // Zero center-of-mass velocity before entering pure NVE so there is no ballistic COM drift!
    {
        double vx_cm = 0.0, vy_cm = 0.0;
        for (int i = 0; i < N; ++i) { vx_cm += sys.vx[i]; vy_cm += sys.vy[i]; }
        vx_cm /= N; vy_cm /= N;
        for (int i = 0; i < N; ++i) { sys.vx[i] -= vx_cm; sys.vy[i] -= vy_cm; }
    }
    // Check energy and set unwrapped baseline
    for (int i = 0; i < N; ++i) { sys.xu[i] = sys.x[i]; sys.yu[i] = sys.y[i]; }
    double e0 = (sys.pe + sys.kinetic_energy()) / N;
    double pe_start = sys.pe / N;
    double T_start = sys.temperature();

    // The scattering and MSD cages use a fixed radius, as in the archived
    // F_s^CR fit and in the primary displacement analysis. Keep this list
    // separate from the diameter-scaled initial bonds for C_B(t).
    std::vector<int> b_off, b_nbr, cr_off, cr_nbr;
    std::vector<double> x_ref(N), y_ref(N);
    if (do_cb_log) {
        sys.build_reference_neighbors(b_off, b_nbr, 1.45, true);
        sys.build_reference_neighbors(cr_off, cr_nbr, 1.45, false);
    }
    for (int i = 0; i < N; ++i) { x_ref[i] = sys.xu[i]; y_ref[i] = sys.yu[i]; }

    // Prepare binary trajectory output
    std::ofstream traj_ofs;
    int n_frames = (prod_steps / frame_every) + 1;
    int has_is = (is_every > 0) ? is_every : 0; // encode is_every directly in header!
    if (!out_path.empty()) {
        traj_ofs.open(out_path, std::ios::binary);
        int32_t magic = 0x50433138;
        int32_t n32 = N, nf32 = n_frames, hi32 = has_is;
        double dt_frame = frame_every * dt;
        traj_ofs.write(reinterpret_cast<const char*>(&magic), 4);
        traj_ofs.write(reinterpret_cast<const char*>(&n32), 4);
        traj_ofs.write(reinterpret_cast<const char*>(&nf32), 4);
        traj_ofs.write(reinterpret_cast<const char*>(&hi32), 4);
        traj_ofs.write(reinterpret_cast<const char*>(&sys.L), 8);
        traj_ofs.write(reinterpret_cast<const char*>(&T), 8);
        traj_ofs.write(reinterpret_cast<const char*>(&dt_frame), 8);
        traj_ofs.write(reinterpret_cast<const char*>(&dt), 8);
        traj_ofs.write(reinterpret_cast<const char*>(&seed), 8);
        write_float_vec(traj_ofs, sys.sig);
    }

    auto write_frame = [&](int frame_idx) {
        if (!traj_ofs.is_open()) return;
        write_float_vec(traj_ofs, sys.xu);
        write_float_vec(traj_ofs, sys.yu);
        if (has_is && (frame_idx % is_every == 0)) {
            std::copy(sys.x.begin(), sys.x.end(), sys.qx.begin());
            std::copy(sys.y.begin(), sys.y.end(), sys.qy.begin());
            sys.fire_minimize(sys.qx, sys.qy, sys.qfx, sys.qfy, 1200, 1e-6, true);
            // Store unwrapped quenched positions (pbc relative to sys.x)
            std::vector<double> qxu(N), qyu(N);
            for (int i = 0; i < N; ++i) {
                qxu[i] = sys.xu[i] + sys.pbc(sys.qx[i] - sys.x[i]);
                qyu[i] = sys.yu[i] + sys.pbc(sys.qy[i] - sys.y[i]);
            }
            write_float_vec(traj_ofs, qxu);
            write_float_vec(traj_ofs, qyu);
            write_float_vec(traj_ofs, sys.sxx);
            write_float_vec(traj_ofs, sys.syy);
            write_float_vec(traj_ofs, sys.sxy);
        }
    };

    // Prepare log-spaced times for online C_B / Fs_CR / MSD_CR
    std::vector<int> sample_steps;
    if (do_cb_log) {
        int s = 1;
        while (s <= prod_steps) {
            sample_steps.push_back(s);
            int ns = static_cast<int>(std::ceil(s * 1.25));
            s = (ns <= s) ? s + 1 : ns;
        }
        if (sample_steps.empty() || sample_steps.back() != prod_steps) sample_steps.push_back(prod_steps);
    }
    size_t sp = 0;
    std::ofstream stat_ofs;
    if (!stat_path.empty()) {
        stat_ofs.open(stat_path);
        stat_ofs << "step,t,CB,Fs_raw,Fs_CR,MSD_raw,MSD_CR,pe_per_N,T_inst,E_drift\n";
    }

    int frame_idx = 0;
    int rebs_start = sys.nl_rebuilds;
    write_frame(frame_idx++);

    auto t2 = std::chrono::steady_clock::now();
    double max_edrift = 0.0;
    double pe_first_half = 0.0, pe_second_half = 0.0;
    int cnt_first = 0, cnt_second = 0;
    double T_sum = 0.0; int T_cnt = 0;

    for (int step = 1; step <= prod_steps; ++step) {
        sys.step_nve();
        if (step % 100 == 0) {
            double e = (sys.pe + sys.kinetic_energy()) / N;
            double ed = std::fabs(e - e0);
            if (ed > max_edrift) max_edrift = ed;
            double ti = sys.temperature();
            T_sum += ti; T_cnt++;
            if (step <= prod_steps / 2) { pe_first_half += sys.pe / N; cnt_first++; }
            else { pe_second_half += sys.pe / N; cnt_second++; }
        }
        if (step % frame_every == 0) {
            write_frame(frame_idx++);
        }
        if (do_cb_log && sp < sample_steps.size() && step == sample_steps[sp]) {
            double cb = System::compute_cb(sys, b_off, b_nbr, sys.sig, 1.70);
            double fs_raw = 0.0, fs_cr = 0.0, msd_raw = 0.0, msd_cr = 0.0;
            std::vector<double> dx(N), dy(N);
            for (int i = 0; i < N; ++i) {
                dx[i] = sys.xu[i] - x_ref[i];
                dy[i] = sys.yu[i] - y_ref[i];
                msd_raw += dx[i]*dx[i] + dy[i]*dy[i];
                fs_raw += 0.5 * (std::cos(q_wave * dx[i]) + std::cos(q_wave * dy[i]));
            }
            for (int i = 0; i < N; ++i) {
                int s = cr_off[i], e = cr_off[i + 1];
                double mx = 0.0, my = 0.0;
                int ni = e - s;
                if (ni > 0) {
                    for (int k = s; k < e; ++k) { int j = cr_nbr[k]; mx += dx[j]; my += dy[j]; }
                    mx /= ni; my /= ni;
                }
                double cdx = dx[i] - mx, cdy = dy[i] - my;
                msd_cr += cdx*cdx + cdy*cdy;
                fs_cr += 0.5 * (std::cos(q_wave * cdx) + std::cos(q_wave * cdy));
            }
            double e = (sys.pe + sys.kinetic_energy()) / N;
            if (stat_ofs.is_open()) {
                stat_ofs << step << "," << (step * dt) << "," << cb << ","
                         << (fs_raw/N) << "," << (fs_cr/N) << ","
                         << (msd_raw/N) << "," << (msd_cr/N) << ","
                         << (sys.pe/N) << "," << sys.temperature() << "," << (e - e0) << "\n";
            }
            sp++;
        }
    }
    auto t3 = std::chrono::steady_clock::now();
    double prod_sec = std::chrono::duration<double>(t3 - t2).count();
    double pe_end = sys.pe / N;
    double pe1 = cnt_first ? pe_first_half / cnt_first : pe_start;
    double pe2 = cnt_second ? pe_second_half / cnt_second : pe_end;
    double T_avg = T_cnt ? T_sum / T_cnt : T_start;
    double steps_per_sec = prod_steps / std::max(1e-9, prod_sec);

    std::printf("SUMMARY N=%d T=%.4f dt=%.4f seed=%llu sig_mean=%.5f sig_std=%.5f "
                "eq_s=%.2f swap_acc=%.4f prod_s=%.2f steps_s=%.0f nl_reb=%d "
                "T_start=%.5f T_avg=%.5f pe_start=%.5f pe1=%.5f pe2=%.5f pe_end=%.5f "
                "max_Edrift=%.3e frames=%d\n",
                N, T, dt, static_cast<unsigned long long>(seed), sm, sm2,
                eq_sec, acc_rate, prod_sec, steps_per_sec, sys.nl_rebuilds - rebs_start,
                T_start, T_avg, pe_start, pe1, pe2, pe_end, max_edrift, frame_idx);
    return 0;
}
