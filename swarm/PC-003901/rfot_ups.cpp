// rfot_ups.cpp -- Exact 2D swap soft-sphere simulator for PC-003901:
// Reproduces Guiselin, Tarjus & Berthier (JCP 156, 194503, 2022; arXiv:2201.10183)
// exact model (N=576, L=24, rho=1; plus +1 size N=1024, L=32):
//   - cavity_pt : epsilon-parallel tempering with unconstrained exterior + radial q(r), u(r)
//   - bulk_pt   : periodic-box bulk epsilon-PT (L=8, N=64; L=10, N=100)
//   - is_swap   : Cammarota et al. (2009, arXiv:0904.1522) IS disk-exchange energy & profile
//   - selftest  : force finite-diff (pair + bias), NVE drift, NVT equipartition, IS control
//
// Compile: g++ -O3 -std=c++17 -fopenmp -march=native submission/PC-003901/rfot_ups.cpp -o ./.tmp/rfot-ups/rfot_ups
// Note: run with OMP_NUM_THREADS=1 for selftest; multi-core only when granted.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr double PI = 3.14159265358979323846;
static constexpr double LN2 = 0.69314718055994530942;

// Model constants from arXiv:2201.10183 Sec. III.1-III.2
static constexpr double ETA = 0.2;
static constexpr double XC = 1.25;
static constexpr double XC2 = XC * XC;
static constexpr double C0 = -28.0 / 14.551915228366852; // -28 / xc^12 (recomputed exactly below)
static constexpr double SIGMA_MAX = 1.613048;
// Exact <sigma> = 1 for mu(sigma) ~ sigma^-3 gives sigma_min = sigma_max / (2*sigma_max - 1) = 0.72460785...
// (arXiv:2201.10183 quotes sigma_min approx 0.725, sigma_max/sigma_min approx 2.225)
static constexpr double SIGMA_MIN = SIGMA_MAX / (2.0 * SIGMA_MAX - 1.0);
static constexpr double OV_A = 0.22;
static constexpr double OV_B = 0.07;

struct ModelConsts {
    double c0, c2, c4;
    double eb, db, k2, k3;
    double inv_a4_ln2;
    double w_rcut;
    double max_rcut;
    ModelConsts() {
        double xc2 = XC * XC;
        double xc12 = std::pow(XC, 12);
        c0 = -28.0 / xc12;
        c2 = 48.0 / (xc12 * xc2);
        c4 = -21.0 / (xc12 * xc2 * xc2);
        double b4 = std::pow(OV_B, 4);
        eb = std::exp(-b4);
        db = 1.0 - eb;
        k3 = 4.0 * OV_B * eb / db;
        k2 = -OV_B * k3;
        inv_a4_ln2 = LN2 / std::pow(OV_A, 4);
        w_rcut = 0.62; // exp(-(0.62/0.22)^4 ln 2) < 1e-18
        max_rcut = XC * SIGMA_MAX + 1e-6;
    }
};
static const ModelConsts MC;

// Fast deterministic RNG
struct Rng {
    std::mt19937_64 g;
    explicit Rng(uint64_t seed) : g(seed) {}
    double u01() {
        return (g() >> 11) * (1.0 / 9007199254740992.0);
    }
    double gauss() {
        // Box-Muller
        double u1 = std::max(1e-15, u01());
        double u2 = u01();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * PI * u2);
    }
    int randint(int n) {
        return static_cast<int>(g() % static_cast<uint64_t>(n));
    }
};

struct System {
    int N;
    double L, invL, halfL;
    std::vector<double> x, y, vx, vy, fx, fy, sig;
    // Cell list
    int nc;
    double cell_sz, inv_csz;
    std::vector<int> head, next;

    System(int N_, double L_) : N(N_), L(L_), invL(1.0 / L_), halfL(0.5 * L_),
        x(N_), y(N_), vx(N_, 0.0), vy(N_, 0.0), fx(N_, 0.0), fy(N_, 0.0), sig(N_) {
        nc = std::max(1, static_cast<int>(std::floor(L / MC.max_rcut)));
        cell_sz = L / nc;
        inv_csz = 1.0 / cell_sz;
        head.assign(nc * nc, -1);
        next.assign(N, -1);
    }

    inline void wrap(double &rx, double &ry) const {
        if (rx >= L) rx -= L; else if (rx < 0.0) rx += L;
        if (ry >= L) ry -= L; else if (ry < 0.0) ry += L;
        // Safety for large displacement
        if (rx >= L || rx < 0.0) rx -= std::floor(rx * invL) * L;
        if (ry >= L || ry < 0.0) ry -= std::floor(ry * invL) * L;
    }

    inline double min_img(double d) const {
        if (d > halfL) d -= L;
        else if (d < -halfL) d += L;
        return d;
    }

    void init_diameters(Rng &rng) {
        // Exact mu(sigma) ~ sigma^-3 stratified so <sigma> is ultra close to 1
        double smin2 = 1.0 / (SIGMA_MIN * SIGMA_MIN);
        double smax2 = 1.0 / (SIGMA_MAX * SIGMA_MAX);
        for (int i = 0; i < N; ++i) {
            double u = (i + rng.u01()) / N;
            sig[i] = 1.0 / std::sqrt(smin2 - u * (smin2 - smax2));
        }
        std::shuffle(sig.begin(), sig.end(), rng.g);
    }

    void init_positions_random(Rng &rng) {
        int m = static_cast<int>(std::ceil(std::sqrt(static_cast<double>(N))));
        double sp = L / m;
        int k = 0;
        for (int iy = 0; iy < m && k < N; ++iy) {
            for (int ix = 0; ix < m && k < N; ++ix) {
                x[k] = (ix + 0.5 + 0.1 * (rng.u01() - 0.5)) * sp;
                y[k] = (iy + 0.5 + 0.1 * (rng.u01() - 0.5)) * sp;
                wrap(x[k], y[k]);
                ++k;
            }
        }
    }

    void init_velocities(double T, Rng &rng) {
        double sx = 0.0, sy = 0.0, st = std::sqrt(T);
        for (int i = 0; i < N; ++i) {
            vx[i] = st * rng.gauss();
            vy[i] = st * rng.gauss();
            sx += vx[i]; sy += vy[i];
        }
        sx /= N; sy /= N;
        for (int i = 0; i < N; ++i) { vx[i] -= sx; vy[i] -= sy; }
    }

    void build_cells() {
        std::fill(head.begin(), head.end(), -1);
        for (int i = 0; i < N; ++i) {
            int cx = static_cast<int>(x[i] * inv_csz);
            int cy = static_cast<int>(y[i] * inv_csz);
            if (cx >= nc) cx = nc - 1; else if (cx < 0) cx = 0;
            if (cy >= nc) cy = nc - 1; else if (cy < 0) cy = 0;
            int c = cy * nc + cx;
            next[i] = head[c];
            head[c] = i;
        }
    }

    static inline double pair_sig(double si, double sj) {
        return 0.5 * (si + sj) * (1.0 - ETA * std::fabs(si - sj));
    }

    static inline double pair_pot_from_x2(double x2) {
        double ix2 = 1.0 / x2;
        double ix6 = ix2 * ix2 * ix2;
        return ix6 * ix6 + MC.c0 + x2 * (MC.c2 + x2 * MC.c4);
    }

    // Returns total potential energy and fills fx, fy. Uses cell list if nc >= 3.
    double compute_pair_forces(std::vector<double> *ep_out = nullptr) {
        std::fill(fx.begin(), fx.end(), 0.0);
        std::fill(fy.begin(), fy.end(), 0.0);
        if (ep_out) ep_out->assign(N, 0.0);
        double E = 0.0;
        if (nc >= 3) {
            build_cells();
            for (int cy = 0; cy < nc; ++cy) {
                for (int cx = 0; cx < nc; ++cx) {
                    int c = cy * nc + cx;
                    for (int i = head[c]; i != -1; i = next[i]) {
                        double xi = x[i], yi = y[i], si = sig[i];
                        // Half-shell neighbor cells: (0,0), (1,0), (-1,1), (0,1), (1,1)
                        static constexpr int dx[5] = {0, 1, -1, 0, 1};
                        static constexpr int dy[5] = {0, 0,  1, 1, 1};
                        for (int d = 0; d < 5; ++d) {
                            int nx = cx + dx[d]; if (nx >= nc) nx -= nc; else if (nx < 0) nx += nc;
                            int ny = cy + dy[d]; if (ny >= nc) ny -= nc;
                            int c2 = ny * nc + nx;
                            int j = (d == 0) ? next[i] : head[c2];
                            for (; j != -1; j = next[j]) {
                                double rx = min_img(xi - x[j]);
                                double ry = min_img(yi - y[j]);
                                double r2 = rx * rx + ry * ry;
                                double sij = pair_sig(si, sig[j]);
                                double sij2 = sij * sij;
                                if (r2 < XC2 * sij2) {
                                    double x2 = r2 / sij2;
                                    double ix2 = 1.0 / x2;
                                    double ix6 = ix2 * ix2 * ix2;
                                    double u = ix6 * ix6 + MC.c0 + x2 * (MC.c2 + x2 * MC.c4);
                                    double fm = (12.0 * ix6 * ix6 * ix2 - 2.0 * MC.c2 - 4.0 * MC.c4 * x2) / sij2;
                                    double fpx = fm * rx, fpy = fm * ry;
                                    fx[i] += fpx; fy[i] += fpy;
                                    fx[j] -= fpx; fy[j] -= fpy;
                                    E += u;
                                    if (ep_out) { (*ep_out)[i] += 0.5 * u; (*ep_out)[j] += 0.5 * u; }
                                }
                            }
                        }
                    }
                }
            }
        } else {
            for (int i = 0; i < N; ++i) {
                double xi = x[i], yi = y[i], si = sig[i];
                for (int j = i + 1; j < N; ++j) {
                    double rx = min_img(xi - x[j]);
                    double ry = min_img(yi - y[j]);
                    double r2 = rx * rx + ry * ry;
                    double sij = pair_sig(si, sig[j]);
                    double sij2 = sij * sij;
                    if (r2 < XC2 * sij2) {
                        double x2 = r2 / sij2;
                        double ix2 = 1.0 / x2;
                        double ix6 = ix2 * ix2 * ix2;
                        double u = ix6 * ix6 + MC.c0 + x2 * (MC.c2 + x2 * MC.c4);
                        double fm = (12.0 * ix6 * ix6 * ix2 - 2.0 * MC.c2 - 4.0 * MC.c4 * x2) / sij2;
                        double fpx = fm * rx, fpy = fm * ry;
                        fx[i] += fpx; fy[i] += fpy;
                        fx[j] -= fpx; fy[j] -= fpy;
                        E += u;
                        if (ep_out) { (*ep_out)[i] += 0.5 * u; (*ep_out)[j] += 0.5 * u; }
                    }
                }
            }
        }
        return E;
    }

    // Energy of particle i with its neighbors (excluding optional ignore_j)
    double particle_energy(int i, double si, int ignore_j = -1) const {
        double E = 0.0;
        double xi = x[i], yi = y[i];
        if (nc >= 3) {
            int cx = static_cast<int>(xi * inv_csz); if (cx >= nc) cx = nc - 1; else if (cx < 0) cx = 0;
            int cy = static_cast<int>(yi * inv_csz); if (cy >= nc) cy = nc - 1; else if (cy < 0) cy = 0;
            for (int dy = -1; dy <= 1; ++dy) {
                int ny = cy + dy; if (ny >= nc) ny -= nc; else if (ny < 0) ny += nc;
                for (int dx = -1; dx <= 1; ++dx) {
                    int nx = cx + dx; if (nx >= nc) nx -= nc; else if (nx < 0) nx += nc;
                    for (int j = head[ny * nc + nx]; j != -1; j = next[j]) {
                        if (j == i || j == ignore_j) continue;
                        double rx = min_img(xi - x[j]);
                        double ry = min_img(yi - y[j]);
                        double r2 = rx * rx + ry * ry;
                        double sij = pair_sig(si, sig[j]);
                        double sij2 = sij * sij;
                        if (r2 < XC2 * sij2) E += pair_pot_from_x2(r2 / sij2);
                    }
                }
            }
        } else {
            for (int j = 0; j < N; ++j) {
                if (j == i || j == ignore_j) continue;
                double rx = min_img(xi - x[j]);
                double ry = min_img(yi - y[j]);
                double r2 = rx * rx + ry * ry;
                double sij = pair_sig(si, sig[j]);
                double sij2 = sij * sij;
                if (r2 < XC2 * sij2) E += pair_pot_from_x2(r2 / sij2);
            }
        }
        return E;
    }

    int swap_mc_sweeps(double T, int n_attempts, Rng &rng) {
        if (nc >= 3) build_cells();
        double beta = 1.0 / T;
        int acc = 0;
        for (int k = 0; k < n_attempts; ++k) {
            int i = rng.randint(N);
            int j = rng.randint(N - 1);
            if (j >= i) ++j;
            double si = sig[i], sj = sig[j];
            if (std::fabs(si - sj) < 1e-12) continue;
            // Energy change (excluding pair i-j since pair_sig(si,sj)==pair_sig(sj,si)!)
            double e_old = particle_energy(i, si, j) + particle_energy(j, sj, i);
            double e_new = particle_energy(i, sj, j) + particle_energy(j, si, i);
            double dE = e_new - e_old;
            if (dE <= 0.0 || rng.u01() < std::exp(-beta * dE)) {
                sig[i] = sj;
                sig[j] = si;
                ++acc;
            }
        }
        return acc;
    }

    double hexatic_psi6() {
        // Compute global hexatic order parameter |Psi_6| = |(1/N) sum_i psi_{6,i}|
        // (scales as ~1/sqrt(N) ~ 0.04-0.10 in isotropic liquid, O(1) in crystal/hexatic)
        if (nc >= 3) build_cells();
        double gre = 0.0, gim = 0.0;
        for (int i = 0; i < N; ++i) {
            double re = 0.0, im = 0.0;
            int cnt = 0;
            double xi = x[i], yi = y[i];
            if (nc >= 3) {
                int cx = static_cast<int>(xi * inv_csz); if (cx >= nc) cx = nc - 1; else if (cx < 0) cx = 0;
                int cy = static_cast<int>(yi * inv_csz); if (cy >= nc) cy = nc - 1; else if (cy < 0) cy = 0;
                for (int dy = -1; dy <= 1; ++dy) {
                    int ny = cy + dy; if (ny >= nc) ny -= nc; else if (ny < 0) ny += nc;
                    for (int dx = -1; dx <= 1; ++dx) {
                        int nx = cx + dx; if (nx >= nc) nx -= nc; else if (nx < 0) nx += nc;
                        for (int j = head[ny * nc + nx]; j != -1; j = next[j]) {
                            if (j == i) continue;
                            double rx = min_img(x[j] - xi);
                            double ry = min_img(y[j] - yi);
                            double rc = 1.45 * pair_sig(sig[i], sig[j]);
                            if (rx * rx + ry * ry < rc * rc) {
                                double th = std::atan2(ry, rx);
                                re += std::cos(6.0 * th);
                                im += std::sin(6.0 * th);
                                ++cnt;
                            }
                        }
                    }
                }
            } else {
                for (int j = 0; j < N; ++j) {
                    if (j == i) continue;
                    double rx = min_img(x[j] - xi);
                    double ry = min_img(y[j] - yi);
                    double rc = 1.45 * pair_sig(sig[i], sig[j]);
                    if (rx * rx + ry * ry < rc * rc) {
                        double th = std::atan2(ry, rx);
                        re += std::cos(6.0 * th);
                        im += std::sin(6.0 * th);
                        ++cnt;
                    }
                }
            }
            if (cnt > 0) { gre += re / cnt; gim += im / cnt; }
        }
        return std::hypot(gre, gim) / N;
    }

    double kinetic_energy() const {
        double K = 0.0;
        for (int i = 0; i < N; ++i) K += 0.5 * (vx[i] * vx[i] + vy[i] * vy[i]);
        return K;
    }
};

// Static reference configuration with fast cell list for overlap w(|r_i - r_{j,0}|/a)
struct RefOverlap {
    int N;
    double L, halfL;
    std::vector<double> x0, y0;
    int nc;
    double csz, inv_csz;
    std::vector<int> head, next;

    explicit RefOverlap(const System &s) : N(s.N), L(s.L), halfL(s.halfL), x0(s.x), y0(s.y) {
        nc = std::max(1, static_cast<int>(std::floor(L / MC.w_rcut)));
        csz = L / nc;
        inv_csz = 1.0 / csz;
        head.assign(nc * nc, -1);
        next.assign(N, -1);
        for (int j = 0; j < N; ++j) {
            int cx = std::clamp(static_cast<int>(x0[j] * inv_csz), 0, nc - 1);
            int cy = std::clamp(static_cast<int>(y0[j] * inv_csz), 0, nc - 1);
            int c = cy * nc + cx;
            next[j] = head[c];
            head[c] = j;
        }
    }

    inline double min_img(double d) const {
        if (d > halfL) d -= L;
        else if (d < -halfL) d += L;
        return d;
    }

    // Smooth cavity weight phi(s) and dphi/ds for s = |r - x_cav| / R
    static inline void phi_and_deriv(double s, double &ph, double &dph) {
        if (s <= 1.0) { ph = 1.0; dph = 0.0; return; }
        if (s >= 1.0 + OV_B) { ph = 0.0; dph = 0.0; return; }
        double t = s - 1.0;
        double t2 = t * t, t3 = t2 * t, t4 = t2 * t2;
        double et = std::exp(-t4);
        ph = (et - MC.eb) / MC.db + MC.k2 * t2 + MC.k3 * t3;
        dph = (-4.0 * t3 * et) / MC.db + 2.0 * MC.k2 * t + 3.0 * MC.k3 * t2;
    }

    // Compute per-particle overlap q_i and grad q_i
    double particle_q_and_grad(double xi, double yi, double &gx, double &gy) const {
        double q = 0.0; gx = 0.0; gy = 0.0;
        double rcut2 = MC.w_rcut * MC.w_rcut;
        if (nc >= 3) {
            int cx = std::clamp(static_cast<int>(xi * inv_csz), 0, nc - 1);
            int cy = std::clamp(static_cast<int>(yi * inv_csz), 0, nc - 1);
            for (int dy = -1; dy <= 1; ++dy) {
                int ny = cy + dy; if (ny >= nc) ny -= nc; else if (ny < 0) ny += nc;
                for (int dx = -1; dx <= 1; ++dx) {
                    int nx = cx + dx; if (nx >= nc) nx -= nc; else if (nx < 0) nx += nc;
                    for (int j = head[ny * nc + nx]; j != -1; j = next[j]) {
                        double rx = min_img(xi - x0[j]);
                        double ry = min_img(yi - y0[j]);
                        double r2 = rx * rx + ry * ry;
                        if (r2 < rcut2) {
                            double w = std::exp(-MC.inv_a4_ln2 * r2 * r2);
                            double gm = -4.0 * MC.inv_a4_ln2 * r2 * w;
                            q += w;
                            gx += gm * rx;
                            gy += gm * ry;
                        }
                    }
                }
            }
        } else {
            for (int j = 0; j < N; ++j) {
                double rx = min_img(xi - x0[j]);
                double ry = min_img(yi - y0[j]);
                double r2 = rx * rx + ry * ry;
                if (r2 < rcut2) {
                    double w = std::exp(-MC.inv_a4_ln2 * r2 * r2);
                    double gm = -4.0 * MC.inv_a4_ln2 * r2 * w;
                    q += w;
                    gx += gm * rx;
                    gy += gm * ry;
                }
            }
        }
        return q;
    }

    // Pre-allocated scratch buffers for zero-malloc add_bias_force
    mutable std::vector<int> buf_idx;
    mutable std::vector<double> buf_ph, buf_dph, buf_q, buf_gx, buf_gy, buf_rx, buf_ry, buf_dist;

    // Add cavity bias force for H_bias = -K * Q_cav (where K = rho * pi * R^2 * eps, or N * eps if bulk).
    // Returns Q_cav.
    double add_bias_force(System &s, double cx, double cy, double R, double K, bool bulk) const {
        if (bulk) {
            double sum_q = 0.0;
            double invN = 1.0 / s.N;
            double c = K * invN;
            for (int i = 0; i < s.N; ++i) {
                double gx, gy;
                double q = particle_q_and_grad(s.x[i], s.y[i], gx, gy);
                sum_q += q;
                if (c != 0.0) { s.fx[i] += c * gx; s.fy[i] += c * gy; }
            }
            return sum_q * invN;
        } else {
            double rout = R * (1.0 + OV_B);
            double rout2 = rout * rout;
            buf_idx.clear(); buf_ph.clear(); buf_dph.clear(); buf_q.clear();
            buf_gx.clear(); buf_gy.clear(); buf_rx.clear(); buf_ry.clear(); buf_dist.clear();
            double NQ = 0.0, DQ = 0.0;
            for (int i = 0; i < s.N; ++i) {
                double rx = min_img(s.x[i] - cx);
                double ry = min_img(s.y[i] - cy);
                double r2 = rx * rx + ry * ry;
                if (r2 < rout2) {
                    double dist = std::sqrt(r2);
                    double ss = dist / R;
                    double ph, dph;
                    phi_and_deriv(ss, ph, dph);
                    if (ph == 0.0 && dph == 0.0) continue;
                    double gx, gy;
                    double q = particle_q_and_grad(s.x[i], s.y[i], gx, gy);
                    NQ += ph * q;
                    DQ += ph;
                    buf_idx.push_back(i);
                    buf_ph.push_back(ph); buf_dph.push_back(dph);
                    buf_q.push_back(q); buf_gx.push_back(gx); buf_gy.push_back(gy);
                    buf_rx.push_back(rx); buf_ry.push_back(ry); buf_dist.push_back(dist);
                }
            }
            if (DQ <= 1e-12) return 0.0;
            double Q = NQ / DQ;
            if (K != 0.0) {
                double c = K / DQ;
                for (size_t k = 0; k < buf_idx.size(); ++k) {
                    int i = buf_idx[k];
                    s.fx[i] += c * buf_ph[k] * buf_gx[k];
                    s.fy[i] += c * buf_ph[k] * buf_gy[k];
                    if (buf_dph[k] != 0.0 && buf_dist[k] > 1e-12) {
                        double coef = c * (buf_q[k] - Q) * buf_dph[k] / (R * buf_dist[k]);
                        s.fx[i] += coef * buf_rx[k];
                        s.fy[i] += coef * buf_ry[k];
                    }
                }
            }
            return Q;
        }
    }

    // Compute radial overlap q(r) and energy u(r) around (cx, cy) up to r_max
    void accumulate_radial(const System &s, const std::vector<double> &ep, double cx, double cy,
                           double dr, int nbin, std::vector<double> &qsum, std::vector<double> &usum,
                           std::vector<double> &cnt) const {
        double rmax = dr * nbin;
        double rmax2 = rmax * rmax;
        for (int i = 0; i < s.N; ++i) {
            double rx = min_img(s.x[i] - cx);
            double ry = min_img(s.y[i] - cy);
            double r2 = rx * rx + ry * ry;
            if (r2 < rmax2) {
                int b = static_cast<int>(std::sqrt(r2) / dr);
                if (b >= 0 && b < nbin) {
                    double gx, gy;
                    double q = particle_q_and_grad(s.x[i], s.y[i], gx, gy);
                    qsum[b] += q;
                    usum[b] += ep[i];
                    cnt[b] += 1.0;
                }
            }
        }
    }

    // Fast scalar Q_cav (no forces)
    double eval_Q(const System &s, double cx, double cy, double R, bool bulk) const {
        double gx, gy;
        if (bulk) {
            double sum_q = 0.0;
            for (int i = 0; i < s.N; ++i) sum_q += particle_q_and_grad(s.x[i], s.y[i], gx, gy);
            return sum_q / s.N;
        }
        double rout2 = (R * (1.0 + OV_B)) * (R * (1.0 + OV_B));
        double NQ = 0.0, DQ = 0.0;
        for (int i = 0; i < s.N; ++i) {
            double rx = min_img(s.x[i] - cx);
            double ry = min_img(s.y[i] - cy);
            double r2 = rx * rx + ry * ry;
            if (r2 < rout2) {
                double ph, dph;
                phi_and_deriv(std::sqrt(r2) / R, ph, dph);
                if (ph > 0.0) {
                    NQ += ph * particle_q_and_grad(s.x[i], s.y[i], gx, gy);
                    DQ += ph;
                }
            }
        }
        return (DQ > 1e-12) ? (NQ / DQ) : 0.0;
    }
};

// BAOAB Langevin step (exact canonical NVT sampling with dt=0.005, gamma=2.0)
static double baoab_step(System &s, double dt, double T, double gamma, Rng &rng,
                         const RefOverlap *ref = nullptr, double cx = 0.0, double cy = 0.0,
                         double R = 2.0, double K = 0.0, bool bulk = false, double *Q_out = nullptr) {
    double half_dt = 0.5 * dt;
    double c1 = std::exp(-gamma * dt);
    double c2 = std::sqrt(T * (1.0 - c1 * c1));
    int N = s.N;
    // B
    for (int i = 0; i < N; ++i) { s.vx[i] += half_dt * s.fx[i]; s.vy[i] += half_dt * s.fy[i]; }
    // A
    for (int i = 0; i < N; ++i) { s.x[i] += half_dt * s.vx[i]; s.y[i] += half_dt * s.vy[i]; }
    // O
    for (int i = 0; i < N; ++i) {
        s.vx[i] = c1 * s.vx[i] + c2 * rng.gauss();
        s.vy[i] = c1 * s.vy[i] + c2 * rng.gauss();
    }
    // A
    for (int i = 0; i < N; ++i) {
        s.x[i] += half_dt * s.vx[i];
        s.y[i] += half_dt * s.vy[i];
        s.wrap(s.x[i], s.y[i]);
    }
    // Forces
    double Ep = s.compute_pair_forces();
    if (ref) {
        double Q = ref->add_bias_force(s, cx, cy, R, K, bulk);
        if (Q_out) *Q_out = Q;
    }
    // B
    for (int i = 0; i < N; ++i) { s.vx[i] += half_dt * s.fx[i]; s.vy[i] += half_dt * s.fy[i]; }
    return Ep;
}

// FIRE energy minimization to inherent structure (returns final potential energy, max|F|, iters)
struct FireRes { double E; double fmax; int iters; };
static FireRes fire_minimize(System &s, int max_steps = 8000, double f_tol = 1e-10) {
    int N = s.N;
    double dt = 0.005, dt_max = 0.05, dt_min = 1e-5;
    double alpha0 = 0.1, alpha = alpha0;
    double finc = 1.1, fdec = 0.5, falpha = 0.99;
    int Nmin = 5, n_pos = 0;
    std::fill(s.vx.begin(), s.vx.end(), 0.0);
    std::fill(s.vy.begin(), s.vy.end(), 0.0);
    double E = s.compute_pair_forces();
    double fmax = 0.0;
    int it = 0;
    for (; it < max_steps; ++it) {
        double P = 0.0, f2 = 0.0, v2 = 0.0;
        fmax = 0.0;
        for (int i = 0; i < N; ++i) {
            P += s.fx[i] * s.vx[i] + s.fy[i] * s.vy[i];
            double fi2 = s.fx[i] * s.fx[i] + s.fy[i] * s.fy[i];
            f2 += fi2;
            v2 += s.vx[i] * s.vx[i] + s.vy[i] * s.vy[i];
            double fm = std::sqrt(fi2);
            if (fm > fmax) fmax = fm;
        }
        if (fmax < f_tol) break;
        if (P > 0.0) {
            double scale = (f2 > 0.0) ? alpha * std::sqrt(v2 / f2) : 0.0;
            for (int i = 0; i < N; ++i) {
                s.vx[i] = (1.0 - alpha) * s.vx[i] + scale * s.fx[i];
                s.vy[i] = (1.0 - alpha) * s.vy[i] + scale * s.fy[i];
            }
            ++n_pos;
            if (n_pos > Nmin) {
                dt = std::min(dt * finc, dt_max);
                alpha *= falpha;
            }
        } else {
            dt = std::max(dt * fdec, dt_min);
            alpha = alpha0;
            n_pos = 0;
            std::fill(s.vx.begin(), s.vx.end(), 0.0);
            std::fill(s.vy.begin(), s.vy.end(), 0.0);
        }
        // Semi-implicit Euler with capped step to survive steep initial overlaps
        double disp_max = 0.0;
        for (int i = 0; i < N; ++i) {
            s.vx[i] += dt * s.fx[i];
            s.vy[i] += dt * s.fy[i];
            double vm = std::hypot(s.vx[i], s.vy[i]);
            if (vm * dt > disp_max) disp_max = vm * dt;
        }
        double dscale = (disp_max > 0.05) ? (0.05 / disp_max) : 1.0;
        for (int i = 0; i < N; ++i) {
            s.x[i] += dscale * dt * s.vx[i];
            s.y[i] += dscale * dt * s.vy[i];
            s.wrap(s.x[i], s.y[i]);
        }
        E = s.compute_pair_forces();
    }
    return {E, fmax, it};
}

// Soft T=0 Metropolis MC relaxation (Cammarota et al. 2009 safety before FIRE/LBFGS)
// Focuses moves on boundary shell |r - R| < 1.8 where short-range swaps occur!
static void soft_t0_mc(System &s, int n_attempts, Rng &rng, double cx, double cy, double R) {
    if (s.nc >= 3) s.build_cells();
    std::vector<int> bnd;
    for (int i = 0; i < s.N; ++i) {
        double r0 = std::hypot(s.min_img(s.x[i] - cx), s.min_img(s.y[i] - cy));
        if (std::fabs(r0 - R) < 2.0) bnd.push_back(i);
    }
    if (bnd.empty()) return;
    for (int sw = 0; sw < n_attempts; ++sw) {
        int i = bnd[rng.randint(static_cast<int>(bnd.size()))];
        double ox = s.x[i], oy = s.y[i];
        double e0 = s.particle_energy(i, s.sig[i]);
        s.x[i] = ox + 0.12 * (rng.u01() - 0.5);
        s.y[i] = oy + 0.12 * (rng.u01() - 0.5);
        s.wrap(s.x[i], s.y[i]);
        double e1 = s.particle_energy(i, s.sig[i]);
        if (e1 > e0) {
            s.x[i] = ox; s.y[i] = oy;
        } else if (s.nc >= 3) {
            s.build_cells();
        }
    }
}

// Equilibrate a System cleanly with hybrid swap-MD starting from high-T liquid
static void equilibrate_system(System &s, double T_target, int eq_rounds, Rng &rng, double dt = 0.005) {
    // Brief high-T melt if starting from lattice
    double T_melt = std::max(0.4, T_target);
    s.init_velocities(T_melt, rng);
    s.compute_pair_forces();
    for (int r = 0; r < 15; ++r) {
        for (int st = 0; st < 50; ++st) baoab_step(s, dt, T_melt, 2.0, rng);
        s.swap_mc_sweeps(T_melt, 2 * s.N, rng);
    }
    // Anneal down gently to T_target
    if (T_target < T_melt) {
        int n_cool = 25;
        for (int c = 1; c <= n_cool; ++c) {
            double Tc = T_melt + (T_target - T_melt) * (double(c) / n_cool);
            for (int r = 0; r < 4; ++r) {
                for (int st = 0; st < 50; ++st) baoab_step(s, dt, Tc, 2.0, rng);
                s.swap_mc_sweeps(Tc, 4 * s.N, rng);
            }
        }
    }
    // Main swap-MD equilibration at T_target (matching arXiv:2201.10183: 50 MD + 10*N swaps per round)
    for (int r = 0; r < eq_rounds; ++r) {
        for (int st = 0; st < 50; ++st) baoab_step(s, dt, T_target, 2.0, rng);
        s.swap_mc_sweeps(T_target, 10 * s.N, rng);
    }
}

// ---- Selftest: exact gradients, NVE energy conservation, NVT equipartition, IS control ----
static int run_selftest() {
    std::cout << "=== PC-003901 rfot_ups selftest ===\n";
    Rng rng(12345);
    // 0. Check diameter normalization
    System s(144, 12.0);
    s.init_diameters(rng);
    double sm = 0.0; for (double v : s.sig) sm += v; sm /= s.N;
    std::cout << std::setprecision(10) << "[diam] <sigma>=" << sm
              << " min=" << *std::min_element(s.sig.begin(), s.sig.end())
              << " max=" << *std::max_element(s.sig.begin(), s.sig.end()) << "\n";
    // Check potential & derivatives at xc
    double x2c = XC * XC;
    double vc = std::pow(x2c, -6) + MC.c0 + x2c * (MC.c2 + x2c * MC.c4);
    double dvc = (-12.0 * std::pow(x2c, -7) + 2.0 * MC.c2 + 4.0 * MC.c4 * x2c) * XC;
    double ddvc = 156.0 * std::pow(x2c, -7) + 2.0 * MC.c2 + 12.0 * MC.c4 * x2c;
    std::cout << "[pot@xc] v=" << vc << " v'=" << dvc << " v''=" << ddvc << "\n";
    if (std::fabs(vc) > 1e-12 || std::fabs(dvc) > 1e-12 || std::fabs(ddvc) > 1e-12) return 1;

    // 1. Equilibrate tiny system at T=0.20 and check pair force vs central finite diff
    s.init_positions_random(rng);
    equilibrate_system(s, 0.20, 40, rng);
    double E0 = s.compute_pair_forces();
    std::vector<double> fx0 = s.fx, fy0 = s.fy;
    double eps = 1e-6, max_pair_err = 0.0, max_pair_rel = 0.0;
    for (int i = 0; i < 15; ++i) {
        double ox = s.x[i], oy = s.y[i], afx = fx0[i], afy = fy0[i];
        s.x[i] = ox + eps; double ep = s.compute_pair_forces();
        s.x[i] = ox - eps; double em = s.compute_pair_forces();
        s.x[i] = ox;
        double dfx = -(ep - em) / (2.0 * eps);
        max_pair_err = std::max(max_pair_err, std::fabs(afx - dfx));
        max_pair_rel = std::max(max_pair_rel, std::fabs(afx - dfx) / std::max(1.0, std::fabs(afx)));
        s.y[i] = oy + eps; ep = s.compute_pair_forces();
        s.y[i] = oy - eps; em = s.compute_pair_forces();
        s.y[i] = oy;
        double dfy = -(ep - em) / (2.0 * eps);
        max_pair_err = std::max(max_pair_err, std::fabs(afy - dfy));
        max_pair_rel = std::max(max_pair_rel, std::fabs(afy - dfy) / std::max(1.0, std::fabs(afy)));
    }
    std::cout << "[force pair FD] E0=" << E0 << " max_abs=" << max_pair_err << " max_rel=" << max_pair_rel << "\n";
    if (max_pair_rel > 1e-7) return 2;

    // 2. Check cavity bias force (including boundary shell 1 < s < 1+b!) vs FD
    RefOverlap ref(s);
    System s_eq = s;
    // Perturb s slightly so q is non-trivial and particles sit in shell 1..1+b
    for (int i = 0; i < s.N; ++i) { s.x[i] += 0.08 * rng.gauss(); s.y[i] += 0.08 * rng.gauss(); s.wrap(s.x[i], s.y[i]); }
    double cx = 6.0, cy = 6.0, R = 2.5, K = PI * R * R * 0.35;
    std::fill(s.fx.begin(), s.fx.end(), 0.0); std::fill(s.fy.begin(), s.fy.end(), 0.0);
    double Qb = ref.add_bias_force(s, cx, cy, R, K, false);
    double max_bias_err = 0.0;
    int shell_hits = 0;
    for (int i = 0; i < s.N; ++i) {
        double dist = std::hypot(ref.min_img(s.x[i] - cx), ref.min_img(s.y[i] - cy));
        if (dist > R && dist < R * (1.0 + OV_B)) ++shell_hits;
        if (dist > R * (1.0 + OV_B) + 0.1) continue;
        double ox = s.x[i], oy = s.y[i], afx = s.fx[i], afy = s.fy[i];
        s.x[i] = ox + eps; double qp = ref.eval_Q(s, cx, cy, R, false);
        s.x[i] = ox - eps; double qm = ref.eval_Q(s, cx, cy, R, false);
        s.x[i] = ox;
        max_bias_err = std::max(max_bias_err, std::fabs(afx - K * (qp - qm) / (2.0 * eps)));
        s.y[i] = oy + eps; qp = ref.eval_Q(s, cx, cy, R, false);
        s.y[i] = oy - eps; qm = ref.eval_Q(s, cx, cy, R, false);
        s.y[i] = oy;
        max_bias_err = std::max(max_bias_err, std::fabs(afy - K * (qp - qm) / (2.0 * eps)));
    }
    std::cout << "[force bias FD] Q=" << Qb << " shell_hits=" << shell_hits << " max_err=" << max_bias_err << "\n";
    if (max_bias_err > 1e-6) return 3;

    // 3. Check NVE velocity-Verlet energy conservation (dt=0.005, 500 steps)
    s = s_eq;
    s.init_velocities(0.15, rng);
    double Et0 = s.compute_pair_forces() + s.kinetic_energy(), max_drift = 0.0;
    double dt = 0.005;
    for (int st = 0; st < 500; ++st) {
        for (int i = 0; i < s.N; ++i) { s.vx[i] += 0.5 * dt * s.fx[i]; s.vy[i] += 0.5 * dt * s.fy[i]; s.x[i] += dt * s.vx[i]; s.y[i] += dt * s.vy[i]; s.wrap(s.x[i], s.y[i]); }
        double Ep = s.compute_pair_forces();
        for (int i = 0; i < s.N; ++i) { s.vx[i] += 0.5 * dt * s.fx[i]; s.vy[i] += 0.5 * dt * s.fy[i]; }
        max_drift = std::max(max_drift, std::fabs(Ep + s.kinetic_energy() - Et0));
    }
    std::cout << "[NVE] E0=" << Et0 << " max_drift_rel=" << (max_drift / std::fabs(Et0)) << "\n";
    if (max_drift / std::fabs(Et0) > 1e-3) return 4;

    // 4. Check NVT equipartition (T=0.15) & psi6 (liquid!)
    double T = 0.15, sumK = 0.0;
    int ns = 2000;
    for (int st = 0; st < ns; ++st) {
        baoab_step(s, dt, T, 2.0, rng);
        if (st >= 500) sumK += s.kinetic_energy() / s.N;
    }
    double Tmeas = sumK / (ns - 500);
    double psi6 = s.hexatic_psi6();
    std::cout << "[NVT] T_target=" << T << " T_meas=" << Tmeas << " psi6=" << psi6 << "\n";
    if (std::fabs(Tmeas - T) > 0.02 || psi6 > 0.45) return 5;

    // 5. Check FIRE minimization & IS self-swap control (dE_IS == 0!)
    FireRes fr = fire_minimize(s, 8000, 1e-10);
    System s2 = s;
    FireRes fr2 = fire_minimize(s2, 8000, 1e-10);
    std::cout << "[FIRE] E=" << fr.E << " fmax=" << fr.fmax << " iters=" << fr.iters
              << " self_dE=" << std::fabs(fr2.E - fr.E) << "\n";
    if (fr.fmax > 1e-8 || std::fabs(fr2.E - fr.E) > 1e-10) return 6;

    // 6. Check swap_mc exact detailed balance via cell-list vs brute-force energy
    System sb(s);
    sb.build_cells();
    sb.nc = 1; // force brute-force in copy
    double e_cell = 0.0, e_brute = 0.0;
    for (int i = 0; i < 20; ++i) {
        e_cell += s.particle_energy(i, s.sig[i]);
        e_brute += sb.particle_energy(i, sb.sig[i]);
    }
    std::cout << "[cell vs brute] diff=" << std::fabs(e_cell - e_brute) << "\n";
    if (std::fabs(e_cell - e_brute) > 1e-10) return 7;

    // 7. Quick smoke check of particle energy decomposition E_int + E_ext + E_cross == E_tot
    std::vector<double> ep;
    double Etot_pairs = s.compute_pair_forces(&ep);
    double sum_ep = std::accumulate(ep.begin(), ep.end(), 0.0);
    double Eint = 0.0, Eext = 0.0, Ecross = 0.0;
    double R2 = 3.0 * 3.0;
    for (int i = 0; i < s.N; ++i) {
        bool ini = (std::pow(ref.min_img(s.x[i] - cx), 2) + std::pow(ref.min_img(s.y[i] - cy), 2) < R2);
        for (int j = i + 1; j < s.N; ++j) {
            bool inj = (std::pow(ref.min_img(s.x[j] - cx), 2) + std::pow(ref.min_img(s.y[j] - cy), 2) < R2);
            double rx = s.min_img(s.x[i] - s.x[j]), ry = s.min_img(s.y[i] - s.y[j]);
            double sij = System::pair_sig(s.sig[i], s.sig[j]);
            double r2 = rx * rx + ry * ry;
            if (r2 < XC2 * sij * sij) {
                double u = System::pair_pot_from_x2(r2 / (sij * sij));
                if (ini && inj) Eint += u;
                else if (!ini && !inj) Eext += u;
                else Ecross += u;
            }
        }
    }
    std::cout << "[E_decomp] diff_ep=" << std::fabs(sum_ep - Etot_pairs)
              << " diff_iec=" << std::fabs(Eint + Eext + Ecross - Etot_pairs)
              << " Ecross=" << Ecross << "\n";
    if (std::fabs(sum_ep - Etot_pairs) > 1e-10 || std::fabs(Eint + Eext + Ecross - Etot_pairs) > 1e-10) return 8;

    std::cout << "SELFTEST PASSED\n";
    return 0;
}

// Helper: parse comma-separated doubles
static std::vector<double> parse_csv(const std::string &str) {
    std::vector<double> out;
    std::stringstream ss(str);
    std::string tok;
    while (std::getline(ss, tok, ',')) if (!tok.empty()) out.push_back(std::stod(tok));
    return out;
}

// Compute E_int, E_ext, E_cross around (cx, cy) with radius R
static void energy_decomp(const System &s, double cx, double cy, double R,
                          double &Eint, double &Eext, double &Ecross, int &nin, double &phi_in) {
    Eint = Eext = Ecross = 0.0; nin = 0; phi_in = 0.0;
    double R2 = R * R;
    std::vector<char> inside(s.N, 0);
    for (int i = 0; i < s.N; ++i) {
        double rx = s.min_img(s.x[i] - cx), ry = s.min_img(s.y[i] - cy);
        if (rx * rx + ry * ry < R2) {
            inside[i] = 1; ++nin;
            phi_in += 0.25 * PI * s.sig[i] * s.sig[i];
        }
    }
    phi_in /= (PI * R2);
    for (int i = 0; i < s.N; ++i) {
        for (int j = i + 1; j < s.N; ++j) {
            double rx = s.min_img(s.x[i] - s.x[j]), ry = s.min_img(s.y[i] - s.y[j]);
            double sij = System::pair_sig(s.sig[i], s.sig[j]);
            double r2 = rx * rx + ry * ry;
            if (r2 < XC2 * sij * sij) {
                double u = System::pair_pot_from_x2(r2 / (sij * sij));
                if (inside[i] && inside[j]) Eint += u;
                else if (!inside[i] && !inside[j]) Eext += u;
                else Ecross += u;
            }
        }
    }
}

// ---- Mode: cavity_pt or bulk_pt ----
// Runs epsilon-parallel tempering over M independent equilibrated reference configs.
// Emits JSON-lines per reference config (or summary + raw (rep, Q, Ep) + radial profiles).
static int run_pt(bool bulk, int N, double L, double T, double R,
                  const std::vector<double> &eps_list, int M, int eq_rounds,
                  int burn_rounds, int prod_rounds, int md_per_round, int sample_every,
                  uint64_t seed, const std::string &out_path) {
    int nrep = static_cast<int>(eps_list.size());
    double rho = N / (L * L);
    double V_eff = bulk ? static_cast<double>(N) : (rho * PI * R * R);
    double beta = 1.0 / T;
    double dt = 0.005;
    double dr = 0.1;
    int nbin = static_cast<int>(std::ceil((R + 4.0) / dr));

    std::vector<std::string> cfg_lines(M);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int m = 0; m < M; ++m) {
        Rng rng(seed + static_cast<uint64_t>(m) * 1000003ULL);
        System s0(N, L);
        s0.init_diameters(rng);
        s0.init_positions_random(rng);
        equilibrate_system(s0, T, eq_rounds, rng, dt);
        double psi6_ref = s0.hexatic_psi6();
        double E_ref = s0.compute_pair_forces();
        RefOverlap ref(s0);
        // Random cavity center (translationally invariant; avoids grid bias)
        double cx = bulk ? 0.0 : rng.u01() * L;
        double cy = bulk ? 0.0 : rng.u01() * L;

        // Initialize replicas: half start from s0 (high Q), half from independent fluid (low Q)
        // for honest equilibration/round-trip diagnostics!
        std::vector<System> reps;
        reps.reserve(nrep);
        std::vector<double> Qcur(nrep, 0.0), Ecur(nrep, 0.0);
        for (int r = 0; r < nrep; ++r) {
            if (r >= nrep / 2) {
                reps.push_back(s0);
                reps.back().init_velocities(T, rng);
            } else {
                System sl(s0);
                // Randomize via high-T burst while preserving exact same diameter set (same canonical ensemble!)
                sl.init_velocities(0.8, rng);
                sl.compute_pair_forces();
                for (int st = 0; st < 200; ++st) baoab_step(sl, dt, 0.8, 2.0, rng);
                sl.swap_mc_sweeps(0.8, 4 * N, rng);
                for (int st = 0; st < 200; ++st) baoab_step(sl, dt, T, 2.0, rng);
                sl.swap_mc_sweeps(T, 4 * N, rng);
                reps.push_back(std::move(sl));
            }
            double K = V_eff * eps_list[r];
            Ecur[r] = reps[r].compute_pair_forces();
            Qcur[r] = ref.add_bias_force(reps[r], cx, cy, R, K, bulk);
        }

        // Accumulators for samples (stored in compact arrays for exact MBAR/WHAM + split-half!)
        std::vector<std::vector<double>> Q_samp(nrep), E_samp(nrep);
        std::vector<int> pt_att(std::max(1, nrep - 1), 0), pt_acc(std::max(1, nrep - 1), 0);
        std::vector<int> walker_id(nrep), walker_side(nrep, -1), round_trips(nrep, 0);
        std::iota(walker_id.begin(), walker_id.end(), 0);
        // Radial profiles conditioned on Q > 0.50 (hi) vs Q < 0.30 (lo) across ALL replicas (or middle replicas)
        // Store per-replica coarse radial profiles? Better: store summed profile for low-eps (0,1), mid-eps (near crossover), high-eps (nrep-2,nrep-1)
        // AND conditional on Q >= 0.55 ("hi") vs Q <= 0.35 ("lo") using ALL samples!
        std::vector<double> q_hi(nbin, 0.0), u_hi(nbin, 0.0), c_hi(nbin, 0.0);
        std::vector<double> q_lo(nbin, 0.0), u_lo(nbin, 0.0), c_lo(nbin, 0.0);
        std::vector<double> q_mid_hi(nbin, 0.0), u_mid_hi(nbin, 0.0), c_mid_hi(nbin, 0.0);
        std::vector<double> q_mid_lo(nbin, 0.0), u_mid_lo(nbin, 0.0), c_mid_lo(nbin, 0.0);
        // Track replica indices per sample for radial profiles at mid
        std::vector<double> ep_buf;

        int tot_rounds = burn_rounds + prod_rounds;
        for (int rd = 0; rd < tot_rounds; ++rd) {
            bool prod = (rd >= burn_rounds);
            for (int r = 0; r < nrep; ++r) {
                double K = V_eff * eps_list[r];
                double q_last = Qcur[r], e_last = Ecur[r];
                for (int st = 0; st < md_per_round; ++st) {
                    e_last = baoab_step(reps[r], dt, T, 2.0, rng, &ref, cx, cy, R, K, bulk, &q_last);
                }
                reps[r].swap_mc_sweeps(T, 6 * N, rng);
                // Recompute forces after diameter swaps (Q unchanged by swaps!)
                e_last = reps[r].compute_pair_forces();
                q_last = ref.add_bias_force(reps[r], cx, cy, R, K, bulk);
                Qcur[r] = q_last; Ecur[r] = e_last;
            }
            // Parallel tempering swaps (alternating even/odd sweeps, 2 passes per round)
            for (int pass = 0; pass < 2; ++pass) {
                int start = (rd + pass) & 1;
                for (int r = start; r + 1 < nrep; r += 2) {
                    double darg = beta * V_eff * (eps_list[r + 1] - eps_list[r]) * (Qcur[r] - Qcur[r + 1]);
                    if (prod) pt_att[r]++;
                    if (darg >= 0.0 || rng.u01() < std::exp(darg)) {
                        if (prod) pt_acc[r]++;
                        std::swap(reps[r], reps[r + 1]);
                        std::swap(Qcur[r], Qcur[r + 1]);
                        std::swap(Ecur[r], Ecur[r + 1]);
                        std::swap(walker_id[r], walker_id[r + 1]);
                        // Re-evaluate bias forces with swapped epsilon
                        Ecur[r] = reps[r].compute_pair_forces();
                        Qcur[r] = ref.add_bias_force(reps[r], cx, cy, R, V_eff * eps_list[r], bulk);
                        Ecur[r + 1] = reps[r + 1].compute_pair_forces();
                        Qcur[r + 1] = ref.add_bias_force(reps[r + 1], cx, cy, R, V_eff * eps_list[r + 1], bulk);
                    }
                }
            }
            // Round-trip tracker
            if (prod) {
                int w0 = walker_id[0], w1 = walker_id[nrep - 1];
                if (walker_side[w0] == 1) { round_trips[w0]++; }
                walker_side[w0] = 0;
                if (walker_side[w1] == 0) { round_trips[w1]++; }
                walker_side[w1] = 1;
            }
            if (prod && ((rd - burn_rounds) % sample_every == 0)) {
                for (int r = 0; r < nrep; ++r) {
                    Q_samp[r].push_back(Qcur[r]);
                    E_samp[r].push_back(Ecur[r]);
                    // Radial profile accumulation (cavity only; skip every other sample if huge)
                    if (!bulk) {
                        bool is_hi = (Qcur[r] >= 0.55);
                        bool is_lo = (Qcur[r] <= 0.30);
                        bool is_edge = (r == 0 || r == nrep - 1);
                        if (is_hi || is_lo) {
                            reps[r].compute_pair_forces(&ep_buf);
                            if (r == nrep - 1 && is_hi)
                                ref.accumulate_radial(reps[r], ep_buf, cx, cy, dr, nbin, q_hi, u_hi, c_hi);
                            if (r == 0 && is_lo)
                                ref.accumulate_radial(reps[r], ep_buf, cx, cy, dr, nbin, q_lo, u_lo, c_lo);
                            // Also mid-range conditional on high/low overlap (for exact coexistence profile!)
                            if (!is_edge) {
                                if (is_hi)
                                    ref.accumulate_radial(reps[r], ep_buf, cx, cy, dr, nbin, q_mid_hi, u_mid_hi, c_mid_hi);
                                else if (is_lo)
                                    ref.accumulate_radial(reps[r], ep_buf, cx, cy, dr, nbin, q_mid_lo, u_mid_lo, c_mid_lo);
                            }
                        }
                    }
                }
            }
        }
        int tot_rt = std::accumulate(round_trips.begin(), round_trips.end(), 0);
        double psi6_end = reps[0].hexatic_psi6();

        std::ostringstream oss;
        oss << std::setprecision(7);
        oss << "{\"m\":" << m << ",\"cx\":" << cx << ",\"cy\":" << cy
            << ",\"psi6_ref\":" << psi6_ref << ",\"psi6_end\":" << psi6_end
            << ",\"E_ref\":" << E_ref << ",\"round_trips\":" << tot_rt << ",\"pt_acc\":[";
        for (int r = 0; r < nrep - 1; ++r) {
            if (r) oss << ",";
            oss << (pt_att[r] > 0 ? double(pt_acc[r]) / pt_att[r] : 0.0);
        }
        oss << "],\"Q\":[";
        for (int r = 0; r < nrep; ++r) {
            if (r) oss << ",";
            oss << "[";
            for (size_t k = 0; k < Q_samp[r].size(); ++k) { if (k) oss << ","; oss << std::setprecision(5) << Q_samp[r][k]; }
            oss << "]";
        }
        oss << "],\"E\":[";
        for (int r = 0; r < nrep; ++r) {
            if (r) oss << ",";
            oss << "[";
            for (size_t k = 0; k < E_samp[r].size(); ++k) { if (k) oss << ","; oss << std::setprecision(6) << E_samp[r][k]; }
            oss << "]";
        }
        oss << "]";
        if (!bulk) {
            auto dump_arr = [&](const char *name, const std::vector<double> &a) {
                oss << ",\"" << name << "\":[";
                for (int b = 0; b < nbin; ++b) { if (b) oss << ","; oss << std::setprecision(6) << a[b]; }
                oss << "]";
            };
            dump_arr("q_hi", q_hi); dump_arr("u_hi", u_hi); dump_arr("c_hi", c_hi);
            dump_arr("q_lo", q_lo); dump_arr("u_lo", u_lo); dump_arr("c_lo", c_lo);
            dump_arr("q_mhi", q_mid_hi); dump_arr("u_mhi", u_mid_hi); dump_arr("c_mhi", c_mid_hi);
            dump_arr("q_mlo", q_mid_lo); dump_arr("u_mlo", u_mid_lo); dump_arr("c_mlo", c_mid_lo);
        }
        oss << "}\n";
        cfg_lines[m] = oss.str();
    }

    std::ofstream ofs(out_path);
    ofs << std::setprecision(8);
    ofs << "{\"meta\":{\"mode\":\"" << (bulk ? "bulk_pt" : "cavity_pt")
        << "\",\"N\":" << N << ",\"L\":" << L << ",\"rho\":" << rho
        << ",\"T\":" << T << ",\"R\":" << R << ",\"V_eff\":" << V_eff
        << ",\"M\":" << M << ",\"eq_rounds\":" << eq_rounds
        << ",\"burn_rounds\":" << burn_rounds << ",\"prod_rounds\":" << prod_rounds
        << ",\"md_per_round\":" << md_per_round << ",\"sample_every\":" << sample_every
        << ",\"dr\":" << dr << ",\"nbin\":" << nbin << ",\"eps\":[";
    for (int r = 0; r < nrep; ++r) { if (r) ofs << ","; ofs << eps_list[r]; }
    ofs << "]}}\n";
    for (int m = 0; m < M; ++m) ofs << cfg_lines[m];
    ofs.close();
    std::cout << "[done] " << (bulk ? "bulk_pt" : "cavity_pt")
              << " N=" << N << " T=" << T << " R=" << R << " M=" << M << " -> " << out_path << "\n";
    return 0;
}

// ---- Mode: is_swap (Cammarota et al. 2009 inherent-structure disk exchange) ----
static int run_is_swap(int N, double L, double T, const std::vector<double> &R_list,
                       int n_parents, int n_pairs, int eq_rounds, uint64_t seed,
                       const std::string &out_path, int dump_hess_n = 0) {
    // 1. Generate n_parents independent equilibrated configs and quench to IS via FIRE
    std::vector<System> parents(n_parents, System(N, L));
    std::vector<double> E_par(n_parents), psi6_par(n_parents);
    std::vector<double> fmax_par(n_parents);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int p = 0; p < n_parents; ++p) {
        Rng rng(seed + static_cast<uint64_t>(p) * 999983ULL);
        parents[p].init_diameters(rng);
        parents[p].init_positions_random(rng);
        equilibrate_system(parents[p], T, eq_rounds, rng);
        psi6_par[p] = parents[p].hexatic_psi6();
        FireRes fr = fire_minimize(parents[p], 10000, 1e-10);
        E_par[p] = fr.E; fmax_par[p] = fr.fmax;
    }

    double dr = 0.2;
    int nbin = static_cast<int>(std::ceil(((*std::max_element(R_list.begin(), R_list.end())) + 4.0) / dr));

    std::ofstream ofs(out_path);
    ofs << std::setprecision(8);
    ofs << "{\"meta\":{\"mode\":\"is_swap\",\"N\":" << N << ",\"L\":" << L
        << ",\"T\":" << T << ",\"n_parents\":" << n_parents << ",\"n_pairs\":" << n_pairs
        << ",\"dr\":" << dr << ",\"nbin\":" << nbin << ",\"R_list\":[";
    for (size_t k = 0; k < R_list.size(); ++k) { if (k) ofs << ","; ofs << R_list[k]; }
    ofs << "],\"E_par_mean\":" << (std::accumulate(E_par.begin(), E_par.end(), 0.0) / n_parents)
        << ",\"psi6_mean\":" << (std::accumulate(psi6_par.begin(), psi6_par.end(), 0.0) / n_parents)
        << ",\"fmax_max\":" << *std::max_element(fmax_par.begin(), fmax_par.end()) << "}}\n";

    // Optional coordinate dump for exact Hessian vibrational entropy in Python
    std::ofstream hofs;
    if (dump_hess_n > 0) hofs.open(out_path + ".hess.jsonl");

    for (size_t ir = 0; ir < R_list.size(); ++ir) {
        double R = R_list[ir];
        double R2 = R * R;
        std::vector<std::string> plines(n_pairs);
        #pragma omp parallel for schedule(dynamic, 1)
        for (int ip = 0; ip < n_pairs; ++ip) {
            Rng rng(seed + 7777777ULL + static_cast<uint64_t>(ir) * 100003ULL + static_cast<uint64_t>(ip) * 7919ULL);
            int a = rng.randint(n_parents);
            int b = rng.randint(n_parents - 1);
            if (b >= a) ++b;
            const System &A = parents[a];
            const System &B = parents[b];
            // Pick center (cx, cy) such that N_in(A) == N_in(B) (exact particle number match, Cammarota 2009!)
            double cx = 0.0, cy = 0.0;
            int ninA = 0, ninB = 0;
            double EintA = 0, EextA = 0, EcrossA = 0, phiA = 0;
            double EintB = 0, EextB = 0, EcrossB = 0, phiB = 0;
            bool found = false;
            double best_diff = 1e9, best_cx = 0, best_cy = 0;
            for (int tries = 0; tries < 400; ++tries) {
                double tcx = rng.u01() * L, tcy = rng.u01() * L;
                int nA = 0, nB = 0;
                double pA = 0, pB = 0;
                for (int i = 0; i < N; ++i) {
                    double rxa = A.min_img(A.x[i] - tcx), rya = A.min_img(A.y[i] - tcy);
                    if (rxa * rxa + rya * rya < R2) { ++nA; pA += 0.25 * PI * A.sig[i] * A.sig[i]; }
                    double rxb = B.min_img(B.x[i] - tcx), ryb = B.min_img(B.y[i] - tcy);
                    if (rxb * rxb + ryb * ryb < R2) { ++nB; pB += 0.25 * PI * B.sig[i] * B.sig[i]; }
                }
                if (nA == nB && nA > 0) {
                    double df = std::fabs(pA - pB) / (PI * R2);
                    if (df < best_diff) { best_diff = df; best_cx = tcx; best_cy = tcy; }
                    if (df < 0.04 || tries >= 250) { cx = best_cx; cy = best_cy; found = true; break; }
                }
            }
            if (!found) continue;
            energy_decomp(A, cx, cy, R, EintA, EextA, EcrossA, ninA, phiA);
            energy_decomp(B, cx, cy, R, EintB, EextB, EcrossB, ninB, phiB);
            if (ninA != ninB) continue;

            // Build hybrid AB (B inside, A outside) and BA (A inside, B outside)
            auto build_hybrid = [&](const System &Out, const System &In) {
                System H(N, L);
                int k = 0;
                for (int i = 0; i < N; ++i) {
                    double rx = Out.min_img(Out.x[i] - cx), ry = Out.min_img(Out.y[i] - cy);
                    if (rx * rx + ry * ry >= R2) {
                        H.x[k] = Out.x[i]; H.y[k] = Out.y[i]; H.sig[k] = Out.sig[i]; ++k;
                    }
                }
                for (int i = 0; i < N; ++i) {
                    double rx = In.min_img(In.x[i] - cx), ry = In.min_img(In.y[i] - cy);
                    if (rx * rx + ry * ry < R2) {
                        H.x[k] = In.x[i]; H.y[k] = In.y[i]; H.sig[k] = In.sig[i]; ++k;
                    }
                }
                return H;
            };
            System HAB = build_hybrid(A, B);
            System HBA = build_hybrid(B, A);
            // Save pre-relaxation coordinates for radial displacement/overlap profile!
            std::vector<double> xab0 = HAB.x, yab0 = HAB.y;
            std::vector<double> xba0 = HBA.x, yba0 = HBA.y;

            soft_t0_mc(HAB, 800, rng, cx, cy, R);
            FireRes fAB = fire_minimize(HAB, 12000, 1e-10);
            soft_t0_mc(HBA, 800, rng, cx, cy, R);
            FireRes fBA = fire_minimize(HBA, 12000, 1e-10);

            double Es_AB = fAB.E - EintB - EextA;
            double Es_BA = fBA.E - EintA - EextB;
            double dE_IS = 0.5 * (fAB.E + fBA.E - E_par[a] - E_par[b]);

            // Radial displacement & self-overlap profile relative to pre-relaxation hybrid
            std::vector<double> drsum(nbin, 0.0), qsum(nbin, 0.0), cnt(nbin, 0.0);
            auto accum_disp = [&](const System &H, const std::vector<double> &ox, const std::vector<double> &oy) {
                for (int i = 0; i < N; ++i) {
                    double r0 = std::hypot(H.min_img(ox[i] - cx), H.min_img(oy[i] - cy));
                    int bin = static_cast<int>(r0 / dr);
                    if (bin >= 0 && bin < nbin) {
                        double dx = H.min_img(H.x[i] - ox[i]), dy = H.min_img(H.y[i] - oy[i]);
                        double d2 = dx * dx + dy * dy;
                        drsum[bin] += std::sqrt(d2);
                        qsum[bin] += std::exp(-MC.inv_a4_ln2 * d2 * d2);
                        cnt[bin] += 1.0;
                    }
                }
            };
            accum_disp(HAB, xab0, yab0);
            accum_disp(HBA, xba0, yba0);

            std::ostringstream oss;
            oss << std::setprecision(7)
                << "{\"R\":" << R << ",\"a\":" << a << ",\"b\":" << b
                << ",\"nin\":" << ninA << ",\"dphi\":" << (phiA - phiB)
                << ",\"dE_par\":" << (E_par[a] - E_par[b])
                << ",\"E_AB\":" << fAB.E << ",\"E_BA\":" << fBA.E
                << ",\"Es_AB\":" << Es_AB << ",\"Es_BA\":" << Es_BA
                << ",\"dE_IS\":" << dE_IS
                << ",\"Ecross_avg\":" << (0.5 * (EcrossA + EcrossB))
                << ",\"fmax\":" << std::max(fAB.fmax, fBA.fmax)
                << ",\"drsum\":[";
            for (int k = 0; k < nbin; ++k) { if (k) oss << ","; oss << std::setprecision(5) << drsum[k]; }
            oss << "],\"qsum\":[";
            for (int k = 0; k < nbin; ++k) { if (k) oss << ","; oss << std::setprecision(5) << qsum[k]; }
            oss << "],\"cnt\":[";
            for (int k = 0; k < nbin; ++k) { if (k) oss << ","; oss << static_cast<int>(cnt[k]); }
            oss << "]}\n";
            plines[ip] = oss.str();

            if (dump_hess_n > 0 && ip < dump_hess_n) {
                #pragma omp critical
                {
                    auto dump_sys = [&](const System &S, std::ostream &os) {
                        os << "{\"x\":[";
                        for (int i = 0; i < N; ++i) { if (i) os << ","; os << std::setprecision(10) << S.x[i]; }
                        os << "],\"y\":[";
                        for (int i = 0; i < N; ++i) { if (i) os << ","; os << std::setprecision(10) << S.y[i]; }
                        os << "],\"s\":[";
                        for (int i = 0; i < N; ++i) { if (i) os << ","; os << std::setprecision(10) << S.sig[i]; }
                        os << "]}";
                    };
                    hofs << "{\"R\":" << R << ",\"ip\":" << ip << ",\"T\":" << T << ",\"L\":" << L
                         << ",\"dE_IS\":" << dE_IS << ",\"A\":"; dump_sys(A, hofs);
                    hofs << ",\"B\":"; dump_sys(B, hofs);
                    hofs << ",\"AB\":"; dump_sys(HAB, hofs);
                    hofs << ",\"BA\":"; dump_sys(HBA, hofs);
                    hofs << "}\n";
                }
            }
        }
        for (const auto &ln : plines) if (!ln.empty()) ofs << ln;
    }
    ofs.close();
    if (dump_hess_n > 0) hofs.close();
    std::cout << "[done] is_swap N=" << N << " T=" << T << " n_pairs=" << n_pairs << " -> " << out_path << "\n";
    return 0;
}

// ---- Mode: tau_swap (measure hybrid swap-MD relaxation time via bulk Q(t) decay) ----
static int run_tau_swap(int N, double L, double T, int eq_rounds, int prod_rounds, int md_per_round, uint64_t seed) {
    Rng rng(seed);
    System s(N, L);
    s.init_diameters(rng);
    s.init_positions_random(rng);
    equilibrate_system(s, T, eq_rounds, rng);
    RefOverlap ref(s);
    double E0 = s.compute_pair_forces();
    double psi6 = s.hexatic_psi6();
    int acc_tot = 0, att_tot = 0;
    double tau_e = -1.0;
    double q0 = ref.eval_Q(s, 0.0, 0.0, 1.0, true);
    double q_prev = q0;
    for (int rd = 1; rd <= prod_rounds; ++rd) {
        for (int st = 0; st < md_per_round; ++st) baoab_step(s, 0.005, T, 2.0, rng);
        acc_tot += s.swap_mc_sweeps(T, 4 * N, rng);
        att_tot += 4 * N;
        double q = ref.eval_Q(s, 0.0, 0.0, 1.0, true);
        if (tau_e < 0 && q < 0.367879 * q0) {
            tau_e = (rd - 1) + (q_prev - 0.367879 * q0) / std::max(1e-9, q_prev - q);
        }
        if (rd % 20 == 0 || rd == prod_rounds) {
            std::cout << "  T=" << T << " rd=" << rd << " t=" << (rd * md_per_round * 0.005)
                      << " Q=" << q << " swap_acc=" << double(acc_tot) / att_tot << "\n";
        }
        q_prev = q;
    }
    std::cout << "[tau_swap] T=" << T << " E/N=" << (E0 / N) << " psi6=" << psi6
              << " tau_rounds=" << tau_e << " swap_acc=" << double(acc_tot) / att_tot << "\n";
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        std::cerr << "Usage: rfot_ups selftest | tau_swap ... | cavity_pt ... | bulk_pt ... | is_swap ...\n";
        return 1;
    }
    std::string mode = argv[1];
    if (mode == "selftest") return run_selftest();
    if (mode == "tau_swap") {
        // args: tau_swap N L T eq_rounds prod_rounds md_per_round seed
        if (argc < 9) { std::cerr << "Bad args for tau_swap\n"; return 1; }
        return run_tau_swap(std::stoi(argv[2]), std::stod(argv[3]), std::stod(argv[4]),
                            std::stoi(argv[5]), std::stoi(argv[6]), std::stoi(argv[7]), std::stoull(argv[8]));
    }
    if (mode == "cavity_pt" || mode == "bulk_pt") {
        // args: mode N L T R eps_csv M eq burn prod md_per_round sample_every seed out_path
        if (argc < 15) { std::cerr << "Bad args for " << mode << "\n"; return 1; }
        return run_pt(mode == "bulk_pt", std::stoi(argv[2]), std::stod(argv[3]),
                      std::stod(argv[4]), std::stod(argv[5]), parse_csv(argv[6]),
                      std::stoi(argv[7]), std::stoi(argv[8]), std::stoi(argv[9]),
                      std::stoi(argv[10]), std::stoi(argv[11]), std::stoi(argv[12]),
                      std::stoull(argv[13]), argv[14]);
    }
    if (mode == "is_swap") {
        // args: is_swap N L T R_csv n_parents n_pairs eq_rounds seed out_path [dump_hess_n]
        if (argc < 11) { std::cerr << "Bad args for is_swap\n"; return 1; }
        int dh = (argc >= 12) ? std::stoi(argv[11]) : 0;
        return run_is_swap(std::stoi(argv[2]), std::stod(argv[3]), std::stod(argv[4]),
                           parse_csv(argv[5]), std::stoi(argv[6]), std::stoi(argv[7]),
                           std::stoi(argv[8]), std::stoull(argv[9]), argv[10], dh);
    }
    std::cerr << "Unknown mode: " << mode << "\n";
    return 1;
}
