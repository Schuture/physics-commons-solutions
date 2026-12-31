// glass_tls_engine.cpp
// Self-contained high-speed C++17 engine for PC-001369:
// 3D non-additive polydisperse soft-sphere glass (Ninarello-Berthier-Coslovich 2017;
// Khomenko-Reichman-Zamponi 2021; Cang-Wang 2026):
//   - Swap Monte Carlo equilibration across T_f with F_s(k=7.0) independence verification
//   - Independent MD + FIRE landscape exploration -> deduplicated reversible double wells
//   - Bulletproof Climbing-Image NEB (Nb convergence 12/24/40) + 1D Schrodinger solver (chord & harmonic)
//   - Exact analytical Hessian M, cubic U:uu, quartic W:uuu contractions
//   - Exact Schur-complement local cage stiffness s_min(i) & local response vectors u_i^loc
//   - Blind-seeded cubic & quartic nonlinear QLMs (with seed-rank tracking for K=10/25/45 library coverage)
//   - Exact transverse valley-floor curvature eta & quartic renormalization q_eff
//   - Unconditioned first-minimum single-vector rules, site-conditioned single-vector predictors at
//     largest mover a1 = argmax_i |r_B,i - r_A,i|, library coverage bounds, & Khomenko oracle bounds
//
// Compile: g++ -O3 -march=native -fno-math-errno -std=c++17 glass_tls_engine.cpp -llapack -lopenblas -o glass_tls_engine

#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

extern "C" {
void dsyevd_(const char* jobz, const char* uplo, const int* n, double* a,
             const int* lda, double* w, double* work, const int* lwork,
             int* iwork, const int* liwork, int* info);
void dstevr_(const char* jobz, const char* range, const int* n, double* d,
             double* e, const double* vl, const double* vu, const int* il,
             const int* iu, const double* abstol, int* m, double* w,
             double* z, const int* ldz, int* isuppz, double* work,
             const int* lwork, int* iwork, const int* liwork, int* info);
void dgemv_(const char* trans, const int* m, const int* n, const double* alpha,
            const double* a, const int* lda, const double* x, const int* incx,
            const double* beta, double* y, const int* incy);
void dgemm_(const char* transa, const char* transb, const int* m, const int* n, const int* k,
            const double* alpha, const double* a, const int* lda, const double* b, const int* ldb,
            const double* beta, double* c, const int* ldc);
}

static constexpr double XC = 1.25;
static constexpr double XC2 = XC * XC;
static constexpr double C0 = -28.0 / (XC2 * XC2 * XC2 * XC2 * XC2 * XC2);
static constexpr double C2 =  48.0 / (XC2 * XC2 * XC2 * XC2 * XC2 * XC2 * XC2);
static constexpr double C4 = -21.0 / (XC2 * XC2 * XC2 * XC2 * XC2 * XC2 * XC2 * XC2);
static constexpr double SIGMA_MIN = 0.72533;
static constexpr double SIGMA_MAX = 1.60951; // <sigma>=1.00000, ratio=2.219, polydispersity=0.23
static constexpr double NONADD = 0.2;

inline double pbc_delta(double dx, double L, double invL) {
    double halfL = 0.5 * L;
    if (dx > halfL) { dx -= L; if (dx > halfL) dx -= L * std::round(dx * invL); }
    else if (dx < -halfL) { dx += L; if (dx < -halfL) dx += L * std::round(-dx * invL); }
    return dx;
}
inline double wrap_pos(double x, double L, double invL) {
    if (x >= L) { x -= L; if (x >= L) x -= L * std::floor(x * invL); }
    else if (x < 0.0) { x += L; if (x < 0.0) x -= L * std::floor(x * invL); }
    return x;
}
inline double pair_sigma(double si, double sj) {
    return 0.5 * (si + sj) * (1.0 - NONADD * std::abs(si - sj));
}

inline double pair_energy(double r2, double sij) {
    double inv_s2 = 1.0 / (sij * sij);
    double x2 = r2 * inv_s2;
    if (x2 >= XC2) return 0.0;
    double ix2 = 1.0 / x2;
    double ix6 = ix2 * ix2 * ix2;
    return ix6 * ix6 + C0 + C2 * x2 + C4 * x2 * x2;
}

inline void pair_ef(double r2, double sij, double& e, double& h1) {
    double inv_s2 = 1.0 / (sij * sij);
    double x2 = r2 * inv_s2;
    if (x2 >= XC2) { e = 0.0; h1 = 0.0; return; }
    double ix2 = 1.0 / x2;
    double ix6 = ix2 * ix2 * ix2;
    double ix12 = ix6 * ix6;
    e = ix12 + C0 + C2 * x2 + C4 * x2 * x2;
    h1 = (-12.0 * ix12 / r2) + (2.0 * C2 + 4.0 * C4 * x2) * inv_s2;
}

inline void pair_derivs_all(double r2, double sij, double& h1, double& h2, double& h3, double& h4) {
    double inv_s2 = 1.0 / (sij * sij);
    double x2 = r2 * inv_s2;
    if (x2 >= XC2) { h1 = h2 = h3 = h4 = 0.0; return; }
    double ir2 = 1.0 / r2;
    double ix2 = 1.0 / x2;
    double ix6 = ix2 * ix2 * ix2;
    double ix12 = ix6 * ix6;
    double t14 = ix12 * ir2;
    double t16 = t14 * ir2;
    double t18 = t16 * ir2;
    double t20 = t18 * ir2;
    h1 = -12.0 * t14 + (2.0 * C2 + 4.0 * C4 * x2) * inv_s2;
    h2 = 168.0 * t16 + 8.0 * C4 * inv_s2 * inv_s2;
    h3 = -2688.0 * t18;
    h4 = 48384.0 * t20;
}

struct CellList {
    int nc = 3;
    double cell_size = 1.0;
    std::vector<int> head, next, cell_of;

    void init(int N, double L, double r_search) {
        nc = std::max(3, (int)std::floor(L / r_search));
        cell_size = L / nc;
        head.assign(nc * nc * nc, -1);
        next.assign(N, -1);
        cell_of.assign(N, 0);
    }
    inline int cid(int ix, int iy, int iz) const { return (ix * nc + iy) * nc + iz; }
    inline int cell_index(double x, double y, double z) const {
        int ix = (int)(x / cell_size); if (ix >= nc) ix = nc - 1; if (ix < 0) ix = 0;
        int iy = (int)(y / cell_size); if (iy >= nc) iy = nc - 1; if (iy < 0) iy = 0;
        int iz = (int)(z / cell_size); if (iz >= nc) iz = nc - 1; if (iz < 0) iz = 0;
        return cid(ix, iy, iz);
    }
    void build(int N, const std::vector<double>& pos) {
        std::fill(head.begin(), head.end(), -1);
        for (int i = 0; i < N; ++i) {
            int c = cell_index(pos[3*i], pos[3*i+1], pos[3*i+2]);
            cell_of[i] = c;
            next[i] = head[c];
            head[c] = i;
        }
    }
};

struct VerletPairList {
    double skin = 0.30;
    double half_skin2 = 0.25 * 0.30 * 0.30;
    bool built = false;
    std::vector<double> ref_pos;
    struct Pair { int i, j; double sij, rc2; };
    std::vector<Pair> pairs;

    void build(int N, double L, double invL, const std::vector<double>& sigma, const std::vector<double>& pos) {
        double r_search = XC * SIGMA_MAX + skin;
        CellList cl;
        cl.init(N, L, r_search);
        cl.build(N, pos);
        ref_pos = pos;
        pairs.clear();
        pairs.reserve(N * 14);
        int nc = cl.nc;
        for (int i = 0; i < N; ++i) {
            double xi = pos[3*i], yi = pos[3*i+1], zi = pos[3*i+2], si = sigma[i];
            int c = cl.cell_of[i];
            int iz0 = c % nc, iy0 = (c / nc) % nc, ix0 = c / (nc * nc);
            for (int dx = -1; dx <= 1; ++dx) {
                int ix = (ix0 + dx + nc) % nc;
                for (int dy = -1; dy <= 1; ++dy) {
                    int iy = (iy0 + dy + nc) % nc;
                    for (int dz = -1; dz <= 1; ++dz) {
                        int iz = (iz0 + dz + nc) % nc;
                        int j = cl.head[cl.cid(ix, iy, iz)];
                        while (j != -1) {
                            if (j > i) {
                                double rx = pbc_delta(xi - pos[3*j], L, invL);
                                double ry = pbc_delta(yi - pos[3*j+1], L, invL);
                                double rz = pbc_delta(zi - pos[3*j+2], L, invL);
                                double r2 = rx*rx + ry*ry + rz*rz;
                                double sij = pair_sigma(si, sigma[j]);
                                double rcs = XC * sij + skin;
                                if (r2 < rcs * rcs) {
                                    double rc = XC * sij;
                                    pairs.push_back({i, j, sij, rc * rc});
                                }
                            }
                            j = cl.next[j];
                        }
                    }
                }
            }
        }
        built = true;
    }

    inline bool needs_rebuild(int N, double L, double invL, const std::vector<double>& pos) const {
        if (!built) return true;
        for (int i = 0; i < N; ++i) {
            double dx = pbc_delta(pos[3*i]   - ref_pos[3*i],   L, invL);
            double dy = pbc_delta(pos[3*i+1] - ref_pos[3*i+1], L, invL);
            double dz = pbc_delta(pos[3*i+2] - ref_pos[3*i+2], L, invL);
            if (dx*dx + dy*dy + dz*dz >= half_skin2) return true;
        }
        return false;
    }
};

struct SwapVerletList {
    double skin = 1.10;
    double half_skin = 0.55;
    double r_search = XC * SIGMA_MAX + 1.10;
    std::vector<double> ref_pos;
    std::vector<std::vector<int>> adj;

    void build(int N, double L, double invL, const std::vector<double>& pos) {
        CellList cl;
        cl.init(N, L, r_search);
        cl.build(N, pos);
        ref_pos = pos;
        if ((int)adj.size() != N) adj.resize(N);
        for (int i = 0; i < N; ++i) { adj[i].clear(); adj[i].reserve(130); }
        double rs2 = r_search * r_search;
        int nc = cl.nc;
        for (int i = 0; i < N; ++i) {
            double xi = pos[3*i], yi = pos[3*i+1], zi = pos[3*i+2];
            int c = cl.cell_of[i];
            int iz0 = c % nc, iy0 = (c / nc) % nc, ix0 = c / (nc * nc);
            for (int dx = -1; dx <= 1; ++dx) {
                int ix = (ix0 + dx + nc) % nc;
                for (int dy = -1; dy <= 1; ++dy) {
                    int iy = (iy0 + dy + nc) % nc;
                    for (int dz = -1; dz <= 1; ++dz) {
                        int iz = (iz0 + dz + nc) % nc;
                        int j = cl.head[cl.cid(ix, iy, iz)];
                        while (j != -1) {
                            if (j > i) {
                                double rx = pbc_delta(xi - pos[3*j], L, invL);
                                double ry = pbc_delta(yi - pos[3*j+1], L, invL);
                                double rz = pbc_delta(zi - pos[3*j+2], L, invL);
                                if (rx*rx + ry*ry + rz*rz < rs2) {
                                    adj[i].push_back(j);
                                    adj[j].push_back(i);
                                }
                            }
                            j = cl.next[j];
                        }
                    }
                }
            }
        }
    }
};

struct System {
    int N = 0;
    double L = 0.0, invL = 0.0;
    double rcut_max = XC * SIGMA_MAX;
    std::vector<double> sigma;
    std::vector<double> pos; // 3N

    void init(int N_, uint64_t seed) {
        N = N_;
        L = std::cbrt((double)N);
        invL = 1.0 / L;
        sigma.resize(N);
        double a2 = 1.0 / (SIGMA_MIN * SIGMA_MIN);
        double b2 = 1.0 / (SIGMA_MAX * SIGMA_MAX);
        for (int i = 0; i < N; ++i) {
            double u = (i + 0.5) / (double)N;
            sigma[i] = 1.0 / std::sqrt(a2 - u * (a2 - b2));
        }
        std::mt19937_64 rng(seed);
        std::shuffle(sigma.begin(), sigma.end(), rng);
        pos.resize(3 * N);
        int m = (int)std::ceil(std::cbrt((double)N));
        double step = L / m;
        std::uniform_real_distribution<double> jit(-0.2 * step, 0.2 * step);
        int idx = 0;
        for (int ix = 0; ix < m && idx < N; ++ix)
            for (int iy = 0; iy < m && idx < N; ++iy)
                for (int iz = 0; iz < m && idx < N; ++iz) {
                    pos[3*idx]   = wrap_pos((ix + 0.5) * step + jit(rng), L, invL);
                    pos[3*idx+1] = wrap_pos((iy + 0.5) * step + jit(rng), L, invL);
                    pos[3*idx+2] = wrap_pos((iz + 0.5) * step + jit(rng), L, invL);
                    ++idx;
                }
    }

    double ef_verlet(const std::vector<double>& p, std::vector<double>& f, VerletPairList& vl) const {
        if (vl.needs_rebuild(N, L, invL, p)) vl.build(N, L, invL, sigma, p);
        f.assign(3 * N, 0.0);
        double Etot = 0.0;
        for (const auto& pr : vl.pairs) {
            int i3 = 3 * pr.i, j3 = 3 * pr.j;
            double rx = pbc_delta(p[i3]   - p[j3],   L, invL);
            double ry = pbc_delta(p[i3+1] - p[j3+1], L, invL);
            double rz = pbc_delta(p[i3+2] - p[j3+2], L, invL);
            double r2 = rx*rx + ry*ry + rz*rz;
            if (r2 < pr.rc2) {
                double e, h1;
                pair_ef(r2, pr.sij, e, h1);
                Etot += e;
                double fx = -h1 * rx, fy = -h1 * ry, fz = -h1 * rz;
                f[i3] += fx; f[i3+1] += fy; f[i3+2] += fz;
                f[j3] -= fx; f[j3+1] -= fy; f[j3+2] -= fz;
            }
        }
        return Etot;
    }

    double energy_verlet(const std::vector<double>& p, VerletPairList& vl) const {
        if (vl.needs_rebuild(N, L, invL, p)) vl.build(N, L, invL, sigma, p);
        double Etot = 0.0;
        for (const auto& pr : vl.pairs) {
            int i3 = 3 * pr.i, j3 = 3 * pr.j;
            double rx = pbc_delta(p[i3]   - p[j3],   L, invL);
            double ry = pbc_delta(p[i3+1] - p[j3+1], L, invL);
            double rz = pbc_delta(p[i3+2] - p[j3+2], L, invL);
            double r2 = rx*rx + ry*ry + rz*rz;
            if (r2 < pr.rc2) Etot += pair_energy(r2, pr.sij);
        }
        return Etot;
    }

    double total_energy_and_forces(const std::vector<double>& p, std::vector<double>& f) const {
        VerletPairList vl; return ef_verlet(p, f, vl);
    }
    double total_energy(const std::vector<double>& p) const {
        VerletPairList vl; return energy_verlet(p, vl);
    }

    // Self-intermediate scattering function F_s(k=7.0) between two configurations (using unwrapped or PBC displacements)
    double compute_Fs(const std::vector<double>& p_ref, double k_val = 7.0) const {
        double sum = 0.0;
        for (int i = 0; i < N; ++i) {
            double dx = pbc_delta(pos[3*i]   - p_ref[3*i],   L, invL);
            double dy = pbc_delta(pos[3*i+1] - p_ref[3*i+1], L, invL);
            double dz = pbc_delta(pos[3*i+2] - p_ref[3*i+2], L, invL);
            sum += (std::cos(k_val * dx) + std::cos(k_val * dy) + std::cos(k_val * dz)) / 3.0;
        }
        return sum / N;
    }

    void run_swap_mc(double T, int n_sweeps, uint64_t seed, double& acc_disp, double& acc_swap) {
        SwapVerletList svl;
        svl.build(N, L, invL, pos);
        std::mt19937_64 rng(seed);
        std::uniform_real_distribution<double> U(0.0, 1.0);
        std::uniform_int_distribution<int> Ri(0, N - 1);
        double beta = 1.0 / T;
        double delta = (T > 0.12) ? 0.10 : (T > 0.08 ? 0.09 : (T > 0.066 ? 0.08 : 0.075));
        double max_trial_step = std::sqrt(3.0) * delta;
        double r_safe = svl.half_skin - max_trial_step;
        double r_safe2 = r_safe * r_safe;
        long long n_d = 0, a_d = 0, n_s = 0, a_s = 0;

        auto pe_adj = [&](int i, double xi, double yi, double zi, double si, int skip_j) -> double {
            double E = 0.0;
            for (int j : svl.adj[i]) {
                if (j == skip_j) continue;
                double rx = pbc_delta(xi - pos[3*j],   L, invL);
                double ry = pbc_delta(yi - pos[3*j+1], L, invL);
                double rz = pbc_delta(zi - pos[3*j+2], L, invL);
                double r2 = rx*rx + ry*ry + rz*rz;
                double sij = pair_sigma(si, sigma[j]);
                double rc = XC * sij;
                if (r2 < rc * rc) E += pair_energy(r2, sij);
            }
            return E;
        };

        for (int sw = 0; sw < n_sweeps; ++sw) {
            for (int m = 0; m < N; ++m) {
                if (U(rng) < 0.20) {
                    int i = Ri(rng), j = Ri(rng);
                    if (i == j || std::abs(sigma[i] - sigma[j]) > 0.45) continue;
                    ++n_s;
                    double xi = pos[3*i], yi = pos[3*i+1], zi = pos[3*i+2];
                    double xj = pos[3*j], yj = pos[3*j+1], zj = pos[3*j+2];
                    double si = sigma[i], sj = sigma[j];
                    double e_old = pe_adj(i, xi, yi, zi, si, j) + pe_adj(j, xj, yj, zj, sj, i);
                    double e_new = pe_adj(i, xi, yi, zi, sj, j) + pe_adj(j, xj, yj, zj, si, i);
                    double dE = e_new - e_old;
                    if (dE <= 0.0 || U(rng) < std::exp(-beta * dE)) {
                        sigma[i] = sj; sigma[j] = si; ++a_s;
                    }
                } else {
                    int i = Ri(rng);
                    ++n_d;
                    double xi = pos[3*i], yi = pos[3*i+1], zi = pos[3*i+2], si = sigma[i];
                    double e_old = pe_adj(i, xi, yi, zi, si, -1);
                    double nx = wrap_pos(xi + (2.0 * U(rng) - 1.0) * delta, L, invL);
                    double ny = wrap_pos(yi + (2.0 * U(rng) - 1.0) * delta, L, invL);
                    double nz = wrap_pos(zi + (2.0 * U(rng) - 1.0) * delta, L, invL);
                    double e_new = pe_adj(i, nx, ny, nz, si, -1);
                    double dE = e_new - e_old;
                    if (dE <= 0.0 || U(rng) < std::exp(-beta * dE)) {
                        pos[3*i] = nx; pos[3*i+1] = ny; pos[3*i+2] = nz;
                        ++a_d;
                        double dx = pbc_delta(nx - svl.ref_pos[3*i],   L, invL);
                        double dy = pbc_delta(ny - svl.ref_pos[3*i+1], L, invL);
                        double dz = pbc_delta(nz - svl.ref_pos[3*i+2], L, invL);
                        if (dx*dx + dy*dy + dz*dz >= r_safe2) svl.build(N, L, invL, pos);
                    }
                }
            }
        }
        acc_disp = (n_d > 0) ? (double)a_d / n_d : 0.0;
        acc_swap = (n_s > 0) ? (double)a_s / n_s : 0.0;
    }

    double fire_minimize_vl(std::vector<double>& p, VerletPairList& vl, double f_tol = 1e-10,
                            int max_steps = 8000, double* fmax_out = nullptr) const {
        std::vector<double> v(3 * N, 0.0), f(3 * N, 0.0);
        double dt = 0.008, dt_max = 0.030, dt_min = 1e-5;
        double alpha = 0.25, alpha0 = 0.25;
        int n_pos = 0;
        double E = ef_verlet(p, f, vl);
        double fmax = 0.0;
        for (double x : f) fmax = std::max(fmax, std::abs(x));
        for (int step = 0; step < max_steps && fmax > f_tol; ++step) {
            double P = 0.0;
            for (int k = 0; k < 3 * N; ++k) P += v[k]*f[k];
            if (P > 0.0) {
                ++n_pos;
                if (n_pos > 5) { dt = std::min(dt * 1.1, dt_max); alpha *= 0.99; }
            } else {
                n_pos = 0;
                if (step > 0) {
                    for (int k = 0; k < 3 * N; ++k) p[k] = wrap_pos(p[k] - 0.5 * dt * v[k], L, invL);
                    dt = std::max(dt * 0.5, dt_min); alpha = alpha0;
                    std::fill(v.begin(), v.end(), 0.0);
                    E = ef_verlet(p, f, vl);
                    fmax = 0.0; for (double x : f) fmax = std::max(fmax, std::abs(x));
                    if (fmax <= f_tol) break;
                }
            }
            for (int k = 0; k < 3 * N; ++k) v[k] += dt * f[k];
            double v2 = 0.0, f2 = 0.0;
            for (int k = 0; k < 3 * N; ++k) { v2 += v[k]*v[k]; f2 += f[k]*f[k]; }
            double scale = (f2 > 0.0) ? alpha * std::sqrt(v2 / f2) : 0.0;
            for (int k = 0; k < 3 * N; ++k) v[k] = (1.0 - alpha) * v[k] + scale * f[k];

            double max_dr = 0.0;
            for (int k = 0; k < 3 * N; ++k) max_dr = std::max(max_dr, std::abs(dt * v[k]));
            double step_scale = (max_dr > 0.05) ? (0.05 / max_dr) : 1.0;
            for (int k = 0; k < 3 * N; ++k) p[k] = wrap_pos(p[k] + step_scale * dt * v[k], L, invL);

            E = ef_verlet(p, f, vl);
            fmax = 0.0;
            for (double x : f) fmax = std::max(fmax, std::abs(x));
        }
        if (fmax_out) *fmax_out = fmax;
        return E;
    }

    double fire_minimize(std::vector<double>& p, double f_tol = 1e-10, int max_steps = 8000, double* fmax_out = nullptr) const {
        VerletPairList vl; return fire_minimize_vl(p, vl, f_tol, max_steps, fmax_out);
    }

    void run_langevin_md(std::vector<double>& p, std::vector<double>& vel, VerletPairList& vl,
                         double T, double dt, double gamma, int n_steps, std::mt19937_64& rng) const {
        std::normal_distribution<double> G(0.0, 1.0);
        double c1 = std::exp(-gamma * dt);
        double c2 = std::sqrt(std::max(0.0, (1.0 - c1 * c1) * T));
        std::vector<double> f(3 * N, 0.0);
        ef_verlet(p, f, vl);
        for (int s = 0; s < n_steps; ++s) {
            for (int k = 0; k < 3 * N; ++k) vel[k] += 0.5 * dt * f[k];
            for (int k = 0; k < 3 * N; ++k) p[k] = wrap_pos(p[k] + 0.5 * dt * vel[k], L, invL);
            for (int k = 0; k < 3 * N; ++k) vel[k] = c1 * vel[k] + c2 * G(rng);
            for (int k = 0; k < 3 * N; ++k) p[k] = wrap_pos(p[k] + 0.5 * dt * vel[k], L, invL);
            ef_verlet(p, f, vl);
            for (int k = 0; k < 3 * N; ++k) vel[k] += 0.5 * dt * f[k];
        }
        double vx = 0, vy = 0, vz = 0;
        for (int i = 0; i < N; ++i) { vx += vel[3*i]; vy += vel[3*i+1]; vz += vel[3*i+2]; }
        vx /= N; vy /= N; vz /= N;
        for (int i = 0; i < N; ++i) { vel[3*i] -= vx; vel[3*i+1] -= vy; vel[3*i+2] -= vz; }
    }
};

struct Contact { int i, j; double rx, ry, rz, h1, h2, h3, h4; };

std::vector<Contact> build_contacts(const System& sys, const std::vector<double>& p) {
    std::vector<Contact> cs; cs.reserve(sys.N * 8);
    CellList clp; clp.init(sys.N, sys.L, sys.rcut_max); clp.build(sys.N, p);
    int nc = clp.nc;
    for (int i = 0; i < sys.N; ++i) {
        double xi = p[3*i], yi = p[3*i+1], zi = p[3*i+2], si = sys.sigma[i];
        int c = clp.cell_of[i];
        int iz0 = c % nc, iy0 = (c / nc) % nc, ix0 = c / (nc * nc);
        for (int dx = -1; dx <= 1; ++dx) {
            int ix = (ix0 + dx + nc) % nc;
            for (int dy = -1; dy <= 1; ++dy) {
                int iy = (iy0 + dy + nc) % nc;
                for (int dz = -1; dz <= 1; ++dz) {
                    int iz = (iz0 + dz + nc) % nc;
                    int j = clp.head[clp.cid(ix, iy, iz)];
                    while (j != -1) {
                        if (j > i) {
                            double rx = pbc_delta(xi - p[3*j], sys.L, sys.invL);
                            double ry = pbc_delta(yi - p[3*j+1], sys.L, sys.invL);
                            double rz = pbc_delta(zi - p[3*j+2], sys.L, sys.invL);
                            double r2 = rx*rx + ry*ry + rz*rz;
                            double sij = pair_sigma(si, sys.sigma[j]);
                            double rc = XC * sij;
                            if (r2 < rc * rc) {
                                Contact ct; ct.i = i; ct.j = j; ct.rx = rx; ct.ry = ry; ct.rz = rz;
                                pair_derivs_all(r2, sij, ct.h1, ct.h2, ct.h3, ct.h4);
                                cs.push_back(ct);
                            }
                        }
                        j = clp.next[j];
                    }
                }
            }
        }
    }
    return cs;
}

double apply_M(int N, const std::vector<Contact>& cs, const std::vector<double>& u, std::vector<double>& out) {
    out.assign(3 * N, 0.0); double kappa = 0.0;
    for (const auto& c : cs) {
        int i3 = 3 * c.i, j3 = 3 * c.j;
        double ux = u[i3] - u[j3], uy = u[i3+1] - u[j3+1], uz = u[i3+2] - u[j3+2];
        double a = c.rx * ux + c.ry * uy + c.rz * uz, b = ux * ux + uy * uy + uz * uz;
        kappa += c.h2 * a * a + c.h1 * b;
        double ca = c.h2 * a;
        double fx = ca * c.rx + c.h1 * ux, fy = ca * c.ry + c.h1 * uy, fz = ca * c.rz + c.h1 * uz;
        out[i3] += fx; out[i3+1] += fy; out[i3+2] += fz;
        out[j3] -= fx; out[j3+1] -= fy; out[j3+2] -= fz;
    }
    return kappa;
}

double apply_U2(int N, const std::vector<Contact>& cs, const std::vector<double>& u, std::vector<double>& out) {
    out.assign(3 * N, 0.0); double tau = 0.0;
    for (const auto& c : cs) {
        int i3 = 3 * c.i, j3 = 3 * c.j;
        double ux = u[i3] - u[j3], uy = u[i3+1] - u[j3+1], uz = u[i3+2] - u[j3+2];
        double a = c.rx * ux + c.ry * uy + c.rz * uz, b = ux * ux + uy * uy + uz * uz;
        tau += c.h3 * a * a * a + 3.0 * c.h2 * a * b;
        double cr = c.h3 * a * a + c.h2 * b, cu = 2.0 * c.h2 * a;
        double gx = cr * c.rx + cu * ux, gy = cr * c.ry + cu * uy, gz = cr * c.rz + cu * uz;
        out[i3] += gx; out[i3+1] += gy; out[i3+2] += gz;
        out[j3] -= gx; out[j3+1] -= gy; out[j3+2] -= gz;
    }
    return tau;
}

double apply_W3(int N, const std::vector<Contact>& cs, const std::vector<double>& u, std::vector<double>& out) {
    out.assign(3 * N, 0.0); double q = 0.0;
    for (const auto& c : cs) {
        int i3 = 3 * c.i, j3 = 3 * c.j;
        double ux = u[i3] - u[j3], uy = u[i3+1] - u[j3+1], uz = u[i3+2] - u[j3+2];
        double a = c.rx * ux + c.ry * uy + c.rz * uz, b = ux * ux + uy * uy + uz * uz, a2 = a * a;
        q += c.h4 * a2 * a2 + 6.0 * c.h3 * a2 * b + 3.0 * c.h2 * b * b;
        double cr = c.h4 * a2 * a + 3.0 * c.h3 * a * b, cu = 3.0 * c.h3 * a2 + 3.0 * c.h2 * b;
        double gx = cr * c.rx + cu * ux, gy = cr * c.ry + cu * uy, gz = cr * c.rz + cu * uz;
        out[i3] += gx; out[i3+1] += gy; out[i3+2] += gz;
        out[j3] -= gx; out[j3+1] -= gy; out[j3+2] -= gz;
    }
    return q;
}

inline void zero_com_and_normalize(int N, std::vector<double>& v) {
    double cx = 0, cy = 0, cz = 0;
    for (int i = 0; i < N; ++i) { cx += v[3*i]; cy += v[3*i+1]; cz += v[3*i+2]; }
    cx /= N; cy /= N; cz /= N;
    double n2 = 0.0;
    for (int i = 0; i < N; ++i) {
        v[3*i] -= cx; v[3*i+1] -= cy; v[3*i+2] -= cz;
        n2 += v[3*i]*v[3*i] + v[3*i+1]*v[3*i+1] + v[3*i+2]*v[3*i+2];
    }
    double invn = (n2 > 0.0) ? (1.0 / std::sqrt(n2)) : 0.0;
    for (double& x : v) x *= invn;
}
inline double vec_dot(const std::vector<double>& a, const std::vector<double>& b) {
    double s = 0.0; for (size_t k = 0; k < a.size(); ++k) s += a[k] * b[k]; return s;
}
inline double vec_norm(const std::vector<double>& a) { return std::sqrt(vec_dot(a, a)); }
inline double overlap_c(const std::vector<double>& a, const std::vector<double>& b) {
    double na = vec_norm(a), nb = vec_norm(b);
    return (na > 0.0 && nb > 0.0) ? std::abs(vec_dot(a, b)) / (na * nb) : 0.0;
}
inline double overlap_a(int N, const std::vector<double>& a, const std::vector<double>& b) {
    double num = 0.0, da = 0.0, db = 0.0;
    for (int i = 0; i < N; ++i) {
        double ai2 = a[3*i]*a[3*i] + a[3*i+1]*a[3*i+1] + a[3*i+2]*a[3*i+2];
        double bi2 = b[3*i]*b[3*i] + b[3*i+1]*b[3*i+1] + b[3*i+2]*b[3*i+2];
        num += std::sqrt(ai2 * bi2); da += ai2; db += bi2;
    }
    return (da > 0.0 && db > 0.0) ? num / std::sqrt(da * db) : 0.0;
}
inline double participation_ratio(int N, const std::vector<double>& v) {
    double s2 = 0.0, s4 = 0.0;
    for (int i = 0; i < N; ++i) {
        double m2 = v[3*i]*v[3*i] + v[3*i+1]*v[3*i+1] + v[3*i+2]*v[3*i+2];
        s2 += m2; s4 += m2 * m2;
    }
    return (s4 > 0.0) ? (s2 * s2) / (N * s4) : 0.0;
}
inline double participation_number(int N, const std::vector<double>& v) { return N * participation_ratio(N, v); }

std::vector<double> disp_AB(const System& sys, const std::vector<double>& A, const std::vector<double>& B) {
    std::vector<double> d(3 * sys.N);
    double cx = 0, cy = 0, cz = 0;
    for (int i = 0; i < sys.N; ++i) {
        d[3*i]   = pbc_delta(B[3*i]   - A[3*i],   sys.L, sys.invL);
        d[3*i+1] = pbc_delta(B[3*i+1] - A[3*i+1], sys.L, sys.invL);
        d[3*i+2] = pbc_delta(B[3*i+2] - A[3*i+2], sys.L, sys.invL);
        cx += d[3*i]; cy += d[3*i+1]; cz += d[3*i+2];
    }
    cx /= sys.N; cy /= sys.N; cz /= sys.N;
    for (int i = 0; i < sys.N; ++i) { d[3*i] -= cx; d[3*i+1] -= cy; d[3*i+2] -= cz; }
    return d;
}

struct NonlinearMode {
    int order = 3;
    int min_seed_rank = 100000; // earliest cage rank that converged to this mode (for K-convergence!)
    bool converged = false;
    std::vector<double> pi, eta;
    double kappa = 0, tau = 0, q_bare = 0, q_eff = 0, pr = 0, neff = 0;
    double s_saddle3 = 0, V_barrier3 = 0, S_wkb3 = 0, D_bare = 0, D_eff = 0, s_B4_eff = 0;
    double eta_norm = 0, curv_angle = 0;
    int main_atom = -1;
};

struct HessianData {
    int N = 0, dim = 0, n_zero = 3;
    bool valid_minimum = true;
    std::vector<double> evals, evecs;
    std::vector<int> coord;
    std::vector<double> s_min, prestress, local_e, bare_s_min;
    std::vector<std::array<double, 9>> e_loc;

    void compute(const System& sys, const std::vector<double>& p, const std::vector<Contact>& cs) {
        N = sys.N; dim = 3 * N;
        evecs.assign((size_t)dim * dim, 0.0);
        evals.assign(dim, 0.0);
        coord.assign(N, 0); prestress.assign(N, 0.0); local_e.assign(N, 0.0);
        for (const auto& c : cs) {
            coord[c.i]++; coord[c.j]++;
            double r2 = c.rx*c.rx + c.ry*c.ry + c.rz*c.rz;
            double r = std::sqrt(r2), v1 = c.h1 * r, v2 = c.h2 * r2 + c.h1;
            double ps = (v2 > 1e-12) ? std::abs(v1) / (r * v2) : 0.0;
            prestress[c.i] += ps; prestress[c.j] += ps;
            double sij = pair_sigma(sys.sigma[c.i], sys.sigma[c.j]);
            double pe = 0.5 * pair_energy(r2, sij);
            local_e[c.i] += pe; local_e[c.j] += pe;

            double rvec[3] = {c.rx, c.ry, c.rz};
            double blk[3][3];
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b)
                    blk[a][b] = c.h2 * rvec[a] * rvec[b] + (a == b ? c.h1 : 0.0);
            int i3 = 3 * c.i, j3 = 3 * c.j;
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b) {
                    evecs[(size_t)(i3 + b) * dim + (i3 + a)] += blk[a][b];
                    evecs[(size_t)(j3 + b) * dim + (j3 + a)] += blk[a][b];
                    evecs[(size_t)(j3 + b) * dim + (i3 + a)] -= blk[a][b];
                    evecs[(size_t)(i3 + b) * dim + (j3 + a)] -= blk[a][b];
                }
        }
        bare_s_min.assign(N, 0.0);
        for (int i = 0; i < N; ++i) {
            int i3 = 3 * i; double A[9];
            for (int b = 0; b < 3; ++b)
                for (int a = 0; a < 3; ++a) A[b * 3 + a] = evecs[(size_t)(i3 + b) * dim + (i3 + a)];
            double w[3], work[64]; int iwork[32], info = 0, n3 = 3, lw = 64, liw = 32;
            dsyevd_("N", "U", &n3, A, &n3, w, work, &lw, iwork, &liw, &info);
            bare_s_min[i] = w[0];
        }
        int info = 0, lwork = -1, liwork = -1; double wkopt = 0.0; int iwkopt = 0;
        dsyevd_("V", "U", &dim, evecs.data(), &dim, evals.data(), &wkopt, &lwork, &iwkopt, &liwork, &info);
        lwork = (int)wkopt + 1; liwork = iwkopt + 1;
        std::vector<double> work(lwork); std::vector<int> iwork(liwork);
        dsyevd_("V", "U", &dim, evecs.data(), &dim, evals.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
        if (info != 0) { valid_minimum = false; return; }
        n_zero = 0;
        while (n_zero < dim && evals[n_zero] <= 1e-7) ++n_zero;
        valid_minimum = (n_zero == 3 && evals[3] > 1e-6);

        s_min.assign(N, 0.0); e_loc.resize(N);
        std::vector<double> Gdiag(9 * N, 0.0);
        for (int alpha = n_zero; alpha < dim; ++alpha) {
            double invl = 1.0 / evals[alpha];
            const double* col = &evecs[(size_t)alpha * dim];
            for (int i = 0; i < N; ++i) {
                double vx = col[3*i], vy = col[3*i+1], vz = col[3*i+2];
                double* g = &Gdiag[9*i];
                g[0] += invl * vx * vx; g[1] += invl * vx * vy; g[2] += invl * vx * vz;
                g[4] += invl * vy * vy; g[5] += invl * vy * vz; g[8] += invl * vz * vz;
            }
        }
        for (int i = 0; i < N; ++i) {
            double A[9] = { Gdiag[9*i+0], Gdiag[9*i+1], Gdiag[9*i+2],
                            Gdiag[9*i+1], Gdiag[9*i+4], Gdiag[9*i+5],
                            Gdiag[9*i+2], Gdiag[9*i+5], Gdiag[9*i+8] };
            double w[3], wk[64]; int iwk[32], inf = 0, n3 = 3, lw = 64, liw = 32;
            dsyevd_("V", "U", &n3, A, &n3, w, wk, &lw, iwk, &liw, &inf);
            s_min[i] = (w[2] > 1e-15) ? (1.0 / w[2]) : 0.0;
            for (int a = 0; a < 3; ++a) {
                e_loc[i][0*3 + a] = A[2*3 + a];
                e_loc[i][1*3 + a] = A[1*3 + a];
                e_loc[i][2*3 + a] = A[0*3 + a];
            }
        }
    }

    void apply_Minv_batch(int ncols, const std::vector<double>& X, std::vector<double>& Y) const {
        if (ncols <= 0) return;
        int m = dim, n_eff = dim - n_zero;
        std::vector<double> C((size_t)n_eff * ncols, 0.0);
        const double* V = &evecs[(size_t)n_zero * dim];
        double one = 1.0, zero = 0.0;
        dgemm_("T", "N", &n_eff, &ncols, &m, &one, V, &m, X.data(), &m, &zero, C.data(), &n_eff);
        for (int c = 0; c < ncols; ++c) {
            double* col = &C[(size_t)c * n_eff];
            for (int a = 0; a < n_eff; ++a) col[a] /= evals[n_zero + a];
        }
        Y.assign((size_t)dim * ncols, 0.0);
        dgemm_("N", "N", &m, &ncols, &n_eff, &one, V, &m, C.data(), &n_eff, &zero, Y.data(), &m);
    }

    void batch_solve_nonlinear(int order, const std::vector<Contact>& cs,
                               const std::vector<std::vector<double>>& inits,
                               const std::vector<int>& seed_ranks,
                               std::vector<NonlinearMode>& out_lib, int max_iter = 28) const {
        int B = (int)inits.size();
        if (B == 0) return;
        std::vector<double> X((size_t)dim * B, 0.0), Y;
        std::vector<int> active(B); std::iota(active.begin(), active.end(), 0);
        std::vector<bool> conv(B, false);
        for (int c = 0; c < B; ++c) {
            std::vector<double> v = inits[c]; zero_com_and_normalize(N, v);
            std::memcpy(&X[(size_t)c * dim], v.data(), dim * sizeof(double));
        }
        std::vector<double> tmp_u(dim), tmp_g(dim);
        for (int it = 0; it < max_iter && !active.empty(); ++it) {
            int na = (int)active.size();
            std::vector<double> Ga((size_t)dim * na, 0.0);
            for (int a = 0; a < na; ++a) {
                int c = active[a];
                std::memcpy(tmp_u.data(), &X[(size_t)c * dim], dim * sizeof(double));
                if (order == 3) apply_U2(N, cs, tmp_u, tmp_g);
                else            apply_W3(N, cs, tmp_u, tmp_g);
                std::memcpy(&Ga[(size_t)a * dim], tmp_g.data(), dim * sizeof(double));
            }
            apply_Minv_batch(na, Ga, Y);
            std::vector<int> next_active; next_active.reserve(na);
            for (int a = 0; a < na; ++a) {
                int c = active[a];
                double* ycol = &Y[(size_t)a * dim];
                double cx = 0, cy = 0, cz = 0;
                for (int i = 0; i < N; ++i) { cx += ycol[3*i]; cy += ycol[3*i+1]; cz += ycol[3*i+2]; }
                cx /= N; cy /= N; cz /= N;
                double n2 = 0;
                for (int i = 0; i < N; ++i) {
                    ycol[3*i] -= cx; ycol[3*i+1] -= cy; ycol[3*i+2] -= cz;
                    n2 += ycol[3*i]*ycol[3*i] + ycol[3*i+1]*ycol[3*i+1] + ycol[3*i+2]*ycol[3*i+2];
                }
                if (n2 < 1e-24) continue;
                double invn = 1.0 / std::sqrt(n2);
                double* xcol = &X[(size_t)c * dim];
                double ov = 0;
                for (int k = 0; k < dim; ++k) { ycol[k] *= invn; ov += xcol[k] * ycol[k]; }
                if (ov < 0.0) { for (int k = 0; k < dim; ++k) ycol[k] = -ycol[k]; ov = -ov; }
                std::memcpy(xcol, ycol, dim * sizeof(double));
                if (1.0 - ov < 1e-8) conv[c] = true;
                else next_active.push_back(c);
            }
            active.swap(next_active);
        }
        std::vector<std::vector<double>> uniq_pis;
        std::vector<int> uniq_ranks;
        for (int c = 0; c < B; ++c) {
            if (!conv[c]) continue;
            std::vector<double> pi(&X[(size_t)c * dim], &X[(size_t)c * dim] + dim);
            int dup_idx = -1;
            for (int u = 0; u < (int)uniq_pis.size(); ++u) {
                if (std::abs(vec_dot(uniq_pis[u], pi)) > 0.985) { dup_idx = u; break; }
            }
            if (dup_idx >= 0) {
                uniq_ranks[dup_idx] = std::min(uniq_ranks[dup_idx], seed_ranks[c]);
            } else {
                uniq_pis.push_back(std::move(pi));
                uniq_ranks.push_back(seed_ranks[c]);
            }
        }
        int U = (int)uniq_pis.size();
        if (U == 0) return;
        std::vector<double> MatPi((size_t)dim * U), MatUperp((size_t)dim * U);
        std::vector<double> taus(U), kappas(U), qbares(U);
        std::vector<double> tmpM, tmpU, tmpW;
        for (int u = 0; u < U; ++u) {
            kappas[u] = apply_M(N, cs, uniq_pis[u], tmpM);
            taus[u] = apply_U2(N, cs, uniq_pis[u], tmpU);
            if (taus[u] > 0.0) { for (double& x : uniq_pis[u]) x = -x; taus[u] = -taus[u]; }
            qbares[u] = apply_W3(N, cs, uniq_pis[u], tmpW);
            double up = vec_dot(tmpU, uniq_pis[u]);
            for (int k = 0; k < dim; ++k) {
                MatPi[(size_t)u * dim + k] = uniq_pis[u][k];
                MatUperp[(size_t)u * dim + k] = tmpU[k] - up * uniq_pis[u][k];
            }
        }
        std::vector<double> MPi, MUperp;
        apply_Minv_batch(U, MatPi, MPi);
        apply_Minv_batch(U, MatUperp, MUperp);
        for (int u = 0; u < U; ++u) {
            if (kappas[u] <= 1e-8) continue;
            NonlinearMode nm;
            nm.order = order; nm.converged = true; nm.min_seed_rank = uniq_ranks[u];
            nm.pi = std::move(uniq_pis[u]);
            nm.kappa = kappas[u]; nm.tau = taus[u]; nm.q_bare = qbares[u];
            nm.pr = participation_ratio(N, nm.pi); nm.neff = N * nm.pr;
            double abs_tau = std::abs(nm.tau);
            if (abs_tau > 1e-12) {
                nm.s_saddle3 = 2.0 * nm.kappa / abs_tau;
                nm.V_barrier3 = (2.0 / 3.0) * nm.kappa * nm.kappa * nm.kappa / (abs_tau * abs_tau);
                nm.S_wkb3 = (2.0 * nm.s_saddle3) * std::sqrt(2.0 * nm.V_barrier3);
            }
            const double* mpi = &MPi[(size_t)u * dim];
            const double* mup = &MUperp[(size_t)u * dim];
            const double* upc = &MatUperp[(size_t)u * dim];
            double denom = 0, num = 0;
            for (int k = 0; k < dim; ++k) { denom += nm.pi[k] * mpi[k]; num += nm.pi[k] * mup[k]; }
            double ratio = (denom > 1e-18) ? (num / denom) : 0.0;
            nm.eta.resize(dim);
            double u_dot_invu = 0;
            for (int k = 0; k < dim; ++k) {
                double invu = mup[k] - ratio * mpi[k];
                nm.eta[k] = -invu;
                u_dot_invu += upc[k] * invu;
            }
            double yp = vec_dot(nm.eta, nm.pi);
            for (int k = 0; k < dim; ++k) nm.eta[k] -= yp * nm.pi[k];
            nm.eta_norm = vec_norm(nm.eta);
            nm.q_eff = nm.q_bare - 3.0 * u_dot_invu;
            nm.D_bare = (nm.q_bare > 0) ? (3.0 * nm.tau * nm.tau) / (8.0 * nm.kappa * nm.q_bare) : 0.0;
            nm.D_eff  = (nm.q_eff > 1e-12) ? (3.0 * nm.tau * nm.tau) / (8.0 * nm.kappa * nm.q_eff) : -1.0;
            nm.s_B4_eff = (nm.D_eff > 1.0 && nm.q_eff > 1e-12 && abs_tau > 1e-12)
                          ? (1.5 * abs_tau / nm.q_eff) * (1.0 + std::sqrt(1.0 - 1.0 / nm.D_eff))
                          : 2.0 * nm.s_saddle3;
            nm.curv_angle = std::atan(0.5 * nm.s_saddle3 * nm.eta_norm);
            double best = -1.0;
            for (int i = 0; i < N; ++i) {
                double m2 = nm.pi[3*i]*nm.pi[3*i] + nm.pi[3*i+1]*nm.pi[3*i+1] + nm.pi[3*i+2]*nm.pi[3*i+2];
                if (m2 > best) { best = m2; nm.main_atom = i; }
            }
            out_lib.push_back(std::move(nm));
        }
    }

    void apply_Minv(const std::vector<double>& x, std::vector<double>& y) const {
        int m = dim, n_eff = dim - n_zero, inc = 1;
        std::vector<double> coeff(n_eff, 0.0);
        const double* V = &evecs[(size_t)n_zero * dim];
        double one = 1.0, zero = 0.0;
        dgemv_("T", &m, &n_eff, &one, V, &m, x.data(), &inc, &zero, coeff.data(), &inc);
        for (int a = 0; a < n_eff; ++a) coeff[a] /= evals[n_zero + a];
        y.assign(dim, 0.0);
        dgemv_("N", &m, &n_eff, &one, V, &m, coeff.data(), &inc, &zero, y.data(), &inc);
    }

    void apply_Mperp_inv(const std::vector<double>& pi, const std::vector<double>& g, std::vector<double>& y) const {
        double gp = vec_dot(g, pi);
        std::vector<double> gperp(dim);
        for (int k = 0; k < dim; ++k) gperp[k] = g[k] - gp * pi[k];
        std::vector<double> Mg, Mpi;
        apply_Minv(gperp, Mg); apply_Minv(pi, Mpi);
        double denom = vec_dot(pi, Mpi);
        double ratio = (denom > 1e-18) ? (vec_dot(pi, Mg) / denom) : 0.0;
        y.resize(dim);
        for (int k = 0; k < dim; ++k) y[k] = Mg[k] - ratio * Mpi[k];
        double yp = vec_dot(y, pi);
        for (int k = 0; k < dim; ++k) y[k] -= yp * pi[k];
    }

    std::vector<double> local_cage_mode(int i, int dir_idx = 0) const {
        std::vector<double> f(dim, 0.0);
        for (int a = 0; a < 3; ++a) {
            double val = e_loc[i][dir_idx*3 + a], mean = val / N;
            for (int j = 0; j < N; ++j) f[3*j + a] = -mean;
            f[3*i + a] += val;
        }
        std::vector<double> u; apply_Minv(f, u); zero_com_and_normalize(N, u);
        return u;
    }

    std::vector<double> get_evec(int alpha) const {
        const double* col = &evecs[(size_t)alpha * dim];
        return std::vector<double>(col, col + dim);
    }
};

void populate_mode_diagnostics(int N, const std::vector<Contact>& cs, const HessianData& H, NonlinearMode& nm) {
    std::vector<double> tmpM, tmpU, tmpW;
    nm.kappa = apply_M(N, cs, nm.pi, tmpM);
    nm.tau = apply_U2(N, cs, nm.pi, tmpU);
    if (nm.tau > 0.0) { for (double& x : nm.pi) x = -x; nm.tau = -nm.tau; }
    nm.q_bare = apply_W3(N, cs, nm.pi, tmpW);
    nm.pr = participation_ratio(N, nm.pi); nm.neff = N * nm.pr;
    double abs_tau = std::abs(nm.tau);
    if (abs_tau > 1e-12 && nm.kappa > 0.0) {
        nm.s_saddle3 = 2.0 * nm.kappa / abs_tau;
        nm.V_barrier3 = (2.0 / 3.0) * nm.kappa * nm.kappa * nm.kappa / (abs_tau * abs_tau);
        nm.S_wkb3 = (2.0 * nm.s_saddle3) * std::sqrt(2.0 * nm.V_barrier3);
    }
    std::vector<double> invU;
    H.apply_Mperp_inv(nm.pi, tmpU, invU);
    nm.eta.resize(3 * N);
    for (int k = 0; k < 3 * N; ++k) nm.eta[k] = -invU[k];
    nm.eta_norm = vec_norm(nm.eta);
    double u_dot_invu = 0.0, up = vec_dot(tmpU, nm.pi);
    for (int k = 0; k < 3 * N; ++k) u_dot_invu += (tmpU[k] - up * nm.pi[k]) * invU[k];
    nm.q_eff = nm.q_bare - 3.0 * u_dot_invu;
    nm.D_bare = (nm.kappa > 0 && nm.q_bare > 0) ? (3.0 * nm.tau * nm.tau) / (8.0 * nm.kappa * nm.q_bare) : 0.0;
    nm.D_eff  = (nm.kappa > 0 && nm.q_eff > 1e-12) ? (3.0 * nm.tau * nm.tau) / (8.0 * nm.kappa * nm.q_eff) : -1.0;
    nm.s_B4_eff = (nm.D_eff > 1.0 && nm.q_eff > 1e-12 && abs_tau > 1e-12)
                  ? (1.5 * abs_tau / nm.q_eff) * (1.0 + std::sqrt(1.0 - 1.0 / nm.D_eff))
                  : 2.0 * nm.s_saddle3;
    nm.curv_angle = std::atan(0.5 * nm.s_saddle3 * nm.eta_norm);
    double best = -1.0;
    for (int i = 0; i < N; ++i) {
        double m2 = nm.pi[3*i]*nm.pi[3*i] + nm.pi[3*i+1]*nm.pi[3*i+1] + nm.pi[3*i+2]*nm.pi[3*i+2];
        if (m2 > best) { best = m2; nm.main_atom = i; }
    }
}

NonlinearMode solve_cubic_mode(int N, const std::vector<Contact>& cs, const HessianData& H,
                               const std::vector<double>& init, int max_iter = 40) {
    NonlinearMode nm; nm.order = 3; nm.pi = init; zero_com_and_normalize(N, nm.pi);
    std::vector<double> u2, nxt;
    for (int it = 0; it < max_iter; ++it) {
        apply_U2(N, cs, nm.pi, u2);
        if (vec_norm(u2) < 1e-15) break;
        H.apply_Minv(u2, nxt); zero_com_and_normalize(N, nxt);
        double ov = vec_dot(nm.pi, nxt);
        if (ov < 0.0) { for (double& x : nxt) x = -x; ov = -ov; }
        nm.pi.swap(nxt);
        if (1.0 - ov < 1e-9) { nm.converged = true; break; }
    }
    populate_mode_diagnostics(N, cs, H, nm);
    return nm;
}

NonlinearMode solve_quartic_mode(int N, const std::vector<Contact>& cs, const HessianData& H,
                                 const std::vector<double>& init, int max_iter = 40) {
    NonlinearMode nm; nm.order = 4; nm.pi = init; zero_com_and_normalize(N, nm.pi);
    std::vector<double> w3, nxt;
    for (int it = 0; it < max_iter; ++it) {
        apply_W3(N, cs, nm.pi, w3);
        if (vec_norm(w3) < 1e-15) break;
        H.apply_Minv(w3, nxt); zero_com_and_normalize(N, nxt);
        double ov = vec_dot(nm.pi, nxt);
        if (ov < 0.0) { for (double& x : nxt) x = -x; ov = -ov; }
        nm.pi.swap(nxt);
        if (1.0 - ov < 1e-9) { nm.converged = true; break; }
    }
    populate_mode_diagnostics(N, cs, H, nm);
    return nm;
}

struct NEBResult {
    bool converged = false, single_barrier = false;
    double E_A = 0, E_B = 0, E_S = 0, V_b = 0, V_bA = 0, asym = 0;
    double d_AB = 0, d_AS = 0, L_path = 0, neff_AB = 0, max_f_neb = 0;
    int saddle_idx = -1;
    std::vector<double> r_AB, r_AS, r_12, s_grid, E_grid, dEds_grid;
    double E_qs_Ar_chord = 1e9, E_qs_Ar_harm = 1e9, E_qs_NiP_chord = 1e9, E_qs_NiP_harm = 1e9;
    double omega_A_path = 0, omega_B_path = 0;
};

double solve_1d_schrodinger(const std::vector<double>& V, double dx, double Lambda) {
    int M = (int)V.size();
    double t = 0.5 * Lambda * Lambda / (dx * dx);
    std::vector<double> diag(M), off(M - 1, -t);
    for (int i = 0; i < M; ++i) diag[i] = V[i] + 2.0 * t;
    int il = 1, iu = 2, m_found = 0, info = 0;
    double vl = 0.0, vu = 0.0, abstol = 1e-14;
    std::vector<double> w(M), z(2 * M); std::vector<int> isuppz(2 * M);
    int lwork = -1, liwork = -1; double wkopt = 0.0; int iwkopt = 0;
    dstevr_("N", "I", &M, diag.data(), off.data(), &vl, &vu, &il, &iu, &abstol,
            &m_found, w.data(), z.data(), &M, isuppz.data(), &wkopt, &lwork, &iwkopt, &liwork, &info);
    lwork = (int)wkopt + 1; liwork = iwkopt + 1;
    std::vector<double> work(lwork); std::vector<int> iwork(liwork);
    dstevr_("N", "I", &M, diag.data(), off.data(), &vl, &vu, &il, &iu, &abstol,
            &m_found, w.data(), z.data(), &M, isuppz.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
    return (info == 0 && m_found >= 2) ? (w[1] - w[0]) : 1e9;
}

inline double cubic_hermite(double s, double s0, double s1, double y0, double y1, double d0, double d1) {
    double h = s1 - s0;
    if (h <= 1e-15) return y0;
    double t = (s - s0) / h, t2 = t * t, t3 = t2 * t;
    return (2*t3 - 3*t2 + 1)*y0 + (t3 - 2*t2 + t)*h*d0 + (-2*t3 + 3*t2)*y1 + (t3 - t2)*h*d1;
}

void compute_quantum_splittings(const System& sys, const std::vector<double>& rA, const std::vector<double>& rB,
                                NEBResult& res, int n_grid = 500) {
    if (!res.single_barrier || res.L_path < 1e-6) return;
    double Eref = std::min(res.E_A, res.E_B);
    double pad = 0.35, s_min = -pad, s_max = res.L_path + pad;
    double dx = (s_max - s_min) / (n_grid - 1);
    std::vector<double> u_chord = res.r_AB;
    double n_ab = vec_norm(u_chord); for (double& x : u_chord) x /= n_ab;

    auto csA = build_contacts(sys, rA), csB = build_contacts(sys, rB);
    std::vector<double> tmp;
    double kA = std::max(1e-3, apply_M(sys.N, csA, u_chord, tmp));
    double kB = std::max(1e-3, apply_M(sys.N, csB, u_chord, tmp));
    res.omega_A_path = std::sqrt(kA); res.omega_B_path = std::sqrt(kB);

    VerletPairList vlA, vlB;
    vlA.build(sys.N, sys.L, sys.invL, sys.sigma, rA);
    vlB.build(sys.N, sys.L, sys.invL, sys.sigma, rB);
    std::vector<double> V_chord(n_grid), V_harm(n_grid), ptmp(3 * sys.N);
    int Nb = (int)res.s_grid.size();
    for (int g = 0; g < n_grid; ++g) {
        double s = s_min + g * dx;
        if (s < 0.0) {
            for (int k = 0; k < 3 * sys.N; ++k) ptmp[k] = wrap_pos(rA[k] + s * u_chord[k], sys.L, sys.invL);
            V_chord[g] = sys.energy_verlet(ptmp, vlA) - Eref;
            V_harm[g]  = (res.E_A - Eref) + 0.5 * kA * s * s;
        } else if (s > res.L_path) {
            double ds = s - res.L_path;
            for (int k = 0; k < 3 * sys.N; ++k) ptmp[k] = wrap_pos(rB[k] + ds * u_chord[k], sys.L, sys.invL);
            V_chord[g] = sys.energy_verlet(ptmp, vlB) - Eref;
            V_harm[g]  = (res.E_B - Eref) + 0.5 * kB * ds * ds;
        } else {
            int idx = (int)(std::upper_bound(res.s_grid.begin(), res.s_grid.end(), s) - res.s_grid.begin()) - 1;
            idx = std::max(0, std::min(Nb - 2, idx));
            double v = cubic_hermite(s, res.s_grid[idx], res.s_grid[idx+1],
                                     res.E_grid[idx] - Eref, res.E_grid[idx+1] - Eref,
                                     res.dEds_grid[idx], res.dEds_grid[idx+1]);
            V_chord[g] = v; V_harm[g] = v;
        }
    }
    res.E_qs_Ar_chord  = solve_1d_schrodinger(V_chord, dx, 0.0156);
    res.E_qs_Ar_harm   = solve_1d_schrodinger(V_harm,  dx, 0.0156);
    res.E_qs_NiP_chord = solve_1d_schrodinger(V_chord, dx, 0.0056);
    res.E_qs_NiP_harm  = solve_1d_schrodinger(V_harm,  dx, 0.0056);
}

// Bulletproof CI-NEB: step clamp scales with inter-bead spacing so beads NEVER cross at large Nb!
NEBResult run_ci_neb(const System& sys, const std::vector<double>& rA, const std::vector<double>& rB,
                     int Nb = 16, double k_spr = 2.0, int max_steps = 1600, double f_tol = 2e-5) {
    NEBResult res;
    int dim = 3 * sys.N;
    res.r_AB = disp_AB(sys, rA, rB);
    res.d_AB = vec_norm(res.r_AB);
    res.neff_AB = participation_number(sys.N, res.r_AB);
    if (res.d_AB < 1e-4) return res;

    std::vector<std::vector<double>> R(Nb, std::vector<double>(dim));
    for (int b = 0; b < Nb; ++b) {
        double frac = (double)b / (Nb - 1);
        for (int k = 0; k < dim; ++k) R[b][k] = rA[k] + frac * res.r_AB[k];
    }

    std::vector<VerletPairList> vls(Nb);
    std::vector<std::vector<double>> F_phys(Nb, std::vector<double>(dim, 0.0));
    std::vector<std::vector<double>> F_neb(Nb, std::vector<double>(dim, 0.0));
    std::vector<std::vector<double>> V_fire(Nb, std::vector<double>(dim, 0.0));
    std::vector<double> E(Nb, 0.0), pwrap(dim);

    for (int b = 0; b < Nb; ++b) {
        for (int k = 0; k < dim; ++k) pwrap[k] = wrap_pos(R[b][k], sys.L, sys.invL);
        E[b] = sys.ef_verlet(pwrap, F_phys[b], vls[b]);
    }
    res.E_A = E[0]; res.E_B = E[Nb - 1];

    double bead_sep = res.d_AB / (Nb - 1);
    double dr_cap = std::min(0.015, 0.25 * bead_sep); // prevents bead crossing at Nb=24,40!
    double dt = 0.004, dt_max = 0.016, dt_min = 1e-5, alpha = 0.25;
    int n_pos = 0;
    bool climbing = false;
    double max_f = 1e9;

    std::vector<double> tau(dim), dm(dim), dp(dim);
    for (int step = 0; step < max_steps; ++step) {
        int kmax = 1;
        for (int b = 2; b < Nb - 1; ++b) if (E[b] > E[kmax]) kmax = b;
        if (step > 100 && max_f < 0.08) climbing = true;

        max_f = 0.0;
        for (int b = 1; b < Nb - 1; ++b) {
            for (int k = 0; k < dim; ++k) { dm[k] = R[b][k] - R[b-1][k]; dp[k] = R[b+1][k] - R[b][k]; }
            double len_m = vec_norm(dm), len_p = vec_norm(dp);
            if (E[b+1] > E[b] && E[b] > E[b-1]) tau = dp;
            else if (E[b+1] < E[b] && E[b] < E[b-1]) tau = dm;
            else {
                double dEmax = std::max(std::abs(E[b+1] - E[b]), std::abs(E[b-1] - E[b]));
                double dEmin = std::min(std::abs(E[b+1] - E[b]), std::abs(E[b-1] - E[b]));
                if (E[b+1] > E[b-1]) for (int k = 0; k < dim; ++k) tau[k] = dp[k] * dEmax + dm[k] * dEmin;
                else                  for (int k = 0; k < dim; ++k) tau[k] = dp[k] * dEmin + dm[k] * dEmax;
            }
            double nt = vec_norm(tau);
            if (nt > 1e-15) for (double& x : tau) x /= nt;

            double f_dot_t = vec_dot(F_phys[b], tau);
            if (climbing && b == kmax) {
                for (int k = 0; k < dim; ++k) F_neb[b][k] = F_phys[b][k] - 2.0 * f_dot_t * tau[k];
            } else {
                double f_spr = k_spr * (len_p - len_m);
                for (int k = 0; k < dim; ++k) F_neb[b][k] = (F_phys[b][k] - f_dot_t * tau[k]) + f_spr * tau[k];
            }
            for (int k = 0; k < dim; ++k) max_f = std::max(max_f, std::abs(F_neb[b][k]));
        }
        if (max_f < f_tol && (climbing || step > 120)) { res.converged = true; break; }

        double P = 0.0;
        for (int b = 1; b < Nb - 1; ++b)
            for (int k = 0; k < dim; ++k) P += V_fire[b][k] * F_neb[b][k];
        if (P > 0.0) {
            ++n_pos;
            if (n_pos > 5) { dt = std::min(dt * 1.08, dt_max); alpha *= 0.99; }
        } else {
            n_pos = 0;
            for (int b = 1; b < Nb - 1; ++b) std::fill(V_fire[b].begin(), V_fire[b].end(), 0.0);
            if (step > 0) { dt = std::max(dt * 0.5, dt_min); alpha = 0.25; }
        }
        double v2 = 0.0, f2 = 0.0;
        for (int b = 1; b < Nb - 1; ++b)
            for (int k = 0; k < dim; ++k) {
                V_fire[b][k] += dt * F_neb[b][k];
                v2 += V_fire[b][k] * V_fire[b][k];
                f2 += F_neb[b][k] * F_neb[b][k];
            }
        double sc = (f2 > 0.0) ? alpha * std::sqrt(v2 / f2) : 0.0;
        for (int b = 1; b < Nb - 1; ++b)
            for (int k = 0; k < dim; ++k)
                V_fire[b][k] = (1.0 - alpha) * V_fire[b][k] + sc * F_neb[b][k];

        double max_dr = 0.0;
        for (int b = 1; b < Nb - 1; ++b)
            for (int k = 0; k < dim; ++k) max_dr = std::max(max_dr, std::abs(dt * V_fire[b][k]));
        double step_sc = (max_dr > dr_cap) ? (dr_cap / max_dr) : 1.0;
        for (int b = 1; b < Nb - 1; ++b) {
            for (int k = 0; k < dim; ++k) R[b][k] += step_sc * dt * V_fire[b][k];
            double cx = 0, cy = 0, cz = 0;
            for (int i = 0; i < sys.N; ++i) {
                cx += R[b][3*i] - R[0][3*i]; cy += R[b][3*i+1] - R[0][3*i+1]; cz += R[b][3*i+2] - R[0][3*i+2];
            }
            cx /= sys.N; cy /= sys.N; cz /= sys.N;
            for (int i = 0; i < sys.N; ++i) { R[b][3*i] -= cx; R[b][3*i+1] -= cy; R[b][3*i+2] -= cz; }
        }
        for (int b = 1; b < Nb - 1; ++b) {
            for (int k = 0; k < dim; ++k) pwrap[k] = wrap_pos(R[b][k], sys.L, sys.invL);
            E[b] = sys.ef_verlet(pwrap, F_phys[b], vls[b]);
        }
    }
    res.max_f_neb = max_f;

    res.s_grid.assign(Nb, 0.0); res.E_grid = E; res.dEds_grid.assign(Nb, 0.0);
    for (int b = 1; b < Nb; ++b) {
        double seg2 = 0.0;
        for (int k = 0; k < dim; ++k) { double d = R[b][k] - R[b-1][k]; seg2 += d*d; }
        res.s_grid[b] = res.s_grid[b-1] + std::sqrt(seg2);
    }
    res.L_path = res.s_grid[Nb - 1];

    int kmax = -1; double emax = -1e18; int n_int_min = 0;
    for (int b = 1; b < Nb - 1; ++b) {
        if (E[b] > emax) { emax = E[b]; kmax = b; }
        if (E[b] < E[b-1] - 1e-4 && E[b] < E[b+1] - 1e-4) ++n_int_min;
    }
    res.saddle_idx = kmax; res.E_S = emax;
    res.V_b = emax - std::min(res.E_A, res.E_B);
    res.V_bA = emax - res.E_A;
    res.asym = std::abs(res.E_B - res.E_A);
    res.single_barrier = (n_int_min == 0 && kmax >= 1 && kmax <= Nb - 2 &&
                          emax > std::max(res.E_A, res.E_B) + 1e-5 &&
                          res.L_path < 4.0 * res.d_AB);

    for (int b = 1; b < Nb - 1; ++b) {
        for (int k = 0; k < dim; ++k) tau[k] = R[b+1][k] - R[b-1][k];
        double nt = vec_norm(tau);
        if (nt > 1e-15) for (double& x : tau) x /= nt;
        res.dEds_grid[b] = -vec_dot(F_phys[b], tau);
    }
    if (kmax >= 1 && kmax <= Nb - 2) {
        res.r_AS.resize(dim);
        for (int k = 0; k < dim; ++k) res.r_AS[k] = R[kmax][k] - R[0][k];
        res.d_AS = vec_norm(res.r_AS);
    }
    res.r_12.resize(dim);
    for (int k = 0; k < dim; ++k) res.r_12[k] = R[1][k] - R[0][k];
    zero_com_and_normalize(sys.N, res.r_12);
    compute_quantum_splittings(sys, rA, rB, res, 500);
    return res;
}

int run_unit_tests() {
    std::cout << "=== UNIT TESTS FOR glass_tls_engine ===\n";
    System sys; sys.init(125, 12345);
    double ad, as; sys.run_swap_mc(0.15, 300, 12345, ad, as);

    std::vector<double> f_vl;
    double E_vl = sys.total_energy_and_forces(sys.pos, f_vl);
    double E_bf = 0.0; std::vector<double> f_bf(3 * sys.N, 0.0);
    for (int i = 0; i < sys.N; ++i)
        for (int j = i + 1; j < sys.N; ++j) {
            double rx = pbc_delta(sys.pos[3*i] - sys.pos[3*j], sys.L, sys.invL);
            double ry = pbc_delta(sys.pos[3*i+1] - sys.pos[3*j+1], sys.L, sys.invL);
            double rz = pbc_delta(sys.pos[3*i+2] - sys.pos[3*j+2], sys.L, sys.invL);
            double r2 = rx*rx + ry*ry + rz*rz, sij = pair_sigma(sys.sigma[i], sys.sigma[j]);
            if (r2 < XC2 * sij * sij) {
                double e, h1; pair_ef(r2, sij, e, h1); E_bf += e;
                double fx = -h1*rx, fy = -h1*ry, fz = -h1*rz;
                f_bf[3*i] += fx; f_bf[3*i+1] += fy; f_bf[3*i+2] += fz;
                f_bf[3*j] -= fx; f_bf[3*j+1] -= fy; f_bf[3*j+2] -= fz;
            }
        }
    double max_fe = 0;
    for (int k = 0; k < 3 * sys.N; ++k) max_fe = std::max(max_fe, std::abs(f_vl[k] - f_bf[k]));
    std::cout << "[Test 0] Verlet vs brute-force: dE=" << std::abs(E_vl - E_bf) << " max_dF=" << max_fe << "\n";
    assert(std::abs(E_vl - E_bf) < 1e-12 && max_fe < 1e-12);

    double fmax = 0;
    double E0 = sys.fire_minimize(sys.pos, 1e-11, 8000, &fmax);
    auto cs = build_contacts(sys, sys.pos);
    assert(fmax < 1e-9);

    std::mt19937_64 rng(999); std::normal_distribution<double> G(0.0, 1.0);
    std::vector<double> u(3 * sys.N); for (double& x : u) x = G(rng); zero_com_and_normalize(sys.N, u);
    std::vector<double> Mu, U2, W3;
    double kap = apply_M(sys.N, cs, u, Mu);
    double tau = apply_U2(sys.N, cs, u, U2);
    double q4  = apply_W3(sys.N, cs, u, W3);
    auto eval_dVds = [&](double s) {
        std::vector<double> p2 = sys.pos, f2;
        for (int k = 0; k < 3 * sys.N; ++k) p2[k] = wrap_pos(p2[k] + s * u[k], sys.L, sys.invL);
        sys.total_energy_and_forces(p2, f2);
        return -vec_dot(f2, u);
    };
    double h1 = 1e-4, h2 = 5e-4, h3 = 2e-3;
    double d2_fd = (-eval_dVds(2*h1) + 8*eval_dVds(h1) - 8*eval_dVds(-h1) + eval_dVds(-2*h1)) / (12*h1);
    double d3_fd = (-eval_dVds(2*h2) + 16*eval_dVds(h2) - 30*eval_dVds(0) + 16*eval_dVds(-h2) - eval_dVds(-2*h2)) / (12*h2*h2);
    double d4_fd = (eval_dVds(2*h3) - 2*eval_dVds(h3) + 2*eval_dVds(-h3) - eval_dVds(-2*h3)) / (2*h3*h3*h3);
    std::cout << "[Test 1] kappa rel=" << std::abs(kap - d2_fd)/std::abs(kap)
              << " tau rel=" << std::abs(tau - d3_fd)/std::abs(tau)
              << " q4 rel=" << std::abs(q4 - d4_fd)/std::abs(q4) << "\n";
    assert(std::abs(kap - d2_fd)/std::abs(kap) < 1e-10);
    assert(std::abs(tau - d3_fd)/std::abs(tau) < 1e-7);
    assert(std::abs(q4 - d4_fd)/std::abs(q4) < 1e-4);

    HessianData H; H.compute(sys, sys.pos, cs); assert(H.valid_minimum);
    NonlinearMode nm; nm.pi = H.get_evec(3); populate_mode_diagnostics(sys.N, cs, H, nm);
    auto eval_dVds_curv = [&](double s) {
        std::vector<double> p2 = sys.pos, f2;
        for (int k = 0; k < 3 * sys.N; ++k)
            p2[k] = wrap_pos(p2[k] + s * nm.pi[k] + 0.5 * s * s * nm.eta[k], sys.L, sys.invL);
        sys.total_energy_and_forces(p2, f2);
        double d = 0.0; for (int k = 0; k < 3 * sys.N; ++k) d -= f2[k] * (nm.pi[k] + s * nm.eta[k]);
        return d;
    };
    double hc = 1e-3;
    double qeff_fd = (eval_dVds_curv(2*hc) - 2*eval_dVds_curv(hc) + 2*eval_dVds_curv(-hc) - eval_dVds_curv(-2*hc)) / (2*hc*hc*hc);
    std::cout << "[Test 2] q_bare=" << nm.q_bare << " q_eff=" << nm.q_eff
              << " fd=" << qeff_fd << " rel=" << std::abs(nm.q_eff - qeff_fd)/std::abs(nm.q_eff) << "\n";
    assert(std::abs(nm.q_eff - qeff_fd)/std::abs(nm.q_eff) < 1e-4);

    // Test 2b: Verify exact cubic-saddle transverse cancellation identity:
    // For a converged cubic mode pi, M_perp^+ (M pi)_perp + (s_S3 / 2) M_perp^+ (U:pi pi)_perp == 0!
    auto cm = solve_cubic_mode(sys.N, cs, H, H.get_evec(3), 50);
    if (cm.converged) {
        std::vector<double> Mpi, Upi, y1, y2;
        apply_M(sys.N, cs, cm.pi, Mpi); apply_U2(sys.N, cs, cm.pi, Upi);
        H.apply_Mperp_inv(cm.pi, Mpi, y1); H.apply_Mperp_inv(cm.pi, Upi, y2);
        double err_cancel = 0, n_y1 = vec_norm(y1);
        for (int k = 0; k < 3 * sys.N; ++k)
            err_cancel = std::max(err_cancel, std::abs(y1[k] + 0.5 * cm.s_saddle3 * y2[k]));
        std::cout << "[Test 2b] Cubic-saddle transverse cancellation: max_res=" << err_cancel
                  << " (rel=" << (n_y1 > 0 ? err_cancel / n_y1 : 0.0) << ")\n";
        assert(n_y1 == 0 || err_cancel / n_y1 < 1e-4);
    }

    for (double xi : {0.5, 1.0, 2.0}) {
        double exact = 2.0 * xi; int ng = 1200; double Lx = 3.5, dx = 2*Lx / (ng - 1);
        std::vector<double> Vraz(ng);
        for (int g = 0; g < ng; ++g) {
            double x = -Lx + g * dx;
            Vraz[g] = 0.125 * xi * xi * (std::cosh(4*x) - 1.0) - 2.0 * xi * std::cosh(2*x);
        }
        double split = solve_1d_schrodinger(Vraz, dx, std::sqrt(2.0));
        double rerr = std::abs(split - exact) / exact;
        std::cout << "[Test 3] Razavy xi=" << xi << " rel=" << rerr << "\n";
        assert(rerr < 1e-4);
    }
    std::cout << "ALL UNIT TESTS PASSED!\n";
    return 0;
}

struct DWRecord {
    int glass_id = 0, dw_id = 0, a1 = -1, a2 = -1;
    std::vector<double> rA, rB;
    double E_A = 0, E_B = 0;
    NEBResult neb;
};

void analyze_single_glass(const System& sys, double Tf, int glass_id, uint64_t seed,
                          int n_replicas, int n_cycles, double T_exp, int Nb_neb, int K_seeds,
                          std::ofstream& fa, std::ofstream& fd, std::ofstream* fneb,
                          int& neb_conv_budget, double Fs_from_prev, double t_swap,
                          std::ofstream* f_sel = nullptr, bool sel_only = false) {
    using Clock = std::chrono::steady_clock;
    auto sec_since = [&](Clock::time_point a) { return std::chrono::duration<double>(Clock::now() - a).count(); };
    int N = sys.N;

    auto t1 = Clock::now();
    std::vector<double> r0 = sys.pos;
    double fmax0 = 0.0;
    double E0 = sys.fire_minimize(r0, 1e-10, 8000, &fmax0);
    auto cs0 = build_contacts(sys, r0);
    HessianData H0; H0.compute(sys, r0, cs0);
    if (!H0.valid_minimum) {
        std::mt19937_64 rng_fix(seed + 77); std::normal_distribution<double> gn(0.0, 1e-4);
        for (int k = 0; k < 3 * N; ++k) r0[k] = wrap_pos(r0[k] + gn(rng_fix), sys.L, sys.invL);
        E0 = sys.fire_minimize(r0, 1e-10, 8000, &fmax0);
        cs0 = build_contacts(sys, r0); H0.compute(sys, r0, cs0);
    }

    // 2. Independent MD+FIRE landscape exploration
    std::map<std::pair<int,int>, DWRecord> dedup_dws;
    int n_hops = 0, n_rev_raw = 0, n_total_cycles = n_replicas * n_cycles;

    for (int rep = 0; rep < n_replicas; ++rep) {
        std::mt19937_64 rng(seed + 1000 * (rep + 1));
        std::normal_distribution<double> G(0.0, std::sqrt(T_exp));
        std::vector<double> p_md = r0, vel(3 * N);
        for (double& v : vel) v = G(rng);
        VerletPairList vl_md;
        sys.run_langevin_md(p_md, vel, vl_md, T_exp, 0.01, 1.0, 120, rng);

        std::vector<double> is_prev2 = r0, is_prev1 = r0;
        double E_prev2 = E0, E_prev1 = E0;
        bool has_prev2 = false;

        for (int cyc = 0; cyc < n_cycles; ++cyc) {
            sys.run_langevin_md(p_md, vel, vl_md, T_exp, 0.01, 1.0, 80, rng);
            std::vector<double> p_q = p_md;
            VerletPairList vl_q = vl_md;
            double fm = 0.0;
            double Eq = sys.fire_minimize_vl(p_q, vl_q, 5e-4, 320, &fm);
            if (fm > 5e-3) continue;

            auto d1 = disp_AB(sys, is_prev1, p_q);
            if (vec_norm(d1) > 0.08) {
                ++n_hops;
                if (has_prev2) {
                    auto d_ret = disp_AB(sys, is_prev2, p_q);
                    if (vec_norm(d_ret) < 0.04) {
                        ++n_rev_raw;
                        const auto& candA = (E_prev2 <= E_prev1) ? is_prev2 : is_prev1;
                        const auto& candB = (E_prev2 <= E_prev1) ? is_prev1 : is_prev2;
                        double eA = std::min(E_prev2, E_prev1), eB = std::max(E_prev2, E_prev1);
                        double asym = std::abs(eB - eA);
                        if (asym < 0.08) {
                            auto dab = disp_AB(sys, candA, candB);
                            double dab_norm = vec_norm(dab);
                            if (dab_norm > 0.08 && dab_norm < 3.0) {
                                int m1 = -1, m2 = -1; double b1 = -1, b2 = -1;
                                for (int i = 0; i < N; ++i) {
                                    double di2 = dab[3*i]*dab[3*i] + dab[3*i+1]*dab[3*i+1] + dab[3*i+2]*dab[3*i+2];
                                    if (di2 > b1) { b2 = b1; m2 = m1; b1 = di2; m1 = i; }
                                    else if (di2 > b2) { b2 = di2; m2 = i; }
                                }
                                auto key = std::make_pair(std::min(m1, m2), std::max(m1, m2));
                                auto it = dedup_dws.find(key);
                                if (it == dedup_dws.end() || asym < std::abs(it->second.E_B - it->second.E_A)) {
                                    DWRecord rec;
                                    rec.glass_id = glass_id; rec.a1 = m1; rec.a2 = m2;
                                    rec.rA = candA; rec.rB = candB; rec.E_A = eA; rec.E_B = eB;
                                    dedup_dws[key] = std::move(rec);
                                }
                            }
                        }
                    }
                }
                is_prev2 = is_prev1; E_prev2 = E_prev1; has_prev2 = true;
                is_prev1 = p_q; E_prev1 = Eq;
            }
        }
    }
    double t_md = sec_since(t1);

    // 3. CI-NEB + 1D Schrodinger on all deduplicated candidate DWs
    auto t2 = Clock::now();
    std::vector<DWRecord> valid_dws;
    int dw_counter = 0;
    for (auto& kv : dedup_dws) {
        auto& rec = kv.second;
        double fmA = 0, fmB = 0;
        rec.E_A = sys.fire_minimize(rec.rA, 1e-10, 3000, &fmA);
        rec.E_B = sys.fire_minimize(rec.rB, 1e-10, 3000, &fmB);
        if (rec.E_A > rec.E_B) { std::swap(rec.rA, rec.rB); std::swap(rec.E_A, rec.E_B); }
        rec.neb = run_ci_neb(sys, rec.rA, rec.rB, Nb_neb, 2.0, 1500, 2e-5);
        if (rec.neb.single_barrier && rec.neb.V_b > 1e-4 && rec.neb.V_b < 2.0) {
            rec.dw_id = dw_counter++;
            valid_dws.push_back(std::move(rec));
        }
    }
    // Sort by quantum splitting ascending so active TLS always prioritized!
    std::sort(valid_dws.begin(), valid_dws.end(), [](const DWRecord& a, const DWRecord& b) {
        return a.neb.E_qs_Ar_chord < b.neb.E_qs_Ar_chord;
    });
    double t_neb = sec_since(t2);

    // 4. Single-minimum analysis
    auto t3 = Clock::now();
    auto build_blind_libraries = [&](const std::vector<Contact>& cs, const HessianData& H,
                                     std::vector<NonlinearMode>& cubic_lib,
                                     std::vector<NonlinearMode>& quartic_lib,
                                     std::vector<int>& ranked_cages,
                                     std::vector<int>& cage_rank_of_atom) {
        ranked_cages.resize(N);
        std::iota(ranked_cages.begin(), ranked_cages.end(), 0);
        std::sort(ranked_cages.begin(), ranked_cages.end(), [&](int a, int b) { return H.s_min[a] < H.s_min[b]; });
        cage_rank_of_atom.assign(N, N);
        for (int r = 0; r < N; ++r) cage_rank_of_atom[ranked_cages[r]] = r;

        int K = std::min(K_seeds, N);
        std::vector<std::tuple<int,int,int>> seed_specs; // atom, dir_idx, cage_rank
        for (int r = 0; r < K; ++r) {
            seed_specs.push_back({ranked_cages[r], 0, r});
            if (r < K / 2) seed_specs.push_back({ranked_cages[r], 1, r});
        }
        int ns = (int)seed_specs.size();
        std::vector<double> Fmat((size_t)H.dim * ns, 0.0), Umat;
        for (int s = 0; s < ns; ++s) {
            int atom = std::get<0>(seed_specs[s]), didx = std::get<1>(seed_specs[s]);
            double* col = &Fmat[(size_t)s * H.dim];
            for (int a = 0; a < 3; ++a) {
                double val = H.e_loc[atom][didx*3 + a], mean = val / N;
                for (int j = 0; j < N; ++j) col[3*j + a] = -mean;
                col[3*atom + a] += val;
            }
        }
        H.apply_Minv_batch(ns, Fmat, Umat);
        std::vector<std::vector<double>> seeds; seeds.reserve(ns + 15);
        std::vector<int> s_ranks; s_ranks.reserve(ns + 15);
        for (int s = 0; s < ns; ++s) {
            std::vector<double> u(&Umat[(size_t)s * H.dim], &Umat[(size_t)s * H.dim] + H.dim);
            zero_com_and_normalize(N, u);
            seeds.push_back(std::move(u));
            s_ranks.push_back(std::get<2>(seed_specs[s]));
        }
        int added_hm = 0;
        for (int alpha = H.n_zero; alpha < std::min(H.dim, H.n_zero + 120) && added_hm < 15; ++alpha) {
            auto v = H.get_evec(alpha);
            if (participation_ratio(N, v) < 0.1) { seeds.push_back(std::move(v)); s_ranks.push_back(0); ++added_hm; }
        }
        H.batch_solve_nonlinear(3, cs, seeds, s_ranks, cubic_lib, 28);
        H.batch_solve_nonlinear(4, cs, seeds, s_ranks, quartic_lib, 28);
    };

    std::vector<NonlinearMode> c_lib0, q_lib0;
    std::vector<int> ranked0, rank_of0;
    if (H0.valid_minimum) build_blind_libraries(cs0, H0, c_lib0, q_lib0, ranked0, rank_of0);

    // Task 1: Whole-glass per-atom single-minimum features strictly from r0
    std::vector<double> hm_max_w(N, 0.0), hm_soft_w(N, 0.0);
    int n_qlm0 = 0;
    if (H0.valid_minimum) {
        double lmed = H0.evals[H0.dim / 2];
        for (int alpha = H0.n_zero; alpha < std::min(H0.dim, H0.n_zero + 300); ++alpha) {
            const double* col = &H0.evecs[(size_t)alpha * H0.dim];
            double s4 = 0.0;
            for (int i = 0; i < N; ++i) {
                double m2 = col[3*i]*col[3*i] + col[3*i+1]*col[3*i+1] + col[3*i+2]*col[3*i+2];
                s4 += m2 * m2;
            }
            if (1.0 / (N * s4) < 0.1 && H0.evals[alpha] < 0.05 * lmed) {
                ++n_qlm0;
                double invl = 1.0 / H0.evals[alpha];
                for (int i = 0; i < N; ++i) {
                    double m2 = col[3*i]*col[3*i] + col[3*i+1]*col[3*i+1] + col[3*i+2]*col[3*i+2];
                    hm_max_w[i] = std::max(hm_max_w[i], m2);
                    hm_soft_w[i] += m2 * invl;
                }
            }
        }
    }
    std::vector<double> c3_max_w(N, 0.0), c3_sum_w(N, 0.0), c3_min_V(N, 1e3), c3_best_S(N, 1e3), c3_max_eta(N, 0.0), c3_min_kap(N, 1e3);
    for (const auto& nm : c_lib0) {
        for (int i = 0; i < N; ++i) {
            double m2 = nm.pi[3*i]*nm.pi[3*i] + nm.pi[3*i+1]*nm.pi[3*i+1] + nm.pi[3*i+2]*nm.pi[3*i+2];
            c3_max_w[i] = std::max(c3_max_w[i], m2);
            c3_sum_w[i] += m2;
            if (m2 > 0.05) {
                c3_min_V[i] = std::min(c3_min_V[i], nm.V_barrier3);
                c3_best_S[i] = std::min(c3_best_S[i], nm.S_wkb3);
                c3_min_kap[i] = std::min(c3_min_kap[i], nm.kappa);
                double e2 = nm.eta[3*i]*nm.eta[3*i] + nm.eta[3*i+1]*nm.eta[3*i+1] + nm.eta[3*i+2]*nm.eta[3*i+2];
                c3_max_eta[i] = std::max(c3_max_eta[i], std::sqrt(e2));
            }
        }
    }
    std::vector<double> q4_max_w(N, 0.0), q4_sum_w(N, 0.0);
    for (const auto& nm : q_lib0) {
        for (int i = 0; i < N; ++i) {
            double m2 = nm.pi[3*i]*nm.pi[3*i] + nm.pi[3*i+1]*nm.pi[3*i+1] + nm.pi[3*i+2]*nm.pi[3*i+2];
            q4_max_w[i] = std::max(q4_max_w[i], m2);
            q4_sum_w[i] += m2;
        }
    }

    double E_thr_Ar = 2.0 * M_PI * 0.0156 * 0.0156;
    std::vector<int> atom_is_dw(N, 0), atom_is_s1(N, 0), atom_is_strict_tls(N, 0);
    std::vector<double> atom_min_Eqs(N, 1e9);
    for (const auto& rec : valid_dws) {
        int m1 = rec.a1;
        atom_is_dw[m1] = 1;
        atom_min_Eqs[m1] = std::min(atom_min_Eqs[m1], rec.neb.E_qs_Ar_chord);
        if (rec.neb.E_qs_Ar_chord < 3.0 * E_thr_Ar) atom_is_s1[m1] = 1;
        if (rec.neb.E_qs_Ar_chord < E_thr_Ar) atom_is_strict_tls[m1] = 1;
    }

    if (H0.valid_minimum && fa.is_open()) {
        double smed = H0.s_min[ranked0[N/2]];
        for (int i = 0; i < N; ++i) {
            fa << glass_id << "," << N << "," << Tf << "," << i << ","
               << sys.sigma[i] << "," << H0.coord[i] << "," << H0.local_e[i] << "," << H0.prestress[i] << ","
               << H0.bare_s_min[i] << "," << (H0.s_min[i]/smed) << "," << ((double)rank_of0[i]/N) << ","
               << hm_max_w[i] << "," << hm_soft_w[i] << ","
               << c3_max_w[i] << "," << c3_sum_w[i] << "," << c3_min_V[i] << "," << c3_best_S[i] << ","
               << c3_min_kap[i] << "," << c3_max_eta[i] << ","
               << q4_max_w[i] << "," << q4_sum_w[i] << ","
               << atom_is_dw[i] << "," << atom_is_s1[i] << "," << atom_is_strict_tls[i] << ","
               << atom_min_Eqs[i] << "\n";
        }
    }

    // Task 2: Exact minimum-A analysis (cache Hessian + blind libs per unique minimum A, up to 7 caches; always keep active TLS!)
    struct MinCache {
        std::vector<double> r;
        std::vector<Contact> cs;
        HessianData H;
        std::vector<NonlinearMode> c_lib, q_lib;
        std::vector<int> ranked, rank_of;
        NonlinearMode single_soft_cubic;
        NonlinearMode top1_cage_cubic;
        std::vector<double> softest_lin;
        std::vector<double> softest_qlm;
        bool has_softest_qlm = false;
        std::vector<std::vector<double>> loc_modes_K; // precomputed local_cage_mode(ranked[r], 0)
    };
    std::vector<MinCache> caches;
    auto init_cache_loc = [&](MinCache& mc) {
        int Kloc = std::min(K_seeds, N);
        mc.loc_modes_K.resize(Kloc);
        std::vector<double> Fmat((size_t)mc.H.dim * Kloc, 0.0), Umat;
        for (int r = 0; r < Kloc; ++r) {
            int atom = mc.ranked[r];
            double* col = &Fmat[(size_t)r * mc.H.dim];
            for (int a = 0; a < 3; ++a) {
                double val = mc.H.e_loc[atom][a], mean = val / N;
                for (int j = 0; j < N; ++j) col[3*j + a] = -mean;
                col[3*atom + a] += val;
            }
        }
        mc.H.apply_Minv_batch(Kloc, Fmat, Umat);
        for (int r = 0; r < Kloc; ++r) {
            mc.loc_modes_K[r].assign(&Umat[(size_t)r * mc.H.dim], &Umat[(size_t)r * mc.H.dim] + mc.H.dim);
            zero_com_and_normalize(N, mc.loc_modes_K[r]);
        }
        if (f_sel) {
            mc.top1_cage_cubic = solve_cubic_mode(N, mc.cs, mc.H, mc.loc_modes_K[0], 40);
            mc.has_softest_qlm = false;
            for (int alpha = mc.H.n_zero; alpha < std::min(mc.H.dim, mc.H.n_zero + 300); ++alpha) {
                auto v = mc.H.get_evec(alpha);
                if (participation_ratio(N, v) < 0.1) {
                    mc.softest_qlm = std::move(v);
                    mc.has_softest_qlm = true;
                    break;
                }
            }
        }
    };
    if (H0.valid_minimum) {
        caches.emplace_back();
        caches[0].r = r0; caches[0].cs = cs0; caches[0].H = H0;
        caches[0].c_lib = c_lib0; caches[0].q_lib = q_lib0;
        caches[0].ranked = ranked0; caches[0].rank_of = rank_of0;
        caches[0].softest_lin = H0.get_evec(H0.n_zero);
        caches[0].single_soft_cubic = solve_cubic_mode(N, cs0, H0, caches[0].softest_lin, 40);
        init_cache_loc(caches[0]);
    }
    auto get_cache = [&](const std::vector<double>& rA, bool is_priority) -> MinCache* {
        for (auto& mc : caches) {
            if (vec_norm(disp_AB(sys, mc.r, rA)) < 1e-3) return &mc;
        }
        if ((int)caches.size() >= 6 && !is_priority) return nullptr;
        caches.emplace_back();
        auto& mc = caches.back();
        mc.r = rA; mc.cs = build_contacts(sys, rA); mc.H.compute(sys, rA, mc.cs);
        if (mc.H.valid_minimum) {
            build_blind_libraries(mc.cs, mc.H, mc.c_lib, mc.q_lib, mc.ranked, mc.rank_of);
            mc.softest_lin = mc.H.get_evec(mc.H.n_zero);
            mc.single_soft_cubic = solve_cubic_mode(N, mc.cs, mc.H, mc.softest_lin, 40);
            init_cache_loc(mc);
        }
        return &mc;
    };

    for (const auto& rec : valid_dws) {
        bool is_prio = (rec.neb.E_qs_Ar_chord < 5.0 * E_thr_Ar);
        MinCache* mc = get_cache(rec.rA, is_prio);
        if (!mc || !mc->H.valid_minimum) continue;
        const auto& H = mc->H;
        const auto& cs = mc->cs;
        const auto& rAB = rec.neb.r_AB;
        const auto& rAS = rec.neb.r_AS;
        const auto& r12 = rec.neb.r_12;
        double smed = H.s_min[mc->ranked[N/2]];

        // 1. Global linear modes (best QLM, best all, AND zero-selection linear mode with largest weight on a1!)
        double c_lin_soft = overlap_c(rAB, mc->softest_lin);
        double c_lin_best_qlm = 0.0, c_lin_best_all = 0.0, a_lin_best_all = 0.0, omega_lin_best = 0.0;
        int best_lin_a1_idx = H.n_zero; double best_w_a1 = -1.0;
        int best_qlm_idx = H.n_zero;
        for (int alpha = H.n_zero; alpha < H.dim; ++alpha) {
            const double* col = &H.evecs[(size_t)alpha * H.dim];
            double dot = 0.0;
            for (int k = 0; k < 3 * N; ++k) dot += col[k] * rAB[k];
            double cval = std::abs(dot) / rec.neb.d_AB;
            if (cval > c_lin_best_all) {
                c_lin_best_all = cval; omega_lin_best = std::sqrt(H.evals[alpha]);
                auto v = H.get_evec(alpha); a_lin_best_all = overlap_a(N, rAB, v);
            }
            if (alpha < H.n_zero + 300) {
                double s4 = 0.0;
                for (int i = 0; i < N; ++i) {
                    double m2 = col[3*i]*col[3*i] + col[3*i+1]*col[3*i+1] + col[3*i+2]*col[3*i+2];
                    s4 += m2 * m2;
                }
                if (1.0 / (N * s4) < 0.1) {
                    if (cval > c_lin_best_qlm) { c_lin_best_qlm = cval; best_qlm_idx = alpha; }
                    double wa1 = col[3*rec.a1]*col[3*rec.a1] + col[3*rec.a1+1]*col[3*rec.a1+1] + col[3*rec.a1+2]*col[3*rec.a1+2];
                    if (wa1 > best_w_a1) { best_w_a1 = wa1; best_lin_a1_idx = alpha; }
                }
            }
        }
        // Exact valley-curved linear mode (valid because (M v)_perp = 0 for linear eigenvectors!)
        NonlinearMode lin_a1_nm; lin_a1_nm.pi = H.get_evec(best_lin_a1_idx);
        populate_mode_diagnostics(N, cs, H, lin_a1_nm);
        double c_lin_at_a1 = overlap_c(rAB, lin_a1_nm.pi);
        double c_lin_at_a1_rAS = (rec.neb.d_AS > 1e-6) ? overlap_c(rAS, lin_a1_nm.pi) : 0.0;
        auto curved_lin_vec = [&](const NonlinearMode& lm) {
            std::vector<double> rc(3 * N);
            double s = std::min(lm.s_saddle3, 0.35);
            double coeff = 0.5 * s * s;
            if (lm.eta_norm * coeff > 0.7 * s && lm.eta_norm > 1e-12) coeff = 0.7 * s / lm.eta_norm;
            for (int k = 0; k < 3 * N; ++k) rc[k] = s * lm.pi[k] + coeff * lm.eta[k];
            return rc;
        };
        double c_lin_curv_at_a1 = overlap_c(rAB, curved_lin_vec(lin_a1_nm));
        double c_lin_curv_at_a1_rAS = (rec.neb.d_AS > 1e-6) ? overlap_c(rAS, curved_lin_vec(lin_a1_nm)) : 0.0;

        // Also curved best QLM (checking if valley curvature rotates linear QLM toward r_AS and r_AB!)
        NonlinearMode lin_best_nm; lin_best_nm.pi = H.get_evec(best_qlm_idx);
        populate_mode_diagnostics(N, cs, H, lin_best_nm);
        double c_lin_best_qlm_curv = overlap_c(rAB, curved_lin_vec(lin_best_nm));
        double c_lin_best_qlm_rAS  = (rec.neb.d_AS > 1e-6) ? overlap_c(rAS, lin_best_nm.pi) : 0.0;
        double c_lin_best_qlm_curv_rAS = (rec.neb.d_AS > 1e-6) ? overlap_c(rAS, curved_lin_vec(lin_best_nm)) : 0.0;

        // 2. Khomenko Fig 8 single-seed cubic baseline
        double c_single_c3 = overlap_c(rAB, mc->single_soft_cubic.pi);

        // 3. Local Schur-complement cage response modes (single-vector at_a1, 3D subspace at_a1, AND K=10/25/50!)
        auto u_a1_0 = H.local_cage_mode(rec.a1, 0);
        auto u_a1_1 = H.local_cage_mode(rec.a1, 1);
        auto u_a1_2 = H.local_cage_mode(rec.a1, 2);
        double c_loc_a1 = overlap_c(rAB, u_a1_0);
        double a_loc_a1 = overlap_a(N, rAB, u_a1_0);
        double c_loc_a1_rAS = (rec.neb.d_AS > 1e-6) ? overlap_c(rAS, u_a1_0) : 0.0;
        double c_loc_a1_best3 = std::max({c_loc_a1, overlap_c(rAB, u_a1_1), overlap_c(rAB, u_a1_2)});
        double c_loc_K10 = 0.0, c_loc_K25 = 0.0, c_loc_Kall = 0.0;
        for (int r = 0; r < (int)mc->loc_modes_K.size(); ++r) {
            double cv = overlap_c(rAB, mc->loc_modes_K[r]);
            if (r < 10) c_loc_K10 = std::max(c_loc_K10, cv);
            if (r < 25) c_loc_K25 = std::max(c_loc_K25, cv);
            c_loc_Kall = std::max(c_loc_Kall, cv);
        }

        // 4. Blind multi-seeded cubic nonlinear modes (library best by K=10/25/all + zero-selection at_a1!)
        double c_bc3_K10 = 0.0, c_bc3_K25 = 0.0, c_bc3 = 0.0, a_bc3 = 0.0, c_bc3_rAS = 0.0;
        const NonlinearMode* best_bc3 = nullptr;
        const NonlinearMode* lib_a1_bc3 = nullptr; double best_c3_wa1 = -1.0;
        for (const auto& nm : mc->c_lib) {
            double cval = overlap_c(rAB, nm.pi);
            if (nm.min_seed_rank < 10) c_bc3_K10 = std::max(c_bc3_K10, cval);
            if (nm.min_seed_rank < 25) c_bc3_K25 = std::max(c_bc3_K25, cval);
            if (cval > c_bc3) {
                c_bc3 = cval; a_bc3 = overlap_a(N, rAB, nm.pi);
                c_bc3_rAS = (rec.neb.d_AS > 1e-6) ? overlap_c(rAS, nm.pi) : 0.0;
                best_bc3 = &nm;
            }
            double wa1 = nm.pi[3*rec.a1]*nm.pi[3*rec.a1] + nm.pi[3*rec.a1+1]*nm.pi[3*rec.a1+1] + nm.pi[3*rec.a1+2]*nm.pi[3*rec.a1+2];
            if (wa1 > best_c3_wa1) { best_c3_wa1 = wa1; lib_a1_bc3 = &nm; }
        }
        // Strictly single-vector cubic & quartic modes converged directly from u_a1_0 (ZERO library selection!)
        auto nm_c3_a1 = solve_cubic_mode(N, cs, H, u_a1_0, 40);
        auto nm_q4_a1 = solve_quartic_mode(N, cs, H, u_a1_0, 40);
        double c_bc3_a1 = overlap_c(rAB, nm_c3_a1.pi);
        double a_bc3_a1 = overlap_a(N, rAB, nm_c3_a1.pi);
        double c_bq4_a1 = overlap_c(rAB, nm_q4_a1.pi);
        double a_bq4_a1 = overlap_a(N, rAB, nm_q4_a1.pi);
        double c_bc3_lib_a1 = lib_a1_bc3 ? overlap_c(rAB, lib_a1_bc3->pi) : 0.0;

        // 5. Blind multi-seeded quartic nonlinear modes
        double c_bq4_K10 = 0.0, c_bq4_K25 = 0.0, c_bq4 = 0.0, a_bq4 = 0.0;
        const NonlinearMode* lib_a1_bq4 = nullptr; double best_q4_wa1 = -1.0;
        for (const auto& nm : mc->q_lib) {
            double cval = overlap_c(rAB, nm.pi);
            if (nm.min_seed_rank < 10) c_bq4_K10 = std::max(c_bq4_K10, cval);
            if (nm.min_seed_rank < 25) c_bq4_K25 = std::max(c_bq4_K25, cval);
            if (cval > c_bq4) { c_bq4 = cval; a_bq4 = overlap_a(N, rAB, nm.pi); }
            double wa1 = nm.pi[3*rec.a1]*nm.pi[3*rec.a1] + nm.pi[3*rec.a1+1]*nm.pi[3*rec.a1+1] + nm.pi[3*rec.a1+2]*nm.pi[3*rec.a1+2];
            if (wa1 > best_q4_wa1) { best_q4_wa1 = wa1; lib_a1_bq4 = &nm; }
        }
        double c_bq4_lib_a1 = lib_a1_bq4 ? overlap_c(rAB, lib_a1_bq4->pi) : 0.0;

        if (f_sel) {
            // Exact fine-quench largest mover a1_fine = argmax_i |r_B,i - r_A,i|
            int a1_fine = -1; double best_d2 = -1.0;
            for (int i = 0; i < N; ++i) {
                double di2 = rAB[3*i]*rAB[3*i] + rAB[3*i+1]*rAB[3*i+1] + rAB[3*i+2]*rAB[3*i+2];
                if (di2 > best_d2) { best_d2 = di2; a1_fine = i; }
            }
            int a1_eq_fine = (a1_fine == rec.a1) ? 1 : 0;
            double c_loc_a1_fine = c_loc_a1, c_c3_a1_fine = c_bc3_a1;
            if (!a1_eq_fine && a1_fine >= 0) {
                auto u_fine = H.local_cage_mode(a1_fine, 0);
                c_loc_a1_fine = overlap_c(rAB, u_fine);
                auto nm_c3_fine = solve_cubic_mode(N, cs, H, u_fine, 40);
                c_c3_a1_fine = overlap_c(rAB, nm_c3_fine.pi);
            }
            // Strictly unconditioned whole-glass single-vector first-minimum selection rules:
            double c_lin_soft_qlm = mc->has_softest_qlm ? overlap_c(rAB, mc->softest_qlm) : c_lin_soft;
            double c_loc_top1 = (!mc->loc_modes_K.empty()) ? overlap_c(rAB, mc->loc_modes_K[0]) : 0.0;
            double c_bc3_top1_seed = mc->top1_cage_cubic.pi.empty() ? 0.0 : overlap_c(rAB, mc->top1_cage_cubic.pi);
            const NonlinearMode *m_minV3 = nullptr, *m_minS3 = nullptr, *m_minKap3 = nullptr;
            double best_V3 = 1e30, best_S3 = 1e30, best_K3 = 1e30;
            for (const auto& nm : mc->c_lib) {
                if (nm.V_barrier3 > 0.0 && nm.V_barrier3 < best_V3) { best_V3 = nm.V_barrier3; m_minV3 = &nm; }
                if (nm.S_wkb3 > 0.0 && nm.S_wkb3 < best_S3) { best_S3 = nm.S_wkb3; m_minS3 = &nm; }
                if (nm.kappa > 0.0 && nm.kappa < best_K3) { best_K3 = nm.kappa; m_minKap3 = &nm; }
            }
            const NonlinearMode *m_minKap4 = nullptr; double best_K4 = 1e30;
            for (const auto& nm : mc->q_lib) {
                if (nm.kappa > 0.0 && nm.kappa < best_K4) { best_K4 = nm.kappa; m_minKap4 = &nm; }
            }
            double c_bc3_minV3  = m_minV3   ? overlap_c(rAB, m_minV3->pi)   : 0.0;
            double c_bc3_minS3  = m_minS3   ? overlap_c(rAB, m_minS3->pi)   : 0.0;
            double c_bc3_minkap = m_minKap3 ? overlap_c(rAB, m_minKap3->pi) : 0.0;
            double c_bq4_minkap = m_minKap4 ? overlap_c(rAB, m_minKap4->pi) : 0.0;
            // Site-conditioned first-minimum anchor diagnostics at a1:
            auto atom_w = [](const std::vector<double>& v, int idx) {
                return v[3*idx]*v[3*idx] + v[3*idx+1]*v[3*idx+1] + v[3*idx+2]*v[3*idx+2];
            };
            double ov_loc_c3_a1 = overlap_c(u_a1_0, nm_c3_a1.pi);
            double w_a1_loc = atom_w(u_a1_0, rec.a1);
            double w_a1_c3  = atom_w(nm_c3_a1.pi, rec.a1);
            int c3_main_is_a1 = (nm_c3_a1.main_atom == rec.a1) ? 1 : 0;
            double ov_loc_q4_a1 = overlap_c(u_a1_0, nm_q4_a1.pi);
            double w_a1_q4  = atom_w(nm_q4_a1.pi, rec.a1);
            int q4_main_is_a1 = (nm_q4_a1.main_atom == rec.a1) ? 1 : 0;

            (*f_sel) << glass_id << "," << rec.dw_id << "," << N << "," << Tf << ","
                     << rec.a1 << "," << a1_fine << "," << a1_eq_fine << ","
                     << rec.E_A << "," << rec.E_B << "," << rec.neb.V_b << "," << rec.neb.d_AB << ","
                     << rec.neb.E_qs_Ar_chord << "," << (H.s_min[rec.a1]/smed) << "," << ((double)mc->rank_of[rec.a1]/N) << ","
                     << c_lin_soft << "," << c_lin_soft_qlm << "," << c_single_c3 << ","
                     << c_loc_top1 << "," << c_bc3_top1_seed << ","
                     << c_bc3_minV3 << "," << c_bc3_minS3 << "," << c_bc3_minkap << "," << c_bq4_minkap << ","
                     << c_loc_a1 << "," << c_bc3_a1 << "," << c_bq4_a1 << ","
                     << c_loc_a1_fine << "," << c_c3_a1_fine << ","
                     << ov_loc_c3_a1 << "," << w_a1_loc << "," << w_a1_c3 << "," << c3_main_is_a1 << ","
                     << ov_loc_q4_a1 << "," << w_a1_q4 << "," << q4_main_is_a1 << ","
                     << nm_c3_a1.kappa << "," << nm_c3_a1.V_barrier3 << "," << nm_c3_a1.S_wkb3 << "," << nm_c3_a1.neff << "\n";
        }
        if (sel_only) continue;

        // 6. Oracle upper bound (Khomenko Fig 7)
        auto orc3 = solve_cubic_mode(N, cs, H, rAB, 45);
        auto orc4 = solve_quartic_mode(N, cs, H, rAB, 45);
        double c_orc3 = overlap_c(rAB, orc3.pi), a_orc3 = overlap_a(N, rAB, orc3.pi);
        double c_orc4 = overlap_c(rAB, orc4.pi), a_orc4 = overlap_a(N, rAB, orc4.pi);

        // 7. Straight 1D slice test vs Level-2 blind FIRE push-off (testing u_a1_0 & nm_c3_a1!)
        int straight_dw = 0, push_c3_hits_B = 0, push_loc_hits_B = 0, push_any_dw = 0;
        {
            VerletPairList vl_s; vl_s.build(N, sys.L, sys.invL, sys.sigma, rec.rA);
            std::vector<double> ptmp(3 * N);
            const auto& v_chk = best_bc3 ? best_bc3->pi : nm_c3_a1.pi;
            double prevE = rec.E_A, maxE = rec.E_A; bool rose = false;
            for (int st = 1; st <= 24; ++st) {
                double s = 0.05 * st;
                for (int k = 0; k < 3 * N; ++k) ptmp[k] = wrap_pos(rec.rA[k] + s * v_chk[k], sys.L, sys.invL);
                double e = sys.energy_verlet(ptmp, vl_s);
                if (e > maxE + 1e-5) { maxE = e; rose = true; }
                if (rose && e < maxE - 1e-4 && e < prevE) { straight_dw = 1; break; }
                prevE = e;
            }
            // Level-2 push-off from u_a1_0 at s=0.45 (+/-) and nm_c3_a1 at s=0.45 (+/-)
            for (double sign : {1.0, -1.0}) {
                for (double sp : {0.35, 0.55}) {
                    for (int k = 0; k < 3 * N; ++k) ptmp[k] = wrap_pos(rec.rA[k] + sign * sp * u_a1_0[k], sys.L, sys.invL);
                    VerletPairList vl_p = vl_s; double fm = 0;
                    sys.fire_minimize_vl(ptmp, vl_p, 1e-6, 800, &fm);
                    if (vec_norm(disp_AB(sys, rec.rA, ptmp)) > 0.08) push_any_dw = 1;
                    if (vec_norm(disp_AB(sys, rec.rB, ptmp)) < 0.06) push_loc_hits_B = 1;

                    for (int k = 0; k < 3 * N; ++k) ptmp[k] = wrap_pos(rec.rA[k] + sign * sp * nm_c3_a1.pi[k], sys.L, sys.invL);
                    vl_p = vl_s;
                    sys.fire_minimize_vl(ptmp, vl_p, 1e-6, 800, &fm);
                    if (vec_norm(disp_AB(sys, rec.rA, ptmp)) > 0.08) push_any_dw = 1;
                    if (vec_norm(disp_AB(sys, rec.rB, ptmp)) < 0.06) push_c3_hits_B = 1;
                }
            }
        }

        NonlinearMode dummy;
        const NonlinearMode& b3 = best_bc3 ? *best_bc3 : dummy;

        fd << glass_id << "," << rec.dw_id << "," << N << "," << Tf << "," << rec.a1 << "," << rec.a2 << ","
           << rec.E_A << "," << rec.E_B << "," << rec.neb.V_b << "," << rec.neb.V_bA << "," << rec.neb.asym << ","
           << rec.neb.d_AB << "," << rec.neb.d_AS << "," << rec.neb.L_path << "," << (rec.neb.L_path / rec.neb.d_AB) << "," << rec.neb.neff_AB << ","
           << overlap_c(r12, rAB) << "," << ((rec.neb.d_AS > 1e-6) ? overlap_c(r12, rAS) : 0.0) << "," << rec.neb.omega_A_path << ","
           << rec.neb.E_qs_Ar_chord << "," << rec.neb.E_qs_Ar_harm << "," << rec.neb.E_qs_NiP_chord << "," << rec.neb.E_qs_NiP_harm << ","
           << (H.s_min[rec.a1]/smed) << "," << ((double)mc->rank_of[rec.a1]/N) << "," << H.bare_s_min[rec.a1] << ","
           << H.coord[rec.a1] << "," << H.prestress[rec.a1] << ","
           << c_lin_soft << "," << c_lin_best_qlm << "," << c_lin_best_qlm_curv << ","
           << c_lin_best_qlm_rAS << "," << c_lin_best_qlm_curv_rAS << ","
           << c_lin_best_all << "," << a_lin_best_all << "," << omega_lin_best << ","
           << c_lin_at_a1 << "," << c_lin_curv_at_a1 << "," << c_lin_at_a1_rAS << "," << c_lin_curv_at_a1_rAS << ","
           << c_single_c3 << ","
           << c_loc_a1 << "," << a_loc_a1 << "," << c_loc_a1_rAS << "," << c_loc_a1_best3 << ","
           << c_loc_K10 << "," << c_loc_K25 << "," << c_loc_Kall << ","
           << c_bc3_K10 << "," << c_bc3_K25 << "," << c_bc3 << "," << a_bc3 << "," << c_bc3_rAS << ","
           << c_bq4_K10 << "," << c_bq4_K25 << "," << c_bq4 << "," << a_bq4 << ","
           << c_bc3_a1 << "," << a_bc3_a1 << "," << c_bq4_a1 << "," << a_bq4_a1 << ","
           << c_bc3_lib_a1 << "," << c_bq4_lib_a1 << ","
           << c_orc3 << "," << a_orc3 << "," << c_orc4 << "," << a_orc4 << ","
           << b3.kappa << "," << b3.tau << "," << b3.q_bare << "," << b3.q_eff << "," << b3.s_saddle3 << "," << b3.V_barrier3 << "," << b3.S_wkb3 << "," << b3.eta_norm << "," << b3.neff << ","
           << nm_c3_a1.kappa << "," << nm_c3_a1.tau << "," << nm_c3_a1.q_bare << "," << nm_c3_a1.q_eff << ","
           << nm_c3_a1.s_saddle3 << "," << nm_c3_a1.V_barrier3 << "," << nm_c3_a1.S_wkb3 << "," << nm_c3_a1.eta_norm << ","
           << nm_q4_a1.kappa << "," << nm_q4_a1.q_bare << "," << nm_q4_a1.q_eff << ","
           << lin_best_nm.q_bare << "," << lin_best_nm.q_eff << ","
           << orc3.kappa << "," << orc3.tau << "," << orc3.q_bare << "," << orc3.q_eff << "," << orc3.s_saddle3 << "," << orc3.V_barrier3 << "," << orc3.S_wkb3 << ","
           << straight_dw << "," << push_loc_hits_B << "," << push_c3_hits_B << "," << push_any_dw << ","
           << mc->c_lib.size() << "," << mc->q_lib.size() << "\n";

        if (fneb && neb_conv_budget > 0 && (rec.neb.E_qs_Ar_chord < 4.0 * E_thr_Ar || neb_conv_budget > 5)) {
            --neb_conv_budget;
            for (int nb_test : {12, 24, 40}) {
                auto nr = run_ci_neb(sys, rec.rA, rec.rB, nb_test, 2.0, 2500, 1e-5);
                (*fneb) << glass_id << "," << rec.dw_id << "," << N << "," << Tf << "," << nb_test << ","
                        << (nr.single_barrier ? 1 : 0) << "," << nr.V_b << "," << nr.L_path << "," << nr.d_AB << ","
                        << overlap_c(nr.r_12, nr.r_AB) << "," << nr.E_qs_Ar_chord << "," << nr.E_qs_Ar_harm << "," << nr.max_f_neb << "\n";
            }
        }
    }
    double t_modes = sec_since(t3);

    int n_s1 = 0, n_strict = 0;
    for (const auto& rec : valid_dws) {
        if (rec.neb.E_qs_Ar_chord < 3.0 * E_thr_Ar) ++n_s1;
        if (rec.neb.E_qs_Ar_chord < E_thr_Ar) ++n_strict;
    }
    std::cout << "GLASS_DONE id=" << glass_id << " N=" << N << " Tf=" << std::fixed << std::setprecision(3) << Tf
              << " eIS=" << std::setprecision(5) << E0/N
              << " Fs_prev=" << std::setprecision(3) << Fs_from_prev
              << " hops=" << n_hops << "/" << n_total_cycles
              << " dedup=" << dedup_dws.size() << " valid_dws=" << valid_dws.size()
              << " S1=" << n_s1 << " strictTLS=" << n_strict
              << " nC3=" << c_lib0.size() << " nQ4=" << q_lib0.size() << " caches=" << caches.size()
              << " t[swap=" << std::setprecision(1) << t_swap
              << "s md=" << t_md << "s neb=" << t_neb << "s modes=" << t_modes << "s]\n" << std::flush;
}

int run_batch_job(int N, double Tf, int n_glasses, uint64_t seed, int n_burn, int n_sep,
                  int n_replicas, int n_cycles, double T_exp, int Nb_neb, int K_seeds,
                  const std::string& out_prefix, int neb_conv_budget) {
    using Clock = std::chrono::steady_clock;
    std::ofstream fa(out_prefix + "_atoms.csv");
    fa << "glass_id,N,Tf,atom,sigma,coord,local_e,prestress,bare_s_min,s_min,s_min_rank,"
       << "hm_max_w,hm_soft_w,c3_max_w,c3_sum_w,c3_min_V,c3_best_S,c3_min_kap,c3_max_eta,"
       << "q4_max_w,q4_sum_w,is_dw,is_s1_tls,is_strict_tls,min_Eqs_Ar\n";

    std::ofstream fd(out_prefix + "_dws.csv");
    fd << "glass_id,dw_id,N,Tf,a1,a2,E_A,E_B,V_b,V_bA,asym,d_AB,d_AS,L_path,path_curv_ratio,neff_AB,"
       << "c_r12_rAB,c_r12_rAS,omega_A_path,E_qs_Ar_chord,E_qs_Ar_harm,E_qs_NiP_chord,E_qs_NiP_harm,"
       << "a1_smin_rel,a1_smin_rank,a1_bare_smin,a1_coord,a1_prestress,"
       << "c_lin_softest,c_lin_best_qlm,c_lin_best_qlm_curv,c_lin_best_qlm_rAS,c_lin_best_qlm_curv_rAS,"
       << "c_lin_best_all,a_lin_best_all,omega_lin_best_all,"
       << "c_lin_at_a1,c_lin_curv_at_a1,c_lin_at_a1_rAS,c_lin_curv_at_a1_rAS,"
       << "c_single_seed_c3,"
       << "c_loc_cage_a1,a_loc_cage_a1,c_loc_cage_a1_rAS,c_loc_cage_a1_best3,"
       << "c_loc_K10,c_loc_K25,c_loc_Kall,"
       << "c_bc3_K10,c_bc3_K25,c_blind_c3_best,a_blind_c3_best,c_blind_c3_rAS,"
       << "c_bq4_K10,c_bq4_K25,c_blind_q4_best,a_blind_q4_best,"
       << "c_blind_c3_at_a1,a_blind_c3_at_a1,c_blind_q4_at_a1,a_blind_q4_at_a1,"
       << "c_bc3_lib_a1,c_bq4_lib_a1,"
       << "c_oracle_c3,a_oracle_c3,c_oracle_q4,a_oracle_q4,"
       << "bc3_kappa,bc3_tau,bc3_qbare,bc3_qeff,bc3_sS3,bc3_V3,bc3_Swkb3,bc3_eta_norm,bc3_neff,"
       << "a1c3_kappa,a1c3_tau,a1c3_qbare,a1c3_qeff,a1c3_sS3,a1c3_V3,a1c3_Swkb3,a1c3_eta_norm,"
       << "a1q4_kappa,a1q4_qbare,a1q4_qeff,"
       << "lin_qbare,lin_qeff,"
       << "orc_kappa,orc_tau,orc_qbare,orc_qeff,orc_sS3,orc_V3,orc_Swkb3,"
       << "straight_1d_has_dw,push_loc_hits_B,push_c3_hits_B,push_any_dw,n_blind_c3,n_blind_q4\n";

    std::ofstream fneb;
    std::ofstream* fneb_ptr = nullptr;
    if (neb_conv_budget > 0) {
        fneb.open(out_prefix + "_neb_conv.csv");
        fneb << "glass_id,dw_id,N,Tf,Nb,single_barrier,V_b,L_path,d_AB,c_r12_rAB,E_qs_Ar_chord,E_qs_Ar_harm,max_f_neb\n";
        fneb_ptr = &fneb;
    }

    // Equilibrate continuous Swap-MC chain (burn-in once, then sample every n_sep sweeps!)
    System sys; sys.init(N, seed);
    double ad = 0, as = 0;
    auto tb = Clock::now();
    sys.run_swap_mc(0.30, 800, seed + 1, ad, as);
    sys.run_swap_mc(Tf, n_burn, seed + 2, ad, as);
    double t_burn = std::chrono::duration<double>(Clock::now() - tb).count();
    std::cout << "BATCH_START N=" << N << " Tf=" << Tf << " n_glasses=" << n_glasses
              << " burn=" << n_burn << " (" << std::fixed << std::setprecision(1) << t_burn
              << "s) acc_d=" << std::setprecision(3) << ad << " acc_s=" << as << "\n" << std::flush;

    std::vector<double> prev_pos = sys.pos;
    for (int g = 0; g < n_glasses; ++g) {
        double t_sw = 0.0, Fs_prev = 0.0;
        if (g > 0) {
            auto ts = Clock::now();
            sys.run_swap_mc(Tf, n_sep, seed + 100 + g, ad, as);
            Fs_prev = sys.compute_Fs(prev_pos, 7.0);
            int extra = 0;
            while (std::abs(Fs_prev) > 0.12 && extra < 5) {
                ++extra;
                sys.run_swap_mc(Tf, std::max(1000, n_sep / 2), seed + 500 + 17 * g + extra, ad, as);
                Fs_prev = sys.compute_Fs(prev_pos, 7.0);
            }
            t_sw = std::chrono::duration<double>(Clock::now() - ts).count();
            prev_pos = sys.pos;
        }
        analyze_single_glass(sys, Tf, g, seed + 10000ULL * (g + 1),
                             n_replicas, n_cycles, T_exp, Nb_neb, K_seeds,
                             fa, fd, fneb_ptr, neb_conv_budget, Fs_prev, t_sw);
        fa.flush(); fd.flush(); if (fneb_ptr) fneb_ptr->flush();
    }
    return 0;
}

int run_blind_select_job(int N, double Tf, int n_glasses, uint64_t seed, int n_burn, int n_sep,
                         int n_replicas, int n_cycles, double T_exp, int Nb_neb, int K_seeds,
                         const std::string& out_csv) {
    using Clock = std::chrono::steady_clock;
    std::ofstream fa, fd;
    std::ofstream fsel(out_csv);
    fsel << "glass_id,dw_id,N,Tf,a1,a1_fine,a1_eq_fine,E_A,E_B,V_b,d_AB,E_qs_Ar_chord,a1_smin_rel,a1_smin_rank,"
         << "c_lin_softest,c_lin_softest_qlm,c_single_seed_c3,c_loc_top1,c_bc3_top1_seed,"
         << "c_bc3_minV3,c_bc3_minS3,c_bc3_minkap,c_bq4_minkap,"
         << "c_loc_cage_a1,c_blind_c3_at_a1,c_blind_q4_at_a1,c_loc_cage_a1_fine,c_blind_c3_at_a1_fine,"
         << "ov_loc_c3_a1,w_a1_in_loc_a1,w_a1_in_c3_a1,c3_a1_main_is_a1,"
         << "ov_loc_q4_a1,w_a1_in_q4_a1,q4_a1_main_is_a1,a1c3_kappa,a1c3_V3,a1c3_Swkb3,a1c3_neff\n";

    System sys; sys.init(N, seed);
    double ad = 0, as = 0;
    auto tb = Clock::now();
    sys.run_swap_mc(0.30, 800, seed + 1, ad, as);
    sys.run_swap_mc(Tf, n_burn, seed + 2, ad, as);
    double t_burn = std::chrono::duration<double>(Clock::now() - tb).count();
    std::cout << "BLIND_SELECT_START N=" << N << " Tf=" << Tf << " n_glasses=" << n_glasses
              << " burn=" << n_burn << " (" << std::fixed << std::setprecision(1) << t_burn << "s)\n" << std::flush;

    std::vector<double> prev_pos = sys.pos;
    int zero_budget = 0;
    for (int g = 0; g < n_glasses; ++g) {
        double t_sw = 0.0, Fs_prev = 0.0;
        if (g > 0) {
            auto ts = Clock::now();
            sys.run_swap_mc(Tf, n_sep, seed + 100 + g, ad, as);
            Fs_prev = sys.compute_Fs(prev_pos, 7.0);
            int extra = 0;
            while (std::abs(Fs_prev) > 0.12 && extra < 5) {
                ++extra;
                sys.run_swap_mc(Tf, std::max(1000, n_sep / 2), seed + 500 + 17 * g + extra, ad, as);
                Fs_prev = sys.compute_Fs(prev_pos, 7.0);
            }
            t_sw = std::chrono::duration<double>(Clock::now() - ts).count();
            prev_pos = sys.pos;
        }
        analyze_single_glass(sys, Tf, g, seed + 10000ULL * (g + 1),
                             n_replicas, n_cycles, T_exp, Nb_neb, K_seeds,
                             fa, fd, nullptr, zero_budget, Fs_prev, t_sw, &fsel, true);
        fsel.flush();
    }
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " test | batch N Tf n_glasses seed n_burn n_sep n_rep n_cyc T_exp Nb K_seeds out_prefix neb_conv_budget | blind_select N Tf n_glasses seed n_burn n_sep n_rep n_cyc T_exp Nb K_seeds out_csv\n";
        return 1;
    }
    std::string mode = argv[1];
    if (mode == "test") return run_unit_tests();
    if (mode == "batch" && argc >= 15) {
        return run_batch_job(
            std::stoi(argv[2]), std::stod(argv[3]), std::stoi(argv[4]), std::stoull(argv[5]),
            std::stoi(argv[6]), std::stoi(argv[7]), std::stoi(argv[8]), std::stoi(argv[9]),
            std::stod(argv[10]), std::stoi(argv[11]), std::stoi(argv[12]), argv[13], std::stoi(argv[14]));
    }
    if (mode == "blind_select" && argc >= 14) {
        return run_blind_select_job(
            std::stoi(argv[2]), std::stod(argv[3]), std::stoi(argv[4]), std::stoull(argv[5]),
            std::stoi(argv[6]), std::stoi(argv[7]), std::stoi(argv[8]), std::stoi(argv[9]),
            std::stod(argv[10]), std::stoi(argv[11]), std::stoi(argv[12]), argv[13]);
    }
    std::cerr << "Invalid args.\n";
    return 1;
}
