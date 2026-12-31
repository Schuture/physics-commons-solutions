// PC-011566: Scaled-up 3D swap-prepared glass TLS explorer (C++17)
// Exact same 3 matched-polydispersity 3D interaction laws as tls_explorer.cpp:
//   model=0: IPL12  u(x) = x^-12 + c0 + c2*x^2 + c4*x^4,  x_c = 1.25, rho = 0.58
//   model=1: IPL6   u(x) = x^-6  + c0 + c2*x^2 + c4*x^4,  x_c = 1.25, rho = 0.58
//   model=2: TLJ    u(x) = 4*(x^-12 - x^-6) + c0 + c2*x^2 + c4*x^4, x_c = 1.75, rho = 0.58
//
// Improvements over pilot tls_explorer.cpp (preserving exact physics, verified by --test):
//   1. Exact per-particle Verlet neighbor list during swap MC (verified < 1e-12 vs exact sum).
//   2. Separate quench workspace so MD snapshot quenches do not invalidate the MD Verlet list.
//   3. Multi-temperature Langevin exploration ladder (T1, T2, T3) per configuration to resolve
//      low-barrier tunneling double wells without stepping over them.
//   4. Compact exact double-precision config binary (.cbin: pos, sig, L, U, P, grms) and
//      optional saving of normalized hop displacement vectors for low-dE paths (for QLM overlap).
//   5. Optional high-dE NEB filter (dE_neb_cut, with full unfiltered NEB on first n_full_neb cfgs).
//
// Compile: g++ -O3 -std=c++17 -fopenmp -ffp-contract=off tls_explorer_scaled.cpp -o tls_explorer_scaled
// Usage:
//   ./tls_explorer_scaled --test
//   ./tls_explorer_scaled <model> <N> <Tp> <n_cfg> <sw_eq> <T1> <T2> <T3> <steps_per_rep>
//                         <quench_every> <out_dir> <seed> <dE_neb_cut> <n_full_neb> <dE_vec_cut>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr double SIG_MIN = 1.0;
static constexpr double SIG_MAX = 2.22;
static constexpr double EPS_NA = 0.2;

struct Potential {
    int model;
    double xc, xc2;
    double c0, c2, c4;

    void init(int m) {
        model = m;
        if (m == 0) {
            xc = 1.25;
            c4 = -21.0 * std::pow(xc, -16.0);
            c2 = 48.0 * std::pow(xc, -14.0);
            c0 = -28.0 * std::pow(xc, -12.0);
        } else if (m == 1) {
            xc = 1.25;
            c4 = -6.0 * std::pow(xc, -10.0);
            c2 = 15.0 * std::pow(xc, -8.0);
            c0 = -10.0 * std::pow(xc, -6.0);
        } else {
            xc = 1.75;
            double inv2 = 1.0 / (xc * xc);
            double inv6 = inv2 * inv2 * inv2;
            double inv12 = inv6 * inv6;
            double inv8 = inv6 * inv2;
            double inv14 = inv12 * inv2;
            double f0 = 4.0 * (inv12 - inv6);
            double d1ox = 4.0 * (-12.0 * inv14 + 6.0 * inv8);
            double d2 = 4.0 * (156.0 * inv14 - 42.0 * inv8);
            c4 = (d1ox - d2) / (8.0 * xc * xc);
            c2 = (-d1ox - 4.0 * c4 * xc * xc) * 0.5;
            c0 = -f0 - c2 * xc * xc - c4 * xc * xc * xc * xc;
        }
        xc2 = xc * xc;
    }

    inline double u(double x2) const {
        double inv2 = 1.0 / x2;
        double inv6 = inv2 * inv2 * inv2;
        if (model == 0) return inv6 * inv6 + c0 + x2 * (c2 + c4 * x2);
        if (model == 1) return inv6 + c0 + x2 * (c2 + c4 * x2);
        return 4.0 * (inv6 * inv6 - inv6) + c0 + x2 * (c2 + c4 * x2);
    }

    inline void u_d1_d2(double x2, double &val, double &d1ox, double &d2) const {
        double inv2 = 1.0 / x2;
        double inv6 = inv2 * inv2 * inv2;
        double inv8 = inv6 * inv2;
        if (model == 0) {
            double inv12 = inv6 * inv6;
            double inv14 = inv12 * inv2;
            val = inv12 + c0 + x2 * (c2 + c4 * x2);
            d1ox = -12.0 * inv14 + 2.0 * c2 + 4.0 * c4 * x2;
            d2 = 156.0 * inv14 + 2.0 * c2 + 12.0 * c4 * x2;
        } else if (model == 1) {
            val = inv6 + c0 + x2 * (c2 + c4 * x2);
            d1ox = -6.0 * inv8 + 2.0 * c2 + 4.0 * c4 * x2;
            d2 = 42.0 * inv8 + 2.0 * c2 + 12.0 * c4 * x2;
        } else {
            double inv12 = inv6 * inv6;
            double inv14 = inv12 * inv2;
            val = 4.0 * (inv12 - inv6) + c0 + x2 * (c2 + c4 * x2);
            d1ox = 4.0 * (-12.0 * inv14 + 6.0 * inv8) + 2.0 * c2 + 4.0 * c4 * x2;
            d2 = 4.0 * (156.0 * inv14 - 42.0 * inv8) + 2.0 * c2 + 12.0 * c4 * x2;
        }
    }
};

inline double sigma_ij(double si, double sj) {
    return 0.5 * (si + sj) * (1.0 - EPS_NA * std::abs(si - sj));
}

struct Vec3 { double x, y, z; };

struct Glass3D {
    int N;
    double L, halfL, rho;
    Potential pot;
    std::vector<Vec3> pos;
    std::vector<double> sig;

    inline double wrap(double x) const {
        x -= L * std::floor(x / L);
        if (x >= L) x -= L;
        if (x < 0.0) x += L;
        return x;
    }
    inline double mic(double d) const {
        if (d > halfL) d -= L;
        else if (d < -halfL) d += L;
        return d;
    }

    // Force/MD Verlet list (half list: j > i)
    bool vlist_valid = false;
    double skin_half2 = 0.0;
    std::vector<Vec3> vlist_ref;
    std::vector<int> vl_head, vl_j;
    std::vector<double> vl_inv_s2;

    // MC Verlet list (full symmetric list: all j != i within rc_max + mc_skin)
    // Because rc_max = xc * SIG_MAX bounds ALL possible diameter swaps,
    // diameter swaps never invalidate the MC neighbor list!
    bool mcl_valid = false;
    double mc_skin = 0.70;
    double mc_skin_half2 = 0.0;
    double mc_rcut2 = 0.0;
    std::vector<Vec3> mc_ref;
    std::vector<int> mcl_head, mcl_j;

    void init_lists() {
        vlist_valid = false;
        double skin = 0.40;
        skin_half2 = (0.5 * skin) * (0.5 * skin);
        vlist_ref.resize(N);
        vl_head.assign(N + 1, 0);
        vl_j.clear();
        vl_inv_s2.clear();

        mcl_valid = false;
        // For TLJ (xc=1.75), xc*SIG_MAX = 3.885, L/2 = 4.758 at N=500, rho=0.58.
        // Keep mc_rcut <= halfL - 0.05 if needed, or exact full list if mc_rcut >= halfL.
        double rmax_swap = pot.xc * SIG_MAX;
        mc_skin = (pot.model == 2) ? 0.55 : 0.70;
        mc_skin_half2 = (0.5 * mc_skin) * (0.5 * mc_skin);
        double mc_rcut = rmax_swap + mc_skin;
        mc_rcut2 = mc_rcut * mc_rcut;
        mc_ref.resize(N);
        mcl_head.assign(N + 1, 0);
        mcl_j.clear();
    }

    void build_mc_list() {
        std::vector<std::vector<int>> adj(N);
        for (int i = 0; i < N; ++i) adj[i].reserve(96);
        for (int i = 0; i < N; ++i) {
            double pix = pos[i].x, piy = pos[i].y, piz = pos[i].z;
            for (int j = i + 1; j < N; ++j) {
                double rx = mic(pix - pos[j].x);
                double ry = mic(piy - pos[j].y);
                double rz = mic(piz - pos[j].z);
                if (rx * rx + ry * ry + rz * rz < mc_rcut2) {
                    adj[i].push_back(j);
                    adj[j].push_back(i);
                }
            }
        }
        mcl_j.clear();
        mcl_head.assign(N + 1, 0);
        for (int i = 0; i < N; ++i) {
            mcl_head[i] = (int)mcl_j.size();
            mcl_j.insert(mcl_j.end(), adj[i].begin(), adj[i].end());
        }
        mcl_head[N] = (int)mcl_j.size();
        mc_ref = pos;
        mcl_valid = true;
    }

    inline bool mc_moved_too_far(int i, const Vec3 &ri) const {
        double dx = mic(ri.x - mc_ref[i].x);
        double dy = mic(ri.y - mc_ref[i].y);
        double dz = mic(ri.z - mc_ref[i].z);
        return (dx * dx + dy * dy + dz * dz) >= mc_skin_half2;
    }

    double particle_energy_exact(int i, const Vec3 &ri, double si) const {
        double e = 0.0;
        const double xc2 = pot.xc2;
        for (int j = 0; j < N; ++j) {
            if (j == i) continue;
            double sij = sigma_ij(si, sig[j]);
            double rx = mic(ri.x - pos[j].x);
            double ry = mic(ri.y - pos[j].y);
            double rz = mic(ri.z - pos[j].z);
            double x2 = (rx * rx + ry * ry + rz * rz) / (sij * sij);
            if (x2 < xc2) {
                if (x2 < 1e-6) return 1e30;
                e += pot.u(x2);
            }
        }
        return e;
    }

    inline double particle_energy_mc(int i, const Vec3 &ri, double si) const {
        double e = 0.0;
        const double xc2 = pot.xc2;
        const int beg = mcl_head[i], end = mcl_head[i + 1];
        for (int idx = beg; idx < end; ++idx) {
            int j = mcl_j[idx];
            double rx = mic(ri.x - pos[j].x);
            double ry = mic(ri.y - pos[j].y);
            double rz = mic(ri.z - pos[j].z);
            double r2 = rx * rx + ry * ry + rz * rz;
            double sij = sigma_ij(si, sig[j]);
            double x2 = r2 / (sij * sij);
            if (x2 < xc2) {
                if (x2 < 1e-6) return 1e30;
                e += pot.u(x2);
            }
        }
        return e;
    }

    void build_verlet(const std::vector<Vec3> &p) {
        vl_j.clear();
        vl_inv_s2.clear();
        vl_head.assign(N + 1, 0);
        for (int i = 0; i < N; ++i) {
            vl_head[i] = (int)vl_j.size();
            double si = sig[i];
            double pix = p[i].x, piy = p[i].y, piz = p[i].z;
            for (int j = i + 1; j < N; ++j) {
                double rx = mic(pix - p[j].x);
                double ry = mic(piy - p[j].y);
                double rz = mic(piz - p[j].z);
                double r2 = rx * rx + ry * ry + rz * rz;
                double sij = sigma_ij(si, sig[j]);
                double rc_s = pot.xc * sij + 0.40;
                if (r2 < rc_s * rc_s) {
                    vl_j.push_back(j);
                    vl_inv_s2.push_back(1.0 / (sij * sij));
                }
            }
        }
        vl_head[N] = (int)vl_j.size();
        vlist_ref = p;
        vlist_valid = true;
    }

    inline bool need_verlet(const std::vector<Vec3> &p) const {
        if (!vlist_valid) return true;
        for (int i = 0; i < N; ++i) {
            double dx = mic(p[i].x - vlist_ref[i].x);
            double dy = mic(p[i].y - vlist_ref[i].y);
            double dz = mic(p[i].z - vlist_ref[i].z);
            if (dx * dx + dy * dy + dz * dz > skin_half2) return true;
        }
        return false;
    }

    void init_random(int N_in, double rho_in, int model, std::mt19937_64 &rng) {
        N = N_in; rho = rho_in;
        pot.init(model);
        L = std::pow((double)N / rho, 1.0 / 3.0);
        halfL = 0.5 * L;
        pos.resize(N); sig.resize(N);
        std::uniform_real_distribution<double> U(0.0, 1.0);
        double a = 1.0 / (SIG_MIN * SIG_MIN), b = 1.0 / (SIG_MAX * SIG_MAX);
        for (int i = 0; i < N; ++i) {
            sig[i] = 1.0 / std::sqrt(a - U(rng) * (a - b));
            pos[i] = {L * U(rng), L * U(rng), L * U(rng)};
        }
        init_lists();
        build_mc_list();
    }

    double compute_ef(const std::vector<Vec3> &p, std::vector<Vec3> &f, double &pressure) {
        if (need_verlet(p)) build_verlet(p);
        for (int i = 0; i < N; ++i) f[i] = {0.0, 0.0, 0.0};
        double U = 0.0, vir = 0.0;
        const double xc2 = pot.xc2;
        for (int i = 0; i < N; ++i) {
            double pix = p[i].x, piy = p[i].y, piz = p[i].z;
            double fix = 0.0, fiy = 0.0, fiz = 0.0;
            int beg = vl_head[i], end = vl_head[i + 1];
            for (int idx = beg; idx < end; ++idx) {
                int j = vl_j[idx];
                double rx = mic(pix - p[j].x);
                double ry = mic(piy - p[j].y);
                double rz = mic(piz - p[j].z);
                double r2 = rx * rx + ry * ry + rz * rz;
                double inv_s2 = vl_inv_s2[idx];
                double x2 = r2 * inv_s2;
                if (x2 < xc2) {
                    double val, d1ox, d2;
                    pot.u_d1_d2(x2, val, d1ox, d2);
                    U += val;
                    double fc = -d1ox * inv_s2;
                    double fx = fc * rx, fy = fc * ry, fz = fc * rz;
                    fix += fx; fiy += fy; fiz += fz;
                    f[j].x -= fx; f[j].y -= fy; f[j].z -= fz;
                    vir += fc * r2;
                }
            }
            f[i].x += fix; f[i].y += fiy; f[i].z += fiz;
        }
        pressure = vir / (3.0 * L * L * L);
        return U;
    }

    double compute_ef_exact(const std::vector<Vec3> &p, std::vector<Vec3> &f, double &pressure) const {
        for (int i = 0; i < N; ++i) f[i] = {0.0, 0.0, 0.0};
        double U = 0.0, vir = 0.0;
        const double xc2 = pot.xc2;
        for (int i = 0; i < N; ++i) {
            double si = sig[i];
            for (int j = i + 1; j < N; ++j) {
                double sij = sigma_ij(si, sig[j]);
                double inv_s2 = 1.0 / (sij * sij);
                double rx = mic(p[i].x - p[j].x);
                double ry = mic(p[i].y - p[j].y);
                double rz = mic(p[i].z - p[j].z);
                double r2 = rx * rx + ry * ry + rz * rz;
                double x2 = r2 * inv_s2;
                if (x2 < xc2) {
                    double val, d1ox, d2;
                    pot.u_d1_d2(x2, val, d1ox, d2);
                    U += val;
                    double fc = -d1ox * inv_s2;
                    f[i].x += fc * rx; f[i].y += fc * ry; f[i].z += fc * rz;
                    f[j].x -= fc * rx; f[j].y -= fc * ry; f[j].z -= fc * rz;
                    vir += fc * r2;
                }
            }
        }
        pressure = vir / (3.0 * L * L * L);
        return U;
    }

    double total_energy(const std::vector<Vec3> &p) const {
        std::vector<Vec3> f(N); double P = 0;
        return compute_ef_exact(p, f, P);
    }

    void soft_relax(std::mt19937_64 &rng) {
        if (!mcl_valid) build_mc_list();
        std::uniform_real_distribution<double> U01(0.0, 1.0), Ud(-0.08, 0.08);
        std::uniform_int_distribution<int> Ui(0, N - 1);
        for (int s = 0; s < 300 * N; ++s) {
            int i = Ui(rng);
            Vec3 ro = pos[i], rn{wrap(ro.x + Ud(rng)), wrap(ro.y + Ud(rng)), wrap(ro.z + Ud(rng))};
            bool need_reb = mc_moved_too_far(i, rn);
            double eo = particle_energy_mc(i, ro, sig[i]);
            double en = need_reb ? particle_energy_exact(i, rn, sig[i]) : particle_energy_mc(i, rn, sig[i]);
            if (en <= eo || U01(rng) < std::exp(-(en - eo) / 5.0)) {
                pos[i] = rn;
                if (need_reb) build_mc_list();
            }
        }
    }

    void swap_mc(int n_sweeps, double Tp, std::mt19937_64 &rng, double &acc_tr, double &acc_sw) {
        if (!mcl_valid) build_mc_list();
        double beta = 1.0 / Tp;
        double step = 0.14;
        std::uniform_real_distribution<double> U01(0.0, 1.0);
        std::uniform_int_distribution<int> Ui(0, N - 1);
        long long nt = 0, at = 0, ns = 0, as = 0;
        for (int sw = 0; sw < n_sweeps; ++sw) {
            for (int k = 0; k < N; ++k) {
                if (U01(rng) < 0.20) {
                    int i = Ui(rng), j = Ui(rng);
                    if (i == j) continue;
                    if (std::abs(sig[i] - sig[j]) > 0.35) { ns++; continue; }
                    double eo = particle_energy_mc(i, pos[i], sig[i]) + particle_energy_mc(j, pos[j], sig[j]);
                    std::swap(sig[i], sig[j]);
                    double en = particle_energy_mc(i, pos[i], sig[i]) + particle_energy_mc(j, pos[j], sig[j]);
                    double de = en - eo; ns++;
                    if (de <= 0.0 || (de * beta < 60.0 && U01(rng) < std::exp(-beta * de))) {
                        as++;
                    } else {
                        std::swap(sig[i], sig[j]);
                    }
                } else {
                    int i = Ui(rng);
                    Vec3 ro = pos[i];
                    Vec3 rn{wrap(ro.x + step * (2 * U01(rng) - 1)),
                            wrap(ro.y + step * (2 * U01(rng) - 1)),
                            wrap(ro.z + step * (2 * U01(rng) - 1))};
                    bool need_reb = mc_moved_too_far(i, rn);
                    double eo = particle_energy_mc(i, ro, sig[i]);
                    double en = need_reb ? particle_energy_exact(i, rn, sig[i]) : particle_energy_mc(i, rn, sig[i]);
                    double de = en - eo; nt++;
                    if (de <= 0.0 || (de * beta < 60.0 && U01(rng) < std::exp(-beta * de))) {
                        pos[i] = rn; at++;
                        if (need_reb) build_mc_list();
                    }
                }
            }
            if (sw < n_sweeps / 2 && (sw + 1) % 25 == 0 && nt > 0) {
                double r = (double)at / nt;
                if (r > 0.50) step = std::min(0.45, step * 1.12);
                else if (r < 0.35) step = std::max(0.01, step * 0.89);
                nt = at = 0;
            }
        }
        acc_tr = nt > 0 ? (double)at / nt : 0.0;
        acc_sw = ns > 0 ? (double)as / ns : 0.0;
    }

    double quench_fire(std::vector<Vec3> &p, double gtol, int max_steps, double &grms_out, double &P_out) {
        std::vector<Vec3> v(N, {0, 0, 0}), f(N);
        double U = compute_ef(p, f, P_out);
        double dt = 0.008, alpha = 0.1; int np = 0;
        double inv_s = 1.0 / std::sqrt(3.0 * N);
        for (int it = 1; it <= max_steps; ++it) {
            double f2 = 0, v2 = 0, P = 0;
            for (int i = 0; i < N; ++i) {
                f2 += f[i].x * f[i].x + f[i].y * f[i].y + f[i].z * f[i].z;
                v2 += v[i].x * v[i].x + v[i].y * v[i].y + v[i].z * v[i].z;
                P += f[i].x * v[i].x + f[i].y * v[i].y + f[i].z * v[i].z;
            }
            grms_out = std::sqrt(f2) * inv_s;
            if (grms_out < gtol) return U;
            double sc = f2 > 1e-300 ? alpha * std::sqrt(v2 / f2) : 0.0;
            for (int i = 0; i < N; ++i) {
                v[i].x = (1 - alpha) * v[i].x + sc * f[i].x;
                v[i].y = (1 - alpha) * v[i].y + sc * f[i].y;
                v[i].z = (1 - alpha) * v[i].z + sc * f[i].z;
            }
            if (P > 0) { np++; if (np > 5) { dt = std::min(dt * 1.1, 0.08); alpha *= 0.99; } }
            else { np = 0; dt = std::max(dt * 0.5, 1e-5); alpha = 0.1; std::fill(v.begin(), v.end(), Vec3{0, 0, 0}); }
            double md = 0;
            for (int i = 0; i < N; ++i) {
                v[i].x += dt * f[i].x; v[i].y += dt * f[i].y; v[i].z += dt * f[i].z;
                md = std::max({md, std::abs(dt * v[i].x), std::abs(dt * v[i].y), std::abs(dt * v[i].z)});
            }
            double cl = md > 0.08 ? 0.08 / md : 1.0;
            for (int i = 0; i < N; ++i) {
                p[i].x = wrap(p[i].x + cl * dt * v[i].x);
                p[i].y = wrap(p[i].y + cl * dt * v[i].y);
                p[i].z = wrap(p[i].z + cl * dt * v[i].z);
            }
            U = compute_ef(p, f, P_out);
        }
        return U;
    }

    void pair_metrics(const std::vector<Vec3> &a, const std::vector<Vec3> &b,
                      double &dist, double &pr_hop, double &dmax, int &m1, int &m2,
                      std::vector<double> *unit_disp = nullptr) const {
        std::vector<Vec3> d(N);
        double cx = 0, cy = 0, cz = 0;
        for (int i = 0; i < N; ++i) {
            d[i] = {mic(b[i].x - a[i].x), mic(b[i].y - a[i].y), mic(b[i].z - a[i].z)};
            cx += d[i].x; cy += d[i].y; cz += d[i].z;
        }
        cx /= N; cy /= N; cz /= N;
        double s2 = 0, s4 = 0;
        dmax = 0; double d2max = 0; m1 = 0; m2 = 1;
        for (int i = 0; i < N; ++i) {
            double dx = d[i].x - cx, dy = d[i].y - cy, dz = d[i].z - cz;
            double q = dx * dx + dy * dy + dz * dz;
            s2 += q; s4 += q * q;
            double r = std::sqrt(q);
            if (r > dmax) { d2max = dmax; m2 = m1; dmax = r; m1 = i; }
            else if (r > d2max) { d2max = r; m2 = i; }
        }
        dist = std::sqrt(s2);
        pr_hop = (s4 > 1e-300) ? (s2 * s2) / (N * s4) : 0.0;
        if (unit_disp && dist > 1e-12) {
            unit_disp->resize(3 * N);
            double inv = 1.0 / dist;
            for (int i = 0; i < N; ++i) {
                (*unit_disp)[3 * i]     = (d[i].x - cx) * inv;
                (*unit_disp)[3 * i + 1] = (d[i].y - cy) * inv;
                (*unit_disp)[3 * i + 2] = (d[i].z - cz) * inv;
            }
        }
    }

    struct NEBResult {
        bool ok;
        int n_min;
        double Ea, Eb, Vb, dE, s_max, fperp_max;
        std::vector<double> s_grid, V_prof, dV_prof;
    };

    NEBResult run_neb(const std::vector<Vec3> &a, const std::vector<Vec3> &b,
                      int n_img = 13, int max_it = 200, double k_spr = 10.0) {
        NEBResult res{};
        res.ok = false;
        res.n_min = 0;
        std::vector<Vec3> disp(N);
        double cx = 0, cy = 0, cz = 0;
        for (int i = 0; i < N; ++i) {
            disp[i] = {mic(b[i].x - a[i].x), mic(b[i].y - a[i].y), mic(b[i].z - a[i].z)};
            cx += disp[i].x; cy += disp[i].y; cz += disp[i].z;
        }
        cx /= N; cy /= N; cz /= N;
        std::vector<std::vector<Vec3>> R(n_img, std::vector<Vec3>(N));
        for (int m = 0; m < n_img; ++m) {
            double t = (double)m / (n_img - 1);
            for (int i = 0; i < N; ++i) {
                R[m][i] = {wrap(a[i].x + t * (disp[i].x - cx)),
                           wrap(a[i].y + t * (disp[i].y - cy)),
                           wrap(a[i].z + t * (disp[i].z - cz))};
            }
        }
        std::vector<double> E(n_img, 0.0);
        std::vector<std::vector<Vec3>> F(n_img, std::vector<Vec3>(N));
        std::vector<std::vector<Vec3>> Ftot(n_img, std::vector<Vec3>(N));
        std::vector<std::vector<Vec3>> Vel(n_img, std::vector<Vec3>(N, {0, 0, 0}));
        std::vector<Vec3> tau(N), dp(N), dm(N);
        std::vector<double> fdot(n_img, 0.0);
        double P = 0;
        std::vector<Glass3D> images(n_img, *this);
        for (int m = 0; m < n_img; ++m) images[m].vlist_valid = false;
        auto eval_image = [&](int m) { return images[m].compute_ef(R[m], F[m], P); };
        for (int m = 0; m < n_img; ++m) E[m] = eval_image(m);

        double dt = 0.008, alpha = 0.1; int np = 0;
        double fperp_max = 1e9;
        for (int it = 1; it <= max_it; ++it) {
            int i_max = 1;
            for (int m = 2; m < n_img - 1; ++m) if (E[m] > E[i_max]) i_max = m;
            fperp_max = 0.0;
            double f2 = 0, v2 = 0, Pdot = 0;
            for (int m = 1; m < n_img - 1; ++m) {
                double lp = 0, lm = 0;
                for (int i = 0; i < N; ++i) {
                    dp[i] = {mic(R[m + 1][i].x - R[m][i].x), mic(R[m + 1][i].y - R[m][i].y), mic(R[m + 1][i].z - R[m][i].z)};
                    dm[i] = {mic(R[m][i].x - R[m - 1][i].x), mic(R[m][i].y - R[m - 1][i].y), mic(R[m][i].z - R[m - 1][i].z)};
                    lp += dp[i].x * dp[i].x + dp[i].y * dp[i].y + dp[i].z * dp[i].z;
                    lm += dm[i].x * dm[i].x + dm[i].y * dm[i].y + dm[i].z * dm[i].z;
                }
                lp = std::sqrt(lp); lm = std::sqrt(lm);
                double Ep = E[m + 1], Em = E[m - 1], Em0 = E[m];
                if (Ep > Em0 && Em0 > Em) tau = dp;
                else if (Ep < Em0 && Em0 < Em) tau = dm;
                else {
                    double dEmax = std::max(std::abs(Ep - Em0), std::abs(Em - Em0));
                    double dEmin = std::min(std::abs(Ep - Em0), std::abs(Em - Em0));
                    double wp = (Ep > Em) ? dEmax : dEmin;
                    double wm = (Ep > Em) ? dEmin : dEmax;
                    for (int i = 0; i < N; ++i)
                        tau[i] = {wp * dp[i].x + wm * dm[i].x, wp * dp[i].y + wm * dm[i].y, wp * dp[i].z + wm * dm[i].z};
                }
                double tn2 = 0;
                for (int i = 0; i < N; ++i) tn2 += tau[i].x * tau[i].x + tau[i].y * tau[i].y + tau[i].z * tau[i].z;
                double inv_tn = tn2 > 1e-30 ? 1.0 / std::sqrt(tn2) : 0.0;
                double f_dot_t = 0;
                for (int i = 0; i < N; ++i) {
                    tau[i].x *= inv_tn; tau[i].y *= inv_tn; tau[i].z *= inv_tn;
                    f_dot_t += F[m][i].x * tau[i].x + F[m][i].y * tau[i].y + F[m][i].z * tau[i].z;
                }
                fdot[m] = f_dot_t;
                double fp2 = 0;
                bool climb = (it > 45 && m == i_max && E[m] < 1e4);
                double fspr = k_spr * (lp - lm);
                for (int i = 0; i < N; ++i) {
                    double px = F[m][i].x - f_dot_t * tau[i].x;
                    double py = F[m][i].y - f_dot_t * tau[i].y;
                    double pz = F[m][i].z - f_dot_t * tau[i].z;
                    fp2 += px * px + py * py + pz * pz;
                    if (climb) Ftot[m][i] = {px - f_dot_t * tau[i].x, py - f_dot_t * tau[i].y, pz - f_dot_t * tau[i].z};
                    else Ftot[m][i] = {px + fspr * tau[i].x, py + fspr * tau[i].y, pz + fspr * tau[i].z};
                    if (it <= 40) {
                        double fn = std::sqrt(Ftot[m][i].x * Ftot[m][i].x + Ftot[m][i].y * Ftot[m][i].y + Ftot[m][i].z * Ftot[m][i].z);
                        if (fn > 80.0) {
                            double scf = 80.0 / fn;
                            Ftot[m][i].x *= scf; Ftot[m][i].y *= scf; Ftot[m][i].z *= scf;
                        }
                    }
                }
                fperp_max = std::max(fperp_max, std::sqrt(fp2 / (3.0 * N)));
                for (int i = 0; i < N; ++i) {
                    f2 += Ftot[m][i].x * Ftot[m][i].x + Ftot[m][i].y * Ftot[m][i].y + Ftot[m][i].z * Ftot[m][i].z;
                    v2 += Vel[m][i].x * Vel[m][i].x + Vel[m][i].y * Vel[m][i].y + Vel[m][i].z * Vel[m][i].z;
                    Pdot += Ftot[m][i].x * Vel[m][i].x + Ftot[m][i].y * Vel[m][i].y + Ftot[m][i].z * Vel[m][i].z;
                }
            }
            if (fperp_max < 5e-4 && it > 65) break;
            double sc = f2 > 1e-300 ? alpha * std::sqrt(v2 / f2) : 0.0;
            for (int m = 1; m < n_img - 1; ++m)
                for (int i = 0; i < N; ++i) {
                    Vel[m][i].x = (1 - alpha) * Vel[m][i].x + sc * Ftot[m][i].x;
                    Vel[m][i].y = (1 - alpha) * Vel[m][i].y + sc * Ftot[m][i].y;
                    Vel[m][i].z = (1 - alpha) * Vel[m][i].z + sc * Ftot[m][i].z;
                }
            if (Pdot > 0) { np++; if (np > 5) { dt = std::min(dt * 1.1, 0.05); alpha *= 0.99; } }
            else { np = 0; dt = std::max(dt * 0.5, 1e-5); alpha = 0.1; for (int m = 1; m < n_img - 1; ++m) std::fill(Vel[m].begin(), Vel[m].end(), Vec3{0, 0, 0}); }
            double md = 0;
            for (int m = 1; m < n_img - 1; ++m)
                for (int i = 0; i < N; ++i) {
                    Vel[m][i].x += dt * Ftot[m][i].x;
                    Vel[m][i].y += dt * Ftot[m][i].y;
                    Vel[m][i].z += dt * Ftot[m][i].z;
                    md = std::max({md, std::abs(dt * Vel[m][i].x), std::abs(dt * Vel[m][i].y), std::abs(dt * Vel[m][i].z)});
                }
            double cl = md > 0.05 ? 0.05 / md : 1.0;
            for (int m = 1; m < n_img - 1; ++m) {
                for (int i = 0; i < N; ++i) {
                    R[m][i].x = wrap(R[m][i].x + cl * dt * Vel[m][i].x);
                    R[m][i].y = wrap(R[m][i].y + cl * dt * Vel[m][i].y);
                    R[m][i].z = wrap(R[m][i].z + cl * dt * Vel[m][i].z);
                }
                E[m] = eval_image(m);
            }
        }
        res.s_grid.assign(n_img, 0.0);
        res.V_prof.assign(n_img, 0.0);
        res.dV_prof.assign(n_img, 0.0);
        double Emin = std::min(E[0], E[n_img - 1]);
        double Emax = E[0];
        for (int m = 0; m < n_img; ++m) {
            res.V_prof[m] = E[m] - Emin;
            if (E[m] > Emax) Emax = E[m];
            if (m > 0) {
                double ds2 = 0;
                for (int i = 0; i < N; ++i) {
                    double dx = mic(R[m][i].x - R[m - 1][i].x);
                    double dy = mic(R[m][i].y - R[m - 1][i].y);
                    double dz = mic(R[m][i].z - R[m - 1][i].z);
                    ds2 += dx * dx + dy * dy + dz * dz;
                }
                res.s_grid[m] = res.s_grid[m - 1] + std::sqrt(ds2);
            }
            if (m > 0 && m < n_img - 1) res.dV_prof[m] = -fdot[m];
        }
        int n_min = 0;
        for (int m = 1; m < n_img - 1; ++m) {
            if (res.V_prof[m] + 1e-5 < res.V_prof[m - 1] && res.V_prof[m] + 1e-5 < res.V_prof[m + 1]) n_min++;
        }
        res.n_min = n_min;
        res.Ea = E[0]; res.Eb = E[n_img - 1];
        res.Vb = Emax - Emin;
        res.dE = std::abs(E[n_img - 1] - E[0]);
        res.s_max = res.s_grid[n_img - 1];
        res.fperp_max = fperp_max;
        res.ok = (std::isfinite(res.Vb) && res.Vb < 50.0 && fperp_max < 0.05 && Emax > std::max(E[0], E[n_img - 1]) + 1e-4);
        return res;
    }

    // Compact exact binary: int32 D, N, model; double L, U, P, grms; pos[3N]; sig[N].
    void save_compact_bin(const std::string &path, const std::vector<Vec3> &p, double U, double P, double grms) const {
        int32_t Di = 3, Ni = N, Mi = pot.model;
        std::ofstream out(path, std::ios::binary);
        out.write((char *)&Di, sizeof(int32_t));
        out.write((char *)&Ni, sizeof(int32_t));
        out.write((char *)&Mi, sizeof(int32_t));
        out.write((char *)&L, sizeof(double));
        out.write((char *)&U, sizeof(double));
        out.write((char *)&P, sizeof(double));
        out.write((char *)&grms, sizeof(double));
        std::vector<double> pflat(3 * N);
        for (int i = 0; i < N; ++i) {
            pflat[3 * i] = p[i].x; pflat[3 * i + 1] = p[i].y; pflat[3 * i + 2] = p[i].z;
        }
        out.write((char *)pflat.data(), sizeof(double) * 3 * N);
        out.write((char *)sig.data(), sizeof(double) * N);
    }
};

int main(int argc, char **argv) {
    if (argc >= 2 && std::string(argv[1]) == "--test") {
        for (int m = 0; m < 3; ++m) {
            std::mt19937_64 rng(777 + m);
            Glass3D g; g.init_random(500, 0.58, m, rng); g.soft_relax(rng);
            double eps = 1e-6;
            double x2m = (g.pot.xc - eps) * (g.pot.xc - eps);
            double v0, d1, d2; g.pot.u_d1_d2(x2m, v0, d1, d2);
            std::vector<Vec3> f(g.N), fex(g.N); double P = 0, Pex = 0;
            double Uvl = g.compute_ef(g.pos, f, P);
            double Uex = g.compute_ef_exact(g.pos, fex, Pex);
            double vl_err = std::abs(Uvl - Uex);
            for (int i = 0; i < g.N; ++i)
                vl_err = std::max({vl_err, std::abs(f[i].x - fex[i].x), std::abs(f[i].y - fex[i].y), std::abs(f[i].z - fex[i].z)});
            if (vl_err > 1e-11) { std::cerr << "VERLET MISMATCH " << vl_err << "\n"; return 3; }

            // Test MC neighbor list exactness on random displacements AND swaps
            g.build_mc_list();
            double mc_tr_err = 0.0, mc_sw_err = 0.0;
            std::uniform_int_distribution<int> Ui(0, g.N - 1);
            std::uniform_real_distribution<double> Ud(-0.15, 0.15);
            for (int t = 0; t < 300; ++t) {
                int i = Ui(rng);
                Vec3 rn{g.wrap(g.pos[i].x + Ud(rng)), g.wrap(g.pos[i].y + Ud(rng)), g.wrap(g.pos[i].z + Ud(rng))};
                double emc = g.mc_moved_too_far(i, rn) ? g.particle_energy_exact(i, rn, g.sig[i])
                                                       : g.particle_energy_mc(i, rn, g.sig[i]);
                double eex = g.particle_energy_exact(i, rn, g.sig[i]);
                if (emc < 1e20 && eex < 1e20) mc_tr_err = std::max(mc_tr_err, std::abs(emc - eex));
            }
            int sw_cnt = 0;
            for (int t = 0; t < 300; ++t) {
                int i = Ui(rng), j = Ui(rng);
                if (i == j || std::abs(g.sig[i] - g.sig[j]) > 0.35) continue;
                double E_before = g.total_energy(g.pos);
                double eo = g.particle_energy_mc(i, g.pos[i], g.sig[i]) + g.particle_energy_mc(j, g.pos[j], g.sig[j]);
                std::swap(g.sig[i], g.sig[j]);
                double en = g.particle_energy_mc(i, g.pos[i], g.sig[i]) + g.particle_energy_mc(j, g.pos[j], g.sig[j]);
                double E_after = g.total_energy(g.pos);
                mc_sw_err = std::max(mc_sw_err, std::abs((en - eo) - (E_after - E_before)));
                std::swap(g.sig[i], g.sig[j]);
                sw_cnt++;
            }
            double f_err = 0.0;
            for (int i = 0; i < 10; ++i) {
                double h = 1e-6;
                g.pos[i].x += h; double ep = g.total_energy(g.pos);
                g.pos[i].x -= 2 * h; double em = g.total_energy(g.pos);
                g.pos[i].x += h;
                f_err = std::max(f_err, std::abs(-(ep - em) / (2 * h) - f[i].x));
            }
            std::cout << "SELF_TEST_SCALED model=" << m << " vl_err=" << vl_err
                      << " mc_tr_err=" << mc_tr_err << " mc_sw_err=" << mc_sw_err
                      << " (" << sw_cnt << " swaps) f_err=" << f_err << "\n";
            if (std::abs(v0) > 1e-8 || f_err > 1e-5 || mc_tr_err > 1e-11 || mc_sw_err > 1e-10) return 2;
        }
        return 0;
    }

    if (argc < 16) {
        std::cerr << "Usage: tls_explorer_scaled <model> <N> <Tp> <n_cfg> <sw_eq> <T1> <T2> <T3> "
                  << "<steps_per_rep> <q_every> <out_dir> <seed> <dE_neb_cut> <n_full_neb> <dE_vec_cut>\n";
        return 1;
    }
    int model = std::stoi(argv[1]);
    int N = std::stoi(argv[2]);
    double Tp = std::stod(argv[3]);
    int n_cfg = std::stoi(argv[4]);
    int sw_eq = std::stoi(argv[5]);
    double T_ladder[3] = {std::stod(argv[6]), std::stod(argv[7]), std::stod(argv[8])};
    int steps_per_rep = std::stoi(argv[9]);
    int q_every = std::stoi(argv[10]);
    std::string out_dir = argv[11];
    uint64_t seed_base = std::stoull(argv[12]);
    double dE_neb_cut = std::stod(argv[13]);
    int n_full_neb = std::stoi(argv[14]);
    double dE_vec_cut = std::stod(argv[15]);
    const int neb_img = 13;
    const double rho = 0.58;

    const char *mnames[3] = {"IPL12", "IPL6", "TLJ"};
    std::vector<std::string> cfg_rows(n_cfg);
    std::vector<std::string> hop_rows(n_cfg);
    struct VecRec { int cfg; int path_local; std::vector<float> vec; };
    std::vector<std::vector<VecRec>> cfg_vecs(n_cfg);
    std::vector<double> cfg_eIS(n_cfg, 0.0), cfg_acc_sw(n_cfg, 0.0);

    int total_dw = 0, total_ok = 0, total_ok_1b = 0, total_rev = 0, total_hops = 0, total_skipped = 0;

    #pragma omp parallel for schedule(dynamic) reduction(+:total_dw,total_ok,total_ok_1b,total_rev,total_hops,total_skipped)
    for (int c = 0; c < n_cfg; ++c) {
        std::mt19937_64 rng(seed_base + 1000003ULL * (uint64_t)(c + 1));
        Glass3D g;
        g.init_random(N, rho, model, rng);
        g.soft_relax(rng);
        double atr = 0, asw = 0;
        // Brief high-T thermalization + full swap MC at Tp
        g.swap_mc(250, std::max(Tp * 1.6, 0.5), rng, atr, asw);
        g.swap_mc(sw_eq, Tp, rng, atr, asw);
        cfg_acc_sw[c] = asw;

        g.vlist_valid = false;
        double grms = 1.0, P0 = 0.0;
        double U0 = g.quench_fire(g.pos, 1e-11, 50000, grms, P0);
        cfg_eIS[c] = U0 / N;

        std::ostringstream bpath;
        bpath << out_dir << "/cfg_" << std::setw(4) << std::setfill('0') << c << ".cbin";
        g.save_compact_bin(bpath.str(), g.pos, U0, P0, grms);

        // Separate quench workspace so MD Verlet list stays intact
        Glass3D g_q = g;
        const double dt = 0.005, gam = 1.0;
        const double c1 = std::exp(-gam * dt);
        std::normal_distribution<double> N01(0.0, 1.0);
        const double local_dE_cut = (c < n_full_neb) ? 1e9 : dE_neb_cut;

        int n_hops = 0, n_dw = 0, n_ok = 0, n_ok_1b = 0, n_rev = 0, n_skip = 0;
        struct Rec {
            int rep, step, m1, m2;
            double T_rep, dist, prh, dmax, drift_ref, dE_ref;
            bool is_rev;
            Glass3D::NEBResult neb;
            std::vector<float> hop_vec;
        };
        std::vector<Rec> recs;
        struct KeySig { int m1, m2; double dE, dist; int rec_idx; };
        std::vector<KeySig> seen;
        std::ostringstream local_hops;

        for (int rep = 0; rep < 3; ++rep) {
            double T_exp = T_ladder[rep];
            if (T_exp <= 0.0) continue;
            double c2 = std::sqrt(T_exp * (1.0 - c1 * c1));
            double sv = std::sqrt(T_exp);
            std::vector<Vec3> p_md = g.pos;
            std::vector<Vec3> v_md(N), f_md(N);
            for (int i = 0; i < N; ++i) v_md[i] = {sv * N01(rng), sv * N01(rng), sv * N01(rng)};
            double Ptmp = 0;
            g.vlist_valid = false;
            g.compute_ef(p_md, f_md, Ptmp);

            std::vector<Vec3> prev_is = g.pos, prev2_is = g.pos;
            double prev_E = U0;
            bool has_prev2 = false;

            for (int step = 1; step <= steps_per_rep; ++step) {
                for (int i = 0; i < N; ++i) {
                    v_md[i].x += 0.5 * dt * f_md[i].x;
                    v_md[i].y += 0.5 * dt * f_md[i].y;
                    v_md[i].z += 0.5 * dt * f_md[i].z;
                    p_md[i].x = g.wrap(p_md[i].x + 0.5 * dt * v_md[i].x);
                    p_md[i].y = g.wrap(p_md[i].y + 0.5 * dt * v_md[i].y);
                    p_md[i].z = g.wrap(p_md[i].z + 0.5 * dt * v_md[i].z);
                    v_md[i].x = c1 * v_md[i].x + c2 * N01(rng);
                    v_md[i].y = c1 * v_md[i].y + c2 * N01(rng);
                    v_md[i].z = c1 * v_md[i].z + c2 * N01(rng);
                    p_md[i].x = g.wrap(p_md[i].x + 0.5 * dt * v_md[i].x);
                    p_md[i].y = g.wrap(p_md[i].y + 0.5 * dt * v_md[i].y);
                    p_md[i].z = g.wrap(p_md[i].z + 0.5 * dt * v_md[i].z);
                }
                g.compute_ef(p_md, f_md, Ptmp);
                for (int i = 0; i < N; ++i) {
                    v_md[i].x += 0.5 * dt * f_md[i].x;
                    v_md[i].y += 0.5 * dt * f_md[i].y;
                    v_md[i].z += 0.5 * dt * f_md[i].z;
                }
                if (step % q_every == 0) {
                    std::vector<Vec3> cur_is = p_md;
                    double gc = 1.0, Pc = 0.0;
                    double Ec = g_q.quench_fire(cur_is, 1e-6, 3000, gc, Pc);
                    double dist = 0, prh = 0, dmax = 0; int m1 = 0, m2 = 0;
                    std::vector<double> udisp;
                    g_q.pair_metrics(prev_is, cur_is, dist, prh, dmax, m1, m2, &udisp);
                    if (dist > 0.08) {
                        // Polish newly discovered inherent structure to high accuracy
                        Ec = g_q.quench_fire(cur_is, 1e-10, 8000, gc, Pc);
                        g_q.pair_metrics(prev_is, cur_is, dist, prh, dmax, m1, m2, &udisp);
                        if (dist <= 0.08) continue;
                        n_hops++;
                        bool rev_now = false;
                        if (has_prev2) {
                            double d2 = 0, p2 = 0, dm2 = 0; int a2 = 0, b2 = 0;
                            g_q.pair_metrics(prev2_is, cur_is, d2, p2, dm2, a2, b2);
                            rev_now = (d2 < 0.05);
                        }
                        double dE_raw = std::abs(Ec - prev_E);
                        if (dist < 4.0 && dmax > 0.05) {
                            int km1 = std::min(m1, m2), km2 = std::max(m1, m2);
                            int match_idx = -1;
                            for (const auto &sk : seen) {
                                if (sk.m1 == km1 && sk.m2 == km2 &&
                                    std::abs(sk.dE - dE_raw) < 1e-3 && std::abs(sk.dist - dist) < 0.03) {
                                    match_idx = sk.rec_idx;
                                    break;
                                }
                            }
                            if (match_idx == -1) {
                                if (dE_raw <= local_dE_cut) {
                                    double drf = 0, ptmp = 0, dmtmp = 0; int t1 = 0, t2 = 0;
                                    g_q.pair_metrics(g.pos, prev_is, drf, ptmp, dmtmp, t1, t2);
                                    auto neb = g_q.run_neb(prev_is, cur_is, neb_img, 200, 10.0);
                                    int ridx = (int)recs.size();
                                    seen.push_back({km1, km2, dE_raw, dist, ridx});
                                    std::vector<float> hvf;
                                    if (neb.ok && neb.dE <= dE_vec_cut && (int)udisp.size() == 3 * N) {
                                        hvf.resize(3 * N);
                                        for (int k = 0; k < 3 * N; ++k) hvf[k] = (float)udisp[k];
                                    }
                                    recs.push_back({rep, step, km1, km2, T_exp, dist, prh, dmax, drf, prev_E - U0, rev_now, std::move(neb), std::move(hvf)});
                                    n_dw++;
                                    if (rev_now) n_rev++;
                                    if (recs.back().neb.ok) { n_ok++; if (recs.back().neb.n_min == 0) n_ok_1b++; }
                                } else {
                                    seen.push_back({km1, km2, dE_raw, dist, -2});
                                    n_skip++;
                                    local_hops << c << "," << rep << "," << step << "," << T_exp << ","
                                               << km1 << "," << km2 << "," << std::fixed << std::setprecision(6)
                                               << dist << "," << prh << "," << dmax << "," << dE_raw << ","
                                               << (rev_now ? 1 : 0) << "\n";
                                }
                            } else if (match_idx >= 0 && rev_now && !recs[match_idx].is_rev) {
                                recs[match_idx].is_rev = true;
                                n_rev++;
                            }
                        }
                        prev2_is = std::move(prev_is);
                        has_prev2 = true;
                        prev_is = std::move(cur_is);
                        prev_E = Ec;
                    }
                }
            }
        }

        std::ostringstream local_csv;
        for (int ridx = 0; ridx < (int)recs.size(); ++ridx) {
            const auto &rc = recs[ridx];
            local_csv << c << "," << rc.rep << "," << rc.step << ","
                      << std::fixed << std::setprecision(4) << rc.T_rep << ","
                      << rc.m1 << "," << rc.m2 << ","
                      << std::fixed << std::setprecision(6)
                      << rc.dist << "," << rc.prh << "," << rc.dmax << ","
                      << rc.neb.dE << "," << rc.neb.Vb << "," << rc.neb.s_max << ","
                      << std::scientific << std::setprecision(2) << rc.neb.fperp_max << ","
                      << rc.neb.n_min << "," << (rc.is_rev ? 1 : 0) << ","
                      << std::fixed << std::setprecision(5) << rc.drift_ref << "," << rc.dE_ref << ","
                      << (rc.neb.ok ? 1 : 0) << "," << (c < n_full_neb ? 1 : 0)
                      << std::fixed << std::setprecision(6);
            for (int k = 0; k < neb_img; ++k) local_csv << "," << rc.neb.s_grid[k];
            for (int k = 0; k < neb_img; ++k) local_csv << "," << rc.neb.V_prof[k];
            for (int k = 0; k < neb_img; ++k) local_csv << "," << rc.neb.dV_prof[k];
            local_csv << "\n";
            if (!rc.hop_vec.empty()) {
                cfg_vecs[c].push_back({c, ridx, rc.hop_vec});
            }
        }
        cfg_rows[c] = local_csv.str();
        hop_rows[c] = local_hops.str();
        total_hops += n_hops; total_dw += n_dw; total_ok += n_ok; total_ok_1b += n_ok_1b; total_rev += n_rev; total_skipped += n_skip;
    }

    std::ofstream dw_csv(out_dir + "/double_wells.csv");
    dw_csv << "cfg,rep,step,T_rep,m1,m2,delta,pr_hop,dmax,dE,Vb,s_max,fperp_max,n_min,is_rev,drift_ref,dE_ref,ok,unfiltered_cfg";
    for (int k = 0; k < neb_img; ++k) dw_csv << ",s" << k;
    for (int k = 0; k < neb_img; ++k) dw_csv << ",V" << k;
    for (int k = 0; k < neb_img; ++k) dw_csv << ",dV" << k;
    dw_csv << "\n";
    int global_path = 0;
    std::ofstream vec_bin(out_dir + "/hop_vecs.bin", std::ios::binary);
    // Write records: int32 global_path, int32 cfg, float32[3N]
    for (int c = 0; c < n_cfg; ++c) {
        dw_csv << cfg_rows[c];
        // count lines in cfg_rows[c]
        int n_local = 0;
        for (char ch : cfg_rows[c]) if (ch == '\n') n_local++;
        for (const auto &vr : cfg_vecs[c]) {
            int32_t gp = global_path + vr.path_local;
            int32_t ci = vr.cfg;
            vec_bin.write((char *)&gp, sizeof(int32_t));
            vec_bin.write((char *)&ci, sizeof(int32_t));
            vec_bin.write((char *)vr.vec.data(), sizeof(float) * 3 * N);
        }
        global_path += n_local;
    }
    dw_csv.close();
    vec_bin.close();

    std::ofstream sk_csv(out_dir + "/skipped_high_dE.csv");
    sk_csv << "cfg,rep,step,T_rep,m1,m2,delta,pr_hop,dmax,dE_raw,is_rev\n";
    for (int c = 0; c < n_cfg; ++c) sk_csv << hop_rows[c];
    sk_csv.close();

    double mean_eIS = 0, mean_asw = 0;
    for (int c = 0; c < n_cfg; ++c) { mean_eIS += cfg_eIS[c]; mean_asw += cfg_acc_sw[c]; }
    mean_eIS /= n_cfg; mean_asw /= n_cfg;

    std::cout << "DONE_SCALED model=" << mnames[model] << " N=" << N << " Tp=" << Tp
              << " n_cfg=" << n_cfg << " e_IS=" << std::fixed << std::setprecision(4) << mean_eIS
              << " acc_sw=" << std::setprecision(3) << mean_asw
              << " | hops=" << total_hops << " neb_dw=" << total_dw << " skipped_hi_dE=" << total_skipped
              << " rev=" << total_rev << " ok_mep=" << total_ok << " ok_1b=" << total_ok_1b << std::endl;
    return 0;
}
