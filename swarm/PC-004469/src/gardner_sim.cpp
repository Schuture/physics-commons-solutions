// gardner_sim.cpp
// High-performance C++17 OpenMP engine for PC-004469:
// Disentangling collective Gardner criticality from localized defect excitations
// in constant-density cooled 3D polydisperse soft-sphere glasses (IPL r^-12 and WCA).
//
// Features:
//  - Exact non-additive continuous polydisperse models (Scalliet, Berthier, Zamponi PRL 2017 & Nat. Commun. 2019)
//  - Fast Hybrid MD + Verlet-adjacency Swap-MC equilibration (Berthier et al. J. Stat. Mech. 2019)
//    with exact diameter-independent swap neighbor lists & independent-chain parent harvesting (Fs < 0.02 verified)
//  - Pair-specific Verlet-list Velocity-Verlet MD with Bussi CSVR / Langevin BAOAB / Berendsen thermostats
//  - FIRE energy minimization to Inherent Structures (max|F| < 1e-10)
//  - Full time-resolved and finite-size-resolved unmasked + defect-masked overlap/MSD susceptibilities,
//    wavevector-dependent overlap structure factor S_q(k) with exact mask-geometry null,
//    real-space Eshelby radial profiles around defect cores, van Hove P(dx_AB), and IS classification.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#include <omp.h>

static constexpr double PI = 3.14159265358979323846;

enum class ModelType { IPL12 = 0, WCA = 1 };
enum class ThermoType { BUSSI = 0, BERENDSEN = 1, LANGEVIN = 2 };

struct SimParams {
    ModelType model = ModelType::IPL12;
    ThermoType thermo = ThermoType::BUSSI;
    int N = 1000;
    double rho = 1.0;          // IPL12 density
    double phi = 0.85;         // WCA packing fraction
    double eta = 0.2;          // non-additivity
    double ratio = 0.45;       // sigma_m / sigma_M
    double Tg = 0.070;         // preparation temperature
    double dt = 0.01;          // cooling MD timestep
    double dt_eq = 0.005;      // equilibration MD timestep
    double tau_T = 1.0;        // thermostat time constant
    int eq_cycles = 2500;      // hybrid swap-MD cycles for initial equilibration
    int harvest_cycles = 1000; // hybrid swap-MD cycles between harvested independent parents
    double t_in_cage = 100.0;  // in-cage decorrelation time at Tg before cooling
    double tau_msd = 20.0;     // lag time tau for single-clone MSD Delta(tw, tw+tau)
    int Ns = 40;               // number of independent parent configurations
    int Nc = 12;               // number of clones per parent
    uint64_t seed = 20261226ULL;
};

static constexpr double IPL_RC = 1.25;
static constexpr double IPL_RC2 = IPL_RC * IPL_RC;
static constexpr double IPL_C0 = -28.0 / (1.25*1.25*1.25*1.25*1.25*1.25*1.25*1.25*1.25*1.25*1.25*1.25);
static constexpr double IPL_C2 =  48.0 / (1.25*1.25*1.25*1.25*1.25*1.25*1.25*1.25*1.25*1.25*1.25*1.25*1.25*1.25);
static constexpr double IPL_C4 = -21.0 / (1.25*1.25*1.25*1.25*1.25*1.25*1.25*1.25*1.25*1.25*1.25*1.25*1.25*1.25*1.25*1.25);
static const double WCA_RC = std::pow(2.0, 1.0 / 6.0);
static const double WCA_RC2 = std::pow(2.0, 1.0 / 3.0);

inline double cross_sigma(double si, double sj, double eta) {
    return 0.5 * (si + sj) * (1.0 - eta * std::fabs(si - sj));
}

inline double pair_energy(ModelType m, double r2, double sig2) {
    double x2 = r2 / sig2;
    if (m == ModelType::IPL12) {
        if (x2 >= IPL_RC2) return 0.0;
        double inv2 = 1.0 / x2;
        double inv6 = inv2 * inv2 * inv2;
        return inv6 * inv6 + IPL_C0 + x2 * (IPL_C2 + IPL_C4 * x2);
    } else {
        if (x2 >= WCA_RC2) return 0.0;
        double inv2 = 1.0 / x2;
        double inv6 = inv2 * inv2 * inv2;
        return 4.0 * inv6 * (inv6 - 1.0) + 1.0;
    }
}

inline double min_img_fast(double dx, double L, double hL) {
    if (dx > hL) dx -= L;
    else if (dx < -hL) dx += L;
    return dx;
}
inline double min_img(double dx, double L, double /*invL*/) {
    return min_img_fast(dx, L, 0.5 * L);
}

inline double wrap_pos(double x, double L, double invL) {
    if (x >= L) { x -= L; if (x >= L) x -= L * std::floor(x * invL); }
    else if (x < 0.0) { x += L; if (x < 0.0) x -= L * std::floor(x * invL); }
    return x;
}

struct Config {
    ModelType model;
    int N;
    double L, invL, hL, eta, rc_ratio, rc_max;
    std::vector<double> x, y, z;
    std::vector<double> ux, uy, uz;
    std::vector<double> vx, vy, vz;
    std::vector<double> fx, fy, fz;
    std::vector<double> sig;
    std::vector<int> is_large;

    // Cell list
    int ncell = 1;
    double cell_size = 1.0;
    std::vector<int> head, next;

    // Verlet neighbor list (pair-specific for fixed-diameter MD; diameter-independent for swap-MD)
    double skin = 0.16;
    bool verlet_valid = false;
    bool verlet_for_swap = false;
    std::vector<int> nb_i, nb_j;
    std::vector<double> nb_invs2, nb_rc2;
    std::vector<double> ref_x, ref_y, ref_z;
    int verlet_step_counter = 0;
    int thermo_step_counter = 0;

    // Per-particle adjacency list (built when verlet_for_swap == true) for O(1) exact swap dE
    std::vector<int> adj_off, adj_idx;

    void init_diameters(int N_, ModelType m_, double rho_, double phi_, double eta_, double ratio_) {
        model = m_;
        N = N_;
        eta = eta_;
        rc_ratio = (model == ModelType::IPL12) ? IPL_RC : WCA_RC;
        sig.resize(N);
        is_large.resize(N, 0);
        double sm = 0.5 * (1.0 + ratio_);
        double sM = sm / ratio_;
        double inv_sm2 = 1.0 / (sm * sm);
        double inv_sM2 = 1.0 / (sM * sM);
        double sum_s = 0.0, sum_s3 = 0.0;
        for (int i = 0; i < N; ++i) {
            double u = (i + 0.5) / double(N);
            sig[i] = 1.0 / std::sqrt(inv_sm2 - u * (inv_sm2 - inv_sM2));
            sum_s += sig[i];
        }
        double mean_s = sum_s / N;
        double max_s = 0.0;
        for (int i = 0; i < N; ++i) {
            sig[i] /= mean_s;
            sum_s3 += sig[i] * sig[i] * sig[i];
            if (sig[i] > max_s) max_s = sig[i];
        }
        for (int i = N / 2; i < N; ++i) is_large[i] = 1;

        rc_max = rc_ratio * max_s;
        if (model == ModelType::IPL12) {
            L = std::cbrt(double(N) / rho_);
        } else {
            double V = (std::sqrt(2.0) * PI / (6.0 * phi_)) * sum_s3;
            L = std::cbrt(V);
        }
        invL = 1.0 / L;
        hL = 0.5 * L;

        x.resize(N); y.resize(N); z.resize(N);
        ux.resize(N); uy.resize(N); uz.resize(N);
        vx.assign(N, 0.0); vy.assign(N, 0.0); vz.assign(N, 0.0);
        fx.assign(N, 0.0); fy.assign(N, 0.0); fz.assign(N, 0.0);
        ref_x.resize(N); ref_y.resize(N); ref_z.resize(N);
        next.resize(N);
        verlet_valid = false;
        verlet_for_swap = false;
    }

    void init_lattice_and_melt(std::mt19937_64 &rng) {
        int m = int(std::ceil(std::cbrt(double(N))));
        double a = L / m;
        std::vector<int> perm(N);
        std::iota(perm.begin(), perm.end(), 0);
        std::shuffle(perm.begin(), perm.end(), rng);
        std::uniform_real_distribution<double> uni(-0.08 * a, 0.08 * a);
        int idx = 0;
        for (int ix = 0; ix < m && idx < N; ++ix)
            for (int iy = 0; iy < m && idx < N; ++iy)
                for (int iz = 0; iz < m && idx < N; ++iz) {
                    int p = perm[idx++];
                    x[p] = wrap_pos((ix + 0.5) * a + uni(rng), L, invL);
                    y[p] = wrap_pos((iy + 0.5) * a + uni(rng), L, invL);
                    z[p] = wrap_pos((iz + 0.5) * a + uni(rng), L, invL);
                    ux[p] = x[p]; uy[p] = y[p]; uz[p] = z[p];
                }
        verlet_valid = false;
        // Overdamped steepest-descent overlap removal (strictly non-overshooting at any density!)
        for (int it = 0; it < 200; ++it) {
            compute_forces(false);
            double fmax = 0.0;
            for (int i = 0; i < N; ++i) {
                double fn = std::sqrt(fx[i]*fx[i] + fy[i]*fy[i] + fz[i]*fz[i]);
                if (fn > fmax) fmax = fn;
            }
            if (fmax < 5.0) break;
            double step_scale = std::min(1e-3, 0.02 / fmax);
            for (int i = 0; i < N; ++i) {
                double dx = fx[i] * step_scale, dy = fy[i] * step_scale, dz = fz[i] * step_scale;
                double d = std::sqrt(dx*dx + dy*dy + dz*dz);
                if (d > 0.02) { double s = 0.02 / d; dx *= s; dy *= s; dz *= s; }
                ux[i] += dx; uy[i] += dy; uz[i] += dz;
                x[i] = wrap_pos(x[i] + dx, L, invL);
                y[i] = wrap_pos(y[i] + dy, L, invL);
                z[i] = wrap_pos(z[i] + dz, L, invL);
            }
        }
        sync_unwrapped_to_wrapped();
    }

    void sync_unwrapped_to_wrapped() {
        for (int i = 0; i < N; ++i) {
            x[i] = wrap_pos(x[i], L, invL);
            y[i] = wrap_pos(y[i], L, invL);
            z[i] = wrap_pos(z[i], L, invL);
            ux[i] = x[i]; uy[i] = y[i]; uz[i] = z[i];
        }
        verlet_valid = false;
    }

    void build_cells(double r_cut_cell) {
        ncell = std::max(3, int(std::floor(L / r_cut_cell)));
        cell_size = L / ncell;
        int ntot = ncell * ncell * ncell;
        head.assign(ntot, -1);
        for (int i = 0; i < N; ++i) {
            int cx = std::min(ncell - 1, std::max(0, int(x[i] / cell_size)));
            int cy = std::min(ncell - 1, std::max(0, int(y[i] / cell_size)));
            int cz = std::min(ncell - 1, std::max(0, int(z[i] / cell_size)));
            int c = (cx * ncell + cy) * ncell + cz;
            next[i] = head[c];
            head[c] = i;
        }
    }

    // Build Verlet list: if for_swap==true, use diameter-independent cutoff (rc_max + skin) and also build adj[]
    void build_verlet(bool for_swap = false) {
        double use_skin = for_swap ? 0.25 : skin;
        double r_list_max = rc_max + use_skin;
        double r_list_max2 = r_list_max * r_list_max;
        nb_i.clear(); nb_j.clear(); nb_invs2.clear(); nb_rc2.clear();
        nb_i.reserve(N * (for_swap ? 28 : 14));
        nb_j.reserve(N * (for_swap ? 28 : 14));
        nb_invs2.reserve(N * (for_swap ? 28 : 14));
        nb_rc2.reserve(N * (for_swap ? 28 : 14));

        if (L / r_list_max >= 3.0) {
            build_cells(r_list_max);
            for (int cx0 = 0; cx0 < ncell; ++cx0)
            for (int cy0 = 0; cy0 < ncell; ++cy0)
            for (int cz0 = 0; cz0 < ncell; ++cz0) {
                int c0 = (cx0 * ncell + cy0) * ncell + cz0;
                for (int i = head[c0]; i != -1; i = next[i]) {
                    for (int dx = -1; dx <= 1; ++dx) {
                        int cx = (cx0 + dx + ncell) % ncell;
                        for (int dy = -1; dy <= 1; ++dy) {
                            int cy = (cy0 + dy + ncell) % ncell;
                            for (int dz = -1; dz <= 1; ++dz) {
                                int cz = (cz0 + dz + ncell) % ncell;
                                int c1 = (cx * ncell + cy) * ncell + cz;
                                if (c1 < c0) continue;
                                for (int j = head[c1]; j != -1; j = next[j]) {
                                    if (c1 == c0 && j <= i) continue;
                                    double ddx = min_img_fast(x[i] - x[j], L, hL);
                                    double ddy = min_img_fast(y[i] - y[j], L, hL);
                                    double ddz = min_img_fast(z[i] - z[j], L, hL);
                                    double r2 = ddx*ddx + ddy*ddy + ddz*ddz;
                                    if (for_swap) {
                                        if (r2 < r_list_max2) {
                                            double sij = cross_sigma(sig[i], sig[j], eta);
                                            nb_i.push_back(i); nb_j.push_back(j);
                                            nb_invs2.push_back(1.0 / (sij * sij));
                                            nb_rc2.push_back((rc_ratio * sij) * (rc_ratio * sij));
                                        }
                                    } else {
                                        double sij = cross_sigma(sig[i], sig[j], eta);
                                        double rl = rc_ratio * sij + use_skin;
                                        if (r2 < rl * rl) {
                                            nb_i.push_back(i); nb_j.push_back(j);
                                            nb_invs2.push_back(1.0 / (sij * sij));
                                            nb_rc2.push_back((rc_ratio * sij) * (rc_ratio * sij));
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        } else {
            for (int i = 0; i < N; ++i)
                for (int j = i + 1; j < N; ++j) {
                    double ddx = min_img_fast(x[i] - x[j], L, hL);
                    double ddy = min_img_fast(y[i] - y[j], L, hL);
                    double ddz = min_img_fast(z[i] - z[j], L, hL);
                    double r2 = ddx*ddx + ddy*ddy + ddz*ddz;
                    double sij = cross_sigma(sig[i], sig[j], eta);
                    double rl = for_swap ? r_list_max : (rc_ratio * sij + use_skin);
                    if (r2 < rl * rl) {
                        nb_i.push_back(i); nb_j.push_back(j);
                        nb_invs2.push_back(1.0 / (sij * sij));
                        nb_rc2.push_back((rc_ratio * sij) * (rc_ratio * sij));
                    }
                }
        }

        if (for_swap) {
            std::vector<int> deg(N, 0);
            for (size_t k = 0; k < nb_i.size(); ++k) {
                deg[nb_i[k]]++; deg[nb_j[k]]++;
            }
            adj_off.resize(N + 1);
            adj_off[0] = 0;
            for (int i = 0; i < N; ++i) adj_off[i + 1] = adj_off[i] + deg[i];
            adj_idx.resize(adj_off[N]);
            std::vector<int> cur = adj_off;
            for (size_t k = 0; k < nb_i.size(); ++k) {
                int a = nb_i[k], b = nb_j[k];
                adj_idx[cur[a]++] = b;
                adj_idx[cur[b]++] = a;
            }
        }

        for (int i = 0; i < N; ++i) {
            ref_x[i] = ux[i]; ref_y[i] = uy[i]; ref_z[i] = uz[i];
        }
        verlet_valid = true;
        verlet_for_swap = for_swap;
    }

    inline void check_verlet(bool need_swap = false) {
        if (!verlet_valid || (need_swap && !verlet_for_swap)) {
            build_verlet(need_swap);
            verlet_step_counter = 0;
            return;
        }
        if ((++verlet_step_counter & 3) != 0) return; // check every 4 steps (max disp << skin/2)
        double use_skin = verlet_for_swap ? 0.25 : skin;
        double lim2 = 0.20 * use_skin * use_skin;
        for (int i = 0; i < N; ++i) {
            double dx = ux[i] - ref_x[i];
            double dy = uy[i] - ref_y[i];
            double dz = uz[i] - ref_z[i];
            if (dx*dx + dy*dy + dz*dz > lim2) {
                build_verlet(need_swap);
                return;
            }
        }
    }

    inline double adj_energy(int i, double si, int skip_j) const {
        double E = 0.0;
        double xi = x[i], yi = y[i], zi = z[i];
        int beg = adj_off[i], end = adj_off[i + 1];
        for (int p = beg; p < end; ++p) {
            int j = adj_idx[p];
            if (j == skip_j) continue;
            double dx = min_img_fast(xi - x[j], L, hL);
            double dy = min_img_fast(yi - y[j], L, hL);
            double dz = min_img_fast(zi - z[j], L, hL);
            double r2 = dx*dx + dy*dy + dz*dz;
            double sij = cross_sigma(si, sig[j], eta);
            E += pair_energy(model, r2, sij * sij);
        }
        return E;
    }

    // Attempt n_trials diameter swaps using exact diameter-independent adj[] list
    double swap_trials_adj(int n_trials, double beta, std::mt19937_64 &rng) {
        check_verlet(true);
        std::uniform_int_distribution<int> ui(0, N - 1);
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        int acc = 0, tried = 0;
        for (int t = 0; t < n_trials; ++t) {
            int i = ui(rng), j = ui(rng);
            if (i == j) continue;
            double si = sig[i], sj = sig[j];
            if (std::fabs(si - sj) > 0.22) continue;
            tried++;
            double ei_old = adj_energy(i, si, j);
            double ej_old = adj_energy(j, sj, i);
            double ei_new = adj_energy(i, sj, j);
            double ej_new = adj_energy(j, si, i);
            double dE = (ei_new + ej_new) - (ei_old + ej_old);
            if (dE <= 0.0 || u01(rng) < std::exp(-beta * dE)) {
                std::swap(sig[i], sig[j]);
                std::swap(is_large[i], is_large[j]);
                acc++;
            }
        }
        if (acc > 0) {
            const size_t np = nb_i.size();
            for (size_t k = 0; k < np; ++k) {
                double sij = cross_sigma(sig[nb_i[k]], sig[nb_j[k]], eta);
                nb_invs2[k] = 1.0 / (sij * sij);
                nb_rc2[k] = (rc_ratio * sij) * (rc_ratio * sij);
            }
        }
        return (tried > 0) ? double(acc) / tried : 0.0;
    }

    double compute_forces(bool need_swap = false) {
        check_verlet(need_swap);
        std::fill(fx.begin(), fx.end(), 0.0);
        std::fill(fy.begin(), fy.end(), 0.0);
        std::fill(fz.begin(), fz.end(), 0.0);
        double U = 0.0;
        const size_t np = nb_i.size();
        const double * __restrict__ px = x.data(), * __restrict__ py = y.data(), * __restrict__ pz = z.data();
        double * __restrict__ pfx = fx.data(), * __restrict__ pfy = fy.data(), * __restrict__ pfz = fz.data();
        const int * __restrict__ pi = nb_i.data(), * __restrict__ pj = nb_j.data();
        const double * __restrict__ pinvs2 = nb_invs2.data(), * __restrict__ prc2 = nb_rc2.data();
        const double boxL = L, boxhL = hL;
        if (model == ModelType::IPL12) {
            for (size_t k = 0; k < np; ++k) {
                int i = pi[k], j = pj[k];
                double dx = px[i] - px[j]; if (dx > boxhL) dx -= boxL; else if (dx < -boxhL) dx += boxL;
                double dy = py[i] - py[j]; if (dy > boxhL) dy -= boxL; else if (dy < -boxhL) dy += boxL;
                double dz = pz[i] - pz[j]; if (dz > boxhL) dz -= boxL; else if (dz < -boxhL) dz += boxL;
                double r2 = dx*dx + dy*dy + dz*dz;
                if (r2 < prc2[k]) {
                    double invs2 = pinvs2[k];
                    double x2 = r2 * invs2;
                    double inv2 = 1.0 / x2;
                    double inv4 = inv2 * inv2;
                    double inv6 = inv4 * inv2;
                    double inv12 = inv6 * inv6;
                    U += inv12 + IPL_C0 + x2 * (IPL_C2 + IPL_C4 * x2);
                    double fr = (12.0 * inv12 * inv2 - 2.0 * IPL_C2 - 4.0 * IPL_C4 * x2) * invs2;
                    double ffx = fr * dx, ffy = fr * dy, ffz = fr * dz;
                    pfx[i] += ffx; pfy[i] += ffy; pfz[i] += ffz;
                    pfx[j] -= ffx; pfy[j] -= ffy; pfz[j] -= ffz;
                }
            }
        } else {
            for (size_t k = 0; k < np; ++k) {
                int i = pi[k], j = pj[k];
                double dx = px[i] - px[j]; if (dx > boxhL) dx -= boxL; else if (dx < -boxhL) dx += boxL;
                double dy = py[i] - py[j]; if (dy > boxhL) dy -= boxL; else if (dy < -boxhL) dy += boxL;
                double dz = pz[i] - pz[j]; if (dz > boxhL) dz -= boxL; else if (dz < -boxhL) dz += boxL;
                double r2 = dx*dx + dy*dy + dz*dz;
                if (r2 < prc2[k]) {
                    double invs2 = pinvs2[k];
                    double x2 = r2 * invs2;
                    double inv2 = 1.0 / x2;
                    double inv6 = inv2 * inv2 * inv2;
                    U += 4.0 * inv6 * (inv6 - 1.0) + 1.0;
                    double fr = 24.0 * inv6 * (2.0 * inv6 - 1.0) * inv2 * invs2;
                    double ffx = fr * dx, ffy = fr * dy, ffz = fr * dz;
                    pfx[i] += ffx; pfy[i] += ffy; pfz[i] += ffz;
                    pfx[j] -= ffx; pfy[j] -= ffy; pfz[j] -= ffz;
                }
            }
        }
        return U;
    }

    void zero_com_velocity() {
        double svx = 0.0, svy = 0.0, svz = 0.0;
        for (int i = 0; i < N; ++i) { svx += vx[i]; svy += vy[i]; svz += vz[i]; }
        svx /= N; svy /= N; svz /= N;
        for (int i = 0; i < N; ++i) { vx[i] -= svx; vy[i] -= svy; vz[i] -= svz; }
    }

    void init_velocities(double T, std::mt19937_64 &rng) {
        std::normal_distribution<double> g(0.0, std::sqrt(T));
        for (int i = 0; i < N; ++i) { vx[i] = g(rng); vy[i] = g(rng); vz[i] = g(rng); }
        zero_com_velocity();
        double K = kinetic_energy();
        double targetK = 0.5 * (3 * N - 3) * T;
        if (K > 0.0) {
            double sc = std::sqrt(targetK / K);
            for (int i = 0; i < N; ++i) { vx[i] *= sc; vy[i] *= sc; vz[i] *= sc; }
        }
    }

    double kinetic_energy() const {
        double K = 0.0;
        for (int i = 0; i < N; ++i) K += vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i];
        return 0.5 * K;
    }

    double md_step(double dt, double T_target, double tau_T, ThermoType th,
                   std::mt19937_64 &rng, bool need_swap = false) {
        const double hdt = 0.5 * dt;
        const double boxL = L, boxinvL = invL;
        double * __restrict__ px = x.data(), * __restrict__ py = y.data(), * __restrict__ pz = z.data();
        double * __restrict__ pux = ux.data(), * __restrict__ puy = uy.data(), * __restrict__ puz = uz.data();
        double * __restrict__ pvx = vx.data(), * __restrict__ pvy = vy.data(), * __restrict__ pvz = vz.data();
        const double * __restrict__ pfx = fx.data(), * __restrict__ pfy = fy.data(), * __restrict__ pfz = fz.data();

        if (T_target >= 0.0 && th == ThermoType::LANGEVIN) {
            double gamma = 1.0 / tau_T;
            double c1 = std::exp(-gamma * dt);
            double c2 = std::sqrt(std::max(0.0, (1.0 - c1 * c1) * T_target));
            std::normal_distribution<double> g(0.0, 1.0);
            for (int i = 0; i < N; ++i) {
                pvx[i] += hdt * pfx[i]; pvy[i] += hdt * pfy[i]; pvz[i] += hdt * pfz[i];
                double dx = hdt * pvx[i], dy = hdt * pvy[i], dz = hdt * pvz[i];
                pux[i] += dx; puy[i] += dy; puz[i] += dz;
                px[i] = wrap_pos(px[i] + dx, boxL, boxinvL);
                py[i] = wrap_pos(py[i] + dy, boxL, boxinvL);
                pz[i] = wrap_pos(pz[i] + dz, boxL, boxinvL);
            }
            for (int i = 0; i < N; ++i) {
                pvx[i] = c1 * pvx[i] + c2 * g(rng);
                pvy[i] = c1 * pvy[i] + c2 * g(rng);
                pvz[i] = c1 * pvz[i] + c2 * g(rng);
            }
            zero_com_velocity();
            for (int i = 0; i < N; ++i) {
                double dx = hdt * pvx[i], dy = hdt * pvy[i], dz = hdt * pvz[i];
                pux[i] += dx; puy[i] += dy; puz[i] += dz;
                px[i] = wrap_pos(px[i] + dx, boxL, boxinvL);
                py[i] = wrap_pos(py[i] + dy, boxL, boxinvL);
                pz[i] = wrap_pos(pz[i] + dz, boxL, boxinvL);
            }
            double U = compute_forces(need_swap);
            const double * __restrict__ nfx = fx.data(), * __restrict__ nfy = fy.data(), * __restrict__ nfz = fz.data();
            for (int i = 0; i < N; ++i) {
                pvx[i] += hdt * nfx[i]; pvy[i] += hdt * nfy[i]; pvz[i] += hdt * nfz[i];
            }
            return U;
        }

        for (int i = 0; i < N; ++i) {
            pvx[i] += hdt * pfx[i]; pvy[i] += hdt * pfy[i]; pvz[i] += hdt * pfz[i];
            double dx = dt * pvx[i], dy = dt * pvy[i], dz = dt * pvz[i];
            pux[i] += dx; puy[i] += dy; puz[i] += dz;
            px[i] = wrap_pos(px[i] + dx, boxL, boxinvL);
            py[i] = wrap_pos(py[i] + dy, boxL, boxinvL);
            pz[i] = wrap_pos(pz[i] + dz, boxL, boxinvL);
        }
        double U = compute_forces(need_swap);
        const double * __restrict__ nfx = fx.data(), * __restrict__ nfy = fy.data(), * __restrict__ nfz = fz.data();
        for (int i = 0; i < N; ++i) {
            pvx[i] += hdt * nfx[i]; pvy[i] += hdt * nfy[i]; pvz[i] += hdt * nfz[i];
        }
        if (T_target >= 0.0 && ((++thermo_step_counter & 3) == 0)) {
            double dt_eff = 4.0 * dt;
            int nf = 3 * N - 3;
            double K = kinetic_energy();
            double K_bar = 0.5 * nf * T_target;
            if (K > 1e-30 && K_bar > 0.0) {
                double alpha = 1.0;
                if (th == ThermoType::BERENDSEN) {
                    alpha = std::sqrt(std::max(0.01, 1.0 + (dt_eff / tau_T) * (K_bar / K - 1.0)));
                } else {
                    double c = std::exp(-dt_eff / tau_T);
                    std::normal_distribution<double> g(0.0, 1.0);
                    double R1 = g(rng);
                    double S = 0.0;
                    if (nf > 1) {
                        std::gamma_distribution<double> gam(0.5 * (nf - 1), 2.0);
                        S = gam(rng);
                    }
                    double K_new = c * K + (1.0 - c) * (K_bar / nf) * (R1 * R1 + S)
                                   + 2.0 * R1 * std::sqrt(c * (1.0 - c) * K * K_bar / nf);
                    alpha = std::sqrt(std::max(0.0, K_new) / K);
                }
                for (int i = 0; i < N; ++i) { pvx[i] *= alpha; pvy[i] *= alpha; pvz[i] *= alpha; }
            }
        }
        return U;
    }

    // One Hybrid Swap-MD cycle: n_md_steps canonical MD steps + 2.5*N diameter swap trials
    double hybrid_swap_cycle(double T, double dt_eq, int n_md_steps, std::mt19937_64 &rng, double &acc_sw) {
        for (int s = 0; s < n_md_steps; ++s) {
            md_step(dt_eq, T, 0.5, ThermoType::BUSSI, rng, true);
        }
        acc_sw = swap_trials_adj((5 * N) / 2, 1.0 / T, rng);
        return compute_forces(true);
    }

    double minimize_fire(double f_tol = 1e-10, int max_steps = 15000) {
        double dt_f = 0.015, dt_max = 0.08, dt_min = 1e-5, alpha = 0.1;
        const double alpha_start = 0.1, f_inc = 1.1, f_dec = 0.5, f_alpha = 0.99;
        const int N_min = 5;
        int n_pos = 0;
        std::fill(vx.begin(), vx.end(), 0.0);
        std::fill(vy.begin(), vy.end(), 0.0);
        std::fill(vz.begin(), vz.end(), 0.0);
        verlet_valid = false; // build lean non-swap Verlet list
        double U = compute_forces(false);

        for (int step = 0; step < max_steps; ++step) {
            double fmax2 = 0.0, P = 0.0, v2 = 0.0, f2 = 0.0;
            for (int i = 0; i < N; ++i) {
                double fi2 = fx[i]*fx[i] + fy[i]*fy[i] + fz[i]*fz[i];
                if (fi2 > fmax2) fmax2 = fi2;
                f2 += fi2;
                v2 += vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i];
                P += vx[i]*fx[i] + vy[i]*fy[i] + vz[i]*fz[i];
            }
            if (fmax2 < f_tol * f_tol) break;
            if (P > 0.0) {
                double mix = (f2 > 0.0) ? alpha * std::sqrt(v2 / f2) : 0.0;
                double om = 1.0 - alpha;
                for (int i = 0; i < N; ++i) {
                    vx[i] = om * vx[i] + mix * fx[i];
                    vy[i] = om * vy[i] + mix * fy[i];
                    vz[i] = om * vz[i] + mix * fz[i];
                }
                if (++n_pos > N_min) { dt_f = std::min(dt_f * f_inc, dt_max); alpha *= f_alpha; }
            } else {
                n_pos = 0; dt_f = std::max(dt_f * f_dec, dt_min); alpha = alpha_start;
                std::fill(vx.begin(), vx.end(), 0.0);
                std::fill(vy.begin(), vy.end(), 0.0);
                std::fill(vz.begin(), vz.end(), 0.0);
            }
            double hdt = 0.5 * dt_f;
            for (int i = 0; i < N; ++i) {
                vx[i] += hdt * fx[i]; vy[i] += hdt * fy[i]; vz[i] += hdt * fz[i];
                double dx = dt_f * vx[i], dy = dt_f * vy[i], dz = dt_f * vz[i];
                double d2 = dx*dx + dy*dy + dz*dz;
                if (d2 > 0.01) { double s = 0.1 / std::sqrt(d2); dx *= s; dy *= s; dz *= s; }
                ux[i] += dx; uy[i] += dy; uz[i] += dz;
                x[i] = wrap_pos(x[i] + dx, L, invL);
                y[i] = wrap_pos(y[i] + dy, L, invL);
                z[i] = wrap_pos(z[i] + dz, L, invL);
            }
            U = compute_forces(false);
            for (int i = 0; i < N; ++i) {
                vx[i] += hdt * fx[i]; vy[i] += hdt * fy[i]; vz[i] += hdt * fz[i];
            }
        }
        return U;
    }
};

double compute_Fs(const std::vector<double> &ux, const std::vector<double> &uy, const std::vector<double> &uz,
                  const std::vector<double> &ux0, const std::vector<double> &uy0, const std::vector<double> &uz0,
                  double k = 7.0) {
    int N = (int)ux.size();
    double sum = 0.0;
    for (int i = 0; i < N; ++i) {
        sum += (std::cos(k * (ux[i] - ux0[i])) + std::cos(k * (uy[i] - uy0[i])) + std::cos(k * (uz[i] - uz0[i]))) / 3.0;
    }
    return sum / N;
}

// =========================================================================
// Fast Hybrid Swap-MD Benchmark & Equilibration Verification
// =========================================================================
int run_bench(ModelType m, int N, double rho, double phi, double Tg, int cycles) {
    Config cfg;
    cfg.init_diameters(N, m, rho, phi, 0.2, 0.45);
    std::mt19937_64 rng(12345ULL + N);
    cfg.init_lattice_and_melt(rng);
    double dt_eq = (m == ModelType::IPL12) ? 0.005 : ((phi > 1.0) ? 0.002 : 0.003);
    cfg.init_velocities(0.5, rng);
    cfg.compute_forces(true);
    double asw = 0.0;
    // Rapid high-T melt & anneal
    for (int c = 0; c < 150; ++c) cfg.hybrid_swap_cycle(0.5, dt_eq, 20, rng, asw);
    for (int c = 0; c < 250; ++c) {
        double Tcur = 0.5 * std::pow(Tg / 0.5, double(c + 1) / 250.0);
        cfg.hybrid_swap_cycle(Tcur, dt_eq, 20, rng, asw);
    }
    cfg.sync_unwrapped_to_wrapped();
    cfg.init_velocities(Tg, rng);
    cfg.compute_forces(true);
    std::vector<double> ux0 = cfg.ux, uy0 = cfg.uy, uz0 = cfg.uz;

    double t1 = omp_get_wtime();
    for (int c = 1; c <= cycles; ++c) {
        double U = cfg.hybrid_swap_cycle(Tg, dt_eq, 25, rng, asw);
        if (c % std::max(1, cycles / 5) == 0) {
            double fs = compute_Fs(cfg.ux, cfg.uy, cfg.uz, ux0, uy0, uz0, 7.0);
            std::cout << "  cycle=" << c << " t=" << std::fixed << std::setprecision(1) << c * 25 * dt_eq
                      << " u=" << std::setprecision(6) << U / N
                      << " Fs_hybrid=" << std::setprecision(4) << fs
                      << " acc_sw=" << asw << "\n";
        }
    }
    double t2 = omp_get_wtime();

    // Lean MD timing
    cfg.sync_unwrapped_to_wrapped();
    cfg.init_velocities(Tg, rng);
    cfg.verlet_valid = false;
    cfg.compute_forces(false);
    double dt = (m == ModelType::IPL12) ? 0.01 : 0.0035;
    double t3 = omp_get_wtime();
    for (int st = 0; st < 20000; ++st) cfg.md_step(dt, 0.001, 1.0, ThermoType::BUSSI, rng, false);
    double t4 = omp_get_wtime();

    std::cout << "[HYBRID BENCH] model=" << (m == ModelType::IPL12 ? "IPL12" : "WCA")
              << " N=" << N << " L=" << cfg.L << " nb_pairs=" << cfg.nb_i.size()
              << " hybrid(" << cycles << ")=" << (t2 - t1) << "s"
              << " md(20k)=" << (t4 - t3) << "s (" << (t4 - t3) * 50.0 << " us/step)\n";
    return 0;
}

// =========================================================================
// Structure factor, masking, radial Eshelby & IS analysis structures
// =========================================================================
struct KShell {
    double k_val;
    std::vector<int> nx, ny, nz;
};

std::vector<KShell> build_k_shells(double L) {
    std::vector<KShell> shells;
    for (int n2 = 1; n2 <= 36; ++n2) {
        KShell sh;
        sh.k_val = (2.0 * PI / L) * std::sqrt(double(n2));
        for (int ix = 0; ix <= 6; ++ix)
        for (int iy = -6; iy <= 6; ++iy)
        for (int iz = -6; iz <= 6; ++iz) {
            if (ix*ix + iy*iy + iz*iz != n2) continue;
            if (ix == 0 && iy < 0) continue;
            if (ix == 0 && iy == 0 && iz <= 0) continue;
            sh.nx.push_back(ix); sh.ny.push_back(iy); sh.nz.push_back(iz);
        }
        if (!sh.nx.empty()) {
            if (sh.nx.size() > 24) {
                sh.nx.resize(24); sh.ny.resize(24); sh.nz.resize(24);
            }
            shells.push_back(sh);
        }
    }
    return shells;
}

struct PairAgg {
    static constexpr int NMASK = 5; // m=0 unmasked, 1 core(r=0), 2 halo(r=1.5), 3 halo(r=2.5), 4 halo(r=3.5)
    static constexpr int NRBIN = 24;
    static constexpr int NVH = 60;  // van Hove histogram of |dx_AB| / sqrt(Delta/3) in [0, 12] (bin 0.2)

    double sum_Delta = 0.0;
    double sum_Fs_parent = 0.0;
    double m_dAB[NMASK] = {}, m_dAB2[NMASK] = {}, m_di[NMASK] = {}, m_di2[NMASK] = {};
    double m_qT[NMASK] = {}, m_qT2[NMASK] = {}, m_qiT[NMASK] = {}, m_qiT2[NMASK] = {};
    double m_q0[NMASK] = {}, m_q02[NMASK] = {}, m_qi0[NMASK] = {}, m_qi02[NMASK] = {};
    double m_Nkept[NMASK] = {};
    int m_valid_pairs[NMASK] = {};
    int dj_valid_pairs[NMASK] = {};
    double m_fdef_core = 0.0, m_nclusters = 0.0, m_clus_size = 0.0, m_zero_def_frac = 0.0;

    // Disjoint-pair accumulators for strictly unbiased within-sample check
    double dj_qT[NMASK] = {}, dj_qT2[NMASK] = {}, dj_qiT[NMASK] = {}, dj_qiT2[NMASK] = {};
    double dj_dAB[NMASK] = {}, dj_dAB2[NMASK] = {}, dj_di[NMASK] = {}, dj_di2[NMASK] = {};

    std::vector<double> Sk_m0, Sk_m1, Sk_m3;
    std::vector<double> Sk_d_m0, Sk_d_m1, Sk_d_m3;
    double rad_sum_d[NRBIN] = {}, rad_cnt[NRBIN] = {};
    double vh_hist[NVH] = {};
    double vh_cnt = 0.0;
    // Real-space connected correlation G_qT(r) for m=0, 1, 3 (bins dr=0.25, r in [0, 6.0))
    double G_num[3][NRBIN] = {};
    double G_cnt[3][NRBIN] = {};
    double G_var[3] = {};
    double G_npairs = 0.0;
};

struct ISAgg {
    static constexpr int NRBIN = 24;
    double sum_dIS = 0.0;
    double frac_same_IS = 0.0, frac_loc_IS = 0.0, frac_ext_IS = 0.0;
    double sum_PAB_diff = 0.0, cnt_diff = 0.0;
    double rad_sum_dIS[NRBIN] = {}, rad_cnt_IS[NRBIN] = {};
    double sameIS_qT = 0.0, sameIS_qT2 = 0.0, sameIS_qiT = 0.0, sameIS_qiT2 = 0.0;
    double sameIS_dAB = 0.0, sameIS_dAB2 = 0.0, sameIS_di = 0.0, sameIS_di2 = 0.0;
    double sameIS_cnt = 0.0;
    double ismask_qT = 0.0, ismask_qT2 = 0.0, ismask_qiT = 0.0, ismask_qiT2 = 0.0;
    double ismask_Nkept = 0.0;
    int ismask_valid_pairs = 0;
    // Exact IS-subtracted vibrational overlap: dr_vib = (r^A - r_IS^A) - (r^B - r_IS^B)
    double vib_qT = 0.0, vib_qT2 = 0.0, vib_qiT = 0.0, vib_qiT2 = 0.0;
    double vib_dAB = 0.0, vib_dAB2 = 0.0, vib_di = 0.0, vib_di2 = 0.0;
    std::vector<double> Sk_vib;
};

struct Snapshot3D {
    std::vector<double> ux, uy, uz;
};

void analyze_parent_snapshot(
    const std::vector<Snapshot3D> &clones,
    const std::vector<Snapshot3D> *clones_tau,
    const Config &ref_cfg,
    double Delta_ref,
    double kappa_thresh,
    bool use_large_only,
    const std::vector<KShell> &kshells,
    bool do_sk,
    PairAgg &out)
{
    const int N = ref_cfg.N;
    const int Nc = (int)clones.size();
    const double L = ref_cfg.L;
    const double invL = ref_cfg.invL;
    const double r_excl_list[PairAgg::NMASK] = {-1.0, 0.0, 1.5, 2.5, 3.5};
    const double d_core_thresh2 = (kappa_thresh * kappa_thresh) * std::max(Delta_ref, 1e-12);
    const double two_aT2 = 2.0 * (1.5 * 1.5) * std::max(Delta_ref, 1e-12);
    const double two_a02 = 2.0 * (0.05 * 0.05); // fixed microscopic overlap width a0 = 0.05 sigma
    const double inv_sig1d = 1.0 / std::sqrt(std::max(Delta_ref / 3.0, 1e-12));

    std::vector<int> active;
    active.reserve(N);
    for (int i = 0; i < N; ++i)
        if (!use_large_only || ref_cfg.is_large[i]) active.push_back(i);
    const int Nsub = (int)active.size();

    if (clones_tau) {
        double msd_sum = 0.0;
        double fs_par_sum = 0.0;
        for (int c = 0; c < Nc; ++c) {
            fs_par_sum += compute_Fs(clones[c].ux, clones[c].uy, clones[c].uz,
                                     ref_cfg.ux, ref_cfg.uy, ref_cfg.uz, 7.0);
            double cmx = 0, cmy = 0, cmz = 0;
            for (int i = 0; i < N; ++i) {
                cmx += (*clones_tau)[c].ux[i] - clones[c].ux[i];
                cmy += (*clones_tau)[c].uy[i] - clones[c].uy[i];
                cmz += (*clones_tau)[c].uz[i] - clones[c].uz[i];
            }
            cmx /= N; cmy /= N; cmz /= N;
            double s = 0.0;
            for (int i : active) {
                double dx = ((*clones_tau)[c].ux[i] - clones[c].ux[i]) - cmx;
                double dy = ((*clones_tau)[c].uy[i] - clones[c].uy[i]) - cmy;
                double dz = ((*clones_tau)[c].uz[i] - clones[c].uz[i]) - cmz;
                s += dx*dx + dy*dy + dz*dz;
            }
            msd_sum += s / Nsub;
        }
        out.sum_Delta = msd_sum / Nc;
        out.sum_Fs_parent = fs_par_sum / Nc;
    }

    int nK = (int)kshells.size();
    if (do_sk) {
        out.Sk_m0.assign(nK, 0.0); out.Sk_m1.assign(nK, 0.0); out.Sk_m3.assign(nK, 0.0);
        out.Sk_d_m0.assign(nK, 0.0); out.Sk_d_m1.assign(nK, 0.0); out.Sk_d_m3.assign(nK, 0.0);
    }

    std::vector<double> d2_all(N), qT_all(N), q0_all(N);
    std::vector<int> core_list;
    int nPairs = 0, nDisj = 0, nSkPairs = 0;

    // Precompute 1D trig tables once per parent (depends ONLY on ref_cfg!)
    std::vector<double> cx, sx, cy, sy, cz, sz;
    if (do_sk) {
        cx.resize(Nsub * 7); sx.resize(Nsub * 7);
        cy.resize(Nsub * 7); sy.resize(Nsub * 7);
        cz.resize(Nsub * 7); sz.resize(Nsub * 7);
        double k1 = 2.0 * PI * invL;
        for (int idx = 0; idx < Nsub; ++idx) {
            int i = active[idx];
            double c1x = std::cos(k1 * ref_cfg.x[i]), s1x = std::sin(k1 * ref_cfg.x[i]);
            double c1y = std::cos(k1 * ref_cfg.y[i]), s1y = std::sin(k1 * ref_cfg.y[i]);
            double c1z = std::cos(k1 * ref_cfg.z[i]), s1z = std::sin(k1 * ref_cfg.z[i]);
            int b = idx * 7;
            cx[b] = 1; sx[b] = 0; cy[b] = 1; sy[b] = 0; cz[b] = 1; sz[b] = 0;
            for (int n = 1; n <= 6; ++n) {
                cx[b+n] = cx[b+n-1]*c1x - sx[b+n-1]*s1x; sx[b+n] = sx[b+n-1]*c1x + cx[b+n-1]*s1x;
                cy[b+n] = cy[b+n-1]*c1y - sy[b+n-1]*s1y; sy[b+n] = sy[b+n-1]*c1y + cy[b+n-1]*s1y;
                cz[b+n] = cz[b+n-1]*c1z - sz[b+n-1]*s1z; sz[b+n] = sz[b+n-1]*c1z + cz[b+n-1]*s1z;
            }
        }
    }

    for (int a = 0; a < Nc; ++a) {
        for (int b = a + 1; b < Nc; ++b) {
            nPairs++;
            bool is_disj = (b == a + 1 && (a % 2 == 0));
            if (is_disj) nDisj++;

            double cmx = 0, cmy = 0, cmz = 0;
            for (int i = 0; i < N; ++i) {
                cmx += clones[a].ux[i] - clones[b].ux[i];
                cmy += clones[a].uy[i] - clones[b].uy[i];
                cmz += clones[a].uz[i] - clones[b].uz[i];
            }
            cmx /= N; cmy /= N; cmz /= N;

            core_list.clear();
            for (int i = 0; i < N; ++i) {
                double dx = (clones[a].ux[i] - clones[b].ux[i]) - cmx;
                double dy = (clones[a].uy[i] - clones[b].uy[i]) - cmy;
                double dz = (clones[a].uz[i] - clones[b].uz[i]) - cmz;
                double d2 = dx*dx + dy*dy + dz*dz;
                d2_all[i] = d2;
                qT_all[i] = std::exp(-d2 / two_aT2);
                q0_all[i] = std::exp(-d2 / two_a02);
                if (d2 > d_core_thresh2) core_list.push_back(i);
                if (is_disj && (!use_large_only || ref_cfg.is_large[i])) {
                    double u[3] = {std::fabs(dx) * inv_sig1d, std::fabs(dy) * inv_sig1d, std::fabs(dz) * inv_sig1d};
                    for (int dir = 0; dir < 3; ++dir) {
                        int hb = int(u[dir] / 0.2);
                        if (hb >= 0 && hb < PairAgg::NVH) out.vh_hist[hb] += 1.0;
                        out.vh_cnt += 1.0;
                    }
                }
            }

            out.m_fdef_core += double(core_list.size()) / N;
            if (core_list.empty()) out.m_zero_def_frac += 1.0;

            int ncore = (int)core_list.size();
            if (ncore > 0 && ncore <= 600) {
                std::vector<int> vis(ncore, 0);
                int nclus = 0;
                for (int c0 = 0; c0 < ncore; ++c0) {
                    if (vis[c0]) continue;
                    nclus++;
                    std::vector<int> q;
                    q.push_back(c0); vis[c0] = 1;
                    size_t hq = 0;
                    while (hq < q.size()) {
                        int u = core_list[q[hq++]];
                        for (int c1 = 0; c1 < ncore; ++c1) {
                            if (vis[c1]) continue;
                            int v = core_list[c1];
                            double dx = min_img(ref_cfg.x[u] - ref_cfg.x[v], L, invL);
                            double dy = min_img(ref_cfg.y[u] - ref_cfg.y[v], L, invL);
                            double dz = min_img(ref_cfg.z[u] - ref_cfg.z[v], L, invL);
                            if (dx*dx + dy*dy + dz*dz < 1.6 * 1.6) { vis[c1] = 1; q.push_back(c1); }
                        }
                    }
                }
                out.m_nclusters += nclus;
                out.m_clus_size += double(ncore) / nclus;
            } else if (ncore > 600) {
                out.m_nclusters += 1.0;
                out.m_clus_size += double(ncore);
            }

            std::vector<double> min_r2_core;
            if (!core_list.empty()) {
                min_r2_core.assign(N, 1e9);
                if (core_list.size() <= 150) {
                    for (int i = 0; i < N; ++i) {
                        double xi = ref_cfg.x[i], yi = ref_cfg.y[i], zi = ref_cfg.z[i];
                        double best = 1e9;
                        for (int c : core_list) {
                            double dx = min_img(xi - ref_cfg.x[c], L, invL);
                            double dy = min_img(yi - ref_cfg.y[c], L, invL);
                            double dz = min_img(zi - ref_cfg.z[c], L, invL);
                            double r2 = dx*dx + dy*dy + dz*dz;
                            if (r2 < best) best = r2;
                        }
                        min_r2_core[i] = best;
                    }
                } else {
                    double max_r = 3.6, max_r2 = max_r * max_r;
                    int nc_rad = std::max(1, int(std::ceil(max_r / ref_cfg.cell_size)));
                    int lim = std::min(nc_rad, ref_cfg.ncell / 2);
                    for (int c : core_list) {
                        min_r2_core[c] = 0.0;
                        int cx0 = std::min(ref_cfg.ncell - 1, std::max(0, int(ref_cfg.x[c] / ref_cfg.cell_size)));
                        int cy0 = std::min(ref_cfg.ncell - 1, std::max(0, int(ref_cfg.y[c] / ref_cfg.cell_size)));
                        int cz0 = std::min(ref_cfg.ncell - 1, std::max(0, int(ref_cfg.z[c] / ref_cfg.cell_size)));
                        for (int dx = -lim; dx <= lim; ++dx) {
                            int cx = (cx0 + dx + ref_cfg.ncell) % ref_cfg.ncell;
                            for (int dy = -lim; dy <= lim; ++dy) {
                                int cy = (cy0 + dy + ref_cfg.ncell) % ref_cfg.ncell;
                                for (int dz = -lim; dz <= lim; ++dz) {
                                    int cz = (cz0 + dz + ref_cfg.ncell) % ref_cfg.ncell;
                                    int cell = (cx * ref_cfg.ncell + cy) * ref_cfg.ncell + cz;
                                    for (int j = ref_cfg.head[cell]; j != -1; j = ref_cfg.next[j]) {
                                        double ddx = min_img(ref_cfg.x[j] - ref_cfg.x[c], L, invL);
                                        double ddy = min_img(ref_cfg.y[j] - ref_cfg.y[c], L, invL);
                                        double ddz = min_img(ref_cfg.z[j] - ref_cfg.z[c], L, invL);
                                        double r2 = ddx*ddx + ddy*ddy + ddz*ddz;
                                        if (r2 < min_r2_core[j] && r2 < max_r2) min_r2_core[j] = r2;
                                    }
                                }
                            }
                        }
                    }
                }
                if (is_disj && core_list.size() <= 150) {
                    for (int i : active) {
                        int bin = int(std::sqrt(min_r2_core[i]) / 0.25);
                        if (bin >= 0 && bin < PairAgg::NRBIN) {
                            out.rad_sum_d[bin] += d2_all[i];
                            out.rad_cnt[bin] += 1.0;
                        }
                    }
                }
            }

            double mean_qT_m[PairAgg::NMASK] = {}, mean_d_m[PairAgg::NMASK] = {};
            double var_qT_m[PairAgg::NMASK] = {}, var_d_m[PairAgg::NMASK] = {};
            int kept_cnt[PairAgg::NMASK] = {};

            for (int m = 0; m < PairAgg::NMASK; ++m) {
                double re2 = (r_excl_list[m] < 0.0) ? -1.0 : (r_excl_list[m] * r_excl_list[m] + 1e-12);
                double sd = 0, sd2 = 0, sqT = 0, sqT2 = 0, sq0 = 0, sq02 = 0;
                int cnt = 0;
                for (int i : active) {
                    bool excl = false;
                    if (m > 0 && !core_list.empty()) {
                        excl = (m == 1) ? (d2_all[i] > d_core_thresh2) : (min_r2_core[i] <= re2);
                    }
                    if (excl) continue;
                    cnt++;
                    double d = d2_all[i], qt = qT_all[i], q0 = q0_all[i];
                    sd += d; sd2 += d*d; sqT += qt; sqT2 += qt*qt; sq0 += q0; sq02 += q0*q0;
                }
                kept_cnt[m] = cnt;
                if (cnt >= 10) {
                    double md = sd / cnt, mqt = sqT / cnt, mq0 = sq0 / cnt;
                    mean_qT_m[m] = mqt; mean_d_m[m] = md;
                    var_qT_m[m] = std::max(0.0, sqT2 / cnt - mqt * mqt);
                    var_d_m[m] = std::max(0.0, sd2 / cnt - md * md);

                    out.m_dAB[m] += md; out.m_dAB2[m] += md*md;
                    out.m_di[m] += md;  out.m_di2[m] += sd2 / cnt;
                    out.m_qT[m] += mqt; out.m_qT2[m] += mqt*mqt;
                    out.m_qiT[m] += mqt; out.m_qiT2[m] += sqT2 / cnt;
                    out.m_q0[m] += mq0; out.m_q02[m] += mq0*mq0;
                    out.m_qi0[m] += mq0; out.m_qi02[m] += sq02 / cnt;
                    out.m_Nkept[m] += cnt;
                    out.m_valid_pairs[m]++;
                    if (is_disj) {
                        out.dj_qT[m] += mqt; out.dj_qT2[m] += mqt*mqt;
                        out.dj_qiT[m] += mqt; out.dj_qiT2[m] += sqT2 / cnt;
                        out.dj_dAB[m] += md; out.dj_dAB2[m] += md*md;
                        out.dj_di[m] += md;  out.dj_di2[m] += sd2 / cnt;
                        out.dj_valid_pairs[m]++;
                    }
                }
            }

            if (do_sk && is_disj) {
                nSkPairs++;
                const int m_idx[3] = {0, 1, 3};
                std::vector<uint8_t> keep0(Nsub, 1), keep1(Nsub, 1), keep3(Nsub, 1);
                if (!core_list.empty()) {
                    double re3 = 2.5 * 2.5 + 1e-12;
                    for (int idx = 0; idx < Nsub; ++idx) {
                        int i = active[idx];
                        if (d2_all[i] > d_core_thresh2) keep1[idx] = 0;
                        if (min_r2_core[i] <= re3) keep3[idx] = 0;
                    }
                }
                const uint8_t *kptrs[3] = {keep0.data(), keep1.data(), keep3.data()};
                std::vector<double> *sk_q[3] = {&out.Sk_m0, &out.Sk_m1, &out.Sk_m3};
                std::vector<double> *sk_d[3] = {&out.Sk_d_m0, &out.Sk_d_m1, &out.Sk_d_m3};

                for (int s = 0; s < nK; ++s) {
                    const auto &sh = kshells[s];
                    int nv = (int)sh.nx.size();
                    double acc_q[3] = {}, acc_d[3] = {};
                    for (int iv = 0; iv < nv; ++iv) {
                        int nx = sh.nx[iv], ny = sh.ny[iv], nz = sh.nz[iv];
                        int ay = std::abs(ny), az = std::abs(nz);
                        double sgny = (ny < 0) ? -1.0 : 1.0, sgnz = (nz < 0) ? -1.0 : 1.0;
                        double rq[3] = {}, iq_v[3] = {}, rd[3] = {}, id_v[3] = {}, rm[3] = {}, im[3] = {};
                        for (int idx = 0; idx < Nsub; ++idx) {
                            int bb = idx * 7;
                            double c_x = cx[bb+nx], s_x = sx[bb+nx];
                            double c_y = cy[bb+ay], s_y = sgny * sy[bb+ay];
                            double c_z = cz[bb+az], s_z = sgnz * sz[bb+az];
                            double c_xy = c_x*c_y - s_x*s_y, s_xy = c_x*s_y + s_x*c_y;
                            double ck = c_xy*c_z - s_xy*s_z, sk = c_xy*s_z + s_xy*c_z;
                            int i = active[idx];
                            double qval = qT_all[i], dval = d2_all[i];
                            for (int t = 0; t < 3; ++t) {
                                if (!kptrs[t][idx]) continue;
                                int ml = m_idx[t];
                                double dq = qval - mean_qT_m[ml], dd = dval - mean_d_m[ml];
                                rq[t] += dq*ck; iq_v[t] += dq*sk;
                                rd[t] += dd*ck; id_v[t] += dd*sk;
                                rm[t] += ck;    im[t] += sk;
                            }
                        }
                        for (int t = 0; t < 3; ++t) {
                            int ml = m_idx[t], cnt = kept_cnt[ml];
                            if (cnt >= 10 && var_qT_m[ml] > 1e-18) {
                                double smask = (rm[t]*rm[t] + im[t]*im[t]) / double(cnt);
                                double denom = double(cnt) * var_qT_m[ml] * (double(cnt)/(cnt-1)) * std::max(0.1, 1.0 - smask/cnt);
                                acc_q[t] += (rq[t]*rq[t] + iq_v[t]*iq_v[t]) / denom;
                            }
                            if (cnt >= 10 && var_d_m[ml] > 1e-24) {
                                double smask = (rm[t]*rm[t] + im[t]*im[t]) / double(cnt);
                                double denom = double(cnt) * var_d_m[ml] * (double(cnt)/(cnt-1)) * std::max(0.1, 1.0 - smask/cnt);
                                acc_d[t] += (rd[t]*rd[t] + id_v[t]*id_v[t]) / denom;
                            }
                        }
                    }
                    for (int t = 0; t < 3; ++t) {
                        (*sk_q[t])[s] += acc_q[t] / nv;
                        (*sk_d[t])[s] += acc_d[t] / nv;
                    }
                }

                // Real-space connected correlation G_qT(r) for m=0, 1, 3 (exact for Nsub<=1000, strided anchors for larger N)
                int stride = std::max(1, Nsub / 800);
                out.G_npairs += 1.0;
                for (int t = 0; t < 3; ++t) out.G_var[t] += var_qT_m[m_idx[t]];
                for (int i0 = 0; i0 < Nsub; i0 += stride) {
                    int pi = active[i0];
                    double xi = ref_cfg.x[pi], yi = ref_cfg.y[pi], zi = ref_cfg.z[pi];
                    double qi = qT_all[pi];
                    double dqi[3] = {qi - mean_qT_m[0], qi - mean_qT_m[1], qi - mean_qT_m[3]};
                    for (int j0 = i0 + 1; j0 < Nsub; ++j0) {
                        int pj = active[j0];
                        double dx = min_img(xi - ref_cfg.x[pj], L, invL);
                        double dy = min_img(yi - ref_cfg.y[pj], L, invL);
                        double dz = min_img(zi - ref_cfg.z[pj], L, invL);
                        double r2 = dx*dx + dy*dy + dz*dz;
                        if (r2 >= 36.0) continue;
                        int rb = int(std::sqrt(r2) / 0.25);
                        if (rb < 0 || rb >= PairAgg::NRBIN) continue;
                        double qj = qT_all[pj];
                        for (int t = 0; t < 3; ++t) {
                            if (kptrs[t][i0] && kptrs[t][j0]) {
                                out.G_num[t][rb] += dqi[t] * (qj - mean_qT_m[m_idx[t]]);
                                out.G_cnt[t][rb] += 1.0;
                            }
                        }
                    }
                }
            }
        }
    }

    if (nPairs > 0) {
        double invP = 1.0 / nPairs;
        out.m_fdef_core *= invP; out.m_nclusters *= invP;
        out.m_clus_size *= invP; out.m_zero_def_frac *= invP;
        for (int m = 0; m < PairAgg::NMASK; ++m) {
            if (out.m_valid_pairs[m] > 0) {
                double iv = 1.0 / out.m_valid_pairs[m];
                out.m_dAB[m] *= iv; out.m_dAB2[m] *= iv;
                out.m_di[m] *= iv;  out.m_di2[m] *= iv;
                out.m_qT[m] *= iv;  out.m_qT2[m] *= iv;
                out.m_qiT[m] *= iv; out.m_qiT2[m] *= iv;
                out.m_q0[m] *= iv;  out.m_q02[m] *= iv;
                out.m_qi0[m] *= iv; out.m_qi02[m] *= iv;
                out.m_Nkept[m] *= iv;
            }
        }
    }
    for (int m = 0; m < PairAgg::NMASK; ++m) {
        if (out.dj_valid_pairs[m] > 0) {
            double ivd = 1.0 / out.dj_valid_pairs[m];
            out.dj_qT[m] *= ivd;  out.dj_qT2[m] *= ivd;
            out.dj_qiT[m] *= ivd; out.dj_qiT2[m] *= ivd;
            out.dj_dAB[m] *= ivd; out.dj_dAB2[m] *= ivd;
            out.dj_di[m] *= ivd;  out.dj_di2[m] *= ivd;
        }
    }
    if (do_sk && nSkPairs > 0) {
        double invS = 1.0 / nSkPairs;
        for (int s = 0; s < nK; ++s) {
            out.Sk_m0[s] *= invS; out.Sk_m1[s] *= invS; out.Sk_m3[s] *= invS;
            out.Sk_d_m0[s] *= invS; out.Sk_d_m1[s] *= invS; out.Sk_d_m3[s] *= invS;
        }
    }
}

template <typename Func>
std::pair<double, double> jackknife(int Ns, Func f) {
    double full = f(-1);
    if (Ns <= 1) return {full, 0.0};
    std::vector<double> vals(Ns);
    double mean = 0.0;
    for (int s = 0; s < Ns; ++s) { vals[s] = f(s); mean += vals[s]; }
    mean /= Ns;
    double var = 0.0;
    for (int s = 0; s < Ns; ++s) { double d = vals[s] - mean; var += d * d; }
    return {full, std::sqrt(double(Ns - 1) / double(Ns) * var)};
}

void run_production(const SimParams &P,
                    const std::vector<double> &T_list,
                    const std::vector<double> &tw_list,
                    double kappa_thresh,
                    bool use_large_only,
                    const std::string &out_prefix,
                    bool save_is_analysis,
                    bool dump_raw_sample,
                    bool stepwise_cool)
{
    double t_start = omp_get_wtime();
    int nT = (int)T_list.size();
    int nW = (int)tw_list.size();
    double tau_msd = P.tau_msd;

    Config tmp_cfg;
    tmp_cfg.init_diameters(P.N, P.model, P.rho, P.phi, P.eta, P.ratio);
    auto kshells = build_k_shells(tmp_cfg.L);
    int nK = (int)kshells.size();

    int nthreads = omp_get_max_threads();
    std::cout << "=== PRODUCTION: model=" << (P.model == ModelType::IPL12 ? "IPL12" : "WCA")
              << " N=" << P.N << " L=" << tmp_cfg.L
              << " Tg=" << P.Tg << " Ns=" << P.Ns << " Nc=" << P.Nc
              << " dt=" << P.dt << " tau_T=" << P.tau_T
              << " eq=" << P.eq_cycles << " harv=" << P.harvest_cycles
              << " kappa=" << kappa_thresh << " large_only=" << use_large_only
              << " threads=" << nthreads << " ===\n" << std::flush;

    // Step 1: Harvest Ns independent equilibrated parent configurations across `nthreads` independent Markov chains!
    std::vector<Config> parents(P.Ns);
    std::vector<double> parent_u(P.Ns, 0.0), parent_Fs_harv(P.Ns, 0.0);
    double t_eq0 = omp_get_wtime();
    int nchains = std::min(nthreads, P.Ns);

    #pragma omp parallel for num_threads(nchains) schedule(static)
    for (int ch = 0; ch < nchains; ++ch) {
        // Indices assigned to chain ch
        std::vector<int> my_idx;
        for (int s = ch; s < P.Ns; s += nchains) my_idx.push_back(s);
        std::mt19937_64 rng(P.seed + uint64_t(ch) * 999983ULL + uint64_t(P.N) * 7919ULL);

        Config cur;
        cur.init_diameters(P.N, P.model, P.rho, P.phi, P.eta, P.ratio);
        cur.init_lattice_and_melt(rng);
        double T_melt = std::max(0.5, 2.5 * P.Tg);
        cur.init_velocities(T_melt, rng);
        cur.compute_forces(true);
        double asw = 0.0;
        for (int c = 0; c < 150; ++c) cur.hybrid_swap_cycle(T_melt, P.dt_eq, 20, rng, asw);
        for (int c = 0; c < 250; ++c) {
            double Tcur = T_melt * std::pow(P.Tg / T_melt, double(c + 1) / 250.0);
            cur.hybrid_swap_cycle(Tcur, P.dt_eq, 20, rng, asw);
        }
        cur.sync_unwrapped_to_wrapped();
        cur.init_velocities(P.Tg, rng);
        cur.compute_forces(true);
        std::vector<double> ux_start = cur.ux, uy_start = cur.uy, uz_start = cur.uz;
        for (int c = 0; c < P.eq_cycles; ++c) cur.hybrid_swap_cycle(P.Tg, P.dt_eq, 35, rng, asw);
        double fs_eq = compute_Fs(cur.ux, cur.uy, cur.uz, ux_start, uy_start, uz_start, 7.0);

        for (size_t k = 0; k < my_idx.size(); ++k) {
            int s = my_idx[k];
            double fs_sep = fs_eq;
            if (k > 0) {
                std::vector<double> ux_prev = cur.ux, uy_prev = cur.uy, uz_prev = cur.uz;
                for (int c = 0; c < P.harvest_cycles; ++c) cur.hybrid_swap_cycle(P.Tg, P.dt_eq, 35, rng, asw);
                fs_sep = compute_Fs(cur.ux, cur.uy, cur.uz, ux_prev, uy_prev, uz_prev, 7.0);
            }
            Config snap = cur;
            snap.sync_unwrapped_to_wrapped();
            snap.verlet_valid = false;
            snap.build_cells(snap.rc_max); // for fast halo neighbor lookup
            parent_u[s] = snap.compute_forces(false) / P.N;
            parent_Fs_harv[s] = fs_sep;
            parents[s] = std::move(snap);
        }
    }
    double t_eq1 = omp_get_wtime();
    double mean_u = 0.0, mean_fs_h = 0.0;
    for (int s = 0; s < P.Ns; ++s) { mean_u += parent_u[s]; mean_fs_h += parent_Fs_harv[s]; }
    mean_u /= P.Ns; mean_fs_h /= P.Ns;
    std::cout << "  Parents equilibrated in " << std::fixed << std::setprecision(2) << (t_eq1 - t_eq0)
              << "s | u_parent=" << std::setprecision(5) << mean_u
              << " mean_Fs_harvest=" << std::setprecision(4) << mean_fs_h << "\n" << std::flush;

    // Step 2: Quick deterministic Delta_ref(T) from first 4 parents (takes ~1-2s!)
    std::vector<double> Delta_ref_T(nT, 0.0);
    {
        int nPilot = std::min(4, P.Ns);
        std::vector<std::vector<double>> pilot_D(nT, std::vector<double>(nPilot, 0.0));
        #pragma omp parallel for schedule(dynamic)
        for (int sp = 0; sp < nPilot; ++sp) {
            std::mt19937_64 rng(P.seed + 777777ULL + sp * 10007ULL);
            for (int ti = 0; ti < nT; ++ti) {
                Config cl = parents[sp];
                cl.init_velocities(P.Tg, rng);
                cl.compute_forces(false);
                int n_cool = int(std::round(std::min(200.0, tw_list.back()) / P.dt));
                for (int st = 0; st < n_cool; ++st) cl.md_step(P.dt, T_list[ti], P.tau_T, P.thermo, rng, false);
                std::vector<double> ux0 = cl.ux, uy0 = cl.uy, uz0 = cl.uz;
                int n_tau = int(std::round(tau_msd / P.dt));
                for (int st = 0; st < n_tau; ++st) cl.md_step(P.dt, T_list[ti], P.tau_T, P.thermo, rng, false);
                double cmx = 0, cmy = 0, cmz = 0;
                for (int i = 0; i < P.N; ++i) {
                    cmx += cl.ux[i] - ux0[i]; cmy += cl.uy[i] - uy0[i]; cmz += cl.uz[i] - uz0[i];
                }
                cmx /= P.N; cmy /= P.N; cmz /= P.N;
                double ssum = 0.0; int cnt = 0;
                for (int i = 0; i < P.N; ++i) {
                    if (use_large_only && !parents[sp].is_large[i]) continue;
                    double dx = (cl.ux[i] - ux0[i]) - cmx;
                    double dy = (cl.uy[i] - uy0[i]) - cmy;
                    double dz = (cl.uz[i] - uz0[i]) - cmz;
                    ssum += dx*dx + dy*dy + dz*dz; cnt++;
                }
                pilot_D[ti][sp] = ssum / cnt;
            }
        }
        std::cout << "  Pilot Delta_ref(T):";
        for (int ti = 0; ti < nT; ++ti) {
            double avg = 0.0;
            for (int sp = 0; sp < nPilot; ++sp) avg += pilot_D[ti][sp];
            Delta_ref_T[ti] = avg / nPilot;
            std::cout << " T=" << T_list[ti] << "->" << std::scientific << std::setprecision(3) << Delta_ref_T[ti];
        }
        std::cout << std::fixed << "\n" << std::flush;
    }

    // Step 3: Clone cooling, monitoring, masking & IS analysis across all Ns parents in parallel
    std::vector<std::vector<std::vector<PairAgg>>> all_aggs(
        nT, std::vector<std::vector<PairAgg>>(nW, std::vector<PairAgg>(P.Ns)));
    std::vector<std::vector<ISAgg>> is_aggs(nT, std::vector<ISAgg>(P.Ns));
    std::vector<double> parent_Fs_incage(P.Ns, 0.0);

    #pragma omp parallel for schedule(dynamic)
    for (int s = 0; s < P.Ns; ++s) {
        std::mt19937_64 rng(P.seed + uint64_t(s) * 1000003ULL + 424242ULL);
        const Config &parent = parents[s];

        std::vector<Config> base_clones(P.Nc, parent);
        double fs_sum = 0.0;
        int n_incage = int(std::round(P.t_in_cage / P.dt));
        for (int c = 0; c < P.Nc; ++c) {
            base_clones[c].init_velocities(P.Tg, rng);
            base_clones[c].compute_forces(false);
            for (int st = 0; st < n_incage; ++st)
                base_clones[c].md_step(P.dt, P.Tg, P.tau_T, P.thermo, rng, false);
            fs_sum += compute_Fs(base_clones[c].ux, base_clones[c].uy, base_clones[c].uz,
                                 parent.ux, parent.uy, parent.uz, 7.0);
        }
        parent_Fs_incage[s] = fs_sum / P.Nc;

        std::vector<int> step_tw(nW), step_tw_tau(nW);
        int max_step = 0;
        for (int wi = 0; wi < nW; ++wi) {
            step_tw[wi] = int(std::round(tw_list[wi] / P.dt));
            step_tw_tau[wi] = int(std::round((tw_list[wi] + tau_msd) / P.dt));
            max_step = std::max(max_step, step_tw_tau[wi]);
        }

        // If stepwise_cool, maintain running clones across descending T_list!
        std::vector<Config> running_clones = base_clones;

        for (int ti = 0; ti < nT; ++ti) {
            double T_targ = T_list[ti];
            std::vector<std::vector<Snapshot3D>> snap_tw(nW, std::vector<Snapshot3D>(P.Nc));
            std::vector<std::vector<Snapshot3D>> snap_tw_tau(nW, std::vector<Snapshot3D>(P.Nc));
            std::vector<Snapshot3D> snap_IS;
            bool do_is_here = save_is_analysis && (ti == nT - 1 || !stepwise_cool);
            if (do_is_here) snap_IS.resize(P.Nc);

            for (int c = 0; c < P.Nc; ++c) {
                Config cl = stepwise_cool ? running_clones[c] : base_clones[c];
                cl.compute_forces(false);
                for (int st = 1; st <= max_step; ++st) {
                    cl.md_step(P.dt, T_targ, P.tau_T, P.thermo, rng, false);
                    for (int wi = 0; wi < nW; ++wi) {
                        if (st == step_tw[wi]) snap_tw[wi][c] = {cl.ux, cl.uy, cl.uz};
                        if (st == step_tw_tau[wi]) snap_tw_tau[wi][c] = {cl.ux, cl.uy, cl.uz};
                    }
                }
                if (stepwise_cool) running_clones[c] = cl;
                if (do_is_here) {
                    cl.minimize_fire(1e-8, 6000);
                    snap_IS[c] = {cl.ux, cl.uy, cl.uz};
                }
            }

            // Optionally dump raw coordinates of s==0..3 at lowest T (ti == nT-1) for independent verification!
            if (dump_raw_sample && s < 4 && ti == nT - 1) {
                #pragma omp critical
                {
                    std::string rname = out_prefix + "_raw_s" + std::to_string(s) + ".bin";
                    std::ofstream fraw(rname, std::ios::binary);
                    int32_t hdr[4] = {P.N, P.Nc, save_is_analysis ? 1 : 0, 0};
                    double meta[3] = {parent.L, T_targ, Delta_ref_T[ti]};
                    fraw.write((char*)hdr, sizeof(hdr));
                    fraw.write((char*)meta, sizeof(meta));
                    fraw.write((char*)parent.x.data(), P.N * sizeof(double));
                    fraw.write((char*)parent.y.data(), P.N * sizeof(double));
                    fraw.write((char*)parent.z.data(), P.N * sizeof(double));
                    fraw.write((char*)parent.sig.data(), P.N * sizeof(double));
                    fraw.write((char*)parent.is_large.data(), P.N * sizeof(int));
                    for (int c = 0; c < P.Nc; ++c) {
                        fraw.write((char*)snap_tw[nW-1][c].ux.data(), P.N * sizeof(double));
                        fraw.write((char*)snap_tw[nW-1][c].uy.data(), P.N * sizeof(double));
                        fraw.write((char*)snap_tw[nW-1][c].uz.data(), P.N * sizeof(double));
                    }
                    if (save_is_analysis) {
                        for (int c = 0; c < P.Nc; ++c) {
                            fraw.write((char*)snap_IS[c].ux.data(), P.N * sizeof(double));
                            fraw.write((char*)snap_IS[c].uy.data(), P.N * sizeof(double));
                            fraw.write((char*)snap_IS[c].uz.data(), P.N * sizeof(double));
                        }
                    }
                }
            }

            for (int wi = 0; wi < nW; ++wi) {
                bool do_sk = (wi == nW - 1 || wi == 0 || wi == nW / 2);
                analyze_parent_snapshot(snap_tw[wi], &snap_tw_tau[wi], parent,
                                        Delta_ref_T[ti], kappa_thresh, use_large_only,
                                        kshells, do_sk, all_aggs[ti][wi][s]);
            }

            if (do_is_here) {
                ISAgg &isa = is_aggs[ti][s];
                std::vector<int> active;
                for (int i = 0; i < P.N; ++i)
                    if (!use_large_only || parent.is_large[i]) active.push_back(i);
                int Nsub = (int)active.size();
                double two_aT2 = 2.0 * (1.5 * 1.5) * std::max(Delta_ref_T[ti], 1e-12);
                int nPairs = 0;
                const auto &th_snaps = snap_tw[nW - 1];

                for (int a = 0; a < P.Nc; ++a) {
                    for (int b = a + 1; b < P.Nc; ++b) {
                        nPairs++;
                        double cmx = 0, cmy = 0, cmz = 0;
                        for (int i = 0; i < P.N; ++i) {
                            cmx += snap_IS[a].ux[i] - snap_IS[b].ux[i];
                            cmy += snap_IS[a].uy[i] - snap_IS[b].uy[i];
                            cmz += snap_IS[a].uz[i] - snap_IS[b].uz[i];
                        }
                        cmx /= P.N; cmy /= P.N; cmz /= P.N;

                        double s2 = 0, s4 = 0, max_d2 = 0;
                        int max_idx = 0;
                        std::vector<double> d2_is(P.N);
                        std::vector<int> is_cores;
                        for (int i = 0; i < P.N; ++i) {
                            double dx = (snap_IS[a].ux[i] - snap_IS[b].ux[i]) - cmx;
                            double dy = (snap_IS[a].uy[i] - snap_IS[b].uy[i]) - cmy;
                            double dz = (snap_IS[a].uz[i] - snap_IS[b].uz[i]) - cmz;
                            double d2 = dx*dx + dy*dy + dz*dz;
                            d2_is[i] = d2;
                            s2 += d2; s4 += d2*d2;
                            if (d2 > max_d2) { max_d2 = d2; max_idx = i; }
                            if (d2 > 0.05 * 0.05) is_cores.push_back(i);
                        }
                        double dIS = s2 / P.N;
                        double PAB = (s4 > 1e-30) ? (s2 * s2 / s4) : 0.0;
                        isa.sum_dIS += dIS;
                        bool same_is = (dIS < 1e-8);
                        if (same_is) {
                            isa.frac_same_IS += 1.0;
                        } else {
                            isa.cnt_diff += 1.0;
                            isa.sum_PAB_diff += PAB;
                            if (PAB < 0.05 * P.N) {
                                isa.frac_loc_IS += 1.0;
                                for (int i = 0; i < P.N; ++i) {
                                    double dx = min_img(parent.x[i] - parent.x[max_idx], parent.L, parent.invL);
                                    double dy = min_img(parent.y[i] - parent.y[max_idx], parent.L, parent.invL);
                                    double dz = min_img(parent.z[i] - parent.z[max_idx], parent.L, parent.invL);
                                    int bin = int(std::sqrt(dx*dx + dy*dy + dz*dz) / 0.25);
                                    if (bin >= 0 && bin < ISAgg::NRBIN) {
                                        isa.rad_sum_dIS[bin] += d2_is[i];
                                        isa.rad_cnt_IS[bin] += 1.0;
                                    }
                                }
                            } else {
                                isa.frac_ext_IS += 1.0;
                            }
                        }

                        double tcmx = 0, tcmy = 0, tcmz = 0;
                        for (int i = 0; i < P.N; ++i) {
                            tcmx += th_snaps[a].ux[i] - th_snaps[b].ux[i];
                            tcmy += th_snaps[a].uy[i] - th_snaps[b].uy[i];
                            tcmz += th_snaps[a].uz[i] - th_snaps[b].uz[i];
                        }
                        tcmx /= P.N; tcmy /= P.N; tcmz /= P.N;

                        if (same_is) {
                            double sd = 0, sd2 = 0, sq = 0, sq2 = 0;
                            for (int i : active) {
                                double dx = (th_snaps[a].ux[i] - th_snaps[b].ux[i]) - tcmx;
                                double dy = (th_snaps[a].uy[i] - th_snaps[b].uy[i]) - tcmy;
                                double dz = (th_snaps[a].uz[i] - th_snaps[b].uz[i]) - tcmz;
                                double d2 = dx*dx + dy*dy + dz*dz;
                                double q = std::exp(-d2 / two_aT2);
                                sd += d2; sd2 += d2*d2; sq += q; sq2 += q*q;
                            }
                            double md = sd / Nsub, mq = sq / Nsub;
                            isa.sameIS_dAB += md; isa.sameIS_dAB2 += md*md;
                            isa.sameIS_di += md;  isa.sameIS_di2 += sd2 / Nsub;
                            isa.sameIS_qT += mq;  isa.sameIS_qT2 += mq*mq;
                            isa.sameIS_qiT += mq; isa.sameIS_qiT2 += sq2 / Nsub;
                            isa.sameIS_cnt += 1.0;
                        }

                        double sq = 0, sq2 = 0; int kept = 0;
                        for (int i : active) {
                            bool excl = false;
                            if (!is_cores.empty() && is_cores.size() < size_t(P.N / 2)) {
                                double xi = parent.x[i], yi = parent.y[i], zi = parent.z[i];
                                for (int c_idx : is_cores) {
                                    double dx = min_img(xi - parent.x[c_idx], parent.L, parent.invL);
                                    double dy = min_img(yi - parent.y[c_idx], parent.L, parent.invL);
                                    double dz = min_img(zi - parent.z[c_idx], parent.L, parent.invL);
                                    if (dx*dx + dy*dy + dz*dz <= 2.5 * 2.5) { excl = true; break; }
                                }
                            } else if (is_cores.size() >= size_t(P.N / 2)) {
                                excl = false; // don't wipe whole box if extended
                            }
                            if (excl) continue;
                            double dx = (th_snaps[a].ux[i] - th_snaps[b].ux[i]) - tcmx;
                            double dy = (th_snaps[a].uy[i] - th_snaps[b].uy[i]) - tcmy;
                            double dz = (th_snaps[a].uz[i] - th_snaps[b].uz[i]) - tcmz;
                            double d2 = dx*dx + dy*dy + dz*dz;
                            double q = std::exp(-d2 / two_aT2);
                            sq += q; sq2 += q*q; kept++;
                        }
                        // Exact IS-subtracted vibrational relative displacement:
                        // dr_vib_i = (r^A - r_IS^A) - (r^B - r_IS^B) = (r^A - r^B) - (r_IS^A - r_IS^B)
                        {
                            double svd = 0, svd2 = 0, svq = 0, svq2 = 0;
                            for (int i : active) {
                                double dx = ((th_snaps[a].ux[i] - th_snaps[b].ux[i]) - tcmx)
                                          - ((snap_IS[a].ux[i]  - snap_IS[b].ux[i])  - cmx);
                                double dy = ((th_snaps[a].uy[i] - th_snaps[b].uy[i]) - tcmy)
                                          - ((snap_IS[a].uy[i]  - snap_IS[b].uy[i])  - cmy);
                                double dz = ((th_snaps[a].uz[i] - th_snaps[b].uz[i]) - tcmz)
                                          - ((snap_IS[a].uz[i]  - snap_IS[b].uz[i])  - cmz);
                                double d2 = dx*dx + dy*dy + dz*dz;
                                double q = std::exp(-d2 / two_aT2);
                                svd += d2; svd2 += d2*d2; svq += q; svq2 += q*q;
                            }
                            double md = svd / Nsub, mq = svq / Nsub;
                            isa.vib_dAB += md; isa.vib_dAB2 += md*md;
                            isa.vib_di += md;  isa.vib_di2 += svd2 / Nsub;
                            isa.vib_qT += mq;  isa.vib_qT2 += mq*mq;
                            isa.vib_qiT += mq; isa.vib_qiT2 += svq2 / Nsub;
                        }

                        if (kept >= 10) {
                            double mq = sq / kept;
                            isa.ismask_qT += mq; isa.ismask_qT2 += mq*mq;
                            isa.ismask_qiT += mq; isa.ismask_qiT2 += sq2 / kept;
                            isa.ismask_Nkept += kept;
                            isa.ismask_valid_pairs++;
                        }
                    }
                }
                if (nPairs > 0) {
                    double invP = 1.0 / nPairs;
                    isa.sum_dIS *= invP; isa.frac_same_IS *= invP;
                    isa.frac_loc_IS *= invP; isa.frac_ext_IS *= invP;
                    isa.vib_dAB *= invP; isa.vib_dAB2 *= invP;
                    isa.vib_di *= invP;  isa.vib_di2 *= invP;
                    isa.vib_qT *= invP;  isa.vib_qT2 *= invP;
                    isa.vib_qiT *= invP; isa.vib_qiT2 *= invP;
                }
                if (isa.ismask_valid_pairs > 0) {
                    double iv = 1.0 / isa.ismask_valid_pairs;
                    isa.ismask_qT *= iv; isa.ismask_qT2 *= iv;
                    isa.ismask_qiT *= iv; isa.ismask_qiT2 *= iv;
                    isa.ismask_Nkept *= iv;
                }
            }
        }
    }

    // Write CSV outputs with exact jackknife error bars over independent parents
    double mean_Fs_cage = 0.0;
    for (int s = 0; s < P.Ns; ++s) mean_Fs_cage += parent_Fs_incage[s];
    mean_Fs_cage /= P.Ns;

    std::string mstr = (P.model == ModelType::IPL12) ? "IPL12" : "WCA";
    const double r_excl_val[PairAgg::NMASK] = {-1.0, 0.0, 1.5, 2.5, 3.5};

    std::ofstream fout(out_prefix + "_summary.csv");
    fout << "model,N,L,Tg,T,tw,mask_id,r_excl,Delta,Delta_se,dAB,dAB_se,"
         << "chi_d_tot,chi_d_tot_se,chi_d_th,chi_d_th_se,chi_d_dis,chi_d_dis_se,"
         << "qT,qT_se,chi_qT_tot,chi_qT_tot_se,chi_qT_th,chi_qT_th_se,chi_qT_dis,chi_qT_dis_se,chi_qT_disj,chi_qT_disj_se,"
         << "q0,chi_q0_tot,chi_q0_tot_se,fdef,nclus,clus_size,zero_def_frac,Nkept,u_parent,Fs_incage,Fs_harvest,Fs_parent\n";

    for (int ti = 0; ti < nT; ++ti) {
        for (int wi = 0; wi < nW; ++wi) {
            const auto &vec = all_aggs[ti][wi];
            auto mean_jk = [&](auto getter) {
                return jackknife(P.Ns, [&](int omit) {
                    double s = 0; int cnt = 0;
                    for (int k = 0; k < P.Ns; ++k) if (k != omit) { s += getter(vec[k]); cnt++; }
                    return s / cnt;
                });
            };
            auto [D_val, D_se] = mean_jk([](const PairAgg &a) { return a.sum_Delta; });
            auto [Fsp_v, _0]   = mean_jk([](const PairAgg &a) { return a.sum_Fs_parent; });
            auto [fdef_v, _1] = mean_jk([](const PairAgg &a) { return a.m_fdef_core; });
            auto [ncl_v, _2]  = mean_jk([](const PairAgg &a) { return a.m_nclusters; });
            auto [csz_v, _3]  = mean_jk([](const PairAgg &a) { return a.m_clus_size; });
            auto [zdf_v, _4]  = mean_jk([](const PairAgg &a) { return a.m_zero_def_frac; });

            for (int m = 0; m < PairAgg::NMASK; ++m) {
                auto [dAB_v, dAB_se] = mean_jk([m](const PairAgg &a) { return a.m_dAB[m]; });
                auto [qT_v, qT_se]   = mean_jk([m](const PairAgg &a) { return a.m_qT[m]; });
                auto [q0_v, _5]      = mean_jk([m](const PairAgg &a) { return a.m_q0[m]; });
                auto [Nk_v, _6]      = mean_jk([m](const PairAgg &a) { return a.m_Nkept[m]; });

                auto chi_calc = [&](int which_obs, int mode) {
                    return jackknife(P.Ns, [&](int omit) {
                        double sO = 0, sO2 = 0, sOm2 = 0, soi = 0, soi2 = 0, sNk = 0;
                        int cnt = 0;
                        for (int k = 0; k < P.Ns; ++k) {
                            if (k == omit) continue;
                            const auto &a = vec[k];
                            if (which_obs == 2 ? (a.dj_valid_pairs[m] == 0) : (a.m_valid_pairs[m] == 0)) continue;
                            double O, O2, oi, oi2;
                            if (which_obs == 0) { O = a.m_dAB[m]; O2 = a.m_dAB2[m]; oi = a.m_di[m]; oi2 = a.m_di2[m]; }
                            else if (which_obs == 1) { O = a.m_qT[m]; O2 = a.m_qT2[m]; oi = a.m_qiT[m]; oi2 = a.m_qiT2[m]; }
                            else if (which_obs == 2) { O = a.dj_qT[m]; O2 = a.dj_qT2[m]; oi = a.dj_qiT[m]; oi2 = a.dj_qiT2[m]; }
                            else { O = a.m_q0[m]; O2 = a.m_q02[m]; oi = a.m_qi0[m]; oi2 = a.m_qi02[m]; }
                            sO += O; sO2 += O2; sOm2 += O * O;
                            soi += oi; soi2 += oi2; sNk += a.m_Nkept[m];
                            cnt++;
                        }
                        if (cnt < 2) return 0.0;
                        sO /= cnt; sO2 /= cnt; sOm2 /= cnt; soi /= cnt; soi2 /= cnt; sNk /= cnt;
                        double denom = soi2 - soi * soi;
                        if (denom <= 1e-24) return 0.0;
                        double num = (mode == 0) ? (sO2 - sO * sO) : (mode == 1 ? (sO2 - sOm2) : (sOm2 - sO * sO));
                        return sNk * num / denom;
                    });
                };

                auto [cd_tot, cd_tot_se] = chi_calc(0, 0);
                auto [cd_th,  cd_th_se]  = chi_calc(0, 1);
                auto [cd_dis, cd_dis_se] = chi_calc(0, 2);
                auto [cq_tot, cq_tot_se] = chi_calc(1, 0);
                auto [cq_th,  cq_th_se]  = chi_calc(1, 1);
                auto [cq_dis, cq_dis_se] = chi_calc(1, 2);
                auto [cq_dj,  cq_dj_se]  = chi_calc(2, 0);
                auto [cq0_t,  cq0_t_se]  = chi_calc(3, 0);

                fout << mstr << "," << P.N << "," << std::setprecision(6) << tmp_cfg.L << ","
                     << P.Tg << "," << T_list[ti] << "," << tw_list[wi] << "," << m << "," << r_excl_val[m] << ","
                     << std::scientific << std::setprecision(6)
                     << D_val << "," << D_se << "," << dAB_v << "," << dAB_se << ","
                     << std::fixed << std::setprecision(5)
                     << cd_tot << "," << cd_tot_se << "," << cd_th << "," << cd_th_se << "," << cd_dis << "," << cd_dis_se << ","
                     << qT_v << "," << qT_se << ","
                     << cq_tot << "," << cq_tot_se << "," << cq_th << "," << cq_th_se << "," << cq_dis << "," << cq_dis_se << ","
                     << cq_dj << "," << cq_dj_se << ","
                     << q0_v << "," << cq0_t << "," << cq0_t_se << ","
                     << fdef_v << "," << ncl_v << "," << csz_v << "," << zdf_v << "," << Nk_v << ","
                     << mean_u << "," << mean_Fs_cage << "," << mean_fs_h << "," << Fsp_v << "\n";
            }
        }
    }
    fout.close();

    // S(k) CSV
    std::ofstream fsk(out_prefix + "_Sk.csv");
    fsk << "model,N,L,Tg,T,tw,k,Sq_m0,Sq_m0_se,Sq_m1,Sq_m1_se,Sq_m3,Sq_m3_se,"
        << "Sd_m0,Sd_m0_se,Sd_m1,Sd_m1_se,Sd_m3,Sd_m3_se\n";
    for (int ti = 0; ti < nT; ++ti) {
        for (int wi = 0; wi < nW; ++wi) {
            if (all_aggs[ti][wi][0].Sk_m0.empty()) continue;
            const auto &vec = all_aggs[ti][wi];
            for (int ks = 0; ks < nK; ++ks) {
                auto jk_sk = [&](auto get) {
                    return jackknife(P.Ns, [&](int omit) {
                        double s = 0; int cnt = 0;
                        for (int k = 0; k < P.Ns; ++k) if (k != omit) { s += get(vec[k], ks); cnt++; }
                        return s / cnt;
                    });
                };
                auto [q0v, q0s] = jk_sk([](const PairAgg &a, int j){ return a.Sk_m0[j]; });
                auto [q1v, q1s] = jk_sk([](const PairAgg &a, int j){ return a.Sk_m1[j]; });
                auto [q3v, q3s] = jk_sk([](const PairAgg &a, int j){ return a.Sk_m3[j]; });
                auto [d0v, d0s] = jk_sk([](const PairAgg &a, int j){ return a.Sk_d_m0[j]; });
                auto [d1v, d1s] = jk_sk([](const PairAgg &a, int j){ return a.Sk_d_m1[j]; });
                auto [d3v, d3s] = jk_sk([](const PairAgg &a, int j){ return a.Sk_d_m3[j]; });
                fsk << mstr << "," << P.N << "," << tmp_cfg.L << "," << P.Tg << "," << T_list[ti] << ","
                    << tw_list[wi] << "," << std::fixed << std::setprecision(5) << kshells[ks].k_val << ","
                    << q0v << "," << q0s << "," << q1v << "," << q1s << "," << q3v << "," << q3s << ","
                    << d0v << "," << d0s << "," << d1v << "," << d1s << "," << d3v << "," << d3s << "\n";
            }
        }
    }
    fsk.close();

    // Radial profile + real-space G_qT(r) + van Hove CSV
    std::ofstream frad(out_prefix + "_radial.csv");
    frad << "model,N,Tg,T,r_mid,d2_th_mean,d2_th_cnt,d2_IS_mean,d2_IS_cnt,Gq_m0,Gq_m1,Gq_m3\n";
    for (int ti = 0; ti < nT; ++ti) {
        int wi = nW - 1;
        double gvar[3] = {}, gnp = 0.0;
        for (int k = 0; k < P.Ns; ++k) {
            gnp += all_aggs[ti][wi][k].G_npairs;
            for (int t = 0; t < 3; ++t) gvar[t] += all_aggs[ti][wi][k].G_var[t];
        }
        for (int t = 0; t < 3; ++t) gvar[t] = (gnp > 0.0) ? (gvar[t] / gnp) : 1.0;
        for (int b = 0; b < PairAgg::NRBIN; ++b) {
            double s_th = 0, c_th = 0, s_is = 0, c_is = 0;
            double gn[3] = {}, gc[3] = {};
            for (int k = 0; k < P.Ns; ++k) {
                s_th += all_aggs[ti][wi][k].rad_sum_d[b];
                c_th += all_aggs[ti][wi][k].rad_cnt[b];
                for (int t = 0; t < 3; ++t) {
                    gn[t] += all_aggs[ti][wi][k].G_num[t][b];
                    gc[t] += all_aggs[ti][wi][k].G_cnt[t][b];
                }
                if (save_is_analysis) {
                    s_is += is_aggs[ti][k].rad_sum_dIS[b];
                    c_is += is_aggs[ti][k].rad_cnt_IS[b];
                }
            }
            double gq[3] = {};
            for (int t = 0; t < 3; ++t)
                gq[t] = (gc[t] > 0 && gvar[t] > 1e-18) ? ((gn[t] / gc[t]) / gvar[t]) : 0.0;
            frad << mstr << "," << P.N << "," << P.Tg << "," << T_list[ti] << ","
                 << std::fixed << std::setprecision(4) << (b + 0.5) * 0.25 << ","
                 << std::scientific << std::setprecision(6)
                 << (c_th > 0 ? s_th / c_th : 0.0) << "," << std::fixed << c_th << ","
                 << std::scientific << (c_is > 0 ? s_is / c_is : 0.0) << "," << std::fixed << c_is << ","
                 << std::fixed << std::setprecision(6) << gq[0] << "," << gq[1] << "," << gq[2] << "\n";
        }
    }
    frad.close();

    std::ofstream fvh(out_prefix + "_vanhove.csv");
    fvh << "model,N,Tg,T,u_mid,P_u\n";
    for (int ti = 0; ti < nT; ++ti) {
        int wi = nW - 1;
        double tot = 0.0;
        for (int k = 0; k < P.Ns; ++k) tot += all_aggs[ti][wi][k].vh_cnt;
        for (int b = 0; b < PairAgg::NVH; ++b) {
            double h = 0.0;
            for (int k = 0; k < P.Ns; ++k) h += all_aggs[ti][wi][k].vh_hist[b];
            double pdf = (tot > 0.0) ? (h / (tot * 0.2)) : 0.0;
            fvh << mstr << "," << P.N << "," << P.Tg << "," << T_list[ti] << ","
                << std::fixed << std::setprecision(3) << (b + 0.5) * 0.2 << ","
                << std::scientific << std::setprecision(6) << pdf << "\n";
        }
    }
    fvh.close();

    if (save_is_analysis) {
        std::ofstream fis(out_prefix + "_IS.csv");
        fis << "model,N,Tg,T,dIS,frac_same_IS,frac_loc_IS,frac_ext_IS,PAB_diff,"
            << "sameIS_chi_qT,sameIS_chi_qT_se,sameIS_chi_d,sameIS_chi_d_se,sameIS_pairs,"
            << "ismask_chi_qT,ismask_chi_qT_se,ismask_Nkept,"
            << "vib_dAB,vib_chi_qT,vib_chi_qT_se,vib_chi_d,vib_chi_d_se\n";
        for (int ti = 0; ti < nT; ++ti) {
            const auto &ivec = is_aggs[ti];
            double dIS = 0, fsame = 0, floc = 0, fext = 0, pab_s = 0, pab_c = 0, tot_same = 0, nk = 0;
            for (int k = 0; k < P.Ns; ++k) {
                dIS += ivec[k].sum_dIS; fsame += ivec[k].frac_same_IS;
                floc += ivec[k].frac_loc_IS; fext += ivec[k].frac_ext_IS;
                pab_s += ivec[k].sum_PAB_diff; pab_c += ivec[k].cnt_diff;
                tot_same += ivec[k].sameIS_cnt; nk += ivec[k].ismask_Nkept;
            }
            dIS /= P.Ns; fsame /= P.Ns; floc /= P.Ns; fext /= P.Ns; nk /= P.Ns;
            double pab = (pab_c > 0) ? (pab_s / pab_c) : 0.0;

            auto [sq_v, sq_se] = jackknife(P.Ns, [&](int omit) {
                double sO = 0, sO2 = 0, soi = 0, soi2 = 0, cnt = 0;
                for (int k = 0; k < P.Ns; ++k) if (k != omit) {
                    sO += ivec[k].sameIS_qT; sO2 += ivec[k].sameIS_qT2;
                    soi += ivec[k].sameIS_qiT; soi2 += ivec[k].sameIS_qiT2;
                    cnt += ivec[k].sameIS_cnt;
                }
                if (cnt < 2) return 0.0;
                sO /= cnt; sO2 /= cnt; soi /= cnt; soi2 /= cnt;
                double den = soi2 - soi * soi;
                double Nsub = use_large_only ? (P.N / 2.0) : double(P.N);
                return (den > 1e-24) ? (Nsub * (sO2 - sO * sO) / den) : 0.0;
            });
            auto [sd_v, sd_se] = jackknife(P.Ns, [&](int omit) {
                double sO = 0, sO2 = 0, soi = 0, soi2 = 0, cnt = 0;
                for (int k = 0; k < P.Ns; ++k) if (k != omit) {
                    sO += ivec[k].sameIS_dAB; sO2 += ivec[k].sameIS_dAB2;
                    soi += ivec[k].sameIS_di; soi2 += ivec[k].sameIS_di2;
                    cnt += ivec[k].sameIS_cnt;
                }
                if (cnt < 2) return 0.0;
                sO /= cnt; sO2 /= cnt; soi /= cnt; soi2 /= cnt;
                double den = soi2 - soi * soi;
                double Nsub = use_large_only ? (P.N / 2.0) : double(P.N);
                return (den > 1e-24) ? (Nsub * (sO2 - sO * sO) / den) : 0.0;
            });
            auto [im_v, im_se] = jackknife(P.Ns, [&](int omit) {
                double sO = 0, sO2 = 0, soi = 0, soi2 = 0, sNk = 0; int cnt = 0;
                for (int k = 0; k < P.Ns; ++k) if (k != omit && ivec[k].ismask_valid_pairs > 0) {
                    sO += ivec[k].ismask_qT; sO2 += ivec[k].ismask_qT2;
                    soi += ivec[k].ismask_qiT; soi2 += ivec[k].ismask_qiT2;
                    sNk += ivec[k].ismask_Nkept; cnt++;
                }
                if (cnt < 2) return 0.0;
                sO /= cnt; sO2 /= cnt; soi /= cnt; soi2 /= cnt; sNk /= cnt;
                double den = soi2 - soi * soi;
                return (den > 1e-24) ? (sNk * (sO2 - sO * sO) / den) : 0.0;
            });
            auto [vq_v, vq_se] = jackknife(P.Ns, [&](int omit) {
                double sO = 0, sO2 = 0, soi = 0, soi2 = 0; int cnt = 0;
                for (int k = 0; k < P.Ns; ++k) if (k != omit) {
                    sO += ivec[k].vib_qT; sO2 += ivec[k].vib_qT2;
                    soi += ivec[k].vib_qiT; soi2 += ivec[k].vib_qiT2; cnt++;
                }
                if (cnt < 2) return 0.0;
                sO /= cnt; sO2 /= cnt; soi /= cnt; soi2 /= cnt;
                double den = soi2 - soi * soi;
                double Nsub = use_large_only ? (P.N / 2.0) : double(P.N);
                return (den > 1e-24) ? (Nsub * (sO2 - sO * sO) / den) : 0.0;
            });
            auto [vd_v, vd_se] = jackknife(P.Ns, [&](int omit) {
                double sO = 0, sO2 = 0, soi = 0, soi2 = 0; int cnt = 0;
                for (int k = 0; k < P.Ns; ++k) if (k != omit) {
                    sO += ivec[k].vib_dAB; sO2 += ivec[k].vib_dAB2;
                    soi += ivec[k].vib_di; soi2 += ivec[k].vib_di2; cnt++;
                }
                if (cnt < 2) return 0.0;
                sO /= cnt; sO2 /= cnt; soi /= cnt; soi2 /= cnt;
                double den = soi2 - soi * soi;
                double Nsub = use_large_only ? (P.N / 2.0) : double(P.N);
                return (den > 1e-24) ? (Nsub * (sO2 - sO * sO) / den) : 0.0;
            });
            double vdAB = 0.0;
            for (int k = 0; k < P.Ns; ++k) vdAB += ivec[k].vib_dAB;
            vdAB /= P.Ns;

            fis << mstr << "," << P.N << "," << P.Tg << "," << T_list[ti] << ","
                << std::scientific << std::setprecision(6) << dIS << ","
                << std::fixed << std::setprecision(5)
                << fsame << "," << floc << "," << fext << "," << pab << ","
                << sq_v << "," << sq_se << "," << sd_v << "," << sd_se << "," << tot_same << ","
                << im_v << "," << im_se << "," << nk << ","
                << std::scientific << std::setprecision(6) << vdAB << ","
                << std::fixed << std::setprecision(5) << vq_v << "," << vq_se << "," << vd_v << "," << vd_se << "\n";
        }
        fis.close();
    }

    double elapsed = omp_get_wtime() - t_start;
    std::cout << "  Done in " << std::fixed << std::setprecision(2) << elapsed
              << " s | Fs_incage=" << std::setprecision(4) << mean_Fs_cage
              << " -> " << out_prefix << "_*.csv\n" << std::flush;
}

static std::vector<double> parse_list(const std::string &s) {
    std::vector<double> v;
    std::stringstream ss(s);
    std::string item;
    while (std::getline(ss, item, ',')) if (!item.empty()) v.push_back(std::stod(item));
    return v;
}

int main(int argc, char **argv) {
    if (argc < 2) { std::cerr << "Usage: gardner_sim bench|run ...\n"; return 1; }
    std::string cmd = argv[1];

    SimParams P;
    std::vector<double> T_list = {0.03, 0.015, 0.006, 0.002, 0.0005, 0.0001};
    std::vector<double> tw_list = {20.0, 100.0, 400.0, 1600.0};
    double kappa = 3.5;
    bool large_only = true;
    bool do_is = true;
    bool dump_raw = false;
    bool stepwise = false;
    std::string out_prefix = "data/test";

    for (int i = 2; i < argc; ++i) {
        std::string a = argv[i];
        auto next_s = [&]() { return (i + 1 < argc) ? std::string(argv[++i]) : std::string(""); };
        if (a == "--model") P.model = (next_s() == "WCA") ? ModelType::WCA : ModelType::IPL12;
        else if (a == "--thermo") {
            std::string th = next_s();
            if (th == "berendsen") P.thermo = ThermoType::BERENDSEN;
            else if (th == "langevin") P.thermo = ThermoType::LANGEVIN;
            else P.thermo = ThermoType::BUSSI;
        }
        else if (a == "--N") P.N = std::stoi(next_s());
        else if (a == "--rho") P.rho = std::stod(next_s());
        else if (a == "--phi") P.phi = std::stod(next_s());
        else if (a == "--Tg") P.Tg = std::stod(next_s());
        else if (a == "--dt") P.dt = std::stod(next_s());
        else if (a == "--dteq") P.dt_eq = std::stod(next_s());
        else if (a == "--tauT") P.tau_T = std::stod(next_s());
        else if (a == "--eq") P.eq_cycles = std::stoi(next_s());
        else if (a == "--harv") P.harvest_cycles = std::stoi(next_s());
        else if (a == "--tincage") P.t_in_cage = std::stod(next_s());
        else if (a == "--taumsd") P.tau_msd = std::stod(next_s());
        else if (a == "--Ns") P.Ns = std::stoi(next_s());
        else if (a == "--Nc") P.Nc = std::stoi(next_s());
        else if (a == "--seed") P.seed = std::stoull(next_s());
        else if (a == "--Tlist") T_list = parse_list(next_s());
        else if (a == "--twlist") tw_list = parse_list(next_s());
        else if (a == "--kappa") kappa = std::stod(next_s());
        else if (a == "--allN") large_only = false;
        else if (a == "--nois") do_is = false;
        else if (a == "--dump_raw") dump_raw = true;
        else if (a == "--stepwise") stepwise = true;
        else if (a == "--out") out_prefix = next_s();
    }

    if (cmd == "bench") return run_bench(P.model, P.N, P.rho, P.phi, P.Tg, P.eq_cycles);
    if (cmd == "run") {
        run_production(P, T_list, tw_list, kappa, large_only, out_prefix, do_is, dump_raw, stepwise);
        return 0;
    }
    return 1;
}
