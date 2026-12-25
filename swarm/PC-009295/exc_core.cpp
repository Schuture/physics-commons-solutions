// exc_core.cpp — Swap-MC + FIRE + ASEER + CI-NEB + Dipole-Response + Thermal-MD
// for SSV2D (DIM=2, rho=1.01) and SSV3D (DIM=3, rho=1.02) polydisperse soft spheres
// (Ozawa et al. JCP 2019, arXiv:1905.08179; Berthier et al. Nat. Commun. 2019, arXiv:1805.09035;
//  ASEER protocol: Ji, Pica Ciamarra & Wyart, PNAS 2025, arXiv:2405.00788).
//
// Compile:
//   g++ -O3 -std=c++17 -Wall -Wextra -DDIM=2 exc_core.cpp -o exc_core_2d
//   g++ -O3 -std=c++17 -Wall -Wextra -DDIM=3 exc_core.cpp -o exc_core_3d

#ifndef DIM
#define DIM 2
#endif

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

static constexpr double UC = 1.25;
static constexpr double UC2 = UC * UC;
static constexpr double EPS_NA = 0.2;
static constexpr double SIG_RATIO = 0.45;
static constexpr double SIG_MIN = 0.5 * (1.0 + SIG_RATIO);      // 0.725
static constexpr double SIG_MAX = SIG_MIN / SIG_RATIO;          // 1.611111...
static constexpr double C0 = -28.0 / (UC2 * UC2 * UC2 * UC2 * UC2 * UC2); // -28 * uc^-12
static constexpr double C1 =  48.0 / (UC2 * UC2 * UC2 * UC2 * UC2 * UC2 * UC2); // 48 * uc^-14
static constexpr double C2 = -21.0 / (UC2 * UC2 * UC2 * UC2 * UC2 * UC2 * UC2 * UC2); // -21 * uc^-16

using Vec = std::array<double, DIM>;

inline double dot(const Vec& a, const Vec& b) {
    double s = 0.0;
    for (int d = 0; d < DIM; ++d) s += a[d] * b[d];
    return s;
}
inline double norm2(const Vec& a) { return dot(a, a); }
inline double norm(const Vec& a) { return std::sqrt(norm2(a)); }

inline double min_img(double dx, double L, double invL) {
    return dx - L * std::round(dx * invL);
}
inline Vec min_img_vec(const Vec& a, const Vec& b, double L, double invL) {
    Vec v;
    for (int d = 0; d < DIM; ++d) v[d] = min_img(a[d] - b[d], L, invL);
    return v;
}
inline double wrap(double x, double L) {
    if (x >= 0.0 && x < L) return x;
    if (x >= L && x < 2.0 * L) return x - L;
    if (x < 0.0 && x >= -L) return x + L;
    double y = std::fmod(x, L);
    if (y < 0.0) y += L;
    return y;
}

inline double pair_sigma(double si, double sj) {
    return 0.5 * (si + sj) * (1.0 - EPS_NA * std::abs(si - sj));
}

// Returns potential v(r) and fills du_over_r = -(dv/dr)/r (force coefficient: F_i = du_over_r * (r_i - r_j))
inline double pair_energy_force(double r2, double sij, double& fcoeff) {
    double inv_sij2 = 1.0 / (sij * sij);
    double u2 = r2 * inv_sij2;
    if (u2 >= UC2) {
        fcoeff = 0.0;
        return 0.0;
    }
    double inv_u2 = 1.0 / std::max(u2, 0.04); // guard against literal r=0 in linear NEB interpolation
    double inv_u6 = inv_u2 * inv_u2 * inv_u2;
    double inv_u12 = inv_u6 * inv_u6;
    if (u2 < 0.04) {
        // Linear wall continuation below u=0.2 (never visited in equilibrium/saddle, only raw NEB init)
        double r_eff = std::sqrt(0.04);
        double u = std::sqrt(std::max(u2, 1e-16));
        double v0 = inv_u12 + C0 + C1 * 0.04 + C2 * 0.0016;
        double dv0 = (-12.0 * inv_u12 / r_eff + 2.0 * C1 * r_eff + 4.0 * C2 * 0.04 * r_eff);
        fcoeff = (-dv0 / std::max(u, 1e-6)) * inv_sij2;
        return v0 + dv0 * (u - r_eff);
    }
    double v = inv_u12 + C0 + C1 * u2 + C2 * u2 * u2;
    // dv/d(u2) = -6 u^-14 + C1 + 2 C2 u2
    // -(dv/dr)/r = -2 dv/d(u2) * inv_sij2 = (12 u^-14 - 2 C1 - 4 C2 u2) * inv_sij2
    fcoeff = (12.0 * inv_u12 * inv_u2 - 2.0 * C1 - 4.0 * C2 * u2) * inv_sij2;
    return v;
}

inline double pair_energy_only(double r2, double sij) {
    double inv_sij2 = 1.0 / (sij * sij);
    double u2 = r2 * inv_sij2;
    if (u2 >= UC2) return 0.0;
    double inv_u2 = 1.0 / std::max(u2, 0.04);
    double inv_u6 = inv_u2 * inv_u2 * inv_u2;
    double inv_u12 = inv_u6 * inv_u6;
    if (u2 < 0.04) {
        double r_eff = std::sqrt(0.04);
        double u = std::sqrt(std::max(u2, 1e-16));
        double v0 = inv_u12 + C0 + C1 * 0.04 + C2 * 0.0016;
        double dv0 = (-12.0 * inv_u12 / r_eff + 2.0 * C1 * r_eff + 4.0 * C2 * 0.04 * r_eff);
        return v0 + dv0 * (u - r_eff);
    }
    return inv_u12 + C0 + C1 * u2 + C2 * u2 * u2;
}

struct Spring {
    bool active = false;
    int a = -1, b = -1;
    double k = 0.0;
    double r_rest = 0.0;
};

struct System {
    int N = 0;
    double rho = (DIM == 2 ? 1.01 : 1.02);
    double L = 1.0, invL = 1.0;
    double rcut_max = 0.0;
    std::vector<double> sigma;
    std::vector<double> pos; // flat N * DIM

    // Cell list
    int nc = 1;
    double cell_size = 1.0;
    bool use_cells = false;
    std::vector<int> head;
    std::vector<int> next;
    std::vector<int> pcell;

    void init_box(int N_, double rho_) {
        N = N_;
        rho = rho_;
        L = std::pow(double(N) / rho, 1.0 / double(DIM));
        invL = 1.0 / L;
        sigma.assign(N, 1.0);
        pos.assign(N * DIM, 0.0);
        pcell.assign(N, 0);
        next.assign(N, -1);
    }

    void draw_polydisperse(std::mt19937_64& rng) {
        double sm2 = 1.0 / (SIG_MIN * SIG_MIN);
        double sx2 = 1.0 / (SIG_MAX * SIG_MAX);
        // Stratified quantile sampling for minimal finite-N composition variance
        std::uniform_real_distribution<double> U(0.0, 1.0);
        for (int i = 0; i < N; ++i) {
            double u = (double(i) + U(rng)) / double(N);
            sigma[i] = 1.0 / std::sqrt(sm2 - u * (sm2 - sx2));
        }
        std::shuffle(sigma.begin(), sigma.end(), rng);
        double mean_s = std::accumulate(sigma.begin(), sigma.end(), 0.0) / double(N);
        for (int i = 0; i < N; ++i) sigma[i] /= mean_s;
        double max_s = *std::max_element(sigma.begin(), sigma.end());
        rcut_max = UC * max_s;
        // Build cell list geometry
        nc = int(std::floor(L / (rcut_max * 1.001)));
        if (nc >= 3) {
            use_cells = true;
            cell_size = L / double(nc);
            int ntot = (DIM == 2) ? nc * nc : nc * nc * nc;
            head.assign(ntot, -1);
        } else {
            use_cells = false;
            nc = 1;
            cell_size = L;
            head.assign(1, -1);
        }
    }

    inline int cell_index(const double* x) const {
        if constexpr (DIM == 2) {
            int cx = int(wrap(x[0], L) / cell_size); if (!(cx >= 0 && cx < nc)) cx = 0;
            int cy = int(wrap(x[1], L) / cell_size); if (!(cy >= 0 && cy < nc)) cy = 0;
            return cx + nc * cy;
        } else {
            int cx = int(wrap(x[0], L) / cell_size); if (!(cx >= 0 && cx < nc)) cx = 0;
            int cy = int(wrap(x[1], L) / cell_size); if (!(cy >= 0 && cy < nc)) cy = 0;
            int cz = int(wrap(x[2], L) / cell_size); if (!(cz >= 0 && cz < nc)) cz = 0;
            return cx + nc * (cy + nc * cz);
        }
    }

    void rebuild_cells(const std::vector<double>& x) {
        if (!use_cells) return;
        std::fill(head.begin(), head.end(), -1);
        for (int i = 0; i < N; ++i) {
            int c = cell_index(&x[i * DIM]);
            pcell[i] = c;
            next[i] = head[c];
            head[c] = i;
        }
    }

    void wrap_all(std::vector<double>& x) const {
        for (int i = 0; i < N * DIM; ++i) x[i] = wrap(x[i], L);
    }

    // Random initial positions via soft placement (or random + gentle quench)
    void init_random_positions(std::mt19937_64& rng) {
        std::uniform_real_distribution<double> U(0.0, L);
        // Simple grid jitter avoids gigantic 1/r^12 overlaps at t=0
        int ng = int(std::ceil(std::pow(double(N), 1.0 / double(DIM))));
        double sp = L / double(ng);
        std::uniform_real_distribution<double> J(-0.2 * sp, 0.2 * sp);
        for (int i = 0; i < N; ++i) {
            int idx = i;
            for (int d = 0; d < DIM; ++d) {
                int k = idx % ng;
                idx /= ng;
                pos[i * DIM + d] = wrap((double(k) + 0.5) * sp + J(rng), L);
            }
        }
        rebuild_cells(pos);
    }

    // Verlet neighbor list for fast FIRE/NEB force evaluation (exact skin check)
    bool vlist_valid = false;
    double vlist_skin = 0.30;
    std::vector<double> vlist_ref;
    std::vector<std::pair<int,int>> vlist_pairs;

    void build_vlist(const std::vector<double>& x) {
        rebuild_cells(x);
        vlist_pairs.clear();
        vlist_ref = x;
        double pad = vlist_skin;
        auto add_pair = [&](int i, int j) {
            double r2 = 0.0;
            for (int d = 0; d < DIM; ++d) {
                double dd = min_img(x[i*DIM+d] - x[j*DIM+d], L, invL);
                r2 += dd * dd;
            }
            double rc = UC * pair_sigma(sigma[i], sigma[j]) + pad;
            if (r2 < rc * rc) vlist_pairs.emplace_back(i, j);
        };
        if (!use_cells) {
            for (int i = 0; i < N; ++i)
                for (int j = i + 1; j < N; ++j)
                    add_pair(i, j);
        } else if constexpr (DIM == 2) {
            static constexpr int ox[5] = {0, 1, -1, 0, 1};
            static constexpr int oy[5] = {0, 0,  1, 1, 1};
            // Check if cell_size covers rcut_max + pad; if not, cell search still covers 1 neighbor if >= rcut_max+pad
            if (cell_size < rcut_max + pad) {
                for (int i = 0; i < N; ++i)
                    for (int j = i + 1; j < N; ++j)
                        add_pair(i, j);
            } else {
                for (int cy = 0; cy < nc; ++cy) for (int cx = 0; cx < nc; ++cx) {
                    int c1 = cx + nc * cy;
                    for (int i = head[c1]; i != -1; i = next[i]) {
                        for (int j = next[i]; j != -1; j = next[j]) add_pair(i, j);
                        for (int m = 1; m < 5; ++m) {
                            int c2 = ((cx+ox[m]+nc)%nc) + nc * ((cy+oy[m]+nc)%nc);
                            for (int j = head[c2]; j != -1; j = next[j]) add_pair(i, j);
                        }
                    }
                }
            }
        } else {
            static constexpr int offs[13][3] = {
                {1,0,0},{-1,1,0},{0,1,0},{1,1,0},
                {-1,-1,1},{0,-1,1},{1,-1,1},
                {-1,0,1},{0,0,1},{1,0,1},
                {-1,1,1},{0,1,1},{1,1,1}
            };
            if (cell_size < rcut_max + pad) {
                for (int i = 0; i < N; ++i)
                    for (int j = i + 1; j < N; ++j)
                        add_pair(i, j);
            } else {
                for (int cz = 0; cz < nc; ++cz) for (int cy = 0; cy < nc; ++cy) for (int cx = 0; cx < nc; ++cx) {
                    int c1 = cx + nc * (cy + nc * cz);
                    for (int i = head[c1]; i != -1; i = next[i]) {
                        for (int j = next[i]; j != -1; j = next[j]) add_pair(i, j);
                        for (int m = 0; m < 13; ++m) {
                            int c2 = ((cx+offs[m][0]+nc)%nc) + nc * (((cy+offs[m][1]+nc)%nc) + nc * ((cz+offs[m][2]+nc)%nc));
                            for (int j = head[c2]; j != -1; j = next[j]) add_pair(i, j);
                        }
                    }
                }
            }
        }
        vlist_valid = true;
    }

    bool vlist_needs_rebuild(const std::vector<double>& x) const {
        if (!vlist_valid || vlist_ref.size() != x.size()) return true;
        double thr2 = (0.48 * vlist_skin) * (0.48 * vlist_skin);
        for (int i = 0; i < N; ++i) {
            double d2 = 0.0;
            for (int d = 0; d < DIM; ++d) {
                double dd = min_img(x[i*DIM+d] - vlist_ref[i*DIM+d], L, invL);
                d2 += dd * dd;
            }
            if (d2 > thr2) return true;
        }
        return false;
    }

    // Fast energy & force using Verlet pair list (only rebuilds when max particle disp > 0.48*skin)
    double compute_ef_vlist(const std::vector<double>& x, std::vector<double>& f,
                            const Spring& sp = Spring{}) {
        if (vlist_needs_rebuild(x)) build_vlist(x);
        std::fill(f.begin(), f.end(), 0.0);
        double E = 0.0;
        for (const auto& pr : vlist_pairs) {
            int i = pr.first, j = pr.second;
            double dvec[DIM]; double r2 = 0.0;
            for (int d = 0; d < DIM; ++d) {
                double dd = min_img(x[i*DIM+d] - x[j*DIM+d], L, invL);
                dvec[d] = dd;
                r2 += dd * dd;
            }
            double fc = 0.0;
            double v = pair_energy_force(r2, pair_sigma(sigma[i], sigma[j]), fc);
            if (v != 0.0 || fc != 0.0) {
                E += v;
                for (int d = 0; d < DIM; ++d) {
                    double fd = fc * dvec[d];
                    f[i*DIM+d] += fd;
                    f[j*DIM+d] -= fd;
                }
            }
        }
        if (sp.active) {
            double dvec[DIM]; double r2 = 0.0;
            for (int d = 0; d < DIM; ++d) {
                dvec[d] = min_img(x[sp.a*DIM+d] - x[sp.b*DIM+d], L, invL);
                r2 += dvec[d] * dvec[d];
            }
            double r = std::sqrt(r2);
            if (r > 1e-14) {
                double diff = r - sp.r_rest;
                E += sp.k * diff * diff;
                double fc = -2.0 * sp.k * diff / r;
                for (int d = 0; d < DIM; ++d) {
                    double fd = fc * dvec[d];
                    f[sp.a*DIM+d] += fd;
                    f[sp.b*DIM+d] -= fd;
                }
            }
        }
        return E;
    }

    // Full energy & forces for arbitrary coordinate vector x
    double compute_ef(const std::vector<double>& x, std::vector<double>& f,
                      const Spring& sp = Spring{}, bool rebuild = true) {
        std::fill(f.begin(), f.end(), 0.0);
        double E = 0.0;
        if (!use_cells) {
            for (int i = 0; i < N; ++i) {
                const double* xi = &x[i * DIM];
                double si = sigma[i];
                for (int j = i + 1; j < N; ++j) {
                    const double* xj = &x[j * DIM];
                    double r2 = 0.0;
                    double dvec[DIM];
                    for (int d = 0; d < DIM; ++d) {
                        double dd = min_img(xi[d] - xj[d], L, invL);
                        dvec[d] = dd;
                        r2 += dd * dd;
                    }
                    double sij = pair_sigma(si, sigma[j]);
                    double fc = 0.0;
                    double v = pair_energy_force(r2, sij, fc);
                    if (fc != 0.0 || v != 0.0) {
                        E += v;
                        for (int d = 0; d < DIM; ++d) {
                            double fd = fc * dvec[d];
                            f[i * DIM + d] += fd;
                            f[j * DIM + d] -= fd;
                        }
                    }
                }
            }
        } else {
            if (rebuild) rebuild_cells(x);
            if constexpr (DIM == 2) {
                // Half-shell offsets: (0,0), (1,0), (-1,1), (0,1), (1,1)
                static constexpr int ox[5] = {0, 1, -1, 0, 1};
                static constexpr int oy[5] = {0, 0,  1, 1, 1};
                for (int cy = 0; cy < nc; ++cy) {
                    for (int cx = 0; cx < nc; ++cx) {
                        int c1 = cx + nc * cy;
                        for (int i = head[c1]; i != -1; i = next[i]) {
                            const double* xi = &x[i * 2];
                            double si = sigma[i];
                            // Same cell
                            for (int j = next[i]; j != -1; j = next[j]) {
                                double dx = min_img(xi[0] - x[j * 2], L, invL);
                                double dy = min_img(xi[1] - x[j * 2 + 1], L, invL);
                                double r2 = dx * dx + dy * dy;
                                double sij = pair_sigma(si, sigma[j]);
                                double fc = 0.0;
                                double v = pair_energy_force(r2, sij, fc);
                                if (v != 0.0 || fc != 0.0) {
                                    E += v;
                                    double fx = fc * dx, fy = fc * dy;
                                    f[i * 2] += fx; f[i * 2 + 1] += fy;
                                    f[j * 2] -= fx; f[j * 2 + 1] -= fy;
                                }
                            }
                            // Neighbor half-shell
                            for (int m = 1; m < 5; ++m) {
                                int nx = (cx + ox[m] + nc) % nc;
                                int ny = (cy + oy[m] + nc) % nc;
                                int c2 = nx + nc * ny;
                                for (int j = head[c2]; j != -1; j = next[j]) {
                                    double dx = min_img(xi[0] - x[j * 2], L, invL);
                                    double dy = min_img(xi[1] - x[j * 2 + 1], L, invL);
                                    double r2 = dx * dx + dy * dy;
                                    double sij = pair_sigma(si, sigma[j]);
                                    double fc = 0.0;
                                    double v = pair_energy_force(r2, sij, fc);
                                    if (v != 0.0 || fc != 0.0) {
                                        E += v;
                                        double fx = fc * dx, fy = fc * dy;
                                        f[i * 2] += fx; f[i * 2 + 1] += fy;
                                        f[j * 2] -= fx; f[j * 2 + 1] -= fy;
                                    }
                                }
                            }
                        }
                    }
                }
            } else {
                // 3D half-shell (13 forward neighbor cells + self)
                static constexpr int offs[13][3] = {
                    {1,0,0},
                    {-1,1,0}, {0,1,0}, {1,1,0},
                    {-1,-1,1}, {0,-1,1}, {1,-1,1},
                    {-1, 0,1}, {0, 0,1}, {1, 0,1},
                    {-1, 1,1}, {0, 1,1}, {1, 1,1}
                };
                for (int cz = 0; cz < nc; ++cz) {
                    for (int cy = 0; cy < nc; ++cy) {
                        for (int cx = 0; cx < nc; ++cx) {
                            int c1 = cx + nc * (cy + nc * cz);
                            for (int i = head[c1]; i != -1; i = next[i]) {
                                const double* xi = &x[i * 3];
                                double si = sigma[i];
                                for (int j = next[i]; j != -1; j = next[j]) {
                                    double dx = min_img(xi[0] - x[j * 3], L, invL);
                                    double dy = min_img(xi[1] - x[j * 3 + 1], L, invL);
                                    double dz = min_img(xi[2] - x[j * 3 + 2], L, invL);
                                    double r2 = dx*dx + dy*dy + dz*dz;
                                    double sij = pair_sigma(si, sigma[j]);
                                    double fc = 0.0;
                                    double v = pair_energy_force(r2, sij, fc);
                                    if (v != 0.0 || fc != 0.0) {
                                        E += v;
                                        double fx = fc*dx, fy = fc*dy, fz = fc*dz;
                                        f[i*3] += fx; f[i*3+1] += fy; f[i*3+2] += fz;
                                        f[j*3] -= fx; f[j*3+1] -= fy; f[j*3+2] -= fz;
                                    }
                                }
                                for (int m = 0; m < 13; ++m) {
                                    int nx = (cx + offs[m][0] + nc) % nc;
                                    int ny = (cy + offs[m][1] + nc) % nc;
                                    int nz = (cz + offs[m][2] + nc) % nc;
                                    int c2 = nx + nc * (ny + nc * nz);
                                    for (int j = head[c2]; j != -1; j = next[j]) {
                                        double dx = min_img(xi[0] - x[j * 3], L, invL);
                                        double dy = min_img(xi[1] - x[j * 3 + 1], L, invL);
                                        double dz = min_img(xi[2] - x[j * 3 + 2], L, invL);
                                        double r2 = dx*dx + dy*dy + dz*dz;
                                        double sij = pair_sigma(si, sigma[j]);
                                        double fc = 0.0;
                                        double v = pair_energy_force(r2, sij, fc);
                                        if (v != 0.0 || fc != 0.0) {
                                            E += v;
                                            double fx = fc*dx, fy = fc*dy, fz = fc*dz;
                                            f[i*3] += fx; f[i*3+1] += fy; f[i*3+2] += fz;
                                            f[j*3] -= fx; f[j*3+1] -= fy; f[j*3+2] -= fz;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        if (sp.active) {
            double dvec[DIM];
            double r2 = 0.0;
            for (int d = 0; d < DIM; ++d) {
                dvec[d] = min_img(x[sp.a * DIM + d] - x[sp.b * DIM + d], L, invL);
                r2 += dvec[d] * dvec[d];
            }
            double r = std::sqrt(r2);
            if (r > 1e-14) {
                double diff = r - sp.r_rest;
                E += sp.k * diff * diff;
                double fc = -2.0 * sp.k * diff / r;
                for (int d = 0; d < DIM; ++d) {
                    double fd = fc * dvec[d];
                    f[sp.a * DIM + d] += fd;
                    f[sp.b * DIM + d] -= fd;
                }
            }
        }
        return E;
    }

    double compute_energy_only(const std::vector<double>& x) {
        double E = 0.0;
        if (!use_cells) {
            for (int i = 0; i < N; ++i) {
                for (int j = i + 1; j < N; ++j) {
                    double r2 = 0.0;
                    for (int d = 0; d < DIM; ++d) {
                        double dd = min_img(x[i*DIM+d] - x[j*DIM+d], L, invL);
                        r2 += dd * dd;
                    }
                    E += pair_energy_only(r2, pair_sigma(sigma[i], sigma[j]));
                }
            }
            return E;
        }
        rebuild_cells(x);
        if constexpr (DIM == 2) {
            static constexpr int ox[5] = {0, 1, -1, 0, 1};
            static constexpr int oy[5] = {0, 0,  1, 1, 1};
            for (int cy = 0; cy < nc; ++cy) for (int cx = 0; cx < nc; ++cx) {
                int c1 = cx + nc * cy;
                for (int i = head[c1]; i != -1; i = next[i]) {
                    const double* xi = &x[i * 2]; double si = sigma[i];
                    for (int j = next[i]; j != -1; j = next[j]) {
                        double dx = min_img(xi[0] - x[j*2], L, invL);
                        double dy = min_img(xi[1] - x[j*2+1], L, invL);
                        E += pair_energy_only(dx*dx+dy*dy, pair_sigma(si, sigma[j]));
                    }
                    for (int m = 1; m < 5; ++m) {
                        int c2 = ((cx+ox[m]+nc)%nc) + nc * ((cy+oy[m]+nc)%nc);
                        for (int j = head[c2]; j != -1; j = next[j]) {
                            double dx = min_img(xi[0] - x[j*2], L, invL);
                            double dy = min_img(xi[1] - x[j*2+1], L, invL);
                            E += pair_energy_only(dx*dx+dy*dy, pair_sigma(si, sigma[j]));
                        }
                    }
                }
            }
        } else {
            static constexpr int offs[13][3] = {
                {1,0,0},{-1,1,0},{0,1,0},{1,1,0},
                {-1,-1,1},{0,-1,1},{1,-1,1},
                {-1,0,1},{0,0,1},{1,0,1},
                {-1,1,1},{0,1,1},{1,1,1}
            };
            for (int cz = 0; cz < nc; ++cz) for (int cy = 0; cy < nc; ++cy) for (int cx = 0; cx < nc; ++cx) {
                int c1 = cx + nc * (cy + nc * cz);
                for (int i = head[c1]; i != -1; i = next[i]) {
                    const double* xi = &x[i * 3]; double si = sigma[i];
                    for (int j = next[i]; j != -1; j = next[j]) {
                        double dx = min_img(xi[0] - x[j*3], L, invL);
                        double dy = min_img(xi[1] - x[j*3+1], L, invL);
                        double dz = min_img(xi[2] - x[j*3+2], L, invL);
                        E += pair_energy_only(dx*dx+dy*dy+dz*dz, pair_sigma(si, sigma[j]));
                    }
                    for (int m = 0; m < 13; ++m) {
                        int c2 = ((cx+offs[m][0]+nc)%nc) + nc * (((cy+offs[m][1]+nc)%nc) + nc * ((cz+offs[m][2]+nc)%nc));
                        for (int j = head[c2]; j != -1; j = next[j]) {
                            double dx = min_img(xi[0] - x[j*3], L, invL);
                            double dy = min_img(xi[1] - x[j*3+1], L, invL);
                            double dz = min_img(xi[2] - x[j*3+2], L, invL);
                            E += pair_energy_only(dx*dx+dy*dy+dz*dz, pair_sigma(si, sigma[j]));
                        }
                    }
                }
            }
        }
        return E;
    }

    // Single-particle local energy with optional excluded particle and optional trial coord/sigma
    double particle_energy(int i, const double* xi, double si, int skip_j = -1) const {
        double E = 0.0;
        if (!use_cells) {
            for (int j = 0; j < N; ++j) {
                if (j == i || j == skip_j) continue;
                double r2 = 0.0;
                for (int d = 0; d < DIM; ++d) {
                    double dd = min_img(xi[d] - pos[j*DIM+d], L, invL);
                    r2 += dd * dd;
                }
                E += pair_energy_only(r2, pair_sigma(si, sigma[j]));
            }
            return E;
        }
        if constexpr (DIM == 2) {
            int cx = int(wrap(xi[0], L) / cell_size); if (cx >= nc) cx = nc - 1;
            int cy = int(wrap(xi[1], L) / cell_size); if (cy >= nc) cy = nc - 1;
            for (int oy = -1; oy <= 1; ++oy) {
                int ny = (cy + oy + nc) % nc;
                for (int ox = -1; ox <= 1; ++ox) {
                    int nx = (cx + ox + nc) % nc;
                    int c = nx + nc * ny;
                    for (int j = head[c]; j != -1; j = next[j]) {
                        if (j == i || j == skip_j) continue;
                        double dx = min_img(xi[0] - pos[j*2], L, invL);
                        double dy = min_img(xi[1] - pos[j*2+1], L, invL);
                        E += pair_energy_only(dx*dx+dy*dy, pair_sigma(si, sigma[j]));
                    }
                }
            }
        } else {
            int cx = int(wrap(xi[0], L) / cell_size); if (cx >= nc) cx = nc - 1;
            int cy = int(wrap(xi[1], L) / cell_size); if (cy >= nc) cy = nc - 1;
            int cz = int(wrap(xi[2], L) / cell_size); if (cz >= nc) cz = nc - 1;
            for (int oz = -1; oz <= 1; ++oz) {
                int nz = (cz + oz + nc) % nc;
                for (int oy = -1; oy <= 1; ++oy) {
                    int ny = (cy + oy + nc) % nc;
                    for (int ox = -1; ox <= 1; ++ox) {
                        int nx = (cx + ox + nc) % nc;
                        int c = nx + nc * (ny + nc * nz);
                        for (int j = head[c]; j != -1; j = next[j]) {
                            if (j == i || j == skip_j) continue;
                            double dx = min_img(xi[0] - pos[j*3], L, invL);
                            double dy = min_img(xi[1] - pos[j*3+1], L, invL);
                            double dz = min_img(xi[2] - pos[j*3+2], L, invL);
                            E += pair_energy_only(dx*dx+dy*dy+dz*dz, pair_sigma(si, sigma[j]));
                        }
                    }
                }
            }
        }
        return E;
    }

    void move_particle_cell(int i, int old_c, int new_c) {
        if (!use_cells || old_c == new_c) return;
        // Remove i from old_c
        int cur = head[old_c], prev = -1;
        while (cur != -1 && cur != i) { prev = cur; cur = next[cur]; }
        if (cur == i) {
            if (prev == -1) head[old_c] = next[i];
            else next[prev] = next[i];
        }
        // Insert into new_c
        pcell[i] = new_c;
        next[i] = head[new_c];
        head[new_c] = i;
    }

    // Swap-MC sweep (N trial moves, p_swap fraction diameter swaps)
    void swap_mc_sweeps(int sweeps, double T, double p_swap, double& dr_max,
                        double dsig_swap, std::mt19937_64& rng,
                        double& acc_disp, double& acc_swap, bool tune_dr = false) {
        double beta = 1.0 / T;
        std::uniform_real_distribution<double> U(0.0, 1.0);
        std::uniform_int_distribution<int> UI(0, N - 1);
        long long n_d = 0, a_d = 0, n_s = 0, a_s = 0;
        long long tune_n = 0, tune_a = 0;
        rebuild_cells(pos);
        for (int sw = 0; sw < sweeps; ++sw) {
            for (int mv = 0; mv < N; ++mv) {
                if (U(rng) < p_swap) {
                    ++n_s;
                    int i = UI(rng), j = UI(rng);
                    if (i == j) continue;
                    double si = sigma[i], sj = sigma[j];
                    if (std::abs(si - sj) > dsig_swap) continue;
                    // Skip pair (i,j) because sigma_ij is symmetric in (si, sj)!
                    double E_old = particle_energy(i, &pos[i*DIM], si, j)
                                 + particle_energy(j, &pos[j*DIM], sj, i);
                    double E_new = particle_energy(i, &pos[i*DIM], sj, j)
                                 + particle_energy(j, &pos[j*DIM], si, i);
                    double dE = E_new - E_old;
                    if (dE <= 0.0 || U(rng) < std::exp(-beta * dE)) {
                        sigma[i] = sj;
                        sigma[j] = si;
                        ++a_s;
                    }
                } else {
                    ++n_d; ++tune_n;
                    int i = UI(rng);
                    double xi_new[DIM];
                    for (int d = 0; d < DIM; ++d)
                        xi_new[d] = wrap(pos[i*DIM+d] + (2.0 * U(rng) - 1.0) * dr_max, L);
                    double E_old = particle_energy(i, &pos[i*DIM], sigma[i]);
                    double E_new = particle_energy(i, xi_new, sigma[i]);
                    double dE = E_new - E_old;
                    if (dE <= 0.0 || U(rng) < std::exp(-beta * dE)) {
                        int old_c = pcell[i];
                        for (int d = 0; d < DIM; ++d) pos[i*DIM+d] = xi_new[d];
                        if (use_cells) {
                            int new_c = cell_index(&pos[i*DIM]);
                            move_particle_cell(i, old_c, new_c);
                        }
                        ++a_d; ++tune_a;
                    }
                }
            }
            if (tune_dr && (sw + 1) % 100 == 0 && tune_n > 0) {
                double rate = double(tune_a) / double(tune_n);
                if (rate > 0.45) dr_max = std::min(0.6, dr_max * 1.15);
                else if (rate < 0.30) dr_max = std::max(0.01, dr_max * 0.85);
                tune_n = 0; tune_a = 0;
            }
        }
        acc_disp = (n_d > 0) ? double(a_d) / double(n_d) : 0.0;
        acc_swap = (n_s > 0) ? double(a_s) / double(n_s) : 0.0;
    }

    // FIRE 2.0 minimizer (handles optional spring and arbitrary force field)
    struct FireResult {
        double E = 0.0;
        double fmax = 0.0;
        int iters = 0;
        bool converged = false;
    };

    FireResult minimize_fire(std::vector<double>& x, double ftol = 1e-11, int max_iter = 25000,
                             const Spring& sp = Spring{}, double dt_init = 0.005, double dt_max = 0.05) {
        const int ndof = N * DIM;
        std::vector<double> f(ndof, 0.0), v(ndof, 0.0);
        double dt = dt_init;
        double dt_min = 0.005 * dt_init;
        const double alpha0 = 0.25, f_alpha = 0.99, f_inc = 1.1, f_dec = 0.5;
        const int N_delay = 10;
        double alpha = alpha0;
        int n_pos = 0, n_neg = 0;
        double E = compute_ef_vlist(x, f, sp);
        double max_step = 0.05;
        FireResult res;
        for (int it = 0; it < max_iter; ++it) {
            double fmax2 = 0.0;
            double fnorm2 = 0.0, P = 0.0;
            for (int k = 0; k < ndof; ++k) {
                double fk = f[k], vk = v[k];
                P += fk * vk;
                fnorm2 += fk * fk;
                if (fk * fk > fmax2) fmax2 = fk * fk;
            }
            double fmax = std::sqrt(fmax2);
            res.E = E; res.fmax = fmax; res.iters = it;
            if (fmax < ftol) {
                res.converged = true;
                return res;
            }
            if (P > 0.0) {
                ++n_pos; n_neg = 0;
                if (n_pos > N_delay) {
                    dt = std::min(dt * f_inc, dt_max);
                    alpha *= f_alpha;
                }
            } else {
                n_pos = 0; ++n_neg;
                if (n_neg > 500) break;
                // Step back half step & quench velocity
                for (int k = 0; k < ndof; ++k) {
                    x[k] -= 0.5 * dt * v[k];
                    v[k] = 0.0;
                }
                dt = std::max(dt * f_dec, dt_min);
                alpha = alpha0;
            }
            // Semi-implicit Euler with velocity mixing
            double fn = std::sqrt(fnorm2);
            for (int k = 0; k < ndof; ++k) v[k] += dt * f[k];
            double v2 = 0.0;
            for (int k = 0; k < ndof; ++k) v2 += v[k] * v[k];
            double vn = std::sqrt(v2);
            if (fn > 0.0) {
                double c1 = 1.0 - alpha;
                double c2 = alpha * (vn / fn);
                for (int k = 0; k < ndof; ++k) v[k] = c1 * v[k] + c2 * f[k];
            }
            // Cap displacement per step to handle extreme r^-12 initial contacts safely
            double step_norm_max = 0.0;
            for (int k = 0; k < ndof; ++k) {
                double s = std::abs(dt * v[k]);
                if (s > step_norm_max) step_norm_max = s;
            }
            double scale = (step_norm_max > max_step) ? (max_step / step_norm_max) : 1.0;
            for (int k = 0; k < ndof; ++k) x[k] += scale * dt * v[k];
            E = compute_ef_vlist(x, f, sp);
        }
        // Final fmax check
        double fmax2 = 0.0;
        for (int k = 0; k < ndof; ++k) fmax2 = std::max(fmax2, f[k]*f[k]);
        res.E = E; res.fmax = std::sqrt(fmax2);
        res.converged = (res.fmax < ftol);
        return res;
    }

    // Same as FIRE but with an added external constant force vector f_ext (for dipole linear response!)
    FireResult minimize_fire_extf(std::vector<double>& x, const std::vector<double>& f_ext,
                                  double ftol = 1e-12, int max_iter = 25000,
                                  double dt_init = 0.004, double dt_max = 0.04) {
        const int ndof = N * DIM;
        std::vector<double> f(ndof, 0.0), v(ndof, 0.0);
        double dt = dt_init, dt_min = 0.005 * dt_init;
        const double alpha0 = 0.25, f_alpha = 0.99, f_inc = 1.1, f_dec = 0.5;
        double alpha = alpha0;
        int n_pos = 0, n_neg = 0;
        double E = compute_ef_vlist(x, f, Spring{});
        for (int k = 0; k < ndof; ++k) { f[k] += f_ext[k]; E -= f_ext[k] * x[k]; }
        FireResult res;
        for (int it = 0; it < max_iter; ++it) {
            double fmax2 = 0.0, fnorm2 = 0.0, P = 0.0;
            for (int k = 0; k < ndof; ++k) {
                P += f[k] * v[k];
                fnorm2 += f[k] * f[k];
                fmax2 = std::max(fmax2, f[k]*f[k]);
            }
            res.E = E; res.fmax = std::sqrt(fmax2); res.iters = it;
            if (res.fmax < ftol) { res.converged = true; return res; }
            if (P > 0.0) {
                ++n_pos; n_neg = 0;
                if (n_pos > 10) { dt = std::min(dt * f_inc, dt_max); alpha *= f_alpha; }
            } else {
                n_pos = 0; ++n_neg;
                if (n_neg > 500) break;
                for (int k = 0; k < ndof; ++k) { x[k] -= 0.5 * dt * v[k]; v[k] = 0.0; }
                dt = std::max(dt * f_dec, dt_min);
                alpha = alpha0;
            }
            double fn = std::sqrt(fnorm2);
            for (int k = 0; k < ndof; ++k) v[k] += dt * f[k];
            double v2 = 0.0;
            for (int k = 0; k < ndof; ++k) v2 += v[k] * v[k];
            double vn = std::sqrt(v2);
            if (fn > 0.0) {
                double c1 = 1.0 - alpha, c2 = alpha * (vn / fn);
                for (int k = 0; k < ndof; ++k) v[k] = c1 * v[k] + c2 * f[k];
            }
            double smax = 0.0;
            for (int k = 0; k < ndof; ++k) smax = std::max(smax, std::abs(dt * v[k]));
            double scale = (smax > 0.02) ? (0.02 / smax) : 1.0;
            for (int k = 0; k < ndof; ++k) x[k] += scale * dt * v[k];
            E = compute_ef_vlist(x, f, Spring{});
            for (int k = 0; k < ndof; ++k) f[k] += f_ext[k];
        }
        res.converged = (res.fmax < ftol);
        return res;
    }

    // Build neighbor list of adjacent pairs (r_ij / sigma_ij < ratio_cut)
    std::vector<std::pair<int,int>> get_neighbor_pairs(const std::vector<double>& x, double ratio_cut) {
        std::vector<std::pair<int,int>> pairs;
        rebuild_cells(x);
        if (!use_cells) {
            for (int i = 0; i < N; ++i) for (int j = i + 1; j < N; ++j) {
                double r2 = 0.0;
                for (int d = 0; d < DIM; ++d) {
                    double dd = min_img(x[i*DIM+d] - x[j*DIM+d], L, invL);
                    r2 += dd * dd;
                }
                double sij = pair_sigma(sigma[i], sigma[j]);
                if (r2 < ratio_cut * ratio_cut * sij * sij) pairs.emplace_back(i, j);
            }
            return pairs;
        }
        // Note: ratio_cut <= 1.25 here (or <= rcut_max) — for safety check 1.35 * max_s <= cell_size
        // With ratio_cut = 1.25 (exact interacting pairs!), cell_size >= 1.25 * max_s holds strictly!
        if constexpr (DIM == 2) {
            static constexpr int ox[5] = {0, 1, -1, 0, 1};
            static constexpr int oy[5] = {0, 0,  1, 1, 1};
            for (int cy = 0; cy < nc; ++cy) for (int cx = 0; cx < nc; ++cx) {
                int c1 = cx + nc * cy;
                for (int i = head[c1]; i != -1; i = next[i]) {
                    double si = sigma[i];
                    for (int j = next[i]; j != -1; j = next[j]) {
                        double dx = min_img(x[i*2]-x[j*2], L, invL);
                        double dy = min_img(x[i*2+1]-x[j*2+1], L, invL);
                        double sij = pair_sigma(si, sigma[j]);
                        if (dx*dx+dy*dy < ratio_cut*ratio_cut*sij*sij) pairs.emplace_back(i, j);
                    }
                    for (int m = 1; m < 5; ++m) {
                        int c2 = ((cx+ox[m]+nc)%nc) + nc * ((cy+oy[m]+nc)%nc);
                        for (int j = head[c2]; j != -1; j = next[j]) {
                            double dx = min_img(x[i*2]-x[j*2], L, invL);
                            double dy = min_img(x[i*2+1]-x[j*2+1], L, invL);
                            double sij = pair_sigma(si, sigma[j]);
                            if (dx*dx+dy*dy < ratio_cut*ratio_cut*sij*sij) pairs.emplace_back(i, j);
                        }
                    }
                }
            }
        } else {
            static constexpr int offs[13][3] = {
                {1,0,0},{-1,1,0},{0,1,0},{1,1,0},
                {-1,-1,1},{0,-1,1},{1,-1,1},
                {-1,0,1},{0,0,1},{1,0,1},
                {-1,1,1},{0,1,1},{1,1,1}
            };
            for (int cz = 0; cz < nc; ++cz) for (int cy = 0; cy < nc; ++cy) for (int cx = 0; cx < nc; ++cx) {
                int c1 = cx + nc * (cy + nc * cz);
                for (int i = head[c1]; i != -1; i = next[i]) {
                    double si = sigma[i];
                    for (int j = next[i]; j != -1; j = next[j]) {
                        double dx = min_img(x[i*3]-x[j*3], L, invL);
                        double dy = min_img(x[i*3+1]-x[j*3+1], L, invL);
                        double dz = min_img(x[i*3+2]-x[j*3+2], L, invL);
                        double sij = pair_sigma(si, sigma[j]);
                        if (dx*dx+dy*dy+dz*dz < ratio_cut*ratio_cut*sij*sij) pairs.emplace_back(i, j);
                    }
                    for (int m = 0; m < 13; ++m) {
                        int c2 = ((cx+offs[m][0]+nc)%nc) + nc * (((cy+offs[m][1]+nc)%nc) + nc * ((cz+offs[m][2]+nc)%nc));
                        for (int j = head[c2]; j != -1; j = next[j]) {
                            double dx = min_img(x[i*3]-x[j*3], L, invL);
                            double dy = min_img(x[i*3+1]-x[j*3+1], L, invL);
                            double dz = min_img(x[i*3+2]-x[j*3+2], L, invL);
                            double sij = pair_sigma(si, sigma[j]);
                            if (dx*dx+dy*dy+dz*dz < ratio_cut*ratio_cut*sij*sij) pairs.emplace_back(i, j);
                        }
                    }
                }
            }
        }
        return pairs;
    }

    // Distance metrics between two configurations (minimum-image, drift-subtracted)
    double drift_subtracted_disp(const std::vector<double>& a, const std::vector<double>& b,
                                 std::vector<double>& dr, double& dmax, double& norm_sq) const {
        const int ndof = N * DIM;
        dr.resize(ndof);
        double mean[DIM] = {};
        for (int i = 0; i < N; ++i) {
            for (int d = 0; d < DIM; ++d) {
                double dd = min_img(b[i*DIM+d] - a[i*DIM+d], L, invL);
                dr[i*DIM+d] = dd;
                mean[d] += dd;
            }
        }
        for (int d = 0; d < DIM; ++d) mean[d] /= double(N);
        norm_sq = 0.0; dmax = 0.0;
        for (int i = 0; i < N; ++i) {
            double r2 = 0.0;
            for (int d = 0; d < DIM; ++d) {
                dr[i*DIM+d] -= mean[d];
                r2 += dr[i*DIM+d] * dr[i*DIM+d];
            }
            norm_sq += r2;
            if (r2 > dmax) dmax = r2;
        }
        dmax = std::sqrt(dmax);
        return std::sqrt(norm_sq);
    }

        // Compute shear modulus G via finite affine simple shear gamma + non-affine relaxation (Verlet-list accelerated!)
    double compute_shear_modulus(const std::vector<double>& x0, double gamma = 1e-5) {
        // Build padded pair list once for exact small-strain Lees-Edwards evaluation
        double save_skin = vlist_skin;
        vlist_skin = 0.35;
        build_vlist(x0);
        auto pairs_le = vlist_pairs;
        vlist_skin = save_skin;
        auto eval_shear_E = [&](double g, bool relax) -> double {
            std::vector<double> xs(x0);
            for (int i = 0; i < N; ++i) xs[i*DIM] += g * x0[i*DIM+1];
            auto compute_le_ef = [&](const std::vector<double>& xc, std::vector<double>& f) -> double {
                std::fill(f.begin(), f.end(), 0.0);
                double E = 0.0;
                for (const auto& pr : pairs_le) {
                    int i = pr.first, j = pr.second;
                    double dy = xc[i*DIM+1] - xc[j*DIM+1];
                    double wy = std::round(dy * invL);
                    dy -= wy * L;
                    double dx = xc[i*DIM] - xc[j*DIM] - g * wy * L;
                    dx -= L * std::round(dx * invL);
                    double r2 = dx * dx + dy * dy;
                    double dvec[DIM]; dvec[0] = dx; dvec[1] = dy;
                    if constexpr (DIM == 3) {
                        double dz = min_img(xc[i*3+2] - xc[j*3+2], L, invL);
                        dvec[2] = dz; r2 += dz * dz;
                    }
                    double fc = 0.0;
                    double v = pair_energy_force(r2, pair_sigma(sigma[i], sigma[j]), fc);
                    if (v != 0.0 || fc != 0.0) {
                        E += v;
                        for (int d = 0; d < DIM; ++d) {
                            double fd = fc * dvec[d];
                            f[i*DIM+d] += fd; f[j*DIM+d] -= fd;
                        }
                    }
                }
                return E;
            };
            std::vector<double> f(N*DIM, 0.0);
            if (!relax) return compute_le_ef(xs, f);
            std::vector<double> v(N*DIM, 0.0);
            double dt = 0.01, alpha = 0.25; int npos = 0;
            double E = compute_le_ef(xs, f);
            for (int it = 0; it < 4000; ++it) {
                double fmax2 = 0.0, fn2 = 0.0, P = 0.0;
                for (int k = 0; k < N*DIM; ++k) {
                    P += f[k]*v[k]; fn2 += f[k]*f[k]; fmax2 = std::max(fmax2, f[k]*f[k]);
                }
                if (std::sqrt(fmax2) < 1e-11) break;
                if (P > 0.0) { if (++npos > 10) { dt = std::min(dt*1.1, 0.05); alpha *= 0.99; } }
                else { npos = 0; for (int k = 0; k < N*DIM; ++k) { xs[k] -= 0.5*dt*v[k]; v[k] = 0.0; } dt = std::max(dt*0.5, 1e-5); alpha = 0.25; }
                for (int k = 0; k < N*DIM; ++k) v[k] += dt*f[k];
                double vn2 = 0.0; for (int k = 0; k < N*DIM; ++k) vn2 += v[k]*v[k];
                double c1 = 1.0-alpha, c2 = (fn2>0) ? alpha*std::sqrt(vn2/fn2) : 0.0;
                for (int k = 0; k < N*DIM; ++k) { v[k] = c1*v[k] + c2*f[k]; xs[k] += dt*v[k]; }
                E = compute_le_ef(xs, f);
            }
            return E;
        };
        double vol = (DIM == 2) ? (L * L) : (L * L * L);
        double Em = eval_shear_E(-gamma, true);
        double E0 = eval_shear_E(0.0, false);
        double Ep = eval_shear_E(+gamma, true);
        return (Ep - 2.0 * E0 + Em) / (vol * gamma * gamma);
    }

    // Measure string-like particle swap count n_p (Ji et al. 2025: Delta = 0.1)
    int count_string_particles(const std::vector<double>& r0, const std::vector<double>& r1,
                               double delta_str = 0.1) const {
        double d2 = delta_str * delta_str;
        int np = 0;
        for (int i = 0; i < N; ++i) {
            bool hit = false;
            for (int j = 0; j < N; ++j) {
                if (i == j) continue;
                double r2 = 0.0;
                for (int d = 0; d < DIM; ++d) {
                    double dd = min_img(r1[j*DIM+d] - r0[i*DIM+d], L, invL);
                    r2 += dd * dd;
                }
                if (r2 < d2) { hit = true; break; }
            }
            if (hit) ++np;
        }
        return np;
    }

    // Climbing-Image NEB (Henkelman & Jonsson 2000) between r0 and r1
    struct NebResult {
        double E0 = 0.0, E1 = 0.0, E_sad = 0.0;
        double E_bar_f = 0.0, E_bar_b = 0.0;
        double neb_fmax = 0.0;
        int n_int_min = 0;         // strict internal local minima along MEP
        int first_int_min_idx = -1;
        int sad_idx = 0;
        int iters = 0;
        bool converged = false;
        bool single_peak = false;
        bool saddle_verified = false;
        std::vector<double> r_sad; // saddle coordinates
        std::vector<double> r_int; // first intermediate minimum (quenched if found)
        std::vector<double> path_E;
    };

    NebResult run_cineb(const std::vector<double>& r0, const std::vector<double>& r1,
                        int nimg = 15, double k_neb = 2.0, double ftol = 1e-4, int max_iter = 2500,
                        const std::vector<double>* r_guide = nullptr) {
        const int ndof = N * DIM;
        // Drift-subtracted displacement from r0 to r1 (and optional pre-drop guide state!)
        std::vector<double> dr_tot; double dmax_tot = 0.0, nsq_tot = 0.0;
        drift_subtracted_disp(r0, r1, dr_tot, dmax_tot, nsq_tot);

        // Initialize unwrapped images starting at r0
        std::vector<std::vector<double>> R(nimg, std::vector<double>(ndof));
        std::vector<std::vector<double>> F(nimg, std::vector<double>(ndof));
        std::vector<std::vector<double>> V(nimg, std::vector<double>(ndof, 0.0));
        std::vector<std::vector<double>> G(nimg, std::vector<double>(ndof, 0.0)); // NEB forces
        std::vector<double> E(nimg, 0.0);

        // Build shared Verlet list from union of r0/r1 endpoints with TIGHT pad=0.35 (only moving core expands!)
        auto build_union_vlist = [&](double pad) {
            vlist_pairs.clear();
            double dmax_local = 0.0;
            std::vector<double> rmid(ndof);
            for (int i = 0; i < N; ++i) {
                double d2 = 0.0;
                for (int d = 0; d < DIM; ++d) {
                    double dd = min_img(r1[i*DIM+d] - r0[i*DIM+d], L, invL);
                    rmid[i*DIM+d] = r0[i*DIM+d] + 0.5 * dd;
                    d2 += dd * dd;
                }
                dmax_local = std::max(dmax_local, std::sqrt(d2));
            }
            // Per-particle radius bound: max half-disp of i from rmid + pad
            std::vector<double> rpad(N, pad);
            for (int i = 0; i < N; ++i) {
                double hd = 0.0;
                for (int d = 0; d < DIM; ++d) {
                    double dd = min_img(r1[i*DIM+d] - r0[i*DIM+d], L, invL);
                    hd += 0.25 * dd * dd;
                }
                rpad[i] = std::sqrt(hd) + pad;
            }
            // Also include any current image offset if already initialized
            for (int m = 1; m < nimg - 1; ++m) {
                for (int i = 0; i < N; ++i) {
                    double hd = 0.0;
                    for (int d = 0; d < DIM; ++d) {
                        double dd = min_img(R[m][i*DIM+d] - rmid[i*DIM+d], L, invL);
                        hd += dd * dd;
                    }
                    rpad[i] = std::max(rpad[i], std::sqrt(hd) + pad);
                }
            }
            for (int i = 0; i < N; ++i) {
                double si = sigma[i];
                double ri_p = rpad[i];
                for (int j = i + 1; j < N; ++j) {
                    double r2 = 0.0;
                    for (int d = 0; d < DIM; ++d) {
                        double dd = min_img(rmid[i*DIM+d] - rmid[j*DIM+d], L, invL);
                        r2 += dd * dd;
                    }
                    double rc = UC * pair_sigma(si, sigma[j]) + ri_p + rpad[j];
                    if (r2 < rc * rc) vlist_pairs.emplace_back(i, j);
                }
            }
            (void)dmax_local;
        };
        vlist_valid = false;
        double save_skin = vlist_skin;
        // Helper: evaluate NEB image force using the shared padded vlist (super fast — zero cell rebuilds!)
        auto eval_img_ef = [&](const std::vector<double>& x, std::vector<double>& f, bool soft_cap = false) -> double {
            std::fill(f.begin(), f.end(), 0.0);
            double Ei = 0.0;
            for (const auto& pr : vlist_pairs) {
                int i = pr.first, j = pr.second;
                double dvec[DIM]; double r2 = 0.0;
                for (int d = 0; d < DIM; ++d) {
                    double dd = min_img(x[i*DIM+d] - x[j*DIM+d], L, invL);
                    dvec[d] = dd; r2 += dd * dd;
                }
                double fc = 0.0;
                double v = pair_energy_force(r2, pair_sigma(sigma[i], sigma[j]), fc);
                if (soft_cap && fc > 0.0) {
                    double r = std::sqrt(std::max(r2, 1e-12));
                    double fmag = fc * r;
                    if (fmag > 80.0) fc = 80.0 / r;
                }
                if (v != 0.0 || fc != 0.0) {
                    Ei += v;
                    for (int d = 0; d < DIM; ++d) {
                        double fd = fc * dvec[d]; f[i*DIM+d] += fd; f[j*DIM+d] -= fd;
                    }
                }
            }
            return Ei;
        };

        std::vector<double> dr_g;
        bool use_guide = false;
        if (r_guide && r_guide->size() == size_t(ndof)) {
            double dmg = 0, nsg = 0;
            drift_subtracted_disp(r0, *r_guide, dr_g, dmg, nsg);
            if (dmg > 0.02 && dmg < 2.5 * std::max(dmax_tot, 0.2)) use_guide = true;
        }
        int imid = nimg / 2;
        for (int m = 0; m < nimg; ++m) {
            if (use_guide) {
                if (m <= imid) {
                    double s = double(m) / double(imid);
                    for (int k = 0; k < ndof; ++k) R[m][k] = r0[k] + s * dr_g[k];
                } else {
                    double s = double(m - imid) / double(nimg - 1 - imid);
                    for (int k = 0; k < ndof; ++k) R[m][k] = r0[k] + (1.0 - s) * dr_g[k] + s * dr_tot[k];
                }
            } else {
                double s = double(m) / double(nimg - 1);
                for (int k = 0; k < ndof; ++k) R[m][k] = r0[k] + s * dr_tot[k];
            }
        }
        build_union_vlist(0.40);
        for (int m = 0; m < nimg; ++m) E[m] = eval_img_ef(R[m], F[m], false);

        NebResult res;
        res.E0 = E[0];
        res.E1 = E[nimg - 1];
        // Soft-core de-overlap pre-relaxation ONLY if initial path has huge pair-overlap spikes (e.g. particle swap)
        double E_init_max = *std::max_element(E.begin(), E.end());
        if (E_init_max > E[0] + 20.0) {
            // If giant multi-particle jump already exceeds dmax>2.5, skip expensive overlap relaxation (mark non-elementary)
            if (dmax_tot > 2.5) {
                res.E_sad = E_init_max; res.E_bar_f = E_init_max - E[0]; res.E_bar_b = E_init_max - E[nimg-1];
                res.converged = false; res.single_peak = false; res.r_sad = R[nimg/2]; res.path_E = E;
                vlist_skin = save_skin; vlist_valid = false;
                return res;
            }
            std::vector<double> fs(ndof);
            for (int sit = 0; sit < 180; ++sit) {
                double smax_d = 0.0;
                for (int m = 1; m < nimg - 1; ++m) {
                    eval_img_ef(R[m], fs, true);
                    for (int k = 0; k < ndof; ++k) {
                        double f_band = 5.0 * (R[m-1][k] + R[m+1][k] - 2.0 * R[m][k]);
                        double dx = 0.002 * (fs[k] + f_band);
                        if (dx > 0.02) dx = 0.02; else if (dx < -0.02) dx = -0.02;
                        R[m][k] += dx;
                        smax_d = std::max(smax_d, std::abs(dx));
                    }
                }
                if (sit % 60 == 59) build_union_vlist(0.40);
                if (smax_d < 1e-4) break;
            }
            build_union_vlist(0.40);
            for (int m = 0; m < nimg; ++m) E[m] = eval_img_ef(R[m], F[m], false);
        }
        double dt = 0.01;
        double dt_min = 1e-5, dt_max = 0.04;
        double alpha = 0.25;
        int n_pos = 0, n_neg = 0;
        bool use_ci = false;
        std::vector<double> tau(ndof), dp(ndof), dm(ndof);

        for (int it = 0; it < max_iter; ++it) {
            // Find highest internal image
            int imax = 1;
            for (int m = 2; m < nimg - 1; ++m) if (E[m] > E[imax]) imax = m;

            double max_gf = 0.0;
            for (int m = 1; m < nimg - 1; ++m) {
                double Ep = E[m + 1], Em = E[m - 1], Ei = E[m];
                double dEmax = std::max(std::abs(Ep - Ei), std::abs(Em - Ei));
                double dEmin = std::min(std::abs(Ep - Ei), std::abs(Em - Ei));
                for (int k = 0; k < ndof; ++k) {
                    dp[k] = R[m + 1][k] - R[m][k];
                    dm[k] = R[m][k] - R[m - 1][k];
                }
                if (Ep > Ei && Ei > Em) {
                    tau = dp;
                } else if (Ep < Ei && Ei < Em) {
                    tau = dm;
                } else if (Ep > Em) {
                    for (int k = 0; k < ndof; ++k) tau[k] = dp[k] * dEmax + dm[k] * dEmin;
                } else {
                    for (int k = 0; k < ndof; ++k) tau[k] = dp[k] * dEmin + dm[k] * dEmax;
                }
                double tn = 0.0;
                for (int k = 0; k < ndof; ++k) tn += tau[k] * tau[k];
                tn = std::sqrt(tn);
                if (tn > 1e-16) { for (int k = 0; k < ndof; ++k) tau[k] /= tn; }
                else {
                    for (int k = 0; k < ndof; ++k) tau[k] = dp[k] + dm[k];
                    tn = 0.0; for (int k = 0; k < ndof; ++k) tn += tau[k]*tau[k];
                    tn = std::sqrt(tn);
                    if (tn > 1e-16) for (int k = 0; k < ndof; ++k) tau[k] /= tn;
                }
                double fdot = 0.0;
                for (int k = 0; k < ndof; ++k) fdot += F[m][k] * tau[k];
                if (use_ci && m == imax) {
                    for (int k = 0; k < ndof; ++k) G[m][k] = F[m][k] - 2.0 * fdot * tau[k];
                } else {
                    double np2 = 0.0, nm2 = 0.0;
                    for (int k = 0; k < ndof; ++k) { np2 += dp[k]*dp[k]; nm2 += dm[k]*dm[k]; }
                    double fs = k_neb * (std::sqrt(np2) - std::sqrt(nm2));
                    for (int k = 0; k < ndof; ++k) G[m][k] = F[m][k] - fdot * tau[k] + fs * tau[k];
                }
                // Convergence tracked on perp force (or full CI force)
                double gnorm2 = 0.0;
                for (int k = 0; k < ndof; ++k) {
                    double perp = F[m][k] - fdot * tau[k];
                    gnorm2 = std::max(gnorm2, (use_ci && m == imax) ? (G[m][k]*G[m][k]) : (perp*perp));
                }
                max_gf = std::max(max_gf, std::sqrt(gnorm2));
            }
            res.neb_fmax = max_gf;
            res.iters = it;
            double E_cur_max = *std::max_element(E.begin(), E.end());
            // NEVER turn on Climbing Image while an unrelaxed hard-core overlap spike (E - E0 > 40) exists!
            if (!use_ci && E_cur_max < E[0] + 40.0 && (it >= 200 || max_gf < 20.0 * ftol)) use_ci = true;
            if (use_ci && max_gf < ftol) {
                res.converged = true;
                break;
            }
            // Abort hopelessly unrelaxed overlap spikes early instead of burning max_iter
            if (it > 120 && E_cur_max > E[0] + 100.0) {
                res.converged = false;
                break;
            }
            // Global FIRE step over movable images
            double P = 0.0, gn2 = 0.0;
            for (int m = 1; m < nimg - 1; ++m)
                for (int k = 0; k < ndof; ++k) { P += G[m][k] * V[m][k]; gn2 += G[m][k] * G[m][k]; }
            if (P > 0.0) {
                ++n_pos; n_neg = 0;
                if (n_pos > 10) { dt = std::min(dt * 1.1, dt_max); alpha *= 0.99; }
            } else {
                n_pos = 0; ++n_neg;
                if (n_neg > 500) break;
                for (int m = 1; m < nimg - 1; ++m)
                    for (int k = 0; k < ndof; ++k) { R[m][k] -= 0.5 * dt * V[m][k]; V[m][k] = 0.0; }
                dt = std::max(dt * 0.5, dt_min);
                alpha = 0.25;
            }
            double vn2 = 0.0;
            for (int m = 1; m < nimg - 1; ++m)
                for (int k = 0; k < ndof; ++k) { V[m][k] += dt * G[m][k]; vn2 += V[m][k] * V[m][k]; }
            double gn = std::sqrt(gn2), vn = std::sqrt(vn2);
            double c1 = 1.0 - alpha, c2 = (gn > 0.0) ? (alpha * vn / gn) : 0.0;
            double smax = 0.0;
            for (int m = 1; m < nimg - 1; ++m)
                for (int k = 0; k < ndof; ++k) {
                    V[m][k] = c1 * V[m][k] + c2 * G[m][k];
                    smax = std::max(smax, std::abs(dt * V[m][k]));
                }
            double sc = (smax > 0.025) ? (0.025 / smax) : 1.0;
            for (int m = 1; m < nimg - 1; ++m) {
                for (int k = 0; k < ndof; ++k) R[m][k] += sc * dt * V[m][k];
                E[m] = eval_img_ef(R[m], F[m]);
            }
            if (!std::isfinite(gn2) || !std::isfinite(E[imax])) { res.converged = false; break; }
            if (it % 150 == 149) {
                build_union_vlist(0.40);
            }
        }
        vlist_skin = save_skin;
        vlist_valid = false;

        // Analyze MEP profile for single vs multiple barriers
        res.path_E = E;
        double e_tol = 1e-4;
        // Identify strict internal minima (significant dip relative to neighbors on both sides)
        int imax = 0;
        for (int m = 1; m < nimg; ++m) if (E[m] > E[imax]) imax = m;
        res.sad_idx = imax;
        res.E_sad = E[imax];
        res.E_bar_f = res.E_sad - res.E0;
        res.E_bar_b = res.E_sad - res.E1;
        res.r_sad = R[imax];

        int n_int = 0;
        int first_min = -1;
        for (int m = 1; m < nimg - 1; ++m) {
            if (E[m] < E[m - 1] - e_tol && E[m] < E[m + 1] - e_tol) {
                ++n_int;
                if (first_min == -1) first_min = m;
            }
        }
        // Also detect flat/shoulder internal basin by checking if any m in (1, nimg-2) quenches to a distinct IS!
        // Only do the expensive check at the deepest local dip if n_int > 0, or verify monotonicity around imax
        res.n_int_min = n_int;
        res.first_int_min_idx = first_min;
        if (n_int > 0) {
            res.r_int = R[first_min];
            minimize_fire(res.r_int, 1e-11, 20000);
            res.single_peak = false;
        } else {
            // Check strict unimodality (ignoring < e_tol ripple)
            int n_peaks = 0;
            for (int m = 1; m < nimg - 1; ++m)
                if (E[m] >= E[m - 1] && E[m] >= E[m + 1] && (E[m] > E[m-1] + e_tol || E[m] > E[m+1] + e_tol))
                    ++n_peaks;
            res.single_peak = (n_peaks <= 1 && imax > 0 && imax < nimg - 1);
            // Saddle connection check: step +/- eps along tangent at imax and quench!
            if (res.single_peak) {
                std::vector<double> tdir(ndof);
                for (int k = 0; k < ndof; ++k) tdir[k] = R[imax+1][k] - R[imax-1][k];
                double tn = 0.0; for (int k = 0; k < ndof; ++k) tn += tdir[k]*tdir[k];
                tn = std::sqrt(tn);
                if (tn > 1e-12) {
                    for (int k = 0; k < ndof; ++k) tdir[k] /= tn;
                    std::vector<double> rm(ndof), rp(ndof);
                    double eps_push = 0.02;
                    for (int k = 0; k < ndof; ++k) {
                        rm[k] = R[imax][k] - eps_push * tdir[k];
                        rp[k] = R[imax][k] + eps_push * tdir[k];
                    }
                    minimize_fire(rm, 1e-10, 15000);
                    minimize_fire(rp, 1e-10, 15000);
                    std::vector<double> tmp;
                    double dm0 = 0, dp1 = 0, ns = 0;
                    drift_subtracted_disp(r0, rm, tmp, dm0, ns);
                    drift_subtracted_disp(r1, rp, tmp, dp1, ns);
                    if (dm0 < 0.02 && dp1 < 0.02) {
                        res.saddle_verified = true;
                    } else {
                        // One side fell into a hidden intermediate IS!
                        double d10 = 0;
                        drift_subtracted_disp(r0, rp, tmp, d10, ns);
                        if (dm0 >= 0.02) {
                            double dm1 = 0;
                            drift_subtracted_disp(r1, rm, tmp, dm1, ns);
                            if (dm1 >= 0.02) { res.r_int = rm; res.n_int_min = 1; res.single_peak = false; }
                        } else if (dp1 >= 0.02 && d10 >= 0.02) {
                            res.r_int = rp; res.n_int_min = 1; res.single_peak = false;
                        }
                    }
                }
            }
        }
        return res;
    }

    // Write displacement field summary line + optional full radial/particle dump
    struct EventRecord {
        int cfg_id = 0;
        int pair_a = -1, pair_b = -1;
        std::string source = "aseer"; // "aseer" or "thermal_md"
        double E0 = 0.0, E1 = 0.0, E_sad = 0.0;
        double E_bar_f = 0.0, E_bar_b = 0.0;
        double neb_fmax = 0.0;
        bool neb_conv = false, single_peak = false, saddle_verified = false;
        int n_splits = 0;
        int n_string = 0;
        double dr_norm2 = 0.0, dr_max = 0.0, V_pr = 0.0;
        double dr_sad_norm2 = 0.0, dr_sad_max = 0.0, V_sad_pr = 0.0;
        // Pre-split cascade values (if n_splits > 0)
        double pre_norm2 = 0.0, pre_max = 0.0, pre_V_pr = 0.0;
        int pre_n_string = 0;
        double dr_push = 0.0;
        double spring_comp = 0.0;
    };

    void write_event_particles(std::ofstream& fp, int ev_id, int cfg_id,
                               const std::vector<double>& r0,
                               const std::vector<double>& r1,
                               const std::vector<double>& r_sad,
                               const std::string& tag) const {
        std::vector<double> dr_is, dr_s;
        double dm1 = 0, ns1 = 0, dm2 = 0, ns2 = 0;
        drift_subtracted_disp(r0, r1, dr_is, dm1, ns1);
        drift_subtracted_disp(r0, r_sad, dr_s, dm2, ns2);
        fp << "#EVENT " << ev_id << " " << cfg_id << " " << tag << " " << N << " "
           << std::setprecision(10) << L << "\n";
        for (int i = 0; i < N; ++i) {
            fp << std::setprecision(7) << sigma[i];
            for (int d = 0; d < DIM; ++d) fp << " " << wrap(r0[i*DIM+d], L);
            for (int d = 0; d < DIM; ++d) fp << " " << dr_is[i*DIM+d];
            for (int d = 0; d < DIM; ++d) fp << " " << dr_s[i*DIM+d];
            fp << "\n";
        }
    }

    // Minimal NVT Velocity-Verlet Langevin MD (for thermal event verification!)
    void md_nvt_step_loop(std::vector<double>& x, std::vector<double>& vel, std::vector<double>& f,
                          double T, double dt, int nsteps, double gamma_ld, std::mt19937_64& rng) {
        const int ndof = N * DIM;
        std::normal_distribution<double> N01(0.0, 1.0);
        double c1 = std::exp(-gamma_ld * dt);
        double c2 = std::sqrt(T * (1.0 - c1 * c1));
        for (int st = 0; st < nsteps; ++st) {
            // BAOAB integrator (exact NVT sampling!)
            for (int k = 0; k < ndof; ++k) vel[k] += 0.5 * dt * f[k];
            for (int k = 0; k < ndof; ++k) x[k] += 0.5 * dt * vel[k];
            for (int k = 0; k < ndof; ++k) vel[k] = c1 * vel[k] + c2 * N01(rng);
            for (int k = 0; k < ndof; ++k) x[k] += 0.5 * dt * vel[k];
            if (st % 20 == 0) wrap_all(x);
            compute_ef(x, f, Spring{}, true);
            for (int k = 0; k < ndof; ++k) vel[k] += 0.5 * dt * f[k];
        }
    }
};

static void compute_disp_stats(int N, const std::vector<double>& dr, double& n2, double& dmax, double& V_pr) {
    n2 = 0.0; double n4 = 0.0; dmax = 0.0;
    for (int i = 0; i < N; ++i) {
        double r2 = 0.0;
        for (int d = 0; d < DIM; ++d) r2 += dr[i*DIM+d] * dr[i*DIM+d];
        n2 += r2;
        n4 += r2 * r2;
        if (r2 > dmax) dmax = r2;
    }
    dmax = std::sqrt(dmax);
    V_pr = (n4 > 0.0) ? (n2 * n2 / n4) : 0.0;
}

static bool is_duplicate_IS(const System& sys, const std::vector<double>& r_cand,
                            const std::vector<std::vector<double>>& seen, double d_thresh = 0.03) {
    std::vector<double> tmp;
    for (const auto& s : seen) {
        double dm = 0.0, ns = 0.0;
        sys.drift_subtracted_disp(s, r_cand, tmp, dm, ns);
        if (dm < d_thresh) return true;
    }
    return false;
}

// =========================================================================
// Selftest mode: potential continuity, FD forces, mean sigma, swap equipartition,
// FIRE convergence, CI-NEB, synthetic dipole response
// =========================================================================
static int run_selftest() {
    std::cout << "=== SELFTEST DIM=" << DIM << " ===\n";
    // 1. Potential continuity at uc = 1.25 (exact analytic v, v', v'' + check v''' finite-diff!)
    double fc = 0.0;
    double vc = pair_energy_force(UC2 - 1e-12, 1.0, fc);
    double v_exact = std::pow(UC, -12) + C0 + C1 * UC2 + C2 * UC2 * UC2;
    double vp_exact = -12.0 * std::pow(UC, -13) + 2.0 * C1 * UC + 4.0 * C2 * UC2 * UC;
    double vpp_exact = 156.0 * std::pow(UC, -14) + 2.0 * C1 + 12.0 * C2 * UC2;
    double eps = 1e-5;
    double v1 = pair_energy_only((UC - eps)*(UC - eps), 1.0);
    double v2 = pair_energy_only((UC - 2*eps)*(UC - 2*eps), 1.0);
    double v3 = pair_energy_only((UC - 3*eps)*(UC - 3*eps), 1.0);
    double dv_dr = (v1 - v2) / eps;
    double d2v = (v1 - 2.0*v2 + v3) / (eps * eps);
    std::cout << std::scientific << std::setprecision(4)
              << "Potential at uc: v=" << v_exact << " vp=" << vp_exact << " vpp=" << vpp_exact
              << " | vc=" << vc << " fcoeff=" << fc
              << " fd_dv=" << dv_dr << " fd_d2v(O(eps)*v''')=" << d2v << "\n";
    if (std::abs(v_exact) > 1e-14 || std::abs(vp_exact) > 1e-13 || std::abs(vpp_exact) > 1e-12
        || std::abs(vc) > 1e-12 || std::abs(fc) > 1e-9 || std::abs(d2v) > 5e-3) {
        std::cerr << "FAIL potential continuity!\n";
        return 1;
    }

    // 2. FD force check on equilibrated small box
    std::mt19937_64 rng(42);
    System sys;
    int N = (DIM == 2) ? 200 : 250;
    sys.init_box(N, DIM == 2 ? 1.01 : 1.02);
    sys.draw_polydisperse(rng);
    sys.init_random_positions(rng);
    double mean_s = std::accumulate(sys.sigma.begin(), sys.sigma.end(), 0.0) / double(N);
    double var_s = 0.0;
    for (double s : sys.sigma) var_s += (s - mean_s)*(s - mean_s);
    double delta_poly = std::sqrt(var_s / double(N)) / mean_s;
    std::cout << std::fixed << std::setprecision(6)
              << "N=" << N << " L=" << sys.L << " nc=" << sys.nc
              << " mean_sigma=" << mean_s << " delta_poly=" << delta_poly << "\n";

    // Relax slightly with FIRE then run a short high-T swap-MC
    sys.minimize_fire(sys.pos, 1e-6, 3000);
    double dr_max = 0.25, ad = 0, as = 0;
    sys.swap_mc_sweeps(1000, 0.20, 0.2, dr_max, 0.25, rng, ad, as, true);
    std::cout << "Swap-MC T=0.20: acc_disp=" << ad << " acc_swap=" << as
              << " dr_max=" << dr_max << " E/N=" << sys.compute_energy_only(sys.pos)/N << "\n";

    // Verify FD force with and without spring
    Spring sp; sp.active = true; sp.a = 0; sp.b = 1; sp.k = 50.0; sp.r_rest = 1.1;
    std::vector<double> f(N*DIM, 0.0);
    sys.compute_ef(sys.pos, f, sp, true);
    double max_err = 0.0;
    double h = 1e-6;
    for (int k = 0; k < std::min(N*DIM, 30); ++k) {
        std::vector<double> xp(sys.pos), xm(sys.pos), ft(N*DIM);
        xp[k] += h; xm[k] -= h;
        double Ep = sys.compute_ef(xp, ft, sp, true);
        double Em = sys.compute_ef(xm, ft, sp, true);
        double f_fd = -(Ep - Em) / (2.0 * h);
        max_err = std::max(max_err, std::abs(f[k] - f_fd));
    }
    std::cout << std::scientific << std::setprecision(3) << "Max force FD error (with spring): " << max_err << "\n";
    if (max_err > 1e-6) { std::cerr << "FAIL force FD!\n"; return 1; }

    // Verify cell-list energy vs O(N^2) energy
    double e_cell = sys.compute_energy_only(sys.pos);
    bool save_uc = sys.use_cells; sys.use_cells = false;
    double e_direct = sys.compute_energy_only(sys.pos);
    sys.use_cells = save_uc;
        // Verify Verlet list energy == direct energy!
        double ev_vl = 0.0; std::vector<double> f_vl(N*DIM, 0.0);
        sys.vlist_valid = false;
        ev_vl = sys.compute_ef_vlist(sys.pos, f_vl, sp);
        double ev_dr = sys.compute_ef(sys.pos, f, sp, true);
        std::cout << "Cell vs direct energy diff: " << std::abs(e_cell - e_direct)
                  << " | Verlet vs direct: " << std::abs(ev_vl - ev_dr) << "\n";
        if (std::abs(e_cell - e_direct) > 1e-11 || std::abs(ev_vl - ev_dr) > 1e-11) { std::cerr << "FAIL cell/vlist!\n"; return 1; }

    // Verify single-particle energy delta for swap move vs full recompute
    double e_before = sys.compute_energy_only(sys.pos);
    int i0 = 3, j0 = 17;
    double si = sys.sigma[i0], sj = sys.sigma[j0];
    double dE_loc = (sys.particle_energy(i0, &sys.pos[i0*DIM], sj, j0)
                   + sys.particle_energy(j0, &sys.pos[j0*DIM], si, i0))
                  - (sys.particle_energy(i0, &sys.pos[i0*DIM], si, j0)
                   + sys.particle_energy(j0, &sys.pos[j0*DIM], sj, i0));
    std::swap(sys.sigma[i0], sys.sigma[j0]);
    double e_after = sys.compute_energy_only(sys.pos);
    std::swap(sys.sigma[i0], sys.sigma[j0]);
    std::cout << "Swap dE local vs full diff: " << std::abs(dE_loc - (e_after - e_before)) << "\n";
    if (std::abs(dE_loc - (e_after - e_before)) > 1e-11) { std::cerr << "FAIL swap dE!\n"; return 1; }

    // Verify FIRE convergence & shear modulus
    auto fr = sys.minimize_fire(sys.pos, 1e-11, 20000);
    double G = sys.compute_shear_modulus(sys.pos, 1e-5);
    std::cout << std::fixed << std::setprecision(6)
              << "FIRE: conv=" << fr.converged << " iters=" << fr.iters
              << " fmax=" << std::scientific << fr.fmax << std::fixed
              << " E_IS/N=" << fr.E/N << " G=" << G << "\n";

    // Test 1 ASEER push + CI-NEB!
    auto pairs = sys.get_neighbor_pairs(sys.pos, 1.25);
    std::cout << "Neighbor pairs (r/sij<1.25): " << pairs.size() << " (" << double(pairs.size())/N << "/particle)\n";
    int found = 0;
    for (size_t pidx = 0; pidx < pairs.size() && found < 3; ++pidx) {
        int a = pairs[pidx].first, b = pairs[pidx].second;
        Vec dv = min_img_vec(
            [&]{ Vec v; for(int d=0;d<DIM;++d) v[d]=sys.pos[a*DIM+d]; return v; }(),
            [&]{ Vec v; for(int d=0;d<DIM;++d) v[d]=sys.pos[b*DIM+d]; return v; }(),
            sys.L, sys.invL);
        double r0_ab = norm(dv);
        std::vector<double> x = sys.pos, x_pre_st = sys.pos;
        Spring sp2; sp2.active = true; sp2.a = a; sp2.b = b; sp2.k = 100.0;
        double dr_step = 0.015;
        double prev_fsp = 0.0;
        for (int s = 1; s <= 60; ++s) {
            sp2.r_rest = r0_ab + s * dr_step;
            sys.minimize_fire(x, 1e-7, 4000, sp2, 0.005, 0.04);
            Vec dv2;
            for (int d = 0; d < DIM; ++d) dv2[d] = min_img(x[a*DIM+d]-x[b*DIM+d], sys.L, sys.invL);
            double r_ab = norm(dv2);
            double fsp = 2.0 * sp2.k * (sp2.r_rest - r_ab);
            if (s > 1 && fsp < prev_fsp - 0.5) {
                std::vector<double> x_try(x);
                sys.minimize_fire(x_try, 1e-11, 15000);
                std::vector<double> dr; double dm = 0, ns = 0;
                sys.drift_subtracted_disp(sys.pos, x_try, dr, dm, ns);
                if (dm > 0.03) {
                    auto neb = sys.run_cineb(sys.pos, x_try, 13, 2.0, 5e-4, 1500, &x_pre_st);
                    double comp = (sp2.r_rest - r_ab) / sp2.r_rest;
                    std::cout << "  Event " << found << " pair(" << a << "," << b << ") dr=" << s*dr_step
                              << " comp=" << comp << " dmax=" << dm << " E_bar=" << neb.E_bar_f
                              << " neb_conv=" << neb.converged << " single=" << neb.single_peak
                              << " sad_ver=" << neb.saddle_verified << " n_int=" << neb.n_int_min
                              << " iters=" << neb.iters << " neb_fmax=" << std::scientific << neb.neb_fmax << std::fixed << "\n";
                    ++found;
                    break;
                }
            }
            prev_fsp = fsp;
            x_pre_st = x;
        }
    }
    std::cout << "=== SELFTEST PASSED ===\n";
    return 0;
}

// =========================================================================
// Main simulation driver
// =========================================================================
struct Config {
    std::string mode = "run";
    int N = (DIM == 2 ? 1000 : 1500);
    double rho = (DIM == 2 ? 1.01 : 1.02);
    double T = (DIM == 2 ? 0.101 : 0.104);
    int n_cfgs = 1;
    int eq_sweeps = 20000;
    int prod_gap_sweeps = 10000;
    double p_swap = 0.2;
    double dsig_swap = 0.25;
    int max_pushes = 200;
    double k_spring = 120.0;
    double dr_step = 0.04;
    double dr_max_push = 1.28;
    double push_ftol = 1e-4;
    int push_max_iter = 450;
    int n_neb = 15;
    double k_neb = 2.0;
    double neb_ftol = 2e-4;
    int neb_max_iter = 2500;
    int n_dipoles = 12;
    double f_dipole = 1e-4;
    int dump_particles_limit = 60; // max particle fields saved per config (sampled across E bins + low-E!)
    int thermal_md_steps = 0;      // if >0, also harvest thermally driven IS-to-IS transitions via NVT MD!
    int thermal_sample_every = 500;
    uint64_t seed = 12345;
    std::string out_prefix = "out";
};

static Config parse_args(int argc, char** argv) {
    Config c;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next_val = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << a << "\n"; std::exit(2); }
            return argv[++i];
        };
        if (a == "--mode") c.mode = next_val();
        else if (a == "--N") c.N = std::stoi(next_val());
        else if (a == "--rho") c.rho = std::stod(next_val());
        else if (a == "--T") c.T = std::stod(next_val());
        else if (a == "--n_cfgs") c.n_cfgs = std::stoi(next_val());
        else if (a == "--eq_sweeps") c.eq_sweeps = std::stoi(next_val());
        else if (a == "--prod_gap") c.prod_gap_sweeps = std::stoi(next_val());
        else if (a == "--p_swap") c.p_swap = std::stod(next_val());
        else if (a == "--dsig_swap") c.dsig_swap = std::stod(next_val());
        else if (a == "--max_pushes") c.max_pushes = std::stoi(next_val());
        else if (a == "--k_spring") c.k_spring = std::stod(next_val());
        else if (a == "--dr_step") c.dr_step = std::stod(next_val());
        else if (a == "--dr_max_push") c.dr_max_push = std::stod(next_val());
        else if (a == "--push_ftol") c.push_ftol = std::stod(next_val());
        else if (a == "--push_max_iter") c.push_max_iter = std::stoi(next_val());
        else if (a == "--n_neb") c.n_neb = std::stoi(next_val());
        else if (a == "--k_neb") c.k_neb = std::stod(next_val());
        else if (a == "--neb_ftol") c.neb_ftol = std::stod(next_val());
        else if (a == "--neb_max_iter") c.neb_max_iter = std::stoi(next_val());
        else if (a == "--n_dipoles") c.n_dipoles = std::stoi(next_val());
        else if (a == "--f_dipole") c.f_dipole = std::stod(next_val());
        else if (a == "--dump_limit") c.dump_particles_limit = std::stoi(next_val());
        else if (a == "--thermal_md_steps") c.thermal_md_steps = std::stoi(next_val());
        else if (a == "--thermal_sample_every") c.thermal_sample_every = std::stoi(next_val());
        else if (a == "--seed") c.seed = std::stoull(next_val());
        else if (a == "--out") c.out_prefix = next_val();
        else { std::cerr << "Unknown arg: " << a << "\n"; std::exit(2); }
    }
    return c;
}

int main(int argc, char** argv) {
    Config cfg = parse_args(argc, argv);
    if (cfg.mode == "selftest") return run_selftest();

    auto t_start = std::chrono::steady_clock::now();
    std::mt19937_64 rng(cfg.seed);

    System sys;
    sys.init_box(cfg.N, cfg.rho);
    sys.draw_polydisperse(rng);
    sys.init_random_positions(rng);

    // Output files
    std::ofstream f_ev(cfg.out_prefix + "_events.csv");
    std::ofstream f_pt(cfg.out_prefix + "_particles.txt");
    std::ofstream f_dp(cfg.out_prefix + "_dipoles.txt");
    std::ofstream f_eq(cfg.out_prefix + "_equil.csv");
    f_ev << "ev_id,cfg_id,source,pair_a,pair_b,E0,E1,E_sad,E_bar_f,E_bar_b,dE_IS,"
         << "neb_fmax,neb_conv,single_peak,saddle_ver,n_splits,n_string,"
         << "dr_norm2,dr_max,V_pr,dr_sad_norm2,dr_sad_max,V_sad_pr,"
         << "pre_norm2,pre_max,pre_V_pr,pre_n_string,dr_push,spring_comp,saved_field\n";
    f_eq << "cfg_id,T,N,L,E_eq_first_half,E_eq_second_half,E_IS,G_shear,n_pairs,n_unique,n_elem,n_split,n_th_elem,acc_disp,acc_swap,wall_s\n";

    // Gentle initial quench from lattice-jittered start
    sys.minimize_fire(sys.pos, 1e-5, 2000);
    double dr_mc = 0.25, acc_d = 0.0, acc_s = 0.0;
    // High-T mixing burn-in first so configurations start from fully randomized liquid
    sys.swap_mc_sweeps(1000, std::max(0.4, cfg.T * 2.0), cfg.p_swap, dr_mc, cfg.dsig_swap, rng, acc_d, acc_s, true);

    int global_ev_id = 0;

    for (int cid = 0; cid < cfg.n_cfgs; ++cid) {
        auto tc0 = std::chrono::steady_clock::now();
        int sw_tot = (cid == 0) ? cfg.eq_sweeps : cfg.prod_gap_sweeps;
        int sw_half = sw_tot / 2;
        // Equilibrate in two halves and monitor potential energy stationarity (zero aging drift!)
        int n_samp = 10;
        int sw_chunk = std::max(1, sw_half / n_samp);
        double e1_sum = 0.0, e2_sum = 0.0;
        for (int s = 0; s < n_samp; ++s) {
            sys.swap_mc_sweeps(sw_chunk, cfg.T, cfg.p_swap, dr_mc, cfg.dsig_swap, rng, acc_d, acc_s, (cid == 0 && s < 4));
            e1_sum += sys.compute_energy_only(sys.pos) / double(cfg.N);
        }
        for (int s = 0; s < n_samp; ++s) {
            sys.swap_mc_sweeps(sw_chunk, cfg.T, cfg.p_swap, dr_mc, cfg.dsig_swap, rng, acc_d, acc_s, false);
            e2_sum += sys.compute_energy_only(sys.pos) / double(cfg.N);
        }
        double E_h1 = e1_sum / double(n_samp);
        double E_h2 = e2_sum / double(n_samp);

        // Quench to IS0
        auto t_q0 = std::chrono::steady_clock::now();
        std::vector<double> r0 = sys.pos;
        auto fr0 = sys.minimize_fire(r0, 1e-11, 25000);
        double E0 = fr0.E;
        auto t_g0 = std::chrono::steady_clock::now();
        double G_shear = sys.compute_shear_modulus(r0, 1e-5);
        auto t_g1 = std::chrono::steady_clock::now();

        // Neighbor pairs (interacting pairs r/sij < 1.25; exact analog of Voronoi neighbors for soft spheres)
        auto pairs = sys.get_neighbor_pairs(r0, 1.25);
        std::shuffle(pairs.begin(), pairs.end(), rng);

        // Dipole linear response fields (measure elastic far-field & non-affine D2min baseline!)
        auto t_d0 = std::chrono::steady_clock::now();
        int ndip = std::min(cfg.n_dipoles, int(pairs.size()));
        for (int di = 0; di < ndip; ++di) {
            int a = pairs[di].first, b = pairs[di].second;
            double dv[DIM]; double r2 = 0.0;
            for (int d = 0; d < DIM; ++d) { dv[d] = min_img(r0[a*DIM+d]-r0[b*DIM+d], sys.L, sys.invL); r2 += dv[d]*dv[d]; }
            double rab = std::sqrt(r2);
            if (rab < 1e-10) continue;
            std::vector<double> f_ext(cfg.N * DIM, 0.0);
            for (int d = 0; d < DIM; ++d) {
                double u = dv[d] / rab;
                f_ext[a*DIM+d] += cfg.f_dipole * u;
                f_ext[b*DIM+d] -= cfg.f_dipole * u;
            }
            std::vector<double> xd = r0;
            auto frd = sys.minimize_fire_extf(xd, f_ext, 1e-12, 20000);
            std::vector<double> du; double dmd = 0.0, nsd = 0.0;
            sys.drift_subtracted_disp(r0, xd, du, dmd, nsd);
            f_dp << "#DIPOLE " << cid << " " << di << " " << a << " " << b << " "
                 << cfg.N << " " << std::setprecision(10) << sys.L << " " << cfg.f_dipole << " "
                 << std::scientific << frd.fmax << "\n";
            for (int i = 0; i < cfg.N; ++i) {
                f_dp << std::setprecision(7) << sys.sigma[i];
                for (int d = 0; d < DIM; ++d) f_dp << " " << wrap(r0[i*DIM+d], sys.L);
                for (int d = 0; d < DIM; ++d) f_dp << " " << std::scientific << du[i*DIM+d] / cfg.f_dipole;
                f_dp << std::fixed << "\n";
            }
        }
        auto t_d1 = std::chrono::steady_clock::now();
        double push_sec = 0.0, neb_sec = 0.0;

        // ASEER catalog extraction
        std::vector<std::vector<double>> seen_IS;
        int npush = std::min(cfg.max_pushes, int(pairs.size()));
        int n_unique = 0, n_elem = 0, n_split_cnt = 0;
        int saved_this_cfg = 0;

        // First collect all candidate events for this config, then dump particle fields cleanly
        struct CandSave {
            System::EventRecord rec;
            std::vector<double> r1;
            std::vector<double> rsad;
        };
        std::vector<CandSave> cands;

        for (int pi = 0; pi < npush; ++pi) {
            int a = pairs[pi].first, b = pairs[pi].second;
            double r0_ab2 = 0.0;
            for (int d = 0; d < DIM; ++d) {
                double dd = min_img(r0[a*DIM+d] - r0[b*DIM+d], sys.L, sys.invL);
                r0_ab2 += dd * dd;
            }
            double r0_ab = std::sqrt(r0_ab2);
            std::vector<double> x = r0, x_pre = r0;
            Spring sp; sp.active = true; sp.a = a; sp.b = b; sp.k = cfg.k_spring;
            double prev_fsp = 0.0;
            double prev_etot = E0;
            int nsteps = int(std::ceil(cfg.dr_max_push / cfg.dr_step));
            bool found_ev = false;
            std::vector<double> x_cand;
            double dr_hit = 0.0, comp_hit = 0.0;

            auto tp0 = std::chrono::steady_clock::now();
            for (int s = 1; s <= nsteps; ++s) {
                double dr_cur = s * cfg.dr_step;
                sp.r_rest = r0_ab + dr_cur;
                auto frp = sys.minimize_fire(x, cfg.push_ftol, cfg.push_max_iter, sp, 0.012, 0.05);
                double r_ab2 = 0.0;
                for (int d = 0; d < DIM; ++d) {
                    double dd = min_img(x[a*DIM+d] - x[b*DIM+d], sys.L, sys.invL);
                    r_ab2 += dd * dd;
                }
                double r_ab = std::sqrt(r_ab2);
                double fsp = 2.0 * sp.k * (sp.r_rest - r_ab);
                double etot = frp.E;
                double comp = (sp.r_rest - r_ab) / sp.r_rest;
                // Detect plastic drop: either spring tension drops noticeably OR total energy drops sharply
                bool drop = (s > 1) && ((fsp < prev_fsp - 0.12 && fsp < 0.96 * prev_fsp) || (etot < prev_etot - 0.04));
                if (drop) {
                    // Remove spring and minimize to IS*
                    x_cand = x;
                    sys.minimize_fire(x_cand, 1e-11, 15000);
                    std::vector<double> tmp; double dm = 0.0, ns = 0.0;
                    sys.drift_subtracted_disp(r0, x_cand, tmp, dm, ns);
                    if (dm > 0.03) {
                        dr_hit = dr_cur;
                        comp_hit = comp;
                        found_ev = true;
                        break;
                    }
                }
                x_pre = x;
                prev_fsp = fsp;
                prev_etot = etot;
            }
            auto tp1 = std::chrono::steady_clock::now();
            push_sec += std::chrono::duration<double>(tp1 - tp0).count();
            if (!found_ev) continue;
            if (is_duplicate_IS(sys, x_cand, seen_IS, 0.03)) continue;

            // Record pre-split stats (for cascade vs elementary comparison!)
            std::vector<double> dr_pre; double pre_dm = 0, pre_ns = 0, pre_n2 = 0, pre_V = 0;
            sys.drift_subtracted_disp(r0, x_cand, dr_pre, pre_dm, pre_ns);
            compute_disp_stats(cfg.N, dr_pre, pre_n2, pre_dm, pre_V);
            int pre_nstr = sys.count_string_particles(r0, x_cand, 0.1);

            // Recursive CI-NEB splitting: if MEP visits intermediate ISs, replace x_cand by first intermediate IS
            std::vector<double> r_cur = x_cand;
            int n_splits = 0;
            System::NebResult neb;
            auto tn0 = std::chrono::steady_clock::now();
            for (int depth = 0; depth < 2; ++depth) {
                neb = sys.run_cineb(r0, r_cur, cfg.n_neb, cfg.k_neb, cfg.neb_ftol, cfg.neb_max_iter,
                                    (depth == 0 ? &x_pre : nullptr));
                if (neb.n_int_min > 0 && !neb.r_int.empty()) {
                    std::vector<double> tmp; double d_int = 0.0, ns_int = 0.0;
                    sys.drift_subtracted_disp(r0, neb.r_int, tmp, d_int, ns_int);
                    double d_cur = 0.0;
                    sys.drift_subtracted_disp(r_cur, neb.r_int, tmp, d_cur, ns_int);
                    if (d_int > 0.03 && d_cur > 0.03) {
                        r_cur = neb.r_int;
                        ++n_splits;
                        continue;
                    }
                }
                break;
            }
            auto tn1 = std::chrono::steady_clock::now();
            neb_sec += std::chrono::duration<double>(tn1 - tn0).count();
            if (is_duplicate_IS(sys, r_cur, seen_IS, 0.03)) continue;
            seen_IS.push_back(r_cur);
            ++n_unique;
            if (n_splits > 0) ++n_split_cnt;
            if (neb.single_peak) ++n_elem;

            std::vector<double> dr_is, dr_sad; double dm_is = 0, ns_is = 0, dm_s = 0, ns_s = 0;
            sys.drift_subtracted_disp(r0, r_cur, dr_is, dm_is, ns_is);
            sys.drift_subtracted_disp(r0, neb.r_sad, dr_sad, dm_s, ns_s);
            double n2_is = 0, V_is = 0, n2_s = 0, V_s = 0;
            compute_disp_stats(cfg.N, dr_is, n2_is, dm_is, V_is);
            compute_disp_stats(cfg.N, dr_sad, n2_s, dm_s, V_s);
            int nstr = sys.count_string_particles(r0, r_cur, 0.1);

            System::EventRecord rec;
            rec.cfg_id = cid; rec.pair_a = a; rec.pair_b = b; rec.source = "aseer";
            rec.E0 = neb.E0; rec.E1 = neb.E1; rec.E_sad = neb.E_sad;
            rec.E_bar_f = neb.E_bar_f; rec.E_bar_b = neb.E_bar_b;
            rec.neb_fmax = neb.neb_fmax; rec.neb_conv = neb.converged;
            rec.single_peak = neb.single_peak; rec.saddle_verified = neb.saddle_verified;
            rec.n_splits = n_splits; rec.n_string = nstr;
            rec.dr_norm2 = n2_is; rec.dr_max = dm_is; rec.V_pr = V_is;
            rec.dr_sad_norm2 = n2_s; rec.dr_sad_max = dm_s; rec.V_sad_pr = V_s;
            rec.pre_norm2 = pre_n2; rec.pre_max = pre_dm; rec.pre_V_pr = pre_V;
            rec.pre_n_string = pre_nstr;
            rec.dr_push = dr_hit; rec.spring_comp = comp_hit;
            cands.push_back({rec, r_cur, neb.r_sad});
        }

        // Optional thermal NVT MD harvesting directly from the same IS0 (validates ASEER vs thermal events!)
        int n_th_elem = 0;
        if (cfg.thermal_md_steps > 0) {
            std::vector<double> xm = sys.pos, vel(cfg.N * DIM, 0.0), fm(cfg.N * DIM, 0.0);
            std::normal_distribution<double> N01(0.0, std::sqrt(cfg.T));
            for (int k = 0; k < cfg.N * DIM; ++k) vel[k] = N01(rng);
            sys.compute_ef(xm, fm, Spring{}, true);
            std::vector<double> r_ref = r0;
            std::vector<std::vector<double>> seen_th;
            int nblocks = cfg.thermal_md_steps / cfg.thermal_sample_every;
            for (int bl = 0; bl < nblocks; ++bl) {
                sys.md_nvt_step_loop(xm, vel, fm, cfg.T, 0.005, cfg.thermal_sample_every, 1.0, rng);
                std::vector<double> r_new = xm;
                sys.minimize_fire(r_new, 1e-11, 20000);
                std::vector<double> dr_t; double dm_t = 0, ns_t = 0;
                sys.drift_subtracted_disp(r_ref, r_new, dr_t, dm_t, ns_t);
                if (dm_t > 0.05) {
                    // Split any multi-barrier hop to get the elementary first crossing from r_ref
                    std::vector<double> r_cur = r_new;
                    int n_splits = 0;
                    System::NebResult neb;
                    for (int depth = 0; depth < 2; ++depth) {
                        neb = sys.run_cineb(r_ref, r_cur, cfg.n_neb, cfg.k_neb, cfg.neb_ftol, cfg.neb_max_iter);
                        if (neb.n_int_min > 0 && !neb.r_int.empty()) {
                            std::vector<double> tmp; double d_int = 0, ns_int = 0, d_cur = 0;
                            sys.drift_subtracted_disp(r_ref, neb.r_int, tmp, d_int, ns_int);
                            sys.drift_subtracted_disp(r_cur, neb.r_int, tmp, d_cur, ns_int);
                            if (d_int > 0.03 && d_cur > 0.03) { r_cur = neb.r_int; ++n_splits; continue; }
                        }
                        break;
                    }
                    if (!is_duplicate_IS(sys, r_cur, seen_th, 0.03) && neb.E_bar_f > 0.0) {
                        seen_th.push_back(r_cur);
                        if (neb.single_peak) ++n_th_elem;
                        std::vector<double> dr_is, dr_sad; double dm_is=0, ns_is=0, dm_s=0, ns_s=0;
                        sys.drift_subtracted_disp(r_ref, r_cur, dr_is, dm_is, ns_is);
                        sys.drift_subtracted_disp(r_ref, neb.r_sad, dr_sad, dm_s, ns_s);
                        double n2_is=0, V_is=0, n2_s=0, V_s=0, n2_p=0, V_p=0;
                        compute_disp_stats(cfg.N, dr_is, n2_is, dm_is, V_is);
                        compute_disp_stats(cfg.N, dr_sad, n2_s, dm_s, V_s);
                        compute_disp_stats(cfg.N, dr_t, n2_p, dm_t, V_p);
                        int nstr = sys.count_string_particles(r_ref, r_cur, 0.1);
                        int pre_nstr = sys.count_string_particles(r_ref, r_new, 0.1);
                        System::EventRecord rec;
                        rec.cfg_id = cid; rec.source = "thermal_md";
                        rec.E0 = neb.E0; rec.E1 = neb.E1; rec.E_sad = neb.E_sad;
                        rec.E_bar_f = neb.E_bar_f; rec.E_bar_b = neb.E_bar_b;
                        rec.neb_fmax = neb.neb_fmax; rec.neb_conv = neb.converged;
                        rec.single_peak = neb.single_peak; rec.saddle_verified = neb.saddle_verified;
                        rec.n_splits = n_splits; rec.n_string = nstr;
                        rec.dr_norm2 = n2_is; rec.dr_max = dm_is; rec.V_pr = V_is;
                        rec.dr_sad_norm2 = n2_s; rec.dr_sad_max = dm_s; rec.V_sad_pr = V_s;
                        rec.pre_norm2 = n2_p; rec.pre_max = dm_t; rec.pre_V_pr = V_p;
                        rec.pre_n_string = pre_nstr;
                        // Dump thermal event relative to r_ref (save as particle field too!)
                        ++global_ev_id;
                        bool save_f = (n_th_elem <= 25);
                        if (save_f) sys.write_event_particles(f_pt, global_ev_id, cid, r_ref, r_cur, neb.r_sad, "thermal_md");
                        f_ev << global_ev_id << "," << cid << ",thermal_md,-1,-1,"
                             << std::setprecision(10) << rec.E0 << "," << rec.E1 << "," << rec.E_sad << ","
                             << rec.E_bar_f << "," << rec.E_bar_b << "," << (rec.E1 - rec.E0) << ","
                             << std::scientific << rec.neb_fmax << std::fixed << ","
                             << rec.neb_conv << "," << rec.single_peak << "," << rec.saddle_verified << ","
                             << rec.n_splits << "," << rec.n_string << ","
                             << rec.dr_norm2 << "," << rec.dr_max << "," << rec.V_pr << ","
                             << rec.dr_sad_norm2 << "," << rec.dr_sad_max << "," << rec.V_sad_pr << ","
                             << rec.pre_norm2 << "," << rec.pre_max << "," << rec.pre_V_pr << ","
                             << rec.pre_n_string << ",0,0," << save_f << "\n";
                        r_ref = r_new; // follow trajectory forward!
                    }
                }
            }
        }

        // Select diverse subset of ASEER events to dump full particle fields (spanning entire E range!)
        std::vector<size_t> order(cands.size());
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](size_t i, size_t j){ return cands[i].rec.E_bar_f < cands[j].rec.E_bar_f; });
        std::vector<bool> save_mask(cands.size(), false);
        int lim = std::min(cfg.dump_particles_limit, int(cands.size()));
        if (lim > 0) {
            for (int k = 0; k < lim; ++k) {
                size_t idx = (lim == 1) ? 0 : (size_t(k) * (cands.size() - 1)) / size_t(lim - 1);
                save_mask[order[idx]] = true;
            }
        }
        // Always include the lowest 5 single-peak events too if available
        int low_kept = 0;
        for (size_t idx : order) {
            if (cands[idx].rec.single_peak && low_kept < 5) { save_mask[idx] = true; ++low_kept; }
        }
        for (size_t idx = 0; idx < cands.size(); ++idx) {
            ++global_ev_id;
            const auto& rec = cands[idx].rec;
            bool sf = save_mask[idx];
            if (sf) {
                sys.write_event_particles(f_pt, global_ev_id, cid, r0, cands[idx].r1, cands[idx].rsad, "aseer");
                ++saved_this_cfg;
            }
            f_ev << global_ev_id << "," << cid << "," << rec.source << "," << rec.pair_a << "," << rec.pair_b << ","
                 << std::setprecision(10) << rec.E0 << "," << rec.E1 << "," << rec.E_sad << ","
                 << rec.E_bar_f << "," << rec.E_bar_b << "," << (rec.E1 - rec.E0) << ","
                 << std::scientific << rec.neb_fmax << std::fixed << ","
                 << rec.neb_conv << "," << rec.single_peak << "," << rec.saddle_verified << ","
                 << rec.n_splits << "," << rec.n_string << ","
                 << rec.dr_norm2 << "," << rec.dr_max << "," << rec.V_pr << ","
                 << rec.dr_sad_norm2 << "," << rec.dr_sad_max << "," << rec.V_sad_pr << ","
                 << rec.pre_norm2 << "," << rec.pre_max << "," << rec.pre_V_pr << ","
                 << rec.pre_n_string << "," << rec.dr_push << "," << rec.spring_comp << "," << sf << "\n";
        }
        f_ev.flush(); f_pt.flush(); f_dp.flush();

        auto tc1 = std::chrono::steady_clock::now();
        double wc = std::chrono::duration<double>(tc1 - tc0).count();
        f_eq << cid << "," << cfg.T << "," << cfg.N << "," << std::setprecision(8) << sys.L << ","
             << E_h1 << "," << E_h2 << "," << E0 / double(cfg.N) << "," << G_shear << ","
             << pairs.size() << "," << n_unique << "," << n_elem << "," << n_split_cnt << ","
             << n_th_elem << "," << acc_d << "," << acc_s << "," << wc << "\n";
        f_eq.flush();
        std::cout << "[cfg " << cid << "/" << cfg.n_cfgs << "] T=" << cfg.T << " N=" << cfg.N
                  << " E_h1=" << std::setprecision(5) << E_h1 << " E_h2=" << E_h2
                  << " G=" << G_shear << " uniq=" << n_unique << " elem=" << n_elem
                  << " split=" << n_split_cnt << " th_elem=" << n_th_elem
                  << " saved=" << saved_this_cfg << " wall=" << std::setprecision(2) << wc << "s"
                  << " (eq=" << std::chrono::duration<double>(t_q0 - tc0).count()
                  << " q=" << std::chrono::duration<double>(t_g0 - t_q0).count()
                  << " G=" << std::chrono::duration<double>(t_g1 - t_g0).count()
                  << " dip=" << std::chrono::duration<double>(t_d1 - t_d0).count()
                  << " push=" << push_sec << " neb=" << neb_sec << ")\n";
    }
    auto t_end = std::chrono::steady_clock::now();
    std::cout << "DONE total_wall=" << std::chrono::duration<double>(t_end - t_start).count() << "s\n";
    return 0;
}
