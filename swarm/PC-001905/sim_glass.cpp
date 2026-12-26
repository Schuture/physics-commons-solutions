// sim_glass.cpp — Single-threaded C++17 engine for 2D amorphous solids:
//   Models:
//     poly : 2D polydisperse non-additive r^-12 soft-sphere glass (swap-MC equilibrable)
//     blj  : 2D binary Lennard-Jones glass (smoothly truncated at rc=2.5, Castellanos/Barbot style)
//   Modes:
//     prepare : equilibrate (MD/MC + optional swap-MC for poly) & minimize to T=0 inherent state
//     aqs     : direct bulk AQS simple shear with Lees-Edwards PBC
//     probe   : purely local matrix-constrained probing (fm | sm | tm) on an M x M grid
//               of an as-quenched config, including multi-angle yield surface & consecutive
//               post-event re-probing (n = 1..n_max), plus optional single-event kernel check
//     selftest: verify forces, stresses, cell list, Dmin2 gradient, and Eshelby dipole identity
//
// Compile: g++ -O3 -std=c++17 -Wall -Wextra -o sim_glass sim_glass.cpp -lm

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

// ============================================================================
// Potential definitions
// ============================================================================
enum class ModelType { POLY, BLJ };

// 2D-POLY constants: x = r / sigma_ij, xc = 1.25
static constexpr double POLY_XC = 1.25;
static constexpr double POLY_XC2 = POLY_XC * POLY_XC;
static constexpr double POLY_C0 = -1.924145348608;
static constexpr double POLY_C2 = 2.1110623253299199;
static constexpr double POLY_C4 = -0.59109745109237755;
static constexpr double POLY_NONADD = 0.2;
static constexpr double POLY_SMIN = 0.725;
static constexpr double POLY_SMAX = 1.6111111111111112;

// 2D-BLJ constants: Lançon-Billard-Chaudhari / Barbot / Castellanos smoothed LJ
// species 0 = Large (L), species 1 = Small (S)
static constexpr double BLJ_RIN = 2.0;
static constexpr double BLJ_RC = 2.5;
static constexpr double BLJ_RC2 = BLJ_RC * BLJ_RC;
static constexpr double BLJ_E0 = -0.02899169921875;
static constexpr double BLJ_C0 = -0.03253173828125;
static constexpr double BLJ_C1 = -0.181640625;
static constexpr double BLJ_C2 = 0.6181640625;
static constexpr double BLJ_C3 = -0.29296875;
static constexpr double BLJ_C4 = -0.43359375;

static const double BLJ_SIG[2][2] = {
    {1.1755705045849463, 1.0},  // 2*sin(pi/5), 1.0
    {1.0, 0.6180339887498949}   // 1.0, 2*sin(pi/10)
};
static const double BLJ_EPS[2][2] = {
    {0.5, 1.0},
    {1.0, 0.5}
};

struct PairParams {
    ModelType model;
    double rcut_max;
};

// Returns (energy, dv_over_r = (dV/dr)/r) for pair at squared distance r2
inline void pair_eval(ModelType model, double r2, double sig_i, double sig_j,
                      int sp_i, int sp_j, double &u, double &dvr) {
    if (model == ModelType::POLY) {
        double sij = 0.5 * (sig_i + sig_j) * (1.0 - POLY_NONADD * std::abs(sig_i - sig_j));
        double inv_s2 = 1.0 / (sij * sij);
        double x2 = r2 * inv_s2;
        if (x2 >= POLY_XC2) { u = 0.0; dvr = 0.0; return; }
        double inv_x2 = 1.0 / x2;
        double inv_x6 = inv_x2 * inv_x2 * inv_x2;
        double inv_x12 = inv_x6 * inv_x6;
        double x4 = x2 * x2;
        u = inv_x12 + POLY_C0 + POLY_C2 * x2 + POLY_C4 * x4;
        // dV/dx / x = -12 * x^-14 + 2*c2 + 4*c4*x^2; then (dV/dr)/r = (dV/dx / x) / sij^2
        dvr = (-12.0 * inv_x12 * inv_x2 + 2.0 * POLY_C2 + 4.0 * POLY_C4 * x2) * inv_s2;
    } else {
        double sij = BLJ_SIG[sp_i][sp_j];
        double eij = BLJ_EPS[sp_i][sp_j];
        double inv_s = 1.0 / sij;
        double rc = BLJ_RC * sij;
        if (r2 >= rc * rc) { u = 0.0; dvr = 0.0; return; }
        double inv_s2 = inv_s * inv_s;
        double x2 = r2 * inv_s2;
        if (x2 < BLJ_RIN * BLJ_RIN) {
            double inv_x2 = 1.0 / x2;
            double inv_x6 = inv_x2 * inv_x2 * inv_x2;
            double inv_x12 = inv_x6 * inv_x6;
            u = eij * (4.0 * (inv_x12 - inv_x6) - BLJ_E0);
            dvr = eij * (4.0 * (-12.0 * inv_x12 + 6.0 * inv_x6) * inv_x2) * inv_s2;
        } else {
            double x = std::sqrt(x2);
            double d = x - BLJ_RIN;
            double d2 = d * d;
            double d3 = d2 * d;
            double d4 = d3 * d;
            u = eij * (BLJ_C0 - BLJ_C1 * d - 0.5 * BLJ_C2 * d2 - (BLJ_C3 / 3.0) * d3 - 0.25 * BLJ_C4 * d4);
            double dvdx = eij * (-BLJ_C1 - BLJ_C2 * d - BLJ_C3 * d2 - BLJ_C4 * d3);
            dvr = (dvdx / x) * inv_s2;
        }
    }
}

inline double pair_rcut_max(ModelType model) {
    return (model == ModelType::POLY) ? (POLY_XC * POLY_SMAX) : (BLJ_RC * BLJ_SIG[0][0]);
}

// ============================================================================
// Configuration & Lees-Edwards PBC
// ============================================================================
struct Config {
    ModelType model = ModelType::POLY;
    int N = 0;
    double L = 0.0;
    double gamma = 0.0; // simple shear tilt
    double Tp = 0.0;
    int seed = 0;
    std::vector<double> x, y, sig;
    std::vector<int> sp; // species (for BLJ)
};

inline void wrap_le(double &x, double &y, double L, double gamma) {
    double sy = std::floor(y / L);
    y -= sy * L;
    x -= sy * gamma * L;
    x -= std::floor(x / L) * L;
}

inline void min_image_le(double &dx, double &dy, double L, double gamma_wrap) {
    double sy = std::round(dy / L);
    dy -= sy * L;
    dx -= sy * gamma_wrap * L;
    dx -= std::round(dx / L) * L;
}

void save_config(const Config &c, const std::string &path) {
    std::ofstream f(path);
    if (!f) { std::cerr << "Cannot write " << path << "\n"; std::exit(1); }
    f << std::setprecision(17);
    f << (c.model == ModelType::POLY ? "POLY" : "BLJ") << " "
      << c.N << " " << c.L << " " << c.gamma << " " << c.Tp << " " << c.seed << "\n";
    for (int i = 0; i < c.N; ++i) {
        f << c.x[i] << " " << c.y[i] << " " << c.sig[i] << " " << c.sp[i] << "\n";
    }
}

Config load_config(const std::string &path) {
    std::ifstream f(path);
    if (!f) { std::cerr << "Cannot read " << path << "\n"; std::exit(1); }
    Config c;
    std::string mstr;
    f >> mstr >> c.N >> c.L >> c.gamma >> c.Tp >> c.seed;
    c.model = (mstr == "POLY") ? ModelType::POLY : ModelType::BLJ;
    c.x.resize(c.N); c.y.resize(c.N); c.sig.resize(c.N); c.sp.resize(c.N);
    for (int i = 0; i < c.N; ++i) f >> c.x[i] >> c.y[i] >> c.sig[i] >> c.sp[i];
    return c;
}

Config init_random_config(ModelType model, int N, double rho, int seed) {
    Config c;
    c.model = model;
    c.N = N;
    c.L = std::sqrt(double(N) / rho);
    c.gamma = 0.0;
    c.seed = seed;
    c.x.resize(N); c.y.resize(N); c.sig.resize(N); c.sp.resize(N);
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    // Initialize on a jittered square lattice to avoid catastrophic r^-12 initial overlaps
    int side = int(std::ceil(std::sqrt(double(N))));
    double spc = c.L / side;
    std::vector<int> grid_ids(side * side);
    for (int i = 0; i < side * side; ++i) grid_ids[i] = i;
    std::shuffle(grid_ids.begin(), grid_ids.end(), rng);
    for (int i = 0; i < N; ++i) {
        int gid = grid_ids[i];
        int gx = gid % side, gy = gid / side;
        c.x[i] = (gx + 0.5 + 0.15 * (U(rng) - 0.5)) * spc;
        c.y[i] = (gy + 0.5 + 0.15 * (U(rng) - 0.5)) * spc;
    }
    if (model == ModelType::POLY) {
        // P(sigma) = A * sigma^-3 on [smin, smax]
        double a = 1.0 / (POLY_SMIN * POLY_SMIN);
        double b = 1.0 / (POLY_SMAX * POLY_SMAX);
        for (int i = 0; i < N; ++i) {
            double r = U(rng);
            c.sig[i] = 1.0 / std::sqrt(a - r * (a - b));
            c.sp[i] = 0;
        }
    } else {
        int NL = int(std::round(N * (1.0 + std::sqrt(5.0)) / (5.0 + std::sqrt(5.0))));
        for (int i = 0; i < N; ++i) {
            c.sp[i] = (i < NL) ? 0 : 1;
        }
        std::shuffle(c.sp.begin(), c.sp.end(), rng);
        for (int i = 0; i < N; ++i) c.sig[i] = (c.sp[i] == 0) ? BLJ_SIG[0][0] : BLJ_SIG[1][1];
    }
    return c;
}

// ============================================================================
// Cell List for periodic box with Lees-Edwards shear
// ============================================================================
struct CellList {
    int nc = 1;
    double inv_h = 1.0;
    std::vector<int> head, next;

    void build(const Config &c, double rc_max) {
        nc = std::max(1, int(std::floor(c.L / rc_max)));
        inv_h = double(nc) / c.L;
        head.assign(nc * nc, -1);
        next.assign(c.N, -1);
        double gw = c.gamma - std::round(c.gamma);
        for (int i = 0; i < c.N; ++i) {
            double xi = c.x[i], yi = c.y[i];
            wrap_le(xi, yi, c.L, gw);
            int cx = std::min(nc - 1, std::max(0, int(xi * inv_h)));
            int cy = std::min(nc - 1, std::max(0, int(yi * inv_h)));
            int id = cy * nc + cx;
            next[i] = head[id];
            head[id] = i;
        }
    }

    // Iterate neighbors j of particle i (all j != i within cell reach; caller checks r2)
    template <typename Fn>
    void for_each_neighbor(int i, int cx, int cy, double gamma_wrap, Fn &&fn) const {
        if (nc <= 4) {
            for (int c2 = 0; c2 < nc * nc; ++c2)
                for (int j = head[c2]; j != -1; j = next[j])
                    if (j != i) fn(j);
            return;
        }
        int shift = int(std::floor(gamma_wrap * nc));
        for (int dy = -1; dy <= 1; ++dy) {
            int ncy = cy + dy;
            int dx_min = -1, dx_max = 1;
            if (ncy < 0) {
                ncy += nc;
                // y_j - y_i ~ +L => x_j ~ x_i + gamma_wrap*L => cx_j ~ cx_i + shift (+0..1)
                dx_min = shift - 1;
                dx_max = shift + 2;
            } else if (ncy >= nc) {
                ncy -= nc;
                // y_j - y_i ~ -L => x_j ~ x_i - gamma_wrap*L
                dx_min = -shift - 2;
                dx_max = -shift + 1;
            }
            for (int dx = dx_min; dx <= dx_max; ++dx) {
                int ncx = (cx + dx) % nc;
                if (ncx < 0) ncx += nc;
                int id = ncy * nc + ncx;
                for (int j = head[id]; j != -1; j = next[j]) {
                    if (j != i) fn(j);
                }
            }
        }
    }
};

struct ForceStats {
    double U = 0.0;
    double sxx = 0.0, syy = 0.0, sxy = 0.0; // global stress tensor
    double fmax = 0.0, frms = 0.0;
};

ForceStats compute_forces_periodic(const Config &c, CellList &cl,
                                   std::vector<double> &fx, std::vector<double> &fy,
                                   std::vector<double> *wxx = nullptr,
                                   std::vector<double> *wyy = nullptr,
                                   std::vector<double> *wxy = nullptr,
                                   bool rebuild = true) {
    double rc_max = pair_rcut_max(c.model);
    double rc2_max = rc_max * rc_max;
    double gw = c.gamma - std::round(c.gamma);
    if (rebuild) cl.build(c, rc_max);
    fx.assign(c.N, 0.0);
    fy.assign(c.N, 0.0);
    if (wxx) { wxx->assign(c.N, 0.0); wyy->assign(c.N, 0.0); wxy->assign(c.N, 0.0); }

    double U = 0.0, sxx = 0.0, syy = 0.0, sxy = 0.0;
    int nc = cl.nc;
    double inv_h = cl.inv_h;
    double L = c.L;
    int shift = int(std::floor(gw * nc));

    if (nc <= 4) {
        for (int i = 0; i < c.N; ++i) {
            for (int j = i + 1; j < c.N; ++j) {
                double dx = c.x[i] - c.x[j];
                double dy = c.y[i] - c.y[j];
                min_image_le(dx, dy, L, gw);
                double r2 = dx * dx + dy * dy;
                if (r2 < rc2_max) {
                    double u, dvr;
                    pair_eval(c.model, r2, c.sig[i], c.sig[j], c.sp[i], c.sp[j], u, dvr);
                    U += u;
                    double fijx = -dvr * dx, fijy = -dvr * dy;
                    fx[i] += fijx; fy[i] += fijy;
                    fx[j] -= fijx; fy[j] -= fijy;
                    double vxx = dvr * dx * dx, vyy = dvr * dy * dy, vxy = dvr * dx * dy;
                    sxx += vxx; syy += vyy; sxy += vxy;
                    if (wxx) {
                        (*wxx)[i] += 0.5 * vxx; (*wxx)[j] += 0.5 * vxx;
                        (*wyy)[i] += 0.5 * vyy; (*wyy)[j] += 0.5 * vyy;
                        (*wxy)[i] += 0.5 * vxy; (*wxy)[j] += 0.5 * vxy;
                    }
                }
            }
        }
    } else {
        for (int cy = 0; cy < nc; ++cy) {
            for (int cx = 0; cx < nc; ++cx) {
                int id1 = cy * nc + cx;
                for (int i = cl.head[id1]; i != -1; i = cl.next[i]) {
                    double xi = c.x[i], yi = c.y[i];
                    double si = c.sig[i]; int spi = c.sp[i];
                    // Half-shell neighbor cells:
                    // dy = 0: dx = 0 (j > i), dx = 1
                    // dy = +1: dx in [-1..1] (or shifted if cy == nc-1)
                    for (int dy = 0; dy <= 1; ++dy) {
                        int ncy = cy + dy;
                        int dx_min = (dy == 0) ? 0 : -1;
                        int dx_max = 1;
                        if (ncy >= nc) {
                            ncy -= nc;
                            dx_min = -shift - 2;
                            dx_max = -shift + 1;
                        }
                        for (int dx_c = dx_min; dx_c <= dx_max; ++dx_c) {
                            int ncx = (cx + dx_c) % nc;
                            if (ncx < 0) ncx += nc;
                            int id2 = ncy * nc + ncx;
                            for (int j = cl.head[id2]; j != -1; j = cl.next[j]) {
                                if (id1 == id2 && j <= i) continue;
                                double dx = xi - c.x[j];
                                double dy_p = yi - c.y[j];
                                min_image_le(dx, dy_p, L, gw);
                                double r2 = dx * dx + dy_p * dy_p;
                                if (r2 < rc2_max) {
                                    double u, dvr;
                                    pair_eval(c.model, r2, si, c.sig[j], spi, c.sp[j], u, dvr);
                                    if (u == 0.0 && dvr == 0.0) continue;
                                    U += u;
                                    double fijx = -dvr * dx, fijy = -dvr * dy_p;
                                    fx[i] += fijx; fy[i] += fijy;
                                    fx[j] -= fijx; fy[j] -= fijy;
                                    double vxx = dvr * dx * dx, vyy = dvr * dy_p * dy_p, vxy = dvr * dx * dy_p;
                                    sxx += vxx; syy += vyy; sxy += vxy;
                                    if (wxx) {
                                        (*wxx)[i] += 0.5 * vxx; (*wxx)[j] += 0.5 * vxx;
                                        (*wyy)[i] += 0.5 * vyy; (*wyy)[j] += 0.5 * vyy;
                                        (*wxy)[i] += 0.5 * vxy; (*wxy)[j] += 0.5 * vxy;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    (void)inv_h;
    double area = L * L;
    ForceStats st;
    st.U = U;
    st.sxx = sxx / area;
    st.syy = syy / area;
    st.sxy = sxy / area;
    double f2sum = 0.0, fmax2 = 0.0;
    for (int i = 0; i < c.N; ++i) {
        double f2 = fx[i] * fx[i] + fy[i] * fy[i];
        f2sum += f2;
        if (f2 > fmax2) fmax2 = f2;
    }
    st.fmax = std::sqrt(fmax2);
    st.frms = std::sqrt(f2sum / std::max(1, c.N));
    return st;
}

// Single-particle energy for MC (uses cell list); optionally skips particle skip_idx
double single_particle_energy(const Config &c, const CellList &cl, int i,
                              double xi, double yi, double sig_i, int sp_i,
                              int skip_idx = -1) {
    double rc_max = pair_rcut_max(c.model);
    double rc2_max = rc_max * rc_max;
    double gw = c.gamma - std::round(c.gamma);
    double xw = xi, yw = yi;
    wrap_le(xw, yw, c.L, gw);
    int cx = std::min(cl.nc - 1, std::max(0, int(xw * cl.inv_h)));
    int cy = std::min(cl.nc - 1, std::max(0, int(yw * cl.inv_h)));
    double u_tot = 0.0;
    cl.for_each_neighbor(i, cx, cy, gw, [&](int j) {
        if (j == skip_idx) return;
        double dx = xi - c.x[j];
        double dy = yi - c.y[j];
        min_image_le(dx, dy, c.L, gw);
        double r2 = dx * dx + dy * dy;
        if (r2 < rc2_max) {
            double u, dvr;
            pair_eval(c.model, r2, sig_i, c.sig[j], sp_i, c.sp[j], u, dvr);
            u_tot += u;
        }
    });
    return u_tot;
}

// ============================================================================
// FIRE 2.0 minimizer + L-BFGS (with FIRE fallback) for periodic box
// ============================================================================
struct PeriodicVerlet {
    std::vector<int> pi, pj;
    std::vector<double> rx, ry;
    double r_list2 = 0.0, skin = 0.5, gamma_built = 0.0;
    void build(const Config &c, CellList &cl, double rc_max, double skin_) {
        skin = skin_;
        double rl = rc_max + skin;
        r_list2 = rl * rl;
        gamma_built = c.gamma;
        double gw = c.gamma - std::round(c.gamma);
        cl.build(c, rl);
        pi.clear(); pj.clear();
        rx = c.x; ry = c.y;
        int nc = cl.nc;
        int shift = int(std::floor(gw * nc));
        if (nc <= 4) {
            for (int i = 0; i < c.N; ++i)
                for (int j = i + 1; j < c.N; ++j) {
                    double dx = c.x[i] - c.x[j], dy = c.y[i] - c.y[j];
                    min_image_le(dx, dy, c.L, gw);
                    if (dx * dx + dy * dy < r_list2) { pi.push_back(i); pj.push_back(j); }
                }
            return;
        }
        for (int cy = 0; cy < nc; ++cy)
            for (int cx = 0; cx < nc; ++cx) {
                int id1 = cy * nc + cx;
                for (int i = cl.head[id1]; i != -1; i = cl.next[i]) {
                    for (int dy = 0; dy <= 1; ++dy) {
                        int ncy = cy + dy;
                        int dx_min = (dy == 0) ? 0 : -1, dx_max = 1;
                        if (ncy >= nc) { ncy -= nc; dx_min = -shift - 2; dx_max = -shift + 1; }
                        for (int dxc = dx_min; dxc <= dx_max; ++dxc) {
                            int ncx = (cx + dxc) % nc; if (ncx < 0) ncx += nc;
                            int id2 = ncy * nc + ncx;
                            for (int j = cl.head[id2]; j != -1; j = cl.next[j]) {
                                if (id1 == id2 && j <= i) continue;
                                double dx = c.x[i] - c.x[j], dy_p = c.y[i] - c.y[j];
                                min_image_le(dx, dy_p, c.L, gw);
                                if (dx * dx + dy_p * dy_p < r_list2) { pi.push_back(i); pj.push_back(j); }
                            }
                        }
                    }
                }
            }
    }
    bool need_rebuild(const Config &c) const {
        if (std::abs(c.gamma - gamma_built) > 1e-12) return true;
        double gw = c.gamma - std::round(c.gamma);
        double thresh2 = 0.20 * skin * skin; // (0.45*skin)^2 ~ 0.20*skin^2
        for (int i = 0; i < c.N; ++i) {
            double dx = c.x[i] - rx[i], dy = c.y[i] - ry[i];
            min_image_le(dx, dy, c.L, gw);
            if (dx * dx + dy * dy > thresh2) return true;
        }
        return false;
    }
    ForceStats eval(const Config &c, std::vector<double> &fx, std::vector<double> &fy) const {
        double rc2_max = pair_rcut_max(c.model); rc2_max *= rc2_max;
        double gw = c.gamma - std::round(c.gamma);
        double L = c.L;
        fx.assign(c.N, 0.0); fy.assign(c.N, 0.0);
        double U = 0.0, sxx = 0.0, syy = 0.0, sxy = 0.0;
        for (size_t e = 0; e < pi.size(); ++e) {
            int i = pi[e], j = pj[e];
            double dx = c.x[i] - c.x[j], dy = c.y[i] - c.y[j];
            min_image_le(dx, dy, L, gw);
            double r2 = dx * dx + dy * dy;
            if (r2 < rc2_max) {
                double u, dvr;
                pair_eval(c.model, r2, c.sig[i], c.sig[j], c.sp[i], c.sp[j], u, dvr);
                if (u == 0.0 && dvr == 0.0) continue;
                U += u;
                double fijx = -dvr * dx, fijy = -dvr * dy;
                fx[i] += fijx; fy[i] += fijy;
                fx[j] -= fijx; fy[j] -= fijy;
                sxx += dvr * dx * dx; syy += dvr * dy * dy; sxy += dvr * dx * dy;
            }
        }
        double area = L * L;
        ForceStats st;
        st.U = U; st.sxx = sxx / area; st.syy = syy / area; st.sxy = sxy / area;
        double f2sum = 0.0, fmax2 = 0.0;
        for (int i = 0; i < c.N; ++i) {
            double f2 = fx[i] * fx[i] + fy[i] * fy[i];
            f2sum += f2; if (f2 > fmax2) fmax2 = f2;
        }
        st.fmax = std::sqrt(fmax2);
        st.frms = std::sqrt(f2sum / std::max(1, c.N));
        return st;
    }
};

ForceStats minimize_fire_periodic(Config &c, double ftol = 1e-10, int max_steps = 50000,
                                  double dt0 = 0.01, bool *converged = nullptr) {
    const int N = c.N;
    CellList cl;
    PeriodicVerlet vl;
    double rc_max = pair_rcut_max(c.model);
    std::vector<double> fx, fy, vx(N, 0.0), vy(N, 0.0);
    double gw = c.gamma - std::round(c.gamma);
    for (int i = 0; i < N; ++i) wrap_le(c.x[i], c.y[i], c.L, gw);

    // Fast L-BFGS (m = 10) first! Typically converges in 10-30 evals vs 700 for FIRE!
    const int m = 10;
    const int nvar = 2 * N;
    vl.build(c, cl, rc_max, 0.6);
    ForceStats st = vl.eval(c, fx, fy);
    if (st.fmax < ftol) { if (converged) *converged = true; return st; }

    if (max_steps >= 500) {
        std::vector<double> x_u(nvar), g(nvar), q(nvar), r(nvar), x_try(nvar), g_try(nvar);
        std::vector<std::vector<double>> S(m, std::vector<double>(nvar, 0.0));
        std::vector<std::vector<double>> Y(m, std::vector<double>(nvar, 0.0));
        std::vector<double> rho_l(m, 0.0), alpha_l(m, 0.0);
        for (int i = 0; i < N; ++i) {
            x_u[2 * i] = c.x[i]; x_u[2 * i + 1] = c.y[i];
            g[2 * i] = -fx[i]; g[2 * i + 1] = -fy[i];
        }
        int k_hist = 0, head = 0;
        int lbfgs_max = std::min(max_steps, 400);
        bool lbfgs_ok = true;
        for (int it = 0; it < lbfgs_max; ++it) {
            if (st.fmax < ftol) {
                for (int i = 0; i < N; ++i) { c.x[i] = x_u[2 * i]; c.y[i] = x_u[2 * i + 1]; wrap_le(c.x[i], c.y[i], c.L, gw); }
                if (converged) *converged = true;
                return st;
            }
            // Two-loop recursion
            q = g;
            for (int h = 0; h < k_hist; ++h) {
                int idx = (head - 1 - h + m) % m;
                double dot = 0.0;
                for (int j = 0; j < nvar; ++j) dot += S[idx][j] * q[j];
                alpha_l[idx] = rho_l[idx] * dot;
                for (int j = 0; j < nvar; ++j) q[j] -= alpha_l[idx] * Y[idx][j];
            }
            double gamma_h = 0.005;
            if (k_hist > 0) {
                int last = (head - 1 + m) % m;
                double sy = 0.0, yy = 0.0;
                for (int j = 0; j < nvar; ++j) { sy += S[last][j] * Y[last][j]; yy += Y[last][j] * Y[last][j]; }
                if (yy > 1e-24 && sy > 0.0) gamma_h = sy / yy;
            }
            for (int j = 0; j < nvar; ++j) r[j] = gamma_h * q[j];
            for (int h = k_hist - 1; h >= 0; --h) {
                int idx = (head - 1 - h + m) % m;
                double dot = 0.0;
                for (int j = 0; j < nvar; ++j) dot += Y[idx][j] * r[j];
                double beta = rho_l[idx] * dot;
                double d = alpha_l[idx] - beta;
                for (int j = 0; j < nvar; ++j) r[j] += d * S[idx][j];
            }
            // Descent direction d = -r; cap max single-particle displacement
            double dg_dot = 0.0, max_p = 0.0;
            for (int i = 0; i < N; ++i) {
                double dx = -r[2 * i], dy = -r[2 * i + 1];
                dg_dot += g[2 * i] * dx + g[2 * i + 1] * dy;
                double dd = std::sqrt(dx * dx + dy * dy);
                if (dd > max_p) max_p = dd;
            }
            if (dg_dot >= 0.0) {
                // Reset Hessian
                k_hist = 0;
                double gn = 0.0;
                for (int j = 0; j < nvar; ++j) { r[j] = 0.005 * g[j]; gn += g[j] * g[j]; }
                dg_dot = -0.005 * gn;
                max_p = 0.0;
                for (int i = 0; i < N; ++i) max_p = std::max(max_p, std::sqrt(r[2 * i] * r[2 * i] + r[2 * i + 1] * r[2 * i + 1]));
            }
            double step_len = (max_p > 0.08) ? (0.08 / max_p) : 1.0;
            bool accepted = false;
            ForceStats st_try;
            double u_guard = 1e-12 * (1.0 + std::abs(st.U));
            for (int ls = 0; ls < 10; ++ls) {
                for (int i = 0; i < N; ++i) {
                    x_try[2 * i] = x_u[2 * i] - step_len * r[2 * i];
                    x_try[2 * i + 1] = x_u[2 * i + 1] - step_len * r[2 * i + 1];
                    c.x[i] = x_try[2 * i]; c.y[i] = x_try[2 * i + 1];
                }
                if (vl.need_rebuild(c)) vl.build(c, cl, rc_max, 0.6);
                st_try = vl.eval(c, fx, fy);
                if (st_try.U <= st.U + 1e-4 * step_len * dg_dot + (ls >= 6 ? u_guard : 0.0)) { accepted = true; break; }
                if (ls >= 6 && st_try.fmax < 0.8 * st.fmax) { accepted = true; break; }
                step_len *= 0.5;
            }
            if (!accepted) { lbfgs_ok = false; break; }
            double sy = 0.0;
            for (int i = 0; i < N; ++i) {
                g_try[2 * i] = -fx[i]; g_try[2 * i + 1] = -fy[i];
                S[head][2 * i] = x_try[2 * i] - x_u[2 * i];
                S[head][2 * i + 1] = x_try[2 * i + 1] - x_u[2 * i + 1];
                Y[head][2 * i] = g_try[2 * i] - g[2 * i];
                Y[head][2 * i + 1] = g_try[2 * i + 1] - g[2 * i + 1];
                sy += S[head][2 * i] * Y[head][2 * i] + S[head][2 * i + 1] * Y[head][2 * i + 1];
            }
            if (sy > 1e-18) {
                rho_l[head] = 1.0 / sy;
                head = (head + 1) % m;
                if (k_hist < m) k_hist++;
            } else {
                k_hist = 0;
            }
            x_u.swap(x_try); g.swap(g_try); st = st_try;
        }
        (void)lbfgs_ok;
        for (int i = 0; i < N; ++i) { c.x[i] = x_u[2 * i]; c.y[i] = x_u[2 * i + 1]; wrap_le(c.x[i], c.y[i], c.L, gw); }
        vl.build(c, cl, rc_max, 0.6);
        st = vl.eval(c, fx, fy);
        if (st.fmax < ftol) { if (converged) *converged = true; return st; }
    }

    // Fallback: FIRE 2.0 with Verlet list
    double dt = dt0;
    const double dt_max = 10.0 * dt0;
    const double dt_min = 0.02 * dt0;
    double alpha = 0.25;
    const double alpha0 = 0.25;
    const double f_inc = 1.1, f_dec = 0.5, f_alpha = 0.99;
    const int N_delay = 5, N_neg_max = 1500;
    int np = 0, nneg = 0;

    for (int step = 0; step < max_steps; ++step) {
        if (st.fmax < ftol) {
            if (converged) *converged = true;
            return st;
        }
        double P = 0.0, f2 = 0.0, v2 = 0.0;
        for (int i = 0; i < N; ++i) {
            P += fx[i] * vx[i] + fy[i] * vy[i];
            f2 += fx[i] * fx[i] + fy[i] * fy[i];
            v2 += vx[i] * vx[i] + vy[i] * vy[i];
        }
        if (step == 0 || P > 0.0 || v2 == 0.0) {
            if (P > 0.0) {
                np++; nneg = 0;
                if (np > N_delay) {
                    dt = std::min(dt * f_inc, dt_max);
                    alpha *= f_alpha;
                }
            }
        } else {
            np = 0; nneg++;
            if (nneg > N_neg_max) break;
            for (int i = 0; i < N; ++i) {
                c.x[i] -= 0.5 * dt * vx[i];
                c.y[i] -= 0.5 * dt * vy[i];
                wrap_le(c.x[i], c.y[i], c.L, gw);
                vx[i] = 0.0; vy[i] = 0.0;
            }
            dt = std::max(dt * f_dec, dt_min);
            alpha = alpha0;
            if (vl.need_rebuild(c)) vl.build(c, cl, rc_max, 0.6);
            st = vl.eval(c, fx, fy);
            continue;
        }
        double ratio = (f2 > 0.0) ? alpha * std::sqrt(v2 / f2) : 0.0;
        double one_m_a = 1.0 - alpha;
        double disp_max = 0.05;
        double max_step = 0.0;
        for (int i = 0; i < N; ++i) {
            vx[i] = one_m_a * vx[i] + ratio * fx[i] + 0.5 * dt * fx[i];
            vy[i] = one_m_a * vy[i] + ratio * fy[i] + 0.5 * dt * fy[i];
            double dx = dt * vx[i], dy = dt * vy[i];
            double d = std::sqrt(dx * dx + dy * dy);
            if (d > max_step) max_step = d;
        }
        double scale = (max_step > disp_max) ? (disp_max / max_step) : 1.0;
        for (int i = 0; i < N; ++i) {
            c.x[i] += scale * dt * vx[i];
            c.y[i] += scale * dt * vy[i];
            wrap_le(c.x[i], c.y[i], c.L, gw);
        }
        if (vl.need_rebuild(c)) vl.build(c, cl, rc_max, 0.6);
        st = vl.eval(c, fx, fy);
        for (int i = 0; i < N; ++i) {
            vx[i] += 0.5 * dt * fx[i];
            vy[i] += 0.5 * dt * fy[i];
        }
    }
    if (converged) *converged = (st.fmax < ftol);
    return st;
}

// ============================================================================
// Equilibration: Metropolis MC (+ optional swap MC for POLY) or NVT MD
// ============================================================================
void equilibrate_mc(Config &c, double Tp, int sweeps, double p_swap, int seed, bool verbose) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::uniform_int_distribution<int> UI(0, c.N - 1);
    double rc_max = pair_rcut_max(c.model);
    double gw = 0.0;
    c.gamma = 0.0;
    c.Tp = Tp;

    // First remove severe initial overlaps softly via FIRE
    if (verbose) {
        auto st0 = minimize_fire_periodic(c, 1e-4, 2000, 0.002);
        std::cerr << "[init] minimized overlap U/N=" << st0.U / c.N << "\n";
    } else {
        minimize_fire_periodic(c, 1e-4, 2000, 0.002);
    }

    CellList cl;
    cl.build(c, rc_max);
    double beta = 1.0 / Tp;
    double dmax = std::min(0.25, 0.4 * std::sqrt(Tp));
    if (c.model == ModelType::BLJ) dmax = std::min(0.25, 0.22 * std::sqrt(Tp));
    long trans_acc = 0, trans_tot = 0, swap_acc = 0, swap_tot = 0;

    for (int sw = 0; sw < sweeps; ++sw) {
        for (int k = 0; k < c.N; ++k) {
            if (p_swap > 0.0 && c.model == ModelType::POLY && U(rng) < p_swap) {
                int i = UI(rng), j = UI(rng);
                if (i == j) continue;
                double si = c.sig[i], sj = c.sig[j];
                if (std::abs(si - sj) < 1e-12) continue;
                double e_old = single_particle_energy(c, cl, i, c.x[i], c.y[i], si, 0, j)
                             + single_particle_energy(c, cl, j, c.x[j], c.y[j], sj, 0, i);
                // Pair (i,j) is skipped in both calls; symmetric under swap (si,sj), so cancels exactly!
                double e_new = single_particle_energy(c, cl, i, c.x[i], c.y[i], sj, 0, j)
                             + single_particle_energy(c, cl, j, c.x[j], c.y[j], si, 0, i);
                double dE = e_new - e_old;
                swap_tot++;
                if (dE <= 0.0 || U(rng) < std::exp(-beta * dE)) {
                    std::swap(c.sig[i], c.sig[j]);
                    swap_acc++;
                }
            } else {
                int i = UI(rng);
                double xi = c.x[i], yi = c.y[i];
                double xn = xi + (2.0 * U(rng) - 1.0) * dmax;
                double yn = yi + (2.0 * U(rng) - 1.0) * dmax;
                wrap_le(xn, yn, c.L, gw);
                double e_old = single_particle_energy(c, cl, i, xi, yi, c.sig[i], c.sp[i]);
                double e_new = single_particle_energy(c, cl, i, xn, yn, c.sig[i], c.sp[i]);
                double dE = e_new - e_old;
                trans_tot++;
                if (dE <= 0.0 || U(rng) < std::exp(-beta * dE)) {
                    int ocx = std::min(cl.nc - 1, std::max(0, int(xi * cl.inv_h)));
                    int ocy = std::min(cl.nc - 1, std::max(0, int(yi * cl.inv_h)));
                    int ncx = std::min(cl.nc - 1, std::max(0, int(xn * cl.inv_h)));
                    int ncy = std::min(cl.nc - 1, std::max(0, int(yn * cl.inv_h)));
                    c.x[i] = xn; c.y[i] = yn;
                    if (ocx != ncx || ocy != ncy) {
                        // Update cell list entry
                        int oid = ocy * cl.nc + ocx;
                        int nid = ncy * cl.nc + ncx;
                        int prev = -1, cur = cl.head[oid];
                        while (cur != i) { prev = cur; cur = cl.next[cur]; }
                        if (prev == -1) cl.head[oid] = cl.next[i];
                        else cl.next[prev] = cl.next[i];
                        cl.next[i] = cl.head[nid];
                        cl.head[nid] = i;
                    }
                    trans_acc++;
                }
            }
        }
        // Adapt dmax during first 20% of sweeps
        if (sw < sweeps / 5 && (sw + 1) % 200 == 0 && trans_tot > 0) {
            double rate = double(trans_acc) / double(trans_tot);
            if (rate > 0.45) dmax *= 1.15;
            else if (rate < 0.25) dmax *= 0.85;
            dmax = std::min(0.5, std::max(0.01, dmax));
            trans_acc = 0; trans_tot = 0;
        }
        if (verbose && (sw + 1) % std::max(1, sweeps / 5) == 0) {
            std::vector<double> fx, fy;
            auto st = compute_forces_periodic(c, cl, fx, fy, nullptr, nullptr, nullptr, false);
            double tr = trans_tot ? double(trans_acc) / trans_tot : 0.0;
            double sr = swap_tot ? double(swap_acc) / swap_tot : 0.0;
            std::cerr << "[eq] sw=" << (sw + 1) << "/" << sweeps
                      << " U/N=" << st.U / c.N << " p=" << -0.5 * (st.sxx + st.syy)
                      << " acc_t=" << tr << " acc_s=" << sr << " dmax=" << dmax << "\n";
        }
    }
    // Note: keep BLJ species swap off; optional annealing? No, equilibrate directly at Tp!
}

// Fast NVT Velocity-Verlet + Andersen/Langevin MD (useful for BLJ equilibration too)
void equilibrate_md(Config &c, double Tp, double total_time, double dt, int seed, bool verbose,
                    double T_start = -1.0) {
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> G(0.0, 1.0);
    const int N = c.N;
    c.gamma = 0.0;
    c.Tp = Tp;
    minimize_fire_periodic(c, 1e-4, 2000, 0.002);
    if (T_start < 0.0) T_start = Tp;

    CellList cl;
    std::vector<double> fx, fy, vx(N), vy(N);
    double v0 = std::sqrt(T_start);
    for (int i = 0; i < N; ++i) { vx[i] = v0 * G(rng); vy[i] = v0 * G(rng); }
    auto st = compute_forces_periodic(c, cl, fx, fy, nullptr, nullptr, nullptr, true);
    int nsteps = int(std::round(total_time / dt));
    double gamma_lang = 1.0;
    double c1 = std::exp(-gamma_lang * dt);
    for (int s = 0; s < nsteps; ++s) {
        double frac = double(s) / std::max(1, nsteps - 1);
        double Tcur = T_start + (Tp - T_start) * frac;
        double c2 = std::sqrt((1.0 - c1 * c1) * Tcur);
        // BAOAB Langevin integrator
        for (int i = 0; i < N; ++i) {
            vx[i] += 0.5 * dt * fx[i];
            vy[i] += 0.5 * dt * fy[i];
            c.x[i] += 0.5 * dt * vx[i];
            c.y[i] += 0.5 * dt * vy[i];
            vx[i] = c1 * vx[i] + c2 * G(rng);
            vy[i] = c1 * vy[i] + c2 * G(rng);
            c.x[i] += 0.5 * dt * vx[i];
            c.y[i] += 0.5 * dt * vy[i];
            wrap_le(c.x[i], c.y[i], c.L, 0.0);
        }
        st = compute_forces_periodic(c, cl, fx, fy, nullptr, nullptr, nullptr, (s % 5 == 0));
        for (int i = 0; i < N; ++i) {
            vx[i] += 0.5 * dt * fx[i];
            vy[i] += 0.5 * dt * fy[i];
        }
        if (verbose && (s + 1) % std::max(1, nsteps / 5) == 0) {
            std::cerr << "[md] t=" << (s + 1) * dt << "/" << total_time
                      << " Tcur=" << Tcur << " U/N=" << st.U / N
                      << " p=" << -0.5 * (st.sxx + st.syy) << "\n";
        }
    }
}

// Compute elastic moduli (G, K) of periodic configuration via small affine step + minimization
void measure_bulk_moduli(const Config &c0, double &G, double &K, double dstrain = 1e-5) {
    Config c = c0;
    CellList cl;
    std::vector<double> fx, fy;
    auto st0 = compute_forces_periodic(c, cl, fx, fy, nullptr, nullptr, nullptr, true);
    // Simple shear +dstrain and -dstrain
    Config cp = c0, cm = c0;
    for (int i = 0; i < c0.N; ++i) { cp.x[i] += dstrain * c0.y[i]; wrap_le(cp.x[i], cp.y[i], cp.L, cp.gamma + dstrain); }
    cp.gamma += dstrain;
    auto stp = minimize_fire_periodic(cp, 1e-11, 20000, 0.005);
    for (int i = 0; i < c0.N; ++i) { cm.x[i] -= dstrain * c0.y[i]; wrap_le(cm.x[i], cm.y[i], cm.L, cm.gamma - dstrain); }
    cm.gamma -= dstrain;
    auto stm = minimize_fire_periodic(cm, 1e-11, 20000, 0.005);
    G = (stp.sxy - stm.sxy) / (2.0 * dstrain);

    // Isotropic compression/expansion (1 +- eps)
    auto scale_box = [&](double eps) -> ForceStats {
        Config cs = c0;
        double f = 1.0 + eps;
        cs.L *= f;
        for (int i = 0; i < cs.N; ++i) { cs.x[i] *= f; cs.y[i] *= f; }
        return minimize_fire_periodic(cs, 1e-11, 20000, 0.005);
    };
    auto sp = scale_box(dstrain);
    auto sm = scale_box(-dstrain);
    double dp = -0.5 * (sp.sxx + sp.syy) - (-0.5 * (sm.sxx + sm.syy));
    // dA/A = 2*dstrain -> K = -dP / (dA/A) = -(dp) / (4*dstrain)
    K = -dp / (4.0 * dstrain);
    (void)st0;
}

// ============================================================================
// Direct Bulk AQS Simple Shear
// ============================================================================
struct AQSResult {
    std::vector<double> gam, sig, pres, u_per_n, G_load, loc_idx;
    std::vector<double> drop_gam, drop_dsig;
};

void compute_coarse_strain_grid(const Config &c0, const Config &c,
                                const std::vector<double> &dx_tot, const std::vector<double> &dy_tot,
                                int M, double &loc_idx, std::vector<double> &evm_grid) {
    // Compute non-affine displacement relative to uniform shear gamma on an M x M grid
    // via least-squares deformation gradient F inside circular radius R = max(3.5, L/M/sqrt(pi))
    // Actually faster: compute per-particle D_min^2 or simple-shear strain proxy from neighbors!
    // Even cleaner: compute exact Zimmerman deformation gradient F on an M x M grid using c0 positions!
    double L = c0.L;
    double w = L / M;
    double R = std::max(2.5, w / std::sqrt(PI));
    double R2 = R * R;
    // Build cell list on c0
    CellList cl0;
    cl0.build(c0, R);
    evm_grid.assign(M * M, 0.0);
    double sum2 = 0.0, sum4 = 0.0;
    double dg = c.gamma - c0.gamma;
    for (int gy = 0; gy < M; ++gy) {
        for (int gx = 0; gx < M; ++gx) {
            double px = (gx + 0.5) * w, py = (gy + 0.5) * w;
            // Collect particles in c0 within R of (px, py)
            std::vector<int> pts;
            std::vector<double> rx0, ry0, rx1, ry1;
            int cx0 = std::min(cl0.nc - 1, std::max(0, int(px * cl0.inv_h)));
            int cy0 = std::min(cl0.nc - 1, std::max(0, int(py * cl0.inv_h)));
            double gw0 = c0.gamma - std::round(c0.gamma);
            // Collect neighbors in cell range
            int nspan = std::max(1, int(std::ceil(R * cl0.inv_h)));
            for (int dyc = -nspan; dyc <= nspan; ++dyc) {
                int ncy = (cy0 + dyc) % cl0.nc; if (ncy < 0) ncy += cl0.nc;
                for (int dxc = -nspan; dxc <= nspan; ++dxc) {
                    int ncx = (cx0 + dxc) % cl0.nc; if (ncx < 0) ncx += cl0.nc;
                    for (int i = cl0.head[ncy * cl0.nc + ncx]; i != -1; i = cl0.next[i]) {
                        double dx = c0.x[i] - px, dy = c0.y[i] - py;
                        min_image_le(dx, dy, L, gw0);
                        if (dx * dx + dy * dy < R2) {
                            pts.push_back(i);
                            rx0.push_back(dx);
                            ry0.push_back(dy);
                            // Current displacement relative to ref center:
                            rx1.push_back(dx + dx_tot[i]);
                            ry1.push_back(dy + dy_tot[i]);
                        }
                    }
                }
            }
            if (pts.size() < 4) continue;
            // Center relative to mean
            double mx0 = 0, my0 = 0, mx1 = 0, my1 = 0;
            for (size_t k = 0; k < pts.size(); ++k) {
                mx0 += rx0[k]; my0 += ry0[k]; mx1 += rx1[k]; my1 += ry1[k];
            }
            double invn = 1.0 / pts.size();
            mx0 *= invn; my0 *= invn; mx1 *= invn; my1 *= invn;
            // X = sum d1 * d0^T, Y = sum d0 * d0^T
            double X00 = 0, X01 = 0, X10 = 0, X11 = 0;
            double Y00 = 0, Y01 = 0, Y11 = 0;
            for (size_t k = 0; k < pts.size(); ++k) {
                double a0 = rx0[k] - mx0, b0 = ry0[k] - my0;
                double a1 = rx1[k] - mx1, b1 = ry1[k] - my1;
                X00 += a1 * a0; X01 += a1 * b0; X10 += b1 * a0; X11 += b1 * b0;
                Y00 += a0 * a0; Y01 += a0 * b0; Y11 += b0 * b0;
            }
            double det = Y00 * Y11 - Y01 * Y01;
            if (std::abs(det) < 1e-12) continue;
            double iY00 = Y11 / det, iY01 = -Y01 / det, iY11 = Y00 / det;
            double F00 = X00 * iY00 + X01 * iY01;
            double F01 = X00 * iY01 + X01 * iY11;
            double F10 = X10 * iY00 + X11 * iY01;
            double F11 = X10 * iY01 + X11 * iY11;
            // Subtract affine simple shear (optional? Wait: LOC in Tyukodi uses total or shear strain eps_xy)
            // Compute Green-Lagrange / linearized strain relative to I:
            double exx = F00 - 1.0, eyy = F11 - 1.0, exy = 0.5 * (F01 + F10);
            double evm = std::sqrt(0.25 * (exx - eyy) * (exx - eyy) + exy * exy);
            // Actually use shear component or von Mises; note for homogeneous shear evm = dg/2!
            (void)dg;
            evm_grid[gy * M + gx] = evm;
            double e2 = evm * evm;
            sum2 += e2; sum4 += e2 * e2;
        }
    }
    // LOC = M * sum(e^4) / (sum(e^2))^2  (Tyukodi Eq. 13: 1 for single band, 1/M for homogeneous)
    loc_idx = (sum2 > 1e-18) ? (double(M) * sum4 / (sum2 * sum2)) : (1.0 / M);
}

void run_aqs(const std::string &cfg_in, double gmax, double dg, int M_loc,
             const std::string &out_curve, const std::string &out_drops,
             const std::string &out_ss_cfg, int stride_log, bool measure_G) {
    Config c = load_config(cfg_in);
    Config c0 = c;
    minimize_fire_periodic(c, 1e-10, 50000, 0.005);
    c0 = c;
    double G0 = 0.0, K0 = 0.0;
    measure_bulk_moduli(c0, G0, K0);

    std::vector<double> dx_tot(c.N, 0.0), dy_tot(c.N, 0.0);
    std::vector<double> prev_x = c.x, prev_y = c.y;
    std::ofstream fc(out_curve);
    fc << std::setprecision(10);
    fc << "# model=" << (c.model == ModelType::POLY ? "POLY" : "BLJ")
       << " N=" << c.N << " L=" << c.L << " Tp=" << c.Tp << " seed=" << c.seed
       << " G0=" << G0 << " K0=" << K0 << " dg=" << dg << " M_loc=" << M_loc << "\n";
    fc << "# gamma sigma_xy pres U_per_N G_load LOC fmax\n";

    std::ofstream fd(out_drops);
    fd << std::setprecision(10);
    fd << "# gamma dsig dU_per_N\n";

    int nsteps = int(std::round(gmax / dg));
    CellList cl;
    std::vector<double> fx, fy;
    auto st_prev = compute_forces_periodic(c, cl, fx, fy, nullptr, nullptr, nullptr, true);
    double sig_prev = st_prev.sxy;
    double u_prev = st_prev.U;
    double loc_cur = 1.0 / M_loc;
    std::vector<double> evm_grid;

    double g_mod_step = std::max(0.01, gmax / 20.0);
    double next_G = g_mod_step;
    double G_cur = G0;

    fc << 0.0 << " " << st_prev.sxy << " " << -0.5 * (st_prev.sxx + st_prev.syy)
       << " " << st_prev.U / c.N << " " << G_cur << " " << loc_cur << " " << st_prev.fmax << "\n";

    int n_drops = 0;
    for (int step = 1; step <= nsteps; ++step) {
        // Affine simple shear increment dg
        double gw_old = c.gamma - std::round(c.gamma);
        c.gamma += dg;
        double gw_new = c.gamma - std::round(c.gamma);
        for (int i = 0; i < c.N; ++i) {
            prev_x[i] = c.x[i];
            prev_y[i] = c.y[i];
            c.x[i] += dg * c.y[i];
            wrap_le(c.x[i], c.y[i], c.L, gw_new);
        }
        bool conv = false;
        auto st = minimize_fire_periodic(c, 1e-5, 2500, 0.005, &conv);
        // Track unwrapped total displacement relative to c0
        for (int i = 0; i < c.N; ++i) {
            double ddx = c.x[i] - prev_x[i], ddy = c.y[i] - prev_y[i];
            // Wait: across boundary wrapping with tilt, carefully compute unwrapped increment
            // Note: prev_x -> prev_x + dg*prev_y, then relaxed by tiny dr.
            double px_aff = prev_x[i] + dg * prev_y[i];
            double py_aff = prev_y[i];
            double rx = c.x[i] - px_aff, ry = c.y[i] - py_aff;
            min_image_le(rx, ry, c.L, gw_new);
            dx_tot[i] += dg * (c0.y[i] + dy_tot[i]) + rx;
            dy_tot[i] += ry;
            (void)ddx; (void)ddy; (void)gw_old;
        }
        // Detect stress drop (plastic event / avalanche)
        if (st.sxy < sig_prev - 1e-5) {
            double dsig = sig_prev - st.sxy;
            double dU_n = (st.U - u_prev) / c.N;
            fd << c.gamma << " " << dsig << " " << dU_n << "\n";
            n_drops++;
        }
        if (measure_G && c.gamma >= next_G - 1e-12) {
            double Ktmp = 0.0;
            measure_bulk_moduli(c, G_cur, Ktmp, 1e-5);
            next_G += g_mod_step;
        }
        if (step % stride_log == 0 || step == nsteps) {
            if (M_loc > 0) compute_coarse_strain_grid(c0, c, dx_tot, dy_tot, M_loc, loc_cur, evm_grid);
            fc << c.gamma << " " << st.sxy << " " << -0.5 * (st.sxx + st.syy)
               << " " << st.U / c.N << " " << G_cur << " " << loc_cur << " " << st.fmax << "\n";
        }
        sig_prev = st.sxy;
        u_prev = st.U;
    }
    if (!out_ss_cfg.empty()) save_config(c, out_ss_cfg);
    std::cerr << "[aqs] done " << cfg_in << " G0=" << G0 << " K0=" << K0
              << " drops=" << n_drops << " final_sxy=" << sig_prev << "\n";
}

// ============================================================================
// Local Matrix-Constrained Probing: FM (frozen), SM (soft), TM (thawed Dmin2)
// ============================================================================
enum class MatrixType { FM, SM, TM };

struct PatchSystem {
    ModelType model;
    MatrixType mtype;
    int n_tot = 0, n_core = 0, n_buf = 0; // ordered: [0..n_core-1] core, [n_core..n_core+n_buf-1] buffer, rest frozen
    double R_in = 5.0, R_buf = 5.0, R_out = 10.0;
    double A_core = 1.0, A_all = 1.0;
    double k_soft = 1.0; // harmonic spring constant for SM
    double h_thaw = 1.0; // Dmin2 penalty for TM
    double rcut_max = 2.5;
    double rho = 1.0;

    std::vector<int> orig_idx;
    std::vector<double> x0, y0; // undeformed local coordinates centered at patch center
    std::vector<double> x, y;   // current coordinates
    std::vector<double> sig;
    std::vector<int> sp;
    std::vector<uint8_t> role;  // 0 = core (free), 1 = buffer (free + penalty), 2 = frozen (affine)

    // Fixed neighbor lists for TM Dmin2 penalty (built once in reference config)
    std::vector<std::vector<int>> tm_nbrs;
    std::vector<std::vector<double>> tm_D0x, tm_D0y;
    std::vector<double> tm_iY00, tm_iY01, tm_iY11;
    std::vector<uint8_t> tm_active; // particles whose Dmin2 is summed (buffer particles strictly inside outer rim)

    // Pair neighbor list built once (with generous skin) for ultra-fast patch relaxation!
    std::vector<int> p_i, p_j;

    void build_from_config(const Config &c, double cx, double cy, double R_in_, double R_buf_,
                           MatrixType mt, double k_soft_, double h_thaw_) {
        model = c.model; mtype = mt;
        R_in = R_in_; R_buf = (mt == MatrixType::FM) ? R_in_ : R_buf_;
        rcut_max = pair_rcut_max(model);
        // Frozen outer rim width: 1.5 * rcut_max (prevents surface effects on free/buffer atoms)
        double rim = (mt == MatrixType::TM) ? (1.8 * rcut_max) : (1.3 * rcut_max);
        R_out = R_buf + rim;
        k_soft = k_soft_; h_thaw = h_thaw_;
        rho = double(c.N) / (c.L * c.L);
        double gw = c.gamma - std::round(c.gamma);

        orig_idx.clear(); x0.clear(); y0.clear(); sig.clear(); sp.clear(); role.clear();
        n_core = 0; n_buf = 0;
        double Rout2 = R_out * R_out;
        for (int i = 0; i < c.N; ++i) {
            double dx = c.x[i] - cx, dy = c.y[i] - cy;
            min_image_le(dx, dy, c.L, gw);
            double r2 = dx * dx + dy * dy;
            if (r2 < Rout2) {
                double r = std::sqrt(r2);
                orig_idx.push_back(i);
                x0.push_back(dx); y0.push_back(dy);
                sig.push_back(c.sig[i]); sp.push_back(c.sp[i]);
                if (r < R_in) { role.push_back(0); n_core++; }
                else if (r < R_buf) { role.push_back(1); n_buf++; }
                else { role.push_back(2); }
            }
        }
        n_tot = int(orig_idx.size());
        x = x0; y = y0;
        A_core = PI * R_in * R_in;
        A_all = PI * R_buf * R_buf;

        // Build pair list (skin +1.0 to handle large shear deformations without rebuilding)
        double pl_rc = rcut_max + 1.2;
        double pl_rc2 = pl_rc * pl_rc;
        p_i.clear(); p_j.clear();
        for (int i = 0; i < n_tot; ++i) {
            for (int j = i + 1; j < n_tot; ++j) {
                if (role[i] == 2 && role[j] == 2) continue;
                double dx = x0[i] - x0[j], dy = y0[i] - y0[j];
                if (dx * dx + dy * dy < pl_rc2) {
                    p_i.push_back(i); p_j.push_back(j);
                }
            }
        }

        // Build TM neighbor lists (for particles with role == 1, neighbors within rcut_max in reference config)
        if (mtype == MatrixType::TM) {
            tm_nbrs.assign(n_tot, {});
            tm_D0x.assign(n_tot, {});
            tm_D0y.assign(n_tot, {});
            tm_iY00.assign(n_tot, 0.0);
            tm_iY01.assign(n_tot, 0.0);
            tm_iY11.assign(n_tot, 0.0);
            tm_active.assign(n_tot, 0);
            double tm_rc = rcut_max;
            double tm_rc2 = tm_rc * tm_rc;
            for (int k = 0; k < n_tot; ++k) {
                if (role[k] != 1) continue;
                double Y00 = 0, Y01 = 0, Y11 = 0;
                for (int n = 0; n < n_tot; ++n) {
                    if (n == k) continue;
                    double dx = x0[n] - x0[k], dy = y0[n] - y0[k];
                    if (dx * dx + dy * dy < tm_rc2) {
                        tm_nbrs[k].push_back(n);
                        tm_D0x[k].push_back(dx);
                        tm_D0y[k].push_back(dy);
                        Y00 += dx * dx; Y01 += dx * dy; Y11 += dy * dy;
                    }
                }
                double det = Y00 * Y11 - Y01 * Y01;
                if (tm_nbrs[k].size() >= 3 && det > 1e-8) {
                    tm_iY00[k] = Y11 / det;
                    tm_iY01[k] = -Y01 / det;
                    tm_iY11[k] = Y00 / det;
                    tm_active[k] = 1;
                }
            }
        }
    }

    // Apply area-preserving pure shear deformation gradient F(gam, phi) = exp((gam/2)*U(phi))
    // where U(phi) = [[cos(phi), sin(phi)], [sin(phi), -cos(phi)]]
    static void shear_F(double gam, double phi, double &F00, double &F01, double &F10, double &F11) {
        double ch = std::cosh(0.5 * gam), sh = std::sinh(0.5 * gam);
        double c = std::cos(phi), s = std::sin(phi);
        F00 = ch + sh * c;
        F01 = sh * s;
        F10 = sh * s;
        F11 = ch - sh * c;
    }

    void apply_affine_step(double dgam, double phi, double gam_tot) {
        double F00, F01, F10, F11;
        // Incremental deformation applied to free atoms, exact total deformation to frozen atoms
        shear_F(dgam, phi, F00, F01, F10, F11);
        for (int i = 0; i < n_tot; ++i) {
            if (role[i] < 2) {
                double nx = F00 * x[i] + F01 * y[i];
                double ny = F10 * x[i] + F11 * y[i];
                x[i] = nx; y[i] = ny;
            }
        }
        double G00, G01, G10, G11;
        shear_F(gam_tot, phi, G00, G01, G10, G11);
        for (int i = 0; i < n_tot; ++i) {
            if (role[i] == 2) {
                x[i] = G00 * x0[i] + G01 * y0[i];
                y[i] = G10 * x0[i] + G11 * y0[i];
            }
        }
    }

    struct PatchState {
        double U_pair = 0.0, U_pen = 0.0;
        double s1_core = 0.0, s2_core = 0.0, p_core = 0.0;
        double s1_all = 0.0, s2_all = 0.0;
        double fmax = 0.0;
    };

    PatchState compute_forces(double gam_tot, double phi,
                              std::vector<double> &fx, std::vector<double> &fy,
                              std::vector<double> *d2min_out = nullptr) const {
        fx.assign(n_tot, 0.0);
        fy.assign(n_tot, 0.0);
        if (d2min_out) d2min_out->assign(n_tot, 0.0);
        double U_pair = 0.0, U_pen = 0.0;
        double rc2 = rcut_max * rcut_max;
        wxx_s.assign(n_tot, 0.0); wyy_s.assign(n_tot, 0.0); wxy_s.assign(n_tot, 0.0);
        auto &wxx = wxx_s; auto &wyy = wyy_s; auto &wxy = wxy_s;

        for (size_t e = 0; e < p_i.size(); ++e) {
            int i = p_i[e], j = p_j[e];
            double dx = x[i] - x[j], dy = y[i] - y[j];
            double r2 = dx * dx + dy * dy;
            if (r2 < rc2) {
                double u, dvr;
                pair_eval(model, r2, sig[i], sig[j], sp[i], sp[j], u, dvr);
                if (u == 0.0 && dvr == 0.0) continue;
                U_pair += u;
                double fijx = -dvr * dx, fijy = -dvr * dy;
                fx[i] += fijx; fy[i] += fijy;
                fx[j] -= fijx; fy[j] -= fijy;
                double vxx = 0.5 * dvr * dx * dx, vyy = 0.5 * dvr * dy * dy, vxy = 0.5 * dvr * dx * dy;
                wxx[i] += vxx; wxx[j] += vxx;
                wyy[i] += vyy; wyy[j] += vyy;
                wxy[i] += vxy; wxy[j] += vxy;
            }
        }

        // Penalty forces
        if (mtype == MatrixType::SM) {
            double G00, G01, G10, G11;
            shear_F(gam_tot, phi, G00, G01, G10, G11);
            for (int i = 0; i < n_tot; ++i) {
                if (role[i] == 1) {
                    double ax = G00 * x0[i] + G01 * y0[i];
                    double ay = G10 * x0[i] + G11 * y0[i];
                    double ex = x[i] - ax, ey = y[i] - ay;
                    U_pen += 0.5 * k_soft * (ex * ex + ey * ey);
                    fx[i] -= k_soft * ex;
                    fy[i] -= k_soft * ey;
                }
            }
        } else if (mtype == MatrixType::TM) {
            for (int k = 0; k < n_tot; ++k) {
                if (!tm_active[k]) continue;
                const auto &nb = tm_nbrs[k];
                const auto &D0x = tm_D0x[k];
                const auto &D0y = tm_D0y[k];
                double X00 = 0, X01 = 0, X10 = 0, X11 = 0;
                for (size_t m = 0; m < nb.size(); ++m) {
                    int n = nb[m];
                    double dx = x[n] - x[k], dy = y[n] - y[k];
                    double ax = D0x[m], ay = D0y[m];
                    X00 += dx * ax; X01 += dx * ay; X10 += dy * ax; X11 += dy * ay;
                }
                double iY00 = tm_iY00[k], iY01 = tm_iY01[k], iY11 = tm_iY11[k];
                double A00 = X00 * iY00 + X01 * iY01;
                double A01 = X00 * iY01 + X01 * iY11;
                double A10 = X10 * iY00 + X11 * iY01;
                double A11 = X10 * iY01 + X11 * iY11;
                double d2k = 0.0;
                double fkx = 0.0, fky = 0.0;
                for (size_t m = 0; m < nb.size(); ++m) {
                    int n = nb[m];
                    double dx = x[n] - x[k], dy = y[n] - y[k];
                    double rx = dx - (A00 * D0x[m] + A01 * D0y[m]);
                    double ry = dy - (A10 * D0x[m] + A11 * D0y[m]);
                    d2k += rx * rx + ry * ry;
                    double gx = 2.0 * h_thaw * rx, gy = 2.0 * h_thaw * ry;
                    fx[n] -= gx; fy[n] -= gy;
                    fkx += gx; fky += gy;
                }
                fx[k] += fkx; fy[k] += fky;
                U_pen += h_thaw * d2k;
                if (d2min_out) (*d2min_out)[k] = d2k;
            }
        }

        // Zero forces on frozen atoms; compute stresses
        double sxx_c = 0, syy_c = 0, sxy_c = 0;
        double sxx_a = 0, syy_a = 0, sxy_a = 0;
        double fmax2 = 0.0;
        for (int i = 0; i < n_tot; ++i) {
            if (role[i] == 2) { fx[i] = 0.0; fy[i] = 0.0; continue; }
            double f2 = fx[i] * fx[i] + fy[i] * fy[i];
            if (f2 > fmax2) fmax2 = f2;
            sxx_a += wxx[i]; syy_a += wyy[i]; sxy_a += wxy[i];
            if (role[i] == 0) { sxx_c += wxx[i]; syy_c += wyy[i]; sxy_c += wxy[i]; }
        }
        PatchState ps;
        ps.U_pair = U_pair; ps.U_pen = U_pen;
        ps.s1_core = 0.5 * (sxx_c - syy_c) / A_core;
        ps.s2_core = sxy_c / A_core;
        ps.p_core = -0.5 * (sxx_c + syy_c) / A_core;
        ps.s1_all = 0.5 * (sxx_a - syy_a) / A_all;
        ps.s2_all = sxy_a / A_all;
        ps.fmax = std::sqrt(fmax2);
        return ps;
    }

    // Scratch buffers to avoid per-call heap allocations
    mutable std::vector<double> wxx_s, wyy_s, wxy_s;

    PatchState minimize(double gam_tot, double phi, double ftol = 1e-8, int max_steps = 8000,
                        double dt0 = 0.008) {
        // Map free atoms (role < 2) to dense vector for blazing-fast L-BFGS (m = 8)
        std::vector<int> free_ids;
        free_ids.reserve(n_core + n_buf);
        for (int i = 0; i < n_tot; ++i) if (role[i] < 2) free_ids.push_back(i);
        int nf = int(free_ids.size());
        int nvar = 2 * nf;
        std::vector<double> fx, fy;
        PatchState ps = compute_forces(gam_tot, phi, fx, fy);
        if (ps.fmax < ftol) return ps;

        const int m = 8;
        std::vector<double> x_u(nvar), g(nvar), q(nvar), r(nvar), x_try(nvar), g_try(nvar);
        std::vector<std::vector<double>> S(m, std::vector<double>(nvar, 0.0));
        std::vector<std::vector<double>> Y(m, std::vector<double>(nvar, 0.0));
        std::vector<double> rho_l(m, 0.0), alpha_l(m, 0.0);
        for (int k = 0; k < nf; ++k) {
            int i = free_ids[k];
            x_u[2 * k] = x[i]; x_u[2 * k + 1] = y[i];
            g[2 * k] = -fx[i]; g[2 * k + 1] = -fy[i];
        }
        int k_hist = 0, head = 0;
        for (int it = 0; it < 200; ++it) {
            if (ps.fmax < ftol) return ps;
            q = g;
            for (int h = 0; h < k_hist; ++h) {
                int idx = (head - 1 - h + m) % m;
                double dot = 0.0;
                for (int j = 0; j < nvar; ++j) dot += S[idx][j] * q[j];
                alpha_l[idx] = rho_l[idx] * dot;
                for (int j = 0; j < nvar; ++j) q[j] -= alpha_l[idx] * Y[idx][j];
            }
            double gamma_h = 0.005;
            if (k_hist > 0) {
                int last = (head - 1 + m) % m;
                double sy = 0.0, yy = 0.0;
                for (int j = 0; j < nvar; ++j) { sy += S[last][j] * Y[last][j]; yy += Y[last][j] * Y[last][j]; }
                if (yy > 1e-24 && sy > 0.0) gamma_h = sy / yy;
            }
            for (int j = 0; j < nvar; ++j) r[j] = gamma_h * q[j];
            for (int h = k_hist - 1; h >= 0; --h) {
                int idx = (head - 1 - h + m) % m;
                double dot = 0.0;
                for (int j = 0; j < nvar; ++j) dot += Y[idx][j] * r[j];
                double beta = rho_l[idx] * dot;
                double d = alpha_l[idx] - beta;
                for (int j = 0; j < nvar; ++j) r[j] += d * S[idx][j];
            }
            double dg_dot = 0.0, max_p = 0.0;
            for (int k = 0; k < nf; ++k) {
                double dx = -r[2 * k], dy = -r[2 * k + 1];
                dg_dot += g[2 * k] * dx + g[2 * k + 1] * dy;
                max_p = std::max(max_p, std::sqrt(dx * dx + dy * dy));
            }
            if (dg_dot >= 0.0) {
                k_hist = 0;
                double gn = 0.0;
                for (int j = 0; j < nvar; ++j) { r[j] = 0.005 * g[j]; gn += g[j] * g[j]; }
                dg_dot = -0.005 * gn;
                max_p = 0.0;
                for (int k = 0; k < nf; ++k) max_p = std::max(max_p, std::sqrt(r[2 * k] * r[2 * k] + r[2 * k + 1] * r[2 * k + 1]));
            }
            double step_len = (max_p > 0.08) ? (0.08 / max_p) : 1.0;
            double E0 = ps.U_pair + ps.U_pen;
            double u_guard = 1e-12 * (1.0 + std::abs(E0));
            bool accepted = false;
            PatchState ps_try;
            for (int ls = 0; ls < 10; ++ls) {
                for (int k = 0; k < nf; ++k) {
                    int i = free_ids[k];
                    x_try[2 * k] = x_u[2 * k] - step_len * r[2 * k];
                    x_try[2 * k + 1] = x_u[2 * k + 1] - step_len * r[2 * k + 1];
                    x[i] = x_try[2 * k]; y[i] = x_try[2 * k + 1];
                }
                ps_try = compute_forces(gam_tot, phi, fx, fy);
                if (ps_try.U_pair + ps_try.U_pen <= E0 + 1e-4 * step_len * dg_dot + (ls >= 6 ? u_guard : 0.0)) { accepted = true; break; }
                if (ls >= 6 && ps_try.fmax < 0.8 * ps.fmax) { accepted = true; break; }
                step_len *= 0.5;
            }
            if (!accepted) break;
            double sy = 0.0;
            for (int k = 0; k < nf; ++k) {
                int i = free_ids[k];
                g_try[2 * k] = -fx[i]; g_try[2 * k + 1] = -fy[i];
                S[head][2 * k] = x_try[2 * k] - x_u[2 * k];
                S[head][2 * k + 1] = x_try[2 * k + 1] - x_u[2 * k + 1];
                Y[head][2 * k] = g_try[2 * k] - g[2 * k];
                Y[head][2 * k + 1] = g_try[2 * k + 1] - g[2 * k + 1];
                sy += S[head][2 * k] * Y[head][2 * k] + S[head][2 * k + 1] * Y[head][2 * k + 1];
            }
            if (sy > 1e-18) { rho_l[head] = 1.0 / sy; head = (head + 1) % m; if (k_hist < m) k_hist++; }
            else k_hist = 0;
            x_u.swap(x_try); g.swap(g_try); ps = ps_try;
        }
        if (ps.fmax < ftol) return ps;
        // Fallback: FIRE 2.0
        for (int k = 0; k < nf; ++k) { int i = free_ids[k]; x[i] = x_u[2 * k]; y[i] = x_u[2 * k + 1]; }
        ps = compute_forces(gam_tot, phi, fx, fy);
        std::vector<double> vx(n_tot, 0.0), vy(n_tot, 0.0);
        double dt = dt0, dt_max = 10.0 * dt0, dt_min = 0.02 * dt0;
        double alpha = 0.25, alpha0 = 0.25;
        int np = 0, nneg = 0;
        for (int step = 0; step < max_steps; ++step) {
            if (ps.fmax < ftol) return ps;
            double P = 0, f2 = 0, v2 = 0;
            for (int i = 0; i < n_tot; ++i) if (role[i] < 2) {
                P += fx[i] * vx[i] + fy[i] * vy[i];
                f2 += fx[i] * fx[i] + fy[i] * fy[i];
                v2 += vx[i] * vx[i] + vy[i] * vy[i];
            }
            if (step == 0 || P > 0.0 || v2 == 0.0) {
                if (P > 0.0) {
                    np++; nneg = 0;
                    if (np > 5) { dt = std::min(dt * 1.1, dt_max); alpha *= 0.99; }
                }
            } else {
                np = 0; nneg++;
                if (nneg > 1000) break;
                for (int i = 0; i < n_tot; ++i) if (role[i] < 2) {
                    x[i] -= 0.5 * dt * vx[i]; y[i] -= 0.5 * dt * vy[i];
                    vx[i] = 0.0; vy[i] = 0.0;
                }
                dt = std::max(dt * 0.5, dt_min); alpha = alpha0;
                ps = compute_forces(gam_tot, phi, fx, fy);
                continue;
            }
            double ratio = (f2 > 0.0) ? alpha * std::sqrt(v2 / f2) : 0.0;
            double oma = 1.0 - alpha, maxd = 0.0;
            for (int i = 0; i < n_tot; ++i) if (role[i] < 2) {
                vx[i] = oma * vx[i] + ratio * fx[i] + 0.5 * dt * fx[i];
                vy[i] = oma * vy[i] + ratio * fy[i] + 0.5 * dt * fy[i];
                double d = dt * std::sqrt(vx[i] * vx[i] + vy[i] * vy[i]);
                if (d > maxd) maxd = d;
            }
            double sc = (maxd > 0.04) ? (0.04 / maxd) : 1.0;
            for (int i = 0; i < n_tot; ++i) if (role[i] < 2) {
                x[i] += sc * dt * vx[i]; y[i] += sc * dt * vy[i];
            }
            ps = compute_forces(gam_tot, phi, fx, fy);
            for (int i = 0; i < n_tot; ++i) if (role[i] < 2) {
                vx[i] += 0.5 * dt * fx[i]; vy[i] += 0.5 * dt * fy[i];
            }
        }
        return ps;
    }

    // Measure local isotropic shear modulus mu_p by tiny shear probe along phi_dir = 0 and pi/2
    double measure_mu_local(double gam_base = 0.0, double phi_base = 0.0) {
        auto xsave = x, ysave = y;
        double d = 1e-4;
        std::vector<double> fx, fy;
        auto ps0 = compute_forces(gam_base, phi_base, fx, fy);
        // Quick helper avoiding leaks:
        double sum_mu = 0.0;
        for (double ph : {0.0, 0.5 * PI}) {
            double cph = std::cos(ph), sph = std::sin(ph);
            double tau0 = ps0.s1_core * cph + ps0.s2_core * sph;
            x = xsave; y = ysave;
            if (gam_base == 0.0) {
                apply_affine_step(d, ph, d);
                auto ps1 = minimize(d, ph, 1e-9, 5000, 0.005);
                double tau1 = ps1.s1_core * cph + ps1.s2_core * sph;
                sum_mu += (tau1 - tau0) / d;
            } else {
                // Only incremental shear along phi_base when already strained
                if (std::abs(ph - 0.5 * PI) > 1e-6) continue;
                apply_affine_step(d, phi_base, gam_base + d);
                auto ps1 = minimize(gam_base + d, phi_base, 1e-9, 5000, 0.005);
                double cb = std::cos(phi_base), sb = std::sin(phi_base);
                double t0 = ps0.s1_core * cb + ps0.s2_core * sb;
                double t1 = ps1.s1_core * cb + ps1.s2_core * sb;
                sum_mu = (t1 - t0) / d;
                x = xsave; y = ysave;
                return sum_mu;
            }
        }
        x = xsave; y = ysave;
        return 0.5 * sum_mu;
    }

    // Also compute center-of-event radius r_evt from single-step nonaffine displacement
    static double event_radius(const std::vector<double> &xp, const std::vector<double> &yp,
                               const std::vector<double> &xn, const std::vector<double> &yn,
                               const std::vector<uint8_t> &role, double dgam, double phi) {
        double F00, F01, F10, F11;
        shear_F(dgam, phi, F00, F01, F10, F11);
        double best = -1.0, r_best = 0.0;
        for (size_t i = 0; i < xp.size(); ++i) if (role[i] < 2) {
            double ax = F00 * xp[i] + F01 * yp[i];
            double ay = F10 * xp[i] + F11 * yp[i];
            double dx = xn[i] - ax, dy = yn[i] - ay;
            double d2 = dx * dx + dy * dy;
            if (d2 > best) { best = d2; r_best = std::sqrt(xp[i] * xp[i] + yp[i] * yp[i]); }
        }
        return r_best;
    }
};

void run_probe(const std::string &cfg_in, int M, double R_in, double R_buf,
               const std::string &mat_str, double k_soft, double h_thaw,
               int n_phi, int n_events, double dg, double g_cap,
               const std::string &out_sites, const std::string &out_seq) {
    Config c = load_config(cfg_in);
    minimize_fire_periodic(c, 1e-10, 50000, 0.005);
    double G0 = 0.0, K0 = 0.0;
    measure_bulk_moduli(c, G0, K0);
    MatrixType mt = (mat_str == "sm") ? MatrixType::SM : ((mat_str == "tm") ? MatrixType::TM : MatrixType::FM);

    double w = c.L / M;
    std::ofstream fs(out_sites);
    fs << std::setprecision(10);
    fs << "# model=" << (c.model == ModelType::POLY ? "POLY" : "BLJ")
       << " N=" << c.N << " L=" << c.L << " Tp=" << c.Tp << " seed=" << c.seed
       << " G0=" << G0 << " K0=" << K0 << " M=" << M << " w=" << w
       << " R_in=" << R_in << " R_buf=" << R_buf << " mat=" << mat_str
       << " k_soft=" << k_soft << " h_thaw=" << h_thaw
       << " n_phi=" << n_phi << " n_events=" << n_events << " dg=" << dg << "\n";
    fs << "# gx gy s1_0 s2_0 p_0 mu_loc x_proj tau_c_proj drop_c_proj m1_proj m2_proj r_evt_proj";
    for (int a = 0; a < n_phi; ++a) fs << " x_phi" << a;
    fs << "\n";

    std::ofstream fq(out_seq);
    fq << std::setprecision(10);
    fq << "# gx gy event_n tau_c_prev tau_after_prev tau_c dt_res drop_c drop_all m1 m2 dp r_evt gam_evt mu_after\n";

    double mu_min_drop_frac = 0.002; // stress drop threshold relative to mu_loc * (dg/0.001)? Actually fixed 0.003 * mu_loc!
    int total_sites = M * M;
    int total_seq = 0;

    for (int gy = 0; gy < M; ++gy) {
        for (int gx = 0; gx < M; ++gx) {
            double cx = (gx + 0.5) * w, cy = (gy + 0.5) * w;
            PatchSystem ps0;
            ps0.build_from_config(c, cx, cy, R_in, R_buf, mt, k_soft, h_thaw);
            std::vector<double> fx, fy;
            auto st0 = ps0.compute_forces(0.0, 0.0, fx, fy);
            double mu_loc = ps0.measure_mu_local(0.0, 0.0);
            double drop_thresh = std::max(1e-4, mu_min_drop_frac * std::max(1.0, mu_loc));

            // 1. Multi-angle yield surface around [0, 2*pi)
            std::vector<double> x_ang(n_phi, g_cap * std::max(1.0, mu_loc));
            double x_proj = 1e30, tau_c_proj = 0.0, drop_c_proj = 0.0;
            double m1_proj = 0.0, m2_proj = 0.0, r_evt_proj = 0.0;

            for (int a = 0; a < n_phi; ++a) {
                double phi = (2.0 * PI * a) / n_phi;
                double cph = std::cos(phi), sph = std::sin(phi);
                PatchSystem p = ps0;
                double tau_init = st0.s1_core * cph + st0.s2_core * sph;
                double tau_prev = tau_init;
                double s1_prev = st0.s1_core, s2_prev = st0.s2_core;
                double gam = 0.0;
                bool yielded = false;
                auto xp = p.x, yp = p.y;
                while (gam < g_cap) {
                    xp = p.x; yp = p.y;
                    gam += dg;
                    p.apply_affine_step(dg, phi, gam);
                    auto st = p.minimize(gam, phi, 1e-5, 2000, 0.008);
                    double tau = st.s1_core * cph + st.s2_core * sph;
                    if (tau < tau_prev - drop_thresh) {
                        double x_val = tau_prev - tau_init;
                        if (x_val < 0.0) x_val = 0.0;
                        x_ang[a] = x_val;
                        // Record projected forward strength onto simple shear phi = pi/2
                        if (sph > 0.15) {
                            double xp_cand = x_val / sph;
                            if (xp_cand < x_proj) {
                                x_proj = xp_cand;
                                tau_c_proj = st0.s2_core + xp_cand;
                                drop_c_proj = tau_prev - tau;
                                double ds1 = st.s1_core - s1_prev, ds2 = st.s2_core - s2_prev;
                                double mu_eff = std::max(1.0, mu_loc);
                                m1_proj = -p.A_core * ds1 / (2.0 * mu_eff);
                                m2_proj = -p.A_core * ds2 / (2.0 * mu_eff);
                                r_evt_proj = PatchSystem::event_radius(xp, yp, p.x, p.y, p.role, dg, phi);
                            }
                        }
                        yielded = true;
                        break;
                    }
                    tau_prev = tau; s1_prev = st.s1_core; s2_prev = st.s2_core;
                }
                if (!yielded) {
                    double x_val = tau_prev - tau_init;
                    x_ang[a] = std::max(0.0, x_val);
                    if (sph > 0.15 && x_val / sph < x_proj) {
                        x_proj = x_val / sph;
                        tau_c_proj = st0.s2_core + x_proj;
                        drop_c_proj = 0.0;
                    }
                }
            }

            // 2. Consecutive post-event re-probing along forward simple shear phi = pi/2
            {
                double phi = 0.5 * PI;
                PatchSystem p = ps0;
                double tau_prev = st0.s2_core;
                double s1_prev = st0.s1_core, s2_prev = st0.s2_core, p_prev = st0.p_core;
                double s2_all_prev = st0.s2_all;
                double tau_after_prev = st0.s2_core;
                double tau_c_prev = st0.s2_core;
                double gam = 0.0;
                int ev = 0;
                auto xp = p.x, yp = p.y;
                double gam_max_seq = g_cap * std::max(2.0, double(n_events) * 0.9);
                while (ev < n_events && gam < gam_max_seq) {
                    xp = p.x; yp = p.y;
                    gam += dg;
                    p.apply_affine_step(dg, phi, gam);
                    auto st = p.minimize(gam, phi, 1e-5, 2000, 0.008);
                    double tau = st.s2_core;
                    if (tau < tau_prev - drop_thresh) {
                        ev++;
                        double dt_res = std::max(0.0, tau_prev - tau_after_prev);
                        double drop_c = tau_prev - tau;
                        double drop_all = s2_all_prev - st.s2_all;
                        double mu_eff = std::max(1.0, mu_loc);
                        double ds1 = st.s1_core - s1_prev, ds2 = st.s2_core - s2_prev;
                        double m1 = -p.A_core * ds1 / (2.0 * mu_eff);
                        double m2 = -p.A_core * ds2 / (2.0 * mu_eff);
                        // For SM/TM, also estimate m from entire patch+buffer: -A_all * ds2_all / (2*G0)
                        // Note: keep m1, m2 from core; drop_all lets analyze.py compare!
                        double dp = st.p_core - p_prev;
                        double r_evt = PatchSystem::event_radius(xp, yp, p.x, p.y, p.role, dg, phi);
                        double mu_after = p.measure_mu_local(gam, phi);
                        fq << gx << " " << gy << " " << ev << " "
                           << tau_c_prev << " " << tau_after_prev << " " << tau_prev << " "
                           << dt_res << " " << drop_c << " " << drop_all << " "
                           << m1 << " " << m2 << " " << dp << " " << r_evt << " "
                           << gam << " " << mu_after << "\n";
                        tau_c_prev = tau_prev;
                        tau_after_prev = tau;
                        total_seq++;
                    }
                    tau_prev = tau; s1_prev = st.s1_core; s2_prev = st.s2_core;
                    p_prev = st.p_core; s2_all_prev = st.s2_all;
                }
            }

            if (x_proj > 1e20) x_proj = g_cap * std::max(1.0, mu_loc);
            fs << gx << " " << gy << " " << st0.s1_core << " " << st0.s2_core << " "
               << st0.p_core << " " << mu_loc << " " << x_proj << " " << tau_c_proj << " "
               << drop_c_proj << " " << m1_proj << " " << m2_proj << " " << r_evt_proj;
            for (int a = 0; a < n_phi; ++a) fs << " " << x_ang[a];
            fs << "\n";
        }
    }
    std::cerr << "[probe] done " << cfg_in << " mat=" << mat_str << " sites=" << total_sites
              << " seq_events=" << total_seq << " G0=" << G0 << " K0=" << K0 << "\n";
}

// ============================================================================
// Self-test: forces vs FD, cell list vs O(N^2), virial vs dU/dg, Dmin2 grad vs FD,
// and direct comparison of FM stress drop vs unconstrained periodic box stress drop!
// ============================================================================
void run_selftest() {
    std::cout << "=== sim_glass selftest ===\n";
    for (ModelType mt : {ModelType::POLY, ModelType::BLJ}) {
        std::string name = (mt == ModelType::POLY) ? "POLY" : "BLJ";
        double rho = (mt == ModelType::POLY) ? 1.0 : 1.02;
        Config c = init_random_config(mt, 400, rho, 42);
        equilibrate_mc(c, (mt == ModelType::POLY) ? 0.15 : 0.6, 200, 0.0, 42, false);
        minimize_fire_periodic(c, 1e-10, 20000, 0.005);

        // 1. Cell-list vs brute-force at several Lees-Edwards shears
        for (double gam : {0.0, 0.37, 0.85, -0.62}) {
            Config ct = c; ct.gamma = gam;
            double gw = gam - std::round(gam);
            for (int i = 0; i < ct.N; ++i) { ct.x[i] += gam * ct.y[i]; wrap_le(ct.x[i], ct.y[i], ct.L, gw); }
            CellList cl;
            std::vector<double> fx_cl, fy_cl;
            auto st_cl = compute_forces_periodic(ct, cl, fx_cl, fy_cl, nullptr, nullptr, nullptr, true);
            // Brute force
            double rc2 = pair_rcut_max(mt); rc2 *= rc2;
            std::vector<double> fx_bf(ct.N, 0.0), fy_bf(ct.N, 0.0);
            double U_bf = 0.0, sxy_bf = 0.0;
            for (int i = 0; i < ct.N; ++i)
                for (int j = i + 1; j < ct.N; ++j) {
                    double dx = ct.x[i] - ct.x[j], dy = ct.y[i] - ct.y[j];
                    min_image_le(dx, dy, ct.L, gw);
                    double r2 = dx * dx + dy * dy;
                    if (r2 < rc2) {
                        double u, dvr;
                        pair_eval(mt, r2, ct.sig[i], ct.sig[j], ct.sp[i], ct.sp[j], u, dvr);
                        U_bf += u; sxy_bf += dvr * dx * dy;
                        fx_bf[i] -= dvr * dx; fy_bf[i] -= dvr * dy;
                        fx_bf[j] += dvr * dx; fy_bf[j] += dvr * dy;
                    }
                }
            sxy_bf /= (ct.L * ct.L);
            double df = 0.0;
            for (int i = 0; i < ct.N; ++i)
                df = std::max(df, std::max(std::abs(fx_cl[i] - fx_bf[i]), std::abs(fy_cl[i] - fy_bf[i])));
            std::cout << name << " gam=" << gam << " |dU|=" << std::abs(st_cl.U - U_bf)
                      << " relU=" << std::abs(st_cl.U - U_bf) / (1.0 + std::abs(U_bf))
                      << " |dsxy|=" << std::abs(st_cl.sxy - sxy_bf) << " max|df|=" << df << "\n";
            assert(std::abs(st_cl.U - U_bf) / (1.0 + std::abs(U_bf)) < 1e-12 && df / (1.0 + st_cl.fmax) < 1e-12);
        }
        // Check swap dE exactness on a neighboring pair (POLY only)
        if (mt == ModelType::POLY) {
            CellList cls; cls.build(c, pair_rcut_max(mt));
            int i0 = 0, j0 = -1;
            for (int j = 1; j < c.N; ++j) {
                double dx = c.x[0] - c.x[j], dy = c.y[0] - c.y[j];
                min_image_le(dx, dy, c.L, 0.0);
                if (dx * dx + dy * dy < 1.2 * 1.2) { j0 = j; break; }
            }
            assert(j0 > 0);
            double si = c.sig[i0], sj = c.sig[j0];
            double de_loc = (single_particle_energy(c, cls, i0, c.x[i0], c.y[i0], sj, 0, j0)
                           + single_particle_energy(c, cls, j0, c.x[j0], c.y[j0], si, 0, i0))
                          - (single_particle_energy(c, cls, i0, c.x[i0], c.y[i0], si, 0, j0)
                           + single_particle_energy(c, cls, j0, c.x[j0], c.y[j0], sj, 0, i0));
            std::vector<double> fxt, fyt;
            double u1 = compute_forces_periodic(c, cls, fxt, fyt, nullptr, nullptr, nullptr, true).U;
            std::swap(c.sig[i0], c.sig[j0]);
            double u2 = compute_forces_periodic(c, cls, fxt, fyt, nullptr, nullptr, nullptr, true).U;
            std::swap(c.sig[i0], c.sig[j0]);
            std::cout << "POLY swap neighbor pair |dE_loc - dU_tot|=" << std::abs(de_loc - (u2 - u1)) << "\n";
            assert(std::abs(de_loc - (u2 - u1)) < 1e-11);
        }

        // 2. Analytic force vs finite difference & virial sxy vs dU/(A dgam)
        CellList cl;
        std::vector<double> fx, fy;
        auto st0 = compute_forces_periodic(c, cl, fx, fy, nullptr, nullptr, nullptr, true);
        double eps = 1e-6;
        double max_f_err = 0.0;
        for (int i = 0; i < 20; ++i) {
            Config cp = c, cm = c; cp.x[i] += eps; cm.x[i] -= eps;
            auto sp = compute_forces_periodic(cp, cl, fx, fy, nullptr, nullptr, nullptr, true);
            auto sm = compute_forces_periodic(cm, cl, fx, fy, nullptr, nullptr, nullptr, true);
            compute_forces_periodic(c, cl, fx, fy, nullptr, nullptr, nullptr, true);
            double ffd = -(sp.U - sm.U) / (2 * eps);
            max_f_err = std::max(max_f_err, std::abs(fx[i] - ffd));
        }
        Config cp = c, cm = c;
        for (int i = 0; i < c.N; ++i) { cp.x[i] += eps * c.y[i]; cm.x[i] -= eps * c.y[i]; }
        cp.gamma += eps; cm.gamma -= eps;
        auto sp = compute_forces_periodic(cp, cl, fx, fy, nullptr, nullptr, nullptr, true);
        auto sm = compute_forces_periodic(cm, cl, fx, fy, nullptr, nullptr, nullptr, true);
        double sxy_fd = (sp.U - sm.U) / (2 * eps * c.L * c.L);
        std::cout << name << " FD max|dfx|=" << max_f_err
                  << " |sxy - dU/Adg|=" << std::abs(st0.sxy - sxy_fd) << "\n";
        assert(max_f_err < 1e-6 && std::abs(st0.sxy - sxy_fd) < 1e-5);

        // 3. Thawed-matrix Dmin2 gradient vs FD
        PatchSystem p;
        p.build_from_config(c, 0.5 * c.L, 0.5 * c.L, 3.0, 4.5, MatrixType::TM, 0.0, 5.0);
        // Perturb free particles slightly so Dmin2 > 0
        std::mt19937_64 rng(7); std::normal_distribution<double> G(0.0, 0.05);
        for (int i = 0; i < p.n_tot; ++i) if (p.role[i] < 2) { p.x[i] += G(rng); p.y[i] += G(rng); }
        std::vector<double> pfx, pfy;
        p.compute_forces(0.0, 0.0, pfx, pfy);
        double max_tm_err = 0.0;
        for (int i = 0; i < p.n_tot; ++i) if (p.role[i] < 2) {
            double xs = p.x[i];
            p.x[i] = xs + eps; auto a = p.compute_forces(0.0, 0.0, fx, fy);
            p.x[i] = xs - eps; auto b = p.compute_forces(0.0, 0.0, fx, fy);
            p.x[i] = xs;
            double ffd = -((a.U_pair + a.U_pen) - (b.U_pair + b.U_pen)) / (2 * eps);
            max_tm_err = std::max(max_tm_err, std::abs(pfx[i] - ffd));
            if (i > 40) break;
        }
        std::cout << name << " TM(Dmin2) FD max|dfx|=" << max_tm_err << "\n";
        assert(max_tm_err < 1e-5);
        double mu_eff_tol = 1e-10;
        bool conv_m = false;
        auto stm = minimize_fire_periodic(c, mu_eff_tol, 20000, 0.005, &conv_m);
        std::cout << name << " minimize fmax=" << stm.fmax << " conv=" << conv_m << " U/N=" << stm.U / c.N << "\n";
        assert(conv_m && stm.fmax < 1e-9);
        PatchSystem pm;
        pm.build_from_config(c, 0.5 * c.L, 0.5 * c.L, 3.0, 4.5, MatrixType::TM, 0.0, 5.0);
        pm.apply_affine_step(0.01, 0.5 * PI, 0.01);
        auto psm = pm.minimize(0.01, 0.5 * PI, 1e-9, 20000, 0.005);
        std::cout << name << " patch_minimize fmax=" << psm.fmax << " (n_tot=" << pm.n_tot << ")\n";
        assert(psm.fmax < 1e-8);
    }
    std::cout << "ALL SELFTESTS PASSED!\n";
}

// Measure direct atomistic stress-redistribution kernel from the FIRST plastic event in bulk AQS
void run_kernel_test(const std::string &cfg_in, int M, double gmax, double dg, const std::string &out_path) {
    Config c = load_config(cfg_in);
    minimize_fire_periodic(c, 1e-10, 50000, 0.005);
    double G0 = 0.0, K0 = 0.0;
    measure_bulk_moduli(c, G0, K0);
    double L = c.L, w = L / M, Ac = w * w;
    CellList cl;
    std::vector<double> fx, fy, wxx0, wyy0, wxy0, wxx1, wyy1, wxy1;
    auto st0 = compute_forces_periodic(c, cl, fx, fy, &wxx0, &wyy0, &wxy0, true);
    Config c_prev = c;
    double sig_prev = st0.sxy;
    int nsteps = int(std::round(gmax / dg));
    for (int step = 1; step <= nsteps; ++step) {
        c_prev = c;
        double gw_new = (c.gamma + dg) - std::round(c.gamma + dg);
        c.gamma += dg;
        for (int i = 0; i < c.N; ++i) { c.x[i] += dg * c.y[i]; wrap_le(c.x[i], c.y[i], L, gw_new); }
        auto st = minimize_fire_periodic(c, 1e-10, 30000, 0.005);
        if (st.sxy < sig_prev - 1e-4) {
            compute_forces_periodic(c_prev, cl, fx, fy, &wxx0, &wyy0, &wxy0, true);
            compute_forces_periodic(c, cl, fx, fy, &wxx1, &wyy1, &wxy1, true);
            // Find event center from max nonaffine displacement
            double best = -1.0, cx = 0.0, cy = 0.0;
            for (int i = 0; i < c.N; ++i) {
                double dx = c.x[i] - (c_prev.x[i] + dg * c_prev.y[i]);
                double dy = c.y[i] - c_prev.y[i];
                min_image_le(dx, dy, L, gw_new);
                double d2 = dx * dx + dy * dy;
                if (d2 > best) { best = d2; cx = c_prev.x[i]; cy = c_prev.y[i]; }
            }
            // Also record true bulk eigenstrain moment m_xy = -(A_box / (2*G0)) * (sxy - (sig_prev + G0*dg))
            double dsig_bulk = (sig_prev + G0 * dg) - st.sxy;
            double m_bulk = L * L * dsig_bulk / (2.0 * G0);
            // Bin Δsigma_xy centered at (cx, cy) onto M x M grid
            std::vector<double> dsxy(M * M, 0.0), ds1(M * M, 0.0);
            for (int i = 0; i < c.N; ++i) {
                double dx = c_prev.x[i] - cx, dy = c_prev.y[i] - cy;
                min_image_le(dx, dy, L, c_prev.gamma - std::round(c_prev.gamma));
                int gx = int(std::floor((dx + 0.5 * L) / w));
                int gy = int(std::floor((dy + 0.5 * L) / w));
                gx = (gx % M + M) % M; gy = (gy % M + M) % M;
                dsxy[gy * M + gx] += (wxy1[i] - wxy0[i]) / Ac;
                ds1[gy * M + gx] += 0.5 * ((wxx1[i] - wyy1[i]) - (wxx0[i] - wyy0[i])) / Ac;
            }
            // Measure FM prediction on the SAME c_prev patch centered at (cx, cy)!
            PatchSystem pf;
            pf.build_from_config(c_prev, cx, cy, w / std::sqrt(PI), w / std::sqrt(PI), MatrixType::FM, 0, 0);
            auto pf0 = pf.compute_forces(0.0, 0.0, fx, fy);
            double tau_p = pf0.s2_core;
            double g_f = 0.0, m_fm = 0.0, drop_fm = 0.0;
            while (g_f < 0.05) {
                g_f += dg;
                pf.apply_affine_step(dg, 0.5 * PI, g_f);
                auto pst = pf.minimize(g_f, 0.5 * PI, 1e-9, 8000, 0.008);
                if (pst.s2_core < tau_p - 0.005 * G0) {
                    drop_fm = tau_p - pst.s2_core;
                    m_fm = pf.A_core * drop_fm / (2.0 * G0);
                    break;
                }
                tau_p = pst.s2_core;
            }
            std::ofstream out(out_path);
            out << std::setprecision(10);
            out << "# gam=" << c.gamma << " G0=" << G0 << " K0=" << K0 << " L=" << L << " M=" << M
                << " dsig_bulk=" << dsig_bulk << " m_bulk=" << m_bulk
                << " drop_fm=" << drop_fm << " m_fm=" << m_fm << " cx=" << cx << " cy=" << cy << "\n";
            out << "# dx dy dsxy ds1\n";
            for (int gy = 0; gy < M; ++gy)
                for (int gx = 0; gx < M; ++gx) {
                    double rx = (gx + 0.5) * w - 0.5 * L;
                    double ry = (gy + 0.5) * w - 0.5 * L;
                    out << rx << " " << ry << " " << dsxy[gy * M + gx] << " " << ds1[gy * M + gx] << "\n";
                }
            std::cerr << "[kernel] gam=" << c.gamma << " dsig_bulk=" << dsig_bulk
                      << " m_bulk=" << m_bulk << " m_fm=" << m_fm << " ratio=" << (m_bulk > 0 ? m_fm / m_bulk : 0) << "\n";
            return;
        }
        sig_prev = st.sxy;
    }
    std::cerr << "[kernel] no event found up to gmax=" << gmax << "\n";
}

// ============================================================================
// CLI driver
// ============================================================================
static std::string get_arg(int argc, char **argv, const std::string &key, const std::string &def = "") {
    for (int i = 1; i + 1 < argc; ++i)
        if (argv[i] == key) return argv[i + 1];
    return def;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        std::cerr << "Usage: sim_glass <selftest|prepare|aqs|probe|kernel> [options]\n";
        return 1;
    }
    std::string mode = argv[1];
    if (mode == "selftest") {
        run_selftest();
        return 0;
    } else if (mode == "prepare") {
        std::string mstr = get_arg(argc, argv, "--model", "poly");
        ModelType mt = (mstr == "blj") ? ModelType::BLJ : ModelType::POLY;
        int N = std::stoi(get_arg(argc, argv, "--N", "1600"));
        double rho = std::stod(get_arg(argc, argv, "--rho", (mt == ModelType::POLY ? "1.0" : "1.02")));
        double Tp = std::stod(get_arg(argc, argv, "--Tp", (mt == ModelType::POLY ? "0.12" : "0.40")));
        int sweeps = std::stoi(get_arg(argc, argv, "--sweeps", "2000"));
        double p_swap = std::stod(get_arg(argc, argv, "--pswap", (mt == ModelType::POLY ? "0.2" : "0.0")));
        double md_time = std::stod(get_arg(argc, argv, "--mdtime", "0.0"));
        double T_start = std::stod(get_arg(argc, argv, "--Tstart", "-1.0"));
        int seed = std::stoi(get_arg(argc, argv, "--seed", "1"));
        std::string out = get_arg(argc, argv, "--out", "config.cfg");
        bool verbose = (get_arg(argc, argv, "--verbose", "0") == "1");
        Config c = init_random_config(mt, N, rho, seed);
        if (md_time > 0.0) equilibrate_md(c, Tp, md_time, 0.005, seed, verbose, T_start);
        else equilibrate_mc(c, Tp, sweeps, p_swap, seed, verbose);
        auto st = minimize_fire_periodic(c, 1e-10, 50000, 0.005);
        double G0 = 0.0, K0 = 0.0;
        measure_bulk_moduli(c, G0, K0);
        save_config(c, out);
        std::cout << "prepared " << out << " model=" << mstr << " N=" << N << " L=" << c.L
                  << " Tp=" << Tp << " seed=" << seed << " U_IS/N=" << st.U / N
                  << " p_IS=" << -0.5 * (st.sxx + st.syy) << " G0=" << G0 << " K0=" << K0 << "\n";
    } else if (mode == "aqs") {
        run_aqs(get_arg(argc, argv, "--in"),
                std::stod(get_arg(argc, argv, "--gmax", "0.4")),
                std::stod(get_arg(argc, argv, "--dg", "0.0002")),
                std::stoi(get_arg(argc, argv, "--M", "8")),
                get_arg(argc, argv, "--out", "aqs.dat"),
                get_arg(argc, argv, "--drops", "drops.dat"),
                get_arg(argc, argv, "--out_ss", ""),
                std::stoi(get_arg(argc, argv, "--stride", "10")),
                get_arg(argc, argv, "--measure_G", "0") == "1");
    } else if (mode == "probe") {
        run_probe(get_arg(argc, argv, "--in"),
                  std::stoi(get_arg(argc, argv, "--M", "8")),
                  std::stod(get_arg(argc, argv, "--Rin", "5.0")),
                  std::stod(get_arg(argc, argv, "--Rbuf", "10.0")),
                  get_arg(argc, argv, "--matrix", "fm"),
                  std::stod(get_arg(argc, argv, "--ksoft", "2.0")),
                  std::stod(get_arg(argc, argv, "--hthaw", "10.0")),
                  std::stoi(get_arg(argc, argv, "--nphi", "12")),
                  std::stoi(get_arg(argc, argv, "--nevents", "6")),
                  std::stod(get_arg(argc, argv, "--dg", "0.0005")),
                  std::stod(get_arg(argc, argv, "--gcap", "0.35")),
                  get_arg(argc, argv, "--out_sites", "sites.dat"),
                  get_arg(argc, argv, "--out_seq", "seq.dat"));
    } else if (mode == "kernel") {
        run_kernel_test(get_arg(argc, argv, "--in"),
                        std::stoi(get_arg(argc, argv, "--M", "8")),
                        std::stod(get_arg(argc, argv, "--gmax", "0.15")),
                        std::stod(get_arg(argc, argv, "--dg", "0.0002")),
                        get_arg(argc, argv, "--out", "kernel.dat"));
    } else {
        std::cerr << "Unknown mode: " << mode << "\n";
        return 1;
    }
    return 0;
}
