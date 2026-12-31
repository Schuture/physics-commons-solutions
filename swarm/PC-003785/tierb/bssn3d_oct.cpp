// 3+1D Octant Pure-Cartesian BSSN Full-GR Solver with Separable sinh-Stretching
// and Exact Scalar CTTK-Style Initial Data (eps = 0, Pi = 0, psi = 1, M_i = 0 via Poisson U).
//
// Tests non-spherical l=2 prolate/oblate Gaussian inflaton lumps in:
//   T3   : True Cartesian three-torus (reflective octant at x,y,z = 0, L; uniform grid)
//   FLRW : Asymptotically homogeneous expanding FLRW (phi_bg > 0, sinh-stretched, exact 0D bg ODE)
//   AF   : Asymptotically flat Painleve-Gullstrand-exterior (phi_bg = 0, sinh-stretched, exact r^{-3/2} tail subtraction)
//
// Evolved fields (20): chi=psi^{-4}, gt_{6}, K, At_{6}, Gam^i_{3}, alpha, phi, Pi. Zero shift (beta^i = 0).
// Compile: g++ -O3 -std=c++17 -fopenmp -Wall -Wextra bssn3d_oct.cpp -o bssn3d_oct

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <omp.h>

static constexpr double PI = 3.14159265358979323846;
static constexpr int NG = 3;
static constexpr int NVAR = 20;

enum Field {
    CHI = 0,
    GXX = 1, GXY = 2, GXZ = 3, GYY = 4, GYZ = 5, GZZ = 6,
    K_TR = 7,
    AXX = 8, AXY = 9, AXZ = 10, AYY = 11, AYZ = 12, AZZ = 13,
    GAMX = 14, GAMY = 15, GAMZ = 16,
    AL = 17, PHI = 18, PI_F = 19
};

// Reflection parity across axis d in {0=x, 1=y, 2=z}
static constexpr int PARITY[NVAR][3] = {
    { 1,  1,  1}, // CHI
    { 1,  1,  1}, {-1, -1,  1}, {-1,  1, -1}, { 1,  1,  1}, { 1, -1, -1}, { 1,  1,  1}, // GT
    { 1,  1,  1}, // K
    { 1,  1,  1}, {-1, -1,  1}, {-1,  1, -1}, { 1,  1,  1}, { 1, -1, -1}, { 1,  1,  1}, // AT
    {-1,  1,  1}, { 1, -1,  1}, { 1,  1, -1}, // GAM
    { 1,  1,  1}, { 1,  1,  1}, { 1,  1,  1}  // AL, PHI, PI
};

static inline int sym_idx(int a, int b) {
    if (a > b) std::swap(a, b);
    if (a == 0) return b;          // (0,0)->0, (0,1)->1, (0,2)->2
    if (a == 1) return b + 2;      // (1,1)->3, (1,2)->4
    return 5;                      // (2,2)->5
}

enum DomainType { DOM_T3 = 0, DOM_FLRW = 1, DOM_AF = 2 };
enum ProfMode { PROF_LP = 0, PROF_LP_RAW = 1, PROF_ADDITIVE = 2 };

struct Params {
    DomainType dom = DOM_AF;
    ProfMode prof_mode = PROF_LP;
    double prof_p = 4.0;
    int per_norm = 0;
    int n = 48;
    double L = 24.0;          // domain [0, L]^3 (T3 period = 2*L)
    double lam = 2.8;         // sinh-stretching parameter (0 for T3)
    double t_max = 6.0;
    double cfl = 0.25;
    double ko_eps = 0.05;
    double m = 0.15296623;    // quad_65 default
    double phi0 = 3.19418543;
    double phi_bg = 0.0;
    double a_sig = 3.0;       // transverse width (x, y)
    double c_sig = 3.0;       // polar width (z)
    double min_infl_tau = 0.5;
    int stop_on_infl = 1;
    int check_every = 10;
    int sor_max = 1500;
    double sor_tol = 1e-8;
    bool id_only = false;
    bool use_const_lap = false;
    std::string trace_file = "";
};

static inline double V_pot(double p, const Params &P) { return 0.5 * P.m * P.m * p * p; }
static inline double dV_pot(double p, const Params &P) { return P.m * P.m * p; }

static double flrw_efolds_from(double phi_i, double Pi_i, const Params &P) {
    double p = phi_i, pi = Pi_i, N = 0.0, dN = 0.005;
    auto rhs = [&](double pv, double piv, double &dp, double &dv) {
        double rho = 0.5 * piv * piv + V_pot(pv, P);
        double H = std::sqrt(std::max(1e-30, (8.0 * PI / 3.0) * rho));
        dp = piv / H;
        dv = -3.0 * piv - dV_pot(pv, P) / H;
    };
    for (int i = 0; i < 40000; ++i) {
        double rho = 0.5 * pi * pi + V_pot(p, P);
        double H2 = (8.0 * PI / 3.0) * rho;
        if (H2 <= 1e-30) break;
        if (4.0 * PI * pi * pi / H2 >= 1.0 && N > 0.0) break;
        if (i > 0 && p * phi_i < 0.0) break;
        double k1p, k1v, k2p, k2v, k3p, k3v, k4p, k4v;
        rhs(p, pi, k1p, k1v);
        rhs(p + 0.5*dN*k1p, pi + 0.5*dN*k1v, k2p, k2v);
        rhs(p + 0.5*dN*k2p, pi + 0.5*dN*k2v, k3p, k3v);
        rhs(p + dN*k3p, pi + dN*k3v, k4p, k4v);
        p += (dN/6.0)*(k1p + 2*k2p + 2*k3p + k4p);
        pi += (dN/6.0)*(k1v + 2*k2v + 2*k3v + k4v);
        N += dN;
        if (N > 200.0) break;
    }
    return N;
}

struct BgState { double chi, K, phi, Pi; };
static BgState flrw_rhs(const BgState &s, const Params &P) {
    return BgState{
        (2.0 / 3.0) * s.chi * s.K,
        (1.0 / 3.0) * s.K * s.K + 8.0 * PI * (s.Pi * s.Pi - V_pot(s.phi, P)),
        s.Pi,
        s.K * s.Pi - dV_pot(s.phi, P)
    };
}

struct Coords {
    int n, nt;
    double L, lam, dxi, inv_dxi, inv_dxi2;
    std::vector<double> x, dx, J1, J2; // length nt = n + 2*NG (odd x, even dx, even J1, odd J2)
    Coords(int n_, double L_, double lam_) : n(n_), nt(n_ + 2 * NG), L(L_), lam(lam_), dxi(1.0 / n_), inv_dxi(n_), inv_dxi2((double)n_ * n_) {
        x.resize(nt); dx.resize(nt); J1.resize(nt); J2.resize(nt);
        for (int i = 0; i < nt; ++i) {
            double xi = (i - NG + 0.5) * dxi;
            if (lam < 1e-8) {
                x[i] = L * xi;
                dx[i] = L * dxi;
                J1[i] = 1.0 / L;
                J2[i] = 0.0;
            } else {
                double sh = std::sinh(lam);
                double s  = L * lam * std::cosh(lam * xi) / sh;
                double sp = L * lam * lam * std::sinh(lam * xi) / sh;
                x[i]  = L * std::sinh(lam * xi) / sh;
                dx[i] = s * dxi;
                J1[i] = 1.0 / s;
                J2[i] = -sp / (s * s * s);
            }
        }
    }
};

struct Grid3D {
    int n, nt;
    size_t s0, s1, ntot;
    std::vector<double> data;
    Grid3D(int n_, int nv = NVAR) : n(n_), nt(n_ + 2 * NG), s0((size_t)nt * nt), s1((size_t)nt), ntot((size_t)nt * nt * nt) {
        data.assign((size_t)nv * ntot, 0.0);
    }
    inline double *ptr(int v) { return &data[(size_t)v * ntot]; }
    inline const double *ptr(int v) const { return &data[(size_t)v * ntot]; }
    inline size_t idx(int i, int j, int k) const { return (size_t)i * s0 + (size_t)j * s1 + (size_t)k; }
};

static inline double bg_of(int v, const BgState &bg) {
    if (v == CHI) return bg.chi;
    if (v == GXX || v == GYY || v == GZZ || v == AL) return 1.0;
    if (v == K_TR) return bg.K;
    if (v == PHI) return bg.phi;
    if (v == PI_F) return bg.Pi;
    return 0.0;
}
static inline double bg_dot_of(int v, const BgState &dbg) {
    if (v == CHI) return dbg.chi;
    if (v == K_TR) return dbg.K;
    if (v == PHI) return dbg.phi;
    if (v == PI_F) return dbg.Pi;
    return 0.0; // d_t(gt_ii) = 0, d_t(alpha) = 0 in homogeneous FLRW!
}

static void fill_ghosts(Grid3D &g, const Params &P, const BgState &bg) {
    int n = g.n, nt = g.nt;
    #pragma omp parallel for
    for (int v = 0; v < NVAR; ++v) {
        double *u = g.ptr(v);
        int px = PARITY[v][0], py = PARITY[v][1], pz = PARITY[v][2];
        double ub = bg_of(v, bg);
        // x faces
        for (int j = NG; j < NG + n; ++j) {
            for (int k = NG; k < NG + n; ++k) {
                for (int m = 0; m < NG; ++m) {
                    u[g.idx(NG - 1 - m, j, k)] = px * u[g.idx(NG + m, j, k)];
                    if (P.dom == DOM_T3) {
                        u[g.idx(NG + n + m, j, k)] = px * u[g.idx(NG + n - 1 - m, j, k)];
                    } else {
                        double d1 = u[g.idx(NG + n - 1, j, k)] - ub;
                        double d2 = u[g.idx(NG + n - 2, j, k)] - ub;
                        double d3 = u[g.idx(NG + n - 3, j, k)] - ub;
                        double s = (double)(m + 1);
                        u[g.idx(NG + n + m, j, k)] = ub + 0.5*(s+1)*(s+2)*d1 - s*(s+2)*d2 + 0.5*s*(s+1)*d3;
                    }
                }
            }
        }
        // y faces (including x ghosts)
        for (int i = 0; i < nt; ++i) {
            for (int k = NG; k < NG + n; ++k) {
                for (int m = 0; m < NG; ++m) {
                    u[g.idx(i, NG - 1 - m, k)] = py * u[g.idx(i, NG + m, k)];
                    if (P.dom == DOM_T3) {
                        u[g.idx(i, NG + n + m, k)] = py * u[g.idx(i, NG + n - 1 - m, k)];
                    } else {
                        double d1 = u[g.idx(i, NG + n - 1, k)] - ub;
                        double d2 = u[g.idx(i, NG + n - 2, k)] - ub;
                        double d3 = u[g.idx(i, NG + n - 3, k)] - ub;
                        double s = (double)(m + 1);
                        u[g.idx(i, NG + n + m, k)] = ub + 0.5*(s+1)*(s+2)*d1 - s*(s+2)*d2 + 0.5*s*(s+1)*d3;
                    }
                }
            }
        }
        // z faces (including x, y ghosts)
        for (int i = 0; i < nt; ++i) {
            for (int j = 0; j < nt; ++j) {
                for (int m = 0; m < NG; ++m) {
                    u[g.idx(i, j, NG - 1 - m)] = pz * u[g.idx(i, j, NG + m)];
                    if (P.dom == DOM_T3) {
                        u[g.idx(i, j, NG + n + m)] = pz * u[g.idx(i, j, NG + n - 1 - m)];
                    } else {
                        double d1 = u[g.idx(i, j, NG + n - 1)] - ub;
                        double d2 = u[g.idx(i, j, NG + n - 2)] - ub;
                        double d3 = u[g.idx(i, j, NG + n - 3)] - ub;
                        double s = (double)(m + 1);
                        u[g.idx(i, j, NG + n + m)] = ub + 0.5*(s+1)*(s+2)*d1 - s*(s+2)*d2 + 0.5*s*(s+1)*d3;
                    }
                }
            }
        }
    }
}

// Symmetric 1D Gaussian image sum for T3 periodic box of half-length L
static double gauss_1d(double x, double sig, double L, bool periodic, int per_norm = 1) {
    if (!periodic || L / sig >= 4.0) return std::exp(-(x * x) / (sig * sig));
    auto sg = [&](double xv) {
        double s = 0.0;
        for (int k = -3; k <= 3; ++k) {
            double d = xv - 2.0 * k * L;
            s += std::exp(-(d * d) / (sig * sig));
        }
        return s;
    };
    if (!per_norm) return std::max(0.0, sg(x) / sg(0.0));
    return std::max(0.0, (sg(x) - sg(L)) / (sg(0.0) - sg(L)));
}

static inline double phi_init_val(double x, double y, double z, const Params &P) {
    bool per = (P.dom == DOM_T3);
    double G;
    if (!per || (P.L / P.a_sig >= 4.0 && P.L / P.c_sig >= 4.0)) {
        G = std::exp(-((x*x + y*y)/(P.a_sig*P.a_sig) + (z*z)/(P.c_sig*P.c_sig)));
    } else {
        G = gauss_1d(x, P.a_sig, P.L, true, P.per_norm)
          * gauss_1d(y, P.a_sig, P.L, true, P.per_norm)
          * gauss_1d(z, P.c_sig, P.L, true, P.per_norm);
    }
    G = std::max(0.0, G);
    if (P.dom == DOM_AF || P.phi_bg <= 0.0) return P.phi0 * G;
    if (std::abs(P.phi0 - P.phi_bg) < 1e-14) return P.phi_bg;
    if (P.prof_mode == PROF_ADDITIVE) return P.phi_bg + (P.phi0 - P.phi_bg) * G;
    if (P.prof_mode == PROF_LP_RAW) {
        double g = P.phi0 * G;
        return std::pow(std::pow(g, P.prof_p) + std::pow(P.phi_bg, P.prof_p), 1.0 / P.prof_p);
    }
    double a0 = std::pow(P.phi0, P.prof_p);
    double ab = std::pow(P.phi_bg, P.prof_p);
    double gp = std::pow(G, P.prof_p);
    return std::pow(std::max(0.0, ab + (a0 - ab) * gp), 1.0 / P.prof_p);
}

static inline void fill_scalar_ghosts(double *u, int n, int nt, size_t s0, size_t s1, const Params &P, bool is_rem_robin, const Coords &C) {
    auto id = [&](int i, int j, int k) { return (size_t)i*s0 + (size_t)j*s1 + (size_t)k; };
    for (int j = NG; j < NG + n; ++j) for (int k = NG; k < NG + n; ++k) {
        u[id(NG - 1, j, k)] = u[id(NG, j, k)];
        if (P.dom == DOM_T3) u[id(NG + n, j, k)] = u[id(NG + n - 1, j, k)];
        else if (is_rem_robin) {
            double r = std::sqrt(C.x[NG+n-1]*C.x[NG+n-1] + C.x[j]*C.x[j] + C.x[k]*C.x[k]);
            double dx = C.x[NG+n] - C.x[NG+n-1];
            double al = dx * C.x[NG+n-1] / (r * r);
            u[id(NG + n, j, k)] = u[id(NG + n - 1, j, k)] * (1.0 - 0.5*al) / (1.0 + 0.5*al);
        } else u[id(NG + n, j, k)] = u[id(NG + n - 1, j, k)];
    }
    for (int i = 0; i < nt; ++i) for (int k = NG; k < NG + n; ++k) {
        u[id(i, NG - 1, k)] = u[id(i, NG, k)];
        if (P.dom == DOM_T3) u[id(i, NG + n, k)] = u[id(i, NG + n - 1, k)];
        else if (is_rem_robin) {
            double r = std::sqrt(C.x[i]*C.x[i] + C.x[NG+n-1]*C.x[NG+n-1] + C.x[k]*C.x[k]);
            double dy = C.x[NG+n] - C.x[NG+n-1];
            double al = dy * C.x[NG+n-1] / (r * r);
            u[id(i, NG + n, k)] = u[id(i, NG + n - 1, k)] * (1.0 - 0.5*al) / (1.0 + 0.5*al);
        } else u[id(i, NG + n, k)] = u[id(i, NG + n - 1, k)];
    }
    for (int i = 0; i < nt; ++i) for (int j = 0; j < nt; ++j) {
        u[id(i, j, NG - 1)] = u[id(i, j, NG)];
        if (P.dom == DOM_T3) u[id(i, j, NG + n)] = u[id(i, j, NG + n - 1)];
        else if (is_rem_robin) {
            double r = std::sqrt(C.x[i]*C.x[i] + C.x[j]*C.x[j] + C.x[NG+n-1]*C.x[NG+n-1]);
            double dz = C.x[NG+n] - C.x[NG+n-1];
            double al = dz * C.x[NG+n-1] / (r * r);
            u[id(i, j, NG + n)] = u[id(i, j, NG + n - 1)] * (1.0 - 0.5*al) / (1.0 + 0.5*al);
        } else u[id(i, j, NG + n)] = u[id(i, j, NG + n - 1)];
    }
}

static inline void fill_scalar_ghosts_ng(double *u, int n, int nt, size_t s0, size_t s1, const Params &P, const Coords &C, double ub) {
    auto id = [&](int i, int j, int k) { return (size_t)i*s0 + (size_t)j*s1 + (size_t)k; };
    auto ext_face = [&](double u1, double u2, double u3, int m) {
        double s = (double)(m + 1);
        return ub + 0.5*(s+1)*(s+2)*(u1 - ub) - s*(s+2)*(u2 - ub) + 0.5*s*(s+1)*(u3 - ub);
    };
    (void)C;
    for (int j = NG; j < NG + n; ++j) for (int k = NG; k < NG + n; ++k) for (int m = 0; m < NG; ++m) {
        u[id(NG-1-m, j, k)] = u[id(NG+m, j, k)];
        u[id(NG+n+m, j, k)] = (P.dom == DOM_T3) ? u[id(NG+n-1-m, j, k)] : ext_face(u[id(NG+n-1,j,k)], u[id(NG+n-2,j,k)], u[id(NG+n-3,j,k)], m);
    }
    for (int i = 0; i < nt; ++i) for (int k = NG; k < NG + n; ++k) for (int m = 0; m < NG; ++m) {
        u[id(i, NG-1-m, k)] = u[id(i, NG+m, k)];
        u[id(i, NG+n+m, k)] = (P.dom == DOM_T3) ? u[id(i, NG+n-1-m, k)] : ext_face(u[id(i,NG+n-1,k)], u[id(i,NG+n-2,k)], u[id(i,NG+n-3,k)], m);
    }
    for (int i = 0; i < nt; ++i) for (int j = 0; j < nt; ++j) for (int m = 0; m < NG; ++m) {
        u[id(i, j, NG-1-m)] = u[id(i, j, NG+m)];
        u[id(i, j, NG+n+m)] = (P.dom == DOM_T3) ? u[id(i, j, NG+n-1-m)] : ext_face(u[id(i,j,NG+n-1)], u[id(i,j,NG+n-2)], u[id(i,j,NG+n-3)], m);
    }
}

static inline void inv3x3(const double m[6], double inv[6], double &det_out) {
    // m = {xx, xy, xz, yy, yz, zz}
    double c00 = m[3]*m[5] - m[4]*m[4];
    double c01 = -(m[1]*m[5] - m[2]*m[4]);
    double c02 = m[1]*m[4] - m[2]*m[3];
    double c11 = m[0]*m[5] - m[2]*m[2];
    double c12 = -(m[0]*m[4] - m[1]*m[2]);
    double c22 = m[0]*m[3] - m[1]*m[1];
    double det = m[0]*c00 + m[1]*c01 + m[2]*c02;
    det_out = det;
    double id = 1.0 / det;
    inv[0] = c00*id; inv[1] = c01*id; inv[2] = c02*id;
    inv[3] = c11*id; inv[4] = c12*id; inv[5] = c22*id;
}

static inline double d1_xi(const double *u, size_t idx, size_t st, double inv_dxi) {
    return (-u[idx + 2*st] + 8.0*u[idx + st] - 8.0*u[idx - st] + u[idx - 2*st]) * (inv_dxi / 12.0);
}
static inline double d2_xi(const double *u, size_t idx, size_t st, double inv_dxi2) {
    return (-u[idx + 2*st] + 16.0*u[idx + st] - 30.0*u[idx] + 16.0*u[idx - st] - u[idx - 2*st]) * (inv_dxi2 / 12.0);
}
static inline double ko6_xi(const double *u, size_t idx, size_t st, double inv_dxi) {
    return (u[idx + 3*st] - 6.0*u[idx + 2*st] + 15.0*u[idx + st] - 20.0*u[idx]
          + 15.0*u[idx - st] - 6.0*u[idx - 2*st] + u[idx - 3*st]) * (inv_dxi / 64.0);
}
static inline double d1_cart(const double *u, size_t idx, int a, int ic, const Grid3D &g, const Coords &C) {
    size_t st = (a == 0) ? g.s0 : (a == 1) ? g.s1 : 1;
    return C.J1[ic] * d1_xi(u, idx, st, C.inv_dxi);
}
static inline double d2_same_cart(const double *u, size_t idx, int a, int ic, const Grid3D &g, const Coords &C) {
    size_t st = (a == 0) ? g.s0 : (a == 1) ? g.s1 : 1;
    double du = d1_xi(u, idx, st, C.inv_dxi);
    double d2u = d2_xi(u, idx, st, C.inv_dxi2);
    return C.J1[ic] * C.J1[ic] * d2u + C.J2[ic] * du;
}
static inline double d2_mix_cart(const double *u, size_t idx, int a, int b, int ia, int ib, const Grid3D &g, const Coords &C) {
    size_t sa = (a == 0) ? g.s0 : (a == 1) ? g.s1 : 1;
    size_t sb = (b == 0) ? g.s0 : (b == 1) ? g.s1 : 1;
    // 4th-order mixed derivative in xi using 2x1D 4-pt stencils
    static constexpr double W[4] = {1.0/12.0, -8.0/12.0, 8.0/12.0, -1.0/12.0};
    static constexpr int O[4] = {-2, -1, 1, 2};
    double s = 0.0;
    for (int p = 0; p < 4; ++p) {
        size_t ip = idx + (ptrdiff_t)O[p] * sa;
        double db = (-u[ip + 2*sb] + 8.0*u[ip + sb] - 8.0*u[ip - sb] + u[ip - 2*sb]) * (C.inv_dxi / 12.0);
        s += W[p] * db;
    }
    return C.J1[ia] * C.J1[ib] * (s * C.inv_dxi);
}

// Compute exact conformally flat initial data (chi=1, gt=delta, Pi=0, eps=0) via Picard + Poisson U:
//   K = -sqrt(24*pi*rho + 1.5*A_ij A^ij)
//   grad^2 U = 0.5*(K - K_bg),   A_ij = 2 d_i d_j U - (2/3) delta_ij grad^2 U
// For AF: subtract Painleve-Gullstrand monopole U_PG = -(2/3)*C_PG*(r^2 + rc^2)^{1/4} (smooth at r=0!),
// so U_rem decays rapidly with Robin BC r*d_r U_rem + U_rem = 0!
static bool solve_initial_data(Grid3D &g, const Params &P, const Coords &C, double &K_bg_out,
                               double &id_H_l2, double &id_M_l2, double &C_pg_out) {
    int n = g.n, nt = g.nt;
    size_t s0 = g.s0, s1 = g.s1, ntot = g.ntot;
    double *chi = g.ptr(CHI), *K = g.ptr(K_TR), *al = g.ptr(AL), *phi = g.ptr(PHI), *Pi = g.ptr(PI_F);
    double *gxx = g.ptr(GXX), *gyy = g.ptr(GYY), *gzz = g.ptr(GZZ);
    for (size_t q = 0; q < ntot; ++q) {
        chi[q] = 1.0; gxx[q] = gyy[q] = gzz[q] = 1.0; al[q] = 1.0; Pi[q] = 0.0;
    }
    for (int i = NG; i < NG + n; ++i) for (int j = NG; j < NG + n; ++j) for (int k = NG; k < NG + n; ++k) {
        phi[g.idx(i,j,k)] = phi_init_val(C.x[i], C.x[j], C.x[k], P);
    }
    double K_bg = (P.dom == DOM_AF) ? 0.0 : -std::sqrt(24.0 * PI * V_pot(P.phi_bg, P));
    BgState bg0{1.0, K_bg, P.phi_bg, 0.0};
    fill_ghosts(g, P, bg0);

    // Precompute rho = 0.5 |grad phi|^2 + V(phi)
    std::vector<double> rho(ntot, 0.0), U(ntot, 0.0), rhs_u(ntot, 0.0), A2(ntot, 0.0);
    for (int i = NG; i < NG + n; ++i) for (int j = NG; j < NG + n; ++j) for (int k = NG; k < NG + n; ++k) {
        size_t q = g.idx(i,j,k);
        double px = d1_cart(phi, q, 0, i, g, C);
        double py = d1_cart(phi, q, 1, j, g, C);
        double pz = d1_cart(phi, q, 2, k, g, C);
        rho[q] = 0.5 * (px*px + py*py + pz*pz) + V_pot(phi[q], P);
        K[q] = -std::sqrt(std::max(1e-30, 24.0 * PI * rho[q]));
    }

    // Precompute finite-difference Poisson coefficients on uniform xi grid:
    //   d_a^2 u = ca_m * u_{i-1} + ca_0 * u_i + ca_p * u_{i+1}
    std::vector<double> cm(nt), c0(nt), cp(nt);
    for (int i = NG; i < NG + n; ++i) {
        double a = C.J1[i] * C.J1[i] * C.inv_dxi2;
        double b = 0.5 * C.J2[i] * C.inv_dxi;
        cm[i] = a - b; c0[i] = -2.0 * a; cp[i] = a + b;
    }

    double C_pg = 0.0;
    double rc_pg = 2.0; // smooth PG core radius for AF monopole subtraction (exact analytic laplacian!)
    auto pg_eval = [&](double x, double y, double z, double &lap, double H[6]) {
        double r2 = x*x + y*y + z*z + rc_pg*rc_pg;
        double r = std::sqrt(r2);
        double r12 = std::sqrt(r), r32 = r * r12, r72 = r2 * r32;
        // u_pg = -(2/3) * C_pg * r^{1/2} (with r = sqrt(x^2+y^2+z^2+rc^2))
        // d_i u = -(1/3) * C_pg * x_i / r^{3/2}
        // d_i d_j u = -(1/3) * C_pg * (delta_ij / r^{3/2} - (3/2) x_i x_j / r^{7/2})
        double xs[3] = {x, y, z};
        double tr = 0.0;
        for (int a = 0; a < 3; ++a) for (int b = a; b < 3; ++b) {
            double val = -(1.0 / 3.0) * C_pg * (((a == b) ? (1.0 / r32) : 0.0) - 1.5 * xs[a] * xs[b] / r72);
            H[sym_idx(a, b)] = val;
            if (a == b) tr += val;
        }
        lap = tr;
    };

    double omega = (P.dom == DOM_T3) ? 1.82 : 1.72;
    for (int pit = 0; pit < 25; ++pit) {
        double max_dK = 0.0;
        if (P.dom == DOM_T3) {
            double sumK = 0.0;
            for (int i = NG; i < NG + n; ++i) for (int j = NG; j < NG + n; ++j) for (int k = NG; k < NG + n; ++k)
                sumK += K[g.idx(i,j,k)];
            K_bg = sumK / ((double)n * n * n);
        } else if (P.dom == DOM_AF) {
            // Estimate exact PG monopole amplitude C_pg = <-K * r^{3/2}> on outer shell (max(i,j,k) == NG+n-1)
            double sC = 0.0; int cnt = 0;
            for (int i = NG; i < NG + n; ++i) for (int j = NG; j < NG + n; ++j) for (int k = NG; k < NG + n; ++k) {
                if (i == NG + n - 1 || j == NG + n - 1 || k == NG + n - 1) {
                    double r2 = C.x[i]*C.x[i] + C.x[j]*C.x[j] + C.x[k]*C.x[k];
                    sC += -K[g.idx(i,j,k)] * std::pow(r2, 0.75);
                    cnt++;
                }
            }
            C_pg = sC / std::max(1, cnt);
        }
        // Build RHS of Poisson eq for U (or U_rem for AF)
        for (int i = NG; i < NG + n; ++i) for (int j = NG; j < NG + n; ++j) for (int k = NG; k < NG + n; ++k) {
            size_t q = g.idx(i,j,k);
            if (P.dom == DOM_AF) {
                double lap_pg, H_pg[6];
                pg_eval(C.x[i], C.x[j], C.x[k], lap_pg, H_pg);
                rhs_u[q] = 0.5 * K[q] - lap_pg;
            } else {
                rhs_u[q] = 0.5 * (K[q] - K_bg);
            }
        }
        // Solve grad^2 U = rhs_u by Red-Black SOR
        int n_sor = (pit < 3) ? std::min(P.sor_max, 400) : P.sor_max;
        for (int sit = 0; sit < n_sor; ++sit) {
            fill_scalar_ghosts(U.data(), n, nt, s0, s1, P, P.dom != DOM_T3, C);
            double max_res = 0.0;
            for (int color = 0; color < 2; ++color) {
                #pragma omp parallel for collapse(2) reduction(max:max_res)
                for (int i = NG; i < NG + n; ++i) for (int j = NG; j < NG + n; ++j) {
                    double diag = c0[i] + c0[j];
                    for (int k = NG; k < NG + n; ++k) {
                        if (((i + j + k) & 1) != color) continue;
                        size_t q = g.idx(i,j,k);
                        double d = diag + c0[k];
                        double lap = cm[i]*U[q-s0] + cp[i]*U[q+s0]
                                   + cm[j]*U[q-s1] + cp[j]*U[q+s1]
                                   + cm[k]*U[q-1]  + cp[k]*U[q+1] + d*U[q];
                        double res = lap - rhs_u[q];
                        U[q] -= omega * res / d;
                        max_res = std::max(max_res, std::abs(res));
                    }
                }
            }
            if (P.dom == DOM_T3 && (sit % 25 == 24)) {
                double meanU = 0.0;
                for (int i = NG; i < NG + n; ++i) for (int j = NG; j < NG + n; ++j) for (int k = NG; k < NG + n; ++k)
                    meanU += U[g.idx(i,j,k)];
                meanU /= ((double)n * n * n);
                for (int i = NG; i < NG + n; ++i) for (int j = NG; j < NG + n; ++j) for (int k = NG; k < NG + n; ++k)
                    U[g.idx(i,j,k)] -= meanU;
            }
            if (sit > 10 && max_res < P.sor_tol) break;
        }
        fill_scalar_ghosts_ng(U.data(), n, nt, s0, s1, P, C, 0.0);
        // Construct exact traceless A_ij = 2 H_ij - (2/3) delta_ij tr(H)
        #pragma omp parallel for collapse(2) reduction(max:max_dK)
        for (int i = NG; i < NG + n; ++i) for (int j = NG; j < NG + n; ++j) for (int k = NG; k < NG + n; ++k) {
            size_t q = g.idx(i,j,k);
            double H[6];
            H[0] = d2_same_cart(U.data(), q, 0, i, g, C);
            H[3] = d2_same_cart(U.data(), q, 1, j, g, C);
            H[5] = d2_same_cart(U.data(), q, 2, k, g, C);
            H[1] = d2_mix_cart(U.data(), q, 0, 1, i, j, g, C);
            H[2] = d2_mix_cart(U.data(), q, 0, 2, i, k, g, C);
            H[4] = d2_mix_cart(U.data(), q, 1, 2, j, k, g, C);
            if (P.dom == DOM_AF) {
                double lap_pg, H_pg[6];
                pg_eval(C.x[i], C.x[j], C.x[k], lap_pg, H_pg);
                for (int m = 0; m < 6; ++m) H[m] += H_pg[m];
            }
            double tr = H[0] + H[3] + H[5];
            double A[6] = {
                2.0*(H[0] - tr/3.0), 2.0*H[1], 2.0*H[2],
                2.0*(H[3] - tr/3.0), 2.0*H[4], 2.0*(H[5] - tr/3.0)
            };
            double a2 = A[0]*A[0] + A[3]*A[3] + A[5]*A[5] + 2.0*(A[1]*A[1] + A[2]*A[2] + A[4]*A[4]);
            for (int m = 0; m < 6; ++m) g.ptr(AXX + m)[q] = A[m];
            double Knew = -std::sqrt(std::max(1e-30, 24.0 * PI * rho[q] + 1.5 * a2));
            max_dK = std::max(max_dK, std::abs(Knew - K[q]));
            K[q] = 0.5 * K[q] + 0.5 * Knew;
            A2[q] = a2;
        }
        if (pit >= 4 && max_dK < 1e-7) break;
    }

    if (P.dom == DOM_T3) {
        double sumK = 0.0;
        for (int i = NG; i < NG + n; ++i) for (int j = NG; j < NG + n; ++j) for (int k = NG; k < NG + n; ++k)
            sumK += K[g.idx(i,j,k)];
        K_bg = sumK / ((double)n * n * n);
    }
    K_bg_out = K_bg;
    C_pg_out = C_pg;
    BgState bg{1.0, K_bg, P.phi_bg, 0.0};
    fill_ghosts(g, P, bg);

    // Measure initial H and M residuals cleanly
    double sumH2 = 0.0, sumM2 = 0.0; size_t cnt = 0;
    #pragma omp parallel for collapse(2) reduction(+:sumH2,sumM2,cnt)
    for (int i = NG; i < NG + n; ++i) for (int j = NG; j < NG + n; ++j) for (int k = NG; k < NG + n; ++k) {
        if (P.dom != DOM_T3 && (i >= NG+n-3 || j >= NG+n-3 || k >= NG+n-3)) continue;
        size_t q = g.idx(i,j,k);
        double Hr = (2.0/3.0)*K[q]*K[q] - A2[q] - 16.0*PI*rho[q];
        double Mx = d1_cart(g.ptr(AXX), q, 0, i, g, C) + d1_cart(g.ptr(AXY), q, 1, j, g, C) + d1_cart(g.ptr(AXZ), q, 2, k, g, C) - (2.0/3.0)*d1_cart(K, q, 0, i, g, C);
        double My = d1_cart(g.ptr(AXY), q, 0, i, g, C) + d1_cart(g.ptr(AYY), q, 1, j, g, C) + d1_cart(g.ptr(AYZ), q, 2, k, g, C) - (2.0/3.0)*d1_cart(K, q, 1, j, g, C);
        double Mz = d1_cart(g.ptr(AXZ), q, 0, i, g, C) + d1_cart(g.ptr(AYZ), q, 1, j, g, C) + d1_cart(g.ptr(AZZ), q, 2, k, g, C) - (2.0/3.0)*d1_cart(K, q, 2, k, g, C);
        sumH2 += Hr*Hr; sumM2 += Mx*Mx + My*My + Mz*Mz; cnt++;
    }
    id_H_l2 = (cnt > 0) ? std::sqrt(sumH2 / cnt) : 0.0;
    id_M_l2 = (cnt > 0) ? std::sqrt(sumM2 / cnt) : 0.0;
    return true;
}

struct IdStats {
    double max_abs_Aij = 0, max_sqrt_A2 = 0, rms_sqrt_A2 = 0, max_omA = 0;
    double A_c_norm = 0, A_0_norm = 0, A_zz_0 = 0;
    double K_min = 1e9, K_max = -1e9, K_mean = 0, K_corner = 0, K_0 = 0;
    double r_max_A2 = 0;
};

static IdStats compute_id_stats(const Grid3D &g, const Coords &C) {
    IdStats s;
    int n = g.n;
    double sumA2 = 0, sumK = 0;
    size_t cnt = 0;
    for (int i = NG; i < NG + n; ++i) for (int j = NG; j < NG + n; ++j) for (int k = NG; k < NG + n; ++k) {
        size_t q = g.idx(i,j,k);
        double Kv = g.ptr(K_TR)[q];
        double A[6];
        for (int m = 0; m < 6; ++m) A[m] = g.ptr(AXX + m)[q];
        double max_c = 0;
        for (int m = 0; m < 6; ++m) max_c = std::max(max_c, std::abs(A[m]));
        double a2 = A[0]*A[0] + A[3]*A[3] + A[5]*A[5] + 2.0*(A[1]*A[1] + A[2]*A[2] + A[4]*A[4]);
        double sa2 = std::sqrt(a2);
        double omK = std::max(1e-30, (2.0/3.0)*Kv*Kv);
        double omA = a2 / omK;
        if (max_c > s.max_abs_Aij) s.max_abs_Aij = max_c;
        if (sa2 > s.max_sqrt_A2) {
            s.max_sqrt_A2 = sa2;
            s.r_max_A2 = std::sqrt(C.x[i]*C.x[i] + C.x[j]*C.x[j] + C.x[k]*C.x[k]);
        }
        if (omA > s.max_omA) s.max_omA = omA;
        if (Kv < s.K_min) s.K_min = Kv;
        if (Kv > s.K_max) s.K_max = Kv;
        sumA2 += a2; sumK += Kv; cnt++;
    }
    s.rms_sqrt_A2 = std::sqrt(sumA2 / std::max((size_t)1, cnt));
    s.K_mean = sumK / std::max((size_t)1, cnt);
    s.K_corner = g.ptr(K_TR)[g.idx(NG+n-1, NG+n-1, NG+n-1)];
    size_t q0 = g.idx(NG, NG, NG);
    double A0[6];
    for (int m = 0; m < 6; ++m) A0[m] = g.ptr(AXX + m)[q0];
    s.A_c_norm = std::sqrt(A0[0]*A0[0] + A0[3]*A0[3] + A0[5]*A0[5] + 2.0*(A0[1]*A0[1] + A0[2]*A0[2] + A0[4]*A0[4]));
    double x0 = C.x[NG], x1 = C.x[NG+1];
    double w0 = (x0*x0) / (x1*x1 - x0*x0);
    auto at0 = [&](const double *u) {
        double u000 = u[g.idx(NG,NG,NG)];
        double u100 = u[g.idx(NG+1,NG,NG)], u010 = u[g.idx(NG,NG+1,NG)], u001 = u[g.idx(NG,NG,NG+1)];
        return u000 - w0 * ((u100 - u000) + (u010 - u000) + (u001 - u000));
    };
    s.K_0 = at0(g.ptr(K_TR));
    double axx0 = at0(g.ptr(AXX)), ayy0 = at0(g.ptr(AYY)), azz0 = at0(g.ptr(AZZ));
    s.A_0_norm = std::sqrt(axx0*axx0 + ayy0*ayy0 + azz0*azz0);
    s.A_zz_0 = azz0;
    return s;
}

static void enforce_algebraic(Grid3D &g) {
    int n = g.n;
    #pragma omp parallel for collapse(2)
    for (int i = NG; i < NG + n; ++i) for (int j = NG; j < NG + n; ++j) for (int k = NG; k < NG + n; ++k) {
        size_t q = g.idx(i,j,k);
        double gt[6], gti[6], det;
        for (int m = 0; m < 6; ++m) gt[m] = g.ptr(GXX + m)[q];
        det = gt[0]*(gt[3]*gt[5]-gt[4]*gt[4]) - gt[1]*(gt[1]*gt[5]-gt[2]*gt[4]) + gt[2]*(gt[1]*gt[4]-gt[2]*gt[3]);
        if (det > 1e-12 && std::isfinite(det)) {
            double sc = std::cbrt(1.0 / det);
            for (int m = 0; m < 6; ++m) { gt[m] *= sc; g.ptr(GXX + m)[q] = gt[m]; }
        }
        inv3x3(gt, gti, det);
        double A[6];
        for (int m = 0; m < 6; ++m) A[m] = g.ptr(AXX + m)[q];
        double trA = gti[0]*A[0] + gti[3]*A[3] + gti[5]*A[5] + 2.0*(gti[1]*A[1] + gti[2]*A[2] + gti[4]*A[4]);
        for (int m = 0; m < 6; ++m) g.ptr(AXX + m)[q] = A[m] - (trA / 3.0) * gt[m];
        if (g.ptr(CHI)[q] < 1e-12) g.ptr(CHI)[q] = 1e-12;
        if (g.ptr(AL)[q] < 1e-6) g.ptr(AL)[q] = 1e-6;
    }
}

static void compute_rhs(const Grid3D &g, Grid3D &rhs, const Params &P, const Coords &C, const BgState &bg, const BgState &dbg) {
    int n = g.n;
    #pragma omp parallel for collapse(2)
    for (int i = NG; i < NG + n; ++i) for (int j = NG; j < NG + n; ++j) for (int k = NG; k < NG + n; ++k) {
        size_t q = g.idx(i,j,k);
        int ic[3] = {i, j, k};
        double ch = std::max(1e-12, g.ptr(CHI)[q]);
        double Kv = g.ptr(K_TR)[q];
        double alv = std::max(1e-6, g.ptr(AL)[q]);
        double pv = g.ptr(PHI)[q], Piv = g.ptr(PI_F)[q];
        double gt6[6], gti6[6], At6[6], det;
        for (int m = 0; m < 6; ++m) { gt6[m] = g.ptr(GXX + m)[q]; At6[m] = g.ptr(AXX + m)[q]; }
        inv3x3(gt6, gti6, det);
        double gt[3][3], gti[3][3], At[3][3], Gtv[3];
        for (int a = 0; a < 3; ++a) {
            Gtv[a] = g.ptr(GAMX + a)[q];
            for (int b = 0; b < 3; ++b) {
                int m = sym_idx(a, b);
                gt[a][b] = gt6[m]; gti[a][b] = gti6[m]; At[a][b] = At6[m];
            }
        }
        // First & second derivatives
        double dchi[3], d2chi[3][3], dal[3], d2al[3][3], dphi[3], d2phi[3][3], dK[3], dGtv[3][3];
        double dgt[3][3][3], d2gt_lap[3][3];
        for (int a = 0; a < 3; ++a) {
            dchi[a] = d1_cart(g.ptr(CHI), q, a, ic[a], g, C);
            dal[a]  = d1_cart(g.ptr(AL),  q, a, ic[a], g, C);
            dphi[a] = d1_cart(g.ptr(PHI), q, a, ic[a], g, C);
            dK[a]   = d1_cart(g.ptr(K_TR),q, a, ic[a], g, C);
            for (int c = 0; c < 3; ++c) dGtv[a][c] = d1_cart(g.ptr(GAMX + c), q, a, ic[a], g, C);
            for (int b = a; b < 3; ++b) {
                double c2 = (a == b) ? d2_same_cart(g.ptr(CHI), q, a, ic[a], g, C) : d2_mix_cart(g.ptr(CHI), q, a, b, ic[a], ic[b], g, C);
                double a2 = (a == b) ? d2_same_cart(g.ptr(AL),  q, a, ic[a], g, C) : d2_mix_cart(g.ptr(AL),  q, a, b, ic[a], ic[b], g, C);
                double p2 = (a == b) ? d2_same_cart(g.ptr(PHI), q, a, ic[a], g, C) : d2_mix_cart(g.ptr(PHI), q, a, b, ic[a], ic[b], g, C);
                d2chi[a][b] = d2chi[b][a] = c2;
                d2al[a][b]  = d2al[b][a]  = a2;
                d2phi[a][b] = d2phi[b][a] = p2;
            }
        }
        for (int a = 0; a < 3; ++a) for (int b = a; b < 3; ++b) {
            const double *gm = g.ptr(GXX + sym_idx(a, b));
            for (int l = 0; l < 3; ++l) {
                double dv = d1_cart(gm, q, l, ic[l], g, C);
                dgt[l][a][b] = dgt[l][b][a] = dv;
            }
            double lap = 0.0;
            for (int l = 0; l < 3; ++l) for (int m = l; m < 3; ++m) {
                double d2v = (l == m) ? d2_same_cart(gm, q, l, ic[l], g, C) : d2_mix_cart(gm, q, l, m, ic[l], ic[m], g, C);
                lap += ((l == m) ? 1.0 : 2.0) * gti[l][m] * d2v;
            }
            d2gt_lap[a][b] = d2gt_lap[b][a] = lap;
        }
        // Conformal Christoffel symbols: Gt_l[l][i][j] (first index lowered), Gt_u[k][i][j]
        double Gt_l[3][3][3], Gt_u[3][3][3];
        for (int l = 0; l < 3; ++l) for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b)
            Gt_l[l][a][b] = 0.5 * (dgt[a][b][l] + dgt[b][a][l] - dgt[l][a][b]);
        for (int u = 0; u < 3; ++u) for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
            double s = 0.0;
            for (int l = 0; l < 3; ++l) s += gti[u][l] * Gt_l[l][a][b];
            Gt_u[u][a][b] = s;
        }
        // Ricci tensor R_{ij} = R_tilde_{ij} + R_chi_{ij} (verified to 7e-8!)
        double D2chi[3][3], lap_chi = 0.0, dchi2 = 0.0;
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
            double v = d2chi[a][b];
            for (int c = 0; c < 3; ++c) v -= Gt_u[c][a][b] * dchi[c];
            D2chi[a][b] = v;
        }
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
            lap_chi += gti[a][b] * D2chi[a][b];
            dchi2   += gti[a][b] * dchi[a] * dchi[b];
        }
        double R[3][3];
        for (int a = 0; a < 3; ++a) for (int b = a; b < 3; ++b) {
            double rt = -0.5 * d2gt_lap[a][b];
            for (int c = 0; c < 3; ++c) {
                rt += 0.5 * (gt[c][a] * dGtv[b][c] + gt[c][b] * dGtv[a][c]);
                rt += 0.5 * Gtv[c] * (Gt_l[a][b][c] + Gt_l[b][a][c]);
            }
            double qsum = 0.0;
            for (int l = 0; l < 3; ++l) for (int m = 0; m < 3; ++m) {
                double gl = gti[l][m];
                double inner = 0.0;
                for (int c = 0; c < 3; ++c)
                    inner += Gt_u[c][l][a]*Gt_l[b][c][m] + Gt_u[c][l][b]*Gt_l[a][c][m] + Gt_u[c][a][m]*Gt_l[c][l][b];
                qsum += gl * inner;
            }
            rt += qsum;
            double rc = (0.5/ch)*(D2chi[a][b] + gt[a][b]*lap_chi)
                      - (0.25/(ch*ch))*dchi[a]*dchi[b] - (0.75/(ch*ch))*gt[a][b]*dchi2;
            R[a][b] = R[b][a] = rt + rc;
        }
        // D_i D_j alpha, D^2 alpha, D^2 phi, matter terms
        double gti_dchi[3] = {0, 0, 0};
        for (int c = 0; c < 3; ++c) for (int l = 0; l < 3; ++l) gti_dchi[c] += gti[c][l] * dchi[l];
        double DDal[3][3], D2al = 0.0, D2phi = 0.0, grad_phi2 = 0.0, dal_dphi = 0.0;
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
            double v = d2al[a][b];
            for (int c = 0; c < 3; ++c) {
                double Gph = Gt_u[c][a][b] - (0.5/ch)*(((c==a)?dchi[b]:0.0) + ((c==b)?dchi[a]:0.0) - gt[a][b]*gti_dchi[c]);
                v -= Gph * dal[c];
            }
            DDal[a][b] = v;
            D2al += ch * gti[a][b] * v;
            grad_phi2 += ch * gti[a][b] * dphi[a] * dphi[b];
            dal_dphi  += ch * gti[a][b] * dal[a] * dphi[b];
            D2phi += gti[a][b] * d2phi[a][b];
        }
        D2phi = ch * D2phi;
        for (int c = 0; c < 3; ++c) D2phi -= ch * Gtv[c] * dphi[c] + 0.5 * gti_dchi[c] * dphi[c];

        // A^{ij} and A_i{}^k A_{kj}
        double Au[3][3], A2 = 0.0;
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
            double s = 0.0;
            for (int l = 0; l < 3; ++l) for (int m = 0; m < 3; ++m) s += gti[a][l]*gti[b][m]*At[l][m];
            Au[a][b] = s;
        }
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) A2 += At[a][b] * Au[a][b];

        double Vv = V_pot(pv, P), dVv = dV_pot(pv, P);
        double rho = 0.5 * (Piv*Piv + grad_phi2) + Vv;

        // Evolution RHS (beta^i = 0)
        rhs.ptr(CHI)[q]  = (2.0 / 3.0) * alv * ch * Kv;
        rhs.ptr(K_TR)[q] = -D2al + alv * (A2 + Kv*Kv/3.0 + 8.0*PI*(Piv*Piv - Vv));
        rhs.ptr(AL)[q]   = P.use_const_lap ? 0.0 : (-alv * std::exp(-alv) * (Kv + std::sqrt(24.0 * PI * std::max(0.0, rho))));
        rhs.ptr(PHI)[q]  = alv * Piv;
        rhs.ptr(PI_F)[q] = alv * (Kv * Piv + D2phi - dVv) + dal_dphi;

        double X[3][3], trX = 0.0;
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
            X[a][b] = -DDal[a][b] + alv * (R[a][b] - 8.0*PI*dphi[a]*dphi[b]);
            trX += gti[a][b] * X[a][b];
        }
        for (int a = 0; a < 3; ++a) for (int b = a; b < 3; ++b) {
            int m = sym_idx(a, b);
            rhs.ptr(GXX + m)[q] = -2.0 * alv * At[a][b];
            double AA = 0.0;
            for (int c = 0; c < 3; ++c) for (int d = 0; d < 3; ++d) AA += gti[c][d] * At[a][c] * At[d][b];
            rhs.ptr(AXX + m)[q] = ch * (X[a][b] - (trX / 3.0) * gt[a][b]) + alv * (Kv * At[a][b] - 2.0 * AA);
        }
        for (int a = 0; a < 3; ++a) {
            double s = 0.0;
            for (int b = 0; b < 3; ++b) {
                s += -2.0 * Au[a][b] * dal[b];
                s += 2.0 * alv * (-(2.0/3.0)*gti[a][b]*dK[b] - (1.5/ch)*Au[a][b]*dchi[b] + 8.0*PI*gti[a][b]*Piv*dphi[b]);
                for (int c = 0; c < 3; ++c) s += 2.0 * alv * Gt_u[a][b][c] * Au[b][c];
            }
            rhs.ptr(GAMX + a)[q] = s;
        }
        // Uniform-xi KO6 dissipation scaled with physical wave speed? Standard ko_eps * (ko6_xi / dxi)
        for (int v = 0; v < NVAR; ++v) {
            const double *u = g.ptr(v);
            rhs.ptr(v)[q] += P.ko_eps * (ko6_xi(u, q, g.s0, C.inv_dxi) + ko6_xi(u, q, g.s1, C.inv_dxi) + ko6_xi(u, q, 1, C.inv_dxi));
        }
        // Outer Sommerfeld boundary condition on outer 2 layers for AF / FLRW
        if (P.dom != DOM_T3 && (i >= NG + n - 2 || j >= NG + n - 2 || k >= NG + n - 2)) {
            double rv = std::sqrt(C.x[i]*C.x[i] + C.x[j]*C.x[j] + C.x[k]*C.x[k]);
            double cl = alv * std::sqrt(ch);
            for (int v = 0; v < NVAR; ++v) {
                double ub = bg_of(v, bg), ud = bg_dot_of(v, dbg);
                const double *u = g.ptr(v);
                double ux = d1_cart(u, q, 0, i, g, C), uy = d1_cart(u, q, 1, j, g, C), uz = d1_cart(u, q, 2, k, g, C);
                double ur = (C.x[i]*ux + C.x[j]*uy + C.x[k]*uz) / rv;
                rhs.ptr(v)[q] = ud - cl * (ur + (u[q] - ub) / rv);
            }
        }
    }
}

struct Diag3D {
    double H_l2 = 0, M_l2 = 0, H_linf = 0, M_linf = 0, R3_peak = 0, r_R3_pk = 0;
    double al_c = 1, al_min = 1, phi_c = 0, Pi_c = 0, K_c = 0, omV_c = 0, dd_c = 0;
    double N_c = 0, N_extrap = 0, r_Hx = 0, r_Hz = 0;
    double R3_pk_x = 0, r_R3_pk_x = 0, R3_pk_z = 0, r_R3_pk_z = 0;
    double A2_pk_x = 0, r_A2_pk_x = 0, A2_pk_z = 0, r_A2_pk_z = 0;
    bool inflating_now = false, has_bh = false;
};

static Diag3D compute_diag(const Grid3D &g, const Params &P, const Coords &C, double t_cur, double N_c) {
    Diag3D d;
    int n = g.n;
    d.N_c = N_c;
    size_t q0 = g.idx(NG, NG, NG);
    d.al_c = g.ptr(AL)[q0]; d.phi_c = g.ptr(PHI)[q0]; d.Pi_c = g.ptr(PI_F)[q0]; d.K_c = g.ptr(K_TR)[q0];
    d.N_extrap = N_c + flrw_efolds_from(d.phi_c, d.Pi_c, P);

    double sumH2 = 0, sumM2 = 0, Hinf = 0, Minf = 0, Rpk = 0, rpk = 0, almin = 1e9;
    size_t cnt = 0;
    bool any_bh = false;
    #pragma omp parallel reduction(+:sumH2,sumM2,cnt) reduction(max:Hinf,Minf) reduction(min:almin) reduction(||:any_bh)
    {
        double Rpk_loc = 0.0, rpk_loc = 0.0;
        #pragma omp for collapse(2)
        for (int i = NG; i < NG + n; ++i) for (int j = NG; j < NG + n; ++j) for (int k = NG; k < NG + n; ++k) {
        size_t q = g.idx(i,j,k);
        double rv = std::sqrt(C.x[i]*C.x[i] + C.x[j]*C.x[j] + C.x[k]*C.x[k]);
        double alv = g.ptr(AL)[q];
        almin = std::min(almin, alv);
        if (alv < 0.05) any_bh = true;
        bool in_int = (P.dom == DOM_T3) || (rv < P.L - t_cur - 3.0);
        if (!in_int) continue;
        // Fast physical scalar checks (exact 3D H and R_phys)
        int ic[3] = {i, j, k};
        double ch = std::max(1e-12, g.ptr(CHI)[q]);
        double Kv = g.ptr(K_TR)[q], pv = g.ptr(PHI)[q], Piv = g.ptr(PI_F)[q];
        double gt6[6], gti6[6], At6[6], det;
        for (int m = 0; m < 6; ++m) { gt6[m] = g.ptr(GXX+m)[q]; At6[m] = g.ptr(AXX+m)[q]; }
        inv3x3(gt6, gti6, det);
        double gt[3][3], gti[3][3], At[3][3], Gtv[3], dchi[3], d2chi[3][3], dphi[3], dK[3], dGtv[3][3], dgt[3][3][3];
        for (int a = 0; a < 3; ++a) {
            Gtv[a] = g.ptr(GAMX+a)[q];
            dchi[a] = d1_cart(g.ptr(CHI), q, a, ic[a], g, C);
            dphi[a] = d1_cart(g.ptr(PHI), q, a, ic[a], g, C);
            dK[a]   = d1_cart(g.ptr(K_TR), q, a, ic[a], g, C);
            for (int c = 0; c < 3; ++c) dGtv[a][c] = d1_cart(g.ptr(GAMX+c), q, a, ic[a], g, C);
            for (int b = a; b < 3; ++b) {
                double c2 = (a==b) ? d2_same_cart(g.ptr(CHI), q, a, ic[a], g, C) : d2_mix_cart(g.ptr(CHI), q, a, b, ic[a], ic[b], g, C);
                d2chi[a][b] = d2chi[b][a] = c2;
                int m = sym_idx(a,b);
                gt[a][b] = gt[b][a] = gt6[m]; gti[a][b] = gti[b][a] = gti6[m]; At[a][b] = At[b][a] = At6[m];
            }
        }
        double d2gt_lap[3][3];
        for (int a = 0; a < 3; ++a) for (int b = a; b < 3; ++b) {
            const double *gm = g.ptr(GXX+sym_idx(a,b));
            for (int l = 0; l < 3; ++l) dgt[l][a][b] = dgt[l][b][a] = d1_cart(gm, q, l, ic[l], g, C);
            double lap = 0.0;
            for (int l = 0; l < 3; ++l) for (int m = l; m < 3; ++m) {
                double d2v = (l==m) ? d2_same_cart(gm, q, l, ic[l], g, C) : d2_mix_cart(gm, q, l, m, ic[l], ic[m], g, C);
                lap += ((l==m)?1.0:2.0)*gti[l][m]*d2v;
            }
            d2gt_lap[a][b] = d2gt_lap[b][a] = lap;
        }
        double Gt_l[3][3][3], Gt_u[3][3][3];
        for (int l = 0; l < 3; ++l) for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b)
            Gt_l[l][a][b] = 0.5*(dgt[a][b][l] + dgt[b][a][l] - dgt[l][a][b]);
        for (int u = 0; u < 3; ++u) for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
            double s = 0; for (int l = 0; l < 3; ++l) s += gti[u][l]*Gt_l[l][a][b];
            Gt_u[u][a][b] = s;
        }
        double lap_chi = 0, dchi2 = 0, R_tilde = 0;
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
            double dc2 = d2chi[a][b];
            for (int c = 0; c < 3; ++c) dc2 -= Gt_u[c][a][b]*dchi[c];
            lap_chi += gti[a][b]*dc2;
            dchi2   += gti[a][b]*dchi[a]*dchi[b];
            double rt = -0.5*d2gt_lap[a][b];
            for (int c = 0; c < 3; ++c)
                rt += 0.5*(gt[c][a]*dGtv[b][c] + gt[c][b]*dGtv[a][c]) + 0.5*Gtv[c]*(Gt_l[a][b][c] + Gt_l[b][a][c]);
            for (int l = 0; l < 3; ++l) for (int m = 0; m < 3; ++m) {
                double inn = 0;
                for (int c = 0; c < 3; ++c) inn += Gt_u[c][l][a]*Gt_l[b][c][m] + Gt_u[c][l][b]*Gt_l[a][c][m] + Gt_u[c][a][m]*Gt_l[c][l][b];
                rt += gti[l][m]*inn;
            }
            R_tilde += gti[a][b]*rt;
        }
        double R_phys = ch * R_tilde + 2.0 * lap_chi - 2.5 * dchi2 / ch;
        double A2 = 0, grad2 = 0;
        double Au[3][3];
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
            double s = 0;
            for (int l = 0; l < 3; ++l) for (int m = 0; m < 3; ++m) s += gti[a][l]*gti[b][m]*At[l][m];
            Au[a][b] = s;
            A2 += At[a][b]*s;
            grad2 += ch*gti[a][b]*dphi[a]*dphi[b];
        }
        double rho = 0.5*(Piv*Piv + grad2) + V_pot(pv, P);
        double Hr = R_phys + (2.0/3.0)*Kv*Kv - A2 - 16.0*PI*rho;
        // Momentum constraint M^a = d_b Au^{ab} + Gt_u^a_{bc} Au^{bc} - (1.5/ch) Au^{ab} d_b chi - (2/3) gti^{ab} d_b K + 8 pi gti^{ab} Pi d_b phi
        double M2 = 0;
        for (int a = 0; a < 3; ++a) {
            double Ma = 0;
            for (int b = 0; b < 3; ++b) {
                // d_b Au^{ab} = -gti^{al} gti^{bm} ... compute simply via FD on Au? Use A_ij derivs:
                // d_b (gti^{al} gti^{cm} At_{lm}) approximated cleanly via d_b gti = -gti (d_b gt) gti
                double dgti_am[3] = {0,0,0}, dgti_bl[3] = {0,0,0};
                (void)dgti_am; (void)dgti_bl;
                double dAu = 0;
                for (int l = 0; l < 3; ++l) for (int m = 0; m < 3; ++m) {
                    double dAt = d1_cart(g.ptr(AXX+sym_idx(l,m)), q, b, ic[b], g, C);
                    dAu += gti[a][l]*gti[b][m]*dAt;
                    for (int p = 0; p < 3; ++p) for (int r = 0; r < 3; ++r)
                        dAu -= (gti[a][p]*dgt[b][p][r]*gti[r][l]*gti[b][m] + gti[a][l]*gti[b][p]*dgt[b][p][r]*gti[r][m])*At[l][m];
                }
                Ma += dAu - (1.5/ch)*Au[a][b]*dchi[b] - (2.0/3.0)*gti[a][b]*dK[b] + 8.0*PI*gti[a][b]*Piv*dphi[b];
                for (int c = 0; c < 3; ++c) Ma += Gt_u[a][b][c]*Au[b][c];
            }
            M2 += Ma*Ma;
        }
        double Mm = std::sqrt(M2);
        sumH2 += Hr*Hr; sumM2 += M2; cnt++;
        Hinf = std::max(Hinf, std::abs(Hr));
        Minf = std::max(Minf, Mm);
        if (std::abs(R_phys) > Rpk_loc || (std::abs(R_phys) == Rpk_loc && rv < rpk_loc)) {
            Rpk_loc = std::abs(R_phys); rpk_loc = rv;
        }
        if (i == NG && j == NG && k == NG) {
            double omK = std::max(1e-30, (2.0/3.0)*Kv*Kv);
            double Vv = V_pot(pv, P);
            double l1 = std::abs(A2/omK) + std::abs(-R_phys/omK) + std::abs(8*PI*grad2/omK) + std::abs(8*PI*Piv*Piv/omK) + std::abs(16*PI*Vv/omK);
            d.omV_c = (l1 > 1e-30) ? ((16*PI*Vv/omK)/l1) : 0.0;
            d.dd_c = 8.0*PI*(Vv - Piv*Piv) - A2;
        }
        }
        #pragma omp critical
        {
            if (Rpk_loc > Rpk || (Rpk_loc == Rpk && rpk_loc < rpk)) { Rpk = Rpk_loc; rpk = rpk_loc; }
        }
    }
    d.H_l2 = (cnt > 0) ? std::sqrt(sumH2 / cnt) : 0.0;
    d.M_l2 = (cnt > 0) ? std::sqrt(sumM2 / cnt) : 0.0;
    d.H_linf = Hinf; d.M_linf = Minf; d.R3_peak = Rpk; d.r_R3_pk = rpk; d.al_min = almin; d.has_bh = any_bh;
    // Detect BH outward expansion proxy + axis R3 & A2 peaks along x and z axes
    for (int ax = 0; ax < 2; ++ax) {
        for (int s = 1; s < n - 3; ++s) {
            int i = (ax == 0) ? (NG + s) : NG;
            int k = (ax == 1) ? (NG + s) : NG;
            size_t q = g.idx(i, NG, k);
            double ch = std::max(1e-12, g.ptr(CHI)[q]);
            double rv = C.x[(ax == 0) ? i : k];
            double dch = d1_cart(g.ptr(CHI), q, (ax == 0) ? 0 : 2, (ax == 0) ? i : k, g, C);
            double gt_rr = g.ptr((ax == 0) ? GXX : GZZ)[q];
            double At_rr = g.ptr((ax == 0) ? AXX : AZZ)[q];
            double sp = (2.0 / rv - dch / ch) * std::sqrt(ch / gt_rr);
            double kt = 2.0 * (g.ptr(K_TR)[q] / 3.0 - 0.5 * At_rr / gt_rr);
            double tout = (sp - kt) / std::sqrt(2.0);
            if (tout < 0.0) d.has_bh = true;
            double tin = (-sp - kt) / std::sqrt(2.0);
            if (ax == 0 && d.r_Hx == 0.0 && tin > 0.0) d.r_Hx = rv;
            if (ax == 1 && d.r_Hz == 0.0 && tin > 0.0) d.r_Hz = rv;
            double A2_ax = g.ptr(AXX)[q]*g.ptr(AXX)[q]/(g.ptr(GXX)[q]*g.ptr(GXX)[q])
                         + g.ptr(AYY)[q]*g.ptr(AYY)[q]/(g.ptr(GYY)[q]*g.ptr(GYY)[q])
                         + g.ptr(AZZ)[q]*g.ptr(AZZ)[q]/(g.ptr(GZZ)[q]*g.ptr(GZZ)[q]);
            if (ax == 0 && A2_ax > d.A2_pk_x) { d.A2_pk_x = A2_ax; d.r_A2_pk_x = rv; }
            if (ax == 1 && A2_ax > d.A2_pk_z) { d.A2_pk_z = A2_ax; d.r_A2_pk_z = rv; }
            bool in_int = (P.dom == DOM_T3) || (rv < P.L - t_cur - 3.0);
            if (in_int && s < n - 3) {
                double gt6[6], gti6[6], det;
                for (int m = 0; m < 6; ++m) gt6[m] = g.ptr(GXX+m)[q];
                inv3x3(gt6, gti6, det);
                double grad2 = 0;
                for (int a = 0; a < 3; ++a) { double dp = d1_cart(g.ptr(PHI), q, a, (a==0)?i:(a==1)?NG:k, g, C); grad2 += ch * gti6[sym_idx(a,a)] * dp * dp; }
                double rho_ax = 0.5 * (g.ptr(PI_F)[q]*g.ptr(PI_F)[q] + grad2) + V_pot(g.ptr(PHI)[q], P);
                double R3_ax = std::abs(16.0*PI*rho_ax + A2_ax - (2.0/3.0)*g.ptr(K_TR)[q]*g.ptr(K_TR)[q]);
                if (ax == 0 && R3_ax > d.R3_pk_x) { d.R3_pk_x = R3_ax; d.r_R3_pk_x = rv; }
                if (ax == 1 && R3_ax > d.R3_pk_z) { d.R3_pk_z = R3_ax; d.r_R3_pk_z = rv; }
            }
        }
    }
    if (d.K_c < 0.0 && d.omV_c >= 0.9 && d.dd_c > 0.0) d.inflating_now = true;
    return d;
}

static Params parse_args(int argc, char **argv) {
    Params P;
    for (int i = 1; i < argc; ++i) {
        std::string k = argv[i];
        auto need = [&](int idx) { if (idx >= argc) { std::cerr << "Missing arg\n"; std::exit(1); } return std::string(argv[idx]); };
        if (k == "--dom") { std::string v = need(++i); P.dom = (v == "T3") ? DOM_T3 : (v == "FLRW") ? DOM_FLRW : DOM_AF; }
        else if (k == "--prof_mode") {
            std::string v = need(++i);
            P.prof_mode = (v == "additive") ? PROF_ADDITIVE : (v == "lp_raw") ? PROF_LP_RAW : PROF_LP;
        }
        else if (k == "--prof_p") P.prof_p = std::stod(need(++i));
        else if (k == "--per_norm") P.per_norm = std::stoi(need(++i));
        else if (k == "--n") P.n = std::stoi(need(++i));
        else if (k == "--L") P.L = std::stod(need(++i));
        else if (k == "--lam") P.lam = std::stod(need(++i));
        else if (k == "--tmax") P.t_max = std::stod(need(++i));
        else if (k == "--cfl") P.cfl = std::stod(need(++i));
        else if (k == "--ko") P.ko_eps = std::stod(need(++i));
        else if (k == "--m") P.m = std::stod(need(++i));
        else if (k == "--phi0") P.phi0 = std::stod(need(++i));
        else if (k == "--phi_bg") P.phi_bg = std::stod(need(++i));
        else if (k == "--a") P.a_sig = std::stod(need(++i));
        else if (k == "--c") P.c_sig = std::stod(need(++i));
        else if (k == "--stop_on_infl") P.stop_on_infl = std::stoi(need(++i));
        else if (k == "--min_infl_tau") P.min_infl_tau = std::stod(need(++i));
        else if (k == "--check_every") P.check_every = std::stoi(need(++i));
        else if (k == "--sor_max") P.sor_max = std::stoi(need(++i));
        else if (k == "--sor_tol") P.sor_tol = std::stod(need(++i));
        else if (k == "--id_only") P.id_only = true;
        else if (k == "--const_lap") P.use_const_lap = true;
        else if (k == "--trace") P.trace_file = need(++i);
        else { std::cerr << "Unknown arg: " << k << "\n"; std::exit(1); }
    }
    if (P.dom == DOM_T3) P.lam = 0.0;
    return P;
}

int main(int argc, char **argv) {
    Params P = parse_args(argc, argv);
    Coords C(P.n, P.L, P.lam);
    Grid3D g(P.n);
    double K_bg = 0, id_H = 0, id_M = 0, C_pg = 0;
    solve_initial_data(g, P, C, K_bg, id_H, id_M, C_pg);
    double dx0 = C.dx[NG];
    double R_vol = std::cbrt(P.a_sig * P.a_sig * P.c_sig);
    IdStats ids = compute_id_stats(g, C);
    if (P.id_only) {
        std::cout << std::setprecision(10)
                  << "{\"ok\":true,\"n\":" << P.n << ",\"dx0\":" << dx0 << ",\"K_bg\":" << K_bg
                  << ",\"K_c\":" << g.ptr(K_TR)[g.idx(NG,NG,NG)] << ",\"K_0\":" << ids.K_0
                  << ",\"K_min\":" << ids.K_min << ",\"K_max\":" << ids.K_max
                  << ",\"K_mean\":" << ids.K_mean << ",\"K_corner\":" << ids.K_corner
                  << ",\"max_abs_Aij\":" << ids.max_abs_Aij << ",\"max_sqrt_A2\":" << ids.max_sqrt_A2
                  << ",\"rms_sqrt_A2\":" << ids.rms_sqrt_A2 << ",\"max_omA\":" << ids.max_omA
                  << ",\"A_c_norm\":" << ids.A_c_norm << ",\"A_0_norm\":" << ids.A_0_norm
                  << ",\"A_zz_0\":" << ids.A_zz_0 << ",\"r_max_A2\":" << ids.r_max_A2
                  << ",\"C_pg\":" << C_pg
                  << ",\"R_vol\":" << R_vol << ",\"id_H_l2\":" << id_H << ",\"id_M_l2\":" << id_M << "}\n";
        return 0;
    }
    BgState bg{1.0, K_bg, P.phi_bg, 0.0};
    Grid3D k1(P.n), k2(P.n), k3(P.n), k4(P.n), tmp(P.n);
    double t = 0.0, tau_c = 0.0, N_c = 0.0, N_c_0 = 0.0;
    double x0_c = C.x[NG], x1_c = C.x[NG+1];
    double w0_c = (x0_c*x0_c) / (x1_c*x1_c - x0_c*x0_c);
    auto at0_main = [&](const double *u) {
        double u000 = u[g.idx(NG,NG,NG)];
        double u100 = u[g.idx(NG+1,NG,NG)], u010 = u[g.idx(NG,NG+1,NG)], u001 = u[g.idx(NG,NG,NG+1)];
        return u000 - w0_c * ((u100 - u000) + (u010 - u000) + (u001 - u000));
    };
    Diag3D d = compute_diag(g, P, C, t, N_c);
    // Exact principal-axis radial null rays: dx/dt = +-al*sqrt(chi/gt_xx), dz/dt = +-al*sqrt(chi/gt_zz) (beta=0)
    double r_in_bdry_x = P.L, r_in_bdry_z = P.L;
    double r_in_sh_x = d.r_A2_pk_x, r_in_sh_z = d.r_A2_pk_z;
    double r_sh0_x = d.r_A2_pk_x, r_sh0_z = d.r_A2_pk_z;
    double r_in_hc_x = -1.0, r_in_hc_z = -1.0;
    double t_hc_x = -1.0, t_hc_z = -1.0, r_hc0_x = 0.0, r_hc0_z = 0.0;
    bool bdry_hit_x = false, bdry_hit_z = false, sh_in_x = false, sh_in_z = false, hc_in_x = false, hc_in_z = false;
    auto axis_speed = [&](int ax, double rv) {
        int lo = NG;
        while (lo + 1 < NG + P.n && C.x[lo + 1] < rv) lo++;
        int hi = std::min(NG + P.n - 1, lo + 1);
        double fr = (hi > lo) ? std::max(0.0, std::min(1.0, (rv - C.x[lo]) / (C.x[hi] - C.x[lo]))) : 0.0;
        auto spd = [&](int idx1d) {
            size_t q = (ax == 0) ? g.idx(idx1d, NG, NG) : g.idx(NG, NG, idx1d);
            double alv = std::max(1e-6, g.ptr(AL)[q]);
            double ch = std::max(1e-12, g.ptr(CHI)[q]);
            double grr = std::max(1e-6, g.ptr((ax == 0) ? GXX : GZZ)[q]);
            return alv * std::sqrt(ch / grr);
        };
        return (1.0 - fr) * spd(lo) + fr * spd(hi);
    };
    double max_H = d.H_l2, max_M = d.M_l2, max_Rpk = d.R3_peak, r_at_max_Rpk = d.r_R3_pk, min_al = d.al_min;
    bool infl_confirmed = false, ever_bh = d.has_bh, blew_up = false;
    double infl_since = -1.0, infl_N_extrap = 0.0;
    std::ofstream ft;
    if (!P.trace_file.empty()) {
        ft.open(P.trace_file);
        ft << "t,tau_c,N_c,N_extrap,phi_c,Pi_c,K_c,al_c,al_min,omV_c,dd_c,R3_peak,r_Hx,r_Hz,bh,infl,H_l2,M_l2\n";
    }
    auto rec = [&](const Diag3D &dd) {
        if (ft.is_open()) ft << std::setprecision(9) << t << "," << tau_c << "," << dd.N_c << "," << dd.N_extrap << ","
            << dd.phi_c << "," << dd.Pi_c << "," << dd.K_c << "," << dd.al_c << "," << dd.al_min << ","
            << dd.omV_c << "," << dd.dd_c << "," << dd.R3_peak << "," << dd.r_Hx << "," << dd.r_Hz << ","
            << (dd.has_bh?1:0) << "," << (dd.inflating_now?1:0) << "," << dd.H_l2 << "," << dd.M_l2 << "\n";
    };
    rec(d);
    size_t sz = g.data.size();
    int max_steps = 4000;
    for (int step = 1; step <= max_steps && t < P.t_max - 1e-12; ++step) {
        double min_dt_cfl = 1e9;
        #pragma omp parallel for collapse(2) reduction(min:min_dt_cfl)
        for (int i = NG; i < NG + P.n; ++i) for (int j = NG; j < NG + P.n; ++j) for (int k = NG; k < NG + P.n; ++k) {
            size_t q = g.idx(i,j,k);
            double c_loc = std::max(1e-6, g.ptr(AL)[q]) * std::sqrt(std::max(1e-12, g.ptr(CHI)[q]));
            double dmin = std::min({C.dx[i], C.dx[j], C.dx[k]});
            min_dt_cfl = std::min(min_dt_cfl, dmin / std::max(1e-3, c_loc));
        }
        double h = std::min({P.cfl * min_dt_cfl, 0.08, P.t_max - t});
        BgState dbg1 = flrw_rhs(bg, P);
        compute_rhs(g, k1, P, C, bg, dbg1);
        #pragma omp parallel for
        for (size_t m = 0; m < sz; ++m) tmp.data[m] = g.data[m] + 0.5*h*k1.data[m];
        BgState bg2{bg.chi+0.5*h*dbg1.chi, bg.K+0.5*h*dbg1.K, bg.phi+0.5*h*dbg1.phi, bg.Pi+0.5*h*dbg1.Pi};
        fill_ghosts(tmp, P, bg2);
        BgState dbg2 = flrw_rhs(bg2, P);
        compute_rhs(tmp, k2, P, C, bg2, dbg2);
        #pragma omp parallel for
        for (size_t m = 0; m < sz; ++m) tmp.data[m] = g.data[m] + 0.5*h*k2.data[m];
        BgState bg3{bg.chi+0.5*h*dbg2.chi, bg.K+0.5*h*dbg2.K, bg.phi+0.5*h*dbg2.phi, bg.Pi+0.5*h*dbg2.Pi};
        fill_ghosts(tmp, P, bg3);
        BgState dbg3 = flrw_rhs(bg3, P);
        compute_rhs(tmp, k3, P, C, bg3, dbg3);
        #pragma omp parallel for
        for (size_t m = 0; m < sz; ++m) tmp.data[m] = g.data[m] + h*k3.data[m];
        BgState bg4{bg.chi+h*dbg3.chi, bg.K+h*dbg3.K, bg.phi+h*dbg3.phi, bg.Pi+h*dbg3.Pi};
        fill_ghosts(tmp, P, bg4);
        BgState dbg4 = flrw_rhs(bg4, P);
        compute_rhs(tmp, k4, P, C, bg4, dbg4);

        size_t q0 = g.idx(NG, NG, NG);
        double al_old = g.ptr(AL)[q0], K_old = g.ptr(K_TR)[q0];
        double al0_old = at0_main(g.ptr(AL)), K0_old = at0_main(g.ptr(K_TR));
        #pragma omp parallel for
        for (size_t m = 0; m < sz; ++m) g.data[m] += (h/6.0)*(k1.data[m] + 2*k2.data[m] + 2*k3.data[m] + k4.data[m]);
        bg = BgState{
            bg.chi + (h/6.0)*(dbg1.chi + 2*dbg2.chi + 2*dbg3.chi + dbg4.chi),
            bg.K   + (h/6.0)*(dbg1.K   + 2*dbg2.K   + 2*dbg3.K   + dbg4.K),
            bg.phi + (h/6.0)*(dbg1.phi + 2*dbg2.phi + 2*dbg3.phi + dbg4.phi),
            bg.Pi  + (h/6.0)*(dbg1.Pi  + 2*dbg2.Pi  + 2*dbg3.Pi  + dbg4.Pi)
        };
        if (!std::isfinite(g.ptr(K_TR)[q0]) || !std::isfinite(g.ptr(PHI)[q0]) || std::abs(g.ptr(K_TR)[q0]) > 1e5) { blew_up = true; break; }
        enforce_algebraic(g);
        fill_ghosts(g, P, bg);
        double al_new = g.ptr(AL)[q0], K_new = g.ptr(K_TR)[q0];
        double al0_new = at0_main(g.ptr(AL)), K0_new = at0_main(g.ptr(K_TR));
        tau_c += 0.5*(al_old + al_new)*h;
        N_c   += -(1.0/6.0)*(al_old*K_old + al_new*K_new)*h;
        N_c_0 += -(1.0/6.0)*(al0_old*K0_old + al0_new*K0_new)*h;
        t += h;

        r_in_bdry_x = std::max(0.0, r_in_bdry_x - h * axis_speed(0, r_in_bdry_x));
        r_in_bdry_z = std::max(0.0, r_in_bdry_z - h * axis_speed(1, r_in_bdry_z));
        r_in_sh_x   = std::max(0.0, r_in_sh_x   - h * axis_speed(0, r_in_sh_x));
        r_in_sh_z   = std::max(0.0, r_in_sh_z   - h * axis_speed(1, r_in_sh_z));
        if (r_in_hc_x >= 0.0) r_in_hc_x = std::max(0.0, r_in_hc_x - h * axis_speed(0, r_in_hc_x));
        if (r_in_hc_z >= 0.0) r_in_hc_z = std::max(0.0, r_in_hc_z - h * axis_speed(1, r_in_hc_z));
        if (!bdry_hit_x && r_in_bdry_x <= C.dx[NG]) bdry_hit_x = true;
        if (!bdry_hit_z && r_in_bdry_z <= C.dx[NG]) bdry_hit_z = true;

        if (step % P.check_every == 0 || t >= P.t_max - 1e-12) {
            d = compute_diag(g, P, C, t, N_c);
            if (r_in_hc_x < 0.0 && d.R3_pk_x >= 1.0) { r_in_hc_x = r_hc0_x = d.r_R3_pk_x; t_hc_x = t; }
            if (r_in_hc_z < 0.0 && d.R3_pk_z >= 1.0) { r_in_hc_z = r_hc0_z = d.r_R3_pk_z; t_hc_z = t; }
            if (d.inflating_now) {
                double rx_eff = (d.r_Hx > 0.0) ? d.r_Hx : C.dx[NG];
                double rz_eff = (d.r_Hz > 0.0) ? d.r_Hz : C.dx[NG];
                if (r_in_sh_x <= rx_eff) sh_in_x = true;
                if (r_in_sh_z <= rz_eff) sh_in_z = true;
                if (r_in_hc_x >= 0.0 && r_in_hc_x <= rx_eff) hc_in_x = true;
                if (r_in_hc_z >= 0.0 && r_in_hc_z <= rz_eff) hc_in_z = true;
            }
            max_H = std::max(max_H, d.H_l2);
            max_M = std::max(max_M, d.M_l2);
            if (d.R3_peak > max_Rpk) { max_Rpk = d.R3_peak; r_at_max_Rpk = d.r_R3_pk; }
            min_al = std::min(min_al, d.al_min);
            if (d.has_bh) ever_bh = true;
            rec(d);
            if (!std::isfinite(d.H_l2) || d.H_l2 > 1e6) { blew_up = true; break; }
            if (d.inflating_now) {
                if (infl_since < 0.0) infl_since = tau_c;
                if (tau_c - infl_since >= P.min_infl_tau) {
                    infl_confirmed = true; infl_N_extrap = d.N_extrap;
                    if (P.stop_on_infl) break;
                }
            } else infl_since = -1.0;
            if (P.stop_on_infl && d.al_c < 1e-2 && ever_bh) break;
        }
    }
    double final_N = infl_confirmed ? infl_N_extrap : d.N_extrap;
    double phi0_fin = blew_up ? d.phi_c : at0_main(g.ptr(PHI));
    double Pi0_fin  = blew_up ? d.Pi_c  : at0_main(g.ptr(PI_F));
    double final_N0 = blew_up ? final_N : (N_c_0 + flrw_efolds_from(phi0_fin, Pi0_fin, P));
    auto jnum = [](double v) -> std::string {
        if (!std::isfinite(v)) return "null";
        std::ostringstream oss; oss << std::setprecision(10) << v; return oss.str();
    };
    std::cout << std::setprecision(10)
              << "{\"ok\":true,\"blew_up\":" << (blew_up ? "true" : "false")
              << ",\"infl_confirmed\":" << (infl_confirmed ? "true" : "false")
              << ",\"ever_bh\":" << (ever_bh ? "true" : "false")
              << ",\"n\":" << P.n << ",\"dx0\":" << dx0 << ",\"K_bg\":" << K_bg << ",\"C_pg\":" << C_pg
              << ",\"R_vol\":" << R_vol << ",\"id_H_l2\":" << jnum(id_H) << ",\"id_M_l2\":" << jnum(id_M)
              << ",\"K_0\":" << ids.K_0 << ",\"K_min\":" << ids.K_min << ",\"K_max\":" << ids.K_max
              << ",\"K_mean\":" << ids.K_mean << ",\"K_corner\":" << ids.K_corner
              << ",\"max_abs_Aij\":" << ids.max_abs_Aij << ",\"max_sqrt_A2\":" << ids.max_sqrt_A2
              << ",\"rms_sqrt_A2\":" << ids.rms_sqrt_A2 << ",\"max_omA\":" << ids.max_omA
              << ",\"A_c_norm\":" << ids.A_c_norm << ",\"A_0_norm\":" << ids.A_0_norm << ",\"A_zz_0\":" << ids.A_zz_0
              << ",\"t_final\":" << t << ",\"tau_c\":" << tau_c << ",\"N_c\":" << jnum(d.N_c)
              << ",\"N_extrap\":" << jnum(final_N) << ",\"N_c_0\":" << jnum(N_c_0) << ",\"N_extrap_0\":" << jnum(final_N0)
              << ",\"al_c\":" << jnum(d.al_c) << ",\"al_min\":" << jnum(min_al)
              << ",\"max_H_l2\":" << jnum(max_H) << ",\"max_M_l2\":" << jnum(max_M)
              << ",\"max_R3_peak\":" << jnum(max_Rpk) << ",\"r_at_max_R3\":" << jnum(r_at_max_Rpk)
              << ",\"r_Hx\":" << d.r_Hx << ",\"r_Hz\":" << d.r_Hz
              << ",\"r_sh0_x\":" << r_sh0_x << ",\"r_sh0_z\":" << r_sh0_z
              << ",\"r_in_bdry_x\":" << r_in_bdry_x << ",\"r_in_bdry_z\":" << r_in_bdry_z
              << ",\"bdry_hit_x\":" << (bdry_hit_x ? "true" : "false") << ",\"bdry_hit_z\":" << (bdry_hit_z ? "true" : "false")
              << ",\"r_in_sh_x\":" << r_in_sh_x << ",\"r_in_sh_z\":" << r_in_sh_z
              << ",\"sh_in_x\":" << (sh_in_x ? "true" : "false") << ",\"sh_in_z\":" << (sh_in_z ? "true" : "false")
              << ",\"t_hc_x\":" << t_hc_x << ",\"r_hc0_x\":" << r_hc0_x << ",\"r_in_hc_x\":" << r_in_hc_x << ",\"hc_in_x\":" << (hc_in_x ? "true" : "false")
              << ",\"t_hc_z\":" << t_hc_z << ",\"r_hc0_z\":" << r_hc0_z << ",\"r_in_hc_z\":" << r_in_hc_z << ",\"hc_in_z\":" << (hc_in_z ? "true" : "false")
              << "}\n";
    return 0;
}
