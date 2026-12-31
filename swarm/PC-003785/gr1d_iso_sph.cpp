// Exact 1+1D Spherical Full-GR Solver in Isotropic (Conformally Flat) Coordinates
// with Exact Momentum Constraint & Exact Shift (zero r=0 instability, exact throats/BHs).
//
// In spherical symmetry, every spatial 3-metric is globally conformally flat:
//   ds^2 = -alpha^2 dt^2 + exp(4*zeta) * [ (dr + beta^r dt)^2 + f(r)^2 dOmega^2 ]
// Reference metric:
//   AF / FLRW: f(r) = r,              w = 1/r,              Kc = 0
//   S^3 (PER): f(r) = Rc*sin(r/Rc),   w = cot(r/Rc)/Rc,     Kc = 1/Rc^2, L = pi*Rc/2
//
// Evolved fields (5 smooth even scalars at r=0 and S^3 equator r=L):
//   0: zeta (ln psi), 1: K (trace K_ij), 2: al (lapse alpha), 3: phi, 4: Pi
// Exact algebraic/quadrature quantities at every RK4 substage:
//   M_r = 0  => A_a = A^r_r = (f^3 e^{6z})^{-1} int_0^r f^3 e^{6z} ((2/3) K' - 8 pi Pi phi') dr'
//   shift    => beta^r = -f(r) int_r^{rmax} (3 alpha A_a) / (2 f) dr'  (so beta^r(0)=beta^r(rmax)=0!)
// Hamiltonian constraint H = 0 is NOT enforced during evolution -> serves as exact 4th-order check!
//
// Units: Geometrized G = c = 1, length scale L_infl = sqrt(3 / (8*pi*V(phi_0))) = 1.
// Compile: g++ -O3 -std=c++17 -Wall -Wextra gr1d_iso_sph.cpp -o gr1d_iso_sph

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;
static constexpr int NVAR = 5;
static constexpr int NG = 3;

enum Field { ZETA = 0, K_TR = 1, AL = 2, PHI = 3, PI_F = 4 };
enum DomainType { DOM_AF = 0, DOM_FLRW = 1, DOM_PER_EQ = 2 };
enum PotType { POT_QUAD = 0, POT_STAR = 1 };
enum InitMode { INIT_SPLIT = 0, INIT_SHEAR = 1 };
enum BranchType { BR_WEAK = 0, BR_STRONG = 1 };
enum ProfMode { PROF_LP = 0, PROF_LP_RAW = 1, PROF_ADDITIVE = 2 };

struct Params {
    DomainType dom = DOM_AF;
    PotType pot = POT_QUAD;
    InitMode init_mode = INIT_SPLIT;
    BranchType branch = BR_WEAK;
    ProfMode prof_mode = PROF_LP;
    double prof_p = 4.0;
    int per_norm = 0;
    int nr = 400;
    double rmax = 20.0;
    double t_max = 12.0;
    double cfl = 0.25;
    double ko_eps = 0.05;
    double m = 0.15928667;
    double phi0 = 3.06744124;
    double phi_bg = 0.0;
    double Pi_bg = 0.0;
    double sigma = 3.0;
    double eps = 0.0;
    double Pi0 = 0.0;
    double A0 = 0.0;          // free shear amplitude A_a(r) = A0*(r/sigma)^2*exp(-r^2/sigma^2)
    double V0_star = 3.0 / (8.0 * PI);
    double gam_star = 0.0;
    int id_sub = 1;
    bool id_only = false;
    bool use_const_lap = false;
    bool shift_from_zero = false; // debug toggle: false integrates from rmax (beta(rmax)=0)
    double lapse_c = 1.0;
    int check_every = 20;
    int stop_on_infl = 1;
    double min_infl_tau = 0.5;
    double snap_t = -1.0;
    std::string trace_file = "";
    std::string snap_file = "";
    std::string ray_file = "";
};

static inline double V_pot(double p, const Params &P) {
    if (P.pot == POT_QUAD) return 0.5 * P.m * P.m * p * p;
    double d = 1.0 - std::exp(-P.gam_star * p);
    return P.V0_star * d * d;
}

static inline double dV_pot(double p, const Params &P) {
    if (P.pot == POT_QUAD) return P.m * P.m * p;
    double e = std::exp(-P.gam_star * p);
    return 2.0 * P.V0_star * P.gam_star * e * (1.0 - e);
}

static double flrw_efolds_from(double phi_i, double Pi_i, const Params &P, int max_steps = 200000) {
    double p = phi_i, pi = Pi_i, N = 0.0, dN = 0.005;
    auto rhs = [&](double pv, double piv, double &dp, double &dv) {
        double rho = 0.5 * piv * piv + V_pot(pv, P);
        double H = std::sqrt(std::max(1e-30, (8.0 * PI / 3.0) * rho));
        dp = piv / H;
        dv = -3.0 * piv - dV_pot(pv, P) / H;
    };
    for (int i = 0; i < max_steps; ++i) {
        double rho = 0.5 * pi * pi + V_pot(p, P);
        double H2 = (8.0 * PI / 3.0) * rho;
        if (H2 <= 1e-30) break;
        if (4.0 * PI * pi * pi / H2 >= 1.0 && N > 0.0) break;
        if (i > 0 && p * phi_i < 0.0 && P.pot == POT_QUAD) break;
        double k1p, k1v, k2p, k2v, k3p, k3v, k4p, k4v;
        rhs(p, pi, k1p, k1v);
        rhs(p + 0.5 * dN * k1p, pi + 0.5 * dN * k1v, k2p, k2v);
        rhs(p + 0.5 * dN * k2p, pi + 0.5 * dN * k2v, k3p, k3v);
        rhs(p + dN * k3p, pi + dN * k3v, k4p, k4v);
        p += (dN / 6.0) * (k1p + 2 * k2p + 2 * k3p + k4p);
        pi += (dN / 6.0) * (k1v + 2 * k2v + 2 * k3v + k4v);
        N += dN;
        if (N > 200.0) break;
    }
    return N;
}

struct BgState { double z, K, phi, Pi; };

static BgState flrw_rhs(const BgState &s, const Params &P) {
    return BgState{
        -(1.0 / 6.0) * s.K,
        (1.0 / 3.0) * s.K * s.K + 8.0 * PI * (s.Pi * s.Pi - V_pot(s.phi, P)),
        s.Pi,
        s.K * s.Pi - dV_pot(s.phi, P)
    };
}

struct RefGeom {
    double Kc = 0.0, Rc = 1.0;
    inline void eval(double r, double &w, double &f) const {
        if (Kc == 0.0) { f = r; w = 1.0 / r; }
        else { double x = r / Rc; f = Rc * std::sin(x); w = std::cos(x) / f; }
    }
};

static double sym_gauss(double r, double sigma, double L, bool periodic, int per_norm = 1) {
    if (!periodic || L / sigma >= 4.0) return std::exp(-(r * r) / (sigma * sigma));
    auto sum_g = [&](double rv) {
        double s = 0.0;
        for (int k = -3; k <= 3; ++k) {
            double d = rv - 2.0 * k * L;
            s += std::exp(-(d * d) / (sigma * sigma));
        }
        return s;
    };
    if (!per_norm) return std::max(0.0, sum_g(r) / sum_g(0.0));
    return std::max(0.0, (sum_g(r) - sum_g(L)) / (sum_g(0.0) - sum_g(L)));
}

static inline double phi_profile(double r, const Params &P) {
    double G = sym_gauss(r, P.sigma, P.rmax, P.dom == DOM_PER_EQ, P.per_norm);
    if (P.dom == DOM_AF || P.phi_bg <= 0.0) return P.phi0 * G;
    if (std::abs(P.phi0 - P.phi_bg) < 1e-14) return P.phi_bg;
    if (P.prof_mode == PROF_ADDITIVE) return P.phi_bg + (P.phi0 - P.phi_bg) * G;
    if (P.prof_mode == PROF_LP_RAW) {
        double g = P.phi0 * G;
        return std::pow(std::pow(g, P.prof_p) + std::pow(P.phi_bg, P.prof_p), 1.0 / P.prof_p);
    }
    // PROF_LP: peak-matched L_p floor (matches phi(0)=phi0 exactly and core profile to O((phi_bg/phi0)^p))
    double a0 = std::pow(P.phi0, P.prof_p);
    double ab = std::pow(P.phi_bg, P.prof_p);
    double gp = std::pow(G, P.prof_p);
    return std::pow(std::max(0.0, ab + (a0 - ab) * gp), 1.0 / P.prof_p);
}
static inline double Pi_profile(double r, const Params &P) {
    if (std::abs(P.Pi0 - P.Pi_bg) < 1e-30) return P.Pi_bg;
    return P.Pi_bg + (P.Pi0 - P.Pi_bg) * sym_gauss(r, P.sigma, P.rmax, P.dom == DOM_PER_EQ, P.per_norm);
}
static inline double Aa_profile(double r, const Params &P) {
    if (std::abs(P.A0) < 1e-30) return 0.0;
    double x = r / P.sigma;
    // Zero-integral-dK shear shell: int_0^inf (A' + 3 A/r) dr = 0 so dK_sh(0) = dK_sh(inf) = 0!
    double base = P.A0 * x * x * (1.0 - x * x) * std::exp(-x * x);
    if (P.dom == DOM_PER_EQ) {
        double c = std::cos(0.5 * PI * r / P.rmax);
        return base * c * c;
    }
    return base;
}
static double d_phi_profile(double r, const Params &P) {
    if (r < 1e-10) return 0.0;
    double h = std::min(1e-5, 0.25 * r);
    return (phi_profile(r + h, P) - phi_profile(r - h, P)) / (2.0 * h);
}

static inline double d1_4(const double *u, int i, double inv_dr) {
    return (-u[i + 2] + 8.0 * u[i + 1] - 8.0 * u[i - 1] + u[i - 2]) * (inv_dr / 12.0);
}
static inline double d2_4(const double *u, int i, double inv_dr2) {
    return (-u[i + 2] + 16.0 * u[i + 1] - 30.0 * u[i] + 16.0 * u[i - 1] - u[i - 2]) * (inv_dr2 / 12.0);
}
static inline double ko_6(const double *u, int i, double inv_dr) {
    return (u[i + 3] - 6.0 * u[i + 2] + 15.0 * u[i + 1] - 20.0 * u[i]
          + 15.0 * u[i - 1] - 6.0 * u[i - 2] + u[i - 3]) * (inv_dr / 64.0);
}

// Monotone, overflow-proof, zero-Runge Gauss-Legendre radial quadrature for the momentum constraint:
//   f(r)^3 e^{6z(r)} A_a(r) = int_0^r f(s)^3 e^{6z(s)} g(s) ds,  g(s) = (2/3) K'(s) - 8 pi Pi(s) phi'(s).
// Interpolates z(s) (exponentiated directly -> strictly positive, never overshoots!) and
// q(s) = (f(s)/s)^3 * (g(s)/s) (even, smooth at r=0) piecewise on each cell using 4-point Gauss-Legendre.
// Using the scaled recurrence (f^3 A_a)_j = e^{-6(z_j - z_{j-1})} (f^3 A_a)_{j-1} + cell_int
// avoids both exp(6z) overflow and r^4 Runge oscillations when e^{6z} steepens near r=0.
static void integrate_Aa_gl(const std::vector<double> &g_arr, const std::vector<double> &z_arr,
                            const std::vector<double> &r_arr, const RefGeom &geom,
                            int n, double dr, std::vector<double> &Aa_out) {
    static constexpr double GP[4] = {-0.8611363115940526, -0.3399810435848563,
                                      0.3399810435848563,  0.8611363115940526};
    static constexpr double GW[4] = { 0.3478548451374538,  0.6521451548625461,
                                      0.6521451548625461,  0.3478548451374538};
    Aa_out.assign(n, 0.0);
    if (n <= 0) return;
    std::vector<double> q(n, 0.0), f_arr(n, 0.0);
    for (int j = 0; j < n; ++j) {
        double w, f; geom.eval(r_arr[j], w, f);
        f_arr[j] = f;
        double fs = f / r_arr[j];
        q[j] = (fs * fs * fs) * (g_arr[j] / r_arr[j]);
    }
    // Cell-center slopes for smooth monotone-limited piecewise reconstruction (exact O(dr^2) -> O(dr^3) smooth)
    auto pchip_slope = [&](const std::vector<double> &u, int j) -> double {
        if (n < 2) return 0.0;
        if (j == 0) {
            // Even parity at r=0: u'(0)=0, cell-average slope on [0, r_1] -> use harmonic of 0 and d+
            double d = (u[1] - u[0]) / dr;
            return (n >= 3 && (u[2] - u[1]) * d > 0.0) ? (0.5 * d) : 0.0;
        }
        if (j == n - 1) return (u[n - 1] - u[n - 2]) / dr;
        double dm = (u[j] - u[j - 1]) / dr;
        double dp = (u[j + 1] - u[j]) / dr;
        if (dm * dp <= 0.0) return 0.0;
        return 2.0 * dm * dp / (dm + dp);
    };
    std::vector<double> dz(n, 0.0), dq(n, 0.0);
    for (int j = 0; j < n; ++j) { dz[j] = pchip_slope(z_arr, j); dq[j] = pchip_slope(q, j); }
    auto hermite = [](double u0, double u1, double m0, double m1, double t, double h) {
        double t2 = t * t, t3 = t2 * t;
        return (2*t3 - 3*t2 + 1)*u0 + (t3 - 2*t2 + t)*h*m0 + (-2*t3 + 3*t2)*u1 + (t3 - t2)*h*m1;
    };
    // First cell [0, r_0]: even quadratic in r^2 clamped so z, q stay physical (no overshoot)
    double z_00 = (n >= 2) ? (z_arr[0] - 0.125 * (z_arr[1] - z_arr[0])) : z_arr[0];
    double q_00 = (n >= 2) ? (q[0] - 0.125 * (q[1] - q[0])) : q[0];
    if (n >= 2) {
        double zmin = z_arr[0] - std::abs(z_arr[1] - z_arr[0]);
        double zmax = z_arr[0] + std::abs(z_arr[1] - z_arr[0]);
        z_00 = std::max(zmin, std::min(zmax, z_00));
        if (q_00 * q[0] <= 0.0) q_00 = q[0];
    }
    double r0 = r_arr[0];
    double f3A = 0.0;
    for (int m = 0; m < 4; ++m) {
        double s = 0.5 * r0 * (1.0 + GP[m]);
        double u = (s / r0) * (s / r0);
        double zs = z_00 + (z_arr[0] - z_00) * u;
        double qs = q_00 + (q[0] - q_00) * u;
        double s4 = s * s * s * s;
        f3A += 0.5 * r0 * GW[m] * s4 * std::exp(6.0 * (zs - z_arr[0])) * qs;
    }
    Aa_out[0] = f3A / (f_arr[0] * f_arr[0] * f_arr[0]);

    for (int j = 1; j < n; ++j) {
        double h = r_arr[j] - r_arr[j - 1];
        double xm = 0.5 * (r_arr[j - 1] + r_arr[j]);
        double xh = 0.5 * h;
        double cell = 0.0;
        for (int m = 0; m < 4; ++m) {
            double s = xm + xh * GP[m];
            double t = 0.5 * (1.0 + GP[m]);
            double zs = hermite(z_arr[j - 1], z_arr[j], dz[j - 1], dz[j], t, h);
            double qs = hermite(q[j - 1], q[j], dq[j - 1], dq[j], t, h);
            double s4 = s * s * s * s;
            cell += xh * GW[m] * s4 * std::exp(6.0 * (zs - z_arr[j])) * qs;
        }
        double dz_step = std::max(-80.0, std::min(80.0, -6.0 * (z_arr[j] - z_arr[j - 1])));
        f3A = std::exp(dz_step) * f3A + cell;
        Aa_out[j] = f3A / (f_arr[j] * f_arr[j] * f_arr[j]);
    }
}

struct InitialData {
    std::vector<double> r, psi, K, Aa, phi, Pi;
    double psi_c = 1.0, K_bg = 0.0, Lambda_per = 0.0;
    double sigma_prop = 0.0, M_MS_sigma = 0.0;
    double max_H = 0.0, max_M = 0.0;
    double R_areal_min_slope = 1.0;
    bool has_throat = false, ok = false;
    double R3_peak = 0.0, r_R3_peak = 0.0, r_hc_max = 0.0;
    double omega_A_peak = 0.0;
};

static bool shoot_hamiltonian_rk4(
    double psi_c, double r_end, int nstep, const RefGeom &geom,
    const Params &P, const std::vector<double> *K_arr, const std::vector<double> *Aa_arr,
    double Lambda_per, int mode,
    std::vector<double> &psi_out, std::vector<double> &dpsi_out,
    double &psi_end, double &dpsi_end
) {
    double dr = r_end / nstep;
    psi_out.resize(nstep);
    dpsi_out.resize(nstep);
    double p = psi_c, q = 0.0;
    auto rhs_fn = [&](double rv, double pv, double qv, int lo, double fr, double &dp, double &dq) {
        dp = qv;
        if (pv <= 1e-4 || pv > 1e5 || !std::isfinite(pv)) { dq = 0.0; return false; }
        double q_term = 0.0;
        if (rv >= 1e-12) { double w, f; geom.eval(rv, w, f); q_term = -2.0 * w * qv; }
        double pv5 = pv * pv * pv * pv * pv;
        double src = 0.0;
        if (mode == 0) {
            double Vv = V_pot(phi_profile(rv, P), P);
            double V_bg = (P.dom == DOM_AF) ? 0.0 : V_pot(P.phi_bg, P);
            src = 0.75 * geom.Kc * pv - 2.0 * PI * pv5 * (P.eps * (Vv - V_bg) - Lambda_per);
        } else {
            int hi = std::min(lo + 1, nstep - 1);
            double Kv = (*K_arr)[lo] * (1.0 - fr) + (*K_arr)[hi] * fr;
            double Av = (*Aa_arr)[lo] * (1.0 - fr) + (*Aa_arr)[hi] * fr;
            double Vv = V_pot(phi_profile(rv, P), P);
            double Piv = Pi_profile(rv, P);
            double phip = d_phi_profile(rv, P);
            src = 0.75 * geom.Kc * pv + pv5 * (Kv * Kv / 12.0 - (3.0 / 16.0) * Av * Av - 2.0 * PI * Vv - PI * Piv * Piv)
                - PI * pv * phip * phip;
        }
        dq = (rv < 1e-12) ? (src / 3.0) : (q_term + src);
        return std::isfinite(dq);
    };
    auto clamp_idx = [&](double rv, int &lo, double &fr) {
        double u = rv / dr - 0.5;
        if (u <= 0.0) { lo = 0; fr = 0.0; return; }
        lo = std::min(nstep - 2, (int)u);
        fr = std::min(1.0, std::max(0.0, u - lo));
    };
    double rcur = 0.0;
    for (int j = 0; j < nstep; ++j) {
        double r_tgt = (j + 0.5) * dr;
        double h = r_tgt - rcur;
        double k1p, k1q, k2p, k2q, k3p, k3q, k4p, k4q;
        int lo; double fr;
        clamp_idx(rcur, lo, fr);
        if (!rhs_fn(rcur, p, q, lo, fr, k1p, k1q)) return false;
        clamp_idx(rcur + 0.5 * h, lo, fr);
        if (!rhs_fn(rcur + 0.5 * h, p + 0.5 * h * k1p, q + 0.5 * h * k1q, lo, fr, k2p, k2q)) return false;
        if (!rhs_fn(rcur + 0.5 * h, p + 0.5 * h * k2p, q + 0.5 * h * k2q, lo, fr, k3p, k3q)) return false;
        clamp_idx(r_tgt, lo, fr);
        if (!rhs_fn(r_tgt, p + h * k3p, q + h * k3q, lo, fr, k4p, k4q)) return false;
        p += (h / 6.0) * (k1p + 2 * k2p + 2 * k3p + k4p);
        q += (h / 6.0) * (k1q + 2 * k2q + 2 * k3q + k4q);
        if (p <= 1e-4 || p > 1e5 || !std::isfinite(p) || !std::isfinite(q)) return false;
        psi_out[j] = p;
        dpsi_out[j] = q;
        rcur = r_tgt;
    }
    double h = r_end - rcur;
    double k1p, k1q, k2p, k2q, k3p, k3q, k4p, k4q;
    int lo = nstep - 1;
    if (!rhs_fn(rcur, p, q, lo, 0.0, k1p, k1q)) return false;
    if (!rhs_fn(rcur + 0.5 * h, p + 0.5 * h * k1p, q + 0.5 * h * k1q, lo, 0.0, k2p, k2q)) return false;
    if (!rhs_fn(rcur + 0.5 * h, p + 0.5 * h * k2p, q + 0.5 * h * k2q, lo, 0.0, k3p, k3q)) return false;
    if (!rhs_fn(r_end, p + h * k3p, q + h * k3q, lo, 0.0, k4p, k4q)) return false;
    psi_end = p + (h / 6.0) * (k1p + 2 * k2p + 2 * k3p + k4p);
    dpsi_end = q + (h / 6.0) * (k1q + 2 * k2q + 2 * k3q + k4q);
    return (psi_end > 1e-4 && psi_end < 1e5 && std::isfinite(psi_end) && std::isfinite(dpsi_end));
}

static inline double bc_residual(double psi_end, double dpsi_end, double r_end, DomainType dom) {
    if (dom == DOM_PER_EQ) return dpsi_end;
    return r_end * dpsi_end + (psi_end - 1.0);
}

// Exact York-scaled tridiagonal Newton-Raphson BVP solver for full Lichnerowicz-York constraint:
//   Write A_a = Y / (f^3 psi^6) = Abar / psi^6 (Baumgarte-Shapiro conformal scaling!):
//   psi'' + 2 w psi' - 0.75 Kc psi - psi^5 s5_noA + (3/16) Abar^2 psi^{-7} + pi psi phi'^2 = 0
//   d/dpsi [(3/16) Abar^2 psi^{-7}] = -(21/16) Abar^2 psi^{-8} < 0  => strictly diagonally dominant!
static bool solve_ly_newton(
    std::vector<double> &psi, std::vector<double> &dpsi_out,
    const std::vector<double> &K_arr, const std::vector<double> &Abar_arr,
    const std::vector<double> &r_arr, int n, double dr, const RefGeom &geom, const Params &P
) {
    double inv_dr = 1.0 / dr, inv_dr2 = inv_dr * inv_dr;
    std::vector<double> s5(n), a2b(n), phip2(n);
    for (int j = 0; j < n; ++j) {
        double phip = d_phi_profile(r_arr[j], P);
        phip2[j] = phip * phip;
        double Vv = V_pot(phi_profile(r_arr[j], P), P);
        double Piv = Pi_profile(r_arr[j], P);
        s5[j] = K_arr[j] * K_arr[j] / 12.0 - 2.0 * PI * Vv - PI * Piv * Piv;
        a2b[j] = (3.0 / 16.0) * Abar_arr[j] * Abar_arr[j];
    }
    std::vector<double> a_diag(n), b_diag(n), c_diag(n), rhs(n), cp(n), dp(n), u(n);
    for (int it = 0; it < 40; ++it) {
        double max_res = 0.0;
        for (int j = 0; j < n; ++j) {
            double w, f; geom.eval(r_arr[j], w, f);
            double pm = (j == 0) ? psi[0] : psi[j - 1];
            double pp;
            double sub = inv_dr2 - w * inv_dr;
            double sup = inv_dr2 + w * inv_dr;
            double p0 = psi[j];
            double pm7 = std::pow(p0, -7);
            double diag_lin = -2.0 * inv_dr2 - 0.75 * geom.Kc - 5.0 * std::pow(p0, 4) * s5[j] - 7.0 * a2b[j] * (pm7 / p0) + PI * phip2[j];
            if (j == 0) {
                a_diag[j] = 0.0;
                b_diag[j] = diag_lin + sub;
                c_diag[j] = sup;
                pp = psi[1];
            } else if (j == n - 1) {
                a_diag[j] = sub;
                c_diag[j] = 0.0;
                if (P.dom == DOM_PER_EQ) {
                    b_diag[j] = diag_lin + sup;
                    pp = p0;
                } else {
                    double R = P.rmax;
                    double al_bc = (inv_dr - 0.5 / R) / (inv_dr + 0.5 / R);
                    double be_bc = (1.0 / R) / (inv_dr + 0.5 / R);
                    b_diag[j] = diag_lin + sup * al_bc;
                    pp = al_bc * p0 + be_bc;
                }
            } else {
                a_diag[j] = sub;
                b_diag[j] = diag_lin;
                c_diag[j] = sup;
                pp = psi[j + 1];
            }
            double lap = (pp - 2.0 * p0 + pm) * inv_dr2 + w * (pp - pm) * inv_dr;
            double res = lap - 0.75 * geom.Kc * p0 - std::pow(p0, 5) * s5[j] + a2b[j] * pm7 + PI * p0 * phip2[j];
            rhs[j] = -res;
            max_res = std::max(max_res, std::abs(res));
        }
        if (max_res < 1e-11) break;
        cp[0] = c_diag[0] / b_diag[0];
        dp[0] = rhs[0] / b_diag[0];
        for (int j = 1; j < n; ++j) {
            double den = b_diag[j] - a_diag[j] * cp[j - 1];
            if (std::abs(den) < 1e-30 || !std::isfinite(den)) return false;
            cp[j] = (j == n - 1) ? 0.0 : (c_diag[j] / den);
            dp[j] = (rhs[j] - a_diag[j] * dp[j - 1]) / den;
        }
        u[n - 1] = dp[n - 1];
        for (int j = n - 2; j >= 0; --j) u[j] = dp[j] - cp[j] * u[j + 1];
        double step = 1.0;
        for (int j = 0; j < n; ++j) {
            if (!std::isfinite(u[j])) return false;
            if (psi[j] + step * u[j] <= 0.05) step = std::min(step, 0.5 * (psi[j] - 0.05) / std::abs(u[j]));
        }
        double max_du = 0.0;
        for (int j = 0; j < n; ++j) { psi[j] += step * u[j]; max_du = std::max(max_du, std::abs(step * u[j])); }
        if (max_du < 1e-12) break;
    }
    double final_res = 0.0;
    for (int j = 0; j < n; ++j) {
        double w, f; geom.eval(r_arr[j], w, f);
        double p0 = psi[j], pm = (j == 0) ? p0 : psi[j - 1];
        double pp;
        if (j == n - 1) {
            if (P.dom == DOM_PER_EQ) pp = p0;
            else {
                double R = P.rmax;
                pp = ((inv_dr - 0.5 / R) * p0 + 1.0 / R) / (inv_dr + 0.5 / R);
            }
        } else pp = psi[j + 1];
        double lap = (pp - 2.0 * p0 + pm) * inv_dr2 + w * (pp - pm) * inv_dr;
        double res = lap - 0.75 * geom.Kc * p0 - std::pow(p0, 5) * s5[j] + a2b[j] * std::pow(p0, -7) + PI * p0 * phip2[j];
        final_res = std::max(final_res, std::abs(res));
    }
    if (!std::isfinite(final_res) || final_res > 1e-8) return false;
    dpsi_out.resize(n);
    for (int j = 0; j < n; ++j) {
        double pm = (j == 0) ? psi[0] : psi[j - 1];
        double pp = (j == n - 1) ? ((P.dom == DOM_PER_EQ) ? psi[n - 1] : (psi[n - 1] - (psi[n - 1] - 1.0) * dr / P.rmax)) : psi[j + 1];
        dpsi_out[j] = (pp - pm) * (0.5 * inv_dr);
    }
    return true;
}

static bool solve_constraints(const Params &P, InitialData &id) {
    int n = P.nr * P.id_sub;
    double r_end = P.rmax;
    double dr = r_end / n;
    RefGeom geom;
    if (P.dom == DOM_PER_EQ) { geom.Rc = 2.0 * P.rmax / PI; geom.Kc = 1.0 / (geom.Rc * geom.Rc); }
    id.r.resize(n); id.phi.resize(n); id.Pi.resize(n);
    id.psi.assign(n, 1.0); id.K.assign(n, 0.0); id.Aa.assign(n, 0.0);
    for (int j = 0; j < n; ++j) {
        id.r[j] = (j + 0.5) * dr;
        id.phi[j] = phi_profile(id.r[j], P);
        id.Pi[j] = Pi_profile(id.r[j], P);
    }
    double rho_bg = 0.5 * P.Pi_bg * P.Pi_bg + V_pot(P.phi_bg, P);
    id.K_bg = (P.dom == DOM_AF) ? 0.0 : -std::sqrt(24.0 * PI * rho_bg);
    id.Lambda_per = 0.0;
    std::vector<double> psi_tmp, dpsi_tmp;

    auto find_branch_root = [&](int mode, double Lam, const std::vector<double> *Ka,
                                const std::vector<double> *Aa, BranchType br, double &root_out) -> bool {
        std::vector<double> pcs, res;
        std::vector<bool> valid;
        for (int i = 0; i <= 500; ++i) {
            double pc = 0.05 * std::pow(120.0 / 0.05, (double)i / 500.0);
            pcs.push_back(pc);
            double pe, dpe;
            bool ok = shoot_hamiltonian_rk4(pc, r_end, n, geom, P, Ka, Aa, Lam, mode, psi_tmp, dpsi_tmp, pe, dpe);
            valid.push_back(ok);
            res.push_back(ok ? bc_residual(pe, dpe, r_end, P.dom) : 0.0);
        }
        std::vector<std::pair<double, double>> brackets;
        for (size_t i = 0; i + 1 < pcs.size(); ++i) {
            if (valid[i] && valid[i + 1]) {
                if (res[i] == 0.0) brackets.push_back({pcs[i], pcs[i]});
                else if (res[i] * res[i + 1] < 0.0) brackets.push_back({pcs[i], pcs[i + 1]});
            }
        }
        int idx = (br == BR_WEAK) ? 0 : 1;
        if ((int)brackets.size() <= idx) return false;
        double a = brackets[idx].first, b = brackets[idx].second;
        double pe, dpe;
        shoot_hamiltonian_rk4(a, r_end, n, geom, P, Ka, Aa, Lam, mode, psi_tmp, dpsi_tmp, pe, dpe);
        double fa = bc_residual(pe, dpe, r_end, P.dom);
        for (int it = 0; it < 70; ++it) {
            double mid = 0.5 * (a + b);
            bool ok = shoot_hamiltonian_rk4(mid, r_end, n, geom, P, Ka, Aa, Lam, mode, psi_tmp, dpsi_tmp, pe, dpe);
            if (!ok) { b = mid; continue; }
            double fm = bc_residual(pe, dpe, r_end, P.dom);
            if (std::abs(fm) < 1e-12 || std::abs(b - a) < 1e-13 * std::max(1.0, mid)) { root_out = mid; return true; }
            if (fa * fm <= 0.0) b = mid; else { a = mid; fa = fm; }
        }
        root_out = 0.5 * (a + b);
        return true;
    };

    if (P.init_mode == INIT_SPLIT) {
        double V_bg_s = (P.dom == DOM_AF) ? 0.0 : V_pot(P.phi_bg, P);
        if (P.dom == DOM_PER_EQ && P.eps > 0.0) {
            double num = 0.0, den = 0.0;
            for (int j = 0; j < n; ++j) {
                double w, f; geom.eval(id.r[j], w, f);
                num += f * f * P.eps * (V_pot(id.phi[j], P) - V_bg_s);
                den += f * f;
            }
            id.Lambda_per = num / den - 3.0 * geom.Kc / (8.0 * PI);
        }
        if (P.eps == 0.0 && P.dom != DOM_PER_EQ) {
            id.psi_c = 1.0; id.psi.assign(n, 1.0); dpsi_tmp.assign(n, 0.0);
        } else if (P.dom == DOM_PER_EQ && P.eps == 0.0) {
            // Closed S^3 with eps=0: if background V >= 3*Kc/(8*pi), Lambda_per = -3*Kc/(8*pi) gives psi=1;
            // otherwise solve full S^3 Hamiltonian constraint with Lambda_per = 0 so psi curves smoothly!
            if (V_bg_s >= 3.0 * geom.Kc / (8.0 * PI)) {
                id.Lambda_per = -3.0 * geom.Kc / (8.0 * PI);
                id.psi_c = 1.0; id.psi.assign(n, 1.0); dpsi_tmp.assign(n, 0.0);
            } else {
                id.Lambda_per = 0.0;
                double root = 1.0;
                if (!find_branch_root(0, 0.0, nullptr, nullptr, P.branch, root)) { id.ok = false; return false; }
                id.psi_c = root;
                double pe, dpe;
                shoot_hamiltonian_rk4(root, r_end, n, geom, P, nullptr, nullptr, 0.0, 0, id.psi, dpsi_tmp, pe, dpe);
            }
        } else {
            double root = 1.0;
            if (!find_branch_root(0, id.Lambda_per, nullptr, nullptr, P.branch, root)) { id.ok = false; return false; }
            id.psi_c = root;
            double pe, dpe;
            shoot_hamiltonian_rk4(root, r_end, n, geom, P, nullptr, nullptr, id.Lambda_per, 0, id.psi, dpsi_tmp, pe, dpe);
        }
        // Iterate algebraic K (plus optional free shear contribution via A_free!) and momentum constraint quadrature
        id.Aa.assign(n, 0.0);
        for (int it = 0; it < 60; ++it) {
            std::vector<double> K_new(n);
            for (int j = 0; j < n; ++j) {
                double phip = d_phi_profile(id.r[j], P);
                double p4 = id.psi[j] * id.psi[j] * id.psi[j] * id.psi[j];
                double Vv = V_pot(id.phi[j], P);
                double K2 = 24.0 * PI * (Vv - P.eps * (Vv - V_bg_s) + id.Lambda_per)
                          + 12.0 * PI * (phip * phip / p4 + id.Pi[j] * id.Pi[j])
                          + 2.25 * id.Aa[j] * id.Aa[j];
                if (K2 < 0.0) { id.ok = false; return false; }
                K_new[j] = -std::sqrt(K2);
            }
            double max_dK = 0.0;
            for (int j = 0; j < n; ++j) max_dK = std::max(max_dK, std::abs(K_new[j] - id.K[j]));
            id.K = K_new;
            // Build parity-aware 4th-order g = (2/3) K' - 8 pi Pi phi'
            std::vector<double> g_mom(n, 0.0), z_id(n, 0.0), Aa_raw;
            auto getK = [&](int j) {
                if (j < 0) return id.K[-1 - j];
                if (j >= n) return (P.dom == DOM_PER_EQ) ? id.K[2 * n - 1 - j] : (id.K_bg + (id.K[n - 1] - id.K_bg) * std::pow(id.r[n - 1] / ((j + 0.5) * dr), 3));
                return id.K[j];
            };
            for (int j = 0; j < n; ++j) {
                double Kp = (-getK(j + 2) + 8.0 * getK(j + 1) - 8.0 * getK(j - 1) + getK(j - 2)) / (12.0 * dr);
                g_mom[j] = (2.0 / 3.0) * Kp - 8.0 * PI * id.Pi[j] * d_phi_profile(id.r[j], P);
                z_id[j] = std::log(id.psi[j]);
            }
            // Monotone overflow-proof Gauss-Legendre quadrature for A_a
            double max_dA = 0.0;
            integrate_Aa_gl(g_mom, z_id, id.r, geom, n, dr, Aa_raw);
            for (int j = 0; j < n; ++j) {
                double Av = Aa_raw[j];
                max_dA = std::max(max_dA, std::abs(Av - id.Aa[j]));
                id.Aa[j] = 0.5 * id.Aa[j] + 0.5 * Av;
            }
            if (it >= 3 && max_dK < 1e-11 && max_dA < 1e-11) break;
        }
    } else {
        // INIT_SHEAR (exact fixed-K CTTK-style decoupled shear perturbation):
        // Step 1: Solve baseline INIT_SPLIT (psi0, K0, Aa0) so A0 = 0 matches INIT_SPLIT identically.
        id.Lambda_per = 0.0;
        double V_bg_s = (P.dom == DOM_AF) ? 0.0 : V_pot(P.phi_bg, P);
        if (P.dom == DOM_PER_EQ) {
            double num = 0.0, den = 0.0;
            for (int j = 0; j < n; ++j) {
                double w, f; geom.eval(id.r[j], w, f);
                num += f * f * P.eps * (V_pot(id.phi[j], P) - V_bg_s);
                den += f * f;
            }
            id.Lambda_per = (P.eps > 0.0 || V_bg_s >= 3.0 * geom.Kc / (8.0 * PI)) ? (num / den - 3.0 * geom.Kc / (8.0 * PI)) : 0.0;
        }
        if (P.eps == 0.0 && (P.dom != DOM_PER_EQ || V_bg_s >= 3.0 * geom.Kc / (8.0 * PI))) {
            id.psi_c = 1.0; id.psi.assign(n, 1.0); dpsi_tmp.assign(n, 0.0);
        } else {
            double root = 1.0;
            if (!find_branch_root(0, id.Lambda_per, nullptr, nullptr, P.branch, root)) { id.ok = false; return false; }
            id.psi_c = root;
            double pe, dpe;
            shoot_hamiltonian_rk4(root, r_end, n, geom, P, nullptr, nullptr, id.Lambda_per, 0, id.psi, dpsi_tmp, pe, dpe);
        }
        auto getK = [&](int j) {
            if (j < 0) return id.K[-1 - j];
            if (j >= n) return (P.dom == DOM_PER_EQ) ? id.K[2 * n - 1 - j] : (id.K_bg + (id.K[n - 1] - id.K_bg) * std::pow(id.r[n - 1] / ((j + 0.5) * dr), 3));
            return id.K[j];
        };
        id.Aa.assign(n, 0.0);
        bool base_ok = false;
        for (int it = 0; it < 80; ++it) {
            std::vector<double> K_new(n), g_mom(n, 0.0), z_id(n, 0.0), Aa_raw;
            double max_dK = 0.0;
            for (int j = 0; j < n; ++j) {
                double phip = d_phi_profile(id.r[j], P);
                double p4 = std::pow(id.psi[j], 4);
                double Vv = V_pot(id.phi[j], P);
                double K2_b = 24.0 * PI * (Vv - P.eps * (Vv - V_bg_s) + id.Lambda_per)
                            + 12.0 * PI * (phip * phip / p4 + id.Pi[j] * id.Pi[j])
                            + 2.25 * id.Aa[j] * id.Aa[j];
                if (K2_b < 0.0) { id.ok = false; return false; }
                K_new[j] = -std::sqrt(K2_b);
                max_dK = std::max(max_dK, std::abs(K_new[j] - id.K[j]));
            }
            id.K = K_new;
            for (int j = 0; j < n; ++j) {
                double Kp = (-getK(j + 2) + 8.0 * getK(j + 1) - 8.0 * getK(j - 1) + getK(j - 2)) / (12.0 * dr);
                g_mom[j] = (2.0 / 3.0) * Kp - 8.0 * PI * id.Pi[j] * d_phi_profile(id.r[j], P);
                z_id[j] = std::log(id.psi[j]);
            }
            integrate_Aa_gl(g_mom, z_id, id.r, geom, n, dr, Aa_raw);
            double max_dA = 0.0;
            for (int j = 0; j < n; ++j) {
                max_dA = std::max(max_dA, std::abs(Aa_raw[j] - id.Aa[j]));
                id.Aa[j] = 0.5 * id.Aa[j] + 0.5 * Aa_raw[j];
            }
            if (it >= 4 && max_dK < 1e-11 && max_dA < 1e-11) { base_ok = true; break; }
        }
        if (!base_ok) { id.ok = false; return false; }
        // Step 2: Add strictly psi-independent smooth localized shear-generating dK_sh(r) to fixed K(r).
        // Zero at r=0 and r->inf (and dK_sh(L)=dK_sh'(L)=0 on PER_EQ via cos^2 taper).
        if (std::abs(P.A0) >= 1e-14) {
            for (int j = 0; j < n; ++j) {
                double dK_sh = 3.0 * Aa_profile(id.r[j], P);
                id.K[j] += dK_sh;
                if (id.K[j] >= -1e-6 && P.dom != DOM_AF) { id.ok = false; return false; }
            }
            // Exact York-scaled coupled fixed-K iteration:
            //   Abar = psi^6 * A_a(psi, K)  <->  solve_ly_newton(psi, K, Abar)
            bool shear_ok = false;
            std::vector<double> Abar(n, 0.0);
            for (int j = 0; j < n; ++j) Abar[j] = id.Aa[j] * std::pow(id.psi[j], 6);
            for (int it = 0; it < 120; ++it) {
                std::vector<double> g_mom(n, 0.0), z_id(n, 0.0), Aa_raw, Abar_new(n, 0.0);
                for (int j = 0; j < n; ++j) {
                    double Kp = (-getK(j + 2) + 8.0 * getK(j + 1) - 8.0 * getK(j - 1) + getK(j - 2)) / (12.0 * dr);
                    g_mom[j] = (2.0 / 3.0) * Kp - 8.0 * PI * id.Pi[j] * d_phi_profile(id.r[j], P);
                    z_id[j] = std::log(id.psi[j]);
                }
                integrate_Aa_gl(g_mom, z_id, id.r, geom, n, dr, Aa_raw);
                double max_dAbar = 0.0;
                for (int j = 0; j < n; ++j) {
                    Abar_new[j] = Aa_raw[j] * std::pow(id.psi[j], 6);
                    max_dAbar = std::max(max_dAbar, std::abs(Abar_new[j] - Abar[j]));
                    Abar[j] = 0.5 * Abar[j] + 0.5 * Abar_new[j];
                }
                std::vector<double> psi_prev = id.psi;
                if (!solve_ly_newton(id.psi, dpsi_tmp, id.K, Abar, id.r, n, dr, geom, P)) { id.ok = false; return false; }
                double max_dpsi = 0.0;
                for (int j = 0; j < n; ++j) max_dpsi = std::max(max_dpsi, std::abs(id.psi[j] - psi_prev[j]));
                if (max_dpsi > 100.0 || !std::isfinite(max_dpsi)) { id.ok = false; return false; }
                id.psi_c = id.psi[0];
                if (it >= 2 && max_dpsi < 1e-10 && max_dAbar < 1e-10) { shear_ok = true; break; }
            }
            if (!shear_ok) { id.ok = false; return false; }
            std::vector<double> g_mom(n, 0.0), z_id(n, 0.0);
            for (int j = 0; j < n; ++j) {
                double Kp = (-getK(j + 2) + 8.0 * getK(j + 1) - 8.0 * getK(j - 1) + getK(j - 2)) / (12.0 * dr);
                g_mom[j] = (2.0 / 3.0) * Kp - 8.0 * PI * id.Pi[j] * d_phi_profile(id.r[j], P);
                z_id[j] = std::log(id.psi[j]);
            }
            integrate_Aa_gl(g_mom, z_id, id.r, geom, n, dr, id.Aa);
        }
    }

    // Exact parity-aware initial data diagnostics
    auto getPsi = [&](int j) {
        if (j < 0) return id.psi[-1 - j];
        if (j >= n) return (P.dom == DOM_PER_EQ) ? id.psi[2 * n - 1 - j] : (1.0 + (id.psi[n - 1] - 1.0) * id.r[n - 1] / ((j + 0.5) * dr));
        return id.psi[j];
    };
    auto getK = [&](int j) {
        if (j < 0) return id.K[-1 - j];
        if (j >= n) return (P.dom == DOM_PER_EQ) ? id.K[2 * n - 1 - j] : (id.K_bg + (id.K[n - 1] - id.K_bg) * std::pow(id.r[n - 1] / ((j + 0.5) * dr), 3));
        return id.K[j];
    };
    auto getA = [&](int j) {
        if (j < 0) return id.Aa[-1 - j];
        if (j >= n) return (P.dom == DOM_PER_EQ) ? id.Aa[2 * n - 1 - j] : id.Aa[n - 1] * std::pow(id.r[n - 1] / ((j + 0.5) * dr), 3);
        return id.Aa[j];
    };

    std::vector<double> R3_arr(n, 0.0);
    double sig_prop = 0.0, prev_R = 0.0, min_slope = 1e9;
    for (int j = 0; j < n; ++j) {
        double rj = id.r[j];
        double p = id.psi[j], dp = dpsi_tmp[j], p4 = p * p * p * p;
        double w, f; geom.eval(rj, w, f);
        double r_lo_c = j * dr, r_hi_c = (j + 1) * dr;
        if (r_hi_c <= P.sigma) sig_prop += p * p * dr;
        else if (r_lo_c < P.sigma) sig_prop += p * p * (P.sigma - r_lo_c);
        double R_ar = p * p * f;
        if (j > 0) {
            double sl = (R_ar - prev_R) / dr;
            min_slope = std::min(min_slope, sl);
            if (sl < 0.0) id.has_throat = true;
        }
        prev_R = R_ar;
        if (std::abs(rj - P.sigma) <= 0.5 * dr) {
            double fp = (geom.Kc == 0.0) ? 1.0 : std::cos(rj / geom.Rc);
            double dR = 2.0 * p * dp * f + p * p * fp;
            id.M_MS_sigma = 0.5 * R_ar * (1.0 - (dR * dR) / p4 + std::pow(R_ar * id.K[j] / 3.0, 2));
        }
        double d2p = (-getPsi(j + 2) + 16 * getPsi(j + 1) - 30 * p + 16 * getPsi(j - 1) - getPsi(j - 2)) / (12.0 * dr * dr);
        double R3 = (6.0 * geom.Kc * p - 8.0 * (d2p + 2.0 * w * dp)) / (p4 * p);
        R3_arr[j] = R3;
        if (std::abs(R3) > id.R3_peak) { id.R3_peak = std::abs(R3); id.r_R3_peak = rj; }
        double omK = std::max(1e-30, (2.0 / 3.0) * id.K[j] * id.K[j]);
        id.omega_A_peak = std::max(id.omega_A_peak, 1.5 * id.Aa[j] * id.Aa[j] / omK);
        double phip = d_phi_profile(rj, P);
        double rho = 0.5 * (id.Pi[j] * id.Pi[j] + phip * phip / p4) + V_pot(id.phi[j], P);
        if (j < n - 3) {
            id.max_H = std::max(id.max_H, std::abs(R3 + (2.0 / 3.0) * id.K[j] * id.K[j] - 1.5 * id.Aa[j] * id.Aa[j] - 16.0 * PI * rho));
            double Ap = (-getA(j + 2) + 8 * getA(j + 1) - 8 * getA(j - 1) + getA(j - 2)) / (12.0 * dr);
            double Kp = (-getK(j + 2) + 8 * getK(j + 1) - 8 * getK(j - 1) + getK(j - 2)) / (12.0 * dr);
            id.max_M = std::max(id.max_M, std::abs(Ap + 6.0 * (dp / p) * id.Aa[j] + 3.0 * w * id.Aa[j] - (2.0 / 3.0) * Kp + 8.0 * PI * id.Pi[j] * phip));
        }
    }
    id.sigma_prop = sig_prop;
    id.R_areal_min_slope = min_slope;
    double thresh = std::max(0.5 * id.R3_peak, 1.0);
    for (int j = 0; j < n; ++j) if (std::abs(R3_arr[j]) >= thresh) id.r_hc_max = id.r[j];
    id.ok = true;
    return true;
}

struct Grid {
    int nr, nt;
    double dr;
    std::vector<double> r, data, Aa, beta;
    Grid(int nr_, double rmax_) : nr(nr_), nt(nr_ + 2 * NG), dr(rmax_ / nr_), r(nt), data(NVAR * nt, 0.0), Aa(nt, 0.0), beta(nt, 0.0) {
        for (int i = 0; i < nt; ++i) r[i] = (i - NG + 0.5) * dr;
    }
    inline double *ptr(int v) { return &data[v * nt]; }
    inline const double *ptr(int v) const { return &data[v * nt]; }
};

static void fill_ghosts(Grid &g, const Params &P, const BgState &bg) {
    int nr = g.nr;
    for (int v = 0; v < NVAR; ++v) {
        double *u = g.ptr(v);
        for (int k = 0; k < NG; ++k) u[NG - 1 - k] = u[NG + k]; // all 5 fields are even at r=0!
        if (P.dom == DOM_PER_EQ) {
            for (int k = 0; k < NG; ++k) u[NG + nr + k] = u[NG + nr - 1 - k]; // all 5 even at S^3 equator!
        } else {
            double u_bg = (v == ZETA) ? bg.z : (v == AL) ? 1.0 : (v == K_TR) ? bg.K : (v == PHI) ? bg.phi : bg.Pi;
            int j = NG + nr - 1;
            double d1 = u[j] - u_bg, d2 = u[j - 1] - u_bg, d3 = u[j - 2] - u_bg;
            for (int k = 0; k < NG; ++k) {
                double s = (double)(k + 1);
                u[NG + nr + k] = u_bg + 0.5 * (s + 1) * (s + 2) * d1 - s * (s + 2) * d2 + 0.5 * s * (s + 1) * d3;
            }
        }
    }
}

// Compute exact A_a (from momentum constraint) and exact beta^r (isotropic shift condition)
static void solve_constraints_step(Grid &g, const Params &P, const RefGeom &geom) {
    int nr = g.nr;
    double dr = g.dr, inv_dr = 1.0 / dr;
    const double *z = g.ptr(ZETA), *K = g.ptr(K_TR), *al = g.ptr(AL), *phi = g.ptr(PHI), *Pi = g.ptr(PI_F);
    std::vector<double> g_mom(nr, 0.0), z_arr(nr, 0.0), r_int(nr, 0.0), Aa_out;
    for (int j = 0; j < nr; ++j) {
        int i = NG + j;
        double Kp = d1_4(K, i, inv_dr);
        double pp = d1_4(phi, i, inv_dr);
        g_mom[j] = (2.0 / 3.0) * Kp - 8.0 * PI * Pi[i] * pp;
        z_arr[j] = z[i];
        r_int[j] = g.r[i];
    }
    integrate_Aa_gl(g_mom, z_arr, r_int, geom, nr, dr, Aa_out);
    for (int j = 0; j < nr; ++j) g.Aa[NG + j] = Aa_out[j];
    // Solve beta^r = -f(r) * int_r^{rmax} (3 * alpha * A_a) / (2 * f) dr'
    std::vector<double> rhs_B(nr, 0.0);
    for (int j = 0; j < nr; ++j) {
        int i = NG + j;
        double w, f; geom.eval(g.r[i], w, f);
        rhs_B[j] = 1.5 * al[i] * g.Aa[i] / f;
    }
    if (P.shift_from_zero) {
        double I = 0.0;
        for (int j = 0; j < nr; ++j) {
            if (j == 0) I = rhs_B[0] * (0.5 * dr) / 2.0; // rhs_B ~ r near r=0
            else I += 0.5 * (rhs_B[j - 1] + rhs_B[j]) * dr;
            int i = NG + j;
            double w, f; geom.eval(g.r[i], w, f);
            g.beta[i] = f * I;
        }
    } else {
        double I = 0.0;
        for (int j = nr - 1; j >= 0; --j) {
            if (j == nr - 1) I = rhs_B[nr - 1] * (0.5 * dr);
            else if (j == nr - 2) I += 0.5 * (rhs_B[nr - 1] + rhs_B[nr - 2]) * dr;
            else I += (dr / 12.0) * (5.0 * rhs_B[j] + 8.0 * rhs_B[j + 1] - rhs_B[j + 2]);
            int i = NG + j;
            double w, f; geom.eval(g.r[i], w, f);
            g.beta[i] = -f * I;
        }
    }
    // Ghost parity for diagnostics (Aa even, beta odd)
    for (int k = 0; k < NG; ++k) {
        g.Aa[NG - 1 - k] = g.Aa[NG + k];
        g.beta[NG - 1 - k] = -g.beta[NG + k];
        if (P.dom == DOM_PER_EQ) {
            g.Aa[NG + nr + k] = g.Aa[NG + nr - 1 - k];
            g.beta[NG + nr + k] = -g.beta[NG + nr - 1 - k];
        } else {
            g.Aa[NG + nr + k] = g.Aa[NG + nr - 1];
            g.beta[NG + nr + k] = 0.0;
        }
    }
}

static void compute_rhs(Grid &g, Grid &rhs, const Params &P, const RefGeom &geom, const BgState &bg, const BgState &dbg) {
    solve_constraints_step(g, P, geom);
    int nr = g.nr, i_end = NG + nr;
    double dr = g.dr, inv_dr = 1.0 / dr, inv_dr2 = inv_dr * inv_dr;
    const double *z = g.ptr(ZETA), *K = g.ptr(K_TR), *al = g.ptr(AL), *phi = g.ptr(PHI), *Pi = g.ptr(PI_F);
    double *dz = rhs.ptr(ZETA), *dK = rhs.ptr(K_TR), *dal = rhs.ptr(AL), *dphi = rhs.ptr(PHI), *dPi = rhs.ptr(PI_F);

    for (int i = NG; i < i_end; ++i) {
        double w, f; geom.eval(g.r[i], w, f);
        double zv = z[i], Kv = K[i], alv = std::max(1e-6, al[i]), pv = phi[i], Piv = Pi[i];
        double Av = g.Aa[i], bv = g.beta[i];
        double em4z = std::exp(-4.0 * zv);

        double zp = d1_4(z, i, inv_dr), Kp = d1_4(K, i, inv_dr);
        double alp = d1_4(al, i, inv_dr), alpp = d2_4(al, i, inv_dr2);
        double pp = d1_4(phi, i, inv_dr), ppp = d2_4(phi, i, inv_dr2);
        double Pip = d1_4(Pi, i, inv_dr);

        double Vv = V_pot(pv, P), dVv = dV_pot(pv, P);
        double rho = 0.5 * (Piv * Piv + em4z * pp * pp) + Vv;
        double lap_al_bar = alpp + 2.0 * (w + zp) * alp;
        double lap_phi_bar = ppp + 2.0 * (w + zp) * pp;

        dz[i]   = bv * zp + 0.5 * w * bv + 0.25 * alv * Av - (1.0 / 6.0) * alv * Kv;
        dK[i]   = bv * Kp - em4z * lap_al_bar + alv * (1.5 * Av * Av + Kv * Kv / 3.0 + 8.0 * PI * (Piv * Piv - Vv));
        dal[i]  = P.use_const_lap ? 0.0 : (bv * alp - P.lapse_c * alv * std::exp(-alv) * (Kv + std::sqrt(24.0 * PI * std::max(0.0, rho))));
        dphi[i] = bv * pp + alv * Piv;
        dPi[i]  = bv * Pip + alv * (Kv * Piv + em4z * lap_phi_bar - dVv) + em4z * alp * pp;

        // Untapered 6th-order Kreiss-Oliger dissipation (safe with monotone integrate_Aa_gl!)
        double ke = P.ko_eps;
        dz[i]   += ke * ko_6(z, i, inv_dr);
        dK[i]   += ke * ko_6(K, i, inv_dr);
        dal[i]  += ke * ko_6(al, i, inv_dr);
        dphi[i] += ke * ko_6(phi, i, inv_dr);
        dPi[i]  += ke * ko_6(Pi, i, inv_dr);
    }

    if (P.dom != DOM_PER_EQ) {
        double bg_val[NVAR] = {bg.z, bg.K, 1.0, bg.phi, bg.Pi};
        double bg_dot[NVAR] = {dbg.z, dbg.K, 0.0, dbg.phi, dbg.Pi};
        for (int i = i_end - 2; i < i_end; ++i) {
            double rv = g.r[i];
            double c_loc = std::max(1e-6, al[i]) * std::exp(-2.0 * z[i]);
            for (int v = 0; v < NVAR; ++v) {
                const double *u = g.ptr(v);
                double ux = (3.0 * u[i] - 4.0 * u[i - 1] + u[i - 2]) * (0.5 * inv_dr);
                rhs.ptr(v)[i] = bg_dot[v] - c_loc * (ux + (u[i] - bg_val[v]) / rv);
            }
        }
    }
}

struct StepDiag {
    double N_c = 0.0, tau_c = 0.0, phi_c = 0.0, Pi_c = 0.0, K_c = 0.0, al_c = 1.0, al_min = 1.0;
    double w_c = 0.0, dd_a_c = 0.0, N_extrap = 0.0;
    double r_H = 0.0, R_H = 0.0, omV_min_H = 0.0;
    bool has_cosmo_h = false, has_bh_h = false, inflating_now = false;
    double r_bh = 0.0;
    double H_l2 = 0.0, H_linf = 0.0, M_l2 = 0.0, M_linf = 0.0;
    double max_Aa = 0.0, max_beta = 0.0;
};

static StepDiag compute_diag(Grid &g, const Params &P, const RefGeom &geom, double z0_c, double tau_c, double N_prop_c, double t_cur) {
    solve_constraints_step(g, P, geom);
    StepDiag d;
    int nr = g.nr;
    double dr = g.dr, inv_dr = 1.0 / dr, inv_dr2 = inv_dr * inv_dr;
    const double *z = g.ptr(ZETA), *K = g.ptr(K_TR), *al = g.ptr(AL), *phi = g.ptr(PHI), *Pi = g.ptr(PI_F);
    auto at0 = [&](const double *u) { return (9.0 * u[NG] - u[NG + 1]) / 8.0; };
    (void)z0_c;
    d.N_c = N_prop_c;
    d.tau_c = tau_c;
    d.phi_c = at0(phi);
    d.Pi_c = at0(Pi);
    d.K_c = at0(K);
    d.al_c = at0(al);
    double Vc = V_pot(d.phi_c, P);
    double rhoc = 0.5 * d.Pi_c * d.Pi_c + Vc;
    double pc = 0.5 * d.Pi_c * d.Pi_c - Vc;
    d.w_c = (rhoc > 1e-30) ? (pc / rhoc) : 0.0;
    d.dd_a_c = -(4.0 * PI / 3.0) * (rhoc + 3.0 * pc);
    d.N_extrap = d.N_c + flrw_efolds_from(d.phi_c, d.Pi_c, P);

    double sumH2 = 0.0, sumM2 = 0.0; int cnt = 0;
    d.al_min = 1e9;
    std::vector<double> omV_r(nr, 0.0), tin(nr, 0.0), tout(nr, 0.0), Rar(nr, 0.0), ddloc(nr, 0.0);
    for (int j = 0; j < nr; ++j) {
        int i = NG + j;
        double w, f; geom.eval(g.r[i], w, f);
        double zv = z[i], Kv = K[i], Av = g.Aa[i], pv = phi[i], Piv = Pi[i];
        double em4z = std::exp(-4.0 * zv);
        double zp = d1_4(z, i, inv_dr), zpp = d2_4(z, i, inv_dr2);
        double Kp = d1_4(K, i, inv_dr), pp = d1_4(phi, i, inv_dr);
        double Ap = d1_4(g.Aa.data(), i, inv_dr);
        d.al_min = std::min(d.al_min, al[i]);
        d.max_Aa = std::max(d.max_Aa, std::abs(Av));
        d.max_beta = std::max(d.max_beta, std::abs(g.beta[i]));

        double R_phys = em4z * (6.0 * geom.Kc - 8.0 * (zpp + 2.0 * w * zp + zp * zp));
        double grad2 = em4z * pp * pp;
        double Vv = V_pot(pv, P);
        double rho = 0.5 * (Piv * Piv + grad2) + Vv;
        // Exclude outer Sommerfeld boundary layer (causally influenced by rmax) for AF/FLRW norms
        bool in_interior = (P.dom == DOM_PER_EQ) ? (j < nr - 3) : (g.r[i] < P.rmax - t_cur - 2.0);
        if (in_interior) {
            double Hr = R_phys + (2.0 / 3.0) * Kv * Kv - 1.5 * Av * Av - 16.0 * PI * rho;
            double Mr = Ap + 6.0 * zp * Av + 3.0 * w * Av - (2.0 / 3.0) * Kp + 8.0 * PI * Piv * pp;
            sumH2 += Hr * Hr; sumM2 += Mr * Mr;
            d.H_linf = std::max(d.H_linf, std::abs(Hr));
            d.M_linf = std::max(d.M_linf, std::abs(Mr));
            cnt++;
        }
        double omK = std::max(1e-30, (2.0 / 3.0) * Kv * Kv);
        double l1 = std::abs(1.5 * Av * Av / omK) + std::abs(-R_phys / omK)
                  + std::abs(8.0 * PI * grad2 / omK) + std::abs(8.0 * PI * Piv * Piv / omK)
                  + std::abs(16.0 * PI * Vv / omK);
        omV_r[j] = (l1 > 1e-30) ? ((16.0 * PI * Vv / omK) / l1) : 0.0;
        ddloc[j] = 8.0 * PI * (Vv - Piv * Piv) - 1.5 * Av * Av;

        double sp = (4.0 * zp + 2.0 * w) * std::exp(-2.0 * zv);
        double kt = 2.0 * (-0.5 * Av + Kv / 3.0);
        tin[j]  = (-sp - kt) / std::sqrt(2.0);
        tout[j] = (+sp - kt) / std::sqrt(2.0);
        Rar[j] = std::exp(2.0 * zv) * f;
    }
    d.H_l2 = (cnt > 0) ? std::sqrt(sumH2 / cnt) : 0.0;
    d.M_l2 = (cnt > 0) ? std::sqrt(sumM2 / cnt) : 0.0;
    for (int j = 0; j + 1 < nr; ++j) {
        if (tin[j] <= 0.0 && tin[j + 1] > 0.0) {
            double fr = -tin[j] / (tin[j + 1] - tin[j]);
            d.r_H = g.r[NG + j] + fr * dr;
            d.R_H = Rar[j] + fr * (Rar[j + 1] - Rar[j]);
            d.has_cosmo_h = true; break;
        }
    }
    for (int j = 0; j < nr; ++j) if (tout[j] < 0.0) { d.has_bh_h = true; d.r_bh = g.r[NG + j]; break; }
    if (d.K_c < 0.0) {
        if (d.has_cosmo_h) {
            double mr = 1e9; bool ok_a = true;
            for (int j = 0; j < nr && g.r[NG + j] <= std::max(d.r_H, g.r[NG]); ++j) { mr = std::min(mr, omV_r[j]); if (ddloc[j] <= 0.0) ok_a = false; }
            d.omV_min_H = (mr < 1e8) ? mr : omV_r[0];
            if (d.omV_min_H >= 0.9 && ok_a) d.inflating_now = true;
        } else {
            // Once r_H drops below grid spacing r_0 = dr/2, check innermost cell (still resolves center!)
            d.omV_min_H = omV_r[0];
            if (omV_r[0] >= 0.9 && ddloc[0] > 0.0) d.inflating_now = true;
        }
    }
    return d;
}

static inline void interp_cb(const Grid &g, double rv, double &c_loc, double &b_loc) {
    double u = rv / g.dr - 0.5;
    if (u < 0.0) u = 0.0;
    if (u > g.nr - 1.0001) u = g.nr - 1.0001;
    int j = (int)u; double fr = u - j;
    int i0 = NG + j, i1 = i0 + 1;
    double c0 = std::max(1e-6, g.ptr(AL)[i0]) * std::exp(-2.0 * g.ptr(ZETA)[i0]);
    double c1 = std::max(1e-6, g.ptr(AL)[i1]) * std::exp(-2.0 * g.ptr(ZETA)[i1]);
    c_loc = (1.0 - fr) * c0 + fr * c1;
    b_loc = (1.0 - fr) * g.beta[i0] + fr * g.beta[i1];
}

static Params parse_args(int argc, char **argv) {
    Params P;
    for (int i = 1; i < argc; ++i) {
        std::string k = argv[i];
        auto need = [&](int idx) { if (idx >= argc) { std::cerr << "Missing arg\n"; std::exit(1); } return std::string(argv[idx]); };
        if (k == "--dom") { std::string v = need(++i); P.dom = (v == "FLRW") ? DOM_FLRW : (v == "PER_EQ") ? DOM_PER_EQ : DOM_AF; }
        else if (k == "--pot") { P.pot = (need(++i) == "star") ? POT_STAR : POT_QUAD; }
        else if (k == "--init") { P.init_mode = (need(++i) == "shear") ? INIT_SHEAR : INIT_SPLIT; }
        else if (k == "--branch") { P.branch = (need(++i) == "strong") ? BR_STRONG : BR_WEAK; }
        else if (k == "--prof_mode") {
            std::string v = need(++i);
            P.prof_mode = (v == "additive") ? PROF_ADDITIVE : (v == "lp_raw") ? PROF_LP_RAW : PROF_LP;
        }
        else if (k == "--prof_p") P.prof_p = std::stod(need(++i));
        else if (k == "--per_norm") P.per_norm = std::stoi(need(++i));
        else if (k == "--nr") P.nr = std::stoi(need(++i));
        else if (k == "--rmax") P.rmax = std::stod(need(++i));
        else if (k == "--tmax") P.t_max = std::stod(need(++i));
        else if (k == "--cfl") P.cfl = std::stod(need(++i));
        else if (k == "--ko") P.ko_eps = std::stod(need(++i));
        else if (k == "--m") P.m = std::stod(need(++i));
        else if (k == "--phi0") P.phi0 = std::stod(need(++i));
        else if (k == "--phi_bg") P.phi_bg = std::stod(need(++i));
        else if (k == "--Pi_bg") P.Pi_bg = std::stod(need(++i));
        else if (k == "--sigma") P.sigma = std::stod(need(++i));
        else if (k == "--eps") P.eps = std::stod(need(++i));
        else if (k == "--Pi0") P.Pi0 = std::stod(need(++i));
        else if (k == "--A0") P.A0 = std::stod(need(++i));
        else if (k == "--id_sub") P.id_sub = std::stoi(need(++i));
        else if (k == "--id_only") P.id_only = true;
        else if (k == "--const_lap") P.use_const_lap = true;
        else if (k == "--shift_from_zero") P.shift_from_zero = true;
        else if (k == "--stop_on_infl") P.stop_on_infl = std::stoi(need(++i));
        else if (k == "--min_infl_tau") P.min_infl_tau = std::stod(need(++i));
        else if (k == "--check_every") P.check_every = std::stoi(need(++i));
        else if (k == "--trace") P.trace_file = need(++i);
        else if (k == "--snap") P.snap_file = need(++i);
        else if (k == "--snap_t") P.snap_t = std::stod(need(++i));
        else if (k == "--ray_file") P.ray_file = need(++i);
        else { std::cerr << "Unknown arg: " << k << "\n"; std::exit(1); }
    }
    if (P.pot == POT_STAR) {
        P.gam_star = std::sqrt(16.0 * PI / 3.0);
        double d = 1.0 - std::exp(-P.gam_star * P.phi0);
        P.V0_star = (3.0 / (8.0 * PI)) / (d * d);
    }
    return P;
}

int main(int argc, char **argv) {
    Params P = parse_args(argc, argv);
    RefGeom geom;
    if (P.dom == DOM_PER_EQ) { geom.Rc = 2.0 * P.rmax / PI; geom.Kc = 1.0 / (geom.Rc * geom.Rc); }

    InitialData id;
    if (!solve_constraints(P, id)) {
        std::cout << "{\"ok\":false,\"reason\":\"no_constraint_solution\"}\n";
        return 0;
    }
    if (P.id_only) {
        std::cout << std::setprecision(10)
                  << "{\"ok\":true,\"psi_c\":" << id.psi_c << ",\"sigma_prop\":" << id.sigma_prop
                  << ",\"M_MS_sigma\":" << id.M_MS_sigma << ",\"has_throat\":" << (id.has_throat ? "true" : "false")
                  << ",\"R_areal_min_slope\":" << id.R_areal_min_slope
                  << ",\"max_H\":" << id.max_H << ",\"max_M\":" << id.max_M
                  << ",\"R3_peak\":" << id.R3_peak << ",\"r_R3_peak\":" << id.r_R3_peak
                  << ",\"r_hc_max\":" << id.r_hc_max << ",\"omega_A_peak\":" << id.omega_A_peak
                  << ",\"Lambda_per\":" << id.Lambda_per << "}\n";
        return 0;
    }

    Grid g(P.nr, P.rmax);
    for (int j = 0; j < P.nr; ++j) {
        int i = NG + j;
        double psi_a = 0, K_a = 0, p_a = 0, pi_a = 0;
        for (int s = 0; s < P.id_sub; ++s) {
            int k = j * P.id_sub + s;
            psi_a += id.psi[k]; K_a += id.K[k]; p_a += id.phi[k]; pi_a += id.Pi[k];
        }
        double inv = 1.0 / P.id_sub;
        g.ptr(ZETA)[i] = std::log(psi_a * inv);
        g.ptr(K_TR)[i] = K_a * inv;
        g.ptr(AL)[i] = 1.0;
        g.ptr(PHI)[i] = p_a * inv;
        g.ptr(PI_F)[i] = pi_a * inv;
    }
    BgState bg{0.0, id.K_bg, P.phi_bg, P.Pi_bg};
    fill_ghosts(g, P, bg);

    double z0_c = (9.0 * g.ptr(ZETA)[NG] - g.ptr(ZETA)[NG + 1]) / 8.0;
    double tau_c = 0.0, N_prop_c = 0.0, t = 0.0, dt = P.cfl * g.dr;

    // Causal null rays: dr/dt = +-alpha*e^{-2z} - beta^r
    double r_in_pk = id.r_R3_peak, r_out_pk = id.r_R3_peak, r_in_hcb = id.r_hc_max;
    double r_out_0 = 0.0, r_in_bdry = P.rmax;
    bool hc_reached_origin = (id.r_R3_peak <= 0.5 * g.dr);
    bool bdry_reached_origin = false, hc_entered_infl_horizon = false, hcb_entered_infl_horizon = false;
    double t_hc_hits_origin = hc_reached_origin ? 0.0 : -1.0, t_bdry_hits_origin = -1.0;

    std::ofstream ftrace, fray;
    if (!P.trace_file.empty()) {
        ftrace.open(P.trace_file);
        ftrace << "t,tau_c,N_c,N_extrap,phi_c,Pi_c,K_c,al_c,al_min,w_c,dd_a_c,r_H,R_H,omV_min_H,has_bh,infl,H_l2,H_linf,M_l2,M_linf,r_in_pk,r_out_0,r_in_bdry\n";
    }
    if (!P.ray_file.empty()) {
        fray.open(P.ray_file);
        fray << "t,r_in_pk,r_out_pk,r_in_hcb,r_out_0,r_in_bdry\n";
    }

    Grid k1(P.nr, P.rmax), k2(P.nr, P.rmax), k3(P.nr, P.rmax), k4(P.nr, P.rmax), tmp(P.nr, P.rmax);
    StepDiag last_d = compute_diag(g, P, geom, z0_c, tau_c, N_prop_c, t);
    double t0_H_l2 = last_d.H_l2, t0_M_l2 = last_d.M_l2;
    double max_H_l2 = last_d.H_l2, max_M_l2 = last_d.M_l2, max_H_linf = last_d.H_linf, max_M_linf = last_d.M_linf;
    double min_al = 1.0, max_beta_ev = last_d.max_beta, max_Aa_ev = last_d.max_Aa;
    bool infl_confirmed = false, ever_bh = false, blew_up = false, snap_done = false;
    double infl_since_tau = -1.0, infl_N_extrap = 0.0;

    auto record = [&](const StepDiag &d) {
        if (ftrace.is_open()) {
            ftrace << std::setprecision(10) << t << "," << d.tau_c << "," << d.N_c << "," << d.N_extrap << ","
                   << d.phi_c << "," << d.Pi_c << "," << d.K_c << "," << d.al_c << "," << d.al_min << ","
                   << d.w_c << "," << d.dd_a_c << "," << d.r_H << "," << d.R_H << "," << d.omV_min_H << ","
                   << (d.has_bh_h ? 1 : 0) << "," << (d.inflating_now ? 1 : 0) << "," << d.H_l2 << ","
                   << d.H_linf << "," << d.M_l2 << "," << d.M_linf << ","
                   << r_in_pk << "," << r_out_0 << "," << r_in_bdry << "\n";
        }
        if (fray.is_open()) {
            fray << std::setprecision(10) << t << "," << r_in_pk << "," << r_out_pk << ","
                 << r_in_hcb << "," << r_out_0 << "," << r_in_bdry << "\n";
        }
    };
    record(last_d);

    int max_steps = (int)std::ceil(P.t_max / dt) * 4 + 200;
    for (int step = 1; step <= max_steps && t < P.t_max - 1e-12; ++step) {
        double max_spd = 1.0;
        for (int j = 0; j < P.nr; ++j) {
            int i = NG + j;
            double cl = std::max(1e-6, g.ptr(AL)[i]) * std::exp(-2.0 * g.ptr(ZETA)[i]);
            max_spd = std::max(max_spd, cl + std::abs(g.beta[i]));
        }
        double h = std::min({dt, 0.4 * g.dr / max_spd, P.t_max - t});

        BgState dbg1 = flrw_rhs(bg, P);
        compute_rhs(g, k1, P, geom, bg, dbg1);

        int tot = (int)g.data.size();
        for (int m = 0; m < tot; ++m) tmp.data[m] = g.data[m] + 0.5 * h * k1.data[m];
        BgState bg2{bg.z + 0.5*h*dbg1.z, bg.K + 0.5*h*dbg1.K, bg.phi + 0.5*h*dbg1.phi, bg.Pi + 0.5*h*dbg1.Pi};
        fill_ghosts(tmp, P, bg2);
        BgState dbg2 = flrw_rhs(bg2, P);
        compute_rhs(tmp, k2, P, geom, bg2, dbg2);

        for (int m = 0; m < tot; ++m) tmp.data[m] = g.data[m] + 0.5 * h * k2.data[m];
        BgState bg3{bg.z + 0.5*h*dbg2.z, bg.K + 0.5*h*dbg2.K, bg.phi + 0.5*h*dbg2.phi, bg.Pi + 0.5*h*dbg2.Pi};
        fill_ghosts(tmp, P, bg3);
        BgState dbg3 = flrw_rhs(bg3, P);
        compute_rhs(tmp, k3, P, geom, bg3, dbg3);

        for (int m = 0; m < tot; ++m) tmp.data[m] = g.data[m] + h * k3.data[m];
        BgState bg4{bg.z + h*dbg3.z, bg.K + h*dbg3.K, bg.phi + h*dbg3.phi, bg.Pi + h*dbg3.Pi};
        fill_ghosts(tmp, P, bg4);
        BgState dbg4 = flrw_rhs(bg4, P);
        compute_rhs(tmp, k4, P, geom, bg4, dbg4);

        // Advance null rays (exact dr/dt = +-alpha*e^{-2z} - beta^r)
        double c0, b0;
        interp_cb(g, r_in_pk, c0, b0);   r_in_pk  = std::max(0.0, std::min(P.rmax, r_in_pk  + h * (-c0 - b0)));
        interp_cb(g, r_out_pk, c0, b0);  r_out_pk = std::max(0.0, std::min(P.rmax, r_out_pk + h * (+c0 - b0)));
        interp_cb(g, r_in_hcb, c0, b0);  r_in_hcb = std::max(0.0, std::min(P.rmax, r_in_hcb + h * (-c0 - b0)));
        interp_cb(g, r_out_0, c0, b0);   r_out_0  = std::max(0.0, std::min(P.rmax, r_out_0  + h * (+c0 - b0)));
        interp_cb(g, r_in_bdry, c0, b0); r_in_bdry= std::max(0.0, std::min(P.rmax, r_in_bdry+ h * (-c0 - b0)));

        double al_old = (9.0 * g.ptr(AL)[NG] - g.ptr(AL)[NG + 1]) / 8.0;
        double K_old  = (9.0 * g.ptr(K_TR)[NG] - g.ptr(K_TR)[NG + 1]) / 8.0;
        for (int m = 0; m < tot; ++m) g.data[m] += (h / 6.0) * (k1.data[m] + 2*k2.data[m] + 2*k3.data[m] + k4.data[m]);
        for (int j = 0; j < P.nr; ++j) {
            int i = NG + j;
            if (!std::isfinite(g.ptr(ZETA)[i]) || !std::isfinite(g.ptr(K_TR)[i]) || !std::isfinite(g.ptr(PHI)[i])
                || std::abs(g.ptr(K_TR)[i]) > 1e5 || std::abs(g.ptr(ZETA)[i]) > 50.0) { blew_up = true; break; }
            if (g.ptr(AL)[i] < 1e-6) g.ptr(AL)[i] = 1e-6;
        }
        bg = BgState{
            bg.z + (h/6.0)*(dbg1.z + 2*dbg2.z + 2*dbg3.z + dbg4.z),
            bg.K + (h/6.0)*(dbg1.K + 2*dbg2.K + 2*dbg3.K + dbg4.K),
            bg.phi + (h/6.0)*(dbg1.phi + 2*dbg2.phi + 2*dbg3.phi + dbg4.phi),
            bg.Pi + (h/6.0)*(dbg1.Pi + 2*dbg2.Pi + 2*dbg3.Pi + dbg4.Pi)
        };
        if (blew_up) break;
        fill_ghosts(g, P, bg);
        double al_new = (9.0 * g.ptr(AL)[NG] - g.ptr(AL)[NG + 1]) / 8.0;
        double K_new  = (9.0 * g.ptr(K_TR)[NG] - g.ptr(K_TR)[NG + 1]) / 8.0;
        tau_c += 0.5 * (al_old + al_new) * h;
        N_prop_c += -(1.0 / 6.0) * (al_old * K_old + al_new * K_new) * h;
        t += h;

        if (!hc_reached_origin && r_in_pk <= 0.5 * g.dr) { hc_reached_origin = true; t_hc_hits_origin = t; }
        if (!bdry_reached_origin && r_in_bdry <= 0.5 * g.dr) { bdry_reached_origin = true; t_bdry_hits_origin = t; }

        if (!P.snap_file.empty() && !snap_done && P.snap_t >= 0.0 && t >= P.snap_t) {
            solve_constraints_step(g, P, geom);
            std::ofstream fs(P.snap_file);
            fs << "r,zeta,K,Aa,beta,al,phi,Pi\n";
            for (int j = 0; j < P.nr; ++j) {
                int i = NG + j;
                fs << std::setprecision(10) << g.r[i] << "," << g.ptr(ZETA)[i] << "," << g.ptr(K_TR)[i] << ","
                   << g.Aa[i] << "," << g.beta[i] << "," << g.ptr(AL)[i] << "," << g.ptr(PHI)[i] << "," << g.ptr(PI_F)[i] << "\n";
            }
            snap_done = true;
        }
        if (step % P.check_every == 0 || t >= P.t_max - 1e-12) {
            last_d = compute_diag(g, P, geom, z0_c, tau_c, N_prop_c, t);
            max_H_l2 = std::max(max_H_l2, last_d.H_l2);
            max_M_l2 = std::max(max_M_l2, last_d.M_l2);
            max_H_linf = std::max(max_H_linf, last_d.H_linf);
            max_M_linf = std::max(max_M_linf, last_d.M_linf);
            min_al = std::min(min_al, last_d.al_min);
            max_beta_ev = std::max(max_beta_ev, last_d.max_beta);
            max_Aa_ev = std::max(max_Aa_ev, last_d.max_Aa);
            if (last_d.has_bh_h) ever_bh = true;
            if (last_d.inflating_now) {
                double rh_eff = last_d.has_cosmo_h ? last_d.r_H : g.r[NG];
                if (r_in_pk <= rh_eff) hc_entered_infl_horizon = true;
                if (r_in_hcb <= rh_eff) hcb_entered_infl_horizon = true;
            }
            record(last_d);
            if (last_d.inflating_now) {
                if (infl_since_tau < 0.0) infl_since_tau = tau_c;
                if (tau_c - infl_since_tau >= P.min_infl_tau) {
                    infl_confirmed = true;
                    infl_N_extrap = last_d.N_extrap;
                    if (P.stop_on_infl) break;
                }
            } else infl_since_tau = -1.0;
            if (P.stop_on_infl && last_d.al_c < 1e-3 && ever_bh) break;
        }
    }

    double final_N_extrap = infl_confirmed ? infl_N_extrap : last_d.N_extrap;
    std::cout << std::setprecision(10)
              << "{\"ok\":true,\"blew_up\":" << (blew_up ? "true" : "false")
              << ",\"infl_confirmed\":" << (infl_confirmed ? "true" : "false")
              << ",\"ever_bh\":" << (ever_bh ? "true" : "false")
              << ",\"psi_c\":" << id.psi_c << ",\"sigma_prop\":" << id.sigma_prop
              << ",\"M_MS_sigma\":" << id.M_MS_sigma << ",\"has_throat\":" << (id.has_throat ? "true" : "false")
              << ",\"R3_peak\":" << id.R3_peak << ",\"r_R3_peak\":" << id.r_R3_peak
              << ",\"r_hc_max\":" << id.r_hc_max << ",\"omega_A_peak\":" << id.omega_A_peak
              << ",\"id_max_H\":" << id.max_H << ",\"id_max_M\":" << id.max_M
              << ",\"t_final\":" << t << ",\"tau_c\":" << last_d.tau_c
              << ",\"N_c\":" << last_d.N_c << ",\"N_extrap\":" << final_N_extrap
              << ",\"phi_c\":" << last_d.phi_c << ",\"Pi_c\":" << last_d.Pi_c
              << ",\"K_c\":" << last_d.K_c << ",\"al_c\":" << last_d.al_c << ",\"al_min\":" << min_al
              << ",\"omV_min_H\":" << last_d.omV_min_H << ",\"r_H\":" << last_d.r_H << ",\"R_H\":" << last_d.R_H
              << ",\"t0_H_l2\":" << t0_H_l2 << ",\"t0_M_l2\":" << t0_M_l2
              << ",\"max_H_l2\":" << max_H_l2 << ",\"max_H_linf\":" << max_H_linf
              << ",\"max_M_l2\":" << max_M_l2 << ",\"max_M_linf\":" << max_M_linf
              << ",\"max_Aa\":" << max_Aa_ev << ",\"max_beta\":" << max_beta_ev
              << ",\"r_in_pk_end\":" << r_in_pk << ",\"r_in_hcb_end\":" << r_in_hcb << ",\"r_out_0_end\":" << r_out_0 << ",\"r_in_bdry_end\":" << r_in_bdry
              << ",\"hc_reached_origin\":" << (hc_reached_origin ? "true" : "false")
              << ",\"t_hc_hits_origin\":" << t_hc_hits_origin
              << ",\"hc_entered_infl_horizon\":" << (hc_entered_infl_horizon ? "true" : "false")
              << ",\"hcb_entered_infl_horizon\":" << (hcb_entered_infl_horizon ? "true" : "false")
              << ",\"bdry_reached_origin\":" << (bdry_reached_origin ? "true" : "false")
              << ",\"t_bdry_hits_origin\":" << t_bdry_hits_origin
              << "}\n";
    return 0;
}
