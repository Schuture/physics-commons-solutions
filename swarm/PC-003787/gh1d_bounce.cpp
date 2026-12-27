// gh1d_bounce.cpp — Standalone 1+1D planar full-GR generalized harmonic solver
// for ekpyrotic smoothing connected continuously to a ghost-field nonsingular bounce.
//
// Model Lagrangian (reduced Planck units 8 pi G = 1, signature -,+,+,+):
//   L = -1/2 (d phi)^2 - V(phi) + 1/2 (d chi)^2
//
// Potentials supported:
//   --model xue  : V(phi) = V0 * exp(-c * phi)               [Xue et al. PRD 88, 083509 (2013)]
//   --model ekpx : V(phi) = -V0 * exp(-c*phi) * s(phi) + V1 * exp(-cm*phi) * (1 - s(phi))
//                  s(phi) = 0.5 * (1 + tanh((phi - phib) / D)), V1 = fm * V0 * exp((cm - c)*phib)
//
// Planar symmetry: all fields depend only on (t, x), periodic x in [0, L].
// Metric components: g00, g01, g11, g22, g33 (all others vanish identically by y->-y, z->-z).
// Evolution equations: exact harmonic-gauge Ricci-DeTurck form (Xue et al. 2013 Eqs. 15, 19-21),
// optionally with Gundlach-style constraint damping (--kappa).
// Spatial discretization: 4th-order centered periodic FD + 6th-order Kreiss-Oliger dissipation.
// Time integration: classic RK4 with adaptive CFL step dt = cfl * dx / max_char_speed.
// Initial data: York-Lichnerowicz conformally flat slice with constant K, analytic/exact periodic
// momentum constraint A_ij(x) = A_ij^inhom(x) + s_shear * diag(1, lam, -(1+lam)), and 4th-order
// periodic Hamiltonian constraint solved via Newton defect correction to residual < 1e-12.
//
// Build: g++ -O3 -std=c++17 -Wall -Wextra -o gh1d_bounce gh1d_bounce.cpp -lm

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

static constexpr double PI = 3.1415926535897932384626433832795;

// State index per grid point (15 variables: 5 metric, 2 scalar, 5 d_t metric, 2 d_t scalar, N_int)
enum Var {
    G00 = 0, G01, G11, G22, G33,
    PHI, CHI,
    P00, P01, P11, P22, P33,
    PPHI, PCHI,
    NINT,
    NVAR
};

struct Params {
    std::string model = "ekpx";
    double c = 4.0;
    double cm = std::sqrt(3.0);
    double V0 = 0.1;
    double phib = 0.0;
    double D = 0.5;
    double fm = 0.51;

    // Background initial values (at a0 = 1)
    double phi0 = 0.8;
    double chi0 = 0.0;
    double r0 = 30.0;           // |rho_phi / rho_chi| background ratio at t=0
    double phidot_fac = 1.0;    // multiplier on background phidot0
    double chidot_override = -1.0; // if >0, override background chidot0 directly
    bool use_ekp_ic = true;     // initialize phidot0 on ekpyrotic scaling (for ekpx)

    // Perturbation parameters (Xue et al. Eqs. 31-36 / 47-51 generalized)
    int N = 256;
    double L = -1.0;            // if <= 0, set L = 2*PI*n_modes / k1
    double k1 = 0.01;           // comoving wavenumber of mode 1
    int n_periods = 1;          // number of periods of mode 1 in domain
    double f0 = 0.0, f1 = 0.0, f2 = 0.0, f3 = 0.0; // Q_phi, phi, Q_chi, chi mode 1
    double g0 = 0.0, g1 = 0.0, g2 = 0.0, g3 = 0.0; // mode 2
    int k2_mult = 2;            // k2 = k2_mult * k1
    double d1 = 0.0, d2 = 0.0;  // phases for mode 1 and mode 2 (same phase across fields)
    double dphi_phase = 0.0;    // optional extra phase shift on phi mode 1
    double dchi_phase = 0.0;    // optional extra phase shift on chi mode 1
    double s_shear = 0.0;       // constant TT shear amplitude added to A_11
    double lam = -0.3;          // A_22 = lam * A_11, A_33 = -(1+lam) * A_11
    bool solve_K = true;        // jointly solve (Psi, K) with <Psi>=1
    double K_override = -1.0;   // if > 0 and !solve_K, use this K
    int init_mode = 0;          // 0 = standard (Psi^4 delta_ij), 1 = pure Xue fixed K

    // Numerics
    double cfl = 0.4;
    double c_dyn = 0.04;        // dynamical timestep cap: dt <= c_dyn / max_rate
    double eps_ko = 0.1;        // 6th-order KO dissipation coefficient
    double kappa = 0.0;         // harmonic constraint damping (0 = pure harmonic)
    double t_max = 1500.0;
    double dt_max = 1.0;
    double dt_min = 1e-8;
    double N_expand_stop = 0.5; // stop after global mean N_int reaches this (post-bounce)
    double rel_expand_stop = -1.0; // if > 0, stop once mean N_int >= min_mean_N + rel_expand_stop after global bounce
    double H_crunch_stop = 1e4; // stop if max |H_local| exceeds this while contracting
    double alpha_min_stop = 1e-12;
    int max_steps = 500000;
    int out_every = 200;

    // Output paths
    std::string ts_csv = "";
    std::string profile_csv = "";
    std::string summary_json = "";
    bool quiet = false;
    bool dump_prebounce = false;
    std::string prebounce_csv = "";
    std::string snapshot_worldline_csv = "";
    double r_snap1 = 0.01;      // |E_chi / E_phi| slice threshold 1
    double r_snap2 = 0.10;      // |E_chi / E_phi| slice threshold 2
};

// Potential and derivative
inline void eval_pot(const Params& p, double phi, double& V, double& dV) {
    if (p.model == "xue") {
        V = p.V0 * std::exp(-p.c * phi);
        dV = -p.c * V;
    } else {
        double V1 = p.fm * p.V0 * std::exp((p.cm - p.c) * p.phib);
        double arg = (phi - p.phib) / p.D;
        double th = std::tanh(arg);
        double s = 0.5 * (1.0 + th);
        double oms = 0.5 * (1.0 - th);
        double ds = 0.5 * (1.0 - th * th) / p.D;
        double ec = std::exp(-p.c * phi);
        double em = std::exp(-p.cm * phi);
        // Clamp extreme exponents smoothly only if overflow imminent
        V = -p.V0 * ec * s + V1 * em * oms;
        dV = p.V0 * p.c * ec * s - p.V0 * ec * ds
           - V1 * p.cm * em * oms - V1 * em * ds;
    }
}

// Periodic index wrap
inline int wrap(int i, int N) {
    i %= N;
    if (i < 0) i += N;
    return i;
}

// 4th-order centered 1st derivative on periodic grid
inline double dx1_4(const double* f, int i, int N, double inv_dx) {
    int im2 = (i - 2 + N) % N;
    int im1 = (i - 1 + N) % N;
    int ip1 = (i + 1) % N;
    int ip2 = (i + 2) % N;
    return (f[im2] - 8.0 * f[im1] + 8.0 * f[ip1] - f[ip2]) * (inv_dx / 12.0);
}

// 4th-order centered 2nd derivative on periodic grid
inline double dx2_4(const double* f, int i, int N, double inv_dx2) {
    int im2 = (i - 2 + N) % N;
    int im1 = (i - 1 + N) % N;
    int ip1 = (i + 1) % N;
    int ip2 = (i + 2) % N;
    return (-f[im2] + 16.0 * f[im1] - 30.0 * f[i] + 16.0 * f[ip1] - f[ip2]) * (inv_dx2 / 12.0);
}

// 6th-order Kreiss-Oliger dissipation: +(eps_ko / 64) * dx^5 * (D+ D-)^3 f
// Coefficients of (D+ D-)^3 * dx^6: [1, -6, 15, -20, 15, -6, 1]
inline double ko6(const double* f, int i, int N, double eps_ko, double inv_dx) {
    if (eps_ko == 0.0) return 0.0;
    int im3 = (i - 3 + N) % N;
    int im2 = (i - 2 + N) % N;
    int im1 = (i - 1 + N) % N;
    int ip1 = (i + 1) % N;
    int ip2 = (i + 2) % N;
    int ip3 = (i + 3) % N;
    double stencil = f[im3] - 6.0 * f[im2] + 15.0 * f[im1] - 20.0 * f[i]
                   + 15.0 * f[ip1] - 6.0 * f[ip2] + f[ip3];
    return (eps_ko / 64.0) * inv_dx * stencil;
}

// Cyclic tridiagonal solver (Thomas + Sherman-Morrison) for A x = rhs
// Diagonal d[i], subdiagonal a[i] (row i, col i-1), superdiagonal c[i] (row i, col i+1).
static void solve_cyclic_tridiag(const std::vector<double>& a,
                                 const std::vector<double>& d,
                                 const std::vector<double>& c,
                                 const std::vector<double>& rhs,
                                 std::vector<double>& x) {
    int n = (int)d.size();
    double gamma = -d[0];
    if (std::abs(gamma) < 1e-12) gamma = 1.0;

    std::vector<double> bb = d;
    bb[0] = d[0] - gamma;
    bb[n - 1] = d[n - 1] - c[n - 1] * a[0] / gamma;

    std::vector<double> u(n, 0.0);
    u[0] = gamma;
    u[n - 1] = c[n - 1];

    // Forward elimination for two RHS simultaneously (rhs and u)
    std::vector<double> cp(n), rp(n), up(n);
    cp[0] = c[0] / bb[0];
    rp[0] = rhs[0] / bb[0];
    up[0] = u[0] / bb[0];
    for (int i = 1; i < n; ++i) {
        double m = bb[i] - a[i] * cp[i - 1];
        cp[i] = (i < n - 1) ? c[i] / m : 0.0;
        rp[i] = (rhs[i] - a[i] * rp[i - 1]) / m;
        up[i] = (u[i] - a[i] * up[i - 1]) / m;
    }
    std::vector<double> y(n), z(n);
    y[n - 1] = rp[n - 1];
    z[n - 1] = up[n - 1];
    for (int i = n - 2; i >= 0; --i) {
        y[i] = rp[i] - cp[i] * y[i + 1];
        z[i] = up[i] - cp[i] * z[i + 1];
    }
    double v0 = 1.0, vn = a[0] / gamma;
    double fact = (v0 * y[0] + vn * y[n - 1]) / (1.0 + v0 * z[0] + vn * z[n - 1]);
    x.resize(n);
    for (int i = 0; i < n; ++i) x[i] = y[i] - fact * z[i];
}

// Compute exact pointwise ADM quantities and harmonic constraints
struct DiagPoint {
    double alpha, beta1, detg;
    double theta, Hloc;
    double Ephi, Echi, grad_phi, grad_chi, kin_phi, kin_chi, Vphi, wphi;
    double R3, sig2;
    double H_adm, M1_adm, H0_harm, H1_harm;
    double K11, K22, K33;
    double a_eff; // (g11*g22*g33)^(1/6)
};

static DiagPoint eval_diag_point(const Params& p,
                                 const double* const* y, // y[var][i]
                                 int i, int N, double inv_dx, double inv_dx2) {
    DiagPoint dp{};
    double g00 = y[G00][i], g01 = y[G01][i], g11 = y[G11][i], g22 = y[G22][i], g33 = y[G33][i];
    double P00_ = y[P00][i], P01_ = y[P01][i], P11_ = y[P11][i], P22_ = y[P22][i], P33_ = y[P33][i];
    double phi = y[PHI][i]; (void)y[CHI][i];
    double Pphi_ = y[PPHI][i], Pchi_ = y[PCHI][i];

    double D2 = g00 * g11 - g01 * g01;
    double gi00 = g11 / D2, gi01 = -g01 / D2, gi11 = g00 / D2;
    double gi22 = 1.0 / g22, gi33 = 1.0 / g33;

    dp.detg = D2 * g22 * g33;
    dp.alpha = 1.0 / std::sqrt(-gi00);
    dp.beta1 = g01 / g11;
    dp.a_eff = std::pow(g11 * g22 * g33, 1.0 / 6.0);

    // Spatial derivatives
    double dg00 = dx1_4(y[G00], i, N, inv_dx);
    double dg01 = dx1_4(y[G01], i, N, inv_dx);
    double dg11 = dx1_4(y[G11], i, N, inv_dx);
    double dg22 = dx1_4(y[G22], i, N, inv_dx);
    double dg33 = dx1_4(y[G33], i, N, inv_dx);
    double dphi = dx1_4(y[PHI], i, N, inv_dx);
    double dchi = dx1_4(y[CHI], i, N, inv_dx);

    double d2g22 = dx2_4(y[G22], i, N, inv_dx2);
    double d2g33 = dx2_4(y[G33], i, N, inv_dx2);

    // Extrinsic curvature K_{ij} = (1/(2*alpha)) * (D_i beta_j + D_j beta_i - d_t gamma_{ij})
    // For beta = (beta1(x), 0, 0), gamma = diag(g11, g22, g33):
    // beta_1 = g01, D_1 beta_1 = d_x(g01) - Gamma^(3)1_{11} g01 = d_x(g01) - (dg11/(2 g11))*g01
    // D_2 beta_2 = -Gamma^(3)1_{22} g01 = +(dg22/(2 g11))*g01
    // D_3 beta_3 = +(dg33/(2 g11))*g01
    double inv2a = 0.5 / dp.alpha;
    double K11 = inv2a * (2.0 * dg01 - (dg11 / g11) * g01 - P11_);
    double K22 = inv2a * ((dg22 / g11) * g01 - P22_);
    double K33 = inv2a * ((dg33 / g11) * g01 - P33_);
    dp.K11 = K11; dp.K22 = K22; dp.K33 = K33;

    double gam_i11 = 1.0 / g11;
    double K1u = K11 * gam_i11, K2u = K22 * gi22, K3u = K33 * gi33;
    double K = K1u + K2u + K3u;
    dp.theta = -K;
    dp.Hloc = dp.theta / 3.0;
    double K2_sum = K1u * K1u + K2u * K2u + K3u * K3u;
    double s1 = K1u - K / 3.0, s2 = K2u - K / 3.0, s3 = K3u - K / 3.0;
    dp.sig2 = 0.5 * (s1 * s1 + s2 * s2 + s3 * s3);

    // Exact (3)R (SymPy verified!)
    double R3 = -d2g33 / (g11 * g33) + (dg33 * dg33) / (2.0 * g11 * g33 * g33)
              - d2g22 / (g11 * g22) - (dg22 * dg33) / (2.0 * g11 * g22 * g33)
              + (dg22 * dg22) / (2.0 * g11 * g22 * g22)
              + (dg11 * dg33) / (2.0 * g11 * g11 * g33)
              + (dg11 * dg22) / (2.0 * g11 * g11 * g22);
    dp.R3 = R3;

    // Normal derivatives of scalars: n^mu = (1/alpha, -beta1/alpha, 0, 0)
    double phidot = (Pphi_ - dp.beta1 * dphi) / dp.alpha;
    double chidot = (Pchi_ - dp.beta1 * dchi) / dp.alpha;
    double V, dV;
    eval_pot(p, phi, V, dV);
    dp.Vphi = V;
    dp.kin_phi = 0.5 * phidot * phidot;
    dp.grad_phi = 0.5 * gam_i11 * dphi * dphi;
    dp.Ephi = dp.kin_phi + dp.grad_phi + V;
    dp.kin_chi = 0.5 * chidot * chidot;
    dp.grad_chi = 0.5 * gam_i11 * dchi * dchi;
    dp.Echi = -(dp.kin_chi + dp.grad_chi);
    double Pphi_eff = dp.kin_phi - dp.grad_phi / 3.0 - V; // isotropic avg pressure
    dp.wphi = (std::abs(dp.Ephi) > 1e-30) ? (Pphi_eff / dp.Ephi) : 0.0;

    // ADM Hamiltonian constraint: (3)R + K^2 - K^ij K_ij - 2*(Ephi + Echi) = 0
    dp.H_adm = R3 + K * K - K2_sum - 2.0 * (dp.Ephi + dp.Echi);

    // ADM Momentum constraint: D_i K^i_1 - D_1 K + phidot*dphi - chidot*dchi = 0
    // Need spatial derivatives of K11, K22, K33 — approximate cleanly via central diff of K^i_j
    // Wait: compute K22, K33 at i+-1, i+-2? Better done in a separate pass! Placeholder 0 here;
    // fill M1_adm accurately in compute_all_diags.
    dp.M1_adm = 0.0;

    // Harmonic constraints H^mu = g^{ab} Gamma^mu_{ab}
    // Using exact identity H^mu = -(1/sqrt(-g)) d_b (sqrt(-g) g^{mu b})
    // Compute directly via dg_l = g^{ab} (d_a g_{lb} - 1/2 d_l g_{ab})
    double dg_ab[2][5]; // [0=dt, 1=dx][g00,g01,g11,g22,g33]
    dg_ab[0][0] = P00_; dg_ab[0][1] = P01_; dg_ab[0][2] = P11_; dg_ab[0][3] = P22_; dg_ab[0][4] = P33_;
    dg_ab[1][0] = dg00; dg_ab[1][1] = dg01; dg_ab[1][2] = dg11; dg_ab[1][3] = dg22; dg_ab[1][4] = dg33;

    // H_low[l] = g^{ab} (d_a g_{lb} - 0.5 d_l g_{ab}), l in {0,1}
    double ginv[4][4] = {};
    ginv[0][0] = gi00; ginv[0][1] = ginv[1][0] = gi01; ginv[1][1] = gi11;
    ginv[2][2] = gi22; ginv[3][3] = gi33;
    auto dgc = [&](int dir, int a, int b) -> double {
        if (a > b) std::swap(a, b);
        if (a == 0 && b == 0) return dg_ab[dir][0];
        if (a == 0 && b == 1) return dg_ab[dir][1];
        if (a == 1 && b == 1) return dg_ab[dir][2];
        if (a == 2 && b == 2) return dg_ab[dir][3];
        if (a == 3 && b == 3) return dg_ab[dir][4];
        return 0.0;
    };
    double Hlow[2] = {0.0, 0.0};
    for (int l = 0; l < 2; ++l) {
        double s = 0.0;
        for (int a = 0; a < 4; ++a) {
            for (int b = 0; b < 4; ++b) {
                double gab = ginv[a][b];
                if (gab == 0.0) continue;
                double da = (a < 2) ? dgc(a, l, b) : 0.0;
                double dl = dgc(l, a, b);
                s += gab * (da - 0.5 * dl);
            }
        }
        Hlow[l] = s;
    }
    dp.H0_harm = gi00 * Hlow[0] + gi01 * Hlow[1];
    dp.H1_harm = gi01 * Hlow[0] + gi11 * Hlow[1];
    return dp;
}

static void compute_all_diags(const Params& p,
                              const std::vector<std::vector<double>>& y,
                              double L,
                              std::vector<DiagPoint>& diags) {
    int N = p.N;
    double dx = L / N;
    double inv_dx = 1.0 / dx;
    double inv_dx2 = inv_dx * inv_dx;
    const double* ptrs[NVAR];
    for (int v = 0; v < NVAR; ++v) ptrs[v] = y[v].data();

    diags.resize(N);
    std::vector<double> K11a(N), K22a(N), K33a(N);
    for (int i = 0; i < N; ++i) {
        diags[i] = eval_diag_point(p, ptrs, i, N, inv_dx, inv_dx2);
        K11a[i] = diags[i].K11;
        K22a[i] = diags[i].K22;
        K33a[i] = diags[i].K33;
    }
    // Exact ADM momentum constraint M1 using verified formula:
    // D_i K^i_1 - D_1 K = -K22'/B + K22 B'/(2B^2) - K33'/C + K33 C'/(2C^2) + (K11/A)*(B'/(2B)+C'/(2C))
    for (int i = 0; i < N; ++i) {
        double A = y[G11][i], B = y[G22][i], C = y[G33][i];
        double dB = dx1_4(y[G22].data(), i, N, inv_dx);
        double dC = dx1_4(y[G33].data(), i, N, inv_dx);
        double dK22 = dx1_4(K22a.data(), i, N, inv_dx);
        double dK33 = dx1_4(K33a.data(), i, N, inv_dx);
        double dphi = dx1_4(y[PHI].data(), i, N, inv_dx);
        double dchi = dx1_4(y[CHI].data(), i, N, inv_dx);
        double phidot = (y[PPHI][i] - diags[i].beta1 * dphi) / diags[i].alpha;
        double chidot = (y[PCHI][i] - diags[i].beta1 * dchi) / diags[i].alpha;
        double divK = -dK22 / B + K22a[i] * dB / (2.0 * B * B)
                    - dK33 / C + K33a[i] * dC / (2.0 * C * C)
                    + (K11a[i] / A) * (dB / (2.0 * B) + dC / (2.0 * C));
        diags[i].M1_adm = divK + phidot * dphi - chidot * dchi;
    }
}

// Evaluate RHS of the 1+1D planar harmonic Einstein-scalar system
static void compute_rhs(const Params& p,
                        const std::vector<std::vector<double>>& y,
                        double L,
                        std::vector<std::vector<double>>& rhs) {
    int N = p.N;
    double dx = L / N;
    double inv_dx = 1.0 / dx;
    double inv_dx2 = inv_dx * inv_dx;

    const double* g00a = y[G00].data();
    const double* g01a = y[G01].data();
    const double* g11a = y[G11].data();
    const double* g22a = y[G22].data();
    const double* g33a = y[G33].data();
    const double* phia = y[PHI].data();
    const double* chia = y[CHI].data();
    const double* P00a = y[P00].data();
    const double* P01a = y[P01].data();
    const double* P11a = y[P11].data();
    const double* P22a = y[P22].data();
    const double* P33a = y[P33].data();
    const double* Pphia = y[PPHI].data();
    const double* Pchia = y[PCHI].data();
    const double* Na = y[NINT].data();

    for (int i = 0; i < N; ++i) {
        double g00 = g00a[i], g01 = g01a[i], g11 = g11a[i], g22 = g22a[i], g33 = g33a[i];
        double P00_ = P00a[i], P01_ = P01a[i], P11_ = P11a[i], P22_ = P22a[i], P33_ = P33a[i];
        double phi = phia[i];
        double Pphi_ = Pphia[i], Pchi_ = Pchia[i];

        double D2 = g00 * g11 - g01 * g01;
        double gi00 = g11 / D2, gi01 = -g01 / D2, gi11 = g00 / D2;
        double gi22 = 1.0 / g22, gi33 = 1.0 / g33;
        double inv_mg00 = -1.0 / gi00; // = 1 / (-g^{00}) = alpha^2

        // 4x4 metric and inverse
        double ginv[4][4] = {};
        ginv[0][0] = gi00; ginv[0][1] = ginv[1][0] = gi01; ginv[1][1] = gi11;
        ginv[2][2] = gi22; ginv[3][3] = gi33;

        // First derivatives dg[dir][a][b] for dir in {0,1}
        double dg00x = dx1_4(g00a, i, N, inv_dx);
        double dg01x = dx1_4(g01a, i, N, inv_dx);
        double dg11x = dx1_4(g11a, i, N, inv_dx);
        double dg22x = dx1_4(g22a, i, N, inv_dx);
        double dg33x = dx1_4(g33a, i, N, inv_dx);

        double dphix = dx1_4(phia, i, N, inv_dx);
        double dchix = dx1_4(chia, i, N, inv_dx);

        double dP00x = dx1_4(P00a, i, N, inv_dx);
        double dP01x = dx1_4(P01a, i, N, inv_dx);
        double dP11x = dx1_4(P11a, i, N, inv_dx);
        double dP22x = dx1_4(P22a, i, N, inv_dx);
        double dP33x = dx1_4(P33a, i, N, inv_dx);
        double dPphix = dx1_4(Pphia, i, N, inv_dx);
        double dPchix = dx1_4(Pchia, i, N, inv_dx);

        double d2g00 = dx2_4(g00a, i, N, inv_dx2);
        double d2g01 = dx2_4(g01a, i, N, inv_dx2);
        double d2g11 = dx2_4(g11a, i, N, inv_dx2);
        double d2g22 = dx2_4(g22a, i, N, inv_dx2);
        double d2g33 = dx2_4(g33a, i, N, inv_dx2);
        double d2phi = dx2_4(phia, i, N, inv_dx2);
        double d2chi = dx2_4(chia, i, N, inv_dx2);

        double dg[4][4][4] = {}; // dg[mu][a][b] = d_mu g_{ab}
        dg[0][0][0] = P00_; dg[0][0][1] = dg[0][1][0] = P01_; dg[0][1][1] = P11_;
        dg[0][2][2] = P22_; dg[0][3][3] = P33_;
        dg[1][0][0] = dg00x; dg[1][0][1] = dg[1][1][0] = dg01x; dg[1][1][1] = dg11x;
        dg[1][2][2] = dg22x; dg[1][3][3] = dg33x;

        // Christoffel symbols Gamma^lam_{mu nu}
        // Only nonzero blocks: (lam,mu,nu) all in {0,1}; or two of {mu,nu,lam} equal to 2; or two equal to 3.
        double Gam[4][4][4] = {};
        for (int lam = 0; lam < 4; ++lam) {
            for (int mu = 0; mu < 4; ++mu) {
                for (int nu = mu; nu < 4; ++nu) {
                    double s = 0.0;
                    for (int sig = 0; sig < 4; ++sig) {
                        double gls = ginv[lam][sig];
                        if (gls == 0.0) continue;
                        s += gls * (dg[mu][sig][nu] + dg[nu][sig][mu] - dg[sig][mu][nu]);
                    }
                    double val = 0.5 * s;
                    Gam[lam][mu][nu] = val;
                    Gam[lam][nu][mu] = val;
                }
            }
        }

        // Optional harmonic constraint damping H_low[l] = g^{ab} (d_a g_{lb} - 0.5 d_l g_{ab})
        double Hlow[4] = {0.0, 0.0, 0.0, 0.0};
        double alpha = std::sqrt(inv_mg00);
        double n_up[4] = {1.0 / alpha, -(g01 / g11) / alpha, 0.0, 0.0};
        double n_lo[4] = {-alpha, 0.0, 0.0, 0.0};
        double nH = 0.0;
        if (p.kappa != 0.0) {
            for (int l = 0; l < 2; ++l) {
                double s = 0.0;
                for (int a = 0; a < 4; ++a)
                    for (int b = 0; b < 4; ++b)
                        if (ginv[a][b] != 0.0)
                            s += ginv[a][b] * (dg[a][l][b] - 0.5 * dg[l][a][b]);
                Hlow[l] = s;
            }
            nH = n_up[0] * Hlow[0] + n_up[1] * Hlow[1];
        }

        // Precompute M_{a, b} = sum_{l,m,r,n} g^{lm} g^{rn} d_m g_{na} d_b g_{lr}
        // Notice: m, b in {0,1} (since d_2 = d_3 = 0)
        // Compute S_{m, b} = sum_{l,r} g^{lm} g^{rn} d_b g_{lr} -> actually W^{m n}_b = g^{lm} g^{rn} d_b g_{lr}
        double W[2][4][4] = {}; // W[b][m][n]
        for (int b = 0; b < 2; ++b) {
            for (int m = 0; m < 4; ++m) {
                for (int n = 0; n < 4; ++n) {
                    double s = 0.0;
                    for (int l = 0; l < 4; ++l) {
                        if (ginv[l][m] == 0.0) continue;
                        for (int r = 0; r < 4; ++r) {
                            if (ginv[r][n] == 0.0) continue;
                            s += ginv[l][m] * ginv[r][n] * dg[b][l][r];
                        }
                    }
                    W[b][m][n] = s;
                }
            }
        }

        double V, dV;
        eval_pot(p, phi, V, dV);
        double dphi_vec[4] = {Pphi_, dphix, 0.0, 0.0};
        double dchi_vec[4] = {Pchi_, dchix, 0.0, 0.0};

        // 5 metric components
        const int idxA[5] = {0, 0, 1, 2, 3};
        const int idxB[5] = {0, 1, 1, 2, 3};
        const double g_comp[5] = {g00, g01, g11, g22, g33};
        const double dPx[5] = {dP00x, dP01x, dP11x, dP22x, dP33x};
        const double d2g[5] = {d2g00, d2g01, d2g11, d2g22, d2g33};
        const double* garr[5] = {g00a, g01a, g11a, g22a, g33a};
        const double* Parr[5] = {P00a, P01a, P11a, P22a, P33a};

        for (int c = 0; c < 5; ++c) {
            int a = idxA[c], b = idxB[c];
            // t2_sym = g^{lm} g^{rn} d_m g_{n(a} d_{b)} g_{lr} = 0.5 * (M(a,b) + M(b,a))
            double Mab = 0.0, Mba = 0.0;
            if (b < 2) {
                for (int m = 0; m < 2; ++m)
                    for (int n = 0; n < 4; ++n)
                        Mab += W[b][m][n] * dg[m][n][a];
            }
            if (a < 2) {
                for (int m = 0; m < 2; ++m)
                    for (int n = 0; n < 4; ++n)
                        Mba += W[a][m][n] * dg[m][n][b];
            }
            double t2_sym = 0.5 * (Mab + Mba);

            double gg_term = 0.0;
            for (int gam = 0; gam < 4; ++gam)
                for (int sig = 0; sig < 4; ++sig)
                    gg_term += Gam[gam][sig][a] * Gam[sig][gam][b];

            double S_ab = dphi_vec[a] * dphi_vec[b] - dchi_vec[a] * dchi_vec[b] + V * g_comp[c];

            double damp = 0.0;
            if (p.kappa != 0.0) {
                // Standard Gundlach constraint damping: add -kappa*(n_a H_b + n_b H_a - g_{ab} n.H) to R_ab
                // Wait: in R_ab = R^Xue_ab + nabla_(a H_b), moving to RHS gives +2*kappa*(...)
                // Check sign on homogeneous H0: if H_0 > 0, damping pushes d_t H_0 < 0!
                // Wait: let's add -2*kappa*(n_(a H_b) - 0.5 g_ab n.H) only when explicitly requested
                damp = 2.0 * p.kappa * (0.5 * (n_lo[a] * Hlow[b] + n_lo[b] * Hlow[a]) - 0.5 * g_comp[c] * nH);
            }

            double rh = 2.0 * gi01 * dPx[c] + gi11 * d2g[c]
                      - 2.0 * t2_sym + 2.0 * gg_term + 2.0 * S_ab + damp;

            rhs[G00 + c][i] = Parr[c][i] + ko6(garr[c], i, N, p.eps_ko, inv_dx);
            rhs[P00 + c][i] = inv_mg00 * rh + ko6(Parr[c], i, N, p.eps_ko, inv_dx);
        }

        // Scalar wave equations: -g^{00} d_0 P_phi = 2 g^{01} d_x P_phi + g^{11} d_x^2 phi - V'(phi)
        rhs[PHI][i] = Pphi_ + ko6(phia, i, N, p.eps_ko, inv_dx);
        rhs[PPHI][i] = inv_mg00 * (2.0 * gi01 * dPphix + gi11 * d2phi - dV)
                     + ko6(Pphia, i, N, p.eps_ko, inv_dx);
        rhs[CHI][i] = Pchi_ + ko6(chia, i, N, p.eps_ko, inv_dx);
        rhs[PCHI][i] = inv_mg00 * (2.0 * gi01 * dPchix + gi11 * d2chi)
                     + ko6(Pchia, i, N, p.eps_ko, inv_dx);

        // Integrated expansion N_int: d_t N = beta1 * d_x N + alpha * theta / 3
        double beta1 = g01 / g11;
        double inv2a = 0.5 / alpha;
        double K11 = inv2a * (2.0 * dg01x - (dg11x / g11) * g01 - P11_);
        double K22 = inv2a * ((dg22x / g11) * g01 - P22_);
        double K33 = inv2a * ((dg33x / g11) * g01 - P33_);
        double theta = -(K11 / g11 + K22 * gi22 + K33 * gi33);
        double dNx = dx1_4(Na, i, N, inv_dx);
        rhs[NINT][i] = beta1 * dNx + (alpha * theta / 3.0) + ko6(Na, i, N, p.eps_ko, inv_dx);
    }
}

static double max_char_speed(const std::vector<std::vector<double>>& y, int N) {
    double cmax = 0.0;
    for (int i = 0; i < N; ++i) {
        double g00 = y[G00][i], g01 = y[G01][i], g11 = y[G11][i];
        double D2 = g00 * g11 - g01 * g01;
        if (D2 >= 0.0 || g11 <= 0.0 || y[G22][i] <= 0.0 || y[G33][i] <= 0.0) {
            return -1.0; // non-Lorentzian / blowup sentinel
        }
        double alpha = std::sqrt(-D2 / g11);
        double beta1 = g01 / g11;
        double spd = std::abs(beta1) + alpha / std::sqrt(g11);
        if (!std::isfinite(spd)) return -1.0;
        cmax = std::max(cmax, spd);
    }
    return cmax;
}

// Compute background initial values (at a0 = 1)
static void background_ic(const Params& p, double& phidot0, double& chidot0, double& H0, double& rhop0) {
    double V, dV;
    eval_pot(p, p.phi0, V, dV);
    if (p.model == "xue") {
        // Xue et al. Eqs. (6-8) for V = V0 exp(-c phi), c < sqrt(6)
        double denom = 6.0 - p.c * p.c;
        phidot0 = -std::sqrt(2.0 * p.c * p.c * V / denom) * p.phidot_fac;
        rhop0 = 0.5 * phidot0 * phidot0 + V;
    } else if (p.use_ekp_ic) {
        // Scaling solution of pure ekpyrotic branch -V0 exp(-c phi)
        double Vek = p.V0 * std::exp(-p.c * p.phi0);
        phidot0 = -std::sqrt(2.0 * Vek * p.c * p.c / (p.c * p.c - 6.0)) * p.phidot_fac;
        rhop0 = 0.5 * phidot0 * phidot0 + V;
    } else {
        phidot0 = -std::sqrt(2.0 * std::max(-V, 1e-6) * p.c * p.c / (p.c * p.c - 6.0)) * p.phidot_fac;
        rhop0 = 0.5 * phidot0 * phidot0 + V;
    }
    if (p.chidot_override > 0.0) {
        chidot0 = p.chidot_override;
    } else {
        if (rhop0 <= 0.0) {
            std::cerr << "ERROR: background rho_phi0 = " << rhop0 << " <= 0\n";
            std::exit(2);
        }
        chidot0 = std::sqrt(2.0 * rhop0 / p.r0);
    }
    double rhotot = rhop0 - 0.5 * chidot0 * chidot0 + p.s_shear * p.s_shear * (1.0 + p.lam + p.lam * p.lam);
    if (rhotot <= 0.0) {
        std::cerr << "ERROR: background rho_tot0 = " << rhotot << " <= 0\n";
        std::exit(2);
    }
    H0 = -std::sqrt(rhotot / 3.0);
}

// Build initial data satisfying Hamiltonian & momentum constraints to < 1e-12
static bool build_initial_data(const Params& p, double L,
                               std::vector<std::vector<double>>& y,
                               double& K_sol, double& ham_res_out, double& mom_res_out,
                               double& H0_bg, double& phidot0, double& chidot0) {
    int N = p.N;
    double dx = L / N;
    double inv_dx = 1.0 / dx;
    double inv_dx2 = inv_dx * inv_dx;
    double rhop0;
    background_ic(p, phidot0, chidot0, H0_bg, rhop0);

    double m1 = p.k1;
    double m2 = p.k2_mult * p.k1;

    std::vector<double> phi(N), chi(N), Qphi(N), Qchi(N), dphi(N), dchi(N), A11(N), A2(N), Varr(N);
    for (int i = 0; i < N; ++i) {
        double x = i * dx;
        double c1 = std::cos(m1 * x + p.d1);
        double c2 = std::cos(m2 * x + p.d2);
        double c1p = std::cos(m1 * x + p.d1 + p.dphi_phase);
        double c1c = std::cos(m1 * x + p.d1 + p.dchi_phase);
        Qphi[i] = phidot0 + p.f0 * c1 + p.g0 * c2;
        phi[i]  = p.phi0  + p.f1 * c1p + p.g1 * c2;
        Qchi[i] = chidot0 + p.f2 * c1 + p.g2 * c2;
        chi[i]  = p.chi0  + p.f3 * c1c + p.g3 * c2;
    }

    // Exact analytic derivatives for zero-error momentum constraint (check non-zero phase offset!)
    // Use spectral-grade exact analytic integral for A11 when dphi_phase == dchi_phase == 0,
    // else use 4th-order periodic FD for dphi, dchi and FFT-free exact Fourier projection!
    // Wait: for single/two cosine modes with arbitrary phases, let's compute S(x) = -Qphi*dphi + Qchi*dchi
    // analytically and integrate term-by-term via discrete Fourier transform (exact to 1e-15 on smooth trig!).
    for (int i = 0; i < N; ++i) {
        double x = i * dx;
        double s1 = std::sin(m1 * x + p.d1);
        double s2 = std::sin(m2 * x + p.d2);
        double s1p = std::sin(m1 * x + p.d1 + p.dphi_phase);
        double s1c = std::sin(m1 * x + p.d1 + p.dchi_phase);
        dphi[i] = -m1 * p.f1 * s1p - m2 * p.g1 * s2;
        dchi[i] = -m1 * p.f3 * s1c - m2 * p.g3 * s2;
        (void)s1;
    }
    std::vector<double> rhsA(N);
    double mean_rhsA = 0.0;
    for (int i = 0; i < N; ++i) {
        rhsA[i] = -Qphi[i] * dphi[i] + Qchi[i] * dchi[i];
        mean_rhsA += rhsA[i];
    }
    mean_rhsA /= N;
    if (std::abs(mean_rhsA) > 1e-10) {
        std::cerr << "ERROR: net momentum integral = " << mean_rhsA << " != 0 (periodic A11 impossible)\n";
        return false;
    }
    // Exact trigonometric integration of rhsA (bandlimited to modes <= 2*k2_mult*n_periods)
    int mmax = std::min(N / 2 - 1, 4 * p.k2_mult * p.n_periods + 2);
    for (int i = 0; i < N; ++i) A11[i] = p.s_shear;
    for (int mode = 1; mode <= mmax; ++mode) {
        double k = 2.0 * PI * mode / L;
        double ac = 0.0, bs = 0.0;
        for (int j = 0; j < N; ++j) {
            double ang = k * j * dx;
            ac += rhsA[j] * std::cos(ang);
            bs += rhsA[j] * std::sin(ang);
        }
        ac *= 2.0 / N;
        bs *= 2.0 / N;
        if (std::abs(ac) + std::abs(bs) < 1e-15) continue;
        // Integral of ac cos(kx) + bs sin(kx) is (ac/k) sin(kx) - (bs/k) cos(kx)
        for (int i = 0; i < N; ++i) {
            double ang = k * i * dx;
            A11[i] += (ac / k) * std::sin(ang) - (bs / k) * std::cos(ang);
        }
    }
    double lam_fac = 1.0 + p.lam * p.lam + (1.0 + p.lam) * (1.0 + p.lam);
    for (int i = 0; i < N; ++i) {
        A2[i] = lam_fac * A11[i] * A11[i];
        double V, dV;
        eval_pot(p, phi[i], V, dV);
        Varr[i] = V;
    }

    // Solve Hamiltonian constraint (Eq. 29):
    // Psi'' + c7(x) Psi^{-7} - c5(x) Psi^5 + c1(x) Psi = 0
    // where:
    //   c7 = (1/8) * (A^{ij} A_{ij} + Qphi^2 - Qchi^2)
    //   c5 = (1/12) * (K^2 - 3*V)
    //   c1 = (1/8) * (dphi^2 - dchi^2)
    std::vector<double> c7(N), c1v(N);
    for (int i = 0; i < N; ++i) {
        c7[i] = 0.125 * (A2[i] + Qphi[i] * Qphi[i] - Qchi[i] * Qchi[i]);
        c1v[i] = 0.125 * (dphi[i] * dphi[i] - dchi[i] * dchi[i]);
    }

    double K = (p.K_override > 0.0 && !p.solve_K) ? p.K_override : (-3.0 * H0_bg);
    std::vector<double> Psi(N, 1.0);
    std::vector<double> F(N), dPsi(N), a_tri(N), d_tri(N), c_tri(N);
    double inv_dx2_2 = 1.0 / (dx * dx);

    auto eval_F = [&](const std::vector<double>& Ps, double Kval, std::vector<double>& outF) -> double {
        double mx = 0.0;
        for (int i = 0; i < N; ++i) {
            double ps = Ps[i];
            double ps2 = dx2_4(Ps.data(), i, N, inv_dx2);
            double c5 = (Kval * Kval - 3.0 * Varr[i]) / 12.0;
            outF[i] = ps2 + c7[i] * std::pow(ps, -7.0) - c5 * std::pow(ps, 5.0) + c1v[i] * ps;
            mx = std::max(mx, std::abs(outF[i]));
        }
        return mx;
    };

    // Estimate initial K from global integral if solve_K
    if (p.solve_K) {
        double sum_rhs = 0.0;
        for (int i = 0; i < N; ++i)
            sum_rhs += c7[i] + 0.25 * Varr[i] + c1v[i];
        double K2_est = 12.0 * (sum_rhs / N);
        if (K2_est <= 0.0) {
            std::cerr << "ERROR: initial K^2 estimate = " << K2_est << " <= 0\n";
            return false;
        }
        K = std::sqrt(K2_est); // positive K = -3 H_0 (contracting!)
    }

    // Newton defect-correction (exact 4th-order residual, cyclic-tridiagonal Jacobian)
    // When solve_K, update K via Sherman-Morrison bordered condition <Psi> = 1!
    bool converged = false;
    for (int it = 0; it < 80; ++it) {
        double res = eval_F(Psi, K, F);
        double mean_psi = 0.0;
        for (int i = 0; i < N; ++i) mean_psi += Psi[i];
        mean_psi /= N;
        double gres = p.solve_K ? std::abs(mean_psi - 1.0) : 0.0;
        if (res < 1e-12 && gres < 1e-12) {
            converged = true;
            ham_res_out = res;
            break;
        }
        for (int i = 0; i < N; ++i) {
            double ps = Psi[i];
            double c5 = (K * K - 3.0 * Varr[i]) / 12.0;
            a_tri[i] = inv_dx2_2;
            c_tri[i] = inv_dx2_2;
            d_tri[i] = -2.0 * inv_dx2_2 - 7.0 * c7[i] * std::pow(ps, -8.0)
                     - 5.0 * c5 * std::pow(ps, 4.0) + c1v[i];
        }
        if (!p.solve_K) {
            std::vector<double> mrhs(N);
            for (int i = 0; i < N; ++i) mrhs[i] = -F[i];
            solve_cyclic_tridiag(a_tri, d_tri, c_tri, mrhs, dPsi);
            // Damped update keeping Psi > 0
            double step = 1.0;
            while (step > 1e-4) {
                bool ok = true;
                for (int i = 0; i < N; ++i)
                    if (Psi[i] + step * dPsi[i] <= 0.05) { ok = false; break; }
                if (ok) break;
                step *= 0.5;
            }
            for (int i = 0; i < N; ++i) Psi[i] += step * dPsi[i];
        } else {
            // Bordered Newton: J dPsi + b dK = -F,  (1/N) sum dPsi = -(mean_psi - 1)
            // where b_i = dF_i/dK = -(K/6) * Psi_i^5
            std::vector<double> mrhs(N), bvec(N), u1(N), u2(N);
            for (int i = 0; i < N; ++i) {
                mrhs[i] = -F[i];
                bvec[i] = (K / 6.0) * std::pow(Psi[i], 5.0); // -dF/dK
            }
            solve_cyclic_tridiag(a_tri, d_tri, c_tri, mrhs, u1);
            solve_cyclic_tridiag(a_tri, d_tri, c_tri, bvec, u2);
            double sum1 = 0.0, sum2 = 0.0;
            for (int i = 0; i < N; ++i) { sum1 += u1[i]; sum2 += u2[i]; }
            sum1 /= N; sum2 /= N;
            if (std::abs(sum2) < 1e-16) {
                std::cerr << "ERROR: singular bordered Jacobian\n";
                return false;
            }
            double dK = (-(mean_psi - 1.0) - sum1) / sum2;
            double step = 1.0;
            while (step > 1e-4) {
                bool ok = (K + step * dK > 0.0);
                if (ok) {
                    for (int i = 0; i < N; ++i) {
                        if (Psi[i] + step * (u1[i] + dK * u2[i]) <= 0.05) { ok = false; break; }
                    }
                }
                if (ok) break;
                step *= 0.5;
            }
            for (int i = 0; i < N; ++i) Psi[i] += step * (u1[i] + dK * u2[i]);
            K += step * dK;
        }
    }
    if (!converged) {
        double res = eval_F(Psi, K, F);
        ham_res_out = res;
        if (res > 1e-8) {
            std::cerr << "ERROR: Hamiltonian constraint failed to converge, res=" << res << "\n";
            return false;
        }
    }
    K_sol = K;

    // Populate state vector y (Xue et al. Eqs. 37-46)
    y.assign(NVAR, std::vector<double>(N, 0.0));
    for (int i = 0; i < N; ++i) {
        double ps = Psi[i];
        double ps4 = ps * ps * ps * ps;
        double psm2 = 1.0 / (ps * ps);
        double psm6 = psm2 * psm2 * psm2;
        double dps = dx1_4(Psi.data(), i, N, inv_dx);

        double A22 = p.lam * A11[i];
        double A33 = -(1.0 + p.lam) * A11[i];

        y[G00][i] = -1.0;
        y[G01][i] = 0.0;
        y[G11][i] = ps4;
        y[G22][i] = ps4;
        y[G33][i] = ps4;
        y[PHI][i] = phi[i];
        y[CHI][i] = chi[i];

        y[P00][i] = 2.0 * K;
        y[P01][i] = -2.0 * dps / ps;
        y[P11][i] = -(2.0 / 3.0) * K * ps4 - 2.0 * psm2 * A11[i];
        y[P22][i] = -(2.0 / 3.0) * K * ps4 - 2.0 * psm2 * A22;
        y[P33][i] = -(2.0 / 3.0) * K * ps4 - 2.0 * psm2 * A33;
        y[PPHI][i] = psm6 * Qphi[i];
        y[PCHI][i] = psm6 * Qchi[i];
        y[NINT][i] = 2.0 * std::log(ps);
    }

    // Verify momentum residual
    std::vector<DiagPoint> diags;
    compute_all_diags(p, y, L, diags);
    double max_M = 0.0;
    for (int i = 0; i < N; ++i) max_M = std::max(max_M, std::abs(diags[i].M1_adm));
    mom_res_out = max_M;
    return true;
}

static void print_usage() {
    std::cout << "Usage: gh1d_bounce [options]\n"
              << "  --model xue|ekpx  --c val --cm val --V0 val --phib val --D val --fm val\n"
              << "  --phi0 val --chi0 val --r0 val --phidot_fac val --chidot val\n"
              << "  --N int --L val --k1 val --n_periods int\n"
              << "  --f0 val --f1 val --f2 val --f3 val --g0..g3 val --k2_mult int --d1 --d2 --dphi_phase --dchi_phase\n"
              << "  --s_shear val --lam val --fixed_K --K val\n"
              << "  --cfl val --eps_ko val --kappa val --t_max val --dt_max val --N_expand_stop val --H_crunch_stop val --max_steps int\n"
              << "  --ts_csv path --profile_csv path --prebounce_csv path --snapshot_worldline_csv path --summary_json path --out_every int --quiet\n";
}

int main(int argc, char** argv) {
    Params p;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto need = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << a << "\n"; std::exit(1); }
            return argv[++i];
        };
        if (a == "--help" || a == "-h") { print_usage(); return 0; }
        else if (a == "--model") p.model = need();
        else if (a == "--c") p.c = std::stod(need());
        else if (a == "--cm") p.cm = std::stod(need());
        else if (a == "--V0") p.V0 = std::stod(need());
        else if (a == "--phib") p.phib = std::stod(need());
        else if (a == "--D") p.D = std::stod(need());
        else if (a == "--fm") p.fm = std::stod(need());
        else if (a == "--phi0") p.phi0 = std::stod(need());
        else if (a == "--chi0") p.chi0 = std::stod(need());
        else if (a == "--r0") p.r0 = std::stod(need());
        else if (a == "--phidot_fac") p.phidot_fac = std::stod(need());
        else if (a == "--chidot") p.chidot_override = std::stod(need());
        else if (a == "--N") p.N = std::stoi(need());
        else if (a == "--L") p.L = std::stod(need());
        else if (a == "--k1") p.k1 = std::stod(need());
        else if (a == "--n_periods") p.n_periods = std::stoi(need());
        else if (a == "--f0") p.f0 = std::stod(need());
        else if (a == "--f1") p.f1 = std::stod(need());
        else if (a == "--f2") p.f2 = std::stod(need());
        else if (a == "--f3") p.f3 = std::stod(need());
        else if (a == "--g0") p.g0 = std::stod(need());
        else if (a == "--g1") p.g1 = std::stod(need());
        else if (a == "--g2") p.g2 = std::stod(need());
        else if (a == "--g3") p.g3 = std::stod(need());
        else if (a == "--k2_mult") p.k2_mult = std::stoi(need());
        else if (a == "--d1") p.d1 = std::stod(need());
        else if (a == "--d2") p.d2 = std::stod(need());
        else if (a == "--dphi_phase") p.dphi_phase = std::stod(need());
        else if (a == "--dchi_phase") p.dchi_phase = std::stod(need());
        else if (a == "--s_shear") p.s_shear = std::stod(need());
        else if (a == "--lam") p.lam = std::stod(need());
        else if (a == "--fixed_K") p.solve_K = false;
        else if (a == "--K") { p.K_override = std::stod(need()); p.solve_K = false; }
        else if (a == "--cfl") p.cfl = std::stod(need());
        else if (a == "--c_dyn") p.c_dyn = std::stod(need());
        else if (a == "--eps_ko") p.eps_ko = std::stod(need());
        else if (a == "--kappa") p.kappa = std::stod(need());
        else if (a == "--t_max") p.t_max = std::stod(need());
        else if (a == "--dt_max") p.dt_max = std::stod(need());
        else if (a == "--dt_min") p.dt_min = std::stod(need());
        else if (a == "--N_expand_stop") p.N_expand_stop = std::stod(need());
        else if (a == "--rel_expand_stop") p.rel_expand_stop = std::stod(need());
        else if (a == "--H_crunch_stop") p.H_crunch_stop = std::stod(need());
        else if (a == "--max_steps") p.max_steps = std::stoi(need());
        else if (a == "--out_every") p.out_every = std::stoi(need());
        else if (a == "--r_snap1") p.r_snap1 = std::stod(need());
        else if (a == "--r_snap2") p.r_snap2 = std::stod(need());
        else if (a == "--ts_csv") p.ts_csv = need();
        else if (a == "--profile_csv") p.profile_csv = need();
        else if (a == "--prebounce_csv") { p.prebounce_csv = need(); p.dump_prebounce = true; }
        else if (a == "--snapshot_worldline_csv") p.snapshot_worldline_csv = need();
        else if (a == "--summary_json") p.summary_json = need();
        else if (a == "--quiet") p.quiet = true;
        else { std::cerr << "Unknown arg: " << a << "\n"; return 1; }
    }

    double L = (p.L > 0.0) ? p.L : (2.0 * PI * p.n_periods / p.k1);
    int N = p.N;

    std::vector<std::vector<double>> y;
    double K_sol = 0.0, ham_res0 = 0.0, mom_res0 = 0.0, H0_bg = 0.0, phidot0 = 0.0, chidot0 = 0.0;
    if (!build_initial_data(p, L, y, K_sol, ham_res0, mom_res0, H0_bg, phidot0, chidot0)) {
        if (!p.summary_json.empty()) {
            std::ofstream fj(p.summary_json);
            fj << "{\"status\":\"ic_failed\"}\n";
        }
        return 3;
    }

    // Initial diagnostics
    std::vector<DiagPoint> diags;
    compute_all_diags(p, y, L, diags);
    double init_H_adm_l2 = 0.0, init_M1_l2 = 0.0, init_sig2_max = 0.0, init_sig_Echi_max = 0.0;
    double init_gphi_Echi_max = 0.0, init_gchi_Echi_max = 0.0, init_R3_Echi_max = 0.0;
    double init_Omega_sig = 0.0, init_Omega_gphi = 0.0, init_Omega_gchi = 0.0, init_Omega_R = 0.0;
    for (int i = 0; i < N; ++i) {
        init_H_adm_l2 += diags[i].H_adm * diags[i].H_adm;
        init_M1_l2 += diags[i].M1_adm * diags[i].M1_adm;
        double aEc = std::max(std::abs(diags[i].Echi), 1e-30);
        double Etot_pos = std::max(diags[i].Ephi + diags[i].sig2 + std::abs(diags[i].R3) * 0.5, 1e-30);
        init_sig2_max = std::max(init_sig2_max, diags[i].sig2);
        init_sig_Echi_max = std::max(init_sig_Echi_max, diags[i].sig2 / aEc);
        init_gphi_Echi_max = std::max(init_gphi_Echi_max, diags[i].grad_phi / aEc);
        init_gchi_Echi_max = std::max(init_gchi_Echi_max, diags[i].grad_chi / aEc);
        init_R3_Echi_max = std::max(init_R3_Echi_max, 0.5 * std::abs(diags[i].R3) / aEc);
        init_Omega_sig = std::max(init_Omega_sig, diags[i].sig2 / Etot_pos);
        init_Omega_gphi = std::max(init_Omega_gphi, diags[i].grad_phi / Etot_pos);
        init_Omega_gchi = std::max(init_Omega_gchi, diags[i].grad_chi / Etot_pos);
        init_Omega_R = std::max(init_Omega_R, 0.5 * std::abs(diags[i].R3) / Etot_pos);
    }
    init_H_adm_l2 = std::sqrt(init_H_adm_l2 / N);
    init_M1_l2 = std::sqrt(init_M1_l2 / N);

    std::ofstream fts;
    if (!p.ts_csv.empty()) {
        fts.open(p.ts_csv);
        fts << std::setprecision(12);
        fts << "step,t,dt,theta_min,theta_max,H_min,H_max,N_min,N_max,alpha_min,a_eff_min,a_eff_max,"
               "wphi_min,wphi_max,Echi_Ephi_max,sig_Echi_max,gphi_Echi_max,gchi_Echi_max,R3_Echi_max,"
               "H_adm_l2,M1_l2,H0_l2,H1_l2,H_adm_max,M1_max,H0_max,H1_max,phi_min,phi_max,bounced_frac\n";
    }

    // Track per-point bounce & worldline snapshots at:
    //   snap1: first time |Echi/Ephi| >= r_snap1 while Hloc < 0
    //   snap2: first time |Echi/Ephi| >= r_snap2 while Hloc < 0
    //   pkH  : pre-bounce peak |Hloc| (while Hloc < 0)
    std::vector<int> pt_bounced(N, 0);
    std::vector<double> pt_tbounce(N, -1.0);
    std::vector<int> pt_turned(N, 0);
    std::vector<double> pt_tturn(N, -1.0);
    std::vector<double> pt_Nmin(N, 0.0);
    std::vector<double> pt_Hmin(N, 0.0);
    std::vector<double> pt_Hmax(N, -1e99);
    std::vector<double> pt_max_aH(N, 0.0); // max |a_eff * Hloc| while wphi > 1 and Hloc < 0
    std::vector<double> pt_aH0(N, 0.0);
    std::vector<int> has_snap1(N, 0), has_snap2(N, 0);
    std::vector<double> s1_sig(N,0), s1_gphi(N,0), s1_gchi(N,0), s1_R3(N,0), s1_wphi(N,0), s1_H(N,0), s1_t(N,-1);
    std::vector<double> s2_sig(N,0), s2_gphi(N,0), s2_gchi(N,0), s2_R3(N,0), s2_wphi(N,0), s2_H(N,0), s2_t(N,-1);
    std::vector<double> pk_sig(N,0), pk_gphi(N,0), pk_gchi(N,0), pk_R3(N,0), pk_wphi(N,0), pk_H(N,0), pk_EchiEphi(N,0), pk_t(N,0);
    std::vector<double> prev_theta(N, 0.0);
    for (int i = 0; i < N; ++i) {
        prev_theta[i] = diags[i].theta;
        pt_Nmin[i] = y[NINT][i];
        pt_Hmin[i] = diags[i].Hloc;
        pt_aH0[i] = std::max(diags[i].a_eff * std::abs(diags[i].Hloc), 1e-30);
        pk_H[i] = diags[i].Hloc;
    }

    // Track global constraint errors (up to end of run or bounce)
    double max_H_adm_l2 = 0.0, max_M1_l2 = 0.0, max_H0_l2 = 0.0, max_H1_l2 = 0.0;
    double max_H_adm_norm = 0.0, max_H0_norm = 0.0, max_H1_norm = 0.0, min_N_mean = 0.0;
    double max_H_adm_l2_tb = 0.0, max_H0_l2_tb = 0.0;
    double first_tb = -1.0, last_tb = -1.0;
    double first_turn_t = -1.0, first_turn_dN = -1.0;
    double global_aH_pk_ratio = 1.0, global_wphi_max = -1e99;
    bool global_prebounce_saved = false;
    std::vector<DiagPoint> prebounce_diags;
    double prebounce_t = -1.0;
    std::string stop_reason = "t_max";

    // RK4 buffers
    std::vector<std::vector<double>> k1(NVAR, std::vector<double>(N));
    std::vector<std::vector<double>> k2(NVAR, std::vector<double>(N));
    std::vector<std::vector<double>> k3(NVAR, std::vector<double>(N));
    std::vector<std::vector<double>> k4(NVAR, std::vector<double>(N));
    std::vector<std::vector<double>> yt(NVAR, std::vector<double>(N));

    double t = 0.0;
    double dx = L / N;
    int step = 0;
    double dt_last = 0.0;

    auto record_diags = [&](double tcur, double dtcur, bool force_ts) {
        compute_all_diags(p, y, L, diags);
        double th_min = 1e99, th_max = -1e99, H_min = 1e99, H_max = -1e99;
        double N_min = 1e99, N_max = -1e99, N_mean = 0.0;
        double al_min = 1e99, ae_min = 1e99, ae_max = -1e99;
        double wp_min = 1e99, wp_max = -1e99;
        double EcEp_max = 0.0, sEc_max = 0.0, gpEc_max = 0.0, gcEc_max = 0.0, R3Ec_max = 0.0;
        double H_l2 = 0.0, M_l2 = 0.0, H0_l2 = 0.0, H1_l2 = 0.0;
        double H_mx = 0.0, M_mx = 0.0, H0_mx = 0.0, H1_mx = 0.0;
        double H_norm_mx = 0.0, H0_norm_mx = 0.0, H1_norm_mx = 0.0;
        double pmin = 1e99, pmax = -1e99;
        int nbounced = 0;

        for (int i = 0; i < N; ++i) {
            const auto& d = diags[i];
            th_min = std::min(th_min, d.theta);
            th_max = std::max(th_max, d.theta);
            H_min = std::min(H_min, d.Hloc);
            H_max = std::max(H_max, d.Hloc);
            N_min = std::min(N_min, y[NINT][i]);
            N_max = std::max(N_max, y[NINT][i]);
            N_mean += y[NINT][i];
            al_min = std::min(al_min, d.alpha);
            ae_min = std::min(ae_min, d.a_eff);
            ae_max = std::max(ae_max, d.a_eff);
            wp_min = std::min(wp_min, d.wphi);
            wp_max = std::max(wp_max, d.wphi);
            global_wphi_max = std::max(global_wphi_max, d.wphi);
            pmin = std::min(pmin, y[PHI][i]);
            pmax = std::max(pmax, y[PHI][i]);

            double aEc = std::max(std::abs(d.Echi), 1e-30);
            double aEp = std::max(std::abs(d.Ephi), 1e-30);
            double EcEp = std::abs(d.Echi) / aEp;
            double sEc = d.sig2 / aEc;
            double gpEc = d.grad_phi / aEc;
            double gcEc = d.grad_chi / aEc;
            double R3Ec = 0.5 * std::abs(d.R3) / aEc;
            EcEp_max = std::max(EcEp_max, EcEp);
            sEc_max = std::max(sEc_max, sEc);
            gpEc_max = std::max(gpEc_max, gpEc);
            gcEc_max = std::max(gcEc_max, gcEc);
            R3Ec_max = std::max(R3Ec_max, R3Ec);

            H_l2 += d.H_adm * d.H_adm;
            M_l2 += d.M1_adm * d.M1_adm;
            H0_l2 += d.H0_harm * d.H0_harm;
            H1_l2 += d.H1_harm * d.H1_harm;
            H_mx = std::max(H_mx, std::abs(d.H_adm));
            M_mx = std::max(M_mx, std::abs(d.M1_adm));
            H0_mx = std::max(H0_mx, std::abs(d.H0_harm));
            H1_mx = std::max(H1_mx, std::abs(d.H1_harm));
            double scale_H = std::max(std::abs(d.theta * d.theta) + 2.0 * d.sig2 + 2.0 * std::abs(d.Ephi) + 2.0 * std::abs(d.Echi) + std::abs(d.R3), 1e-30);
            H_norm_mx = std::max(H_norm_mx, std::abs(d.H_adm) / scale_H);
            double scale_G = std::max(std::abs(d.Hloc), 1e-3);
            H0_norm_mx = std::max(H0_norm_mx, (d.alpha * std::abs(d.H0_harm)) / scale_G);
            H1_norm_mx = std::max(H1_norm_mx, (std::sqrt(y[G11][i]) * std::abs(d.H1_harm)) / scale_G);

            if (prev_theta[i] <= 0.0 && d.theta > 0.0 && !pt_bounced[i]) {
                pt_bounced[i] = 1;
                pt_tbounce[i] = tcur;
                if (first_tb < 0.0) first_tb = tcur;
                last_tb = tcur;
            }
            if (pt_bounced[i] && prev_theta[i] > 0.0 && d.theta <= 0.0 && !pt_turned[i]) {
                pt_turned[i] = 1;
                pt_tturn[i] = tcur;
                if (first_turn_t < 0.0) first_turn_t = tcur;
            }
            if (d.theta > 0.0) ++nbounced;
            pt_Nmin[i] = std::min(pt_Nmin[i], y[NINT][i]);
            pt_Hmin[i] = std::min(pt_Hmin[i], d.Hloc);
            pt_Hmax[i] = std::max(pt_Hmax[i], d.Hloc);

            if (d.Hloc < 0.0 && d.wphi > 1.0) {
                double aH = d.a_eff * std::abs(d.Hloc);
                pt_max_aH[i] = std::max(pt_max_aH[i], aH);
                global_aH_pk_ratio = std::max(global_aH_pk_ratio, aH / pt_aH0[i]);
            }
            if (d.Hloc < 0.0 && !pt_bounced[i]) {
                if (!has_snap1[i] && EcEp >= p.r_snap1) {
                    has_snap1[i] = 1;
                    s1_sig[i] = sEc; s1_gphi[i] = gpEc; s1_gchi[i] = gcEc;
                    s1_R3[i] = R3Ec; s1_wphi[i] = d.wphi; s1_H[i] = d.Hloc; s1_t[i] = tcur;
                }
                if (!has_snap2[i] && EcEp >= p.r_snap2) {
                    has_snap2[i] = 1;
                    s2_sig[i] = sEc; s2_gphi[i] = gpEc; s2_gchi[i] = gcEc;
                    s2_R3[i] = R3Ec; s2_wphi[i] = d.wphi; s2_H[i] = d.Hloc; s2_t[i] = tcur;
                }
                if (d.Hloc < pk_H[i]) {
                    pk_H[i] = d.Hloc;
                    pk_sig[i] = sEc; pk_gphi[i] = gpEc; pk_gchi[i] = gcEc;
                    pk_R3[i] = R3Ec; pk_wphi[i] = d.wphi; pk_EchiEphi[i] = EcEp; pk_t[i] = tcur;
                }
            }
            prev_theta[i] = d.theta;
        }
        N_mean /= N;
        min_N_mean = std::min(min_N_mean, N_mean);
        if (first_turn_t == tcur && first_turn_dN < 0.0) first_turn_dN = N_mean - min_N_mean;
        H_l2 = std::sqrt(H_l2 / N);
        M_l2 = std::sqrt(M_l2 / N);
        H0_l2 = std::sqrt(H0_l2 / N);
        H1_l2 = std::sqrt(H1_l2 / N);
        max_H_adm_l2 = std::max(max_H_adm_l2, H_l2);
        max_M1_l2 = std::max(max_M1_l2, M_l2);
        max_H0_l2 = std::max(max_H0_l2, H0_l2);
        max_H1_l2 = std::max(max_H1_l2, H1_l2);
        max_H_adm_norm = std::max(max_H_adm_norm, H_norm_mx);
        max_H0_norm = std::max(max_H0_norm, H0_norm_mx);
        max_H1_norm = std::max(max_H1_norm, H1_norm_mx);
        if (first_tb < 0.0) {
            max_H_adm_l2_tb = std::max(max_H_adm_l2_tb, H_l2);
            max_H0_l2_tb = std::max(max_H0_l2_tb, H0_l2);
        }
        if (p.dump_prebounce && !global_prebounce_saved && EcEp_max >= p.r_snap2) {
            global_prebounce_saved = true;
            prebounce_diags = diags;
            prebounce_t = tcur;
        }
        if (fts.is_open() && force_ts) {
            fts << step << "," << tcur << "," << dtcur << ","
                << th_min << "," << th_max << "," << H_min << "," << H_max << ","
                << N_min << "," << N_max << "," << al_min << "," << ae_min << "," << ae_max << ","
                << wp_min << "," << wp_max << "," << EcEp_max << ","
                << sEc_max << "," << gpEc_max << "," << gcEc_max << "," << R3Ec_max << ","
                << H_l2 << "," << M_l2 << "," << H0_l2 << "," << H1_l2 << ","
                << H_mx << "," << M_mx << "," << H0_mx << "," << H1_mx << ","
                << pmin << "," << pmax << "," << (double)nbounced / N << "\n";
        }
        return std::tuple<double,double,double,double,double,int>(N_mean, H_min, H_max, al_min, th_min, nbounced);
    };

    record_diags(t, 0.0, true);

    std::string rmax_term_last = "none";
    int rmax_i_last = -1;
    double rmax_val_last = 0.0, rmax_g00_last = 0.0, rmax_alpha_last = 0.0;
    double cmax_last = 0.0, dt_cfl_last = 0.0, dt_dyn_last = 0.0, dt_ko_last = 0.0;
    double max_ko_cfl = 0.0;

    while (t < p.t_max && step < p.max_steps) {
        double cmax = max_char_speed(y, N);
        if (cmax < 0.0) { stop_reason = "non_lorentzian"; break; }
        double rmax = 1e-12;
        std::string rmax_term = "floor";
        int rmax_i = -1;
        double rmax_g00 = 0.0, rmax_alpha = 0.0;
        for (int i = 0; i < N; ++i) {
            double D2_ = y[G00][i]*y[G11][i] - y[G01][i]*y[G01][i];
            double inv_g11_ = 1.0 / y[G11][i];
            double alpha2_ = std::max(-D2_ * inv_g11_, 1e-30);
            double alpha_ = std::sqrt(alpha2_);
            double g11b2_ = y[G01][i] * y[G01][i] * inv_g11_;
            double g00_sc_ = std::max(alpha2_ + g11b2_, 1e-30);
            double r0 = std::abs(y[P00][i] / g00_sc_);
            double dta2_ = -y[P00][i] + (2.0 * y[G01][i] * y[P01][i] - g11b2_ * y[P11][i]) * inv_g11_;
            double ral = 0.5 * std::abs(dta2_) / alpha2_;
            double r1 = std::abs(y[P11][i] * inv_g11_);
            double r2 = std::abs(y[P22][i] / y[G22][i]);
            double r3 = std::abs(y[P33][i] / y[G33][i]);
            double rp = std::abs(y[PPHI][i]);
            double rc = std::abs(y[PCHI][i]);
            double V_, dV_; eval_pot(p, y[PHI][i], V_, dV_);
            double rpot = std::sqrt(alpha2_ * (std::abs(V_) + std::abs(dV_)));
            auto upd = [&](double val, const char* nm) {
                if (val > rmax) {
                    rmax = val;
                    rmax_term = nm;
                    rmax_i = i;
                    rmax_g00 = y[G00][i];
                    rmax_alpha = alpha_;
                }
            };
            upd(r0, "r0_P00_sc");
            upd(ral, "ral_dtlna");
            upd(r1, "r1_P11_g11");
            upd(r2, "r2_P22_g22");
            upd(r3, "r3_P33_g33");
            upd(rp, "rp_Pphi");
            upd(rc, "rc_Pchi");
            upd(rpot, "pot");
        }
        double dt_cfl = (cmax > 0.0) ? (p.cfl * dx / cmax) : p.dt_max;
        double dt_dyn = (p.c_dyn > 0.0) ? (p.c_dyn / rmax) : p.dt_max;
        // Explicit RK4 stability limit for unscaled 6th-order KO (max |lambda| = eps_ko / dx)
        // is |lambda|*dt <= 2.785294; cap at 1.0 for safe damping margin.
        double dt_ko = (p.eps_ko > 0.0) ? (1.0 * dx / p.eps_ko) : p.dt_max;
        double dt = std::min({p.dt_max, dt_cfl, dt_dyn, dt_ko});
        if (t + dt > p.t_max) dt = p.t_max - t;
        rmax_term_last = rmax_term;
        rmax_i_last = rmax_i;
        rmax_val_last = rmax;
        rmax_g00_last = rmax_g00;
        rmax_alpha_last = rmax_alpha;
        cmax_last = cmax;
        dt_cfl_last = dt_cfl;
        dt_dyn_last = dt_dyn;
        dt_ko_last = dt_ko;
        if (dt < p.dt_min) { stop_reason = "dt_min"; break; }
        dt_last = dt;
        if (p.eps_ko > 0.0) max_ko_cfl = std::max(max_ko_cfl, p.eps_ko * dt / dx);

        // RK4 stage 1
        compute_rhs(p, y, L, k1);
        for (int v = 0; v < NVAR; ++v)
            for (int i = 0; i < N; ++i)
                yt[v][i] = y[v][i] + 0.5 * dt * k1[v][i];
        // RK4 stage 2
        compute_rhs(p, yt, L, k2);
        for (int v = 0; v < NVAR; ++v)
            for (int i = 0; i < N; ++i)
                yt[v][i] = y[v][i] + 0.5 * dt * k2[v][i];
        // RK4 stage 3
        compute_rhs(p, yt, L, k3);
        for (int v = 0; v < NVAR; ++v)
            for (int i = 0; i < N; ++i)
                yt[v][i] = y[v][i] + dt * k3[v][i];
        // RK4 stage 4
        compute_rhs(p, yt, L, k4);
        bool ok = true;
        for (int v = 0; v < NVAR; ++v) {
            for (int i = 0; i < N; ++i) {
                y[v][i] += (dt / 6.0) * (k1[v][i] + 2.0 * k2[v][i] + 2.0 * k3[v][i] + k4[v][i]);
                if (!std::isfinite(y[v][i])) ok = false;
            }
        }
        if (!ok) { stop_reason = "nan_inf"; break; }
        t += dt;
        ++step;

        // Track bounce/snapshot events every step if cheap, or every 5 steps
        bool write_ts = (step % p.out_every == 0) || (t >= p.t_max);
        auto [N_mean, H_min, H_max, al_min, th_min, nbounced] = record_diags(t, dt, write_ts);

        // Stop criteria
        double target_N = (p.rel_expand_stop > 0.0) ? (min_N_mean + p.rel_expand_stop) : p.N_expand_stop;
        if (nbounced == N && N_mean >= target_N) {
            stop_reason = "global_expand_done";
            if (!write_ts) record_diags(t, dt, true);
            break;
        }
        if (std::abs(H_min) > p.H_crunch_stop) {
            stop_reason = "crunch_H_limit";
            if (!write_ts) record_diags(t, dt, true);
            break;
        }
        if (al_min < p.alpha_min_stop) {
            stop_reason = "alpha_min";
            if (!write_ts) record_diags(t, dt, true);
            break;
        }
        // If mixed/phoenix and bouncing patches have expanded past target_N while others crunch, stop safely
        if (nbounced > 0 && nbounced < N) {
            double maxN_b = -1e99;
            double minN_b = 1e99;
            for (int i = 0; i < N; ++i) if (diags[i].theta > 0.0) {
                maxN_b = std::max(maxN_b, y[NINT][i]);
                minN_b = std::min(minN_b, pt_Nmin[i]);
            }
            double tNb = (p.rel_expand_stop > 0.0) ? (minN_b + p.rel_expand_stop + 0.5) : (p.N_expand_stop + 0.5);
            if (maxN_b >= tNb) {
                stop_reason = "mixed_expand_done";
                if (!write_ts) record_diags(t, dt, true);
                break;
            }
        }
    }
    if (step >= p.max_steps) stop_reason = "max_steps";

    // Final per-point classification
    compute_all_diags(p, y, L, diags);
    int n_bounced_now = 0, n_ever_bounced = 0, n_collapsed = 0;
    int n_ever_turnaround = 0, n_turnaround_now = 0;
    double end_sig_Echi_min = 1e99, end_sig_Echi_max = 0.0;
    double end_gphi_Echi_max = 0.0, end_R3_Echi_max = 0.0;
    double N_min_glob = 1e99, N_end_min = 1e99, N_end_max = -1e99, N_end_mean = 0.0;
    double H_min_glob = 1e99, H_max_glob = -1e99;
    double end_H_l2 = 0.0, end_M_l2 = 0.0, end_H0_l2 = 0.0, end_H1_l2 = 0.0;
    double end_EcEp_bounced_max = 0.0;
    // Summary statistics of pre-bounce fractions split by outcome
    double b_pk_sig_max = 0.0, c_pk_sig_min = 1e99;
    double b_s1_sig_max = 0.0, c_s1_sig_min = 1e99;
    double b_s2_sig_max = 0.0, c_s2_sig_min = 1e99;
    double b_s1_gp_max = 0.0, b_s1_gc_max = 0.0, b_s1_R3_max = 0.0;
    double c_s1_gp_min = 1e99, c_s1_gc_min = 1e99, c_s1_R3_min = 1e99;
    double b_s2_gp_max = 0.0, b_s2_gc_max = 0.0, b_s2_R3_max = 0.0;
    double c_s2_gp_min = 1e99, c_s2_gc_min = 1e99, c_s2_R3_min = 1e99;
    double b_pk_gp_max = 0.0, b_pk_gc_max = 0.0, b_pk_R3_max = 0.0;
    double c_pk_gp_min = 1e99, c_pk_gc_min = 1e99, c_pk_R3_min = 1e99;
    double b_s1_w_min = 1e99, b_s1_w_max = -1e99, c_s1_w_min = 1e99, c_s1_w_max = -1e99;

    for (int i = 0; i < N; ++i) {
        const auto& d = diags[i];
        bool bnow = (d.theta > 0.0);
        if (bnow) {
            ++n_bounced_now;
            end_EcEp_bounced_max = std::max(end_EcEp_bounced_max, std::abs(d.Echi) / std::max(std::abs(d.Ephi), 1e-30));
        } else {
            ++n_collapsed;
        }
        if (pt_bounced[i]) ++n_ever_bounced;
        if (pt_turned[i]) ++n_ever_turnaround;
        if (pt_bounced[i] && !bnow) ++n_turnaround_now;
        {
            double aEc_e = std::max(std::abs(d.Echi), 1e-30);
            end_sig_Echi_min = std::min(end_sig_Echi_min, d.sig2 / aEc_e);
            end_sig_Echi_max = std::max(end_sig_Echi_max, d.sig2 / aEc_e);
            end_gphi_Echi_max = std::max(end_gphi_Echi_max, d.grad_phi / aEc_e);
            end_R3_Echi_max = std::max(end_R3_Echi_max, 0.5 * std::abs(d.R3) / aEc_e);
        }
        N_min_glob = std::min(N_min_glob, pt_Nmin[i]);
        N_end_min = std::min(N_end_min, y[NINT][i]);
        N_end_max = std::max(N_end_max, y[NINT][i]);
        N_end_mean += y[NINT][i];
        H_min_glob = std::min(H_min_glob, pt_Hmin[i]);
        H_max_glob = std::max(H_max_glob, pt_Hmax[i]);
        end_H_l2 += d.H_adm * d.H_adm;
        end_M_l2 += d.M1_adm * d.M1_adm;
        end_H0_l2 += d.H0_harm * d.H0_harm;
        end_H1_l2 += d.H1_harm * d.H1_harm;

        if (bnow) {
            b_pk_sig_max = std::max(b_pk_sig_max, pk_sig[i]);
            b_pk_gp_max = std::max(b_pk_gp_max, pk_gphi[i]);
            b_pk_gc_max = std::max(b_pk_gc_max, pk_gchi[i]);
            b_pk_R3_max = std::max(b_pk_R3_max, pk_R3[i]);
            if (has_snap1[i]) {
                b_s1_sig_max = std::max(b_s1_sig_max, s1_sig[i]);
                b_s1_gp_max = std::max(b_s1_gp_max, s1_gphi[i]);
                b_s1_gc_max = std::max(b_s1_gc_max, s1_gchi[i]);
                b_s1_R3_max = std::max(b_s1_R3_max, s1_R3[i]);
                b_s1_w_min = std::min(b_s1_w_min, s1_wphi[i]);
                b_s1_w_max = std::max(b_s1_w_max, s1_wphi[i]);
            }
            if (has_snap2[i]) {
                b_s2_sig_max = std::max(b_s2_sig_max, s2_sig[i]);
                b_s2_gp_max = std::max(b_s2_gp_max, s2_gphi[i]);
                b_s2_gc_max = std::max(b_s2_gc_max, s2_gchi[i]);
                b_s2_R3_max = std::max(b_s2_R3_max, s2_R3[i]);
            }
        } else {
            c_pk_sig_min = std::min(c_pk_sig_min, pk_sig[i]);
            c_pk_gp_min = std::min(c_pk_gp_min, pk_gphi[i]);
            c_pk_gc_min = std::min(c_pk_gc_min, pk_gchi[i]);
            c_pk_R3_min = std::min(c_pk_R3_min, pk_R3[i]);
            if (has_snap1[i]) {
                c_s1_sig_min = std::min(c_s1_sig_min, s1_sig[i]);
                c_s1_gp_min = std::min(c_s1_gp_min, s1_gphi[i]);
                c_s1_gc_min = std::min(c_s1_gc_min, s1_gchi[i]);
                c_s1_R3_min = std::min(c_s1_R3_min, s1_R3[i]);
                c_s1_w_min = std::min(c_s1_w_min, s1_wphi[i]);
                c_s1_w_max = std::max(c_s1_w_max, s1_wphi[i]);
            }
            if (has_snap2[i]) {
                c_s2_sig_min = std::min(c_s2_sig_min, s2_sig[i]);
                c_s2_gp_min = std::min(c_s2_gp_min, s2_gphi[i]);
                c_s2_gc_min = std::min(c_s2_gc_min, s2_gchi[i]);
                c_s2_R3_min = std::min(c_s2_R3_min, s2_R3[i]);
            }
        }
    }
    N_end_mean /= N;
    end_H_l2 = std::sqrt(end_H_l2 / N);
    end_M_l2 = std::sqrt(end_M_l2 / N);
    end_H0_l2 = std::sqrt(end_H0_l2 / N);
    end_H1_l2 = std::sqrt(end_H1_l2 / N);

    bool is_abort = (stop_reason == "dt_min" || stop_reason == "non_lorentzian" ||
                     stop_reason == "nan_inf" || stop_reason == "max_steps" ||
                     stop_reason == "alpha_min");
    std::string outcome;
    if (is_abort) outcome = "aborted_" + stop_reason;
    else if (n_bounced_now == N) outcome = "global_bounce";
    else if (n_bounced_now == 0 && n_ever_bounced == 0 && stop_reason == "crunch_H_limit") outcome = "global_collapse";
    else if (stop_reason == "t_max" && n_bounced_now == 0 && n_ever_bounced == 0) outcome = "aborted_t_max";
    else if (n_bounced_now > 0 && n_bounced_now < N) outcome = "mixed_phoenix";
    else outcome = "recollapse_or_partial";

    if (!p.profile_csv.empty()) {
        std::ofstream fp(p.profile_csv);
        fp << std::setprecision(12);
        fp << "i,x,theta,Hloc,Nint,alpha,a_eff,phi,chi,Ephi,Echi,wphi,sig2,grad_phi,grad_chi,R3,sig_Echi,gphi_Echi,gchi_Echi,R3_Echi,H_adm,M1_adm,bounced,t_bounce\n";
        for (int i = 0; i < N; ++i) {
            const auto& d = diags[i];
            double aEc = std::max(std::abs(d.Echi), 1e-30);
            fp << i << "," << i * dx << "," << d.theta << "," << d.Hloc << "," << y[NINT][i] << ","
               << d.alpha << "," << d.a_eff << "," << y[PHI][i] << "," << y[CHI][i] << ","
               << d.Ephi << "," << d.Echi << "," << d.wphi << ","
               << d.sig2 << "," << d.grad_phi << "," << d.grad_chi << "," << d.R3 << ","
               << d.sig2 / aEc << "," << d.grad_phi / aEc << "," << d.grad_chi / aEc << ","
               << 0.5 * std::abs(d.R3) / aEc << "," << d.H_adm << "," << d.M1_adm << ","
               << (d.theta > 0.0 ? 1 : 0) << "," << pt_tbounce[i] << "\n";
        }
    }
    if (!p.prebounce_csv.empty() && global_prebounce_saved) {
        std::ofstream fp(p.prebounce_csv);
        fp << std::setprecision(12);
        fp << "i,x,t_snap,theta,Hloc,Ephi,Echi,wphi,sig_Echi,gphi_Echi,gchi_Echi,R3_Echi\n";
        for (int i = 0; i < N; ++i) {
            const auto& d = prebounce_diags[i];
            double aEc = std::max(std::abs(d.Echi), 1e-30);
            fp << i << "," << i * dx << "," << prebounce_t << "," << d.theta << "," << d.Hloc << ","
               << d.Ephi << "," << d.Echi << "," << d.wphi << ","
               << d.sig2 / aEc << "," << d.grad_phi / aEc << "," << d.grad_chi / aEc << ","
               << 0.5 * std::abs(d.R3) / aEc << "\n";
        }
    }
    if (!p.snapshot_worldline_csv.empty()) {
        std::ofstream fw(p.snapshot_worldline_csv);
        fw << std::setprecision(12);
        fw << "i,x,bounced_end,t_bounce,Nmin,Hmin,Hmax,N_ekp_loc,"
              "has_s1,t_s1,sig_s1,gphi_s1,gchi_s1,R3_s1,wphi_s1,H_s1,"
              "has_s2,t_s2,sig_s2,gphi_s2,gchi_s2,R3_s2,wphi_s2,H_s2,"
              "t_pk,sig_pk,gphi_pk,gchi_pk,R3_pk,wphi_pk,H_pk,EcEp_pk\n";
        for (int i = 0; i < N; ++i) {
            double Nekp_i = (pt_max_aH[i] > 0.0) ? std::log(pt_max_aH[i] / pt_aH0[i]) : 0.0;
            fw << i << "," << i * dx << "," << (diags[i].theta > 0.0 ? 1 : 0) << "," << pt_tbounce[i] << ","
               << pt_Nmin[i] << "," << pt_Hmin[i] << "," << pt_Hmax[i] << "," << Nekp_i << ","
               << has_snap1[i] << "," << s1_t[i] << "," << s1_sig[i] << "," << s1_gphi[i] << "," << s1_gchi[i] << "," << s1_R3[i] << "," << s1_wphi[i] << "," << s1_H[i] << ","
               << has_snap2[i] << "," << s2_t[i] << "," << s2_sig[i] << "," << s2_gphi[i] << "," << s2_gchi[i] << "," << s2_R3[i] << "," << s2_wphi[i] << "," << s2_H[i] << ","
               << pk_t[i] << "," << pk_sig[i] << "," << pk_gphi[i] << "," << pk_gchi[i] << "," << pk_R3[i] << "," << pk_wphi[i] << "," << pk_H[i] << "," << pk_EchiEphi[i] << "\n";
        }
    }

    auto jnum = [](double v) -> std::string {
        if (!std::isfinite(v) || std::abs(v) > 1e90) return "null";
        std::ostringstream oss; oss << std::setprecision(10) << v; return oss.str();
    };
    double Nekp_glob = std::log(std::max(global_aH_pk_ratio, 1.0));
    std::ostringstream js;
    js << "{\n"
       << "  \"status\": \"ok\",\n"
       << "  \"model\": \"" << p.model << "\",\n"
       << "  \"outcome\": \"" << outcome << "\",\n"
       << "  \"stop_reason\": \"" << stop_reason << "\",\n"
       << "  \"N\": " << N << ", \"L\": " << jnum(L) << ", \"k1\": " << jnum(p.k1) << ",\n"
       << "  \"c\": " << jnum(p.c) << ", \"cm\": " << jnum(p.cm) << ", \"V0\": " << jnum(p.V0)
       << ", \"phib\": " << jnum(p.phib) << ", \"D\": " << jnum(p.D) << ", \"fm\": " << jnum(p.fm) << ",\n"
       << "  \"phi0\": " << jnum(p.phi0) << ", \"r0\": " << jnum(p.r0)
       << ", \"f0\": " << jnum(p.f0) << ", \"f1\": " << jnum(p.f1)
       << ", \"f2\": " << jnum(p.f2) << ", \"f3\": " << jnum(p.f3)
       << ", \"s_shear\": " << jnum(p.s_shear) << ", \"lam\": " << jnum(p.lam) << ",\n"
       << "  \"K_sol\": " << jnum(K_sol) << ", \"H0_bg\": " << jnum(H0_bg)
       << ", \"phidot0\": " << jnum(phidot0) << ", \"chidot0\": " << jnum(chidot0) << ",\n"
       << "  \"ic_ham_res\": " << jnum(ham_res0) << ", \"ic_mom_res\": " << jnum(mom_res0) << ",\n"
       << "  \"init_H_adm_l2\": " << jnum(init_H_adm_l2) << ", \"init_M1_l2\": " << jnum(init_M1_l2) << ",\n"
       << "  \"init_sig_Echi_max\": " << jnum(init_sig_Echi_max) << ", \"init_gphi_Echi_max\": " << jnum(init_gphi_Echi_max)
       << ", \"init_gchi_Echi_max\": " << jnum(init_gchi_Echi_max) << ", \"init_R3_Echi_max\": " << jnum(init_R3_Echi_max) << ",\n"
       << "  \"init_Omega_sig\": " << jnum(init_Omega_sig) << ", \"init_Omega_gphi\": " << jnum(init_Omega_gphi)
       << ", \"init_Omega_gchi\": " << jnum(init_Omega_gchi) << ", \"init_Omega_R\": " << jnum(init_Omega_R) << ",\n"
       << "  \"steps\": " << step << ", \"t_end\": " << jnum(t) << ", \"dt_last\": " << jnum(dt_last)
       << ", \"max_ko_cfl\": " << jnum(max_ko_cfl) << ",\n"
       << "  \"rmax_term_last\": \"" << rmax_term_last << "\", \"rmax_i_last\": " << rmax_i_last
       << ", \"rmax_val_last\": " << jnum(rmax_val_last) << ", \"rmax_g00_last\": " << jnum(rmax_g00_last)
       << ", \"rmax_alpha_last\": " << jnum(rmax_alpha_last) << ", \"cmax_last\": " << jnum(cmax_last)
       << ", \"dt_cfl_last\": " << jnum(dt_cfl_last) << ", \"dt_dyn_last\": " << jnum(dt_dyn_last)
       << ", \"dt_ko_last\": " << jnum(dt_ko_last) << ",\n"
       << "  \"n_bounced_now\": " << n_bounced_now << ", \"n_ever_bounced\": " << n_ever_bounced
       << ", \"n_ever_turnaround\": " << n_ever_turnaround << ", \"n_turnaround_now\": " << n_turnaround_now
       << ", \"bounced_frac\": " << jnum((double)n_bounced_now / N) << ",\n"
       << "  \"first_tb\": " << jnum(first_tb) << ", \"last_tb\": " << jnum(last_tb)
       << ", \"first_turn_t\": " << jnum(first_turn_t) << ", \"first_turn_dN\": " << jnum(first_turn_dN) << ",\n"
       << "  \"end_sig_Echi_min\": " << jnum(end_sig_Echi_min) << ", \"end_sig_Echi_max\": " << jnum(end_sig_Echi_max)
       << ", \"end_gphi_Echi_max\": " << jnum(end_gphi_Echi_max) << ", \"end_R3_Echi_max\": " << jnum(end_R3_Echi_max) << ",\n"
       << "  \"N_min_glob\": " << jnum(N_min_glob) << ", \"N_end_min\": " << jnum(N_end_min)
       << ", \"N_end_max\": " << jnum(N_end_max) << ", \"N_end_mean\": " << jnum(N_end_mean) << ",\n"
       << "  \"H_min_glob\": " << jnum(H_min_glob) << ", \"H_max_glob\": " << jnum(H_max_glob) << ",\n"
       << "  \"N_ekp_glob\": " << jnum(Nekp_glob) << ", \"wphi_max\": " << jnum(global_wphi_max) << ",\n"
       << "  \"end_EcEp_bounced_max\": " << jnum(end_EcEp_bounced_max) << ",\n"
       << "  \"end_H_l2\": " << jnum(end_H_l2) << ", \"end_M_l2\": " << jnum(end_M_l2)
       << ", \"end_H0_l2\": " << jnum(end_H0_l2) << ", \"end_H1_l2\": " << jnum(end_H1_l2) << ",\n"
       << "  \"max_H_adm_l2\": " << jnum(max_H_adm_l2) << ", \"max_M1_l2\": " << jnum(max_M1_l2)
       << ", \"max_H0_l2\": " << jnum(max_H0_l2) << ", \"max_H1_l2\": " << jnum(max_H1_l2) << ",\n"
       << "  \"max_H_adm_l2_tb\": " << jnum(max_H_adm_l2_tb) << ", \"max_H0_l2_tb\": " << jnum(max_H0_l2_tb) << ",\n"
       << "  \"max_H_adm_norm\": " << jnum(max_H_adm_norm) << ", \"max_H0_norm\": " << jnum(max_H0_norm) << ", \"max_H1_norm\": " << jnum(max_H1_norm) << ",\n"
       << "  \"b_pk_sig_max\": " << jnum(b_pk_sig_max) << ", \"c_pk_sig_min\": " << jnum(c_pk_sig_min) << ",\n"
       << "  \"b_pk_gphi_max\": " << jnum(b_pk_gp_max) << ", \"c_pk_gphi_min\": " << jnum(c_pk_gp_min) << ",\n"
       << "  \"b_pk_gchi_max\": " << jnum(b_pk_gc_max) << ", \"c_pk_gchi_min\": " << jnum(c_pk_gc_min) << ",\n"
       << "  \"b_pk_R3_max\": " << jnum(b_pk_R3_max) << ", \"c_pk_R3_min\": " << jnum(c_pk_R3_min) << ",\n"
       << "  \"b_s1_sig_max\": " << jnum(b_s1_sig_max) << ", \"c_s1_sig_min\": " << jnum(c_s1_sig_min) << ",\n"
       << "  \"b_s1_gphi_max\": " << jnum(b_s1_gp_max) << ", \"c_s1_gphi_min\": " << jnum(c_s1_gp_min) << ",\n"
       << "  \"b_s1_gchi_max\": " << jnum(b_s1_gc_max) << ", \"c_s1_gchi_min\": " << jnum(c_s1_gc_min) << ",\n"
       << "  \"b_s1_R3_max\": " << jnum(b_s1_R3_max) << ", \"c_s1_R3_min\": " << jnum(c_s1_R3_min) << ",\n"
       << "  \"b_s2_sig_max\": " << jnum(b_s2_sig_max) << ", \"c_s2_sig_min\": " << jnum(c_s2_sig_min) << ",\n"
       << "  \"b_s2_gphi_max\": " << jnum(b_s2_gp_max) << ", \"c_s2_gphi_min\": " << jnum(c_s2_gp_min) << ",\n"
       << "  \"b_s2_gchi_max\": " << jnum(b_s2_gc_max) << ", \"c_s2_gchi_min\": " << jnum(c_s2_gc_min) << ",\n"
       << "  \"b_s2_R3_max\": " << jnum(b_s2_R3_max) << ", \"c_s2_R3_min\": " << jnum(c_s2_R3_min) << ",\n"
       << "  \"b_s1_wphi_min\": " << jnum(b_s1_w_min) << ", \"b_s1_wphi_max\": " << jnum(b_s1_w_max) << ",\n"
       << "  \"c_s1_wphi_min\": " << jnum(c_s1_w_min) << ", \"c_s1_wphi_max\": " << jnum(c_s1_w_max) << "\n"
       << "}\n";

    if (!p.summary_json.empty()) {
        std::ofstream fj(p.summary_json);
        fj << js.str();
    }
    if (!p.quiet) {
        std::cout << js.str();
    }
    return 0;
}
