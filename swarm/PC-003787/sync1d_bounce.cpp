// sync1d_bounce.cpp — Standalone 1+1D planar full-GR synchronous-gauge (alpha = 1, beta^1 = 0)
// proper-time solver for ekpyrotic smoothing connected continuously to a ghost-field bounce.
//
// Uses exact log-metric variables (a = ln g11, b = ln g22, c = ln g33), mixed extrinsic curvature
// (k1 = K^1_1, k2 = K^2_2, k3 = K^3_3), and scalar fields (phi, d_tau phi, chi, d_tau chi).
// Eliminating b_xx + c_xx from d_tau k1 via the exact 1+1D identity
//   ^(3)R_11 = (A/2) ^(3)R + b' c' / (4)  [with ^(3)R substituted from the Hamiltonian constraint]
// yields a strictly hyperbolic evolution & constraint-propagation system (characteristic speeds
// +-exp(-a/2) and 0) in exact proper time tau along hypersurface-orthogonal geodesic worldlines.
//
// Starts from the exact same York-Lichnerowicz periodic CMC initial data as gh1d_bounce.cpp.
// Build: g++ -O3 -std=c++17 -Wall -Wextra -o sync1d_bounce sync1d_bounce.cpp -lm

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

static constexpr double PI = 3.1415926535897932384626433832795;

enum SVar {
    LA = 0, LB, LC,     // ln(g11), ln(g22), ln(g33)
    K1, K2, K3,         // K^1_1, K^2_2, K^3_3
    SPHI, SCHI,
    PT, CT,             // d_tau phi, d_tau chi
    NSVAR
};

struct Params {
    std::string model = "ekpx";
    double c = 4.0;
    double cm = std::sqrt(3.0);
    double V0 = 0.1;
    double phib = 0.0;
    double D = 0.5;
    double fm = 0.51;

    double phi0 = 0.8;
    double chi0 = 0.0;
    double r0 = 30.0;
    double phidot_fac = 1.0;
    double chidot_override = -1.0;
    bool use_ekp_ic = true;

    int N = 256;
    double L = -1.0;
    double k1 = 0.01;
    int n_periods = 1;
    double f0 = 0.0, f1 = 0.0, f2 = 0.0, f3 = 0.0;
    double g0 = 0.0, g1 = 0.0, g2 = 0.0, g3 = 0.0;
    int k2_mult = 2;
    double d1 = 0.0, d2 = 0.0;
    double dphi_phase = 0.0, dchi_phase = 0.0;
    double s_shear = 0.0;
    double lam = -0.3;
    bool solve_K = true;
    double K_override = -1.0;

    // Numerics (proper time tau!)
    double cfl = 0.35;
    double c_dyn = 0.02;
    double eps_ko = 0.1;
    double tau_max = 40.0;
    double dt_max = 0.05;
    double dt_min = 1e-9;
    double rel_expand_stop = -1.0;
    double H_crunch_stop = 500.0;
    int max_steps = 400000;
    int out_every = 200;

    std::string ts_csv = "";
    std::string profile_csv = "";
    std::string summary_json = "";
    bool quiet = false;
};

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
        V = -p.V0 * ec * s + V1 * em * oms;
        dV = p.V0 * p.c * ec * s - p.V0 * ec * ds
           - V1 * p.cm * em * oms - V1 * em * ds;
    }
}

inline double dx1_4(const double* f, int i, int N, double inv_dx) {
    int im2 = (i - 2 + N) % N, im1 = (i - 1 + N) % N;
    int ip1 = (i + 1) % N, ip2 = (i + 2) % N;
    return (f[im2] - 8.0 * f[im1] + 8.0 * f[ip1] - f[ip2]) * (inv_dx / 12.0);
}

inline double dx2_4(const double* f, int i, int N, double inv_dx2) {
    int im2 = (i - 2 + N) % N, im1 = (i - 1 + N) % N;
    int ip1 = (i + 1) % N, ip2 = (i + 2) % N;
    return (-f[im2] + 16.0 * f[im1] - 30.0 * f[i] + 16.0 * f[ip1] - f[ip2]) * (inv_dx2 / 12.0);
}

inline double ko6(const double* f, int i, int N, double eps_ko, double inv_dx) {
    if (eps_ko == 0.0) return 0.0;
    int im3 = (i - 3 + N) % N, im2 = (i - 2 + N) % N, im1 = (i - 1 + N) % N;
    int ip1 = (i + 1) % N, ip2 = (i + 2) % N, ip3 = (i + 3) % N;
    double st = f[im3] - 6.0 * f[im2] + 15.0 * f[im1] - 20.0 * f[i]
              + 15.0 * f[ip1] - 6.0 * f[ip2] + f[ip3];
    return (eps_ko / 64.0) * inv_dx * st;
}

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
    u[0] = gamma; u[n - 1] = c[n - 1];
    std::vector<double> cp(n), rp(n), up(n);
    cp[0] = c[0] / bb[0]; rp[0] = rhs[0] / bb[0]; up[0] = u[0] / bb[0];
    for (int i = 1; i < n; ++i) {
        double m = bb[i] - a[i] * cp[i - 1];
        cp[i] = (i < n - 1) ? c[i] / m : 0.0;
        rp[i] = (rhs[i] - a[i] * rp[i - 1]) / m;
        up[i] = (u[i] - a[i] * up[i - 1]) / m;
    }
    std::vector<double> y(n), z(n);
    y[n - 1] = rp[n - 1]; z[n - 1] = up[n - 1];
    for (int i = n - 2; i >= 0; --i) {
        y[i] = rp[i] - cp[i] * y[i + 1];
        z[i] = up[i] - cp[i] * z[i + 1];
    }
    double v0 = 1.0, vn = a[0] / gamma;
    double fact = (v0 * y[0] + vn * y[n - 1]) / (1.0 + v0 * z[0] + vn * z[n - 1]);
    x.resize(n);
    for (int i = 0; i < n; ++i) x[i] = y[i] - fact * z[i];
}

static void background_ic(const Params& p, double& phidot0, double& chidot0, double& H0, double& rhop0) {
    double V, dV;
    eval_pot(p, p.phi0, V, dV);
    if (p.model == "xue") {
        phidot0 = -std::sqrt(2.0 * p.c * p.c * V / (6.0 - p.c * p.c)) * p.phidot_fac;
        rhop0 = 0.5 * phidot0 * phidot0 + V;
    } else if (p.use_ekp_ic) {
        double Vek = p.V0 * std::exp(-p.c * p.phi0);
        phidot0 = -std::sqrt(2.0 * Vek * p.c * p.c / (p.c * p.c - 6.0)) * p.phidot_fac;
        rhop0 = 0.5 * phidot0 * phidot0 + V;
    } else {
        phidot0 = -std::sqrt(2.0 * std::max(-V, 1e-6) * p.c * p.c / (p.c * p.c - 6.0)) * p.phidot_fac;
        rhop0 = 0.5 * phidot0 * phidot0 + V;
    }
    if (p.chidot_override > 0.0) chidot0 = p.chidot_override;
    else {
        if (rhop0 <= 0.0) { std::cerr << "ERROR: rho_phi0 <= 0\n"; std::exit(2); }
        chidot0 = std::sqrt(2.0 * rhop0 / p.r0);
    }
    double rhotot = rhop0 - 0.5 * chidot0 * chidot0 + p.s_shear * p.s_shear * (1.0 + p.lam + p.lam * p.lam);
    if (rhotot <= 0.0) { std::cerr << "ERROR: rho_tot0 <= 0\n"; std::exit(2); }
    H0 = -std::sqrt(rhotot / 3.0);
}

static bool build_initial_data(const Params& p, double L,
                               std::vector<std::vector<double>>& y,
                               double& K_sol, double& ham_res_out) {
    int N = p.N;
    double dx = L / N;
    double inv_dx2 = 1.0 / (dx * dx);
    double phidot0, chidot0, H0_bg, rhop0;
    background_ic(p, phidot0, chidot0, H0_bg, rhop0);

    double m1 = p.k1, m2 = p.k2_mult * p.k1;
    std::vector<double> phi(N), chi(N), Qphi(N), Qchi(N), dphi(N), dchi(N), A11(N), A2(N), Varr(N);
    for (int i = 0; i < N; ++i) {
        double x = i * dx;
        double c1 = std::cos(m1 * x + p.d1), c2 = std::cos(m2 * x + p.d2);
        double c1p = std::cos(m1 * x + p.d1 + p.dphi_phase);
        double c1c = std::cos(m1 * x + p.d1 + p.dchi_phase);
        Qphi[i] = phidot0 + p.f0 * c1 + p.g0 * c2;
        phi[i]  = p.phi0  + p.f1 * c1p + p.g1 * c2;
        Qchi[i] = chidot0 + p.f2 * c1 + p.g2 * c2;
        chi[i]  = p.chi0  + p.f3 * c1c + p.g3 * c2;
        double s2 = std::sin(m2 * x + p.d2);
        dphi[i] = -m1 * p.f1 * std::sin(m1 * x + p.d1 + p.dphi_phase) - m2 * p.g1 * s2;
        dchi[i] = -m1 * p.f3 * std::sin(m1 * x + p.d1 + p.dchi_phase) - m2 * p.g3 * s2;
    }
    std::vector<double> rhsA(N);
    double mean_rhsA = 0.0;
    for (int i = 0; i < N; ++i) { rhsA[i] = -Qphi[i] * dphi[i] + Qchi[i] * dchi[i]; mean_rhsA += rhsA[i]; }
    if (std::abs(mean_rhsA / N) > 1e-10) { std::cerr << "ERROR: net momentum != 0\n"; return false; }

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
        ac *= 2.0 / N; bs *= 2.0 / N;
        if (std::abs(ac) + std::abs(bs) < 1e-15) continue;
        for (int i = 0; i < N; ++i) {
            double ang = k * i * dx;
            A11[i] += (ac / k) * std::sin(ang) - (bs / k) * std::cos(ang);
        }
    }
    double lam_fac = 1.0 + p.lam * p.lam + (1.0 + p.lam) * (1.0 + p.lam);
    std::vector<double> c7(N), c1v(N);
    for (int i = 0; i < N; ++i) {
        A2[i] = lam_fac * A11[i] * A11[i];
        double V, dV; eval_pot(p, phi[i], V, dV); Varr[i] = V;
        c7[i] = 0.125 * (A2[i] + Qphi[i] * Qphi[i] - Qchi[i] * Qchi[i]);
        c1v[i] = 0.125 * (dphi[i] * dphi[i] - dchi[i] * dchi[i]);
    }
    double K = (p.K_override > 0.0 && !p.solve_K) ? p.K_override : (-3.0 * H0_bg);
    if (p.solve_K) {
        double sum_rhs = 0.0;
        for (int i = 0; i < N; ++i) sum_rhs += c7[i] + 0.25 * Varr[i] + c1v[i];
        double K2_est = 12.0 * (sum_rhs / N);
        if (K2_est <= 0.0) { std::cerr << "ERROR: K^2 <= 0\n"; return false; }
        K = std::sqrt(K2_est);
    }
    std::vector<double> Psi(N, 1.0), F(N), dPsi(N), a_tri(N), d_tri(N), c_tri(N);
    auto eval_F = [&](const std::vector<double>& Ps, double Kval, std::vector<double>& outF) -> double {
        double mx = 0.0;
        for (int i = 0; i < N; ++i) {
            double ps = Ps[i], ps2 = dx2_4(Ps.data(), i, N, inv_dx2);
            double c5 = (Kval * Kval - 3.0 * Varr[i]) / 12.0;
            outF[i] = ps2 + c7[i] * std::pow(ps, -7.0) - c5 * std::pow(ps, 5.0) + c1v[i] * ps;
            mx = std::max(mx, std::abs(outF[i]));
        }
        return mx;
    };
    bool converged = false;
    for (int it = 0; it < 80; ++it) {
        double res = eval_F(Psi, K, F);
        double mean_psi = 0.0; for (int i = 0; i < N; ++i) mean_psi += Psi[i]; mean_psi /= N;
        double gres = p.solve_K ? std::abs(mean_psi - 1.0) : 0.0;
        if (res < 1e-12 && gres < 1e-12) { converged = true; ham_res_out = res; break; }
        for (int i = 0; i < N; ++i) {
            double ps = Psi[i], c5 = (K * K - 3.0 * Varr[i]) / 12.0;
            a_tri[i] = inv_dx2; c_tri[i] = inv_dx2;
            d_tri[i] = -2.0 * inv_dx2 - 7.0 * c7[i] * std::pow(ps, -8.0) - 5.0 * c5 * std::pow(ps, 4.0) + c1v[i];
        }
        if (!p.solve_K) {
            std::vector<double> mrhs(N); for (int i = 0; i < N; ++i) mrhs[i] = -F[i];
            solve_cyclic_tridiag(a_tri, d_tri, c_tri, mrhs, dPsi);
            double step = 1.0;
            while (step > 1e-4) {
                bool ok = true;
                for (int i = 0; i < N; ++i) if (Psi[i] + step * dPsi[i] <= 0.05) { ok = false; break; }
                if (ok) break;
                step *= 0.5;
            }
            for (int i = 0; i < N; ++i) Psi[i] += step * dPsi[i];
        } else {
            std::vector<double> mrhs(N), bvec(N), u1(N), u2(N);
            for (int i = 0; i < N; ++i) { mrhs[i] = -F[i]; bvec[i] = (K / 6.0) * std::pow(Psi[i], 5.0); }
            solve_cyclic_tridiag(a_tri, d_tri, c_tri, mrhs, u1);
            solve_cyclic_tridiag(a_tri, d_tri, c_tri, bvec, u2);
            double s1 = 0.0, s2 = 0.0;
            for (int i = 0; i < N; ++i) { s1 += u1[i]; s2 += u2[i]; }
            s1 /= N; s2 /= N;
            double dK = (-(mean_psi - 1.0) - s1) / s2;
            double step = 1.0;
            while (step > 1e-4) {
                bool ok = (K + step * dK > 0.0);
                if (ok) for (int i = 0; i < N; ++i) if (Psi[i] + step * (u1[i] + dK * u2[i]) <= 0.05) { ok = false; break; }
                if (ok) break;
                step *= 0.5;
            }
            for (int i = 0; i < N; ++i) Psi[i] += step * (u1[i] + dK * u2[i]);
            K += step * dK;
        }
    }
    if (!converged) {
        ham_res_out = eval_F(Psi, K, F);
        if (ham_res_out > 1e-8) return false;
    }
    K_sol = K;
    y.assign(NSVAR, std::vector<double>(N, 0.0));
    for (int i = 0; i < N; ++i) {
        double ps = Psi[i];
        double lps4 = 4.0 * std::log(ps);
        double psm6 = std::pow(ps, -6.0);
        y[LA][i] = lps4; y[LB][i] = lps4; y[LC][i] = lps4;
        y[K1][i] = K / 3.0 + psm6 * A11[i];
        y[K2][i] = K / 3.0 + psm6 * p.lam * A11[i];
        y[K3][i] = K / 3.0 - psm6 * (1.0 + p.lam) * A11[i];
        y[SPHI][i] = phi[i];
        y[SCHI][i] = chi[i];
        y[PT][i] = psm6 * Qphi[i];
        y[CT][i] = psm6 * Qchi[i];
    }
    return true;
}

static void compute_rhs(const Params& p, const std::vector<std::vector<double>>& y,
                        double L, std::vector<std::vector<double>>& rhs) {
    int N = p.N;
    double dx = L / N, inv_dx = 1.0 / dx, inv_dx2 = inv_dx * inv_dx;
    const double* aa = y[LA].data(); const double* ba = y[LB].data(); const double* ca = y[LC].data();
    const double* k1a = y[K1].data(); const double* k2a = y[K2].data(); const double* k3a = y[K3].data();
    const double* phia = y[SPHI].data(); const double* chia = y[SCHI].data();
    const double* pta = y[PT].data(); const double* cta = y[CT].data();

    for (int i = 0; i < N; ++i) {
        double a = aa[i], k1 = k1a[i], k2 = k2a[i], k3 = k3a[i];
        double phi = phia[i], pt = pta[i], ct = cta[i];
        double ema = std::exp(-a);
        double ax = dx1_4(aa, i, N, inv_dx);
        double bx = dx1_4(ba, i, N, inv_dx);
        double cx = dx1_4(ca, i, N, inv_dx);
        double bxx = dx2_4(ba, i, N, inv_dx2);
        double cxx = dx2_4(ca, i, N, inv_dx2);
        double phix = dx1_4(phia, i, N, inv_dx);
        double chix = dx1_4(chia, i, N, inv_dx);
        double phixx = dx2_4(phia, i, N, inv_dx2);
        double chixx = dx2_4(chia, i, N, inv_dx2);
        double V, dV; eval_pot(p, phi, V, dV);
        double K = k1 + k2 + k3;

        rhs[LA][i] = -2.0 * k1 + ko6(aa, i, N, p.eps_ko, inv_dx);
        rhs[LB][i] = -2.0 * k2 + ko6(ba, i, N, p.eps_ko, inv_dx);
        rhs[LC][i] = -2.0 * k3 + ko6(ca, i, N, p.eps_ko, inv_dx);
        rhs[K1][i] = k1 * k1 - k2 * k3 + 0.5 * (pt * pt - ct * ct)
                   + ema * (0.5 * (chix * chix - phix * phix) + 0.25 * bx * cx)
                   + ko6(k1a, i, N, p.eps_ko, inv_dx);
        rhs[K2][i] = k2 * K - V + ema * (-0.5 * bxx - 0.25 * bx * bx - 0.25 * bx * cx + 0.25 * ax * bx)
                   + ko6(k2a, i, N, p.eps_ko, inv_dx);
        rhs[K3][i] = k3 * K - V + ema * (-0.5 * cxx - 0.25 * cx * cx - 0.25 * bx * cx + 0.25 * ax * cx)
                   + ko6(k3a, i, N, p.eps_ko, inv_dx);
        rhs[SPHI][i] = pt + ko6(phia, i, N, p.eps_ko, inv_dx);
        rhs[SCHI][i] = ct + ko6(chia, i, N, p.eps_ko, inv_dx);
        rhs[PT][i] = K * pt - dV + ema * (phixx + 0.5 * (bx + cx - ax) * phix)
                   + ko6(pta, i, N, p.eps_ko, inv_dx);
        rhs[CT][i] = K * ct + ema * (chixx + 0.5 * (bx + cx - ax) * chix)
                   + ko6(cta, i, N, p.eps_ko, inv_dx);
    }
}

struct SDiag {
    double Hloc, Nloc, sig2, Ephi, Echi, grad_phi, R3, H_adm, M1_adm, H_norm;
};

static void compute_diags(const Params& p, const std::vector<std::vector<double>>& y,
                          double L, std::vector<SDiag>& out) {
    int N = p.N;
    double dx = L / N, inv_dx = 1.0 / dx, inv_dx2 = inv_dx * inv_dx;
    out.resize(N);
    for (int i = 0; i < N; ++i) {
        double a = y[LA][i], b = y[LB][i], c = y[LC][i];
        double k1 = y[K1][i], k2 = y[K2][i], k3 = y[K3][i];
        double phi = y[SPHI][i], pt = y[PT][i], ct = y[CT][i];
        double ema = std::exp(-a);
        double ax = dx1_4(y[LA].data(), i, N, inv_dx);
        double bx = dx1_4(y[LB].data(), i, N, inv_dx);
        double cx = dx1_4(y[LC].data(), i, N, inv_dx);
        double bxx = dx2_4(y[LB].data(), i, N, inv_dx2);
        double cxx = dx2_4(y[LC].data(), i, N, inv_dx2);
        double dk2x = dx1_4(y[K2].data(), i, N, inv_dx);
        double dk3x = dx1_4(y[K3].data(), i, N, inv_dx);
        double phix = dx1_4(y[SPHI].data(), i, N, inv_dx);
        double chix = dx1_4(y[SCHI].data(), i, N, inv_dx);
        double V, dV; eval_pot(p, phi, V, dV);
        double K = k1 + k2 + k3;
        double Hloc = -K / 3.0;
        double s1 = k1 - K / 3.0, s2 = k2 - K / 3.0, s3 = k3 - K / 3.0;
        double sig2 = 0.5 * (s1 * s1 + s2 * s2 + s3 * s3);
        double gphi = 0.5 * ema * phix * phix;
        double gchi = 0.5 * ema * chix * chix;
        double Ephi = 0.5 * pt * pt + gphi + V;
        double Echi = -(0.5 * ct * ct + gchi);
        double R3 = 0.5 * ema * ((bx + cx) * ax - bx * bx - bx * cx - 2.0 * bxx - cx * cx - 2.0 * cxx);
        double H_adm = R3 + 2.0 * (k1 * k2 + k2 * k3 + k3 * k1) - 2.0 * (Ephi + Echi);
        double M1_adm = -dk2x - dk3x + 0.5 * bx * (k1 - k2) + 0.5 * cx * (k1 - k3) + pt * phix - ct * chix;
        double scale_H = std::max(K * K + 2.0 * sig2 + 2.0 * std::abs(Ephi) + 2.0 * std::abs(Echi) + std::abs(R3), 1e-30);
        out[i] = {Hloc, (a + b + c) / 6.0, sig2, Ephi, Echi, gphi, R3, H_adm, M1_adm, std::abs(H_adm) / scale_H};
    }
}

int main(int argc, char** argv) {
    Params p;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto need = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << a << "\n"; std::exit(1); }
            return argv[++i];
        };
        if (a == "--model") p.model = need();
        else if (a == "--c") p.c = std::stod(need());
        else if (a == "--cm") p.cm = std::stod(need());
        else if (a == "--V0") p.V0 = std::stod(need());
        else if (a == "--phib") p.phib = std::stod(need());
        else if (a == "--D") p.D = std::stod(need());
        else if (a == "--fm") p.fm = std::stod(need());
        else if (a == "--phi0") p.phi0 = std::stod(need());
        else if (a == "--r0") p.r0 = std::stod(need());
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
        else if (a == "--s_shear") p.s_shear = std::stod(need());
        else if (a == "--lam") p.lam = std::stod(need());
        else if (a == "--fixed_K") p.solve_K = false;
        else if (a == "--cfl") p.cfl = std::stod(need());
        else if (a == "--c_dyn") p.c_dyn = std::stod(need());
        else if (a == "--eps_ko") p.eps_ko = std::stod(need());
        else if (a == "--tau_max") p.tau_max = std::stod(need());
        else if (a == "--dt_max") p.dt_max = std::stod(need());
        else if (a == "--dt_min") p.dt_min = std::stod(need());
        else if (a == "--rel_expand_stop") p.rel_expand_stop = std::stod(need());
        else if (a == "--H_crunch_stop") p.H_crunch_stop = std::stod(need());
        else if (a == "--max_steps") p.max_steps = std::stoi(need());
        else if (a == "--out_every") p.out_every = std::stoi(need());
        else if (a == "--ts_csv") p.ts_csv = need();
        else if (a == "--profile_csv") p.profile_csv = need();
        else if (a == "--summary_json") p.summary_json = need();
        else if (a == "--quiet") p.quiet = true;
        else { std::cerr << "Unknown arg: " << a << "\n"; return 1; }
    }

    double L = (p.L > 0.0) ? p.L : (2.0 * PI * p.n_periods / p.k1);
    int N = p.N;
    double dx = L / N;
    std::vector<std::vector<double>> y;
    double K_sol = 0.0, ham_res0 = 0.0;
    if (!build_initial_data(p, L, y, K_sol, ham_res0)) {
        if (!p.summary_json.empty()) { std::ofstream fj(p.summary_json); fj << "{\"status\":\"ic_failed\"}\n"; }
        return 3;
    }

    std::vector<SDiag> diags;
    compute_diags(p, y, L, diags);
    std::vector<int> pt_bounced(N, 0), pt_turned(N, 0);
    std::vector<double> pt_tb(N, -1.0), prev_H(N, 0.0), pt_Nmin(N, 0.0);
    double init_sig_max = 0.0;
    for (int i = 0; i < N; ++i) {
        prev_H[i] = diags[i].Hloc;
        pt_Nmin[i] = diags[i].Nloc;
        init_sig_max = std::max(init_sig_max, diags[i].sig2 / std::max(std::abs(diags[i].Echi), 1e-30));
    }

    std::vector<std::vector<double>> rk1(NSVAR, std::vector<double>(N)), rk2 = rk1, rk3 = rk1, rk4 = rk1, yt = rk1;
    double tau = 0.0, min_N_mean = 0.0, max_Hn = 0.0, max_H_l2 = 0.0, max_M1_l2 = 0.0, max_ko_cfl = 0.0;
    double first_tb = -1.0, last_tb = -1.0, first_turn_tau = -1.0, first_turn_dN = -1.0;
    double H_min_glob = 1e99, N_min_glob = 1e99;
    std::string stop_reason = "tau_max";
    int step = 0;

    std::ofstream fts;
    if (!p.ts_csv.empty()) {
        fts.open(p.ts_csv);
        fts << std::setprecision(12) << "step,tau,dt,H_min,H_max,N_min,N_max,H_norm,H_l2,M1_l2,bounced_frac\n";
    }

    while (tau < p.tau_max && step < p.max_steps) {
        double cmax = 0.0, rmax = 1e-12;
        for (int i = 0; i < N; ++i) {
            double spd = std::exp(-0.5 * y[LA][i]);
            if (!std::isfinite(spd)) { cmax = -1.0; break; }
            cmax = std::max(cmax, spd);
            double rloc = std::max({std::abs(y[K1][i]), std::abs(y[K2][i]), std::abs(y[K3][i]),
                                    std::abs(y[PT][i]), std::abs(y[CT][i])});
            double V_, dV_; eval_pot(p, y[SPHI][i], V_, dV_);
            rloc = std::max(rloc, std::sqrt(std::abs(V_) + std::abs(dV_)));
            rmax = std::max(rmax, rloc);
        }
        if (cmax < 0.0) { stop_reason = "nan_inf"; break; }
        double dt_cfl = (cmax > 0.0) ? (p.cfl * dx / cmax) : p.dt_max;
        double dt_dyn = (p.c_dyn > 0.0) ? (p.c_dyn / rmax) : p.dt_max;
        double dt_ko = (p.eps_ko > 0.0) ? (1.0 * dx / p.eps_ko) : p.dt_max;
        double dt = std::min({p.dt_max, dt_cfl, dt_dyn, dt_ko});
        if (tau + dt > p.tau_max) dt = p.tau_max - tau;
        if (dt < p.dt_min) { stop_reason = "dt_min"; break; }
        if (p.eps_ko > 0.0) max_ko_cfl = std::max(max_ko_cfl, p.eps_ko * dt / dx);

        compute_rhs(p, y, L, rk1);
        for (int v = 0; v < NSVAR; ++v) for (int i = 0; i < N; ++i) yt[v][i] = y[v][i] + 0.5 * dt * rk1[v][i];
        compute_rhs(p, yt, L, rk2);
        for (int v = 0; v < NSVAR; ++v) for (int i = 0; i < N; ++i) yt[v][i] = y[v][i] + 0.5 * dt * rk2[v][i];
        compute_rhs(p, yt, L, rk3);
        for (int v = 0; v < NSVAR; ++v) for (int i = 0; i < N; ++i) yt[v][i] = y[v][i] + dt * rk3[v][i];
        compute_rhs(p, yt, L, rk4);
        bool ok = true;
        for (int v = 0; v < NSVAR; ++v) for (int i = 0; i < N; ++i) {
            y[v][i] += (dt / 6.0) * (rk1[v][i] + 2.0 * rk2[v][i] + 2.0 * rk3[v][i] + rk4[v][i]);
            if (!std::isfinite(y[v][i])) ok = false;
        }
        if (!ok) { stop_reason = "nan_inf"; break; }
        tau += dt; ++step;

        compute_diags(p, y, L, diags);
        double H_min = 1e99, H_max = -1e99, N_min = 1e99, N_max = -1e99, N_mean = 0.0;
        double H_l2 = 0.0, M_l2 = 0.0, Hn_mx = 0.0;
        int nb = 0;
        for (int i = 0; i < N; ++i) {
            const auto& d = diags[i];
            H_min = std::min(H_min, d.Hloc); H_max = std::max(H_max, d.Hloc);
            N_min = std::min(N_min, d.Nloc); N_max = std::max(N_max, d.Nloc);
            N_mean += d.Nloc;
            pt_Nmin[i] = std::min(pt_Nmin[i], d.Nloc);
            H_l2 += d.H_adm * d.H_adm; M_l2 += d.M1_adm * d.M1_adm;
            Hn_mx = std::max(Hn_mx, d.H_norm);
            if (prev_H[i] <= 0.0 && d.Hloc > 0.0 && !pt_bounced[i]) {
                pt_bounced[i] = 1; pt_tb[i] = tau;
                if (first_tb < 0.0) first_tb = tau;
                last_tb = tau;
            }
            if (pt_bounced[i] && prev_H[i] > 0.0 && d.Hloc <= 0.0 && !pt_turned[i]) {
                pt_turned[i] = 1;
                if (first_turn_tau < 0.0) first_turn_tau = tau;
            }
            if (d.Hloc > 0.0) ++nb;
            prev_H[i] = d.Hloc;
        }
        N_mean /= N;
        min_N_mean = std::min(min_N_mean, N_mean);
        if (first_turn_tau == tau && first_turn_dN < 0.0) first_turn_dN = N_mean - min_N_mean;
        H_min_glob = std::min(H_min_glob, H_min);
        N_min_glob = std::min(N_min_glob, N_min);
        H_l2 = std::sqrt(H_l2 / N); M_l2 = std::sqrt(M_l2 / N);
        max_Hn = std::max(max_Hn, Hn_mx);
        max_H_l2 = std::max(max_H_l2, H_l2);
        max_M1_l2 = std::max(max_M1_l2, M_l2);

        if (fts.is_open() && (step % p.out_every == 0 || tau >= p.tau_max)) {
            fts << step << "," << tau << "," << dt << "," << H_min << "," << H_max << ","
                << N_min << "," << N_max << "," << Hn_mx << "," << H_l2 << "," << M_l2 << "," << (double)nb / N << "\n";
        }
        if (p.rel_expand_stop > 0.0 && nb == N && N_mean >= min_N_mean + p.rel_expand_stop) {
            stop_reason = "global_expand_done"; break;
        }
        if (std::abs(H_min) > p.H_crunch_stop) { stop_reason = "crunch_H_limit"; break; }
    }
    if (step >= p.max_steps) stop_reason = "max_steps";

    compute_diags(p, y, L, diags);
    int n_bounced_now = 0, n_ever_bounced = 0, n_ever_turnaround = 0;
    double end_sig_min = 1e99, end_sig_max = 0.0, end_gp_max = 0.0, end_R3_max = 0.0;
    for (int i = 0; i < N; ++i) {
        if (diags[i].Hloc > 0.0) ++n_bounced_now;
        if (pt_bounced[i]) ++n_ever_bounced;
        if (pt_turned[i]) ++n_ever_turnaround;
        double aEc = std::max(std::abs(diags[i].Echi), 1e-30);
        end_sig_min = std::min(end_sig_min, diags[i].sig2 / aEc);
        end_sig_max = std::max(end_sig_max, diags[i].sig2 / aEc);
        end_gp_max = std::max(end_gp_max, diags[i].grad_phi / aEc);
        end_R3_max = std::max(end_R3_max, 0.5 * std::abs(diags[i].R3) / aEc);
    }
    bool is_abort = (stop_reason == "dt_min" || stop_reason == "nan_inf" || stop_reason == "max_steps");
    std::string outcome;
    if (is_abort) outcome = "aborted_" + stop_reason;
    else if (n_bounced_now == N) outcome = "global_bounce";
    else if (n_bounced_now == 0 && n_ever_bounced == 0 && stop_reason == "crunch_H_limit") outcome = "global_collapse";
    else if (n_bounced_now > 0 && n_bounced_now < N) outcome = "mixed_phoenix";
    else outcome = "recollapse_or_partial";

    if (!p.profile_csv.empty()) {
        std::ofstream fp(p.profile_csv);
        fp << std::setprecision(12) << "i,x,Hloc,Nloc,phi,chi,sig_Echi,gphi_Echi,R3_Echi,H_adm,M1_adm,tb\n";
        for (int i = 0; i < N; ++i) {
            double aEc = std::max(std::abs(diags[i].Echi), 1e-30);
            fp << i << "," << i * dx << "," << diags[i].Hloc << "," << diags[i].Nloc << ","
               << y[SPHI][i] << "," << y[SCHI][i] << "," << diags[i].sig2 / aEc << ","
               << diags[i].grad_phi / aEc << "," << 0.5 * std::abs(diags[i].R3) / aEc << ","
               << diags[i].H_adm << "," << diags[i].M1_adm << "," << pt_tb[i] << "\n";
        }
    }

    auto jnum = [](double v) -> std::string {
        if (!std::isfinite(v) || std::abs(v) > 1e90) return "null";
        std::ostringstream oss; oss << std::setprecision(10) << v; return oss.str();
    };
    std::ostringstream js;
    js << "{\n"
       << "  \"status\": \"ok\", \"gauge\": \"synchronous\", \"model\": \"" << p.model << "\",\n"
       << "  \"outcome\": \"" << outcome << "\", \"stop_reason\": \"" << stop_reason << "\",\n"
       << "  \"N\": " << N << ", \"k1\": " << jnum(p.k1) << ", \"f1\": " << jnum(p.f1)
       << ", \"f3\": " << jnum(p.f3) << ", \"s_shear\": " << jnum(p.s_shear) << ",\n"
       << "  \"ic_ham_res\": " << jnum(ham_res0) << ", \"init_sig_Echi_max\": " << jnum(init_sig_max) << ",\n"
       << "  \"steps\": " << step << ", \"tau_end\": " << jnum(tau) << ", \"max_ko_cfl\": " << jnum(max_ko_cfl) << ",\n"
       << "  \"n_bounced_now\": " << n_bounced_now << ", \"n_ever_bounced\": " << n_ever_bounced
       << ", \"n_ever_turnaround\": " << n_ever_turnaround << ", \"bounced_frac\": " << jnum((double)n_bounced_now / N) << ",\n"
       << "  \"first_tb\": " << jnum(first_tb) << ", \"last_tb\": " << jnum(last_tb)
       << ", \"first_turn_tau\": " << jnum(first_turn_tau) << ", \"first_turn_dN\": " << jnum(first_turn_dN) << ",\n"
       << "  \"N_min_glob\": " << jnum(N_min_glob) << ", \"H_min_glob\": " << jnum(H_min_glob) << ",\n"
       << "  \"max_H_adm_l2\": " << jnum(max_H_l2) << ", \"max_M1_l2\": " << jnum(max_M1_l2)
       << ", \"max_H_adm_norm\": " << jnum(max_Hn) << ",\n"
       << "  \"end_sig_Echi_min\": " << jnum(end_sig_min) << ", \"end_sig_Echi_max\": " << jnum(end_sig_max)
       << ", \"end_gphi_Echi_max\": " << jnum(end_gp_max) << ", \"end_R3_Echi_max\": " << jnum(end_R3_max) << "\n"
       << "}\n";
    if (!p.summary_json.empty()) { std::ofstream fj(p.summary_json); fj << js.str(); }
    if (!p.quiet) std::cout << js.str();
    return 0;
}
