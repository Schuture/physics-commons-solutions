// Standalone 1+1D planar full-GR two-scalar-field solver in BSSNOK formulation.
// Units: reduced Planck mass M_Pl = 1 / sqrt(8 pi G) = 1.
// Spatial variation strictly along x in [0, L] (periodic); translational symmetry in y, z.
// Full general symmetric 3x3 spatial metric gamma_{ij}(t,x) and extrinsic curvature K_{ij}(t,x).
// Discretization: 4th-order centered FD (direct 5-pt stencil for d2), RK4, 6th-order KO dissipation,
// spectral (radix-2 FFT) York conformal initial-data solver, cosmological damped 1+log slicing
// (shiftless beta^i = 0) -- zero elliptic lapse solve, zero de Sitter ceiling pole,
// handles inflating patches, closed-curvature patches, turnaround, collapse, and waterfall oscillations.
//
// Compile: g++ -O3 -std=c++17 -o bssn1d_2field bssn1d_2field.cpp -lm

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;
static constexpr double GAMMA_STARO = 0.81649658092772603273; // sqrt(2/3)

// ---------------- Radix-2 FFT (power-of-two N) ----------------
static void fft_inplace(std::vector<std::complex<double>>& a, bool invert) {
    const int n = (int)a.size();
    for (int i = 1, j = 0; i < n; ++i) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = 2.0 * PI / len * (invert ? 1.0 : -1.0);
        std::complex<double> wlen(std::cos(ang), std::sin(ang));
        for (int i = 0; i < n; i += len) {
            std::complex<double> w(1.0, 0.0);
            for (int j = 0; j < len / 2; ++j) {
                auto u = a[i + j];
                auto v = a[i + j + len / 2] * w;
                a[i + j] = u + v;
                a[i + j + len / 2] = u - v;
                w *= wlen;
            }
        }
    }
    if (invert) for (auto& x : a) x /= (double)n;
}

static void d1_fft(const std::vector<double>& f, double L, std::vector<double>& df) {
    const int n = (int)f.size();
    std::vector<std::complex<double>> a(n);
    for (int i = 0; i < n; ++i) a[i] = f[i];
    fft_inplace(a, false);
    double k0 = 2.0 * PI / L;
    for (int m = 0; m < n; ++m) {
        int km = (m <= n / 2) ? m : m - n;
        a[m] = (m == n / 2) ? std::complex<double>(0.0) : a[m] * std::complex<double>(0.0, km * k0);
    }
    fft_inplace(a, true);
    df.resize(n);
    for (int i = 0; i < n; ++i) df[i] = a[i].real();
}

static void d2_fft(const std::vector<double>& f, double L, std::vector<double>& d2f) {
    const int n = (int)f.size();
    std::vector<std::complex<double>> a(n);
    for (int i = 0; i < n; ++i) a[i] = f[i];
    fft_inplace(a, false);
    double k0 = 2.0 * PI / L;
    for (int m = 0; m < n; ++m) {
        int km = (m <= n / 2) ? m : m - n;
        double k = km * k0;
        a[m] *= -(k * k);
    }
    fft_inplace(a, true);
    d2f.resize(n);
    for (int i = 0; i < n; ++i) d2f[i] = a[i].real();
}

static void inv_d1_fft(const std::vector<double>& f, double L, std::vector<double>& out) {
    const int n = (int)f.size();
    std::vector<std::complex<double>> a(n);
    for (int i = 0; i < n; ++i) a[i] = f[i];
    fft_inplace(a, false);
    double k0 = 2.0 * PI / L;
    a[0] = 0.0;
    for (int m = 1; m < n; ++m) {
        if (m == n / 2) { a[m] = 0.0; continue; }
        int km = (m <= n / 2) ? m : m - n;
        a[m] /= std::complex<double>(0.0, km * k0);
    }
    fft_inplace(a, true);
    out.resize(n);
    for (int i = 0; i < n; ++i) out[i] = a[i].real();
}

// Cyclic pentadiagonal solve (for York Hamiltonian Newton step)
struct BandedPentaLU {
    int n = 0;
    static constexpr int kl = 2, w = 5;
    std::vector<double> A, L;
    std::vector<int> p;
    bool factor(int N, const std::vector<double>& a, const std::vector<double>& b,
                const std::vector<double>& c, const std::vector<double>& d, const std::vector<double>& e) {
        n = N; A.assign(n * w, 0.0); L.assign(n * kl, 0.0); p.assign(n, 0);
        for (int i = 0; i < n; ++i) {
            A[i * w + 0] = a[i]; A[i * w + 1] = b[i]; A[i * w + 2] = c[i];
            A[i * w + 3] = d[i]; A[i * w + 4] = e[i];
        }
        A[0] = A[1] = A[w] = A[(n - 2) * w + 4] = A[(n - 1) * w + 3] = A[(n - 1) * w + 4] = 0.0;
        for (int i = 0; i < kl; ++i) {
            int l = kl - i;
            for (int j = l; j < w; ++j) A[i * w + j - l] = A[i * w + j];
            for (int j = w - l; j < w; ++j) A[i * w + j] = 0.0;
        }
        int ll = kl;
        for (int k = 0; k < n; ++k) {
            double dum = A[k * w]; int ip = k;
            if (ll < n) ++ll;
            for (int j = k + 1; j < ll; ++j)
                if (std::fabs(A[j * w]) > std::fabs(dum)) { dum = A[j * w]; ip = j; }
            p[k] = ip;
            if (std::fabs(dum) < 1e-30) return false;
            if (ip != k) for (int j = 0; j < w; ++j) std::swap(A[k * w + j], A[ip * w + j]);
            for (int i = k + 1; i < ll; ++i) {
                dum = A[i * w] / A[k * w];
                L[k * kl + (i - k - 1)] = dum;
                for (int j = 1; j < w; ++j) A[i * w + j - 1] = A[i * w + j] - dum * A[k * w + j];
                A[i * w + w - 1] = 0.0;
            }
        }
        return true;
    }
    void solve(const std::vector<double>& rhs, std::vector<double>& x) const {
        x = rhs; int ll = kl;
        for (int k = 0; k < n; ++k) {
            if (ll < n) ++ll;
            if (p[k] != k) std::swap(x[k], x[p[k]]);
            for (int i = k + 1; i < ll; ++i) x[i] -= L[k * kl + (i - k - 1)] * x[k];
        }
        ll = 1;
        for (int i = n - 1; i >= 0; --i) {
            double dum = x[i];
            for (int k = 1; k < ll; ++k) dum -= A[i * w + k] * x[k + i];
            x[i] = dum / A[i * w];
            if (ll < w) ++ll;
        }
    }
};

static bool solve_cyclic_penta(int n, const std::vector<double>& a, const std::vector<double>& b,
                               const std::vector<double>& c, const std::vector<double>& d,
                               const std::vector<double>& e, const std::vector<double>& rhs,
                               std::vector<double>& x) {
    BandedPentaLU lu;
    if (!lu.factor(n, a, b, c, d, e)) return false;
    std::vector<double> y0; lu.solve(rhs, y0);
    int uidx[4] = {0, 1, n - 2, n - 1};
    std::vector<double> z[4];
    for (int r = 0; r < 4; ++r) {
        std::vector<double> u(n, 0.0); u[uidx[r]] = 1.0; lu.solve(u, z[r]);
    }
    auto vt = [&](const std::vector<double>& v, double out[4]) {
        out[0] = a[0] * v[n - 2] + b[0] * v[n - 1];
        out[1] = a[1] * v[n - 1];
        out[2] = e[n - 2] * v[0];
        out[3] = d[n - 1] * v[0] + e[n - 1] * v[1];
    };
    double vty[4]; vt(y0, vty);
    double C[4][5];
    for (int r = 0; r < 4; ++r) {
        double col[4]; vt(z[r], col);
        for (int i = 0; i < 4; ++i) C[i][r] = (i == r ? 1.0 : 0.0) + col[i];
    }
    for (int i = 0; i < 4; ++i) C[i][4] = vty[i];
    for (int k = 0; k < 4; ++k) {
        int piv = k;
        for (int i = k + 1; i < 4; ++i) if (std::fabs(C[i][k]) > std::fabs(C[piv][k])) piv = i;
        if (std::fabs(C[piv][k]) < 1e-30) return false;
        if (piv != k) for (int j = k; j < 5; ++j) std::swap(C[k][j], C[piv][j]);
        for (int i = k + 1; i < 4; ++i) {
            double f = C[i][k] / C[k][k];
            for (int j = k; j < 5; ++j) C[i][j] -= f * C[k][j];
        }
    }
    double w4[4];
    for (int i = 3; i >= 0; --i) {
        double s = C[i][4]; for (int j = i + 1; j < 4; ++j) s -= C[i][j] * w4[j];
        w4[i] = s / C[i][i];
    }
    x = y0;
    for (int r = 0; r < 4; ++r) for (int i = 0; i < n; ++i) x[i] -= w4[r] * z[r][i];
    return true;
}

// ---------------- Parameters ----------------
struct Params {
    std::string model = "starobinsky_1f";
    int N = 256;
    double L = 10.0;
    double cfl = 0.4;
    double ko_sigma = 0.1;
    double t_max = 5000.0;      // max coordinate time (in M_Pl^-1)
    double target_Ne = 60.0;
    double dt_frac_H = 0.05;    // max dt <= dt_frac_H / |H_avg|
    double dt_pot_fac = 0.15;   // max dt <= dt_pot_fac / max_sqrt(|V''|)
    int max_steps = 500000;
    double gauge_c1 = 1.0;      // d_t alpha = -c1 alpha (K - K_avg) - c2 |K_avg| (alpha - 1)
    double gauge_c2 = 1.0;
    bool pure_geodesic = false; // alpha = 1 everywhere
    bool project_alg = true;    // enforce det(gamma_tilde)=1 and tr(A_tilde)=0
    bool stop_on_60 = true;

    double V0 = 1e-2;
    double V0_over_h02 = -1.0;
    double gamma = GAMMA_STARO;
    double m_chi_ratio = 0.1;
    double lambda_g = 0.0;
    double M_hyb = 0.5;
    double c_phi = 0.5;
    double phi_crit = 1.5;
    double mu_epr = 500.0, nu_epr = 0.015, M_epr = 0.03;
    double m_quad = 0.1;
    double B_V0_scale = -1.0;

    std::string ic_mode = "omega";
    double phi0 = 6.0, chi0 = 0.0;
    double Q0_phi = 0.0, Q0_chi = 0.0;
    double d_phi = 0.0, d_chi = 0.0, d0_phi = 0.0, d0_chi = 0.0;
    int m_phi = 1, m_chi = 1, m0_phi = 1, m0_chi = 1;
    double k_over_h0 = 1.0;
    double Om_gp = 0.0, Om_kp = 0.0, Om_gc = 0.0, Om_kc = 0.0;
    double r_gp = 0.0, r_kp = 0.0, r_gc = 0.0, r_kc = 0.0;
    double s_kin_phi = -1.0, s_kin_chi = 1.0;
    double f_osc_phi = 0.0, f_osc_chi = 0.0;
    double f1 = 0.0, f0 = 0.0, fc1 = 0.0, fc0 = 0.0;
    double a1 = 0.0, a2 = 0.0, b1 = 0.0, b2 = 0.0, c3 = 0.0, kappa = 0.0;
    int mz = 1;
    double alpha_x = 0.0;
    double epr_vphi0 = 0.0, epr_vchi0 = 0.0, epr_A_phi = 0.0, epr_A_chi = 0.0, epr_f = 1.0, epr_phase_diff = 0.0;
    double A2_phi = 0.0, d2_phi = 0.0; int m2_phi = 2;
    double A2_chi = 0.0, d2_chi = 0.0; int m2_chi = 2;
    bool enforce_zero_mean_mom = true;
    // Hybrid criterion: require phi > phi_crit (and |chi| < 0.5 M_hyb when hyb_chi_gate=true)
    bool require_valley_for_hyb = true;
    bool hyb_chi_gate = true;
    // Fast termination once all patches have settled into slow roll & are super-Hubble? (NO by default; evolve full 60!)
    bool allow_slowroll_extrap = false;

    std::string trace_file = "";
    int trace_every = 20;
    std::string final_profile_file = "";
};

static inline void eval_potential(const Params& P, double phi, double chi,
                                  double& V, double& Vp, double& Vc, double& Vpp, double& Vcc) {
    if (P.model == "starobinsky_1f") {
        double em = std::exp(-P.gamma * phi), u = 1.0 - em;
        V = P.V0 * u * u;
        Vp = 2.0 * P.V0 * P.gamma * u * em; Vc = 0.0;
        Vpp = 2.0 * P.V0 * P.gamma * P.gamma * em * (2.0 * em - 1.0); Vcc = 0.0;
    } else if (P.model == "quad_1f") {
        double m2 = P.m_quad * P.m_quad;
        V = 0.5 * m2 * phi * phi; Vp = m2 * phi; Vc = 0.0; Vpp = m2; Vcc = 0.0;
    } else if (P.model == "starobinsky_light") {
        double em = std::exp(-P.gamma * phi), u = 1.0 - em;
        double mc2 = (P.m_chi_ratio * P.m_chi_ratio) * (P.V0 / 3.0);
        V = P.V0 * u * u + 0.5 * mc2 * chi * chi;
        Vp = 2.0 * P.V0 * P.gamma * u * em; Vc = mc2 * chi;
        Vpp = 2.0 * P.V0 * P.gamma * P.gamma * em * (2.0 * em - 1.0); Vcc = mc2;
    } else if (P.model == "starobinsky_coupled") {
        double em = std::exp(-P.gamma * phi), u = 1.0 - em;
        double g2 = P.lambda_g * P.V0;
        V = P.V0 * u * u + 0.5 * g2 * phi * phi * chi * chi;
        Vp = 2.0 * P.V0 * P.gamma * u * em + g2 * phi * chi * chi;
        Vc = g2 * phi * phi * chi;
        Vpp = 2.0 * P.V0 * P.gamma * P.gamma * em * (2.0 * em - 1.0) + g2 * chi * chi;
        Vcc = g2 * phi * phi;
    } else if (P.model == "hybrid_plat") {
        double em = std::exp(-P.gamma * phi), u = 1.0 - em;
        double M2 = P.M_hyb * P.M_hyb;
        double nu4 = 0.5 * (P.phi_crit * P.M_hyb) * (P.phi_crit * P.M_hyb);
        double w = 1.0 - (chi * chi) / M2;
        V = P.V0 * (w * w + P.c_phi * u * u + (phi * phi * chi * chi) / nu4);
        Vp = P.V0 * (2.0 * P.c_phi * P.gamma * u * em + 2.0 * phi * chi * chi / nu4);
        Vc = P.V0 * (-4.0 * w * chi / M2 + 2.0 * phi * phi * chi / nu4);
        Vpp = P.V0 * (2.0 * P.c_phi * P.gamma * P.gamma * em * (2.0 * em - 1.0) + 2.0 * chi * chi / nu4);
        Vcc = P.V0 * (-4.0 / M2 + 12.0 * chi * chi / (M2 * M2) + 2.0 * phi * phi / nu4);
    } else if (P.model == "hybrid_plat_ctrl") {
        double em = std::exp(-P.gamma * phi), u = 1.0 - em;
        V = P.V0 * (1.0 + P.c_phi * u * u);
        Vp = 2.0 * P.V0 * P.c_phi * P.gamma * u * em; Vc = 0.0;
        Vpp = 2.0 * P.V0 * P.c_phi * P.gamma * P.gamma * em * (2.0 * em - 1.0); Vcc = 0.0;
    } else if (P.model == "hybrid_epr") {
        double M2 = P.M_epr * P.M_epr, mu2 = P.mu_epr * P.mu_epr;
        double nu4 = P.nu_epr * P.nu_epr * P.nu_epr * P.nu_epr;
        double w = 1.0 - (chi * chi) / M2;
        V = P.V0 * (w * w + phi * phi / mu2 + (phi * phi * chi * chi) / nu4);
        Vp = P.V0 * (2.0 * phi / mu2 + 2.0 * phi * chi * chi / nu4);
        Vc = P.V0 * (-4.0 * w * chi / M2 + 2.0 * phi * phi * chi / nu4);
        Vpp = P.V0 * (2.0 / mu2 + 2.0 * chi * chi / nu4);
        Vcc = P.V0 * (-4.0 / M2 + 12.0 * chi * chi / (M2 * M2) + 2.0 * phi * phi / nu4);
    } else if (P.model == "hybrid_epr_ctrl") {
        double mu2 = P.mu_epr * P.mu_epr;
        V = P.V0 * (1.0 + phi * phi / mu2); Vp = P.V0 * (2.0 * phi / mu2); Vc = 0.0;
        Vpp = P.V0 * (2.0 / mu2); Vcc = 0.0;
    } else {
        std::cerr << "Unknown model: " << P.model << "\n"; std::exit(2);
    }
}

// ---------------- BSSN State Variables (24 fields) ----------------
// 0      : phi_B  (gamma = exp(12 phi_B), g_{ij} = exp(4 phi_B) gt_{ij})
// 1..6   : gt_{00, 01, 02, 11, 12, 22}   (sym 3x3, det = 1)
// 7      : K      (trace of K_{ij}, K = -3H < 0 for expansion)
// 8..13  : At_{00, 01, 02, 11, 12, 22}   (sym 3x3, tr = 0)
// 14..16 : Gam^{0,1,2}  (conformal connection = -d_x gt^{ix})
// 17     : alpha  (lapse)
// 18     : phi    (inflaton)
// 19     : Pi_p   (n^mu d_mu phi = alpha^-1 d_t phi)
// 20     : chi    (second field)
// 21     : Pi_c   (n^mu d_mu chi = alpha^-1 d_t chi)
// 22     : Nacc_loc (local accelerated e-folds)
// 23     : Nval_loc (local accelerated e-folds while phi > phi_crit && |chi| < 0.5 M_hyb; or Nacc for non-hybrid)
static constexpr int NV = 24;
static constexpr int NEV = 22;

static inline void sym_unpack(const double* u, int base, int N, int i, double M[3][3]) {
    M[0][0] = u[(base + 0) * N + i];
    M[0][1] = M[1][0] = u[(base + 1) * N + i];
    M[0][2] = M[2][0] = u[(base + 2) * N + i];
    M[1][1] = u[(base + 3) * N + i];
    M[1][2] = M[2][1] = u[(base + 4) * N + i];
    M[2][2] = u[(base + 5) * N + i];
}
static inline void sym_pack(double* u, int base, int N, int i, const double M[3][3]) {
    u[(base + 0) * N + i] = M[0][0];
    u[(base + 1) * N + i] = M[0][1];
    u[(base + 2) * N + i] = M[0][2];
    u[(base + 3) * N + i] = M[1][1];
    u[(base + 4) * N + i] = M[1][2];
    u[(base + 5) * N + i] = M[2][2];
}
static inline double inv3x3(const double M[3][3], double inv[3][3]) {
    double det = M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
               - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
               + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
    double id = 1.0 / det;
    inv[0][0] = (M[1][1] * M[2][2] - M[1][2] * M[2][1]) * id;
    inv[0][1] = (M[0][2] * M[2][1] - M[0][1] * M[2][2]) * id;
    inv[0][2] = (M[0][1] * M[1][2] - M[0][2] * M[1][1]) * id;
    inv[1][0] = inv[0][1];
    inv[1][1] = (M[0][0] * M[2][2] - M[0][2] * M[2][0]) * id;
    inv[1][2] = (M[0][2] * M[1][0] - M[0][0] * M[1][2]) * id;
    inv[2][0] = inv[0][2];
    inv[2][1] = inv[1][2];
    inv[2][2] = (M[0][0] * M[1][1] - M[0][1] * M[1][0]) * id;
    return det;
}

static void derivs_4th(int N, double dx, const double* f, double* d1, double* d2) {
    double c1 = 1.0 / (12.0 * dx);
    double c2 = 1.0 / (12.0 * dx * dx);
    for (int i = 0; i < N; ++i) {
        int im2 = (i - 2 + N) % N, im1 = (i - 1 + N) % N, ip1 = (i + 1) % N, ip2 = (i + 2) % N;
        d1[i] = (f[im2] - 8.0 * f[im1] + 8.0 * f[ip1] - f[ip2]) * c1;
        d2[i] = (-f[im2] + 16.0 * f[im1] - 30.0 * f[i] + 16.0 * f[ip1] - f[ip2]) * c2;
    }
}

static void ko6_add(int N, double coeff, const double* f, double* rhs) {
    double c = coeff / 64.0;
    for (int i = 0; i < N; ++i) {
        int im3 = (i - 3 + N) % N, im2 = (i - 2 + N) % N, im1 = (i - 1 + N) % N;
        int ip1 = (i + 1) % N, ip2 = (i + 2) % N, ip3 = (i + 3) % N;
        rhs[i] += c * (f[im3] - 6.0 * f[im2] + 15.0 * f[im1] - 20.0 * f[i]
                       + 15.0 * f[ip1] - 6.0 * f[ip2] + f[ip3]);
    }
}

struct Workspace {
    std::vector<double> d1, d2; // NEV * N
    void resize(int N) { d1.resize(NEV * N); d2.resize(NEV * N); }
};

static inline void compute_point_geom(const double* u, const double* d1, const double* d2, int N, int i,
                                      double gt[3][3], double gti[3][3], double dgt[3][3], double d2gt[3][3],
                                      double Chr[3][3][3], double R3[3][3], double& R3_scalar,
                                      double& phiB, double& dphiB, double& d2phiB, double Gam[3], double dGam[3]) {
    phiB = u[0 * N + i];
    dphiB = d1[0 * N + i];
    d2phiB = d2[0 * N + i];
    sym_unpack(u, 1, N, i, gt);
    sym_unpack(d1, 1, N, i, dgt);
    sym_unpack(d2, 1, N, i, d2gt);
    inv3x3(gt, gti);
    for (int a = 0; a < 3; ++a) { Gam[a] = u[(14 + a) * N + i]; dGam[a] = d1[(14 + a) * N + i]; }

    // Conformal Christoffel symbols: only d_0 gt_{jk} != 0 (0=x, 1=y, 2=z)
    double Chrl[3][3][3]; // Chrl[k][i][j] = 0.5*(d_i gt_{jk} + d_j gt_{ik} - d_k gt_{ij})
    for (int k = 0; k < 3; ++k)
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) {
                double t = 0.0;
                if (a == 0) t += dgt[b][k];
                if (b == 0) t += dgt[a][k];
                if (k == 0) t -= dgt[a][b];
                Chrl[k][a][b] = 0.5 * t;
            }
    for (int k = 0; k < 3; ++k)
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) {
                double s = 0.0;
                for (int m = 0; m < 3; ++m) s += gti[k][m] * Chrl[m][a][b];
                Chr[k][a][b] = s;
            }

    // Conformal Ricci tensor Rt_{ij} (Baumgarte-Shapiro eq 11.52)
    double Rt[3][3];
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            double t1 = -0.5 * gti[0][0] * d2gt[a][b];
            double t2 = 0.0;
            for (int k = 0; k < 3; ++k) {
                if (b == 0) t2 += 0.5 * gt[k][a] * dGam[k];
                if (a == 0) t2 += 0.5 * gt[k][b] * dGam[k];
            }
            double t3 = 0.0;
            for (int k = 0; k < 3; ++k) t3 += Gam[k] * 0.5 * (Chrl[a][b][k] + Chrl[b][a][k]);
            double t4 = 0.0;
            for (int l = 0; l < 3; ++l)
                for (int m = 0; m < 3; ++m) {
                    double gl = gti[l][m];
                    for (int k = 0; k < 3; ++k) {
                        t4 += gl * (Chr[k][l][a] * Chrl[b][k][m] + Chr[k][l][b] * Chrl[a][k][m]
                                    + Chr[k][a][m] * Chrl[k][l][b]);
                    }
                }
            Rt[a][b] = t1 + t2 + t3 + t4;
        }
    }
    // Conformal factor contribution Rphi_{ij} (using D_i D_j phiB = d_i d_j phiB - Chr^0_{ij} dphiB)
    double D2phiB = gti[0][0] * d2phiB;
    for (int l = 0; l < 3; ++l)
        for (int m = 0; m < 3; ++m) D2phiB -= gti[l][m] * Chr[0][l][m] * dphiB;
    double grad2 = gti[0][0] * dphiB * dphiB;
    R3_scalar = 0.0;
    double em4 = std::exp(-4.0 * phiB);
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            double Dd = ((a == 0 && b == 0) ? d2phiB : 0.0) - Chr[0][a][b] * dphiB;
            double dpdp = ((a == 0 && b == 0) ? dphiB * dphiB : 0.0);
            double Rphi = -2.0 * Dd - 2.0 * gt[a][b] * D2phiB + 4.0 * dpdp - 4.0 * gt[a][b] * grad2;
            R3[a][b] = Rt[a][b] + Rphi;
            R3_scalar += em4 * gti[a][b] * R3[a][b];
        }
    }
}

static bool eval_rhs(const Params& P, int N, double dx, const std::vector<double>& u,
                     Workspace& W, std::vector<double>& rhs, double& c_max_out, double& freq_max_out,
                     double& H_avg_out) {
    for (int v = 0; v < NEV; ++v)
        derivs_4th(N, dx, &u[v * N], &W.d1[v * N], &W.d2[v * N]);

    // Compute K_avg (spatial coordinate average for cosmological 1+log gauge)
    double K_avg = 0.0;
    for (int i = 0; i < N; ++i) K_avg += u[7 * N + i];
    K_avg /= N;
    H_avg_out = -K_avg / 3.0;
    double absK = std::fabs(K_avg);
    double c_max = 0.0, freq_max = 0.0;

    for (int i = 0; i < N; ++i) {
        double gt[3][3], gti[3][3], dgt[3][3], d2gt[3][3], Chr[3][3][3], R3[3][3];
        double R3_sc, phiB, dphiB, d2phiB, Gam[3], dGam[3];
        compute_point_geom(u.data(), W.d1.data(), W.d2.data(), N, i,
                           gt, gti, dgt, d2gt, Chr, R3, R3_sc, phiB, dphiB, d2phiB, Gam, dGam);
        double em4 = std::exp(-4.0 * phiB);
        double ep4 = std::exp(4.0 * phiB);
        double K = u[7 * N + i];
        double dK = W.d1[7 * N + i];
        double At[3][3]; sym_unpack(u.data(), 8, N, i, At);
        double alpha = u[17 * N + i];
        double da = W.d1[17 * N + i];
        double d2a = W.d2[17 * N + i];
        double phi = u[18 * N + i], dp = W.d1[18 * N + i], d2p = W.d2[18 * N + i], Pip = u[19 * N + i];
        double chi = u[20 * N + i], dc = W.d1[20 * N + i], d2c = W.d2[20 * N + i], Pic = u[21 * N + i];

        if (!std::isfinite(alpha) || !std::isfinite(phiB) || !std::isfinite(K) || alpha <= 0.0) return false;
        double gxx = em4 * gti[0][0];
        if (!(gxx > 0.0) || !std::isfinite(gxx)) return false;

        // Raised At^{ij} and At^k_j and At2 = At_{ij} At^{ij}
        double Atu[3][3], Atm[3][3];
        double At2 = 0.0;
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) {
                double s = 0.0;
                for (int c = 0; c < 3; ++c) s += gti[a][c] * At[c][b];
                Atm[a][b] = s;
            }
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) {
                double s = 0.0;
                for (int c = 0; c < 3; ++c) s += Atm[a][c] * gti[c][b];
                Atu[a][b] = s;
                At2 += At[a][b] * s;
            }

        // Potential and matter source
        double V, Vp, Vc, Vpp, Vcc;
        eval_potential(P, phi, chi, V, Vp, Vc, Vpp, Vcc);
        double kin2 = Pip * Pip + Pic * Pic;
        double grad_p2 = gxx * dp * dp;
        double grad_c2 = gxx * dc * dc;
        double p_cov[3] = {-(Pip * dp + Pic * dc), 0.0, 0.0};
        // S_{ij} = dp_i dp_j + dc_i dc_j + g_{ij} (0.5*(kin2 - grad_p2 - grad_c2) - V)
        double iso_p = 0.5 * (kin2 - grad_p2 - grad_c2) - V;
        double Sij[3][3];
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
                Sij[a][b] = ep4 * gt[a][b] * iso_p;
        Sij[0][0] += dp * dp + dc * dc;
        double rho_plus_S_half = kin2 - V;

        // Covariant Hessian D_i D_j alpha = d_i d_j alpha - Gamma^0_{ij} d_x alpha
        // Gamma^0_{ij} = Chr^0_{ij} + 2 (delta^0_i d_j phiB + delta^0_j d_i phiB - gt_{ij} gti^{00} dphiB)
        double DDa[3][3];
        double D2a = 0.0;
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) {
                double G0 = Chr[0][a][b] + 2.0 * (((a == 0 && b == 0) ? 2.0 * dphiB : 0.0)
                                                  - gt[a][b] * gti[0][0] * dphiB);
                DDa[a][b] = ((a == 0 && b == 0) ? d2a : 0.0) - G0 * da;
                D2a += em4 * gti[a][b] * DDa[a][b];
            }

        // BSSN evolution equations
        rhs[0 * N + i] = -(1.0 / 6.0) * alpha * K;
        double dgt_rhs[3][3];
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) dgt_rhs[a][b] = -2.0 * alpha * At[a][b];
        sym_pack(rhs.data(), 1, N, i, dgt_rhs);

        rhs[7 * N + i] = -D2a + alpha * (At2 + (1.0 / 3.0) * K * K + rho_plus_S_half);

        // d_t At_{ij}
        double X[3][3], trX = 0.0;
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) {
                X[a][b] = -DDa[a][b] + alpha * (R3[a][b] - Sij[a][b]);
                trX += em4 * gti[a][b] * X[a][b];
            }
        double dAt_rhs[3][3];
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) {
                double aa = 0.0;
                for (int c = 0; c < 3; ++c) aa += At[a][c] * Atm[c][b];
                dAt_rhs[a][b] = em4 * X[a][b] - (1.0 / 3.0) * gt[a][b] * trX + alpha * (K * At[a][b] - 2.0 * aa);
            }
        sym_pack(rhs.data(), 8, N, i, dAt_rhs);

        // d_t Gam^a
        for (int a = 0; a < 3; ++a) {
            double chrA = 0.0;
            for (int j = 0; j < 3; ++j)
                for (int k = 0; k < 3; ++k) chrA += Chr[a][j][k] * Atu[j][k];
            double t_mom = -(2.0 / 3.0) * gti[a][0] * dK - gti[a][0] * p_cov[0] + 6.0 * Atu[a][0] * dphiB;
            rhs[(14 + a) * N + i] = -2.0 * Atu[a][0] * da + 2.0 * alpha * (chrA + t_mom);
        }

        // Lapse
        if (P.pure_geodesic) {
            rhs[17 * N + i] = 0.0;
        } else {
            rhs[17 * N + i] = -P.gauge_c1 * alpha * (K - K_avg) - P.gauge_c2 * absK * (alpha - 1.0);
        }

        // Scalars
        rhs[18 * N + i] = alpha * Pip;
        rhs[20 * N + i] = alpha * Pic;
        double lap_coeff = -Gam[0] + 2.0 * gti[0][0] * dphiB;
        rhs[19 * N + i] = alpha * K * Pip + gxx * da * dp
                          + alpha * (em4 * (gti[0][0] * d2p + lap_coeff * dp) - Vp);
        rhs[21 * N + i] = alpha * K * Pic + gxx * da * dc
                          + alpha * (em4 * (gti[0][0] * d2c + lap_coeff * dc) - Vc);

        // Local e-folds (accelerated: V > kin2 + At2, i.e., Raychaudhuri ddot(a)/a > 0 ignoring Da)
        double dNe = alpha * (-K / 3.0);
        bool is_acc = (K < 0.0) && (V > kin2 + At2);
        rhs[22 * N + i] = is_acc ? dNe : 0.0;
        bool in_valley = is_acc;
        if (P.require_valley_for_hyb && (P.model == "hybrid_plat" || P.model == "hybrid_epr")) {
            double Mv = (P.model == "hybrid_plat") ? P.M_hyb : P.M_epr;
            in_valley = is_acc && (std::fabs(phi) > P.phi_crit) && (!P.hyb_chi_gate || std::fabs(chi) < 0.5 * Mv);
        } else if (P.require_valley_for_hyb && (P.model == "hybrid_plat_ctrl" || P.model == "hybrid_epr_ctrl")) {
            in_valley = is_acc && (std::fabs(phi) > P.phi_crit);
        }
        rhs[23 * N + i] = in_valley ? dNe : 0.0;

        // Characteristic speed (light speed + gauge speed)
        double gspeed = P.pure_geodesic ? 1.0 : std::max(1.0, std::sqrt(P.gauge_c1 / std::max(alpha, 1e-6)));
        double cs = alpha * std::sqrt(gxx) * gspeed;
        if (cs > c_max) c_max = cs;
        double fp = alpha * std::sqrt(std::fabs(Vpp));
        double fc = alpha * std::sqrt(std::fabs(Vcc));
        if (fp > freq_max) freq_max = fp;
        if (fc > freq_max) freq_max = fc;
    }

    // 6th-order KO dissipation (O(dx^5))
    if (P.ko_sigma > 0.0 && c_max > 0.0) {
        double kcoeff = P.ko_sigma * (c_max / dx);
        for (int v = 0; v < NEV; ++v) ko6_add(N, kcoeff, &u[v * N], &rhs[v * N]);
    }
    c_max_out = c_max;
    freq_max_out = freq_max;
    return true;
}

static void enforce_algebraic(int N, std::vector<double>& u) {
    for (int i = 0; i < N; ++i) {
        double gt[3][3], gti[3][3], At[3][3];
        sym_unpack(u.data(), 1, N, i, gt);
        double det = inv3x3(gt, gti);
        if (det > 0.0) {
            double sc = std::pow(det, -1.0 / 3.0);
            for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) gt[a][b] *= sc;
            sym_pack(u.data(), 1, N, i, gt);
            inv3x3(gt, gti);
        }
        sym_unpack(u.data(), 8, N, i, At);
        double tr = 0.0;
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) tr += gti[a][b] * At[a][b];
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) At[a][b] -= (tr / 3.0) * gt[a][b];
        sym_pack(u.data(), 8, N, i, At);
    }
}

struct Diag {
    double max_H = 0, l2_H = 0, max_H_rel = 0, max_M = 0, l2_M = 0, max_G = 0;
    double alpha_min = 1e300, alpha_max = -1e300, K_min = 1e300, K_max = -1e300;
    double H_avg = 0, phi_min = 1e300, phi_max = -1e300, phi_avg = 0;
    double chi_min = 1e300, chi_max = -1e300, chi_avg = 0;
    double Om_kp = 0, Om_gp = 0, Om_kc = 0, Om_gc = 0, Om_V = 0, Om_sig = 0, Om_curv = 0;
    double Nacc_min = 1e300, Nacc_max = -1e300, Nval_min = 1e300, Nval_max = -1e300;
    double min_B_multi = 1e300, frac_acc = 0, frac_val = 0, max_At2_over_K2 = 0;
    double E_kp = 0, E_gp = 0, E_kc = 0, E_gc = 0, E_V = 0;
};

static Diag compute_diag(const Params& P, int N, double dx, const std::vector<double>& u, Workspace& W) {
    Diag D;
    for (int v = 0; v < NEV; ++v)
        derivs_4th(N, dx, &u[v * N], &W.d1[v * N], &W.d2[v * N]);

    double sumH2 = 0, sumM2 = 0, sumK = 0;
    double sum_kp = 0, sum_gp = 0, sum_kc = 0, sum_gc = 0, sum_V = 0, sum_sig = 0, sum_curv = 0;
    double B_pref = (P.B_V0_scale > 0.0 && P.V0 > 0.0) ? (P.B_V0_scale / P.V0) : 1.0;

    for (int i = 0; i < N; ++i) {
        double gt[3][3], gti[3][3], dgt[3][3], d2gt[3][3], Chr[3][3][3], R3[3][3];
        double R3_sc, phiB, dphiB, d2phiB, Gam[3], dGam[3];
        compute_point_geom(u.data(), W.d1.data(), W.d2.data(), N, i,
                           gt, gti, dgt, d2gt, Chr, R3, R3_sc, phiB, dphiB, d2phiB, Gam, dGam);
        double em4 = std::exp(-4.0 * phiB);
        double K = u[7 * N + i], dK = W.d1[7 * N + i];
        double At[3][3], dAt[3][3];
        sym_unpack(u.data(), 8, N, i, At);
        sym_unpack(W.d1.data(), 8, N, i, dAt);
        double alpha = u[17 * N + i];
        double phi = u[18 * N + i], dp = W.d1[18 * N + i], Pip = u[19 * N + i];
        double chi = u[20 * N + i], dc = W.d1[20 * N + i], Pic = u[21 * N + i];
        double gxx = em4 * gti[0][0];

        double Atm[3][3], At2 = 0.0;
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) {
                double s = 0.0; for (int c = 0; c < 3; ++c) s += gti[a][c] * At[c][b];
                Atm[a][b] = s;
            }
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) {
                double s = 0.0; for (int c = 0; c < 3; ++c) s += Atm[a][c] * gti[c][b];
                At2 += At[a][b] * s;
            }

        double V, Vp, Vc, Vpp, Vcc;
        eval_potential(P, phi, chi, V, Vp, Vc, Vpp, Vcc);
        double kp = 0.5 * Pip * Pip, gp = 0.5 * gxx * dp * dp;
        double kc = 0.5 * Pic * Pic, gc = 0.5 * gxx * dc * dc;
        double rho = kp + gp + kc + gc + V;
        double H_res = R3_sc + (2.0 / 3.0) * K * K - At2 - 2.0 * rho;
        double H_scale = std::max(1e-30, (2.0 / 3.0) * K * K + 2.0 * rho);
        D.max_H = std::max(D.max_H, std::fabs(H_res));
        D.max_H_rel = std::max(D.max_H_rel, std::fabs(H_res) / H_scale);
        sumH2 += (H_res / H_scale) * (H_res / H_scale);

        // Momentum constraint: M_a = d_x At^x_a + Chr^x_{xj} At^j_a - Chr^k_{xa} At^x_k + 6 At^x_a dphiB - (2/3) delta^x_a dK - p_a
        // Compute d_x gti^{0j} = -gti^{0l} d_x gt_{lm} gti^{mj}
        double dgti0[3];
        for (int j = 0; j < 3; ++j) {
            double s = 0.0;
            for (int l = 0; l < 3; ++l)
                for (int m = 0; m < 3; ++m) s -= gti[0][l] * dgt[l][m] * gti[m][j];
            dgti0[j] = s;
        }
        double p_cov[3] = {-(Pip * dp + Pic * dc), 0.0, 0.0};
        double mn2 = 0.0;
        for (int a = 0; a < 3; ++a) {
            double dAt_m = 0.0;
            for (int j = 0; j < 3; ++j) dAt_m += dgti0[j] * At[j][a] + gti[0][j] * dAt[j][a];
            double c1 = 0.0, c2 = 0.0;
            for (int j = 0; j < 3; ++j)
                for (int m = 0; m < 3; ++m) c1 += Chr[m][m][j] * Atm[j][a];
            for (int j = 0; j < 3; ++j)
                for (int k = 0; k < 3; ++k) c2 += Chr[k][j][a] * Atm[j][k];
            double ma = dAt_m + c1 - c2 + 6.0 * Atm[0][a] * dphiB - (a == 0 ? (2.0 / 3.0) * dK : 0.0) - p_cov[a];
            double msc = std::sqrt(H_scale);
            D.max_M = std::max(D.max_M, std::fabs(ma) / msc);
            mn2 += (ma / msc) * (ma / msc);
            double ga = Gam[a] + dgti0[a];
            D.max_G = std::max(D.max_G, std::fabs(ga));
        }
        sumM2 += mn2;

        D.alpha_min = std::min(D.alpha_min, alpha); D.alpha_max = std::max(D.alpha_max, alpha);
        D.K_min = std::min(D.K_min, K); D.K_max = std::max(D.K_max, K);
        sumK += K;
        D.phi_min = std::min(D.phi_min, phi); D.phi_max = std::max(D.phi_max, phi); D.phi_avg += phi;
        D.chi_min = std::min(D.chi_min, chi); D.chi_max = std::max(D.chi_max, chi); D.chi_avg += chi;

        double h2_loc = std::max(1e-30, (K * K) / 9.0);
        double three_h2 = 3.0 * h2_loc;
        sum_kp += kp / three_h2; sum_gp += gp / three_h2;
        sum_kc += kc / three_h2; sum_gc += gc / three_h2;
        sum_V += V / three_h2; sum_sig += (0.5 * At2) / three_h2;
        sum_curv += (-0.5 * R3_sc) / three_h2;
        D.E_kp += kp; D.E_gp += gp; D.E_kc += kc; D.E_gc += gc; D.E_V += V;
        D.max_At2_over_K2 = std::max(D.max_At2_over_K2, At2 / std::max(1e-30, K * K));

        double na = u[22 * N + i], nv = u[23 * N + i];
        D.Nacc_min = std::min(D.Nacc_min, na); D.Nacc_max = std::max(D.Nacc_max, na);
        D.Nval_min = std::min(D.Nval_min, nv); D.Nval_max = std::max(D.Nval_max, nv);
        if (K < 0.0 && V > 2.0 * (kp + kc) + At2) D.frac_acc += 1.0;
        bool inv = (K < 0.0 && V > 2.0 * (kp + kc) + At2);
        if (P.require_valley_for_hyb && (P.model == "hybrid_plat" || P.model == "hybrid_epr")) {
            double Mv = (P.model == "hybrid_plat") ? P.M_hyb : P.M_epr;
            inv = inv && (std::fabs(phi) > P.phi_crit) && (!P.hyb_chi_gate || std::fabs(chi) < 0.5 * Mv);
        } else if (P.require_valley_for_hyb && (P.model == "hybrid_plat_ctrl" || P.model == "hybrid_epr_ctrl")) {
            inv = inv && (std::fabs(phi) > P.phi_crit);
        }
        if (inv) D.frac_val += 1.0;
        if (Pip * Pip > 1e-60) {
            double B = (3.0 / (2.0 * PI * PI)) * (h2_loc * h2_loc * B_pref * B_pref) / (Pip * Pip);
            // Wait: B_multi = (3/(2 pi^2)) H^4 / dot_phi^2; if physical V0 scaled by B_pref, H^4 scales as B_pref^2 and dot_phi^2 as B_pref -> net B_pref!
            B = (3.0 / (2.0 * PI * PI)) * (h2_loc * h2_loc * B_pref) / (Pip * Pip);
            D.min_B_multi = std::min(D.min_B_multi, B);
        }
    }
    double invN = 1.0 / N;
    D.l2_H = std::sqrt(sumH2 * invN);
    D.l2_M = std::sqrt(sumM2 * invN);
    D.H_avg = -(sumK * invN) / 3.0;
    D.phi_avg *= invN; D.chi_avg *= invN;
    D.Om_kp = sum_kp * invN; D.Om_gp = sum_gp * invN;
    D.Om_kc = sum_kc * invN; D.Om_gc = sum_gc * invN;
    D.Om_V = sum_V * invN; D.Om_sig = sum_sig * invN; D.Om_curv = sum_curv * invN;
    D.E_kp *= invN; D.E_gp *= invN; D.E_kc *= invN; D.E_gc *= invN; D.E_V *= invN;
    D.frac_acc *= invN; D.frac_val *= invN;
    return D;
}

// ---------------- York Conformal Initial Data ----------------
static bool solve_york_id(Params& P, std::vector<double>& u, double& L_out, double& h0_out,
                          double& psi_min, double& psi_max, double& mom_res, double& ham_res) {
    const int N = P.N;
    u.assign(NV * N, 0.0);
    double h0 = 1.0;
    std::vector<double> phi(N), chi(N), Qp(N), Qc(N);
    std::vector<double> Z[3][3];
    for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) Z[a][b].assign(N, 0.0);

    if (P.ic_mode == "raw") {
        h0 = 1.0;
        if (P.V0_over_h02 > 0.0) P.V0 = P.V0_over_h02;
        L_out = P.L;
        for (int i = 0; i < N; ++i) {
            double x = L_out * i / N;
            phi[i] = P.phi0 + P.f1 * std::cos(2.0 * PI * P.m_phi * x / L_out + P.d_phi)
                     + P.A2_phi * std::cos(2.0 * PI * P.m2_phi * x / L_out + P.d2_phi);
            chi[i] = P.chi0 + P.fc1 * std::cos(2.0 * PI * P.m_chi * x / L_out + P.d_chi)
                     + P.A2_chi * std::cos(2.0 * PI * P.m2_chi * x / L_out + P.d2_chi);
            Qp[i] = P.Q0_phi + P.f0 * std::cos(2.0 * PI * P.m0_phi * x / L_out + P.d0_phi);
            Qc[i] = P.Q0_chi + P.fc0 * std::cos(2.0 * PI * P.m0_chi * x / L_out + P.d0_chi);
            double c = std::cos(2.0 * PI * P.mz * x / L_out + P.alpha_x);
            Z[0][0][i] = -P.b2; Z[0][1][i] = Z[1][0][i] = -P.kappa;
            Z[1][1][i] = -(P.a1 * c + P.b1); Z[1][2][i] = Z[2][1][i] = -(P.a2 * c + P.c3);
            Z[2][2][i] = -Z[0][0][i] - Z[1][1][i];
        }
    } else if (P.ic_mode == "omega" || P.ic_mode == "ratio") {
        double r_gp = P.r_gp, r_kp = P.r_kp, r_gc = P.r_gc, r_kc = P.r_kc;
        double V_here, V_ctrl, t1, t2, t3, t4;
        eval_potential(P, P.phi0, P.chi0, V_here, t1, t2, t3, t4);
        eval_potential(P, P.phi0, 0.0, V_ctrl, t1, t2, t3, t4);
        if (V_here <= 0.0) V_here = P.V0;
        if (V_ctrl <= 0.0) V_ctrl = P.V0;
        double V_unit = V_here;
        if (P.ic_mode == "omega") {
            double om_tot = P.Om_gp + P.Om_kp + P.Om_gc + P.Om_kc;
            if (om_tot >= 1.0 - 1e-12) return false;
            double om_v = 1.0 - om_tot;
            r_gp = P.Om_gp / om_v; r_kp = P.Om_kp / om_v;
            r_gc = P.Om_gc / om_v; r_kc = P.Om_kc / om_v;
            V_unit = V_here;
        } else {
            // In "ratio" mode, scale all gradient and kinetic ratios against the common
            // control energy unit V(phi0, 0), while keeping V(phi0, chi0) in rho_est so
            // k_phys = k_over_h0 * h0 tracks the true initial Hubble scale.
            V_unit = V_ctrl;
        }
        double rho_est = V_here + V_unit * (r_gp + r_kp + r_gc + r_kc);
        h0 = std::sqrt(rho_est / 3.0);
        double k_phys = P.k_over_h0 * h0;
        L_out = (P.m_phi > 0 ? 2.0 * PI * P.m_phi / k_phys : 2.0 * PI / k_phys);
        double kp = 2.0 * PI * P.m_phi / L_out;
        double kc = 2.0 * PI * P.m_chi / L_out;
        double Ap = (r_gp > 0.0 && kp > 0.0) ? std::sqrt(4.0 * r_gp * V_unit) / kp : 0.0;
        double Ac = (r_gc > 0.0 && kc > 0.0) ? std::sqrt(4.0 * r_gc * V_unit) / kc : 0.0;
        double Q0p = P.s_kin_phi * std::sqrt(2.0 * (1.0 - P.f_osc_phi) * r_kp * V_unit);
        double Q1p = std::sqrt(4.0 * P.f_osc_phi * r_kp * V_unit);
        double Q0c = P.s_kin_chi * std::sqrt(2.0 * (1.0 - P.f_osc_chi) * r_kc * V_unit);
        double Q1c = std::sqrt(4.0 * P.f_osc_chi * r_kc * V_unit);
        for (int i = 0; i < N; ++i) {
            double x = L_out * i / N;
            phi[i] = P.phi0 + Ap * std::cos(kp * x + P.d_phi)
                     + P.A2_phi * std::cos(2.0 * PI * P.m2_phi * x / L_out + P.d2_phi);
            chi[i] = P.chi0 + Ac * std::cos(kc * x + P.d_chi)
                     + P.A2_chi * std::cos(2.0 * PI * P.m2_chi * x / L_out + P.d2_chi);
            Qp[i] = Q0p + Q1p * std::cos(2.0 * PI * P.m0_phi * x / L_out + P.d0_phi);
            Qc[i] = Q0c + Q1c * std::cos(2.0 * PI * P.m0_chi * x / L_out + P.d0_chi);
            double cz = std::cos(2.0 * PI * P.mz * x / L_out + P.alpha_x);
            Z[0][0][i] = -P.b2 * h0; Z[0][1][i] = Z[1][0][i] = -P.kappa * h0;
            Z[1][1][i] = -(P.a1 * cz + P.b1) * h0; Z[1][2][i] = Z[2][1][i] = -(P.a2 * cz + P.c3) * h0;
            Z[2][2][i] = -Z[0][0][i] - Z[1][1][i];
        }
        std::vector<double> dpt, dct; d1_fft(phi, L_out, dpt); d1_fft(chi, L_out, dct);
        double mean_rho = 0.0;
        for (int i = 0; i < N; ++i) {
            double V, t1_, t2_, t3_, t4_; eval_potential(P, phi[i], chi[i], V, t1_, t2_, t3_, t4_);
            double z2 = 0.0; for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) z2 += Z[a][b][i] * Z[a][b][i];
            mean_rho += 0.5 * (z2 + Qp[i] * Qp[i] + Qc[i] * Qc[i] + dpt[i] * dpt[i] + dct[i] * dct[i]) + V;
        }
        h0 = std::sqrt((mean_rho / N) / 3.0);
    } else if (P.ic_mode == "epr") {
        double V0_ref, t1, t2, t3, t4; eval_potential(P, P.phi0, P.chi0, V0_ref, t1, t2, t3, t4);
        double H_hom = std::sqrt((0.5 * (P.epr_vphi0 * P.epr_vphi0 + P.epr_vchi0 * P.epr_vchi0) + V0_ref) / 3.0);
        L_out = 2.0 * PI * P.epr_f / H_hom;
        for (int i = 0; i < N; ++i) {
            double x = L_out * i / N;
            phi[i] = P.phi0 * (1.0 + P.epr_A_phi * std::sin(2.0 * PI * P.m_phi * x / L_out + P.d_phi));
            chi[i] = P.chi0 * (1.0 + P.epr_A_chi * std::sin(2.0 * PI * P.m_chi * x / L_out + P.d_chi + P.epr_phase_diff));
            Qp[i] = P.epr_vphi0; Qc[i] = P.epr_vchi0;
        }
        std::vector<double> dp, dc; d1_fft(phi, L_out, dp); d1_fft(chi, L_out, dc);
        double mean_rho = 0.0;
        for (int i = 0; i < N; ++i) {
            double V, t1_, t2_, t3_, t4_; eval_potential(P, phi[i], chi[i], V, t1_, t2_, t3_, t4_);
            mean_rho += 0.5 * (Qp[i] * Qp[i] + Qc[i] * Qc[i] + dp[i] * dp[i] + dc[i] * dc[i]) + V;
        }
        h0 = std::sqrt((mean_rho / N) / 3.0);
    } else return false;

    std::vector<double> dphi, dchi; d1_fft(phi, L_out, dphi); d1_fft(chi, L_out, dchi);
    double mean_p = 0.0, mean_d2 = 0.0;
    for (int i = 0; i < N; ++i) {
        mean_p += Qp[i] * dphi[i] + Qc[i] * dchi[i];
        mean_d2 += dphi[i] * dphi[i] + dchi[i] * dchi[i];
    }
    mean_p /= N; mean_d2 /= N;
    if (P.enforce_zero_mean_mom && std::fabs(mean_p) > 1e-14 && mean_d2 > 1e-30) {
        for (int i = 0; i < N; ++i) { Qp[i] -= mean_p * dphi[i] / mean_d2; Qc[i] -= mean_p * dchi[i] / mean_d2; }
    }
    std::vector<double> rhs_m(N), A11_L;
    for (int i = 0; i < N; ++i) rhs_m[i] = -(Qp[i] * dphi[i] + Qc[i] * dchi[i]);
    inv_d1_fft(rhs_m, L_out, A11_L);
    for (int i = 0; i < N; ++i) {
        Z[0][0][i] += A11_L[i]; Z[1][1][i] -= 0.5 * A11_L[i]; Z[2][2][i] -= 0.5 * A11_L[i];
    }
    std::vector<double> dZ00; d1_fft(Z[0][0], L_out, dZ00);
    mom_res = 0.0;
    for (int i = 0; i < N; ++i) mom_res = std::max(mom_res, std::fabs(dZ00[i] - rhs_m[i]));

    std::vector<double> Z2Q2(N), dphi2(N), Varr(N);
    for (int i = 0; i < N; ++i) {
        double z2 = 0.0; for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) z2 += Z[a][b][i] * Z[a][b][i];
        Z2Q2[i] = z2 + Qp[i] * Qp[i] + Qc[i] * Qc[i];
        dphi2[i] = dphi[i] * dphi[i] + dchi[i] * dchi[i];
        double V, t1, t2, t3, t4; eval_potential(P, phi[i], chi[i], V, t1, t2, t3, t4);
        Varr[i] = V;
    }

    const double dx = L_out / N;
    std::vector<double> psi(N, 1.0), d2psi(N), F(N), dpsi(N);
    std::vector<double> a(N), b(N), c(N), d(N), e(N);
    auto solve_psi = [&](double h_use, int max_it) -> bool {
        ham_res = 1e300;
        for (int it = 0; it < max_it; ++it) {
            d2_fft(psi, L_out, d2psi);
            ham_res = 0.0;
            for (int i = 0; i < N; ++i) {
                double p = psi[i], p2 = p * p, p4 = p2 * p2, p5 = p4 * p, pm7 = 1.0 / (p5 * p2);
                double coef = h_use * h_use - Varr[i] / 3.0;
                F[i] = d2psi[i] + 0.125 * pm7 * Z2Q2[i] - 0.75 * p5 * coef + 0.125 * p * dphi2[i];
                ham_res = std::max(ham_res, std::fabs(F[i]));
            }
            if (ham_res < 1e-12 * std::max(1.0, h_use * h_use)) return true;
            double inv = 1.0 / (12.0 * dx * dx);
            for (int i = 0; i < N; ++i) {
                double p = psi[i], p2 = p * p, p4 = p2 * p2, pm8 = 1.0 / (p4 * p4);
                double coef = h_use * h_use - Varr[i] / 3.0;
                double diag = -0.875 * pm8 * Z2Q2[i] - 3.75 * p4 * coef + 0.125 * dphi2[i];
                a[i] = -inv; b[i] = 16.0 * inv; c[i] = -30.0 * inv + diag; d[i] = 16.0 * inv; e[i] = -inv;
                F[i] = -F[i];
            }
            if (!solve_cyclic_penta(N, a, b, c, d, e, F, dpsi)) return false;
            double step = 1.0;
            while (step > 1e-4) {
                double mn = 1e300;
                for (int i = 0; i < N; ++i) mn = std::min(mn, psi[i] + step * dpsi[i]);
                if (mn > 0.05) break;
                step *= 0.5;
            }
            if (step <= 1e-4) return false;
            for (int i = 0; i < N; ++i) psi[i] += step * dpsi[i];
        }
        return ham_res < 1e-8 * std::max(1.0, h_use * h_use);
    };

    if (!solve_psi(h0, 50)) {
        double h_try = h0;
        for (int outer = 0; outer < 12; ++outer) {
            double num = 0.0, den = 0.0;
            for (int i = 0; i < N; ++i) {
                double p = psi[i], p2 = p * p, p4 = p2 * p2, p5 = p4 * p, pm7 = 1.0 / (p5 * p2);
                num += 0.125 * pm7 * Z2Q2[i] + 0.25 * p5 * Varr[i] + 0.125 * p * dphi2[i];
                den += 0.75 * p5;
            }
            if (num <= 0.0 || den <= 0.0) return false;
            h_try = std::sqrt(num / den);
            if (solve_psi(h_try, 30)) { h0 = h_try; break; }
            h0 = h_try;
        }
    }
    if (ham_res > 1e-7 * std::max(1.0, h0 * h0)) return false;

    h0_out = h0;
    psi_min = 1e300; psi_max = -1e300;
    for (int i = 0; i < N; ++i) {
        double p = psi[i], p6 = p * p * p * p * p * p;
        psi_min = std::min(psi_min, p); psi_max = std::max(psi_max, p);
        u[0 * N + i] = std::log(p); // phi_B = ln(psi) -> exp(4 phi_B) = psi^4
        u[1 * N + i] = 1.0; u[4 * N + i] = 1.0; u[6 * N + i] = 1.0; // gt = delta_{ij}
        u[7 * N + i] = -3.0 * h0; // K = -3 H < 0 (expanding!)
        // At_{ij} = psi^-6 A_{ij}  (check: K_{ij} = psi^-2 A_{ij} + (1/3) K psi^4 delta_{ij} = psi^4 (At_{ij} + (1/3)K delta_{ij}))
        // Wait: momentum constraint d_j A^{ij} = psi^{10} p^i = -(Qp dphi + Qc dchi) -> A_{ij} = Z_{ij} exact!
        u[8 * N + i] = Z[0][0][i] / p6;
        u[9 * N + i] = Z[0][1][i] / p6;
        u[10 * N + i] = Z[0][2][i] / p6;
        u[11 * N + i] = Z[1][1][i] / p6;
        u[12 * N + i] = Z[1][2][i] / p6;
        u[13 * N + i] = Z[2][2][i] / p6;
        // Gam = 0, alpha = 1
        u[17 * N + i] = 1.0;
        u[18 * N + i] = phi[i];
        u[19 * N + i] = Qp[i] / p6;
        u[20 * N + i] = chi[i];
        u[21 * N + i] = Qc[i] / p6;
    }
    return true;
}

static void parse_args(int argc, char** argv, Params& P) {
    for (int i = 1; i < argc; ++i) {
        std::string k = argv[i];
        auto need = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << k << "\n"; std::exit(2); }
            return argv[++i];
        };
        if (k == "--model") P.model = need();
        else if (k == "--N") P.N = std::stoi(need());
        else if (k == "--L") P.L = std::stod(need());
        else if (k == "--cfl") P.cfl = std::stod(need());
        else if (k == "--ko_sigma") P.ko_sigma = std::stod(need());
        else if (k == "--t_max") P.t_max = std::stod(need());
        else if (k == "--target_Ne") P.target_Ne = std::stod(need());
        else if (k == "--dt_frac_H") P.dt_frac_H = std::stod(need());
        else if (k == "--dt_pot_fac") P.dt_pot_fac = std::stod(need());
        else if (k == "--max_steps") P.max_steps = std::stoi(need());
        else if (k == "--gauge_c1") P.gauge_c1 = std::stod(need());
        else if (k == "--gauge_c2") P.gauge_c2 = std::stod(need());
        else if (k == "--pure_geodesic") P.pure_geodesic = (std::stoi(need()) != 0);
        else if (k == "--project_alg") P.project_alg = (std::stoi(need()) != 0);
        else if (k == "--stop_on_60") P.stop_on_60 = (std::stoi(need()) != 0);
        else if (k == "--V0") P.V0 = std::stod(need());
        else if (k == "--V0_over_h02") P.V0_over_h02 = std::stod(need());
        else if (k == "--B_V0_scale") P.B_V0_scale = std::stod(need());
        else if (k == "--gamma") P.gamma = std::stod(need());
        else if (k == "--m_chi_ratio") P.m_chi_ratio = std::stod(need());
        else if (k == "--lambda_g") P.lambda_g = std::stod(need());
        else if (k == "--M_hyb") P.M_hyb = std::stod(need());
        else if (k == "--c_phi") P.c_phi = std::stod(need());
        else if (k == "--phi_crit") P.phi_crit = std::stod(need());
        else if (k == "--mu_epr") P.mu_epr = std::stod(need());
        else if (k == "--nu_epr") P.nu_epr = std::stod(need());
        else if (k == "--M_epr") P.M_epr = std::stod(need());
        else if (k == "--m_quad") P.m_quad = std::stod(need());
        else if (k == "--ic_mode") P.ic_mode = need();
        else if (k == "--phi0") P.phi0 = std::stod(need());
        else if (k == "--chi0") P.chi0 = std::stod(need());
        else if (k == "--Q0_phi") P.Q0_phi = std::stod(need());
        else if (k == "--Q0_chi") P.Q0_chi = std::stod(need());
        else if (k == "--d_phi") P.d_phi = std::stod(need());
        else if (k == "--d_chi") P.d_chi = std::stod(need());
        else if (k == "--d0_phi") P.d0_phi = std::stod(need());
        else if (k == "--d0_chi") P.d0_chi = std::stod(need());
        else if (k == "--m_phi") P.m_phi = std::stoi(need());
        else if (k == "--m_chi") P.m_chi = std::stoi(need());
        else if (k == "--m0_phi") P.m0_phi = std::stoi(need());
        else if (k == "--m0_chi") P.m0_chi = std::stoi(need());
        else if (k == "--k_over_h0") P.k_over_h0 = std::stod(need());
        else if (k == "--Om_gp") P.Om_gp = std::stod(need());
        else if (k == "--Om_kp") P.Om_kp = std::stod(need());
        else if (k == "--Om_gc") P.Om_gc = std::stod(need());
        else if (k == "--Om_kc") P.Om_kc = std::stod(need());
        else if (k == "--r_gp") P.r_gp = std::stod(need());
        else if (k == "--r_kp") P.r_kp = std::stod(need());
        else if (k == "--r_gc") P.r_gc = std::stod(need());
        else if (k == "--r_kc") P.r_kc = std::stod(need());
        else if (k == "--s_kin_phi") P.s_kin_phi = std::stod(need());
        else if (k == "--s_kin_chi") P.s_kin_chi = std::stod(need());
        else if (k == "--f_osc_phi") P.f_osc_phi = std::stod(need());
        else if (k == "--f_osc_chi") P.f_osc_chi = std::stod(need());
        else if (k == "--f1") P.f1 = std::stod(need());
        else if (k == "--f0") P.f0 = std::stod(need());
        else if (k == "--fc1") P.fc1 = std::stod(need());
        else if (k == "--fc0") P.fc0 = std::stod(need());
        else if (k == "--a1") P.a1 = std::stod(need());
        else if (k == "--a2") P.a2 = std::stod(need());
        else if (k == "--b1") P.b1 = std::stod(need());
        else if (k == "--b2") P.b2 = std::stod(need());
        else if (k == "--c3") P.c3 = std::stod(need());
        else if (k == "--kappa") P.kappa = std::stod(need());
        else if (k == "--mz") P.mz = std::stoi(need());
        else if (k == "--alpha_x") P.alpha_x = std::stod(need());
        else if (k == "--epr_vphi0") P.epr_vphi0 = std::stod(need());
        else if (k == "--epr_vchi0") P.epr_vchi0 = std::stod(need());
        else if (k == "--epr_A_phi") P.epr_A_phi = std::stod(need());
        else if (k == "--epr_A_chi") P.epr_A_chi = std::stod(need());
        else if (k == "--epr_f") P.epr_f = std::stod(need());
        else if (k == "--epr_phase_diff") P.epr_phase_diff = std::stod(need());
        else if (k == "--A2_phi") P.A2_phi = std::stod(need());
        else if (k == "--d2_phi") P.d2_phi = std::stod(need());
        else if (k == "--m2_phi") P.m2_phi = std::stoi(need());
        else if (k == "--A2_chi") P.A2_chi = std::stod(need());
        else if (k == "--d2_chi") P.d2_chi = std::stod(need());
        else if (k == "--m2_chi") P.m2_chi = std::stoi(need());
        else if (k == "--enforce_zero_mean_mom") P.enforce_zero_mean_mom = (std::stoi(need()) != 0);
        else if (k == "--require_valley_for_hyb") P.require_valley_for_hyb = (std::stoi(need()) != 0);
        else if (k == "--hyb_chi_gate") P.hyb_chi_gate = (std::stoi(need()) != 0);
        else if (k == "--trace_file") P.trace_file = need();
        else if (k == "--trace_every") P.trace_every = std::stoi(need());
        else if (k == "--final_profile_file") P.final_profile_file = need();
        else { std::cerr << "Unknown arg: " << k << "\n"; std::exit(2); }
    }
}

int main(int argc, char** argv) {
    Params P;
    parse_args(argc, argv, P);
    if ((P.N & (P.N - 1)) != 0 || P.N < 16) { std::cerr << "N must be power of 2 >= 16\n"; return 2; }

    std::vector<double> u, utmp, k1, k2, k3, k4;
    double L = P.L, h0 = 1.0, psi_min = 0, psi_max = 0, mom_res = 0, ham_res = 0;
    if (!solve_york_id(P, u, L, h0, psi_min, psi_max, mom_res, ham_res)) {
        std::cout << "{\"status\":\"id_failed\"}\n";
        return 0;
    }
    const int N = P.N, sz = NV * N;
    const double dx = L / N;
    utmp.resize(sz); k1.resize(sz); k2.resize(sz); k3.resize(sz); k4.resize(sz);
    Workspace W; W.resize(N);

    Diag D0 = compute_diag(P, N, dx, u, W);
    std::ofstream tf;
    if (!P.trace_file.empty()) {
        tf.open(P.trace_file);
        tf << "t,H_avg,Nacc_min,Nacc_max,Nval_max,phi_min,phi_max,phi_avg,chi_min,chi_max,chi_avg,"
           << "Om_kp,Om_gp,Om_kc,Om_gc,Om_V,Om_sig,Om_curv,max_H_rel,l2_H,max_M,l2_M,max_G,alpha_min,alpha_max,K_max,min_B_multi,frac_acc,frac_val\n";
    }
    auto log_tr = [&](double t, const Diag& D) {
        if (!tf.is_open()) return;
        tf << std::setprecision(10) << t << "," << D.H_avg << "," << D.Nacc_min << "," << D.Nacc_max << "," << D.Nval_max << ","
           << D.phi_min << "," << D.phi_max << "," << D.phi_avg << "," << D.chi_min << "," << D.chi_max << "," << D.chi_avg << ","
           << D.Om_kp << "," << D.Om_gp << "," << D.Om_kc << "," << D.Om_gc << "," << D.Om_V << "," << D.Om_sig << "," << D.Om_curv << ","
           << D.max_H_rel << "," << D.l2_H << "," << D.max_M << "," << D.l2_M << "," << D.max_G << ","
           << D.alpha_min << "," << D.alpha_max << "," << D.K_max << "," << D.min_B_multi << "," << D.frac_acc << "," << D.frac_val << "\n";
    };
    log_tr(0.0, D0);

    double t = 0.0;
    int step = 0;
    double max_H_all = D0.max_H_rel, max_l2H_all = D0.l2_H, max_M_all = D0.max_M, max_l2M_all = D0.l2_M;
    double max_G_all = D0.max_G, min_alpha_all = D0.alpha_min, max_K_all = D0.K_max;
    bool any_turnaround = false;
    bool any_inf_60 = false;
    std::string status = "ok";
    double H_inf = std::sqrt(P.V0 / 3.0);
    double B_dur = 0.0, B_dur_max = 0.0;

    while (t < P.t_max && step < P.max_steps) {
        double c1, f1, H1, c2, f2, H2, c3, f3, H3, c4, f4, H4;
        if (!eval_rhs(P, N, dx, u, W, k1, c1, f1, H1)) { status = "rhs_fail"; break; }
        double dt_cfl = (c1 > 1e-18) ? (P.cfl * dx / c1) : P.t_max;
        double dt_pot = (f1 > 1e-18) ? (P.dt_pot_fac / f1) : P.t_max;
        double dt_H = (std::fabs(H1) > 1e-18) ? (P.dt_frac_H / std::fabs(H1)) : P.t_max;
        double dt = std::min({dt_cfl, dt_pot, dt_H});
        if (dt < 1e-10 * std::max(1.0 / h0, 1.0)) { status = "dt_underflow"; break; }
        if (t + dt > P.t_max) dt = P.t_max - t;

        for (int idx = 0; idx < sz; ++idx) utmp[idx] = u[idx] + 0.5 * dt * k1[idx];
        if (!eval_rhs(P, N, dx, utmp, W, k2, c2, f2, H2)) { status = "rk2_fail"; break; }
        for (int idx = 0; idx < sz; ++idx) utmp[idx] = u[idx] + 0.5 * dt * k2[idx];
        if (!eval_rhs(P, N, dx, utmp, W, k3, c3, f3, H3)) { status = "rk3_fail"; break; }
        for (int idx = 0; idx < sz; ++idx) utmp[idx] = u[idx] + dt * k3[idx];
        if (!eval_rhs(P, N, dx, utmp, W, k4, c4, f4, H4)) { status = "rk4_fail"; break; }
        for (int idx = 0; idx < sz; ++idx)
            u[idx] += (dt / 6.0) * (k1[idx] + 2.0 * k2[idx] + 2.0 * k3[idx] + k4[idx]);
        if (P.project_alg) enforce_algebraic(N, u);
        t += dt; ++step;

        bool bad = false;
        for (int idx = 0; idx < sz; ++idx) if (!std::isfinite(u[idx])) { bad = true; break; }
        if (bad) { status = "nan"; break; }

        if ((step % P.trace_every == 0) || (t >= P.t_max - 1e-12 * P.t_max)) {
            Diag D = compute_diag(P, N, dx, u, W);
            max_H_all = std::max(max_H_all, D.max_H_rel);
            max_l2H_all = std::max(max_l2H_all, D.l2_H);
            max_M_all = std::max(max_M_all, D.max_M);
            max_l2M_all = std::max(max_l2M_all, D.l2_M);
            max_G_all = std::max(max_G_all, D.max_G);
            min_alpha_all = std::min(min_alpha_all, D.alpha_min);
            max_K_all = std::max(max_K_all, D.K_max);
            if (D.K_max > 0.0) any_turnaround = true;
            if (D.frac_acc > 0.0 && D.min_B_multi > 1.0) {
                B_dur += dt * P.trace_every * D.H_avg;
                B_dur_max = std::max(B_dur_max, B_dur);
            } else B_dur = 0.0;
            log_tr(t, D);
            if (D.Nval_max >= P.target_Ne) any_inf_60 = true;
            if (P.stop_on_60 && any_inf_60) { status = "reached_target_Ne"; break; }
            if (D.max_H_rel > 5.0) { status = "constraint_blowup"; break; }
            // Early stop when entire box has exited inflation and energy density fell below plateau
            if (P.stop_on_60 && D.H_avg < 0.2 * H_inf && D.frac_val < 1e-9 && D.Nacc_max < P.target_Ne) {
                status = "inflation_ended_early"; break;
            }
            if (P.stop_on_60 && (P.model == "hybrid_plat" || P.model == "hybrid_epr") &&
                D.frac_val < 1e-9 && D.Om_V < 0.2 && D.H_avg < 0.6 * H_inf && step > 100) {
                status = "waterfall_ended_early"; break;
            }
            if (P.stop_on_60 && (P.model == "hybrid_plat_ctrl" || P.model == "hybrid_epr_ctrl") &&
                D.frac_val < 1e-9 && D.phi_max < P.phi_crit - 0.1 && step > 100) {
                status = "passed_phi_crit_early"; break;
            }
            // If every single point has left the inflationary plateau (phi < 0.5 for Starobinsky) and H < 0.5 H_inf
            if (P.stop_on_60 && (P.model == "starobinsky_1f" || P.model == "starobinsky_light" || P.model == "starobinsky_coupled") &&
                D.phi_max < 0.5 && D.H_avg < 0.5 * H_inf && D.frac_acc < 1e-9) {
                status = "left_plateau_early"; break;
            }
            if (D.alpha_min < 1e-4 && D.frac_val < 1e-9) { status = "collapse"; break; }
        }
    }

    Diag Df = compute_diag(P, N, dx, u, W);
    max_H_all = std::max(max_H_all, Df.max_H_rel);
    max_l2H_all = std::max(max_l2H_all, Df.l2_H);
    max_M_all = std::max(max_M_all, Df.max_M);
    max_l2M_all = std::max(max_l2M_all, Df.l2_M);
    max_G_all = std::max(max_G_all, Df.max_G);
    min_alpha_all = std::min(min_alpha_all, Df.alpha_min);
    max_K_all = std::max(max_K_all, Df.K_max);
    if (Df.K_max > 0.0) any_turnaround = true;
    if (Df.Nval_max >= P.target_Ne) any_inf_60 = true;

    if (!P.final_profile_file.empty()) {
        std::ofstream pf(P.final_profile_file);
        pf << "x,phi,chi,Pip,Pic,K,alpha,Nacc_loc,Nval_loc\n";
        for (int i = 0; i < N; ++i) {
            pf << std::setprecision(10) << (L * i / N) << ","
               << u[18 * N + i] << "," << u[20 * N + i] << ","
               << u[19 * N + i] << "," << u[21 * N + i] << ","
               << u[7 * N + i] << "," << u[17 * N + i] << ","
               << u[22 * N + i] << "," << u[23 * N + i] << "\n";
        }
    }

    std::cout << std::setprecision(12)
              << "{\"status\":\"" << status << "\""
              << ",\"model\":\"" << P.model << "\",\"N\":" << N << ",\"L\":" << L
              << ",\"h0\":" << h0 << ",\"H_final\":" << Df.H_avg << ",\"t_final\":" << t << ",\"steps\":" << step
              << ",\"psi_min\":" << psi_min << ",\"psi_max\":" << psi_max
              << ",\"id_mom_res\":" << mom_res << ",\"id_ham_res\":" << ham_res
              << ",\"Om_kp0\":" << D0.Om_kp << ",\"Om_gp0\":" << D0.Om_gp
              << ",\"Om_kc0\":" << D0.Om_kc << ",\"Om_gc0\":" << D0.Om_gc
              << ",\"Om_V0\":" << D0.Om_V << ",\"Om_sig0\":" << D0.Om_sig << ",\"Om_curv0\":" << D0.Om_curv
              << ",\"E_kp0\":" << D0.E_kp << ",\"E_gp0\":" << D0.E_gp
              << ",\"E_kc0\":" << D0.E_kc << ",\"E_gc0\":" << D0.E_gc << ",\"E_V0\":" << D0.E_V
              << ",\"Nacc_min\":" << Df.Nacc_min << ",\"Nacc_max\":" << Df.Nacc_max
              << ",\"Nval_min\":" << Df.Nval_min << ",\"Nval_max\":" << Df.Nval_max
              << ",\"any_inf_60\":" << (any_inf_60 ? 1 : 0)
              << ",\"any_turnaround\":" << (any_turnaround ? 1 : 0)
              << ",\"phi_avg_f\":" << Df.phi_avg << ",\"phi_min_f\":" << Df.phi_min << ",\"phi_max_f\":" << Df.phi_max
              << ",\"chi_avg_f\":" << Df.chi_avg << ",\"chi_min_f\":" << Df.chi_min << ",\"chi_max_f\":" << Df.chi_max
              << ",\"Om_gp_f\":" << Df.Om_gp << ",\"Om_gc_f\":" << Df.Om_gc << ",\"Om_sig_f\":" << Df.Om_sig << ",\"Om_curv_f\":" << Df.Om_curv
              << ",\"B_multi_min_f\":" << Df.min_B_multi << ",\"B_multi_dur\":" << B_dur_max
              << ",\"max_H_rel\":" << Df.max_H_rel << ",\"l2_H\":" << Df.l2_H
              << ",\"max_M\":" << Df.max_M << ",\"l2_M\":" << Df.l2_M
              << ",\"max_H_all\":" << max_H_all << ",\"max_l2H_all\":" << max_l2H_all
              << ",\"max_M_all\":" << max_M_all << ",\"max_l2M_all\":" << max_l2M_all
              << ",\"max_G_all\":" << max_G_all << ",\"min_alpha_all\":" << min_alpha_all
              << ",\"max_K_all\":" << max_K_all << ",\"frac_acc_f\":" << Df.frac_acc << ",\"frac_val_f\":" << Df.frac_val
              << "}\n";
    return 0;
}
