// Standalone 1+1D planar full-GR two-scalar-field solver in mean-curvature-normalized
// orthonormal-tetrad CMC slicing (Buchman-Bardeen / Ijjas-Garfinkle-Steinhardt form;
// arXiv:2304.12150 Appendix A with the corrected sign of the eps*Sigma*DN term in d_t n_{ab},
// matching arXiv:2608.24997 Eq. (11)).
//
// Units: reduced Planck mass M_Pl = 1 / sqrt(8 pi G) = 1.
// Spatial variation strictly along x in [0, L] (periodic); translational symmetry in y, z.
// Discretization: 4th-order centered finite differences, RK4 time integration,
// exact 4th-order cyclic pentadiagonal direct solve for the CMC lapse equation,
// spectral (radix-2 FFT) York conformal initial-data solver, optional 6th-order
// Kreiss-Oliger dissipation.
//
// Compile: g++ -O3 -std=c++17 -o tetrad_cmc_2field tetrad_cmc_2field.cpp -lm

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;
static constexpr double GAMMA_STARO = 0.81649658092772603273; // sqrt(2/3)

// Levi-Civita symbol
static const double EPS[3][3][3] = {
    {{0, 0, 0}, {0, 0, 1}, {0, -1, 0}},
    {{0, 0, -1}, {0, 0, 0}, {1, 0, 0}},
    {{0, 1, 0}, {-1, 0, 0}, {0, 0, 0}}
};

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
    if (invert) {
        for (auto& x : a) x /= (double)n;
    }
}

static void d1_fft(const std::vector<double>& f, double L, std::vector<double>& df) {
    const int n = (int)f.size();
    std::vector<std::complex<double>> a(n);
    for (int i = 0; i < n; ++i) a[i] = f[i];
    fft_inplace(a, false);
    double k0 = 2.0 * PI / L;
    for (int m = 0; m < n; ++m) {
        int km = (m <= n / 2) ? m : m - n;
        if (m == n / 2) a[m] = 0.0;
        else a[m] *= std::complex<double>(0.0, km * k0);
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

// ---------------- Cyclic Pentadiagonal Solver (O(N) via Woodbury) ----------------
// Solves A x = b where A is periodic banded with offsets {-2,-1,0,1,2}.
// Decompose A = B + U V^T where B is non-cyclic pentadiagonal and U V^T restores the 4 corners:
//   row 0:   cols N-2, N-1  (entries a[0], b[0])
//   row 1:   col  N-1       (entry a[1])
//   row N-2: col  0         (entry e[N-2])
//   row N-1: cols 0, 1      (entries d[N-1], e[N-1])
// Using 4-vector Woodbury: U = [e_0, e_1, e_{N-2}, e_{N-1}],
//   V^T x = [a[0] x_{N-2} + b[0] x_{N-1}, a[1] x_{N-1}, e[N-2] x_0, d[N-1] x_0 + e[N-1] x_1].
static bool solve_banded_penta(int n,
                               const std::vector<double>& a,
                               const std::vector<double>& b,
                               const std::vector<double>& c,
                               const std::vector<double>& d,
                               const std::vector<double>& e,
                               const std::vector<double>& rhs,
                               std::vector<double>& x) {
    // Standard banded LU without pivoting (strictly diagonally dominant for lapse eq)
    // Wait: with 4th-order d2, diag=30, off=-16,-16,1,1; with c_coeff>0 and advection small,
    // use partial pivoting within band width 2 (at most 5-wide upper) for total safety.
    std::vector<double> m0(n), m1(n), u0(n), u1(n), u2(n), u3(n), u4(n);
    std::vector<int> piv(n);
    std::vector<std::array<double, 5>> band(n); // band[i][j] = col i - 2 + j
    for (int i = 0; i < n; ++i) {
        band[i] = {a[i], b[i], c[i], d[i], e[i]};
    }
    // Better: direct compact LU for bandwidth l=2, u=2 (NR bandec style)
    const int kl = 2, ku = 2, w = kl + ku + 1;
    std::vector<double> A(n * w, 0.0);
    for (int i = 0; i < n; ++i) {
        A[i * w + 0] = a[i];
        A[i * w + 1] = b[i];
        A[i * w + 2] = c[i];
        A[i * w + 3] = d[i];
        A[i * w + 4] = e[i];
    }
    // Zero corner entries outside non-cyclic band
    A[0 * w + 0] = 0.0; A[0 * w + 1] = 0.0;
    A[1 * w + 0] = 0.0;
    A[(n - 2) * w + 4] = 0.0;
    A[(n - 1) * w + 3] = 0.0; A[(n - 1) * w + 4] = 0.0;

    // Shift rows left for bandec layout (col = i - kl + j -> shift up to j=0..kl+ku)
    std::vector<double> L(n * kl, 0.0);
    std::vector<int> p(n, 0);
    std::vector<double> y = rhs;
    // Left-justify first two rows
    for (int i = 0; i < kl; ++i) {
        int l = kl - i;
        for (int j = l; j < w; ++j) A[i * w + (j - l)] = A[i * w + j];
        for (int j = w - l; j < w; ++j) A[i * w + j] = 0.0;
    }
    int ll = kl;
    for (int k = 0; k < n; ++k) {
        double dum = A[k * w + 0];
        int ip = k;
        if (ll < n) ++ll;
        for (int j = k + 1; j < ll; ++j) {
            if (std::fabs(A[j * w + 0]) > std::fabs(dum)) {
                dum = A[j * w + 0];
                ip = j;
            }
        }
        p[k] = ip;
        if (std::fabs(dum) < 1e-30) return false;
        if (ip != k) {
            for (int j = 0; j < w; ++j) std::swap(A[k * w + j], A[ip * w + j]);
            std::swap(y[k], y[ip]);
        }
        for (int i = k + 1; i < ll; ++i) {
            dum = A[i * w + 0] / A[k * w + 0];
            L[k * kl + (i - k - 1)] = dum;
            for (int j = 1; j < w; ++j) A[i * w + (j - 1)] = A[i * w + j] - dum * A[k * w + j];
            A[i * w + (w - 1)] = 0.0;
            y[i] -= dum * y[k];
        }
    }
    // Back substitution
    x.assign(n, 0.0);
    ll = 1;
    for (int i = n - 1; i >= 0; --i) {
        double dum = y[i];
        for (int k = 1; k < ll; ++k) dum -= A[i * w + k] * x[k + i];
        x[i] = dum / A[i * w + 0];
        if (ll < w) ++ll;
    }
    return true;
}

// Factor once and solve multiple RHS for Woodbury
struct BandedPentaLU {
    int n = 0;
    static constexpr int kl = 2, ku = 2, w = 5;
    std::vector<double> A, L;
    std::vector<int> p;
    bool factor(int N,
                const std::vector<double>& a,
                const std::vector<double>& b,
                const std::vector<double>& c,
                const std::vector<double>& d,
                const std::vector<double>& e) {
        n = N;
        A.assign(n * w, 0.0);
        L.assign(n * kl, 0.0);
        p.assign(n, 0);
        for (int i = 0; i < n; ++i) {
            A[i * w + 0] = a[i];
            A[i * w + 1] = b[i];
            A[i * w + 2] = c[i];
            A[i * w + 3] = d[i];
            A[i * w + 4] = e[i];
        }
        A[0 * w + 0] = 0.0; A[0 * w + 1] = 0.0;
        A[1 * w + 0] = 0.0;
        A[(n - 2) * w + 4] = 0.0;
        A[(n - 1) * w + 3] = 0.0; A[(n - 1) * w + 4] = 0.0;
        for (int i = 0; i < kl; ++i) {
            int l = kl - i;
            for (int j = l; j < w; ++j) A[i * w + (j - l)] = A[i * w + j];
            for (int j = w - l; j < w; ++j) A[i * w + j] = 0.0;
        }
        int ll = kl;
        for (int k = 0; k < n; ++k) {
            double dum = A[k * w + 0];
            int ip = k;
            if (ll < n) ++ll;
            for (int j = k + 1; j < ll; ++j) {
                if (std::fabs(A[j * w + 0]) > std::fabs(dum)) {
                    dum = A[j * w + 0];
                    ip = j;
                }
            }
            p[k] = ip;
            if (std::fabs(dum) < 1e-30) return false;
            if (ip != k) {
                for (int j = 0; j < w; ++j) std::swap(A[k * w + j], A[ip * w + j]);
            }
            for (int i = k + 1; i < ll; ++i) {
                dum = A[i * w + 0] / A[k * w + 0];
                L[k * kl + (i - k - 1)] = dum;
                for (int j = 1; j < w; ++j) A[i * w + (j - 1)] = A[i * w + j] - dum * A[k * w + j];
                A[i * w + (w - 1)] = 0.0;
            }
        }
        return true;
    }
    void solve(const std::vector<double>& rhs, std::vector<double>& x) const {
        x = rhs;
        int ll = kl;
        for (int k = 0; k < n; ++k) {
            if (ll < n) ++ll;
            int ip = p[k];
            if (ip != k) std::swap(x[k], x[ip]);
            for (int i = k + 1; i < ll; ++i) x[i] -= L[k * kl + (i - k - 1)] * x[k];
        }
        ll = 1;
        for (int i = n - 1; i >= 0; --i) {
            double dum = x[i];
            for (int k = 1; k < ll; ++k) dum -= A[i * w + k] * x[k + i];
            x[i] = dum / A[i * w + 0];
            if (ll < w) ++ll;
        }
    }
};

static bool solve_4x4(double M[4][4], double rhs[4], double sol[4]) {
    double A[4][5];
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) A[i][j] = M[i][j];
        A[i][4] = rhs[i];
    }
    for (int k = 0; k < 4; ++k) {
        int piv = k;
        for (int i = k + 1; i < 4; ++i)
            if (std::fabs(A[i][k]) > std::fabs(A[piv][k])) piv = i;
        if (std::fabs(A[piv][k]) < 1e-30) return false;
        if (piv != k)
            for (int j = k; j < 5; ++j) std::swap(A[k][j], A[piv][j]);
        for (int i = k + 1; i < 4; ++i) {
            double f = A[i][k] / A[k][k];
            for (int j = k; j < 5; ++j) A[i][j] -= f * A[k][j];
        }
    }
    for (int i = 3; i >= 0; --i) {
        double s = A[i][4];
        for (int j = i + 1; j < 4; ++j) s -= A[i][j] * sol[j];
        sol[i] = s / A[i][i];
    }
    return true;
}

static bool solve_cyclic_penta(int n,
                               const std::vector<double>& a,
                               const std::vector<double>& b,
                               const std::vector<double>& c,
                               const std::vector<double>& d,
                               const std::vector<double>& e,
                               const std::vector<double>& rhs,
                               std::vector<double>& x) {
    BandedPentaLU lu;
    if (!lu.factor(n, a, b, c, d, e)) return false;
    std::vector<double> y0;
    lu.solve(rhs, y0);
    // Solve B z_r = u_r for r=0..3
    int uidx[4] = {0, 1, n - 2, n - 1};
    std::vector<double> z[4];
    for (int r = 0; r < 4; ++r) {
        std::vector<double> u(n, 0.0);
        u[uidx[r]] = 1.0;
        lu.solve(u, z[r]);
    }
    auto vt = [&](const std::vector<double>& v, double out[4]) {
        out[0] = a[0] * v[n - 2] + b[0] * v[n - 1];
        out[1] = a[1] * v[n - 1];
        out[2] = e[n - 2] * v[0];
        out[3] = d[n - 1] * v[0] + e[n - 1] * v[1];
    };
    double vty[4];
    vt(y0, vty);
    double C[4][4];
    for (int r = 0; r < 4; ++r) {
        double col[4];
        vt(z[r], col);
        for (int i = 0; i < 4; ++i) C[i][r] = ((i == r) ? 1.0 : 0.0) + col[i];
    }
    double w4[4];
    if (!solve_4x4(C, vty, w4)) return false;
    x = y0;
    for (int r = 0; r < 4; ++r)
        for (int i = 0; i < n; ++i) x[i] -= w4[r] * z[r][i];
    return true;
}

// ---------------- Model Parameters ----------------
struct Params {
    std::string model = "starobinsky_1f";
    int N = 256;
    double L = 10.0;       // coordinate box size (in M_Pl^-1 or units of h0^-1 if specified)
    bool L_in_h0_inv = true;
    double cfl = 0.4;
    double ko_sigma = 0.05; // 6th-order KO dissipation coefficient (0 = off)
    double t_max = 100.0;
    double target_Ne = 60.0;
    double dt_max = 0.02;
    int max_steps = 500000;
    int fd_order = 4;      // 4th-order centered FD (supports 2 for checking)
    bool rigid_flrw = false; // For EPR 1406.2869 benchmark
    bool stop_at_settled = false;
    double V0 = 1e-4;      // potential height (M_Pl^4 when physical scale given)
    double gamma = GAMMA_STARO;
    double m_chi_ratio = 0.1; // m_chi / H_inf for model (i)
    double lambda_g = 0.0;    // g^2 / V0 for model (ii)
    double M_hyb = 0.5;       // waterfall vev M for hybrid_plat
    double c_phi = 0.5;       // plateau weight in hybrid_plat
    double phi_crit = 1.5;    // waterfall critical point for hybrid_plat
    double mu_epr = 500.0;    // EPR 1406.2869 parameters
    double nu_epr = 0.015;
    double M_epr = 0.03;
    double m_quad = 0.1;      // quadratic mass for quad_1f

    // Initial data mode:
    // "raw" = specify h0 (or compute from integral), phi0, A_phi, m_phi, d_phi, Q0_phi, f0_phi, ...
    // "omega" = specify Omega_grad_phi, Omega_kin_phi, Omega_grad_chi, Omega_kin_chi (matched to V0)
    // "ratio" = specify r_grad_phi = <rho_grad,phi>/V_ref, r_kin_phi, r_grad_chi, r_kin_chi
    std::string ic_mode = "omega";
    double phi0 = 6.0;
    double chi0 = 0.0;
    double Q0_phi = 0.0; // homogeneous velocity (negative = rolling down plateau)
    double Q0_chi = 0.0;
    double d_phi = 0.0, d_chi = 0.0;
    double d0_phi = 0.0, d0_chi = 0.0;
    int m_phi = 1, m_chi = 1;
    int m0_phi = 1, m0_chi = 1;
    double k_over_h0 = 1.0; // if >0 in omega/ratio mode, sets L = 2*pi*m_phi / (k_over_h0 * h0)
    // For "omega" mode: fractions of initial 3 h0^2
    double Om_gp = 0.0, Om_kp = 0.0, Om_gc = 0.0, Om_kc = 0.0;
    // For "ratio" mode: ratios to V_ref = V(phi0, chi0)
    double r_gp = 0.0, r_kp = 0.0, r_gc = 0.0, r_kc = 0.0;
    // Sign of homogeneous Q0_phi / Q0_chi relative to kin energy in omega/ratio mode
    double s_kin_phi = -1.0; // -1 = rolling down plateau (toward phi=0)
    double s_kin_chi = 1.0;
    double f_osc_phi = 0.0;  // fraction of kinetic energy in oscillatory mode (0=uniform, 1=pure cos)
    double f_osc_chi = 0.0;
    // For "raw" mode (exact reproduction of Shterenberg et al. 2608.24997):
    double f1 = 0.0, f0 = 0.0, fc1 = 0.0, fc0 = 0.0;
    double a1 = 0.0, a2 = 0.0, b1 = 0.0, b2 = 0.0, c3 = 0.0, kappa = 0.0;
    int mz = 1;
    double alpha_x = 0.0;
    double V0_over_h02 = -1.0; // if > 0 in raw mode, sets V0 = V0_over_h02 * h0^2 with h0=1
    double B_V0_scale = -1.0;  // optional physical V0/M_Pl^4 used only to compute B_multi

    // Output
    std::string trace_file = "";
    int trace_every = 20;
    std::string final_profile_file = "";
    bool quiet = false;
    bool compute_weyl = true;
    double weyl_tol = 1e-10;
    // For EPR benchmark raw velocity (dt phi, dt chi)
    double epr_vphi0 = 0.0, epr_vchi0 = 0.0;
    double epr_A_phi = 0.0, epr_A_chi = 0.0;
    double epr_f = 1.0; // f = a0 H0 / k
    double epr_phase_diff = 0.0;
    // Optional second harmonic perturbation
    double A2_phi = 0.0, d2_phi = 0.0;
    int m2_phi = 2;
    double A2_chi = 0.0, d2_chi = 0.0;
    int m2_chi = 2;
    bool phase_random_zero_mom = false;
    bool enforce_zero_mean_mom = true;
};

static inline void eval_potential(const Params& P, double phi, double chi,
                                  double& V, double& Vp, double& Vc,
                                  double& Vpp, double& Vcc) {
    if (P.model == "starobinsky_1f") {
        double em = std::exp(-P.gamma * phi);
        double u = 1.0 - em;
        V = P.V0 * u * u;
        Vp = 2.0 * P.V0 * P.gamma * u * em;
        Vc = 0.0;
        Vpp = 2.0 * P.V0 * P.gamma * P.gamma * em * (2.0 * em - 1.0);
        Vcc = 0.0;
    } else if (P.model == "quad_1f") {
        double m2 = P.m_quad * P.m_quad;
        V = 0.5 * m2 * phi * phi;
        Vp = m2 * phi;
        Vc = 0.0;
        Vpp = m2;
        Vcc = 0.0;
    } else if (P.model == "starobinsky_light") {
        double em = std::exp(-P.gamma * phi);
        double u = 1.0 - em;
        double mc2 = (P.m_chi_ratio * P.m_chi_ratio) * (P.V0 / 3.0);
        V = P.V0 * u * u + 0.5 * mc2 * chi * chi;
        Vp = 2.0 * P.V0 * P.gamma * u * em;
        Vc = mc2 * chi;
        Vpp = 2.0 * P.V0 * P.gamma * P.gamma * em * (2.0 * em - 1.0);
        Vcc = mc2;
    } else if (P.model == "starobinsky_coupled") {
        double em = std::exp(-P.gamma * phi);
        double u = 1.0 - em;
        double g2 = P.lambda_g * P.V0;
        V = P.V0 * u * u + 0.5 * g2 * phi * phi * chi * chi;
        Vp = 2.0 * P.V0 * P.gamma * u * em + g2 * phi * chi * chi;
        Vc = g2 * phi * phi * chi;
        Vpp = 2.0 * P.V0 * P.gamma * P.gamma * em * (2.0 * em - 1.0) + g2 * chi * chi;
        Vcc = g2 * phi * phi;
    } else if (P.model == "hybrid_plat") {
        double em = std::exp(-P.gamma * phi);
        double u = 1.0 - em;
        double M2 = P.M_hyb * P.M_hyb;
        double nu4 = (P.phi_crit * P.M_hyb) * (P.phi_crit * P.M_hyb) / 2.0; // phi_c = sqrt(2) nu^2 / M
        double w = 1.0 - (chi * chi) / M2;
        V = P.V0 * (w * w + P.c_phi * u * u + (phi * phi * chi * chi) / nu4);
        Vp = P.V0 * (2.0 * P.c_phi * P.gamma * u * em + 2.0 * phi * chi * chi / nu4);
        Vc = P.V0 * (-4.0 * w * chi / M2 + 2.0 * phi * phi * chi / nu4);
        Vpp = P.V0 * (2.0 * P.c_phi * P.gamma * P.gamma * em * (2.0 * em - 1.0) + 2.0 * chi * chi / nu4);
        Vcc = P.V0 * (-4.0 / M2 + 12.0 * chi * chi / (M2 * M2) + 2.0 * phi * phi / nu4);
    } else if (P.model == "hybrid_plat_ctrl") {
        double em = std::exp(-P.gamma * phi);
        double u = 1.0 - em;
        V = P.V0 * (1.0 + P.c_phi * u * u);
        Vp = P.V0 * (2.0 * P.c_phi * P.gamma * u * em);
        Vc = 0.0;
        Vpp = P.V0 * (2.0 * P.c_phi * P.gamma * P.gamma * em * (2.0 * em - 1.0));
        Vcc = 0.0;
    } else if (P.model == "hybrid_epr") {
        double M2 = P.M_epr * P.M_epr;
        double mu2 = P.mu_epr * P.mu_epr;
        double nu4 = P.nu_epr * P.nu_epr * P.nu_epr * P.nu_epr;
        double w = 1.0 - (chi * chi) / M2;
        V = P.V0 * (w * w + phi * phi / mu2 + (phi * phi * chi * chi) / nu4);
        Vp = P.V0 * (2.0 * phi / mu2 + 2.0 * phi * chi * chi / nu4);
        Vc = P.V0 * (-4.0 * w * chi / M2 + 2.0 * phi * phi * chi / nu4);
        Vpp = P.V0 * (2.0 / mu2 + 2.0 * chi * chi / nu4);
        Vcc = P.V0 * (-4.0 / M2 + 12.0 * chi * chi / (M2 * M2) + 2.0 * phi * phi / nu4);
    } else if (P.model == "hybrid_epr_ctrl") {
        double mu2 = P.mu_epr * P.mu_epr;
        V = P.V0 * (1.0 + phi * phi / mu2);
        Vp = P.V0 * (2.0 * phi / mu2);
        Vc = 0.0;
        Vpp = P.V0 * (2.0 / mu2);
        Vcc = 0.0;
    } else {
        std::cerr << "Unknown model: " << P.model << "\n";
        std::exit(2);
    }
}

// ---------------- State Vector (26 fields + h) ----------------
// Indexing:
//  0..2  : bar_E[0..2]
//  3..7  : bar_Sig: (0,0), (0,1), (0,2), (1,1), (1,2)   [(2,2) = -(0,0)-(1,1)]
//  8..13 : bar_n  : (0,0), (0,1), (0,2), (1,1), (1,2), (2,2)
// 14..16 : bar_A[0..2]
// 17     : phi
// 18     : bar_Wp
// 19..21 : bar_Sp[0..2]
// 22     : chi
// 23     : bar_Wc
// 24..26 : bar_Sc[0..2]
// 27     : Ne_loc (accumulated local e-folds int (Nt/Nt_max) dt)
// 28     : Nacc_loc (accumulated accelerated e-folds where local eps_eff < 1)
// 29     : Nsmooth_loc (accumulated accelerated e-folds where local hat_C < 1e-10)
static constexpr int NV = 30;
static constexpr int NEV = 27; // PDE fields evolved by spatial derivatives

struct State {
    int N = 0;
    double h = 1.0; // h = |K|/3 > 0 (expanding)
    std::vector<double> u; // size NV * N
    double& at(int v, int i) { return u[v * N + i]; }
    double at(int v, int i) const { return u[v * N + i]; }
    void init(int n) { N = n; u.assign(NV * n, 0.0); }
};

static inline void unpack_sig(const State& s, int i, double S[3][3]) {
    S[0][0] = s.at(3, i);
    S[0][1] = S[1][0] = s.at(4, i);
    S[0][2] = S[2][0] = s.at(5, i);
    S[1][1] = s.at(6, i);
    S[1][2] = S[2][1] = s.at(7, i);
    S[2][2] = -S[0][0] - S[1][1];
}
static inline void pack_sig(State& s, int i, const double S[3][3]) {
    s.at(3, i) = S[0][0];
    s.at(4, i) = S[0][1];
    s.at(5, i) = S[0][2];
    s.at(6, i) = S[1][1];
    s.at(7, i) = S[1][2];
}
static inline void unpack_n(const State& s, int i, double n[3][3]) {
    n[0][0] = s.at(8, i);
    n[0][1] = n[1][0] = s.at(9, i);
    n[0][2] = n[2][0] = s.at(10, i);
    n[1][1] = s.at(11, i);
    n[1][2] = n[2][1] = s.at(12, i);
    n[2][2] = s.at(13, i);
}
static inline void pack_n(State& s, int i, const double n[3][3]) {
    s.at(8, i) = n[0][0];
    s.at(9, i) = n[0][1];
    s.at(10, i) = n[0][2];
    s.at(11, i) = n[1][1];
    s.at(12, i) = n[1][2];
    s.at(13, i) = n[2][2];
}

// ---------------- Finite Difference Derivatives ----------------
static inline void deriv1_all(int N, double dx, int fd_order, const double* f, double* df) {
    if (fd_order == 2) {
        double inv = 0.5 / dx;
        for (int i = 0; i < N; ++i) {
            int im = (i - 1 + N) & (N - 1);
            int ip = (i + 1) & (N - 1);
            df[i] = (f[ip] - f[im]) * inv;
        }
    } else {
        double inv = 1.0 / (12.0 * dx);
        for (int i = 0; i < N; ++i) {
            int im2 = (i - 2 + N) % N;
            int im1 = (i - 1 + N) % N;
            int ip1 = (i + 1) % N;
            int ip2 = (i + 2) % N;
            df[i] = (f[im2] - 8.0 * f[im1] + 8.0 * f[ip1] - f[ip2]) * inv;
        }
    }
}

static inline void ko6_add(int N, double coeff, const double* f, double* rhs) {
    double c = coeff / 64.0;
    for (int i = 0; i < N; ++i) {
        int im3 = (i - 3 + N) % N;
        int im2 = (i - 2 + N) % N;
        int im1 = (i - 1 + N) % N;
        int ip1 = (i + 1) % N;
        int ip2 = (i + 2) % N;
        int ip3 = (i + 3) % N;
        rhs[i] += c * (f[im3] - 6.0 * f[im2] + 15.0 * f[im1] - 20.0 * f[i]
                       + 15.0 * f[ip1] - 6.0 * f[ip2] + f[ip3]);
    }
}

// ---------------- Lapse Solver ----------------
struct Workspace {
    std::vector<double> d1;    // NEV * N
    std::vector<double> Nt, dNt, d2Nt;
    std::vector<double> a, b, c, d, e, rhs_vec;
    std::vector<double> tmp;
    void resize(int N) {
        d1.resize(NEV * N);
        Nt.resize(N); dNt.resize(N); d2Nt.resize(N);
        a.resize(N); b.resize(N); c.resize(N); d.resize(N); e.resize(N); rhs_vec.resize(N);
        tmp.resize(N);
    }
};

static bool solve_lapse(const Params& P, const State& s, double dx, Workspace& W) {
    const int N = s.N;
    const double h2 = s.h * s.h;
    // Compute d1 for bar_E[0..2]
    for (int v = 0; v < 3; ++v)
        deriv1_all(N, dx, P.fd_order, &s.u[v * N], &W.d1[v * N]);

    for (int i = 0; i < N; ++i) {
        double V, Vp, Vc, Vpp, Vcc;
        eval_potential(P, s.at(17, i), s.at(22, i), V, Vp, Vc, Vpp, Vcc);
        double barV = V / h2;
        double Sig[3][3]; unpack_sig(s, i, Sig);
        double Sig2 = 0.0;
        for (int p = 0; p < 3; ++p)
            for (int q = 0; q < 3; ++q) Sig2 += Sig[p][q] * Sig[p][q];
        double W2 = s.at(18, i) * s.at(18, i) + s.at(23, i) * s.at(23, i);
        double cc = Sig2 + 3.0 + W2 - barV;
        double E2 = 0.0, EdE = 0.0, AE = 0.0;
        for (int p = 0; p < 3; ++p) {
            double Ep = s.at(p, i);
            E2 += Ep * Ep;
            EdE += Ep * W.d1[p * N + i];
            AE += s.at(14 + p, i) * Ep;
        }
        // -(E2 N'' + (EdE - 2 AE) N') + cc N = 3
        double B1 = -(EdE - 2.0 * AE);
        double A2 = -E2;
        if (P.fd_order == 2) {
            double f2 = A2 / (dx * dx);
            double f1 = B1 / (2.0 * dx);
            W.a[i] = 0.0;
            W.b[i] = f2 - f1;
            W.c[i] = -2.0 * f2 + cc;
            W.d[i] = f2 + f1;
            W.e[i] = 0.0;
        } else {
            double f2 = A2 / (12.0 * dx * dx);
            double f1 = B1 / (12.0 * dx);
            W.a[i] = -f2 + f1;
            W.b[i] = 16.0 * f2 - 8.0 * f1;
            W.c[i] = -30.0 * f2 + cc;
            W.d[i] = 16.0 * f2 + 8.0 * f1;
            W.e[i] = -f2 - f1;
        }
        W.rhs_vec[i] = 3.0;
    }
    if (!solve_cyclic_penta(N, W.a, W.b, W.c, W.d, W.e, W.rhs_vec, W.Nt)) return false;
    // Note: N'' = (d/dx) N' or direct 4th-order d2? Using (d/dx)(E_a^1 N') matches continuum exactly!
    deriv1_all(N, dx, P.fd_order, W.Nt.data(), W.dNt.data());
    deriv1_all(N, dx, P.fd_order, W.dNt.data(), W.d2Nt.data());
    for (int i = 0; i < N; ++i) {
        if (!std::isfinite(W.Nt[i])) return false;
    }
    return true;
}

// Compute constraints + Weyl invariants (hat_C, hat_P) on slice
struct Diagnostics {
    double max_H = 0, l2_H = 0;
    double max_M = 0, l2_M = 0;
    double max_N = 0, max_E = 0, max_Sp = 0, max_Sc = 0;
    double Nt_min = 0, Nt_max = 0;
    double c_max = 0;
    double phi_min = 0, phi_max = 0, phi_avg = 0;
    double chi_min = 0, chi_max = 0, chi_avg = 0;
    double Om_kin_p = 0, Om_grad_p = 0, Om_kin_c = 0, Om_grad_c = 0, Om_V = 0, Om_sig = 0, Om_curv = 0;
    double max_C_hat = 0, rms_C_hat = 0;
    double max_P_hat = 0, rms_P_hat = 0;
    double min_B_multi = 1e300, max_B_multi = 0; // using P.B_V0_scale if >0 else P.V0
    double max_Sig2 = 0;
    double Ne_min = 0, Ne_max = 0, Ne_vol = 0;
    double Nacc_min = 0, Nacc_max = 0;
    double Nsmooth_max = 0;
    double w_eff_min = 1e9, w_eff_avg = 0;
    double d_phi_rms = 0, d_phi_avg = 0; // for Initial State Test 3
    double max_freq_pot = 0;
    double frac_phi_above_crit = 0;
    double frac_acc = 0;
    double E_grad_p_phys = 0, E_kin_p_phys = 0, E_grad_c_phys = 0, E_kin_c_phys = 0, E_V_phys = 0;
    double psi_vol_weight = 0;
};

static Diagnostics compute_diagnostics(const Params& P, const State& s, double dx, Workspace& W, bool need_lapse = true) {
    Diagnostics D;
    const int N = s.N;
    const double h = s.h, h2 = h * h;
    if (need_lapse) solve_lapse(P, s, dx, W);
    for (int v = 0; v < NEV; ++v)
        deriv1_all(N, dx, P.fd_order, &s.u[v * N], &W.d1[v * N]);

    D.Nt_min = 1e300; D.Nt_max = -1e300;
    D.phi_min = 1e300; D.phi_max = -1e300;
    D.chi_min = 1e300; D.chi_max = -1e300;
    D.Ne_min = 1e300; D.Ne_max = -1e300;
    D.Nacc_min = 1e300; D.Nacc_max = -1e300;

    // For Weyl E_ab: need 3-Ricci tensor in tetrad frame:
    //   R3_{ab} = n^c_c n_{ab} - 2 n^c_a n_{bc} + eps^{cd}_a D_c n_{bd} - 2 eps^{cd}_a A_c n_{bd} - D_a A_b + ...
    // Let's take STF part matching eq. (53) identically (which IS R3_<ab>!).
    double sum_H2 = 0, sum_M2 = 0, sum_C2 = 0, sum_P2 = 0;
    double sum_C = 0, sum_P = 0;
    double sum_vol = 0, sum_Ne_vol = 0;
    double sum_dotp = 0, sum_dotp2 = 0;
    double sum_w = 0;
    double sum_kp = 0, sum_gp = 0, sum_kc = 0, sum_gc = 0, sum_V = 0, sum_sig = 0, sum_curv = 0;
    double sum_phi = 0, sum_chi = 0;
    double cnt_above_crit = 0, cnt_acc = 0;

    double B_pref = (P.B_V0_scale > 0.0 && P.V0 > 0.0) ? (P.B_V0_scale / P.V0) : 1.0;

    for (int i = 0; i < N; ++i) {
        double Nt = W.Nt[i];
        D.Nt_min = std::min(D.Nt_min, Nt);
        D.Nt_max = std::max(D.Nt_max, Nt);
        double E[3] = {s.at(0, i), s.at(1, i), s.at(2, i)};
        double dE[3] = {W.d1[0 * N + i], W.d1[1 * N + i], W.d1[2 * N + i]};
        double E2 = E[0] * E[0] + E[1] * E[1] + E[2] * E[2];
        double Sig[3][3]; unpack_sig(s, i, Sig);
        double n[3][3]; unpack_n(s, i, n);
        double A[3] = {s.at(14, i), s.at(15, i), s.at(16, i)};
        double phi = s.at(17, i), Wp = s.at(18, i);
        double Sp[3] = {s.at(19, i), s.at(20, i), s.at(21, i)};
        double chi = s.at(22, i), Wc = s.at(23, i);
        double Sc[3] = {s.at(24, i), s.at(25, i), s.at(26, i)};
        double dA[3] = {W.d1[14 * N + i], W.d1[15 * N + i], W.d1[16 * N + i]};
        double dSig[3][3] = {
            {W.d1[3 * N + i], W.d1[4 * N + i], W.d1[5 * N + i]},
            {W.d1[4 * N + i], W.d1[6 * N + i], W.d1[7 * N + i]},
            {W.d1[5 * N + i], W.d1[7 * N + i], -W.d1[3 * N + i] - W.d1[6 * N + i]}
        };
        double dn[3][3] = {
            {W.d1[8 * N + i], W.d1[9 * N + i], W.d1[10 * N + i]},
            {W.d1[9 * N + i], W.d1[11 * N + i], W.d1[12 * N + i]},
            {W.d1[10 * N + i], W.d1[12 * N + i], W.d1[13 * N + i]}
        };

        double V, Vp, Vc, Vpp, Vcc;
        eval_potential(P, phi, chi, V, Vp, Vc, Vpp, Vcc);
        double barV = V / h2;

        // Constraints
        double divA = 0.0;
        for (int a = 0; a < 3; ++a) divA += E[a] * dA[a];
        double Sig2 = 0.0, n2 = 0.0, trn = n[0][0] + n[1][1] + n[2][2], A2 = 0.0;
        double Sp2 = 0.0, Sc2 = 0.0;
        for (int a = 0; a < 3; ++a) {
            A2 += A[a] * A[a];
            Sp2 += Sp[a] * Sp[a];
            Sc2 += Sc[a] * Sc[a];
            for (int b = 0; b < 3; ++b) {
                Sig2 += Sig[a][b] * Sig[a][b];
                n2 += n[a][b] * n[a][b];
            }
        }
        double curv_term = -0.5 * n2 + 0.25 * trn * trn - 3.0 * A2 + 2.0 * divA;
        double CH = 2.0 * divA - (-3.0 + 0.5 * Sig2 + 0.5 * n2 - 0.25 * trn * trn
                                  + 3.0 * A2 + 0.5 * (Wp * Wp + Wc * Wc)
                                  + 0.5 * (Sp2 + Sc2) + barV);
        D.max_H = std::max(D.max_H, std::fabs(CH));
        sum_H2 += CH * CH;
        D.max_Sig2 = std::max(D.max_Sig2, Sig2);

        double mnorm2 = 0.0;
        for (int a = 0; a < 3; ++a) {
            double lhs = 0.0, r1 = 0.0, r2 = 0.0;
            for (int b = 0; b < 3; ++b) {
                lhs += E[b] * dSig[b][a];
                r1 += 3.0 * Sig[b][a] * A[b];
                for (int c = 0; c < 3; ++c)
                    for (int d = 0; d < 3; ++d)
                        if (EPS[a][b][c] != 0.0) r2 += EPS[a][b][c] * n[d][b] * Sig[c][d];
            }
            double cm = lhs - (r1 + r2 + Wp * Sp[a] + Wc * Sc[a]);
            D.max_M = std::max(D.max_M, std::fabs(cm));
            mnorm2 += cm * cm;

            double ln = 0.0, rn1 = 0.0, rn2 = 0.0;
            for (int b = 0; b < 3; ++b) {
                ln += E[b] * dn[b][a];
                rn2 += 2.0 * A[b] * n[b][a];
                for (int c = 0; c < 3; ++c)
                    if (EPS[a][b][c] != 0.0) rn1 -= EPS[a][b][c] * E[b] * dA[c];
            }
            D.max_N = std::max(D.max_N, std::fabs(ln - (rn1 + rn2)));

            double le = 0.0, re1 = 0.0, re2 = 0.0;
            for (int b = 0; b < 3; ++b) {
                for (int c = 0; c < 3; ++c) {
                    if (EPS[a][b][c] != 0.0) {
                        le += EPS[a][b][c] * E[b] * dE[c];
                        re1 += EPS[a][b][c] * A[b] * E[c];
                    }
                }
                re2 += n[b][a] * E[b];
            }
            D.max_E = std::max(D.max_E, std::fabs(le - (re1 + re2)));
            D.max_Sp = std::max(D.max_Sp, std::fabs(E[a] * W.d1[17 * N + i] - Sp[a]));
            D.max_Sc = std::max(D.max_Sc, std::fabs(E[a] * W.d1[22 * N + i] - Sc[a]));
        }
        sum_M2 += mnorm2;

        // Energy fractions (out of 3 h^2, i.e., normalized by 3)
        double vol = std::exp(3.0 * s.at(27, i));
        sum_vol += vol;
        sum_Ne_vol += vol * s.at(27, i);
        sum_kp += (0.5 * Wp * Wp) / 3.0;
        sum_gp += (0.5 * Sp2) / 3.0;
        sum_kc += (0.5 * Wc * Wc) / 3.0;
        sum_gc += (0.5 * Sc2) / 3.0;
        sum_V += barV / 3.0;
        sum_sig += (0.5 * Sig2) / 3.0;
        sum_curv += (-curv_term) / 3.0;

        // Local effective w_eff = p_tot / rho_tot (isotropic avg)
        double rho_loc = 0.5 * (Wp * Wp + Wc * Wc) + 0.5 * (Sp2 + Sc2) + barV;
        double p_loc = 0.5 * (Wp * Wp + Wc * Wc) - (1.0 / 6.0) * (Sp2 + Sc2) - barV;
        double w_loc = (rho_loc > 1e-30) ? (p_loc / rho_loc) : 0.0;
        sum_w += w_loc;
        D.w_eff_min = std::min(D.w_eff_min, w_loc);
        if (Nt > 1.0) cnt_acc += 1.0;

        // Electric & Magnetic Weyl tensors (mean-curvature normalized)
        if (P.compute_weyl) {
            double Ew[3][3], Bw[3][3];
            for (int a = 0; a < 3; ++a) {
                for (int b = 0; b < 3; ++b) {
                    double r3 = trn * n[a][b];
                    double sig2t = 0.0;
                    for (int c = 0; c < 3; ++c) {
                        r3 -= 2.0 * n[c][a] * n[b][c];
                        sig2t += Sig[c][a] * Sig[b][c];
                        for (int d = 0; d < 3; ++d) {
                            if (EPS[c][d][a] != 0.0) {
                                r3 += EPS[c][d][a] * E[c] * dn[b][d];
                                r3 -= 2.0 * EPS[c][d][a] * A[c] * n[b][d];
                            }
                        }
                    }
                    r3 -= E[a] * dA[b];
                    Ew[a][b] = r3 + Sig[a][b] - sig2t - 0.5 * (Sp[a] * Sp[b] + Sc[a] * Sc[b]);
                    // Magnetic Weyl: B_{ab} = eps^{cd}_{(a} D_c Sig_{b)d} - 3 A_{(a} ... -> standard tetrad:
                    // B_{ab} = -eps^{cd}_{(a} D_c Sig_{b)d} - n^c_c ... wait:
                    // Exact Ellis-van Elst / Buchman-Bardeen:
                    //   B_{ab} = -eps^{cd}_{(a} D_c Sig_{b)d} + n^c_c Sig_{ab} - 2 n^c_{(a} Sig_{b)c}
                    //            + eps^{cd}_{(a} A_c Sig_{b)d}  (verify vs 4D Riemann in test!)
                    // Wait: using symmetric-trace-free part of:
                    double bw = 0.0;
                    for (int c = 0; c < 3; ++c) {
                        bw -= 2.0 * n[c][a] * Sig[b][c];
                        for (int d = 0; d < 3; ++d) {
                            if (EPS[c][d][a] != 0.0) {
                                bw -= EPS[c][d][a] * E[c] * dSig[b][d];
                                bw += EPS[c][d][a] * A[c] * Sig[b][d];
                            }
                        }
                    }
                    bw += trn * Sig[a][b];
                    Bw[a][b] = bw;
                }
            }
            // Symmetrize & remove trace
            double trE = 0.0, trB = 0.0;
            double Es[3][3], Bs[3][3];
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b) {
                    Es[a][b] = 0.5 * (Ew[a][b] + Ew[b][a]);
                    Bs[a][b] = 0.5 * (Bw[a][b] + Bw[b][a]);
                }
            for (int a = 0; a < 3; ++a) { trE += Es[a][a]; trB += Bs[a][a]; }
            for (int a = 0; a < 3; ++a) { Es[a][a] -= trE / 3.0; Bs[a][a] -= trB / 3.0; }
            double E2w = 0.0, B2w = 0.0, EBw = 0.0;
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b) {
                    E2w += Es[a][b] * Es[a][b];
                    B2w += Bs[a][b] * Bs[a][b];
                    EBw += Es[a][b] * Bs[a][b];
                }
            double Chat = 8.0 * (E2w - B2w);
            double Phat = 16.0 * EBw;
            D.max_C_hat = std::max(D.max_C_hat, std::fabs(Chat));
            D.max_P_hat = std::max(D.max_P_hat, std::fabs(Phat));
            sum_C += Chat; sum_P += Phat;
            sum_C2 += Chat * Chat; sum_P2 += Phat * Phat;
        }

        // B_multi = (3 / (2 pi^2)) H^4 / dot_phi^2 = (3 / (2 pi^2)) h^2 / bar_Wp^2 (with h^2 = h^2 * B_pref)
        double B_loc = (Wp * Wp > 1e-60) ? (3.0 / (2.0 * PI * PI)) * (h2 * B_pref) / (Wp * Wp) : 1e300;
        D.min_B_multi = std::min(D.min_B_multi, B_loc);
        D.max_B_multi = std::max(D.max_B_multi, B_loc);

        double dotp = h * Wp;
        sum_dotp += dotp;
        sum_dotp2 += dotp * dotp;

        D.phi_min = std::min(D.phi_min, phi);
        D.phi_max = std::max(D.phi_max, phi);
        D.chi_min = std::min(D.chi_min, chi);
        D.chi_max = std::max(D.chi_max, chi);
        sum_phi += phi; sum_chi += chi;
        if (phi > P.phi_crit) cnt_above_crit += 1.0;

        D.Ne_min = std::min(D.Ne_min, s.at(27, i));
        D.Ne_max = std::max(D.Ne_max, s.at(27, i));
        D.Nacc_min = std::min(D.Nacc_min, s.at(28, i));
        D.Nacc_max = std::max(D.Nacc_max, s.at(28, i));
        D.Nsmooth_max = std::max(D.Nsmooth_max, s.at(29, i));

        double fp = std::sqrt(std::max(0.0, std::fabs(Vpp) / h2)) * Nt;
        double fc = std::sqrt(std::max(0.0, std::fabs(Vcc) / h2)) * Nt;
        D.max_freq_pot = std::max(D.max_freq_pot, std::max(fp, fc));
    }

    double invN = 1.0 / N;
    D.l2_H = std::sqrt(sum_H2 * invN);
    D.l2_M = std::sqrt(sum_M2 * invN);
    D.phi_avg = sum_phi * invN;
    D.chi_avg = sum_chi * invN;
    D.Om_kin_p = sum_kp * invN;
    D.Om_grad_p = sum_gp * invN;
    D.Om_kin_c = sum_kc * invN;
    D.Om_grad_c = sum_gc * invN;
    D.Om_V = sum_V * invN;
    D.Om_sig = sum_sig * invN;
    D.Om_curv = sum_curv * invN;
    D.E_kin_p_phys = D.Om_kin_p * 3.0 * h2;
    D.E_grad_p_phys = D.Om_grad_p * 3.0 * h2;
    D.E_kin_c_phys = D.Om_kin_c * 3.0 * h2;
    D.E_grad_c_phys = D.Om_grad_c * 3.0 * h2;
    D.E_V_phys = D.Om_V * 3.0 * h2;
    D.w_eff_avg = sum_w * invN;
    D.frac_phi_above_crit = cnt_above_crit * invN;
    D.frac_acc = cnt_acc * invN;
    D.Ne_vol = sum_Ne_vol / sum_vol;
    double meanC = sum_C * invN, meanP = sum_P * invN;
    D.rms_C_hat = std::sqrt(std::max(0.0, sum_C2 * invN - meanC * meanC));
    D.rms_P_hat = std::sqrt(std::max(0.0, sum_P2 * invN - meanP * meanP));
    double mean_dp = sum_dotp * invN;
    D.d_phi_avg = mean_dp;
    D.d_phi_rms = std::sqrt(std::max(0.0, sum_dotp2 * invN - mean_dp * mean_dp));

    // Max coordinate characteristic speed: (Nt / Nt_max) * |bar_E|
    double inv_ntm = (D.Nt_max > 0.0) ? (1.0 / D.Nt_max) : 1.0;
    D.c_max = 0.0;
    for (int i = 0; i < N; ++i) {
        double E2 = s.at(0, i) * s.at(0, i) + s.at(1, i) * s.at(1, i) + s.at(2, i) * s.at(2, i);
        double cs = (W.Nt[i] * inv_ntm) * std::sqrt(E2);
        D.c_max = std::max(D.c_max, cs);
    }
    return D;
}

// Compute local hat_C at index i (lightweight, for Nsmooth_loc tracking)
static double local_C_hat(const Params& P, const State& s, int i, const Workspace& W) {
    const int N = s.N;
    double E[3] = {s.at(0, i), s.at(1, i), s.at(2, i)};
    double Sig[3][3]; unpack_sig(s, i, Sig);
    double n[3][3]; unpack_n(s, i, n);
    double A[3] = {s.at(14, i), s.at(15, i), s.at(16, i)};
    double Sp[3] = {s.at(19, i), s.at(20, i), s.at(21, i)};
    double Sc[3] = {s.at(24, i), s.at(25, i), s.at(26, i)};
    double dA[3] = {W.d1[14 * N + i], W.d1[15 * N + i], W.d1[16 * N + i]};
    double dSig[3][3] = {
        {W.d1[3 * N + i], W.d1[4 * N + i], W.d1[5 * N + i]},
        {W.d1[4 * N + i], W.d1[6 * N + i], W.d1[7 * N + i]},
        {W.d1[5 * N + i], W.d1[7 * N + i], -W.d1[3 * N + i] - W.d1[6 * N + i]}
    };
    double dn[3][3] = {
        {W.d1[8 * N + i], W.d1[9 * N + i], W.d1[10 * N + i]},
        {W.d1[9 * N + i], W.d1[11 * N + i], W.d1[12 * N + i]},
        {W.d1[10 * N + i], W.d1[12 * N + i], W.d1[13 * N + i]}
    };
    double trn = n[0][0] + n[1][1] + n[2][2];
    double Ew[3][3], Bw[3][3];
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            double r3 = trn * n[a][b];
            double sig2t = 0.0, bw = trn * Sig[a][b];
            for (int c = 0; c < 3; ++c) {
                r3 -= 2.0 * n[c][a] * n[b][c];
                sig2t += Sig[c][a] * Sig[b][c];
                bw -= 2.0 * n[c][a] * Sig[b][c];
                for (int d = 0; d < 3; ++d) {
                    if (EPS[c][d][a] != 0.0) {
                        r3 += EPS[c][d][a] * (E[c] * dn[b][d] - 2.0 * A[c] * n[b][d]);
                        bw += EPS[c][d][a] * (-E[c] * dSig[b][d] + A[c] * Sig[b][d]);
                    }
                }
            }
            r3 -= E[a] * dA[b];
            Ew[a][b] = r3 + Sig[a][b] - sig2t - 0.5 * (Sp[a] * Sp[b] + Sc[a] * Sc[b]);
            Bw[a][b] = bw;
        }
    }
    double Es[3][3], Bs[3][3], trE = 0.0, trB = 0.0;
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) {
            Es[a][b] = 0.5 * (Ew[a][b] + Ew[b][a]);
            Bs[a][b] = 0.5 * (Bw[a][b] + Bw[b][a]);
        }
    for (int a = 0; a < 3; ++a) { trE += Es[a][a]; trB += Bs[a][a]; }
    for (int a = 0; a < 3; ++a) { Es[a][a] -= trE / 3.0; Bs[a][a] -= trB / 3.0; }
    double E2w = 0.0, B2w = 0.0;
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) {
            E2w += Es[a][b] * Es[a][b];
            B2w += Bs[a][b] * Bs[a][b];
        }
    return 8.0 * (E2w - B2w);
}

// ---------------- RHS Evaluation ----------------
static bool eval_rhs(const Params& P, const State& s, double dx, Workspace& W,
                     double& dh, State& ds, double& Nt_max_out, double& c_max_out, double& freq_max_out) {
    const int N = s.N;
    if (!solve_lapse(P, s, dx, W)) return false;
    double Nt_max = W.Nt[0];
    for (int i = 1; i < N; ++i) Nt_max = std::max(Nt_max, W.Nt[i]);
    if (!(Nt_max > 0.0) || !std::isfinite(Nt_max)) return false;
    double mu = 1.0 / Nt_max;
    Nt_max_out = Nt_max;

    for (int v = 0; v < NEV; ++v)
        deriv1_all(N, dx, P.fd_order, &s.u[v * N], &W.d1[v * N]);

    const double h2 = s.h * s.h;
    dh = -mu * s.h;
    double c_max = 0.0, freq_max = 0.0;

    for (int i = 0; i < N; ++i) {
        double Nt = W.Nt[i];
        double dNt = W.dNt[i];
        double d2Nt = W.d2Nt[i];

        double E[3] = {s.at(0, i), s.at(1, i), s.at(2, i)};
        double dE[3] = {W.d1[0 * N + i], W.d1[1 * N + i], W.d1[2 * N + i]};
        double Sig[3][3]; unpack_sig(s, i, Sig);
        double n[3][3]; unpack_n(s, i, n);
        double A[3] = {s.at(14, i), s.at(15, i), s.at(16, i)};
        double phi = s.at(17, i), Wp = s.at(18, i);
        double Sp[3] = {s.at(19, i), s.at(20, i), s.at(21, i)};
        double chi = s.at(22, i), Wc = s.at(23, i);
        double Sc[3] = {s.at(24, i), s.at(25, i), s.at(26, i)};

        double dA[3] = {W.d1[14 * N + i], W.d1[15 * N + i], W.d1[16 * N + i]};
        double dSig[3][3] = {
            {W.d1[3 * N + i], W.d1[4 * N + i], W.d1[5 * N + i]},
            {W.d1[4 * N + i], W.d1[6 * N + i], W.d1[7 * N + i]},
            {W.d1[5 * N + i], W.d1[7 * N + i], -W.d1[3 * N + i] - W.d1[6 * N + i]}
        };
        double dn[3][3] = {
            {W.d1[8 * N + i], W.d1[9 * N + i], W.d1[10 * N + i]},
            {W.d1[9 * N + i], W.d1[11 * N + i], W.d1[12 * N + i]},
            {W.d1[10 * N + i], W.d1[12 * N + i], W.d1[13 * N + i]}
        };
        double dWp = W.d1[18 * N + i];
        double dWc = W.d1[23 * N + i];
        double dSp[3] = {W.d1[19 * N + i], W.d1[20 * N + i], W.d1[21 * N + i]};
        double dSc[3] = {W.d1[24 * N + i], W.d1[25 * N + i], W.d1[26 * N + i]};

        // Directional derivatives of Nt: DN_a = E_a dNt, DDN_{ab} = E_a (dE_b dNt + E_b d2Nt)
        double DN[3], DDN[3][3];
        for (int a = 0; a < 3; ++a) DN[a] = E[a] * dNt;
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
                DDN[a][b] = E[a] * (dE[b] * dNt + E[b] * d2Nt);

        double V, Vp, Vc, Vpp, Vcc;
        eval_potential(P, phi, chi, V, Vp, Vc, Vpp, Vcc);
        double barVp = Vp / h2;
        double barVc = Vc / h2;
        double trn = n[0][0] + n[1][1] + n[2][2];

        double E2 = E[0] * E[0] + E[1] * E[1] + E[2] * E[2];
        double cs = (Nt * mu) * std::sqrt(E2);
        if (cs > c_max) c_max = cs;
        double fp = std::sqrt(std::fabs(Vpp) / h2) * (Nt * mu);
        double fc = std::sqrt(std::fabs(Vcc) / h2) * (Nt * mu);
        if (fp > freq_max) freq_max = fp;
        if (fc > freq_max) freq_max = fc;

        // Eq (52): E_a^1
        for (int a = 0; a < 3; ++a) {
            double se = 0.0;
            for (int c = 0; c < 3; ++c) se += Sig[a][c] * E[c];
            ds.at(a, i) = mu * (-(Nt - 1.0) * E[a] - Nt * se);
        }

        // Eq (53): Sig_{ab}
        double R[3][3];
        for (int a = 0; a < 3; ++a) {
            for (int b = 0; b < 3; ++b) {
                double t1 = Sp[a] * Sp[b] + Sc[a] * Sc[b] + trn * n[a][b] - E[a] * dA[b];
                double t2 = 0.0, t3 = 0.0, t4 = 0.0;
                for (int c = 0; c < 3; ++c) {
                    t2 -= 2.0 * n[c][a] * n[b][c];
                    for (int d = 0; d < 3; ++d) {
                        if (EPS[c][d][a] != 0.0) {
                            t3 += EPS[c][d][a] * (E[c] * dn[b][d] - 2.0 * A[c] * n[b][d]);
                            t4 += EPS[c][d][a] * n[b][d] * DN[c];
                        }
                    }
                }
                R[a][b] = Nt * (t1 + t2 + t3) + (DDN[a][b] + t4 + A[a] * DN[b]);
            }
        }
        double Rs[3][3], trR = 0.0;
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) Rs[a][b] = 0.5 * (R[a][b] + R[b][a]);
        for (int a = 0; a < 3; ++a) trR += Rs[a][a];
        double dSmat[3][3];
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
                dSmat[a][b] = mu * (-(3.0 * Nt - 1.0) * Sig[a][b] + Rs[a][b] - (a == b ? trR / 3.0 : 0.0));
        pack_sig(ds, i, dSmat);

        // Eq (54): n_{ab}  (CORRECTED SIGN: +eps^{cd}_{(a} Sig_{b)c} D_d Nt, verified to 1e-15!)
        double Nmat[3][3];
        for (int a = 0; a < 3; ++a) {
            for (int b = 0; b < 3; ++b) {
                double t1 = 0.0, t2 = 0.0, t3 = 0.0;
                for (int c = 0; c < 3; ++c) {
                    t1 += 2.0 * n[c][a] * Sig[b][c];
                    for (int d = 0; d < 3; ++d) {
                        if (EPS[c][d][a] != 0.0) {
                            t2 -= EPS[c][d][a] * E[c] * dSig[b][d];
                            t3 += EPS[c][d][a] * Sig[b][c] * DN[d];
                        }
                    }
                }
                Nmat[a][b] = Nt * (t1 + t2) + t3;
            }
        }
        double dnmat[3][3];
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
                dnmat[a][b] = mu * (-(Nt - 1.0) * n[a][b] + 0.5 * (Nmat[a][b] + Nmat[b][a]));
        pack_n(ds, i, dnmat);

        // Eq (55): A_c with momentum constraint Eq. (60) substituted for D_a Sig^a_c
        // (eliminates the constraint-violating elliptic growth mode sigma = c*k/sqrt(3)!):
        //   D_a Sig^a_c = 3 Sig^b_c A_b + eps_c^{bd} n^f_b Sig_{df} + Wp Sp_c + Wc Sc_c
        // Hence -(Sig^b_c A_b - 0.5 D_a Sig^a_c) = +0.5 (Sig^b_c A_b + eps_c^{bd} n^f_b Sig_{df} + Wp Sp_c + Wc Sc_c)
        for (int c = 0; c < 3; ++c) {
            double SA = 0.0, enS = 0.0, SDN = 0.0;
            for (int a = 0; a < 3; ++a) {
                SA += Sig[a][c] * A[a];
                SDN += Sig[a][c] * DN[a];
                for (int b = 0; b < 3; ++b) {
                    if (EPS[c][a][b] != 0.0) {
                        for (int f = 0; f < 3; ++f)
                            enS += EPS[c][a][b] * n[f][a] * Sig[b][f];
                    }
                }
            }
            double mom_rhs = Wp * Sp[c] + Wc * Sc[c];
            ds.at(14 + c, i) = mu * (-(Nt - 1.0) * A[c] + 0.5 * Nt * (SA + enS + mom_rhs) - DN[c] + 0.5 * SDN);
        }

        // Eqs (56)-(58): phi, Wp, Sp, chi, Wc, Sc
        ds.at(17, i) = mu * Nt * Wp;
        ds.at(22, i) = mu * Nt * Wc;
        double divSp = 0.0, ASp = 0.0, SpDN = 0.0;
        double divSc = 0.0, ASc = 0.0, ScDN = 0.0;
        for (int a = 0; a < 3; ++a) {
            divSp += E[a] * dSp[a];
            ASp += A[a] * Sp[a];
            SpDN += Sp[a] * DN[a];
            divSc += E[a] * dSc[a];
            ASc += A[a] * Sc[a];
            ScDN += Sc[a] * DN[a];
        }
        ds.at(18, i) = mu * (-(3.0 * Nt - 1.0) * Wp - Nt * (barVp - divSp + 2.0 * ASp) + SpDN);
        ds.at(23, i) = mu * (-(3.0 * Nt - 1.0) * Wc - Nt * (barVc - divSc + 2.0 * ASc) + ScDN);
        for (int a = 0; a < 3; ++a) {
            double SSp = 0.0, SSc = 0.0;
            for (int b = 0; b < 3; ++b) {
                SSp += Sig[b][a] * Sp[b];
                SSc += Sig[b][a] * Sc[b];
            }
            ds.at(19 + a, i) = mu * (Sp[a] - Nt * (Sp[a] + SSp - E[a] * dWp) + Wp * DN[a]);
            ds.at(24 + a, i) = mu * (Sc[a] - Nt * (Sc[a] + SSc - E[a] * dWc) + Wc * DN[a]);
        }

        // Track local e-folds, accelerated e-folds (Nt > 1), and smoothed accelerated e-folds
        double dNe = mu * Nt;
        ds.at(27, i) = dNe;
        ds.at(28, i) = (Nt > 1.0) ? dNe : 0.0;
        if (P.compute_weyl && Nt > 1.0) {
            double ch = std::fabs(local_C_hat(P, s, i, W));
            ds.at(29, i) = (ch < P.weyl_tol) ? dNe : 0.0;
        } else {
            ds.at(29, i) = 0.0;
        }
    }

    // Optional 6th-order Kreiss-Oliger dissipation (O(dx^5), preserves 4th-order convergence)
    if (P.ko_sigma > 0.0 && c_max > 0.0) {
        double kcoeff = P.ko_sigma * (c_max / dx);
        for (int v = 0; v < NEV; ++v)
            ko6_add(N, kcoeff, &s.u[v * N], &ds.u[v * N]);
    }
    c_max_out = c_max;
    freq_max_out = freq_max;
    return true;
}

// ---------------- York Conformal Initial Data Solver ----------------
static bool solve_york_id(Params& P, State& s, double& L_out, double& psi_min, double& psi_max,
                          double& mom_res, double& ham_res) {
    const int N = P.N;
    s.init(N);
    double h0 = 1.0;
    std::vector<double> phi(N), chi(N), Qp(N), Qc(N);
    std::vector<double> Z[3][3];
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) Z[a][b].assign(N, 0.0);

    if (P.ic_mode == "raw") {
        // Shterenberg et al. (2608.24997) Eqs. (7)-(9) with h0 = 1
        h0 = 1.0;
        if (P.V0_over_h02 > 0.0) P.V0 = P.V0_over_h02 * h0 * h0;
        L_out = P.L; // already in units of h0^-1
        for (int i = 0; i < N; ++i) {
            double x = L_out * i / N;
            phi[i] = P.phi0 + P.f1 * std::cos(2.0 * PI * P.m_phi * x / L_out + P.d_phi)
                     + P.A2_phi * std::cos(2.0 * PI * P.m2_phi * x / L_out + P.d2_phi);
            chi[i] = P.chi0 + P.fc1 * std::cos(2.0 * PI * P.m_chi * x / L_out + P.d_chi)
                     + P.A2_chi * std::cos(2.0 * PI * P.m2_chi * x / L_out + P.d2_chi);
            Qp[i] = P.Q0_phi + P.f0 * std::cos(2.0 * PI * P.m0_phi * x / L_out + P.d0_phi);
            Qc[i] = P.Q0_chi + P.fc0 * std::cos(2.0 * PI * P.m0_chi * x / L_out + P.d0_chi);
            // Note: 2608.24997 eq (9) writes Z = -bar_Z * h0 -> here set physical Z with h0=1
            double c = std::cos(2.0 * PI * P.mz * x / L_out + P.alpha_x);
            Z[0][0][i] = -P.b2;
            Z[0][1][i] = Z[1][0][i] = -P.kappa;
            Z[1][1][i] = -(P.a1 * c + P.b1);
            Z[1][2][i] = Z[2][1][i] = -(P.a2 * c + P.c3);
            Z[2][2][i] = -Z[0][0][i] - Z[1][1][i];
        }
    } else if (P.ic_mode == "omega" || P.ic_mode == "ratio") {
        // Compute reference potential average over the cosine profile (psi ~ 1 approx for setting h0, L)
        double r_gp = P.r_gp, r_kp = P.r_kp, r_gc = P.r_gc, r_kc = P.r_kc;
        double V_here, V_ctrl, vp_tmp, vc_tmp, vpp_tmp, vcc_tmp;
        eval_potential(P, P.phi0, P.chi0, V_here, vp_tmp, vc_tmp, vpp_tmp, vcc_tmp);
        eval_potential(P, P.phi0, 0.0, V_ctrl, vp_tmp, vc_tmp, vpp_tmp, vcc_tmp);
        if (V_here <= 0.0) V_here = P.V0;
        if (V_ctrl <= 0.0) V_ctrl = P.V0;
        double V_unit = V_here;
        if (P.ic_mode == "omega") {
            double om_tot = P.Om_gp + P.Om_kp + P.Om_gc + P.Om_kc;
            if (om_tot >= 1.0 - 1e-12) {
                std::cerr << "Error: total Omega >= 1\n";
                return false;
            }
            double om_v = 1.0 - om_tot;
            r_gp = P.Om_gp / om_v;
            r_kp = P.Om_kp / om_v;
            r_gc = P.Om_gc / om_v;
            r_kc = P.Om_kc / om_v;
            V_unit = V_here;
        } else {
            // In "ratio" mode, scale all gradient and kinetic ratios against the common
            // control energy unit V(phi0, 0), while keeping V(phi0, chi0) in rho_tot_est.
            V_unit = V_ctrl;
        }
        double rho_tot_est = V_here + V_unit * (r_gp + r_kp + r_gc + r_kc);
        h0 = std::sqrt(rho_tot_est / 3.0);
        // Set box size L so mode m_phi has physical wavenumber k = k_over_h0 * h0
        double k_phys = P.k_over_h0 * h0;
        L_out = (P.m_phi > 0 ? (2.0 * PI * P.m_phi / k_phys) : (2.0 * PI / k_phys));
        // Gradient density of A cos(k x): <(1/2)(d_x phi)^2> = (1/4) k^2 A^2
        double kp = 2.0 * PI * P.m_phi / L_out;
        double kc = 2.0 * PI * P.m_chi / L_out;
        double Ap = (r_gp > 0.0 && kp > 0.0) ? std::sqrt(4.0 * r_gp * V_unit) / kp : 0.0;
        double Ac = (r_gc > 0.0 && kc > 0.0) ? std::sqrt(4.0 * r_gc * V_unit) / kc : 0.0;
        // Kinetic density of Q0 + Q1 cos(k0 x): <(1/2) Q^2> = (1/2) Q0^2 + (1/4) Q1^2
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
            Z[0][0][i] = -P.b2 * h0;
            Z[0][1][i] = Z[1][0][i] = -P.kappa * h0;
            Z[1][1][i] = -(P.a1 * cz + P.b1) * h0;
            Z[1][2][i] = Z[2][1][i] = -(P.a2 * cz + P.c3) * h0;
            Z[2][2][i] = -Z[0][0][i] - Z[1][1][i];
        }
        // Recompute h0 from actual mean energy (accounts for V(phi) variation along cosine!)
        std::vector<double> dphi_t, dchi_t;
        d1_fft(phi, L_out, dphi_t);
        d1_fft(chi, L_out, dchi_t);
        double mean_rho = 0.0;
        for (int i = 0; i < N; ++i) {
            double V, Vp, Vc, Vpp, Vcc;
            eval_potential(P, phi[i], chi[i], V, Vp, Vc, Vpp, Vcc);
            double Z2 = 0.0;
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b) Z2 += Z[a][b][i] * Z[a][b][i];
            mean_rho += 0.5 * (Z2 + Qp[i] * Qp[i] + Qc[i] * Qc[i] + dphi_t[i] * dphi_t[i] + dchi_t[i] * dchi_t[i]) + V;
        }
        h0 = std::sqrt((mean_rho / N) / 3.0);
    } else if (P.ic_mode == "epr") {
        // Easther-Price-Rasero (1406.2869) Eq. (7): phi_i = bar_phi_i [1 + A sin(2 pi n x / L)]
        double V0_ref, vp, vc, vpp, vcc;
        eval_potential(P, P.phi0, P.chi0, V0_ref, vp, vc, vpp, vcc);
        double H_hom = std::sqrt((0.5 * (P.epr_vphi0 * P.epr_vphi0 + P.epr_vchi0 * P.epr_vchi0) + V0_ref) / 3.0);
        L_out = 2.0 * PI * P.epr_f / H_hom;
        for (int i = 0; i < N; ++i) {
            double x = L_out * i / N;
            phi[i] = P.phi0 * (1.0 + P.epr_A_phi * std::sin(2.0 * PI * P.m_phi * x / L_out + P.d_phi));
            chi[i] = P.chi0 * (1.0 + P.epr_A_chi * std::sin(2.0 * PI * P.m_chi * x / L_out + P.d_chi + P.epr_phase_diff));
            Qp[i] = P.epr_vphi0;
            Qc[i] = P.epr_vchi0;
        }
        std::vector<double> dp, dc;
        d1_fft(phi, L_out, dp);
        d1_fft(chi, L_out, dc);
        double mean_rho = 0.0;
        for (int i = 0; i < N; ++i) {
            double V, t1, t2, t3, t4;
            eval_potential(P, phi[i], chi[i], V, t1, t2, t3, t4);
            mean_rho += 0.5 * (Qp[i] * Qp[i] + Qc[i] * Qc[i] + dp[i] * dp[i] + dc[i] * dc[i]) + V;
        }
        h0 = std::sqrt((mean_rho / N) / 3.0);
    } else {
        std::cerr << "Unknown ic_mode: " << P.ic_mode << "\n";
        return false;
    }

    // Spectral derivatives of phi, chi
    std::vector<double> dphi, dchi;
    d1_fft(phi, L_out, dphi);
    d1_fft(chi, L_out, dchi);

    // Ensure periodic solvability of momentum constraint: mean(Qp*dphi + Qc*dchi) == 0
    double mean_p = 0.0, mean_dp2 = 0.0, mean_dc2 = 0.0;
    for (int i = 0; i < N; ++i) {
        mean_p += Qp[i] * dphi[i] + Qc[i] * dchi[i];
        mean_dp2 += dphi[i] * dphi[i];
        mean_dc2 += dchi[i] * dchi[i];
    }
    mean_p /= N; mean_dp2 /= N; mean_dc2 /= N;
    if (P.enforce_zero_mean_mom && std::fabs(mean_p) > 1e-14) {
        double denom = mean_dp2 + mean_dc2;
        if (denom > 1e-30) {
            for (int i = 0; i < N; ++i) {
                Qp[i] -= mean_p * dphi[i] / denom;
                Qc[i] -= mean_p * dchi[i] / denom;
            }
        }
    }

    // Momentum constraint: d_x A_{11}^L = -(Qp dphi + Qc dchi)
    std::vector<double> rhs_m(N), A11_L;
    for (int i = 0; i < N; ++i) rhs_m[i] = -(Qp[i] * dphi[i] + Qc[i] * dchi[i]);
    inv_d1_fft(rhs_m, L_out, A11_L);
    for (int i = 0; i < N; ++i) {
        Z[0][0][i] += A11_L[i];
        Z[1][1][i] -= 0.5 * A11_L[i];
        Z[2][2][i] -= 0.5 * A11_L[i];
    }
    // Check momentum residual (spectral)
    std::vector<double> dZ00;
    d1_fft(Z[0][0], L_out, dZ00);
    mom_res = 0.0;
    for (int i = 0; i < N; ++i) mom_res = std::max(mom_res, std::fabs(dZ00[i] - rhs_m[i]));

    // Precompute Hamiltonian constraint coefficients
    std::vector<double> Z2Q2(N), dphi2(N), Varr(N);
    for (int i = 0; i < N; ++i) {
        double z2 = 0.0;
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) z2 += Z[a][b][i] * Z[a][b][i];
        Z2Q2[i] = z2 + Qp[i] * Qp[i] + Qc[i] * Qc[i];
        dphi2[i] = dphi[i] * dphi[i] + dchi[i] * dchi[i];
        double V, t1, t2, t3, t4;
        eval_potential(P, phi[i], chi[i], V, t1, t2, t3, t4);
        Varr[i] = V;
    }

    // Solve Hamiltonian constraint with Newton-Raphson + 4th-order cyclic pentadiagonal linear solve
    // (or spectral? 4th-order cyclic pentadiagonal is O(N) and handles N=1024 in <1 ms!).
    //Wait: if we use 4th-order FD for Hamiltonian Jacobian and spectral d2 for residual, it still converges fast,
    // OR use pure 4th-order FD for both residual & Jacobian -> exact discrete H=0 in 4th-order FD!
    // Even better: solve with 4th-order FD so psi is smooth and H is <1e-12 on the evolution grid.
    const double dx = L_out / N;
    std::vector<double> psi(N, 1.0), d2psi(N), F(N), dpsi(N);
    std::vector<double> a(N), b(N), c(N), d(N), e(N);
    ham_res = 1e300;
    // Note: if fixed h0 is slightly off integrability for strong data, adjust h0 in first few steps
    // only? NO — keep h0 fixed unless Newton stalls, then adjust h0 using exact integral!
    for (int it = 0; it < 60; ++it) {
        d2_fft(psi, L_out, d2psi);
        ham_res = 0.0;
        for (int i = 0; i < N; ++i) {
            double p = psi[i];
            double p2 = p * p, p4 = p2 * p2, p5 = p4 * p, pm7 = 1.0 / (p5 * p2);
            double coef = h0 * h0 - Varr[i] / 3.0;
            F[i] = d2psi[i] + 0.125 * pm7 * Z2Q2[i] - 0.75 * p5 * coef + 0.125 * p * dphi2[i];
            ham_res = std::max(ham_res, std::fabs(F[i]));
        }
        if (ham_res < 1e-12) break;
        // Preconditioned Newton: 4th-order FD Jacobian
        double inv12dx2 = 1.0 / (12.0 * dx * dx);
        for (int i = 0; i < N; ++i) {
            double p = psi[i];
            double p2 = p * p, p4 = p2 * p2, pm8 = 1.0 / (p4 * p4);
            double coef = h0 * h0 - Varr[i] / 3.0;
            double diag = -0.875 * pm8 * Z2Q2[i] - 3.75 * p4 * coef + 0.125 * dphi2[i];
            a[i] = -inv12dx2;
            b[i] = 16.0 * inv12dx2;
            c[i] = -30.0 * inv12dx2 + diag;
            d[i] = 16.0 * inv12dx2;
            e[i] = -inv12dx2;
            F[i] = -F[i];
        }
        if (!solve_cyclic_penta(N, a, b, c, d, e, F, dpsi)) return false;
        // Backtracking line search to keep psi > 0
        double step = 1.0;
        double min_next = 1e300;
        while (step > 1e-4) {
            min_next = 1e300;
            for (int i = 0; i < N; ++i) min_next = std::min(min_next, psi[i] + step * dpsi[i]);
            if (min_next > 0.05) break;
            step *= 0.5;
        }
        if (min_next <= 0.05) return false;
        for (int i = 0; i < N; ++i) psi[i] += step * dpsi[i];
    }
    if (ham_res > 1e-8) {
        // Fallback: try re-solving with rescaled h0 to satisfy integrability condition
        double h0_try = h0;
        for (int outer = 0; outer < 10; ++outer) {
            double num = 0.0, den = 0.0;
            for (int i = 0; i < N; ++i) {
                double p = psi[i];
                double p2 = p * p, p4 = p2 * p2, p5 = p4 * p, pm7 = 1.0 / (p5 * p2);
                num += 0.125 * pm7 * Z2Q2[i] + 0.25 * p5 * Varr[i] + 0.125 * p * dphi2[i];
                den += 0.75 * p5;
            }
            if (num <= 0.0 || den <= 0.0) return false;
            h0_try = std::sqrt(num / den);
            for (int it = 0; it < 30; ++it) {
                d2_fft(psi, L_out, d2psi);
                ham_res = 0.0;
                for (int i = 0; i < N; ++i) {
                    double p = psi[i];
                    double p2 = p * p, p4 = p2 * p2, p5 = p4 * p, pm7 = 1.0 / (p5 * p2);
                    double coef = h0_try * h0_try - Varr[i] / 3.0;
                    F[i] = d2psi[i] + 0.125 * pm7 * Z2Q2[i] - 0.75 * p5 * coef + 0.125 * p * dphi2[i];
                    ham_res = std::max(ham_res, std::fabs(F[i]));
                }
                if (ham_res < 1e-12) break;
                double inv12dx2 = 1.0 / (12.0 * dx * dx);
                for (int i = 0; i < N; ++i) {
                    double p = psi[i];
                    double p2 = p * p, p4 = p2 * p2, pm8 = 1.0 / (p4 * p4);
                    double coef = h0_try * h0_try - Varr[i] / 3.0;
                    double diag = -0.875 * pm8 * Z2Q2[i] - 3.75 * p4 * coef + 0.125 * dphi2[i];
                    a[i] = -inv12dx2; b[i] = 16.0 * inv12dx2; c[i] = -30.0 * inv12dx2 + diag;
                    d[i] = 16.0 * inv12dx2; e[i] = -inv12dx2; F[i] = -F[i];
                }
                if (!solve_cyclic_penta(N, a, b, c, d, e, F, dpsi)) return false;
                double step = 1.0;
                while (step > 1e-4) {
                    double mn = 1e300;
                    for (int i = 0; i < N; ++i) mn = std::min(mn, psi[i] + step * dpsi[i]);
                    if (mn > 0.05) break;
                    step *= 0.5;
                }
                for (int i = 0; i < N; ++i) psi[i] += step * dpsi[i];
            }
            h0 = h0_try;
            if (ham_res < 1e-10) break;
        }
    }
    if (ham_res > 1e-7) return false;

    std::vector<double> dpsi_x;
    d1_fft(psi, L_out, dpsi_x);
    psi_min = 1e300; psi_max = -1e300;
    s.h = h0;
    for (int i = 0; i < N; ++i) {
        double p = psi[i];
        psi_min = std::min(psi_min, p);
        psi_max = std::max(psi_max, p);
        double p2 = p * p, p6 = p2 * p2 * p2;
        double E0 = 1.0 / (p2 * h0);
        s.at(0, i) = E0;
        s.at(1, i) = 0.0;
        s.at(2, i) = 0.0;
        double Sig[3][3];
        for (int a_ = 0; a_ < 3; ++a_)
            for (int b_ = 0; b_ < 3; ++b_) Sig[a_][b_] = -Z[a_][b_][i] / (p6 * h0);
        pack_sig(s, i, Sig);
        // n = 0
        s.at(14, i) = -2.0 * E0 * dpsi_x[i] / p;
        s.at(15, i) = 0.0;
        s.at(16, i) = 0.0;
        s.at(17, i) = phi[i];
        s.at(18, i) = Qp[i] / (p6 * h0);
        s.at(19, i) = E0 * dphi[i];
        s.at(20, i) = 0.0;
        s.at(21, i) = 0.0;
        s.at(22, i) = chi[i];
        s.at(23, i) = Qc[i] / (p6 * h0);
        s.at(24, i) = E0 * dchi[i];
        s.at(25, i) = 0.0;
        s.at(26, i) = 0.0;
        s.at(27, i) = 0.0;
        s.at(28, i) = 0.0;
        s.at(29, i) = 0.0;
    }
    return true;
}

// ---------------- Rigid-FLRW Lattice Solver (for EPR 1406.2869 benchmark) ----------------
static int run_rigid_flrw(Params& P) {
    const int N = P.N;
    double V0_ref, vp, vc, vpp, vcc;
    eval_potential(P, P.phi0, P.chi0, V0_ref, vp, vc, vpp, vcc);
    double H_hom = std::sqrt((0.5 * (P.epr_vphi0 * P.epr_vphi0 + P.epr_vchi0 * P.epr_vchi0) + V0_ref) / 3.0);
    double L = (P.ic_mode == "epr") ? (2.0 * PI * P.epr_f / H_hom) : P.L;
    double dx = L / N;

    std::vector<double> phi(N), chi(N), vphi(N), vchi(N);
    for (int i = 0; i < N; ++i) {
        double x = L * i / N;
        if (P.ic_mode == "epr") {
            phi[i] = P.phi0 * (1.0 + P.epr_A_phi * std::sin(2.0 * PI * P.m_phi * x / L + P.d_phi));
            chi[i] = P.chi0 * (1.0 + P.epr_A_chi * std::sin(2.0 * PI * P.m_chi * x / L + P.d_chi + P.epr_phase_diff));
            vphi[i] = P.epr_vphi0;
            vchi[i] = P.epr_vchi0;
        } else {
            phi[i] = P.phi0 + P.f1 * std::cos(2.0 * PI * P.m_phi * x / L + P.d_phi);
            chi[i] = P.chi0 + P.fc1 * std::cos(2.0 * PI * P.m_chi * x / L + P.d_chi);
            vphi[i] = P.Q0_phi;
            vchi[i] = P.Q0_chi;
        }
    }
    double Ne = 0.0, t = 0.0;
    auto compute_H = [&](const std::vector<double>& p, const std::vector<double>& c,
                         const std::vector<double>& vp_, const std::vector<double>& vc_, double a) {
        std::vector<double> dp(N), dc(N);
        deriv1_all(N, dx, 4, p.data(), dp.data());
        deriv1_all(N, dx, 4, c.data(), dc.data());
        double rho = 0.0, inva2 = 1.0 / (a * a);
        for (int i = 0; i < N; ++i) {
            double V, t1, t2, t3, t4;
            eval_potential(P, p[i], c[i], V, t1, t2, t3, t4);
            rho += 0.5 * (vp_[i] * vp_[i] + vc_[i] * vc_[i] + inva2 * (dp[i] * dp[i] + dc[i] * dc[i])) + V;
        }
        return std::sqrt((rho / N) / 3.0);
    };
    auto lap4 = [&](const std::vector<double>& f, std::vector<double>& lap) {
        double inv = 1.0 / (12.0 * dx * dx);
        for (int i = 0; i < N; ++i) {
            int im2 = (i - 2 + N) % N, im1 = (i - 1 + N) % N, ip1 = (i + 1) % N, ip2 = (i + 2) % N;
            lap[i] = (-f[im2] + 16.0 * f[im1] - 30.0 * f[i] + 16.0 * f[ip1] - f[ip2]) * inv;
        }
    };
    // Evolve in N_e = ln a (d/dN_e = H^-1 d/dt)
    std::ofstream tf;
    if (!P.trace_file.empty()) {
        tf.open(P.trace_file);
        tf << "Ne,phi_avg,chi_avg,var_phi,var_chi,H\n";
    }
    double Nacc = 0.0;
    double H0 = compute_H(phi, chi, vphi, vchi, 1.0);
    int step = 0;
    std::vector<double> lapP(N), lapC(N);
    auto rhs = [&](double ne, const std::vector<double>& p, const std::vector<double>& c,
                   const std::vector<double>& vp_, const std::vector<double>& vc_,
                   std::vector<double>& dp, std::vector<double>& dc,
                   std::vector<double>& dvp, std::vector<double>& dvc, double& Hout, double& epsout) {
        double a = std::exp(ne);
        double inva2 = 1.0 / (a * a);
        double H = compute_H(p, c, vp_, vc_, a);
        Hout = H;
        lap4(p, lapP); lap4(c, lapC);
        double psum = 0.0, rsum = 0.0;
        std::vector<double> gx(N), gy(N);
        deriv1_all(N, dx, 4, p.data(), gx.data());
        deriv1_all(N, dx, 4, c.data(), gy.data());
        for (int i = 0; i < N; ++i) {
            double V, Vp, Vc, Vpp, Vcc;
            eval_potential(P, p[i], c[i], V, Vp, Vc, Vpp, Vcc);
            dp[i] = vp_[i] / H;
            dc[i] = vc_[i] / H;
            dvp[i] = -3.0 * vp_[i] + (inva2 * lapP[i] - Vp) / H;
            dvc[i] = -3.0 * vc_[i] + (inva2 * lapC[i] - Vc) / H;
            double kin = 0.5 * (vp_[i] * vp_[i] + vc_[i] * vc_[i]);
            double gr = 0.5 * inva2 * (gx[i] * gx[i] + gy[i] * gy[i]);
            rsum += kin + gr + V;
            psum += kin - gr / 3.0 - V;
        }
        epsout = 1.5 * (1.0 + psum / rsum);
    };
    std::vector<double> k1p(N), k1c(N), k1vp(N), k1vc(N);
    std::vector<double> k2p(N), k2c(N), k2vp(N), k2vc(N);
    std::vector<double> k3p(N), k3c(N), k3vp(N), k3vc(N);
    std::vector<double> k4p(N), k4c(N), k4vp(N), k4vc(N);
    std::vector<double> tp(N), tc(N), tvp(N), tvc(N);
    std::string outcome = "max_steps";
    while (Ne < P.t_max && step < P.max_steps) {
        double Hcur, epscur;
        rhs(Ne, phi, chi, vphi, vchi, k1p, k1c, k1vp, k1vc, Hcur, epscur);
        double c_lat = 1.0 / (std::exp(Ne) * Hcur);
        double fmax = 0.0;
        for (int i = 0; i < N; ++i) {
            double V, Vp, Vc, Vpp, Vcc;
            eval_potential(P, phi[i], chi[i], V, Vp, Vc, Vpp, Vcc);
            fmax = std::max(fmax, std::max(std::sqrt(std::fabs(Vpp)), std::sqrt(std::fabs(Vcc))) / Hcur);
        }
        double dN = std::min({P.dt_max, P.cfl * dx / c_lat, 0.2 / std::max(fmax, 1e-6)});
        if (Ne + dN > P.t_max) dN = P.t_max - Ne;
        for (int i = 0; i < N; ++i) {
            tp[i] = phi[i] + 0.5 * dN * k1p[i];
            tc[i] = chi[i] + 0.5 * dN * k1c[i];
            tvp[i] = vphi[i] + 0.5 * dN * k1vp[i];
            tvc[i] = vchi[i] + 0.5 * dN * k1vc[i];
        }
        double h2, e2;
        rhs(Ne + 0.5 * dN, tp, tc, tvp, tvc, k2p, k2c, k2vp, k2vc, h2, e2);
        for (int i = 0; i < N; ++i) {
            tp[i] = phi[i] + 0.5 * dN * k2p[i];
            tc[i] = chi[i] + 0.5 * dN * k2c[i];
            tvp[i] = vphi[i] + 0.5 * dN * k2vp[i];
            tvc[i] = vchi[i] + 0.5 * dN * k2vc[i];
        }
        double h3, e3;
        rhs(Ne + 0.5 * dN, tp, tc, tvp, tvc, k3p, k3c, k3vp, k3vc, h3, e3);
        for (int i = 0; i < N; ++i) {
            tp[i] = phi[i] + dN * k3p[i];
            tc[i] = chi[i] + dN * k3c[i];
            tvp[i] = vphi[i] + dN * k3vp[i];
            tvc[i] = vchi[i] + dN * k3vc[i];
        }
        double h4, e4;
        rhs(Ne + dN, tp, tc, tvp, tvc, k4p, k4c, k4vp, k4vc, h4, e4);
        for (int i = 0; i < N; ++i) {
            phi[i] += (dN / 6.0) * (k1p[i] + 2 * k2p[i] + 2 * k3p[i] + k4p[i]);
            chi[i] += (dN / 6.0) * (k1c[i] + 2 * k2c[i] + 2 * k3c[i] + k4c[i]);
            vphi[i] += (dN / 6.0) * (k1vp[i] + 2 * k2vp[i] + 2 * k3vp[i] + k4vp[i]);
            vchi[i] += (dN / 6.0) * (k1vc[i] + 2 * k2vc[i] + 2 * k3vc[i] + k4vc[i]);
        }
        Ne += dN;
        if (epscur < 1.0) Nacc += dN;
        if (tf.is_open() && (step % P.trace_every == 0)) {
            double pm = 0, cm = 0, p2 = 0, c2 = 0;
            for (int i = 0; i < N; ++i) { pm += phi[i]; cm += chi[i]; p2 += phi[i] * phi[i]; c2 += chi[i] * chi[i]; }
            pm /= N; cm /= N;
            tf << std::setprecision(10) << Ne << "," << pm << "," << cm << ","
               << (p2 / N - pm * pm) << "," << (c2 / N - cm * cm) << "," << Hcur << "\n";
        }
        ++step;
        if (P.stop_at_settled && P.model == "hybrid_epr" && Nacc > 5.0) {
            double cm = 0, c2 = 0;
            for (int i = 0; i < N; ++i) { cm += chi[i]; c2 += chi[i] * chi[i]; }
            cm /= N;
            if (std::fabs(cm) < 0.05 * P.M_epr && std::sqrt(std::max(0.0, c2 / N - cm * cm)) < 0.05 * P.M_epr) {
                outcome = "settled_valley";
                break;
            }
        }
        if (P.model == "hybrid_epr" && Hcur < 0.1 * std::sqrt(P.V0 / 3.0)) {
            outcome = "waterfall_ended";
            break;
        }
    }
    double pm = 0, cm = 0, p2 = 0, c2 = 0;
    for (int i = 0; i < N; ++i) { pm += phi[i]; cm += chi[i]; p2 += phi[i] * phi[i]; c2 += chi[i] * chi[i]; }
    pm /= N; cm /= N;
    std::cout << std::setprecision(12)
              << "{\"mode\":\"rigid_flrw\",\"model\":\"" << P.model << "\""
              << ",\"N\":" << N << ",\"L\":" << L << ",\"H0\":" << H0
              << ",\"steps\":" << step << ",\"Ne\":" << Ne << ",\"Nacc\":" << Nacc
              << ",\"phi_avg\":" << pm << ",\"chi_avg\":" << cm
              << ",\"var_phi\":" << (p2 / N - pm * pm) << ",\"var_chi\":" << (c2 / N - cm * cm)
              << ",\"outcome\":\"" << outcome << "\"}\n";
    return 0;
}

// ---------------- CLI Parser ----------------
static void parse_args(int argc, char** argv, Params& P) {
    for (int i = 1; i < argc; ++i) {
        std::string k = argv[i];
        auto need = [&](const std::string& name) -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << name << "\n"; std::exit(2); }
            return argv[++i];
        };
        if (k == "--model") P.model = need(k);
        else if (k == "--N") P.N = std::stoi(need(k));
        else if (k == "--L") P.L = std::stod(need(k));
        else if (k == "--cfl") P.cfl = std::stod(need(k));
        else if (k == "--ko_sigma") P.ko_sigma = std::stod(need(k));
        else if (k == "--t_max") P.t_max = std::stod(need(k));
        else if (k == "--target_Ne") P.target_Ne = std::stod(need(k));
        else if (k == "--dt_max") P.dt_max = std::stod(need(k));
        else if (k == "--max_steps") P.max_steps = std::stoi(need(k));
        else if (k == "--fd_order") P.fd_order = std::stoi(need(k));
        else if (k == "--rigid_flrw") P.rigid_flrw = (std::stoi(need(k)) != 0);
        else if (k == "--stop_at_settled") P.stop_at_settled = (std::stoi(need(k)) != 0);
        else if (k == "--V0") P.V0 = std::stod(need(k));
        else if (k == "--V0_over_h02") P.V0_over_h02 = std::stod(need(k));
        else if (k == "--B_V0_scale") P.B_V0_scale = std::stod(need(k));
        else if (k == "--gamma") P.gamma = std::stod(need(k));
        else if (k == "--m_chi_ratio") P.m_chi_ratio = std::stod(need(k));
        else if (k == "--lambda_g") P.lambda_g = std::stod(need(k));
        else if (k == "--M_hyb") P.M_hyb = std::stod(need(k));
        else if (k == "--c_phi") P.c_phi = std::stod(need(k));
        else if (k == "--phi_crit") P.phi_crit = std::stod(need(k));
        else if (k == "--mu_epr") P.mu_epr = std::stod(need(k));
        else if (k == "--nu_epr") P.nu_epr = std::stod(need(k));
        else if (k == "--M_epr") P.M_epr = std::stod(need(k));
        else if (k == "--m_quad") P.m_quad = std::stod(need(k));
        else if (k == "--ic_mode") P.ic_mode = need(k);
        else if (k == "--phi0") P.phi0 = std::stod(need(k));
        else if (k == "--chi0") P.chi0 = std::stod(need(k));
        else if (k == "--Q0_phi") P.Q0_phi = std::stod(need(k));
        else if (k == "--Q0_chi") P.Q0_chi = std::stod(need(k));
        else if (k == "--d_phi") P.d_phi = std::stod(need(k));
        else if (k == "--d_chi") P.d_chi = std::stod(need(k));
        else if (k == "--d0_phi") P.d0_phi = std::stod(need(k));
        else if (k == "--d0_chi") P.d0_chi = std::stod(need(k));
        else if (k == "--m_phi") P.m_phi = std::stoi(need(k));
        else if (k == "--m_chi") P.m_chi = std::stoi(need(k));
        else if (k == "--m0_phi") P.m0_phi = std::stoi(need(k));
        else if (k == "--m0_chi") P.m0_chi = std::stoi(need(k));
        else if (k == "--k_over_h0") P.k_over_h0 = std::stod(need(k));
        else if (k == "--Om_gp") P.Om_gp = std::stod(need(k));
        else if (k == "--Om_kp") P.Om_kp = std::stod(need(k));
        else if (k == "--Om_gc") P.Om_gc = std::stod(need(k));
        else if (k == "--Om_kc") P.Om_kc = std::stod(need(k));
        else if (k == "--r_gp") P.r_gp = std::stod(need(k));
        else if (k == "--r_kp") P.r_kp = std::stod(need(k));
        else if (k == "--r_gc") P.r_gc = std::stod(need(k));
        else if (k == "--r_kc") P.r_kc = std::stod(need(k));
        else if (k == "--s_kin_phi") P.s_kin_phi = std::stod(need(k));
        else if (k == "--s_kin_chi") P.s_kin_chi = std::stod(need(k));
        else if (k == "--f_osc_phi") P.f_osc_phi = std::stod(need(k));
        else if (k == "--f_osc_chi") P.f_osc_chi = std::stod(need(k));
        else if (k == "--f1") P.f1 = std::stod(need(k));
        else if (k == "--f0") P.f0 = std::stod(need(k));
        else if (k == "--fc1") P.fc1 = std::stod(need(k));
        else if (k == "--fc0") P.fc0 = std::stod(need(k));
        else if (k == "--a1") P.a1 = std::stod(need(k));
        else if (k == "--a2") P.a2 = std::stod(need(k));
        else if (k == "--b1") P.b1 = std::stod(need(k));
        else if (k == "--b2") P.b2 = std::stod(need(k));
        else if (k == "--c3") P.c3 = std::stod(need(k));
        else if (k == "--kappa") P.kappa = std::stod(need(k));
        else if (k == "--mz") P.mz = std::stoi(need(k));
        else if (k == "--alpha_x") P.alpha_x = std::stod(need(k));
        else if (k == "--trace_file") P.trace_file = need(k);
        else if (k == "--trace_every") P.trace_every = std::stoi(need(k));
        else if (k == "--final_profile_file") P.final_profile_file = need(k);
        else if (k == "--quiet") P.quiet = (std::stoi(need(k)) != 0);
        else if (k == "--compute_weyl") P.compute_weyl = (std::stoi(need(k)) != 0);
        else if (k == "--weyl_tol") P.weyl_tol = std::stod(need(k));
        else if (k == "--epr_vphi0") P.epr_vphi0 = std::stod(need(k));
        else if (k == "--epr_vchi0") P.epr_vchi0 = std::stod(need(k));
        else if (k == "--epr_A_phi") P.epr_A_phi = std::stod(need(k));
        else if (k == "--epr_A_chi") P.epr_A_chi = std::stod(need(k));
        else if (k == "--epr_f") P.epr_f = std::stod(need(k));
        else if (k == "--epr_phase_diff") P.epr_phase_diff = std::stod(need(k));
        else if (k == "--A2_phi") P.A2_phi = std::stod(need(k));
        else if (k == "--d2_phi") P.d2_phi = std::stod(need(k));
        else if (k == "--m2_phi") P.m2_phi = std::stoi(need(k));
        else if (k == "--A2_chi") P.A2_chi = std::stod(need(k));
        else if (k == "--d2_chi") P.d2_chi = std::stod(need(k));
        else if (k == "--m2_chi") P.m2_chi = std::stoi(need(k));
        else if (k == "--enforce_zero_mean_mom") P.enforce_zero_mean_mom = (std::stoi(need(k)) != 0);
        else { std::cerr << "Unknown arg: " << k << "\n"; std::exit(2); }
    }
}

int main(int argc, char** argv) {
    Params P;
    parse_args(argc, argv, P);
    if ((P.N & (P.N - 1)) != 0 || P.N < 16) {
        std::cerr << "N must be a power of 2 >= 16\n";
        return 2;
    }
    if (P.rigid_flrw) return run_rigid_flrw(P);

    State s, s_tmp, k1, k2, k3, k4;
    double L = P.L, psi_min = 0, psi_max = 0, mom_res = 0, ham_res = 0;
    if (!solve_york_id(P, s, L, psi_min, psi_max, mom_res, ham_res)) {
        std::cout << "{\"status\":\"id_failed\"}\n";
        return 0;
    }
    const double dx = L / P.N;
    Workspace W;
    W.resize(P.N);
    s_tmp.init(P.N); k1.init(P.N); k2.init(P.N); k3.init(P.N); k4.init(P.N);

    Diagnostics D0 = compute_diagnostics(P, s, dx, W, true);
    const double h0 = s.h;

    std::ofstream tf;
    if (!P.trace_file.empty()) {
        tf.open(P.trace_file);
        tf << "t_cmc,h,Ne_min,Ne_max,Ne_vol,Nacc_max,Nsmooth_max,phi_min,phi_max,phi_avg,chi_min,chi_max,chi_avg,"
           << "Om_kp,Om_gp,Om_kc,Om_gc,Om_V,Om_sig,Om_curv,max_H,l2_H,max_M,l2_M,Nt_min,Nt_max,max_C_hat,max_P_hat,min_B_multi,w_eff_avg,frac_acc\n";
    }

    auto log_trace = [&](double t, const Diagnostics& D) {
        if (!tf.is_open()) return;
        tf << std::setprecision(10)
           << t << "," << s.h << "," << D.Ne_min << "," << D.Ne_max << "," << D.Ne_vol << ","
           << D.Nacc_max << "," << D.Nsmooth_max << ","
           << D.phi_min << "," << D.phi_max << "," << D.phi_avg << ","
           << D.chi_min << "," << D.chi_max << "," << D.chi_avg << ","
           << D.Om_kin_p << "," << D.Om_grad_p << "," << D.Om_kin_c << "," << D.Om_grad_c << ","
           << D.Om_V << "," << D.Om_sig << "," << D.Om_curv << ","
           << D.max_H << "," << D.l2_H << "," << D.max_M << "," << D.l2_M << ","
           << D.Nt_min << "," << D.Nt_max << "," << D.max_C_hat << "," << D.max_P_hat << ","
           << D.min_B_multi << "," << D.w_eff_avg << "," << D.frac_acc << "\n";
    };
    log_trace(0.0, D0);

    double t = 0.0;
    int step = 0;
    double max_H_all = D0.max_H, max_M_all = D0.max_M;
    double max_l2H_all = D0.l2_H, max_l2M_all = D0.l2_M;
    double min_Nt_all = D0.Nt_min;
    double B_dur_all = 0.0; // continuous t_cmc duration with min(B_multi) > 1 and frac_acc > 0
    double B_dur_max = 0.0;
    double phi_at_C1e10 = -1e9;
    bool crossed_C1e10 = false;
    bool any_inf_60 = false;
    bool any_smooth_60 = false;
    std::string status = "ok";

    double H_inf = std::sqrt(P.V0 / 3.0);
    double h_stop_floor = (P.model == "starobinsky_1f" || P.model == "starobinsky_light" || P.model == "starobinsky_coupled")
                          ? (0.15 * H_inf)
                          : (P.model == "hybrid_plat" || P.model == "hybrid_plat_ctrl")
                          ? (0.15 * H_inf)
                          : (P.model == "hybrid_epr" || P.model == "hybrid_epr_ctrl")
                          ? (0.15 * H_inf)
                          : 0.0;

    while (t < P.t_max && step < P.max_steps) {
        double dh1, Nt_max, c_max, f_max;
        if (!eval_rhs(P, s, dx, W, dh1, k1, Nt_max, c_max, f_max)) {
            status = "lapse_fail";
            break;
        }
        // Adaptive CFL + potential-frequency + RK4 ODE stability time step
        double dt_cfl = (c_max > 1e-12) ? (P.cfl * dx / c_max) : P.dt_max;
        double dt_pot = (f_max > 1e-12) ? (0.4 / f_max) : P.dt_max;
        double dt = std::min({P.dt_max, dt_cfl, dt_pot});
        if (dt < 1e-9) { status = "dt_underflow"; break; }
        if (t + dt > P.t_max) dt = P.t_max - t;

        // RK4
        double dh2, dh3, dh4, nt2, c2, f2, nt3, c3, f3, nt4, c4, f4;
        const int sz = NV * P.N;
        s_tmp.h = s.h + 0.5 * dt * dh1;
        for (int idx = 0; idx < sz; ++idx) s_tmp.u[idx] = s.u[idx] + 0.5 * dt * k1.u[idx];
        if (!eval_rhs(P, s_tmp, dx, W, dh2, k2, nt2, c2, f2)) { status = "rk2_fail"; break; }

        s_tmp.h = s.h + 0.5 * dt * dh2;
        for (int idx = 0; idx < sz; ++idx) s_tmp.u[idx] = s.u[idx] + 0.5 * dt * k2.u[idx];
        if (!eval_rhs(P, s_tmp, dx, W, dh3, k3, nt3, c3, f3)) { status = "rk3_fail"; break; }

        s_tmp.h = s.h + dt * dh3;
        for (int idx = 0; idx < sz; ++idx) s_tmp.u[idx] = s.u[idx] + dt * k3.u[idx];
        if (!eval_rhs(P, s_tmp, dx, W, dh4, k4, nt4, c4, f4)) { status = "rk4_fail"; break; }

        s.h += (dt / 6.0) * (dh1 + 2.0 * dh2 + 2.0 * dh3 + dh4);
        for (int idx = 0; idx < sz; ++idx)
            s.u[idx] += (dt / 6.0) * (k1.u[idx] + 2.0 * k2.u[idx] + 2.0 * k3.u[idx] + k4.u[idx]);
        t += dt;
        ++step;

        if (!(s.h > 0.0) || !std::isfinite(s.h)) { status = "K_nonpositive"; break; }
        bool bad = false;
        for (int idx = 0; idx < sz; ++idx) {
            if (!std::isfinite(s.u[idx])) { bad = true; break; }
        }
        if (bad) { status = "nan"; break; }

        if ((step % P.trace_every == 0) || (t >= P.t_max - 1e-12)) {
            Diagnostics D = compute_diagnostics(P, s, dx, W, true);
            max_H_all = std::max(max_H_all, D.max_H);
            max_M_all = std::max(max_M_all, D.max_M);
            max_l2H_all = std::max(max_l2H_all, D.l2_H);
            max_l2M_all = std::max(max_l2M_all, D.l2_M);
            min_Nt_all = std::min(min_Nt_all, D.Nt_min);
            if (!crossed_C1e10 && P.compute_weyl && D.max_C_hat < P.weyl_tol) {
                crossed_C1e10 = true;
                phi_at_C1e10 = D.phi_max;
            }
            if (D.frac_acc > 0.0 && D.min_B_multi > 1.0) {
                B_dur_all += dt * P.trace_every;
                B_dur_max = std::max(B_dur_max, B_dur_all);
            } else {
                B_dur_all = 0.0;
            }
            log_trace(t, D);
            if (D.Nacc_max >= P.target_Ne) any_inf_60 = true;
            if (D.Nsmooth_max >= P.target_Ne) any_smooth_60 = true;
            if (D.Nt_min < 1e-5) { status = "lapse_collapse"; break; }
            if (D.max_H > 10.0) { status = "constraint_blowup"; break; }
            if (P.stop_at_settled) {
                if (any_inf_60) { status = "reached_target_Ne"; break; }
                // For starobinsky/hybrid models, if h drops below h_stop_floor or all regions stopped inflating and cannot restart
                if (h_stop_floor > 0.0 && s.h < h_stop_floor && D.frac_acc < 1e-9) {
                    status = "inflation_ended_early";
                    break;
                }
                if ((P.model == "hybrid_plat" || P.model == "hybrid_epr") && D.frac_acc < 1e-9 && D.Om_V < 0.1 && t > 3.0) {
                    // Check if potential energy everywhere is below plateau
                    status = "waterfall_ended_early";
                    break;
                }
            }
        }
    }

    Diagnostics Df = compute_diagnostics(P, s, dx, W, true);
    max_H_all = std::max(max_H_all, Df.max_H);
    max_M_all = std::max(max_M_all, Df.max_M);
    max_l2H_all = std::max(max_l2H_all, Df.l2_H);
    max_l2M_all = std::max(max_l2M_all, Df.l2_M);
    min_Nt_all = std::min(min_Nt_all, Df.Nt_min);
    if (Df.Nacc_max >= P.target_Ne) any_inf_60 = true;
    if (Df.Nsmooth_max >= P.target_Ne) any_smooth_60 = true;

    if (!P.final_profile_file.empty()) {
        std::ofstream pf(P.final_profile_file);
        pf << "x,phi,chi,Wp,Wc,Ne_loc,Nacc_loc,Nsmooth_loc,Nt\n";
        for (int i = 0; i < P.N; ++i) {
            pf << std::setprecision(10) << (L * i / P.N) << ","
               << s.at(17, i) << "," << s.at(22, i) << ","
               << s.at(18, i) << "," << s.at(23, i) << ","
               << s.at(27, i) << "," << s.at(28, i) << "," << s.at(29, i) << ","
               << W.Nt[i] << "\n";
        }
    }

    std::cout << std::setprecision(12)
              << "{\"status\":\"" << status << "\""
              << ",\"model\":\"" << P.model << "\""
              << ",\"N\":" << P.N
              << ",\"L\":" << L
              << ",\"h0\":" << h0
              << ",\"h_final\":" << s.h
              << ",\"t_final\":" << t
              << ",\"steps\":" << step
              << ",\"psi_min\":" << psi_min << ",\"psi_max\":" << psi_max
              << ",\"id_mom_res\":" << mom_res << ",\"id_ham_res\":" << ham_res
              << ",\"Om_kp0\":" << D0.Om_kin_p << ",\"Om_gp0\":" << D0.Om_grad_p
              << ",\"Om_kc0\":" << D0.Om_kin_c << ",\"Om_gc0\":" << D0.Om_grad_c
              << ",\"Om_V0\":" << D0.Om_V << ",\"Om_sig0\":" << D0.Om_sig << ",\"Om_curv0\":" << D0.Om_curv
              << ",\"E_kp0\":" << D0.E_kin_p_phys << ",\"E_gp0\":" << D0.E_grad_p_phys
              << ",\"E_kc0\":" << D0.E_kin_c_phys << ",\"E_gc0\":" << D0.E_grad_c_phys
              << ",\"E_V0\":" << D0.E_V_phys
              << ",\"C_hat0_max\":" << D0.max_C_hat << ",\"C_hat0_rms\":" << D0.rms_C_hat
              << ",\"P_hat0_max\":" << D0.max_P_hat << ",\"P_hat0_rms\":" << D0.rms_P_hat
              << ",\"dphi_rms_over_avg0\":" << (std::fabs(D0.d_phi_avg) > 1e-30 ? D0.d_phi_rms / std::fabs(D0.d_phi_avg) : 1e99)
              << ",\"Ne_min\":" << Df.Ne_min << ",\"Ne_max\":" << Df.Ne_max << ",\"Ne_vol\":" << Df.Ne_vol
              << ",\"Nacc_min\":" << Df.Nacc_min << ",\"Nacc_max\":" << Df.Nacc_max
              << ",\"Nsmooth_max\":" << Df.Nsmooth_max
              << ",\"any_inf_60\":" << (any_inf_60 ? 1 : 0)
              << ",\"any_smooth_60\":" << (any_smooth_60 ? 1 : 0)
              << ",\"phi_avg_f\":" << Df.phi_avg << ",\"phi_min_f\":" << Df.phi_min << ",\"phi_max_f\":" << Df.phi_max
              << ",\"chi_avg_f\":" << Df.chi_avg << ",\"chi_min_f\":" << Df.chi_min << ",\"chi_max_f\":" << Df.chi_max
              << ",\"phi_at_C1e10\":" << phi_at_C1e10
              << ",\"B_multi_min_f\":" << Df.min_B_multi << ",\"B_multi_dur\":" << B_dur_max
              << ",\"max_H\":" << Df.max_H << ",\"l2_H\":" << Df.l2_H
              << ",\"max_M\":" << Df.max_M << ",\"l2_M\":" << Df.l2_M
              << ",\"max_H_all\":" << max_H_all << ",\"max_l2H_all\":" << max_l2H_all
              << ",\"max_M_all\":" << max_M_all << ",\"max_l2M_all\":" << max_l2M_all
              << ",\"max_N_f\":" << Df.max_N << ",\"max_E_f\":" << Df.max_E
              << ",\"max_Sp_f\":" << Df.max_Sp << ",\"max_Sc_f\":" << Df.max_Sc
              << ",\"min_Nt_all\":" << min_Nt_all << ",\"max_Sig2_f\":" << Df.max_Sig2
              << ",\"C_hat_f_max\":" << Df.max_C_hat << ",\"P_hat_f_max\":" << Df.max_P_hat
              << ",\"frac_acc_f\":" << Df.frac_acc
              << "}\n";
    return 0;
}
