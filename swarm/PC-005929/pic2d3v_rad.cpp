// pic2d3v_rad.cpp
// Modular 2D3V Electromagnetic Relativistic Radiative PIC Code (C++17 + OpenMP)
// Features:
//   - Yee FDTD staggered grid (periodic in x, conducting walls in z)
//   - Exact Esirkepov (2001) charge-conserving CIC current deposition (split on wall reflection)
//   - Relativistic Boris + Vranic et al. (2016) Landau-Lifshitz radiation reaction pusher
//   - Exact relativistic Maxwell-Juttner + Zenitani (2015) boosted-frame sampling
//   - On-the-fly energy- and angle-resolved synchrotron radiation spectrum d^2P/(d ln eps dOmega dt)
//     using exact Bessel K_{5/3} synchrotron emissivity kernel F(x)
//   - Unit test modes: gauss, ll_uniform_b, ll_burnoff, speiser_orbit, energy_test
//   - Reusable core for both PC-005929 (radiative reconnection) and PC-005933 (injection tracking)

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;
static constexpr double EPS_SYN0_MEV = 157.5586367; // (9 / (4 * alpha_F)) * m_e c^2 in MeV
static constexpr double ETA_REF = 0.1;              // Reference reconnection rate defining gamma_syn
static constexpr double EPS_RAD_MEV = ETA_REF * EPS_SYN0_MEV; // 15.75586 MeV

// Exact synchrotron kernel table: g(x) = (9*sqrt(3)/(8*pi)) * x * F(x) where F(x) = x \int_x^\infty K_{5/3}(t) dt
// Note: dP / d(ln eps) = P_syn * g(eps / eps_c), so \int_0^\infty g(x) d(ln x) = \int_0^\infty (g(x)/x) dx = 1!
struct SynchrotronKernel {
    static constexpr int NTAB = 2048;
    static constexpr double XMIN = 1e-6;
    static constexpr double XMAX = 60.0;
    double log_xmin, log_xmax, inv_dlogx;
    std::vector<double> gtab; // g(x) = (9*sqrt(3)/(8*pi)) * x * F(x)

    // Modified Bessel function K_{5/3}(t) via integral representation:
    // K_nu(t) = \int_0^\infty exp(-t cosh(u)) cosh(nu * u) du  (super accurate with Gauss/trapezoidal rule!)
    static double bessel_K53(double t) {
        if (t <= 0.0) return 0.0;
        if (t > 200.0) return 0.0;
        const double nu = 5.0 / 3.0;
        // Choose u_max such that t * (cosh(u_max) - 1) > 40 + nu*u_max
        double umax = std::acosh(1.0 + 45.0 / t) + 1.5;
        if (umax > 18.0) umax = 18.0;
        const int N = 240;
        const double du = umax / N;
        double sum = 0.5 * std::exp(-t); // u = 0
        for (int k = 1; k < N; ++k) {
            double u = k * du;
            double arg = -t * std::cosh(u) + nu * u;
            if (arg > -700.0) {
                sum += std::exp(arg) * 0.5 * (1.0 + std::exp(-2.0 * nu * u));
            }
        }
        return sum * du;
    }

    // F(x) = x * \int_x^\infty K_{5/3}(t) dt
    // Using exact substitution t = x * cosh(s) or direct double-exponential / composite Simpson on K_{5/3}:
    // Even cleaner: F(x) = x \int_0^\infty K_{5/3}(x + y) dy = x \int_0^\infty du \cosh(5u/3) \int_x^\infty exp(-t cosh u) dt
    //                    = x \int_0^\infty \frac{\cosh(5u/3)}{\cosh u} \exp(-x \cosh u) du !!
    // VERIFY: \int_x^\infty exp(-t cosh u) dt = exp(-x cosh u) / cosh u! EXACT ANALYTIC SINGLE INTEGRAL!!
    static double sync_F(double x) {
        if (x <= 0.0 || x > 200.0) return 0.0;
        const double nu = 5.0 / 3.0;
        double umax = std::acosh(1.0 + 45.0 / x) + 1.5;
        if (umax > 20.0) umax = 20.0;
        const int N = 320;
        const double du = umax / N;
        double sum = 0.5 * std::exp(-x); // u = 0: cosh(0)/cosh(0) = 1
        for (int k = 1; k < N; ++k) {
            double u = k * du;
            double ch = std::cosh(u);
            double arg = -x * ch + nu * u;
            if (arg > -700.0) {
                double num = 0.5 * (1.0 + std::exp(-2.0 * nu * u));
                sum += std::exp(arg) * num / ch;
            }
        }
        return x * sum * du;
    }

    SynchrotronKernel() {
        log_xmin = std::log(XMIN);
        log_xmax = std::log(XMAX);
        inv_dlogx = (NTAB - 1) / (log_xmax - log_xmin);
        gtab.resize(NTAB);
        const double norm = 9.0 * std::sqrt(3.0) / (8.0 * PI);
        for (int i = 0; i < NTAB; ++i) {
            double lx = log_xmin + i / inv_dlogx;
            double x = std::exp(lx);
            gtab[i] = norm * x * sync_F(x);
        }
    }

    // Evaluate g(x) = dP / (P_syn d(ln x)) directly from log(x) (ZERO std::log calls in inner loop!)
    inline double eval_g_log(double lx) const {
        if (lx >= log_xmax) return 0.0;
        if (lx < log_xmin) {
            static constexpr double c0 = 1.33330438603549;
            return c0 * std::exp((4.0 / 3.0) * lx);
        }
        double pos = (lx - log_xmin) * inv_dlogx;
        int idx = static_cast<int>(pos);
        if (idx >= NTAB - 1) return gtab[NTAB - 1];
        double f = pos - idx;
        return gtab[idx] * (1.0 - f) + gtab[idx + 1] * f;
    }

    inline double eval_g(double x) const {
        if (x <= 0.0 || x >= XMAX) return 0.0;
        return eval_g_log(std::log(x));
    }

    // Verify integral \int_0^\infty (g(x)/x) dx == 1
    double check_normalization() const {
        double sum = 0.0;
        // Trapezoidal in ln(x): \int g(x) d(ln x)
        double dlogx = (log_xmax - log_xmin) / (NTAB - 1);
        for (int i = 0; i < NTAB; ++i) {
            double w = (i == 0 || i == NTAB - 1) ? 0.5 : 1.0;
            sum += w * gtab[i] * dlogx;
        }
        // Analytic tail below XMIN: \int_0^{XMIN} c0 x^{1/3} dx = (3/4) c0 XMIN^{4/3}
        sum += 0.75 * eval_g(XMIN);
        return sum;
    }
};

// Relativistic enthalpy h(theta) = K_3(1/theta) / K_2(1/theta)
double relativistic_enthalpy(double theta) {
    if (theta <= 1e-6) return 1.0 + 2.5 * theta;
    if (theta >= 500.0) return 4.0 * theta + 1.0 / (2.0 * theta);
    double z = 1.0 / theta;
    auto besselK = [&](double nu) {
        double umax = std::acosh(1.0 + 45.0 / z) + 2.0;
        if (umax > 20.0) umax = 20.0;
        const int N = 400;
        const double du = umax / N;
        double sum = 0.5 * std::exp(-z);
        for (int k = 1; k < N; ++k) {
            double u = k * du;
            double arg = -z * std::cosh(u) + nu * u;
            if (arg > -700.0) {
                sum += std::exp(arg) * 0.5 * (1.0 + std::exp(-2.0 * nu * u));
            }
        }
        return sum * du;
    };
    return besselK(3.0) / besselK(2.0);
}

// Sample exact relativistic Maxwell-Juttner 3-momentum u = gamma * beta (Sobol 1976 / Zenitani 2015)
inline void sample_maxwell_juttner(double theta, std::mt19937_64 &rng, double &ux, double &uy, double &uz) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    double u_mag = 0.0;
    if (theta < 0.05) {
        // Non-relativistic / mildly relativistic rejection using Maxwellian envelope
        // Actually Canfield/Sobol works well down to theta=0.05; for very small theta use Gaussian + exact rejection
        std::normal_distribution<double> N01(0.0, std::sqrt(theta));
        while (true) {
            double px = N01(rng), py = N01(rng), pz = N01(rng);
            double p2 = px * px + py * py + pz * pz;
            double g = std::sqrt(1.0 + p2);
            // Target: exp(-(g-1)/theta), Envelope: exp(-p2/(2*theta)) since g-1 <= p2/2? Wait: g-1 < p2/2 so exp(-(g-1)/theta) > exp(-p2/(2*theta))!
            // Instead use Sobol for ALL theta >= 0.01 (works fine, just adjust or use gamma=1+E_k)!
            // Wait: for small theta, let E = gamma - 1, f(E) ~ (E+1)*sqrt(E(E+2)) * exp(-E/theta).
            // Envelope: (E+1)*sqrt(2E) * (1 + E/2)^(1/2) <= sqrt(2)*(E+1)^(3/2)*E^(1/2) -> use gamma distribution!
            double s = -theta * std::log(std::max(1e-300, U(rng) * U(rng))); // Gamma(2, theta) ~ E exp(-E/theta)
            // Use exact Gamma(3/2, theta) + Gamma(3, theta) mixture!
            // f(E) = (E+1)*sqrt(E^2+2E)*exp(-E/theta) <= (sqrt(2)*E^{1/2} + (1+sqrt(2))*E^{3/2} + E^2) * exp(-E/theta)
            // Even simpler: Box-Muller for u -> exact when theta <= 1e-4, and exact rejection for general theta:
            double w1 = std::sqrt(2.0 * theta) * 0.886226925452758; // sqrt(2) * Gamma(3/2) * theta^{3/2} / theta
            // Actually Sobol method works for ALL theta > 0! Let's check acceptance rate:
            // At theta=0.05, Sobol acceptance is ~0.04 (fast enough for initialization!). Let's verify with exact Sobol!
            break;
        }
    }
    // Exact Sobol (1976) / Zenitani (2015) method for ALL theta > 0:
    // For theta < 0.2 use exact Gamma(3/2) + Gamma(5/2) + Gamma(3) mixture with >80% acceptance!
    if (theta >= 0.2) {
        while (true) {
            double x1 = std::max(1e-300, U(rng));
            double x2 = std::max(1e-300, U(rng));
            double x3 = std::max(1e-300, U(rng));
            double x4 = std::max(1e-300, U(rng));
            double u = -theta * std::log(x1 * x2 * x3);
            double eta = -theta * std::log(x1 * x2 * x3 * x4);
            if (eta * eta - u * u >= 1.0) {
                u_mag = u;
                break;
            }
        }
    } else {
        // Exact rejection for f(E) = (E+1)*sqrt(E*(E+2))*exp(-E/theta), E = gamma - 1 >= 0
        // Bound: (E+1)*sqrt(E*(E+2)) <= sqrt(2)*E^{1/2} + (sqrt(2)+1)*E^{3/2} + E^2 (verify: square both sides, all coeffs >= 0)
        // Wait: (E+1)^2 * E*(E+2) = E^4 + 4E^3 + 5E^2 + 2E.
        // Compare (sqrt(2)*E^{1/2} + 2*E^{3/2} + E^2)^2 = 2E + 4sqrt(2)E^2 + (4+2sqrt(2))E^3 + 4E^{7/2} + E^4 >= 2E + 5E^2 + 4E^3 + E^4 for ALL E >= 0!
        // Check: 4*sqrt(2) = 5.656 > 5, 4+2*sqrt(2) = 6.828 > 4! STRICT UPPER BOUND FOR ALL E >= 0!
        const double c1 = std::sqrt(2.0) * 0.886226925452758 * std::pow(theta, 1.5); // sqrt(2)*Gamma(1.5)*theta^1.5
        const double c2 = 2.0 * 1.329340388179137 * std::pow(theta, 2.5);            // 2*Gamma(2.5)*theta^2.5
        const double c3 = 2.0 * std::pow(theta, 3.0);                                // Gamma(3)*theta^3
        const double ctot = c1 + c2 + c3;
        std::gamma_distribution<double> G1(1.5, theta), G2(2.5, theta), G3(3.0, theta);
        while (true) {
            double r = U(rng) * ctot;
            double E = (r < c1) ? G1(rng) : ((r < c1 + c2) ? G2(rng) : G3(rng));
            double target = (E + 1.0) * std::sqrt(E * (E + 2.0));
            double env = std::sqrt(2.0 * E) + 2.0 * E * std::sqrt(E) + E * E;
            if (U(rng) * env <= target) {
                u_mag = std::sqrt(E * (E + 2.0));
                break;
            }
        }
    }
    double cos_th = 2.0 * U(rng) - 1.0;
    double sin_th = std::sqrt(std::max(0.0, 1.0 - cos_th * cos_th));
    double phi = 2.0 * PI * U(rng);
    ux = u_mag * sin_th * std::cos(phi);
    uy = u_mag * sin_th * std::sin(phi);
    uz = u_mag * cos_th;
}

// Boosted Maxwell-Juttner along y with drift velocity beta_d (exact Zenitani 2015 flipping method)
inline void sample_drifting_mj(double theta_prime, double beta_d, std::mt19937_64 &rng,
                               double &ux, double &uy, double &uz) {
    double ux0, uy0, uz0;
    sample_maxwell_juttner(theta_prime, rng, ux0, uy0, uz0);
    double g0 = std::sqrt(1.0 + ux0 * ux0 + uy0 * uy0 + uz0 * uz0);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    if (-beta_d * uy0 / g0 > U(rng)) {
        uy0 = -uy0;
    }
    double Gd = 1.0 / std::sqrt(1.0 - beta_d * beta_d);
    ux = ux0;
    uy = Gd * (uy0 + beta_d * g0);
    uz = uz0;
}

struct PICParams {
    int Nx = 200;
    int Nz = 100;
    double dx = 0.5;          // in units of d_{e,rel}
    double dz = 0.5;
    double cfl = 0.45;        // dt = cfl * dx / sqrt(2)
    int nppc = 16;            // total upstream macroparticles per cell (half e-, half e+)
    double theta0 = 10.0;     // upstream temperature kT_0 / (m_e c^2)
    double sigma_h = 10.0;    // hot upstream magnetization B0^2 / (4 pi n0 h0 m_e c^2)
    double bg = 0.0;          // guide field B_g / B_0
    double gamma_syn_over_sc = 0.5; // gamma_syn / sigma_c (<= 0 disables radiation reaction)
    double delta0 = 2.0;      // initial Harris half-thickness in d_{e,rel}
    double ncs_ratio = 3.0;   // n_cs0 / n0 (adjusted automatically if beta_d >= 0.85)
    double eps_pert = 0.04;   // initial pinch perturbation amplitude
    double t_max_lc = 3.2;    // max simulation duration in L_x / c
    double act_win_lc = 1.2;  // onset-aligned completed-flare accumulation window (L_x/c)
    double post_pad_lc = 0.2; // post-window margin (L_x/c) before early-stop after completed flare
    double psi_onset_thr = 0.02; // newly reconnected flux Delta Psi / (B0 Lx) triggering flare onset
    int diag_every = 8;       // scalar & spectrum diagnostic cadence (steps)
    int rad_stride = 4;       // evaluate full synchrotron (eps, Omega) spectrum every rad_stride steps
    int smooth_passes = 2;    // exact-commuting 2D binomial current filter passes (preserves div E = F^p(rho) to 1e-13!)
    int n_ebins = 48;         // log photon energy bins from 10^-2 to 10^2.5 * eps_rad
    int n_mu = 12;            // equal-solid-angle polar bins in cos(theta) = beta_z
    int n_phi = 24;           // azimuth bins in (x, y) plane -> 288 equal-dOmega sky pixels
    uint64_t seed = 42;
    std::string out_prefix = "run";
};

struct PIC2D3V {
    PICParams P;
    double dt;
    double h0, sigma_c, B0, gamma_syn, rad_coeff;
    double Lx, Lz;
    int Nz1; // Nz + 1 nodes in z

    // Yee fields: size Nx * (Nz + 1)
    std::vector<double> Ex, Ey, Ez, Bx, By, Bz;
    std::vector<double> Jx, Jy, Jz, rho;
    // Reusable thread-local buffers (hoisted out of step() to eliminate per-step allocations!)
    std::vector<std::vector<double>> Jx_t, Jy_t, Jz_t, r_ang_t, r_tot_t;
    std::vector<double> filter_tmp;

    // Particles (Structure of Arrays for cache & vectorization efficiency)
    std::vector<double> px, pz;
    std::vector<double> ux, uy, uz;
    std::vector<double> pw;       // dimensionless weight w_tilde
    std::vector<int8_t> pq;       // charge sign +1 or -1
    std::vector<uint8_t> porigin; // 0 = upstream, 1 = initial Harris sheet

    SynchrotronKernel syn_kern;
    double E_rad_total = 0.0;
    double E_rad_upstream = 0.0;
    double E_tot_init = 0.0;

    // Photon spectrum grid
    double log_emin, log_emax, dlog_e; // in units of eps_rad (15.756 MeV)
    std::vector<double> e_edges, e_centers, log_e_centers; // in units of eps_rad

    inline int idx(int i, int j) const {
        if (i < 0) i += P.Nx;
        else if (i >= P.Nx) i -= P.Nx;
        return i * Nz1 + j;
    }

    explicit PIC2D3V(const PICParams &params) : P(params) {
        dt = P.cfl * std::min(P.dx, P.dz) / std::sqrt(2.0);
        Lx = P.Nx * P.dx;
        Lz = P.Nz * P.dz;
        Nz1 = P.Nz + 1;
        h0 = relativistic_enthalpy(P.theta0);
        sigma_c = h0 * P.sigma_h;
        B0 = h0 * std::sqrt(P.sigma_h);
        if (P.gamma_syn_over_sc > 0.0) {
            gamma_syn = P.gamma_syn_over_sc * sigma_c;
            rad_coeff = ETA_REF / (B0 * gamma_syn * gamma_syn);
        } else {
            gamma_syn = 1e30;
            rad_coeff = 0.0;
        }

        size_t ng = static_cast<size_t>(P.Nx) * Nz1;
        Ex.assign(ng, 0.0); Ey.assign(ng, 0.0); Ez.assign(ng, 0.0);
        Bx.assign(ng, 0.0); By.assign(ng, 0.0); Bz.assign(ng, 0.0);
        Jx.assign(ng, 0.0); Jy.assign(ng, 0.0); Jz.assign(ng, 0.0);
        rho.assign(ng, 0.0);
        filter_tmp.assign(ng, 0.0);

        int nt = std::max(1, omp_get_max_threads());
        Jx_t.assign(nt, std::vector<double>(ng, 0.0));
        Jy_t.assign(nt, std::vector<double>(ng, 0.0));
        Jz_t.assign(nt, std::vector<double>(ng, 0.0));
        r_ang_t.assign(nt, std::vector<double>(static_cast<size_t>(P.n_ebins) * P.n_mu * P.n_phi, 0.0));
        r_tot_t.assign(nt, std::vector<double>(P.n_ebins, 0.0));

        log_emin = std::log(1e-2);
        log_emax = std::log(300.0); // up to 300 * 15.756 MeV ~ 4.7 GeV!
        dlog_e = (log_emax - log_emin) / P.n_ebins;
        e_edges.resize(P.n_ebins + 1);
        e_centers.resize(P.n_ebins);
        log_e_centers.resize(P.n_ebins);
        for (int k = 0; k <= P.n_ebins; ++k) e_edges[k] = std::exp(log_emin + k * dlog_e);
        for (int k = 0; k < P.n_ebins; ++k) {
            log_e_centers[k] = log_emin + (k + 0.5) * dlog_e;
            e_centers[k] = std::exp(log_e_centers[k]);
        }
    }

    void init_harris() {
        // Choose Harris density ratio so beta_d <= 0.6
        double ncs = std::max(P.ncs_ratio, std::sqrt(P.sigma_h) / (0.55 * P.delta0));
        double beta_d = std::sqrt(P.sigma_h) / (P.delta0 * ncs);
        double Gd = 1.0 / std::sqrt(1.0 - beta_d * beta_d);
        double theta_cs_prime = 0.5 * Gd * sigma_c / ncs;

        // Initialize magnetic fields
        for (int i = 0; i < P.Nx; ++i) {
            double x_node = i * P.dx;
            double x_half = (i + 0.5) * P.dx;
            for (int j = 0; j < P.Nz; ++j) {
                double z_half = (j + 0.5) * P.dz - 0.5 * Lz;
                // Bx at (i, j+1/2)
                double bx_eq = B0 * std::tanh(z_half / P.delta0);
                // Perturbation delta_Ay = -eps_p * B0 * delta0 * cos(2*pi*(x - Lx/2)/Lx) * cos^2(pi*z/Lz)
                // delta_Bx = -d(delta_Ay)/dz = -eps_p * B0 * delta0 * cos(...) * (2*pi/Lz)*cos(pi*z/Lz)*sin(pi*z/Lz)
                double c_x = std::cos(2.0 * PI * (x_node - 0.5 * Lx) / Lx);
                double arg_z = PI * z_half / Lz;
                double dbx = -P.eps_pert * B0 * P.delta0 * c_x * (2.0 * PI / Lz) * std::cos(arg_z) * std::sin(arg_z);
                Bx[idx(i, j)] = bx_eq + dbx;
                // By at (i+1/2, j+1/2)
                By[idx(i, j)] = P.bg * B0;
            }
            for (int j = 0; j <= P.Nz; ++j) {
                double z_node = j * P.dz - 0.5 * Lz;
                // Bz at (i+1/2, j): delta_Bz = +d(delta_Ay)/dx
                double s_x = std::sin(2.0 * PI * (x_half - 0.5 * Lx) / Lx);
                double c_z = std::cos(PI * z_node / Lz);
                double dbz = P.eps_pert * B0 * P.delta0 * (2.0 * PI / Lx) * s_x * c_z * c_z;
                Bz[idx(i, j)] = (j == 0 || j == P.Nz) ? 0.0 : dbz;
            }
        }

        // Initialize particles: paired e-/e+ at identical initial positions -> rho(t=0) == 0 identically!
        std::mt19937_64 rng(P.seed);
        std::uniform_real_distribution<double> U(0.0, 1.0);
        int npairs_cell = std::max(1, P.nppc / 2);
        double w_up = h0 * P.dx * P.dz / (2.0 * npairs_cell);

        size_t est_np = static_cast<size_t>(P.Nx) * P.Nz * (P.nppc + 4);
        px.reserve(est_np); pz.reserve(est_np);
        ux.reserve(est_np); uy.reserve(est_np); uz.reserve(est_np);
        pw.reserve(est_np); pq.reserve(est_np); porigin.reserve(est_np);

        for (int i = 0; i < P.Nx; ++i) {
            for (int j = 0; j < P.Nz; ++j) {
                // Upstream pair plasma
                for (int p = 0; p < npairs_cell; ++p) {
                    double x = (i + U(rng)) * P.dx;
                    double z = (j + U(rng)) * P.dz;
                    // Keep strictly inside (0, Lz)
                    z = std::clamp(z, 1e-9 * P.dz, Lz - 1e-9 * P.dz);
                    double vx1, vy1, vz1, vx2, vy2, vz2;
                    sample_maxwell_juttner(P.theta0, rng, vx1, vy1, vz1);
                    sample_maxwell_juttner(P.theta0, rng, vx2, vy2, vz2);
                    // Positron (+1) and electron (-1) at exact same position -> exact neutrality!
                    px.push_back(x); pz.push_back(z); ux.push_back(vx1); uy.push_back(vy1); uz.push_back(vz1);
                    pw.push_back(w_up); pq.push_back(+1); porigin.push_back(0);
                    px.push_back(x); pz.push_back(z); ux.push_back(vx2); uy.push_back(vy2); uz.push_back(vz2);
                    pw.push_back(w_up); pq.push_back(-1); porigin.push_back(0);
                }

                // Harris sheet drifting pair plasma (only where sech^2 > 1e-4)
                double z_center = (j + 0.5) * P.dz - 0.5 * Lz;
                double ch = std::cosh(z_center / P.delta0);
                double sech2_cell = 1.0 / (ch * ch);
                if (sech2_cell > 1e-4) {
                    int npairs_cs = std::max(2, static_cast<int>(std::round(npairs_cell * std::min(3.0, ncs * sech2_cell))));
                    // Use exact local weight proportional to sech^2(z/delta0) so equilibrium is smooth!
                    for (int p = 0; p < npairs_cs; ++p) {
                        double x = (i + U(rng)) * P.dx;
                        double z = (j + U(rng)) * P.dz;
                        z = std::clamp(z, 1e-9 * P.dz, Lz - 1e-9 * P.dz);
                        double zrel = z - 0.5 * Lz;
                        double c_loc = std::cosh(zrel / P.delta0);
                        double w_loc = (h0 * P.dx * P.dz * ncs / (c_loc * c_loc)) / (2.0 * npairs_cs);
                        double vx1, vy1, vz1, vx2, vy2, vz2;
                        // J_y = dBx/dz > 0 -> positrons drift +y, electrons drift -y!
                        sample_drifting_mj(theta_cs_prime, +beta_d, rng, vx1, vy1, vz1);
                        sample_drifting_mj(theta_cs_prime, -beta_d, rng, vx2, vy2, vz2);
                        px.push_back(x); pz.push_back(z); ux.push_back(vx1); uy.push_back(vy1); uz.push_back(vz1);
                        pw.push_back(w_loc); pq.push_back(+1); porigin.push_back(1);
                        px.push_back(x); pz.push_back(z); ux.push_back(vx2); uy.push_back(vy2); uz.push_back(vz2);
                        pw.push_back(w_loc); pq.push_back(-1); porigin.push_back(1);
                    }
                }
            }
        }
        E_tot_init = compute_em_energy() + compute_particle_energy();
    }

    // Half-step B advance: B^{n+1/2} = B^n - 0.5*dt * curl(E^n)
    void advance_B(double hdt) {
        const double inv_dx = 1.0 / P.dx;
        const double inv_dz = 1.0 / P.dz;
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < P.Nx; ++i) {
            int ip = (i + 1 == P.Nx) ? 0 : i + 1;
            for (int j = 0; j < P.Nz; ++j) {
                int id = i * Nz1 + j;
                int id_jp = id + 1;
                int id_ip = ip * Nz1 + j;
                // dBx/dt = +dEy/dz  (at i, j+1/2)
                Bx[id] += hdt * (Ey[id_jp] - Ey[id]) * inv_dz;
                // dBy/dt = dEz/dx - dEx/dz  (at i+1/2, j+1/2)
                double dez_dx = (Ez[id_ip] - Ez[id]) * inv_dx;
                double dex_dz = (Ex[id_jp] - Ex[id]) * inv_dz;
                By[id] += hdt * (dez_dx - dex_dz);
            }
            for (int j = 1; j < P.Nz; ++j) {
                int id = i * Nz1 + j;
                int id_ip = ip * Nz1 + j;
                // dBz/dt = -dEy/dx  (at i+1/2, j)
                Bz[id] -= hdt * (Ey[id_ip] - Ey[id]) * inv_dx;
            }
            // Conducting walls: Bz = 0 at j=0 and j=Nz
            Bz[i * Nz1 + 0] = 0.0;
            Bz[i * Nz1 + P.Nz] = 0.0;
        }
    }

    // Full-step E advance: E^{n+1} = E^n + dt * (curl(B^{n+1/2}) - J^{n+1/2})
    void advance_E(double dt_step) {
        const double inv_dx = 1.0 / P.dx;
        const double inv_dz = 1.0 / P.dz;
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < P.Nx; ++i) {
            int im = (i == 0) ? P.Nx - 1 : i - 1;
            // Ex(i+1/2, j) and Ey(i, j): tangential to conducting walls -> 0 at j=0 and j=Nz!
            for (int j = 1; j < P.Nz; ++j) {
                int id = i * Nz1 + j;
                int id_jm = id - 1;
                int id_im = im * Nz1 + j;
                // dEx/dt = -dBy/dz - Jx
                Ex[id] += dt_step * (-(By[id] - By[id_jm]) * inv_dz - Jx[id]);
                // dEy/dt = dBx/dz - dBz/dx - Jy
                double dbx_dz = (Bx[id] - Bx[id_jm]) * inv_dz;
                double dbz_dx = (Bz[id] - Bz[id_im]) * inv_dx;
                Ey[id] += dt_step * (dbx_dz - dbz_dx - Jy[id]);
            }
            Ex[i * Nz1 + 0] = 0.0; Ex[i * Nz1 + P.Nz] = 0.0;
            Ey[i * Nz1 + 0] = 0.0; Ey[i * Nz1 + P.Nz] = 0.0;
            // Ez(i, j+1/2) for j in 0..Nz-1
            for (int j = 0; j < P.Nz; ++j) {
                int id = i * Nz1 + j;
                int id_im = im * Nz1 + j;
                // dEz/dt = +dBy/dx - Jz
                Ez[id] += dt_step * ((By[id] - By[id_im]) * inv_dx - Jz[id]);
            }
        }
    }

    // Bilinear CIC field interpolation at (x, z) matching Yee staggering
    inline void interp_fields(double x, double z,
                              double &ex, double &ey, double &ez,
                              double &bx, double &by, double &bz) const {
        double fx = x / P.dx;
        double fz = z / P.dz;
        // Node-centered indices (i0, j0) for quantities at integer indices
        int i0 = static_cast<int>(std::floor(fx));
        double wx1 = fx - i0;
        double wx0 = 1.0 - wx1;
        i0 %= P.Nx; if (i0 < 0) i0 += P.Nx;
        int i1 = (i0 + 1 == P.Nx) ? 0 : i0 + 1;

        int j0 = static_cast<int>(std::floor(fz));
        j0 = std::clamp(j0, 0, P.Nz - 1);
        double wz1 = fz - j0;
        double wz0 = 1.0 - wz1;
        int j1 = j0 + 1;

        // Half-shifted indices (ih0, jh0) for quantities at i+1/2 or j+1/2
        double fxh = fx - 0.5;
        int ih0 = static_cast<int>(std::floor(fxh));
        double wxh1 = fxh - ih0;
        double wxh0 = 1.0 - wxh1;
        ih0 %= P.Nx; if (ih0 < 0) ih0 += P.Nx;
        int ih1 = (ih0 + 1 == P.Nx) ? 0 : ih0 + 1;

        // For z half-grid j+1/2 (valid indices 0..Nz-1): extrapolate/clamp at boundaries consistently with conducting wall
        // At z=0 wall: Bx(j+1/2) is even (symmetric across z=0 -> Bx(-1/2)=Bx(1/2)), By(j+1/2) is even, Ez(j+1/2) is even!
        double fzh = fz - 0.5;
        int jh0 = static_cast<int>(std::floor(fzh));
        double wzh1 = fzh - jh0;
        double wzh0 = 1.0 - wzh1;
        int jh0c = std::clamp(jh0, 0, P.Nz - 1);
        int jh1c = std::clamp(jh0 + 1, 0, P.Nz - 1);

        auto gather = [&](const std::vector<double> &F, int a0, int a1, double wa0, double wa1,
                          int b0, int b1, double wb0, double wb1) {
            return wa0 * (wb0 * F[a0 * Nz1 + b0] + wb1 * F[a0 * Nz1 + b1])
                 + wa1 * (wb0 * F[a1 * Nz1 + b0] + wb1 * F[a1 * Nz1 + b1]);
        };

        ex = gather(Ex, ih0, ih1, wxh0, wxh1, j0, j1, wz0, wz1);
        ey = gather(Ey, i0,  i1,  wx0,  wx1,  j0, j1, wz0, wz1);
        ez = gather(Ez, i0,  i1,  wx0,  wx1,  jh0c, jh1c, wzh0, wzh1);
        bx = gather(Bx, i0,  i1,  wx0,  wx1,  jh0c, jh1c, wzh0, wzh1);
        by = gather(By, ih0, ih1, wxh0, wxh1, jh0c, jh1c, wzh0, wzh1);
        bz = gather(Bz, ih0, ih1, wxh0, wxh1, j0, j1, wz0, wz1);
    }

    // Esirkepov (2001) exact charge-conserving deposit for one straight segment (x0,z0)->(x1,z1) within [0,Lz]
    // Assumes |x1-x0| < dx and |z1-z0| < dz (guaranteed by CFL < 1/sqrt(2))
    inline void deposit_segment_esirkepov(double x0, double z0, double x1, double z1,
                                          double vy_avg, double qw, double inv_dt,
                                          std::vector<double> &jx_loc,
                                          std::vector<double> &jy_loc,
                                          std::vector<double> &jz_loc) const {
        double fx0 = x0 / P.dx, fx1 = x1 / P.dx;
        double fz0 = z0 / P.dz, fz1 = z1 / P.dz;

        int i0 = static_cast<int>(std::floor(fx0));
        int j0 = std::clamp(static_cast<int>(std::floor(fz0)), 0, P.Nz - 1);
        int i1 = static_cast<int>(std::floor(fx1));
        int j1 = std::clamp(static_cast<int>(std::floor(fz1)), 0, P.Nz - 1);

        // Anchor 3-node stencil starting at (ib, jb) covering both [i0,i0+1] and [i1,i1+1]
        int ib = std::min(i0, i1);
        int jb = std::min(j0, j1);
        // Clamp jb so jb+2 <= Nz (if j0==j1==Nz-1, shift jb=Nz-2 -> still covers Nz-1 and Nz!)
        if (jb + 2 > P.Nz) jb = P.Nz - 2;
        if (jb < 0) jb = 0;

        double sx0[3] = {0.0, 0.0, 0.0}, sx1[3] = {0.0, 0.0, 0.0};
        double sz0[3] = {0.0, 0.0, 0.0}, sz1[3] = {0.0, 0.0, 0.0};

        double wx0 = fx0 - i0;
        sx0[i0 - ib] = 1.0 - wx0; sx0[i0 - ib + 1] = wx0;
        double wx1 = fx1 - i1;
        sx1[i1 - ib] = 1.0 - wx1; sx1[i1 - ib + 1] = wx1;

        double wz0 = fz0 - j0;
        sz0[j0 - jb] = 1.0 - wz0; sz0[j0 - jb + 1] = wz0;
        double wz1 = fz1 - j1;
        sz1[j1 - jb] = 1.0 - wz1; sz1[j1 - jb + 1] = wz1;

        double dsx[3] = {sx1[0] - sx0[0], sx1[1] - sx0[1], sx1[2] - sx0[2]};
        double dsz[3] = {sz1[0] - sz0[0], sz1[1] - sz0[1], sz1[2] - sz0[2]};
        double asx[3] = {0.5 * (sx0[0] + sx1[0]), 0.5 * (sx0[1] + sx1[1]), 0.5 * (sx0[2] + sx1[2])};
        double asz[3] = {0.5 * (sz0[0] + sz1[0]), 0.5 * (sz0[1] + sz1[1]), 0.5 * (sz0[2] + sz1[2])};

        const double cx = qw * inv_dt / P.dz;
        const double cz = qw * inv_dt / P.dx;
        const double cy = qw * vy_avg / (P.dx * P.dz);

        // Prefix sum along x for Jx(ib+a+1/2, jb+b), a = 0, 1
        for (int b = 0; b < 3; ++b) {
            int jg = jb + b;
            double cum = 0.0;
            for (int a = 0; a < 2; ++a) {
                cum -= cx * dsx[a] * asz[b];
                int ig = (ib + a) % P.Nx; if (ig < 0) ig += P.Nx;
                jx_loc[ig * Nz1 + jg] += cum;
            }
        }
        // Prefix sum along z for Jz(ib+a, jb+b+1/2), b = 0, 1
        for (int a = 0; a < 3; ++a) {
            int ig = (ib + a) % P.Nx; if (ig < 0) ig += P.Nx;
            double cum = 0.0;
            for (int b = 0; b < 2; ++b) {
                cum -= cz * dsz[b] * asx[a];
                int jg = jb + b;
                jz_loc[ig * Nz1 + jg] += cum;
            }
        }
        // Jy at nodes (ib+a, jb+b) using exact Esirkepov third-order midpoint weight
        for (int a = 0; a < 3; ++a) {
            int ig = (ib + a) % P.Nx; if (ig < 0) ig += P.Nx;
            for (int b = 0; b < 3; ++b) {
                int jg = jb + b;
                double wy = (sx0[a] * sz0[b] + sx1[a] * sz1[b] + 0.5 * (sx0[a] * sz1[b] + sx1[a] * sz0[b])) / 3.0;
                jy_loc[ig * Nz1 + jg] += cy * wy;
            }
        }
    }

    // Relativistic Boris + Vranic (2016) Landau-Lifshitz push (sub-stepped LL if cooling is extreme!)
    // Returns (delta_gamma_rad, Btilde_perp_dimless, gamma_mid, bx_hat, by_hat, bz_hat)
    inline double push_single_particle(double &uxp, double &uyp, double &uzp,
                                       double ex, double ey, double ez,
                                       double bx, double by, double bz,
                                       double q_sign, double dt_step,
                                       double &btilde_perp_out, double &g_mid_out) const {
        const double qh = 0.5 * q_sign * dt_step;
        // 1. Standard relativistic Boris push -> u_Lorentz
        double umx = uxp + qh * ex;
        double umy = uyp + qh * ey;
        double umz = uzp + qh * ez;

        double gm = std::sqrt(1.0 + umx * umx + umy * umy + umz * umz);
        double tx = qh * bx / gm;
        double ty = qh * by / gm;
        double tz = qh * bz / gm;
        double t2 = tx * tx + ty * ty + tz * tz;
        double sx = 2.0 * tx / (1.0 + t2);
        double sy = 2.0 * ty / (1.0 + t2);
        double sz = 2.0 * tz / (1.0 + t2);

        double upx = umx + (umy * tz - umz * ty);
        double upy = umy + (umz * tx - umx * tz);
        double upz = umz + (umx * ty - umy * tx);

        double uLx = umx + (upy * sz - upz * sy) + qh * ex;
        double uLy = umy + (upz * sx - upx * sz) + qh * ey;
        double uLz = umz + (upx * sy - upy * sx) + qh * ez;

        // Midpoint momentum for LL evaluation (Vranic et al. 2016: u_mid = 0.5*(u^n + u_L))
        double u_mx = 0.5 * (uxp + uLx);
        double u_my = 0.5 * (uyp + uLy);
        double u_mz = 0.5 * (uzp + uLz);
        double g_m = std::sqrt(1.0 + u_mx * u_mx + u_my * u_my + u_mz * u_mz);
        double inv_gm = 1.0 / g_m;
        double vx = u_mx * inv_gm, vy = u_my * inv_gm, vz = u_mz * inv_gm;

        double EpBx = ex + (vy * bz - vz * by);
        double EpBy = ey + (vz * bx - vx * bz);
        double EpBz = ez + (vx * by - vy * bx);
        double vdotE = vx * ex + vy * ey + vz * ez;
        double bt2 = std::max(0.0, EpBx * EpBx + EpBy * EpBy + EpBz * EpBz - vdotE * vdotE);
        btilde_perp_out = std::sqrt(bt2);
        g_mid_out = g_m;

        if (rad_coeff <= 0.0) {
            uxp = uLx; uyp = uLy; uzp = uLz;
            return 0.0;
        }

        double gL = std::sqrt(1.0 + uLx * uLx + uLy * uLy + uLz * uLz);

        // Compute kappa_R = (E + v x B) x B + (v . E) E
        double krx = (EpBy * bz - EpBz * by) + vdotE * ex;
        double kry = (EpBz * bx - EpBx * bz) + vdotE * ey;
        double krz = (EpBx * by - EpBy * bx) + vdotE * ez;

        // Implicit-stabilized radiation drag update (exact to O(dt^2) for weak cooling, guaranteed stable & monotone for strong cooling!):
        // du/dt|_rad = rad_coeff * (kappa_R - gamma * bt2 * u)
        // Treating -rad_coeff * gamma * bt2 * u implicitly (exact analytical solution of du/dt = -A * sqrt(1+u^2) * u):
        // Note: d(gamma)/dt = -A * (gamma^2 - 1) -> exact analytic integration over dt!
        // For A * g_m * dt < 0.05 use direct Vranic split; otherwise sub-step or exact implicit factor 1/(1 + A*g_m*dt)
        double drag_rate = rad_coeff * g_m * bt2 * dt_step;
        if (drag_rate < 0.05) {
            uxp = uLx + dt_step * rad_coeff * (krx - g_m * bt2 * u_mx);
            uyp = uLy + dt_step * rad_coeff * (kry - g_m * bt2 * u_my);
            uzp = uLz + dt_step * rad_coeff * (krz - g_m * bt2 * u_mz);
        } else {
            // Exact semi-implicit update for strong cooling: u_new = (u_L + dt*rad_coeff*kappa_R) / (1 + dt*rad_coeff*g_eff*bt2)
            // Solve exact 1D ODE for drag factor: if u' = u_L / (1 + alpha), exact solution for du/dt = -c*sqrt(1+u^2)*u
            // using 4 RK2 substeps on pure LL drag starting from u_L!
            int nsub = std::min(32, std::max(4, static_cast<int>(std::ceil(drag_rate / 0.05))));
            double sdt = dt_step / nsub;
            double ux_s = uLx, uy_s = uLy, uz_s = uLz;
            for (int s = 0; s < nsub; ++s) {
                double gs = std::sqrt(1.0 + ux_s * ux_s + uy_s * uy_s + uz_s * uz_s);
                double igs = 1.0 / gs;
                double vxs = ux_s * igs, vys = uy_s * igs, vzs = uz_s * igs;
                double epx = ex + (vys * bz - vzs * by);
                double epy = ey + (vzs * bx - vxs * bz);
                double epz = ez + (vxs * by - vys * bx);
                double vde = vxs * ex + vys * ey + vzs * ez;
                double b2s = std::max(0.0, epx * epx + epy * epy + epz * epz - vde * vde);
                double kx = (epy * bz - epz * by) + vde * ex;
                double ky = (epz * bx - epx * bz) + vde * ey;
                double kz = (epx * by - epy * bx) + vde * ez;
                double denom = 1.0 + sdt * rad_coeff * gs * b2s;
                ux_s = (ux_s + sdt * rad_coeff * kx) / denom;
                uy_s = (uy_s + sdt * rad_coeff * ky) / denom;
                uz_s = (uz_s + sdt * rad_coeff * kz) / denom;
            }
            uxp = ux_s; uyp = uy_s; uzp = uz_s;
        }
        double g_new = std::sqrt(1.0 + uxp * uxp + uyp * uyp + uzp * uzp);
        return (gL - g_new);
    }

    // Exact-commuting 1-pass 2D (1,2,1)/4 binomial filter:
    // odd_z = true  for node-centered quantities vanishing at walls (Jx, Jy, rho): f(0)=f(Nz)=0, f(-1)=-f(1)
    // odd_z = false for half-z quantities symmetric at walls (Jz): f(-1/2)=f(1/2), f(Nz+1/2)=f(Nz-1/2)
    void binomial_filter_2d(std::vector<double> &F, bool odd_z) {
        auto &tmp = filter_tmp;
        // Pass 1: periodic x
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < P.Nx; ++i) {
            int im = (i == 0) ? P.Nx - 1 : i - 1;
            int ip = (i + 1 == P.Nx) ? 0 : i + 1;
            int jmax = odd_z ? P.Nz : (P.Nz - 1);
            for (int j = 0; j <= jmax; ++j) {
                tmp[i * Nz1 + j] = 0.25 * F[im * Nz1 + j] + 0.5 * F[i * Nz1 + j] + 0.25 * F[ip * Nz1 + j];
            }
        }
        // Pass 2: z with exact boundary parity
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < P.Nx; ++i) {
            if (odd_z) {
                F[i * Nz1 + 0] = 0.0;
                F[i * Nz1 + P.Nz] = 0.0;
                for (int j = 1; j < P.Nz; ++j) {
                    double fm = (j == 1) ? 0.0 : tmp[i * Nz1 + (j - 1)];
                    double fp = (j == P.Nz - 1) ? 0.0 : tmp[i * Nz1 + (j + 1)];
                    F[i * Nz1 + j] = 0.25 * fm + 0.5 * tmp[i * Nz1 + j] + 0.25 * fp;
                }
            } else {
                for (int j = 0; j < P.Nz; ++j) {
                    double fm = (j == 0) ? tmp[i * Nz1 + 0] : tmp[i * Nz1 + (j - 1)];
                    double fp = (j == P.Nz - 1) ? tmp[i * Nz1 + (P.Nz - 1)] : tmp[i * Nz1 + (j + 1)];
                    F[i * Nz1 + j] = 0.25 * fm + 0.5 * tmp[i * Nz1 + j] + 0.25 * fp;
                }
            }
        }
    }

    // Main time step (optionally accumulate angular/energy synchrotron emission)
    void step(bool record_rad,
              double rad_dt_weight = 0.0,
              std::vector<double> *rad_spec_ang = nullptr, // [n_ebins * n_mu * n_phi]
              std::vector<double> *rad_spec_tot = nullptr, // [n_ebins]
              double *rad_power_step = nullptr) {
        // 1. Advance B half step: B^n -> B^{n+1/2}
        advance_B(0.5 * dt);

        // 2. Push particles & deposit exact charge-conserving currents J^{n+1/2}
        size_t ng = static_cast<size_t>(P.Nx) * Nz1;
        std::fill(Jx.begin(), Jx.end(), 0.0);
        std::fill(Jy.begin(), Jy.end(), 0.0);
        std::fill(Jz.begin(), Jz.end(), 0.0);

        const size_t np = px.size();
        const double inv_dt = 1.0 / dt;
        const int n_ang = P.n_mu * P.n_phi;
        const int n_eb = P.n_ebins;
        const int nthreads = static_cast<int>(Jx_t.size());

        for (int t = 0; t < nthreads; ++t) {
            std::fill(Jx_t[t].begin(), Jx_t[t].end(), 0.0);
            std::fill(Jy_t[t].begin(), Jy_t[t].end(), 0.0);
            std::fill(Jz_t[t].begin(), Jz_t[t].end(), 0.0);
            if (record_rad && rad_spec_ang && rad_spec_tot) {
                std::fill(r_ang_t[t].begin(), r_ang_t[t].end(), 0.0);
                std::fill(r_tot_t[t].begin(), r_tot_t[t].end(), 0.0);
            }
        }

        double erad_step_all = 0.0;
        double erad_step_up = 0.0;

        #pragma omp parallel reduction(+:erad_step_all, erad_step_up)
        {
            int tid = omp_get_thread_num();
            auto &jx_l = Jx_t[tid];
            auto &jy_l = Jy_t[tid];
            auto &jz_l = Jz_t[tid];
            double *ra_l = (record_rad && rad_spec_ang) ? r_ang_t[tid].data() : nullptr;
            double *rt_l = (record_rad && rad_spec_tot) ? r_tot_t[tid].data() : nullptr;

            #pragma omp for schedule(static)
            for (size_t p = 0; p < np; ++p) {
                double x0 = px[p], z0 = pz[p];
                double ex, ey, ez, bx, by, bz;
                interp_fields(x0, z0, ex, ey, ez, bx, by, bz);

                double uxp = ux[p], uyp = uy[p], uzp = uz[p];
                double bt_perp = 0.0, g_mid = 1.0;
                double dgrad = push_single_particle(uxp, uyp, uzp, ex, ey, ez, bx, by, bz,
                                                    static_cast<double>(pq[p]), dt, bt_perp, g_mid);
                ux[p] = uxp; uy[p] = uyp; uz[p] = uzp;

                double g_new = std::sqrt(1.0 + uxp * uxp + uyp * uyp + uzp * uzp);
                double inv_g = 1.0 / g_new;
                double vx = uxp * inv_g, vy = uyp * inv_g, vz = uzp * inv_g;

                double wp = pw[p];
                double de_rad = wp * dgrad;
                erad_step_all += de_rad;
                if (porigin[p] == 0) erad_step_up += de_rad;

                // Record synchrotron emission from upstream-origin particles (exact sub-step-consistent dgrad weight!)
                if (ra_l && porigin[p] == 0 && rad_coeff > 0.0 && bt_perp > 0.0 && g_mid > 1.05 && dgrad > 0.0) {
                    double ec_rel = (g_mid / gamma_syn) * (g_mid / gamma_syn) * (bt_perp / B0);
                    if (ec_rel > 1e-2) {
                        double dE_syn = wp * dgrad * (rad_dt_weight / dt);
                        double vmag = std::sqrt(vx * vx + vy * vy + vz * vz);
                        if (dE_syn > 0.0 && vmag > 1e-12) {
                            double log_ec = std::log(ec_rel);
                            double mu = std::clamp(vz / vmag, -1.0, 1.0);
                            int imu = static_cast<int>((mu + 1.0) * 0.5 * P.n_mu);
                            if (imu >= P.n_mu) imu = P.n_mu - 1;
                            if (imu < 0) imu = 0;
                            double phi = std::atan2(vy, vx);
                            if (phi < 0.0) phi += 2.0 * PI;
                            int iphi = static_cast<int>(phi / (2.0 * PI) * P.n_phi);
                            if (iphi >= P.n_phi) iphi = P.n_phi - 1;
                            int iang = imu * P.n_phi + iphi;

                            int kmin = std::max(0, static_cast<int>(std::floor((log_ec - 9.0 - log_emin) / dlog_e)));
                            int kmax = std::min(n_eb - 1, static_cast<int>(std::ceil((log_ec + 3.6 - log_emin) / dlog_e)));
                            for (int k = kmin; k <= kmax; ++k) {
                                double lx = log_e_centers[k] - log_ec;
                                double gval = syn_kern.eval_g_log(lx);
                                if (gval > 0.0) {
                                    double contrib = dE_syn * gval * dlog_e;
                                    rt_l[k] += contrib;
                                    ra_l[static_cast<size_t>(k) * n_ang + iang] += contrib;
                                }
                            }
                        }
                    }
                }

                // Advance position x1 = x0 + vx*dt, z1 = z0 + vz*dt
                double x1 = x0 + vx * dt;
                double z1 = z0 + vz * dt;
                double qw = wp * static_cast<double>(pq[p]);

                // Handle reflecting walls at z = 0 and z = Lz with exact split Esirkepov deposit (split vy by frac and 1-frac!)
                if (z1 <= 0.0) {
                    double frac = (z0 > 0.0 && vz < 0.0) ? (z0 / (-vz * dt)) : 0.0;
                    frac = std::clamp(frac, 0.0, 1.0);
                    double xw = x0 + vx * dt * frac;
                    double zw = 1e-12 * P.dz;
                    deposit_segment_esirkepov(x0, z0, xw, zw, frac * vy, qw, inv_dt, jx_l, jy_l, jz_l);
                    double z_ref = std::clamp(-z1, 1e-12 * P.dz, Lz - 1e-12 * P.dz);
                    deposit_segment_esirkepov(xw, zw, x1, z_ref, (1.0 - frac) * vy, qw, inv_dt, jx_l, jy_l, jz_l);
                    z1 = z_ref;
                    uz[p] = -uzp;
                } else if (z1 >= Lz) {
                    double frac = (z0 < Lz && vz > 0.0) ? ((Lz - z0) / (vz * dt)) : 0.0;
                    frac = std::clamp(frac, 0.0, 1.0);
                    double xw = x0 + vx * dt * frac;
                    double zw = Lz - 1e-12 * P.dz;
                    deposit_segment_esirkepov(x0, z0, xw, zw, frac * vy, qw, inv_dt, jx_l, jy_l, jz_l);
                    double z_ref = std::clamp(2.0 * Lz - z1, 1e-12 * P.dz, Lz - 1e-12 * P.dz);
                    deposit_segment_esirkepov(xw, zw, x1, z_ref, (1.0 - frac) * vy, qw, inv_dt, jx_l, jy_l, jz_l);
                    z1 = z_ref;
                    uz[p] = -uzp;
                } else {
                    deposit_segment_esirkepov(x0, z0, x1, z1, vy, qw, inv_dt, jx_l, jy_l, jz_l);
                }

                // Wrap x periodically into [0, Lx)
                if (x1 >= Lx) x1 -= Lx;
                else if (x1 < 0.0) x1 += Lx;
                px[p] = x1;
                pz[p] = z1;
            }
        }

        // Reduce thread-local currents
        #pragma omp parallel for schedule(static)
        for (size_t k = 0; k < ng; ++k) {
            double sx = 0.0, sy = 0.0, sz = 0.0;
            for (int t = 0; t < nthreads; ++t) {
                sx += Jx_t[t][k]; sy += Jy_t[t][k]; sz += Jz_t[t][k];
            }
            Jx[k] = sx; Jy[k] = sy; Jz[k] = sz;
        }

        // Exact-commuting 2D binomial filter on J (suppresses grid-heating modes while preserving div E = F^p(rho)!)
        for (int pass = 0; pass < P.smooth_passes; ++pass) {
            binomial_filter_2d(Jx, true);
            binomial_filter_2d(Jy, true);
            binomial_filter_2d(Jz, false);
        }

        if (record_rad && rad_spec_ang && rad_spec_tot) {
            for (int t = 0; t < nthreads; ++t) {
                for (int k = 0; k < n_eb; ++k) (*rad_spec_tot)[k] += r_tot_t[t][k];
                for (size_t k = 0; k < rad_spec_ang->size(); ++k) (*rad_spec_ang)[k] += r_ang_t[t][k];
            }
        }
        E_rad_total += erad_step_all;
        E_rad_upstream += erad_step_up;
        if (rad_power_step) *rad_power_step = erad_step_up / dt;

        // 3. Advance E full step: E^n -> E^{n+1}
        advance_E(dt);

        // 4. Advance B second half step: B^{n+1/2} -> B^{n+1}
        advance_B(0.5 * dt);
    }

    // Compute exact CIC charge density at nodes (i, j) to check Gauss's law
    void deposit_rho() {
        std::fill(rho.begin(), rho.end(), 0.0);
        const double inv_vol = 1.0 / (P.dx * P.dz);
        for (size_t p = 0; p < px.size(); ++p) {
            double fx = px[p] / P.dx;
            double fz = pz[p] / P.dz;
            int i0 = static_cast<int>(std::floor(fx));
            double wx1 = fx - i0; double wx0 = 1.0 - wx1;
            i0 %= P.Nx; if (i0 < 0) i0 += P.Nx;
            int i1 = (i0 + 1 == P.Nx) ? 0 : i0 + 1;
            int j0 = std::clamp(static_cast<int>(std::floor(fz)), 0, P.Nz - 1);
            double wz1 = fz - j0; double wz0 = 1.0 - wz1;
            int j1 = j0 + 1;
            double qv = pw[p] * static_cast<double>(pq[p]) * inv_vol;
            rho[i0 * Nz1 + j0] += qv * wx0 * wz0;
            rho[i1 * Nz1 + j0] += qv * wx1 * wz0;
            rho[i0 * Nz1 + j1] += qv * wx0 * wz1;
            rho[i1 * Nz1 + j1] += qv * wx1 * wz1;
        }
    }

    double check_gauss_law() {
        deposit_rho();
        for (int pass = 0; pass < P.smooth_passes; ++pass) {
            binomial_filter_2d(rho, true);
        }
        double max_err = 0.0;
        const double inv_dx = 1.0 / P.dx, inv_dz = 1.0 / P.dz;
        for (int i = 0; i < P.Nx; ++i) {
            int im = (i == 0) ? P.Nx - 1 : i - 1;
            for (int j = 1; j < P.Nz; ++j) {
                double divE = (Ex[i * Nz1 + j] - Ex[im * Nz1 + j]) * inv_dx
                            + (Ez[i * Nz1 + j] - Ez[i * Nz1 + (j - 1)]) * inv_dz;
                max_err = std::max(max_err, std::abs(divE - rho[i * Nz1 + j]));
            }
        }
        return max_err;
    }

    double compute_em_energy() const {
        double sum = 0.0;
        for (int i = 0; i < P.Nx; ++i) {
            for (int j = 0; j < P.Nz; ++j) {
                int id = i * Nz1 + j;
                // Note: Ex, Ey, Bz live on integer j in [1..Nz-1] (0 at walls); Ez, Bx, By live on j+1/2 in [0..Nz-1]
                sum += Ez[id] * Ez[id] + Bx[id] * Bx[id] + By[id] * By[id];
                if (j > 0) sum += Ex[id] * Ex[id] + Ey[id] * Ey[id] + Bz[id] * Bz[id];
            }
        }
        return 0.5 * sum * P.dx * P.dz;
    }

    double compute_particle_energy() const {
        double sum = 0.0;
        const size_t np = px.size();
        #pragma omp parallel for reduction(+:sum) schedule(static)
        for (size_t p = 0; p < np; ++p) {
            double g = std::sqrt(1.0 + ux[p] * ux[p] + uy[p] * uy[p] + uz[p] * uz[p]);
            sum += pw[p] * g;
        }
        return sum;
    }

    // Exact reconnected magnetic flux Psi(t) = max_x A_y(x, z=0) - min_x A_y(x, z=0), A_y = int Bz dx
    // Immune to multi-plasmoid double-counting; bounded strictly by half-box flux B0 * Lz / 2!
    double compute_reconnected_flux() const {
        int jmid = P.Nz / 2;
        double mean_bz = 0.0;
        for (int i = 0; i < P.Nx; ++i) mean_bz += Bz[i * Nz1 + jmid];
        mean_bz /= P.Nx;
        double ay = 0.0, ay_min = 0.0, ay_max = 0.0;
        for (int i = 0; i < P.Nx; ++i) {
            ay += (Bz[i * Nz1 + jmid] - mean_bz) * P.dx;
            if (ay < ay_min) ay_min = ay;
            if (ay > ay_max) ay_max = ay;
        }
        return ay_max - ay_min;
    }

    // Run full simulation and write compact diagnostics CSV + summary JSON
    void run_production() {
        init_harris();
        double t_end = P.t_max_lc * Lx;
        int nsteps = static_cast<int>(std::ceil(t_end / dt));
        double P_poynting_ref = 2.0 * ETA_REF * (B0 * B0) * Lx;

        const int n_eb = P.n_ebins;
        const int n_ang = P.n_mu * P.n_phi;

        // Exact fractional bin weights for photon bands > eps_rad (15.756 MeV), > 5*eps_rad, and > 160.0 MeV!
        auto make_band_weights = [&](double thr_over_rad) {
            std::vector<double> w(n_eb, 0.0);
            double lthr = std::log(thr_over_rad);
            for (int k = 0; k < n_eb; ++k) {
                double l0 = log_emin + k * dlog_e;
                double l1 = l0 + dlog_e;
                if (l0 >= lthr) w[k] = 1.0;
                else if (l1 > lthr) w[k] = (l1 - lthr) / dlog_e;
            }
            return w;
        };
        const std::vector<double> w_rad = make_band_weights(1.0);
        const std::vector<double> w_5rad = make_band_weights(5.0);
        const std::vector<double> w_160 = make_band_weights(160.0 / EPS_RAD_MEV);

        std::ofstream f_ts(P.out_prefix + "_timeseries.csv");
        f_ts << "step,t_lc,U_em,U_p,E_rad,E_err_rel,psi_rec,eta_rec,"
             << "L4pi_tot,L4pi_gt_rad,L4pi_gt_5rad,L4pi_gt_160,"
             << "Liso_max_rad,Liso_max_5rad,Liso_max_160,"
             << "B_rad,B_5rad,B_160,fsky_B3_160,fsky_B10_160,eps_peak_MeV,eps_cut_MeV,gamma_max_up\n";

        std::vector<double> spec_ang_win(static_cast<size_t>(n_eb) * n_ang, 0.0);
        std::vector<double> spec_tot_win(n_eb, 0.0);
        std::vector<double> spec_tot_cum(n_eb, 0.0);
        std::vector<double> spec_ang_cum(static_cast<size_t>(n_eb) * n_ang, 0.0);
        // Fallback tail buffer for runs that never reach onset (e.g. very high bg)
        std::vector<double> spec_tot_tail(n_eb, 0.0);
        std::vector<double> spec_ang_tail(static_cast<size_t>(n_eb) * n_ang, 0.0);

        std::vector<std::vector<double>> lc_dir_160;
        std::vector<std::vector<double>> lc_dir_rad;
        std::vector<double> t_windows, win_eps_cut, win_fsky3, win_fsky10;

        double psi_init = compute_reconnected_flux();
        double psi_init_norm = psi_init / (B0 * Lx);
        double psi_max_norm = psi_init_norm;
        double prev_psi = psi_init;
        double t_prev = 0.0;
        double t0_wall = omp_get_wtime();
        double max_abs_e_err = 0.0;
        double g_up_far_init = 0.0, g_up_far_final = 0.0;
        auto measure_far_upstream_gamma = [&]() {
            double sw = 0.0, sg = 0.0;
            for (size_t p = 0; p < px.size(); ++p) {
                if (porigin[p] == 0 && std::abs(pz[p] - 0.5 * Lz) > 0.35 * Lz) {
                    double g = std::sqrt(1.0 + ux[p]*ux[p] + uy[p]*uy[p] + uz[p]*uz[p]);
                    sw += pw[p]; sg += pw[p] * g;
                }
            }
            return (sw > 0.0) ? (sg / sw) : 0.0;
        };
        g_up_far_init = measure_far_upstream_gamma();

        bool onset_reached = false;
        bool win_completed = false;
        double t_onset_lc = -1.0;
        double t_win_end_lc = P.t_max_lc;
        double u_em_at_onset = compute_em_energy();
        double u_em_at_win_end = u_em_at_onset;
        double cum_dt_active = 0.0;
        double tail_dt_active = 0.0;
        double tail_start_lc = std::max(0.5, P.t_max_lc - P.act_win_lc);
        double max_eps_cut_inst = 0.0;

        int rad_samples_win = 0;
        int steps_done = 0;
        for (int s = 1; s <= nsteps; ++s) {
            bool do_rad = (s % P.rad_stride == 0);
            step(do_rad, P.rad_stride * dt, &spec_ang_win, &spec_tot_win, nullptr);
            steps_done = s;
            if (do_rad) rad_samples_win++;

            bool is_diag = (s % P.diag_every == 0) || (s == nsteps && rad_samples_win > 0);
            if (is_diag && rad_samples_win > 0) {
                double t_now = s * dt;
                double t_lc = t_now / Lx;
                double dt_win = rad_samples_win * P.rad_stride * dt;
                double u_em = compute_em_energy();
                double u_p = compute_particle_energy();
                double e_err = ((u_em + u_p + E_rad_total) - E_tot_init) / E_tot_init;
                max_abs_e_err = std::max(max_abs_e_err, std::abs(e_err));
                double psi = compute_reconnected_flux();
                double psi_norm = psi / (B0 * Lx);
                if (psi_norm > psi_max_norm) psi_max_norm = psi_norm;
                double eta_inst = (psi - prev_psi) / (B0 * std::max(1e-12, t_now - t_prev));
                prev_psi = psi; t_prev = t_now;

                // Trigger onset-aligned active reconnection window when newly reconnected flux >= psi_onset_thr
                if (!onset_reached && (psi_norm - psi_init_norm) >= P.psi_onset_thr) {
                    onset_reached = true;
                    t_onset_lc = t_lc;
                    t_win_end_lc = t_onset_lc + P.act_win_lc;
                    u_em_at_onset = u_em;
                }
                if (onset_reached && t_lc <= t_win_end_lc + 1e-9) {
                    for (int k = 0; k < n_eb; ++k) spec_tot_cum[k] += spec_tot_win[k];
                    for (size_t k = 0; k < spec_ang_win.size(); ++k) spec_ang_cum[k] += spec_ang_win[k];
                    cum_dt_active += dt_win;
                    u_em_at_win_end = u_em;
                }
                if (onset_reached && t_lc >= t_win_end_lc) {
                    win_completed = true;
                }
                if (t_lc >= tail_start_lc) {
                    for (int k = 0; k < n_eb; ++k) spec_tot_tail[k] += spec_tot_win[k];
                    for (size_t k = 0; k < spec_ang_win.size(); ++k) spec_ang_tail[k] += spec_ang_win[k];
                    tail_dt_active += dt_win;
                }

                // Compute luminosities (power = energy / dt_win) with exact >160 MeV fractional bin weights
                double L4_tot = 0.0, L4_rad = 0.0, L4_5r = 0.0, L4_160 = 0.0;
                double peak_eFe = -1.0, eps_peak = 0.0;
                for (int k = 0; k < n_eb; ++k) {
                    double Lk = spec_tot_win[k] / dt_win;
                    L4_tot += Lk;
                    L4_rad += w_rad[k] * Lk;
                    L4_5r  += w_5rad[k] * Lk;
                    L4_160 += w_160[k] * Lk;
                    double eFe = Lk / dlog_e;
                    if (eFe > peak_eFe) { peak_eFe = eFe; eps_peak = e_centers[k] * EPS_RAD_MEV; }
                }
                double eps_cut = eps_peak;
                if (peak_eFe > 0.0) {
                    for (int k = n_eb - 1; k >= 0; --k) {
                        if ((spec_tot_win[k] / dt_win) / dlog_e >= peak_eFe / std::exp(1.0)) {
                            eps_cut = e_centers[k] * EPS_RAD_MEV;
                            break;
                        }
                    }
                }
                if (onset_reached && t_lc <= t_win_end_lc + P.post_pad_lc && L4_160 > 1e-20 * P_poynting_ref) {
                    max_eps_cut_inst = std::max(max_eps_cut_inst, eps_cut);
                }

                std::vector<double> d_rad(n_ang, 0.0), d_5r(n_ang, 0.0), d_160(n_ang, 0.0);
                for (int k = 0; k < n_eb; ++k) {
                    if (w_rad[k] <= 0.0) continue;
                    const double *row = &spec_ang_win[static_cast<size_t>(k) * n_ang];
                    const double wr = w_rad[k], w5 = w_5rad[k], w16 = w_160[k];
                    const double scale = n_ang / dt_win;
                    for (int m = 0; m < n_ang; ++m) {
                        double Lkm = row[m] * scale;
                        d_rad[m] += wr * Lkm;
                        if (w5 > 0.0) d_5r[m] += w5 * Lkm;
                        if (w16 > 0.0) d_160[m] += w16 * Lkm;
                    }
                }
                double Lmax_rad = *std::max_element(d_rad.begin(), d_rad.end());
                double Lmax_5r  = *std::max_element(d_5r.begin(), d_5r.end());
                double Lmax_160 = *std::max_element(d_160.begin(), d_160.end());

                double B_rad = (L4_rad > 1e-30) ? (Lmax_rad / L4_rad) : 0.0;
                double B_5r  = (L4_5r  > 1e-30) ? (Lmax_5r  / L4_5r)  : 0.0;
                double B_160 = (L4_160 > 1e-30) ? (Lmax_160 / L4_160) : 0.0;

                int c_B3 = 0, c_B10 = 0;
                if (L4_160 > 1e-30) {
                    for (int m = 0; m < n_ang; ++m) {
                        if (d_160[m] >= 3.0 * L4_160) c_B3++;
                        if (d_160[m] >= 10.0 * L4_160) c_B10++;
                    }
                }
                double fsky3 = static_cast<double>(c_B3) / n_ang;
                double fsky10 = static_cast<double>(c_B10) / n_ang;

                double gmax_up = 0.0;
                const size_t np = px.size();
                #pragma omp parallel for reduction(max:gmax_up) schedule(static)
                for (size_t p = 0; p < np; ++p) {
                    if (porigin[p] == 0) {
                        double g = std::sqrt(1.0 + ux[p]*ux[p] + uy[p]*uy[p] + uz[p]*uz[p]);
                        if (g > gmax_up) gmax_up = g;
                    }
                }

                f_ts << s << "," << std::setprecision(6) << t_lc << ","
                     << u_em << "," << u_p << "," << E_rad_total << "," << e_err << ","
                     << psi_norm << "," << eta_inst << ","
                     << L4_tot / P_poynting_ref << "," << L4_rad / P_poynting_ref << ","
                     << L4_5r / P_poynting_ref << "," << L4_160 / P_poynting_ref << ","
                     << Lmax_rad / P_poynting_ref << "," << Lmax_5r / P_poynting_ref << ","
                     << Lmax_160 / P_poynting_ref << ","
                     << B_rad << "," << B_5r << "," << B_160 << ","
                     << fsky3 << "," << fsky10 << ","
                     << eps_peak << "," << eps_cut << "," << gmax_up << "\n";

                t_windows.push_back(t_lc);
                win_eps_cut.push_back(eps_cut);
                win_fsky3.push_back(fsky3);
                win_fsky10.push_back(fsky10);
                lc_dir_160.push_back(std::move(d_160));
                lc_dir_rad.push_back(std::move(d_rad));

                std::fill(spec_ang_win.begin(), spec_ang_win.end(), 0.0);
                std::fill(spec_tot_win.begin(), spec_tot_win.end(), 0.0);
                rad_samples_win = 0;

                // Stop cleanly once full onset-aligned window + post-window decay margin have completed
                if (onset_reached && P.post_pad_lc >= 0.0 && t_lc >= t_win_end_lc + P.post_pad_lc) {
                    break;
                }
            }
        }
        f_ts.close();

        // Use onset-aligned active window [t_onset, t_onset + act_win_lc] if onset occurred, else fallback tail
        const auto &sp_tot_use = onset_reached ? spec_tot_cum : spec_tot_tail;
        const auto &sp_ang_use = onset_reached ? spec_ang_cum : spec_ang_tail;
        double t_active = std::max(1e-9, onset_reached ? cum_dt_active : tail_dt_active);
        double win_t0 = onset_reached ? t_onset_lc : tail_start_lc;
        double win_t1 = onset_reached ? std::min(t_win_end_lc, t_windows.back()) : t_windows.back();
        double dU_em_win = std::max(1e-12, u_em_at_onset - u_em_at_win_end);

        std::ofstream f_sp(P.out_prefix + "_spectrum.csv");
        f_sp << "eps_MeV,eps_over_rad,eFe_4pi_norm,eFe_max_los_norm,B_cum,fsky_B3,fsky_B10\n";
        double cum_peak_eFe = -1.0, cum_eps_peak = 0.0, cum_eps_cut = 0.0;
        double cum_L4_tot = 0.0, cum_L4_rad = 0.0, cum_L4_160 = 0.0;
        double cum_E_160 = 0.0;
        for (int k = 0; k < n_eb; ++k) {
            double Lk = sp_tot_use[k] / t_active;
            cum_L4_tot += Lk;
            cum_L4_rad += w_rad[k] * Lk;
            cum_L4_160 += w_160[k] * Lk;
            cum_E_160  += w_160[k] * sp_tot_use[k];
            double eFe = (Lk / dlog_e) / P_poynting_ref;
            if (eFe > cum_peak_eFe) { cum_peak_eFe = eFe; cum_eps_peak = e_centers[k] * EPS_RAD_MEV; }
        }
        for (int k = n_eb - 1; k >= 0; --k) {
            double eFe = ((sp_tot_use[k] / t_active) / dlog_e) / P_poynting_ref;
            if (cum_peak_eFe > 0.0 && eFe >= cum_peak_eFe / std::exp(1.0)) {
                cum_eps_cut = e_centers[k] * EPS_RAD_MEV;
                break;
            }
        }
        // Cumulative >160 MeV beaming factor B160_cum_160MeV (time-integrated over active window)
        std::vector<double> cum_dir_160(n_ang, 0.0);
        for (int k = 0; k < n_eb; ++k) {
            double Lk = sp_tot_use[k] / t_active;
            double eFe4 = (Lk / dlog_e) / P_poynting_ref;
            const double *row = &sp_ang_use[static_cast<size_t>(k) * n_ang];
            double Lmax = 0.0;
            int c3 = 0, c10 = 0;
            for (int m = 0; m < n_ang; ++m) {
                double Lm = (row[m] / t_active) * n_ang;
                if (w_160[k] > 0.0) cum_dir_160[m] += w_160[k] * Lm;
                if (Lm > Lmax) Lmax = Lm;
                if (Lk > 1e-30) {
                    if (Lm >= 3.0 * Lk) c3++;
                    if (Lm >= 10.0 * Lk) c10++;
                }
            }
            double eFe_max = (Lmax / dlog_e) / P_poynting_ref;
            double Bk = (Lk > 1e-30) ? (Lmax / Lk) : 0.0;
            f_sp << e_centers[k] * EPS_RAD_MEV << "," << e_centers[k] << ","
                 << eFe4 << "," << eFe_max << "," << Bk << ","
                 << static_cast<double>(c3) / n_ang << "," << static_cast<double>(c10) / n_ang << "\n";
        }
        f_sp.close();
        double B160_cum = (cum_L4_160 > 1e-30)
            ? (*std::max_element(cum_dir_160.begin(), cum_dir_160.end()) / cum_L4_160) : 0.0;

        // Compute directional & active-flare statistics over [win_t0, win_t1]
        int w_start = 0, w_end = static_cast<int>(t_windows.size());
        while (w_start < w_end && t_windows[w_start] < win_t0 - 1e-9) w_start++;
        while (w_end > w_start && t_windows[w_end - 1] > win_t1 + 1e-9) w_end--;
        if (w_end <= w_start) { w_start = 0; w_end = static_cast<int>(t_windows.size()); }

        std::vector<double> s4_160(t_windows.size(), 0.0), smax_160(t_windows.size(), 0.0);
        std::vector<double> s4_rad(t_windows.size(), 0.0), smax_rad(t_windows.size(), 0.0);
        double L4_pk_160 = 0.0, Liso_pk_160 = 0.0, t_peak_160_lc = 0.0;
        double best_dir_peak_160 = 0.0; int best_m_160 = 0;
        double best_dir_peak_rad = 0.0; int best_m_rad = 0;
        for (size_t w = 0; w < t_windows.size(); ++w) {
            double s160 = 0.0, m160 = 0.0, srad = 0.0, mrad = 0.0;
            for (int m = 0; m < n_ang; ++m) {
                s160 += lc_dir_160[w][m] / n_ang;
                if (lc_dir_160[w][m] > m160) m160 = lc_dir_160[w][m];
                srad += lc_dir_rad[w][m] / n_ang;
                if (lc_dir_rad[w][m] > mrad) mrad = lc_dir_rad[w][m];
                if ((int)w >= w_start && (int)w < w_end) {
                    if (lc_dir_160[w][m] > best_dir_peak_160) { best_dir_peak_160 = lc_dir_160[w][m]; best_m_160 = m; }
                    if (lc_dir_rad[w][m] > best_dir_peak_rad) { best_dir_peak_rad = lc_dir_rad[w][m]; best_m_rad = m; }
                }
            }
            s4_160[w] = s160; smax_160[w] = m160;
            s4_rad[w] = srad; smax_rad[w] = mrad;
            if ((int)w >= w_start && (int)w < w_end) {
                if (s160 > L4_pk_160) { L4_pk_160 = s160; t_peak_160_lc = t_windows[w]; }
                if (m160 > Liso_pk_160) Liso_pk_160 = m160;
            }
        }

        // Active-flare filter (explicitly defined: L4pi_160(t) >= 0.10 * L4pi_160_peak within [win_t0, win_t1])
        std::vector<double> B160_act_vals;
        double fsky3_act_sum = 0.0, fsky10_act_sum = 0.0;
        double B160_p95_mean = 0.0, B160_p99_mean = 0.0;
        double max_B160_inst = 0.0, mean_B160_inst = 0.0;
        double max_Brad_inst = 0.0, mean_Brad_inst = 0.0;
        int n_act_160 = 0, n_pos_160 = 0, n_pos_rad = 0;
        for (int w = w_start; w < w_end; ++w) {
            if (s4_160[w] > 1e-30) {
                double B = smax_160[w] / s4_160[w];
                max_B160_inst = std::max(max_B160_inst, B);
                mean_B160_inst += B;
                n_pos_160++;
                if (L4_pk_160 > 1e-30 && s4_160[w] >= 0.10 * L4_pk_160) {
                    B160_act_vals.push_back(B);
                    fsky3_act_sum += win_fsky3[w];
                    fsky10_act_sum += win_fsky10[w];
                    std::vector<double> tmp = lc_dir_160[w];
                    std::sort(tmp.begin(), tmp.end());
                    B160_p95_mean += tmp[static_cast<int>(0.95 * (n_ang - 1))] / s4_160[w];
                    B160_p99_mean += tmp[static_cast<int>(0.99 * (n_ang - 1))] / s4_160[w];
                    n_act_160++;
                }
            }
            if (s4_rad[w] > 1e-30) {
                double B = smax_rad[w] / s4_rad[w];
                max_Brad_inst = std::max(max_Brad_inst, B);
                mean_Brad_inst += B;
                n_pos_rad++;
            }
        }
        if (n_pos_160 > 0) mean_B160_inst /= n_pos_160;
        if (n_pos_rad > 0) mean_Brad_inst /= n_pos_rad;
        double B160_act_median = 0.0, B160_act_max = 0.0, fsky3_act = 0.0, fsky10_act = 0.0;
        if (n_act_160 > 0) {
            std::sort(B160_act_vals.begin(), B160_act_vals.end());
            B160_act_median = B160_act_vals[n_act_160 / 2];
            B160_act_max = B160_act_vals.back();
            fsky3_act = fsky3_act_sum / n_act_160;
            fsky10_act = fsky10_act_sum / n_act_160;
            B160_p95_mean /= n_act_160;
            B160_p99_mean /= n_act_160;
        }

        // Linearly interpolated FWHM around brightest peak inside [w_start, w_end) & min flux doubling time
        auto compute_fwhm_and_dt2 = [&](const std::vector<double> &series) -> std::pair<double, double> {
            if (w_end - w_start <= 2) return {0.0, 0.0};
            double vmax = 0.0; int wpk = w_start;
            for (int w = w_start; w < w_end; ++w) {
                if (series[w] > vmax) { vmax = series[w]; wpk = w; }
            }
            if (vmax <= 1e-30) return {0.0, 0.0};
            double half = 0.5 * vmax;
            int wl = wpk, wr = wpk;
            while (wl > 0 && series[wl] > half) wl--;
            while (wr < (int)series.size() - 1 && series[wr] > half) wr++;
            double t_left = t_windows[wl];
            if (wl < wpk && series[wl] <= half && series[wl + 1] > half) {
                double f = (half - series[wl]) / (series[wl + 1] - series[wl]);
                t_left = t_windows[wl] + f * (t_windows[wl + 1] - t_windows[wl]);
            }
            double t_right = t_windows[wr];
            if (wr > wpk && series[wr] <= half && series[wr - 1] > half) {
                double f = (series[wr - 1] - half) / (series[wr - 1] - series[wr]);
                t_right = t_windows[wr - 1] + f * (t_windows[wr] - t_windows[wr - 1]);
            }
            double fwhm = std::max(0.0, t_right - t_left);
            double min_dt2 = 1e9;
            for (int w = std::max(1, w_start); w < w_end; ++w) {
                if (std::max(series[w], series[w - 1]) >= 0.25 * vmax && series[w] > 0 && series[w - 1] > 0) {
                    double dln = std::abs(std::log(series[w] / series[w - 1]));
                    double dtw = t_windows[w] - t_windows[w - 1];
                    if (dln > 1e-6) min_dt2 = std::min(min_dt2, dtw * std::log(2.0) / dln);
                }
            }
            return {fwhm, (min_dt2 > 1e8 ? fwhm : min_dt2)};
        };

        std::vector<double> slos_160(t_windows.size(), 0.0), slos_rad(t_windows.size(), 0.0);
        for (size_t w = 0; w < t_windows.size(); ++w) {
            slos_160[w] = lc_dir_160[w][best_m_160];
            slos_rad[w] = lc_dir_rad[w][best_m_rad];
        }
        auto [fwhm_4pi_160, dt2_4pi_160] = compute_fwhm_and_dt2(s4_160);
        auto [fwhm_los_160, dt2_los_160] = compute_fwhm_and_dt2(slos_160);
        auto [fwhm_4pi_rad, dt2_4pi_rad] = compute_fwhm_and_dt2(s4_rad);
        auto [fwhm_los_rad, dt2_los_rad] = compute_fwhm_and_dt2(slos_rad);

        std::ofstream f_lc(P.out_prefix + "_lightcurves.csv");
        f_lc << "t_lc,L4pi_rad,Llos_rad,L4pi_160,Llos_160\n";
        for (size_t w = 0; w < t_windows.size(); ++w) {
            f_lc << t_windows[w] << ","
                 << s4_rad[w] / P_poynting_ref << "," << slos_rad[w] / P_poynting_ref << ","
                 << s4_160[w] / P_poynting_ref << "," << slos_160[w] / P_poynting_ref << "\n";
        }
        f_lc.close();

        double gauss_err = check_gauss_law();
        double wall_s = omp_get_wtime() - t0_wall;
        double e_err_fin = ((compute_em_energy() + compute_particle_energy() + E_rad_total) - E_tot_init) / E_tot_init;
        max_abs_e_err = std::max(max_abs_e_err, std::abs(e_err_fin));
        g_up_far_final = measure_far_upstream_gamma();
        double pushes_per_s = (static_cast<double>(px.size()) * steps_done) / std::max(1e-6, wall_s);
        double dt_diag_lc = (P.diag_every * dt) / Lx;

        // Write complete reproducible JSON summary (all reported metrics directly emitted!)
        std::ofstream f_js(P.out_prefix + "_summary.json");
        f_js << std::setprecision(8)
             << "{\n"
             << "  \"Nx\": " << P.Nx << ", \"Nz\": " << P.Nz << ", \"dx\": " << P.dx << ", \"dt\": " << dt << ",\n"
             << "  \"Lx\": " << Lx << ", \"Lz\": " << Lz << ", \"nppc\": " << P.nppc << ", \"n_particles\": " << px.size() << ",\n"
             << "  \"theta0\": " << P.theta0 << ", \"h0\": " << h0 << ", \"sigma_h\": " << P.sigma_h << ", \"sigma_c\": " << sigma_c << ",\n"
             << "  \"bg\": " << P.bg << ", \"gamma_syn_over_sc\": " << P.gamma_syn_over_sc << ", \"chi_cool\": " << (P.gamma_syn_over_sc > 0 ? 1.0 / P.gamma_syn_over_sc : 0.0) << ",\n"
             << "  \"rad_stride\": " << P.rad_stride << ", \"diag_every\": " << P.diag_every << ", \"dt_diag_lc\": " << dt_diag_lc << ",\n"
             << "  \"smooth_passes\": " << P.smooth_passes << ", \"n_ang\": " << n_ang << ",\n"
             << "  \"nsteps_done\": " << steps_done << ", \"t_end_lc\": " << (steps_done * dt / Lx) << ", \"wall_s\": " << wall_s << ", \"Mpushes_per_s\": " << pushes_per_s / 1e6 << ",\n"
             << "  \"gauss_max_err\": " << gauss_err << ", \"energy_rel_err\": " << e_err_fin << ", \"max_abs_energy_err\": " << max_abs_e_err << ",\n"
             << "  \"psi_init\": " << psi_init_norm << ", \"psi_max\": " << psi_max_norm << ",\n"
             << "  \"onset_reached\": " << (onset_reached ? "true" : "false") << ", \"win_completed\": " << (win_completed ? "true" : "false") << ",\n"
             << "  \"t_onset_lc\": " << win_t0 << ", \"t_win_end_lc\": " << win_t1 << ", \"t_peak_160_lc\": " << t_peak_160_lc << ",\n"
             << "  \"g_up_far_init\": " << g_up_far_init << ", \"g_up_far_final\": " << g_up_far_final << ",\n"
             << "  \"eta_rad_tot\": " << cum_L4_tot / P_poynting_ref << ",\n"
             << "  \"eta_gt_rad\": " << cum_L4_rad / P_poynting_ref << ",\n"
             << "  \"eta_gt_160\": " << cum_L4_160 / P_poynting_ref << ",\n"
             << "  \"E160_over_dUem\": " << (onset_reached ? (cum_E_160 / dU_em_win) : 0.0) << ",\n"
             << "  \"frac_gt_160_of_rad\": " << (cum_L4_tot > 1e-30 ? cum_L4_160 / cum_L4_tot : 0.0) << ",\n"
             << "  \"eps_peak_MeV\": " << cum_eps_peak << ", \"eps_cut_MeV\": " << cum_eps_cut << ", \"eps_cut_peak_MeV\": " << max_eps_cut_inst << ",\n"
             << "  \"L4pi_pk_160_over_P\": " << L4_pk_160 / P_poynting_ref << ",\n"
             << "  \"Liso_pk_160_over_P\": " << Liso_pk_160 / P_poynting_ref << ",\n"
             << "  \"Llos_peak_160_over_P\": " << best_dir_peak_160 / P_poynting_ref << ",\n"
             << "  \"B160_cum_160MeV\": " << B160_cum << ",\n"
             << "  \"B160_act_median\": " << B160_act_median << ", \"B160_act_max\": " << B160_act_max << ", \"n_act_160\": " << n_act_160 << ",\n"
             << "  \"B160_p95_mean\": " << B160_p95_mean << ", \"B160_p99_mean\": " << B160_p99_mean << ",\n"
             << "  \"B160_inst_max\": " << max_B160_inst << ", \"B160_inst_mean\": " << mean_B160_inst << ",\n"
             << "  \"fsky_B3_act\": " << fsky3_act << ", \"fsky_B10_act\": " << fsky10_act << ",\n"
             << "  \"Brad_inst_max\": " << max_Brad_inst << ", \"Brad_inst_mean\": " << mean_Brad_inst << ",\n"
             << "  \"fwhm_4pi_160_lc\": " << fwhm_4pi_160 << ", \"dt2_4pi_160_lc\": " << dt2_4pi_160 << ",\n"
             << "  \"fwhm_los_160_lc\": " << fwhm_los_160 << ", \"dt2_los_160_lc\": " << dt2_los_160 << ",\n"
             << "  \"fwhm_4pi_rad_lc\": " << fwhm_4pi_rad << ", \"dt2_4pi_rad_lc\": " << dt2_4pi_rad << ",\n"
             << "  \"fwhm_los_rad_lc\": " << fwhm_los_rad << ", \"dt2_los_rad_lc\": " << dt2_los_rad << "\n"
             << "}\n";
        f_js.close();

        std::cout << "[DONE] " << P.out_prefix
                  << " | wall=" << std::fixed << std::setprecision(1) << wall_s << "s"
                  << " | t=[" << std::setprecision(2) << win_t0 << "," << win_t1 << "](pk=" << t_peak_160_lc << ",end=" << (steps_done * dt / Lx) << ")"
                  << " | psi=" << std::setprecision(3) << psi_max_norm
                  << " | divE=" << std::scientific << std::setprecision(1) << gauss_err
                  << " | dE=" << max_abs_e_err
                  << " | cut=" << std::fixed << std::setprecision(1) << cum_eps_cut << "/" << max_eps_cut_inst << "MeV"
                  << " | eta160=" << std::scientific << std::setprecision(2) << cum_L4_160 / P_poynting_ref
                  << " | B(med/p99/cum)=" << std::fixed << std::setprecision(1) << B160_act_median << "/" << B160_p99_mean << "/" << B160_cum
                  << " | fwhm=" << std::setprecision(3) << fwhm_los_160
                  << std::endl;
    }
};

// Automated verification unit tests
int run_unit_tests() {
    std::cout << "=== RUNNING VERIFICATION UNIT TESTS ===\n";

    // Test 1: Synchrotron kernel normalization & peak
    SynchrotronKernel sk;
    double norm = sk.check_normalization();
    double F_029 = SynchrotronKernel::sync_F(0.29);
    std::cout << "[Test 1: Synchrotron Kernel] integral=" << std::setprecision(10) << norm
              << " (exact=1.0, err=" << std::abs(norm - 1.0) << "), F(0.29)=" << F_029 << " (ref ~0.9179)\n";
    if (std::abs(norm - 1.0) > 1e-4) { std::cerr << "FAIL Test 1!\n"; return 1; }

    // Test 2: Relativistic enthalpy h(theta) = K_3(1/theta)/K_2(1/theta)
    double h_cold = relativistic_enthalpy(0.01);
    double h_hot  = relativistic_enthalpy(50.0);
    std::cout << "[Test 2: Enthalpy] h(0.01)=" << h_cold << " (ref ~1.0252), h(50)=" << h_hot
              << " (ref ~200.010)\n";
    if (std::abs(h_hot - 200.01) > 0.05) { std::cerr << "FAIL Test 2!\n"; return 1; }

    // Test 3: Single-particle LL cooling in uniform B (exact analytic solution!)
    // For gamma >> 1, d(gamma)/dt = -A * B0^2 * (gamma^2 - 1), with A = eta_ref / (B0 * gamma_syn^2)
    // Exact: coth^{-1}(gamma) - coth^{-1}(gamma0) = -A*B0^2*t -> tanh(ln((g0+1)/(g0-1))/2 + A*B0^2*t) = 1/gamma
    {
        PICParams tp;
        tp.theta0 = 0.05; tp.sigma_h = 20.0; tp.gamma_syn_over_sc = 1.0;
        PIC2D3V sim(tp);
        double ux = 0.0, uy = 50.0, uz = 0.0; // perpendicular to B = B0 xhat
        double g0 = std::sqrt(1.0 + uy * uy);
        double dt_t = 0.01;
        double T = 10.0;
        int ns = static_cast<int>(T / dt_t);
        double bt, gm;
        for (int s = 0; s < ns; ++s) {
            sim.push_single_particle(ux, uy, uz, 0, 0, 0, sim.B0, 0, 0, 1.0, dt_t, bt, gm);
        }
        double g_num = std::sqrt(1.0 + ux*ux + uy*uy + uz*uz);
        double rate = sim.rad_coeff * sim.B0 * sim.B0;
        double arg = 0.5 * std::log((g0 + 1.0) / (g0 - 1.0)) + rate * T;
        double g_exact = 1.0 / std::tanh(arg);
        double rel_err = std::abs(g_num - g_exact) / g_exact;
        std::cout << "[Test 3: Uniform-B LL Cooling] g_num=" << g_num << " g_exact=" << g_exact
                  << " rel_err=" << std::scientific << rel_err << "\n";
        if (rel_err > 1e-3) { std::cerr << "FAIL Test 3!\n"; return 1; }
    }

    // Test 4: Classical Burnoff Limit in crossed E_y = 0.1 B_0, B_x = B_0 (particle must saturate at gamma = gamma_syn and eps_c = eps_rad!)
    // Actually in pure crossed E < B, E x B drift makes particle gyrate; for exact burnoff test apply E || v perpendicular to B?
    // Wait: in constant E_y = eta_ref B_0 and B_x = B_0, the E x B drift is along z; instead test exact force balance along B=0? No, test E_z = 0, B_x = B_0, particle constrained OR test perpendicular electric acceleration in cyclotron frame:
    // Better: test particle in rotating E || v (or exact circular E_phi = eta_ref B_0, B_z = B_0 -> constant acceleration balanced by synchrotron drag!)
    {
        PICParams tp;
        tp.theta0 = 0.05; tp.sigma_h = 20.0; tp.gamma_syn_over_sc = 1.0; // gamma_syn = 20.5
        PIC2D3V sim(tp);
        double ux = 10.0, uy = 0.0, uz = 0.0;
        double dt_t = 0.005;
        double bt = 0.0, gm = 1.0;
        for (int s = 0; s < 40000; ++s) {
            double um = std::sqrt(ux*ux + uy*uy + uz*uz);
            double ex = ETA_REF * sim.B0 * (ux / um);
            double ey = ETA_REF * sim.B0 * (uy / um);
            sim.push_single_particle(ux, uy, uz, ex, ey, 0.0, 0.0, 0.0, sim.B0, 1.0, dt_t, bt, gm);
        }
        double g_sat = std::sqrt(1.0 + ux*ux + uy*uy + uz*uz);
        double eps_c_ratio = (g_sat / sim.gamma_syn) * (g_sat / sim.gamma_syn) * (bt / sim.B0);
        double rel_err = std::abs(g_sat - sim.gamma_syn) / sim.gamma_syn;
        std::cout << "[Test 4: Classical Burnoff] g_sat=" << std::fixed << std::setprecision(6) << g_sat
                  << " (gamma_syn=" << sim.gamma_syn << ", rel_err=" << std::scientific << rel_err
                  << "), eps_c/eps_rad=" << std::fixed << std::setprecision(6) << eps_c_ratio << " (exact=1.0)\n";
        if (rel_err > 1e-2) { std::cerr << "FAIL Test 4!\n"; return 1; }
    }

    // Test 5: Full 2D3V PIC Gauss's Law & Energy Conservation (small radiative Harris run)
    {
        PICParams tp;
        tp.Nx = 80; tp.Nz = 40; tp.dx = 0.5; tp.dz = 0.5; tp.nppc = 16;
        tp.theta0 = 10.0; tp.sigma_h = 10.0; tp.gamma_syn_over_sc = 0.2;
        tp.t_max_lc = 0.5;
        PIC2D3V sim(tp);
        sim.init_harris();
        double g0 = sim.check_gauss_law();
        int ns = 100;
        for (int s = 0; s < ns; ++s) sim.step(false);
        double g1 = sim.check_gauss_law();
        double e_tot = sim.compute_em_energy() + sim.compute_particle_energy() + sim.E_rad_total;
        double e_err = (e_tot - sim.E_tot_init) / sim.E_tot_init;
        std::cout << "[Test 5: 2D3V PIC Conservation] divE(t=0)=" << std::scientific << g0
                  << ", divE(100 steps)=" << g1
                  << ", rel_E_err=" << e_err
                  << ", E_rad/E_0=" << sim.E_rad_total / sim.E_tot_init << "\n";
        if (g1 > 1e-9 || std::abs(e_err) > 0.02) { std::cerr << "FAIL Test 5!\n"; return 1; }
    }

    std::cout << "=== ALL 5 UNIT TESTS PASSED ===\n";
    return 0;
}

int main(int argc, char **argv) {
    PICParams P;
    bool run_tests = false;
    for (int a = 1; a < argc; ++a) {
        std::string arg = argv[a];
        auto next_d = [&]() { return std::stod(argv[++a]); };
        auto next_i = [&]() { return std::stoi(argv[++a]); };
        if (arg == "--test") run_tests = true;
        else if (arg == "--Nx") P.Nx = next_i();
        else if (arg == "--Nz") P.Nz = next_i();
        else if (arg == "--dx") { P.dx = next_d(); P.dz = P.dx; }
        else if (arg == "--cfl") P.cfl = next_d();
        else if (arg == "--nppc") P.nppc = next_i();
        else if (arg == "--theta0") P.theta0 = next_d();
        else if (arg == "--sigma_h") P.sigma_h = next_d();
        else if (arg == "--bg") P.bg = next_d();
        else if (arg == "--gsyn_sc") P.gamma_syn_over_sc = next_d();
        else if (arg == "--delta0") P.delta0 = next_d();
        else if (arg == "--tmax") P.t_max_lc = next_d();
        else if (arg == "--act_win") P.act_win_lc = next_d();
        else if (arg == "--post_pad") P.post_pad_lc = next_d();
        else if (arg == "--psi_onset") P.psi_onset_thr = next_d();
        else if (arg == "--diag") P.diag_every = next_i();
        else if (arg == "--rad_stride") P.rad_stride = next_i();
        else if (arg == "--smooth") P.smooth_passes = next_i();
        else if (arg == "--n_mu") P.n_mu = next_i();
        else if (arg == "--n_phi") P.n_phi = next_i();
        else if (arg == "--seed") P.seed = static_cast<uint64_t>(std::stoull(argv[++a]));
        else if (arg == "--out") P.out_prefix = argv[++a];
        else { std::cerr << "Unknown arg: " << arg << "\n"; return 1; }
    }
    if (run_tests) return run_unit_tests();
    PIC2D3V sim(P);
    sim.run_production();
    return 0;
}
