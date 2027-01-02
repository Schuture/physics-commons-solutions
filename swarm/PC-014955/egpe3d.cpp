// Fast, high-precision 3D extended Gross-Pitaevskii (eGPE) solver for doubly microwave-shielded
// dipolar molecular Bose-Einstein condensates (NaCs / general non-axisymmetric DDI).
//
// Features:
//  - Exact 2x-zero-padded Ewald-split free-space dipolar convolution (zero truncation, zero aliasing)
//    for arbitrary (a_d0, a_d2) and arbitrary anisotropic boxes (Lx, Ly, Lz).
//  - Optional finite-range shielding-core UV cutoff Theta(r - r_core) on V_dd(r).
//  - Both conventional Re[Q5] and Kwak et al. (2608.19180) real-valued cutoff Q5' LHY terms,
//    plus optional custom tabulated core-regularized LHY mu_QF(n).
//  - Preconditioned Nonlinear Conjugate Gradient (PCG) with Sobolev kinetic preconditioner +
//    exact energy line search on the L2 sphere (Antoine, Levitt, Tang JCP 2017).
//  - Strang split-step real-time propagator for dynamical ellipticity ramps xi(t) and TOF expansion.
//  - Built-in diagnostics: total/kinetic/trap/contact/dipolar/LHY energies, chemical potential,
//    virial & residual checks, RMS widths, peak density, droplet detection, density contrast C,
//    1D & 3D Leggett superfluid bounds, exact linear-response phase-twist superfluid fraction f_s^twist,
//    and exact NCRI rotational superfluid fraction f_s^{rot,z}.
//
// Compile:
//   g++ -O3 -march=native egpe3d.cpp /usr/lib/x86_64-linux-gnu/libfftw3.so.3 -lm -o egpe3d

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include <complex>
#include <chrono>
#include <fstream>
#include <sstream>
#include <iostream>

extern "C" {
typedef double fftw_complex[2];
typedef struct fftw_plan_s *fftw_plan;
fftw_plan fftw_plan_dft_r2c_3d(int n0, int n1, int n2, double *in, fftw_complex *out, unsigned flags);
fftw_plan fftw_plan_dft_c2r_3d(int n0, int n1, int n2, fftw_complex *in, double *out, unsigned flags);
fftw_plan fftw_plan_dft_3d(int n0, int n1, int n2, fftw_complex *in, fftw_complex *out, int sign, unsigned flags);
void fftw_execute(const fftw_plan p);
void fftw_destroy_plan(fftw_plan p);
void* fftw_malloc(size_t n);
void fftw_free(void *p);
}

static constexpr unsigned FFTW_ESTIMATE_FLAG = 64;
static constexpr double PI = 3.14159265358979323846;

// Physical constants (CODATA 2018)
static constexpr double HBAR = 1.054571817e-34;
static constexpr double AMU  = 1.66053906660e-27;
static constexpr double A0   = 5.29177210903e-11;
static constexpr double KB   = 1.380649e-23;

struct Params {
    // Grid & box (in length unit L0)
    int Nx = 96, Ny = 64, Nz = 48;
    double Lx = 24.0, Ly = 14.0, Lz = 10.0;

    // Physical vs dimensionless units
    // If physical=1: L0 = 1 um, mass = mass_amu * AMU, trap freqs in Hz, a_s/a_d0/a_d2/r_core in a0.
    // If physical=0 (dimensionless, e.g. Baillie units hbar=m=a_s=1):
    //   wx, wy, wz directly dimensionless trap freqs; as_val, ad0_val, ad2_val, r_core directly in L0.
    int physical = 1;
    double mass_amu = 155.89;
    double N = 1200.0;
    double fx = 15.0, fy = 27.0, fz = 53.0; // Hz if physical=1, else dimensionless omega_i
    double as_val = 1535.4;    // a0 if physical=1, else L0
    double ad0_val = 0.0;      // a0 if physical=1, else L0
    double ad2_val = 5550.0;   // a0 if physical=1, else L0
    double r_core = 0.0;       // a0 if physical=1, else L0 (0 = zero-range dipolar)
    int lhy_mode = 0;          // 0 = Re[Q5], 1 = Kwak Q5', 2 = no LHY (GPE), 3 = custom gamma_QF override, 4 = tabulated core-LHY
    double gamma_qf_override = -1.0; // used if lhy_mode == 3 (in code units)
    std::string lhy_table = "";      // used if lhy_mode == 4: columns eta_c Q5_core
    double g2_eff = 0.0;       // optional finite-range gradient energy +0.5*g2_eff*int |grad n|^2 (code units)

    // Initialization & optimization
    std::string init_type = "gas"; // gas, droplet, array2, array3, array4, array5, array6, file
    std::string init_file = "";
    double init_sx = 2.0, init_sy = 1.5, init_sz = 1.0;
    double init_sep = 2.5; // droplet spacing along x for arrayK seeds
    double init_mod_amp = 0.5;
    int max_iter = 1500;
    double tol_res = 1e-7;
    double tol_dE = 1e-11;
    int strict_tol = 0; // 1 = enforce ev.res_norm < tol_res strictly (no 50*tol_res/stale early exit)
    int nonneg = 0;     // 1 = escape macroscopic sign-changing nodal states via |psi| restart

    // Mode: ground (PCG minimization), newton (Newton-GMRES stationary solver), ramp (real-time xi ramp), tof (real-time TOF expansion)
    std::string mode = "ground";
    int compute_stability = 0;   // 1 = compute exact lowest eigenvalues of L_+ on psi^perp
    int newton_max_iter = 35;
    int gmres_dim = 50;
    int sym_even = 0;            // 1 = enforce x,y,z reflection symmetry during optimization/newton
    // For ramp/tof
    double t_total_ms = 20.0;
    int n_steps = 400;
    std::string ramp_table = ""; // file with columns: t_ms as_a0 ad0_a0 ad2_a0 Q5_val
    int tof_release = 0;         // 1 = turn off trap during real-time evolution
    double noise_amp = 0.0;
    int seed = 42;

    // Output
    std::string out_json = "";
    std::string save_psi = "";
    std::string save_proj = "";
    int compute_sf = 1;
    int verbose = 1;
};

// Compute Q5(eps0_tilde, eps2_tilde) via accurate Gauss-Legendre x uniform quadrature
static void compute_Q5(double eps0, double eps2, double &reQ5, double &imQ5, double &Q5p) {
    // 128-point midpoint/Gauss-Legendre in u=cos(theta) in [0,1] (even in u) and phi in [0, pi/2] (4-fold symmetry)
    const int Nu = 128, Np = 128;
    // Simple composite Gauss-Legendre or Simpson is overkill; use exact 2D midpoint on [0,1] x [0, pi/2]
    // Even better: Gauss-Legendre nodes via Newton on Legendre P_Nu on [-1,1]
    static std::vector<double> gl_x, gl_w;
    if (gl_x.empty()) {
        gl_x.resize(Nu); gl_w.resize(Nu);
        for (int i = 0; i < Nu; i++) {
            double z = std::cos(PI * (i + 0.75) / (Nu + 0.5));
            for (int it = 0; it < 20; it++) {
                double p1 = 1.0, p2 = 0.0;
                for (int j = 1; j <= Nu; j++) {
                    double p3 = p2; p2 = p1;
                    p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
                }
                double pp = Nu * (z * p1 - p2) / (z * z - 1.0);
                double dz = p1 / pp;
                z -= dz;
                if (std::abs(dz) < 1e-15) break;
            }
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= Nu; j++) {
                double p3 = p2; p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            double pp = Nu * (z * p1 - p2) / (z * z - 1.0);
            gl_x[i] = z;
            gl_w[i] = 2.0 / ((1.0 - z * z) * pp * pp);
        }
    }
    double sum_re = 0.0, sum_im = 0.0;
    double dp = (0.5 * PI) / Np;
    for (int iu = 0; iu < Nu; iu++) {
        double u = gl_x[iu];
        double wu = gl_w[iu];
        double st2 = 1.0 - u * u;
        double base = 1.0 + eps0 * (3.0 * u * u - 1.0);
        for (int ip = 0; ip < Np; ip++) {
            double phi = (ip + 0.5) * dp;
            double arg = base - eps2 * st2 * std::cos(2.0 * phi);
            double w = wu * dp / PI; // sum over u in [-1,1] (weight 2) and phi in [0,pi/2] (weight pi/2) -> total pi, normalize by 1/pi
            if (arg >= 0.0) sum_re += w * arg * arg * std::sqrt(arg);
            else            sum_im += w * (-arg) * (-arg) * std::sqrt(-arg);
        }
    }
    reQ5 = sum_re;
    imQ5 = sum_im;
    Q5p  = reQ5 - (11.0 / 16.0) * imQ5;
}

static inline double j1_over_x_times3(double kappa) {
    // 3 * j1(kappa) / kappa = 3 * (sin(k)/k^2 - cos(k)/k) / k = 3*(sin(k) - k*cos(k))/k^3
    if (kappa < 1e-3) {
        double k2 = kappa * kappa;
        return 1.0 - k2 / 10.0 + (k2 * k2) / 280.0 - (k2 * k2 * k2) / 15120.0;
    }
    return 3.0 * (std::sin(kappa) - kappa * std::cos(kappa)) / (kappa * kappa * kappa);
}

struct Solver3D {
    int Nx, Ny, Nz;
    int px, py, pz; // 2x padded
    size_t nr, nc, pr, pc;
    double Lx, Ly, Lz, dx, dy, dz, dV;

    // Code-unit interaction & trap coefficients
    double wx2, wy2, wz2;
    double g_s, g_d0, g_d2, gamma_qf, g2_eff, r_core_u, as_u_saved;
    double L0_m, E0_J, t0_s;
    int lhy_mode_saved = 0;
    // Tabulated core-LHY spline data: Q(eta) on uniform grid eta = i * d_eta
    double eta_coef = 0.0; // eta = eta_coef * sqrt(n) = r_core_u * sqrt(16*pi*as_u) * sqrt(n)
    double d_eta = 0.0;
    std::vector<double> Q_tab, dQ_tab; // value and derivative on uniform eta grid
    double gamma_qf_base = 0.0;        // (128*sqrt(pi)/3) * as_u^(5/2)

    // Arrays
    std::vector<double> Vtrap;
    std::vector<double> K2;       // on r2c grid (Nx, Ny, Nz/2+1)
    std::vector<double> K_dd_pad; // on 2x padded r2c grid (px, py, pz/2+1)

    // FFTW buffers & plans
    double *r_buf = nullptr;
    fftw_complex *c_buf = nullptr;
    fftw_plan p_r2c = nullptr, p_c2r = nullptr;

    double *r_pad = nullptr;
    fftw_complex *c_pad = nullptr;
    fftw_plan p_pad_r2c = nullptr, p_pad_c2r = nullptr;

    Solver3D(const Params &P) {
        Nx = P.Nx; Ny = P.Ny; Nz = P.Nz;
        px = 2 * Nx; py = 2 * Ny; pz = 2 * Nz;
        nr = (size_t)Nx * Ny * Nz;
        nc = (size_t)Nx * Ny * (Nz / 2 + 1);
        pr = (size_t)px * py * pz;
        pc = (size_t)px * py * (pz / 2 + 1);

        Lx = P.Lx; Ly = P.Ly; Lz = P.Lz;
        dx = Lx / Nx; dy = Ly / Ny; dz = Lz / Nz;
        dV = dx * dy * dz;

        if (P.physical) {
            L0_m = 1e-6; // 1 um
            double m = P.mass_amu * AMU;
            E0_J = (HBAR * HBAR) / (m * L0_m * L0_m);
            t0_s = HBAR / E0_J;
            double wx = 2.0 * PI * P.fx * t0_s;
            double wy = 2.0 * PI * P.fy * t0_s;
            double wz = 2.0 * PI * P.fz * t0_s;
            wx2 = wx * wx; wy2 = wy * wy; wz2 = wz * wz;

            double as_u  = P.as_val  * A0 / L0_m;
            double ad0_u = P.ad0_val * A0 / L0_m;
            double ad2_u = P.ad2_val * A0 / L0_m;
            r_core_u     = P.r_core  * A0 / L0_m;

            g_s  = 4.0 * PI * as_u;
            g_d0 = (4.0 * PI / 3.0) * ad0_u;
            g_d2 = (4.0 * PI / std::sqrt(3.0)) * ad2_u;
            as_u_saved = as_u;
            lhy_mode_saved = P.lhy_mode;
            set_lhy(as_u, ad0_u, ad2_u, P.lhy_mode, P.gamma_qf_override, P.lhy_table);
        } else {
            L0_m = 1.0; E0_J = 1.0; t0_s = 1.0;
            wx2 = P.fx * P.fx; wy2 = P.fy * P.fy; wz2 = P.fz * P.fz;
            double as_u = P.as_val, ad0_u = P.ad0_val, ad2_u = P.ad2_val;
            r_core_u = P.r_core;
            g_s  = 4.0 * PI * as_u;
            g_d0 = (4.0 * PI / 3.0) * ad0_u;
            g_d2 = (4.0 * PI / std::sqrt(3.0)) * ad2_u;
            as_u_saved = as_u;
            lhy_mode_saved = P.lhy_mode;
            set_lhy(as_u, ad0_u, ad2_u, P.lhy_mode, P.gamma_qf_override, P.lhy_table);
        }
        g2_eff = P.g2_eff;

        // Allocate FFTW arrays
        r_buf = (double*)fftw_malloc(sizeof(double) * nr);
        c_buf = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * nc);
        p_r2c = fftw_plan_dft_r2c_3d(Nx, Ny, Nz, r_buf, c_buf, FFTW_ESTIMATE_FLAG);
        p_c2r = fftw_plan_dft_c2r_3d(Nx, Ny, Nz, c_buf, r_buf, FFTW_ESTIMATE_FLAG);

        r_pad = (double*)fftw_malloc(sizeof(double) * pr);
        c_pad = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * pc);
        p_pad_r2c = fftw_plan_dft_r2c_3d(px, py, pz, r_pad, c_pad, FFTW_ESTIMATE_FLAG);
        p_pad_c2r = fftw_plan_dft_c2r_3d(px, py, pz, c_pad, r_pad, FFTW_ESTIMATE_FLAG);

        // Build trap potential
        Vtrap.resize(nr);
        for (int ix = 0; ix < Nx; ix++) {
            double x = (ix - Nx * 0.5) * dx;
            for (int iy = 0; iy < Ny; iy++) {
                double y = (iy - Ny * 0.5) * dy;
                for (int iz = 0; iz < Nz; iz++) {
                    double z = (iz - Nz * 0.5) * dz;
                    Vtrap[((size_t)ix * Ny + iy) * Nz + iz] = 0.5 * (wx2 * x * x + wy2 * y * y + wz2 * z * z);
                }
            }
        }

        // Build K2 on unpadded r2c grid
        K2.resize(nc);
        int nzc = Nz / 2 + 1;
        for (int ix = 0; ix < Nx; ix++) {
            int fx_i = (ix <= Nx / 2) ? ix : (ix - Nx);
            double kx = 2.0 * PI * fx_i / Lx;
            for (int iy = 0; iy < Ny; iy++) {
                int fy_i = (iy <= Ny / 2) ? iy : (iy - Ny);
                double ky = 2.0 * PI * fy_i / Ly;
                for (int iz = 0; iz < nzc; iz++) {
                    double kz = 2.0 * PI * iz / Lz;
                    K2[((size_t)ix * Ny + iy) * nzc + iz] = kx * kx + ky * ky + kz * kz;
                }
            }
        }

        build_ddi_kernel();
    }

    void set_lhy(double as_u, double ad0_u, double ad2_u, int lhy_mode, double override_val, const std::string &lhy_table = "") {
        lhy_mode_saved = lhy_mode;
        as_u_saved = as_u;
        gamma_qf_base = (as_u > 0.0) ? ((128.0 * std::sqrt(PI) / 3.0) * std::pow(as_u, 2.5)) : 0.0;
        eta_coef = (as_u > 0.0 && r_core_u > 0.0) ? (r_core_u * std::sqrt(16.0 * PI * as_u)) : 0.0;
        if (lhy_mode == 2) {
            gamma_qf = 0.0;
        } else if (lhy_mode == 3 && override_val >= 0.0) {
            gamma_qf = override_val;
        } else if (lhy_mode == 4 && !lhy_table.empty()) {
            std::ifstream ft(lhy_table);
            std::vector<double> etas, qs;
            double e_v, q_v;
            while (ft >> e_v >> q_v) { etas.push_back(e_v); qs.push_back(q_v); }
            if (etas.size() >= 3) {
                d_eta = etas[1] - etas[0];
                Q_tab = qs;
                size_t M = qs.size();
                dQ_tab.resize(M);
                dQ_tab[0] = (-3.0 * qs[0] + 4.0 * qs[1] - qs[2]) / (2.0 * d_eta);
                for (size_t i = 1; i + 1 < M; i++) dQ_tab[i] = (qs[i + 1] - qs[i - 1]) / (2.0 * d_eta);
                dQ_tab[M - 1] = (qs[M - 3] - 4.0 * qs[M - 2] + 3.0 * qs[M - 1]) / (2.0 * d_eta);
                gamma_qf = gamma_qf_base * qs[0];
            } else {
                gamma_qf = 0.0;
            }
        } else if (as_u > 0.0) {
            double eps0 = ad0_u / (3.0 * as_u);
            double eps2 = ad2_u / (std::sqrt(3.0) * as_u);
            double reQ5, imQ5, Q5p;
            compute_Q5(eps0, eps2, reQ5, imQ5, Q5p);
            double Quse = (lhy_mode == 1) ? Q5p : reQ5;
            gamma_qf = gamma_qf_base * Quse;
        } else {
            gamma_qf = 0.0;
        }
    }

    // Evaluate exact core-LHY (e_lhy_density, mu_lhy) at density ni = |psi|^2, absp = |psi|
    inline void eval_lhy_point(double ni, double absp, double &e_dens, double &v_lhy) const {
        if (lhy_mode_saved == 4 && !Q_tab.empty() && eta_coef > 0.0) {
            double eta = eta_coef * absp;
            double pos = eta / d_eta;
            size_t M = Q_tab.size();
            double Qv, dQv;
            if (pos >= (double)(M - 1)) {
                Qv = Q_tab[M - 1];
                dQv = 0.0;
            } else {
                size_t i = (size_t)pos;
                double t = pos - (double)i;
                // Cubic Hermite interpolation on [i, i+1] (exact C^1 continuous!)
                double t2 = t * t, t3 = t2 * t;
                double q0 = Q_tab[i], q1 = Q_tab[i + 1];
                double m0 = dQ_tab[i] * d_eta, m1 = dQ_tab[i + 1] * d_eta;
                Qv  = (2*t3 - 3*t2 + 1)*q0 + (t3 - 2*t2 + t)*m0 + (-2*t3 + 3*t2)*q1 + (t3 - t2)*m1;
                dQv = ((6*t2 - 6*t)*q0 + (3*t2 - 4*t + 1)*m0 + (-6*t2 + 6*t)*q1 + (3*t2 - 2*t)*m1) / d_eta;
            }
            double n32 = ni * absp;
            e_dens = 0.4 * gamma_qf_base * n32 * ni * Qv;
            v_lhy  = gamma_qf_base * n32 * (Qv + 0.2 * eta * dQv);
        } else {
            double n32 = ni * absp;
            e_dens = 0.4 * gamma_qf * n32 * ni;
            v_lhy  = gamma_qf * n32;
        }
    }

    void build_ddi_kernel() {
        K_dd_pad.assign(pc, 0.0);
        if (std::abs(g_d0) < 1e-18 && std::abs(g_d2) < 1e-18) return;

        double Lmin = std::min({Lx, Ly, Lz});
        double dmax = std::max({dx, dy, dz});
        double g = std::min(5.5 / Lmin, 0.7 / dmax);
        double inv_sqrt_pi = 1.0 / std::sqrt(PI);
        double inv_4pi = 1.0 / (4.0 * PI);

        // Long-range smooth real-space part on 2x padded grid
        for (int ix = 0; ix < px; ix++) {
            int jx = (ix <= px / 2) ? ix : (ix - px);
            double x = jx * dx;
            for (int iy = 0; iy < py; iy++) {
                int jy = (iy <= py / 2) ? iy : (iy - py);
                double y = jy * dy;
                for (int iz = 0; iz < pz; iz++) {
                    int jz = (iz <= pz / 2) ? iz : (iz - pz);
                    double z = jz * dz;
                    double r2 = x * x + y * y + z * z;
                    size_t idx = ((size_t)ix * py + iy) * pz + iz;
                    if (r2 == 0.0) {
                        r_pad[idx] = 0.0;
                        continue;
                    }
                    double r = std::sqrt(r2);
                    double gr = g * r;
                    double B;
                    if (gr < 1e-2) {
                        double gr2 = gr * gr;
                        B = (g * g * g * inv_sqrt_pi) * (1.6 * gr2 - (16.0 / 7.0) * gr2 * gr2 + (16.0 / 9.0) * gr2 * gr2 * gr2);
                    } else {
                        B = 3.0 * std::erf(gr) / (r2 * r)
                            - (2.0 * g * inv_sqrt_pi) * std::exp(-gr * gr) * (3.0 / r2 + 2.0 * g * g);
                    }
                    double ang = g_d0 * (1.0 - 3.0 * z * z / r2) + g_d2 * (x * x - y * y) / r2;
                    r_pad[idx] = inv_4pi * ang * B;
                }
            }
        }
        fftw_execute(p_pad_r2c);

        // Add analytic short-range part + optional shielding-core UV cutoff subtraction
        int pzc = pz / 2 + 1;
        double inv_4g2 = 1.0 / (4.0 * g * g);
        for (int ix = 0; ix < px; ix++) {
            int fx_i = (ix <= px / 2) ? ix : (ix - px);
            double kx = 2.0 * PI * fx_i / (px * dx);
            for (int iy = 0; iy < py; iy++) {
                int fy_i = (iy <= py / 2) ? iy : (iy - py);
                double ky = 2.0 * PI * fy_i / (py * dy);
                for (int iz = 0; iz < pzc; iz++) {
                    double kz = 2.0 * PI * iz / (pz * dz);
                    size_t idx = ((size_t)ix * py + iy) * pzc + iz;
                    double k2 = kx * kx + ky * ky + kz * kz;
                    double val = c_pad[idx][0] * dV; // real part of discrete FT of V_lr
                    if (k2 > 0.0) {
                        double ang_k = g_d0 * (3.0 * kz * kz / k2 - 1.0) - g_d2 * (kx * kx - ky * ky) / k2;
                        val += ang_k * (1.0 - std::exp(-k2 * inv_4g2));
                        if (r_core_u > 0.0) {
                            double kappa = std::sqrt(k2) * r_core_u;
                            // Subtract r < r_core ball of V_dd: ang_k * (1 - 3*j1(k*r_c)/(k*r_c))
                            val -= ang_k * (1.0 - j1_over_x_times3(kappa));
                        }
                    }
                    K_dd_pad[idx] = val;
                }
            }
        }
    }

    ~Solver3D() {
        fftw_destroy_plan(p_r2c); fftw_destroy_plan(p_c2r);
        fftw_destroy_plan(p_pad_r2c); fftw_destroy_plan(p_pad_c2r);
        fftw_free(r_buf); fftw_free(c_buf);
        fftw_free(r_pad); fftw_free(c_pad);
    }

    // Apply -0.5 * nabla^2 to real field f -> out
    void apply_kin(const std::vector<double> &f, std::vector<double> &out) {
        std::memcpy(r_buf, f.data(), sizeof(double) * nr);
        fftw_execute(p_r2c);
        double inv_nr = 0.5 / (double)nr;
        for (size_t i = 0; i < nc; i++) {
            double fac = K2[i] * inv_nr;
            c_buf[i][0] *= fac;
            c_buf[i][1] *= fac;
        }
        fftw_execute(p_c2r);
        out.resize(nr);
        std::memcpy(out.data(), r_buf, sizeof(double) * nr);
    }

    // Apply -nabla^2 to real field f -> out (for finite-range g2 term)
    void apply_neg_lap(const std::vector<double> &f, std::vector<double> &out) {
        std::memcpy(r_buf, f.data(), sizeof(double) * nr);
        fftw_execute(p_r2c);
        double inv_nr = 1.0 / (double)nr;
        for (size_t i = 0; i < nc; i++) {
            double fac = K2[i] * inv_nr;
            c_buf[i][0] *= fac;
            c_buf[i][1] *= fac;
        }
        fftw_execute(p_c2r);
        out.resize(nr);
        std::memcpy(out.data(), r_buf, sizeof(double) * nr);
    }

    // Apply Sobolev preconditioner (shift + 0.5 * k^2)^{-1} to real field f -> out
    void apply_prec(const std::vector<double> &f, double shift, std::vector<double> &out) {
        std::memcpy(r_buf, f.data(), sizeof(double) * nr);
        fftw_execute(p_r2c);
        double inv_nr = 1.0 / (double)nr;
        for (size_t i = 0; i < nc; i++) {
            double fac = inv_nr / (shift + 0.5 * K2[i]);
            c_buf[i][0] *= fac;
            c_buf[i][1] *= fac;
        }
        fftw_execute(p_c2r);
        out.resize(nr);
        std::memcpy(out.data(), r_buf, sizeof(double) * nr);
    }

    // Apply symmetric split kinetic + trap preconditioner D^{-1/2} (shift + 0.5*k^2)^{-1} D^{-1/2}
    // where D_i = 1 + Vtrap[i] / shift. Exactly SPD and preconditions large Vtrap at box boundaries!
    void apply_prec_split(const std::vector<double> &f, double shift, std::vector<double> &out) {
        std::vector<double> scaled(nr);
        for (size_t i = 0; i < nr; i++) {
            scaled[i] = f[i] / std::sqrt(1.0 + Vtrap[i] / shift);
        }
        apply_prec(scaled, shift, out);
        for (size_t i = 0; i < nr; i++) {
            out[i] /= std::sqrt(1.0 + Vtrap[i] / shift);
        }
    }

    // Compute exact 2x-padded dipolar potential Phi_dd = K_dd * n
    void compute_phi_dd(const std::vector<double> &n, std::vector<double> &phi_dd) {
        phi_dd.assign(nr, 0.0);
        if (std::abs(g_d0) < 1e-18 && std::abs(g_d2) < 1e-18) return;
        std::memset(r_pad, 0, sizeof(double) * pr);
        for (int ix = 0; ix < Nx; ix++) {
            for (int iy = 0; iy < Ny; iy++) {
                const double *src = &n[((size_t)ix * Ny + iy) * Nz];
                double *dst = &r_pad[((size_t)ix * py + iy) * pz];
                std::memcpy(dst, src, sizeof(double) * Nz);
            }
        }
        fftw_execute(p_pad_r2c);
        double inv_pr = 1.0 / (double)pr;
        for (size_t i = 0; i < pc; i++) {
            double fac = K_dd_pad[i] * inv_pr;
            c_pad[i][0] *= fac;
            c_pad[i][1] *= fac;
        }
        fftw_execute(p_pad_c2r);
        for (int ix = 0; ix < Nx; ix++) {
            for (int iy = 0; iy < Ny; iy++) {
                const double *src = &r_pad[((size_t)ix * py + iy) * pz];
                double *dst = &phi_dd[((size_t)ix * Ny + iy) * Nz];
                std::memcpy(dst, src, sizeof(double) * Nz);
            }
        }
    }

    struct EvalResult {
        double E_tot, E_kin, E_trap, E_con, E_dd, E_lhy, E_g2, mu, res_norm;
    };

    // Evaluate H*psi and all energy components for a real wavefunction psi
    EvalResult eval_Hpsi(const std::vector<double> &psi, std::vector<double> &Hpsi, double N_target) {
        std::vector<double> kin, n(nr), phi_dd, neg_lap_n;
        apply_kin(psi, kin);
        for (size_t i = 0; i < nr; i++) n[i] = psi[i] * psi[i];
        compute_phi_dd(n, phi_dd);
        if (std::abs(g2_eff) > 1e-18) apply_neg_lap(n, neg_lap_n);

        Hpsi.resize(nr);
        double ek = 0, et = 0, ec = 0, ed = 0, el = 0, eg2 = 0, mu_num = 0;
        for (size_t i = 0; i < nr; i++) {
            double p = psi[i];
            double ni = n[i];
            double absp = std::abs(p);
            double e_lhy_i, v_lhy;
            eval_lhy_point(ni, absp, e_lhy_i, v_lhy);
            double v_g2  = (std::abs(g2_eff) > 1e-18) ? (g2_eff * neg_lap_n[i]) : 0.0;
            double v_eff = Vtrap[i] + g_s * ni + phi_dd[i] + v_lhy + v_g2;
            double hp = kin[i] + v_eff * p;
            Hpsi[i] = hp;
            ek  += p * kin[i];
            et  += Vtrap[i] * ni;
            ec  += 0.5 * g_s * ni * ni;
            ed  += 0.5 * ni * phi_dd[i];
            el  += e_lhy_i;
            eg2 += 0.5 * ni * v_g2;
            mu_num += p * hp;
        }
        ek *= dV; et *= dV; ec *= dV; ed *= dV; el *= dV; eg2 *= dV;
        double mu = (mu_num * dV) / N_target;
        double res2 = 0.0;
        for (size_t i = 0; i < nr; i++) {
            double r = Hpsi[i] - mu * psi[i];
            res2 += r * r;
        }
        double res_norm = std::sqrt((res2 * dV) / N_target) / std::max(1.0, std::abs(mu));
        return {ek + et + ec + ed + el + eg2, ek, et, ec, ed, el, eg2, mu, res_norm};
    }

    // Fast energy-only evaluation along line search
    double eval_energy_only(const std::vector<double> &psi) {
        std::vector<double> kin, n(nr), phi_dd, neg_lap_n;
        apply_kin(psi, kin);
        for (size_t i = 0; i < nr; i++) n[i] = psi[i] * psi[i];
        compute_phi_dd(n, phi_dd);
        if (std::abs(g2_eff) > 1e-18) apply_neg_lap(n, neg_lap_n);
        double E = 0.0;
        for (size_t i = 0; i < nr; i++) {
            double p = psi[i];
            double ni = n[i];
            double absp = std::abs(p);
            double e_lhy_i, v_lhy_tmp;
            eval_lhy_point(ni, absp, e_lhy_i, v_lhy_tmp);
            E += p * kin[i] + Vtrap[i] * ni + 0.5 * g_s * ni * ni + 0.5 * ni * phi_dd[i] + e_lhy_i;
            if (std::abs(g2_eff) > 1e-18) E += 0.5 * g2_eff * ni * neg_lap_n[i];
        }
        return E * dV;
    }

    double dot(const std::vector<double> &a, const std::vector<double> &b) const {
        double s = 0.0;
        for (size_t i = 0; i < nr; i++) s += a[i] * b[i];
        return s * dV;
    }

    void normalize(std::vector<double> &psi, double N_target) const {
        double nrm = std::sqrt(dot(psi, psi));
        double s = std::sqrt(N_target) / nrm;
        for (size_t i = 0; i < nr; i++) psi[i] *= s;
    }

    // Evaluate d(v_lhy)/dn at density ni = |psi|^2, absp = |psi|
    inline double eval_lhy_deriv(double ni, double absp) const {
        if (lhy_mode_saved == 4 && !Q_tab.empty() && eta_coef > 0.0) {
            double dn = std::max(1e-7 * ni, 1e-10);
            double ep, vp, em, vm;
            double np = ni + dn, nm = std::max(0.0, ni - dn);
            eval_lhy_point(np, std::sqrt(np), ep, vp);
            eval_lhy_point(nm, std::sqrt(nm), em, vm);
            return (vp - vm) / std::max(1e-30, np - nm);
        }
        return 1.5 * gamma_qf * absp;
    }

    void symmetrize_even(std::vector<double> &f) const {
        std::vector<double> tmp = f;
        for (int ix = 0; ix < Nx; ix++) {
            int jx = (Nx - ix) % Nx;
            for (int iy = 0; iy < Ny; iy++) {
                int jy = (Ny - iy) % Ny;
                for (int iz = 0; iz < Nz; iz++) {
                    int jz = (Nz - iz) % Nz;
                    double s = tmp[((size_t)ix * Ny + iy) * Nz + iz]
                             + tmp[((size_t)jx * Ny + iy) * Nz + iz]
                             + tmp[((size_t)ix * Ny + jy) * Nz + iz]
                             + tmp[((size_t)jx * Ny + jy) * Nz + iz]
                             + tmp[((size_t)ix * Ny + iy) * Nz + jz]
                             + tmp[((size_t)jx * Ny + iy) * Nz + jz]
                             + tmp[((size_t)ix * Ny + jy) * Nz + jz]
                             + tmp[((size_t)jx * Ny + jy) * Nz + jz];
                    f[((size_t)ix * Ny + iy) * Nz + iz] = 0.125 * s;
                }
            }
        }
    }

    struct LplusContext {
        std::vector<double> psi0, v_eff0, dvlhy_dn0;
        double mu0, N_target;
    };

    LplusContext build_lplus_context(const std::vector<double> &psi0, double N_target, EvalResult &ev_out, std::vector<double> &Hpsi_out) {
        LplusContext ctx;
        ctx.psi0 = psi0;
        ctx.N_target = N_target;
        std::vector<double> kin, n(nr), phi_dd, neg_lap_n;
        apply_kin(psi0, kin);
        for (size_t i = 0; i < nr; i++) n[i] = psi0[i] * psi0[i];
        compute_phi_dd(n, phi_dd);
        if (std::abs(g2_eff) > 1e-18) apply_neg_lap(n, neg_lap_n);

        ctx.v_eff0.resize(nr);
        ctx.dvlhy_dn0.resize(nr);
        Hpsi_out.resize(nr);
        double ek = 0, et = 0, ec = 0, ed = 0, el = 0, eg2 = 0, mu_num = 0;
        for (size_t i = 0; i < nr; i++) {
            double p = psi0[i], ni = n[i], absp = std::abs(p);
            double e_lhy_i, v_lhy;
            eval_lhy_point(ni, absp, e_lhy_i, v_lhy);
            double v_g2 = (std::abs(g2_eff) > 1e-18) ? (g2_eff * neg_lap_n[i]) : 0.0;
            double v_eff = Vtrap[i] + g_s * ni + phi_dd[i] + v_lhy + v_g2;
            ctx.v_eff0[i] = v_eff;
            ctx.dvlhy_dn0[i] = eval_lhy_deriv(ni, absp);
            double hp = kin[i] + v_eff * p;
            Hpsi_out[i] = hp;
            ek += p * kin[i]; et += Vtrap[i] * ni; ec += 0.5 * g_s * ni * ni;
            ed += 0.5 * ni * phi_dd[i]; el += e_lhy_i; eg2 += 0.5 * ni * v_g2;
            mu_num += p * hp;
        }
        ek *= dV; et *= dV; ec *= dV; ed *= dV; el *= dV; eg2 *= dV;
        double mu = (mu_num * dV) / N_target;
        double res2 = 0.0;
        for (size_t i = 0; i < nr; i++) { double r = Hpsi_out[i] - mu * psi0[i]; res2 += r * r; }
        double res_norm = std::sqrt((res2 * dV) / N_target) / std::max(1.0, std::abs(mu));
        ev_out = {ek + et + ec + ed + el + eg2, ek, et, ec, ed, el, eg2, mu, res_norm};
        ctx.mu0 = mu;
        return ctx;
    }

    // Apply exact projected Hessian P_{psi0^perp} L_+ P_{psi0^perp} to eta -> out
    void apply_Lplus(const LplusContext &ctx, const std::vector<double> &eta, std::vector<double> &out) {
        std::vector<double> u = eta;
        double proj = dot(ctx.psi0, u) / ctx.N_target;
        for (size_t i = 0; i < nr; i++) u[i] -= proj * ctx.psi0[i];

        std::vector<double> kin, dn_half(nr), dphi_dd, dneg_lap;
        apply_kin(u, kin);
        for (size_t i = 0; i < nr; i++) dn_half[i] = ctx.psi0[i] * u[i];
        compute_phi_dd(dn_half, dphi_dd);
        if (std::abs(g2_eff) > 1e-18) apply_neg_lap(dn_half, dneg_lap);

        out.resize(nr);
        for (size_t i = 0; i < nr; i++) {
            double p0 = ctx.psi0[i];
            double dv_int = g_s * dn_half[i] + dphi_dd[i] + ctx.dvlhy_dn0[i] * dn_half[i];
            if (std::abs(g2_eff) > 1e-18) dv_int += g2_eff * dneg_lap[i];
            out[i] = kin[i] + (ctx.v_eff0[i] - ctx.mu0) * u[i] + 2.0 * p0 * dv_int;
        }
        double proj_out = dot(ctx.psi0, out) / ctx.N_target;
        for (size_t i = 0; i < nr; i++) out[i] -= proj_out * ctx.psi0[i];
    }

    // Apply L_- = H[psi0] - mu0 to u -> out
    void apply_Lminus(const LplusContext &ctx, const std::vector<double> &u, std::vector<double> &out) {
        std::vector<double> kin;
        apply_kin(u, kin);
        out.resize(nr);
        for (size_t i = 0; i < nr; i++) out[i] = kin[i] + (ctx.v_eff0[i] - ctx.mu0) * u[i];
    }

    // Right-preconditioned GMRES(m) solving P L_+ x = b on psi0^perp
    bool solve_gmres_lplus(const LplusContext &ctx, const std::vector<double> &b, double prec_shift,
                           int m, int max_restarts, double rel_tol, std::vector<double> &x, int sym_even) {
        x.assign(nr, 0.0);
        double b_norm = std::sqrt(dot(b, b));
        if (b_norm < 1e-30) return true;
        std::vector<double> r = b, tmp, z, w;

        auto apply_M_inv = [&](const std::vector<double> &v, std::vector<double> &mv) {
            apply_prec(v, prec_shift, mv);
            if (sym_even) symmetrize_even(mv);
            double pr = dot(ctx.psi0, mv) / ctx.N_target;
            for (size_t i = 0; i < nr; i++) mv[i] -= pr * ctx.psi0[i];
        };

        for (int rst = 0; rst < max_restarts; rst++) {
            double beta = std::sqrt(dot(r, r));
            if (beta <= rel_tol * b_norm) return true;

            std::vector<std::vector<double>> V(m + 1, std::vector<double>(nr, 0.0));
            std::vector<std::vector<double>> Z(m, std::vector<double>(nr, 0.0));
            std::vector<std::vector<double>> H(m + 1, std::vector<double>(m, 0.0));
            std::vector<double> cs(m, 0.0), sn(m, 0.0), g_vec(m + 1, 0.0);
            g_vec[0] = beta;
            for (size_t i = 0; i < nr; i++) V[0][i] = r[i] / beta;

            int k_done = 0;
            for (int j = 0; j < m; j++) {
                apply_M_inv(V[j], Z[j]);
                apply_Lplus(ctx, Z[j], w);
                if (sym_even) symmetrize_even(w);
                // Modified Gram-Schmidt (2 passes for numerical stability)
                for (int pass = 0; pass < 2; pass++) {
                    for (int i = 0; i <= j; i++) {
                        double hij = dot(w, V[i]);
                        H[i][j] += hij;
                        for (size_t idx = 0; idx < nr; idx++) w[idx] -= hij * V[i][idx];
                    }
                }
                double h_next = std::sqrt(dot(w, w));
                H[j + 1][j] = h_next;
                if (h_next > 1e-18) {
                    for (size_t idx = 0; idx < nr; idx++) V[j + 1][idx] = w[idx] / h_next;
                }
                // Apply previous Givens rotations
                for (int i = 0; i < j; i++) {
                    double t1 = cs[i] * H[i][j] + sn[i] * H[i + 1][j];
                    double t2 = -sn[i] * H[i][j] + cs[i] * H[i + 1][j];
                    H[i][j] = t1; H[i + 1][j] = t2;
                }
                double denom = std::hypot(H[j][j], H[j + 1][j]);
                if (denom < 1e-30) { k_done = j; break; }
                cs[j] = H[j][j] / denom;
                sn[j] = H[j + 1][j] / denom;
                H[j][j] = denom;
                H[j + 1][j] = 0.0;
                g_vec[j + 1] = -sn[j] * g_vec[j];
                g_vec[j]     =  cs[j] * g_vec[j];
                k_done = j + 1;
                if (std::abs(g_vec[j + 1]) <= rel_tol * b_norm) break;
            }

            // Back-substitution for y
            std::vector<double> y(k_done, 0.0);
            for (int i = k_done - 1; i >= 0; i--) {
                double s = g_vec[i];
                for (int j = i + 1; j < k_done; j++) s -= H[i][j] * y[j];
                y[i] = (std::abs(H[i][i]) > 1e-30) ? (s / H[i][i]) : 0.0;
            }
            for (int j = 0; j < k_done; j++) {
                for (size_t idx = 0; idx < nr; idx++) x[idx] += y[j] * Z[j][idx];
            }
            // Recompute true residual r = b - A x
            apply_Lplus(ctx, x, tmp);
            if (sym_even) symmetrize_even(tmp);
            for (size_t idx = 0; idx < nr; idx++) r[idx] = b[idx] - tmp[idx];
            if (std::sqrt(dot(r, r)) <= rel_tol * b_norm) return true;
        }
        return false;
    }

    // Damped Newton-GMRES stationary-state solver on L^2 sphere (converges BOTH minima and saddle points!)
    EvalResult solve_newton_gmres(std::vector<double> &psi, double N_target, int max_newton, int gmres_m,
                                  double tol_res, int verbose, int sym_even = 0) {
        if (sym_even) symmetrize_even(psi);
        normalize(psi, N_target);
        std::vector<double> Hpsi, rhs(nr), dx, psi_try(nr), Hpsi_try;
        EvalResult ev;
        for (int it = 0; it < max_newton; it++) {
            LplusContext ctx = build_lplus_context(psi, N_target, ev, Hpsi);
            if (verbose >= 2) {
                printf("  newton %2d: E/N = %+.8f, mu = %+.6f, res = %.3e\n", it, ev.E_tot / N_target, ev.mu, ev.res_norm);
            }
            if (ev.res_norm < tol_res) return ev;

            for (size_t i = 0; i < nr; i++) rhs[i] = -(Hpsi[i] - ev.mu * psi[i]);
            if (sym_even) symmetrize_even(rhs);
            double proj = dot(psi, rhs) / N_target;
            for (size_t i = 0; i < nr; i++) rhs[i] -= proj * psi[i];

            double prec_shift = std::max(2.0, (ev.E_kin / N_target) + 0.5 * std::abs(ev.mu));
            double lin_tol = std::min(1e-2, std::max(1e-4, 0.1 * ev.res_norm));
            solve_gmres_lplus(ctx, rhs, prec_shift, gmres_m, 2, lin_tol, dx, sym_even);

            double dx_norm = std::sqrt(dot(dx, dx));
            if (dx_norm < 1e-18) return ev;
            double theta_full = dx_norm / std::sqrt(N_target);
            double max_th = 0.35;
            double alpha = (theta_full > max_th) ? (max_th / theta_full) : 1.0;

            bool accepted = false;
            EvalResult ev_best = ev;
            std::vector<double> psi_best = psi;
            for (int ls = 0; ls < 12; ls++) {
                double th = alpha * theta_full;
                double ct = std::cos(th), st = std::sin(th) * (std::sqrt(N_target) / dx_norm);
                for (size_t i = 0; i < nr; i++) psi_try[i] = ct * psi[i] + st * dx[i];
                if (sym_even) symmetrize_even(psi_try);
                normalize(psi_try, N_target);
                EvalResult ev_try = eval_Hpsi(psi_try, Hpsi_try, N_target);
                if (ev_try.res_norm < ev_best.res_norm) {
                    ev_best = ev_try;
                    psi_best = psi_try;
                }
                if (ev_try.res_norm < (1.0 - 1e-4 * alpha) * ev.res_norm) {
                    psi.swap(psi_try);
                    ev = ev_try;
                    accepted = true;
                    break;
                }
                alpha *= 0.5;
            }
            if (!accepted) {
                if (ev_best.res_norm < ev.res_norm) {
                    psi.swap(psi_best);
                    ev = ev_best;
                } else {
                    break;
                }
            }
        }
        return eval_Hpsi(psi, Hpsi, N_target);
    }

    struct StabilityResult {
        double lam_min = 0.0;
        double lam_min_res = 0.0;
        double lam_2 = 0.0;
        double lam_2_res = 0.0;
        double lminus_lam_min = 0.0;
        double lminus_lam_min_res = 0.0;
        double lminus_rayleigh = 0.0;
        double parity_x = 0.0;
        double eig_sig_x = 0.0;
    };

    // Exact 3-term LOBPCG (Knyazev 2001) with symmetric split preconditioner for lowest eigenpair of P A P
    void solve_sym_eig_single(const LplusContext &ctx, bool use_lplus, std::vector<double> &u,
                              const std::vector<std::vector<double>> &defl,
                              double prec_shift, int max_it, double tol,
                              double &lam_out, double &res_out) {
        auto apply_A = [&](const std::vector<double> &v, std::vector<double> &Av) {
            if (use_lplus) apply_Lplus(ctx, v, Av);
            else {
                std::vector<double> vp = v;
                double p0 = dot(ctx.psi0, vp) / ctx.N_target;
                for (size_t i = 0; i < nr; i++) vp[i] -= p0 * ctx.psi0[i];
                apply_Lminus(ctx, vp, Av);
            }
        };
        auto orth = [&](std::vector<double> &v) {
            for (int pass = 0; pass < 2; pass++) {
                double p0 = dot(ctx.psi0, v) / ctx.N_target;
                for (size_t i = 0; i < nr; i++) v[i] -= p0 * ctx.psi0[i];
                for (const auto &dv : defl) {
                    double pd = dot(dv, v);
                    for (size_t i = 0; i < nr; i++) v[i] -= pd * dv[i];
                }
            }
        };
        // Jacobi eigensolver for tiny symmetric m x m matrix (m <= 3)
        auto small_min_eig = [&](int m, double M[3][3], double v_out[3]) -> double {
            double V[3][3] = {{1,0,0},{0,1,0},{0,0,1}};
            double A[3][3];
            for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) A[i][j] = M[i][j];
            for (int sw = 0; sw < 30; sw++) {
                for (int p = 0; p < m; p++) {
                    for (int q = p + 1; q < m; q++) {
                        if (std::abs(A[p][q]) < 1e-16) continue;
                        double tau = (A[q][q] - A[p][p]) / (2.0 * A[p][q]);
                        double t = (tau >= 0.0) ? (1.0 / (tau + std::hypot(1.0, tau))) : (-1.0 / (-tau + std::hypot(1.0, tau)));
                        double c = 1.0 / std::hypot(1.0, t), s = t * c;
                        double app = A[p][p] - t * A[p][q], aqq = A[q][q] + t * A[p][q];
                        A[p][p] = app; A[q][q] = aqq; A[p][q] = A[q][p] = 0.0;
                        for (int r = 0; r < m; r++) {
                            if (r != p && r != q) {
                                double arp = c * A[r][p] - s * A[r][q];
                                double arq = s * A[r][p] + c * A[r][q];
                                A[r][p] = A[p][r] = arp; A[r][q] = A[q][r] = arq;
                            }
                            double vrp = c * V[r][p] - s * V[r][q];
                            double vrq = s * V[r][p] + c * V[r][q];
                            V[r][p] = vrp; V[r][q] = vrq;
                        }
                    }
                }
            }
            int best = 0;
            for (int i = 1; i < m; i++) if (A[i][i] < A[best][best]) best = i;
            for (int i = 0; i < m; i++) v_out[i] = V[i][best];
            return A[best][best];
        };

        orth(u);
        double un = std::sqrt(dot(u, u));
        for (size_t i = 0; i < nr; i++) u[i] /= std::max(1e-30, un);

        std::vector<double> Au, g(nr), w, Aw, p(nr, 0.0), Ap(nr, 0.0);
        apply_A(u, Au);
        orth(Au);
        double lam = dot(u, Au);
        bool has_p = false;

        for (int it = 0; it < max_it; it++) {
            for (size_t i = 0; i < nr; i++) g[i] = Au[i] - lam * u[i];
            orth(g);
            double res = std::sqrt(dot(g, g));
            if (res < tol && it > 2) break;

            // Preconditioned residual w = M^{-1} g, orthonormalized against u
            apply_prec_split(g, prec_shift, w);
            orth(w);
            double wu = dot(w, u);
            for (size_t i = 0; i < nr; i++) w[i] -= wu * u[i];
            double wn = std::sqrt(dot(w, w));
            if (wn < 1e-18) break;
            for (size_t i = 0; i < nr; i++) w[i] /= wn;
            apply_A(w, Aw);
            orth(Aw);

            // Build orthonormal basis B = [u, w] or [u, w, p_orth]
            int m = 2;
            std::vector<double> po, Apo;
            if (has_p) {
                po = p; Apo = Ap;
                double pu = dot(po, u);
                for (size_t i = 0; i < nr; i++) { po[i] -= pu * u[i]; Apo[i] -= pu * Au[i]; }
                double pw = dot(po, w);
                for (size_t i = 0; i < nr; i++) { po[i] -= pw * w[i]; Apo[i] -= pw * Aw[i]; }
                // Second orth pass on po
                double pu2 = dot(po, u), pw2 = dot(po, w);
                for (size_t i = 0; i < nr; i++) {
                    po[i] -= pu2 * u[i] + pw2 * w[i];
                    Apo[i] -= pu2 * Au[i] + pw2 * Aw[i];
                }
                double pn = std::sqrt(dot(po, po));
                if (pn > 1e-8) {
                    for (size_t i = 0; i < nr; i++) { po[i] /= pn; Apo[i] /= pn; }
                    m = 3;
                }
            }

            double H[3][3] = {{0}};
            H[0][0] = dot(u, Au);
            H[0][1] = H[1][0] = dot(u, Aw);
            H[1][1] = dot(w, Aw);
            if (m == 3) {
                H[0][2] = H[2][0] = dot(u, Apo);
                H[1][2] = H[2][1] = dot(w, Apo);
                H[2][2] = dot(po, Apo);
            }
            double c[3] = {1, 0, 0};
            lam = small_min_eig(m, H, c);

            // Update p = c[1]*w + c[2]*po, Ap = c[1]*Aw + c[2]*Apo; u_new = c[0]*u + p
            if (m == 3) {
                for (size_t i = 0; i < nr; i++) {
                    p[i]  = c[1] * w[i]  + c[2] * po[i];
                    Ap[i] = c[1] * Aw[i] + c[2] * Apo[i];
                }
            } else {
                for (size_t i = 0; i < nr; i++) {
                    p[i]  = c[1] * w[i];
                    Ap[i] = c[1] * Aw[i];
                }
            }
            double pn = std::sqrt(dot(p, p));
            has_p = (pn > 1e-12);
            if (has_p) {
                for (size_t i = 0; i < nr; i++) {
                    u[i]  = c[0] * u[i]  + p[i];
                    Au[i] = c[0] * Au[i] + Ap[i];
                    p[i]  /= pn;
                    Ap[i] /= pn;
                }
            } else {
                for (size_t i = 0; i < nr; i++) {
                    u[i]  = c[0] * u[i]  + p[i];
                    Au[i] = c[0] * Au[i] + Ap[i];
                }
            }
            if (it % 25 == 24) {
                orth(u);
                double un2 = std::sqrt(dot(u, u));
                for (size_t i = 0; i < nr; i++) u[i] /= un2;
                apply_A(u, Au);
                orth(Au);
                lam = dot(u, Au);
                has_p = false;
            }
        }
        // Final exact residual check
        orth(u);
        double un_f = std::sqrt(dot(u, u));
        for (size_t i = 0; i < nr; i++) u[i] /= un_f;
        apply_A(u, Au);
        orth(Au);
        lam_out = dot(u, Au);
        for (size_t i = 0; i < nr; i++) g[i] = Au[i] - lam_out * u[i];
        orth(g);
        res_out = std::sqrt(dot(g, g));
    }

    StabilityResult compute_stability_spectrum(const std::vector<double> &psi0, double N_target, int level = 1) {
        EvalResult ev_tmp;
        std::vector<double> Hpsi_tmp;
        LplusContext ctx = build_lplus_context(psi0, N_target, ev_tmp, Hpsi_tmp);
        double prec_shift = std::max(1.5, (ev_tmp.E_kin / N_target) + 0.5 * std::abs(ev_tmp.mu));
        double eig_tol = (level >= 2) ? 1e-6 : 1e-5;
        int eig_it = (level >= 2) ? 250 : 160;

        // Seed 1: deterministic full-symmetry-breaking random noise weighted by Gaussian trap envelope
        auto make_rand_seed = [&](uint64_t s) {
            std::vector<double> v(nr);
            for (int ix = 0; ix < Nx; ix++) {
                double x = (ix - Nx * 0.5) * dx;
                for (int iy = 0; iy < Ny; iy++) {
                    double y = (iy - Ny * 0.5) * dy;
                    for (int iz = 0; iz < Nz; iz++) {
                        double z = (iz - Nz * 0.5) * dz;
                        size_t i = ((size_t)ix * Ny + iy) * Nz + iz;
                        s ^= s << 13; s ^= s >> 7; s ^= s << 17;
                        double r = ((s >> 11) * (1.0 / 9007199254740992.0)) - 0.5;
                        double env = std::exp(-0.04 * (x*x/std::max(1.0, Lx*Lx*0.04) + y*y/std::max(1.0, Ly*Ly*0.04) + z*z/std::max(1.0, Lz*Lz*0.04)));
                        v[i] = r * (std::abs(psi0[i]) + 0.25 * env * std::sqrt(N_target / (Lx * Ly * Lz)));
                    }
                }
            }
            return v;
        };

        std::vector<std::vector<double>> empty_defl;
        std::vector<double> u1 = make_rand_seed(1357924681ULL);
        double lam1 = 0.0, res1 = 0.0;
        solve_sym_eig_single(ctx, true, u1, empty_defl, prec_shift, eig_it, eig_tol, lam1, res1);

        if (level >= 2) {
            // Seed 2: structured even-x modulation cross-check
            std::vector<double> u_even(nr);
            for (int ix = 0; ix < Nx; ix++) {
                double x = (ix - Nx * 0.5) * dx;
                double mod = std::cos(2.0 * PI * x / 4.2) + 0.25 * x * x;
                for (int iy = 0; iy < Ny; iy++) {
                    for (int iz = 0; iz < Nz; iz++) {
                        size_t idx = ((size_t)ix * Ny + iy) * Nz + iz;
                        u_even[idx] = mod * psi0[idx];
                    }
                }
            }
            double lam1b = 0.0, res1b = 0.0;
            solve_sym_eig_single(ctx, true, u_even, empty_defl, prec_shift, eig_it, eig_tol, lam1b, res1b);
            if (lam1b < lam1 - 1e-6) {
                lam1 = lam1b; res1 = res1b; u1.swap(u_even);
            }
        }

        // Compute L_- Rayleigh quotient, x-parity, and RMS x-width of lowest L_+ eigenmode u1
        std::vector<double> Lm_u1;
        apply_Lminus(ctx, u1, Lm_u1);
        double lm_ray = dot(u1, Lm_u1);
        double px_num = 0.0, x2_u = 0.0;
        for (int ix = 0; ix < Nx; ix++) {
            double x = (ix - Nx * 0.5) * dx;
            int jx = (Nx - ix) % Nx;
            for (int iy = 0; iy < Ny; iy++) {
                for (int iz = 0; iz < Nz; iz++) {
                    double ui = u1[((size_t)ix * Ny + iy) * Nz + iz];
                    px_num += ui * u1[((size_t)jx * Ny + iy) * Nz + iz];
                    x2_u += x * x * ui * ui;
                }
            }
        }
        double parity_x = px_num * dV;
        double eig_sig_x = std::sqrt(std::max(0.0, x2_u * dV));

        // Second lowest eigenvalue of L_+ via deflation (only when level >= 2)
        double lam2 = 0.0, res2 = 0.0;
        if (level >= 2) {
            std::vector<std::vector<double>> defl1 = {u1};
            std::vector<double> u2 = make_rand_seed(9876543217ULL);
            solve_sym_eig_single(ctx, true, u2, defl1, prec_shift, 200, 1e-5, lam2, res2);
        }

        // Lowest eigenvalue of L_- = H[psi0] - mu0 on psi0^perp (very fast: no dipolar FFT!)
        std::vector<double> um = make_rand_seed(2468135791ULL);
        double lm_min = 0.0, lm_res = 0.0;
        solve_sym_eig_single(ctx, false, um, empty_defl, prec_shift, 180, eig_tol, lm_min, lm_res);

        return {lam1, res1, lam2, res2, lm_min, lm_res, lm_ray, parity_x, eig_sig_x};
    }

    // Exact kinetic energy of a complex 3D wavefunction psic: 0.5 * int |grad psic|^2 dV
    double compute_complex_kin(const std::vector<std::complex<double>> &psic) {
        fftw_complex *cin = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * nr);
        fftw_complex *cout = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * nr);
        fftw_plan pf = fftw_plan_dft_3d(Nx, Ny, Nz, cin, cout, -1, FFTW_ESTIMATE_FLAG);
        for (size_t i = 0; i < nr; i++) { cin[i][0] = psic[i].real(); cin[i][1] = psic[i].imag(); }
        fftw_execute(pf);
        double ek_sum = 0.0;
        for (int ix = 0; ix < Nx; ix++) {
            int fx_i = (ix <= Nx / 2) ? ix : (ix - Nx);
            double kx = 2.0 * PI * fx_i / Lx;
            for (int iy = 0; iy < Ny; iy++) {
                int fy_i = (iy <= Ny / 2) ? iy : (iy - Ny);
                double ky = 2.0 * PI * fy_i / Ly;
                for (int iz = 0; iz < Nz; iz++) {
                    int fz_i = (iz <= Nz / 2) ? iz : (iz - Nz);
                    double kz = 2.0 * PI * fz_i / Lz;
                    size_t idx = ((size_t)ix * Ny + iy) * Nz + iz;
                    double k2 = kx * kx + ky * ky + kz * kz;
                    double amp2 = cout[idx][0] * cout[idx][0] + cout[idx][1] * cout[idx][1];
                    ek_sum += 0.5 * k2 * amp2;
                }
            }
        }
        fftw_destroy_plan(pf);
        fftw_free(cin); fftw_free(cout);
        return (ek_sum / (double)nr) * dV;
    }

    // Optimized Preconditioned Conjugate Gradient on the L2 sphere:
    // Evaluates Hpsi directly on the trial point so accepted steps need ZERO duplicate FFTs!
    EvalResult minimize_pcg(std::vector<double> &psi, double N_target, int max_iter, double tol_res, double tol_dE, int verbose, int strict_tol = 0, int nonneg = 0) {
        normalize(psi, N_target);
        std::vector<double> Hpsi, Hpsi_try, g(nr), Pg(nr), d(nr), g_prev(nr), Pg_prev(nr), psi_try(nr);
        EvalResult ev = eval_Hpsi(psi, Hpsi, N_target);
        double E_curr = ev.E_tot;
        double alpha_step = 0.25;
        bool has_prev = false;
        int stale_cnt = 0;
        int nonneg_restarts = 0;

        for (int it = 0; it < max_iter; it++) {
            if (ev.res_norm < tol_res && it > 5) break;

            for (size_t i = 0; i < nr; i++) g[i] = Hpsi[i] - ev.mu * psi[i];

            double shift = std::max(1.0, (ev.E_kin / N_target) + 0.5 * std::abs(ev.mu));
            apply_prec(g, shift, Pg);
            double proj = dot(Pg, psi) / N_target;
            for (size_t i = 0; i < nr; i++) Pg[i] -= proj * psi[i];

            double beta = 0.0;
            if (has_prev) {
                double num = 0.0, den = 0.0;
                for (size_t i = 0; i < nr; i++) {
                    num += (g[i] - g_prev[i]) * Pg[i];
                    den += g_prev[i] * Pg_prev[i];
                }
                if (den > 1e-30) beta = std::max(0.0, num / den);
                if (beta > 5.0 || (it % 40 == 0)) beta = 0.0;
            }
            if (!has_prev || beta == 0.0) {
                for (size_t i = 0; i < nr; i++) d[i] = -Pg[i];
            } else {
                for (size_t i = 0; i < nr; i++) d[i] = -Pg[i] + beta * d[i];
                double dp = dot(d, psi) / N_target;
                for (size_t i = 0; i < nr; i++) d[i] -= dp * psi[i];
            }

            double gd = dot(g, d);
            if (gd >= 0.0) {
                for (size_t i = 0; i < nr; i++) d[i] = -Pg[i];
                gd = dot(g, d);
                has_prev = false;
            }

            double d_norm = std::sqrt(dot(d, d));
            if (d_norm < 1e-18) break;
            double scale_d = std::sqrt(N_target) / d_norm;
            double dE_dth = 2.0 * gd * scale_d; // < 0

            // Proper step-length scaling with d_norm / sqrt(N)
            double rel_d = d_norm / std::sqrt(N_target);
            double theta = std::min(0.45, std::max(1e-7, alpha_step * rel_d));
            EvalResult ev_try = ev;
            bool accepted = false;
            for (int ls = 0; ls < 12; ls++) {
                double ct = std::cos(theta), st = std::sin(theta) * scale_d;
                for (size_t i = 0; i < nr; i++) psi_try[i] = ct * psi[i] + st * d[i];
                normalize(psi_try, N_target);
                ev_try = eval_Hpsi(psi_try, Hpsi_try, N_target);
                if (ev_try.E_tot <= E_curr + 1e-4 * theta * dE_dth) {
                    // Secant curvature update for alpha_step = theta / rel_d
                    double dE_end = 0.0;
                    double st_n = std::sin(theta), ct_n = std::cos(theta) * scale_d;
                    for (size_t i = 0; i < nr; i++) dE_end += Hpsi_try[i] * (-st_n * psi[i] + ct_n * d[i]);
                    dE_end *= 2.0 * dV;
                    if (dE_end > dE_dth) {
                        double th_sec = theta * (-dE_dth) / (dE_end - dE_dth);
                        alpha_step = std::min(3.0, std::max(0.05, th_sec / std::max(1e-12, rel_d)));
                    } else {
                        alpha_step = std::min(3.0, std::max(0.05, 1.4 * theta / std::max(1e-12, rel_d)));
                    }
                    accepted = true;
                    break;
                }
                double denom = 2.0 * (ev_try.E_tot - E_curr - theta * dE_dth);
                double th_new = (denom > 1e-18) ? (-dE_dth * theta * theta / denom) : (0.35 * theta);
                theta = std::min(0.5 * theta, std::max(0.1 * theta, th_new));
            }
            if (!accepted) {
                has_prev = false;
                if (theta < 1e-10) break;
                continue;
            }

            double dE_rel = std::abs(E_curr - ev_try.E_tot) / std::max(1.0, std::abs(E_curr));
            psi.swap(psi_try);
            Hpsi.swap(Hpsi_try);
            ev = ev_try;
            E_curr = ev.E_tot;
            g_prev.swap(g);
            Pg_prev.swap(Pg);
            has_prev = true;

            if (verbose >= 2 && (it % 50 == 0 || it == max_iter - 1)) {
                printf("  iter %4d: E/N = %+.8f, mu = %+.6f, res = %.2e, dE_rel = %.2e\n",
                       it, ev.E_tot / N_target, ev.mu, ev.res_norm, dE_rel);
            }
            if (nonneg && nonneg_restarts < 5 && it > 2 && (it % 10 == 0 || ev.res_norm < 1e-3)) {
                double pmin = *std::min_element(psi.begin(), psi.end());
                double pmax = *std::max_element(psi.begin(), psi.end());
                if (pmax > 0.0 && pmin < -0.05 * pmax) {
                    for (size_t i = 0; i < nr; i++) psi[i] = std::abs(psi[i]);
                    normalize(psi, N_target);
                    ev = eval_Hpsi(psi, Hpsi, N_target);
                    E_curr = ev.E_tot;
                    has_prev = false;
                    alpha_step = 0.05;
                    stale_cnt = 0;
                    nonneg_restarts++;
                    continue;
                }
            }
            if (dE_rel < tol_dE) stale_cnt++;
            else stale_cnt = 0;
            if (!strict_tol) {
                if (dE_rel < tol_dE && ev.res_norm < 50.0 * tol_res && it > 25) break;
                if (stale_cnt >= 15 && ev.res_norm < 5e-3 && it > 70) break;
            }
        }
        return ev;
    }

    // Solve exact T=0 superfluid fractions via Conjugate Gradient on the linear continuity PDE:
    //  1) Phase-twist superfluid fraction f_s^{twist} between x_start and x_end (outermost droplet peaks):
    //     min int_{x_start}^{x_end} n(r) |grad theta|^2 dV with theta(x_start)=0, theta(x_end)=L_arr
    //     Let theta(r) = (x - x_start) + u(r), with u(x_start)=u(x_end)=0 and Neumann on y,z.
    //     Then -div(n grad u) = d_x n, and f_s^{twist} = (1/N_arr) int n [(1 + d_x u)^2 + (d_y u)^2 + (d_z u)^2] dV.
    //  2) Exact NCRI rotational superfluid fraction f_s^{rot,z}:
    //     -div(n grad phi) = -div(n v_rig) = y d_x n - x d_y n, f_s^{rot,z} = 1 - (int n |grad phi|^2)/(int n (x^2+y^2)).
    double solve_twist_sf(const std::vector<double> &n, int ix0, int ix1) const {
        int M = ix1 - ix0; // number of x intervals; interior x indices are ix0+1 .. ix1-1
        if (M < 2) return 1.0;
        int nxi = M - 1;
        size_t ntot = (size_t)nxi * Ny * Nz;
        double n_floor = 1e-14 * (*std::max_element(n.begin(), n.end()));

        // Total particle number in [ix0, ix1] (trapezoidal / cell-centered)
        double N_arr = 0.0;
        for (int ix = ix0; ix < ix1; ix++) {
            for (int iy = 0; iy < Ny; iy++) {
                for (int iz = 0; iz < Nz; iz++) {
                    double n_mid = 0.5 * (n[((size_t)ix * Ny + iy) * Nz + iz] + n[((size_t)(ix + 1) * Ny + iy) * Nz + iz]);
                    N_arr += n_mid;
                }
            }
        }
        N_arr *= dV;
        if (N_arr <= 0.0) return 0.0;

        // Finite-volume discretization on staggered faces:
        // E[u] = 0.5 * sum_{faces} n_face * ((theta_R - theta_L)/h)^2 * dV
        // where theta(ix, iy, iz) = (ix - ix0)*dx + u(ix, iy, iz), with u(ix0)=0, u(ix1)=0.
        double inv_dx2 = 1.0 / (dx * dx), inv_dy2 = 1.0 / (dy * dy), inv_dz2 = 1.0 / (dz * dz);

        auto idx_u = [&](int i, int iy, int iz) -> size_t { return ((size_t)i * Ny + iy) * Nz + iz; };
        auto n_at = [&](int ix, int iy, int iz) -> double { return n[((size_t)ix * Ny + iy) * Nz + iz] + n_floor; };

        // Build RHS b = -grad_u E(0) and diagonal preconditioner
        std::vector<double> b(ntot, 0.0), diagA(ntot, 0.0);
        for (int i = 0; i < nxi; i++) {
            int ix = ix0 + 1 + i;
            for (int iy = 0; iy < Ny; iy++) {
                for (int iz = 0; iz < Nz; iz++) {
                    size_t k = idx_u(i, iy, iz);
                    double nc_v = n_at(ix, iy, iz);
                    double nxm = 0.5 * (nc_v + n_at(ix - 1, iy, iz));
                    double nxp = 0.5 * (nc_v + n_at(ix + 1, iy, iz));
                    double d = (nxm + nxp) * inv_dx2;
                    // Contribution from linear part (ix - ix0)*dx: flux_R - flux_L = (nxp - nxm) / dx
                    b[k] = (nxp - nxm) / dx;
                    if (iy > 0)      d += 0.5 * (nc_v + n_at(ix, iy - 1, iz)) * inv_dy2;
                    if (iy < Ny - 1) d += 0.5 * (nc_v + n_at(ix, iy + 1, iz)) * inv_dy2;
                    if (iz > 0)      d += 0.5 * (nc_v + n_at(ix, iy, iz - 1)) * inv_dz2;
                    if (iz < Nz - 1) d += 0.5 * (nc_v + n_at(ix, iy, iz + 1)) * inv_dz2;
                    diagA[k] = d;
                }
            }
        }

        auto apply_A = [&](const std::vector<double> &u, std::vector<double> &Au) {
            Au.assign(ntot, 0.0);
            for (int i = 0; i < nxi; i++) {
                int ix = ix0 + 1 + i;
                for (int iy = 0; iy < Ny; iy++) {
                    for (int iz = 0; iz < Nz; iz++) {
                        size_t k = idx_u(i, iy, iz);
                        double uc = u[k];
                        double nc_v = n_at(ix, iy, iz);
                        double val = diagA[k] * uc;
                        if (i > 0)        val -= 0.5 * (nc_v + n_at(ix - 1, iy, iz)) * inv_dx2 * u[idx_u(i - 1, iy, iz)];
                        if (i < nxi - 1)  val -= 0.5 * (nc_v + n_at(ix + 1, iy, iz)) * inv_dx2 * u[idx_u(i + 1, iy, iz)];
                        if (iy > 0)       val -= 0.5 * (nc_v + n_at(ix, iy - 1, iz)) * inv_dy2 * u[idx_u(i, iy - 1, iz)];
                        if (iy < Ny - 1)  val -= 0.5 * (nc_v + n_at(ix, iy + 1, iz)) * inv_dy2 * u[idx_u(i, iy + 1, iz)];
                        if (iz > 0)       val -= 0.5 * (nc_v + n_at(ix, iy, iz - 1)) * inv_dz2 * u[idx_u(i, iy, iz - 1)];
                        if (iz < Nz - 1)  val -= 0.5 * (nc_v + n_at(ix, iy, iz + 1)) * inv_dz2 * u[idx_u(i, iy, iz + 1)];
                        Au[k] = val;
                    }
                }
            }
        };

        // Jacobi-preconditioned CG for A u = b
        std::vector<double> u(ntot, 0.0), r = b, z(ntot), p(ntot), Ap(ntot);
        double rz = 0.0, b_norm = 0.0;
        for (size_t k = 0; k < ntot; k++) {
            z[k] = r[k] / diagA[k];
            p[k] = z[k];
            rz += r[k] * z[k];
            b_norm += b[k] * b[k];
        }
        b_norm = std::sqrt(b_norm);
        if (b_norm > 1e-20) {
            for (int it = 0; it < 400; it++) {
                apply_A(p, Ap);
                double pAp = 0.0;
                for (size_t k = 0; k < ntot; k++) pAp += p[k] * Ap[k];
                if (pAp <= 1e-30) break;
                double alpha = rz / pAp;
                double r2 = 0.0;
                for (size_t k = 0; k < ntot; k++) {
                    u[k] += alpha * p[k];
                    r[k] -= alpha * Ap[k];
                    r2 += r[k] * r[k];
                }
                if (std::sqrt(r2) < 1e-8 * b_norm) break;
                double rz_new = 0.0;
                for (size_t k = 0; k < ntot; k++) {
                    z[k] = r[k] / diagA[k];
                    rz_new += r[k] * z[k];
                }
                double beta = rz_new / rz;
                for (size_t k = 0; k < ntot; k++) p[k] = z[k] + beta * p[k];
                rz = rz_new;
            }
        }

        // Compute exact energy int n |grad theta|^2 dV over [ix0, ix1]
        // Note: u = 0 at ix0 and ix1.
        double Etot = 0.0;
        for (int ix = ix0; ix < ix1; ix++) {
            for (int iy = 0; iy < Ny; iy++) {
                for (int iz = 0; iz < Nz; iz++) {
                    double uL = (ix == ix0) ? 0.0 : u[idx_u(ix - ix0 - 1, iy, iz)];
                    double uR = (ix + 1 == ix1) ? 0.0 : u[idx_u(ix - ix0, iy, iz)];
                    double nf = 0.5 * (n_at(ix, iy, iz) + n_at(ix + 1, iy, iz));
                    double gx = 1.0 + (uR - uL) / dx;
                    Etot += nf * gx * gx;
                }
            }
        }
        // Transverse y, z gradients on interior slices
        for (int i = 0; i < nxi; i++) {
            int ix = ix0 + 1 + i;
            for (int iy = 0; iy < Ny - 1; iy++) {
                for (int iz = 0; iz < Nz; iz++) {
                    double nf = 0.5 * (n_at(ix, iy, iz) + n_at(ix, iy + 1, iz));
                    double gy = (u[idx_u(i, iy + 1, iz)] - u[idx_u(i, iy, iz)]) / dy;
                    Etot += nf * gy * gy;
                }
            }
            for (int iy = 0; iy < Ny; iy++) {
                for (int iz = 0; iz < Nz - 1; iz++) {
                    double nf = 0.5 * (n_at(ix, iy, iz) + n_at(ix, iy, iz + 1));
                    double gz = (u[idx_u(i, iy, iz + 1)] - u[idx_u(i, iy, iz)]) / dz;
                    Etot += nf * gz * gz;
                }
            }
        }
        return (Etot * dV) / N_arr;
    }

    // Exact NCRI rotational superfluid fraction around z-axis:
    // min int n |grad phi - (-y, x, 0)|^2 dV => f_s^{rot,z} = [min value] / int n (x^2+y^2) dV
    double solve_rot_z_sf(const std::vector<double> &n) const {
        double n_max = *std::max_element(n.begin(), n.end());
        double n_floor = 1e-14 * n_max;
        double inv_dx2 = 1.0 / (dx * dx), inv_dy2 = 1.0 / (dy * dy), inv_dz2 = 1.0 / (dz * dz);
        auto idx = [&](int ix, int iy, int iz) -> size_t { return ((size_t)ix * Ny + iy) * Nz + iz; };
        auto n_at = [&](int ix, int iy, int iz) -> double { return n[idx(ix, iy, iz)] + n_floor; };

        std::vector<double> b(nr, 0.0), diagA(nr, 0.0);
        double I_cl = 0.0;
        for (int ix = 0; ix < Nx; ix++) {
            double x = (ix - Nx * 0.5) * dx;
            for (int iy = 0; iy < Ny; iy++) {
                double y = (iy - Ny * 0.5) * dy;
                for (int iz = 0; iz < Nz; iz++) {
                    size_t k = idx(ix, iy, iz);
                    double nc_v = n_at(ix, iy, iz);
                    I_cl += n[k] * (x * x + y * y);
                    double d = 0.0, rhs = 0.0;
                    // For face between ix and ix+1: v_x = -y; energy term 0.5 * nf * ((phi_R - phi_L)/dx - (-y))^2
                    // Derivative w.r.t. phi_L is -nf/dx * ((phi_R - phi_L)/dx + y), so A*phi = b has b_L += +nf/dx * y?
                    // Check: E = 0.5 * nf * ((phi_R - phi_L)/dx - v_x)^2
                    // dE/dphi_L = nf/dx * (-(phi_R - phi_L)/dx + v_x) = (nf/dx^2)(phi_L - phi_R) + (nf/dx)*v_x
                    // Setting dE/dphi = 0 => A*phi = b where b_L -= (nf/dx)*v_x, b_R += (nf/dx)*v_x.
                    if (ix > 0) {
                        double nf = 0.5 * (nc_v + n_at(ix - 1, iy, iz));
                        d += nf * inv_dx2;
                        rhs += (nf / dx) * (-y);
                    }
                    if (ix < Nx - 1) {
                        double nf = 0.5 * (nc_v + n_at(ix + 1, iy, iz));
                        d += nf * inv_dx2;
                        rhs -= (nf / dx) * (-y);
                    }
                    if (iy > 0) {
                        double nf = 0.5 * (nc_v + n_at(ix, iy - 1, iz));
                        d += nf * inv_dy2;
                        rhs += (nf / dy) * (x);
                    }
                    if (iy < Ny - 1) {
                        double nf = 0.5 * (nc_v + n_at(ix, iy + 1, iz));
                        d += nf * inv_dy2;
                        rhs -= (nf / dy) * (x);
                    }
                    if (iz > 0)      d += 0.5 * (nc_v + n_at(ix, iy, iz - 1)) * inv_dz2;
                    if (iz < Nz - 1) d += 0.5 * (nc_v + n_at(ix, iy, iz + 1)) * inv_dz2;
                    diagA[k] = d;
                    b[k] = rhs;
                }
            }
        }
        I_cl *= dV;
        if (I_cl <= 0.0) return 0.0;

        auto apply_A = [&](const std::vector<double> &u, std::vector<double> &Au) {
            Au.assign(nr, 0.0);
            for (int ix = 0; ix < Nx; ix++) {
                for (int iy = 0; iy < Ny; iy++) {
                    for (int iz = 0; iz < Nz; iz++) {
                        size_t k = idx(ix, iy, iz);
                        double uc = u[k], nc_v = n_at(ix, iy, iz);
                        double val = diagA[k] * uc;
                        if (ix > 0)      val -= 0.5 * (nc_v + n_at(ix - 1, iy, iz)) * inv_dx2 * u[idx(ix - 1, iy, iz)];
                        if (ix < Nx - 1) val -= 0.5 * (nc_v + n_at(ix + 1, iy, iz)) * inv_dx2 * u[idx(ix + 1, iy, iz)];
                        if (iy > 0)      val -= 0.5 * (nc_v + n_at(ix, iy - 1, iz)) * inv_dy2 * u[idx(ix, iy - 1, iz)];
                        if (iy < Ny - 1) val -= 0.5 * (nc_v + n_at(ix, iy + 1, iz)) * inv_dy2 * u[idx(ix, iy + 1, iz)];
                        if (iz > 0)      val -= 0.5 * (nc_v + n_at(ix, iy, iz - 1)) * inv_dz2 * u[idx(ix, iy, iz - 1)];
                        if (iz < Nz - 1) val -= 0.5 * (nc_v + n_at(ix, iy, iz + 1)) * inv_dz2 * u[idx(ix, iy, iz + 1)];
                        Au[k] = val;
                    }
                }
            }
        };

        std::vector<double> phi(nr, 0.0), r = b, z(nr), p(nr), Ap(nr);
        double rz = 0.0, b_norm = 0.0;
        for (size_t k = 0; k < nr; k++) {
            z[k] = r[k] / diagA[k];
            p[k] = z[k];
            rz += r[k] * z[k];
            b_norm += b[k] * b[k];
        }
        b_norm = std::sqrt(b_norm);
        if (b_norm > 1e-20) {
            for (int it = 0; it < 350; it++) {
                apply_A(p, Ap);
                double pAp = 0.0;
                for (size_t k = 0; k < nr; k++) pAp += p[k] * Ap[k];
                if (pAp <= 1e-30) break;
                double alpha = rz / pAp;
                double r2 = 0.0;
                for (size_t k = 0; k < nr; k++) {
                    phi[k] += alpha * p[k];
                    r[k] -= alpha * Ap[k];
                    r2 += r[k] * r[k];
                }
                if (std::sqrt(r2) < 1e-7 * b_norm) break;
                double rz_new = 0.0;
                for (size_t k = 0; k < nr; k++) {
                    z[k] = r[k] / diagA[k];
                    rz_new += r[k] * z[k];
                }
                double beta = rz_new / rz;
                for (size_t k = 0; k < nr; k++) p[k] = z[k] + beta * p[k];
                rz = rz_new;
            }
        }
        // I_eff = int n |grad phi|^2 dV = <phi, b> * dV (at exact solution A phi = b!)
        double I_eff = 0.0;
        for (size_t k = 0; k < nr; k++) I_eff += phi[k] * b[k];
        I_eff *= dV;
        return 1.0 - I_eff / I_cl;
    }

    // Real-time Strang split-step evolution (for dynamical ramps xi(t) and TOF expansion)
    void run_realtime(std::vector<std::complex<double>> &psic, const Params &P) {
        fftw_complex *cin = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * nr);
        fftw_complex *cout = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * nr);
        fftw_plan pf = fftw_plan_dft_3d(Nx, Ny, Nz, cin, cout, -1, FFTW_ESTIMATE_FLAG);
        fftw_plan pb = fftw_plan_dft_3d(Nx, Ny, Nz, cout, cin, +1, FFTW_ESTIMATE_FLAG);

        // Full K2 on complex grid
        std::vector<double> K2_full(nr);
        for (int ix = 0; ix < Nx; ix++) {
            int fx_i = (ix <= Nx / 2) ? ix : (ix - Nx);
            double kx = 2.0 * PI * fx_i / Lx;
            for (int iy = 0; iy < Ny; iy++) {
                int fy_i = (iy <= Ny / 2) ? iy : (iy - Ny);
                double ky = 2.0 * PI * fy_i / Ly;
                for (int iz = 0; iz < Nz; iz++) {
                    int fz_i = (iz <= Nz / 2) ? iz : (iz - Nz);
                    double kz = 2.0 * PI * fz_i / Lz;
                    K2_full[((size_t)ix * Ny + iy) * Nz + iz] = kx * kx + ky * ky + kz * kz;
                }
            }
        }

        // Optional ramp table
        struct RampPt { double t_ms, as_a0, ad0_a0, ad2_a0; };
        std::vector<RampPt> rtab;
        if (!P.ramp_table.empty()) {
            std::ifstream fin(P.ramp_table);
            std::string line;
            while (std::getline(fin, line)) {
                if (line.empty() || line[0] == '#') continue;
                std::istringstream iss(line);
                RampPt rp;
                if (iss >> rp.t_ms >> rp.as_a0 >> rp.ad0_a0 >> rp.ad2_a0) rtab.push_back(rp);
            }
        }

        double dt_s = (P.t_total_ms * 1e-3) / P.n_steps;
        double dt = dt_s / t0_s;
        std::vector<double> n(nr), phi_dd(nr);
        std::vector<std::complex<double>> kin_exp(nr);
        double inv_nr = 1.0 / (double)nr;
        for (size_t i = 0; i < nr; i++) {
            double phase = -0.5 * K2_full[i] * dt;
            kin_exp[i] = std::complex<double>(std::cos(phase), std::sin(phase)) * inv_nr;
        }

        // Precompute unit dipolar kernels if ramping
        std::vector<double> K_dd_unit_d2;
        double orig_gd0 = g_d0, orig_gd2 = g_d2;
        if (!rtab.empty()) {
            g_d0 = 0.0; g_d2 = 1.0;
            build_ddi_kernel();
            K_dd_unit_d2 = K_dd_pad;
            g_d0 = orig_gd0; g_d2 = orig_gd2;
        }

        auto update_ramp = [&](double t_ms) {
            if (rtab.empty()) return;
            size_t j = 0;
            while (j + 1 < rtab.size() && rtab[j + 1].t_ms < t_ms) j++;
            double as_now, ad0_now, ad2_now;
            if (j + 1 >= rtab.size()) {
                as_now = rtab.back().as_a0; ad0_now = rtab.back().ad0_a0; ad2_now = rtab.back().ad2_a0;
            } else {
                double f = (t_ms - rtab[j].t_ms) / std::max(1e-12, rtab[j + 1].t_ms - rtab[j].t_ms);
                f = std::max(0.0, std::min(1.0, f));
                as_now  = rtab[j].as_a0  + f * (rtab[j + 1].as_a0  - rtab[j].as_a0);
                ad0_now = rtab[j].ad0_a0 + f * (rtab[j + 1].ad0_a0 - rtab[j].ad0_a0);
                ad2_now = rtab[j].ad2_a0 + f * (rtab[j + 1].ad2_a0 - rtab[j].ad2_a0);
            }
            double as_u = as_now * A0 / L0_m;
            double ad0_u = ad0_now * A0 / L0_m;
            double ad2_u = ad2_now * A0 / L0_m;
            g_s = 4.0 * PI * as_u;
            g_d0 = (4.0 * PI / 3.0) * ad0_u;
            g_d2 = (4.0 * PI / std::sqrt(3.0)) * ad2_u;
            set_lhy(as_u, ad0_u, ad2_u, P.lhy_mode, P.gamma_qf_override);
            for (size_t i = 0; i < pc; i++) K_dd_pad[i] = g_d2 * K_dd_unit_d2[i];
        };

        for (int step = 0; step < P.n_steps; step++) {
            double t_ms = (step + 0.5) * (P.t_total_ms / P.n_steps);
            if (!rtab.empty()) update_ramp(t_ms);

            // Half potential step
            for (size_t i = 0; i < nr; i++) n[i] = std::norm(psic[i]);
            compute_phi_dd(n, phi_dd);
            for (size_t i = 0; i < nr; i++) {
                double vt = P.tof_release ? 0.0 : Vtrap[i];
                double v = vt + g_s * n[i] + phi_dd[i] + gamma_qf * n[i] * std::sqrt(n[i]);
                double ph = -0.5 * v * dt;
                psic[i] *= std::complex<double>(std::cos(ph), std::sin(ph));
            }

            // Full kinetic step
            for (size_t i = 0; i < nr; i++) { cin[i][0] = psic[i].real(); cin[i][1] = psic[i].imag(); }
            fftw_execute(pf);
            for (size_t i = 0; i < nr; i++) {
                double re = cout[i][0], im = cout[i][1];
                double kr = kin_exp[i].real(), ki = kin_exp[i].imag();
                cout[i][0] = re * kr - im * ki;
                cout[i][1] = re * ki + im * kr;
            }
            fftw_execute(pb);
            for (size_t i = 0; i < nr; i++) psic[i] = std::complex<double>(cin[i][0], cin[i][1]);

            // Half potential step
            for (size_t i = 0; i < nr; i++) n[i] = std::norm(psic[i]);
            compute_phi_dd(n, phi_dd);
            for (size_t i = 0; i < nr; i++) {
                double vt = P.tof_release ? 0.0 : Vtrap[i];
                double v = vt + g_s * n[i] + phi_dd[i] + gamma_qf * n[i] * std::sqrt(n[i]);
                double ph = -0.5 * v * dt;
                psic[i] *= std::complex<double>(std::cos(ph), std::sin(ph));
            }
        }

        fftw_destroy_plan(pf); fftw_destroy_plan(pb);
        fftw_free(cin); fftw_free(cout);
    }
};

// Simple deterministic PRNG (xorshift64)
static double rand_norm(uint64_t &st) {
    auto u = [&]() {
        st ^= st << 13; st ^= st >> 7; st ^= st << 17;
        return ((st >> 11) * (1.0 / 9007199254740992.0)) + 1e-16;
    };
    return std::sqrt(-2.0 * std::log(u())) * std::cos(2.0 * PI * u());
}

int main(int argc, char **argv) {
    Params P;
    for (int i = 1; i < argc; i++) {
        std::string a = argv[i];
        auto next_s = [&]() { return (i + 1 < argc) ? std::string(argv[++i]) : ""; };
        auto next_d = [&]() { return std::stod(next_s()); };
        auto next_i = [&]() { return std::stoi(next_s()); };
        if (a == "--Nx") P.Nx = next_i();
        else if (a == "--Ny") P.Ny = next_i();
        else if (a == "--Nz") P.Nz = next_i();
        else if (a == "--Lx") P.Lx = next_d();
        else if (a == "--Ly") P.Ly = next_d();
        else if (a == "--Lz") P.Lz = next_d();
        else if (a == "--physical") P.physical = next_i();
        else if (a == "--mass_amu") P.mass_amu = next_d();
        else if (a == "--N") P.N = next_d();
        else if (a == "--fx") P.fx = next_d();
        else if (a == "--fy") P.fy = next_d();
        else if (a == "--fz") P.fz = next_d();
        else if (a == "--as") P.as_val = next_d();
        else if (a == "--ad0") P.ad0_val = next_d();
        else if (a == "--ad2") P.ad2_val = next_d();
        else if (a == "--r_core") P.r_core = next_d();
        else if (a == "--lhy_mode") P.lhy_mode = next_i();
        else if (a == "--gamma_qf") P.gamma_qf_override = next_d();
        else if (a == "--lhy_table") P.lhy_table = next_s();
        else if (a == "--g2_eff") P.g2_eff = next_d();
        else if (a == "--init") P.init_type = next_s();
        else if (a == "--init_file") P.init_file = next_s();
        else if (a == "--init_sx") P.init_sx = next_d();
        else if (a == "--init_sy") P.init_sy = next_d();
        else if (a == "--init_sz") P.init_sz = next_d();
        else if (a == "--init_sep") P.init_sep = next_d();
        else if (a == "--init_mod") P.init_mod_amp = next_d();
        else if (a == "--max_iter") P.max_iter = next_i();
        else if (a == "--tol_res") P.tol_res = next_d();
        else if (a == "--tol_dE") P.tol_dE = next_d();
        else if (a == "--strict_tol") P.strict_tol = next_i();
        else if (a == "--nonneg") P.nonneg = next_i();
        else if (a == "--mode") P.mode = next_s();
        else if (a == "--compute_stability") P.compute_stability = next_i();
        else if (a == "--newton_max_iter") P.newton_max_iter = next_i();
        else if (a == "--gmres_dim") P.gmres_dim = next_i();
        else if (a == "--sym_even") P.sym_even = next_i();
        else if (a == "--t_ms") P.t_total_ms = next_d();
        else if (a == "--n_steps") P.n_steps = next_i();
        else if (a == "--ramp_table") P.ramp_table = next_s();
        else if (a == "--tof") P.tof_release = next_i();
        else if (a == "--noise") P.noise_amp = next_d();
        else if (a == "--seed") P.seed = next_i();
        else if (a == "--out_json") P.out_json = next_s();
        else if (a == "--save_psi") P.save_psi = next_s();
        else if (a == "--save_proj") P.save_proj = next_s();
        else if (a == "--compute_sf") P.compute_sf = next_i();
        else if (a == "--verbose") P.verbose = next_i();
    }

    auto t0 = std::chrono::steady_clock::now();
    Solver3D S(P);

    // Initialize wavefunction
    std::vector<double> psi(S.nr, 0.0);
    if (P.init_type == "file" && !P.init_file.empty()) {
        std::ifstream fin(P.init_file, std::ios::binary);
        int fNx, fNy, fNz;
        fin.read((char*)&fNx, sizeof(int));
        fin.read((char*)&fNy, sizeof(int));
        fin.read((char*)&fNz, sizeof(int));
        if (fNx == P.Nx && fNy == P.Ny && fNz == P.Nz) {
            fin.read((char*)psi.data(), sizeof(double) * S.nr);
        } else {
            fprintf(stderr, "ERROR: init_file grid (%d,%d,%d) != (%d,%d,%d)\n", fNx, fNy, fNz, P.Nx, P.Ny, P.Nz);
            return 1;
        }
    } else {
        int n_drop = 0;
        if (P.init_type.rfind("array", 0) == 0) {
            n_drop = std::stoi(P.init_type.substr(5));
        }
        for (int ix = 0; ix < P.Nx; ix++) {
            double x = (ix - P.Nx * 0.5) * S.dx;
            for (int iy = 0; iy < P.Ny; iy++) {
                double y = (iy - P.Ny * 0.5) * S.dy;
                for (int iz = 0; iz < P.Nz; iz++) {
                    double z = (iz - P.Nz * 0.5) * S.dz;
                    size_t idx = ((size_t)ix * P.Ny + iy) * P.Nz + iz;
                    if (P.init_type == "gas") {
                        double val = std::exp(-0.5 * (x * x / (P.init_sx * P.init_sx)
                                                     + y * y / (P.init_sy * P.init_sy)
                                                     + z * z / (P.init_sz * P.init_sz)));
                        psi[idx] = val;
                    } else if (P.init_type == "droplet") {
                        // Compact pancake/disc in y-z plane, narrow in x
                        double sx = std::min(0.4, 0.2 * P.init_sx), sy = 1.2 * P.init_sy, sz = 0.9 * P.init_sz;
                        psi[idx] = std::exp(-0.5 * (x * x / (sx * sx) + y * y / (sy * sy) + z * z / (sz * sz)));
                    } else if (n_drop >= 2) {
                        double s = 0.0;
                        double sx_d = std::min(0.65, 0.35 * P.init_sep);
                        for (int k = 0; k < n_drop; k++) {
                            double xk = (k - 0.5 * (n_drop - 1)) * P.init_sep;
                            double w = 1.0 - 0.15 * std::abs(k - 0.5 * (n_drop - 1)) / std::max(1.0, 0.5 * n_drop);
                            s += w * std::exp(-0.5 * ((x - xk) * (x - xk) / (sx_d * sx_d)
                                                    + y * y / (P.init_sy * P.init_sy)
                                                    + z * z / (P.init_sz * P.init_sz)));
                        }
                        // Add tiny smooth background bridge
                        s += 0.05 * std::exp(-0.5 * (x * x / (P.init_sx * P.init_sx * 2.0)
                                                   + y * y / (P.init_sy * P.init_sy)
                                                   + z * z / (P.init_sz * P.init_sz)));
                        psi[idx] = s;
                    } else if (P.init_type == "modulated") {
                        double env = std::exp(-0.5 * (x * x / (P.init_sx * P.init_sx)
                                                    + y * y / (P.init_sy * P.init_sy)
                                                    + z * z / (P.init_sz * P.init_sz)));
                        psi[idx] = env * (1.0 + P.init_mod_amp * std::cos(2.0 * PI * x / P.init_sep));
                    } else {
                        psi[idx] = std::exp(-0.5 * (x * x + y * y + z * z));
                    }
                }
            }
        }
    }

    if (P.noise_amp > 0.0) {
        uint64_t rng = (uint64_t)P.seed * 6364136223846793005ULL + 1442695040888963407ULL;
        for (size_t i = 0; i < S.nr; i++) psi[i] *= (1.0 + P.noise_amp * rand_norm(rng));
    }
    S.normalize(psi, P.N);

    Solver3D::EvalResult ev = {0,0,0,0,0,0,0,0,0};
    std::vector<double> n(S.nr, 0.0);
    double E_phase_tot = 0.0;

    if (P.mode == "ground") {
        if (P.sym_even) S.symmetrize_even(psi);
        ev = S.minimize_pcg(psi, P.N, P.max_iter, P.tol_res, P.tol_dE, P.verbose, P.strict_tol, P.nonneg);
        for (size_t i = 0; i < S.nr; i++) n[i] = psi[i] * psi[i];
    } else if (P.mode == "newton") {
        ev = S.solve_newton_gmres(psi, P.N, P.newton_max_iter, P.gmres_dim, P.tol_res, P.verbose, P.sym_even);
        for (size_t i = 0; i < S.nr; i++) n[i] = psi[i] * psi[i];
    } else if (P.mode == "ramp" || P.mode == "tof") {
        std::vector<std::complex<double>> psic(S.nr);
        uint64_t rng = (uint64_t)P.seed * 6364136223846793005ULL + 1ULL;
        for (size_t i = 0; i < S.nr; i++) {
            double ph = (P.noise_amp > 0.0) ? (P.noise_amp * rand_norm(rng)) : 0.0;
            psic[i] = std::complex<double>(psi[i] * std::cos(ph), psi[i] * std::sin(ph));
        }
        S.run_realtime(psic, P);
        double ek_complex = S.compute_complex_kin(psic);
        for (size_t i = 0; i < S.nr; i++) {
            n[i] = std::norm(psic[i]);
            psi[i] = std::sqrt(n[i]);
        }
        std::vector<double> Hpsi;
        ev = S.eval_Hpsi(psi, Hpsi, P.N);
        E_phase_tot = std::max(0.0, ek_complex - ev.E_kin);
    }

    Solver3D::StabilityResult stab;
    if (P.compute_stability && (P.mode == "ground" || P.mode == "newton")) {
        stab = S.compute_stability_spectrum(psi, P.N, P.compute_stability);
    }

    // Save wavefunction if requested
    if (!P.save_psi.empty()) {
        std::ofstream fout(P.save_psi, std::ios::binary);
        fout.write((char*)&P.Nx, sizeof(int));
        fout.write((char*)&P.Ny, sizeof(int));
        fout.write((char*)&P.Nz, sizeof(int));
        fout.write((char*)psi.data(), sizeof(double) * S.nr);
    }

    // Diagnostics: RMS widths, peak density, boundary density, 1D integrated profiles, droplet peaks
    double x2 = 0, y2 = 0, z2 = 0, xm = 0, ym = 0, zm = 0, n_peak = 0, n_edge = 0, n_sum = 0;
    std::vector<double> nx1d(P.Nx, 0.0), ny1d(P.Ny, 0.0), nz1d(P.Nz, 0.0);
    std::vector<double> nxy(P.Nx * P.Ny, 0.0);
    for (int ix = 0; ix < P.Nx; ix++) {
        double x = (ix - P.Nx * 0.5) * S.dx;
        for (int iy = 0; iy < P.Ny; iy++) {
            double y = (iy - P.Ny * 0.5) * S.dy;
            for (int iz = 0; iz < P.Nz; iz++) {
                double z = (iz - P.Nz * 0.5) * S.dz;
                double ni = n[((size_t)ix * P.Ny + iy) * P.Nz + iz];
                if (ni > n_peak) n_peak = ni;
                if (ix == 0 || ix == P.Nx - 1 || iy == 0 || iy == P.Ny - 1 || iz == 0 || iz == P.Nz - 1) {
                    if (ni > n_edge) n_edge = ni;
                }
                n_sum += ni;
                xm += x * ni; ym += y * ni; zm += z * ni;
                x2 += x * x * ni; y2 += y * y * ni; z2 += z * z * ni;
                nx1d[ix] += ni * S.dy * S.dz;
                ny1d[iy] += ni * S.dx * S.dz;
                nz1d[iz] += ni * S.dx * S.dy;
                nxy[ix * P.Ny + iy] += ni * S.dz;
            }
        }
    }
    double norm_chk = n_sum * S.dV;
    xm /= n_sum; ym /= n_sum; zm /= n_sum;
    double sig_x = std::sqrt(std::max(0.0, x2 / n_sum - xm * xm));
    double sig_y = std::sqrt(std::max(0.0, y2 / n_sum - ym * ym));
    double sig_z = std::sqrt(std::max(0.0, z2 / n_sum - zm * zm));

    // Peak detection along x in nx1d
    double nx_max = *std::max_element(nx1d.begin(), nx1d.end());
    std::vector<int> peaks;
    for (int ix = 2; ix < P.Nx - 2; ix++) {
        if (nx1d[ix] > 0.05 * nx_max && nx1d[ix] >= nx1d[ix - 1] && nx1d[ix] > nx1d[ix + 1]
            && nx1d[ix] >= nx1d[ix - 2] && nx1d[ix] >= nx1d[ix + 2]) {
            peaks.push_back(ix);
        }
    }
    int n_peaks = (int)peaks.size();
    double contrast = 0.0, contrast_center = 0.0;
    double fs_leggett_1d = 1.0, fs_leggett_3d = 1.0, fs_twist = 1.0, fs_rot_z = 1.0;
    double k_peak_x = 0.0, S_sub = 0.0;

    if (n_peaks >= 2) {
        // Compute contrast between central adjacent peaks AND min/max across all peaks
        double max_c = 0.0;
        for (int p = 0; p < n_peaks - 1; p++) {
            int i0 = peaks[p], i1 = peaks[p + 1];
            double nmin = nx1d[i0];
            for (int ix = i0; ix <= i1; ix++) nmin = std::min(nmin, nx1d[ix]);
            double nmax_pair = std::min(nx1d[i0], nx1d[i1]);
            double c = (nmax_pair - nmin) / (nmax_pair + nmin + 1e-30);
            if (c > max_c) max_c = c;
            // Central pair (closest to center)
            int mid = (i0 + i1) / 2;
            if (std::abs(mid - P.Nx / 2) <= (i1 - i0)) contrast_center = std::max(contrast_center, c);
        }
        contrast = max_c;

        // 1D & 3D Leggett bounds and exact phase-twist SF between outermost peaks [peaks.front(), peaks.back()]
        int ix0 = peaks.front(), ix1 = peaks.back();
        double L_arr = (ix1 - ix0) * S.dx;
        double avg_n = 0.0, avg_inv_n = 0.0;
        for (int ix = ix0; ix < ix1; ix++) {
            double nm = 0.5 * (nx1d[ix] + nx1d[ix + 1]);
            avg_n += nm * S.dx;
            avg_inv_n += S.dx / std::max(nm, 1e-30);
        }
        fs_leggett_1d = (L_arr * L_arr) / (avg_n * avg_inv_n);

        // 3D Leggett upper bound: (L_arr^2 / N_arr) * int dy dz (int_{x0}^{x1} dx / n(x,y,z))^{-1}
        double sum_3d = 0.0;
        for (int iy = 0; iy < P.Ny; iy++) {
            for (int iz = 0; iz < P.Nz; iz++) {
                double inv_int = 0.0;
                bool ok = true;
                for (int ix = ix0; ix < ix1; ix++) {
                    double nm = 0.5 * (n[((size_t)ix * P.Ny + iy) * P.Nz + iz] + n[((size_t)(ix + 1) * P.Ny + iy) * P.Nz + iz]);
                    if (nm < 1e-24 * n_peak) { ok = false; break; }
                    inv_int += S.dx / nm;
                }
                if (ok && inv_int > 0.0) sum_3d += (S.dy * S.dz) / inv_int;
            }
        }
        fs_leggett_3d = (L_arr * L_arr / avg_n) * sum_3d;

        if (P.compute_sf) {
            fs_twist = S.solve_twist_sf(n, ix0, ix1);
        }
    }
    if (P.compute_sf) {
        fs_rot_z = S.solve_rot_z_sf(n);
    }

    // 1D structure factor S(kx) = |int nx1d(x) exp(-i kx x) dx / N|^2; find subdominant peak kx > 0
    {
        int Nk = 400;
        double dk = 0.05; // in 1/L0
        std::vector<double> Sk(Nk, 0.0);
        for (int ik = 0; ik < Nk; ik++) {
            double kx = ik * dk;
            double re = 0.0, im = 0.0;
            for (int ix = 0; ix < P.Nx; ix++) {
                double x = (ix - P.Nx * 0.5) * S.dx;
                re += nx1d[ix] * std::cos(kx * x);
                im -= nx1d[ix] * std::sin(kx * x);
            }
            re *= S.dx / norm_chk; im *= S.dx / norm_chk;
            Sk[ik] = re * re + im * im;
        }
        for (int ik = 2; ik < Nk - 1; ik++) {
            if (Sk[ik] > Sk[ik - 1] && Sk[ik] > Sk[ik + 1] && Sk[ik] > S_sub) {
                S_sub = Sk[ik];
                k_peak_x = ik * dk;
            }
        }
    }

    if (!P.save_proj.empty()) {
        std::ofstream fp(P.save_proj);
        fp << "# nx1d: x nx\n";
        for (int ix = 0; ix < P.Nx; ix++) {
            double x = (ix - P.Nx * 0.5) * S.dx;
            fp << x << " " << nx1d[ix] << "\n";
        }
        fp << "# nxy: Nx=" << P.Nx << " Ny=" << P.Ny << "\n";
        for (int ix = 0; ix < P.Nx; ix++) {
            for (int iy = 0; iy < P.Ny; iy++) {
                fp << nxy[ix * P.Ny + iy] << (iy + 1 == P.Ny ? "\n" : " ");
            }
        }
    }

    double psi_min_val = *std::min_element(psi.begin(), psi.end());
    double psi_max_val = *std::max_element(psi.begin(), psi.end());
    double psi_min_ratio = (psi_max_val > 0.0) ? (psi_min_val / psi_max_val) : 0.0;
    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    double as_u = P.physical ? (P.as_val * A0 / S.L0_m) : P.as_val;
    double ad2_u = P.physical ? (P.ad2_val * A0 / S.L0_m) : P.ad2_val;
    double gas_param_as = n_peak * as_u * as_u * as_u;
    double gas_param_ad2 = n_peak * std::abs(ad2_u * ad2_u * ad2_u);

    double nK_fac = S.E0_J / KB * 1e9;
    std::ostringstream js;
    js.precision(10);
    js << "{\n"
       << "  \"Nx\": " << P.Nx << ", \"Ny\": " << P.Ny << ", \"Nz\": " << P.Nz << ",\n"
       << "  \"Lx\": " << P.Lx << ", \"Ly\": " << P.Ly << ", \"Lz\": " << P.Lz << ",\n"
       << "  \"N\": " << P.N << ", \"fx\": " << P.fx << ", \"fy\": " << P.fy << ", \"fz\": " << P.fz << ",\n"
       << "  \"as\": " << P.as_val << ", \"ad0\": " << P.ad0_val << ", \"ad2\": " << P.ad2_val << ", \"r_core\": " << P.r_core << ",\n"
       << "  \"lhy_mode\": " << P.lhy_mode << ", \"init\": \"" << P.init_type << "\", \"mode\": \"" << P.mode << "\",\n"
       << "  \"E_tot\": " << ev.E_tot << ", \"E_per_N\": " << ev.E_tot / P.N << ",\n"
       << "  \"E_kin\": " << ev.E_kin << ", \"E_trap\": " << ev.E_trap << ", \"E_con\": " << ev.E_con
       << ", \"E_dd\": " << ev.E_dd << ", \"E_lhy\": " << ev.E_lhy << ", \"E_g2\": " << ev.E_g2 << ",\n"
       << "  \"mu\": " << ev.mu << ", \"res_norm\": " << ev.res_norm << ", \"psi_min_ratio\": " << psi_min_ratio << ",\n"
       << "  \"E_per_N_nK\": " << (ev.E_tot / P.N) * nK_fac << ",\n"
       << "  \"E_phase_per_N_nK\": " << (E_phase_tot / P.N) * nK_fac << ",\n"
       << "  \"E_complex_per_N_nK\": " << ((ev.E_tot + E_phase_tot) / P.N) * nK_fac << ",\n"
       << "  \"sig_x\": " << sig_x << ", \"sig_y\": " << sig_y << ", \"sig_z\": " << sig_z << ",\n"
       << "  \"n_peak\": " << n_peak << ", \"n_edge_ratio\": " << (n_edge / std::max(1e-30, n_peak)) << ",\n"
       << "  \"n_peak_as3\": " << gas_param_as << ", \"n_peak_ad2_3\": " << gas_param_ad2 << ",\n"
       << "  \"n_peaks\": " << n_peaks << ", \"contrast\": " << contrast << ", \"contrast_center\": " << contrast_center << ",\n"
       << "  \"fs_leggett_1d\": " << fs_leggett_1d << ", \"fs_leggett_3d\": " << fs_leggett_3d
       << ", \"fs_twist\": " << fs_twist << ", \"fs_rot_z\": " << fs_rot_z << ",\n"
       << "  \"k_peak_x\": " << k_peak_x << ", \"S_sub\": " << S_sub << ",\n";
    if (P.compute_stability) {
        js << "  \"lplus_lam_min\": " << stab.lam_min << ", \"lplus_lam_min_nK\": " << stab.lam_min * nK_fac
           << ", \"lplus_lam_min_res\": " << stab.lam_min_res << ",\n"
           << "  \"lplus_lam_2_nK\": " << stab.lam_2 * nK_fac << ", \"lplus_lam_2_res\": " << stab.lam_2_res << ",\n"
           << "  \"lminus_lam_min_nK\": " << stab.lminus_lam_min * nK_fac << ", \"lminus_lam_min_res\": " << stab.lminus_lam_min_res << ",\n"
           << "  \"lminus_rayleigh_nK\": " << stab.lminus_rayleigh * nK_fac << ", \"lplus_parity_x\": " << stab.parity_x
           << ", \"lplus_eig_sig_x\": " << stab.eig_sig_x << ",\n";
    }
    js << "  \"elapsed_s\": " << elapsed << "\n"
       << "}\n";

    if (!P.out_json.empty()) {
        std::ofstream fo(P.out_json);
        fo << js.str();
    }
    if (P.verbose >= 1) {
        printf("RESULT init=%-8s E/N=%+.6f (%.4f nK) res=%.1e n_pk=%.3f pk=%d C=%.4f fs_tw=%.4f fs_L1=%.4f fs_L3=%.4f fs_rz=%.4f sig=(%.3f,%.3f,%.3f) dt=%.2fs\n",
               P.init_type.c_str(), ev.E_tot / P.N, (ev.E_tot / P.N) * (S.E0_J / KB * 1e9),
               ev.res_norm, n_peak, n_peaks, contrast, fs_twist, fs_leggett_1d, fs_leggett_3d, fs_rot_z,
               sig_x, sig_y, sig_z, elapsed);
    }
    return 0;
}
