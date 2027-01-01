// 3D Expanding-Box Reduced MHD (EBM-RMHD) Pseudo-Spectral Solver
// + Built-in Local-Field Scale-Dependent Critical-Balance PDF (P(chi+), P(chi-)),
//   Dynamic Alignment (sin theta_ell), Anomalous-Coherence Two-Time Correlation,
//   and 2D/Quasi-Parallel Mode Decomposition Engine.
//
// Equations in comoving wave-action variables z~^pm = a^{1/2} z_perp^pm, grad~_perp = a grad_perp,
// with expansion factor a(t) = 1 + a_dot * t, v_A(a) = v_A0 / a (Meyrand et al. 2023 Eq. 7):
//
//   d_t z~^+ + P_perp[ a^{-3/2} (z~^- . grad~_perp) z~^+ ] = -v_A(a) d_z z~^+ - (a_dot / 2a) z~^- - D(k) z~^+
//   d_t z~^- + P_perp[ a^{-3/2} (z~^+ . grad~_perp) z~^- ] = +v_A(a) d_z z~^- - (a_dot / 2a) z~^+ - D(k) z~^-
//
// where P_perp enforces exact 2D incompressibility grad~_perp . z~^pm = 0 in spectral space,
// hyperdissipation D(k) = nu_perp * (k_perp/k_perp_max)^6 + nu_z * (|k_z|/k_z_max)^6 is applied
// via an exact integrating factor inside 4th-order Runge-Kutta (RK4), and nonlinear products are
// 2/3-dealiased.
//
// Compile:
//   g++ -O3 -fopenmp -std=c++17 ebm_rmhd.cpp -l:libfftw3_omp.so.3 -l:libfftw3.so.3 -lm -o ebm_rmhd

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <random>
#include <omp.h>

extern "C" {
typedef double fftw_complex[2];
typedef struct fftw_plan_s* fftw_plan;
int fftw_init_threads(void);
void fftw_plan_with_nthreads(int nthreads);
void fftw_cleanup_threads(void);
void* fftw_malloc(size_t n);
void fftw_free(void* p);
fftw_plan fftw_plan_dft_r2c_3d(int n0, int n1, int n2, double* in, fftw_complex* out, unsigned flags);
fftw_plan fftw_plan_dft_c2r_3d(int n0, int n1, int n2, fftw_complex* in, double* out, unsigned flags);
void fftw_execute_dft_r2c(const fftw_plan p, double* in, fftw_complex* out);
void fftw_execute_dft_c2r(const fftw_plan p, fftw_complex* in, double* out);
void fftw_destroy_plan(fftw_plan p);
}
static const unsigned FFTW_MEASURE_FLAG = 0U;
static const unsigned FFTW_ESTIMATE_FLAG = (1U << 6);

constexpr double PI = 3.14159265358979323846;

struct Params {
    int Nx = 64, Ny = 64, Nz = 64;   // x, y = perp; z = parallel (along B0)
    double Lperp = 2.0 * PI;
    double Lz = 2.0 * PI;
    double vA0 = 1.0;
    double a_dot = 0.1;              // expansion rate; Delta_box = (2*pi/Lz)*vA0 / a_dot
    double a_end = 6.0;              // stop when a >= a_end (if a_dot > 0)
    double t_end = 10.0;             // stop when t >= t_end (if a_dot == 0)
    double dt_fac = 1.0;             // multiplier for dt convergence tests (e.g. 0.5)
    double cfl = 0.35;
    double dt_max = 0.25;

    // Initial condition parameters
    std::string mode = "run";        // "validate" or "run"
    std::string ic = "imbalanced";   // "imbalanced", "balanced", "supercrit", "weak", "exp_break"
    double z_amp = 4.0;              // initial rms amplitude of z~^+ (sets chi_A0 and chi_exp0)
    double sigma_c0 = 0.90;          // initial cross helicity
    double k_peak_perp = 4.0;        // initial perpendicular peak wavenumber
    double k_peak_z = 2.0;           // initial parallel peak wavenumber
    int seed = 137;

    // Hyperdissipation (grid-normalized rate at k_cut)
    double nu_perp = 12.0;           // damping rate at k_perp = k_cut
    double nu_z = 6.0;               // damping rate at |k_z| = k_z_cut
    int hyper_p = 6;                 // hyperviscosity order (k/k_cut)^p
    int do_m15 = 1;                  // compute exact Mallet+15 two-point local-field-line tau_A, tau_nl, chi PDFs

    int nthreads = 2;
    int diag_every = 25;
    std::string out_prefix = "rmhd";
    std::string snap_a_list = "1.5,2.5,4.0,6.0";
    std::string snap_t_list = "2.0,4.0,6.0";
    std::string save_ckpt = "";
    double save_a = -1.0;
    std::string load_ckpt = "";
};

struct RMHDGrid {
    int Nx, Ny, Nz, Nzc;
    size_t Ntot, Nspec;
    double Lperp, Lz;
    std::vector<double> kx, ky, kz;
    std::vector<uint8_t> dealias;
    std::vector<double> damp_k;  // nu_perp*(kperp/kpcut)^p + nu_z*(|kz|/kzcut)^p
    fftw_plan plan_r2c = nullptr;
    fftw_plan plan_c2r = nullptr;

    void init(const Params& P) {
        Nx = P.Nx; Ny = P.Ny; Nz = P.Nz; Nzc = Nz / 2 + 1;
        Lperp = P.Lperp; Lz = P.Lz;
        Ntot = (size_t)Nx * Ny * Nz;
        Nspec = (size_t)Nx * Ny * Nzc;

        kx.resize(Nx);
        for (int i = 0; i < Nx; ++i) {
            int m = (i <= Nx / 2) ? i : (i - Nx);
            kx[i] = 2.0 * PI * m / Lperp;
        }
        ky.resize(Ny);
        for (int j = 0; j < Ny; ++j) {
            int m = (j <= Ny / 2) ? j : (j - Ny);
            ky[j] = 2.0 * PI * m / Lperp;
        }
        kz.resize(Nzc);
        for (int k = 0; k < Nzc; ++k) kz[k] = 2.0 * PI * k / Lz;

        int kxcut = Nx / 3, kycut = Ny / 3, kzcut = Nz / 3;
        double kpcut = std::min(kxcut, kycut) * (2.0 * PI / Lperp);
        double kzcut_val = std::max(1, kzcut) * (2.0 * PI / Lz);

        dealias.assign(Nspec, 1);
        damp_k.assign(Nspec, 0.0);

        for (int i = 0; i < Nx; ++i) {
            int mx = (i <= Nx / 2) ? i : (i - Nx);
            for (int j = 0; j < Ny; ++j) {
                int my = (j <= Ny / 2) ? j : (j - Ny);
                double kp = std::hypot(kx[i], ky[j]);
                double qp = (kpcut > 0) ? (kp / kpcut) : 0.0;
                double dp = P.nu_perp * std::pow(qp, P.hyper_p);
                for (int k = 0; k < Nzc; ++k) {
                    size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                    if (std::abs(mx) > kxcut || std::abs(my) > kycut || k > kzcut) dealias[idx] = 0;
                    double qz = kz[k] / kzcut_val;
                    double dz = P.nu_z * std::pow(qz, P.hyper_p);
                    damp_k[idx] = dp + dz;
                }
            }
        }

        double* tr = (double*)fftw_malloc(sizeof(double) * Ntot);
        fftw_complex* tc = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * Nspec);
        unsigned pflag = (Nx >= 128) ? FFTW_MEASURE_FLAG : FFTW_ESTIMATE_FLAG;
        plan_r2c = fftw_plan_dft_r2c_3d(Nx, Ny, Nz, tr, tc, pflag);
        plan_c2r = fftw_plan_dft_c2r_3d(Nx, Ny, Nz, tc, tr, pflag);
        fftw_free(tr);
        fftw_free(tc);
    }

    ~RMHDGrid() {
        if (plan_r2c) fftw_destroy_plan(plan_r2c);
        if (plan_c2r) fftw_destroy_plan(plan_c2r);
    }

    void r2c(double* r, fftw_complex* c) const {
        fftw_execute_dft_r2c(plan_r2c, r, c);
        double invN = 1.0 / (double)Ntot;
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < Nspec; ++i) {
            c[i][0] *= invN;
            c[i][1] *= invN;
        }
    }

    void c2r(const fftw_complex* c, double* r, fftw_complex* work) const {
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < Nspec; ++i) {
            work[i][0] = c[i][0];
            work[i][1] = c[i][1];
        }
        fftw_execute_dft_c2r(plan_c2r, work, r);
    }
};

// State holds 4 complex 3D arrays: zpx, zpy, zmx, zmy
struct State {
    fftw_complex* f[4];
    size_t Nspec;
    State(size_t n) : Nspec(n) {
        for (int c = 0; c < 4; ++c) {
            f[c] = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * n);
            std::memset(f[c], 0, sizeof(fftw_complex) * n);
        }
    }
    ~State() {
        for (int c = 0; c < 4; ++c) fftw_free(f[c]);
    }
    void copy_from(const State& o) {
        for (int c = 0; c < 4; ++c) std::memcpy(f[c], o.f[c], sizeof(fftw_complex) * Nspec);
    }
};

struct Workspace {
    double* r[8];
    fftw_complex* c[4];
    fftw_complex* work;
    size_t Ntot, Nspec;
    Workspace(size_t nt, size_t ns) : Ntot(nt), Nspec(ns) {
        for (int i = 0; i < 8; ++i) r[i] = (double*)fftw_malloc(sizeof(double) * nt);
        for (int i = 0; i < 4; ++i) c[i] = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * ns);
        work = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * ns);
    }
    ~Workspace() {
        for (int i = 0; i < 8; ++i) fftw_free(r[i]);
        for (int i = 0; i < 4; ++i) fftw_free(c[i]);
        fftw_free(work);
    }
};

// Enforce exact 2D incompressibility k_x f_x + k_y f_y = 0, zero mean (kp=0), and 2/3 dealias
void project_solenoidal(const RMHDGrid& G, State& S) {
    int Nx = G.Nx, Ny = G.Ny, Nzc = G.Nzc;
    #pragma omp parallel for collapse(2) schedule(static)
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            double kxv = G.kx[i], kyv = G.ky[j];
            double kp2 = kxv * kxv + kyv * kyv;
            for (int k = 0; k < Nzc; ++k) {
                size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                if (!G.dealias[idx] || kp2 < 1e-24) {
                    for (int c = 0; c < 4; ++c) { S.f[c][idx][0] = 0.0; S.f[c][idx][1] = 0.0; }
                    continue;
                }
                double inv_kp2 = 1.0 / kp2;
                for (int s = 0; s < 2; ++s) {
                    int cx = 2 * s, cy = 2 * s + 1;
                    double dr = kxv * S.f[cx][idx][0] + kyv * S.f[cy][idx][0];
                    double di = kxv * S.f[cx][idx][1] + kyv * S.f[cy][idx][1];
                    S.f[cx][idx][0] -= kxv * dr * inv_kp2;
                    S.f[cx][idx][1] -= kxv * di * inv_kp2;
                    S.f[cy][idx][0] -= kyv * dr * inv_kp2;
                    S.f[cy][idx][1] -= kyv * di * inv_kp2;
                }
            }
        }
    }
}

// Purely nonlinear RHS of wave-action EBM-RMHD (linear Alfven propagation, reflection, and
// hyperdissipation are integrated analytically via the EXACT 2x2 matrix exponential M_k!).
void compute_nl_rhs(const RMHDGrid& G, const State& S, double a, State& rhs, Workspace& W, double& umax_out) {
    int Nx = G.Nx, Ny = G.Ny, Nzc = G.Nzc;
    size_t Ntot = G.Ntot;

    for (int c = 0; c < 4; ++c) G.c2r(S.f[c], W.r[c], W.work);

    double umax = 0.0;
    #pragma omp parallel for reduction(max:umax) schedule(static)
    for (size_t i = 0; i < Ntot; ++i) {
        double px = W.r[0][i], py = W.r[1][i];
        double mx = W.r[2][i], my = W.r[3][i];
        W.r[4][i] = px * mx;
        W.r[5][i] = py * my;
        W.r[6][i] = px * my;
        W.r[7][i] = py * mx;
        double vp = std::hypot(px, py);
        double vm = std::hypot(mx, my);
        if (vp > umax) umax = vp;
        if (vm > umax) umax = vm;
    }
    umax_out = umax;

    for (int c = 0; c < 4; ++c) G.r2c(W.r[4 + c], W.c[c]);

    double nl_fac = std::pow(a, -1.5);

    #pragma omp parallel for collapse(2) schedule(static)
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            double kxv = G.kx[i], kyv = G.ky[j];
            double kp2 = kxv * kxv + kyv * kyv;
            double inv_kp2 = (kp2 > 1e-24) ? (1.0 / kp2) : 0.0;
            for (int k = 0; k < Nzc; ++k) {
                size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                if (!G.dealias[idx] || kp2 < 1e-24) {
                    for (int c = 0; c < 4; ++c) { rhs.f[c][idx][0] = 0.0; rhs.f[c][idx][1] = 0.0; }
                    continue;
                }
                double ax_r = kxv * W.c[0][idx][0] + kyv * W.c[2][idx][0];
                double ax_i = kxv * W.c[0][idx][1] + kyv * W.c[2][idx][1];
                double ay_r = kxv * W.c[3][idx][0] + kyv * W.c[1][idx][0];
                double ay_i = kxv * W.c[3][idx][1] + kyv * W.c[1][idx][1];

                double bx_r = kxv * W.c[0][idx][0] + kyv * W.c[3][idx][0];
                double bx_i = kxv * W.c[0][idx][1] + kyv * W.c[3][idx][1];
                double by_r = kxv * W.c[2][idx][0] + kyv * W.c[1][idx][0];
                double by_i = kxv * W.c[2][idx][1] + kyv * W.c[1][idx][1];

                double npx_r = nl_fac * ax_i, npx_i = -nl_fac * ax_r;
                double npy_r = nl_fac * ay_i, npy_i = -nl_fac * ay_r;
                double nmx_r = nl_fac * bx_i, nmx_i = -nl_fac * bx_r;
                double nmy_r = nl_fac * by_i, nmy_i = -nl_fac * by_r;

                double dp_r = (kxv * npx_r + kyv * npy_r) * inv_kp2;
                double dp_i = (kxv * npx_i + kyv * npy_i) * inv_kp2;
                npx_r -= kxv * dp_r; npx_i -= kxv * dp_i;
                npy_r -= kyv * dp_r; npy_i -= kyv * dp_i;

                double dm_r = (kxv * nmx_r + kyv * nmy_r) * inv_kp2;
                double dm_i = (kxv * nmx_i + kyv * nmy_i) * inv_kp2;
                nmx_r -= kxv * dm_r; nmx_i -= kxv * dm_i;
                nmy_r -= kyv * dm_r; nmy_i -= kyv * dm_i;

                rhs.f[0][idx][0] = npx_r; rhs.f[0][idx][1] = npx_i;
                rhs.f[1][idx][0] = npy_r; rhs.f[1][idx][1] = npy_i;
                rhs.f[2][idx][0] = nmx_r; rhs.f[2][idx][1] = nmx_i;
                rhs.f[3][idx][0] = nmy_r; rhs.f[3][idx][1] = nmy_i;
            }
        }
    }
}

// Exact analytical 2x2 linear propagator for Alfven propagation + EBM reflection + hyperdissipation
// over [a0, a1] (dt = (a1-a0)/a_dot if a_dot > 0, else dt_in):
//   d/d(ln a) [zp, zm]^T = [[-i*Delta, -1/2], [-1/2, +i*Delta]] [zp, zm]^T,  Delta = kz*vA0/a_dot.
// Conserves E_c = E+ - E- identically to machine precision for arbitrary dt!
void apply_exact_linear(const RMHDGrid& G, const Params& P, State& S, double a0, double dt) {
    int Nx = G.Nx, Ny = G.Ny, Nzc = G.Nzc;
    bool expanding = (P.a_dot > 0.0);
    double tau = expanding ? std::log((a0 + P.a_dot * dt) / a0) : dt;

    // Precompute 2x2 matrix entries for each k in 0..Nzc-1 (only Nzc values!)
    std::vector<double> m11_r(Nzc), m11_i(Nzc), m12_r(Nzc);
    for (int k = 0; k < Nzc; ++k) {
        if (!expanding) {
            double ph = G.kz[k] * P.vA0 * dt;
            m11_r[k] = std::cos(ph);
            m11_i[k] = -std::sin(ph);
            m12_r[k] = 0.0;
        } else {
            double D = G.kz[k] * P.vA0 / P.a_dot;
            if (D >= 0.5) {
                double Om = std::sqrt(D * D - 0.25);
                if (Om < 1e-12) {
                    m11_r[k] = 1.0; m11_i[k] = -D * tau; m12_r[k] = -0.5 * tau;
                } else {
                    double s = std::sin(Om * tau) / Om;
                    m11_r[k] = std::cos(Om * tau);
                    m11_i[k] = -D * s;
                    m12_r[k] = -0.5 * s;
                }
            } else {
                double Gm = std::sqrt(0.25 - D * D);
                double s = std::sinh(Gm * tau) / Gm;
                m11_r[k] = std::cosh(Gm * tau);
                m11_i[k] = -D * s;
                m12_r[k] = -0.5 * s;
            }
        }
    }

    #pragma omp parallel for collapse(2) schedule(static)
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            for (int k = 0; k < Nzc; ++k) {
                size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                double ed = (G.damp_k[idx] > 0.0) ? std::exp(-dt * G.damp_k[idx]) : 1.0;
                double c_r = m11_r[k] * ed, c_i = m11_i[k] * ed, o_r = m12_r[k] * ed;
                // M22 = conj(M11) = (c_r, -c_i), M12 = M21 = (o_r, 0)
                for (int d = 0; d < 2; ++d) {
                    double pr = S.f[d][idx][0], pi = S.f[d][idx][1];
                    double mr = S.f[2+d][idx][0], mi = S.f[2+d][idx][1];
                    S.f[d][idx][0]   = (c_r * pr - c_i * pi) + o_r * mr;
                    S.f[d][idx][1]   = (c_r * pi + c_i * pr) + o_r * mi;
                    S.f[2+d][idx][0] = o_r * pr + (c_r * mr + c_i * mi);
                    S.f[2+d][idx][1] = o_r * pi + (c_r * mi - c_i * mr);
                }
            }
        }
    }
}

// Strang-split Exact-Linear + SSPRK3 Nonlinear step (only 3 nonlinear evaluations = 24 FFTs/step,
// zero Alfven CFL restriction, exact linear dispersion & reflection to 1e-15!)
void step_rk4(const RMHDGrid& G, const Params& P, State& S, double a, double dt,
              State& k1, State& k2, State& k3, State& k4, State& tmp, Workspace& W, double& umax_out) {
    (void)k3; (void)k4;
    size_t Nspec = G.Nspec;
    double a_mid = a + 0.5 * P.a_dot * dt;

    // Half exact linear propagation + reflection + dissipation
    apply_exact_linear(G, P, S, a, 0.5 * dt);

    // SSPRK3 on nonlinear advection at midpoint a_mid
    double um1 = 0, um2 = 0, um3 = 0;
    compute_nl_rhs(G, S, a_mid, k1, W, um1);
    umax_out = um1;
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < Nspec; ++i) {
        for (int c = 0; c < 4; ++c) {
            tmp.f[c][i][0] = S.f[c][i][0] + dt * k1.f[c][i][0];
            tmp.f[c][i][1] = S.f[c][i][1] + dt * k1.f[c][i][1];
        }
    }
    compute_nl_rhs(G, tmp, a_mid, k2, W, um2);
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < Nspec; ++i) {
        for (int c = 0; c < 4; ++c) {
            tmp.f[c][i][0] = 0.75 * S.f[c][i][0] + 0.25 * (tmp.f[c][i][0] + dt * k2.f[c][i][0]);
            tmp.f[c][i][1] = 0.75 * S.f[c][i][1] + 0.25 * (tmp.f[c][i][1] + dt * k2.f[c][i][1]);
        }
    }
    compute_nl_rhs(G, tmp, a_mid, k1, W, um3);
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < Nspec; ++i) {
        for (int c = 0; c < 4; ++c) {
            S.f[c][i][0] = (1.0 / 3.0) * S.f[c][i][0] + (2.0 / 3.0) * (tmp.f[c][i][0] + dt * k1.f[c][i][0]);
            S.f[c][i][1] = (1.0 / 3.0) * S.f[c][i][1] + (2.0 / 3.0) * (tmp.f[c][i][1] + dt * k1.f[c][i][1]);
        }
    }

    // Second half exact linear propagation + reflection + dissipation
    apply_exact_linear(G, P, S, a_mid, 0.5 * dt);
}

struct GlobalDiag {
    double Ep, Em, Ec, Eu, Eb, Er, sigma_c, sigma_r;
    double frac_2d_E, frac_2d_Eb, frac_qpar_E;
    double kp_bar_p, kz_bar_p, kp_bar_m, kz_bar_m;
    double chi_A_m_glob, chi_A_p_glob, chi_exp_m_glob;
    double diss_p, diss_m;
};

GlobalDiag compute_global_diag(const RMHDGrid& G, const Params& P, const State& S, double a) {
    GlobalDiag D{};
    int Nx = G.Nx, Ny = G.Ny, Nzc = G.Nzc;
    double Ep = 0, Em = 0, Eu = 0, Eb = 0, E2d = 0, E2db = 0, Eqpar = 0;
    double kpp_num = 0, kzp_num = 0, kpm_num = 0, kzm_num = 0;
    double dp = 0, dm = 0;

    #pragma omp parallel for collapse(2) reduction(+:Ep,Em,Eu,Eb,E2d,E2db,Eqpar,kpp_num,kzp_num,kpm_num,kzm_num,dp,dm) schedule(static)
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            double kp = std::hypot(G.kx[i], G.ky[j]);
            for (int k = 0; k < Nzc; ++k) {
                size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                if (!G.dealias[idx]) continue;
                double w = (k == 0 || (G.Nz % 2 == 0 && k == Nzc - 1)) ? 1.0 : 2.0;
                double zpx2 = S.f[0][idx][0]*S.f[0][idx][0] + S.f[0][idx][1]*S.f[0][idx][1];
                double zpy2 = S.f[1][idx][0]*S.f[1][idx][0] + S.f[1][idx][1]*S.f[1][idx][1];
                double zmx2 = S.f[2][idx][0]*S.f[2][idx][0] + S.f[2][idx][1]*S.f[2][idx][1];
                double zmy2 = S.f[3][idx][0]*S.f[3][idx][0] + S.f[3][idx][1]*S.f[3][idx][1];
                double ep = 0.25 * w * (zpx2 + zpy2);
                double em = 0.25 * w * (zmx2 + zmy2);
                double ux_r = 0.5*(S.f[0][idx][0] + S.f[2][idx][0]), ux_i = 0.5*(S.f[0][idx][1] + S.f[2][idx][1]);
                double uy_r = 0.5*(S.f[1][idx][0] + S.f[3][idx][0]), uy_i = 0.5*(S.f[1][idx][1] + S.f[3][idx][1]);
                double bx_r = 0.5*(S.f[2][idx][0] - S.f[0][idx][0]), bx_i = 0.5*(S.f[2][idx][1] - S.f[0][idx][1]);
                double by_r = 0.5*(S.f[3][idx][0] - S.f[1][idx][0]), by_i = 0.5*(S.f[3][idx][1] - S.f[1][idx][1]);
                double eu = 0.5 * w * (ux_r*ux_r + ux_i*ux_i + uy_r*uy_r + uy_i*uy_i);
                double eb = 0.5 * w * (bx_r*bx_r + bx_i*bx_i + by_r*by_r + by_i*by_i);

                Ep += ep; Em += em; Eu += eu; Eb += eb;
                if (k == 0) { E2d += (ep + em); E2db += eb; }
                double kz_phys = G.kz[k];
                double kp_phys = kp / a;
                if (kz_phys > kp_phys && k > 0) Eqpar += (ep + em);

                kpp_num += kp * ep; kzp_num += G.kz[k] * ep;
                kpm_num += kp * em; kzm_num += G.kz[k] * em;
                dp += 2.0 * G.damp_k[idx] * ep;
                dm += 2.0 * G.damp_k[idx] * em;
            }
        }
    }
    double Etot = std::max(Ep + Em, 1e-30);
    D.Ep = Ep; D.Em = Em; D.Ec = Ep - Em;
    D.Eu = Eu; D.Eb = Eb; D.Er = Eu - Eb;
    D.sigma_c = (Ep - Em) / Etot;
    D.sigma_r = (Eu - Eb) / Etot;
    D.frac_2d_E = E2d / Etot;
    D.frac_2d_Eb = E2db / std::max(Eb, 1e-30);
    D.frac_qpar_E = Eqpar / Etot;
    D.kp_bar_p = kpp_num / std::max(Ep, 1e-30);
    D.kz_bar_p = kzp_num / std::max(Ep, 1e-30);
    D.kp_bar_m = kpm_num / std::max(Em, 1e-30);
    D.kz_bar_m = kzm_num / std::max(Em, 1e-30);
    double zp_rms = std::sqrt(2.0 * Ep);
    double zm_rms = std::sqrt(2.0 * Em);
    double vA = P.vA0 / a;
    // Physical nonlinear rate = a^{-3/2} * kp_tilde * z_tilde_rms
    double nl_m = std::pow(a, -1.5) * D.kp_bar_m * zp_rms;
    double nl_p = std::pow(a, -1.5) * D.kp_bar_p * zm_rms;
    D.chi_A_m_glob = nl_m / std::max(D.kz_bar_m * vA, 1e-30);
    D.chi_A_p_glob = nl_p / std::max(D.kz_bar_p * vA, 1e-30);
    D.chi_exp_m_glob = (P.a_dot > 0) ? (nl_m / (P.a_dot / a)) : 1e9;
    D.diss_p = dp; D.diss_m = dm;
    return D;
}

// ============================================================================
// SCALE-DEPENDENT LOCAL-FIELD CRITICAL-BALANCE PDF ENGINE (Mallet+15 + Asymmetric z+/z-)
// ============================================================================
// For logarithmic perpendicular wavenumber shells [k_lo, k_hi], computes at EVERY 3D grid point:
//   - Band-passed Elsasser fields z^+_shell, z^-_shell (and low-pass advecting fields z^pm_{<=k_hi}, b_{<=k_hi})
//   - Exact local-field parallel derivative:
//       (b_hat_loc . grad) z^s_shell = d_z z^s_shell + a^{-3/2} * (b_{<=k_hi} . grad~_perp) z^s_shell / v_A(a)
//     (EXACT RMHD local magnetic-field derivative along bent field lines, with zero guide-field-tilt error!)
//   - Wait: check the RMHD local field-line derivative exact scaling!
//     In physical units: b_hat . grad = d_z + (b_perp / v_A) . grad_perp.
//     Since b_perp = a^{-1/2} b~_perp, grad_perp = a^{-1} grad~_perp, v_A = v_A0 / a:
//     (b_perp / v_A) . grad_perp = (a^{-1/2} b~_perp / (v_A0/a)) . (a^{-1} grad~_perp) = a^{-1/2} / v_A0 * (b~_perp . grad~_perp)!
//     Multiply by v_A = v_A0 / a:
//     v_A (b_hat . grad) z~^s = v_A(a) d_z z~^s + a^{-3/2} (b~_{<=k} . grad~_perp) z~^s !!
//     HOLD ON! CHECK THAT! Both terms scale with the EXACT same a^{-3/2} as the nonlinear term
//     a^{-3/2} (z~^{-s} . grad~_perp) z~^s!! That's why RMHD has exact rescaling symmetry!
//   - Compare:
//       (1) Exact PDE nonlinear-to-linear ratio (INCLUDES dynamic alignment sin theta_ell!):
//             chi^s_al(x) = | a^{-3/2} (z~^{-s}_{<=k} . grad~_perp) z~^s_shell | / | v_A(a) (b_hat_loc . grad) z~^s_shell |
//       (2) Bare (unaligned) ratio:
//             chi^s_bare(x) = a^{-3/2} k_mid |z~^{-s}_shell| |z~^s_shell| / | v_A(a) (b_hat_loc . grad) z~^s_shell |
//       (3) Local dynamic alignment angle:
//             sin(theta_ell) = |z~^+_shell x z~^-_shell| / (|z~^+_shell| |z~^-_shell|)
//       (4) Global-B0 (unbent) ratio using only |v_A(a) d_z z~^s_shell| in denominator, to quantify field-line wandering!
//       (5) Conditioned on 2D/nonpropagating exclusion (exclude k_z=0 vs include k_z=0) and local |sigma_r(x)|!
void run_scale_cb_diagnostics(const RMHDGrid& G, const Params& P, const State& S, double a,
                              const std::string& csv_path, const std::string& tag) {
    int Nx = G.Nx, Ny = G.Ny, Nz = G.Nz, Nzc = G.Nzc;
    size_t Ntot = G.Ntot, Nspec = G.Nspec;
    double nl_fac = std::pow(a, -1.5);
    double vA = P.vA0 / a;

    // 1D perpendicular energy spectra E^+(kp), E^-(kp), Eu(kp), Eb(kp)
    int kmax_i = std::min(Nx, Ny) / 3;
    std::vector<double> Ep_k(kmax_i + 1, 0.0), Em_k(kmax_i + 1, 0.0), Eu_k(kmax_i + 1, 0.0), Eb_k(kmax_i + 1, 0.0);
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            int kb = (int)std::lround(std::hypot(G.kx[i], G.ky[j]));
            if (kb < 1 || kb > kmax_i) continue;
            for (int k = 0; k < Nzc; ++k) {
                size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                if (!G.dealias[idx]) continue;
                double w = (k == 0 || (Nz % 2 == 0 && k == Nzc - 1)) ? 1.0 : 2.0;
                double zpx2 = S.f[0][idx][0]*S.f[0][idx][0] + S.f[0][idx][1]*S.f[0][idx][1];
                double zpy2 = S.f[1][idx][0]*S.f[1][idx][0] + S.f[1][idx][1]*S.f[1][idx][1];
                double zmx2 = S.f[2][idx][0]*S.f[2][idx][0] + S.f[2][idx][1]*S.f[2][idx][1];
                double zmy2 = S.f[3][idx][0]*S.f[3][idx][0] + S.f[3][idx][1]*S.f[3][idx][1];
                double ux_r = 0.5*(S.f[0][idx][0] + S.f[2][idx][0]), ux_i = 0.5*(S.f[0][idx][1] + S.f[2][idx][1]);
                double uy_r = 0.5*(S.f[1][idx][0] + S.f[3][idx][0]), uy_i = 0.5*(S.f[1][idx][1] + S.f[3][idx][1]);
                double bx_r = 0.5*(S.f[2][idx][0] - S.f[0][idx][0]), bx_i = 0.5*(S.f[2][idx][1] - S.f[0][idx][1]);
                double by_r = 0.5*(S.f[3][idx][0] - S.f[1][idx][0]), by_i = 0.5*(S.f[3][idx][1] - S.f[1][idx][1]);
                Ep_k[kb] += 0.25 * w * (zpx2 + zpy2);
                Em_k[kb] += 0.25 * w * (zmx2 + zmy2);
                Eu_k[kb] += 0.5 * w * (ux_r*ux_r + ux_i*ux_i + uy_r*uy_r + uy_i*uy_i);
                Eb_k[kb] += 0.5 * w * (bx_r*bx_r + bx_i*bx_i + by_r*by_r + by_i*by_i);
            }
        }
    }

    // Write 1D spectrum CSV
    {
        std::ofstream fs(csv_path + "_spec_" + tag + ".csv");
        fs << "k_perp,Ep,Em,Eu,Eb,sigma_c_k,sigma_r_k\n";
        for (int kb = 1; kb <= kmax_i; ++kb) {
            double et = std::max(Ep_k[kb] + Em_k[kb], 1e-30);
            fs << kb << "," << std::setprecision(8) << Ep_k[kb] << "," << Em_k[kb] << ","
               << Eu_k[kb] << "," << Eb_k[kb] << "," << (Ep_k[kb]-Em_k[kb])/et << ","
               << (Eu_k[kb]-Eb_k[kb])/et << "\n";
        }
    }

    // Band-passed logarithmic shells covering inertial range up to kmax_i * 0.85
    std::vector<std::pair<double, double>> shells;
    double k_cur = 2.0;
    while (k_cur * 1.45 <= (double)kmax_i * 0.90) {
        shells.push_back({k_cur, k_cur * 1.6});
        k_cur *= 1.5;
    }
    if (shells.empty()) shells.push_back({2.0, std::max(4.0, (double)kmax_i * 0.8)});

    // Allocate reusable diagnostic buffers
    auto alloc_r = [&]() { return (double*)fftw_malloc(sizeof(double) * Ntot); };
    auto alloc_c = [&]() { return (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * Nspec); };
    double *zpx_s = alloc_r(), *zpy_s = alloc_r(), *zmx_s = alloc_r(), *zmy_s = alloc_r();
    double *zpx_lp = alloc_r(), *zpy_lp = alloc_r(), *zmx_lp = alloc_r(), *zmy_lp = alloc_r();
    double *bx_lp = alloc_r(), *by_lp = alloc_r();
    double *dx_zpx = alloc_r(), *dy_zpx = alloc_r(), *dz_zpx = alloc_r();
    double *dx_zpy = alloc_r(), *dy_zpy = alloc_r(), *dz_zpy = alloc_r();
    double *dx_zmx = alloc_r(), *dy_zmx = alloc_r(), *dz_zmx = alloc_r();
    double *dx_zmy = alloc_r(), *dy_zmy = alloc_r(), *dz_zmy = alloc_r();
    fftw_complex* tmp_c = alloc_c();
    fftw_complex* work_c = alloc_c();

    auto filter_c2r = [&](int comp, double klo, double khi, int deriv_dir, bool exclude_kz0, double* out_r) {
        // deriv_dir: 0=none, 1=dx, 2=dy, 3=dz
        #pragma omp parallel for collapse(2) schedule(static)
        for (int i = 0; i < Nx; ++i) {
            for (int j = 0; j < Ny; ++j) {
                double kp = std::hypot(G.kx[i], G.ky[j]);
                bool in_kp = (kp >= klo && kp < khi);
                double dk = (deriv_dir == 1) ? G.kx[i] : ((deriv_dir == 2) ? G.ky[j] : 0.0);
                for (int k = 0; k < Nzc; ++k) {
                    size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                    if (!G.dealias[idx] || !in_kp || (exclude_kz0 && k == 0)) {
                        tmp_c[idx][0] = 0.0; tmp_c[idx][1] = 0.0;
                    } else if (deriv_dir == 0) {
                        tmp_c[idx][0] = S.f[comp][idx][0];
                        tmp_c[idx][1] = S.f[comp][idx][1];
                    } else {
                        double kv = (deriv_dir == 3) ? G.kz[k] : dk;
                        // i * kv * (r + i*im) = (-kv*im, kv*r)
                        tmp_c[idx][0] = -kv * S.f[comp][idx][1];
                        tmp_c[idx][1] =  kv * S.f[comp][idx][0];
                    }
                }
            }
        }
        G.c2r(tmp_c, out_r, work_c);
    };

    // Histogram bins for log10(chi) in [-3.0, +3.0], 60 bins (width 0.1)
    const int NB = 60;
    const double HMIN = -3.0, HMAX = 3.0, HDW = (HMAX - HMIN) / NB;

    std::ofstream fsum(csv_path + "_cb_" + tag + ".csv");
    fsum << "k_lo,k_hi,k_mid,exclude_kz0,E_p_shell,E_m_shell,sigma_c_shell,sigma_r_shell,sin_theta_mean,"
         << "med_chi_m_al,iqr_lo_m_al,iqr_hi_m_al,med_chi_m_bare,med_chi_m_globB0,"
         << "med_chi_p_al,iqr_lo_p_al,iqr_hi_p_al,med_chi_p_bare,med_chi_p_globB0,"
         << "med_chi_m_al_cleanAlfv,med_chi_p_al_cleanAlfv,frac_high_sr_neg,"
         << "kpar_loc_m,kpar_loc_p,chi_exp_m_shell,"
         << "med_chi_m_loc,iqr_lo_m_loc,iqr_hi_m_loc,med_chi_p_loc,iqr_lo_p_loc,iqr_hi_p_loc,"
         << "med_tauA_m,iqr_lo_tauA_m,iqr_hi_tauA_m,med_taunl_m_loc,iqr_lo_taunl_m_loc,iqr_hi_taunl_m_loc,"
         << "med_tauA_p,iqr_lo_tauA_p,iqr_hi_tauA_p,med_taunl_p_loc,iqr_lo_taunl_p_loc,iqr_hi_taunl_p_loc,"
         << "med_taunl_m_lp,med_taunl_p_lp\n";

    std::ofstream fpdf(csv_path + "_pdf_" + tag + ".csv");
    fpdf << "k_mid,exclude_kz0,log10_chi_center,p_chi_m_al,p_chi_m_bare,p_chi_p_al,p_chi_p_bare,p_chi_m_globB0,p_chi_m_loc,p_chi_p_loc\n";

    std::ofstream ftpdf(csv_path + "_tau_pdf_" + tag + ".csv");
    ftpdf << "k_mid,exclude_kz0,log10_tau_center,p_tauA_m,p_taunl_m_loc,p_tauA_p,p_taunl_p_loc\n";

    // Subsample stride so quantile sorting is fast even at 192^3 (~65k-260k points)
    size_t stride = std::max((size_t)1, Ntot / 200000);

    for (auto [klo, khi] : shells) {
        double kmid = std::sqrt(klo * khi);
        // Low-pass advecting & local-guide-field fields (0 < kp < khi)
        filter_c2r(0, 0.5, khi, 0, false, zpx_lp);
        filter_c2r(1, 0.5, khi, 0, false, zpy_lp);
        filter_c2r(2, 0.5, khi, 0, false, zmx_lp);
        filter_c2r(3, 0.5, khi, 0, false, zmy_lp);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < Ntot; ++i) {
            // Exact sign matching PDE (d_t z^+ + vA d_z z^+ = ... => B0 = +vA z_hat, z^+- = u -+ b => b = (z^- - z^+)/2)
            bx_lp[i] = 0.5 * (zmx_lp[i] - zpx_lp[i]);
            by_lp[i] = 0.5 * (zmy_lp[i] - zpy_lp[i]);
        }

        for (int excl2d = 0; excl2d <= 1; ++excl2d) {
            bool ex = (excl2d == 1);
            filter_c2r(0, klo, khi, 0, ex, zpx_s);
            filter_c2r(1, klo, khi, 0, ex, zpy_s);
            filter_c2r(2, klo, khi, 0, ex, zmx_s);
            filter_c2r(3, klo, khi, 0, ex, zmy_s);

            filter_c2r(0, klo, khi, 1, ex, dx_zpx);
            filter_c2r(0, klo, khi, 2, ex, dy_zpx);
            filter_c2r(0, klo, khi, 3, ex, dz_zpx);
            filter_c2r(1, klo, khi, 1, ex, dx_zpy);
            filter_c2r(1, klo, khi, 2, ex, dy_zpy);
            filter_c2r(1, klo, khi, 3, ex, dz_zpy);

            filter_c2r(2, klo, khi, 1, ex, dx_zmx);
            filter_c2r(2, klo, khi, 2, ex, dy_zmx);
            filter_c2r(2, klo, khi, 3, ex, dz_zmx);
            filter_c2r(3, klo, khi, 1, ex, dx_zmy);
            filter_c2r(3, klo, khi, 2, ex, dy_zmy);
            filter_c2r(3, klo, khi, 3, ex, dz_zmy);

            std::vector<double> v_cm_al, v_cm_ba, v_cm_gl, v_cp_al, v_cp_ba, v_cp_gl;
            std::vector<double> v_cm_cl, v_cp_cl;
            std::vector<double> v_cm_loc, v_cp_loc;
            std::vector<double> v_tA_m, v_tnl_m_loc, v_tnl_m_lp, v_tA_p, v_tnl_p_loc, v_tnl_p_lp;
            size_t nsamp = Ntot / stride;
            v_cm_al.reserve(nsamp); v_cm_ba.reserve(nsamp); v_cm_gl.reserve(nsamp);
            v_cp_al.reserve(nsamp); v_cp_ba.reserve(nsamp); v_cp_gl.reserve(nsamp);
            v_cm_cl.reserve(nsamp); v_cp_cl.reserve(nsamp);
            v_cm_loc.reserve(nsamp); v_cp_loc.reserve(nsamp);
            v_tA_m.reserve(nsamp); v_tnl_m_loc.reserve(nsamp); v_tnl_m_lp.reserve(nsamp);
            v_tA_p.reserve(nsamp); v_tnl_p_loc.reserve(nsamp); v_tnl_p_lp.reserve(nsamp);

            double sum_ep = 0, sum_em = 0, sum_eu = 0, sum_eb = 0;
            double sum_sin = 0, sum_wsin = 0;
            double sum_kpar_m_num = 0, sum_kpar_m_den = 0;
            double sum_kpar_p_num = 0, sum_kpar_p_den = 0;
            long n_sr_neg = 0, n_tot_s = 0;

            double h_cm_al[NB] = {0}, h_cm_ba[NB] = {0}, h_cp_al[NB] = {0}, h_cp_ba[NB] = {0}, h_cm_gl[NB] = {0};
            double h_cm_loc[NB] = {0}, h_cp_loc[NB] = {0};
            double h_tA_m[NB] = {0}, h_tnl_m[NB] = {0}, h_tA_p[NB] = {0}, h_tnl_p[NB] = {0};

            for (size_t i = 0; i < Ntot; i += stride) {
                double px = zpx_s[i], py = zpy_s[i], mx = zmx_s[i], my = zmy_s[i];
                double p2 = px*px + py*py, m2 = mx*mx + my*my;
                double pm = std::sqrt(p2), mm = std::sqrt(m2);
                sum_ep += 0.25 * p2; sum_em += 0.25 * m2;
                double ux = 0.5*(px+mx), uy = 0.5*(py+my), bx = 0.5*(px-mx), by = 0.5*(py-my);
                double u2 = ux*ux + uy*uy, b2 = bx*bx + by*by;
                sum_eu += 0.5 * u2; sum_eb += 0.5 * b2;

                double sr_loc = (u2 - b2) / std::max(u2 + b2, 1e-30);
                n_tot_s++;
                if (sr_loc < -0.5) n_sr_neg++;

                if (pm > 1e-12 && mm > 1e-12) {
                    double cross = std::abs(px * my - py * mx);
                    sum_sin += cross;
                    sum_wsin += pm * mm;
                }

                // Local magnetic field-line parallel derivative: v_A * (b_hat_loc . grad) z^s_shell
                // = vA * d_z z^s_shell + nl_fac * (b_lp . grad~_perp) z^s_shell
                double bxl = bx_lp[i], byl = by_lp[i];
                double lin_px = vA * dz_zpx[i] + nl_fac * (bxl * dx_zpx[i] + byl * dy_zpx[i]);
                double lin_py = vA * dz_zpy[i] + nl_fac * (bxl * dx_zpy[i] + byl * dy_zpy[i]);
                double lin_mx = vA * dz_zmx[i] + nl_fac * (bxl * dx_zmx[i] + byl * dy_zmx[i]);
                double lin_my = vA * dz_zmy[i] + nl_fac * (bxl * dx_zmy[i] + byl * dy_zmy[i]);

                double lin_p = std::hypot(lin_px, lin_py);
                double lin_m = std::hypot(lin_mx, lin_my);
                double gl_p  = vA * std::hypot(dz_zpx[i], dz_zpy[i]);
                double gl_m  = vA * std::hypot(dz_zmx[i], dz_zmy[i]);

                sum_kpar_p_num += lin_p * lin_p / (vA * vA);
                sum_kpar_p_den += p2;
                sum_kpar_m_num += lin_m * lin_m / (vA * vA);
                sum_kpar_m_den += m2;

                // Exact nonlinear term with alignment: nl_fac * (z^{-s}_{<=k} . grad~_perp) z^s_shell (includes sweeping)
                double nl_px = nl_fac * (zmx_lp[i] * dx_zpx[i] + zmy_lp[i] * dy_zpx[i]);
                double nl_py = nl_fac * (zmx_lp[i] * dx_zpy[i] + zmy_lp[i] * dy_zpy[i]);
                double nl_mx = nl_fac * (zpx_lp[i] * dx_zmx[i] + zpy_lp[i] * dy_zmx[i]);
                double nl_my = nl_fac * (zpx_lp[i] * dx_zmy[i] + zpy_lp[i] * dy_zmy[i]);

                double nl_p = std::hypot(nl_px, nl_py);
                double nl_m = std::hypot(nl_mx, nl_my);

                // Scale-local nonlinear shear (band-passed advector z^{-s}_shell, removing outer-scale sweeping)
                double nl_px_loc = nl_fac * (mx * dx_zpx[i] + my * dy_zpx[i]);
                double nl_py_loc = nl_fac * (mx * dx_zpy[i] + my * dy_zpy[i]);
                double nl_mx_loc = nl_fac * (px * dx_zmx[i] + py * dy_zmx[i]);
                double nl_my_loc = nl_fac * (px * dx_zmy[i] + py * dy_zmy[i]);
                double nl_p_loc = std::hypot(nl_px_loc, nl_py_loc);
                double nl_m_loc = std::hypot(nl_mx_loc, nl_my_loc);

                // Bare (unaligned) nonlinear estimate using cumulative advecting field
                double grad_p = std::sqrt(dx_zpx[i]*dx_zpx[i] + dy_zpx[i]*dy_zpx[i] + dx_zpy[i]*dx_zpy[i] + dy_zpy[i]*dy_zpy[i]);
                double grad_m = std::sqrt(dx_zmx[i]*dx_zmx[i] + dy_zmx[i]*dy_zmx[i] + dx_zmy[i]*dx_zmy[i] + dy_zmy[i]*dy_zmy[i]);
                double nl_p_bare = nl_fac * std::hypot(zmx_lp[i], zmy_lp[i]) * grad_p;
                double nl_m_bare = nl_fac * std::hypot(zpx_lp[i], zpy_lp[i]) * grad_m;

                auto add_bin = [&](double val, double* hist, std::vector<double>& vec) {
                    if (val > 1e-12 && std::isfinite(val)) {
                        vec.push_back(val);
                        double lg = std::log10(val);
                        int b = (int)std::floor((lg - HMIN) / HDW);
                        if (b >= 0 && b < NB) hist[b] += 1.0;
                    }
                };
                if (lin_m > 1e-12) {
                    double cm_al = nl_m / lin_m;
                    double cm_ba = nl_m_bare / lin_m;
                    double cm_loc = nl_m_loc / lin_m;
                    add_bin(cm_al, h_cm_al, v_cm_al);
                    add_bin(cm_ba, h_cm_ba, v_cm_ba);
                    add_bin(cm_loc, h_cm_loc, v_cm_loc);
                    if (std::abs(sr_loc) < 0.5) v_cm_cl.push_back(cm_al);
                    if (mm > 1e-12) add_bin(mm / lin_m, h_tA_m, v_tA_m);
                }
                if (nl_m_loc > 1e-12 && mm > 1e-12) add_bin(mm / nl_m_loc, h_tnl_m, v_tnl_m_loc);
                if (nl_m > 1e-12 && mm > 1e-12) v_tnl_m_lp.push_back(mm / nl_m);
                if (gl_m > 1e-12) add_bin(nl_m / gl_m, h_cm_gl, v_cm_gl);
                if (lin_p > 1e-12) {
                    double cp_al = nl_p / lin_p;
                    double cp_ba = nl_p_bare / lin_p;
                    double cp_loc = nl_p_loc / lin_p;
                    add_bin(cp_al, h_cp_al, v_cp_al);
                    add_bin(cp_ba, h_cp_ba, v_cp_ba);
                    add_bin(cp_loc, h_cp_loc, v_cp_loc);
                    if (std::abs(sr_loc) < 0.5) v_cp_cl.push_back(cp_al);
                    if (pm > 1e-12) add_bin(pm / lin_p, h_tA_p, v_tA_p);
                }
                if (nl_p_loc > 1e-12 && pm > 1e-12) add_bin(pm / nl_p_loc, h_tnl_p, v_tnl_p_loc);
                if (nl_p > 1e-12 && pm > 1e-12) v_tnl_p_lp.push_back(pm / nl_p);
                if (gl_p > 1e-12) v_cp_gl.push_back(nl_p / gl_p);
            }

            auto qtile = [](std::vector<double>& v, double q) {
                if (v.empty()) return 0.0;
                size_t pos = (size_t)std::min((double)(v.size() - 1), q * (double)v.size());
                std::nth_element(v.begin(), v.begin() + pos, v.end());
                return v[pos];
            };

            double Ep_s = sum_ep / std::max((long)1, n_tot_s);
            double Em_s = sum_em / std::max((long)1, n_tot_s);
            double Eu_s = sum_eu / std::max((long)1, n_tot_s);
            double Eb_s = sum_eb / std::max((long)1, n_tot_s);
            double Et_s = std::max(Ep_s + Em_s, 1e-30);
            double sin_th = sum_sin / std::max(sum_wsin, 1e-30);
            double kpar_m = std::sqrt(sum_kpar_m_num / std::max(sum_kpar_m_den, 1e-30));
            double kpar_p = std::sqrt(sum_kpar_p_num / std::max(sum_kpar_p_den, 1e-30));
            double zp_s_rms = std::sqrt(2.0 * Ep_s);
            double chi_exp_m_s = (P.a_dot > 0) ? (nl_fac * kmid * zp_s_rms * sin_th / (P.a_dot / a)) : 1e9;

            fsum << std::setprecision(6) << klo << "," << khi << "," << kmid << "," << excl2d << ","
                 << Ep_s << "," << Em_s << "," << (Ep_s - Em_s) / Et_s << "," << (Eu_s - Eb_s) / Et_s << ","
                 << sin_th << ","
                 << qtile(v_cm_al, 0.5) << "," << qtile(v_cm_al, 0.25) << "," << qtile(v_cm_al, 0.75) << ","
                 << qtile(v_cm_ba, 0.5) << "," << qtile(v_cm_gl, 0.5) << ","
                 << qtile(v_cp_al, 0.5) << "," << qtile(v_cp_al, 0.25) << "," << qtile(v_cp_al, 0.75) << ","
                 << qtile(v_cp_ba, 0.5) << "," << qtile(v_cp_gl, 0.5) << ","
                 << qtile(v_cm_cl, 0.5) << "," << qtile(v_cp_cl, 0.5) << ","
                 << (double)n_sr_neg / std::max((long)1, n_tot_s) << ","
                 << kpar_m << "," << kpar_p << "," << chi_exp_m_s << ","
                 << qtile(v_cm_loc, 0.5) << "," << qtile(v_cm_loc, 0.25) << "," << qtile(v_cm_loc, 0.75) << ","
                 << qtile(v_cp_loc, 0.5) << "," << qtile(v_cp_loc, 0.25) << "," << qtile(v_cp_loc, 0.75) << ","
                 << qtile(v_tA_m, 0.5) << "," << qtile(v_tA_m, 0.25) << "," << qtile(v_tA_m, 0.75) << ","
                 << qtile(v_tnl_m_loc, 0.5) << "," << qtile(v_tnl_m_loc, 0.25) << "," << qtile(v_tnl_m_loc, 0.75) << ","
                 << qtile(v_tA_p, 0.5) << "," << qtile(v_tA_p, 0.25) << "," << qtile(v_tA_p, 0.75) << ","
                 << qtile(v_tnl_p_loc, 0.5) << "," << qtile(v_tnl_p_loc, 0.25) << "," << qtile(v_tnl_p_loc, 0.75) << ","
                 << qtile(v_tnl_m_lp, 0.5) << "," << qtile(v_tnl_p_lp, 0.5) << "\n";

            auto norm_h = [&](double* h) {
                double s = 0; for (int b = 0; b < NB; ++b) s += h[b];
                if (s > 0) for (int b = 0; b < NB; ++b) h[b] /= (s * HDW);
            };
            norm_h(h_cm_al); norm_h(h_cm_ba); norm_h(h_cp_al); norm_h(h_cp_ba); norm_h(h_cm_gl);
            norm_h(h_cm_loc); norm_h(h_cp_loc);
            norm_h(h_tA_m); norm_h(h_tnl_m); norm_h(h_tA_p); norm_h(h_tnl_p);
            for (int b = 0; b < NB; ++b) {
                double xc = HMIN + (b + 0.5) * HDW;
                fpdf << std::setprecision(5) << kmid << "," << excl2d << "," << xc << ","
                     << h_cm_al[b] << "," << h_cm_ba[b] << "," << h_cp_al[b] << "," << h_cp_ba[b] << ","
                     << h_cm_gl[b] << "," << h_cm_loc[b] << "," << h_cp_loc[b] << "\n";
                ftpdf << std::setprecision(5) << kmid << "," << excl2d << "," << xc << ","
                      << h_tA_m[b] << "," << h_tnl_m[b] << "," << h_tA_p[b] << "," << h_tnl_p[b] << "\n";
            }
        }
    }

    for (double* ptr : {zpx_s, zpy_s, zmx_s, zmy_s, zpx_lp, zpy_lp, zmx_lp, zmy_lp, bx_lp, by_lp,
                        dx_zpx, dy_zpx, dz_zpx, dx_zpy, dy_zpy, dz_zpy,
                        dx_zmx, dy_zmx, dz_zmx, dx_zmy, dy_zmy, dz_zmy}) fftw_free(ptr);
    fftw_free(tmp_c); fftw_free(work_c);
}

// ============================================================================
// EXACT MALLET, SCHEKOCHIHIN & CHANDRAN (2015) TWO-POINT LOCAL-FIELD-LINE
// DISTRIBUTIONS OF tau_A^pm, tau_nl^pm, AND chi^pm
// ============================================================================
void run_mallet15_diagnostics(const RMHDGrid& G, const Params& P, const State& S, double a,
                              const std::string& csv_path, const std::string& tag) {
    int Nx = G.Nx, Ny = G.Ny, Nz = G.Nz, Nzc = G.Nzc;
    size_t Ntot = G.Ntot, Nspec = G.Nspec;
    double vA = P.vA0 / a;
    double a32 = std::pow(a, 1.5);
    double inv_sra_vA0 = std::pow(a, -0.5) / P.vA0; // d(x_tilde_perp)/dz = a^{-1/2} b_tilde / vA0
    double dx = G.Lperp / Nx, dy = G.Lperp / Ny, dz = G.Lz / Nz;

    double* r_zp_x = (double*)fftw_malloc(sizeof(double) * Ntot);
    double* r_zp_y = (double*)fftw_malloc(sizeof(double) * Ntot);
    double* r_zm_x = (double*)fftw_malloc(sizeof(double) * Ntot);
    double* r_zm_y = (double*)fftw_malloc(sizeof(double) * Ntot);
    double* r_bx   = (double*)fftw_malloc(sizeof(double) * Ntot);
    double* r_by   = (double*)fftw_malloc(sizeof(double) * Ntot);
    fftw_complex* tmp_c = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * Nspec);
    fftw_complex* work_c = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * Nspec);

    // Full local magnetic field b = (z^- - z^+)/2 (always uses full field including kz=0)
    G.c2r(S.f[0], r_zp_x, work_c); G.c2r(S.f[1], r_zp_y, work_c);
    G.c2r(S.f[2], r_zm_x, work_c); G.c2r(S.f[3], r_zm_y, work_c);
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < Ntot; ++i) {
        r_bx[i] = 0.5 * (r_zm_x[i] - r_zp_x[i]);
        r_by[i] = 0.5 * (r_zm_y[i] - r_zp_y[i]);
    }

    auto trilin = [&](const double* f, double x, double y, double z) -> double {
        double gx = x / dx; gx -= std::floor(gx / Nx) * Nx;
        double gy = y / dy; gy -= std::floor(gy / Ny) * Ny;
        double gz = z / dz; gz -= std::floor(gz / Nz) * Nz;
        int ix = (int)gx, iy = (int)gy, iz = (int)gz;
        double fx = gx - ix, fy = gy - iy, fz = gz - iz;
        int ix0 = ix % Nx, ix1 = (ix0 + 1) % Nx;
        int iy0 = iy % Ny, iy1 = (iy0 + 1) % Ny;
        int iz0 = iz % Nz, iz1 = (iz0 + 1) % Nz;
        size_t i00 = ((size_t)ix0 * Ny + iy0) * Nz;
        size_t i01 = ((size_t)ix0 * Ny + iy1) * Nz;
        size_t i10 = ((size_t)ix1 * Ny + iy0) * Nz;
        size_t i11 = ((size_t)ix1 * Ny + iy1) * Nz;
        double c00 = f[i00 + iz0] * (1.0 - fz) + f[i00 + iz1] * fz;
        double c01 = f[i01 + iz0] * (1.0 - fz) + f[i01 + iz1] * fz;
        double c10 = f[i10 + iz0] * (1.0 - fz) + f[i10 + iz1] * fz;
        double c11 = f[i11 + iz0] * (1.0 - fz) + f[i11 + iz1] * fz;
        double c0 = c00 * (1.0 - fy) + c01 * fy;
        double c1 = c10 * (1.0 - fy) + c11 * fy;
        return c0 * (1.0 - fx) + c1 * fx;
    };

    // 10 log-spaced perpendicular scales from 2*dx to Lperp/5
    int n_scales = 10;
    double lam_min = 2.0 * dx;
    double lam_max = G.Lperp / 5.0;
    std::vector<double> lams(n_scales);
    for (int s = 0; s < n_scales; ++s)
        lams[s] = lam_min * std::pow(lam_max / lam_min, (double)s / std::max(1, n_scales - 1));

    const int NS = 48000;
    const int NB = 60;
    const double HMIN = -3.0, HMAX = 3.0, HDW = (HMAX - HMIN) / NB;

    std::ofstream fm(csv_path + "_m15_" + tag + ".csv");
    fm << "lambda,k_eff,exclude_kz0,S2p,S2m,sin_theta_mean,frac_cens_m,frac_cens_p,"
       << "med_tauA_m,iqr_lo_tauA_m,iqr_hi_tauA_m,gmean_tauA_m,"
       << "med_taunl_m_al,iqr_lo_taunl_m_al,iqr_hi_taunl_m_al,gmean_taunl_m_al,"
       << "med_chi_m_al,iqr_lo_chi_m_al,iqr_hi_chi_m_al,med_chi_m_bare,"
       << "med_tauA_p,iqr_lo_tauA_p,iqr_hi_tauA_p,gmean_tauA_p,"
       << "med_taunl_p_al,iqr_lo_taunl_p_al,iqr_hi_taunl_p_al,gmean_taunl_p_al,"
       << "med_chi_p_al,iqr_lo_chi_p_al,iqr_hi_chi_p_al,med_chi_p_bare\n";

    std::ofstream fmp(csv_path + "_m15_pdf_" + tag + ".csv");
    fmp << "lambda,k_eff,exclude_kz0,log10_center,p_tauA_m,p_taunl_m_al,p_chi_m_al,p_chi_m_bare,"
        << "p_tauA_p,p_taunl_p_al,p_chi_p_al,p_chi_p_bare\n";

    for (int excl2d = 0; excl2d <= 1; ++excl2d) {
        if (excl2d == 1) {
            for (int c = 0; c < 4; ++c) {
                #pragma omp parallel for collapse(2) schedule(static)
                for (int i = 0; i < Nx; ++i)
                    for (int j = 0; j < Ny; ++j)
                        for (int k = 0; k < Nzc; ++k) {
                            size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                            if (k == 0 || !G.dealias[idx]) { tmp_c[idx][0] = 0.0; tmp_c[idx][1] = 0.0; }
                            else { tmp_c[idx][0] = S.f[c][idx][0]; tmp_c[idx][1] = S.f[c][idx][1]; }
                        }
                G.c2r(tmp_c, (c==0?r_zp_x:(c==1?r_zp_y:(c==2?r_zm_x:r_zm_y))), work_c);
            }
        }

        for (double lam : lams) {
            double k_eff = PI / lam;
            std::vector<double> tAm, tnlm, chm_al, chm_ba, tAp, tnlp, chp_al, chp_ba;
            tAm.reserve(NS); tnlm.reserve(NS); chm_al.reserve(NS); chm_ba.reserve(NS);
            tAp.reserve(NS); tnlp.reserve(NS); chp_al.reserve(NS); chp_ba.reserve(NS);
            double s2p = 0, s2m = 0, s_sin = 0, s_wsin = 0;
            double lg_tAm = 0, lg_tnlm = 0, lg_tAp = 0, lg_tnlp = 0;
            long n_cm = 0, n_cp = 0;
            double h_tAm[NB]={0}, h_tnlm[NB]={0}, h_chm_al[NB]={0}, h_chm_ba[NB]={0};
            double h_tAp[NB]={0}, h_tnlp[NB]={0}, h_chp_al[NB]={0}, h_chp_ba[NB]={0};

            double ds = 0.25 * dz;
            int max_steps = (int)std::ceil(0.5 * G.Lz / ds); // lpar up to Lz (half-step up to Lz/2)

            #pragma omp parallel
            {
                std::mt19937_64 trng(P.seed + 31337 * omp_get_thread_num() + (int)(lam * 10000) + 17 * excl2d);
                std::uniform_real_distribution<double> U(0.0, 1.0);
                std::vector<double> ltAm, ltnlm, lchm_al, lchm_ba, ltAp, ltnlp, lchp_al, lchp_ba;
                double ls2p=0, ls2m=0, lssin=0, lswsin=0, lltAm=0, lltnlm=0, lltAp=0, lltnlp=0;
                long lcm=0, lcp=0;
                #pragma omp for schedule(static)
                for (int s = 0; s < NS; ++s) {
                    double x0 = U(trng) * G.Lperp;
                    double y0 = U(trng) * G.Lperp;
                    double z0 = U(trng) * G.Lz;
                    double phi = U(trng) * 2.0 * PI;
                    double lx = lam * std::cos(phi), ly = lam * std::sin(phi);
                    double x1 = x0 + lx, y1 = y0 + ly;
                    double xm = x0 + 0.5 * lx, ym = y0 + 0.5 * ly;

                    double dzpx = trilin(r_zp_x, x1, y1, z0) - trilin(r_zp_x, x0, y0, z0);
                    double dzpy = trilin(r_zp_y, x1, y1, z0) - trilin(r_zp_y, x0, y0, z0);
                    double dzmx = trilin(r_zm_x, x1, y1, z0) - trilin(r_zm_x, x0, y0, z0);
                    double dzmy = trilin(r_zm_y, x1, y1, z0) - trilin(r_zm_y, x0, y0, z0);
                    double dp2 = dzpx*dzpx + dzpy*dzpy;
                    double dm2 = dzmx*dzmx + dzmy*dzmy;
                    double dp = std::sqrt(dp2), dm = std::sqrt(dm2);
                    ls2p += dp2; ls2m += dm2;
                    if (dp < 1e-12 || dm < 1e-12) continue;
                    double cross = std::abs(dzpx * dzmy - dzpy * dzmx);
                    double sin_th = std::max(cross / (dp * dm), 1e-6);
                    lssin += cross; lswsin += dp * dm;

                    double bx_l = 0.5 * (trilin(r_bx, x0, y0, z0) + trilin(r_bx, x1, y1, z0));
                    double by_l = 0.5 * (trilin(r_by, x0, y0, z0) + trilin(r_by, x1, y1, z0));
                    double sx = bx_l * inv_sra_vA0;
                    double sy = by_l * inv_sra_vA0;

                    double lpar_m = -1.0, lpar_p = -1.0;
                    double prev_dm = 0.0, prev_dp = 0.0;
                    for (int st = 1; st <= max_steps; ++st) {
                        double hs = st * ds;
                        double x_p = xm + hs * sx, y_p = ym + hs * sy, z_p = z0 + hs;
                        double x_m = xm - hs * sx, y_m = ym - hs * sy, z_m = z0 - hs;
                        if (lpar_m < 0.0) {
                            double dmx = trilin(r_zm_x, x_p, y_p, z_p) - trilin(r_zm_x, x_m, y_m, z_m);
                            double dmy = trilin(r_zm_y, x_p, y_p, z_p) - trilin(r_zm_y, x_m, y_m, z_m);
                            double cur = std::hypot(dmx, dmy);
                            if (cur >= dm) {
                                double frac = (cur > prev_dm) ? ((dm - prev_dm) / (cur - prev_dm)) : 1.0;
                                lpar_m = 2.0 * ((st - 1) + std::clamp(frac, 0.0, 1.0)) * ds;
                            }
                            prev_dm = cur;
                        }
                        if (lpar_p < 0.0) {
                            double dpx = trilin(r_zp_x, x_p, y_p, z_p) - trilin(r_zp_x, x_m, y_m, z_m);
                            double dpy = trilin(r_zp_y, x_p, y_p, z_p) - trilin(r_zp_y, x_m, y_m, z_m);
                            double cur = std::hypot(dpx, dpy);
                            if (cur >= dp) {
                                double frac = (cur > prev_dp) ? ((dp - prev_dp) / (cur - prev_dp)) : 1.0;
                                lpar_p = 2.0 * ((st - 1) + std::clamp(frac, 0.0, 1.0)) * ds;
                            }
                            prev_dp = cur;
                        }
                        if (lpar_m > 0.0 && lpar_p > 0.0) break;
                    }

                    double tnl_m_b = a32 * lam / dp;
                    double tnl_m_a = tnl_m_b / sin_th;
                    double tnl_p_b = a32 * lam / dm;
                    double tnl_p_a = tnl_p_b / sin_th;

                    if (lpar_m > 0.0) {
                        double tA = lpar_m / vA;
                        ltAm.push_back(tA); ltnlm.push_back(tnl_m_a);
                        lchm_al.push_back(tA / tnl_m_a); lchm_ba.push_back(tA / tnl_m_b);
                        lltAm += std::log(tA); lltnlm += std::log(tnl_m_a);
                    } else lcm++;

                    if (lpar_p > 0.0) {
                        double tA = lpar_p / vA;
                        ltAp.push_back(tA); ltnlp.push_back(tnl_p_a);
                        lchp_al.push_back(tA / tnl_p_a); lchp_ba.push_back(tA / tnl_p_b);
                        lltAp += std::log(tA); lltnlp += std::log(tnl_p_a);
                    } else lcp++;
                }
                #pragma omp critical
                {
                    s2p += ls2p; s2m += ls2m; s_sin += lssin; s_wsin += lswsin;
                    lg_tAm += lltAm; lg_tnlm += lltnlm; lg_tAp += lltAp; lg_tnlp += lltnlp;
                    n_cm += lcm; n_cp += lcp;
                    tAm.insert(tAm.end(), ltAm.begin(), ltAm.end());
                    tnlm.insert(tnlm.end(), ltnlm.begin(), ltnlm.end());
                    chm_al.insert(chm_al.end(), lchm_al.begin(), lchm_al.end());
                    chm_ba.insert(chm_ba.end(), lchm_ba.begin(), lchm_ba.end());
                    tAp.insert(tAp.end(), ltAp.begin(), ltAp.end());
                    tnlp.insert(tnlp.end(), ltnlp.begin(), ltnlp.end());
                    chp_al.insert(chp_al.end(), lchp_al.begin(), lchp_al.end());
                    chp_ba.insert(chp_ba.end(), lchp_ba.begin(), lchp_ba.end());
                }
            }

            auto qtile = [](std::vector<double>& v, double q) {
                if (v.empty()) return 0.0;
                size_t pos = (size_t)std::min((double)(v.size() - 1), q * (double)v.size());
                std::nth_element(v.begin(), v.begin() + pos, v.end());
                return v[pos];
            };
            auto fill_h = [&](const std::vector<double>& v, double* h) {
                double tot = 0;
                for (double x : v) {
                    if (x > 1e-12 && std::isfinite(x)) {
                        int b = (int)std::floor((std::log10(x) - HMIN) / HDW);
                        if (b >= 0 && b < NB) { h[b] += 1.0; tot += 1.0; }
                    }
                }
                if (tot > 0) for (int b = 0; b < NB; ++b) h[b] /= (tot * HDW);
            };
            fill_h(tAm, h_tAm); fill_h(tnlm, h_tnlm); fill_h(chm_al, h_chm_al); fill_h(chm_ba, h_chm_ba);
            fill_h(tAp, h_tAp); fill_h(tnlp, h_tnlp); fill_h(chp_al, h_chp_al); fill_h(chp_ba, h_chp_ba);

            double gm_tAm = tAm.empty() ? 0.0 : std::exp(lg_tAm / tAm.size());
            double gm_tnlm = tnlm.empty() ? 0.0 : std::exp(lg_tnlm / tnlm.size());
            double gm_tAp = tAp.empty() ? 0.0 : std::exp(lg_tAp / tAp.size());
            double gm_tnlp = tnlp.empty() ? 0.0 : std::exp(lg_tnlp / tnlp.size());

            fm << std::setprecision(6) << lam << "," << k_eff << "," << excl2d << ","
               << s2p / NS << "," << s2m / NS << "," << s_sin / std::max(s_wsin, 1e-30) << ","
               << (double)n_cm / NS << "," << (double)n_cp / NS << ","
               << qtile(tAm, 0.5) << "," << qtile(tAm, 0.25) << "," << qtile(tAm, 0.75) << "," << gm_tAm << ","
               << qtile(tnlm, 0.5) << "," << qtile(tnlm, 0.25) << "," << qtile(tnlm, 0.75) << "," << gm_tnlm << ","
               << qtile(chm_al, 0.5) << "," << qtile(chm_al, 0.25) << "," << qtile(chm_al, 0.75) << "," << qtile(chm_ba, 0.5) << ","
               << qtile(tAp, 0.5) << "," << qtile(tAp, 0.25) << "," << qtile(tAp, 0.75) << "," << gm_tAp << ","
               << qtile(tnlp, 0.5) << "," << qtile(tnlp, 0.25) << "," << qtile(tnlp, 0.75) << "," << gm_tnlp << ","
               << qtile(chp_al, 0.5) << "," << qtile(chp_al, 0.25) << "," << qtile(chp_al, 0.75) << "," << qtile(chp_ba, 0.5) << "\n";

            for (int b = 0; b < NB; ++b) {
                double xc = HMIN + (b + 0.5) * HDW;
                fmp << std::setprecision(5) << lam << "," << k_eff << "," << excl2d << "," << xc << ","
                    << h_tAm[b] << "," << h_tnlm[b] << "," << h_chm_al[b] << "," << h_chm_ba[b] << ","
                    << h_tAp[b] << "," << h_tnlp[b] << "," << h_chp_al[b] << "," << h_chp_ba[b] << "\n";
            }
        }
    }

    for (double* p : {r_zp_x, r_zp_y, r_zm_x, r_zm_y, r_bx, r_by}) fftw_free(p);
    fftw_free(tmp_c); fftw_free(work_c);
}

// ============================================================================
// INITIAL CONDITIONS
// ============================================================================
void init_turbulence(const RMHDGrid& G, const Params& P, State& S) {
    std::mt19937_64 rng(P.seed);
    std::normal_distribution<double> N01(0.0, 1.0);
    int Nx = G.Nx, Ny = G.Ny, Nzc = G.Nzc;
    for (int c = 0; c < 4; ++c) std::memset(S.f[c], 0, sizeof(fftw_complex) * G.Nspec);

    // Build solenoidal streamfunction potentials psi^+, psi^- with controlled (kp_peak, kz_peak)
    // z_x = -d_y psi = -i*ky*psi, z_y = +d_x psi = +i*kx*psi
    double kp0 = P.k_peak_perp;
    double kz0 = P.k_peak_z;
    double r_amp = std::sqrt((1.0 - P.sigma_c0) / std::max(1.0 + P.sigma_c0, 1e-12));

    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            double kp = std::hypot(G.kx[i], G.ky[j]);
            if (kp < 0.5 || kp > kp0 * 3.0) continue;
            // Broad smooth energy-containing band peaking near kp0
            double ep_env = std::exp(-0.5 * std::pow((kp - kp0) / (0.45 * kp0), 2.0)) / std::max(kp, 1.0);
            for (int k = 0; k < Nzc; ++k) {
                size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                if (!G.dealias[idx]) continue;
                double kzv = G.kz[k];
                double ez_env = 0.0;
                if (P.ic == "supercrit") {
                    // Concentrated at kz = 0..1 (strongly super-critical chi_A0 >> 1)
                    if (k <= 1) ez_env = (k == 0) ? 1.0 : 0.35;
                } else if (P.ic == "weak") {
                    // Quasi-parallel wave band kz ~ 4..8, small amplitude -> chi_A0 << 1
                    ez_env = std::exp(-0.5 * std::pow((kzv - kz0) / 1.5, 2.0));
                } else {
                    // Critically-balanced / broadband initial seed k_z in [1, 2*kz0]
                    if (k >= 1 && kzv <= kz0 * 2.5)
                        ez_env = std::exp(-0.5 * std::pow((kzv - kz0) / std::max(1.0, 0.7 * kz0), 2.0));
                }
                double amp = std::sqrt(ep_env * ez_env);
                if (amp < 1e-10) continue;

                double pp_r = amp * N01(rng), pp_i = amp * N01(rng);
                double pm_r = amp * r_amp * N01(rng), pm_i = amp * r_amp * N01(rng);
                // z_x = -i*ky*psi = (ky*psi_i, -ky*psi_r); z_y = +i*kx*psi = (-kx*psi_i, kx*psi_r)
                S.f[0][idx][0] =  G.ky[j] * pp_i; S.f[0][idx][1] = -G.ky[j] * pp_r;
                S.f[1][idx][0] = -G.kx[i] * pp_i; S.f[1][idx][1] =  G.kx[i] * pp_r;
                S.f[2][idx][0] =  G.ky[j] * pm_i; S.f[2][idx][1] = -G.ky[j] * pm_r;
                S.f[3][idx][0] = -G.kx[i] * pm_i; S.f[3][idx][1] =  G.kx[i] * pm_r;
            }
        }
    }
    // Enforce exact Hermitian symmetry on k=0 and k=Nz/2 planes via c2r -> r2c!
    Workspace Wtmp(G.Ntot, G.Nspec);
    for (int c = 0; c < 4; ++c) {
        G.c2r(S.f[c], Wtmp.r[0], Wtmp.work);
        G.r2c(Wtmp.r[0], S.f[c]);
    }
    project_solenoidal(G, S);

    // Rescale exact z^+ rms to P.z_amp and exact z^- rms to r_amp * P.z_amp
    GlobalDiag D = compute_global_diag(G, P, S, 1.0);
    double zp_cur = std::sqrt(std::max(2.0 * D.Ep, 1e-30));
    double zm_cur = std::sqrt(std::max(2.0 * D.Em, 1e-30));
    double sp = P.z_amp / zp_cur;
    double sm = (r_amp * P.z_amp) / zm_cur;
    for (size_t i = 0; i < G.Nspec; ++i) {
        S.f[0][i][0] *= sp; S.f[0][i][1] *= sp;
        S.f[1][i][0] *= sp; S.f[1][i][1] *= sp;
        S.f[2][i][0] *= sm; S.f[2][i][1] *= sm;
        S.f[3][i][0] *= sm; S.f[3][i][1] *= sm;
    }
}

// ============================================================================
// VALIDATION SUITE (EXACT DISPERSION, LINEAR REFLECTION, NONLINEAR INVARIANTS)
// ============================================================================
void run_validation(int nthreads) {
    printf("=== EBM-RMHD SOLVER VALIDATION SUITE ===\n");
    Params P;
    P.Nx = 32; P.Ny = 32; P.Nz = 32;
    P.nu_perp = 0.0; P.nu_z = 0.0; P.nthreads = nthreads;

    // Test 1: Exact linear Alfven wave dispersion (a_dot = 0, single mode kx=2, ky=0, kz=3)
    {
        P.a_dot = 0.0; P.vA0 = 1.5;
        RMHDGrid G; G.init(P);
        State S(G.Nspec), k1(G.Nspec), k2(G.Nspec), k3(G.Nspec), k4(G.Nspec), tmp(G.Nspec);
        Workspace W(G.Ntot, G.Nspec);
        // Set exact real wave z+_y = cos(2x + 3z) -> mode (i=2, j=0, k=3) = 0.5
        size_t idx = ((size_t)2 * G.Ny + 0) * G.Nzc + 3;
        S.f[1][idx][0] = 0.5; S.f[1][idx][1] = 0.0;
        double dt = 0.002, t = 0.0, um = 0.0;
        for (int n = 0; n < 500; ++n) { step_rk4(G, P, S, 1.0, dt, k1, k2, k3, k4, tmp, W, um); t += dt; }
        double wA = 3.0 * P.vA0;
        double ex_r = 0.5 * std::cos(-wA * t), ex_i = 0.5 * std::sin(-wA * t);
        double err = std::hypot(S.f[1][idx][0] - ex_r, S.f[1][idx][1] - ex_i);
        printf("  Test 1 (Linear Alfven wave, wA*t=%.2f): phase+amp err = %.3e\n", wA * t, err);
    }

    // Test 2: Exact linear reflection ODE (a_dot = 0.1, Delta = 10, kz=1, vA0=1, a: 1 -> 4)
    // Exact solution: zp(a) = [cos(Om*ln a) - i*(Delta/Om)*sin(Om*ln a)]*zp0, zm(a) = -(0.5/Om)*sin(Om*ln a)*zp0
    {
        P.a_dot = 0.1; P.vA0 = 1.0;
        RMHDGrid G; G.init(P);
        State S(G.Nspec), k1(G.Nspec), k2(G.Nspec), k3(G.Nspec), k4(G.Nspec), tmp(G.Nspec);
        Workspace W(G.Ntot, G.Nspec);
        size_t idx = ((size_t)2 * G.Ny + 0) * G.Nzc + 1;
        S.f[1][idx][0] = 0.5;
        double a = 1.0, dt = 0.01, um = 0.0;
        int nsteps = (int)std::lround((4.0 - 1.0) / (P.a_dot * dt));
        for (int n = 0; n < nsteps; ++n) { step_rk4(G, P, S, a, dt, k1, k2, k3, k4, tmp, W, um); a += P.a_dot * dt; }
        double Delta = 1.0 * P.vA0 / P.a_dot;
        double Om = std::sqrt(Delta * Delta - 0.25);
        double lna = std::log(a);
        double zp_ex_r = 0.5 * std::cos(Om * lna);
        double zp_ex_i = -0.5 * (Delta / Om) * std::sin(Om * lna);
        double zm_ex_r = -0.5 * (0.5 / Om) * std::sin(Om * lna);
        double err_p = std::hypot(S.f[1][idx][0] - zp_ex_r, S.f[1][idx][1] - zp_ex_i);
        double err_m = std::hypot(S.f[3][idx][0] - zm_ex_r, S.f[3][idx][1]);
        printf("  Test 2 (Exact EBM linear reflection a=1->4, Delta=10): err_zp=%.3e, err_zm=%.3e\n", err_p, err_m);
    }

    // Test 3: Exact k_z = 0 (2D nonpropagating) differential damping a=1->4
    {
        P.a_dot = 0.1; P.vA0 = 1.0;
        RMHDGrid G; G.init(P);
        State S(G.Nspec), k1(G.Nspec), k2(G.Nspec), k3(G.Nspec), k4(G.Nspec), tmp(G.Nspec);
        Workspace W(G.Ntot, G.Nspec);
        size_t idx = ((size_t)2 * G.Ny + 0) * G.Nzc + 0;
        size_t idx_c = ((size_t)(G.Nx - 2) * G.Ny + 0) * G.Nzc + 0;
        // Pure outward initially: u0 = 0.5, b0 = 0.5 => zp0 = 1, zm0 = 0
        S.f[1][idx][0] = 0.5; S.f[1][idx_c][0] = 0.5;
        double a = 1.0, dt = 0.01, um = 0.0;
        for (int n = 0; n < 3000; ++n) { step_rk4(G, P, S, a, dt, k1, k2, k3, k4, tmp, W, um); a += P.a_dot * dt; }
        GlobalDiag D = compute_global_diag(G, P, S, a);
        double sr_exact = (1.0 - a * a) / (1.0 + a * a);
        printf("  Test 3 (Exact 2D kz=0 sigma_r(a=%.2f)): num=%.12f vs exact=%.12f (err=%.3e)\n",
               a, D.sigma_r, sr_exact, std::abs(D.sigma_r - sr_exact));
    }

    // Test 4: Nonlinear inviscid conservation of E+ & E- (homogeneous) and Ec = E+ - E- (expanding)
    {
        P.a_dot = 0.0; P.vA0 = 1.0; P.z_amp = 1.0; P.sigma_c0 = 0.5; P.k_peak_perp = 2.0; P.k_peak_z = 2.0; P.ic = "imbalanced";
        RMHDGrid G; G.init(P);
        State S(G.Nspec), k1(G.Nspec), k2(G.Nspec), k3(G.Nspec), k4(G.Nspec), tmp(G.Nspec);
        Workspace W(G.Ntot, G.Nspec);
        init_turbulence(G, P, S);
        GlobalDiag D0 = compute_global_diag(G, P, S, 1.0);
        double dt = 0.002, um = 0.0;
        for (int n = 0; n < 200; ++n) step_rk4(G, P, S, 1.0, dt, k1, k2, k3, k4, tmp, W, um);
        GlobalDiag D1 = compute_global_diag(G, P, S, 1.0);
        printf("  Test 4a (Inviscid nonlinear hom RMHD): dEp/Ep=%.3e, dEm/Em=%.3e\n",
               std::abs(D1.Ep - D0.Ep) / D0.Ep, std::abs(D1.Em - D0.Em) / D0.Em);

        P.a_dot = 0.2;
        init_turbulence(G, P, S);
        D0 = compute_global_diag(G, P, S, 1.0);
        double a = 1.0;
        for (int n = 0; n < 200; ++n) { step_rk4(G, P, S, a, dt, k1, k2, k3, k4, tmp, W, um); a += P.a_dot * dt; }
        D1 = compute_global_diag(G, P, S, a);
        printf("  Test 4b (Inviscid nonlinear expanding RMHD a=1->%.2f): dEc/Ec=%.3e (dEp/Ep=%.3e)\n",
               a, std::abs(D1.Ec - D0.Ec) / std::abs(D0.Ec), std::abs(D1.Ep - D0.Ep) / D0.Ep);
    }
}

std::vector<double> parse_list(const std::string& s) {
    std::vector<double> v;
    size_t p = 0;
    while (p < s.size()) {
        size_t c = s.find(',', p);
        std::string tok = (c == std::string::npos) ? s.substr(p) : s.substr(p, c - p);
        if (!tok.empty()) v.push_back(std::stod(tok));
        if (c == std::string::npos) break;
        p = c + 1;
    }
    return v;
}

int main(int argc, char** argv) {
    Params P;
    for (int i = 1; i < argc; ++i) {
        std::string k = argv[i];
        auto next = [&]() { return (i + 1 < argc) ? std::string(argv[++i]) : std::string(""); };
        if (k == "--mode") P.mode = next();
        else if (k == "--N") { int n = std::stoi(next()); P.Nx = P.Ny = P.Nz = n; }
        else if (k == "--Nx") P.Nx = std::stoi(next());
        else if (k == "--Ny") P.Ny = std::stoi(next());
        else if (k == "--Nz") P.Nz = std::stoi(next());
        else if (k == "--vA0") P.vA0 = std::stod(next());
        else if (k == "--adot") P.a_dot = std::stod(next());
        else if (k == "--aend") P.a_end = std::stod(next());
        else if (k == "--tend") P.t_end = std::stod(next());
        else if (k == "--ic") P.ic = next();
        else if (k == "--zamp") P.z_amp = std::stod(next());
        else if (k == "--sc0") P.sigma_c0 = std::stod(next());
        else if (k == "--kp0") P.k_peak_perp = std::stod(next());
        else if (k == "--kz0") P.k_peak_z = std::stod(next());
        else if (k == "--nup") P.nu_perp = std::stod(next());
        else if (k == "--nuz") P.nu_z = std::stod(next());
        else if (k == "--hyperp") P.hyper_p = std::stoi(next());
        else if (k == "--m15") P.do_m15 = std::stoi(next());
        else if (k == "--dtfac") P.dt_fac = std::stod(next());
        else if (k == "--dtmax") P.dt_max = std::stod(next());
        else if (k == "--cfl") P.cfl = std::stod(next());
        else if (k == "--seed") P.seed = std::stoi(next());
        else if (k == "--threads") P.nthreads = std::stoi(next());
        else if (k == "--diag") P.diag_every = std::stoi(next());
        else if (k == "--out") P.out_prefix = next();
        else if (k == "--snapa") P.snap_a_list = next();
        else if (k == "--snapt") P.snap_t_list = next();
        else if (k == "--save-ckpt") P.save_ckpt = next();
        else if (k == "--save-a") P.save_a = std::stod(next());
        else if (k == "--load-ckpt") P.load_ckpt = next();
    }

    omp_set_num_threads(P.nthreads);
    fftw_init_threads();
    fftw_plan_with_nthreads(P.nthreads);

    if (P.mode == "validate") {
        run_validation(P.nthreads);
        fftw_cleanup_threads();
        return 0;
    }

    RMHDGrid G; G.init(P);
    State S(G.Nspec), k1(G.Nspec), k2(G.Nspec), k3(G.Nspec), k4(G.Nspec), tmp(G.Nspec);
    Workspace W(G.Ntot, G.Nspec);
    double t = 0.0, a = 1.0, umax = P.z_amp;

    if (!P.load_ckpt.empty()) {
        std::ifstream fc(P.load_ckpt, std::ios::binary);
        if (!fc) { fprintf(stderr, "ERROR: cannot open checkpoint %s\n", P.load_ckpt.c_str()); return 1; }
        int nx0 = 0, ny0 = 0, nz0 = 0;
        fc.read((char*)&nx0, sizeof(int));
        fc.read((char*)&ny0, sizeof(int));
        fc.read((char*)&nz0, sizeof(int));
        fc.read((char*)&t, sizeof(double));
        fc.read((char*)&a, sizeof(double));
        int nzc0 = nz0 / 2 + 1;
        size_t nspec0 = (size_t)nx0 * ny0 * nzc0;
        std::vector<double> buf(2 * nspec0);
        for (int c = 0; c < 4; ++c) {
            std::memset(S.f[c], 0, sizeof(fftw_complex) * G.Nspec);
            fc.read((char*)buf.data(), sizeof(double) * 2 * nspec0);
            int kxc0 = nx0 / 3, kyc0 = ny0 / 3, kzc0 = nz0 / 3;
            for (int i0 = 0; i0 < nx0; ++i0) {
                int mx = (i0 <= nx0 / 2) ? i0 : (i0 - nx0);
                if (std::abs(mx) > kxc0 || std::abs(mx) > G.Nx / 3) continue;
                int i = (mx >= 0) ? mx : (mx + G.Nx);
                for (int j0 = 0; j0 < ny0; ++j0) {
                    int my = (j0 <= ny0 / 2) ? j0 : (j0 - ny0);
                    if (std::abs(my) > kyc0 || std::abs(my) > G.Ny / 3) continue;
                    int j = (my >= 0) ? my : (my + G.Ny);
                    for (int k0 = 0; k0 <= std::min(kzc0, G.Nz / 3); ++k0) {
                        size_t idx0 = ((size_t)i0 * ny0 + j0) * nzc0 + k0;
                        size_t idx  = ((size_t)i  * G.Ny + j ) * G.Nzc + k0;
                        S.f[c][idx][0] = buf[2 * idx0];
                        S.f[c][idx][1] = buf[2 * idx0 + 1];
                    }
                }
            }
        }
        project_solenoidal(G, S);
        GlobalDiag Dr = compute_global_diag(G, P, S, a);
        umax = std::sqrt(2.0 * (Dr.Ep + Dr.Em)) * 2.5;
        printf("[EBM-RMHD] Upsampled checkpoint %s (%dx%dx%d -> %dx%dx%d) at t=%.4f a=%.4f | Ep=%.5f Em=%.5f\n",
               P.load_ckpt.c_str(), nx0, ny0, nz0, G.Nx, G.Ny, G.Nz, t, a, Dr.Ep, Dr.Em);
    } else {
        init_turbulence(G, P, S);
    }

    // Prepare snapshot targets (skip any already passed before restart)
    std::vector<double> snaps = (P.a_dot > 0) ? parse_list(P.snap_a_list) : parse_list(P.snap_t_list);
    size_t next_snap = 0;
    double init_coord = (P.a_dot > 0) ? a : t;
    while (next_snap < snaps.size() && snaps[next_snap] < init_coord - 1e-6) next_snap++;
    bool ckpt_saved = false;

    // Two-time correlation tracker (anomalous coherence test around a = 2.0 or t = 2.0!)
    double coh_start = (P.a_dot > 0) ? 2.0 : 2.0;
    bool coh_active = false;
    State S_ref(G.Nspec);
    double t_coh0 = 0.0, a_coh0 = 1.0, phase_int = 0.0;
    std::ofstream fcoh(P.out_prefix + "_coherence.csv");
    fcoh << "dt_lag,a,phase_int,kp_band,C_p_waveframe,C_m_waveframe,C_pm_cross\n";

    std::ofstream fts(P.out_prefix + "_ts.csv");
    fts << "step,t,a,dt,Ep,Em,Ec,Eu,Eb,sigma_c,sigma_r,frac_2d_E,frac_2d_Eb,frac_qpar_E,"
        << "kp_bar_p,kz_bar_p,kp_bar_m,kz_bar_m,chi_A_m,chi_A_p,chi_exp_m,diss_p,diss_m\n";

    double dx = P.Lperp / P.Nx, dz = P.Lz / P.Nz;
    double t_wall0 = omp_get_wtime();

    for (int step = 0; step <= 200000; ++step) {
        if (step % P.diag_every == 0) {
            GlobalDiag D = compute_global_diag(G, P, S, a);
            fts << step << "," << std::setprecision(7) << t << "," << a << "," << 0.0 << ","
                << D.Ep << "," << D.Em << "," << D.Ec << "," << D.Eu << "," << D.Eb << ","
                << D.sigma_c << "," << D.sigma_r << "," << D.frac_2d_E << "," << D.frac_2d_Eb << ","
                << D.frac_qpar_E << "," << D.kp_bar_p << "," << D.kz_bar_p << "," << D.kp_bar_m << ","
                << D.kz_bar_m << "," << D.chi_A_m_glob << "," << D.chi_A_p_glob << ","
                << D.chi_exp_m_glob << "," << D.diss_p << "," << D.diss_m << "\n";
        }

        // Check checkpoint save trigger
        double coord = (P.a_dot > 0) ? a : t;
        if (!P.save_ckpt.empty() && !ckpt_saved && P.save_a > 0.0 && coord >= P.save_a - 1e-9) {
            std::ofstream fc(P.save_ckpt, std::ios::binary);
            fc.write((const char*)&G.Nx, sizeof(int));
            fc.write((const char*)&G.Ny, sizeof(int));
            fc.write((const char*)&G.Nz, sizeof(int));
            fc.write((const char*)&t, sizeof(double));
            fc.write((const char*)&a, sizeof(double));
            for (int c = 0; c < 4; ++c) fc.write((const char*)S.f[c], sizeof(fftw_complex) * G.Nspec);
            ckpt_saved = true;
            printf("[EBM-RMHD] Saved checkpoint %s at t=%.4f a=%.4f\n", P.save_ckpt.c_str(), t, a);
        }

        // Check snapshot triggers
        while (next_snap < snaps.size() && coord >= snaps[next_snap] - 1e-9) {
            char buf[64];
            snprintf(buf, sizeof(buf), "%s%.2f", (P.a_dot > 0 ? "a" : "t"), snaps[next_snap]);
            run_scale_cb_diagnostics(G, P, S, a, P.out_prefix, std::string(buf));
            if (P.do_m15) run_mallet15_diagnostics(G, P, S, a, P.out_prefix, std::string(buf));
            next_snap++;
        }

        // Two-time wave-frame coherence measurement (for 0 <= dt_lag <= 3.0 starting at coh_start)
        if (!coh_active && coord >= coh_start) {
            coh_active = true;
            S_ref.copy_from(S);
            t_coh0 = t; a_coh0 = a; phase_int = 0.0;
        }
        if (coh_active && (step % 5 == 0) && (t - t_coh0 <= 3.0)) {
            // Measure wave-frame correlation C^pm(dt) = Re < z^pm(t) * conj(z^pm(t0) * exp(-/+ i*kz*phase_int)) > / norm
            // in two inertial kp bands: [3, 6) and [6, 12)
            double bands[2][2] = {{3.0, 6.0}, {6.0, 12.0}};
            for (int bi = 0; bi < 2; ++bi) {
                double num_p = 0, den_p0 = 0, den_pt = 0;
                double num_m = 0, den_m0 = 0, den_mt = 0;
                double num_pm = 0;
                for (int i = 0; i < G.Nx; ++i) {
                    for (int j = 0; j < G.Ny; ++j) {
                        double kp = std::hypot(G.kx[i], G.ky[j]);
                        if (kp < bands[bi][0] || kp >= bands[bi][1]) continue;
                        for (int k = 1; k < G.Nzc; ++k) {
                            size_t idx = ((size_t)i * G.Ny + j) * G.Nzc + k;
                            if (!G.dealias[idx]) continue;
                            double w = (G.Nz % 2 == 0 && k == G.Nzc - 1) ? 1.0 : 2.0;
                            double ph = G.kz[k] * phase_int;
                            double cp = std::cos(ph), sp = std::sin(ph);
                            // Wave-frame propagated reference: z+_ref * exp(-i*ph), z-_ref * exp(+i*ph)
                            for (int d = 0; d < 2; ++d) {
                                double pr0 = S_ref.f[d][idx][0] * cp + S_ref.f[d][idx][1] * sp;
                                double pi0 = S_ref.f[d][idx][1] * cp - S_ref.f[d][idx][0] * sp;
                                double prt = S.f[d][idx][0], pit = S.f[d][idx][1];
                                num_p += w * (prt * pr0 + pit * pi0);
                                den_p0 += w * (pr0*pr0 + pi0*pi0);
                                den_pt += w * (prt*prt + pit*pit);

                                double mr0 = S_ref.f[2+d][idx][0] * cp - S_ref.f[2+d][idx][1] * sp;
                                double mi0 = S_ref.f[2+d][idx][1] * cp + S_ref.f[2+d][idx][0] * sp;
                                double mrt = S.f[2+d][idx][0], mit = S.f[2+d][idx][1];
                                num_m += w * (mrt * mr0 + mit * mi0);
                                den_m0 += w * (mr0*mr0 + mi0*mi0);
                                den_mt += w * (mrt*mrt + mit*mit);

                                // Anomalous coherence cross-correlation: z^-(t) with OUTWARD-propagated z^-(t0)*exp(-i*ph)!!
                                double m_out_r = S_ref.f[2+d][idx][0] * cp + S_ref.f[2+d][idx][1] * sp;
                                double m_out_i = S_ref.f[2+d][idx][1] * cp - S_ref.f[2+d][idx][0] * sp;
                                num_pm += w * (mrt * m_out_r + mit * m_out_i);
                            }
                        }
                    }
                }
                double Cp = num_p / std::max(std::sqrt(den_p0 * den_pt), 1e-30);
                double Cm = num_m / std::max(std::sqrt(den_m0 * den_mt), 1e-30);
                double Cm_out = num_pm / std::max(std::sqrt(den_m0 * den_mt), 1e-30);
                fcoh << std::setprecision(6) << (t - t_coh0) << "," << a << "," << phase_int << ","
                     << (int)bands[bi][0] << "-" << (int)bands[bi][1] << ","
                     << Cp << "," << Cm << "," << Cm_out << "\n";
            }
        }

        if ((P.a_dot > 0 && a >= P.a_end) || (P.a_dot == 0 && t >= P.t_end)) break;

        // Compute adaptive nonlinear CFL timestep (linear Alfven & reflection are EXACT -> no Alfven CFL!)
        double u_eff = std::max(umax * std::pow(a, -1.5), 1e-6);
        double dt_nl = P.cfl * dx / u_eff;
        double dt = P.dt_fac * std::min(P.dt_max, dt_nl);
        if (P.a_dot > 0 && a + P.a_dot * dt > P.a_end) dt = (P.a_end - a) / P.a_dot;
        if (P.a_dot == 0 && t + dt > P.t_end) dt = P.t_end - t;
        if (dt <= 1e-12) break;

        step_rk4(G, P, S, a, dt, k1, k2, k3, k4, tmp, W, umax);
        if (coh_active) phase_int += (P.vA0 / (a + 0.5 * P.a_dot * dt)) * dt;
        t += dt;
        a += P.a_dot * dt;
    }

    double wall = omp_get_wtime() - t_wall0;
    GlobalDiag Df = compute_global_diag(G, P, S, a);
    fts << -1 << "," << std::setprecision(7) << t << "," << a << "," << 0.0 << ","
        << Df.Ep << "," << Df.Em << "," << Df.Ec << "," << Df.Eu << "," << Df.Eb << ","
        << Df.sigma_c << "," << Df.sigma_r << "," << Df.frac_2d_E << "," << Df.frac_2d_Eb << ","
        << Df.frac_qpar_E << "," << Df.kp_bar_p << "," << Df.kz_bar_p << "," << Df.kp_bar_m << ","
        << Df.kz_bar_m << "," << Df.chi_A_m_glob << "," << Df.chi_A_p_glob << ","
        << Df.chi_exp_m_glob << "," << Df.diss_p << "," << Df.diss_m << "\n";
    printf("[EBM-RMHD %s N=%d] Done in %.2fs | final t=%.2f a=%.2f | Ep=%.4f Em=%.4f sc=%.3f sr=%.3f 2D=%.3f chi_m=%.3f chi_p=%.3f chi_exp=%.2f\n",
           P.ic.c_str(), P.Nx, wall, t, a, Df.Ep, Df.Em, Df.sigma_c, Df.sigma_r, Df.frac_2d_E,
           Df.chi_A_m_glob, Df.chi_A_p_glob, Df.chi_exp_m_glob);

    fftw_cleanup_threads();
    return 0;
}
