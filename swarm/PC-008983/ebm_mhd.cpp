// Unified 1.5D (oblique), 2.5D, and 3D Compressible Expanding-Box MHD Solver
// Pseudo-spectral (2/3-dealiased) with exact exponential integrating-factor hyperdiffusion
// and SSPRK3 / RK4 time integration, using FFTW3 + OpenMP.
//
// Equations in comoving coordinates (x, y', z') with R(t) = R0 * a(t), a(t) = 1 + a_dot * t:
//   Rescaled variables:
//     rho_t = a^2 * rho
//     p_t   = a^(2*gamma) * p
//     B_t   = (a^2 * Bx, a * By, a * Bz)     [satisfies exact div'(B_t) = 0]
//     u     = (ux, uy, uz)                    [physical velocity perturbation]
//     u_t   = (ux, uy/a, uz/a)
//   Evolution:
//     d_t rho_t = -div'(rho_t * u_t)
//     d_t B_t   = curl'(u_t x B_t)
//     d_t u     = -(u_t . grad') u - (a^2 / rho_t) * grad_phys(p + B^2/2)
//                 + (1 / rho_t) * (B_t . grad') B - (a_dot / a) * (0, uy, uz)
//     d_t p_t   = -(u_t . grad') p_t - gamma * p_t * div'(u_t) [+ heating if enabled]
//
// In 1.5D mode (Ny == 1 && Nz == 1), grad' = (kx_ob, ky_ob, 0) * d/d(xi) with xi in [0, 2*pi),
// representing an exact 1D oblique plane wave/packet whose physical wavevector pancakes as
// k_phys(a) = (kx_ob, ky_ob / a, 0), tan(theta(a)) = (ky_ob / kx_ob) / a = alpha0 / a!
//
// Compile:
//   g++ -O3 -fopenmp -std=c++17 ebm_mhd.cpp -Wl,--no-as-needed
//       /usr/lib/x86_64-linux-gnu/libfftw3_omp.so.3
//       /usr/lib/x86_64-linux-gnu/libfftw3.so.3 -lm -o ebm_mhd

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
fftw_plan fftw_plan_dft_r2c_2d(int n0, int n1, double* in, fftw_complex* out, unsigned flags);
fftw_plan fftw_plan_dft_c2r_2d(int n0, int n1, fftw_complex* in, double* out, unsigned flags);
fftw_plan fftw_plan_dft_r2c_1d(int n0, double* in, fftw_complex* out, unsigned flags);
fftw_plan fftw_plan_dft_c2r_1d(int n0, fftw_complex* in, double* out, unsigned flags);
void fftw_execute_dft_r2c(const fftw_plan p, double* in, fftw_complex* out);
void fftw_execute_dft_c2r(const fftw_plan p, fftw_complex* in, double* out);
void fftw_destroy_plan(fftw_plan p);
}
static const unsigned FFTW_MEASURE_FLAG = 0U;
static const unsigned FFTW_ESTIMATE_FLAG = (1U << 6);

constexpr double PI = 3.14159265358979323846;

struct Params {
    int dim = 1;            // 1 (1.5D oblique), 2 (2.5D), 3 (3D)
    int Nx = 512, Ny = 1, Nz = 1;
    double Lx = 2.0 * PI, Ly = 2.0 * PI, Lz = 2.0 * PI;
    double kx_ob = 1.0;     // 1.5D oblique wavevector x-component
    double ky_ob = 4.0;     // 1.5D oblique wavevector y-component (alpha0 = ky_ob / kx_ob)

    double gamma_ad = 5.0 / 3.0;
    double beta0 = 0.5;     // initial plasma beta = 2*p0 / B0^2
    double psi0_deg = 0.0;  // initial Parker spiral angle in degrees (B0y0/B0x0 = tan(psi0))
    double a_dot = 0.1;     // expansion rate da/dt (a(t) = 1 + a_dot * t)
    double a_end = 10.0;    // stop when a >= a_end (or t >= t_end if a_dot == 0)
    double t_end = 10.0;

    // Initial condition selection
    std::string ic = "lin_oblique";
    // Options:
    //   "lin_oblique"   : 1.5D linearly polarized oblique Alfven seed (dBz = A0*sqrt(2)*cos(xi), dBm = 0, drho = 0)
    //   "arc_oblique"   : 1.5D pre-spherically-polarized arc seed
    //   "cp_test"       : exact circularly polarized parallel Alfven wave (validation / PDI test)
    //   "lin_wave_test" : small-amplitude linear MHD eigenmode test
    //   "pkt_2d"        : 2.5D localized oblique Alfvenic wave packet (optional background noise)
    //   "turb_seed_2d"  : 2.5D seed + broadband reflection-turbulence seed spectrum
    //   "geom_3d_axisym": 3D axisymmetric torsional Alfvenic pulse
    //   "geom_3d_ribbon": 3D planar / ribbon-like (anisotropic perp aspect ratio) seed
    //   "geom_3d_iso"   : 3D transversely isotropic localized shear-Alfven seed
    double A0 = 0.5;        // initial rms normalized amplitude |dB|_rms / B0 (or peak for CP test)
    double alpha0 = 4.0;    // initial aspect ratio ell_par0 / ell_perp0 (for 1.5D sets ky_ob = alpha0 * kx_ob)
    double ribbon_ar = 4.0; // transverse anisotropy ell_z0 / ell_y0 for 3D ribbon
    double noise_amp = 0.0; // seed density / velocity noise amplitude (for PDI or turbulent background)
    double bg_turb_amp = 0.0; // broadband background Alfvenic turbulence rms amplitude (2.5D/3D)
    int seed = 42;
    int wave_mode = 1;      // 1=fast, 2=alfven, 3=slow (for lin_wave_test)
    int k_pkt = 1;          // packet wavenumber carrier in 1.5D/2.5D/3D
    double pkt_width_par = 1.2;  // Gaussian packet parallel half-width (in units of Lx/(2*pi))
    double pkt_width_perp = 0.5; // Gaussian packet perp half-width
    int const_beta = 0;     // if 1, override background pressure scaling so beta_bg = const (controlled test)

    // Dissipation & time stepping
    double nu2 = 0.0;       // physical Laplacian viscosity/resistivity/diffusivity
    double nu4 = 1e-4;      // comoving grid-normalized 4th-order hyperdiffusivity: rate = nu4 * (k/kmax_eff)^4 * kmax_eff
    double cfl = 0.35;
    double dt_max = 0.05;
    int max_steps = 500000;
    int diag_every = 20;
    int nthreads = 4;
    std::string out_ts = "";   // CSV time-series output path
    std::string out_snap = ""; // optional final profile dump
    int verbose = 0;
};

struct EBMGrid {
    int dim, Nx, Ny, Nz;
    size_t Ntot;     // real points
    size_t Nspec;    // complex points
    int Nz_c;        // last dim complex size
    double Lx, Ly, Lz;
    double kx_ob, ky_ob;
    std::vector<double> kx, ky, kz;
    std::vector<uint8_t> dealias; // 1 = keep, 0 = zero (2/3 rule)
    std::vector<double> k4_grid;  // normalized (k_i/k_max)^4 for grid hyperdiffusion
    fftw_plan plan_r2c = nullptr;
    fftw_plan plan_c2r = nullptr;

    void init(const Params& P) {
        dim = P.dim;
        Nx = P.Nx; Ny = (dim >= 2 ? P.Ny : 1); Nz = (dim == 3 ? P.Nz : 1);
        Lx = P.Lx; Ly = P.Ly; Lz = P.Lz;
        kx_ob = P.kx_ob; ky_ob = P.ky_ob;
        Ntot = (size_t)Nx * Ny * Nz;
        if (dim == 1) {
            Nz_c = Nx / 2 + 1;
            Nspec = (size_t)Nz_c;
        } else if (dim == 2) {
            Nz_c = Ny / 2 + 1;
            Nspec = (size_t)Nx * Nz_c;
        } else {
            Nz_c = Nz / 2 + 1;
            Nspec = (size_t)Nx * Ny * Nz_c;
        }

        kx.resize(Nx);
        for (int i = 0; i < Nx; ++i) {
            int m = (i <= Nx / 2) ? i : (i - Nx);
            kx[i] = 2.0 * PI * m / Lx;
        }
        ky.resize(Ny);
        for (int j = 0; j < Ny; ++j) {
            int m = (j <= Ny / 2) ? j : (j - Ny);
            ky[j] = 2.0 * PI * m / Ly;
        }
        kz.resize(Nz);
        for (int k = 0; k < Nz; ++k) {
            int m = (k <= Nz / 2) ? k : (k - Nz);
            kz[k] = 2.0 * PI * m / Lz;
        }

        dealias.assign(Nspec, 1);
        k4_grid.assign(Nspec, 0.0);

        double kxmax = (Nx / 3.0) * (2.0 * PI / Lx);
        double kymax = (Ny > 1) ? (Ny / 3.0) * (2.0 * PI / Ly) : 1.0;
        double kzmax = (Nz > 1) ? (Nz / 3.0) * (2.0 * PI / Lz) : 1.0;

        if (dim == 1) {
            int kcut = Nx / 3;
            for (int i = 0; i < Nz_c; ++i) {
                if (i > kcut) dealias[i] = 0;
                double q = (kcut > 0) ? (double)i / kcut : 0.0;
                k4_grid[i] = q * q * q * q;
            }
        } else if (dim == 2) {
            int kxcut = Nx / 3, kycut = Ny / 3;
            for (int i = 0; i < Nx; ++i) {
                int mx = (i <= Nx / 2) ? i : (i - Nx);
                for (int j = 0; j < Nz_c; ++j) {
                    size_t idx = (size_t)i * Nz_c + j;
                    if (std::abs(mx) > kxcut || j > kycut) dealias[idx] = 0;
                    double qx = (kxcut > 0) ? (double)mx / kxcut : 0.0;
                    double qy = (kycut > 0) ? (double)j / kycut : 0.0;
                    double q2 = qx * qx + qy * qy;
                    k4_grid[idx] = q2 * q2;
                }
            }
        } else {
            int kxcut = Nx / 3, kycut = Ny / 3, kzcut = Nz / 3;
            for (int i = 0; i < Nx; ++i) {
                int mx = (i <= Nx / 2) ? i : (i - Nx);
                for (int j = 0; j < Ny; ++j) {
                    int my = (j <= Ny / 2) ? j : (j - Ny);
                    for (int k = 0; k < Nz_c; ++k) {
                        size_t idx = ((size_t)i * Ny + j) * Nz_c + k;
                        if (std::abs(mx) > kxcut || std::abs(my) > kycut || k > kzcut) dealias[idx] = 0;
                        double qx = (kxcut > 0) ? (double)mx / kxcut : 0.0;
                        double qy = (kycut > 0) ? (double)my / kycut : 0.0;
                        double qz = (kzcut > 0) ? (double)k / kzcut : 0.0;
                        double q2 = qx * qx + qy * qy + qz * qz;
                        k4_grid[idx] = q2 * q2;
                    }
                }
            }
        }
        (void)kxmax; (void)kymax; (void)kzmax;

        // Allocate temporary buffers for FFTW planning (use MEASURE for 2D/3D speed, ESTIMATE for 1D)
        double* tmp_r = (double*)fftw_malloc(sizeof(double) * Ntot);
        fftw_complex* tmp_c = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * Nspec);
        if (dim == 1) {
            plan_r2c = fftw_plan_dft_r2c_1d(Nx, tmp_r, tmp_c, FFTW_ESTIMATE_FLAG);
            plan_c2r = fftw_plan_dft_c2r_1d(Nx, tmp_c, tmp_r, FFTW_ESTIMATE_FLAG);
        } else if (dim == 2) {
            plan_r2c = fftw_plan_dft_r2c_2d(Nx, Ny, tmp_r, tmp_c, FFTW_MEASURE_FLAG);
            plan_c2r = fftw_plan_dft_c2r_2d(Nx, Ny, tmp_c, tmp_r, FFTW_MEASURE_FLAG);
        } else {
            plan_r2c = fftw_plan_dft_r2c_3d(Nx, Ny, Nz, tmp_r, tmp_c, FFTW_MEASURE_FLAG);
            plan_c2r = fftw_plan_dft_c2r_3d(Nx, Ny, Nz, tmp_c, tmp_r, FFTW_MEASURE_FLAG);
        }
        fftw_free(tmp_r);
        fftw_free(tmp_c);
    }

    ~EBMGrid() {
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

    void c2r(fftw_complex* c, double* r, fftw_complex* work) const {
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < Nspec; ++i) {
            work[i][0] = c[i][0];
            work[i][1] = c[i][1];
        }
        fftw_execute_dft_c2r(plan_c2r, work, r);
    }

    // Compute comoving wavevector components (kx', ky', kz') for spectral index idx
    inline void get_kprime(size_t idx, double& kxp, double& kyp, double& kzp) const {
        if (dim == 1) {
            double m = kx[idx]; // since idx in [0, Nx/2], kx[idx] = 2*pi*idx/Lx
            kxp = kx_ob * m;
            kyp = ky_ob * m;
            kzp = 0.0;
        } else if (dim == 2) {
            size_t i = idx / Nz_c;
            size_t j = idx % Nz_c;
            kxp = kx[i];
            kyp = ky[j];
            kzp = 0.0;
        } else {
            size_t ij = idx / Nz_c;
            size_t k = idx % Nz_c;
            size_t i = ij / Ny;
            size_t j = ij % Ny;
            kxp = kx[i];
            kyp = ky[j];
            kzp = kz[k];
        }
    }
};

// State holds 8 spectral fields: 0:ln(rho_t), 1:ux, 2:uy, 3:uz, 4:Btx, 5:Bty, 6:Btz, 7:s=ln(p_t/rho_t^gamma)
// Using log-density ln(rho_t) and specific entropy s guarantees strict positivity rho > 0, p > 0 everywhere!
struct SpecState {
    static constexpr int NV = 8;
    fftw_complex* f[NV];
    size_t Nspec = 0;

    void alloc(size_t ns) {
        Nspec = ns;
        for (int v = 0; v < NV; ++v) {
            f[v] = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * Nspec);
            std::memset(f[v], 0, sizeof(fftw_complex) * Nspec);
        }
    }
    void free_all() {
        for (int v = 0; v < NV; ++v) if (f[v]) { fftw_free(f[v]); f[v] = nullptr; }
    }
    void copy_from(const SpecState& o) {
        for (int v = 0; v < NV; ++v) {
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < Nspec; ++i) {
                f[v][i][0] = o.f[v][i][0];
                f[v][i][1] = o.f[v][i][1];
            }
        }
    }
};

struct WorkBufs {
    double* r[8];     // real-space state
    double* tmp_r[9]; // scratch real arrays (gradients / fluxes / products)
    fftw_complex* work_c;
    fftw_complex* grad_c[3];

    void alloc(size_t Ntot, size_t Nspec) {
        for (int i = 0; i < 8; ++i) r[i] = (double*)fftw_malloc(sizeof(double) * Ntot);
        for (int i = 0; i < 9; ++i) tmp_r[i] = (double*)fftw_malloc(sizeof(double) * Ntot);
        work_c = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * Nspec);
        for (int i = 0; i < 3; ++i) grad_c[i] = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * Nspec);
    }
    void free_all() {
        for (int i = 0; i < 8; ++i) fftw_free(r[i]);
        for (int i = 0; i < 9; ++i) fftw_free(tmp_r[i]);
        fftw_free(work_c);
        for (int i = 0; i < 3; ++i) fftw_free(grad_c[i]);
    }
};

// Project B_t onto exact div'(B_t) = 0 and dealias all fields
void project_and_dealias(const EBMGrid& G, SpecState& S) {
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < G.Nspec; ++i) {
        if (!G.dealias[i]) {
            for (int v = 0; v < 8; ++v) { S.f[v][i][0] = 0.0; S.f[v][i][1] = 0.0; }
            continue;
        }
        double kxp, kyp, kzp;
        G.get_kprime(i, kxp, kyp, kzp);
        double k2 = kxp * kxp + kyp * kyp + kzp * kzp;
        if (k2 > 1e-30) {
            double dot_re = kxp * S.f[4][i][0] + kyp * S.f[5][i][0] + kzp * S.f[6][i][0];
            double dot_im = kxp * S.f[4][i][1] + kyp * S.f[5][i][1] + kzp * S.f[6][i][1];
            double invk2 = 1.0 / k2;
            S.f[4][i][0] -= kxp * dot_re * invk2; S.f[4][i][1] -= kxp * dot_im * invk2;
            S.f[5][i][0] -= kyp * dot_re * invk2; S.f[5][i][1] -= kyp * dot_im * invk2;
            S.f[6][i][0] -= kzp * dot_re * invk2; S.f[6][i][1] -= kzp * dot_im * invk2;
        }
    }
}

// Compute physical gradient of a spectral field into real arrays gx, gy, gz (comoving d/dx, d/dy', d/dz' scaled by (1, 1/a, 1/a) if phys=true)
void compute_grad(const EBMGrid& G, fftw_complex* f_c, WorkBufs& W, double* gx, double* gy, double* gz, double inv_a_y, double inv_a_z) {
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < G.Nspec; ++i) {
        double kxp, kyp, kzp;
        G.get_kprime(i, kxp, kyp, kzp);
        double fr = f_c[i][0], fi = f_c[i][1];
        // i * k * (fr + i fi) = (-k*fi, k*fr)
        W.grad_c[0][i][0] = -kxp * fi; W.grad_c[0][i][1] = kxp * fr;
        W.grad_c[1][i][0] = -(kyp * inv_a_y) * fi; W.grad_c[1][i][1] = (kyp * inv_a_y) * fr;
        W.grad_c[2][i][0] = -(kzp * inv_a_z) * fi; W.grad_c[2][i][1] = (kzp * inv_a_z) * fr;
    }
    G.c2r(W.grad_c[0], gx, W.work_c);
    G.c2r(W.grad_c[1], gy, W.work_c);
    if (G.dim == 3) {
        G.c2r(W.grad_c[2], gz, W.work_c);
    } else {
        std::memset(gz, 0, sizeof(double) * G.Ntot);
    }
}

// Compute RHS of ideal EBM-MHD (dissipation handled by integrating factor)
void compute_rhs(const EBMGrid& G, const Params& P, const SpecState& S, double a, WorkBufs& W, SpecState& RHS, double& max_speed, double& min_rho_t, double& min_p_t) {
    const double inv_a = 1.0 / a;
    const double inv_a2 = inv_a * inv_a;
    const double a2 = a * a;
    const double a_pow_p = P.const_beta ? (a2 * a2) : std::pow(a, 2.0 * P.gamma_ad);
    // Physical p = p_t / a_pow_p. Check: if const_beta==1, p = p_t / a^4 so p/B0x^2 = const!
    const double inv_ap = 1.0 / a_pow_p;
    const double a_dot_over_a = P.a_dot * inv_a;
    const double g_ad = P.gamma_ad;
    const size_t Ntot = G.Ntot;

    // 1. Transform all 8 state fields to real space:
    //    W.r[0] = ln(rho_t), W.r[1..3] = u, W.r[4..6] = B_t, W.r[7] = s = ln(p_t / rho_t^gamma)
    for (int v = 0; v < 8; ++v) G.c2r(S.f[v], W.r[v], W.work_c);

    // Check finiteness & max wave speed
    double ms = 0.0, mr = 1e30, mp = 1e30;
    #pragma omp parallel for reduction(max:ms) reduction(min:mr,mp) schedule(static)
    for (size_t i = 0; i < Ntot; ++i) {
        double lrt = W.r[0][i];
        double sv  = W.r[7][i];
        if (!std::isfinite(lrt) || !std::isfinite(sv) || lrt < -15.0 || lrt > 15.0 || sv < -30.0 || sv > 30.0) {
            ms = NAN; continue;
        }
        double rt = std::exp(lrt);
        double pt = std::exp(g_ad * lrt + sv);
        if (rt < mr) mr = rt;
        if (pt < mp) mp = pt;
        double rho = rt * inv_a2;
        double p   = pt * inv_ap;
        double Bx  = W.r[4][i] * inv_a2;
        double By  = W.r[5][i] * inv_a;
        double Bz  = W.r[6][i] * inv_a;
        double B2  = Bx * Bx + By * By + Bz * Bz;
        double cf  = std::sqrt((g_ad * p + B2) / rho);
        double umax = std::max({std::abs(W.r[1][i]), std::abs(W.r[2][i]) * inv_a, std::abs(W.r[3][i]) * inv_a});
        double sp = umax + cf;
        if (sp > ms) ms = sp;
    }
    max_speed = ms; min_rho_t = mr; min_p_t = mp;
    if (!std::isfinite(max_speed)) return;

    // 2. Induction: d_t B_t = curl'(u_t x B_t)
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < Ntot; ++i) {
        double utx = W.r[1][i], uty = W.r[2][i] * inv_a, utz = W.r[3][i] * inv_a;
        double Btx = W.r[4][i], Bty = W.r[5][i], Btz = W.r[6][i];
        W.tmp_r[0][i] = uty * Btz - utz * Bty;
        W.tmp_r[1][i] = utz * Btx - utx * Btz;
        W.tmp_r[2][i] = utx * Bty - uty * Btx;
    }
    G.r2c(W.tmp_r[0], W.grad_c[0]);
    G.r2c(W.tmp_r[1], W.grad_c[1]);
    G.r2c(W.tmp_r[2], W.grad_c[2]);
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < G.Nspec; ++i) {
        if (!G.dealias[i]) {
            for (int v = 4; v <= 6; ++v) RHS.f[v][i][0] = RHS.f[v][i][1] = 0.0;
            continue;
        }
        double kxp, kyp, kzp;
        G.get_kprime(i, kxp, kyp, kzp);
        double m0r = W.grad_c[0][i][0], m0i = W.grad_c[0][i][1];
        double m1r = W.grad_c[1][i][0], m1i = W.grad_c[1][i][1];
        double m2r = W.grad_c[2][i][0], m2i = W.grad_c[2][i][1];
        RHS.f[4][i][0] = -(kyp * m2i - kzp * m1i); RHS.f[4][i][1] = (kyp * m2r - kzp * m1r);
        RHS.f[5][i][0] = -(kzp * m0i - kxp * m2i); RHS.f[5][i][1] = (kzp * m0r - kxp * m2r);
        RHS.f[6][i][0] = -(kxp * m1i - kyp * m0i); RHS.f[6][i][1] = (kxp * m1r - kyp * m0r);
    }

    // 3. Lorentz force (a^2/rho_t) * (J x B) - (a_dot/a)*(0, uy, uz) into tmp_r[3..5]
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < G.Nspec; ++i) {
        double kxp, kyp, kzp;
        G.get_kprime(i, kxp, kyp, kzp);
        double kx = kxp, ky = kyp * inv_a, kz = kzp * inv_a;
        double bxr = S.f[4][i][0] * inv_a2, bxi = S.f[4][i][1] * inv_a2;
        double byr = S.f[5][i][0] * inv_a,  byi = S.f[5][i][1] * inv_a;
        double bzr = S.f[6][i][0] * inv_a,  bzi = S.f[6][i][1] * inv_a;
        W.grad_c[0][i][0] = -(ky * bzi - kz * byi); W.grad_c[0][i][1] = (ky * bzr - kz * byr);
        W.grad_c[1][i][0] = -(kz * bxi - kx * bzi); W.grad_c[1][i][1] = (kz * bxr - kx * bzr);
        W.grad_c[2][i][0] = -(kx * byi - ky * bxi); W.grad_c[2][i][1] = (kx * byr - ky * bxr);
    }
    G.c2r(W.grad_c[0], W.tmp_r[0], W.work_c);
    G.c2r(W.grad_c[1], W.tmp_r[1], W.work_c);
    G.c2r(W.grad_c[2], W.tmp_r[2], W.work_c);

    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < Ntot; ++i) {
        double inv_rho = a2 * std::exp(-W.r[0][i]);
        double Jx = W.tmp_r[0][i], Jy = W.tmp_r[1][i], Jz = W.tmp_r[2][i];
        double Bx = W.r[4][i] * inv_a2, By = W.r[5][i] * inv_a, Bz = W.r[6][i] * inv_a;
        W.tmp_r[3][i] = inv_rho * (Jy * Bz - Jz * By);
        W.tmp_r[4][i] = inv_rho * (Jz * Bx - Jx * Bz) - a_dot_over_a * W.r[2][i];
        W.tmp_r[5][i] = inv_rho * (Jx * By - Jy * Bx) - a_dot_over_a * W.r[3][i];
    }

    // 4. Vorticity omega = grad_phys x u -> subtract omega x u; store 0.5*u^2 in tmp_r[6]
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < G.Nspec; ++i) {
        double kxp, kyp, kzp;
        G.get_kprime(i, kxp, kyp, kzp);
        double kx = kxp, ky = kyp * inv_a, kz = kzp * inv_a;
        double uxr = S.f[1][i][0], uxi = S.f[1][i][1];
        double uyr = S.f[2][i][0], uyi = S.f[2][i][1];
        double uzr = S.f[3][i][0], uzi = S.f[3][i][1];
        W.grad_c[0][i][0] = -(ky * uzi - kz * uyi); W.grad_c[0][i][1] = (ky * uzr - kz * uyr);
        W.grad_c[1][i][0] = -(kz * uxi - kx * uzi); W.grad_c[1][i][1] = (kz * uxr - kx * uzr);
        W.grad_c[2][i][0] = -(kx * uyi - ky * uxi); W.grad_c[2][i][1] = (kx * uyr - ky * uxr);
    }
    G.c2r(W.grad_c[0], W.tmp_r[0], W.work_c);
    G.c2r(W.grad_c[1], W.tmp_r[1], W.work_c);
    G.c2r(W.grad_c[2], W.tmp_r[2], W.work_c);
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < Ntot; ++i) {
        double wx = W.tmp_r[0][i], wy = W.tmp_r[1][i], wz = W.tmp_r[2][i];
        double ux = W.r[1][i], uy = W.r[2][i], uz = W.r[3][i];
        W.tmp_r[3][i] -= (wy * uz - wz * uy);
        W.tmp_r[4][i] -= (wz * ux - wx * uz);
        W.tmp_r[5][i] -= (wx * uy - wy * ux);
        W.tmp_r[6][i] = 0.5 * (ux * ux + uy * uy + uz * uz);
    }

    // 5. Log-density continuity & pressure gradient:
    //    d_t ln(rho_t) = -(u . grad_phys) ln(rho_t) - div_phys(u)
    //    d_t s         = -(u . grad_phys) s
    //    -(1/rho) grad_phys(p) = -(a^2 * inv_ap) * exp((gamma-1)*ln(rho_t) + s) * (gamma * grad_phys ln(rho_t) + grad_phys s)
    // Compute div_phys(u) into tmp_r[8]
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < G.Nspec; ++i) {
        double kxp, kyp, kzp;
        G.get_kprime(i, kxp, kyp, kzp);
        double kx = kxp, ky = kyp * inv_a, kz = kzp * inv_a;
        W.grad_c[0][i][0] = -(kx * S.f[1][i][1] + ky * S.f[2][i][1] + kz * S.f[3][i][1]);
        W.grad_c[0][i][1] =  (kx * S.f[1][i][0] + ky * S.f[2][i][0] + kz * S.f[3][i][0]);
    }
    G.c2r(W.grad_c[0], W.tmp_r[8], W.work_c);

    // grad_phys(ln_rt) -> tmp_r[0..2]
    compute_grad(G, S.f[0], W, W.tmp_r[0], W.tmp_r[1], W.tmp_r[2], inv_a, inv_a);
    const double p_mom_fac = a2 * inv_ap;
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < Ntot; ++i) {
        double gx = W.tmp_r[0][i], gy = W.tmp_r[1][i], gz = W.tmp_r[2][i];
        // RHS for ln(rho_t) stored in tmp_r[7] temporarily
        W.tmp_r[7][i] = -(W.r[1][i] * gx + W.r[2][i] * gy + W.r[3][i] * gz) - W.tmp_r[8][i];
        // Pressure gradient contribution from gamma * grad_phys(ln_rt):
        double cs2_over_g = p_mom_fac * std::exp((g_ad - 1.0) * W.r[0][i] + W.r[7][i]);
        W.tmp_r[3][i] -= g_ad * cs2_over_g * gx;
        W.tmp_r[4][i] -= g_ad * cs2_over_g * gy;
        W.tmp_r[5][i] -= g_ad * cs2_over_g * gz;
    }
    G.r2c(W.tmp_r[7], RHS.f[0]);
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < G.Nspec; ++i) {
        if (!G.dealias[i]) { RHS.f[0][i][0] = RHS.f[0][i][1] = 0.0; }
    }

    // grad_phys(s) -> tmp_r[0..2]
    compute_grad(G, S.f[7], W, W.tmp_r[0], W.tmp_r[1], W.tmp_r[2], inv_a, inv_a);
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < Ntot; ++i) {
        double sx = W.tmp_r[0][i], sy = W.tmp_r[1][i], sz = W.tmp_r[2][i];
        W.tmp_r[7][i] = -(W.r[1][i] * sx + W.r[2][i] * sy + W.r[3][i] * sz);
        double cs2_over_g = p_mom_fac * std::exp((g_ad - 1.0) * W.r[0][i] + W.r[7][i]);
        W.tmp_r[3][i] -= cs2_over_g * sx;
        W.tmp_r[4][i] -= cs2_over_g * sy;
        W.tmp_r[5][i] -= cs2_over_g * sz;
    }
    G.r2c(W.tmp_r[7], RHS.f[7]);
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < G.Nspec; ++i) {
        if (!G.dealias[i]) { RHS.f[7][i][0] = RHS.f[7][i][1] = 0.0; }
    }

    // 6. Transform momentum RHS (tmp_r[3..5]) and 0.5*u^2 (tmp_r[6]) to spectral space
    G.r2c(W.tmp_r[6], W.grad_c[0]);
    for (int c = 0; c < 3; ++c) G.r2c(W.tmp_r[3 + c], RHS.f[1 + c]);
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < G.Nspec; ++i) {
        if (!G.dealias[i]) {
            for (int c = 0; c < 3; ++c) RHS.f[1 + c][i][0] = RHS.f[1 + c][i][1] = 0.0;
            continue;
        }
        double kxp, kyp, kzp;
        G.get_kprime(i, kxp, kyp, kzp);
        double ke_r = W.grad_c[0][i][0], ke_i = W.grad_c[0][i][1];
        RHS.f[1][i][0] += kxp * ke_i;           RHS.f[1][i][1] -= kxp * ke_r;
        RHS.f[2][i][0] += (kyp * inv_a) * ke_i; RHS.f[2][i][1] -= (kyp * inv_a) * ke_r;
        RHS.f[3][i][0] += (kzp * inv_a) * ke_i; RHS.f[3][i][1] -= (kzp * inv_a) * ke_r;
    }
}

// Apply exact exponential dissipation factor exp(-dt * (nu2 * k_phys^2 + nu4_rate * k4_grid))
void apply_dissipation(const EBMGrid& G, const Params& P, SpecState& S, double a, double dt, double max_speed) {
    if (P.nu2 <= 0.0 && P.nu4 <= 0.0) return;
    const double inv_a2 = 1.0 / (a * a);
    // Scale grid hyperdiffusion rate naturally with local wave crossing frequency at k_cut
    double kcut_scale = (G.dim == 1)
        ? (std::sqrt(G.kx_ob * G.kx_ob + G.ky_ob * G.ky_ob * inv_a2) * (G.Nx / 3.0) * (2.0 * PI / G.Lx))
        : ((G.Nx / 3.0) * (2.0 * PI / G.Lx));
    double nu4_eff = P.nu4 * std::max(max_speed, 1.0) * kcut_scale;
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < G.Nspec; ++i) {
        if (!G.dealias[i]) continue;
        double kxp, kyp, kzp;
        G.get_kprime(i, kxp, kyp, kzp);
        double k2_phys = kxp * kxp + (kyp * kyp + kzp * kzp) * inv_a2;
        double rate = P.nu2 * k2_phys + nu4_eff * G.k4_grid[i];
        if (rate > 0.0) {
            double fac = std::exp(-dt * rate);
            for (int v = 0; v < 8; ++v) {
                S.f[v][i][0] *= fac;
                S.f[v][i][1] *= fac;
            }
        }
    }
}

// Diagnostics structure
struct Diag {
    double t, a;
    double A_rms;         // |dB|_rms / B0
    double dBpar_min;     // min(dB_par / B0)
    double theta_max_deg; // max deflection angle from B0(a) in degrees
    double theta_rms_deg; // rms deflection angle in degrees
    double f_sb90;        // volume fraction with theta > 90 deg (B . b0_hat < 0)
    double f_sb60;        // volume fraction with theta > 60 deg
    double CB;            // magnetic compressibility: std(|B|) / |dB|_rms
    double dBmag_rms;     // std(|B|) / B0
    double drho_rms;      // std(rho) / rho0
    double sigma_c;       // normalized cross helicity
    double sigma_r;       // normalized residual energy
    double zp_rms, zm_rms;// rms Elsasser amplitudes / vA0(a)
    double beta_bg;       // background plasma beta(a)
    double E_tot;         // total energy density (normalized to B0^2)
    double divB_err;      // max |div'(B_t)| / B0
    double min_rho_ratio; // min(rho)/rho0
};

Diag compute_diag(const EBMGrid& G, const Params& P, const SpecState& S, double t, double a, WorkBufs& W) {
    const double inv_a = 1.0 / a;
    const double inv_a2 = inv_a * inv_a;
    const double a_pow_p = P.const_beta ? (a * a * a * a) : std::pow(a, 2.0 * P.gamma_ad);
    const double inv_ap = 1.0 / a_pow_p;
    const size_t Ntot = G.Ntot;

    for (int v = 0; v < 8; ++v) G.c2r(S.f[v], W.r[v], W.work_c);

    // Mean magnetic field B0(a) and mean density rho0(a)
    double B0x = 0.0, B0y = 0.0, B0z = 0.0, rho0 = 0.0, p0 = 0.0;
    #pragma omp parallel for reduction(+:B0x,B0y,B0z,rho0,p0) schedule(static)
    for (size_t i = 0; i < Ntot; ++i) {
        double rt = std::exp(W.r[0][i]);
        double pt = std::exp(P.gamma_ad * W.r[0][i] + W.r[7][i]);
        rho0 += rt * inv_a2;
        B0x  += W.r[4][i] * inv_a2;
        B0y  += W.r[5][i] * inv_a;
        B0z  += W.r[6][i] * inv_a;
        p0   += pt * inv_ap;
    }
    double invN = 1.0 / (double)Ntot;
    rho0 *= invN; B0x *= invN; B0y *= invN; B0z *= invN; p0 *= invN;
    double B0mag = std::sqrt(B0x * B0x + B0y * B0y + B0z * B0z);
    double b0x = B0x / B0mag, b0y = B0y / B0mag, b0z = B0z / B0mag;
    double vA0 = B0mag / std::sqrt(rho0);

    double sum_dB2 = 0.0, sum_Bmag = 0.0, sum_Bmag2 = 0.0, sum_drho2 = 0.0;
    double sum_zp2 = 0.0, sum_zm2 = 0.0, sum_u2 = 0.0, sum_b2 = 0.0;
    double sum_Etot = 0.0, sum_th2 = 0.0;
    double min_dBpar = 1e30, max_th = 0.0, min_r = 1e30;
    size_t cnt90 = 0, cnt60 = 0;

    // Mean velocity
    double u0x = 0.0, u0y = 0.0, u0z = 0.0;
    #pragma omp parallel for reduction(+:u0x,u0y,u0z) schedule(static)
    for (size_t i = 0; i < Ntot; ++i) { u0x += W.r[1][i]; u0y += W.r[2][i]; u0z += W.r[3][i]; }
    u0x *= invN; u0y *= invN; u0z *= invN;

    #pragma omp parallel for reduction(+:sum_dB2,sum_Bmag,sum_Bmag2,sum_drho2,sum_zp2,sum_zm2,sum_u2,sum_b2,sum_Etot,sum_th2,cnt90,cnt60) reduction(min:min_dBpar,min_r) reduction(max:max_th) schedule(static)
    for (size_t i = 0; i < Ntot; ++i) {
        double rt  = std::exp(W.r[0][i]);
        double pt  = std::exp(P.gamma_ad * W.r[0][i] + W.r[7][i]);
        double rho = rt * inv_a2;
        double p   = pt * inv_ap;
        double ux  = W.r[1][i] - u0x, uy = W.r[2][i] - u0y, uz = W.r[3][i] - u0z;
        double Bx  = W.r[4][i] * inv_a2, By = W.r[5][i] * inv_a, Bz = W.r[6][i] * inv_a;
        double dBx = Bx - B0x, dBy = By - B0y, dBz = Bz - B0z;
        double dB2 = dBx * dBx + dBy * dBy + dBz * dBz;
        double Bmag = std::sqrt(Bx * Bx + By * By + Bz * Bz);
        double Bpar = Bx * b0x + By * b0y + Bz * b0z;
        double dBpar = (Bpar - B0mag) / B0mag;
        double cos_th = std::clamp(Bpar / std::max(Bmag, 1e-30), -1.0, 1.0);
        double th = std::acos(cos_th) * (180.0 / PI);

        sum_dB2 += dB2;
        sum_Bmag += Bmag;
        sum_Bmag2 += Bmag * Bmag;
        sum_drho2 += (rho - rho0) * (rho - rho0);
        sum_th2 += th * th;
        if (dBpar < min_dBpar) min_dBpar = dBpar;
        if (th > max_th) max_th = th;
        if (th > 90.0) cnt90++;
        if (th > 60.0) cnt60++;
        if (rho / rho0 < min_r) min_r = rho / rho0;

        // Elsasser variables: outward along +B0 is z+ = du - dB/sqrt(rho0), inward is z- = du + dB/sqrt(rho0)
        double inv_sr = 1.0 / std::sqrt(rho0);
        double dbx = dBx * inv_sr, dby = dBy * inv_sr, dbz = dBz * inv_sr;
        double zpx = ux - dbx, zpy = uy - dby, zpz = uz - dbz;
        double zmx = ux + dbx, zmy = uy + dby, zmz = uz + dbz;
        sum_zp2 += zpx * zpx + zpy * zpy + zpz * zpz;
        sum_zm2 += zmx * zmx + zmy * zmy + zmz * zmz;
        sum_u2  += ux * ux + uy * uy + uz * uz;
        sum_b2  += dbx * dbx + dby * dby + dbz * dbz;

        double ut2 = W.r[1][i] * W.r[1][i] + W.r[2][i] * W.r[2][i] + W.r[3][i] * W.r[3][i];
        sum_Etot += 0.5 * rho * ut2 + p / (P.gamma_ad - 1.0) + 0.5 * Bmag * Bmag;
    }

    double dB_rms = std::sqrt(sum_dB2 * invN);
    double mean_Bmag = sum_Bmag * invN;
    double var_Bmag = std::max(0.0, sum_Bmag2 * invN - mean_Bmag * mean_Bmag);
    double std_Bmag = std::sqrt(var_Bmag);

    // Check spectral div'(B_t)
    double div_err = 0.0;
    for (size_t i = 0; i < G.Nspec; ++i) {
        double kxp, kyp, kzp;
        G.get_kprime(i, kxp, kyp, kzp);
        double dr = kxp * S.f[4][i][0] + kyp * S.f[5][i][0] + kzp * S.f[6][i][0];
        double di = kxp * S.f[4][i][1] + kyp * S.f[5][i][1] + kzp * S.f[6][i][1];
        div_err = std::max(div_err, std::hypot(dr, di));
    }

    Diag D;
    D.t = t; D.a = a;
    D.A_rms = dB_rms / B0mag;
    D.dBpar_min = min_dBpar;
    D.theta_max_deg = max_th;
    D.theta_rms_deg = std::sqrt(sum_th2 * invN);
    D.f_sb90 = (double)cnt90 * invN;
    D.f_sb60 = (double)cnt60 * invN;
    D.CB = (dB_rms > 1e-12) ? (std_Bmag / dB_rms) : 0.0;
    D.dBmag_rms = std_Bmag / B0mag;
    D.drho_rms = std::sqrt(sum_drho2 * invN) / rho0;
    double ep = sum_zp2 * invN, em = sum_zm2 * invN;
    double eu = sum_u2 * invN, eb = sum_b2 * invN;
    D.sigma_c = (ep + em > 1e-30) ? (ep - em) / (ep + em) : 0.0;
    D.sigma_r = (eu + eb > 1e-30) ? (eu - eb) / (eu + eb) : 0.0;
    D.zp_rms = std::sqrt(ep) / vA0;
    D.zm_rms = std::sqrt(em) / vA0;
    D.beta_bg = 2.0 * p0 / (B0mag * B0mag);
    D.E_tot = (sum_Etot * invN) / (B0mag * B0mag);
    D.divB_err = div_err;
    D.min_rho_ratio = min_r;
    return D;
}

// Initialize fields according to P.ic
void init_state(const EBMGrid& G, const Params& P, SpecState& S, WorkBufs& W) {
    const size_t Ntot = G.Ntot;
    const double psi0 = P.psi0_deg * PI / 180.0;
    const double B0x0 = std::cos(psi0);
    const double B0y0 = std::sin(psi0);
    const double B0z0 = 0.0;
    const double rho0 = 1.0;
    const double p0 = 0.5 * P.beta0; // since B0 = 1

    std::mt19937_64 rng(P.seed);
    std::normal_distribution<double> gdist(0.0, 1.0);

    // Initialize uniform background
    for (size_t i = 0; i < Ntot; ++i) {
        W.r[0][i] = rho0;
        W.r[1][i] = 0.0; W.r[2][i] = 0.0; W.r[3][i] = 0.0;
        W.r[4][i] = B0x0; W.r[5][i] = B0y0; W.r[6][i] = B0z0;
        W.r[7][i] = p0;
    }

    if (P.ic == "lin_oblique" && G.dim == 1) {
        // Linearly polarized outward Alfvenic seed along z_hat (perpendicular to both k_hat and B0_hat):
        //   dBz = sqrt(2)*A0*cos(k_pkt * xi), dBx = dBy = 0, duz = -dBz (pure outward z+ along +B0), drho = 0!
        // Note: NOT constant |B|! |B|^2 = 1 + 2*A0^2*cos^2(k_pkt*xi).
        // Optionally add tiny broadband density noise (noise_amp) to seed PDI cleanly!
        int kp = std::max(1, P.k_pkt);
        for (int i = 0; i < G.Nx; ++i) {
            double xi = 2.0 * PI * i / G.Nx;
            double dBz = std::sqrt(2.0) * P.A0 * std::cos(kp * xi);
            W.r[6][i] += dBz;
            W.r[3][i] -= dBz; // outward along +B0
            if (P.noise_amp > 0.0) {
                W.r[0][i] += P.noise_amp * gdist(rng);
            }
        }
    } else if (P.ic == "lin_oblique_pkt" && G.dim == 1) {
        // Localized 1.5D linearly polarized oblique Gaussian wave packet in [0, Lx)
        // Allows radiated fast/slow magnetosonic waves to physically separate from the Alfvenic core!
        double sig = P.pkt_width_par;
        double kp = (double)std::max(1, P.k_pkt);
        for (int i = 0; i < G.Nx; ++i) {
            double xi = G.Lx * i / G.Nx - 0.5 * G.Lx;
            double env = std::exp(-0.5 * (xi * xi) / (sig * sig));
            double dBz = std::sqrt(2.0) * P.A0 * env * std::cos(kp * xi);
            W.r[6][i] += dBz;
            W.r[3][i] -= dBz;
            if (P.noise_amp > 0.0) W.r[0][i] += P.noise_amp * gdist(rng);
        }
    } else if (P.ic == "arc_oblique" && G.dim == 1) {
        // Pre-spherically-polarized arc wave with exact constant |B| and k.dB = 0 at a=1:
        // Unit vectors: p_hat = (kx, ky, 0)/|k|, m_hat = (-ky, kx, 0)/|k|, z_hat = (0,0,1).
        double km = std::hypot(G.kx_ob, G.ky_ob);
        double px = G.kx_ob / km, py = G.ky_ob / km;
        double mx = -py, my = px;
        double Bp = B0x0 * px + B0y0 * py;
        double Bm0 = B0x0 * mx + B0y0 * my; // = -sin(theta0 - psi0)
        // Solve for phi_m so that exact arc polarization has rms amplitude A0:
        // Use simple iteration: B_sph = sqrt(1 + A0^2), Rc = sqrt(B_sph^2 - Bp^2),
        // Bm = Rc*cos(phi), Bz = Rc*sin(phi), choose phi(xi) = phi_m*cos(xi) with <cos phi> = J0(phi_m) = |Bm0|/Rc
        // Wait: to handle arbitrary A0 without Bessel inversion issues, match exact constant |B| via:
        // Let dBz = sqrt(2)*A0*cos(xi) projected onto circle, or directly solve J0(phi_m) = |Bm0|/Rc!
        double Bsph = std::sqrt(1.0 + P.A0 * P.A0);
        double Rc = std::sqrt(std::max(1e-12, Bsph * Bsph - Bp * Bp));
        double target = std::abs(Bm0) / Rc;
        double sgn_m = (Bm0 >= 0.0) ? 1.0 : -1.0;
        // Bisect phi_m in [0, 2.4048] so J0(phi_m) = target
        double lo = 0.0, hi = 2.4048;
        for (int it = 0; it < 60; ++it) {
            double mid = 0.5 * (lo + hi);
            double avg = 0.0;
            for (int k = 0; k < 256; ++k) avg += std::cos(mid * std::cos(2.0 * PI * k / 256.0));
            avg /= 256.0;
            if (avg > target) lo = mid; else hi = mid;
        }
        double phi_m = 0.5 * (lo + hi);
        for (int i = 0; i < G.Nx; ++i) {
            double xi = 2.0 * PI * i / G.Nx;
            double phi = phi_m * std::cos(xi);
            double Bm = sgn_m * Rc * std::cos(phi);
            double Bz = Rc * std::sin(phi);
            double Bx = Bp * px + Bm * mx;
            double By = Bp * py + Bm * my;
            W.r[4][i] = Bx; W.r[5][i] = By; W.r[6][i] = Bz;
            W.r[1][i] = -(Bx - B0x0); W.r[2][i] = -(By - B0y0); W.r[3][i] = -(Bz - B0z0);
            if (P.noise_amp > 0.0) W.r[0][i] += P.noise_amp * gdist(rng);
        }
    } else if (P.ic == "cp_test" && G.dim == 1) {
        // Exact circularly polarized parallel Alfven wave (kx_ob = 1, ky_ob = 0, psi0 = 0):
        // B = (1, A0 cos(k0 x), A0 sin(k0 x)), u = (0, -A0 cos(k0 x), -A0 sin(k0 x))
        int k0 = P.k_pkt;
        for (int i = 0; i < G.Nx; ++i) {
            double x = G.Lx * i / G.Nx;
            double dBy = P.A0 * std::cos(k0 * x);
            double dBz = P.A0 * std::sin(k0 * x);
            W.r[5][i] = dBy; W.r[6][i] = dBz;
            W.r[2][i] = -dBy; W.r[3][i] = -dBz;
            if (P.noise_amp > 0.0) {
                W.r[0][i] += P.noise_amp * gdist(rng);
            }
        }
    } else if (P.ic == "lin_wave_test" && G.dim == 1) {
        // Exact small-amplitude linear MHD eigenmode (1=fast, 2=alfven, 3=slow) along oblique p_hat
        double km = std::hypot(G.kx_ob, G.ky_ob);
        double px = G.kx_ob / km, py = G.ky_ob / km;
        double mx = -py, my = px;
        double cth = B0x0 * px + B0y0 * py;
        double sth = -(B0x0 * mx + B0y0 * my); // so B0_m = -sth
        double s2 = 0.5 * P.gamma_ad * P.beta0;
        double disc = std::sqrt(std::max(0.0, (1.0 + s2) * (1.0 + s2) - 4.0 * s2 * cth * cth));
        double cf = std::sqrt(0.5 * (1.0 + s2 + disc));
        double cs = std::sqrt(0.5 * std::max(0.0, 1.0 + s2 - disc));
        double eps = P.A0;
        for (int i = 0; i < G.Nx; ++i) {
            double xi = 2.0 * PI * i / G.Nx;
            double csx = std::cos(xi);
            if (P.wave_mode == 2) { // Alfven: v_ph = cth
                W.r[6][i] += eps * csx;
                W.r[3][i] -= eps * csx;
            } else {
                double lam = (P.wave_mode == 1) ? cf : cs;
                // Eigenvector of [rho1, up, um, bm] for eigenvalue +lam:
                // up = lam * rho1; bm = -sth*lam^2 / (lam^2 - cth^2) * rho1; um = -(cth/lam) * bm;
                double rho1 = eps * csx;
                double up = lam * rho1;
                double bm = -(sth * lam * lam / (lam * lam - cth * cth)) * rho1;
                double um = -(cth / lam) * bm;
                W.r[0][i] += rho1;
                W.r[7][i] += P.gamma_ad * p0 * rho1;
                W.r[1][i] += up * px + um * mx;
                W.r[2][i] += up * py + um * my;
                W.r[4][i] += bm * mx;
                W.r[5][i] += bm * my;
            }
        }
    } else if ((P.ic == "pkt_2d" || P.ic == "turb_seed_2d") && G.dim == 2) {
        // 2.5D localized oblique non-constant-|B| Alfvenic packet:
        // Out-of-plane linear Alfvenic perturbation dBz(x,y), duz = -dBz (exact div B = 0 in 2.5D!)
        // modulated by Gaussian envelope of widths (pkt_width_par along x, pkt_width_perp along y)
        // and carrier wavevector (kx_c, ky_c) with ky_c / kx_c = alpha0!
        // Normalized so rms(|dB|)/B0 inside the box (or peak-scaled) equals P.A0.
        double sig_x = P.pkt_width_par;
        double sig_y = P.pkt_width_perp;
        double kxc = P.k_pkt * (2.0 * PI / G.Lx);
        double kyc = P.alpha0 * kxc; // note: snapped to integer harmonic of 2pi/Ly for periodicity
        int my_c = std::max(1, (int)std::round(kyc * G.Ly / (2.0 * PI)));
        kyc = my_c * (2.0 * PI / G.Ly);

        double sum2 = 0.0;
        for (int i = 0; i < G.Nx; ++i) {
            double x = G.Lx * i / G.Nx - 0.5 * G.Lx;
            for (int j = 0; j < G.Ny; ++j) {
                double y = G.Ly * j / G.Ny - 0.5 * G.Ly;
                double env = std::exp(-0.5 * (x * x / (sig_x * sig_x) + y * y / (sig_y * sig_y)));
                double val = env * std::cos(kxc * x + kyc * y);
                size_t idx = (size_t)i * G.Ny + j;
                W.r[6][idx] = val;
                sum2 += val * val;
            }
        }
        // Normalize packet so its PEAK amplitude inside the packet (or rms over packet) is well-defined:
        // Use rms over the full domain = A0 if pkt_width_par > 50 (plane wave), else normalize so
        // packet-effective amplitude (peak / sqrt(2)) = A0, matching the 1D plane wave A0 = peak/sqrt(2)!
        double norm_fac = (sig_x > 50.0) ? (P.A0 / std::sqrt(sum2 / Ntot)) : (std::sqrt(2.0) * P.A0);
        for (size_t idx = 0; idx < Ntot; ++idx) {
            double dBz = W.r[6][idx] * norm_fac;
            W.r[6][idx] = dBz;
            W.r[3][idx] = -dBz; // pure outward Alfvenic seed
            if (P.noise_amp > 0.0) W.r[0][idx] += P.noise_amp * gdist(rng);
        }
        // Optional broadband background Alfvenic turbulence (div-free in-plane + out-of-plane, outward + small inward)
        if (P.bg_turb_amp > 0.0) {
            std::vector<double> ax(Ntot, 0.0), az(Ntot, 0.0), bz_bg(Ntot, 0.0);
            // Generate random spectral modes with 1 <= |m| <= 8
            std::vector<std::tuple<int,int,double,double,double>> modes;
            for (int mx = -6; mx <= 6; ++mx) {
                for (int my = -6; my <= 6; ++my) {
                    if (mx == 0 && my == 0) continue;
                    double km2 = mx * mx + my * my;
                    if (km2 > 36.0) continue;
                    double amp = std::pow(km2, -5.0 / 6.0);
                    double ph1 = 2.0 * PI * std::uniform_real_distribution<double>(0, 1)(rng);
                    double ph2 = 2.0 * PI * std::uniform_real_distribution<double>(0, 1)(rng);
                    modes.emplace_back(mx, my, amp, ph1, ph2);
                }
            }
            double b2sum = 0.0;
            std::vector<double> dbx_bg(Ntot, 0.0), dby_bg(Ntot, 0.0), dbz_bg(Ntot, 0.0);
            for (int i = 0; i < G.Nx; ++i) {
                double x = G.Lx * i / G.Nx;
                for (int j = 0; j < G.Ny; ++j) {
                    double y = G.Ly * j / G.Ny;
                    size_t idx = (size_t)i * G.Ny + j;
                    double bx = 0.0, by = 0.0, bz = 0.0;
                    for (auto& md : modes) {
                        int mx, my; double amp, ph1, ph2;
                        std::tie(mx, my, amp, ph1, ph2) = md;
                        double kxm = 2.0 * PI * mx / G.Lx, kym = 2.0 * PI * my / G.Ly;
                        double kmm = std::hypot(kxm, kym);
                        double c1 = std::cos(kxm * x + kym * y + ph1);
                        double c2 = std::cos(kxm * x + kym * y + ph2);
                        // In-plane div-free: (-kym, kxm)/kmm
                        bx += amp * (-kym / kmm) * c1;
                        by += amp * ( kxm / kmm) * c1;
                        bz += amp * c2;
                    }
                    dbx_bg[idx] = bx; dby_bg[idx] = by; dbz_bg[idx] = bz;
                    b2sum += bx * bx + by * by + bz * bz;
                }
            }
            double sc = P.bg_turb_amp / std::sqrt(b2sum / Ntot);
            for (size_t idx = 0; idx < Ntot; ++idx) {
                double bx = dbx_bg[idx] * sc, by = dby_bg[idx] * sc, bz = dbz_bg[idx] * sc;
                W.r[4][idx] += bx; W.r[5][idx] += by; W.r[6][idx] += bz;
                // Slightly imbalanced outward (90% outward + 10% inward -> realistic coronal turbulence)
                W.r[1][idx] -= 0.85 * bx; W.r[2][idx] -= 0.85 * by; W.r[3][idx] -= 0.85 * bz;
            }
        }
    } else if ((P.ic == "geom_3d_axisym" || P.ic == "geom_3d_ribbon" || P.ic == "geom_3d_iso"
                || P.ic == "geom_3d_ribbon_inplane" || P.ic == "geom_3d_iso_inplane") && G.dim == 3) {
        // Controlled 3D localized non-reversed (dBx=0), non-constant-|B| outward Alfvenic seeds
        // at identical initial peak amplitude max(|dB|/B0) = sqrt(2)*A0 and k_par0:
        //   - geom_3d_axisym         : cylindrical torsional ring (360-deg azimuthal B_phi)
        //   - geom_3d_ribbon         : out-of-plane planar sheet (dominant dBz orthogonal to Parker B0y)
        //   - geom_3d_ribbon_inplane : 90-deg rotated planar sheet (dominant dBy IN Parker-spiral plane)
        //   - geom_3d_iso            : out-of-plane isotropic dipole (dominant dBz)
        //   - geom_3d_iso_inplane    : 90-deg rotated isotropic dipole (dominant dBy IN Parker-spiral plane)
        double lperp = P.pkt_width_perp;
        double lpar  = P.alpha0 * lperp;
        bool inplane = (P.ic == "geom_3d_ribbon_inplane" || P.ic == "geom_3d_iso_inplane");
        bool is_ribbon = (P.ic == "geom_3d_ribbon" || P.ic == "geom_3d_ribbon_inplane");
        double ly_env = (is_ribbon && inplane) ? (P.ribbon_ar * lperp) : lperp;
        double lz_env = (is_ribbon && !inplane) ? (P.ribbon_ar * lperp) : lperp;

        double kxc3 = std::max(1, P.k_pkt) * (2.0 * PI / G.Lx);
        std::vector<double> Ax(Ntot, 0.0);
        for (int i = 0; i < G.Nx; ++i) {
            double x = G.Lx * i / G.Nx - 0.5 * G.Lx;
            double ex = (P.pkt_width_par > 50.0)
                ? std::cos(kxc3 * x)
                : ((x / lpar) * std::exp(-0.5 * (x * x) / (lpar * lpar)));
            for (int j = 0; j < G.Ny; ++j) {
                double y = G.Ly * j / G.Ny - 0.5 * G.Ly;
                for (int k = 0; k < G.Nz; ++k) {
                    double z = G.Lz * k / G.Nz - 0.5 * G.Lz;
                    size_t idx = ((size_t)i * G.Ny + j) * G.Nz + k;
                    double ep = std::exp(-0.5 * (y * y / (ly_env * ly_env) + z * z / (lz_env * lz_env)));
                    if (P.ic == "geom_3d_axisym") {
                        Ax[idx] = ex * ep;
                    } else if (inplane) {
                        // Rotated 90 deg around x: z/lperp factor so dBy = +d_z Ax dominates in Parker plane!
                        Ax[idx] = ex * ep * (z / lperp);
                    } else {
                        Ax[idx] = ex * ep * (y / lperp);
                    }
                }
            }
        }
        // Spectral derivatives: dBy = d_z Ax, dBz = -d_y Ax
        G.r2c(Ax.data(), W.work_c);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < G.Nspec; ++i) {
            double kxp, kyp, kzp;
            G.get_kprime(i, kxp, kyp, kzp);
            double ar = W.work_c[i][0], ai = W.work_c[i][1];
            double mask = G.dealias[i] ? 1.0 : 0.0;
            ar *= mask; ai *= mask;
            // dBy = i*kz*A
            W.grad_c[1][i][0] = -kzp * ai; W.grad_c[1][i][1] = kzp * ar;
            // dBz = -i*ky*A
            W.grad_c[2][i][0] = kyp * ai; W.grad_c[2][i][1] = -kyp * ar;
        }
        G.c2r(W.grad_c[1], W.tmp_r[1], W.work_c); // dBy
        G.c2r(W.grad_c[2], W.tmp_r[2], W.work_c); // dBz
        double peak = 0.0;
        for (size_t i = 0; i < Ntot; ++i) {
            peak = std::max(peak, std::hypot(W.tmp_r[1][i], W.tmp_r[2][i]));
        }
        double sc = (std::sqrt(2.0) * P.A0) / std::max(peak, 1e-30);
        for (size_t i = 0; i < Ntot; ++i) {
            double dBy = W.tmp_r[1][i] * sc;
            double dBz = W.tmp_r[2][i] * sc;
            W.r[5][i] += dBy;
            W.r[6][i] += dBz;
            W.r[2][i] -= dBy; // pure outward Alfvenic pulse
            W.r[3][i] -= dBz;
            if (P.noise_amp > 0.0) W.r[0][i] += P.noise_amp * gdist(rng);
        }
    }

    // Convert real-space (rho_t, p_t) to (ln(rho_t), s = ln(p_t/rho_t^gamma)) before spectral transform!
    for (size_t i = 0; i < Ntot; ++i) {
        double rt = std::max(W.r[0][i], 1e-8);
        double pt = std::max(W.r[7][i], 1e-10);
        W.r[0][i] = std::log(rt);
        W.r[7][i] = std::log(pt) - P.gamma_ad * W.r[0][i];
    }
    // Transform initial condition to spectral space and project div'(B_t) = 0
    for (int v = 0; v < 8; ++v) G.r2c(W.r[v], S.f[v]);
    project_and_dealias(G, S);
}

int main(int argc, char** argv) {
    Params P;
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto get_d = [&]() { return std::atof(argv[++i]); };
        auto get_i = [&]() { return std::atoi(argv[++i]); };
        auto get_s = [&]() { return std::string(argv[++i]); };
        if (arg == "--dim") P.dim = get_i();
        else if (arg == "--Nx") P.Nx = get_i();
        else if (arg == "--Ny") P.Ny = get_i();
        else if (arg == "--Nz") P.Nz = get_i();
        else if (arg == "--Lx") P.Lx = get_d();
        else if (arg == "--Ly") P.Ly = get_d();
        else if (arg == "--Lz") P.Lz = get_d();
        else if (arg == "--kx_ob") P.kx_ob = get_d();
        else if (arg == "--ky_ob") P.ky_ob = get_d();
        else if (arg == "--gamma") P.gamma_ad = get_d();
        else if (arg == "--beta0") P.beta0 = get_d();
        else if (arg == "--psi0") P.psi0_deg = get_d();
        else if (arg == "--a_dot") P.a_dot = get_d();
        else if (arg == "--a_end") P.a_end = get_d();
        else if (arg == "--t_end") P.t_end = get_d();
        else if (arg == "--ic") P.ic = get_s();
        else if (arg == "--A0") P.A0 = get_d();
        else if (arg == "--alpha0") { P.alpha0 = get_d(); P.ky_ob = P.alpha0 * P.kx_ob; }
        else if (arg == "--ribbon_ar") P.ribbon_ar = get_d();
        else if (arg == "--noise") P.noise_amp = get_d();
        else if (arg == "--bg_turb") P.bg_turb_amp = get_d();
        else if (arg == "--seed") P.seed = get_i();
        else if (arg == "--wave_mode") P.wave_mode = get_i();
        else if (arg == "--k_pkt") P.k_pkt = get_i();
        else if (arg == "--wpar") P.pkt_width_par = get_d();
        else if (arg == "--wperp") P.pkt_width_perp = get_d();
        else if (arg == "--const_beta") P.const_beta = get_i();
        else if (arg == "--nu2") P.nu2 = get_d();
        else if (arg == "--nu4") P.nu4 = get_d();
        else if (arg == "--cfl") P.cfl = get_d();
        else if (arg == "--dt_max") P.dt_max = get_d();
        else if (arg == "--max_steps") P.max_steps = get_i();
        else if (arg == "--diag_every") P.diag_every = get_i();
        else if (arg == "--threads") P.nthreads = get_i();
        else if (arg == "--out_ts") P.out_ts = get_s();
        else if (arg == "--out_snap") P.out_snap = get_s();
        else if (arg == "--verbose") P.verbose = get_i();
    }

    omp_set_num_threads(P.nthreads);
    fftw_init_threads();
    fftw_plan_with_nthreads(P.nthreads);

    EBMGrid G;
    G.init(P);

    SpecState S, S1, S2, RHS;
    S.alloc(G.Nspec); S1.alloc(G.Nspec); S2.alloc(G.Nspec); RHS.alloc(G.Nspec);
    WorkBufs W;
    W.alloc(G.Ntot, G.Nspec);

    init_state(G, P, S, W);

    std::ofstream ts_file;
    if (!P.out_ts.empty()) {
        ts_file.open(P.out_ts);
        ts_file << "t,a,A_rms,dBpar_min,theta_max_deg,theta_rms_deg,f_sb90,f_sb60,CB,dBmag_rms,drho_rms,sigma_c,sigma_r,zp_rms,zm_rms,beta_bg,E_tot,divB_err,min_rho_ratio\n";
    }

    double t = 0.0, a = 1.0;
    double dx_eff_base = (G.dim == 1)
        ? (G.Lx / G.Nx) / std::hypot(G.kx_ob, G.ky_ob)
        : std::min(G.Lx / G.Nx, G.Ly / G.Ny);
    if (G.dim == 3) dx_eff_base = std::min(dx_eff_base, G.Lz / G.Nz);

    // Peak trackers across run
    double peak_theta = 0.0, a_at_peak_theta = 1.0, CB_at_peak_theta = 0.0;
    double peak_fsb90 = 0.0, a_onset90 = -1.0, a_exit90 = -1.0;
    double sigma_c_at_peak = 0.0, A_rms_at_peak = 0.0;
    double min_CB_after_relax = 1e30;
    double CB_at_a2 = -1.0, sigma_c_at_a2 = -1.0;

    auto record_diag = [&](const Diag& D) {
        if (ts_file.is_open()) {
            ts_file << std::setprecision(8)
                    << D.t << "," << D.a << "," << D.A_rms << "," << D.dBpar_min << ","
                    << D.theta_max_deg << "," << D.theta_rms_deg << "," << D.f_sb90 << "," << D.f_sb60 << ","
                    << D.CB << "," << D.dBmag_rms << "," << D.drho_rms << "," << D.sigma_c << "," << D.sigma_r << ","
                    << D.zp_rms << "," << D.zm_rms << "," << D.beta_bg << "," << D.E_tot << ","
                    << D.divB_err << "," << D.min_rho_ratio << "\n";
        }
        if (D.theta_max_deg > peak_theta) {
            peak_theta = D.theta_max_deg;
            a_at_peak_theta = D.a;
            CB_at_peak_theta = D.CB;
            sigma_c_at_peak = D.sigma_c;
            A_rms_at_peak = D.A_rms;
        }
        if (D.f_sb90 > peak_fsb90) peak_fsb90 = D.f_sb90;
        if (D.theta_max_deg >= 90.0) {
            if (a_onset90 < 0.0) a_onset90 = D.a;
            a_exit90 = D.a;
        }
        if (D.a >= 1.5 && D.CB < min_CB_after_relax) min_CB_after_relax = D.CB;
        if (CB_at_a2 < 0.0 && D.a >= 2.0) { CB_at_a2 = D.CB; sigma_c_at_a2 = D.sigma_c; }
        if (P.verbose) {
            std::printf("t=%7.3f a=%6.3f A=%.3f thMax=%6.2f f90=%.3f CB=%.3f drho=%.3f sc=%+.3f sr=%+.3f beta=%.2f minR=%.3f divB=%.1e\n",
                        D.t, D.a, D.A_rms, D.theta_max_deg, D.f_sb90, D.CB, D.drho_rms, D.sigma_c, D.sigma_r, D.beta_bg, D.min_rho_ratio, D.divB_err);
        }
    };

    Diag D0 = compute_diag(G, P, S, t, a, W);
    record_diag(D0);

    bool failed = false;
    int step = 0;
    double target_t = (P.a_dot > 0.0) ? ((P.a_end - 1.0) / P.a_dot) : P.t_end;

    double last_max_sp = 2.0;
    for (step = 1; step <= P.max_steps; ++step) {
        if (t >= target_t - 1e-12) break;

        double max_sp = last_max_sp, min_rt = 1.0, min_pt = 1.0;
        // Compute adaptive CFL timestep using last_max_sp (exact on step 1 via initial RHS if nu=0, or updated below)
        double dx_eff = dx_eff_base;
        if (G.dim == 1) {
            dx_eff = (G.Lx / G.Nx) / std::hypot(G.kx_ob, G.ky_ob / a);
        }
        if (step == 1) {
            compute_rhs(G, P, S, a, W, RHS, max_sp, min_rt, min_pt);
            if (!std::isfinite(max_sp) || min_rt <= 1e-5 || min_pt <= 1e-7) { failed = true; break; }
            last_max_sp = max_sp;
        }
        double dt = std::min(P.dt_max, P.cfl * dx_eff / std::max(last_max_sp, 1e-6));
        if (t + dt > target_t) dt = target_t - t;

        // Strang-split exact exponential dissipation + pure SSPRK3 ideal step (3 RHS evals/step):
        apply_dissipation(G, P, S, a, 0.5 * dt, last_max_sp);
        if (step > 1 || P.nu2 > 0.0 || P.nu4 > 0.0) {
            compute_rhs(G, P, S, a, W, RHS, max_sp, min_rt, min_pt);
            if (!std::isfinite(max_sp) || min_rt <= 1e-5 || min_pt <= 1e-7) { failed = true; break; }
            // Safety check if speed jumped
            double dt_safe = std::min(P.dt_max, P.cfl * dx_eff / std::max(max_sp, 1e-6));
            if (dt_safe < 0.7 * dt) dt = std::min(dt_safe, target_t - t);
        }

        // Stage 1: S1 = S + dt * RHS(S, a)
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < G.Nspec; ++i) {
            for (int v = 0; v < 8; ++v) {
                S1.f[v][i][0] = S.f[v][i][0] + dt * RHS.f[v][i][0];
                S1.f[v][i][1] = S.f[v][i][1] + dt * RHS.f[v][i][1];
            }
        }
        double a1 = 1.0 + P.a_dot * (t + dt);
        project_and_dealias(G, S1);

        // Stage 2: S2 = 3/4 S + 1/4 (S1 + dt * RHS(S1, a1))
        double sp1, rt1, pt1;
        compute_rhs(G, P, S1, a1, W, RHS, sp1, rt1, pt1);
        if (!std::isfinite(sp1) || rt1 <= 1e-5 || pt1 <= 1e-7) { failed = true; break; }
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < G.Nspec; ++i) {
            for (int v = 0; v < 8; ++v) {
                S2.f[v][i][0] = 0.75 * S.f[v][i][0] + 0.25 * (S1.f[v][i][0] + dt * RHS.f[v][i][0]);
                S2.f[v][i][1] = 0.75 * S.f[v][i][1] + 0.25 * (S1.f[v][i][1] + dt * RHS.f[v][i][1]);
            }
        }
        double a2 = 1.0 + P.a_dot * (t + 0.5 * dt);
        project_and_dealias(G, S2);

        // Stage 3: S_new = 1/3 S + 2/3 (S2 + dt * RHS(S2, a2))
        double sp2, rt2, pt2;
        compute_rhs(G, P, S2, a2, W, RHS, sp2, rt2, pt2);
        if (!std::isfinite(sp2) || rt2 <= 1e-5 || pt2 <= 1e-7) { failed = true; break; }
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < G.Nspec; ++i) {
            for (int v = 0; v < 8; ++v) {
                S.f[v][i][0] = (1.0 / 3.0) * S.f[v][i][0] + (2.0 / 3.0) * (S2.f[v][i][0] + dt * RHS.f[v][i][0]);
                S.f[v][i][1] = (1.0 / 3.0) * S.f[v][i][1] + (2.0 / 3.0) * (S2.f[v][i][1] + dt * RHS.f[v][i][1]);
            }
        }
        t += dt;
        a = 1.0 + P.a_dot * t;
        last_max_sp = std::max({max_sp, sp1, sp2});
        // Second half-step dissipation
        apply_dissipation(G, P, S, a, 0.5 * dt, last_max_sp);
        project_and_dealias(G, S);

        if (step % P.diag_every == 0 || t >= target_t - 1e-12) {
            Diag D = compute_diag(G, P, S, t, a, W);
            record_diag(D);
        }
    }

    Diag Df = compute_diag(G, P, S, t, a, W);
    // Print single parseable JSON summary line to stdout
    std::printf("SUMMARY: {\"ok\":%s,\"steps\":%d,\"t_end\":%.6f,\"a_end\":%.6f,"
                "\"A0\":%.8g,\"alpha0\":%.5f,\"beta0\":%.5f,\"a_dot\":%.6f,\"psi0\":%.3f,"
                "\"init_theta\":%.4f,\"init_A_rms\":%.8g,"
                "\"peak_theta\":%.4f,\"a_peak\":%.4f,\"A_rms_peak\":%.8g,\"CB_peak\":%.5f,\"sc_peak\":%.5f,"
                "\"peak_fsb90\":%.5f,\"a_onset90\":%.4f,\"a_exit90\":%.4f,"
                "\"min_CB\":%.5f,\"CB_a2\":%.5f,\"sc_a2\":%.5f,"
                "\"final_A_rms\":%.8g,\"final_CB\":%.5f,\"final_sc\":%.6f,\"final_sr\":%.6f,"
                "\"final_Etot\":%.10f,\"init_Etot\":%.10f,\"divB_err\":%.3e,\"min_rho\":%.5f}\n",
                failed ? "false" : "true", step, t, a,
                P.A0, P.alpha0, P.beta0, P.a_dot, P.psi0_deg,
                D0.theta_max_deg, D0.A_rms,
                peak_theta, a_at_peak_theta, A_rms_at_peak, CB_at_peak_theta, sigma_c_at_peak,
                peak_fsb90, a_onset90, a_exit90,
                (min_CB_after_relax > 1e20 ? Df.CB : min_CB_after_relax), CB_at_a2, sigma_c_at_a2,
                Df.A_rms, Df.CB, Df.sigma_c, Df.sigma_r,
                Df.E_tot, D0.E_tot, Df.divB_err, Df.min_rho_ratio);

    if (!P.out_snap.empty() && G.dim == 1) {
        for (int v = 0; v < 8; ++v) G.c2r(S.f[v], W.r[v], W.work_c);
        std::ofstream sf(P.out_snap);
        sf << std::setprecision(15);
        sf << "xi,rho,ux,uy,uz,Bx,By,Bz,Bmag,p\n";
        double inv_a = 1.0 / a, inv_a2 = inv_a * inv_a;
        double inv_ap = 1.0 / (P.const_beta ? (a * a * a * a) : std::pow(a, 2.0 * P.gamma_ad));
        for (int i = 0; i < G.Nx; ++i) {
            double xi = G.Lx * i / G.Nx;
            double rt = std::exp(W.r[0][i]);
            double pt = std::exp(P.gamma_ad * W.r[0][i] + W.r[7][i]);
            double Bx = W.r[4][i] * inv_a2, By = W.r[5][i] * inv_a, Bz = W.r[6][i] * inv_a;
            double Bm = std::sqrt(Bx * Bx + By * By + Bz * Bz);
            sf << xi << "," << rt * inv_a2 << "," << W.r[1][i] << "," << W.r[2][i] << "," << W.r[3][i]
               << "," << Bx << "," << By << "," << Bz << "," << Bm << "," << pt * inv_ap << "\n";
        }
    }

    S.free_all(); S1.free_all(); S2.free_all(); RHS.free_all();
    W.free_all();
    fftw_cleanup_threads();
    return failed ? 1 : 0;
}
