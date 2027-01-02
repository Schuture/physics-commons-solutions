/*
 * flrmhd_solver.c
 * 3D Pseudospectral FLR-MHD / RMHD Solver with Exact Integrating-Factor RK4
 * and Comprehensive Global-k_z & Field-Line-Following Local-k_parallel Flux Diagnostics.
 *
 * Equations (Meyrand, Squire, Schekochihin & Dorland 2021, JPP / arXiv:2009.02828):
 *   dn/dt + {phi, n} = dz(j) + {psi, j} + D n + f_n
 *   dpsi/dt + {phi, psi} = dz(phi) - rho_s^2 (dz(n) + {psi, n}) + D psi + f_psi
 *   n_k = -G(k_perp) phi_k,  G(k_perp) = 2 (1 - Gamma_0(alpha)) / rho_i^2,
 *   alpha = 0.5 * k_perp^2 * rho_i^2,  Gamma_0(alpha) = I_0(alpha) exp(-alpha),
 *   j = nabla_perp^2 psi,  rho_s^2 = (Z / (2 tau)) rho_i^2.
 *   Setting rho_i = 0 recovers exact RMHD (G = k_perp^2, rho_s = 0).
 *
 * Compile:
 *   gcc -O3 -march=native -fopenmp flrmhd_solver.c \
 *       /usr/lib/x86_64-linux-gnu/libfftw3_omp.so.3 \
 *       /usr/lib/x86_64-linux-gnu/libfftw3.so.3 -lm -o flrmhd_solver
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <omp.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Minimal FFTW3 prototypes (no fftw3.h needed) */
typedef double fftw_complex[2];
typedef struct fftw_plan_s *fftw_plan;
#define FFTW_ESTIMATE (1U << 6)
#define FFTW_MEASURE  (0U)
extern int fftw_init_threads(void);
extern void fftw_plan_with_nthreads(int nthreads);
extern void fftw_cleanup_threads(void);
extern void *fftw_malloc(size_t n);
extern void fftw_free(void *p);
extern fftw_plan fftw_plan_dft_r2c_3d(int n0, int n1, int n2, double *in, fftw_complex *out, unsigned flags);
extern fftw_plan fftw_plan_dft_c2r_3d(int n0, int n1, int n2, fftw_complex *in, double *out, unsigned flags);
extern fftw_plan fftw_plan_dft_r2c_1d(int n, double *in, fftw_complex *out, unsigned flags);
extern void fftw_execute_dft_r2c(const fftw_plan p, double *in, fftw_complex *out);
extern void fftw_execute_dft_c2r(const fftw_plan p, fftw_complex *in, double *out);
extern void fftw_destroy_plan(fftw_plan p);

typedef double complex cplx;

/* High-precision exponentially scaled Bessel I_0(x) * exp(-x) (~1e-15 accuracy) */
static double bessel_i0e(double x) {
    if (x < 0.0) x = -x;
    if (x < 15.0) {
        double sum = 1.0, term = 1.0;
        double x2_4 = 0.25 * x * x;
        for (int k = 1; k <= 60; k++) {
            term *= x2_4 / ((double)k * (double)k);
            sum += term;
            if (term < 1e-16 * sum) break;
        }
        return sum * exp(-x);
    } else {
        /* Asymptotic expansion: (1/sqrt(2 pi x)) sum_{k=0}^12 ((2k-1)!!)^2 / (k! (8x)^k) */
        double inv8x = 1.0 / (8.0 * x);
        double sum = 1.0, term = 1.0;
        for (int k = 1; k <= 14; k++) {
            double num = (2.0 * k - 1.0);
            term *= (num * num) * inv8x / (double)k;
            sum += term;
        }
        return sum / sqrt(2.0 * M_PI * x);
    }
}

/* Compute G(k_perp) = 2*(1 - Gamma_0(alpha))/rho_i^2 smoothly for rho_i >= 0 */
static double compute_G(double kp2, double rho_i) {
    if (rho_i <= 0.0 || kp2 == 0.0) return kp2;
    double alpha = 0.5 * kp2 * rho_i * rho_i;
    if (alpha < 1e-3) {
        /* 1 - I0(a)e^{-a} = a - 3/4 a^2 + 5/12 a^3 - 35/192 a^4 + 21/320 a^5 */
        double poly = 1.0 - 0.75 * alpha + (5.0 / 12.0) * alpha * alpha
                      - (35.0 / 192.0) * alpha * alpha * alpha
                      + (21.0 / 320.0) * alpha * alpha * alpha * alpha;
        return kp2 * poly;
    }
    return 2.0 * (1.0 - bessel_i0e(alpha)) / (rho_i * rho_i);
}

typedef struct {
    int Nx, Ny, Nz, Nzc;
    size_t Nreal, Ncplx;
    double rho_i, tau, rho_s2;
    double nu_perp, nu_z;
    int hyper_p, hyper_z; /* dissipation order: k^{2*hyper_p}, k_z^{2*hyper_z}; 3 => k^6 */
    double eps_in, sigma_eps, E0_init;
    double dt;
    int nsteps, diag_every, fl_every, n_fl, fl_M, fl_ord, fl_mode, fl_up, fl_budget, fl_all;
    double k_cut_low; /* k_perp threshold for low-k_perp vs high-k_perp parallel flux */
    int force_mode;   /* 1 = large-scale imbalanced forcing, 2 = localized high-kz instability injection, 0 = decaying */
    int init_mode;    /* 0 = random turbulence, 1 = linear wave test, 2 = 1D Alfven null test, 3 = tilted-field test */
    int k_inst;       /* center kz for force_mode=2 */
    unsigned int seed;
    char out_prefix[256];
    char load_path[256];
    char save_path[256];
} Params;

typedef struct {
    Params P;
    double *kx_arr, *ky_arr, *kz_arr;
    double *kp2_arr, *G_arr, *vph_arr, *invL_arr, *sqrtL_arr, *diss_arr;
    unsigned char *mask;
    fftw_plan plan_r2c, plan_c2r;
    /* Work buffers */
    cplx *Tp, *Tm;       /* generalized Elsasser potentials Theta^+, Theta^- */
    cplx *Tp_tmp, *Tm_tmp, *k1p, *k1m, *k2p, *k2m, *k3p, *k3m, *k4p, *k4m;
    cplx *c_buf1, *c_buf2, *c_buf3, *c_buf4;
    double *r_ux, *r_uy, *r_bx, *r_by, *r_dx, *r_dy, *r_tmp1, *r_tmp2;
    /* Precomputed integrating factors */
    cplx *Ep_half, *Em_half, *Ep_full, *Em_full;
} Solver;

static double urand(unsigned int *state) {
    *state = (*state) * 1664525U + 1013904223U;
    return ((double)(*state) + 0.5) / 4294967296.0;
}

static void init_solver(Solver *S, Params P) {
    S->P = P;
    int Nx = P.Nx, Ny = P.Ny, Nz = P.Nz, Nzc = Nz / 2 + 1;
    S->P.Nzc = Nzc;
    S->P.Nreal = (size_t)Nx * Ny * Nz;
    S->P.Ncplx = (size_t)Nx * Ny * Nzc;
    S->P.rho_s2 = (P.rho_i > 0.0) ? (P.rho_i * P.rho_i / (2.0 * P.tau)) : 0.0;

    S->kx_arr = malloc(Nx * sizeof(double));
    S->ky_arr = malloc(Ny * sizeof(double));
    S->kz_arr = malloc(Nzc * sizeof(double));
    for (int i = 0; i < Nx; i++) S->kx_arr[i] = (i <= Nx / 2) ? (double)i : (double)(i - Nx);
    for (int j = 0; j < Ny; j++) S->ky_arr[j] = (j <= Ny / 2) ? (double)j : (double)(j - Ny);
    for (int k = 0; k < Nzc; k++) S->kz_arr[k] = (double)k;

    size_t Nc = S->P.Ncplx;
    S->kp2_arr   = malloc(Nc * sizeof(double));
    S->G_arr     = malloc(Nc * sizeof(double));
    S->vph_arr   = malloc(Nc * sizeof(double));
    S->invL_arr  = malloc(Nc * sizeof(double));
    S->sqrtL_arr = malloc(Nc * sizeof(double));
    S->diss_arr  = malloc(Nc * sizeof(double));
    S->mask      = malloc(Nc * sizeof(unsigned char));

    double kp_max = (double)Nx / 3.0;
    double kz_max = (double)Nz / 3.0;

    for (int i = 0; i < Nx; i++) {
        double kx = S->kx_arr[i];
        for (int j = 0; j < Ny; j++) {
            double ky = S->ky_arr[j];
            double kp2 = kx * kx + ky * ky;
            double kp = sqrt(kp2);
            double G = compute_G(kp2, P.rho_i);
            double L = (kp2 > 0.0) ? (1.0 / G + S->P.rho_s2) : 0.0;
            double vph = (kp2 > 0.0) ? sqrt(kp2 * L) : 1.0;
            double dp = P.nu_perp * pow(kp2, P.hyper_p);
            for (int k = 0; k < Nzc; k++) {
                size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                double kz = S->kz_arr[k];
                double dz = P.nu_z * pow(kz * kz, P.hyper_z);
                S->kp2_arr[idx]   = kp2;
                S->G_arr[idx]     = G;
                S->vph_arr[idx]   = vph;
                S->invL_arr[idx]  = (kp2 > 0.0) ? (1.0 / L) : 0.0;
                S->sqrtL_arr[idx] = sqrt(L);
                S->diss_arr[idx]  = dp + dz;
                /* 2/3 cylindrical dealiasing */
                S->mask[idx] = (kp > 0.0 && kp < kp_max && kz < kz_max) ? 1 : 0;
            }
        }
    }

    S->Tp = fftw_malloc(Nc * sizeof(cplx));
    S->Tm = fftw_malloc(Nc * sizeof(cplx));
    S->Tp_tmp = fftw_malloc(Nc * sizeof(cplx));
    S->Tm_tmp = fftw_malloc(Nc * sizeof(cplx));
    S->k1p = fftw_malloc(Nc * sizeof(cplx));
    S->k1m = fftw_malloc(Nc * sizeof(cplx));
    S->k2p = fftw_malloc(Nc * sizeof(cplx));
    S->k2m = fftw_malloc(Nc * sizeof(cplx));
    S->k3p = fftw_malloc(Nc * sizeof(cplx));
    S->k3m = fftw_malloc(Nc * sizeof(cplx));
    S->k4p = fftw_malloc(Nc * sizeof(cplx));
    S->k4m = fftw_malloc(Nc * sizeof(cplx));
    S->c_buf1 = fftw_malloc(Nc * sizeof(cplx));
    S->c_buf2 = fftw_malloc(Nc * sizeof(cplx));
    S->c_buf3 = fftw_malloc(Nc * sizeof(cplx));
    S->c_buf4 = fftw_malloc(Nc * sizeof(cplx));

    size_t Nr = S->P.Nreal;
    S->r_ux   = fftw_malloc(Nr * sizeof(double));
    S->r_uy   = fftw_malloc(Nr * sizeof(double));
    S->r_bx   = fftw_malloc(Nr * sizeof(double));
    S->r_by   = fftw_malloc(Nr * sizeof(double));
    S->r_dx   = fftw_malloc(Nr * sizeof(double));
    S->r_dy   = fftw_malloc(Nr * sizeof(double));
    S->r_tmp1 = fftw_malloc(Nr * sizeof(double));
    S->r_tmp2 = fftw_malloc(Nr * sizeof(double));

    S->Ep_half = malloc(Nc * sizeof(cplx));
    S->Em_half = malloc(Nc * sizeof(cplx));
    S->Ep_full = malloc(Nc * sizeof(cplx));
    S->Em_full = malloc(Nc * sizeof(cplx));

    S->plan_r2c = fftw_plan_dft_r2c_3d(Nx, Ny, Nz, S->r_tmp1, (fftw_complex *)S->c_buf1, FFTW_ESTIMATE);
    S->plan_c2r = fftw_plan_dft_c2r_3d(Nx, Ny, Nz, (fftw_complex *)S->c_buf1, S->r_tmp1, FFTW_ESTIMATE);

    memset(S->Tp, 0, Nc * sizeof(cplx));
    memset(S->Tm, 0, Nc * sizeof(cplx));
}

static void update_integrating_factors(Solver *S, double dt) {
    size_t Nc = S->P.Ncplx;
    int Ny = S->P.Ny, Nzc = S->P.Nzc;
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        int k = (int)(idx % Nzc);
        double kz = S->kz_arr[k];
        double w = kz * S->vph_arr[idx];
        double d = S->diss_arr[idx];
        double e_half = exp(-0.5 * d * dt);
        double e_full = e_half * e_half;
        double ch = cos(0.5 * w * dt), sh = sin(0.5 * w * dt);
        double cf = cos(w * dt),       sf = sin(w * dt);
        S->Ep_half[idx] = e_half * (ch + I * sh);
        S->Em_half[idx] = e_half * (ch - I * sh);
        S->Ep_full[idx] = e_full * (cf + I * sf);
        S->Em_full[idx] = e_full * (cf - I * sf);
    }
}

/* Enforce conjugate symmetry on kz=0 and kz=Nz/2 planes and mask */
static void enforce_reality(Solver *S, cplx *a) {
    int Nx = S->P.Nx, Ny = S->P.Ny, Nz = S->P.Nz, Nzc = S->P.Nzc;
    size_t Nc = S->P.Ncplx;
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) a[idx] = 0.0;
    }
    /* kz = 0 plane: a(-kx, -ky, 0) = conj(a(kx, ky, 0)) */
    for (int i = 0; i < Nx; i++) {
        int ni = (Nx - i) % Nx;
        for (int j = 0; j < Ny; j++) {
            int nj = (Ny - j) % Ny;
            if (i < ni || (i == ni && j < nj)) {
                size_t id1 = ((size_t)i * Ny + j) * Nzc;
                size_t id2 = ((size_t)ni * Ny + nj) * Nzc;
                cplx avg = 0.5 * (a[id1] + conj(a[id2]));
                a[id1] = avg;
                a[id2] = conj(avg);
            } else if (i == ni && j == nj) {
                size_t id1 = ((size_t)i * Ny + j) * Nzc;
                a[id1] = creal(a[id1]);
            }
        }
    }
    (void)Nz;
}

static void c2r_norm(Solver *S, const cplx *in, double *out) {
    size_t Nc = S->P.Ncplx;
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) S->c_buf1[idx] = S->mask[idx] ? in[idx] : 0.0;
    fftw_execute_dft_c2r(S->plan_c2r, (fftw_complex *)S->c_buf1, out);
}

static void r2c_norm(Solver *S, double *in, cplx *out) {
    fftw_execute_dft_r2c(S->plan_r2c, in, (fftw_complex *)out);
    double invN = 1.0 / (double)S->P.Nreal;
    size_t Nc = S->P.Ncplx;
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        out[idx] = S->mask[idx] ? (out[idx] * invN) : 0.0;
    }
}

/*
 * Compute exact dealiased nonlinear RHS (and optional forcing) for (Tp, Tm).
 * adv_qmax > 0: filter advecting fields (phi, psi) to k_perp <= adv_qmax (for sweeping decomposition).
 * adv_filter_mode: 0 = full, 1 = both phi&psi <= qmax, 2 = only psi <= qmax (pure B-line wandering), 3 = only phi <= qmax (pure u sweeping).
 */
static void compute_rhs(Solver *S, const cplx *Tp, const cplx *Tm,
                        cplx *Np, cplx *Nm, int add_forcing,
                        double adv_qmax, int adv_filter_mode,
                        double *out_umax, double *out_bmax) {
    int Nx = S->P.Nx, Ny = S->P.Ny, Nzc = S->P.Nzc;
    size_t Nc = S->P.Ncplx, Nr = S->P.Nreal;
    double rho_s2 = S->P.rho_s2;

    /* 1. Compute u_x = -dy phi, u_y = dx phi and b_x = -dy psi, b_y = dx psi in real space.
     * Note: n_k = (kp^2 / (2 vph)) (Tp + Tm), phi_k = -n_k / G, psi_k = 0.5 (Tm - Tp). */
    double qmax2 = adv_qmax * adv_qmax;

    /* u_x */
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) { S->c_buf1[idx] = 0.0; continue; }
        double kp2 = S->kp2_arr[idx];
        int keep = 1;
        if (adv_filter_mode == 1 || adv_filter_mode == 3) keep = (kp2 <= qmax2);
        else if (adv_filter_mode == 2) keep = 0;
        if (!keep) { S->c_buf1[idx] = 0.0; continue; }
        int j = (int)((idx / Nzc) % Ny);
        double ky = S->ky_arr[j];
        cplx nk = (kp2 / (2.0 * S->vph_arr[idx])) * (Tp[idx] + Tm[idx]);
        cplx phik = -nk / S->G_arr[idx];
        S->c_buf1[idx] = -I * ky * phik;
    }
    fftw_execute_dft_c2r(S->plan_c2r, (fftw_complex *)S->c_buf1, S->r_ux);

    /* u_y */
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) { S->c_buf1[idx] = 0.0; continue; }
        double kp2 = S->kp2_arr[idx];
        int keep = 1;
        if (adv_filter_mode == 1 || adv_filter_mode == 3) keep = (kp2 <= qmax2);
        else if (adv_filter_mode == 2) keep = 0;
        if (!keep) { S->c_buf1[idx] = 0.0; continue; }
        int i = (int)(idx / ((size_t)Ny * Nzc));
        double kx = S->kx_arr[i];
        cplx nk = (kp2 / (2.0 * S->vph_arr[idx])) * (Tp[idx] + Tm[idx]);
        cplx phik = -nk / S->G_arr[idx];
        S->c_buf1[idx] = I * kx * phik;
    }
    fftw_execute_dft_c2r(S->plan_c2r, (fftw_complex *)S->c_buf1, S->r_uy);

    /* b_x */
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) { S->c_buf1[idx] = 0.0; continue; }
        double kp2 = S->kp2_arr[idx];
        int keep = 1;
        if (adv_filter_mode == 1 || adv_filter_mode == 2) keep = (kp2 <= qmax2);
        else if (adv_filter_mode == 3) keep = 0;
        if (!keep) { S->c_buf1[idx] = 0.0; continue; }
        int j = (int)((idx / Nzc) % Ny);
        double ky = S->ky_arr[j];
        cplx psik = 0.5 * (Tm[idx] - Tp[idx]);
        S->c_buf1[idx] = -I * ky * psik;
    }
    fftw_execute_dft_c2r(S->plan_c2r, (fftw_complex *)S->c_buf1, S->r_bx);

    /* b_y */
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) { S->c_buf1[idx] = 0.0; continue; }
        double kp2 = S->kp2_arr[idx];
        int keep = 1;
        if (adv_filter_mode == 1 || adv_filter_mode == 2) keep = (kp2 <= qmax2);
        else if (adv_filter_mode == 3) keep = 0;
        if (!keep) { S->c_buf1[idx] = 0.0; continue; }
        int i = (int)(idx / ((size_t)Ny * Nzc));
        double kx = S->kx_arr[i];
        cplx psik = 0.5 * (Tm[idx] - Tp[idx]);
        S->c_buf1[idx] = I * kx * psik;
    }
    fftw_execute_dft_c2r(S->plan_c2r, (fftw_complex *)S->c_buf1, S->r_by);

    if (out_umax && out_bmax) {
        double um = 0.0, bm = 0.0;
        #pragma omp parallel for reduction(max:um,bm) schedule(static)
        for (size_t m = 0; m < Nr; m++) {
            double u = fabs(S->r_ux[m]) + fabs(S->r_uy[m]);
            double b = fabs(S->r_bx[m]) + fabs(S->r_by[m]);
            if (u > um) um = u;
            if (b > bm) bm = b;
        }
        *out_umax = um;
        *out_bmax = bm;
    }

    /* 2. Compute {phi, n} = u . grad n and {psi, n} = b . grad n */
    /* dx n */
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) { S->c_buf1[idx] = 0.0; continue; }
        int i = (int)(idx / ((size_t)Ny * Nzc));
        double kx = S->kx_arr[i];
        cplx nk = (S->kp2_arr[idx] / (2.0 * S->vph_arr[idx])) * (Tp[idx] + Tm[idx]);
        S->c_buf1[idx] = I * kx * nk;
    }
    fftw_execute_dft_c2r(S->plan_c2r, (fftw_complex *)S->c_buf1, S->r_dx);

    /* dy n */
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) { S->c_buf1[idx] = 0.0; continue; }
        int j = (int)((idx / Nzc) % Ny);
        double ky = S->ky_arr[j];
        cplx nk = (S->kp2_arr[idx] / (2.0 * S->vph_arr[idx])) * (Tp[idx] + Tm[idx]);
        S->c_buf1[idx] = I * ky * nk;
    }
    fftw_execute_dft_c2r(S->plan_c2r, (fftw_complex *)S->c_buf1, S->r_dy);

    /* r_tmp1 = -u.grad n (for N_n), r_tmp2 = -rho_s^2 b.grad n (for N_psi) */
    #pragma omp parallel for schedule(static)
    for (size_t m = 0; m < Nr; m++) {
        S->r_tmp1[m] = -(S->r_ux[m] * S->r_dx[m] + S->r_uy[m] * S->r_dy[m]);
        S->r_tmp2[m] = -rho_s2 * (S->r_bx[m] * S->r_dx[m] + S->r_by[m] * S->r_dy[m]);
    }

    /* 3. Compute {psi, j} = b . grad j where j_k = -kp^2 psi_k */
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) { S->c_buf1[idx] = 0.0; continue; }
        int i = (int)(idx / ((size_t)Ny * Nzc));
        double kx = S->kx_arr[i];
        cplx jk = -S->kp2_arr[idx] * 0.5 * (Tm[idx] - Tp[idx]);
        S->c_buf1[idx] = I * kx * jk;
    }
    fftw_execute_dft_c2r(S->plan_c2r, (fftw_complex *)S->c_buf1, S->r_dx);

    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) { S->c_buf1[idx] = 0.0; continue; }
        int j = (int)((idx / Nzc) % Ny);
        double ky = S->ky_arr[j];
        cplx jk = -S->kp2_arr[idx] * 0.5 * (Tm[idx] - Tp[idx]);
        S->c_buf1[idx] = I * ky * jk;
    }
    fftw_execute_dft_c2r(S->plan_c2r, (fftw_complex *)S->c_buf1, S->r_dy);

    /* Add +b.grad j to N_n in r_tmp1 */
    #pragma omp parallel for schedule(static)
    for (size_t m = 0; m < Nr; m++) {
        S->r_tmp1[m] += (S->r_bx[m] * S->r_dx[m] + S->r_by[m] * S->r_dy[m]);
    }
    /* Transform N_n to c_buf2 */
    r2c_norm(S, S->r_tmp1, S->c_buf2);

    /* 4. Compute -{phi, psi} = -u . grad psi */
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) { S->c_buf1[idx] = 0.0; continue; }
        int i = (int)(idx / ((size_t)Ny * Nzc));
        double kx = S->kx_arr[i];
        cplx psik = 0.5 * (Tm[idx] - Tp[idx]);
        S->c_buf1[idx] = I * kx * psik;
    }
    fftw_execute_dft_c2r(S->plan_c2r, (fftw_complex *)S->c_buf1, S->r_dx);

    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) { S->c_buf1[idx] = 0.0; continue; }
        int j = (int)((idx / Nzc) % Ny);
        double ky = S->ky_arr[j];
        cplx psik = 0.5 * (Tm[idx] - Tp[idx]);
        S->c_buf1[idx] = I * ky * psik;
    }
    fftw_execute_dft_c2r(S->plan_c2r, (fftw_complex *)S->c_buf1, S->r_dy);

    /* Add -u.grad psi to N_psi in r_tmp2 */
    #pragma omp parallel for schedule(static)
    for (size_t m = 0; m < Nr; m++) {
        S->r_tmp2[m] -= (S->r_ux[m] * S->r_dx[m] + S->r_uy[m] * S->r_dy[m]);
    }
    /* Transform N_psi to c_buf3 */
    r2c_norm(S, S->r_tmp2, S->c_buf3);

    /* 5. Convert (N_n, N_psi) -> (N^+, N^-) */
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) { Np[idx] = 0.0; Nm[idx] = 0.0; continue; }
        double fac = S->vph_arr[idx] / S->kp2_arr[idx];
        cplx a = fac * S->c_buf2[idx];
        cplx b = S->c_buf3[idx];
        Np[idx] = a - b;
        Nm[idx] = a + b;
    }

    /* 6. Optional exact-injection negative-damping forcing on 1 <= k_perp <= 2, |k_z| = 1 */
    if (add_forcing && S->P.force_mode == 1) {
        double Ef_p = 0.0, Ef_m = 0.0;
        for (int i = 0; i < Nx; i++) {
            double kx = S->kx_arr[i];
            if (fabs(kx) > 2.0) continue;
            for (int j = 0; j < Ny; j++) {
                double ky = S->ky_arr[j];
                double kp2 = kx * kx + ky * ky;
                if (kp2 < 0.5 || kp2 > 4.1) continue;
                int k = 1; /* |kz| = 1 */
                size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                if (!S->mask[idx]) continue;
                double w = 2.0; /* kz = 1 has conjugate partner -1 */
                Ef_p += 0.25 * w * kp2 * (creal(Tp[idx]) * creal(Tp[idx]) + cimag(Tp[idx]) * cimag(Tp[idx]));
                Ef_m += 0.25 * w * kp2 * (creal(Tm[idx]) * creal(Tm[idx]) + cimag(Tm[idx]) * cimag(Tm[idx]));
            }
        }
        double eps_p = 0.5 * (1.0 + S->P.sigma_eps) * S->P.eps_in;
        double eps_m = 0.5 * (1.0 - S->P.sigma_eps) * S->P.eps_in;
        double gp = (Ef_p > 1e-30) ? (0.5 * eps_p / Ef_p) : 0.0;
        double gm = (Ef_m > 1e-30) ? (0.5 * eps_m / Ef_m) : 0.0;
        for (int i = 0; i < Nx; i++) {
            double kx = S->kx_arr[i];
            if (fabs(kx) > 2.0) continue;
            for (int j = 0; j < Ny; j++) {
                double ky = S->ky_arr[j];
                double kp2 = kx * kx + ky * ky;
                if (kp2 < 0.5 || kp2 > 4.1) continue;
                size_t idx = ((size_t)i * Ny + j) * Nzc + 1;
                if (!S->mask[idx]) continue;
                Np[idx] += gp * Tp[idx];
                Nm[idx] += gm * Tm[idx];
            }
        }
    } else if (add_forcing && S->P.force_mode == 2) {
        /* Localized high-kz kinetic-instability proxy injection at |kz| in [k_inst-1, k_inst+1], 1 <= kp <= 2 */
        int k0 = (S->P.k_inst > 2) ? S->P.k_inst : 7;
        double Ef_p = 0.0, Ef_m = 0.0;
        for (int i = 0; i < Nx; i++) {
            double kx = S->kx_arr[i]; if (fabs(kx) > 2.0) continue;
            for (int j = 0; j < Ny; j++) {
                double ky = S->ky_arr[j]; double kp2 = kx*kx + ky*ky;
                if (kp2 < 0.5 || kp2 > 4.1) continue;
                for (int k = k0 - 1; k <= k0 + 1; k++) {
                    if (k < 1 || k >= Nzc) continue;
                    size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                    if (!S->mask[idx]) continue;
                    Ef_p += 0.5 * kp2 * (creal(Tp[idx])*creal(Tp[idx]) + cimag(Tp[idx])*cimag(Tp[idx]));
                    Ef_m += 0.5 * kp2 * (creal(Tm[idx])*creal(Tm[idx]) + cimag(Tm[idx])*cimag(Tm[idx]));
                }
            }
        }
        double eps_p = 0.5 * (1.0 + S->P.sigma_eps) * S->P.eps_in;
        double eps_m = 0.5 * (1.0 - S->P.sigma_eps) * S->P.eps_in;
        double gp = (Ef_p > 1e-30) ? (0.5 * eps_p / Ef_p) : 0.0;
        double gm = (Ef_m > 1e-30) ? (0.5 * eps_m / Ef_m) : 0.0;
        for (int i = 0; i < Nx; i++) {
            double kx = S->kx_arr[i]; if (fabs(kx) > 2.0) continue;
            for (int j = 0; j < Ny; j++) {
                double ky = S->ky_arr[j]; double kp2 = kx*kx + ky*ky;
                if (kp2 < 0.5 || kp2 > 4.1) continue;
                for (int k = k0 - 1; k <= k0 + 1; k++) {
                    if (k < 1 || k >= Nzc) continue;
                    size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                    if (!S->mask[idx]) continue;
                    Np[idx] += gp * Tp[idx];
                    Nm[idx] += gm * Tm[idx];
                }
            }
        }
    }
}

/* Exact Integrating-Factor RK4 step */
static void step_ifrk4(Solver *S, double dt, double *umax_out, double *bmax_out) {
    size_t Nc = S->P.Ncplx;
    compute_rhs(S, S->Tp, S->Tm, S->k1p, S->k1m, 1, 0.0, 0, umax_out, bmax_out);

    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        S->Tp_tmp[idx] = S->Ep_half[idx] * (S->Tp[idx] + 0.5 * dt * S->k1p[idx]);
        S->Tm_tmp[idx] = S->Em_half[idx] * (S->Tm[idx] + 0.5 * dt * S->k1m[idx]);
    }
    compute_rhs(S, S->Tp_tmp, S->Tm_tmp, S->k2p, S->k2m, 1, 0.0, 0, NULL, NULL);

    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        S->Tp_tmp[idx] = S->Ep_half[idx] * S->Tp[idx] + 0.5 * dt * S->k2p[idx];
        S->Tm_tmp[idx] = S->Em_half[idx] * S->Tm[idx] + 0.5 * dt * S->k2m[idx];
    }
    compute_rhs(S, S->Tp_tmp, S->Tm_tmp, S->k3p, S->k3m, 1, 0.0, 0, NULL, NULL);

    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        S->Tp_tmp[idx] = S->Ep_full[idx] * S->Tp[idx] + dt * S->Ep_half[idx] * S->k3p[idx];
        S->Tm_tmp[idx] = S->Em_full[idx] * S->Tm[idx] + dt * S->Em_half[idx] * S->k3m[idx];
    }
    compute_rhs(S, S->Tp_tmp, S->Tm_tmp, S->k4p, S->k4m, 1, 0.0, 0, NULL, NULL);

    double c6 = dt / 6.0;
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        S->Tp[idx] = S->Ep_full[idx] * S->Tp[idx]
                   + c6 * (S->Ep_full[idx] * S->k1p[idx]
                           + 2.0 * S->Ep_half[idx] * (S->k2p[idx] + S->k3p[idx])
                           + S->k4p[idx]);
        S->Tm[idx] = S->Em_full[idx] * S->Tm[idx]
                   + c6 * (S->Em_full[idx] * S->k1m[idx]
                           + 2.0 * S->Em_half[idx] * (S->k2m[idx] + S->k3m[idx])
                           + S->k4m[idx]);
    }
}

/* Periodic trilinear interpolation on [0, 2pi)^3 */
static inline double interp_trilin(const double *f, int Nx, int Ny, int Nz, double x, double y, double z) {
    const double inv2pi = 1.0 / (2.0 * M_PI);
    double gx = fmod(x * inv2pi, 1.0); if (gx < 0.0) gx += 1.0; gx *= Nx;
    double gy = fmod(y * inv2pi, 1.0); if (gy < 0.0) gy += 1.0; gy *= Ny;
    double gz = fmod(z * inv2pi, 1.0); if (gz < 0.0) gz += 1.0; gz *= Nz;
    int i0 = (int)gx % Nx, i1 = (i0 + 1) % Nx;
    int j0 = (int)gy % Ny, j1 = (j0 + 1) % Ny;
    int k0 = (int)gz % Nz, k1 = (k0 + 1) % Nz;
    double tx = gx - floor(gx), ty = gy - floor(gy), tz = gz - floor(gz);
    double sx = 1.0 - tx, sy = 1.0 - ty, sz = 1.0 - tz;
    size_t r00 = ((size_t)i0 * Ny + j0) * Nz;
    size_t r01 = ((size_t)i0 * Ny + j1) * Nz;
    size_t r10 = ((size_t)i1 * Ny + j0) * Nz;
    size_t r11 = ((size_t)i1 * Ny + j1) * Nz;
    return sx * (sy * (sz * f[r00 + k0] + tz * f[r00 + k1]) + ty * (sz * f[r01 + k0] + tz * f[r01 + k1]))
         + tx * (sy * (sz * f[r10 + k0] + tz * f[r10 + k1]) + ty * (sz * f[r11 + k0] + tz * f[r11 + k1]));
}

/* Periodic 4-point centered Lagrange tricubic interpolation (O(dx^4)) on [0, 2pi)^3 */
static inline void lagrange4_w(double t, double w[4]) {
    double tm1 = t - 1.0, tm2 = t - 2.0, tp1 = t + 1.0;
    w[0] = -t * tm1 * tm2 / 6.0;
    w[1] =  tp1 * tm1 * tm2 * 0.5;
    w[2] = -tp1 * t * tm2 * 0.5;
    w[3] =  tp1 * t * tm1 / 6.0;
}

static inline double interp_tricubic(const double *f, int Nx, int Ny, int Nz, double x, double y, double z) {
    const double inv2pi = 1.0 / (2.0 * M_PI);
    double gx = fmod(x * inv2pi, 1.0); if (gx < 0.0) gx += 1.0; gx *= Nx;
    double gy = fmod(y * inv2pi, 1.0); if (gy < 0.0) gy += 1.0; gy *= Ny;
    double gz = fmod(z * inv2pi, 1.0); if (gz < 0.0) gz += 1.0; gz *= Nz;
    int i0 = (int)floor(gx), j0 = (int)floor(gy), k0 = (int)floor(gz);
    double wx[4], wy[4], wz[4];
    lagrange4_w(gx - i0, wx);
    lagrange4_w(gy - j0, wy);
    lagrange4_w(gz - k0, wz);
    int ix[4], iy[4], iz[4];
    for (int m = 0; m < 4; m++) {
        ix[m] = (i0 + m - 1 + Nx) % Nx;
        iy[m] = (j0 + m - 1 + Ny) % Ny;
        iz[m] = (k0 + m - 1 + Nz) % Nz;
    }
    double val = 0.0;
    for (int a = 0; a < 4; a++) {
        double sy = 0.0;
        size_t base_x = (size_t)ix[a] * Ny;
        for (int b = 0; b < 4; b++) {
            size_t row = (base_x + iy[b]) * Nz;
            double sz = wz[0]*f[row+iz[0]] + wz[1]*f[row+iz[1]] + wz[2]*f[row+iz[2]] + wz[3]*f[row+iz[3]];
            sy += wy[b] * sz;
        }
        val += wx[a] * sy;
    }
    return val;
}

static inline double interp_field(const double *f, int Nx, int Ny, int Nz, double x, double y, double z, int ord) {
    return (ord == 1) ? interp_trilin(f, Nx, Ny, Nz, x, y, z) : interp_tricubic(f, Nx, Ny, Nz, x, y, z);
}

static void upsample_c2r_flr(const cplx *in, const unsigned char *mask,
                             int Nx, int Ny, int Nz, int Ux, int Uy, int Uz,
                             fftw_plan plan_up, cplx *cbuf_up, double *out_up) {
    int Nzc = Nz / 2 + 1, Uzc = Uz / 2 + 1;
    size_t Uc = (size_t)Ux * Uy * Uzc;
    memset(cbuf_up, 0, Uc * sizeof(cplx));
    for (int oi = 0; oi < Nx; oi++) {
        int kx = (oi <= Nx / 2) ? oi : (oi - Nx);
        int ni = (kx >= 0) ? kx : (Ux + kx);
        for (int oj = 0; oj < Ny; oj++) {
            int ky = (oj <= Ny / 2) ? oj : (oj - Ny);
            int nj = (ky >= 0) ? ky : (Uy + ky);
            for (int ok = 0; ok < Nzc; ok++) {
                size_t oid = ((size_t)oi * Ny + oj) * Nzc + ok;
                if (mask[oid]) {
                    size_t nid = ((size_t)ni * Uy + nj) * Uzc + ok;
                    cbuf_up[nid] = in[oid];
                }
            }
        }
    }
    fftw_execute_dft_c2r(plan_up, (fftw_complex *)cbuf_up, out_up);
}

static inline void rk4_step_flr(const double *bx, const double *by, int Ux, int Uy, int Uz,
                                double *x, double *y, double *z, double dz, int ord) {
    double bx1 = interp_field(bx, Ux, Uy, Uz, *x, *y, *z, ord);
    double by1 = interp_field(by, Ux, Uy, Uz, *x, *y, *z, ord);
    double bx2 = interp_field(bx, Ux, Uy, Uz, *x + 0.5*dz*bx1, *y + 0.5*dz*by1, *z + 0.5*dz, ord);
    double by2 = interp_field(by, Ux, Uy, Uz, *x + 0.5*dz*bx1, *y + 0.5*dz*by1, *z + 0.5*dz, ord);
    double bx3 = interp_field(bx, Ux, Uy, Uz, *x + 0.5*dz*bx2, *y + 0.5*dz*by2, *z + 0.5*dz, ord);
    double by3 = interp_field(by, Ux, Uy, Uz, *x + 0.5*dz*bx2, *y + 0.5*dz*by2, *z + 0.5*dz, ord);
    double bx4 = interp_field(bx, Ux, Uy, Uz, *x + dz*bx3, *y + dz*by3, *z + dz, ord);
    double by4 = interp_field(by, Ux, Uy, Uz, *x + dz*bx3, *y + dz*by3, *z + dz, ord);
    *x += (dz / 6.0) * (bx1 + 2.0*bx2 + 2.0*bx3 + bx4);
    *y += (dz / 6.0) * (by1 + 2.0*by2 + 2.0*by3 + by4);
    *z += dz;
}

/*
 * Exact Field-Line-Following Local-k_parallel Spectrum and Parallel Energy Flux.
 * Uses energy-normalized fields (q1, b_perp) and nonlinear rates (r1, r_b) satisfying
 *   0.5 <q1^2 + |b_perp|^2> = E,   <q1 r1 + b_perp . r_b> = sum T_E = 0.
 * fl_mode == 2 (default): 3D volume-seeded (N0^3 lattice) symmetric RK4 tracing over [-L_z M/2, +L_z M/2]
 *   with exact area-preserving map dx_perp/dz = b_perp (J == 1 identically since div_perp b_perp = 0),
 *   optional 2x exact Fourier zero-padding (fl_up=2), and full Nyquist retention up to Nz/2.
 * fl_mode == 1 (legacy): original 2D z=0 seeding retained for Table 6c comparison.
 */
static void compute_fieldline_diagnostics(Solver *S, const cplx *Np, const cplx *Nm,
                                          int Kfl_max, double *E_fl, double *T_fl, double *Pi_fl) {
    int Nx = S->P.Nx, Ny = S->P.Ny, Nz = S->P.Nz, Nzc = S->P.Nzc;
    size_t Nc = S->P.Ncplx;
    int fl_up = (S->P.fl_up >= 2) ? S->P.fl_up : 1;
    int Ux = fl_up * Nx, Uy = fl_up * Ny, Uz = fl_up * Nz;
    int Uzc = Uz / 2 + 1;
    size_t Ur = (size_t)Ux * Uy * Uz, Uc = (size_t)Ux * Uy * Uzc;

    double *r_q1  = fftw_malloc(Ur * sizeof(double));
    double *r_r1  = fftw_malloc(Ur * sizeof(double));
    double *r_bx  = fftw_malloc(Ur * sizeof(double));
    double *r_by  = fftw_malloc(Ur * sizeof(double));
    double *r_rbx = fftw_malloc(Ur * sizeof(double));
    double *r_rby = fftw_malloc(Ur * sizeof(double));
    cplx *cbuf_up = (fl_up > 1) ? fftw_malloc(Uc * sizeof(cplx)) : NULL;
    fftw_plan plan_up = (fl_up > 1) ? fftw_plan_dft_c2r_3d(Ux, Uy, Uz, (fftw_complex *)cbuf_up, r_q1, FFTW_ESTIMATE) : S->plan_c2r;

    /* Helper macro: fill S->c_buf1 then c2r (or upsampled c2r) into dst */
    #define DO_C2R(DST) do { \
        if (fl_up == 1) fftw_execute_dft_c2r(S->plan_c2r, (fftw_complex *)S->c_buf1, (DST)); \
        else upsample_c2r_flr(S->c_buf1, S->mask, Nx, Ny, Nz, Ux, Uy, Uz, plan_up, cbuf_up, (DST)); \
    } while (0)

    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) { S->c_buf1[idx] = 0.0; continue; }
        cplx nk = (S->kp2_arr[idx] / (2.0 * S->vph_arr[idx])) * (S->Tp[idx] + S->Tm[idx]);
        S->c_buf1[idx] = S->sqrtL_arr[idx] * nk;
    }
    DO_C2R(r_q1);

    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) { S->c_buf1[idx] = 0.0; continue; }
        cplx Nnk = (S->kp2_arr[idx] / (2.0 * S->vph_arr[idx])) * (Np[idx] + Nm[idx]);
        S->c_buf1[idx] = S->sqrtL_arr[idx] * Nnk;
    }
    DO_C2R(r_r1);

    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) { S->c_buf1[idx] = 0.0; continue; }
        int j = (int)((idx / Nzc) % Ny);
        cplx psik = 0.5 * (S->Tm[idx] - S->Tp[idx]);
        S->c_buf1[idx] = -I * S->ky_arr[j] * psik;
    }
    DO_C2R(r_bx);

    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) { S->c_buf1[idx] = 0.0; continue; }
        int i = (int)(idx / ((size_t)Ny * Nzc));
        cplx psik = 0.5 * (S->Tm[idx] - S->Tp[idx]);
        S->c_buf1[idx] = I * S->kx_arr[i] * psik;
    }
    DO_C2R(r_by);

    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) { S->c_buf1[idx] = 0.0; continue; }
        int j = (int)((idx / Nzc) % Ny);
        cplx Npsik = 0.5 * (Nm[idx] - Np[idx]);
        S->c_buf1[idx] = -I * S->ky_arr[j] * Npsik;
    }
    DO_C2R(r_rbx);

    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) { S->c_buf1[idx] = 0.0; continue; }
        int i = (int)(idx / ((size_t)Ny * Nzc));
        cplx Npsik = 0.5 * (Nm[idx] - Np[idx]);
        S->c_buf1[idx] = I * S->kx_arr[i] * Npsik;
    }
    DO_C2R(r_rby);
    #undef DO_C2R

    int M = S->P.fl_M;
    int Ns = M * Nz, Nsc = Ns / 2 + 1, half = Ns / 2;
    double dz = 2.0 * M_PI / (double)Nz;

    double *win = malloc(Ns * sizeof(double));
    double w2sum = 0.0;
    for (int s = 0; s < Ns; s++) {
        double v = 0.5 * (1.0 - cos(2.0 * M_PI * s / (double)Ns));
        win[s] = v;
        w2sum += v * v;
    }
    double wnorm = sqrt((double)Ns / w2sum);
    for (int s = 0; s < Ns; s++) win[s] *= wnorm;

    for (int k = 0; k <= Kfl_max; k++) { E_fl[k] = 0.0; T_fl[k] = 0.0; Pi_fl[k] = 0.0; }
    fftw_plan_with_nthreads(1);
    double *tmp_in = fftw_malloc(Ns * sizeof(double));
    cplx *tmp_out = fftw_malloc(Nsc * sizeof(cplx));
    fftw_plan p1d = fftw_plan_dft_r2c_1d(Ns, tmp_in, (fftw_complex *)tmp_out, FFTW_ESTIMATE);
    fftw_plan_with_nthreads(omp_get_max_threads());

    double *E_m = calloc(Nsc, sizeof(double));
    double *T_m = calloc(Nsc, sizeof(double));
    int ord = S->P.fl_ord;
    int fl_mode = S->P.fl_mode;

    if (fl_mode == 2) {
        int N0 = (int)round(cbrt((double)S->P.n_fl));
        if (N0 < 4) N0 = 4;
        int nlines = N0 * N0 * N0;

        #pragma omp parallel
        {
            double *q1_s  = fftw_malloc(Ns * sizeof(double));
            double *bx_s  = fftw_malloc(Ns * sizeof(double));
            double *by_s  = fftw_malloc(Ns * sizeof(double));
            double *r1_s  = fftw_malloc(Ns * sizeof(double));
            double *rbx_s = fftw_malloc(Ns * sizeof(double));
            double *rby_s = fftw_malloc(Ns * sizeof(double));
            cplx *hq1 = fftw_malloc(Nsc * sizeof(cplx));
            cplx *hbx = fftw_malloc(Nsc * sizeof(cplx));
            cplx *hby = fftw_malloc(Nsc * sizeof(cplx));
            cplx *hr1 = fftw_malloc(Nsc * sizeof(cplx));
            cplx *hrbx = fftw_malloc(Nsc * sizeof(cplx));
            cplx *hrby = fftw_malloc(Nsc * sizeof(cplx));
            double *Eloc  = calloc(Nsc, sizeof(double));
            double *Tloc  = calloc(Nsc, sizeof(double));

            #pragma omp for schedule(static)
            for (int il = 0; il < nlines; il++) {
                int ix0 = il / (N0 * N0), iy0 = (il / N0) % N0, iz0 = il % N0;
                double x0 = 2.0 * M_PI * (double)ix0 / (double)N0;
                double y0 = 2.0 * M_PI * (double)iy0 / (double)N0;
                double z0 = 2.0 * M_PI * (double)iz0 / (double)N0;

                {
                    double w = win[half];
                    q1_s[half]  = w * interp_field(r_q1,  Ux, Uy, Uz, x0, y0, z0, ord);
                    bx_s[half]  = w * interp_field(r_bx,  Ux, Uy, Uz, x0, y0, z0, ord);
                    by_s[half]  = w * interp_field(r_by,  Ux, Uy, Uz, x0, y0, z0, ord);
                    r1_s[half]  = w * interp_field(r_r1,  Ux, Uy, Uz, x0, y0, z0, ord);
                    rbx_s[half] = w * interp_field(r_rbx, Ux, Uy, Uz, x0, y0, z0, ord);
                    rby_s[half] = w * interp_field(r_rby, Ux, Uy, Uz, x0, y0, z0, ord);
                }
                {
                    double x = x0, y = y0, z = z0;
                    for (int s = half + 1; s < Ns; s++) {
                        rk4_step_flr(r_bx, r_by, Ux, Uy, Uz, &x, &y, &z, +dz, ord);
                        double w = win[s];
                        q1_s[s]  = w * interp_field(r_q1,  Ux, Uy, Uz, x, y, z, ord);
                        bx_s[s]  = w * interp_field(r_bx,  Ux, Uy, Uz, x, y, z, ord);
                        by_s[s]  = w * interp_field(r_by,  Ux, Uy, Uz, x, y, z, ord);
                        r1_s[s]  = w * interp_field(r_r1,  Ux, Uy, Uz, x, y, z, ord);
                        rbx_s[s] = w * interp_field(r_rbx, Ux, Uy, Uz, x, y, z, ord);
                        rby_s[s] = w * interp_field(r_rby, Ux, Uy, Uz, x, y, z, ord);
                    }
                }
                {
                    double x = x0, y = y0, z = z0;
                    for (int s = half - 1; s >= 0; s--) {
                        rk4_step_flr(r_bx, r_by, Ux, Uy, Uz, &x, &y, &z, -dz, ord);
                        double w = win[s];
                        q1_s[s]  = w * interp_field(r_q1,  Ux, Uy, Uz, x, y, z, ord);
                        bx_s[s]  = w * interp_field(r_bx,  Ux, Uy, Uz, x, y, z, ord);
                        by_s[s]  = w * interp_field(r_by,  Ux, Uy, Uz, x, y, z, ord);
                        r1_s[s]  = w * interp_field(r_r1,  Ux, Uy, Uz, x, y, z, ord);
                        rbx_s[s] = w * interp_field(r_rbx, Ux, Uy, Uz, x, y, z, ord);
                        rby_s[s] = w * interp_field(r_rby, Ux, Uy, Uz, x, y, z, ord);
                    }
                }
                fftw_execute_dft_r2c(p1d, q1_s,  (fftw_complex *)hq1);
                fftw_execute_dft_r2c(p1d, bx_s,  (fftw_complex *)hbx);
                fftw_execute_dft_r2c(p1d, by_s,  (fftw_complex *)hby);
                fftw_execute_dft_r2c(p1d, r1_s,  (fftw_complex *)hr1);
                fftw_execute_dft_r2c(p1d, rbx_s, (fftw_complex *)hrbx);
                fftw_execute_dft_r2c(p1d, rby_s, (fftw_complex *)hrby);
                double invNs2 = 1.0 / ((double)Ns * (double)Ns);
                for (int m = 0; m < Nsc; m++) {
                    double wt = (m == 0 || m == Ns / 2) ? 1.0 : 2.0;
                    double sc = wt * invNs2;
                    Eloc[m] += 0.5 * sc * (creal(hq1[m])*creal(hq1[m]) + cimag(hq1[m])*cimag(hq1[m])
                                         + creal(hbx[m])*creal(hbx[m]) + cimag(hbx[m])*cimag(hbx[m])
                                         + creal(hby[m])*creal(hby[m]) + cimag(hby[m])*cimag(hby[m]));
                    Tloc[m] += sc * (creal(hq1[m])*creal(hr1[m]) + cimag(hq1[m])*cimag(hr1[m])
                                   + creal(hbx[m])*creal(hrbx[m]) + cimag(hbx[m])*cimag(hrbx[m])
                                   + creal(hby[m])*creal(hrby[m]) + cimag(hby[m])*cimag(hrby[m]));
                }
            }
            #pragma omp critical
            {
                for (int m = 0; m < Nsc; m++) {
                    E_m[m] += Eloc[m] / (double)nlines;
                    T_m[m] += Tloc[m] / (double)nlines;
                }
            }
            fftw_free(q1_s); fftw_free(bx_s); fftw_free(by_s); fftw_free(r1_s); fftw_free(rbx_s); fftw_free(rby_s);
            fftw_free(hq1); fftw_free(hbx); fftw_free(hby); fftw_free(hr1); fftw_free(hrbx); fftw_free(hrby);
            free(Eloc); free(Tloc);
        }
    } else {
        int grid_fl = (int)round(sqrt((double)S->P.n_fl));
        if (grid_fl < 4) grid_fl = 4;
        int nlines = grid_fl * grid_fl;

        #pragma omp parallel
        {
            double *q1_s  = fftw_malloc(Ns * sizeof(double));
            double *bx_s  = fftw_malloc(Ns * sizeof(double));
            double *by_s  = fftw_malloc(Ns * sizeof(double));
            double *r1_s  = fftw_malloc(Ns * sizeof(double));
            double *rbx_s = fftw_malloc(Ns * sizeof(double));
            double *rby_s = fftw_malloc(Ns * sizeof(double));
            cplx *hq1 = fftw_malloc(Nsc * sizeof(cplx));
            cplx *hbx = fftw_malloc(Nsc * sizeof(cplx));
            cplx *hby = fftw_malloc(Nsc * sizeof(cplx));
            cplx *hr1 = fftw_malloc(Nsc * sizeof(cplx));
            cplx *hrbx = fftw_malloc(Nsc * sizeof(cplx));
            cplx *hrby = fftw_malloc(Nsc * sizeof(cplx));
            double *Eloc  = calloc(Nsc, sizeof(double));
            double *Tloc  = calloc(Nsc, sizeof(double));

            #pragma omp for schedule(static)
            for (int il = 0; il < nlines; il++) {
                int ix0 = il / grid_fl, iy0 = il % grid_fl;
                double x = 2.0 * M_PI * (ix0 + 0.5) / (double)grid_fl;
                double y = 2.0 * M_PI * (iy0 + 0.5) / (double)grid_fl;
                double z = 0.0;
                for (int s = 0; s < Ns; s++) {
                    double w = win[s];
                    q1_s[s]  = w * interp_field(r_q1,  Ux, Uy, Uz, x, y, z, ord);
                    bx_s[s]  = w * interp_field(r_bx,  Ux, Uy, Uz, x, y, z, ord);
                    by_s[s]  = w * interp_field(r_by,  Ux, Uy, Uz, x, y, z, ord);
                    r1_s[s]  = w * interp_field(r_r1,  Ux, Uy, Uz, x, y, z, ord);
                    rbx_s[s] = w * interp_field(r_rbx, Ux, Uy, Uz, x, y, z, ord);
                    rby_s[s] = w * interp_field(r_rby, Ux, Uy, Uz, x, y, z, ord);
                    rk4_step_flr(r_bx, r_by, Ux, Uy, Uz, &x, &y, &z, +dz, ord);
                }
                fftw_execute_dft_r2c(p1d, q1_s,  (fftw_complex *)hq1);
                fftw_execute_dft_r2c(p1d, bx_s,  (fftw_complex *)hbx);
                fftw_execute_dft_r2c(p1d, by_s,  (fftw_complex *)hby);
                fftw_execute_dft_r2c(p1d, r1_s,  (fftw_complex *)hr1);
                fftw_execute_dft_r2c(p1d, rbx_s, (fftw_complex *)hrbx);
                fftw_execute_dft_r2c(p1d, rby_s, (fftw_complex *)hrby);
                double invNs2 = 1.0 / ((double)Ns * (double)Ns);
                for (int m = 0; m < Nsc; m++) {
                    double wt = (m == 0 || m == Ns / 2) ? 1.0 : 2.0;
                    double sc = wt * invNs2;
                    Eloc[m] += 0.5 * sc * (creal(hq1[m])*creal(hq1[m]) + cimag(hq1[m])*cimag(hq1[m])
                                         + creal(hbx[m])*creal(hbx[m]) + cimag(hbx[m])*cimag(hbx[m])
                                         + creal(hby[m])*creal(hby[m]) + cimag(hby[m])*cimag(hby[m]));
                    Tloc[m] += sc * (creal(hq1[m])*creal(hr1[m]) + cimag(hq1[m])*cimag(hr1[m])
                                   + creal(hbx[m])*creal(hrbx[m]) + cimag(hbx[m])*cimag(hrbx[m])
                                   + creal(hby[m])*creal(hrby[m]) + cimag(hby[m])*cimag(hrby[m]));
                }
            }
            #pragma omp critical
            {
                for (int m = 0; m < Nsc; m++) {
                    E_m[m] += Eloc[m] / (double)nlines;
                    T_m[m] += Tloc[m] / (double)nlines;
                }
            }
            fftw_free(q1_s); fftw_free(bx_s); fftw_free(by_s); fftw_free(r1_s); fftw_free(rbx_s); fftw_free(rby_s);
            fftw_free(hq1); fftw_free(hbx); fftw_free(hby); fftw_free(hr1); fftw_free(hrbx); fftw_free(hrby);
            free(Eloc); free(Tloc);
        }
    }

    for (int m = 0; m < Nsc; m++) {
        int K = (int)floor((double)m / (double)M + 0.5);
        if (K > Kfl_max) K = Kfl_max;
        E_fl[K] += E_m[m];
        T_fl[K] += T_m[m];
    }
    double rcum = 0.0;
    for (int k = Kfl_max; k >= 0; k--) {
        Pi_fl[k] = rcum;
        rcum += T_fl[k];
    }

    fftw_destroy_plan(p1d); fftw_free(tmp_in); fftw_free(tmp_out);
    free(win); free(E_m); free(T_m);
    if (fl_up > 1) { fftw_destroy_plan(plan_up); fftw_free(cbuf_up); }
    fftw_free(r_q1); fftw_free(r_r1); fftw_free(r_bx); fftw_free(r_by); fftw_free(r_rbx); fftw_free(r_rby);
}

/* =========================================================================
 * Exact Closed k_parallel Field-Line Energy Budget for FLR-MHD / RMHD (AoS):
 *   d/dt E_FL(k_par) = T_FL^quad(k_par) + T_FL^lin(k_par) + T_FL^geom(k_par)
 *                      + F_FL(k_par) - D_FL(k_par)
 * Exact area-preserving map dx_perp/dz = b_perp (J == 1 identically since
 * div_perp b_perp = 0) with contiguous trapezoidal telescoping over macro-steps.
 * ========================================================================= */
typedef struct {
    int ix[4], iy[4], iz[4];
    double wx[4], wy[4], wz[4];
} FlrStencil;

static inline void flr_make_stencil(int Ux, int Uy, int Uz, double x, double y, double z, FlrStencil *st) {
    const double inv2pi = 1.0 / (2.0 * M_PI);
    double gx = fmod(x * inv2pi, 1.0); if (gx < 0.0) gx += 1.0; gx *= Ux;
    double gy = fmod(y * inv2pi, 1.0); if (gy < 0.0) gy += 1.0; gy *= Uy;
    double gz = fmod(z * inv2pi, 1.0); if (gz < 0.0) gz += 1.0; gz *= Uz;
    int i0 = (int)floor(gx), j0 = (int)floor(gy), k0 = (int)floor(gz);
    lagrange4_w(gx - i0, st->wx);
    lagrange4_w(gy - j0, st->wy);
    lagrange4_w(gz - k0, st->wz);
    for (int m = 0; m < 4; m++) {
        st->ix[m] = (i0 + m - 1 + Ux) % Ux;
        st->iy[m] = (j0 + m - 1 + Uy) % Uy;
        st->iz[m] = (k0 + m - 1 + Uz) % Uz;
    }
}

static inline void flr_eval_aos2(const double *A, int Uy, int Uz, const FlrStencil *st, double out[2]) {
    out[0] = out[1] = 0.0;
    double wz0 = st->wz[0], wz1 = st->wz[1], wz2 = st->wz[2], wz3 = st->wz[3];
    int iz0 = st->iz[0], iz1 = st->iz[1], iz2 = st->iz[2], iz3 = st->iz[3];
    for (int a = 0; a < 4; a++) {
        double wxa = st->wx[a];
        size_t bx = (size_t)st->ix[a] * Uy;
        for (int b = 0; b < 4; b++) {
            double wab = wxa * st->wy[b];
            size_t row = (bx + st->iy[b]) * Uz;
            const double *p0 = A + (row + iz0) * 2;
            const double *p1 = A + (row + iz1) * 2;
            const double *p2 = A + (row + iz2) * 2;
            const double *p3 = A + (row + iz3) * 2;
            double w0 = wab*wz0, w1 = wab*wz1, w2 = wab*wz2, w3 = wab*wz3;
            out[0] += w0*p0[0] + w1*p1[0] + w2*p2[0] + w3*p3[0];
            out[1] += w0*p0[1] + w1*p1[1] + w2*p2[1] + w3*p3[1];
        }
    }
}

static inline void flr_eval_aos3(const double *A, int Uy, int Uz, const FlrStencil *st, double out[3]) {
    out[0] = out[1] = out[2] = 0.0;
    double wz0 = st->wz[0], wz1 = st->wz[1], wz2 = st->wz[2], wz3 = st->wz[3];
    int iz0 = st->iz[0], iz1 = st->iz[1], iz2 = st->iz[2], iz3 = st->iz[3];
    for (int a = 0; a < 4; a++) {
        double wxa = st->wx[a];
        size_t bx = (size_t)st->ix[a] * Uy;
        for (int b = 0; b < 4; b++) {
            double wab = wxa * st->wy[b];
            size_t row = (bx + st->iy[b]) * Uz;
            const double *p0 = A + (row + iz0) * 3;
            const double *p1 = A + (row + iz1) * 3;
            const double *p2 = A + (row + iz2) * 3;
            const double *p3 = A + (row + iz3) * 3;
            double w0 = wab*wz0, w1 = wab*wz1, w2 = wab*wz2, w3 = wab*wz3;
            out[0] += w0*p0[0] + w1*p1[0] + w2*p2[0] + w3*p3[0];
            out[1] += w0*p0[1] + w1*p1[1] + w2*p2[1] + w3*p3[1];
            out[2] += w0*p0[2] + w1*p1[2] + w2*p2[2] + w3*p3[2];
        }
    }
}

static inline void flr_eval_aos12(const double *A, int Uy, int Uz, const FlrStencil *st, double out[12]) {
    for (int c = 0; c < 12; c++) out[c] = 0.0;
    double wz0 = st->wz[0], wz1 = st->wz[1], wz2 = st->wz[2], wz3 = st->wz[3];
    int iz0 = st->iz[0], iz1 = st->iz[1], iz2 = st->iz[2], iz3 = st->iz[3];
    for (int a = 0; a < 4; a++) {
        double wxa = st->wx[a];
        size_t bx = (size_t)st->ix[a] * Uy;
        for (int b = 0; b < 4; b++) {
            double wab = wxa * st->wy[b];
            size_t row = (bx + st->iy[b]) * Uz;
            const double *p0 = A + (row + iz0) * 12;
            const double *p1 = A + (row + iz1) * 12;
            const double *p2 = A + (row + iz2) * 12;
            const double *p3 = A + (row + iz3) * 12;
            double w0 = wab*wz0, w1 = wab*wz1, w2 = wab*wz2, w3 = wab*wz3;
            for (int c = 0; c < 12; c++) out[c] += w0*p0[c] + w1*p1[c] + w2*p2[c] + w3*p3[c];
        }
    }
}

static inline void flr_rk4_step_aos(const double *Bp_aos, int Ux, int Uy, int Uz,
                                    double *x, double *y, double *z, double dz,
                                    const double b1_in[2], double b_end_out[2]) {
    FlrStencil st;
    double b2[2], b3[2], b4[2];
    flr_make_stencil(Ux, Uy, Uz, *x + 0.5*dz*b1_in[0], *y + 0.5*dz*b1_in[1], *z + 0.5*dz, &st);
    flr_eval_aos2(Bp_aos, Uy, Uz, &st, b2);
    flr_make_stencil(Ux, Uy, Uz, *x + 0.5*dz*b2[0],    *y + 0.5*dz*b2[1],    *z + 0.5*dz, &st);
    flr_eval_aos2(Bp_aos, Uy, Uz, &st, b3);
    flr_make_stencil(Ux, Uy, Uz, *x + dz*b3[0],        *y + dz*b3[1],        *z + dz,     &st);
    flr_eval_aos2(Bp_aos, Uy, Uz, &st, b4);
    *x += (dz / 6.0) * (b1_in[0] + 2.0*b2[0] + 2.0*b3[0] + b4[0]);
    *y += (dz / 6.0) * (b1_in[1] + 2.0*b2[1] + 2.0*b3[1] + b4[1]);
    *z += dz;
    flr_make_stencil(Ux, Uy, Uz, *x, *y, *z, &st);
    flr_eval_aos2(Bp_aos, Uy, Uz, &st, b_end_out);
}

typedef struct {
    int N0, M, fl_up, Ux, Uy, Uz, Ns, Nsc, Kfl_max, nlines;
    size_t Ur, Uc;
    double *win;
    fftw_plan plan_up, p1d;
    cplx *cbuf_up;
    double *rtmp_up, *tmp_in;
    cplx *tmp_out;
    double *Bp_aos, *Q_cur_aos, *Q_prev_aos, *R_aos;
    float *tx_prev, *ty_prev, *tz_prev;
    float *tx_cur,  *ty_cur,  *tz_cur;
    int has_prev, nblocks;
    double T_span;
    double *E_start, *E_prev, *E_cur;
    double *Tq_prev, *Tl_prev, *F_prev, *D_prev;
    double *E_int, *Tq_int, *Tl_int, *Tg_int, *F_int, *D_int, *Eul_int;
    cplx *Lp, *Lm, *Fp, *Fm, *Dp, *Dm;
} FlrFlBudget;

static void init_flr_flbudget(FlrFlBudget *B, const Solver *S, int Kfl_max) {
    memset(B, 0, sizeof(*B));
    B->N0 = (int)round(cbrt((double)S->P.n_fl));
    if (B->N0 < 4) B->N0 = 4;
    B->nlines = B->N0 * B->N0 * B->N0;
    B->M = S->P.fl_M;
    B->fl_up = (S->P.fl_up >= 2) ? S->P.fl_up : 1;
    B->Ux = B->fl_up * S->P.Nx; B->Uy = B->fl_up * S->P.Ny; B->Uz = B->fl_up * S->P.Nz;
    B->Ns = B->M * S->P.Nz; B->Nsc = B->Ns / 2 + 1;
    B->Kfl_max = Kfl_max;
    int Uzc = B->Uz / 2 + 1;
    B->Ur = (size_t)B->Ux * B->Uy * B->Uz;
    B->Uc = (size_t)B->Ux * B->Uy * Uzc;

    B->win = malloc(B->Ns * sizeof(double));
    double w2s = 0.0;
    for (int s = 0; s < B->Ns; s++) {
        double v = 0.5 * (1.0 - cos(2.0 * M_PI * s / (double)B->Ns));
        B->win[s] = v; w2s += v * v;
    }
    double wn = sqrt((double)B->Ns / w2s);
    for (int s = 0; s < B->Ns; s++) B->win[s] *= wn;

    B->cbuf_up = fftw_malloc(B->Uc * sizeof(cplx));
    B->rtmp_up = fftw_malloc(B->Ur * sizeof(double));
    B->plan_up = fftw_plan_dft_c2r_3d(B->Ux, B->Uy, B->Uz, (fftw_complex *)B->cbuf_up, B->rtmp_up, FFTW_ESTIMATE);
    fftw_plan_with_nthreads(1);
    B->tmp_in = fftw_malloc(B->Ns * sizeof(double));
    B->tmp_out = fftw_malloc(B->Nsc * sizeof(cplx));
    B->p1d = fftw_plan_dft_r2c_1d(B->Ns, B->tmp_in, (fftw_complex *)B->tmp_out, FFTW_ESTIMATE);
    fftw_plan_with_nthreads(omp_get_max_threads());

    B->Bp_aos     = malloc(B->Ur * 2  * sizeof(double));
    B->Q_cur_aos  = malloc(B->Ur * 3  * sizeof(double));
    B->Q_prev_aos = malloc(B->Ur * 3  * sizeof(double));
    B->R_aos      = malloc(B->Ur * 12 * sizeof(double));

    size_t ntraj = (size_t)B->nlines * B->Ns;
    B->tx_prev = malloc(ntraj * sizeof(float)); B->ty_prev = malloc(ntraj * sizeof(float)); B->tz_prev = malloc(ntraj * sizeof(float));
    B->tx_cur  = malloc(ntraj * sizeof(float)); B->ty_cur  = malloc(ntraj * sizeof(float)); B->tz_cur  = malloc(ntraj * sizeof(float));

    int K1 = Kfl_max + 1;
    B->E_start = calloc(K1, sizeof(double)); B->E_prev = calloc(K1, sizeof(double)); B->E_cur = calloc(K1, sizeof(double));
    B->Tq_prev = calloc(K1, sizeof(double)); B->Tl_prev = calloc(K1, sizeof(double));
    B->F_prev  = calloc(K1, sizeof(double)); B->D_prev  = calloc(K1, sizeof(double));
    B->E_int   = calloc(K1, sizeof(double)); B->Tq_int  = calloc(K1, sizeof(double)); B->Tl_int = calloc(K1, sizeof(double));
    B->Tg_int  = calloc(K1, sizeof(double)); B->F_int   = calloc(K1, sizeof(double)); B->D_int  = calloc(K1, sizeof(double));
    B->Eul_int = calloc(K1, sizeof(double));
    B->Lp = fftw_malloc(S->P.Ncplx * sizeof(cplx)); B->Lm = fftw_malloc(S->P.Ncplx * sizeof(cplx));
    B->Fp = fftw_malloc(S->P.Ncplx * sizeof(cplx)); B->Fm = fftw_malloc(S->P.Ncplx * sizeof(cplx));
    B->Dp = fftw_malloc(S->P.Ncplx * sizeof(cplx)); B->Dm = fftw_malloc(S->P.Ncplx * sizeof(cplx));
}

static void flr_pack_c2r(const Solver *S, FlrFlBudget *B, double *aos, int stride, int col) {
    if (B->fl_up == 1) {
        size_t Nc = S->P.Ncplx;
        #pragma omp parallel for schedule(static)
        for (size_t idx = 0; idx < Nc; idx++) B->cbuf_up[idx] = S->mask[idx] ? S->c_buf1[idx] : 0.0;
        fftw_execute_dft_c2r(B->plan_up, (fftw_complex *)B->cbuf_up, B->rtmp_up);
    } else {
        upsample_c2r_flr(S->c_buf1, S->mask, S->P.Nx, S->P.Ny, S->P.Nz, B->Ux, B->Uy, B->Uz, B->plan_up, B->cbuf_up, B->rtmp_up);
    }
    size_t Ur = B->Ur;
    #pragma omp parallel for schedule(static)
    for (size_t m = 0; m < Ur; m++) aos[m * stride + col] = B->rtmp_up[m];
}

static void flr_pack_theta_triple(Solver *S, FlrFlBudget *B, const cplx *Ap, const cplx *Am, double *aos, int stride, int col0) {
    int Ny = S->P.Ny, Nzc = S->P.Nzc;
    size_t Nc = S->P.Ncplx;
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) { S->c_buf1[idx] = 0.0; continue; }
        cplx nk = (S->kp2_arr[idx] / (2.0 * S->vph_arr[idx])) * (Ap[idx] + Am[idx]);
        S->c_buf1[idx] = S->sqrtL_arr[idx] * nk;
    }
    flr_pack_c2r(S, B, aos, stride, col0);

    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) { S->c_buf1[idx] = 0.0; continue; }
        int j = (int)((idx / Nzc) % Ny);
        cplx psik = 0.5 * (Am[idx] - Ap[idx]);
        S->c_buf1[idx] = -I * S->ky_arr[j] * psik;
    }
    flr_pack_c2r(S, B, aos, stride, col0 + 1);

    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) { S->c_buf1[idx] = 0.0; continue; }
        int i = (int)(idx / ((size_t)Ny * Nzc));
        cplx psik = 0.5 * (Am[idx] - Ap[idx]);
        S->c_buf1[idx] = I * S->kx_arr[i] * psik;
    }
    flr_pack_c2r(S, B, aos, stride, col0 + 2);
}

static void sample_flr_flbudget(Solver *S, FlrFlBudget *B, double dT_block) {
    size_t Nc = S->P.Ncplx;
    int Nzc = S->P.Nzc;
    compute_rhs(S, S->Tp, S->Tm, S->k1p, S->k1m, 0, 0.0, 0, NULL, NULL);
    compute_rhs(S, S->Tp, S->Tm, S->k2p, S->k2m, 1, 0.0, 0, NULL, NULL);
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) {
            B->Lp[idx]=B->Lm[idx]=B->Fp[idx]=B->Fm[idx]=B->Dp[idx]=B->Dm[idx]=0.0; continue;
        }
        double kz = S->kz_arr[idx % Nzc];
        double w = kz * S->vph_arr[idx];
        double d = S->diss_arr[idx];
        B->Lp[idx] = +I * w * S->Tp[idx]; B->Lm[idx] = -I * w * S->Tm[idx];
        B->Fp[idx] = S->k2p[idx] - S->k1p[idx]; B->Fm[idx] = S->k2m[idx] - S->k1m[idx];
        B->Dp[idx] = d * S->Tp[idx]; B->Dm[idx] = d * S->Tm[idx];
    }

    flr_pack_theta_triple(S, B, S->Tp,  S->Tm,  B->Q_cur_aos, 3,  0);
    flr_pack_theta_triple(S, B, S->k1p, S->k1m, B->R_aos,    12,  0);
    flr_pack_theta_triple(S, B, B->Lp,  B->Lm,  B->R_aos,    12,  3);
    flr_pack_theta_triple(S, B, B->Fp,  B->Fm,  B->R_aos,    12,  6);
    flr_pack_theta_triple(S, B, B->Dp,  B->Dm,  B->R_aos,    12,  9);
    size_t Ur = B->Ur;
    #pragma omp parallel for schedule(static)
    for (size_t m = 0; m < Ur; m++) {
        B->Bp_aos[m * 2 + 0] = B->Q_cur_aos[m * 3 + 1];
        B->Bp_aos[m * 2 + 1] = B->Q_cur_aos[m * 3 + 2];
    }

    int N0 = B->N0, Ns = B->Ns, Nsc = B->Nsc, half = Ns / 2, nlines = B->nlines;
    int Ux = B->Ux, Uy = B->Uy, Uz = B->Uz, M = B->M, Kfl_max = B->Kfl_max;
    double dz = 2.0 * M_PI / (double)S->P.Nz;
    int has_prev = B->has_prev;

    double *E_m = calloc(Nsc, sizeof(double)), *E01_m = calloc(Nsc, sizeof(double));
    double *Tq_m = calloc(Nsc, sizeof(double)), *Tl_m = calloc(Nsc, sizeof(double));
    double *F_m = calloc(Nsc, sizeof(double)), *D_m = calloc(Nsc, sizeof(double));

    #pragma omp parallel
    {
        double *arr_q[3], *arr_qp[3], *arr_r[12];
        cplx *hat_q[3], *hat_r[3];
        for (int c = 0; c < 3; c++) {
            arr_q[c]  = fftw_malloc(Ns * sizeof(double));
            arr_qp[c] = has_prev ? fftw_malloc(Ns * sizeof(double)) : NULL;
            hat_q[c]  = fftw_malloc(Nsc * sizeof(cplx));
            hat_r[c]  = fftw_malloc(Nsc * sizeof(cplx));
        }
        for (int c = 0; c < 12; c++) arr_r[c] = fftw_malloc(Ns * sizeof(double));
        double *El = calloc(Nsc, sizeof(double)), *E01l = calloc(Nsc, sizeof(double));
        double *Tql = calloc(Nsc, sizeof(double)), *Tll = calloc(Nsc, sizeof(double));
        double *Fl = calloc(Nsc, sizeof(double)), *Dl = calloc(Nsc, sizeof(double));

        #pragma omp for schedule(static)
        for (int il = 0; il < nlines; il++) {
            int ix0 = il / (N0 * N0), iy0 = (il / N0) % N0, iz0 = il % N0;
            double x0 = 2.0 * M_PI * (double)ix0 / (double)N0;
            double y0 = 2.0 * M_PI * (double)iy0 / (double)N0;
            double z0 = 2.0 * M_PI * (double)iz0 / (double)N0;
            size_t base = (size_t)il * Ns;

            FlrStencil st0; double b0[2];
            flr_make_stencil(Ux, Uy, Uz, x0, y0, z0, &st0);
            flr_eval_aos2(B->Bp_aos, Uy, Uz, &st0, b0);

            #define DO_SAMP_FLR(SI, XX, YY, ZZ) do { \
                double _w = B->win[SI]; \
                B->tx_cur[base + (SI)] = (float)(XX); \
                B->ty_cur[base + (SI)] = (float)(YY); \
                B->tz_cur[base + (SI)] = (float)(ZZ); \
                FlrStencil _st; \
                flr_make_stencil(Ux, Uy, Uz, (XX), (YY), (ZZ), &_st); \
                double _qv[3], _rv[12]; \
                flr_eval_aos3(B->Q_cur_aos, Uy, Uz, &_st, _qv); \
                for (int _c = 0; _c < 3; _c++) arr_q[_c][SI] = _w * _qv[_c]; \
                if (has_prev) { \
                    double _qpv[3]; \
                    flr_eval_aos3(B->Q_prev_aos, Uy, Uz, &_st, _qpv); \
                    for (int _c = 0; _c < 3; _c++) arr_qp[_c][SI] = _w * _qpv[_c]; \
                } \
                flr_eval_aos12(B->R_aos, Uy, Uz, &_st, _rv); \
                for (int _c = 0; _c < 12; _c++) arr_r[_c][SI] = _w * _rv[_c]; \
            } while (0)

            DO_SAMP_FLR(half, x0, y0, z0);
            {
                double x = x0, y = y0, z = z0, bp[2] = {b0[0], b0[1]};
                for (int s = half + 1; s < Ns; s++) {
                    double bn[2];
                    flr_rk4_step_aos(B->Bp_aos, Ux, Uy, Uz, &x, &y, &z, +dz, bp, bn);
                    bp[0] = bn[0]; bp[1] = bn[1];
                    DO_SAMP_FLR(s, x, y, z);
                }
            }
            {
                double x = x0, y = y0, z = z0, bp[2] = {b0[0], b0[1]};
                for (int s = half - 1; s >= 0; s--) {
                    double bn[2];
                    flr_rk4_step_aos(B->Bp_aos, Ux, Uy, Uz, &x, &y, &z, -dz, bp, bn);
                    bp[0] = bn[0]; bp[1] = bn[1];
                    DO_SAMP_FLR(s, x, y, z);
                }
            }
            #undef DO_SAMP_FLR

            double invNs2 = 1.0 / ((double)Ns * (double)Ns);
            for (int c = 0; c < 3; c++) fftw_execute_dft_r2c(B->p1d, arr_q[c], (fftw_complex *)hat_q[c]);
            for (int m = 0; m < Nsc; m++) {
                double wt = (m == 0 || m == Ns / 2) ? 1.0 : 2.0;
                double sc = 0.5 * wt * invNs2, ee = 0.0;
                for (int c = 0; c < 3; c++)
                    ee += creal(hat_q[c][m])*creal(hat_q[c][m]) + cimag(hat_q[c][m])*cimag(hat_q[c][m]);
                El[m] += sc * ee;
            }
            if (has_prev) {
                for (int c = 0; c < 3; c++) fftw_execute_dft_r2c(B->p1d, arr_qp[c], (fftw_complex *)hat_r[c]);
                for (int m = 0; m < Nsc; m++) {
                    double wt = (m == 0 || m == Ns / 2) ? 1.0 : 2.0;
                    double sc = 0.5 * wt * invNs2, ee = 0.0;
                    for (int c = 0; c < 3; c++)
                        ee += creal(hat_r[c][m])*creal(hat_r[c][m]) + cimag(hat_r[c][m])*cimag(hat_r[c][m]);
                    E01l[m] += sc * ee;
                }
            }
            double *dests[4] = {Tql, Tll, Fl, Dl};
            for (int blk = 0; blk < 4; blk++) {
                for (int c = 0; c < 3; c++) fftw_execute_dft_r2c(B->p1d, arr_r[blk*3 + c], (fftw_complex *)hat_r[c]);
                for (int m = 0; m < Nsc; m++) {
                    double wt = (m == 0 || m == Ns / 2) ? 1.0 : 2.0;
                    double sc = wt * invNs2, tt = 0.0;
                    for (int c = 0; c < 3; c++)
                        tt += creal(hat_q[c][m])*creal(hat_r[c][m]) + cimag(hat_q[c][m])*cimag(hat_r[c][m]);
                    dests[blk][m] += sc * tt;
                }
            }
        }
        #pragma omp critical
        {
            for (int m = 0; m < Nsc; m++) {
                E_m[m] += El[m] / nlines;
                if (has_prev) E01_m[m] += E01l[m] / nlines;
                Tq_m[m] += Tql[m] / nlines; Tl_m[m] += Tll[m] / nlines;
                F_m[m]  += Fl[m] / nlines;  D_m[m]  += Dl[m] / nlines;
            }
        }
        for (int c = 0; c < 3; c++) { fftw_free(arr_q[c]); if (arr_qp[c]) fftw_free(arr_qp[c]); fftw_free(hat_q[c]); fftw_free(hat_r[c]); }
        for (int c = 0; c < 12; c++) fftw_free(arr_r[c]);
        free(El); free(E01l); free(Tql); free(Tll); free(Fl); free(Dl);
    }

    double *Tq_c = calloc(Kfl_max + 1, sizeof(double)), *Tl_c = calloc(Kfl_max + 1, sizeof(double));
    double *F_c  = calloc(Kfl_max + 1, sizeof(double)), *D_c  = calloc(Kfl_max + 1, sizeof(double));
    double *E01  = calloc(Kfl_max + 1, sizeof(double));
    for (int k = 0; k <= Kfl_max; k++) B->E_cur[k] = 0.0;
    for (int m = 0; m < Nsc; m++) {
        int K = (int)floor((double)m / (double)M + 0.5);
        if (K > Kfl_max) K = Kfl_max;
        B->E_cur[K] += E_m[m];
        if (has_prev) E01[K] += E01_m[m];
        Tq_c[K] += Tq_m[m]; Tl_c[K] += Tl_m[m]; F_c[K] += F_m[m]; D_c[K] += D_m[m];
    }

    if (!has_prev) {
        memcpy(B->E_start, B->E_cur, (Kfl_max + 1) * sizeof(double));
    } else {
        double *E10_m = calloc(Nsc, sizeof(double));
        #pragma omp parallel
        {
            double *arr_q[3]; cplx *hat_q[3];
            for (int c = 0; c < 3; c++) { arr_q[c] = fftw_malloc(Ns*sizeof(double)); hat_q[c] = fftw_malloc(Nsc*sizeof(cplx)); }
            double *El = calloc(Nsc, sizeof(double));
            #pragma omp for schedule(static)
            for (int il = 0; il < nlines; il++) {
                size_t base = (size_t)il * Ns;
                for (int s = 0; s < Ns; s++) {
                    double _w = B->win[s];
                    FlrStencil _st;
                    flr_make_stencil(Ux, Uy, Uz, (double)B->tx_prev[base+s], (double)B->ty_prev[base+s], (double)B->tz_prev[base+s], &_st);
                    double _qv[3];
                    flr_eval_aos3(B->Q_cur_aos, Uy, Uz, &_st, _qv);
                    for (int c = 0; c < 3; c++) arr_q[c][s] = _w * _qv[c];
                }
                double invNs2 = 1.0 / ((double)Ns * (double)Ns);
                for (int c = 0; c < 3; c++) fftw_execute_dft_r2c(B->p1d, arr_q[c], (fftw_complex *)hat_q[c]);
                for (int m = 0; m < Nsc; m++) {
                    double wt = (m == 0 || m == Ns / 2) ? 1.0 : 2.0;
                    double sc = 0.5 * wt * invNs2, ee = 0.0;
                    for (int c = 0; c < 3; c++)
                        ee += creal(hat_q[c][m])*creal(hat_q[c][m]) + cimag(hat_q[c][m])*cimag(hat_q[c][m]);
                    El[m] += sc * ee;
                }
            }
            #pragma omp critical
            { for (int m = 0; m < Nsc; m++) E10_m[m] += El[m] / nlines; }
            for (int c = 0; c < 3; c++) { fftw_free(arr_q[c]); fftw_free(hat_q[c]); }
            free(El);
        }
        double *E10 = calloc(Kfl_max + 1, sizeof(double));
        for (int m = 0; m < Nsc; m++) {
            int K = (int)floor((double)m / (double)M + 0.5);
            if (K > Kfl_max) K = Kfl_max;
            E10[K] += E10_m[m];
        }
        for (int k = 0; k <= Kfl_max; k++) {
            B->E_int[k]   += 0.5 * (B->E_prev[k]  + B->E_cur[k]) * dT_block;
            B->Tq_int[k]  += 0.5 * (B->Tq_prev[k] + Tq_c[k])     * dT_block;
            B->Tl_int[k]  += 0.5 * (B->Tl_prev[k] + Tl_c[k])     * dT_block;
            B->F_int[k]   += 0.5 * (B->F_prev[k]  + F_c[k])      * dT_block;
            B->D_int[k]   += 0.5 * (B->D_prev[k]  + D_c[k])      * dT_block;
            B->Eul_int[k] += 0.5 * ((E10[k] - B->E_prev[k]) + (B->E_cur[k] - E01[k]));
            B->Tg_int[k]  += 0.5 * ((E01[k] - B->E_prev[k]) + (B->E_cur[k] - E10[k]));
        }
        B->T_span += dT_block;
        B->nblocks++;
        free(E10_m); free(E10);
    }

    float *tf;
    tf = B->tx_prev; B->tx_prev = B->tx_cur; B->tx_cur = tf;
    tf = B->ty_prev; B->ty_prev = B->ty_cur; B->ty_cur = tf;
    tf = B->tz_prev; B->tz_prev = B->tz_cur; B->tz_cur = tf;
    double *td = B->Q_prev_aos; B->Q_prev_aos = B->Q_cur_aos; B->Q_cur_aos = td;
    memcpy(B->E_prev,  B->E_cur, (Kfl_max + 1) * sizeof(double));
    memcpy(B->Tq_prev, Tq_c,     (Kfl_max + 1) * sizeof(double));
    memcpy(B->Tl_prev, Tl_c,     (Kfl_max + 1) * sizeof(double));
    memcpy(B->F_prev,  F_c,      (Kfl_max + 1) * sizeof(double));
    memcpy(B->D_prev,  D_c,      (Kfl_max + 1) * sizeof(double));
    B->has_prev = 1;

    free(E_m); free(E01_m); free(Tq_m); free(Tl_m); free(F_m); free(D_m);
    free(Tq_c); free(Tl_c); free(F_c); free(D_c); free(E01);
}

static void save_state_flr(const Solver *S, const char *path) {
    FILE *f = fopen(path, "wb");
    if (!f) { fprintf(stderr, "ERROR opening %s for write\n", path); return; }
    int hdr[3] = {S->P.Nx, S->P.Ny, S->P.Nz};
    fwrite(hdr, sizeof(int), 3, f);
    fwrite(S->Tp, sizeof(cplx), S->P.Ncplx, f);
    fwrite(S->Tm, sizeof(cplx), S->P.Ncplx, f);
    fclose(f);
}

static void load_state_flr(Solver *S, const char *path) {
    FILE *f = fopen(path, "rb");
    if (!f) { fprintf(stderr, "ERROR opening %s for read\n", path); exit(1); }
    int hdr[3];
    if (fread(hdr, sizeof(int), 3, f) != 3) exit(1);
    int ox = hdr[0], oy = hdr[1], oz = hdr[2], ozc = oz / 2 + 1;
    size_t oNc = (size_t)ox * oy * ozc;
    cplx *oTp = malloc(oNc * sizeof(cplx));
    cplx *oTm = malloc(oNc * sizeof(cplx));
    if (fread(oTp, sizeof(cplx), oNc, f) != oNc) exit(1);
    if (fread(oTm, sizeof(cplx), oNc, f) != oNc) exit(1);
    fclose(f);
    memset(S->Tp, 0, S->P.Ncplx * sizeof(cplx));
    memset(S->Tm, 0, S->P.Ncplx * sizeof(cplx));
    int Nx = S->P.Nx, Ny = S->P.Ny, Nzc = S->P.Nzc;
    for (int oi = 0; oi < ox; oi++) {
        int kx = (oi <= ox / 2) ? oi : (oi - ox);
        if (abs(kx) >= Nx / 2) continue;
        int ni = (kx >= 0) ? kx : (Nx + kx);
        for (int oj = 0; oj < oy; oj++) {
            int ky = (oj <= oy / 2) ? oj : (oj - oy);
            if (abs(ky) >= Ny / 2) continue;
            int nj = (ky >= 0) ? ky : (Ny + ky);
            for (int ok = 0; ok < ozc; ok++) {
                if (ok >= Nzc) continue;
                size_t oid = ((size_t)oi * oy + oj) * ozc + ok;
                size_t nid = ((size_t)ni * Ny + nj) * Nzc + ok;
                if (S->mask[nid]) {
                    S->Tp[nid] = oTp[oid];
                    S->Tm[nid] = oTm[oid];
                }
            }
        }
    }
    enforce_reality(S, S->Tp);
    enforce_reality(S, S->Tm);
    free(oTp); free(oTm);
}

static void init_fields(Solver *S) {
    int Nx = S->P.Nx, Ny = S->P.Ny, Nz = S->P.Nz, Nzc = S->P.Nzc;
    unsigned int st = S->P.seed;
    memset(S->Tp, 0, S->P.Ncplx * sizeof(cplx));
    memset(S->Tm, 0, S->P.Ncplx * sizeof(cplx));

    if (S->P.init_mode == 1) {
        /* Single linear wave test at (kx=2, ky=1, kz=2) for exact dispersion verification */
        size_t idx = ((size_t)2 * Ny + 1) * Nzc + 2;
        S->Tp[idx] = 1e-5;
        S->Tm[idx] = 1e-5 * I;
    } else if (S->P.init_mode == 2) {
        /* Exact 1D non-interacting Alfven wave (only Theta^+, Theta^- = 0, rho_i = 0) -> Pi_z = 0 identically! */
        for (int i = 0; i < Nx; i++) {
            double kx = S->kx_arr[i];
            if (fabs(kx) > 3.0) continue;
            for (int j = 0; j < Ny; j++) {
                double ky = S->ky_arr[j];
                double kp2 = kx * kx + ky * ky;
                if (kp2 < 0.5 || kp2 > 9.0) continue;
                for (int k = 1; k <= 3; k++) {
                    size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                    if (!S->mask[idx]) continue;
                    double ph = 2.0 * M_PI * urand(&st);
                    S->Tp[idx] = (0.1 / kp2) * (cos(ph) + I * sin(ph));
                    S->Tm[idx] = 0.0;
                }
            }
        }
    } else if (S->P.init_mode == 3) {
        /* Tilted guide-field test: static uniform b_perp = eps_b * x_hat? Use large-scale (0,1,0) b_x
         * plus a mode aligned with it to verify field-line vs global k_z! */
        size_t id_bg = ((size_t)0 * Ny + 1) * Nzc + 0;
        /* psi(y) = A cos(y) => bx = -dy psi = A sin(y); add small wave */
        S->Tp[id_bg] = -0.3;
        S->Tm[id_bg] = +0.3;
        size_t id_w = ((size_t)3 * Ny + 0) * Nzc + 1;
        S->Tp[id_w] = 0.05;
        S->Tm[id_w] = 0.02;
    } else {
        /* Standard turbulent random initial condition on low k_perp <= 2, |kz| <= 2 (or around k_inst for force_mode=2) */
        double E0_p = 0.0, E0_m = 0.0;
        int kz_lo = (S->P.force_mode == 2 && S->P.k_inst > 2) ? (S->P.k_inst - 1) : 1;
        int kz_hi = (S->P.force_mode == 2 && S->P.k_inst > 2) ? (S->P.k_inst + 1) : 2;
        for (int i = 0; i < Nx; i++) {
            double kx = S->kx_arr[i];
            if (fabs(kx) > 2.0) continue;
            for (int j = 0; j < Ny; j++) {
                double ky = S->ky_arr[j];
                double kp2 = kx * kx + ky * ky;
                if (kp2 < 0.5 || kp2 > 4.1) continue;
                for (int k = kz_lo; k <= kz_hi; k++) {
                    if (k >= Nzc) continue;
                    size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                    if (!S->mask[idx]) continue;
                    double p1 = 2.0 * M_PI * urand(&st);
                    double p2 = 2.0 * M_PI * urand(&st);
                    S->Tp[idx] = (1.0 / sqrt(kp2)) * (cos(p1) + I * sin(p1));
                    S->Tm[idx] = (1.0 / sqrt(kp2)) * (cos(p2) + I * sin(p2));
                    E0_p += 0.5 * kp2 * cabs(S->Tp[idx]) * cabs(S->Tp[idx]);
                    E0_m += 0.5 * kp2 * cabs(S->Tm[idx]) * cabs(S->Tm[idx]);
                }
            }
        }
        /* Normalize initial energy to E0_init (matched to imbalance) */
        double Einit = (S->P.E0_init > 0.0) ? S->P.E0_init : 0.5;
        double Etarg_p = 0.5 * Einit * (1.0 + 0.7 * S->P.sigma_eps);
        double Etarg_m = 0.5 * Einit * (1.0 - 0.7 * S->P.sigma_eps);
        if (Etarg_m < 0.04 * Einit) Etarg_m = 0.04 * Einit;
        double sp = (E0_p > 0) ? sqrt(Etarg_p / E0_p) : 0.0;
        double sm = (E0_m > 0) ? sqrt(Etarg_m / E0_m) : 0.0;
        for (size_t idx = 0; idx < S->P.Ncplx; idx++) {
            S->Tp[idx] *= sp;
            S->Tm[idx] *= sm;
        }
    }
    enforce_reality(S, S->Tp);
    enforce_reality(S, S->Tm);
    (void)Nz;
}

int main(int argc, char **argv) {
    Params P;
    P.Nx = 64; P.Ny = 64; P.Nz = 64;
    P.rho_i = 0.0; P.tau = 0.5;
    P.nu_perp = 1e-6; P.nu_z = 1e-6;
    P.hyper_p = 3; P.hyper_z = 3;
    P.eps_in = 0.2; P.sigma_eps = 0.0; P.E0_init = 0.5;
    P.dt = 0.01; P.nsteps = 1000;
    P.diag_every = 100; P.fl_every = 500;
    P.n_fl = 13824; P.fl_M = 4; P.fl_ord = 3; P.fl_mode = 2; P.fl_up = 2; P.fl_budget = 1; P.fl_all = 0;
    P.k_cut_low = 10.0;
    P.force_mode = 1; P.init_mode = 0; P.k_inst = 7;
    P.seed = 42;
    strcpy(P.out_prefix, "run");
    P.load_path[0] = '\0'; P.save_path[0] = '\0';

    for (int a = 1; a < argc; a++) {
        if (!strcmp(argv[a], "-N") && a + 1 < argc) { P.Nx = P.Ny = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-Nz") && a + 1 < argc) { P.Nz = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-rhoi") && a + 1 < argc) { P.rho_i = atof(argv[++a]); }
        else if (!strcmp(argv[a], "-tau") && a + 1 < argc) { P.tau = atof(argv[++a]); }
        else if (!strcmp(argv[a], "-nup") && a + 1 < argc) { P.nu_perp = atof(argv[++a]); }
        else if (!strcmp(argv[a], "-nuz") && a + 1 < argc) { P.nu_z = atof(argv[++a]); }
        else if (!strcmp(argv[a], "-hp") && a + 1 < argc) { P.hyper_p = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-hz") && a + 1 < argc) { P.hyper_z = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-eps") && a + 1 < argc) { P.eps_in = atof(argv[++a]); }
        else if (!strcmp(argv[a], "-E0") && a + 1 < argc) { P.E0_init = atof(argv[++a]); }
        else if (!strcmp(argv[a], "-sigma") && a + 1 < argc) { P.sigma_eps = atof(argv[++a]); }
        else if (!strcmp(argv[a], "-dt") && a + 1 < argc) { P.dt = atof(argv[++a]); }
        else if (!strcmp(argv[a], "-steps") && a + 1 < argc) { P.nsteps = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-diag") && a + 1 < argc) { P.diag_every = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-fl") && a + 1 < argc) { P.fl_every = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-nfl") && a + 1 < argc) { P.n_fl = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-fln0") && a + 1 < argc) { int n0 = atoi(argv[++a]); P.n_fl = n0 * n0 * n0; }
        else if (!strcmp(argv[a], "-flM") && a + 1 < argc) { P.fl_M = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-flord") && a + 1 < argc) { P.fl_ord = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-flmode") && a + 1 < argc) { P.fl_mode = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-flup") && a + 1 < argc) { P.fl_up = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-flbudget") && a + 1 < argc) { P.fl_budget = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-flall") && a + 1 < argc) { P.fl_all = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-kcut") && a + 1 < argc) { P.k_cut_low = atof(argv[++a]); }
        else if (!strcmp(argv[a], "-force") && a + 1 < argc) { P.force_mode = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-kinst") && a + 1 < argc) { P.k_inst = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-init") && a + 1 < argc) { P.init_mode = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-seed") && a + 1 < argc) { P.seed = (unsigned int)atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-out") && a + 1 < argc) { strncpy(P.out_prefix, argv[++a], 255); }
        else if (!strcmp(argv[a], "-load") && a + 1 < argc) { strncpy(P.load_path, argv[++a], 255); }
        else if (!strcmp(argv[a], "-save") && a + 1 < argc) { strncpy(P.save_path, argv[++a], 255); }
    }

    int nthreads = omp_get_max_threads();
    fftw_init_threads();
    fftw_plan_with_nthreads(nthreads);

    Solver S;
    init_solver(&S, P);
    update_integrating_factors(&S, P.dt);
    if (P.load_path[0]) load_state_flr(&S, P.load_path);
    else init_fields(&S);

    int Kp_max = P.Nx / 3;
    int Kz_max = P.Nz / 3;
    int Kfl_max = P.Nz / 2;

    char fname[300];
    snprintf(fname, sizeof(fname), "%s_ts.csv", P.out_prefix);
    FILE *fts = fopen(fname, "w");
    fprintf(fts, "step,t,E,Ep,Em,H,sigma_c,Dp,Dz,eps_inj,eps_H_inj,sum_TE,sum_TH,umax,bmax,Pi_p_mid,Pi_z_2,Pi_z_4,Pi_z_low_2,Pi_z_low_4,Pi_z_high_2,Pi_z_sweepB_2,Pi_z_sweepU_2\n");

    /* Time-averaged spectra and fluxes over second half of run */
    int navg = 0, navg_fl = 0;
    double *Ep_avg = calloc(Kp_max + 1, sizeof(double));
    double *Em_avg = calloc(Kp_max + 1, sizeof(double));
    double *Pip_avg = calloc(Kp_max + 1, sizeof(double));
    double *Pip_p_avg = calloc(Kp_max + 1, sizeof(double));
    double *Pip_m_avg = calloc(Kp_max + 1, sizeof(double));
    double *PiHp_avg = calloc(Kp_max + 1, sizeof(double));

    double *Ez_avg = calloc(Kz_max + 1, sizeof(double));
    double *Ez_low_avg = calloc(Kz_max + 1, sizeof(double));
    double *Piz_avg = calloc(Kz_max + 1, sizeof(double));
    double *Piz_p_avg = calloc(Kz_max + 1, sizeof(double));
    double *Piz_m_avg = calloc(Kz_max + 1, sizeof(double));
    double *PiHz_avg = calloc(Kz_max + 1, sizeof(double));
    double *Piz_low_avg = calloc(Kz_max + 1, sizeof(double));
    double *Piz_high_avg = calloc(Kz_max + 1, sizeof(double));
    double *Piz_sweepAll_avg = calloc(Kz_max + 1, sizeof(double));
    double *Piz_sweepB_avg = calloc(Kz_max + 1, sizeof(double));
    double *Piz_sweepU_avg = calloc(Kz_max + 1, sizeof(double));
    double *Dz_shell_avg = calloc(Kz_max + 1, sizeof(double));
    double *Dp_in_kz_avg = calloc(Kz_max + 1, sizeof(double));

    double *Efl_avg = calloc(Kfl_max + 1, sizeof(double));
    double *Tfl_avg = calloc(Kfl_max + 1, sizeof(double));
    double *Pifl_avg = calloc(Kfl_max + 1, sizeof(double));

    /* 2D spectrum & transfer accumulator */
    double *E2d_avg = calloc((size_t)(Kp_max + 1) * (Kz_max + 1), sizeof(double));
    double *T2d_avg = calloc((size_t)(Kp_max + 1) * (Kz_max + 1), sizeof(double));

    int use_fl_budget = (P.fl_every > 0 && P.fl_mode == 2 && P.fl_budget && P.nsteps > 0);
    FlrFlBudget flB;
    if (use_fl_budget) init_flr_flbudget(&flB, &S, Kfl_max);
    int fl_start = P.fl_all ? 0 : (P.nsteps / 2);

    double t0_wall = omp_get_wtime();

    for (int step = 0; step <= P.nsteps; step++) {
        double t = step * P.dt;
        if (step % P.diag_every == 0) {
            double umax = 0.0, bmax = 0.0;
            /* Pure nonlinear RHS (no forcing) for exact transfer diagnostics */
            compute_rhs(&S, S.Tp, S.Tm, S.k1p, S.k1m, 0, 0.0, 0, &umax, &bmax);

            /* Sweeping decompositions: q_perp <= 2 (forcing-scale large eddies) */
            compute_rhs(&S, S.Tp, S.Tm, S.k2p, S.k2m, 0, 2.1, 1, NULL, NULL); /* both phi&psi <= 2 */
            compute_rhs(&S, S.Tp, S.Tm, S.k3p, S.k3m, 0, 2.1, 2, NULL, NULL); /* pure B-line wandering <= 2 */
            compute_rhs(&S, S.Tp, S.Tm, S.k4p, S.k4m, 0, 2.1, 3, NULL, NULL); /* pure u sweeping <= 2 */

            double E = 0, Ep = 0, Em = 0, H = 0, Dp = 0, Dz = 0, sum_TE = 0, sum_TH = 0;
            double *Tp_sh = calloc(Kp_max + 1, sizeof(double));
            double *Tp_p_sh = calloc(Kp_max + 1, sizeof(double));
            double *Tp_m_sh = calloc(Kp_max + 1, sizeof(double));
            double *THp_sh = calloc(Kp_max + 1, sizeof(double));
            double *Ep_sh = calloc(Kp_max + 1, sizeof(double));
            double *Em_sh = calloc(Kp_max + 1, sizeof(double));

            double *Tz_sh = calloc(Kz_max + 1, sizeof(double));
            double *Tz_p_sh = calloc(Kz_max + 1, sizeof(double));
            double *Tz_m_sh = calloc(Kz_max + 1, sizeof(double));
            double *THz_sh = calloc(Kz_max + 1, sizeof(double));
            double *Tz_low_sh = calloc(Kz_max + 1, sizeof(double));
            double *Tz_high_sh = calloc(Kz_max + 1, sizeof(double));
            double *Tz_swAll_sh = calloc(Kz_max + 1, sizeof(double));
            double *Tz_swB_sh = calloc(Kz_max + 1, sizeof(double));
            double *Tz_swU_sh = calloc(Kz_max + 1, sizeof(double));
            double *Ez_sh = calloc(Kz_max + 1, sizeof(double));
            double *Ez_low_sh = calloc(Kz_max + 1, sizeof(double));
            double *Dz_sh = calloc(Kz_max + 1, sizeof(double));
            double *Dpz_sh = calloc(Kz_max + 1, sizeof(double));

            double kcut2 = P.k_cut_low * P.k_cut_low;
            int in_avg = (step >= P.nsteps / 2);

            for (int i = 0; i < P.Nx; i++) {
                for (int j = 0; j < P.Ny; j++) {
                    for (int k = 0; k < S.P.Nzc; k++) {
                        size_t idx = ((size_t)i * P.Ny + j) * S.P.Nzc + k;
                        if (!S.mask[idx]) continue;
                        double w = (k == 0 || k == P.Nz / 2) ? 1.0 : 2.0;
                        double kp2 = S.kp2_arr[idx];
                        double kp = sqrt(kp2);
                        int ip = (int)floor(kp + 0.5);
                        if (ip > Kp_max) ip = Kp_max;
                        int iz = k;
                        if (iz > Kz_max) iz = Kz_max;

                        double vph = S.vph_arr[idx];
                        cplx tp = S.Tp[idx], tm = S.Tm[idx];
                        double ep_k = 0.25 * w * kp2 * (creal(tp)*creal(tp) + cimag(tp)*cimag(tp));
                        double em_k = 0.25 * w * kp2 * (creal(tm)*creal(tm) + cimag(tm)*cimag(tm));
                        double e_k = ep_k + em_k;
                        double h_k = (ep_k - em_k) / vph;

                        double dp_k = 2.0 * P.nu_perp * pow(kp2, P.hyper_p) * e_k;
                        double dz_k = 2.0 * P.nu_z * pow((double)(k * k), P.hyper_z) * e_k;

                        double tep = 0.5 * w * kp2 * (creal(tp)*creal(S.k1p[idx]) + cimag(tp)*cimag(S.k1p[idx]));
                        double tem = 0.5 * w * kp2 * (creal(tm)*creal(S.k1m[idx]) + cimag(tm)*cimag(S.k1m[idx]));
                        double te = tep + tem;
                        double th = (tep - tem) / vph;

                        double te_swAll = 0.5 * w * kp2 * (creal(tp)*creal(S.k2p[idx]) + cimag(tp)*cimag(S.k2p[idx])
                                                         + creal(tm)*creal(S.k2m[idx]) + cimag(tm)*cimag(S.k2m[idx]));
                        double te_swB   = 0.5 * w * kp2 * (creal(tp)*creal(S.k3p[idx]) + cimag(tp)*cimag(S.k3p[idx])
                                                         + creal(tm)*creal(S.k3m[idx]) + cimag(tm)*cimag(S.k3m[idx]));
                        double te_swU   = 0.5 * w * kp2 * (creal(tp)*creal(S.k4p[idx]) + cimag(tp)*cimag(S.k4p[idx])
                                                         + creal(tm)*creal(S.k4m[idx]) + cimag(tm)*cimag(S.k4m[idx]));

                        E += e_k; Ep += ep_k; Em += em_k; H += h_k;
                        Dp += dp_k; Dz += dz_k;
                        sum_TE += te; sum_TH += th;

                        Ep_sh[ip] += ep_k; Em_sh[ip] += em_k;
                        Tp_sh[ip] += te; Tp_p_sh[ip] += tep; Tp_m_sh[ip] += tem; THp_sh[ip] += th;

                        Ez_sh[iz] += e_k;
                        Dz_sh[iz] += dz_k;
                        Dpz_sh[iz] += dp_k;
                        Tz_sh[iz] += te; Tz_p_sh[iz] += tep; Tz_m_sh[iz] += tem; THz_sh[iz] += th;
                        Tz_swAll_sh[iz] += te_swAll;
                        Tz_swB_sh[iz]   += te_swB;
                        Tz_swU_sh[iz]   += te_swU;

                        if (kp2 <= kcut2) {
                            Tz_low_sh[iz] += te;
                            Ez_low_sh[iz] += e_k;
                        } else {
                            Tz_high_sh[iz] += te;
                        }
                        if (in_avg) {
                            E2d_avg[(size_t)ip * (Kz_max + 1) + iz] += e_k;
                            T2d_avg[(size_t)ip * (Kz_max + 1) + iz] += te;
                        }
                    }
                }
            }

            /* Cumulative fluxes: Pi(K) = -sum_{k<=K} T(k) = +sum_{k>K} T(k) */
            double *Pip = calloc(Kp_max + 1, sizeof(double));
            double *Piz = calloc(Kz_max + 1, sizeof(double));
            double *Piz_low = calloc(Kz_max + 1, sizeof(double));
            double *Piz_high = calloc(Kz_max + 1, sizeof(double));
            double *Piz_swB = calloc(Kz_max + 1, sizeof(double));
            double *Piz_swU = calloc(Kz_max + 1, sizeof(double));

            double c = 0, cp = 0, cm = 0, ch = 0;
            for (int ip = 0; ip <= Kp_max; ip++) {
                c += Tp_sh[ip]; cp += Tp_p_sh[ip]; cm += Tp_m_sh[ip]; ch += THp_sh[ip];
                Pip[ip] = -c;
                if (in_avg) {
                    Ep_avg[ip] += Ep_sh[ip]; Em_avg[ip] += Em_sh[ip];
                    Pip_avg[ip] += -c; Pip_p_avg[ip] += -cp; Pip_m_avg[ip] += -cm; PiHp_avg[ip] += -ch;
                }
            }
            /* Note: for low-k_perp and high-k_perp subsets, the subset integral of T_E is NOT zero
             * (because energy also crosses the cylinder k_perp = k_cut!).
             * Define Pi_z^{low}(K_z) = +sum_{k_z > K_z} sum_{k_perp <= k_cut} T_E(k_perp, k_z)
             * and    Pi_z^{high}(K_z) = +sum_{k_z > K_z} sum_{k_perp > k_cut} T_E(k_perp, k_z),
             * so Pi_z^{low}(K_z) + Pi_z^{high}(K_z) == Pi_z(K_z) IDENTICALLY for all K_z! */
            double r_tot = 0, r_p = 0, r_m = 0, r_h = 0, r_low = 0, r_high = 0, r_swA = 0, r_swB = 0, r_swU = 0;
            for (int iz = Kz_max; iz >= 0; iz--) {
                Piz[iz] = r_tot;
                Piz_low[iz] = r_low;
                Piz_high[iz] = r_high;
                Piz_swB[iz] = r_swB;
                Piz_swU[iz] = r_swU;
                if (in_avg) {
                    Ez_avg[iz] += Ez_sh[iz];
                    Ez_low_avg[iz] += Ez_low_sh[iz];
                    Dz_shell_avg[iz] += Dz_sh[iz];
                    Dp_in_kz_avg[iz] += Dpz_sh[iz];
                    Piz_avg[iz] += r_tot;
                    Piz_p_avg[iz] += r_p;
                    Piz_m_avg[iz] += r_m;
                    PiHz_avg[iz] += r_h;
                    Piz_low_avg[iz] += r_low;
                    Piz_high_avg[iz] += r_high;
                    Piz_sweepAll_avg[iz] += r_swA;
                    Piz_sweepB_avg[iz] += r_swB;
                    Piz_sweepU_avg[iz] += r_swU;
                }
                r_tot  += Tz_sh[iz];
                r_p    += Tz_p_sh[iz];
                r_m    += Tz_m_sh[iz];
                r_h    += THz_sh[iz];
                r_low  += Tz_low_sh[iz];
                r_high += Tz_high_sh[iz];
                r_swA  += Tz_swAll_sh[iz];
                r_swB  += Tz_swB_sh[iz];
                r_swU  += Tz_swU_sh[iz];
            }
            if (in_avg) navg++;

            /* Compute exact injection rates for audit */
            double eps_inj = P.force_mode ? P.eps_in : 0.0;
            double eps_H_inj = P.force_mode ? (P.sigma_eps * P.eps_in) : 0.0;
            int kmid = (Kp_max / 3 > 2) ? Kp_max / 3 : 2;
            int iz2 = (2 <= Kz_max) ? 2 : Kz_max;
            int iz4 = (4 <= Kz_max) ? 4 : Kz_max;

            fprintf(fts, "%d,%.6f,%.10e,%.10e,%.10e,%.10e,%.8f,%.10e,%.10e,%.10e,%.10e,%.3e,%.3e,%.6f,%.6f,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e\n",
                    step, t, E, Ep, Em, H, (E > 0 ? H / E : 0.0), Dp, Dz, eps_inj, eps_H_inj,
                    sum_TE, sum_TH, umax, bmax,
                    Pip[kmid], Piz[iz2], Piz[iz4], Piz_low[iz2], Piz_low[iz4], Piz_high[iz2], Piz_swB[iz2], Piz_swU[iz2]);
            fflush(fts);

            if (P.fl_every > 0 && !use_fl_budget && step >= P.nsteps / 2 && step % P.fl_every == 0) {
                double *efl = calloc(Kfl_max + 1, sizeof(double));
                double *tfl = calloc(Kfl_max + 1, sizeof(double));
                double *pifl = calloc(Kfl_max + 1, sizeof(double));
                compute_fieldline_diagnostics(&S, S.k1p, S.k1m, Kfl_max, efl, tfl, pifl);
                for (int k = 0; k <= Kfl_max; k++) {
                    Efl_avg[k] += efl[k];
                    Tfl_avg[k] += tfl[k];
                    Pifl_avg[k] += pifl[k];
                }
                navg_fl++;
                free(efl); free(tfl); free(pifl);
            }

            if (P.init_mode == 1) {
                /* Print phase of single wave at (2,1,2) for exact dispersion check */
                size_t idw = ((size_t)2 * P.Ny + 1) * S.P.Nzc + 2;
                printf("WAVE t=%.6f vph=%.12f Tp=(%.10e,%.10e) Tm=(%.10e,%.10e)\n",
                       t, S.vph_arr[idw], creal(S.Tp[idw]), cimag(S.Tp[idw]), creal(S.Tm[idw]), cimag(S.Tm[idw]));
            }

            free(Tp_sh); free(Tp_p_sh); free(Tp_m_sh); free(THp_sh); free(Ep_sh); free(Em_sh);
            free(Tz_sh); free(Tz_p_sh); free(Tz_m_sh); free(THz_sh); free(Tz_low_sh); free(Tz_high_sh);
            free(Tz_swAll_sh); free(Tz_swB_sh); free(Tz_swU_sh); free(Ez_sh); free(Ez_low_sh);
            free(Dz_sh); free(Dpz_sh);
            free(Pip); free(Piz); free(Piz_low); free(Piz_high); free(Piz_swB); free(Piz_swU);
        }

        if (use_fl_budget && step >= fl_start && ((step - fl_start) % P.fl_every == 0)) {
            sample_flr_flbudget(&S, &flB, P.fl_every * P.dt);
        }

        if (step < P.nsteps) {
            double um = 0, bm = 0;
            step_ifrk4(&S, P.dt, &um, &bm);
        }
    }
    fclose(fts);

    /* Write time-averaged perpendicular spectrum/flux */
    if (navg > 0) {
        double inv = 1.0 / (double)navg;
        snprintf(fname, sizeof(fname), "%s_perp.csv", P.out_prefix);
        FILE *fp = fopen(fname, "w");
        fprintf(fp, "k_perp,Ep,Em,E,Pi_perp,Pi_perp_p,Pi_perp_m,Pi_H_perp\n");
        for (int ip = 1; ip <= Kp_max; ip++) {
            fprintf(fp, "%d,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e\n",
                    ip, Ep_avg[ip]*inv, Em_avg[ip]*inv, (Ep_avg[ip]+Em_avg[ip])*inv,
                    Pip_avg[ip]*inv, Pip_p_avg[ip]*inv, Pip_m_avg[ip]*inv, PiHp_avg[ip]*inv);
        }
        fclose(fp);

        snprintf(fname, sizeof(fname), "%s_par.csv", P.out_prefix);
        FILE *fz = fopen(fname, "w");
        if (use_fl_budget && flB.nblocks > 0) {
            double invT = 1.0 / flB.T_span;
            double *Ttot_b = calloc(Kfl_max + 1, sizeof(double));
            double *Pitot_b = calloc(Kfl_max + 1, sizeof(double));
            double *Piquad_b = calloc(Kfl_max + 1, sizeof(double));
            double *Pilin_b = calloc(Kfl_max + 1, sizeof(double));
            double *Pigeom_b = calloc(Kfl_max + 1, sizeof(double));
            double *Pibud_b = calloc(Kfl_max + 1, sizeof(double));
            double *Dgt_b = calloc(Kfl_max + 1, sizeof(double));
            for (int iz = 0; iz <= Kfl_max; iz++) Ttot_b[iz] = (flB.Tq_int[iz] + flB.Tl_int[iz] + flB.Tg_int[iz]) * invT;
            double rt=0, rq=0, rl=0, rg=0, rb=0, rd=0;
            for (int iz = Kfl_max; iz >= 0; iz--) {
                Pitot_b[iz] = rt; Piquad_b[iz] = rq; Pilin_b[iz] = rl; Pigeom_b[iz] = rg; Pibud_b[iz] = rb; Dgt_b[iz] = rd;
                rt += Ttot_b[iz];
                rq += flB.Tq_int[iz] * invT;
                rl += flB.Tl_int[iz] * invT;
                rg += flB.Tg_int[iz] * invT;
                double dEdt_k = (flB.E_cur[iz] - flB.E_start[iz]) * invT;
                rb += dEdt_k + flB.D_int[iz] * invT - flB.F_int[iz] * invT;
                rd += flB.D_int[iz] * invT;
            }
            fprintf(fz, "k_z,Ez,Ez_low,Pi_z,Pi_z_p,Pi_z_m,Pi_H_z,Pi_z_low,Pi_z_high,Pi_z_swAll,Pi_z_swB,Pi_z_swU,Dz_shell,Dp_in_kz,E_fl,T_fl,Pi_fl,T_fl_quad,T_fl_lin,T_fl_geom,F_fl,D_fl,dE_fl_dt,Eul_fl,res_fl,Pi_fl_quad,Pi_fl_lin,Pi_fl_geom,Pi_fl_bud,D_fl_gt\n");
            for (int iz = 0; iz <= Kfl_max; iz++) {
                double z_ez = (iz <= Kz_max) ? Ez_avg[iz]*inv : 0.0;
                double z_ezl = (iz <= Kz_max) ? Ez_low_avg[iz]*inv : 0.0;
                double z_pz = (iz <= Kz_max) ? Piz_avg[iz]*inv : 0.0;
                double z_pzp = (iz <= Kz_max) ? Piz_p_avg[iz]*inv : 0.0;
                double z_pzm = (iz <= Kz_max) ? Piz_m_avg[iz]*inv : 0.0;
                double z_phz = (iz <= Kz_max) ? PiHz_avg[iz]*inv : 0.0;
                double z_pzl = (iz <= Kz_max) ? Piz_low_avg[iz]*inv : 0.0;
                double z_pzh = (iz <= Kz_max) ? Piz_high_avg[iz]*inv : 0.0;
                double z_swa = (iz <= Kz_max) ? Piz_sweepAll_avg[iz]*inv : 0.0;
                double z_swb = (iz <= Kz_max) ? Piz_sweepB_avg[iz]*inv : 0.0;
                double z_swu = (iz <= Kz_max) ? Piz_sweepU_avg[iz]*inv : 0.0;
                double z_dz = (iz <= Kz_max) ? Dz_shell_avg[iz]*inv : 0.0;
                double z_dp = (iz <= Kz_max) ? Dp_in_kz_avg[iz]*inv : 0.0;
                double efl_k = flB.E_int[iz] * invT;
                double tq_k  = flB.Tq_int[iz] * invT;
                double tl_k  = flB.Tl_int[iz] * invT;
                double tg_k  = flB.Tg_int[iz] * invT;
                double f_k   = flB.F_int[iz] * invT;
                double d_k   = flB.D_int[iz] * invT;
                double dEdt_k = (flB.E_cur[iz] - flB.E_start[iz]) * invT;
                double eul_k = flB.Eul_int[iz] * invT;
                double res_k = dEdt_k - (Ttot_b[iz] + f_k - d_k);
                fprintf(fz, "%d,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e\n",
                        iz, z_ez, z_ezl, z_pz, z_pzp, z_pzm, z_phz, z_pzl, z_pzh, z_swa, z_swb, z_swu, z_dz, z_dp,
                        efl_k, Ttot_b[iz], Pitot_b[iz], tq_k, tl_k, tg_k, f_k, d_k, dEdt_k, eul_k, res_k,
                        Piquad_b[iz], Pilin_b[iz], Pigeom_b[iz], Pibud_b[iz], Dgt_b[iz]);
            }
            free(Ttot_b); free(Pitot_b); free(Piquad_b); free(Pilin_b); free(Pigeom_b); free(Pibud_b); free(Dgt_b);
            navg_fl = flB.nblocks;
        } else {
            fprintf(fz, "k_z,Ez,Ez_low,Pi_z,Pi_z_p,Pi_z_m,Pi_H_z,Pi_z_low,Pi_z_high,Pi_z_swAll,Pi_z_swB,Pi_z_swU,Dz_shell,Dp_in_kz,E_fl,T_fl,Pi_fl\n");
            double inv_fl = (navg_fl > 0) ? (1.0 / (double)navg_fl) : 0.0;
            for (int iz = 0; iz <= Kfl_max; iz++) {
                double z_ez = (iz <= Kz_max) ? Ez_avg[iz]*inv : 0.0;
                double z_ezl = (iz <= Kz_max) ? Ez_low_avg[iz]*inv : 0.0;
                double z_pz = (iz <= Kz_max) ? Piz_avg[iz]*inv : 0.0;
                double z_pzp = (iz <= Kz_max) ? Piz_p_avg[iz]*inv : 0.0;
                double z_pzm = (iz <= Kz_max) ? Piz_m_avg[iz]*inv : 0.0;
                double z_phz = (iz <= Kz_max) ? PiHz_avg[iz]*inv : 0.0;
                double z_pzl = (iz <= Kz_max) ? Piz_low_avg[iz]*inv : 0.0;
                double z_pzh = (iz <= Kz_max) ? Piz_high_avg[iz]*inv : 0.0;
                double z_swa = (iz <= Kz_max) ? Piz_sweepAll_avg[iz]*inv : 0.0;
                double z_swb = (iz <= Kz_max) ? Piz_sweepB_avg[iz]*inv : 0.0;
                double z_swu = (iz <= Kz_max) ? Piz_sweepU_avg[iz]*inv : 0.0;
                double z_dz = (iz <= Kz_max) ? Dz_shell_avg[iz]*inv : 0.0;
                double z_dp = (iz <= Kz_max) ? Dp_in_kz_avg[iz]*inv : 0.0;
                fprintf(fz, "%d,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e\n",
                        iz, z_ez, z_ezl, z_pz, z_pzp, z_pzm, z_phz, z_pzl, z_pzh, z_swa, z_swb, z_swu, z_dz, z_dp,
                        Efl_avg[iz]*inv_fl, Tfl_avg[iz]*inv_fl, Pifl_avg[iz]*inv_fl);
            }
        }
        fclose(fz);

        snprintf(fname, sizeof(fname), "%s_2d.csv", P.out_prefix);
        FILE *f2 = fopen(fname, "w");
        fprintf(f2, "k_perp,k_z,E2d,T2d\n");
        for (int ip = 1; ip <= Kp_max; ip++) {
            for (int iz = 0; iz <= Kz_max; iz++) {
                size_t id = (size_t)ip * (Kz_max + 1) + iz;
                fprintf(f2, "%d,%d,%.8e,%.8e\n", ip, iz, E2d_avg[id]*inv, T2d_avg[id]*inv);
            }
        }
        fclose(f2);
    }

    if (P.save_path[0]) save_state_flr(&S, P.save_path);
    double elapsed = omp_get_wtime() - t0_wall;
    printf("DONE %s: N=%dx%dx%d rho_i=%.4f sigma=%.3f steps=%d navg=%d navg_fl=%d wall=%.2fs (threads=%d)\n",
           P.out_prefix, P.Nx, P.Ny, P.Nz, P.rho_i, P.sigma_eps, P.nsteps, navg, navg_fl, elapsed, nthreads);

    fftw_cleanup_threads();
    return 0;
}
