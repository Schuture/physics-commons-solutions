/*
 * mhd_core.c — 3D incompressible super-comoving pseudospectral MHD core
 * using OpenMP + runtime-loaded libfftw3_omp.so.3 (no fftw3.h needed).
 *
 * Equations (dimensionless super-comoving time tau, box [0, 2*pi)^3):
 *   d u / d tau + gamma(tau) u + nu k^2 u = P[ u x omega + j x b ]
 *   d b / d tau + eta k^2 b               = i k x (u x b)
 *   div u = 0,  div b = 0,  2/3 spherical dealiasing (|k| < N/3).
 *
 * Time integration: ETD-RK2 (exact for arbitrary stiff photon drag gamma(tau)
 * and exact for linear viscosity/resistivity nu k^2, eta k^2).
 */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <math.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef double fftw_complex_d[2];
typedef void *(*fn_plan_r2c_t)(int, int, int, double *, fftw_complex_d *, unsigned);
typedef void *(*fn_plan_c2r_t)(int, int, int, fftw_complex_d *, double *, unsigned);
typedef void (*fn_execute_t)(void *);
typedef void (*fn_destroy_t)(void *);
typedef int (*fn_init_threads_t)(void);
typedef void (*fn_plan_nthreads_t)(int);
typedef void (*fn_execute_r2c_t)(void *, double *, fftw_complex_d *);
typedef void (*fn_execute_c2r_t)(void *, fftw_complex_d *, double *);

static void *fftw_handle = NULL;
static fn_plan_r2c_t p_plan_r2c = NULL;
static fn_plan_c2r_t p_plan_c2r = NULL;
static fn_execute_r2c_t p_exec_r2c = NULL;
static fn_execute_c2r_t p_exec_c2r = NULL;
static fn_destroy_t p_destroy = NULL;
static fn_init_threads_t p_init_threads = NULL;
static fn_plan_nthreads_t p_plan_nthreads = NULL;

static int load_fftw(int nthreads) {
    if (!fftw_handle) {
        fftw_handle = dlopen("/lib/x86_64-linux-gnu/libfftw3_omp.so.3", RTLD_NOW | RTLD_GLOBAL);
        if (!fftw_handle) {
            fprintf(stderr, "dlopen libfftw3_omp.so.3 failed: %s\n", dlerror());
            return -1;
        }
        void *base = dlopen("/lib/x86_64-linux-gnu/libfftw3.so.3", RTLD_NOW | RTLD_GLOBAL);
        if (!base) {
            fprintf(stderr, "dlopen libfftw3.so.3 failed: %s\n", dlerror());
            return -1;
        }
        p_init_threads = (fn_init_threads_t)dlsym(fftw_handle, "fftw_init_threads");
        p_plan_nthreads = (fn_plan_nthreads_t)dlsym(fftw_handle, "fftw_plan_with_nthreads");
        p_plan_r2c = (fn_plan_r2c_t)dlsym(base, "fftw_plan_dft_r2c_3d");
        p_plan_c2r = (fn_plan_c2r_t)dlsym(base, "fftw_plan_dft_c2r_3d");
        p_exec_r2c = (fn_execute_r2c_t)dlsym(base, "fftw_execute_dft_r2c");
        p_exec_c2r = (fn_execute_c2r_t)dlsym(base, "fftw_execute_dft_c2r");
        p_destroy = (fn_destroy_t)dlsym(base, "fftw_destroy_plan");
        if (!p_init_threads || !p_plan_nthreads || !p_plan_r2c || !p_plan_c2r ||
            !p_exec_r2c || !p_exec_c2r || !p_destroy) {
            fprintf(stderr, "dlsym failed for FFTW3 symbols\n");
            return -2;
        }
        p_init_threads();
    }
    p_plan_nthreads(nthreads);
    omp_set_num_threads(nthreads);
    return 0;
}

typedef struct {
    int N;
    int Nz;      /* N/2 + 1 */
    size_t nr;   /* N^3 */
    size_t nc;   /* N * N * (N/2+1) */
    double inv_nr;
    double kcut; /* dealias cutoff */
    int nthreads;
    void *plan_r2c;
    void *plan_c2r;

    /* Scratch real-space fields (12 for u,w,b,j; reuse first 6 for fu,e) */
    double *ru[3], *rw[3], *rb[3], *rj[3];
    /* Scratch complex fields */
    fftw_complex_d *ck[3];   /* curl scratch */
    fftw_complex_d *cnu[3], *cnb[3];
    fftw_complex_d *cnu1[3], *cnb1[3];
    fftw_complex_d *cu_s[3], *cb_s[3];
    /* Mode weights for r2c sums (1 for kz=0 or kz=N/2, 2 otherwise) */
    double *wmode;
    double *k2;
    uint8_t *mask;
} MhdCtx;

static inline double phi1(double x) {
    /* (exp(x) - 1) / x, stable for x <= 0 */
    if (fabs(x) < 1e-4) {
        return 1.0 + x * (0.5 + x * (1.0/6.0 + x * (1.0/24.0 + x / 120.0)));
    }
    return expm1(x) / x;
}

static inline double phi2(double x) {
    /* (exp(x) - 1 - x) / x^2, stable for x <= 0 */
    if (fabs(x) < 1e-3) {
        return 0.5 + x * (1.0/6.0 + x * (1.0/24.0 + x * (1.0/120.0 + x / 720.0)));
    }
    return (expm1(x) - x) / (x * x);
}

static inline int kidx(int i, int N) {
    return (i <= N / 2) ? i : (i - N);
}

static void *aligned_alloc_zero(size_t nbytes) {
    void *p = NULL;
    if (posix_memalign(&p, 64, nbytes) != 0) return NULL;
    memset(p, 0, nbytes);
    return p;
}

void *mhd_create(int N, int nthreads, int measure_flag) {
    if (load_fftw(nthreads) != 0) return NULL;
    MhdCtx *ctx = (MhdCtx *)calloc(1, sizeof(MhdCtx));
    if (!ctx) return NULL;
    ctx->N = N;
    ctx->Nz = N / 2 + 1;
    ctx->nr = (size_t)N * (size_t)N * (size_t)N;
    ctx->nc = (size_t)N * (size_t)N * (size_t)ctx->Nz;
    ctx->inv_nr = 1.0 / (double)ctx->nr;
    ctx->kcut = (double)N / 3.0;
    ctx->nthreads = nthreads;

    for (int d = 0; d < 3; d++) {
        ctx->ru[d] = (double *)aligned_alloc_zero(ctx->nr * sizeof(double));
        ctx->rw[d] = (double *)aligned_alloc_zero(ctx->nr * sizeof(double));
        ctx->rb[d] = (double *)aligned_alloc_zero(ctx->nr * sizeof(double));
        ctx->rj[d] = (double *)aligned_alloc_zero(ctx->nr * sizeof(double));
        ctx->ck[d] = (fftw_complex_d *)aligned_alloc_zero(ctx->nc * sizeof(fftw_complex_d));
        ctx->cnu[d] = (fftw_complex_d *)aligned_alloc_zero(ctx->nc * sizeof(fftw_complex_d));
        ctx->cnb[d] = (fftw_complex_d *)aligned_alloc_zero(ctx->nc * sizeof(fftw_complex_d));
        ctx->cnu1[d] = (fftw_complex_d *)aligned_alloc_zero(ctx->nc * sizeof(fftw_complex_d));
        ctx->cnb1[d] = (fftw_complex_d *)aligned_alloc_zero(ctx->nc * sizeof(fftw_complex_d));
        ctx->cu_s[d] = (fftw_complex_d *)aligned_alloc_zero(ctx->nc * sizeof(fftw_complex_d));
        ctx->cb_s[d] = (fftw_complex_d *)aligned_alloc_zero(ctx->nc * sizeof(fftw_complex_d));
    }
    ctx->wmode = (double *)aligned_alloc_zero(ctx->nc * sizeof(double));
    ctx->k2 = (double *)aligned_alloc_zero(ctx->nc * sizeof(double));
    ctx->mask = (uint8_t *)aligned_alloc_zero(ctx->nc * sizeof(uint8_t));

    /* FFTW_ESTIMATE = 64, FFTW_MEASURE = 0 */
    unsigned flags = measure_flag ? 0u : 64u;
    ctx->plan_r2c = p_plan_r2c(N, N, N, ctx->ru[0], ctx->ck[0], flags);
    ctx->plan_c2r = p_plan_c2r(N, N, N, ctx->ck[0], ctx->ru[0], flags);
    if (!ctx->plan_r2c || !ctx->plan_c2r) {
        fprintf(stderr, "FFTW plan creation failed for N=%d\n", N);
        return NULL;
    }

    int Nz = ctx->Nz;
    double kcut2 = ctx->kcut * ctx->kcut;
    #pragma omp parallel for collapse(2)
    for (int ix = 0; ix < N; ix++) {
        for (int iy = 0; iy < N; iy++) {
            double kx = (double)kidx(ix, N);
            double ky = (double)kidx(iy, N);
            size_t base = ((size_t)ix * N + iy) * Nz;
            for (int iz = 0; iz < Nz; iz++) {
                double kz = (double)iz;
                double k2 = kx*kx + ky*ky + kz*kz;
                ctx->k2[base + iz] = k2;
                ctx->mask[base + iz] = (k2 > 0.0 && k2 < kcut2) ? 1 : 0;
                ctx->wmode[base + iz] = (iz == 0 || (N % 2 == 0 && iz == N / 2)) ? 1.0 : 2.0;
            }
        }
    }
    return ctx;
}

void mhd_destroy(void *ptr) {
    if (!ptr) return;
    MhdCtx *ctx = (MhdCtx *)ptr;
    if (ctx->plan_r2c) p_destroy(ctx->plan_r2c);
    if (ctx->plan_c2r) p_destroy(ctx->plan_c2r);
    for (int d = 0; d < 3; d++) {
        free(ctx->ru[d]); free(ctx->rw[d]); free(ctx->rb[d]); free(ctx->rj[d]);
        free(ctx->ck[d]); free(ctx->cnu[d]); free(ctx->cnb[d]);
        free(ctx->cnu1[d]); free(ctx->cnb1[d]);
        free(ctx->cu_s[d]); free(ctx->cb_s[d]);
    }
    free(ctx->wmode); free(ctx->k2); free(ctx->mask);
    free(ctx);
}

/* Compute curl in Fourier space: out = i k x inp (using ck as temp if needed; inp != out) */
static void compute_curl_and_c2r(MhdCtx *ctx,
                                 const fftw_complex_d *ix_arr,
                                 const fftw_complex_d *iy_arr,
                                 const fftw_complex_d *iz_arr,
                                 double *r0, double *r1, double *r2) {
    int N = ctx->N, Nz = ctx->Nz;
    /* Note: c2r destroys input, so copy/write into ck[d] */
    #pragma omp parallel for collapse(2)
    for (int ix = 0; ix < N; ix++) {
        for (int iy = 0; iy < N; iy++) {
            double kx = (double)kidx(ix, N);
            double ky = (double)kidx(iy, N);
            size_t base = ((size_t)ix * N + iy) * Nz;
            for (int iz = 0; iz < Nz; iz++) {
                size_t p = base + iz;
                if (!ctx->mask[p]) {
                    ctx->ck[0][p][0] = 0.0; ctx->ck[0][p][1] = 0.0;
                    ctx->ck[1][p][0] = 0.0; ctx->ck[1][p][1] = 0.0;
                    ctx->ck[2][p][0] = 0.0; ctx->ck[2][p][1] = 0.0;
                    continue;
                }
                double kz = (double)iz;
                /* i k x f: (i k x f)_x = i (ky fz - kz fy) = (-ky fz_im + kz fy_im, ky fz_re - kz fy_re) */
                double fxr = ix_arr[p][0], fxi = ix_arr[p][1];
                double fyr = iy_arr[p][0], fyi = iy_arr[p][1];
                double fzr = iz_arr[p][0], fzi = iz_arr[p][1];
                ctx->ck[0][p][0] = -(ky * fzi - kz * fyi);
                ctx->ck[0][p][1] =  (ky * fzr - kz * fyr);
                ctx->ck[1][p][0] = -(kz * fxi - kx * fzi);
                ctx->ck[1][p][1] =  (kz * fxr - kx * fzr);
                ctx->ck[2][p][0] = -(kx * fyi - ky * fxi);
                ctx->ck[2][p][1] =  (kx * fyr - ky * fxr);
            }
        }
    }
    p_exec_c2r(ctx->plan_c2r, ctx->ck[0], r0);
    p_exec_c2r(ctx->plan_c2r, ctx->ck[1], r1);
    p_exec_c2r(ctx->plan_c2r, ctx->ck[2], r2);
}

static void copy_and_c2r(MhdCtx *ctx,
                         const fftw_complex_d *ix_arr,
                         const fftw_complex_d *iy_arr,
                         const fftw_complex_d *iz_arr,
                         double *r0, double *r1, double *r2) {
    size_t nc = ctx->nc;
    #pragma omp parallel for
    for (size_t p = 0; p < nc; p++) {
        if (ctx->mask[p]) {
            ctx->ck[0][p][0] = ix_arr[p][0]; ctx->ck[0][p][1] = ix_arr[p][1];
            ctx->ck[1][p][0] = iy_arr[p][0]; ctx->ck[1][p][1] = iy_arr[p][1];
            ctx->ck[2][p][0] = iz_arr[p][0]; ctx->ck[2][p][1] = iz_arr[p][1];
        } else {
            ctx->ck[0][p][0] = 0.0; ctx->ck[0][p][1] = 0.0;
            ctx->ck[1][p][0] = 0.0; ctx->ck[1][p][1] = 0.0;
            ctx->ck[2][p][0] = 0.0; ctx->ck[2][p][1] = 0.0;
        }
    }
    p_exec_c2r(ctx->plan_c2r, ctx->ck[0], r0);
    p_exec_c2r(ctx->plan_c2r, ctx->ck[1], r1);
    p_exec_c2r(ctx->plan_c2r, ctx->ck[2], r2);
}

/* Evaluate nonlinear RHS: out_u = P[u x w + j x b], out_b = i k x (u x b)
 * Fourier normalization convention: u_hat = r2c(u) / N^3, so c2r(u_hat) = u!
 * Returns vmax = max_x (|u| + |b|). */
static double compute_rhs(MhdCtx *ctx,
                          const fftw_complex_d *ux, const fftw_complex_d *uy, const fftw_complex_d *uz,
                          const fftw_complex_d *bx, const fftw_complex_d *by, const fftw_complex_d *bz,
                          fftw_complex_d *nu_arr[3], fftw_complex_d *nb_arr[3],
                          double *umax_out, double *bmax_out) {
    copy_and_c2r(ctx, ux, uy, uz, ctx->ru[0], ctx->ru[1], ctx->ru[2]);
    compute_curl_and_c2r(ctx, ux, uy, uz, ctx->rw[0], ctx->rw[1], ctx->rw[2]);
    copy_and_c2r(ctx, bx, by, bz, ctx->rb[0], ctx->rb[1], ctx->rb[2]);
    compute_curl_and_c2r(ctx, bx, by, bz, ctx->rj[0], ctx->rj[1], ctx->rj[2]);

    size_t nr = ctx->nr;
    double inv_nr = ctx->inv_nr;
    double vmax = 0.0, umax = 0.0, bmax = 0.0;
    #pragma omp parallel for reduction(max:vmax,umax,bmax)
    for (size_t i = 0; i < nr; i++) {
        double u0 = ctx->ru[0][i], u1 = ctx->ru[1][i], u2 = ctx->ru[2][i];
        double w0 = ctx->rw[0][i], w1 = ctx->rw[1][i], w2 = ctx->rw[2][i];
        double b0 = ctx->rb[0][i], b1 = ctx->rb[1][i], b2 = ctx->rb[2][i];
        double j0 = ctx->rj[0][i], j1 = ctx->rj[1][i], j2 = ctx->rj[2][i];
        double um = sqrt(u0*u0 + u1*u1 + u2*u2);
        double bm = sqrt(b0*b0 + b1*b1 + b2*b2);
        if (um > umax) umax = um;
        if (bm > bmax) bmax = bm;
        if (um + bm > vmax) vmax = um + bm;
        /* f_u = u x w + j x b (overwrite ru) */
        double f0 = (u1*w2 - u2*w1) + (j1*b2 - j2*b1);
        double f1 = (u2*w0 - u0*w2) + (j2*b0 - j0*b2);
        double f2 = (u0*w1 - u1*w0) + (j0*b1 - j1*b0);
        /* e = u x b (overwrite rb) */
        double e0 = u1*b2 - u2*b1;
        double e1 = u2*b0 - u0*b2;
        double e2 = u0*b1 - u1*b0;
        ctx->ru[0][i] = f0 * inv_nr;
        ctx->ru[1][i] = f1 * inv_nr;
        ctx->ru[2][i] = f2 * inv_nr;
        ctx->rb[0][i] = e0 * inv_nr;
        ctx->rb[1][i] = e1 * inv_nr;
        ctx->rb[2][i] = e2 * inv_nr;
    }
    if (umax_out) *umax_out = umax;
    if (bmax_out) *bmax_out = bmax;

    p_exec_r2c(ctx->plan_r2c, ctx->ru[0], nu_arr[0]);
    p_exec_r2c(ctx->plan_r2c, ctx->ru[1], nu_arr[1]);
    p_exec_r2c(ctx->plan_r2c, ctx->ru[2], nu_arr[2]);
    p_exec_r2c(ctx->plan_r2c, ctx->rb[0], ctx->ck[0]);
    p_exec_r2c(ctx->plan_r2c, ctx->rb[1], ctx->ck[1]);
    p_exec_r2c(ctx->plan_r2c, ctx->rb[2], ctx->ck[2]);

    int N = ctx->N, Nz = ctx->Nz;
    #pragma omp parallel for collapse(2)
    for (int ix = 0; ix < N; ix++) {
        for (int iy = 0; iy < N; iy++) {
            double kx = (double)kidx(ix, N);
            double ky = (double)kidx(iy, N);
            size_t base = ((size_t)ix * N + iy) * Nz;
            for (int iz = 0; iz < Nz; iz++) {
                size_t p = base + iz;
                if (!ctx->mask[p]) {
                    for (int d = 0; d < 3; d++) {
                        nu_arr[d][p][0] = 0.0; nu_arr[d][p][1] = 0.0;
                        nb_arr[d][p][0] = 0.0; nb_arr[d][p][1] = 0.0;
                    }
                    continue;
                }
                double kz = (double)iz;
                double inv_k2 = 1.0 / ctx->k2[p];
                /* Project nu_arr: f - k (k . f) / k^2 */
                double f0r = nu_arr[0][p][0], f0i = nu_arr[0][p][1];
                double f1r = nu_arr[1][p][0], f1i = nu_arr[1][p][1];
                double f2r = nu_arr[2][p][0], f2i = nu_arr[2][p][1];
                double kfr = (kx*f0r + ky*f1r + kz*f2r) * inv_k2;
                double kfi = (kx*f0i + ky*f1i + kz*f2i) * inv_k2;
                nu_arr[0][p][0] = f0r - kx*kfr; nu_arr[0][p][1] = f0i - kx*kfi;
                nu_arr[1][p][0] = f1r - ky*kfr; nu_arr[1][p][1] = f1i - ky*kfi;
                nu_arr[2][p][0] = f2r - kz*kfr; nu_arr[2][p][1] = f2i - kz*kfi;
                /* nb_arr = i k x ck */
                double e0r = ctx->ck[0][p][0], e0i = ctx->ck[0][p][1];
                double e1r = ctx->ck[1][p][0], e1i = ctx->ck[1][p][1];
                double e2r = ctx->ck[2][p][0], e2i = ctx->ck[2][p][1];
                nb_arr[0][p][0] = -(ky*e2i - kz*e1i); nb_arr[0][p][1] =  (ky*e2r - kz*e1r);
                nb_arr[1][p][0] = -(kz*e0i - kx*e2i); nb_arr[1][p][1] =  (kz*e0r - kx*e2r);
                nb_arr[2][p][0] = -(kx*e1i - ky*e0i); nb_arr[2][p][1] =  (kx*e1r - ky*e0r);
            }
        }
    }
    return vmax;
}

static inline double k2_pow(double k2, int hyper_order) {
    if (hyper_order <= 1) return k2;
    if (hyper_order == 2) return k2 * k2;
    if (hyper_order == 3) return k2 * k2 * k2;
    return pow(k2, (double)hyper_order);
}

/* One ETD-RK2 step on u_hat[3], b_hat[3] with general hyperdiffusion order p >= 1:
 *   du/dtau + (gamma_avg + nu k^(2p)) u = P[u x w + j x b]
 *   db/dtau + eta k^(2p) b              = i k x (u x b). */
int mhd_step_etdrk2_hyper(void *ptr,
                          fftw_complex_d *ux, fftw_complex_d *uy, fftw_complex_d *uz,
                          fftw_complex_d *bx, fftw_complex_d *by, fftw_complex_d *bz,
                          double dt, double gamma_avg, double nu, double eta, int hyper_order,
                          double *vmax_out, double *umax_out, double *bmax_out) {
    MhdCtx *ctx = (MhdCtx *)ptr;
    size_t nc = ctx->nc;
    double vmax = compute_rhs(ctx, ux, uy, uz, bx, by, bz, ctx->cnu1, ctx->cnb1, umax_out, bmax_out);
    if (vmax_out) *vmax_out = vmax;

    fftw_complex_d *u_in[3] = {ux, uy, uz};
    fftw_complex_d *b_in[3] = {bx, by, bz};

    #pragma omp parallel for
    for (size_t p = 0; p < nc; p++) {
        if (!ctx->mask[p]) {
            for (int d = 0; d < 3; d++) {
                ctx->cu_s[d][p][0] = 0.0; ctx->cu_s[d][p][1] = 0.0;
                ctx->cb_s[d][p][0] = 0.0; ctx->cb_s[d][p][1] = 0.0;
            }
            continue;
        }
        double kp = k2_pow(ctx->k2[p], hyper_order);
        double lu = -(gamma_avg + nu * kp) * dt;
        double lb = -(eta * kp) * dt;
        double eu = exp(lu), p1u = dt * phi1(lu);
        double eb = exp(lb), p1b = dt * phi1(lb);
        for (int d = 0; d < 3; d++) {
            ctx->cu_s[d][p][0] = eu * u_in[d][p][0] + p1u * ctx->cnu1[d][p][0];
            ctx->cu_s[d][p][1] = eu * u_in[d][p][1] + p1u * ctx->cnu1[d][p][1];
            ctx->cb_s[d][p][0] = eb * b_in[d][p][0] + p1b * ctx->cnb1[d][p][0];
            ctx->cb_s[d][p][1] = eb * b_in[d][p][1] + p1b * ctx->cnb1[d][p][1];
        }
    }

    compute_rhs(ctx, ctx->cu_s[0], ctx->cu_s[1], ctx->cu_s[2],
                ctx->cb_s[0], ctx->cb_s[1], ctx->cb_s[2],
                ctx->cnu, ctx->cnb, NULL, NULL);

    #pragma omp parallel for
    for (size_t p = 0; p < nc; p++) {
        if (!ctx->mask[p]) {
            for (int d = 0; d < 3; d++) {
                u_in[d][p][0] = 0.0; u_in[d][p][1] = 0.0;
                b_in[d][p][0] = 0.0; b_in[d][p][1] = 0.0;
            }
            continue;
        }
        double kp = k2_pow(ctx->k2[p], hyper_order);
        double lu = -(gamma_avg + nu * kp) * dt;
        double lb = -(eta * kp) * dt;
        double p2u = dt * phi2(lu);
        double p2b = dt * phi2(lb);
        for (int d = 0; d < 3; d++) {
            u_in[d][p][0] = ctx->cu_s[d][p][0] + p2u * (ctx->cnu[d][p][0] - ctx->cnu1[d][p][0]);
            u_in[d][p][1] = ctx->cu_s[d][p][1] + p2u * (ctx->cnu[d][p][1] - ctx->cnu1[d][p][1]);
            b_in[d][p][0] = ctx->cb_s[d][p][0] + p2b * (ctx->cnb[d][p][0] - ctx->cnb1[d][p][0]);
            b_in[d][p][1] = ctx->cb_s[d][p][1] + p2b * (ctx->cnb[d][p][1] - ctx->cnb1[d][p][1]);
        }
    }
    return 0;
}

/* One ETD-RK2 step on u_hat[3], b_hat[3] (interleaved complex double arrays of size nc).
 * gamma_avg = average linear drag (alpha_tilde + H_tilde/2)/H_m over [tau, tau+dt].
 * For exact linear drag decay check, pass gamma_mid if desired. */
int mhd_step_etdrk2(void *ptr,
                    fftw_complex_d *ux, fftw_complex_d *uy, fftw_complex_d *uz,
                    fftw_complex_d *bx, fftw_complex_d *by, fftw_complex_d *bz,
                    double dt, double gamma_avg, double nu, double eta,
                    double *vmax_out, double *umax_out, double *bmax_out) {
    return mhd_step_etdrk2_hyper(ptr, ux, uy, uz, bx, by, bz, dt, gamma_avg, nu, eta, 1,
                                 vmax_out, umax_out, bmax_out);
}

/* Diagnostics with general hyperdiffusion order p >= 1:
 * out_scal[2] = sum w k^(2p) |u_hat|^2 (so eps_nu = nu * out_scal[2])
 * out_scal[3] = sum w k^(2p) |b_hat|^2 (so eps_eta = eta * out_scal[3])
 * out_scal[5] = sum w k^(2p-2) Re(j_hat . b_hat*) (so dH_M/dtau = -2 eta * out_scal[5]). */
void mhd_diagnostics_hyper(void *ptr,
                           const fftw_complex_d *ux, const fftw_complex_d *uy, const fftw_complex_d *uz,
                           const fftw_complex_d *bx, const fftw_complex_d *by, const fftw_complex_d *bz,
                           int hyper_order,
                           double *out_scal,
                           double *spec_EK, double *spec_EB, double *spec_HM, double *spec_JB) {
    MhdCtx *ctx = (MhdCtx *)ptr;
    int N = ctx->N, Nz = ctx->Nz;
    int nbins = N / 2 + 1;
    if (spec_EK) memset(spec_EK, 0, nbins * sizeof(double));
    if (spec_EB) memset(spec_EB, 0, nbins * sizeof(double));
    if (spec_HM) memset(spec_HM, 0, nbins * sizeof(double));
    if (spec_JB) memset(spec_JB, 0, nbins * sizeof(double));

    double EK = 0.0, EB = 0.0, W2 = 0.0, J2 = 0.0, HM = 0.0, JB = 0.0;
    double inv_kB = 0.0, inv_kK = 0.0;
    double divu = 0.0, divb = 0.0;

    #pragma omp parallel for collapse(2) reduction(+:EK,EB,W2,J2,HM,JB,inv_kB,inv_kK) reduction(max:divu,divb)
    for (int ix = 0; ix < N; ix++) {
        for (int iy = 0; iy < N; iy++) {
            double kx = (double)kidx(ix, N);
            double ky = (double)kidx(iy, N);
            size_t base = ((size_t)ix * N + iy) * Nz;
            for (int iz = 0; iz < Nz; iz++) {
                size_t p = base + iz;
                double k2 = ctx->k2[p];
                if (k2 == 0.0) continue;
                double w = ctx->wmode[p];
                double k = sqrt(k2);
                double u0r = ux[p][0], u0i = ux[p][1];
                double u1r = uy[p][0], u1i = uy[p][1];
                double u2r = uz[p][0], u2i = uz[p][1];
                double b0r = bx[p][0], b0i = bx[p][1];
                double b1r = by[p][0], b1i = by[p][1];
                double b2r = bz[p][0], b2i = bz[p][1];
                double du = hypot(kx*u0r + ky*u1r + iz*u2r, kx*u0i + ky*u1i + iz*u2i);
                double db = hypot(kx*b0r + ky*b1r + iz*b2r, kx*b0i + ky*b1i + iz*b2i);
                if (du > divu) divu = du;
                if (db > divb) divb = db;
                double u2 = u0r*u0r + u0i*u0i + u1r*u1r + u1i*u1i + u2r*u2r + u2i*u2i;
                double b2 = b0r*b0r + b0i*b0i + b1r*b1r + b1i*b1i + b2r*b2r + b2i*b2i;
                /* j_hat = i k x b_hat */
                double j0r = -(ky*b2i - iz*b1i), j0i = (ky*b2r - iz*b1r);
                double j1r = -(iz*b0i - kx*b2i), j1i = (iz*b0r - kx*b2r);
                double j2r = -(kx*b1i - ky*b0i), j2i = (kx*b1r - ky*b0r);
                double jdotb = (j0r*b0r + j0i*b0i + j1r*b1r + j1i*b1i + j2r*b2r + j2i*b2i);
                double adotb = jdotb / k2; /* exact since a_hat = j_hat / k^2! */

                double dEK = 0.5 * w * u2;
                double dEB = 0.5 * w * b2;
                EK += dEK; EB += dEB;
                if (hyper_order <= 1) {
                    double j2 = j0r*j0r + j0i*j0i + j1r*j1r + j1i*j1i + j2r*j2r + j2i*j2i;
                    double w0r = -(ky*u2i - iz*u1i), w0i = (ky*u2r - iz*u1r);
                    double w1r = -(iz*u0i - kx*u2i), w1i = (iz*u0r - kx*u2r);
                    double w2r = -(kx*u1i - ky*u0i), w2i = (kx*u1r - ky*u0r);
                    double om2 = w0r*w0r + w0i*w0i + w1r*w1r + w1i*w1i + w2r*w2r + w2i*w2i;
                    W2 += w * om2; J2 += w * j2;
                    JB += w * jdotb;
                } else {
                    double kfac = k2_pow(k2, hyper_order - 1); /* k^(2p-2) */
                    double kp = kfac * k2;                      /* k^(2p) */
                    W2 += w * kp * u2;
                    J2 += w * kp * b2;
                    JB += w * kfac * jdotb;
                }
                HM += w * adotb;
                inv_kB += dEB / k;
                inv_kK += dEK / k;
            }
        }
    }
    if (spec_EK && spec_EB && spec_HM && spec_JB) {
        /* single-thread shell accumulate (very fast for N<=256, race-free) */
        for (int ix = 0; ix < N; ix++) {
            double kx = (double)kidx(ix, N);
            for (int iy = 0; iy < N; iy++) {
                double ky = (double)kidx(iy, N);
                size_t base = ((size_t)ix * N + iy) * Nz;
                for (int iz = 0; iz < Nz; iz++) {
                    size_t p = base + iz;
                    double k2 = ctx->k2[p];
                    if (k2 == 0.0) continue;
                    int bin = (int)floor(sqrt(k2) + 0.5);
                    if (bin < 0 || bin >= nbins) continue;
                    double w = ctx->wmode[p];
                    double u2 = ux[p][0]*ux[p][0] + ux[p][1]*ux[p][1]
                              + uy[p][0]*uy[p][0] + uy[p][1]*uy[p][1]
                              + uz[p][0]*uz[p][0] + uz[p][1]*uz[p][1];
                    double b2 = bx[p][0]*bx[p][0] + bx[p][1]*bx[p][1]
                              + by[p][0]*by[p][0] + by[p][1]*by[p][1]
                              + bz[p][0]*bz[p][0] + bz[p][1]*bz[p][1];
                    double j0r = -(ky*bz[p][1] - iz*by[p][1]), j0i = (ky*bz[p][0] - iz*by[p][0]);
                    double j1r = -(iz*bx[p][1] - kx*bz[p][1]), j1i = (iz*bx[p][0] - kx*bz[p][0]);
                    double j2r = -(kx*by[p][1] - ky*bx[p][1]), j2i = (kx*by[p][0] - ky*bx[p][0]);
                    double jb = j0r*bx[p][0] + j0i*bx[p][1]
                              + j1r*by[p][0] + j1i*by[p][1]
                              + j2r*bz[p][0] + j2i*bz[p][1];
                    spec_EK[bin] += 0.5 * w * u2;
                    spec_EB[bin] += 0.5 * w * b2;
                    spec_HM[bin] += w * jb / k2;
                    spec_JB[bin] += w * jb;
                }
            }
        }
    }
    out_scal[0] = EK;
    out_scal[1] = EB;
    out_scal[2] = W2;
    out_scal[3] = J2;
    out_scal[4] = HM;
    out_scal[5] = JB;
    out_scal[6] = inv_kB; /* sum E_B(k)/k => L_int = inv_kB / EB */
    out_scal[7] = inv_kK;
    out_scal[8] = divu;
    out_scal[9] = divb;
}

/* Diagnostics: returns scalars and shell-binned spectra (bins k=0..N//2). */
void mhd_diagnostics(void *ptr,
                     const fftw_complex_d *ux, const fftw_complex_d *uy, const fftw_complex_d *uz,
                     const fftw_complex_d *bx, const fftw_complex_d *by, const fftw_complex_d *bz,
                     double *out_scal,
                     double *spec_EK, double *spec_EB, double *spec_HM, double *spec_JB) {
    mhd_diagnostics_hyper(ptr, ux, uy, uz, bx, by, bz, 1, out_scal,
                          spec_EK, spec_EB, spec_HM, spec_JB);
}

/* Compute Hosking integral proxy via shell/correlation integral in Coulomb gauge:
 * h_x = a . b in real space, then I_H(R) = (2*pi)^3 * <|h_k|^2> smoothed?
 * Exact real-space Fourier estimator: C_H(k) = |h_hat(k)|^2; for isotropic k->0,
 * I_H = int d^3r <h(x) h(x+r)> = V * <|h_hat(k->0)|^2> (actually averaged over lowest shells k=1..k_R).
 * Returns out_I[0..nk-1] = (2*pi)^3 * mean_{|k| in shell} |h_hat(k)|^2 for k_bin=0..nk-1. */
void mhd_hosking_spectrum(void *ptr,
                          const fftw_complex_d *bx, const fftw_complex_d *by, const fftw_complex_d *bz,
                          double *out_Ch, int *out_cnt, int nbins) {
    MhdCtx *ctx = (MhdCtx *)ptr;
    int N = ctx->N, Nz = ctx->Nz;
    /* a_hat = i k x b_hat / k^2 */
    copy_and_c2r(ctx, bx, by, bz, ctx->rb[0], ctx->rb[1], ctx->rb[2]);
    #pragma omp parallel for collapse(2)
    for (int ix = 0; ix < N; ix++) {
        for (int iy = 0; iy < N; iy++) {
            double kx = (double)kidx(ix, N);
            double ky = (double)kidx(iy, N);
            size_t base = ((size_t)ix * N + iy) * Nz;
            for (int iz = 0; iz < Nz; iz++) {
                size_t p = base + iz;
                if (!ctx->mask[p]) {
                    ctx->ck[0][p][0] = 0.0; ctx->ck[0][p][1] = 0.0;
                    ctx->ck[1][p][0] = 0.0; ctx->ck[1][p][1] = 0.0;
                    ctx->ck[2][p][0] = 0.0; ctx->ck[2][p][1] = 0.0;
                    continue;
                }
                double inv_k2 = 1.0 / ctx->k2[p];
                double b0r = bx[p][0], b0i = bx[p][1];
                double b1r = by[p][0], b1i = by[p][1];
                double b2r = bz[p][0], b2i = bz[p][1];
                ctx->ck[0][p][0] = -(ky*b2i - iz*b1i) * inv_k2;
                ctx->ck[0][p][1] =  (ky*b2r - iz*b1r) * inv_k2;
                ctx->ck[1][p][0] = -(iz*b0i - kx*b2i) * inv_k2;
                ctx->ck[1][p][1] =  (iz*b0r - kx*b2r) * inv_k2;
                ctx->ck[2][p][0] = -(kx*b1i - ky*b0i) * inv_k2;
                ctx->ck[2][p][1] =  (kx*b1r - ky*b0r) * inv_k2;
            }
        }
    }
    p_exec_c2r(ctx->plan_c2r, ctx->ck[0], ctx->ru[0]);
    p_exec_c2r(ctx->plan_c2r, ctx->ck[1], ctx->ru[1]);
    p_exec_c2r(ctx->plan_c2r, ctx->ck[2], ctx->ru[2]);
    size_t nr = ctx->nr;
    double inv_nr = ctx->inv_nr;
    #pragma omp parallel for
    for (size_t i = 0; i < nr; i++) {
        ctx->ru[0][i] = (ctx->ru[0][i]*ctx->rb[0][i] +
                         ctx->ru[1][i]*ctx->rb[1][i] +
                         ctx->ru[2][i]*ctx->rb[2][i]) * inv_nr;
    }
    p_exec_r2c(ctx->plan_r2c, ctx->ru[0], ctx->ck[0]);
    memset(out_Ch, 0, nbins * sizeof(double));
    memset(out_cnt, 0, nbins * sizeof(int));
    double vol = pow(2.0 * M_PI, 3.0);
    for (int ix = 0; ix < N; ix++) {
        double kx = (double)kidx(ix, N);
        for (int iy = 0; iy < N; iy++) {
            double ky = (double)kidx(iy, N);
            size_t base = ((size_t)ix * N + iy) * Nz;
            for (int iz = 0; iz < Nz; iz++) {
                size_t p = base + iz;
                int bin = (int)floor(sqrt(kx*kx + ky*ky + iz*iz) + 0.5);
                if (bin < 0 || bin >= nbins) continue;
                double w = ctx->wmode[p];
                double hr = ctx->ck[0][p][0], hi = ctx->ck[0][p][1];
                out_Ch[bin] += vol * w * (hr*hr + hi*hi);
                out_cnt[bin] += (int)w;
            }
        }
    }
    for (int b = 0; b < nbins; b++) {
        if (out_cnt[b] > 0) out_Ch[b] /= (double)out_cnt[b];
    }
}
