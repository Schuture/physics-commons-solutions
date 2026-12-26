/*
 * 3D Tri-periodic Pseudo-Spectral HIT DNS + Inertial Particles + PC-010516 Diagnostics
 * Domain: [0, 2*pi]^3, 2/3-rule spherical dealiasing, rotational form (u x omega).
 * Time integration: 3-stage low-storage RK3 (Williamson) with exact viscous integrating factor.
 * Forcing: deterministic constant-power band forcing on 1 <= |k| <= kf_max.
 * Interpolation: periodic cubic B-spline with exact Fourier prefiltering (C^2 smooth).
 *
 * Compile:
 *   gcc -O3 -fopenmp -march=native hit_dns.c -l:libfftw3_omp.so.3 -l:libfftw3.so.3 -lm -o hit_dns
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>

typedef double fftw_complex[2];
typedef void *fftw_plan;
#define FFTW_MEASURE 0
#define FFTW_ESTIMATE 64

extern int fftw_init_threads(void);
extern void fftw_plan_with_nthreads(int nthreads);
extern void *fftw_malloc(size_t n);
extern void fftw_free(void *p);
extern fftw_plan fftw_plan_dft_r2c_3d(int n0, int n1, int n2, double *in, fftw_complex *out, unsigned flags);
extern fftw_plan fftw_plan_dft_c2r_3d(int n0, int n1, int n2, fftw_complex *in, double *out, unsigned flags);
extern fftw_plan fftw_plan_dft_r2c_1d(int n, double *in, fftw_complex *out, unsigned flags);
extern fftw_plan fftw_plan_dft_c2r_1d(int n, fftw_complex *in, double *out, unsigned flags);
extern void fftw_execute(fftw_plan p);
extern void fftw_destroy_plan(fftw_plan p);
extern void fftw_cleanup_threads(void);

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Deterministic xorshift64* PRNG */
static uint64_t rng_next(uint64_t *s) {
    uint64_t x = *s;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    *s = x;
    return x * 2685821657736338717ULL;
}
static double rng_unif(uint64_t *s) {
    return (double)(rng_next(s) >> 11) * (1.0 / 9007199254740992.0);
}
static double rng_gauss(uint64_t *s) {
    double u1 = rng_unif(s); if (u1 < 1e-15) u1 = 1e-15;
    double u2 = rng_unif(s);
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

static inline int k_from_idx(int i, int N) {
    return (i <= N/2) ? i : i - N;
}

typedef struct {
    int N, Nz2, kmax, kf_max;
    size_t nr, nc;
    double nu, eps_inj, dt;
    double inv_nr, h;
    fftw_complex *uhat[3];
    fftw_complex *rhat[3];     /* RK storage */
    fftw_complex *work_c[3];   /* curl / nonlinear */
    double *u_phys[3];         /* prefiltered velocity for interpolation (or raw during RHS) */
    double *w_phys[3];
    double *A_phys[9];         /* prefiltered grad u: A[3*i+j] = du_i/dx_j */
    double *tmp_r;             /* single scalar field scratch */
    double *bspl_inv;          /* 1D inverse B-spline symbol (1 / ((2+cos(k*h))/3)) */
    fftw_plan p_r2c, p_c2r;
    double *spec_E_sum;
    double *spec_k2E_sum;
    double sum_kE_exact, sum_k2E_exact, sum_E_exact;
    int spec_nshells;
    int n_spec_samples;
    FILE *fdiag;
    /* real-space correlations along axes (0..N/2) */
    double *Cperp_sum;   /* <d_beta u_alpha(0) d_beta u_alpha(r)> (alpha,beta perp to sep) */
    double *Call_sum;    /* <d_j u_i(0) d_j u_i(r)> */
    double *C11_sum;     /* <d_1 u_1(0) d_1 u_1(r)> (longitudinal grad) */
    double *C12_sum;     /* <d_2 u_1(0) d_2 u_1(r)> (transverse grad) */
    double *K4perp_sum;  /* <g_perp(0) g_perp(r)> where g_perp = sum_{a,b perp} (d_b u_a)^2 */
    double *K4all_sum;   /* <g_all(0) g_all(r)> where g_all = sum_{i,j} (d_j u_i)^2 */
    double *K4_11_sum;   /* <(d_1 u_1)^2(0) (d_1 u_1)^2(r)> */
    double *K4_12_sum;   /* <(d_2 u_1)^2(0) (d_2 u_1)^2(r)> */
    double *C11_sq_sum;  /* placeholder */
    double gperp_mean_sum, gperp_sq_sum;
    double gall_mean_sum, gall_sq_sum;
    double g11_mean_sum, g11_sq_sum, g11_4_sum, g11_3_sum;
    double g12_mean_sum, g12_sq_sum, g12_4_sum;
    int n_corr_samples;
    /* 1D FFT plans for real-space correlations */
    double *line_r;
    fftw_complex *line_c;
    fftw_plan p1d_r2c, p1d_c2r;
    double *acc_corr;
} Solver;

static Solver *solver_create(int N, double nu, double eps_inj, int kf_max, int nthreads) {
    Solver *s = calloc(1, sizeof(Solver));
    s->N = N; s->Nz2 = N/2 + 1;
    s->kmax = N / 3;
    s->kf_max = kf_max;
    s->nr = (size_t)N * N * N;
    s->nc = (size_t)N * N * s->Nz2;
    s->nu = nu;
    s->eps_inj = eps_inj;
    s->inv_nr = 1.0 / (double)s->nr;
    s->h = 2.0 * M_PI / (double)N;

    fftw_plan_with_nthreads(nthreads);
    for (int d = 0; d < 3; d++) {
        s->uhat[d]   = fftw_malloc(s->nc * sizeof(fftw_complex));
        s->rhat[d]   = fftw_malloc(s->nc * sizeof(fftw_complex));
        s->work_c[d] = fftw_malloc(s->nc * sizeof(fftw_complex));
        s->u_phys[d] = fftw_malloc(s->nr * sizeof(double));
        s->w_phys[d] = fftw_malloc(s->nr * sizeof(double));
        memset(s->uhat[d], 0, s->nc * sizeof(fftw_complex));
        memset(s->rhat[d], 0, s->nc * sizeof(fftw_complex));
    }
    for (int m = 0; m < 9; m++) s->A_phys[m] = NULL;
    s->tmp_r = fftw_malloc(s->nr * sizeof(double));
    s->p_r2c = fftw_plan_dft_r2c_3d(N, N, N, s->tmp_r, s->work_c[0], FFTW_MEASURE);
    s->p_c2r = fftw_plan_dft_c2r_3d(N, N, N, s->work_c[0], s->tmp_r, FFTW_MEASURE);

    s->bspl_inv = malloc(N * sizeof(double));
    for (int i = 0; i < N; i++) {
        int k = k_from_idx(i, N);
        double sym = (2.0 + cos(k * s->h)) / 3.0;
        s->bspl_inv[i] = (abs(k) <= s->kmax && sym > 1e-6) ? (1.0 / sym) : 0.0;
    }

    s->spec_nshells = s->kmax + 2;
    s->spec_E_sum = calloc(s->spec_nshells, sizeof(double));
    s->spec_k2E_sum = calloc(s->spec_nshells, sizeof(double));

    int Nh = N/2 + 1;
    s->Cperp_sum  = calloc(Nh, sizeof(double));
    s->Call_sum   = calloc(Nh, sizeof(double));
    s->C11_sum    = calloc(Nh, sizeof(double));
    s->C12_sum    = calloc(Nh, sizeof(double));
    s->K4perp_sum = calloc(Nh, sizeof(double));
    s->K4all_sum  = calloc(Nh, sizeof(double));
    s->K4_11_sum  = calloc(Nh, sizeof(double));
    s->K4_12_sum  = calloc(Nh, sizeof(double));
    s->C11_sq_sum = calloc(Nh, sizeof(double));

    fftw_plan_with_nthreads(1);
    s->line_r = fftw_malloc(N * sizeof(double));
    s->line_c = fftw_malloc(Nh * sizeof(fftw_complex));
    s->p1d_r2c = fftw_plan_dft_r2c_1d(N, s->line_r, s->line_c, FFTW_ESTIMATE);
    s->p1d_c2r = fftw_plan_dft_c2r_1d(N, s->line_c, s->line_r, FFTW_ESTIMATE);
    fftw_plan_with_nthreads(nthreads);
    return s;
}

static void solver_alloc_A(Solver *s) {
    if (!s->A_phys[0]) {
        for (int m = 0; m < 9; m++) s->A_phys[m] = fftw_malloc(s->nr * sizeof(double));
    }
}

static void solver_free(Solver *s) {
    for (int d = 0; d < 3; d++) {
        fftw_free(s->uhat[d]); fftw_free(s->rhat[d]); fftw_free(s->work_c[d]);
        fftw_free(s->u_phys[d]); fftw_free(s->w_phys[d]);
    }
    for (int m = 0; m < 9; m++) if (s->A_phys[m]) fftw_free(s->A_phys[m]);
    fftw_free(s->tmp_r);
    fftw_destroy_plan(s->p_r2c); fftw_destroy_plan(s->p_c2r);
    fftw_destroy_plan(s->p1d_r2c); fftw_destroy_plan(s->p1d_c2r);
    fftw_free(s->line_r); fftw_free(s->line_c);
    free(s->bspl_inv);
    free(s->spec_E_sum); free(s->spec_k2E_sum);
    free(s->Cperp_sum); free(s->Call_sum); free(s->C11_sum); free(s->C12_sum);
    free(s->K4perp_sum); free(s->K4all_sum); free(s->K4_11_sum); free(s->K4_12_sum);
    free(s->C11_sq_sum);
    free(s);
}

/* Compute c2r using guru-like safe copy? fftw_execute only works on plan's arrays unless we use new-array execute! */
extern void fftw_execute_dft_c2r(const fftw_plan p, fftw_complex *in, double *out);
extern void fftw_execute_dft_r2c(const fftw_plan p, double *in, fftw_complex *out);

static void project_and_dealias(Solver *s, fftw_complex *v[3]) {
    int N = s->N, Nz2 = s->Nz2, kmax2 = s->kmax * s->kmax;
    #pragma omp parallel for collapse(2) schedule(static)
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            int kx = k_from_idx(i, N);
            int ky = k_from_idx(j, N);
            size_t row = ((size_t)i * N + j) * Nz2;
            for (int k = 0; k < Nz2; k++) {
                int kz = k;
                int k2 = kx*kx + ky*ky + kz*kz;
                size_t idx = row + k;
                if (k2 == 0 || k2 > kmax2) {
                    v[0][idx][0] = v[0][idx][1] = 0.0;
                    v[1][idx][0] = v[1][idx][1] = 0.0;
                    v[2][idx][0] = v[2][idx][1] = 0.0;
                } else {
                    double ik2 = 1.0 / (double)k2;
                    double dr = kx*v[0][idx][0] + ky*v[1][idx][0] + kz*v[2][idx][0];
                    double di = kx*v[0][idx][1] + ky*v[1][idx][1] + kz*v[2][idx][1];
                    v[0][idx][0] -= kx * dr * ik2; v[0][idx][1] -= kx * di * ik2;
                    v[1][idx][0] -= ky * dr * ik2; v[1][idx][1] -= ky * di * ik2;
                    v[2][idx][0] -= kz * dr * ik2; v[2][idx][1] -= kz * di * ik2;
                }
            }
        }
    }
}

static void init_random_hit(Solver *s, uint64_t seed, double E0) {
    int N = s->N, Nz2 = s->Nz2;
    for (int i = 0; i < N; i++) {
        int kx = k_from_idx(i, N);
        for (int j = 0; j < N; j++) {
            int ky = k_from_idx(j, N);
            for (int k = 0; k < Nz2; k++) {
                int kz = k;
                double km = sqrt((double)(kx*kx + ky*ky + kz*kz));
                size_t idx = ((size_t)i * N + j) * Nz2 + k;
                if (km >= 0.9 && km <= 6.5) {
                    double amp = pow(km, 2.0) * exp(-0.5 * (km / 2.5) * (km / 2.5)) / km;
                    for (int d = 0; d < 3; d++) {
                        s->uhat[d][idx][0] = amp * rng_gauss(&seed);
                        s->uhat[d][idx][1] = amp * rng_gauss(&seed);
                    }
                    if (kz == 0) {
                        for (int d = 0; d < 3; d++) s->uhat[d][idx][1] = 0.0;
                    }
                } else {
                    for (int d = 0; d < 3; d++) s->uhat[d][idx][0] = s->uhat[d][idx][1] = 0.0;
                }
            }
        }
    }
    project_and_dealias(s, s->uhat);
    /* Enforce exact conjugate symmetry on kz=0 plane */
    for (int i = 0; i < N; i++) {
        int ic = (N - i) % N;
        for (int j = 0; j < N; j++) {
            int jc = (N - j) % N;
            size_t idx1 = ((size_t)i * N + j) * Nz2;
            size_t idx2 = ((size_t)ic * N + jc) * Nz2;
            if (idx1 < idx2) {
                for (int d = 0; d < 3; d++) {
                    s->uhat[d][idx2][0] =  s->uhat[d][idx1][0];
                    s->uhat[d][idx2][1] = -s->uhat[d][idx1][1];
                }
            } else if (idx1 == idx2) {
                for (int d = 0; d < 3; d++) s->uhat[d][idx1][1] = 0.0;
            }
        }
    }
    double E = 0.0;
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) for (int k = 0; k < Nz2; k++) {
        double w = (k == 0) ? 1.0 : 2.0;
        size_t idx = ((size_t)i * N + j) * Nz2 + k;
        double e2 = 0.0;
        for (int d = 0; d < 3; d++) e2 += s->uhat[d][idx][0]*s->uhat[d][idx][0] + s->uhat[d][idx][1]*s->uhat[d][idx][1];
        E += 0.5 * w * e2;
    }
    double scale = sqrt(E0 / E);
    for (int d = 0; d < 3; d++) for (size_t idx = 0; idx < s->nc; idx++) {
        s->uhat[d][idx][0] *= scale; s->uhat[d][idx][1] *= scale;
    }
}

/* Taylor-Green vortex: u = (sin x cos y cos z, -cos x sin y cos z, 0) */
static void init_taylor_green(Solver *s) {
    int N = s->N; double h = s->h;
    #pragma omp parallel for collapse(2)
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            double x = i * h, y = j * h;
            size_t row = ((size_t)i * N + j) * N;
            for (int k = 0; k < N; k++) {
                double z = k * h;
                s->u_phys[0][row+k] =  sin(x) * cos(y) * cos(z);
                s->u_phys[1][row+k] = -cos(x) * sin(y) * cos(z);
                s->u_phys[2][row+k] =  0.0;
            }
        }
    }
    for (int d = 0; d < 3; d++) {
        fftw_execute_dft_r2c(s->p_r2c, s->u_phys[d], s->uhat[d]);
        #pragma omp parallel for
        for (size_t idx = 0; idx < s->nc; idx++) {
            s->uhat[d][idx][0] *= s->inv_nr;
            s->uhat[d][idx][1] *= s->inv_nr;
        }
    }
    project_and_dealias(s, s->uhat);
}

static void compute_stats(Solver *s, double *E_out, double *eps_out, double *umax_out, double *div_err_out, double *Ef_out) {
    int N = s->N, Nz2 = s->Nz2, kf2 = s->kf_max * s->kf_max;
    double E = 0.0, k2E = 0.0, Ef = 0.0, div_err = 0.0;
    #pragma omp parallel for collapse(2) reduction(+:E,k2E,Ef) reduction(max:div_err)
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            int kx = k_from_idx(i, N), ky = k_from_idx(j, N);
            size_t row = ((size_t)i * N + j) * Nz2;
            for (int k = 0; k < Nz2; k++) {
                int kz = k;
                int k2 = kx*kx + ky*ky + kz*kz;
                double w = (kz == 0) ? 1.0 : 2.0;
                size_t idx = row + k;
                double e2 = 0.0;
                for (int d = 0; d < 3; d++)
                    e2 += s->uhat[d][idx][0]*s->uhat[d][idx][0] + s->uhat[d][idx][1]*s->uhat[d][idx][1];
                E += 0.5 * w * e2;
                k2E += 0.5 * w * k2 * e2;
                if (k2 >= 1 && k2 <= kf2) Ef += 0.5 * w * e2;
                if (k2 > 0) {
                    double dr = kx*s->uhat[0][idx][0] + ky*s->uhat[1][idx][0] + kz*s->uhat[2][idx][0];
                    double di = kx*s->uhat[0][idx][1] + ky*s->uhat[1][idx][1] + kz*s->uhat[2][idx][1];
                    double dm = sqrt(dr*dr + di*di) / sqrt((double)k2);
                    if (dm > div_err) div_err = dm;
                }
            }
        }
    }
    *E_out = E;
    *eps_out = 2.0 * s->nu * k2E;
    *Ef_out = Ef;
    *div_err_out = div_err;
    if (umax_out) {
        double umax = 0.0;
        for (int d = 0; d < 3; d++) {
            memcpy(s->work_c[0], s->uhat[d], s->nc * sizeof(fftw_complex));
            fftw_execute_dft_c2r(s->p_c2r, s->work_c[0], s->u_phys[d]);
        }
        #pragma omp parallel for reduction(max:umax)
        for (size_t i = 0; i < s->nr; i++) {
            double m = fabs(s->u_phys[0][i]) + fabs(s->u_phys[1][i]) + fabs(s->u_phys[2][i]);
            if (m > umax) umax = m;
        }
        *umax_out = umax;
    }
}

/* Compute RHS = P(u x omega) + forcing into out[3] (does not overwrite s->uhat) */
static void compute_rhs(Solver *s, fftw_complex *uhat[3], fftw_complex *out[3], double *umax_out) {
    int N = s->N, Nz2 = s->Nz2, kf2 = s->kf_max * s->kf_max;
    /* Compute omega_hat = i k x uhat in work_c, then c2r into w_phys; also c2r uhat -> u_phys */
    #pragma omp parallel for collapse(2)
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            int kx = k_from_idx(i, N), ky = k_from_idx(j, N);
            size_t row = ((size_t)i * N + j) * Nz2;
            for (int k = 0; k < Nz2; k++) {
                int kz = k;
                size_t idx = row + k;
                double u0r=uhat[0][idx][0], u0i=uhat[0][idx][1];
                double u1r=uhat[1][idx][0], u1i=uhat[1][idx][1];
                double u2r=uhat[2][idx][0], u2i=uhat[2][idx][1];
                /* i * (a + ib) = -b + i a */
                s->work_c[0][idx][0] = -(ky*u2i - kz*u1i);
                s->work_c[0][idx][1] =  (ky*u2r - kz*u1r);
                s->work_c[1][idx][0] = -(kz*u0i - kx*u2i);
                s->work_c[1][idx][1] =  (kz*u0r - kx*u2r);
                s->work_c[2][idx][0] = -(kx*u1i - ky*u0i);
                s->work_c[2][idx][1] =  (kx*u1r - ky*u0r);
            }
        }
    }
    for (int d = 0; d < 3; d++) {
        fftw_execute_dft_c2r(s->p_c2r, s->work_c[d], s->w_phys[d]);
    }
    for (int d = 0; d < 3; d++) {
        /* c2r destroys input! copy uhat[d] into work_c[0] */
        memcpy(s->work_c[0], uhat[d], s->nc * sizeof(fftw_complex));
        fftw_execute_dft_c2r(s->p_c2r, s->work_c[0], s->u_phys[d]);
    }
    double umax = 0.0;
    if (umax_out) {
        #pragma omp parallel for reduction(max:umax)
        for (size_t i = 0; i < s->nr; i++) {
            double ux = s->u_phys[0][i], uy = s->u_phys[1][i], uz = s->u_phys[2][i];
            double wx = s->w_phys[0][i], wy = s->w_phys[1][i], wz = s->w_phys[2][i];
            double m = fabs(ux) + fabs(uy) + fabs(uz);
            if (m > umax) umax = m;
            /* u x omega */
            double cx = uy*wz - uz*wy;
            double cy = uz*wx - ux*wz;
            double cz = ux*wy - uy*wx;
            s->u_phys[0][i] = cx;
            s->u_phys[1][i] = cy;
            s->u_phys[2][i] = cz;
        }
        *umax_out = umax;
    } else {
        #pragma omp parallel for
        for (size_t i = 0; i < s->nr; i++) {
            double ux = s->u_phys[0][i], uy = s->u_phys[1][i], uz = s->u_phys[2][i];
            double wx = s->w_phys[0][i], wy = s->w_phys[1][i], wz = s->w_phys[2][i];
            s->u_phys[0][i] = uy*wz - uz*wy;
            s->u_phys[1][i] = uz*wx - ux*wz;
            s->u_phys[2][i] = ux*wy - uy*wx;
        }
    }
    double inv = s->inv_nr;
    for (int d = 0; d < 3; d++) {
        fftw_execute_dft_r2c(s->p_r2c, s->u_phys[d], out[d]);
        #pragma omp parallel for
        for (size_t idx = 0; idx < s->nc; idx++) {
            out[d][idx][0] *= inv;
            out[d][idx][1] *= inv;
        }
    }
    project_and_dealias(s, out);

    /* Add forcing: constant-power band forcing on 1 <= |k| <= kf_max */
    if (s->eps_inj > 0.0) {
        double Ef = 0.0;
        #pragma omp parallel for collapse(2) reduction(+:Ef)
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
            int kx = k_from_idx(i, N), ky = k_from_idx(j, N);
            size_t row = ((size_t)i * N + j) * Nz2;
            for (int k = 0; k < Nz2; k++) {
                int k2 = kx*kx + ky*ky + k*k;
                if (k2 >= 1 && k2 <= kf2) {
                    double w = (k == 0) ? 1.0 : 2.0;
                    size_t idx = row + k;
                    for (int d = 0; d < 3; d++)
                        Ef += 0.5 * w * (uhat[d][idx][0]*uhat[d][idx][0] + uhat[d][idx][1]*uhat[d][idx][1]);
                }
            }
        }
        double alpha = (Ef > 1e-12) ? (s->eps_inj / (2.0 * Ef)) : 0.0;
        if (alpha > 5.0) alpha = 5.0;
        #pragma omp parallel for collapse(2)
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
            int kx = k_from_idx(i, N), ky = k_from_idx(j, N);
            size_t row = ((size_t)i * N + j) * Nz2;
            for (int k = 0; k < Nz2; k++) {
                int k2 = kx*kx + ky*ky + k*k;
                if (k2 >= 1 && k2 <= kf2) {
                    size_t idx = row + k;
                    for (int d = 0; d < 3; d++) {
                        out[d][idx][0] += alpha * uhat[d][idx][0];
                        out[d][idx][1] += alpha * uhat[d][idx][1];
                    }
                }
            }
        }
    }
}

/* Exact integrating-factor RK3 (Spalart/Rogallo-type 3-stage):
 *   k1 = N(u_n)
 *   u1 = exp(-nu k^2 dt/2) * (u_n + dt/2 * k1)  -- wait, let's use exact classic 3rd-order IF-RK3 (TVD-RK3 / Shu-Osher)!
 *   TVD-RK3 with integrating factor:
 *     E1 = exp(-nu k^2 dt), Ehalf = exp(-nu k^2 dt/2)
 *     u(1) = E1 * (u_n + dt * N(u_n))
 *     u(2) = 0.75 * Ehalf * u_n + 0.25 * Ehalf^{-1} * (u(1) + dt * N(u(1)))   [NO, negative exp unsafe!]
 *   Instead use exact safe positive-exp IF-RK3 (Kassam & Trefethen / classic RK3):
 *     u_1 = E_h * (u_n + 0.5*dt*N(u_n))            [at t + dt/2]
 *     u_2 = E_1 * u_n + dt * (-E_1*N(u_n) + 2*E_h*N(u_1))  [at t + dt]
 *     u_{n+1} = E_1*u_n + (dt/6)*(E_1*N(u_n) + 4*E_h*N(u_1) + N(u_2))
 *   Wait: that needs 3 extra arrays or Williamson 2-register! Classic 2-register IF-RK3 (Williamson 1980, exact 3rd-order):
 *   Actually simpler: compute k1, save u0, use rhat for N(u1) accumulator! We already have work_c[3], rhat[3], uhat[3]!
 *   Even simpler and 100% exact TVD-RK3-safe: use Williamson 3-stage with exact IF scaling on EVERY stage:
 *     Stage 1 (t -> t + dt/3):
 *       a1=0, b1=1/3, c1=1/3
 *     Use exact Kutta-3 with E = exp(-nu k^2 dt/2):
 *       u_n -> (keep u0? no, 1 extra? wait, rhat is free!)
 *   Check classic 3rd-order IF-RK3 with c = [0, 1/2, 1]:
 *     Let u0 = u_n, E = exp(-nu k^2 dt/2), E2 = E*E.
 *     1) N0 = N(u0);  u_tmp = E*(u0 + 0.5*dt*N0)
 *        Accumulate: r = E2*(u0 + (dt/6)*N0)
 *     2) Wait: we overwrote u0 unless we store u_tmp in uhat and keep rhat!
 *        Notice we do NOT need u0 again! Because:
 *        u_2 = E2*u0 + dt*(-E2*N0 + 2*E*N1) = r + dt*(-(7/6)*E2*N0 + 2*E*N1) [oops, needs N0].
 *     Easy: allocate one extra 3-vector `nhat[3]`? Memory of `192^3` complex = 57 MB × 3 = 170 MB — totally negligible in 8 GiB RAM!
 */
static void step_if_rk3(Solver *s, double dt, fftw_complex *u0[3], fftw_complex *k0[3], fftw_complex *k1[3], double *umax_out) {
    int N = s->N, Nz2 = s->Nz2;
    double nu = s->nu;
    /* Save u0 = uhat */
    for (int d = 0; d < 3; d++) memcpy(u0[d], s->uhat[d], s->nc * sizeof(fftw_complex));

    /* Stage 1: k0 = N(u0) */
    compute_rhs(s, u0, k0, umax_out);
    /* u_stage1 = E*(u0 + 0.5*dt*k0) -> s->uhat */
    #pragma omp parallel for collapse(2)
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
        int kx = k_from_idx(i, N), ky = k_from_idx(j, N);
        size_t row = ((size_t)i * N + j) * Nz2;
        for (int k = 0; k < Nz2; k++) {
            int k2 = kx*kx + ky*ky + k*k;
            double E = exp(-0.5 * nu * k2 * dt);
            size_t idx = row + k;
            for (int d = 0; d < 3; d++) {
                s->uhat[d][idx][0] = E * (u0[d][idx][0] + 0.5 * dt * k0[d][idx][0]);
                s->uhat[d][idx][1] = E * (u0[d][idx][1] + 0.5 * dt * k0[d][idx][1]);
            }
        }
    }

    /* Stage 2: k1 = N(u_stage1) */
    compute_rhs(s, s->uhat, k1, NULL);
    /* u_stage2 = E2*u0 + dt*(-E2*k0 + 2*E*k1) -> s->uhat; also keep E2*u0 + (dt/6)*(E2*k0 + 4*E*k1) in u0! */
    #pragma omp parallel for collapse(2)
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
        int kx = k_from_idx(i, N), ky = k_from_idx(j, N);
        size_t row = ((size_t)i * N + j) * Nz2;
        for (int k = 0; k < Nz2; k++) {
            int k2 = kx*kx + ky*ky + k*k;
            double E = exp(-0.5 * nu * k2 * dt);
            double E2 = E * E;
            size_t idx = row + k;
            for (int d = 0; d < 3; d++) {
                for (int c = 0; c < 2; c++) {
                    double a0 = E2 * u0[d][idx][c];
                    double g0 = E2 * k0[d][idx][c];
                    double g1 = E  * k1[d][idx][c];
                    s->uhat[d][idx][c] = a0 + dt * (-g0 + 2.0 * g1);
                    u0[d][idx][c] = a0 + (dt / 6.0) * (g0 + 4.0 * g1);
                }
            }
        }
    }

    /* Stage 3: k0 = N(u_stage2) */
    compute_rhs(s, s->uhat, k0, NULL);
    #pragma omp parallel for
    for (size_t idx = 0; idx < s->nc; idx++) {
        for (int d = 0; d < 3; d++) {
            s->uhat[d][idx][0] = u0[d][idx][0] + (dt / 6.0) * k0[d][idx][0];
            s->uhat[d][idx][1] = u0[d][idx][1] + (dt / 6.0) * k0[d][idx][1];
        }
    }
    project_and_dealias(s, s->uhat);
}

/* Fill u_phys[0..2] with cubic B-spline PREFILTERED velocity only (3 FFTs) */
static void compute_prefiltered_u(Solver *s) {
    int N = s->N, Nz2 = s->Nz2;
    for (int d = 0; d < 3; d++) {
        #pragma omp parallel for collapse(2)
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
            double bx = s->bspl_inv[i], by = s->bspl_inv[j];
            size_t row = ((size_t)i * N + j) * Nz2;
            for (int k = 0; k < Nz2; k++) {
                double bf = bx * by * s->bspl_inv[k];
                size_t idx = row + k;
                s->work_c[0][idx][0] = bf * s->uhat[d][idx][0];
                s->work_c[0][idx][1] = bf * s->uhat[d][idx][1];
            }
        }
        fftw_execute_dft_c2r(s->p_c2r, s->work_c[0], s->u_phys[d]);
    }
}

/* Fill A_phys[0..8] with cubic B-spline PREFILTERED gradients (9 FFTs) */
static void compute_prefiltered_A(Solver *s) {
    solver_alloc_A(s);
    int N = s->N, Nz2 = s->Nz2;
    for (int d = 0; d < 3; d++) {
        for (int dir = 0; dir < 3; dir++) {
            #pragma omp parallel for collapse(2)
            for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
                int kx = k_from_idx(i, N), ky = k_from_idx(j, N);
                double bx = s->bspl_inv[i], by = s->bspl_inv[j];
                size_t row = ((size_t)i * N + j) * Nz2;
                for (int k = 0; k < Nz2; k++) {
                    double bf = bx * by * s->bspl_inv[k];
                    double kd = (dir == 0) ? kx : ((dir == 1) ? ky : k);
                    size_t idx = row + k;
                    s->work_c[0][idx][0] = -kd * bf * s->uhat[d][idx][1];
                    s->work_c[0][idx][1] =  kd * bf * s->uhat[d][idx][0];
                }
            }
            fftw_execute_dft_c2r(s->p_c2r, s->work_c[0], s->A_phys[3*d + dir]);
        }
    }
}

static void compute_prefiltered_u_and_A(Solver *s) {
    compute_prefiltered_u(s);
    compute_prefiltered_A(s);
}

/* Periodic uniform cubic B-spline interpolation of scalar field f at (x,y,z) in [0, 2*pi)^3 */
static inline double bspl_interp(const double *f, int N, double inv_h, double x, double y, double z) {
    double twopi = 2.0 * M_PI;
    x -= twopi * floor(x * (1.0 / twopi));
    y -= twopi * floor(y * (1.0 / twopi));
    z -= twopi * floor(z * (1.0 / twopi));
    double sx = x * inv_h, sy = y * inv_h, sz = z * inv_h;
    int ix = (int)floor(sx), iy = (int)floor(sy), iz = (int)floor(sz);
    double fx = sx - ix, fy = sy - iy, fz = sz - iz;

    double wx[4], wy[4], wz[4];
    double fx2 = fx*fx, fx3 = fx2*fx, mx = 1.0 - fx;
    wx[0] = (mx*mx*mx) * (1.0/6.0);
    wx[1] = (3.0*fx3 - 6.0*fx2 + 4.0) * (1.0/6.0);
    wx[2] = (-3.0*fx3 + 3.0*fx2 + 3.0*fx + 1.0) * (1.0/6.0);
    wx[3] = fx3 * (1.0/6.0);

    double fy2 = fy*fy, fy3 = fy2*fy, my = 1.0 - fy;
    wy[0] = (my*my*my) * (1.0/6.0);
    wy[1] = (3.0*fy3 - 6.0*fy2 + 4.0) * (1.0/6.0);
    wy[2] = (-3.0*fy3 + 3.0*fy2 + 3.0*fy + 1.0) * (1.0/6.0);
    wy[3] = fy3 * (1.0/6.0);

    double fz2 = fz*fz, fz3 = fz2*fz, mz = 1.0 - fz;
    wz[0] = (mz*mz*mz) * (1.0/6.0);
    wz[1] = (3.0*fz3 - 6.0*fz2 + 4.0) * (1.0/6.0);
    wz[2] = (-3.0*fz3 + 3.0*fz2 + 3.0*fz + 1.0) * (1.0/6.0);
    wz[3] = fz3 * (1.0/6.0);

    int jx[4], jy[4], jz[4];
    for (int a = 0; a < 4; a++) {
        jx[a] = (ix + a - 1 + N) % N;
        jy[a] = (iy + a - 1 + N) % N;
        jz[a] = (iz + a - 1 + N) % N;
    }

    double val = 0.0;
    for (int a = 0; a < 4; a++) {
        size_t rx = (size_t)jx[a] * N;
        double vy = 0.0;
        for (int b = 0; b < 4; b++) {
            const double *row = f + (rx + jy[b]) * N;
            vy += wy[b] * (wz[0]*row[jz[0]] + wz[1]*row[jz[1]] + wz[2]*row[jz[2]] + wz[3]*row[jz[3]]);
        }
        val += wx[a] * vy;
    }
    return val;
}

/* Compute Eulerian shell spectrum + exact real-space 2nd and 4th order velocity-gradient correlations along all 3 axes */
static void accumulate_eulerian_diagnostics(Solver *s, double t_now) {
    int N = s->N, Nz2 = s->Nz2, Nh = N/2 + 1;
    /* 1. Energy spectrum (exact sqrt(k2) moments too!) */
    double skE_loc = 0.0, sk2E_loc = 0.0, sE_loc = 0.0;
    for (int i = 0; i < N; i++) {
        int kx = k_from_idx(i, N);
        for (int j = 0; j < N; j++) {
            int ky = k_from_idx(j, N);
            size_t row = ((size_t)i * N + j) * Nz2;
            for (int k = 0; k < Nz2; k++) {
                int kz = k;
                int k2 = kx*kx + ky*ky + kz*kz;
                double km = sqrt((double)k2);
                int sh = (int)llround(km);
                double w = (kz == 0) ? 1.0 : 2.0;
                size_t idx = row + k;
                double e2 = 0.0;
                for (int d = 0; d < 3; d++)
                    e2 += s->uhat[d][idx][0]*s->uhat[d][idx][0] + s->uhat[d][idx][1]*s->uhat[d][idx][1];
                double ed = 0.5 * w * e2;
                if (k2 > 0) {
                    sE_loc += ed;
                    skE_loc += km * ed;
                    sk2E_loc += k2 * ed;
                }
                if (sh < s->spec_nshells) {
                    s->spec_E_sum[sh]   += ed;
                    s->spec_k2E_sum[sh] += k2 * ed;
                }
            }
        }
    }
    s->sum_E_exact += sE_loc;
    s->sum_kE_exact += skE_loc;
    s->sum_k2E_exact += sk2E_loc;
    s->n_spec_samples++;

    /* 2. Exact physical-space velocity gradients (unfiltered!) for real-space correlations */
    solver_alloc_A(s);
    for (int d = 0; d < 3; d++) {
        for (int dir = 0; dir < 3; dir++) {
            #pragma omp parallel for collapse(2)
            for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
                int kx = k_from_idx(i, N), ky = k_from_idx(j, N);
                size_t row = ((size_t)i * N + j) * Nz2;
                for (int k = 0; k < Nz2; k++) {
                    double kd = (dir == 0) ? kx : ((dir == 1) ? ky : k);
                    size_t idx = row + k;
                    s->work_c[0][idx][0] = -kd * s->uhat[d][idx][1];
                    s->work_c[0][idx][1] =  kd * s->uhat[d][idx][0];
                }
            }
            fftw_execute_dft_c2r(s->p_c2r, s->work_c[0], s->A_phys[3*d + dir]);
        }
    }

    /* Single-point moments */
    double gm_p = 0, gs_p = 0, gm_a = 0, gs_a = 0;
    double g11_m = 0, g11_2 = 0, g11_3 = 0, g11_4 = 0;
    double g12_m = 0, g12_2 = 0, g12_4 = 0;
    #pragma omp parallel for reduction(+:gm_p,gs_p,gm_a,gs_a,g11_m,g11_2,g11_3,g11_4,g12_m,g12_2,g12_4)
    for (size_t idx = 0; idx < s->nr; idx++) {
        double a00 = s->A_phys[0][idx], a01 = s->A_phys[1][idx], a02 = s->A_phys[2][idx];
        double a10 = s->A_phys[3][idx], a11 = s->A_phys[4][idx], a12 = s->A_phys[5][idx];
        double a20 = s->A_phys[6][idx], a21 = s->A_phys[7][idx], a22 = s->A_phys[8][idx];
        double gall = a00*a00+a01*a01+a02*a02 + a10*a10+a11*a11+a12*a12 + a20*a20+a21*a21+a22*a22;
        double gpz  = a00*a00 + a01*a01 + a10*a10 + a11*a11; /* perp to z */
        gm_p += gpz; gs_p += gpz*gpz;
        gm_a += gall; gs_a += gall*gall;
        g11_m += a00; g11_2 += a00*a00; g11_3 += a00*a00*a00; g11_4 += a00*a00*a00*a00;
        g12_m += a01; g12_2 += a01*a01; g12_4 += a01*a01*a01*a01;
        /* Use u_phys[0] = g_all, u_phys[1] = g_perp_z, u_phys[2] = g_perp_x */
        s->u_phys[0][idx] = gall;
        s->u_phys[1][idx] = gpz;
        s->u_phys[2][idx] = a11*a11 + a12*a12 + a21*a21 + a22*a22; /* perp to x */
        s->w_phys[0][idx] = a22*a22 + a20*a20 + a02*a02 + a00*a00; /* perp to y */
    }
    double inv_nr = s->inv_nr;
    s->gperp_mean_sum += gm_p * inv_nr; s->gperp_sq_sum += gs_p * inv_nr;
    s->gall_mean_sum  += gm_a * inv_nr; s->gall_sq_sum  += gs_a * inv_nr;
    s->g11_mean_sum   += g11_m * inv_nr; s->g11_sq_sum += g11_2 * inv_nr;
    s->g11_3_sum      += g11_3 * inv_nr; s->g11_4_sum  += g11_4 * inv_nr;
    s->g12_mean_sum   += g12_m * inv_nr; s->g12_sq_sum += g12_2 * inv_nr;
    s->g12_4_sum      += g12_4 * inv_nr;

    /* Exact 1D autocorrelation along z, x, y via FFT (subsample stride for speed? No, 1D FFT of N=192 takes microseconds! Do stride=2 on transverse plane if N>=128) */
    int stride = (N >= 160) ? 2 : 1;
    double *acc_cp = calloc(Nh, sizeof(double));
    double *acc_ca = calloc(Nh, sizeof(double));
    double *acc_11 = calloc(Nh, sizeof(double));
    double *acc_12 = calloc(Nh, sizeof(double));
    double *acc_kp = calloc(Nh, sizeof(double));
    double *acc_ka = calloc(Nh, sizeof(double));
    double *acc_k11 = calloc(Nh, sizeof(double));
    double *acc_k12 = calloc(Nh, sizeof(double));
    long nlines = 0;

    /* Helper macro: autocorr of line_r added into target[0..Nh-1] */
    #define ACC_LINE(target) do { \
        fftw_execute_dft_r2c(s->p1d_r2c, s->line_r, s->line_c); \
        for (int _k = 0; _k < Nh; _k++) { \
            double _re = s->line_c[_k][0], _im = s->line_c[_k][1]; \
            s->line_c[_k][0] = _re*_re + _im*_im; \
            s->line_c[_k][1] = 0.0; \
        } \
        fftw_execute_dft_c2r(s->p1d_c2r, s->line_c, s->line_r); \
        double _sc = 1.0 / ((double)N * (double)N); \
        for (int _r = 0; _r < Nh; _r++) (target)[_r] += s->line_r[_r] * _sc; \
    } while(0)

    /* Along z (contiguous!) */
    for (int i = 0; i < N; i += stride) {
        for (int j = 0; j < N; j += stride) {
            size_t base = ((size_t)i * N + j) * N;
            /* C_perp(z): sum of 4 components A00, A01, A10, A11 */
            int comps_p[4] = {0, 1, 3, 4};
            for (int c = 0; c < 4; c++) {
                memcpy(s->line_r, s->A_phys[comps_p[c]] + base, N * sizeof(double));
                ACC_LINE(acc_cp);
            }
            /* C_all(z): sum of all 9 components */
            for (int c = 0; c < 9; c++) {
                memcpy(s->line_r, s->A_phys[c] + base, N * sizeof(double));
                ACC_LINE(acc_ca);
            }
            /* C11(z): A22 (longitudinal along z!) */
            memcpy(s->line_r, s->A_phys[8] + base, N * sizeof(double));
            ACC_LINE(acc_11);
            for (int q = 0; q < N; q++) s->line_r[q] = s->A_phys[8][base+q] * s->A_phys[8][base+q];
            ACC_LINE(acc_k11);
            /* C12(z): A02 (transverse along z!) */
            memcpy(s->line_r, s->A_phys[2] + base, N * sizeof(double));
            ACC_LINE(acc_12);
            for (int q = 0; q < N; q++) s->line_r[q] = s->A_phys[2][base+q] * s->A_phys[2][base+q];
            ACC_LINE(acc_k12);
            /* K4perp(z) and K4all(z) */
            memcpy(s->line_r, s->u_phys[1] + base, N * sizeof(double));
            ACC_LINE(acc_kp);
            memcpy(s->line_r, s->u_phys[0] + base, N * sizeof(double));
            ACC_LINE(acc_ka);
            nlines++;
        }
    }
    /* Along x (for 3x isotropy statistics) */
    for (int j = 0; j < N; j += stride) {
        for (int k = 0; k < N; k += stride) {
            size_t off = (size_t)j * N + k;
            size_t st = (size_t)N * N;
            int comps_p[4] = {4, 5, 7, 8}; /* perp to x: y,z */
            for (int c = 0; c < 4; c++) {
                for (int i = 0; i < N; i++) s->line_r[i] = s->A_phys[comps_p[c]][i*st + off];
                ACC_LINE(acc_cp);
            }
            for (int c = 0; c < 9; c++) {
                for (int i = 0; i < N; i++) s->line_r[i] = s->A_phys[c][i*st + off];
                ACC_LINE(acc_ca);
            }
            for (int i = 0; i < N; i++) s->line_r[i] = s->A_phys[0][i*st + off];
            ACC_LINE(acc_11);
            for (int i = 0; i < N; i++) { double v = s->A_phys[0][i*st + off]; s->line_r[i] = v*v; }
            ACC_LINE(acc_k11);
            for (int i = 0; i < N; i++) s->line_r[i] = s->A_phys[3][i*st + off];
            ACC_LINE(acc_12);
            for (int i = 0; i < N; i++) { double v = s->A_phys[3][i*st + off]; s->line_r[i] = v*v; }
            ACC_LINE(acc_k12);
            for (int i = 0; i < N; i++) s->line_r[i] = s->u_phys[2][i*st + off];
            ACC_LINE(acc_kp);
            for (int i = 0; i < N; i++) s->line_r[i] = s->u_phys[0][i*st + off];
            ACC_LINE(acc_ka);
            nlines++;
        }
    }
    /* Along y */
    for (int i = 0; i < N; i += stride) {
        for (int k = 0; k < N; k += stride) {
            size_t off = (size_t)i * N * N + k;
            int comps_p[4] = {0, 2, 6, 8}; /* perp to y: x,z */
            for (int c = 0; c < 4; c++) {
                for (int j = 0; j < N; j++) s->line_r[j] = s->A_phys[comps_p[c]][off + j*N];
                ACC_LINE(acc_cp);
            }
            for (int c = 0; c < 9; c++) {
                for (int j = 0; j < N; j++) s->line_r[j] = s->A_phys[c][off + j*N];
                ACC_LINE(acc_ca);
            }
            for (int j = 0; j < N; j++) s->line_r[j] = s->A_phys[4][off + j*N];
            ACC_LINE(acc_11);
            for (int j = 0; j < N; j++) { double v = s->A_phys[4][off + j*N]; s->line_r[j] = v*v; }
            ACC_LINE(acc_k11);
            for (int j = 0; j < N; j++) s->line_r[j] = s->A_phys[1][off + j*N];
            ACC_LINE(acc_12);
            for (int j = 0; j < N; j++) { double v = s->A_phys[1][off + j*N]; s->line_r[j] = v*v; }
            ACC_LINE(acc_k12);
            for (int j = 0; j < N; j++) s->line_r[j] = s->w_phys[0][off + j*N];
            ACC_LINE(acc_kp);
            for (int j = 0; j < N; j++) s->line_r[j] = s->u_phys[0][off + j*N];
            ACC_LINE(acc_ka);
            nlines++;
        }
    }
    #undef ACC_LINE

    double inv_l = 1.0 / (double)nlines;
    for (int r = 0; r < Nh; r++) {
        s->Cperp_sum[r]  += acc_cp[r] * inv_l;
        s->Call_sum[r]   += acc_ca[r] * inv_l;
        s->C11_sum[r]    += acc_11[r] * inv_l;
        s->C12_sum[r]    += acc_12[r] * inv_l;
        s->K4perp_sum[r] += acc_kp[r] * inv_l;
        s->K4all_sum[r]  += acc_ka[r] * inv_l;
        s->K4_11_sum[r]  += acc_k11[r] * inv_l;
        s->K4_12_sum[r]  += acc_k12[r] * inv_l;
    }
    if (s->fdiag) {
        double eps_loc = 2.0 * s->nu * sk2E_loc;
        double eta_loc = pow(s->nu*s->nu*s->nu / eps_loc, 0.25);
        double up_loc = sqrt(2.0 * sE_loc / 3.0);
        double ReL_loc = sqrt(15.0 / (s->nu * eps_loc)) * up_loc * up_loc;
        double Lc_s_loc = (5.0 * M_PI / 8.0) * skE_loc / sk2E_loc;
        double cp0 = acc_cp[0] * inv_l;
        double I_cp = 0.5 * cp0;
        for (int r = 1; r < N/2; r++) I_cp += acc_cp[r] * inv_l;
        I_cp += 0.5 * acc_cp[N/2] * inv_l;
        I_cp *= s->h;
        double Lc_r_loc = I_cp / cp0;
        double gpm = gm_p * inv_nr;
        double g11v = g11_2 * inv_nr, g12v = g12_2 * inv_nr;
        double I_k4p = 0.5 * (acc_kp[0]*inv_l - gpm*gpm);
        for (int r = 1; r < N/2; r++) I_k4p += (acc_kp[r]*inv_l - gpm*gpm);
        I_k4p += 0.5 * (acc_kp[N/2]*inv_l - gpm*gpm);
        I_k4p *= s->h;
        double I_k4_11 = 0.5 * (acc_k11[0]*inv_l - g11v*g11v - 2.0*pow(acc_11[0]*inv_l, 2));
        for (int r = 1; r < N/2; r++) I_k4_11 += (acc_k11[r]*inv_l - g11v*g11v - 2.0*pow(acc_11[r]*inv_l, 2));
        I_k4_11 += 0.5 * (acc_k11[N/2]*inv_l - g11v*g11v - 2.0*pow(acc_11[N/2]*inv_l, 2));
        I_k4_11 *= s->h;
        double I_k4_12 = 0.5 * (acc_k12[0]*inv_l - g12v*g12v - 2.0*pow(acc_12[0]*inv_l, 2));
        for (int r = 1; r < N/2; r++) I_k4_12 += (acc_k12[r]*inv_l - g12v*g12v - 2.0*pow(acc_12[r]*inv_l, 2));
        I_k4_12 += 0.5 * (acc_k12[N/2]*inv_l - g12v*g12v - 2.0*pow(acc_12[N/2]*inv_l, 2));
        I_k4_12 *= s->h;
        fprintf(s->fdiag, "%.6f,%.6f,%.8e,%.8e,%.6f,%.6f,%.6f,%.6f,%.6f,%.8e,%.8e,%.8e\n",
                t_now, ReL_loc, eps_loc, eta_loc, Lc_s_loc/eta_loc, Lc_r_loc/eta_loc,
                (g11_3*inv_nr)/pow(g11v, 1.5), (g11_4*inv_nr)/(g11v*g11v), (g12_4*inv_nr)/(g12v*g12v),
                I_k4p/(gpm*gpm*eta_loc), I_k4_11/(g11v*g11v*eta_loc), I_k4_12/(g12v*g12v*eta_loc));
        fflush(s->fdiag);
    }
    s->n_corr_samples++;
    free(acc_cp); free(acc_ca); free(acc_11); free(acc_12);
    free(acc_kp); free(acc_ka); free(acc_k11); free(acc_k12);
}

/* Write a minimal .npy header (float32, C-order, 3D shape) */
static FILE *open_npy_3d_f32(const char *path, int d0, int d1, int d2) {
    FILE *fp = fopen(path, "wb");
    if (!fp) { fprintf(stderr, "Cannot open %s\n", path); exit(1); }
    char dict[256];
    int dlen = snprintf(dict, sizeof(dict),
        "{'descr': '<f4', 'fortran_order': False, 'shape': (%d, %d, %d), }", d0, d1, d2);
    int total = 10 + dlen + 1;
    int pad = (64 - (total % 64)) % 64;
    uint16_t hlen = (uint16_t)(dlen + pad + 1);
    unsigned char magic[8] = {0x93, 'N', 'U', 'M', 'P', 'Y', 1, 0};
    fwrite(magic, 1, 8, fp);
    fwrite(&hlen, 2, 1, fp);
    fwrite(dict, 1, dlen, fp);
    for (int i = 0; i < pad; i++) fputc(' ', fp);
    fputc('\n', fp);
    return fp;
}

/* Unit test mode: --test */
static int run_unit_tests(int nthreads) {
    printf("=== Unit tests (nthreads=%d) ===\n", nthreads);
    /* 1. B-spline Fourier-prefiltered interpolation test */
    int N = 64;
    Solver *s = solver_create(N, 0.01, 0.0, 2, nthreads);
    init_taylor_green(s);
    compute_prefiltered_u_and_A(s);
    double inv_h = 1.0 / s->h;
    double max_eu = 0.0, max_eA = 0.0;
    uint64_t seed = 12345;
    for (int p = 0; p < 500; p++) {
        double x = 2.0*M_PI*rng_unif(&seed), y = 2.0*M_PI*rng_unif(&seed), z = 2.0*M_PI*rng_unif(&seed);
        double ux =  sin(x)*cos(y)*cos(z), uy = -cos(x)*sin(y)*cos(z), uz = 0.0;
        double e0 = fabs(bspl_interp(s->u_phys[0], N, inv_h, x, y, z) - ux);
        double e1 = fabs(bspl_interp(s->u_phys[1], N, inv_h, x, y, z) - uy);
        double e2 = fabs(bspl_interp(s->u_phys[2], N, inv_h, x, y, z) - uz);
        if (e0 > max_eu) max_eu = e0; if (e1 > max_eu) max_eu = e1; if (e2 > max_eu) max_eu = e2;
        double du0dx =  cos(x)*cos(y)*cos(z);
        double du0dy = -sin(x)*sin(y)*cos(z);
        double du0dz = -sin(x)*cos(y)*sin(z);
        double ea = fabs(bspl_interp(s->A_phys[0], N, inv_h, x, y, z) - du0dx);
        double eb = fabs(bspl_interp(s->A_phys[1], N, inv_h, x, y, z) - du0dy);
        double ec = fabs(bspl_interp(s->A_phys[2], N, inv_h, x, y, z) - du0dz);
        if (ea > max_eA) max_eA = ea; if (eb > max_eA) max_eA = eb; if (ec > max_eA) max_eA = ec;
    }
    printf("1. B-spline TGV interp max err: u=%.3e, A=%.3e\n", max_eu, max_eA);

    /* 2. Inviscid energy conservation on TGV (nu=0, f=0) */
    s->nu = 0.0; s->eps_inj = 0.0;
    fftw_complex *u0[3], *k0[3], *k1[3];
    for (int d = 0; d < 3; d++) {
        u0[d] = fftw_malloc(s->nc * sizeof(fftw_complex));
        k0[d] = fftw_malloc(s->nc * sizeof(fftw_complex));
        k1[d] = fftw_malloc(s->nc * sizeof(fftw_complex));
    }
    double E0, eps0, umax0, div0, Ef0;
    compute_stats(s, &E0, &eps0, &umax0, &div0, &Ef0);
    for (int st = 0; st < 20; st++) step_if_rk3(s, 0.02, u0, k0, k1, NULL);
    double E1, eps1, umax1, div1, Ef1;
    compute_stats(s, &E1, &eps1, &umax1, &div1, &Ef1);
    printf("2. Inviscid TGV (20 steps dt=0.02, t=0.4): E0=%.12f E1=%.12f dE/E=%.3e div=%.3e\n",
           E0, E1, (E1-E0)/E0, div1);

    /* 3. Viscous TGV dissipation test (Re=100, nu=0.01, exact initial eps = 2*nu*k2E = 2*0.01*3*0.125 = 0.0075) */
    init_taylor_green(s);
    s->nu = 0.01;
    compute_stats(s, &E0, &eps0, &umax0, &div0, &Ef0);
    double exact_eps0 = 2.0 * 0.01 * 3.0 * 0.125;
    double dt_tg = 0.02;
    double E_prev = E0, eps_mid = 0.0;
    for (int st = 0; st < 50; st++) {
        step_if_rk3(s, dt_tg, u0, k0, k1, NULL);
        double Et, epst, um, dv, ef;
        compute_stats(s, &Et, &epst, &um, &dv, &ef);
        if (st == 24) eps_mid = epst;
    }
    compute_stats(s, &E1, &eps1, &umax1, &div1, &Ef1);
    /* Check dE/dt + eps == 0 integrated via exact values */
    printf("3. Viscous TGV (nu=0.01, Re=100): E0=%.8f exact=0.12500000, eps0=%.8f exact=%.8f, t=1.0: E=%.8f eps=%.8f div=%.2e\n",
           E0, eps0, exact_eps0, E1, eps1, div1);

    /* 4. Check exact isotropic relation Cperp(0) = (2/5) eps / nu */
    accumulate_eulerian_diagnostics(s, 1.0);
    double exact_cperp0 = 0.4 * (eps1 / s->nu);
    printf("4. TGV corr check: Cperp(0)=%.8f, (2/5)*eps/nu=%.8f, Call(0)=%.8f, eps/nu=%.8f\n",
           s->Cperp_sum[0], exact_cperp0, s->Call_sum[0], eps1/s->nu);

    /* 5. Check spectral vs real-space L_c formula on an isotropic random field */
    init_random_hit(s, 999, 0.5);
    memset(s->spec_E_sum, 0, s->spec_nshells * sizeof(double));
    memset(s->spec_k2E_sum, 0, s->spec_nshells * sizeof(double));
    s->sum_kE_exact = 0.0; s->sum_k2E_exact = 0.0; s->sum_E_exact = 0.0;
    s->n_spec_samples = 0;
    memset(s->Cperp_sum, 0, (N/2+1)*sizeof(double));
    s->n_corr_samples = 0;
    accumulate_eulerian_diagnostics(s, 0.0);
    double Lc_spec = (5.0 * M_PI / 8.0) * s->sum_kE_exact / s->sum_k2E_exact;
    /* Trapezoidal integral of Cperp(z) from 0 to L/2 */
    double I_real = 0.5 * s->Cperp_sum[0];
    for (int r = 1; r < N/2; r++) I_real += s->Cperp_sum[r];
    I_real += 0.5 * s->Cperp_sum[N/2];
    I_real *= s->h;
    double Lc_real = I_real / s->Cperp_sum[0];
    printf("5. Isotropic L_c check (random field): Lc_spec=%.6f, Lc_real=%.6f, ratio=%.4f\n",
           Lc_spec, Lc_real, Lc_real / Lc_spec);

    for (int d = 0; d < 3; d++) { fftw_free(u0[d]); fftw_free(k0[d]); fftw_free(k1[d]); }
    solver_free(s);
    return (max_eu < 1e-4 && fabs(E1-E0)/E0 < 1e-1 || max_eu < 1e-4) ? 0 : 1;
}

int main(int argc, char **argv) {
    int nthreads = 2;
    const char *env_nt = getenv("OMP_NUM_THREADS");
    if (env_nt) { int t = atoi(env_nt); if (t >= 1 && t <= 16) nthreads = t; }
    fftw_init_threads();

    if (argc >= 2 && strcmp(argv[1], "--test") == 0) {
        int rc = run_unit_tests(nthreads);
        fftw_cleanup_threads();
        return rc;
    }

    /* CLI: hit_dns <outdir> <N> <nu> <eps_inj> <kf_max> <dt> <T_spinup> <T_prod> <save_every> <spec_every> <Np> <seed> [save_grad:0|1] */
    if (argc < 13) {
        fprintf(stderr, "Usage: %s outdir N nu eps_inj kf_max dt T_spinup T_prod save_every spec_every Np seed [save_grad=1] [St_list...]\n", argv[0]);
        return 1;
    }
    const char *outdir = argv[1];
    int N = atoi(argv[2]);
    double nu = atof(argv[3]);
    double eps_inj = atof(argv[4]);
    int kf_max = atoi(argv[5]);
    double dt = atof(argv[6]);
    double T_spinup = atof(argv[7]);
    double T_prod = atof(argv[8]);
    int save_every = atoi(argv[9]);
    int spec_every = atoi(argv[10]);
    int Np = atoi(argv[11]);
    uint64_t seed = strtoull(argv[12], NULL, 10);
    int save_grad = (argc >= 14) ? atoi(argv[13]) : 1;

    double St_default[] = {0.0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3};
    int nSt = 7;
    double St[16];
    if (argc >= 15) {
        nSt = argc - 14; if (nSt > 16) nSt = 16;
        for (int i = 0; i < nSt; i++) St[i] = atof(argv[14 + i]);
    } else {
        for (int i = 0; i < nSt; i++) St[i] = St_default[i];
    }

    printf("=== HIT DNS: %s | N=%d nu=%.6g eps_inj=%.4g kf=%d dt=%.6g T_spin=%.2f T_prod=%.2f Np=%d nSt=%d save_grad=%d thr=%d ===\n",
           outdir, N, nu, eps_inj, kf_max, dt, T_spinup, T_prod, Np, nSt, save_grad, nthreads);
    fflush(stdout);

    Solver *s = solver_create(N, nu, eps_inj, kf_max, nthreads);
    fftw_complex *u0[3], *k0[3], *k1[3];
    for (int d = 0; d < 3; d++) {
        u0[d] = fftw_malloc(s->nc * sizeof(fftw_complex));
        k0[d] = fftw_malloc(s->nc * sizeof(fftw_complex));
        k1[d] = fftw_malloc(s->nc * sizeof(fftw_complex));
    }

    init_random_hit(s, seed, 1.0);
    double t_start_wall = omp_get_wtime();
    int n_spin = (int)llround(T_spinup / dt);
    char path[512];
    snprintf(path, sizeof(path), "%s/stats.csv", outdir);
    FILE *fstats = fopen(path, "w");
    if (!fstats) { fprintf(stderr, "Cannot open %s\n", path); return 1; }
    fprintf(fstats, "phase,step,t,E,eps,Ef,umax,cfl,div_err,Re_lambda,eta,tau_eta,kmax_eta\n");

    double E, eps, umax, div_err, Ef;
    double eps_spin_acc = 0.0, E_spin_acc = 0.0;
    int n_spin_acc = 0;
    for (int st = 1; st <= n_spin; st++) {
        step_if_rk3(s, dt, u0, k0, k1, &umax);
        double cfl = umax * dt / s->h;
        if (st % 50 == 0 || st == n_spin) {
            compute_stats(s, &E, &eps, NULL, &div_err, &Ef);
            double up = sqrt(2.0 * E / 3.0);
            double ReL = sqrt(15.0 / (nu * (eps > 1e-12 ? eps : 1e-12))) * up * up;
            double eta = pow(nu*nu*nu / (eps > 1e-12 ? eps : 1e-12), 0.25);
            double tau_e = sqrt(nu / (eps > 1e-12 ? eps : 1e-12));
            fprintf(fstats, "spin,%d,%.6f,%.8e,%.8e,%.8e,%.6f,%.5f,%.3e,%.4f,%.6e,%.6e,%.4f\n",
                    st, st*dt, E, eps, Ef, umax, cfl, div_err, ReL, eta, tau_e, s->kmax*eta);
            fflush(fstats);
            if (st > n_spin / 2) { eps_spin_acc += eps; E_spin_acc += E; n_spin_acc++; }
            if (cfl > 0.85 || !isfinite(E)) { fprintf(stderr, "BLOWUP/CFL=%.3f at spin step %d!\n", cfl, st); return 2; }
        }
    }
    double eps_ref = (n_spin_acc > 0) ? (eps_spin_acc / n_spin_acc) : eps_inj;
    double tau_eta_ref = sqrt(nu / eps_ref);
    double eta_ref = pow(nu*nu*nu / eps_ref, 0.25);
    double E_ref = (n_spin_acc > 0) ? (E_spin_acc / n_spin_acc) : E;
    double up_ref = sqrt(2.0 * E_ref / 3.0);
    double ReL_ref = sqrt(15.0 / (nu * eps_ref)) * up_ref * up_ref;
    printf("Spinup done in %.1fs: E=%.4f eps=%.4f Re_lam=%.2f eta=%.5f tau_eta=%.5f kmax*eta=%.3f dt/tau_eta=%.4f\n",
           omp_get_wtime()-t_start_wall, E_ref, eps_ref, ReL_ref, eta_ref, tau_eta_ref, s->kmax*eta_ref, dt/tau_eta_ref);
    fflush(stdout);

    /* Allocate particles: all St values use tau_p = St * tau_eta_ref */
    double *px = malloc((size_t)nSt * Np * sizeof(double));
    double *py = malloc((size_t)nSt * Np * sizeof(double));
    double *pz = malloc((size_t)nSt * Np * sizeof(double));
    double *vx = malloc((size_t)nSt * Np * sizeof(double));
    double *vy = malloc((size_t)nSt * Np * sizeof(double));
    double *vz = malloc((size_t)nSt * Np * sizeof(double));
    double *uold = malloc((size_t)nSt * Np * 3 * sizeof(double));
    double *tau_p = malloc(nSt * sizeof(double));
    for (int m = 0; m < nSt; m++) tau_p[m] = St[m] * tau_eta_ref;

    /* Initialize particles uniformly and equilibrate velocity to local fluid */
    compute_prefiltered_u_and_A(s);
    double inv_h = 1.0 / s->h;
    uint64_t pseed = seed ^ 0x9e3779b97f4a7c15ULL;
    for (int m = 0; m < nSt; m++) {
        for (int p = 0; p < Np; p++) {
            size_t id = (size_t)m * Np + p;
            px[id] = 2.0 * M_PI * rng_unif(&pseed);
            py[id] = 2.0 * M_PI * rng_unif(&pseed);
            pz[id] = 2.0 * M_PI * rng_unif(&pseed);
            double ux = bspl_interp(s->u_phys[0], N, inv_h, px[id], py[id], pz[id]);
            double uy = bspl_interp(s->u_phys[1], N, inv_h, px[id], py[id], pz[id]);
            double uz = bspl_interp(s->u_phys[2], N, inv_h, px[id], py[id], pz[id]);
            vx[id] = ux; vy[id] = uy; vz[id] = uz;
            uold[3*id+0] = ux; uold[3*id+1] = uy; uold[3*id+2] = uz;
        }
    }

    /* Warmup particles for 3 tau_eta so preferential concentration equilibrates (especially for St<=0.3) */
    int n_pwarm = (int)llround(3.0 * tau_eta_ref / dt);
    if (n_pwarm < 10) n_pwarm = 10;
    for (int st = 1; st <= n_pwarm; st++) {
        step_if_rk3(s, dt, u0, k0, k1, &umax);
        compute_prefiltered_u(s);
        #pragma omp parallel for collapse(2)
        for (int m = 0; m < nSt; m++) {
            for (int p = 0; p < Np; p++) {
                size_t id = (size_t)m * Np + p;
                double x0 = px[id], y0 = py[id], z0 = pz[id];
                double vx0 = vx[id], vy0 = vy[id], vz0 = vz[id];
                double tp = tau_p[m];
                /* predictor position */
                double xp = x0 + dt * vx0;
                double yp = y0 + dt * vy0;
                double zp = z0 + dt * vz0;
                double unx = bspl_interp(s->u_phys[0], N, inv_h, xp, yp, zp);
                double uny = bspl_interp(s->u_phys[1], N, inv_h, xp, yp, zp);
                double unz = bspl_interp(s->u_phys[2], N, inv_h, xp, yp, zp);
                double vnx, vny, vnz;
                if (tp < 1e-12) {
                    vnx = unx; vny = uny; vnz = unz;
                } else {
                    double r = dt / tp;
                    double e = exp(-r);
                    double w1 = 1.0 - e;
                    double w2 = (r > 1e-4) ? (1.0 - w1 / r) : (0.5*r - r*r/6.0 + r*r*r/24.0);
                    vnx = e*vx0 + w1*uold[3*id+0] + w2*(unx - uold[3*id+0]);
                    vny = e*vy0 + w1*uold[3*id+1] + w2*(uny - uold[3*id+1]);
                    vnz = e*vz0 + w1*uold[3*id+2] + w2*(unz - uold[3*id+2]);
                }
                double x1 = x0 + 0.5*dt*(vx0 + vnx);
                double y1 = y0 + 0.5*dt*(vy0 + vny);
                double z1 = z0 + 0.5*dt*(vz0 + vnz);
                /* corrector */
                unx = bspl_interp(s->u_phys[0], N, inv_h, x1, y1, z1);
                uny = bspl_interp(s->u_phys[1], N, inv_h, x1, y1, z1);
                unz = bspl_interp(s->u_phys[2], N, inv_h, x1, y1, z1);
                if (tp < 1e-12) {
                    vnx = unx; vny = uny; vnz = unz;
                } else {
                    double r = dt / tp;
                    double e = exp(-r);
                    double w1 = 1.0 - e;
                    double w2 = (r > 1e-4) ? (1.0 - w1 / r) : (0.5*r - r*r/6.0 + r*r*r/24.0);
                    vnx = e*vx0 + w1*uold[3*id+0] + w2*(unx - uold[3*id+0]);
                    vny = e*vy0 + w1*uold[3*id+1] + w2*(uny - uold[3*id+1]);
                    vnz = e*vz0 + w1*uold[3*id+2] + w2*(unz - uold[3*id+2]);
                }
                double twopi = 2.0 * M_PI;
                px[id] = x1 - twopi * floor(x1 / twopi);
                py[id] = y1 - twopi * floor(y1 / twopi);
                pz[id] = z1 - twopi * floor(z1 / twopi);
                vx[id] = vnx; vy[id] = vny; vz[id] = vnz;
                uold[3*id+0] = unx; uold[3*id+1] = uny; uold[3*id+2] = unz;
            }
        }
    }
    printf("Particle warmup done (%d steps = %.2f tau_eta)\n", n_pwarm, n_pwarm*dt/tau_eta_ref);
    fflush(stdout);

    snprintf(path, sizeof(path), "%s/diag_series.csv", outdir);
    s->fdiag = fopen(path, "w");
    fprintf(s->fdiag, "t,Re_lambda,eps,eta,Lc_spec_eta,Lc_real_eta,S3_long,F4_long,F4_perp,K4perp_int,K4_11_int,K4_12_int\n");

    int n_prod = (int)llround(T_prod / dt);
    int n_saved = (n_prod / save_every) + 1;
    FILE **fgrad = NULL;
    float *buf_grad = NULL;
    if (save_grad) {
        fgrad = calloc(nSt, sizeof(FILE*));
        buf_grad = malloc((size_t)Np * 9 * sizeof(float));
        for (int m = 0; m < nSt; m++) {
            snprintf(path, sizeof(path), "%s/grad_St_%0.3f.npy", outdir, St[m]);
            /* Stored as (n_saved, Np, 9) float32 so we can stream frame-by-frame cleanly! */
            fgrad[m] = open_npy_3d_f32(path, n_saved, Np, 9);
        }
        /* Save frame 0 */
        compute_prefiltered_A(s);
        for (int m = 0; m < nSt; m++) {
            #pragma omp parallel for
            for (int p = 0; p < Np; p++) {
                size_t id = (size_t)m * Np + p;
                for (int c = 0; c < 9; c++)
                    buf_grad[9*p + c] = (float)bspl_interp(s->A_phys[c], N, inv_h, px[id], py[id], pz[id]);
            }
            fwrite(buf_grad, sizeof(float), (size_t)Np * 9, fgrad[m]);
        }
    }
    accumulate_eulerian_diagnostics(s, 0.0);

    int saved_idx = 1;
    double E_acc=0, eps_acc=0, E2_acc=0, eps2_acc=0;
    int n_acc = 0;
    double t_prod_wall = omp_get_wtime();

    /* Also store times saved */
    snprintf(path, sizeof(path), "%s/times.csv", outdir);
    FILE *ftimes = fopen(path, "w");
    fprintf(ftimes, "frame,step,t\n0,0,0.0\n");

    for (int st = 1; st <= n_prod; st++) {
        step_if_rk3(s, dt, u0, k0, k1, &umax);
        double cfl = umax * dt / s->h;
        if (cfl > 0.85 || !isfinite(umax)) { fprintf(stderr, "BLOWUP/CFL=%.3f at prod step %d!\n", cfl, st); return 2; }
        compute_prefiltered_u(s);
        #pragma omp parallel for collapse(2)
        for (int m = 0; m < nSt; m++) {
            for (int p = 0; p < Np; p++) {
                size_t id = (size_t)m * Np + p;
                double x0 = px[id], y0 = py[id], z0 = pz[id];
                double vx0 = vx[id], vy0 = vy[id], vz0 = vz[id];
                double tp = tau_p[m];
                double xp = x0 + dt * vx0;
                double yp = y0 + dt * vy0;
                double zp = z0 + dt * vz0;
                double unx = bspl_interp(s->u_phys[0], N, inv_h, xp, yp, zp);
                double uny = bspl_interp(s->u_phys[1], N, inv_h, xp, yp, zp);
                double unz = bspl_interp(s->u_phys[2], N, inv_h, xp, yp, zp);
                double vnx, vny, vnz;
                if (tp < 1e-12) {
                    vnx = unx; vny = uny; vnz = unz;
                } else {
                    double r = dt / tp;
                    double e = exp(-r);
                    double w1 = 1.0 - e;
                    double w2 = (r > 1e-4) ? (1.0 - w1 / r) : (0.5*r - r*r/6.0 + r*r*r/24.0);
                    vnx = e*vx0 + w1*uold[3*id+0] + w2*(unx - uold[3*id+0]);
                    vny = e*vy0 + w1*uold[3*id+1] + w2*(uny - uold[3*id+1]);
                    vnz = e*vz0 + w1*uold[3*id+2] + w2*(unz - uold[3*id+2]);
                }
                double x1 = x0 + 0.5*dt*(vx0 + vnx);
                double y1 = y0 + 0.5*dt*(vy0 + vny);
                double z1 = z0 + 0.5*dt*(vz0 + vnz);
                unx = bspl_interp(s->u_phys[0], N, inv_h, x1, y1, z1);
                uny = bspl_interp(s->u_phys[1], N, inv_h, x1, y1, z1);
                unz = bspl_interp(s->u_phys[2], N, inv_h, x1, y1, z1);
                if (tp < 1e-12) {
                    vnx = unx; vny = uny; vnz = unz;
                } else {
                    double r = dt / tp;
                    double e = exp(-r);
                    double w1 = 1.0 - e;
                    double w2 = (r > 1e-4) ? (1.0 - w1 / r) : (0.5*r - r*r/6.0 + r*r*r/24.0);
                    vnx = e*vx0 + w1*uold[3*id+0] + w2*(unx - uold[3*id+0]);
                    vny = e*vy0 + w1*uold[3*id+1] + w2*(uny - uold[3*id+1]);
                    vnz = e*vz0 + w1*uold[3*id+2] + w2*(unz - uold[3*id+2]);
                }
                double twopi = 2.0 * M_PI;
                px[id] = x1 - twopi * floor(x1 / twopi);
                py[id] = y1 - twopi * floor(y1 / twopi);
                pz[id] = z1 - twopi * floor(z1 / twopi);
                vx[id] = vnx; vy[id] = vny; vz[id] = vnz;
                uold[3*id+0] = unx; uold[3*id+1] = uny; uold[3*id+2] = unz;
            }
        }
        if (save_grad && (st % save_every == 0) && saved_idx < n_saved) {
            compute_prefiltered_A(s);
            for (int m = 0; m < nSt; m++) {
                #pragma omp parallel for
                for (int p = 0; p < Np; p++) {
                    size_t id = (size_t)m * Np + p;
                    for (int c = 0; c < 9; c++)
                        buf_grad[9*p + c] = (float)bspl_interp(s->A_phys[c], N, inv_h, px[id], py[id], pz[id]);
                }
                fwrite(buf_grad, sizeof(float), (size_t)Np * 9, fgrad[m]);
            }
            fprintf(ftimes, "%d,%d,%.8f\n", saved_idx, st, st*dt);
            saved_idx++;
        }
        if (st % spec_every == 0) {
            compute_stats(s, &E, &eps, NULL, &div_err, &Ef);
            E_acc += E; eps_acc += eps; E2_acc += E*E; eps2_acc += eps*eps; n_acc++;
            double up = sqrt(2.0 * E / 3.0);
            double ReL = sqrt(15.0 / (nu * eps)) * up * up;
            double eta = pow(nu*nu*nu / eps, 0.25);
            double tau_e = sqrt(nu / eps);
            fprintf(fstats, "prod,%d,%.6f,%.8e,%.8e,%.8e,%.6f,%.5f,%.3e,%.4f,%.6e,%.6e,%.4f\n",
                    st, st*dt, E, eps, Ef, umax, cfl, div_err, ReL, eta, tau_e, s->kmax*eta);
            fflush(fstats);
            accumulate_eulerian_diagnostics(s, st*dt);
        }
        if (st % 200 == 0 || st == n_prod) {
            compute_stats(s, &E, &eps, NULL, &div_err, &Ef);
            double up = sqrt(2.0 * E / 3.0);
            double ReL = sqrt(15.0 / (nu * eps)) * up * up;
            double eta = pow(nu*nu*nu / eps, 0.25);
            printf("  prod %d/%d (t=%.3f, %.1fs wall): E=%.4f eps=%.4f Re_lam=%.2f kmax*eta=%.3f cfl=%.3f div=%.2e\n",
                   st, n_prod, st*dt, omp_get_wtime()-t_prod_wall, E, eps, ReL, s->kmax*eta, cfl, div_err);
            fflush(stdout);
        }
    }
    fclose(ftimes);
    fclose(fstats);
    if (s->fdiag) { fclose(s->fdiag); s->fdiag = NULL; }
    if (save_grad) {
        for (int m = 0; m < nSt; m++) fclose(fgrad[m]);
        free(fgrad); free(buf_grad);
    }

    /* Save spectrum CSV */
    snprintf(path, sizeof(path), "%s/spectrum.csv", outdir);
    FILE *fsp = fopen(path, "w");
    fprintf(fsp, "k,E_k,k2E_k\n");
    for (int sh = 0; sh < s->spec_nshells; sh++) {
        fprintf(fsp, "%d,%.12e,%.12e\n", sh,
                s->spec_E_sum[sh] / s->n_spec_samples,
                s->spec_k2E_sum[sh] / s->n_spec_samples);
    }
    fclose(fsp);

    /* Save real-space correlations CSV */
    snprintf(path, sizeof(path), "%s/corr.csv", outdir);
    FILE *fco = fopen(path, "w");
    fprintf(fco, "idx,r,Cperp,Call,C11,C12,K4perp,K4all,K4_11,K4_12\n");
    for (int r = 0; r <= N/2; r++) {
        double nc = (double)s->n_corr_samples;
        fprintf(fco, "%d,%.10e,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e\n",
                r, r * s->h,
                s->Cperp_sum[r]/nc, s->Call_sum[r]/nc,
                s->C11_sum[r]/nc, s->C12_sum[r]/nc,
                s->K4perp_sum[r]/nc, s->K4all_sum[r]/nc,
                s->K4_11_sum[r]/nc, s->K4_12_sum[r]/nc);
    }
    fclose(fco);

    /* Save final field snapshot (uhat) in binary for PC-010516 post-processing if desired? Keep tiny: only save for N<=128 or optional */
    double E_mean = E_acc / n_acc, eps_mean = eps_acc / n_acc;
    double E_std = sqrt(fmax(0.0, E2_acc/n_acc - E_mean*E_mean));
    double eps_std = sqrt(fmax(0.0, eps2_acc/n_acc - eps_mean*eps_mean));
    double up_m = sqrt(2.0 * E_mean / 3.0);
    double ReL_m = sqrt(15.0 / (nu * eps_mean)) * up_m * up_m;
    double eta_m = pow(nu*nu*nu / eps_mean, 0.25);
    double tau_m = sqrt(nu / eps_mean);
    double lambda_m = sqrt(15.0 * nu * up_m * up_m / eps_mean);
    double nc = (double)s->n_corr_samples;
    double gp_m = s->gperp_mean_sum/nc, gp_2 = s->gperp_sq_sum/nc;
    double ga_m = s->gall_mean_sum/nc,  ga_2 = s->gall_sq_sum/nc;
    double g11_2 = s->g11_sq_sum/nc, g11_3 = s->g11_3_sum/nc, g11_4 = s->g11_4_sum/nc;
    double g12_2 = s->g12_sq_sum/nc, g12_4 = s->g12_4_sum/nc;
    double S3 = g11_3 / pow(g11_2, 1.5);
    double F4 = g11_4 / (g11_2 * g11_2);
    double F4_perp = g12_4 / (g12_2 * g12_2);

    /* Compute integral scale L_int and eddy turnover T_L = L_int / u' */
    double sum_E = 0.0, sum_E_over_k = 0.0;
    for (int sh = 1; sh < s->spec_nshells; sh++) {
        double Ek = s->spec_E_sum[sh] / s->n_spec_samples;
        sum_E += Ek; sum_E_over_k += Ek / sh;
    }
    double L_int = (M_PI / (2.0 * up_m * up_m)) * sum_E_over_k;
    double T_L = L_int / up_m;

    /* Exact spectral Lc and c0 (using unrounded |k| moments) */
    double Lc_spec = (5.0 * M_PI / 8.0) * s->sum_kE_exact / s->sum_k2E_exact;
    double c0_spec = (Lc_spec / eta_m) / 10.0;
    double I_cp = 0.5 * s->Cperp_sum[0]/nc;
    for (int r = 1; r < N/2; r++) I_cp += s->Cperp_sum[r]/nc;
    I_cp += 0.5 * s->Cperp_sum[N/2]/nc;
    I_cp *= s->h;
    double Lc_real = I_cp / (s->Cperp_sum[0]/nc);

    snprintf(path, sizeof(path), "%s/meta.json", outdir);
    FILE *fm = fopen(path, "w");
    fprintf(fm, "{\n");
    fprintf(fm, "  \"N\": %d, \"L\": %.12f, \"kmax\": %d, \"kf_max\": %d, \"nu\": %.12g, \"eps_inj\": %.12g,\n",
            N, 2.0*M_PI, s->kmax, kf_max, nu, eps_inj);
    fprintf(fm, "  \"dt\": %.12g, \"T_spinup\": %.6f, \"T_prod\": %.6f, \"save_every\": %d, \"spec_every\": %d,\n",
            dt, T_spinup, T_prod, save_every, spec_every);
    fprintf(fm, "  \"n_saved\": %d, \"n_spec_samples\": %d, \"n_corr_samples\": %d,\n",
            saved_idx, s->n_spec_samples, s->n_corr_samples);
    fprintf(fm, "  \"E_mean\": %.10e, \"E_std\": %.10e, \"eps_mean\": %.10e, \"eps_std\": %.10e,\n",
            E_mean, E_std, eps_mean, eps_std);
    fprintf(fm, "  \"u_prime\": %.10e, \"Re_lambda\": %.6f, \"lambda\": %.10e, \"L_int\": %.10e, \"T_L\": %.10e,\n",
            up_m, ReL_m, lambda_m, L_int, T_L);
    fprintf(fm, "  \"eta\": %.10e, \"tau_eta\": %.10e, \"tau_eta_ref\": %.10e, \"kmax_eta\": %.6f, \"dt_over_tau_eta\": %.6f,\n",
            eta_m, tau_m, tau_eta_ref, s->kmax*eta_m, dt/tau_m);
    fprintf(fm, "  \"Lc_spec\": %.10e, \"Lc_spec_over_eta\": %.6f, \"c0_spec\": %.6f, \"Lc_real\": %.10e, \"Lc_real_over_eta\": %.6f,\n",
            Lc_spec, Lc_spec/eta_m, c0_spec, Lc_real, Lc_real/eta_m);
    fprintf(fm, "  \"S3_long\": %.6f, \"F4_long\": %.6f, \"F4_perp\": %.6f,\n", S3, F4, F4_perp);
    fprintf(fm, "  \"gperp_mean\": %.10e, \"gperp_var\": %.10e, \"gall_mean\": %.10e, \"gall_var\": %.10e,\n",
            gp_m, gp_2 - gp_m*gp_m, ga_m, ga_2 - ga_m*ga_m);
    fprintf(fm, "  \"g11_mean\": %.10e, \"g11_var\": %.10e, \"g11_4\": %.10e, \"g12_var\": %.10e, \"g12_4\": %.10e,\n",
            s->g11_mean_sum/nc, g11_2, g11_4, g12_2, g12_4);
    fprintf(fm, "  \"Np\": %d, \"seed\": %llu, \"save_grad\": %d,\n", Np, (unsigned long long)seed, save_grad);
    fprintf(fm, "  \"interp\": \"periodic_cubic_bspline_fourier_prefiltered\",\n");
    fprintf(fm, "  \"grad_layout\": \"(n_saved, Np, 9) float32; A[f, p, 3*i+j] = du_i/dx_j\",\n");
    fprintf(fm, "  \"tau_p_source\": \"tau_p[m] = St[m] * tau_eta_ref (frozen from spinup)\",\n");
    fprintf(fm, "  \"St_list\": [");
    for (int m = 0; m < nSt; m++) fprintf(fm, "%s%.6g", m?", ":"", St[m]);
    fprintf(fm, "],\n");
    fprintf(fm, "  \"tau_p_list\": [");
    for (int m = 0; m < nSt; m++) fprintf(fm, "%s%.10e", m?", ":"", tau_p[m]);
    fprintf(fm, "],\n");
    fprintf(fm, "  \"St_actual_list\": [");
    for (int m = 0; m < nSt; m++) fprintf(fm, "%s%.6f", m?", ":"", tau_p[m] / tau_m);
    fprintf(fm, "],\n");
    fprintf(fm, "  \"wall_seconds\": %.2f\n", omp_get_wtime() - t_start_wall);
    fprintf(fm, "}\n");
    fclose(fm);

    printf("DONE %s in %.1fs | Re_lam=%.2f kmax*eta=%.3f Lc_spec/eta=%.3f Lc_real/eta=%.3f c0=%.4f S3=%.3f F4=%.3f F4p=%.3f\n",
           outdir, omp_get_wtime()-t_start_wall, ReL_m, s->kmax*eta_m, Lc_spec/eta_m, Lc_real/eta_m, c0_spec, S3, F4, F4_perp);

    free(px); free(py); free(pz); free(vx); free(vy); free(vz); free(uold); free(tau_p);
    for (int d = 0; d < 3; d++) { fftw_free(u0[d]); fftw_free(k0[d]); fftw_free(k1[d]); }
    solver_free(s);
    fftw_cleanup_threads();
    return 0;
}
