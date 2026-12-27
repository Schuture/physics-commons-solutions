/*
 * rot_dns.c — 3D Triply-Periodic Rotating Incompressible Navier-Stokes
 * Pseudospectral Solver + Exact Helical Triadic Energy-Transfer Analyzer
 *
 * Build:
 *   gcc -O3 -march=native -fopenmp -o rot_dns rot_dns.c \
 *       /usr/lib/x86_64-linux-gnu/libfftw3_omp.so.3 \
 *       /usr/lib/x86_64-linux-gnu/libfftw3.so.3 -lm
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <sys/stat.h>
#include <omp.h>
#include "fftw3_min.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---- Deterministic xoshiro256** PRNG ---- */
typedef struct { uint64_t s[4]; } rng_t;

static inline uint64_t rotl64(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void rng_seed(rng_t *r, uint64_t seed) {
    for (int i = 0; i < 4; i++) r->s[i] = splitmix64(&seed);
}

static inline uint64_t rng_next(rng_t *r) {
    const uint64_t res = rotl64(r->s[1] * 5, 7) * 9;
    const uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0]; r->s[3] ^= r->s[1];
    r->s[1] ^= r->s[2]; r->s[0] ^= r->s[3];
    r->s[2] ^= t; r->s[3] = rotl64(r->s[3], 45);
    return res;
}

static inline double rng_uniform(rng_t *r) {
    return (rng_next(r) >> 11) * (1.0 / 9007199254740992.0);
}

static void rng_gauss2(rng_t *r, double *g1, double *g2) {
    double u1 = rng_uniform(r);
    if (u1 < 1e-16) u1 = 1e-16;
    double u2 = rng_uniform(r);
    double mag = sqrt(-2.0 * log(u1));
    double ang = 2.0 * M_PI * u2;
    *g1 = mag * cos(ang);
    *g2 = mag * sin(ang);
}

/* ---- Damping types (acting ONLY on kz=0 slow modes) ---- */
typedef enum {
    DAMP_NONE = 0,
    DAMP_HYPO = 1,
    DAMP_EKMAN = 2,
    DAMP_EKMAN_LOWK = 3
} damp_t;

/* ---- Detuning histogram configuration ---- */
#define NBINS_DW 64
#define DW_LOG_MIN (-4.5)  /* log10(dw / (2*Omega)) min */
#define DW_LOG_MAX (0.4)   /* log10(dw / (2*Omega)) max -> ~2.5*(2*Omega) */

static inline int dw_to_bin(double dw, double two_Omega) {
    if (dw <= 1e-13) return 0; /* exact resonance Delta_omega == 0 */
    double scale = (two_Omega > 1e-12) ? two_Omega : 1.0;
    double x = dw / scale;
    double lx = log10(x);
    if (lx < DW_LOG_MIN) return 1;
    int b = 1 + (int)((lx - DW_LOG_MIN) / (DW_LOG_MAX - DW_LOG_MIN) * (NBINS_DW - 2));
    if (b < 1) b = 1;
    if (b >= NBINS_DW) b = NBINS_DW - 1;
    return b;
}

static double bin_upper_edge(int b, double two_Omega) {
    double scale = (two_Omega > 1e-12) ? two_Omega : 1.0;
    if (b == 0) return 0.0;
    if (b == NBINS_DW - 1) return 10.0 * scale;
    double lx = DW_LOG_MIN + ((double)b / (NBINS_DW - 2)) * (DW_LOG_MAX - DW_LOG_MIN);
    return pow(10.0, lx) * scale;
}

/* ---- Solver parameters ---- */
typedef struct {
    int N;
    int kmax;
    int nzc;
    size_t nspec;
    size_t nphys;
    double Omega;
    double nu;
    double nu4;
    damp_t damp_type;
    double alpha_ls;
    int hypo_p;
    double kd_ls;
    double eps_f;
    double kf;
    double dkf;
    double dt;
    int nsteps;
    int stat_step;
    int snap_every;
    int ts_every;
    int nthreads;
    uint64_t seed;
    int remove_2d_until;
    int save_snap;
    char outdir[256];
    char init_file[256];
} params_t;

/* ---- Solver workspace ---- */
typedef struct {
    params_t P;
    double complex *u[3];
    double complex *u_tmp[3];
    double complex *k1[3], *k2[3], *k3[3];
    double complex *spec_buf;
    double *ur[3];
    double *wr[3];
    fftw_plan plan_c2r;
    fftw_plan plan_r2c;
    int *kvec;
    uint8_t *active;
    double *damp_rate;
    double *damp_visc;
    double *damp_ls;
    double *omega_k;
    double *exp_half, *exp_full;
    double *cos_half, *sin_half;
    double *cos_full, *sin_full;
    int *forced_idx;
    int n_forced_pos;
    rng_t rng;
} solver_t;

static inline size_t sidx(int N, int nzc, int ix, int iy, int iz) {
    return ((size_t)ix * N + iy) * nzc + iz;
}

static inline int kwrap(int k, int N) {
    int r = k % N;
    return (r < 0) ? r + N : r;
}

/* Exact Craya-Herring / Waleffe basis */
static inline void helical_basis(int kx, int ky, int kz, double e1[3], double e2[3]) {
    double kp2 = (double)kx*kx + (double)ky*ky;
    double k2 = kp2 + (double)kz*kz;
    double k = sqrt(k2);
    if (kp2 > 0.0) {
        double kp = sqrt(kp2);
        e1[0] = -ky / kp;
        e1[1] =  kx / kp;
        e1[2] =  0.0;
        double inv = 1.0 / (k * kp);
        e2[0] = -kx * kz * inv;
        e2[1] = -ky * kz * inv;
        e2[2] =  kp / k;
    } else {
        e1[0] = (kz >= 0) ? 1.0 : -1.0;
        e1[1] = 0.0;
        e1[2] = 0.0;
        e2[0] = 0.0;
        e2[1] = 1.0;
        e2[2] = 0.0;
    }
}

static inline void project_helical(int kx, int ky, int kz,
                                   double complex ux, double complex uy, double complex uz,
                                   double complex *ap, double complex *am) {
    double e1[3], e2[3];
    helical_basis(kx, ky, kz, e1, e2);
    double complex u1 = e1[0]*ux + e1[1]*uy + e1[2]*uz;
    double complex u2 = e2[0]*ux + e2[1]*uy + e2[2]*uz;
    const double invs2 = 0.70710678118654752440;
    *ap = (u2 + I * u1) * invs2;
    *am = (u2 - I * u1) * invs2;
}

/* ---- Initialize & free solver ---- */
static void solver_init(solver_t *S, const params_t *P_in) {
    memset(S, 0, sizeof(*S));
    S->P = *P_in;
    int N = S->P.N;
    S->P.kmax = (N - 1) / 3;
    S->P.nzc = N / 2 + 1;
    S->P.nspec = (size_t)N * N * S->P.nzc;
    S->P.nphys = (size_t)N * N * N;

    omp_set_num_threads(S->P.nthreads);
    fftw_init_threads();
    fftw_plan_with_nthreads(S->P.nthreads);

    for (int c = 0; c < 3; c++) {
        S->u[c]     = (double complex *)fftw_malloc(sizeof(double complex) * S->P.nspec);
        S->u_tmp[c] = (double complex *)fftw_malloc(sizeof(double complex) * S->P.nspec);
        S->k1[c]    = (double complex *)fftw_malloc(sizeof(double complex) * S->P.nspec);
        S->k2[c]    = (double complex *)fftw_malloc(sizeof(double complex) * S->P.nspec);
        S->k3[c]    = (double complex *)fftw_malloc(sizeof(double complex) * S->P.nspec);
        S->ur[c]    = (double *)fftw_malloc(sizeof(double) * S->P.nphys);
        S->wr[c]    = (double *)fftw_malloc(sizeof(double) * S->P.nphys);
        memset(S->u[c], 0, sizeof(double complex) * S->P.nspec);
    }
    S->spec_buf = (double complex *)fftw_malloc(sizeof(double complex) * S->P.nspec);

    S->plan_c2r = fftw_plan_dft_c2r_3d(N, N, N, (fftw_complex *)S->spec_buf, S->ur[0], FFTW_MEASURE);
    S->plan_r2c = fftw_plan_dft_r2c_3d(N, N, N, S->wr[0], (fftw_complex *)S->spec_buf, FFTW_MEASURE);

    S->kvec = (int *)malloc(sizeof(int) * N);
    for (int i = 0; i < N; i++) S->kvec[i] = (i <= N / 2) ? i : i - N;

    S->active    = (uint8_t *)calloc(S->P.nspec, 1);
    S->damp_rate = (double *)calloc(S->P.nspec, sizeof(double));
    S->damp_visc = (double *)calloc(S->P.nspec, sizeof(double));
    S->damp_ls   = (double *)calloc(S->P.nspec, sizeof(double));
    S->omega_k   = (double *)calloc(S->P.nspec, sizeof(double));
    S->exp_half  = (double *)malloc(sizeof(double) * S->P.nspec);
    S->exp_full  = (double *)malloc(sizeof(double) * S->P.nspec);
    S->cos_half  = (double *)malloc(sizeof(double) * S->P.nspec);
    S->sin_half  = (double *)malloc(sizeof(double) * S->P.nspec);
    S->cos_full  = (double *)malloc(sizeof(double) * S->P.nspec);
    S->sin_full  = (double *)malloc(sizeof(double) * S->P.nspec);

    int kmax2 = S->P.kmax * S->P.kmax;
    int cap_f = 8192;
    S->forced_idx = (int *)malloc(sizeof(int) * cap_f);
    S->n_forced_pos = 0;

    for (int ix = 0; ix < N; ix++) {
        int kx = S->kvec[ix];
        for (int iy = 0; iy < N; iy++) {
            int ky = S->kvec[iy];
            for (int iz = 0; iz < S->P.nzc; iz++) {
                int kz = iz;
                size_t id = sidx(N, S->P.nzc, ix, iy, iz);
                int k2 = kx*kx + ky*ky + kz*kz;
                if (k2 > 0 && k2 <= kmax2) {
                    S->active[id] = 1;
                    double k = sqrt((double)k2);
                    double dv = S->P.nu * (double)k2;
                    if (S->P.nu4 > 0.0) {
                        double k4 = (double)k2 * (double)k2;
                        dv += S->P.nu4 * k4 * k4;
                    }
                    double dls = 0.0;
                    if (kz == 0) {
                        double kp2 = (double)kx*kx + (double)ky*ky;
                        double kp = sqrt(kp2);
                        if (S->P.damp_type == DAMP_HYPO) {
                            double inv = 1.0 / kp2;
                            double fac = 1.0;
                            for (int p = 0; p < S->P.hypo_p; p++) fac *= inv;
                            dls = S->P.alpha_ls * fac;
                        } else if (S->P.damp_type == DAMP_EKMAN) {
                            dls = S->P.alpha_ls;
                        } else if (S->P.damp_type == DAMP_EKMAN_LOWK) {
                            if (kp <= S->P.kd_ls + 1e-12) dls = S->P.alpha_ls;
                        }
                    }
                    S->damp_visc[id] = dv;
                    S->damp_ls[id] = dls;
                    double d = dv + dls;
                    S->damp_rate[id] = d;
                    S->omega_k[id] = (kz > 0) ? (2.0 * S->P.Omega * kz / k) : 0.0;

                    S->exp_half[id] = exp(-d * 0.5 * S->P.dt);
                    S->exp_full[id] = exp(-d * S->P.dt);
                    double wh = S->omega_k[id] * 0.5 * S->P.dt;
                    double wf = S->omega_k[id] * S->P.dt;
                    S->cos_half[id] = cos(wh);
                    S->sin_half[id] = sin(wh);
                    S->cos_full[id] = cos(wf);
                    S->sin_full[id] = sin(wf);

                    if (kz > 0 && fabs(k - S->P.kf) <= S->P.dkf + 1e-12) {
                        if (S->n_forced_pos >= cap_f) {
                            cap_f *= 2;
                            S->forced_idx = (int *)realloc(S->forced_idx, sizeof(int) * cap_f);
                        }
                        S->forced_idx[S->n_forced_pos++] = (int)id;
                    }
                } else {
                    S->exp_half[id] = S->exp_full[id] = 0.0;
                    S->cos_half[id] = S->cos_full[id] = 1.0;
                    S->sin_half[id] = S->sin_full[id] = 0.0;
                }
            }
        }
    }
    rng_seed(&S->rng, S->P.seed);
}

static void solver_free(solver_t *S) {
    fftw_destroy_plan(S->plan_c2r);
    fftw_destroy_plan(S->plan_r2c);
    for (int c = 0; c < 3; c++) {
        fftw_free(S->u[c]); fftw_free(S->u_tmp[c]);
        fftw_free(S->k1[c]); fftw_free(S->k2[c]); fftw_free(S->k3[c]);
        fftw_free(S->ur[c]); fftw_free(S->wr[c]);
    }
    fftw_free(S->spec_buf);
    free(S->kvec); free(S->active); free(S->damp_rate);
    free(S->damp_visc); free(S->damp_ls); free(S->omega_k);
    free(S->exp_half); free(S->exp_full);
    free(S->cos_half); free(S->sin_half); free(S->cos_full); free(S->sin_full);
    free(S->forced_idx);
}

/* Enforce exact Hermitian symmetry on kz=0, solenoidal projection, dealiasing */
static void enforce_constraints(solver_t *S, double complex *u[3]) {
    int N = S->P.N, nzc = S->P.nzc;
    for (int ix = 0; ix < N; ix++) {
        int kx = S->kvec[ix];
        int ix_neg = kwrap(-kx, N);
        for (int iy = 0; iy < N; iy++) {
            int ky = S->kvec[iy];
            int iy_neg = kwrap(-ky, N);
            size_t id = sidx(N, nzc, ix, iy, 0);
            if (!S->active[id]) {
                u[0][id] = u[1][id] = u[2][id] = 0.0;
            } else if (kx > 0 || (kx == 0 && ky > 0)) {
                size_t idm = sidx(N, nzc, ix_neg, iy_neg, 0);
                for (int c = 0; c < 3; c++) {
                    double complex avg = 0.5 * (u[c][id] + conj(u[c][idm]));
                    u[c][id] = avg;
                    u[c][idm] = conj(avg);
                }
            }
        }
    }
    #pragma omp parallel for schedule(static)
    for (int ix = 0; ix < N; ix++) {
        double kx = (double)S->kvec[ix];
        for (int iy = 0; iy < N; iy++) {
            double ky = (double)S->kvec[iy];
            for (int iz = 0; iz < nzc; iz++) {
                size_t id = sidx(N, nzc, ix, iy, iz);
                if (!S->active[id]) {
                    u[0][id] = u[1][id] = u[2][id] = 0.0;
                } else {
                    double kz = (double)iz;
                    double invk2 = 1.0 / (kx*kx + ky*ky + kz*kz);
                    double complex kdotu = kx*u[0][id] + ky*u[1][id] + kz*u[2][id];
                    u[0][id] -= kdotu * kx * invk2;
                    u[1][id] -= kdotu * ky * invk2;
                    u[2][id] -= kdotu * kz * invk2;
                }
            }
        }
    }
}

/* Compute nonlinear term: out = P_k [ F( u x omega ) ] (exact Lamb-vector, dealiased) */
static void compute_nonlinear(solver_t *S, double complex *in[3], double complex *out[3]) {
    int N = S->P.N, nzc = S->P.nzc;
    size_t nspec = S->P.nspec, nphys = S->P.nphys;
    double inv_nphys = 1.0 / (double)nphys;

    /* 1. u_hat -> ur[0..2] */
    for (int c = 0; c < 3; c++) {
        memcpy(S->spec_buf, in[c], sizeof(double complex) * nspec);
        fftw_execute_dft_c2r(S->plan_c2r, (fftw_complex *)S->spec_buf, S->ur[c]);
    }

    /* 2. omega_hat = i k x u_hat -> wr[0..2] */
    for (int c = 0; c < 3; c++) {
        #pragma omp parallel for schedule(static)
        for (int ix = 0; ix < N; ix++) {
            double kx = (double)S->kvec[ix];
            for (int iy = 0; iy < N; iy++) {
                double ky = (double)S->kvec[iy];
                for (int iz = 0; iz < nzc; iz++) {
                    size_t id = sidx(N, nzc, ix, iy, iz);
                    if (!S->active[id]) {
                        S->spec_buf[id] = 0.0;
                    } else {
                        double kz = (double)iz;
                        double complex wv;
                        if (c == 0)      wv = I * (ky * in[2][id] - kz * in[1][id]);
                        else if (c == 1) wv = I * (kz * in[0][id] - kx * in[2][id]);
                        else             wv = I * (kx * in[1][id] - ky * in[0][id]);
                        S->spec_buf[id] = wv;
                    }
                }
            }
        }
        fftw_execute_dft_c2r(S->plan_c2r, (fftw_complex *)S->spec_buf, S->wr[c]);
    }

    /* 3. Physical-space cross product: wr = u x omega (overwriting wr in-place) */
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < nphys; i++) {
        double ux = S->ur[0][i], uy = S->ur[1][i], uz = S->ur[2][i];
        double wx = S->wr[0][i], wy = S->wr[1][i], wz = S->wr[2][i];
        S->wr[0][i] = (uy * wz - uz * wy) * inv_nphys;
        S->wr[1][i] = (uz * wx - ux * wz) * inv_nphys;
        S->wr[2][i] = (ux * wy - uy * wx) * inv_nphys;
    }

    /* 4. r2c transform wr[0..2] -> out[0..2] */
    for (int c = 0; c < 3; c++) {
        fftw_execute_dft_r2c(S->plan_r2c, S->wr[c], (fftw_complex *)out[c]);
    }

    /* 5. Dealiasing + solenoidal projection */
    #pragma omp parallel for schedule(static)
    for (int ix = 0; ix < N; ix++) {
        double kx = (double)S->kvec[ix];
        for (int iy = 0; iy < N; iy++) {
            double ky = (double)S->kvec[iy];
            for (int iz = 0; iz < nzc; iz++) {
                size_t id = sidx(N, nzc, ix, iy, iz);
                if (!S->active[id]) {
                    out[0][id] = out[1][id] = out[2][id] = 0.0;
                } else {
                    double kz = (double)iz;
                    double invk2 = 1.0 / (kx*kx + ky*ky + kz*kz);
                    double complex kdotw = kx*out[0][id] + ky*out[1][id] + kz*out[2][id];
                    out[0][id] -= kdotw * kx * invk2;
                    out[1][id] -= kdotw * ky * invk2;
                    out[2][id] -= kdotw * kz * invk2;
                }
            }
        }
    }
}

/* Exact linear propagator E(tau) acting on a solenoidal vector (vx,vy,vz) at wavevector (kx,ky,kz):
 *   E(tau) v = exp(-d*tau) * [ cos(w*tau) v - sin(w*tau) (k_hat x v) ]
 * Exact for both Coriolis oscillation (eigenvalues +-2*Omega*kz/k) and dissipation!
 */
static inline void apply_prop_c(double kx, double ky, double kz, double invk,
                                double ex, double cs, double sn,
                                double complex vx, double complex vy, double complex vz,
                                double complex *ox, double complex *oy, double complex *oz) {
    double complex cx = (ky * vz - kz * vy) * invk;
    double complex cy = (kz * vx - kx * vz) * invk;
    double complex cz = (kx * vy - ky * vx) * invk;
    *ox = ex * (cs * vx - sn * cx);
    *oy = ex * (cs * vy - sn * cy);
    *oz = ex * (cs * vz - sn * cz);
}

/* 3rd-order Integrating-Factor Kutta RK3 step */
static void step_ifrk3(solver_t *S, int remove_2d) {
    int N = S->P.N, nzc = S->P.nzc;
    double dt = S->P.dt;

    /* Stage 1: k1 = N(u) */
    compute_nonlinear(S, S->u, S->k1);

    /* u_tmp = E(dt/2) * (u + (dt/2) * k1) */
    #pragma omp parallel for schedule(static)
    for (int ix = 0; ix < N; ix++) {
        double kx = (double)S->kvec[ix];
        for (int iy = 0; iy < N; iy++) {
            double ky = (double)S->kvec[iy];
            for (int iz = 0; iz < nzc; iz++) {
                size_t id = sidx(N, nzc, ix, iy, iz);
                if (!S->active[id] || (remove_2d && iz == 0)) {
                    S->u_tmp[0][id] = S->u_tmp[1][id] = S->u_tmp[2][id] = 0.0;
                } else {
                    double kz = (double)iz;
                    double invk = 1.0 / sqrt(kx*kx + ky*ky + kz*kz);
                    double complex vx = S->u[0][id] + 0.5*dt*S->k1[0][id];
                    double complex vy = S->u[1][id] + 0.5*dt*S->k1[1][id];
                    double complex vz = S->u[2][id] + 0.5*dt*S->k1[2][id];
                    apply_prop_c(kx, ky, kz, invk,
                                 S->exp_half[id], S->cos_half[id], S->sin_half[id],
                                 vx, vy, vz,
                                 &S->u_tmp[0][id], &S->u_tmp[1][id], &S->u_tmp[2][id]);
                }
            }
        }
    }

    /* Stage 2: k2 = N(u_tmp) */
    compute_nonlinear(S, S->u_tmp, S->k2);

    /* u_tmp = E(dt)*(u - dt*k1) + 2*dt*E(dt/2)*k2 */
    #pragma omp parallel for schedule(static)
    for (int ix = 0; ix < N; ix++) {
        double kx = (double)S->kvec[ix];
        for (int iy = 0; iy < N; iy++) {
            double ky = (double)S->kvec[iy];
            for (int iz = 0; iz < nzc; iz++) {
                size_t id = sidx(N, nzc, ix, iy, iz);
                if (!S->active[id] || (remove_2d && iz == 0)) {
                    S->u_tmp[0][id] = S->u_tmp[1][id] = S->u_tmp[2][id] = 0.0;
                } else {
                    double kz = (double)iz;
                    double invk = 1.0 / sqrt(kx*kx + ky*ky + kz*kz);
                    double complex ax, ay, az, bx, by, bz;
                    apply_prop_c(kx, ky, kz, invk,
                                 S->exp_full[id], S->cos_full[id], S->sin_full[id],
                                 S->u[0][id] - dt*S->k1[0][id],
                                 S->u[1][id] - dt*S->k1[1][id],
                                 S->u[2][id] - dt*S->k1[2][id],
                                 &ax, &ay, &az);
                    apply_prop_c(kx, ky, kz, invk,
                                 S->exp_half[id], S->cos_half[id], S->sin_half[id],
                                 2.0*dt*S->k2[0][id], 2.0*dt*S->k2[1][id], 2.0*dt*S->k2[2][id],
                                 &bx, &by, &bz);
                    S->u_tmp[0][id] = ax + bx;
                    S->u_tmp[1][id] = ay + by;
                    S->u_tmp[2][id] = az + bz;
                }
            }
        }
    }

    /* Stage 3: k3 = N(u_tmp) */
    compute_nonlinear(S, S->u_tmp, S->k3);

    /* Final combine: u_new = E(dt)*(u + (dt/6)*k1) + (4*dt/6)*E(dt/2)*k2 + (dt/6)*k3 */
    const double dt6 = dt / 6.0;
    const double dt23 = (2.0 * dt) / 3.0;
    #pragma omp parallel for schedule(static)
    for (int ix = 0; ix < N; ix++) {
        double kx = (double)S->kvec[ix];
        for (int iy = 0; iy < N; iy++) {
            double ky = (double)S->kvec[iy];
            for (int iz = 0; iz < nzc; iz++) {
                size_t id = sidx(N, nzc, ix, iy, iz);
                if (!S->active[id] || (remove_2d && iz == 0)) {
                    S->u[0][id] = S->u[1][id] = S->u[2][id] = 0.0;
                } else {
                    double kz = (double)iz;
                    double invk = 1.0 / sqrt(kx*kx + ky*ky + kz*kz);
                    double complex ax, ay, az, bx, by, bz;
                    apply_prop_c(kx, ky, kz, invk,
                                 S->exp_full[id], S->cos_full[id], S->sin_full[id],
                                 S->u[0][id] + dt6*S->k1[0][id],
                                 S->u[1][id] + dt6*S->k1[1][id],
                                 S->u[2][id] + dt6*S->k1[2][id],
                                 &ax, &ay, &az);
                    apply_prop_c(kx, ky, kz, invk,
                                 S->exp_half[id], S->cos_half[id], S->sin_half[id],
                                 dt23*S->k2[0][id], dt23*S->k2[1][id], dt23*S->k2[2][id],
                                 &bx, &by, &bz);
                    S->u[0][id] = ax + bx + dt6*S->k3[0][id];
                    S->u[1][id] = ay + by + dt6*S->k3[1][id];
                    S->u[2][id] = az + bz + dt6*S->k3[2][id];
                }
            }
        }
    }
}

/* Strictly 3D (kz > 0 only) white-in-time zero-helicity stochastic forcing */
static double add_forcing(solver_t *S) {
    if (S->P.eps_f <= 0.0 || S->n_forced_pos == 0) return 0.0;
    int N = S->P.N, nzc = S->P.nzc;
    /* Total forced wavevectors = 2 * n_forced_pos (counting +k and -k).
     * For each kz>0 mode id, energy contribution is (1/2)*2*(|da^+|^2 + |da^-|^2) = |da^+|^2 + |da^-|^2.
     * With da^s = sigma * (g1 + i*g2)/sqrt(2), <|da^s|^2> = sigma^2,
     * so total <Delta E> = n_forced_pos * 2 * sigma^2 = eps_f * dt -> sigma = sqrt(eps_f * dt / (2 * n_forced_pos)).
     */
    double sigma = sqrt(S->P.eps_f * S->P.dt / (2.0 * (double)S->n_forced_pos));
    const double invs2 = 0.70710678118654752440;
    double dE_realized = 0.0;

    for (int m = 0; m < S->n_forced_pos; m++) {
        size_t id = (size_t)S->forced_idx[m];
        int iz = (int)(id % nzc);
        int tmp = (int)(id / nzc);
        int iy = tmp % N;
        int ix = tmp / N;
        int kx = S->kvec[ix], ky = S->kvec[iy], kz = iz;

        double e1[3], e2[3];
        helical_basis(kx, ky, kz, e1, e2);

        double g1, g2, g3, g4;
        rng_gauss2(&S->rng, &g1, &g2);
        rng_gauss2(&S->rng, &g3, &g4);
        double complex dap = sigma * invs2 * (g1 + I * g2);
        double complex dam = sigma * invs2 * (g3 + I * g4);

        /* du = dap * h^+ + dam * h^- = ((dap+dam)*e2 - i*(dap-dam)*e1)/sqrt(2) */
        double complex c2 = (dap + dam) * invs2;
        double complex c1 = -I * (dap - dam) * invs2;
        double complex dux = c1 * e1[0] + c2 * e2[0];
        double complex duy = c1 * e1[1] + c2 * e2[1];
        double complex duz = c1 * e1[2] + c2 * e2[2];

        double e_old = creal(S->u[0][id]*conj(S->u[0][id]) +
                             S->u[1][id]*conj(S->u[1][id]) +
                             S->u[2][id]*conj(S->u[2][id]));
        S->u[0][id] += dux;
        S->u[1][id] += duy;
        S->u[2][id] += duz;
        double e_new = creal(S->u[0][id]*conj(S->u[0][id]) +
                             S->u[1][id]*conj(S->u[1][id]) +
                             S->u[2][id]*conj(S->u[2][id]));
        dE_realized += (e_new - e_old); /* weight = 2 * 1/2 = 1 for kz > 0 */
    }
    return dE_realized / S->P.dt;
}

/* ---- Global diagnostics ---- */
typedef struct {
    double E_tot, E_3D, E_2Dh, E_2Dv, E_k1;
    double H_tot;
    double D_visc_tot, D_visc_3D, D_visc_2Dh, D_ls_2Dh, D_visc_2Dv, D_ls_2Dv;
    double Z_2Dh; /* 2D horizontal enstrophy: sum k_perp^2 E_2Dh(k) */
    double u_rms_3D, u_rms_2Dh;
    double max_div;
} glob_diag_t;

static void compute_globals(solver_t *S, glob_diag_t *G) {
    memset(G, 0, sizeof(*G));
    int N = S->P.N, nzc = S->P.nzc;
    double E3 = 0, E2h = 0, E2v = 0, Ek1 = 0, Ht = 0;
    double Dv3 = 0, Dv2h = 0, Dls2h = 0, Dv2v = 0, Dls2v = 0, Z2h = 0, mdiv = 0;

    #pragma omp parallel for reduction(+:E3,E2h,E2v,Ek1,Ht,Dv3,Dv2h,Dls2h,Dv2v,Dls2v,Z2h) reduction(max:mdiv) schedule(static)
    for (int ix = 0; ix < N; ix++) {
        double kx = (double)S->kvec[ix];
        for (int iy = 0; iy < N; iy++) {
            double ky = (double)S->kvec[iy];
            for (int iz = 0; iz < nzc; iz++) {
                size_t id = sidx(N, nzc, ix, iy, iz);
                if (!S->active[id]) continue;
                double kz = (double)iz;
                double w = (iz == 0) ? 0.5 : 1.0; /* energy = w * |u|^2 */
                double complex ux = S->u[0][id], uy = S->u[1][id], uz = S->u[2][id];
                double eh = creal(ux*conj(ux) + uy*conj(uy));
                double ev = creal(uz*conj(uz));
                double e2 = eh + ev;
                double dv = S->damp_visc[id];
                double dls = S->damp_ls[id];

                double complex wx = I*(ky*uz - kz*uy);
                double complex wy = I*(kz*ux - kx*uz);
                double complex wz = I*(kx*uy - ky*ux);
                double hel = creal(conj(ux)*wx + conj(uy)*wy + conj(uz)*wz);
                Ht += 2.0 * w * hel; /* H = <u . omega> = sum_all u*.w */

                double div = cabs(kx*ux + ky*uy + kz*uz);
                if (div > mdiv) mdiv = div;

                if (iz == 0) {
                    double kp2 = kx*kx + ky*ky;
                    E2h += w * eh;
                    E2v += w * ev;
                    if (kp2 <= 2.25) Ek1 += w * eh; /* k_perp = 1 and sqrt(2) shell */
                    Z2h += w * kp2 * eh;
                    Dv2h += 2.0 * w * dv * eh;
                    Dls2h += 2.0 * w * dls * eh;
                    Dv2v += 2.0 * w * dv * ev;
                    Dls2v += 2.0 * w * dls * ev;
                } else {
                    E3 += w * e2;
                    Dv3 += 2.0 * w * dv * e2;
                }
            }
        }
    }
    G->E_3D = E3; G->E_2Dh = E2h; G->E_2Dv = E2v; G->E_k1 = Ek1;
    G->E_tot = E3 + E2h + E2v;
    G->H_tot = Ht;
    G->D_visc_3D = Dv3; G->D_visc_2Dh = Dv2h; G->D_ls_2Dh = Dls2h;
    G->D_visc_2Dv = Dv2v; G->D_ls_2Dv = Dls2v;
    G->D_visc_tot = Dv3 + Dv2h + Dv2v;
    G->Z_2Dh = Z2h;
    G->u_rms_3D = sqrt(2.0 * E3);
    G->u_rms_2Dh = sqrt(2.0 * E2h);
    G->max_div = mdiv;
}

/* ---- Exact Helical Triadic Transfer & Spectral Budget Diagnostics ---- */
typedef struct {
    int kmax;
    int n_snaps;
    /* Shell spectra (index 0..kmax) */
    double *E3D_k;
    double *E2Dh_k;
    double *E2Dv_k;
    double *Dvisc_2Dh_k;
    double *Dls_2Dh_k;
    double *Ttot_2Dh_k;    /* direct pseudospectral total NL transfer into E_2Dh(k_perp) */
    double *T2D2D_h_k;     /* direct pseudospectral 2D-2D transfer into E_2Dh(k_perp) */
    double *T3D2D_dir_k;   /* Ttot_2Dh - T2D2D_h (exact check against triad sum!) */
    double *T3D2D_v_dir_k; /* direct 3D->2D vertical transfer */

    /* Exact helical triad decompositions (accumulated over snapshots) */
    double *T_triad_hom_k;    /* homochiral (s_p = s_q) per k_perp */
    double *T_triad_het_k;    /* heterochiral (s_p = -s_q) per k_perp */
    double *T_triad_nonloc_hom_k; /* k_perp < 0.5*min(p,q) */
    double *T_triad_nonloc_het_k;
    double *T_triad_mid_hom_k;    /* 0.5 <= k_perp/min(p,q) < 1.0 */
    double *T_triad_mid_het_k;
    double *T_triad_loc_hom_k;    /* k_perp >= min(p,q) */
    double *T_triad_loc_het_k;

    /* Full 2D matrix: T[k_perp][dw_bin] for homochiral and heterochiral! */
    double *T_k_dw_hom;  /* size (kmax+1) * NBINS_DW */
    double *T_k_dw_het;  /* size (kmax+1) * NBINS_DW */

    /* Exact resonant (dw == 0) abs max check */
    double max_abs_exact_res;
    double max_shell_mismatch;

    /* Axisymmetric 3D modal spectrum E_3D(kp_bin, kz) for analytical EDQNM evaluation */
    double *E3D_kp_kz_p; /* size (kmax+1)*(kmax+1) for s=+1 */
    double *E3D_kp_kz_m; /* size (kmax+1)*(kmax+1) for s=-1 */
    double *N3D_kp_kz;   /* mode count per (kp_bin, kz) */
} triad_acc_t;

static void triad_acc_init(triad_acc_t *A, int kmax) {
    memset(A, 0, sizeof(*A));
    A->kmax = kmax;
    int K = kmax + 1;
    A->E3D_k = (double *)calloc(K, sizeof(double));
    A->E2Dh_k = (double *)calloc(K, sizeof(double));
    A->E2Dv_k = (double *)calloc(K, sizeof(double));
    A->Dvisc_2Dh_k = (double *)calloc(K, sizeof(double));
    A->Dls_2Dh_k = (double *)calloc(K, sizeof(double));
    A->Ttot_2Dh_k = (double *)calloc(K, sizeof(double));
    A->T2D2D_h_k = (double *)calloc(K, sizeof(double));
    A->T3D2D_dir_k = (double *)calloc(K, sizeof(double));
    A->T3D2D_v_dir_k = (double *)calloc(K, sizeof(double));
    A->T_triad_hom_k = (double *)calloc(K, sizeof(double));
    A->T_triad_het_k = (double *)calloc(K, sizeof(double));
    A->T_triad_nonloc_hom_k = (double *)calloc(K, sizeof(double));
    A->T_triad_nonloc_het_k = (double *)calloc(K, sizeof(double));
    A->T_triad_mid_hom_k = (double *)calloc(K, sizeof(double));
    A->T_triad_mid_het_k = (double *)calloc(K, sizeof(double));
    A->T_triad_loc_hom_k = (double *)calloc(K, sizeof(double));
    A->T_triad_loc_het_k = (double *)calloc(K, sizeof(double));
    A->T_k_dw_hom = (double *)calloc((size_t)K * NBINS_DW, sizeof(double));
    A->T_k_dw_het = (double *)calloc((size_t)K * NBINS_DW, sizeof(double));
    A->E3D_kp_kz_p = (double *)calloc((size_t)K * K, sizeof(double));
    A->E3D_kp_kz_m = (double *)calloc((size_t)K * K, sizeof(double));
    A->N3D_kp_kz   = (double *)calloc((size_t)K * K, sizeof(double));
}

static void triad_acc_free(triad_acc_t *A) {
    free(A->E3D_k); free(A->E2Dh_k); free(A->E2Dv_k);
    free(A->Dvisc_2Dh_k); free(A->Dls_2Dh_k);
    free(A->Ttot_2Dh_k); free(A->T2D2D_h_k);
    free(A->T3D2D_dir_k); free(A->T3D2D_v_dir_k);
    free(A->T_triad_hom_k); free(A->T_triad_het_k);
    free(A->T_triad_nonloc_hom_k); free(A->T_triad_nonloc_het_k);
    free(A->T_triad_mid_hom_k); free(A->T_triad_mid_het_k);
    free(A->T_triad_loc_hom_k); free(A->T_triad_loc_het_k);
    free(A->T_k_dw_hom); free(A->T_k_dw_het);
    free(A->E3D_kp_kz_p); free(A->E3D_kp_kz_m); free(A->N3D_kp_kz);
}

/* Compact 2D slow mode descriptor */
typedef struct {
    int kx, ky, kbin;
    double kp;
    double e1[2]; /* e1_z = 0 */
    double complex uh;
} mode2d_t;

/* Compact 3D wave mode descriptor (on a fixed pz > 0 slice) */
typedef struct {
    int px, py;
    double p;
    double complex ap, am;
    double complex hp[3], hm[3];
} mode3d_t;

typedef struct {
    double T_3D2D_tot;
    double T_hom_tot;
    double T_het_tot;
    double T_nonloc_tot;
    double T_nr_002; /* dw <= 0.02 * 2*Omega */
    double T_nr_005; /* dw <= 0.05 * 2*Omega */
    double T_nr_010; /* dw <= 0.10 * 2*Omega */
    double T_nr_020; /* dw <= 0.20 * 2*Omega */
    double T_nr_050; /* dw <= 0.50 * 2*Omega */
    double T_exact_res;
    double T_2D2D_sum;
    double Z_2D2D_sum;
    double max_shell_err;
} snap_summary_t;

/* Run exact pseudospectral + exact helical triadic decomposition on current S->u */
static void analyze_snapshot(solver_t *S, triad_acc_t *A, snap_summary_t *sum_out) {
    int N = S->P.N, nzc = S->P.nzc, kmax = S->P.kmax;
    int K = kmax + 1;
    double two_Omega = 2.0 * S->P.Omega;

    /* --- Part A: Direct pseudospectral total & 2D-2D nonlinear transfers --- */
    /* k1 = N(u_full) */
    compute_nonlinear(S, S->u, S->k1);

    /* u_tmp = 2D horizontal only (kz == 0, ux, uy, uz=0) */
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < S->P.nspec; i++) {
        S->u_tmp[0][i] = S->u_tmp[1][i] = S->u_tmp[2][i] = 0.0;
    }
    for (int ix = 0; ix < N; ix++) {
        for (int iy = 0; iy < N; iy++) {
            size_t id = sidx(N, nzc, ix, iy, 0);
            if (S->active[id]) {
                S->u_tmp[0][id] = S->u[0][id];
                S->u_tmp[1][id] = S->u[1][id];
            }
        }
    }
    /* k2 = N(u_2Dh) */
    compute_nonlinear(S, S->u_tmp, S->k2);

    /* Also compute 2D-only full (including uz) to separate 3D->2D vertical transfer */
    for (int ix = 0; ix < N; ix++) {
        for (int iy = 0; iy < N; iy++) {
            size_t id = sidx(N, nzc, ix, iy, 0);
            if (S->active[id]) S->u_tmp[2][id] = S->u[2][id];
        }
    }
    compute_nonlinear(S, S->u_tmp, S->k3);

    double *dir_3d2d = (double *)calloc(K, sizeof(double));
    double *tri_hom  = (double *)calloc(K, sizeof(double));
    double *tri_het  = (double *)calloc(K, sizeof(double));
    double sum_2d2d = 0.0, sum_Z_2d2d = 0.0;

    /* Accumulate spectra & direct transfers */
    for (int ix = 0; ix < N; ix++) {
        int kx = S->kvec[ix];
        for (int iy = 0; iy < N; iy++) {
            int ky = S->kvec[iy];
            for (int iz = 0; iz < nzc; iz++) {
                size_t id = sidx(N, nzc, ix, iy, iz);
                if (!S->active[id]) continue;
                int kz = iz;
                double k2 = (double)(kx*kx + ky*ky + kz*kz);
                double k = sqrt(k2);
                int kb = (int)llround(k);
                if (kb > kmax) kb = kmax;

                if (iz == 0) {
                    double eh = 0.5 * creal(S->u[0][id]*conj(S->u[0][id]) + S->u[1][id]*conj(S->u[1][id]));
                    double ev = 0.5 * creal(S->u[2][id]*conj(S->u[2][id]));
                    A->E2Dh_k[kb] += eh;
                    A->E2Dv_k[kb] += ev;
                    A->Dvisc_2Dh_k[kb] += 2.0 * S->damp_visc[id] * eh;
                    A->Dls_2Dh_k[kb]   += 2.0 * S->damp_ls[id] * eh;

                    /* d/dt (1/2 |u_h|^2) = Re(u_h^* . NL_h) */
                    double t_tot = creal(conj(S->u[0][id])*S->k1[0][id] + conj(S->u[1][id])*S->k1[1][id]);
                    double t_2d  = creal(conj(S->u[0][id])*S->k2[0][id] + conj(S->u[1][id])*S->k2[1][id]);
                    double t_3d  = t_tot - t_2d;
                    double tv_tot = creal(conj(S->u[2][id])*S->k1[2][id]);
                    double tv_2d  = creal(conj(S->u[2][id])*S->k3[2][id]);

                    A->Ttot_2Dh_k[kb] += t_tot;
                    A->T2D2D_h_k[kb]  += t_2d;
                    A->T3D2D_dir_k[kb] += t_3d;
                    A->T3D2D_v_dir_k[kb] += (tv_tot - tv_2d);
                    dir_3d2d[kb] += t_3d;
                    sum_2d2d += t_2d;
                    sum_Z_2d2d += (double)(kx*kx + ky*ky) * t_2d;
                } else {
                    double complex ap, am;
                    project_helical(kx, ky, kz, S->u[0][id], S->u[1][id], S->u[2][id], &ap, &am);
                    double ep = creal(ap * conj(ap)); /* 2 * (1/2 |ap|^2) for +-kz */
                    double em = creal(am * conj(am));
                    A->E3D_k[kb] += (ep + em);
                    int kpb = (int)llround(sqrt((double)(kx*kx + ky*ky)));
                    if (kpb > kmax) kpb = kmax;
                    size_t idx2 = (size_t)kpb * K + kz;
                    A->E3D_kp_kz_p[idx2] += 0.5 * ep; /* modal energy E_p^+ = (1/2)|a_p^+|^2 */
                    A->E3D_kp_kz_m[idx2] += 0.5 * em;
                    A->N3D_kp_kz[idx2] += 1.0;
                }
            }
        }
    }

    /* --- Part B: Exact Helical Triadic Decomposition of T_{3D->2D,h} --- */
    /* Build compact list of half-plane 2D slow modes (kx > 0, or kx == 0 && ky > 0) */
    int max2d = 2 * kmax * kmax + 4 * kmax + 4;
    mode2d_t *m2d = (mode2d_t *)malloc(sizeof(mode2d_t) * max2d);
    int n2d = 0;
    for (int kx = 0; kx <= kmax; kx++) {
        int ky_min = (kx == 0) ? 1 : -kmax;
        for (int ky = ky_min; ky <= kmax; ky++) {
            int kp2 = kx*kx + ky*ky;
            if (kp2 == 0 || kp2 > kmax * kmax) continue;
            int ix = kwrap(kx, N), iy = kwrap(ky, N);
            size_t id = sidx(N, nzc, ix, iy, 0);
            double kp = sqrt((double)kp2);
            double e1x = -ky / kp, e1y = kx / kp;
            mode2d_t d;
            d.kx = kx; d.ky = ky;
            d.kp = kp;
            d.kbin = (int)llround(kp);
            if (d.kbin > kmax) d.kbin = kmax;
            d.e1[0] = e1x; d.e1[1] = e1y;
            d.uh = e1x * S->u[0][id] + e1y * S->u[1][id];
            m2d[n2d++] = d;
        }
    }

    /* Precompute 2D slice lookup table size (2*kmax+1)^2 for fast r = p - k indexing */
    int span = 2 * kmax + 1;
    int slice_sz = span * span;
    const double invs2 = 0.70710678118654752440;

    /* Thread-local accumulation buffers via OpenMP parallel over pz = 1..kmax */
    int nthr = omp_get_max_threads();
    double *th_hom_k   = (double *)calloc((size_t)nthr * K, sizeof(double));
    double *th_het_k   = (double *)calloc((size_t)nthr * K, sizeof(double));
    double *th_nl_hom  = (double *)calloc((size_t)nthr * K, sizeof(double));
    double *th_nl_het  = (double *)calloc((size_t)nthr * K, sizeof(double));
    double *th_md_hom  = (double *)calloc((size_t)nthr * K, sizeof(double));
    double *th_md_het  = (double *)calloc((size_t)nthr * K, sizeof(double));
    double *th_lc_hom  = (double *)calloc((size_t)nthr * K, sizeof(double));
    double *th_lc_het  = (double *)calloc((size_t)nthr * K, sizeof(double));
    double *th_kdw_hom = (double *)calloc((size_t)nthr * K * NBINS_DW, sizeof(double));
    double *th_kdw_het = (double *)calloc((size_t)nthr * K * NBINS_DW, sizeof(double));
    double *th_exact_res = (double *)calloc((size_t)nthr, sizeof(double));

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        double *my_hom_k  = th_hom_k  + (size_t)tid * K;
        double *my_het_k  = th_het_k  + (size_t)tid * K;
        double *my_nl_hom = th_nl_hom + (size_t)tid * K;
        double *my_nl_het = th_nl_het + (size_t)tid * K;
        double *my_md_hom = th_md_hom + (size_t)tid * K;
        double *my_md_het = th_md_het + (size_t)tid * K;
        double *my_lc_hom = th_lc_hom + (size_t)tid * K;
        double *my_lc_het = th_lc_het + (size_t)tid * K;
        double *my_kdw_hom = th_kdw_hom + (size_t)tid * K * NBINS_DW;
        double *my_kdw_het = th_kdw_het + (size_t)tid * K * NBINS_DW;
        double my_ex_res = 0.0;

        mode3d_t *slice = (mode3d_t *)malloc(sizeof(mode3d_t) * slice_sz);
        int *active_list = (int *)malloc(sizeof(int) * slice_sz);
        uint8_t *is_act = (uint8_t *)malloc(slice_sz);

        #pragma omp for schedule(dynamic, 1)
        for (int pz = 1; pz <= kmax; pz++) {
            int max_pperp2 = kmax * kmax - pz * pz;
            if (max_pperp2 < 0) continue;
            int max_pperp = (int)floor(sqrt((double)max_pperp2));
            memset(is_act, 0, slice_sz);
            int nact = 0;

            /* Precompute helical amplitudes & vectors on this pz slice */
            for (int px = -max_pperp; px <= max_pperp; px++) {
                int py_max = (int)floor(sqrt((double)(max_pperp2 - px * px)));
                int ix = kwrap(px, N);
                for (int py = -py_max; py <= py_max; py++) {
                    int iy = kwrap(py, N);
                    size_t id = sidx(N, nzc, ix, iy, pz);
                    int s_pos = (px + kmax) * span + (py + kmax);
                    is_act[s_pos] = 1;
                    active_list[nact++] = s_pos;

                    double e1[3], e2[3];
                    helical_basis(px, py, pz, e1, e2);
                    double complex ux = S->u[0][id], uy = S->u[1][id], uz = S->u[2][id];
                    double complex u1 = e1[0]*ux + e1[1]*uy + e1[2]*uz;
                    double complex u2 = e2[0]*ux + e2[1]*uy + e2[2]*uz;

                    mode3d_t m;
                    m.px = px; m.py = py;
                    m.p = sqrt((double)(px*px + py*py + pz*pz));
                    m.ap = (u2 + I * u1) * invs2;
                    m.am = (u2 - I * u1) * invs2;
                    for (int c = 0; c < 3; c++) {
                        m.hp[c] = (e2[c] - I * e1[c]) * invs2;
                        m.hm[c] = (e2[c] + I * e1[c]) * invs2;
                    }
                    slice[s_pos] = m;
                }
            }

            /* Loop over all 2D slow modes k and all active 3D modes p on slice pz;
             * partner q = k - p has -q = r = (px-kx, py-ky, +pz) on SAME slice! */
            for (int ik = 0; ik < n2d; ik++) {
                int kx = m2d[ik].kx, ky = m2d[ik].ky, kb = m2d[ik].kbin;
                double kp = m2d[ik].kp;
                double e1x = m2d[ik].e1[0], e1y = m2d[ik].e1[1];
                double complex uhc = conj(m2d[ik].uh);
                double *row_hom = my_kdw_hom + (size_t)kb * NBINS_DW;
                double *row_het = my_kdw_het + (size_t)kb * NBINS_DW;

                for (int ia = 0; ia < nact; ia++) {
                    const mode3d_t *mp = &slice[active_list[ia]];
                    int rx = mp->px - kx;
                    int ry = mp->py - ky;
                    if (rx < -kmax || rx > kmax || ry < -kmax || ry > kmax) continue;
                    int r_pos = (rx + kmax) * span + (ry + kmax);
                    if (!is_act[r_pos]) continue;
                    const mode3d_t *mr = &slice[r_pos];

                    double p = mp->p;
                    double r = mr->p; /* |q| = |r| */
                    double min_pq = (p < r) ? p : r;
                    double loc_ratio = kp / min_pq;
                    int loc_cat = (loc_ratio < 0.5) ? 0 : ((loc_ratio < 1.0) ? 1 : 2);

                    /* Notice: h^{sq}(q) = (h^{sq}(r))^* = h^{-sq}(r), and a_q^{sq} = (a_r^{sq})^*!
                     * For s_p = +1, s_q = +1 (homochiral +): h^+(p) x h^-(r)
                     * For s_p = -1, s_q = -1 (homochiral -): h^-(p) x h^+(r) = (h^+(p) x h^-(r))^*
                     * For s_p = +1, s_q = -1 (heterochiral +-): h^+(p) x h^+(r)
                     * For s_p = -1, s_q = +1 (heterochiral -+): h^-(p) x h^-(r) = (h^+(p) x h^+(r))^*
                     * Factor of 2 for (+k, -k) * factor of 2 for (pz>0, qz<0) / 2 from symmetrization = -2*(sp*p - sq*r).
                     */
                    double complex c_pp_x = mp->hp[1]*mr->hm[2] - mp->hp[2]*mr->hm[1];
                    double complex c_pp_y = mp->hp[2]*mr->hm[0] - mp->hp[0]*mr->hm[2];
                    double complex Ch_pp = e1x * c_pp_x + e1y * c_pp_y;
                    double complex Ch_mm = conj(Ch_pp);

                    double complex c_pm_x = mp->hp[1]*mr->hp[2] - mp->hp[2]*mr->hp[1];
                    double complex c_pm_y = mp->hp[2]*mr->hp[0] - mp->hp[0]*mr->hp[2];
                    double complex Ch_pm = e1x * c_pm_x + e1y * c_pm_y;
                    double complex Ch_mp = conj(Ch_pm);

                    /* Homochiral: (s_p = s_q = +1) and (s_p = s_q = -1) have SAME |dw| */
                    double diff_pr = p - r;
                    double dw_hom = two_Omega * (double)pz * fabs(1.0/p - 1.0/r);
                    int b_hom = dw_to_bin(dw_hom, two_Omega);

                    double t_pp = -2.0 * (+diff_pr) * creal(uhc * mp->ap * conj(mr->ap) * Ch_pp);
                    double t_mm = -2.0 * (-diff_pr) * creal(uhc * mp->am * conj(mr->am) * Ch_mm);
                    double t_hom = t_pp + t_mm;

                    my_hom_k[kb] += t_hom;
                    row_hom[b_hom] += t_hom;
                    if (b_hom == 0) my_ex_res += fabs(t_pp) + fabs(t_mm);
                    if (loc_cat == 0) my_nl_hom[kb] += t_hom;
                    else if (loc_cat == 1) my_md_hom[kb] += t_hom;
                    else my_lc_hom[kb] += t_hom;

                    /* Heterochiral: (s_p = +1, s_q = -1) and (s_p = -1, s_q = +1) have SAME |dw| */
                    double sum_pr = p + r;
                    double dw_het = two_Omega * (double)pz * (1.0/p + 1.0/r);
                    int b_het = dw_to_bin(dw_het, two_Omega);

                    double t_pm = -2.0 * (+sum_pr) * creal(uhc * mp->ap * conj(mr->am) * Ch_pm);
                    double t_mp = -2.0 * (-sum_pr) * creal(uhc * mp->am * conj(mr->ap) * Ch_mp);
                    double t_het = t_pm + t_mp;

                    my_het_k[kb] += t_het;
                    row_het[b_het] += t_het;
                    if (loc_cat == 0) my_nl_het[kb] += t_het;
                    else if (loc_cat == 1) my_md_het[kb] += t_het;
                    else my_lc_het[kb] += t_het;
                }
            }
        }
        th_exact_res[tid] = my_ex_res;
        free(slice); free(active_list); free(is_act);
    }

    /* Reduce thread-local buffers into A and snap summary */
    double tot_ex_res = 0.0, t_nl_s = 0.0;
    double snap_dw[NBINS_DW];
    memset(snap_dw, 0, sizeof(snap_dw));
    for (int t = 0; t < nthr; t++) {
        tot_ex_res += th_exact_res[t];
        for (int k = 0; k < K; k++) {
            size_t off = (size_t)t * K + k;
            tri_hom[k] += th_hom_k[off];
            tri_het[k] += th_het_k[off];
            t_nl_s += th_nl_hom[off] + th_nl_het[off];
            A->T_triad_hom_k[k] += th_hom_k[off];
            A->T_triad_het_k[k] += th_het_k[off];
            A->T_triad_nonloc_hom_k[k] += th_nl_hom[off];
            A->T_triad_nonloc_het_k[k] += th_nl_het[off];
            A->T_triad_mid_hom_k[k] += th_md_hom[off];
            A->T_triad_mid_het_k[k] += th_md_het[off];
            A->T_triad_loc_hom_k[k] += th_lc_hom[off];
            A->T_triad_loc_het_k[k] += th_lc_het[off];
            for (int b = 0; b < NBINS_DW; b++) {
                size_t boff = (size_t)k * NBINS_DW + b;
                double vh = th_kdw_hom[(size_t)t * K * NBINS_DW + boff];
                double ve = th_kdw_het[(size_t)t * K * NBINS_DW + boff];
                A->T_k_dw_hom[boff] += vh;
                A->T_k_dw_het[boff] += ve;
                snap_dw[b] += vh + ve;
            }
        }
    }

    double t_nr_002 = 0, t_nr_005 = 0, t_nr_010 = 0, t_nr_020 = 0, t_nr_050 = 0;
    for (int b = 0; b < NBINS_DW; b++) {
        double r = (two_Omega > 1e-12) ? bin_upper_edge(b, two_Omega) / two_Omega : bin_upper_edge(b, 1.0);
        if (r <= 0.02 + 1e-12) t_nr_002 += snap_dw[b];
        if (r <= 0.05 + 1e-12) t_nr_005 += snap_dw[b];
        if (r <= 0.10 + 1e-12) t_nr_010 += snap_dw[b];
        if (r <= 0.20 + 1e-12) t_nr_020 += snap_dw[b];
        if (r <= 0.50 + 1e-12) t_nr_050 += snap_dw[b];
    }

    double max_err = 0.0, t_hom_s = 0.0, t_het_s = 0.0, t_dir_s = 0.0;
    for (int k = 0; k < K; k++) {
        double err = fabs((tri_hom[k] + tri_het[k]) - dir_3d2d[k]);
        if (err > max_err) max_err = err;
        t_hom_s += tri_hom[k];
        t_het_s += tri_het[k];
        t_dir_s += dir_3d2d[k];
    }
    if (tot_ex_res > A->max_abs_exact_res) A->max_abs_exact_res = tot_ex_res;
    if (max_err > A->max_shell_mismatch) A->max_shell_mismatch = max_err;
    A->n_snaps++;

    if (sum_out) {
        sum_out->T_3D2D_tot = t_dir_s;
        sum_out->T_hom_tot = t_hom_s;
        sum_out->T_het_tot = t_het_s;
        sum_out->T_nonloc_tot = t_nl_s;
        sum_out->T_nr_002 = t_nr_002;
        sum_out->T_nr_005 = t_nr_005;
        sum_out->T_nr_010 = t_nr_010;
        sum_out->T_nr_020 = t_nr_020;
        sum_out->T_nr_050 = t_nr_050;
        sum_out->T_exact_res = tot_ex_res;
        sum_out->T_2D2D_sum = sum_2d2d;
        sum_out->Z_2D2D_sum = sum_Z_2d2d;
        sum_out->max_shell_err = max_err;
    }

    free(dir_3d2d); free(tri_hom); free(tri_het); free(m2d);
    free(th_hom_k); free(th_het_k); free(th_nl_hom); free(th_nl_het);
    free(th_md_hom); free(th_md_het); free(th_lc_hom); free(th_lc_het);
    free(th_kdw_hom); free(th_kdw_het); free(th_exact_res);
}

/* ---- Interaction-picture 3D wave autocorrelation tracker (measures Gamma_DNS directly!) ---- */
#define AC_MAX_LAG 80
#define AC_NBANDS 4
typedef struct {
    int n_modes[AC_NBANDS];
    size_t *idx[AC_NBANDS];
    double *wk[AC_NBANDS];
    int *kx[AC_NBANDS], *ky[AC_NBANDS], *kz[AC_NBANDS];
    /* Ring buffer of recent interaction-picture amplitudes tilde_a^+(t) = a^+(t)*exp(-i*w*t) */
    int cap, count, head;
    double dt_sample;
    double complex *hist_p[AC_NBANDS]; /* [cap * n_modes] */
    double complex *hist_m[AC_NBANDS];
    double C_re[AC_NBANDS][AC_MAX_LAG];
    double C_im[AC_NBANDS][AC_MAX_LAG];
    double C_norm[AC_NBANDS][AC_MAX_LAG];
    int C_cnt[AC_NBANDS][AC_MAX_LAG];
} autocorr_t;

static void autocorr_init(autocorr_t *AC, solver_t *S, double dt_sample) {
    memset(AC, 0, sizeof(*AC));
    AC->cap = AC_MAX_LAG;
    AC->dt_sample = dt_sample;
    int N = S->P.N, nzc = S->P.nzc;
    /* 4 bands of 3D modes around kf and above kf:
     * Band 0: forcing shell fast waves  (|k-kf|<=0.5, |kz|/k >= 0.5)
     * Band 1: forcing shell slow waves  (|k-kf|<=0.5, 0 < |kz|/k < 0.35)
     * Band 2: inertial shell (k ~ 1.6*kf, |kz|/k >= 0.5)
     * Band 3: sub-forcing 3D (k ~ 0.6*kf, kz > 0)
     */
    int max_per_band = 64;
    for (int b = 0; b < AC_NBANDS; b++) {
        AC->idx[b] = (size_t *)malloc(sizeof(size_t) * max_per_band);
        AC->wk[b]  = (double *)malloc(sizeof(double) * max_per_band);
        AC->kx[b]  = (int *)malloc(sizeof(int) * max_per_band);
        AC->ky[b]  = (int *)malloc(sizeof(int) * max_per_band);
        AC->kz[b]  = (int *)malloc(sizeof(int) * max_per_band);
    }
    double kf = S->P.kf;
    for (int ix = 0; ix < N; ix++) {
        int kx = S->kvec[ix];
        for (int iy = 0; iy < N; iy++) {
            int ky = S->kvec[iy];
            for (int iz = 1; iz < nzc; iz++) {
                size_t id = sidx(N, nzc, ix, iy, iz);
                if (!S->active[id]) continue;
                double k = sqrt((double)(kx*kx + ky*ky + iz*iz));
                double cos_t = (double)iz / k;
                int b = -1;
                if (fabs(k - kf) <= 0.5 && cos_t >= 0.5) b = 0;
                else if (fabs(k - kf) <= 0.5 && cos_t < 0.35) b = 1;
                else if (fabs(k - 1.6*kf) <= 0.5 && cos_t >= 0.5) b = 2;
                else if (fabs(k - 0.6*kf) <= 0.6) b = 3;
                if (b >= 0 && AC->n_modes[b] < max_per_band) {
                    int m = AC->n_modes[b]++;
                    AC->idx[b][m] = id;
                    AC->wk[b][m]  = S->omega_k[id];
                    AC->kx[b][m]  = kx; AC->ky[b][m] = ky; AC->kz[b][m] = iz;
                }
            }
        }
    }
    for (int b = 0; b < AC_NBANDS; b++) {
        int nm = AC->n_modes[b] > 0 ? AC->n_modes[b] : 1;
        AC->hist_p[b] = (double complex *)calloc((size_t)AC->cap * nm, sizeof(double complex));
        AC->hist_m[b] = (double complex *)calloc((size_t)AC->cap * nm, sizeof(double complex));
    }
}

static void autocorr_sample(autocorr_t *AC, solver_t *S, double t_now) {
    int slot = AC->head;
    for (int b = 0; b < AC_NBANDS; b++) {
        int nm = AC->n_modes[b];
        if (nm == 0) continue;
        double complex *hp = AC->hist_p[b] + (size_t)slot * nm;
        double complex *hm = AC->hist_m[b] + (size_t)slot * nm;
        for (int m = 0; m < nm; m++) {
            size_t id = AC->idx[b][m];
            double complex ap, am;
            project_helical(AC->kx[b][m], AC->ky[b][m], AC->kz[b][m],
                            S->u[0][id], S->u[1][id], S->u[2][id], &ap, &am);
            double ph = AC->wk[b][m] * t_now;
            /* Interaction picture: remove linear wave phase exp(+i*s*w*t) */
            hp[m] = ap * cexp(-I * ph);
            hm[m] = am * cexp(+I * ph);
        }
        int max_lag = (AC->count < AC->cap) ? AC->count : AC->cap - 1;
        for (int lag = 0; lag <= max_lag; lag++) {
            int prev = (slot - lag + AC->cap) % AC->cap;
            double complex *pp = AC->hist_p[b] + (size_t)prev * nm;
            double complex *pm = AC->hist_m[b] + (size_t)prev * nm;
            double complex sum_c = 0.0;
            double norm = 0.0;
            for (int m = 0; m < nm; m++) {
                sum_c += conj(pp[m]) * hp[m] + conj(pm[m]) * hm[m];
                norm  += creal(conj(pp[m])*pp[m] + conj(pm[m])*pm[m]);
            }
            AC->C_re[b][lag]   += creal(sum_c);
            AC->C_im[b][lag]   += cimag(sum_c);
            AC->C_norm[b][lag] += norm;
            AC->C_cnt[b][lag]  += 1;
        }
    }
    AC->head = (AC->head + 1) % AC->cap;
    AC->count++;
}

static void autocorr_free(autocorr_t *AC) {
    for (int b = 0; b < AC_NBANDS; b++) {
        free(AC->idx[b]); free(AC->wk[b]);
        free(AC->kx[b]); free(AC->ky[b]); free(AC->kz[b]);
        free(AC->hist_p[b]); free(AC->hist_m[b]);
    }
}

/* ---- Snapshot I/O (compact binary of active dealiased modes only) ---- */
static void save_snapshot(solver_t *S, const char *path) {
    FILE *f = fopen(path, "wb");
    if (!f) { perror("save_snapshot"); return; }
    int header[2] = { S->P.N, S->P.kmax };
    fwrite(header, sizeof(int), 2, f);
    fwrite(&S->P.Omega, sizeof(double), 1, f);
    int N = S->P.N, nzc = S->P.nzc;
    for (int ix = 0; ix < N; ix++) {
        for (int iy = 0; iy < N; iy++) {
            for (int iz = 0; iz < nzc; iz++) {
                size_t id = sidx(N, nzc, ix, iy, iz);
                if (S->active[id]) {
                    double buf[6] = {
                        creal(S->u[0][id]), cimag(S->u[0][id]),
                        creal(S->u[1][id]), cimag(S->u[1][id]),
                        creal(S->u[2][id]), cimag(S->u[2][id])
                    };
                    fwrite(buf, sizeof(double), 6, f);
                }
            }
        }
    }
    fclose(f);
}

static int load_snapshot(solver_t *S, const char *path) {
    FILE *f = fopen(path, "rb");
    if (!f) return -1;
    int header[2];
    double om;
    if (fread(header, sizeof(int), 2, f) != 2 || fread(&om, sizeof(double), 1, f) != 1) {
        fclose(f); return -1;
    }
    if (header[0] != S->P.N || header[1] != S->P.kmax) {
        fprintf(stderr, "Snapshot grid mismatch (%d,%d) vs (%d,%d)\n",
                header[0], header[1], S->P.N, S->P.kmax);
        fclose(f); return -1;
    }
    int N = S->P.N, nzc = S->P.nzc;
    for (int ix = 0; ix < N; ix++) {
        for (int iy = 0; iy < N; iy++) {
            for (int iz = 0; iz < nzc; iz++) {
                size_t id = sidx(N, nzc, ix, iy, iz);
                if (S->active[id]) {
                    double buf[6];
                    if (fread(buf, sizeof(double), 6, f) != 6) { fclose(f); return -1; }
                    S->u[0][id] = buf[0] + I * buf[1];
                    S->u[1][id] = buf[2] + I * buf[3];
                    S->u[2][id] = buf[4] + I * buf[5];
                } else {
                    S->u[0][id] = S->u[1][id] = S->u[2][id] = 0.0;
                }
            }
        }
    }
    fclose(f);
    enforce_constraints(S, S->u);
    return 0;
}

/* ---- Write accumulated outputs to outdir ---- */
static void write_outputs(solver_t *S, triad_acc_t *A, autocorr_t *AC) {
    char path[512];
    int K = A->kmax + 1;
    double inv_n = (A->n_snaps > 0) ? (1.0 / (double)A->n_snaps) : 1.0;
    double two_Omega = 2.0 * S->P.Omega;

    /* 1. Shell spectra, 2D budget, chirality & locality decomposition */
    snprintf(path, sizeof(path), "%s/spectra_budget.csv", S->P.outdir);
    FILE *f = fopen(path, "w");
    fprintf(f, "k,E3D,E2Dh,E2Dv,Dvisc_2Dh,Dls_2Dh,Ttot_2Dh,T2D2D_h,Pi2D2D_h,T3D2D_dir,T3D2D_v_dir,"
               "T_hom,T_het,T_nl_hom,T_nl_het,T_mid_hom,T_mid_het,T_loc_hom,T_loc_het\n");
    double pi_2d = 0.0;
    for (int k = 1; k < K; k++) {
        double t2d = A->T2D2D_h_k[k] * inv_n;
        pi_2d -= t2d; /* flux across k+0.5: Pi(k) = -sum_{k'<=k} T_2D2D(k'); negative => inverse cascade! */
        fprintf(f, "%d,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,"
                   "%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e\n",
                k, A->E3D_k[k]*inv_n, A->E2Dh_k[k]*inv_n, A->E2Dv_k[k]*inv_n,
                A->Dvisc_2Dh_k[k]*inv_n, A->Dls_2Dh_k[k]*inv_n,
                A->Ttot_2Dh_k[k]*inv_n, t2d, pi_2d,
                A->T3D2D_dir_k[k]*inv_n, A->T3D2D_v_dir_k[k]*inv_n,
                A->T_triad_hom_k[k]*inv_n, A->T_triad_het_k[k]*inv_n,
                A->T_triad_nonloc_hom_k[k]*inv_n, A->T_triad_nonloc_het_k[k]*inv_n,
                A->T_triad_mid_hom_k[k]*inv_n, A->T_triad_mid_het_k[k]*inv_n,
                A->T_triad_loc_hom_k[k]*inv_n, A->T_triad_loc_het_k[k]*inv_n);
    }
    fclose(f);

    /* 2. Detuning cumulative curves (total, k_perp < kf, k_perp >= kf) */
    snprintf(path, sizeof(path), "%s/triads_detuning.csv", S->P.outdir);
    f = fopen(path, "w");
    fprintf(f, "bin,dw_upper,dw_over_2Omega,T_hom,T_het,T_tot,T_hom_inv,T_het_inv,T_hom_hi,T_het_hi\n");
    int kf_cut = (int)floor(S->P.kf - 0.5);
    for (int b = 0; b < NBINS_DW; b++) {
        double dw_u = bin_upper_edge(b, two_Omega);
        double dw_r = (two_Omega > 1e-12) ? dw_u / two_Omega : dw_u;
        double th = 0, te = 0, thi = 0, tei = 0, thh = 0, teh = 0;
        for (int k = 1; k < K; k++) {
            double vh = A->T_k_dw_hom[(size_t)k * NBINS_DW + b] * inv_n;
            double ve = A->T_k_dw_het[(size_t)k * NBINS_DW + b] * inv_n;
            th += vh; te += ve;
            if (k <= kf_cut) { thi += vh; tei += ve; }
            else             { thh += vh; teh += ve; }
        }
        fprintf(f, "%d,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e\n",
                b, dw_u, dw_r, th, te, th + te, thi, tei, thh, teh);
    }
    fclose(f);

    /* 3. Full (k_perp, dw_bin) matrix for homochiral & heterochiral */
    snprintf(path, sizeof(path), "%s/triads_k_dw.csv", S->P.outdir);
    f = fopen(path, "w");
    fprintf(f, "k,bin,dw_upper,T_hom,T_het\n");
    for (int k = 1; k < K; k++) {
        for (int b = 0; b < NBINS_DW; b++) {
            double vh = A->T_k_dw_hom[(size_t)k * NBINS_DW + b] * inv_n;
            double ve = A->T_k_dw_het[(size_t)k * NBINS_DW + b] * inv_n;
            if (fabs(vh) + fabs(ve) > 0.0) {
                fprintf(f, "%d,%d,%.10e,%.10e,%.10e\n",
                        k, b, bin_upper_edge(b, two_Omega), vh, ve);
            }
        }
    }
    fclose(f);

    /* 4. Axisymmetric 3D modal spectrum E_3D(kp, kz) */
    snprintf(path, sizeof(path), "%s/spec3d_kpkz.csv", S->P.outdir);
    f = fopen(path, "w");
    fprintf(f, "kp,kz,nmodes,E_plus_modal,E_minus_modal\n");
    for (int kp = 0; kp < K; kp++) {
        for (int kz = 1; kz < K; kz++) {
            size_t idx2 = (size_t)kp * K + kz;
            double nm = A->N3D_kp_kz[idx2] * inv_n;
            if (nm > 0.0) {
                fprintf(f, "%d,%d,%.1f,%.10e,%.10e\n",
                        kp, kz, nm,
                        (A->E3D_kp_kz_p[idx2] * inv_n) / nm,
                        (A->E3D_kp_kz_m[idx2] * inv_n) / nm);
            }
        }
    }
    fclose(f);

    /* 5. Interaction-picture autocorrelation for measuring Gamma_DNS */
    if (AC) {
        snprintf(path, sizeof(path), "%s/autocorr.csv", S->P.outdir);
        f = fopen(path, "w");
        fprintf(f, "lag,tau,C0_re,C0_im,C1_re,C1_im,C2_re,C2_im,C3_re,C3_im\n");
        for (int lag = 0; lag < AC_MAX_LAG; lag++) {
            double tau = lag * AC->dt_sample;
            fprintf(f, "%d,%.8e", lag, tau);
            for (int b = 0; b < AC_NBANDS; b++) {
                double nrm = AC->C_norm[b][lag];
                double cr = (nrm > 0.0) ? AC->C_re[b][lag] / nrm : 0.0;
                double ci = (nrm > 0.0) ? AC->C_im[b][lag] / nrm : 0.0;
                fprintf(f, ",%.8e,%.8e", cr, ci);
            }
            fprintf(f, "\n");
        }
        fclose(f);
    }
}

/* ---- Built-in exact verification test suite (--selftest) ---- */
static int run_selftest(int nthreads) {
    printf("=== Running rot_dns exact self-test suite (N=32, threads=%d) ===\n", nthreads);
    int failed = 0;

    /* TEST 1: Exact linear inertial-wave dispersion on an exact nonlinear Beltrami wave */
    {
        params_t P = {0};
        P.N = 32; P.Omega = 17.3; P.nu = 0.0; P.dt = 0.005; P.nthreads = nthreads; P.seed = 1;
        solver_t S;
        solver_init(&S, &P);
        int kx = 2, ky = -3, kz = 4;
        double e1[3], e2[3];
        helical_basis(kx, ky, kz, e1, e2);
        const double invs2 = 0.70710678118654752440;
        double complex a0 = 0.7 - 0.4*I;
        size_t id = sidx(P.N, S.P.nzc, kwrap(kx, P.N), kwrap(ky, P.N), kz);
        for (int c = 0; c < 3; c++) S.u[c][id] = a0 * (e2[c] - I * e1[c]) * invs2; /* s = +1 */
        int nsteps = 100;
        for (int step = 0; step < nsteps; step++) step_ifrk3(&S, 0);
        double complex ap, am;
        project_helical(kx, ky, kz, S.u[0][id], S.u[1][id], S.u[2][id], &ap, &am);
        double k = sqrt((double)(kx*kx + ky*ky + kz*kz));
        double w_exact = 2.0 * P.Omega * kz / k;
        double complex a_exact = a0 * cexp(I * w_exact * (nsteps * P.dt));
        double err = cabs(ap - a_exact) / cabs(a0) + cabs(am) / cabs(a0);
        printf("[TEST 1] Linear inertial-wave dispersion (exact Beltrami mode): rel_err = %.3e %s\n",
               err, (err < 1e-12) ? "PASS" : "FAIL");
        if (err >= 1e-12) failed++;
        solver_free(&S);
    }

    /* TEST 2: Inviscid energy & helicity conservation + dt^3 convergence */
    {
        double errs_E[2], errs_H[2];
        double dts[2] = { 0.0002, 0.0001 };
        for (int it = 0; it < 2; it++) {
            params_t P = {0};
            P.N = 32; P.Omega = 10.0; P.nu = 0.0; P.dt = dts[it]; P.nthreads = nthreads; P.seed = 42;
            solver_t S;
            solver_init(&S, &P);
            /* Initialize random smooth 3D+2D solenoidal field with nonzero helicity */
            int N = P.N, nzc = S.P.nzc;
            for (int ix = 0; ix < N; ix++) {
                int kx = S.kvec[ix];
                for (int iy = 0; iy < N; iy++) {
                    int ky = S.kvec[iy];
                    for (int iz = 0; iz < nzc; iz++) {
                        size_t id = sidx(N, nzc, ix, iy, iz);
                        if (!S.active[id]) continue;
                        double k = sqrt((double)(kx*kx + ky*ky + iz*iz));
                        if (k > 5.0) continue;
                        double amp = 0.03 * exp(-0.3 * k);
                        double e1[3], e2[3];
                        helical_basis(kx, ky, iz, e1, e2);
                        double g1, g2, g3, g4;
                        rng_gauss2(&S.rng, &g1, &g2);
                        rng_gauss2(&S.rng, &g3, &g4);
                        double complex ap = 1.5 * amp * (g1 + I*g2); /* biased -> nonzero H */
                        double complex am = 0.5 * amp * (g3 + I*g4);
                        const double invs2 = 0.70710678118654752440;
                        for (int c = 0; c < 3; c++)
                            S.u[c][id] = (ap*(e2[c]-I*e1[c]) + am*(e2[c]+I*e1[c])) * invs2;
                    }
                }
            }
            enforce_constraints(&S, S.u);
            glob_diag_t G0, G1;
            compute_globals(&S, &G0);
            int nsteps = (int)llround(0.2 / dts[it]);
            for (int step = 0; step < nsteps; step++) step_ifrk3(&S, 0);
            compute_globals(&S, &G1);
            errs_E[it] = fabs(G1.E_tot - G0.E_tot) / G0.E_tot;
            errs_H[it] = fabs(G1.H_tot - G0.H_tot) / fabs(G0.H_tot);
            solver_free(&S);
        }
        double order_E = log2(errs_E[0] / errs_E[1]);
        double order_H = log2(errs_H[0] / errs_H[1]);
        printf("[TEST 2] Inviscid conservation (T=0.2, Omega=10): "
               "dE/E(dt=2e-4)=%.3e, dE/E(dt=1e-4)=%.3e (order=%.2f); "
               "dH/H(dt=1e-4)=%.3e (order=%.2f) %s\n",
               errs_E[0], errs_E[1], order_E, errs_H[1], order_H,
               (errs_E[1] < 1e-11 && errs_H[1] < 1e-11) ? "PASS" : "FAIL");
        if (errs_E[1] >= 1e-11 || errs_H[1] >= 1e-11) failed++;
    }

    /* TEST 3 & 4: Exact Greenspan/Waleffe dw=0 vanishing, exact triad sum == pseudospectral,
     * and exact 2D-2D energy & enstrophy conservation */
    {
        params_t P = {0};
        P.N = 32; P.Omega = 15.0; P.nu = 0.01; P.dt = 0.005; P.nthreads = nthreads; P.seed = 99;
        solver_t S;
        solver_init(&S, &P);
        int N = P.N, nzc = S.P.nzc;
        for (int ix = 0; ix < N; ix++) {
            int kx = S.kvec[ix];
            for (int iy = 0; iy < N; iy++) {
                int ky = S.kvec[iy];
                for (int iz = 0; iz < nzc; iz++) {
                    size_t id = sidx(N, nzc, ix, iy, iz);
                    if (!S.active[id]) continue;
                    double k = sqrt((double)(kx*kx + ky*ky + iz*iz));
                    double amp = 0.05 / (1.0 + 0.3*k*k);
                    double g1, g2, g3, g4, g5, g6;
                    rng_gauss2(&S.rng, &g1, &g2);
                    rng_gauss2(&S.rng, &g3, &g4);
                    rng_gauss2(&S.rng, &g5, &g6);
                    S.u[0][id] = amp*(g1 + I*g2);
                    S.u[1][id] = amp*(g3 + I*g4);
                    S.u[2][id] = amp*(g5 + I*g6);
                }
            }
        }
        enforce_constraints(&S, S.u);
        triad_acc_t A;
        triad_acc_init(&A, S.P.kmax);
        snap_summary_t ss;
        analyze_snapshot(&S, &A, &ss);
        double scale_T = fabs(ss.T_3D2D_tot) + 1e-30;
        printf("[TEST 3] Exact Greenspan/Waleffe dw=0 transfer = %.3e (<1e-14? %s)\n",
               ss.T_exact_res, (ss.T_exact_res < 1e-14) ? "PASS" : "FAIL");
        printf("[TEST 3b] Exact helical triad sum vs pseudospectral max shell err = %.3e (T_tot=%.6e) %s\n",
               ss.max_shell_err, ss.T_3D2D_tot, (ss.max_shell_err < 1e-12 * (1.0 + scale_T)) ? "PASS" : "FAIL");
        printf("[TEST 4] Exact 2D-2D conservation: sum(T_2D2D)=%.3e, sum(k^2 T_2D2D)=%.3e %s\n",
               ss.T_2D2D_sum, ss.Z_2D2D_sum,
               (fabs(ss.T_2D2D_sum) < 1e-13 && fabs(ss.Z_2D2D_sum) < 1e-12) ? "PASS" : "FAIL");
        if (ss.T_exact_res >= 1e-14 || ss.max_shell_err >= 1e-12*(1.0 + scale_T) ||
            fabs(ss.T_2D2D_sum) >= 1e-13 || fabs(ss.Z_2D2D_sum) >= 1e-12) failed++;
        triad_acc_free(&A);
        solver_free(&S);
    }

    printf("=== Self-test result: %s ===\n", failed == 0 ? "ALL PASSED" : "FAILED");
    return failed;
}

/* ---- Main CLI ---- */
static void print_usage(void) {
    printf("Usage: rot_dns [--selftest] [--N 64] [--Omega 10] [--nu 0.012] [--nu4 0]\n"
           "               [--damp hypo|ekman|ekman_lowk|none] [--alpha 1.0] [--hypo_p 2] [--kd 2.5]\n"
           "               [--eps 0.5] [--kf 6.0] [--dkf 0.5] [--dt 0.005] [--nsteps 5000]\n"
           "               [--stat_step 2000] [--snap_every 100] [--ts_every 20]\n"
           "               [--remove_2d_until 0] [--threads 4] [--seed 1]\n"
           "               [--init snap.bin] [--save_snap 1] [--outdir out]\n");
}

int main(int argc, char **argv) {
    params_t P;
    memset(&P, 0, sizeof(P));
    P.N = 64;
    P.Omega = 10.0;
    P.nu = 0.012;
    P.nu4 = 0.0;
    P.damp_type = DAMP_HYPO;
    P.alpha_ls = 1.0;
    P.hypo_p = 2;
    P.kd_ls = 2.5;
    P.eps_f = 0.5;
    P.kf = 6.0;
    P.dkf = 0.5;
    P.dt = 0.005;
    P.nsteps = 4000;
    P.stat_step = 2000;
    P.snap_every = 100;
    P.ts_every = 20;
    P.nthreads = 4;
    P.seed = 12345;
    P.remove_2d_until = 0;
    P.save_snap = 0;
    strcpy(P.outdir, "out");
    P.init_file[0] = '\0';

    int selftest = 0;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--selftest")) selftest = 1;
        else if (!strcmp(argv[i], "--N") && i+1 < argc) P.N = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--Omega") && i+1 < argc) P.Omega = atof(argv[++i]);
        else if (!strcmp(argv[i], "--nu") && i+1 < argc) P.nu = atof(argv[++i]);
        else if (!strcmp(argv[i], "--nu4") && i+1 < argc) P.nu4 = atof(argv[++i]);
        else if (!strcmp(argv[i], "--alpha") && i+1 < argc) P.alpha_ls = atof(argv[++i]);
        else if (!strcmp(argv[i], "--hypo_p") && i+1 < argc) P.hypo_p = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--kd") && i+1 < argc) P.kd_ls = atof(argv[++i]);
        else if (!strcmp(argv[i], "--eps") && i+1 < argc) P.eps_f = atof(argv[++i]);
        else if (!strcmp(argv[i], "--kf") && i+1 < argc) P.kf = atof(argv[++i]);
        else if (!strcmp(argv[i], "--dkf") && i+1 < argc) P.dkf = atof(argv[++i]);
        else if (!strcmp(argv[i], "--dt") && i+1 < argc) P.dt = atof(argv[++i]);
        else if (!strcmp(argv[i], "--nsteps") && i+1 < argc) P.nsteps = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--stat_step") && i+1 < argc) P.stat_step = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--snap_every") && i+1 < argc) P.snap_every = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--ts_every") && i+1 < argc) P.ts_every = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--remove_2d_until") && i+1 < argc) P.remove_2d_until = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--threads") && i+1 < argc) P.nthreads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--seed") && i+1 < argc) P.seed = (uint64_t)strtoull(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "--save_snap") && i+1 < argc) P.save_snap = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--init") && i+1 < argc) strncpy(P.init_file, argv[++i], 255);
        else if (!strcmp(argv[i], "--outdir") && i+1 < argc) strncpy(P.outdir, argv[++i], 255);
        else if (!strcmp(argv[i], "--damp") && i+1 < argc) {
            i++;
            if (!strcmp(argv[i], "none")) P.damp_type = DAMP_NONE;
            else if (!strcmp(argv[i], "hypo")) P.damp_type = DAMP_HYPO;
            else if (!strcmp(argv[i], "ekman")) P.damp_type = DAMP_EKMAN;
            else if (!strcmp(argv[i], "ekman_lowk")) P.damp_type = DAMP_EKMAN_LOWK;
            else { fprintf(stderr, "Unknown damp type: %s\n", argv[i]); return 1; }
        } else {
            print_usage();
            return 1;
        }
    }

    if (selftest) return run_selftest(P.nthreads);

    mkdir(P.outdir, 0755);

    double t_wall0 = omp_get_wtime();
    solver_t S;
    solver_init(&S, &P);

    if (P.init_file[0] != '\0') {
        if (load_snapshot(&S, P.init_file) != 0) {
            fprintf(stderr, "Failed to load init snapshot %s\n", P.init_file);
            return 1;
        }
    } else {
        /* Tiny 3D-only seed (kz > 0) so kz=0 starts strictly at ZERO */
        int N = P.N, nzc = S.P.nzc;
        for (int m = 0; m < S.n_forced_pos; m++) {
            size_t id = (size_t)S.forced_idx[m];
            int iz = (int)(id % nzc);
            int tmp = (int)(id / nzc);
            int iy = tmp % N, ix = tmp / N;
            double e1[3], e2[3];
            helical_basis(S.kvec[ix], S.kvec[iy], iz, e1, e2);
            double g1, g2, g3, g4;
            rng_gauss2(&S.rng, &g1, &g2);
            rng_gauss2(&S.rng, &g3, &g4);
            double amp = 1e-3 / sqrt((double)S.n_forced_pos);
            for (int c = 0; c < 3; c++)
                S.u[c][id] = amp * ((g1 + I*g2)*e1[c] + (g3 + I*g4)*e2[c]);
        }
        enforce_constraints(&S, S.u);
    }

    double w_nl_f = cbrt(P.eps_f * P.kf * P.kf);
    double Ro_eps = (P.Omega > 0) ? w_nl_f / (2.0 * P.Omega) : 1e9;
    printf("rot_dns start: N=%d (kmax=%d), Omega=%.3f (Ro_eps=%.4f), nu=%.4e, damp=%d alpha=%.4g, "
           "kf=%.2f (n_forced_3D=%d), dt=%.5f, nsteps=%d, threads=%d\n",
           P.N, S.P.kmax, P.Omega, Ro_eps, P.nu, (int)P.damp_type, P.alpha_ls,
           P.kf, 2*S.n_forced_pos, P.dt, P.nsteps, P.nthreads);

    char ts_path[512], sn_path[512];
    snprintf(ts_path, sizeof(ts_path), "%s/timeseries.csv", P.outdir);
    snprintf(sn_path, sizeof(sn_path), "%s/triad_snapshots.csv", P.outdir);
    FILE *fts = fopen(ts_path, "w");
    FILE *fsn = fopen(sn_path, "w");
    fprintf(fts, "step,t,E_tot,E_3D,E_2Dh,E_2Dv,E_k1,H_tot,eps_inj,D_visc_3D,D_visc_2Dh,D_ls_2Dh,Z_2Dh,max_div\n");
    fprintf(fsn, "step,t,E_3D,E_2Dh,E_k1,T_3D2D_tot,T_hom_tot,T_het_tot,T_nonloc_tot,"
                 "T_nr_002,T_nr_005,T_nr_010,T_nr_020,T_nr_050,T_exact_res,max_shell_err,D_2Dh_tot\n");

    triad_acc_t A;
    triad_acc_init(&A, S.P.kmax);

    /* Autocorrelation stride: sample every ac_every steps during stationary window */
    int ac_every = (P.snap_every >= 20) ? (P.snap_every / 10) : 2;
    if (ac_every < 1) ac_every = 1;
    autocorr_t AC;
    autocorr_init(&AC, &S, ac_every * P.dt);

    double eps_acc = 0.0;
    int eps_cnt = 0;

    for (int step = 1; step <= P.nsteps; step++) {
        int rem2d = (step <= P.remove_2d_until);
        step_ifrk3(&S, rem2d);
        double eps_step = add_forcing(&S);
        eps_acc += eps_step;
        eps_cnt++;

        double t_now = step * P.dt;

        if (step % P.ts_every == 0 || step == P.nsteps) {
            glob_diag_t G;
            compute_globals(&S, &G);
            double eps_avg = eps_acc / (double)eps_cnt;
            eps_acc = 0.0; eps_cnt = 0;
            fprintf(fts, "%d,%.6f,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.3e\n",
                    step, t_now, G.E_tot, G.E_3D, G.E_2Dh, G.E_2Dv, G.E_k1, G.H_tot,
                    eps_avg, G.D_visc_3D, G.D_visc_2Dh, G.D_ls_2Dh, G.Z_2Dh, G.max_div);
            fflush(fts);
        }

        if (step >= P.stat_step && ((step - P.stat_step) % ac_every == 0)) {
            autocorr_sample(&AC, &S, t_now);
        }

        if (step >= P.stat_step && ((step - P.stat_step) % P.snap_every == 0)) {
            snap_summary_t ss;
            analyze_snapshot(&S, &A, &ss);
            glob_diag_t G;
            compute_globals(&S, &G);
            fprintf(fsn, "%d,%.6f,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                         "%.8e,%.8e,%.8e,%.8e,%.8e,%.3e,%.3e,%.8e\n",
                    step, t_now, G.E_3D, G.E_2Dh, G.E_k1,
                    ss.T_3D2D_tot, ss.T_hom_tot, ss.T_het_tot, ss.T_nonloc_tot,
                    ss.T_nr_002, ss.T_nr_005, ss.T_nr_010, ss.T_nr_020, ss.T_nr_050,
                    ss.T_exact_res, ss.max_shell_err, G.D_visc_2Dh + G.D_ls_2Dh);
            fflush(fsn);
        }
    }

    write_outputs(&S, &A, &AC);
    if (P.save_snap) {
        char spath[512];
        snprintf(spath, sizeof(spath), "%s/final_snap.bin", P.outdir);
        save_snapshot(&S, spath);
    }

    double elapsed = omp_get_wtime() - t_wall0;
    printf("rot_dns done: %d steps, %d triad snapshots, wall=%.2fs (%.2f ms/step), "
           "max_exact_res=%.3e, max_shell_err=%.3e\n",
           P.nsteps, A.n_snaps, elapsed, 1000.0 * elapsed / P.nsteps,
           A.max_abs_exact_res, A.max_shell_mismatch);

    fclose(fts);
    fclose(fsn);
    autocorr_free(&AC);
    triad_acc_free(&A);
    solver_free(&S);
    return 0;
}
