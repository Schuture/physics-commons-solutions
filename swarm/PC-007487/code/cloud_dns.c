/*
 * cloud_dns.c — 3D tri-periodic pseudo-spectral Boussinesq DNS with Lagrangian
 * condensing cloud droplets, exact first-touch ghost collision detection, and
 * backward-in-time Q-history tracking (vortex-strain worm-roll diagnostics).
 *
 * Modes (--mode):
 *   0 = ON         : full latent-heat feedback (theta += Cd, q -= Cd, B = Ri0*a0*(theta - mean))
 *   1 = OFF_air    : identical condensation & theta eq., NO feedback to velocity (B = 0)
 *   2 = OFF_noLH   : no latent heat in theta (theta = 0, q -= Cd, B = 0)
 *   3 = FIXED_R    : no condensation, no feedback, fixed r_p = 1 (B = 0)
 *   4 = ON_fixed_r : latent heat in theta & B ON, but r_p frozen at 1 for drag & collision radius
 *   5 = DRY_STAT   : stationary forced 3D HIT (pre-equilibration / Picardo 2019 benchmark)
 *   6 = TGV        : Taylor-Green vortex validation mode
 *
 * Build:
 *   gcc -O3 -march=native -fopenmp -Wall cloud_dns.c \
 *       -L/lib/x86_64-linux-gnu -l:libfftw3_omp.so.3 -l:libfftw3.so.3 -lm -o cloud_dns
 */
#define _USE_MATH_DEFINES
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <omp.h>
#include "fftw3_min.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define TWO_PI (2.0 * M_PI)

/* ---------- Fast deterministic xoshiro256** PRNG ---------- */
typedef struct { uint64_t s[4]; } rng_t;
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_next(rng_t *r) {
    uint64_t res = rotl(r->s[1] * 5, 7) * 9;
    uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0]; r->s[3] ^= r->s[1]; r->s[1] ^= r->s[2]; r->s[0] ^= r->s[3];
    r->s[2] ^= t; r->s[3] = rotl(r->s[3], 45);
    return res;
}
static inline void rng_seed(rng_t *r, uint64_t seed) {
    uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
    for (int i = 0; i < 4; i++) {
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        r->s[i] = z ^ (z >> 31);
        z += 0x9e3779b97f4a7c15ULL;
    }
}
static inline double rng_u(rng_t *r) { return (rng_next(r) >> 11) * (1.0 / 9007199254740992.0); }
static inline double rng_n(rng_t *r) {
    double u1 = rng_u(r); if (u1 < 1e-15) u1 = 1e-15;
    double u2 = rng_u(r);
    return sqrt(-2.0 * log(u1)) * cos(TWO_PI * u2);
}

/* ---------- Simulation Config ---------- */
typedef struct {
    int N, mode, nthreads;
    int nsteps, diag_every, spec_every, save_coll;
    int moist_buoy;      /* 0: pure LH theta buoyancy; 1: include vapor (+0.0716 q') and liquid (-0.1178 q_l') */
    int interp_cubic;    /* 0: trilinear; 1: 4-pt cubic Catmull-Rom */
    int sustained_s;     /* 0: decaying s; 1: add uniform cooling source alpha_s */
    int use_force;       /* 0: decaying HIT (0 forcing); 1: low-k constant-eps forcing */
    int Np;
    int hist_len;        /* Q-history circular buffer length */
    int n_bins_v, n_bins_c, n_bins_t;
    double nu, Pr, Sc;
    double chi_T, chi_q;
    double eps_force;
    double Ri_eta0;      /* g*beta*dT_ad / a_eta0 */
    double Da0;          /* tau_eta0 / tau_s0 */
    double Gamma_r;      /* 2*G*s0*tau_eta0 / r0^2 */
    double St0;          /* initial Stokes number tau_p0 / tau_eta0 */
    double a_frac;       /* initial collision radius a0 / eta0 */
    double Sv;           /* settling parameter v_g / u_eta0 (g_p = -Sv*u_eta0/tau_p0 e_z) */
    double sigma_f_eta;  /* Gaussian filter width for Cd deposition in units of eta0 */
    double dt;           /* if <= 0, computed from dt_tau * tau_eta0 */
    double dt_tau;
    double t_end_tau;    /* end time in units of tau_eta0 (if >0 overrides nsteps) */
    double alpha_s;      /* uniform supersaturation driving rate (in units of 1/tau_eta0) */
    double eta0, tau_eta0, u_eta0, eps0;
    double q_thresh;     /* Q threshold for strong vortical/strain conditioning (default 0.3) */
    double max_t_bt;     /* max backtracking time inside vortex in units of tau_eta0 (default 3.0) */
    double r_min;        /* minimum normalized droplet radius */
    uint64_t seed;
    char ic_path[256];
    char save_ic_path[256];
    char out_prefix[256];
    int init_uniform_drops; /* 1: re-seed uniform droplets even when loading fluid IC */
    int override_st;        /* 1: override saved St0/a_frac/tau_p */
    int check_fd_vs_spec;   /* 1: print FD vs spectral gradient comparison at step 0 */
    int skip_collisions;    /* 1: skip collision detection (for spinup) */
    int fixed_kmax_eta;     /* informational */
    double k_max_mode;      /* override forcing max shell (default 2.5) */
    double init_s0;         /* initial normalized supersaturation (default 1.0) */
    int save_q_hist_flag;
    int use_ab2;
} cfg_t;

/* ---------- Grid helpers ---------- */
static inline int kidx(int i, int N) { return (i <= N/2) ? i : (i - N); }
static inline size_t idx_r(int i, int j, int k, int N) { return ((size_t)i * N + j) * N + k; }
static inline size_t idx_c(int i, int j, int k, int N, int Nz2) { return ((size_t)i * N + j) * Nz2 + k; }
static inline double wrap_L(double x) {
    x = fmod(x, TWO_PI);
    if (x < 0.0) x += TWO_PI;
    if (x >= TWO_PI) x -= TWO_PI;
    return x;
}
static inline double min_img(double d) {
    if (d > M_PI) d -= TWO_PI;
    if (d < -M_PI) d += TWO_PI;
    return d;
}

/* ---------- FFT wrapper ---------- */
typedef struct {
    int N, Nz2;
    size_t nr, nc;
    double norm;
    int kcut;
    fftw_plan pf, pb;
    double *buf_r;
    fftw_complex *buf_c;
} fft_ctx_t;

static void fft_init(fft_ctx_t *f, int N, int nthreads) {
    f->N = N; f->Nz2 = N/2 + 1;
    f->nr = (size_t)N * N * N;
    f->nc = (size_t)N * N * f->Nz2;
    f->norm = 1.0 / (double)f->nr;
    f->kcut = N / 3; /* strict 2/3 dealias: keep |k_i| <= kcut (actually for N%3==0 keep < kcut) */
    if (N % 3 == 0) f->kcut = N / 3 - 1;
    fftw_init_threads();
    fftw_plan_with_nthreads(nthreads);
    f->buf_r = (double*)fftw_malloc(f->nr * sizeof(double));
    f->buf_c = (fftw_complex*)fftw_malloc(f->nc * sizeof(fftw_complex));
    f->pf = fftw_plan_dft_r2c_3d(N, N, N, f->buf_r, f->buf_c, (N >= 96 ? FFTW_MEASURE : FFTW_ESTIMATE));
    f->pb = fftw_plan_dft_c2r_3d(N, N, N, f->buf_c, f->buf_r, (N >= 96 ? FFTW_MEASURE : FFTW_ESTIMATE));
}
static void fft_free(fft_ctx_t *f) {
    fftw_destroy_plan(f->pf); fftw_destroy_plan(f->pb);
    fftw_free(f->buf_r); fftw_free(f->buf_c);
    fftw_cleanup_threads();
}
static void do_r2c(fft_ctx_t *f, const double *in, fftw_complex *out) {
    fftw_execute_dft_r2c(f->pf, (double*)in, out); /* safe: r2c out-of-place preserves input in FFTW3 */
    double inv = f->norm;
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < f->nc; i++) { out[i][0] *= inv; out[i][1] *= inv; }
}
static void do_r2c_inplace_src(fft_ctx_t *f, double *in, fftw_complex *out) {
    fftw_execute_dft_r2c(f->pf, in, out);
    double inv = f->norm;
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < f->nc; i++) { out[i][0] *= inv; out[i][1] *= inv; }
}
static void do_c2r(fft_ctx_t *f, const fftw_complex *in, double *out) {
    memcpy(f->buf_c, in, f->nc * sizeof(fftw_complex));
    fftw_execute_dft_c2r(f->pb, f->buf_c, out);
}

/* ---------- Interpolation ---------- */
static inline double interp_scalar_trilin(const double *f, int N, double x, double y, double z) {
    double invdx = N / TWO_PI;
    double fx = wrap_L(x) * invdx;
    double fy = wrap_L(y) * invdx;
    double fz = wrap_L(z) * invdx;
    int ix = (int)floor(fx); double tx = fx - ix; ix %= N; if (ix < 0) ix += N; int ix1 = (ix + 1) % N;
    int iy = (int)floor(fy); double ty = fy - iy; iy %= N; if (iy < 0) iy += N; int iy1 = (iy + 1) % N;
    int iz = (int)floor(fz); double tz = fz - iz; iz %= N; if (iz < 0) iz += N; int iz1 = (iz + 1) % N;
    double c00 = f[idx_r(ix,iy,iz,N)]*(1-tz) + f[idx_r(ix,iy,iz1,N)]*tz;
    double c01 = f[idx_r(ix,iy1,iz,N)]*(1-tz) + f[idx_r(ix,iy1,iz1,N)]*tz;
    double c10 = f[idx_r(ix1,iy,iz,N)]*(1-tz) + f[idx_r(ix1,iy,iz1,N)]*tz;
    double c11 = f[idx_r(ix1,iy1,iz,N)]*(1-tz) + f[idx_r(ix1,iy1,iz1,N)]*tz;
    double c0 = c00*(1-ty) + c01*ty;
    double c1 = c10*(1-ty) + c11*ty;
    return c0*(1-tx) + c1*tx;
}

static inline void lagr4_w(double t, double w[4]) {
    /* 4-point cubic Lagrange weights on nodes {-1, 0, 1, 2} */
    w[0] = -t * (t - 1.0) * (t - 2.0) / 6.0;
    w[1] = (t + 1.0) * (t - 1.0) * (t - 2.0) / 2.0;
    w[2] = -(t + 1.0) * t * (t - 2.0) / 2.0;
    w[3] = (t + 1.0) * t * (t - 1.0) / 6.0;
}

static inline double interp_scalar_cubic(const double *f, int N, double x, double y, double z) {
    double invdx = N / TWO_PI;
    double fx = wrap_L(x) * invdx;
    double fy = wrap_L(y) * invdx;
    double fz = wrap_L(z) * invdx;
    int ix = (int)floor(fx); double tx = fx - ix;
    int iy = (int)floor(fy); double ty = fy - iy;
    int iz = (int)floor(fz); double tz = fz - iz;
    double wx[4], wy[4], wz[4];
    lagr4_w(tx, wx); lagr4_w(ty, wy); lagr4_w(tz, wz);
    int ixs[4], iys[4], izs[4];
    for (int m = 0; m < 4; m++) {
        ixs[m] = (ix + m - 1 + N) % N;
        iys[m] = (iy + m - 1 + N) % N;
        izs[m] = (iz + m - 1 + N) % N;
    }
    double sum = 0.0;
    for (int a = 0; a < 4; a++) {
        double sy = 0.0;
        for (int b = 0; b < 4; b++) {
            const double *row = &f[idx_r(ixs[a], iys[b], 0, N)];
            sy += wy[b] * (wz[0]*row[izs[0]] + wz[1]*row[izs[1]] + wz[2]*row[izs[2]] + wz[3]*row[izs[3]]);
        }
        sum += wx[a] * sy;
    }
    return sum;
}

static inline double interp_scalar(const double *f, int N, double x, double y, double z, int cubic) {
    return cubic ? interp_scalar_cubic(f, N, x, y, z) : interp_scalar_trilin(f, N, x, y, z);
}

/* 4th-order centered FD gradient at grid node (i,j,k), interpolated to (x,y,z) via trilinear/cubic */
static inline double fd4_d(const double *f, int N, int i, int j, int k, int dir) {
    double c = N / (12.0 * TWO_PI);
    if (dir == 0) {
        int im2 = (i - 2 + N) % N, im1 = (i - 1 + N) % N, ip1 = (i + 1) % N, ip2 = (i + 2) % N;
        return c * (f[idx_r(im2,j,k,N)] - 8.0*f[idx_r(im1,j,k,N)] + 8.0*f[idx_r(ip1,j,k,N)] - f[idx_r(ip2,j,k,N)]);
    } else if (dir == 1) {
        int jm2 = (j - 2 + N) % N, jm1 = (j - 1 + N) % N, jp1 = (j + 1) % N, jp2 = (j + 2) % N;
        return c * (f[idx_r(i,jm2,k,N)] - 8.0*f[idx_r(i,jm1,k,N)] + 8.0*f[idx_r(i,jp1,k,N)] - f[idx_r(i,jp2,k,N)]);
    } else {
        int km2 = (k - 2 + N) % N, km1 = (k - 1 + N) % N, kp1 = (k + 1) % N, kp2 = (k + 2) % N;
        return c * (f[idx_r(i,j,km2,N)] - 8.0*f[idx_r(i,j,km1,N)] + 8.0*f[idx_r(i,j,kp1,N)] - f[idx_r(i,j,kp2,N)]);
    }
}

static void eval_grad_u_at(const double *ux, const double *uy, const double *uz, int N,
                           double x, double y, double z, double A[3][3]) {
    /* Trilinear interpolation of 4th-order FD derivatives at 8 surrounding corners */
    double invdx = N / TWO_PI;
    double fx = wrap_L(x) * invdx;
    double fy = wrap_L(y) * invdx;
    double fz = wrap_L(z) * invdx;
    int ix = (int)floor(fx); double tx = fx - ix; ix %= N; if (ix < 0) ix += N;
    int iy = (int)floor(fy); double ty = fy - iy; iy %= N; if (iy < 0) iy += N;
    int iz = (int)floor(fz); double tz = fz - iz; iz %= N; if (iz < 0) iz += N;
    const double *uc[3] = {ux, uy, uz};
    for (int m = 0; m < 3; m++) for (int n = 0; n < 3; n++) A[m][n] = 0.0;
    for (int dx = 0; dx <= 1; dx++) {
        double wx = dx ? tx : (1.0 - tx);
        int ii = (ix + dx) % N;
        for (int dy = 0; dy <= 1; dy++) {
            double wxy = wx * (dy ? ty : (1.0 - ty));
            int jj = (iy + dy) % N;
            for (int dz = 0; dz <= 1; dz++) {
                double w = wxy * (dz ? tz : (1.0 - tz));
                int kk = (iz + dz) % N;
                for (int m = 0; m < 3; m++)
                    for (int n = 0; n < 3; n++)
                        A[m][n] += w * fd4_d(uc[m], N, ii, jj, kk, n);
            }
        }
    }
}

static inline void compute_QRS(const double Araw[3][3], double tau_eta, double *Q, double *R2, double *S2) {
    double A[3][3], s2 = 0.0, r2 = 0.0;
    for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) A[i][j] = tau_eta * Araw[i][j];
    for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) {
        double Sij = 0.5 * (A[i][j] + A[j][i]);
        double Rij = 0.5 * (A[i][j] - A[j][i]);
        s2 += Sij * Sij;
        r2 += Rij * Rij;
    }
    *S2 = s2; *R2 = r2; *Q = 0.5 * (r2 - s2);
}

/* ---------- CIC deposition (thread-safe via atomic) ---------- */
static void deposit_cic(double *field, int N, const double *xp, const double *yp, const double *zp,
                        const double *wt, int Np) {
    size_t nr = (size_t)N * N * N;
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < nr; i++) field[i] = 0.0;
    double invdx = N / TWO_PI;
    #pragma omp parallel for schedule(static)
    for (int p = 0; p < Np; p++) {
        double fx = wrap_L(xp[p]) * invdx;
        double fy = wrap_L(yp[p]) * invdx;
        double fz = wrap_L(zp[p]) * invdx;
        int ix = (int)floor(fx); double tx = fx - ix; ix %= N; if (ix < 0) ix += N; int ix1 = (ix + 1) % N;
        int iy = (int)floor(fy); double ty = fy - iy; iy %= N; if (iy < 0) iy += N; int iy1 = (iy + 1) % N;
        int iz = (int)floor(fz); double tz = fz - iz; iz %= N; if (iz < 0) iz += N; int iz1 = (iz + 1) % N;
        double w = wt[p];
        double wx0 = w*(1-tx), wx1 = w*tx;
        double w00 = wx0*(1-ty), w01 = wx0*ty, w10 = wx1*(1-ty), w11 = wx1*ty;
        #pragma omp atomic
        field[idx_r(ix, iy, iz, N)] += w00*(1-tz);
        #pragma omp atomic
        field[idx_r(ix, iy, iz1, N)] += w00*tz;
        #pragma omp atomic
        field[idx_r(ix, iy1, iz, N)] += w01*(1-tz);
        #pragma omp atomic
        field[idx_r(ix, iy1, iz1, N)] += w01*tz;
        #pragma omp atomic
        field[idx_r(ix1, iy, iz, N)] += w10*(1-tz);
        #pragma omp atomic
        field[idx_r(ix1, iy, iz1, N)] += w10*tz;
        #pragma omp atomic
        field[idx_r(ix1, iy1, iz, N)] += w11*(1-tz);
        #pragma omp atomic
        field[idx_r(ix1, iy1, iz1, N)] += w11*tz;
    }
}

/* ---------- Collision Statistics Accumulator ---------- */
#define NB_V 60
#define NB_C 20
#define NB_T 30
#define NB_Q 60
#define DV_MAX 6.0
#define T_BT_MAX 5.0
#define Q_HIST_MIN (-3.0)
#define Q_HIST_MAX (3.0)

typedef struct {
    double n_tot, n_pos, n_neg, n_spos, n_sneg; /* Q>0, Q<0, Q>+qth, Q<-qth */
    double sum_Q, sum_Q2, sum_dv_pos, sum_dv_neg, sum_dv_spos, sum_dv_sneg, sum_dv_tot;
    double sum_dv2_spos, sum_dv2_sneg, sum_dv2_tot;
    double sum_dv0_tot, sum_dv0_spos, sum_dv0_sneg; /* normalized by u_eta0 */
    double sum_Q0, sum_cos_spos, sum_cos_sneg;
    double sum_r_coll;
    double sum_t_used;
    double sum_n_expected_ST; /* sum of ST unordered pair rate * dt over window */
    double hist_dv_spos[NB_V], hist_dv_sneg[NB_V], hist_dv_tot[NB_V];
    double hist_cos_spos[NB_C], hist_cos_sneg[NB_C];
    double hist_Q[NB_Q];
    /* Vortex-strain backtracking bins on t_strain / tau_eta0 in [0, T_BT_MAX) */
    double bt_cnt[NB_T], bt_Qvort[NB_T], bt_Qcol[NB_T], bt_dv[NB_T], bt_dv2[NB_T];
    double bt_Qvort_hi[NB_T], bt_Qcol_hi[NB_T], bt_dv_hi[NB_T]; /* for collisions in Q < -qth */
    double bt_cnt_hi[NB_T];
    double bt_total_neg, bt_with_vortex, bt_within_3tau;
    /* Separate time-early vs time-late accumulators */
    double n_early, n_late;
    /* Raw event dump (optional, capped) */
    FILE *ev_fp;
    long ev_cnt, ev_max;
} coll_stats_t;

static void stats_zero(coll_stats_t *st) {
    memset(st, 0, sizeof(*st));
}

/* ---------- Cell linked list ---------- */
typedef struct {
    int M;
    int *head;
    int *next;
} cll_t;

static void cll_init(cll_t *c, int M, int Np) {
    c->M = M;
    c->head = (int*)malloc((size_t)M*M*M*sizeof(int));
    c->next = (int*)malloc((size_t)Np*sizeof(int));
}
static void cll_free(cll_t *c) { free(c->head); free(c->next); }
static void cll_build(cll_t *c, const double *xp, const double *yp, const double *zp, int Np) {
    int M = c->M;
    size_t nc = (size_t)M*M*M;
    for (size_t i = 0; i < nc; i++) c->head[i] = -1;
    double inv = M / TWO_PI;
    for (int p = 0; p < Np; p++) {
        int ix = (int)floor(wrap_L(xp[p]) * inv); if (ix >= M) ix = M-1; if (ix < 0) ix = 0;
        int iy = (int)floor(wrap_L(yp[p]) * inv); if (iy >= M) iy = M-1; if (iy < 0) iy = 0;
        int iz = (int)floor(wrap_L(zp[p]) * inv); if (iz >= M) iz = M-1; if (iz < 0) iz = 0;
        int cell = (ix * M + iy) * M + iz;
        c->next[p] = c->head[cell];
        c->head[cell] = p;
    }
}

/* ---------- Main Spectral State ---------- */
typedef struct {
    fft_ctx_t fft;
    int N, Nz2;
    size_t nr, nc;
    fftw_complex *uh[3], *thh, *qvh;
    double *u[3], *w[3], *th, *qv, *cd, *ql, *buf1, *buf2, *buf3;
    fftw_complex *rhs_u[3], *rhs_th, *rhs_qv;
    fftw_complex *rhs_u_prev[3], *rhs_th_prev, *rhs_qv_prev;
    fftw_complex *uh0[3], *thh0, *qvh0;
    fftw_complex *tmpc[3];
    /* Particle arrays */
    int Np;
    double *xp, *yp, *zp, *vx, *vy, *vz, *r_hat;
    double *xp0, *yp0, *zp0, *vx0, *vy0, *vz0, *r_hat0;
    double *dxp, *dyp, *dzp;
    double *p_wt, *p_s;
    /* Q-history circular buffer */
    int hist_len, hist_head, hist_filled;
    double hist_dt;
    float *Q_hist; /* [Np * hist_len] */
    cll_t cll;
} sim_t;

static void sim_alloc(sim_t *s, const cfg_t *cfg) {
    fft_init(&s->fft, cfg->N, cfg->nthreads);
    s->N = cfg->N; s->Nz2 = s->fft.Nz2; s->nr = s->fft.nr; s->nc = s->fft.nc;
    for (int d = 0; d < 3; d++) {
        s->uh[d] = (fftw_complex*)fftw_malloc(s->nc * sizeof(fftw_complex));
        s->uh0[d] = (fftw_complex*)fftw_malloc(s->nc * sizeof(fftw_complex));
        s->rhs_u[d] = (fftw_complex*)fftw_malloc(s->nc * sizeof(fftw_complex));
        s->rhs_u_prev[d] = (fftw_complex*)fftw_malloc(s->nc * sizeof(fftw_complex));
        s->tmpc[d] = (fftw_complex*)fftw_malloc(s->nc * sizeof(fftw_complex));
        s->u[d] = (double*)fftw_malloc(s->nr * sizeof(double));
        s->w[d] = (double*)fftw_malloc(s->nr * sizeof(double));
    }
    s->thh = (fftw_complex*)fftw_malloc(s->nc * sizeof(fftw_complex));
    s->qvh = (fftw_complex*)fftw_malloc(s->nc * sizeof(fftw_complex));
    s->thh0 = (fftw_complex*)fftw_malloc(s->nc * sizeof(fftw_complex));
    s->qvh0 = (fftw_complex*)fftw_malloc(s->nc * sizeof(fftw_complex));
    s->rhs_th = (fftw_complex*)fftw_malloc(s->nc * sizeof(fftw_complex));
    s->rhs_qv = (fftw_complex*)fftw_malloc(s->nc * sizeof(fftw_complex));
    s->rhs_th_prev = (fftw_complex*)fftw_malloc(s->nc * sizeof(fftw_complex));
    s->rhs_qv_prev = (fftw_complex*)fftw_malloc(s->nc * sizeof(fftw_complex));
    s->th = (double*)fftw_malloc(s->nr * sizeof(double));
    s->qv = (double*)fftw_malloc(s->nr * sizeof(double));
    s->cd = (double*)fftw_malloc(s->nr * sizeof(double));
    s->ql = (double*)fftw_malloc(s->nr * sizeof(double));
    s->buf1 = (double*)fftw_malloc(s->nr * sizeof(double));
    s->buf2 = (double*)fftw_malloc(s->nr * sizeof(double));
    s->buf3 = (double*)fftw_malloc(s->nr * sizeof(double));

    s->Np = cfg->Np;
    if (s->Np > 0) {
        size_t np = (size_t)s->Np;
        s->xp = (double*)calloc(np, sizeof(double)); s->yp = (double*)calloc(np, sizeof(double)); s->zp = (double*)calloc(np, sizeof(double));
        s->vx = (double*)calloc(np, sizeof(double)); s->vy = (double*)calloc(np, sizeof(double)); s->vz = (double*)calloc(np, sizeof(double));
        s->r_hat = (double*)calloc(np, sizeof(double));
        s->xp0 = (double*)calloc(np, sizeof(double)); s->yp0 = (double*)calloc(np, sizeof(double)); s->zp0 = (double*)calloc(np, sizeof(double));
        s->vx0 = (double*)calloc(np, sizeof(double)); s->vy0 = (double*)calloc(np, sizeof(double)); s->vz0 = (double*)calloc(np, sizeof(double));
        s->r_hat0 = (double*)calloc(np, sizeof(double));
        s->dxp = (double*)calloc(np, sizeof(double)); s->dyp = (double*)calloc(np, sizeof(double)); s->dzp = (double*)calloc(np, sizeof(double));
        s->p_wt = (double*)calloc(np, sizeof(double)); s->p_s = (double*)calloc(np, sizeof(double));
        s->hist_len = cfg->hist_len; s->hist_head = 0; s->hist_filled = 0;
        s->Q_hist = (float*)calloc(np * (size_t)s->hist_len, sizeof(float));
        cll_init(&s->cll, 64, s->Np);
    }
}

static void sim_free(sim_t *s) {
    for (int d = 0; d < 3; d++) {
        fftw_free(s->uh[d]); fftw_free(s->uh0[d]); fftw_free(s->rhs_u[d]); fftw_free(s->rhs_u_prev[d]); fftw_free(s->tmpc[d]);
        fftw_free(s->u[d]); fftw_free(s->w[d]);
    }
    fftw_free(s->thh); fftw_free(s->qvh); fftw_free(s->thh0); fftw_free(s->qvh0);
    fftw_free(s->rhs_th); fftw_free(s->rhs_qv); fftw_free(s->rhs_th_prev); fftw_free(s->rhs_qv_prev);
    fftw_free(s->th); fftw_free(s->qv); fftw_free(s->cd); fftw_free(s->ql);
    fftw_free(s->buf1); fftw_free(s->buf2); fftw_free(s->buf3);
    if (s->Np > 0) {
        free(s->xp); free(s->yp); free(s->zp); free(s->vx); free(s->vy); free(s->vz); free(s->r_hat);
        free(s->xp0); free(s->yp0); free(s->zp0); free(s->vx0); free(s->vy0); free(s->vz0); free(s->r_hat0);
        free(s->dxp); free(s->dyp); free(s->dzp); free(s->p_wt); free(s->p_s);
        free(s->Q_hist); cll_free(&s->cll);
    }
    fft_free(&s->fft);
}

/* ---------- Spectral projection & dealiasing ---------- */
static void dealias_project(sim_t *s, fftw_complex *fh[3], int project) {
    int N = s->N, Nz2 = s->Nz2, kc = s->fft.kcut;
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < N; i++) {
        int kx = kidx(i, N);
        int bx = (abs(kx) > kc);
        for (int j = 0; j < N; j++) {
            int ky = kidx(j, N);
            int bxy = bx || (abs(ky) > kc);
            for (int k = 0; k < Nz2; k++) {
                size_t id = idx_c(i, j, k, N, Nz2);
                if (bxy || k > kc) {
                    fh[0][id][0] = fh[0][id][1] = 0.0;
                    fh[1][id][0] = fh[1][id][1] = 0.0;
                    fh[2][id][0] = fh[2][id][1] = 0.0;
                } else if (project) {
                    double k2 = (double)(kx*kx + ky*ky + k*k);
                    if (k2 > 0.0) {
                        double dr = (kx*fh[0][id][0] + ky*fh[1][id][0] + k*fh[2][id][0]) / k2;
                        double di = (kx*fh[0][id][1] + ky*fh[1][id][1] + k*fh[2][id][1]) / k2;
                        fh[0][id][0] -= kx*dr; fh[0][id][1] -= kx*di;
                        fh[1][id][0] -= ky*dr; fh[1][id][1] -= ky*di;
                        fh[2][id][0] -= k*dr;  fh[2][id][1] -= k*di;
                    } else {
                        /* Remove mean velocity drift */
                        fh[0][id][0] = fh[0][id][1] = 0.0;
                        fh[1][id][0] = fh[1][id][1] = 0.0;
                        fh[2][id][0] = fh[2][id][1] = 0.0;
                    }
                }
            }
        }
    }
}

static void dealias_scalar(sim_t *s, fftw_complex *fh, double sigma_filter) {
    int N = s->N, Nz2 = s->Nz2, kc = s->fft.kcut;
    double c2 = 0.5 * sigma_filter * sigma_filter;
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < N; i++) {
        int kx = kidx(i, N);
        int bx = (abs(kx) > kc);
        for (int j = 0; j < N; j++) {
            int ky = kidx(j, N);
            int bxy = bx || (abs(ky) > kc);
            for (int k = 0; k < Nz2; k++) {
                size_t id = idx_c(i, j, k, N, Nz2);
                if (bxy || k > kc) {
                    fh[id][0] = fh[id][1] = 0.0;
                } else if (c2 > 0.0) {
                    double k2 = (double)(kx*kx + ky*ky + k*k);
                    double g = exp(-c2 * k2);
                    fh[id][0] *= g; fh[id][1] *= g;
                }
            }
        }
    }
}

/* Compute turbulence stats (E, eps, Re_lambda, eta, tau_eta, u_eta) directly from uh */
typedef struct {
    double E, eps, urms, lambda, Re_lam, eta, tau_eta, u_eta, kmax_eta;
    double th_rms, th_mean, qv_rms, qv_mean, s_rms, s_mean, ql_mean, ql_rms;
    double Pi_B, cd_mean, cd_rms;
} diag_t;

static void compute_turb_diag(sim_t *s, const cfg_t *cfg, diag_t *d) {
    int N = s->N, Nz2 = s->Nz2, kc = s->fft.kcut;
    double E = 0.0, ens = 0.0;
    double th2 = 0.0, qv2 = 0.0, thm = 0.0, qvm = 0.0, pi_b = 0.0;
    double B0 = cfg->Ri_eta0 * cfg->u_eta0 / (cfg->tau_eta0 > 0 ? cfg->tau_eta0 : 1.0);
    int is_on = (cfg->mode == 0 || cfg->mode == 4);
    #pragma omp parallel for reduction(+:E,ens,th2,qv2,pi_b) schedule(static)
    for (int i = 0; i < N; i++) {
        int kx = kidx(i, N);
        for (int j = 0; j < N; j++) {
            int ky = kidx(j, N);
            for (int k = 0; k < Nz2; k++) {
                double k2 = (double)(kx*kx + ky*ky + k*k);
                double mult = (k == 0 || (N%2==0 && k==N/2)) ? 1.0 : 2.0;
                size_t id = idx_c(i, j, k, N, Nz2);
                double u2 = s->uh[0][id][0]*s->uh[0][id][0] + s->uh[0][id][1]*s->uh[0][id][1]
                          + s->uh[1][id][0]*s->uh[1][id][0] + s->uh[1][id][1]*s->uh[1][id][1]
                          + s->uh[2][id][0]*s->uh[2][id][0] + s->uh[2][id][1]*s->uh[2][id][1];
                E += 0.5 * mult * u2;
                ens += mult * k2 * u2;
                if (k2 > 0.0) {
                    double tr = s->thh[id][0], ti = s->thh[id][1];
                    double qr = s->qvh[id][0], qi = s->qvh[id][1];
                    th2 += mult * (tr*tr + ti*ti);
                    qv2 += mult * (qr*qr + qi*qi);
                    if (is_on) {
                        double bu_r = B0 * tr, bu_i = B0 * ti;
                        if (cfg->moist_buoy) {
                            bu_r += B0 * 0.0716 * qr; bu_i += B0 * 0.0716 * qi;
                        }
                        pi_b += mult * (s->uh[2][id][0]*bu_r + s->uh[2][id][1]*bu_i);
                    }
                }
            }
        }
    }
    thm = s->thh[0][0]; qvm = s->qvh[0][0];
    d->E = E;
    d->eps = cfg->nu * ens;
    d->urms = sqrt(2.0 * E / 3.0);
    if (d->eps > 0.0) {
        d->eta = pow(cfg->nu*cfg->nu*cfg->nu / d->eps, 0.25);
        d->tau_eta = sqrt(cfg->nu / d->eps);
        d->u_eta = pow(cfg->nu * d->eps, 0.25);
        d->lambda = d->urms * sqrt(15.0 * cfg->nu / d->eps);
        d->Re_lam = d->urms * d->lambda / cfg->nu;
        d->kmax_eta = kc * d->eta;
    } else {
        d->eta = d->tau_eta = d->u_eta = d->lambda = d->Re_lam = d->kmax_eta = 0.0;
    }
    d->th_mean = thm; d->th_rms = sqrt(th2);
    d->qv_mean = qvm; d->qv_rms = sqrt(qv2);
    d->s_mean = cfg->chi_q * qvm - cfg->chi_T * thm;
    d->Pi_B = pi_b;
    /* Liquid loading buoyancy flux accounted in real-space diag when needed */
    double sm = 0.0, s2 = 0.0, cdm = 0.0, cd2 = 0.0, qlm = 0.0, ql2 = 0.0;
    double chi_q = cfg->chi_q, chi_T = cfg->chi_T;
    #pragma omp parallel for reduction(+:sm,s2,cdm,cd2,qlm,ql2) schedule(static)
    for (size_t id = 0; id < s->nr; id++) {
        double sv = chi_q * s->qv[id] - chi_T * s->th[id];
        sm += sv; s2 += sv * sv;
        cdm += s->cd[id]; cd2 += s->cd[id] * s->cd[id];
        qlm += s->ql[id]; ql2 += s->ql[id] * s->ql[id];
    }
    double inv = 1.0 / (double)s->nr;
    sm *= inv; cdm *= inv; qlm *= inv;
    d->s_mean = sm; d->s_rms = sqrt(fmax(0.0, s2*inv - sm*sm));
    d->cd_mean = cdm; d->cd_rms = sqrt(fmax(0.0, cd2*inv - cdm*cdm));
    d->ql_mean = qlm; d->ql_rms = sqrt(fmax(0.0, ql2*inv - qlm*qlm));
}

/* ---------- Real-space velocity + vorticity from uh ---------- */
static void compute_u_and_w(sim_t *s, int need_w) {
    int N = s->N, Nz2 = s->Nz2;
    for (int d = 0; d < 3; d++) do_c2r(&s->fft, s->uh[d], s->u[d]);
    if (!need_w) return;
    /* w_hat = i k x u_hat */
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < N; i++) {
        int kx = kidx(i, N);
        for (int j = 0; j < N; j++) {
            int ky = kidx(j, N);
            for (int k = 0; k < Nz2; k++) {
                size_t id = idx_c(i, j, k, N, Nz2);
                double u0r=s->uh[0][id][0], u0i=s->uh[0][id][1];
                double u1r=s->uh[1][id][0], u1i=s->uh[1][id][1];
                double u2r=s->uh[2][id][0], u2i=s->uh[2][id][1];
                /* (i k x u)_x = i (ky u2 - kz u1) */
                s->tmpc[0][id][0] = -(ky*u2i - k*u1i);
                s->tmpc[0][id][1] =  (ky*u2r - k*u1r);
                s->tmpc[1][id][0] = -(k*u0i - kx*u2i);
                s->tmpc[1][id][1] =  (k*u0r - kx*u2r);
                s->tmpc[2][id][0] = -(kx*u1i - ky*u0i);
                s->tmpc[2][id][1] =  (kx*u1r - ky*u0r);
            }
        }
    }
    for (int d = 0; d < 3; d++) do_c2r(&s->fft, s->tmpc[d], s->w[d]);
}

/* ---------- Compute condensation field Cd (and ql if moist_buoy) ---------- */
static void compute_cd_field(sim_t *s, const cfg_t *cfg,
                             const double *xp, const double *yp, const double *zp,
                             const double *r_hat, int Np) {
    if (cfg->mode == 3 || cfg->mode == 5 || cfg->mode == 6 || Np == 0 || cfg->Da0 == 0.0) {
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < s->nr; i++) { s->cd[i] = 0.0; s->ql[i] = 0.0; }
        return;
    }
    double chi_T = cfg->chi_T, chi_q = cfg->chi_q;
    double n0_cell = (double)Np / (double)s->nr;
    double pref = cfg->Da0 / (cfg->tau_eta0 * n0_cell);
    int N = s->N, cubic = cfg->interp_cubic;
    int is_noLH = (cfg->mode == 2);
    /* First compute local s field = chi_q * qv - chi_T * th in buf1 */
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < s->nr; i++)
        s->buf1[i] = chi_q * s->qv[i] - (is_noLH ? 0.0 : chi_T * s->th[i]);
    #pragma omp parallel for schedule(static)
    for (int p = 0; p < Np; p++) {
        double sp = interp_scalar(s->buf1, N, xp[p], yp[p], zp[p], cubic);
        s->p_s[p] = sp;
        double rh = (cfg->mode == 4) ? 1.0 : r_hat[p];
        s->p_wt[p] = pref * rh * sp;
    }
    deposit_cic(s->cd, N, xp, yp, zp, s->p_wt, Np);
    /* Filter Cd with physical Gaussian width sigma_f = sigma_f_eta * eta0 */
    double sigma_f = cfg->sigma_f_eta * cfg->eta0;
    do_r2c(&s->fft, s->cd, s->tmpc[0]);
    dealias_scalar(s, s->tmpc[0], sigma_f);
    do_c2r(&s->fft, s->tmpc[0], s->cd);

    if (cfg->moist_buoy && cfg->mode == 0) {
        /* Deposit ql = (2 Da0 / (3 Gamma_r n0_cell)) * (r_hat^3 - 1) */
        double pref_ql = (cfg->Gamma_r > 0.0) ? (2.0 * cfg->Da0 / (3.0 * cfg->Gamma_r * n0_cell)) : 0.0;
        #pragma omp parallel for schedule(static)
        for (int p = 0; p < Np; p++) {
            double r = r_hat[p];
            s->p_wt[p] = pref_ql * (r*r*r - 1.0);
        }
        deposit_cic(s->ql, N, xp, yp, zp, s->p_wt, Np);
        do_r2c(&s->fft, s->ql, s->tmpc[0]);
        dealias_scalar(s, s->tmpc[0], sigma_f);
        do_c2r(&s->fft, s->tmpc[0], s->ql);
    } else {
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < s->nr; i++) s->ql[i] = 0.0;
    }
}

/* ---------- Compute spectral RHS (without linear viscous/diffusive term) ---------- */
static void compute_rhs(sim_t *s, const cfg_t *cfg,
                        fftw_complex *uh[3], fftw_complex *thh, fftw_complex *qvh,
                        const double *xp, const double *yp, const double *zp,
                        const double *r_hat, int Np,
                        fftw_complex *rhs_u[3], fftw_complex *rhs_th, fftw_complex *rhs_qv) {
    int N = s->N, Nz2 = s->Nz2;
    int need_scalars = (cfg->mode <= 2 || cfg->mode == 4);

    /* Copy state into s->uh, transform u & w to real space */
    if (uh != s->uh) {
        for (int d = 0; d < 3; d++) memcpy(s->uh[d], uh[d], s->nc * sizeof(fftw_complex));
    }
    compute_u_and_w(s, 1);

    /* Momentum nonlinear term: u x w in real space */
    #pragma omp parallel for schedule(static)
    for (size_t id = 0; id < s->nr; id++) {
        double u0=s->u[0][id], u1=s->u[1][id], u2=s->u[2][id];
        double w0=s->w[0][id], w1=s->w[1][id], w2=s->w[2][id];
        s->buf1[id] = u1*w2 - u2*w1;
        s->buf2[id] = u2*w0 - u0*w2;
        s->buf3[id] = u0*w1 - u1*w0;
    }
    do_r2c(&s->fft, s->buf1, rhs_u[0]);
    do_r2c(&s->fft, s->buf2, rhs_u[1]);
    do_r2c(&s->fft, s->buf3, rhs_u[2]);

    /* Scalars */
    if (need_scalars) {
        do_c2r(&s->fft, qvh, s->qv);
        if (cfg->mode != 2) do_c2r(&s->fft, thh, s->th);
        else memset(s->th, 0, s->nr * sizeof(double));
        compute_cd_field(s, cfg, xp, yp, zp, r_hat, Np);
        do_r2c_inplace_src(&s->fft, s->cd, rhs_th); /* store cd_hat in rhs_th temporarily (wait: preserved in rhs_qv pass!) */
        /* Note: compute -div(u qv) - cd_hat into rhs_qv; keep cd_hat in rhs_th */
        for (int d = 0; d < 3; d++) {
            #pragma omp parallel for schedule(static)
            for (size_t id = 0; id < s->nr; id++) s->buf1[id] = s->u[d][id] * s->qv[id];
            do_r2c_inplace_src(&s->fft, s->buf1, s->tmpc[d]);
        }
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < N; i++) {
            int kx = kidx(i, N);
            for (int j = 0; j < N; j++) {
                int ky = kidx(j, N);
                for (int k = 0; k < Nz2; k++) {
                    size_t id = idx_c(i, j, k, N, Nz2);
                    double divr = -(kx*s->tmpc[0][id][1] + ky*s->tmpc[1][id][1] + k*s->tmpc[2][id][1]);
                    double divi =  (kx*s->tmpc[0][id][0] + ky*s->tmpc[1][id][0] + k*s->tmpc[2][id][0]);
                    rhs_qv[id][0] = -divr - rhs_th[id][0];
                    rhs_qv[id][1] = -divi - rhs_th[id][1];
                }
            }
        }
        if (cfg->sustained_s && cfg->alpha_s != 0.0) {
            rhs_qv[0][0] += cfg->alpha_s / (cfg->chi_q * cfg->tau_eta0);
        }
        dealias_scalar(s, rhs_qv, 0.0);

        if (cfg->mode != 2) {
            for (int d = 0; d < 3; d++) {
                #pragma omp parallel for schedule(static)
                for (size_t id = 0; id < s->nr; id++) s->buf1[id] = s->u[d][id] * s->th[id];
                do_r2c_inplace_src(&s->fft, s->buf1, s->tmpc[d]);
            }
            #pragma omp parallel for schedule(static)
            for (int i = 0; i < N; i++) {
                int kx = kidx(i, N);
                for (int j = 0; j < N; j++) {
                    int ky = kidx(j, N);
                    for (int k = 0; k < Nz2; k++) {
                        size_t id = idx_c(i, j, k, N, Nz2);
                        double divr = -(kx*s->tmpc[0][id][1] + ky*s->tmpc[1][id][1] + k*s->tmpc[2][id][1]);
                        double divi =  (kx*s->tmpc[0][id][0] + ky*s->tmpc[1][id][0] + k*s->tmpc[2][id][0]);
                        rhs_th[id][0] = -divr + rhs_th[id][0];
                        rhs_th[id][1] = -divi + rhs_th[id][1];
                    }
                }
            }
            dealias_scalar(s, rhs_th, 0.0);
        } else {
            memset(rhs_th, 0, s->nc * sizeof(fftw_complex));
        }
    } else {
        memset(rhs_th, 0, s->nc * sizeof(fftw_complex));
        memset(rhs_qv, 0, s->nc * sizeof(fftw_complex));
    }

    /* Add buoyancy to rhs_u[2] (mean removed by projection!) */
    if (cfg->mode == 0 || cfg->mode == 4) {
        double B0 = cfg->Ri_eta0 * cfg->u_eta0 / cfg->tau_eta0;
        #pragma omp parallel for schedule(static)
        for (size_t id = 0; id < s->nc; id++) {
            rhs_u[2][id][0] += B0 * thh[id][0];
            rhs_u[2][id][1] += B0 * thh[id][1];
        }
        if (cfg->moist_buoy && cfg->mode == 0) {
            do_r2c(&s->fft, s->ql, s->tmpc[0]);
            #pragma omp parallel for schedule(static)
            for (size_t id = 0; id < s->nc; id++) {
                rhs_u[2][id][0] += B0 * (0.0716 * qvh[id][0] - 0.1178 * s->tmpc[0][id][0]);
                rhs_u[2][id][1] += B0 * (0.0716 * qvh[id][1] - 0.1178 * s->tmpc[0][id][1]);
            }
        }
    }

    /* Add constant-energy-injection low-k forcing (modes 1 <= |k| <= k_max_mode) */
    if (cfg->use_force && cfg->eps_force > 0.0) {
        double Ef_band = 0.0;
        double km2 = cfg->k_max_mode * cfg->k_max_mode;
        #pragma omp parallel for reduction(+:Ef_band) schedule(static)
        for (int i = 0; i < N; i++) {
            int kx = kidx(i, N);
            for (int j = 0; j < N; j++) {
                int ky = kidx(j, N);
                for (int k = 0; k < Nz2; k++) {
                    double k2 = (double)(kx*kx + ky*ky + k*k);
                    if (k2 >= 0.5 && k2 <= km2) {
                        double mult = (k == 0 || (N%2==0 && k==N/2)) ? 1.0 : 2.0;
                        size_t id = idx_c(i, j, k, N, Nz2);
                        Ef_band += 0.5 * mult * (
                            uh[0][id][0]*uh[0][id][0] + uh[0][id][1]*uh[0][id][1] +
                            uh[1][id][0]*uh[1][id][0] + uh[1][id][1]*uh[1][id][1] +
                            uh[2][id][0]*uh[2][id][0] + uh[2][id][1]*uh[2][id][1]);
                    }
                }
            }
        }
        if (Ef_band > 1e-18) {
            double c_f = cfg->eps_force / (2.0 * Ef_band);
            #pragma omp parallel for schedule(static)
            for (int i = 0; i < N; i++) {
                int kx = kidx(i, N);
                for (int j = 0; j < N; j++) {
                    int ky = kidx(j, N);
                    for (int k = 0; k < Nz2; k++) {
                        double k2 = (double)(kx*kx + ky*ky + k*k);
                        if (k2 >= 0.5 && k2 <= km2) {
                            size_t id = idx_c(i, j, k, N, Nz2);
                            for (int d = 0; d < 3; d++) {
                                rhs_u[d][id][0] += c_f * uh[d][id][0];
                                rhs_u[d][id][1] += c_f * uh[d][id][1];
                            }
                        }
                    }
                }
            }
        }
    }

    /* Project rhs_u onto divergence-free subspace and dealias */
    dealias_project(s, rhs_u, 1);
}

/* ---------- Advance particles one step (exact exponential integrator) ---------- */
static void advance_particles_euler_exp(
    const double *u0x, const double *u0y, const double *u0z, const double *s_field,
    int N, int cubic, int mode, int Np,
    const double *x0, const double *y0, const double *z0,
    const double *vx0, const double *vy0, const double *vz0, const double *r0,
    double *x1, double *y1, double *z1,
    double *vx1, double *vy1, double *vz1, double *r1,
    double *dx, double *dy, double *dz,
    double dt, double tau_p0, double Gamma_r, double tau_eta0, double v_g0, double r_min,
    int update_disp) {
    double gr_dt = (mode == 3 || mode == 4 || mode == 5 || mode == 6) ? 0.0 : (Gamma_r * dt / tau_eta0);
    #pragma omp parallel for schedule(static)
    for (int p = 0; p < Np; p++) {
        double ux = interp_scalar(u0x, N, x0[p], y0[p], z0[p], cubic);
        double uy = interp_scalar(u0y, N, x0[p], y0[p], z0[p], cubic);
        double uz = interp_scalar(u0z, N, x0[p], y0[p], z0[p], cubic);
        double rh = r0[p];
        if (gr_dt != 0.0) {
            double sp = interp_scalar(s_field, N, x0[p], y0[p], z0[p], cubic);
            double r2 = rh * rh + gr_dt * sp;
            if (r2 < r_min * r_min) r2 = r_min * r_min;
            rh = sqrt(r2);
        }
        double rh_eff = (mode == 4) ? 1.0 : rh;
        double tau_p = tau_p0 * rh_eff * rh_eff;
        double vg = v_g0 * rh_eff * rh_eff; /* Stokes settling speed proportional to r^2 */
        double dxi, dyi, dzi;
        if (tau_p < 1e-12) {
            vx1[p] = ux; vy1[p] = uy; vz1[p] = uz - vg;
            dxi = ux * dt; dyi = uy * dt; dzi = (uz - vg) * dt;
        } else {
            double e = exp(-dt / tau_p);
            double om = 1.0 - e;
            double uz_eq = uz - vg;
            vx1[p] = e * vx0[p] + om * ux;
            vy1[p] = e * vy0[p] + om * uy;
            vz1[p] = e * vz0[p] + om * uz_eq;
            dxi = tau_p * om * (vx0[p] - ux) + ux * dt;
            dyi = tau_p * om * (vy0[p] - uy) + uy * dt;
            dzi = tau_p * om * (vz0[p] - uz_eq) + uz_eq * dt;
        }
        x1[p] = wrap_L(x0[p] + dxi);
        y1[p] = wrap_L(y0[p] + dyi);
        z1[p] = wrap_L(z0[p] + dzi);
        r1[p] = rh;
        if (update_disp) { dx[p] = dxi; dy[p] = dyi; dz[p] = dzi; }
    }
}

/* ---------- Exact first-touch collision detector + Q-backtracking ---------- */
static void backtrack_vortex(const sim_t *s, const cfg_t *cfg, int p, double *Qv_out, double *ts_out) {
    /* Backtrack particle p in circular buffer Q_hist (most recent at hist_head-1) */
    int H = s->hist_len;
    int avail = s->hist_filled ? H : s->hist_head;
    *Qv_out = -1.0; *ts_out = -1.0;
    if (avail < 2) return;
    int pos = (s->hist_head - 1 + H) % H;
    int k_enter = -1;
    /* Find when particle entered straining zone (last index with Q > 0 going backward) */
    for (int step = 0; step < avail; step++) {
        int idx = (pos - step + H) % H;
        float qv = s->Q_hist[(size_t)p * H + idx];
        if (qv > 0.0f) { k_enter = step; break; }
    }
    if (k_enter < 0) return;
    double ts = (double)k_enter * s->hist_dt; /* in raw time units */
    /* Track max Q inside the vortical region up to max_t_bt inside it */
    int max_vsteps = (int)ceil((cfg->max_t_bt * cfg->tau_eta0) / s->hist_dt);
    float qmax = -1e30f;
    for (int step = k_enter; step < avail && (step - k_enter) <= max_vsteps; step++) {
        int idx = (pos - step + H) % H;
        float qv = s->Q_hist[(size_t)p * H + idx];
        if (qv <= 0.0f) break;
        if (qv > qmax) qmax = qv;
    }
    if (qmax > 0.0f) {
        *Qv_out = (double)qmax;
        *ts_out = ts / cfg->tau_eta0;
    }
}

static void detect_collisions(sim_t *s, const cfg_t *cfg, coll_stats_t *st,
                              double t_now, double dt, double tau_eta, double u_eta) {
    int Np = s->Np;
    if (Np < 2 || cfg->skip_collisions) return;
    double a0 = cfg->a_frac * cfg->eta0;
    double rmax = 1.0, vmax = 0.0;
    for (int p = 0; p < Np; p++) {
        double rh = (cfg->mode == 4) ? 1.0 : s->r_hat[p];
        if (rh > rmax) rmax = rh;
        double d2 = s->dxp[p]*s->dxp[p] + s->dyp[p]*s->dyp[p] + s->dzp[p]*s->dzp[p];
        if (d2 > vmax) vmax = d2;
    }
    vmax = sqrt(vmax);
    double d_search = 2.0 * a0 * rmax + 2.0 * vmax + 1e-9;
    int M_need = (int)floor(TWO_PI / d_search);
    if (M_need < 4) M_need = 4;
    if (M_need > 64) M_need = 64;
    s->cll.M = M_need;
    cll_build(&s->cll, s->xp0, s->yp0, s->zp0, Np);

    /* Expected ST rate over dt (for reference comparison) */
    double rm_mean = 0.0;
    if (cfg->mode == 4) rm_mean = 1.0;
    else { for (int p = 0; p < Np; p++) rm_mean += s->r_hat[p]; rm_mean /= Np; }
    double Rc_mean = 2.0 * a0 * rm_mean;
    double Vbox = TWO_PI * TWO_PI * TWO_PI;
    double n_num = (double)Np / Vbox;
    st->sum_n_expected_ST += sqrt(TWO_PI / 15.0) * n_num * n_num * (Rc_mean*Rc_mean*Rc_mean) / tau_eta * Vbox * dt;
    st->sum_t_used += dt;

    /* Scan cells (deterministic serial loop over rare collisions, fast because M~48-64) */
    int M = s->cll.M;
    double qth = cfg->q_thresh;
    int t_split = (t_now < 0.5 * cfg->t_end_tau * cfg->tau_eta0);
    /* Pre-check half-shell offsets: 13 neighbors + self */
    static const int ox[13] = {1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0};
    static const int oy[13] = {-1,-1,-1, 0, 0, 0, 1, 1, 1, 1, 1, 1, 0};
    static const int oz[13] = {-1, 0, 1,-1, 0, 1,-1, 0, 1,-1, 0, 1, 1};

    for (int cx = 0; cx < M; cx++) for (int cy = 0; cy < M; cy++) for (int cz = 0; cz < M; cz++) {
        int c0 = (cx * M + cy) * M + cz;
        for (int i = s->cll.head[c0]; i >= 0; i = s->cll.next[i]) {
            double ri0 = a0 * ((cfg->mode == 4) ? 1.0 : s->r_hat0[i]);
            double ri1 = a0 * ((cfg->mode == 4) ? 1.0 : s->r_hat[i]);
            for (int nb = -1; nb < 13; nb++) {
                int j;
                if (nb == -1) {
                    j = s->cll.next[i]; /* self cell: only j after i */
                } else {
                    int nx = (cx + ox[nb] + M) % M;
                    int ny = (cy + oy[nb] + M) % M;
                    int nz = (cz + oz[nb] + M) % M;
                    j = s->cll.head[(nx * M + ny) * M + nz];
                }
                for (; j >= 0; j = s->cll.next[j]) {
                    double rj0 = a0 * ((cfg->mode == 4) ? 1.0 : s->r_hat0[j]);
                    double rj1 = a0 * ((cfg->mode == 4) ? 1.0 : s->r_hat[j]);
                    double R0 = ri0 + rj0, R1 = ri1 + rj1, dR = R1 - R0;
                    double d0x = min_img(s->xp0[i] - s->xp0[j]);
                    double d0y = min_img(s->yp0[i] - s->yp0[j]);
                    double d0z = min_img(s->zp0[i] - s->zp0[j]);
                    double d02 = d0x*d0x + d0y*d0y + d0z*d0z;
                    if (d02 <= R0*R0) continue; /* already overlapping: do not double-count */
                    double vx_r = s->dxp[i] - s->dxp[j];
                    double vy_r = s->dyp[i] - s->dyp[j];
                    double vz_r = s->dzp[i] - s->dzp[j];
                    double a = vx_r*vx_r + vy_r*vy_r + vz_r*vz_r - dR*dR;
                    double b = d0x*vx_r + d0y*vy_r + d0z*vz_r - R0*dR;
                    double c = d02 - R0*R0;
                    /* Need smallest root alpha in (0, 1] with derivative 2*(a*alpha + b) < 0 */
                    double alpha = -1.0;
                    if (fabs(a) > 1e-24) {
                        double disc = b*b - a*c;
                        if (disc < 0.0) continue;
                        double sd = sqrt(disc);
                        double a1 = (-b - sd) / a;
                        double a2 = (-b + sd) / a;
                        if (a1 > 0.0 && a1 <= 1.0 && (a*a1 + b) < 0.0) alpha = a1;
                        else if (a2 > 0.0 && a2 <= 1.0 && (a*a2 + b) < 0.0) alpha = a2;
                    } else if (b < 0.0) {
                        double a1 = -c / (2.0 * b);
                        if (a1 > 0.0 && a1 <= 1.0) alpha = a1;
                    }
                    if (alpha < 0.0) continue;

                    /* Exact first-touch event! */
                    double dcx = d0x + alpha * vx_r;
                    double dcy = d0y + alpha * vy_r;
                    double dcz = d0z + alpha * vz_r;
                    double dlen = sqrt(dcx*dcx + dcy*dcy + dcz*dcz);
                    if (dlen < 1e-18) continue;
                    double nx_s = dcx/dlen, ny_s = dcy/dlen, nz_s = dcz/dlen;
                    double wx = (1-alpha)*(s->vx0[i]-s->vx0[j]) + alpha*(s->vx[i]-s->vx[j]);
                    double wy = (1-alpha)*(s->vy0[i]-s->vy0[j]) + alpha*(s->vy[i]-s->vy[j]);
                    double wz = (1-alpha)*(s->vz0[i]-s->vz0[j]) + alpha*(s->vz[i]-s->vz[j]);
                    double wmag = sqrt(wx*wx + wy*wy + wz*wz);
                    double dv_par = -(wx*nx_s + wy*ny_s + wz*nz_s);
                    if (dv_par <= 0.0) dv_par = -(vx_r*nx_s + vy_r*ny_s + vz_r*nz_s) / dt;
                    if (dv_par <= 0.0) continue;
                    double cos_th = (wmag > 1e-18) ? fabs(wx*nx_s + wy*ny_s + wz*nz_s) / wmag : 0.0;
                    double dv_n = dv_par / u_eta;
                    double dv_0 = dv_par / cfg->u_eta0;

                    double xc = wrap_L(s->xp0[j] + alpha*s->dxp[j] + 0.5*dcx);
                    double yc = wrap_L(s->yp0[j] + alpha*s->dyp[j] + 0.5*dcy);
                    double zc = wrap_L(s->zp0[j] + alpha*s->dzp[j] + 0.5*dcz);
                    double Araw[3][3], Q, R2, S2, Q0, R20, S20;
                    eval_grad_u_at(s->u[0], s->u[1], s->u[2], s->N, xc, yc, zc, Araw);
                    compute_QRS(Araw, tau_eta, &Q, &R2, &S2);
                    compute_QRS(Araw, cfg->tau_eta0, &Q0, &R20, &S20);

                    st->n_tot += 1.0;
                    if (t_split) st->n_early += 1.0; else st->n_late += 1.0;
                    st->sum_Q += Q; st->sum_Q2 += Q*Q; st->sum_Q0 += Q0;
                    st->sum_dv_tot += dv_n; st->sum_dv2_tot += dv_n*dv_n; st->sum_dv0_tot += dv_0;
                    st->sum_r_coll += 0.5 * (ri0 + rj0) / a0;
                    int ibv = (int)(dv_n / DV_MAX * NB_V); if (ibv >= NB_V) ibv = NB_V - 1; if (ibv < 0) ibv = 0;
                    st->hist_dv_tot[ibv] += 1.0;
                    int ibq = (int)((Q - Q_HIST_MIN) / (Q_HIST_MAX - Q_HIST_MIN) * NB_Q);
                    if (ibq >= 0 && ibq < NB_Q) st->hist_Q[ibq] += 1.0;
                    int ibc = (int)(cos_th * NB_C); if (ibc >= NB_C) ibc = NB_C - 1; if (ibc < 0) ibc = 0;

                    if (Q > 0.0) { st->n_pos += 1.0; st->sum_dv_pos += dv_n; }
                    else { st->n_neg += 1.0; st->sum_dv_neg += dv_n; }
                    if (Q > qth) {
                        st->n_spos += 1.0; st->sum_dv_spos += dv_n; st->sum_dv2_spos += dv_n*dv_n;
                        st->sum_dv0_spos += dv_0; st->sum_cos_spos += cos_th;
                        st->hist_dv_spos[ibv] += 1.0; st->hist_cos_spos[ibc] += 1.0;
                    } else if (Q < -qth) {
                        st->n_sneg += 1.0; st->sum_dv_sneg += dv_n; st->sum_dv2_sneg += dv_n*dv_n;
                        st->sum_dv0_sneg += dv_0; st->sum_cos_sneg += cos_th;
                        st->hist_dv_sneg[ibv] += 1.0; st->hist_cos_sneg[ibc] += 1.0;
                    }

                    /* Vortex-strain backtracking for collisions in Q < 0 */
                    double Qv_best = -1.0, ts_best = -1.0;
                    if (Q < 0.0) {
                        st->bt_total_neg += 1.0;
                        double qvi, tsi, qvj, tsj;
                        backtrack_vortex(s, cfg, i, &qvi, &tsi);
                        backtrack_vortex(s, cfg, j, &qvj, &tsj);
                        /* Picardo et al. (2019): pick particles that left a vortical region (both if both qualify) */
                        int pair_has = 0, pair_3tau = 0;
                        double qvs[2] = {qvi, qvj}, tss[2] = {tsi, tsj};
                        for (int m = 0; m < 2; m++) {
                            if (tss[m] >= 0.0) {
                                pair_has = 1;
                                if (tss[m] <= 3.0) pair_3tau = 1;
    /* Align BT bins to exact multiples of hist_dt/tau_eta0 = 1/6 to eliminate float aliasing */
    if (tss[m] >= 0.0 && tss[m] < T_BT_MAX) {
        int ibt = (int)llround(tss[m] / (cfg->tau_eta0 > 0 ? (s->hist_dt / cfg->tau_eta0) : (1.0/6.0)));
        if (ibt >= 0 && ibt < NB_T) {
                                        st->bt_cnt[ibt] += 1.0;
                                        st->bt_Qvort[ibt] += qvs[m];
                                        st->bt_Qcol[ibt] += Q;
                                        st->bt_dv[ibt] += dv_n;
                                        st->bt_dv2[ibt] += dv_n*dv_n;
                                        if (Q < -qth) {
                                            st->bt_cnt_hi[ibt] += 1.0;
                                            st->bt_Qvort_hi[ibt] += qvs[m];
                                            st->bt_Qcol_hi[ibt] += Q;
                                            st->bt_dv_hi[ibt] += dv_n;
                                        }
                                    }
                                }
                                if (ts_best < 0.0 || tss[m] < ts_best) { ts_best = tss[m]; Qv_best = qvs[m]; }
                            }
                        }
                        if (pair_has) st->bt_with_vortex += 1.0;
                        if (pair_3tau) st->bt_within_3tau += 1.0;
                    }
                    if (st->ev_fp && st->ev_cnt < st->ev_max) {
                        fprintf(st->ev_fp, "%.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f %.5f %.5f\n",
                                t_now / cfg->tau_eta0, dv_n, dv_0, cos_th, Q, Q0, R2, S2, Qv_best, ts_best, 0.5*(ri0+rj0)/a0);
                        st->ev_cnt++;
                    }
                }
            }
        }
    }
}

/* ---------- Push Q along all particles into circular buffer ---------- */
static void record_Q_history(sim_t *s, double tau_eta) {
    int Np = s->Np, H = s->hist_len, h = s->hist_head;
    #pragma omp parallel for schedule(static)
    for (int p = 0; p < Np; p++) {
        double Araw[3][3], Q, R2, S2;
        eval_grad_u_at(s->u[0], s->u[1], s->u[2], s->N, s->xp[p], s->yp[p], s->zp[p], Araw);
        compute_QRS(Araw, tau_eta, &Q, &R2, &S2);
        s->Q_hist[(size_t)p * H + h] = (float)Q;
    }
    s->hist_head = (h + 1) % H;
    if (s->hist_head == 0) s->hist_filled = 1;
}

/* ---------- Compute spectral A_ij to check FD4 accuracy + sample Eulerian & particle Q/theta ---------- */
static void eulerian_particle_Q_diag(sim_t *s, const cfg_t *cfg, double tau_eta,
                                     double *f_vol_pos, double *f_vol_spos, double *f_vol_sneg,
                                     double *n_pos_ratio, double *n_spos_ratio, double *n_sneg_ratio,
                                     double *Q_part_mean, double *th_pos_mean, double *th_neg_mean,
                                     double *th_Q_corr, double *baro_prod, double *stretching, double *ens_diss,
                                     double *Q_eul_mean, double *fd_err_rel) {
    int N = s->N, Nz2 = s->Nz2;
    /* Compute w_i already or via spectral, and grad(u) row by row? Need 9 fields -> do 3x3 reusing buf1/buf2/buf3 + cd? Let's compute Q & th stats using FD4 in parallel (fast!) + compare 1000 pts with spectral */
    double fpos = 0.0, fspos = 0.0, fsneg = 0.0, qsum = 0.0;
    double thp = 0.0, thn = 0.0, cpos = 0.0, cneg = 0.0, thq = 0.0, th2 = 0.0, q2 = 0.0;
    double s_str = 0.0, b_pr = 0.0, diss = 0.0;
    double qth = cfg->q_thresh;
    double B0 = (cfg->mode == 0 || cfg->mode == 4) ? (cfg->Ri_eta0 * cfg->u_eta0 / cfg->tau_eta0) : 0.0;
    double thm = 0.0;
    for (size_t id = 0; id < s->nr; id++) thm += s->th[id];
    thm /= s->nr;
    int stride = (N >= 192) ? 2 : 1; /* subsample 1 in 8 at N>=192 for speed */
    double cnt = 0.0;
    #pragma omp parallel for reduction(+:fpos,fspos,fsneg,qsum,thp,thn,cpos,cneg,thq,th2,q2,s_str,b_pr,diss,cnt) schedule(static)
    for (int i = 0; i < N; i += stride) {
        for (int j = 0; j < N; j += stride) {
            for (int k = 0; k < N; k += stride) {
                double Araw[3][3];
                for (int n = 0; n < 3; n++) {
                    Araw[0][n] = fd4_d(s->u[0], N, i, j, k, n);
                    Araw[1][n] = fd4_d(s->u[1], N, i, j, k, n);
                    Araw[2][n] = fd4_d(s->u[2], N, i, j, k, n);
                }
                double Q, R2, S2;
                compute_QRS(Araw, tau_eta, &Q, &R2, &S2);
                double thv = s->th[idx_r(i,j,k,N)] - thm;
                cnt += 1.0; qsum += Q; th2 += thv*thv; q2 += Q*Q; thq += thv*Q;
                if (Q > 0.0) { fpos += 1.0; thp += thv; cpos += 1.0; }
                else { thn += thv; cneg += 1.0; }
                if (Q > qth) fspos += 1.0;
                if (Q < -qth) fsneg += 1.0;
                /* Enstrophy budget terms: w_i S_ij w_j, w . (grad B x e_z), nu (dw)^2 */
                double wx = Araw[2][1] - Araw[1][2];
                double wy = Araw[0][2] - Araw[2][0];
                double wz = Araw[1][0] - Araw[0][1];
                double wv[3] = {wx, wy, wz};
                double str = 0.0;
                for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++)
                    str += wv[a] * 0.5*(Araw[a][b]+Araw[b][a]) * wv[b];
                s_str += str;
                if (B0 != 0.0) {
                    double dthx = fd4_d(s->th, N, i, j, k, 0);
                    double dthy = fd4_d(s->th, N, i, j, k, 1);
                    /* curl(B e_z) = (dB/dy, -dB/dx, 0) */
                    b_pr += B0 * (wx * dthy - wy * dthx);
                }
                double d2 = 0.0;
                for (int a=0;a<3;a++) for (int b=0;b<3;b++) d2 += Araw[a][b]*Araw[a][b];
                diss += cfg->nu * d2; /* approximate; exact spectral diss reported separately */
            }
        }
    }
    *f_vol_pos = fpos / cnt; *f_vol_spos = fspos / cnt; *f_vol_sneg = fsneg / cnt;
    *Q_eul_mean = qsum / cnt;
    *th_pos_mean = (cpos > 0) ? thp / cpos : 0.0;
    *th_neg_mean = (cneg > 0) ? thn / cneg : 0.0;
    *th_Q_corr = (th2 > 1e-24 && q2 > 1e-24) ? thq / sqrt(th2 * q2) : 0.0;
    *stretching = s_str / cnt;
    *baro_prod = b_pr / cnt;
    *ens_diss = diss / cnt;

    /* Particle-sampled Q and density ratios */
    double np_pos = 0.0, np_spos = 0.0, np_sneg = 0.0, qpm = 0.0;
    #pragma omp parallel for reduction(+:np_pos,np_spos,np_sneg,qpm) schedule(static)
    for (int p = 0; p < s->Np; p++) {
        double Araw[3][3], Q, R2, S2;
        eval_grad_u_at(s->u[0], s->u[1], s->u[2], N, s->xp[p], s->yp[p], s->zp[p], Araw);
        compute_QRS(Araw, tau_eta, &Q, &R2, &S2);
        qpm += Q;
        if (Q > 0.0) np_pos += 1.0;
        if (Q > qth) np_spos += 1.0;
        if (Q < -qth) np_sneg += 1.0;
    }
    if (s->Np > 0) {
        *Q_part_mean = qpm / s->Np;
        *n_pos_ratio = (*f_vol_pos > 0) ? (np_pos / s->Np) / (*f_vol_pos) : 0.0;
        *n_spos_ratio = (*f_vol_spos > 0) ? (np_spos / s->Np) / (*f_vol_spos) : 0.0;
        *n_sneg_ratio = (*f_vol_sneg > 0) ? (np_sneg / s->Np) / (*f_vol_sneg) : 0.0;
    } else {
        *Q_part_mean = *n_pos_ratio = *n_spos_ratio = *n_sneg_ratio = 0.0;
    }

    *fd_err_rel = -1.0;
    if (cfg->check_fd_vs_spec) {
        /* Exact spectral vorticity magnitude comparison vs FD4 */
        double err2 = 0.0, ref2 = 0.0;
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < N; i++) {
            int kx = kidx(i, N);
            for (int j = 0; j < N; j++) {
                int ky = kidx(j, N);
                for (int k = 0; k < Nz2; k++) {
                    size_t id = idx_c(i, j, k, N, Nz2);
                    double u0r=s->uh[0][id][0], u0i=s->uh[0][id][1];
                    double u1r=s->uh[1][id][0], u1i=s->uh[1][id][1];
                    double u2r=s->uh[2][id][0], u2i=s->uh[2][id][1];
                    s->tmpc[0][id][0] = -(ky*u2i - k*u1i); s->tmpc[0][id][1] = (ky*u2r - k*u1r);
                    s->tmpc[1][id][0] = -(k*u0i - kx*u2i); s->tmpc[1][id][1] = (k*u0r - kx*u2r);
                    s->tmpc[2][id][0] = -(kx*u1i - ky*u0i); s->tmpc[2][id][1] = (kx*u1r - ky*u0r);
                }
            }
        }
        for (int d = 0; d < 3; d++) do_c2r(&s->fft, s->tmpc[d], s->w[d]);
        #pragma omp parallel for reduction(+:err2,ref2) schedule(static)
        for (int i = 0; i < N; i += 2) for (int j = 0; j < N; j += 2) for (int k = 0; k < N; k += 2) {
            double wx = fd4_d(s->u[2],N,i,j,k,1) - fd4_d(s->u[1],N,i,j,k,2);
            double wy = fd4_d(s->u[0],N,i,j,k,2) - fd4_d(s->u[2],N,i,j,k,0);
            double wz = fd4_d(s->u[1],N,i,j,k,0) - fd4_d(s->u[0],N,i,j,k,1);
            size_t id = idx_r(i,j,k,N);
            double ex = wx - s->w[0][id], ey = wy - s->w[1][id], ez = wz - s->w[2][id];
            err2 += ex*ex + ey*ey + ez*ez;
            ref2 += s->w[0][id]*s->w[0][id] + s->w[1][id]*s->w[1][id] + s->w[2][id]*s->w[2][id];
        }
        *fd_err_rel = sqrt(err2 / fmax(1e-30, ref2));
    }
}

/* ---------- Exact spectral energy spectrum ---------- */
static void write_spectrum(sim_t *s, const char *path, int step, double t, double tau_eta) {
    int N = s->N, Nz2 = s->Nz2, kmax = s->fft.kcut;
    double *Ek = (double*)calloc(kmax + 2, sizeof(double));
    double *Tk = (double*)calloc(kmax + 2, sizeof(double));
    for (int i = 0; i < N; i++) {
        int kx = kidx(i, N);
        for (int j = 0; j < N; j++) {
            int ky = kidx(j, N);
            for (int k = 0; k < Nz2; k++) {
                int kk = (int)lrint(sqrt((double)(kx*kx + ky*ky + k*k)));
                if (kk > kmax || kk < 0) continue;
                double mult = (k == 0 || (N%2==0 && k==N/2)) ? 1.0 : 2.0;
                size_t id = idx_c(i, j, k, N, Nz2);
                double u2 = s->uh[0][id][0]*s->uh[0][id][0] + s->uh[0][id][1]*s->uh[0][id][1]
                          + s->uh[1][id][0]*s->uh[1][id][0] + s->uh[1][id][1]*s->uh[1][id][1]
                          + s->uh[2][id][0]*s->uh[2][id][0] + s->uh[2][id][1]*s->uh[2][id][1];
                Ek[kk] += 0.5 * mult * u2;
                if (kk > 0) Tk[kk] += mult * (s->thh[id][0]*s->thh[id][0] + s->thh[id][1]*s->thh[id][1]);
            }
        }
    }
    FILE *fp = fopen(path, "a");
    if (fp) {
        fprintf(fp, "# step=%d t=%.6f tau_eta=%.6f\n", step, t, tau_eta);
        for (int k = 1; k <= kmax; k++) fprintf(fp, "%d %.8e %.8e\n", k, Ek[k], Tk[k]);
        fclose(fp);
    }
    free(Ek); free(Tk);
}

/* ---------- Checkpoint I/O ---------- */
typedef struct {
    int32_t magic, N, Np, hist_len, hist_head, hist_filled;
    double nu, eps0, eta0, tau_eta0, u_eta0, St0, hist_dt, t;
} ckpt_hdr_t;

static void save_checkpoint(const sim_t *s, const cfg_t *cfg, const char *path, double t) {
    FILE *fp = fopen(path, "wb");
    if (!fp) { fprintf(stderr, "ERROR: cannot write checkpoint %s\n", path); exit(1); }
    ckpt_hdr_t h = {0x434C4431, s->N, s->Np, s->hist_len, s->hist_head, s->hist_filled,
                    cfg->nu, cfg->eps0, cfg->eta0, cfg->tau_eta0, cfg->u_eta0, cfg->St0, s->hist_dt, t};
    fwrite(&h, sizeof(h), 1, fp);
    for (int d = 0; d < 3; d++) fwrite(s->uh[d], sizeof(fftw_complex), s->nc, fp);
    if (s->Np > 0) {
        fwrite(s->xp, sizeof(double), s->Np, fp);
        fwrite(s->yp, sizeof(double), s->Np, fp);
        fwrite(s->zp, sizeof(double), s->Np, fp);
        fwrite(s->vx, sizeof(double), s->Np, fp);
        fwrite(s->vy, sizeof(double), s->Np, fp);
        fwrite(s->vz, sizeof(double), s->Np, fp);
        fwrite(s->Q_hist, sizeof(float), (size_t)s->Np * s->hist_len, fp);
    }
    fclose(fp);
    printf("Saved checkpoint: %s (N=%d, Np=%d, t=%.4f, hist_filled=%d, hist_head=%d)\n",
           path, s->N, s->Np, t, s->hist_filled, s->hist_head);
}

static void load_checkpoint(sim_t *s, cfg_t *cfg, const char *path) {
    FILE *fp = fopen(path, "rb");
    if (!fp) { fprintf(stderr, "ERROR: cannot read checkpoint %s\n", path); exit(1); }
    ckpt_hdr_t h;
    if (fread(&h, sizeof(h), 1, fp) != 1 || h.magic != 0x434C4431) {
        fprintf(stderr, "ERROR: bad checkpoint header %s\n", path); exit(1);
    }
    if (h.N != s->N) {
        fprintf(stderr, "ERROR: checkpoint N=%d != cfg N=%d\n", h.N, s->N); exit(1);
    }
    for (int d = 0; d < 3; d++) {
        if (fread(s->uh[d], sizeof(fftw_complex), s->nc, fp) != s->nc) { fprintf(stderr, "short read u\n"); exit(1); }
    }
    cfg->eps0 = h.eps0; cfg->eta0 = h.eta0; cfg->tau_eta0 = h.tau_eta0; cfg->u_eta0 = h.u_eta0;
    if (!cfg->init_uniform_drops && h.Np == s->Np && h.hist_len == s->hist_len) {
        if (fread(s->xp, sizeof(double), s->Np, fp) != (size_t)s->Np ||
            fread(s->yp, sizeof(double), s->Np, fp) != (size_t)s->Np ||
            fread(s->zp, sizeof(double), s->Np, fp) != (size_t)s->Np ||
            fread(s->vx, sizeof(double), s->Np, fp) != (size_t)s->Np ||
            fread(s->vy, sizeof(double), s->Np, fp) != (size_t)s->Np ||
            fread(s->vz, sizeof(double), s->Np, fp) != (size_t)s->Np ||
            fread(s->Q_hist, sizeof(float), (size_t)s->Np * s->hist_len, fp) != (size_t)s->Np * s->hist_len) {
            fprintf(stderr, "ERROR: short read particles\n"); exit(1);
        }
        s->hist_head = h.hist_head; s->hist_filled = h.hist_filled; s->hist_dt = h.hist_dt;
        for (int p = 0; p < s->Np; p++) s->r_hat[p] = 1.0;
        if (!cfg->override_st) cfg->St0 = h.St0;
    } else if (s->Np > 0) {
        printf("NOTE: seeding fresh uniform droplets (ic Np=%d, req Np=%d, init_uniform=%d)\n",
               h.Np, s->Np, cfg->init_uniform_drops);
        rng_t rng; rng_seed(&rng, cfg->seed + 77777);
        compute_u_and_w(s, 0);
        for (int p = 0; p < s->Np; p++) {
            s->xp[p] = TWO_PI * rng_u(&rng);
            s->yp[p] = TWO_PI * rng_u(&rng);
            s->zp[p] = TWO_PI * rng_u(&rng);
            s->vx[p] = interp_scalar(s->u[0], s->N, s->xp[p], s->yp[p], s->zp[p], cfg->interp_cubic);
            s->vy[p] = interp_scalar(s->u[1], s->N, s->xp[p], s->yp[p], s->zp[p], cfg->interp_cubic);
            s->vz[p] = interp_scalar(s->u[2], s->N, s->xp[p], s->yp[p], s->zp[p], cfg->interp_cubic);
            s->r_hat[p] = 1.0;
        }
        s->hist_dt = cfg->tau_eta0 / 6.0;
        s->hist_head = 0; s->hist_filled = 0;
    }
    fclose(fp);
    printf("Loaded checkpoint: %s (N=%d, Np=%d, eps0=%.6e, eta0=%.5f, tau_eta0=%.5f, u_eta0=%.5f)\n",
           path, h.N, h.Np, cfg->eps0, cfg->eta0, cfg->tau_eta0, cfg->u_eta0);
}

/* ---------- Initialize HIT spectrum or Taylor-Green vortex ---------- */
static void init_velocity_hit(sim_t *s, const cfg_t *cfg) {
    int N = s->N, Nz2 = s->Nz2;
    rng_t rng; rng_seed(&rng, cfg->seed);
    memset(s->uh[0], 0, s->nc * sizeof(fftw_complex));
    memset(s->uh[1], 0, s->nc * sizeof(fftw_complex));
    memset(s->uh[2], 0, s->nc * sizeof(fftw_complex));
    for (int i = 0; i < N; i++) {
        int kx = kidx(i, N);
        for (int j = 0; j < N; j++) {
            int ky = kidx(j, N);
            for (int k = 0; k < Nz2; k++) {
                double km = sqrt((double)(kx*kx + ky*ky + k*k));
                if (km < 0.5 || km > 6.5) continue;
                double amp = pow(km, 2.0) * exp(-0.5 * (km / 2.5) * (km / 2.5)) / km;
                size_t id = idx_c(i, j, k, N, Nz2);
                for (int d = 0; d < 3; d++) {
                    s->uh[d][id][0] = amp * rng_n(&rng);
                    s->uh[d][id][1] = amp * rng_n(&rng);
                }
            }
        }
    }
    dealias_project(s, s->uh, 1);
    /* Enforce Hermitian symmetry on k=0 plane by transforming r2c(c2r) */
    for (int d = 0; d < 3; d++) { do_c2r(&s->fft, s->uh[d], s->u[d]); do_r2c(&s->fft, s->u[d], s->uh[d]); }
    dealias_project(s, s->uh, 1);
    diag_t d; compute_turb_diag(s, cfg, &d);
    double target_E = 1.5; /* urms = 1.0 initially */
    double scale = sqrt(target_E / fmax(1e-20, d.E));
    for (int c = 0; c < 3; c++)
        for (size_t id = 0; id < s->nc; id++) { s->uh[c][id][0] *= scale; s->uh[c][id][1] *= scale; }
}

static void init_velocity_tgv(sim_t *s) {
    int N = s->N; double dx = TWO_PI / N;
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < N; i++) {
        double x = i * dx;
        for (int j = 0; j < N; j++) {
            double y = j * dx;
            for (int k = 0; k < N; k++) {
                double z = k * dx;
                size_t id = idx_r(i,j,k,N);
                s->u[0][id] =  sin(x) * cos(y) * cos(z);
                s->u[1][id] = -cos(x) * sin(y) * cos(z);
                s->u[2][id] = 0.0;
            }
        }
    }
    for (int d = 0; d < 3; d++) do_r2c(&s->fft, s->u[d], s->uh[d]);
    dealias_project(s, s->uh, 1);
}

static void write_coll_summary(const char *path, const coll_stats_t *st, const cfg_t *cfg) {
    FILE *fp = fopen(path, "w");
    if (!fp) return;
    double nt = st->n_tot > 0 ? st->n_tot : 1.0;
    double V = TWO_PI * TWO_PI * TWO_PI;
    double rate = st->n_tot / (V * fmax(1e-20, st->sum_t_used));
    double rate_st_ratio = st->sum_n_expected_ST > 0 ? st->n_tot / st->sum_n_expected_ST : 0.0;
    fprintf(fp, "# mode=%d N=%d Np=%d St0=%.4f a_frac=%.4f Ri_eta0=%.5f Da0=%.5f Gamma_r=%.5f Sv=%.4f\n",
            cfg->mode, cfg->N, cfg->Np, cfg->St0, cfg->a_frac, cfg->Ri_eta0, cfg->Da0, cfg->Gamma_r, cfg->Sv);
    fprintf(fp, "n_tot %.0f\n", st->n_tot);
    fprintf(fp, "n_early %.0f\nn_late %.0f\n", st->n_early, st->n_late);
    fprintf(fp, "t_used %.8e\n", st->sum_t_used);
    fprintf(fp, "t_used_tau %.8e\n", st->sum_t_used / cfg->tau_eta0);
    fprintf(fp, "rate_raw %.8e\n", rate);
    fprintf(fp, "n_expected_ST %.6f\n", st->sum_n_expected_ST);
    fprintf(fp, "rate_over_ST %.8f\n", rate_st_ratio);
    fprintf(fp, "n_pos %.0f\nn_neg %.0f\nn_spos %.0f\nn_sneg %.0f\n", st->n_pos, st->n_neg, st->n_spos, st->n_sneg);
    fprintf(fp, "frac_pos %.8f\nfrac_neg %.8f\nfrac_spos %.8f\nfrac_sneg %.8f\n",
            st->n_pos/nt, st->n_neg/nt, st->n_spos/nt, st->n_sneg/nt);
    fprintf(fp, "Q_mean %.8f\nQ_rms %.8f\nQ0_mean %.8f\n",
            st->sum_Q/nt, sqrt(fmax(0.0, st->sum_Q2/nt - (st->sum_Q/nt)*(st->sum_Q/nt))), st->sum_Q0/nt);
    fprintf(fp, "dv_tot_mean %.8f\ndv_tot_rms %.8f\ndv0_tot_mean %.8f\n",
            st->sum_dv_tot/nt, sqrt(fmax(0.0, st->sum_dv2_tot/nt - (st->sum_dv_tot/nt)*(st->sum_dv_tot/nt))), st->sum_dv0_tot/nt);
    fprintf(fp, "dv_pos_mean %.8f\ndv_neg_mean %.8f\n",
            st->n_pos>0?st->sum_dv_pos/st->n_pos:0.0, st->n_neg>0?st->sum_dv_neg/st->n_neg:0.0);
    fprintf(fp, "dv_spos_mean %.8f\ndv_spos_rms %.8f\ndv_sneg_mean %.8f\ndv_sneg_rms %.8f\n",
            st->n_spos>0?st->sum_dv_spos/st->n_spos:0.0,
            st->n_spos>0?sqrt(fmax(0.0, st->sum_dv2_spos/st->n_spos - pow(st->sum_dv_spos/st->n_spos,2))):0.0,
            st->n_sneg>0?st->sum_dv_sneg/st->n_sneg:0.0,
            st->n_sneg>0?sqrt(fmax(0.0, st->sum_dv2_sneg/st->n_sneg - pow(st->sum_dv_sneg/st->n_sneg,2))):0.0);
    fprintf(fp, "dv0_spos_mean %.8f\ndv0_sneg_mean %.8f\n",
            st->n_spos>0?st->sum_dv0_spos/st->n_spos:0.0, st->n_sneg>0?st->sum_dv0_sneg/st->n_sneg:0.0);
    fprintf(fp, "cos_spos_mean %.8f\ncos_sneg_mean %.8f\n",
            st->n_spos>0?st->sum_cos_spos/st->n_spos:0.0, st->n_sneg>0?st->sum_cos_sneg/st->n_sneg:0.0);
    fprintf(fp, "r_coll_mean %.8f\n", st->sum_r_coll/nt);
    fprintf(fp, "bt_total_neg %.0f\nbt_with_vortex %.0f\nbt_within_3tau %.0f\n",
            st->bt_total_neg, st->bt_with_vortex, st->bt_within_3tau);
    fprintf(fp, "\n# hist_dv (bin_center, tot, spos, sneg)\n");
    for (int i = 0; i < NB_V; i++)
        fprintf(fp, "HDV %.5f %.0f %.0f %.0f\n", (i+0.5)*DV_MAX/NB_V, st->hist_dv_tot[i], st->hist_dv_spos[i], st->hist_dv_sneg[i]);
    fprintf(fp, "\n# hist_cos (bin_center, spos, sneg)\n");
    for (int i = 0; i < NB_C; i++)
        fprintf(fp, "HCOS %.5f %.0f %.0f\n", (i+0.5)/NB_C, st->hist_cos_spos[i], st->hist_cos_sneg[i]);
    fprintf(fp, "\n# hist_Q (bin_center, cnt)\n");
    for (int i = 0; i < NB_Q; i++)
        fprintf(fp, "HQ %.5f %.0f\n", Q_HIST_MIN + (i+0.5)*(Q_HIST_MAX-Q_HIST_MIN)/NB_Q, st->hist_Q[i]);
    fprintf(fp, "\n# backtrack (t_center_tau, cnt, Qvort_mean, Qcol_mean, dv_mean, dv_rms, cnt_hi, Qvort_hi, Qcol_hi, dv_hi)\n");
    for (int i = 0; i < NB_T; i++) {
        double c = st->bt_cnt[i], ch = st->bt_cnt_hi[i];
        double dm = c>0?st->bt_dv[i]/c:0.0;
        double dr = c>0?sqrt(fmax(0.0, st->bt_dv2[i]/c - dm*dm)):0.0;
        fprintf(fp, "BT %.5f %.0f %.6f %.6f %.6f %.6f %.0f %.6f %.6f %.6f\n",
                (i+0.5)*T_BT_MAX/NB_T, c,
                c>0?st->bt_Qvort[i]/c:0.0, c>0?st->bt_Qcol[i]/c:0.0, dm, dr,
                ch, ch>0?st->bt_Qvort_hi[i]/ch:0.0, ch>0?st->bt_Qcol_hi[i]/ch:0.0, ch>0?st->bt_dv_hi[i]/ch:0.0);
    }
    fclose(fp);
}

static void parse_args(cfg_t *c, int argc, char **argv) {
    memset(c, 0, sizeof(*c));
    c->N = 128; c->mode = 0; c->nthreads = 4;
    c->nsteps = 1000; c->diag_every = 20; c->spec_every = 200; c->save_coll = 0;
    c->nu = 0.01; c->Pr = 0.71; c->Sc = 0.59;
    c->chi_T = 0.701812; c->chi_q = 0.298188;
    c->eps_force = 0.5;
    c->Ri_eta0 = 0.5; c->Da0 = 0.1; c->Gamma_r = 0.02;
    c->St0 = 0.6; c->a_frac = 0.10; c->Sv = 0.0;
    c->sigma_f_eta = 1.5;
    c->dt = -1.0; c->dt_tau = 0.02; c->t_end_tau = 30.0;
    c->q_thresh = 0.3; c->max_t_bt = 3.0; c->r_min = 0.05;
    c->Np = 100000; c->hist_len = 60; c->seed = 1;
    c->k_max_mode = 2.5; c->init_s0 = 1.0;
    strcpy(c->out_prefix, "out");
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--N") && i+1<argc) c->N = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--mode") && i+1<argc) c->mode = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--nthreads") && i+1<argc) c->nthreads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--nsteps") && i+1<argc) { c->nsteps = atoi(argv[++i]); c->t_end_tau = -1.0; }
        else if (!strcmp(argv[i], "--t_end_tau") && i+1<argc) c->t_end_tau = atof(argv[++i]);
        else if (!strcmp(argv[i], "--diag_every") && i+1<argc) c->diag_every = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--spec_every") && i+1<argc) c->spec_every = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--Np") && i+1<argc) c->Np = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--nu") && i+1<argc) c->nu = atof(argv[++i]);
        else if (!strcmp(argv[i], "--Pr") && i+1<argc) c->Pr = atof(argv[++i]);
        else if (!strcmp(argv[i], "--Sc") && i+1<argc) c->Sc = atof(argv[++i]);
        else if (!strcmp(argv[i], "--eps_force") && i+1<argc) c->eps_force = atof(argv[++i]);
        else if (!strcmp(argv[i], "--use_force") && i+1<argc) c->use_force = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--Ri_eta0") && i+1<argc) c->Ri_eta0 = atof(argv[++i]);
        else if (!strcmp(argv[i], "--Da0") && i+1<argc) c->Da0 = atof(argv[++i]);
        else if (!strcmp(argv[i], "--Gamma_r") && i+1<argc) c->Gamma_r = atof(argv[++i]);
        else if (!strcmp(argv[i], "--St0") && i+1<argc) { c->St0 = atof(argv[++i]); c->override_st = 1; }
        else if (!strcmp(argv[i], "--a_frac") && i+1<argc) c->a_frac = atof(argv[++i]);
        else if (!strcmp(argv[i], "--Sv") && i+1<argc) c->Sv = atof(argv[++i]);
        else if (!strcmp(argv[i], "--sigma_f_eta") && i+1<argc) c->sigma_f_eta = atof(argv[++i]);
        else if (!strcmp(argv[i], "--dt") && i+1<argc) c->dt = atof(argv[++i]);
        else if (!strcmp(argv[i], "--dt_tau") && i+1<argc) c->dt_tau = atof(argv[++i]);
        else if (!strcmp(argv[i], "--seed") && i+1<argc) c->seed = strtoull(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "--ic") && i+1<argc) strncpy(c->ic_path, argv[++i], 255);
        else if (!strcmp(argv[i], "--save_ic") && i+1<argc) strncpy(c->save_ic_path, argv[++i], 255);
        else if (!strcmp(argv[i], "--out") && i+1<argc) strncpy(c->out_prefix, argv[++i], 255);
        else if (!strcmp(argv[i], "--moist_buoy") && i+1<argc) c->moist_buoy = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--interp") && i+1<argc) c->interp_cubic = (!strcmp(argv[++i], "cubic"));
        else if (!strcmp(argv[i], "--sustained_s") && i+1<argc) c->sustained_s = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--alpha_s") && i+1<argc) c->alpha_s = atof(argv[++i]);
        else if (!strcmp(argv[i], "--init_uniform") && i+1<argc) c->init_uniform_drops = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--check_fd") && i+1<argc) c->check_fd_vs_spec = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--skip_coll") && i+1<argc) c->skip_collisions = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--save_coll") && i+1<argc) c->save_coll = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--q_thresh") && i+1<argc) c->q_thresh = atof(argv[++i]);
        else if (!strcmp(argv[i], "--init_s0") && i+1<argc) c->init_s0 = atof(argv[++i]);
        else if (!strcmp(argv[i], "--ab2") && i+1<argc) c->use_ab2 = atoi(argv[++i]);
        else { fprintf(stderr, "Unknown arg: %s\n", argv[i]); exit(1); }
    }
}

int main(int argc, char **argv) {
    cfg_t cfg; parse_args(&cfg, argc, argv);
    omp_set_num_threads(cfg.nthreads);

    sim_t sim;
    sim_alloc(&sim, &cfg);

    /* Initialize fields */
    memset(sim.thh, 0, sim.nc * sizeof(fftw_complex));
    memset(sim.qvh, 0, sim.nc * sizeof(fftw_complex));
    memset(sim.th, 0, sim.nr * sizeof(double));
    memset(sim.qv, 0, sim.nr * sizeof(double));
    memset(sim.cd, 0, sim.nr * sizeof(double));
    memset(sim.ql, 0, sim.nr * sizeof(double));

    if (cfg.mode == 6) {
        init_velocity_tgv(&sim);
        cfg.use_force = 0; cfg.Np = 0;
        diag_t d; compute_turb_diag(&sim, &cfg, &d);
        cfg.eps0 = d.eps; cfg.eta0 = d.eta; cfg.tau_eta0 = d.tau_eta; cfg.u_eta0 = d.u_eta;
    } else if (strlen(cfg.ic_path) > 0) {
        load_checkpoint(&sim, &cfg, cfg.ic_path);
        /* Recompute current reference scales from loaded uh */
        diag_t d; compute_turb_diag(&sim, &cfg, &d);
        cfg.eps0 = d.eps; cfg.eta0 = d.eta; cfg.tau_eta0 = d.tau_eta; cfg.u_eta0 = d.u_eta;
        printf("IC scales: E=%.5f eps=%.5e Re_lam=%.2f eta=%.5f tau_eta=%.5f u_eta=%.5f kmax*eta=%.3f\n",
               d.E, d.eps, d.Re_lam, d.eta, d.tau_eta, d.u_eta, d.kmax_eta);
    } else {
        init_velocity_hit(&sim, &cfg);
        diag_t d; compute_turb_diag(&sim, &cfg, &d);
        cfg.eps0 = d.eps; cfg.eta0 = d.eta; cfg.tau_eta0 = d.tau_eta; cfg.u_eta0 = d.u_eta;
        if (sim.Np > 0) {
            rng_t rng; rng_seed(&rng, cfg.seed + 12345);
            compute_u_and_w(&sim, 0);
            for (int p = 0; p < sim.Np; p++) {
                sim.xp[p] = TWO_PI * rng_u(&rng);
                sim.yp[p] = TWO_PI * rng_u(&rng);
                sim.zp[p] = TWO_PI * rng_u(&rng);
                sim.vx[p] = interp_scalar(sim.u[0], sim.N, sim.xp[p], sim.yp[p], sim.zp[p], cfg.interp_cubic);
                sim.vy[p] = interp_scalar(sim.u[1], sim.N, sim.xp[p], sim.yp[p], sim.zp[p], cfg.interp_cubic);
                sim.vz[p] = interp_scalar(sim.u[2], sim.N, sim.xp[p], sim.yp[p], sim.zp[p], cfg.interp_cubic);
                sim.r_hat[p] = 1.0;
            }
            sim.hist_dt = cfg.tau_eta0 / 6.0;
        }
    }

    /* Set uniform initial supersaturation field for phase-change modes */
    if (cfg.mode <= 2 || cfg.mode == 4) {
        double q0 = cfg.init_s0 / cfg.chi_q;
        sim.qvh[0][0] = q0;
        for (size_t id = 0; id < sim.nr; id++) sim.qv[id] = q0;
    }

    double dt = (cfg.dt > 0.0) ? cfg.dt : (cfg.dt_tau * cfg.tau_eta0);
    int nsteps = (cfg.t_end_tau > 0.0) ? (int)llround(cfg.t_end_tau * cfg.tau_eta0 / dt) : cfg.nsteps;
    if (cfg.mode == 5 && sim.hist_dt <= 0.0) sim.hist_dt = cfg.tau_eta0 / 6.0;
    double tau_p0 = cfg.St0 * cfg.tau_eta0;
    double v_g0 = cfg.Sv * cfg.u_eta0;
    double kappa = cfg.nu / cfg.Pr;
    double Dv = cfg.nu / cfg.Sc;

    /* Precompute integrating factor tables per |k|^2 */
    int max_k2 = 3 * (cfg.N/2) * (cfg.N/2) + 1;
    double *eu = (double*)malloc(max_k2 * sizeof(double));
    double *eth = (double*)malloc(max_k2 * sizeof(double));
    double *eqv = (double*)malloc(max_k2 * sizeof(double));
    for (int k2 = 0; k2 < max_k2; k2++) {
        eu[k2] = exp(-cfg.nu * k2 * dt);
        eth[k2] = exp(-kappa * k2 * dt);
        eqv[k2] = exp(-Dv * k2 * dt);
    }

    char ts_path[300], spec_path[300], coll_path[300], ev_path[300];
    snprintf(ts_path, sizeof(ts_path), "%s_ts.csv", cfg.out_prefix);
    snprintf(spec_path, sizeof(spec_path), "%s_spec.txt", cfg.out_prefix);
    snprintf(coll_path, sizeof(coll_path), "%s_coll.txt", cfg.out_prefix);
    snprintf(ev_path, sizeof(ev_path), "%s_events.txt", cfg.out_prefix);
    remove(spec_path);

    FILE *ts_fp = fopen(ts_path, "w");
    fprintf(ts_fp, "step,t,t_tau,E,eps,Re_lam,eta,tau_eta,u_eta,kmax_eta,th_mean,th_rms,qv_mean,qv_rms,s_mean,s_rms,ql_mean,ql_rms,cd_mean,cd_rms,Pi_B,r_mean,r_rms,St_mean,f_vol_pos,f_vol_spos,f_vol_sneg,n_pos_ratio,n_spos_ratio,n_sneg_ratio,Q_part_mean,th_pos,th_neg,th_Q_corr,stretching,baro_prod,ens_diss,fd_err\n");

    coll_stats_t stats; stats_zero(&stats);
    if (cfg.save_coll) {
        stats.ev_fp = fopen(ev_path, "w");
        stats.ev_max = 120000;
        fprintf(stats.ev_fp, "# t_tau dv_n dv_0 cos_th Q Q0 R2 S2 Qvort t_strain r_coll\n");
    }

    double t = 0.0, next_hist_t = (sim.Np > 0 && sim.hist_dt > 0) ? sim.hist_dt : 1e30;
    double wtime0 = omp_get_wtime();
    int N = sim.N, Nz2 = sim.Nz2;

    printf("START mode=%d N=%d Np=%d dt=%.6e (dt/tau=%.4f) nsteps=%d tau_p0=%.5e St0=%.3f a_frac=%.3f Ri0=%.4f Da0=%.4f Gamma_r=%.4f Sv=%.3f moist=%d force=%d\n",
           cfg.mode, cfg.N, sim.Np, dt, dt/cfg.tau_eta0, nsteps, tau_p0, cfg.St0, cfg.a_frac,
           cfg.Ri_eta0, cfg.Da0, cfg.Gamma_r, cfg.Sv, cfg.moist_buoy, cfg.use_force);

    for (int step = 0; step <= nsteps; step++) {
        /* Diagnostics */
        if (step % cfg.diag_every == 0 || step == nsteps) {
            diag_t d; compute_turb_diag(&sim, &cfg, &d);
            double tau_use = (d.tau_eta > 0) ? d.tau_eta : cfg.tau_eta0;
            double fvp=0,fvsp=0,fvsn=0,npr=0,nspr=0,nsnr=0,qpm=0,thp=0,thn=0,thqc=0,str=0,bpr=0,ediss=0,qem=0,fderr=-1;
            if (cfg.mode != 6) {
                compute_u_and_w(&sim, 0);
                if (cfg.mode <= 2 || cfg.mode == 4) {
                    if (cfg.mode != 2) do_c2r(&sim.fft, sim.thh, sim.th);
                    else memset(sim.th, 0, sim.nr * sizeof(double));
                    do_c2r(&sim.fft, sim.qvh, sim.qv);
                }
                eulerian_particle_Q_diag(&sim, &cfg, tau_use, &fvp, &fvsp, &fvsn,
                                         &npr, &nspr, &nsnr, &qpm, &thp, &thn, &thqc,
                                         &bpr, &str, &ediss, &qem, &fderr);
            }
            double rm=1.0, r2m=1.0;
            if (sim.Np > 0) {
                rm=0.0; r2m=0.0;
                for (int p=0;p<sim.Np;p++){rm+=sim.r_hat[p]; r2m+=sim.r_hat[p]*sim.r_hat[p];}
                rm /= sim.Np; r2m /= sim.Np;
            }
            double St_cur = cfg.St0 * ((cfg.mode == 4) ? 1.0 : r2m) * cfg.tau_eta0 / tau_use;
            fprintf(ts_fp, "%d,%.6e,%.4f,%.6e,%.6e,%.4f,%.6e,%.6e,%.6e,%.4f,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6f,%.6f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.6e,%.6e,%.5f,%.6e,%.6e,%.6e,%.5f\n",
                    step, t, t/cfg.tau_eta0, d.E, d.eps, d.Re_lam, d.eta, d.tau_eta, d.u_eta, d.kmax_eta,
                    d.th_mean, d.th_rms, d.qv_mean, d.qv_rms, d.s_mean, d.s_rms, d.ql_mean, d.ql_rms, d.cd_mean, d.cd_rms, d.Pi_B,
                    rm, sqrt(fmax(0.0, r2m - rm*rm)), St_cur,
                    fvp, fvsp, fvsn, npr, nspr, nsnr, qpm, thp, thn, thqc, str, bpr, ediss, fderr);
            fflush(ts_fp);
            if (step % (cfg.diag_every * 5) == 0 || step == nsteps) {
                printf("  step %5d t/tau=%5.2f E=%.4e eps=%.4e Re_l=%.1f kmax*eta=%.2f th_rms=%.3e s_m=%.3f r_m=%.4f Ncoll=%.0f (wall=%.1fs)\n",
                       step, t/cfg.tau_eta0, d.E, d.eps, d.Re_lam, d.kmax_eta, d.th_rms, d.s_mean, rm, stats.n_tot, omp_get_wtime()-wtime0);
                fflush(stdout);
            }
            if (fderr >= 0.0) {
                printf("  FD4_vs_SPEC vorticity rel L2 error = %.6f\n", fderr);
                cfg.check_fd_vs_spec = 0;
            }
        }
        if (cfg.spec_every > 0 && (step % cfg.spec_every == 0 || step == nsteps)) {
            diag_t d; compute_turb_diag(&sim, &cfg, &d);
            write_spectrum(&sim, spec_path, step, t, d.tau_eta);
        }
        if (step == nsteps) break;

        /* Current instantaneous Kolmogorov scales for collision normalization */
        diag_t dnow; compute_turb_diag(&sim, &cfg, &dnow);
        if (!isfinite(dnow.E) || !isfinite(dnow.eps) || dnow.E > 50.0 || dnow.eps > 50.0) {
            fprintf(stderr, "ABORT: blowup detected at step %d (t/tau=%.3f, E=%.4e, eps=%.4e)\n",
                    step, t/cfg.tau_eta0, dnow.E, dnow.eps);
            fclose(ts_fp); if (stats.ev_fp) fclose(stats.ev_fp);
            exit(2);
        }
        double tau_cur = (dnow.tau_eta > 0.0) ? dnow.tau_eta : cfg.tau_eta0;
        double u_cur = (dnow.u_eta > 0.0) ? dnow.u_eta : cfg.u_eta0;

        /* Save state at t_n */
        for (int c = 0; c < 3; c++) memcpy(sim.uh0[c], sim.uh[c], sim.nc * sizeof(fftw_complex));
        memcpy(sim.thh0, sim.thh, sim.nc * sizeof(fftw_complex));
        memcpy(sim.qvh0, sim.qvh, sim.nc * sizeof(fftw_complex));
        if (sim.Np > 0) {
            memcpy(sim.xp0, sim.xp, sim.Np * sizeof(double));
            memcpy(sim.yp0, sim.yp, sim.Np * sizeof(double));
            memcpy(sim.zp0, sim.zp, sim.Np * sizeof(double));
            memcpy(sim.vx0, sim.vx, sim.Np * sizeof(double));
            memcpy(sim.vy0, sim.vy, sim.Np * sizeof(double));
            memcpy(sim.vz0, sim.vz, sim.Np * sizeof(double));
            memcpy(sim.r_hat0, sim.r_hat, sim.Np * sizeof(double));
        }

        if (cfg.use_ab2) {
            /* Single RHS evaluation per step: exact Integrating-Factor AB2 (EF at step 0) */
            compute_rhs(&sim, &cfg, sim.uh0, sim.thh0, sim.qvh0,
                        sim.xp0, sim.yp0, sim.zp0, sim.r_hat0, sim.Np,
                        sim.rhs_u, sim.rhs_th, sim.rhs_qv);
            if (sim.Np > 0) {
                if (cfg.mode <= 2 || cfg.mode == 4) {
                    double chi_q = cfg.chi_q, chi_T = (cfg.mode == 2) ? 0.0 : cfg.chi_T;
                    #pragma omp parallel for schedule(static)
                    for (size_t id = 0; id < sim.nr; id++) sim.buf1[id] = chi_q * sim.qv[id] - chi_T * sim.th[id];
                }
                advance_particles_euler_exp(sim.u[0], sim.u[1], sim.u[2], sim.buf1,
                                            N, cfg.interp_cubic, cfg.mode, sim.Np,
                                            sim.xp0, sim.yp0, sim.zp0, sim.vx0, sim.vy0, sim.vz0, sim.r_hat0,
                                            sim.xp, sim.yp, sim.zp, sim.vx, sim.vy, sim.vz, sim.r_hat,
                                            sim.dxp, sim.dyp, sim.dzp,
                                            dt, tau_p0, cfg.Gamma_r, cfg.tau_eta0, v_g0, cfg.r_min, 1);
                detect_collisions(&sim, &cfg, &stats, t + dt, dt, tau_cur, u_cur);
            }
            if (step == 0) {
                #pragma omp parallel for schedule(static)
                for (int i = 0; i < N; i++) {
                    int kx = kidx(i, N);
                    for (int j = 0; j < N; j++) {
                        int ky = kidx(j, N);
                        for (int k = 0; k < Nz2; k++) {
                            int k2 = kx*kx + ky*ky + k*k;
                            double e0 = eu[k2], et = eth[k2], eq = eqv[k2];
                            size_t id = idx_c(i, j, k, N, Nz2);
                            for (int c = 0; c < 3; c++) {
                                sim.uh[c][id][0] = e0 * (sim.uh0[c][id][0] + dt * sim.rhs_u[c][id][0]);
                                sim.uh[c][id][1] = e0 * (sim.uh0[c][id][1] + dt * sim.rhs_u[c][id][1]);
                            }
                            sim.thh[id][0] = et * (sim.thh0[id][0] + dt * sim.rhs_th[id][0]);
                            sim.thh[id][1] = et * (sim.thh0[id][1] + dt * sim.rhs_th[id][1]);
                            sim.qvh[id][0] = eq * (sim.qvh0[id][0] + dt * sim.rhs_qv[id][0]);
                            sim.qvh[id][1] = eq * (sim.qvh0[id][1] + dt * sim.rhs_qv[id][1]);
                        }
                    }
                }
            } else {
                #pragma omp parallel for schedule(static)
                for (int i = 0; i < N; i++) {
                    int kx = kidx(i, N);
                    for (int j = 0; j < N; j++) {
                        int ky = kidx(j, N);
                        for (int k = 0; k < Nz2; k++) {
                            int k2 = kx*kx + ky*ky + k*k;
                            double e0 = eu[k2], e02 = e0*e0;
                            double et = eth[k2], et2 = et*et;
                            double eq = eqv[k2], eq2 = eq*eq;
                            size_t id = idx_c(i, j, k, N, Nz2);
                            for (int c = 0; c < 3; c++) {
                                sim.uh[c][id][0] = e0*sim.uh0[c][id][0] + dt*(1.5*e0*sim.rhs_u[c][id][0] - 0.5*e02*sim.rhs_u_prev[c][id][0]);
                                sim.uh[c][id][1] = e0*sim.uh0[c][id][1] + dt*(1.5*e0*sim.rhs_u[c][id][1] - 0.5*e02*sim.rhs_u_prev[c][id][1]);
                            }
                            sim.thh[id][0] = et*sim.thh0[id][0] + dt*(1.5*et*sim.rhs_th[id][0] - 0.5*et2*sim.rhs_th_prev[id][0]);
                            sim.thh[id][1] = et*sim.thh0[id][1] + dt*(1.5*et*sim.rhs_th[id][1] - 0.5*et2*sim.rhs_th_prev[id][1]);
                            sim.qvh[id][0] = eq*sim.qvh0[id][0] + dt*(1.5*eq*sim.rhs_qv[id][0] - 0.5*eq2*sim.rhs_qv_prev[id][0]);
                            sim.qvh[id][1] = eq*sim.qvh0[id][1] + dt*(1.5*eq*sim.rhs_qv[id][1] - 0.5*eq2*sim.rhs_qv_prev[id][1]);
                        }
                    }
                }
            }
            for (int c = 0; c < 3; c++) memcpy(sim.rhs_u_prev[c], sim.rhs_u[c], sim.nc * sizeof(fftw_complex));
            memcpy(sim.rhs_th_prev, sim.rhs_th, sim.nc * sizeof(fftw_complex));
            memcpy(sim.rhs_qv_prev, sim.rhs_qv, sim.nc * sizeof(fftw_complex));
            dealias_project(&sim, sim.uh, 1);
            t += dt;
            if (sim.Np > 0 && t >= next_hist_t) {
                record_Q_history(&sim, tau_cur);
                next_hist_t += sim.hist_dt;
            }
            continue;
        }

        /* Stage 1: RHS(y0) */
        compute_rhs(&sim, &cfg, sim.uh0, sim.thh0, sim.qvh0,
                    sim.xp0, sim.yp0, sim.zp0, sim.r_hat0, sim.Np,
                    sim.rhs_u, sim.rhs_th, sim.rhs_qv);
        /* Build s field in buf1 for particle growth (already in s.u, s.th, s.qv!) */
        if (sim.Np > 0) {
            if (cfg.mode <= 2 || cfg.mode == 4) {
                double chi_q = cfg.chi_q, chi_T = (cfg.mode == 2) ? 0.0 : cfg.chi_T;
                #pragma omp parallel for schedule(static)
                for (size_t id = 0; id < sim.nr; id++) sim.buf1[id] = chi_q * sim.qv[id] - chi_T * sim.th[id];
            }
            advance_particles_euler_exp(sim.u[0], sim.u[1], sim.u[2], sim.buf1,
                                        N, cfg.interp_cubic, cfg.mode, sim.Np,
                                        sim.xp0, sim.yp0, sim.zp0, sim.vx0, sim.vy0, sim.vz0, sim.r_hat0,
                                        sim.xp, sim.yp, sim.zp, sim.vx, sim.vy, sim.vz, sim.r_hat,
                                        sim.dxp, sim.dyp, sim.dzp,
                                        dt, tau_p0, cfg.Gamma_r, cfg.tau_eta0, v_g0, cfg.r_min, 0);
        }
        /* Predictor fields y* = E(dt) * (y0 + dt * RHS0) */
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < N; i++) {
            int kx = kidx(i, N);
            for (int j = 0; j < N; j++) {
                int ky = kidx(j, N);
                for (int k = 0; k < Nz2; k++) {
                    int k2 = kx*kx + ky*ky + k*k;
                    double e0 = eu[k2], et = eth[k2], eq = eqv[k2];
                    size_t id = idx_c(i, j, k, N, Nz2);
                    for (int c = 0; c < 3; c++) {
                        sim.uh[c][id][0] = e0 * (sim.uh0[c][id][0] + dt * sim.rhs_u[c][id][0]);
                        sim.uh[c][id][1] = e0 * (sim.uh0[c][id][1] + dt * sim.rhs_u[c][id][1]);
                    }
                    sim.thh[id][0] = et * (sim.thh0[id][0] + dt * sim.rhs_th[id][0]);
                    sim.thh[id][1] = et * (sim.thh0[id][1] + dt * sim.rhs_th[id][1]);
                    sim.qvh[id][0] = eq * (sim.qvh0[id][0] + dt * sim.rhs_qv[id][0]);
                    sim.qvh[id][1] = eq * (sim.qvh0[id][1] + dt * sim.rhs_qv[id][1]);
                }
            }
        }

        /* Save Stage 1 RHS into tmp? Need rhs1 too -> swap via adding 0.5*E(dt)*y0 + 0.5*E(dt)*dt*rhs0 into y0! */
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < N; i++) {
            int kx = kidx(i, N);
            for (int j = 0; j < N; j++) {
                int ky = kidx(j, N);
                for (int k = 0; k < Nz2; k++) {
                    int k2 = kx*kx + ky*ky + k*k;
                    double e0 = eu[k2], et = eth[k2], eq = eqv[k2];
                    size_t id = idx_c(i, j, k, N, Nz2);
                    for (int c = 0; c < 3; c++) {
                        sim.uh0[c][id][0] = e0 * (sim.uh0[c][id][0] + 0.5 * dt * sim.rhs_u[c][id][0]);
                        sim.uh0[c][id][1] = e0 * (sim.uh0[c][id][1] + 0.5 * dt * sim.rhs_u[c][id][1]);
                    }
                    sim.thh0[id][0] = et * (sim.thh0[id][0] + 0.5 * dt * sim.rhs_th[id][0]);
                    sim.thh0[id][1] = et * (sim.thh0[id][1] + 0.5 * dt * sim.rhs_th[id][1]);
                    sim.qvh0[id][0] = eq * (sim.qvh0[id][0] + 0.5 * dt * sim.rhs_qv[id][0]);
                    sim.qvh0[id][1] = eq * (sim.qvh0[id][1] + 0.5 * dt * sim.rhs_qv[id][1]);
                }
            }
        }

        /* Stage 2: RHS(y*) (note: overwrites sim.u, sim.th, sim.qv, sim.rhs_*) */
        compute_rhs(&sim, &cfg, sim.uh, sim.thh, sim.qvh,
                    sim.xp, sim.yp, sim.zp, sim.r_hat, sim.Np,
                    sim.rhs_u, sim.rhs_th, sim.rhs_qv);
        /* Corrector: y1 = y0_half + 0.5 * dt * rhs1 */
        #pragma omp parallel for schedule(static)
        for (size_t id = 0; id < sim.nc; id++) {
            for (int c = 0; c < 3; c++) {
                sim.uh[c][id][0] = sim.uh0[c][id][0] + 0.5 * dt * sim.rhs_u[c][id][0];
                sim.uh[c][id][1] = sim.uh0[c][id][1] + 0.5 * dt * sim.rhs_u[c][id][1];
            }
            sim.thh[id][0] = sim.thh0[id][0] + 0.5 * dt * sim.rhs_th[id][0];
            sim.thh[id][1] = sim.thh0[id][1] + 0.5 * dt * sim.rhs_th[id][1];
            sim.qvh[id][0] = sim.qvh0[id][0] + 0.5 * dt * sim.rhs_qv[id][0];
            sim.qvh[id][1] = sim.qvh0[id][1] + 0.5 * dt * sim.rhs_qv[id][1];
        }
        dealias_project(&sim, sim.uh, 1);

        /* Particle Heun step using predicted fluid fields (and initial velocities/positions averaged? Use midpoint u at x* for Heun!) */
        if (sim.Np > 0) {
            if (cfg.mode <= 2 || cfg.mode == 4) {
                double chi_q = cfg.chi_q, chi_T = (cfg.mode == 2) ? 0.0 : cfg.chi_T;
                #pragma omp parallel for schedule(static)
                for (size_t id = 0; id < sim.nr; id++) sim.buf1[id] = chi_q * sim.qv[id] - chi_T * sim.th[id];
            }
            /* Compute midpoint fluid velocity at x0 (using already-updated u^n? Compute u* in sim.u; blend r/v via 0.5*(euler+corr)!) */
            /* Copy predictor r_hat, vx, vy, vz? Simpler & exact 2nd-order: run predictor-corrector using exact average of predictor and corrector increments! */
            double *px = sim.buf2, *py = sim.buf3; /* temporary? No, just overwrite xp with 0.5*(x0 + x_pred + corr) directly inside loop! */
            (void)px; (void)py;
            double gr_dt = (cfg.mode == 3 || cfg.mode == 4 || cfg.mode == 5 || cfg.mode == 6) ? 0.0 : (cfg.Gamma_r * dt / cfg.tau_eta0);
            #pragma omp parallel for schedule(static)
            for (int p = 0; p < sim.Np; p++) {
                double ux1 = interp_scalar(sim.u[0], N, sim.xp[p], sim.yp[p], sim.zp[p], cfg.interp_cubic);
                double uy1 = interp_scalar(sim.u[1], N, sim.xp[p], sim.yp[p], sim.zp[p], cfg.interp_cubic);
                double uz1 = interp_scalar(sim.u[2], N, sim.xp[p], sim.yp[p], sim.zp[p], cfg.interp_cubic);
                double rh1 = sim.r_hat0[p];
                if (gr_dt != 0.0) {
                    double sp1 = interp_scalar(sim.buf1, N, sim.xp[p], sim.yp[p], sim.zp[p], cfg.interp_cubic);
                    double r2_p = sim.r_hat[p] * sim.r_hat[p];
                    double r2_0 = sim.r_hat0[p] * sim.r_hat0[p];
                    double r2_c = r2_0 + gr_dt * sp1;
                    if (r2_c < cfg.r_min * cfg.r_min) r2_c = cfg.r_min * cfg.r_min;
                    rh1 = sqrt(0.5 * (r2_p + r2_c));
                }
                double rh_eff = (cfg.mode == 4) ? 1.0 : 0.5*(sim.r_hat0[p] + rh1);
                double tau_p = tau_p0 * rh_eff * rh_eff;
                double vg = v_g0 * rh_eff * rh_eff;
                double vxn, vyn, vzn, dxi, dyi, dzi;
                if (tau_p < 1e-12) {
                    vxn = ux1; vyn = uy1; vzn = uz1 - vg;
                    dxi = ux1 * dt; dyi = uy1 * dt; dzi = (uz1 - vg) * dt;
                } else {
                    double e = exp(-dt / tau_p);
                    double om = 1.0 - e;
                    double uz_eq = uz1 - vg;
                    vxn = e * sim.vx0[p] + om * ux1;
                    vyn = e * sim.vy0[p] + om * uy1;
                    vzn = e * sim.vz0[p] + om * uz_eq;
                    dxi = tau_p * om * (sim.vx0[p] - ux1) + ux1 * dt;
                    dyi = tau_p * om * (sim.vy0[p] - uy1) + uy1 * dt;
                    dzi = tau_p * om * (sim.vz0[p] - uz_eq) + uz_eq * dt;
                }
                /* Predictor displacement was (xp - x0) wrapped; average predictor v & corrector v for trapezoidal displacement */
                double dvx_m = 0.5 * (sim.vx0[p] + 0.5*(sim.vx[p] + vxn)) * dt;
                double dvy_m = 0.5 * (sim.vy0[p] + 0.5*(sim.vy[p] + vyn)) * dt;
                double dvz_m = 0.5 * (sim.vz0[p] + 0.5*(sim.vz[p] + vzn)) * dt;
                if (tau_p < 1e-12) {
                    double d0x = min_img(sim.xp[p] - sim.xp0[p]);
                    double d0y = min_img(sim.yp[p] - sim.yp0[p]);
                    double d0z = min_img(sim.zp[p] - sim.zp0[p]);
                    dxi = 0.5 * (d0x + dxi); dyi = 0.5 * (d0y + dyi); dzi = 0.5 * (d0z + dzi);
                } else {
                    dxi = dvx_m; dyi = dvy_m; dzi = dvz_m;
                }
                sim.vx[p] = 0.5 * (sim.vx[p] + vxn);
                sim.vy[p] = 0.5 * (sim.vy[p] + vyn);
                sim.vz[p] = 0.5 * (sim.vz[p] + vzn);
                sim.xp[p] = wrap_L(sim.xp0[p] + dxi);
                sim.yp[p] = wrap_L(sim.yp0[p] + dyi);
                sim.zp[p] = wrap_L(sim.zp0[p] + dzi);
                sim.dxp[p] = dxi; sim.dyp[p] = dyi; sim.dzp[p] = dzi;
                sim.r_hat[p] = rh1;
            }
            /* Collision detection using sim.u (Stage-2 predictor field, accurate to O(dt)) */
            detect_collisions(&sim, &cfg, &stats, t + dt, dt, tau_cur, u_cur);
        }

        t += dt;
        /* Record Q history every tau_eta0 / 6 */
        if (sim.Np > 0 && t >= next_hist_t) {
            record_Q_history(&sim, tau_cur);
            next_hist_t += sim.hist_dt;
        }
    }

    if (strlen(cfg.save_ic_path) > 0) save_checkpoint(&sim, &cfg, cfg.save_ic_path, t);
    if (sim.Np > 0 && !cfg.skip_collisions) write_coll_summary(coll_path, &stats, &cfg);
    if (stats.ev_fp) fclose(stats.ev_fp);
    fclose(ts_fp);

    /* If TGV mode, print exact analytical energy comparison! */
    if (cfg.mode == 6) {
        diag_t d; compute_turb_diag(&sim, &cfg, &d);
        printf("TGV t=%.4f: E=%.10f eps=%.10f (wall=%.2fs)\n", t, d.E, d.eps, omp_get_wtime()-wtime0);
    }
    printf("DONE %s total_wall=%.2fs Ncoll=%.0f\n", cfg.out_prefix, omp_get_wtime()-wtime0, stats.n_tot);

    free(eu); free(eth); free(eqv);
    sim_free(&sim);
    return 0;
}
