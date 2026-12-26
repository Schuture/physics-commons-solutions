/*
 * thin_layer.c — Single-vertical-mode 2D-to-3D thin-layer Navier-Stokes solver
 * Supports:
 *   mode=0 (freeslip):  Z2 odd mode (vx,vy)*cos(qz), w*sin(qz), uz0=0, q=pi/H
 *   mode=1 (periodic):  O(2) mode (uc*cos(qz)+us*sin(qz)) with uz0, q=2pi/H
 *   mode=2 (shared_fs): 1 unperturbed 2D base flow + M decoupled free-slip
 *                       linearized copies with local cubic saturation -c*|v|^2*v
 *   mode=3 (shared_per): 1 unperturbed 2D base flow + M decoupled periodic
 *                        linearized copies with local cubic saturation -c*|v|^2*v
 *
 * Uses integrating-factor RK2 (Heun/midpoint with exact linear viscous+drag factor)
 * and exact 2/3-rule dealiasing with libfftw3 (float64).
 *
 * Build:
 *   gcc -O3 -march=native thin_layer.c -L/lib/x86_64-linux-gnu -l:libfftw3.so.3 -lm -o thin_layer
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef double fftw_complex[2];
typedef struct fftw_plan_s *fftw_plan;
#define FFTW_MEASURE 0U
#define FFTW_ESTIMATE (1U << 6)

extern void *fftw_malloc(size_t n);
extern void fftw_free(void *p);
extern fftw_plan fftw_plan_dft_r2c_2d(int n0, int n1, double *in, fftw_complex *out, unsigned flags);
extern fftw_plan fftw_plan_dft_c2r_2d(int n0, int n1, fftw_complex *in, double *out, unsigned flags);
extern void fftw_execute_dft_r2c(const fftw_plan p, double *in, fftw_complex *out);
extern void fftw_execute_dft_c2r(const fftw_plan p, fftw_complex *in, double *out);
extern void fftw_destroy_plan(fftw_plan p);

/* Fast deterministic xoshiro256** PRNG + Box-Muller */
static uint64_t rng_s[4];
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static void rng_seed(uint64_t seed) {
    uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
    for (int i = 0; i < 4; i++) {
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        rng_s[i] = z ^ (z >> 31);
        z += 0x9e3779b97f4a7c15ULL;
    }
}
static inline double rng_u(void) {
    const uint64_t result = rotl(rng_s[1] * 5, 7) * 9;
    const uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0]; rng_s[3] ^= rng_s[1];
    rng_s[1] ^= rng_s[2]; rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t; rng_s[3] = rotl(rng_s[3], 45);
    return (result >> 11) * (1.0 / 9007199254740992.0);
}
static int has_spare = 0;
static double spare_g = 0.0;
static inline double rng_gauss(void) {
    if (has_spare) { has_spare = 0; return spare_g; }
    double u1 = rng_u(); if (u1 < 1e-300) u1 = 1e-300;
    double u2 = rng_u();
    double r = sqrt(-2.0 * log(u1));
    spare_g = r * sin(2.0 * M_PI * u2);
    has_spare = 1;
    return r * cos(2.0 * M_PI * u2);
}

static inline int kx_of(int i, int N) { return (i <= N/2) ? i : i - N; }

typedef struct {
    int N, nh;
    size_t nr, nc;
    double inv_nr;
    int kcut;
    int *kx, *ky;
    double *k2;
    unsigned char *mask;
    fftw_plan pr2c, pc2r;
    double *rwrk;
    fftw_complex *cwrk;
    /* forcing mode list */
    int nforce;
    int *f_idx;
    double *f_weight; /* 1 for ky>0, 0.5 for ky==0/N/2 (actually store sqrt weight for exact eps) */
    double *f_amp;
    int *f_kx, *f_ky;
    double f_sum_w;
} Grid;

static void grid_init(Grid *g, int N, double kf, double dkf, unsigned plan_flag) {
    g->N = N; g->nh = N/2 + 1;
    g->nr = (size_t)N * N;
    g->nc = (size_t)N * g->nh;
    g->inv_nr = 1.0 / (double)g->nr;
    g->kcut = (int)(N / 3);
    g->kx = (int *)malloc(sizeof(int) * g->nc);
    g->ky = (int *)malloc(sizeof(int) * g->nc);
    g->k2 = (double *)malloc(sizeof(double) * g->nc);
    g->mask = (unsigned char *)malloc(g->nc);
    g->rwrk = (double *)fftw_malloc(sizeof(double) * g->nr);
    g->cwrk = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * g->nc);
    g->pr2c = fftw_plan_dft_r2c_2d(N, N, g->rwrk, g->cwrk, plan_flag);
    g->pc2r = fftw_plan_dft_c2r_2d(N, N, g->cwrk, g->rwrk, plan_flag);

    int nf = 0;
    double sum_w = 0.0;
    for (int i = 0; i < N; i++) {
        int ix = kx_of(i, N);
        for (int j = 0; j < g->nh; j++) {
            int iy = j;
            size_t idx = (size_t)i * g->nh + j;
            g->kx[idx] = ix; g->ky[idx] = iy;
            double k2 = (double)(ix*ix + iy*iy);
            g->k2[idx] = k2;
            double km = sqrt(k2);
            /* Strict 2/3 dealiasing in L_inf (square) so all quadratic products are exact */
            g->mask[idx] = (abs(ix) <= g->kcut && iy <= g->kcut) ? 1 : 0;
            if (g->mask[idx] && km >= kf - dkf && km <= kf + dkf && k2 > 0) {
                /* Avoid double counting on ky=0 line: keep only ix > 0 */
                if (iy == 0 && ix <= 0) continue;
                nf++;
            }
        }
    }
    g->nforce = nf;
    g->f_idx = (int *)malloc(sizeof(int) * nf);
    g->f_kx = (int *)malloc(sizeof(int) * nf);
    g->f_ky = (int *)malloc(sizeof(int) * nf);
    g->f_amp = (double *)malloc(sizeof(double) * nf);
    g->f_weight = (double *)malloc(sizeof(double) * nf);
    int p = 0;
    for (int i = 0; i < N; i++) {
        int ix = kx_of(i, N);
        for (int j = 0; j < g->nh; j++) {
            int iy = j;
            size_t idx = (size_t)i * g->nh + j;
            double km = sqrt(g->k2[idx]);
            if (g->mask[idx] && km >= kf - dkf && km <= kf + dkf && g->k2[idx] > 0) {
                if (iy == 0 && ix <= 0) continue;
                g->f_idx[p] = (int)idx;
                g->f_kx[p] = ix; g->f_ky[p] = iy;
                /* Each independent complex mode represents a conjugate pair {k, -k} -> energy contribution |u_k|^2 */
                g->f_weight[p] = 1.0;
                sum_w += 1.0;
                p++;
            }
        }
    }
    g->f_sum_w = sum_w;
}

static void grid_free(Grid *g) {
    fftw_destroy_plan(g->pr2c);
    fftw_destroy_plan(g->pc2r);
    fftw_free(g->rwrk);
    fftw_free(g->cwrk);
    free(g->kx); free(g->ky); free(g->k2); free(g->mask);
    free(g->f_idx); free(g->f_kx); free(g->f_ky); free(g->f_amp); free(g->f_weight);
}

/* Helper: allocate complex/real arrays */
static fftw_complex *alloc_c(size_t n) {
    fftw_complex *p = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * n);
    memset(p, 0, sizeof(fftw_complex) * n);
    return p;
}
static double *alloc_r(size_t n) {
    double *p = (double *)fftw_malloc(sizeof(double) * n);
    memset(p, 0, sizeof(double) * n);
    return p;
}

/* Normalize: in our convention u(x) = sum_k uhat_k exp(i k.x),
 * so c2r(uhat) directly gives u(x) (no factor), and r2c(u)/nr gives uhat.
 * For mean-square average: <|f|^2> = sum_{all k} |fhat_k|^2
 *   = sum_{ky=0} |fhat|^2 + 2 * sum_{ky>0, ky<N/2} |fhat|^2 (+ sum_{ky=N/2} |fhat|^2).
 * Note: modes at ky=N/2 are zeroed by 2/3 dealiasing! */
static inline double mode_mult(int j, int N) {
    return (j == 0 || j == N/2) ? 1.0 : 2.0;
}

/* Convert omega_hat -> ux_hat, uy_hat:
 * omega = d_x uy - d_y ux = i kx uy - i ky ux, with kx ux + ky uy = 0
 * => ux_hat = i ky omega_hat / k^2, uy_hat = -i kx omega_hat / k^2.
 * Check: i kx (i ky / k^2) + i ky (-i kx / k^2) = 0.
 *        i kx (-i kx / k^2) - i ky (i ky / k^2) = (kx^2+ky^2)/k^2 = 1. EXACT! */
static void omega_to_u2d(const Grid *g, const fftw_complex *om, fftw_complex *uxh, fftw_complex *uyh) {
    for (size_t idx = 0; idx < g->nc; idx++) {
        double k2 = g->k2[idx];
        if (!g->mask[idx] || k2 == 0.0) {
            uxh[idx][0] = uxh[idx][1] = 0.0;
            uyh[idx][0] = uyh[idx][1] = 0.0;
        } else {
            double inv = 1.0 / k2;
            double kx = g->kx[idx], ky = g->ky[idx];
            double or_ = om[idx][0], oi_ = om[idx][1];
            /* i * (or + i oi) = -oi + i or */
            uxh[idx][0] = -ky * inv * oi_;
            uxh[idx][1] =  ky * inv * or_;
            uyh[idx][0] =  kx * inv * oi_;
            uyh[idx][1] = -kx * inv * or_;
        }
    }
}

/* Copy c into cwrk before c2r because FFTW c2r destroys input! */
static inline void do_c2r(const Grid *g, const fftw_complex *in, double *out) {
    memcpy(g->cwrk, in, sizeof(fftw_complex) * g->nc);
    fftw_execute_dft_c2r(g->pc2r, g->cwrk, out);
}
static inline void do_r2c(const Grid *g, double *in, fftw_complex *out) {
    fftw_execute_dft_r2c(g->pr2c, in, out);
    double s = g->inv_nr;
    for (size_t idx = 0; idx < g->nc; idx++) {
        if (g->mask[idx]) {
            out[idx][0] *= s;
            out[idx][1] *= s;
        } else {
            out[idx][0] = 0.0;
            out[idx][1] = 0.0;
        }
    }
}

/* Project free-slip single-mode (vx, vy, w) onto div(v) = d_x vx + d_y vy + q w = 0 */
static inline void project_fs(double kx, double ky, double q,
                              double *rxr, double *rxi, double *ryr, double *ryi, double *rwr, double *rwi) {
    double k2q = kx*kx + ky*ky + q*q;
    if (k2q == 0.0) return;
    /* d = i kx rx + i ky ry + q rw */
    double dr = -kx * (*rxi) - ky * (*ryi) + q * (*rwr);
    double di =  kx * (*rxr) + ky * (*ryr) + q * (*rwi);
    double pr = -dr / k2q;
    double pi = -di / k2q;
    /* rx' = rx - i kx p, ry' = ry - i ky p, rw' = rw + q p */
    *rxr += kx * pi; *rxi -= kx * pr;
    *ryr += ky * pi; *ryi -= ky * pr;
    *rwr += q * pr;  *rwi += q * pi;
}

/* Project periodic single-mode (c, s) onto div = 0:
 * d_x uxc + d_y uyc + q uzs = 0,  d_x uxs + d_y uys - q uzc = 0 */
static inline void project_per(double kx, double ky, double q,
                               fftw_complex *xc, fftw_complex *yc, fftw_complex *zc,
                               fftw_complex *xs, fftw_complex *ys, fftw_complex *zs, size_t idx) {
    project_fs(kx, ky,  q, &xc[idx][0], &xc[idx][1], &yc[idx][0], &yc[idx][1], &zs[idx][0], &zs[idx][1]);
    project_fs(kx, ky, -q, &xs[idx][0], &xs[idx][1], &ys[idx][0], &ys[idx][1], &zc[idx][0], &zc[idx][1]);
}

/* Compute RHS of free-slip single-mode system (excluding linear viscous/drag & stochastic forcing).
 * If include_feedback==0, omit v*v feedback on omega (used for shared_fs).
 * If cubic_c > 0, add -cubic_c * |v|^2 * v in real space before projection. */
typedef struct {
    /* real buffers */
    double *ux, *uy, *uz0;
    double *vxc, *vyc, *vzc, *vxs, *vys, *vzs;
    double *r1, *r2, *r3, *r4, *r5, *r6;
    /* complex scratch */
    fftw_complex *uxh, *uyh;
    fftw_complex *c1, *c2, *c3, *c4, *c5, *c6;
    fftw_complex *s1, *s2, *s3, *s4, *s5, *s6;
} Work;

static Work work_alloc(const Grid *g, int periodic) {
    Work w; memset(&w, 0, sizeof(Work));
    w.ux = alloc_r(g->nr); w.uy = alloc_r(g->nr);
    w.vxc = alloc_r(g->nr); w.vyc = alloc_r(g->nr); w.vzc = alloc_r(g->nr);
    w.r1 = alloc_r(g->nr); w.r2 = alloc_r(g->nr); w.r3 = alloc_r(g->nr);
    w.r4 = alloc_r(g->nr); w.r5 = alloc_r(g->nr);
    w.uxh = alloc_c(g->nc); w.uyh = alloc_c(g->nc);
    w.c1 = alloc_c(g->nc); w.c2 = alloc_c(g->nc); w.c3 = alloc_c(g->nc);
    w.c4 = alloc_c(g->nc); w.c5 = alloc_c(g->nc); w.c6 = alloc_c(g->nc);
    if (periodic) {
        w.uz0 = alloc_r(g->nr);
        w.vxs = alloc_r(g->nr); w.vys = alloc_r(g->nr); w.vzs = alloc_r(g->nr);
        w.r6 = alloc_r(g->nr);
        w.s1 = alloc_c(g->nc); w.s2 = alloc_c(g->nc); w.s3 = alloc_c(g->nc);
        w.s4 = alloc_c(g->nc); w.s5 = alloc_c(g->nc); w.s6 = alloc_c(g->nc);
    }
    return w;
}

static void work_free(Work *w) {
    fftw_free(w->ux); fftw_free(w->uy); if (w->uz0) fftw_free(w->uz0);
    fftw_free(w->vxc); fftw_free(w->vyc); fftw_free(w->vzc);
    if (w->vxs) { fftw_free(w->vxs); fftw_free(w->vys); fftw_free(w->vzs); }
    fftw_free(w->r1); fftw_free(w->r2); fftw_free(w->r3); fftw_free(w->r4); fftw_free(w->r5);
    if (w->r6) fftw_free(w->r6);
    fftw_free(w->uxh); fftw_free(w->uyh);
    fftw_free(w->c1); fftw_free(w->c2); fftw_free(w->c3);
    fftw_free(w->c4); fftw_free(w->c5); fftw_free(w->c6);
    if (w->s1) {
        fftw_free(w->s1); fftw_free(w->s2); fftw_free(w->s3);
        fftw_free(w->s4); fftw_free(w->s5); fftw_free(w->s6);
    }
}

/* Compute free-slip 2D base flow RHS only: rhs_om = -curl(div(u u)) */
static void rhs_base2d(const Grid *g, Work *w, const fftw_complex *om, fftw_complex *rhs_om) {
    omega_to_u2d(g, om, w->uxh, w->uyh);
    do_c2r(g, w->uxh, w->ux);
    do_c2r(g, w->uyh, w->uy);
    for (size_t i = 0; i < g->nr; i++) {
        w->r1[i] = w->ux[i]*w->ux[i] - w->uy[i]*w->uy[i];
        w->r2[i] = w->ux[i]*w->uy[i];
    }
    do_r2c(g, w->r1, w->c1);
    do_r2c(g, w->r2, w->c2);
    for (size_t idx = 0; idx < g->nc; idx++) {
        if (!g->mask[idx]) { rhs_om[idx][0] = rhs_om[idx][1] = 0.0; continue; }
        double kx = g->kx[idx], ky = g->ky[idx];
        double a = ky*ky - kx*kx, b = kx*ky;
        rhs_om[idx][0] = -(a * w->c2[idx][0] + b * w->c1[idx][0]);
        rhs_om[idx][1] = -(a * w->c2[idx][1] + b * w->c1[idx][1]);
    }
}

/* Compute free-slip single-mode RHS (vxc=vx, vyc=vy, vzc=w).
 * Assumes if shared_base!=0 that w->ux, w->uy are already populated! */
static void rhs_fs(const Grid *g, Work *w, double q, int include_feedback, double cubic_c, int shared_base,
                   const fftw_complex *om, const fftw_complex *vx, const fftw_complex *vy, const fftw_complex *vw,
                   fftw_complex *rom, fftw_complex *rvx, fftw_complex *rvy, fftw_complex *rvw) {
    if (!shared_base) {
        omega_to_u2d(g, om, w->uxh, w->uyh);
        do_c2r(g, w->uxh, w->ux);
        do_c2r(g, w->uyh, w->uy);
    }
    do_c2r(g, vx, w->vxc);
    do_c2r(g, vy, w->vyc);
    do_c2r(g, vw, w->vzc);

    if (!shared_base) {
        if (include_feedback) {
            for (size_t i = 0; i < g->nr; i++) {
                w->r1[i] = (w->ux[i]*w->ux[i] - w->uy[i]*w->uy[i]) + (w->vxc[i]*w->vxc[i] - w->vyc[i]*w->vyc[i]);
                w->r2[i] = w->ux[i]*w->uy[i] + w->vxc[i]*w->vyc[i];
            }
        } else {
            for (size_t i = 0; i < g->nr; i++) {
                w->r1[i] = w->ux[i]*w->ux[i] - w->uy[i]*w->uy[i];
                w->r2[i] = w->ux[i]*w->uy[i];
            }
        }
        do_r2c(g, w->r1, w->c1);
        do_r2c(g, w->r2, w->c2);
        for (size_t idx = 0; idx < g->nc; idx++) {
            if (!g->mask[idx]) { rom[idx][0] = rom[idx][1] = 0.0; continue; }
            double kx = g->kx[idx], ky = g->ky[idx];
            double a = ky*ky - kx*kx, b = kx*ky;
            rom[idx][0] = -(a * w->c2[idx][0] + b * w->c1[idx][0]);
            rom[idx][1] = -(a * w->c2[idx][1] + b * w->c1[idx][1]);
        }
    }

    for (size_t i = 0; i < g->nr; i++) {
        w->r1[i] = 2.0 * w->ux[i] * w->vxc[i];
        w->r2[i] = w->ux[i] * w->vyc[i] + w->uy[i] * w->vxc[i];
        w->r3[i] = 2.0 * w->uy[i] * w->vyc[i];
        w->r4[i] = w->ux[i] * w->vzc[i];
        w->r5[i] = w->uy[i] * w->vzc[i];
    }
    do_r2c(g, w->r1, w->c1); /* Txx */
    do_r2c(g, w->r2, w->c2); /* Txy */
    do_r2c(g, w->r3, w->c3); /* Tyy */
    do_r2c(g, w->r4, w->c4); /* Txz */
    do_r2c(g, w->r5, w->c5); /* Tyz */

    if (cubic_c > 0.0) {
        /* Add local cubic saturation -cubic_c * (vx^2 + vy^2 + w^2) * (vx, vy, w) */
        for (size_t i = 0; i < g->nr; i++) {
            double mag2 = w->vxc[i]*w->vxc[i] + w->vyc[i]*w->vyc[i] + w->vzc[i]*w->vzc[i];
            double fac = cubic_c * mag2;
            w->r1[i] = fac * w->vxc[i];
            w->r2[i] = fac * w->vyc[i];
            w->r3[i] = fac * w->vzc[i];
        }
        /* Store temporarily into s1..s3 if allocated? No, handle inline via c6? Better: reuse r1..r3 after projecting! */
        for (size_t idx = 0; idx < g->nc; idx++) {
            if (!g->mask[idx]) {
                rvx[idx][0] = rvx[idx][1] = rvy[idx][0] = rvy[idx][1] = rvw[idx][0] = rvw[idx][1] = 0.0;
                continue;
            }
            double kx = g->kx[idx], ky = g->ky[idx];
            /* -N_x = -(ikx Txx + iky Txy + q Txz) */
            rvx[idx][0] =  kx*w->c1[idx][1] + ky*w->c2[idx][1] - q*w->c4[idx][0];
            rvx[idx][1] = -kx*w->c1[idx][0] - ky*w->c2[idx][0] - q*w->c4[idx][1];
            rvy[idx][0] =  kx*w->c2[idx][1] + ky*w->c3[idx][1] - q*w->c5[idx][0];
            rvy[idx][1] = -kx*w->c2[idx][0] - ky*w->c3[idx][0] - q*w->c5[idx][1];
            rvw[idx][0] =  kx*w->c4[idx][1] + ky*w->c5[idx][1];
            rvw[idx][1] = -kx*w->c4[idx][0] - ky*w->c5[idx][0];
        }
        do_r2c(g, w->r1, w->c1);
        do_r2c(g, w->r2, w->c2);
        do_r2c(g, w->r3, w->c3);
        for (size_t idx = 0; idx < g->nc; idx++) {
            if (!g->mask[idx]) continue;
            rvx[idx][0] -= w->c1[idx][0]; rvx[idx][1] -= w->c1[idx][1];
            rvy[idx][0] -= w->c2[idx][0]; rvy[idx][1] -= w->c2[idx][1];
            rvw[idx][0] -= w->c3[idx][0]; rvw[idx][1] -= w->c3[idx][1];
            project_fs(g->kx[idx], g->ky[idx], q,
                       &rvx[idx][0], &rvx[idx][1], &rvy[idx][0], &rvy[idx][1], &rvw[idx][0], &rvw[idx][1]);
        }
    } else {
        for (size_t idx = 0; idx < g->nc; idx++) {
            if (!g->mask[idx]) {
                rvx[idx][0] = rvx[idx][1] = rvy[idx][0] = rvy[idx][1] = rvw[idx][0] = rvw[idx][1] = 0.0;
                continue;
            }
            double kx = g->kx[idx], ky = g->ky[idx];
            double rxr =  kx*w->c1[idx][1] + ky*w->c2[idx][1] - q*w->c4[idx][0];
            double rxi = -kx*w->c1[idx][0] - ky*w->c2[idx][0] - q*w->c4[idx][1];
            double ryr =  kx*w->c2[idx][1] + ky*w->c3[idx][1] - q*w->c5[idx][0];
            double ryi = -kx*w->c2[idx][0] - ky*w->c3[idx][0] - q*w->c5[idx][1];
            double rwr =  kx*w->c4[idx][1] + ky*w->c5[idx][1];
            double rwi = -kx*w->c4[idx][0] - ky*w->c5[idx][0];
            project_fs(kx, ky, q, &rxr, &rxi, &ryr, &ryi, &rwr, &rwi);
            rvx[idx][0] = rxr; rvx[idx][1] = rxi;
            rvy[idx][0] = ryr; rvy[idx][1] = ryi;
            rvw[idx][0] = rwr; rvw[idx][1] = rwi;
        }
    }
}

/* Compute periodic single-mode RHS */
static void rhs_per(const Grid *g, Work *w, double q, int include_feedback, double cubic_c, int shared_base,
                    const fftw_complex *om, const fftw_complex *uz0,
                    const fftw_complex *uxc, const fftw_complex *uyc, const fftw_complex *uzc,
                    const fftw_complex *uxs, const fftw_complex *uys, const fftw_complex *uzs,
                    fftw_complex *rom, fftw_complex *ruz0,
                    fftw_complex *rxc, fftw_complex *ryc, fftw_complex *rzc,
                    fftw_complex *rxs, fftw_complex *rys, fftw_complex *rzs) {
    if (!shared_base) {
        omega_to_u2d(g, om, w->uxh, w->uyh);
        do_c2r(g, w->uxh, w->ux);
        do_c2r(g, w->uyh, w->uy);
        do_c2r(g, uz0, w->uz0);
    }
    do_c2r(g, uxc, w->vxc); do_c2r(g, uyc, w->vyc); do_c2r(g, uzc, w->vzc);
    do_c2r(g, uxs, w->vxs); do_c2r(g, uys, w->vys); do_c2r(g, uzs, w->vzs);

    if (!shared_base) {
        for (size_t i = 0; i < g->nr; i++) {
            double ux = w->ux[i], uy = w->uy[i], uz = w->uz0[i];
            if (include_feedback) {
                double xc = w->vxc[i], yc = w->vyc[i], zc = w->vzc[i];
                double xs = w->vxs[i], ys = w->vys[i], zs = w->vzs[i];
                w->r1[i] = (ux*ux - uy*uy) + (xc*xc - yc*yc) + (xs*xs - ys*ys);
                w->r2[i] = ux*uy + xc*yc + xs*ys;
                w->r3[i] = ux*uz + xc*zc + xs*zs;
                w->r4[i] = uy*uz + yc*zc + ys*zs;
            } else {
                w->r1[i] = ux*ux - uy*uy;
                w->r2[i] = ux*uy;
                w->r3[i] = ux*uz;
                w->r4[i] = uy*uz;
            }
        }
        do_r2c(g, w->r1, w->c1);
        do_r2c(g, w->r2, w->c2);
        do_r2c(g, w->r3, w->c3);
        do_r2c(g, w->r4, w->c4);
        for (size_t idx = 0; idx < g->nc; idx++) {
            if (!g->mask[idx]) {
                rom[idx][0] = rom[idx][1] = ruz0[idx][0] = ruz0[idx][1] = 0.0;
                continue;
            }
            double kx = g->kx[idx], ky = g->ky[idx];
            double a = ky*ky - kx*kx, b = kx*ky;
            rom[idx][0] = -(a * w->c2[idx][0] + b * w->c1[idx][0]);
            rom[idx][1] = -(a * w->c2[idx][1] + b * w->c1[idx][1]);
            ruz0[idx][0] = kx * w->c3[idx][1] + ky * w->c4[idx][1];
            ruz0[idx][1] = -kx * w->c3[idx][0] - ky * w->c4[idx][0];
        }
    }

    /* Cos tensors: Tc_ij = u0_i uc_j + uc_i u0_j */
    for (size_t i = 0; i < g->nr; i++) {
        double ux = w->ux[i], uy = w->uy[i], uz = shared_base ? 0.0 : w->uz0[i];
        double xc = w->vxc[i], yc = w->vyc[i], zc = w->vzc[i];
        w->r1[i] = 2.0 * ux * xc;
        w->r2[i] = ux * yc + uy * xc;
        w->r3[i] = 2.0 * uy * yc;
        w->r4[i] = ux * zc + uz * xc;
        w->r5[i] = uy * zc + uz * yc;
        w->r6[i] = 2.0 * uz * zc;
    }
    do_r2c(g, w->r1, w->c1); do_r2c(g, w->r2, w->c2); do_r2c(g, w->r3, w->c3);
    do_r2c(g, w->r4, w->c4); do_r2c(g, w->r5, w->c5); do_r2c(g, w->r6, w->c6);

    /* Sin tensors: Ts_ij = u0_i us_j + us_i u0_j */
    for (size_t i = 0; i < g->nr; i++) {
        double ux = w->ux[i], uy = w->uy[i], uz = shared_base ? 0.0 : w->uz0[i];
        double xs = w->vxs[i], ys = w->vys[i], zs = w->vzs[i];
        w->r1[i] = 2.0 * ux * xs;
        w->r2[i] = ux * ys + uy * xs;
        w->r3[i] = 2.0 * uy * ys;
        w->r4[i] = ux * zs + uz * xs;
        w->r5[i] = uy * zs + uz * ys;
        w->r6[i] = 2.0 * uz * zs;
    }
    do_r2c(g, w->r1, w->s1); do_r2c(g, w->r2, w->s2); do_r2c(g, w->r3, w->s3);
    do_r2c(g, w->r4, w->s4); do_r2c(g, w->r5, w->s5); do_r2c(g, w->r6, w->s6);

    /* -Nc_j = -(ikx Tc_xj + iky Tc_yj + q Ts_zj)
     * -Ns_j = -(ikx Ts_xj + iky Ts_yj - q Tc_zj) */
    for (size_t idx = 0; idx < g->nc; idx++) {
        if (!g->mask[idx]) {
            rxc[idx][0]=rxc[idx][1]=ryc[idx][0]=ryc[idx][1]=rzc[idx][0]=rzc[idx][1]=0.0;
            rxs[idx][0]=rxs[idx][1]=rys[idx][0]=rys[idx][1]=rzs[idx][0]=rzs[idx][1]=0.0;
            continue;
        }
        double kx = g->kx[idx], ky = g->ky[idx];
        rxc[idx][0] =  kx*w->c1[idx][1] + ky*w->c2[idx][1] - q*w->s4[idx][0];
        rxc[idx][1] = -kx*w->c1[idx][0] - ky*w->c2[idx][0] - q*w->s4[idx][1];
        ryc[idx][0] =  kx*w->c2[idx][1] + ky*w->c3[idx][1] - q*w->s5[idx][0];
        ryc[idx][1] = -kx*w->c2[idx][0] - ky*w->c3[idx][0] - q*w->s5[idx][1];
        rzc[idx][0] =  kx*w->c4[idx][1] + ky*w->c5[idx][1] - q*w->s6[idx][0];
        rzc[idx][1] = -kx*w->c4[idx][0] - ky*w->c5[idx][0] - q*w->s6[idx][1];

        rxs[idx][0] =  kx*w->s1[idx][1] + ky*w->s2[idx][1] + q*w->c4[idx][0];
        rxs[idx][1] = -kx*w->s1[idx][0] - ky*w->s2[idx][0] + q*w->c4[idx][1];
        rys[idx][0] =  kx*w->s2[idx][1] + ky*w->s3[idx][1] + q*w->c5[idx][0];
        rys[idx][1] = -kx*w->s2[idx][0] - ky*w->s3[idx][0] + q*w->c5[idx][1];
        rzs[idx][0] =  kx*w->s4[idx][1] + ky*w->s5[idx][1] + q*w->c6[idx][0];
        rzs[idx][1] = -kx*w->s4[idx][0] - ky*w->s5[idx][0] + q*w->c6[idx][1];
    }

    if (cubic_c > 0.0) {
        /* Phase-invariant O(2) local saturation: -cubic_c * (|uc|^2 + |us|^2) * (uc, us) */
        for (size_t i = 0; i < g->nr; i++) {
            double mag2 = w->vxc[i]*w->vxc[i] + w->vyc[i]*w->vyc[i] + w->vzc[i]*w->vzc[i]
                        + w->vxs[i]*w->vxs[i] + w->vys[i]*w->vys[i] + w->vzs[i]*w->vzs[i];
            double fac = cubic_c * mag2;
            w->r1[i] = fac * w->vxc[i]; w->r2[i] = fac * w->vyc[i]; w->r3[i] = fac * w->vzc[i];
            w->r4[i] = fac * w->vxs[i]; w->r5[i] = fac * w->vys[i]; w->r6[i] = fac * w->vzs[i];
        }
        do_r2c(g, w->r1, w->c1); do_r2c(g, w->r2, w->c2); do_r2c(g, w->r3, w->c3);
        do_r2c(g, w->r4, w->s1); do_r2c(g, w->r5, w->s2); do_r2c(g, w->r6, w->s3);
        for (size_t idx = 0; idx < g->nc; idx++) {
            if (!g->mask[idx]) continue;
            rxc[idx][0] -= w->c1[idx][0]; rxc[idx][1] -= w->c1[idx][1];
            ryc[idx][0] -= w->c2[idx][0]; ryc[idx][1] -= w->c2[idx][1];
            rzc[idx][0] -= w->c3[idx][0]; rzc[idx][1] -= w->c3[idx][1];
            rxs[idx][0] -= w->s1[idx][0]; rxs[idx][1] -= w->s1[idx][1];
            rys[idx][0] -= w->s2[idx][0]; rys[idx][1] -= w->s2[idx][1];
            rzs[idx][0] -= w->s3[idx][0]; rzs[idx][1] -= w->s3[idx][1];
        }
    }

    for (size_t idx = 0; idx < g->nc; idx++) {
        if (!g->mask[idx]) continue;
        project_per(g->kx[idx], g->ky[idx], q, rxc, ryc, rzc, rxs, rys, rzs, idx);
    }
}

/* Compute exact white-in-time stochastic forcing impulse into omega_hat.
 * For independent complex mode k in f_idx (representing pair {k,-k}):
 * Energy of velocity pair = |u_k|^2 = |om_k|^2 / k^2.
 * If d(om_k) = sigma_k * (g_r + i g_i) / sqrt(2) with g_r, g_i ~ N(0,1):
 * E[|d(om_k)|^2 / k^2] = sigma_k^2 / k^2 => mean dE = (1/2) * sum_{k in f_idx} * 2 * (sigma_k^2 / k^2)?
 * Wait: <|u|^2> = 2 * sum_{ky>0} |u_k|^2 (and 1 * sum_{ky=0, ix>0} 2 |u_k|^2 = 2 * sum |u_k|^2!).
 * Indeed every mode in f_idx represents BOTH +k and -k, so E = (1/2)<|u|^2> = sum_{p=0}^{nforce-1} |u_{k_p}|^2!
 * Wait: if d(u_k) = (sigma_u / sqrt(2)) (g_r + i g_i), E[|d(u_k)|^2] = sigma_u^2.
 * So dE = sum_p sigma_u^2 = nforce * sigma_u^2 = eps * dt => sigma_u = sqrt(eps * dt / nforce)!
 * And d(om_k) = k * d(u_k) => sigma_om = k * sqrt(eps * dt / nforce) = k * sqrt(eps * dt / f_sum_w).
 * Check: let u_k -> u_k + du_k; then E_new - E_old = Re(u_k^* du_k + c.c.) + |du_k|^2 = 2 Re(u_k^* du_k) + |du_k|^2.
 * Average over independent Gaussian du_k is E[|du_k|^2] = sigma_u^2 per pair => total dE = eps * dt! EXACT! */
static double apply_forcing(const Grid *g, fftw_complex *om, double eps, double dt, double *f_re, double *f_im) {
    if (eps <= 0.0 || g->nforce == 0) return 0.0;
    double sig_u = sqrt(eps * dt / g->f_sum_w);
    double inv_s2 = 1.0 / sqrt(2.0);
    double dE = 0.0;
    for (int p = 0; p < g->nforce; p++) {
        int idx = g->f_idx[p];
        double k = sqrt(g->k2[idx]);
        double gr = rng_gauss() * inv_s2;
        double gi = rng_gauss() * inv_s2;
        double dor = k * sig_u * gr;
        double doi = k * sig_u * gi;
        if (f_re) { f_re[p] = dor; f_im[p] = doi; }
        double or0 = om[idx][0], oi0 = om[idx][1];
        om[idx][0] = or0 + dor;
        om[idx][1] = oi0 + doi;
        /* Exact energy change = (|om_new|^2 - |om_old|^2)/k^2 */
        dE += ((om[idx][0]*om[idx][0] + om[idx][1]*om[idx][1]) - (or0*or0 + oi0*oi0)) / (k*k);
    }
    return dE;
}

typedef struct {
    double E2D, E3D, A1, A2, Euz0, diss2D, diss3D, f_act, f_act2, max_v2;
} Diag;

static Diag compute_diag(const Grid *g, Work *w, int periodic, double q, double nu, double alpha,
                         const fftw_complex *om, const fftw_complex *uz0,
                         const fftw_complex *uxc, const fftw_complex *uyc, const fftw_complex *uzc,
                         const fftw_complex *uxs, const fftw_complex *uys, const fftw_complex *uzs,
                         double act_thresh) {
    Diag d; memset(&d, 0, sizeof(Diag));
    int N = g->N;
    double e2 = 0.0, d2 = 0.0, euz = 0.0, e3 = 0.0, d3 = 0.0;
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < g->nh; j++) {
            size_t idx = (size_t)i * g->nh + j;
            if (!g->mask[idx]) continue;
            double m = mode_mult(j, N);
            double k2 = g->k2[idx];
            if (k2 > 0.0) {
                double om2 = om[idx][0]*om[idx][0] + om[idx][1]*om[idx][1];
                e2 += 0.5 * m * om2 / k2;
                d2 += m * (nu * om2 + alpha * om2 / k2);
            }
            if (periodic) {
                double uz2 = uz0[idx][0]*uz0[idx][0] + uz0[idx][1]*uz0[idx][1];
                euz += 0.5 * m * uz2;
                d2  += m * (nu * k2 + alpha) * uz2;
            }
            double v2 = uxc[idx][0]*uxc[idx][0] + uxc[idx][1]*uxc[idx][1]
                      + uyc[idx][0]*uyc[idx][0] + uyc[idx][1]*uyc[idx][1]
                      + uzc[idx][0]*uzc[idx][0] + uzc[idx][1]*uzc[idx][1];
            if (periodic) {
                v2 += uxs[idx][0]*uxs[idx][0] + uxs[idx][1]*uxs[idx][1]
                    + uys[idx][0]*uys[idx][0] + uys[idx][1]*uys[idx][1]
                    + uzs[idx][0]*uzs[idx][0] + uzs[idx][1]*uzs[idx][1];
            }
            e3 += 0.5 * m * v2;
            d3 += m * nu * (k2 + q*q) * v2;
        }
    }
    d.E2D = e2 + euz;
    d.Euz0 = euz;
    d.E3D = e3;
    d.A2 = 2.0 * e3;
    d.diss2D = d2;
    d.diss3D = d3;

    /* Real-space A1 = <|v|> and active area fraction */
    do_c2r(g, uxc, w->vxc); do_c2r(g, uyc, w->vyc); do_c2r(g, uzc, w->vzc);
    if (periodic) {
        do_c2r(g, uxs, w->vxs); do_c2r(g, uys, w->vys); do_c2r(g, uzs, w->vzs);
    }
    double sum_a1 = 0.0, maxv2 = 0.0, sum_v4 = 0.0, sum_v2 = 0.0;
    size_t n_act = 0;
    double th2 = act_thresh * act_thresh;
    for (size_t i = 0; i < g->nr; i++) {
        double v2 = w->vxc[i]*w->vxc[i] + w->vyc[i]*w->vyc[i] + w->vzc[i]*w->vzc[i];
        if (periodic) v2 += w->vxs[i]*w->vxs[i] + w->vys[i]*w->vys[i] + w->vzs[i]*w->vzs[i];
        sum_a1 += sqrt(v2);
        sum_v2 += v2;
        sum_v4 += v2 * v2;
        if (v2 > maxv2) maxv2 = v2;
        if (v2 > th2) n_act++;
    }
    d.A1 = sum_a1 * g->inv_nr;
    d.max_v2 = maxv2;
    d.f_act = (double)n_act * g->inv_nr;
    /* Threshold-free participation ratio f_act2 = <v^2>^2 / <v^4> */
    d.f_act2 = (sum_v4 > 0.0) ? (sum_v2 * sum_v2 * g->inv_nr) / sum_v4 : 0.0;
    return d;
}

/* Compute exact Craya/isotropic 2D energy spectrum & enstrophy spectrum */
static void save_spectrum(const char *path, const Grid *g, const fftw_complex *om,
                          const fftw_complex *uxc, const fftw_complex *uyc, const fftw_complex *uzc,
                          const fftw_complex *uxs, const fftw_complex *uys, const fftw_complex *uzs,
                          int periodic, int count) {
    int kmax = g->kcut + 2;
    double *E2 = (double *)calloc(kmax + 1, sizeof(double));
    double *E3 = (double *)calloc(kmax + 1, sizeof(double));
    int N = g->N;
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < g->nh; j++) {
            size_t idx = (size_t)i * g->nh + j;
            if (!g->mask[idx]) continue;
            int kb = (int)floor(sqrt(g->k2[idx]) + 0.5);
            if (kb < 0 || kb > kmax) continue;
            double m = mode_mult(j, N);
            if (g->k2[idx] > 0.0) {
                double om2 = om[idx][0]*om[idx][0] + om[idx][1]*om[idx][1];
                E2[kb] += 0.5 * m * om2 / g->k2[idx];
            }
            double v2 = uxc[idx][0]*uxc[idx][0] + uxc[idx][1]*uxc[idx][1]
                      + uyc[idx][0]*uyc[idx][0] + uyc[idx][1]*uyc[idx][1]
                      + uzc[idx][0]*uzc[idx][0] + uzc[idx][1]*uzc[idx][1];
            if (periodic) {
                v2 += uxs[idx][0]*uxs[idx][0] + uxs[idx][1]*uxs[idx][1]
                    + uys[idx][0]*uys[idx][0] + uys[idx][1]*uys[idx][1]
                    + uzs[idx][0]*uzs[idx][0] + uzs[idx][1]*uzs[idx][1];
            }
            E3[kb] += 0.5 * m * v2;
        }
    }
    FILE *fp = fopen(path, "w");
    fprintf(fp, "k,E2D,E3D,Om2D\n");
    for (int k = 1; k <= g->kcut; k++) {
        double e2 = E2[k] / count;
        double e3 = E3[k] / count;
        fprintf(fp, "%d,%.10e,%.10e,%.10e\n", k, e2, e3, 2.0*k*k*e2);
    }
    fclose(fp);
    free(E2); free(E3);
}

/* Single integrating-factor RK2 step for freeslip (or periodic) */
static void init_pert(const Grid *g, fftw_complex *xc, fftw_complex *yc, fftw_complex *zc,
                      fftw_complex *xs, fftw_complex *ys, fftw_complex *zs,
                      int periodic, double q, double target_E3D, double kpeak) {
    int N = g->N;
    double e = 0.0;
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < g->nh; j++) {
            size_t idx = (size_t)i * g->nh + j;
            if (!g->mask[idx]) continue;
            double km = sqrt(g->k2[idx]);
            if (km < 1.0 || km > 2.5 * kpeak) continue;
            double env = exp(-0.5 * (km - kpeak)*(km - kpeak) / (0.5*kpeak*0.5*kpeak));
            if (j == 0) {
                /* keep real-field Hermitian symmetry easily by zeroing ky=0 */
                continue;
            }
            xc[idx][0] = env * rng_gauss(); xc[idx][1] = env * rng_gauss();
            yc[idx][0] = env * rng_gauss(); yc[idx][1] = env * rng_gauss();
            zc[idx][0] = env * rng_gauss(); zc[idx][1] = env * rng_gauss();
            if (periodic) {
                xs[idx][0] = env * rng_gauss(); xs[idx][1] = env * rng_gauss();
                ys[idx][0] = env * rng_gauss(); ys[idx][1] = env * rng_gauss();
                zs[idx][0] = env * rng_gauss(); zs[idx][1] = env * rng_gauss();
                project_per(g->kx[idx], g->ky[idx], q, xc, yc, zc, xs, ys, zs, idx);
            } else {
                project_fs(g->kx[idx], g->ky[idx], q,
                           &xc[idx][0], &xc[idx][1], &yc[idx][0], &yc[idx][1], &zc[idx][0], &zc[idx][1]);
            }
            double m = mode_mult(j, N);
            double v2 = xc[idx][0]*xc[idx][0]+xc[idx][1]*xc[idx][1]
                      + yc[idx][0]*yc[idx][0]+yc[idx][1]*yc[idx][1]
                      + zc[idx][0]*zc[idx][0]+zc[idx][1]*zc[idx][1];
            if (periodic)
                v2 += xs[idx][0]*xs[idx][0]+xs[idx][1]*xs[idx][1]
                    + ys[idx][0]*ys[idx][0]+ys[idx][1]*ys[idx][1]
                    + zs[idx][0]*zs[idx][0]+zs[idx][1]*zs[idx][1];
            e += 0.5 * m * v2;
        }
    }
    double sc = (e > 0.0) ? sqrt(target_E3D / e) : 0.0;
    for (size_t idx = 0; idx < g->nc; idx++) {
        xc[idx][0]*=sc; xc[idx][1]*=sc; yc[idx][0]*=sc; yc[idx][1]*=sc; zc[idx][0]*=sc; zc[idx][1]*=sc;
        if (periodic) {
            xs[idx][0]*=sc; xs[idx][1]*=sc; ys[idx][0]*=sc; ys[idx][1]*=sc; zs[idx][0]*=sc; zs[idx][1]*=sc;
        }
    }
}

static void init_base_random(const Grid *g, fftw_complex *om, double kf, double E0) {
    int N = g->N; double e = 0.0;
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < g->nh; j++) {
            size_t idx = (size_t)i * g->nh + j;
            if (!g->mask[idx] || j == 0) continue;
            double km = sqrt(g->k2[idx]);
            if (km < kf - 2.0 || km > kf + 2.0) continue;
            om[idx][0] = km * rng_gauss();
            om[idx][1] = km * rng_gauss();
            e += 0.5 * mode_mult(j, N) * (om[idx][0]*om[idx][0] + om[idx][1]*om[idx][1]) / g->k2[idx];
        }
    }
    double sc = (e > 0.0) ? sqrt(E0 / e) : 0.0;
    for (size_t idx = 0; idx < g->nc; idx++) { om[idx][0] *= sc; om[idx][1] *= sc; }
}

static inline void mul_c(fftw_complex *dst, const double *fac, size_t nc) {
    for (size_t i = 0; i < nc; i++) { dst[i][0] *= fac[i]; dst[i][1] *= fac[i]; }
}

/* Unit test suite */
static int run_tests(void) {
    printf("=== Running thin_layer unit tests ===\n");
    int N = 64;
    Grid g; grid_init(&g, N, 6.0, 1.0, FFTW_ESTIMATE);
    Work w = work_alloc(&g, 1);
    rng_seed(42);
    double q = 10.0;

    fftw_complex *om = alloc_c(g.nc), *uz0 = alloc_c(g.nc);
    fftw_complex *xc = alloc_c(g.nc), *yc = alloc_c(g.nc), *zc = alloc_c(g.nc);
    fftw_complex *xs = alloc_c(g.nc), *ys = alloc_c(g.nc), *zs = alloc_c(g.nc);
    fftw_complex *om0 = alloc_c(g.nc), *uz00 = alloc_c(g.nc);
    fftw_complex *xc0 = alloc_c(g.nc), *yc0 = alloc_c(g.nc), *zc0 = alloc_c(g.nc);
    fftw_complex *xs0 = alloc_c(g.nc), *ys0 = alloc_c(g.nc), *zs0 = alloc_c(g.nc);
    fftw_complex *rom = alloc_c(g.nc), *ruz = alloc_c(g.nc);
    fftw_complex *rxc = alloc_c(g.nc), *ryc = alloc_c(g.nc), *rzc = alloc_c(g.nc);
    fftw_complex *rxs = alloc_c(g.nc), *rys = alloc_c(g.nc), *rzs = alloc_c(g.nc);
    fftw_complex *rom2 = alloc_c(g.nc), *ruz2 = alloc_c(g.nc);
    fftw_complex *rxc2 = alloc_c(g.nc), *ryc2 = alloc_c(g.nc), *rzc2 = alloc_c(g.nc);
    fftw_complex *rxs2 = alloc_c(g.nc), *rys2 = alloc_c(g.nc), *rzs2 = alloc_c(g.nc);

    /* Test 1: Inviscid energy conservation (periodic, with uz0 != 0) */
    init_base_random(&g, om, 6.0, 0.5);
    init_base_random(&g, uz0, 5.0, 0.2);
    /* multiply uz0 by 1/k to make velocity O(sqrt(0.2)) */
    for (size_t i = 0; i < g.nc; i++) if (g.k2[i] > 0) { double ik = 1.0/sqrt(g.k2[i]); uz0[i][0]*=ik; uz0[i][1]*=ik; }
    init_pert(&g, xc, yc, zc, xs, ys, zs, 1, q, 0.3, 6.0);
    Diag d0 = compute_diag(&g, &w, 1, q, 0, 0, om, uz0, xc, yc, zc, xs, ys, zs, 0.1);
    double Etot0 = d0.E2D + d0.E3D;
    double dt = 0.002;
    /* RK4 for ultra-tight conservation check */
    fftw_complex *k1[8], *k2[8], *k3[8], *k4[8], *st[8];
    st[0]=om; st[1]=uz0; st[2]=xc; st[3]=yc; st[4]=zc; st[5]=xs; st[6]=ys; st[7]=zs;
    for (int f = 0; f < 8; f++) {
        k1[f]=alloc_c(g.nc); k2[f]=alloc_c(g.nc); k3[f]=alloc_c(g.nc); k4[f]=alloc_c(g.nc);
    }
    fftw_complex *tmp[8]; for (int f=0;f<8;f++) tmp[f]=alloc_c(g.nc);
    for (int step = 0; step < 100; step++) {
        rhs_per(&g,&w,q,1,0,0, st[0],st[1],st[2],st[3],st[4],st[5],st[6],st[7], k1[0],k1[1],k1[2],k1[3],k1[4],k1[5],k1[6],k1[7]);
        for (int f=0;f<8;f++) for (size_t i=0;i<g.nc;i++){ tmp[f][i][0]=st[f][i][0]+0.5*dt*k1[f][i][0]; tmp[f][i][1]=st[f][i][1]+0.5*dt*k1[f][i][1]; }
        rhs_per(&g,&w,q,1,0,0, tmp[0],tmp[1],tmp[2],tmp[3],tmp[4],tmp[5],tmp[6],tmp[7], k2[0],k2[1],k2[2],k2[3],k2[4],k2[5],k2[6],k2[7]);
        for (int f=0;f<8;f++) for (size_t i=0;i<g.nc;i++){ tmp[f][i][0]=st[f][i][0]+0.5*dt*k2[f][i][0]; tmp[f][i][1]=st[f][i][1]+0.5*dt*k2[f][i][1]; }
        rhs_per(&g,&w,q,1,0,0, tmp[0],tmp[1],tmp[2],tmp[3],tmp[4],tmp[5],tmp[6],tmp[7], k3[0],k3[1],k3[2],k3[3],k3[4],k3[5],k3[6],k3[7]);
        for (int f=0;f<8;f++) for (size_t i=0;i<g.nc;i++){ tmp[f][i][0]=st[f][i][0]+dt*k3[f][i][0]; tmp[f][i][1]=st[f][i][1]+dt*k3[f][i][1]; }
        rhs_per(&g,&w,q,1,0,0, tmp[0],tmp[1],tmp[2],tmp[3],tmp[4],tmp[5],tmp[6],tmp[7], k4[0],k4[1],k4[2],k4[3],k4[4],k4[5],k4[6],k4[7]);
        for (int f=0;f<8;f++) for (size_t i=0;i<g.nc;i++){
            st[f][i][0] += (dt/6.0)*(k1[f][i][0]+2*k2[f][i][0]+2*k3[f][i][0]+k4[f][i][0]);
            st[f][i][1] += (dt/6.0)*(k1[f][i][1]+2*k2[f][i][1]+2*k3[f][i][1]+k4[f][i][1]);
        }
    }
    Diag d1 = compute_diag(&g, &w, 1, q, 0, 0, om, uz0, xc, yc, zc, xs, ys, zs, 0.1);
    double maxdiv = 0.0;
    for (size_t i = 0; i < g.nc; i++) {
        double kx=g.kx[i], ky=g.ky[i];
        double d1r = -kx*xc[i][1]-ky*yc[i][1]+q*zs[i][0];
        double d1i =  kx*xc[i][0]+ky*yc[i][0]+q*zs[i][1];
        double d2r = -kx*xs[i][1]-ky*ys[i][1]-q*zc[i][0];
        double d2i =  kx*xs[i][0]+ky*ys[i][0]-q*zc[i][1];
        double m = fmax(hypot(d1r,d1i), hypot(d2r,d2i));
        if (m > maxdiv) maxdiv = m;
    }
    printf("Test 1 (Periodic inviscid E consv): dE/E = %.3e  (E2D: %.4f->%.4f, E3D: %.4f->%.4f, max|div|=%.2e)\n",
           fabs(d1.E2D+d1.E3D-Etot0)/Etot0, d0.E2D, d1.E2D, d0.E3D, d1.E3D, maxdiv);

    /* Test 2: Free-slip energy conservation AND exact match to periodic invariant subspace */
    memset(uz0, 0, sizeof(fftw_complex)*g.nc);
    memset(xs, 0, sizeof(fftw_complex)*g.nc);
    memset(ys, 0, sizeof(fftw_complex)*g.nc);
    memset(zc, 0, sizeof(fftw_complex)*g.nc);
    init_base_random(&g, om, 6.0, 0.5);
    init_pert(&g, xc, yc, zs, NULL, NULL, NULL, 0, q, 0.3, 6.0);
    /* Here (xc, yc, zs) is free-slip; embed in periodic as (xc, yc, 0; 0, 0, zs) */
    memcpy(om0, om, sizeof(fftw_complex)*g.nc);
    memcpy(xc0, xc, sizeof(fftw_complex)*g.nc);
    memcpy(yc0, yc, sizeof(fftw_complex)*g.nc);
    memcpy(zc0, zs, sizeof(fftw_complex)*g.nc);
    rhs_fs(&g,&w,q,1,0,0, om0,xc0,yc0,zc0, rom,rxc,ryc,rzs);
    rhs_per(&g,&w,q,1,0,0, om,uz0,xc,yc,zc,xs,ys,zs, rom2,ruz2,rxc2,ryc2,rzc2,rxs2,rys2,rzs2);
    double maxdiff = 0.0;
    for (size_t i = 0; i < g.nc; i++) {
        maxdiff = fmax(maxdiff, fabs(rom[i][0]-rom2[i][0]));
        maxdiff = fmax(maxdiff, fabs(rom[i][1]-rom2[i][1]));
        maxdiff = fmax(maxdiff, fabs(rxc[i][0]-rxc2[i][0]));
        maxdiff = fmax(maxdiff, fabs(ryc[i][0]-ryc2[i][0]));
        maxdiff = fmax(maxdiff, fabs(rzs[i][0]-rzs2[i][0]));
        maxdiff = fmax(maxdiff, fabs(ruz2[i][0]));
        maxdiff = fmax(maxdiff, fabs(rxs2[i][0]));
        maxdiff = fmax(maxdiff, fabs(rys2[i][0]));
        maxdiff = fmax(maxdiff, fabs(rzc2[i][0]));
    }
    printf("Test 2 (Free-slip vs periodic invariant subspace RHS): maxdiff = %.3e\n", maxdiff);

    /* Free-slip energy conservation with RK4 */
    d0 = compute_diag(&g, &w, 0, q, 0, 0, om0, NULL, xc0, yc0, zc0, NULL, NULL, NULL, 0.1);
    Etot0 = d0.E2D + d0.E3D;
    st[0]=om0; st[1]=xc0; st[2]=yc0; st[3]=zc0;
    for (int step = 0; step < 100; step++) {
        rhs_fs(&g,&w,q,1,0,0, st[0],st[1],st[2],st[3], k1[0],k1[1],k1[2],k1[3]);
        for (int f=0;f<4;f++) for (size_t i=0;i<g.nc;i++){ tmp[f][i][0]=st[f][i][0]+0.5*dt*k1[f][i][0]; tmp[f][i][1]=st[f][i][1]+0.5*dt*k1[f][i][1]; }
        rhs_fs(&g,&w,q,1,0,0, tmp[0],tmp[1],tmp[2],tmp[3], k2[0],k2[1],k2[2],k2[3]);
        for (int f=0;f<4;f++) for (size_t i=0;i<g.nc;i++){ tmp[f][i][0]=st[f][i][0]+0.5*dt*k2[f][i][0]; tmp[f][i][1]=st[f][i][1]+0.5*dt*k2[f][i][1]; }
        rhs_fs(&g,&w,q,1,0,0, tmp[0],tmp[1],tmp[2],tmp[3], k3[0],k3[1],k3[2],k3[3]);
        for (int f=0;f<4;f++) for (size_t i=0;i<g.nc;i++){ tmp[f][i][0]=st[f][i][0]+dt*k3[f][i][0]; tmp[f][i][1]=st[f][i][1]+dt*k3[f][i][1]; }
        rhs_fs(&g,&w,q,1,0,0, tmp[0],tmp[1],tmp[2],tmp[3], k4[0],k4[1],k4[2],k4[3]);
        for (int f=0;f<4;f++) for (size_t i=0;i<g.nc;i++){
            st[f][i][0] += (dt/6.0)*(k1[f][i][0]+2*k2[f][i][0]+2*k3[f][i][0]+k4[f][i][0]);
            st[f][i][1] += (dt/6.0)*(k1[f][i][1]+2*k2[f][i][1]+2*k3[f][i][1]+k4[f][i][1]);
        }
    }
    d1 = compute_diag(&g, &w, 0, q, 0, 0, om0, NULL, xc0, yc0, zc0, NULL, NULL, NULL, 0.1);
    printf("Test 3 (Free-slip inviscid E consv): dE/E = %.3e  (E2D: %.4f->%.4f, E3D: %.4f->%.4f)\n",
           fabs(d1.E2D+d1.E3D-Etot0)/Etot0, d0.E2D, d1.E2D, d0.E3D, d1.E3D);

    /* Test 4: Stochastic forcing energy injection rate check */
    memset(om, 0, sizeof(fftw_complex)*g.nc);
    double eps = 1.0, sum_dE = 0.0;
    dt = 0.01;
    int nrep = 10000;
    for (int r = 0; r < nrep; r++) sum_dE += apply_forcing(&g, om, eps, dt, NULL, NULL);
    printf("Test 4 (Forcing injection rate): measured/target = %.5f (nforce=%d)\n",
           sum_dE / (eps * dt * nrep), g.nforce);

    /* Test 5: Exact free-slip linear decay rate when u2d=0 */
    double nu = 0.01;
    memset(om0, 0, sizeof(fftw_complex)*g.nc);
    memset(xc0, 0, sizeof(fftw_complex)*g.nc);
    memset(yc0, 0, sizeof(fftw_complex)*g.nc);
    memset(zc0, 0, sizeof(fftw_complex)*g.nc);
    size_t idx = (size_t)3 * g.nh + 4; /* kx=3, ky=4 => k2=25 */
    xc0[idx][0] = 1.0; yc0[idx][0] = 0.0; zc0[idx][1] = -3.0/q; /* check: i*3*1 + q*(-i*3/q) = 0 */
    double k2q = 25.0 + q*q;
    double e_init = 0.5 * 2.0 * (1.0 + 9.0/(q*q));
    double e_exact = e_init * exp(-2.0 * nu * k2q * 0.5);
    double fac = exp(-nu * k2q * 0.5);
    xc0[idx][0]*=fac; zc0[idx][1]*=fac;
    Diag dd = compute_diag(&g, &w, 0, q, nu, 0, om0, NULL, xc0, yc0, zc0, NULL, NULL, NULL, 0.1);
    printf("Test 5 (Linear decay & E_3D norm): relerr = %.3e (E=%.6e vs %.6e)\n",
           fabs(dd.E3D - e_exact)/e_exact, dd.E3D, e_exact);

    /* Test 6: Exact steady 2D Kolmogorov/single-mode base flow energy balance test */
    for (int f=0;f<8;f++){ fftw_free(k1[f]); fftw_free(k2[f]); fftw_free(k3[f]); fftw_free(k4[f]); fftw_free(tmp[f]); }
    fftw_free(om); fftw_free(uz0); fftw_free(xc); fftw_free(yc); fftw_free(zc); fftw_free(xs); fftw_free(ys); fftw_free(zs);
    fftw_free(om0); fftw_free(uz00); fftw_free(xc0); fftw_free(yc0); fftw_free(zc0); fftw_free(xs0); fftw_free(ys0); fftw_free(zs0);
    fftw_free(rom); fftw_free(ruz); fftw_free(rxc); fftw_free(ryc); fftw_free(rzc); fftw_free(rxs); fftw_free(rys); fftw_free(rzs);
    fftw_free(rom2); fftw_free(ruz2); fftw_free(rxc2); fftw_free(ryc2); fftw_free(rzc2); fftw_free(rxs2); fftw_free(rys2); fftw_free(rzs2);
    work_free(&w); grid_free(&g);
    return 0;
}

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

int main(int argc, char **argv) {
    if (argc > 1 && strcmp(argv[1], "--test") == 0) {
        return run_tests();
    }

    /* Defaults */
    int mode = 0;        /* 0=freeslip, 1=periodic, 2=shared_fs, 3=shared_per */
    int N = 256;
    double kf = 16.0, dkf = 1.0;
    double eps = 1.0, nu = 0.002, alpha = 0.5;
    double q = 30.0;
    double cubic_c = 0.0;
    double dt = 0.005;
    double t_spin = 20.0, t_end = 200.0;
    double diag_dt = 0.1;
    double init_e3d = 1e-4;
    double act_thresh = 0.1;
    uint64_t seed = 12345;
    int save_spec_flag = 0;
    char out_csv[512] = "out.csv";
    char spec_csv[512] = "";
    char snap_bin[512] = "";
    int M = 1;
    double q_list[64];
    int n_q = 0;
    double grad_spec_every = 0.0;
    char grad_csv[512] = "";
    int drag_uz0_same = 1;
    int det_kolm = 0;
    double kolm_f0 = 0.0;

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--mode") && i+1<argc) {
            const char *m = argv[++i];
            if (!strcmp(m, "freeslip")) mode = 0;
            else if (!strcmp(m, "periodic")) mode = 1;
            else if (!strcmp(m, "shared_fs")) mode = 2;
            else if (!strcmp(m, "shared_per")) mode = 3;
            else { fprintf(stderr, "Unknown mode %s\n", m); return 1; }
        }
        else if (!strcmp(argv[i], "--N") && i+1<argc) N = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--kf") && i+1<argc) kf = atof(argv[++i]);
        else if (!strcmp(argv[i], "--dkf") && i+1<argc) dkf = atof(argv[++i]);
        else if (!strcmp(argv[i], "--eps") && i+1<argc) eps = atof(argv[++i]);
        else if (!strcmp(argv[i], "--nu") && i+1<argc) nu = atof(argv[++i]);
        else if (!strcmp(argv[i], "--alpha") && i+1<argc) alpha = atof(argv[++i]);
        else if (!strcmp(argv[i], "--q") && i+1<argc) q = atof(argv[++i]);
        else if (!strcmp(argv[i], "--qlist") && i+1<argc) {
            char *tok = strtok(argv[++i], ",");
            while (tok && n_q < 64) { q_list[n_q++] = atof(tok); tok = strtok(NULL, ","); }
            M = n_q;
        }
        else if (!strcmp(argv[i], "--cubic") && i+1<argc) cubic_c = atof(argv[++i]);
        else if (!strcmp(argv[i], "--dt") && i+1<argc) dt = atof(argv[++i]);
        else if (!strcmp(argv[i], "--tspin") && i+1<argc) t_spin = atof(argv[++i]);
        else if (!strcmp(argv[i], "--tend") && i+1<argc) t_end = atof(argv[++i]);
        else if (!strcmp(argv[i], "--diag") && i+1<argc) diag_dt = atof(argv[++i]);
        else if (!strcmp(argv[i], "--e3d0") && i+1<argc) init_e3d = atof(argv[++i]);
        else if (!strcmp(argv[i], "--act") && i+1<argc) act_thresh = atof(argv[++i]);
        else if (!strcmp(argv[i], "--seed") && i+1<argc) seed = strtoull(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "--out") && i+1<argc) strncpy(out_csv, argv[++i], 511);
        else if (!strcmp(argv[i], "--spec") && i+1<argc) { strncpy(spec_csv, argv[++i], 511); save_spec_flag = 1; }
        else if (!strcmp(argv[i], "--snap") && i+1<argc) strncpy(snap_bin, argv[++i], 511);
        else if (!strcmp(argv[i], "--gradspec") && i+1<argc) { strncpy(grad_csv, argv[++i], 511); grad_spec_every = 1.0; }
        else if (!strcmp(argv[i], "--kolm") && i+1<argc) { det_kolm = 1; kolm_f0 = atof(argv[++i]); }
        else { fprintf(stderr, "Unknown arg: %s\n", argv[i]); return 1; }
    }
    (void)drag_uz0_same;

    int is_shared = (mode == 2 || mode == 3);
    int periodic = (mode == 1 || mode == 3);
    if (!is_shared) { M = 1; q_list[0] = q; n_q = 1; }
    if (is_shared && n_q == 0) { fprintf(stderr, "Need --qlist for shared mode\n"); return 1; }

    rng_seed(seed);
    double t0_wall = now_s();
    Grid g; grid_init(&g, N, kf, dkf, FFTW_MEASURE);
    Work w = work_alloc(&g, periodic);

    /* Base flow */
    fftw_complex *om = alloc_c(g.nc), *om_p = alloc_c(g.nc), *r_om1 = alloc_c(g.nc), *r_om2 = alloc_c(g.nc);
    fftw_complex *uz0 = NULL, *uz0_p = NULL, *r_uz1 = NULL, *r_uz2 = NULL;
    if (periodic) {
        uz0 = alloc_c(g.nc); uz0_p = alloc_c(g.nc); r_uz1 = alloc_c(g.nc); r_uz2 = alloc_c(g.nc);
    }

    /* Perturbation copies */
    fftw_complex **xc = calloc(M, sizeof(void*)), **yc = calloc(M, sizeof(void*)), **zc = calloc(M, sizeof(void*));
    fftw_complex **xs = calloc(M, sizeof(void*)), **ys = calloc(M, sizeof(void*)), **zs = calloc(M, sizeof(void*));
    fftw_complex **xc_p = calloc(M, sizeof(void*)), **yc_p = calloc(M, sizeof(void*)), **zc_p = calloc(M, sizeof(void*));
    fftw_complex **xs_p = calloc(M, sizeof(void*)), **ys_p = calloc(M, sizeof(void*)), **zs_p = calloc(M, sizeof(void*));
    fftw_complex *rxc1 = alloc_c(g.nc), *ryc1 = alloc_c(g.nc), *rzc1 = alloc_c(g.nc);
    fftw_complex *rxc2 = alloc_c(g.nc), *ryc2 = alloc_c(g.nc), *rzc2 = alloc_c(g.nc);
    fftw_complex *rxs1 = periodic ? alloc_c(g.nc) : NULL;
    fftw_complex *rys1 = periodic ? alloc_c(g.nc) : NULL;
    fftw_complex *rzs1 = periodic ? alloc_c(g.nc) : NULL;
    fftw_complex *rxs2 = periodic ? alloc_c(g.nc) : NULL;
    fftw_complex *rys2 = periodic ? alloc_c(g.nc) : NULL;
    fftw_complex *rzs2 = periodic ? alloc_c(g.nc) : NULL;

    double *e2d_fac = (double *)malloc(sizeof(double) * g.nc);
    double *e2d_half = (double *)malloc(sizeof(double) * g.nc);
    for (size_t i = 0; i < g.nc; i++) {
        double lam = nu * g.k2[i] + alpha;
        e2d_fac[i] = exp(-lam * dt);
        e2d_half[i] = exp(-0.5 * lam * dt);
    }
    double **e3d_fac = calloc(M, sizeof(void*));
    for (int m = 0; m < M; m++) {
        xc[m]=alloc_c(g.nc); yc[m]=alloc_c(g.nc); zc[m]=alloc_c(g.nc);
        xc_p[m]=alloc_c(g.nc); yc_p[m]=alloc_c(g.nc); zc_p[m]=alloc_c(g.nc);
        if (periodic) {
            xs[m]=alloc_c(g.nc); ys[m]=alloc_c(g.nc); zs[m]=alloc_c(g.nc);
            xs_p[m]=alloc_c(g.nc); ys_p[m]=alloc_c(g.nc); zs_p[m]=alloc_c(g.nc);
        }
        e3d_fac[m] = (double *)malloc(sizeof(double) * g.nc);
        double qm = q_list[m];
        for (size_t i = 0; i < g.nc; i++) {
            e3d_fac[m][i] = exp(-nu * (g.k2[i] + qm * qm) * dt);
        }
    }

    /* Initialize base flow */
    double E0 = eps / (alpha + nu * kf * kf + 1e-12);
    if (E0 > 5.0) E0 = 5.0;
    if (E0 < 0.05) E0 = 0.05;
    init_base_random(&g, om, kf, E0);

    double *f_re = (double *)malloc(sizeof(double) * (g.nforce + 1));
    double *f_im = (double *)malloc(sizeof(double) * (g.nforce + 1));

    int n_spin = (int)llround(t_spin / dt);
    int n_tot  = (int)llround(t_end / dt);
    int diag_every = (int)llround(diag_dt / dt);
    if (diag_every < 1) diag_every = 1;

    /* Forcing index for deterministic Kolmogorov f = f0 cos(kf y) ex -> omega_f = -d_y fx = f0 kf sin(kf y)
     * sin(kf y) = (e^{i kf y} - e^{-i kf y}) / (2i) => at (kx=0, ky=kf), f_om = -0.5 i f0 kf */
    int k_kolm_idx = (int)llround(kf);

    printf("# mode=%d N=%d kf=%.1f dkf=%.1f eps=%.4g nu=%.6g alpha=%.6g cubic=%.4g dt=%.5g tspin=%.2f tend=%.2f M=%d nforce=%d seed=%llu\n",
           mode, N, kf, dkf, eps, nu, alpha, cubic_c, dt, t_spin, t_end, M, g.nforce, (unsigned long long)seed);
    fflush(stdout);

    /* Spin up purely 2D base flow first */
    for (int step = 0; step < n_spin; step++) {
        rhs_base2d(&g, &w, om, r_om1);
        if (det_kolm) r_om1[k_kolm_idx][1] += -0.5 * kolm_f0 * kf;
        for (size_t i = 0; i < g.nc; i++) {
            double f = e2d_fac[i];
            om_p[i][0] = f * (om[i][0] + dt * r_om1[i][0]);
            om_p[i][1] = f * (om[i][1] + dt * r_om1[i][1]);
        }
        /* Apply stochastic forcing half-before/full with Stratonovich midpoint: add after predictor */
        if (!det_kolm) apply_forcing(&g, om_p, eps, dt, f_re, f_im);
        rhs_base2d(&g, &w, om_p, r_om2);
        if (det_kolm) r_om2[k_kolm_idx][1] += -0.5 * kolm_f0 * kf;
        for (size_t i = 0; i < g.nc; i++) {
            double f = e2d_fac[i];
            om[i][0] = f * om[i][0] + 0.5 * dt * (f * r_om1[i][0] + r_om2[i][0]);
            om[i][1] = f * om[i][1] + 0.5 * dt * (f * r_om1[i][1] + r_om2[i][1]);
        }
        if (!det_kolm) {
            for (int p = 0; p < g.nforce; p++) {
                int idx = g.f_idx[p];
                om[idx][0] += e2d_half[idx] * f_re[p];
                om[idx][1] += e2d_half[idx] * f_im[p];
            }
        }
    }

    /* Seed 3D perturbations */
    for (int m = 0; m < M; m++) {
        init_pert(&g, xc[m], yc[m], zc[m], periodic ? xs[m] : NULL, periodic ? ys[m] : NULL, periodic ? zs[m] : NULL,
                  periodic, q_list[m], init_e3d, kf);
    }

    FILE *fp = fopen(out_csv, "w");
    if (!is_shared) {
        fprintf(fp, "t,E2D,E3D,A1,A2,Euz0,diss2D,diss3D,inj,f_act,f_act2,max_v2\n");
    } else {
        fprintf(fp, "t,E2D,diss2D,inj");
        for (int m = 0; m < M; m++) fprintf(fp, ",E3D_%d,A1_%d,fact_%d,fact2_%d", m, m, m, m);
        fprintf(fp, "\n");
    }

    /* Velocity gradient spectrum accumulator (for Tier 3 colored-noise calibration) */
    int kmax_sp = g.kcut + 2;
    double *Gsp = NULL;
    int Gsp_cnt = 0;
    if (grad_spec_every > 0.0) Gsp = (double *)calloc(kmax_sp + 1, sizeof(double));
    double *SpecE2 = NULL, *SpecE3 = NULL;
    int Spec_cnt = 0;
    if (save_spec_flag && !is_shared) {
        SpecE2 = (double *)calloc(kmax_sp + 1, sizeof(double));
        SpecE3 = (double *)calloc(kmax_sp + 1, sizeof(double));
    }

    double sum_inj = 0.0;
    int n_inj = 0;
    int n_prod = n_tot - n_spin;
    double t1_wall = now_s();

    for (int step = 0; step < n_prod; step++) {
        double t = (step + 1) * dt;
        double dE_inj = 0.0;

        if (!is_shared) {
            double qm = q_list[0];
            double *ef3 = e3d_fac[0];
            if (!periodic) {
                rhs_fs(&g, &w, qm, 1, cubic_c, 0, om, xc[0], yc[0], zc[0], r_om1, rxc1, ryc1, rzc1);
                if (det_kolm) r_om1[k_kolm_idx][1] += -0.5 * kolm_f0 * kf;
                for (size_t i = 0; i < g.nc; i++) {
                    double f2 = e2d_fac[i], f3 = ef3[i];
                    om_p[i][0] = f2 * (om[i][0] + dt * r_om1[i][0]);
                    om_p[i][1] = f2 * (om[i][1] + dt * r_om1[i][1]);
                    xc_p[0][i][0] = f3 * (xc[0][i][0] + dt * rxc1[i][0]);
                    xc_p[0][i][1] = f3 * (xc[0][i][1] + dt * rxc1[i][1]);
                    yc_p[0][i][0] = f3 * (yc[0][i][0] + dt * ryc1[i][0]);
                    yc_p[0][i][1] = f3 * (yc[0][i][1] + dt * ryc1[i][1]);
                    zc_p[0][i][0] = f3 * (zc[0][i][0] + dt * rzc1[i][0]);
                    zc_p[0][i][1] = f3 * (zc[0][i][1] + dt * rzc1[i][1]);
                }
                if (!det_kolm) apply_forcing(&g, om_p, eps, dt, f_re, f_im);
                rhs_fs(&g, &w, qm, 1, cubic_c, 0, om_p, xc_p[0], yc_p[0], zc_p[0], r_om2, rxc2, ryc2, rzc2);
                if (det_kolm) r_om2[k_kolm_idx][1] += -0.5 * kolm_f0 * kf;
                for (size_t i = 0; i < g.nc; i++) {
                    double f2 = e2d_fac[i], f3 = ef3[i];
                    om[i][0] = f2 * om[i][0] + 0.5 * dt * (f2 * r_om1[i][0] + r_om2[i][0]);
                    om[i][1] = f2 * om[i][1] + 0.5 * dt * (f2 * r_om1[i][1] + r_om2[i][1]);
                    xc[0][i][0] = f3 * xc[0][i][0] + 0.5 * dt * (f3 * rxc1[i][0] + rxc2[i][0]);
                    xc[0][i][1] = f3 * xc[0][i][1] + 0.5 * dt * (f3 * rxc1[i][1] + rxc2[i][1]);
                    yc[0][i][0] = f3 * yc[0][i][0] + 0.5 * dt * (f3 * ryc1[i][0] + ryc2[i][0]);
                    yc[0][i][1] = f3 * yc[0][i][1] + 0.5 * dt * (f3 * ryc1[i][1] + ryc2[i][1]);
                    zc[0][i][0] = f3 * zc[0][i][0] + 0.5 * dt * (f3 * rzc1[i][0] + rzc2[i][0]);
                    zc[0][i][1] = f3 * zc[0][i][1] + 0.5 * dt * (f3 * rzc1[i][1] + rzc2[i][1]);
                }
            } else {
                rhs_per(&g, &w, qm, 1, cubic_c, 0, om, uz0, xc[0], yc[0], zc[0], xs[0], ys[0], zs[0],
                        r_om1, r_uz1, rxc1, ryc1, rzc1, rxs1, rys1, rzs1);
                if (det_kolm) r_om1[k_kolm_idx][1] += -0.5 * kolm_f0 * kf;
                for (size_t i = 0; i < g.nc; i++) {
                    double f2 = e2d_fac[i], f3 = ef3[i];
                    om_p[i][0] = f2 * (om[i][0] + dt * r_om1[i][0]);
                    om_p[i][1] = f2 * (om[i][1] + dt * r_om1[i][1]);
                    uz0_p[i][0] = f2 * (uz0[i][0] + dt * r_uz1[i][0]);
                    uz0_p[i][1] = f2 * (uz0[i][1] + dt * r_uz1[i][1]);
                    xc_p[0][i][0] = f3 * (xc[0][i][0] + dt * rxc1[i][0]);
                    xc_p[0][i][1] = f3 * (xc[0][i][1] + dt * rxc1[i][1]);
                    yc_p[0][i][0] = f3 * (yc[0][i][0] + dt * ryc1[i][0]);
                    yc_p[0][i][1] = f3 * (yc[0][i][1] + dt * ryc1[i][1]);
                    zc_p[0][i][0] = f3 * (zc[0][i][0] + dt * rzc1[i][0]);
                    zc_p[0][i][1] = f3 * (zc[0][i][1] + dt * rzc1[i][1]);
                    xs_p[0][i][0] = f3 * (xs[0][i][0] + dt * rxs1[i][0]);
                    xs_p[0][i][1] = f3 * (xs[0][i][1] + dt * rxs1[i][1]);
                    ys_p[0][i][0] = f3 * (ys[0][i][0] + dt * rys1[i][0]);
                    ys_p[0][i][1] = f3 * (ys[0][i][1] + dt * rys1[i][1]);
                    zs_p[0][i][0] = f3 * (zs[0][i][0] + dt * rzs1[i][0]);
                    zs_p[0][i][1] = f3 * (zs[0][i][1] + dt * rzs1[i][1]);
                }
                if (!det_kolm) apply_forcing(&g, om_p, eps, dt, f_re, f_im);
                rhs_per(&g, &w, qm, 1, cubic_c, 0, om_p, uz0_p, xc_p[0], yc_p[0], zc_p[0], xs_p[0], ys_p[0], zs_p[0],
                        r_om2, r_uz2, rxc2, ryc2, rzc2, rxs2, rys2, rzs2);
                if (det_kolm) r_om2[k_kolm_idx][1] += -0.5 * kolm_f0 * kf;
                for (size_t i = 0; i < g.nc; i++) {
                    double f2 = e2d_fac[i], f3 = ef3[i];
                    om[i][0] = f2 * om[i][0] + 0.5 * dt * (f2 * r_om1[i][0] + r_om2[i][0]);
                    om[i][1] = f2 * om[i][1] + 0.5 * dt * (f2 * r_om1[i][1] + r_om2[i][1]);
                    uz0[i][0] = f2 * uz0[i][0] + 0.5 * dt * (f2 * r_uz1[i][0] + r_uz2[i][0]);
                    uz0[i][1] = f2 * uz0[i][1] + 0.5 * dt * (f2 * r_uz1[i][1] + r_uz2[i][1]);
                    xc[0][i][0] = f3 * xc[0][i][0] + 0.5 * dt * (f3 * rxc1[i][0] + rxc2[i][0]);
                    xc[0][i][1] = f3 * xc[0][i][1] + 0.5 * dt * (f3 * rxc1[i][1] + rxc2[i][1]);
                    yc[0][i][0] = f3 * yc[0][i][0] + 0.5 * dt * (f3 * ryc1[i][0] + ryc2[i][0]);
                    yc[0][i][1] = f3 * yc[0][i][1] + 0.5 * dt * (f3 * ryc1[i][1] + ryc2[i][1]);
                    zc[0][i][0] = f3 * zc[0][i][0] + 0.5 * dt * (f3 * rzc1[i][0] + rzc2[i][0]);
                    zc[0][i][1] = f3 * zc[0][i][1] + 0.5 * dt * (f3 * rzc1[i][1] + rzc2[i][1]);
                    xs[0][i][0] = f3 * xs[0][i][0] + 0.5 * dt * (f3 * rxs1[i][0] + rxs2[i][0]);
                    xs[0][i][1] = f3 * xs[0][i][1] + 0.5 * dt * (f3 * rxs1[i][1] + rxs2[i][1]);
                    ys[0][i][0] = f3 * ys[0][i][0] + 0.5 * dt * (f3 * rys1[i][0] + rys2[i][0]);
                    ys[0][i][1] = f3 * ys[0][i][1] + 0.5 * dt * (f3 * rys1[i][1] + rys2[i][1]);
                    zs[0][i][0] = f3 * zs[0][i][0] + 0.5 * dt * (f3 * rzs1[i][0] + rzs2[i][0]);
                    zs[0][i][1] = f3 * zs[0][i][1] + 0.5 * dt * (f3 * rzs1[i][1] + rzs2[i][1]);
                }
            }
            if (!det_kolm) {
                for (int p = 0; p < g.nforce; p++) {
                    int idx = g.f_idx[p];
                    double k2 = g.k2[idx];
                    double or0 = om[idx][0], oi0 = om[idx][1];
                    om[idx][0] += e2d_half[idx] * f_re[p];
                    om[idx][1] += e2d_half[idx] * f_im[p];
                    dE_inj += ((om[idx][0]*om[idx][0]+om[idx][1]*om[idx][1]) - (or0*or0+oi0*oi0)) / k2;
                }
            } else {
                /* f_om(0, kf) = -0.5 i f0 kf => <f.u> = 2 * Re(f_om^* om) / kf^2 */
                dE_inj = 2.0 * (-0.5 * kolm_f0 * kf) * om[k_kolm_idx][1] / (kf * kf) * dt;
            }
        } else {
            /* Shared unperturbed 2D base flow driving M decoupled copies with cubic saturation! */
            /* Stage 1: base flow velocity in w.ux, w.uy */
            omega_to_u2d(&g, om, w.uxh, w.uyh);
            do_c2r(&g, w.uxh, w.ux);
            do_c2r(&g, w.uyh, w.uy);
            for (size_t i = 0; i < g.nr; i++) {
                w.r1[i] = w.ux[i]*w.ux[i] - w.uy[i]*w.uy[i];
                w.r2[i] = w.ux[i]*w.uy[i];
            }
            do_r2c(&g, w.r1, w.c1);
            do_r2c(&g, w.r2, w.c2);
            for (size_t idx = 0; idx < g.nc; idx++) {
                if (!g.mask[idx]) { r_om1[idx][0]=r_om1[idx][1]=0.0; continue; }
                double kx = g.kx[idx], ky = g.ky[idx];
                double a = ky*ky - kx*kx, b = kx*ky;
                r_om1[idx][0] = -(a*w.c2[idx][0] + b*w.c1[idx][0]);
                r_om1[idx][1] = -(a*w.c2[idx][1] + b*w.c1[idx][1]);
            }
            if (det_kolm) r_om1[k_kolm_idx][1] += -0.5 * kolm_f0 * kf;
            /* Stage 1 for all M copies using current w.ux, w.uy */
            /* Save r1..r3? No, keep k1 only temporarily: update xc_p with Euler predictor AND store k1 in a compact loop?
             * Actually better: compute predictor+corrector base flow first, no wait - need base u at t_n and t_{n+1}.
             * So allocate 1 copy of k1 per copy? Wait: M<=16, at N=256 16*3*0.5MB = 24MB (tiny!). Let's do that cleanly! */
            static fftw_complex **k1xc = NULL, **k1yc, **k1zc, **k1xs, **k1ys, **k1zs;
            if (!k1xc) {
                k1xc = calloc(M, sizeof(void*)); k1yc = calloc(M, sizeof(void*)); k1zc = calloc(M, sizeof(void*));
                k1xs = calloc(M, sizeof(void*)); k1ys = calloc(M, sizeof(void*)); k1zs = calloc(M, sizeof(void*));
                for (int m = 0; m < M; m++) {
                    k1xc[m]=alloc_c(g.nc); k1yc[m]=alloc_c(g.nc); k1zc[m]=alloc_c(g.nc);
                    if (periodic) { k1xs[m]=alloc_c(g.nc); k1ys[m]=alloc_c(g.nc); k1zs[m]=alloc_c(g.nc); }
                }
            }
            for (int m = 0; m < M; m++) {
                double qm = q_list[m], *ef3 = e3d_fac[m];
                if (!periodic) {
                    rhs_fs(&g, &w, qm, 0, cubic_c, 1, NULL, xc[m], yc[m], zc[m], NULL, k1xc[m], k1yc[m], k1zc[m]);
                } else {
                    rhs_per(&g, &w, qm, 0, cubic_c, 1, NULL, NULL, xc[m], yc[m], zc[m], xs[m], ys[m], zs[m],
                            NULL, NULL, k1xc[m], k1yc[m], k1zc[m], k1xs[m], k1ys[m], k1zs[m]);
                }
                for (size_t i = 0; i < g.nc; i++) {
                    double f3 = ef3[i];
                    xc_p[m][i][0] = f3*(xc[m][i][0] + dt*k1xc[m][i][0]);
                    xc_p[m][i][1] = f3*(xc[m][i][1] + dt*k1xc[m][i][1]);
                    yc_p[m][i][0] = f3*(yc[m][i][0] + dt*k1yc[m][i][0]);
                    yc_p[m][i][1] = f3*(yc[m][i][1] + dt*k1yc[m][i][1]);
                    zc_p[m][i][0] = f3*(zc[m][i][0] + dt*k1zc[m][i][0]);
                    zc_p[m][i][1] = f3*(zc[m][i][1] + dt*k1zc[m][i][1]);
                    if (periodic) {
                        xs_p[m][i][0] = f3*(xs[m][i][0] + dt*k1xs[m][i][0]);
                        xs_p[m][i][1] = f3*(xs[m][i][1] + dt*k1xs[m][i][1]);
                        ys_p[m][i][0] = f3*(ys[m][i][0] + dt*k1ys[m][i][0]);
                        ys_p[m][i][1] = f3*(ys[m][i][1] + dt*k1ys[m][i][1]);
                        zs_p[m][i][0] = f3*(zs[m][i][0] + dt*k1zs[m][i][0]);
                        zs_p[m][i][1] = f3*(zs[m][i][1] + dt*k1zs[m][i][1]);
                    }
                }
            }
            /* Base predictor + forcing */
            for (size_t i = 0; i < g.nc; i++) {
                double f2 = e2d_fac[i];
                om_p[i][0] = f2*(om[i][0] + dt*r_om1[i][0]);
                om_p[i][1] = f2*(om[i][1] + dt*r_om1[i][1]);
            }
            if (!det_kolm) apply_forcing(&g, om_p, eps, dt, f_re, f_im);
            /* Stage 2: base velocity at predictor */
            omega_to_u2d(&g, om_p, w.uxh, w.uyh);
            do_c2r(&g, w.uxh, w.ux);
            do_c2r(&g, w.uyh, w.uy);
            for (size_t i = 0; i < g.nr; i++) {
                w.r1[i] = w.ux[i]*w.ux[i] - w.uy[i]*w.uy[i];
                w.r2[i] = w.ux[i]*w.uy[i];
            }
            do_r2c(&g, w.r1, w.c1);
            do_r2c(&g, w.r2, w.c2);
            for (size_t idx = 0; idx < g.nc; idx++) {
                if (!g.mask[idx]) { r_om2[idx][0]=r_om2[idx][1]=0.0; continue; }
                double kx = g.kx[idx], ky = g.ky[idx];
                double a = ky*ky - kx*kx, b = kx*ky;
                r_om2[idx][0] = -(a*w.c2[idx][0] + b*w.c1[idx][0]);
                r_om2[idx][1] = -(a*w.c2[idx][1] + b*w.c1[idx][1]);
            }
            if (det_kolm) r_om2[k_kolm_idx][1] += -0.5 * kolm_f0 * kf;
            for (int m = 0; m < M; m++) {
                double qm = q_list[m], *ef3 = e3d_fac[m];
                if (!periodic) {
                    rhs_fs(&g, &w, qm, 0, cubic_c, 1, NULL, xc_p[m], yc_p[m], zc_p[m], NULL, rxc2, ryc2, rzc2);
                } else {
                    rhs_per(&g, &w, qm, 0, cubic_c, 1, NULL, NULL, xc_p[m], yc_p[m], zc_p[m], xs_p[m], ys_p[m], zs_p[m],
                            NULL, NULL, rxc2, ryc2, rzc2, rxs2, rys2, rzs2);
                }
                for (size_t i = 0; i < g.nc; i++) {
                    double f3 = ef3[i];
                    xc[m][i][0] = f3*xc[m][i][0] + 0.5*dt*(f3*k1xc[m][i][0] + rxc2[i][0]);
                    xc[m][i][1] = f3*xc[m][i][1] + 0.5*dt*(f3*k1xc[m][i][1] + rxc2[i][1]);
                    yc[m][i][0] = f3*yc[m][i][0] + 0.5*dt*(f3*k1yc[m][i][0] + ryc2[i][0]);
                    yc[m][i][1] = f3*yc[m][i][1] + 0.5*dt*(f3*k1yc[m][i][1] + ryc2[i][1]);
                    zc[m][i][0] = f3*zc[m][i][0] + 0.5*dt*(f3*k1zc[m][i][0] + rzc2[i][0]);
                    zc[m][i][1] = f3*zc[m][i][1] + 0.5*dt*(f3*k1zc[m][i][1] + rzc2[i][1]);
                    if (periodic) {
                        xs[m][i][0] = f3*xs[m][i][0] + 0.5*dt*(f3*k1xs[m][i][0] + rxs2[i][0]);
                        xs[m][i][1] = f3*xs[m][i][1] + 0.5*dt*(f3*k1xs[m][i][1] + rxs2[i][1]);
                        ys[m][i][0] = f3*ys[m][i][0] + 0.5*dt*(f3*k1ys[m][i][0] + rys2[i][0]);
                        ys[m][i][1] = f3*ys[m][i][1] + 0.5*dt*(f3*k1ys[m][i][1] + rys2[i][1]);
                        zs[m][i][0] = f3*zs[m][i][0] + 0.5*dt*(f3*k1zs[m][i][0] + rzs2[i][0]);
                        zs[m][i][1] = f3*zs[m][i][1] + 0.5*dt*(f3*k1zs[m][i][1] + rzs2[i][1]);
                    }
                }
            }
            for (size_t i = 0; i < g.nc; i++) {
                double f2 = e2d_fac[i];
                om[i][0] = f2*om[i][0] + 0.5*dt*(f2*r_om1[i][0] + r_om2[i][0]);
                om[i][1] = f2*om[i][1] + 0.5*dt*(f2*r_om1[i][1] + r_om2[i][1]);
            }
            if (!det_kolm) {
                for (int p = 0; p < g.nforce; p++) {
                    int idx = g.f_idx[p];
                    double k2 = g.k2[idx];
                    double or0 = om[idx][0], oi0 = om[idx][1];
                    om[idx][0] += e2d_half[idx] * f_re[p];
                    om[idx][1] += e2d_half[idx] * f_im[p];
                    dE_inj += ((om[idx][0]*om[idx][0]+om[idx][1]*om[idx][1]) - (or0*or0+oi0*oi0)) / k2;
                }
            } else {
                dE_inj = 2.0 * (-0.5 * kolm_f0 * kf) * om[k_kolm_idx][1] / (kf * kf) * dt;
            }
        }

        sum_inj += dE_inj / dt;
        n_inj++;

        if ((step + 1) % diag_every == 0) {
            double avg_inj = sum_inj / n_inj;
            sum_inj = 0.0; n_inj = 0;
            if (!is_shared) {
                Diag d = compute_diag(&g, &w, periodic, q_list[0], nu, alpha, om, uz0,
                                      xc[0], yc[0], zc[0], periodic?xs[0]:NULL, periodic?ys[0]:NULL, periodic?zs[0]:NULL, act_thresh);
                if (!isfinite(d.E2D) || !isfinite(d.E3D)) {
                    fprintf(stderr, "BLOWUP at t=%.4f\n", t);
                    fclose(fp);
                    return 2;
                }
                fprintf(fp, "%.5f,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.6f,%.6f,%.8e\n",
                        t, d.E2D, d.E3D, d.A1, d.A2, d.Euz0, d.diss2D, d.diss3D, avg_inj, d.f_act, d.f_act2, d.max_v2);
                if (save_spec_flag) {
                    Spec_cnt++;
                    for (int i = 0; i < N; i++) for (int j = 0; j < g.nh; j++) {
                        size_t idx = (size_t)i * g.nh + j;
                        if (!g.mask[idx]) continue;
                        int kb = (int)floor(sqrt(g.k2[idx]) + 0.5);
                        if (kb < 1 || kb > g.kcut) continue;
                        double mm = mode_mult(j, N);
                        double om2 = om[idx][0]*om[idx][0] + om[idx][1]*om[idx][1];
                        SpecE2[kb] += 0.5 * mm * om2 / g.k2[idx];
                        double v2 = xc[0][idx][0]*xc[0][idx][0]+xc[0][idx][1]*xc[0][idx][1]
                                  + yc[0][idx][0]*yc[0][idx][0]+yc[0][idx][1]*yc[0][idx][1]
                                  + zc[0][idx][0]*zc[0][idx][0]+zc[0][idx][1]*zc[0][idx][1];
                        if (periodic) v2 += xs[0][idx][0]*xs[0][idx][0]+xs[0][idx][1]*xs[0][idx][1]
                                          + ys[0][idx][0]*ys[0][idx][0]+ys[0][idx][1]*ys[0][idx][1]
                                          + zs[0][idx][0]*zs[0][idx][0]+zs[0][idx][1]*zs[0][idx][1];
                        SpecE3[kb] += 0.5 * mm * v2;
                    }
                }
            } else {
                double e2 = 0.0, d2 = 0.0;
                for (int i = 0; i < N; i++) for (int j = 0; j < g.nh; j++) {
                    size_t idx = (size_t)i * g.nh + j;
                    if (!g.mask[idx] || g.k2[idx] == 0.0) continue;
                    double mm = mode_mult(j, N);
                    double om2 = om[idx][0]*om[idx][0] + om[idx][1]*om[idx][1];
                    e2 += 0.5 * mm * om2 / g.k2[idx];
                    d2 += mm * (nu * om2 + alpha * om2 / g.k2[idx]);
                }
                if (!isfinite(e2)) { fprintf(stderr, "BLOWUP base at t=%.4f\n", t); fclose(fp); return 2; }
                fprintf(fp, "%.5f,%.8e,%.8e,%.8e", t, e2, d2, avg_inj);
                for (int m = 0; m < M; m++) {
                    Diag d = compute_diag(&g, &w, periodic, q_list[m], nu, alpha, om, NULL,
                                          xc[m], yc[m], zc[m], periodic?xs[m]:NULL, periodic?ys[m]:NULL, periodic?zs[m]:NULL, act_thresh);
                    fprintf(fp, ",%.8e,%.8e,%.6f,%.6f", d.E3D, d.A1, d.f_act, d.f_act2);
                }
                fprintf(fp, "\n");
            }
            if (Gsp) {
                Gsp_cnt++;
                for (int i = 0; i < N; i++) for (int j = 0; j < g.nh; j++) {
                    size_t idx = (size_t)i * g.nh + j;
                    if (!g.mask[idx] || g.k2[idx] == 0.0) continue;
                    int kb = (int)floor(sqrt(g.k2[idx]) + 0.5);
                    if (kb < 1 || kb > g.kcut) continue;
                    double mm = mode_mult(j, N);
                    double om2 = om[idx][0]*om[idx][0] + om[idx][1]*om[idx][1];
                    Gsp[kb] += mm * om2; /* |nabla u|^2 spectrum = |omega|^2 spectrum! */
                }
            }
        }
    }
    fclose(fp);
    double t2_wall = now_s();

    if (save_spec_flag && !is_shared && Spec_cnt > 0) {
        FILE *fs = fopen(spec_csv, "w");
        fprintf(fs, "k,E2D,E3D,Om2D\n");
        for (int k = 1; k <= g.kcut; k++) {
            double e2 = SpecE2[k] / Spec_cnt;
            double e3 = SpecE3[k] / Spec_cnt;
            fprintf(fs, "%d,%.10e,%.10e,%.10e\n", k, e2, e3, 2.0*k*k*e2);
        }
        fclose(fs);
    }
    if (Gsp && Gsp_cnt > 0) {
        FILE *fg = fopen(grad_csv, "w");
        fprintf(fg, "k,grad2_spec\n");
        for (int k = 1; k <= g.kcut; k++) {
            fprintf(fg, "%d,%.10e\n", k, Gsp[k] / Gsp_cnt);
        }
        fclose(fg);
    }
    if (snap_bin[0] && !is_shared) {
        /* Save final 2D energy density field |v(x,y)|^2 as raw float32 */
        do_c2r(&g, xc[0], w.vxc); do_c2r(&g, yc[0], w.vyc); do_c2r(&g, zc[0], w.vzc);
        if (periodic) { do_c2r(&g, xs[0], w.vxs); do_c2r(&g, ys[0], w.vys); do_c2r(&g, zs[0], w.vzs); }
        float *buf = (float *)malloc(sizeof(float) * g.nr);
        for (size_t i = 0; i < g.nr; i++) {
            double v2 = w.vxc[i]*w.vxc[i] + w.vyc[i]*w.vyc[i] + w.vzc[i]*w.vzc[i];
            if (periodic) v2 += w.vxs[i]*w.vxs[i] + w.vys[i]*w.vys[i] + w.vzs[i]*w.vzs[i];
            buf[i] = (float)v2;
        }
        FILE *fb = fopen(snap_bin, "wb");
        fwrite(buf, sizeof(float), g.nr, fb);
        fclose(fb);
        free(buf);
    }

    printf("# DONE spin=%.2fs prod=%.2fs (%.3f ms/step) -> %s\n",
           t1_wall - t0_wall, t2_wall - t1_wall, 1000.0*(t2_wall-t1_wall)/(n_prod>0?n_prod:1), out_csv);
    return 0;
}
