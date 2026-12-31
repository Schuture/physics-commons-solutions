/*
 * anematic_sim.c
 * 2D incompressible overdamped active nematic pseudospectral solver with linear
 * substrate friction (-xi * u), exact algebraic screened-Stokes inversion, and
 * exact transverse-stress spectral decomposition.
 *
 * Supports:
 *   --model qtensor : Full 2D Beris-Edwards Q-tensor (defect-laden)
 *   --model angle   : Constant-order S=1 director angle theta (defect-free, lambda_fa=0)
 *
 * Units:
 *   Default nondimensionalization: K = 1, |zeta| = 1 => active length l_a = sqrt(K/|zeta|) = 1,
 *   eta = 1 => active time tau_a = eta/|zeta| = 1, friction xi = eta / lambda^2.
 *
 * Compile:
 *   gcc -O3 -march=native anematic_sim.c /usr/lib/x86_64-linux-gnu/libfftw3.so.3 -lm -o anematic_sim
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef double fftw_complex[2];
typedef struct fftw_plan_s *fftw_plan;
#define FFTW_ESTIMATE (1U << 6)
#define FFTW_MEASURE  0U

extern fftw_plan fftw_plan_dft_r2c_2d(int n0, int n1, double *in, fftw_complex *out, unsigned flags);
extern fftw_plan fftw_plan_dft_c2r_2d(int n0, int n1, fftw_complex *in, double *out, unsigned flags);
extern void fftw_execute_dft_r2c(const fftw_plan p, double *in, fftw_complex *out);
extern void fftw_execute_dft_c2r(const fftw_plan p, fftw_complex *in, double *out);
extern void fftw_destroy_plan(fftw_plan p);
extern void *fftw_malloc(size_t n);
extern void fftw_free(void *p);

/* Simple deterministic xorshift64* RNG */
static uint64_t rng_state = 88172645463325252ULL;
static double rand_uniform(void) {
    uint64_t x = rng_state;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    rng_state = x;
    return (double)((x * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0);
}

typedef struct {
    int N;
    double L;
    double eta;
    double xi;       /* friction coefficient: xi = eta / lambda^2 (0 for wet) */
    double K;
    double zeta;     /* > 0 extensile */
    double gamma;    /* rotational viscosity (matches Alert eq. 6: d_t theta = K/gamma lap theta) */
    double C;        /* bulk Landau-de Gennes coeff: l_n = sqrt(K/(4C)) */
    double lfa;      /* flow-alignment parameter (+0.7 rod-like, 0 corotational) */
    double dt;
    double t_burn;
    double t_total;
    double t_samp;
    int passive;     /* 1 = include full passive stress, 0 = active stress only */
    int model;       /* 0 = qtensor, 1 = angle */
    int init_mode;   /* 0 = random, 1 = linear_bend, 2 = linear_splay, 3 = passive_decay */
    int n_blocks;
    int seed;
    double init_amp;
    int linear_mode; /* wavenumber integer m for linear test */
    char out_prefix[512];
} Params;

typedef struct {
    int N, Nc, N2, Nk;
    double invN2, dq, kmax2;
    double *qx, *qy, *q2, *qmag, *mult;
    unsigned char *mask;

    fftw_plan p_r2c, p_c2r;

    /* Scratch real & complex buffers */
    double *r_tmp1, *r_tmp2;
    fftw_complex *c_tmp1, *c_tmp2;

    /* Fields in real space */
    double *Q1, *Q2, *dQ1x, *dQ1y, *dQ2x, *dQ2y, *lapQ1, *lapQ2;
    double *H1, *H2;
    double *s1p, *s2p, *sap;
    double *ux, *uy, *om, *D1, *D2;
    double *N1, *N2r;

    /* Fourier buffers */
    fftw_complex *s1p_h, *s2p_h, *sap_h;
    fftw_complex *Sig_tot, *Sig_act, *Sig_pass, *Sig_par;
    fftw_complex *u_perp;
    fftw_complex *c_work;

    /* For angle model */
    double *th, *dthx, *dthy, *lapth;
    fftw_complex *s1a_h, *s2a_h;
} Work;

static void init_work(Work *w, const Params *p) {
    int N = p->N;
    int Nc = N / 2 + 1;
    w->N = N;
    w->Nc = Nc;
    w->N2 = N * N;
    w->Nk = N * Nc;
    w->invN2 = 1.0 / (double)(w->N2);
    w->dq = 2.0 * M_PI / p->L;
    /* Circular 2/3 dealiasing cutoff */
    double kcut = w->dq * ((double)N / 3.0);
    w->kmax2 = kcut * kcut;

    w->qx = (double*)malloc(sizeof(double) * w->Nk);
    w->qy = (double*)malloc(sizeof(double) * w->Nk);
    w->q2 = (double*)malloc(sizeof(double) * w->Nk);
    w->qmag = (double*)malloc(sizeof(double) * w->Nk);
    w->mult = (double*)malloc(sizeof(double) * w->Nk);
    w->mask = (unsigned char*)malloc(w->Nk);

    for (int i = 0; i < N; i++) {
        int ix = (i <= N / 2) ? i : (i - N);
        double kx = ix * w->dq;
        for (int j = 0; j < Nc; j++) {
            int idx = i * Nc + j;
            double ky = j * w->dq;
            double kk = kx * kx + ky * ky;
            w->qx[idx] = kx;
            w->qy[idx] = ky;
            w->q2[idx] = kk;
            w->qmag[idx] = sqrt(kk);
            w->mult[idx] = (j == 0 || (N % 2 == 0 && j == N / 2)) ? 1.0 : 2.0;
            w->mask[idx] = (kk <= w->kmax2) ? 1 : 0;
        }
    }

    size_t rsz = sizeof(double) * w->N2;
    size_t csz = sizeof(fftw_complex) * w->Nk;

    w->r_tmp1 = (double*)fftw_malloc(rsz);
    w->r_tmp2 = (double*)fftw_malloc(rsz);
    w->c_tmp1 = (fftw_complex*)fftw_malloc(csz);
    w->c_tmp2 = (fftw_complex*)fftw_malloc(csz);

    w->p_r2c = fftw_plan_dft_r2c_2d(N, N, w->r_tmp1, w->c_tmp1, FFTW_MEASURE);
    w->p_c2r = fftw_plan_dft_c2r_2d(N, N, w->c_tmp1, w->r_tmp1, FFTW_MEASURE);

    w->Q1 = (double*)fftw_malloc(rsz);
    w->Q2 = (double*)fftw_malloc(rsz);
    w->dQ1x = (double*)fftw_malloc(rsz);
    w->dQ1y = (double*)fftw_malloc(rsz);
    w->dQ2x = (double*)fftw_malloc(rsz);
    w->dQ2y = (double*)fftw_malloc(rsz);
    w->lapQ1 = (double*)fftw_malloc(rsz);
    w->lapQ2 = (double*)fftw_malloc(rsz);
    w->H1 = (double*)fftw_malloc(rsz);
    w->H2 = (double*)fftw_malloc(rsz);
    w->s1p = (double*)fftw_malloc(rsz);
    w->s2p = (double*)fftw_malloc(rsz);
    w->sap = (double*)fftw_malloc(rsz);
    w->ux = (double*)fftw_malloc(rsz);
    w->uy = (double*)fftw_malloc(rsz);
    w->om = (double*)fftw_malloc(rsz);
    w->D1 = (double*)fftw_malloc(rsz);
    w->D2 = (double*)fftw_malloc(rsz);
    w->N1 = (double*)fftw_malloc(rsz);
    w->N2r = (double*)fftw_malloc(rsz);

    w->s1p_h = (fftw_complex*)fftw_malloc(csz);
    w->s2p_h = (fftw_complex*)fftw_malloc(csz);
    w->sap_h = (fftw_complex*)fftw_malloc(csz);
    w->Sig_tot = (fftw_complex*)fftw_malloc(csz);
    w->Sig_act = (fftw_complex*)fftw_malloc(csz);
    w->Sig_pass = (fftw_complex*)fftw_malloc(csz);
    w->Sig_par = (fftw_complex*)fftw_malloc(csz);
    w->u_perp = (fftw_complex*)fftw_malloc(csz);
    w->c_work = (fftw_complex*)fftw_malloc(csz);

    w->th = (double*)fftw_malloc(rsz);
    w->dthx = (double*)fftw_malloc(rsz);
    w->dthy = (double*)fftw_malloc(rsz);
    w->lapth = (double*)fftw_malloc(rsz);
    w->s1a_h = (fftw_complex*)fftw_malloc(csz);
    w->s2a_h = (fftw_complex*)fftw_malloc(csz);
}

static void free_work(Work *w) {
    fftw_destroy_plan(w->p_r2c);
    fftw_destroy_plan(w->p_c2r);
    free(w->qx); free(w->qy); free(w->q2); free(w->qmag); free(w->mult); free(w->mask);
    fftw_free(w->r_tmp1); fftw_free(w->r_tmp2); fftw_free(w->c_tmp1); fftw_free(w->c_tmp2);
    fftw_free(w->Q1); fftw_free(w->Q2);
    fftw_free(w->dQ1x); fftw_free(w->dQ1y); fftw_free(w->dQ2x); fftw_free(w->dQ2y);
    fftw_free(w->lapQ1); fftw_free(w->lapQ2);
    fftw_free(w->H1); fftw_free(w->H2);
    fftw_free(w->s1p); fftw_free(w->s2p); fftw_free(w->sap);
    fftw_free(w->ux); fftw_free(w->uy); fftw_free(w->om); fftw_free(w->D1); fftw_free(w->D2);
    fftw_free(w->N1); fftw_free(w->N2r);
    fftw_free(w->s1p_h); fftw_free(w->s2p_h); fftw_free(w->sap_h);
    fftw_free(w->Sig_tot); fftw_free(w->Sig_act); fftw_free(w->Sig_pass); fftw_free(w->Sig_par);
    fftw_free(w->u_perp); fftw_free(w->c_work);
    fftw_free(w->th); fftw_free(w->dthx); fftw_free(w->dthy); fftw_free(w->lapth);
    fftw_free(w->s1a_h); fftw_free(w->s2a_h);
}

static inline void fft_r2c_norm(Work *w, double *in, fftw_complex *out, int dealias) {
    fftw_execute_dft_r2c(w->p_r2c, in, out);
    double inv = w->invN2;
    int Nk = w->Nk;
    if (dealias) {
        for (int k = 0; k < Nk; k++) {
            double f = w->mask[k] ? inv : 0.0;
            out[k][0] *= f;
            out[k][1] *= f;
        }
    } else {
        for (int k = 0; k < Nk; k++) {
            out[k][0] *= inv;
            out[k][1] *= inv;
        }
    }
}

/* Note: c2r destroys input in FFTW, so copy into c_work first */
static inline void fft_c2r_safe(Work *w, const fftw_complex *in, double *out) {
    memcpy(w->c_work, in, sizeof(fftw_complex) * w->Nk);
    fftw_execute_dft_c2r(w->p_c2r, w->c_work, out);
}

static inline void fft_c2r_deriv(Work *w, const fftw_complex *in, const double *kv, double *out) {
    int Nk = w->Nk;
    for (int k = 0; k < Nk; k++) {
        double kk = kv[k];
        w->c_work[k][0] = -kk * in[k][1];
        w->c_work[k][1] =  kk * in[k][0];
    }
    fftw_execute_dft_c2r(w->p_c2r, w->c_work, out);
}

static inline void fft_c2r_lap(Work *w, const fftw_complex *in, double *out) {
    int Nk = w->Nk;
    for (int k = 0; k < Nk; k++) {
        double mq2 = -w->q2[k];
        w->c_work[k][0] = mq2 * in[k][0];
        w->c_work[k][1] = mq2 * in[k][1];
    }
    fftw_execute_dft_c2r(w->p_c2r, w->c_work, out);
}

/* Evaluate velocity + nonlinear RHS for Q-tensor model */
static void compute_rhs_q(Work *w, const Params *p,
                          const fftw_complex *Q1h, const fftw_complex *Q2h,
                          fftw_complex *N1h, fftw_complex *N2h) {
    int N2 = w->N2, Nk = w->Nk;
    /* 1. Real-space Q, grad Q, lap Q */
    fft_c2r_safe(w, Q1h, w->Q1);
    fft_c2r_safe(w, Q2h, w->Q2);
    fft_c2r_deriv(w, Q1h, w->qx, w->dQ1x);
    fft_c2r_deriv(w, Q1h, w->qy, w->dQ1y);
    fft_c2r_deriv(w, Q2h, w->qx, w->dQ2x);
    fft_c2r_deriv(w, Q2h, w->qy, w->dQ2y);
    fft_c2r_lap(w, Q1h, w->lapQ1);
    fft_c2r_lap(w, Q2h, w->lapQ2);

    /* 2. Molecular field H and passive stresses */
    double C2 = 2.0 * p->C;
    double Khalf = 0.5 * p->K;
    double K = p->K;
    double lfa = p->lfa;

    for (int i = 0; i < N2; i++) {
        double q1 = w->Q1[i], q2 = w->Q2[i];
        double S2 = 4.0 * (q1 * q1 + q2 * q2);
        double h1 = C2 * (1.0 - S2) * q1 + Khalf * w->lapQ1[i];
        double h2 = C2 * (1.0 - S2) * q2 + Khalf * w->lapQ2[i];
        w->H1[i] = h1;
        w->H2[i] = h2;

        if (p->passive) {
            double gx1 = w->dQ1x[i], gy1 = w->dQ1y[i];
            double gx2 = w->dQ2x[i], gy2 = w->dQ2y[i];
            double s1E = -0.5 * K * (gx1 * gx1 + gx2 * gx2 - gy1 * gy1 - gy2 * gy2);
            double s2E = -K * (gx1 * gy1 + gx2 * gy2);
            double hpar = h1 * q1 + h2 * q2;
            double s1v = -lfa * (h1 - 4.0 * hpar * q1);
            double s2v = -lfa * (h2 - 4.0 * hpar * q2);
            w->s1p[i] = s1E + s1v;
            w->s2p[i] = s2E + s2v;
            w->sap[i] = 2.0 * (h1 * q2 - h2 * q1);
        }
    }

    if (p->passive) {
        fft_r2c_norm(w, w->s1p, w->s1p_h, 1);
        fft_r2c_norm(w, w->s2p, w->s2p_h, 1);
        fft_r2c_norm(w, w->sap, w->sap_h, 1);
    } else {
        memset(w->s1p_h, 0, sizeof(fftw_complex) * Nk);
        memset(w->s2p_h, 0, sizeof(fftw_complex) * Nk);
        memset(w->sap_h, 0, sizeof(fftw_complex) * Nk);
    }

    /* 3. Exact screened-Stokes inversion in Fourier space */
    double eta = p->eta, xi = p->xi, mzeta = -p->zeta;
    w->Sig_act[0][0] = w->Sig_act[0][1] = 0.0;
    w->Sig_pass[0][0] = w->Sig_pass[0][1] = 0.0;
    w->Sig_tot[0][0] = w->Sig_tot[0][1] = 0.0;
    w->Sig_par[0][0] = w->Sig_par[0][1] = 0.0;
    w->u_perp[0][0] = w->u_perp[0][1] = 0.0;

    for (int k = 1; k < Nk; k++) {
        if (!w->mask[k]) {
            w->Sig_act[k][0] = w->Sig_act[k][1] = 0.0;
            w->Sig_pass[k][0] = w->Sig_pass[k][1] = 0.0;
            w->Sig_tot[k][0] = w->Sig_tot[k][1] = 0.0;
            w->Sig_par[k][0] = w->Sig_par[k][1] = 0.0;
            w->u_perp[k][0] = w->u_perp[k][1] = 0.0;
            continue;
        }
        double kx = w->qx[k], ky = w->qy[k], kk = w->q2[k], km = w->qmag[k];
        double invk2 = 1.0 / kk;
        double c1 = -2.0 * kx * ky * invk2;
        double c2 = (kx * kx - ky * ky) * invk2;

        double s1a_r = mzeta * Q1h[k][0], s1a_i = mzeta * Q1h[k][1];
        double s2a_r = mzeta * Q2h[k][0], s2a_i = mzeta * Q2h[k][1];
        double siga_r = c1 * s1a_r + c2 * s2a_r;
        double siga_i = c1 * s1a_i + c2 * s2a_i;
        /* Longitudinal (pressure-absorbed / splay-like) active stress component */
        double spar_r = c2 * s1a_r - c1 * s2a_r;
        double spar_i = c2 * s1a_i - c1 * s2a_i;

        double sigp_r = c1 * w->s1p_h[k][0] + c2 * w->s2p_h[k][0] + w->sap_h[k][0];
        double sigp_i = c1 * w->s1p_h[k][1] + c2 * w->s2p_h[k][1] + w->sap_h[k][1];

        double sigt_r = siga_r + sigp_r;
        double sigt_i = siga_i + sigp_i;

        w->Sig_act[k][0] = siga_r;   w->Sig_act[k][1] = siga_i;
        w->Sig_pass[k][0] = sigp_r;  w->Sig_pass[k][1] = sigp_i;
        w->Sig_tot[k][0] = sigt_r;   w->Sig_tot[k][1] = sigt_i;
        w->Sig_par[k][0] = spar_r;   w->Sig_par[k][1] = spar_i;

        double prop = km / (eta * kk + xi);
        /* u_perp = i * prop * Sig_tot */
        w->u_perp[k][0] = -prop * sigt_i;
        w->u_perp[k][1] =  prop * sigt_r;
    }

    /* 4. Transform u_x, u_y, omega, D1, D2 to real space */
    /* u_x = -(ky/k) * u_perp */
    w->c_work[0][0] = w->c_work[0][1] = 0.0;
    for (int k = 1; k < Nk; k++) {
        double f = w->mask[k] ? (-w->qy[k] / w->qmag[k]) : 0.0;
        w->c_work[k][0] = f * w->u_perp[k][0];
        w->c_work[k][1] = f * w->u_perp[k][1];
    }
    fftw_execute_dft_c2r(w->p_c2r, w->c_work, w->ux);

    /* u_y = (kx/k) * u_perp */
    w->c_work[0][0] = w->c_work[0][1] = 0.0;
    for (int k = 1; k < Nk; k++) {
        double f = w->mask[k] ? (w->qx[k] / w->qmag[k]) : 0.0;
        w->c_work[k][0] = f * w->u_perp[k][0];
        w->c_work[k][1] = f * w->u_perp[k][1];
    }
    fftw_execute_dft_c2r(w->p_c2r, w->c_work, w->uy);

    /* omega = i * k * u_perp */
    w->c_work[0][0] = w->c_work[0][1] = 0.0;
    for (int k = 1; k < Nk; k++) {
        double km = w->mask[k] ? w->qmag[k] : 0.0;
        w->c_work[k][0] = -km * w->u_perp[k][1];
        w->c_work[k][1] =  km * w->u_perp[k][0];
    }
    fftw_execute_dft_c2r(w->p_c2r, w->c_work, w->om);

    /* D1 = -i * (kx*ky/k) * u_perp */
    w->c_work[0][0] = w->c_work[0][1] = 0.0;
    for (int k = 1; k < Nk; k++) {
        double f = w->mask[k] ? (-w->qx[k] * w->qy[k] / w->qmag[k]) : 0.0;
        w->c_work[k][0] = -f * w->u_perp[k][1];
        w->c_work[k][1] =  f * w->u_perp[k][0];
    }
    fftw_execute_dft_c2r(w->p_c2r, w->c_work, w->D1);

    /* D2 = (i/2) * ((kx^2 - ky^2)/k) * u_perp */
    w->c_work[0][0] = w->c_work[0][1] = 0.0;
    for (int k = 1; k < Nk; k++) {
        double f = w->mask[k] ? (0.5 * (w->qx[k] * w->qx[k] - w->qy[k] * w->qy[k]) / w->qmag[k]) : 0.0;
        w->c_work[k][0] = -f * w->u_perp[k][1];
        w->c_work[k][1] =  f * w->u_perp[k][0];
    }
    fftw_execute_dft_c2r(w->p_c2r, w->c_work, w->D2);

    /* 5. Nonlinear RHS of Beris-Edwards equation (diffusive K/gamma*lap Q handled by ETD) */
    double bulk_fac = 4.0 * p->C / p->gamma;
    for (int i = 0; i < N2; i++) {
        double q1 = w->Q1[i], q2 = w->Q2[i];
        double S2 = 4.0 * (q1 * q1 + q2 * q2);
        double ux = w->ux[i], uy = w->uy[i], om = w->om[i];
        double d1 = w->D1[i], d2 = w->D2[i];
        double qd = q1 * d1 + q2 * d2;

        w->N1[i]  = -(ux * w->dQ1x[i] + uy * w->dQ1y[i]) - om * q2
                    + lfa * (d1 - 4.0 * q1 * qd) + bulk_fac * (1.0 - S2) * q1;
        w->N2r[i] = -(ux * w->dQ2x[i] + uy * w->dQ2y[i]) + om * q1
                    + lfa * (d2 - 4.0 * q2 * qd) + bulk_fac * (1.0 - S2) * q2;
    }

    fft_r2c_norm(w, w->N1, N1h, 1);
    fft_r2c_norm(w, w->N2r, N2h, 1);
    if (p->passive) {
        double fl_max = 1.0 + fabs(p->lfa);
        double beta_s = p->K * fl_max * fl_max / (4.0 * p->eta);
        for (int k = 0; k < Nk; k++) {
            if (!w->mask[k]) continue;
            double bq2 = beta_s * w->q2[k];
            N1h[k][0] += bq2 * Q1h[k][0];
            N1h[k][1] += bq2 * Q1h[k][1];
            N2h[k][0] += bq2 * Q2h[k][0];
            N2h[k][1] += bq2 * Q2h[k][1];
        }
    }
}

/* Evaluate velocity + nonlinear RHS for defect-free S=1 angle model (lambda_fa = 0) */
static void compute_rhs_angle(Work *w, const Params *p,
                              const fftw_complex *th_h, fftw_complex *Nth_h) {
    int N2 = w->N2, Nk = w->Nk;
    fft_c2r_safe(w, th_h, w->th);
    fft_c2r_deriv(w, th_h, w->qx, w->dthx);
    fft_c2r_deriv(w, th_h, w->qy, w->dthy);
    fft_c2r_lap(w, th_h, w->lapth);

    double K = p->K, mzeta = -p->zeta;
    for (int i = 0; i < N2; i++) {
        double t2 = 2.0 * w->th[i];
        double q1 = 0.5 * cos(t2), q2 = 0.5 * sin(t2);
        w->Q1[i] = q1;
        w->Q2[i] = q2;
        w->N1[i] = mzeta * q1;
        w->N2r[i] = mzeta * q2;
        if (p->passive) {
            double gx = w->dthx[i], gy = w->dthy[i];
            w->s1p[i] = -0.5 * K * (gx * gx - gy * gy);
            w->s2p[i] = -K * gx * gy;
            w->sap[i] = -0.5 * K * w->lapth[i];
        }
    }
    fft_r2c_norm(w, w->N1, w->s1a_h, 1);
    fft_r2c_norm(w, w->N2r, w->s2a_h, 1);

    if (p->passive) {
        fft_r2c_norm(w, w->s1p, w->s1p_h, 1);
        fft_r2c_norm(w, w->s2p, w->s2p_h, 1);
        fft_r2c_norm(w, w->sap, w->sap_h, 1);
    } else {
        memset(w->s1p_h, 0, sizeof(fftw_complex) * Nk);
        memset(w->s2p_h, 0, sizeof(fftw_complex) * Nk);
        memset(w->sap_h, 0, sizeof(fftw_complex) * Nk);
    }

    double eta = p->eta, xi = p->xi;
    w->Sig_act[0][0] = w->Sig_act[0][1] = 0.0;
    w->Sig_pass[0][0] = w->Sig_pass[0][1] = 0.0;
    w->Sig_tot[0][0] = w->Sig_tot[0][1] = 0.0;
    w->Sig_par[0][0] = w->Sig_par[0][1] = 0.0;
    w->u_perp[0][0] = w->u_perp[0][1] = 0.0;

    for (int k = 1; k < Nk; k++) {
        if (!w->mask[k]) {
            w->Sig_act[k][0] = w->Sig_act[k][1] = 0.0;
            w->Sig_pass[k][0] = w->Sig_pass[k][1] = 0.0;
            w->Sig_tot[k][0] = w->Sig_tot[k][1] = 0.0;
            w->Sig_par[k][0] = w->Sig_par[k][1] = 0.0;
            w->u_perp[k][0] = w->u_perp[k][1] = 0.0;
            continue;
        }
        double kx = w->qx[k], ky = w->qy[k], kk = w->q2[k], km = w->qmag[k];
        double invk2 = 1.0 / kk;
        double c1 = -2.0 * kx * ky * invk2;
        double c2 = (kx * kx - ky * ky) * invk2;

        double siga_r = c1 * w->s1a_h[k][0] + c2 * w->s2a_h[k][0];
        double siga_i = c1 * w->s1a_h[k][1] + c2 * w->s2a_h[k][1];
        double spar_r = c2 * w->s1a_h[k][0] - c1 * w->s2a_h[k][0];
        double spar_i = c2 * w->s1a_h[k][1] - c1 * w->s2a_h[k][1];
        double sigp_r = c1 * w->s1p_h[k][0] + c2 * w->s2p_h[k][0] + w->sap_h[k][0];
        double sigp_i = c1 * w->s1p_h[k][1] + c2 * w->s2p_h[k][1] + w->sap_h[k][1];
        double sigt_r = siga_r + sigp_r;
        double sigt_i = siga_i + sigp_i;

        w->Sig_act[k][0] = siga_r;   w->Sig_act[k][1] = siga_i;
        w->Sig_pass[k][0] = sigp_r;  w->Sig_pass[k][1] = sigp_i;
        w->Sig_tot[k][0] = sigt_r;   w->Sig_tot[k][1] = sigt_i;
        w->Sig_par[k][0] = spar_r;   w->Sig_par[k][1] = spar_i;

        double prop = km / (eta * kk + xi);
        w->u_perp[k][0] = -prop * sigt_i;
        w->u_perp[k][1] =  prop * sigt_r;
    }

    w->c_work[0][0] = w->c_work[0][1] = 0.0;
    for (int k = 1; k < Nk; k++) {
        double f = w->mask[k] ? (-w->qy[k] / w->qmag[k]) : 0.0;
        w->c_work[k][0] = f * w->u_perp[k][0];
        w->c_work[k][1] = f * w->u_perp[k][1];
    }
    fftw_execute_dft_c2r(w->p_c2r, w->c_work, w->ux);

    w->c_work[0][0] = w->c_work[0][1] = 0.0;
    for (int k = 1; k < Nk; k++) {
        double f = w->mask[k] ? (w->qx[k] / w->qmag[k]) : 0.0;
        w->c_work[k][0] = f * w->u_perp[k][0];
        w->c_work[k][1] = f * w->u_perp[k][1];
    }
    fftw_execute_dft_c2r(w->p_c2r, w->c_work, w->uy);

    w->c_work[0][0] = w->c_work[0][1] = 0.0;
    for (int k = 1; k < Nk; k++) {
        double km = w->mask[k] ? w->qmag[k] : 0.0;
        w->c_work[k][0] = -km * w->u_perp[k][1];
        w->c_work[k][1] =  km * w->u_perp[k][0];
    }
    fftw_execute_dft_c2r(w->p_c2r, w->c_work, w->om);

    for (int i = 0; i < N2; i++) {
        w->N1[i] = -(w->ux[i] * w->dthx[i] + w->uy[i] * w->dthy[i]) + 0.5 * w->om[i];
    }
    fft_r2c_norm(w, w->N1, Nth_h, 1);
    if (p->passive) {
        double beta_s = p->K / (4.0 * p->eta);
        for (int k = 0; k < Nk; k++) {
            if (!w->mask[k]) continue;
            double bq2 = beta_s * w->q2[k];
            Nth_h[k][0] += bq2 * th_h[k][0];
            Nth_h[k][1] += bq2 * th_h[k][1];
        }
    }
}

/* Count topological defects (+/- 1/2) via plaquette winding number of 2*theta */
static void count_defects(const Work *w, int *n_pos, int *n_neg) {
    int N = w->N;
    /* Defect count */
    int np = 0, nn = 0;
    for (int i = 0; i < N; i++) {
        int i1 = (i + 1) % N;
        for (int j = 0; j < N; j++) {
            int j1 = (j + 1) % N;
            int idx[4] = { i * N + j, i1 * N + j, i1 * N + j1, i * N + j1 };
            double a[4];
            for (int c = 0; c < 4; c++) {
                a[c] = atan2(w->Q2[idx[c]], w->Q1[idx[c]]); /* this is 2*theta in (-pi, pi] */
            }
            double dsum = 0.0;
            for (int c = 0; c < 4; c++) {
                double d = a[(c + 1) & 3] - a[c];
                if (d > M_PI) d -= 2.0 * M_PI;
                if (d < -M_PI) d += 2.0 * M_PI;
                dsum += d;
            }
            /* winding of 2*theta is +/- 2*pi => theta winding is +/- 1/2 */
            if (dsum > 3.0) np++;
            else if (dsum < -3.0) nn++;
        }
    }
    *n_pos = np;
    *n_neg = nn;
}

typedef struct {
    int nbins;
    int nblocks;
    double dq;
    /* Per-block accumulators [block * nbins + b] */
    double *E_q;
    double *E_id;
    double *S_tot;
    double *S_act;
    double *S_pass;
    double *C_ap;
    double *S_dir;
    double *S_dS;
    double *C_dir_dS;
    double *S_E;
    double *S_a;
    double *S_nu;
    double *S_par;
    double *P_act_q;
    double *P_pass_q;
    double *n_modes;
    double *q_sum;
    int *block_counts;

    /* Scalar diagnostics accumulated */
    double sum_Ekin, sum_Ekin_spec, sum_max_id_err;
    double sum_Pact, sum_Dvisc, sum_Dfric, sum_Drot, sum_F, sum_Smean;
    double sum_ndef, sum_ncharge_err, sum_u_rms, sum_om_rms;
    int n_total;
} SpecAccum;

static void init_accum(SpecAccum *a, int N, double L, int nblocks) {
    int kmax_bin = (int)floor((double)N / 3.0) + 1;
    a->nbins = kmax_bin;
    a->nblocks = nblocks;
    a->dq = 2.0 * M_PI / L;
    size_t sz = sizeof(double) * nblocks * kmax_bin;
    a->E_q      = (double*)calloc(nblocks * kmax_bin, sizeof(double));
    a->E_id     = (double*)calloc(nblocks * kmax_bin, sizeof(double));
    a->S_tot    = (double*)calloc(nblocks * kmax_bin, sizeof(double));
    a->S_act    = (double*)calloc(nblocks * kmax_bin, sizeof(double));
    a->S_pass   = (double*)calloc(nblocks * kmax_bin, sizeof(double));
    a->C_ap     = (double*)calloc(nblocks * kmax_bin, sizeof(double));
    a->S_dir    = (double*)calloc(nblocks * kmax_bin, sizeof(double));
    a->S_dS     = (double*)calloc(nblocks * kmax_bin, sizeof(double));
    a->C_dir_dS = (double*)calloc(nblocks * kmax_bin, sizeof(double));
    a->S_E      = (double*)calloc(nblocks * kmax_bin, sizeof(double));
    a->S_a      = (double*)calloc(nblocks * kmax_bin, sizeof(double));
    a->S_nu     = (double*)calloc(nblocks * kmax_bin, sizeof(double));
    a->S_par    = (double*)calloc(nblocks * kmax_bin, sizeof(double));
    a->P_act_q  = (double*)calloc(nblocks * kmax_bin, sizeof(double));
    a->P_pass_q = (double*)calloc(nblocks * kmax_bin, sizeof(double));
    a->n_modes  = (double*)calloc(kmax_bin, sizeof(double));
    a->q_sum    = (double*)calloc(kmax_bin, sizeof(double));
    a->block_counts = (int*)calloc(nblocks, sizeof(int));
    a->sum_Ekin = a->sum_Ekin_spec = a->sum_max_id_err = 0.0;
    a->sum_Pact = a->sum_Dvisc = a->sum_Dfric = a->sum_Drot = a->sum_F = a->sum_Smean = 0.0;
    a->sum_ndef = a->sum_ncharge_err = a->sum_u_rms = a->sum_om_rms = 0.0;
    a->n_total = 0;
    (void)sz;
}

static void free_accum(SpecAccum *a) {
    free(a->E_q); free(a->E_id); free(a->S_tot); free(a->S_act); free(a->S_pass);
    free(a->C_ap); free(a->S_dir); free(a->S_dS); free(a->C_dir_dS);
    free(a->S_E); free(a->S_a); free(a->S_nu);
    free(a->S_par); free(a->P_act_q); free(a->P_pass_q);
    free(a->n_modes); free(a->q_sum); free(a->block_counts);
}

/* Sample spectra and exact stress decompositions at current state (after compute_rhs) */
static void sample_state(Work *w, const Params *p, SpecAccum *a, int blk) {
    int N2 = w->N2, Nk = w->Nk;
    int nbins = a->nbins;
    double dq = a->dq, invdq = 1.0 / dq;
    double eta = p->eta, xi = p->xi;

    /* Real-space kinetic energy, mean S, power budget */
    double Ekin_r = 0.0, Dvisc = 0.0, Dfric = 0.0, Drot = 0.0, Pact = 0.0, Ftot = 0.0, Smean = 0.0;
    for (int i = 0; i < N2; i++) {
        double u2 = w->ux[i] * w->ux[i] + w->uy[i] * w->uy[i];
        Ekin_r += 0.5 * u2;
        Dfric += xi * u2;
        Dvisc += eta * w->om[i] * w->om[i];
        double q1 = w->Q1[i], q2 = w->Q2[i];
        double S = 2.0 * sqrt(q1 * q1 + q2 * q2);
        Smean += S;
        if (p->model == 0) {
            Pact += 2.0 * p->zeta * (q1 * w->D1[i] + q2 * w->D2[i]);
            Drot += (4.0 / p->gamma) * (w->H1[i] * w->H1[i] + w->H2[i] * w->H2[i]);
            double S2 = 4.0 * (q1 * q1 + q2 * q2);
            Ftot += 0.25 * p->C * (1.0 - S2) * (1.0 - S2)
                  + 0.5 * p->K * (w->dQ1x[i] * w->dQ1x[i] + w->dQ1y[i] * w->dQ1y[i]
                                + w->dQ2x[i] * w->dQ2x[i] + w->dQ2y[i] * w->dQ2y[i]);
        } else {
            Ftot += 0.5 * p->K * (w->dthx[i] * w->dthx[i] + w->dthy[i] * w->dthy[i]);
            Drot += (p->K * p->K / p->gamma) * w->lapth[i] * w->lapth[i];
        }
    }
    Ekin_r *= w->invN2; Dvisc *= w->invN2; Dfric *= w->invN2;
    Drot *= w->invN2; Pact *= w->invN2; Ftot *= w->invN2; Smean *= w->invN2;

    /* Exact active power injection via Fourier Stokes identity (works for both qtensor and angle) */
    double Pact_spec = 0.0;
    for (int k = 1; k < Nk; k++) {
        if (!w->mask[k]) continue;
        double km = w->qmag[k];
        /* Re[ u_perp^* * (i * k * Sig_act) ] = k * (u_r * (-Sig_i) + u_i * Sig_r) */
        double p_k = km * (-w->u_perp[k][0] * w->Sig_act[k][1] + w->u_perp[k][1] * w->Sig_act[k][0]);
        Pact_spec += w->mult[k] * p_k;
    }
    if (p->model == 1) Pact = Pact_spec;
    /* Defect count */
    int np = 0, nn = 0;
    if (p->model == 0) count_defects(w, &np, &nn);

    /* Director vs scalar-order-dip decomposition of active stress (only Q-tensor) */
    fftw_complex *Qdir1h = NULL, *Qdir2h = NULL, *dS1h = NULL, *dS2h = NULL;
    fftw_complex *s1E_h = NULL, *s2E_h = NULL, *s1v_h = NULL, *s2v_h = NULL;
    if (p->model == 0) {
        size_t csz = sizeof(fftw_complex) * Nk;
        Qdir1h = (fftw_complex*)fftw_malloc(csz);
        Qdir2h = (fftw_complex*)fftw_malloc(csz);
        dS1h   = (fftw_complex*)fftw_malloc(csz);
        dS2h   = (fftw_complex*)fftw_malloc(csz);
        for (int i = 0; i < N2; i++) {
            double q1 = w->Q1[i], q2 = w->Q2[i];
            double S = 2.0 * sqrt(q1 * q1 + q2 * q2);
            double fac = (S > 1e-12) ? (Smean / S) : 0.0;
            w->r_tmp1[i] = -p->zeta * q1 * fac;
            w->r_tmp2[i] = -p->zeta * q2 * fac;
        }
        fft_r2c_norm(w, w->r_tmp1, Qdir1h, 1);
        fft_r2c_norm(w, w->r_tmp2, Qdir2h, 1);
        for (int i = 0; i < N2; i++) {
            double q1 = w->Q1[i], q2 = w->Q2[i];
            double S = 2.0 * sqrt(q1 * q1 + q2 * q2);
            double fac = (S > 1e-12) ? (1.0 - Smean / S) : 1.0;
            w->r_tmp1[i] = -p->zeta * q1 * fac;
            w->r_tmp2[i] = -p->zeta * q2 * fac;
        }
        fft_r2c_norm(w, w->r_tmp1, dS1h, 1);
        fft_r2c_norm(w, w->r_tmp2, dS2h, 1);

        if (p->passive) {
            s1E_h = (fftw_complex*)fftw_malloc(csz);
            s2E_h = (fftw_complex*)fftw_malloc(csz);
            s1v_h = (fftw_complex*)fftw_malloc(csz);
            s2v_h = (fftw_complex*)fftw_malloc(csz);
            double K = p->K, lfa = p->lfa;
            for (int i = 0; i < N2; i++) {
                double gx1 = w->dQ1x[i], gy1 = w->dQ1y[i], gx2 = w->dQ2x[i], gy2 = w->dQ2y[i];
                w->r_tmp1[i] = -0.5 * K * (gx1 * gx1 + gx2 * gx2 - gy1 * gy1 - gy2 * gy2);
                w->r_tmp2[i] = -K * (gx1 * gy1 + gx2 * gy2);
            }
            fft_r2c_norm(w, w->r_tmp1, s1E_h, 1);
            fft_r2c_norm(w, w->r_tmp2, s2E_h, 1);
            for (int i = 0; i < N2; i++) {
                double q1 = w->Q1[i], q2 = w->Q2[i], h1 = w->H1[i], h2 = w->H2[i];
                double hpar = h1 * q1 + h2 * q2;
                w->r_tmp1[i] = -lfa * (h1 - 4.0 * hpar * q1);
                w->r_tmp2[i] = -lfa * (h2 - 4.0 * hpar * q2);
            }
            fft_r2c_norm(w, w->r_tmp1, s1v_h, 1);
            fft_r2c_norm(w, w->r_tmp2, s2v_h, 1);
        }
    }

    int off = blk * nbins;
    double Ekin_spec = 0.0;
    double max_id_err = 0.0;
    int first_samp = (a->n_total == 0);

    for (int k = 1; k < Nk; k++) {
        if (!w->mask[k]) continue;
        double km = w->qmag[k];
        int b = (int)floor(km * invdq + 0.5);
        if (b < 1 || b >= nbins) continue;

        double m = w->mult[k];
        if (first_samp) { a->n_modes[b] += m; a->q_sum[b] += m * km; }

        double kk = w->q2[k];
        double up2 = w->u_perp[k][0] * w->u_perp[k][0] + w->u_perp[k][1] * w->u_perp[k][1];
        double sigt2 = w->Sig_tot[k][0] * w->Sig_tot[k][0] + w->Sig_tot[k][1] * w->Sig_tot[k][1];
        double siga2 = w->Sig_act[k][0] * w->Sig_act[k][0] + w->Sig_act[k][1] * w->Sig_act[k][1];
        double sigp2 = w->Sig_pass[k][0] * w->Sig_pass[k][0] + w->Sig_pass[k][1] * w->Sig_pass[k][1];
        double cap   = w->Sig_act[k][0] * w->Sig_pass[k][0] + w->Sig_act[k][1] * w->Sig_pass[k][1];

        double prop2 = kk / ((eta * kk + xi) * (eta * kk + xi));
        double up2_id = prop2 * sigt2;
        double rel = fabs(up2 - up2_id) / (up2 + 1e-30);
        if (rel > max_id_err) max_id_err = rel;

        double dE = 0.5 * m * up2 * invdq;
        Ekin_spec += 0.5 * m * up2;
        a->E_q[off + b]  += dE;
        a->E_id[off + b] += 0.5 * m * up2_id * invdq;

        /* Shell-averaged stress spectral density: S_perp(q_b) = (1/(2 q_b dq)) sum |Sig|^2
         * so that E(q_b) = (q_b^3 / (eta*q_b^2 + xi)^2) * S_perp(q_b) in the narrow-shell limit!
         * Using actual mode |q| weight 1/(2 |q| dq) ensures exact shell consistency. */
        double sw = 0.5 * m / (km * dq);
        a->S_tot[off + b]  += sw * sigt2;
        a->S_act[off + b]  += sw * siga2;
        a->S_pass[off + b] += sw * sigp2;
        a->C_ap[off + b]   += sw * (2.0 * cap);
        double spar2 = w->Sig_par[k][0] * w->Sig_par[k][0] + w->Sig_par[k][1] * w->Sig_par[k][1];
        a->S_par[off + b]  += sw * spar2;
        double pa_k = km * (-w->u_perp[k][0] * w->Sig_act[k][1]  + w->u_perp[k][1] * w->Sig_act[k][0]);
        double pp_k = km * (-w->u_perp[k][0] * w->Sig_pass[k][1] + w->u_perp[k][1] * w->Sig_pass[k][0]);
        a->P_act_q[off + b]  += m * pa_k * invdq;
        a->P_pass_q[off + b] += m * pp_k * invdq;

        if (p->model == 0) {
            double kx = w->qx[k], ky = w->qy[k], invk2 = 1.0 / kk;
            double c1 = -2.0 * kx * ky * invk2;
            double c2 = (kx * kx - ky * ky) * invk2;
            double sd_r = c1 * Qdir1h[k][0] + c2 * Qdir2h[k][0];
            double sd_i = c1 * Qdir1h[k][1] + c2 * Qdir2h[k][1];
            double ds_r = c1 * dS1h[k][0]   + c2 * dS2h[k][0];
            double ds_i = c1 * dS1h[k][1]   + c2 * dS2h[k][1];
            a->S_dir[off + b]    += sw * (sd_r * sd_r + sd_i * sd_i);
            a->S_dS[off + b]     += sw * (ds_r * ds_r + ds_i * ds_i);
            a->C_dir_dS[off + b] += sw * 2.0 * (sd_r * ds_r + sd_i * ds_i);

            if (p->passive) {
                double sE_r = c1 * s1E_h[k][0] + c2 * s2E_h[k][0];
                double sE_i = c1 * s1E_h[k][1] + c2 * s2E_h[k][1];
                double sv_r = c1 * s1v_h[k][0] + c2 * s2v_h[k][0];
                double sv_i = c1 * s1v_h[k][1] + c2 * s2v_h[k][1];
                double sa_r = w->sap_h[k][0], sa_i = w->sap_h[k][1];
                a->S_E[off + b]  += sw * (sE_r * sE_r + sE_i * sE_i);
                a->S_a[off + b]  += sw * (sa_r * sa_r + sa_i * sa_i);
                a->S_nu[off + b] += sw * (sv_r * sv_r + sv_i * sv_i);
            }
        }
    }

    if (p->model == 0) {
        fftw_free(Qdir1h); fftw_free(Qdir2h); fftw_free(dS1h); fftw_free(dS2h);
        if (p->passive) {
            fftw_free(s1E_h); fftw_free(s2E_h); fftw_free(s1v_h); fftw_free(s2v_h);
        }
    }

    a->block_counts[blk]++;
    a->sum_Ekin += Ekin_r;
    a->sum_Ekin_spec += Ekin_spec;
    if (max_id_err > a->sum_max_id_err) a->sum_max_id_err = max_id_err;
    a->sum_Pact += Pact;
    a->sum_Dvisc += Dvisc;
    a->sum_Dfric += Dfric;
    a->sum_Drot += Drot;
    a->sum_F += Ftot;
    a->sum_Smean += Smean;
    a->sum_ndef += (double)(np + nn);
    a->sum_ncharge_err += fabs((double)(np - nn));
    a->sum_u_rms += sqrt(2.0 * Ekin_r);
    a->sum_om_rms += sqrt(Dvisc / (eta > 0 ? eta : 1.0));
    a->n_total++;
}

static void write_outputs(const Params *p, const SpecAccum *a) {
    char fname[600];
    int nb = a->nbins, nblk = a->nblocks;
    double nt = (double)(a->n_total > 0 ? a->n_total : 1);

    /* 1. Summary JSON */
    snprintf(fname, sizeof(fname), "%s_summary.json", p->out_prefix);
    FILE *fs = fopen(fname, "w");
    double lam = (p->xi > 0.0) ? sqrt(p->eta / p->xi) : -1.0;
    double la = sqrt(p->K / fabs(p->zeta));
    double ln = sqrt(p->K / (4.0 * p->C));
    double Ekin = a->sum_Ekin / nt;
    double Ekin_sp = a->sum_Ekin_spec / nt;
    double Pact = a->sum_Pact / nt;
    double Dvisc = a->sum_Dvisc / nt;
    double Dfric = a->sum_Dfric / nt;
    double Drot = a->sum_Drot / nt;
    double Dtot = Dvisc + Dfric + Drot;
    fprintf(fs, "{\n");
    fprintf(fs, "  \"model\": \"%s\",\n", p->model == 0 ? "qtensor" : "angle");
    fprintf(fs, "  \"N\": %d, \"L\": %.6f, \"dx\": %.6f,\n", p->N, p->L, p->L / p->N);
    fprintf(fs, "  \"eta\": %.6f, \"xi\": %.10g, \"lambda\": %.6f,\n", p->eta, p->xi, lam);
    fprintf(fs, "  \"K\": %.6f, \"zeta\": %.6f, \"l_a\": %.6f, \"gamma\": %.6f,\n", p->K, p->zeta, la, p->gamma);
    fprintf(fs, "  \"C\": %.6f, \"l_n\": %.6f, \"lambda_fa\": %.6f, \"passive\": %d,\n", p->C, ln, p->lfa, p->passive);
    fprintf(fs, "  \"dt\": %.6f, \"t_burn\": %.3f, \"t_total\": %.3f, \"t_samp\": %.3f,\n", p->dt, p->t_burn, p->t_total, p->t_samp);
    fprintf(fs, "  \"seed\": %d, \"n_samples\": %d, \"n_blocks\": %d,\n", p->seed, a->n_total, nblk);
    fprintf(fs, "  \"E_kin_real\": %.12e, \"E_kin_spec\": %.12e, \"parseval_rel_err\": %.4e,\n",
            Ekin, Ekin_sp, fabs(Ekin - Ekin_sp) / (Ekin + 1e-30));
    fprintf(fs, "  \"max_stokes_identity_rel_err\": %.4e,\n", a->sum_max_id_err);
    fprintf(fs, "  \"P_act\": %.10e, \"D_visc\": %.10e, \"D_fric\": %.10e, \"D_rot\": %.10e,\n",
            Pact, Dvisc, Dfric, Drot);
    fprintf(fs, "  \"power_balance_rel_err\": %.4e,\n",
            fabs(Pact - Dtot) / (fabs(Pact) + 1e-30));
    fprintf(fs, "  \"F_mean\": %.10e, \"S_mean\": %.8f,\n", a->sum_F / nt, a->sum_Smean / nt);
    fprintf(fs, "  \"u_rms\": %.10e, \"omega_rms\": %.10e,\n", a->sum_u_rms / nt, a->sum_om_rms / nt);
    fprintf(fs, "  \"N_defects_mean\": %.4f, \"defect_density\": %.8e, \"l_d\": %.6f, \"charge_err\": %.4e\n",
            a->sum_ndef / nt, (a->sum_ndef / nt) / (p->L * p->L),
            (a->sum_ndef > 0) ? sqrt(p->L * p->L / (a->sum_ndef / nt)) : -1.0,
            a->sum_ncharge_err / nt);
    fprintf(fs, "}\n");
    fclose(fs);

    /* 2. Mean spectrum + block standard errors CSV */
    snprintf(fname, sizeof(fname), "%s_spectra.csv", p->out_prefix);
    FILE *fc = fopen(fname, "w");
    fprintf(fc, "q,q_mean,n_modes,E,E_se,E_id,S_tot,S_tot_se,S_act,S_act_se,S_pass,S_pass_se,C_ap,C_ap_se,S_dir,S_dS,C_dir_dS,S_E,S_a,S_nu,S_par,P_act_q,P_pass_q\n");

    int valid_blks = 0;
    for (int bl = 0; bl < nblk; bl++) if (a->block_counts[bl] > 0) valid_blks++;

    for (int b = 1; b < nb; b++) {
        if (a->n_modes[b] <= 0.0) continue;
        double q = b * a->dq;
        /* Compute block means and standard errors across valid blocks */
        double mE = 0, mEid = 0, mSt = 0, mSa = 0, mSp = 0, mCap = 0;
        double mSdir = 0, mSdS = 0, mCds = 0, mSE = 0, mSan = 0, mSnu = 0;
        double mSpar = 0, mPa = 0, mPp = 0;
        for (int bl = 0; bl < nblk; bl++) {
            int cnt = a->block_counts[bl];
            if (cnt == 0) continue;
            int idx = bl * nb + b;
            mE    += a->E_q[idx] / cnt;
            mEid  += a->E_id[idx] / cnt;
            mSt   += a->S_tot[idx] / cnt;
            mSa   += a->S_act[idx] / cnt;
            mSp   += a->S_pass[idx] / cnt;
            mCap  += a->C_ap[idx] / cnt;
            mSdir += a->S_dir[idx] / cnt;
            mSdS  += a->S_dS[idx] / cnt;
            mCds  += a->C_dir_dS[idx] / cnt;
            mSE   += a->S_E[idx] / cnt;
            mSan  += a->S_a[idx] / cnt;
            mSnu  += a->S_nu[idx] / cnt;
            mSpar += a->S_par[idx] / cnt;
            mPa   += a->P_act_q[idx] / cnt;
            mPp   += a->P_pass_q[idx] / cnt;
        }
        double invB = 1.0 / (double)(valid_blks > 0 ? valid_blks : 1);
        mE *= invB; mEid *= invB; mSt *= invB; mSa *= invB; mSp *= invB; mCap *= invB;
        mSdir *= invB; mSdS *= invB; mCds *= invB; mSE *= invB; mSan *= invB; mSnu *= invB;
        mSpar *= invB; mPa *= invB; mPp *= invB;

        double vE = 0, vSt = 0, vSa = 0, vSp = 0, vCap = 0;
        if (valid_blks > 1) {
            for (int bl = 0; bl < nblk; bl++) {
                int cnt = a->block_counts[bl];
                if (cnt == 0) continue;
                int idx = bl * nb + b;
                double d;
                d = a->E_q[idx] / cnt - mE; vE += d * d;
                d = a->S_tot[idx] / cnt - mSt; vSt += d * d;
                d = a->S_act[idx] / cnt - mSa; vSa += d * d;
                d = a->S_pass[idx] / cnt - mSp; vSp += d * d;
                d = a->C_ap[idx] / cnt - mCap; vCap += d * d;
            }
            double fse = 1.0 / (double)(valid_blks * (valid_blks - 1));
            vE = sqrt(vE * fse); vSt = sqrt(vSt * fse); vSa = sqrt(vSa * fse);
            vSp = sqrt(vSp * fse); vCap = sqrt(vCap * fse);
        }
        double qmean = a->q_sum[b] / a->n_modes[b];
        fprintf(fc, "%.10e,%.10e,%.0f,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e\n",
                q, qmean, a->n_modes[b], mE, vE, mEid, mSt, vSt, mSa, vSa, mSp, vSp, mCap, vCap,
                mSdir, mSdS, mCds, mSE, mSan, mSnu, mSpar, mPa, mPp);
    }
    fclose(fc);

    /* 3. Per-block E(q) and stress spectra for exact bootstrap / block slope uncertainties */
    snprintf(fname, sizeof(fname), "%s_blocks.csv", p->out_prefix);
    FILE *fb = fopen(fname, "w");
    fprintf(fb, "block,q,E,S_tot,S_act,S_pass,C_ap,S_par\n");
    for (int bl = 0; bl < nblk; bl++) {
        int cnt = a->block_counts[bl];
        if (cnt == 0) continue;
        for (int b = 1; b < nb; b++) {
            if (a->n_modes[b] <= 0.0) continue;
            int idx = bl * nb + b;
            fprintf(fb, "%d,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e\n",
                    bl, b * a->dq, a->E_q[idx] / cnt, a->S_tot[idx] / cnt,
                    a->S_act[idx] / cnt, a->S_pass[idx] / cnt, a->C_ap[idx] / cnt,
                    a->S_par[idx] / cnt);
        }
    }
    fclose(fb);
}

static void parse_args(int argc, char **argv, Params *p) {
    p->N = 256;
    p->L = 64.0;
    p->eta = 1.0;
    p->xi = 1.0;
    p->K = 1.0;
    p->zeta = 1.0;
    p->gamma = 4.0;
    p->C = 1.0;
    p->lfa = 0.7;
    p->dt = 0.04;
    p->t_burn = 150.0;
    p->t_total = 450.0;
    p->t_samp = 5.0;
    p->passive = 1;
    p->model = 0;
    p->init_mode = 0;
    p->n_blocks = 12;
    p->seed = 42;
    p->init_amp = 1e-4;
    p->linear_mode = 2;
    strcpy(p->out_prefix, "run");

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--N") && i + 1 < argc) p->N = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--L") && i + 1 < argc) p->L = atof(argv[++i]);
        else if (!strcmp(argv[i], "--eta") && i + 1 < argc) p->eta = atof(argv[++i]);
        else if (!strcmp(argv[i], "--xi") && i + 1 < argc) p->xi = atof(argv[++i]);
        else if (!strcmp(argv[i], "--lambda") && i + 1 < argc) {
            double lam = atof(argv[++i]);
            p->xi = (lam > 0.0) ? (p->eta / (lam * lam)) : 0.0;
        }
        else if (!strcmp(argv[i], "--K") && i + 1 < argc) p->K = atof(argv[++i]);
        else if (!strcmp(argv[i], "--zeta") && i + 1 < argc) p->zeta = atof(argv[++i]);
        else if (!strcmp(argv[i], "--gamma") && i + 1 < argc) p->gamma = atof(argv[++i]);
        else if (!strcmp(argv[i], "--C") && i + 1 < argc) p->C = atof(argv[++i]);
        else if (!strcmp(argv[i], "--lfa") && i + 1 < argc) p->lfa = atof(argv[++i]);
        else if (!strcmp(argv[i], "--dt") && i + 1 < argc) p->dt = atof(argv[++i]);
        else if (!strcmp(argv[i], "--t_burn") && i + 1 < argc) p->t_burn = atof(argv[++i]);
        else if (!strcmp(argv[i], "--t_total") && i + 1 < argc) p->t_total = atof(argv[++i]);
        else if (!strcmp(argv[i], "--t_samp") && i + 1 < argc) p->t_samp = atof(argv[++i]);
        else if (!strcmp(argv[i], "--passive") && i + 1 < argc) p->passive = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--model") && i + 1 < argc) {
            i++;
            if (!strcmp(argv[i], "angle")) p->model = 1;
            else p->model = 0;
        }
        else if (!strcmp(argv[i], "--init") && i + 1 < argc) {
            i++;
            if (!strcmp(argv[i], "linear_bend")) p->init_mode = 1;
            else if (!strcmp(argv[i], "linear_splay")) p->init_mode = 2;
            else if (!strcmp(argv[i], "passive_decay")) p->init_mode = 3;
            else p->init_mode = 0;
        }
        else if (!strcmp(argv[i], "--blocks") && i + 1 < argc) p->n_blocks = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--seed") && i + 1 < argc) p->seed = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--amp") && i + 1 < argc) p->init_amp = atof(argv[++i]);
        else if (!strcmp(argv[i], "--mode") && i + 1 < argc) p->linear_mode = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--out") && i + 1 < argc) strncpy(p->out_prefix, argv[++i], 500);
    }
}

int main(int argc, char **argv) {
    Params p;
    parse_args(argc, argv, &p);
    rng_state = (uint64_t)(p.seed * 6364136223846793005ULL + 1442695040888963407ULL);

    Work w;
    init_work(&w, &p);
    int N = p.N, N2 = w.N2, Nk = w.Nk;
    size_t csz = sizeof(fftw_complex) * Nk;

    /* Precompute ETD factors for diffusion + exact linear backflow stabilization:
     * mu_k = (K / gamma + beta_s) * q^2, where beta_s = K*(1+|lfa|)^2/(4*eta) if passive else 0.
     * Adding +beta_s*q^2*Qh explicitly to N makes the equation 100% unchanged while keeping
     * residual explicit backflow ratio rho = b/a in [0, 1), unconditionally stable for ETD-AB2! */
    double *E1 = (double*)malloc(sizeof(double) * Nk);
    double *E2 = (double*)malloc(sizeof(double) * Nk);
    double *phi1 = (double*)malloc(sizeof(double) * Nk);
    double *ab_a = (double*)malloc(sizeof(double) * Nk);
    double *ab_b = (double*)malloc(sizeof(double) * Nk);
    double fl_max = (p.model == 0) ? (1.0 + fabs(p.lfa)) : 1.0;
    double beta_s = p.passive ? (p.K * fl_max * fl_max / (4.0 * p.eta)) : 0.0;
    double Ddiff = p.K / p.gamma + beta_s;
    double dt = p.dt;

    for (int k = 0; k < Nk; k++) {
        double z = Ddiff * w.q2[k] * dt;
        E1[k] = exp(-z);
        E2[k] = exp(-0.5 * z);
        if (z < 1e-6) {
            phi1[k] = dt * (1.0 - 0.5 * z + z * z / 6.0 - z * z * z / 24.0);
            /* ETD-AB2 weights: exact integral of e^{-mu(dt-s)} (N_n + (s/dt)*(N_n - N_{n-1}))?
             * Standard ETD2AB (Cox & Matthews 2002 Eq. 20):
             * u_{n+1} = e^{-z} u_n + dt * [ ((1+z)e^0 - 1 - 2z?) Wait: derive cleanly!
             * Integrating e^{-mu(dt-s)} [N_n + (s/dt)*(N_n - N_{n-1})] from s=0 to dt:
             * Actually extrapolate N(t_n + s) = N_n + (s/dt)*(N_n - N_{n-1}) gives:
             * I0 = int_0^dt e^{-mu(dt-s)} ds = dt * (1 - e^{-z})/z
             * I1 = int_0^dt (s/dt) e^{-mu(dt-s)} ds = dt * (z - 1 + e^{-z})/z^2
             * So u_{n+1} = e^{-z} u_n + (I0 + I1) N_n - I1 N_{n-1} !
             * Check z -> 0: I0 -> dt, I1 -> dt/2 => u_{n+1} = u_n + dt*(3/2 N_n - 1/2 N_{n-1}) (exact AB2!)
             * Check z -> inf: I0 -> dt/z = 1/mu, I1 -> dt/z = 1/mu => steady state N_n / mu? Wait:
             * At z->inf, I0 ~ 1/mu, I1 ~ 1/mu => (I0+I1)N_n - I1 N_{n-1} = (2 N_n - N_{n-1})/mu -> N/mu! EXACT! */
            double I0 = dt * (1.0 - 0.5 * z + z * z / 6.0 - z * z * z / 24.0);
            double I1 = dt * (0.5 - z / 6.0 + z * z / 24.0 - z * z * z / 120.0);
            ab_a[k] = I0 + I1;
            ab_b[k] = -I1;
        } else {
            double emz = E1[k];
            double I0 = dt * (1.0 - emz) / z;
            double I1 = dt * (z - 1.0 + emz) / (z * z);
            phi1[k] = I0;
            ab_a[k] = I0 + I1;
            ab_b[k] = -I1;
        }
    }

    /* State and RHS Fourier arrays */
    fftw_complex *Q1h = (fftw_complex*)fftw_malloc(csz);
    fftw_complex *Q2h = (fftw_complex*)fftw_malloc(csz);
    fftw_complex *N1h = (fftw_complex*)fftw_malloc(csz);
    fftw_complex *N2h = (fftw_complex*)fftw_malloc(csz);
    fftw_complex *N1h_prev = (fftw_complex*)fftw_malloc(csz);
    fftw_complex *N2h_prev = (fftw_complex*)fftw_malloc(csz);
    fftw_complex *Q1_tmp = (fftw_complex*)fftw_malloc(csz);
    fftw_complex *Q2_tmp = (fftw_complex*)fftw_malloc(csz);

    /* Initialize */
    double dx = p.L / N;
    if (p.model == 0) {
        if (p.init_mode == 1 || p.init_mode == 2) {
            /* Linear bend (q along x) or splay (q along y) around uniform theta=0 */
            double q0 = 2.0 * M_PI * p.linear_mode / p.L;
            for (int i = 0; i < N; i++) {
                double x = i * dx;
                for (int j = 0; j < N; j++) {
                    double y = j * dx;
                    double ph = (p.init_mode == 1) ? (q0 * x) : (q0 * y);
                    double theta = p.init_amp * cos(ph);
                    int idx = i * N + j;
                    w.Q1[idx] = 0.5 * cos(2.0 * theta);
                    w.Q2[idx] = 0.5 * sin(2.0 * theta);
                }
            }
        } else if (p.init_mode == 3) {
            /* Smooth finite-amplitude vortex-antivortex-like perturbation for passive energy decay test */
            double q0 = 2.0 * M_PI / p.L;
            for (int i = 0; i < N; i++) {
                double x = i * dx;
                for (int j = 0; j < N; j++) {
                    double y = j * dx;
                    double theta = 0.6 * sin(2.0 * q0 * x) * cos(2.0 * q0 * y) + 0.4 * cos(3.0 * q0 * x + q0 * y);
                    double S = 0.85 + 0.1 * sin(q0 * x) * sin(q0 * y);
                    int idx = i * N + j;
                    w.Q1[idx] = 0.5 * S * cos(2.0 * theta);
                    w.Q2[idx] = 0.5 * S * sin(2.0 * theta);
                }
            }
        } else {
            /* Statistically isotropic random smooth director field */
            for (int i = 0; i < N2; i++) {
                double th = M_PI * (2.0 * rand_uniform() - 1.0);
                double S = 0.9 + 0.1 * (2.0 * rand_uniform() - 1.0);
                w.Q1[i] = 0.5 * S * cos(2.0 * th);
                w.Q2[i] = 0.5 * S * sin(2.0 * th);
            }
        }
        fft_r2c_norm(&w, w.Q1, Q1h, 1);
        fft_r2c_norm(&w, w.Q2, Q2h, 1);
        if (p.init_mode == 0) {
            /* Smooth initial noise slightly to avoid grid-scale shock on step 0 */
            for (int k = 0; k < Nk; k++) {
                double f = exp(-0.5 * w.q2[k] * dx * dx * 4.0);
                Q1h[k][0] *= f; Q1h[k][1] *= f;
                Q2h[k][0] *= f; Q2h[k][1] *= f;
            }
        }
    } else {
        /* Angle model */
        if (p.init_mode == 1 || p.init_mode == 2) {
            double q0 = 2.0 * M_PI * p.linear_mode / p.L;
            for (int i = 0; i < N; i++) {
                double x = i * dx;
                for (int j = 0; j < N; j++) {
                    double y = j * dx;
                    double ph = (p.init_mode == 1) ? (q0 * x) : (q0 * y);
                    w.th[i * N + j] = p.init_amp * cos(ph);
                }
            }
        } else {
            for (int i = 0; i < N2; i++) {
                w.th[i] = 0.5 * (2.0 * rand_uniform() - 1.0);
            }
        }
        fft_r2c_norm(&w, w.th, Q1h, 1);
        if (p.init_mode == 0) {
            for (int k = 0; k < Nk; k++) {
                double f = exp(-0.5 * w.q2[k] * dx * dx * 4.0);
                Q1h[k][0] *= f; Q1h[k][1] *= f;
            }
        }
    }

    /* Special diagnostic modes for exact validation */
    if (p.init_mode == 1 || p.init_mode == 2) {
        double q0 = 2.0 * M_PI * p.linear_mode / p.L;
        double sgn = (p.init_mode == 1) ? 1.0 : -1.0;
        double fl = (p.init_mode == 1) ? (1.0 + p.lfa) : (1.0 - p.lfa);
        if (p.model == 1) fl = 1.0;
        double om_ana = sgn * p.zeta * fl * q0 * q0 / (2.0 * (p.eta * q0 * q0 + p.xi))
                        - (p.K * q0 * q0 / p.gamma)
                        - (p.passive ? (p.K * fl * fl * q0 * q0 * q0 * q0 / (4.0 * (p.eta * q0 * q0 + p.xi))) : 0.0);

        int nsteps = (int)round(p.t_total / dt);
        int idx_m = (p.init_mode == 1) ? (p.linear_mode * w.Nc + 0) : (0 * w.Nc + p.linear_mode);
        double amp0 = 0.0, amp1 = 0.0;
        double t0 = 0.0, t1 = 0.0;
        for (int st = 0; st <= nsteps; st++) {
            double t = st * dt;
            if (p.model == 0) {
                double am = hypot(Q2h[idx_m][0], Q2h[idx_m][1]);
                if (st == nsteps / 4) { amp0 = am; t0 = t; }
                if (st == nsteps)     { amp1 = am; t1 = t; }
                if (st == nsteps) break;
                compute_rhs_q(&w, &p, Q1h, Q2h, N1h, N2h);
            } else {
                double am = hypot(Q1h[idx_m][0], Q1h[idx_m][1]);
                if (st == nsteps / 4) { amp0 = am; t0 = t; }
                if (st == nsteps)     { amp1 = am; t1 = t; }
                if (st == nsteps) break;
                compute_rhs_angle(&w, &p, Q1h, N1h);
            }
            if (st == 0) {
                /* ETDRK2 first step */
                for (int k = 0; k < Nk; k++) {
                    Q1_tmp[k][0] = E1[k] * Q1h[k][0] + phi1[k] * N1h[k][0];
                    Q1_tmp[k][1] = E1[k] * Q1h[k][1] + phi1[k] * N1h[k][1];
                    if (p.model == 0) {
                        Q2_tmp[k][0] = E1[k] * Q2h[k][0] + phi1[k] * N2h[k][0];
                        Q2_tmp[k][1] = E1[k] * Q2h[k][1] + phi1[k] * N2h[k][1];
                    }
                }
                memcpy(N1h_prev, N1h, csz);
                if (p.model == 0) {
                    memcpy(N2h_prev, N2h, csz);
                    compute_rhs_q(&w, &p, Q1_tmp, Q2_tmp, N1h, N2h);
                } else {
                    compute_rhs_angle(&w, &p, Q1_tmp, N1h);
                }
                for (int k = 0; k < Nk; k++) {
                    Q1h[k][0] = E1[k] * Q1h[k][0] + 0.5 * phi1[k] * (N1h_prev[k][0] + N1h[k][0]);
                    Q1h[k][1] = E1[k] * Q1h[k][1] + 0.5 * phi1[k] * (N1h_prev[k][1] + N1h[k][1]);
                    if (p.model == 0) {
                        Q2h[k][0] = E1[k] * Q2h[k][0] + 0.5 * phi1[k] * (N2h_prev[k][0] + N2h[k][0]);
                        Q2h[k][1] = E1[k] * Q2h[k][1] + 0.5 * phi1[k] * (N2h_prev[k][1] + N2h[k][1]);
                    }
                }
            } else {
                for (int k = 0; k < Nk; k++) {
                    Q1h[k][0] = E1[k] * Q1h[k][0] + ab_a[k] * N1h[k][0] + ab_b[k] * N1h_prev[k][0];
                    Q1h[k][1] = E1[k] * Q1h[k][1] + ab_a[k] * N1h[k][1] + ab_b[k] * N1h_prev[k][1];
                    if (p.model == 0) {
                        Q2h[k][0] = E1[k] * Q2h[k][0] + ab_a[k] * N2h[k][0] + ab_b[k] * N2h_prev[k][0];
                        Q2h[k][1] = E1[k] * Q2h[k][1] + ab_a[k] * N2h[k][1] + ab_b[k] * N2h_prev[k][1];
                    }
                }
                memcpy(N1h_prev, N1h, csz);
                if (p.model == 0) memcpy(N2h_prev, N2h, csz);
            }
        }
        double om_num = log(amp1 / amp0) / (t1 - t0);
        printf("LINEAR_TEST model=%s mode=%s q=%.6f omega_analytic=%.10e omega_numeric=%.10e rel_err=%.3e\n",
               p.model == 0 ? "qtensor" : "angle",
               p.init_mode == 1 ? "bend" : "splay",
               q0, om_ana, om_num, fabs(om_num - om_ana) / (fabs(om_ana) + 1e-30));
        goto cleanup;
    }

    if (p.init_mode == 3) {
        /* Exact passive free-energy dissipation rate check: dF/dt = -(D_visc + D_fric + D_rot) */
        int nsteps = (int)round(p.t_total / dt);
        double F_prev = 0.0, D_prev = 0.0;
        double max_rel = 0.0;
        for (int st = 0; st <= nsteps; st++) {
            compute_rhs_q(&w, &p, Q1h, Q2h, N1h, N2h);
            double F = 0.0, Dtot = 0.0, Pact = 0.0;
            for (int i = 0; i < N2; i++) {
                double q1 = w.Q1[i], q2 = w.Q2[i];
                double S2 = 4.0 * (q1 * q1 + q2 * q2);
                F += 0.25 * p.C * (1.0 - S2) * (1.0 - S2)
                   + 0.5 * p.K * (w.dQ1x[i] * w.dQ1x[i] + w.dQ1y[i] * w.dQ1y[i]
                                + w.dQ2x[i] * w.dQ2x[i] + w.dQ2y[i] * w.dQ2y[i]);
                double u2 = w.ux[i] * w.ux[i] + w.uy[i] * w.uy[i];
                Dtot += p.eta * w.om[i] * w.om[i] + p.xi * u2
                      + (4.0 / p.gamma) * (w.H1[i] * w.H1[i] + w.H2[i] * w.H2[i]);
                Pact += 2.0 * p.zeta * (q1 * w.D1[i] + q2 * w.D2[i]);
            }
            F *= w.invN2; Dtot *= w.invN2; Pact *= w.invN2;
            if (st > 5) {
                double dFdt = (F - F_prev) / dt;
                double rhs_e = 0.5 * ((Pact - Dtot) + D_prev);
                double rel = fabs(dFdt - rhs_e) / (fabs(rhs_e) + 1e-30);
                if (rel > max_rel) max_rel = rel;
            }
            F_prev = F; D_prev = Pact - Dtot;
            if (st == nsteps) break;
            if (st == 0) {
                for (int k = 0; k < Nk; k++) {
                    Q1_tmp[k][0] = E1[k] * Q1h[k][0] + phi1[k] * N1h[k][0];
                    Q1_tmp[k][1] = E1[k] * Q1h[k][1] + phi1[k] * N1h[k][1];
                    Q2_tmp[k][0] = E1[k] * Q2h[k][0] + phi1[k] * N2h[k][0];
                    Q2_tmp[k][1] = E1[k] * Q2h[k][1] + phi1[k] * N2h[k][1];
                }
                memcpy(N1h_prev, N1h, csz);
                memcpy(N2h_prev, N2h, csz);
                compute_rhs_q(&w, &p, Q1_tmp, Q2_tmp, N1h, N2h);
                for (int k = 0; k < Nk; k++) {
                    Q1h[k][0] = E1[k] * Q1h[k][0] + 0.5 * phi1[k] * (N1h_prev[k][0] + N1h[k][0]);
                    Q1h[k][1] = E1[k] * Q1h[k][1] + 0.5 * phi1[k] * (N1h_prev[k][1] + N1h[k][1]);
                    Q2h[k][0] = E1[k] * Q2h[k][0] + 0.5 * phi1[k] * (N2h_prev[k][0] + N2h[k][0]);
                    Q2h[k][1] = E1[k] * Q2h[k][1] + 0.5 * phi1[k] * (N2h_prev[k][1] + N2h[k][1]);
                }
            } else {
                for (int k = 0; k < Nk; k++) {
                    Q1h[k][0] = E1[k] * Q1h[k][0] + ab_a[k] * N1h[k][0] + ab_b[k] * N1h_prev[k][0];
                    Q1h[k][1] = E1[k] * Q1h[k][1] + ab_a[k] * N1h[k][1] + ab_b[k] * N1h_prev[k][1];
                    Q2h[k][0] = E1[k] * Q2h[k][0] + ab_a[k] * N2h[k][0] + ab_b[k] * N2h_prev[k][0];
                    Q2h[k][1] = E1[k] * Q2h[k][1] + ab_a[k] * N2h[k][1] + ab_b[k] * N2h_prev[k][1];
                }
                memcpy(N1h_prev, N1h, csz);
                memcpy(N2h_prev, N2h, csz);
            }
        }
        printf("ENERGY_BALANCE_TEST zeta=%.3f xi=%.3f lfa=%.3f dt=%.4f max_dFdt_rel_err=%.3e\n",
               p.zeta, p.xi, p.lfa, dt, max_rel);
        goto cleanup;
    }

    /* Main production turbulent simulation */
    SpecAccum acc;
    init_accum(&acc, N, p.L, p.n_blocks);

    int nsteps = (int)round(p.t_total / dt);
    int burn_steps = (int)round(p.t_burn / dt);
    int samp_every = (int)round(p.t_samp / dt);
    if (samp_every < 1) samp_every = 1;
    int prod_steps = nsteps - burn_steps;
    if (prod_steps < 1) prod_steps = 1;

    char ts_fname[600];
    snprintf(ts_fname, sizeof(ts_fname), "%s_timeseries.csv", p.out_prefix);
    FILE *fts = fopen(ts_fname, "w");
    fprintf(fts, "t,E_kin,S_mean,N_def,P_act,D_visc,D_fric,D_rot,F\n");

    for (int st = 0; st <= nsteps; st++) {
        if (p.model == 0) compute_rhs_q(&w, &p, Q1h, Q2h, N1h, N2h);
        else compute_rhs_angle(&w, &p, Q1h, N1h);

        /* Periodic sampling & timeseries logging */
        if (st % samp_every == 0) {
            double t = st * dt;
            double Ekin = 0, Smean = 0, Pact = 0, Dvisc = 0, Dfric = 0, Drot = 0, F = 0;
            for (int i = 0; i < N2; i++) {
                double u2 = w.ux[i] * w.ux[i] + w.uy[i] * w.uy[i];
                Ekin += 0.5 * u2;
                Dfric += p.xi * u2;
                Dvisc += p.eta * w.om[i] * w.om[i];
                double q1 = w.Q1[i], q2 = w.Q2[i];
                Smean += 2.0 * sqrt(q1 * q1 + q2 * q2);
                if (p.model == 0) {
                    Pact += 2.0 * p.zeta * (q1 * w.D1[i] + q2 * w.D2[i]);
                    Drot += (4.0 / p.gamma) * (w.H1[i] * w.H1[i] + w.H2[i] * w.H2[i]);
                    double S2 = 4.0 * (q1 * q1 + q2 * q2);
                    F += 0.25 * p.C * (1.0 - S2) * (1.0 - S2)
                       + 0.5 * p.K * (w.dQ1x[i] * w.dQ1x[i] + w.dQ1y[i] * w.dQ1y[i]
                                    + w.dQ2x[i] * w.dQ2x[i] + w.dQ2y[i] * w.dQ2y[i]);
                } else {
                    F += 0.5 * p.K * (w.dthx[i] * w.dthx[i] + w.dthy[i] * w.dthy[i]);
                    Drot += (p.K * p.K / p.gamma) * w.lapth[i] * w.lapth[i];
                }
            }
            Ekin *= w.invN2; Smean *= w.invN2; Pact *= w.invN2;
            Dvisc *= w.invN2; Dfric *= w.invN2; Drot *= w.invN2; F *= w.invN2;
            /* Defect count */
    int np = 0, nn = 0;
            if (p.model == 0) count_defects(&w, &np, &nn);
            fprintf(fts, "%.4f,%.8e,%.6f,%d,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    t, Ekin, Smean, np + nn, Pact, Dvisc, Dfric, Drot, F);
            fflush(fts);

            if (!isfinite(Ekin) || Ekin > 1e8) {
                fprintf(stderr, "ERROR: instability detected at t=%.3f (Ekin=%.3e)\n", t, Ekin);
                fclose(fts);
                free_accum(&acc);
                goto cleanup;
            }

            if (st >= burn_steps) {
                int blk = (int)((long long)(st - burn_steps) * p.n_blocks / (prod_steps + 1));
                if (blk >= p.n_blocks) blk = p.n_blocks - 1;
                sample_state(&w, &p, &acc, blk);
            }
        }

        if (st == nsteps) break;

        if (st == 0) {
            /* ETDRK2 predictor-corrector for first step */
            for (int k = 0; k < Nk; k++) {
                Q1_tmp[k][0] = E1[k] * Q1h[k][0] + phi1[k] * N1h[k][0];
                Q1_tmp[k][1] = E1[k] * Q1h[k][1] + phi1[k] * N1h[k][1];
                if (p.model == 0) {
                    Q2_tmp[k][0] = E1[k] * Q2h[k][0] + phi1[k] * N2h[k][0];
                    Q2_tmp[k][1] = E1[k] * Q2h[k][1] + phi1[k] * N2h[k][1];
                }
            }
            memcpy(N1h_prev, N1h, csz);
            if (p.model == 0) {
                memcpy(N2h_prev, N2h, csz);
                compute_rhs_q(&w, &p, Q1_tmp, Q2_tmp, N1h, N2h);
            } else {
                compute_rhs_angle(&w, &p, Q1_tmp, N1h);
            }
            for (int k = 0; k < Nk; k++) {
                Q1h[k][0] = E1[k] * Q1h[k][0] + 0.5 * phi1[k] * (N1h_prev[k][0] + N1h[k][0]);
                Q1h[k][1] = E1[k] * Q1h[k][1] + 0.5 * phi1[k] * (N1h_prev[k][1] + N1h[k][1]);
                if (p.model == 0) {
                    Q2h[k][0] = E1[k] * Q2h[k][0] + 0.5 * phi1[k] * (N2h_prev[k][0] + N2h[k][0]);
                    Q2h[k][1] = E1[k] * Q2h[k][1] + 0.5 * phi1[k] * (N2h_prev[k][1] + N2h[k][1]);
                }
            }
        } else {
            /* ETD2-AB2 step */
            for (int k = 0; k < Nk; k++) {
                Q1h[k][0] = E1[k] * Q1h[k][0] + ab_a[k] * N1h[k][0] + ab_b[k] * N1h_prev[k][0];
                Q1h[k][1] = E1[k] * Q1h[k][1] + ab_a[k] * N1h[k][1] + ab_b[k] * N1h_prev[k][1];
                if (p.model == 0) {
                    Q2h[k][0] = E1[k] * Q2h[k][0] + ab_a[k] * N2h[k][0] + ab_b[k] * N2h_prev[k][0];
                    Q2h[k][1] = E1[k] * Q2h[k][1] + ab_a[k] * N2h[k][1] + ab_b[k] * N2h_prev[k][1];
                }
            }
            memcpy(N1h_prev, N1h, csz);
            if (p.model == 0) memcpy(N2h_prev, N2h, csz);
        }
    }
    fclose(fts);
    write_outputs(&p, &acc);
    printf("DONE %s | N=%d L=%.1f lam=%.3f | samp=%d Ekin=%.4e Ndef=%.1f id_err=%.2e pow_err=%.2e\n",
           p.out_prefix, p.N, p.L, p.xi > 0 ? sqrt(p.eta / p.xi) : -1.0,
           acc.n_total, acc.sum_Ekin / (acc.n_total > 0 ? acc.n_total : 1),
           acc.sum_ndef / (acc.n_total > 0 ? acc.n_total : 1),
           acc.sum_max_id_err,
           fabs(acc.sum_Pact - (acc.sum_Dvisc + acc.sum_Dfric + acc.sum_Drot)) / (fabs(acc.sum_Pact) + 1e-30));
    free_accum(&acc);

cleanup:
    free(E1); free(E2); free(phi1); free(ab_a); free(ab_b);
    fftw_free(Q1h); fftw_free(Q2h); fftw_free(N1h); fftw_free(N2h);
    fftw_free(N1h_prev); fftw_free(N2h_prev); fftw_free(Q1_tmp); fftw_free(Q2_tmp);
    free_work(&w);
    return 0;
}
