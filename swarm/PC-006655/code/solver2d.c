/*
 * solver2d.c - High-precision 2D pseudospectral collisionless plasma turbulence solver
 *
 * Supports two exact strongly-magnetized 2D collisionless models on [0, 2*pi]^2:
 *   Model 0 (KREHM): 2-field isothermal KREHM (Liu et al. 2025 PRL Eqs. A1-A3)
 *       d_t Omega + {phi, Omega} = {psi, nabla^2 psi} + D(Omega) + F_Omega
 *       d_t Psi   + {phi, Psi}   = -rho_s^2 {psi, Omega} + D(Psi) + F_Psi
 *       Omega_k = -(2/rho_i^2)(1 - Gamma_0(k^2 rho_i^2 / 2)) phi_k
 *       Psi_k   = (1 + k^2 d_e^2) psi_k,  rho_s = rho_i / sqrt(2 * tau)
 *
 *   Model 1 (HALL4): 4-field finite-beta Hall-inertial RMHD (Fitzpatrick & Porcelli 2004)
 *       d_t omega + {phi, omega} = {psi, nabla^2 psi} + D(omega) + F_omega
 *       d_t Psi   + {phi, Psi}   = -d_i {psi, Z} + D(Psi) + F_Psi
 *       d_t Z     + {phi, Z}     = c_beta^2 ({psi, V} + d_i {psi, nabla^2 psi}) + D(Z)
 *       d_t V     + {phi, V}     = {psi, Z} + D(V)
 *       omega_k = -k^2 phi_k, Psi_k = (1 + k^2 d_e^2) psi_k, c_beta^2 = beta/(2+beta)
 *
 * Numerics:
 *   - 2/3-rule circular dealiasing (exact discrete conservation of invariants to O(dt^4))
 *   - 4th-order Integrating-Factor Runge-Kutta (IFRK4) for exact stiff hyper/hypodissipation
 *   - FFTW3 multi-threaded (strictly capped at nthreads <= 2)
 *   - Smooth Ornstein-Uhlenbeck broadband forcing (isotropic or anisotropic)
 *
 * Compile:
 *   gcc -O3 -fopenmp solver2d.c -L/lib/x86_64-linux-gnu -l:libfftw3.so.3 -l:libfftw3_threads.so.3 -lpthread -lm -o solver2d
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Minimal FFTW3 ABI declarations (no fftw3.h header needed) */
typedef double fftw_complex[2];
typedef void* fftw_plan;
extern int fftw_init_threads(void);
extern void fftw_plan_with_nthreads(int n);
extern void* fftw_malloc(size_t n);
extern void fftw_free(void* p);
extern fftw_plan fftw_plan_dft_r2c_2d(int n0, int n1, double *in, fftw_complex *out, unsigned flags);
extern fftw_plan fftw_plan_dft_c2r_2d(int n0, int n1, fftw_complex *in, double *out, unsigned flags);
extern void fftw_execute_dft_r2c(const fftw_plan p, double *in, fftw_complex *out);
extern void fftw_execute_dft_c2r(const fftw_plan p, fftw_complex *in, double *out);
extern void fftw_destroy_plan(fftw_plan p);
#define FFTW_ESTIMATE (1U << 6)
#define FFTW_MEASURE  (0U)

/* High-accuracy exp(-x)*I0(x) and 1 - exp(-x)*I0(x) to ~1e-15 */
static double gamma0_exact(double x) {
    if (x <= 0.0) return 1.0;
    if (x <= 18.0) {
        double term = 1.0;
        double sum = 1.0;
        double hx = 0.5 * x;
        double hx2 = hx * hx;
        for (int m = 1; m <= 60; m++) {
            term *= hx2 / ((double)m * (double)m);
            sum += term;
            if (term < 1e-16 * sum) break;
        }
        return exp(-x) * sum;
    } else {
        double inv = 1.0 / (8.0 * x);
        double term = 1.0;
        double sum = 1.0;
        for (int m = 1; m <= 14; m++) {
            double num = (2.0 * m - 1.0);
            term *= (num * num) * inv / (double)m;
            sum += term;
            if (fabs(term) < 1e-16 * sum) break;
        }
        return sum / sqrt(2.0 * M_PI * x);
    }
}

static double one_minus_gamma0(double x) {
    if (x <= 0.0) return 0.0;
    if (x < 1e-3) {
        /* 1 - e^{-x} I0(x) = x - 3/4 x^2 + 5/12 x^3 - 35/192 x^4 + 21/320 x^5 */
        return x * (1.0 - x * (0.75 - x * (5.0/12.0 - x * (35.0/192.0 - x * (21.0/320.0)))));
    }
    return 1.0 - gamma0_exact(x);
}

/* SplitMix64 + Box-Muller deterministic RNG */
static uint64_t rng_state = 0x123456789abcdefULL;
static inline uint64_t splitmix64(void) {
    uint64_t z = (rng_state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static inline double rand_uniform(void) {
    return ((splitmix64() >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}
static void rand_gauss_pair(double *g1, double *g2) {
    double u1 = rand_uniform();
    double u2 = rand_uniform();
    double r = sqrt(-2.0 * log(u1));
    double th = 2.0 * M_PI * u2;
    *g1 = r * cos(th);
    *g2 = r * sin(th);
}

typedef struct {
    int model;         /* 0 = KREHM, 1 = HALL4 */
    int N;             /* grid size N x N */
    int Nkh;           /* N/2 + 1 */
    int nspec;         /* N * Nkh */
    int nreal;         /* N * N */
    int nthreads;      /* <= 2 */

    /* Physical parameters */
    double rho_i;      /* KREHM ion gyroradius */
    double tau;        /* T_i0 / T_e0 */
    double rho_s;      /* rho_i / sqrt(2 * tau) */
    double d_i;        /* HALL4 ion inertial length */
    double beta;       /* HALL4 total beta = beta_i + beta_e */
    double c_beta2;    /* beta / (2 + beta) */
    double d_e;        /* electron skin depth */

    /* Dissipation */
    double nu_H;       /* hyperdissipation coefficient (-nu_H * k^(2*p)) */
    int hyper_p;       /* hyperdissipation order p (default 3 => k^6) */
    double mu_hypo;    /* hypodissipation coefficient */
    int hypo_mode;     /* 0 = smooth k^-4, 1 = sharp k <= k_hypo */
    double k_hypo;     /* reference wavenumber for hypodissipation */

    /* Forcing */
    int force_on;
    double force_amp;  /* forcing amplitude F0 */
    double tau_f;      /* OU correlation time */
    double kf_min;     /* lower forcing wavenumber */
    double kf_max;     /* upper forcing wavenumber */
    double aniso_A;    /* forcing anisotropy ky/kx ratio (1.0 = isotropic) */

    /* Initial condition */
    int init_mode;     /* 0=broadband, 1=KAW eigenmode, 2=Harris/cos tearing, 3=two-island merger, 4=decay_peak_k */
    double init_amp;
    double init_k0;
    double init_kx;
    double init_ky;
    double init_B0;    /* uniform guide/in-plane field B_y0 for KAW test */
    double init_a;     /* island parameter or sheet width */

    /* Time stepping & output */
    double t_end;
    double dt_fixed;   /* >0 for fixed dt, <=0 for adaptive CFL */
    double cfl;
    double dt_diag;
    double dt_snap;
    double t_snap_start;
    int snap_f64;      /* 0=float32, 1=float64 */
    int max_snaps;
    uint64_t seed;
    char out_dir[512];
} Params;

typedef struct {
    int N, Nkh, nspec, nreal;
    double inv_nreal;
    double *kx, *ky, *k2;
    unsigned char *dealias;
    double *G_op;      /* KREHM: (2/rho_i^2)(1-Gamma0); HALL4: k^2 */
    double *inv_G;     /* 1 / G_op */
    double *inv_1pkde2;/* 1 / (1 + k^2 d_e^2) */
    double *diss_rate; /* linear dissipation rate lambda_k <= 0 */
    double *gamma0_k;  /* Gamma0(k^2 rho_i^2 / 2) for ion velocity diagnostic */
    double *E1_buf, *E2_buf;
    double cached_dt;

    /* Forcing mask & OU state */
    int n_fmodes;
    int *f_idx;
    double *f_weight_w;
    double *f_weight_p;
    fftw_complex *F_w, *F_p;
    fftw_complex *F_w_half, *F_p_half;
    fftw_complex *F_w_next, *F_p_next;

    /* Spectral state fields */
    /* KREHM: y[0]=Omega, y[1]=Psi; HALL4: y[0]=omega, y[1]=Psi, y[2]=Z, y[3]=V */
    int nfields;
    fftw_complex *y[4];
    fftw_complex *ytmp[4];
    fftw_complex *k1[4], *k2s[4], *k3[4], *k4[4];

    /* Work arrays for FFTs */
    fftw_complex *ck_work;
    double *r_work[12];
    fftw_plan plan_r2c;
    fftw_plan plan_c2r;

    /* Current-step cached max speeds */
    double u_max, b_max;
} State;

static void init_arrays(State *S, const Params *P) {
    int N = P->N;
    int Nkh = N / 2 + 1;
    int nspec = N * Nkh;
    int nreal = N * N;
    S->N = N; S->Nkh = Nkh; S->nspec = nspec; S->nreal = nreal;
    S->inv_nreal = 1.0 / (double)nreal;
    S->nfields = (P->model == 0) ? 2 : 4;

    S->kx = (double*)calloc(nspec, sizeof(double));
    S->ky = (double*)calloc(nspec, sizeof(double));
    S->k2 = (double*)calloc(nspec, sizeof(double));
    S->dealias = (unsigned char*)calloc(nspec, sizeof(unsigned char));
    S->G_op = (double*)calloc(nspec, sizeof(double));
    S->inv_G = (double*)calloc(nspec, sizeof(double));
    S->inv_1pkde2 = (double*)calloc(nspec, sizeof(double));
    S->diss_rate = (double*)calloc(nspec, sizeof(double));
    S->gamma0_k = (double*)calloc(nspec, sizeof(double));
    S->E1_buf = (double*)calloc(nspec, sizeof(double));
    S->E2_buf = (double*)calloc(nspec, sizeof(double));
    S->cached_dt = -1.0;

    double kmax = floor((double)N / 3.0);
    double kmax2 = kmax * kmax;

    for (int ix = 0; ix < N; ix++) {
        double kx = (ix <= N/2) ? (double)ix : (double)(ix - N);
        for (int iy = 0; iy < Nkh; iy++) {
            double ky = (double)iy;
            int id = ix * Nkh + iy;
            double k2 = kx*kx + ky*ky;
            S->kx[id] = kx;
            S->ky[id] = ky;
            S->k2[id] = k2;
            S->dealias[id] = (k2 > 0.0 && k2 <= kmax2 + 1e-9) ? 1 : 0;

            if (k2 > 0.0) {
                double alpha = 0.5 * k2 * P->rho_i * P->rho_i;
                S->gamma0_k[id] = (P->rho_i > 0.0) ? gamma0_exact(alpha) : 1.0;
                if (P->model == 0) {
                    if (P->rho_i > 1e-12) {
                        S->G_op[id] = (2.0 / (P->rho_i * P->rho_i)) * one_minus_gamma0(alpha);
                    } else {
                        S->G_op[id] = k2;
                    }
                } else {
                    S->G_op[id] = k2;
                }
                S->inv_G[id] = 1.0 / S->G_op[id];
                S->inv_1pkde2[id] = 1.0 / (1.0 + k2 * P->d_e * P->d_e);

                double k2p = pow(k2, (double)P->hyper_p);
                double hyp = 0.0;
                if (P->mu_hypo > 0.0) {
                    if (P->hypo_mode == 0) {
                        /* Smooth low-k hypodissipation: mu_hypo * (k_hypo / k)^4 */
                        double rk2 = (P->k_hypo * P->k_hypo) / k2;
                        hyp = P->mu_hypo * rk2 * rk2;
                    } else {
                        /* Sharp low-k drag for k <= k_hypo */
                        if (sqrt(k2) <= P->k_hypo + 1e-9) hyp = P->mu_hypo;
                    }
                }
                S->diss_rate[id] = -(P->nu_H * k2p + hyp);
            } else {
                S->gamma0_k[id] = 1.0;
                S->G_op[id] = 0.0;
                S->inv_G[id] = 0.0;
                S->inv_1pkde2[id] = 1.0;
                S->diss_rate[id] = 0.0;
            }
        }
    }

    for (int f = 0; f < 4; f++) {
        S->y[f] = NULL; S->ytmp[f] = NULL;
        S->k1[f] = NULL; S->k2s[f] = NULL; S->k3[f] = NULL; S->k4[f] = NULL;
    }
    for (int f = 0; f < S->nfields; f++) {
        S->y[f]    = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * nspec);
        S->ytmp[f] = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * nspec);
        S->k1[f]   = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * nspec);
        S->k2s[f]  = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * nspec);
        S->k3[f]   = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * nspec);
        S->k4[f]   = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * nspec);
        memset(S->y[f], 0, sizeof(fftw_complex) * nspec);
    }

    S->F_w      = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * nspec);
    S->F_p      = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * nspec);
    S->F_w_half = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * nspec);
    S->F_p_half = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * nspec);
    S->F_w_next = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * nspec);
    S->F_p_next = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * nspec);
    memset(S->F_w, 0, sizeof(fftw_complex) * nspec);
    memset(S->F_p, 0, sizeof(fftw_complex) * nspec);
    memset(S->F_w_half, 0, sizeof(fftw_complex) * nspec);
    memset(S->F_p_half, 0, sizeof(fftw_complex) * nspec);
    memset(S->F_w_next, 0, sizeof(fftw_complex) * nspec);
    memset(S->F_p_next, 0, sizeof(fftw_complex) * nspec);

    S->ck_work = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * nspec);
    for (int i = 0; i < 12; i++) {
        S->r_work[i] = (double*)fftw_malloc(sizeof(double) * nreal);
    }

    fftw_init_threads();
    fftw_plan_with_nthreads(P->nthreads);
    S->plan_r2c = fftw_plan_dft_r2c_2d(N, N, S->r_work[0], S->ck_work, FFTW_ESTIMATE);
    S->plan_c2r = fftw_plan_dft_c2r_2d(N, N, S->ck_work, S->r_work[0], FFTW_ESTIMATE);

    /* Identify forcing modes */
    S->n_fmodes = 0;
    if (P->force_on) {
        int cap = 4096;
        S->f_idx = (int*)malloc(sizeof(int) * cap);
        S->f_weight_w = (double*)malloc(sizeof(double) * cap);
        S->f_weight_p = (double*)malloc(sizeof(double) * cap);
        double A = (P->aniso_A > 0.0) ? P->aniso_A : 1.0;
        for (int ix = 0; ix < N; ix++) {
            for (int iy = 0; iy < Nkh; iy++) {
                int id = ix * Nkh + iy;
                if (!S->dealias[id]) continue;
                /* For ky==0, only store kx > 0 and mirror kx < 0 for reality */
                if (iy == 0 && S->kx[id] <= 0.0) continue;
                double keff = sqrt(S->kx[id]*S->kx[id] + (S->ky[id]/A)*(S->ky[id]/A));
                if (keff >= P->kf_min && keff <= P->kf_max) {
                    if (S->n_fmodes >= cap) {
                        cap *= 2;
                        S->f_idx = (int*)realloc(S->f_idx, sizeof(int) * cap);
                        S->f_weight_w = (double*)realloc(S->f_weight_w, sizeof(double) * cap);
                        S->f_weight_p = (double*)realloc(S->f_weight_p, sizeof(double) * cap);
                    }
                    double ew = S->inv_G[id] + ((P->model == 0) ? (P->rho_s * P->rho_s) : 0.0);
                    double ep = S->k2[id] * S->inv_1pkde2[id]; /* |Psi_k|^2 * k^2/(1+k^2 de^2) = magnetic+Ke energy! Wait: */
                    /* Energy_B+Ke = 1/2 * k^2 (1+k^2 de^2) |psi_k|^2 = 1/2 * k^2/(1+k^2 de^2) |Psi_k|^2 */
                    S->f_idx[S->n_fmodes] = id;
                    S->f_weight_w[S->n_fmodes] = 1.0 / sqrt(ew);
                    S->f_weight_p[S->n_fmodes] = 1.0 / sqrt(ep);
                    S->n_fmodes++;
                }
            }
        }
        /* Normalize weights so physical forcing amplitude is independent of N and n_fmodes */
        double norm = (S->n_fmodes > 0) ? ((double)S->nreal / sqrt((double)S->n_fmodes)) : 0.0;
        for (int m = 0; m < S->n_fmodes; m++) {
            int id = S->f_idx[m];
            double mult = (S->ky[id] == 0.0) ? (1.0 / sqrt(2.0)) : 0.5;
            S->f_weight_w[m] *= norm * mult;
            S->f_weight_p[m] *= norm * mult;
        }
    } else {
        S->f_idx = NULL; S->f_weight_w = NULL; S->f_weight_p = NULL;
    }
}

/* Enforce conjugate symmetry on ky=0 line & zero Nyquist / dealiased modes */
static void sanitize_spec(const State *S, fftw_complex *a) {
    int N = S->N, Nkh = S->Nkh;
    a[0][0] = 0.0; a[0][1] = 0.0;
    for (int id = 0; id < S->nspec; id++) {
        if (!S->dealias[id]) { a[id][0] = 0.0; a[id][1] = 0.0; }
    }
    for (int ix = 1; ix < N/2; ix++) {
        int id1 = ix * Nkh;
        int id2 = (N - ix) * Nkh;
        double re = 0.5 * (a[id1][0] + a[id2][0]);
        double im = 0.5 * (a[id1][1] - a[id2][1]);
        a[id1][0] = re;  a[id1][1] = im;
        a[id2][0] = re;  a[id2][1] = -im;
    }
}

/* Update OU forcing over sub-step dt_sub */
static void step_ou_forcing(State *S, const Params *P, fftw_complex *Fw, fftw_complex *Fp, double dt_sub) {
    if (!P->force_on || S->n_fmodes == 0) return;
    double decay = (P->tau_f > 0.0) ? exp(-dt_sub / P->tau_f) : 0.0;
    double sigma = P->force_amp * sqrt(1.0 - decay * decay);
    int N = S->N, Nkh = S->Nkh;
    for (int m = 0; m < S->n_fmodes; m++) {
        int id = S->f_idx[m];
        double g1, g2, g3, g4;
        rand_gauss_pair(&g1, &g2);
        rand_gauss_pair(&g3, &g4);
        double sw = sigma * S->f_weight_w[m];
        double sp = sigma * S->f_weight_p[m];
        Fw[id][0] = decay * Fw[id][0] + sw * g1;
        Fw[id][1] = decay * Fw[id][1] + sw * g2;
        Fp[id][0] = decay * Fp[id][0] + sp * g3;
        Fp[id][1] = decay * Fp[id][1] + sp * g4;
        /* Mirror ky==0 mode */
        if (S->ky[id] == 0.0) {
            int ix = id / Nkh;
            int idm = (N - ix) * Nkh;
            Fw[idm][0] =  Fw[id][0]; Fw[idm][1] = -Fw[id][1];
            Fp[idm][0] =  Fp[id][0]; Fp[idm][1] = -Fp[id][1];
        }
    }
}

/* Helper: transform i*kx*f_k -> physical real, i*ky*f_k -> physical real */
static void grad_to_real(State *S, const fftw_complex *fk, double *dfdx, double *dfdy) {
    int nspec = S->nspec;
    double inv_n = S->inv_nreal;
    #pragma omp parallel for schedule(static)
    for (int id = 0; id < nspec; id++) {
        if (S->dealias[id]) {
            double kx = S->kx[id] * inv_n;
            S->ck_work[id][0] = -kx * fk[id][1];
            S->ck_work[id][1] =  kx * fk[id][0];
        } else {
            S->ck_work[id][0] = 0.0;
            S->ck_work[id][1] = 0.0;
        }
    }
    fftw_execute_dft_c2r(S->plan_c2r, S->ck_work, dfdx);

    #pragma omp parallel for schedule(static)
    for (int id = 0; id < nspec; id++) {
        if (S->dealias[id]) {
            double ky = S->ky[id] * inv_n;
            S->ck_work[id][0] = -ky * fk[id][1];
            S->ck_work[id][1] =  ky * fk[id][0];
        } else {
            S->ck_work[id][0] = 0.0;
            S->ck_work[id][1] = 0.0;
        }
    }
    fftw_execute_dft_c2r(S->plan_c2r, S->ck_work, dfdy);
}

/* Helper: transform scaled spectral array mult[id]*fk[id] gradient -> physical real */
static void grad_scaled_to_real(State *S, const fftw_complex *fk, const double *scale, double sign, double *dfdx, double *dfdy) {
    int nspec = S->nspec;
    double s_inv = sign * S->inv_nreal;
    #pragma omp parallel for schedule(static)
    for (int id = 0; id < nspec; id++) {
        if (S->dealias[id]) {
            double sc = s_inv * scale[id];
            double kx = S->kx[id] * sc;
            S->ck_work[id][0] = -kx * fk[id][1];
            S->ck_work[id][1] =  kx * fk[id][0];
        } else {
            S->ck_work[id][0] = 0.0;
            S->ck_work[id][1] = 0.0;
        }
    }
    fftw_execute_dft_c2r(S->plan_c2r, S->ck_work, dfdx);

    #pragma omp parallel for schedule(static)
    for (int id = 0; id < nspec; id++) {
        if (S->dealias[id]) {
            double sc = s_inv * scale[id];
            double ky = S->ky[id] * sc;
            S->ck_work[id][0] = -ky * fk[id][1];
            S->ck_work[id][1] =  ky * fk[id][0];
        } else {
            S->ck_work[id][0] = 0.0;
            S->ck_work[id][1] = 0.0;
        }
    }
    fftw_execute_dft_c2r(S->plan_c2r, S->ck_work, dfdy);
}

/* Compute nonlinear RHS (excluding linear dissipation, including forcing Fw, Fp if non-NULL) */
static void compute_rhs(State *S, const Params *P, fftw_complex *const y[4],
                        const fftw_complex *Fw, const fftw_complex *Fp,
                        fftw_complex *rhs[4], int update_cfl) {
    int nspec = S->nspec;
    int nreal = S->nreal;
    double inv_n = S->inv_nreal;

    /* r_work layout:
     * 0: phi_x, 1: phi_y
     * 2: Om_x,  3: Om_y
     * 4: psi_x, 5: psi_y
     * 6: lappsi_x, 7: lappsi_y
     * 8: scratch_r1, 9: scratch_r2
     * 10, 11: Z_x, Z_y (for HALL4)
     */
    double *phi_x = S->r_work[0], *phi_y = S->r_work[1];
    double *Om_x  = S->r_work[2], *Om_y  = S->r_work[3];
    double *psi_x = S->r_work[4], *psi_y = S->r_work[5];
    double *lap_x = S->r_work[6], *lap_y = S->r_work[7];
    double *buf1  = S->r_work[8], *buf2  = S->r_work[9];

    /* phi = -inv_G * Omega (since Omega_k = -G_k * phi_k) */
    grad_scaled_to_real(S, y[0], S->inv_G, -1.0, phi_x, phi_y);
    /* grad(Omega) */
    grad_to_real(S, y[0], Om_x, Om_y);
    /* psi = inv_1pkde2 * Psi */
    grad_scaled_to_real(S, y[1], S->inv_1pkde2, 1.0, psi_x, psi_y);

    /* lap(psi)_k = -k^2 * psi_k = -k^2 * inv_1pkde2 * Psi_k -> physical real grad */
    #pragma omp parallel for schedule(static)
    for (int id = 0; id < nspec; id++) {
        if (S->dealias[id]) {
            double sc = -S->k2[id] * S->inv_1pkde2[id] * inv_n;
            double kx = S->kx[id] * sc;
            S->ck_work[id][0] = -kx * y[1][id][1];
            S->ck_work[id][1] =  kx * y[1][id][0];
        } else {
            S->ck_work[id][0] = 0.0; S->ck_work[id][1] = 0.0;
        }
    }
    fftw_execute_dft_c2r(S->plan_c2r, S->ck_work, lap_x);

    #pragma omp parallel for schedule(static)
    for (int id = 0; id < nspec; id++) {
        if (S->dealias[id]) {
            double sc = -S->k2[id] * S->inv_1pkde2[id] * inv_n;
            double ky = S->ky[id] * sc;
            S->ck_work[id][0] = -ky * y[1][id][1];
            S->ck_work[id][1] =  ky * y[1][id][0];
        } else {
            S->ck_work[id][0] = 0.0; S->ck_work[id][1] = 0.0;
        }
    }
    fftw_execute_dft_c2r(S->plan_c2r, S->ck_work, lap_y);

    /* Add uniform background in-plane B_y0 (psi_0 = B0 * x => psi_x += B0) if active */
    double B0 = (P->init_mode == 1) ? P->init_B0 : 0.0;

    if (update_cfl) {
        double um2 = 0.0, bm2 = 0.0;
        #pragma omp parallel for reduction(max:um2,bm2) schedule(static)
        for (int i = 0; i < nreal; i++) {
            double u2 = phi_x[i]*phi_x[i] + phi_y[i]*phi_y[i];
            double bx = psi_y[i];
            double by = -(psi_x[i] + B0);
            double b2 = bx*bx + by*by;
            if (u2 > um2) um2 = u2;
            if (b2 > bm2) bm2 = b2;
        }
        S->u_max = sqrt(um2);
        S->b_max = sqrt(bm2);
    }

    if (P->model == 0) {
        /* KREHM:
         * rhs[0] = -{phi, Omega} + {psi, lap(psi)}
         * rhs[1] = -{phi, Psi} - rho_s^2 {psi, Omega}
         * Note: grad(Psi) = grad(psi) - d_e^2 * grad(lap(psi))
         */
        double de2 = P->d_e * P->d_e;
        double rhos2 = P->rho_s * P->rho_s;
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < nreal; i++) {
            double px = phi_x[i], py = phi_y[i];
            double ox = Om_x[i],  oy = Om_y[i];
            double sx = psi_x[i] + B0, sy = psi_y[i];
            double lx = lap_x[i], ly = lap_y[i];
            double Sx = sx - B0 - de2 * lx;
            double Sy = sy - de2 * ly;
            /* Note: for KAW background psi_0 = B0*x, Psi_0 = psi_0 since lap(psi_0)=0, so grad(Psi_total) = (Sx+B0, Sy) */
            double Sxt = Sx + B0;

            double br_phi_Om  = px * oy - py * ox;
            double br_psi_lap = sx * ly - sy * lx;
            double br_phi_Psi = px * Sy - py * Sxt;
            double br_psi_Om  = sx * oy - sy * ox;

            buf1[i] = (-br_phi_Om + br_psi_lap);
            buf2[i] = (-br_phi_Psi - rhos2 * br_psi_Om);
        }
        fftw_execute_dft_r2c(S->plan_r2c, buf1, rhs[0]);
        fftw_execute_dft_r2c(S->plan_r2c, buf2, rhs[1]);

        #pragma omp parallel for schedule(static)
        for (int id = 0; id < nspec; id++) {
            if (S->dealias[id]) {
                if (Fw) { rhs[0][id][0] += Fw[id][0]; rhs[0][id][1] += Fw[id][1]; }
                if (Fp) { rhs[1][id][0] += Fp[id][0]; rhs[1][id][1] += Fp[id][1]; }
            } else {
                rhs[0][id][0] = 0.0; rhs[0][id][1] = 0.0;
                rhs[1][id][0] = 0.0; rhs[1][id][1] = 0.0;
            }
        }
    } else {
        /* HALL4 (4-field finite-beta Hall-inertial RMHD):
         * rhs[0] = -{phi, omega} + {psi, lap(psi)}
         * rhs[1] = -{phi, Psi} - d_i {psi, Z}
         * rhs[2] = -{phi, Z} + c_beta^2 ({psi, V} + d_i {psi, lap(psi)})
         * rhs[3] = -{phi, V} + {psi, Z}
         */
        double *Z_x = S->r_work[10], *Z_y = S->r_work[11];
        grad_to_real(S, y[2], Z_x, Z_y);

        double de2 = P->d_e * P->d_e;
        double di = P->d_i;
        double cb2 = P->c_beta2;

        #pragma omp parallel for schedule(static)
        for (int i = 0; i < nreal; i++) {
            double px = phi_x[i], py = phi_y[i];
            double ox = Om_x[i],  oy = Om_y[i];
            double sx = psi_x[i] + B0, sy = psi_y[i];
            double lx = lap_x[i], ly = lap_y[i];
            double zx = Z_x[i],   zy = Z_y[i];
            double Sxt = sx - de2 * lx;
            double Sy  = sy - de2 * ly;

            double br_phi_om  = px * oy - py * ox;
            double br_psi_lap = sx * ly - sy * lx;
            double br_phi_Psi = px * Sy - py * Sxt;
            double br_psi_Z   = sx * zy - sy * zx;

            buf1[i] = (-br_phi_om + br_psi_lap);
            buf2[i] = (-br_phi_Psi - di * br_psi_Z);
        }
        fftw_execute_dft_r2c(S->plan_r2c, buf1, rhs[0]);
        fftw_execute_dft_r2c(S->plan_r2c, buf2, rhs[1]);

        /* Reuse Om_x, Om_y for V_x, V_y */
        double *V_x = Om_x, *V_y = Om_y;
        grad_to_real(S, y[3], V_x, V_y);

        #pragma omp parallel for schedule(static)
        for (int i = 0; i < nreal; i++) {
            double px = phi_x[i], py = phi_y[i];
            double sx = psi_x[i] + B0, sy = psi_y[i];
            double lx = lap_x[i], ly = lap_y[i];
            double zx = Z_x[i],   zy = Z_y[i];
            double vx = V_x[i],   vy = V_y[i];

            double br_phi_Z   = px * zy - py * zx;
            double br_psi_V   = sx * vy - sy * vx;
            double br_psi_lap = sx * ly - sy * lx;
            double br_phi_V   = px * vy - py * vx;
            double br_psi_Z   = sx * zy - sy * zx;

            buf1[i] = (-br_phi_Z + cb2 * (br_psi_V + di * br_psi_lap));
            buf2[i] = (-br_phi_V + br_psi_Z);
        }
        fftw_execute_dft_r2c(S->plan_r2c, buf1, rhs[2]);
        fftw_execute_dft_r2c(S->plan_r2c, buf2, rhs[3]);

        #pragma omp parallel for schedule(static)
        for (int id = 0; id < nspec; id++) {
            if (S->dealias[id]) {
                if (Fw) { rhs[0][id][0] += Fw[id][0]; rhs[0][id][1] += Fw[id][1]; }
                if (Fp) { rhs[1][id][0] += Fp[id][0]; rhs[1][id][1] += Fp[id][1]; }
            } else {
                for (int f = 0; f < 4; f++) {
                    rhs[f][id][0] = 0.0; rhs[f][id][1] = 0.0;
                }
            }
        }
    }
}

/* Single IFRK4 step */
static void step_ifrk4(State *S, const Params *P, double dt) {
    int nspec = S->nspec;
    int nf = S->nfields;

    /* Prepare OU forcing at t, t+dt/2, t+dt */
    if (P->force_on) {
        memcpy(S->F_w_half, S->F_w, sizeof(fftw_complex) * nspec);
        memcpy(S->F_p_half, S->F_p, sizeof(fftw_complex) * nspec);
        step_ou_forcing(S, P, S->F_w_half, S->F_p_half, 0.5 * dt);
        memcpy(S->F_w_next, S->F_w_half, sizeof(fftw_complex) * nspec);
        memcpy(S->F_p_next, S->F_p_half, sizeof(fftw_complex) * nspec);
        step_ou_forcing(S, P, S->F_w_next, S->F_p_next, 0.5 * dt);
    }

    const fftw_complex *Fw0 = P->force_on ? S->F_w      : NULL;
    const fftw_complex *Fp0 = P->force_on ? S->F_p      : NULL;
    const fftw_complex *Fwh = P->force_on ? S->F_w_half : NULL;
    const fftw_complex *Fph = P->force_on ? S->F_p_half : NULL;
    const fftw_complex *Fw1 = P->force_on ? S->F_w_next : NULL;
    const fftw_complex *Fp1 = P->force_on ? S->F_p_next : NULL;

    /* Update cached integrating factors if dt changed */
    if (fabs(dt - S->cached_dt) > 1e-15 * fmax(dt, 1e-15)) {
        #pragma omp parallel for if(nspec >= 32768) schedule(static)
        for (int id = 0; id < nspec; id++) {
            double e2 = exp(0.5 * dt * S->diss_rate[id]);
            S->E2_buf[id] = e2;
            S->E1_buf[id] = e2 * e2;
        }
        S->cached_dt = dt;
    }

    /* Stage 1 */
    compute_rhs(S, P, S->y, Fw0, Fp0, S->k1, 1);

    #pragma omp parallel for if(nspec >= 32768) schedule(static)
    for (int id = 0; id < nspec; id++) {
        double E2 = S->E2_buf[id];
        for (int f = 0; f < nf; f++) {
            S->ytmp[f][id][0] = E2 * (S->y[f][id][0] + 0.5 * dt * S->k1[f][id][0]);
            S->ytmp[f][id][1] = E2 * (S->y[f][id][1] + 0.5 * dt * S->k1[f][id][1]);
        }
    }

    /* Stage 2 */
    compute_rhs(S, P, S->ytmp, Fwh, Fph, S->k2s, 0);

    #pragma omp parallel for if(nspec >= 32768) schedule(static)
    for (int id = 0; id < nspec; id++) {
        double E2 = S->E2_buf[id];
        for (int f = 0; f < nf; f++) {
            S->ytmp[f][id][0] = E2 * S->y[f][id][0] + 0.5 * dt * S->k2s[f][id][0];
            S->ytmp[f][id][1] = E2 * S->y[f][id][1] + 0.5 * dt * S->k2s[f][id][1];
        }
    }

    /* Stage 3 */
    compute_rhs(S, P, S->ytmp, Fwh, Fph, S->k3, 0);

    #pragma omp parallel for if(nspec >= 32768) schedule(static)
    for (int id = 0; id < nspec; id++) {
        double E2 = S->E2_buf[id];
        double E1 = S->E1_buf[id];
        for (int f = 0; f < nf; f++) {
            S->ytmp[f][id][0] = E1 * S->y[f][id][0] + dt * E2 * S->k3[f][id][0];
            S->ytmp[f][id][1] = E1 * S->y[f][id][1] + dt * E2 * S->k3[f][id][1];
        }
    }

    /* Stage 4 */
    compute_rhs(S, P, S->ytmp, Fw1, Fp1, S->k4, 0);

    /* Combine */
    double dt6 = dt / 6.0;
    #pragma omp parallel for if(nspec >= 32768) schedule(static)
    for (int id = 0; id < nspec; id++) {
        if (S->dealias[id]) {
            double E2 = S->E2_buf[id];
            double E1 = S->E1_buf[id];
            for (int f = 0; f < nf; f++) {
                S->y[f][id][0] = E1 * S->y[f][id][0] + dt6 * (
                    E1 * S->k1[f][id][0] + 2.0 * E2 * (S->k2s[f][id][0] + S->k3[f][id][0]) + S->k4[f][id][0]);
                S->y[f][id][1] = E1 * S->y[f][id][1] + dt6 * (
                    E1 * S->k1[f][id][1] + 2.0 * E2 * (S->k2s[f][id][1] + S->k3[f][id][1]) + S->k4[f][id][1]);
            }
        } else {
            for (int f = 0; f < nf; f++) {
                S->y[f][id][0] = 0.0; S->y[f][id][1] = 0.0;
            }
        }
    }

    if (P->force_on) {
        memcpy(S->F_w, S->F_w_next, sizeof(fftw_complex) * nspec);
        memcpy(S->F_p, S->F_p_next, sizeof(fftw_complex) * nspec);
    }
}

/* Compute comprehensive diagnostics (energies, invariants, injection/dissipation rates, spectra) */
typedef struct {
    double W_tot, U_mag, K_i, K_e, Y_den;
    double H_c, A_g;
    double b_rms, u_rms, j_rms;
    double lambda_c, lambda_T;
    double eps_inj, eps_hyper, eps_hypo;
} Diag;

static Diag compute_diag(const State *S, const Params *P) {
    Diag D;
    memset(&D, 0, sizeof(D));
    int N = S->N, Nkh = S->Nkh;
    double inv_n2 = S->inv_nreal * S->inv_nreal; /* Parseval factor for domain average */

    double U = 0, Ki = 0, Ke = 0, Y = 0, Hc = 0, Ag = 0;
    double j2 = 0, u2 = 0, sum_kinv_EB = 0;
    double eps_inj = 0, eps_hyp = 0, eps_hyo = 0;

    for (int ix = 0; ix < N; ix++) {
        for (int iy = 0; iy < Nkh; iy++) {
            int id = ix * Nkh + iy;
            if (!S->dealias[id]) continue;
            double mult = (iy == 0 || iy == N/2) ? 1.0 : 2.0;
            double wt = mult * inv_n2;
            double k2 = S->k2[id];
            double k = sqrt(k2);
            double inv1 = S->inv_1pkde2[id];

            double om_r = S->y[0][id][0], om_i = S->y[0][id][1];
            double om2 = om_r*om_r + om_i*om_i;
            double Ps_r = S->y[1][id][0], Ps_i = S->y[1][id][1];
            double Ps2 = Ps_r*Ps_r + Ps_i*Ps_i;
            double psi_r = Ps_r * inv1, psi_i = Ps_i * inv1;
            double psi2 = psi_r*psi_r + psi_i*psi_i;

            double phi_r = -S->inv_G[id] * om_r, phi_i = -S->inv_G[id] * om_i;
            double phi2 = phi_r*phi_r + phi_i*phi_i;

            double dU  = 0.5 * wt * k2 * psi2;
            double dKe = 0.5 * wt * P->d_e * P->d_e * k2 * k2 * psi2;
            double dKi = 0.5 * wt * S->inv_G[id] * om2;
            double dY  = 0.0;

            if (P->model == 0) {
                dY = 0.5 * wt * P->rho_s * P->rho_s * om2;
                Hc += wt * (om_r * Ps_r + om_i * Ps_i);
                Ag += 0.5 * wt * (Ps2 + P->rho_s * P->rho_s * P->d_e * P->d_e * om2);
            } else {
                double Zr = S->y[2][id][0], Zi = S->y[2][id][1];
                double Vr = S->y[3][id][0], Vi = S->y[3][id][1];
                double Z2 = Zr*Zr + Zi*Zi;
                double V2 = Vr*Vr + Vi*Vi;
                dY = 0.5 * wt * (Z2 / P->c_beta2 + V2);
                Hc += wt * (om_r * Ps_r + om_i * Ps_i);
                Ag += 0.5 * wt * Ps2;
            }

            U  += dU;
            Ke += dKe;
            Ki += dKi;
            Y  += dY;
            j2 += wt * k2 * k2 * psi2;
            u2 += wt * k2 * phi2;
            sum_kinv_EB += dU / k;

            /* Exact energy dissipation rates */
            double k2p = pow(k2, (double)P->hyper_p);
            double r_hyper = P->nu_H * k2p;
            double r_hypo = 0.0;
            if (P->mu_hypo > 0.0) {
                if (P->hypo_mode == 0) {
                    double rk2 = (P->k_hypo * P->k_hypo) / k2;
                    r_hypo = P->mu_hypo * rk2 * rk2;
                } else if (k <= P->k_hypo + 1e-9) {
                    r_hypo = P->mu_hypo;
                }
            }
            double dE_mode = dU + dKe + dKi + dY;
            eps_hyp += 2.0 * r_hyper * dE_mode;
            eps_hyo += 2.0 * r_hypo  * dE_mode;

            if (P->force_on) {
                double c_om = S->inv_G[id] + ((P->model == 0) ? P->rho_s * P->rho_s : 0.0);
                double inj_om = wt * c_om * (om_r * S->F_w[id][0] + om_i * S->F_w[id][1]);
                double inj_ps = wt * k2 * (psi_r * S->F_p[id][0] + psi_i * S->F_p[id][1]);
                eps_inj += inj_om + inj_ps;
            }
        }
    }

    D.U_mag = U; D.K_i = Ki; D.K_e = Ke; D.Y_den = Y;
    D.W_tot = U + Ki + Ke + Y;
    D.H_c = Hc; D.A_g = Ag;
    D.b_rms = sqrt(2.0 * U);
    D.u_rms = sqrt(u2);
    D.j_rms = sqrt(j2);
    D.lambda_c = (U > 0.0) ? (sum_kinv_EB / U) : 0.0;
    D.lambda_T = (j2 > 0.0) ? sqrt(2.0 * U / j2) : 0.0;
    D.eps_inj = eps_inj;
    D.eps_hyper = eps_hyp;
    D.eps_hypo = eps_hyo;
    return D;
}

/* Save real-space snapshot: psi, Omega (or omega), phi, Ez_exact = -d_t psi (plus Z, V if HALL4) */
static void save_snapshot(State *S, const Params *P, int snap_id, double t) {
    int nspec = S->nspec, nreal = S->nreal;
    char fname[640];
    snprintf(fname, sizeof(fname), "%s/snap_%04d.bin", P->out_dir, snap_id);
    FILE *fp = fopen(fname, "wb");
    if (!fp) { fprintf(stderr, "Cannot open %s\n", fname); return; }

    /* Compute exact instantaneous RHS (without forcing? Include full d_t Psi = rhs_nl + diss*Psi + F_p) */
    const fftw_complex *Fw = P->force_on ? S->F_w : NULL;
    const fftw_complex *Fp = P->force_on ? S->F_p : NULL;
    compute_rhs(S, P, S->y, Fw, Fp, S->k1, 0);

    int nout = (P->model == 0) ? 4 : 6;
    /* Header: magic, model, N, nout, f64, t, rho_i, rho_s, d_i, beta, d_e */
    int32_t hdr_i[5] = { 0x4B524548, P->model, P->N, nout, P->snap_f64 };
    double  hdr_d[6] = { t, P->rho_i, P->rho_s, P->d_i, P->beta, P->d_e };
    fwrite(hdr_i, sizeof(int32_t), 5, fp);
    fwrite(hdr_d, sizeof(double),  6, fp);

    /* Helper lambda-style block to write one spectral array as physical real space */
    double inv_n = S->inv_nreal;
    float *fbuf = P->snap_f64 ? NULL : (float*)malloc(sizeof(float) * nreal);

    /* Field 0: psi */
    for (int id = 0; id < nspec; id++) {
        S->ck_work[id][0] = S->dealias[id] ? S->y[1][id][0] * S->inv_1pkde2[id] * inv_n : 0.0;
        S->ck_work[id][1] = S->dealias[id] ? S->y[1][id][1] * S->inv_1pkde2[id] * inv_n : 0.0;
    }
    fftw_execute_dft_c2r(S->plan_c2r, S->ck_work, S->r_work[0]);
    if (P->snap_f64) fwrite(S->r_work[0], sizeof(double), nreal, fp);
    else { for (int i=0;i<nreal;i++) fbuf[i]=(float)S->r_work[0][i]; fwrite(fbuf, sizeof(float), nreal, fp); }

    /* Field 1: Omega (or omega) */
    for (int id = 0; id < nspec; id++) {
        S->ck_work[id][0] = S->dealias[id] ? S->y[0][id][0] * inv_n : 0.0;
        S->ck_work[id][1] = S->dealias[id] ? S->y[0][id][1] * inv_n : 0.0;
    }
    fftw_execute_dft_c2r(S->plan_c2r, S->ck_work, S->r_work[0]);
    if (P->snap_f64) fwrite(S->r_work[0], sizeof(double), nreal, fp);
    else { for (int i=0;i<nreal;i++) fbuf[i]=(float)S->r_work[0][i]; fwrite(fbuf, sizeof(float), nreal, fp); }

    /* Field 2: phi = -inv_G * Omega */
    for (int id = 0; id < nspec; id++) {
        S->ck_work[id][0] = S->dealias[id] ? -S->inv_G[id] * S->y[0][id][0] * inv_n : 0.0;
        S->ck_work[id][1] = S->dealias[id] ? -S->inv_G[id] * S->y[0][id][1] * inv_n : 0.0;
    }
    fftw_execute_dft_c2r(S->plan_c2r, S->ck_work, S->r_work[0]);
    if (P->snap_f64) fwrite(S->r_work[0], sizeof(double), nreal, fp);
    else { for (int i=0;i<nreal;i++) fbuf[i]=(float)S->r_work[0][i]; fwrite(fbuf, sizeof(float), nreal, fp); }

    /* Field 3: Ez = -d_t psi = -inv_1pkde2 * (rhs_nl_Psi + diss_rate * Psi) */
    for (int id = 0; id < nspec; id++) {
        if (S->dealias[id]) {
            double dtPsi_r = S->k1[1][id][0] + S->diss_rate[id] * S->y[1][id][0];
            double dtPsi_i = S->k1[1][id][1] + S->diss_rate[id] * S->y[1][id][1];
            S->ck_work[id][0] = -S->inv_1pkde2[id] * dtPsi_r * inv_n;
            S->ck_work[id][1] = -S->inv_1pkde2[id] * dtPsi_i * inv_n;
        } else {
            S->ck_work[id][0] = 0.0; S->ck_work[id][1] = 0.0;
        }
    }
    fftw_execute_dft_c2r(S->plan_c2r, S->ck_work, S->r_work[0]);
    if (P->snap_f64) fwrite(S->r_work[0], sizeof(double), nreal, fp);
    else { for (int i=0;i<nreal;i++) fbuf[i]=(float)S->r_work[0][i]; fwrite(fbuf, sizeof(float), nreal, fp); }

    if (P->model == 1) {
        /* Field 4: Z */
        for (int id = 0; id < nspec; id++) {
            S->ck_work[id][0] = S->dealias[id] ? S->y[2][id][0] * inv_n : 0.0;
            S->ck_work[id][1] = S->dealias[id] ? S->y[2][id][1] * inv_n : 0.0;
        }
        fftw_execute_dft_c2r(S->plan_c2r, S->ck_work, S->r_work[0]);
        if (P->snap_f64) fwrite(S->r_work[0], sizeof(double), nreal, fp);
        else { for (int i=0;i<nreal;i++) fbuf[i]=(float)S->r_work[0][i]; fwrite(fbuf, sizeof(float), nreal, fp); }

        /* Field 5: V */
        for (int id = 0; id < nspec; id++) {
            S->ck_work[id][0] = S->dealias[id] ? S->y[3][id][0] * inv_n : 0.0;
            S->ck_work[id][1] = S->dealias[id] ? S->y[3][id][1] * inv_n : 0.0;
        }
        fftw_execute_dft_c2r(S->plan_c2r, S->ck_work, S->r_work[0]);
        if (P->snap_f64) fwrite(S->r_work[0], sizeof(double), nreal, fp);
        else { for (int i=0;i<nreal;i++) fbuf[i]=(float)S->r_work[0][i]; fwrite(fbuf, sizeof(float), nreal, fp); }
    }

    if (fbuf) free(fbuf);
    fclose(fp);
}

/* Save 1D isotropic spectra at end of run */
static void save_spectra(const State *S, const Params *P, const char *fname) {
    int N = S->N, Nkh = S->Nkh;
    int kbins = N / 3 + 2;
    double *EB = (double*)calloc(kbins, sizeof(double));
    double *EKi = (double*)calloc(kbins, sizeof(double));
    double *EKe = (double*)calloc(kbins, sizeof(double));
    double *EY = (double*)calloc(kbins, sizeof(double));
    double inv_n2 = S->inv_nreal * S->inv_nreal;

    for (int ix = 0; ix < N; ix++) {
        for (int iy = 0; iy < Nkh; iy++) {
            int id = ix * Nkh + iy;
            if (!S->dealias[id]) continue;
            double mult = (iy == 0 || iy == N/2) ? 1.0 : 2.0;
            double wt = mult * inv_n2;
            double k2 = S->k2[id];
            int kb = (int)(sqrt(k2) + 0.5);
            if (kb < 1 || kb >= kbins) continue;

            double om2 = S->y[0][id][0]*S->y[0][id][0] + S->y[0][id][1]*S->y[0][id][1];
            double Ps2 = S->y[1][id][0]*S->y[1][id][0] + S->y[1][id][1]*S->y[1][id][1];
            double psi2 = Ps2 * S->inv_1pkde2[id] * S->inv_1pkde2[id];

            EB[kb]  += 0.5 * wt * k2 * psi2;
            EKe[kb] += 0.5 * wt * P->d_e * P->d_e * k2 * k2 * psi2;
            EKi[kb] += 0.5 * wt * S->inv_G[id] * om2;
            if (P->model == 0) {
                EY[kb] += 0.5 * wt * P->rho_s * P->rho_s * om2;
            } else {
                double Z2 = S->y[2][id][0]*S->y[2][id][0] + S->y[2][id][1]*S->y[2][id][1];
                double V2 = S->y[3][id][0]*S->y[3][id][0] + S->y[3][id][1]*S->y[3][id][1];
                EY[kb] += 0.5 * wt * (Z2 / P->c_beta2 + V2);
            }
        }
    }
    FILE *fp = fopen(fname, "w");
    fprintf(fp, "k,EB,EKi,EKe,EY\n");
    for (int kb = 1; kb < kbins; kb++) {
        if (EB[kb] + EKi[kb] + EKe[kb] + EY[kb] > 0.0) {
            fprintf(fp, "%d,%.10e,%.10e,%.10e,%.10e\n", kb, EB[kb], EKi[kb], EKe[kb], EY[kb]);
        }
    }
    fclose(fp);
    free(EB); free(EKi); free(EKe); free(EY);
}

/* Initial conditions */
static void init_fields(State *S, const Params *P) {
    int N = S->N, Nkh = S->Nkh, nreal = S->nreal;
    double dx = 2.0 * M_PI / (double)N;

    if (P->init_mode == 0) {
        /* Broadband random-phase Alfvénic fluctuations in [kf_min, kf_max] */
        double A = (P->aniso_A > 0.0) ? P->aniso_A : 1.0;
        for (int ix = 0; ix < N; ix++) {
            for (int iy = 0; iy < Nkh; iy++) {
                int id = ix * Nkh + iy;
                if (!S->dealias[id]) continue;
                if (iy == 0 && S->kx[id] <= 0.0) continue;
                double keff = sqrt(S->kx[id]*S->kx[id] + (S->ky[id]/A)*(S->ky[id]/A));
                if (keff >= P->kf_min && keff <= P->kf_max) {
                    double g1, g2, g3, g4;
                    rand_gauss_pair(&g1, &g2);
                    rand_gauss_pair(&g3, &g4);
                    double k = sqrt(S->k2[id]);
                    double c_om = sqrt(S->inv_G[id] + ((P->model == 0) ? P->rho_s*P->rho_s : 0.0));
                    double c_ps = k * sqrt(S->inv_1pkde2[id]);
                    S->y[0][id][0] = g1 / c_om;
                    S->y[0][id][1] = g2 / c_om;
                    S->y[1][id][0] = g3 / c_ps;
                    S->y[1][id][1] = g4 / c_ps;
                    if (iy == 0) {
                        int idm = (N - ix) * Nkh;
                        S->y[0][idm][0] =  S->y[0][id][0]; S->y[0][idm][1] = -S->y[0][id][1];
                        S->y[1][idm][0] =  S->y[1][id][0]; S->y[1][idm][1] = -S->y[1][id][1];
                    }
                }
            }
        }
        sanitize_spec(S, S->y[0]);
        sanitize_spec(S, S->y[1]);
        /* Rescale to target b_rms = init_amp */
        Diag D = compute_diag(S, P);
        if (D.b_rms > 0.0 && P->init_amp > 0.0) {
            double sc = P->init_amp / D.b_rms;
            for (int id = 0; id < S->nspec; id++) {
                S->y[0][id][0] *= sc; S->y[0][id][1] *= sc;
                S->y[1][id][0] *= sc; S->y[1][id][1] *= sc;
            }
        }
    } else if (P->init_mode == 1) {
        /* Single linear KAW eigenmode on uniform B_y0 = init_B0 */
        int ikx = (int)round(P->init_kx);
        int iky = (int)round(P->init_ky);
        int ix = (ikx >= 0) ? ikx : (N + ikx);
        int id = ix * Nkh + iky;
        double k2 = S->k2[id];
        double wA = (double)iky * P->init_B0;
        double amp = P->init_amp * (double)nreal; /* rfft normalization */

        if (P->model == 0) {
            double w2 = (k2 * (1.0 + P->rho_s*P->rho_s * S->G_op[id])) / (S->G_op[id] * (1.0 + k2 * P->d_e*P->d_e)) * wA * wA;
            double omega = sqrt(w2);
            /* psi = amp, phi = -(wA * k^2)/(omega * G) * psi, Omega = -G * phi = (wA * k^2 / omega) * psi */
            S->y[1][id][0] = amp * (1.0 + k2 * P->d_e * P->d_e);
            S->y[0][id][0] = (wA * k2 / omega) * amp;
        } else {
            /* HALL4 exact KAW/fast branch (larger root of dispersion quadratic) */
            double A_q = 1.0 + k2 * P->d_e * P->d_e;
            double B_q = -(wA*wA) * (1.0 + P->c_beta2 * A_q + P->c_beta2 * P->d_i * P->d_i * k2);
            double C_q = P->c_beta2 * wA*wA*wA*wA;
            double w2 = (-B_q + sqrt(B_q*B_q - 4.0*A_q*C_q)) / (2.0 * A_q);
            double omega = sqrt(w2);
            S->y[1][id][0] = amp * A_q;
            /* phi = -(wA/omega)*psi => omega_vort = -k^2 phi = (k^2 wA / omega)*psi */
            S->y[0][id][0] = (k2 * wA / omega) * amp;
            /* Z = (c_beta^2 d_i wA k^2 omega)/(omega^2 - c_beta^2 wA^2) * psi */
            double Zamp = (P->c_beta2 * P->d_i * wA * k2 * omega) / (w2 - P->c_beta2 * wA*wA) * amp;
            S->y[2][id][0] = Zamp;
            S->y[3][id][0] = -(wA / omega) * Zamp;
        }
        sanitize_spec(S, S->y[0]);
        sanitize_spec(S, S->y[1]);
        if (P->model == 1) { sanitize_spec(S, S->y[2]); sanitize_spec(S, S->y[3]); }
    } else if (P->init_mode == 2) {
        /* Single sinusoidal current sheet tearing test: psi0(x) = (B0/k0)*cos(k0*x) + eps*cos(ky*y) */
        double k0 = (P->init_k0 > 0.0) ? P->init_k0 : 1.0;
        double ky = (P->init_ky > 0.0) ? P->init_ky : 1.0;
        double B0 = (P->init_B0 > 0.0) ? P->init_B0 : 1.0;
        double eps = P->init_amp;
        double *psi_r = S->r_work[0];
        for (int ix = 0; ix < N; ix++) {
            double x = ix * dx;
            for (int iy = 0; iy < N; iy++) {
                double y = iy * dx;
                /* Equilibrium psi_eq(x) = (B0/k0)*cos(k0*x) has B_y = -dpsi/dx = B0*sin(k0*x), Jz = B0*k0*cos(k0*x) */
                /* Small tearing seed: eps * cos(ky * y) */
                psi_r[ix * N + iy] = (B0 / k0) * cos(k0 * x) + eps * cos(ky * y);
            }
        }
        fftw_execute_dft_r2c(S->plan_r2c, psi_r, S->y[1]);
        for (int id = 0; id < S->nspec; id++) {
            double fac = (1.0 + S->k2[id] * P->d_e * P->d_e);
            S->y[1][id][0] *= fac;
            S->y[1][id][1] *= fac;
        }
        sanitize_spec(S, S->y[1]);
    } else if (P->init_mode == 3) {
        /* Liu et al. (2025 PRL) two-island coalescence benchmark */
        double a = (P->init_a > 0.0) ? P->init_a : 1.5;
        double A0 = (P->init_amp > 0.0) ? P->init_amp : 0.4;
        double L = 2.0 * M_PI;
        double *psi_r = S->r_work[0];
        for (int ix = 0; ix < N; ix++) {
            double x = ix * dx;
            for (int iy = 0; iy < N; iy++) {
                double y = iy * dx;
                /* Periodic image sum for two closely-spaced Gaussian islands (R ~ 0.55) merging at x=0.5L */
                double val = 0.0;
                for (int px = -1; px <= 1; px++) {
                    for (int py = -1; py <= 1; py++) {
                        double dx1 = (x - 0.36*L + px*L);
                        double dx2 = (x - 0.64*L + px*L);
                        double dy1 = (y - 0.50*L + py*L);
                        val += A0 * exp(-a*a*(dx1*dx1 + dy1*dy1))
                             + A0 * exp(-a*a*(dx2*dx2 + dy1*dy1));
                    }
                }
                psi_r[ix * N + iy] = val;
            }
        }
        fftw_execute_dft_r2c(S->plan_r2c, psi_r, S->y[1]);
        for (int id = 0; id < S->nspec; id++) {
            double fac = (1.0 + S->k2[id] * P->d_e * P->d_e);
            S->y[1][id][0] *= fac;
            S->y[1][id][1] *= fac;
        }
        sanitize_spec(S, S->y[1]);
    } else if (P->init_mode == 4) {
        /* Decaying turbulence peaked at kc (Liu+2025 Eq. p.4 / Khan+2026) */
        double kc = (P->init_k0 > 0.0) ? P->init_k0 : 16.0;
        for (int ix = 0; ix < N; ix++) {
            for (int iy = 0; iy < Nkh; iy++) {
                int id = ix * Nkh + iy;
                if (!S->dealias[id]) continue;
                if (iy == 0 && S->kx[id] <= 0.0) continue;
                double k = sqrt(S->k2[id]);
                double rk4 = pow(k / kc, 4.0);
                double env = (k <= kc) ? rk4 : (rk4 * exp(1.0 - rk4));
                if (env < 1e-12) continue;
                double ph1 = 2.0 * M_PI * rand_uniform();
                S->y[1][id][0] = env * cos(ph1) * (1.0 + S->k2[id] * P->d_e * P->d_e);
                S->y[1][id][1] = env * sin(ph1) * (1.0 + S->k2[id] * P->d_e * P->d_e);
                /* Optional Alfvénic velocity if init_a > 0 */
                if (P->init_a > 0.0) {
                    double ph2 = 2.0 * M_PI * rand_uniform();
                    double c_om = sqrt(S->inv_G[id] + ((P->model == 0) ? P->rho_s*P->rho_s : 0.0));
                    double bmag = k * env;
                    S->y[0][id][0] = P->init_a * (bmag / c_om) * cos(ph2);
                    S->y[0][id][1] = P->init_a * (bmag / c_om) * sin(ph2);
                }
                if (iy == 0) {
                    int idm = (N - ix) * Nkh;
                    S->y[1][idm][0] =  S->y[1][id][0]; S->y[1][idm][1] = -S->y[1][id][1];
                    S->y[0][idm][0] =  S->y[0][id][0]; S->y[0][idm][1] = -S->y[0][id][1];
                }
            }
        }
        sanitize_spec(S, S->y[0]);
        sanitize_spec(S, S->y[1]);
        Diag D = compute_diag(S, P);
        if (D.b_rms > 0.0 && P->init_amp > 0.0) {
            double sc = P->init_amp / D.b_rms;
            for (int id = 0; id < S->nspec; id++) {
                S->y[0][id][0] *= sc; S->y[0][id][1] *= sc;
                S->y[1][id][0] *= sc; S->y[1][id][1] *= sc;
            }
        }
    }
}

static void parse_args(int argc, char **argv, Params *P) {
    /* Defaults */
    P->model = 0;
    P->N = 256;
    P->nthreads = 2;
    P->rho_i = 0.25;
    P->tau = 1.0;
    P->d_i = 0.5;
    P->beta = 1.0;
    P->d_e = 0.03;
    P->nu_H = 1e-10;
    P->hyper_p = 3;
    P->mu_hypo = 0.0;
    P->hypo_mode = 0;
    P->k_hypo = 2.0;
    P->force_on = 0;
    P->force_amp = 0.0;
    P->tau_f = 0.1;
    P->kf_min = 3.5;
    P->kf_max = 5.5;
    P->aniso_A = 1.0;
    P->init_mode = 0;
    P->init_amp = 0.2;
    P->init_k0 = 1.0;
    P->init_kx = 2.0;
    P->init_ky = 1.0;
    P->init_B0 = 1.0;
    P->init_a = 1.5;
    P->t_end = 5.0;
    P->dt_fixed = -1.0;
    P->cfl = 0.45;
    P->dt_diag = 0.05;
    P->dt_snap = 0.5;
    P->t_snap_start = 0.0;
    P->snap_f64 = 0;
    P->max_snaps = 200;
    P->seed = 42;
    strcpy(P->out_dir, "run_out");

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--model") && i+1<argc)       P->model = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--N") && i+1<argc)      P->N = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--threads") && i+1<argc) P->nthreads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--rho_i") && i+1<argc)  P->rho_i = atof(argv[++i]);
        else if (!strcmp(argv[i], "--tau") && i+1<argc)    P->tau = atof(argv[++i]);
        else if (!strcmp(argv[i], "--d_i") && i+1<argc)    P->d_i = atof(argv[++i]);
        else if (!strcmp(argv[i], "--beta") && i+1<argc)   P->beta = atof(argv[++i]);
        else if (!strcmp(argv[i], "--d_e") && i+1<argc)    P->d_e = atof(argv[++i]);
        else if (!strcmp(argv[i], "--nu_H") && i+1<argc)   P->nu_H = atof(argv[++i]);
        else if (!strcmp(argv[i], "--hyper_p") && i+1<argc) P->hyper_p = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--mu_hypo") && i+1<argc) P->mu_hypo = atof(argv[++i]);
        else if (!strcmp(argv[i], "--hypo_mode") && i+1<argc) P->hypo_mode = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--k_hypo") && i+1<argc) P->k_hypo = atof(argv[++i]);
        else if (!strcmp(argv[i], "--force") && i+1<argc)  P->force_on = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--force_amp") && i+1<argc) P->force_amp = atof(argv[++i]);
        else if (!strcmp(argv[i], "--tau_f") && i+1<argc)  P->tau_f = atof(argv[++i]);
        else if (!strcmp(argv[i], "--kf_min") && i+1<argc) P->kf_min = atof(argv[++i]);
        else if (!strcmp(argv[i], "--kf_max") && i+1<argc) P->kf_max = atof(argv[++i]);
        else if (!strcmp(argv[i], "--aniso_A") && i+1<argc) P->aniso_A = atof(argv[++i]);
        else if (!strcmp(argv[i], "--init") && i+1<argc)   P->init_mode = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--init_amp") && i+1<argc) P->init_amp = atof(argv[++i]);
        else if (!strcmp(argv[i], "--init_k0") && i+1<argc) P->init_k0 = atof(argv[++i]);
        else if (!strcmp(argv[i], "--init_kx") && i+1<argc) P->init_kx = atof(argv[++i]);
        else if (!strcmp(argv[i], "--init_ky") && i+1<argc) P->init_ky = atof(argv[++i]);
        else if (!strcmp(argv[i], "--init_B0") && i+1<argc) P->init_B0 = atof(argv[++i]);
        else if (!strcmp(argv[i], "--init_a") && i+1<argc) P->init_a = atof(argv[++i]);
        else if (!strcmp(argv[i], "--t_end") && i+1<argc)  P->t_end = atof(argv[++i]);
        else if (!strcmp(argv[i], "--dt") && i+1<argc)     P->dt_fixed = atof(argv[++i]);
        else if (!strcmp(argv[i], "--cfl") && i+1<argc)    P->cfl = atof(argv[++i]);
        else if (!strcmp(argv[i], "--dt_diag") && i+1<argc) P->dt_diag = atof(argv[++i]);
        else if (!strcmp(argv[i], "--dt_snap") && i+1<argc) P->dt_snap = atof(argv[++i]);
        else if (!strcmp(argv[i], "--t_snap_start") && i+1<argc) P->t_snap_start = atof(argv[++i]);
        else if (!strcmp(argv[i], "--snap_f64") && i+1<argc) P->snap_f64 = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--max_snaps") && i+1<argc) P->max_snaps = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--seed") && i+1<argc)   P->seed = (uint64_t)atoll(argv[++i]);
        else if (!strcmp(argv[i], "--out") && i+1<argc)    strncpy(P->out_dir, argv[++i], 511);
    }

    if (P->nthreads > 2) P->nthreads = 2;
    if (P->nthreads < 1) P->nthreads = 1;
    P->rho_s = P->rho_i / sqrt(2.0 * P->tau);
    P->c_beta2 = P->beta / (2.0 + P->beta);
}

int main(int argc, char **argv) {
    Params P;
    parse_args(argc, argv, &P);
    omp_set_num_threads(P.nthreads);
    rng_state = P.seed ^ 0x9e3779b97f4a7c15ULL;

    State S;
    init_arrays(&S, &P);
    init_fields(&S, &P);

    /* Ensure output directory exists */
    char cmd[600];
    snprintf(cmd, sizeof(cmd), "mkdir -p \"%s\"", P.out_dir);
    if (system(cmd) != 0) fprintf(stderr, "mkdir warning\n");

    char ts_path[600];
    snprintf(ts_path, sizeof(ts_path), "%s/timeseries.csv", P.out_dir);
    FILE *fts = fopen(ts_path, "w");
    fprintf(fts, "t,W_tot,U_mag,K_i,K_e,Y_den,H_c,A_g,b_rms,u_rms,j_rms,lambda_c,lambda_T,eps_inj,eps_hyper,eps_hypo,dt\n");

    /* For validation modes 1 & 2, also log exact Fourier mode amplitude */
    FILE *fmode = NULL;
    int mon_id = 0;
    if (P.init_mode == 1 || P.init_mode == 2) {
        char mpath[600];
        snprintf(mpath, sizeof(mpath), "%s/mode_trace.csv", P.out_dir);
        fmode = fopen(mpath, "w");
        fprintf(fmode, "t,psi_re,psi_im,psi_abs,om_re,om_im\n");
        int ikx = (P.init_mode == 1) ? (int)round(P.init_kx) : 0;
        int iky = (int)round(P.init_ky);
        int ix = (ikx >= 0) ? ikx : (P.N + ikx);
        mon_id = ix * S.Nkh + iky;
    }

    /* For mode 3 (two-island coalescence), log exact X-point and O-point flux */
    FILE *fcoal = NULL;
    if (P.init_mode == 3) {
        char cpath[600];
        snprintf(cpath, sizeof(cpath), "%s/coalescence.csv", P.out_dir);
        fcoal = fopen(cpath, "w");
        fprintf(fcoal, "t,psi_X,psi_O,dpsi,Jz_X,Ez_X\n");
    }

    double t = 0.0;
    double next_diag = 0.0;
    double next_snap = P.t_snap_start;
    int snap_id = 0;
    int step = 0;
    double kmax = floor((double)P.N / 3.0);

    /* Effective dispersive scale rho_* for wave CFL */
    double rho_star = (P.model == 0) ? (sqrt(1.0 + P.tau) * P.rho_s) : (sqrt(P.c_beta2) * P.d_i);
    double disp_fac = (P.d_e > 1e-12) ? sqrt(1.0 + (rho_star / P.d_e) * (rho_star / P.d_e)) : (1.0 + kmax * rho_star);

    /* Initial CFL estimate */
    compute_rhs(&S, &P, S.y, NULL, NULL, S.k1, 1);
    double dt = (P.dt_fixed > 0.0) ? P.dt_fixed : 1e-3;
    if (P.dt_fixed <= 0.0) {
        double v_fast = fmax(S.u_max, S.b_max * disp_fac);
        if (v_fast < 1e-6) v_fast = 1.0;
        dt = P.cfl / (kmax * v_fast);
        if (dt > 0.02) dt = 0.02;
    }

    while (t <= P.t_end + 1e-12) {
        if (t >= next_diag - 1e-12) {
            Diag D = compute_diag(&S, &P);
            fprintf(fts, "%.8e,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    t, D.W_tot, D.U_mag, D.K_i, D.K_e, D.Y_den, D.H_c, D.A_g,
                    D.b_rms, D.u_rms, D.j_rms, D.lambda_c, D.lambda_T,
                    D.eps_inj, D.eps_hyper, D.eps_hypo, dt);
            if (fmode) {
                double pr = S.y[1][mon_id][0] * S.inv_1pkde2[mon_id] * S.inv_nreal;
                double pi = S.y[1][mon_id][1] * S.inv_1pkde2[mon_id] * S.inv_nreal;
                double or_ = S.y[0][mon_id][0] * S.inv_nreal;
                double oi_ = S.y[0][mon_id][1] * S.inv_nreal;
                fprintf(fmode, "%.8e,%.12e,%.12e,%.12e,%.12e,%.12e\n", t, pr, pi, hypot(pr, pi), or_, oi_);
            }
            if (fcoal) {
                /* Evaluate real-space psi, Jz, Ez at X-point (0.5L, 0.5L) and O-point max */
                double inv_n = S.inv_nreal;
                for (int id = 0; id < S.nspec; id++) {
                    S.ck_work[id][0] = S.dealias[id] ? S.y[1][id][0] * S.inv_1pkde2[id] * inv_n : 0.0;
                    S.ck_work[id][1] = S.dealias[id] ? S.y[1][id][1] * S.inv_1pkde2[id] * inv_n : 0.0;
                }
                fftw_execute_dft_c2r(S.plan_c2r, S.ck_work, S.r_work[0]);
                double psi_X = S.r_work[0][(P.N/2)*P.N + (P.N/2)];
                double psi_O = -1e30;
                for (int i = 0; i < S.nreal; i++) if (S.r_work[0][i] > psi_O) psi_O = S.r_work[0][i];

                for (int id = 0; id < S.nspec; id++) {
                    S.ck_work[id][0] = S.dealias[id] ? S.k2[id] * S.y[1][id][0] * S.inv_1pkde2[id] * inv_n : 0.0;
                    S.ck_work[id][1] = S.dealias[id] ? S.k2[id] * S.y[1][id][1] * S.inv_1pkde2[id] * inv_n : 0.0;
                }
                fftw_execute_dft_c2r(S.plan_c2r, S.ck_work, S.r_work[1]);
                double Jz_X = S.r_work[1][(P.N/2)*P.N + (P.N/2)];

                compute_rhs(&S, &P, S.y, NULL, NULL, S.k1, 0);
                for (int id = 0; id < S.nspec; id++) {
                    double dtPsi_r = S.dealias[id] ? (S.k1[1][id][0] + S.diss_rate[id]*S.y[1][id][0]) : 0.0;
                    double dtPsi_i = S.dealias[id] ? (S.k1[1][id][1] + S.diss_rate[id]*S.y[1][id][1]) : 0.0;
                    S.ck_work[id][0] = -S.inv_1pkde2[id] * dtPsi_r * inv_n;
                    S.ck_work[id][1] = -S.inv_1pkde2[id] * dtPsi_i * inv_n;
                }
                fftw_execute_dft_c2r(S.plan_c2r, S.ck_work, S.r_work[1]);
                double Ez_X = S.r_work[1][(P.N/2)*P.N + (P.N/2)];

                fprintf(fcoal, "%.8e,%.12e,%.12e,%.12e,%.12e,%.12e\n", t, psi_X, psi_O, psi_O - psi_X, Jz_X, Ez_X);
            }
            if (isnan(D.W_tot) || isinf(D.W_tot) || D.W_tot > 1e12) {
                fprintf(stderr, "ERROR: Blowup at t=%.6f step=%d W=%.3e\n", t, step, D.W_tot);
                return 2;
            }
            next_diag += P.dt_diag;
        }

        if (P.dt_snap > 0.0 && snap_id < P.max_snaps && t >= next_snap - 1e-12) {
            save_snapshot(&S, &P, snap_id, t);
            snap_id++;
            next_snap += P.dt_snap;
        }

        if (t >= P.t_end - 1e-12) break;

        if (P.dt_fixed <= 0.0 && (step % 5 == 0)) {
            double v_fast = fmax(S.u_max, S.b_max * disp_fac);
            if (v_fast < 1e-6) v_fast = 1.0;
            double dt_cfl = P.cfl / (kmax * v_fast);
            if (dt_cfl > 0.02) dt_cfl = 0.02;
            if (dt_cfl < 1e-6) dt_cfl = 1e-6;
            dt = dt_cfl;
        }
        double dt_step = dt;
        if (P.dt_snap > 0.0 && snap_id < P.max_snaps && next_snap > t + 1e-12 && t + dt_step > next_snap) {
            dt_step = next_snap - t;
        }
        if (t + dt_step > P.t_end) dt_step = P.t_end - t;
        step_ifrk4(&S, &P, dt_step);
        t += dt_step;
        step++;
    }

    char sp_path[600];
    snprintf(sp_path, sizeof(sp_path), "%s/spectra_final.csv", P.out_dir);
    save_spectra(&S, &P, sp_path);

    fclose(fts);
    if (fmode) fclose(fmode);
    if (fcoal) fclose(fcoal);
    printf("DONE out=%s steps=%d t=%.4f snaps=%d\n", P.out_dir, step, t, snap_id);
    return 0;
}
