/*
 * dmft_cm.c — Stable long-time DMFT solver for d -> inf athermal gradient descent
 * of harmonic soft spheres from random (beta_0 = 0) initial configurations.
 *
 * Improvements over dmft_cm.c (same exact mathematics):
 *   1. Transposed W^T and (W*chi)^T buffers for cache-friendly AVX2 adjoint_F_chunk.
 *   2. Exact beta_0=0 Ward-identity control variate enabled by default (chi_cv=1):
 *        chi_hat(t, t') = (phi/2) * E[theta(-h(t)) * int_0^{t'} H(t, u) du] >= 0,
 *      enforcing chi_hat(t, 0) = 0 and R(t, 0) = 1/2 exactly at all t and phi.
 *   3. Optional adaptive row-striding for F(t_k, t') (f_adapt=1) with constant-tau
 *      diagonal interpolation for chi_hat(t_k, t_k - tau), preserving the tau=0 cusp
 *      and chi_hat(t, 0) = 0 while accelerating T >= 100-500 by ~3-5x.
 *   4. Per-phase timing breakdown and exact MC diagonal / Ward-identity diagnostics.
 *   5. Support for dynamic-range-safe T-continuation checkpoints (chi_hat TTI shift,
 *      MC smooth row-ratio extrapolation).
 *
 * Compile:
 *   gcc -O3 -mavx2 -mfma -Wall -Wextra dmft_cm.c -o dmft_cm -llapack -lblas -lm
 */

#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

extern void dsyevd_(const char *jobz, const char *uplo, const int *n,
                    double *a, const int *lda, double *w,
                    double *work, const int *lwork,
                    int *iwork, const int *liwork, int *info);

extern void dgemm_(const char *transa, const char *transb,
                   const int *m, const int *n, const int *k,
                   const double *alpha, const double *a, const int *lda,
                   const double *b, const int *ldb,
                   const double *beta, double *c, const int *ldc);

/* xoshiro256** PRNG */
typedef struct { uint64_t s[4]; } rng_t;
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static void rng_seed(rng_t *r, uint64_t seed) {
    uint64_t x = seed + 0x123456789abcdef0ULL;
    for (int i = 0; i < 4; i++) r->s[i] = splitmix64(&x);
}
static inline uint64_t rng_u64(rng_t *r) {
    uint64_t res = rotl(r->s[1] * 5, 7) * 9, t = r->s[1] << 17;
    r->s[2] ^= r->s[0]; r->s[3] ^= r->s[1];
    r->s[1] ^= r->s[2]; r->s[0] ^= r->s[3];
    r->s[2] ^= t; r->s[3] = rotl(r->s[3], 45);
    return res;
}
static inline double rng_uniform(rng_t *r) {
    return ((rng_u64(r) >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}
static inline double rng_gauss(rng_t *r, int *hs, double *sp) {
    if (*hs) { *hs = 0; return *sp; }
    double u1 = rng_uniform(r), u2 = rng_uniform(r), mag = sqrt(-2.0 * log(u1));
    *sp = mag * sin(2.0 * M_PI * u2); *hs = 1;
    return mag * cos(2.0 * M_PI * u2);
}
static double wall_time(void) {
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

typedef struct {
    double phi;
    double tmax;
    double dt0;
    double dt_max;
    double t_lin;
    double alpha_grid;
    char grid[32];
    char mode[32];       /* "cm", "naive" */
    char factor[32];     /* "corr_eigh", "piv_chol", "raw_eigh" */
    char init_mode[32];  /* "dilute", "zero", "load" */
    char load_path[256];
    char out_prefix[256];
    int n_mc;
    int max_iter;
    int anderson_m;
    int antithetic;
    int save_matrices;
    int verbose;
    int chi_cv;
    int f_adapt;         /* 0 = exact F at every k; 1 = stride 2 for t>20, 4 for t>60, 8 for t>200 */
    int f_s2, f_s4, f_s8;
    double damp;
    double tol_conv;
    double corr_tol;
    double block_dmax;
    int block_max_k;
    double u_pad;
    double naive_hmin;
    double naive_hmax;
    int naive_nh;
    int seed;
    int skip_R;          /* 1 = skip full NxN R matrix compute (only row N-1) for speed when N>400 */
    int save_ckpt;
    double t_f2, t_f4, t_f8;
} params_t;

static void default_params(params_t *p) {
    memset(p, 0, sizeof(*p));
    p->phi = 2.0; p->tmax = 10.0; p->dt0 = 0.1; p->dt_max = 0.5;
    p->t_lin = 2.0; p->alpha_grid = 0.05;
    strcpy(p->grid, "uniform"); strcpy(p->mode, "cm");
    strcpy(p->factor, "corr_eigh"); strcpy(p->init_mode, "dilute");
    strcpy(p->out_prefix, "out");
    p->n_mc = 4096; p->max_iter = 40; p->anderson_m = 5;
    p->antithetic = 1; p->verbose = 1; p->chi_cv = 1;
    p->f_adapt = 0; p->t_f2 = 20.0; p->t_f4 = 60.0; p->t_f8 = 200.0;
    p->f_s2 = 2; p->f_s4 = 4; p->f_s8 = 8;
    p->damp = 0.5; p->tol_conv = 1e-4; p->corr_tol = 1e-12;
    p->block_dmax = 0.0; p->block_max_k = 128;
    p->naive_hmin = -8.0; p->naive_hmax = 3.0; p->naive_nh = 220;
    p->seed = 42; p->skip_R = 0; p->save_ckpt = 1;
}

static void parse_args(int argc, char **argv, params_t *p) {
    for (int i = 1; i < argc; i++) {
        char *eq = strchr(argv[i], '=');
        if (!eq) { fprintf(stderr, "Bad arg: %s\n", argv[i]); exit(1); }
        *eq = '\0'; char *k = argv[i], *v = eq + 1;
        if (strcmp(k, "phi") == 0) p->phi = atof(v);
        else if (strcmp(k, "tmax") == 0) p->tmax = atof(v);
        else if (strcmp(k, "dt") == 0 || strcmp(k, "dt0") == 0) p->dt0 = atof(v);
        else if (strcmp(k, "dt_max") == 0) p->dt_max = atof(v);
        else if (strcmp(k, "t_lin") == 0) p->t_lin = atof(v);
        else if (strcmp(k, "alpha_grid") == 0) p->alpha_grid = atof(v);
        else if (strcmp(k, "grid") == 0) strncpy(p->grid, v, 31);
        else if (strcmp(k, "mode") == 0) strncpy(p->mode, v, 31);
        else if (strcmp(k, "factor") == 0) strncpy(p->factor, v, 31);
        else if (strcmp(k, "init") == 0) strncpy(p->init_mode, v, 31);
        else if (strcmp(k, "load") == 0) { strncpy(p->load_path, v, 255); strcpy(p->init_mode, "load"); }
        else if (strcmp(k, "out") == 0) strncpy(p->out_prefix, v, 255);
        else if (strcmp(k, "nmc") == 0) p->n_mc = atoi(v);
        else if (strcmp(k, "max_iter") == 0) p->max_iter = atoi(v);
        else if (strcmp(k, "aa") == 0) p->anderson_m = atoi(v);
        else if (strcmp(k, "anti") == 0) p->antithetic = atoi(v);
        else if (strcmp(k, "save_mat") == 0) p->save_matrices = atoi(v);
        else if (strcmp(k, "save_ckpt") == 0) p->save_ckpt = atoi(v);
        else if (strcmp(k, "verbose") == 0) p->verbose = atoi(v);
        else if (strcmp(k, "chi_cv") == 0) p->chi_cv = atoi(v);
        else if (strcmp(k, "f_adapt") == 0) p->f_adapt = atoi(v);
        else if (strcmp(k, "damp") == 0) p->damp = atof(v);
        else if (strcmp(k, "tol") == 0) p->tol_conv = atof(v);
        else if (strcmp(k, "corr_tol") == 0) p->corr_tol = atof(v);
        else if (strcmp(k, "block_dmax") == 0) p->block_dmax = atof(v);
        else if (strcmp(k, "block_max_k") == 0) p->block_max_k = atoi(v);
        else if (strcmp(k, "u_pad") == 0) p->u_pad = atof(v);
        else if (strcmp(k, "hmin") == 0) p->naive_hmin = atof(v);
        else if (strcmp(k, "hmax") == 0) p->naive_hmax = atof(v);
        else if (strcmp(k, "nh") == 0) p->naive_nh = atoi(v);
        else if (strcmp(k, "seed") == 0) p->seed = atoi(v);
        else if (strcmp(k, "skip_R") == 0) p->skip_R = atoi(v);
        else { fprintf(stderr, "Unknown arg: %s\n", k); exit(1); }
    }
    if (p->antithetic) p->n_mc = (p->n_mc / 2) * 2;
    if (p->n_mc < 2) p->n_mc = 2;
}

static double *build_grid(const params_t *p, int *n_out) {
    int cap = 16384;
    double *t = (double *)malloc(cap * sizeof(double));
    int n = 0; t[n++] = 0.0;
    if (strcmp(p->grid, "uniform") == 0) {
        int nsteps = (int)llround(p->tmax / p->dt0);
        if (nsteps + 2 > cap) { cap = nsteps + 2; t = realloc(t, cap * sizeof(double)); }
        for (int i = 1; i <= nsteps; i++) t[n++] = i * p->dt0;
    } else if (strcmp(p->grid, "graded") == 0) {
        double cur = 0.0;
        while (cur < p->tmax - 1e-12) {
            double dt = p->dt0;
            if (cur > p->t_lin) dt = p->dt0 + p->alpha_grid * (cur - p->t_lin);
            if (dt > p->dt_max) dt = p->dt_max;
            if (cur + dt > p->tmax) dt = p->tmax - cur;
            if (dt < 1e-12) break;
            if (n >= cap) { cap *= 2; t = realloc(t, cap * sizeof(double)); }
            cur += dt; t[n++] = cur;
        }
    } else {
        fprintf(stderr, "Unknown grid: %s\n", p->grid); exit(1);
    }
    *n_out = n;
    return t;
}

static void build_W(const double *t, int n, double *W, double *Wt) {
    memset(W, 0, (size_t)n * n * sizeof(double));
    for (int i = 1; i < n; i++) {
        double *Wi = W + (size_t)i * n;
        Wi[0] = 0.5 * (t[1] - t[0]);
        for (int j = 1; j < i; j++) Wi[j] = 0.5 * (t[j+1] - t[j-1]);
        Wi[i] = 0.5 * (t[i] - t[i-1]);
    }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            Wt[(size_t)i * n + j] = W[(size_t)j * n + i];
}

static void interp_matrix(const double *t_old, int n_old, const double *A_old, int is_sym,
                          const double *t_new, int n_new, double *A_new) {
    memset(A_new, 0, (size_t)n_new * n_new * sizeof(double));
    for (int i = 0; i < n_new; i++) {
        double ti = t_new[i];
        int i0 = 0;
        if (ti >= t_old[n_old - 1]) i0 = n_old - 2;
        else { while (i0 < n_old - 2 && t_old[i0 + 1] <= ti) i0++; }
        double ai = (ti >= t_old[n_old - 1]) ? 1.0 : (ti - t_old[i0]) / (t_old[i0 + 1] - t_old[i0]);
        if (ai < 0.0) ai = 0.0;
        for (int j = 0; j <= i; j++) {
            double tj = t_new[j];
            int j0 = 0;
            if (tj >= t_old[n_old - 1]) j0 = n_old - 2;
            else { while (j0 < n_old - 2 && t_old[j0 + 1] <= tj) j0++; }
            double aj = (tj >= t_old[n_old - 1]) ? 1.0 : (tj - t_old[j0]) / (t_old[j0 + 1] - t_old[j0]);
            if (aj < 0.0) aj = 0.0;
            double v00, v01, v10, v11;
            if (is_sym) {
                v00 = A_old[(size_t)i0*n_old + j0];
                v01 = A_old[(size_t)i0*n_old + j0 + 1];
                v10 = A_old[(size_t)(i0+1)*n_old + j0];
                v11 = A_old[(size_t)(i0+1)*n_old + j0 + 1];
            } else {
                v00 = (j0 <= i0) ? A_old[(size_t)i0*n_old + j0] : A_old[(size_t)i0*n_old + i0];
                v01 = (j0+1 <= i0) ? A_old[(size_t)i0*n_old + j0 + 1] : A_old[(size_t)i0*n_old + i0];
                v10 = (j0 <= i0+1) ? A_old[(size_t)(i0+1)*n_old + j0] : A_old[(size_t)(i0+1)*n_old + i0+1];
                v11 = (j0+1 <= i0+1) ? A_old[(size_t)(i0+1)*n_old + j0 + 1] : A_old[(size_t)(i0+1)*n_old + i0+1];
            }
            double val = (1-ai)*(1-aj)*v00 + (1-ai)*aj*v01 + ai*(1-aj)*v10 + ai*aj*v11;
            A_new[(size_t)i*n_new + j] = val;
            if (is_sym) A_new[(size_t)j*n_new + i] = val;
        }
    }
}

static void save_checkpoint(const char *path, const double *t, int n,
                            const double *chi, const double *MC) {
    FILE *fp = fopen(path, "wb");
    if (!fp) { fprintf(stderr, "Cannot write %s\n", path); return; }
    fwrite(&n, sizeof(int), 1, fp);
    fwrite(t, sizeof(double), n, fp);
    fwrite(chi, sizeof(double), (size_t)n * n, fp);
    fwrite(MC, sizeof(double), (size_t)n * n, fp);
    fclose(fp);
}

static void load_and_interp_checkpoint(const char *path, const double *t_new, int n_new,
                                       double *chi_new, double *MC_new) {
    FILE *fp = fopen(path, "rb");
    if (!fp) { fprintf(stderr, "Cannot open checkpoint %s\n", path); exit(1); }
    int n_old = 0;
    if (fread(&n_old, sizeof(int), 1, fp) != 1) { fprintf(stderr, "Bad ckpt\n"); exit(1); }
    double *t_old = malloc(n_old * sizeof(double));
    double *chi_old = malloc((size_t)n_old * n_old * sizeof(double));
    double *MC_old = malloc((size_t)n_old * n_old * sizeof(double));
    if (fread(t_old, sizeof(double), n_old, fp) != (size_t)n_old ||
        fread(chi_old, sizeof(double), (size_t)n_old*n_old, fp) != (size_t)n_old*n_old ||
        fread(MC_old, sizeof(double), (size_t)n_old*n_old, fp) != (size_t)n_old*n_old) {
        fprintf(stderr, "Truncated ckpt\n"); exit(1);
    }
    fclose(fp);
    interp_matrix(t_old, n_old, chi_old, 0, t_new, n_new, chi_new);
    interp_matrix(t_old, n_old, MC_old, 1, t_new, n_new, MC_new);
    double told_max = t_old[n_old - 1];
    /* TTI shift along constant tau for chi_hat extrapolation when tmax > told_max */
    for (int i = 0; i < n_new; i++) {
        if (t_new[i] <= told_max) continue;
        chi_new[(size_t)i*n_new + 0] = 0.0;
        for (int j = 1; j <= i; j++) {
            double tau = t_new[i] - t_new[j];
            double t_ref = told_max - tau;
            if (t_ref <= 0.0) {
                chi_new[(size_t)i*n_new + j] = 0.0;
            } else {
                int j0 = 0;
                while (j0 < n_old - 2 && t_old[j0 + 1] <= t_ref) j0++;
                double aj = (t_ref - t_old[j0]) / (t_old[j0 + 1] - t_old[j0]);
                chi_new[(size_t)i*n_new + j] = (1-aj)*chi_old[(size_t)(n_old-1)*n_old + j0]
                                             + aj*chi_old[(size_t)(n_old-1)*n_old + j0 + 1];
            }
        }
    }
    /* Power-law / exponential safe decay extrapolation for MC when tmax > told_max */
    double dt_end = told_max - t_old[n_old - 5 < 0 ? 0 : n_old - 5];
    double m_end = MC_old[(size_t)(n_old-1)*n_old + n_old-1];
    double m_prev = MC_old[(size_t)(n_old-5<0?0:n_old-5)*n_old + (n_old-5<0?0:n_old-5)];
    double rate = (m_end > 0 && m_prev > m_end && dt_end > 0) ? log(m_prev / m_end) / dt_end : 0.0;
    if (rate > 0.5) rate = 0.5;
    for (int i = 0; i < n_new; i++) {
        if (t_new[i] <= told_max) continue;
        double si = exp(-0.5 * rate * (t_new[i] - told_max));
        for (int j = 0; j <= i; j++) {
            double sj = (j <= i && t_new[j] > told_max) ? exp(-0.5 * rate * (t_new[j] - told_max)) : 1.0;
            double mv = MC_new[(size_t)i*n_new + j] * si * sj;
            MC_new[(size_t)i*n_new + j] = mv;
            MC_new[(size_t)j*n_new + i] = mv;
        }
    }
    free(t_old); free(chi_old); free(MC_old);
}

static int build_G_and_C(int n, const double *W, const double *chi, const double *MC,
                         double *G, double *GMC, double *C, double *Delta_r,
                         double *G_min_out, int *sing_out) {
    double *ML = (double *)calloc((size_t)n * n, sizeof(double));
    double *X  = (double *)calloc((size_t)n * n, sizeof(double));
    *sing_out = 0;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j <= i; j++) {
            double v = W[(size_t)i*n + j] * chi[(size_t)i*n + j];
            if (i == j) v += 1.0;
            ML[(size_t)i*n + j] = v;
        }
        if (fabs(ML[(size_t)i*n + i]) < 1e-12) { *sing_out = 1; free(ML); free(X); return -1; }
    }
    for (int j = 0; j < n; j++) {
        X[(size_t)j*n + j] = 1.0 / ML[(size_t)j*n + j];
        for (int i = j + 1; i < n; i++) {
            double s = 0.0;
            const double *MLi = ML + (size_t)i*n;
            for (int k = j; k < i; k++) s -= MLi[k] * X[(size_t)k*n + j];
            X[(size_t)i*n + j] = s / MLi[i];
        }
    }
    int N = n; double one = 1.0, zero = 0.0, half = 0.5;
    dgemm_("N", "N", &N, &N, &N, &one, X, &N, W, &N, &zero, G, &N);
    double gmin = 0.0;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j <= i; j++) if (G[(size_t)i*n + j] < gmin) gmin = G[(size_t)i*n + j];
        for (int j = i + 1; j < n; j++) G[(size_t)i*n + j] = 0.0;
    }
    *G_min_out = gmin;
    dgemm_("N", "N", &N, &N, &N, &one, MC, &N, G, &N, &zero, GMC, &N);
    dgemm_("T", "N", &N, &N, &N, &half, G, &N, GMC, &N, &zero, C, &N);
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            double s = 0.5 * (C[(size_t)i*n + j] + C[(size_t)j*n + i]);
            C[(size_t)i*n + j] = s; C[(size_t)j*n + i] = s;
        }
        Delta_r[i] = C[(size_t)i*n + i] > 0.0 ? C[(size_t)i*n + i] : 0.0;
    }
    free(ML); free(X);
    return 0;
}

static void compute_R_lastrow(const double *t, int n, const double *chi, double *R_last, double *R_min_out) {
    double *Wsub = (double *)malloc((size_t)n * sizeof(double));
    double *r = (double *)malloc((size_t)n * sizeof(double));
    double rmin = 0.5;
    R_last[n - 1] = 0.5;
    /* Solve each column j -> R(t_{n-1}, t_j) */
    for (int j = 0; j < n - 1; j++) {
        int m = n - j;
        for (int i = 0; i < m; i++) {
            if (i == 0) { r[0] = -0.5 * chi[(size_t)j*n + j]; continue; }
            Wsub[0] = 0.5 * (t[j+1] - t[j]);
            for (int l = 1; l < i; l++) Wsub[l] = 0.5 * (t[j+l+1] - t[j+l-1]);
            Wsub[i] = 0.5 * (t[j+i] - t[j+i-1]);
            const double *chii = chi + (size_t)(j+i)*n + j;
            double s = -0.5 * chii[0];
            for (int l = 0; l < i; l++) s -= Wsub[l] * chii[l] * r[l];
            r[i] = s / (1.0 + Wsub[i] * chii[i]);
        }
        int i = m - 1;
        Wsub[0] = 0.5 * (t[j+1] - t[j]);
        for (int l = 1; l < i; l++) Wsub[l] = 0.5 * (t[j+l+1] - t[j+l-1]);
        Wsub[i] = 0.5 * (t[j+i] - t[j+i-1]);
        double rv = 0.5;
        for (int l = 0; l <= i; l++) rv += Wsub[l] * r[l];
        R_last[j] = rv;
        if (rv < rmin) rmin = rv;
    }
    *R_min_out = rmin;
    free(Wsub); free(r);
}

static void compute_pointwise_R(const double *t, int n, const double *chi, double *R, double *R_min_out) {
    memset(R, 0, (size_t)n * n * sizeof(double));
    double *Wsub = (double *)malloc((size_t)n * sizeof(double));
    double *r = (double *)malloc((size_t)n * sizeof(double));
    double rmin = 0.5;
    for (int j = 0; j < n; j++) {
        int m = n - j;
        R[(size_t)j*n + j] = 0.5;
        for (int i = 1; i < m; i++) {
            Wsub[0] = 0.5 * (t[j+1] - t[j]);
            for (int l = 1; l < i; l++) Wsub[l] = 0.5 * (t[j+l+1] - t[j+l-1]);
            Wsub[i] = 0.5 * (t[j+i] - t[j+i-1]);
            if (i == 1) r[0] = -0.5 * chi[(size_t)j*n + j];
            const double *chii = chi + (size_t)(j+i)*n + j;
            double s = -0.5 * chii[0];
            for (int l = 0; l < i; l++) s -= Wsub[l] * chii[l] * r[l];
            r[i] = s / (1.0 + Wsub[i] * chii[i]);
            double rv = 0.5;
            for (int l = 0; l <= i; l++) rv += Wsub[l] * r[l];
            R[(size_t)(j+i)*n + j] = rv;
            if (rv < rmin) rmin = rv;
        }
    }
    *R_min_out = rmin;
    free(Wsub); free(r);
}

typedef struct {
    int rank, n_active, n_neg;
    double raw_max_eval, raw_min_eval, corr_max_eval, corr_min_eval, top_frac, max_err_rel;
} fac_stats_t;

static void factor_MC(const double *MC, int n, const char *method, double corr_tol,
                      double *L, fac_stats_t *st) {
    memset(st, 0, sizeof(*st));
    memset(L, 0, (size_t)n * n * sizeof(double));
    double *M = (double *)malloc((size_t)n * n * sizeof(double));
    double *sigma = (double *)malloc(n * sizeof(double));
    int *idx = (int *)malloc(n * sizeof(int));
    int m = 0;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) M[(size_t)i*n + j] = 0.5 * (MC[(size_t)i*n + j] + MC[(size_t)j*n + i]);
        double d = M[(size_t)i*n + i];
        sigma[i] = d > 0.0 ? sqrt(d) : 0.0;
        if (sigma[i] > 0.0) idx[m++] = i;
    }
    st->n_active = m;
    if (m == 0) { free(M); free(sigma); free(idx); return; }
    st->raw_max_eval = st->raw_min_eval = M[0];
    for (int i = 0; i < n; i++) {
        double d = M[(size_t)i*n + i];
        if (d > st->raw_max_eval) st->raw_max_eval = d;
        if (d < st->raw_min_eval) st->raw_min_eval = d;
    }

    if (strcmp(method, "corr_eigh") == 0) {
        double *A = (double *)malloc((size_t)m * m * sizeof(double));
        double *w = (double *)malloc(m * sizeof(double));
        for (int a = 0; a < m; a++) {
            int ia = idx[a];
            for (int b = 0; b < m; b++) {
                int ib = idx[b];
                double val = (a == b) ? 1.0 : M[(size_t)ia*n + ib] / (sigma[ia] * sigma[ib]);
                if (val > 1.0) { val = 1.0; }
                if (val < -1.0) { val = -1.0; }
                A[(size_t)b*m + a] = val;
            }
        }
        int Mdim = m, info = 0, lwork = -1, liwork = -1, iq = 0; double wq = 0.0;
        dsyevd_("V", "U", &Mdim, A, &Mdim, w, &wq, &lwork, &iq, &liwork, &info);
        lwork = (int)wq + 1; liwork = iq + 1;
        double *work = malloc(lwork * sizeof(double)); int *iwork = malloc(liwork * sizeof(int));
        dsyevd_("V", "U", &Mdim, A, &Mdim, w, work, &lwork, iwork, &liwork, &info);
        if (info != 0) { fprintf(stderr, "dsyevd info=%d\n", info); exit(1); }
        st->corr_min_eval = w[0]; st->corr_max_eval = w[m-1]; st->top_frac = w[m-1] / (double)m;
        int r = 0;
        for (int k = m - 1; k >= 0; k--) {
            if (w[k] < 0.0) st->n_neg++;
            if (w[k] > corr_tol || r == 0) {
                double sq = sqrt(w[k] > 0.0 ? w[k] : 0.0);
                for (int a = 0; a < m; a++) L[(size_t)idx[a]*n + r] = sigma[idx[a]] * sq * A[(size_t)k*m + a];
                r++;
            }
        }
        st->rank = r;
        free(work); free(iwork); free(A); free(w);
    } else if (strcmp(method, "piv_chol") == 0) {
        double *rho = malloc((size_t)m * m * sizeof(double));
        double *dres = malloc(m * sizeof(double)); int *piv = malloc(m * sizeof(int));
        double *Lp = calloc((size_t)m * m, sizeof(double));
        for (int a = 0; a < m; a++) {
            int ia = idx[a]; piv[a] = a; dres[a] = 1.0;
            for (int b = 0; b < m; b++) {
                int ib = idx[b];
                double val = (a == b) ? 1.0 : M[(size_t)ia*n + ib] / (sigma[ia] * sigma[ib]);
                if (val > 1.0) { val = 1.0; }
                if (val < -1.0) { val = -1.0; }
                rho[(size_t)a*m + b] = val;
            }
        }
        int r = 0;
        while (r < m) {
            int best = r; double dmax = dres[piv[r]];
            for (int k = r + 1; k < m; k++) if (dres[piv[k]] > dmax) { dmax = dres[piv[k]]; best = k; }
            if (dmax <= corr_tol && r > 0) break;
            if (dmax <= 0.0) { st->n_neg++; break; }
            int tmp = piv[r]; piv[r] = piv[best]; piv[best] = tmp;
            int pr = piv[r]; double dsq = sqrt(dmax); Lp[(size_t)pr*m + r] = dsq;
            for (int k = r + 1; k < m; k++) {
                int pk = piv[k]; double s = rho[(size_t)pr*m + pk];
                for (int q = 0; q < r; q++) s -= Lp[(size_t)pr*m + q] * Lp[(size_t)pk*m + q];
                double lv = s / dsq; Lp[(size_t)pk*m + r] = lv; dres[pk] -= lv * lv;
            }
            r++;
        }
        st->rank = r; st->corr_max_eval = 1.0; st->corr_min_eval = r < m ? dres[piv[r]] : 0.0;
        for (int a = 0; a < m; a++)
            for (int q = 0; q < r; q++) L[(size_t)idx[a]*n + q] = sigma[idx[a]] * Lp[(size_t)a*m + q];
        free(rho); free(dres); free(piv); free(Lp);
    } else if (strcmp(method, "raw_eigh") == 0) {
        double *A = malloc((size_t)n * n * sizeof(double)), *w = malloc(n * sizeof(double));
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) A[(size_t)j*n + i] = M[(size_t)i*n + j];
        int N = n, info = 0, lwork = -1, liwork = -1, iq = 0; double wq = 0.0;
        dsyevd_("V", "U", &N, A, &N, w, &wq, &lwork, &iq, &liwork, &info);
        lwork = (int)wq + 1; liwork = iq + 1;
        double *work = malloc(lwork * sizeof(double)); int *iwork = malloc(liwork * sizeof(int));
        dsyevd_("V", "U", &N, A, &N, w, work, &lwork, iwork, &liwork, &info);
        st->raw_min_eval = w[0]; st->raw_max_eval = w[n-1];
        int r = 0; double thr = corr_tol * fmax(w[n-1], 1e-300);
        for (int k = n - 1; k >= 0; k--) {
            if (w[k] < 0.0) st->n_neg++;
            if (w[k] > thr) {
                double sq = sqrt(w[k]);
                for (int i = 0; i < n; i++) L[(size_t)i*n + r] = sq * A[(size_t)k*n + i];
                r++;
            }
        }
        st->rank = r;
        free(work); free(iwork); free(A); free(w);
    } else {
        fprintf(stderr, "Unknown factor: %s\n", method); exit(1);
    }
    /* Fast Frobenius error check using dgemm (M - L L^T) */
    int N = n, K = st->rank;
    double *rec = calloc((size_t)n * n, sizeof(double));
    if (K > 0) {
        double one = 1.0, zero = 0.0;
        dgemm_("T", "N", &N, &N, &K, &one, L, &N, L, &N, &zero, rec, &N);
    }
    double num = 0.0, den = 0.0;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j <= i; j++) {
            double df = M[(size_t)i*n + j] - rec[(size_t)i*n + j];
            double wt = (i == j) ? 1.0 : 2.0;
            num += wt * df * df; den += wt * M[(size_t)i*n + j] * M[(size_t)i*n + j];
        }
    }
    st->max_err_rel = den > 0.0 ? sqrt(num / den) : 0.0;
    free(rec); free(M); free(sigma); free(idx);
}

typedef struct { int n_mc, n; double *z, *v; } crn_t;
static void crn_init(crn_t *c, int n_mc, int n, int anti, uint64_t seed) {
    c->n_mc = n_mc; c->n = n;
    c->z = malloc((size_t)n_mc * n * sizeof(double));
    c->v = malloc((size_t)n_mc * sizeof(double));
    rng_t rng; rng_seed(&rng, seed);
    int hs = 0; double sp = 0.0;
    int half = anti ? n_mc / 2 : n_mc;
    for (int b = 0; b < half; b++) {
        double *zb = c->z + (size_t)b * n;
        for (int j = 0; j < n; j++) zb[j] = rng_gauss(&rng, &hs, &sp);
    }
    if (anti) {
        for (int b = 0; b < half; b++) {
            double *z0 = c->z + (size_t)b * n, *z1 = c->z + (size_t)(b + half) * n;
            for (int j = 0; j < n; j++) z1[j] = -z0[j];
        }
    }
    int *perm = malloc(n_mc * sizeof(int));
    for (int b = 0; b < n_mc; b++) perm[b] = b;
    for (int b = n_mc - 1; b > 0; b--) {
        int j = (int)(rng_u64(&rng) % (uint64_t)(b + 1));
        int tmp = perm[b]; perm[b] = perm[j]; perm[j] = tmp;
    }
    for (int b = 0; b < n_mc; b++) c->v[b] = log((perm[b] + rng_uniform(&rng)) / (double)n_mc);
    free(perm);
}
static void crn_free(crn_t *c) { free(c->z); free(c->v); }

static void solve_h_chunk(int m, int B, const double *t, int n, const double *W,
                          const double *WC, const double *chi, const double *Delta_r,
                          const double *rhs, const double *h0, double *h, double *v) {
    for (int b = 0; b < B; b++) {
        double hb = h0[b] + Delta_r[0]; h[b] = hb;
        v[b] = rhs[b] - (hb < 0.0 ? hb : 0.0);
    }
    for (int i = 1; i < m; i++) {
        const double *Wi = W + (size_t)i * n;
        const double *WCi = WC + (size_t)i * n;
        double w_ii = Wi[i];
        double a_ii = 1.0 + w_ii * chi[(size_t)i * n + i];
        double inv_ap = 1.0 / a_ii, inv_an = 1.0 / (a_ii + w_ii);
        double ddr = Delta_r[i] - Delta_r[i-1], hdt = 0.5 * (t[i] - t[i-1]);
        double *hi = h + (size_t)i * B, *him = h + (size_t)(i-1) * B;
        double *vi = v + (size_t)i * B, *vim = v + (size_t)(i-1) * B;
        const double *rhsi = rhs + (size_t)i * B;
        double hb_arr[64], reff_arr[64];
        for (int b = 0; b < B; b++) {
            hb_arr[b] = him[b] + ddr + hdt * vim[b];
            reff_arr[b] = rhsi[b];
        }
        for (int j = 0; j < i; j++) {
            double wc = WCi[j];
            if (wc == 0.0) continue;
            const double *vj = v + (size_t)j * B;
            for (int b = 0; b < B; b++) reff_arr[b] -= wc * vj[b];
        }
        for (int b = 0; b < B; b++) {
            double hbase = hb_arr[b], reff = reff_arr[b];
            double vp = reff * inv_ap, hp = hbase + w_ii * vp;
            double vn = (reff - hbase) * inv_an, hn = (a_ii * hbase + w_ii * reff) * inv_an;
            if (hp < 0.0) { vi[b] = vn; hi[b] = hn; }
            else          { vi[b] = vp; hi[b] = hp; }
        }
    }
}

/* Cache-friendly transposed adjoint solver (Wt, WCt row-major indexed by [i*n + j] = W[j,i]) */
static void adjoint_F_chunk_fast(int m, int B, const double *t, int n,
                                 const double *W, const double *Wt, const double *WCt,
                                 const double *chi, const double *a_act, int chi_cv,
                                 double *q, double *F_out) {
    int k = m - 1;
    const double *Wk = W + (size_t)k * n;
    for (int i = 0; i < m; i++) {
        double wki = Wk[i];
        double *qi = q + (size_t)i * B;
        for (int b = 0; b < B; b++) qi[b] = wki;
    }
    for (int i = k; i >= 0; i--) {
        double *qi = q + (size_t)i * B;
        const double *Wti = Wt + (size_t)i * n;
        const double *WCti = WCt + (size_t)i * n;
        for (int j = i + 1; j <= k; j++) {
            double wji = Wti[j];
            double cconst = WCti[j];
            const double *qj = q + (size_t)j * B;
            const double *aj = a_act + (size_t)j * B;
            for (int b = 0; b < B; b++) qi[b] -= (cconst + wji * aj[b]) * qj[b];
        }
        double w_ii = W[(size_t)i * n + i];
        double base_d = 1.0 + w_ii * chi[(size_t)i * n + i];
        const double *ai = a_act + (size_t)i * B;
        for (int b = 0; b < B; b++) qi[b] /= (base_d + w_ii * ai[b]);
    }
    double *H = q;
    for (int j = 0; j < m; j++) {
        double inv_wk = 1.0 / Wk[j];
        double *Hj = H + (size_t)j * B;
        const double *aj = a_act + (size_t)j * B;
        for (int b = 0; b < B; b++) Hj[b] *= aj[b] * inv_wk;
    }
    if (chi_cv) {
        for (int b = 0; b < B; b++) F_out[b] = 0.0;
        for (int j = 1; j < m; j++) {
            double hdt = 0.5 * (t[j] - t[j-1]);
            const double *Hj = H + (size_t)j * B, *Hjm = H + (size_t)(j-1) * B;
            const double *Fjm = F_out + (size_t)(j-1) * B;
            double *Fj = F_out + (size_t)j * B;
            for (int b = 0; b < B; b++) Fj[b] = Fjm[b] + hdt * (Hjm[b] + Hj[b]);
        }
    } else {
        double *Fk = F_out + (size_t)k * B;
        for (int b = 0; b < B; b++) Fk[b] = 1.0;
        for (int j = k - 1; j >= 0; j--) {
            double hdt = 0.5 * (t[j+1] - t[j]);
            const double *Hj = H + (size_t)j * B, *Hj1 = H + (size_t)(j+1) * B;
            const double *Fj1 = F_out + (size_t)(j+1) * B;
            double *Fj = F_out + (size_t)j * B;
            for (int b = 0; b < B; b++) Fj[b] = Fj1[b] - hdt * (Hj[b] + Hj1[b]);
        }
    }
}

typedef struct { int k0, k1, ka; } block_t;
static int build_blocks(int n, const double *C, const double *Delta_r,
                        double block_dmax, int block_max_k, block_t *blocks) {
    int nb = 0;
    if (block_dmax <= 0.0) {
        for (int k = 1; k < n; k++) { blocks[nb].k0 = blocks[nb].k1 = blocks[nb].ka = k; nb++; }
        return nb;
    }
    int k0 = 1;
    while (k0 < n) {
        int k1 = k0;
        while (k1 + 1 < n && (k1 + 1 - k0 + 1) <= block_max_k) {
            int cand_k1 = k1 + 1, cand_ka = (k0 + cand_k1) / 2;
            double dmax = 0.0;
            for (int k = k0; k <= cand_k1; k++) {
                double d = Delta_r[k] + Delta_r[cand_ka] - 2.0 * C[(size_t)k*n + cand_ka];
                if (d > dmax) dmax = d;
            }
            if (dmax <= block_dmax) k1 = cand_k1;
            else break;
        }
        blocks[nb].k0 = k0; blocks[nb].k1 = k1; blocks[nb].ka = (k0 + k1) / 2; nb++;
        k0 = k1 + 1;
    }
    return nb;
}

/* Decide which rows k compute exact F(t_k, :) when f_adapt=1 */
static void build_F_mask(const params_t *p, const double *t, int n, unsigned char *mask) {
    mask[0] = 0;
    for (int k = 1; k < n; k++) {
        if (!p->f_adapt || k == n - 1 || t[k] <= p->t_f2) { mask[k] = 1; continue; }
        int stride = (t[k] <= p->t_f4) ? p->f_s2 : ((t[k] <= p->t_f8) ? p->f_s4 : p->f_s8);
        mask[k] = (k % stride == 0) ? 1 : 0;
    }
}

/* Interpolate missing rows of chi_hat along constant tau = t_k - t_j diagonals! */
static void interp_chi_rows_diag(const double *t, int n, const unsigned char *mask,
                                 const double *c_out, const double *p_out, int chi_cv, double *chi_out) {
    /* Gather indices with mask[k] == 1 */
    int *ks = malloc(n * sizeof(int)); int nk = 0;
    ks[nk++] = 0;
    for (int k = 1; k < n; k++) if (mask[k]) ks[nk++] = k;
    for (int idx = 0; idx < nk - 1; idx++) {
        int k_lo = ks[idx], k_hi = ks[idx + 1];
        if (k_hi - k_lo <= 1) continue;
        double t_lo = t[k_lo], t_hi = t[k_hi];
        for (int k = k_lo + 1; k < k_hi; k++) {
            double tk = t[k];
            double w_hi = (tk - t_lo) / (t_hi - t_lo);
            double w_lo = 1.0 - w_hi;
            double kap_lo = chi_out[(size_t)k_lo*n + k_lo];
            double kap_hi = chi_out[(size_t)k_hi*n + k_hi];
            double kap_k = w_lo * kap_lo + w_hi * kap_hi;
            if (chi_cv) chi_out[(size_t)k*n + 0] = 0.0;
            for (int j = (chi_cv ? 1 : 0); j < k; j++) {
                double tau = tk - t[j];
                /* Lookup chi_out[k_hi, t_hi - tau] */
                double th = t_hi - tau;
                double v_hi = 0.0;
                if (th > 0.0) {
                    int j0 = 0;
                    while (j0 < k_hi - 1 && t[j0 + 1] <= th) j0++;
                    if (j0 >= k_hi) v_hi = chi_out[(size_t)k_hi*n + k_hi];
                    else {
                        double a = (th - t[j0]) / (t[j0 + 1] - t[j0]);
                        v_hi = (1.0 - a) * chi_out[(size_t)k_hi*n + j0] + a * chi_out[(size_t)k_hi*n + j0 + 1];
                    }
                } else {
                    v_hi = chi_cv ? 0.0 : chi_out[(size_t)k_hi*n + 0];
                }
                /* Lookup chi_out[k_lo, t_lo - tau] */
                double tl = t_lo - tau;
                double v_lo = 0.0;
                if (tl > 0.0 && k_lo > 0) {
                    int j0 = 0;
                    while (j0 < k_lo - 1 && t[j0 + 1] <= tl) j0++;
                    if (j0 >= k_lo) v_lo = chi_out[(size_t)k_lo*n + k_lo];
                    else {
                        double a = (tl - t[j0]) / (t[j0 + 1] - t[j0]);
                        v_lo = (1.0 - a) * chi_out[(size_t)k_lo*n + j0] + a * chi_out[(size_t)k_lo*n + j0 + 1];
                    }
                } else {
                    v_lo = chi_cv ? 0.0 : chi_out[(size_t)k_lo*n + 0];
                }
                /* Scale by ratio of diagonal kappa? For tau near 0, kap_k = w_lo*kap_lo + w_hi*kap_hi matches naturally! */
                double val = w_lo * v_lo + w_hi * v_hi;
                if (chi_cv && val < 0.0) val = 0.0;
                chi_out[(size_t)k*n + j] = val;
            }
            chi_out[(size_t)k*n + k] = chi_cv ? kap_k : (c_out[k] - p_out[k]);
        }
    }
    free(ks);
}

static void cm_eval(const params_t *p, const double *t, int n,
                    const double *W, const double *Wt,
                    const double *chi, const double *MC,
                    const unsigned char *fmask,
                    double *e_out, double *p_out, double *c_out,
                    double *chi_out, double *MC_out,
                    double *C_out, double *Delta_r_out,
                    fac_stats_t *fst, double *G_min_out, int *n_blocks_out,
                    double *min_ess_out, double *max_hf_err_out,
                    double *t_lin_out, double *t_h_out, double *t_F_out, int *sing_out) {
    double ts0 = wall_time();
    double *G = calloc((size_t)n * n, sizeof(double));
    double *GMC = calloc((size_t)n * n, sizeof(double));
    if (build_G_and_C(n, W, chi, MC, G, GMC, C_out, Delta_r_out, G_min_out, sing_out) != 0) {
        free(G); free(GMC); return;
    }
    double *L = malloc((size_t)n * n * sizeof(double));
    factor_MC(MC, n, p->factor, p->corr_tol, L, fst);
    int r = fst->rank;

    double *WC = malloc((size_t)n * n * sizeof(double));
    double *WCt = malloc((size_t)n * n * sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            WC[(size_t)i*n + j] = W[(size_t)i*n + j] * chi[(size_t)i*n + j];
            WCt[(size_t)j*n + i] = WC[(size_t)i*n + j];
        }
    *t_lin_out = wall_time() - ts0;

    memset(e_out, 0, n * sizeof(double));
    memset(p_out, 0, n * sizeof(double));
    memset(c_out, 0, n * sizeof(double));
    memset(chi_out, 0, (size_t)n * n * sizeof(double));
    memset(MC_out, 0, (size_t)n * n * sizeof(double));
    e_out[0] = p_out[0] = c_out[0] = 0.5 * p->phi;
    MC_out[0] = p->phi;

    block_t *blocks = malloc(n * sizeof(block_t));
    int nb = build_blocks(n, C_out, Delta_r_out, p->block_dmax, p->block_max_k, blocks);
    *n_blocks_out = nb;

    int n_mc = p->n_mc;
    const int BMAX = 64;
    double *xi_chunk = malloc((size_t)BMAX * n * sizeof(double));
    double *yt_chunk = malloc((size_t)BMAX * n * sizeof(double));
    double *rhs_chunk = malloc((size_t)n * BMAX * sizeof(double));
    double *h_chunk = malloc((size_t)n * BMAX * sizeof(double));
    double *v_chunk = malloc((size_t)n * BMAX * sizeof(double));
    double *a_act = malloc((size_t)n * BMAX * sizeof(double));
    double *q_buf = malloc((size_t)n * BMAX * sizeof(double));
    double *F_buf = malloc((size_t)n * BMAX * sizeof(double));
    double *h0_arr = malloc(BMAX * sizeof(double));
    double *w_arr = malloc(BMAX * sizeof(double));
    double *mu_arr = malloc(n * sizeof(double));

    crn_t crn;
    crn_init(&crn, n_mc, n, p->antithetic, (uint64_t)p->seed * 0x9e3779b97f4a7c15ULL + 17ULL);

    double min_ess = 1.0, max_hf_err = 0.0;
    double th_acc = 0.0, tF_acc = 0.0;

    for (int ib = 0; ib < nb; ib++) {
        int k0 = blocks[ib].k0, k1 = blocks[ib].k1, ka = blocks[ib].ka;
        int m = k1 + 1;
        for (int s = 0; s < m; s++) mu_arr[s] = -GMC[(size_t)ka * n + s];

        double sum_w = 0.0, sum_w2 = 0.0;
        double *e_blk = calloc(m, sizeof(double));
        double *p_blk = calloc(m, sizeof(double));
        double *c_blk = calloc(m, sizeof(double));
        double *F_blk = calloc((size_t)(k1 - k0 + 1) * m, sizeof(double));
        double *M_blk = calloc((size_t)(k1 - k0 + 1) * m, sizeof(double));

        for (int b0 = 0; b0 < n_mc; b0 += BMAX) {
            int B = (b0 + BMAX <= n_mc) ? BMAX : (n_mc - b0);
            double t0 = wall_time();
            if (r > 0) {
                int M = m, N = B, K = r, lda = n, ldb = n, ldc = n;
                double one = 1.0, zero = 0.0;
                dgemm_("T", "N", &M, &N, &K, &one, L, &lda, crn.z + (size_t)b0 * n, &ldb, &zero, xi_chunk, &ldc);
            } else {
                for (int b = 0; b < B; b++) memset(xi_chunk + (size_t)b * n, 0, m * sizeof(double));
            }
            for (int b = 0; b < B; b++) {
                const double *xib = xi_chunk + (size_t)b * n;
                double *ytb = yt_chunk + (size_t)b * n;
                for (int k = k0; k <= k1; k++) {
                    const double *Gk = G + (size_t)k * n;
                    double s = 0.0;
                    for (int j = 0; j <= k; j++) s += Gk[j] * xib[j];
                    ytb[k] = s;
                }
            }
            for (int b = 0; b < B; b++) {
                const double *ytb = yt_chunk + (size_t)b * n;
                double yt_ka = ytb[ka];
                double U_m = 0.0;
                if (k0 != k1) {
                    U_m = -1e300;
                    for (int k = k0; k <= k1; k++) {
                        double d_ka = Delta_r_out[k] + Delta_r_out[ka] - 2.0 * C_out[(size_t)k*n + ka];
                        double Zk = (ytb[k] - yt_ka) + d_ka;
                        if (-Zk > U_m) U_m = -Zk;
                    }
                }
                U_m += p->u_pad;
                double u = U_m + crn.v[b0 + b];
                h0_arr[b] = u - yt_ka + Delta_r_out[ka];
                double w = exp(U_m);
                w_arr[b] = w; sum_w += w; sum_w2 += w * w;
                if (ib == nb - 1 && b == 0) {
                    double hf = h0_arr[b] + Delta_r_out[ka];
                    const double *Gka = G + (size_t)ka * n;
                    const double *xib = xi_chunk + (size_t)b * n;
                    for (int j = 0; j <= ka; j++) hf += Gka[j] * (xib[j] + mu_arr[j]);
                    double err = fabs(hf - u);
                    if (err > max_hf_err) max_hf_err = err;
                }
            }
            for (int i = 0; i < m; i++) {
                double mui = mu_arr[i];
                double *rhsi = rhs_chunk + (size_t)i * B;
                for (int b = 0; b < B; b++) rhsi[b] = xi_chunk[(size_t)b * n + i] + mui;
            }
            solve_h_chunk(m, B, t, n, W, WC, chi, Delta_r_out, rhs_chunk, h0_arr, h_chunk, v_chunk);
            th_acc += wall_time() - t0;

            double t1 = wall_time();
            for (int k = k0; k <= k1; k++) {
                int kk = k - k0;
                const double *hk = h_chunk + (size_t)k * B;
                int n_act = 0, act_idx[64];
                double *Frow = F_blk + (size_t)kk * m;
                double *Mrow = M_blk + (size_t)kk * m;
                for (int b = 0; b < B; b++) {
                    if (hk[b] < 0.0) {
                        double wb = w_arr[b], hkb = hk[b];
                        c_blk[k] += wb; p_blk[k] -= wb * hkb; e_blk[k] += 0.5 * wb * hkb * hkb;
                        act_idx[n_act++] = b;
                    }
                }
                if (n_act > 0) {
                    for (int j = 0; j <= k; j++) {
                        const double *hj = h_chunk + (size_t)j * B;
                        double s = 0.0;
                        for (int a = 0; a < n_act; a++) {
                            int b = act_idx[a];
                            double hjb = hj[b];
                            if (hjb < 0.0) s += w_arr[b] * hk[b] * hjb;
                        }
                        Mrow[j] += s;
                    }
                    if (fmask[k]) {
                        int mk = k + 1;
                        for (int i = 0; i < mk; i++) {
                            const double *hi = h_chunk + (size_t)i * B;
                            double *ai = a_act + (size_t)i * n_act;
                            for (int a = 0; a < n_act; a++) ai[a] = (hi[act_idx[a]] < 0.0) ? 1.0 : 0.0;
                        }
                        adjoint_F_chunk_fast(mk, n_act, t, n, W, Wt, WCt, chi, a_act, p->chi_cv, q_buf, F_buf);
                        for (int j = 0; j < mk; j++) {
                            const double *Fj = F_buf + (size_t)j * n_act;
                            double s = 0.0;
                            for (int a = 0; a < n_act; a++) s += w_arr[act_idx[a]] * Fj[a];
                            Frow[j] += s;
                        }
                    }
                }
            }
            tF_acc += wall_time() - t1;
        }
        double ess_ratio = (sum_w2 > 0.0) ? (sum_w * sum_w / (sum_w2 * (double)n_mc)) : 1.0;
        if (ess_ratio < min_ess) min_ess = ess_ratio;
        double w_fac = 0.5 * p->phi / (double)n_mc;
        for (int k = k0; k <= k1; k++) {
            int kk = k - k0;
            c_out[k] = w_fac * c_blk[k];
            p_out[k] = w_fac * p_blk[k];
            e_out[k] = w_fac * e_blk[k];
            double *Frow = F_blk + (size_t)kk * m;
            double *Mrow = M_blk + (size_t)kk * m;
            for (int j = 0; j <= k; j++) {
                if (fmask[k]) chi_out[(size_t)k*n + j] = p->chi_cv ? (w_fac * Frow[j]) : (w_fac * Frow[j] - p_out[k]);
                double mv = w_fac * Mrow[j];
                MC_out[(size_t)k*n + j] = mv; MC_out[(size_t)j*n + k] = mv;
            }
        }
        free(e_blk); free(p_blk); free(c_blk); free(F_blk); free(M_blk);
    }

    if (p->f_adapt) interp_chi_rows_diag(t, n, fmask, c_out, p_out, p->chi_cv, chi_out);

    *min_ess_out = min_ess; *max_hf_err_out = max_hf_err;
    *t_h_out = th_acc; *t_F_out = tF_acc;

    crn_free(&crn);
    free(G); free(GMC); free(L); free(WC); free(WCt); free(blocks);
    free(xi_chunk); free(yt_chunk); free(rhs_chunk); free(h_chunk); free(v_chunk);
    free(a_act); free(q_buf); free(F_buf); free(h0_arr); free(w_arr); free(mu_arr);
}

/* Clean bug-free NAIVE solver (uniform h_0 grid + raw dsyevd_ eigendecomposition) for comparison */
static void naive_eval(const params_t *p, const double *t, int n, const double *W, const double *Wt,
                       const double *chi, const double *MC,
                       double *e_out, double *p_out, double *c_out,
                       double *chi_out, double *MC_out,
                       double *C_out, double *Delta_r_out,
                       fac_stats_t *fst, double *G_min_out, int *sing_out) {
    double *G = (double *)calloc((size_t)n * n, sizeof(double));
    double *GMC = (double *)calloc((size_t)n * n, sizeof(double));
    if (build_G_and_C(n, W, chi, MC, G, GMC, C_out, Delta_r_out, G_min_out, sing_out) != 0) {
        free(G); free(GMC); return;
    }
    double *L = (double *)malloc((size_t)n * n * sizeof(double));
    factor_MC(MC, n, p->factor, p->corr_tol, L, fst);
    double *WC = (double *)malloc((size_t)n * n * sizeof(double));
    double *WCt = (double *)malloc((size_t)n * n * sizeof(double));
    for (int ii=0; ii<n; ii++) for (int jj=0; jj<n; jj++) { WC[(size_t)ii*n+jj] = W[(size_t)ii*n+jj]*chi[(size_t)ii*n+jj]; WCt[(size_t)jj*n+ii] = WC[(size_t)ii*n+jj]; }
    int r = fst->rank;

    memset(e_out, 0, n * sizeof(double));
    memset(p_out, 0, n * sizeof(double));
    memset(c_out, 0, n * sizeof(double));
    memset(chi_out, 0, (size_t)n * n * sizeof(double));
    memset(MC_out, 0, (size_t)n * n * sizeof(double));
    e_out[0] = p_out[0] = c_out[0] = 0.5 * p->phi;
    MC_out[0] = p->phi;

    int nh = p->naive_nh;
    double dh = (p->naive_hmax - p->naive_hmin) / nh;
    int n_mc = p->n_mc;
    const int BMAX = 64;
    double *xi_chunk = (double *)malloc((size_t)BMAX * n * sizeof(double));
    double *rhs_chunk = (double *)malloc((size_t)n * BMAX * sizeof(double));
    double *h_chunk = (double *)malloc((size_t)n * BMAX * sizeof(double));
    double *v_chunk = (double *)malloc((size_t)n * BMAX * sizeof(double));
    double *a_act = (double *)malloc((size_t)n * BMAX * sizeof(double));
    double *q_buf = (double *)malloc((size_t)n * BMAX * sizeof(double));
    double *F_buf = (double *)malloc((size_t)n * BMAX * sizeof(double));
    double *h0_arr = (double *)malloc(BMAX * sizeof(double));

    crn_t crn;
    crn_init(&crn, n_mc, n, 0, (uint64_t)p->seed * 1000003ULL + 7ULL);

    for (int ih = 0; ih < nh; ih++) {
        double h0 = p->naive_hmin + (ih + 0.5) * dh;
        double wh = 0.5 * p->phi * dh * exp(h0) / (double)n_mc;
        for (int b0 = 0; b0 < n_mc; b0 += BMAX) {
            int B = (b0 + BMAX <= n_mc) ? BMAX : (n_mc - b0);
            if (r > 0) {
                int M = n, N = B, K = r;
                double one = 1.0, zero = 0.0;
                dgemm_("T", "N", &M, &N, &K, &one, L, &M, crn.z + (size_t)b0 * n, &M, &zero, xi_chunk, &M);
            } else {
                memset(xi_chunk, 0, (size_t)B * n * sizeof(double));
            }
            for (int i = 0; i < n; i++)
                for (int b = 0; b < B; b++)
                    rhs_chunk[(size_t)i * B + b] = xi_chunk[(size_t)b * n + i];
            for (int b = 0; b < B; b++) h0_arr[b] = h0;
            solve_h_chunk(n, B, t, n, W, WC, chi, Delta_r_out, rhs_chunk, h0_arr, h_chunk, v_chunk);
            for (int k = 1; k < n; k++) {
                const double *hk = h_chunk + (size_t)k * B;
                int n_act = 0, act_idx[64];
                for (int b = 0; b < B; b++) {
                    if (hk[b] < 0.0) {
                        c_out[k] += wh;
                        p_out[k] -= wh * hk[b];
                        e_out[k] += 0.5 * wh * hk[b] * hk[b];
                        act_idx[n_act++] = b;
                    }
                }
                if (n_act > 0) {
                    for (int j = 0; j <= k; j++) {
                        const double *hj = h_chunk + (size_t)j * B;
                        double s = 0.0;
                        for (int a = 0; a < n_act; a++) {
                            double hjb = hj[act_idx[a]];
                            if (hjb < 0.0) s += hk[act_idx[a]] * hjb;
                        }
                        MC_out[(size_t)k*n + j] += wh * s;
                    }
                    int mk = k + 1;
                    for (int i = 0; i < mk; i++) {
                        const double *hi = h_chunk + (size_t)i * B;
                        double *ai = a_act + (size_t)i * n_act;
                        for (int a = 0; a < n_act; a++) ai[a] = (hi[act_idx[a]] < 0.0) ? 1.0 : 0.0;
                    }
                    adjoint_F_chunk_fast(mk, n_act, t, n, W, Wt, WCt, chi, a_act, p->chi_cv, q_buf, F_buf);
                    for (int j = 0; j < mk; j++) {
                        const double *Fj = F_buf + (size_t)j * n_act;
                        double s = 0.0;
                        for (int a = 0; a < n_act; a++) s += Fj[a];
                        chi_out[(size_t)k*n + j] += wh * s;
                    }
                }
            }
        }
    }
    for (int k = 1; k < n; k++) {
        for (int j = 0; j <= k; j++) {
            if (!p->chi_cv) chi_out[(size_t)k*n + j] -= p_out[k];
            MC_out[(size_t)j*n + k] = MC_out[(size_t)k*n + j];
        }
    }
    crn_free(&crn);
    free(G); free(GMC); free(L); free(WC); free(WCt);
    free(xi_chunk); free(rhs_chunk); free(h_chunk); free(v_chunk);
    free(a_act); free(q_buf); free(F_buf); free(h0_arr);
}

/* Pack lower-triangular chi and symmetric lower-triangular MC into a flat vector of length dvec = n*(n+1) */

static void pack_state(int n, const double *chi, const double *MC, double *x) {
    size_t idx = 0;
    for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) x[idx++] = chi[(size_t)i*n + j];
    for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) x[idx++] = MC[(size_t)i*n + j];
}
static void unpack_state(int n, const double *x, double *chi, double *MC) {
    size_t idx = 0;
    memset(chi, 0, (size_t)n * n * sizeof(double));
    for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) chi[(size_t)i*n + j] = x[idx++];
    for (int i = 0; i < n; i++) {
        for (int j = 0; j <= i; j++) {
            double v = x[idx++];
            MC[(size_t)i*n + j] = v; MC[(size_t)j*n + i] = v;
        }
    }
    for (int i = 0; i < n; i++) if (MC[(size_t)i*n + i] < 0.0) MC[(size_t)i*n + i] = 0.0;
}

static int solve_ls_small(int m, const double *Gmat, const double *rhs, double *sol) {
    double *A = malloc((size_t)m * m * sizeof(double)), *y = malloc(m * sizeof(double));
    double tr = 0.0; for (int i = 0; i < m; i++) tr += Gmat[i*m + i];
    double reg = 1e-12 * (tr > 0 ? tr / m : 1.0);
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < m; j++) A[i*m + j] = Gmat[i*m + j] + (i == j ? reg : 0.0);
        y[i] = rhs[i];
    }
    for (int k = 0; k < m; k++) {
        int piv = k; double amax = fabs(A[k*m + k]);
        for (int i = k + 1; i < m; i++) if (fabs(A[i*m + k]) > amax) { amax = fabs(A[i*m + k]); piv = i; }
        if (amax < 1e-30) { free(A); free(y); return -1; }
        if (piv != k) {
            for (int j = k; j < m; j++) { double tmp = A[k*m+j]; A[k*m+j] = A[piv*m+j]; A[piv*m+j] = tmp; }
            double tmp = y[k]; y[k] = y[piv]; y[piv] = tmp;
        }
        for (int i = k + 1; i < m; i++) {
            double f = A[i*m + k] / A[k*m + k];
            for (int j = k + 1; j < m; j++) A[i*m + j] -= f * A[k*m + j];
            y[i] -= f * y[k];
        }
    }
    for (int i = m - 1; i >= 0; i--) {
        double s = y[i];
        for (int j = i + 1; j < m; j++) s -= A[i*m + j] * sol[j];
        sol[i] = s / A[i*m + i];
    }
    free(A); free(y); return 0;
}

int main(int argc, char **argv) {
    params_t p; default_params(&p); parse_args(argc, argv, &p);
    int n = 0;
    double *t = build_grid(&p, &n);
    double *W = malloc((size_t)n * n * sizeof(double));
    double *Wt = malloc((size_t)n * n * sizeof(double));
    build_W(t, n, W, Wt);
    unsigned char *fmask = malloc(n);
    build_F_mask(&p, t, n, fmask);
    int n_frows = 0; for (int k = 1; k < n; k++) if (fmask[k]) n_frows++;

    double *chi = calloc((size_t)n * n, sizeof(double));
    double *MC  = calloc((size_t)n * n, sizeof(double));
    double *chi_new = calloc((size_t)n * n, sizeof(double));
    double *MC_new  = calloc((size_t)n * n, sizeof(double));
    double *C = calloc((size_t)n * n, sizeof(double));
    double *e = calloc(n, sizeof(double)), *pr = calloc(n, sizeof(double));
    double *cc = calloc(n, sizeof(double)), *Dr = calloc(n, sizeof(double));

    if (strcmp(p.init_mode, "dilute") == 0) {
        for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) {
            chi[(size_t)i*n + j] = 0.5 * p.phi * (exp(-(t[i] - t[j])) - exp(-t[i]));
            double mv = p.phi * exp(-(t[i] + t[j]));
            MC[(size_t)i*n + j] = mv; MC[(size_t)j*n + i] = mv;
        }
    } else if (strcmp(p.init_mode, "load") == 0) {
        load_and_interp_checkpoint(p.load_path, t, n, chi, MC);
    }

    size_t dvec = (size_t)n * (n + 1);
    double *xk = malloc(dvec * sizeof(double)), *fk = malloc(dvec * sizeof(double)), *gk = malloc(dvec * sizeof(double));
    int m_aa = p.anderson_m;
    double *X_hist = m_aa > 0 ? malloc((size_t)(m_aa + 1) * dvec * sizeof(double)) : NULL;
    double *F_hist = m_aa > 0 ? malloc((size_t)(m_aa + 1) * dvec * sizeof(double)) : NULL;
    double *dF_buf = m_aa > 0 ? malloc((size_t)m_aa * dvec * sizeof(double)) : NULL;
    int hist_len = 0;

    printf("# dmft_cm: mode=%s factor=%s chi_cv=%d f_adapt=%d(%d/%d) phi_MB=%.4f (RLG=%.4f) tmax=%.2f grid=%s N=%d dt0=%.4f dt_max=%.4f nmc=%d blk_d=%.3f seed=%d aa=%d\n",
           p.mode, p.factor, p.chi_cv, p.f_adapt, n_frows, n-1, p.phi, 0.5*p.phi, p.tmax, p.grid, n, p.dt0, p.dt_max, p.n_mc, p.block_dmax, p.seed, p.anderson_m);
    fflush(stdout);

    double t_start = wall_time();
    fac_stats_t fst; double G_min = 0.0, min_ess = 1.0, max_hf = 0.0;
    int n_blocks = 0, sing = 0, it_done = 0;
    double res_chi = 1.0, res_MC = 1.0;

    for (int it = 0; it < p.max_iter; it++) {
        double ti0 = wall_time(), t_lin = 0, t_h = 0, t_F = 0;
        if (strcmp(p.mode, "cm") == 0) {
            cm_eval(&p, t, n, W, Wt, chi, MC, fmask, e, pr, cc, chi_new, MC_new, C, Dr,
                    &fst, &G_min, &n_blocks, &min_ess, &max_hf, &t_lin, &t_h, &t_F, &sing);
        } else {
            naive_eval(&p, t, n, W, Wt, chi, MC, e, pr, cc, chi_new, MC_new, C, Dr,
                       &fst, &G_min, &sing);
            n_blocks = 0; min_ess = 1.0; max_hf = 0.0;
        }
        if (sing) { printf("SINGULAR M_L at iter %d!\n", it); break; }

        double nc = 0, dc = 0, nm = 0, dm = 0;
        for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) {
            double dci = chi_new[(size_t)i*n + j] - chi[(size_t)i*n + j];
            double dmi = MC_new[(size_t)i*n + j] - MC[(size_t)i*n + j];
            double wt = (i == j) ? 1.0 : 2.0;
            nc += wt * dci * dci; dc += wt * chi[(size_t)i*n + j] * chi[(size_t)i*n + j];
            nm += wt * dmi * dmi; dm += wt * MC[(size_t)i*n + j] * MC[(size_t)i*n + j];
        }
        res_chi = dc > 0 ? sqrt(nc / dc) : sqrt(nc);
        res_MC  = dm > 0 ? sqrt(nm / dm) : sqrt(nm);
        double res = fmax(res_chi, res_MC);
        it_done = it + 1;
        if (p.verbose) {
            printf("it=%2d (%5.2fs: lin=%.2f h=%.2f F=%.2f): rc=%.2e rM=%.2e | rk=%3d/%3d errF=%.1e top=%.3f | blk=%2d ess=%.3f Gmin=%.1e hf=%.1e | e=%.4e p=%.4e c=%.5f DrR=%.4f\n",
                   it, wall_time()-ti0, t_lin, t_h, t_F, res_chi, res_MC, fst.rank, fst.n_active, fst.max_err_rel, fst.top_frac,
                   n_blocks, min_ess, G_min, max_hf, e[n-1], pr[n-1], cc[n-1], 2.0*Dr[n-1]);
            fflush(stdout);
        }
        if (res < p.tol_conv && it >= 2) break;

        if (m_aa > 0) {
            pack_state(n, chi, MC, xk); pack_state(n, chi_new, MC_new, gk);
            for (size_t i = 0; i < dvec; i++) fk[i] = gk[i] - xk[i];
            if (hist_len == m_aa + 1) {
                memmove(X_hist, X_hist + dvec, (size_t)m_aa * dvec * sizeof(double));
                memmove(F_hist, F_hist + dvec, (size_t)m_aa * dvec * sizeof(double));
                hist_len--;
            }
            memcpy(X_hist + (size_t)hist_len * dvec, xk, dvec * sizeof(double));
            memcpy(F_hist + (size_t)hist_len * dvec, fk, dvec * sizeof(double));
            hist_len++;
            int m_cur = hist_len - 1, aa_ok = 0;
            if (m_cur >= 1) {
                const double *f_last = F_hist + (size_t)m_cur * dvec;
                for (int q = 0; q < m_cur; q++) {
                    const double *fp = F_hist + (size_t)q * dvec;
                    double *df = dF_buf + (size_t)q * dvec;
                    for (size_t i = 0; i < dvec; i++) df[i] = f_last[i] - fp[i];
                }
                double *Gmat = calloc((size_t)m_cur * m_cur, sizeof(double));
                double *rhs = calloc(m_cur, sizeof(double)), *gam = calloc(m_cur, sizeof(double));
                for (int q = 0; q < m_cur; q++) {
                    const double *dfq = dF_buf + (size_t)q * dvec; double sr = 0;
                    for (size_t i = 0; i < dvec; i++) sr += dfq[i] * f_last[i];
                    rhs[q] = sr;
                    for (int s = q; s < m_cur; s++) {
                        const double *dfs = dF_buf + (size_t)s * dvec; double sg = 0;
                        for (size_t i = 0; i < dvec; i++) sg += dfq[i] * dfs[i];
                        Gmat[q*m_cur + s] = Gmat[s*m_cur + q] = sg;
                    }
                }
                if (solve_ls_small(m_cur, Gmat, rhs, gam) == 0) {
                    double gsum = 0; for (int q = 0; q < m_cur; q++) gsum += fabs(gam[q]);
                    if (gsum < 20.0) {
                        const double *x_last = X_hist + (size_t)m_cur * dvec;
                        double beta = p.damp;
                        for (size_t i = 0; i < dvec; i++) {
                            double val = x_last[i] + beta * f_last[i];
                            for (int q = 0; q < m_cur; q++)
                                val -= gam[q] * ((x_last[i] - X_hist[(size_t)q*dvec + i]) + beta * dF_buf[(size_t)q*dvec + i]);
                            gk[i] = val;
                        }
                        unpack_state(n, gk, chi, MC); aa_ok = 1;
                    }
                }
                free(Gmat); free(rhs); free(gam);
            }
            if (!aa_ok) {
                for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) {
                    chi[(size_t)i*n + j] = (1-p.damp)*chi[(size_t)i*n + j] + p.damp*chi_new[(size_t)i*n + j];
                    double mv = (1-p.damp)*MC[(size_t)i*n + j] + p.damp*MC_new[(size_t)i*n + j];
                    MC[(size_t)i*n + j] = MC[(size_t)j*n + i] = mv;
                }
            }
        } else {
            for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) {
                chi[(size_t)i*n + j] = (1-p.damp)*chi[(size_t)i*n + j] + p.damp*chi_new[(size_t)i*n + j];
                double mv = (1-p.damp)*MC[(size_t)i*n + j] + p.damp*MC_new[(size_t)i*n + j];
                MC[(size_t)i*n + j] = MC[(size_t)j*n + i] = mv;
            }
        }
    }

    double elapsed = wall_time() - t_start;
    if (!sing) {
        double *G = calloc((size_t)n * n, sizeof(double)), *GMC = calloc((size_t)n * n, sizeof(double));
        build_G_and_C(n, W, chi_new, MC_new, G, GMC, C, Dr, &G_min, &sing);
        double *R_last = malloc(n * sizeof(double)), *R_full = NULL;
        double R_min = 0.5;
        if (p.skip_R) compute_R_lastrow(t, n, chi_new, R_last, &R_min);
        else {
            R_full = malloc((size_t)n * n * sizeof(double));
            compute_pointwise_R(t, n, chi_new, R_full, &R_min);
            for (int j = 0; j < n; j++) R_last[j] = R_full[(size_t)(n-1)*n + j];
        }

        char fname[320];
        snprintf(fname, sizeof(fname), "%s_1t.dat", p.out_prefix);
        FILE *fp = fopen(fname, "w");
        fprintf(fp, "# phi_MB=%.6f phi_RLG=%.6f tmax=%.6f N=%d nmc=%d it=%d elapsed=%.3f r_chi=%.3e r_MC=%.3e rank=%d R_min=%.3e G_min=%.3e min_ess=%.4f max_hf_err=%.3e top_frac=%.4f corr_min_ev=%.3e corr_max_ev=%.3e raw_min=%.3e raw_max=%.3e\n",
                p.phi, 0.5*p.phi, p.tmax, n, p.n_mc, it_done, elapsed, res_chi, res_MC,
                fst.rank, R_min, G_min, min_ess, max_hf, fst.top_frac, fst.corr_min_eval, fst.corr_max_eval, fst.raw_min_eval, fst.raw_max_eval);
        fprintf(fp, "# t e p c Delta_r_MB Delta_r_RLG kappa MC_diag dedt_fd two_d1d2C R_last_0 chi_last_0\n");
        for (int i = 0; i < n; i++) {
            double dedt = NAN, d1d2C = NAN;
            if (i > 0 && i < n - 1) {
                double dtp = t[i+1] - t[i], dtm = t[i] - t[i-1];
                double a = -dtp/(dtm*(dtm+dtp)), b = (dtp-dtm)/(dtm*dtp), g = dtm/(dtp*(dtm+dtp));
                dedt = -(a*e[i-1] + b*e[i] + g*e[i+1]);
                double w[3] = {a, b, g}; int idx3[3] = {i-1, i, i+1}; double s = 0;
                for (int u = 0; u < 3; u++) for (int v = 0; v < 3; v++) s += w[u]*w[v]*C[(size_t)idx3[u]*n + idx3[v]];
                d1d2C = 2.0 * s;
            }
            double r0 = R_full ? R_full[(size_t)i*n] : (i == n-1 ? R_last[0] : 0.5);
            fprintf(fp, "%.8f %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e %.12e\n",
                    t[i], e[i], pr[i], cc[i], Dr[i], 2.0*Dr[i],
                    chi_new[(size_t)i*n + i], MC_new[(size_t)i*n + i], dedt, d1d2C, r0, chi_new[(size_t)i*n]);
        }
        fclose(fp);

        snprintf(fname, sizeof(fname), "%s_lastrow.dat", p.out_prefix);
        fp = fopen(fname, "w");
        fprintf(fp, "# t_prime tau R(T,t') chi_hat(T,t') MC(T,t') C(T,t') Delta_RLG(T,t')\n");
        int k = n - 1;
        for (int j = 0; j < n; j++) {
            double Dkj = Dr[k] + Dr[j] - 2.0 * C[(size_t)k*n + j];
            fprintf(fp, "%.8f %.8f %.12e %.12e %.12e %.12e %.12e\n",
                    t[j], t[k] - t[j], R_last[j], chi_new[(size_t)k*n + j], MC_new[(size_t)k*n + j], C[(size_t)k*n + j], 2.0*Dkj);
        }
        fclose(fp);

        if (p.save_ckpt) {
            snprintf(fname, sizeof(fname), "%s_ckpt.bin", p.out_prefix);
            save_checkpoint(fname, t, n, chi_new, MC_new);
        }
        if (p.save_matrices && R_full) {
            snprintf(fname, sizeof(fname), "%s_mats.bin", p.out_prefix);
            fp = fopen(fname, "wb");
            fwrite(&n, sizeof(int), 1, fp); fwrite(t, sizeof(double), n, fp);
            fwrite(R_full, sizeof(double), (size_t)n*n, fp); fwrite(C, sizeof(double), (size_t)n*n, fp);
            fwrite(chi_new, sizeof(double), (size_t)n*n, fp); fwrite(MC_new, sizeof(double), (size_t)n*n, fp);
            fclose(fp);
        }
        printf("# DONE %.2fs: it=%d rc=%.2e rM=%.2e Rmin=%.3e Gmin=%.3e ess=%.4f e(T)=%.6e p(T)=%.6e c(T)=%.6f DrR(T)=%.6f\n",
               elapsed, it_done, res_chi, res_MC, R_min, G_min, min_ess, e[n-1], pr[n-1], cc[n-1], 2.0*Dr[n-1]);
        free(G); free(GMC); free(R_last); if (R_full) free(R_full);
    }

    free(t); free(W); free(Wt); free(fmask);
    free(chi); free(MC); free(chi_new); free(MC_new); free(C);
    free(e); free(pr); free(cc); free(Dr);
    free(xk); free(fk); free(gk);
    if (X_hist) { free(X_hist); free(F_hist); free(dF_buf); }
    return sing ? 2 : 0;
}
