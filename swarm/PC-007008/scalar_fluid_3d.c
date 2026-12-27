/*
 * scalar_fluid_3d.c — Shared 3D OpenMP coupled scalar-fluid + GW lattice code
 * (Hindmarsh et al. 1704.05871 / 1906.00480; Cutting et al. 2204.03396;
 *  supports both PC-007008 subsonic large-da/a scans and PC-007009 hybrid wall scans)
 *
 * Units: T_c = 1, g_* = 106.75, a_0 = (pi^2/90)*g_*.
 * Equations (exact total-energy-conserving conservative pure-radiation formulation):
 *   p_f = a(phi)*T^4, w_f = 4*p_f, E = (4*gamma^2 - 1)*p_f, Z_i = 4*gamma^2*p_f*v_i
 *   d_t phi = pi
 *   d_t pi  - lapl phi + V_0'(phi) - a'(phi)*T^4 = -eta*gamma*(pi + v.grad phi)
 *   d_t E   + div Z = -a'(phi)*T^4*pi + eta*gamma*(pi + v.grad phi)*pi
 *   d_t Z_i + d_j(Z_i*v_j + p_f*delta_ij) = +a'(phi)*T^4*d_i phi - eta*gamma*(pi + v.grad phi)*d_i phi
 *   d_t^2 U_ij - lapl U_ij = w_f*gamma^2*v_i*v_j   (fluid-only acoustic GW source, matching 1906.00480;
 *                                                    optional + d_i phi * d_j phi via --gw_scalar 1)
 *                                                   (where h^TT = 16*pi*G * Lambda(U))
 *
 * Spatial discretization: 3D FV with minmod MUSCL + relativistic HLLE fluxes (x,y,z) for (E,Z),
 *   2nd-order 7-pt Laplacian for phi and U_ij, periodic BCs everywhere.
 * Time discretization: Strang-split exact-energy-conserving semi-implicit friction + SSP-RK2
 *   for (phi, pi, E, Z), synchronous leapfrog for symmetric 6-component U_ij.
 * Spectral diagnostics: self-contained OpenMP 3D mixed-radix FFT (factors 2, 3, 5; supports
 *   N = 32, 48, 64, 96, 128, 160, 192, 240, 256, 320, 384, ...) — zero external FFTW dependency.
 *
 * Compile:
 *   gcc -O3 -march=native -fopenmp -Wall -o scalar_fluid_3d scalar_fluid_3d.c -lm
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <omp.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define CS      0.57735026918962576451 /* 1/sqrt(3) */
#define G_STAR  106.75
#define A0      ((M_PI * M_PI / 90.0) * G_STAR)
#define P_FLOOR 1e-18

/* ----------------- PRNG (splitmix64) ----------------- */
static uint64_t rng_state = 42ULL;
static double rng_uniform(void) {
    uint64_t z = (rng_state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    z = z ^ (z >> 31);
    return (z >> 11) * (1.0 / 9007199254740992.0);
}

/* ----------------- Model parameters ----------------- */
typedef struct {
    double M2, mu, lam, phi_b, dV0, lw, a0, ab, da_over_a;
    double alpha, Tn, eta;
} Params;

static void init_params_fixed(Params *P, double da_over_a, double M2, double lw, double alpha, double eta) {
    P->a0 = A0;
    P->da_over_a = da_over_a;
    P->dV0 = da_over_a * A0;
    P->ab = A0 - P->dV0;
    P->M2 = M2;
    P->lw = lw;
    double denom = 4.0 / (lw * lw) - M2;
    P->phi_b = sqrt(6.0 * P->dV0 / denom);
    P->mu = (3.0 * M2 + 12.0 * P->dV0 / (P->phi_b * P->phi_b)) / P->phi_b;
    P->lam = (2.0 * M2 + 12.0 * P->dV0 / (P->phi_b * P->phi_b)) / (P->phi_b * P->phi_b);
    P->alpha = alpha;
    P->Tn = pow(da_over_a / (3.0 * alpha), 0.25);
    P->eta = eta;
}

static void init_params_explicit(Params *P, double M2, double mu, double lam, double alpha, double eta) {
    P->a0 = A0;
    P->M2 = M2;
    P->mu = mu;
    P->lam = lam;
    double disc = mu * mu - 4.0 * M2 * lam;
    P->phi_b = (mu + sqrt(disc)) / (2.0 * lam);
    double pb = P->phi_b;
    P->dV0 = -(0.5 * M2 * pb * pb - (mu / 3.0) * pb * pb * pb + 0.25 * lam * pb * pb * pb * pb);
    P->da_over_a = P->dV0 / A0;
    P->ab = A0 - P->dV0;
    double Vpp = (M2 - 2.0 * mu * pb + 3.0 * lam * pb * pb) - 6.0 * P->dV0 / (pb * pb);
    P->lw = 2.0 / sqrt(Vpp);
    P->alpha = alpha;
    P->Tn = pow(P->da_over_a / (3.0 * alpha), 0.25);
    P->eta = eta;
}

static inline double eval_a(const Params *P, double phi) {
    double x = fmin(1.0, fmax(0.0, phi / P->phi_b));
    return P->a0 - P->dV0 * (3.0 * x * x - 2.0 * x * x * x);
}

static inline double eval_da_dphi(const Params *P, double phi) {
    double x = fmin(1.0, fmax(0.0, phi / P->phi_b));
    return -(6.0 * P->dV0 / P->phi_b) * x * (1.0 - x);
}

static inline double eval_V0(const Params *P, double phi) {
    return 0.5 * P->M2 * phi * phi - (P->mu / 3.0) * phi * phi * phi
         + 0.25 * P->lam * phi * phi * phi * phi + P->dV0;
}

static inline double eval_dV0(const Params *P, double phi) {
    return P->M2 * phi - P->mu * phi * phi + P->lam * phi * phi * phi;
}

static double thin_wall_sigma(const Params *P) {
    double disc = P->mu * P->mu - 4.0 * P->M2 * P->lam;
    if (disc < 0.0) disc = 0.0;
    double num = P->mu * P->mu + P->mu * sqrt(disc) - 2.0 * P->M2 * P->lam;
    return pow(num, 1.5) / (24.0 * pow(P->lam, 2.5));
}

/* ----------------- Relativistic EOS & HLLE ----------------- */
static inline double minmod(double a, double b) {
    double m = (fabs(a) < fabs(b)) ? a : b;
    return (a * b > 0.0) ? m : 0.0;
}

static inline void recover_prim3(double E, double Zx, double Zy, double Zz,
                                 double *p_out, double *vx_out, double *vy_out, double *vz_out) {
    E = fmax(E, 3.0 * P_FLOOR);
    double Z2 = Zx * Zx + Zy * Zy + Zz * Zz;
    double Zmag = sqrt(Z2);
    double bz = Zmag / E;
    const double bz_max = 1.0 - 1e-11;
    double scale = bz_max / fmax(bz, bz_max);
    double bz_c = fmin(bz, bz_max);
    double Zmag_c = (bz > bz_max) ? (bz_c * E) : Zmag;
    double vmag = 3.0 * bz_c / (2.0 + sqrt(4.0 - 3.0 * bz_c * bz_c));
    double fac = (Zmag_c > 1e-30) ? (vmag * scale / fmax(Zmag_c, 1e-30)) : 0.0;
    double p = fmax((E - Zmag_c * scale * vmag) / 3.0, P_FLOOR);
    *p_out = p;
    *vx_out = Zx * fac;
    *vy_out = Zy * fac;
    *vz_out = Zz * fac;
}

/* Directional HLLE flux along normal axis n (vn = normal velocity, vt1/vt2 = transverse velocities) */
static inline void hlle_flux_3d(double pL, double vnL, double vt1L, double vt2L,
                                double pR, double vnR, double vt1R, double vt2R,
                                double *FE, double *Fn, double *Ft1, double *Ft2) {
    double v2L = vnL * vnL + vt1L * vt1L + vt2L * vt2L;
    double v2R = vnR * vnR + vt1R * vt1R + vt2R * vt2R;
    const double v2max = 1.0 - 1e-8;
    double sL_v = sqrt(v2max / fmax(v2L, v2max));
    vnL *= sL_v; vt1L *= sL_v; vt2L *= sL_v;
    v2L = fmin(v2L, v2max);
    double sR_v = sqrt(v2max / fmax(v2R, v2max));
    vnR *= sR_v; vt1R *= sR_v; vt2R *= sR_v;
    v2R = fmin(v2R, v2max);

    double g2L = 1.0 / (1.0 - v2L);
    double g2R = 1.0 / (1.0 - v2R);
    double wL = 4.0 * pL, wR = 4.0 * pR;
    double EL = (4.0 * g2L - 1.0) * pL, ER = (4.0 * g2R - 1.0) * pR;
    double ZnL = wL * g2L * vnL, Zt1L = wL * g2L * vt1L, Zt2L = wL * g2L * vt2L;
    double ZnR = wR * g2R * vnR, Zt1R = wR * g2R * vt1R, Zt2R = wR * g2R * vt2R;

    double fEL = ZnL, fER = ZnR;
    double fnL = ZnL * vnL + pL, fnR = ZnR * vnR + pR;
    double ft1L = Zt1L * vnL, ft1R = Zt1R * vnR;
    double ft2L = Zt2L * vnL, ft2R = Zt2R * vnR;

    /* Relativistic signal speeds (exact acoustic eigenvalues for general 3-velocity) */
    double denL = 1.0 - v2L * CS * CS;
    double denR = 1.0 - v2R * CS * CS;
    double s_termL = CS * sqrt((1.0 - v2L) * (1.0 - v2L * CS * CS - vnL * vnL * (1.0 - CS * CS)));
    double s_termR = CS * sqrt((1.0 - v2R) * (1.0 - v2R * CS * CS - vnR * vnR * (1.0 - CS * CS)));
    double lmL = (vnL * (1.0 - CS * CS) - s_termL) / denL;
    double lpL = (vnL * (1.0 - CS * CS) + s_termL) / denL;
    double lmR = (vnR * (1.0 - CS * CS) - s_termR) / denR;
    double lpR = (vnR * (1.0 - CS * CS) + s_termR) / denR;

    double sL = fmin(0.0, fmin(lmL, lmR));
    double sR = fmax(0.0, fmax(lpL, lpR));

    /* Since sL <= 0 <= sR and sR - sL >= min(lpL-lmL, lpR-lmR) > 0 strictly,
     * the unified HLLE formula reduces identically to fL (sL=0) and fR (sR=0)
     * with no branch divergence (enabling full AVX2/SIMD vectorization). */
    double inv = 1.0 / (sR - sL);
    *FE  = (sR * fEL  - sL * fER  + sL * sR * (ER   - EL))   * inv;
    *Fn  = (sR * fnL  - sL * fnR  + sL * sR * (ZnR  - ZnL))  * inv;
    *Ft1 = (sR * ft1L - sL * ft1R + sL * sR * (Zt1R - Zt1L)) * inv;
    *Ft2 = (sR * ft2L - sL * ft2R + sL * sR * (Zt2R - Zt2L)) * inv;
}

/* ----------------- Self-contained mixed-radix 1D FFT (factors 2, 3, 5) ----------------- */
static int check_smooth235(int n) {
    while (n % 2 == 0) n /= 2;
    while (n % 3 == 0) n /= 3;
    while (n % 5 == 0) n /= 5;
    return (n == 1);
}

static void fft_rec(const double *in_re, const double *in_im,
                    double *out_re, double *out_im,
                    int n, int stride, int sign,
                    double *work_re, double *work_im) {
    if (n == 1) {
        out_re[0] = in_re[0];
        out_im[0] = in_im[0];
        return;
    }
    int r = (n % 2 == 0) ? 2 : ((n % 3 == 0) ? 3 : 5);
    int m = n / r;
    double *sub_re = work_re;
    double *sub_im = work_im;
    double *next_wre = work_re + n;
    double *next_wim = work_im + n;

    for (int k = 0; k < r; k++) {
        fft_rec(in_re + k * stride, in_im + k * stride,
                sub_re + k * m, sub_im + k * m,
                m, stride * r, sign, next_wre, next_wim);
    }

    double base = sign * 2.0 * M_PI / n;
    if (r == 2) {
        for (int j = 0; j < m; j++) {
            double ang = base * j;
            double wr = cos(ang), wi = sin(ang);
            double tr = wr * sub_re[m + j] - wi * sub_im[m + j];
            double ti = wr * sub_im[m + j] + wi * sub_re[m + j];
            out_re[j]     = sub_re[j] + tr;
            out_im[j]     = sub_im[j] + ti;
            out_re[m + j] = sub_re[j] - tr;
            out_im[m + j] = sub_im[j] - ti;
        }
    } else if (r == 3) {
        double c3 = cos(sign * 2.0 * M_PI / 3.0);
        double s3 = sin(sign * 2.0 * M_PI / 3.0);
        for (int j = 0; j < m; j++) {
            double a1 = base * j, a2 = 2.0 * a1;
            double w1r = cos(a1), w1i = sin(a1);
            double w2r = cos(a2), w2i = sin(a2);
            double x0r = sub_re[j], x0i = sub_im[j];
            double x1r = w1r * sub_re[m + j] - w1i * sub_im[m + j];
            double x1i = w1r * sub_im[m + j] + w1i * sub_re[m + j];
            double x2r = w2r * sub_re[2 * m + j] - w2i * sub_im[2 * m + j];
            double x2i = w2r * sub_im[2 * m + j] + w2i * sub_re[2 * m + j];
            double sumr = x1r + x2r, sumi = x1i + x2i;
            double diffr = x1r - x2r, diffi = x1i - x2i;
            out_re[j]         = x0r + sumr;
            out_im[j]         = x0i + sumi;
            out_re[m + j]     = x0r + c3 * sumr - s3 * diffi;
            out_im[m + j]     = x0i + c3 * sumi + s3 * diffr;
            out_re[2 * m + j] = x0r + c3 * sumr + s3 * diffi;
            out_im[2 * m + j] = x0i + c3 * sumi - s3 * diffr;
        }
    } else { /* r == 5 */
        double wr_tw[5][5], wi_tw[5][5];
        for (int p = 0; p < 5; p++)
            for (int q = 0; q < 5; q++) {
                double a = sign * 2.0 * M_PI * p * q / 5.0;
                wr_tw[p][q] = cos(a);
                wi_tw[p][q] = sin(a);
            }
        for (int j = 0; j < m; j++) {
            double xr[5], xi[5];
            for (int k = 0; k < 5; k++) {
                double a = base * j * k;
                double wk_r = cos(a), wk_i = sin(a);
                xr[k] = wk_r * sub_re[k * m + j] - wk_i * sub_im[k * m + j];
                xi[k] = wk_r * sub_im[k * m + j] + wk_i * sub_re[k * m + j];
            }
            for (int p = 0; p < 5; p++) {
                double sr = 0.0, si = 0.0;
                for (int k = 0; k < 5; k++) {
                    sr += wr_tw[p][k] * xr[k] - wi_tw[p][k] * xi[k];
                    si += wr_tw[p][k] * xi[k] + wi_tw[p][k] * xr[k];
                }
                out_re[p * m + j] = sr;
                out_im[p * m + j] = si;
            }
        }
    }
}

/* OpenMP 3D complex-to-complex forward FFT of a real scalar field f[N^3] -> (Re, Im)[N^3] */
static void fft3d_real_fwd(int N, const double *real_in, double *re, double *im) {
    size_t N2 = (size_t)N * N;
    size_t N3 = N2 * N;
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < N3; i++) {
        re[i] = real_in[i];
        im[i] = 0.0;
    }
    /* Scratch space size for recursive mixed-radix of length N: < 2*N per level <= 3*N*log2(N) -> use 4*N*32? No, sum_l n_l <= 2*N! Exact bound: N + N/2 + N/4 + ... < 2*N! */
    int work_len = 2 * N + 32;

    /* Pass 1: along z (stride 1) */
    #pragma omp parallel
    {
        double *tr = malloc(N * sizeof(double));
        double *ti = malloc(N * sizeof(double));
        double *wr = malloc(work_len * sizeof(double));
        double *wi = malloc(work_len * sizeof(double));
        #pragma omp for schedule(static)
        for (int xy = 0; xy < N * N; xy++) {
            size_t base = (size_t)xy * N;
            fft_rec(re + base, im + base, tr, ti, N, 1, -1, wr, wi);
            memcpy(re + base, tr, N * sizeof(double));
            memcpy(im + base, ti, N * sizeof(double));
        }
        free(tr); free(ti); free(wr); free(wi);
    }

    /* Pass 2: along y (stride N) */
    #pragma omp parallel
    {
        double *xr = malloc(N * sizeof(double));
        double *xi = malloc(N * sizeof(double));
        double *tr = malloc(N * sizeof(double));
        double *ti = malloc(N * sizeof(double));
        double *wr = malloc(work_len * sizeof(double));
        double *wi = malloc(work_len * sizeof(double));
        #pragma omp for collapse(2) schedule(static)
        for (int x = 0; x < N; x++) {
            for (int z = 0; z < N; z++) {
                size_t base = (size_t)x * N2 + z;
                for (int y = 0; y < N; y++) {
                    xr[y] = re[base + (size_t)y * N];
                    xi[y] = im[base + (size_t)y * N];
                }
                fft_rec(xr, xi, tr, ti, N, 1, -1, wr, wi);
                for (int y = 0; y < N; y++) {
                    re[base + (size_t)y * N] = tr[y];
                    im[base + (size_t)y * N] = ti[y];
                }
            }
        }
        free(xr); free(xi); free(tr); free(ti); free(wr); free(wi);
    }

    /* Pass 3: along x (stride N^2) */
    #pragma omp parallel
    {
        double *xr = malloc(N * sizeof(double));
        double *xi = malloc(N * sizeof(double));
        double *tr = malloc(N * sizeof(double));
        double *ti = malloc(N * sizeof(double));
        double *wr = malloc(work_len * sizeof(double));
        double *wi = malloc(work_len * sizeof(double));
        #pragma omp for collapse(2) schedule(static)
        for (int y = 0; y < N; y++) {
            for (int z = 0; z < N; z++) {
                size_t base = (size_t)y * N + z;
                for (int x = 0; x < N; x++) {
                    xr[x] = re[base + (size_t)x * N2];
                    xi[x] = im[base + (size_t)x * N2];
                }
                fft_rec(xr, xi, tr, ti, N, 1, -1, wr, wi);
                for (int x = 0; x < N; x++) {
                    re[base + (size_t)x * N2] = tr[x];
                    im[base + (size_t)x * N2] = ti[x];
                }
            }
        }
        free(xr); free(xi); free(tr); free(ti); free(wr); free(wi);
    }
}

/* ----------------- 3D Grid State ----------------- */
typedef struct {
    int N;
    size_t N3;
    double dx, L;
    int use_gw;
    int gw_scalar; /* 0 = fluid-only acoustic source (default, 1906.00480); 1 = fluid + scalar gradient */

    double *phi, *pi, *E, *Zx, *Zy, *Zz;
    double *phi1, *pi1, *E1, *Zx1, *Zy1, *Zz1;
    double *dphi, *dpi, *dE, *dZx, *dZy, *dZz;
    double *p, *vx, *vy, *vz;

    /* Symmetric 6 components: 0=xx, 1=yy, 2=zz, 3=xy, 4=xz, 5=yz */
    double *U[6], *Uprev[6];
} Grid;

static inline size_t idx3(int N, int x, int y, int z) {
    return ((size_t)x * N + y) * N + z;
}

static size_t alloc_grid(Grid *G, int N, double dx, int use_gw, int gw_scalar) {
    memset(G, 0, sizeof(*G));
    G->N = N;
    G->N3 = (size_t)N * N * N;
    G->dx = dx;
    G->L = N * dx;
    G->use_gw = use_gw;
    G->gw_scalar = gw_scalar;
    size_t n = G->N3;
    G->phi = calloc(n, sizeof(double)); G->pi = calloc(n, sizeof(double));
    G->E = calloc(n, sizeof(double)); G->Zx = calloc(n, sizeof(double));
    G->Zy = calloc(n, sizeof(double)); G->Zz = calloc(n, sizeof(double));
    G->phi1 = calloc(n, sizeof(double)); G->pi1 = calloc(n, sizeof(double));
    G->E1 = calloc(n, sizeof(double)); G->Zx1 = calloc(n, sizeof(double));
    G->Zy1 = calloc(n, sizeof(double)); G->Zz1 = calloc(n, sizeof(double));
    G->dphi = calloc(n, sizeof(double)); G->dpi = calloc(n, sizeof(double));
    G->dE = calloc(n, sizeof(double)); G->dZx = calloc(n, sizeof(double));
    G->dZy = calloc(n, sizeof(double)); G->dZz = calloc(n, sizeof(double));
    G->p = calloc(n, sizeof(double)); G->vx = calloc(n, sizeof(double));
    G->vy = calloc(n, sizeof(double)); G->vz = calloc(n, sizeof(double));
    size_t n_arrays = 22;
    if (use_gw) {
        for (int c = 0; c < 6; c++) {
            G->U[c] = calloc(n, sizeof(double));
            G->Uprev[c] = calloc(n, sizeof(double));
        }
        n_arrays += 12;
    }
    if (!G->phi || !G->dZz || (use_gw && !G->Uprev[5])) {
        fprintf(stderr, "Allocation failed for N=%d\n", N);
        exit(2);
    }
    return n_arrays * n * sizeof(double);
}

static void free_grid(Grid *G) {
    free(G->phi); free(G->pi); free(G->E); free(G->Zx); free(G->Zy); free(G->Zz);
    free(G->phi1); free(G->pi1); free(G->E1); free(G->Zx1); free(G->Zy1); free(G->Zz1);
    free(G->dphi); free(G->dpi); free(G->dE); free(G->dZx); free(G->dZy); free(G->dZz);
    free(G->p); free(G->vx); free(G->vy); free(G->vz);
    if (G->use_gw) {
        for (int c = 0; c < 6; c++) { free(G->U[c]); free(G->Uprev[c]); }
    }
}

/* Compute RHS of scalar + hydro (1-pass face fluxes: 2x fewer HLLE evals, 0 extra RAM, bit-exact conservation!) */
static void compute_rhs_3d(Grid *G, const Params *P,
                           const double *phi, const double *pi,
                           const double *E, const double *Zx, const double *Zy, const double *Zz,
                           double *dphi, double *dpi,
                           double *dE, double *dZx, double *dZy, double *dZz) {
    const int N = G->N;
    const double inv_dx = 1.0 / G->dx;
    const double inv_2dx = 0.5 / G->dx;
    const double inv_dx2 = inv_dx * inv_dx;

    /* Pass 1: primitive recovery */
    #pragma omp parallel for simd schedule(static)
    for (size_t i = 0; i < G->N3; i++) {
        recover_prim3(E[i], Zx[i], Zy[i], Zz[i], &G->p[i], &G->vx[i], &G->vy[i], &G->vz[i]);
    }

    /* Pass 2: scalar RHS + fluid a' T^4 source terms (zero fluxes yet) */
    #pragma omp parallel for collapse(2) schedule(static)
    for (int x = 0; x < N; x++) {
        for (int y = 0; y < N; y++) {
            int xm1 = (x == 0) ? N - 1 : x - 1;
            int xp1 = (x == N - 1) ? 0 : x + 1;
            int ym1 = (y == 0) ? N - 1 : y - 1;
            int yp1 = (y == N - 1) ? 0 : y + 1;
            size_t row   = ((size_t)x * N + y) * N;
            const double *restrict ph_c  = phi + row;
            const double *restrict ph_xm = phi + ((size_t)xm1 * N + y) * N;
            const double *restrict ph_xp = phi + ((size_t)xp1 * N + y) * N;
            const double *restrict ph_ym = phi + ((size_t)x * N + ym1) * N;
            const double *restrict ph_yp = phi + ((size_t)x * N + yp1) * N;
            const double *restrict pi_c  = pi + row;
            const double *restrict p_c   = G->p + row;
            double *restrict o_dphi = dphi + row;
            double *restrict o_dpi  = dpi  + row;
            double *restrict o_dE   = dE   + row;
            double *restrict o_dZx  = dZx  + row;
            double *restrict o_dZy  = dZy  + row;
            double *restrict o_dZz  = dZz  + row;

            for (int z = 0; z < N; z++) {
                int zm1 = (z == 0) ? N - 1 : z - 1;
                int zp1 = (z == N - 1) ? 0 : z + 1;
                double ph = ph_c[z];
                double lapl = (ph_xp[z] + ph_xm[z] + ph_yp[z] + ph_ym[z] + ph_c[zp1] + ph_c[zm1] - 6.0 * ph) * inv_dx2;
                double dpx = (ph_xp[z] - ph_xm[z]) * inv_2dx;
                double dpy = (ph_yp[z] - ph_ym[z]) * inv_2dx;
                double dpz = (ph_c[zp1] - ph_c[zm1]) * inv_2dx;

                double a = eval_a(P, ph);
                double ap = eval_da_dphi(P, ph);
                double T4 = p_c[z] / a;
                double dVdphi = eval_dV0(P, ph) - ap * T4;

                o_dphi[z] = pi_c[z];
                o_dpi[z]  = lapl - dVdphi;
                o_dE[z]   = -ap * T4 * pi_c[z];
                o_dZx[z]  =  ap * T4 * dpx;
                o_dZy[z]  =  ap * T4 * dpy;
                o_dZz[z]  =  ap * T4 * dpz;
            }
        }
    }

    /* Pass 3a: X-face fluxes (contiguous stride-1 inner z loop, race-free over y) */
    #pragma omp parallel for schedule(static)
    for (int y = 0; y < N; y++) {
        size_t stride_x = (size_t)N * N;
        size_t y_off = (size_t)y * N;
        for (int x = 0; x < N; x++) {
            int xm  = (x == 0) ? N - 1 : x - 1;
            int xp  = (x == N - 1) ? 0 : x + 1;
            int xp2 = (xp == N - 1) ? 0 : xp + 1;
            size_t om  = xm  * stride_x + y_off;
            size_t oc  = x   * stride_x + y_off;
            size_t op  = xp  * stride_x + y_off;
            size_t op2 = xp2 * stride_x + y_off;

            const double *restrict pm  = G->p  + om,  *restrict pc_a = G->p  + oc,  *restrict pr_a = G->p  + op,  *restrict pp2 = G->p  + op2;
            const double *restrict vxm = G->vx + om,  *restrict vxc_a = G->vx + oc, *restrict vxr_a = G->vx + op, *restrict vxp2 = G->vx + op2;
            const double *restrict vym = G->vy + om,  *restrict vyc_a = G->vy + oc, *restrict vyr_a = G->vy + op, *restrict vyp2 = G->vy + op2;
            const double *restrict vzm = G->vz + om,  *restrict vzc_a = G->vz + oc, *restrict vzr_a = G->vz + op, *restrict vzp2 = G->vz + op2;

            double *restrict dEc  = dE  + oc, *restrict dEp  = dE  + op;
            double *restrict dZxc = dZx + oc, *restrict dZxp = dZx + op;
            double *restrict dZyc = dZy + oc, *restrict dZyp = dZy + op;
            double *restrict dZzc = dZz + oc, *restrict dZzp = dZz + op;

            #pragma omp simd
            for (int z = 0; z < N; z++) {
                double pc = pc_a[z], pr = pr_a[z];
                double vxc = vxc_a[z], vxr = vxr_a[z];
                double vyc = vyc_a[z], vyr = vyr_a[z];
                double vzc = vzc_a[z], vzr = vzr_a[z];

                double pL = fmax(pc  + 0.5 * minmod(pc  - pm[z],  pr  - pc), P_FLOOR);
                double pR = fmax(pr  - 0.5 * minmod(pr  - pc,     pp2[z]  - pr), P_FLOOR);
                double xL = vxc + 0.5 * minmod(vxc - vxm[z], vxr - vxc);
                double xR = vxr - 0.5 * minmod(vxr - vxc,    vxp2[z] - vxr);
                double yL = vyc + 0.5 * minmod(vyc - vym[z], vyr - vyc);
                double yR = vyr - 0.5 * minmod(vyr - vyc,    vyp2[z] - vyr);
                double zL = vzc + 0.5 * minmod(vzc - vzm[z], vzr - vzc);
                double zR = vzr - 0.5 * minmod(vzr - vzc,    vzp2[z] - vzr);

                double FE, Fn, Ft1, Ft2;
                hlle_flux_3d(pL, xL, yL, zL, pR, xR, yR, zR, &FE, &Fn, &Ft1, &Ft2);
                FE *= inv_dx; Fn *= inv_dx; Ft1 *= inv_dx; Ft2 *= inv_dx;
                dEc[z]  -= FE;  dEp[z]  += FE;
                dZxc[z] -= Fn;  dZxp[z] += Fn;
                dZyc[z] -= Ft1; dZyp[z] += Ft1;
                dZzc[z] -= Ft2; dZzp[z] += Ft2;
            }
        }
    }

    /* Pass 3b: Y-face fluxes (contiguous stride-1 inner z loop, race-free over x) */
    #pragma omp parallel for schedule(static)
    for (int x = 0; x < N; x++) {
        size_t x_off = (size_t)x * N * N;
        for (int y = 0; y < N; y++) {
            int ym  = (y == 0) ? N - 1 : y - 1;
            int yp  = (y == N - 1) ? 0 : y + 1;
            int yp2 = (yp == N - 1) ? 0 : yp + 1;
            size_t om  = x_off + (size_t)ym  * N;
            size_t oc  = x_off + (size_t)y   * N;
            size_t op  = x_off + (size_t)yp  * N;
            size_t op2 = x_off + (size_t)yp2 * N;

            const double *restrict pm  = G->p  + om,  *restrict pc_a = G->p  + oc,  *restrict pr_a = G->p  + op,  *restrict pp2 = G->p  + op2;
            const double *restrict vxm = G->vx + om,  *restrict vxc_a = G->vx + oc, *restrict vxr_a = G->vx + op, *restrict vxp2 = G->vx + op2;
            const double *restrict vym = G->vy + om,  *restrict vyc_a = G->vy + oc, *restrict vyr_a = G->vy + op, *restrict vyp2 = G->vy + op2;
            const double *restrict vzm = G->vz + om,  *restrict vzc_a = G->vz + oc, *restrict vzr_a = G->vz + op, *restrict vzp2 = G->vz + op2;

            double *restrict dEc  = dE  + oc, *restrict dEp  = dE  + op;
            double *restrict dZxc = dZx + oc, *restrict dZxp = dZx + op;
            double *restrict dZyc = dZy + oc, *restrict dZyp = dZy + op;
            double *restrict dZzc = dZz + oc, *restrict dZzp = dZz + op;

            #pragma omp simd
            for (int z = 0; z < N; z++) {
                double pc = pc_a[z], pr = pr_a[z];
                double vxc = vxc_a[z], vxr = vxr_a[z];
                double vyc = vyc_a[z], vyr = vyr_a[z];
                double vzc = vzc_a[z], vzr = vzr_a[z];

                double pL = fmax(pc  + 0.5 * minmod(pc  - pm[z],  pr  - pc), P_FLOOR);
                double pR = fmax(pr  - 0.5 * minmod(pr  - pc,     pp2[z]  - pr), P_FLOOR);
                double yL = vyc + 0.5 * minmod(vyc - vym[z], vyr - vyc);
                double yR = vyr - 0.5 * minmod(vyr - vyc,    vyp2[z] - vyr);
                double xL = vxc + 0.5 * minmod(vxc - vxm[z], vxr - vxc);
                double xR = vxr - 0.5 * minmod(vxr - vxc,    vxp2[z] - vxr);
                double zL = vzc + 0.5 * minmod(vzc - vzm[z], vzr - vzc);
                double zR = vzr - 0.5 * minmod(vzr - vzc,    vzp2[z] - vzr);

                double FE, Fn, Ft1, Ft2;
                hlle_flux_3d(pL, yL, xL, zL, pR, yR, xR, zR, &FE, &Fn, &Ft1, &Ft2);
                FE *= inv_dx; Fn *= inv_dx; Ft1 *= inv_dx; Ft2 *= inv_dx;
                dEc[z]  -= FE;  dEp[z]  += FE;
                dZyc[z] -= Fn;  dZyp[z] += Fn;
                dZxc[z] -= Ft1; dZxp[z] += Ft1;
                dZzc[z] -= Ft2; dZzp[z] += Ft2;
            }
        }
    }

    /* Pass 3c: Z-face fluxes (contiguous stride-1 with row buffers for SIMD, race-free over (x,y)) */
    #pragma omp parallel
    {
        double *fE  = malloc((size_t)N * sizeof(double));
        double *fN  = malloc((size_t)N * sizeof(double));
        double *fT1 = malloc((size_t)N * sizeof(double));
        double *fT2 = malloc((size_t)N * sizeof(double));

        #pragma omp for collapse(2) schedule(static)
        for (int x = 0; x < N; x++) {
            for (int y = 0; y < N; y++) {
                size_t base = ((size_t)x * N + y) * N;
                const double *restrict pr_p  = G->p  + base;
                const double *restrict pr_vx = G->vx + base;
                const double *restrict pr_vy = G->vy + base;
                const double *restrict pr_vz = G->vz + base;
                double *restrict o_dE  = dE  + base;
                double *restrict o_dZx = dZx + base;
                double *restrict o_dZy = dZy + base;
                double *restrict o_dZz = dZz + base;

                /* Interior z = 1..N-3 (no periodic wraparound -> full AVX2 SIMD) */
                for (int z = 1; z < N - 2; z++) {
                    double pc = pr_p[z],  pr = pr_p[z + 1];
                    double vxc = pr_vx[z], vxr = pr_vx[z + 1];
                    double vyc = pr_vy[z], vyr = pr_vy[z + 1];
                    double vzc = pr_vz[z], vzr = pr_vz[z + 1];

                    double pL = fmax(pc  + 0.5 * minmod(pc  - pr_p[z - 1],  pr  - pc), P_FLOOR);
                    double pR = fmax(pr  - 0.5 * minmod(pr  - pc,           pr_p[z + 2]  - pr), P_FLOOR);
                    double zL = vzc + 0.5 * minmod(vzc - pr_vz[z - 1], vzr - vzc);
                    double zR = vzr - 0.5 * minmod(vzr - vzc,          pr_vz[z + 2] - vzr);
                    double xL = vxc + 0.5 * minmod(vxc - pr_vx[z - 1], vxr - vxc);
                    double xR = vxr - 0.5 * minmod(vxr - vxc,          pr_vx[z + 2] - vxr);
                    double yL = vyc + 0.5 * minmod(vyc - pr_vy[z - 1], vyr - vyc);
                    double yR = vyr - 0.5 * minmod(vyr - vyc,          pr_vy[z + 2] - vyr);

                    double FE, Fn, Ft1, Ft2;
                    hlle_flux_3d(pL, zL, xL, yL, pR, zR, xR, yR, &FE, &Fn, &Ft1, &Ft2);
                    fE[z]  = FE  * inv_dx;
                    fN[z]  = Fn  * inv_dx;
                    fT1[z] = Ft1 * inv_dx;
                    fT2[z] = Ft2 * inv_dx;
                }
                /* Boundary z = 0, N-2, N-1 */
                {
                    int bzs[3] = { 0, N - 2, N - 1 };
                    for (int bi = 0; bi < 3; bi++) {
                        int z = bzs[bi];
                        int zm  = (z == 0) ? N - 1 : z - 1;
                        int zp  = (z == N - 1) ? 0 : z + 1;
                        int zp2 = (zp == N - 1) ? 0 : zp + 1;
                        double pc = pr_p[z],  pr = pr_p[zp];
                        double vxc = pr_vx[z], vxr = pr_vx[zp];
                        double vyc = pr_vy[z], vyr = pr_vy[zp];
                        double vzc = pr_vz[z], vzr = pr_vz[zp];
                        double pL = fmax(pc  + 0.5 * minmod(pc  - pr_p[zm],  pr  - pc), P_FLOOR);
                        double pR = fmax(pr  - 0.5 * minmod(pr  - pc,        pr_p[zp2]  - pr), P_FLOOR);
                        double zL = vzc + 0.5 * minmod(vzc - pr_vz[zm], vzr - vzc);
                        double zR = vzr - 0.5 * minmod(vzr - vzc,       pr_vz[zp2] - vzr);
                        double xL = vxc + 0.5 * minmod(vxc - pr_vx[zm], vxr - vxc);
                        double xR = vxr - 0.5 * minmod(vxr - vxc,       pr_vx[zp2] - vxr);
                        double yL = vyc + 0.5 * minmod(vyc - pr_vy[zm], vyr - vyc);
                        double yR = vyr - 0.5 * minmod(vyr - vyc,       pr_vy[zp2] - vyr);
                        double FE, Fn, Ft1, Ft2;
                        hlle_flux_3d(pL, zL, xL, yL, pR, zR, xR, yR, &FE, &Fn, &Ft1, &Ft2);
                        fE[z]  = FE  * inv_dx;
                        fN[z]  = Fn  * inv_dx;
                        fT1[z] = Ft1 * inv_dx;
                        fT2[z] = Ft2 * inv_dx;
                    }
                }
                o_dE[0]  += fE[N - 1]  - fE[0];
                o_dZz[0] += fN[N - 1]  - fN[0];
                o_dZx[0] += fT1[N - 1] - fT1[0];
                o_dZy[0] += fT2[N - 1] - fT2[0];
                for (int z = 1; z < N; z++) {
                    o_dE[z]  += fE[z - 1]  - fE[z];
                    o_dZz[z] += fN[z - 1]  - fN[z];
                    o_dZx[z] += fT1[z - 1] - fT1[z];
                    o_dZy[z] += fT2[z - 1] - fT2[z];
                }
            }
        }
        free(fE); free(fN); free(fT1); free(fT2);
    }
}

static void apply_friction_3d(Grid *G, const Params *P, double dt) {
    if (P->eta <= 0.0) return;
    const int N = G->N;
    const double inv_2dx = 0.5 / G->dx;
    #pragma omp parallel for collapse(2) schedule(static)
    for (int x = 0; x < N; x++) {
        for (int y = 0; y < N; y++) {
            int xm1 = (x == 0) ? N - 1 : x - 1;
            int xp1 = (x == N - 1) ? 0 : x + 1;
            int ym1 = (y == 0) ? N - 1 : y - 1;
            int yp1 = (y == N - 1) ? 0 : y + 1;
            for (int z = 0; z < N; z++) {
                int zm1 = (z == 0) ? N - 1 : z - 1;
                int zp1 = (z == N - 1) ? 0 : z + 1;
                size_t c = idx3(N, x, y, z);
                double dpx = (G->phi[idx3(N, xp1, y, z)] - G->phi[idx3(N, xm1, y, z)]) * inv_2dx;
                double dpy = (G->phi[idx3(N, x, yp1, z)] - G->phi[idx3(N, x, ym1, z)]) * inv_2dx;
                double dpz = (G->phi[idx3(N, x, y, zp1)] - G->phi[idx3(N, x, y, zm1)]) * inv_2dx;
                double pi_old = G->pi[c];
                if (fabs(pi_old) < 1e-14 && dpx * dpx + dpy * dpy + dpz * dpz < 1e-26) continue;
                double p, vx, vy, vz;
                recover_prim3(G->E[c], G->Zx[c], G->Zy[c], G->Zz[c], &p, &vx, &vy, &vz);
                double v2 = vx * vx + vy * vy + vz * vz;
                if (v2 > 1.0 - 1e-8) v2 = 1.0 - 1e-8;
                double gam = 1.0 / sqrt(1.0 - v2);
                double c_f = P->eta * gam;
                double vdp = vx * dpx + vy * dpy + vz * dpz;
                double pi_new = (pi_old - dt * c_f * vdp) / (1.0 + dt * c_f);
                double S_eff = c_f * (pi_new + vdp);
                double pi_mid = 0.5 * (pi_old + pi_new);
                G->pi[c] = pi_new;
                G->E[c]  += dt * S_eff * pi_mid;
                G->Zx[c] -= dt * S_eff * dpx;
                G->Zy[c] -= dt * S_eff * dpy;
                G->Zz[c] -= dt * S_eff * dpz;
                if (G->E[c] < 3.0 * P_FLOOR) G->E[c] = 3.0 * P_FLOOR;
            }
        }
    }
}

static void step_gw_3d(Grid *G, double dt) {
    if (!G->use_gw) return;
    const int N = G->N;
    const double dt2 = dt * dt;
    const double inv_dx2 = 1.0 / (G->dx * G->dx);
    const double inv_2dx = 0.5 / G->dx;
    const int inc_sc = G->gw_scalar;

    /* Refresh primitives at current state */
    #pragma omp parallel for simd schedule(static)
    for (size_t i = 0; i < G->N3; i++) {
        recover_prim3(G->E[i], G->Zx[i], G->Zy[i], G->Zz[i], &G->p[i], &G->vx[i], &G->vy[i], &G->vz[i]);
    }

    #pragma omp parallel
    {
        double *Tbuf = malloc(6 * (size_t)N * sizeof(double));
        double *T0 = Tbuf,           *T1 = Tbuf + N,     *T2 = Tbuf + 2 * N;
        double *T3 = Tbuf + 3 * N,   *T4 = Tbuf + 4 * N, *T5 = Tbuf + 5 * N;

        #pragma omp for collapse(2) schedule(static)
        for (int x = 0; x < N; x++) {
            for (int y = 0; y < N; y++) {
                int xm1 = (x == 0) ? N - 1 : x - 1;
                int xp1 = (x == N - 1) ? 0 : x + 1;
                int ym1 = (y == 0) ? N - 1 : y - 1;
                int yp1 = (y == N - 1) ? 0 : y + 1;
                size_t row   = ((size_t)x * N + y) * N;
                size_t rowxm = ((size_t)xm1 * N + y) * N;
                size_t rowxp = ((size_t)xp1 * N + y) * N;
                size_t rowym = ((size_t)x * N + ym1) * N;
                size_t rowyp = ((size_t)x * N + yp1) * N;

                const double *restrict pr_p  = G->p  + row;
                const double *restrict pr_vx = G->vx + row;
                const double *restrict pr_vy = G->vy + row;
                const double *restrict pr_vz = G->vz + row;

                if (!inc_sc) {
                    /* Fluid-only acoustic stress T_ij = w_f * gamma^2 * v_i * v_j (1906.00480) */
                    for (int z = 0; z < N; z++) {
                        double vx = pr_vx[z], vy = pr_vy[z], vz = pr_vz[z];
                        double v2 = fmin(vx * vx + vy * vy + vz * vz, 1.0 - 1e-8);
                        double wg2 = 4.0 * pr_p[z] / (1.0 - v2);
                        T0[z] = wg2 * vx * vx;
                        T1[z] = wg2 * vy * vy;
                        T2[z] = wg2 * vz * vz;
                        T3[z] = wg2 * vx * vy;
                        T4[z] = wg2 * vx * vz;
                        T5[z] = wg2 * vy * vz;
                    }
                } else {
                    const double *restrict ph_c  = G->phi + row;
                    const double *restrict ph_xm = G->phi + rowxm;
                    const double *restrict ph_xp = G->phi + rowxp;
                    const double *restrict ph_ym = G->phi + rowym;
                    const double *restrict ph_yp = G->phi + rowyp;
                    for (int z = 0; z < N; z++) {
                        int zm1 = (z == 0) ? N - 1 : z - 1;
                        int zp1 = (z == N - 1) ? 0 : z + 1;
                        double dpx = (ph_xp[z] - ph_xm[z]) * inv_2dx;
                        double dpy = (ph_yp[z] - ph_ym[z]) * inv_2dx;
                        double dpz = (ph_c[zp1] - ph_c[zm1]) * inv_2dx;
                        double vx = pr_vx[z], vy = pr_vy[z], vz = pr_vz[z];
                        double v2 = vx * vx + vy * vy + vz * vz;
                        if (v2 > 1.0 - 1e-8) v2 = 1.0 - 1e-8;
                        double wg2 = 4.0 * pr_p[z] / (1.0 - v2);
                        T0[z] = wg2 * vx * vx + dpx * dpx;
                        T1[z] = wg2 * vy * vy + dpy * dpy;
                        T2[z] = wg2 * vz * vz + dpz * dpz;
                        T3[z] = wg2 * vx * vy + dpx * dpy;
                        T4[z] = wg2 * vx * vz + dpx * dpz;
                        T5[z] = wg2 * vy * vz + dpy * dpz;
                    }
                }

                for (int k = 0; k < 6; k++) {
                    const double *restrict uc  = G->U[k] + row;
                    const double *restrict uxm = G->U[k] + rowxm;
                    const double *restrict uxp = G->U[k] + rowxp;
                    const double *restrict uym = G->U[k] + rowym;
                    const double *restrict uyp = G->U[k] + rowyp;
                    double *restrict upc       = G->Uprev[k] + row;
                    const double *restrict tk  = Tbuf + (size_t)k * N;

                    /* z = 0 */
                    {
                        double u = uc[0];
                        double lapl = (uxp[0] + uxm[0] + uyp[0] + uym[0] + uc[1] + uc[N - 1] - 6.0 * u) * inv_dx2;
                        upc[0] = 2.0 * u - upc[0] + dt2 * (lapl + tk[0]);
                    }
                    /* Interior z = 1..N-2 (branchless, auto-vectorized!) */
                    for (int z = 1; z < N - 1; z++) {
                        double u = uc[z];
                        double lapl = (uxp[z] + uxm[z] + uyp[z] + uym[z] + uc[z + 1] + uc[z - 1] - 6.0 * u) * inv_dx2;
                        upc[z] = 2.0 * u - upc[z] + dt2 * (lapl + tk[z]);
                    }
                    /* z = N-1 */
                    {
                        int z = N - 1;
                        double u = uc[z];
                        double lapl = (uxp[z] + uxm[z] + uyp[z] + uym[z] + uc[0] + uc[z - 1] - 6.0 * u) * inv_dx2;
                        upc[z] = 2.0 * u - upc[z] + dt2 * (lapl + tk[z]);
                    }
                }
            }
        }
        free(Tbuf);
    }
    for (int k = 0; k < 6; k++) {
        double *tmp = G->U[k];
        G->U[k] = G->Uprev[k];
        G->Uprev[k] = tmp;
    }
}

static void step_3d(Grid *G, const Params *P, double dt) {
    size_t n = G->N3;
    apply_friction_3d(G, P, 0.5 * dt);

    compute_rhs_3d(G, P, G->phi, G->pi, G->E, G->Zx, G->Zy, G->Zz,
                   G->dphi, G->dpi, G->dE, G->dZx, G->dZy, G->dZz);
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < n; i++) {
        G->phi1[i] = G->phi[i] + dt * G->dphi[i];
        G->pi1[i]  = G->pi[i]  + dt * G->dpi[i];
        double e1  = G->E[i]   + dt * G->dE[i];
        G->E1[i]   = (e1 < 3.0 * P_FLOOR) ? 3.0 * P_FLOOR : e1;
        G->Zx1[i]  = G->Zx[i]  + dt * G->dZx[i];
        G->Zy1[i]  = G->Zy[i]  + dt * G->dZy[i];
        G->Zz1[i]  = G->Zz[i]  + dt * G->dZz[i];
    }

    compute_rhs_3d(G, P, G->phi1, G->pi1, G->E1, G->Zx1, G->Zy1, G->Zz1,
                   G->dphi, G->dpi, G->dE, G->dZx, G->dZy, G->dZz);
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < n; i++) {
        G->phi[i] = 0.5 * (G->phi[i] + G->phi1[i] + dt * G->dphi[i]);
        G->pi[i]  = 0.5 * (G->pi[i]  + G->pi1[i]  + dt * G->dpi[i]);
        double e  = 0.5 * (G->E[i]   + G->E1[i]   + dt * G->dE[i]);
        G->E[i]   = (e < 3.0 * P_FLOOR) ? 3.0 * P_FLOOR : e;
        G->Zx[i]  = 0.5 * (G->Zx[i]  + G->Zx1[i]  + dt * G->dZx[i]);
        G->Zy[i]  = 0.5 * (G->Zy[i]  + G->Zy1[i]  + dt * G->dZy[i]);
        G->Zz[i]  = 0.5 * (G->Zz[i]  + G->Zz1[i]  + dt * G->dZz[i]);
    }

    apply_friction_3d(G, P, 0.5 * dt);
    step_gw_3d(G, dt);
}

/* ----------------- Diagnostics (real-space + spectral GW & Helmholtz) ----------------- */
typedef struct {
    double f_sym, U_f, K, E_kin_mean, E_grad_mean, E_tot_mean, A_wall_mean;
    double v2_mean, vmax, T_mean_sym, T_max;
    double v_par2, v_perp2;
    double gw_dot_h2_mean; /* <|Lambda(dot U)|^2> */
} Diag;

static void compute_real_diag(Grid *G, const Params *P, Diag *D) {
    const int N = G->N;
    const double inv_2dx = 0.5 / G->dx;
    double f_sym = 0.0, E_kin = 0.0, E_grad = 0.0, E_tot = 0.0, A_wall = 0.0;
    double w_sum = 0.0, v2_sum = 0.0, vmax = 0.0, T_sym = 0.0, T_max = 0.0;
    size_t n_sym = 0;
    double half = 0.5 * P->phi_b;

    #pragma omp parallel for collapse(2) reduction(+:f_sym,E_kin,E_grad,E_tot,A_wall,w_sum,v2_sum,T_sym,n_sym) reduction(max:vmax,T_max) schedule(static)
    for (int x = 0; x < N; x++) {
        for (int y = 0; y < N; y++) {
            int xm1 = (x == 0) ? N - 1 : x - 1;
            int xp1 = (x == N - 1) ? 0 : x + 1;
            int ym1 = (y == 0) ? N - 1 : y - 1;
            int yp1 = (y == N - 1) ? 0 : y + 1;
            for (int z = 0; z < N; z++) {
                int zm1 = (z == 0) ? N - 1 : z - 1;
                int zp1 = (z == N - 1) ? 0 : z + 1;
                size_t c = idx3(N, x, y, z);
                double p, vx, vy, vz;
                recover_prim3(G->E[c], G->Zx[c], G->Zy[c], G->Zz[c], &p, &vx, &vy, &vz);
                double v2 = vx * vx + vy * vy + vz * vz;
                if (v2 > 1.0 - 1e-8) v2 = 1.0 - 1e-8;
                double vm = sqrt(v2);
                double g2 = 1.0 / (1.0 - v2);
                double w = 4.0 * p;
                double ph = G->phi[c];
                double dpx = (G->phi[idx3(N, xp1, y, z)] - G->phi[idx3(N, xm1, y, z)]) * inv_2dx;
                double dpy = (G->phi[idx3(N, x, yp1, z)] - G->phi[idx3(N, x, ym1, z)]) * inv_2dx;
                double dpz = (G->phi[idx3(N, x, y, zp1)] - G->phi[idx3(N, x, y, zm1)]) * inv_2dx;
                double gphi2 = dpx * dpx + dpy * dpy + dpz * dpz;
                double e_sc = 0.5 * G->pi[c] * G->pi[c] + 0.5 * gphi2 + eval_V0(P, ph);
                double T = pow(p / eval_a(P, ph), 0.25);

                E_tot += G->E[c] + e_sc;
                E_kin += w * g2 * v2;
                E_grad += 0.5 * gphi2;
                A_wall += sqrt(gphi2) / P->phi_b;
                w_sum += w;
                v2_sum += v2;
                if (vm > vmax) vmax = vm;
                if (T > T_max) T_max = T;
                if (ph < half) { f_sym += 1.0; T_sym += T; n_sym++; }
            }
        }
    }
    double inv_n = 1.0 / (double)G->N3;
    D->f_sym = f_sym * inv_n;
    D->E_kin_mean = E_kin * inv_n;
    D->E_grad_mean = E_grad * inv_n;
    D->E_tot_mean = E_tot * inv_n;
    D->A_wall_mean = A_wall * inv_n;
    D->U_f = (w_sum > 0.0) ? sqrt(E_kin / w_sum) : 0.0;
    D->K = (E_tot > 0.0) ? (E_kin / E_tot) : 0.0;
    D->v2_mean = v2_sum * inv_n;
    D->vmax = vmax;
    D->T_mean_sym = (n_sym > 0) ? (T_sym / n_sym) : 0.0;
    D->T_max = T_max;
}

static void compute_spectral_diag(Grid *G, double dt, Diag *D,
                                  int write_spec, const char *spec_path,
                                  double eN, double t_now, double R_star) {
    const int N = G->N;
    const size_t n = G->N3;
    const double inv_n2 = 1.0 / ((double)n * (double)n);
    const double dx = G->dx;
    const int n_bins = N / 2;

    double *spec_gw = calloc(n_bins, sizeof(double));
    double *spec_vp = calloc(n_bins, sizeof(double));
    double *spec_vt = calloc(n_bins, sizeof(double));
    int *bin_cnt = calloc(n_bins, sizeof(int));

    /* Precompute lattice wavevector k_i = (2/dx)*sin(pi*m/N) with signed m */
    double *k1d = malloc(N * sizeof(double));
    for (int m = 0; m < N; m++) {
        int ms = (m <= N / 2) ? m : (m - N);
        k1d[m] = (2.0 / dx) * sin(M_PI * ms / N);
    }
    double dk = 2.0 * M_PI / G->L;

    /* 1. Helmholtz decomposition of velocity field (vx, vy, vz) */
    double *vre[3], *vim[3];
    for (int c = 0; c < 3; c++) {
        vre[c] = malloc(n * sizeof(double));
        vim[c] = malloc(n * sizeof(double));
    }
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < n; i++) {
        recover_prim3(G->E[i], G->Zx[i], G->Zy[i], G->Zz[i], &G->p[i], &G->vx[i], &G->vy[i], &G->vz[i]);
    }
    fft3d_real_fwd(N, G->vx, vre[0], vim[0]);
    fft3d_real_fwd(N, G->vy, vre[1], vim[1]);
    fft3d_real_fwd(N, G->vz, vre[2], vim[2]);

    double vpar2_sum = 0.0, vperp2_sum = 0.0;
    #pragma omp parallel for collapse(2) reduction(+:vpar2_sum,vperp2_sum) schedule(static)
    for (int x = 0; x < N; x++) {
        for (int y = 0; y < N; y++) {
            double kx = k1d[x], ky = k1d[y];
            for (int z = 0; z < N; z++) {
                double kz = k1d[z];
                double k2 = kx * kx + ky * ky + kz * kz;
                if (k2 < 1e-30) continue;
                size_t c = idx3(N, x, y, z);
                double vx_r = vre[0][c], vx_i = vim[0][c];
                double vy_r = vre[1][c], vy_i = vim[1][c];
                double vz_r = vre[2][c], vz_i = vim[2][c];
                double vtot2 = vx_r*vx_r + vx_i*vx_i + vy_r*vy_r + vy_i*vy_i + vz_r*vz_r + vz_i*vz_i;
                double dot_r = kx * vx_r + ky * vy_r + kz * vz_r;
                double dot_i = kx * vx_i + ky * vy_i + kz * vz_i;
                double vpar2 = (dot_r * dot_r + dot_i * dot_i) / k2;
                double vperp2 = vtot2 - vpar2;
                if (vperp2 < 0.0) vperp2 = 0.0;
                vpar2_sum += vpar2;
                vperp2_sum += vperp2;
                if (write_spec) {
                    double km = sqrt(k2);
                    int b = (int)floor(km / dk + 0.5) - 1;
                    if (b >= 0 && b < n_bins) {
                        #pragma omp atomic
                        spec_vp[b] += vpar2 * inv_n2;
                        #pragma omp atomic
                        spec_vt[b] += vperp2 * inv_n2;
                        #pragma omp atomic
                        bin_cnt[b] += 1;
                    }
                }
            }
        }
    }
    D->v_par2 = vpar2_sum * inv_n2;
    D->v_perp2 = vperp2_sum * inv_n2;
    for (int c = 0; c < 3; c++) { free(vre[c]); free(vim[c]); }

    /* 2. GW TT projection of dot U_ij = (U_cur - U_prev) / dt (since U_prev is 1 step behind!) */
    D->gw_dot_h2_mean = 0.0;
    if (G->use_gw) {
        double *ure[6], *uim[6];
        double *tmp = malloc(n * sizeof(double));
        double inv_dt = 1.0 / dt;
        for (int k = 0; k < 6; k++) {
            ure[k] = malloc(n * sizeof(double));
            uim[k] = malloc(n * sizeof(double));
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < n; i++) tmp[i] = (G->U[k][i] - G->Uprev[k][i]) * inv_dt;
            fft3d_real_fwd(N, tmp, ure[k], uim[k]);
        }
        free(tmp);

        double gw_sum = 0.0;
        #pragma omp parallel for collapse(2) reduction(+:gw_sum) schedule(static)
        for (int x = 0; x < N; x++) {
            for (int y = 0; y < N; y++) {
                double kx = k1d[x], ky = k1d[y];
                for (int z = 0; z < N; z++) {
                    double kz = k1d[z];
                    double k2 = kx * kx + ky * ky + kz * kz;
                    if (k2 < 1e-30) continue;
                    double ik = 1.0 / sqrt(k2);
                    double kh[3] = { kx * ik, ky * ik, kz * ik };
                    double Pij[3][3];
                    for (int a = 0; a < 3; a++)
                        for (int b = 0; b < 3; b++)
                            Pij[a][b] = ((a == b) ? 1.0 : 0.0) - kh[a] * kh[b];
                    size_t c = idx3(N, x, y, z);
                    double Mr[3][3] = {
                        { ure[0][c], ure[3][c], ure[4][c] },
                        { ure[3][c], ure[1][c], ure[5][c] },
                        { ure[4][c], ure[5][c], ure[2][c] }
                    };
                    double Mi[3][3] = {
                        { uim[0][c], uim[3][c], uim[4][c] },
                        { uim[3][c], uim[1][c], uim[5][c] },
                        { uim[4][c], uim[5][c], uim[2][c] }
                    };
                    /* Compute B = P M P, then M^TT = B - 0.5*P*tr(B) */
                    double PMr[3][3], PMi[3][3], Br[3][3], Bi[3][3];
                    for (int a = 0; a < 3; a++)
                        for (int b = 0; b < 3; b++) {
                            double sr = 0.0, si = 0.0;
                            for (int m = 0; m < 3; m++) { sr += Pij[a][m] * Mr[m][b]; si += Pij[a][m] * Mi[m][b]; }
                            PMr[a][b] = sr; PMi[a][b] = si;
                        }
                    double trBr = 0.0, trBi = 0.0;
                    for (int a = 0; a < 3; a++) {
                        for (int b = 0; b < 3; b++) {
                            double sr = 0.0, si = 0.0;
                            for (int m = 0; m < 3; m++) { sr += PMr[a][m] * Pij[m][b]; si += PMi[a][m] * Pij[m][b]; }
                            Br[a][b] = sr; Bi[a][b] = si;
                        }
                        trBr += Br[a][a]; trBi += Bi[a][a];
                    }
                    double norm2 = 0.0;
                    for (int a = 0; a < 3; a++)
                        for (int b = 0; b < 3; b++) {
                            double hr = Br[a][b] - 0.5 * Pij[a][b] * trBr;
                            double hi = Bi[a][b] - 0.5 * Pij[a][b] * trBi;
                            norm2 += hr * hr + hi * hi;
                        }
                    gw_sum += norm2;
                    if (write_spec) {
                        double km = sqrt(k2);
                        int b = (int)floor(km / dk + 0.5) - 1;
                        if (b >= 0 && b < n_bins) {
                            #pragma omp atomic
                            spec_gw[b] += norm2 * inv_n2;
                        }
                    }
                }
            }
        }
        D->gw_dot_h2_mean = gw_sum * inv_n2;
        for (int k = 0; k < 6; k++) { free(ure[k]); free(uim[k]); }
    }

    if (write_spec && spec_path && spec_path[0]) {
        FILE *fp = fopen(spec_path, "w");
        if (fp) {
            double pref = (t_now > 0.0 && R_star > 0.0) ? (3.0 / (eN * eN * t_now * R_star)) : 0.0;
            fprintf(fp, "k,k_Rstar,n_modes,Q_gw_bin,P_vpar_bin,P_vperp_bin\n");
            for (int b = 0; b < n_bins; b++) {
                if (bin_cnt[b] == 0) continue;
                double k_val = (b + 1) * dk;
                fprintf(fp, "%.6e,%.6e,%d,%.6e,%.6e,%.6e\n",
                        k_val, k_val * R_star, bin_cnt[b],
                        pref * spec_gw[b], spec_vp[b], spec_vt[b]);
            }
            fclose(fp);
        }
    }
    free(spec_gw); free(spec_vp); free(spec_vt); free(bin_cnt); free(k1d);
}

/* ----------------- Initial conditions ----------------- */
static void init_bubbles(Grid *G, const Params *P, int N_bub, uint64_t seed,
                         double Rc_override, double min_sep_factor, const char *pos_path) {
    double dV_Tn = P->dV0 * (1.0 - pow(P->Tn, 4));
    double Rc = (Rc_override > 0.0) ? Rc_override : (2.0 * thin_wall_sigma(P) / dV_Tn);
    if (Rc < 2.5 * P->lw) Rc = 2.5 * P->lw;
    if (Rc < 4.0 * G->dx) Rc = 4.0 * G->dx;
    double R_star = G->L / pow((double)N_bub, 1.0 / 3.0);
    double min_sep = min_sep_factor * R_star;
    if (min_sep < 2.5 * Rc) min_sep = 2.5 * Rc;

    double *bx = malloc(N_bub * sizeof(double));
    double *by = malloc(N_bub * sizeof(double));
    double *bz = malloc(N_bub * sizeof(double));
    rng_state = seed;

    if (N_bub == 1) {
        bx[0] = 0.5 * G->L; by[0] = 0.5 * G->L; bz[0] = 0.5 * G->L;
    } else {
        int placed = 0;
        for (int attempt = 0; attempt < 200000 && placed < N_bub; attempt++) {
            double cx = rng_uniform() * G->L;
            double cy = rng_uniform() * G->L;
            double cz = rng_uniform() * G->L;
            int ok = 1;
            for (int j = 0; j < placed; j++) {
                double dxp = fabs(cx - bx[j]); if (dxp > 0.5 * G->L) dxp = G->L - dxp;
                double dyp = fabs(cy - by[j]); if (dyp > 0.5 * G->L) dyp = G->L - dyp;
                double dzp = fabs(cz - bz[j]); if (dzp > 0.5 * G->L) dzp = G->L - dzp;
                if (sqrt(dxp * dxp + dyp * dyp + dzp * dzp) < min_sep) { ok = 0; break; }
            }
            if (ok) { bx[placed] = cx; by[placed] = cy; bz[placed] = cz; placed++; }
            if (attempt == 100000 && placed < N_bub) min_sep *= 0.8;
        }
        if (placed < N_bub) {
            fprintf(stderr, "Failed to place %d bubbles (placed %d)\n", N_bub, placed);
            exit(3);
        }
    }

    if (pos_path && pos_path[0]) {
        FILE *fp = fopen(pos_path, "w");
        if (fp) {
            fprintf(fp, "# x y z Rc=%.6f\n", Rc);
            for (int j = 0; j < N_bub; j++) fprintf(fp, "%.6f %.6f %.6f\n", bx[j], by[j], bz[j]);
            fclose(fp);
        }
    }

    double T4n = pow(P->Tn, 4);
    double inv_2Rc2 = 0.5 / (Rc * Rc);
    const int N = G->N;
    #pragma omp parallel for collapse(2) schedule(static)
    for (int x = 0; x < N; x++) {
        for (int y = 0; y < N; y++) {
            double px = (x + 0.5) * G->dx;
            double py = (y + 0.5) * G->dx;
            for (int z = 0; z < N; z++) {
                double pz = (z + 0.5) * G->dx;
                double ph = 0.0;
                for (int j = 0; j < N_bub; j++) {
                    double dxp = fabs(px - bx[j]); if (dxp > 0.5 * G->L) dxp = G->L - dxp;
                    double dyp = fabs(py - by[j]); if (dyp > 0.5 * G->L) dyp = G->L - dyp;
                    double dzp = fabs(pz - bz[j]); if (dzp > 0.5 * G->L) dzp = G->L - dzp;
                    double r2 = dxp * dxp + dyp * dyp + dzp * dzp;
                    if (r2 < 25.0 * Rc * Rc) ph += P->phi_b * exp(-r2 * inv_2Rc2);
                }
                if (ph > P->phi_b) ph = P->phi_b;
                size_t c = idx3(N, x, y, z);
                G->phi[c] = ph;
                G->pi[c] = 0.0;
                double p = eval_a(P, ph) * T4n;
                G->E[c] = 3.0 * p;
                G->Zx[c] = 0.0; G->Zy[c] = 0.0; G->Zz[c] = 0.0;
            }
        }
    }
    free(bx); free(by); free(bz);
}

/* ----------------- CLI main ----------------- */
static const char *get_arg(int argc, char **argv, const char *name, const char *def) {
    for (int i = 1; i < argc - 1; i++) {
        if (strcmp(argv[i], name) == 0) return argv[i + 1];
    }
    return def;
}

int main(int argc, char **argv) {
    int N         = atoi(get_arg(argc, argv, "--N", "64"));
    double dx     = atof(get_arg(argc, argv, "--dx", "1.0"));
    double dt     = atof(get_arg(argc, argv, "--dt", "0.2"));
    double t_fin  = atof(get_arg(argc, argv, "--t_fin", "120.0"));
    double da     = atof(get_arg(argc, argv, "--da", "0.0059"));
    double alpha  = atof(get_arg(argc, argv, "--alpha", "0.16"));
    double eta    = atof(get_arg(argc, argv, "--eta", "0.94"));
    double M2     = atof(get_arg(argc, argv, "--M2", "0.0427"));
    double lw     = atof(get_arg(argc, argv, "--lw", "5.23"));
    int use_expl  = atoi(get_arg(argc, argv, "--explicit", "0"));
    double mu_e   = atof(get_arg(argc, argv, "--mu", "0.168"));
    double lam_e  = atof(get_arg(argc, argv, "--lam", "0.0732"));
    int N_bub     = atoi(get_arg(argc, argv, "--N_bub", "8"));
    uint64_t seed = (uint64_t)strtoull(get_arg(argc, argv, "--seed", "42"), NULL, 10);
    double Rc_ov  = atof(get_arg(argc, argv, "--Rc", "0.0"));
    double minsep = atof(get_arg(argc, argv, "--min_sep", "0.30"));
    int use_gw    = atoi(get_arg(argc, argv, "--use_gw", "1"));
    int gw_scalar = atoi(get_arg(argc, argv, "--gw_scalar", "0"));
    int ts_every  = atoi(get_arg(argc, argv, "--ts_every", "20"));
    int gw_every  = atoi(get_arg(argc, argv, "--gw_every", "100"));
    const char *prefix = get_arg(argc, argv, "--out", "run3d");
    int dump_rad  = atoi(get_arg(argc, argv, "--dump_radial", "0"));

    if (!check_smooth235(N)) {
        fprintf(stderr, "Error: N=%d must factor into 2^a 3^b 5^c for built-in FFT\n", N);
        return 1;
    }

    Params P;
    if (use_expl) init_params_explicit(&P, M2, mu_e, lam_e, alpha, eta);
    else init_params_fixed(&P, da, M2, lw, alpha, eta);

    Grid G;
    size_t bytes = alloc_grid(&G, N, dx, use_gw, gw_scalar);
    double R_star = G.L / pow((double)N_bub, 1.0 / 3.0);
    double eN = 3.0 * P.a0 * pow(P.Tn, 4) + P.dV0;

    char pos_path[256], ts_path[256], spec_path[256], sum_path[256], rad_path[256];
    snprintf(pos_path, sizeof(pos_path), "%s_bubpos.txt", prefix);
    snprintf(ts_path, sizeof(ts_path), "%s_ts.csv", prefix);
    snprintf(spec_path, sizeof(spec_path), "%s_spec.csv", prefix);
    snprintf(sum_path, sizeof(sum_path), "%s_summary.json", prefix);
    snprintf(rad_path, sizeof(rad_path), "%s_radial.csv", prefix);

    init_bubbles(&G, &P, N_bub, seed, Rc_ov, minsep, pos_path);

    printf("scalar_fluid_3d: N=%d (L=%.1f, R*=%.2f) dx=%.2f dt=%.3f t_fin=%.1f threads=%d mem=%.2f GB use_gw=%d gw_source=%s\n",
           N, G.L, R_star, dx, dt, t_fin, omp_get_max_threads(), bytes / (1024.0 * 1024.0 * 1024.0), use_gw,
           gw_scalar ? "fluid+scalar" : "fluid");
    printf("  da/a=%.5f alpha=%.4f Tn=%.4f phi_b=%.4f mu=%.5f lam=%.5f lw=%.3f eta=%.4f\n",
           P.da_over_a, P.alpha, P.Tn, P.phi_b, P.mu, P.lam, P.lw, P.eta);

    Diag D0;
    compute_real_diag(&G, &P, &D0);
    double Etot0 = D0.E_tot_mean;

    FILE *fts = fopen(ts_path, "w");
    fprintf(fts, "t,f_sym,vw_eff,U_f,K,v2_mean,v_par2,v_perp2,vmax,T_mean_sym,T_max,E_grad,A_wall,dE_rel,Q_gw\n");

    int steps = (int)ceil(t_fin / dt);
    double U_f_max = 0.0, K_max = 0.0, vperp2_max = 0.0, v2_max = 0.0;
    double dE_max = 0.0, Q_gw_last = 0.0;
    double t_perc_90 = -1.0, t_perc_50 = -1.0, t_perc_10 = -1.0, t_perc_02 = -1.0;
    double prev_fsym = D0.f_sym, prev_t = 0.0;

    /* For late-time window average over final Delta t = 2*R* (or last 30% of steps) */
    double t_avg_start = (t_fin > 2.5 * R_star) ? (t_fin - 2.0 * R_star) : (0.7 * t_fin);
    int n_late = 0;
    double Q_gw_late_sum = 0.0, vperp2_late_sum = 0.0, v2_late_sum = 0.0, K_late_sum = 0.0;

    double w_start = omp_get_wtime();
    double step_time = 0.0;
    for (int s = 1; s <= steps; s++) {
        double ts0 = omp_get_wtime();
        step_3d(&G, &P, dt);
        step_time += omp_get_wtime() - ts0;
        double t = s * dt;

        int do_gw = (gw_every > 0) && (s % gw_every == 0 || s == steps);
        int do_ts = (ts_every > 0) && (s % ts_every == 0 || do_gw || s == steps);
        if (do_ts) {
            Diag D;
            compute_real_diag(&G, &P, &D);
            double dE_rel = (D.E_tot_mean - Etot0) / fabs(Etot0);
            if (fabs(dE_rel) > dE_max) dE_max = fabs(dE_rel);
            if (D.U_f > U_f_max) U_f_max = D.U_f;
            if (D.K > K_max) K_max = D.K;
            if (D.v2_mean > v2_max) v2_max = D.v2_mean;
            if (t_perc_90 < 0 && D.f_sym <= 0.90) t_perc_90 = t;
            if (t_perc_50 < 0 && D.f_sym <= 0.50) t_perc_50 = t;
            if (t_perc_10 < 0 && D.f_sym <= 0.10) t_perc_10 = t;
            if (t_perc_02 < 0 && D.f_sym <= 0.02) t_perc_02 = t;

            double vp2 = -1.0, vt2 = -1.0, Q_gw = -1.0;
            if (do_gw) {
                compute_spectral_diag(&G, dt, &D, (s == steps), spec_path, eN, t, R_star);
                vp2 = D.v_par2;
                vt2 = D.v_perp2;
                if (vt2 > vperp2_max) vperp2_max = vt2;
                Q_gw = (3.0 / (eN * eN * t * R_star)) * D.gw_dot_h2_mean;
                Q_gw_last = Q_gw;
                if (t >= t_avg_start) {
                    Q_gw_late_sum += Q_gw;
                    vperp2_late_sum += vt2;
                    v2_late_sum += D.v2_mean;
                    K_late_sum += D.K;
                    n_late++;
                }
                printf("  t=%7.1f f_sym=%.4f U_f=%.4f K=%.5f v_par2=%.2e v_perp2=%.2e Q_gw=%.3e dE=%.2e\n",
                       t, D.f_sym, D.U_f, D.K, vp2, vt2, Q_gw, dE_rel);
                fflush(stdout);
            }
            double vw_eff = (t > prev_t && D.A_wall_mean > 1e-6) ? (-(D.f_sym - prev_fsym) / ((t - prev_t) * D.A_wall_mean)) : 0.0;
            prev_fsym = D.f_sym; prev_t = t;
            fprintf(fts, "%.3f,%.6f,%.5f,%.6f,%.6e,%.6e,%.6e,%.6e,%.5f,%.5f,%.5f,%.6e,%.6e,%.4e,%.6e\n",
                    t, D.f_sym, vw_eff, D.U_f, D.K, D.v2_mean, vp2, vt2, D.vmax,
                    D.T_mean_sym, D.T_max, D.E_grad_mean, D.A_wall_mean, dE_rel, Q_gw);
        }
    }
    fclose(fts);
    double w_tot = omp_get_wtime() - w_start;
    double ns_per_site_step = 1e9 * step_time / ((double)G.N3 * (double)steps);

    if (dump_rad && N_bub == 1) {
        FILE *fr = fopen(rad_path, "w");
        if (fr) {
            fprintf(fr, "r,phi,v,T,p\n");
            int hc = N / 2;
            for (int x = hc; x < N; x++) {
                size_t c = idx3(N, x, hc, hc);
                double p, vx, vy, vz;
                recover_prim3(G.E[c], G.Zx[c], G.Zy[c], G.Zz[c], &p, &vx, &vy, &vz);
                double T = pow(p / eval_a(&P, G.phi[c]), 0.25);
                fprintf(fr, "%.4f,%.6e,%.6e,%.6e,%.6e\n", (x - hc) * G.dx, G.phi[c], vx, T, p);
            }
            fclose(fr);
        }
    }

    double Q_gw_late = (n_late > 0) ? (Q_gw_late_sum / n_late) : Q_gw_last;
    double vp_late = (n_late > 0) ? (vperp2_late_sum / n_late) : vperp2_max;
    double v2_late = (n_late > 0) ? (v2_late_sum / n_late) : v2_max;
    double K_late = (n_late > 0) ? (K_late_sum / n_late) : K_max;

    FILE *fs = fopen(sum_path, "w");
    fprintf(fs, "{\n"
                "  \"N\": %d, \"dx\": %.4f, \"dt\": %.4f, \"L\": %.2f, \"R_star\": %.4f,\n"
                "  \"t_fin\": %.2f, \"steps\": %d, \"threads\": %d, \"use_gw\": %d, \"gw_source\": \"%s\",\n"
                "  \"mem_bytes\": %zu, \"mem_bytes_per_site\": %.2f,\n"
                "  \"da_over_a\": %.6f, \"alpha\": %.5f, \"Tn\": %.5f, \"eta\": %.5f,\n"
                "  \"phi_b\": %.5f, \"mu\": %.6f, \"lam\": %.6f, \"lw\": %.4f,\n"
                "  \"N_bub\": %d, \"seed\": %llu, \"min_sep\": %.3f, \"f_sym_0\": %.6f,\n"
                "  \"U_f_max\": %.6f, \"K_max\": %.6e, \"K_late\": %.6e,\n"
                "  \"v2_max\": %.6e, \"v2_late\": %.6e, \"v_perp2_max\": %.6e, \"v_perp2_late\": %.6e,\n"
                "  \"Q_gw_late\": %.6e, \"Q_gw_last\": %.6e, \"n_late_samples\": %d,\n"
                "  \"t_perc_90\": %.2f, \"t_perc_50\": %.2f, \"t_perc_10\": %.2f, \"t_perc_02\": %.2f,\n"
                "  \"dE_rel_max\": %.4e, \"wall_sec_total\": %.3f, \"step_sec\": %.3f, \"ns_per_site_step\": %.2f\n"
                "}\n",
            N, dx, dt, G.L, R_star, t_fin, steps, omp_get_max_threads(), use_gw,
            gw_scalar ? "fluid+scalar" : "fluid",
            bytes, (double)bytes / (double)G.N3,
            P.da_over_a, P.alpha, P.Tn, P.eta, P.phi_b, P.mu, P.lam, P.lw,
            N_bub, (unsigned long long)seed, minsep, D0.f_sym,
            U_f_max, K_max, K_late, v2_max, v2_late, vperp2_max, vp_late,
            Q_gw_late, Q_gw_last, n_late,
            t_perc_90, t_perc_50, t_perc_10, t_perc_02,
            dE_max, w_tot, step_time, ns_per_site_step);
    fclose(fs);

    printf("DONE: wall=%.2fs step=%.2fs ns/site-step=%.1f mem=%.2fB/site U_f_max=%.4f K_max=%.5f Q_gw_late=%.3e dE_max=%.2e\n",
           w_tot, step_time, ns_per_site_step, (double)bytes / (double)G.N3,
           U_f_max, K_max, Q_gw_late, dE_max);
    free_grid(&G);
    return 0;
}
