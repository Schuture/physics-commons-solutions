/*
 * dynamo.c - Compact 3D rotating-shell Boussinesq MHD dynamo solver
 *
 * Spectral poloidal-toroidal decomposition in spherical harmonics +
 * Chebyshev Gauss-Lobatto radial collocation + BDF3/EXT3 IMEX timestepping.
 * Accelerated with OpenBLAS (cblas_dgemm) for Legendre transforms and
 * LAPACK (dgetrf/dgetrs) for implicit radial linear solves.
 *
 * Non-dimensionalization (Christensen et al., PEPI 128, 25-34, 2001):
 *   Length: D = r_o - r_i,  r_i = eta/(1-eta),  r_o = 1/(1-eta)
 *   Time:   tau_nu = D^2 / nu
 *   Vel:    nu / D
 *   B:      sqrt(rho * mu0 * eta_m * Omega)
 *   Temp:   Delta T (or reference flux scale)
 *   E = nu/(Omega D^2), Ra = alpha g0 DeltaT D/(nu Omega), Pr = nu/kappa, Pm = nu/eta_m
 *
 * Supports:
 *   - No-slip or stress-free velocity BCs
 *   - Fixed-T or fixed-flux temperature BCs
 *   - Electrically insulating inner core and outer mantle
 *   - Arbitrary smooth radial background codensity gradient dC0/dr (multi-layer cores, PC-006729)
 *   - Optional finite-duration ICB buoyancy pulses & dual T/C fields (PC-003876)
 *   - Save/load binary spectral restart checkpoints
 *   - Built-in --selftest verifying quadrature, Legendre/VSH identities, curl, Laplacian,
 *     and exact spherical-Bessel free-decay magnetic eigenvalues.
 *
 * Compile:
 *   gcc -O3 -march=native -Wall -Wextra -o dynamo dynamo.c -lopenblas -lm
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <time.h>
#include <cblas.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* LAPACK Fortran symbols */
extern void dgetrf_(const int *m, const int *n, double *a, const int *lda, int *ipiv, int *info);
extern void dgetrs_(const char *trans, const int *n, const int *nrhs, const double *a,
                    const int *lda, const int *ipiv, double *b, const int *ldb, int *info);

/* ---------- FFT (Radix-2 Cooley-Tukey, plus fallback DFT for non-pow2) ---------- */
typedef struct {
    int n;
    int is_pow2;
    int *bitrev;
    double *wr, *wi; /* twiddle tables for forward */
} FFTPlan;

static int is_power_of_2(int n) { return n > 0 && (n & (n - 1)) == 0; }

static FFTPlan *fft_init(int n) {
    FFTPlan *p = calloc(1, sizeof(FFTPlan));
    p->n = n;
    p->is_pow2 = is_power_of_2(n);
    if (p->is_pow2) {
        int bits = 0;
        while ((1 << bits) < n) bits++;
        p->bitrev = malloc(n * sizeof(int));
        for (int i = 0; i < n; i++) {
            int x = i, r = 0;
            for (int b = 0; b < bits; b++) { r = (r << 1) | (x & 1); x >>= 1; }
            p->bitrev[i] = r;
        }
        p->wr = malloc((n / 2) * sizeof(double));
        p->wi = malloc((n / 2) * sizeof(double));
        for (int k = 0; k < n / 2; k++) {
            double ang = -2.0 * M_PI * k / n;
            p->wr[k] = cos(ang);
            p->wi[k] = sin(ang);
        }
    }
    return p;
}

static void fft_free(FFTPlan *p) {
    if (!p) return;
    free(p->bitrev); free(p->wr); free(p->wi); free(p);
}

/* In-place complex FFT; dir=+1 forward (exp(-i*2pi*k*n/N)), dir=-1 inverse (unnormalized) */
static void fft_exec(const FFTPlan *p, double *restrict re, double *restrict im, int dir) {
    int n = p->n;
    if (p->is_pow2) {
        const int *restrict br = p->bitrev;
        for (int i = 0; i < n; i++) {
            int j = br[i];
            if (j > i) {
                double tr = re[i]; re[i] = re[j]; re[j] = tr;
                double ti = im[i]; im[i] = im[j]; im[j] = ti;
            }
        }
        /* Stage len=2 unrolled */
        for (int i = 0; i < n; i += 2) {
            double ur = re[i], ui = im[i], vr = re[i + 1], vi = im[i + 1];
            re[i] = ur + vr; im[i] = ui + vi;
            re[i + 1] = ur - vr; im[i + 1] = ui - vi;
        }
        /* Stage len=4 unrolled */
        double sgn = (dir > 0) ? -1.0 : 1.0;
        if (n >= 4) {
            for (int i = 0; i < n; i += 4) {
                double a0r = re[i],   a0i = im[i],   a2r = re[i+2], a2i = im[i+2];
                double a1r = re[i+1], a1i = im[i+1], a3r = re[i+3], a3i = im[i+3];
                /* k=0 butterfly: (0, 2) with w=1 */
                re[i]   = a0r + a2r; im[i]   = a0i + a2i;
                re[i+2] = a0r - a2r; im[i+2] = a0i - a2i;
                /* k=1 butterfly: (1, 3) with w = sgn*i */
                double vr = -sgn * a3i, vi = sgn * a3r;
                re[i+1] = a1r + vr; im[i+1] = a1i + vi;
                re[i+3] = a1r - vr; im[i+3] = a1i - vi;
            }
        }
        const double *restrict twr = p->wr;
        const double *restrict twi = p->wi;
        for (int len = 8; len <= n; len <<= 1) {
            int half = len >> 1;
            int step = n / len;
            for (int i = 0; i < n; i += len) {
                double *r1 = re + i, *i1 = im + i;
                double *r2 = r1 + half, *i2 = i1 + half;
                for (int k = 0; k < half; k++) {
                    double wr = twr[k * step];
                    double wi = sgn * (-twi[k * step]);
                    double ur = r1[k], ui = i1[k];
                    double vr = r2[k] * wr - i2[k] * wi;
                    double vi = r2[k] * wi + i2[k] * wr;
                    r1[k] = ur + vr; i1[k] = ui + vi;
                    r2[k] = ur - vr; i2[k] = ui - vi;
                }
            }
        }
    } else {
        double *tr = malloc(n * sizeof(double));
        double *ti = malloc(n * sizeof(double));
        double sgn = (dir > 0) ? -1.0 : 1.0;
        for (int k = 0; k < n; k++) {
            double sr = 0, si = 0;
            for (int j = 0; j < n; j++) {
                double ang = sgn * 2.0 * M_PI * k * j / n;
                double c = cos(ang), s = sin(ang);
                sr += re[j] * c - im[j] * s;
                si += re[j] * s + im[j] * c;
            }
            tr[k] = sr; ti[k] = si;
        }
        memcpy(re, tr, n * sizeof(double));
        memcpy(im, ti, n * sizeof(double));
        free(tr); free(ti);
    }
}

/* ---------- Config ---------- */
typedef struct {
    int selftest;
    int Lmax, Mmax, Nr, Ntheta, Nphi;
    double eta, E, Ra, Pr, Pm;
    int enable_comp;
    double RaC, PrC;
    int vel_bc;   /* 0=noslip, 1=stressfree */
    int temp_bc;  /* 0=fixT, 1=fixflux */
    int init_mode; /* 0=bench0, 1=bench1, 2=dipole_noise, 3=restart, 4=rand_strat */
    double dt, tmax;
    int diag_every, save_every;
    char init_file[256];
    char save_file[256];
    char out_csv[256];
    char layer_file[256];
    char shell_diag_csv[256];
    /* Pulse parameters (PC-003876) */
    double pulse_t0, pulse_dur, pulse_amp;
    double pulse_ampC, pulse_durC;
    int pulse_shape; /* 0=tophat, 1=gauss, 2=exp, 3=step */
    int pulse_mode;  /* 0=bc_T_or_flux, 1=inner_vol_heat, 2=bc_T_and_comp */
    double pulse_rwidth;
    double amp_B0;
    double amp_T0;
    int seed;
    int m_sym; /* optional azimuthal symmetry restriction (1=all, 4=bench) */
    int use_C0_from_file;
    int check_conv_only;
    double r_surf_earth_ratio; /* r_cmb / r_surf, default 0.5462 */
    double r_surf_merc_ratio;  /* r_cmb / r_surf, default 0.75 */
    int fixed_flux_zero_outer; /* 1: T(ro)=0, dT/dr(ri)=-q_i; 0: T(ri)=1, T(ro)=0 */
    double q_i_base;
    int mag_init_l1; /* 1: add dipole seed */
    double perturb_T, perturb_B;
    int comp_bc; /* 0=fixC, 1=fixflux */
    double q_iC_base;
    int n_shells_diag;
    double shell_bounds[10]; /* interior radii dividing shells for per-shell diagnostics */
    double mask_conv_shells[10]; /* optional multiplier per shell on dC0/dr or buoyancy */
    int has_shell_mask;
    double B_damp_time; /* optional zeroing of B (for hydro spinup) */
    int force_reinit_B_at_t;
    double reinit_B_t;
    int pure_codensity; /* if 1, T eq solves perturbation Theta with background dC0/dr */
    double T_source_amp; /* optional uniform volumetric heat source */
    int hyper_l0;
    double hyper_coeff; /* 0 by default (DNS!) */
    int log_profile_at_end;
    char profile_file[256];
} Config;

/* ---------- Spectral Index Helpers ---------- */
/* Mode ordering: for m=0..Mmax, l=m..Lmax */
typedef struct {
    int Lmax, Mmax, Nr, Ntheta, Nphi, nlm;
    int *m_start; /* offset in [0, nlm) for each m */
    int *m_len;   /* Lmax - m + 1 for each m */
    int *l_of, *m_of;
    /* Radial Chebyshev grid: r[0]=r_o .. r[Nr-1]=r_i */
    double r_i, r_o, r_m;
    double *r, *inv_r, *inv_r2, *wr; /* wr: Clenshaw-Curtis weights for int_{ri}^{ro} f(r) dr */
    double *wr_vol; /* wr[k] * r[k]^2 */
    double vol_shell;
    double *Dr;  /* Nr x Nr row-major: (Dr * f)[i] = sum_j Dr[i*Nr+j] * f[j] */
    double *Dr2; /* Nr x Nr row-major */
    /* Gauss-Legendre grid */
    double *z, *sint, *inv_sint, *wt;
    /* Associated Legendre tables per m: Plm[m] is (Ntheta x m_len[m]) row-major, dPlm[m] same */
    double **Plm;
    double **dPlm;
    /* Also precomputed transposed PlmT[m] is (m_len[m] x Ntheta) with wt[j] included for analysis */
    double **PlmW;  /* m_len[m] x Ntheta: Plm(theta,l) * wt[theta] */
    double **dPlmW; /* m_len[m] x Ntheta: dPlm(theta,l) * wt[theta] */
    double **PlmWS; /* m_len[m] x Ntheta: Plm(theta,l) * wt[theta] / sint[theta] */
    double **dPlm_raw; /* same as dPlm */
    double **PlmS;  /* Ntheta x m_len[m]: Plm(theta,l) / sint[theta] */
    double *l_l1, *inv_l_l1;
    FFTPlan *fft;
    /* Background codensity profile dC0/dr(r) (for multi-layer PC-006729) */
    double *dC0dr;
    double *C0;
    double *dC0dr_C;
    double *Q_vol; /* optional volumetric source */
    /* Pre-factored implicit matrices (independent of m, depend only on l) */
    /* For BDF stage s in {0:BDF1(g=1), 1:BDF2(g=1.5), 2:BDF3(g=11/6)} */
    double *lu_Z[3], *lu_WP[3], *lu_G[3], *lu_H[3], *lu_T[3], *lu_C[3];
    int *piv_Z[3], *piv_WP[3], *piv_G[3], *piv_H[3], *piv_T[3], *piv_C[3];
    double *Dl[1]; /* helper not stored globally */
    Config cfg;
} Grid;

static inline int idx_lm(const Grid *g, int m, int l) {
    return g->m_start[m] + (l - m);
}

/* ---------- Gauss-Legendre Nodes & Weights on [-1,1] ---------- */
static void gauss_legendre(int n, double *z, double *w) {
    int m = (n + 1) / 2;
    for (int i = 0; i < m; i++) {
        double x = cos(M_PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int iter = 0; iter < 100; iter++) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; j++) {
                double p3 = p2; p2 = p1;
                p1 = ((2.0 * j - 1.0) * x * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (x * p1 - p2) / (x * x - 1.0);
            double dx = p1 / pp;
            x -= dx;
            if (fabs(dx) < 1e-15) break;
        }
        z[i] = x;
        z[n - 1 - i] = -x;
        double wi = 2.0 / ((1.0 - x * x) * pp * pp);
        w[i] = wi;
        w[n - 1 - i] = wi;
    }
}

/* ---------- Chebyshev Gauss-Lobatto Grid, Differentiation, Clenshaw-Curtis Weights ---------- */
static void cheb_init(int N, double r_i, double r_o, double *r, double *Dr, double *Dr2, double *wr) {
    int M = N - 1;
    double *x = malloc(N * sizeof(double));
    double *c = malloc(N * sizeof(double));
    double half = 0.5 * (r_o - r_i);
    double mid = 0.5 * (r_o + r_i);
    for (int i = 0; i < N; i++) {
        x[i] = cos(M_PI * i / M);
        r[i] = mid + half * x[i]; /* r[0]=r_o, r[M]=r_i */
        c[i] = (i == 0 || i == M) ? 2.0 : 1.0;
        if (i % 2 == 1) c[i] = -c[i];
    }
    /* Trefethen Chebyshev differentiation matrix Dx */
    double scale = 1.0 / half;
    for (int i = 0; i < N; i++) {
        double rowsum = 0.0;
        for (int j = 0; j < N; j++) {
            if (i != j) {
                double val = (c[i] / c[j]) / (x[i] - x[j]);
                Dr[i * N + j] = val * scale;
                rowsum += val;
            }
        }
        Dr[i * N + i] = -rowsum * scale;
    }
    /* Dr2 = Dr * Dr */
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, N, N, N,
                1.0, Dr, N, Dr, N, 0.0, Dr2, N);
    /* Clenshaw-Curtis weights on [-1,1] scaled by half */
    double *theta = malloc(N * sizeof(double));
    for (int i = 0; i < N; i++) theta[i] = M_PI * i / M;
    for (int i = 0; i < N; i++) {
        double v = 1.0;
        if (i == 0 || i == M) {
            double w = 1.0 / (M * M - 1.0 + (M % 2));
            wr[i] = w * half;
        } else {
            for (int k = 1; k <= M / 2; k++) {
                double b = (2 * k == M) ? 1.0 : 2.0;
                v -= b * cos(2.0 * k * theta[i]) / (4.0 * k * k - 1.0);
            }
            wr[i] = (2.0 * v / M) * half;
        }
    }
    free(x); free(c); free(theta);
}

/* ---------- Orthonormal Associated Legendre Functions (int_{-1}^1 Plm^2 dz = 1) ---------- */
static void compute_plm_for_m(int m, int Lmax, int Ntheta, const double *z, const double *sint,
                              double *Plm, double *dPlm) {
    int nlen = Lmax - m + 1;
    for (int j = 0; j < Ntheta; j++) {
        double zj = z[j], sj = sint[j];
        /* Sectoral seed: P_m^m with Condon-Shortley phase (-1)^m */
        double pmm = 1.0 / sqrt(2.0);
        for (int k = 1; k <= m; k++) {
            pmm *= -sqrt((2.0 * k + 1.0) / (2.0 * k)) * sj;
        }
        Plm[j * nlen + 0] = pmm;
        /* dP_m^m/dtheta = m * (z/sin) * P_m^m */
        dPlm[j * nlen + 0] = (m == 0) ? 0.0 : (m * zj / sj) * pmm;
        if (nlen > 1) {
            double pm1 = sqrt(2.0 * m + 3.0) * zj * pmm;
            Plm[j * nlen + 1] = pm1;
            int l = m + 1;
            double fac = sqrt((2.0 * l + 1.0) * (l * l - m * m) / (2.0 * l - 1.0));
            dPlm[j * nlen + 1] = (l * zj * pm1 - fac * pmm) / sj;
            double p_prev2 = pmm, p_prev1 = pm1;
            for (l = m + 2; l <= Lmax; l++) {
                double alm = sqrt((4.0 * l * l - 1.0) / (double)(l * l - m * m));
                double blm = sqrt((2.0 * l + 1.0) * ((l - 1.0) * (l - 1.0) - m * m) /
                                  ((2.0 * l - 3.0) * (double)(l * l - m * m)));
                double pl = alm * zj * p_prev1 - blm * p_prev2;
                Plm[j * nlen + (l - m)] = pl;
                double fl = sqrt((2.0 * l + 1.0) * (l * l - m * m) / (2.0 * l - 1.0));
                dPlm[j * nlen + (l - m)] = (l * zj * pl - fl * p_prev1) / sj;
                p_prev2 = p_prev1;
                p_prev1 = pl;
            }
        }
    }
}

/* ---------- Build Radial Operator D_l = d^2/dr^2 + (2/r) d/dr - l(l+1)/r^2 ---------- */
static void build_Dl(const Grid *g, int l, double *Dl) {
    int N = g->Nr;
    double ll1 = (double)l * (l + 1);
    for (int i = 0; i < N; i++) {
        double ir = g->inv_r[i], ir2 = g->inv_r2[i];
        for (int j = 0; j < N; j++) {
            double v = g->Dr2[i * N + j] + 2.0 * ir * g->Dr[i * N + j];
            if (i == j) v -= ll1 * ir2;
            Dl[i * N + j] = v;
        }
    }
}

/* Build & LU-factorize all implicit operators for BDF stages 0,1,2 */
static void build_implicit_matrices(Grid *g) {
    int N = g->Nr, Lmax = g->Lmax;
    double gamma[3] = {1.0, 1.5, 11.0 / 6.0};
    double dt = g->cfg.dt;
    double inv_Pm = 1.0 / g->cfg.Pm;
    double inv_Pr = 1.0 / g->cfg.Pr;
    double inv_PrC = g->cfg.enable_comp ? (1.0 / g->cfg.PrC) : 1.0;
    double *Dl = malloc(N * N * sizeof(double));
    double *A_col = malloc((2 * N) * (2 * N) * sizeof(double)); /* column-major for LAPACK */

    for (int s = 0; s < 3; s++) {
        double gd = gamma[s] / dt;
        g->lu_Z[s]  = calloc((Lmax + 1) * N * N, sizeof(double));
        g->lu_WP[s] = calloc((Lmax + 1) * 4 * N * N, sizeof(double));
        g->lu_G[s]  = calloc((Lmax + 1) * N * N, sizeof(double));
        g->lu_H[s]  = calloc((Lmax + 1) * N * N, sizeof(double));
        g->lu_T[s]  = calloc((Lmax + 1) * N * N, sizeof(double));
        g->piv_Z[s]  = calloc((Lmax + 1) * N, sizeof(int));
        g->piv_WP[s] = calloc((Lmax + 1) * 2 * N, sizeof(int));
        g->piv_G[s]  = calloc((Lmax + 1) * N, sizeof(int));
        g->piv_H[s]  = calloc((Lmax + 1) * N, sizeof(int));
        g->piv_T[s]  = calloc((Lmax + 1) * N, sizeof(int));
        if (g->cfg.enable_comp) {
            g->lu_C[s] = calloc((Lmax + 1) * N * N, sizeof(double));
            g->piv_C[s] = calloc((Lmax + 1) * N, sizeof(int));
        }

        for (int l = 0; l <= Lmax; l++) {
            build_Dl(g, l, Dl);
            int info = 0;
            /* Hyperdiffusivity multiplier if enabled (default 1.0) */
            double hfac = 1.0;
            if (g->cfg.hyper_coeff > 0.0 && l >= g->cfg.hyper_l0) {
                double dl = (double)(l - g->cfg.hyper_l0);
                hfac = 1.0 + g->cfg.hyper_coeff * dl * dl;
            }

            /* --- T (and C) --- */
            double *MT = g->lu_T[s] + (size_t)l * N * N;
            for (int i = 0; i < N; i++) {
                for (int j = 0; j < N; j++) {
                    double v = -inv_Pr * hfac * Dl[i * N + j];
                    if (i == j) v += gd;
                    if (i == 0) { /* r_o */
                        if (g->cfg.temp_bc == 0 || g->cfg.fixed_flux_zero_outer) v = (j == 0) ? 1.0 : 0.0;
                        else v = g->Dr[0 * N + j]; /* fixed flux at r_o */
                    } else if (i == N - 1) { /* r_i */
                        if (g->cfg.temp_bc == 0) v = (j == N - 1) ? 1.0 : 0.0;
                        else v = g->Dr[(N - 1) * N + j]; /* fixed flux at r_i */
                    }
                    MT[j * N + i] = v; /* col-major */
                }
            }
            dgetrf_(&N, &N, MT, &N, g->piv_T[s] + l * N, &info);
            if (info) { fprintf(stderr, "LU fail T l=%d info=%d\n", l, info); exit(1); }

            if (g->cfg.enable_comp) {
                double *MC = g->lu_C[s] + (size_t)l * N * N;
                for (int i = 0; i < N; i++) {
                    for (int j = 0; j < N; j++) {
                        double v = -inv_PrC * hfac * Dl[i * N + j];
                        if (i == j) v += gd;
                        if (i == 0) {
                            v = (g->cfg.comp_bc == 0) ? ((j == 0) ? 1.0 : 0.0) : ((j == 0) ? 1.0 : 0.0);
                        } else if (i == N - 1) {
                            v = (g->cfg.comp_bc == 0) ? ((j == N - 1) ? 1.0 : 0.0) : g->Dr[(N - 1) * N + j];
                        }
                        MC[j * N + i] = v;
                    }
                }
                dgetrf_(&N, &N, MC, &N, g->piv_C[s] + l * N, &info);
                if (info) { fprintf(stderr, "LU fail C l=%d info=%d\n", l, info); exit(1); }
            }

            if (l == 0) continue;

            /* --- Toroidal velocity Z --- */
            double *MZ = g->lu_Z[s] + (size_t)l * N * N;
            for (int i = 0; i < N; i++) {
                for (int j = 0; j < N; j++) {
                    double v = -hfac * Dl[i * N + j];
                    if (i == j) v += gd;
                    if (i == 0 || i == N - 1) {
                        if (g->cfg.vel_bc == 0) {
                            v = (j == i) ? 1.0 : 0.0;
                        } else {
                            /* stress-free: Z' - Z/r = 0 */
                            v = g->Dr[i * N + j] - ((j == i) ? g->inv_r[i] : 0.0);
                        }
                    }
                    MZ[j * N + i] = v;
                }
            }
            dgetrf_(&N, &N, MZ, &N, g->piv_Z[s] + l * N, &info);
            if (info) { fprintf(stderr, "LU fail Z l=%d info=%d\n", l, info); exit(1); }

            /* --- Poloidal velocity (W, P) size 2N x 2N --- */
            int N2 = 2 * N;
            double *MWP = g->lu_WP[s] + (size_t)l * N2 * N2;
            memset(A_col, 0, (size_t)N2 * N2 * sizeof(double));
            for (int i = 0; i < N; i++) {
                if (i == 0 || i == N - 1) {
                    /* Row i: 2nd BC on W (no-slip: W'=0; stress-free: W''=0) */
                    for (int j = 0; j < N; j++) {
                        double v = (g->cfg.vel_bc == 0) ? g->Dr[i * N + j] : g->Dr2[i * N + j];
                        A_col[j * N2 + i] = v;
                    }
                    /* Row N+i: impermeable BC W=0 */
                    A_col[i * N2 + (N + i)] = 1.0;
                } else {
                    /* Row i: (gamma/dt - D_l) P = ... */
                    for (int j = 0; j < N; j++) {
                        double v = -hfac * Dl[i * N + j];
                        if (i == j) v += gd;
                        A_col[(N + j) * N2 + i] = v;
                    }
                    /* Row N+i: -D_l W + P = 0 */
                    for (int j = 0; j < N; j++) {
                        A_col[j * N2 + (N + i)] = -Dl[i * N + j];
                    }
                    A_col[(N + i) * N2 + (N + i)] = 1.0;
                }
            }
            memcpy(MWP, A_col, (size_t)N2 * N2 * sizeof(double));
            dgetrf_(&N2, &N2, MWP, &N2, g->piv_WP[s] + l * N2, &info);
            if (info) { fprintf(stderr, "LU fail WP l=%d info=%d\n", l, info); exit(1); }

            /* --- Poloidal magnetic G (insulating BCs) --- */
            double *MG = g->lu_G[s] + (size_t)l * N * N;
            for (int i = 0; i < N; i++) {
                for (int j = 0; j < N; j++) {
                    double v = -inv_Pm * hfac * Dl[i * N + j];
                    if (i == j) v += gd;
                    if (i == 0) {
                        /* r_o: G' + (l+1)/r_o * G = 0 */
                        v = g->Dr[0 * N + j] + ((j == 0) ? (l + 1.0) * g->inv_r[0] : 0.0);
                    } else if (i == N - 1) {
                        /* r_i: G' - l/r_i * G = 0 */
                        v = g->Dr[(N - 1) * N + j] - ((j == N - 1) ? (double)l * g->inv_r[N - 1] : 0.0);
                    }
                    MG[j * N + i] = v;
                }
            }
            dgetrf_(&N, &N, MG, &N, g->piv_G[s] + l * N, &info);
            if (info) { fprintf(stderr, "LU fail G l=%d info=%d\n", l, info); exit(1); }

            /* --- Toroidal magnetic H (insulating BCs: H=0 at both boundaries) --- */
            double *MH = g->lu_H[s] + (size_t)l * N * N;
            for (int i = 0; i < N; i++) {
                for (int j = 0; j < N; j++) {
                    double v = -inv_Pm * hfac * Dl[i * N + j];
                    if (i == j) v += gd;
                    if (i == 0 || i == N - 1) v = (j == i) ? 1.0 : 0.0;
                    MH[j * N + i] = v;
                }
            }
            dgetrf_(&N, &N, MH, &N, g->piv_H[s] + l * N, &info);
            if (info) { fprintf(stderr, "LU fail H l=%d info=%d\n", l, info); exit(1); }
        }
    }
    free(Dl);
    free(A_col);
}

static void grid_free(Grid *g) {
    if (!g) return;
    free(g->m_start); free(g->m_len); free(g->l_of); free(g->m_of);
    free(g->r); free(g->inv_r); free(g->inv_r2); free(g->wr); free(g->wr_vol);
    free(g->Dr); free(g->Dr2);
    free(g->z); free(g->sint); free(g->inv_sint); free(g->wt);
    for (int m = 0; m <= g->Mmax; m++) {
        free(g->Plm[m]); free(g->dPlm[m]); free(g->PlmW[m]); free(g->dPlmW[m]);
        free(g->PlmWS[m]); free(g->PlmS[m]);
    }
    free(g->Plm); free(g->dPlm); free(g->PlmW); free(g->dPlmW); free(g->PlmWS); free(g->PlmS);
    free(g->l_l1); free(g->inv_l_l1);
    fft_free(g->fft);
    free(g->dC0dr); free(g->C0); free(g->dC0dr_C); free(g->Q_vol);
    for (int s = 0; s < 3; s++) {
        free(g->lu_Z[s]); free(g->lu_WP[s]); free(g->lu_G[s]); free(g->lu_H[s]); free(g->lu_T[s]);
        free(g->piv_Z[s]); free(g->piv_WP[s]); free(g->piv_G[s]); free(g->piv_H[s]); free(g->piv_T[s]);
        free(g->lu_C[s]); free(g->piv_C[s]);
    }
    free(g);
}

static Grid *grid_init(const Config *cfg) {
    Grid *g = calloc(1, sizeof(Grid));
    g->cfg = *cfg;
    g->Lmax = cfg->Lmax;
    g->Mmax = cfg->Mmax;
    g->Nr = cfg->Nr;
    g->Ntheta = cfg->Ntheta;
    g->Nphi = cfg->Nphi;

    g->m_start = malloc((g->Mmax + 1) * sizeof(int));
    g->m_len = malloc((g->Mmax + 1) * sizeof(int));
    int nlm = 0;
    for (int m = 0; m <= g->Mmax; m++) {
        g->m_start[m] = nlm;
        g->m_len[m] = g->Lmax - m + 1;
        nlm += g->m_len[m];
    }
    g->nlm = nlm;
    g->l_of = malloc(nlm * sizeof(int));
    g->m_of = malloc(nlm * sizeof(int));
    for (int m = 0; m <= g->Mmax; m++) {
        for (int l = m; l <= g->Lmax; l++) {
            int k = idx_lm(g, m, l);
            g->l_of[k] = l;
            g->m_of[k] = m;
        }
    }
    g->l_l1 = malloc((g->Lmax + 1) * sizeof(double));
    g->inv_l_l1 = malloc((g->Lmax + 1) * sizeof(double));
    for (int l = 0; l <= g->Lmax; l++) {
        g->l_l1[l] = (double)l * (l + 1);
        g->inv_l_l1[l] = (l > 0) ? 1.0 / g->l_l1[l] : 0.0;
    }

    g->r_i = cfg->eta / (1.0 - cfg->eta);
    g->r_o = 1.0 / (1.0 - cfg->eta);
    g->r_m = 0.5 * (g->r_i + g->r_o);
    g->r = malloc(g->Nr * sizeof(double));
    g->inv_r = malloc(g->Nr * sizeof(double));
    g->inv_r2 = malloc(g->Nr * sizeof(double));
    g->wr = malloc(g->Nr * sizeof(double));
    g->wr_vol = malloc(g->Nr * sizeof(double));
    g->Dr = malloc(g->Nr * g->Nr * sizeof(double));
    g->Dr2 = malloc(g->Nr * g->Nr * sizeof(double));
    cheb_init(g->Nr, g->r_i, g->r_o, g->r, g->Dr, g->Dr2, g->wr);
    for (int k = 0; k < g->Nr; k++) {
        g->inv_r[k] = 1.0 / g->r[k];
        g->inv_r2[k] = g->inv_r[k] * g->inv_r[k];
        g->wr_vol[k] = g->wr[k] * g->r[k] * g->r[k];
    }
    g->vol_shell = (4.0 * M_PI / 3.0) * (g->r_o * g->r_o * g->r_o - g->r_i * g->r_i * g->r_i);

    g->z = malloc(g->Ntheta * sizeof(double));
    g->sint = malloc(g->Ntheta * sizeof(double));
    g->inv_sint = malloc(g->Ntheta * sizeof(double));
    g->wt = malloc(g->Ntheta * sizeof(double));
    gauss_legendre(g->Ntheta, g->z, g->wt);
    for (int j = 0; j < g->Ntheta; j++) {
        g->sint[j] = sqrt(1.0 - g->z[j] * g->z[j]);
        g->inv_sint[j] = 1.0 / g->sint[j];
    }

    g->Plm   = malloc((g->Mmax + 1) * sizeof(double *));
    g->dPlm  = malloc((g->Mmax + 1) * sizeof(double *));
    g->PlmW  = malloc((g->Mmax + 1) * sizeof(double *));
    g->dPlmW = malloc((g->Mmax + 1) * sizeof(double *));
    g->PlmWS = malloc((g->Mmax + 1) * sizeof(double *));
    g->PlmS  = malloc((g->Mmax + 1) * sizeof(double *));
    for (int m = 0; m <= g->Mmax; m++) {
        int nlen = g->m_len[m];
        size_t sz = (size_t)g->Ntheta * nlen;
        g->Plm[m]   = malloc(sz * sizeof(double));
        g->dPlm[m]  = malloc(sz * sizeof(double));
        g->PlmW[m]  = malloc(sz * sizeof(double));
        g->dPlmW[m] = malloc(sz * sizeof(double));
        g->PlmWS[m] = malloc(sz * sizeof(double));
        g->PlmS[m]  = malloc(sz * sizeof(double));
        compute_plm_for_m(m, g->Lmax, g->Ntheta, g->z, g->sint, g->Plm[m], g->dPlm[m]);
        for (int j = 0; j < g->Ntheta; j++) {
            for (int li = 0; li < nlen; li++) {
                double p = g->Plm[m][j * nlen + li];
                double dp = g->dPlm[m][j * nlen + li];
                g->PlmS[m][j * nlen + li] = p * g->inv_sint[j];
                g->PlmW[m][li * g->Ntheta + j] = p * g->wt[j];
                g->dPlmW[m][li * g->Ntheta + j] = dp * g->wt[j];
                g->PlmWS[m][li * g->Ntheta + j] = p * g->wt[j] * g->inv_sint[j];
            }
        }
    }

    g->fft = fft_init(g->Nphi);
    g->dC0dr = calloc(g->Nr, sizeof(double));
    g->C0 = calloc(g->Nr, sizeof(double));
    g->dC0dr_C = calloc(g->Nr, sizeof(double));
    g->Q_vol = calloc(g->Nr, sizeof(double));

    /* Load optional multi-layer radial dC0/dr profile from file:
     * Format: each non-comment line is "x_frac dC0dr_val" where x_frac = (r - ri)/(ro - ri) in [0,1]
     * or keywords: "layer r0 r1 slope width" adding smooth tanh-windowed contribution. */
    if (cfg->layer_file[0] != '\0') {
        FILE *fp = fopen(cfg->layer_file, "r");
        if (!fp) { fprintf(stderr, "Cannot open layer_file %s\n", cfg->layer_file); exit(1); }
        char line[256];
        double r0, r1, val, w;
        while (fgets(line, sizeof(line), fp)) {
            if (line[0] == '#' || line[0] == '\n') continue;
            if (sscanf(line, "layer %lf %lf %lf %lf", &r0, &r1, &val, &w) == 4) {
                /* r0, r1 in normalized shell coord [0,1]; val = dC0/dr (negative=unstable, positive=stable) */
                for (int k = 0; k < g->Nr; k++) {
                    double xf = (g->r[k] - g->r_i); /* since r_o - r_i = 1 */
                    double win = 0.5 * (tanh((xf - r0) / w) - tanh((xf - r1) / w));
                    g->dC0dr[k] += val * win;
                }
            } else if (sscanf(line, "qvol %lf %lf %lf %lf", &r0, &r1, &val, &w) == 4) {
                for (int k = 0; k < g->Nr; k++) {
                    double xf = (g->r[k] - g->r_i);
                    double win = 0.5 * (tanh((xf - r0) / w) - tanh((xf - r1) / w));
                    g->Q_vol[k] += val * win;
                }
            } else if (sscanf(line, "dC0_C %lf %lf %lf %lf", &r0, &r1, &val, &w) == 4) {
                for (int k = 0; k < g->Nr; k++) {
                    double xf = (g->r[k] - g->r_i);
                    double win = 0.5 * (tanh((xf - r0) / w) - tanh((xf - r1) / w));
                    g->dC0dr_C[k] += val * win;
                }
            }
        }
        fclose(fp);
    }

    build_implicit_matrices(g);
    return g;
}

/* ---------- State & Workspace ---------- */
typedef struct {
    /* Spectral fields: layout [lm * Nr + k], complex double */
    double complex *W, *Z, *P; /* P = Dl W */
    double complex *G, *H;
    double complex *T, *C;
    /* History of explicit RHS for BDF3/EXT3: 3 ring slots */
    double complex *rhs_Z[3], *rhs_P[3], *rhs_G[3], *rhs_H[3], *rhs_T[3], *rhs_C[3];
    /* History of fields for BDF3 */
    double complex *hist_Z[2], *hist_P[2], *hist_G[2], *hist_H[2], *hist_T[2], *hist_C[2];
    int step;
    double t;
} State;

static State *state_alloc(const Grid *g) {
    State *st = calloc(1, sizeof(State));
    size_t sz = (size_t)g->nlm * g->Nr;
    st->W = calloc(sz, sizeof(double complex));
    st->Z = calloc(sz, sizeof(double complex));
    st->P = calloc(sz, sizeof(double complex));
    st->G = calloc(sz, sizeof(double complex));
    st->H = calloc(sz, sizeof(double complex));
    st->T = calloc(sz, sizeof(double complex));
    if (g->cfg.enable_comp) st->C = calloc(sz, sizeof(double complex));
    for (int s = 0; s < 3; s++) {
        st->rhs_Z[s] = calloc(sz, sizeof(double complex));
        st->rhs_P[s] = calloc(sz, sizeof(double complex));
        st->rhs_G[s] = calloc(sz, sizeof(double complex));
        st->rhs_H[s] = calloc(sz, sizeof(double complex));
        st->rhs_T[s] = calloc(sz, sizeof(double complex));
        if (g->cfg.enable_comp) st->rhs_C[s] = calloc(sz, sizeof(double complex));
    }
    for (int s = 0; s < 2; s++) {
        st->hist_Z[s] = calloc(sz, sizeof(double complex));
        st->hist_P[s] = calloc(sz, sizeof(double complex));
        st->hist_G[s] = calloc(sz, sizeof(double complex));
        st->hist_H[s] = calloc(sz, sizeof(double complex));
        st->hist_T[s] = calloc(sz, sizeof(double complex));
        if (g->cfg.enable_comp) st->hist_C[s] = calloc(sz, sizeof(double complex));
    }
    return st;
}

static void state_free(State *st) {
    if (!st) return;
    free(st->W); free(st->Z); free(st->P); free(st->G); free(st->H); free(st->T); free(st->C);
    for (int s = 0; s < 3; s++) {
        free(st->rhs_Z[s]); free(st->rhs_P[s]); free(st->rhs_G[s]);
        free(st->rhs_H[s]); free(st->rhs_T[s]); free(st->rhs_C[s]);
    }
    for (int s = 0; s < 2; s++) {
        free(st->hist_Z[s]); free(st->hist_P[s]); free(st->hist_G[s]);
        free(st->hist_H[s]); free(st->hist_T[s]); free(st->hist_C[s]);
    }
    free(st);
}

/* ---------- Workspace for Pseudo-Spectral Transforms ---------- */
/* Number of radial-packed real columns transformed per m in synthesis / analysis */
typedef struct {
    int max_len;
    /* Spectral scratch for one m: layout [li * ncol + c] */
    double *spec_S, *spec_D, *spec_T;
    /* Theta-Fourier scratch for one m: layout [j * ncol + c] */
    double *fou_A, *fou_B, *fou_C;
    /* Full Fourier buffers for all m, one r-slice: [m * Ntheta + j] complex */
    /* Actually we store full 3D spectral-to-phys arrays? Better: store [k * (Mmax+1) * Ntheta + ...]
       so GEMM operates across ALL r at once! Check memory:
       For Lmax=42, Nr=49, Ntheta=64, Nphi=128: one scalar real grid = 49*64*128*8 = 3.2 MB.
       Even 16 fields = 51 MB! Super small and L3-cache friendly! */
    int n_syn; /* fields synthesized: u(3), omega(3), B(3), J(3), dT(3), [dC(3)] = 15 or 18 */
    double *phys; /* [n_syn * Nr * Ntheta * Nphi] */
    /* Fourier-theta slices for analysis (RHS vectors): Fu(3), Eind(3), advT(1), [advC(1)] = 7 or 8 */
    /* Actually compute RHS pointwise in phys at each r-level k, FFT to Fourier, accumulate into spec arrays!
       That keeps Fourier memory tiny and lets us GEMM across all Nr in analysis too! */
    double *F_fou_re, *F_fou_im; /* [8 * Nr * (Mmax+1) * Ntheta] -> for Nr=49,M=42,Nt=64: 8*49*43*64*8 = 8.6 MB */
    double *V_fou_re, *V_fou_im; /* [18 * Nr * (Mmax+1) * Ntheta] -> ~19 MB */
    double *tmp_spec;
    double *tmp_fou;
    double *fft_re, *fft_im;
    double *rad_buf; /* [Nr * 2] */
    /* Spectral derivatives of state fields (computed once per step) */
    double complex *dW, *dZ, *dG, *dH, *dT, *dC;
    double complex *SW, *SG, *ZW, *HG; /* S = W'+W/r, ZW = -Dl W, HG = -Dl G */
} Work;

static Work *work_alloc(const Grid *g) {
    Work *wk = calloc(1, sizeof(Work));
    int Nr = g->Nr, Nt = g->Ntheta, Np = g->Nphi, M1 = g->Mmax + 1, Lm1 = g->Lmax + 1;
    wk->max_len = Lm1;
    size_t sz = (size_t)g->nlm * Nr;
    wk->dW = malloc(sz * sizeof(double complex));
    wk->dZ = malloc(sz * sizeof(double complex));
    wk->dG = malloc(sz * sizeof(double complex));
    wk->dH = malloc(sz * sizeof(double complex));
    wk->dT = malloc(sz * sizeof(double complex));
    if (g->cfg.enable_comp) wk->dC = malloc(sz * sizeof(double complex));
    wk->SW = malloc(sz * sizeof(double complex));
    wk->SG = malloc(sz * sizeof(double complex));
    wk->ZW = malloc(sz * sizeof(double complex));
    wk->HG = malloc(sz * sizeof(double complex));

    int nV = g->cfg.enable_comp ? 18 : 15;
    int nF = g->cfg.enable_comp ? 8 : 7;
    size_t fsz_V = (size_t)nV * Nr * M1 * Nt;
    size_t fsz_F = (size_t)nF * Nr * M1 * Nt;
    wk->V_fou_re = calloc(fsz_V, sizeof(double));
    wk->V_fou_im = calloc(fsz_V, sizeof(double));
    wk->F_fou_re = calloc(fsz_F, sizeof(double));
    wk->F_fou_im = calloc(fsz_F, sizeof(double));
    wk->phys = malloc((size_t)nV * Nt * Np * sizeof(double)); /* reused per r-slice k! */

    int maxcol = 2 * 6 * Nr; /* generous: up to 6 complex fields across all Nr */
    wk->spec_S = malloc((size_t)Lm1 * maxcol * sizeof(double));
    wk->spec_D = malloc((size_t)Lm1 * maxcol * sizeof(double));
    wk->spec_T = malloc((size_t)Lm1 * maxcol * sizeof(double));
    wk->fou_A  = malloc((size_t)Nt * maxcol * sizeof(double));
    wk->fou_B  = malloc((size_t)Nt * maxcol * sizeof(double));
    wk->fou_C  = malloc((size_t)Nt * maxcol * sizeof(double));
    wk->fft_re = malloc(Np * sizeof(double));
    wk->fft_im = malloc(Np * sizeof(double));
    wk->rad_buf = malloc(2 * Nr * sizeof(double));
    return wk;
}

static void work_free(Work *wk) {
    if (!wk) return;
    free(wk->dW); free(wk->dZ); free(wk->dG); free(wk->dH); free(wk->dT); free(wk->dC);
    free(wk->SW); free(wk->SG); free(wk->ZW); free(wk->HG);
    free(wk->V_fou_re); free(wk->V_fou_im); free(wk->F_fou_re); free(wk->F_fou_im);
    free(wk->phys);
    free(wk->spec_S); free(wk->spec_D); free(wk->spec_T);
    free(wk->fou_A); free(wk->fou_B); free(wk->fou_C);
    free(wk->fft_re); free(wk->fft_im); free(wk->rad_buf);
    free(wk);
}

/* ---------- Helper: radial derivative of spectral field across all (l,m) ---------- */
static void radial_deriv_all(const Grid *g, const double complex *in, double complex *out) {
    int nlm = g->nlm, Nr = g->Nr;
    /* Complex matrix in is (nlm x Nr) row-major. out = in * Dr^T.
       Use cblas_dgemm on stride-2 interleaved doubles? Copy via fast transpose-free loop with restrict?
       Even better: pack Dr into complex Dr_z once? No, just dgemm with beta=0 on re and im using tmp, OR
       simple cache-tiled restrict loop -> actually cblas_dgemm via two real GEMMs is tiny (only nlm*Nr <= 50k)! */
    const double *restrict Dr = g->Dr;
    for (int lm = 0; lm < nlm; lm++) {
        if (g->cfg.m_sym > 1 && g->m_of[lm] % g->cfg.m_sym != 0) {
            memset(out + (size_t)lm * Nr, 0, Nr * sizeof(double complex));
            continue;
        }
        const double *restrict src = (const double *)(in + (size_t)lm * Nr);
        double *restrict dst = (double *)(out + (size_t)lm * Nr);
        for (int i = 0; i < Nr; i++) {
            const double *restrict row = Dr + i * Nr;
            double sr = 0.0, si = 0.0;
            for (int j = 0; j < Nr; j++) {
                double d = row[j];
                sr += d * src[2 * j];
                si += d * src[2 * j + 1];
            }
            dst[2 * i] = sr;
            dst[2 * i + 1] = si;
        }
    }
}

/* Apply Dl to a single radial complex profile f[Nr] */
static void apply_Dl_mode(const Grid *g, int l, const double complex *f, double complex *out,
                          const double complex *df_opt) {
    int Nr = g->Nr;
    double ll1 = g->l_l1[l];
    double complex df[Nr];
    if (!df_opt) {
        for (int i = 0; i < Nr; i++) {
            double sr = 0, si = 0;
            const double *row = g->Dr + i * Nr;
            for (int j = 0; j < Nr; j++) { sr += row[j] * creal(f[j]); si += row[j] * cimag(f[j]); }
            df[i] = sr + I * si;
        }
        df_opt = df;
    }
    for (int i = 0; i < Nr; i++) {
        double sr = 0, si = 0;
        const double *row = g->Dr2 + i * Nr;
        for (int j = 0; j < Nr; j++) { sr += row[j] * creal(f[j]); si += row[j] * cimag(f[j]); }
        out[i] = (sr + I * si) + 2.0 * g->inv_r[i] * df_opt[i] - ll1 * g->inv_r2[i] * f[i];
    }
}

/* ---------- Vector Spherical Harmonic Synthesis for one poloidal-toroidal field ----------
 * Given (W_p, Z_t), computes Fourier coefficients V_r, V_th, V_ph at indices (vr, vt, vp)
 * in wk->V_fou_{re,im} with layout [(idx * Nr + k) * (Mmax+1) * Ntheta + m * Ntheta + j].
 * Uses cblas_dgemm across all Nr and re/im simultaneously!
 */
static void vsh_synth(const Grid *g, Work *wk,
                      const double complex *Wp, const double complex *Sw, const double complex *Zt,
                      int idx_r, int idx_t, int idx_p) {
    int Nr = g->Nr, Nt = g->Ntheta, M1 = g->Mmax + 1;
    int ncol = 2 * Nr;
    size_t stride_f = (size_t)Nr * M1 * Nt;
    double *Vr_re = wk->V_fou_re + idx_r * stride_f;
    double *Vr_im = wk->V_fou_im + idx_r * stride_f;
    double *Vt_re = wk->V_fou_re + idx_t * stride_f;
    double *Vt_im = wk->V_fou_im + idx_t * stride_f;
    double *Vp_re = wk->V_fou_re + idx_p * stride_f;
    double *Vp_im = wk->V_fou_im + idx_p * stride_f;

    for (int m = 0; m < M1; m++) {
        if (g->cfg.m_sym > 1 && m % g->cfg.m_sym != 0) continue;
        int nlen = g->m_len[m];
        int ms = g->m_start[m];
        /* Fill spec arrays [nlen x ncol]: col 2*k = re, col 2*k+1 = im */
        for (int li = 0; li < nlen; li++) {
            int l = m + li;
            int lm = ms + li;
            double ll1 = g->l_l1[l];
            double *sW = wk->spec_S + (size_t)li * ncol;
            double *sS = wk->spec_D + (size_t)li * ncol;
            double *sZ = wk->spec_T + (size_t)li * ncol;
            for (int k = 0; k < Nr; k++) {
                double complex wv = Wp[(size_t)lm * Nr + k];
                double complex sv = Sw[(size_t)lm * Nr + k];
                double complex zv = Zt[(size_t)lm * Nr + k];
                double fac = ll1 * g->inv_r[k];
                sW[2 * k]     = fac * creal(wv);
                sW[2 * k + 1] = fac * cimag(wv);
                sS[2 * k]     = creal(sv);
                sS[2 * k + 1] = cimag(sv);
                sZ[2 * k]     = creal(zv);
                sZ[2 * k + 1] = cimag(zv);
            }
        }
        /* Vr = Plm * sW */
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, Nt, ncol, nlen,
                    1.0, g->Plm[m], nlen, wk->spec_S, ncol, 0.0, wk->fou_A, ncol);
        for (int k = 0; k < Nr; k++) {
            double *dr = Vr_re + ((size_t)k * M1 + m) * Nt;
            double *di = Vr_im + ((size_t)k * M1 + m) * Nt;
            for (int j = 0; j < Nt; j++) {
                dr[j] = wk->fou_A[(size_t)j * ncol + 2 * k];
                di[j] = wk->fou_A[(size_t)j * ncol + 2 * k + 1];
            }
        }
        /* Vth = dPlm * sS + (im/sint)*Plm * sZ
           Note: (i*m)*(zr + i*zi) = (-m*zi) + i*(m*zr) */
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, Nt, ncol, nlen,
                    1.0, g->dPlm[m], nlen, wk->spec_D, ncol, 0.0, wk->fou_A, ncol);
        if (m > 0) {
            cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, Nt, ncol, nlen,
                        1.0, g->PlmS[m], nlen, wk->spec_T, ncol, 0.0, wk->fou_B, ncol);
        }
        for (int k = 0; k < Nr; k++) {
            double *dr = Vt_re + ((size_t)k * M1 + m) * Nt;
            double *di = Vt_im + ((size_t)k * M1 + m) * Nt;
            if (m > 0) {
                for (int j = 0; j < Nt; j++) {
                    double ar = wk->fou_A[(size_t)j * ncol + 2 * k];
                    double ai = wk->fou_A[(size_t)j * ncol + 2 * k + 1];
                    double br = wk->fou_B[(size_t)j * ncol + 2 * k];
                    double bi = wk->fou_B[(size_t)j * ncol + 2 * k + 1];
                    dr[j] = ar - m * bi;
                    di[j] = ai + m * br;
                }
            } else {
                for (int j = 0; j < Nt; j++) {
                    dr[j] = wk->fou_A[(size_t)j * ncol + 2 * k];
                    di[j] = 0.0;
                }
            }
        }
        /* Vph = (im/sint)*Plm * sS - dPlm * sZ */
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, Nt, ncol, nlen,
                    1.0, g->dPlm[m], nlen, wk->spec_T, ncol, 0.0, wk->fou_A, ncol);
        if (m > 0) {
            cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, Nt, ncol, nlen,
                        1.0, g->PlmS[m], nlen, wk->spec_D, ncol, 0.0, wk->fou_B, ncol);
        }
        for (int k = 0; k < Nr; k++) {
            double *dr = Vp_re + ((size_t)k * M1 + m) * Nt;
            double *di = Vp_im + ((size_t)k * M1 + m) * Nt;
            if (m > 0) {
                for (int j = 0; j < Nt; j++) {
                    double ar = wk->fou_A[(size_t)j * ncol + 2 * k];
                    double ai = wk->fou_A[(size_t)j * ncol + 2 * k + 1];
                    double br = wk->fou_B[(size_t)j * ncol + 2 * k];
                    double bi = wk->fou_B[(size_t)j * ncol + 2 * k + 1];
                    dr[j] = -m * bi - ar;
                    di[j] =  m * br - ai;
                }
            } else {
                for (int j = 0; j < Nt; j++) {
                    dr[j] = -wk->fou_A[(size_t)j * ncol + 2 * k];
                    di[j] = 0.0;
                }
            }
        }
    }
}

/* Scalar + gradient synthesis: outputs (dS/dr, (1/r) dS/dth, (1/(r sint)) dS/dph) */
static void grad_synth(const Grid *g, Work *wk,
                       const double complex *S, const double complex *dS,
                       int idx_r, int idx_t, int idx_p) {
    int Nr = g->Nr, Nt = g->Ntheta, M1 = g->Mmax + 1;
    int ncol = 2 * Nr;
    size_t stride_f = (size_t)Nr * M1 * Nt;
    double *Vr_re = wk->V_fou_re + idx_r * stride_f;
    double *Vr_im = wk->V_fou_im + idx_r * stride_f;
    double *Vt_re = wk->V_fou_re + idx_t * stride_f;
    double *Vt_im = wk->V_fou_im + idx_t * stride_f;
    double *Vp_re = wk->V_fou_re + idx_p * stride_f;
    double *Vp_im = wk->V_fou_im + idx_p * stride_f;

    for (int m = 0; m < M1; m++) {
        if (g->cfg.m_sym > 1 && m % g->cfg.m_sym != 0) continue;
        int nlen = g->m_len[m];
        int ms = g->m_start[m];
        for (int li = 0; li < nlen; li++) {
            int lm = ms + li;
            double *sS = wk->spec_S + (size_t)li * ncol;
            double *sD = wk->spec_D + (size_t)li * ncol;
            for (int k = 0; k < Nr; k++) {
                double complex sv = S[(size_t)lm * Nr + k];
                double complex dv = dS[(size_t)lm * Nr + k];
                double ir = g->inv_r[k];
                sD[2 * k]     = creal(dv);
                sD[2 * k + 1] = cimag(dv);
                sS[2 * k]     = ir * creal(sv);
                sS[2 * k + 1] = ir * cimag(sv);
            }
        }
        /* dS/dr */
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, Nt, ncol, nlen,
                    1.0, g->Plm[m], nlen, wk->spec_D, ncol, 0.0, wk->fou_A, ncol);
        /* (1/r) dS/dth */
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, Nt, ncol, nlen,
                    1.0, g->dPlm[m], nlen, wk->spec_S, ncol, 0.0, wk->fou_B, ncol);
        /* (1/(r sint)) dS/dph */
        if (m > 0) {
            cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, Nt, ncol, nlen,
                        1.0, g->PlmS[m], nlen, wk->spec_S, ncol, 0.0, wk->fou_C, ncol);
        }
        for (int k = 0; k < Nr; k++) {
            double *rr = Vr_re + ((size_t)k * M1 + m) * Nt;
            double *ri = Vr_im + ((size_t)k * M1 + m) * Nt;
            double *tr = Vt_re + ((size_t)k * M1 + m) * Nt;
            double *ti = Vt_im + ((size_t)k * M1 + m) * Nt;
            double *pr = Vp_re + ((size_t)k * M1 + m) * Nt;
            double *pi = Vp_im + ((size_t)k * M1 + m) * Nt;
            for (int j = 0; j < Nt; j++) {
                rr[j] = wk->fou_A[(size_t)j * ncol + 2 * k];
                ri[j] = (m > 0) ? wk->fou_A[(size_t)j * ncol + 2 * k + 1] : 0.0;
                tr[j] = wk->fou_B[(size_t)j * ncol + 2 * k];
                ti[j] = (m > 0) ? wk->fou_B[(size_t)j * ncol + 2 * k + 1] : 0.0;
                if (m > 0) {
                    double cr = wk->fou_C[(size_t)j * ncol + 2 * k];
                    double ci = wk->fou_C[(size_t)j * ncol + 2 * k + 1];
                    pr[j] = -m * ci;
                    pi[j] =  m * cr;
                } else {
                    pr[j] = 0.0; pi[j] = 0.0;
                }
            }
        }
    }
}

/* ---------- Vector Field Analysis: produces f_r = (r F_r)_lm, f_T = (r.curl F)_lm, f_D = (r divH F_H)_lm ---------- */
static void vec_analyze(const Grid *g, Work *wk, int idx_r, int idx_t, int idx_p,
                        double complex *out_r, double complex *out_T, double complex *out_D) {
    int Nr = g->Nr, Nt = g->Ntheta, M1 = g->Mmax + 1;
    int ncol = 2 * Nr;
    size_t stride_f = (size_t)Nr * M1 * Nt;
    const double *Fr_re = wk->F_fou_re + idx_r * stride_f;
    const double *Fr_im = wk->F_fou_im + idx_r * stride_f;
    const double *Ft_re = wk->F_fou_re + idx_t * stride_f;
    const double *Ft_im = wk->F_fou_im + idx_t * stride_f;
    const double *Fp_re = wk->F_fou_re + idx_p * stride_f;
    const double *Fp_im = wk->F_fou_im + idx_p * stride_f;

    for (int m = 0; m < M1; m++) {
        if (g->cfg.m_sym > 1 && m % g->cfg.m_sym != 0) continue;
        int nlen = g->m_len[m];
        int ms = g->m_start[m];

        /* Pack Fr, Ft, Fp into fou_A, fou_B, fou_C as [Nt x ncol] */
        for (int j = 0; j < Nt; j++) {
            double *a = wk->fou_A + (size_t)j * ncol;
            double *b = wk->fou_B + (size_t)j * ncol;
            double *c = wk->fou_C + (size_t)j * ncol;
            for (int k = 0; k < Nr; k++) {
                size_t off = ((size_t)k * M1 + m) * Nt + j;
                a[2 * k]     = Fr_re[off];
                a[2 * k + 1] = Fr_im[off];
                b[2 * k]     = Ft_re[off];
                b[2 * k + 1] = Ft_im[off];
                c[2 * k]     = Fp_re[off];
                c[2 * k + 1] = Fp_im[off];
            }
        }
        /* out_r = PlmW * (r * Fr) (multiply by r after) */
        if (out_r) {
            cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, nlen, ncol, Nt,
                        1.0, g->PlmW[m], Nt, wk->fou_A, ncol, 0.0, wk->spec_S, ncol);
            for (int li = 0; li < nlen; li++) {
                int lm = ms + li;
                double *s = wk->spec_S + (size_t)li * ncol;
                for (int k = 0; k < Nr; k++) {
                    out_r[(size_t)lm * Nr + k] = g->r[k] * (s[2 * k] + I * ((m > 0) ? s[2 * k + 1] : 0.0));
                }
            }
        }
        /* f_T = -dPlmW * Fp - (im)*PlmWS * Ft
           Note: -(i*m)*(ftr + i*fti) = (+m*fti) + i*(-m*ftr) */
        if (out_T) {
            cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, nlen, ncol, Nt,
                        -1.0, g->dPlmW[m], Nt, wk->fou_C, ncol, 0.0, wk->spec_T, ncol);
            if (m > 0) {
                cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, nlen, ncol, Nt,
                            1.0, g->PlmWS[m], Nt, wk->fou_B, ncol, 0.0, wk->spec_S, ncol);
            }
            for (int li = 0; li < nlen; li++) {
                int lm = ms + li;
                double *st_ = wk->spec_T + (size_t)li * ncol;
                double *ss_ = wk->spec_S + (size_t)li * ncol;
                for (int k = 0; k < Nr; k++) {
                    double vr = st_[2 * k], vi = st_[2 * k + 1];
                    if (m > 0) {
                        vr += m * ss_[2 * k + 1];
                        vi -= m * ss_[2 * k];
                    } else { vi = 0.0; }
                    out_T[(size_t)lm * Nr + k] = vr + I * vi;
                }
            }
        }
        /* f_D = -dPlmW * Ft + (im)*PlmWS * Fp
           Note: +(i*m)*(fpr + i*fpi) = (-m*fpi) + i*(+m*fpr) */
        if (out_D) {
            cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, nlen, ncol, Nt,
                        -1.0, g->dPlmW[m], Nt, wk->fou_B, ncol, 0.0, wk->spec_D, ncol);
            if (m > 0) {
                cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, nlen, ncol, Nt,
                            1.0, g->PlmWS[m], Nt, wk->fou_C, ncol, 0.0, wk->spec_S, ncol);
            }
            for (int li = 0; li < nlen; li++) {
                int lm = ms + li;
                double *sd_ = wk->spec_D + (size_t)li * ncol;
                double *ss_ = wk->spec_S + (size_t)li * ncol;
                for (int k = 0; k < Nr; k++) {
                    double vr = sd_[2 * k], vi = sd_[2 * k + 1];
                    if (m > 0) {
                        vr -= m * ss_[2 * k + 1];
                        vi += m * ss_[2 * k];
                    } else { vi = 0.0; }
                    out_D[(size_t)lm * Nr + k] = vr + I * vi;
                }
            }
        }
    }
}

/* Scalar analysis */
static void scalar_analyze(const Grid *g, Work *wk, int idx_s, double complex *out_S) {
    int Nr = g->Nr, Nt = g->Ntheta, M1 = g->Mmax + 1;
    int ncol = 2 * Nr;
    size_t stride_f = (size_t)Nr * M1 * Nt;
    const double *Fs_re = wk->F_fou_re + idx_s * stride_f;
    const double *Fs_im = wk->F_fou_im + idx_s * stride_f;
    for (int m = 0; m < M1; m++) {
        if (g->cfg.m_sym > 1 && m % g->cfg.m_sym != 0) continue;
        int nlen = g->m_len[m];
        int ms = g->m_start[m];
        for (int j = 0; j < Nt; j++) {
            double *a = wk->fou_A + (size_t)j * ncol;
            for (int k = 0; k < Nr; k++) {
                size_t off = ((size_t)k * M1 + m) * Nt + j;
                a[2 * k]     = Fs_re[off];
                a[2 * k + 1] = Fs_im[off];
            }
        }
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, nlen, ncol, Nt,
                    1.0, g->PlmW[m], Nt, wk->fou_A, ncol, 0.0, wk->spec_S, ncol);
        for (int li = 0; li < nlen; li++) {
            int lm = ms + li;
            double *s = wk->spec_S + (size_t)li * ncol;
            for (int k = 0; k < Nr; k++) {
                out_S[(size_t)lm * Nr + k] = s[2 * k] + I * ((m > 0) ? s[2 * k + 1] : 0.0);
            }
        }
    }
}

/* ---------- Inverse FFT (Fourier -> phys) and Forward FFT (phys -> Fourier) for one slice k ---------- */
/* Pack two real fields (a, b) into complex z = a + i*b:
 * Inverse: Z[m] = A[m] + i*B[m], Z[N-m] = A[m]* + i*B[m]* -> IFFT gives a in re, b in im! */
static void fou_to_phys_slice(const Grid *g, Work *wk, int nV, int k) {
    int Nt = g->Ntheta, Np = g->Nphi, M1 = g->Mmax + 1, mstep = (g->cfg.m_sym > 1) ? g->cfg.m_sym : 1;
    size_t stride_f = (size_t)g->Nr * M1 * Nt;
    size_t stride_p = (size_t)Nt * Np;
    double *re = wk->fft_re, *im = wk->fft_im;
    for (int f = 0; f < nV; f++) {
        const double *fr = wk->V_fou_re + f * stride_f + (size_t)k * M1 * Nt;
        const double *fi = wk->V_fou_im + f * stride_f + (size_t)k * M1 * Nt;
        double *pf = wk->phys + f * stride_p;
        int j = 0;
        for (; j + 1 < Nt; j += 2) {
            memset(re, 0, Np * sizeof(double));
            memset(im, 0, Np * sizeof(double));
            re[0] = fr[j]; im[0] = fr[j + 1];
            for (int m = mstep; m < M1; m += mstep) {
                double ar = fr[m * Nt + j], ai = fi[m * Nt + j];
                double br = fr[m * Nt + j + 1], bi = fi[m * Nt + j + 1];
                /* Z[m] = (ar - bi) + i*(ai + br); Z[N-m] = (ar + bi) + i*(br - ai) */
                re[m] = ar - bi; im[m] = ai + br;
                re[Np - m] = ar + bi; im[Np - m] = br - ai;
            }
            fft_exec(g->fft, re, im, -1);
            memcpy(pf + (size_t)j * Np, re, Np * sizeof(double));
            memcpy(pf + (size_t)(j + 1) * Np, im, Np * sizeof(double));
        }
        if (j < Nt) {
            memset(re, 0, Np * sizeof(double));
            memset(im, 0, Np * sizeof(double));
            re[0] = fr[j];
            for (int m = mstep; m < M1; m += mstep) {
                double ar = fr[m * Nt + j], ai = fi[m * Nt + j];
                re[m] = ar; im[m] = ai;
                re[Np - m] = ar; im[Np - m] = -ai;
            }
            fft_exec(g->fft, re, im, -1);
            memcpy(pf + (size_t)j * Np, re, Np * sizeof(double));
        }
    }
}

/* Forward: z = a + i*b -> A[m] = 0.5*(Z[m] + Z[N-m]*), B[m] = -0.5i*(Z[m] - Z[N-m]*) */
static void phys_to_fou_slice(const Grid *g, Work *wk, int f_idx, const double *slice_Nt_Np, int k) {
    int Nt = g->Ntheta, Np = g->Nphi, M1 = g->Mmax + 1, mstep = (g->cfg.m_sym > 1) ? g->cfg.m_sym : 1;
    size_t stride_f = (size_t)g->Nr * M1 * Nt;
    double *fr = wk->F_fou_re + f_idx * stride_f + (size_t)k * M1 * Nt;
    double *fi = wk->F_fou_im + f_idx * stride_f + (size_t)k * M1 * Nt;
    double *re = wk->fft_re, *im = wk->fft_im;
    double hinv = 0.5 / Np;
    int j = 0;
    for (; j + 1 < Nt; j += 2) {
        memcpy(re, slice_Nt_Np + (size_t)j * Np, Np * sizeof(double));
        memcpy(im, slice_Nt_Np + (size_t)(j + 1) * Np, Np * sizeof(double));
        fft_exec(g->fft, re, im, +1);
        fr[j] = re[0] * (1.0 / Np); fi[j] = 0.0;
        fr[j + 1] = im[0] * (1.0 / Np); fi[j + 1] = 0.0;
        for (int m = mstep; m < M1; m += mstep) {
            double zr1 = re[m], zi1 = im[m];
            double zr2 = re[Np - m], zi2 = im[Np - m];
            fr[m * Nt + j]     = (zr1 + zr2) * hinv;
            fi[m * Nt + j]     = (zi1 - zi2) * hinv;
            fr[m * Nt + j + 1] = (zi1 + zi2) * hinv;
            fi[m * Nt + j + 1] = (zr2 - zr1) * hinv;
        }
    }
    if (j < Nt) {
        memcpy(re, slice_Nt_Np + (size_t)j * Np, Np * sizeof(double));
        memset(im, 0, Np * sizeof(double));
        fft_exec(g->fft, re, im, +1);
        fr[j] = re[0] * (1.0 / Np); fi[j] = 0.0;
        for (int m = mstep; m < M1; m += mstep) {
            fr[m * Nt + j] = re[m] * (1.0 / Np);
            fi[m * Nt + j] = im[m] * (1.0 / Np);
        }
    }
}

/* ---------- Pulse Envelope ---------- */
static double pulse_envelope(const Config *cfg, double t, double dur) {
    if (dur <= 0.0) return 0.0;
    double dt = t - cfg->pulse_t0;
    if (cfg->pulse_shape == 0) { /* tophat (smooth edges width 0.02*dur) */
        double w = 0.02 * dur;
        if (dt < -5.0 * w || dt > dur + 5.0 * w) return 0.0;
        return 0.5 * (tanh(dt / w) - tanh((dt - dur) / w));
    } else if (cfg->pulse_shape == 1) { /* Gaussian centered at t0 + dur/2, sigma = dur/2 */
        double u = (dt - 0.5 * dur) / (0.5 * dur);
        return (fabs(u) > 6.0) ? 0.0 : exp(-0.5 * u * u);
    } else if (cfg->pulse_shape == 2) { /* Fast onset + exponential decay with timescale dur */
        if (dt < 0.0) return 0.0;
        double rise = 1.0 - exp(-dt / (0.05 * dur));
        return rise * exp(-dt / dur);
    } else { /* smooth step on at t0 */
        double w = (dur > 0.0) ? 0.05 * dur : 1e-3;
        return 0.5 * (1.0 + tanh(dt / w));
    }
}

/* ---------- Compute Explicit RHS for all Equations ---------- */
static void compute_rhs(const Grid *g, State *st, Work *wk, double t,
                        double complex *rZ, double complex *rP,
                        double complex *rG, double complex *rH,
                        double complex *rT, double complex *rC) {
    int Nr = g->Nr, Nt = g->Ntheta, Np = g->Nphi, nlm = g->nlm;
    size_t sz = (size_t)nlm * Nr;
    int has_C = g->cfg.enable_comp;
    int nV = has_C ? 18 : 15;
    int nF = has_C ? 8 : 7;
    double inv_Pm = 1.0 / g->cfg.Pm;
    double E = g->cfg.E;
    double Ra = g->cfg.Ra, RaC = g->cfg.RaC;
    double inv_ro = 1.0 / g->r_o;
    int has_B = 0;
    /* Check if B is nonzero (skips Lorentz + induction slightly? No, check fast norm) */
    for (size_t i = 0; i < sz; i += 7) {
        if (fabs(creal(st->G[i])) + fabs(cimag(st->G[i])) + fabs(creal(st->H[i])) + fabs(cimag(st->H[i])) > 1e-30) {
            has_B = 1; break;
        }
    }

    /* 1. Radial derivatives and auxiliary scalars */
    radial_deriv_all(g, st->W, wk->dW);
    radial_deriv_all(g, st->Z, wk->dZ);
    radial_deriv_all(g, st->T, wk->dT);
    if (has_C) radial_deriv_all(g, st->C, wk->dC);
    if (has_B) {
        radial_deriv_all(g, st->G, wk->dG);
        radial_deriv_all(g, st->H, wk->dH);
    }
    for (int lm = 0; lm < nlm; lm++) {
        int l = g->l_of[lm];
        size_t base = (size_t)lm * Nr;
        double complex *W_ = st->W + base, *dW_ = wk->dW + base, *SW_ = wk->SW + base;
        double complex *P_ = st->P + base, *ZW_ = wk->ZW + base;
        for (int k = 0; k < Nr; k++) {
            SW_[k] = dW_[k] + g->inv_r[k] * W_[k];
            ZW_[k] = -P_[k]; /* curl(u) toroidal = -Dl W = -P */
        }
        if (has_B) {
            double complex *G_ = st->G + base, *dG_ = wk->dG + base, *SG_ = wk->SG + base;
            for (int k = 0; k < Nr; k++) SG_[k] = dG_[k] + g->inv_r[k] * G_[k];
            apply_Dl_mode(g, l, G_, wk->HG + base, dG_);
            for (int k = 0; k < Nr; k++) wk->HG[base + k] = -wk->HG[base + k];
        }
    }

    /* 2. Synthesize u(0..2), omega(3..5), B(6..8), J(9..11), gradT(12..14), [gradC(15..17)] */
    vsh_synth(g, wk, st->W, wk->SW, st->Z, 0, 1, 2);
    /* curl(u) has poloidal=Z (S_omega = Z'+Z/r) and toroidal=-P */
    double complex *SZ = calloc(sz, sizeof(double complex));
    double complex *SH = has_B ? malloc(sz * sizeof(double complex)) : NULL;
    for (int lm = 0; lm < nlm; lm++) {
        size_t base = (size_t)lm * Nr;
        for (int k = 0; k < Nr; k++) SZ[base + k] = wk->dZ[base + k] + g->inv_r[k] * st->Z[base + k];
        if (has_B) for (int k = 0; k < Nr; k++) SH[base + k] = wk->dH[base + k] + g->inv_r[k] * st->H[base + k];
    }
    vsh_synth(g, wk, st->Z, SZ, wk->ZW, 3, 4, 5);
    if (has_B) {
        vsh_synth(g, wk, st->G, wk->SG, st->H, 6, 7, 8);
        vsh_synth(g, wk, st->H, SH, wk->HG, 9, 10, 11);
    }
    grad_synth(g, wk, st->T, wk->dT, 12, 13, 14);
    if (has_C) grad_synth(g, wk, st->C, wk->dC, 15, 16, 17);
    free(SZ); free(SH);

    /* 3. Pointwise products in physical space, one radial slice k at a time */
    size_t sp = (size_t)Nt * Np;
    double *Fbuf = malloc((size_t)nF * sp * sizeof(double));
    double *costh = g->z, *sinth = g->sint;

    for (int k = 0; k < Nr; k++) {
        fou_to_phys_slice(g, wk, nV, k); /* fast paired */
        const double *ur = wk->phys + 0 * sp, *ut = wk->phys + 1 * sp, *up = wk->phys + 2 * sp;
        const double *wr = wk->phys + 3 * sp, *wt = wk->phys + 4 * sp, *wp = wk->phys + 5 * sp;
        const double *br = wk->phys + 6 * sp, *bt = wk->phys + 7 * sp, *bp = wk->phys + 8 * sp;
        const double *jr = wk->phys + 9 * sp, *jt = wk->phys + 10 * sp, *jp = wk->phys + 11 * sp;
        const double *tr = wk->phys + 12 * sp, *tt = wk->phys + 13 * sp, *tp = wk->phys + 14 * sp;
        const double *cr = has_C ? wk->phys + 15 * sp : NULL;
        const double *ct = has_C ? wk->phys + 16 * sp : NULL;
        const double *cp = has_C ? wk->phys + 17 * sp : NULL;

        double *Fur = Fbuf + 0 * sp, *Fut = Fbuf + 1 * sp, *Fup = Fbuf + 2 * sp;
        double *Eir = Fbuf + 3 * sp, *Eit = Fbuf + 4 * sp, *Eip = Fbuf + 5 * sp;
        double *AT  = Fbuf + 6 * sp;
        double *AC  = has_C ? Fbuf + 7 * sp : NULL;
        double dC0 = g->dC0dr[k];
        double dC0C = g->dC0dr_C[k];

        for (int j = 0; j < Nt; j++) {
            double cth = costh[j], sth = sinth[j];
            size_t row = (size_t)j * Np;
            for (int n = 0; n < Np; n++) {
                size_t p = row + n;
                double u1 = ur[p], u2 = ut[p], u3 = up[p];
                double w1 = wr[p], w2 = wt[p], w3 = wp[p];
                /* Fu = E*(u x omega) - 2*(zhat x u) + (1/Pm)*(J x B) */
                double uxwr = u2 * w3 - u3 * w2;
                double uxwt = u3 * w1 - u1 * w3;
                double uxwp = u1 * w2 - u2 * w1;
                double f1 = E * uxwr + 2.0 * sth * u3; /* -2*(-sth*u3) */
                double f2 = E * uxwt + 2.0 * cth * u3; /* -2*(-cth*u3) */
                double f3 = E * uxwp - 2.0 * (cth * u2 + sth * u1);
                if (has_B) {
                    double b1 = br[p], b2 = bt[p], b3 = bp[p];
                    double j1 = jr[p], j2 = jt[p], j3 = jp[p];
                    f1 += inv_Pm * (j2 * b3 - j3 * b2);
                    f2 += inv_Pm * (j3 * b1 - j1 * b3);
                    f3 += inv_Pm * (j1 * b2 - j2 * b1);
                    Eir[p] = u2 * b3 - u3 * b2;
                    Eit[p] = u3 * b1 - u1 * b3;
                    Eip[p] = u1 * b2 - u2 * b1;
                } else {
                    Eir[p] = 0.0; Eit[p] = 0.0; Eip[p] = 0.0;
                }
                Fur[p] = f1; Fut[p] = f2; Fup[p] = f3;
                /* -u . grad T - u_r * dC0/dr */
                AT[p] = -(u1 * tr[p] + u2 * tt[p] + u3 * tp[p]) - u1 * dC0;
                if (has_C) AC[p] = -(u1 * cr[p] + u2 * ct[p] + u3 * cp[p]) - u1 * dC0C;
            }
        }
        for (int f = 0; f < 3; f++) phys_to_fou_slice(g, wk, f, Fbuf + f * sp, k);
        if (has_B) for (int f = 3; f < 6; f++) phys_to_fou_slice(g, wk, f, Fbuf + f * sp, k);
        phys_to_fou_slice(g, wk, 6, AT, k);
        if (has_C) phys_to_fou_slice(g, wk, 7, AC, k);
    }
    free(Fbuf);

    /* 4. Spectral projection */
    double complex *fr = calloc(sz, sizeof(double complex));
    double complex *fD = calloc(sz, sizeof(double complex));
    double complex *rfD = calloc(sz, sizeof(double complex));
    double complex *drfD = calloc(sz, sizeof(double complex));

    vec_analyze(g, wk, 0, 1, 2, fr, rZ, fD);
    for (int lm = 0; lm < nlm; lm++) {
        size_t base = (size_t)lm * Nr;
        for (int k = 0; k < Nr; k++) rfD[base + k] = g->r[k] * fD[base + k];
    }
    radial_deriv_all(g, rfD, drfD);

    /* Pulse volumetric heating if pulse_mode==1 */
    double env = (g->cfg.pulse_amp != 0.0) ? pulse_envelope(&g->cfg, t, g->cfg.pulse_dur) : 0.0;
    double envC = (has_C && g->cfg.pulse_ampC != 0.0) ? pulse_envelope(&g->cfg, t, g->cfg.pulse_durC) : 0.0;
    double s00 = sqrt(4.0 * M_PI); /* integral of 1 over sphere in orthonormal Y_0^0 = 1/sqrt(4pi)?
       Wait: our Plm[0][0] = 1/sqrt(2), FFT c_0 = 1 -> constant 1 projects to sqrt(2)! */
    (void)s00;
    double y00_val = sqrt(2.0);

    for (int lm = 0; lm < nlm; lm++) {
        int l = g->l_of[lm];
        double ill1 = g->inv_l_l1[l];
        size_t base = (size_t)lm * Nr;
        if (l == 0) {
            for (int k = 0; k < Nr; k++) { rZ[base + k] = 0.0; rP[base + k] = 0.0; }
            continue;
        }
        for (int k = 0; k < Nr; k++) {
            rZ[base + k] *= ill1;
            /* Recall fr = (r*Fu_r)_lm, so L^2(Fu_r)/r = l(l+1)*fr / r^2 */
            double complex qP = g->l_l1[l] * g->inv_r2[k] * fr[base + k] + g->inv_r[k] * drfD[base + k];
            double complex buoy = -Ra * inv_ro * st->T[base + k];
            if (has_C) buoy -= RaC * inv_ro * st->C[base + k];
            rP[base + k] = -ill1 * qP + buoy;
        }
    }

    if (has_B) {
        vec_analyze(g, wk, 3, 4, 5, fr, rG, fD);
        for (int lm = 0; lm < nlm; lm++) {
            size_t base = (size_t)lm * Nr;
            for (int k = 0; k < Nr; k++) rfD[base + k] = g->r[k] * fD[base + k];
        }
        radial_deriv_all(g, rfD, drfD);
        for (int lm = 0; lm < nlm; lm++) {
            int l = g->l_of[lm];
            double ill1 = g->inv_l_l1[l];
            size_t base = (size_t)lm * Nr;
            if (l == 0) {
                for (int k = 0; k < Nr; k++) { rG[base + k] = 0.0; rH[base + k] = 0.0; }
                continue;
            }
            for (int k = 0; k < Nr; k++) {
                rG[base + k] *= ill1;
                double complex qH = g->l_l1[l] * g->inv_r2[k] * fr[base + k] + g->inv_r[k] * drfD[base + k];
                rH[base + k] = ill1 * qH;
            }
        }
    } else {
        memset(rG, 0, sz * sizeof(double complex));
        memset(rH, 0, sz * sizeof(double complex));
    }

    scalar_analyze(g, wk, 6, rT);
    if (has_C) scalar_analyze(g, wk, 7, rC);

    /* Add volumetric source Q_vol (l=0) and optional volumetric pulse near ICB */
    for (int k = 0; k < Nr; k++) {
        double qadd = g->Q_vol[k] + g->cfg.T_source_amp;
        if (g->cfg.pulse_mode == 1 && env != 0.0) {
            double xf = g->r[k] - g->r_i;
            double rw = (g->cfg.pulse_rwidth > 0.0) ? g->cfg.pulse_rwidth : 0.15;
            qadd += g->cfg.pulse_amp * env * exp(-0.5 * (xf / rw) * (xf / rw));
        }
        rT[k] += y00_val * qadd;
        if (has_C && g->cfg.pulse_mode == 1 && envC != 0.0) {
            double xf = g->r[k] - g->r_i;
            double rw = (g->cfg.pulse_rwidth > 0.0) ? g->cfg.pulse_rwidth : 0.15;
            rC[k] += y00_val * g->cfg.pulse_ampC * envC * exp(-0.5 * (xf / rw) * (xf / rw));
        }
    }

    /* Enforce optional m-symmetry (e.g. m_sym=4 for benchmark debugging, 1=full 3D) */
    if (g->cfg.m_sym > 1) {
        for (int lm = 0; lm < nlm; lm++) {
            if (g->m_of[lm] % g->cfg.m_sym != 0) {
                memset(rZ + (size_t)lm * Nr, 0, Nr * sizeof(double complex));
                memset(rP + (size_t)lm * Nr, 0, Nr * sizeof(double complex));
                memset(rG + (size_t)lm * Nr, 0, Nr * sizeof(double complex));
                memset(rH + (size_t)lm * Nr, 0, Nr * sizeof(double complex));
                memset(rT + (size_t)lm * Nr, 0, Nr * sizeof(double complex));
                if (has_C) memset(rC + (size_t)lm * Nr, 0, Nr * sizeof(double complex));
            }
        }
    }

    free(fr); free(fD); free(rfD); free(drfD);
}

/* ---------- Solve Helper for one scalar BDF equation ---------- */
static void solve_scalar_bdf(const Grid *g, int s, const double *lu_base, const int *piv_base,
                             const double complex *y0, const double complex *y1, const double complex *y2,
                             const double complex *n0, const double complex *n1, const double complex *n2,
                             double rhs_scale, int l_start, double bc_ro_l0, double bc_ri_l0,
                             double complex *out) {
    int Nr = g->Nr, nlm = g->nlm, one = 1, info = 0;
    double dt = g->cfg.dt, inv_dt = 1.0 / dt;
    double br[Nr], bi[Nr];
    for (int lm = 0; lm < nlm; lm++) {
        int l = g->l_of[lm];
        size_t base = (size_t)lm * Nr;
        if (l < l_start) {
            memset(out + base, 0, Nr * sizeof(double complex));
            continue;
        }
        int is_real = (g->m_of[lm] == 0);
        for (int k = 0; k < Nr; k++) {
            double complex bhist, nextr;
            if (s == 0) {
                bhist = y0[base + k] * inv_dt;
                nextr = n0[base + k];
            } else if (s == 1) {
                bhist = (2.0 * y0[base + k] - 0.5 * y1[base + k]) * inv_dt;
                nextr = 2.0 * n0[base + k] - n1[base + k];
            } else {
                bhist = (3.0 * y0[base + k] - 1.5 * y1[base + k] + (1.0 / 3.0) * y2[base + k]) * inv_dt;
                nextr = 3.0 * n0[base + k] - 3.0 * n1[base + k] + n2[base + k];
            }
            double complex rhs = bhist + rhs_scale * nextr;
            br[k] = creal(rhs);
            bi[k] = is_real ? 0.0 : cimag(rhs);
        }
        /* Homogeneous BCs except optional l=0 T/C boundary */
        br[0] = (l == 0) ? bc_ro_l0 : 0.0; bi[0] = 0.0;
        br[Nr - 1] = (l == 0) ? bc_ri_l0 : 0.0; bi[Nr - 1] = 0.0;
        const double *LU = lu_base + (size_t)l * Nr * Nr;
        const int *piv = piv_base + l * Nr;
        dgetrs_("N", &Nr, &one, LU, &Nr, piv, br, &Nr, &info);
        if (!is_real) dgetrs_("N", &Nr, &one, LU, &Nr, piv, bi, &Nr, &info);
        for (int k = 0; k < Nr; k++) out[base + k] = br[k] + I * bi[k];
    }
}

/* ---------- Solve Coupled Poloidal (W, P) ---------- */
static void solve_WP_bdf(const Grid *g, int s,
                         const double complex *p0, const double complex *p1, const double complex *p2,
                         const double complex *n0, const double complex *n1, const double complex *n2,
                         double complex *W_out, double complex *P_out) {
    int Nr = g->Nr, N2 = 2 * Nr, nlm = g->nlm, one = 1, info = 0;
    double dt = g->cfg.dt, inv_dt = 1.0 / dt, inv_E = 1.0 / g->cfg.E;
    double br[N2], bi[N2];
    for (int lm = 0; lm < nlm; lm++) {
        int l = g->l_of[lm];
        size_t base = (size_t)lm * Nr;
        if (l < 1) {
            memset(W_out + base, 0, Nr * sizeof(double complex));
            memset(P_out + base, 0, Nr * sizeof(double complex));
            continue;
        }
        int is_real = (g->m_of[lm] == 0);
        memset(br, 0, N2 * sizeof(double));
        memset(bi, 0, N2 * sizeof(double));
        for (int k = 1; k < Nr - 1; k++) {
            double complex bhist, nextr;
            if (s == 0) {
                bhist = p0[base + k] * inv_dt;
                nextr = n0[base + k];
            } else if (s == 1) {
                bhist = (2.0 * p0[base + k] - 0.5 * p1[base + k]) * inv_dt;
                nextr = 2.0 * n0[base + k] - n1[base + k];
            } else {
                bhist = (3.0 * p0[base + k] - 1.5 * p1[base + k] + (1.0 / 3.0) * p2[base + k]) * inv_dt;
                nextr = 3.0 * n0[base + k] - 3.0 * n1[base + k] + n2[base + k];
            }
            double complex rhs = bhist + inv_E * nextr;
            br[k] = creal(rhs);
            bi[k] = is_real ? 0.0 : cimag(rhs);
        }
        const double *LU = g->lu_WP[s] + (size_t)l * N2 * N2;
        const int *piv = g->piv_WP[s] + l * N2;
        dgetrs_("N", &N2, &one, LU, &N2, piv, br, &N2, &info);
        if (!is_real) dgetrs_("N", &N2, &one, LU, &N2, piv, bi, &N2, &info);
        for (int k = 0; k < Nr; k++) {
            W_out[base + k] = br[k] + I * bi[k];
            P_out[base + k] = br[Nr + k] + I * bi[Nr + k];
        }
    }
}

/* ---------- One BDF3/EXT3 Timestep ---------- */
static void step_forward(const Grid *g, State *st, Work *wk) {
    int nlm = g->nlm, Nr = g->Nr;
    size_t sz = (size_t)nlm * Nr;
    int s = (st->step == 0) ? 0 : ((st->step == 1) ? 1 : 2);
    int slot0 = st->step % 3;
    int slot1 = (st->step + 2) % 3;
    int slot2 = (st->step + 1) % 3;
    int has_C = g->cfg.enable_comp;

    /* Compute explicit RHS at current state (t) */
    compute_rhs(g, st, wk, st->t,
                st->rhs_Z[slot0], st->rhs_P[slot0],
                st->rhs_G[slot0], st->rhs_H[slot0],
                st->rhs_T[slot0], has_C ? st->rhs_C[slot0] : NULL);

    /* Allocate temps for new fields */
    double complex *Znew = malloc(sz * sizeof(double complex));
    double complex *Wnew = malloc(sz * sizeof(double complex));
    double complex *Pnew = malloc(sz * sizeof(double complex));
    double complex *Gnew = malloc(sz * sizeof(double complex));
    double complex *Hnew = malloc(sz * sizeof(double complex));
    double complex *Tnew = malloc(sz * sizeof(double complex));
    double complex *Cnew = has_C ? malloc(sz * sizeof(double complex)) : NULL;

    double t_next = st->t + g->cfg.dt;
    double env = (g->cfg.pulse_amp != 0.0) ? pulse_envelope(&g->cfg, t_next, g->cfg.pulse_dur) : 0.0;
    double envC = (has_C && g->cfg.pulse_ampC != 0.0) ? pulse_envelope(&g->cfg, t_next, g->cfg.pulse_durC) : 0.0;

    double y00 = sqrt(2.0);
    double bc_T_ro = 0.0, bc_T_ri = 0.0;
    if (!g->cfg.pure_codensity) {
        if (g->cfg.temp_bc == 0) {
            double Ti = 1.0;
            if ((g->cfg.pulse_mode == 0 || g->cfg.pulse_mode == 2) && env != 0.0) {
                Ti += g->cfg.pulse_amp * env;
            }
            bc_T_ri = y00 * Ti;
            bc_T_ro = 0.0;
        } else {
            double qi = g->cfg.q_i_base;
            if ((g->cfg.pulse_mode == 0 || g->cfg.pulse_mode == 2) && env != 0.0) {
                qi += g->cfg.pulse_amp * env;
            }
            bc_T_ri = y00 * (-qi);
            bc_T_ro = g->cfg.fixed_flux_zero_outer ? 0.0 : y00 * (-qi * (g->r_i * g->r_i) / (g->r_o * g->r_o));
        }
    }

    double bc_C_ro = 0.0, bc_C_ri = 0.0;
    if (has_C) {
        if (g->cfg.comp_bc == 0) {
            double Ci = 1.0;
            if (g->cfg.pulse_mode == 2 && envC != 0.0) Ci += g->cfg.pulse_ampC * envC;
            bc_C_ri = y00 * Ci;
        } else {
            double qiC = g->cfg.q_iC_base;
            if ((g->cfg.pulse_mode == 0 || g->cfg.pulse_mode == 2) && envC != 0.0) {
                qiC += g->cfg.pulse_ampC * envC;
            }
            bc_C_ri = y00 * (-qiC);
        }
    }

    solve_scalar_bdf(g, s, g->lu_Z[s], g->piv_Z[s],
                     st->Z, st->hist_Z[0], st->hist_Z[1],
                     st->rhs_Z[slot0], st->rhs_Z[slot1], st->rhs_Z[slot2],
                     1.0 / g->cfg.E, 1, 0.0, 0.0, Znew);
    solve_WP_bdf(g, s,
                 st->P, st->hist_P[0], st->hist_P[1],
                 st->rhs_P[slot0], st->rhs_P[slot1], st->rhs_P[slot2],
                 Wnew, Pnew);
    solve_scalar_bdf(g, s, g->lu_G[s], g->piv_G[s],
                     st->G, st->hist_G[0], st->hist_G[1],
                     st->rhs_G[slot0], st->rhs_G[slot1], st->rhs_G[slot2],
                     1.0, 1, 0.0, 0.0, Gnew);
    solve_scalar_bdf(g, s, g->lu_H[s], g->piv_H[s],
                     st->H, st->hist_H[0], st->hist_H[1],
                     st->rhs_H[slot0], st->rhs_H[slot1], st->rhs_H[slot2],
                     1.0, 1, 0.0, 0.0, Hnew);
    solve_scalar_bdf(g, s, g->lu_T[s], g->piv_T[s],
                     st->T, st->hist_T[0], st->hist_T[1],
                     st->rhs_T[slot0], st->rhs_T[slot1], st->rhs_T[slot2],
                     1.0, 0, bc_T_ro, bc_T_ri, Tnew);
    if (has_C) {
        solve_scalar_bdf(g, s, g->lu_C[s], g->piv_C[s],
                         st->C, st->hist_C[0], st->hist_C[1],
                         st->rhs_C[slot0], st->rhs_C[slot1], st->rhs_C[slot2],
                         1.0, 0, bc_C_ro, bc_C_ri, Cnew);
    }

    /* Shift history */
    memcpy(st->hist_Z[1], st->hist_Z[0], sz * sizeof(double complex));
    memcpy(st->hist_P[1], st->hist_P[0], sz * sizeof(double complex));
    memcpy(st->hist_G[1], st->hist_G[0], sz * sizeof(double complex));
    memcpy(st->hist_H[1], st->hist_H[0], sz * sizeof(double complex));
    memcpy(st->hist_T[1], st->hist_T[0], sz * sizeof(double complex));
    memcpy(st->hist_Z[0], st->Z, sz * sizeof(double complex));
    memcpy(st->hist_P[0], st->P, sz * sizeof(double complex));
    memcpy(st->hist_G[0], st->G, sz * sizeof(double complex));
    memcpy(st->hist_H[0], st->H, sz * sizeof(double complex));
    memcpy(st->hist_T[0], st->T, sz * sizeof(double complex));
    memcpy(st->Z, Znew, sz * sizeof(double complex));
    memcpy(st->W, Wnew, sz * sizeof(double complex));
    memcpy(st->P, Pnew, sz * sizeof(double complex));
    memcpy(st->G, Gnew, sz * sizeof(double complex));
    memcpy(st->H, Hnew, sz * sizeof(double complex));
    memcpy(st->T, Tnew, sz * sizeof(double complex));
    if (has_C) {
        memcpy(st->hist_C[1], st->hist_C[0], sz * sizeof(double complex));
        memcpy(st->hist_C[0], st->C, sz * sizeof(double complex));
        memcpy(st->C, Cnew, sz * sizeof(double complex));
    }
    free(Znew); free(Wnew); free(Pnew); free(Gnew); free(Hnew); free(Tnew); free(Cnew);
    st->step++;
    st->t = t_next;
}

/* ---------- Diagnostics ---------- */
typedef struct {
    double Ekin, Ekin_pol, Ekin_tor;
    double Emag, Emag_pol, Emag_tor;
    double Re, Rm, Rol, M_ratio, l_bar_u;
    double fdip_cmb, fdip_ax_cmb, fdip_l12, fdip_surf_e, fdip_surf_m;
    double g10_cmb, tilt_deg;
    double P2_P1_cmb, P3_P1_cmb, P2_P1_surf_e, P3_P1_surf_e, P2_P1_surf_m, P3_P1_surf_m;
    double Nu_i, Nu_o;
    double phi_m4; /* phase of W(l=4,m=4) at mid-shell */
    double bc_err_max;
    double T_mid_max;
} Diag;

static void compute_diag(const Grid *g, const State *st, Diag *d, FILE *shell_fp) {
    memset(d, 0, sizeof(Diag));
    int Nr = g->Nr, Lmax = g->Lmax;
    double inv_V = 1.0 / g->vol_shell;
    double mag_fac = 1.0 / (g->cfg.E * g->cfg.Pm);
    double *Ek_l = calloc(Lmax + 1, sizeof(double));
    double *Em_l = calloc(Lmax + 1, sizeof(double));
    double *dr_buf_r = malloc(Nr * sizeof(double));
    double *dr_buf_i = malloc(Nr * sizeof(double));

    for (int lm = 0; lm < g->nlm; lm++) {
        int l = g->l_of[lm], m = g->m_of[lm];
        if (l == 0) continue;
        double alpha = (m == 0) ? 1.0 : 2.0;
        double ll1 = g->l_l1[l];
        size_t base = (size_t)lm * Nr;

        /* Kinetic */
        double sum_p = 0.0, sum_t = 0.0;
        for (int i = 0; i < Nr; i++) {
            double sr = 0, si = 0;
            const double *row = g->Dr + i * Nr;
            for (int j = 0; j < Nr; j++) {
                double complex w = st->W[base + j];
                sr += row[j] * (g->r[j] * creal(w));
                si += row[j] * (g->r[j] * cimag(w));
            }
            double w2 = creal(st->W[base + i]) * creal(st->W[base + i]) + cimag(st->W[base + i]) * cimag(st->W[base + i]);
            double z2 = creal(st->Z[base + i]) * creal(st->Z[base + i]) + cimag(st->Z[base + i]) * cimag(st->Z[base + i]);
            double dw2 = sr * sr + si * si;
            sum_p += g->wr[i] * (ll1 * w2 + dw2);
            sum_t += g->wr[i] * (g->r[i] * g->r[i] * z2);
        }
        double ekp = 0.5 * inv_V * (2.0 * M_PI * alpha * ll1) * sum_p;
        double ekt = 0.5 * inv_V * (2.0 * M_PI * alpha * ll1) * sum_t;
        d->Ekin_pol += ekp;
        d->Ekin_tor += ekt;
        Ek_l[l] += ekp + ekt;

        /* Magnetic */
        double sump_m = 0.0, sumt_m = 0.0;
        for (int i = 0; i < Nr; i++) {
            double sr = 0, si = 0;
            const double *row = g->Dr + i * Nr;
            for (int j = 0; j < Nr; j++) {
                double complex gv = st->G[base + j];
                sr += row[j] * (g->r[j] * creal(gv));
                si += row[j] * (g->r[j] * cimag(gv));
            }
            double g2 = creal(st->G[base + i]) * creal(st->G[base + i]) + cimag(st->G[base + i]) * cimag(st->G[base + i]);
            double h2 = creal(st->H[base + i]) * creal(st->H[base + i]) + cimag(st->H[base + i]) * cimag(st->H[base + i]);
            double dg2 = sr * sr + si * si;
            sump_m += g->wr[i] * (ll1 * g2 + dg2);
            sumt_m += g->wr[i] * (g->r[i] * g->r[i] * h2);
        }
        double emp = 0.5 * inv_V * mag_fac * (2.0 * M_PI * alpha * ll1) * sump_m;
        double emt = 0.5 * inv_V * mag_fac * (2.0 * M_PI * alpha * ll1) * sumt_m;
        d->Emag_pol += emp;
        d->Emag_tor += emt;
        Em_l[l] += emp + emt;
    }
    free(dr_buf_r); free(dr_buf_i);

    d->Ekin = d->Ekin_pol + d->Ekin_tor;
    d->Emag = d->Emag_pol + d->Emag_tor;
    d->Re = sqrt(2.0 * d->Ekin);
    d->Rm = d->Re * g->cfg.Pm;
    d->M_ratio = (d->Ekin > 1e-30) ? (d->Emag / d->Ekin) : 0.0;
    double lnum = 0.0;
    for (int l = 1; l <= Lmax; l++) lnum += l * Ek_l[l];
    d->l_bar_u = (d->Ekin > 1e-30) ? (lnum / d->Ekin) : 0.0;
    d->Rol = (d->l_bar_u / M_PI) * d->Re * g->cfg.E;

    /* Lowes spectrum at CMB (r_o), Earth surface, and Mercury surface */
    double *P_cmb = calloc(Lmax + 1, sizeof(double));
    double *P_se  = calloc(Lmax + 1, sizeof(double));
    double *P_sm  = calloc(Lmax + 1, sizeof(double));
    double fe = g->cfg.r_surf_earth_ratio;
    double fm = g->cfg.r_surf_merc_ratio;
    double P10_cmb = 0.0, P11_cmb = 0.0;
    for (int l = 1; l <= Lmax; l++) {
        double pbr2 = 0.0;
        for (int m = 0; m <= l && m <= g->Mmax; m++) {
            int lm = idx_lm(g, m, l);
            double complex gv = st->G[(size_t)lm * Nr + 0]; /* k=0 is r_o */
            double br_lm = g->l_l1[l] * g->inv_r[0] * cabs(gv);
            double alpha = (m == 0) ? 1.0 : 2.0;
            double term = 0.5 * alpha * br_lm * br_lm;
            pbr2 += term;
            if (l == 1 && m == 0) {
                P10_cmb = ((2.0 * l + 1.0) / (l + 1.0)) * term;
                d->g10_cmb = g->l_l1[1] * g->inv_r[0] * creal(gv) / sqrt(2.0); /* signed axial dipole */
            }
            if (l == 1 && m == 1) P11_cmb = ((2.0 * l + 1.0) / (l + 1.0)) * term;
        }
        P_cmb[l] = ((2.0 * l + 1.0) / (l + 1.0)) * pbr2;
        P_se[l]  = P_cmb[l] * pow(fe, 2 * l + 4);
        P_sm[l]  = P_cmb[l] * pow(fm, 2 * l + 4);
    }
    double sum_cmb = 0, sum_l12 = 0, sum_se = 0, sum_sm = 0;
    for (int l = 1; l <= Lmax; l++) {
        sum_cmb += P_cmb[l];
        sum_se += P_se[l];
        sum_sm += P_sm[l];
        if (l <= 12) sum_l12 += P_cmb[l];
    }
    d->fdip_cmb = (sum_cmb > 1e-30) ? sqrt(P_cmb[1] / sum_cmb) : 0.0;
    d->fdip_ax_cmb = (sum_l12 > 1e-30) ? sqrt(P10_cmb / sum_l12) : 0.0;
    d->fdip_l12 = (sum_l12 > 1e-30) ? sqrt(P_cmb[1] / sum_l12) : 0.0;
    d->fdip_surf_e = (sum_se > 1e-30) ? sqrt(P_se[1] / sum_se) : 0.0;
    d->fdip_surf_m = (sum_sm > 1e-30) ? sqrt(P_sm[1] / sum_sm) : 0.0;
    d->P2_P1_cmb = (P_cmb[1] > 1e-30) ? (P_cmb[2] / P_cmb[1]) : 0.0;
    d->P3_P1_cmb = (P_cmb[1] > 1e-30) ? (P_cmb[3] / P_cmb[1]) : 0.0;
    d->P2_P1_surf_e = (P_se[1] > 1e-30) ? (P_se[2] / P_se[1]) : 0.0;
    d->P3_P1_surf_e = (P_se[1] > 1e-30) ? (P_se[3] / P_se[1]) : 0.0;
    d->P2_P1_surf_m = (P_sm[1] > 1e-30) ? (P_sm[2] / P_sm[1]) : 0.0;
    d->P3_P1_surf_m = (P_sm[1] > 1e-30) ? (P_sm[3] / P_sm[1]) : 0.0;
    d->tilt_deg = (P10_cmb > 1e-30 || P11_cmb > 1e-30) ? (180.0 / M_PI) * atan2(sqrt(P11_cmb), sqrt(P10_cmb)) : 0.0;

    /* Nusselt number (for fixT: ratio of dT/dr|_{l=0} to conductive dT_c/dr = -ri*ro/r^2) */
    double dT_ro = 0.0, dT_ri = 0.0;
    for (int j = 0; j < Nr; j++) {
        dT_ro += g->Dr[0 * Nr + j] * creal(st->T[j]) / sqrt(2.0);
        dT_ri += g->Dr[(Nr - 1) * Nr + j] * creal(st->T[j]) / sqrt(2.0);
    }
    d->Nu_o = dT_ro / (-g->r_i * g->r_o / (g->r_o * g->r_o));
    d->Nu_i = dT_ri / (-g->r_i * g->r_o / (g->r_i * g->r_i));

    /* Azimuthal drift phase of (l=4,m=4) W at mid-shell (for Christensen Case 0/1) */
    if (g->Lmax >= 4 && g->Mmax >= 4) {
        int lm44 = idx_lm(g, 4, 4);
        double complex w44 = st->W[(size_t)lm44 * Nr + Nr / 2];
        d->phi_m4 = atan2(cimag(w44), creal(w44));
    }

    /* Check BC residual on W, Z, H, G */
    double bce = 0.0;
    for (int lm = 0; lm < g->nlm; lm++) {
        int l = g->l_of[lm];
        if (l == 0) continue;
        size_t base = (size_t)lm * Nr;
        bce = fmax(bce, cabs(st->W[base]));
        bce = fmax(bce, cabs(st->W[base + Nr - 1]));
        bce = fmax(bce, cabs(st->H[base]));
        bce = fmax(bce, cabs(st->H[base + Nr - 1]));
    }
    d->bc_err_max = bce;

    /* Per-shell diagnostics for PC-006729 (multi-layer cores) */
    if (shell_fp && g->cfg.n_shells_diag > 0) {
        int ns = g->cfg.n_shells_diag;
        /* bounds: ri = b[0] < b[1] < ... < b[ns] = ro (normalized [0,1]) */
        fprintf(shell_fp, "%.6f", st->t);
        int lm10 = idx_lm(g, 0, 1);
        int lm20 = (g->Lmax >= 2) ? idx_lm(g, 0, 2) : -1;
        for (int sh = 0; sh < ns; sh++) {
            double x0 = g->cfg.shell_bounds[sh];
            double x1 = g->cfg.shell_bounds[sh + 1];
            double ek_s = 0.0, em_s = 0.0, emp_s = 0.0, emt_s = 0.0, vol_s = 0.0;
            double g10_s = 0.0, t20_s = 0.0, ur_rms2 = 0.0;
            for (int k = 0; k < Nr; k++) {
                double xf = g->r[k] - g->r_i;
                if (xf < x0 || xf > x1) continue;
                vol_s += 4.0 * M_PI * g->wr_vol[k];
                g10_s += g->wr_vol[k] * creal(st->G[(size_t)lm10 * Nr + k]);
                if (lm20 >= 0) t20_s += g->wr_vol[k] * creal(st->H[(size_t)lm20 * Nr + k]);
            }
            if (vol_s < 1e-12) vol_s = 1.0;
            double ds = x1 - x0;
            for (int lm = 0; lm < g->nlm; lm++) {
                int l = g->l_of[lm], m = g->m_of[lm];
                if (l == 0) continue;
                double alpha = (m == 0) ? 1.0 : 2.0;
                double ll1 = g->l_l1[l];
                size_t base = (size_t)lm * Nr;
                for (int k = 0; k < Nr; k++) {
                    double xf = g->r[k] - g->r_i;
                    if (xf < x0 || xf > x1) continue;
                    double dg_r = 0, dg_i = 0, dw_r = 0, dw_i = 0;
                    const double *row = g->Dr + k * Nr;
                    for (int j = 0; j < Nr; j++) {
                        dg_r += row[j] * (g->r[j] * creal(st->G[base + j]));
                        dg_i += row[j] * (g->r[j] * cimag(st->G[base + j]));
                        dw_r += row[j] * (g->r[j] * creal(st->W[base + j]));
                        dw_i += row[j] * (g->r[j] * cimag(st->W[base + j]));
                    }
                    double g2 = creal(st->G[base + k]) * creal(st->G[base + k]) + cimag(st->G[base + k]) * cimag(st->G[base + k]);
                    double h2 = creal(st->H[base + k]) * creal(st->H[base + k]) + cimag(st->H[base + k]) * cimag(st->H[base + k]);
                    double w2 = creal(st->W[base + k]) * creal(st->W[base + k]) + cimag(st->W[base + k]) * cimag(st->W[base + k]);
                    double z2 = creal(st->Z[base + k]) * creal(st->Z[base + k]) + cimag(st->Z[base + k]) * cimag(st->Z[base + k]);
                    double wk_ = 2.0 * M_PI * alpha * ll1 * g->wr[k];
                    ek_s += 0.5 * wk_ * (ll1 * w2 + dw_r * dw_r + dw_i * dw_i + g->r[k] * g->r[k] * z2);
                    double emp_ = 0.5 * mag_fac * wk_ * (ll1 * g2 + dg_r * dg_r + dg_i * dg_i);
                    double emt_ = 0.5 * mag_fac * wk_ * (g->r[k] * g->r[k] * h2);
                    emp_s += emp_; emt_s += emt_; em_s += emp_ + emt_;
                    ur_rms2 += wk_ * ll1 * w2; /* int u_r^2 dV */
                }
            }
            double ur_rms = sqrt(ur_rms2 / vol_s);
            double u_rms_s = sqrt(2.0 * ek_s / vol_s);
            double rm_local = u_rms_s * ds * g->cfg.Pm;
            double rm_r = ur_rms * ds * g->cfg.Pm;
            g10_s /= (vol_s / (4.0 * M_PI));
            t20_s /= (vol_s / (4.0 * M_PI));
            fprintf(shell_fp, ",%.6e,%.6e,%.6e,%.6e,%.5f,%.5f,%.6e,%.6e",
                    ek_s / vol_s, em_s / vol_s, emp_s / vol_s, emt_s / vol_s,
                    rm_local, rm_r, g10_s, t20_s);
        }
        fprintf(shell_fp, "\n");
        fflush(shell_fp);
    }

    free(Ek_l); free(Em_l); free(P_cmb); free(P_se); free(P_sm);
}

/* ---------- Binary Checkpoint Save/Load ---------- */
static void save_state(const Grid *g, const State *st, const char *path) {
    FILE *fp = fopen(path, "wb");
    if (!fp) { fprintf(stderr, "Cannot write %s\n", path); return; }
    int hdr[5] = {g->Lmax, g->Mmax, g->Nr, g->nlm, st->step};
    double thdr[2] = {st->t, g->cfg.eta};
    fwrite(hdr, sizeof(int), 5, fp);
    fwrite(thdr, sizeof(double), 2, fp);
    size_t sz = (size_t)g->nlm * g->Nr;
    fwrite(st->W, sizeof(double complex), sz, fp);
    fwrite(st->Z, sizeof(double complex), sz, fp);
    fwrite(st->P, sizeof(double complex), sz, fp);
    fwrite(st->G, sizeof(double complex), sz, fp);
    fwrite(st->H, sizeof(double complex), sz, fp);
    fwrite(st->T, sizeof(double complex), sz, fp);
    if (g->cfg.enable_comp) fwrite(st->C, sizeof(double complex), sz, fp);
    fclose(fp);
}

static void load_state(const Grid *g, State *st, const char *path) {
    FILE *fp = fopen(path, "rb");
    if (!fp) { fprintf(stderr, "Cannot open restart %s\n", path); exit(1); }
    int hdr[5]; double thdr[2];
    if (fread(hdr, sizeof(int), 5, fp) != 5 || fread(thdr, sizeof(double), 2, fp) != 2) {
        fprintf(stderr, "Bad restart header %s\n", path); exit(1);
    }
    int Lm_in = hdr[0], Mm_in = hdr[1], Nr_in = hdr[2];
    if (Nr_in != g->Nr) {
        fprintf(stderr, "Restart Nr mismatch: %d vs %d\n", Nr_in, g->Nr); exit(1);
    }
    int nlm_in = hdr[3];
    size_t sz_in = (size_t)nlm_in * Nr_in;
    double complex *buf = malloc(sz_in * sizeof(double complex));
    int has_C_in = g->cfg.enable_comp;
    /* Map modes (m, l) flexibly if Lmax/Mmax increased for convergence test! */
    int *m_start_in = malloc((Mm_in + 1) * sizeof(int));
    int off = 0;
    for (int m = 0; m <= Mm_in; m++) { m_start_in[m] = off; off += (Lm_in - m + 1); }
    double complex *targets[7] = {st->W, st->Z, st->P, st->G, st->H, st->T, st->C};
    int nf = has_C_in ? 7 : 6;
    for (int f = 0; f < nf; f++) {
        size_t nr = fread(buf, sizeof(double complex), sz_in, fp);
        if (nr != sz_in) {
            if (f == 6) break; /* allow loading non-comp restart into comp run! */
            fprintf(stderr, "Short restart read field %d\n", f); exit(1);
        }
        memset(targets[f], 0, (size_t)g->nlm * g->Nr * sizeof(double complex));
        for (int m = 0; m <= Mm_in && m <= g->Mmax; m++) {
            for (int l = m; l <= Lm_in && l <= g->Lmax; l++) {
                int lm_in = m_start_in[m] + (l - m);
                int lm_out = idx_lm(g, m, l);
                memcpy(targets[f] + (size_t)lm_out * g->Nr,
                       buf + (size_t)lm_in * Nr_in, g->Nr * sizeof(double complex));
            }
        }
    }
    free(buf); free(m_start_in);
    fclose(fp);
    st->t = 0.0;
    st->step = 0; /* restart BDF cleanly from loaded fields */
}

/* ---------- Initial Conditions ---------- */
static unsigned long rng_state = 123456789UL;
static double rand_uniform(void) {
    rng_state = rng_state * 6364136223846793005UL + 1442695040888963407UL;
    return ((rng_state >> 33) / (double)(1UL << 31)) - 0.5;
}

static void init_state(const Grid *g, State *st) {
    rng_state = (unsigned long)g->cfg.seed * 2654435761UL + 17UL;
    int Nr = g->Nr;
    double y00 = sqrt(2.0);
    if (g->cfg.init_mode == 3) {
        load_state(g, st, g->cfg.init_file);
        /* Optionally seed magnetic field if zero and requested */
        if (g->cfg.mag_init_l1 && g->cfg.amp_B0 > 0.0) {
            int lm10 = idx_lm(g, 0, 1);
            for (int k = 0; k < Nr; k++) {
                double x = 2.0 * g->r[k] - g->r_i - g->r_o;
                st->G[(size_t)lm10 * Nr + k] += g->cfg.amp_B0 * (5.0 / 8.0) * (1.0 - 0.2 * x * x) * g->r[k];
            }
        }
        if (g->cfg.perturb_T > 0.0) {
            for (int m = 1; m <= g->Mmax && m <= 7; m++) {
                for (int l = m; l <= g->Lmax && l <= 8; l++) {
                    int lm = idx_lm(g, m, l);
                    double rr = rand_uniform() * g->cfg.perturb_T / sqrt((double)l);
                    double ri = rand_uniform() * g->cfg.perturb_T / sqrt((double)l);
                    for (int k = 0; k < Nr; k++) {
                        double xf = g->r[k] - g->r_i;
                        st->T[(size_t)lm * Nr + k] += (rr + I * ri) * sin(M_PI * xf);
                    }
                }
            }
        }
        if (g->cfg.perturb_B > 0.0) {
            for (int m = 1; m <= g->Mmax && m <= 5; m++) {
                for (int l = m; l <= g->Lmax && l <= 6; l++) {
                    int lm = idx_lm(g, m, l);
                    double rr = rand_uniform() * g->cfg.perturb_B / sqrt((double)l);
                    double ri = rand_uniform() * g->cfg.perturb_B / sqrt((double)l);
                    for (int k = 0; k < Nr; k++) {
                        double xf = g->r[k] - g->r_i;
                        st->G[(size_t)lm * Nr + k] += (rr + I * ri) * (0.4 + 0.6 * sin(M_PI * xf));
                    }
                }
            }
        }
        return;
    }

    /* Base conductive temperature profile for fixed-T */
    if (!g->cfg.pure_codensity && g->cfg.temp_bc == 0) {
        for (int k = 0; k < Nr; k++) {
            double Tc = g->r_i * g->r_o / g->r[k] - g->r_i;
            st->T[k] = y00 * Tc;
        }
    }
    if (g->cfg.enable_comp && g->cfg.comp_bc == 0 && !g->cfg.pure_codensity) {
        for (int k = 0; k < Nr; k++) {
            double Cc = g->r_i * g->r_o / g->r[k] - g->r_i;
            st->C[k] = y00 * Cc;
        }
    }

    if (g->cfg.init_mode == 0 || g->cfg.init_mode == 1) {
        /* Christensen et al. (2001) Case 0 / Case 1 initial condition */
        int lm44 = idx_lm(g, 4, 4);
        double a = 0.1;
        /* In Christensen 2001: T += (210/sqrt(17920*pi)) * (1 - 3x^2 + 3x^4 - x^6) * sin^4(theta) * cos(4 phi).
           Our orthonormal Y_4^4 has P_4^4(z) = (3/4)*sqrt(35/2)*sin^4(theta) ~ 3.1375*sin^4(theta).
           In real+c.c., 2*Re(c * P_4^4 * e^{4iphi}) = 2*c*P_4^4*cos(4phi).
           So c = 0.1 / (2 * 0.31375)? Any modest m=4 amplitude converges to the exact same TW0/TW1! */
        for (int k = 0; k < Nr; k++) {
            double x = 2.0 * g->r[k] - g->r_i - g->r_o;
            double x2 = x * x;
            double prof = 1.0 - 3.0 * x2 + 3.0 * x2 * x2 - x2 * x2 * x2;
            st->T[(size_t)lm44 * Nr + k] = a * prof;
        }
        if (g->cfg.init_mode == 1) {
            /* Dipole seed (Christensen 2001 Case 1):
               B_r ~ (5/8)(-3r^3 + 4 r_o r^2 - r_i^4 / r) ... use simple insulating-compatible dipole + toroidal! */
            int lm10 = idx_lm(g, 0, 1);
            int lm20 = idx_lm(g, 0, 2);
            double amp = (g->cfg.amp_B0 > 0.0) ? g->cfg.amp_B0 : 2.0;
            for (int k = 0; k < Nr; k++) {
                double r = g->r[k], ri = g->r_i, ro = g->r_o;
                /* Poloidal dipole: exact insulating BCs require G'-G/r=0 at ri, G'+2G/r=0 at ro.
                   Use smooth polynomial matching those BCs, or simply sin-envelope inside! */
                double xf = r - ri;
                double senv = sin(M_PI * xf);
                st->G[(size_t)lm10 * Nr + k] = amp * (0.6 + 0.4 * senv * senv) * (r / ro) * (1.0 - 0.35 * xf * xf);
                st->H[(size_t)lm20 * Nr + k] = amp * 2.5 * sin(M_PI * xf) * (0.5 - xf);
            }
            /* Also add slight m=4 perturbation to B so it couples quickly */
            int lm54 = (g->Lmax >= 5) ? idx_lm(g, 4, 5) : -1;
            if (lm54 >= 0) {
                for (int k = 0; k < Nr; k++) {
                    double xf = g->r[k] - g->r_i;
                    st->G[(size_t)lm54 * Nr + k] = 0.05 * amp * sin(M_PI * xf);
                }
            }
        }
    } else {
        /* General 3D random temperature + dipole magnetic seed */
        double ampT = (g->cfg.amp_T0 > 0.0) ? g->cfg.amp_T0 : 0.05;
        for (int m = 1; m <= g->Mmax && m <= 8; m++) {
            if (g->cfg.m_sym > 1 && m % g->cfg.m_sym != 0) continue;
            for (int l = m; l <= g->Lmax && l <= 8; l++) {
                int lm = idx_lm(g, m, l);
                double rr = rand_uniform() * ampT / sqrt((double)l);
                double ri = rand_uniform() * ampT / sqrt((double)l);
                for (int k = 0; k < Nr; k++) {
                    double xf = g->r[k] - g->r_i;
                    st->T[(size_t)lm * Nr + k] = (rr + I * ri) * sin(M_PI * xf);
                }
            }
        }
        if (g->cfg.amp_B0 > 0.0) {
            int lm10 = idx_lm(g, 0, 1);
            int lm20 = (g->Lmax >= 2) ? idx_lm(g, 0, 2) : -1;
            double amp = g->cfg.amp_B0;
            for (int k = 0; k < Nr; k++) {
                double xf = g->r[k] - g->r_i;
                st->G[(size_t)lm10 * Nr + k] = amp * (0.6 + 0.4 * sin(M_PI * xf));
                if (lm20 >= 0) st->H[(size_t)lm20 * Nr + k] = amp * 2.0 * sin(M_PI * xf) * (0.5 - xf);
            }
            /* tiny non-axisymmetric magnetic seed to break symmetry */
            for (int m = 1; m <= 3 && m <= g->Mmax; m++) {
                int lm = idx_lm(g, m, m + 1);
                double rr = rand_uniform() * 0.1 * amp;
                double ri = rand_uniform() * 0.1 * amp;
                for (int k = 0; k < Nr; k++) {
                    double xf = g->r[k] - g->r_i;
                    st->G[(size_t)lm * Nr + k] = (rr + I * ri) * sin(M_PI * xf);
                }
            }
        }
    }
    /* Ensure P = Dl W (0 initially) */
}

/* ---------- Spherical Bessel Free-Decay Eigenvalue Helper (for selftest) ---------- */
static double sph_j0(double x) { return sin(x) / x; }
static double sph_y0(double x) { return -cos(x) / x; }
static double sph_j1(double x) { return sin(x) / (x * x) - cos(x) / x; }
static double sph_y1(double x) { return -cos(x) / (x * x) - sin(x) / x; }
static double sph_j2(double x) { return (3.0 / (x * x) - 1.0) * sin(x) / x - 3.0 * cos(x) / (x * x); }
static double sph_y2(double x) { return -(3.0 / (x * x) - 1.0) * cos(x) / x - 3.0 * sin(x) / (x * x); }
static double det_tor_l1(double k, double ri, double ro) {
    return sph_j1(k * ri) * sph_y1(k * ro) - sph_y1(k * ri) * sph_j1(k * ro);
}
static double det_pol_l1(double k, double ri, double ro) {
    return sph_j2(k * ri) * sph_y0(k * ro) - sph_y2(k * ri) * sph_j0(k * ro);
}

static int run_selftest(void) {
    printf("=== DYNAMO SOLVER SELFTEST ===\n");
    Config cfg = {0};
    cfg.Lmax = 20; cfg.Mmax = 20; cfg.Nr = 33; cfg.Ntheta = 32; cfg.Nphi = 64;
    cfg.eta = 0.35; cfg.E = 1e-3; cfg.Ra = 100.0; cfg.Pr = 1.0; cfg.Pm = 5.0;
    cfg.dt = 1e-4; cfg.vel_bc = 0; cfg.temp_bc = 0;
    Grid *g = grid_init(&cfg);
    Work *wk = work_alloc(g);
    int ok = 1;

    /* Test 1: Gauss-Legendre + Plm orthonormality */
    double err_orth = 0.0, err_ibp = 0.0;
    for (int m = 0; m <= 8; m++) {
        int nlen = g->m_len[m];
        for (int a = 0; a < nlen && a < 8; a++) {
            for (int b = 0; b < nlen && b < 8; b++) {
                double s1 = 0.0, s2 = 0.0;
                for (int j = 0; j < g->Ntheta; j++) {
                    double pa = g->Plm[m][j * nlen + a], pb = g->Plm[m][j * nlen + b];
                    double dpa = g->dPlm[m][j * nlen + a], dpb = g->dPlm[m][j * nlen + b];
                    s1 += g->wt[j] * pa * pb;
                    s2 += g->wt[j] * (dpa * dpb + m * m * g->inv_sint[j] * g->inv_sint[j] * pa * pb);
                }
                double e1 = fabs(s1 - (a == b ? 1.0 : 0.0));
                int la = m + a;
                double e2 = fabs(s2 - (a == b ? (double)la * (la + 1) : 0.0));
                if (e1 > err_orth) err_orth = e1;
                if (e2 > err_ibp) err_ibp = e2;
            }
        }
    }
    printf("1. Plm orthonormality max err = %.3e | VSH IBP max err = %.3e\n", err_orth, err_ibp);
    if (err_orth > 1e-12 || err_ibp > 1e-10) ok = 0;

    /* Test 2: Clenshaw-Curtis shell volume integral */
    double v_num = 0.0;
    for (int k = 0; k < g->Nr; k++) v_num += 4.0 * M_PI * g->wr_vol[k];
    double err_vol = fabs(v_num - g->vol_shell) / g->vol_shell;
    printf("2. Shell volume rel err       = %.3e (num=%.10f exact=%.10f)\n", err_vol, v_num, g->vol_shell);
    if (err_vol > 1e-13) ok = 0;

    /* Test 3: Round-trip VSH synth -> vec_analyze: r.curl u = L^2 Z, r.curl^2 u = -L^2 Dl W */
    size_t sz = (size_t)g->nlm * g->Nr;
    double complex *W = calloc(sz, sizeof(double complex));
    double complex *Z = calloc(sz, sizeof(double complex));
    double complex *SW = calloc(sz, sizeof(double complex));
    double complex *dW = calloc(sz, sizeof(double complex));
    double complex *fr = calloc(sz, sizeof(double complex));
    double complex *fT = calloc(sz, sizeof(double complex));
    double complex *fD = calloc(sz, sizeof(double complex));
    double complex *rfD = calloc(sz, sizeof(double complex));
    double complex *drfD = calloc(sz, sizeof(double complex));
    double complex *DlW = calloc(sz, sizeof(double complex));

    rng_state = 999UL;
    for (int m = 0; m <= 6; m++) {
        for (int l = (m == 0 ? 1 : m); l <= 8; l++) {
            int lm = idx_lm(g, m, l);
            double ar = rand_uniform(), ai = (m == 0) ? 0.0 : rand_uniform();
            double br = rand_uniform(), bi = (m == 0) ? 0.0 : rand_uniform();
            for (int k = 0; k < g->Nr; k++) {
                double x = 2.0 * g->r[k] - g->r_i - g->r_o;
                double env = (1.0 - x * x) * (1.0 - 0.3 * x);
                W[(size_t)lm * g->Nr + k] = (ar + I * ai) * env;
                Z[(size_t)lm * g->Nr + k] = (br + I * bi) * (1.0 - x * x) * (0.5 + x);
            }
        }
    }
    radial_deriv_all(g, W, dW);
    for (int lm = 0; lm < g->nlm; lm++) {
        size_t base = (size_t)lm * g->Nr;
        for (int k = 0; k < g->Nr; k++) SW[base + k] = dW[base + k] + g->inv_r[k] * W[base + k];
        apply_Dl_mode(g, g->l_of[lm], W + base, DlW + base, dW + base);
    }
    vsh_synth(g, wk, W, SW, Z, 0, 1, 2);
    /* Copy V_fou directly into F_fou for slots 0..2 */
    size_t f3 = (size_t)3 * g->Nr * (g->Mmax + 1) * g->Ntheta;
    /* Wait: stride differs by Nr*M1*Nt, copy each field separately */
    size_t f1 = (size_t)g->Nr * (g->Mmax + 1) * g->Ntheta;
    memcpy(wk->F_fou_re, wk->V_fou_re, 3 * f1 * sizeof(double));
    memcpy(wk->F_fou_im, wk->V_fou_im, 3 * f1 * sizeof(double));
    (void)f3;
    vec_analyze(g, wk, 0, 1, 2, fr, fT, fD);
    for (int lm = 0; lm < g->nlm; lm++) {
        size_t base = (size_t)lm * g->Nr;
        for (int k = 0; k < g->Nr; k++) rfD[base + k] = g->r[k] * fD[base + k];
    }
    radial_deriv_all(g, rfD, drfD);
    double err_W = 0, err_Z = 0, err_P = 0;
    for (int lm = 0; lm < g->nlm; lm++) {
        int l = g->l_of[lm];
        if (l == 0) continue;
        double ll1 = g->l_l1[l];
        size_t base = (size_t)lm * g->Nr;
        for (int k = 0; k < g->Nr; k++) {
            err_W = fmax(err_W, cabs(fr[base + k] / ll1 - W[base + k]));
            err_Z = fmax(err_Z, cabs(fT[base + k] / ll1 - Z[base + k]));
            double complex p_rec = -(ll1 * g->inv_r2[k] * fr[base + k] + g->inv_r[k] * drfD[base + k]) / ll1;
            err_P = fmax(err_P, cabs(p_rec - DlW[base + k]));
        }
    }
    printf("3. VSH roundtrip err: W=%.3e  Z=%.3e  DlW=%.3e\n", err_W, err_Z, err_P);
    if (err_W > 1e-12 || err_Z > 1e-12 || err_P > 1e-10) ok = 0;

    /* Test 4: Free-decay toroidal l=1 and poloidal l=1 insulating magnetic eigenmodes! */
    /* Toroidal l=1: j1(k r) + c y1(k r) = 0 at r_i and r_o -> find smallest k > 0 */
    double ri = g->r_i, ro = g->r_o;
    double a = 2.0, b = 4.0;
    for (int it = 0; it < 80; it++) {
        double mid = 0.5 * (a + b);
        if (det_tor_l1(a, ri, ro) * det_tor_l1(mid, ri, ro) <= 0) b = mid; else a = mid;
    }
    double k_tor = 0.5 * (a + b);
    double lam_tor_exact = -(k_tor * k_tor) / g->cfg.Pm;

    double ap = 1.0, bp = 2.8;
    for (int it = 0; it < 80; it++) {
        double mid = 0.5 * (ap + bp);
        if (det_pol_l1(ap, ri, ro) * det_pol_l1(mid, ri, ro) <= 0) bp = mid; else ap = mid;
    }
    double k_pol = 0.5 * (ap + bp);
    double lam_pol_exact = -(k_pol * k_pol) / g->cfg.Pm;

    State *st = state_alloc(g);
    int lm10 = idx_lm(g, 0, 1);
    double c_tor = -sph_j1(k_tor * ri) / sph_y1(k_tor * ri);
    double c_pol = -sph_j2(k_pol * ri) / sph_y2(k_pol * ri);
    double bamp = 1e-6; /* small so Lorentz force O(bamp^2)=1e-12 gives pure kinematic free decay */
    for (int k = 0; k < g->Nr; k++) {
        st->H[(size_t)lm10 * g->Nr + k] = bamp * (sph_j1(k_tor * g->r[k]) + c_tor * sph_y1(k_tor * g->r[k]));
        st->G[(size_t)lm10 * g->Nr + k] = bamp * (sph_j1(k_pol * g->r[k]) + c_pol * sph_y1(k_pol * g->r[k]));
    }
    double G0 = creal(st->G[(size_t)lm10 * g->Nr + g->Nr / 2]);
    double H0 = creal(st->H[(size_t)lm10 * g->Nr + g->Nr / 2]);
    /* Run pure diffusion with zero u for 100 steps (t = 0.01) */
    for (int n = 0; n < 100; n++) step_forward(g, st, wk);

    double G1 = creal(st->G[(size_t)lm10 * g->Nr + g->Nr / 2]);
    double H1 = creal(st->H[(size_t)lm10 * g->Nr + g->Nr / 2]);
    double lam_pol_num = log(G1 / G0) / st->t;
    double lam_tor_num = log(H1 / H0) / st->t;
    double e_pol = fabs(lam_pol_num - lam_pol_exact) / fabs(lam_pol_exact);
    double e_tor = fabs(lam_tor_num - lam_tor_exact) / fabs(lam_tor_exact);
    printf("4. Free-decay l=1 eigenvalues (dt=%.0e, t=%.3f):\n", g->cfg.dt, st->t);
    printf("   poloidal: num=%.8f exact=%.8f rel_err=%.3e\n", lam_pol_num, lam_pol_exact, e_pol);
    printf("   toroidal: num=%.8f exact=%.8f rel_err=%.3e\n", lam_tor_num, lam_tor_exact, e_tor);
    if (e_pol > 5e-6 || e_tor > 5e-6) ok = 0;

    
    /* Test 5: Exact MHD energy balance d(Ekin+Emag)/dt at u!=0, B!=0 (Lorentz work + Induction work = 0!) */
    {
        State *sm = state_alloc(g);
        rng_state = 2025UL;
        for (int m = 0; m <= 6; m++) {
            for (int l = (m == 0 ? 1 : m); l <= 8; l++) {
                int lm = idx_lm(g, m, l);
                double awr = rand_uniform(), awi = (m==0)?0:rand_uniform();
                double azr = rand_uniform(), azi = (m==0)?0:rand_uniform();
                double agr = rand_uniform(), agi = (m==0)?0:rand_uniform();
                double ahr = rand_uniform(), ahi = (m==0)?0:rand_uniform();
                for (int k = 0; k < g->Nr; k++) {
                    double xf = g->r[k] - g->r_i;
                    double env = sin(M_PI * xf);
                    double env2 = env * env;
                    sm->W[(size_t)lm * g->Nr + k] = (awr + I * awi) * env2;
                    sm->Z[(size_t)lm * g->Nr + k] = (azr + I * azi) * env;
                    sm->G[(size_t)lm * g->Nr + k] = (agr + I * agi) * (0.4 + 0.6 * env);
                    sm->H[(size_t)lm * g->Nr + k] = (ahr + I * ahi) * env;
                }
                apply_Dl_mode(g, l, sm->W + (size_t)lm * g->Nr, sm->P + (size_t)lm * g->Nr, NULL);
            }
        }
        /* Compute RHS with Ra=0, then compare W_L (from rZ,rP) vs -W_I (from rG,rH) and viscous/ohmic! */
        double Ra_save = g->cfg.Ra; g->cfg.Ra = 0.0;
        double complex *rz = calloc(sz, sizeof(double complex));
        double complex *rp = calloc(sz, sizeof(double complex));
        double complex *rg = calloc(sz, sizeof(double complex));
        double complex *rh = calloc(sz, sizeof(double complex));
        double complex *rt = calloc(sz, sizeof(double complex));
        compute_rhs(g, sm, wk, 0.0, rz, rp, rg, rh, rt, NULL);
        g->cfg.Ra = Ra_save;
        /* Also compute dEkin/dt|u.NL via inner product:
           int u . F_u dV = 2*pi * sum alpha * ll1 * int [ -W* * rP_rhs + Z* * rZ_rhs ] r^2 dr (wait: rP = -Dl W_rhs -> int u.du/dt = int [ll1 W* (-Dl W_t) + Z* Z_t] r^2 dr!) */
        double dK_nl = 0.0, dM_nl = 0.0;
        double inv_V = 1.0 / g->vol_shell;
        double mag_fac = 1.0 / (g->cfg.E * g->cfg.Pm);
        for (int lm = 0; lm < g->nlm; lm++) {
            int l = g->l_of[lm], m = g->m_of[lm];
            if (l == 0) continue;
            double alpha = (m == 0) ? 1.0 : 2.0;
            double ll1 = g->l_l1[l];
            size_t base = (size_t)lm * g->Nr;
            /* d/dt (0.5 * int [ll1 |G|^2 + |d(rG)/dr|^2 + r^2 |H|^2] dr)
               = int [ll1 G* G_t + (d(rG)/dr)* d(rG_t)/dr + r^2 H* H_t] dr
               = int [-r^2 G* (Dl G_t) + r^2 H* H_t] dr (wait: IBP boundary term if G_t != 0!) */
            double complex *drg = calloc(g->Nr, sizeof(double complex));
            double complex *dlt = calloc(g->Nr, sizeof(double complex));
            double complex *drW = calloc(g->Nr, sizeof(double complex));
            double complex *rW = calloc(g->Nr, sizeof(double complex));
            double complex *rG = calloc(g->Nr, sizeof(double complex));
            double complex *rGt = calloc(g->Nr, sizeof(double complex));
            for (int k = 0; k < g->Nr; k++) { rW[k] = g->r[k]*sm->W[base+k]; rG[k] = g->r[k]*sm->G[base+k]; rGt[k] = g->r[k]*rg[base+k]; }
            for (int k = 0; k < g->Nr; k++) {
                double complex s1=0, s2=0;
                for (int j = 0; j < g->Nr; j++) {
                    s1 += g->Dr[k*g->Nr+j] * rG[j];
                    s2 += g->Dr[k*g->Nr+j] * rGt[j];
                }
                double sk_m = ll1 * creal(conj(sm->G[base+k]) * rg[base+k])
                            + creal(conj(s1) * s2)
                            + g->r[k]*g->r[k] * creal(conj(sm->H[base+k]) * rh[base+k]);
                double sk_k = g->r[k]*g->r[k] * (-creal(conj(sm->W[base+k]) * rp[base+k])
                            + creal(conj(sm->Z[base+k]) * rz[base+k])) / g->cfg.E;
                dM_nl += inv_V * mag_fac * (2.0 * M_PI * alpha * ll1) * g->wr[k] * sk_m;
                dK_nl += inv_V * (2.0 * M_PI * alpha * ll1) * g->wr[k] * sk_k;
            }
            free(drg); free(dlt); free(drW); free(rW); free(rG); free(rGt);
        }
        double rel = fabs(dK_nl + dM_nl) / fmax(fabs(dK_nl), fabs(dM_nl));
        printf("5. MHD work conservation: dK_nl=%+.8e  dM_nl=%+.8e  sum=%+.3e  rel=%.3e\n",
               dK_nl, dM_nl, dK_nl + dM_nl, rel);
        /* Also test direct dK+dM with advection=0,Coriolis=0 by comparing B->0! */
        if (rel > 1e-6) ok = 0;
        free(rz); free(rp); free(rg); free(rh); free(rt);
        state_free(sm);
    }
    printf("SELFTEST %s\n", ok ? "PASSED" : "FAILED");
    free(W); free(Z); free(SW); free(dW); free(fr); free(fT); free(fD); free(rfD); free(drfD); free(DlW);
    state_free(st); work_free(wk); grid_free(g);
    return ok ? 0 : 1;
}

/* ---------- CLI Parser ---------- */
static void parse_args(int argc, char **argv, Config *c) {
    c->Lmax = 31; c->Mmax = 31; c->Nr = 33; c->Ntheta = 48; c->Nphi = 96;
    c->eta = 0.35; c->E = 1e-3; c->Ra = 100.0; c->Pr = 1.0; c->Pm = 5.0;
    c->RaC = 0.0; c->PrC = 1.0;
    c->dt = 1e-4; c->tmax = 1.0;
    c->diag_every = 50; c->save_every = 0;
    c->seed = 42; c->m_sym = 1;
    c->r_surf_earth_ratio = 3480.0 / 6371.0;
    c->r_surf_merc_ratio = 0.75;
    c->q_i_base = 1.0; c->q_iC_base = 1.0;
    c->pulse_rwidth = 0.15;

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--selftest")) c->selftest = 1;
        else if (!strcmp(argv[i], "--Lmax") && i + 1 < argc) c->Lmax = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--Mmax") && i + 1 < argc) c->Mmax = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--Nr") && i + 1 < argc) c->Nr = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--Ntheta") && i + 1 < argc) c->Ntheta = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--Nphi") && i + 1 < argc) c->Nphi = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--eta") && i + 1 < argc) c->eta = atof(argv[++i]);
        else if (!strcmp(argv[i], "--E") && i + 1 < argc) c->E = atof(argv[++i]);
        else if (!strcmp(argv[i], "--Ra") && i + 1 < argc) c->Ra = atof(argv[++i]);
        else if (!strcmp(argv[i], "--Pr") && i + 1 < argc) c->Pr = atof(argv[++i]);
        else if (!strcmp(argv[i], "--Pm") && i + 1 < argc) c->Pm = atof(argv[++i]);
        else if (!strcmp(argv[i], "--enable-comp")) c->enable_comp = 1;
        else if (!strcmp(argv[i], "--RaC") && i + 1 < argc) c->RaC = atof(argv[++i]);
        else if (!strcmp(argv[i], "--PrC") && i + 1 < argc) c->PrC = atof(argv[++i]);
        else if (!strcmp(argv[i], "--vel-bc") && i + 1 < argc) {
            i++; c->vel_bc = (!strcmp(argv[i], "stressfree")) ? 1 : 0;
        } else if (!strcmp(argv[i], "--temp-bc") && i + 1 < argc) {
            i++; c->temp_bc = (!strcmp(argv[i], "fixflux")) ? 1 : 0;
        } else if (!strcmp(argv[i], "--comp-bc") && i + 1 < argc) {
            i++; c->comp_bc = (!strcmp(argv[i], "fixflux")) ? 1 : 0;
        } else if (!strcmp(argv[i], "--fixflux-zero-outer")) c->fixed_flux_zero_outer = 1;
        else if (!strcmp(argv[i], "--q-i-base") && i + 1 < argc) c->q_i_base = atof(argv[++i]);
        else if (!strcmp(argv[i], "--q-iC-base") && i + 1 < argc) c->q_iC_base = atof(argv[++i]);
        else if (!strcmp(argv[i], "--init") && i + 1 < argc) {
            i++;
            if (!strcmp(argv[i], "bench0")) c->init_mode = 0;
            else if (!strcmp(argv[i], "bench1")) c->init_mode = 1;
            else if (!strcmp(argv[i], "dipole")) c->init_mode = 2;
            else if (!strcmp(argv[i], "restart")) c->init_mode = 3;
            else c->init_mode = 4;
        } else if (!strcmp(argv[i], "--init-file") && i + 1 < argc) strncpy(c->init_file, argv[++i], 255);
        else if (!strcmp(argv[i], "--save-file") && i + 1 < argc) strncpy(c->save_file, argv[++i], 255);
        else if (!strcmp(argv[i], "--out-csv") && i + 1 < argc) strncpy(c->out_csv, argv[++i], 255);
        else if (!strcmp(argv[i], "--layer-file") && i + 1 < argc) strncpy(c->layer_file, argv[++i], 255);
        else if (!strcmp(argv[i], "--shell-diag-csv") && i + 1 < argc) strncpy(c->shell_diag_csv, argv[++i], 255);
        else if (!strcmp(argv[i], "--pure-codensity")) c->pure_codensity = 1;
        else if (!strcmp(argv[i], "--T-source") && i + 1 < argc) c->T_source_amp = atof(argv[++i]);
        else if (!strcmp(argv[i], "--dt") && i + 1 < argc) c->dt = atof(argv[++i]);
        else if (!strcmp(argv[i], "--tmax") && i + 1 < argc) c->tmax = atof(argv[++i]);
        else if (!strcmp(argv[i], "--diag-every") && i + 1 < argc) c->diag_every = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--save-every") && i + 1 < argc) c->save_every = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--pulse-t0") && i + 1 < argc) c->pulse_t0 = atof(argv[++i]);
        else if (!strcmp(argv[i], "--pulse-dur") && i + 1 < argc) c->pulse_dur = atof(argv[++i]);
        else if (!strcmp(argv[i], "--pulse-amp") && i + 1 < argc) c->pulse_amp = atof(argv[++i]);
        else if (!strcmp(argv[i], "--pulse-ampC") && i + 1 < argc) c->pulse_ampC = atof(argv[++i]);
        else if (!strcmp(argv[i], "--pulse-durC") && i + 1 < argc) c->pulse_durC = atof(argv[++i]);
        else if (!strcmp(argv[i], "--pulse-rwidth") && i + 1 < argc) c->pulse_rwidth = atof(argv[++i]);
        else if (!strcmp(argv[i], "--pulse-shape") && i + 1 < argc) {
            i++;
            if (!strcmp(argv[i], "tophat")) c->pulse_shape = 0;
            else if (!strcmp(argv[i], "gauss")) c->pulse_shape = 1;
            else if (!strcmp(argv[i], "exp")) c->pulse_shape = 2;
            else c->pulse_shape = 3;
        } else if (!strcmp(argv[i], "--pulse-mode") && i + 1 < argc) {
            i++;
            if (!strcmp(argv[i], "bc")) c->pulse_mode = 0;
            else if (!strcmp(argv[i], "vol")) c->pulse_mode = 1;
            else c->pulse_mode = 2;
        } else if (!strcmp(argv[i], "--amp-B0") && i + 1 < argc) c->amp_B0 = atof(argv[++i]);
        else if (!strcmp(argv[i], "--amp-T0") && i + 1 < argc) c->amp_T0 = atof(argv[++i]);
        else if (!strcmp(argv[i], "--mag-init-l1")) c->mag_init_l1 = 1;
        else if (!strcmp(argv[i], "--perturb-T") && i + 1 < argc) c->perturb_T = atof(argv[++i]);
        else if (!strcmp(argv[i], "--perturb-B") && i + 1 < argc) c->perturb_B = atof(argv[++i]);
        else if (!strcmp(argv[i], "--seed") && i + 1 < argc) c->seed = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--m-sym") && i + 1 < argc) c->m_sym = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--hyper-l0") && i + 1 < argc) c->hyper_l0 = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--hyper-coeff") && i + 1 < argc) c->hyper_coeff = atof(argv[++i]);
        else if (!strcmp(argv[i], "--shell-bounds") && i + 1 < argc) {
            /* comma-separated normalized radii in [0,1], e.g. 0,0.35,0.50,1.0 */
            i++;
            char buf[256]; strncpy(buf, argv[i], 255);
            char *tok = strtok(buf, ",");
            int cnt = 0;
            while (tok && cnt < 10) { c->shell_bounds[cnt++] = atof(tok); tok = strtok(NULL, ","); }
            c->n_shells_diag = (cnt >= 2) ? (cnt - 1) : 0;
        } else if (!strcmp(argv[i], "--profile-file") && i + 1 < argc) {
            strncpy(c->profile_file, argv[++i], 255); c->log_profile_at_end = 1;
        }
    }
    if (c->Mmax > c->Lmax) c->Mmax = c->Lmax;
}

static void save_radial_profile(const Grid *g, const State *st, const char *path) {
    FILE *fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "# x_frac,r,T00,G10,H20,ur_rms,ut_rms,emag_r,ekin_r\n");
    int lm10 = idx_lm(g, 0, 1);
    int lm20 = (g->Lmax >= 2) ? idx_lm(g, 0, 2) : -1;
    double mag_fac = 1.0 / (g->cfg.E * g->cfg.Pm);
    int Nr = g->Nr;
    for (int k = 0; k < Nr; k++) {
        double xf = g->r[k] - g->r_i;
        double ur2 = 0.0, eh2 = 0.0, em_r = 0.0;
        for (int lm = 0; lm < g->nlm; lm++) {
            int l = g->l_of[lm], m = g->m_of[lm];
            if (l == 0) continue;
            double alpha = (m == 0) ? 1.0 : 2.0;
            double ll1 = g->l_l1[l];
            size_t base = (size_t)lm * Nr;
            double dw_r = 0, dw_i = 0, dg_r = 0, dg_i = 0;
            const double *row = g->Dr + k * Nr;
            for (int j = 0; j < Nr; j++) {
                dw_r += row[j] * (g->r[j] * creal(st->W[base + j]));
                dw_i += row[j] * (g->r[j] * cimag(st->W[base + j]));
                dg_r += row[j] * (g->r[j] * creal(st->G[base + j]));
                dg_i += row[j] * (g->r[j] * cimag(st->G[base + j]));
            }
            double w2 = cabs(st->W[base + k]); w2 *= w2;
            double z2 = cabs(st->Z[base + k]); z2 *= z2;
            double g2 = cabs(st->G[base + k]); g2 *= g2;
            double h2 = cabs(st->H[base + k]); h2 *= h2;
            double cfac = 0.5 * alpha * ll1 * g->inv_r2[k];
            ur2 += cfac * ll1 * w2;
            eh2 += cfac * (dw_r * dw_r + dw_i * dw_i + g->r[k] * g->r[k] * z2);
            em_r += 0.5 * mag_fac * cfac * (ll1 * g2 + dg_r * dg_r + dg_i * dg_i + g->r[k] * g->r[k] * h2);
        }
        double t00 = creal(st->T[k]) / sqrt(2.0);
        double g10 = creal(st->G[(size_t)lm10 * Nr + k]);
        double h20 = (lm20 >= 0) ? creal(st->H[(size_t)lm20 * Nr + k]) : 0.0;
        fprintf(fp, "%.6f,%.6f,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n",
                xf, g->r[k], t00, g10, h20, sqrt(ur2), sqrt(eh2), em_r, 0.5 * (ur2 + eh2));
    }
    fclose(fp);
}

int main(int argc, char **argv) {
    Config cfg = {0};
    parse_args(argc, argv, &cfg);
    if (cfg.selftest) return run_selftest();

    Grid *g = grid_init(&cfg);
    State *st = state_alloc(g);
    Work *wk = work_alloc(g);
    init_state(g, st);

    FILE *csv = cfg.out_csv[0] ? fopen(cfg.out_csv, "w") : NULL;
    if (csv) {
        fprintf(csv, "t,Ekin,Ekin_pol,Ekin_tor,Emag,Emag_pol,Emag_tor,Re,Rm,Rol,l_bar_u,M_ratio,"
                     "fdip_cmb,fdip_ax_cmb,fdip_l12,fdip_surf_e,fdip_surf_m,g10_cmb,tilt_deg,"
                     "P2_P1_cmb,P3_P1_cmb,P2_P1_surf_e,P3_P1_surf_e,P2_P1_surf_m,P3_P1_surf_m,"
                     "Nu_i,Nu_o,phi_m4,bc_err\n");
    }
    FILE *shfp = (cfg.shell_diag_csv[0] && cfg.n_shells_diag > 0) ? fopen(cfg.shell_diag_csv, "w") : NULL;
    if (shfp) {
        fprintf(shfp, "t");
        for (int sh = 0; sh < cfg.n_shells_diag; sh++) {
            fprintf(shfp, ",ek_%d,em_%d,emp_%d,emt_%d,Rm_%d,Rmr_%d,g10_%d,t20_%d",
                    sh, sh, sh, sh, sh, sh, sh, sh);
        }
        fprintf(shfp, "\n");
    }

    int nsteps = (int)llround(cfg.tmax / cfg.dt);
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    Diag diag;
    double prev_phi = 0.0, prev_t = 0.0;
    int have_prev = 0;

    for (int n = 0; n <= nsteps; n++) {
        if (n % cfg.diag_every == 0 || n == nsteps) {
            compute_diag(g, st, &diag, shfp);
            double drift = 0.0;
            if (have_prev && st->t > prev_t) {
                double dphi = diag.phi_m4 - prev_phi;
                while (dphi > M_PI) dphi -= 2.0 * M_PI;
                while (dphi < -M_PI) dphi += 2.0 * M_PI;
                drift = -(dphi / 4.0) / (st->t - prev_t);
            }
            prev_phi = diag.phi_m4; prev_t = st->t; have_prev = 1;
            if (csv) {
                fprintf(csv, "%.6f,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.6f,%.6f,%.6f,%.5f,%.6e,"
                             "%.6f,%.6f,%.6f,%.6f,%.6f,%.8e,%.4f,"
                             "%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6f,%.6f,%.6f,%.3e\n",
                        st->t, diag.Ekin, diag.Ekin_pol, diag.Ekin_tor,
                        diag.Emag, diag.Emag_pol, diag.Emag_tor,
                        diag.Re, diag.Rm, diag.Rol, diag.l_bar_u, diag.M_ratio,
                        diag.fdip_cmb, diag.fdip_ax_cmb, diag.fdip_l12,
                        diag.fdip_surf_e, diag.fdip_surf_m, diag.g10_cmb, diag.tilt_deg,
                        diag.P2_P1_cmb, diag.P3_P1_cmb,
                        diag.P2_P1_surf_e, diag.P3_P1_surf_e,
                        diag.P2_P1_surf_m, diag.P3_P1_surf_m,
                        diag.Nu_i, diag.Nu_o, diag.phi_m4, diag.bc_err_max);
                fflush(csv);
            }
            if (n % (cfg.diag_every * 10) == 0 || n == nsteps) {
                clock_gettime(CLOCK_MONOTONIC, &t1);
                double wall = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
                double ms_step = (n > 0) ? (1000.0 * wall / n) : 0.0;
                printf("t=%.5f Ek=%.4f Em=%.4f Rm=%.2f Rol=%.4f fdip=%.3f g10=%.3e w4=%.4f Nu=%.3f (%.2f ms/step)\n",
                       st->t, diag.Ekin, diag.Emag, diag.Rm, diag.Rol,
                       diag.fdip_l12, diag.g10_cmb, drift, diag.Nu_o, ms_step);
                fflush(stdout);
            }
            if (!isfinite(diag.Ekin) || !isfinite(diag.Emag) || diag.Ekin > 1e12) {
                fprintf(stderr, "BLOWUP at t=%.6f Ek=%.3e Em=%.3e\n", st->t, diag.Ekin, diag.Emag);
                if (csv) fclose(csv);
                if (shfp) fclose(shfp);
                return 2;
            }
        }
        if (cfg.save_every > 0 && n > 0 && n % cfg.save_every == 0 && cfg.save_file[0]) {
            save_state(g, st, cfg.save_file);
        }
        if (n < nsteps) step_forward(g, st, wk);
    }

    if (cfg.save_file[0]) save_state(g, st, cfg.save_file);
    if (cfg.log_profile_at_end && cfg.profile_file[0]) save_radial_profile(g, st, cfg.profile_file);
    if (csv) fclose(csv);
    if (shfp) fclose(shfp);
    state_free(st); work_free(wk); grid_free(g);
    return 0;
}
