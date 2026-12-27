/*
 * epm_tissue.c
 * 2D tensorial elastoplastic model (EPM) of a sheared epithelial tissue with
 * balanced cell division and cell loss (apoptosis / mechanically induced extrusion),
 * plus exact independent-noise null controls.
 *
 * Units: shear modulus 2K = 1, yield stress sigma_Y = 1, plastic relaxation time tau_0 = 1.
 * Elasticity: exact discrete 2D force-balance projector P(q) = v(q) v(q)^T for q != 0,
 *             with q_x = 2 sin(pi n_x / L), q_y = 2 sin(pi n_y / L),
 *             mu = 2K / K_bar (default mu = 1, zero Poisson ratio).
 * Orthonormalized stress vector: (s_xx, s_xy, s_iso) with s_iso = -sqrt(mu) * Pi.
 *
 * Compile:
 *   gcc -O3 -march=native -o epm_tissue work/PC-005287/epm_tissue.c -lm
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---------------- PRNG: splitmix64 + xoshiro256** ---------------- */
static uint64_t rng_s[4];

static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void rng_seed(uint64_t seed) {
    uint64_t x = seed + 0x123456789abcdef0ULL;
    for (int i = 0; i < 4; i++) rng_s[i] = splitmix64(&x);
}

static inline uint64_t rotl(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static inline uint64_t rng_u64(void) {
    const uint64_t result = rotl(rng_s[1] * 5, 7) * 9;
    const uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0];
    rng_s[3] ^= rng_s[1];
    rng_s[1] ^= rng_s[2];
    rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t;
    rng_s[3] = rotl(rng_s[3], 45);
    return result;
}

static inline double rng_u01(void) {
    return (rng_u64() >> 11) * (1.0 / 9007199254740992.0);
}

static int have_spare_gauss = 0;
static double spare_gauss = 0.0;
static inline double rng_gauss(void) {
    if (have_spare_gauss) {
        have_spare_gauss = 0;
        return spare_gauss;
    }
    double u, v, s;
    do {
        u = 2.0 * rng_u01() - 1.0;
        v = 2.0 * rng_u01() - 1.0;
        s = u * u + v * v;
    } while (s >= 1.0 || s == 0.0);
    double mul = sqrt(-2.0 * log(s) / s);
    spare_gauss = v * mul;
    have_spare_gauss = 1;
    return u * mul;
}

/* ---------------- In-place radix-2 1D & 2D complex FFT ---------------- */
static void fft1d(double *re, double *im, int n, int inv) {
    /* bit reversal */
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) {
            double tr = re[i]; re[i] = re[j]; re[j] = tr;
            double ti = im[i]; im[i] = im[j]; im[j] = ti;
        }
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = (inv ? 2.0 : -2.0) * M_PI / (double)len;
        double wlen_r = cos(ang), wlen_i = sin(ang);
        int half = len >> 1;
        for (int i = 0; i < n; i += len) {
            double wr = 1.0, wi = 0.0;
            for (int j = 0; j < half; j++) {
                int u = i + j, v = u + half;
                double xr = re[v] * wr - im[v] * wi;
                double xi = re[v] * wi + im[v] * wr;
                re[v] = re[u] - xr;
                im[v] = im[u] - xi;
                re[u] += xr;
                im[u] += xi;
                double nwr = wr * wlen_r - wi * wlen_i;
                wi = wr * wlen_i + wi * wlen_r;
                wr = nwr;
            }
        }
    }
    if (inv) {
        double inv_n = 1.0 / (double)n;
        for (int i = 0; i < n; i++) { re[i] *= inv_n; im[i] *= inv_n; }
    }
}

static double *fft_buf_r = NULL, *fft_buf_i = NULL;

static void fft2d(double *re, double *im, int L, int inv) {
    /* rows */
    for (int y = 0; y < L; y++) {
        fft1d(re + y * L, im + y * L, L, inv);
    }
    /* cols */
    for (int x = 0; x < L; x++) {
        for (int y = 0; y < L; y++) {
            fft_buf_r[y] = re[y * L + x];
            fft_buf_i[y] = im[y * L + x];
        }
        fft1d(fft_buf_r, fft_buf_i, L, inv);
        for (int y = 0; y < L; y++) {
            re[y * L + x] = fft_buf_r[y];
            im[y * L + x] = fft_buf_i[y];
        }
    }
}

/* ---------------- Model types ---------------- */
enum ModelType {
    MOD_PASSIVE = 0,
    MOD_ROD_ONLY = 1,
    MOD_BAL_DIPOLE = 2,
    MOD_BAL_RESET_SRA = 3,
    MOD_BAL_RESET_BOTH = 4,
    MOD_BAL_EXT = 5,
    MOD_BAL_EXT_SRD = 6,
    MOD_IND_GAUSS = 7,
    MOD_IND_SHUFFLED = 8,     /* shuffled turnover kicks of bal_dipole */
    MOD_IND_SHUFFLED_ROD = 9, /* shuffled turnover kicks of rod_only */
    MOD_BAL_DIPOLE_NODIVISO = 10, /* ROD (no iso) + random apop (iso) */
    MOD_BAL_EXT_NOSRD_NOISO = 11, /* same as bal_ext alias */
    MOD_IND_GAUSS_FB = 12,        /* force-balanced Gaussian white eigenstrains xi = -P*eta */
    MOD_MF_LEVY = 13              /* Lin-Wyart random-permutation MF EPM (--scalar only) */
};

static int parse_model(const char *s) {
    if (!strcmp(s, "passive")) return MOD_PASSIVE;
    if (!strcmp(s, "rod_only")) return MOD_ROD_ONLY;
    if (!strcmp(s, "bal_dipole")) return MOD_BAL_DIPOLE;
    if (!strcmp(s, "bal_dipole_noiso")) return MOD_BAL_DIPOLE_NODIVISO;
    if (!strcmp(s, "bal_reset_sra")) return MOD_BAL_RESET_SRA;
    if (!strcmp(s, "bal_reset_both")) return MOD_BAL_RESET_BOTH;
    if (!strcmp(s, "bal_ext")) return MOD_BAL_EXT;
    if (!strcmp(s, "bal_ext_srd")) return MOD_BAL_EXT_SRD;
    if (!strcmp(s, "ind_gauss")) return MOD_IND_GAUSS;
    if (!strcmp(s, "ind_gauss_fb")) return MOD_IND_GAUSS_FB;
    if (!strcmp(s, "ind_shuffled")) return MOD_IND_SHUFFLED;
    if (!strcmp(s, "ind_shuffled_rod")) return MOD_IND_SHUFFLED_ROD;
    if (!strcmp(s, "mf_levy")) return MOD_MF_LEVY;
    fprintf(stderr, "Unknown model: %s\n", s);
    exit(1);
}

/* ---------------- Simulation state & propagator ---------------- */
typedef struct {
    int L, N;
    int model;
    int scalar_mode; /* 0 = 3-comp exact tensorial, 1 = classic 2D scalar s_xy (P0_xy=0.6365 > 0.5) */
    int protocol;    /* 0 = const gammadot, 1 = const Sigma */
    double mu;
    double sqrt_mu;
    double gammadot;
    double sigma_imposed;
    double k;           /* division rate = apoptosis rate (per block per unit time) */
    double dt;
    double tau0;
    double sigma_Y;
    double Pi_c;
    double d_div;       /* ROD amplitude cutoff: zeta in [0, d_div] */
    double d_iso;       /* isotropic dipole pressure jump in bal_dipole/bal_reset */
    double D_to_in;     /* for ind_gauss */
    double D_iso_in;    /* for ind_gauss (pressure diffusion, optional) */
    int div_type;       /* 0=ROD, 1=SRD (used internally) */
    int stress_corr_q0; /* 0: strain-control P(0)=I; 1: stress-control P(0)=0 */
    int shuffle_mode;   /* 0: none, 1: shuffle bal_dipole, 2: shuffle rod_only */
    int on_site_only_check;

    /* Projector in Fourier space: P(q) = v v^T */
    double *Pxx, *Pxy, *Pii, *P12, *P1i, *P2i;
    double P0_xx, P0_xy, P0_ii;
    double inv_P0_xx, inv_P0_xy, inv_P0_ii;

    /* Local stress fields (real space) */
    double *sxx, *sxy, *Pi; /* Pi = -s_iso / sqrt_mu */

    /* Work arrays for eigenstrains & FFTs */
    double *exx_r, *exx_i, *exy_r, *exy_i, *eii_r, *eii_i;
    double *dxx_r, *dxx_i, *dxy_r, *dxy_i, *dii_r, *dii_i;

    /* Kick fields for current step (for correlation & distribution stats) */
    double *xi_to_xx, *xi_to_xy, *xi_to_pi;
    double *xi_pl_xx, *xi_pl_xy, *xi_pl_pi;
    /* Event counts for current step */
    unsigned char *ev_div, *ev_apop, *ev_pl;

    /* Precomputed bit-reversal and twiddle factors for fft1d */
    int *fft_bitrev;
    double *fft_wr, *fft_wi;

    /* Real-space Green tables for fast sparse direct updates */
    double *Gxx_xx, *Gxy_xx, *Gpi_xx;
    double *Gxx_xy, *Gxy_xy, *Gpi_xy;
    double *Gxx_ii, *Gxy_ii, *Gpi_ii;
    int *ev_list;
    double *ev_ex, *ev_ey, *ev_ei;

    /* Permutation array for ind_shuffled */
    int *perm;

    /* Track unstable state (for Poisson tau0 check, just rate dt/tau0) */
} Sim;

static Sim *active_fft_sim = NULL;

static void init_fft_tables(Sim *S) {
    int n = S->L;
    S->fft_bitrev = (int *)malloc(n * sizeof(int));
    S->fft_bitrev[0] = 0;
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        S->fft_bitrev[i] = j;
    }
    S->fft_wr = (double *)malloc(n * sizeof(double));
    S->fft_wi = (double *)malloc(n * sizeof(double));
    for (int k = 0; k < n; k++) {
        double ang = -2.0 * M_PI * (double)k / (double)n;
        S->fft_wr[k] = cos(ang);
        S->fft_wi[k] = sin(ang);
    }
}

static void fft1d_fast(double *re, double *im, int n, int inv, const int *bitrev, const double *wr_tab, const double *wi_tab) {
    for (int i = 0; i < n; i++) {
        int j = bitrev[i];
        if (i < j) {
            double tr = re[i]; re[i] = re[j]; re[j] = tr;
            double ti = im[i]; im[i] = im[j]; im[j] = ti;
        }
    }
    double sgn = inv ? -1.0 : 1.0;
    for (int len = 2; len <= n; len <<= 1) {
        int half = len >> 1;
        int stride = n / len;
        for (int i = 0; i < n; i += len) {
            int idx = 0;
            for (int j = 0; j < half; j++) {
                int u = i + j, v = u + half;
                double wr = wr_tab[idx], wi = sgn * wi_tab[idx];
                idx += stride;
                double xr = re[v] * wr - im[v] * wi;
                double xi = re[v] * wi + im[v] * wr;
                re[v] = re[u] - xr;
                im[v] = im[u] - xi;
                re[u] += xr;
                im[u] += xi;
            }
        }
    }
    if (inv) {
        double inv_n = 1.0 / (double)n;
        for (int i = 0; i < n; i++) { re[i] *= inv_n; im[i] *= inv_n; }
    }
}

static void build_projector(Sim *S) {
    int L = S->L, N = S->N;
    S->Pxx = (double *)calloc(N, sizeof(double));
    S->Pxy = (double *)calloc(N, sizeof(double));
    S->Pii = (double *)calloc(N, sizeof(double));
    S->P12 = (double *)calloc(N, sizeof(double));
    S->P1i = (double *)calloc(N, sizeof(double));
    S->P2i = (double *)calloc(N, sizeof(double));

    double sum_xx = 0.0, sum_xy = 0.0, sum_ii = 0.0;
    for (int iy = 0; iy < L; iy++) {
        int ny = (iy <= L / 2) ? iy : iy - L;
        double ky = 2.0 * M_PI * (double)ny / (double)L;
        double qy = 2.0 * sin(0.5 * ky);
        double qy2 = qy * qy;
        for (int ix = 0; ix < L; ix++) {
            int nx = (ix <= L / 2) ? ix : ix - L;
            double kx = 2.0 * M_PI * (double)nx / (double)L;
            double qx = 2.0 * sin(0.5 * kx);
            double qx2 = qx * qx;
            int idx = iy * L + ix;
            double q2 = qx2 + qy2;
            if (S->scalar_mode) {
                /* Classic 2D scalar shear EPM (Picard/Lin/Popovic):
                 * Pxy = 4 qx^2 qy^2 / q^4 (P0_xy = 0.6365 > 0.5 -> alpha_eff = 0.152 < 0.5, globally stable!),
                 * P2i = -2 qx qy / q^2 (sin(2phi)/r^2 shear kick from isotropic apoptosis/growth dipole). */
                if (q2 == 0.0) {
                    S->Pxy[idx] = S->stress_corr_q0 ? 0.0 : 1.0;
                    S->Pii[idx] = 0.0;
                } else {
                    S->Pxy[idx] = 4.0 * qx2 * qy2 / (q2 * q2);
                    S->Pii[idx] = 1.0;
                    if (nx == L / 2 || ny == L / 2) {
                        S->P2i[idx] = 0.0;
                    } else {
                        S->P2i[idx] = -2.0 * qx * qy / q2;
                    }
                }
                S->Pxx[idx] = 1.0;
            } else if (q2 == 0.0) {
                double val = S->stress_corr_q0 ? 0.0 : 1.0;
                S->Pxx[idx] = val;
                S->Pxy[idx] = val;
                S->Pii[idx] = val;
            } else {
                double inv_norm = 1.0 / sqrt(1.0 + S->mu);
                double vx, vy, vi = S->sqrt_mu * inv_norm;
                if (nx == L / 2 || ny == L / 2) {
                    /* Nyquist lines: set vy=0 so v(-q)=v(q) (strictly real space, exact P^2=P) */
                    vx = ((qy2 >= qx2) ? 1.0 : -1.0) * inv_norm;
                    vy = 0.0;
                } else {
                    vx = ((qy2 - qx2) / q2) * inv_norm;
                    vy = (-2.0 * qx * qy / q2) * inv_norm;
                }
                S->Pxx[idx] = vx * vx;
                S->Pxy[idx] = vy * vy;
                S->Pii[idx] = vi * vi;
                S->P12[idx] = vx * vy;
                S->P1i[idx] = vx * vi;
                S->P2i[idx] = vy * vi;
            }
            sum_xx += S->Pxx[idx];
            sum_xy += S->Pxy[idx];
            sum_ii += S->Pii[idx];
        }
    }
    S->P0_xx = sum_xx / (double)N;
    S->P0_xy = sum_xy / (double)N;
    S->P0_ii = sum_ii / (double)N;
    S->inv_P0_xx = 1.0 / S->P0_xx;
    S->inv_P0_xy = 1.0 / S->P0_xy;
    S->inv_P0_ii = (S->mu > 0.0) ? (1.0 / S->P0_ii) : 0.0;
}

static void apply_projector(Sim *S, double *out_xx, double *out_xy, double *out_pi);
static void fft2d_fast(Sim *S, double *re, double *im, int L, int inv) {
    const int *br = S->fft_bitrev;
    const double *wr = S->fft_wr;
    const double *wi = S->fft_wi;
    for (int y = 0; y < L; y++) fft1d_fast(re + y * L, im + y * L, L, inv, br, wr, wi);
    for (int x = 0; x < L; x++) {
        for (int y = 0; y < L; y++) { fft_buf_r[y] = re[y * L + x]; fft_buf_i[y] = im[y * L + x]; }
        fft1d_fast(fft_buf_r, fft_buf_i, L, inv, br, wr, wi);
        for (int y = 0; y < L; y++) { re[y * L + x] = fft_buf_r[y]; im[y * L + x] = fft_buf_i[y]; }
    }
}

static void init_sim(Sim *S) {
    S->N = S->L * S->L;
    S->sqrt_mu = sqrt(S->mu);
    if (!fft_buf_r) {
        fft_buf_r = (double *)malloc(S->L * sizeof(double));
        fft_buf_i = (double *)malloc(S->L * sizeof(double));
    } else {
        fft_buf_r = (double *)realloc(fft_buf_r, S->L * sizeof(double));
        fft_buf_i = (double *)realloc(fft_buf_i, S->L * sizeof(double));
    }
    build_projector(S);
    int N = S->N;
    S->sxx = (double *)calloc(N, sizeof(double));
    S->sxy = (double *)calloc(N, sizeof(double));
    S->Pi  = (double *)calloc(N, sizeof(double));

    S->exx_r = (double *)calloc(N, sizeof(double));
    S->exx_i = (double *)calloc(N, sizeof(double));
    S->exy_r = (double *)calloc(N, sizeof(double));
    S->exy_i = (double *)calloc(N, sizeof(double));
    S->eii_r = (double *)calloc(N, sizeof(double));
    S->eii_i = (double *)calloc(N, sizeof(double));

    S->dxx_r = (double *)calloc(N, sizeof(double));
    S->dxx_i = (double *)calloc(N, sizeof(double));
    S->dxy_r = (double *)calloc(N, sizeof(double));
    S->dxy_i = (double *)calloc(N, sizeof(double));
    S->dii_r = (double *)calloc(N, sizeof(double));
    S->dii_i = (double *)calloc(N, sizeof(double));

    S->xi_to_xx = (double *)calloc(N, sizeof(double));
    S->xi_to_xy = (double *)calloc(N, sizeof(double));
    S->xi_to_pi = (double *)calloc(N, sizeof(double));
    S->xi_pl_xx = (double *)calloc(N, sizeof(double));
    S->xi_pl_xy = (double *)calloc(N, sizeof(double));
    S->xi_pl_pi = (double *)calloc(N, sizeof(double));

    S->ev_div  = (unsigned char *)calloc(N, 1);
    S->ev_apop = (unsigned char *)calloc(N, 1);
    S->ev_pl   = (unsigned char *)calloc(N, 1);

    S->perm = (int *)malloc(N * sizeof(int));
    for (int i = 0; i < N; i++) S->perm[i] = i;

    init_fft_tables(S);
    active_fft_sim = S;

    /* Precompute real-space Green tables (unit normalized eigenstrain e_a = 1) */
    S->Gxx_xx = (double *)malloc(N * sizeof(double));
    S->Gxy_xx = (double *)malloc(N * sizeof(double));
    S->Gpi_xx = (double *)malloc(N * sizeof(double));
    S->Gxx_xy = (double *)malloc(N * sizeof(double));
    S->Gxy_xy = (double *)malloc(N * sizeof(double));
    S->Gpi_xy = (double *)malloc(N * sizeof(double));
    S->Gxx_ii = (double *)malloc(N * sizeof(double));
    S->Gxy_ii = (double *)malloc(N * sizeof(double));
    S->Gpi_ii = (double *)malloc(N * sizeof(double));
    S->ev_list = (int *)malloc(N * sizeof(int));
    S->ev_ex   = (double *)malloc(N * sizeof(double));
    S->ev_ey   = (double *)malloc(N * sizeof(double));
    S->ev_ei   = (double *)malloc(N * sizeof(double));

    memset(S->exx_r, 0, N*sizeof(double)); memset(S->exy_r, 0, N*sizeof(double)); memset(S->eii_r, 0, N*sizeof(double));
    S->exx_r[0] = 1.0; apply_projector(S, S->Gxx_xx, S->Gxy_xx, S->Gpi_xx);
    memset(S->exx_r, 0, N*sizeof(double)); memset(S->exy_r, 0, N*sizeof(double)); memset(S->eii_r, 0, N*sizeof(double));
    S->exy_r[0] = 1.0; apply_projector(S, S->Gxx_xy, S->Gxy_xy, S->Gpi_xy);
    memset(S->exx_r, 0, N*sizeof(double)); memset(S->exy_r, 0, N*sizeof(double)); memset(S->eii_r, 0, N*sizeof(double));
    S->eii_r[0] = 1.0; apply_projector(S, S->Gxx_ii, S->Gxy_ii, S->Gpi_ii);
    memset(S->exx_r, 0, N*sizeof(double)); memset(S->exy_r, 0, N*sizeof(double)); memset(S->eii_r, 0, N*sizeof(double));
    /* Small random force-balanced initial stress? Zero is fine (steady state reached after transient). */
}

static void free_sim(Sim *S) {
    free(S->Pxx); free(S->Pxy); free(S->Pii);
    free(S->P12); free(S->P1i); free(S->P2i);
    free(S->sxx); free(S->sxy); free(S->Pi);
    free(S->exx_r); free(S->exx_i); free(S->exy_r); free(S->exy_i);
    free(S->eii_r); free(S->eii_i);
    free(S->dxx_r); free(S->dxx_i); free(S->dxy_r); free(S->dxy_i);
    free(S->dii_r); free(S->dii_i);
    free(S->xi_to_xx); free(S->xi_to_xy); free(S->xi_to_pi);
    free(S->xi_pl_xx); free(S->xi_pl_xy); free(S->xi_pl_pi);
    free(S->ev_div); free(S->ev_apop); free(S->ev_pl);
    free(S->perm);
    free(S->fft_bitrev); free(S->fft_wr); free(S->fft_wi);
    free(S->Gxx_xx); free(S->Gxy_xx); free(S->Gpi_xx);
    free(S->Gxx_xy); free(S->Gxy_xy); free(S->Gpi_xy);
    free(S->Gxx_ii); free(S->Gxy_ii); free(S->Gpi_ii);
    free(S->ev_list); free(S->ev_ex); free(S->ev_ey); free(S->ev_ei);
}

/* Fast sparse direct update using precomputed Green tables */
static void apply_direct_events(Sim *S, int nev, double *out_xx, double *out_xy, double *out_pi) {
    int L = S->L, N = S->N, mask = L - 1;
    memset(out_xx, 0, N * sizeof(double));
    memset(out_xy, 0, N * sizeof(double));
    if (out_pi) memset(out_pi, 0, N * sizeof(double));
    for (int k = 0; k < nev; k++) {
        int site = S->ev_list[k];
        int ix0 = site & mask, iy0 = site / L;
        double ex = S->ev_ex[k], ey = S->ev_ey[k], ei = S->ev_ei[k];
        int hi = (ei != 0.0);
        int hx = (ex != 0.0), hy = (ey != 0.0);
        for (int iy = 0; iy < L; iy++) {
            int dy = (iy - iy0) & mask;
            int row_g = dy * L;
            int row_s = iy * L;
            double *ox = out_xx + row_s;
            double *oy = out_xy + row_s;
            double *op = out_pi ? (out_pi + row_s) : NULL;
            if (hx || hy) {
                const double *gxx = S->Gxx_xx + row_g, *gyx = S->Gxy_xx + row_g, *gpx = S->Gpi_xx + row_g;
                const double *gxy = S->Gxx_xy + row_g, *gyy = S->Gxy_xy + row_g, *gpy = S->Gpi_xy + row_g;
                for (int ix = 0; ix < L; ix++) {
                    int dx = (ix - ix0) & mask;
                    ox[ix] += ex * gxx[dx] + ey * gxy[dx];
                    oy[ix] += ex * gyx[dx] + ey * gyy[dx];
                    if (op) op[ix] += ex * gpx[dx] + ey * gpy[dx];
                }
            }
            if (hi) {
                const double *gxi = S->Gxx_ii + row_g, *gyi = S->Gxy_ii + row_g, *gpi = S->Gpi_ii + row_g;
                for (int ix = 0; ix < L; ix++) {
                    int dx = (ix - ix0) & mask;
                    ox[ix] += ei * gxi[dx];
                    oy[ix] += ei * gyi[dx];
                    if (op) op[ix] += ei * gpi[dx];
                }
            }
        }
    }
}

/* Compute delta_s = -P * e  (stored in xi_*_xx, xi_*_xy, xi_*_pi) */
static void apply_projector(Sim *S, double *out_xx, double *out_xy, double *out_pi) {
    int L = S->L, N = S->N;
    memset(S->exx_i, 0, N * sizeof(double));
    memset(S->exy_i, 0, N * sizeof(double));
    int has_iso = 0;
    for (int i = 0; i < N; i++) if (S->eii_r[i] != 0.0) { has_iso = 1; break; }
    if (has_iso) memset(S->eii_i, 0, N * sizeof(double));

    fft2d_fast(S, S->exx_r, S->exx_i, L, 0);
    fft2d_fast(S, S->exy_r, S->exy_i, L, 0);
    if (has_iso) fft2d_fast(S, S->eii_r, S->eii_i, L, 0);

    for (int i = 0; i < N; i++) {
        double exr = S->exx_r[i], exi = S->exx_i[i];
        double eyr = S->exy_r[i], eyi = S->exy_i[i];
        double eir = has_iso ? S->eii_r[i] : 0.0;
        double eii = has_iso ? S->eii_i[i] : 0.0;

        double pxx = S->Pxx[i], pxy = S->Pxy[i], pii = S->Pii[i];
        double p12 = S->P12[i], p1i = S->P1i[i], p2i = S->P2i[i];

        S->dxx_r[i] = -(pxx * exr + p12 * eyr + p1i * eir);
        S->dxx_i[i] = -(pxx * exi + p12 * eyi + p1i * eii);
        S->dxy_r[i] = -(p12 * exr + pxy * eyr + p2i * eir);
        S->dxy_i[i] = -(p12 * exi + pxy * eyi + p2i * eii);
        if (out_pi) {
            S->dii_r[i] = -(p1i * exr + p2i * eyr + pii * eir);
            S->dii_i[i] = -(p1i * exi + p2i * eyi + pii * eii);
        }
    }

    fft2d_fast(S, S->dxx_r, S->dxx_i, L, 1);
    fft2d_fast(S, S->dxy_r, S->dxy_i, L, 1);
    if (out_pi) fft2d_fast(S, S->dii_r, S->dii_i, L, 1);

    for (int i = 0; i < N; i++) {
        out_xx[i] = S->dxx_r[i];
        out_xy[i] = S->dxy_r[i];
        if (out_pi) out_pi[i] = (S->sqrt_mu > 0.0) ? (-S->dii_r[i] / S->sqrt_mu) : 0.0;
    }
}

static double elastic_energy(const Sim *S) {
    double E = 0.0;
    for (int i = 0; i < S->N; i++) {
        E += S->sxx[i] * S->sxx[i] + S->sxy[i] * S->sxy[i] + S->mu * S->Pi[i] * S->Pi[i];
    }
    return 0.5 * E;
}

static double check_force_balance_residual(Sim *S) {
    int N = S->N;
    for (int i = 0; i < N; i++) {
        S->exx_r[i] = S->sxx[i];
        S->exy_r[i] = S->sxy[i];
        S->eii_r[i] = -S->sqrt_mu * S->Pi[i];
    }
    double *txx = (double *)malloc(N * sizeof(double));
    double *txy = (double *)malloc(N * sizeof(double));
    double *tpi = (double *)malloc(N * sizeof(double));
    apply_projector(S, txx, txy, tpi); /* returns -P * s */
    double num = 0.0, den = 0.0;
    for (int i = 0; i < N; i++) {
        double dx = txx[i] + S->sxx[i];
        double dy = txy[i] + S->sxy[i];
        double dp = S->sqrt_mu * (tpi[i] + S->Pi[i]);
        num += dx * dx + dy * dy + dp * dp;
        den += S->sxx[i] * S->sxx[i] + S->sxy[i] * S->sxy[i] + S->mu * S->Pi[i] * S->Pi[i];
    }
    free(txx); free(txy); free(tpi);
    return (den > 0.0) ? sqrt(num / den) : sqrt(num);
}

/* ---------------- Unit Test ---------------- */
static int run_tests(int L, double mu) {
    Sim S;
    memset(&S, 0, sizeof(S));
    S.L = L; S.mu = mu; S.sigma_Y = 1.0; S.Pi_c = 2.0; S.stress_corr_q0 = 0;
    init_sim(&S);
    rng_seed(42);

    /* 1. Idempotency P^2 = P in Fourier space */
    double max_idem = 0.0;
    for (int i = 0; i < S.N; i++) {
        double p11 = S.Pxx[i]*S.Pxx[i] + S.P12[i]*S.P12[i] + S.P1i[i]*S.P1i[i];
        double p22 = S.P12[i]*S.P12[i] + S.Pxy[i]*S.Pxy[i] + S.P2i[i]*S.P2i[i];
        double p33 = S.P1i[i]*S.P1i[i] + S.P2i[i]*S.P2i[i] + S.Pii[i]*S.Pii[i];
        double e1 = fabs(p11 - S.Pxx[i]);
        double e2 = fabs(p22 - S.Pxy[i]);
        double e3 = fabs(p33 - S.Pii[i]);
        if (e1 > max_idem) max_idem = e1;
        if (e2 > max_idem) max_idem = e2;
        if (e3 > max_idem) max_idem = e3;
    }

    /* 2. Add random dipole field, verify force balance */
    for (int i = 0; i < 5; i++) {
        int idx = (int)(rng_u64() % S.N);
        S.exx_r[idx] += (rng_u01() - 0.5) * 2.0;
        S.exy_r[idx] += (rng_u01() - 0.5) * 2.0;
        S.eii_r[idx] += (rng_u01() - 0.5) * 2.0;
    }
    apply_projector(&S, S.sxx, S.sxy, S.Pi);
    double fb_res = check_force_balance_residual(&S);

    /* 3. Single passive relaxation at site idx: verify s_new[idx] = 0 and exact dE */
    int site = (L / 2) * L + (L / 2);
    S.sxx[site] += 0.0; /* already force-balanced */
    double sx0 = S.sxx[site], sy0 = S.sxy[site], p0 = S.Pi[site];
    double E0 = elastic_energy(&S);
    memset(S.exx_r, 0, S.N * sizeof(double));
    memset(S.exy_r, 0, S.N * sizeof(double));
    memset(S.eii_r, 0, S.N * sizeof(double));
    S.exx_r[site] = sx0 * S.inv_P0_xx;
    S.exy_r[site] = sy0 * S.inv_P0_xy;
    apply_projector(&S, S.xi_pl_xx, S.xi_pl_xy, S.xi_pl_pi);
    for (int i = 0; i < S.N; i++) {
        S.sxx[i] += S.xi_pl_xx[i];
        S.sxy[i] += S.xi_pl_xy[i];
        S.Pi[i]  += S.xi_pl_pi[i];
    }
    double E1 = elastic_energy(&S);
    double dE_num = E1 - E0;
    double dE_ana = -0.5 * (sx0 * sx0 * S.inv_P0_xx + sy0 * sy0 * S.inv_P0_xy);
    double site_res = hypot(S.sxx[site], S.sxy[site]);
    double pi_diff = fabs(S.Pi[site] - p0);

    /* 4. Single extrusion event at site: verify dPi = -2.0 and exact dE */
    double E2 = elastic_energy(&S);
    double pi_before = S.Pi[site];
    double dPi = 2.0;
    memset(S.exx_r, 0, S.N * sizeof(double));
    memset(S.exy_r, 0, S.N * sizeof(double));
    memset(S.eii_r, 0, S.N * sizeof(double));
    S.eii_r[site] = -S.sqrt_mu * dPi * S.inv_P0_ii;
    apply_projector(&S, S.xi_to_xx, S.xi_to_xy, S.xi_to_pi);
    for (int i = 0; i < S.N; i++) {
        S.sxx[i] += S.xi_to_xx[i];
        S.sxy[i] += S.xi_to_xy[i];
        S.Pi[i]  += S.xi_to_pi[i];
    }
    double E3 = elastic_energy(&S);
    double dE_ex_num = E3 - E2;
    double dE_ex_ana = -S.mu * dPi * S.inv_P0_ii * (pi_before - 0.5 * dPi);
    double dPi_err = fabs((S.Pi[site] - pi_before) + dPi);
    double fb_res2 = check_force_balance_residual(&S);

    /* 5. Check real-space far-field decay of single shear dipole e_xy = 1/P0_xy */
    memset(S.exx_r, 0, S.N * sizeof(double));
    memset(S.exy_r, 0, S.N * sizeof(double));
    memset(S.eii_r, 0, S.N * sizeof(double));
    S.exy_r[0] = S.inv_P0_xy;
    apply_projector(&S, S.xi_pl_xx, S.xi_pl_xy, S.xi_pl_pi);
    double D_el_xy = 0.0, D_el_xx = 0.0;
    for (int i = 1; i < S.N; i++) {
        D_el_xy += S.xi_pl_xy[i] * S.xi_pl_xy[i];
        D_el_xx += S.xi_pl_xx[i] * S.xi_pl_xx[i];
    }

    printf("TEST L=%d mu=%.3f P0=[%.5f, %.5f, %.5f]\n", L, mu, S.P0_xx, S.P0_xy, S.P0_ii);
    printf("  max|P^2-P|       = %.3e\n", max_idem);
    printf("  fb_res (dipole)  = %.3e\n", fb_res);
    printf("  fb_res (post)    = %.3e\n", fb_res2);
    printf("  site_res (pl)    = %.3e  pi_diff=%.3e\n", site_res, pi_diff);
    printf("  dE_pl  err       = %.3e  (num=%.6e ana=%.6e)\n", fabs(dE_num - dE_ana), dE_num, dE_ana);
    printf("  dPi_ex err       = %.3e\n", dPi_err);
    printf("  dE_ex  err       = %.3e  (num=%.6e ana=%.6e)\n", fabs(dE_ex_num - dE_ex_ana), dE_ex_num, dE_ex_ana);
    printf("  G_norm_xy(0)=%.5f sum_{r!=0} G_xy,xy^2=%.5f sum_{r!=0} G_xx,xy^2=%.5f\n",
           S.xi_pl_xy[0] * S.P0_xy, D_el_xy, D_el_xx);

    /* Also verify single isotropic dipole shear field sum_{r!=0} G_{xy,iso}^2 */
    memset(S.exx_r, 0, S.N * sizeof(double));
    memset(S.exy_r, 0, S.N * sizeof(double));
    memset(S.eii_r, 0, S.N * sizeof(double));
    S.eii_r[0] = -S.sqrt_mu * 1.0 * S.inv_P0_ii;
    apply_projector(&S, S.xi_to_xx, S.xi_to_xy, S.xi_to_pi);
    double D_iso_xy = 0.0, D_iso_xx = 0.0;
    for (int i = 1; i < S.N; i++) {
        D_iso_xy += S.xi_to_xy[i] * S.xi_to_xy[i];
        D_iso_xx += S.xi_to_xx[i] * S.xi_to_xx[i];
    }
    printf("  iso(dPi=1): sum_{r!=0} G_xy,iso^2=%.5f sum_{r!=0} G_xx,iso^2=%.5f Pi(0)=%.5f Pi(1)=%.5f\n",
           D_iso_xy, D_iso_xx, S.xi_to_pi[0], S.xi_to_pi[1]);

    /* 6. Verify direct real-space update == FFT projector */
    memset(S.exx_r, 0, S.N*sizeof(double));
    memset(S.exy_r, 0, S.N*sizeof(double));
    memset(S.eii_r, 0, S.N*sizeof(double));
    for (int k = 0; k < 4; k++) {
        int id = (int)(rng_u64() % S.N);
        double ex = rng_u01() - 0.5, ey = rng_u01() - 0.5, ei = rng_u01() - 0.5;
        S.ev_list[k] = id; S.ev_ex[k] = ex; S.ev_ey[k] = ey; S.ev_ei[k] = ei;
        S.exx_r[id] += ex; S.exy_r[id] += ey; S.eii_r[id] += ei;
    }
    apply_projector(&S, S.xi_to_xx, S.xi_to_xy, S.xi_to_pi);
    apply_direct_events(&S, 4, S.xi_pl_xx, S.xi_pl_xy, S.xi_pl_pi);
    double dir_err = 0.0;
    for (int i = 0; i < S.N; i++) {
        double e1 = fabs(S.xi_to_xx[i] - S.xi_pl_xx[i]);
        double e2 = fabs(S.xi_to_xy[i] - S.xi_pl_xy[i]);
        double e3 = fabs(S.xi_to_pi[i] - S.xi_pl_pi[i]);
        if (e1 > dir_err) dir_err = e1;
        if (e2 > dir_err) dir_err = e2;
        if (e3 > dir_err) dir_err = e3;
    }
    printf("  direct vs FFT    = %.3e\n", dir_err);

    free_sim(&S);
    return (max_idem < 1e-13 && fb_res < 1e-13 && fb_res2 < 1e-13 &&
            site_res < 1e-13 && fabs(dE_num - dE_ana) < 1e-12 &&
            dPi_err < 1e-13 && fabs(dE_ex_num - dE_ex_ana) < 1e-12 && dir_err < 1e-13) ? 0 : 1;
}

/* ---------------- Histogram helper (log-binned + linear) ---------------- */
#define NHIST_LOG 60
static const double LOG_MIN = 1e-4;
static const double LOG_MAX = 1e1;

static inline int log_bin(double abs_val) {
    if (abs_val < LOG_MIN) return -1;
    double l = (log(abs_val) - log(LOG_MIN)) / (log(LOG_MAX) - log(LOG_MIN)) * NHIST_LOG;
    int b = (int)floor(l);
    if (b >= NHIST_LOG) b = NHIST_LOG - 1;
    if (b < 0) return -1;
    return b;
}

/* Exact step function of the simulation */
static void step_sim(Sim *S, int *n_div, int *n_apop, int *n_pl, double *pl_strain_xy) {
    int N = S->N;
    double dt = S->dt;
    double p_pl = (dt / S->tau0);
    if (p_pl > 1.0) p_pl = 1.0;
    double p_k = S->k * dt;
    if (p_k > 1.0) p_k = 1.0;

    memset(S->ev_div, 0, N);
    memset(S->ev_apop, 0, N);
    memset(S->ev_pl, 0, N);

    /* 1. Elastic loading (constant gammadot) or growth (bal_ext) */
    if (S->protocol == 0) {
        double ds = S->gammadot * dt;
        for (int i = 0; i < N; i++) S->sxy[i] += ds;
    }
    if (S->model == MOD_BAL_EXT || S->model == MOD_BAL_EXT_SRD) {
        double dPi_g = (S->k * S->Pi_c * S->inv_P0_ii) * dt;
        for (int i = 0; i < N; i++) S->Pi[i] += dPi_g;
    }

    /* 2. Build turnover eigenstrain array */
    int nd = 0, na = 0;
    memset(S->exx_r, 0, N * sizeof(double));
    memset(S->exy_r, 0, N * sizeof(double));
    memset(S->eii_r, 0, N * sizeof(double));

    int do_turnover = (S->model != MOD_PASSIVE && S->model != MOD_IND_GAUSS && S->model != MOD_IND_GAUSS_FB);
    if (S->model == MOD_IND_GAUSS) {
        double sd = sqrt(2.0 * S->D_to_in * dt);
        double sd_pi = (S->D_iso_in > 0.0) ? sqrt(2.0 * S->D_iso_in * dt) : 0.0;
        for (int i = 0; i < N; i++) {
            double gx = S->scalar_mode ? 0.0 : (sd * rng_gauss());
            double gy = sd * rng_gauss();
            S->xi_to_xx[i] = gx;
            S->xi_to_xy[i] = gy;
            S->xi_to_pi[i] = S->scalar_mode ? 0.0 : (sd_pi * rng_gauss());
            S->sxx[i] += gx;
            S->sxy[i] += gy;
            S->Pi[i]  += S->xi_to_pi[i];
        }
    } else if (S->model == MOD_IND_GAUSS_FB) {
        /* Force-balanced Gaussian white eigenstrains matching exact bal_dipole variances! */
        double var_ex = (S->scalar_mode ? 0.0 : (S->k * dt * (S->d_div * S->d_div / 6.0) * S->inv_P0_xx * S->inv_P0_xx));
        double var_ey = S->k * dt * (S->d_div * S->d_div / (S->scalar_mode ? 3.0 : 6.0)) * S->inv_P0_xy * S->inv_P0_xy;
        double var_ei = S->k * dt * (2.0 * S->mu * S->d_iso * S->d_iso) * S->inv_P0_ii * S->inv_P0_ii;
        if (S->scalar_mode) var_ei = S->k * dt * (2.0 * S->d_iso * S->d_iso); /* P0_ii=1 in scalar */
        if (S->D_to_in > 0.0) {
            /* If user passes explicit --D_to, rescale uniformly to match D_to_xy = D_to_in */
            double sd_y = sqrt(2.0 * S->D_to_in * dt * S->inv_P0_xy);
            for (int i = 0; i < N; i++) {
                S->exx_r[i] = S->scalar_mode ? 0.0 : (sd_y * rng_gauss() * sqrt(S->inv_P0_xx / S->inv_P0_xy));
                S->exy_r[i] = sd_y * rng_gauss();
                S->eii_r[i] = 0.0;
            }
        } else {
            double sd_x = sqrt(var_ex), sd_y = sqrt(var_ey), sd_i = sqrt(var_ei);
            for (int i = 0; i < N; i++) {
                S->exx_r[i] = sd_x * rng_gauss();
                S->exy_r[i] = sd_y * rng_gauss();
                S->eii_r[i] = sd_i * rng_gauss();
            }
        }
        apply_projector(S, S->xi_to_xx, S->xi_to_xy, S->xi_to_pi);
        for (int i = 0; i < N; i++) {
            S->sxx[i] += S->xi_to_xx[i];
            S->sxy[i] += S->xi_to_xy[i];
            S->Pi[i]  += S->xi_to_pi[i];
        }
    } else if (S->model == MOD_MF_LEVY && S->scalar_mode) {
        /* Exact Lin-Wyart random-permutation mean-field EPM (zero spatial correlations, exact 1/r^2 Levy kicks) */
        memset(S->xi_to_xx, 0, N * sizeof(double));
        memset(S->xi_to_xy, 0, N * sizeof(double));
        memset(S->xi_to_pi, 0, N * sizeof(double));
        for (int i = 0; i < N; i++) {
            if (S->k > 0.0 && rng_u01() < p_k) {
                nd++; S->ev_div[i] = 1;
                double e = S->d_div * rng_u01() * (rng_u01() < 0.5 ? 1.0 : -1.0) * S->inv_P0_xy;
                double ei = S->d_iso * S->inv_P0_ii;
                int shift_g = (int)(rng_u64() % (uint64_t)(N - 1));
                /* Fast random permutation proxy: draw random multiplicative coprime stride + offset (full mixing across all N-1 off-site G values!) */
                uint64_t stride = 2 * (rng_u64() % (uint64_t)((N - 1) / 2)) + 1;
                while (stride % 2 == 0) stride++;
                /* Better: actual random target per distinct r using LCG mod N with odd stride (bijection on Z_N!) */
                uint64_t off_j = rng_u64() % (uint64_t)N;
                for (int r = 1; r < N; r++) {
                    int tgt = (int)((off_j + (uint64_t)r * stride) & (uint64_t)(N - 1));
                    S->xi_to_xy[tgt] += e * S->Gxy_xy[r] + ei * S->Gxy_ii[r];
                }
                S->xi_to_xy[i] += e * S->Gxy_xy[0];
            }
            if (S->k > 0.0 && rng_u01() < p_k) {
                na++; S->ev_apop[i] = 1;
                double ei = -S->d_iso * S->inv_P0_ii;
                uint64_t stride = 2 * (rng_u64() % (uint64_t)((N - 1) / 2)) + 1;
                uint64_t off_j = rng_u64() % (uint64_t)N;
                for (int r = 1; r < N; r++) {
                    int tgt = (int)((off_j + (uint64_t)r * stride) & (uint64_t)(N - 1));
                    S->xi_to_xy[tgt] += ei * S->Gxy_ii[r];
                }
            }
        }
        for (int i = 0; i < N; i++) S->sxy[i] += S->xi_to_xy[i];
    } else if (do_turnover) {
        for (int i = 0; i < N; i++) {
            /* Division */
            if (S->k > 0.0 && rng_u01() < p_k) {
                nd++;
                S->ev_div[i] = 1;
                if (S->model == MOD_BAL_RESET_BOTH || S->model == MOD_BAL_EXT_SRD) {
                    /* SRD: relax local shear stress */
                    if (!S->scalar_mode) S->exx_r[i] += S->sxx[i] * S->inv_P0_xx;
                    S->exy_r[i] += S->sxy[i] * S->inv_P0_xy;
                } else {
                    /* ROD: random shear dipole, zeta in [0, d_div], Phi in [0, 2pi) */
                    double zeta = S->d_div * rng_u01();
                    double phi = 2.0 * M_PI * rng_u01();
                    if (!S->scalar_mode) S->exx_r[i] += (zeta * cos(phi)) * S->inv_P0_xx;
                    S->exy_r[i] += (zeta * (S->scalar_mode ? (rng_u01() < 0.5 ? 1.0 : -1.0) : sin(phi))) * S->inv_P0_xy;
                }
                if (S->model == MOD_BAL_DIPOLE || S->model == MOD_BAL_RESET_SRA ||
                    S->model == MOD_BAL_RESET_BOTH || S->model == MOD_IND_SHUFFLED) {
                    /* isotropic growth dipole balancing apoptosis */
                    S->eii_r[i] += (S->scalar_mode ? 1.0 : S->sqrt_mu) * S->d_iso * S->inv_P0_ii;
                }
            }
            /* Apoptosis (random) or mechanically induced extrusion */
            if (S->model == MOD_BAL_DIPOLE || S->model == MOD_BAL_DIPOLE_NODIVISO ||
                S->model == MOD_IND_SHUFFLED) {
                if (S->k > 0.0 && rng_u01() < p_k) {
                    na++;
                    S->ev_apop[i] = 1;
                    S->eii_r[i] -= (S->scalar_mode ? 1.0 : S->sqrt_mu) * S->d_iso * S->inv_P0_ii;
                }
            } else if (S->model == MOD_BAL_RESET_SRA || S->model == MOD_BAL_RESET_BOTH) {
                if (S->k > 0.0 && rng_u01() < p_k) {
                    na++;
                    S->ev_apop[i] = 1;
                    if (!S->scalar_mode) S->exx_r[i] += S->sxx[i] * S->inv_P0_xx;
                    S->exy_r[i] += S->sxy[i] * S->inv_P0_xy;
                    S->eii_r[i] -= (S->scalar_mode ? 1.0 : S->sqrt_mu) * S->d_iso * S->inv_P0_ii;
                }
            } else if (S->model == MOD_BAL_EXT || S->model == MOD_BAL_EXT_SRD) {
                if (S->Pi[i] >= S->Pi_c && rng_u01() < p_pl) {
                    na++;
                    S->ev_apop[i] = 1;
                    S->eii_r[i] -= S->sqrt_mu * S->Pi_c * S->inv_P0_ii;
                }
            }
        }
        if (nd + na > 0) {
            int nt = 0;
            int thresh = (S->L <= 64) ? 16 : ((S->L <= 128) ? 24 : 32);
            for (int i = 0; i < N && nt <= thresh; i++) {
                if (S->exx_r[i] != 0.0 || S->exy_r[i] != 0.0 || S->eii_r[i] != 0.0) {
                    S->ev_list[nt] = i;
                    S->ev_ex[nt] = S->exx_r[i];
                    S->ev_ey[nt] = S->exy_r[i];
                    S->ev_ei[nt] = S->eii_r[i];
                    nt++;
                }
            }
            if (nt <= thresh) {
                apply_direct_events(S, nt, S->xi_to_xx, S->xi_to_xy, S->xi_to_pi);
            } else {
                apply_projector(S, S->xi_to_xx, S->xi_to_xy, S->xi_to_pi);
            }
            if (S->model == MOD_IND_SHUFFLED || S->model == MOD_IND_SHUFFLED_ROD) {
                /* Fisher-Yates permutation: exact same marginal kick distribution, zero spatial/causal correlation */
                for (int i = N - 1; i > 0; i--) {
                    int j = (int)(rng_u64() % (uint64_t)(i + 1));
                    int tmp = S->perm[i]; S->perm[i] = S->perm[j]; S->perm[j] = tmp;
                }
                for (int i = 0; i < N; i++) {
                    int p = S->perm[i];
                    S->dxx_r[i] = S->xi_to_xx[p];
                    S->dxy_r[i] = S->xi_to_xy[p];
                    S->dii_r[i] = S->xi_to_pi[p];
                }
                memcpy(S->xi_to_xx, S->dxx_r, N * sizeof(double));
                memcpy(S->xi_to_xy, S->dxy_r, N * sizeof(double));
                memcpy(S->xi_to_pi, S->dii_r, N * sizeof(double));
                memset(S->ev_div, 0, N);
                memset(S->ev_apop, 0, N);
                for (int i = 0; i < N; i++) {
                    /* Randomly tag turnover sites for sanity check of correlation = 0 */
                    if (rng_u01() < p_k) S->ev_div[i] = 1;
                }
            }
            for (int i = 0; i < N; i++) {
                S->sxx[i] += S->xi_to_xx[i];
                S->sxy[i] += S->xi_to_xy[i];
                if (!S->scalar_mode) S->Pi[i] += S->xi_to_pi[i];
            }
        } else {
            memset(S->xi_to_xx, 0, N * sizeof(double));
            memset(S->xi_to_xy, 0, N * sizeof(double));
            memset(S->xi_to_pi, 0, N * sizeof(double));
        }
    } else {
        memset(S->xi_to_xx, 0, N * sizeof(double));
        memset(S->xi_to_xy, 0, N * sizeof(double));
        memset(S->xi_to_pi, 0, N * sizeof(double));
    }

    /* 3. Plastic rearrangements (passive yield surface s_xx^2 + s_xy^2 >= sigma_Y^2) */
    int np = 0;
    double d_eps_pl_xy = 0.0;
    double sY2 = S->sigma_Y * S->sigma_Y;
    memset(S->exx_r, 0, N * sizeof(double));
    memset(S->exy_r, 0, N * sizeof(double));
    memset(S->eii_r, 0, N * sizeof(double));
    for (int i = 0; i < N; i++) {
        double s2 = S->sxx[i] * S->sxx[i] + S->sxy[i] * S->sxy[i];
        if (s2 >= sY2 && rng_u01() < p_pl) {
            np++;
            S->ev_pl[i] = 1;
            double ex = S->scalar_mode ? 0.0 : (S->sxx[i] * S->inv_P0_xx);
            double ey = S->sxy[i] * S->inv_P0_xy;
            S->exx_r[i] = ex;
            S->exy_r[i] = ey;
            d_eps_pl_xy += ey;
        }
    }
    if (np > 0) {
        if (S->model == MOD_MF_LEVY && S->scalar_mode) {
            memset(S->xi_pl_xx, 0, N * sizeof(double));
            memset(S->xi_pl_xy, 0, N * sizeof(double));
            memset(S->xi_pl_pi, 0, N * sizeof(double));
            for (int i = 0; i < N; i++) {
                if (!S->ev_pl[i]) continue;
                double e = S->exy_r[i];
                uint64_t stride = 2 * (rng_u64() % (uint64_t)((N - 1) / 2)) + 1;
                uint64_t off_j = rng_u64() % (uint64_t)N;
                for (int r = 1; r < N; r++) {
                    int tgt = (int)((off_j + (uint64_t)r * stride) & (uint64_t)(N - 1));
                    S->xi_pl_xy[tgt] += e * S->Gxy_xy[r];
                }
                S->xi_pl_xy[i] += e * S->Gxy_xy[0];
            }
            for (int i = 0; i < N; i++) S->sxy[i] += S->xi_pl_xy[i];
        } else {
        int thresh = (S->L <= 64) ? 16 : ((S->L <= 128) ? 24 : 32);
        if (np <= thresh) {
            int k = 0;
            for (int i = 0; i < N && k < np; i++) {
                if (S->ev_pl[i]) {
                    S->ev_list[k] = i;
                    S->ev_ex[k] = S->exx_r[i];
                    S->ev_ey[k] = S->exy_r[i];
                    S->ev_ei[k] = 0.0;
                    k++;
                }
            }
            apply_direct_events(S, np, S->xi_pl_xx, S->xi_pl_xy, S->xi_pl_pi);
        } else {
            apply_projector(S, S->xi_pl_xx, S->xi_pl_xy, S->xi_pl_pi);
        }
        for (int i = 0; i < N; i++) {
            S->sxx[i] += S->xi_pl_xx[i];
            S->sxy[i] += S->xi_pl_xy[i];
            if (!S->scalar_mode) S->Pi[i] += S->xi_pl_pi[i];
        }
        }
    } else {
        memset(S->xi_pl_xx, 0, N * sizeof(double));
        memset(S->xi_pl_xy, 0, N * sizeof(double));
        memset(S->xi_pl_pi, 0, N * sizeof(double));
    }

    /* In const stress mode (protocol==1), maintain macroscopic sxy = sigma_imposed */
    if (S->protocol == 1) {
        double sum_xy = 0.0, sum_xx = 0.0;
        for (int i = 0; i < N; i++) { sum_xy += S->sxy[i]; sum_xx += S->sxx[i]; }
        double sh_xy = S->sigma_imposed - sum_xy / (double)N;
        double sh_xx = -sum_xx / (double)N;
        for (int i = 0; i < N; i++) { S->sxy[i] += sh_xy; S->sxx[i] += sh_xx; }
    }

    *n_div = nd;
    *n_apop = na;
    *n_pl = np;
    *pl_strain_xy = d_eps_pl_xy / (double)N;
}

/* ---------------- Main driver ---------------- */
static void print_usage(void) {
    fprintf(stderr,
        "Usage: epm_tissue [options]\n"
        "  --test                 Run unit tests (force balance, energy dissipation, propagator)\n"
        "  --model NAME           passive|rod_only|bal_dipole|bal_dipole_noiso|bal_reset_sra|\n"
        "                         bal_reset_both|bal_ext|bal_ext_srd|ind_gauss|ind_shuffled|ind_shuffled_rod\n"
        "  --protocol STR         strain (default) | stress\n"
        "  --L INT                lattice size (power of 2, default 64)\n"
        "  --mu FLOAT             2K/K_bar (default 1.0)\n"
        "  --gammadot FLOAT       shear rate (strain control)\n"
        "  --sigma FLOAT          imposed shear stress (stress control)\n"
        "  --k FLOAT              turnover rate per block (default 0.0)\n"
        "  --dt FLOAT             time step (default 0.1)\n"
        "  --d_div FLOAT          ROD dipole amplitude cutoff (default 1.0)\n"
        "  --d_iso FLOAT          isotropic dipole pressure jump (default 1.0)\n"
        "  --D_to FLOAT           active noise diffusion for ind_gauss\n"
        "  --D_iso FLOAT          isotropic noise diffusion for ind_gauss\n"
        "  --t_eq FLOAT           equilibration time (default 2000)\n"
        "  --t_meas FLOAT         measurement time (default 4000)\n"
        "  --seed INT             RNG seed (default 1)\n"
        "  --nblocks INT          number of time blocks for SEM (default 10)\n"
        "  --corr_out FILE        write space-time correlations + kick histograms to FILE\n"
        "  --lag_out FILE         write fast long-lag diffusivities, stress ACF, Fano factors & energy balance\n"
        "  --lags INT_LIST        comma-separated lags in steps for multi-lag dist/cov (e.g. 1,10,100)\n"
        "  --max_tlag INT         max time lag in correlation sampling units (default 10)\n"
        "  --sample_stride INT    steps between correlation/hist samples (default 1)\n"
        "  --aval                 (stress control) measure avalanche sizes between quiescent states\n"
    );
}

int main(int argc, char **argv) {
    Sim S;
    memset(&S, 0, sizeof(S));
    S.L = 64; S.mu = 1.0; S.tau0 = 1.0; S.sigma_Y = 1.0; S.Pi_c = 2.0;
    S.dt = 0.1; S.d_div = 1.0; S.d_iso = 1.0;
    S.model = MOD_BAL_DIPOLE;
    S.protocol = 0;
    double t_eq = 2000.0, t_meas = 4000.0;
    uint64_t seed = 1;
    int nblocks = 10;
    int do_test = 0;
    const char *corr_out = NULL;
    const char *lag_out = NULL;
    int sample_stride = 1;
    int max_tlag = 10;
    int lags_steps[24] = {1, 5, 20, 100, 500};
    int nlags = 0;
    int do_aval = 0;

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--test")) do_test = 1;
        else if (!strcmp(argv[i], "--scalar")) S.scalar_mode = 1;
        else if (!strcmp(argv[i], "--model") && i+1 < argc) S.model = parse_model(argv[++i]);
        else if (!strcmp(argv[i], "--protocol") && i+1 < argc) {
            i++;
            S.protocol = (!strcmp(argv[i], "stress")) ? 1 : 0;
        }
        else if (!strcmp(argv[i], "--L") && i+1 < argc) S.L = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--mu") && i+1 < argc) S.mu = atof(argv[++i]);
        else if (!strcmp(argv[i], "--gammadot") && i+1 < argc) S.gammadot = atof(argv[++i]);
        else if (!strcmp(argv[i], "--sigma") && i+1 < argc) S.sigma_imposed = atof(argv[++i]);
        else if (!strcmp(argv[i], "--k") && i+1 < argc) S.k = atof(argv[++i]);
        else if (!strcmp(argv[i], "--dt") && i+1 < argc) S.dt = atof(argv[++i]);
        else if (!strcmp(argv[i], "--d_div") && i+1 < argc) S.d_div = atof(argv[++i]);
        else if (!strcmp(argv[i], "--d_iso") && i+1 < argc) S.d_iso = atof(argv[++i]);
        else if (!strcmp(argv[i], "--D_to") && i+1 < argc) S.D_to_in = atof(argv[++i]);
        else if (!strcmp(argv[i], "--D_iso") && i+1 < argc) S.D_iso_in = atof(argv[++i]);
        else if (!strcmp(argv[i], "--t_eq") && i+1 < argc) t_eq = atof(argv[++i]);
        else if (!strcmp(argv[i], "--t_meas") && i+1 < argc) t_meas = atof(argv[++i]);
        else if (!strcmp(argv[i], "--seed") && i+1 < argc) seed = strtoull(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "--nblocks") && i+1 < argc) nblocks = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--corr_out") && i+1 < argc) corr_out = argv[++i];
        else if (!strcmp(argv[i], "--lag_out") && i+1 < argc) lag_out = argv[++i];
        else if (!strcmp(argv[i], "--sample_stride") && i+1 < argc) sample_stride = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--max_tlag") && i+1 < argc) max_tlag = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--aval")) do_aval = 1;
        else if (!strcmp(argv[i], "--lags") && i+1 < argc) {
            char *p = argv[++i];
            nlags = 0;
            while (p && *p && nlags < 24) {
                lags_steps[nlags++] = atoi(p);
                p = strchr(p, ',');
                if (p) p++;
            }
        }
        else { print_usage(); return 1; }
    }

    if (do_test) {
        int rc = 0;
        rc |= run_tests(32, 1.0);
        rc |= run_tests(64, 0.5);
        rc |= run_tests(64, 1.0);
        printf("UNIT TESTS: %s\n", rc == 0 ? "PASS" : "FAIL");
        return rc;
    }

    /* Fix typo check: in step_sim above S.inv_P0_xx -> S->inv_P0_xx handled below */
    if (S.protocol == 1) S.stress_corr_q0 = 1;
    init_sim(&S);
    rng_seed(seed);

    /* Special quasistatic avalanche mode in stress control */
    if (do_aval && S.protocol == 1) {
        /* Execute one turnover event, then relax all unstable blocks until stable */
        int L = S.L, N = S.N;
        double sigma_imp = S.sigma_imposed;
        for (int i = 0; i < N; i++) S.sxy[i] = sigma_imp;
        long n_eq_div = (long)t_eq;
        long n_meas_div = (long)t_meas;
        long sum_S = 0, sum_S2 = 0, total_div = 0;
        double hist_S[80]; memset(hist_S, 0, sizeof(hist_S));
        double hist_x[60]; memset(hist_x, 0, sizeof(hist_x));
        long count_x = 0;
        int *unstable = (int *)malloc(N * sizeof(int));
        int *in_list = (int *)calloc(N, sizeof(int));

        /* Precompute real-space single-site Green table for fast quasistatic avalanches */
        double *Gxx_xx = (double *)malloc(N * sizeof(double));
        double *Gxy_xx = (double *)malloc(N * sizeof(double));
        double *Gxx_xy = (double *)malloc(N * sizeof(double));
        double *Gxy_xy = (double *)malloc(N * sizeof(double));
        double *Gxx_ii = (double *)malloc(N * sizeof(double));
        double *Gxy_ii = (double *)malloc(N * sizeof(double));
        double *Gpi_xx = (double *)malloc(N * sizeof(double));
        double *Gpi_xy = (double *)malloc(N * sizeof(double));
        double *Gpi_ii = (double *)malloc(N * sizeof(double));

        memset(S.exx_r, 0, N*sizeof(double)); memset(S.exy_r, 0, N*sizeof(double)); memset(S.eii_r, 0, N*sizeof(double));
        S.exx_r[0] = S.inv_P0_xx; apply_projector(&S, Gxx_xx, Gxy_xx, Gpi_xx);
        memset(S.exx_r, 0, N*sizeof(double)); memset(S.exy_r, 0, N*sizeof(double)); memset(S.eii_r, 0, N*sizeof(double));
        S.exy_r[0] = S.inv_P0_xy; apply_projector(&S, Gxx_xy, Gxy_xy, Gpi_xy);
        memset(S.exx_r, 0, N*sizeof(double)); memset(S.exy_r, 0, N*sizeof(double)); memset(S.eii_r, 0, N*sizeof(double));
        S.eii_r[0] = -S.sqrt_mu * S.inv_P0_ii; apply_projector(&S, Gxx_ii, Gxy_ii, Gpi_ii);

        long total_iters = n_eq_div + n_meas_div;
        for (long d = 0; d < total_iters; d++) {
            int site = (int)(rng_u64() % (uint64_t)N);
            int ix0 = site % L, iy0 = site / L;
            double ex = 0.0, ey = 0.0, ei = 0.0;
            if (S.model == MOD_ROD_ONLY || S.model == MOD_BAL_DIPOLE) {
                double zeta = S.d_div * rng_u01();
                double phi = 2.0 * M_PI * rng_u01();
                ex = zeta * cos(phi);
                ey = zeta * sin(phi);
            } else if (S.model == MOD_BAL_RESET_BOTH) {
                ex = S.sxx[site]; ey = S.sxy[site];
            } else if (S.model == MOD_BAL_RESET_SRA) {
                if (rng_u01() < 0.5) {
                    double zeta = S.d_div * rng_u01();
                    double phi = 2.0 * M_PI * rng_u01();
                    ex = zeta * cos(phi); ey = zeta * sin(phi);
                } else {
                    ex = S.sxx[site]; ey = S.sxy[site];
                }
            }
            if (S.model == MOD_BAL_DIPOLE || S.model == MOD_BAL_RESET_SRA || S.model == MOD_BAL_RESET_BOTH) {
                ei = (rng_u01() < 0.5 ? S.d_iso : -S.d_iso);
            }
            /* apply kick */
            for (int iy = 0; iy < L; iy++) {
                int dy = (iy - iy0 + L) & (L - 1);
                int row_g = dy * L, row_s = iy * L;
                for (int ix = 0; ix < L; ix++) {
                    int dx = (ix - ix0 + L) & (L - 1);
                    int g = row_g + dx, s = row_s + ix;
                    S.sxx[s] += ex * Gxx_xx[g] + ey * Gxx_xy[g] + ei * Gxx_ii[g];
                    S.sxy[s] += ex * Gxy_xx[g] + ey * Gxy_xy[g] + ei * Gxy_ii[g];
                }
            }
            /* Find unstable blocks */
            int nu = 0;
            for (int i = 0; i < N; i++) {
                if (S.sxx[i]*S.sxx[i] + S.sxy[i]*S.sxy[i] >= 1.0) {
                    unstable[nu++] = i; in_list[i] = 1;
                }
            }
            long S_av = 0;
            long max_av = 200000;
            while (nu > 0 && S_av < max_av) {
                int pick = (int)(rng_u64() % (uint64_t)nu);
                int u = unstable[pick];
                unstable[pick] = unstable[--nu];
                in_list[u] = 0;
                double ux = S.sxx[u], uy = S.sxy[u];
                if (ux*ux + uy*uy < 1.0) continue;
                int ux0 = u % L, uy0 = u / L;
                for (int iy = 0; iy < L; iy++) {
                    int dy = (iy - uy0 + L) & (L - 1);
                    int row_g = dy * L, row_s = iy * L;
                    for (int ix = 0; ix < L; ix++) {
                        int dx = (ix - ux0 + L) & (L - 1);
                        int g = row_g + dx, s = row_s + ix;
                        S.sxx[s] += ux * Gxx_xx[g] + uy * Gxx_xy[g];
                        S.sxy[s] += ux * Gxy_xx[g] + uy * Gxy_xy[g];
                        if (!in_list[s] && S.sxx[s]*S.sxx[s] + S.sxy[s]*S.sxy[s] >= 1.0) {
                            unstable[nu++] = s; in_list[s] = 1;
                        }
                    }
                }
                S_av++;
            }
            if (d >= n_eq_div) {
                total_div++;
                sum_S += S_av;
                sum_S2 += S_av * S_av;
                if (S_av > 0) {
                    int b = (int)floor(log((double)S_av) / log(100000.0) * 80.0);
                    if (b >= 0 && b < 80) hist_S[b] += 1.0;
                } else hist_S[0] += 0.0;
                if ((d - n_eq_div) % 50 == 0) {
                    for (int i = 0; i < N; i++) {
                        double x = 1.0 - hypot(S.sxx[i], S.sxy[i]);
                        if (x > 0) {
                            int b = log_bin(x);
                            if (b >= 0) hist_x[b] += 1.0;
                            count_x++;
                        }
                    }
                }
            }
        }
        double mean_S = (double)sum_S / (double)total_div;
        double var_S = (double)sum_S2 / (double)total_div - mean_S * mean_S;
        printf("AVAL model=%d L=%d sigma=%.5f d_div=%.3f d_iso=%.3f ndiv=%ld mean_S=%.5f std_S=%.5f\n",
               S.model, S.L, sigma_imp, S.d_div, S.d_iso, total_div, mean_S, sqrt(fmax(0.0, var_S)));
        if (corr_out) {
            FILE *fp = fopen(corr_out, "w");
            fprintf(fp, "# P(x) log bins from 1e-4 to 10 (NHIST_LOG=%d), count_x=%ld\n", NHIST_LOG, count_x);
            for (int b = 0; b < NHIST_LOG; b++) {
                double x0 = LOG_MIN * pow(LOG_MAX / LOG_MIN, (double)b / NHIST_LOG);
                double x1 = LOG_MIN * pow(LOG_MAX / LOG_MIN, (double)(b+1) / NHIST_LOG);
                double xc = sqrt(x0 * x1);
                double px = hist_x[b] / ((double)count_x * (x1 - x0));
                fprintf(fp, "px %.6e %.6e %.0f\n", xc, px, hist_x[b]);
            }
            fprintf(fp, "# rho(S) log bins from 1 to 1e5 (80 bins), total_div=%ld\n", total_div);
            for (int b = 0; b < 80; b++) {
                double s0 = pow(100000.0, (double)b / 80.0);
                double s1 = pow(100000.0, (double)(b+1) / 80.0);
                double sc = sqrt(s0 * s1);
                double ps = hist_S[b] / ((double)total_div * (s1 - s0));
                fprintf(fp, "ps %.6e %.6e %.0f\n", sc, ps, hist_S[b]);
            }
            fclose(fp);
        }
        free(unstable); free(in_list);
        free(Gxx_xx); free(Gxy_xx); free(Gxx_xy); free(Gxy_xy);
        free(Gxx_ii); free(Gxy_ii); free(Gpi_xx); free(Gpi_xy); free(Gpi_ii);
        free_sim(&S);
        return 0;
    }

    long n_eq = (long)llround(t_eq / S.dt);
    long n_meas = (long)llround(t_meas / S.dt);
    long blk_len = (n_meas >= nblocks && nblocks > 1) ? (n_meas / nblocks) : n_meas;

    /* Equilibration */
    for (long t = 0; t < n_eq; t++) {
        int nd, na, np; double eps_pl;
        step_sim(&S, &nd, &na, &np, &eps_pl);
    }

    /* Accumulators */
    int N = S.N, L = S.L;
    double *blk_sig = (double *)calloc(nblocks, sizeof(double));
    double *blk_gam = (double *)calloc(nblocks, sizeof(double));
    double *blk_dto = (double *)calloc(nblocks, sizeof(double));
    double *blk_dpl = (double *)calloc(nblocks, sizeof(double));
    double *blk_cov = (double *)calloc(nblocks, sizeof(double));
    double *blk_dtot = (double *)calloc(nblocks, sizeof(double));
    double *blk_kd = (double *)calloc(nblocks, sizeof(double));
    double *blk_ka = (double *)calloc(nblocks, sizeof(double));
    double *blk_gdot_pl = (double *)calloc(nblocks, sizeof(double));
    double *blk_pi = (double *)calloc(nblocks, sizeof(double));
    long *blk_cnt = (long *)calloc(nblocks, sizeof(long));

    double sum_sig = 0.0, sum_sig2 = 0.0;
    double sum_gam = 0.0, sum_kd = 0.0, sum_ka = 0.0, sum_gpl = 0.0;
    double sum_pi = 0.0, sum_pi2 = 0.0;
    double sum_to_xy2 = 0.0, sum_to_xx2 = 0.0, sum_to_pi2 = 0.0;
    double sum_pl_xy2 = 0.0, sum_pl_xx2 = 0.0, sum_pl_pi2 = 0.0;
    double sum_cov_xy = 0.0, sum_cov_xx = 0.0, sum_cov_pi = 0.0;
    double sum_tot_xy2 = 0.0, sum_tot_xx2 = 0.0;
    double sum_to_xy4 = 0.0, sum_pl_xy4 = 0.0, sum_tot_xy4 = 0.0;
    double sum_Sig_to2 = 0.0, sum_Sig_pl2 = 0.0, sum_Sig_cov = 0.0;
    double sum_s2_mean = 0.0, sum_sxy_pl = 0.0;
    long n_pl_total = 0;

    /* Optional correlation & histogram arrays */
    double *hist_to = NULL, *hist_pl = NULL, *hist_tot = NULL, *hist_x = NULL, *hist_xbar = NULL;
    double *hist_to_lag[24] = {0}, *hist_pl_lag[24] = {0}, *hist_tot_lag[24] = {0};
    double *lag_ring_to[24] = {0}, *lag_ring_pl[24] = {0};
    double *lag_var_to = NULL, *lag_var_pl = NULL, *lag_cov = NULL, *lag_var_tot = NULL;
    double *lag_k4_to = NULL, *lag_k4_pl = NULL, *lag_k4_tot = NULL;
    long *lag_cnt = NULL;
    /* Track cumulative per-site displacement for multi-lag stats */
    double *cum_to = NULL, *cum_pl = NULL;

    /* Fast long-lag / energy-balance / ACF / Fano diagnostic (--lag_out) */
    int n_xlags = 0;
    int xlag_W[24] = {0}, xlag_stride[24] = {0}, xlag_R[24] = {0}, xlag_rlen[24] = {0};
    int xlag_pos[24] = {0};
    long xlag_snaps[24] = {0}, xlag_cnt[24] = {0};
    double *xcum_to_xy = NULL, *xcum_to_xx = NULL, *xcum_to_pi = NULL;
    double *xcum_pl_xy = NULL, *xcum_pl_xx = NULL, *xcum_pl_pi = NULL;
    double *xcum_ex_xy = NULL, *xcum_nap = NULL, *xcum_npl = NULL;
    double *x_ex_xx = NULL, *x_ex_xy = NULL, *x_ex_pi = NULL;
    double **xr_to_xy[24] = {0}, **xr_to_xx[24] = {0}, **xr_to_pi[24] = {0};
    double **xr_pl_xy[24] = {0}, **xr_pl_xx[24] = {0}, **xr_pl_pi[24] = {0};
    double **xr_ex_xy[24] = {0}, **xr_nap[24] = {0}, **xr_npl[24] = {0};
    double **xr_sxy[24] = {0}, **xr_sxx[24] = {0}, **xr_pi[24] = {0};
    double xacc_to_xy_raw[24] = {0}, xacc_to_xy_c[24] = {0}, xacc_to_xx_c[24] = {0}, xacc_to_pi_c[24] = {0};
    double xacc_pl_xy_raw[24] = {0}, xacc_pl_xy_c[24] = {0}, xacc_pl_xx_c[24] = {0}, xacc_pl_pi_c[24] = {0};
    double xacc_cov_xy_c[24] = {0}, xacc_tot_xy_c[24] = {0};
    double xacc_ex_xy_c[24] = {0}, xacc_rod_xy_c[24] = {0}, xacc_rod_ex_c[24] = {0};
    double xacc_nap_v[24] = {0}, xacc_nap_m[24] = {0}, xacc_npl_v[24] = {0}, xacc_npl_m[24] = {0};
    double xacc_csxy[24] = {0}, xacc_csxx[24] = {0}, xacc_cpi[24] = {0};
    double xsum_vsxy = 0.0, xsum_vsxx = 0.0, xsum_vpi = 0.0;
    double xe_shear = 0.0, xe_growth = 0.0, xe_to_bare = 0.0, xe_to_fb = 0.0, xe_pl_diss = 0.0;
    double xdPi_over_sum = 0.0; long xdPi_over_cnt = 0;
    double *last_pl_t = NULL, *last_ap_t = NULL;
    double wt_pl_s1 = 0.0, wt_pl_s2 = 0.0, wt_ap_s1 = 0.0, wt_ap_s2 = 0.0;
    long wt_pl_cnt = 0, wt_ap_cnt = 0;
    if (lag_out) {
        static const int def_xlags[16] = {1, 5, 10, 20, 50, 100, 200, 350, 500, 1000, 2000, 5000, 10000, 20000, 40000, 80000};
        if (nlags > 0) {
            for (int l = 0; l < nlags && n_xlags < 24; l++) {
                if (lags_steps[l] <= n_meas) xlag_W[n_xlags++] = lags_steps[l];
            }
        } else {
            for (int l = 0; l < 16; l++) {
                if (def_xlags[l] <= n_meas) xlag_W[n_xlags++] = def_xlags[l];
            }
        }
        xcum_to_xy = (double *)calloc(N, sizeof(double));
        xcum_to_xx = (double *)calloc(N, sizeof(double));
        xcum_to_pi = (double *)calloc(N, sizeof(double));
        xcum_pl_xy = (double *)calloc(N, sizeof(double));
        xcum_pl_xx = (double *)calloc(N, sizeof(double));
        xcum_pl_pi = (double *)calloc(N, sizeof(double));
        xcum_ex_xy = (double *)calloc(N, sizeof(double));
        xcum_nap   = (double *)calloc(N, sizeof(double));
        xcum_npl   = (double *)calloc(N, sizeof(double));
        x_ex_xx = (double *)calloc(N, sizeof(double));
        x_ex_xy = (double *)calloc(N, sizeof(double));
        x_ex_pi = (double *)calloc(N, sizeof(double));
        last_pl_t = (double *)malloc(N * sizeof(double));
        last_ap_t = (double *)malloc(N * sizeof(double));
        for (int i = 0; i < N; i++) { last_pl_t[i] = -1.0; last_ap_t[i] = -1.0; }
        double m_sxy0 = 0.0, m_sxx0 = 0.0, m_pi0 = 0.0;
        for (int i = 0; i < N; i++) { m_sxy0 += S.sxy[i]; m_sxx0 += S.sxx[i]; m_pi0 += S.Pi[i]; }
        m_sxy0 /= (double)N; m_sxx0 /= (double)N; m_pi0 /= (double)N;
        for (int l = 0; l < n_xlags; l++) {
            int W = xlag_W[l];
            int R = 1;
            if (W >= 4 && (W % 4) == 0) R = 4;
            else if (W >= 5 && (W % 5) == 0) R = 5;
            else if (W >= 2 && (W % 2) == 0) R = 2;
            xlag_R[l] = R;
            xlag_stride[l] = W / R;
            xlag_rlen[l] = R + 1;
            int rl = xlag_rlen[l];
            xr_to_xy[l] = (double **)malloc(rl * sizeof(double *));
            xr_to_xx[l] = (double **)malloc(rl * sizeof(double *));
            xr_to_pi[l] = (double **)malloc(rl * sizeof(double *));
            xr_pl_xy[l] = (double **)malloc(rl * sizeof(double *));
            xr_pl_xx[l] = (double **)malloc(rl * sizeof(double *));
            xr_pl_pi[l] = (double **)malloc(rl * sizeof(double *));
            xr_ex_xy[l] = (double **)malloc(rl * sizeof(double *));
            xr_nap[l]   = (double **)malloc(rl * sizeof(double *));
            xr_npl[l]   = (double **)malloc(rl * sizeof(double *));
            xr_sxy[l]   = (double **)malloc(rl * sizeof(double *));
            xr_sxx[l]   = (double **)malloc(rl * sizeof(double *));
            xr_pi[l]    = (double **)malloc(rl * sizeof(double *));
            for (int r = 0; r < rl; r++) {
                xr_to_xy[l][r] = (double *)calloc(N, sizeof(double));
                xr_to_xx[l][r] = (double *)calloc(N, sizeof(double));
                xr_to_pi[l][r] = (double *)calloc(N, sizeof(double));
                xr_pl_xy[l][r] = (double *)calloc(N, sizeof(double));
                xr_pl_xx[l][r] = (double *)calloc(N, sizeof(double));
                xr_pl_pi[l][r] = (double *)calloc(N, sizeof(double));
                xr_ex_xy[l][r] = (double *)calloc(N, sizeof(double));
                xr_nap[l][r]   = (double *)calloc(N, sizeof(double));
                xr_npl[l][r]   = (double *)calloc(N, sizeof(double));
                xr_sxy[l][r]   = (double *)calloc(N, sizeof(double));
                xr_sxx[l][r]   = (double *)calloc(N, sizeof(double));
                xr_pi[l][r]    = (double *)calloc(N, sizeof(double));
            }
            /* Seed slot 0 at t=0 (post-equilibration) */
            for (int i = 0; i < N; i++) {
                xr_sxy[l][0][i] = S.sxy[i] - m_sxy0;
                xr_sxx[l][0][i] = S.sxx[i] - m_sxx0;
                xr_pi[l][0][i]  = S.Pi[i]  - m_pi0;
            }
            xlag_pos[l] = 1 % rl;
            xlag_snaps[l] = 1;
        }
    }

    /* Space-time FFT cross-correlation accumulators: [tlag][idx] */
    double *corr_to_pl = NULL, *corr_pl_to = NULL, *corr_to_to = NULL, *corr_pl_pl = NULL;
    double *evcorr_div_pl = NULL, *evcorr_apop_pl = NULL, *evcorr_pl_pl = NULL, *evcorr_to_pl = NULL;
    double *evcorr_pl_div = NULL, *evcorr_pl_apop = NULL;
    /* Ring buffer of past FFTs for time-lagged cross-correlations */
    double **rb_to_r = NULL, **rb_to_i = NULL, **rb_pl_r = NULL, **rb_pl_i = NULL;
    double **rb_ediv_r = NULL, **rb_ediv_i = NULL, **rb_eap_r = NULL, **rb_eap_i = NULL, **rb_epl_r = NULL, **rb_epl_i = NULL;
    double *mac_to = NULL, *mac_pl = NULL;
    double *mac_corr_to_pl = NULL, *mac_corr_pl_to = NULL, *mac_corr_to_to = NULL, *mac_corr_pl_pl = NULL;
    int rb_len = max_tlag + 1;
    long n_corr_samples = 0;
    long n_px_samples = 0, n_pxb_samples = 0;
    long *corr_t_cnt = NULL;
    /* Also accumulate local kick correlation at r=0 from exact step buffers */
    double *tmp_r = NULL, *tmp_i = NULL;

    if (corr_out) {
        hist_to  = (double *)calloc(NHIST_LOG, sizeof(double));
        hist_pl  = (double *)calloc(NHIST_LOG, sizeof(double));
        hist_tot = (double *)calloc(NHIST_LOG, sizeof(double));
        hist_x   = (double *)calloc(NHIST_LOG, sizeof(double));
        hist_xbar = (double *)calloc(NHIST_LOG, sizeof(double));
        if (nlags > 0) {
            cum_to = (double *)calloc(N, sizeof(double));
            cum_pl = (double *)calloc(N, sizeof(double));
            lag_var_to = (double *)calloc(nlags, sizeof(double));
            lag_var_pl = (double *)calloc(nlags, sizeof(double));
            lag_cov    = (double *)calloc(nlags, sizeof(double));
            lag_var_tot= (double *)calloc(nlags, sizeof(double));
            lag_k4_to  = (double *)calloc(nlags, sizeof(double));
            lag_k4_pl  = (double *)calloc(nlags, sizeof(double));
            lag_k4_tot = (double *)calloc(nlags, sizeof(double));
            lag_cnt    = (long *)calloc(nlags, sizeof(long));
            for (int l = 0; l < nlags; l++) {
                hist_to_lag[l]  = (double *)calloc(NHIST_LOG, sizeof(double));
                hist_pl_lag[l]  = (double *)calloc(NHIST_LOG, sizeof(double));
                hist_tot_lag[l] = (double *)calloc(NHIST_LOG, sizeof(double));
                /* Snapshot of cum_to/cum_pl every lags_steps[l] steps */
                lag_ring_to[l]  = (double *)calloc(N, sizeof(double));
                lag_ring_pl[l]  = (double *)calloc(N, sizeof(double));
            }
        }
        corr_to_pl = (double *)calloc((size_t)rb_len * N, sizeof(double));
        corr_pl_to = (double *)calloc((size_t)rb_len * N, sizeof(double));
        corr_to_to = (double *)calloc((size_t)rb_len * N, sizeof(double));
        corr_pl_pl = (double *)calloc((size_t)rb_len * N, sizeof(double));
        evcorr_div_pl  = (double *)calloc((size_t)rb_len * N, sizeof(double));
        evcorr_apop_pl = (double *)calloc((size_t)rb_len * N, sizeof(double));
        evcorr_pl_pl   = (double *)calloc((size_t)rb_len * N, sizeof(double));
        evcorr_to_pl   = (double *)calloc((size_t)rb_len * N, sizeof(double));
        evcorr_pl_div  = (double *)calloc((size_t)rb_len * N, sizeof(double));
        evcorr_pl_apop = (double *)calloc((size_t)rb_len * N, sizeof(double));
        corr_t_cnt = (long *)calloc(rb_len, sizeof(long));

        rb_to_r   = (double **)malloc(rb_len * sizeof(double *));
        rb_to_i   = (double **)malloc(rb_len * sizeof(double *));
        rb_pl_r   = (double **)malloc(rb_len * sizeof(double *));
        rb_pl_i   = (double **)malloc(rb_len * sizeof(double *));
        rb_ediv_r = (double **)malloc(rb_len * sizeof(double *));
        rb_ediv_i = (double **)malloc(rb_len * sizeof(double *));
        rb_eap_r  = (double **)malloc(rb_len * sizeof(double *));
        rb_eap_i  = (double **)malloc(rb_len * sizeof(double *));
        rb_epl_r  = (double **)malloc(rb_len * sizeof(double *));
        rb_epl_i  = (double **)malloc(rb_len * sizeof(double *));
        for (int s = 0; s < rb_len; s++) {
            rb_to_r[s]   = (double *)calloc(N, sizeof(double));
            rb_to_i[s]   = (double *)calloc(N, sizeof(double));
            rb_pl_r[s]   = (double *)calloc(N, sizeof(double));
            rb_pl_i[s]   = (double *)calloc(N, sizeof(double));
            rb_ediv_r[s] = (double *)calloc(N, sizeof(double));
            rb_ediv_i[s] = (double *)calloc(N, sizeof(double));
            rb_eap_r[s]  = (double *)calloc(N, sizeof(double));
            rb_eap_i[s]  = (double *)calloc(N, sizeof(double));
            rb_epl_r[s]  = (double *)calloc(N, sizeof(double));
            rb_epl_i[s]  = (double *)calloc(N, sizeof(double));
        }
        mac_to = (double *)calloc(rb_len, sizeof(double));
        mac_pl = (double *)calloc(rb_len, sizeof(double));
        mac_corr_to_pl = (double *)calloc(rb_len, sizeof(double));
        mac_corr_pl_to = (double *)calloc(rb_len, sizeof(double));
        mac_corr_to_to = (double *)calloc(rb_len, sizeof(double));
        mac_corr_pl_pl = (double *)calloc(rb_len, sizeof(double));
        tmp_r = (double *)calloc(N, sizeof(double));
        tmp_i = (double *)calloc(N, sizeof(double));
    }

    int rb_pos = 0;
    long samp_idx = 0;
    /* Accumulated coarse-grained step increments between sample_stride samples */
    double *acc_to = corr_out ? (double *)calloc(N, sizeof(double)) : NULL;
    double *acc_pl = corr_out ? (double *)calloc(N, sizeof(double)) : NULL;
    double *acc_ediv = corr_out ? (double *)calloc(N, sizeof(double)) : NULL;
    double *acc_eap  = corr_out ? (double *)calloc(N, sizeof(double)) : NULL;
    double *acc_epl  = corr_out ? (double *)calloc(N, sizeof(double)) : NULL;

    /* Measurement loop */
    double inv_N = 1.0 / (double)N;
    double inv_dt = 1.0 / S.dt;
    for (long t = 0; t < n_meas; t++) {
        int nd, na, np; double eps_pl;
        step_sim(&S, &nd, &na, &np, &eps_pl);

        int b = (int)(t / blk_len);
        if (b >= nblocks) b = nblocks - 1;

        double msig = 0.0, mpi = 0.0, ms2 = 0.0;
        double mto_xy = 0.0, mpl_xy = 0.0;
        double s_to_xy2 = 0.0, s_to_xx2 = 0.0, s_to_pi2 = 0.0;
        double s_pl_xy2 = 0.0, s_pl_xx2 = 0.0, s_pl_pi2 = 0.0;
        double s_cov_xy = 0.0, s_cov_xx = 0.0, s_cov_pi = 0.0;
        double s_tot_xy2 = 0.0, s_tot_xx2 = 0.0;
        double s_to_xy4 = 0.0, s_pl_xy4 = 0.0, s_tot_xy4 = 0.0;

        for (int i = 0; i < N; i++) {
            double sx = S.sxx[i], sy = S.sxy[i], pi = S.Pi[i];
            msig += sy;
            mpi  += pi;
            ms2  += sx * sx + sy * sy;

            double tx = S.xi_to_xx[i], ty = S.xi_to_xy[i], tp = S.xi_to_pi[i];
            double px = S.xi_pl_xx[i], py = S.xi_pl_xy[i], pp = S.xi_pl_pi[i];
            double bx = tx + px, by = ty + py;

            mto_xy += ty; mpl_xy += py;
            s_to_xy2 += ty * ty; s_to_xx2 += tx * tx; s_to_pi2 += tp * tp;
            s_pl_xy2 += py * py; s_pl_xx2 += px * px; s_pl_pi2 += pp * pp;
            s_cov_xy += ty * py; s_cov_xx += tx * px; s_cov_pi += tp * pp;
            s_tot_xy2 += by * by; s_tot_xx2 += bx * bx;
            s_to_xy4 += ty * ty * ty * ty;
            s_pl_xy4 += py * py * py * py;
            s_tot_xy4 += by * by * by * by;

            if (corr_out) {
                acc_to[i] += ty;
                acc_pl[i] += py;
                acc_ediv[i] += (double)S.ev_div[i];
                acc_eap[i]  += (double)S.ev_apop[i];
                acc_epl[i]  += (double)S.ev_pl[i];
                if (nlags > 0) {
                    cum_to[i] += ty;
                    cum_pl[i] += py;
                }
            }
        }
        msig *= inv_N; mpi *= inv_N; ms2 *= inv_N;
        mto_xy *= inv_N; mpl_xy *= inv_N;
        s_to_xy2 *= inv_N; s_to_xx2 *= inv_N; s_to_pi2 *= inv_N;
        s_pl_xy2 *= inv_N; s_pl_xx2 *= inv_N; s_pl_pi2 *= inv_N;
        s_cov_xy *= inv_N; s_cov_xx *= inv_N; s_cov_pi *= inv_N;
        s_tot_xy2 *= inv_N; s_tot_xx2 *= inv_N;
        s_to_xy4 *= inv_N; s_pl_xy4 *= inv_N; s_tot_xy4 *= inv_N;

        double gam = (double)np * inv_N * inv_dt;
        double kd_e = (double)nd * inv_N * inv_dt;
        double ka_e = (double)na * inv_N * inv_dt;
        double gpl = eps_pl * inv_dt;

        sum_sig += msig; sum_sig2 += msig * msig;
        sum_pi  += mpi;  sum_pi2  += mpi * mpi;
        sum_gam += gam; sum_kd += kd_e; sum_ka += ka_e; sum_gpl += gpl;
        sum_to_xy2 += s_to_xy2; sum_to_xx2 += s_to_xx2; sum_to_pi2 += s_to_pi2;
        sum_pl_xy2 += s_pl_xy2; sum_pl_xx2 += s_pl_xx2; sum_pl_pi2 += s_pl_pi2;
        sum_cov_xy += s_cov_xy; sum_cov_xx += s_cov_xx; sum_cov_pi += s_cov_pi;
        sum_tot_xy2 += s_tot_xy2; sum_tot_xx2 += s_tot_xx2;
        sum_to_xy4 += s_to_xy4; sum_pl_xy4 += s_pl_xy4; sum_tot_xy4 += s_tot_xy4;
        sum_Sig_to2 += mto_xy * mto_xy;
        sum_Sig_pl2 += mpl_xy * mpl_xy;
        sum_Sig_cov += mto_xy * mpl_xy;
        sum_s2_mean += ms2;
        n_pl_total += np;

        blk_sig[b] += msig;
        blk_gam[b] += gam;
        blk_dto[b] += 0.5 * s_to_xy2 * inv_dt;
        blk_dpl[b] += 0.5 * s_pl_xy2 * inv_dt;
        blk_cov[b] += 0.5 * s_cov_xy * inv_dt;
        blk_dtot[b] += 0.5 * s_tot_xy2 * inv_dt;
        blk_kd[b] += kd_e;
        blk_ka[b] += ka_e;
        blk_gdot_pl[b] += gpl;
        blk_pi[b] += mpi;
        blk_cnt[b]++;

        /* Fast long-lag / energy-balance / ACF / Fano update (--lag_out) */
        if (lag_out) {
            double ds_step = (S.protocol == 0) ? (S.gammadot * S.dt) : 0.0;
            double dPi_g_step = (S.model == MOD_BAL_EXT || S.model == MOD_BAL_EXT_SRD)
                                ? (S.k * S.Pi_c * S.inv_P0_ii * S.dt) : 0.0;
            /* Compute pure extrusion shear kick separately for bal_ext/bal_ext_srd */
            if ((S.model == MOD_BAL_EXT || S.model == MOD_BAL_EXT_SRD) && na > 0) {
                int thresh = (S.L <= 64) ? 16 : ((S.L <= 128) ? 24 : 32);
                if (na <= thresh) {
                    int kk = 0;
                    for (int i = 0; i < N && kk < na; i++) {
                        if (S.ev_apop[i]) {
                            S.ev_list[kk] = i;
                            S.ev_ex[kk] = 0.0;
                            S.ev_ey[kk] = 0.0;
                            S.ev_ei[kk] = -S.sqrt_mu * S.Pi_c * S.inv_P0_ii;
                            kk++;
                        }
                    }
                    apply_direct_events(&S, kk, x_ex_xx, x_ex_xy, x_ex_pi);
                } else {
                    memset(S.exx_r, 0, N * sizeof(double));
                    memset(S.exy_r, 0, N * sizeof(double));
                    memset(S.eii_r, 0, N * sizeof(double));
                    for (int i = 0; i < N; i++) {
                        if (S.ev_apop[i]) S.eii_r[i] = -S.sqrt_mu * S.Pi_c * S.inv_P0_ii;
                    }
                    apply_projector(&S, x_ex_xx, x_ex_xy, x_ex_pi);
                }
            } else if (S.model == MOD_BAL_EXT || S.model == MOD_BAL_EXT_SRD) {
                memset(x_ex_xy, 0, N * sizeof(double));
            }

            double e_sh_s = 0.0, e_gr_s = 0.0, e_tb_s = 0.0, e_tf_s = 0.0, e_pd_s = 0.0;
            double vsxy_s = 0.0, vsxx_s = 0.0, vpi_s = 0.0;
            double msxx = 0.0;
            for (int i = 0; i < N; i++) msxx += S.sxx[i];
            msxx *= inv_N;
            double t_now = (double)(t + 1) * S.dt;
            for (int i = 0; i < N; i++) {
                double tx = S.xi_to_xx[i], ty = S.xi_to_xy[i], tp = S.xi_to_pi[i];
                double px = S.xi_pl_xx[i], py = S.xi_pl_xy[i], pp = S.xi_pl_pi[i];
                double sx_pre_pl = S.sxx[i] - px, sy_pre_pl = S.sxy[i] - py, pi_pre_pl = S.Pi[i] - pp;
                double sx_pre_to = sx_pre_pl - tx, sy_pre_to = sy_pre_pl - ty, pi_pre_to = pi_pre_pl - tp;
                double sy_pre_ld = sy_pre_to - ds_step, pi_pre_ld = pi_pre_to - dPi_g_step;
                e_sh_s += sy_pre_ld * ds_step + 0.5 * ds_step * ds_step;
                e_gr_s += S.mu * (pi_pre_ld * dPi_g_step + 0.5 * dPi_g_step * dPi_g_step);
                e_tb_s += 0.5 * (tx * tx + ty * ty + S.mu * tp * tp);
                e_tf_s += sx_pre_to * tx + sy_pre_to * ty + S.mu * pi_pre_to * tp;
                e_pd_s -= (sx_pre_pl * px + sy_pre_pl * py + S.mu * pi_pre_pl * pp
                           + 0.5 * (px * px + py * py + S.mu * pp * pp));
                if ((S.model == MOD_BAL_EXT || S.model == MOD_BAL_EXT_SRD) && S.ev_apop[i]) {
                    xdPi_over_sum += (pi_pre_to - S.Pi_c);
                    xdPi_over_cnt++;
                }
                xcum_to_xy[i] += ty; xcum_to_xx[i] += tx; xcum_to_pi[i] += tp;
                xcum_pl_xy[i] += py; xcum_pl_xx[i] += px; xcum_pl_pi[i] += pp;
                if (S.model == MOD_BAL_EXT || S.model == MOD_BAL_EXT_SRD) xcum_ex_xy[i] += x_ex_xy[i];
                xcum_nap[i] += (double)S.ev_apop[i];
                xcum_npl[i] += (double)S.ev_pl[i];
                if (S.ev_pl[i]) {
                    if (last_pl_t[i] >= 0.0) {
                        double dt_w = t_now - last_pl_t[i];
                        wt_pl_s1 += dt_w; wt_pl_s2 += dt_w * dt_w; wt_pl_cnt++;
                    }
                    last_pl_t[i] = t_now;
                }
                if (S.ev_apop[i]) {
                    if (last_ap_t[i] >= 0.0) {
                        double dt_w = t_now - last_ap_t[i];
                        wt_ap_s1 += dt_w; wt_ap_s2 += dt_w * dt_w; wt_ap_cnt++;
                    }
                    last_ap_t[i] = t_now;
                }
                double dsy = S.sxy[i] - msig, dsx = S.sxx[i] - msxx, dpi = S.Pi[i] - mpi;
                vsxy_s += dsy * dsy; vsxx_s += dsx * dsx; vpi_s += dpi * dpi;
            }
            xe_shear += e_sh_s * inv_N * inv_dt;
            xe_growth += e_gr_s * inv_N * inv_dt;
            xe_to_bare += e_tb_s * inv_N * inv_dt;
            xe_to_fb += e_tf_s * inv_N * inv_dt;
            xe_pl_diss += e_pd_s * inv_N * inv_dt;
            xsum_vsxy += vsxy_s * inv_N;
            xsum_vsxx += vsxx_s * inv_N;
            xsum_vpi += vpi_s * inv_N;

            for (int l = 0; l < n_xlags; l++) {
                if ((t + 1) % xlag_stride[l] == 0) {
                    int rl = xlag_rlen[l];
                    int cur = xlag_pos[l];
                    if (xlag_snaps[l] >= xlag_R[l]) {
                        int old = (cur - xlag_R[l] + rl) % rl;
                        double m_txy = 0.0, m_txx = 0.0, m_tpi = 0.0;
                        double m_pxy = 0.0, m_pxx = 0.0, m_ppi = 0.0;
                        double m_ex = 0.0, m_nap = 0.0, m_npl = 0.0;
                        for (int i = 0; i < N; i++) {
                            m_txy += xcum_to_xy[i] - xr_to_xy[l][old][i];
                            m_txx += xcum_to_xx[i] - xr_to_xx[l][old][i];
                            m_tpi += xcum_to_pi[i] - xr_to_pi[l][old][i];
                            m_pxy += xcum_pl_xy[i] - xr_pl_xy[l][old][i];
                            m_pxx += xcum_pl_xx[i] - xr_pl_xx[l][old][i];
                            m_ppi += xcum_pl_pi[i] - xr_pl_pi[l][old][i];
                            m_ex  += xcum_ex_xy[i] - xr_ex_xy[l][old][i];
                            m_nap += xcum_nap[i]   - xr_nap[l][old][i];
                            m_npl += xcum_npl[i]   - xr_npl[l][old][i];
                        }
                        m_txy *= inv_N; m_txx *= inv_N; m_tpi *= inv_N;
                        m_pxy *= inv_N; m_pxx *= inv_N; m_ppi *= inv_N;
                        m_ex  *= inv_N; m_nap *= inv_N; m_npl *= inv_N;
                        double s_txy_r = 0.0, s_txy_c = 0.0, s_txx_c = 0.0, s_tpi_c = 0.0;
                        double s_pxy_r = 0.0, s_pxy_c = 0.0, s_pxx_c = 0.0, s_ppi_c = 0.0;
                        double s_cov_c = 0.0, s_tot_c = 0.0;
                        double s_ex_c = 0.0, s_rod_c = 0.0, s_rex_c = 0.0;
                        double s_nap_v = 0.0, s_npl_v = 0.0;
                        double s_csxy = 0.0, s_csxx = 0.0, s_cpi = 0.0;
                        for (int i = 0; i < N; i++) {
                            double dtxy = xcum_to_xy[i] - xr_to_xy[l][old][i];
                            double dtxx = xcum_to_xx[i] - xr_to_xx[l][old][i];
                            double dtpi = xcum_to_pi[i] - xr_to_pi[l][old][i];
                            double dpxy = xcum_pl_xy[i] - xr_pl_xy[l][old][i];
                            double dpxx = xcum_pl_xx[i] - xr_pl_xx[l][old][i];
                            double dppi = xcum_pl_pi[i] - xr_pl_pi[l][old][i];
                            double dex  = xcum_ex_xy[i] - xr_ex_xy[l][old][i];
                            double dnap = xcum_nap[i]   - xr_nap[l][old][i];
                            double dnpl = xcum_npl[i]   - xr_npl[l][old][i];
                            double ctxy = dtxy - m_txy, ctxx = dtxx - m_txx, ctpi = dtpi - m_tpi;
                            double cpxy = dpxy - m_pxy, cpxx = dpxx - m_pxx, cppi = dppi - m_ppi;
                            double cex = dex - m_ex, crod = ctxy - cex;
                            s_txy_r += dtxy * dtxy; s_txy_c += ctxy * ctxy;
                            s_txx_c += ctxx * ctxx; s_tpi_c += ctpi * ctpi;
                            s_pxy_r += dpxy * dpxy; s_pxy_c += cpxy * cpxy;
                            s_pxx_c += cpxx * cpxx; s_ppi_c += cppi * cppi;
                            s_cov_c += ctxy * cpxy;
                            s_tot_c += (ctxy + cpxy) * (ctxy + cpxy);
                            s_ex_c  += cex * cex; s_rod_c += crod * crod; s_rex_c += crod * cex;
                            s_nap_v += (dnap - m_nap) * (dnap - m_nap);
                            s_npl_v += (dnpl - m_npl) * (dnpl - m_npl);
                            s_csxy += (S.sxy[i] - msig) * xr_sxy[l][old][i];
                            s_csxx += (S.sxx[i] - msxx) * xr_sxx[l][old][i];
                            s_cpi  += (S.Pi[i]  - mpi)  * xr_pi[l][old][i];
                        }
                        xacc_to_xy_raw[l] += s_txy_r * inv_N;
                        xacc_to_xy_c[l]   += s_txy_c * inv_N;
                        xacc_to_xx_c[l]   += s_txx_c * inv_N;
                        xacc_to_pi_c[l]   += s_tpi_c * inv_N;
                        xacc_pl_xy_raw[l] += s_pxy_r * inv_N;
                        xacc_pl_xy_c[l]   += s_pxy_c * inv_N;
                        xacc_pl_xx_c[l]   += s_pxx_c * inv_N;
                        xacc_pl_pi_c[l]   += s_ppi_c * inv_N;
                        xacc_cov_xy_c[l]  += s_cov_c * inv_N;
                        xacc_tot_xy_c[l]  += s_tot_c * inv_N;
                        xacc_ex_xy_c[l]   += s_ex_c  * inv_N;
                        xacc_rod_xy_c[l]  += s_rod_c * inv_N;
                        xacc_rod_ex_c[l]  += s_rex_c * inv_N;
                        xacc_nap_v[l]     += s_nap_v * inv_N;
                        xacc_nap_m[l]     += m_nap;
                        xacc_npl_v[l]     += s_npl_v * inv_N;
                        xacc_npl_m[l]     += m_npl;
                        xacc_csxy[l]      += s_csxy  * inv_N;
                        xacc_csxx[l]      += s_csxx  * inv_N;
                        xacc_cpi[l]       += s_cpi   * inv_N;
                        xlag_cnt[l]++;
                    }
                    memcpy(xr_to_xy[l][cur], xcum_to_xy, N * sizeof(double));
                    memcpy(xr_to_xx[l][cur], xcum_to_xx, N * sizeof(double));
                    memcpy(xr_to_pi[l][cur], xcum_to_pi, N * sizeof(double));
                    memcpy(xr_pl_xy[l][cur], xcum_pl_xy, N * sizeof(double));
                    memcpy(xr_pl_xx[l][cur], xcum_pl_xx, N * sizeof(double));
                    memcpy(xr_pl_pi[l][cur], xcum_pl_pi, N * sizeof(double));
                    memcpy(xr_ex_xy[l][cur], xcum_ex_xy, N * sizeof(double));
                    memcpy(xr_nap[l][cur],   xcum_nap,   N * sizeof(double));
                    memcpy(xr_npl[l][cur],   xcum_npl,   N * sizeof(double));
                    for (int i = 0; i < N; i++) {
                        xr_sxy[l][cur][i] = S.sxy[i] - msig;
                        xr_sxx[l][cur][i] = S.sxx[i] - msxx;
                        xr_pi[l][cur][i]  = S.Pi[i]  - mpi;
                    }
                    xlag_pos[l] = (cur + 1) % rl;
                    xlag_snaps[l]++;
                }
            }
        }

        /* Multi-lag non-overlapping window distributions & variance decomposition */
        if (corr_out && nlags > 0) {
            for (int l = 0; l < nlags; l++) {
                if ((t + 1) % lags_steps[l] == 0) {
                    double vt = 0.0, vp = 0.0, vc = 0.0, vb = 0.0;
                    double k4t = 0.0, k4p = 0.0, k4b = 0.0;
                    for (int i = 0; i < N; i++) {
                        double dt_to = cum_to[i] - lag_ring_to[l][i];
                        double dt_pl = cum_pl[i] - lag_ring_pl[l][i];
                        double dt_tot = dt_to + dt_pl;
                        lag_ring_to[l][i] = cum_to[i];
                        lag_ring_pl[l][i] = cum_pl[i];
                        vt += dt_to * dt_to;
                        vp += dt_pl * dt_pl;
                        vc += dt_to * dt_pl;
                        vb += dt_tot * dt_tot;
                        double t2 = dt_to * dt_to, p2 = dt_pl * dt_pl, b2 = dt_tot * dt_tot;
                        k4t += t2 * t2; k4p += p2 * p2; k4b += b2 * b2;
                        int bt = log_bin(fabs(dt_to)); if (bt >= 0) hist_to_lag[l][bt] += 1.0;
                        int bp = log_bin(fabs(dt_pl)); if (bp >= 0) hist_pl_lag[l][bp] += 1.0;
                        int bb = log_bin(fabs(dt_tot)); if (bb >= 0) hist_tot_lag[l][bb] += 1.0;
                    }
                    lag_var_to[l] += vt * inv_N;
                    lag_var_pl[l] += vp * inv_N;
                    lag_cov[l]    += vc * inv_N;
                    lag_var_tot[l]+= vb * inv_N;
                    lag_k4_to[l]  += k4t * inv_N;
                    lag_k4_pl[l]  += k4p * inv_N;
                    lag_k4_tot[l] += k4b * inv_N;
                    lag_cnt[l]++;
                }
            }
        }

        /* Single-stride histograms & FFT space-time correlations */
        if (corr_out && ((t + 1) % sample_stride == 0)) {
            double mt = 0.0, mp = 0.0;
            for (int i = 0; i < N; i++) {
                double ty = acc_to[i], py = acc_pl[i];
                mt += ty; mp += py;
                int bt = log_bin(fabs(ty)); if (bt >= 0) hist_to[bt] += 1.0;
                int bp = log_bin(fabs(py)); if (bp >= 0) hist_pl[bp] += 1.0;
                int bb = log_bin(fabs(ty + py)); if (bb >= 0) hist_tot[bb] += 1.0;
                /* Store into ring buffer */
                rb_to_r[rb_pos][i] = ty; rb_to_i[rb_pos][i] = 0.0;
                rb_pl_r[rb_pos][i] = py; rb_pl_i[rb_pos][i] = 0.0;
                rb_ediv_r[rb_pos][i] = acc_ediv[i]; rb_ediv_i[rb_pos][i] = 0.0;
                rb_eap_r[rb_pos][i]  = acc_eap[i];  rb_eap_i[rb_pos][i]  = 0.0;
                rb_epl_r[rb_pos][i]  = acc_epl[i];  rb_epl_i[rb_pos][i]  = 0.0;
            }
            /* Subtract spatial mean for stress-kick connected correlations? Keep raw too (macroscopic tracked separately) */
            mt *= inv_N; mp *= inv_N;
            mac_to[rb_pos] = mt;
            mac_pl[rb_pos] = mp;

            /* FFT all 5 fields in current ring slot */
            fft2d(rb_to_r[rb_pos], rb_to_i[rb_pos], L, 0);
            fft2d(rb_pl_r[rb_pos], rb_pl_i[rb_pos], L, 0);
            fft2d(rb_ediv_r[rb_pos], rb_ediv_i[rb_pos], L, 0);
            fft2d(rb_eap_r[rb_pos], rb_eap_i[rb_pos], L, 0);
            fft2d(rb_epl_r[rb_pos], rb_epl_i[rb_pos], L, 0);

            /* Accumulate cross-spectra F_B(q, t) * conj(F_A(q, t - tlag)) -> C_{A,B}(r, tlag) */
            int max_l = (samp_idx < max_tlag) ? (int)samp_idx : max_tlag;
            for (int tl = 0; tl <= max_l; tl++) {
                int prev = (rb_pos - tl + rb_len) % rb_len;
                size_t off = (size_t)tl * N;
                for (int i = 0; i < N; i++) {
                    double Ar, Ai, Br, Bi;
                    /* to(t-tl) * pl(t) */
                    Ar = rb_to_r[prev][i]; Ai = rb_to_i[prev][i];
                    Br = rb_pl_r[rb_pos][i]; Bi = rb_pl_i[rb_pos][i];
                    corr_to_pl[off + i] += Br * Ar + Bi * Ai;
                    /* pl(t-tl) * to(t) */
                    Ar = rb_pl_r[prev][i]; Ai = rb_pl_i[prev][i];
                    Br = rb_to_r[rb_pos][i]; Bi = rb_to_i[rb_pos][i];
                    corr_pl_to[off + i] += Br * Ar + Bi * Ai;
                    /* to * to */
                    Ar = rb_to_r[prev][i]; Ai = rb_to_i[prev][i];
                    Br = rb_to_r[rb_pos][i]; Bi = rb_to_i[rb_pos][i];
                    corr_to_to[off + i] += Br * Ar + Bi * Ai;
                    /* pl * pl */
                    Ar = rb_pl_r[prev][i]; Ai = rb_pl_i[prev][i];
                    Br = rb_pl_r[rb_pos][i]; Bi = rb_pl_i[rb_pos][i];
                    corr_pl_pl[off + i] += Br * Ar + Bi * Ai;
                    /* Event correlations: ev_A(t-tl) * ev_B(t) */
                    double er_p = rb_epl_r[rb_pos][i], ei_p = rb_epl_i[rb_pos][i];
                    double dr_0 = rb_ediv_r[prev][i],  di_0 = rb_ediv_i[prev][i];
                    double ar_0 = rb_eap_r[prev][i],   ai_0 = rb_eap_i[prev][i];
                    double pr_0 = rb_epl_r[prev][i],   pi_0 = rb_epl_i[prev][i];
                    evcorr_div_pl[off + i]  += er_p * dr_0 + ei_p * di_0;
                    evcorr_apop_pl[off + i] += er_p * ar_0 + ei_p * ai_0;
                    evcorr_to_pl[off + i]   += er_p * (dr_0 + ar_0) + ei_p * (di_0 + ai_0);
                    evcorr_pl_pl[off + i]   += er_p * pr_0 + ei_p * pi_0;
                    double dr_p = rb_ediv_r[rb_pos][i], di_p = rb_ediv_i[rb_pos][i];
                    double ar_p = rb_eap_r[rb_pos][i],  ai_p = rb_eap_i[rb_pos][i];
                    evcorr_pl_div[off + i]  += dr_p * pr_0 + di_p * pi_0;
                    evcorr_pl_apop[off + i] += ar_p * pr_0 + ai_p * pi_0;
                }
                mac_corr_to_pl[tl] += mac_to[prev] * mac_pl[rb_pos];
                mac_corr_pl_to[tl] += mac_pl[prev] * mac_to[rb_pos];
                mac_corr_to_to[tl] += mac_to[prev] * mac_to[rb_pos];
                mac_corr_pl_pl[tl] += mac_pl[prev] * mac_pl[rb_pos];
                corr_t_cnt[tl]++;
            }

            /* Sample P(x) and P(xbar) every 10 samples to stay fast */
            if (samp_idx % 10 == 0) {
                for (int i = 0; i < N; i++) {
                    double x = S.sigma_Y - hypot(S.sxx[i], S.sxy[i]);
                    if (x > 0.0) {
                        int bx = log_bin(x); if (bx >= 0) hist_x[bx] += 1.0;
                        n_px_samples++;
                    }
                    double xb = S.Pi_c - S.Pi[i];
                    if (xb > 0.0) {
                        int bxb = log_bin(xb); if (bxb >= 0) hist_xbar[bxb] += 1.0;
                        n_pxb_samples++;
                    }
                }
            }

            memset(acc_to, 0, N * sizeof(double));
            memset(acc_pl, 0, N * sizeof(double));
            memset(acc_ediv, 0, N * sizeof(double));
            memset(acc_eap, 0, N * sizeof(double));
            memset(acc_epl, 0, N * sizeof(double));
            rb_pos = (rb_pos + 1) % rb_len;
            samp_idx++;
            n_corr_samples++;
        }
    }

    /* Compute block-averaged means and SEMs */
    double inv_m = 1.0 / (double)n_meas;
    double mean_sig = sum_sig * inv_m;
    double mean_pi  = sum_pi * inv_m;
    double mean_gam = sum_gam * inv_m;
    double mean_kd  = sum_kd * inv_m;
    double mean_ka  = sum_ka * inv_m;
    double mean_gpl = sum_gpl * inv_m;
    double D_to_xy  = 0.5 * sum_to_xy2 * inv_m * inv_dt;
    double D_to_xx  = 0.5 * sum_to_xx2 * inv_m * inv_dt;
    double D_to_pi  = 0.5 * sum_to_pi2 * inv_m * inv_dt;
    double D_pl_xy  = 0.5 * sum_pl_xy2 * inv_m * inv_dt;
    double D_pl_xx  = 0.5 * sum_pl_xx2 * inv_m * inv_dt;
    double D_pl_pi  = 0.5 * sum_pl_pi2 * inv_m * inv_dt;
    double C_xy     = 0.5 * sum_cov_xy * inv_m * inv_dt;
    double C_xx     = 0.5 * sum_cov_xx * inv_m * inv_dt;
    double C_pi     = 0.5 * sum_cov_pi * inv_m * inv_dt;
    double D_tot_xy = 0.5 * sum_tot_xy2 * inv_m * inv_dt;
    double D_tot_xx = 0.5 * sum_tot_xx2 * inv_m * inv_dt;
    double kurt_to  = (sum_to_xy2 > 0) ? (sum_to_xy4 * inv_m) / pow(sum_to_xy2 * inv_m, 2.0) - 3.0 : 0.0;
    double kurt_pl  = (sum_pl_xy2 > 0) ? (sum_pl_xy4 * inv_m) / pow(sum_pl_xy2 * inv_m, 2.0) - 3.0 : 0.0;
    double kurt_tot = (sum_tot_xy2 > 0) ? (sum_tot_xy4 * inv_m) / pow(sum_tot_xy2 * inv_m, 2.0) - 3.0 : 0.0;
    double rho_step = (sum_to_xy2 > 0 && sum_pl_xy2 > 0) ? (sum_cov_xy / sqrt(sum_to_xy2 * sum_pl_xy2)) : 0.0;
    double mac_rho0 = (sum_Sig_to2 > 0 && sum_Sig_pl2 > 0) ? (sum_Sig_cov / sqrt(sum_Sig_to2 * sum_Sig_pl2)) : 0.0;

    double sem_sig = 0.0, sem_gam = 0.0, sem_dto = 0.0, sem_dpl = 0.0, sem_cov = 0.0;
    int valid_b = 0;
    for (int b = 0; b < nblocks; b++) if (blk_cnt[b] > 0) valid_b++;
    if (valid_b > 1) {
        double v_sig = 0.0, v_gam = 0.0, v_dto = 0.0, v_dpl = 0.0, v_cov = 0.0;
        for (int b = 0; b < nblocks; b++) {
            if (blk_cnt[b] == 0) continue;
            double ib = 1.0 / (double)blk_cnt[b];
            double ds = blk_sig[b]*ib - mean_sig; v_sig += ds * ds;
            double dg = blk_gam[b]*ib - mean_gam; v_gam += dg * dg;
            double dt0 = blk_dto[b]*ib - D_to_xy; v_dto += dt0 * dt0;
            double dp0 = blk_dpl[b]*ib - D_pl_xy; v_dpl += dp0 * dp0;
            double dc0 = blk_cov[b]*ib - C_xy;    v_cov += dc0 * dc0;
        }
        double f = 1.0 / ((double)valid_b * (double)(valid_b - 1));
        sem_sig = sqrt(v_sig * f);
        sem_gam = sqrt(v_gam * f);
        sem_dto = sqrt(v_dto * f);
        sem_dpl = sqrt(v_dpl * f);
        sem_cov = sqrt(v_cov * f);
    }

    printf("RESULT model=%d L=%d mu=%.3f gdot=%.6e k=%.6e dt=%.4f d_div=%.3f d_iso=%.3f seed=%llu "
           "sigma=%.6f sem_sigma=%.6f Gamma=%.6e sem_Gamma=%.6e gdot_pl=%.6e "
           "kd_eff=%.6e ka_eff=%.6e mean_Pi=%.6f s2_mean=%.6f "
           "D_to_xy=%.6e sem_D_to=%.6e D_pl_xy=%.6e sem_D_pl=%.6e C_xy=%.6e sem_C=%.6e D_tot_xy=%.6e "
           "D_to_xx=%.6e D_pl_xx=%.6e C_xx=%.6e D_to_pi=%.6e D_pl_pi=%.6e C_pi=%.6e "
           "rho_step=%.6f mac_rho0=%.6f kurt_to=%.4f kurt_pl=%.4f kurt_tot=%.4f "
           "Sig_to2=%.6e Sig_pl2=%.6e Sig_cov=%.6e n_pl=%ld\n",
           S.model, S.L, S.mu, S.gammadot, S.k, S.dt, S.d_div, S.d_iso, (unsigned long long)seed,
           mean_sig, sem_sig, mean_gam, sem_gam, mean_gpl,
           mean_kd, mean_ka, mean_pi, sum_s2_mean * inv_m,
           D_to_xy, sem_dto, D_pl_xy, sem_dpl, C_xy, sem_cov, D_tot_xy,
           D_to_xx, D_pl_xx, C_xx, D_to_pi, D_pl_pi, C_pi,
           rho_step, mac_rho0, kurt_to, kurt_pl, kurt_tot,
           sum_Sig_to2 * inv_m, sum_Sig_pl2 * inv_m, sum_Sig_cov * inv_m, n_pl_total);

    /* Write detailed correlations & histograms */
    if (corr_out) {
        FILE *fp = fopen(corr_out, "w");
        if (!fp) { fprintf(stderr, "Cannot open %s\n", corr_out); return 1; }
        fprintf(fp, "# model=%d L=%d gdot=%.6e k=%.6e dt=%.4f d_div=%.3f d_iso=%.3f stride=%d max_tlag=%d n_corr=%ld\n",
                S.model, L, S.gammadot, S.k, S.dt, S.d_div, S.d_iso, sample_stride, max_tlag, n_corr_samples);
        fprintf(fp, "# summary sigma=%.6f Gamma=%.6e D_to_xy=%.6e D_pl_xy=%.6e C_xy=%.6e D_tot_xy=%.6e\n",
                mean_sig, mean_gam, D_to_xy, D_pl_xy, C_xy, D_tot_xy);

        /* Multi-lag variance decomposition */
        double stride_dt = sample_stride * S.dt;
        for (int l = 0; l < nlags; l++) {
            if (lag_cnt[l] == 0) continue;
            double il = 1.0 / (double)lag_cnt[l];
            double vt = lag_var_to[l]*il, vp = lag_var_pl[l]*il, vc = lag_cov[l]*il, vb = lag_var_tot[l]*il;
            double wdt = lags_steps[l] * S.dt;
            double kt = (vt > 0) ? (lag_k4_to[l]*il)/(vt*vt) - 3.0 : 0.0;
            double kp = (vp > 0) ? (lag_k4_pl[l]*il)/(vp*vp) - 3.0 : 0.0;
            double kb = (vb > 0) ? (lag_k4_tot[l]*il)/(vb*vb) - 3.0 : 0.0;
            double rho = (vt > 0 && vp > 0) ? vc / sqrt(vt * vp) : 0.0;
            fprintf(fp, "lagstat %d %.6e %ld %.6e %.6e %.6e %.6e %.6f %.4f %.4f %.4f\n",
                    lags_steps[l], wdt, lag_cnt[l], 0.5*vt/wdt, 0.5*vp/wdt, 0.5*vc/wdt, 0.5*vb/wdt, rho, kt, kp, kb);
            double norm_l = (double)lag_cnt[l] * (double)N;
            for (int b = 0; b < NHIST_LOG; b++) {
                double x0 = LOG_MIN * pow(LOG_MAX / LOG_MIN, (double)b / NHIST_LOG);
                double x1 = LOG_MIN * pow(LOG_MAX / LOG_MIN, (double)(b+1) / NHIST_LOG);
                double bw = x1 - x0;
                double xc = sqrt(x0 * x1);
                fprintf(fp, "hlag %d %.6e %.6e %.6e %.6e\n", l, xc,
                        hist_to_lag[l][b]/(norm_l*bw), hist_pl_lag[l][b]/(norm_l*bw), hist_tot_lag[l][b]/(norm_l*bw));
            }
        }

        /* Single-stride histograms & P(x), P(xbar) */
        double norm_h = (double)n_corr_samples * (double)N;
        for (int b = 0; b < NHIST_LOG; b++) {
            double x0 = LOG_MIN * pow(LOG_MAX / LOG_MIN, (double)b / NHIST_LOG);
            double x1 = LOG_MIN * pow(LOG_MAX / LOG_MIN, (double)(b+1) / NHIST_LOG);
            double bw = x1 - x0;
            double xc = sqrt(x0 * x1);
            fprintf(fp, "h1 %.6e %.6e %.6e %.6e\n", xc,
                    hist_to[b]/(norm_h*bw), hist_pl[b]/(norm_h*bw), hist_tot[b]/(norm_h*bw));
            fprintf(fp, "px %.6e %.6e %.6e\n", xc,
                    n_px_samples > 0 ? hist_x[b]/((double)n_px_samples*bw) : 0.0,
                    n_pxb_samples > 0 ? hist_xbar[b]/((double)n_pxb_samples*bw) : 0.0);
        }

        /* Inverse FFT all accumulated cross-spectra and write full r=0..L/2, phi=0,pi/4 + radial/harmonic averages */
        double *arrs[10] = {corr_to_pl, corr_pl_to, corr_to_to, corr_pl_pl,
                            evcorr_div_pl, evcorr_apop_pl, evcorr_to_pl, evcorr_pl_pl,
                            evcorr_pl_div, evcorr_pl_apop};
        const char *names[10] = {"cto_pl", "cpl_to", "cto_to", "cpl_pl",
                                 "ediv_pl", "eap_pl", "eto_pl", "epl_pl",
                                 "epl_div", "epl_ap"};
        for (int tl = 0; tl <= max_tlag; tl++) {
            if (corr_t_cnt[tl] == 0) continue;
            double norm_c = 1.0 / ((double)corr_t_cnt[tl] * (double)N);
            size_t off = (size_t)tl * N;
            fprintf(fp, "mac %d %.6e %.6e %.6e %.6e %.6e\n", tl, tl * stride_dt,
                    mac_corr_to_pl[tl] / corr_t_cnt[tl],
                    mac_corr_pl_to[tl] / corr_t_cnt[tl],
                    mac_corr_to_to[tl] / corr_t_cnt[tl],
                    mac_corr_pl_pl[tl] / corr_t_cnt[tl]);
            for (int a = 0; a < 10; a++) {
                for (int i = 0; i < N; i++) {
                    tmp_r[i] = arrs[a][off + i] * norm_c;
                    tmp_i[i] = 0.0;
                }
                fft2d(tmp_r, tmp_i, L, 1);
                /* Compute radial & angular harmonics (m=0, cos2, sin2, cos4, sin4) for r=1..min(24, L/2-1) */
                /* Note: for FFT cross-corr F_B*conj(F_A), index (dx,dy) is C_{A,B}(dx,dy)=<A(0)B(dx,dy)> */
                int rmax = (L / 2 - 1 < 24) ? (L / 2 - 1) : 24;
                double r_m0[26] = {0}, r_c2[26] = {0}, r_s2[26] = {0}, r_c4[26] = {0}, r_s4[26] = {0};
                int r_cnt[26] = {0};
                double w_c2[26]={0}, w_s2[26]={0}, w_c4[26]={0}, w_s4[26]={0};
                for (int iy = 0; iy < L; iy++) {
                    int dy = (iy <= L / 2) ? iy : iy - L;
                    for (int ix = 0; ix < L; ix++) {
                        int dx = (ix <= L / 2) ? ix : ix - L;
                        double r = hypot((double)dx, (double)dy);
                        int rb = (int)llround(r);
                        if (rb >= 1 && rb <= rmax) {
                            double val = tmp_r[iy * L + ix];
                            double ph = atan2((double)dy, (double)dx);
                            double c2 = cos(2*ph), s2 = sin(2*ph), c4 = cos(4*ph), s4 = sin(4*ph);
                            r_m0[rb] += val;
                            r_c2[rb] += val * c2; w_c2[rb] += c2 * c2;
                            r_s2[rb] += val * s2; w_s2[rb] += s2 * s2;
                            r_c4[rb] += val * c4; w_c4[rb] += c4 * c4;
                            r_s4[rb] += val * s4; w_s4[rb] += s4 * s4;
                            r_cnt[rb]++;
                        }
                    }
                }
                fprintf(fp, "c0 %s %d %.6e %.6e %.6e %.6e %.6e\n", names[a], tl, tl * stride_dt,
                        tmp_r[0], tmp_r[1], tmp_r[L], tmp_r[L + 1]);
                for (int rb = 1; rb <= rmax; rb++) {
                    if (r_cnt[rb] == 0) continue;
                    double m0 = r_m0[rb] / r_cnt[rb];
                    double c2 = w_c2[rb] > 1e-9 ? r_c2[rb] / w_c2[rb] : 0.0;
                    double s2 = w_s2[rb] > 1e-9 ? r_s2[rb] / w_s2[rb] : 0.0;
                    double c4 = w_c4[rb] > 1e-9 ? r_c4[rb] / w_c4[rb] : 0.0;
                    double s4 = w_s4[rb] > 1e-9 ? r_s4[rb] / w_s4[rb] : 0.0;
                    fprintf(fp, "cr %s %d %d %.6e %.6e %.6e %.6e %.6e\n", names[a], tl, rb, m0, c2, s2, c4, s4);
                }
            }
        }
        fclose(fp);
    }

    if (lag_out) {
        FILE *fp = fopen(lag_out, "w");
        if (!fp) { fprintf(stderr, "Cannot open %s\n", lag_out); return 1; }
        double vsxy_m = xsum_vsxy * inv_m, vsxx_m = xsum_vsxx * inv_m, vpi_m = xsum_vpi * inv_m;
        double e_sh = xe_shear * inv_m, e_gr = xe_growth * inv_m;
        double e_tb = xe_to_bare * inv_m, e_tf = xe_to_fb * inv_m, e_pd = xe_pl_diss * inv_m;
        double dPi_over = (xdPi_over_cnt > 0) ? (xdPi_over_sum / (double)xdPi_over_cnt) : 0.0;
        double wt_pl_m = (wt_pl_cnt > 0) ? (wt_pl_s1 / (double)wt_pl_cnt) : 0.0;
        double wt_pl_cv2 = (wt_pl_cnt > 0 && wt_pl_m > 0.0) ? ((wt_pl_s2 / (double)wt_pl_cnt) / (wt_pl_m * wt_pl_m) - 1.0) : 0.0;
        double wt_ap_m = (wt_ap_cnt > 0) ? (wt_ap_s1 / (double)wt_ap_cnt) : 0.0;
        double wt_ap_cv2 = (wt_ap_cnt > 0 && wt_ap_m > 0.0) ? ((wt_ap_s2 / (double)wt_ap_cnt) / (wt_ap_m * wt_ap_m) - 1.0) : 0.0;
        fprintf(fp, "# model=%d L=%d mu=%.3f gdot=%.6e k=%.6e dt=%.4f d_div=%.3f d_iso=%.3f seed=%llu t_meas=%.1f\n",
                S.model, L, S.mu, S.gammadot, S.k, S.dt, S.d_div, S.d_iso, (unsigned long long)seed, t_meas);
        fprintf(fp, "summary sigma=%.6f sem_sigma=%.6f Gamma=%.6e mean_Pi=%.6f dPi_over=%.6f var_sxy=%.6f var_sxx=%.6f var_Pi=%.6f\n",
                mean_sig, sem_sig, mean_gam, mean_pi, dPi_over, vsxy_m, vsxx_m, vpi_m);
        fprintf(fp, "energy e_shear=%.6e e_growth=%.6e e_to_bare=%.6e e_to_fb=%.6e e_to_net=%.6e e_tot=%.6e e_pl_diss=%.6e\n",
                e_sh, e_gr, e_tb, e_tf, e_tb + e_tf + e_gr, e_tb + e_tf + e_gr + e_sh, e_pd);
        fprintf(fp, "waittime wt_pl_mean=%.6f wt_pl_cv2=%.6f wt_pl_cnt=%ld wt_ap_mean=%.6f wt_ap_cv2=%.6f wt_ap_cnt=%ld\n",
                wt_pl_m, wt_pl_cv2, wt_pl_cnt, wt_ap_m, wt_ap_cv2, wt_ap_cnt);
        fprintf(fp, "# xlag steps wdt cnt Dto_xy_raw Dto_xy_c Dto_xx_c Dto_pi_c Dpl_xy_raw Dpl_xy_c Dpl_xx_c Dpl_pi_c C_xy_c Dtot_xy_c rho_c Dex_xy_c Drod_xy_c Crod_ex_c F_ex F_pl Csxy Csxx CPi\n");
        for (int l = 0; l < n_xlags; l++) {
            if (xlag_cnt[l] == 0) continue;
            double il = 1.0 / (double)xlag_cnt[l];
            double wdt = xlag_W[l] * S.dt;
            double inv2w = 0.5 / wdt;
            double dto_r = xacc_to_xy_raw[l] * il * inv2w;
            double dto_c = xacc_to_xy_c[l]   * il * inv2w;
            double dto_xx = xacc_to_xx_c[l]  * il * inv2w;
            double dto_pi = xacc_to_pi_c[l]  * il * inv2w;
            double dpl_r = xacc_pl_xy_raw[l] * il * inv2w;
            double dpl_c = xacc_pl_xy_c[l]   * il * inv2w;
            double dpl_xx = xacc_pl_xx_c[l]  * il * inv2w;
            double dpl_pi = xacc_pl_pi_c[l]  * il * inv2w;
            double cov_c = xacc_cov_xy_c[l]  * il * inv2w;
            double dtot_c = xacc_tot_xy_c[l] * il * inv2w;
            double rho_c = (dto_c > 0.0 && dpl_c > 0.0) ? (cov_c / sqrt(dto_c * dpl_c)) : 0.0;
            double dex_c = xacc_ex_xy_c[l]   * il * inv2w;
            double drod_c = xacc_rod_xy_c[l] * il * inv2w;
            double crex_c = xacc_rod_ex_c[l] * il * inv2w;
            double f_ex = (xacc_nap_m[l] > 0.0) ? (xacc_nap_v[l] / xacc_nap_m[l]) : 0.0;
            double f_pl = (xacc_npl_m[l] > 0.0) ? (xacc_npl_v[l] / xacc_npl_m[l]) : 0.0;
            double csxy = (vsxy_m > 0.0) ? (xacc_csxy[l] * il / vsxy_m) : 0.0;
            double csxx = (vsxx_m > 0.0) ? (xacc_csxx[l] * il / vsxx_m) : 0.0;
            double cpi  = (vpi_m  > 0.0) ? (xacc_cpi[l]  * il / vpi_m)  : 0.0;
            fprintf(fp, "xlag %d %.6e %ld %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6f %.6e %.6e %.6e %.6f %.6f %.6f %.6f %.6f\n",
                    xlag_W[l], wdt, xlag_cnt[l],
                    dto_r, dto_c, dto_xx, dto_pi,
                    dpl_r, dpl_c, dpl_xx, dpl_pi,
                    cov_c, dtot_c, rho_c,
                    dex_c, drod_c, crex_c,
                    f_ex, f_pl, csxy, csxx, cpi);
        }
        fclose(fp);
        free(xcum_to_xy); free(xcum_to_xx); free(xcum_to_pi);
        free(xcum_pl_xy); free(xcum_pl_xx); free(xcum_pl_pi);
        free(xcum_ex_xy); free(xcum_nap); free(xcum_npl);
        free(x_ex_xx); free(x_ex_xy); free(x_ex_pi);
        free(last_pl_t); free(last_ap_t);
        for (int l = 0; l < n_xlags; l++) {
            for (int r = 0; r < xlag_rlen[l]; r++) {
                free(xr_to_xy[l][r]); free(xr_to_xx[l][r]); free(xr_to_pi[l][r]);
                free(xr_pl_xy[l][r]); free(xr_pl_xx[l][r]); free(xr_pl_pi[l][r]);
                free(xr_ex_xy[l][r]); free(xr_nap[l][r]); free(xr_npl[l][r]);
                free(xr_sxy[l][r]); free(xr_sxx[l][r]); free(xr_pi[l][r]);
            }
            free(xr_to_xy[l]); free(xr_to_xx[l]); free(xr_to_pi[l]);
            free(xr_pl_xy[l]); free(xr_pl_xx[l]); free(xr_pl_pi[l]);
            free(xr_ex_xy[l]); free(xr_nap[l]); free(xr_npl[l]);
            free(xr_sxy[l]); free(xr_sxx[l]); free(xr_pi[l]);
        }
    }

    free_sim(&S);
    return 0;
}
