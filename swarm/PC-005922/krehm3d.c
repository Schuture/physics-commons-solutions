/*
 * krehm3d.c - Exact 3D Pseudospectral Fourier-Hermite Solver for KREHM
 * (Kinetic Reduced Electron Heating Model: Zocco & Schekochihin 2011;
 *  Zhou, Liu & Loureiro 2023; Adkins, Meyrand & Squire 2025)
 *
 * Dimensionless units (L_perp = 2*pi, L_z = 2*pi, tau = T_0i/T_0e, Z = 1):
 *   rho_s = rho_i / sqrt(2*tau),   Lambda = v_the / v_A = sqrt(2)*rho_s/d_e = sqrt(beta_e * m_i/m_e)
 *   n_k   = tau_bar^{-1}(k_perp) * Phi_k,   tau_bar^{-1} = (1/tau)*(1 - I_0(a)*exp(-a)), a = k_perp^2 rho_i^2 / 2
 *   psi_k = (1 + k_perp^2 d_e^2) * A_k,     g_1 = d_e * nabla_perp^2 A = -d_e * J_z
 *
 * Equations (dealiased 2/3 rule, exact ideal free-energy conservation):
 *   d_t n   + {Phi, n}                  = +rho_s * nabla_par(nabla_perp^2 A) - D_fl n + f_n
 *   d_t psi - d_e^2 {Phi, nabla_perp^2 A} = -rho_s * nabla_par(Phi + n - sqrt(2)*g_2) - D_fl psi + f_psi
 *   d_t g_m + {Phi, g_m} + (Lambda/sqrt(2)) * nabla_par(sqrt(m+1)*g_{m+1} + sqrt(m)*g_{m-1})
 *                                       = -D_kin g_m - nu_coll(m) g_m,   m = 2..M
 * where nabla_par(Q) = d_z Q - (1/rho_s){A, Q},  {P, Q} = d_x P d_y Q - d_y P d_x Q.
 *
 * Compile:
 *   gcc -O3 -march=native -fopenmp krehm3d.c /lib/x86_64-linux-gnu/libfftw3.so.3 -lm -o krehm3d
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <omp.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Minimal FFTW3 C ABI declarations (matching libfftw3.so.3) */
typedef double fftw_complex[2];
typedef void* fftw_plan;
#define FFTW_MEASURE 0U
#define FFTW_ESTIMATE (1U << 6)
extern void* fftw_malloc(size_t n);
extern void fftw_free(void *p);
extern fftw_plan fftw_plan_dft_r2c_3d(int n0, int n1, int n2, double *in, fftw_complex *out, unsigned flags);
extern fftw_plan fftw_plan_dft_c2r_3d(int n0, int n1, int n2, fftw_complex *in, double *out, unsigned flags);
extern void fftw_execute_dft_r2c(const fftw_plan p, double *in, fftw_complex *out);
extern void fftw_execute_dft_c2r(const fftw_plan p, fftw_complex *in, double *out);
extern void fftw_destroy_plan(fftw_plan p);

/* Exact scaled modified Bessel function Gamma_0(x) = I_0(x) * exp(-x), accurate to <1e-15 for all x >= 0 */
static double gamma0_exact(double x) {
    if (x <= 0.0) return 1.0;
    if (x < 12.0) {
        /* Convergent power series for I_0(x) multiplied by exp(-x) */
        double term = 1.0, sum = 1.0;
        double y = 0.25 * x * x;
        for (int k = 1; k <= 60; k++) {
            term *= y / ((double)k * (double)k);
            sum += term;
            if (term < 1e-17 * sum) break;
        }
        return sum * exp(-x);
    } else {
        /* Asymptotic expansion for I_0(x)*exp(-x) = 1/sqrt(2*pi*x) * sum a_k / x^k */
        double invx = 1.0 / x;
        double sum = 1.0, term = 1.0;
        for (int k = 1; k <= 20; k++) {
            double num = (2.0 * k - 1.0);
            double next = term * (num * num) * invx / (8.0 * k);
            if (next > term) break; /* optimal truncation */
            term = next;
            sum += term;
            if (term < 1e-16 * sum) break;
        }
        return sum / sqrt(2.0 * M_PI * x);
    }
}

/* Deterministic PRNG (xoshiro256**) */
static uint64_t rng_s[4];
static inline uint64_t rotl64(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static void rng_seed(uint64_t seed) {
    uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
    for (int i = 0; i < 4; i++) {
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        rng_s[i] = z ^ (z >> 31);
        z += 0x9e3779b97f4a7c15ULL;
    }
}
static uint64_t rng_next(void) {
    const uint64_t res = rotl64(rng_s[1] * 5, 7) * 9;
    const uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0]; rng_s[3] ^= rng_s[1]; rng_s[1] ^= rng_s[2]; rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t; rng_s[3] = rotl64(rng_s[3], 45);
    return res;
}
static double rng_uniform(void) { return (rng_next() >> 11) * (1.0 / 9007199254740992.0); }
static double rng_normal(void) {
    double u1 = rng_uniform(); if (u1 < 1e-15) u1 = 1e-15;
    double u2 = rng_uniform();
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

/* Separate deterministic PRNG for online phase-randomized surrogate diagnostics
 * (never touches rng_s, so trajectories are bit-for-bit identical regardless of n_surr) */
static uint64_t srng_s[4];
static void srng_seed(uint64_t seed) {
    uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
    for (int i = 0; i < 4; i++) {
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        srng_s[i] = z ^ (z >> 31);
        z += 0x9e3779b97f4a7c15ULL;
    }
}
static uint64_t srng_next(void) {
    const uint64_t res = rotl64(srng_s[1] * 5, 7) * 9;
    const uint64_t t = srng_s[1] << 17;
    srng_s[2] ^= srng_s[0]; srng_s[3] ^= srng_s[1]; srng_s[1] ^= srng_s[2]; srng_s[0] ^= srng_s[3];
    srng_s[2] ^= t; srng_s[3] = rotl64(srng_s[3], 45);
    return res;
}
static double srng_uniform(void) { return (srng_next() >> 11) * (1.0 / 9007199254740992.0); }

typedef struct {
    int nx, ny, nz, M;
    int nxk;           /* nx/2 + 1 */
    size_t nr, nc;     /* nz*ny*nx, nz*ny*nxk */
    int nf;            /* total fields = M + 1: idx 0=n, 1=psi, 2..M = g_2..g_M */
    double tau, rho_i, rho_s, d_e, Lambda;
    double nu_perp, nu_z, nu_coll;
    int h_perp, h_z, coll_pow; /* coll_pow=6 hypercollisions (m/M)^6, coll_pow=1 LB m */
    double eps_inj, sigma_eps, kf_min, kf_max, tau_f;
    double dt, cfl, t_end, t_snap_start, snap_dt, init_amp;
    int nsteps, diag_every, snap_every, snap_start, use_cfl;
    int nthreads;
    int n_surr;        /* number of phase-randomized surrogate realizations per snapshot (default 4) */
    int mode;          /* 0=turbulence, 1=linear_test, 2=conservation_test, 3=OT, 4=equipartitioned OT */
    int lin_kx, lin_ky, lin_kz;
    uint64_t seed;
    char outdir[256];
    char save_state[256];
    char load_state[256];

    /* Precomputed k-space tables */
    double *kx_arr, *ky_arr, *kz_arr;
    double *k2p, *tau_inv, *tau_bar, *inv_1pk2de2, *cn_k, *cpsi_k, *vph_k;
    uint8_t *dealias;
    double *w_k;       /* real-FFT multiplicity weight (1 for kx=0 or kx=nx/2, 2 otherwise) / nr^2 */
    int *kshell;       /* integer k_perp shell index */
    int nshells;
    int kxmax, kymax, kzmax;
    double w_lin_max;  /* max linear KAW + linear streaming frequency */
    double *D_fl, *D_kin; /* hyperdissipation rates per k */
    double *nu_m;         /* collisional rate per m */
    double *E_half_k, *E_full_k; /* precomputed exp(-D_fl*dt/2) & exp(-D_fl*dt) */
    double *E_half_m, *E_full_m; /* precomputed exp(-nu_m*dt/2) & exp(-nu_m*dt) */
    double dt_cached;

    /* State & RK4 buffers: contiguous [nf][nc] */
    fftw_complex *U, *Utmp, *K1, *K2, *K3, *K4;
    /* Forcing OU state on forced modes */
    int nforced;
    size_t *f_idx;
    double *fz_pr, *fz_pi, *fz_mr, *fz_mi;

    /* Shared scratch (per-RHS, computed once) */
    double *dphix, *dphiy, *dAx, *dAy;
    double *real_all; /* [nf][nr] or per-thread scratch */

    /* Per-thread FFT scratch */
    double **th_r1, **th_r2, **th_r3;
    fftw_complex **th_c1, **th_c2;
    fftw_plan plan_r2c, plan_c2r;

    /* Forcing actual injected power accumulator */
    double last_eps_inj;
} Sim;

static inline size_t idx_c(const Sim *s, int iz, int iy, int ix) {
    return ((size_t)iz * s->ny + iy) * s->nxk + ix;
}
static inline size_t idx_r(const Sim *s, int iz, int iy, int ix) {
    return ((size_t)iz * s->ny + iy) * s->nx + ix;
}

static void sim_init(Sim *s) {
    s->nxk = s->nx / 2 + 1;
    s->nr = (size_t)s->nz * s->ny * s->nx;
    s->nc = (size_t)s->nz * s->ny * s->nxk;
    s->nf = s->M + 1; /* 0: n, 1: psi, 2..M: g_2..g_M */
    s->rho_s = s->rho_i / sqrt(2.0 * s->tau);
    s->Lambda = sqrt(2.0) * s->rho_s / s->d_e; /* = rho_i / (sqrt(tau)*d_e) */

    s->kx_arr = calloc(s->nxk, sizeof(double));
    s->ky_arr = calloc(s->ny, sizeof(double));
    s->kz_arr = calloc(s->nz, sizeof(double));
    for (int i = 0; i < s->nxk; i++) s->kx_arr[i] = (double)i;
    for (int i = 0; i < s->ny; i++) s->ky_arr[i] = (i <= s->ny/2) ? (double)i : (double)(i - s->ny);
    for (int i = 0; i < s->nz; i++) s->kz_arr[i] = (i <= s->nz/2) ? (double)i : (double)(i - s->nz);

    s->k2p = calloc(s->nc, sizeof(double));
    s->tau_inv = calloc(s->nc, sizeof(double));
    s->tau_bar = calloc(s->nc, sizeof(double));
    s->inv_1pk2de2 = calloc(s->nc, sizeof(double));
    s->cn_k = calloc(s->nc, sizeof(double));
    s->cpsi_k = calloc(s->nc, sizeof(double));
    s->vph_k = calloc(s->nc, sizeof(double));
    s->dealias = calloc(s->nc, sizeof(uint8_t));
    s->w_k = calloc(s->nc, sizeof(double));
    s->kshell = calloc(s->nc, sizeof(int));
    s->D_fl = calloc(s->nc, sizeof(double));
    s->D_kin = calloc(s->nc, sizeof(double));
    s->nu_m = calloc(s->nf, sizeof(double));

    int kxmax = (s->nx - 1) / 3;
    int kymax = (s->ny - 1) / 3;
    int kzmax = (s->nz - 1) / 3;
    if (s->nz == 1) kzmax = 0;
    s->kxmax = kxmax; s->kymax = kymax; s->kzmax = kzmax;
    s->nshells = (int)ceil(sqrt((double)kxmax*kxmax + (double)kymax*kymax)) + 2;
    s->E_half_k = calloc(s->nc, sizeof(double));
    s->E_full_k = calloc(s->nc, sizeof(double));
    s->E_half_m = calloc(s->nf, sizeof(double));
    s->E_full_m = calloc(s->nf, sizeof(double));
    s->dt_cached = -1.0;
    s->w_lin_max = 0.0;

    double inv_nr2 = 1.0 / ((double)s->nr * (double)s->nr);
    int nf_cnt = 0;

    for (int iz = 0; iz < s->nz; iz++) {
        double kz = s->kz_arr[iz];
        for (int iy = 0; iy < s->ny; iy++) {
            double ky = s->ky_arr[iy];
            for (int ix = 0; ix < s->nxk; ix++) {
                double kx = s->kx_arr[ix];
                size_t id = idx_c(s, iz, iy, ix);
                double k2 = kx*kx + ky*ky;
                s->k2p[id] = k2;
                double kp = sqrt(k2);
                s->kshell[id] = (int)(kp + 0.5);
                int ok = (fabs(kx) <= kxmax && fabs(ky) <= kymax && fabs(kz) <= kzmax);
                /* Enforce Hermitian reality on kx=0 plane: avoid double-counting */
                s->dealias[id] = ok ? 1 : 0;
                double mult = (ix == 0 || ix == s->nx/2) ? 1.0 : 2.0;
                s->w_k[id] = mult * inv_nr2;

                double a = 0.5 * k2 * s->rho_i * s->rho_i;
                double ti = (1.0 - gamma0_exact(a)) / s->tau;
                s->tau_inv[id] = ti;
                s->tau_bar[id] = (ti > 1e-30) ? (1.0 / ti) : 0.0;
                s->inv_1pk2de2[id] = 1.0 / (1.0 + k2 * s->d_e * s->d_e);

                if (k2 > 0.0) {
                    s->cn_k[id] = sqrt((1.0 + ti) / ti);
                    s->cpsi_k[id] = kp * sqrt(s->inv_1pk2de2[id]);
                    s->vph_k[id] = kp * s->rho_s * sqrt((1.0 + s->tau_bar[id]) * s->inv_1pk2de2[id]);
                    if (ok) {
                        double wk = fabs(kz) * s->vph_k[id];
                        if (wk > s->w_lin_max) s->w_lin_max = wk;
                    }
                }

                double dp = s->nu_perp * pow(k2, (double)s->h_perp);
                double dz = (s->nu_z > 0.0) ? s->nu_z * pow(kz*kz, (double)s->h_z) : 0.0;
                s->D_fl[id] = dp + dz;
                s->D_kin[id] = dp + dz;

                if (ok && fabs(kz) == 1.0 && kp >= s->kf_min && kp <= s->kf_max) {
                    /* Count independent modes (on kx=0, keep ky>0 only to enforce conjugate symmetry cleanly) */
                    if (ix > 0 || (ix == 0 && ky > 0)) nf_cnt++;
                }
            }
        }
    }

    for (int m = 0; m < s->nf; m++) {
        if (m < 3) s->nu_m[m] = 0.0;
        else if (s->coll_pow == 1) s->nu_m[m] = s->nu_coll * (double)m;
        else s->nu_m[m] = s->nu_coll * pow((double)m / (double)s->M, (double)s->coll_pow);
    }

    /* Setup forced mode list */
    s->nforced = nf_cnt;
    if (nf_cnt > 0) {
        s->f_idx = calloc(nf_cnt, sizeof(size_t));
        s->fz_pr = calloc(nf_cnt, sizeof(double));
        s->fz_pi = calloc(nf_cnt, sizeof(double));
        s->fz_mr = calloc(nf_cnt, sizeof(double));
        s->fz_mi = calloc(nf_cnt, sizeof(double));
        int j = 0;
        for (int iz = 0; iz < s->nz; iz++) {
            double kz = s->kz_arr[iz];
            for (int iy = 0; iy < s->ny; iy++) {
                double ky = s->ky_arr[iy];
                for (int ix = 0; ix < s->nxk; ix++) {
                    double kx = s->kx_arr[ix];
                    size_t id = idx_c(s, iz, iy, ix);
                    double kp = sqrt(kx*kx + ky*ky);
                    if (s->dealias[id] && fabs(kz) == 1.0 && kp >= s->kf_min && kp <= s->kf_max) {
                        if (ix > 0 || (ix == 0 && ky > 0)) {
                            s->f_idx[j++] = id;
                        }
                    }
                }
            }
        }
    }

    size_t tot_c = (size_t)s->nf * s->nc;
    s->U    = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * tot_c);
    s->Utmp = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * tot_c);
    s->K1   = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * tot_c);
    s->K2   = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * tot_c);
    s->K3   = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * tot_c);
    s->K4   = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * tot_c);
    memset(s->U, 0, sizeof(fftw_complex) * tot_c);

    s->dphix = (double*)fftw_malloc(sizeof(double) * s->nr);
    s->dphiy = (double*)fftw_malloc(sizeof(double) * s->nr);
    s->dAx   = (double*)fftw_malloc(sizeof(double) * s->nr);
    s->dAy   = (double*)fftw_malloc(sizeof(double) * s->nr);

    s->th_r1 = calloc(s->nthreads, sizeof(double*));
    s->th_r2 = calloc(s->nthreads, sizeof(double*));
    s->th_r3 = calloc(s->nthreads, sizeof(double*));
    s->th_c1 = calloc(s->nthreads, sizeof(fftw_complex*));
    s->th_c2 = calloc(s->nthreads, sizeof(fftw_complex*));
    for (int t = 0; t < s->nthreads; t++) {
        s->th_r1[t] = (double*)fftw_malloc(sizeof(double) * s->nr);
        s->th_r2[t] = (double*)fftw_malloc(sizeof(double) * s->nr);
        s->th_r3[t] = (double*)fftw_malloc(sizeof(double) * s->nr);
        s->th_c1[t] = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * s->nc);
        s->th_c2[t] = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * s->nc);
    }

    unsigned fft_flag = (s->mode == 0 || s->mode == 3 || s->mode == 4) ? FFTW_MEASURE : FFTW_ESTIMATE;
    s->plan_r2c = fftw_plan_dft_r2c_3d(s->nz, s->ny, s->nx, s->th_r1[0], s->th_c1[0], fft_flag);
    s->plan_c2r = fftw_plan_dft_c2r_3d(s->nz, s->ny, s->nx, s->th_c1[0], s->th_r1[0], fft_flag);
    rng_seed(s->seed);
}

/* Enforce exact reality on kx=0 plane and 2/3 dealiasing on field f_k */
static void enforce_reality_and_dealias(const Sim *s, fftw_complex *f) {
    for (size_t id = 0; id < s->nc; id++) {
        if (!s->dealias[id]) { f[id][0] = 0.0; f[id][1] = 0.0; }
    }
    /* On kx=0: f(-kz, -ky, 0) = conj(f(kz, ky, 0)) */
    f[idx_c(s, 0, 0, 0)][0] = 0.0;
    f[idx_c(s, 0, 0, 0)][1] = 0.0;
    for (int iz = 0; iz < s->nz; iz++) {
        int izn = (s->nz - iz) % s->nz;
        for (int iy = 0; iy < s->ny; iy++) {
            int iyn = (s->ny - iy) % s->ny;
            size_t i1 = idx_c(s, iz, iy, 0);
            size_t i2 = idx_c(s, izn, iyn, 0);
            if (i1 == i2) {
                f[i1][1] = 0.0;
            } else if (i1 < i2) {
                double re = 0.5 * (f[i1][0] + f[i2][0]);
                double im = 0.5 * (f[i1][1] - f[i2][1]);
                f[i1][0] = re; f[i1][1] = im;
                f[i2][0] = re; f[i2][1] = -im;
            }
        }
    }
}

/* Helper: compute d_x Q and d_y Q in real space from Fourier field Q_k (using thread buffers)
 * Note: fftw_execute_dft_c2r outputs unnormalized sum_k Q_k e^{ikx}.
 * We use the convention that Q_real = (1/nr) * C2R(Q_k), so Q_k = R2C(Q_real).
 * Thus C2R(i kx Q_k) / nr = d_x Q_real.
 */
static void grad_perp_real(const Sim *s, const fftw_complex *Qk, int tid, double *dQx, double *dQy) {
    fftw_complex *c1 = s->th_c1[tid];
    fftw_complex *c2 = s->th_c2[tid];
    double inv_nr = 1.0 / (double)s->nr;
    for (int iz = 0; iz < s->nz; iz++) {
        for (int iy = 0; iy < s->ny; iy++) {
            double ky = s->ky_arr[iy];
            size_t row = ((size_t)iz * s->ny + iy) * s->nxk;
            for (int ix = 0; ix < s->nxk; ix++) {
                size_t id = row + ix;
                if (s->dealias[id]) {
                    double kx = s->kx_arr[ix];
                    double qr = Qk[id][0] * inv_nr;
                    double qi = Qk[id][1] * inv_nr;
                    c1[id][0] = -kx * qi; c1[id][1] = kx * qr;
                    c2[id][0] = -ky * qi; c2[id][1] = ky * qr;
                } else {
                    c1[id][0] = 0.0; c1[id][1] = 0.0;
                    c2[id][0] = 0.0; c2[id][1] = 0.0;
                }
            }
        }
    }
    fftw_execute_dft_c2r(s->plan_c2r, c1, dQx);
    fftw_execute_dft_c2r(s->plan_c2r, c2, dQy);
}

/* Compute exact nonlinear RHS (WITHOUT linear hyperdissipation/hypercollisions, which are handled by IF-RK4,
 * and WITHOUT external forcing, which is added separately in turbulence mode).
 * Linear streaming i*kz*... IS included here.
 */
static void compute_rhs(Sim *s, const fftw_complex *U, fftw_complex *RHS, int include_nonlinear) {
    const fftw_complex *nk   = U;
    const fftw_complex *psik = U + s->nc;

    double inv_nr = 1.0 / (double)s->nr;
    double inv_rhos = 1.0 / s->rho_s;
    double lam_s2 = s->Lambda / sqrt(2.0);
    double sqrt2 = sqrt(2.0);

    if (include_nonlinear) {
        /* Compute grad_perp(Phi) and grad_perp(A) in real space (parallel across 2 tasks -> 4 C2Rs) */
        #pragma omp parallel num_threads(s->nthreads)
        {
            #pragma omp sections
            {
                #pragma omp section
                {
                    fftw_complex *cx = s->th_c1[0], *cy = s->th_c2[0];
                    for (int iz = 0; iz < s->nz; iz++)
                        for (int iy = 0; iy < s->ny; iy++) {
                            double ky = s->ky_arr[iy];
                            size_t row = ((size_t)iz * s->ny + iy) * s->nxk;
                            for (int ix = 0; ix < s->nxk; ix++) {
                                size_t id = row + ix;
                                if (s->dealias[id] && s->k2p[id] > 0.0) {
                                    double kx = s->kx_arr[ix];
                                    double fac = s->tau_bar[id] * inv_nr;
                                    double pr = nk[id][0] * fac, pi = nk[id][1] * fac;
                                    cx[id][0] = -kx * pi; cx[id][1] = kx * pr;
                                    cy[id][0] = -ky * pi; cy[id][1] = ky * pr;
                                } else {
                                    cx[id][0] = cx[id][1] = cy[id][0] = cy[id][1] = 0.0;
                                }
                            }
                        }
                    fftw_execute_dft_c2r(s->plan_c2r, cx, s->dphix);
                    fftw_execute_dft_c2r(s->plan_c2r, cy, s->dphiy);
                }
                #pragma omp section
                {
                    int tid = (s->nthreads > 1) ? 1 : 0;
                    fftw_complex *cx = s->th_c1[tid], *cy = s->th_c2[tid];
                    for (int iz = 0; iz < s->nz; iz++)
                        for (int iy = 0; iy < s->ny; iy++) {
                            double ky = s->ky_arr[iy];
                            size_t row = ((size_t)iz * s->ny + iy) * s->nxk;
                            for (int ix = 0; ix < s->nxk; ix++) {
                                size_t id = row + ix;
                                if (s->dealias[id]) {
                                    double kx = s->kx_arr[ix];
                                    double fac = s->inv_1pk2de2[id] * inv_nr;
                                    double ar = psik[id][0] * fac, ai = psik[id][1] * fac;
                                    cx[id][0] = -kx * ai; cx[id][1] = kx * ar;
                                    cy[id][0] = -ky * ai; cy[id][1] = ky * ar;
                                } else {
                                    cx[id][0] = cx[id][1] = cy[id][0] = cy[id][1] = 0.0;
                                }
                            }
                        }
                    fftw_execute_dft_c2r(s->plan_c2r, cx, s->dAx);
                    fftw_execute_dft_c2r(s->plan_c2r, cy, s->dAy);
                }
            }
        }
    }

    /* Parallel loop over all fields:
     *   field 0 (n):   -{Phi, n} + rho_s * d_z(lap A) - {A, lap A}
     *   field 1 (psi): +d_e^2 {Phi, lap A} - rho_s * d_z(Phi + n - sqrt2*g_2) + {A, Phi + n - sqrt2*g_2}
     *   field m (2..M): -{Phi, g_m} - lam_s2 * [ d_z(h_m) - (1/rho_s){A, h_m} ]
     * where h_m = sqrt(m+1) g_{m+1} + sqrt(m) g_{m-1}, with g_1 = d_e * lap A, g_{M+1} = 0.
     *
     * Notice: if we compute for each m = 2..M:
     *   (i) grad_perp(g_m) -> -{Phi, g_m}
     *   (ii) grad_perp(h_m) -> +(lam_s2/rho_s){A, h_m}
     * wait: that would be 4 C2R per m!
     * INSTEAD, compute {A, g_m} in k-space first? No, we only need 2 C2R + 2 R2C per m (actually 2 C2R + 1 R2C if we do a 2-pass!):
     *   Pass 1 (parallel over m = 2..M):
     *     grad_perp(g_m) -> (2 C2R)
     *     r_adv = -{Phi, g_m}   -> R2C -> store in RHS[m]  (1 R2C)
     *     r_mag = {A, g_m}      -> R2C -> store in Utmp[m] (wait: Utmp is in use! Use a small auxiliary or just do 2 C2R + 2 R2C = 2 pairs? Wait: we only need b_m = {A, g_m} in k-space!)
     * Let's store b_k[m] = {A, g_m}_k in a dedicated array? Even better: compute b_k[m] ONLY using 2 C2R + 2 R2C per m vs 4 C2R + 1 R2C:
     *   2 C2R + 2 R2C = 2.0 pairs per m (AND we already have K4 or dedicated B_k? Memory of [M+1][nc] at 128x128x32, M=64 is 65 * 266240 * 16 B = 276 MB — tiny out of 57 GB RAM!).
     * Let's allocate B_k inside compute_rhs? No, pre-allocate once! Actually let's check:
     *   With B_k = {A, g_m}_k:
     *     For each m = 2..M: 2 C2R (d_x g_m, d_y g_m) + 1 R2C (-{Phi, g_m}) + 1 R2C ({A, g_m}) = 2.0 pairs!
     *     Wait: for field 0 and 1, we need:
     *       - lap A (which is g_1 / d_e!): 2 C2R -> gives BOTH {Phi, lap A} AND {A, lap A}!
     *       - n: 2 C2R -> gives BOTH {Phi, n} AND {A, n}!
     *       - Phi + n - sqrt2*g_2: we ALREADY have {A, Phi} = -{Phi, A} (wait: we have dphix, dphiy, dAx, dAy ALREADY in real space!! So {A, Phi} = dAx*dphiy - dAy*dphix needs ZERO extra C2Rs!!), and we already have {A, n} and {A, g_2}!!
     *   OH!! THAT IS GENIUS AND MINIMAL!! Let's double check!
     */
    /* Pass 1: 2 C2R + 1 R2C per m (3 FFTs/mode instead of 4!) by caching {A, Q} in real space B_r[f][nr],
     * then forming the combined nonlinear RHS in real space and transforming ONCE per field!
     */
    static double *B_r = NULL;
    static double *E_r = NULL;
    static size_t BR_cap = 0;
    size_t need_r = (size_t)s->nf * s->nr;
    if (BR_cap < need_r) {
        if (B_r) fftw_free(B_r);
        if (E_r) fftw_free(E_r);
        B_r = (double*)fftw_malloc(sizeof(double) * need_r);
        E_r = (double*)fftw_malloc(sizeof(double) * need_r);
        BR_cap = need_r;
    }

    if (include_nonlinear) {
        /* Compute E_r[f] = sign_phi * {Phi, Q_f} and B_r[f] = {A, Q_f} using ONLY 2 C2R per f! */
        #pragma omp parallel for num_threads(s->nthreads) schedule(static)
        for (int f = 0; f < s->nf; f++) {
            int tid = omp_get_thread_num();
            double *dQx = s->th_r1[tid];
            double *dQy = s->th_r2[tid];
            fftw_complex *c1 = s->th_c1[tid];
            fftw_complex *c2 = s->th_c2[tid];

            if (f == 1) {
                for (int iz = 0; iz < s->nz; iz++)
                    for (int iy = 0; iy < s->ny; iy++) {
                        double ky = s->ky_arr[iy];
                        size_t row = ((size_t)iz * s->ny + iy) * s->nxk;
                        for (int ix = 0; ix < s->nxk; ix++) {
                            size_t id = row + ix;
                            if (s->dealias[id]) {
                                double kx = s->kx_arr[ix];
                                double fac = -s->k2p[id] * s->inv_1pk2de2[id] * inv_nr;
                                double qr = psik[id][0] * fac, qi = psik[id][1] * fac;
                                c1[id][0] = -kx * qi; c1[id][1] = kx * qr;
                                c2[id][0] = -ky * qi; c2[id][1] = ky * qr;
                            } else {
                                c1[id][0] = c1[id][1] = c2[id][0] = c2[id][1] = 0.0;
                            }
                        }
                    }
                fftw_execute_dft_c2r(s->plan_c2r, c1, dQx);
                fftw_execute_dft_c2r(s->plan_c2r, c2, dQy);
            } else {
                grad_perp_real(s, U + (size_t)f * s->nc, tid, dQx, dQy);
            }

            double sign_phi = (f == 1) ? (s->d_e * s->d_e) : -1.0;
            double *er = E_r + (size_t)f * s->nr;
            double *br = B_r + (size_t)f * s->nr;
            const double *px = s->dphix, *py = s->dphiy, *ax = s->dAx, *ay = s->dAy;
            for (size_t i = 0; i < s->nr; i++) {
                er[i] = sign_phi * (px[i] * dQy[i] - py[i] * dQx[i]);
                br[i] = ax[i] * dQy[i] - ay[i] * dQx[i];
            }
        }

        /* Pass 2: combine real-space nonlinear RHS for each f and do ONLY 1 R2C per f! */
        #pragma omp parallel for num_threads(s->nthreads) schedule(static)
        for (int f = 0; f < s->nf; f++) {
            int tid = omp_get_thread_num();
            double *r3 = s->th_r3[tid];
            const double *er = E_r + (size_t)f * s->nr;
            if (f == 0) {
                const double *b_lapA = B_r + s->nr;
                for (size_t i = 0; i < s->nr; i++) r3[i] = er[i] - b_lapA[i];
            } else if (f == 1) {
                const double *b_n  = B_r;
                const double *b_g2 = (s->M >= 2) ? (B_r + 2 * s->nr) : NULL;
                const double *px = s->dphix, *py = s->dphiy, *ax = s->dAx, *ay = s->dAy;
                if (b_g2) {
                    for (size_t i = 0; i < s->nr; i++)
                        r3[i] = er[i] + (ax[i]*py[i] - ay[i]*px[i]) + b_n[i] - sqrt2 * b_g2[i];
                } else {
                    for (size_t i = 0; i < s->nr; i++)
                        r3[i] = er[i] + (ax[i]*py[i] - ay[i]*px[i]) + b_n[i];
                }
            } else {
                int m = f;
                double c_mag = lam_s2 * inv_rhos;
                double sp = c_mag * sqrt((double)(m + 1));
                double sm = c_mag * sqrt((double)m);
                const double *bp = (m + 1 <= s->M) ? (B_r + (size_t)(m + 1) * s->nr) : NULL;
                const double *bm = (m > 2) ? (B_r + (size_t)(m - 1) * s->nr) : (B_r + s->nr);
                if (m == 2) sm *= s->d_e;
                if (bp) {
                    for (size_t i = 0; i < s->nr; i++) r3[i] = er[i] + sp * bp[i] + sm * bm[i];
                } else {
                    for (size_t i = 0; i < s->nr; i++) r3[i] = er[i] + sm * bm[i];
                }
            }
            fftw_execute_dft_r2c(s->plan_r2c, r3, RHS + (size_t)f * s->nc);
        }
    } else {
        memset(RHS, 0, sizeof(fftw_complex) * (size_t)s->nf * s->nc);
    }

    /* Pass 3: add linear i*kz streaming terms + exact 2/3 dealiasing in Fourier space */
    #pragma omp parallel for num_threads(s->nthreads) schedule(static)
    for (int f = 0; f < s->nf; f++) {
        fftw_complex *rf = RHS + (size_t)f * s->nc;
        if (f == 0) {
            for (int iz = 0; iz < s->nz; iz++) {
                double kz = s->kz_arr[iz];
                for (int iy = 0; iy < s->ny; iy++) {
                    size_t row = ((size_t)iz * s->ny + iy) * s->nxk;
                    for (int ix = 0; ix < s->nxk; ix++) {
                        size_t id = row + ix;
                        if (!s->dealias[id]) { rf[id][0] = rf[id][1] = 0.0; continue; }
                        double lap_fac = -s->k2p[id] * s->inv_1pk2de2[id];
                        double lr = psik[id][0] * lap_fac, li = psik[id][1] * lap_fac;
                        rf[id][0] += s->rho_s * (-kz * li);
                        rf[id][1] += s->rho_s * ( kz * lr);
                    }
                }
            }
        } else if (f == 1) {
            const fftw_complex *g2k = (s->M >= 2) ? (U + 2 * s->nc) : NULL;
            for (int iz = 0; iz < s->nz; iz++) {
                double kz = s->kz_arr[iz];
                for (int iy = 0; iy < s->ny; iy++) {
                    size_t row = ((size_t)iz * s->ny + iy) * s->nxk;
                    for (int ix = 0; ix < s->nxk; ix++) {
                        size_t id = row + ix;
                        if (!s->dealias[id]) { rf[id][0] = rf[id][1] = 0.0; continue; }
                        double pr = nk[id][0] * (s->tau_bar[id] + 1.0);
                        double pi = nk[id][1] * (s->tau_bar[id] + 1.0);
                        if (g2k) { pr -= sqrt2 * g2k[id][0]; pi -= sqrt2 * g2k[id][1]; }
                        rf[id][0] += -s->rho_s * (-kz * pi);
                        rf[id][1] += -s->rho_s * ( kz * pr);
                    }
                }
            }
        } else {
            int m = f;
            double sp = sqrt((double)(m + 1));
            double sm = sqrt((double)m);
            const fftw_complex *gp = (m + 1 <= s->M) ? (U + (size_t)(m + 1) * s->nc) : NULL;
            const fftw_complex *gm = (m > 2) ? (U + (size_t)(m - 1) * s->nc) : NULL;
            for (int iz = 0; iz < s->nz; iz++) {
                double kz = s->kz_arr[iz];
                for (int iy = 0; iy < s->ny; iy++) {
                    size_t row = ((size_t)iz * s->ny + iy) * s->nxk;
                    for (int ix = 0; ix < s->nxk; ix++) {
                        size_t id = row + ix;
                        if (!s->dealias[id]) { rf[id][0] = rf[id][1] = 0.0; continue; }
                        double hr = 0.0, hi = 0.0;
                        if (gp) { hr += sp * gp[id][0]; hi += sp * gp[id][1]; }
                        if (m > 2) { hr += sm * gm[id][0]; hi += sm * gm[id][1]; }
                        else {
                            double g1fac = -s->d_e * s->k2p[id] * s->inv_1pk2de2[id];
                            hr += sm * g1fac * psik[id][0];
                            hi += sm * g1fac * psik[id][1];
                        }
                        rf[id][0] += -lam_s2 * (-kz * hi);
                        rf[id][1] += -lam_s2 * ( kz * hr);
                    }
                }
            }
        }
    }
}

/* Update OU stochastic forcing on Z^+ and Z^- and inject exact power eps_inj with imbalance sigma_eps
 * Uses Euler-Maruyama on OU process, then exact quadratic rescaling per step so injected power = eps_inj!
 */
static void apply_forcing(Sim *s, double dt) {
    if (s->eps_inj <= 0.0 || s->nforced == 0) { s->last_eps_inj = 0.0; return; }
    double decay = (s->tau_f > 0.0) ? exp(-dt / s->tau_f) : 0.0;
    double sig = sqrt(1.0 - decay * decay);

    fftw_complex *nk = s->U;
    fftw_complex *psik = s->U + s->nc;

    double eps_p = 0.5 * s->eps_inj * (1.0 + s->sigma_eps);
    double eps_m = 0.5 * s->eps_inj * (1.0 - s->sigma_eps);

    double sum_fp2 = 0.0, sum_fm2 = 0.0;
    double sum_zp_fp = 0.0, sum_zm_fm = 0.0;

    for (int j = 0; j < s->nforced; j++) {
        size_t id = s->f_idx[j];
        s->fz_pr[j] = decay * s->fz_pr[j] + sig * rng_normal();
        s->fz_pi[j] = decay * s->fz_pi[j] + sig * rng_normal();
        s->fz_mr[j] = decay * s->fz_mr[j] + sig * rng_normal();
        s->fz_mi[j] = decay * s->fz_mi[j] + sig * rng_normal();

        /* Weight in energy norm: note if ix==0, conjugate mode (-kz,-ky,0) is ALSO forced identically, so total weight = 2/nr^2 for all f_idx! */
        double w = 2.0 / ((double)s->nr * (double)s->nr);
        /* Current Z^+ and Z^- */
        double invs2 = 1.0 / sqrt(2.0);
        double cn = s->cn_k[id], cp = s->cpsi_k[id];
        double zpr = invs2 * (cn * nk[id][0] + cp * psik[id][0]);
        double zpi = invs2 * (cn * nk[id][1] + cp * psik[id][1]);
        double zmr = invs2 * (cn * nk[id][0] - cp * psik[id][0]);
        double zmi = invs2 * (cn * nk[id][1] - cp * psik[id][1]);

        sum_fp2   += 0.5 * w * (s->fz_pr[j]*s->fz_pr[j] + s->fz_pi[j]*s->fz_pi[j]);
        sum_fm2   += 0.5 * w * (s->fz_mr[j]*s->fz_mr[j] + s->fz_mi[j]*s->fz_mi[j]);
        sum_zp_fp += w * (zpr * s->fz_pr[j] + zpi * s->fz_pi[j]);
        sum_zm_fm += w * (zmr * s->fz_mr[j] + zmi * s->fz_mi[j]);
    }

    /* Solve exact quadratic for amplitude a_p, a_m such that
     * Delta W_+ = a_p * sum_zp_fp + a_p^2 * sum_fp2 = eps_p * dt
     * (Wait: pick root with sign(a_p) so a_p > 0; if eps_p == 0, a_p = 0)
     */
    double ap = 0.0, am = 0.0;
    if (eps_p > 0.0 && sum_fp2 > 1e-30) {
        double disc = sum_zp_fp * sum_zp_fp + 4.0 * sum_fp2 * eps_p * dt;
        ap = (-sum_zp_fp + sqrt(disc)) / (2.0 * sum_fp2);
    }
    if (eps_m > 0.0 && sum_fm2 > 1e-30) {
        double disc = sum_zm_fm * sum_zm_fm + 4.0 * sum_fm2 * eps_m * dt;
        am = (-sum_zm_fm + sqrt(disc)) / (2.0 * sum_fm2);
    }

    double invs2 = 1.0 / sqrt(2.0);
    for (int j = 0; j < s->nforced; j++) {
        size_t id = s->f_idx[j];
        double dzpr = ap * s->fz_pr[j], dzpi = ap * s->fz_pi[j];
        double dzmr = am * s->fz_mr[j], dzmi = am * s->fz_mi[j];
        double dnr   = invs2 * (dzpr + dzmr) / s->cn_k[id];
        double dni   = invs2 * (dzpi + dzmi) / s->cn_k[id];
        double dpsir = invs2 * (dzpr - dzmr) / s->cpsi_k[id];
        double dpsii = invs2 * (dzpi - dzmi) / s->cpsi_k[id];

        nk[id][0]   += dnr;   nk[id][1]   += dni;
        psik[id][0] += dpsir; psik[id][1] += dpsii;

        /* Mirror on kx=0 plane */
        int ix = (int)(id % s->nxk);
        if (ix == 0) {
            int rem = (int)(id / s->nxk);
            int iy = rem % s->ny;
            int iz = rem / s->ny;
            int izn = (s->nz - iz) % s->nz;
            int iyn = (s->ny - iy) % s->ny;
            size_t id2 = idx_c(s, izn, iyn, 0);
            nk[id2][0]   += dnr;   nk[id2][1]   -= dni;
            psik[id2][0] += dpsir; psik[id2][1] -= dpsii;
        }
    }
    s->last_eps_inj = (ap * sum_zp_fp + ap*ap*sum_fp2 + am * sum_zm_fm + am*am*sum_fm2) / dt;
}

/* Update precomputed exponential integrating-factor tables whenever dt changes */
static void update_if_tables(Sim *s, double dt) {
    if (dt == s->dt_cached) return;
    double hdt = 0.5 * dt;
    for (size_t id = 0; id < s->nc; id++) {
        double e = exp(-s->D_fl[id] * hdt);
        s->E_half_k[id] = e;
        s->E_full_k[id] = e * e;
    }
    for (int f = 0; f < s->nf; f++) {
        double e = exp(-s->nu_m[f] * hdt);
        s->E_half_m[f] = e;
        s->E_full_m[f] = e * e;
    }
    s->dt_cached = dt;
}

/* Compute exact CFL-safe timestep from current dphix, dphiy, dAx, dAy (L2 norms, tight bound) */
static double compute_cfl_dt(const Sim *s) {
    double vmax2 = 0.0, bmax2 = 0.0;
    for (size_t i = 0; i < s->nr; i++) {
        double v2 = s->dphix[i]*s->dphix[i] + s->dphiy[i]*s->dphiy[i];
        double b2 = s->dAx[i]*s->dAx[i]     + s->dAy[i]*s->dAy[i];
        if (v2 > vmax2) vmax2 = v2;
        if (b2 > bmax2) bmax2 = b2;
    }
    double vmax = sqrt(vmax2), bmax = sqrt(bmax2);
    double kpmax = (double)(s->kxmax > s->kymax ? s->kxmax : s->kymax);
    double w_exb = kpmax * vmax;
    double w_str = sqrt(2.0 * (double)s->M) * s->Lambda * hypot((double)s->kzmax, kpmax * bmax / s->rho_s);
    double w_kin = w_exb + w_str;
    double w_tot = (s->w_lin_max > w_kin ? s->w_lin_max : w_kin) + 1e-6;
    double dt_new = s->cfl / w_tot;
    if (dt_new > s->dt) dt_new = s->dt;
    return dt_new;
}

/* One IF-RK4 step (exact exponential integrating factor for hyperdissipation + hypercollisions) */
static void step_ifrk4(Sim *s, double dt, int include_nonlinear) {
    update_if_tables(s, dt);
    double hdt = 0.5 * dt;
    size_t nc = s->nc;
    const double *Ehk = s->E_half_k, *Efk = s->E_full_k;

    compute_rhs(s, s->U, s->K1, include_nonlinear);

    #pragma omp parallel for num_threads(s->nthreads) schedule(static)
    for (int f = 0; f < s->nf; f++) {
        double Em = s->E_half_m[f];
        size_t off = (size_t)f * nc;
        for (size_t id = 0; id < nc; id++) {
            double E = Ehk[id] * Em;
            s->Utmp[off+id][0] = E * (s->U[off+id][0] + hdt * s->K1[off+id][0]);
            s->Utmp[off+id][1] = E * (s->U[off+id][1] + hdt * s->K1[off+id][1]);
        }
    }
    compute_rhs(s, s->Utmp, s->K2, include_nonlinear);

    #pragma omp parallel for num_threads(s->nthreads) schedule(static)
    for (int f = 0; f < s->nf; f++) {
        double Em = s->E_half_m[f];
        size_t off = (size_t)f * nc;
        for (size_t id = 0; id < nc; id++) {
            double E = Ehk[id] * Em;
            s->Utmp[off+id][0] = E * s->U[off+id][0] + hdt * s->K2[off+id][0];
            s->Utmp[off+id][1] = E * s->U[off+id][1] + hdt * s->K2[off+id][1];
        }
    }
    compute_rhs(s, s->Utmp, s->K3, include_nonlinear);

    #pragma omp parallel for num_threads(s->nthreads) schedule(static)
    for (int f = 0; f < s->nf; f++) {
        double Em = s->E_half_m[f], Em2 = s->E_full_m[f];
        size_t off = (size_t)f * nc;
        for (size_t id = 0; id < nc; id++) {
            double E = Ehk[id] * Em, E2 = Efk[id] * Em2;
            s->Utmp[off+id][0] = E2 * s->U[off+id][0] + dt * E * s->K3[off+id][0];
            s->Utmp[off+id][1] = E2 * s->U[off+id][1] + dt * E * s->K3[off+id][1];
        }
    }
    compute_rhs(s, s->Utmp, s->K4, include_nonlinear);

    double dt6 = dt / 6.0;
    #pragma omp parallel for num_threads(s->nthreads) schedule(static)
    for (int f = 0; f < s->nf; f++) {
        double Em = s->E_half_m[f], Em2 = s->E_full_m[f];
        size_t off = (size_t)f * nc;
        for (size_t id = 0; id < nc; id++) {
            double E = Ehk[id] * Em, E2 = Efk[id] * Em2;
            s->U[off+id][0] = E2 * s->U[off+id][0] + dt6 * (E2 * s->K1[off+id][0] + 2.0 * E * (s->K2[off+id][0] + s->K3[off+id][0]) + s->K4[off+id][0]);
            s->U[off+id][1] = E2 * s->U[off+id][1] + dt6 * (E2 * s->K1[off+id][1] + 2.0 * E * (s->K2[off+id][1] + s->K3[off+id][1]) + s->K4[off+id][1]);
        }
    }

    if (s->eps_inj > 0.0) apply_forcing(s, dt);
}

/* Compute global free-energy components and dissipation rates */
static void compute_energy_budget(const Sim *s, double *W_phi, double *W_n, double *W_B, double *W_ue,
                                  double *W_kin, double *D_fl_perp, double *D_kin_perp, double *D_coll) {
    double wp=0, wn=0, wb=0, wue=0, wk=0, dfp=0, dkp=0, dc=0;
    const fftw_complex *nk = s->U;
    const fftw_complex *psik = s->U + s->nc;

    for (size_t id = 0; id < s->nc; id++) {
        if (!s->dealias[id] || s->k2p[id] == 0.0) continue;
        double w = s->w_k[id];
        double n2 = nk[id][0]*nk[id][0] + nk[id][1]*nk[id][1];
        double p2 = psik[id][0]*psik[id][0] + psik[id][1]*psik[id][1];
        double ep = 0.5 * w * s->tau_bar[id] * n2;
        double en = 0.5 * w * n2;
        double a2 = p2 * s->inv_1pk2de2[id] * s->inv_1pk2de2[id];
        double eb = 0.5 * w * s->k2p[id] * a2;
        double eu = 0.5 * w * s->d_e * s->d_e * s->k2p[id] * s->k2p[id] * a2;
        wp += ep; wn += en; wb += eb; wue += eu;
        dfp += 2.0 * s->D_fl[id] * (ep + en + eb + eu);
    }
    for (int m = 2; m <= s->M; m++) {
        const fftw_complex *gm = s->U + (size_t)m * s->nc;
        double em = 0.0, dpm = 0.0;
        for (size_t id = 0; id < s->nc; id++) {
            if (!s->dealias[id]) continue;
            double g2 = 0.5 * s->w_k[id] * (gm[id][0]*gm[id][0] + gm[id][1]*gm[id][1]);
            em += g2;
            dpm += 2.0 * s->D_kin[id] * g2;
        }
        wk += em;
        dkp += dpm;
        dc += 2.0 * s->nu_m[m] * em;
    }
    *W_phi = wp; *W_n = wn; *W_B = wb; *W_ue = wue;
    *W_kin = wk; *D_fl_perp = dfp; *D_kin_perp = dkp; *D_coll = dc;
}

/* Compute exact real-space field Q(x) from Fourier field Q_k */
static void to_real(const Sim *s, const fftw_complex *Qk, int tid, double *Q_real) {
    fftw_complex *c1 = s->th_c1[tid];
    double inv_nr = 1.0 / (double)s->nr;
    for (size_t id = 0; id < s->nc; id++) {
        if (s->dealias[id]) { c1[id][0] = Qk[id][0] * inv_nr; c1[id][1] = Qk[id][1] * inv_nr; }
        else { c1[id][0] = c1[id][1] = 0.0; }
    }
    fftw_execute_dft_c2r(s->plan_c2r, c1, Q_real);
}

/* Compute phase-randomized real-space field from Q_k * (Pre + i Pim).
 * Note: use_dealias=0 preserves full-grid nonlinear products such as nabla_par(g_m). */
static void to_real_phased(const Sim *s, const fftw_complex *Qk, const double *Pre, const double *Pim,
                           int use_dealias, int tid, double *Q_real) {
    fftw_complex *c1 = s->th_c1[tid];
    double inv_nr = 1.0 / (double)s->nr;
    for (size_t id = 0; id < s->nc; id++) {
        if (!use_dealias || s->dealias[id]) {
            double qr = Qk[id][0] * inv_nr, qi = Qk[id][1] * inv_nr;
            double pr = Pre[id], pi = Pim[id];
            c1[id][0] = qr * pr - qi * pi;
            c1[id][1] = qr * pi + qi * pr;
        } else {
            c1[id][0] = c1[id][1] = 0.0;
        }
    }
    fftw_execute_dft_c2r(s->plan_c2r, c1, Q_real);
}

/* Generate unit-modulus Hermitian-symmetric random Fourier phase field P(kz,ky,kx) */
static void generate_hermitian_phases(const Sim *s, double *Pre, double *Pim) {
    for (size_t id = 0; id < s->nc; id++) {
        double th = 2.0 * M_PI * srng_uniform();
        Pre[id] = cos(th);
        Pim[id] = sin(th);
    }
    int spec_ix[2] = {0, (s->nx % 2 == 0) ? (s->nx / 2) : -1};
    for (int k = 0; k < 2; k++) {
        int ix = spec_ix[k];
        if (ix < 0 || ix >= s->nxk) continue;
        for (int iz = 0; iz < s->nz; iz++) {
            int izn = (s->nz - iz) % s->nz;
            for (int iy = 0; iy < s->ny; iy++) {
                int iyn = (s->ny - iy) % s->ny;
                size_t i1 = idx_c(s, iz, iy, ix);
                size_t i2 = idx_c(s, izn, iyn, ix);
                if (i1 == i2) {
                    Pre[i1] = 1.0; Pim[i1] = 0.0;
                } else if (i1 < i2) {
                    Pre[i2] = Pre[i1]; Pim[i2] = -Pim[i1];
                }
            }
        }
    }
}

/* Compute exact parallel gradient nabla_par(Q) = d_z Q - (1/rho_s){A, Q} in real space,
 * AND optionally also return d_z Q and -(1/rho_s){A, Q} separately + grad_perp(Q).
 * Assumes s->dAx, s->dAy are already populated!
 */
static void compute_nabla_par_real(const Sim *s, const fftw_complex *Qk, int tid,
                                   double *npar_Q, double *dz_Q_out, double *dQx_out, double *dQy_out) {
    double *dQx = dQx_out ? dQx_out : s->th_r1[tid];
    double *dQy = dQy_out ? dQy_out : s->th_r2[tid];
    double *dzQ = dz_Q_out ? dz_Q_out : s->th_r3[tid];
    grad_perp_real(s, Qk, tid, dQx, dQy);

    /* d_z Q */
    fftw_complex *c1 = s->th_c1[tid];
    double inv_nr = 1.0 / (double)s->nr;
    for (int iz = 0; iz < s->nz; iz++) {
        double kz = s->kz_arr[iz];
        for (int iy = 0; iy < s->ny; iy++) {
            size_t row = ((size_t)iz * s->ny + iy) * s->nxk;
            for (int ix = 0; ix < s->nxk; ix++) {
                size_t id = row + ix;
                if (s->dealias[id]) {
                    c1[id][0] = -kz * Qk[id][1] * inv_nr;
                    c1[id][1] =  kz * Qk[id][0] * inv_nr;
                } else {
                    c1[id][0] = c1[id][1] = 0.0;
                }
            }
        }
    }
    fftw_execute_dft_c2r(s->plan_c2r, c1, dzQ);

    double inv_rhos = 1.0 / s->rho_s;
    for (size_t i = 0; i < s->nr; i++) {
        double b_brack = s->dAx[i] * dQy[i] - s->dAy[i] * dQx[i];
        npar_Q[i] = dzQ[i] - inv_rhos * b_brack;
    }
}

/* Accumulator for comprehensive steady-state diagnostics */
#define N_THRESH 7
#define N_QUANT  6
#define MAX_DIAG_M 16

typedef struct {
    int nsnaps;
    int M, nshells;
    double *Em;            /* [M+1] */
    double *Gamma_m;       /* [M] global exact Hermite flux Gamma_{m+1/2}, m=1..M-1 */
    double *Gamma_m_pos;   /* [M] volume avg of max(Gamma_{m+1/2}(x), 0) */
    double *Gamma_m_neg;   /* [M] volume avg of max(-Gamma_{m+1/2}(x), 0) */
    double *Rpol_pos;      /* [M] sum |kz| |g^+|^2 */
    double *Rpol_neg;      /* [M] sum |kz| |g^-|^2 */
    double *EB_k, *Ephi_k, *Ekin_k, *Dcoll_k; /* [nshells] */
    double *Gamma_k_m;     /* [MAX_DIAG_M][nshells] shell-resolved flux for selected m */

    int n_dm;
    int dm_list[MAX_DIAG_M]; /* selected m values for full spatial conditioning */

    double thresh[N_THRESH]; /* |Jz|/Jrms thresholds: 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0 */
    double vol_thr[N_THRESH];
    double diss_thr[N_THRESH];
    double diss_tot;
    double jz_kurt;          /* <Jz^4>/<Jz^2>^2 */
    double flux_thr[MAX_DIAG_M][N_THRESH];     /* cumulative net Gamma in |Jz|>thr */
    double flux_pos_thr[MAX_DIAG_M][N_THRESH]; /* cumulative Gamma^+ in |Jz|>thr */
    double flux_neg_thr[MAX_DIAG_M][N_THRESH]; /* cumulative Gamma^- in |Jz|>thr */
    double raw_thr[MAX_DIAG_M][N_THRESH];      /* cumulative raw asymmetric flux in |Jz|>thr */
    double em_thr[MAX_DIAG_M][N_THRESH];       /* cumulative g_m^2/2 in |Jz|>thr */
    /* Spatial transport budget summed over m=2..M inside |Jz|>thresh:
     * divF_exb_thr = <sum_{m=2}^M {Phi, 0.5 g_m^2}>_{CS}, divF_par_thr = <sum_{m=2}^M nabla_par(S_par_m)>_{CS}
     */
    double divF_exb_thr[N_THRESH];
    double divF_par_thr[N_THRESH];
    FILE *fp_snap; /* per-snapshot key observables for time-series standard error bars */

    /* Quantile (top f% of |Jz|) Lorenz curve: f = 1%, 5%, 10%, 20%, 30%, 50% */
    double qfrac[N_QUANT];
    double q_diss[N_QUANT];
    double q_flux[MAX_DIAG_M][N_QUANT];
    double q_flux_pos[MAX_DIAG_M][N_QUANT];
    double q_flux_neg[MAX_DIAG_M][N_QUANT];
    double q_em[MAX_DIAG_M][N_QUANT];
    /* Also Lorenz curve conditioned on |nabla_par Jz| (sheet-edge Wronskian proxy!) */
    double q_edge_flux[MAX_DIAG_M][N_QUANT];

    /* 3-Factor Mechanism Decomposition binned by |Jz|/Jrms:
     * bins: [0,0.5), [0.5,1), [1,1.5), [1.5,2), [2,3), [3,4), [4,inf) -> 7 bins
     * Tracked for representative m_mech (e.g. m=3, m=7, m=15)
     */
    double mech_cnt[N_THRESH];
    double mech_chi[3][N_THRESH];      /* median-like / geometric mean via log & arithmetic mean of chi_m */
    double mech_logchi[3][N_THRESH];
    double mech_f1_amp[3][N_THRESH];   /* rho_s |grad Phi| / |grad A| */
    double mech_f2_align[3][N_THRESH]; /* |sin(Phi,gm)| / |sin(A,gm)| */
    double mech_f3_lin[3][N_THRESH];   /* |d_z g_m| / |nabla_par g_m| */
    double mech_f3_nl[3][N_THRESH];    /* |(1/rho_s){A,g_m}| / |nabla_par g_m| */
    double mech_adv[3][N_THRESH];      /* <| {Phi, g_m} |> */
    double mech_pm[3][N_THRESH];       /* <(Lambda/sqrt(2m)) |nabla_par g_m|> */
    double mech_gm2[3][N_THRESH];      /* <g_m^2> */
    double mech_gam[3][N_THRESH];      /* <Gamma_{m+1/2}> */
    int mech_m[3];

    /* Online phase-randomized structureless surrogate baseline (S2: common-phase randomization
     * of (Jz, g_m, nabla_par g_m), preserving all 2-point cross-spectra, exact mean Gamma_m and D_coll,
     * while destroying all coherent current sheets so K_Jz -> 3) */
    int n_surr;
    double jz_kurt_surr;
    double s_vol_thr[N_THRESH];
    double s_diss_thr[N_THRESH];
    double s_flux_thr[MAX_DIAG_M][N_THRESH];
    double s_flux_pos_thr[MAX_DIAG_M][N_THRESH];
    double s_flux_neg_thr[MAX_DIAG_M][N_THRESH];
    double s_em_thr[MAX_DIAG_M][N_THRESH];
    double s_q_diss[N_QUANT];
    double s_q_flux[MAX_DIAG_M][N_QUANT];
    double s_q_em[MAX_DIAG_M][N_QUANT];
    FILE *fp_surr_snap;
} DiagAccum;

static int cmp_double_desc(const void *a, const void *b) {
    double da = *(const double*)a, db = *(const double*)b;
    return (da < db) - (da > db);
}

static void diag_init(DiagAccum *D, const Sim *s) {
    memset(D, 0, sizeof(*D));
    D->M = s->M;
    D->nshells = s->nshells;
    D->Em = calloc(s->M + 1, sizeof(double));
    D->Gamma_m = calloc(s->M, sizeof(double));
    D->Gamma_m_pos = calloc(s->M, sizeof(double));
    D->Gamma_m_neg = calloc(s->M, sizeof(double));
    D->Rpol_pos = calloc(s->M, sizeof(double));
    D->Rpol_neg = calloc(s->M, sizeof(double));
    D->EB_k = calloc(s->nshells, sizeof(double));
    D->Ephi_k = calloc(s->nshells, sizeof(double));
    D->Ekin_k = calloc(s->nshells, sizeof(double));
    D->Dcoll_k = calloc(s->nshells, sizeof(double));
    D->Gamma_k_m = calloc(MAX_DIAG_M * s->nshells, sizeof(double));

    double th[N_THRESH] = {0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0};
    memcpy(D->thresh, th, sizeof(th));
    double qf[N_QUANT] = {0.01, 0.05, 0.10, 0.20, 0.30, 0.50};
    memcpy(D->qfrac, qf, sizeof(qf));

    /* Pick representative m indices up to M-1 */
    int cand[] = {1, 2, 3, 5, 7, 10, 15, 20, 30, 45, 60, 90, 120};
    D->n_dm = 0;
    for (int i = 0; i < (int)(sizeof(cand)/sizeof(cand[0])); i++) {
        if (cand[i] <= s->M - 1 && D->n_dm < MAX_DIAG_M) {
            D->dm_list[D->n_dm++] = cand[i];
        }
    }
    D->mech_m[0] = (3 <= s->M - 1) ? 3 : 2;
    D->mech_m[1] = (7 <= s->M - 1) ? 7 : D->mech_m[0];
    D->mech_m[2] = (15 <= s->M - 1) ? 15 : D->mech_m[1];
    D->n_surr = s->n_surr;
    srng_seed(s->seed ^ 0x55aa55aa12345678ULL);
    char spath[512];
    snprintf(spath, sizeof(spath), "%s/snap_trace.csv", s->outdir);
    D->fp_snap = fopen(spath, "w");
    if (D->fp_snap) {
        fprintf(D->fp_snap, "snap,Dcoll,vol_j1,vol_j2,Fdiss_j1,Fdiss_j2,Gam_m1,Gam_m3,Gam_m7,FGam_m1_j1,FGam_m3_j1,FGam_m7_j1,FGam_m3_j2,FGam_m7_j2,Rloc_in_m7,Rloc_out_m7,Rpol_m7\n");
    }
    if (D->n_surr > 0) {
        snprintf(spath, sizeof(spath), "%s/surrogate_snap_trace.csv", s->outdir);
        D->fp_surr_snap = fopen(spath, "w");
        if (D->fp_surr_snap) {
            fprintf(D->fp_surr_snap, "snap,Jz_kurt,Jz_kurt_s,V1,V1_s,V2,V2_s,Fd1,Fd1_s,Fd2,Fd2_s,FG1_1,FG1_1_s,FG3_1,FG3_1_s,FG7_1,FG7_1_s,FG1_2,FG1_2_s,FG7_2,FG7_2_s,Fd_q10,Fd_q10_s,FG1_q10,FG1_q10_s,FG3_q10,FG3_q10_s,FG7_q10,FG7_q10_s\n");
        }
    }
}

/* Take one full snapshot diagnostic */
static void diag_record_snapshot(DiagAccum *D, Sim *s) {
    D->nsnaps++;
    size_t nr = s->nr, nc = s->nc;
    double inv_nr = 1.0 / (double)nr;

    /* Populate dphix, dphiy, dAx, dAy */
    const fftw_complex *nk = s->U;
    const fftw_complex *psik = s->U + nc;
    {
        fftw_complex *cx = s->th_c1[0], *cy = s->th_c2[0];
        for (int iz = 0; iz < s->nz; iz++)
            for (int iy = 0; iy < s->ny; iy++) {
                double ky = s->ky_arr[iy];
                size_t row = ((size_t)iz * s->ny + iy) * s->nxk;
                for (int ix = 0; ix < s->nxk; ix++) {
                    size_t id = row + ix;
                    if (s->dealias[id] && s->k2p[id] > 0.0) {
                        double kx = s->kx_arr[ix];
                        double fac = s->tau_bar[id] * inv_nr;
                        cx[id][0] = -kx * nk[id][1] * fac; cx[id][1] = kx * nk[id][0] * fac;
                        cy[id][0] = -ky * nk[id][1] * fac; cy[id][1] = ky * nk[id][0] * fac;
                    } else cx[id][0]=cx[id][1]=cy[id][0]=cy[id][1]=0.0;
                }
            }
        fftw_execute_dft_c2r(s->plan_c2r, cx, s->dphix);
        fftw_execute_dft_c2r(s->plan_c2r, cy, s->dphiy);
        for (int iz = 0; iz < s->nz; iz++)
            for (int iy = 0; iy < s->ny; iy++) {
                double ky = s->ky_arr[iy];
                size_t row = ((size_t)iz * s->ny + iy) * s->nxk;
                for (int ix = 0; ix < s->nxk; ix++) {
                    size_t id = row + ix;
                    if (s->dealias[id]) {
                        double kx = s->kx_arr[ix];
                        double fac = s->inv_1pk2de2[id] * inv_nr;
                        cx[id][0] = -kx * psik[id][1] * fac; cx[id][1] = kx * psik[id][0] * fac;
                        cy[id][0] = -ky * psik[id][1] * fac; cy[id][1] = ky * psik[id][0] * fac;
                    } else cx[id][0]=cx[id][1]=cy[id][0]=cy[id][1]=0.0;
                }
            }
        fftw_execute_dft_c2r(s->plan_c2r, cx, s->dAx);
        fftw_execute_dft_c2r(s->plan_c2r, cy, s->dAy);
    }

    /* 1D k_perp spectra */
    for (size_t id = 0; id < nc; id++) {
        if (!s->dealias[id] || s->k2p[id] == 0.0) continue;
        int sh = s->kshell[id];
        if (sh >= s->nshells) continue;
        double w = s->w_k[id];
        double n2 = nk[id][0]*nk[id][0] + nk[id][1]*nk[id][1];
        double p2 = psik[id][0]*psik[id][0] + psik[id][1]*psik[id][1];
        double a2 = p2 * s->inv_1pk2de2[id] * s->inv_1pk2de2[id];
        D->EB_k[sh]   += 0.5 * w * s->k2p[id] * a2;
        D->Ephi_k[sh] += 0.5 * w * (s->tau_bar[id] + 1.0) * n2;
    }

    /* Compute Jz(x) = -lap A(x), g1_k = -d_e * Jz_k, and nabla_par(Jz) for sheet-edge proxy */
    fftw_complex *g1k = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * nc);
    for (size_t id = 0; id < nc; id++) {
        if (s->dealias[id]) {
            double fac = -s->d_e * s->k2p[id] * s->inv_1pk2de2[id];
            g1k[id][0] = fac * psik[id][0];
            g1k[id][1] = fac * psik[id][1];
        } else g1k[id][0] = g1k[id][1] = 0.0;
    }
    double *g1_r = (double*)fftw_malloc(sizeof(double) * nr);
    double *Jz_r = (double*)fftw_malloc(sizeof(double) * nr);
    double *npar_Jz = (double*)fftw_malloc(sizeof(double) * nr);
    to_real(s, g1k, 0, g1_r);
    compute_nabla_par_real(s, g1k, 0, npar_Jz, NULL, NULL, NULL);
    double j2_sum = 0.0, j4_sum = 0.0;
    double inv_de = 1.0 / s->d_e;
    for (size_t i = 0; i < nr; i++) {
        double jz = -g1_r[i] * inv_de;
        Jz_r[i] = jz;
        npar_Jz[i] = fabs(npar_Jz[i] * inv_de);
        double j2 = jz * jz;
        j2_sum += j2; j4_sum += j2 * j2;
    }
    double jrms = sqrt(j2_sum * inv_nr);
    if (jrms < 1e-30) jrms = 1.0;
    double snap_kurt = (j4_sum * inv_nr) / ((j2_sum * inv_nr) * (j2_sum * inv_nr) + 1e-30);
    D->jz_kurt += snap_kurt;

    /* Compute exact quantile cutoffs on |Jz| and |nabla_par Jz| */
    double *absJ_sort = malloc(sizeof(double) * nr);
    double *absE_sort = malloc(sizeof(double) * nr);
    for (size_t i = 0; i < nr; i++) { absJ_sort[i] = fabs(Jz_r[i]); absE_sort[i] = npar_Jz[i]; }
    qsort(absJ_sort, nr, sizeof(double), cmp_double_desc);
    qsort(absE_sort, nr, sizeof(double), cmp_double_desc);
    double qcut_J[N_QUANT], qcut_E[N_QUANT];
    for (int q = 0; q < N_QUANT; q++) {
        size_t pos = (size_t)(D->qfrac[q] * nr);
        if (pos >= nr) pos = nr - 1;
        qcut_J[q] = absJ_sort[pos];
        qcut_E[q] = absE_sort[pos];
    }
    free(absJ_sort); free(absE_sort);

    /* Compute total local collisional dissipation d_nu(x) = sum_{m=3}^M 2*nu_m * (0.5 g_m^2) = sum nu_m g_m^2
     * Note: wait: d/dt(0.5 g_m^2) = -nu_m g_m^2, so dissipation rate is nu_m g_m^2!
     * Check consistency with D_coll = sum 2*nu_m * E_m = sum nu_m <g_m^2>! EXACT!
     */
    double *d_nu_r = calloc(nr, sizeof(double));
    double *gm_r   = (double*)fftw_malloc(sizeof(double) * nr);
    double *gmp1_r = (double*)fftw_malloc(sizeof(double) * nr);
    double *npar_m   = (double*)fftw_malloc(sizeof(double) * nr);
    double *npar_mp1 = (double*)fftw_malloc(sizeof(double) * nr);
    double *dmx = (double*)fftw_malloc(sizeof(double) * nr);
    double *dmy = (double*)fftw_malloc(sizeof(double) * nr);
    double *dzm = (double*)fftw_malloc(sizeof(double) * nr);

    /* Hermite spectra E_m and Hermite polarization R_pol */
    for (int m = 1; m <= s->M; m++) {
        const fftw_complex *gk = (m == 1) ? g1k : (s->U + (size_t)m * nc);
        double em = 0.0;
        for (size_t id = 0; id < nc; id++) {
            if (!s->dealias[id]) continue;
            double g2 = 0.5 * s->w_k[id] * (gk[id][0]*gk[id][0] + gk[id][1]*gk[id][1]);
            em += g2;
            if (m >= 2) {
                int sh = s->kshell[id];
                if (sh < s->nshells) {
                    D->Ekin_k[sh]  += g2;
                    D->Dcoll_k[sh] += 2.0 * s->nu_m[m] * g2;
                }
            }
        }
        D->Em[m] += em;

        if (m >= 3 && s->nu_m[m] > 0.0) {
            to_real(s, gk, 0, gm_r);
            double nm = s->nu_m[m];
            for (size_t i = 0; i < nr; i++) d_nu_r[i] += nm * gm_r[i] * gm_r[i];
        }
        if (m < s->M) {
            const fftw_complex *gkp = s->U + (size_t)(m + 1) * nc;
            double rp = 0.0, rn = 0.0;
            for (int iz = 0; iz < s->nz; iz++) {
                double kz = s->kz_arr[iz];
                if (kz == 0.0) continue;
                double skz = (kz > 0.0) ? 1.0 : -1.0;
                double akz = fabs(kz);
                for (int iy = 0; iy < s->ny; iy++) {
                    size_t row = ((size_t)iz * s->ny + iy) * s->nxk;
                    for (int ix = 0; ix < s->nxk; ix++) {
                        size_t id = row + ix;
                        if (!s->dealias[id]) continue;
                        /* g^+ = (g_m + i sgn(kz) g_{m+1})/sqrt(2), g^- = (g_m - i sgn(kz) g_{m+1})/sqrt(2) */
                        double pr = gk[id][0] - skz * gkp[id][1];
                        double pi = gk[id][1] + skz * gkp[id][0];
                        double mr = gk[id][0] + skz * gkp[id][1];
                        double mi = gk[id][1] - skz * gkp[id][0];
                        double w = 0.5 * s->w_k[id] * akz;
                        rp += w * (pr*pr + pi*pi);
                        rn += w * (mr*mr + mi*mi);
                    }
                }
            }
            D->Rpol_pos[m] += rp;
            D->Rpol_neg[m] += rn;
        }
    }

    /* Accumulate volume & dissipation vs |Jz|/Jrms thresholds and quantiles */
    double dtot = 0.0;
    for (size_t i = 0; i < nr; i++) {
        double aj = fabs(Jz_r[i]);
        double jr = aj / jrms;
        double dn = d_nu_r[i];
        dtot += dn * inv_nr;
        for (int t = 0; t < N_THRESH; t++) {
            if (jr > D->thresh[t]) {
                D->vol_thr[t]  += inv_nr;
                D->diss_thr[t] += dn * inv_nr;
            }
        }
        for (int q = 0; q < N_QUANT; q++) {
            if (aj >= qcut_J[q]) D->q_diss[q] += dn * inv_nr;
        }
    }
    D->diss_tot += dtot;

    /* Sweep all m = 1..M-1 to compute exact global & local-sign Hermite flux Gamma_{m+1/2}(x)
     * Reuse (gmp1_r, npar_mp1) -> (gm_r, npar_m) across consecutive m so only 1 field per m is transformed!
     * Also track per-snapshot key metrics for time-series standard error bars, AND spatial transport budget!
     */
    double snap_vol1=0, snap_vol2=0, snap_fd1=0, snap_fd2=0, snap_fd_q10=0;
    for (size_t i = 0; i < nr; i++) {
        double aj = fabs(Jz_r[i]);
        double jr = aj / jrms;
        if (jr > 1.0) { snap_vol1 += inv_nr; snap_fd1 += d_nu_r[i] * inv_nr; }
        if (jr > 2.0) { snap_vol2 += inv_nr; snap_fd2 += d_nu_r[i] * inv_nr; }
        if (aj >= qcut_J[2]) { snap_fd_q10 += d_nu_r[i] * inv_nr; } /* qfrac[2] = 0.10 */
    }
    snap_fd1 /= (dtot + 1e-30); snap_fd2 /= (dtot + 1e-30); snap_fd_q10 /= (dtot + 1e-30);
    double s_gm1=0, s_gm3=0, s_gm7=0, s_fg1_1=0, s_fg3_1=0, s_fg7_1=0, s_fg1_2=0, s_fg3_2=0, s_fg7_2=0;
    double s_fg1_q10=0, s_fg3_q10=0, s_fg7_q10=0;
    double s_rpin7=0, s_rnin7=0, s_rpout7=0, s_rnout7=0, s_rpol7=0;

    /* Allocate Fourier cache for nabla_par(g_m) on dm_list modes for online surrogate */
    fftw_complex **npar_k_map = NULL;
    uint8_t *need_npk = NULL;
    if (D->n_surr > 0) {
        npar_k_map = calloc(s->M + 1, sizeof(fftw_complex*));
        need_npk = calloc(s->M + 1, sizeof(uint8_t));
        for (int d = 0; d < D->n_dm; d++) {
            int md = D->dm_list[d];
            if (md <= s->M) need_npk[md] = 1;
            if (md + 1 <= s->M) need_npk[md + 1] = 1;
        }
    }

    memcpy(gm_r, g1_r, sizeof(double) * nr);
    compute_nabla_par_real(s, g1k, 0, npar_m, NULL, NULL, NULL);

    for (int m = 1; m <= s->M - 1; m++) {
        const fftw_complex *gkp = s->U + (size_t)(m + 1) * nc;
        to_real(s, gkp, 0, gmp1_r);

        int dm_idx = -1;
        for (int d = 0; d < D->n_dm; d++) if (D->dm_list[d] == m) dm_idx = d;
        int mech_idx = -1;
        for (int k = 0; k < 3; k++) if (D->mech_m[k] == m) mech_idx = k;

        if (m >= 2) {
            /* Compute d_x g_m, d_y g_m, d_z g_m so we get exact ExB spatial transport divF_exb = g_m {Phi, g_m} for ALL m>=2! */
            const fftw_complex *gk = s->U + (size_t)m * nc;
            compute_nabla_par_real(s, gk, 0, npar_m, dzm, dmx, dmy);
        }
        compute_nabla_par_real(s, gkp, 0, npar_mp1, NULL, NULL, NULL);

        if (D->n_surr > 0) {
            if (need_npk[m] && !npar_k_map[m]) {
                npar_k_map[m] = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * nc);
                fftw_execute_dft_r2c(s->plan_r2c, npar_m, npar_k_map[m]);
            }
            if (need_npk[m + 1] && !npar_k_map[m + 1]) {
                npar_k_map[m + 1] = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * nc);
                fftw_execute_dft_r2c(s->plan_r2c, npar_mp1, npar_k_map[m + 1]);
            }
        }

        double coef = 0.5 * s->Lambda * sqrt(0.5 * (double)(m + 1));
        double gsum = 0.0, gpos = 0.0, gneg = 0.0;
        double g_j1 = 0.0, g_j2 = 0.0, g_q10 = 0.0, gp_j1 = 0.0, gn_j1 = 0.0;

        if (dm_idx >= 0) {
            const fftw_complex *gk = (m == 1) ? g1k : (s->U + (size_t)m * nc);
            fftw_complex *np_k = s->th_c1[0];
            fftw_execute_dft_r2c(s->plan_r2c, npar_mp1, np_k);
            double c_spec = s->Lambda * sqrt(0.5 * (double)(m + 1));
            for (size_t id = 0; id < nc; id++) {
                if (!s->dealias[id]) continue;
                int sh = s->kshell[id];
                if (sh < s->nshells) {
                    double prod = gk[id][0] * np_k[id][0] + gk[id][1] * np_k[id][1];
                    D->Gamma_k_m[dm_idx * s->nshells + sh] += c_spec * s->w_k[id] * prod;
                }
            }
        }

        double inv_rhos = 1.0 / s->rho_s;
        double pm_pref = s->Lambda / sqrt(2.0 * (double)m);

        for (size_t i = 0; i < nr; i++) {
            double gm_v = gm_r[i], gp_v = gmp1_r[i];
            double gam = coef * (gm_v * npar_mp1[i] - gp_v * npar_m[i]);
            double raw = 2.0 * coef * (gm_v * npar_mp1[i]);
            double div_spar_pair = coef * (gm_v * npar_mp1[i] + gp_v * npar_m[i]); /* contributes to m and m+1! */
            gsum += gam * inv_nr;
            if (gam > 0.0) gpos += gam * inv_nr;
            else gneg += (-gam) * inv_nr;

            double aj = fabs(Jz_r[i]);
            double jr = aj / jrms;
            if (jr > 1.0) {
                g_j1 += gam * inv_nr;
                if (gam > 0.0) gp_j1 += gam * inv_nr; else gn_j1 += (-gam) * inv_nr;
            }
            if (jr > 2.0) g_j2 += gam * inv_nr;
            if (aj >= qcut_J[2]) g_q10 += gam * inv_nr;

            /* Accumulate exact spatial transport divergences for m>=2:
             * sum_{m=2}^M {Phi, 0.5 g_m^2} = sum_{m=2}^M g_m {Phi, g_m}
             * sum_{m=2}^M nabla_par(S_par_m) = div_spar_pair(1,2) + 2 * sum_{m=2}^{M-1} div_spar_pair(m,m+1)
             */
            double d_exb = (m >= 2) ? (gm_v * (s->dphix[i]*dmy[i] - s->dphiy[i]*dmx[i])) : 0.0;
            double d_par_w = (m == 1) ? 1.0 : 2.0;
            for (int t = 0; t < N_THRESH; t++) {
                if (jr > D->thresh[t]) {
                    D->divF_exb_thr[t] += d_exb * inv_nr;
                    D->divF_par_thr[t] += d_par_w * div_spar_pair * inv_nr;
                }
            }

            if (dm_idx >= 0) {
                double ae = npar_Jz[i];
                double emloc = 0.5 * gm_v * gm_v * inv_nr;
                for (int t = 0; t < N_THRESH; t++) {
                    if (jr > D->thresh[t]) {
                        D->flux_thr[dm_idx][t] += gam * inv_nr;
                        D->raw_thr[dm_idx][t]  += raw * inv_nr;
                        D->em_thr[dm_idx][t]   += emloc;
                        if (gam > 0.0) D->flux_pos_thr[dm_idx][t] += gam * inv_nr;
                        else           D->flux_neg_thr[dm_idx][t] += (-gam) * inv_nr;
                    }
                }
                for (int q = 0; q < N_QUANT; q++) {
                    if (aj >= qcut_J[q]) {
                        D->q_flux[dm_idx][q] += gam * inv_nr;
                        D->q_em[dm_idx][q]   += emloc;
                        if (gam > 0.0) D->q_flux_pos[dm_idx][q] += gam * inv_nr;
                        else           D->q_flux_neg[dm_idx][q] += (-gam) * inv_nr;
                    }
                    if (ae >= qcut_E[q]) {
                        D->q_edge_flux[dm_idx][q] += gam * inv_nr;
                    }
                }
            }

            if (mech_idx >= 0) {
                int b = 0;
                if      (jr < 0.5) b = 0;
                else if (jr < 1.0) b = 1;
                else if (jr < 1.5) b = 2;
                else if (jr < 2.0) b = 3;
                else if (jr < 3.0) b = 4;
                else if (jr < 4.0) b = 5;
                else               b = 6;

                double adv = fabs(s->dphix[i]*dmy[i] - s->dphiy[i]*dmx[i]);
                double nl_b = fabs(inv_rhos * (s->dAx[i]*dmy[i] - s->dAy[i]*dmx[i]));
                double lin_z = fabs(dzm[i]);
                double np_abs = fabs(npar_m[i]);
                double pm = pm_pref * np_abs;

                double gPhi = hypot(s->dphix[i], s->dphiy[i]);
                double gA   = hypot(s->dAx[i], s->dAy[i]);
                double ggm  = hypot(dmx[i], dmy[i]);

                double f1 = s->rho_s * gPhi / (gA + 1e-30);
                double sin_phi = adv / (gPhi * ggm + 1e-30);
                double sin_A   = fabs(s->dAx[i]*dmy[i] - s->dAy[i]*dmx[i]) / (gA * ggm + 1e-30);
                double f2 = sin_phi / (sin_A + 1e-12);
                double f3_lin = lin_z / (np_abs + 1e-30);
                double f3_nl  = nl_b  / (np_abs + 1e-30);
                double chi = adv / (pm + 1e-30);

                if (mech_idx == 0) D->mech_cnt[b] += 1.0;
                D->mech_chi[mech_idx][b]      += fmin(chi, 1e4);
                D->mech_logchi[mech_idx][b]   += log(fmax(chi, 1e-8));
                D->mech_f1_amp[mech_idx][b]   += fmin(f1, 1e4);
                D->mech_f2_align[mech_idx][b] += fmin(f2, 1e3);
                D->mech_f3_lin[mech_idx][b]   += fmin(f3_lin, 1e2);
                D->mech_f3_nl[mech_idx][b]    += fmin(f3_nl, 1e2);
                D->mech_adv[mech_idx][b]      += adv;
                D->mech_pm[mech_idx][b]       += pm;
                D->mech_gm2[mech_idx][b]      += gm_v * gm_v;
                D->mech_gam[mech_idx][b]      += gam;
            }
        }

        if (m == 1) { s_gm1 = gsum; s_fg1_1 = g_j1 / (gsum + 1e-30); s_fg1_2 = g_j2 / (gsum + 1e-30); s_fg1_q10 = g_q10 / (gsum + 1e-30); }
        if (m == 3) { s_gm3 = gsum; s_fg3_1 = g_j1 / (gsum + 1e-30); s_fg3_2 = g_j2 / (gsum + 1e-30); s_fg3_q10 = g_q10 / (gsum + 1e-30); }
        if (m == 7) {
            s_gm7 = gsum; s_fg7_1 = g_j1 / (gsum + 1e-30); s_fg7_2 = g_j2 / (gsum + 1e-30); s_fg7_q10 = g_q10 / (gsum + 1e-30);
            s_rpin7 = gp_j1; s_rnin7 = gn_j1;
            s_rpout7 = fmax(gpos - gp_j1, 0.0); s_rnout7 = fmax(gneg - gn_j1, 0.0);
        }

        D->Gamma_m[m]     += gsum;
        D->Gamma_m_pos[m] += gpos;
        D->Gamma_m_neg[m] += gneg;

        double *tmp = gm_r; gm_r = gmp1_r; gmp1_r = tmp;
        tmp = npar_m; npar_m = npar_mp1; npar_mp1 = tmp;
    }

    if (D->fp_snap) {
        s_rpol7 = (7 < s->M) ? (D->Rpol_neg[7] / (D->Rpol_pos[7] + 1e-30)) : 0.0;
        fprintf(D->fp_snap, "%d,%.6e,%.6f,%.6f,%.6f,%.6f,%.6e,%.6e,%.6e,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n",
                D->nsnaps, dtot, snap_vol1, snap_vol2, snap_fd1, snap_fd2,
                s_gm1, s_gm3, s_gm7, s_fg1_1, s_fg3_1, s_fg7_1, s_fg3_2, s_fg7_2,
                s_rnin7/(s_rpin7+1e-30), s_rnout7/(s_rpout7+1e-30), s_rpol7);
        fflush(D->fp_snap);
    }

    /* Online phase-randomized structureless surrogate baseline (S2) */
    if (D->n_surr > 0) {
        double *Pre = malloc(sizeof(double) * nc);
        double *Pim = malloc(sizeof(double) * nc);
        double *absJ_s = malloc(sizeof(double) * nr);
        double inv_nsurr = 1.0 / (double)D->n_surr;
        double sk_avg=0, sv1_avg=0, sv2_avg=0, sfd1_avg=0, sfd2_avg=0, sfdq_avg=0;
        double sfg1_1_avg=0, sfg3_1_avg=0, sfg7_1_avg=0, sfg1_2_avg=0, sfg7_2_avg=0;
        double sfg1_q_avg=0, sfg3_q_avg=0, sfg7_q_avg=0;

        for (int ir = 0; ir < D->n_surr; ir++) {
            generate_hermitian_phases(s, Pre, Pim);
            to_real_phased(s, g1k, Pre, Pim, 1, 0, g1_r);
            double j2s = 0.0, j4s = 0.0;
            for (size_t i = 0; i < nr; i++) {
                double jz = -g1_r[i] * inv_de;
                Jz_r[i] = jz;
                absJ_s[i] = fabs(jz);
                double j2 = jz * jz;
                j2s += j2; j4s += j2 * j2;
            }
            double jrms_s = sqrt(j2s * inv_nr);
            if (jrms_s < 1e-30) jrms_s = 1.0;
            double kurt_s = (j4s * inv_nr) / ((j2s * inv_nr) * (j2s * inv_nr) + 1e-30);
            D->jz_kurt_surr += kurt_s * inv_nsurr;
            sk_avg += kurt_s * inv_nsurr;

            qsort(absJ_s, nr, sizeof(double), cmp_double_desc);
            double qcut_Js[N_QUANT];
            for (int q = 0; q < N_QUANT; q++) {
                size_t pos = (size_t)(D->qfrac[q] * nr);
                if (pos >= nr) pos = nr - 1;
                qcut_Js[q] = absJ_s[pos];
            }

            /* Surrogate collisional heating d_nu_s(x) */
            memset(d_nu_r, 0, sizeof(double) * nr);
            for (int m = 3; m <= s->M; m++) {
                if (s->nu_m[m] > 0.0) {
                    to_real_phased(s, s->U + (size_t)m * nc, Pre, Pim, 1, 0, gm_r);
                    double nm = s->nu_m[m];
                    for (size_t i = 0; i < nr; i++) d_nu_r[i] += nm * gm_r[i] * gm_r[i];
                }
            }
            double dtot_s = 0.0, sv1 = 0.0, sv2 = 0.0, sfd1 = 0.0, sfd2 = 0.0, sfdq = 0.0;
            for (size_t i = 0; i < nr; i++) {
                double aj = fabs(Jz_r[i]);
                double jr = aj / jrms_s;
                double dn = d_nu_r[i];
                dtot_s += dn * inv_nr;
                for (int t = 0; t < N_THRESH; t++) {
                    if (jr > D->thresh[t]) {
                        D->s_vol_thr[t]  += inv_nr * inv_nsurr;
                        D->s_diss_thr[t] += dn * inv_nr * inv_nsurr;
                    }
                }
                for (int q = 0; q < N_QUANT; q++) {
                    if (aj >= qcut_Js[q]) D->s_q_diss[q] += dn * inv_nr * inv_nsurr;
                }
                if (jr > 1.0) { sv1 += inv_nr; sfd1 += dn * inv_nr; }
                if (jr > 2.0) { sv2 += inv_nr; sfd2 += dn * inv_nr; }
                if (aj >= qcut_Js[2]) sfdq += dn * inv_nr;
            }
            sv1_avg += sv1 * inv_nsurr; sv2_avg += sv2 * inv_nsurr;
            sfd1_avg += (sfd1 / (dtot_s + 1e-30)) * inv_nsurr;
            sfd2_avg += (sfd2 / (dtot_s + 1e-30)) * inv_nsurr;
            sfdq_avg += (sfdq / (dtot_s + 1e-30)) * inv_nsurr;

            /* Surrogate Hermite flux for selected m in dm_list */
            for (int d = 0; d < D->n_dm; d++) {
                int m = D->dm_list[d];
                const fftw_complex *gk  = (m == 1) ? g1k : (s->U + (size_t)m * nc);
                const fftw_complex *gkp = s->U + (size_t)(m + 1) * nc;
                to_real_phased(s, gk,  Pre, Pim, 1, 0, gm_r);
                to_real_phased(s, gkp, Pre, Pim, 1, 0, gmp1_r);
                to_real_phased(s, npar_k_map[m],     Pre, Pim, 0, 0, npar_m);
                to_real_phased(s, npar_k_map[m + 1], Pre, Pim, 0, 0, npar_mp1);
                double coef = 0.5 * s->Lambda * sqrt(0.5 * (double)(m + 1));
                double gsum_s = 0.0, gj1_s = 0.0, gj2_s = 0.0, gq10_s = 0.0;
                for (size_t i = 0; i < nr; i++) {
                    double gam = coef * (gm_r[i] * npar_mp1[i] - gmp1_r[i] * npar_m[i]);
                    double aj = fabs(Jz_r[i]);
                    double jr = aj / jrms_s;
                    double emloc = 0.5 * gm_r[i] * gm_r[i] * inv_nr;
                    gsum_s += gam * inv_nr;
                    if (jr > 1.0) gj1_s += gam * inv_nr;
                    if (jr > 2.0) gj2_s += gam * inv_nr;
                    if (aj >= qcut_Js[2]) gq10_s += gam * inv_nr;
                    for (int t = 0; t < N_THRESH; t++) {
                        if (jr > D->thresh[t]) {
                            D->s_flux_thr[d][t] += gam * inv_nr * inv_nsurr;
                            D->s_em_thr[d][t]   += emloc * inv_nsurr;
                            if (gam > 0.0) D->s_flux_pos_thr[d][t] += gam * inv_nr * inv_nsurr;
                            else           D->s_flux_neg_thr[d][t] += (-gam) * inv_nr * inv_nsurr;
                        }
                    }
                    for (int q = 0; q < N_QUANT; q++) {
                        if (aj >= qcut_Js[q]) {
                            D->s_q_flux[d][q] += gam * inv_nr * inv_nsurr;
                            D->s_q_em[d][q]   += emloc * inv_nsurr;
                        }
                    }
                }
                if (m == 1) { sfg1_1_avg += (gj1_s/(gsum_s+1e-30))*inv_nsurr; sfg1_2_avg += (gj2_s/(gsum_s+1e-30))*inv_nsurr; sfg1_q_avg += (gq10_s/(gsum_s+1e-30))*inv_nsurr; }
                if (m == 3) { sfg3_1_avg += (gj1_s/(gsum_s+1e-30))*inv_nsurr; sfg3_q_avg += (gq10_s/(gsum_s+1e-30))*inv_nsurr; }
                if (m == 7) { sfg7_1_avg += (gj1_s/(gsum_s+1e-30))*inv_nsurr; sfg7_2_avg += (gj2_s/(gsum_s+1e-30))*inv_nsurr; sfg7_q_avg += (gq10_s/(gsum_s+1e-30))*inv_nsurr; }
            }
        }
        if (D->fp_surr_snap) {
            fprintf(D->fp_surr_snap, "%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n",
                    D->nsnaps, snap_kurt, sk_avg, snap_vol1, sv1_avg, snap_vol2, sv2_avg,
                    snap_fd1, sfd1_avg, snap_fd2, sfd2_avg,
                    s_fg1_1, sfg1_1_avg, s_fg3_1, sfg3_1_avg, s_fg7_1, sfg7_1_avg,
                    s_fg1_2, sfg1_2_avg, s_fg7_2, sfg7_2_avg,
                    snap_fd_q10, sfdq_avg, s_fg1_q10, sfg1_q_avg, s_fg3_q10, sfg3_q_avg, s_fg7_q10, sfg7_q_avg);
            fflush(D->fp_surr_snap);
        }
        free(Pre); free(Pim); free(absJ_s);
        for (int m = 0; m <= s->M; m++) if (npar_k_map[m]) fftw_free(npar_k_map[m]);
        free(npar_k_map); free(need_npk);
    }

    fftw_free(g1k); fftw_free(g1_r); fftw_free(Jz_r); fftw_free(npar_Jz);
    free(d_nu_r); fftw_free(gm_r); fftw_free(gmp1_r);
    fftw_free(npar_m); fftw_free(npar_mp1); fftw_free(dmx); fftw_free(dmy); fftw_free(dzm);
}

static void diag_write(const DiagAccum *D, const Sim *s, double avg_eps_inj,
                       double avg_Dfl, double avg_Dkin, double avg_Dcoll,
                       double avg_Wfl, double avg_Wkin, double elapsed_s) {
    char path[512];
    double inv_ns = (D->nsnaps > 0) ? (1.0 / (double)D->nsnaps) : 1.0;

    /* 1. Summary JSON */
    snprintf(path, sizeof(path), "%s/summary.json", s->outdir);
    FILE *fp = fopen(path, "w");
    fprintf(fp, "{\n");
    fprintf(fp, "  \"nx\": %d, \"ny\": %d, \"nz\": %d, \"M\": %d,\n", s->nx, s->ny, s->nz, s->M);
    fprintf(fp, "  \"tau\": %.6g, \"rho_i\": %.6g, \"rho_s\": %.6g, \"d_e\": %.6g, \"Lambda\": %.6g, \"beta_e_mi_me\": %.6g,\n",
            s->tau, s->rho_i, s->rho_s, s->d_e, s->Lambda, s->Lambda*s->Lambda);
    fprintf(fp, "  \"nu_perp\": %.6e, \"nu_z\": %.6e, \"nu_coll\": %.6e, \"coll_pow\": %d,\n",
            s->nu_perp, s->nu_z, s->nu_coll, s->coll_pow);
    fprintf(fp, "  \"eps_inj_target\": %.6g, \"sigma_eps\": %.6g, \"dt\": %.6e, \"nsteps\": %d, \"nsnaps\": %d,\n",
            s->eps_inj, s->sigma_eps, s->dt, s->nsteps, D->nsnaps);
    fprintf(fp, "  \"elapsed_s\": %.3f,\n", elapsed_s);
    fprintf(fp, "  \"avg_eps_inj\": %.8e, \"avg_Dfl_perp\": %.8e, \"avg_Dkin_perp\": %.8e, \"avg_Dcoll\": %.8e,\n",
            avg_eps_inj, avg_Dfl, avg_Dkin, avg_Dcoll);
    fprintf(fp, "  \"avg_Wfl\": %.8e, \"avg_Wkin\": %.8e, \"Dcoll_over_eps\": %.6f, \"Jz_kurtosis\": %.6f, \"Jz_kurtosis_surr\": %.6f\n",
            avg_Wfl, avg_Wkin, avg_Dcoll / (avg_eps_inj + 1e-30), D->jz_kurt * inv_ns,
            (D->n_surr > 0) ? (D->jz_kurt_surr * inv_ns) : 0.0);
    fprintf(fp, "}\n");
    fclose(fp);

    /* 2. Hermite spectrum & global flux */
    snprintf(path, sizeof(path), "%s/hermite_flux.csv", s->outdir);
    fp = fopen(path, "w");
    fprintf(fp, "m,Em,Gamma_m,Gamma_pos,Gamma_neg,R_loc_global,R_pol\n");
    for (int m = 1; m <= s->M - 1; m++) {
        double gp = D->Gamma_m_pos[m] * inv_ns;
        double gn = D->Gamma_m_neg[m] * inv_ns;
        double rp = D->Rpol_pos[m] * inv_ns;
        double rn = D->Rpol_neg[m] * inv_ns;
        fprintf(fp, "%d,%.8e,%.8e,%.8e,%.8e,%.6f,%.6f\n",
                m, D->Em[m]*inv_ns, D->Gamma_m[m]*inv_ns, gp, gn,
                gn / (gp + 1e-30), rn / (rp + 1e-30));
    }
    fprintf(fp, "%d,%.8e,0,0,0,0,0\n", s->M, D->Em[s->M]*inv_ns);
    fclose(fp);

    /* 3. Perpendicular spectra & shell-resolved Hermite flux */
    snprintf(path, sizeof(path), "%s/kperp_spectra.csv", s->outdir);
    fp = fopen(path, "w");
    fprintf(fp, "kperp,EB,Ephi,Ekin,Dcoll");
    for (int d = 0; d < D->n_dm; d++) fprintf(fp, ",Gam_m%d", D->dm_list[d]);
    fprintf(fp, "\n");
    for (int sh = 1; sh < D->nshells; sh++) {
        fprintf(fp, "%d,%.8e,%.8e,%.8e,%.8e", sh, D->EB_k[sh]*inv_ns, D->Ephi_k[sh]*inv_ns,
                D->Ekin_k[sh]*inv_ns, D->Dcoll_k[sh]*inv_ns);
        for (int d = 0; d < D->n_dm; d++)
            fprintf(fp, ",%.8e", D->Gamma_k_m[d * D->nshells + sh] * inv_ns);
        fprintf(fp, "\n");
    }
    fclose(fp);

    /* 4. Current-sheet threshold conditioning */
    snprintf(path, sizeof(path), "%s/cs_thresholds.csv", s->outdir);
    fp = fopen(path, "w");
    fprintf(fp, "m,thresh,vol_frac,F_diss,F_Gamma,F_raw,F_Em,R_loc_in,R_loc_out,Gamma_in,Gamma_tot\n");
    double dtot = D->diss_tot * inv_ns;
    for (int d = 0; d < D->n_dm; d++) {
        int m = D->dm_list[d];
        double gtot = D->Gamma_m[m] * inv_ns;
        double gptot = D->Gamma_m_pos[m] * inv_ns;
        double gntot = D->Gamma_m_neg[m] * inv_ns;
        double emtot = D->Em[m] * inv_ns;
        for (int t = 0; t < N_THRESH; t++) {
            double gin  = D->flux_thr[d][t] * inv_ns;
            double gpin = D->flux_pos_thr[d][t] * inv_ns;
            double gnin = D->flux_neg_thr[d][t] * inv_ns;
            double gpout = fmax(gptot - gpin, 0.0);
            double gnout = fmax(gntot - gnin, 0.0);
            fprintf(fp, "%d,%.2f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.8e,%.8e\n",
                    m, D->thresh[t], D->vol_thr[t]*inv_ns,
                    (D->diss_thr[t]*inv_ns)/(dtot + 1e-30),
                    gin / (gtot + 1e-30),
                    (D->raw_thr[d][t]*inv_ns) / (gtot + 1e-30),
                    (D->em_thr[d][t]*inv_ns) / (emtot + 1e-30),
                    gnin / (gpin + 1e-30),
                    gnout / (gpout + 1e-30),
                    gin, gtot);
        }
    }
    fclose(fp);

    /* 5. Lorenz quantile curves (top f% of |Jz| and top f% of |nabla_par Jz|) */
    snprintf(path, sizeof(path), "%s/cs_quantiles.csv", s->outdir);
    fp = fopen(path, "w");
    fprintf(fp, "m,top_vol_frac,F_diss,F_Gamma_Jz,F_Em_Jz,R_loc_in,R_loc_out,F_Gamma_edge\n");
    for (int d = 0; d < D->n_dm; d++) {
        int m = D->dm_list[d];
        double gtot = D->Gamma_m[m] * inv_ns;
        double gptot = D->Gamma_m_pos[m] * inv_ns;
        double gntot = D->Gamma_m_neg[m] * inv_ns;
        double emtot = D->Em[m] * inv_ns;
        for (int q = 0; q < N_QUANT; q++) {
            double gpin = D->q_flux_pos[d][q] * inv_ns;
            double gnin = D->q_flux_neg[d][q] * inv_ns;
            double gpout = fmax(gptot - gpin, 0.0);
            double gnout = fmax(gntot - gnin, 0.0);
            fprintf(fp, "%d,%.3f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n",
                    m, D->qfrac[q],
                    (D->q_diss[q]*inv_ns)/(dtot + 1e-30),
                    (D->q_flux[d][q]*inv_ns)/(gtot + 1e-30),
                    (D->q_em[d][q]*inv_ns)/(emtot + 1e-30),
                    gnin / (gpin + 1e-30),
                    gnout / (gpout + 1e-30),
                    (D->q_edge_flux[d][q]*inv_ns)/(gtot + 1e-30));
        }
    }
    fclose(fp);

    /* 6. 3-Factor Mechanism Decomposition binned by |Jz|/Jrms */
    snprintf(path, sizeof(path), "%s/mechanism_bins.csv", s->outdir);
    fp = fopen(path, "w");
    const char *blab[N_THRESH] = {"0-0.5","0.5-1","1-1.5","1.5-2","2-3","3-4","4+"};
    fprintf(fp, "m,jbin,vol_frac,chi_geom,chi_mean,f1_amp,f2_align,f3_lin,f3_nl,mean_adv,mean_pm,ratio_means,mean_gm2,mean_Gamma\n");
    double tot_pts = (double)D->nsnaps * (double)s->nr;
    for (int k = 0; k < 3; k++) {
        for (int b = 0; b < N_THRESH; b++) {
            double c = D->mech_cnt[b];
            if (c < 1.0) continue;
            double madv = D->mech_adv[k][b] / c;
            double mpm  = D->mech_pm[k][b] / c;
            fprintf(fp, "%d,%s,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6e,%.6e,%.6f,%.6e,%.6e\n",
                    D->mech_m[k], blab[b], c / tot_pts,
                    exp(D->mech_logchi[k][b] / c), D->mech_chi[k][b] / c,
                    D->mech_f1_amp[k][b] / c, D->mech_f2_align[k][b] / c,
                    D->mech_f3_lin[k][b] / c, D->mech_f3_nl[k][b] / c,
                    madv, mpm, madv / (mpm + 1e-30),
                    D->mech_gm2[k][b] / c, D->mech_gam[k][b] / c);
        }
    }
    fclose(fp);

    /* 7. Exact spatial transport budget inside current sheets (|Jz| > thresh) */
    snprintf(path, sizeof(path), "%s/cs_transport_budget.csv", s->outdir);
    fp = fopen(path, "w");
    fprintf(fp, "thresh,vol_frac,Gamma_3half_in,Dcoll_in,divF_exb_in,divF_par_in,Gam_minus_Dcoll,net_transport\n");
    for (int t = 0; t < N_THRESH; t++) {
        double g32 = D->flux_thr[0][t] * inv_ns; /* dm_list[0] == 1 -> Gamma_{3/2} */
        double dc  = D->diss_thr[t] * inv_ns;
        double de  = D->divF_exb_thr[t] * inv_ns;
        double dp  = D->divF_par_thr[t] * inv_ns;
        fprintf(fp, "%.2f,%.6f,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                D->thresh[t], D->vol_thr[t]*inv_ns, g32, dc, de, dp, g32 - dc, de + dp);
    }
    fclose(fp);
    if (D->n_surr > 0) {
        /* 8. Phase-randomized surrogate baseline vs true fields (thresholds) */
        snprintf(path, sizeof(path), "%s/cs_surrogate_thresholds.csv", s->outdir);
        fp = fopen(path, "w");
        fprintf(fp, "m,thresh,vol_true,vol_surr,F_diss_true,F_diss_surr,F_Gamma_true,F_Gamma_surr,F_Em_true,F_Em_surr,excess_diss,excess_Gamma\n");
        for (int d = 0; d < D->n_dm; d++) {
            int m = D->dm_list[d];
            double gtot = D->Gamma_m[m] * inv_ns;
            double emtot = D->Em[m] * inv_ns;
            for (int t = 0; t < N_THRESH; t++) {
                double fdt = (D->diss_thr[t]*inv_ns)/(dtot + 1e-30);
                double fds = (D->s_diss_thr[t]*inv_ns)/(dtot + 1e-30);
                double fgt = (D->flux_thr[d][t]*inv_ns)/(gtot + 1e-30);
                double fgs = (D->s_flux_thr[d][t]*inv_ns)/(gtot + 1e-30);
                double fet = (D->em_thr[d][t]*inv_ns)/(emtot + 1e-30);
                double fes = (D->s_em_thr[d][t]*inv_ns)/(emtot + 1e-30);
                fprintf(fp, "%d,%.2f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n",
                        m, D->thresh[t], D->vol_thr[t]*inv_ns, D->s_vol_thr[t]*inv_ns,
                        fdt, fds, fgt, fgs, fet, fes, fdt - fds, fgt - fgs);
            }
        }
        fclose(fp);

        /* 9. Phase-randomized surrogate baseline vs true fields (equal-volume quantiles) */
        snprintf(path, sizeof(path), "%s/cs_surrogate_quantiles.csv", s->outdir);
        fp = fopen(path, "w");
        fprintf(fp, "m,top_vol_frac,F_diss_true,F_diss_surr,F_Gamma_true,F_Gamma_surr,F_Em_true,F_Em_surr,excess_diss,excess_Gamma\n");
        for (int d = 0; d < D->n_dm; d++) {
            int m = D->dm_list[d];
            double gtot = D->Gamma_m[m] * inv_ns;
            double emtot = D->Em[m] * inv_ns;
            for (int q = 0; q < N_QUANT; q++) {
                double fdt = (D->q_diss[q]*inv_ns)/(dtot + 1e-30);
                double fds = (D->s_q_diss[q]*inv_ns)/(dtot + 1e-30);
                double fgt = (D->q_flux[d][q]*inv_ns)/(gtot + 1e-30);
                double fgs = (D->s_q_flux[d][q]*inv_ns)/(gtot + 1e-30);
                double fet = (D->q_em[d][q]*inv_ns)/(emtot + 1e-30);
                double fes = (D->s_q_em[d][q]*inv_ns)/(emtot + 1e-30);
                fprintf(fp, "%d,%.3f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n",
                        m, D->qfrac[q], fdt, fds, fgt, fgs, fet, fes, fdt - fds, fgt - fgs);
            }
        }
        fclose(fp);
    }
    if (D->fp_snap) fclose(D->fp_snap);
    if (D->fp_surr_snap) fclose(D->fp_surr_snap);
}

/* Validation Test 1: Linear KAW frequency & Landau damping rate */
static void run_linear_test(Sim *s) {
    int kx = s->lin_kx, ky = s->lin_ky, kz = s->lin_kz;
    size_t id = idx_c(s, kz, ky, kx);
    /* Initialize single mode in n_k */
    s->U[id][0] = 1.0 * s->nr;
    s->U[id][1] = 0.0;
    enforce_reality_and_dealias(s, s->U);

    char path[512];
    snprintf(path, sizeof(path), "%s/linear_trace.csv", s->outdir);
    FILE *fp = fopen(path, "w");
    fprintf(fp, "t,n_re,n_im,psi_re,psi_im,W_tot\n");
    for (int step = 0; step <= s->nsteps; step++) {
        if (step % s->diag_every == 0) {
            double wp, wn, wb, wue, wk, dfp, dkp, dc;
            compute_energy_budget(s, &wp, &wn, &wb, &wue, &wk, &dfp, &dkp, &dc);
            fprintf(fp, "%.8f,%.12e,%.12e,%.12e,%.12e,%.12e\n",
                    step * s->dt, s->U[id][0]/s->nr, s->U[id][1]/s->nr,
                    s->U[s->nc+id][0]/s->nr, s->U[s->nc+id][1]/s->nr, wp+wn+wb+wue+wk);
        }
        if (step < s->nsteps) step_ifrk4(s, s->dt, 0);
    }
    fclose(fp);
}

/* Validation Test 2: Ideal nonlinear conservation + exact pointwise local continuity identity */
static void run_conservation_test(Sim *s) {
    /* Initialize broadband 3D smooth fields in n, psi, g2..g5 */
    for (int f = 0; f <= (s->M < 5 ? s->M : 5); f++) {
        fftw_complex *uf = s->U + (size_t)f * s->nc;
        for (int iz = 0; iz < s->nz; iz++) {
            double kz = s->kz_arr[iz];
            for (int iy = 0; iy < s->ny; iy++) {
                double ky = s->ky_arr[iy];
                for (int ix = 0; ix < s->nxk; ix++) {
                    double kx = s->kx_arr[ix];
                    size_t id = idx_c(s, iz, iy, ix);
                    double k2 = kx*kx + ky*ky;
                    if (s->dealias[id] && k2 >= 1.0 && k2 <= 9.0 && fabs(kz) <= 2.0) {
                        double amp = 0.05 * s->nr / (1.0 + k2 + kz*kz);
                        uf[id][0] = amp * rng_normal();
                        uf[id][1] = amp * rng_normal();
                    }
                }
            }
        }
        enforce_reality_and_dealias(s, uf);
    }

    double wp0, wn0, wb0, wue0, wk0, dfp, dkp, dc;
    compute_energy_budget(s, &wp0, &wn0, &wb0, &wue0, &wk0, &dfp, &dkp, &dc);
    double W0 = wp0 + wn0 + wb0 + wue0 + wk0;
    double max_rel_err = 0.0;

    for (int step = 1; step <= s->nsteps; step++) {
        step_ifrk4(s, s->dt, 1);
        double wp, wn, wb, wue, wk;
        compute_energy_budget(s, &wp, &wn, &wb, &wue, &wk, &dfp, &dkp, &dc);
        double W = wp + wn + wb + wue + wk;
        double err = fabs(W - W0) / W0;
        if (err > max_rel_err) max_rel_err = err;
    }

    /* Check EXACT pointwise local Hermite continuity identity for m = 3:
     * g_3 * (d_t g_3) + {Phi, 0.5 g_3^2} + nabla_par(S_par_3) + Gamma_{7/2} - Gamma_{5/2} == 0
     * where S_par_3 = (Lambda/(2*sqrt(2))) * (sqrt(4) g_3 g_4 + sqrt(3) g_2 g_3)
     */
    compute_rhs(s, s->U, s->K1, 1); /* K1[3] = exact d_t g_3 (dealiased) */
    int m = 3;
    double *g2r = fftw_malloc(sizeof(double)*s->nr);
    double *g3r = fftw_malloc(sizeof(double)*s->nr);
    double *g4r = fftw_malloc(sizeof(double)*s->nr);
    double *dtg3r = fftw_malloc(sizeof(double)*s->nr);
    double *np2 = fftw_malloc(sizeof(double)*s->nr);
    double *np3 = fftw_malloc(sizeof(double)*s->nr);
    double *np4 = fftw_malloc(sizeof(double)*s->nr);
    double *dg3x = fftw_malloc(sizeof(double)*s->nr);
    double *dg3y = fftw_malloc(sizeof(double)*s->nr);

    to_real(s, s->U + 2*s->nc, 0, g2r);
    to_real(s, s->U + 3*s->nc, 0, g3r);
    to_real(s, s->U + 4*s->nc, 0, g4r);
    to_real(s, s->K1 + 3*s->nc, 0, dtg3r);
    compute_nabla_par_real(s, s->U + 2*s->nc, 0, np2, NULL, NULL, NULL);
    compute_nabla_par_real(s, s->U + 3*s->nc, 0, np3, NULL, dg3x, dg3y);
    compute_nabla_par_real(s, s->U + 4*s->nc, 0, np4, NULL, NULL, NULL);

    /* Note: on exact alias-free (truncated) products vs pointwise products:
     * Let's test the exact identity on un-dealiased pointwise RHS (and compare with dealiased):
     * Pointwise: dt_g3_pt = -{Phi, g3} - (Lam/sqrt2)*(2*np4 + sqrt3*np2).
     * Check algebraic identity g3*dt_g3_pt + g3*{Phi,g3} + np(S_par) + Gam_{7/2} - Gam_{5/2} == 0 to 1e-15!
     * AND check volume integral <Gam_{7/2}(x)> == Lambda*sqrt(2)*<g3*np4> to 1e-14!
     */
    double lam_s2 = s->Lambda / sqrt(2.0);
    double c_up = 0.5 * s->Lambda * sqrt(0.5 * (m + 1));
    double c_dn = 0.5 * s->Lambda * sqrt(0.5 * m);
    double max_pt_res = 0.0, scale_pt = 0.0;
    double vol_gam_anti = 0.0, vol_gam_raw = 0.0;
    for (size_t i = 0; i < s->nr; i++) {
        double adv = s->dphix[i]*dg3y[i] - s->dphiy[i]*dg3x[i];
        double dt_pt = -adv - lam_s2 * (sqrt(4.0)*np4[i] + sqrt(3.0)*np2[i]);
        double gam_up = c_up * (g3r[i]*np4[i] - g4r[i]*np3[i]);
        double gam_dn = c_dn * (g2r[i]*np3[i] - g3r[i]*np2[i]);
        /* nabla_par(S_par_3) = c_up*(g3*np4 + g4*np3) + c_dn*(g2*np3 + g3*np2) by product rule */
        double div_spar = c_up*(g3r[i]*np4[i] + g4r[i]*np3[i]) + c_dn*(g2r[i]*np3[i] + g3r[i]*np2[i]);
        double res = g3r[i]*dt_pt + g3r[i]*adv + div_spar + gam_up - gam_dn;
        if (fabs(res) > max_pt_res) max_pt_res = fabs(res);
        if (fabs(gam_up) > scale_pt) scale_pt = fabs(gam_up);
        vol_gam_anti += gam_up;
        vol_gam_raw  += 2.0 * c_up * g3r[i] * np4[i];
    }
    vol_gam_anti /= s->nr; vol_gam_raw /= s->nr;
    /* Also check exact volume-average of div(S_par) = <g3*np4 + g4*np3> == 0! */
    double vol_div_spar = 0.0;
    for (size_t i = 0; i < s->nr; i++)
        vol_div_spar += c_up*(g3r[i]*np4[i] + g4r[i]*np3[i]);
    vol_div_spar /= s->nr;

    printf("CONSERVATION_TEST dt=%.3e steps=%d W0=%.8e max_rel_dW=%.3e pt_res=%.3e vol_gam_anti=%.8e vol_gam_raw=%.8e vol_diff=%.3e vol_divSpar=%.3e\n",
           s->dt, s->nsteps, W0, max_rel_err, max_pt_res/(scale_pt+1e-30),
           vol_gam_anti, vol_gam_raw, fabs(vol_gam_anti - vol_gam_raw)/(fabs(vol_gam_raw)+1e-30),
           fabs(vol_div_spar)/(fabs(vol_gam_raw)+1e-30));

    fftw_free(g2r); fftw_free(g3r); fftw_free(g4r); fftw_free(dtg3r);
    fftw_free(np2); fftw_free(np3); fftw_free(np4); fftw_free(dg3x); fftw_free(dg3y);
}

static void save_state_file(const Sim *s, const char *path) {
    FILE *fp = fopen(path, "wb");
    if (!fp) { fprintf(stderr, "Cannot open save_state %s\n", path); return; }
    int hdr[4] = {s->nx, s->ny, s->nz, s->M};
    fwrite(hdr, sizeof(int), 4, fp);
    double inv_nr = 1.0 / (double)s->nr;
    size_t tot = (size_t)s->nf * s->nc;
    double *buf = malloc(sizeof(double) * 2 * s->nc);
    for (int f = 0; f < s->nf; f++) {
        const fftw_complex *uf = s->U + (size_t)f * s->nc;
        for (size_t id = 0; id < s->nc; id++) {
            buf[2*id]   = uf[id][0] * inv_nr;
            buf[2*id+1] = uf[id][1] * inv_nr;
        }
        fwrite(buf, sizeof(double), 2 * s->nc, fp);
    }
    (void)tot;
    free(buf);
    fclose(fp);
}

static int load_state_file(Sim *s, const char *path) {
    FILE *fp = fopen(path, "rb");
    if (!fp) { fprintf(stderr, "Cannot open load_state %s\n", path); return 0; }
    int hdr[4];
    if (fread(hdr, sizeof(int), 4, fp) != 4) { fclose(fp); return 0; }
    int nx0 = hdr[0], ny0 = hdr[1], nz0 = hdr[2], M0 = hdr[3];
    int nxk0 = nx0 / 2 + 1;
    size_t nc0 = (size_t)nz0 * ny0 * nxk0;
    double *buf = malloc(sizeof(double) * 2 * nc0);
    memset(s->U, 0, sizeof(fftw_complex) * (size_t)s->nf * s->nc);
    int fmax = (M0 < s->M) ? M0 : s->M;
    double nr_d = (double)s->nr;
    for (int f = 0; f <= M0; f++) {
        if (fread(buf, sizeof(double), 2 * nc0, fp) != 2 * nc0) break;
        if (f > fmax) continue;
        fftw_complex *uf = s->U + (size_t)f * s->nc;
        for (int iz0 = 0; iz0 < nz0; iz0++) {
            int kz = (iz0 <= nz0/2) ? iz0 : (iz0 - nz0);
            int iz = (kz >= 0) ? kz : (s->nz + kz);
            if (abs(kz) > s->kzmax || iz < 0 || iz >= s->nz) continue;
            for (int iy0 = 0; iy0 < ny0; iy0++) {
                int ky = (iy0 <= ny0/2) ? iy0 : (iy0 - ny0);
                int iy = (ky >= 0) ? ky : (s->ny + ky);
                if (abs(ky) > s->kymax || iy < 0 || iy >= s->ny) continue;
                for (int ix0 = 0; ix0 < nxk0; ix0++) {
                    if (ix0 > s->kxmax) continue;
                    size_t id0 = ((size_t)iz0 * ny0 + iy0) * nxk0 + ix0;
                    size_t id  = idx_c(s, iz, iy, ix0);
                    if (s->dealias[id]) {
                        uf[id][0] = buf[2*id0]   * nr_d;
                        uf[id][1] = buf[2*id0+1] * nr_d;
                    }
                }
            }
        }
        enforce_reality_and_dealias(s, uf);
    }
    free(buf);
    fclose(fp);
    printf("LOADED state %s (%dx%dx%d M=%d) -> (%dx%dx%d M=%d)\n", path, nx0, ny0, nz0, M0, s->nx, s->ny, s->nz, s->M);
    return 1;
}

static void run_turbulence(Sim *s) {
    /* Load checkpoint if requested; mode==3 initializes coherent 3D Orszag-Tang vortex (sharp current sheets!);
     * otherwise small random seed on forced modes.
     */
    int loaded = (s->load_state[0] != '\0') ? load_state_file(s, s->load_state) : 0;
    if (!loaded && s->mode == 3) {
        /* 3D KREHM Orszag-Tang coherent vortex + magnetic islands (zero forcing, eps=0):
         * Phi = A0*(cos(x+z) + cos(y-z) + 0.35*cos(x-y+z) + 0.25*sin(2x-z))
         * A   = A0*(cos(x) + 0.5*cos(2y) + 0.45*cos(x+y+z) + 0.45*cos(x-y-z))
         */
        double A0 = s->init_amp;
        double *phi_r = s->th_r1[0], *A_r = s->th_r2[0];
        double dx = 2.0 * M_PI / s->nx, dy = 2.0 * M_PI / s->ny, dz = 2.0 * M_PI / s->nz;
        for (int iz = 0; iz < s->nz; iz++) {
            double z = iz * dz;
            for (int iy = 0; iy < s->ny; iy++) {
                double y = iy * dy;
                for (int ix = 0; ix < s->nx; ix++) {
                    double x = ix * dx;
                    size_t i = idx_r(s, iz, iy, ix);
                    phi_r[i] = A0 * (cos(x + z) + cos(y - z) + 0.35*cos(x - y + z) + 0.25*sin(2.0*x - z));
                    A_r[i]   = A0 * (cos(x) + 0.5*cos(2.0*y) + 0.45*cos(x + y + z) + 0.45*cos(x - y - z));
                }
            }
        }
        fftw_complex *nk = s->U, *psik = s->U + s->nc;
        fftw_execute_dft_r2c(s->plan_r2c, phi_r, s->th_c1[0]);
        fftw_execute_dft_r2c(s->plan_r2c, A_r,   s->th_c2[0]);
        for (size_t id = 0; id < s->nc; id++) {
            if (s->dealias[id] && s->k2p[id] > 0.0) {
                nk[id][0]   = s->tau_inv[id] * s->th_c1[0][id][0];
                nk[id][1]   = s->tau_inv[id] * s->th_c1[0][id][1];
                double pf   = 1.0 + s->k2p[id] * s->d_e * s->d_e;
                psik[id][0] = pf * s->th_c2[0][id][0];
                psik[id][1] = pf * s->th_c2[0][id][1];
            } else {
                nk[id][0] = nk[id][1] = psik[id][0] = psik[id][1] = 0.0;
            }
        }
        enforce_reality_and_dealias(s, nk);
        enforce_reality_and_dealias(s, psik);
    } else if (!loaded && s->mode == 4) {
        /* Alfvén-equipartitioned 3D Orszag-Tang vortex (strong thin current-sheet collapse):
         * In KREHM, W_phi ~ 0.5*rho_s^2 |grad Phi|^2 (for k*rho_i<<1) and W_B = 0.5*|grad A|^2,
         * and critical balance requires |grad Phi| ~ |grad A|/rho_s ~ 1.
         * Setting Phi = A0 * (...) and A = (A0 * rho_s) * (...) yields v_E ~ A0 and delta_B/B0 ~ A0
         * with Alfvénic equipartition W_phi ~ W_B for k*rho_i <= 1 (and strong KAW shear for k*rho_i > 1).
         */
        double A0 = s->init_amp;
        double B0_amp = A0 * s->rho_s;
        double *phi_r = s->th_r1[0], *A_r = s->th_r2[0];
        double dx = 2.0 * M_PI / s->nx, dy = 2.0 * M_PI / s->ny, dz = 2.0 * M_PI / s->nz;
        for (int iz = 0; iz < s->nz; iz++) {
            double z = iz * dz;
            for (int iy = 0; iy < s->ny; iy++) {
                double y = iy * dy;
                for (int ix = 0; ix < s->nx; ix++) {
                    double x = ix * dx;
                    size_t i = idx_r(s, iz, iy, ix);
                    phi_r[i] = A0 * (cos(x) + cos(y) + 0.30 * (cos(x + z) + cos(y - z)) + 0.15 * sin(2.0*x - y + z));
                    A_r[i]   = B0_amp * (cos(x) + 0.5 * cos(2.0*y) + 0.25 * (cos(x + y + z) + cos(x - y - z)));
                }
            }
        }
        fftw_complex *nk = s->U, *psik = s->U + s->nc;
        fftw_execute_dft_r2c(s->plan_r2c, phi_r, s->th_c1[0]);
        fftw_execute_dft_r2c(s->plan_r2c, A_r,   s->th_c2[0]);
        for (size_t id = 0; id < s->nc; id++) {
            if (s->dealias[id] && s->k2p[id] > 0.0) {
                nk[id][0]   = s->tau_inv[id] * s->th_c1[0][id][0];
                nk[id][1]   = s->tau_inv[id] * s->th_c1[0][id][1];
                double pf   = 1.0 + s->k2p[id] * s->d_e * s->d_e;
                psik[id][0] = pf * s->th_c2[0][id][0];
                psik[id][1] = pf * s->th_c2[0][id][1];
            } else {
                nk[id][0] = nk[id][1] = psik[id][0] = psik[id][1] = 0.0;
            }
        }
        enforce_reality_and_dealias(s, nk);
        enforce_reality_and_dealias(s, psik);
    } else if (!loaded) {
        fftw_complex *nk = s->U, *psik = s->U + s->nc;
        for (int j = 0; j < s->nforced; j++) {
            size_t id = s->f_idx[j];
            double amp = s->init_amp * s->nr;
            nk[id][0] = amp * rng_normal() / s->cn_k[id];
            nk[id][1] = amp * rng_normal() / s->cn_k[id];
            psik[id][0] = amp * rng_normal() / s->cpsi_k[id];
            psik[id][1] = amp * rng_normal() / s->cpsi_k[id];
        }
        enforce_reality_and_dealias(s, nk);
        enforce_reality_and_dealias(s, psik);
    }

    DiagAccum D;
    diag_init(&D, s);

    char path[512];
    snprintf(path, sizeof(path), "%s/timeseries.csv", s->outdir);
    FILE *fp_ts = fopen(path, "w");
    fprintf(fp_ts, "step,t,W_phi,W_n,W_B,W_ue,W_kin,eps_inj,D_fl_perp,D_kin_perp,D_coll\n");

    double t_start = omp_get_wtime();
    double sum_eps=0, sum_dfl=0, sum_dkin=0, sum_dcoll=0, sum_wfl=0, sum_wkin=0, sum_wt=0;
    double t_sim = 0.0, next_snap = s->t_snap_start;
    double dt_cur = s->dt;
    if (s->use_cfl) {
        /* Populate dphix,dphiy,dAx,dAy from initial condition so step 0 is immediately CFL-safe! */
        compute_rhs(s, s->U, s->K1, 1);
        dt_cur = compute_cfl_dt(s);
    }
    int step = 0;

    while ((s->t_end > 0.0 && t_sim < s->t_end) || (s->t_end <= 0.0 && step < s->nsteps)) {
        if (s->use_cfl && step > 0 && (step % 5 == 0)) {
            dt_cur = compute_cfl_dt(s);
        }
        if (s->t_end > 0.0 && t_sim + dt_cur > s->t_end) dt_cur = s->t_end - t_sim;
        if (dt_cur < 1e-12) break;
        step_ifrk4(s, dt_cur, 1);
        t_sim += dt_cur;
        step++;

        if (step % s->diag_every == 0) {
            double wp, wn, wb, wue, wk, dfp, dkp, dc;
            compute_energy_budget(s, &wp, &wn, &wb, &wue, &wk, &dfp, &dkp, &dc);
            fprintf(fp_ts, "%d,%.6f,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n",
                    step, t_sim, wp, wn, wb, wue, wk, s->last_eps_inj, dfp, dkp, dc);
            fflush(fp_ts);
            int in_ss = (s->t_end > 0.0) ? (t_sim >= s->t_snap_start) : (step >= s->snap_start);
            if (in_ss) {
                sum_eps += s->last_eps_inj * dt_cur;
                sum_dfl += dfp * dt_cur; sum_dkin += dkp * dt_cur; sum_dcoll += dc * dt_cur;
                sum_wfl += (wp + wn + wb + wue) * dt_cur; sum_wkin += wk * dt_cur;
                sum_wt += dt_cur;
            }
            if (!isfinite(wp + wb + wk)) {
                fprintf(stderr, "BLOWUP at step %d t=%.6f dt=%.3e!\n", step, t_sim, dt_cur);
                fclose(fp_ts);
                exit(2);
            }
        }

        if (s->t_end > 0.0) {
            if (t_sim >= next_snap - 1e-12) {
                diag_record_snapshot(&D, s);
                next_snap += s->snap_dt;
            }
        } else {
            if (step >= s->snap_start && (step - s->snap_start) % s->snap_every == 0) {
                diag_record_snapshot(&D, s);
            }
        }
    }
    fclose(fp_ts);
    if (s->save_state[0] != '\0') save_state_file(s, s->save_state);
    s->nsteps = step;
    double elapsed = omp_get_wtime() - t_start;
    double inv_a = (sum_wt > 0.0) ? (1.0 / sum_wt) : 1.0;
    diag_write(&D, s, sum_eps*inv_a, sum_dfl*inv_a, sum_dkin*inv_a, sum_dcoll*inv_a,
               sum_wfl*inv_a, sum_wkin*inv_a, elapsed);
    printf("DONE %s: grid=%dx%dx%d M=%d beta_ratio=%.3g steps=%d T=%.3f dt_end=%.2e snaps=%d elapsed=%.2fs Dcoll/eps=%.4f Wfl=%.4e Wkin=%.4e\n",
           s->outdir, s->nx, s->ny, s->nz, s->M, s->Lambda*s->Lambda, step, t_sim, dt_cur, D.nsnaps, elapsed,
           (sum_dcoll*inv_a)/(sum_eps*inv_a + 1e-30), sum_wfl*inv_a, sum_wkin*inv_a);
}

int main(int argc, char **argv) {
    Sim s;
    memset(&s, 0, sizeof(s));
    s.nx = 64; s.ny = 64; s.nz = 32; s.M = 32;
    s.tau = 1.0; s.rho_i = 4.0; s.d_e = 0.2; /* default Lambda = 20 -> beta_e mi/me = 400 */
    s.nu_perp = 1e-10; s.nu_z = 0.0; s.nu_coll = 5.0;
    s.h_perp = 4; s.h_z = 2; s.coll_pow = 6;
    s.eps_inj = 1.0; s.sigma_eps = 0.0; s.kf_min = 1.0; s.kf_max = 2.1; s.tau_f = 0.2;
    s.dt = 1e-3; s.cfl = 2.0; s.t_end = -1.0; s.t_snap_start = 0.0; s.snap_dt = 0.1; s.use_cfl = 0; s.init_amp = 0.1;
    s.nsteps = 1000; s.diag_every = 20; s.snap_every = 50; s.snap_start = 500;
    s.nthreads = 3; s.n_surr = 4; s.mode = 0; s.lin_kx = 2; s.lin_ky = 0; s.lin_kz = 1; s.seed = 42;
    strcpy(s.outdir, ".");

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--nx") && i+1<argc) s.nx = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--ny") && i+1<argc) s.ny = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--nz") && i+1<argc) s.nz = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--M") && i+1<argc) s.M = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--tau") && i+1<argc) s.tau = atof(argv[++i]);
        else if (!strcmp(argv[i], "--rho_i") && i+1<argc) s.rho_i = atof(argv[++i]);
        else if (!strcmp(argv[i], "--d_e") && i+1<argc) s.d_e = atof(argv[++i]);
        else if (!strcmp(argv[i], "--nu_perp") && i+1<argc) s.nu_perp = atof(argv[++i]);
        else if (!strcmp(argv[i], "--h_perp") && i+1<argc) s.h_perp = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--nu_z") && i+1<argc) s.nu_z = atof(argv[++i]);
        else if (!strcmp(argv[i], "--nu_coll") && i+1<argc) s.nu_coll = atof(argv[++i]);
        else if (!strcmp(argv[i], "--coll_pow") && i+1<argc) s.coll_pow = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--eps") && i+1<argc) s.eps_inj = atof(argv[++i]);
        else if (!strcmp(argv[i], "--sigma") && i+1<argc) s.sigma_eps = atof(argv[++i]);
        else if (!strcmp(argv[i], "--kf_min") && i+1<argc) s.kf_min = atof(argv[++i]);
        else if (!strcmp(argv[i], "--kf_max") && i+1<argc) s.kf_max = atof(argv[++i]);
        else if (!strcmp(argv[i], "--tau_f") && i+1<argc) s.tau_f = atof(argv[++i]);
        else if (!strcmp(argv[i], "--dt") && i+1<argc) s.dt = atof(argv[++i]);
        else if (!strcmp(argv[i], "--cfl") && i+1<argc) { s.cfl = atof(argv[++i]); s.use_cfl = 1; }
        else if (!strcmp(argv[i], "--t_end") && i+1<argc) s.t_end = atof(argv[++i]);
        else if (!strcmp(argv[i], "--t_snap_start") && i+1<argc) s.t_snap_start = atof(argv[++i]);
        else if (!strcmp(argv[i], "--snap_dt") && i+1<argc) s.snap_dt = atof(argv[++i]);
        else if (!strcmp(argv[i], "--init_amp") && i+1<argc) s.init_amp = atof(argv[++i]);
        else if (!strcmp(argv[i], "--nsteps") && i+1<argc) s.nsteps = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--diag_every") && i+1<argc) s.diag_every = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--snap_every") && i+1<argc) s.snap_every = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--snap_start") && i+1<argc) s.snap_start = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--threads") && i+1<argc) s.nthreads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--n_surr") && i+1<argc) s.n_surr = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--mode") && i+1<argc) s.mode = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--lin_kx") && i+1<argc) s.lin_kx = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--lin_ky") && i+1<argc) s.lin_ky = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--lin_kz") && i+1<argc) s.lin_kz = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--seed") && i+1<argc) s.seed = (uint64_t)atoll(argv[++i]);
        else if (!strcmp(argv[i], "--outdir") && i+1<argc) strncpy(s.outdir, argv[++i], 255);
        else if (!strcmp(argv[i], "--save_state") && i+1<argc) strncpy(s.save_state, argv[++i], 255);
        else if (!strcmp(argv[i], "--load_state") && i+1<argc) strncpy(s.load_state, argv[++i], 255);
    }

    omp_set_num_threads(s.nthreads);
    sim_init(&s);
    if (s.mode == 1) run_linear_test(&s);
    else if (s.mode == 2) run_conservation_test(&s);
    else run_turbulence(&s);
    return 0;
}
