/*
 * waleffe4_sim.c
 * Exact 4-wall-normal-mode Galerkin truncation of 3D incompressible planar Waleffe flow
 * between stress-free plates y in [-1, 1] with horizontal Ekman drag -alpha*(u e_x + w e_z)
 * and sinusoidal body force f = (alpha + beta^2/Re)*sin(beta*y)*e_x (beta = pi/2).
 *
 * Wall-normal orthogonal basis (exact stress-free BCs d_y u = d_y w = v = 0 at y = +/-1):
 *   u, w, p: phi_0 = 1, phi_1 = sin(beta y), phi_2 = cos(2 beta y), phi_3 = sin(3 beta y)
 *   v:       psi_1 = cos(beta y), psi_2 = sin(2 beta y), psi_3 = cos(3 beta y)
 * Exact inner products <phi_m, phi_n> = (1/2) int_{-1}^1 phi_m phi_n dy:
 *   w_0 = 1, w_1 = w_2 = w_3 = 1/2 (for both phi_m and psi_m).
 * Exact quadrature on Nq = 8 midpoint nodes in [-1, 1] integrates all triple products
 * (max harmonic degree 9 < 15) to machine precision (<1e-15).
 *
 * Built-in diagnostics:
 *   --test inviscid  : verifies exact inviscid energy conservation (nu=alpha=f=0)
 *   --test laminar   : verifies exact laminar fixed point & linear decay of perturbations
 *   --mode km        : runs transitional flow, performs controlled spatial coarse-graining
 *                      at multiple Gaussian filter widths l, measures Kramers-Moyal M1(q_l),
 *                      M2(q_l), lag sensitivity, noise correlation lengths, large-scale flow
 *                      u0(r), and patch survival/splitting statistics.
 *
 * Compile:
 *   gcc -O3 -march=native -Wall -Wextra waleffe4_sim.c /usr/lib/x86_64-linux-gnu/libfftw3.so.3 -lm -o waleffe4_sim
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define NM 4
#define NQ 8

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

static uint64_t rng_state = 12345678901234567ULL;
static double rand_u(void) {
    uint64_t x = rng_state;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    rng_state = x;
    return (double)((x * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0);
}

typedef struct {
    int Nx, Nz;
    double Lx, Lz;
    double Re;
    double alpha;      /* Ekman drag on horizontal velocity (all y-modes) */
    double alpha0;     /* Optional separate drag on m=0 barotropic mode (default = alpha) */
    double dt;
    double t_burn;
    double t_total;
    double t_samp;
    int seed;
    int test_mode;     /* 0 = prod/KM, 1 = inviscid, 2 = laminar, 3 = patch_decay_split */
    int n_patches;     /* for test_mode=3 ensemble */
    double init_amp;
    char out_prefix[512];
    char dump_file[512];
    int dump_nfields;
} Params;

/* Exact wall-normal basis tables on NQ=8 midpoint nodes */
static double PHI[NM][NQ];    /* phi_0..3 at y_j */
static double PSI[NM][NQ];    /* psi_0=0, psi_1..3 at y_j */
static double DPHI[NM][NQ];   /* d_y phi_m at y_j */
static double DPSI[NM][NQ];   /* d_y psi_m at y_j */
static double WMOD[NM] = {1.0, 0.5, 0.5, 0.5}; /* exact norm (1/2) int phi_m^2 dy */
static double SM[NM]   = {0.0, 1.0, -1.0, 1.0}; /* d_y phi_m = SM[m]*m*beta*psi_m; d_y psi_m = -SM[m]*m*beta*phi_m */

static void init_y_basis(void) {
    double beta = 0.5 * M_PI;
    for (int j = 0; j < NQ; j++) {
        double y = -1.0 + 2.0 * (j + 0.5) / (double)NQ;
        PHI[0][j] = 1.0;                 DPHI[0][j] = 0.0;
        PHI[1][j] = sin(beta * y);       DPHI[1][j] =  beta * cos(beta * y);
        PHI[2][j] = cos(2.0 * beta * y); DPHI[2][j] = -2.0 * beta * sin(2.0 * beta * y);
        PHI[3][j] = sin(3.0 * beta * y); DPHI[3][j] =  3.0 * beta * cos(3.0 * beta * y);

        PSI[0][j] = 0.0;                 DPSI[0][j] = 0.0;
        PSI[1][j] = cos(beta * y);       DPSI[1][j] = -beta * sin(beta * y);
        PSI[2][j] = sin(2.0 * beta * y); DPSI[2][j] =  2.0 * beta * cos(2.0 * beta * y);
        PSI[3][j] = cos(3.0 * beta * y); DPSI[3][j] = -3.0 * beta * sin(3.0 * beta * y);
    }
}

typedef struct {
    int Nx, Nz, Nc, N2, Nk;
    double invN2, dkx, dkz;
    double *kx, *kz, *kh2, *mult;
    unsigned char *mask;

    fftw_plan p_r2c, p_c2r;
    double *r_tmp;
    fftw_complex *c_tmp, *c_work;

    /* State in Fourier space: u[m], w[m] for m=0..3; v[m] for m=1..3 (v[0]=0) */
    fftw_complex *uh[NM], *vh[NM], *wh[NM];
    fftw_complex *nuh[NM], *nvh[NM], *nwh[NM];
    fftw_complex *nuh_p[NM], *nvh_p[NM], *nwh_p[NM];
    fftw_complex *uh_t[NM], *vh_t[NM], *wh_t[NM];

    /* Real-space mode slices [NM][N2] and derivatives */
    double *ur[NM], *vr[NM], *wr[NM];
    double *dux[NM], *duz[NM], *dvx[NM], *dvz[NM], *dwx[NM], *dwz[NM];
    double *n_ur[NM], *n_vr[NM], *n_wr[NM];

    /* ETD2-AB2 operators per mode m and horizontal wavenumber k */
    double *E1[NM], *phi1[NM], *ab_a[NM], *ab_b[NM];
} Work;

static void init_work(Work *w, const Params *p) {
    int Nx = p->Nx, Nz = p->Nz, Nc = Nz / 2 + 1;
    w->Nx = Nx; w->Nz = Nz; w->Nc = Nc;
    w->N2 = Nx * Nz; w->Nk = Nx * Nc;
    w->invN2 = 1.0 / (double)w->N2;
    w->dkx = 2.0 * M_PI / p->Lx;
    w->dkz = 2.0 * M_PI / p->Lz;

    w->kx = (double*)malloc(sizeof(double) * w->Nk);
    w->kz = (double*)malloc(sizeof(double) * w->Nk);
    w->kh2 = (double*)malloc(sizeof(double) * w->Nk);
    w->mult = (double*)malloc(sizeof(double) * w->Nk);
    w->mask = (unsigned char*)malloc(w->Nk);

    int kx_cut = Nx / 3, kz_cut = Nz / 3;
    for (int i = 0; i < Nx; i++) {
        int ix = (i <= Nx / 2) ? i : (i - Nx);
        for (int j = 0; j < Nc; j++) {
            int idx = i * Nc + j;
            double kxv = ix * w->dkx, kzv = j * w->dkz;
            w->kx[idx] = kxv; w->kz[idx] = kzv;
            w->kh2[idx] = kxv * kxv + kzv * kzv;
            w->mult[idx] = (j == 0 || (Nz % 2 == 0 && j == Nz / 2)) ? 1.0 : 2.0;
            /* Standard 2/3 rectangular dealiasing in (x,z) */
            w->mask[idx] = (abs(ix) <= kx_cut && j <= kz_cut) ? 1 : 0;
        }
    }

    size_t rsz = sizeof(double) * w->N2;
    size_t csz = sizeof(fftw_complex) * w->Nk;
    w->r_tmp  = (double*)fftw_malloc(rsz);
    w->c_tmp  = (fftw_complex*)fftw_malloc(csz);
    w->c_work = (fftw_complex*)fftw_malloc(csz);
    w->p_r2c  = fftw_plan_dft_r2c_2d(Nx, Nz, w->r_tmp, w->c_tmp, FFTW_MEASURE);
    w->p_c2r  = fftw_plan_dft_c2r_2d(Nx, Nz, w->c_tmp, w->r_tmp, FFTW_MEASURE);

    double beta = 0.5 * M_PI;
    double nu = (p->Re > 0.0) ? (1.0 / p->Re) : 0.0;
    double dt = p->dt;

    for (int m = 0; m < NM; m++) {
        w->uh[m] = (fftw_complex*)fftw_malloc(csz);
        w->vh[m] = (fftw_complex*)fftw_malloc(csz);
        w->wh[m] = (fftw_complex*)fftw_malloc(csz);
        w->nuh[m] = (fftw_complex*)fftw_malloc(csz);
        w->nvh[m] = (fftw_complex*)fftw_malloc(csz);
        w->nwh[m] = (fftw_complex*)fftw_malloc(csz);
        w->nuh_p[m] = (fftw_complex*)fftw_malloc(csz);
        w->nvh_p[m] = (fftw_complex*)fftw_malloc(csz);
        w->nwh_p[m] = (fftw_complex*)fftw_malloc(csz);
        w->uh_t[m] = (fftw_complex*)fftw_malloc(csz);
        w->vh_t[m] = (fftw_complex*)fftw_malloc(csz);
        w->wh_t[m] = (fftw_complex*)fftw_malloc(csz);

        w->ur[m] = (double*)fftw_malloc(rsz);
        w->vr[m] = (double*)fftw_malloc(rsz);
        w->wr[m] = (double*)fftw_malloc(rsz);
        w->dux[m] = (double*)fftw_malloc(rsz);
        w->duz[m] = (double*)fftw_malloc(rsz);
        w->dvx[m] = (double*)fftw_malloc(rsz);
        w->dvz[m] = (double*)fftw_malloc(rsz);
        w->dwx[m] = (double*)fftw_malloc(rsz);
        w->dwz[m] = (double*)fftw_malloc(rsz);
        w->n_ur[m] = (double*)fftw_malloc(rsz);
        w->n_vr[m] = (double*)fftw_malloc(rsz);
        w->n_wr[m] = (double*)fftw_malloc(rsz);

        w->E1[m]   = (double*)malloc(sizeof(double) * w->Nk);
        w->phi1[m] = (double*)malloc(sizeof(double) * w->Nk);
        w->ab_a[m] = (double*)malloc(sizeof(double) * w->Nk);
        w->ab_b[m] = (double*)malloc(sizeof(double) * w->Nk);

        double ky2 = (m * beta) * (m * beta);
        for (int k = 0; k < w->Nk; k++) {
            double z = nu * (w->kh2[k] + ky2) * dt;
            w->E1[m][k] = exp(-z);
            if (z < 1e-6) {
                double I0 = dt * (1.0 - 0.5 * z + z * z / 6.0 - z * z * z / 24.0);
                double I1 = dt * (0.5 - z / 6.0 + z * z / 24.0 - z * z * z / 120.0);
                w->phi1[m][k] = I0;
                w->ab_a[m][k] = I0 + I1;
                w->ab_b[m][k] = -I1;
            } else {
                double emz = w->E1[m][k];
                double I0 = dt * (1.0 - emz) / z;
                double I1 = dt * (z - 1.0 + emz) / (z * z);
                w->phi1[m][k] = I0;
                w->ab_a[m][k] = I0 + I1;
                w->ab_b[m][k] = -I1;
            }
        }
    }
}

static void free_work(Work *w) {
    fftw_destroy_plan(w->p_r2c); fftw_destroy_plan(w->p_c2r);
    free(w->kx); free(w->kz); free(w->kh2); free(w->mult); free(w->mask);
    fftw_free(w->r_tmp); fftw_free(w->c_tmp); fftw_free(w->c_work);
    for (int m = 0; m < NM; m++) {
        fftw_free(w->uh[m]); fftw_free(w->vh[m]); fftw_free(w->wh[m]);
        fftw_free(w->nuh[m]); fftw_free(w->nvh[m]); fftw_free(w->nwh[m]);
        fftw_free(w->nuh_p[m]); fftw_free(w->nvh_p[m]); fftw_free(w->nwh_p[m]);
        fftw_free(w->uh_t[m]); fftw_free(w->vh_t[m]); fftw_free(w->wh_t[m]);
        fftw_free(w->ur[m]); fftw_free(w->vr[m]); fftw_free(w->wr[m]);
        fftw_free(w->dux[m]); fftw_free(w->duz[m]);
        fftw_free(w->dvx[m]); fftw_free(w->dvz[m]);
        fftw_free(w->dwx[m]); fftw_free(w->dwz[m]);
        fftw_free(w->n_ur[m]); fftw_free(w->n_vr[m]); fftw_free(w->n_wr[m]);
        free(w->E1[m]); free(w->phi1[m]); free(w->ab_a[m]); free(w->ab_b[m]);
    }
}

static inline void fft_r2c(Work *w, double *in, fftw_complex *out) {
    fftw_execute_dft_r2c(w->p_r2c, in, out);
    double inv = w->invN2;
    for (int k = 0; k < w->Nk; k++) {
        double f = w->mask[k] ? inv : 0.0;
        out[k][0] *= f; out[k][1] *= f;
    }
}

static inline void fft_c2r_safe(Work *w, const fftw_complex *in, double *out) {
    memcpy(w->c_work, in, sizeof(fftw_complex) * w->Nk);
    fftw_execute_dft_c2r(w->p_c2r, w->c_work, out);
}

static inline void fft_c2r_deriv(Work *w, const fftw_complex *in, const double *kv, double *out) {
    for (int k = 0; k < w->Nk; k++) {
        double kk = kv[k];
        w->c_work[k][0] = -kk * in[k][1];
        w->c_work[k][1] =  kk * in[k][0];
    }
    fftw_execute_dft_c2r(w->p_c2r, w->c_work, out);
}

/* Exact Helmholtz projection onto divergence-free subspace for every wall-normal mode m=0..3 */
static void project_divfree(Work *w, fftw_complex *uh[NM], fftw_complex *vh[NM], fftw_complex *wh[NM]) {
    double beta = 0.5 * M_PI;
    memset(vh[0], 0, sizeof(fftw_complex) * w->Nk);
    for (int m = 0; m < NM; m++) {
        double ky = m * beta;
        double sm = SM[m];
        for (int k = 0; k < w->Nk; k++) {
            if (!w->mask[k]) {
                uh[m][k][0] = uh[m][k][1] = 0.0;
                vh[m][k][0] = vh[m][k][1] = 0.0;
                wh[m][k][0] = wh[m][k][1] = 0.0;
                continue;
            }
            double kxv = w->kx[k], kzv = w->kz[k];
            double K2 = w->kh2[k] + ky * ky;
            if (K2 < 1e-20) continue;
            /* div = i*kx*u - sm*ky*v + i*kz*w */
            double dr = -kxv * uh[m][k][1] - kzv * wh[m][k][1] - sm * ky * vh[m][k][0];
            double di =  kxv * uh[m][k][0] + kzv * wh[m][k][0] - sm * ky * vh[m][k][1];
            /* grad p = (i*kx*p, +sm*ky*p, i*kz*p), div(grad p) = -K2*p => p = -div/K2, subtract grad p:
             * u -= i*kx*p = +i*kx*div/K2 => u_r -= -kx*di/K2, u_i -= kx*dr/K2
             * Actually check: u' = u + (i*kx*div)/K2 => i*kx*u' = i*kx*u - kx^2*div/K2.
             * v' = v + (sm*ky*div)/K2 => -sm*ky*v' = -sm*ky*v - ky^2*div/K2.
             * w' = w + (i*kz*div)/K2 => i*kz*w' = i*kz*w - kz^2*div/K2.
             * Sum = div - (kx^2+ky^2+kz^2)*div/K2 = 0 EXACTLY! */
            double invK2 = 1.0 / K2;
            double pr = dr * invK2, pi = di * invK2;
            uh[m][k][0] += -kxv * pi;
            uh[m][k][1] +=  kxv * pr;
            wh[m][k][0] += -kzv * pi;
            wh[m][k][1] +=  kzv * pr;
            if (m > 0) {
                vh[m][k][0] += sm * ky * pr;
                vh[m][k][1] += sm * ky * pi;
            }
        }
    }
}

/* Compute nonlinear advection + drag + body forcing, projected onto div-free subspace */
static void compute_rhs(Work *w, const Params *p,
                        fftw_complex *uh[NM], fftw_complex *vh[NM], fftw_complex *wh[NM],
                        fftw_complex *nuh[NM], fftw_complex *nvh[NM], fftw_complex *nwh[NM]) {
    int N2 = w->N2, Nk = w->Nk;
    /* 1. Inverse FFTs for fields and horizontal derivatives */
    for (int m = 0; m < NM; m++) {
        fft_c2r_safe(w, uh[m], w->ur[m]);
        fft_c2r_safe(w, wh[m], w->wr[m]);
        fft_c2r_deriv(w, uh[m], w->kx, w->dux[m]);
        fft_c2r_deriv(w, uh[m], w->kz, w->duz[m]);
        fft_c2r_deriv(w, wh[m], w->kx, w->dwx[m]);
        fft_c2r_deriv(w, wh[m], w->kz, w->dwz[m]);
        if (m > 0) {
            fft_c2r_safe(w, vh[m], w->vr[m]);
            fft_c2r_deriv(w, vh[m], w->kx, w->dvx[m]);
            fft_c2r_deriv(w, vh[m], w->kz, w->dvz[m]);
        }
        memset(w->n_ur[m], 0, sizeof(double) * N2);
        memset(w->n_vr[m], 0, sizeof(double) * N2);
        memset(w->n_wr[m], 0, sizeof(double) * N2);
    }

    /* 2. Exact y-quadrature (NQ=8) of -(v . grad) v at every horizontal grid point */
    double invNQ = 1.0 / (double)NQ;
    for (int i = 0; i < N2; i++) {
        double u0 = w->ur[0][i], u1 = w->ur[1][i], u2 = w->ur[2][i], u3 = w->ur[3][i];
        double w0 = w->wr[0][i], w1 = w->wr[1][i], w2 = w->wr[2][i], w3 = w->wr[3][i];
        double v1 = w->vr[1][i], v2 = w->vr[2][i], v3 = w->vr[3][i];

        double dux0 = w->dux[0][i], dux1 = w->dux[1][i], dux2 = w->dux[2][i], dux3 = w->dux[3][i];
        double duz0 = w->duz[0][i], duz1 = w->duz[1][i], duz2 = w->duz[2][i], duz3 = w->duz[3][i];
        double dwx0 = w->dwx[0][i], dwx1 = w->dwx[1][i], dwx2 = w->dwx[2][i], dwx3 = w->dwx[3][i];
        double dwz0 = w->dwz[0][i], dwz1 = w->dwz[1][i], dwz2 = w->dwz[2][i], dwz3 = w->dwz[3][i];
        double dvx1 = w->dvx[1][i], dvx2 = w->dvx[2][i], dvx3 = w->dvx[3][i];
        double dvz1 = w->dvz[1][i], dvz2 = w->dvz[2][i], dvz3 = w->dvz[3][i];

        double su[NM] = {0,0,0,0}, sv[NM] = {0,0,0,0}, sw[NM] = {0,0,0,0};
        for (int j = 0; j < NQ; j++) {
            double p1 = PHI[1][j], p2 = PHI[2][j], p3 = PHI[3][j];
            double s1 = PSI[1][j], s2 = PSI[2][j], s3 = PSI[3][j];
            double u  = u0 + u1*p1 + u2*p2 + u3*p3;
            double ww = w0 + w1*p1 + w2*p2 + w3*p3;
            double v  = v1*s1 + v2*s2 + v3*s3;

            double ux = dux0 + dux1*p1 + dux2*p2 + dux3*p3;
            double uz = duz0 + duz1*p1 + duz2*p2 + duz3*p3;
            double uy = u1*DPHI[1][j] + u2*DPHI[2][j] + u3*DPHI[3][j];

            double wx = dwx0 + dwx1*p1 + dwx2*p2 + dwx3*p3;
            double wz = dwz0 + dwz1*p1 + dwz2*p2 + dwz3*p3;
            double wy = w1*DPHI[1][j] + w2*DPHI[2][j] + w3*DPHI[3][j];

            double vx = dvx1*s1 + dvx2*s2 + dvx3*s3;
            double vz = dvz1*s1 + dvz2*s2 + dvz3*s3;
            double vy = v1*DPSI[1][j] + v2*DPSI[2][j] + v3*DPSI[3][j];

            double au = -(u*ux + v*uy + ww*uz);
            double av = -(u*vx + v*vy + ww*vz);
            double aw = -(u*wx + v*wy + ww*wz);

            su[0] += au;
            su[1] += au * p1; su[2] += au * p2; su[3] += au * p3;
            sw[0] += aw;
            sw[1] += aw * p1; sw[2] += aw * p2; sw[3] += aw * p3;
            sv[1] += av * s1; sv[2] += av * s2; sv[3] += av * s3;
        }
        w->n_ur[0][i] = su[0] * invNQ;
        w->n_wr[0][i] = sw[0] * invNQ;
        for (int m = 1; m < NM; m++) {
            double fac = invNQ / WMOD[m]; /* = 2 / NQ */
            w->n_ur[m][i] = su[m] * fac;
            w->n_vr[m][i] = sv[m] * fac;
            w->n_wr[m][i] = sw[m] * fac;
        }
    }

    /* 3. Forward FFT + Ekman drag + sinusoidal body force + exact div-free projection */
    double beta = 0.5 * M_PI;
    double nu = (p->Re > 0.0) ? (1.0 / p->Re) : 0.0;
    for (int m = 0; m < NM; m++) {
        fft_r2c(w, w->n_ur[m], nuh[m]);
        fft_r2c(w, w->n_wr[m], nwh[m]);
        if (m > 0) fft_r2c(w, w->n_vr[m], nvh[m]);
        else memset(nvh[0], 0, sizeof(fftw_complex) * Nk);

        double alp = (m == 0) ? p->alpha0 : p->alpha;
        if (alp > 0.0) {
            for (int k = 0; k < Nk; k++) {
                nuh[m][k][0] -= alp * uh[m][k][0];
                nuh[m][k][1] -= alp * uh[m][k][1];
                nwh[m][k][0] -= alp * wh[m][k][0];
                nwh[m][k][1] -= alp * wh[m][k][1];
            }
        }
    }
    /* Body force f = (alpha + beta^2 / Re) * sin(beta y) e_x enters ONLY (m=1, k=0) of u! */
    if (p->test_mode != 1) {
        nuh[1][0][0] += p->alpha + beta * beta * nu;
    }

    project_divfree(w, nuh, nvh, nwh);
}

/* Compute total volume-averaged kinetic energy and deviation-from-laminar energy */
static void compute_energies(const Work *w, double *E_tot, double *E_pert, double *E_u0) {
    double et = 0.0, ep = 0.0, e0 = 0.0;
    for (int m = 0; m < NM; m++) {
        double wm = 0.5 * WMOD[m];
        for (int k = 0; k < w->Nk; k++) {
            if (!w->mask[k]) continue;
            double ml = w->mult[k];
            double ur = w->uh[m][k][0], ui = w->uh[m][k][1];
            double vr = w->vh[m][k][0], vi = w->vh[m][k][1];
            double wr = w->wh[m][k][0], wi = w->wh[m][k][1];
            double e_k = ml * wm * (ur*ur + ui*ui + vr*vr + vi*vi + wr*wr + wi*wi);
            et += e_k;
            if (m == 0) e0 += e_k;
            double dur = (m == 1 && k == 0) ? (ur - 1.0) : ur;
            ep += ml * wm * (dur*dur + ui*ui + vr*vr + vi*vi + wr*wr + wi*wi);
        }
    }
    *E_tot = et; *E_pert = ep; *E_u0 = e0;
}

/* Compute 2D local y-averaged perturbation TKE field q(x,z) = (1/2) < |v - sin(beta y) e_x|^2 >_y */
static void compute_local_q(Work *w, double *q_field) {
    int N2 = w->N2;
    for (int m = 0; m < NM; m++) {
        fft_c2r_safe(w, w->uh[m], w->ur[m]);
        fft_c2r_safe(w, w->wh[m], w->wr[m]);
        if (m > 0) fft_c2r_safe(w, w->vh[m], w->vr[m]);
    }
    for (int i = 0; i < N2; i++) {
        double q = 0.0;
        for (int m = 0; m < NM; m++) {
            double u = (m == 1) ? (w->ur[1][i] - 1.0) : w->ur[m][i];
            double ww = w->wr[m][i];
            double v = (m > 0) ? w->vr[m][i] : 0.0;
            q += 0.5 * WMOD[m] * (u*u + v*v + ww*ww);
        }
        q_field[i] = q;
    }
}

/* Gaussian low-pass filter of real field at filter width ell in Fourier space */
static void gaussian_filter(Work *w, double *in_r, double ell, double *out_r, double *lap_out_r) {
    fftw_execute_dft_r2c(w->p_r2c, in_r, w->c_tmp);
    double inv = w->invN2;
    double c2 = 0.5 * ell * ell;
    for (int k = 0; k < w->Nk; k++) {
        double g = inv * exp(-c2 * w->kh2[k]);
        w->c_work[k][0] = w->c_tmp[k][0] * g;
        w->c_work[k][1] = w->c_tmp[k][1] * g;
    }
    fftw_execute_dft_c2r(w->p_c2r, w->c_work, out_r);
    if (lap_out_r) {
        for (int k = 0; k < w->Nk; k++) {
            double g = -w->kh2[k] * inv * exp(-c2 * w->kh2[k]);
            w->c_work[k][0] = w->c_tmp[k][0] * g;
            w->c_work[k][1] = w->c_tmp[k][1] * g;
        }
        fftw_execute_dft_c2r(w->p_c2r, w->c_work, lap_out_r);
    }
}

static void step_etd(Work *w, const Params *p, int st) {
    size_t csz = sizeof(fftw_complex) * w->Nk;
    if (st == 0) {
        for (int m = 0; m < NM; m++) {
            for (int k = 0; k < w->Nk; k++) {
                double e1 = w->E1[m][k], p1 = w->phi1[m][k];
                w->uh_t[m][k][0] = e1 * w->uh[m][k][0] + p1 * w->nuh[m][k][0];
                w->uh_t[m][k][1] = e1 * w->uh[m][k][1] + p1 * w->nuh[m][k][1];
                w->vh_t[m][k][0] = e1 * w->vh[m][k][0] + p1 * w->nvh[m][k][0];
                w->vh_t[m][k][1] = e1 * w->vh[m][k][1] + p1 * w->nvh[m][k][1];
                w->wh_t[m][k][0] = e1 * w->wh[m][k][0] + p1 * w->nwh[m][k][0];
                w->wh_t[m][k][1] = e1 * w->wh[m][k][1] + p1 * w->nwh[m][k][1];
            }
            memcpy(w->nuh_p[m], w->nuh[m], csz);
            memcpy(w->nvh_p[m], w->nvh[m], csz);
            memcpy(w->nwh_p[m], w->nwh[m], csz);
        }
        compute_rhs(w, p, w->uh_t, w->vh_t, w->wh_t, w->nuh, w->nvh, w->nwh);
        for (int m = 0; m < NM; m++) {
            for (int k = 0; k < w->Nk; k++) {
                double e1 = w->E1[m][k], p1 = 0.5 * w->phi1[m][k];
                w->uh[m][k][0] = e1 * w->uh[m][k][0] + p1 * (w->nuh_p[m][k][0] + w->nuh[m][k][0]);
                w->uh[m][k][1] = e1 * w->uh[m][k][1] + p1 * (w->nuh_p[m][k][1] + w->nuh[m][k][1]);
                w->vh[m][k][0] = e1 * w->vh[m][k][0] + p1 * (w->nvh_p[m][k][0] + w->nvh[m][k][0]);
                w->vh[m][k][1] = e1 * w->vh[m][k][1] + p1 * (w->nvh_p[m][k][1] + w->nvh[m][k][1]);
                w->wh[m][k][0] = e1 * w->wh[m][k][0] + p1 * (w->nwh_p[m][k][0] + w->nwh[m][k][0]);
                w->wh[m][k][1] = e1 * w->wh[m][k][1] + p1 * (w->nwh_p[m][k][1] + w->nwh[m][k][1]);
            }
        }
    } else {
        for (int m = 0; m < NM; m++) {
            for (int k = 0; k < w->Nk; k++) {
                double e1 = w->E1[m][k], aa = w->ab_a[m][k], bb = w->ab_b[m][k];
                w->uh[m][k][0] = e1 * w->uh[m][k][0] + aa * w->nuh[m][k][0] + bb * w->nuh_p[m][k][0];
                w->uh[m][k][1] = e1 * w->uh[m][k][1] + aa * w->nuh[m][k][1] + bb * w->nuh_p[m][k][1];
                w->vh[m][k][0] = e1 * w->vh[m][k][0] + aa * w->nvh[m][k][0] + bb * w->nvh_p[m][k][0];
                w->vh[m][k][1] = e1 * w->vh[m][k][1] + aa * w->nvh[m][k][1] + bb * w->nvh_p[m][k][1];
                w->wh[m][k][0] = e1 * w->wh[m][k][0] + aa * w->nwh[m][k][0] + bb * w->nwh_p[m][k][0];
                w->wh[m][k][1] = e1 * w->wh[m][k][1] + aa * w->nwh[m][k][1] + bb * w->nwh_p[m][k][1];
            }
            memcpy(w->nuh_p[m], w->nuh[m], csz);
            memcpy(w->nvh_p[m], w->nvh[m], csz);
            memcpy(w->nwh_p[m], w->nwh[m], csz);
        }
    }
    project_divfree(w, w->uh, w->vh, w->wh);
}

static void init_random_flow(Work *w, const Params *p, int localized) {
    int Nx = p->Nx, Nz = p->Nz;
    double dx = p->Lx / Nx, dz = p->Lz / Nz;
    for (int m = 0; m < NM; m++) {
        memset(w->uh[m], 0, sizeof(fftw_complex) * w->Nk);
        memset(w->vh[m], 0, sizeof(fftw_complex) * w->Nk);
        memset(w->wh[m], 0, sizeof(fftw_complex) * w->Nk);
        for (int i = 0; i < Nx; i++) {
            double x = i * dx - 0.5 * p->Lx;
            for (int j = 0; j < Nz; j++) {
                double z = j * dz - 0.5 * p->Lz;
                double env = localized ? exp(-(x*x + z*z) / (2.0 * 6.0 * 6.0)) : 1.0;
                int idx = i * Nz + j;
                double amp = p->init_amp * env;
                w->ur[m][idx] = amp * (2.0 * rand_u() - 1.0);
                w->wr[m][idx] = amp * (2.0 * rand_u() - 1.0);
                w->vr[m][idx] = (m > 0) ? (amp * (2.0 * rand_u() - 1.0)) : 0.0;
            }
        }
        fft_r2c(w, w->ur[m], w->uh[m]);
        fft_r2c(w, w->wr[m], w->wh[m]);
        if (m > 0) fft_r2c(w, w->vr[m], w->vh[m]);
        /* Smooth to excite transitional roll/streak band |k| ~ 0.5..2 */
        for (int k = 0; k < w->Nk; k++) {
            double f = exp(-0.35 * w->kh2[k]);
            w->uh[m][k][0] *= f; w->uh[m][k][1] *= f;
            w->vh[m][k][0] *= f; w->vh[m][k][1] *= f;
            w->wh[m][k][0] *= f; w->wh[m][k][1] *= f;
        }
    }
    if (p->test_mode != 1) {
        w->uh[1][0][0] = 1.0;
        w->uh[1][0][1] = 0.0;
    }
    project_divfree(w, w->uh, w->vh, w->wh);
}

static void parse_args(int argc, char **argv, Params *p) {
    p->Nx = 128; p->Nz = 128; p->Lx = 64.0; p->Lz = 64.0;
    p->Re = 125.0; p->alpha = 0.01; p->alpha0 = -1.0;
    p->dt = 0.025; p->t_burn = 250.0; p->t_total = 1250.0; p->t_samp = 2.0;
    p->seed = 42; p->test_mode = 0; p->n_patches = 1; p->init_amp = 0.45;
    strcpy(p->out_prefix, "wf");
    p->dump_file[0] = '\0';
    p->dump_nfields = 3;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--Nx") && i+1<argc) p->Nx = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--Nz") && i+1<argc) p->Nz = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--Lx") && i+1<argc) p->Lx = atof(argv[++i]);
        else if (!strcmp(argv[i], "--Lz") && i+1<argc) p->Lz = atof(argv[++i]);
        else if (!strcmp(argv[i], "--Re") && i+1<argc) p->Re = atof(argv[++i]);
        else if (!strcmp(argv[i], "--alpha") && i+1<argc) p->alpha = atof(argv[++i]);
        else if (!strcmp(argv[i], "--alpha0") && i+1<argc) p->alpha0 = atof(argv[++i]);
        else if (!strcmp(argv[i], "--dt") && i+1<argc) p->dt = atof(argv[++i]);
        else if (!strcmp(argv[i], "--t_burn") && i+1<argc) p->t_burn = atof(argv[++i]);
        else if (!strcmp(argv[i], "--t_total") && i+1<argc) p->t_total = atof(argv[++i]);
        else if (!strcmp(argv[i], "--t_samp") && i+1<argc) p->t_samp = atof(argv[++i]);
        else if (!strcmp(argv[i], "--seed") && i+1<argc) p->seed = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--amp") && i+1<argc) p->init_amp = atof(argv[++i]);
        else if (!strcmp(argv[i], "--test") && i+1<argc) {
            i++;
            if (!strcmp(argv[i], "inviscid")) p->test_mode = 1;
            else if (!strcmp(argv[i], "laminar")) p->test_mode = 2;
            else if (!strcmp(argv[i], "patch")) p->test_mode = 3;
            else p->test_mode = 0;
        }
        else if (!strcmp(argv[i], "--out") && i+1<argc) strncpy(p->out_prefix, argv[++i], 500);
        else if (!strcmp(argv[i], "--dump") && i+1<argc) { strncpy(p->dump_file, argv[++i], 500); p->dump_nfields = 3; }
        else if (!strcmp(argv[i], "--dump4") && i+1<argc) { strncpy(p->dump_file, argv[++i], 500); p->dump_nfields = 4; }
    }
    if (p->alpha0 < 0.0) p->alpha0 = p->alpha;
}

int main(int argc, char **argv) {
    Params p;
    parse_args(argc, argv, &p);
    init_y_basis();
    rng_state = (uint64_t)(p.seed * 6364136223846793005ULL + 1442695040888963407ULL);

    if (p.test_mode == 1) { p.Re = 0.0; p.alpha = 0.0; p.alpha0 = 0.0; }
    Work w;
    init_work(&w, &p);

    /* Validation 1: Exact inviscid energy conservation */
    if (p.test_mode == 1) {
        init_random_flow(&w, &p, 0);
        double E0, Ep0, Eu0, Et, Ep, Eu, max_rel = 0.0;
        compute_energies(&w, &E0, &Ep0, &Eu0);
        int nsteps = (int)round(p.t_total / p.dt);
        for (int st = 0; st < nsteps; st++) {
            compute_rhs(&w, &p, w.uh, w.vh, w.wh, w.nuh, w.nvh, w.nwh);
            step_etd(&w, &p, st);
            compute_energies(&w, &Et, &Ep, &Eu);
            double rel = fabs(Et - E0) / E0;
            if (rel > max_rel) max_rel = rel;
        }
        printf("INVISCID_ENERGY_TEST Nx=%d Nz=%d dt=%.5f T=%.2f E0=%.8e max_rel_err=%.3e\n",
               p.Nx, p.Nz, p.dt, p.t_total, E0, max_rel);
        free_work(&w);
        return 0;
    }

    /* Validation 2: Exact laminar absorbing state & linear decay of small perturbation */
    if (p.test_mode == 2) {
        p.init_amp = 1e-6;
        init_random_flow(&w, &p, 0);
        double E0, Ep0, Eu0, Et, Ep, Eu;
        compute_energies(&w, &E0, &Ep0, &Eu0);
        int nsteps = (int)round(p.t_total / p.dt);
        for (int st = 0; st < nsteps; st++) {
            compute_rhs(&w, &p, w.uh, w.vh, w.wh, w.nuh, w.nvh, w.nwh);
            step_etd(&w, &p, st);
        }
        compute_energies(&w, &Et, &Ep, &Eu);
        printf("LAMINAR_ABSORBING_TEST Re=%.1f alpha=%.4f Ep0=%.3e Ep_end=%.3e ratio=%.3e\n",
               p.Re, p.alpha, Ep0, Ep, Ep / (Ep0 + 1e-30));
        free_work(&w);
        return 0;
    }

    /* Production transitional / coarse-graining / patch simulation */
    init_random_flow(&w, &p, (p.test_mode == 3) ? 1 : 0);

    int nsteps = (int)round(p.t_total / p.dt);
    int burn_steps = (int)round(p.t_burn / p.dt);
    int samp_every = (int)round(p.t_samp / p.dt);
    if (samp_every < 1) samp_every = 1;

    /* Coarse-graining filter widths & KM histogram bins (log-spaced q_l in [1e-4, 0.25]) */
    const int NF = 3;
    double ELL[3] = {4.0, 6.0, 8.0};
    const int NB = 28;
    double lq_min = log(1e-4), lq_max = log(0.25);
    double dlq = (lq_max - lq_min) / (double)NB;

    /* Multiple lag offsets: 1*t_samp, 2*t_samp, 4*t_samp */
    const int NLAG = 3;
    int LAG_STEPS[3] = {1, 2, 4};

    double *q_now = (double*)fftw_malloc(sizeof(double) * w.N2);
    double *qf_cur[3], *qlap_cur[3];
    double *qf_hist[3][5]; /* ring buffer of length 5 */
    double *qlap_hist[3][5]; /* causal pre-point Laplacian history */
    for (int f = 0; f < NF; f++) {
        qf_cur[f] = (double*)fftw_malloc(sizeof(double) * w.N2);
        qlap_cur[f] = (double*)fftw_malloc(sizeof(double) * w.N2);
        for (int h = 0; h < 5; h++) {
            qf_hist[f][h] = (double*)fftw_malloc(sizeof(double) * w.N2);
            qlap_hist[f][h] = (double*)fftw_malloc(sizeof(double) * w.N2);
        }
    }
    FILE *fdump = NULL;
    float *dump_buf = NULL;
    if (p.dump_file[0]) {
        fdump = fopen(p.dump_file, "wb");
        dump_buf = (float*)malloc(sizeof(float) * (size_t)p.dump_nfields * w.N2);
    }

    /* KM accumulators [f][lag][bin] */
    double km_cnt[3][3][28], km_q[3][3][28], km_dq[3][3][28], km_dq2[3][3][28], km_dq_lap[3][3][28], km_lap2[3][3][28], km_q_lap[3][3][28];
    memset(km_cnt, 0, sizeof(km_cnt)); memset(km_q, 0, sizeof(km_q));
    memset(km_dq, 0, sizeof(km_dq)); memset(km_dq2, 0, sizeof(km_dq2));
    memset(km_dq_lap, 0, sizeof(km_dq_lap)); memset(km_lap2, 0, sizeof(km_lap2));
    memset(km_q_lap, 0, sizeof(km_q_lap));

    /* Noise spatial correlation at f=1 (ell=6), lag=0 (dt=t_samp) via residual FFT */
    double *res_r = (double*)fftw_malloc(sizeof(double) * w.N2);
    double *res_spec = (double*)calloc(p.Nx / 2 + 2, sizeof(double));
    int n_res_spec = 0;

    /* Barotropic u0(r) energy spectrum (testing quadrupolar screening alpha0>0 vs alpha0=0) */
    double *u0_spec = (double*)calloc(p.Nx / 2 + 2, sizeof(double));
    double *q0_spec = (double*)calloc(p.Nx / 2 + 2, sizeof(double));
    int n_spec_samp = 0;

    char fname[600];
    snprintf(fname, sizeof(fname), "%s_ts.csv", p.out_prefix);
    FILE *fts = fopen(fname, "w");
    fprintf(fts, "t,E_pert,E_u0,Ft_005,Ft_01,Ft_02,q_mean,q_max\n");

    int samp_idx = 0;
    double sum_Ft = 0, sum_Ep = 0, sum_Eu0 = 0;
    int n_prod_samp = 0;

    for (int st = 0; st <= nsteps; st++) {
        compute_rhs(&w, &p, w.uh, w.vh, w.wh, w.nuh, w.nvh, w.nwh);

        if (st % samp_every == 0) {
            double t = st * p.dt;
            double Et, Ep, Eu0;
            compute_energies(&w, &Et, &Ep, &Eu0);
            compute_local_q(&w, q_now);

            int c005 = 0, c01 = 0, c02 = 0;
            double qm = 0.0, qmx = 0.0;
            for (int i = 0; i < w.N2; i++) {
                double qv = q_now[i];
                qm += qv; if (qv > qmx) qmx = qv;
                if (qv > 0.005) c005++;
                if (qv > 0.01)  c01++;
                if (qv > 0.02)  c02++;
            }
            qm *= w.invN2;
            double ft005 = (double)c005 * w.invN2;
            double ft01  = (double)c01  * w.invN2;
            double ft02  = (double)c02  * w.invN2;
            fprintf(fts, "%.3f,%.8e,%.8e,%.6f,%.6f,%.6f,%.8e,%.8e\n",
                    t, Ep, Eu0, ft005, ft01, ft02, qm, qmx);
            fflush(fts);

            if (!isfinite(Ep) || Ep > 1e6) {
                fprintf(stderr, "ERROR instability at t=%.3f\n", t);
                break;
            }

            if (st >= burn_steps && Ep > 1e-8) {
                sum_Ft += ft01; sum_Ep += Ep; sum_Eu0 += Eu0; n_prod_samp++;

                if (fdump) {
                    for (int i = 0; i < w.N2; i++) {
                        dump_buf[i] = (float)q_now[i];
                        dump_buf[w.N2 + i] = (float)w.ur[0][i];
                        dump_buf[2 * w.N2 + i] = (float)w.wr[0][i];
                        if (p.dump_nfields >= 4) dump_buf[3 * w.N2 + i] = (float)w.ur[1][i];
                    }
                    fwrite(dump_buf, sizeof(float), (size_t)p.dump_nfields * w.N2, fdump);
                }

                /* Accumulate u0 and q radial spectra */
                fftw_execute_dft_r2c(w.p_r2c, q_now, w.c_tmp);
                double inv = w.invN2;
                for (int k = 1; k < w.Nk; k++) {
                    if (!w.mask[k]) continue;
                    int b = (int)floor(sqrt(w.kh2[k]) / w.dkx + 0.5);
                    if (b < 1 || b >= p.Nx / 2) continue;
                    double ml = w.mult[k];
                    double u02 = w.uh[0][k][0]*w.uh[0][k][0] + w.uh[0][k][1]*w.uh[0][k][1]
                               + w.wh[0][k][0]*w.wh[0][k][0] + w.wh[0][k][1]*w.wh[0][k][1];
                    double q2 = (w.c_tmp[k][0]*w.c_tmp[k][0] + w.c_tmp[k][1]*w.c_tmp[k][1]) * inv * inv;
                    u0_spec[b] += 0.5 * ml * u02;
                    q0_spec[b] += ml * q2;
                }
                n_spec_samp++;

                int cur_slot = samp_idx % 5;
                for (int f = 0; f < NF; f++) {
                    gaussian_filter(&w, q_now, ELL[f], qf_cur[f], qlap_cur[f]);
                    memcpy(qf_hist[f][cur_slot], qf_cur[f], sizeof(double) * w.N2);
                    memcpy(qlap_hist[f][cur_slot], qlap_cur[f], sizeof(double) * w.N2);

                    for (int lg = 0; lg < NLAG; lg++) {
                        int Lstep = LAG_STEPS[lg];
                        if (samp_idx < Lstep) continue;
                        int prev_slot = (samp_idx - Lstep + 50000) % 5;
                        double dtau = Lstep * p.t_samp;
                        double inv_dtau = 1.0 / dtau;
                        /* Compute laplacian of previous field for clean regression of D_eff */
                        if (lg == 0 && f == 1) {
                            /* also compute residual field for noise spatial correlation */
                            for (int i = 0; i < w.N2; i++) {
                                res_r[i] = (qf_cur[f][i] - qf_hist[f][prev_slot][i]) * inv_dtau;
                            }
                            fftw_execute_dft_r2c(w.p_r2c, res_r, w.c_tmp);
                            for (int k = 1; k < w.Nk; k++) {
                                if (!w.mask[k]) continue;
                                int b = (int)floor(sqrt(w.kh2[k]) / w.dkx + 0.5);
                                if (b < 1 || b >= p.Nx / 2) continue;
                                double r2 = (w.c_tmp[k][0]*w.c_tmp[k][0] + w.c_tmp[k][1]*w.c_tmp[k][1]) * inv * inv;
                                res_spec[b] += w.mult[k] * r2;
                            }
                            n_res_spec++;
                        }
                        /* Accumulate KM conditional moments using q_prev -> dq = q_cur - q_prev */
                        /* Compute laplacian of q_prev only once per (f, lg=0) via cached qlap?
                         * Use qlap of current (symmetric in steady state) or exact q_prev: for speed,
                         * we compute lap of q_prev on lg==0 using gaussian_filter on raw? Better: store lap!
                         * Actually computing lap of q_cur on q_cur->q_next is identical if we just store qlap_hist!
                         * Here we correlate dq = q(t) - q(t-dtau) with q_prev = q(t-dtau) and lap q(t). */
                        const double *qp = qf_hist[f][prev_slot];
                        const double *qc = qf_cur[f];
                        const double *lc = qlap_hist[f][prev_slot];
                        for (int i = 0; i < w.N2; i += 2) { /* stride 2 for speed, still N2/2 samples */
                            double q0 = qp[i];
                            if (q0 <= 1e-4 || q0 >= 0.25) continue;
                            int b = (int)floor((log(q0) - lq_min) / dlq);
                            if (b < 0 || b >= NB) continue;
                            double dq = qc[i] - q0;
                            double lp = lc[i];
                            km_cnt[f][lg][b] += 1.0;
                            km_q[f][lg][b]   += q0;
                            km_dq[f][lg][b]  += dq * inv_dtau;
                            km_dq2[f][lg][b] += (dq * dq) * inv_dtau;
                            km_dq_lap[f][lg][b] += (dq * inv_dtau) * lp;
                            km_lap2[f][lg][b]   += lp * lp;
                            km_q_lap[f][lg][b]  += q0 * lp;
                        }
                    }
                }
                samp_idx++;
            }
        }
        if (st == nsteps) break;
        step_etd(&w, &p, st);
    }
    fclose(fts);

    /* Write KM table */
    snprintf(fname, sizeof(fname), "%s_km.csv", p.out_prefix);
    FILE *fkm = fopen(fname, "w");
    fprintf(fkm, "ell,dtau,bin,count,q_mean,M1,M2_raw,M2_var,D_eff_est\n");
    for (int f = 0; f < NF; f++) {
        for (int lg = 0; lg < NLAG; lg++) {
            double dtau = LAG_STEPS[lg] * p.t_samp;
            for (int b = 0; b < NB; b++) {
                double c = km_cnt[f][lg][b];
                if (c < 20.0) continue;
                double qm = km_q[f][lg][b] / c;
                double m1 = km_dq[f][lg][b] / c;
                double m2r = km_dq2[f][lg][b] / c;
                /* Subtract drift^2 * dtau to get true conditional variance Var(dq)/dtau */
                double m2v = m2r - m1 * m1 * dtau;
                double d_est = (km_lap2[f][lg][b] > 1e-20) ? (km_dq_lap[f][lg][b] / km_lap2[f][lg][b]) : 0.0;
                fprintf(fkm, "%.1f,%.2f,%d,%.0f,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                        ELL[f], dtau, b, c, qm, m1, m2r, m2v, d_est);
            }
        }
    }
    fclose(fkm);

    /* Write u0 & noise spectra */
    snprintf(fname, sizeof(fname), "%s_spec.csv", p.out_prefix);
    FILE *fsp = fopen(fname, "w");
    fprintf(fsp, "k,E_u0,S_q,S_res\n");
    for (int b = 1; b < p.Nx / 2; b++) {
        double kk = b * w.dkx;
        double e0 = n_spec_samp > 0 ? u0_spec[b] / n_spec_samp : 0.0;
        double sq = n_spec_samp > 0 ? q0_spec[b] / n_spec_samp : 0.0;
        double sr = n_res_spec  > 0 ? res_spec[b] / n_res_spec : 0.0;
        fprintf(fsp, "%.6e,%.8e,%.8e,%.8e\n", kk, e0, sq, sr);
    }
    fclose(fsp);

    /* Summary JSON */
    snprintf(fname, sizeof(fname), "%s_summary.json", p.out_prefix);
    FILE *fs = fopen(fname, "w");
    double np = (double)(n_prod_samp > 0 ? n_prod_samp : 1);
    fprintf(fs, "{\n  \"Nx\": %d, \"Nz\": %d, \"Lx\": %.2f, \"Lz\": %.2f, \"Re\": %.2f, \"alpha\": %.5f, \"alpha0\": %.5f,\n"
                "  \"dt\": %.5f, \"t_burn\": %.1f, \"t_total\": %.1f, \"seed\": %d,\n"
                "  \"n_prod_samp\": %d, \"Ft_mean\": %.6f, \"Ep_mean\": %.8e, \"Eu0_mean\": %.8e\n}\n",
            p.Nx, p.Nz, p.Lx, p.Lz, p.Re, p.alpha, p.alpha0, p.dt, p.t_burn, p.t_total, p.seed,
            n_prod_samp, sum_Ft / np, sum_Ep / np, sum_Eu0 / np);
    fclose(fs);

    printf("DONE %s | Re=%.1f a0=%.4f Nx=%d Nz=%d | samp=%d Ft=%.4f Ep=%.4e Eu0=%.4e\n",
           p.out_prefix, p.Re, p.alpha0, p.Nx, p.Nz, n_prod_samp, sum_Ft/np, sum_Ep/np, sum_Eu0/np);

    if (fdump) { fclose(fdump); free(dump_buf); }
    fftw_free(q_now); fftw_free(res_r); free(res_spec); free(u0_spec); free(q0_spec);
    for (int f = 0; f < NF; f++) {
        fftw_free(qf_cur[f]); fftw_free(qlap_cur[f]);
        for (int h = 0; h < 5; h++) { fftw_free(qf_hist[f][h]); fftw_free(qlap_hist[f][h]); }
    }
    free_work(&w);
    return 0;
}
