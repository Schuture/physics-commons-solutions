/*
 * Direct 3D DNS verification of FLL22 Eq. (real) (linearized droplet-flow velocity-gradient
 * correlation C_drop(r_perp, z; ell_g)), particle-flow gradient non-Gaussianity (Eq. fsa),
 * and nonlinear Riccati sling/caustic blowup rate along settling-droplet trajectories.
 *
 * Uses the exact same forced 3D pseudo-spectral HIT solver and Fourier-prefiltered periodic
 * cubic B-spline interpolation as hit_dns.c / settling_rdf.c, with analytical B-spline
 * spatial derivatives for fluid velocity gradients s_ij = du_i/dx_j along each trajectory.
 *
 * Compile:
 *   gcc -O3 -Wall -Wextra -fopenmp -march=native drop_grad_dns.c -l:libfftw3_omp.so.3 -l:libfftw3.so.3 -lm -o drop_grad_dns
 * Unit test:
 *   ./drop_grad_dns --test
 * Run:
 *   ./drop_grad_dns <out_prefix> <N> <nu> <eps_inj> <dt> <T_spin> <T_pwarm> <T_prod> <sample_every> <Np> <St> <Fr> <slant:0|1> <seed>
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>

typedef double fftw_complex[2];
typedef void *fftw_plan;
#define FFTW_MEASURE 0
#define FFTW_ESTIMATE 64

extern int fftw_init_threads(void);
extern void fftw_plan_with_nthreads(int nthreads);
extern void *fftw_malloc(size_t n);
extern void fftw_free(void *p);
extern fftw_plan fftw_plan_dft_r2c_3d(int n0, int n1, int n2, double *in, fftw_complex *out, unsigned flags);
extern fftw_plan fftw_plan_dft_c2r_3d(int n0, int n1, int n2, fftw_complex *in, double *out, unsigned flags);
extern void fftw_execute_dft_c2r(const fftw_plan p, fftw_complex *in, double *out);
extern void fftw_execute_dft_r2c(const fftw_plan p, double *in, fftw_complex *out);
extern void fftw_destroy_plan(fftw_plan p);
extern void fftw_cleanup_threads(void);

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static uint64_t rng_next(uint64_t *s) {
    uint64_t x = *s;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    *s = x;
    return x * 2685821657736338717ULL;
}
static double rng_unif(uint64_t *s) {
    return (double)(rng_next(s) >> 11) * (1.0 / 9007199254740992.0);
}
static double rng_gauss(uint64_t *s) {
    double u1 = rng_unif(s); if (u1 < 1e-15) u1 = 1e-15;
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * rng_unif(s));
}
static inline int kidx(int i, int N) { return (i <= N/2) ? i : i - N; }

typedef struct {
    int N, Nz2, kmax;
    double L, h, nu, eps_inj, kf_max, inv_nr;
    size_t nr, nc;
    fftw_complex *uhat[3], *u0[3], *k0[3], *k1[3], *work_c[3];
    double *u_phys[3], *w_phys[3];
    double *bs1;
    fftw_plan p_r2c, p_c2r;
} Solver;

static Solver *solver_create(int N, double nu, double eps_inj, double kf_max, int nt) {
    Solver *s = calloc(1, sizeof(Solver));
    s->N = N; s->Nz2 = N/2 + 1; s->kmax = N/3;
    s->L = 2.0 * M_PI; s->h = s->L / N;
    s->nu = nu; s->eps_inj = eps_inj; s->kf_max = kf_max;
    s->nr = (size_t)N * N * N;
    s->nc = (size_t)N * N * s->Nz2;
    s->inv_nr = 1.0 / (double)s->nr;
    fftw_plan_with_nthreads(nt);
    for (int d = 0; d < 3; d++) {
        s->uhat[d] = fftw_malloc(s->nc * sizeof(fftw_complex));
        s->u0[d] = fftw_malloc(s->nc * sizeof(fftw_complex));
        s->k0[d] = fftw_malloc(s->nc * sizeof(fftw_complex));
        s->k1[d] = fftw_malloc(s->nc * sizeof(fftw_complex));
        s->work_c[d] = fftw_malloc(s->nc * sizeof(fftw_complex));
        s->u_phys[d] = fftw_malloc(s->nr * sizeof(double));
        s->w_phys[d] = fftw_malloc(s->nr * sizeof(double));
        memset(s->uhat[d], 0, s->nc * sizeof(fftw_complex));
    }
    s->p_r2c = fftw_plan_dft_r2c_3d(N, N, N, s->u_phys[0], s->work_c[0], FFTW_MEASURE);
    s->p_c2r = fftw_plan_dft_c2r_3d(N, N, N, s->work_c[0], s->u_phys[0], FFTW_MEASURE);
    s->bs1 = malloc((size_t)N * sizeof(double));
    for (int i = 0; i < N; i++) {
        double k = kidx(i, N);
        double sym = (2.0 + cos(k * s->h)) / 3.0;
        s->bs1[i] = (fabs(k) <= s->kmax && sym > 1e-6) ? 1.0 / sym : 0.0;
    }
    return s;
}

static void solver_free(Solver *s) {
    for (int d = 0; d < 3; d++) {
        fftw_free(s->uhat[d]); fftw_free(s->u0[d]); fftw_free(s->k0[d]);
        fftw_free(s->k1[d]); fftw_free(s->work_c[d]);
        fftw_free(s->u_phys[d]); fftw_free(s->w_phys[d]);
    }
    free(s->bs1);
    fftw_destroy_plan(s->p_r2c); fftw_destroy_plan(s->p_c2r);
    free(s);
}

static void solver_project(Solver *s, fftw_complex *v[3]) {
    int N = s->N, Nz2 = s->Nz2, km2 = s->kmax * s->kmax;
    #pragma omp parallel for collapse(2)
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
        int kx = kidx(i, N), ky = kidx(j, N);
        size_t row = ((size_t)i * N + j) * Nz2;
        for (int k = 0; k < Nz2; k++) {
            int k2 = kx*kx + ky*ky + k*k;
            size_t id = row + k;
            if (k2 == 0 || k2 > km2) {
                for (int d = 0; d < 3; d++) v[d][id][0] = v[d][id][1] = 0.0;
            } else {
                double ik2 = 1.0 / (double)k2;
                double dr = kx*v[0][id][0] + ky*v[1][id][0] + k*v[2][id][0];
                double di = kx*v[0][id][1] + ky*v[1][id][1] + k*v[2][id][1];
                v[0][id][0] -= kx*dr*ik2; v[0][id][1] -= kx*di*ik2;
                v[1][id][0] -= ky*dr*ik2; v[1][id][1] -= ky*di*ik2;
                v[2][id][0] -= k *dr*ik2; v[2][id][1] -= k *di*ik2;
            }
        }
    }
}

static void solver_stats_and_spec(Solver *s, double *E_out, double *eps_out, double *Ek_acc) {
    int N = s->N, Nz2 = s->Nz2, km2 = s->kmax * s->kmax;
    double E = 0.0, ens = 0.0;
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
        int kx = kidx(i, N), ky = kidx(j, N);
        size_t row = ((size_t)i * N + j) * Nz2;
        for (int k = 0; k < Nz2; k++) {
            int k2 = kx*kx + ky*ky + k*k;
            if (k2 == 0 || k2 > km2) continue;
            double wt = (k == 0 || (N % 2 == 0 && k == N/2)) ? 1.0 : 2.0;
            size_t id = row + k;
            double u2 = 0.0;
            for (int d = 0; d < 3; d++) u2 += s->uhat[d][id][0]*s->uhat[d][id][0] + s->uhat[d][id][1]*s->uhat[d][id][1];
            double e_mode = 0.5 * wt * u2;
            E += e_mode;
            ens += (double)k2 * e_mode;
            if (Ek_acc) {
                int sh = (int)llround(sqrt((double)k2));
                if (sh >= 1 && sh <= s->kmax) Ek_acc[sh] += e_mode;
            }
        }
    }
    *E_out = E; *eps_out = 2.0 * s->nu * ens;
}

static void solver_init_hit(Solver *s, uint64_t seed, double E0) {
    int N = s->N, Nz2 = s->Nz2;
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
        int kx = kidx(i, N), ky = kidx(j, N);
        size_t row = ((size_t)i * N + j) * Nz2;
        for (int k = 0; k < Nz2; k++) {
            double km = sqrt((double)(kx*kx + ky*ky + k*k));
            size_t id = row + k;
            if (km >= 0.9 && km <= 6.5) {
                double amp = km * exp(-0.5 * (km / 2.5) * (km / 2.5));
                for (int d = 0; d < 3; d++) {
                    s->uhat[d][id][0] = amp * rng_gauss(&seed);
                    s->uhat[d][id][1] = (k == 0) ? 0.0 : amp * rng_gauss(&seed);
                }
            } else {
                for (int d = 0; d < 3; d++) s->uhat[d][id][0] = s->uhat[d][id][1] = 0.0;
            }
        }
    }
    solver_project(s, s->uhat);
    for (int i = 0; i < N; i++) {
        int ic = (N - i) % N;
        for (int j = 0; j < N; j++) {
            int jc = (N - j) % N;
            size_t id1 = ((size_t)i * N + j) * Nz2, id2 = ((size_t)ic * N + jc) * Nz2;
            if (id1 < id2) for (int d = 0; d < 3; d++) { s->uhat[d][id2][0] = s->uhat[d][id1][0]; s->uhat[d][id2][1] = -s->uhat[d][id1][1]; }
            else if (id1 == id2) for (int d = 0; d < 3; d++) s->uhat[d][id1][1] = 0.0;
        }
    }
    double E, ep; solver_stats_and_spec(s, &E, &ep, NULL);
    double sc = sqrt(E0 / (E > 1e-30 ? E : 1.0));
    for (size_t id = 0; id < s->nc; id++) for (int d = 0; d < 3; d++) { s->uhat[d][id][0] *= sc; s->uhat[d][id][1] *= sc; }
}

static void solver_rhs(Solver *s, fftw_complex *uhat[3], fftw_complex *rhs[3], double *umax_out) {
    int N = s->N, Nz2 = s->Nz2, km2 = s->kmax * s->kmax;
    double kf2 = s->kf_max * s->kf_max;
    for (int d = 0; d < 3; d++) {
        memcpy(s->work_c[0], uhat[d], s->nc * sizeof(fftw_complex));
        fftw_execute_dft_c2r(s->p_c2r, s->work_c[0], s->u_phys[d]);
    }
    for (int c = 0; c < 3; c++) {
        #pragma omp parallel for collapse(2)
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
            int kx = kidx(i, N), ky = kidx(j, N);
            size_t row = ((size_t)i * N + j) * Nz2;
            for (int k = 0; k < Nz2; k++) {
                size_t id = row + k;
                int k2 = kx*kx + ky*ky + k*k;
                if (k2 == 0 || k2 > km2) { s->work_c[0][id][0] = s->work_c[0][id][1] = 0.0; continue; }
                double re = 0.0, im = 0.0;
                if (c == 0) { re = -(ky*uhat[2][id][1] - k*uhat[1][id][1]); im = (ky*uhat[2][id][0] - k*uhat[1][id][0]); }
                else if (c == 1) { re = -(k*uhat[0][id][1] - kx*uhat[2][id][1]); im = (k*uhat[0][id][0] - kx*uhat[2][id][0]); }
                else { re = -(kx*uhat[1][id][1] - ky*uhat[0][id][1]); im = (kx*uhat[1][id][0] - ky*uhat[0][id][0]); }
                s->work_c[0][id][0] = re; s->work_c[0][id][1] = im;
            }
        }
        fftw_execute_dft_c2r(s->p_c2r, s->work_c[0], s->w_phys[c]);
    }
    double umax = 0.0;
    #pragma omp parallel for reduction(max:umax)
    for (size_t id = 0; id < s->nr; id++) {
        double ux = s->u_phys[0][id], uy = s->u_phys[1][id], uz = s->u_phys[2][id];
        double wx = s->w_phys[0][id], wy = s->w_phys[1][id], wz = s->w_phys[2][id];
        double um = fabs(ux) + fabs(uy) + fabs(uz);
        if (um > umax) umax = um;
        s->u_phys[0][id] = (uy*wz - uz*wy) * s->inv_nr;
        s->u_phys[1][id] = (uz*wx - ux*wz) * s->inv_nr;
        s->u_phys[2][id] = (ux*wy - uy*wx) * s->inv_nr;
    }
    if (umax_out) *umax_out = umax;
    for (int d = 0; d < 3; d++) fftw_execute_dft_r2c(s->p_r2c, s->u_phys[d], rhs[d]);
    solver_project(s, rhs);
    if (s->eps_inj > 0.0) {
        double Ef = 0.0;
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
            int kx = kidx(i, N), ky = kidx(j, N);
            size_t row = ((size_t)i * N + j) * Nz2;
            for (int k = 0; k < Nz2; k++) {
                double k2 = (double)(kx*kx + ky*ky + k*k);
                if (k2 < 0.5 || k2 > kf2) continue;
                double wt = (k == 0 || (N % 2 == 0 && k == N/2)) ? 1.0 : 2.0;
                size_t id = row + k;
                double u2 = 0.0;
                for (int d = 0; d < 3; d++) u2 += uhat[d][id][0]*uhat[d][id][0] + uhat[d][id][1]*uhat[d][id][1];
                Ef += 0.5 * wt * u2;
            }
        }
        if (Ef > 1e-30) {
            double cf = s->eps_inj / (2.0 * Ef);
            for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
                int kx = kidx(i, N), ky = kidx(j, N);
                size_t row = ((size_t)i * N + j) * Nz2;
                for (int k = 0; k < Nz2; k++) {
                    double k2 = (double)(kx*kx + ky*ky + k*k);
                    if (k2 < 0.5 || k2 > kf2) continue;
                    size_t id = row + k;
                    for (int d = 0; d < 3; d++) { rhs[d][id][0] += cf * uhat[d][id][0]; rhs[d][id][1] += cf * uhat[d][id][1]; }
                }
            }
        }
    }
}

static void solver_step(Solver *s, double dt, double *umax_out) {
    int N = s->N, Nz2 = s->Nz2;
    double nu = s->nu;
    for (int d = 0; d < 3; d++) memcpy(s->u0[d], s->uhat[d], s->nc * sizeof(fftw_complex));
    solver_rhs(s, s->u0, s->k0, umax_out);
    #pragma omp parallel for collapse(2)
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
        int kx = kidx(i, N), ky = kidx(j, N);
        size_t row = ((size_t)i * N + j) * Nz2;
        for (int k = 0; k < Nz2; k++) {
            double E = exp(-0.5 * nu * (double)(kx*kx + ky*ky + k*k) * dt);
            size_t id = row + k;
            for (int d = 0; d < 3; d++) {
                s->uhat[d][id][0] = E * (s->u0[d][id][0] + 0.5 * dt * s->k0[d][id][0]);
                s->uhat[d][id][1] = E * (s->u0[d][id][1] + 0.5 * dt * s->k0[d][id][1]);
            }
        }
    }
    solver_rhs(s, s->uhat, s->k1, NULL);
    #pragma omp parallel for collapse(2)
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
        int kx = kidx(i, N), ky = kidx(j, N);
        size_t row = ((size_t)i * N + j) * Nz2;
        for (int k = 0; k < Nz2; k++) {
            double E = exp(-0.5 * nu * (double)(kx*kx + ky*ky + k*k) * dt), E2 = E * E;
            size_t id = row + k;
            for (int d = 0; d < 3; d++) for (int c = 0; c < 2; c++) {
                double a0 = E2 * s->u0[d][id][c], g0 = E2 * s->k0[d][id][c], g1 = E * s->k1[d][id][c];
                s->uhat[d][id][c] = a0 + dt * (-g0 + 2.0 * g1);
                s->u0[d][id][c] = a0 + (dt / 6.0) * (g0 + 4.0 * g1);
            }
        }
    }
    solver_rhs(s, s->uhat, s->k0, NULL);
    #pragma omp parallel for
    for (size_t id = 0; id < s->nc; id++) for (int d = 0; d < 3; d++) {
        s->uhat[d][id][0] = s->u0[d][id][0] + (dt / 6.0) * s->k0[d][id][0];
        s->uhat[d][id][1] = s->u0[d][id][1] + (dt / 6.0) * s->k0[d][id][1];
    }
    solver_project(s, s->uhat);
}

static void solver_prefilter_u(Solver *s) {
    int N = s->N, Nz2 = s->Nz2;
    for (int d = 0; d < 3; d++) {
        #pragma omp parallel for collapse(2)
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
            double bxy = s->bs1[i] * s->bs1[j];
            size_t row = ((size_t)i * N + j) * Nz2;
            for (int k = 0; k < Nz2; k++) {
                double bf = bxy * s->bs1[k];
                size_t id = row + k;
                s->work_c[0][id][0] = bf * s->uhat[d][id][0];
                s->work_c[0][id][1] = bf * s->uhat[d][id][1];
            }
        }
        fftw_execute_dft_c2r(s->p_c2r, s->work_c[0], s->u_phys[d]);
    }
}

/* Simultaneous periodic cubic B-spline evaluation of u_i(x) and grad_j u_i(x) (A[3*i+j] = du_i/dx_j) */
static inline void bspl3_u_and_grad(const Solver *s, double x, double y, double z, double u[3], double A[9]) {
    x -= s->L * floor(x / s->L); y -= s->L * floor(y / s->L); z -= s->L * floor(z / s->L);
    double invh = 1.0 / s->h;
    double sx = x * invh, sy = y * invh, sz = z * invh;
    int ix = (int)floor(sx), iy = (int)floor(sy), iz = (int)floor(sz);
    double fx = sx - ix, fy = sy - iy, fz = sz - iz;
    double wx[4], wy[4], wz[4], dxw[4], dyw[4], dzw[4];
    double fx2 = fx*fx, fx3 = fx2*fx, mx = 1.0 - fx;
    wx[0] = mx*mx*mx/6.0; wx[1] = (3*fx3 - 6*fx2 + 4)/6.0; wx[2] = (-3*fx3 + 3*fx2 + 3*fx + 1)/6.0; wx[3] = fx3/6.0;
    dxw[0] = -0.5*mx*mx*invh; dxw[1] = (1.5*fx2 - 2.0*fx)*invh; dxw[2] = (-1.5*fx2 + fx + 0.5)*invh; dxw[3] = 0.5*fx2*invh;
    double fy2 = fy*fy, fy3 = fy2*fy, my = 1.0 - fy;
    wy[0] = my*my*my/6.0; wy[1] = (3*fy3 - 6*fy2 + 4)/6.0; wy[2] = (-3*fy3 + 3*fy2 + 3*fy + 1)/6.0; wy[3] = fy3/6.0;
    dyw[0] = -0.5*my*my*invh; dyw[1] = (1.5*fy2 - 2.0*fy)*invh; dyw[2] = (-1.5*fy2 + fy + 0.5)*invh; dyw[3] = 0.5*fy2*invh;
    double fz2 = fz*fz, fz3 = fz2*fz, mz = 1.0 - fz;
    wz[0] = mz*mz*mz/6.0; wz[1] = (3*fz3 - 6*fz2 + 4)/6.0; wz[2] = (-3*fz3 + 3*fz2 + 3*fz + 1)/6.0; wz[3] = fz3/6.0;
    dzw[0] = -0.5*mz*mz*invh; dzw[1] = (1.5*fz2 - 2.0*fz)*invh; dzw[2] = (-1.5*fz2 + fz + 0.5)*invh; dzw[3] = 0.5*fz2*invh;

    int jx[4], jy[4], jz[4], N = s->N;
    for (int a = 0; a < 4; a++) {
        jx[a] = (ix + a - 1 + N) % N;
        jy[a] = (iy + a - 1 + N) % N;
        jz[a] = (iz + a - 1 + N) % N;
    }
    for (int d = 0; d < 3; d++) {
        const double *f = s->u_phys[d];
        double val = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
        for (int a = 0; a < 4; a++) {
            size_t rx = (size_t)jx[a] * N;
            double vy = 0.0, vdy = 0.0, vdz = 0.0;
            for (int b = 0; b < 4; b++) {
                const double *row = f + (rx + jy[b]) * N;
                double vz = wz[0]*row[jz[0]] + wz[1]*row[jz[1]] + wz[2]*row[jz[2]] + wz[3]*row[jz[3]];
                double vgz = dzw[0]*row[jz[0]] + dzw[1]*row[jz[1]] + dzw[2]*row[jz[2]] + dzw[3]*row[jz[3]];
                vy += wy[b] * vz;
                vdy += dyw[b] * vz;
                vdz += wy[b] * vgz;
            }
            val += wx[a] * vy;
            gx += dxw[a] * vy;
            gy += wx[a] * vdy;
            gz += wx[a] * vdz;
        }
        u[d] = val;
        A[3*d + 0] = gx; A[3*d + 1] = gy; A[3*d + 2] = gz;
    }
}

/* Rotate 3x3 tensor M to gravity frame R * M * R^T where row 2 of R is ghat, rows 0,1 are horizontal */
static inline void rot_tensor_horiz(const double R[3][3], const double M[9], double H[4], double *tr3d_sq) {
    /* First compute T_ij = sum_m M_im R_jm, then B_ab = sum_i R_ai T_ib */
    double B[3][3];
    for (int a = 0; a < 3; a++) {
        for (int b = 0; b < 3; b++) {
            double s = 0.0;
            for (int i = 0; i < 3; i++) {
                double Ri = R[a][i];
                s += Ri * (M[3*i+0]*R[b][0] + M[3*i+1]*R[b][1] + M[3*i+2]*R[b][2]);
            }
            B[a][b] = s;
        }
    }
    H[0] = B[0][0]; H[1] = B[0][1]; H[2] = B[1][0]; H[3] = B[1][1];
    if (tr3d_sq) {
        double q = 0.0;
        for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) q += B[a][b]*B[a][b];
        *tr3d_sq = q;
    }
}

/* Cell-linked-list O(Np) pair correlation of horizontal particle-flow gradients H_p (4 components) */
static void accum_grad_corr(int Np, const double *px, const double *py, const double *pz,
                            const double *Hp, double L, const double ghat[3],
                            double rmax, int nrb, double *sum_hor, double *cnt_hor,
                            double *sum_ver, double *cnt_ver) {
    int nc = (int)floor(L / rmax); if (nc < 3) nc = 3;
    int nctot = nc * nc * nc;
    int *head = malloc((size_t)nctot * sizeof(int));
    int *next = malloc((size_t)Np * sizeof(int));
    for (int c = 0; c < nctot; c++) head[c] = -1;
    double cs = L / nc;
    for (int p = 0; p < Np; p++) {
        int ix = (int)(px[p] / cs); if (ix >= nc) ix = nc - 1; if (ix < 0) ix = 0;
        int iy = (int)(py[p] / cs); if (iy >= nc) iy = nc - 1; if (iy < 0) iy = 0;
        int iz = (int)(pz[p] / cs); if (iz >= nc) iz = nc - 1; if (iz < 0) iz = 0;
        int c = (ix * nc + iy) * nc + iz;
        next[p] = head[c]; head[c] = p;
    }
    double rmax2 = rmax * rmax, dr = rmax / nrb, hL = 0.5 * L;
    double g0 = ghat[0], g1 = ghat[1], g2 = ghat[2];
    #pragma omp parallel
    {
        double *lsh = calloc((size_t)nrb, sizeof(double));
        double *lch = calloc((size_t)nrb, sizeof(double));
        double *lsv = calloc((size_t)nrb, sizeof(double));
        double *lcv = calloc((size_t)nrb, sizeof(double));
        #pragma omp for schedule(dynamic, 2)
        for (int ix = 0; ix < nc; ix++) {
            for (int iy = 0; iy < nc; iy++) {
                for (int iz = 0; iz < nc; iz++) {
                    int c0 = (ix * nc + iy) * nc + iz;
                    for (int p = head[c0]; p >= 0; p = next[p]) {
                        double xp = px[p], yp = py[p], zp = pz[p];
                        double h0 = Hp[4*p+0], h1 = Hp[4*p+1], h2 = Hp[4*p+2], h3 = Hp[4*p+3];
                        for (int dx = -1; dx <= 1; dx++) {
                            int nx = (ix + dx + nc) % nc;
                            for (int dy = -1; dy <= 1; dy++) {
                                int ny = (iy + dy + nc) % nc;
                                for (int dz = -1; dz <= 1; dz++) {
                                    int nz = (iz + dz + nc) % nc;
                                    int c1 = (nx * nc + ny) * nc + nz;
                                    for (int q = head[c1]; q >= 0; q = next[q]) {
                                        if (q <= p) continue;
                                        double rx = px[q] - xp, ry = py[q] - yp, rz = pz[q] - zp;
                                        if (rx > hL) rx -= L; else if (rx < -hL) rx += L;
                                        if (ry > hL) ry -= L; else if (ry < -hL) ry += L;
                                        if (rz > hL) rz -= L; else if (rz < -hL) rz += L;
                                        double r2 = rx*rx + ry*ry + rz*rz;
                                        if (r2 > 0.0 && r2 < rmax2) {
                                            double r = sqrt(r2);
                                            int ir = (int)(r / dr);
                                            if (ir >= 0 && ir < nrb) {
                                                double ct = fabs((rx*g0 + ry*g1 + rz*g2) / r);
                                                if (ct < 0.2) {
                                                    double dot = h0*Hp[4*q+0] + h1*Hp[4*q+1] + h2*Hp[4*q+2] + h3*Hp[4*q+3];
                                                    lsh[ir] += dot; lch[ir] += 1.0;
                                                } else if (ct > 0.8) {
                                                    double dot = h0*Hp[4*q+0] + h1*Hp[4*q+1] + h2*Hp[4*q+2] + h3*Hp[4*q+3];
                                                    lsv[ir] += dot; lcv[ir] += 1.0;
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        #pragma omp critical
        for (int ir = 0; ir < nrb; ir++) {
            sum_hor[ir] += lsh[ir]; cnt_hor[ir] += lch[ir];
            sum_ver[ir] += lsv[ir]; cnt_ver[ir] += lcv[ir];
        }
        free(lsh); free(lch); free(lsv); free(lcv);
    }
    free(head); free(next);
}

static int run_unit_test(void) {
    fftw_init_threads();
    Solver *s = solver_create(64, 0.01, 0.0, 2.0, 1);
    int N = s->N;
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) for (int k = 0; k < N; k++) {
        double x = i * s->h, y = j * s->h, z = k * s->h;
        size_t id = ((size_t)i * N + j) * N + k;
        s->u_phys[0][id] =  sin(x) * cos(y) * cos(z) * s->inv_nr;
        s->u_phys[1][id] = -cos(x) * sin(y) * cos(z) * s->inv_nr;
        s->u_phys[2][id] =  0.0;
    }
    for (int d = 0; d < 3; d++) fftw_execute_dft_r2c(s->p_r2c, s->u_phys[d], s->uhat[d]);
    solver_prefilter_u(s);
    uint64_t seed = 42;
    double max_eu = 0.0, max_ea = 0.0;
    for (int t = 0; t < 200; t++) {
        double x = s->L * rng_unif(&seed), y = s->L * rng_unif(&seed), z = s->L * rng_unif(&seed);
        double u[3], A[9];
        bspl3_u_and_grad(s, x, y, z, u, A);
        double u_ex[3] = { sin(x)*cos(y)*cos(z), -cos(x)*sin(y)*cos(z), 0.0 };
        double A_ex[9] = {
            cos(x)*cos(y)*cos(z), -sin(x)*sin(y)*cos(z), -sin(x)*cos(y)*sin(z),
            sin(x)*sin(y)*cos(z), -cos(x)*cos(y)*cos(z),  cos(x)*sin(y)*sin(z),
            0.0, 0.0, 0.0
        };
        for (int d = 0; d < 3; d++) { double e = fabs(u[d] - u_ex[d]); if (e > max_eu) max_eu = e; }
        for (int m = 0; m < 9; m++) { double e = fabs(A[m] - A_ex[m]); if (e > max_ea) max_ea = e; }
    }
    printf("drop_grad_dns --test: TGV B-spline max|du|=%.3e, max|dA|=%.3e\n", max_eu, max_ea);
    solver_free(s);
    fftw_cleanup_threads();
    return (max_eu < 1e-5 && max_ea < 5e-5) ? 0 : 1;
}

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1], "--test") == 0) return run_unit_test();
    if (argc < 15) {
        fprintf(stderr, "Usage: %s out_prefix N nu eps_inj dt T_spin T_pwarm T_prod sample_every Np St Fr slant seed\n", argv[0]);
        return 1;
    }
    const char *prefix = argv[1];
    int N = atoi(argv[2]);
    double nu = atof(argv[3]), eps_inj = atof(argv[4]), dt = atof(argv[5]);
    double T_spin = atof(argv[6]), T_pwarm = atof(argv[7]), T_prod = atof(argv[8]);
    int sample_every = atoi(argv[9]), Np = atoi(argv[10]);
    double St = atof(argv[11]), Fr = atof(argv[12]);
    int slant = atoi(argv[13]);
    uint64_t seed = strtoull(argv[14], NULL, 10);

    int nt = 2; const char *env = getenv("OMP_NUM_THREADS"); if (env) { int t = atoi(env); if (t >= 1 && t <= 16) nt = t; }
    fftw_init_threads();
    Solver *s = solver_create(N, nu, eps_inj, 2.0, nt);
    solver_init_hit(s, seed, 1.0);

    /* Gravity frame R: row 2 = ghat, row 0 and row 1 orthonormal horizontal axes */
    double ghat[3];
    if (slant) {
        double gn = sqrt(1.0 + 0.13*0.13 + 0.29*0.29);
        ghat[0] = 0.13/gn; ghat[1] = 0.29/gn; ghat[2] = 1.0/gn;
    } else {
        ghat[0] = 0.0; ghat[1] = 0.0; ghat[2] = 1.0;
    }
    double R[3][3];
    R[2][0] = ghat[0]; R[2][1] = ghat[1]; R[2][2] = ghat[2];
    /* e1 = normalize((1,0,0) - ghat_x * ghat) */
    double e1x = 1.0 - ghat[0]*ghat[0], e1y = -ghat[0]*ghat[1], e1z = -ghat[0]*ghat[2];
    double e1n = sqrt(e1x*e1x + e1y*e1y + e1z*e1z);
    R[0][0] = e1x/e1n; R[0][1] = e1y/e1n; R[0][2] = e1z/e1n;
    R[1][0] = R[2][1]*R[0][2] - R[2][2]*R[0][1];
    R[1][1] = R[2][2]*R[0][0] - R[2][0]*R[0][2];
    R[1][2] = R[2][0]*R[0][1] - R[2][1]*R[0][0];

    double t0 = omp_get_wtime();
    int n_spin = (int)llround(T_spin / dt);
    double E_acc = 0.0, eps_acc = 0.0; int n_acc = 0;
    for (int st = 1; st <= n_spin; st++) {
        double um; solver_step(s, dt, &um);
        if (um * dt / s->h > 0.85 || !isfinite(um)) { fprintf(stderr, "BLOWUP spin %d\n", st); return 2; }
        if (st > n_spin/2 && st % 25 == 0) { double E, ep; solver_stats_and_spec(s, &E, &ep, NULL); E_acc += E; eps_acc += ep; n_acc++; }
    }
    double eps_ref = eps_acc / n_acc, E_ref = E_acc / n_acc;
    double eta_ref = pow(nu*nu*nu / eps_ref, 0.25), tau_ref = sqrt(nu / eps_ref);
    double tau_p = St * tau_ref;
    double g_mag = pow(eps_ref, 0.75) / (Fr * pow(nu, 0.25));
    double gx = -g_mag * ghat[0], gy = -g_mag * ghat[1], gz = -g_mag * ghat[2];
    double up_ref = sqrt(2.0 * E_ref / 3.0), ReL_ref = sqrt(15.0 / (nu * eps_ref)) * up_ref * up_ref;
    printf("DROPGRAD %s | N=%d Re_lam=%.2f eta=%.5f tau_p=%.4f St=%.2f Fr=%.4f ell_g/eta=%.2f\n",
           prefix, N, ReL_ref, eta_ref, tau_p, St, Fr, g_mag*tau_p*tau_p/eta_ref);
    fflush(stdout);

    double *px = malloc((size_t)Np * sizeof(double));
    double *py = malloc((size_t)Np * sizeof(double));
    double *pz = malloc((size_t)Np * sizeof(double));
    double *vx = malloc((size_t)Np * sizeof(double));
    double *vy = malloc((size_t)Np * sizeof(double));
    double *vz = malloc((size_t)Np * sizeof(double));
    double *uold = malloc((size_t)3 * Np * sizeof(double));
    double *sold = malloc((size_t)9 * Np * sizeof(double));
    double *sig_l = calloc((size_t)9 * Np, sizeof(double));
    double *sig_nl = calloc((size_t)9 * Np, sizeof(double));
    double *Hp = malloc((size_t)4 * Np * sizeof(double));

    solver_prefilter_u(s);
    uint64_t pseed = seed ^ 0xa5a5a5a55a5a5a5aULL;
    for (int p = 0; p < Np; p++) {
        px[p] = s->L * rng_unif(&pseed); py[p] = s->L * rng_unif(&pseed); pz[p] = s->L * rng_unif(&pseed);
        double u[3], A[9];
        bspl3_u_and_grad(s, px[p], py[p], pz[p], u, A);
        vx[p] = u[0] + gx*tau_p; vy[p] = u[1] + gy*tau_p; vz[p] = u[2] + gz*tau_p;
        for (int d = 0; d < 3; d++) uold[3*p + d] = u[d];
        for (int m = 0; m < 9; m++) { sold[9*p + m] = A[m]; sig_l[9*p + m] = 0.0; sig_nl[9*p + m] = 0.0; }
    }

    double r_st = dt / tau_p, e_st = exp(-r_st), w1 = 1.0 - e_st;
    double w2 = (r_st > 1e-4) ? (1.0 - w1 / r_st) : (0.5*r_st - r_st*r_st/6.0);
    int n_pw = (int)llround(T_pwarm / dt); if (n_pw < 50) n_pw = 50;
    int n_prod = (int)llround(T_prod / dt);

    /* Accumulators */
    double *Ek_acc = calloc((size_t)(s->kmax + 1), sizeof(double));
    int nrb = 48;
    double rmax = 0.45 * s->L; /* up to ~32 eta for N=64, ~55 eta for N=96 */
    double *sum_hor = calloc((size_t)nrb, sizeof(double)), *cnt_hor = calloc((size_t)nrb, sizeof(double));
    double *sum_ver = calloc((size_t)nrb, sizeof(double)), *cnt_ver = calloc((size_t)nrb, sizeof(double));
    double Ep_acc = 0.0, epsp_acc = 0.0; int n_samp = 0;
    double sig_h2_acc = 0.0, sig_3d2_acc = 0.0, s_h2_acc = 0.0, s_3d2_acc = 0.0;
    double sig11_2 = 0.0, sig11_4 = 0.0, sig12_2 = 0.0, sig12_4 = 0.0;
    double s11_2 = 0.0, s11_4 = 0.0, s12_2 = 0.0, s12_4 = 0.0;
    long long n_slings = 0;

    for (int phase = 0; phase < 2; phase++) {
        int nsteps = (phase == 0) ? n_pw : n_prod;
        for (int st = 1; st <= nsteps; st++) {
            double um; solver_step(s, dt, &um);
            if (um * dt / s->h > 0.85 || !isfinite(um)) { fprintf(stderr, "BLOWUP phase %d step %d\n", phase, st); return 2; }
            solver_prefilter_u(s);
            long long step_slings = 0;
            #pragma omp parallel for reduction(+:step_slings)
            for (int p = 0; p < Np; p++) {
                double x0 = px[p], y0 = py[p], z0 = pz[p], vx0 = vx[p], vy0 = vy[p], vz0 = vz[p];
                double xp = x0 + dt*vx0, yp = y0 + dt*vy0, zp = z0 + dt*vz0;
                double un[3], An[9];
                bspl3_u_and_grad(s, xp, yp, zp, un, An);
                double vnx = e_st*vx0 + w1*(uold[3*p+0] + gx*tau_p) + w2*(un[0] - uold[3*p+0]);
                double vny = e_st*vy0 + w1*(uold[3*p+1] + gy*tau_p) + w2*(un[1] - uold[3*p+1]);
                double vnz = e_st*vz0 + w1*(uold[3*p+2] + gz*tau_p) + w2*(un[2] - uold[3*p+2]);
                double x1 = x0 + 0.5*dt*(vx0 + vnx), y1 = y0 + 0.5*dt*(vy0 + vny), z1 = z0 + 0.5*dt*(vz0 + vnz);
                bspl3_u_and_grad(s, x1, y1, z1, un, An);
                vnx = e_st*vx0 + w1*(uold[3*p+0] + gx*tau_p) + w2*(un[0] - uold[3*p+0]);
                vny = e_st*vy0 + w1*(uold[3*p+1] + gy*tau_p) + w2*(un[1] - uold[3*p+1]);
                vnz = e_st*vz0 + w1*(uold[3*p+2] + gz*tau_p) + w2*(un[2] - uold[3*p+2]);

                /* Exact exponential-trapezoid update for linearized sigma_l: d(sig_l)/dt = -(sig_l - s)/tau_p */
                for (int m = 0; m < 9; m++) {
                    sig_l[9*p + m] = e_st * sig_l[9*p + m] + w1 * sold[9*p + m] + w2 * (An[m] - sold[9*p + m]);
                }

                /* Midpoint RK2 update for nonlinear Riccati matrix: d(sig)/dt = -sig^2 - (sig - s)/tau_p */
                double sm[9], k1r[9], smid[9], k2r[9];
                for (int m = 0; m < 9; m++) sm[m] = sig_nl[9*p + m];
                double inv_tp = 1.0 / tau_p;
                for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) {
                    double sq = sm[3*i+0]*sm[j] + sm[3*i+1]*sm[3+j] + sm[3*i+2]*sm[6+j];
                    k1r[3*i+j] = -sq - (sm[3*i+j] - sold[9*p + 3*i + j]) * inv_tp;
                    smid[3*i+j] = sm[3*i+j] + 0.5 * dt * k1r[3*i+j];
                }
                double frob2 = 0.0;
                for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) {
                    double s_mid_val = 0.5 * (sold[9*p + 3*i + j] + An[3*i+j]);
                    double sq = smid[3*i+0]*smid[j] + smid[3*i+1]*smid[3+j] + smid[3*i+2]*smid[6+j];
                    k2r[3*i+j] = -sq - (smid[3*i+j] - s_mid_val) * inv_tp;
                    double sn = sm[3*i+j] + dt * k2r[3*i+j];
                    sig_nl[9*p + 3*i + j] = sn;
                    frob2 += sn * sn;
                }
                double tr_nl = sig_nl[9*p+0] + sig_nl[9*p+4] + sig_nl[9*p+8];
                if (!isfinite(frob2) || frob2 * tau_p * tau_p > 400.0 || tr_nl * tau_p < -20.0) {
                    if (phase == 1) step_slings++;
                    for (int m = 0; m < 9; m++) sig_nl[9*p + m] = sig_l[9*p + m];
                }

                px[p] = x1 - s->L*floor(x1/s->L); py[p] = y1 - s->L*floor(y1/s->L); pz[p] = z1 - s->L*floor(z1/s->L);
                vx[p] = vnx; vy[p] = vny; vz[p] = vnz;
                for (int d = 0; d < 3; d++) uold[3*p + d] = un[d];
                for (int m = 0; m < 9; m++) sold[9*p + m] = An[m];
            }
            if (phase == 1) n_slings += step_slings;

            if (phase == 1 && st % sample_every == 0) {
                double E, ep; solver_stats_and_spec(s, &E, &ep, Ek_acc);
                Ep_acc += E; epsp_acc += ep; n_samp++;
                double sh2 = 0.0, s32 = 0.0, fh2 = 0.0, f32 = 0.0;
                double d11_2 = 0.0, d11_4 = 0.0, d12_2 = 0.0, d12_4 = 0.0;
                double f11_2 = 0.0, f11_4 = 0.0, f12_2 = 0.0, f12_4 = 0.0;
                #pragma omp parallel for reduction(+:sh2,s32,fh2,f32,d11_2,d11_4,d12_2,d12_4,f11_2,f11_4,f12_2,f12_4)
                for (int p = 0; p < Np; p++) {
                    double H[4], q3, Hf[4], qf3;
                    rot_tensor_horiz(R, &sig_l[9*p], H, &q3);
                    rot_tensor_horiz(R, &sold[9*p], Hf, &qf3);
                    Hp[4*p+0] = H[0]; Hp[4*p+1] = H[1]; Hp[4*p+2] = H[2]; Hp[4*p+3] = H[3];
                    sh2 += H[0]*H[0] + H[1]*H[1] + H[2]*H[2] + H[3]*H[3];
                    s32 += q3;
                    fh2 += Hf[0]*Hf[0] + Hf[1]*Hf[1] + Hf[2]*Hf[2] + Hf[3]*Hf[3];
                    f32 += qf3;
                    double a11 = H[0]*H[0], a22 = H[3]*H[3], a12 = H[1]*H[1], a21 = H[2]*H[2];
                    d11_2 += 0.5*(a11 + a22); d11_4 += 0.5*(a11*a11 + a22*a22);
                    d12_2 += 0.5*(a12 + a21); d12_4 += 0.5*(a12*a12 + a21*a21);
                    double b11 = Hf[0]*Hf[0], b22 = Hf[3]*Hf[3], b12 = Hf[1]*Hf[1], b21 = Hf[2]*Hf[2];
                    f11_2 += 0.5*(b11 + b22); f11_4 += 0.5*(b11*b11 + b22*b22);
                    f12_2 += 0.5*(b12 + b21); f12_4 += 0.5*(b12*b12 + b21*b21);
                }
                sig_h2_acc += sh2 / Np; sig_3d2_acc += s32 / Np;
                s_h2_acc += fh2 / Np; s_3d2_acc += f32 / Np;
                sig11_2 += d11_2 / Np; sig11_4 += d11_4 / Np; sig12_2 += d12_2 / Np; sig12_4 += d12_4 / Np;
                s11_2 += f11_2 / Np; s11_4 += f11_4 / Np; s12_2 += f12_2 / Np; s12_4 += f12_4 / Np;

                accum_grad_corr(Np, px, py, pz, Hp, s->L, ghat, rmax, nrb, sum_hor, cnt_hor, sum_ver, cnt_ver);
            }
        }
    }

    double E_m = Ep_acc / n_samp, eps_m = epsp_acc / n_samp;
    double eta_m = pow(nu*nu*nu / eps_m, 0.25), tau_eta_m = sqrt(nu / eps_m);
    double up_m = sqrt(2.0 * E_m / 3.0), ReL_m = sqrt(15.0 / (nu * eps_m)) * up_m * up_m;
    double C0_sig_h = sig_h2_acc / n_samp, C0_sig_3d = sig_3d2_acc / n_samp;
    double C0_s_h = s_h2_acc / n_samp, C0_s_3d = s_3d2_acc / n_samp;
    double F4_sig11 = (sig11_4 / n_samp) / ((sig11_2 / n_samp) * (sig11_2 / n_samp));
    double F4_sig12 = (sig12_4 / n_samp) / ((sig12_2 / n_samp) * (sig12_2 / n_samp));
    double F4_s11 = (s11_4 / n_samp) / ((s11_2 / n_samp) * (s11_2 / n_samp));
    double F4_s12 = (s12_4 / n_samp) / ((s12_2 / n_samp) * (s12_2 / n_samp));
    double sling_rate_taup = (double)n_slings / ((double)Np * (T_prod / tau_p));

    char path[512];
    snprintf(path, sizeof(path), "%s_meta.json", prefix);
    FILE *fm = fopen(path, "w");
    fprintf(fm,
            "{\n"
            "  \"N\": %d, \"nu\": %.8g, \"Re_lambda\": %.6f, \"E_mean\": %.8e, \"eps_mean\": %.8e,\n"
            "  \"eta\": %.8e, \"tau_eta\": %.8e, \"tau_p\": %.8e, \"St_actual\": %.6f, \"Fr_actual\": %.6f,\n"
            "  \"ell_g_over_eta\": %.6f, \"Np\": %d, \"n_samp\": %d, \"T_pwarm\": %.4f, \"T_prod\": %.4f,\n"
            "  \"C0_sig_horiz\": %.8e, \"C0_sig_3d\": %.8e, \"C0_fluid_horiz\": %.8e, \"C0_fluid_3d\": %.8e,\n"
            "  \"sig_horiz_tau_p2\": %.8e, \"F4_sig11\": %.6f, \"F4_sig12\": %.6f, \"F4_s11\": %.6f, \"F4_s12\": %.6f,\n"
            "  \"n_slings\": %lld, \"sling_rate_per_taup\": %.8e, \"wall_seconds\": %.2f\n"
            "}\n",
            N, nu, ReL_m, E_m, eps_m, eta_m, tau_eta_m, tau_p, tau_p/tau_eta_m,
            pow(eps_m, 0.75)/(g_mag*pow(nu, 0.25)), g_mag*tau_p*tau_p/eta_m,
            Np, n_samp, T_pwarm, T_prod,
            C0_sig_h, C0_sig_3d, C0_s_h, C0_s_3d, C0_sig_h * tau_p * tau_p,
            F4_sig11, F4_sig12, F4_s11, F4_s12, n_slings, sling_rate_taup, omp_get_wtime() - t0);
    fclose(fm);

    snprintf(path, sizeof(path), "%s_spec.csv", prefix);
    FILE *fs = fopen(path, "w");
    fprintf(fs, "k,E_k\n");
    for (int sh = 1; sh <= s->kmax; sh++) fprintf(fs, "%d,%.10e\n", sh, Ek_acc[sh] / n_samp);
    fclose(fs);

    snprintf(path, sizeof(path), "%s_corr.csv", prefix);
    FILE *fc = fopen(path, "w");
    fprintf(fc, "r_over_eta,C_hor_norm,cnt_hor,C_ver_norm,cnt_ver\n");
    double dr = rmax / nrb;
    for (int ir = 0; ir < nrb; ir++) {
        double rc = (ir + 0.5) * dr;
        double ch = (cnt_hor[ir] > 0) ? (sum_hor[ir] / cnt_hor[ir]) / C0_sig_h : 0.0;
        double cv = (cnt_ver[ir] > 0) ? (sum_ver[ir] / cnt_ver[ir]) / C0_sig_h : 0.0;
        fprintf(fc, "%.6f,%.6f,%.0f,%.6f,%.0f\n", rc / eta_m, ch, cnt_hor[ir], cv, cnt_ver[ir]);
    }
    fclose(fc);

    printf("DONE %s (%.1fs): Re=%.2f C0_sig_h=%.4e (sig_h^2*tp^2=%.4f) F4_sig=(%.2f,%.2f) F4_s=(%.2f,%.2f) slings=%lld (%.4e/tp)\n",
           prefix, omp_get_wtime() - t0, ReL_m, C0_sig_h, C0_sig_h*tau_p*tau_p,
           F4_sig11, F4_sig12, F4_s11, F4_s12, n_slings, sling_rate_taup);

    free(px); free(py); free(pz); free(vx); free(vy); free(vz);
    free(uold); free(sold); free(sig_l); free(sig_nl); free(Hp);
    free(Ek_acc); free(sum_hor); free(cnt_hor); free(sum_ver); free(cnt_ver);
    solver_free(s);
    fftw_cleanup_threads();
    return 0;
}
