/*
 * hallmhd_solver.c
 * 3D Pseudospectral Incompressible Hall-MHD Solver with Guide Field B0 = z_hat,
 * Exact 4-Eigenmode (ICW +/-, Whistler +/-) Integrating-Factor RK4,
 * Exact Helical / Branch Parallel-Wavenumber Energy Flux Decomposition,
 * and Exact Field-Line-Following Local-k_parallel Flux Diagnostics.
 *
 * Equations (rho0 = 1, vA = B0 = 1, box (2 pi)^3):
 *   du/dt = P[ u x omega + j x (z_hat + b) ] + D u + f_u,   div u = 0, omega = curl u
 *   db/dt = curl[ (u - d_i j) x (z_hat + b) ] + D b + f_b,  div b = 0, j = curl b
 *
 * Exact inviscid quadratic invariants (with B0 = z_hat != 0):
 *   E     = 0.5 < |u|^2 + |b|^2 >
 *   H_gen = < u . b > + 0.5 d_i < u . omega >
 *
 * Compile:
 *   gcc -O3 -march=native -fopenmp hallmhd_solver.c \
 *       /usr/lib/x86_64-linux-gnu/libfftw3_omp.so.3 \
 *       /usr/lib/x86_64-linux-gnu/libfftw3.so.3 -lm -o hallmhd_solver
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <omp.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef double fftw_complex[2];
typedef struct fftw_plan_s *fftw_plan;
#define FFTW_ESTIMATE (1U << 6)
extern int fftw_init_threads(void);
extern void fftw_plan_with_nthreads(int nthreads);
extern void fftw_cleanup_threads(void);
extern void *fftw_malloc(size_t n);
extern void fftw_free(void *p);
extern fftw_plan fftw_plan_dft_r2c_3d(int n0, int n1, int n2, double *in, fftw_complex *out, unsigned flags);
extern fftw_plan fftw_plan_dft_c2r_3d(int n0, int n1, int n2, fftw_complex *in, double *out, unsigned flags);
extern fftw_plan fftw_plan_dft_r2c_1d(int n, double *in, fftw_complex *out, unsigned flags);
extern void fftw_execute_dft_r2c(const fftw_plan p, double *in, fftw_complex *out);
extern void fftw_execute_dft_c2r(const fftw_plan p, fftw_complex *in, double *out);
extern void fftw_destroy_plan(fftw_plan p);

typedef double complex cplx;

typedef struct {
    int Nx, Ny, Nz, Nzc;
    size_t Nreal, Ncplx;
    double di;
    double nu_iso, nu_perp, nu_z;
    int hyper_ord; /* dissipation: nu_iso k^{2*ord} + nu_perp k_perp^{2*ord} + nu_z k_z^{2*ord} */
    double eps_in, sigma_eps, E0_init;
    double dt;
    int nsteps, diag_every, fl_every, n_fl, fl_M, fl_ord, fl_liouv, fl_mode, fl_up, fl_budget, fl_all, kz_di_arg;
    double k_cut_low;
    int force_mode, init_mode;
    unsigned int seed;
    char out_prefix[256];
    char load_path[256];
    char save_path[256];
} Params;

typedef struct {
    Params P;
    double *kx_arr, *ky_arr, *kz_arr;
    unsigned char *mask;
    fftw_plan plan_r2c, plan_c2r;
    /* State: 6 complex arrays ux, uy, uz, bx, by, bz */
    cplx *u[3], *b[3];
    cplx *ut[3], *bt[3];
    cplx *k1u[3], *k1b[3], *k2u[3], *k2b[3], *k3u[3], *k3b[3], *k4u[3], *k4b[3];
    cplx *cbuf;
    double *ru[3], *rb[3], *rw[3], *rj[3], *rfu[3], *rfe[3];
} HallSolver;

static double urand(unsigned int *st) {
    *st = (*st) * 1664525U + 1013904223U;
    return ((double)(*st) + 0.5) / 4294967296.0;
}

/* Construct orthonormal helical basis h_+(k), h_-(k) satisfying i k x h_s = s k h_s */
static inline void helical_basis(double kx, double ky, double kz, cplx hp[3], cplx hm[3]) {
    double k = sqrt(kx*kx + ky*ky + kz*kz);
    double e1[3], e2[3];
    if (k < 1e-14) {
        hp[0]=hp[1]=hp[2]=0; hm[0]=hm[1]=hm[2]=0; return;
    }
    double kp = sqrt(kx*kx + ky*ky);
    if (kp > 1e-12) {
        /* e1 = (z x k)/|z x k| = (-ky, kx, 0)/kp; e2 = (k x e1)/k */
        e1[0] = -ky / kp; e1[1] = kx / kp; e1[2] = 0.0;
        e2[0] = (-kz * kx) / (k * kp);
        e2[1] = (-kz * ky) / (k * kp);
        e2[2] = kp / k;
    } else {
        /* k along +/- z */
        double sgn = (kz >= 0.0) ? 1.0 : -1.0;
        e1[0] = 1.0; e1[1] = 0.0; e1[2] = 0.0;
        e2[0] = 0.0; e2[1] = sgn; e2[2] = 0.0;
    }
    /* Check: k x e1 = k e2, k x e2 = -k e1.
     * For h_s = (e1 + i s e2)/sqrt(2):
     * i k x h_s = i (k e2 - i s k e1)/sqrt(2) = s k (e1 + i s e2)/sqrt(2) = s k h_s! */
    const double invs2 = 1.0 / sqrt(2.0);
    for (int d = 0; d < 3; d++) {
        hp[d] = invs2 * (e1[d] + I * e2[d]);
        hm[d] = invs2 * (e1[d] - I * e2[d]);
    }
}

/*
 * Exact linear propagator exp(L * delta_t) acting on (u_k, b_k) at wavenumber k.
 * Exact 2x2 diagonalization in each helical sector s in {+1, -1}:
 *   du_s/dt = i kz b_s - D u_s
 *   db_s/dt = i kz u_s - i s k kz d_i b_s - D b_s
 */
static inline void apply_linear_prop(double kx, double ky, double kz, double di,
                                     double diss, double dt,
                                     const cplx u_in[3], const cplx b_in[3],
                                     cplx u_out[3], cplx b_out[3]) {
    double decay = exp(-diss * dt);
    double k2 = kx*kx + ky*ky + kz*kz;
    if (k2 < 1e-14 || fabs(kz) < 1e-14) {
        for (int d = 0; d < 3; d++) {
            u_out[d] = decay * u_in[d];
            b_out[d] = decay * b_in[d];
        }
        return;
    }
    double k = sqrt(k2);
    cplx hp[3], hm[3];
    helical_basis(kx, ky, kz, hp, hm);

    /* Project onto h_+ and h_- (note h_s^* . h_s' = delta_{ss'}) */
    cplx us[2] = {0, 0}, bs[2] = {0, 0};
    for (int d = 0; d < 3; d++) {
        us[0] += conj(hp[d]) * u_in[d];
        bs[0] += conj(hp[d]) * b_in[d];
        us[1] += conj(hm[d]) * u_in[d];
        bs[1] += conj(hm[d]) * b_in[d];
    }

    double Delta = fabs(kz) * sqrt(1.0 + 0.25 * k2 * di * di);
    cplx u_new[2], b_new[2];
    for (int is = 0; is < 2; is++) {
        double s = (is == 0) ? +1.0 : -1.0;
        double a = 0.5 * s * k * kz * di;
        /* Eigenvalues of A = [[0, kz], [kz, -2a]]:
         * lam_p = -a + Delta, lam_m = -a - Delta.
         * Orthonormal eigenvectors (for kz > 0):
         * v_p = [cp, sp], v_m = [-sp, cp], where cp = sqrt((Delta+a)/(2Delta)), sp = sqrt((Delta-a)/(2Delta)) */
        double cp = sqrt(0.5 * (1.0 + a / Delta));
        double sp = sqrt(0.5 * (1.0 - a / Delta));
        if (kz < 0.0) sp = -sp; /* preserves A v_p = lam_p v_p if kz < 0 */
        double lam_p = -a + Delta;
        double lam_m = -a - Delta;
        cplx qp = cp * us[is] + sp * bs[is];
        cplx qm = -sp * us[is] + cp * bs[is];
        qp *= decay * (cos(lam_p * dt) + I * sin(lam_p * dt));
        qm *= decay * (cos(lam_m * dt) + I * sin(lam_m * dt));
        u_new[is] = cp * qp - sp * qm;
        b_new[is] = sp * qp + cp * qm;
    }
    for (int d = 0; d < 3; d++) {
        u_out[d] = u_new[0] * hp[d] + u_new[1] * hm[d];
        b_out[d] = b_new[0] * hp[d] + b_new[1] * hm[d];
    }
}

/*
 * Exact projection of (u_k, b_k) and (Nu_k, Nb_k) onto the 4 orthonormal linear wave modes (for kz > 0):
 *   q_ICW_m : -z Left-handed ICW  (s=+1, lam_p = Delta - |a| > 0)
 *   q_ICW_p : +z Left-handed ICW  (s=-1, lam_m = -(Delta - |a|) < 0)
 *   q_W_m   : -z Right-handed Whistler (s=-1, lam_p = Delta + |a| > 0)
 *   q_W_p   : +z Right-handed Whistler (s=+1, lam_m = -(Delta + |a|) < 0)
 */
static inline void project_4modes(double kx, double ky, double kz, double di,
                                  const cplx u_k[3], const cplx b_k[3],
                                  const cplx Nu_k[3], const cplx Nb_k[3],
                                  double E_out[4], double T_out[4]) {
    double k2 = kx*kx + ky*ky + kz*kz;
    if (k2 < 1e-14) { for (int m = 0; m < 4; m++) E_out[m] = T_out[m] = 0.0; return; }
    double k = sqrt(k2);
    cplx hp[3], hm[3];
    helical_basis(kx, ky, kz, hp, hm);

    cplx us[2] = {0,0}, bs[2] = {0,0}, Nus[2] = {0,0}, Nbs[2] = {0,0};
    for (int d = 0; d < 3; d++) {
        us[0]  += conj(hp[d]) * u_k[d];  bs[0]  += conj(hp[d]) * b_k[d];
        us[1]  += conj(hm[d]) * u_k[d];  bs[1]  += conj(hm[d]) * b_k[d];
        Nus[0] += conj(hp[d]) * Nu_k[d]; Nbs[0] += conj(hp[d]) * Nb_k[d];
        Nus[1] += conj(hm[d]) * Nu_k[d]; Nbs[1] += conj(hm[d]) * Nb_k[d];
    }

    double r_abs = (0.5 * k * di) / sqrt(1.0 + 0.25 * k2 * di * di);
    /* For kz == 0, still decompose into kinetic-dominated (ICW-like) vs magnetic-dominated (Whistler-like) with r_abs */
    for (int is = 0; is < 2; is++) {
        double s = (is == 0) ? +1.0 : -1.0;
        double r = s * r_abs;
        double cp = sqrt(0.5 * (1.0 + r));
        double sp = sqrt(0.5 * (1.0 - r));
        cplx qp  =  cp * us[is]  + sp * bs[is];
        cplx qm  = -sp * us[is]  + cp * bs[is];
        cplx Nqp =  cp * Nus[is] + sp * Nbs[is];
        cplx Nqm = -sp * Nus[is] + cp * Nbs[is];
        double ep = 0.5 * (creal(qp)*creal(qp) + cimag(qp)*cimag(qp));
        double em = 0.5 * (creal(qm)*creal(qm) + cimag(qm)*cimag(qm));
        double tp = creal(qp)*creal(Nqp) + cimag(qp)*cimag(Nqp);
        double tm = creal(qm)*creal(Nqm) + cimag(qm)*cimag(Nqm);
        if (is == 0) {
            /* s = +1: qp -> ICW(-z) [0], qm -> W(+z) [3] */
            E_out[0] = ep; T_out[0] = tp;
            E_out[3] = em; T_out[3] = tm;
        } else {
            /* s = -1: qp -> W(-z) [2], qm -> ICW(+z) [1] */
            E_out[2] = ep; T_out[2] = tp;
            E_out[1] = em; T_out[1] = tm;
        }
    }
}

static void init_hall(HallSolver *S, Params P) {
    S->P = P;
    int Nx = P.Nx, Ny = P.Ny, Nz = P.Nz, Nzc = Nz / 2 + 1;
    S->P.Nzc = Nzc;
    S->P.Nreal = (size_t)Nx * Ny * Nz;
    S->P.Ncplx = (size_t)Nx * Ny * Nzc;

    S->kx_arr = malloc(Nx * sizeof(double));
    S->ky_arr = malloc(Ny * sizeof(double));
    S->kz_arr = malloc(Nzc * sizeof(double));
    for (int i = 0; i < Nx; i++) S->kx_arr[i] = (i <= Nx / 2) ? (double)i : (double)(i - Nx);
    for (int j = 0; j < Ny; j++) S->ky_arr[j] = (j <= Ny / 2) ? (double)j : (double)(j - Ny);
    for (int k = 0; k < Nzc; k++) S->kz_arr[k] = (double)k;

    size_t Nc = S->P.Ncplx, Nr = S->P.Nreal;
    S->mask = malloc(Nc * sizeof(unsigned char));
    double kmax = (double)Nx / 3.0;
    double kzmax = (double)Nz / 3.0;
    for (int i = 0; i < Nx; i++) {
        double kx = S->kx_arr[i];
        for (int j = 0; j < Ny; j++) {
            double ky = S->ky_arr[j];
            for (int k = 0; k < Nzc; k++) {
                size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                double kz = S->kz_arr[k];
                double k2 = kx*kx + ky*ky + kz*kz;
                double kp = sqrt(kx*kx + ky*ky);
                S->mask[idx] = (k2 > 0.0 && kp < kmax && kz < kzmax) ? 1 : 0;
            }
        }
    }

    for (int d = 0; d < 3; d++) {
        S->u[d] = fftw_malloc(Nc * sizeof(cplx)); memset(S->u[d], 0, Nc * sizeof(cplx));
        S->b[d] = fftw_malloc(Nc * sizeof(cplx)); memset(S->b[d], 0, Nc * sizeof(cplx));
        S->ut[d] = fftw_malloc(Nc * sizeof(cplx));
        S->bt[d] = fftw_malloc(Nc * sizeof(cplx));
        S->k1u[d] = fftw_malloc(Nc * sizeof(cplx)); S->k1b[d] = fftw_malloc(Nc * sizeof(cplx));
        S->k2u[d] = fftw_malloc(Nc * sizeof(cplx)); S->k2b[d] = fftw_malloc(Nc * sizeof(cplx));
        S->k3u[d] = fftw_malloc(Nc * sizeof(cplx)); S->k3b[d] = fftw_malloc(Nc * sizeof(cplx));
        S->k4u[d] = fftw_malloc(Nc * sizeof(cplx)); S->k4b[d] = fftw_malloc(Nc * sizeof(cplx));
        S->ru[d] = fftw_malloc(Nr * sizeof(double));
        S->rb[d] = fftw_malloc(Nr * sizeof(double));
        S->rw[d] = fftw_malloc(Nr * sizeof(double));
        S->rj[d] = fftw_malloc(Nr * sizeof(double));
        S->rfu[d] = fftw_malloc(Nr * sizeof(double));
        S->rfe[d] = fftw_malloc(Nr * sizeof(double));
    }
    S->cbuf = fftw_malloc(Nc * sizeof(cplx));
    S->plan_r2c = fftw_plan_dft_r2c_3d(Nx, Ny, Nz, S->rfu[0], (fftw_complex *)S->cbuf, FFTW_ESTIMATE);
    S->plan_c2r = fftw_plan_dft_c2r_3d(Nx, Ny, Nz, (fftw_complex *)S->cbuf, S->ru[0], FFTW_ESTIMATE);
}

static inline double get_diss(const HallSolver *S, double kx, double ky, double kz) {
    double kp2 = kx*kx + ky*ky;
    double k2 = kp2 + kz*kz;
    int ord = S->P.hyper_ord;
    return S->P.nu_iso * pow(k2, ord) + S->P.nu_perp * pow(kp2, ord) + S->P.nu_z * pow(kz*kz, ord);
}

static void project_solenoidal_real(HallSolver *S, cplx *v[3]) {
    int Nx = S->P.Nx, Ny = S->P.Ny, Nzc = S->P.Nzc;
    size_t Nc = S->P.Ncplx;
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) { v[0][idx]=v[1][idx]=v[2][idx]=0.0; continue; }
        int i = (int)(idx / ((size_t)Ny * Nzc));
        int j = (int)((idx / Nzc) % Ny);
        int k = (int)(idx % Nzc);
        double kx = S->kx_arr[i], ky = S->ky_arr[j], kz = S->kz_arr[k];
        double k2 = kx*kx + ky*ky + kz*kz;
        cplx kdv = (kx*v[0][idx] + ky*v[1][idx] + kz*v[2][idx]) / k2;
        v[0][idx] -= kx * kdv;
        v[1][idx] -= ky * kdv;
        v[2][idx] -= kz * kdv;
    }
    /* Reality on kz=0 plane */
    for (int d = 0; d < 3; d++) {
        for (int i = 0; i < Nx; i++) {
            int ni = (Nx - i) % Nx;
            for (int j = 0; j < Ny; j++) {
                int nj = (Ny - j) % Ny;
                if (i < ni || (i == ni && j < nj)) {
                    size_t id1 = ((size_t)i * Ny + j) * Nzc;
                    size_t id2 = ((size_t)ni * Ny + nj) * Nzc;
                    cplx avg = 0.5 * (v[d][id1] + conj(v[d][id2]));
                    v[d][id1] = avg; v[d][id2] = conj(avg);
                } else if (i == ni && j == nj) {
                    size_t id1 = ((size_t)i * Ny + j) * Nzc;
                    v[d][id1] = creal(v[d][id1]);
                }
            }
        }
    }
}

static void compute_hall_rhs(HallSolver *S, cplx * const u_in[3], cplx * const b_in[3],
                             cplx *Nu[3], cplx *Nb[3], int add_forcing,
                             double *umax_out, double *bmax_out) {
    int Nx = S->P.Nx, Ny = S->P.Ny, Nzc = S->P.Nzc;
    size_t Nc = S->P.Ncplx, Nr = S->P.Nreal;
    double di = S->P.di;

    /* 1. Transform u, b, omega = curl u, j = curl b to real space */
    for (int d = 0; d < 3; d++) {
        #pragma omp parallel for schedule(static)
        for (size_t idx = 0; idx < Nc; idx++) S->cbuf[idx] = S->mask[idx] ? u_in[d][idx] : 0.0;
        fftw_execute_dft_c2r(S->plan_c2r, (fftw_complex *)S->cbuf, S->ru[d]);

        #pragma omp parallel for schedule(static)
        for (size_t idx = 0; idx < Nc; idx++) S->cbuf[idx] = S->mask[idx] ? b_in[d][idx] : 0.0;
        fftw_execute_dft_c2r(S->plan_c2r, (fftw_complex *)S->cbuf, S->rb[d]);
    }

    for (int d = 0; d < 3; d++) {
        int d1 = (d + 1) % 3, d2 = (d + 2) % 3;
        #pragma omp parallel for schedule(static)
        for (size_t idx = 0; idx < Nc; idx++) {
            if (!S->mask[idx]) { S->cbuf[idx] = 0.0; continue; }
            int i = (int)(idx / ((size_t)Ny * Nzc));
            int j = (int)((idx / Nzc) % Ny);
            int k = (int)(idx % Nzc);
            double kv[3] = {S->kx_arr[i], S->ky_arr[j], S->kz_arr[k]};
            S->cbuf[idx] = I * (kv[d1] * u_in[d2][idx] - kv[d2] * u_in[d1][idx]);
        }
        fftw_execute_dft_c2r(S->plan_c2r, (fftw_complex *)S->cbuf, S->rw[d]);

        #pragma omp parallel for schedule(static)
        for (size_t idx = 0; idx < Nc; idx++) {
            if (!S->mask[idx]) { S->cbuf[idx] = 0.0; continue; }
            int i = (int)(idx / ((size_t)Ny * Nzc));
            int j = (int)((idx / Nzc) % Ny);
            int k = (int)(idx % Nzc);
            double kv[3] = {S->kx_arr[i], S->ky_arr[j], S->kz_arr[k]};
            S->cbuf[idx] = I * (kv[d1] * b_in[d2][idx] - kv[d2] * b_in[d1][idx]);
        }
        fftw_execute_dft_c2r(S->plan_c2r, (fftw_complex *)S->cbuf, S->rj[d]);
    }

    if (umax_out && bmax_out) {
        double um = 0, bm = 0;
        #pragma omp parallel for reduction(max:um,bm) schedule(static)
        for (size_t m = 0; m < Nr; m++) {
            double u = fabs(S->ru[0][m]) + fabs(S->ru[1][m]) + fabs(S->ru[2][m]);
            double b = fabs(S->rb[0][m]) + fabs(S->rb[1][m]) + fabs(S->rb[2][m]);
            if (u > um) um = u;
            if (b > bm) bm = b;
        }
        *umax_out = um; *bmax_out = bm;
    }

    /* 2. Real-space products:
     *   F_u = u x omega + j x b
     *   E_nl = (u - di * j) x b */
    #pragma omp parallel for schedule(static)
    for (size_t m = 0; m < Nr; m++) {
        double ux = S->ru[0][m], uy = S->ru[1][m], uz = S->ru[2][m];
        double bx = S->rb[0][m], by = S->rb[1][m], bz = S->rb[2][m];
        double wx = S->rw[0][m], wy = S->rw[1][m], wz = S->rw[2][m];
        double jx = S->rj[0][m], jy = S->rj[1][m], jz = S->rj[2][m];
        double vex = ux - di * jx, vey = uy - di * jy, vez = uz - di * jz;

        S->rfu[0][m] = (uy*wz - uz*wy) + (jy*bz - jz*by);
        S->rfu[1][m] = (uz*wx - ux*wz) + (jz*bx - jx*bz);
        S->rfu[2][m] = (ux*wy - uy*wx) + (jx*by - jy*bx);

        S->rfe[0][m] = vey*bz - vez*by;
        S->rfe[1][m] = vez*bx - vex*bz;
        S->rfe[2][m] = vex*by - vey*bx;
    }

    /* 3. Back to Fourier space, Leray project F_u, take curl of E_nl */
    double invN = 1.0 / (double)Nr;
    for (int d = 0; d < 3; d++) {
        fftw_execute_dft_r2c(S->plan_r2c, S->rfu[d], (fftw_complex *)Nu[d]);
        fftw_execute_dft_r2c(S->plan_r2c, S->rfe[d], (fftw_complex *)Nb[d]);
    }
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) {
            Nu[0][idx]=Nu[1][idx]=Nu[2][idx]=0.0;
            Nb[0][idx]=Nb[1][idx]=Nb[2][idx]=0.0;
            continue;
        }
        int i = (int)(idx / ((size_t)Ny * Nzc));
        int j = (int)((idx / Nzc) % Ny);
        int k = (int)(idx % Nzc);
        double kx = S->kx_arr[i], ky = S->ky_arr[j], kz = S->kz_arr[k];
        double k2 = kx*kx + ky*ky + kz*kz;

        cplx fx = Nu[0][idx] * invN, fy = Nu[1][idx] * invN, fz = Nu[2][idx] * invN;
        cplx kdf = (kx*fx + ky*fy + kz*fz) / k2;
        Nu[0][idx] = fx - kx * kdf;
        Nu[1][idx] = fy - ky * kdf;
        Nu[2][idx] = fz - kz * kdf;

        cplx ex = Nb[0][idx] * invN, ey = Nb[1][idx] * invN, ez = Nb[2][idx] * invN;
        Nb[0][idx] = I * (ky*ez - kz*ey);
        Nb[1][idx] = I * (kz*ex - kx*ez);
        Nb[2][idx] = I * (kx*ey - ky*ex);
    }

    /* 4. Optional exact-injection negative-damping forcing on 1 <= kp <= 2, kz = 1
     *    Injects energy into -z (z^+ = u + b) at rate eps_p and +z (z^- = u - b) at rate eps_m */
    if (add_forcing && S->P.force_mode == 1) {
        double Ef_p = 0.0, Ef_m = 0.0;
        for (int i = 0; i < Nx; i++) {
            double kx = S->kx_arr[i]; if (fabs(kx) > 2.0) continue;
            for (int j = 0; j < Ny; j++) {
                double ky = S->ky_arr[j];
                double kp2 = kx*kx + ky*ky;
                if (kp2 < 0.5 || kp2 > 4.1) continue;
                size_t idx = ((size_t)i * Ny + j) * Nzc + 1; /* kz = 1 */
                if (!S->mask[idx]) continue;
                double w = 2.0;
                for (int d = 0; d < 3; d++) {
                    cplx zp = u_in[d][idx] + b_in[d][idx];
                    cplx zm = u_in[d][idx] - b_in[d][idx];
                    Ef_p += 0.25 * w * (creal(zp)*creal(zp) + cimag(zp)*cimag(zp));
                    Ef_m += 0.25 * w * (creal(zm)*creal(zm) + cimag(zm)*cimag(zm));
                }
            }
        }
        double eps_p = 0.5 * (1.0 + S->P.sigma_eps) * S->P.eps_in;
        double eps_m = 0.5 * (1.0 - S->P.sigma_eps) * S->P.eps_in;
        double gp = (Ef_p > 1e-30) ? (0.5 * eps_p / Ef_p) : 0.0;
        double gm = (Ef_m > 1e-30) ? (0.5 * eps_m / Ef_m) : 0.0;
        for (int i = 0; i < Nx; i++) {
            double kx = S->kx_arr[i]; if (fabs(kx) > 2.0) continue;
            for (int j = 0; j < Ny; j++) {
                double ky = S->ky_arr[j];
                double kp2 = kx*kx + ky*ky;
                if (kp2 < 0.5 || kp2 > 4.1) continue;
                size_t idx = ((size_t)i * Ny + j) * Nzc + 1;
                if (!S->mask[idx]) continue;
                for (int d = 0; d < 3; d++) {
                    cplx zp = u_in[d][idx] + b_in[d][idx];
                    cplx zm = u_in[d][idx] - b_in[d][idx];
                    cplx fp = gp * zp, fm = gm * zm;
                    Nu[d][idx] += 0.5 * (fp + fm);
                    Nb[d][idx] += 0.5 * (fp - fm);
                }
            }
        }
    }
}

/* Exact Integrating-Factor RK4 step for 3D Hall-MHD */
static void step_hall_ifrk4(HallSolver *S, double dt, double *umax_out, double *bmax_out) {
    int Ny = S->P.Ny, Nzc = S->P.Nzc;
    size_t Nc = S->P.Ncplx;
    double di = S->P.di;

    compute_hall_rhs(S, S->u, S->b, S->k1u, S->k1b, 1, umax_out, bmax_out);

    /* Stage 1: ut = E_{1/2}(u + dt/2 * k1) */
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) continue;
        int i = (int)(idx / ((size_t)Ny * Nzc)), j = (int)((idx / Nzc) % Ny), k = (int)(idx % Nzc);
        double kx = S->kx_arr[i], ky = S->ky_arr[j], kz = S->kz_arr[k];
        double diss = get_diss(S, kx, ky, kz);
        cplx ui[3], bi[3], uo[3], bo[3];
        for (int d = 0; d < 3; d++) {
            ui[d] = S->u[d][idx] + 0.5 * dt * S->k1u[d][idx];
            bi[d] = S->b[d][idx] + 0.5 * dt * S->k1b[d][idx];
        }
        apply_linear_prop(kx, ky, kz, di, diss, 0.5 * dt, ui, bi, uo, bo);
        for (int d = 0; d < 3; d++) { S->ut[d][idx] = uo[d]; S->bt[d][idx] = bo[d]; }
    }
    compute_hall_rhs(S, S->ut, S->bt, S->k2u, S->k2b, 1, NULL, NULL);

    /* Stage 2: ut = E_{1/2} u + dt/2 * k2 */
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) continue;
        int i = (int)(idx / ((size_t)Ny * Nzc)), j = (int)((idx / Nzc) % Ny), k = (int)(idx % Nzc);
        double kx = S->kx_arr[i], ky = S->ky_arr[j], kz = S->kz_arr[k];
        double diss = get_diss(S, kx, ky, kz);
        cplx ui[3], bi[3], uo[3], bo[3];
        for (int d = 0; d < 3; d++) { ui[d] = S->u[d][idx]; bi[d] = S->b[d][idx]; }
        apply_linear_prop(kx, ky, kz, di, diss, 0.5 * dt, ui, bi, uo, bo);
        for (int d = 0; d < 3; d++) {
            S->ut[d][idx] = uo[d] + 0.5 * dt * S->k2u[d][idx];
            S->bt[d][idx] = bo[d] + 0.5 * dt * S->k2b[d][idx];
        }
    }
    compute_hall_rhs(S, S->ut, S->bt, S->k3u, S->k3b, 1, NULL, NULL);

    /* Stage 3: ut = E_1 u + dt * E_{1/2} k3 */
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) continue;
        int i = (int)(idx / ((size_t)Ny * Nzc)), j = (int)((idx / Nzc) % Ny), k = (int)(idx % Nzc);
        double kx = S->kx_arr[i], ky = S->ky_arr[j], kz = S->kz_arr[k];
        double diss = get_diss(S, kx, ky, kz);
        cplx ui[3], bi[3], uo1[3], bo1[3], k3ui[3], k3bi[3], uo2[3], bo2[3];
        for (int d = 0; d < 3; d++) {
            ui[d] = S->u[d][idx]; bi[d] = S->b[d][idx];
            k3ui[d] = S->k3u[d][idx]; k3bi[d] = S->k3b[d][idx];
        }
        apply_linear_prop(kx, ky, kz, di, diss, dt, ui, bi, uo1, bo1);
        apply_linear_prop(kx, ky, kz, di, diss, 0.5 * dt, k3ui, k3bi, uo2, bo2);
        for (int d = 0; d < 3; d++) {
            S->ut[d][idx] = uo1[d] + dt * uo2[d];
            S->bt[d][idx] = bo1[d] + dt * bo2[d];
        }
    }
    compute_hall_rhs(S, S->ut, S->bt, S->k4u, S->k4b, 1, NULL, NULL);

    /* Combine: u^{n+1} = E_1(u + dt/6 k1) + dt/3 E_{1/2}(k2 + k3) + dt/6 k4 */
    double c6 = dt / 6.0;
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) continue;
        int i = (int)(idx / ((size_t)Ny * Nzc)), j = (int)((idx / Nzc) % Ny), k = (int)(idx % Nzc);
        double kx = S->kx_arr[i], ky = S->ky_arr[j], kz = S->kz_arr[k];
        double diss = get_diss(S, kx, ky, kz);
        cplx ui[3], bi[3], uo1[3], bo1[3], k23u[3], k23b[3], uo2[3], bo2[3];
        for (int d = 0; d < 3; d++) {
            ui[d] = S->u[d][idx] + c6 * S->k1u[d][idx];
            bi[d] = S->b[d][idx] + c6 * S->k1b[d][idx];
            k23u[d] = S->k2u[d][idx] + S->k3u[d][idx];
            k23b[d] = S->k2b[d][idx] + S->k3b[d][idx];
        }
        apply_linear_prop(kx, ky, kz, di, diss, dt, ui, bi, uo1, bo1);
        apply_linear_prop(kx, ky, kz, di, diss, 0.5 * dt, k23u, k23b, uo2, bo2);
        for (int d = 0; d < 3; d++) {
            S->u[d][idx] = uo1[d] + 2.0 * c6 * uo2[d] + c6 * S->k4u[d][idx];
            S->b[d][idx] = bo1[d] + 2.0 * c6 * bo2[d] + c6 * S->k4b[d][idx];
        }
    }
}

static inline double interp_trilin(const double *f, int Nx, int Ny, int Nz, double x, double y, double z) {
    const double inv2pi = 1.0 / (2.0 * M_PI);
    double gx = fmod(x * inv2pi, 1.0); if (gx < 0.0) gx += 1.0; gx *= Nx;
    double gy = fmod(y * inv2pi, 1.0); if (gy < 0.0) gy += 1.0; gy *= Ny;
    double gz = fmod(z * inv2pi, 1.0); if (gz < 0.0) gz += 1.0; gz *= Nz;
    int i0 = (int)gx % Nx, i1 = (i0 + 1) % Nx;
    int j0 = (int)gy % Ny, j1 = (j0 + 1) % Ny;
    int k0 = (int)gz % Nz, k1 = (k0 + 1) % Nz;
    double tx = gx - floor(gx), ty = gy - floor(gy), tz = gz - floor(gz);
    double sx = 1.0 - tx, sy = 1.0 - ty, sz = 1.0 - tz;
    size_t r00 = ((size_t)i0 * Ny + j0) * Nz;
    size_t r01 = ((size_t)i0 * Ny + j1) * Nz;
    size_t r10 = ((size_t)i1 * Ny + j0) * Nz;
    size_t r11 = ((size_t)i1 * Ny + j1) * Nz;
    return sx * (sy * (sz * f[r00 + k0] + tz * f[r00 + k1]) + ty * (sz * f[r01 + k0] + tz * f[r01 + k1]))
         + tx * (sy * (sz * f[r10 + k0] + tz * f[r10 + k1]) + ty * (sz * f[r11 + k0] + tz * f[r11 + k1]));
}

static inline void lagrange4_w(double t, double w[4]) {
    double tm1 = t - 1.0, tm2 = t - 2.0, tp1 = t + 1.0;
    w[0] = -t * tm1 * tm2 / 6.0;
    w[1] =  tp1 * tm1 * tm2 * 0.5;
    w[2] = -tp1 * t * tm2 * 0.5;
    w[3] =  tp1 * t * tm1 / 6.0;
}

static inline double interp_tricubic(const double *f, int Nx, int Ny, int Nz, double x, double y, double z) {
    const double inv2pi = 1.0 / (2.0 * M_PI);
    double gx = fmod(x * inv2pi, 1.0); if (gx < 0.0) gx += 1.0; gx *= Nx;
    double gy = fmod(y * inv2pi, 1.0); if (gy < 0.0) gy += 1.0; gy *= Ny;
    double gz = fmod(z * inv2pi, 1.0); if (gz < 0.0) gz += 1.0; gz *= Nz;
    int i0 = (int)floor(gx), j0 = (int)floor(gy), k0 = (int)floor(gz);
    double wx[4], wy[4], wz[4];
    lagrange4_w(gx - i0, wx);
    lagrange4_w(gy - j0, wy);
    lagrange4_w(gz - k0, wz);
    int ix[4], iy[4], iz[4];
    for (int m = 0; m < 4; m++) {
        ix[m] = (i0 + m - 1 + Nx) % Nx;
        iy[m] = (j0 + m - 1 + Ny) % Ny;
        iz[m] = (k0 + m - 1 + Nz) % Nz;
    }
    double val = 0.0;
    for (int a = 0; a < 4; a++) {
        double sy = 0.0;
        size_t base_x = (size_t)ix[a] * Ny;
        for (int b = 0; b < 4; b++) {
            size_t row = (base_x + iy[b]) * Nz;
            double sz = wz[0]*f[row+iz[0]] + wz[1]*f[row+iz[1]] + wz[2]*f[row+iz[2]] + wz[3]*f[row+iz[3]];
            sy += wy[b] * sz;
        }
        val += wx[a] * sy;
    }
    return val;
}

static inline double interp_field(const double *f, int Nx, int Ny, int Nz, double x, double y, double z, int ord) {
    return (ord == 1) ? interp_trilin(f, Nx, Ny, Nz, x, y, z) : interp_tricubic(f, Nx, Ny, Nz, x, y, z);
}

static inline void eval_Bhat_fl(double * const rb[3], int Nx, int Ny, int Nz,
                                double x, double y, double z, double dir, int ord,
                                double out[3], double *Bmag_out) {
    double bx = interp_field(rb[0], Nx, Ny, Nz, x, y, z, ord);
    double by = interp_field(rb[1], Nx, Ny, Nz, x, y, z, ord);
    double bz = 1.0 + interp_field(rb[2], Nx, Ny, Nz, x, y, z, ord);
    double b = sqrt(bx*bx + by*by + bz*bz);
    double bs = (b > 1e-6) ? b : 1e-6;
    out[0] = dir * bx / bs;
    out[1] = dir * by / bs;
    out[2] = dir * bz / bs;
    if (Bmag_out) *Bmag_out = bs;
}

static inline void rk4_step_Bhat_fl(double * const rb[3], int Nx, int Ny, int Nz,
                                    double *x, double *y, double *z, double ds, double dir, int ord) {
    double k1[3], k2[3], k3[3], k4[3];
    eval_Bhat_fl(rb, Nx, Ny, Nz, *x, *y, *z, dir, ord, k1, NULL);
    eval_Bhat_fl(rb, Nx, Ny, Nz, *x + 0.5*ds*k1[0], *y + 0.5*ds*k1[1], *z + 0.5*ds*k1[2], dir, ord, k2, NULL);
    eval_Bhat_fl(rb, Nx, Ny, Nz, *x + 0.5*ds*k2[0], *y + 0.5*ds*k2[1], *z + 0.5*ds*k2[2], dir, ord, k3, NULL);
    eval_Bhat_fl(rb, Nx, Ny, Nz, *x + ds*k3[0],     *y + ds*k3[1],     *z + ds*k3[2],     dir, ord, k4, NULL);
    *x += (ds / 6.0) * (k1[0] + 2.0*k2[0] + 2.0*k3[0] + k4[0]);
    *y += (ds / 6.0) * (k1[1] + 2.0*k2[1] + 2.0*k3[1] + k4[1]);
    *z += (ds / 6.0) * (k1[2] + 2.0*k2[2] + 2.0*k3[2] + k4[2]);
}

static void upsample_c2r_hall(const cplx *in, const unsigned char *mask,
                              int Nx, int Ny, int Nz, int Ux, int Uy, int Uz,
                              fftw_plan plan_up, cplx *cbuf_up, double *out_up) {
    int Nzc = Nz / 2 + 1, Uzc = Uz / 2 + 1;
    size_t Uc = (size_t)Ux * Uy * Uzc;
    memset(cbuf_up, 0, Uc * sizeof(cplx));
    for (int oi = 0; oi < Nx; oi++) {
        int kx = (oi <= Nx / 2) ? oi : (oi - Nx);
        int ni = (kx >= 0) ? kx : (Ux + kx);
        for (int oj = 0; oj < Ny; oj++) {
            int ky = (oj <= Ny / 2) ? oj : (oj - Ny);
            int nj = (ky >= 0) ? ky : (Uy + ky);
            for (int ok = 0; ok < Nzc; ok++) {
                size_t oid = ((size_t)oi * Ny + oj) * Nzc + ok;
                if (mask[oid]) {
                    size_t nid = ((size_t)ni * Uy + nj) * Uzc + ok;
                    cbuf_up[nid] = in[oid];
                }
            }
        }
    }
    fftw_execute_dft_c2r(plan_up, (fftw_complex *)cbuf_up, out_up);
}

/*
 * Field-Line-Following Local-k_parallel Spectrum and Flux for 3D Hall-MHD.
 * fl_mode == 2 (default): 3D volume-seeded (N0^3 lattice) symmetric RK4 tracing over [-L_s/2, +L_s/2]
 *   with strictly positive Liouville Jacobian J_s(x0) = |B(x0)| / |B(Phi_s(x0))|,
 *   optional exact Fourier zero-padding (fl_up = 2 -> 2x upsampling) to eliminate high-k interpolation
 *   damping, and full retention of all k_parallel up to Nyquist (Nz/2).
 * fl_mode == 1 (legacy): original 2D z=0 seeding with signed bz0/|B| weight (retained for Table 6c ablation).
 */
static void compute_hall_fieldline(HallSolver *S, cplx * const Nu[3], cplx * const Nb[3],
                                   int Kfl_max, double *E_fl, double *T_fl, double *Pi_fl) {
    int Nx = S->P.Nx, Ny = S->P.Ny, Nz = S->P.Nz;
    size_t Nc = S->P.Ncplx;
    int fl_up = (S->P.fl_up >= 2) ? S->P.fl_up : 1;
    int Ux = fl_up * Nx, Uy = fl_up * Ny, Uz = fl_up * Nz;
    double *fu[3], *fb[3], *fNu[3], *fNb[3];
    cplx *cbuf_up = NULL;
    fftw_plan plan_up = NULL;

    if (fl_up == 1) {
        for (int d = 0; d < 3; d++) {
            #pragma omp parallel for schedule(static)
            for (size_t idx = 0; idx < Nc; idx++) S->cbuf[idx] = S->mask[idx] ? S->u[d][idx] : 0.0;
            fftw_execute_dft_c2r(S->plan_c2r, (fftw_complex *)S->cbuf, S->ru[d]);
            #pragma omp parallel for schedule(static)
            for (size_t idx = 0; idx < Nc; idx++) S->cbuf[idx] = S->mask[idx] ? S->b[d][idx] : 0.0;
            fftw_execute_dft_c2r(S->plan_c2r, (fftw_complex *)S->cbuf, S->rb[d]);
            #pragma omp parallel for schedule(static)
            for (size_t idx = 0; idx < Nc; idx++) S->cbuf[idx] = S->mask[idx] ? Nu[d][idx] : 0.0;
            fftw_execute_dft_c2r(S->plan_c2r, (fftw_complex *)S->cbuf, S->rw[d]);
            #pragma omp parallel for schedule(static)
            for (size_t idx = 0; idx < Nc; idx++) S->cbuf[idx] = S->mask[idx] ? Nb[d][idx] : 0.0;
            fftw_execute_dft_c2r(S->plan_c2r, (fftw_complex *)S->cbuf, S->rj[d]);
            fu[d] = S->ru[d]; fb[d] = S->rb[d]; fNu[d] = S->rw[d]; fNb[d] = S->rj[d];
        }
    } else {
        int Uzc = Uz / 2 + 1;
        size_t Ur = (size_t)Ux * Uy * Uz, Uc = (size_t)Ux * Uy * Uzc;
        cbuf_up = fftw_malloc(Uc * sizeof(cplx));
        for (int d = 0; d < 3; d++) {
            fu[d]  = fftw_malloc(Ur * sizeof(double));
            fb[d]  = fftw_malloc(Ur * sizeof(double));
            fNu[d] = fftw_malloc(Ur * sizeof(double));
            fNb[d] = fftw_malloc(Ur * sizeof(double));
        }
        plan_up = fftw_plan_dft_c2r_3d(Ux, Uy, Uz, (fftw_complex *)cbuf_up, fu[0], FFTW_ESTIMATE);
        for (int d = 0; d < 3; d++) {
            upsample_c2r_hall(S->u[d], S->mask, Nx, Ny, Nz, Ux, Uy, Uz, plan_up, cbuf_up, fu[d]);
            upsample_c2r_hall(S->b[d], S->mask, Nx, Ny, Nz, Ux, Uy, Uz, plan_up, cbuf_up, fb[d]);
            upsample_c2r_hall(Nu[d],   S->mask, Nx, Ny, Nz, Ux, Uy, Uz, plan_up, cbuf_up, fNu[d]);
            upsample_c2r_hall(Nb[d],   S->mask, Nx, Ny, Nz, Ux, Uy, Uz, plan_up, cbuf_up, fNb[d]);
        }
    }

    int M = S->P.fl_M;
    int Ns = M * Nz, Nsc = Ns / 2 + 1, half = Ns / 2;
    double ds = 2.0 * M_PI / (double)Nz;

    double *win = malloc(Ns * sizeof(double));
    double w2sum = 0.0;
    for (int s = 0; s < Ns; s++) {
        double v = 0.5 * (1.0 - cos(2.0 * M_PI * s / (double)Ns));
        win[s] = v; w2sum += v * v;
    }
    double wnorm = sqrt((double)Ns / w2sum);
    for (int s = 0; s < Ns; s++) win[s] *= wnorm;

    fftw_plan_with_nthreads(1);
    double *tmp_in = fftw_malloc(Ns * sizeof(double));
    cplx *tmp_out = fftw_malloc(Nsc * sizeof(cplx));
    fftw_plan p1d = fftw_plan_dft_r2c_1d(Ns, tmp_in, (fftw_complex *)tmp_out, FFTW_ESTIMATE);
    fftw_plan_with_nthreads(omp_get_max_threads());

    double *E_m = calloc(Nsc, sizeof(double));
    double *T_m = calloc(Nsc, sizeof(double));
    double W_sum_tot = 0.0;
    int ord = S->P.fl_ord;
    int use_liouv = S->P.fl_liouv;
    int fl_mode = S->P.fl_mode;
    int nlines = 0;

    if (fl_mode == 2) {
        int N0 = (int)round(cbrt((double)S->P.n_fl));
        if (N0 < 4) N0 = 4;
        nlines = N0 * N0 * N0;

        #pragma omp parallel
        {
            double *arr_f[6], *arr_r[6];
            cplx *hat_f[6], *hat_r[6];
            for (int c = 0; c < 6; c++) {
                arr_f[c] = fftw_malloc(Ns * sizeof(double));
                arr_r[c] = fftw_malloc(Ns * sizeof(double));
                hat_f[c] = fftw_malloc(Nsc * sizeof(cplx));
                hat_r[c] = fftw_malloc(Nsc * sizeof(cplx));
            }
            double *Eloc = calloc(Nsc, sizeof(double));
            double *Tloc = calloc(Nsc, sizeof(double));
            double Wloc = 0.0;

            #pragma omp for schedule(static)
            for (int il = 0; il < nlines; il++) {
                int ix0 = il / (N0 * N0);
                int iy0 = (il / N0) % N0;
                int iz0 = il % N0;
                double x0 = 2.0 * M_PI * (double)ix0 / (double)N0;
                double y0 = 2.0 * M_PI * (double)iy0 / (double)N0;
                double z0 = 2.0 * M_PI * (double)iz0 / (double)N0;
                double b0_vec[3], B0_mag;
                eval_Bhat_fl(fb, Ux, Uy, Uz, x0, y0, z0, 1.0, ord, b0_vec, &B0_mag);

                /* Center point s = half (Hann window peak at undistorted 3D lattice point x0) */
                {
                    double w = win[half];
                    Wloc += w * w;
                    for (int d = 0; d < 3; d++) {
                        arr_f[d][half]   = w * interp_field(fu[d],  Ux, Uy, Uz, x0, y0, z0, ord);
                        arr_f[d+3][half] = w * interp_field(fb[d],  Ux, Uy, Uz, x0, y0, z0, ord);
                        arr_r[d][half]   = w * interp_field(fNu[d], Ux, Uy, Uz, x0, y0, z0, ord);
                        arr_r[d+3][half] = w * interp_field(fNb[d], Ux, Uy, Uz, x0, y0, z0, ord);
                    }
                }
                /* Forward symmetric branch: s = half+1 .. Ns-1 */
                {
                    double x = x0, y = y0, z = z0;
                    for (int s = half + 1; s < Ns; s++) {
                        rk4_step_Bhat_fl(fb, Ux, Uy, Uz, &x, &y, &z, ds, +1.0, ord);
                        double tb[3], Bmag;
                        eval_Bhat_fl(fb, Ux, Uy, Uz, x, y, z, 1.0, ord, tb, &Bmag);
                        double J = use_liouv ? (B0_mag / Bmag) : 1.0;
                        double w = win[s] * sqrt(J);
                        Wloc += win[s] * win[s] * J;
                        for (int d = 0; d < 3; d++) {
                            arr_f[d][s]   = w * interp_field(fu[d],  Ux, Uy, Uz, x, y, z, ord);
                            arr_f[d+3][s] = w * interp_field(fb[d],  Ux, Uy, Uz, x, y, z, ord);
                            arr_r[d][s]   = w * interp_field(fNu[d], Ux, Uy, Uz, x, y, z, ord);
                            arr_r[d+3][s] = w * interp_field(fNb[d], Ux, Uy, Uz, x, y, z, ord);
                        }
                    }
                }
                /* Backward symmetric branch: s = half-1 .. 0 */
                {
                    double x = x0, y = y0, z = z0;
                    for (int s = half - 1; s >= 0; s--) {
                        rk4_step_Bhat_fl(fb, Ux, Uy, Uz, &x, &y, &z, ds, -1.0, ord);
                        double tb[3], Bmag;
                        eval_Bhat_fl(fb, Ux, Uy, Uz, x, y, z, 1.0, ord, tb, &Bmag);
                        double J = use_liouv ? (B0_mag / Bmag) : 1.0;
                        double w = win[s] * sqrt(J);
                        Wloc += win[s] * win[s] * J;
                        for (int d = 0; d < 3; d++) {
                            arr_f[d][s]   = w * interp_field(fu[d],  Ux, Uy, Uz, x, y, z, ord);
                            arr_f[d+3][s] = w * interp_field(fb[d],  Ux, Uy, Uz, x, y, z, ord);
                            arr_r[d][s]   = w * interp_field(fNu[d], Ux, Uy, Uz, x, y, z, ord);
                            arr_r[d+3][s] = w * interp_field(fNb[d], Ux, Uy, Uz, x, y, z, ord);
                        }
                    }
                }
                for (int c = 0; c < 6; c++) {
                    fftw_execute_dft_r2c(p1d, arr_f[c], (fftw_complex *)hat_f[c]);
                    fftw_execute_dft_r2c(p1d, arr_r[c], (fftw_complex *)hat_r[c]);
                }
                double invNs2 = 1.0 / ((double)Ns * (double)Ns);
                for (int m = 0; m < Nsc; m++) {
                    double wt = (m == 0 || m == Ns / 2) ? 1.0 : 2.0;
                    double sc = wt * invNs2;
                    double ee = 0.0, tt = 0.0;
                    for (int c = 0; c < 6; c++) {
                        ee += creal(hat_f[c][m])*creal(hat_f[c][m]) + cimag(hat_f[c][m])*cimag(hat_f[c][m]);
                        tt += creal(hat_f[c][m])*creal(hat_r[c][m]) + cimag(hat_f[c][m])*cimag(hat_r[c][m]);
                    }
                    Eloc[m] += 0.5 * sc * ee;
                    Tloc[m] += sc * tt;
                }
            }
            #pragma omp critical
            {
                W_sum_tot += Wloc;
                for (int m = 0; m < Nsc; m++) {
                    E_m[m] += Eloc[m] / (double)nlines;
                    T_m[m] += Tloc[m] / (double)nlines;
                }
            }
            for (int c = 0; c < 6; c++) {
                fftw_free(arr_f[c]); fftw_free(arr_r[c]); fftw_free(hat_f[c]); fftw_free(hat_r[c]);
            }
            free(Eloc); free(Tloc);
        }
    } else {
        /* Legacy 2D z=0 seeding mode retained only for Table 6c ablation against the original method */
        int grid_fl = (int)round(sqrt((double)S->P.n_fl));
        if (grid_fl < 4) grid_fl = 4;
        nlines = grid_fl * grid_fl;

        #pragma omp parallel
        {
            double *arr_f[6], *arr_r[6];
            cplx *hat_f[6], *hat_r[6];
            for (int c = 0; c < 6; c++) {
                arr_f[c] = fftw_malloc(Ns * sizeof(double));
                arr_r[c] = fftw_malloc(Ns * sizeof(double));
                hat_f[c] = fftw_malloc(Nsc * sizeof(cplx));
                hat_r[c] = fftw_malloc(Nsc * sizeof(cplx));
            }
            double *Eloc = calloc(Nsc, sizeof(double));
            double *Tloc = calloc(Nsc, sizeof(double));
            double Wloc = 0.0;

            #pragma omp for schedule(static)
            for (int il = 0; il < nlines; il++) {
                int ix0 = il / grid_fl, iy0 = il % grid_fl;
                double x = 2.0 * M_PI * (ix0 + 0.5) / (double)grid_fl;
                double y = 2.0 * M_PI * (iy0 + 0.5) / (double)grid_fl;
                double z = 0.0;
                double bz0 = 1.0 + interp_field(fb[2], Ux, Uy, Uz, x, y, z, ord);
                double sgn_line = (use_liouv && bz0 < 0.0) ? -1.0 : 1.0;
                double abzb0 = fabs(bz0);
                for (int s = 0; s < Ns; s++) {
                    double bx1 = interp_field(fb[0], Ux, Uy, Uz, x, y, z, ord);
                    double by1 = interp_field(fb[1], Ux, Uy, Uz, x, y, z, ord);
                    double bz1 = 1.0 + interp_field(fb[2], Ux, Uy, Uz, x, y, z, ord);
                    double b1 = sqrt(bx1*bx1 + by1*by1 + bz1*bz1);
                    double b1_safe = (b1 > 0.05) ? b1 : 0.05;
                    double w_meas = use_liouv ? (abzb0 / b1_safe) : 1.0;
                    Wloc += sgn_line * win[s] * win[s] * w_meas;
                    double w = win[s] * sqrt(w_meas);
                    for (int d = 0; d < 3; d++) {
                        arr_f[d][s]   = w * interp_field(fu[d],  Ux, Uy, Uz, x, y, z, ord);
                        arr_f[d+3][s] = w * interp_field(fb[d],  Ux, Uy, Uz, x, y, z, ord);
                        arr_r[d][s]   = w * interp_field(fNu[d], Ux, Uy, Uz, x, y, z, ord);
                        arr_r[d+3][s] = w * interp_field(fNb[d], Ux, Uy, Uz, x, y, z, ord);
                    }
                    double xm = x + 0.5 * ds * bx1 / b1_safe, ym = y + 0.5 * ds * by1 / b1_safe, zm = z + 0.5 * ds * bz1 / b1_safe;
                    double bx2 = interp_field(fb[0], Ux, Uy, Uz, xm, ym, zm, ord);
                    double by2 = interp_field(fb[1], Ux, Uy, Uz, xm, ym, zm, ord);
                    double bz2 = 1.0 + interp_field(fb[2], Ux, Uy, Uz, xm, ym, zm, ord);
                    double b2 = sqrt(bx2*bx2 + by2*by2 + bz2*bz2);
                    double b2_safe = (b2 > 0.05) ? b2 : 0.05;
                    x += ds * bx2 / b2_safe; y += ds * by2 / b2_safe; z += ds * bz2 / b2_safe;
                }
                for (int c = 0; c < 6; c++) {
                    fftw_execute_dft_r2c(p1d, arr_f[c], (fftw_complex *)hat_f[c]);
                    fftw_execute_dft_r2c(p1d, arr_r[c], (fftw_complex *)hat_r[c]);
                }
                double invNs2 = 1.0 / ((double)Ns * (double)Ns);
                for (int m = 0; m < Nsc; m++) {
                    double wt = (m == 0 || m == Ns / 2) ? 1.0 : 2.0;
                    double sc = sgn_line * wt * invNs2;
                    double ee = 0.0, tt = 0.0;
                    for (int c = 0; c < 6; c++) {
                        ee += creal(hat_f[c][m])*creal(hat_f[c][m]) + cimag(hat_f[c][m])*cimag(hat_f[c][m]);
                        tt += creal(hat_f[c][m])*creal(hat_r[c][m]) + cimag(hat_f[c][m])*cimag(hat_r[c][m]);
                    }
                    Eloc[m] += 0.5 * sc * ee;
                    Tloc[m] += sc * tt;
                }
            }
            #pragma omp critical
            {
                W_sum_tot += Wloc;
                for (int m = 0; m < Nsc; m++) {
                    E_m[m] += Eloc[m] / (double)nlines;
                    T_m[m] += Tloc[m] / (double)nlines;
                }
            }
            for (int c = 0; c < 6; c++) {
                fftw_free(arr_f[c]); fftw_free(arr_r[c]); fftw_free(hat_f[c]); fftw_free(hat_r[c]);
            }
            free(Eloc); free(Tloc);
        }
    }

    double W_norm = W_sum_tot / ((double)nlines * (double)Ns);
    if (fabs(W_norm) > 1e-12) {
        for (int m = 0; m < Nsc; m++) { E_m[m] /= W_norm; T_m[m] /= W_norm; }
    }

    for (int k = 0; k <= Kfl_max; k++) E_fl[k] = T_fl[k] = Pi_fl[k] = 0.0;
    for (int m = 0; m < Nsc; m++) {
        int K = (int)floor((double)m / (double)M + 0.5);
        if (K > Kfl_max) K = Kfl_max;
        E_fl[K] += E_m[m]; T_fl[K] += T_m[m];
    }
    double rcum = 0.0;
    for (int k = Kfl_max; k >= 0; k--) { Pi_fl[k] = rcum; rcum += T_fl[k]; }

    fftw_destroy_plan(p1d); fftw_free(tmp_in); fftw_free(tmp_out);
    free(win); free(E_m); free(T_m);
    if (fl_up > 1) {
        fftw_destroy_plan(plan_up);
        fftw_free(cbuf_up);
        for (int d = 0; d < 3; d++) {
            fftw_free(fu[d]); fftw_free(fb[d]); fftw_free(fNu[d]); fftw_free(fNb[d]);
        }
    }
}

/* =========================================================================
 * Exact Closed k_parallel Field-Line Energy Budget (AVX2-friendly AoS):
 *   d/dt E_FL(k_par) = T_FL^quad(k_par) + T_FL^lin(k_par) + T_FL^geom(k_par)
 *                      + F_FL(k_par) - D_FL(k_par)
 * Includes linear guide-field (d/dz) terms L and time dependence of field lines
 * via contiguous trapezoidal telescoping:
 *   Delta E_n = Delta E_n^Eul + Delta E_n^geom
 *   Delta E_n^geom = 0.5 * [(E[q_{n-1}, B_n] - E[q_{n-1}, B_{n-1}])
 *                         + (E[q_n,     B_n] - E[q_n,     B_{n-1}])]
 *   Delta E_n^Eul  = 0.5 * [(E[q_n, B_{n-1}] - E[q_{n-1}, B_{n-1}])
 *                         + (E[q_n, B_n]     - E[q_{n-1}, B_n])]
 * ========================================================================= */
typedef struct {
    int ix[4], iy[4], iz[4];
    double wx[4], wy[4], wz[4];
} FlStencil;

static inline void fl_make_stencil(int Ux, int Uy, int Uz, double x, double y, double z, FlStencil *st) {
    const double inv2pi = 1.0 / (2.0 * M_PI);
    double gx = fmod(x * inv2pi, 1.0); if (gx < 0.0) gx += 1.0; gx *= Ux;
    double gy = fmod(y * inv2pi, 1.0); if (gy < 0.0) gy += 1.0; gy *= Uy;
    double gz = fmod(z * inv2pi, 1.0); if (gz < 0.0) gz += 1.0; gz *= Uz;
    int i0 = (int)floor(gx), j0 = (int)floor(gy), k0 = (int)floor(gz);
    lagrange4_w(gx - i0, st->wx);
    lagrange4_w(gy - j0, st->wy);
    lagrange4_w(gz - k0, st->wz);
    for (int m = 0; m < 4; m++) {
        st->ix[m] = (i0 + m - 1 + Ux) % Ux;
        st->iy[m] = (j0 + m - 1 + Uy) % Uy;
        st->iz[m] = (k0 + m - 1 + Uz) % Uz;
    }
}

static inline void fl_eval_aos3(const double *A, int Uy, int Uz, const FlStencil *st, double out[3]) {
    out[0] = out[1] = out[2] = 0.0;
    double wz0 = st->wz[0], wz1 = st->wz[1], wz2 = st->wz[2], wz3 = st->wz[3];
    int iz0 = st->iz[0], iz1 = st->iz[1], iz2 = st->iz[2], iz3 = st->iz[3];
    for (int a = 0; a < 4; a++) {
        double wxa = st->wx[a];
        size_t bx = (size_t)st->ix[a] * Uy;
        for (int b = 0; b < 4; b++) {
            double wab = wxa * st->wy[b];
            size_t row = (bx + st->iy[b]) * Uz;
            const double *p0 = A + (row + iz0) * 3;
            const double *p1 = A + (row + iz1) * 3;
            const double *p2 = A + (row + iz2) * 3;
            const double *p3 = A + (row + iz3) * 3;
            double w0 = wab*wz0, w1 = wab*wz1, w2 = wab*wz2, w3 = wab*wz3;
            out[0] += w0*p0[0] + w1*p1[0] + w2*p2[0] + w3*p3[0];
            out[1] += w0*p0[1] + w1*p1[1] + w2*p2[1] + w3*p3[1];
            out[2] += w0*p0[2] + w1*p1[2] + w2*p2[2] + w3*p3[2];
        }
    }
}

static inline void fl_eval_aos6(const double *A, int Uy, int Uz, const FlStencil *st, double out[6]) {
    for (int c = 0; c < 6; c++) out[c] = 0.0;
    double wz0 = st->wz[0], wz1 = st->wz[1], wz2 = st->wz[2], wz3 = st->wz[3];
    int iz0 = st->iz[0], iz1 = st->iz[1], iz2 = st->iz[2], iz3 = st->iz[3];
    for (int a = 0; a < 4; a++) {
        double wxa = st->wx[a];
        size_t bx = (size_t)st->ix[a] * Uy;
        for (int b = 0; b < 4; b++) {
            double wab = wxa * st->wy[b];
            size_t row = (bx + st->iy[b]) * Uz;
            const double *p0 = A + (row + iz0) * 6;
            const double *p1 = A + (row + iz1) * 6;
            const double *p2 = A + (row + iz2) * 6;
            const double *p3 = A + (row + iz3) * 6;
            double w0 = wab*wz0, w1 = wab*wz1, w2 = wab*wz2, w3 = wab*wz3;
            for (int c = 0; c < 6; c++) out[c] += w0*p0[c] + w1*p1[c] + w2*p2[c] + w3*p3[c];
        }
    }
}

static inline void fl_eval_aos24(const double *A, int Uy, int Uz, const FlStencil *st, double out[24]) {
    for (int c = 0; c < 24; c++) out[c] = 0.0;
    double wz0 = st->wz[0], wz1 = st->wz[1], wz2 = st->wz[2], wz3 = st->wz[3];
    int iz0 = st->iz[0], iz1 = st->iz[1], iz2 = st->iz[2], iz3 = st->iz[3];
    for (int a = 0; a < 4; a++) {
        double wxa = st->wx[a];
        size_t bx = (size_t)st->ix[a] * Uy;
        for (int b = 0; b < 4; b++) {
            double wab = wxa * st->wy[b];
            size_t row = (bx + st->iy[b]) * Uz;
            const double *p0 = A + (row + iz0) * 24;
            const double *p1 = A + (row + iz1) * 24;
            const double *p2 = A + (row + iz2) * 24;
            const double *p3 = A + (row + iz3) * 24;
            double w0 = wab*wz0, w1 = wab*wz1, w2 = wab*wz2, w3 = wab*wz3;
            for (int c = 0; c < 24; c++) out[c] += w0*p0[c] + w1*p1[c] + w2*p2[c] + w3*p3[c];
        }
    }
}

static inline void fl_eval_Bhat_aos(const double *B_aos, int Ux, int Uy, int Uz,
                                    double x, double y, double z, double dir,
                                    double out[3], double *Bmag_out) {
    FlStencil st;
    fl_make_stencil(Ux, Uy, Uz, x, y, z, &st);
    double bv[3];
    fl_eval_aos3(B_aos, Uy, Uz, &st, bv);
    double b = sqrt(bv[0]*bv[0] + bv[1]*bv[1] + bv[2]*bv[2]);
    double bs = (b > 1e-6) ? b : 1e-6;
    double inv = dir / bs;
    out[0] = bv[0] * inv; out[1] = bv[1] * inv; out[2] = bv[2] * inv;
    if (Bmag_out) *Bmag_out = bs;
}

static inline void fl_rk4_step_aos(const double *B_aos, int Ux, int Uy, int Uz,
                                   double *x, double *y, double *z, double ds, double dir,
                                   const double k1_in[3], double bhat_end_out[3], double *Bmag_end_out) {
    double k2[3], k3[3], k4[3];
    fl_eval_Bhat_aos(B_aos, Ux, Uy, Uz, *x + 0.5*ds*k1_in[0], *y + 0.5*ds*k1_in[1], *z + 0.5*ds*k1_in[2], dir, k2, NULL);
    fl_eval_Bhat_aos(B_aos, Ux, Uy, Uz, *x + 0.5*ds*k2[0],    *y + 0.5*ds*k2[1],    *z + 0.5*ds*k2[2],    dir, k3, NULL);
    fl_eval_Bhat_aos(B_aos, Ux, Uy, Uz, *x + ds*k3[0],        *y + ds*k3[1],        *z + ds*k3[2],        dir, k4, NULL);
    *x += (ds / 6.0) * (k1_in[0] + 2.0*k2[0] + 2.0*k3[0] + k4[0]);
    *y += (ds / 6.0) * (k1_in[1] + 2.0*k2[1] + 2.0*k3[1] + k4[1]);
    *z += (ds / 6.0) * (k1_in[2] + 2.0*k2[2] + 2.0*k3[2] + k4[2]);
    fl_eval_Bhat_aos(B_aos, Ux, Uy, Uz, *x, *y, *z, dir, bhat_end_out, Bmag_end_out);
}

typedef struct {
    int N0, M, fl_up, Ux, Uy, Uz, Ns, Nsc, Kfl_max, nlines;
    size_t Ur, Uc;
    double *win;
    fftw_plan plan_up, p1d;
    cplx *cbuf_up;
    double *rtmp_up, *tmp_in;
    cplx *tmp_out;
    double *B_aos, *Q_cur_aos, *Q_prev_aos, *R_aos;
    float *tx_prev, *ty_prev, *tz_prev, *tj_prev;
    float *tx_cur,  *ty_cur,  *tz_cur,  *tj_cur;
    double W_prev, W_cur;
    int has_prev, nblocks;
    double T_span;
    double *E_start, *E_prev, *E_cur;
    double *Tq_prev, *Tl_prev, *F_prev, *D_prev;
    double *E_int, *Tq_int, *Tl_int, *Tg_int, *F_int, *D_int, *Eul_int;
    cplx *Lu[3], *Lb[3], *Fu[3], *Fb[3], *Du[3], *Db[3];
} HallFlBudget;

static void init_hall_flbudget(HallFlBudget *B, const HallSolver *S, int Kfl_max) {
    memset(B, 0, sizeof(*B));
    B->N0 = (int)round(cbrt((double)S->P.n_fl));
    if (B->N0 < 4) B->N0 = 4;
    B->nlines = B->N0 * B->N0 * B->N0;
    B->M = S->P.fl_M;
    B->fl_up = (S->P.fl_up >= 2) ? S->P.fl_up : 1;
    B->Ux = B->fl_up * S->P.Nx; B->Uy = B->fl_up * S->P.Ny; B->Uz = B->fl_up * S->P.Nz;
    B->Ns = B->M * S->P.Nz; B->Nsc = B->Ns / 2 + 1;
    B->Kfl_max = Kfl_max;
    int Uzc = B->Uz / 2 + 1;
    B->Ur = (size_t)B->Ux * B->Uy * B->Uz;
    B->Uc = (size_t)B->Ux * B->Uy * Uzc;

    B->win = malloc(B->Ns * sizeof(double));
    double w2s = 0.0;
    for (int s = 0; s < B->Ns; s++) {
        double v = 0.5 * (1.0 - cos(2.0 * M_PI * s / (double)B->Ns));
        B->win[s] = v; w2s += v * v;
    }
    double wn = sqrt((double)B->Ns / w2s);
    for (int s = 0; s < B->Ns; s++) B->win[s] *= wn;

    B->cbuf_up = fftw_malloc(B->Uc * sizeof(cplx));
    B->rtmp_up = fftw_malloc(B->Ur * sizeof(double));
    B->plan_up = fftw_plan_dft_c2r_3d(B->Ux, B->Uy, B->Uz, (fftw_complex *)B->cbuf_up, B->rtmp_up, FFTW_ESTIMATE);
    fftw_plan_with_nthreads(1);
    B->tmp_in = fftw_malloc(B->Ns * sizeof(double));
    B->tmp_out = fftw_malloc(B->Nsc * sizeof(cplx));
    B->p1d = fftw_plan_dft_r2c_1d(B->Ns, B->tmp_in, (fftw_complex *)B->tmp_out, FFTW_ESTIMATE);
    fftw_plan_with_nthreads(omp_get_max_threads());

    B->B_aos      = malloc(B->Ur * 3  * sizeof(double));
    B->Q_cur_aos  = malloc(B->Ur * 6  * sizeof(double));
    B->Q_prev_aos = malloc(B->Ur * 6  * sizeof(double));
    B->R_aos      = malloc(B->Ur * 24 * sizeof(double));

    size_t ntraj = (size_t)B->nlines * B->Ns;
    B->tx_prev = malloc(ntraj * sizeof(float)); B->ty_prev = malloc(ntraj * sizeof(float));
    B->tz_prev = malloc(ntraj * sizeof(float)); B->tj_prev = malloc(ntraj * sizeof(float));
    B->tx_cur  = malloc(ntraj * sizeof(float)); B->ty_cur  = malloc(ntraj * sizeof(float));
    B->tz_cur  = malloc(ntraj * sizeof(float)); B->tj_cur  = malloc(ntraj * sizeof(float));

    int K1 = Kfl_max + 1;
    B->E_start = calloc(K1, sizeof(double)); B->E_prev = calloc(K1, sizeof(double)); B->E_cur = calloc(K1, sizeof(double));
    B->Tq_prev = calloc(K1, sizeof(double)); B->Tl_prev = calloc(K1, sizeof(double));
    B->F_prev  = calloc(K1, sizeof(double)); B->D_prev  = calloc(K1, sizeof(double));
    B->E_int   = calloc(K1, sizeof(double)); B->Tq_int  = calloc(K1, sizeof(double)); B->Tl_int = calloc(K1, sizeof(double));
    B->Tg_int  = calloc(K1, sizeof(double)); B->F_int   = calloc(K1, sizeof(double)); B->D_int  = calloc(K1, sizeof(double));
    B->Eul_int = calloc(K1, sizeof(double));
    for (int d = 0; d < 3; d++) {
        B->Lu[d] = fftw_malloc(S->P.Ncplx * sizeof(cplx)); B->Lb[d] = fftw_malloc(S->P.Ncplx * sizeof(cplx));
        B->Fu[d] = fftw_malloc(S->P.Ncplx * sizeof(cplx)); B->Fb[d] = fftw_malloc(S->P.Ncplx * sizeof(cplx));
        B->Du[d] = fftw_malloc(S->P.Ncplx * sizeof(cplx)); B->Db[d] = fftw_malloc(S->P.Ncplx * sizeof(cplx));
    }
}

static void pack_field_aos(const HallSolver *S, HallFlBudget *B, const cplx *in, double *aos, int stride, int col, double add_const) {
    if (B->fl_up == 1) {
        size_t Nc = S->P.Ncplx;
        #pragma omp parallel for schedule(static)
        for (size_t idx = 0; idx < Nc; idx++) B->cbuf_up[idx] = S->mask[idx] ? in[idx] : 0.0;
        fftw_execute_dft_c2r(B->plan_up, (fftw_complex *)B->cbuf_up, B->rtmp_up);
    } else {
        upsample_c2r_hall(in, S->mask, S->P.Nx, S->P.Ny, S->P.Nz, B->Ux, B->Uy, B->Uz, B->plan_up, B->cbuf_up, B->rtmp_up);
    }
    size_t Ur = B->Ur;
    #pragma omp parallel for schedule(static)
    for (size_t m = 0; m < Ur; m++) aos[m * stride + col] = B->rtmp_up[m] + add_const;
}

static void sample_hall_flbudget(HallSolver *S, HallFlBudget *B, double dT_block) {
    int Nx = S->P.Nx, Ny = S->P.Ny, Nz = S->P.Nz, Nzc = S->P.Nzc;
    size_t Nc = S->P.Ncplx;
    double di = S->P.di;

    /* 1. Compute pure quadratic N = (k1u, k1b) and N+F = (k2u, k2b), plus L, F, D in Fourier space */
    compute_hall_rhs(S, S->u, S->b, S->k1u, S->k1b, 0, NULL, NULL);
    compute_hall_rhs(S, S->u, S->b, S->k2u, S->k2b, 1, NULL, NULL);
    #pragma omp parallel for schedule(static)
    for (size_t idx = 0; idx < Nc; idx++) {
        if (!S->mask[idx]) {
            for (int d = 0; d < 3; d++) B->Lu[d][idx]=B->Lb[d][idx]=B->Fu[d][idx]=B->Fb[d][idx]=B->Du[d][idx]=B->Db[d][idx]=0.0;
            continue;
        }
        int i = (int)(idx / ((size_t)Ny * Nzc)), j = (int)((idx / Nzc) % Ny), k = (int)(idx % Nzc);
        double kx = S->kx_arr[i], ky = S->ky_arr[j], kz = S->kz_arr[k];
        double diss = get_diss(S, kx, ky, kz);
        cplx jk[3] = {
            I * (ky * S->b[2][idx] - kz * S->b[1][idx]),
            I * (kz * S->b[0][idx] - kx * S->b[2][idx]),
            I * (kx * S->b[1][idx] - ky * S->b[0][idx])
        };
        for (int d = 0; d < 3; d++) {
            B->Lu[d][idx] = I * kz * S->b[d][idx];
            B->Lb[d][idx] = I * kz * S->u[d][idx] - I * kz * di * jk[d];
            B->Fu[d][idx] = S->k2u[d][idx] - S->k1u[d][idx];
            B->Fb[d][idx] = S->k2b[d][idx] - S->k1b[d][idx];
            B->Du[d][idx] = diss * S->u[d][idx];
            B->Db[d][idx] = diss * S->b[d][idx];
        }
    }

    /* 2. Upsample and pack AoS buffers */
    for (int d = 0; d < 3; d++) {
        pack_field_aos(S, B, S->u[d],   B->Q_cur_aos, 6, d,     0.0);
        pack_field_aos(S, B, S->b[d],   B->Q_cur_aos, 6, d + 3, 0.0);
        pack_field_aos(S, B, S->b[d],   B->B_aos,     3, d,     (d == 2) ? 1.0 : 0.0);
        pack_field_aos(S, B, S->k1u[d], B->R_aos,    24, d,      0.0);
        pack_field_aos(S, B, S->k1b[d], B->R_aos,    24, d + 3,  0.0);
        pack_field_aos(S, B, B->Lu[d],  B->R_aos,    24, d + 6,  0.0);
        pack_field_aos(S, B, B->Lb[d],  B->R_aos,    24, d + 9,  0.0);
        pack_field_aos(S, B, B->Fu[d],  B->R_aos,    24, d + 12, 0.0);
        pack_field_aos(S, B, B->Fb[d],  B->R_aos,    24, d + 15, 0.0);
        pack_field_aos(S, B, B->Du[d],  B->R_aos,    24, d + 18, 0.0);
        pack_field_aos(S, B, B->Db[d],  B->R_aos,    24, d + 21, 0.0);
    }

    int N0 = B->N0, Ns = B->Ns, Nsc = B->Nsc, half = Ns / 2, nlines = B->nlines;
    int Ux = B->Ux, Uy = B->Uy, Uz = B->Uz, M = B->M, Kfl_max = B->Kfl_max;
    double ds = 2.0 * M_PI / (double)Nz;
    int has_prev = B->has_prev;
    int use_liouv = S->P.fl_liouv;

    double *E_m = calloc(Nsc, sizeof(double)), *E01_m = calloc(Nsc, sizeof(double));
    double *Tq_m = calloc(Nsc, sizeof(double)), *Tl_m = calloc(Nsc, sizeof(double));
    double *F_m = calloc(Nsc, sizeof(double)), *D_m = calloc(Nsc, sizeof(double));
    double W_sum = 0.0;

    /* 3. Single pass: trace B_cur ONCE, save trajectory, project E_cur, E01, Tq, Tl, F, D */
    #pragma omp parallel
    {
        double *arr_q[6], *arr_qp[6], *arr_r[24];
        cplx *hat_q[6], *hat_r[6];
        for (int c = 0; c < 6; c++) {
            arr_q[c] = fftw_malloc(Ns * sizeof(double));
            arr_qp[c] = has_prev ? fftw_malloc(Ns * sizeof(double)) : NULL;
            hat_q[c] = fftw_malloc(Nsc * sizeof(cplx));
            hat_r[c] = fftw_malloc(Nsc * sizeof(cplx));
        }
        for (int c = 0; c < 24; c++) arr_r[c] = fftw_malloc(Ns * sizeof(double));
        double *El = calloc(Nsc, sizeof(double)), *E01l = calloc(Nsc, sizeof(double));
        double *Tql = calloc(Nsc, sizeof(double)), *Tll = calloc(Nsc, sizeof(double));
        double *Fl = calloc(Nsc, sizeof(double)), *Dl = calloc(Nsc, sizeof(double));
        double Wl = 0.0;

        #pragma omp for schedule(static)
        for (int il = 0; il < nlines; il++) {
            int ix0 = il / (N0 * N0), iy0 = (il / N0) % N0, iz0 = il % N0;
            double x0 = 2.0 * M_PI * (double)ix0 / (double)N0;
            double y0 = 2.0 * M_PI * (double)iy0 / (double)N0;
            double z0 = 2.0 * M_PI * (double)iz0 / (double)N0;
            size_t base = (size_t)il * Ns;

            double b0_f[3], b0_b[3], B0_mag;
            fl_eval_Bhat_aos(B->B_aos, Ux, Uy, Uz, x0, y0, z0, +1.0, b0_f, &B0_mag);
            b0_b[0] = -b0_f[0]; b0_b[1] = -b0_f[1]; b0_b[2] = -b0_f[2];

            #define DO_SAMP_AOS(SI, XX, YY, ZZ, SQJ) do { \
                double _w = B->win[SI] * (SQJ); \
                Wl += _w * _w; \
                B->tx_cur[base + (SI)] = (float)(XX); \
                B->ty_cur[base + (SI)] = (float)(YY); \
                B->tz_cur[base + (SI)] = (float)(ZZ); \
                B->tj_cur[base + (SI)] = (float)(SQJ); \
                FlStencil _st; \
                fl_make_stencil(Ux, Uy, Uz, (XX), (YY), (ZZ), &_st); \
                double _qv[6], _rv[24]; \
                fl_eval_aos6(B->Q_cur_aos, Uy, Uz, &_st, _qv); \
                for (int _c = 0; _c < 6; _c++) arr_q[_c][SI] = _w * _qv[_c]; \
                if (has_prev) { \
                    double _qpv[6]; \
                    fl_eval_aos6(B->Q_prev_aos, Uy, Uz, &_st, _qpv); \
                    for (int _c = 0; _c < 6; _c++) arr_qp[_c][SI] = _w * _qpv[_c]; \
                } \
                fl_eval_aos24(B->R_aos, Uy, Uz, &_st, _rv); \
                for (int _c = 0; _c < 24; _c++) arr_r[_c][SI] = _w * _rv[_c]; \
            } while (0)

            DO_SAMP_AOS(half, x0, y0, z0, 1.0);
            {
                double x = x0, y = y0, z = z0, bh[3] = {b0_f[0], b0_f[1], b0_f[2]}, Bmag;
                for (int s = half + 1; s < Ns; s++) {
                    double bh_next[3];
                    fl_rk4_step_aos(B->B_aos, Ux, Uy, Uz, &x, &y, &z, ds, +1.0, bh, bh_next, &Bmag);
                    bh[0] = bh_next[0]; bh[1] = bh_next[1]; bh[2] = bh_next[2];
                    double sqJ = use_liouv ? sqrt(B0_mag / Bmag) : 1.0;
                    DO_SAMP_AOS(s, x, y, z, sqJ);
                }
            }
            {
                double x = x0, y = y0, z = z0, bh[3] = {b0_b[0], b0_b[1], b0_b[2]}, Bmag;
                for (int s = half - 1; s >= 0; s--) {
                    double bh_next[3];
                    fl_rk4_step_aos(B->B_aos, Ux, Uy, Uz, &x, &y, &z, ds, -1.0, bh, bh_next, &Bmag);
                    bh[0] = bh_next[0]; bh[1] = bh_next[1]; bh[2] = bh_next[2];
                    double sqJ = use_liouv ? sqrt(B0_mag / Bmag) : 1.0;
                    DO_SAMP_AOS(s, x, y, z, sqJ);
                }
            }
            #undef DO_SAMP_AOS

            double invNs2 = 1.0 / ((double)Ns * (double)Ns);
            for (int c = 0; c < 6; c++) fftw_execute_dft_r2c(B->p1d, arr_q[c], (fftw_complex *)hat_q[c]);
            for (int m = 0; m < Nsc; m++) {
                double wt = (m == 0 || m == Ns / 2) ? 1.0 : 2.0;
                double sc = 0.5 * wt * invNs2, ee = 0.0;
                for (int c = 0; c < 6; c++)
                    ee += creal(hat_q[c][m])*creal(hat_q[c][m]) + cimag(hat_q[c][m])*cimag(hat_q[c][m]);
                El[m] += sc * ee;
            }
            if (has_prev) {
                for (int c = 0; c < 6; c++) fftw_execute_dft_r2c(B->p1d, arr_qp[c], (fftw_complex *)hat_r[c]);
                for (int m = 0; m < Nsc; m++) {
                    double wt = (m == 0 || m == Ns / 2) ? 1.0 : 2.0;
                    double sc = 0.5 * wt * invNs2, ee = 0.0;
                    for (int c = 0; c < 6; c++)
                        ee += creal(hat_r[c][m])*creal(hat_r[c][m]) + cimag(hat_r[c][m])*cimag(hat_r[c][m]);
                    E01l[m] += sc * ee;
                }
            }
            double *dests[4] = {Tql, Tll, Fl, Dl};
            for (int blk = 0; blk < 4; blk++) {
                for (int c = 0; c < 6; c++) fftw_execute_dft_r2c(B->p1d, arr_r[blk*6 + c], (fftw_complex *)hat_r[c]);
                for (int m = 0; m < Nsc; m++) {
                    double wt = (m == 0 || m == Ns / 2) ? 1.0 : 2.0;
                    double sc = wt * invNs2, tt = 0.0;
                    for (int c = 0; c < 6; c++)
                        tt += creal(hat_q[c][m])*creal(hat_r[c][m]) + cimag(hat_q[c][m])*cimag(hat_r[c][m]);
                    dests[blk][m] += sc * tt;
                }
            }
        }
        #pragma omp critical
        {
            W_sum += Wl;
            for (int m = 0; m < Nsc; m++) {
                E_m[m] += El[m] / nlines;
                if (has_prev) E01_m[m] += E01l[m] / nlines;
                Tq_m[m] += Tql[m] / nlines; Tl_m[m] += Tll[m] / nlines;
                F_m[m]  += Fl[m] / nlines;  D_m[m]  += Dl[m] / nlines;
            }
        }
        for (int c = 0; c < 6; c++) { fftw_free(arr_q[c]); if (arr_qp[c]) fftw_free(arr_qp[c]); fftw_free(hat_q[c]); fftw_free(hat_r[c]); }
        for (int c = 0; c < 24; c++) fftw_free(arr_r[c]);
        free(El); free(E01l); free(Tql); free(Tll); free(Fl); free(Dl);
    }

    B->W_cur = W_sum / ((double)nlines * (double)Ns);
    double invW = 1.0 / B->W_cur;
    double *Tq_c = calloc(Kfl_max + 1, sizeof(double)), *Tl_c = calloc(Kfl_max + 1, sizeof(double));
    double *F_c  = calloc(Kfl_max + 1, sizeof(double)), *D_c  = calloc(Kfl_max + 1, sizeof(double));
    double *E01  = calloc(Kfl_max + 1, sizeof(double));
    for (int k = 0; k <= Kfl_max; k++) B->E_cur[k] = 0.0;
    for (int m = 0; m < Nsc; m++) {
        int K = (int)floor((double)m / (double)M + 0.5);
        if (K > Kfl_max) K = Kfl_max;
        B->E_cur[K] += E_m[m] * invW;
        if (has_prev) E01[K] += E01_m[m] * invW;
        Tq_c[K] += Tq_m[m] * invW; Tl_c[K] += Tl_m[m] * invW;
        F_c[K]  += F_m[m]  * invW; D_c[K]  += D_m[m]  * invW;
    }

    if (!has_prev) {
        memcpy(B->E_start, B->E_cur, (Kfl_max + 1) * sizeof(double));
    } else {
        /* 4. Evaluate E10 = E[q_cur, B_prev] along CACHED trajectory (ZERO RK4 tracing) */
        double *E10_m = calloc(Nsc, sizeof(double));
        #pragma omp parallel
        {
            double *arr_q[6]; cplx *hat_q[6];
            for (int c = 0; c < 6; c++) { arr_q[c] = fftw_malloc(Ns*sizeof(double)); hat_q[c] = fftw_malloc(Nsc*sizeof(cplx)); }
            double *El = calloc(Nsc, sizeof(double));
            #pragma omp for schedule(static)
            for (int il = 0; il < nlines; il++) {
                size_t base = (size_t)il * Ns;
                for (int s = 0; s < Ns; s++) {
                    double _w = B->win[s] * (double)B->tj_prev[base + s];
                    FlStencil _st;
                    fl_make_stencil(Ux, Uy, Uz, (double)B->tx_prev[base+s], (double)B->ty_prev[base+s], (double)B->tz_prev[base+s], &_st);
                    double _qv[6];
                    fl_eval_aos6(B->Q_cur_aos, Uy, Uz, &_st, _qv);
                    for (int c = 0; c < 6; c++) arr_q[c][s] = _w * _qv[c];
                }
                double invNs2 = 1.0 / ((double)Ns * (double)Ns);
                for (int c = 0; c < 6; c++) fftw_execute_dft_r2c(B->p1d, arr_q[c], (fftw_complex *)hat_q[c]);
                for (int m = 0; m < Nsc; m++) {
                    double wt = (m == 0 || m == Ns / 2) ? 1.0 : 2.0;
                    double sc = 0.5 * wt * invNs2, ee = 0.0;
                    for (int c = 0; c < 6; c++)
                        ee += creal(hat_q[c][m])*creal(hat_q[c][m]) + cimag(hat_q[c][m])*cimag(hat_q[c][m]);
                    El[m] += sc * ee;
                }
            }
            #pragma omp critical
            { for (int m = 0; m < Nsc; m++) E10_m[m] += El[m] / nlines; }
            for (int c = 0; c < 6; c++) { fftw_free(arr_q[c]); fftw_free(hat_q[c]); }
            free(El);
        }
        double *E10 = calloc(Kfl_max + 1, sizeof(double));
        double invWp = 1.0 / B->W_prev;
        for (int m = 0; m < Nsc; m++) {
            int K = (int)floor((double)m / (double)M + 0.5);
            if (K > Kfl_max) K = Kfl_max;
            E10[K] += E10_m[m] * invWp;
        }
        for (int k = 0; k <= Kfl_max; k++) {
            B->E_int[k]   += 0.5 * (B->E_prev[k]  + B->E_cur[k]) * dT_block;
            B->Tq_int[k]  += 0.5 * (B->Tq_prev[k] + Tq_c[k])     * dT_block;
            B->Tl_int[k]  += 0.5 * (B->Tl_prev[k] + Tl_c[k])     * dT_block;
            B->F_int[k]   += 0.5 * (B->F_prev[k]  + F_c[k])      * dT_block;
            B->D_int[k]   += 0.5 * (B->D_prev[k]  + D_c[k])      * dT_block;
            B->Eul_int[k] += 0.5 * ((E10[k] - B->E_prev[k]) + (B->E_cur[k] - E01[k]));
            B->Tg_int[k]  += 0.5 * ((E01[k] - B->E_prev[k]) + (B->E_cur[k] - E10[k]));
        }
        B->T_span += dT_block;
        B->nblocks++;
        free(E10_m); free(E10);
    }

    /* Swap cur <-> prev buffers */
    float *tf;
    tf = B->tx_prev; B->tx_prev = B->tx_cur; B->tx_cur = tf;
    tf = B->ty_prev; B->ty_prev = B->ty_cur; B->ty_cur = tf;
    tf = B->tz_prev; B->tz_prev = B->tz_cur; B->tz_cur = tf;
    tf = B->tj_prev; B->tj_prev = B->tj_cur; B->tj_cur = tf;
    double *td = B->Q_prev_aos; B->Q_prev_aos = B->Q_cur_aos; B->Q_cur_aos = td;
    B->W_prev = B->W_cur;
    memcpy(B->E_prev,  B->E_cur, (Kfl_max + 1) * sizeof(double));
    memcpy(B->Tq_prev, Tq_c,     (Kfl_max + 1) * sizeof(double));
    memcpy(B->Tl_prev, Tl_c,     (Kfl_max + 1) * sizeof(double));
    memcpy(B->F_prev,  F_c,      (Kfl_max + 1) * sizeof(double));
    memcpy(B->D_prev,  D_c,      (Kfl_max + 1) * sizeof(double));
    B->has_prev = 1;

    free(E_m); free(E01_m); free(Tq_m); free(Tl_m); free(F_m); free(D_m);
    free(Tq_c); free(Tl_c); free(F_c); free(D_c); free(E01);
}

static void save_state_hall(const HallSolver *S, const char *path) {
    FILE *f = fopen(path, "wb");
    if (!f) { fprintf(stderr, "ERROR opening %s for write\n", path); return; }
    int hdr[3] = {S->P.Nx, S->P.Ny, S->P.Nz};
    fwrite(hdr, sizeof(int), 3, f);
    for (int d = 0; d < 3; d++) fwrite(S->u[d], sizeof(cplx), S->P.Ncplx, f);
    for (int d = 0; d < 3; d++) fwrite(S->b[d], sizeof(cplx), S->P.Ncplx, f);
    fclose(f);
}

static void load_state_hall(HallSolver *S, const char *path) {
    FILE *f = fopen(path, "rb");
    if (!f) { fprintf(stderr, "ERROR opening %s for read\n", path); exit(1); }
    int hdr[3];
    if (fread(hdr, sizeof(int), 3, f) != 3) exit(1);
    int ox = hdr[0], oy = hdr[1], oz = hdr[2], ozc = oz / 2 + 1;
    size_t oNc = (size_t)ox * oy * ozc;
    cplx *ou[3], *ob[3];
    for (int d = 0; d < 3; d++) {
        ou[d] = malloc(oNc * sizeof(cplx)); if (fread(ou[d], sizeof(cplx), oNc, f) != oNc) exit(1);
    }
    for (int d = 0; d < 3; d++) {
        ob[d] = malloc(oNc * sizeof(cplx)); if (fread(ob[d], sizeof(cplx), oNc, f) != oNc) exit(1);
    }
    fclose(f);
    for (int d = 0; d < 3; d++) {
        memset(S->u[d], 0, S->P.Ncplx * sizeof(cplx));
        memset(S->b[d], 0, S->P.Ncplx * sizeof(cplx));
    }
    int Nx = S->P.Nx, Ny = S->P.Ny, Nzc = S->P.Nzc;
    for (int oi = 0; oi < ox; oi++) {
        int kx = (oi <= ox / 2) ? oi : (oi - ox);
        if (abs(kx) >= Nx / 2) continue;
        int ni = (kx >= 0) ? kx : (Nx + kx);
        for (int oj = 0; oj < oy; oj++) {
            int ky = (oj <= oy / 2) ? oj : (oj - oy);
            if (abs(ky) >= Ny / 2) continue;
            int nj = (ky >= 0) ? ky : (Ny + ky);
            for (int ok = 0; ok < ozc; ok++) {
                if (ok >= Nzc) continue;
                size_t oid = ((size_t)oi * oy + oj) * ozc + ok;
                size_t nid = ((size_t)ni * Ny + nj) * Nzc + ok;
                if (S->mask[nid]) {
                    for (int d = 0; d < 3; d++) {
                        S->u[d][nid] = ou[d][oid];
                        S->b[d][nid] = ob[d][oid];
                    }
                }
            }
        }
    }
    project_solenoidal_real(S, S->u);
    project_solenoidal_real(S, S->b);
    for (int d = 0; d < 3; d++) { free(ou[d]); free(ob[d]); }
}

static void init_hall_fields(HallSolver *S) {
    int Nx = S->P.Nx, Ny = S->P.Ny, Nzc = S->P.Nzc;
    unsigned int st = S->P.seed;
    for (int d = 0; d < 3; d++) {
        memset(S->u[d], 0, S->P.Ncplx * sizeof(cplx));
        memset(S->b[d], 0, S->P.Ncplx * sizeof(cplx));
    }

    if (S->P.init_mode == 1) {
        /* Exact linear dispersion check at k=(1,0,3): excites ICW(-z) and Whistler(-z) */
        size_t idx = ((size_t)1 * Ny + 0) * Nzc + 3;
        cplx hp[3], hm[3];
        helical_basis(1.0, 0.0, 3.0, hp, hm);
        double k = sqrt(10.0), kz = 3.0, di = S->P.di;
        double Delta = kz * sqrt(1.0 + 0.25 * k*k * di*di);
        /* Pure ICW(-z): s=+1, lam_p = Delta - a */
        double a = 0.5 * k * kz * di;
        double cp = sqrt(0.5 * (1.0 + a / Delta)), sp = sqrt(0.5 * (1.0 - a / Delta));
        /* Pure Whistler(-z): s=-1, lam_p = Delta + a */
        double cw = sqrt(0.5 * (1.0 - a / Delta)), sw = sqrt(0.5 * (1.0 + a / Delta));
        for (int d = 0; d < 3; d++) {
            S->u[d][idx] = 1e-5 * (cp * hp[d] + cw * hm[d]);
            S->b[d][idx] = 1e-5 * (sp * hp[d] + sw * hm[d]);
        }
    } else if (S->P.init_mode == 2) {
        /* Pure 1D finite-amplitude circularly polarized parallel Alfven/ICW wave (kx=ky=0, kz=2)
         * Exact nonlinear solution of Hall-MHD -> Pi_z = 0 identically! */
        size_t idx = ((size_t)0 * Ny + 0) * Nzc + 2;
        cplx hp[3], hm[3];
        helical_basis(0.0, 0.0, 2.0, hp, hm);
        double k = 2.0, kz = 2.0, di = S->P.di;
        double Delta = kz * sqrt(1.0 + 0.25 * k*k * di*di);
        double a = 0.5 * k * kz * di;
        double cp = sqrt(0.5 * (1.0 + a / Delta)), sp = sqrt(0.5 * (1.0 - a / Delta));
        for (int d = 0; d < 3; d++) {
            S->u[d][idx] = 0.2 * cp * hp[d];
            S->b[d][idx] = 0.2 * sp * hp[d];
        }
    } else {
        /* Turbulent initial condition on 1 <= kp <= 2, 1 <= kz <= 2 */
        double E0p = 0.0, E0m = 0.0;
        for (int i = 0; i < Nx; i++) {
            double kx = S->kx_arr[i]; if (fabs(kx) > 2.0) continue;
            for (int j = 0; j < Ny; j++) {
                double ky = S->ky_arr[j];
                double kp2 = kx*kx + ky*ky;
                if (kp2 < 0.5 || kp2 > 4.1) continue;
                for (int k = 1; k <= 2; k++) {
                    size_t idx = ((size_t)i * Ny + j) * Nzc + k;
                    if (!S->mask[idx]) continue;
                    cplx hp[3], hm[3];
                    helical_basis(kx, ky, (double)k, hp, hm);
                    double p1 = 2.0 * M_PI * urand(&st), p2 = 2.0 * M_PI * urand(&st);
                    double p3 = 2.0 * M_PI * urand(&st), p4 = 2.0 * M_PI * urand(&st);
                    cplx zp1 = cos(p1) + I * sin(p1), zp2 = cos(p2) + I * sin(p2);
                    cplx zm1 = cos(p3) + I * sin(p3), zm2 = cos(p4) + I * sin(p4);
                    for (int d = 0; d < 3; d++) {
                        cplx zp = zp1 * hp[d] + zp2 * hm[d];
                        cplx zm = zm1 * hp[d] + zm2 * hm[d];
                        S->u[d][idx] = 0.5 * (zp + zm);
                        S->b[d][idx] = 0.5 * (zp - zm);
                        E0p += 0.5 * (creal(zp)*creal(zp) + cimag(zp)*cimag(zp));
                        E0m += 0.5 * (creal(zm)*creal(zm) + cimag(zm)*cimag(zm));
                    }
                }
            }
        }
        double Einit = (S->P.E0_init > 0.0) ? S->P.E0_init : 0.24;
        double Etp = 0.5 * Einit * (1.0 + 0.7 * S->P.sigma_eps);
        double Etm = 0.5 * Einit * (1.0 - 0.7 * S->P.sigma_eps);
        if (Etm < 0.04 * Einit) Etm = 0.04 * Einit;
        double sp = (E0p > 0) ? sqrt(Etp / E0p) : 0.0;
        double sm = (E0m > 0) ? sqrt(Etm / E0m) : 0.0;
        for (size_t idx = 0; idx < S->P.Ncplx; idx++) {
            for (int d = 0; d < 3; d++) {
                cplx zp = (S->u[d][idx] + S->b[d][idx]) * sp;
                cplx zm = (S->u[d][idx] - S->b[d][idx]) * sm;
                S->u[d][idx] = 0.5 * (zp + zm);
                S->b[d][idx] = 0.5 * (zp - zm);
            }
        }
    }
    project_solenoidal_real(S, S->u);
    project_solenoidal_real(S, S->b);
}

int main(int argc, char **argv) {
    Params P;
    P.Nx = 64; P.Ny = 64; P.Nz = 64;
    P.di = 0.15;
    P.nu_iso = 1e-7; P.nu_perp = 0.0; P.nu_z = 0.0;
    P.hyper_ord = 3;
    P.eps_in = 0.05; P.sigma_eps = 0.0; P.E0_init = 0.24;
    P.dt = 0.005; P.nsteps = 1000;
    P.diag_every = 100; P.fl_every = 500;
    P.n_fl = 13824; P.fl_M = 4; P.fl_ord = 3; P.fl_liouv = 1; P.fl_mode = 2; P.fl_up = 2; P.fl_budget = 1; P.fl_all = 0; P.kz_di_arg = 0;
    P.k_cut_low = 6.67;
    P.force_mode = 1; P.init_mode = 0;
    P.seed = 42;
    strcpy(P.out_prefix, "hall");
    P.load_path[0] = '\0'; P.save_path[0] = '\0';

    for (int a = 1; a < argc; a++) {
        if (!strcmp(argv[a], "-N") && a + 1 < argc) { P.Nx = P.Ny = P.Nz = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-Nz") && a + 1 < argc) { P.Nz = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-di") && a + 1 < argc) { P.di = atof(argv[++a]); }
        else if (!strcmp(argv[a], "-nu") && a + 1 < argc) { P.nu_iso = atof(argv[++a]); }
        else if (!strcmp(argv[a], "-nup") && a + 1 < argc) { P.nu_perp = atof(argv[++a]); }
        else if (!strcmp(argv[a], "-nuz") && a + 1 < argc) { P.nu_z = atof(argv[++a]); }
        else if (!strcmp(argv[a], "-ord") && a + 1 < argc) { P.hyper_ord = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-eps") && a + 1 < argc) { P.eps_in = atof(argv[++a]); }
        else if (!strcmp(argv[a], "-E0") && a + 1 < argc) { P.E0_init = atof(argv[++a]); }
        else if (!strcmp(argv[a], "-sigma") && a + 1 < argc) { P.sigma_eps = atof(argv[++a]); }
        else if (!strcmp(argv[a], "-dt") && a + 1 < argc) { P.dt = atof(argv[++a]); }
        else if (!strcmp(argv[a], "-steps") && a + 1 < argc) { P.nsteps = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-diag") && a + 1 < argc) { P.diag_every = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-fl") && a + 1 < argc) { P.fl_every = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-nfl") && a + 1 < argc) { P.n_fl = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-fln0") && a + 1 < argc) { int n0 = atoi(argv[++a]); P.n_fl = n0 * n0 * n0; }
        else if (!strcmp(argv[a], "-flM") && a + 1 < argc) { P.fl_M = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-flord") && a + 1 < argc) { P.fl_ord = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-flliouv") && a + 1 < argc) { P.fl_liouv = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-flmode") && a + 1 < argc) { P.fl_mode = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-flup") && a + 1 < argc) { P.fl_up = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-flbudget") && a + 1 < argc) { P.fl_budget = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-flall") && a + 1 < argc) { P.fl_all = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-kzdi") && a + 1 < argc) { P.kz_di_arg = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-kcut") && a + 1 < argc) { P.k_cut_low = atof(argv[++a]); }
        else if (!strcmp(argv[a], "-force") && a + 1 < argc) { P.force_mode = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-init") && a + 1 < argc) { P.init_mode = atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-seed") && a + 1 < argc) { P.seed = (unsigned int)atoi(argv[++a]); }
        else if (!strcmp(argv[a], "-out") && a + 1 < argc) { strncpy(P.out_prefix, argv[++a], 255); }
        else if (!strcmp(argv[a], "-load") && a + 1 < argc) { strncpy(P.load_path, argv[++a], 255); }
        else if (!strcmp(argv[a], "-save") && a + 1 < argc) { strncpy(P.save_path, argv[++a], 255); }
    }

    int nthreads = omp_get_max_threads();
    fftw_init_threads();
    fftw_plan_with_nthreads(nthreads);

    HallSolver S;
    init_hall(&S, P);
    if (P.load_path[0]) load_state_hall(&S, P.load_path);
    else init_hall_fields(&S);

    int Kp_max = P.Nx / 3;
    int Kz_max = P.Nz / 3;
    int Kfl_max = P.Nz / 2;

    char fname[300];
    snprintf(fname, sizeof(fname), "%s_ts.csv", P.out_prefix);
    FILE *fts = fopen(fname, "w");
    fprintf(fts, "step,t,E,Eu,Eb,H_gen,Hc,sigma_c,Dtot,sum_TE,E_ICW,E_W,E_ICW_qpar,Pi_z_2,Pi_z_di,Pi_z_ICW_di,Pi_z_W_di,Pi_z_qpar_di,umax,bmax\n");

    int navg = 0, navg_fl = 0;
    double *Ez_avg = calloc(Kz_max + 1, sizeof(double));
    double *E_ICW_z = calloc(Kz_max + 1, sizeof(double));
    double *E_W_z   = calloc(Kz_max + 1, sizeof(double));
    double *E_qpar_z = calloc(Kz_max + 1, sizeof(double));
    double *E_ICW_qpar_z = calloc(Kz_max + 1, sizeof(double));
    double *Piz_avg = calloc(Kz_max + 1, sizeof(double));
    double *Piz_ICW = calloc(Kz_max + 1, sizeof(double));
    double *Piz_W   = calloc(Kz_max + 1, sizeof(double));
    double *Piz_qpar = calloc(Kz_max + 1, sizeof(double));
    double *Piz_ICW_qpar = calloc(Kz_max + 1, sizeof(double));
    double *Piz_low = calloc(Kz_max + 1, sizeof(double));
    double *Piz_high = calloc(Kz_max + 1, sizeof(double));
    double *Efl_avg = calloc(Kfl_max + 1, sizeof(double));
    double *Tfl_avg = calloc(Kfl_max + 1, sizeof(double));
    double *Pifl_avg = calloc(Kfl_max + 1, sizeof(double));

    double *Ep_avg = calloc(Kp_max + 1, sizeof(double));
    double *Pip_avg = calloc(Kp_max + 1, sizeof(double));
    double *Pip_ICW = calloc(Kp_max + 1, sizeof(double));
    double *Pip_W   = calloc(Kp_max + 1, sizeof(double));

    int kz_di = (P.kz_di_arg > 0) ? P.kz_di_arg : ((P.di > 0.0) ? (int)round(1.0 / P.di) : 7);
    if (kz_di > Kz_max - 1) kz_di = Kz_max - 1;
    if (kz_di < 1) kz_di = 1;

    int use_fl_budget = (P.fl_every > 0 && P.fl_mode == 2 && P.fl_budget && P.nsteps > 0);
    HallFlBudget flB;
    if (use_fl_budget) init_hall_flbudget(&flB, &S, Kfl_max);
    int fl_start = P.fl_all ? 0 : (P.nsteps / 2);

    double t0_wall = omp_get_wtime();

    for (int step = 0; step <= P.nsteps; step++) {
        double t = step * P.dt;
        if (step % P.diag_every == 0) {
            double umax = 0, bmax = 0;
            compute_hall_rhs(&S, S.u, S.b, S.k1u, S.k1b, 0, &umax, &bmax);

            double E = 0, Eu = 0, Eb = 0, H_gen = 0, Hc = 0, Dtot = 0, sum_TE = 0;
            double E_ICW_tot = 0, E_W_tot = 0, E_ICW_qpar_tot = 0;

            double *Tz = calloc(Kz_max + 1, sizeof(double));
            double *Tz_icw = calloc(Kz_max + 1, sizeof(double));
            double *Tz_w = calloc(Kz_max + 1, sizeof(double));
            double *Tz_qp = calloc(Kz_max + 1, sizeof(double));
            double *Tz_icw_qp = calloc(Kz_max + 1, sizeof(double));
            double *Tz_low = calloc(Kz_max + 1, sizeof(double));
            double *Tz_high = calloc(Kz_max + 1, sizeof(double));
            double *Ez = calloc(Kz_max + 1, sizeof(double));
            double *Ez_icw = calloc(Kz_max + 1, sizeof(double));
            double *Ez_w = calloc(Kz_max + 1, sizeof(double));
            double *Ez_qp = calloc(Kz_max + 1, sizeof(double));
            double *Ez_icw_qp = calloc(Kz_max + 1, sizeof(double));

            double *Tp = calloc(Kp_max + 1, sizeof(double));
            double *Tp_icw = calloc(Kp_max + 1, sizeof(double));
            double *Tp_w = calloc(Kp_max + 1, sizeof(double));
            double *Ep = calloc(Kp_max + 1, sizeof(double));

            double kcut2 = P.k_cut_low * P.k_cut_low;
            int in_avg = (step >= P.nsteps / 2);

            for (int i = 0; i < P.Nx; i++) {
                double kx = S.kx_arr[i];
                for (int j = 0; j < P.Ny; j++) {
                    double ky = S.ky_arr[j];
                    double kp2 = kx*kx + ky*ky;
                    double kp = sqrt(kp2);
                    int ip = (int)floor(kp + 0.5); if (ip > Kp_max) ip = Kp_max;
                    for (int k = 0; k < S.P.Nzc; k++) {
                        size_t idx = ((size_t)i * P.Ny + j) * S.P.Nzc + k;
                        if (!S.mask[idx]) continue;
                        double kz = S.kz_arr[k];
                        int iz = k; if (iz > Kz_max) iz = Kz_max;
                        double w = (k == 0 || k == P.Nz / 2) ? 1.0 : 2.0;
                        cplx uk[3] = {S.u[0][idx], S.u[1][idx], S.u[2][idx]};
                        cplx bk[3] = {S.b[0][idx], S.b[1][idx], S.b[2][idx]};
                        cplx Nuk[3] = {S.k1u[0][idx], S.k1u[1][idx], S.k1u[2][idx]};
                        cplx Nbk[3] = {S.k1b[0][idx], S.k1b[1][idx], S.k1b[2][idx]};

                        double eu_k = 0, eb_k = 0, hc_k = 0, te_k = 0;
                        for (int d = 0; d < 3; d++) {
                            eu_k += 0.5 * w * (creal(uk[d])*creal(uk[d]) + cimag(uk[d])*cimag(uk[d]));
                            eb_k += 0.5 * w * (creal(bk[d])*creal(bk[d]) + cimag(bk[d])*cimag(bk[d]));
                            hc_k += w * (creal(uk[d])*creal(bk[d]) + cimag(uk[d])*cimag(bk[d]));
                            te_k += w * (creal(uk[d])*creal(Nuk[d]) + cimag(uk[d])*cimag(Nuk[d])
                                       + creal(bk[d])*creal(Nbk[d]) + cimag(bk[d])*cimag(Nbk[d]));
                        }
                        /* u . omega = Re(u^* . (i k x u)) */
                        cplx wk[3] = {
                            I * (ky*uk[2] - kz*uk[1]),
                            I * (kz*uk[0] - kx*uk[2]),
                            I * (kx*uk[1] - ky*uk[0])
                        };
                        double hk_k = 0.0;
                        for (int d = 0; d < 3; d++) hk_k += w * (creal(uk[d])*creal(wk[d]) + cimag(uk[d])*cimag(wk[d]));
                        double e_k = eu_k + eb_k;
                        double d_k = 2.0 * get_diss(&S, kx, ky, kz) * e_k;

                        double Em4[4], Tm4[4];
                        project_4modes(kx, ky, kz, P.di, uk, bk, Nuk, Nbk, Em4, Tm4);
                        double e_icw = w * (Em4[0] + Em4[1]);
                        double e_w   = w * (Em4[2] + Em4[3]);
                        double t_icw = w * (Tm4[0] + Tm4[1]);
                        double t_w   = w * (Tm4[2] + Tm4[3]);

                        E += e_k; Eu += eu_k; Eb += eb_k;
                        Hc += hc_k; H_gen += hc_k + 0.5 * P.di * hk_k;
                        Dtot += d_k; sum_TE += te_k;
                        E_ICW_tot += e_icw; E_W_tot += e_w;

                        int qpar = (kp <= kz && kz > 0.0); /* theta_kB <= 45 deg => omega_ICW/Omega_ci >= 0.5 at kz di >= 1 */
                        if (qpar) E_ICW_qpar_tot += e_icw;

                        Ez[iz] += e_k; Ez_icw[iz] += e_icw; Ez_w[iz] += e_w;
                        Tz[iz] += te_k; Tz_icw[iz] += t_icw; Tz_w[iz] += t_w;
                        if (qpar) {
                            Ez_qp[iz] += e_k; Ez_icw_qp[iz] += e_icw;
                            Tz_qp[iz] += te_k; Tz_icw_qp[iz] += t_icw;
                        }
                        if (kp2 <= kcut2) Tz_low[iz] += te_k; else Tz_high[iz] += te_k;

                        Ep[ip] += e_k; Tp[ip] += te_k; Tp_icw[ip] += t_icw; Tp_w[ip] += t_w;
                    }
                }
            }

            double *Piz = calloc(Kz_max + 1, sizeof(double));
            double *Piz_i = calloc(Kz_max + 1, sizeof(double));
            double *Piz_w_c = calloc(Kz_max + 1, sizeof(double));
            double *Piz_qp_c = calloc(Kz_max + 1, sizeof(double));

            double rt=0, ri=0, rw=0, rqp=0, riqp=0, rlo=0, rhi=0;
            for (int iz = Kz_max; iz >= 0; iz--) {
                Piz[iz] = rt; Piz_i[iz] = ri; Piz_w_c[iz] = rw; Piz_qp_c[iz] = rqp;
                if (in_avg) {
                    Ez_avg[iz] += Ez[iz]; E_ICW_z[iz] += Ez_icw[iz]; E_W_z[iz] += Ez_w[iz];
                    E_qpar_z[iz] += Ez_qp[iz]; E_ICW_qpar_z[iz] += Ez_icw_qp[iz];
                    Piz_avg[iz] += rt; Piz_ICW[iz] += ri; Piz_W[iz] += rw;
                    Piz_qpar[iz] += rqp; Piz_ICW_qpar[iz] += riqp;
                    Piz_low[iz] += rlo; Piz_high[iz] += rhi;
                }
                rt += Tz[iz]; ri += Tz_icw[iz]; rw += Tz_w[iz];
                rqp += Tz_qp[iz]; riqp += Tz_icw_qp[iz];
                rlo += Tz_low[iz]; rhi += Tz_high[iz];
            }
            if (in_avg) {
                double cp=0, cpi=0, cpw=0;
                for (int ip = 0; ip <= Kp_max; ip++) {
                    cp += Tp[ip]; cpi += Tp_icw[ip]; cpw += Tp_w[ip];
                    Ep_avg[ip] += Ep[ip];
                    Pip_avg[ip] += -cp; Pip_ICW[ip] += -cpi; Pip_W[ip] += -cpw;
                }
                navg++;
            }

            int iz2 = (2 <= Kz_max) ? 2 : Kz_max;
            fprintf(fts, "%d,%.6f,%.10e,%.10e,%.10e,%.10e,%.10e,%.8f,%.10e,%.3e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.6f,%.6f\n",
                    step, t, E, Eu, Eb, H_gen, Hc, (E > 0 ? Hc / E : 0.0), Dtot, sum_TE,
                    E_ICW_tot, E_W_tot, E_ICW_qpar_tot,
                    Piz[iz2], Piz[kz_di], Piz_i[kz_di], Piz_w_c[kz_di], Piz_qp_c[kz_di],
                    umax, bmax);
            fflush(fts);

            if (P.fl_every > 0 && !use_fl_budget && step >= P.nsteps / 2 && step % P.fl_every == 0) {
                double *efl = calloc(Kfl_max + 1, sizeof(double));
                double *tfl = calloc(Kfl_max + 1, sizeof(double));
                double *pifl = calloc(Kfl_max + 1, sizeof(double));
                compute_hall_fieldline(&S, S.k1u, S.k1b, Kfl_max, efl, tfl, pifl);
                for (int k = 0; k <= Kfl_max; k++) {
                    Efl_avg[k] += efl[k]; Tfl_avg[k] += tfl[k]; Pifl_avg[k] += pifl[k];
                }
                navg_fl++;
                free(efl); free(tfl); free(pifl);
            }

            if (P.init_mode == 1) {
                size_t idw = ((size_t)1 * P.Ny + 0) * S.P.Nzc + 3;
                cplx hp[3], hm[3];
                helical_basis(1.0, 0.0, 3.0, hp, hm);
                cplx up = 0, um = 0;
                for (int d = 0; d < 3; d++) { up += conj(hp[d])*S.u[d][idw]; um += conj(hm[d])*S.u[d][idw]; }
                printf("HALL_WAVE t=%.6f u_ICW=(%.10e,%.10e) u_W=(%.10e,%.10e)\n",
                       t, creal(up), cimag(up), creal(um), cimag(um));
            }

            free(Tz); free(Tz_icw); free(Tz_w); free(Tz_qp); free(Tz_icw_qp); free(Tz_low); free(Tz_high);
            free(Ez); free(Ez_icw); free(Ez_w); free(Ez_qp); free(Ez_icw_qp);
            free(Tp); free(Tp_icw); free(Tp_w); free(Ep);
            free(Piz); free(Piz_i); free(Piz_w_c); free(Piz_qp_c);
        }

        if (use_fl_budget && step >= fl_start && ((step - fl_start) % P.fl_every == 0)) {
            sample_hall_flbudget(&S, &flB, P.fl_every * P.dt);
        }

        if (step < P.nsteps) {
            double um = 0, bm = 0;
            step_hall_ifrk4(&S, P.dt, &um, &bm);
        }
    }
    fclose(fts);

    if (navg > 0) {
        double inv = 1.0 / (double)navg;
        double inv_fl = (navg_fl > 0) ? (1.0 / (double)navg_fl) : 0.0;
        snprintf(fname, sizeof(fname), "%s_par.csv", P.out_prefix);
        FILE *fz = fopen(fname, "w");
        if (use_fl_budget && flB.nblocks > 0) {
            double invT = 1.0 / flB.T_span;
            double *Ttot_b = calloc(Kfl_max + 1, sizeof(double));
            double *Pitot_b = calloc(Kfl_max + 1, sizeof(double));
            double *Piquad_b = calloc(Kfl_max + 1, sizeof(double));
            double *Pilin_b = calloc(Kfl_max + 1, sizeof(double));
            double *Pigeom_b = calloc(Kfl_max + 1, sizeof(double));
            double *Pibud_b = calloc(Kfl_max + 1, sizeof(double));
            double *Dgt_b = calloc(Kfl_max + 1, sizeof(double));
            for (int iz = 0; iz <= Kfl_max; iz++) {
                Ttot_b[iz] = (flB.Tq_int[iz] + flB.Tl_int[iz] + flB.Tg_int[iz]) * invT;
            }
            double rt=0, rq=0, rl=0, rg=0, rb=0, rd=0;
            for (int iz = Kfl_max; iz >= 0; iz--) {
                Pitot_b[iz] = rt; Piquad_b[iz] = rq; Pilin_b[iz] = rl; Pigeom_b[iz] = rg;
                Pibud_b[iz] = rb; Dgt_b[iz] = rd;
                rt += Ttot_b[iz];
                rq += flB.Tq_int[iz] * invT;
                rl += flB.Tl_int[iz] * invT;
                rg += flB.Tg_int[iz] * invT;
                double dEdt_k = (flB.E_cur[iz] - flB.E_start[iz]) * invT;
                rb += dEdt_k + flB.D_int[iz] * invT - flB.F_int[iz] * invT;
                rd += flB.D_int[iz] * invT;
            }
            fprintf(fz, "k_z,Ez,E_ICW,E_W,E_qpar,E_ICW_qpar,Pi_z,Pi_z_ICW,Pi_z_W,Pi_z_qpar,Pi_z_ICW_qpar,Pi_z_low,Pi_z_high,E_fl,T_fl,Pi_fl,T_fl_quad,T_fl_lin,T_fl_geom,F_fl,D_fl,dE_fl_dt,Eul_fl,res_fl,Pi_fl_quad,Pi_fl_lin,Pi_fl_geom,Pi_fl_bud,D_fl_gt\n");
            for (int iz = 0; iz <= Kfl_max; iz++) {
                double ez = (iz <= Kz_max) ? Ez_avg[iz]*inv : 0.0;
                double eicw = (iz <= Kz_max) ? E_ICW_z[iz]*inv : 0.0;
                double ew = (iz <= Kz_max) ? E_W_z[iz]*inv : 0.0;
                double eqp = (iz <= Kz_max) ? E_qpar_z[iz]*inv : 0.0;
                double eiqp = (iz <= Kz_max) ? E_ICW_qpar_z[iz]*inv : 0.0;
                double pz = (iz <= Kz_max) ? Piz_avg[iz]*inv : 0.0;
                double picw = (iz <= Kz_max) ? Piz_ICW[iz]*inv : 0.0;
                double pw = (iz <= Kz_max) ? Piz_W[iz]*inv : 0.0;
                double pqp = (iz <= Kz_max) ? Piz_qpar[iz]*inv : 0.0;
                double piqp = (iz <= Kz_max) ? Piz_ICW_qpar[iz]*inv : 0.0;
                double plo = (iz <= Kz_max) ? Piz_low[iz]*inv : 0.0;
                double phi = (iz <= Kz_max) ? Piz_high[iz]*inv : 0.0;
                double efl_k = flB.E_int[iz] * invT;
                double tq_k  = flB.Tq_int[iz] * invT;
                double tl_k  = flB.Tl_int[iz] * invT;
                double tg_k  = flB.Tg_int[iz] * invT;
                double f_k   = flB.F_int[iz] * invT;
                double d_k   = flB.D_int[iz] * invT;
                double dEdt_k = (flB.E_cur[iz] - flB.E_start[iz]) * invT;
                double eul_k = flB.Eul_int[iz] * invT;
                double res_k = dEdt_k - (Ttot_b[iz] + f_k - d_k);
                fprintf(fz, "%d,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e\n",
                        iz, ez, eicw, ew, eqp, eiqp, pz, picw, pw, pqp, piqp, plo, phi,
                        efl_k, Ttot_b[iz], Pitot_b[iz], tq_k, tl_k, tg_k, f_k, d_k, dEdt_k, eul_k, res_k,
                        Piquad_b[iz], Pilin_b[iz], Pigeom_b[iz], Pibud_b[iz], Dgt_b[iz]);
            }
            free(Ttot_b); free(Pitot_b); free(Piquad_b); free(Pilin_b); free(Pigeom_b); free(Pibud_b); free(Dgt_b);
            navg_fl = flB.nblocks;
        } else {
            fprintf(fz, "k_z,Ez,E_ICW,E_W,E_qpar,E_ICW_qpar,Pi_z,Pi_z_ICW,Pi_z_W,Pi_z_qpar,Pi_z_ICW_qpar,Pi_z_low,Pi_z_high,E_fl,T_fl,Pi_fl\n");
            for (int iz = 0; iz <= Kfl_max; iz++) {
                double ez = (iz <= Kz_max) ? Ez_avg[iz]*inv : 0.0;
                double eicw = (iz <= Kz_max) ? E_ICW_z[iz]*inv : 0.0;
                double ew = (iz <= Kz_max) ? E_W_z[iz]*inv : 0.0;
                double eqp = (iz <= Kz_max) ? E_qpar_z[iz]*inv : 0.0;
                double eiqp = (iz <= Kz_max) ? E_ICW_qpar_z[iz]*inv : 0.0;
                double pz = (iz <= Kz_max) ? Piz_avg[iz]*inv : 0.0;
                double picw = (iz <= Kz_max) ? Piz_ICW[iz]*inv : 0.0;
                double pw = (iz <= Kz_max) ? Piz_W[iz]*inv : 0.0;
                double pqp = (iz <= Kz_max) ? Piz_qpar[iz]*inv : 0.0;
                double piqp = (iz <= Kz_max) ? Piz_ICW_qpar[iz]*inv : 0.0;
                double plo = (iz <= Kz_max) ? Piz_low[iz]*inv : 0.0;
                double phi = (iz <= Kz_max) ? Piz_high[iz]*inv : 0.0;
                fprintf(fz, "%d,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e\n",
                        iz, ez, eicw, ew, eqp, eiqp, pz, picw, pw, pqp, piqp, plo, phi,
                        Efl_avg[iz]*inv_fl, Tfl_avg[iz]*inv_fl, Pifl_avg[iz]*inv_fl);
            }
        }
        fclose(fz);

        snprintf(fname, sizeof(fname), "%s_perp.csv", P.out_prefix);
        FILE *fp = fopen(fname, "w");
        fprintf(fp, "k_perp,E,Pi_perp,Pi_perp_ICW,Pi_perp_W\n");
        for (int ip = 1; ip <= Kp_max; ip++) {
            fprintf(fp, "%d,%.10e,%.10e,%.10e,%.10e\n",
                    ip, Ep_avg[ip]*inv, Pip_avg[ip]*inv, Pip_ICW[ip]*inv, Pip_W[ip]*inv);
        }
        fclose(fp);
    }

    if (P.save_path[0]) save_state_hall(&S, P.save_path);
    double elapsed = omp_get_wtime() - t0_wall;
    printf("DONE_HALL %s: N=%dx%dx%d di=%.4f sigma=%.3f steps=%d navg=%d navg_fl=%d wall=%.2fs (threads=%d)\n",
           P.out_prefix, P.Nx, P.Ny, P.Nz, P.di, P.sigma_eps, P.nsteps, navg, navg_fl, elapsed, nthreads);

    fftw_cleanup_threads();
    return 0;
}
