/*
 * 3D Incompressible Nonhelical Pseudospectral MHD Direct Numerical Simulation (DNS)
 * Compiled with GCC + libfftw3_omp + OpenMP (strictly max 2 threads via OMP_NUM_THREADS=2).
 *
 * Features:
 *   - Conservative divergence-form momentum + curl-form induction (15 real 3D FFTs/RHS)
 *   - Exact 2/3 spherical dealiasing (k <= floor(N/3)): zero aliasing, exact Galerkin energy conservation
 *   - Integrating-factor RK2 (Heun) for exact viscous/resistive exponential factors
 *   - Exact coordinate-free zero-helicity constant-power forcing in shell k in [1.5, 2.5]
 *   - Built-in validation suite: inviscid energy conservation, div(u)=div(b)=0, exact linear Alfven wave,
 *     and isotropic Gaussian field baseline geometry
 *   - Full 3D diagnostics: E_K(k), E_M(k), exact 3D fluxes Pi_K(K), Pi_tot(K), shell-by-shell Lorentz
 *     velocity-extraction spectrum -T_{b->u}(k) & stretching wavenumber k_stretch, plus Schekochihin+04
 *     3D folded-field geometry (k_par, k_{BxJ}, k_{B.J}, k_rms, curvature-|B| correlation & slope, kurtosis).
 *
 * Compile:
 *   gcc -O3 -march=native -fopenmp submission/PC-004597/mhd_dns.c \
 *       /usr/lib/x86_64-linux-gnu/libfftw3_omp.so.3 \
 *       /usr/lib/x86_64-linux-gnu/libfftw3.so.3 -lm -o .tmp/PC-004597/mhd_dns
 */

#include <math.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* Minimal FFTW3 double-precision prototypes (links directly against libfftw3_omp.so.3 + libfftw3.so.3) */
typedef double fftw_complex[2];
typedef struct fftw_plan_s *fftw_plan;
#define FFTW_MEASURE  (0U)
#define FFTW_ESTIMATE (1U << 6)

extern int  fftw_init_threads(void);
extern void fftw_plan_with_nthreads(int nthreads);
extern void fftw_cleanup_threads(void);
extern void *fftw_malloc(size_t n);
extern void fftw_free(void *p);
extern fftw_plan fftw_plan_dft_r2c_3d(int n0, int n1, int n2, double *in, fftw_complex *out, unsigned flags);
extern fftw_plan fftw_plan_dft_c2r_3d(int n0, int n1, int n2, fftw_complex *in, double *out, unsigned flags);
extern void fftw_execute_dft_r2c(const fftw_plan p, double *in, fftw_complex *out);
extern void fftw_execute_dft_c2r(const fftw_plan p, fftw_complex *in, double *out);
extern void fftw_destroy_plan(fftw_plan p);

static inline size_t idx_r(int N, int ix, int iy, int iz) {
    return ((size_t)ix * (size_t)N + (size_t)iy) * (size_t)N + (size_t)iz;
}
static inline size_t idx_c(int N, int NZC, int ix, int iy, int iz) {
    return ((size_t)ix * (size_t)N + (size_t)iy) * (size_t)NZC + (size_t)iz;
}
static inline int k_wrap(int i, int N) {
    return (i <= N / 2) ? i : (i - N);
}

/* Deterministic SplitMix64 + Box-Muller PRNG for reproducible initial seeds */
static uint64_t rng_state = 0x9e3779b97f4a7c15ULL;
static inline uint64_t splitmix64(void) {
    uint64_t z = (rng_state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static inline double rand_uniform(void) {
    return (splitmix64() >> 11) * (1.0 / 9007199254740992.0);
}
static inline double rand_normal(void) {
    double u1 = rand_uniform();
    double u2 = rand_uniform();
    if (u1 < 1e-15) u1 = 1e-15;
    return sqrt(-2.0 * log(u1)) * cos(6.28318530717958647692 * u2);
}

typedef struct {
    int N, NZC, kdeal;
    size_t nr, nc;
    double inv_nr;
    int nthreads;
    fftw_plan plan_r2c;
    fftw_plan plan_c2r;

    /* Spectral fields: u[3], b[3], predictor up[3], bp[3], rhs1 nu1[3], nb1[3], rhs2 nu2[3], nb2[3] */
    fftw_complex *uk[3], *bk[3];
    fftw_complex *up[3], *bp[3];
    fftw_complex *nu1[3], *nb1[3];
    fftw_complex *nu2[3], *nb2[3];
    /* Scratch spectral arrays for symmetric tensor S (6) and E = u x b (3) + c2r copy */
    fftw_complex *sk[6], *ek[3], *tmp_c;
    /* Real-space work arrays */
    double *ur[3], *br[3], *wr[3], *gr[3];
} DNSState;

static void dns_init(DNSState *s, int N, int nthreads, unsigned fftw_flags) {
    s->N = N;
    s->NZC = N / 2 + 1;
    s->kdeal = N / 3;
    s->nr = (size_t)N * (size_t)N * (size_t)N;
    s->nc = (size_t)N * (size_t)N * (size_t)s->NZC;
    s->inv_nr = 1.0 / (double)s->nr;
    s->nthreads = nthreads;

    fftw_init_threads();
    fftw_plan_with_nthreads(nthreads);

    for (int c = 0; c < 3; c++) {
        s->uk[c]  = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * s->nc);
        s->bk[c]  = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * s->nc);
        s->up[c]  = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * s->nc);
        s->bp[c]  = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * s->nc);
        s->nu1[c] = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * s->nc);
        s->nb1[c] = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * s->nc);
        s->nu2[c] = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * s->nc);
        s->nb2[c] = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * s->nc);
        s->ek[c]  = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * s->nc);
        s->ur[c]  = (double *)fftw_malloc(sizeof(double) * s->nr);
        s->br[c]  = (double *)fftw_malloc(sizeof(double) * s->nr);
        s->wr[c]  = (double *)fftw_malloc(sizeof(double) * s->nr);
        s->gr[c]  = (double *)fftw_malloc(sizeof(double) * s->nr);
    }
    for (int c = 0; c < 6; c++) {
        s->sk[c] = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * s->nc);
    }
    s->tmp_c = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * s->nc);

    s->plan_r2c = fftw_plan_dft_r2c_3d(N, N, N, s->wr[0], s->sk[0], fftw_flags);
    s->plan_c2r = fftw_plan_dft_c2r_3d(N, N, N, s->tmp_c, s->ur[0], fftw_flags);

    for (int c = 0; c < 3; c++) {
        memset(s->uk[c], 0, sizeof(fftw_complex) * s->nc);
        memset(s->bk[c], 0, sizeof(fftw_complex) * s->nc);
    }
}

static void dns_free(DNSState *s) {
    fftw_destroy_plan(s->plan_r2c);
    fftw_destroy_plan(s->plan_c2r);
    for (int c = 0; c < 3; c++) {
        fftw_free(s->uk[c]); fftw_free(s->bk[c]);
        fftw_free(s->up[c]); fftw_free(s->bp[c]);
        fftw_free(s->nu1[c]); fftw_free(s->nb1[c]);
        fftw_free(s->nu2[c]); fftw_free(s->nb2[c]);
        fftw_free(s->ek[c]);
        fftw_free(s->ur[c]); fftw_free(s->br[c]); fftw_free(s->wr[c]); fftw_free(s->gr[c]);
    }
    for (int c = 0; c < 6; c++) fftw_free(s->sk[c]);
    fftw_free(s->tmp_c);
    fftw_cleanup_threads();
}

static void c2r_safe(DNSState *s, fftw_complex *in_c, double *out_r) {
    memcpy(s->tmp_c, in_c, sizeof(fftw_complex) * s->nc);
    fftw_execute_dft_c2r(s->plan_c2r, s->tmp_c, out_r);
}

static void r2c_scaled(DNSState *s, double *in_r, fftw_complex *out_c) {
    fftw_execute_dft_r2c(s->plan_r2c, in_r, out_c);
    double inv = s->inv_nr;
    size_t nc = s->nc;
    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < nc; i++) {
        out_c[i][0] *= inv;
        out_c[i][1] *= inv;
    }
}

/* Generate an exact real-space-originated, solenoidal, nonhelical isotropic field with
 * target energy E_target in band [k_lo, k_hi] */
static void init_random_field(DNSState *s, fftw_complex *vk[3], double k_lo, double k_hi, double E_target, uint64_t seed) {
    rng_state = seed;
    size_t nr = s->nr;
    for (int c = 0; c < 3; c++) {
        for (size_t i = 0; i < nr; i++) s->wr[c][i] = rand_normal();
        r2c_scaled(s, s->wr[c], vk[c]);
    }
    int N = s->N, NZC = s->NZC;
    double klo2 = k_lo * k_lo, khi2 = k_hi * k_hi;
    double E_cur = 0.0;
    for (int ix = 0; ix < N; ix++) {
        int kx = k_wrap(ix, N);
        for (int iy = 0; iy < N; iy++) {
            int ky = k_wrap(iy, N);
            for (int iz = 0; iz < NZC; iz++) {
                int kz = iz;
                int k2 = kx * kx + ky * ky + kz * kz;
                size_t id = idx_c(N, NZC, ix, iy, iz);
                if (k2 < klo2 || k2 > khi2 || k2 == 0 || k2 > s->kdeal * s->kdeal) {
                    for (int c = 0; c < 3; c++) { vk[c][id][0] = 0.0; vk[c][id][1] = 0.0; }
                } else {
                    double dr = (kx * vk[0][id][0] + ky * vk[1][id][0] + kz * vk[2][id][0]) / (double)k2;
                    double di = (kx * vk[0][id][1] + ky * vk[1][id][1] + kz * vk[2][id][1]) / (double)k2;
                    vk[0][id][0] -= kx * dr; vk[0][id][1] -= kx * di;
                    vk[1][id][0] -= ky * dr; vk[1][id][1] -= ky * di;
                    vk[2][id][0] -= kz * dr; vk[2][id][1] -= kz * di;
                    double w = (kz == 0 || (N % 2 == 0 && kz == N / 2)) ? 1.0 : 2.0;
                    double m2 = 0.0;
                    for (int c = 0; c < 3; c++) m2 += vk[c][id][0] * vk[c][id][0] + vk[c][id][1] * vk[c][id][1];
                    E_cur += 0.5 * w * m2;
                }
            }
        }
    }
    if (E_cur > 0.0 && E_target > 0.0) {
        double scale = sqrt(E_target / E_cur);
        for (int c = 0; c < 3; c++) {
            for (size_t i = 0; i < s->nc; i++) {
                vk[c][i][0] *= scale;
                vk[c][i][1] *= scale;
            }
        }
    }
}

/* Compute nonlinear RHS + exact zero-helicity constant-power forcing in shell [1.5, 2.5].
 * If b_zero != 0, skips magnetic FFTs (fast pure-hydro spinup). */
static void eval_rhs(
    DNSState *s, fftw_complex *uk_in[3], fftw_complex *bk_in[3],
    fftw_complex *nu_out[3], fftw_complex *nb_out[3],
    double eps_in, int hydro_only
) {
    int N = s->N, NZC = s->NZC, kd2 = s->kdeal * s->kdeal;
    size_t nr = s->nr;

    for (int c = 0; c < 3; c++) c2r_safe(s, uk_in[c], s->ur[c]);
    if (!hydro_only) {
        for (int c = 0; c < 3; c++) c2r_safe(s, bk_in[c], s->br[c]);
    }

    /* Symmetric stress S_{ij} = u_i u_j - b_i b_j -> 6 r2c FFTs */
    /* Reuse wr[0..2] in two batches of 3 to minimize RAM footprint */
    if (hydro_only) {
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < nr; i++) {
            double ux = s->ur[0][i], uy = s->ur[1][i], uz = s->ur[2][i];
            s->wr[0][i] = ux * ux;
            s->wr[1][i] = uy * uy;
            s->wr[2][i] = uz * uz;
        }
        r2c_scaled(s, s->wr[0], s->sk[0]);
        r2c_scaled(s, s->wr[1], s->sk[1]);
        r2c_scaled(s, s->wr[2], s->sk[2]);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < nr; i++) {
            double ux = s->ur[0][i], uy = s->ur[1][i], uz = s->ur[2][i];
            s->wr[0][i] = ux * uy;
            s->wr[1][i] = ux * uz;
            s->wr[2][i] = uy * uz;
        }
        r2c_scaled(s, s->wr[0], s->sk[3]);
        r2c_scaled(s, s->wr[1], s->sk[4]);
        r2c_scaled(s, s->wr[2], s->sk[5]);
    } else {
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < nr; i++) {
            double ux = s->ur[0][i], uy = s->ur[1][i], uz = s->ur[2][i];
            double bx = s->br[0][i], by = s->br[1][i], bz = s->br[2][i];
            s->wr[0][i] = ux * ux - bx * bx;
            s->wr[1][i] = uy * uy - by * by;
            s->wr[2][i] = uz * uz - bz * bz;
        }
        r2c_scaled(s, s->wr[0], s->sk[0]);
        r2c_scaled(s, s->wr[1], s->sk[1]);
        r2c_scaled(s, s->wr[2], s->sk[2]);

        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < nr; i++) {
            double ux = s->ur[0][i], uy = s->ur[1][i], uz = s->ur[2][i];
            double bx = s->br[0][i], by = s->br[1][i], bz = s->br[2][i];
            s->wr[0][i] = ux * uy - bx * by;
            s->wr[1][i] = ux * uz - bx * bz;
            s->wr[2][i] = uy * uz - by * bz;
        }
        r2c_scaled(s, s->wr[0], s->sk[3]);
        r2c_scaled(s, s->wr[1], s->sk[4]);
        r2c_scaled(s, s->wr[2], s->sk[5]);

        /* EMF E = u x b -> 3 r2c FFTs */
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < nr; i++) {
            double ux = s->ur[0][i], uy = s->ur[1][i], uz = s->ur[2][i];
            double bx = s->br[0][i], by = s->br[1][i], bz = s->br[2][i];
            s->wr[0][i] = uy * bz - uz * by;
            s->wr[1][i] = uz * bx - ux * bz;
            s->wr[2][i] = ux * by - uy * bx;
        }
        r2c_scaled(s, s->wr[0], s->ek[0]);
        r2c_scaled(s, s->wr[1], s->ek[1]);
        r2c_scaled(s, s->wr[2], s->ek[2]);
    }

    /* Assemble spectral RHS + exact dealiasing + solenoidal projection */
    /* Also compute E+, E-, H+, H- in forcing shell k in [1.5, 2.5] if eps_in > 0 */
    double Ep = 0.0, Em = 0.0, Hp = 0.0, Hm = 0.0;
    #pragma omp parallel for collapse(2) schedule(static) reduction(+:Ep,Em,Hp,Hm)
    for (int ix = 0; ix < N; ix++) {
        for (int iy = 0; iy < N; iy++) {
            int kx = k_wrap(ix, N);
            int ky = k_wrap(iy, N);
            for (int iz = 0; iz < NZC; iz++) {
                int kz = iz;
                int k2 = kx * kx + ky * ky + kz * kz;
                size_t id = idx_c(N, NZC, ix, iy, iz);
                if (k2 == 0 || k2 > kd2) {
                    for (int c = 0; c < 3; c++) {
                        nu_out[c][id][0] = 0.0; nu_out[c][id][1] = 0.0;
                        if (!hydro_only) { nb_out[c][id][0] = 0.0; nb_out[c][id][1] = 0.0; }
                    }
                    continue;
                }
                /* -i * (k_j S_{ij}): for complex z = a + i b, -i * k * z = k*b - i*k*a */
                double sxx_r = s->sk[0][id][0], sxx_i = s->sk[0][id][1];
                double syy_r = s->sk[1][id][0], syy_i = s->sk[1][id][1];
                double szz_r = s->sk[2][id][0], szz_i = s->sk[2][id][1];
                double sxy_r = s->sk[3][id][0], sxy_i = s->sk[3][id][1];
                double sxz_r = s->sk[4][id][0], sxz_i = s->sk[4][id][1];
                double syz_r = s->sk[5][id][0], syz_i = s->sk[5][id][1];

                double nx_r =  kx * sxx_i + ky * sxy_i + kz * sxz_i;
                double nx_i = -(kx * sxx_r + ky * sxy_r + kz * sxz_r);
                double ny_r =  kx * sxy_i + ky * syy_i + kz * syz_i;
                double ny_i = -(kx * sxy_r + ky * syy_r + kz * syz_r);
                double nz_r =  kx * sxz_i + ky * syz_i + kz * szz_i;
                double nz_i = -(kx * sxz_r + ky * syz_r + kz * szz_r);

                double inv_k2 = 1.0 / (double)k2;
                double dr = (kx * nx_r + ky * ny_r + kz * nz_r) * inv_k2;
                double di = (kx * nx_i + ky * ny_i + kz * nz_i) * inv_k2;
                nu_out[0][id][0] = nx_r - kx * dr; nu_out[0][id][1] = nx_i - kx * di;
                nu_out[1][id][0] = ny_r - ky * dr; nu_out[1][id][1] = ny_i - ky * di;
                nu_out[2][id][0] = nz_r - kz * dr; nu_out[2][id][1] = nz_i - kz * di;

                if (!hydro_only) {
                    /* i * (k x E): i * (a + i b) = -b + i a */
                    double ex_r = s->ek[0][id][0], ex_i = s->ek[0][id][1];
                    double ey_r = s->ek[1][id][0], ey_i = s->ek[1][id][1];
                    double ez_r = s->ek[2][id][0], ez_i = s->ek[2][id][1];
                    double cx_r = ky * ez_r - kz * ey_r, cx_i = ky * ez_i - kz * ey_i;
                    double cy_r = kz * ex_r - kx * ez_r, cy_i = kz * ex_i - kx * ez_i;
                    double cz_r = kx * ey_r - ky * ex_r, cz_i = kx * ey_i - ky * ex_i;
                    nb_out[0][id][0] = -cx_i; nb_out[0][id][1] = cx_r;
                    nb_out[1][id][0] = -cy_i; nb_out[1][id][1] = cy_r;
                    nb_out[2][id][0] = -cz_i; nb_out[2][id][1] = cz_r;
                }

                /* Accumulate forcing shell helical energies for k in [1.5, 2.5] (k2 in [3, 6]) */
                if (eps_in > 0.0 && k2 >= 3 && k2 <= 6) {
                    double kabs = sqrt((double)k2);
                    double inv_k = 1.0 / kabs;
                    double uxr = uk_in[0][id][0], uxi = uk_in[0][id][1];
                    double uyr = uk_in[1][id][0], uyi = uk_in[1][id][1];
                    double uzr = uk_in[2][id][0], uzi = uk_in[2][id][1];
                    /* w = i k x u / k */
                    double wxr = -(ky * uzi - kz * uyi) * inv_k, wxi = (ky * uzr - kz * uyr) * inv_k;
                    double wyr = -(kz * uxi - kx * uzi) * inv_k, wyi = (kz * uxr - kx * uzr) * inv_k;
                    double wzr = -(kx * uyi - ky * uxi) * inv_k, wzi = (kx * uyr - ky * uxr) * inv_k;
                    double upx_r = 0.5 * (uxr + wxr), upx_i = 0.5 * (uxi + wxi);
                    double upy_r = 0.5 * (uyr + wyr), upy_i = 0.5 * (uyi + wyi);
                    double upz_r = 0.5 * (uzr + wzr), upz_i = 0.5 * (uzi + wzi);
                    double umx_r = 0.5 * (uxr - wxr), umx_i = 0.5 * (uxi - wxi);
                    double umy_r = 0.5 * (uyr - wyr), umy_i = 0.5 * (uyi - wyi);
                    double umz_r = 0.5 * (uzr - wzr), umz_i = 0.5 * (uzi - wzi);
                    double m2p = upx_r*upx_r + upx_i*upx_i + upy_r*upy_r + upy_i*upy_i + upz_r*upz_r + upz_i*upz_i;
                    double m2m = umx_r*umx_r + umx_i*umx_i + umy_r*umy_r + umy_i*umy_i + umz_r*umz_r + umz_i*umz_i;
                    double w = (kz == 0 || (N % 2 == 0 && kz == N / 2)) ? 1.0 : 2.0;
                    Ep += 0.5 * w * m2p;
                    Em += 0.5 * w * m2m;
                    Hp += 0.5 * w * kabs * m2p;
                    Hm += 0.5 * w * kabs * m2m;
                }
            }
        }
    }

    /* Apply exact zero-helicity constant-power forcing on k2 in [3, 6] */
    if (eps_in > 0.0) {
        double denom = 2.0 * (Ep * Hm + Em * Hp);
        if (denom > 1e-30) {
            double cp = eps_in * Hm / denom;
            double cm = eps_in * Hp / denom;
            for (int ix = 0; ix < N; ix++) {
                int kx = k_wrap(ix, N);
                if (abs(kx) > 3) continue;
                for (int iy = 0; iy < N; iy++) {
                    int ky = k_wrap(iy, N);
                    if (abs(ky) > 3) continue;
                    for (int iz = 0; iz <= 3 && iz < NZC; iz++) {
                        int kz = iz;
                        int k2 = kx * kx + ky * ky + kz * kz;
                        if (k2 < 3 || k2 > 6) continue;
                        size_t id = idx_c(N, NZC, ix, iy, iz);
                        double inv_k = 1.0 / sqrt((double)k2);
                        double uxr = uk_in[0][id][0], uxi = uk_in[0][id][1];
                        double uyr = uk_in[1][id][0], uyi = uk_in[1][id][1];
                        double uzr = uk_in[2][id][0], uzi = uk_in[2][id][1];
                        double wxr = -(ky * uzi - kz * uyi) * inv_k, wxi = (ky * uzr - kz * uyr) * inv_k;
                        double wyr = -(kz * uxi - kx * uzi) * inv_k, wyi = (kz * uxr - kx * uzr) * inv_k;
                        double wzr = -(kx * uyi - ky * uxi) * inv_k, wzi = (kx * uyr - ky * uxr) * inv_k;
                        double c_sum = 0.5 * (cp + cm);
                        double c_dif = 0.5 * (cp - cm);
                        nu_out[0][id][0] += c_sum * uxr + c_dif * wxr;
                        nu_out[0][id][1] += c_sum * uxi + c_dif * wxi;
                        nu_out[1][id][0] += c_sum * uyr + c_dif * wyr;
                        nu_out[1][id][1] += c_sum * uyi + c_dif * wyi;
                        nu_out[2][id][0] += c_sum * uzr + c_dif * wzr;
                        nu_out[2][id][1] += c_sum * uzi + c_dif * wzi;
                    }
                }
            }
        }
    }
}

/* Integrating-factor RK2 (Heun) step */
static void step_if_rk2(DNSState *s, double dt, double nu, double eta, double eps_in, int hydro_only) {
    int N = s->N, NZC = s->NZC, kd2 = s->kdeal * s->kdeal;
    eval_rhs(s, s->uk, s->bk, s->nu1, s->nb1, eps_in, hydro_only);

    #pragma omp parallel for collapse(2) schedule(static)
    for (int ix = 0; ix < N; ix++) {
        for (int iy = 0; iy < N; iy++) {
            int kx = k_wrap(ix, N);
            int ky = k_wrap(iy, N);
            for (int iz = 0; iz < NZC; iz++) {
                int kz = iz;
                int k2 = kx * kx + ky * ky + kz * kz;
                size_t id = idx_c(N, NZC, ix, iy, iz);
                if (k2 == 0) {
                    /* Preserve exact k=0 mean fields (zero in dynamo runs; constant B0 in Alfven test) */
                    for (int c = 0; c < 3; c++) {
                        s->up[c][id][0] = s->uk[c][id][0]; s->up[c][id][1] = s->uk[c][id][1];
                        if (!hydro_only) { s->bp[c][id][0] = s->bk[c][id][0]; s->bp[c][id][1] = s->bk[c][id][1]; }
                    }
                    continue;
                }
                if (k2 > kd2) {
                    for (int c = 0; c < 3; c++) {
                        s->up[c][id][0] = s->up[c][id][1] = 0.0;
                        if (!hydro_only) s->bp[c][id][0] = s->bp[c][id][1] = 0.0;
                    }
                    continue;
                }
                double ev = exp(-nu * (double)k2 * dt);
                for (int c = 0; c < 3; c++) {
                    s->up[c][id][0] = (s->uk[c][id][0] + dt * s->nu1[c][id][0]) * ev;
                    s->up[c][id][1] = (s->uk[c][id][1] + dt * s->nu1[c][id][1]) * ev;
                }
                if (!hydro_only) {
                    double em = exp(-eta * (double)k2 * dt);
                    for (int c = 0; c < 3; c++) {
                        s->bp[c][id][0] = (s->bk[c][id][0] + dt * s->nb1[c][id][0]) * em;
                        s->bp[c][id][1] = (s->bk[c][id][1] + dt * s->nb1[c][id][1]) * em;
                    }
                }
            }
        }
    }

    eval_rhs(s, s->up, s->bp, s->nu2, s->nb2, eps_in, hydro_only);

    #pragma omp parallel for collapse(2) schedule(static)
    for (int ix = 0; ix < N; ix++) {
        for (int iy = 0; iy < N; iy++) {
            int kx = k_wrap(ix, N);
            int ky = k_wrap(iy, N);
            for (int iz = 0; iz < NZC; iz++) {
                int kz = iz;
                int k2 = kx * kx + ky * ky + kz * kz;
                size_t id = idx_c(N, NZC, ix, iy, iz);
                if (k2 == 0 || k2 > kd2) continue;
                double ev = exp(-nu * (double)k2 * dt);
                for (int c = 0; c < 3; c++) {
                    s->uk[c][id][0] = s->uk[c][id][0] * ev + 0.5 * dt * (s->nu1[c][id][0] * ev + s->nu2[c][id][0]);
                    s->uk[c][id][1] = s->uk[c][id][1] * ev + 0.5 * dt * (s->nu1[c][id][1] * ev + s->nu2[c][id][1]);
                }
                if (!hydro_only) {
                    double em = exp(-eta * (double)k2 * dt);
                    for (int c = 0; c < 3; c++) {
                        s->bk[c][id][0] = s->bk[c][id][0] * em + 0.5 * dt * (s->nb1[c][id][0] * em + s->nb2[c][id][0]);
                        s->bk[c][id][1] = s->bk[c][id][1] * em + 0.5 * dt * (s->nb1[c][id][1] * em + s->nb2[c][id][1]);
                    }
                }
            }
        }
    }
}

typedef struct {
    double EK, EM, eps_V, eps_M, H_K, H_M;
    double k_V, k_M, k_rms_b, k_eq;
    double T_ub_tot, k_stretch;
    double k_par, k_BxJ, k_BdJ, fold_ratio;
    double rho_kB, slope_kB, kurt_B;
    double u_max, b_max;
    double *EK_s, *EM_s, *Tuu_s, *Tbu_s, *Tind_s, *PiK_s, *Pitot_s;
    int n_shells;
} DiagOut;

/* Compute full spectral, 3D flux, velocity-stretching spectrum, and Schekochihin+04 folded-field geometry */
static void compute_diagnostics(DNSState *s, double nu, double eta, int do_geometry, int do_transfers, DiagOut *d) {
    int N = s->N, NZC = s->NZC, kd2 = s->kdeal * s->kdeal;
    int ns = s->kdeal + 2;
    d->n_shells = ns;
    memset(d->EK_s, 0, sizeof(double) * ns);
    memset(d->EM_s, 0, sizeof(double) * ns);
    memset(d->Tuu_s, 0, sizeof(double) * ns);
    memset(d->Tbu_s, 0, sizeof(double) * ns);
    memset(d->Tind_s, 0, sizeof(double) * ns);

    double EK = 0.0, EM = 0.0, eps_V = 0.0, eps_M = 0.0, HK = 0.0, HM = 0.0;
    double sum_EK_invk = 0.0, sum_EM_invk = 0.0, sum_k2_EM = 0.0;

    for (int ix = 0; ix < N; ix++) {
        int kx = k_wrap(ix, N);
        for (int iy = 0; iy < N; iy++) {
            int ky = k_wrap(iy, N);
            for (int iz = 0; iz < NZC; iz++) {
                int kz = iz;
                int k2 = kx * kx + ky * ky + kz * kz;
                if (k2 == 0 || k2 > kd2) continue;
                size_t id = idx_c(N, NZC, ix, iy, iz);
                double w = (kz == 0 || (N % 2 == 0 && kz == N / 2)) ? 1.0 : 2.0;
                double kabs = sqrt((double)k2);
                int sh = (int)floor(kabs + 0.5);
                if (sh >= ns) sh = ns - 1;

                double u2 = 0.0, b2 = 0.0;
                for (int c = 0; c < 3; c++) {
                    u2 += s->uk[c][id][0]*s->uk[c][id][0] + s->uk[c][id][1]*s->uk[c][id][1];
                    b2 += s->bk[c][id][0]*s->bk[c][id][0] + s->bk[c][id][1]*s->bk[c][id][1];
                }
                double ek_m = 0.5 * w * u2;
                double em_m = 0.5 * w * b2;
                EK += ek_m;
                EM += em_m;
                eps_V += 2.0 * nu * (double)k2 * ek_m;
                eps_M += 2.0 * eta * (double)k2 * em_m;
                sum_EK_invk += ek_m / kabs;
                sum_EM_invk += em_m / kabs;
                sum_k2_EM += (double)k2 * em_m;
                d->EK_s[sh] += ek_m;
                d->EM_s[sh] += em_m;

                /* Kinetic & current helicity: Re(u* . (i k x u)) */
                double uxr=s->uk[0][id][0], uxi=s->uk[0][id][1];
                double uyr=s->uk[1][id][0], uyi=s->uk[1][id][1];
                double uzr=s->uk[2][id][0], uzi=s->uk[2][id][1];
                double wxr=-(ky*uzi-kz*uyi), wxi=(ky*uzr-kz*uyr);
                double wyr=-(kz*uxi-kx*uzi), wyi=(kz*uxr-kx*uzr);
                double wzr=-(kx*uyi-ky*uxi), wzi=(kx*uyr-ky*uxr);
                HK += w * (uxr*wxr + uxi*wxi + uyr*wyr + uyi*wyi + uzr*wzr + uzi*wzi);

                double bxr=s->bk[0][id][0], bxi=s->bk[0][id][1];
                double byr=s->bk[1][id][0], byi=s->bk[1][id][1];
                double bzr=s->bk[2][id][0], bzi=s->bk[2][id][1];
                double jxr=-(ky*bzi-kz*byi), jxi=(ky*bzr-kz*byr);
                double jyr=-(kz*bxi-kx*bzi), jyi=(kz*bxr-kx*bzr);
                double jzr=-(kx*byi-ky*bxi), jzi=(kx*byr-ky*bxr);
                HM += w * (bxr*jxr + bxi*jxi + byr*jyr + byi*jyi + bzr*jzr + bzi*jzi) / (double)k2;
            }
        }
    }

    d->EK = EK; d->EM = EM; d->eps_V = eps_V; d->eps_M = eps_M;
    d->H_K = HK; d->H_M = HM;
    d->k_V = (sum_EK_invk > 1e-30) ? (EK / sum_EK_invk) : 0.0;
    d->k_M = (sum_EM_invk > 1e-30) ? (EM / sum_EM_invk) : 0.0;
    d->k_rms_b = (EM > 1e-30) ? sqrt(sum_k2_EM / EM) : 0.0;

    /* Equipartition crossing k_eq where EM_s(k) >= EK_s(k) */
    d->k_eq = NAN;
    for (int sh = 1; sh < ns; sh++) {
        if (d->EM_s[sh] >= d->EK_s[sh] && d->EM_s[sh] > 1e-30) {
            if (sh > 1 && d->EM_s[sh - 1] < d->EK_s[sh - 1] && d->EM_s[sh - 1] > 0) {
                double l0 = log(d->EM_s[sh - 1] / d->EK_s[sh - 1]);
                double l1 = log(d->EM_s[sh] / d->EK_s[sh]);
                double f = -l0 / (l1 - l0 + 1e-30);
                d->k_eq = (double)(sh - 1) + f;
            } else {
                d->k_eq = (double)sh;
            }
            break;
        }
    }

    /* Real-space u, b for max speeds, transfers, and folded-field geometry */
    for (int c = 0; c < 3; c++) c2r_safe(s, s->uk[c], s->ur[c]);
    for (int c = 0; c < 3; c++) c2r_safe(s, s->bk[c], s->br[c]);
    double umax2 = 0.0, bmax2 = 0.0;
    size_t nr = s->nr;
    #pragma omp parallel for reduction(max:umax2,bmax2) schedule(static)
    for (size_t i = 0; i < nr; i++) {
        double u2 = s->ur[0][i]*s->ur[0][i] + s->ur[1][i]*s->ur[1][i] + s->ur[2][i]*s->ur[2][i];
        double b2 = s->br[0][i]*s->br[0][i] + s->br[1][i]*s->br[1][i] + s->br[2][i]*s->br[2][i];
        if (u2 > umax2) umax2 = u2;
        if (b2 > bmax2) bmax2 = b2;
    }
    d->u_max = sqrt(umax2);
    d->b_max = sqrt(bmax2);

    /* Exact 3D shell transfers & fluxes: separate Reynolds (u.u), Lorentz (b.b), and induction (u x b) */
    d->T_ub_tot = 0.0;
    d->k_stretch = NAN;
    if (do_transfers) {
        /* 1. Reynolds stress u_i u_j -> Tuu_s */
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < nr; i++) {
            s->wr[0][i] = s->ur[0][i]*s->ur[0][i];
            s->wr[1][i] = s->ur[1][i]*s->ur[1][i];
            s->wr[2][i] = s->ur[2][i]*s->ur[2][i];
        }
        r2c_scaled(s, s->wr[0], s->sk[0]); r2c_scaled(s, s->wr[1], s->sk[1]); r2c_scaled(s, s->wr[2], s->sk[2]);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < nr; i++) {
            s->wr[0][i] = s->ur[0][i]*s->ur[1][i];
            s->wr[1][i] = s->ur[0][i]*s->ur[2][i];
            s->wr[2][i] = s->ur[1][i]*s->ur[2][i];
        }
        r2c_scaled(s, s->wr[0], s->sk[3]); r2c_scaled(s, s->wr[1], s->sk[4]); r2c_scaled(s, s->wr[2], s->sk[5]);

        for (int ix = 0; ix < N; ix++) {
            int kx = k_wrap(ix, N);
            for (int iy = 0; iy < N; iy++) {
                int ky = k_wrap(iy, N);
                for (int iz = 0; iz < NZC; iz++) {
                    int kz = iz;
                    int k2 = kx*kx + ky*ky + kz*kz;
                    if (k2 == 0 || k2 > kd2) continue;
                    size_t id = idx_c(N, NZC, ix, iy, iz);
                    double w = (kz == 0 || (N % 2 == 0 && kz == N / 2)) ? 1.0 : 2.0;
                    int sh = (int)floor(sqrt((double)k2) + 0.5);
                    if (sh >= ns) sh = ns - 1;
                    double nx_r =  kx*s->sk[0][id][1] + ky*s->sk[3][id][1] + kz*s->sk[4][id][1];
                    double nx_i = -(kx*s->sk[0][id][0] + ky*s->sk[3][id][0] + kz*s->sk[4][id][0]);
                    double ny_r =  kx*s->sk[3][id][1] + ky*s->sk[1][id][1] + kz*s->sk[5][id][1];
                    double ny_i = -(kx*s->sk[3][id][0] + ky*s->sk[1][id][0] + kz*s->sk[5][id][0]);
                    double nz_r =  kx*s->sk[4][id][1] + ky*s->sk[5][id][1] + kz*s->sk[2][id][1];
                    double nz_i = -(kx*s->sk[4][id][0] + ky*s->sk[5][id][0] + kz*s->sk[2][id][0]);
                    /* Since u is solenoidal, u* . P(N) = u* . N! */
                    double t = w * (s->uk[0][id][0]*nx_r + s->uk[0][id][1]*nx_i
                                  + s->uk[1][id][0]*ny_r + s->uk[1][id][1]*ny_i
                                  + s->uk[2][id][0]*nz_r + s->uk[2][id][1]*nz_i);
                    d->Tuu_s[sh] += t;
                }
            }
        }

        /* 2. Maxwell stress +b_i b_j -> Tbu_s (Lorentz work on u; -Tbu_s is velocity-to-magnetic stretching!) */
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < nr; i++) {
            s->wr[0][i] = s->br[0][i]*s->br[0][i];
            s->wr[1][i] = s->br[1][i]*s->br[1][i];
            s->wr[2][i] = s->br[2][i]*s->br[2][i];
        }
        r2c_scaled(s, s->wr[0], s->sk[0]); r2c_scaled(s, s->wr[1], s->sk[1]); r2c_scaled(s, s->wr[2], s->sk[2]);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < nr; i++) {
            s->wr[0][i] = s->br[0][i]*s->br[1][i];
            s->wr[1][i] = s->br[0][i]*s->br[2][i];
            s->wr[2][i] = s->br[1][i]*s->br[2][i];
        }
        r2c_scaled(s, s->wr[0], s->sk[3]); r2c_scaled(s, s->wr[1], s->sk[4]); r2c_scaled(s, s->wr[2], s->sk[5]);
        /* 3. EMF u x b -> Tind_s */
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < nr; i++) {
            s->wr[0][i] = s->ur[1][i]*s->br[2][i] - s->ur[2][i]*s->br[1][i];
            s->wr[1][i] = s->ur[2][i]*s->br[0][i] - s->ur[0][i]*s->br[2][i];
            s->wr[2][i] = s->ur[0][i]*s->br[1][i] - s->ur[1][i]*s->br[0][i];
        }
        r2c_scaled(s, s->wr[0], s->ek[0]); r2c_scaled(s, s->wr[1], s->ek[1]); r2c_scaled(s, s->wr[2], s->ek[2]);

        for (int ix = 0; ix < N; ix++) {
            int kx = k_wrap(ix, N);
            for (int iy = 0; iy < N; iy++) {
                int ky = k_wrap(iy, N);
                for (int iz = 0; iz < NZC; iz++) {
                    int kz = iz;
                    int k2 = kx*kx + ky*ky + kz*kz;
                    if (k2 == 0 || k2 > kd2) continue;
                    size_t id = idx_c(N, NZC, ix, iy, iz);
                    double w = (kz == 0 || (N % 2 == 0 && kz == N / 2)) ? 1.0 : 2.0;
                    int sh = (int)floor(sqrt((double)k2) + 0.5);
                    if (sh >= ns) sh = ns - 1;
                    /* Lorentz force +i k_j (b_i b_j) = (-k_j Im, +k_j Re) */
                    double lx_r = -(kx*s->sk[0][id][1] + ky*s->sk[3][id][1] + kz*s->sk[4][id][1]);
                    double lx_i =  (kx*s->sk[0][id][0] + ky*s->sk[3][id][0] + kz*s->sk[4][id][0]);
                    double ly_r = -(kx*s->sk[3][id][1] + ky*s->sk[1][id][1] + kz*s->sk[5][id][1]);
                    double ly_i =  (kx*s->sk[3][id][0] + ky*s->sk[1][id][0] + kz*s->sk[5][id][0]);
                    double lz_r = -(kx*s->sk[4][id][1] + ky*s->sk[5][id][1] + kz*s->sk[2][id][1]);
                    double lz_i =  (kx*s->sk[4][id][0] + ky*s->sk[5][id][0] + kz*s->sk[2][id][0]);
                    d->Tbu_s[sh] += w * (s->uk[0][id][0]*lx_r + s->uk[0][id][1]*lx_i
                                       + s->uk[1][id][0]*ly_r + s->uk[1][id][1]*ly_i
                                       + s->uk[2][id][0]*lz_r + s->uk[2][id][1]*lz_i);

                    double ex_r=s->ek[0][id][0], ex_i=s->ek[0][id][1];
                    double ey_r=s->ek[1][id][0], ey_i=s->ek[1][id][1];
                    double ez_r=s->ek[2][id][0], ez_i=s->ek[2][id][1];
                    double bx_r = -(ky*ez_i - kz*ey_i), bx_i = (ky*ez_r - kz*ey_r);
                    double by_r = -(kz*ex_i - kx*ez_i), by_i = (kz*ex_r - kx*ez_r);
                    double bz_r = -(kx*ey_i - ky*ex_i), bz_i = (kx*ey_r - ky*ex_r);
                    d->Tind_s[sh] += w * (s->bk[0][id][0]*bx_r + s->bk[0][id][1]*bx_i
                                        + s->bk[1][id][0]*by_r + s->bk[1][id][1]*by_i
                                        + s->bk[2][id][0]*bz_r + s->bk[2][id][1]*bz_i);
                }
            }
        }

        double pk = 0.0, pt = 0.0, tub = 0.0, ks_num = 0.0, ks_den = 0.0;
        for (int sh = 0; sh < ns; sh++) {
            pk -= d->Tuu_s[sh];
            pt -= (d->Tuu_s[sh] + d->Tbu_s[sh] + d->Tind_s[sh]);
            d->PiK_s[sh] = pk;
            d->Pitot_s[sh] = pt;
            tub += d->Tind_s[sh];
            double ext = -d->Tbu_s[sh];
            if (ext > 0.0 && sh > 0) {
                ks_num += (double)sh * ext;
                ks_den += ext;
            }
        }
        d->T_ub_tot = tub;
        d->k_stretch = (ks_den > 1e-30) ? (ks_num / ks_den) : NAN;
    }

    /* 3D Folded-field geometry (Schekochihin+04):
     *   j = curl(b) -> wr[0..2]
     *   g = (b.grad)b -> gr[0..2] via EXACT spectral derivatives d_m b_c (exact to 1e-16, zero aliasing!) */
    d->k_par = d->k_BxJ = d->k_BdJ = d->fold_ratio = d->rho_kB = d->slope_kB = d->kurt_B = NAN;
    if (do_geometry && EM > 1e-28) {
        /* 1. Compute j = i k x b -> store in ek[0..2] -> c2r into wr[0..2] */
        #pragma omp parallel for collapse(2) schedule(static)
        for (int ix = 0; ix < N; ix++) {
            for (int iy = 0; iy < N; iy++) {
                int kx = k_wrap(ix, N), ky = k_wrap(iy, N);
                for (int iz = 0; iz < NZC; iz++) {
                    int kz = iz;
                    size_t id = idx_c(N, NZC, ix, iy, iz);
                    double bxr=s->bk[0][id][0], bxi=s->bk[0][id][1];
                    double byr=s->bk[1][id][0], byi=s->bk[1][id][1];
                    double bzr=s->bk[2][id][0], bzi=s->bk[2][id][1];
                    s->ek[0][id][0] = -(ky*bzi - kz*byi); s->ek[0][id][1] = (ky*bzr - kz*byr);
                    s->ek[1][id][0] = -(kz*bxi - kx*bzi); s->ek[1][id][1] = (kz*bxr - kx*bzr);
                    s->ek[2][id][0] = -(kx*byi - ky*bxi); s->ek[2][id][1] = (kx*byr - ky*bxr);
                }
            }
        }
        for (int c = 0; c < 3; c++) c2r_safe(s, s->ek[c], s->wr[c]); /* wr = j */

        /* 2. Exact spectral derivatives d_m b_c -> gr[c] = bx*d_x(b_c) + by*d_y(b_c) + bz*d_z(b_c) */
        for (int c = 0; c < 3; c++) {
            for (int m = 0; m < 3; m++) {
                #pragma omp parallel for collapse(2) schedule(static)
                for (int ix = 0; ix < N; ix++) {
                    for (int iy = 0; iy < N; iy++) {
                        int kx = k_wrap(ix, N), ky = k_wrap(iy, N);
                        for (int iz = 0; iz < NZC; iz++) {
                            int kz = iz;
                            int km = (m == 0) ? kx : ((m == 1) ? ky : kz);
                            size_t id = idx_c(N, NZC, ix, iy, iz);
                            /* i * km * bk[c] = (-km * Im, +km * Re) */
                            s->tmp_c[id][0] = -(double)km * s->bk[c][id][1];
                            s->tmp_c[id][1] =  (double)km * s->bk[c][id][0];
                        }
                    }
                }
                fftw_execute_dft_c2r(s->plan_c2r, s->tmp_c, s->ur[m]); /* ur[m] = d_m b_c */
            }
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < nr; i++) {
                s->gr[c][i] = s->br[0][i]*s->ur[0][i] + s->br[1][i]*s->ur[1][i] + s->br[2][i]*s->ur[2][i];
            }
        }

        /* Now at every grid point: b = br, j = wr, g = (b.grad)b = gr! */
        double sum_b4 = 0.0, sum_g2 = 0.0, sum_BxJ2 = 0.0, sum_BdJ2 = 0.0;
        double sum_bx2 = 0.0, sum_bx4 = 0.0;
        double s_x = 0.0, s_y = 0.0, s_xx = 0.0, s_yy = 0.0, s_xy = 0.0;
        double cnt_k = 0.0;
        double b_rms_loc = sqrt(2.0 * EM);
        double b_thresh = 0.05 * b_rms_loc;

        #pragma omp parallel for reduction(+:sum_b4,sum_g2,sum_BxJ2,sum_BdJ2,sum_bx2,sum_bx4,s_x,s_y,s_xx,s_yy,s_xy,cnt_k) schedule(static)
        for (size_t i = 0; i < nr; i++) {
            double bx = s->br[0][i], by = s->br[1][i], bz = s->br[2][i];
            double jx = s->wr[0][i], jy = s->wr[1][i], jz = s->wr[2][i];
            double b2 = bx*bx + by*by + bz*bz;
            sum_b4 += b2 * b2;
            sum_bx2 += bx*bx + by*by + bz*bz;
            sum_bx4 += bx*bx*bx*bx + by*by*by*by + bz*bz*bz*bz;

            double cx = by*jz - bz*jy, cy = bz*jx - bx*jz, cz = bx*jy - by*jx; /* b x j */
            double bdj = bx*jx + by*jy + bz*jz;
            sum_BxJ2 += cx*cx + cy*cy + cz*cz;
            sum_BdJ2 += bdj*bdj;

            double gx = s->gr[0][i], gy = s->gr[1][i], gz = s->gr[2][i];
            sum_g2 += gx*gx + gy*gy + gz*gz;

            double babs = sqrt(b2);
            if (babs > b_thresh) {
                /* Curvature vector K = (g - b*(b.g)/b^2) / b^2 */
                double bg = (bx*gx + by*gy + bz*gz) / b2;
                double kx_v = (gx - bx*bg) / b2;
                double ky_v = (gy - by*bg) / b2;
                double kz_v = (gz - bz*bg) / b2;
                double kap = sqrt(kx_v*kx_v + ky_v*ky_v + kz_v*kz_v);
                if (kap > 1e-12) {
                    double lx = log(babs / b_rms_loc);
                    double ly = log(kap);
                    s_x += lx; s_y += ly;
                    s_xx += lx*lx; s_yy += ly*ly; s_xy += lx*ly;
                    cnt_k += 1.0;
                }
            }
        }
        d->k_par = sqrt(sum_g2 / sum_b4);
        d->k_BxJ = sqrt(sum_BxJ2 / sum_b4);
        d->k_BdJ = sqrt(sum_BdJ2 / sum_b4);
        d->fold_ratio = d->k_BxJ / (d->k_par + 1e-30);
        double m2_c = sum_bx2 / (3.0 * (double)nr);
        double m4_c = sum_bx4 / (3.0 * (double)nr);
        d->kurt_B = m4_c / (m2_c * m2_c + 1e-30);
        if (cnt_k > 10.0) {
            double mx = s_x / cnt_k, my = s_y / cnt_k;
            double vx = s_xx / cnt_k - mx * mx;
            double vy = s_yy / cnt_k - my * my;
            double cov = s_xy / cnt_k - mx * my;
            d->rho_kB = cov / sqrt(vx * vy + 1e-30);
            d->slope_kB = cov / (vx + 1e-30);
        }
    }
}

/* Built-in exact verification suite */
static int run_validation(int nthreads, const char *json_out) {
    printf("=== 3D MHD DNS Built-in Validation Suite (threads=%d) ===\n", nthreads);
    DNSState s;
    dns_init(&s, 32, nthreads, FFTW_ESTIMATE);
    int ns = s.kdeal + 2;
    DiagOut d;
    d.EK_s = calloc(ns, sizeof(double)); d.EM_s = calloc(ns, sizeof(double));
    d.Tuu_s = calloc(ns, sizeof(double)); d.Tbu_s = calloc(ns, sizeof(double));
    d.Tind_s = calloc(ns, sizeof(double)); d.PiK_s = calloc(ns, sizeof(double));
    d.Pitot_s = calloc(ns, sizeof(double));

    /* 1. Inviscid energy conservation & O(dt^3) temporal convergence */
    double dE_dt1 = 0.0, dE_dt2 = 0.0, max_div_u = 0.0, max_div_b = 0.0;
    double dts[2] = {0.002, 0.001};
    double rel_errs[2] = {0.0, 0.0};
    for (int m = 0; m < 2; m++) {
        init_random_field(&s, s.uk, 1.0, 5.0, 0.5, 12345ULL);
        init_random_field(&s, s.bk, 1.0, 5.0, 0.5, 67890ULL);
        compute_diagnostics(&s, 0.0, 0.0, 0, 1, &d);
        double E0 = d.EK + d.EM;
        int nsteps = (int)round(0.2 / dts[m]);
        for (int st = 0; st < nsteps; st++) step_if_rk2(&s, dts[m], 0.0, 0.0, 0.0, 0);
        compute_diagnostics(&s, 0.0, 0.0, 0, 0, &d);
        double E1 = d.EK + d.EM;
        rel_errs[m] = fabs(E1 - E0) / E0;
        if (m == 1) {
            /* Check exact solenoidality max|k.u|, max|k.b| */
            for (int ix = 0; ix < s.N; ix++) {
                int kx = k_wrap(ix, s.N);
                for (int iy = 0; iy < s.N; iy++) {
                    int ky = k_wrap(iy, s.N);
                    for (int iz = 0; iz < s.NZC; iz++) {
                        int kz = iz;
                        size_t id = idx_c(s.N, s.NZC, ix, iy, iz);
                        double dur = kx*s.uk[0][id][0]+ky*s.uk[1][id][0]+kz*s.uk[2][id][0];
                        double dui = kx*s.uk[0][id][1]+ky*s.uk[1][id][1]+kz*s.uk[2][id][1];
                        double dbr = kx*s.bk[0][id][0]+ky*s.bk[1][id][0]+kz*s.bk[2][id][0];
                        double dbi = kx*s.bk[0][id][1]+ky*s.bk[1][id][1]+kz*s.bk[2][id][1];
                        double du = hypot(dur, dui), db = hypot(dbr, dbi);
                        if (du > max_div_u) max_div_u = du;
                        if (db > max_div_b) max_div_b = db;
                    }
                }
            }
        }
    }
    dE_dt1 = rel_errs[0]; dE_dt2 = rel_errs[1];
    double rk_order = log2(dE_dt1 / (dE_dt2 + 1e-30));
    printf("  1. Inviscid conservation (T=0.2): rel_dE(dt=2e-3)=%.3e, rel_dE(dt=1e-3)=%.3e (ratio=%.2f, order=%.2f), max|div u|=%.2e, max|div b|=%.2e\n",
           dE_dt1, dE_dt2, dE_dt1 / dE_dt2, rk_order, max_div_u, max_div_b);

    /* 2. Exact Linear Alfven Wave Dispersion Test: B0 = 1.0 z-hat, u_x(z,0) = eps*cos(2z), omega = k_z B0 = 2 */
    for (int c = 0; c < 3; c++) {
        memset(s.uk[c], 0, sizeof(fftw_complex) * s.nc);
        memset(s.bk[c], 0, sizeof(fftw_complex) * s.nc);
    }
    double eps_aw = 1e-4;
    s.bk[2][idx_c(s.N, s.NZC, 0, 0, 0)][0] = 1.0; /* B0_z = 1.0 */
    s.uk[0][idx_c(s.N, s.NZC, 0, 0, 2)][0] = 0.5 * eps_aw; /* cos(2z) */
    double T_full = 3.14159265358979323846; /* full period T = 2*pi/omega = pi */
    int n_aw = 1000;
    double dt_aw = T_full / (double)n_aw;
    double ux_quarter = 0.0, bx_quarter = 0.0;
    for (int st = 0; st < n_aw; st++) {
        step_if_rk2(&s, dt_aw, 0.0, 0.0, 0.0, 0);
        if (st == n_aw / 4 - 1) {
            ux_quarter = s.uk[0][idx_c(s.N, s.NZC, 0, 0, 2)][0];
            bx_quarter = s.bk[0][idx_c(s.N, s.NZC, 0, 0, 2)][1];
        }
    }
    double ux_full = s.uk[0][idx_c(s.N, s.NZC, 0, 0, 2)][0];
    double alfven_err_full = fabs(ux_full / (0.5 * eps_aw) - 1.0);
    double alfven_err_qtr = fabs(fabs(bx_quarter) / (0.5 * eps_aw) - 1.0);
    printf("  2a. Exact linear Alfven wave (k_z=2, B0=1, T=pi): full_period_err=%.3e, quarter_bx_err=%.3e\n",
           alfven_err_full, alfven_err_qtr);

    /* 2b. Exact Straight Folded Sheet Geometry Test: b_x = cos(7*y) -> exact k_par = 0, k_BxJ = 7/sqrt(3) = 4.041452 */
    for (int c = 0; c < 3; c++) {
        memset(s.uk[c], 0, sizeof(fftw_complex) * s.nc);
        memset(s.bk[c], 0, sizeof(fftw_complex) * s.nc);
    }
    s.bk[0][idx_c(s.N, s.NZC, 0, 7, 0)][0] = 0.5;
    s.bk[0][idx_c(s.N, s.NZC, 0, s.N - 7, 0)][0] = 0.5;
    compute_diagnostics(&s, 0.0, 0.0, 1, 0, &d);
    double sheet_kpar = d.k_par;
    double sheet_kBxJ_err = fabs(d.k_BxJ / (7.0 / sqrt(3.0)) - 1.0);
    printf("  2b. Exact straight folded sheet b_x=cos(7y): k_par=%.3e (exact 0), k_BxJ=%.6f (err=%.3e)\n",
           sheet_kpar, d.k_BxJ, sheet_kBxJ_err);

    /* 3. Exact Galerkin transfer conservation & isotropic Gaussian random B geometry baseline */
    init_random_field(&s, s.uk, 1.0, 8.0, 1.0, 11111ULL);
    init_random_field(&s, s.bk, 2.0, 10.0, 0.5, 22222ULL);
    compute_diagnostics(&s, 0.0, 0.0, 1, 1, &d);
    double sum_tuu = 0.0, sum_abs_tuu = 0.0, sum_mhd = 0.0, sum_abs_mhd = 0.0;
    for (int sh = 0; sh < ns; sh++) {
        sum_tuu += d.Tuu_s[sh]; sum_abs_tuu += fabs(d.Tuu_s[sh]);
        sum_mhd += d.Tbu_s[sh] + d.Tind_s[sh];
        sum_abs_mhd += fabs(d.Tbu_s[sh]) + fabs(d.Tind_s[sh]);
    }
    double tuu_err = fabs(sum_tuu) / (sum_abs_tuu + 1e-30);
    double mhd_err = fabs(sum_mhd) / (sum_abs_mhd + 1e-30);
    printf("  3a. Exact Galerkin transfer conservation: |sum Tuu|/sum|Tuu|=%.3e, |sum(Tbu+Tind)|/sum=%.3e\n", tuu_err, mhd_err);
    printf("  3b. Isotropic Gaussian random B baseline: k_par=%.3f, k_BxJ=%.3f, k_BdJ=%.3f, k_rms=%.3f, fold_ratio=%.3f, rho_kB=%.4f, slope_kB=%.4f, kurt_B=%.3f\n",
           d.k_par, d.k_BxJ, d.k_BdJ, d.k_rms_b, d.fold_ratio, d.rho_kB, d.slope_kB, d.kurt_B);
    double gauss_kpar=d.k_par, gauss_kBxJ=d.k_BxJ, gauss_kBdJ=d.k_BdJ, gauss_krms=d.k_rms_b;
    double gauss_fold=d.fold_ratio, gauss_rho=d.rho_kB, gauss_slope=d.slope_kB, gauss_kurt=d.kurt_B;

    /* 4. Exact Linear Viscous & Resistive Decay Check: single mode k=(2,0,0), u=(0,1,0)*cos(2x), b=(0,0,1)*cos(2x) */
    for (int c = 0; c < 3; c++) {
        memset(s.uk[c], 0, sizeof(fftw_complex) * s.nc);
        memset(s.bk[c], 0, sizeof(fftw_complex) * s.nc);
    }
    s.uk[1][idx_c(s.N, s.NZC, 2, 0, 0)][0] = 0.5;
    s.uk[1][idx_c(s.N, s.NZC, s.N - 2, 0, 0)][0] = 0.5;
    s.bk[2][idx_c(s.N, s.NZC, 2, 0, 0)][0] = 0.5;
    s.bk[2][idx_c(s.N, s.NZC, s.N - 2, 0, 0)][0] = 0.5;
    compute_diagnostics(&s, 0.05, 0.02, 0, 0, &d);
    double EK0_d = d.EK, EM0_d = d.EM;
    for (int st = 0; st < 100; st++) step_if_rk2(&s, 0.01, 0.05, 0.02, 0.0, 0);
    compute_diagnostics(&s, 0.05, 0.02, 0, 0, &d);
    double err_nu = fabs(d.EK / (EK0_d * exp(-2.0 * 0.05 * 4.0 * 1.0)) - 1.0);
    double err_eta = fabs(d.EM / (EM0_d * exp(-2.0 * 0.02 * 4.0 * 1.0)) - 1.0);
    printf("  4. Exact linear viscous/resistive decay (k=2, T=1.0): err_EK=%.3e, err_EM=%.3e\n", err_nu, err_eta);

    /* 5. Exact zero-helicity constant-power forcing check */
    init_random_field(&s, s.uk, 1.5, 2.5, 0.5, 33333ULL);
    eval_rhs(&s, s.uk, s.bk, s.nu1, s.nb1, 1.0, 1);
    double eps_meas = 0.0, hel_meas = 0.0;
    for (int ix = 0; ix < s.N; ix++) {
        int kx = k_wrap(ix, s.N);
        for (int iy = 0; iy < s.N; iy++) {
            int ky = k_wrap(iy, s.N);
            for (int iz = 0; iz < s.NZC; iz++) {
                int kz = iz;
                int k2 = kx*kx + ky*ky + kz*kz;
                if (k2 < 3 || k2 > 6) continue;
                size_t id = idx_c(s.N, s.NZC, ix, iy, iz);
                double w = (kz == 0) ? 1.0 : 2.0;
                /* Subtract pure advection (eps_in=0) to isolate forcing power & helicity */
                eps_meas += w * (s.uk[0][id][0]*s.nu1[0][id][0] + s.uk[0][id][1]*s.nu1[0][id][1]
                               + s.uk[1][id][0]*s.nu1[1][id][0] + s.uk[1][id][1]*s.nu1[1][id][1]
                               + s.uk[2][id][0]*s.nu1[2][id][0] + s.uk[2][id][1]*s.nu1[2][id][1]);
            }
        }
    }
    /* Compute exact total u.N (including advection which sums to 0 over all k!) */
    double eps_tot_meas = 0.0, hel_tot_meas = 0.0;
    for (int ix = 0; ix < s.N; ix++) {
        int kx = k_wrap(ix, s.N);
        for (int iy = 0; iy < s.N; iy++) {
            int ky = k_wrap(iy, s.N);
            for (int iz = 0; iz < s.NZC; iz++) {
                int kz = iz;
                int k2 = kx*kx + ky*ky + kz*kz;
                if (k2 == 0 || k2 > s.kdeal * s.kdeal) continue;
                size_t id = idx_c(s.N, s.NZC, ix, iy, iz);
                double w = (kz == 0) ? 1.0 : 2.0;
                eps_tot_meas += w * (s.uk[0][id][0]*s.nu1[0][id][0] + s.uk[0][id][1]*s.nu1[0][id][1]
                                   + s.uk[1][id][0]*s.nu1[1][id][0] + s.uk[1][id][1]*s.nu1[1][id][1]
                                   + s.uk[2][id][0]*s.nu1[2][id][0] + s.uk[2][id][1]*s.nu1[2][id][1]);
                double uxr=s.uk[0][id][0], uxi=s.uk[0][id][1];
                double uyr=s.uk[1][id][0], uyi=s.uk[1][id][1];
                double uzr=s.uk[2][id][0], uzi=s.uk[2][id][1];
                double wxr=-(ky*uzi-kz*uyi), wxi=(ky*uzr-kz*uyr);
                double wyr=-(kz*uxi-kx*uzi), wyi=(kz*uxr-kx*uzr);
                double wzr=-(kx*uyi-ky*uxi), wzi=(kx*uyr-ky*uxr);
                hel_tot_meas += 2.0 * w * (wxr*s.nu1[0][id][0] + wxi*s.nu1[0][id][1]
                                         + wyr*s.nu1[1][id][0] + wyi*s.nu1[1][id][1]
                                         + wzr*s.nu1[2][id][0] + wzi*s.nu1[2][id][1]);
            }
        }
    }
    printf("  5. Exact zero-helicity forcing (eps_in=1.0): meas_eps=%.12f, meas_hel_inj=%.3e\n", eps_tot_meas, hel_tot_meas);

    if (json_out) {
        FILE *fp = fopen(json_out, "w");
        if (fp) {
            fprintf(fp, "{\n");
            fprintf(fp, "  \"inviscid_rel_dE_dt2e3\": %.6e,\n", dE_dt1);
            fprintf(fp, "  \"inviscid_rel_dE_dt1e3\": %.6e,\n", dE_dt2);
            fprintf(fp, "  \"rk2_global_order\": %.4f,\n", rk_order);
            fprintf(fp, "  \"max_div_u\": %.6e,\n", max_div_u);
            fprintf(fp, "  \"max_div_b\": %.6e,\n", max_div_b);
            fprintf(fp, "  \"alfven_full_period_err\": %.6e,\n", alfven_err_full);
            fprintf(fp, "  \"alfven_quarter_bx_err\": %.6e,\n", alfven_err_qtr);
            fprintf(fp, "  \"straight_sheet_k_par\": %.6e,\n", sheet_kpar);
            fprintf(fp, "  \"straight_sheet_k_BxJ_rel_err\": %.6e,\n", sheet_kBxJ_err);
            fprintf(fp, "  \"galerkin_Tuu_cons_err\": %.6e,\n", tuu_err);
            fprintf(fp, "  \"galerkin_MHD_cons_err\": %.6e,\n", mhd_err);
            fprintf(fp, "  \"linear_decay_err_EK\": %.6e,\n", err_nu);
            fprintf(fp, "  \"linear_decay_err_EM\": %.6e,\n", err_eta);
            fprintf(fp, "  \"forcing_eps_meas\": %.12f,\n", eps_tot_meas);
            fprintf(fp, "  \"forcing_hel_inj\": %.6e,\n", hel_tot_meas);
            fprintf(fp, "  \"gaussian_baseline\": {\"k_par\": %.4f, \"k_BxJ\": %.4f, \"k_BdJ\": %.4f, \"k_rms\": %.4f, \"fold_ratio\": %.4f, \"rho_kB\": %.4f, \"slope_kB\": %.4f, \"kurt_B\": %.4f}\n",
                    gauss_kpar, gauss_kBxJ, gauss_kBdJ, gauss_krms, gauss_fold, gauss_rho, gauss_slope, gauss_kurt);
            fprintf(fp, "}\n");
            fclose(fp);
        }
    }
    free(d.EK_s); free(d.EM_s); free(d.Tuu_s); free(d.Tbu_s); free(d.Tind_s); free(d.PiK_s); free(d.Pitot_s);
    dns_free(&s);
    (void)ux_quarter; (void)eps_meas; (void)hel_meas;
    return 0;
}

int main(int argc, char **argv) {
    const char *mode = "validate";
    int N = 64;
    double nu = 0.005, eta = 0.005, eps_in = 1.0;
    double dt = 0.005, t_hydro = 5.0, t_end = 25.0, diag_dt = 0.25;
    double em_seed = 1e-4;
    int nthreads = 2;
    const char *out_prefix = ".tmp/PC-004597/dns_run";
    uint64_t seed = 42ULL;

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--mode") && i + 1 < argc) mode = argv[++i];
        else if (!strcmp(argv[i], "--N") && i + 1 < argc) N = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--nu") && i + 1 < argc) nu = atof(argv[++i]);
        else if (!strcmp(argv[i], "--eta") && i + 1 < argc) eta = atof(argv[++i]);
        else if (!strcmp(argv[i], "--eps") && i + 1 < argc) eps_in = atof(argv[++i]);
        else if (!strcmp(argv[i], "--dt") && i + 1 < argc) dt = atof(argv[++i]);
        else if (!strcmp(argv[i], "--t_hydro") && i + 1 < argc) t_hydro = atof(argv[++i]);
        else if (!strcmp(argv[i], "--t_end") && i + 1 < argc) t_end = atof(argv[++i]);
        else if (!strcmp(argv[i], "--diag_dt") && i + 1 < argc) diag_dt = atof(argv[++i]);
        else if (!strcmp(argv[i], "--em_seed") && i + 1 < argc) em_seed = atof(argv[++i]);
        else if (!strcmp(argv[i], "--threads") && i + 1 < argc) nthreads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--out") && i + 1 < argc) out_prefix = argv[++i];
        else if (!strcmp(argv[i], "--seed") && i + 1 < argc) seed = (uint64_t)atoll(argv[++i]);
    }
    if (nthreads > 2) nthreads = 2; /* Enforce strict 2-core swarm cap! */
    omp_set_num_threads(nthreads);

    if (!strcmp(mode, "validate")) {
        return run_validation(nthreads, out_prefix);
    }

    double t_wall0 = omp_get_wtime();
    DNSState s;
    dns_init(&s, N, nthreads, FFTW_MEASURE);
    init_random_field(&s, s.uk, 1.5, 3.5, 1.0, seed);

    int ns = s.kdeal + 2;
    DiagOut d;
    d.EK_s = calloc(ns, sizeof(double)); d.EM_s = calloc(ns, sizeof(double));
    d.Tuu_s = calloc(ns, sizeof(double)); d.Tbu_s = calloc(ns, sizeof(double));
    d.Tind_s = calloc(ns, sizeof(double)); d.PiK_s = calloc(ns, sizeof(double));
    d.Pitot_s = calloc(ns, sizeof(double));

    char csv_path[512], spec_path[512];
    snprintf(csv_path, sizeof(csv_path), "%s_ts.csv", out_prefix);
    snprintf(spec_path, sizeof(spec_path), "%s_spectra.json", out_prefix);
    FILE *fcsv = fopen(csv_path, "w");
    fprintf(fcsv, "t,EK,EM,chi,eps_V,eps_M,T_ub,dEM_dt,zeta,Re,Rm,k_V,k_M,k_rms_b,k_stretch,k_eq,k_par,k_BxJ,k_BdJ,fold_ratio,rho_kB,slope_kB,kurt_B,H_K_rel,u_max,b_max,cfl\n");

    FILE *fspec = fopen(spec_path, "w");
    fprintf(fspec, "{\n  \"N\": %d, \"nu\": %.8g, \"eta\": %.8g, \"Pm\": %.6g, \"eps_in\": %.6g, \"dt\": %.6g, \"kdeal\": %d,\n  \"snapshots\": [\n",
            N, nu, eta, nu / eta, eps_in, dt, s.kdeal);
    int n_snaps = 0;

    int n_hyd = (int)round(t_hydro / dt);
    int n_mhd = (int)round((t_end - t_hydro) / dt);
    int diag_stride = (int)round(diag_dt / dt);
    if (diag_stride < 1) diag_stride = 1;

    printf("=== 3D MHD DNS: N=%d^3 nu=%.4g eta=%.4g Pm=%.3g dt=%.4g t_hyd=%.2f t_end=%.2f threads=%d ===\n",
           N, nu, eta, nu / eta, dt, t_hydro, t_end, nthreads);
    fflush(stdout);

    /* Phase 1: Pure hydrodynamic spinup */
    for (int st = 0; st < n_hyd; st++) {
        step_if_rk2(&s, dt, nu, eta, eps_in, 1);
    }
    compute_diagnostics(&s, nu, eta, 0, 1, &d);
    double u_rms_h = sqrt(2.0 * d.EK);
    printf("  Hydro steady state (t=%.2f): EK=%.4f, eps_V=%.4f, k_V=%.3f, Re=%.1f, u_max=%.2f\n",
           t_hydro, d.EK, d.eps_V, d.k_V, u_rms_h / (nu * d.k_V), d.u_max);
    fflush(stdout);

    /* Phase 2: Seed weak nonhelical isotropic magnetic field */
    init_random_field(&s, s.bk, 2.0, 6.0, em_seed * d.EK, seed + 99991ULL);

    /* Track key regime snapshots for full spectra/flux JSON:
     *   0: kinematic (chi ~ 1e-3), 1: early NL (chi ~ 0.05), 2: mid NL (chi ~ 0.15),
     *   3: late NL (chi ~ 0.30), 4: saturated (final step) */
    int snap_saved[5] = {0, 0, 0, 0, 0};
    double snap_chi_thr[4] = {2e-3, 0.05, 0.15, 0.30};

    double t_now = t_hydro;
    for (int st = 0; st <= n_mhd; st++) {
        if (st % diag_stride == 0 || st == n_mhd) {
            int want_full = (st % (2 * diag_stride) == 0 || st == n_mhd);
            compute_diagnostics(&s, nu, eta, want_full, 1, &d);
            double u_rms = sqrt(2.0 * d.EK);
            double Re = u_rms / (nu * d.k_V + 1e-30);
            double Rm = u_rms / (eta * d.k_V + 1e-30);
            double chi = d.EM / (d.EK + 1e-30);
            double dEM_dt = d.T_ub_tot - d.eps_M;
            double zeta = dEM_dt / eps_in;
            double h_rel = fabs(d.H_K) / (2.0 * d.k_V * d.EK + 1e-30);
            double cfl = (d.u_max + d.b_max) * (double)s.kdeal * dt;

            fprintf(fcsv, "%.4f,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.3f,%.3f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4e,%.4f,%.4f,%.4f\n",
                    t_now, d.EK, d.EM, chi, d.eps_V, d.eps_M, d.T_ub_tot, dEM_dt, zeta,
                    Re, Rm, d.k_V, d.k_M, d.k_rms_b, d.k_stretch, d.k_eq,
                    d.k_par, d.k_BxJ, d.k_BdJ, d.fold_ratio, d.rho_kB, d.slope_kB, d.kurt_B,
                    h_rel, d.u_max, d.b_max, cfl);
            fflush(fcsv);

            /* Save full spectral/flux snapshot at milestone regimes + final step */
            int save_idx = -1;
            for (int m = 0; m < 4; m++) {
                if (!snap_saved[m] && chi >= snap_chi_thr[m]) {
                    save_idx = m;
                    snap_saved[m] = 1;
                    break;
                }
            }
            if (st == n_mhd && !snap_saved[4]) { save_idx = 4; snap_saved[4] = 1; }
            if (save_idx >= 0) {
                if (!want_full) compute_diagnostics(&s, nu, eta, 1, 1, &d);
                if (n_snaps > 0) fprintf(fspec, ",\n");
                fprintf(fspec, "    {\"tag\": %d, \"t\": %.4f, \"EK\": %.6e, \"EM\": %.6e, \"chi\": %.6e, \"eps_V\": %.6e, \"eps_M\": %.6e, \"T_ub\": %.6e, \"zeta\": %.6e, \"Re\": %.2f, \"Rm\": %.2f, \"k_V\": %.4f, \"k_M\": %.4f, \"k_stretch\": %.4f, \"k_par\": %.4f, \"k_BxJ\": %.4f, \"k_BdJ\": %.4f, \"k_rms_b\": %.4f, \"fold_ratio\": %.4f, \"rho_kB\": %.4f, \"slope_kB\": %.4f, \"kurt_B\": %.4f",
                        save_idx, t_now, d.EK, d.EM, chi, d.eps_V, d.eps_M, d.T_ub_tot, zeta,
                        Re, Rm, d.k_V, d.k_M, isnan(d.k_stretch)?-1.0:d.k_stretch,
                        isnan(d.k_par)?-1.0:d.k_par, isnan(d.k_BxJ)?-1.0:d.k_BxJ,
                        isnan(d.k_BdJ)?-1.0:d.k_BdJ, d.k_rms_b,
                        isnan(d.fold_ratio)?-1.0:d.fold_ratio, isnan(d.rho_kB)?0.0:d.rho_kB,
                        isnan(d.slope_kB)?0.0:d.slope_kB, isnan(d.kurt_B)?0.0:d.kurt_B);
                const char *names[7] = {"EK_k", "EM_k", "Tuu_k", "Tbu_k", "Tind_k", "PiK_k", "Pitot_k"};
                double *ptrs[7] = {d.EK_s, d.EM_s, d.Tuu_s, d.Tbu_s, d.Tind_s, d.PiK_s, d.Pitot_s};
                for (int p = 0; p < 7; p++) {
                    fprintf(fspec, ", \"%s\": [", names[p]);
                    for (int sh = 1; sh < ns; sh++) {
                        fprintf(fspec, "%s%.6e", (sh > 1 ? "," : ""), ptrs[p][sh]);
                    }
                    fprintf(fspec, "]");
                }
                fprintf(fspec, "}");
                fflush(fspec);
                n_snaps++;
            }

            if (st % (8 * diag_stride) == 0 || st == n_mhd) {
                printf("  t=%6.2f EK=%.4f EM=%.4e chi=%.4f zeta=%+.4f Re=%6.1f Rm=%6.1f kM/kV=%.2f fold=%.2f rho_kB=%.2f cfl=%.3f\n",
                       t_now, d.EK, d.EM, chi, zeta, Re, Rm, d.k_M / (d.k_V + 1e-30),
                       isnan(d.fold_ratio)?0.0:d.fold_ratio, isnan(d.rho_kB)?0.0:d.rho_kB, cfl);
                fflush(stdout);
            }
        }
        if (st < n_mhd) {
            step_if_rk2(&s, dt, nu, eta, eps_in, 0);
            t_now += dt;
        }
    }

    fprintf(fspec, "\n  ],\n  \"wall_s\": %.2f\n}\n", omp_get_wtime() - t_wall0);
    fclose(fspec);
    fclose(fcsv);
    printf("Done in %.2f s -> %s, %s\n", omp_get_wtime() - t_wall0, csv_path, spec_path);

    free(d.EK_s); free(d.EM_s); free(d.Tuu_s); free(d.Tbu_s); free(d.Tind_s); free(d.PiK_s); free(d.Pitot_s);
    dns_free(&s);
    return 0;
}
