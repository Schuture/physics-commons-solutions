/*
 * hybrid2d.c — 2D3V Quasi-Neutral Hybrid-PIC Solver for Wave-Current-Sheet Interaction
 *
 * Units:
 *   Length:   ion inertial length d_i = c / omega_pi
 *   Time:     inverse ion gyrofrequency Omega_i^{-1}
 *   Velocity: Alfven speed v_A = B_0 / sqrt(mu_0 n_0 m_i)
 *   Density:  n_0, Magnetic field: B_0, Mass/Charge: m_i = q_i = 1
 *
 * Equations:
 *   Ion kinetic equations (Boris push, 2nd-order TSC B-spline shape):
 *     dx_p/dt = v_p,   dv_p/dt = E(x_p) + v_p x B(x_p)
 *   Generalized Ohm's law (massless isothermal electrons, T_e = 0.5*beta_e):
 *     E = -u_i x B + (J x B - grad p_e)/n + eta J - eta4 nabla^2 J
 *     where J = curl B, p_e = n T_e, n = max(n_i, n_floor).
 *   Faraday's law via exact divergence-free representation B = (dAz/dy, -dAz/dx, Bz):
 *     dAz/dt = -Ez,   dBz/dt = -(dEy/dx - dEx/dy)
 *   ensuring div(B) = 0 to machine precision identically!
 *   Spatial derivatives: 4th-order centered finite differences on periodic 2D grid.
 *   Time integration: CAM-CL / predictor-corrector midpoint with RK4 subcycling of
 *   the Hall-Faraday equations for strict whistler CFL stability.
 *
 * Modes (via CLI --mode):
 *   test_icw       : Linear parallel LH-ICW dispersion validation
 *   test_kaw       : Linear oblique KAW dispersion validation
 *   test_harris    : Unperturbed force-free sheet equilibrium & energy conservation
 *   sheet_wave     : Double force-free current sheet + ICW or KAW wave packet
 *   turb2d         : 2D decaying Alfvénic/Hall turbulence +/- superimposed ICWs
 *
 * Build: gcc -O3 -fopenmp -std=c99 hybrid2d.c -o hybrid2d -lm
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

/* Fast deterministic xorshift64* PRNG (thread-local seeded) */
static inline uint64_t rng_next(uint64_t *s) {
    uint64_t x = *s;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    *s = x;
    return x * 2685821657736338717ULL;
}
static inline double rng_uniform(uint64_t *s) {
    return ((rng_next(s) >> 11) * (1.0 / 9007199254740992.0));
}
static inline double rng_normal(uint64_t *s) {
    double u1 = rng_uniform(s);
    if (u1 < 1e-15) u1 = 1e-15;
    double u2 = rng_uniform(s);
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

typedef struct {
    int nx, ny;
    double lx, ly, dx, dy;
    double dt;
    int nsteps;
    int subcycles;
    int diag_every;
    int ppc;
    double beta_i;
    double beta_e;
    double eta;
    double eta4;
    double n_floor;
    int smooth_passes;
    char mode[64];
    char wave_type[32]; /* "none", "icw", "kaw" */
    double dB_wave;
    double kx_wave;
    double ky_wave;
    double delta_sheet;
    double bx0_uniform;
    double v_guide_shear;
    double fpc_tstart;
    double fpc_tend;
    char out_prefix[256];
    uint64_t seed;
} Params;

static inline int wrap(int i, int n) {
    int r = i % n;
    return r < 0 ? r + n : r;
}

static inline int idx2(int ix, int iy, int ny) {
    return ix * ny + iy;
}

/* 4th-order centered periodic derivative in x */
static void deriv_x(const double *f, double *df, int nx, int ny, double dx) {
    const double inv12dx = 1.0 / (12.0 * dx);
    #pragma omp parallel for schedule(static)
    for (int ix = 0; ix < nx; ix++) {
        int im2 = wrap(ix - 2, nx) * ny;
        int im1 = wrap(ix - 1, nx) * ny;
        int ip1 = wrap(ix + 1, nx) * ny;
        int ip2 = wrap(ix + 2, nx) * ny;
        int i0  = ix * ny;
        for (int iy = 0; iy < ny; iy++) {
            df[i0 + iy] = (-f[ip2 + iy] + 8.0 * f[ip1 + iy] - 8.0 * f[im1 + iy] + f[im2 + iy]) * inv12dx;
        }
    }
}

/* 4th-order centered periodic derivative in y */
static void deriv_y(const double *f, double *df, int nx, int ny, double dy) {
    const double inv12dy = 1.0 / (12.0 * dy);
    #pragma omp parallel for schedule(static)
    for (int ix = 0; ix < nx; ix++) {
        int i0 = ix * ny;
        for (int iy = 0; iy < ny; iy++) {
            int jm2 = wrap(iy - 2, ny);
            int jm1 = wrap(iy - 1, ny);
            int jp1 = wrap(iy + 1, ny);
            int jp2 = wrap(iy + 2, ny);
            df[i0 + iy] = (-f[i0 + jp2] + 8.0 * f[i0 + jp1] - 8.0 * f[i0 + jm1] + f[i0 + jm2]) * inv12dy;
        }
    }
}

/* 4th-order Laplacian */
static void laplacian2d(const double *f, double *lap, int nx, int ny, double dx, double dy) {
    const double inv12dx2 = 1.0 / (12.0 * dx * dx);
    const double inv12dy2 = 1.0 / (12.0 * dy * dy);
    #pragma omp parallel for schedule(static)
    for (int ix = 0; ix < nx; ix++) {
        int im2 = wrap(ix - 2, nx) * ny;
        int im1 = wrap(ix - 1, nx) * ny;
        int ip1 = wrap(ix + 1, nx) * ny;
        int ip2 = wrap(ix + 2, nx) * ny;
        int i0  = ix * ny;
        for (int iy = 0; iy < ny; iy++) {
            int jm2 = wrap(iy - 2, ny);
            int jm1 = wrap(iy - 1, ny);
            int jp1 = wrap(iy + 1, ny);
            int jp2 = wrap(iy + 2, ny);
            double d2x = (-f[ip2 + iy] + 16.0 * f[ip1 + iy] - 30.0 * f[i0 + iy] + 16.0 * f[im1 + iy] - f[im2 + iy]) * inv12dx2;
            double d2y = (-f[i0 + jp2] + 16.0 * f[i0 + jp1] - 30.0 * f[i0 + iy] + 16.0 * f[i0 + jm1] - f[i0 + jm2]) * inv12dy2;
            lap[i0 + iy] = d2x + d2y;
        }
    }
}

/* 3-point binomial filter [1,2,1]/4 in x and y for PIC moment noise control */
static void smooth2d(double *f, double *tmp, int nx, int ny, int passes) {
    for (int p = 0; p < passes; p++) {
        #pragma omp parallel for schedule(static)
        for (int ix = 0; ix < nx; ix++) {
            int im1 = wrap(ix - 1, nx) * ny;
            int ip1 = wrap(ix + 1, nx) * ny;
            int i0  = ix * ny;
            for (int iy = 0; iy < ny; iy++) {
                tmp[i0 + iy] = 0.25 * f[im1 + iy] + 0.5 * f[i0 + iy] + 0.25 * f[ip1 + iy];
            }
        }
        #pragma omp parallel for schedule(static)
        for (int ix = 0; ix < nx; ix++) {
            int i0 = ix * ny;
            for (int iy = 0; iy < ny; iy++) {
                int jm1 = wrap(iy - 1, ny);
                int jp1 = wrap(iy + 1, ny);
                f[i0 + iy] = 0.25 * tmp[i0 + jm1] + 0.5 * tmp[i0 + iy] + 0.25 * tmp[i0 + jp1];
            }
        }
    }
}

/* Compute B = (dAz/dy, -dAz/dx, Bz) + B0_mean, and J = curl(B) */
static void compute_B_and_J(
    const double *Az, const double *Bz,
    double Bx0, double By0,
    double *Bx, double *By, double *Jx, double *Jy, double *Jz,
    double *tmp1, double *tmp2,
    int nx, int ny, double dx, double dy)
{
    int N = nx * ny;
    deriv_y(Az, Bx, nx, ny, dy);
    deriv_x(Az, By, nx, ny, dx);
    #pragma omp parallel for schedule(static)
    for (int k = 0; k < N; k++) {
        Bx[k] += Bx0;
        By[k] = -By[k] + By0;
    }
    /* Jx = dBz/dy, Jy = -dBz/dx, Jz = dBy/dx - dBx/dy */
    deriv_y(Bz, Jx, nx, ny, dy);
    deriv_x(Bz, Jy, nx, ny, dx);
    deriv_x(By, tmp1, nx, ny, dx);
    deriv_y(Bx, tmp2, nx, ny, dy);
    #pragma omp parallel for schedule(static)
    for (int k = 0; k < N; k++) {
        Jy[k] = -Jy[k];
        Jz[k] = tmp1[k] - tmp2[k];
    }
}

/* Generalized Ohm's law: E = -u x B + (J x B - grad(p_e))/n + eta J - eta4 nabla^2 J */
static void compute_E(
    const double *ni, const double *ux, const double *uy, const double *uz,
    const double *Bx, const double *By, const double *Bz,
    const double *Jx, const double *Jy, const double *Jz,
    double *Ex, double *Ey, double *Ez,
    double *dpedx, double *dpedy, double *lapJx, double *lapJy, double *lapJz,
    const Params *P)
{
    int nx = P->nx, ny = P->ny, N = nx * ny;
    double Te = 0.5 * P->beta_e;

    deriv_x(ni, dpedx, nx, ny, P->dx);
    deriv_y(ni, dpedy, nx, ny, P->dy);

    if (P->eta4 > 0.0) {
        laplacian2d(Jx, lapJx, nx, ny, P->dx, P->dy);
        laplacian2d(Jy, lapJy, nx, ny, P->dx, P->dy);
        laplacian2d(Jz, lapJz, nx, ny, P->dx, P->dy);
    }

    #pragma omp parallel for schedule(static)
    for (int k = 0; k < N; k++) {
        double n = ni[k] > P->n_floor ? ni[k] : P->n_floor;
        double invn = 1.0 / n;
        /* -u x B */
        double ex = -(uy[k] * Bz[k] - uz[k] * By[k]);
        double ey = -(uz[k] * Bx[k] - ux[k] * Bz[k]);
        double ez = -(ux[k] * By[k] - uy[k] * Bx[k]);
        /* + (J x B)/n */
        ex += (Jy[k] * Bz[k] - Jz[k] * By[k]) * invn;
        ey += (Jz[k] * Bx[k] - Jx[k] * Bz[k]) * invn;
        ez += (Jx[k] * By[k] - Jy[k] * Bx[k]) * invn;
        /* - grad(p_e)/n */
        ex -= Te * dpedx[k] * invn;
        ey -= Te * dpedy[k] * invn;
        /* + eta J - eta4 nabla^2 J */
        ex += P->eta * Jx[k];
        ey += P->eta * Jy[k];
        ez += P->eta * Jz[k];
        if (P->eta4 > 0.0) {
            ex -= P->eta4 * lapJx[k];
            ey -= P->eta4 * lapJy[k];
            ez -= P->eta4 * lapJz[k];
        }
        Ex[k] = ex;
        Ey[k] = ey;
        Ez[k] = ez;
    }
}

/* Fast 2nd-order CIC (bilinear) weights for 0 <= u < n (no floor/modulo overhead!) */
static inline void cic_weights(double u, int n, int *i0, int *i1, double *w0, double *w1) {
    int i = (int)u;
    if (i >= n) i -= n;
    else if (i < 0) i += n;
    double f = u - (double)i;
    int ip = i + 1;
    if (ip == n) ip = 0;
    *i0 = i;  *i1 = ip;
    *w0 = 1.0 - f; *w1 = f;
}

/* Deposit ion moments using fast 4-point CIC (with binomial smoothing gives smooth 2nd-order moments) */
static void deposit_moments(
    const double *px, const double *py,
    const double *vx, const double *vy, const double *vz,
    long long np, double wp,
    double *ni, double *ux, double *uy, double *uz,
    double *Pxx, double *Pyy, double *Pzz, double *Pxy, double *Pxz, double *Pyz,
    int compute_pressure,
    const Params *P, double *tmp_smooth, double *buf)
{
    int nx = P->nx, ny = P->ny, N = nx * ny;
    double invdx = 1.0 / P->dx, invdy = 1.0 / P->dy;
    int nthreads = omp_get_max_threads();
    int ncomp = compute_pressure ? 10 : 4;

    memset(buf, 0, (size_t)nthreads * (size_t)ncomp * (size_t)N * sizeof(double));

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        double *base = buf + (size_t)tid * (size_t)ncomp * (size_t)N;
        double *bn  = base + 0 * N;
        double *bux = base + 1 * N;
        double *buy = base + 2 * N;
        double *buz = base + 3 * N;
        double *bxx = compute_pressure ? base + 4 * N : NULL;
        double *byy = compute_pressure ? base + 5 * N : NULL;
        double *bzz = compute_pressure ? base + 6 * N : NULL;
        double *bxy = compute_pressure ? base + 7 * N : NULL;
        double *bxz = compute_pressure ? base + 8 * N : NULL;
        double *byz = compute_pressure ? base + 9 * N : NULL;

        if (!compute_pressure) {
            #pragma omp for schedule(static)
            for (long long p = 0; p < np; p++) {
                int ix0, ix1, iy0, iy1;
                double wx0, wx1, wy0, wy1;
                cic_weights(px[p] * invdx, nx, &ix0, &ix1, &wx0, &wx1);
                cic_weights(py[p] * invdy, ny, &iy0, &iy1, &wy0, &wy1);
                double vxp = vx[p], vyp = vy[p], vzp = vz[p];
                double w00 = wx0 * wy0 * wp, w01 = wx0 * wy1 * wp;
                double w10 = wx1 * wy0 * wp, w11 = wx1 * wy1 * wp;
                int k00 = ix0 * ny + iy0, k01 = ix0 * ny + iy1;
                int k10 = ix1 * ny + iy0, k11 = ix1 * ny + iy1;
                bn[k00] += w00; bux[k00] += w00*vxp; buy[k00] += w00*vyp; buz[k00] += w00*vzp;
                bn[k01] += w01; bux[k01] += w01*vxp; buy[k01] += w01*vyp; buz[k01] += w01*vzp;
                bn[k10] += w10; bux[k10] += w10*vxp; buy[k10] += w10*vyp; buz[k10] += w10*vzp;
                bn[k11] += w11; bux[k11] += w11*vxp; buy[k11] += w11*vyp; buz[k11] += w11*vzp;
            }
        } else {
            #pragma omp for schedule(static)
            for (long long p = 0; p < np; p++) {
                int ix0, ix1, iy0, iy1;
                double wx0, wx1, wy0, wy1;
                cic_weights(px[p] * invdx, nx, &ix0, &ix1, &wx0, &wx1);
                cic_weights(py[p] * invdy, ny, &iy0, &iy1, &wy0, &wy1);
                double vxp = vx[p], vyp = vy[p], vzp = vz[p];
                double vxx = vxp*vxp, vyy = vyp*vyp, vzz = vzp*vzp;
                double vxy = vxp*vyp, vxz = vxp*vzp, vyz = vyp*vzp;
                int ks[4] = { ix0*ny + iy0, ix0*ny + iy1, ix1*ny + iy0, ix1*ny + iy1 };
                double ws[4] = { wx0*wy0*wp, wx0*wy1*wp, wx1*wy0*wp, wx1*wy1*wp };
                for (int c = 0; c < 4; c++) {
                    int k = ks[c]; double w = ws[c];
                    bn[k] += w; bux[k] += w*vxp; buy[k] += w*vyp; buz[k] += w*vzp;
                    bxx[k] += w*vxx; byy[k] += w*vyy; bzz[k] += w*vzz;
                    bxy[k] += w*vxy; bxz[k] += w*vxz; byz[k] += w*vyz;
                }
            }
        }
    }

    #pragma omp parallel for schedule(static)
    for (int k = 0; k < N; k++) {
        double sn = 0, sux = 0, suy = 0, suz = 0;
        double sxx = 0, syy = 0, szz = 0, sxy = 0, sxz = 0, syz = 0;
        for (int t = 0; t < nthreads; t++) {
            double *base = buf + (size_t)t * (size_t)ncomp * (size_t)N;
            sn  += base[0 * N + k];
            sux += base[1 * N + k];
            suy += base[2 * N + k];
            suz += base[3 * N + k];
            if (compute_pressure) {
                sxx += base[4 * N + k];
                syy += base[5 * N + k];
                szz += base[6 * N + k];
                sxy += base[7 * N + k];
                sxz += base[8 * N + k];
                syz += base[9 * N + k];
            }
        }
        ni[k] = sn;
        ux[k] = sux;
        uy[k] = suy;
        uz[k] = suz;
        if (compute_pressure) {
            Pxx[k] = sxx; Pyy[k] = syy; Pzz[k] = szz;
            Pxy[k] = sxy; Pxz[k] = sxz; Pyz[k] = syz;
        }
    }

    if (P->smooth_passes > 0) {
        smooth2d(ni, tmp_smooth, nx, ny, P->smooth_passes);
        smooth2d(ux, tmp_smooth, nx, ny, P->smooth_passes);
        smooth2d(uy, tmp_smooth, nx, ny, P->smooth_passes);
        smooth2d(uz, tmp_smooth, nx, ny, P->smooth_passes);
        if (compute_pressure) {
            smooth2d(Pxx, tmp_smooth, nx, ny, P->smooth_passes);
            smooth2d(Pyy, tmp_smooth, nx, ny, P->smooth_passes);
            smooth2d(Pzz, tmp_smooth, nx, ny, P->smooth_passes);
            smooth2d(Pxy, tmp_smooth, nx, ny, P->smooth_passes);
            smooth2d(Pxz, tmp_smooth, nx, ny, P->smooth_passes);
            smooth2d(Pyz, tmp_smooth, nx, ny, P->smooth_passes);
        }
    }

    #pragma omp parallel for schedule(static)
    for (int k = 0; k < N; k++) {
        double n = ni[k] > P->n_floor ? ni[k] : P->n_floor;
        double invn = 1.0 / n;
        double u0x = ux[k] * invn;
        double u0y = uy[k] * invn;
        double u0z = uz[k] * invn;
        ux[k] = u0x; uy[k] = u0y; uz[k] = u0z;
        if (compute_pressure) {
            Pxx[k] = Pxx[k] - ni[k] * u0x * u0x;
            Pyy[k] = Pyy[k] - ni[k] * u0y * u0y;
            Pzz[k] = Pzz[k] - ni[k] * u0z * u0z;
            Pxy[k] = Pxy[k] - ni[k] * u0x * u0y;
            Pxz[k] = Pxz[k] - ni[k] * u0x * u0z;
            Pyz[k] = Pyz[k] - ni[k] * u0y * u0z;
        }
    }
}

/* Boris velocity push + position update */
static void push_particles(
    double *px, double *py, double *vx, double *vy, double *vz,
    long long np, double dt_v, double dt_x,
    const double *Ex, const double *Ey, const double *Ez,
    const double *Bx, const double *By, const double *Bz,
    const Params *P)
{
    int nx = P->nx, ny = P->ny;
    double lx = P->lx, ly = P->ly;
    double invdx = 1.0 / P->dx, invdy = 1.0 / P->dy;
    double hdt = 0.5 * dt_v;

    #pragma omp parallel for schedule(static)
    for (long long p = 0; p < np; p++) {
        int ix0, ix1, iy0, iy1;
        double wx0, wx1, wy0, wy1;
        cic_weights(px[p] * invdx, nx, &ix0, &ix1, &wx0, &wx1);
        cic_weights(py[p] * invdy, ny, &iy0, &iy1, &wy0, &wy1);
        double w00 = wx0 * wy0, w01 = wx0 * wy1, w10 = wx1 * wy0, w11 = wx1 * wy1;
        int k00 = ix0 * ny + iy0, k01 = ix0 * ny + iy1;
        int k10 = ix1 * ny + iy0, k11 = ix1 * ny + iy1;
        double ex = w00*Ex[k00] + w01*Ex[k01] + w10*Ex[k10] + w11*Ex[k11];
        double ey = w00*Ey[k00] + w01*Ey[k01] + w10*Ey[k10] + w11*Ey[k11];
        double ez = w00*Ez[k00] + w01*Ez[k01] + w10*Ez[k10] + w11*Ez[k11];
        double bx = w00*Bx[k00] + w01*Bx[k01] + w10*Bx[k10] + w11*Bx[k11];
        double by = w00*By[k00] + w01*By[k01] + w10*By[k10] + w11*By[k11];
        double bz = w00*Bz[k00] + w01*Bz[k01] + w10*Bz[k10] + w11*Bz[k11];
        /* Boris rotation */
        double vmx = vx[p] + hdt * ex;
        double vmy = vy[p] + hdt * ey;
        double vmz = vz[p] + hdt * ez;

        double tx = hdt * bx, ty = hdt * by, tz = hdt * bz;
        double t2 = tx * tx + ty * ty + tz * tz;
        double sf = 2.0 / (1.0 + t2);
        double sx = sf * tx, sy = sf * ty, sz = sf * tz;

        double vpx = vmx + (vmy * tz - vmz * ty);
        double vpy = vmy + (vmz * tx - vmx * tz);
        double vpz = vmz + (vmx * ty - vmy * tx);

        double vxnew = vmx + (vpy * sz - vpz * sy) + hdt * ex;
        double vynew = vmy + (vpz * sx - vpx * sz) + hdt * ey;
        double vznew = vmz + (vpx * sy - vpy * sx) + hdt * ez;

        vx[p] = vxnew;
        vy[p] = vynew;
        vz[p] = vznew;

        if (dt_x != 0.0) {
            double nxpos = px[p] + dt_x * vxnew;
            double nypos = py[p] + dt_x * vynew;
            while (nxpos < 0.0)  nxpos += lx;
            while (nxpos >= lx)  nxpos -= lx;
            while (nypos < 0.0)  nypos += ly;
            while (nypos >= ly)  nypos -= ly;
            px[p] = nxpos;
            py[p] = nypos;
        }
    }
}

/* RK4 subcycled advance of (Az, Bz) holding (ni, u) fixed over dt_adv */
static void advance_B_rk4(
    double *Az, double *Bz,
    double Bx0, double By0,
    const double *ni, const double *ux, const double *uy, const double *uz,
    double dt_adv, int subcycles,
    double *Bx, double *By, double *Jx, double *Jy, double *Jz,
    double *Ex, double *Ey, double *Ez,
    double *w1, double *w2, double *w3, double *w4, double *w5,
    double *k1A, double *k1B, double *k2A, double *k2B,
    double *k3A, double *k3B, double *k4A, double *k4B,
    double *tmpA, double *tmpB,
    const Params *P)
{
    int nx = P->nx, ny = P->ny, N = nx * ny;
    double h = dt_adv / (double)subcycles;

    for (int sc = 0; sc < subcycles; sc++) {
        /* Stage 1 */
        compute_B_and_J(Az, Bz, Bx0, By0, Bx, By, Jx, Jy, Jz, w1, w2, nx, ny, P->dx, P->dy);
        compute_E(ni, ux, uy, uz, Bx, By, Bz, Jx, Jy, Jz, Ex, Ey, Ez, w1, w2, w3, w4, w5, P);
        deriv_x(Ey, w1, nx, ny, P->dx);
        deriv_y(Ex, w2, nx, ny, P->dy);
        #pragma omp parallel for schedule(static)
        for (int k = 0; k < N; k++) {
            k1A[k] = -Ez[k];
            k1B[k] = -(w1[k] - w2[k]);
            tmpA[k] = Az[k] + 0.5 * h * k1A[k];
            tmpB[k] = Bz[k] + 0.5 * h * k1B[k];
        }
        /* Stage 2 */
        compute_B_and_J(tmpA, tmpB, Bx0, By0, Bx, By, Jx, Jy, Jz, w1, w2, nx, ny, P->dx, P->dy);
        compute_E(ni, ux, uy, uz, Bx, By, tmpB, Jx, Jy, Jz, Ex, Ey, Ez, w1, w2, w3, w4, w5, P);
        deriv_x(Ey, w1, nx, ny, P->dx);
        deriv_y(Ex, w2, nx, ny, P->dy);
        #pragma omp parallel for schedule(static)
        for (int k = 0; k < N; k++) {
            k2A[k] = -Ez[k];
            k2B[k] = -(w1[k] - w2[k]);
            tmpA[k] = Az[k] + 0.5 * h * k2A[k];
            tmpB[k] = Bz[k] + 0.5 * h * k2B[k];
        }
        /* Stage 3 */
        compute_B_and_J(tmpA, tmpB, Bx0, By0, Bx, By, Jx, Jy, Jz, w1, w2, nx, ny, P->dx, P->dy);
        compute_E(ni, ux, uy, uz, Bx, By, tmpB, Jx, Jy, Jz, Ex, Ey, Ez, w1, w2, w3, w4, w5, P);
        deriv_x(Ey, w1, nx, ny, P->dx);
        deriv_y(Ex, w2, nx, ny, P->dy);
        #pragma omp parallel for schedule(static)
        for (int k = 0; k < N; k++) {
            k3A[k] = -Ez[k];
            k3B[k] = -(w1[k] - w2[k]);
            tmpA[k] = Az[k] + h * k3A[k];
            tmpB[k] = Bz[k] + h * k3B[k];
        }
        /* Stage 4 */
        compute_B_and_J(tmpA, tmpB, Bx0, By0, Bx, By, Jx, Jy, Jz, w1, w2, nx, ny, P->dx, P->dy);
        compute_E(ni, ux, uy, uz, Bx, By, tmpB, Jx, Jy, Jz, Ex, Ey, Ez, w1, w2, w3, w4, w5, P);
        deriv_x(Ey, w1, nx, ny, P->dx);
        deriv_y(Ex, w2, nx, ny, P->dy);
        #pragma omp parallel for schedule(static)
        for (int k = 0; k < N; k++) {
            k4A[k] = -Ez[k];
            k4B[k] = -(w1[k] - w2[k]);
            Az[k] += (h / 6.0) * (k1A[k] + 2.0 * k2A[k] + 2.0 * k3A[k] + k4A[k]);
            Bz[k] += (h / 6.0) * (k1B[k] + 2.0 * k2B[k] + 2.0 * k3B[k] + k4B[k]);
        }
    }
}

/* Compute exact PVI on 2D grid at fixed physical lag (lag_x, lag_y) cells */
static void compute_pvi_2d(
    const double *Bx, const double *By, const double *Bz,
    int lag_x, int lag_y, double *pvi, int nx, int ny)
{
    int N = nx * ny;
    double sum_sq = 0.0;
    #pragma omp parallel for reduction(+:sum_sq) schedule(static)
    for (int ix = 0; ix < nx; ix++) {
        int ixp = wrap(ix + lag_x, nx);
        for (int iy = 0; iy < ny; iy++) {
            int iyp = wrap(iy + lag_y, ny);
            int k0 = idx2(ix, iy, ny);
            int kx = idx2(ixp, iy, ny);
            int ky = idx2(ix, iyp, ny);
            double dbx2 = (Bx[kx]-Bx[k0])*(Bx[kx]-Bx[k0]) + (By[kx]-By[k0])*(By[kx]-By[k0]) + (Bz[kx]-Bz[k0])*(Bz[kx]-Bz[k0]);
            double dby2 = (Bx[ky]-Bx[k0])*(Bx[ky]-Bx[k0]) + (By[ky]-By[k0])*(By[ky]-By[k0]) + (Bz[ky]-Bz[k0])*(Bz[ky]-Bz[k0]);
            double d2 = 0.5 * (dbx2 + dby2);
            pvi[k0] = sqrt(d2);
            sum_sq += d2;
        }
    }
    double rms = sqrt(sum_sq / (double)N);
    if (rms < 1e-12) rms = 1.0;
    #pragma omp parallel for schedule(static)
    for (int k = 0; k < N; k++) pvi[k] /= rms;
}

/* Compute exact coarse-grained Boltzmann kinetic entropy S = -int f ln f d^2x d^3v
 * on a gyrotropic (v_par, v_perp) velocity histogram globally, and compute
 * conditioned Field-Particle Correlation (FPC) maps C_perp(v_par, v_perp) and C_par(v_par, v_perp)
 * separately for Inside (PVI > 3) and Outside (PVI <= 3)!
 */
#define FPC_NVPAR  64
#define FPC_NVPERP 32
#define FPC_VMAX   4.0

static void accumulate_fpc_and_entropy(
    const double *px, const double *py,
    const double *vx, const double *vy, const double *vz,
    long long np, double wp,
    const double *Ex, const double *Ey, const double *Ez,
    const double *Bx, const double *By, const double *Bz,
    const double *ux, const double *uy, const double *uz,
    const double *pvi, double pvi_thresh,
    double *fpc_perp_in, double *fpc_par_in, double *fdist_in,
    double *fpc_perp_out, double *fpc_par_out, double *fdist_out,
    double *out_entropy,
    const Params *P)
{
    int nx = P->nx, ny = P->ny;
    double invdx = 1.0 / P->dx, invdy = 1.0 / P->dy;
    double dvpar = (2.0 * FPC_VMAX) / (double)FPC_NVPAR;
    double dvperp = FPC_VMAX / (double)FPC_NVPERP;
    int nbins = FPC_NVPAR * FPC_NVPERP;
    int nthreads = omp_get_max_threads();

    double *t_pin  = (double *)calloc((size_t)nthreads * nbins, sizeof(double));
    double *t_ain  = (double *)calloc((size_t)nthreads * nbins, sizeof(double));
    double *t_fin  = (double *)calloc((size_t)nthreads * nbins, sizeof(double));
    double *t_pout = (double *)calloc((size_t)nthreads * nbins, sizeof(double));
    double *t_aout = (double *)calloc((size_t)nthreads * nbins, sizeof(double));
    double *t_fout = (double *)calloc((size_t)nthreads * nbins, sizeof(double));

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        double *l_pin  = t_pin  + (size_t)tid * nbins;
        double *l_ain  = t_ain  + (size_t)tid * nbins;
        double *l_fin  = t_fin  + (size_t)tid * nbins;
        double *l_pout = t_pout + (size_t)tid * nbins;
        double *l_aout = t_aout + (size_t)tid * nbins;
        double *l_fout = t_fout + (size_t)tid * nbins;

        #pragma omp for schedule(static)
        for (long long p = 0; p < np; p++) {
            int ix0, ix1, iy0, iy1;
            double wx0, wx1, wy0, wy1;
            cic_weights(px[p] * invdx, nx, &ix0, &ix1, &wx0, &wx1);
            cic_weights(py[p] * invdy, ny, &iy0, &iy1, &wy0, &wy1);
            double w00 = wx0 * wy0, w01 = wx0 * wy1, w10 = wx1 * wy0, w11 = wx1 * wy1;
            int k00 = ix0 * ny + iy0, k01 = ix0 * ny + iy1;
            int k10 = ix1 * ny + iy0, k11 = ix1 * ny + iy1;

            double ex = w00*Ex[k00] + w01*Ex[k01] + w10*Ex[k10] + w11*Ex[k11];
            double ey = w00*Ey[k00] + w01*Ey[k01] + w10*Ey[k10] + w11*Ey[k11];
            double ez = w00*Ez[k00] + w01*Ez[k01] + w10*Ez[k10] + w11*Ez[k11];
            double bx = w00*Bx[k00] + w01*Bx[k01] + w10*Bx[k10] + w11*Bx[k11];
            double by = w00*By[k00] + w01*By[k01] + w10*By[k10] + w11*By[k11];
            double bz = w00*Bz[k00] + w01*Bz[k01] + w10*Bz[k10] + w11*Bz[k11];

            double bmag = sqrt(bx*bx + by*by + bz*bz);
            if (bmag < 1e-12) continue;
            double invb = 1.0 / bmag;
            double bhatx = bx * invb, bhaty = by * invb, bhatz = bz * invb;

            /* Exact Klein-Howes (2016) / Huang-Howes (2025) lab-frame gyrotropic Field-Particle Correlation:
             *   C_perp(v_par, v_perp) = q_i (v_perp . E_perp) f_i
             *   C_par(v_par, v_perp)  = q_i (v_par * E_par)   f_i
             * Exact conservation identity: sum_{v_par,v_perp} (C_perp + C_par) = <J_i . E> = d(E_kin,ion)/dt!
             */
            double vxp = vx[p], vyp = vy[p], vzp = vz[p];
            double vpar = vxp*bhatx + vyp*bhaty + vzp*bhatz;
            double vpx = vxp - vpar*bhatx;
            double vpy = vyp - vpar*bhaty;
            double vpz = vzp - vpar*bhatz;
            double vperp = sqrt(vpx*vpx + vpy*vpy + vpz*vpz);

            double Epar = ex*bhatx + ey*bhaty + ez*bhatz;
            double Epx = ex - Epar*bhatx;
            double Epy = ey - Epar*bhaty;
            double Epz = ez - Epar*bhatz;

            double cpar  = wp * (vpar * Epar);
            double cperp = wp * (vpx*Epx + vpy*Epy + vpz*Epz);

            /* Also evaluate local PVI via nearest cell (k00 or CIC interpolated) */
            double pvi_p = w00*pvi[k00] + w01*pvi[k01] + w10*pvi[k10] + w11*pvi[k11];

            int ivpar  = (int)floor((vpar + FPC_VMAX) / dvpar);
            int ivperp = (int)floor(vperp / dvperp);
            if (ivpar >= 0 && ivpar < FPC_NVPAR && ivperp >= 0 && ivperp < FPC_NVPERP) {
                int b = ivpar * FPC_NVPERP + ivperp;
                if (pvi_p > pvi_thresh) {
                    l_pin[b] += cperp;
                    l_ain[b] += cpar;
                    l_fin[b] += wp;
                } else {
                    l_pout[b] += cperp;
                    l_aout[b] += cpar;
                    l_fout[b] += wp;
                }
            }
        }
    }

    double S_tot = 0.0;
    double norm_N = (double)(nx * ny); /* sum of all particle weights wp = 1/ppc over np = N*ppc is exactly N */
    for (int b = 0; b < nbins; b++) {
        double sp_in = 0, sa_in = 0, sf_in = 0;
        double sp_out = 0, sa_out = 0, sf_out = 0;
        for (int t = 0; t < nthreads; t++) {
            sp_in  += t_pin[(size_t)t * nbins + b];
            sa_in  += t_ain[(size_t)t * nbins + b];
            sf_in  += t_fin[(size_t)t * nbins + b];
            sp_out += t_pout[(size_t)t * nbins + b];
            sa_out += t_aout[(size_t)t * nbins + b];
            sf_out += t_fout[(size_t)t * nbins + b];
        }
        if (fpc_perp_in) {
            fpc_perp_in[b]  += sp_in;
            fpc_par_in[b]   += sa_in;
            fdist_in[b]     += sf_in;
            fpc_perp_out[b] += sp_out;
            fpc_par_out[b]  += sa_out;
            fdist_out[b]    += sf_out;
        }
        int ivperp = b % FPC_NVPERP;
        double vperp_mid = (ivperp + 0.5) * dvperp;
        double d3v = 2.0 * M_PI * vperp_mid * dvperp * dvpar;
        /* Normalized global VDF f(v_par, v_perp) satisfying int f d^3v = 1 */
        double f_val = (sf_in + sf_out) / (norm_N * d3v);
        if (f_val > 1e-30) {
            S_tot -= f_val * log(f_val) * d3v;
        }
    }
    *out_entropy = S_tot;

    free(t_pin); free(t_ain); free(t_fin);
    free(t_pout); free(t_aout); free(t_fout);
}

static void parse_args(int argc, char **argv, Params *P) {
    /* Defaults */
    P->nx = 128; P->ny = 128;
    P->lx = 32.0; P->ly = 32.0;
    P->dt = 0.01;
    P->nsteps = 2000;
    P->subcycles = 6;
    P->diag_every = 20;
    P->ppc = 100;
    P->beta_i = 0.3;
    P->beta_e = 0.3;
    P->eta = 1e-4;
    P->eta4 = 1e-3;
    P->n_floor = 0.05;
    P->smooth_passes = 1;
    strcpy(P->mode, "sheet_wave");
    strcpy(P->wave_type, "icw");
    P->dB_wave = 0.2;
    P->kx_wave = 0.5;
    P->ky_wave = 0.0;
    P->delta_sheet = 1.5;
    P->bx0_uniform = 1.0;
    P->v_guide_shear = 0.0;
    P->fpc_tstart = 10.0;
    P->fpc_tend = 25.0;
    strcpy(P->out_prefix, ".tmp/PC-003159/sim_out/run");
    P->seed = 12345ULL;

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--nx") && i+1<argc) P->nx = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--ny") && i+1<argc) P->ny = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--lx") && i+1<argc) P->lx = atof(argv[++i]);
        else if (!strcmp(argv[i], "--ly") && i+1<argc) P->ly = atof(argv[++i]);
        else if (!strcmp(argv[i], "--dt") && i+1<argc) P->dt = atof(argv[++i]);
        else if (!strcmp(argv[i], "--nsteps") && i+1<argc) P->nsteps = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--subcycles") && i+1<argc) P->subcycles = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--diag") && i+1<argc) P->diag_every = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--ppc") && i+1<argc) P->ppc = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--beta_i") && i+1<argc) P->beta_i = atof(argv[++i]);
        else if (!strcmp(argv[i], "--beta_e") && i+1<argc) P->beta_e = atof(argv[++i]);
        else if (!strcmp(argv[i], "--eta") && i+1<argc) P->eta = atof(argv[++i]);
        else if (!strcmp(argv[i], "--eta4") && i+1<argc) P->eta4 = atof(argv[++i]);
        else if (!strcmp(argv[i], "--smooth") && i+1<argc) P->smooth_passes = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--mode") && i+1<argc) strncpy(P->mode, argv[++i], 63);
        else if (!strcmp(argv[i], "--wave") && i+1<argc) strncpy(P->wave_type, argv[++i], 31);
        else if (!strcmp(argv[i], "--dB") && i+1<argc) P->dB_wave = atof(argv[++i]);
        else if (!strcmp(argv[i], "--kx") && i+1<argc) P->kx_wave = atof(argv[++i]);
        else if (!strcmp(argv[i], "--ky") && i+1<argc) P->ky_wave = atof(argv[++i]);
        else if (!strcmp(argv[i], "--delta") && i+1<argc) P->delta_sheet = atof(argv[++i]);
        else if (!strcmp(argv[i], "--bx0") && i+1<argc) P->bx0_uniform = atof(argv[++i]);
        else if (!strcmp(argv[i], "--fpc_t0") && i+1<argc) P->fpc_tstart = atof(argv[++i]);
        else if (!strcmp(argv[i], "--fpc_t1") && i+1<argc) P->fpc_tend = atof(argv[++i]);
        else if (!strcmp(argv[i], "--out") && i+1<argc) strncpy(P->out_prefix, argv[++i], 255);
        else if (!strcmp(argv[i], "--seed") && i+1<argc) P->seed = strtoull(argv[++i], NULL, 10);
    }
    P->dx = P->lx / (double)P->nx;
    P->dy = P->ly / (double)P->ny;
}

int main(int argc, char **argv) {
    Params P;
    parse_args(argc, argv, &P);

    int nx = P.nx, ny = P.ny, N = nx * ny;
    long long np = (long long)N * (long long)P.ppc;
    double wp = (P.lx * P.ly) / (double)np; /* each particle weight in density*area -> mean n = 1 */
    /*Wait: TSC sum of weights per cell = sum wp / (dx*dy) = 1.0 if wp = 1.0/ppc! Let's be exact!*/
    wp = 1.0 / (double)P.ppc;

    double *Az = calloc(N, sizeof(double));
    double *Bz = calloc(N, sizeof(double));
    double *Bx = calloc(N, sizeof(double));
    double *By = calloc(N, sizeof(double));
    double *Jx = calloc(N, sizeof(double));
    double *Jy = calloc(N, sizeof(double));
    double *Jz = calloc(N, sizeof(double));
    double *Ex = calloc(N, sizeof(double));
    double *Ey = calloc(N, sizeof(double));
    double *Ez = calloc(N, sizeof(double));

    double *ni  = calloc(N, sizeof(double));
    double *ux  = calloc(N, sizeof(double));
    double *uy  = calloc(N, sizeof(double));
    double *uz  = calloc(N, sizeof(double));
    double *Pxx = calloc(N, sizeof(double));
    double *Pyy = calloc(N, sizeof(double));
    double *Pzz = calloc(N, sizeof(double));
    double *Pxy = calloc(N, sizeof(double));
    double *Pxz = calloc(N, sizeof(double));
    double *Pyz = calloc(N, sizeof(double));

    double *ni_h = calloc(N, sizeof(double));
    double *ux_h = calloc(N, sizeof(double));
    double *uy_h = calloc(N, sizeof(double));
    double *uz_h = calloc(N, sizeof(double));
    /* Preallocated thread-local deposit buffer (10 components max) */
    double *dep_buf = (double *)calloc((size_t)omp_get_max_threads() * 10ULL * (size_t)N, sizeof(double));
    if (!dep_buf) { fprintf(stderr, "OOM dep_buf\n"); return 1; }

    /* Work arrays */
    double *w1 = calloc(N, sizeof(double));
    double *w2 = calloc(N, sizeof(double));
    double *w3 = calloc(N, sizeof(double));
    double *w4 = calloc(N, sizeof(double));
    double *w5 = calloc(N, sizeof(double));
    double *k1A = calloc(N, sizeof(double)), *k1B = calloc(N, sizeof(double));
    double *k2A = calloc(N, sizeof(double)), *k2B = calloc(N, sizeof(double));
    double *k3A = calloc(N, sizeof(double)), *k3B = calloc(N, sizeof(double));
    double *k4A = calloc(N, sizeof(double)), *k4B = calloc(N, sizeof(double));
    double *tmpA = calloc(N, sizeof(double)), *tmpB = calloc(N, sizeof(double));
    double *pvi = calloc(N, sizeof(double));

    /* Velocity gradient arrays for exact pressure-strain */
    double *duxdx = calloc(N, sizeof(double)), *duxdy = calloc(N, sizeof(double));
    double *duydx = calloc(N, sizeof(double)), *duydy = calloc(N, sizeof(double));
    double *duzdx = calloc(N, sizeof(double)), *duzdy = calloc(N, sizeof(double));

    /* Particles */
    double *px = malloc((size_t)np * sizeof(double));
    double *py = malloc((size_t)np * sizeof(double));
    double *vx = malloc((size_t)np * sizeof(double));
    double *vy = malloc((size_t)np * sizeof(double));
    double *vz = malloc((size_t)np * sizeof(double));
    if (!px || !py || !vx || !vy || !vz) { fprintf(stderr, "Particle OOM\n"); return 1; }

    /* FPC accumulation arrays */
    int nbins = FPC_NVPAR * FPC_NVPERP;
    double *fpc_perp_in  = calloc(nbins, sizeof(double));
    double *fpc_par_in   = calloc(nbins, sizeof(double));
    double *fdist_in     = calloc(nbins, sizeof(double));
    double *fpc_perp_out = calloc(nbins, sizeof(double));
    double *fpc_par_out  = calloc(nbins, sizeof(double));
    double *fdist_out    = calloc(nbins, sizeof(double));
    int fpc_nsamp = 0;

    /* Background mean fields (Bx0, By0) */
    double Bx0 = 0.0, By0 = 0.0;
    double vstd = sqrt(0.5 * P.beta_i);

    /* Initialize fields (Az, Bz) and initial fluid velocity (ux_init, uy_init, uz_init) */
    double *ux0 = calloc(N, sizeof(double));
    double *uy0 = calloc(N, sizeof(double));
    double *uz0 = calloc(N, sizeof(double));

    if (!strcmp(P.mode, "test_icw")) {
        /* Uniform B0 = Bx0 xhat (Bx0 = +1 or -1 via --bx0) + small-amplitude LH parallel ICW: k = kx xhat
         * Exact Hall-MHD cold LH dispersion for B_y + i B_z = dB exp(i(kx x - omega t)):
         *   omega^2 + sgn(Bx0)*kx^2*omega - kx^2 = 0  =>  omega = sgn(Bx0) * omega_icw,
         *   where omega_icw = kx*(sqrt(1 + (kx/2)^2) - kx/2) > 0.
         * Exact LH eigenvector propagating along B0 (+x for Bx0=+1, -x for Bx0=-1):
         *   By =  dB cos(kx x - omega t), Bz = +dB sin(kx x - omega t)
         *   uy = -(kx/omega_icw) By,      uz = -(kx/omega_icw) Bz  (identical for Bx0 = +1 and -1!)
         *   Az = -(dB/kx) sin(kx x) so By = -dAz/dx = dB cos(kx x)
         */
        Bx0 = P.bx0_uniform; By0 = 0.0;
        double kx = P.kx_wave;
        double omega = kx * (sqrt(1.0 + 0.25 * kx * kx) - 0.5 * kx);
        double inv_vph = kx / omega;
        for (int ix = 0; ix < nx; ix++) {
            double x = ix * P.dx;
            for (int iy = 0; iy < ny; iy++) {
                int k = idx2(ix, iy, ny);
                Az[k] = -(P.dB_wave / kx) * sin(kx * x);
                Bz[k] = +P.dB_wave * sin(kx * x);
                ux0[k] = 0.0;
                uy0[k] = -inv_vph * P.dB_wave * cos(kx * x);
                uz0[k] = -inv_vph * P.dB_wave * sin(kx * x);
            }
        }
    } else if (!strcmp(P.mode, "test_kaw")) {
        /* Uniform B0 = xhat + small-amplitude oblique KAW (kx << ky):
         * In hybrid-kinetic plasma with isothermal electrons (beta_e) & warm ions (beta_i):
         *   rho_s^2 = 0.5*beta_e, rho_i^2 = beta_i/2; omega_KAW ~ kx * sqrt(1 + ky^2*(rho_s^2 + 0.75*rho_i^2))
         *   Exact momentum eigenvector: uz = -(kx/omega) dBz
         */
        Bx0 = 1.0; By0 = 0.0;
        double kx = P.kx_wave, ky = P.ky_wave;
        double rhotot2 = 0.5 * P.beta_e + 0.375 * P.beta_i;
        double omega = kx * sqrt(1.0 + ky * ky * rhotot2);
        double inv_vph = kx / omega;
        for (int ix = 0; ix < nx; ix++) {
            double x = ix * P.dx;
            for (int iy = 0; iy < ny; iy++) {
                double y = iy * P.dy;
                double ph = kx * x + ky * y;
                int k = idx2(ix, iy, ny);
                Az[k] = 0.0;
                Bz[k] = P.dB_wave * cos(ph);
                ux0[k] = 0.0;
                uy0[k] = 0.0;
                uz0[k] = -inv_vph * P.dB_wave * cos(ph);
            }
        }
    } else if (!strcmp(P.mode, "nosheet_kaw")) {
        /* Uniform B0 = xhat (NO pre-existing current sheet) + exact symmetric oblique KAW pair (+ky, -ky)
         * to test whether finite-amplitude KAWs form PVI>3 structures on their own vs unmasking a sheet.
         */
        Bx0 = 1.0; By0 = 0.0;
        double kx = P.kx_wave, ky = P.ky_wave;
        double rhotot2 = 0.5 * P.beta_e + 0.375 * P.beta_i;
        double omega_kaw = kx * sqrt(1.0 + ky * ky * rhotot2);
        double inv_vph_kaw = (omega_kaw > 0) ? kx / omega_kaw : 1.0;
        for (int ix = 0; ix < nx; ix++) {
            double x = ix * P.dx;
            for (int iy = 0; iy < ny; iy++) {
                double y = iy * P.dy;
                int k = idx2(ix, iy, ny);
                double ph1 = kx * x + ky * y;
                double ph2 = kx * x - ky * y;
                double dBz = P.dB_wave * (cos(ph1) + cos(ph2));
                Az[k] = 0.0;
                Bz[k] = dBz;
                ux0[k] = 0.0; uy0[k] = 0.0;
                uz0[k] = -inv_vph_kaw * dBz;
            }
        }
    } else if (!strcmp(P.mode, "test_harris") || !strcmp(P.mode, "sheet_wave")) {
        /* Double periodic force-free current sheet: |B_0(y)| = 1 everywhere!
         * Sheets centered at y1 = 0.25*Ly and y2 = 0.75*Ly, half-width delta = P.delta_sheet:
         *   Bx_sheet(y) = tanh((y - y1)/delta) - tanh((y - y2)/delta) - 1.0
         *   Az_sheet(y) = delta * (ln cosh((y - y1)/delta) - ln cosh((y - y2)/delta)) - y (periodic!)
         *   Note: Bx_sheet(0) = tanh(-y1/d) - tanh(-y2/d) - 1 ≈ -1 - (-1) - 1 = -1;
         *         Bx_sheet(Ly/2) ≈ +1 - (-1) - 1 = +1;
         *         Bx_sheet(Ly) ≈ +1 - (+1) - 1 = -1.
         *   Mean(Bx_sheet) = 0 (exactly symmetric!).
         *   And Bz_sheet(y) = sqrt(max(1.0 - Bx_sheet(y)^2, 0.0)) so |B_sheet(y)| = 1 EXACTLY!
         *   Notice: This is an EXACT Vlasov/Hybrid force-free equilibrium with uniform density n=1
         *   and uniform pressure p_i, p_e (zero pressure gradient, zero J x B force)!
         */
        Bx0 = 0.0; By0 = 0.0;
        double d = P.delta_sheet;
        double y1 = 0.25 * P.ly, y2 = 0.75 * P.ly;
        /* Compute Az_sheet via exact periodic numerical integral of Bx_sheet so dAz/dy = Bx_sheet */
        double *bxs_1d = calloc(ny, sizeof(double));
        double mean_bx = 0.0;
        for (int iy = 0; iy < ny; iy++) {
            double y = iy * P.dy;
            /* Periodic sum over 3 images for smooth wraparound */
            double bxv = tanh((y - y1)/d) - tanh((y - y2)/d) - 1.0
                       + (tanh((y + P.ly - y1)/d) - 1.0) - (tanh((y - P.ly - y2)/d) + 1.0);
            bxs_1d[iy] = bxv;
            mean_bx += bxv;
        }
        mean_bx /= (double)ny;
        for (int iy = 0; iy < ny; iy++) bxs_1d[iy] -= mean_bx;

        /* Integrate Bx_sheet(y) to Az_sheet(y) using trapezoidal rule (periodic since mean_bx=0) */
        double *azs_1d = calloc(ny, sizeof(double));
        azs_1d[0] = 0.0;
        for (int iy = 1; iy < ny; iy++) {
            azs_1d[iy] = azs_1d[iy-1] + 0.5 * (bxs_1d[iy-1] + bxs_1d[iy]) * P.dy;
        }

        /* Add wave perturbation if mode == "sheet_wave" and wave_type != "none" */
        int is_icw = (!strcmp(P.mode, "sheet_wave") && !strcmp(P.wave_type, "icw") && P.dB_wave > 0.0);
        int is_kaw = (!strcmp(P.mode, "sheet_wave") && !strcmp(P.wave_type, "kaw") && P.dB_wave > 0.0);

        double kx = P.kx_wave;
        double ky = P.ky_wave;
        double omega_icw = kx * (sqrt(1.0 + 0.25 * kx * kx) - 0.5 * kx);
        double inv_vph_icw = (omega_icw > 0) ? kx / omega_icw : 1.0;
        double rhotot2 = 0.5 * P.beta_e + 0.375 * P.beta_i;
        double omega_kaw = kx * sqrt(1.0 + ky * ky * rhotot2);
        double inv_vph_kaw = (omega_kaw > 0) ? kx / omega_kaw : 1.0;

        for (int ix = 0; ix < nx; ix++) {
            double x = ix * P.dx;
            for (int iy = 0; iy < ny; iy++) {
                double y = iy * P.dy;
                int k = idx2(ix, iy, ny);
                double bxs = bxs_1d[iy];
                double bzs = sqrt(fmax(1.0 - bxs * bxs, 0.0));
                Az[k] = azs_1d[iy];
                Bz[k] = bzs;
                if (is_icw) {
                    /* Left-hand circularly polarized ICW eigenvector in both uniform-field regions:
                     * dBy = dB cos(kx x), dBz = +dB sin(kx x) with u_perp = -(kx/omega_icw)*dB_perp
                     * (NO bxs factor!) launches a pure LH-ICW travelling along +B0 in both lobes:
                     * omega = +omega_icw (+x) where Bx=+1, and omega = -omega_icw (-x) where Bx=-1.
                     */
                    double dBy = P.dB_wave * cos(kx * x);
                    double dBz = +P.dB_wave * sin(kx * x);
                    Az[k] += -(P.dB_wave / kx) * sin(kx * x);
                    Bz[k] += dBz;
                    uy0[k] = -inv_vph_icw * dBy;
                    uz0[k] = -inv_vph_icw * dBz;
                } else if (is_kaw) {
                    /* Symmetric oblique KAW pair (+ky, -ky) with matched magnetic energy <dB^2> = dB_wave^2 */
                    double amp = P.dB_wave; /* <(cos(ph1)+cos(ph2))^2> = 0.5 + 0.5 = 1.0 EXACTLY! */
                    double ph1 = kx * x + ky * y;
                    double ph2 = kx * x - ky * y;
                    double dBz = amp * (cos(ph1) + cos(ph2));
                    Bz[k] += dBz;
                    uz0[k] = -bxs * inv_vph_kaw * dBz;
                }
            }
        }
        free(bxs_1d); free(azs_1d);
    } else if (!strcmp(P.mode, "turb2d")) {
        /* 2D decaying Alfvénic/Hall turbulence with out-of-plane guide field Bz0 = 1.0
         * plus optional superimposed ICW perturbation!
         */
        Bx0 = 0.0; By0 = 0.0;
        uint64_t rinit = P.seed ^ 0x9e3779b97f4a7c15ULL;
        int kmax = 4;
        double phA[9][9], phU[9][9];
        for (int a = 0; a < 9; a++)
            for (int b = 0; b < 9; b++) {
                phA[a][b] = 2.0 * M_PI * rng_uniform(&rinit);
                phU[a][b] = 2.0 * M_PI * rng_uniform(&rinit);
            }
        double norm = 0.0;
        for (int mx = -kmax; mx <= kmax; mx++) {
            for (int my = -kmax; my <= kmax; my++) {
                int m2 = mx*mx + my*my;
                if (m2 == 0 || m2 > kmax*kmax) continue;
                norm += 1.0 / (double)m2;
            }
        }
        double amp0 = 0.35 / sqrt(0.5 * norm);
        for (int ix = 0; ix < nx; ix++) {
            double x = ix * P.dx;
            for (int iy = 0; iy < ny; iy++) {
                double y = iy * P.dy;
                int k = idx2(ix, iy, ny);
                double azv = 0.0, bzv = 1.0, uxv = 0.0, uyv = 0.0, uzv = 0.0;
                for (int mx = -kmax; mx <= kmax; mx++) {
                    for (int my = -kmax; my <= kmax; my++) {
                        int m2 = mx*mx + my*my;
                        if (m2 == 0 || m2 > kmax*kmax) continue;
                        double kx_m = 2.0 * M_PI * mx / P.lx;
                        double ky_m = 2.0 * M_PI * my / P.ly;
                        double kmag = sqrt(kx_m*kx_m + ky_m*ky_m);
                        double ph = kx_m * x + ky_m * y + phA[mx+kmax][my+kmax];
                        double a_m = amp0 / (sqrt((double)m2) * kmag);
                        azv += a_m * cos(ph);
                        /* Incompressible velocity perturbation (psi_u) */
                        double phu = kx_m * x + ky_m * y + phU[mx+kmax][my+kmax];
                        uxv += -a_m * ky_m * sin(phu);
                        uyv +=  a_m * kx_m * sin(phu);
                    }
                }
                Az[k] = azv;
                Bz[k] = bzv;
                ux0[k] = uxv;
                uy0[k] = uyv;
                uz0[k] = uzv;
            }
        }
    }

    /* Initialize particles uniformly in (x, y) with drifting Maxwellian v = u0(x,y) + v_th N(0,1)
     * Use quiet-start stratified cell placement + antithetic velocity pairs (v, -v) to slash PIC noise!
     */
    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        uint64_t rng = P.seed + 104729ULL * (uint64_t)(tid + 1);
        #pragma omp for schedule(static)
        for (int ix = 0; ix < nx; ix++) {
            for (int iy = 0; iy < ny; iy++) {
                int k = idx2(ix, iy, ny);
                long long base = ((long long)k) * P.ppc;
                double u0x = ux0[k], u0y = uy0[k], u0z = uz0[k];
                for (int c = 0; c < P.ppc; c += 2) {
                    double rx = rng_uniform(&rng);
                    double ry = rng_uniform(&rng);
                    double xp = (ix + rx) * P.dx;
                    double yp = (iy + ry) * P.dy;
                    double g1 = vstd * rng_normal(&rng);
                    double g2 = vstd * rng_normal(&rng);
                    double g3 = vstd * rng_normal(&rng);
                    px[base + c] = xp;
                    py[base + c] = yp;
                    vx[base + c] = u0x + g1;
                    vy[base + c] = u0y + g2;
                    vz[base + c] = u0z + g3;
                    if (c + 1 < P.ppc) {
                        px[base + c + 1] = xp;
                        py[base + c + 1] = yp;
                        vx[base + c + 1] = u0x - g1;
                        vy[base + c + 1] = u0y - g2;
                        vz[base + c + 1] = u0z - g3;
                    }
                }
            }
        }
    }
    free(ux0); free(uy0); free(uz0);

    /* Initial moment deposition & field evaluation */
    deposit_moments(px, py, vx, vy, vz, np, wp, ni, ux, uy, uz,
                    Pxx, Pyy, Pzz, Pxy, Pxz, Pyz, 1, &P, w1, dep_buf);
    compute_B_and_J(Az, Bz, Bx0, By0, Bx, By, Jx, Jy, Jz, w1, w2, nx, ny, P.dx, P.dy);
    compute_E(ni, ux, uy, uz, Bx, By, Bz, Jx, Jy, Jz, Ex, Ey, Ez, w1, w2, w3, w4, w5, &P);

    /* Open diagnostic CSV output */
    char fname[320];
    snprintf(fname, sizeof(fname), "%s_diag.csv", P.out_prefix);
    FILE *fdiag = fopen(fname, "w");
    if (!fdiag) { fprintf(stderr, "Cannot open %s\n", fname); return 1; }
    fprintf(fdiag,
        "step,t,Emag,Ekin_bulk,Eth_i,Ee,Etot,"
        "Jmax,Jrms,sheet_width,kurt_dB,f_pvi3,f_pvi4,"
        "neg_ptheta_all,PiD_all,neg_ptheta_in,PiD_in,neg_ptheta_out,PiD_out,"
        "PiD_rms_all,ptheta_rms_all,JEp_all,JEp_in,JEp_out,"
        "Tperp_in,Tpar_in,Tperp_out,Tpar_out,mu_in,mu_out,entropy,"
        "mode_re,mode_im,divB_max\n");

    double cum_ptheta_all = 0, cum_PiD_all = 0, cum_PiD_in = 0, cum_PiD_out = 0;
    double cum_ptheta_in = 0, cum_ptheta_out = 0;

    /* Main time loop (predictor-corrector leapfrog / midpoint) */
    for (int step = 0; step <= P.nsteps; step++) {
        double t = step * P.dt;

        /* Diagnostics */
        if (step % P.diag_every == 0) {
            deposit_moments(px, py, vx, vy, vz, np, wp, ni, ux, uy, uz,
                            Pxx, Pyy, Pzz, Pxy, Pxz, Pyz, 1, &P, w1, dep_buf);
            compute_B_and_J(Az, Bz, Bx0, By0, Bx, By, Jx, Jy, Jz, w1, w2, nx, ny, P.dx, P.dy);
            compute_E(ni, ux, uy, uz, Bx, By, Bz, Jx, Jy, Jz, Ex, Ey, Ez, w1, w2, w3, w4, w5, &P);

            /* Check div B = dBx/dx + dBy/dy */
            deriv_x(Bx, w1, nx, ny, P.dx);
            deriv_y(By, w2, nx, ny, P.dy);
            double divB_max = 0.0;
            for (int k = 0; k < N; k++) {
                double d = fabs(w1[k] + w2[k]);
                if (d > divB_max) divB_max = d;
            }

            /* Fixed physical lag ell_pvi = 0.4 d_i (resolution-invariant across 64^2..256^2!) */
            int lag_x = (int)round(0.4 / P.dx); if (lag_x < 1) lag_x = 1;
            int lag_y = (int)round(0.4 / P.dy); if (lag_y < 1) lag_y = 1;
            compute_pvi_2d(Bx, By, Bz, lag_x, lag_y, pvi, nx, ny);

            /* Velocity gradients for exact pressure-strain -P:grad(u) */
            deriv_x(ux, duxdx, nx, ny, P.dx);
            deriv_y(ux, duxdy, nx, ny, P.dy);
            deriv_x(uy, duydx, nx, ny, P.dx);
            deriv_y(uy, duydy, nx, ny, P.dy);
            deriv_x(uz, duzdx, nx, ny, P.dx);
            deriv_y(uz, duzdy, nx, ny, P.dy);

            double Emag = 0, Ekin_bulk = 0, Eth_i = 0, Ee = 0;
            double Jmax = 0, J2sum = 0;
            double neg_pt_all = 0, PiD_all = 0, neg_pt_in = 0, PiD_in = 0, neg_pt_out = 0, PiD_out = 0;
            double PiD2_all = 0, pt2_all = 0;
            double JEp_all = 0, JEp_in = 0, JEp_out = 0;
            double Tp_in = 0, Tl_in = 0, Tp_out = 0, Tl_out = 0, mu_in = 0, mu_out = 0;
            double cnt_in = 0, cnt_out = 0, cnt_pvi4 = 0;
            double dB2_sum = 0, dB4_sum = 0;
            double Te = 0.5 * P.beta_e;

            /* Exact particle total kinetic energy */
            double Ekin_part = 0.0;
            #pragma omp parallel for reduction(+:Ekin_part) schedule(static)
            for (long long p = 0; p < np; p++) {
                Ekin_part += 0.5 * wp * (vx[p]*vx[p] + vy[p]*vy[p] + vz[p]*vz[p]);
            }
            Ekin_part /= (double)N; /* per unit volume */

            for (int k = 0; k < N; k++) {
                double bx = Bx[k], by = By[k], bz = Bz[k];
                double b2 = bx*bx + by*by + bz*bz;
                double bmag = sqrt(b2);
                Emag += 0.5 * b2;
                double n = ni[k] > P.n_floor ? ni[k] : P.n_floor;
                Ekin_bulk += 0.5 * ni[k] * (ux[k]*ux[k] + uy[k]*uy[k] + uz[k]*uz[k]);
                double p_iso = (Pxx[k] + Pyy[k] + Pzz[k]) / 3.0;
                Eth_i += 1.5 * p_iso;
                /* Isothermal electron free energy n Te ln(n) */
                if (ni[k] > 1e-12) Ee += ni[k] * Te * log(ni[k]);

                double jmag = sqrt(Jx[k]*Jx[k] + Jy[k]*Jy[k] + Jz[k]*Jz[k]);
                if (jmag > Jmax) Jmax = jmag;
                J2sum += jmag * jmag;

                /* Pressure-strain decomposition: -P:grad(u) = -p*theta - Pi:D
                 * Since d/dz = 0 in 2D3V:
                 *   theta = duxdx + duydy
                 *   D_xx = duxdx - theta/3, D_yy = duydy - theta/3, D_zz = -theta/3
                 *   D_xy = 0.5*(duxdy + duydx), D_xz = 0.5*duzdx, D_yz = 0.5*duzdy
                 *   Pi_ij = P_ij - p_iso * delta_ij
                 */
                double theta = duxdx[k] + duydy[k];
                double neg_pt = -p_iso * theta;
                double Pixx = Pxx[k] - p_iso, Piyy = Pyy[k] - p_iso, Pizz = Pzz[k] - p_iso;
                double Dxx = duxdx[k] - theta/3.0;
                double Dyy = duydy[k] - theta/3.0;
                double Dzz = -theta/3.0;
                double Dxy = 0.5 * (duxdy[k] + duydx[k]);
                double Dxz = 0.5 * duzdx[k];
                double Dyz = 0.5 * duzdy[k];
                double PiD = -(Pixx*Dxx + Piyy*Dyy + Pizz*Dzz + 2.0*(Pxy[k]*Dxy + Pxz[k]*Dxz + Pyz[k]*Dyz));

                /* Non-ideal J . E' where E' = E + u_i x B */
                double epx = Ex[k] + (uy[k]*bz - uz[k]*by);
                double epy = Ey[k] + (uz[k]*bx - ux[k]*bz);
                double epz = Ez[k] + (ux[k]*by - uy[k]*bx);
                double JEp = Jx[k]*epx + Jy[k]*epy + Jz[k]*epz;

                neg_pt_all += neg_pt;
                PiD_all    += PiD;
                PiD2_all   += PiD * PiD;
                pt2_all    += neg_pt * neg_pt;
                JEp_all    += JEp;

                /* Local T_par, T_perp, mu = T_perp / |B| */
                double invb2 = b2 > 1e-12 ? 1.0 / b2 : 0.0;
                double Ppar = (Pxx[k]*bx*bx + Pyy[k]*by*by + Pzz[k]*bz*bz
                              + 2.0*(Pxy[k]*bx*by + Pxz[k]*bx*bz + Pyz[k]*by*bz)) * invb2;
                double Pperp = 0.5 * ((Pxx[k] + Pyy[k] + Pzz[k]) - Ppar);
                double Tpar = Ppar / n;
                double Tperp = Pperp / n;
                double mu = (bmag > 1e-6) ? Tperp / bmag : 0.0;

                if (pvi[k] > 3.0) {
                    neg_pt_in += neg_pt;
                    PiD_in    += PiD;
                    JEp_in    += JEp;
                    Tp_in     += Tperp;
                    Tl_in     += Tpar;
                    mu_in     += mu;
                    cnt_in    += 1.0;
                } else {
                    neg_pt_out += neg_pt;
                    PiD_out    += PiD;
                    JEp_out    += JEp;
                    Tp_out     += Tperp;
                    Tl_out     += Tpar;
                    mu_out     += mu;
                    cnt_out    += 1.0;
                }
                if (pvi[k] > 4.0) cnt_pvi4 += 1.0;

                double p2 = pvi[k] * pvi[k];
                dB2_sum += p2;
                dB4_sum += p2 * p2;
            }

            Emag /= N; Ekin_bulk /= N; Eth_i /= N; Ee /= N;
            /* Use exact particle kinetic energy for Etot = Emag + Ekin_part + Ee */
            double Etot = Emag + Ekin_part + Ee;
            double Jrms = sqrt(J2sum / N);
            double kurt_dB = (dB4_sum / N) / ((dB2_sum / N) * (dB2_sum / N) + 1e-30);
            double f_pvi3 = cnt_in / N;
            double f_pvi4 = cnt_pvi4 / N;

            neg_pt_all /= N; PiD_all /= N;
            neg_pt_in /= N;  PiD_in /= N;  /* volume-weighted contribution to total! */
            neg_pt_out /= N; PiD_out /= N;
            JEp_all /= N; JEp_in /= N; JEp_out /= N;
            double PiD_rms = sqrt(PiD2_all / N);
            double pt_rms  = sqrt(pt2_all / N);

            if (cnt_in > 0) { Tp_in /= cnt_in; Tl_in /= cnt_in; mu_in /= cnt_in; }
            if (cnt_out > 0) { Tp_out /= cnt_out; Tl_out /= cnt_out; mu_out /= cnt_out; }

            /* Current-sheet effective thickness delta_eff from x-averaged |<Jz(y)>_x| around sheet 1 (y in [0, Ly/2]).
             * Using <Jz(y)>_x cancels zero-mean oscillating waves identically!
             * For Bx = tanh(y/delta): Jz = -dBx/dy = -(1/delta)*sech^2(y/delta) => int |Jz| dy = 2, peak = 1/delta => int/(2*peak) = delta!
             */
            double j_peak = 0.0, j_int = 0.0;
            for (int iy = 0; iy < ny / 2; iy++) {
                double jzbar = 0.0;
                for (int ix = 0; ix < nx; ix++) {
                    jzbar += Jz[idx2(ix, iy, ny)];
                }
                jzbar = fabs(jzbar / (double)nx);
                if (jzbar > j_peak) j_peak = jzbar;
                j_int += jzbar * P.dy;
            }
            double sheet_width = (j_peak > 1e-9) ? (j_int / (2.0 * j_peak)) : P.ly;

            /* Fourier mode tracker for test_icw / test_kaw dispersion verification
             * For test_icw: project complex circularly polarized field (By + i Bz) onto exp(-i kx x)
             *   so a pure LH-ICW gives mode_re + i mode_im = dB * exp(-i omega t) with
             *   omega = +omega_icw (Bx0=+1) or -omega_icw (Bx0=-1), and constant modulus |mode| = dB.
             */
            double mode_re = 0.0, mode_im = 0.0;
            if (!strcmp(P.mode, "test_icw")) {
                for (int ix = 0; ix < nx; ix++) {
                    double x = ix * P.dx;
                    double c = cos(P.kx_wave * x), s = sin(P.kx_wave * x);
                    for (int iy = 0; iy < ny; iy++) {
                        int k = idx2(ix, iy, ny);
                        mode_re += By[k] * c + Bz[k] * s;
                        mode_im += Bz[k] * c - By[k] * s;
                    }
                }
                mode_re /= (double)N;
                mode_im /= (double)N;
            } else if (!strcmp(P.mode, "test_kaw")) {
                for (int ix = 0; ix < nx; ix++) {
                    double x = ix * P.dx;
                    for (int iy = 0; iy < ny; iy++) {
                        double y = iy * P.dy;
                        int k = idx2(ix, iy, ny);
                        double ph = P.kx_wave * x + P.ky_wave * y;
                        mode_re += Bz[k] * cos(ph);
                        mode_im -= Bz[k] * sin(ph);
                    }
                }
                mode_re /= (double)N;
                mode_im /= (double)N;
            }

            /* Entropy & FPC accumulation */
            double entropy = 0.0;
            int do_fpc = (t >= P.fpc_tstart - 1e-9 && t <= P.fpc_tend + 1e-9);
            accumulate_fpc_and_entropy(
                px, py, vx, vy, vz, np, wp,
                Ex, Ey, Ez, Bx, By, Bz, ux, uy, uz, pvi, 3.0,
                do_fpc ? fpc_perp_in  : NULL, do_fpc ? fpc_par_in  : NULL, do_fpc ? fdist_in  : NULL,
                do_fpc ? fpc_perp_out : NULL, do_fpc ? fpc_par_out : NULL, do_fpc ? fdist_out : NULL,
                &entropy, &P);
            if (do_fpc) fpc_nsamp++;

            if (step > 0) {
                double dtd = P.diag_every * P.dt;
                cum_ptheta_all += neg_pt_all * dtd;
                cum_PiD_all    += PiD_all * dtd;
                cum_ptheta_in  += neg_pt_in * dtd;
                cum_PiD_in     += PiD_in * dtd;
                cum_ptheta_out += neg_pt_out * dtd;
                cum_PiD_out    += PiD_out * dtd;
            }

            fprintf(fdiag,
                "%d,%.6f,%.8e,%.8e,%.8e,%.8e,%.8e,"
                "%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,"
                "%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,"
                "%.6e,%.6e,%.6e,%.6e,%.6e,"
                "%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.8e,"
                "%.8e,%.8e,%.3e\n",
                step, t, Emag, Ekin_bulk, Eth_i, Ee, Etot,
                Jmax, Jrms, sheet_width, kurt_dB, f_pvi3, f_pvi4,
                neg_pt_all, PiD_all, neg_pt_in, PiD_in, neg_pt_out, PiD_out,
                PiD_rms, pt_rms, JEp_all, JEp_in, JEp_out,
                Tp_in, Tl_in, Tp_out, Tl_out, mu_in, mu_out, entropy,
                mode_re, mode_im, divB_max);
            fflush(fdiag);
        }

        if (step == P.nsteps) break;

        /* Predictor-Corrector Step (2nd-order accurate in time!):
         * 1. Advance B from t^n to t^{n+1/2} using moments at t^n.
         * 2. Predict E^{n+1/2} using moments at t^n and B^{n+1/2}, push a temporary half-step?
         *    Standard Matthews-like PC:
         *    - Save Az^n, Bz^n; advance B by dt/2 -> B^{n+1/2} (using ni^n, u^n).
         *    - Compute E^* = E(ni^n, u^n, B^{n+1/2}).
         *    - Actually even cleaner & strictly time-centered (Leapfrog-PC):
         *      a) Advance x from t^n to t^{n+1/2}: x^{n+1/2} = x^n + (dt/2) v^n
         *      b) Deposit ni^{n+1/2}, u^{n+1/2, pred} (from x^{n+1/2}, v^n)
         *      c) Advance B from t^n to t^{n+1/2} using (ni^n, u^n) -> B^{n+1/2}
         *      d) Compute E^{n+1/2, pred} using (ni^{n+1/2}, u^{n+1/2, pred}, B^{n+1/2})
         *      e) Push v from t^n to t^{n+1} (temp) to estimate v^{n+1/2} = 0.5*(v^n + v^{n+1}),
         *         OR deposit u^{n+1/2} directly via half-step Boris push v^{n+1/2}!
         *      f) Recompute E^{n+1/2} from (ni^{n+1/2}, u^{n+1/2}, B^{n+1/2})!
         *      g) Push v^n -> v^{n+1} with (E^{n+1/2}, B^{n+1/2}), then x^{n+1/2} -> x^{n+1} = x^{n+1/2} + (dt/2) v^{n+1}!
         *      h) Advance B from t^{n+1/2} to t^{n+1} using (ni^{n+1/2}, u^{n+1/2})!
         *    This is EXACTLY time-reversible / 2nd-order symmetric leapfrog-PC (Kunz et al. 2014 Pegasus style)!
         */

        /* (a) Drift positions x^n -> x^{n+1/2} */
        #pragma omp parallel for schedule(static)
        for (long long p = 0; p < np; p++) {
            double nxpos = px[p] + 0.5 * P.dt * vx[p];
            double nypos = py[p] + 0.5 * P.dt * vy[p];
            while (nxpos < 0.0)  nxpos += P.lx;
            while (nxpos >= P.lx) nxpos -= P.lx;
            while (nypos < 0.0)  nypos += P.ly;
            while (nypos >= P.ly) nypos -= P.ly;
            px[p] = nxpos;
            py[p] = nypos;
        }

        /* (b) Advance B^n -> B^{n+1/2} using (ni^n, u^n) */
        advance_B_rk4(Az, Bz, Bx0, By0, ni, ux, uy, uz, 0.5 * P.dt, P.subcycles / 2 > 0 ? P.subcycles / 2 : 2,
                      Bx, By, Jx, Jy, Jz, Ex, Ey, Ez, w1, w2, w3, w4, w5,
                      k1A, k1B, k2A, k2B, k3A, k3B, k4A, k4B, tmpA, tmpB, &P);

        /* (c) Deposit ni^{n+1/2} and predicted u^{n+1/2,*} at x^{n+1/2} using v^n */
        deposit_moments(px, py, vx, vy, vz, np, wp, ni_h, ux_h, uy_h, uz_h,
                        NULL, NULL, NULL, NULL, NULL, NULL, 0, &P, w1, dep_buf);

        /* (d) Predicted E^{n+1/2,*} */
        compute_B_and_J(Az, Bz, Bx0, By0, Bx, By, Jx, Jy, Jz, w1, w2, nx, ny, P.dx, P.dy);
        compute_E(ni_h, ux_h, uy_h, uz_h, Bx, By, Bz, Jx, Jy, Jz, Ex, Ey, Ez, w1, w2, w3, w4, w5, &P);

        /* (e) Push v^n -> v^{n+1/2} (half-step Boris) to get time-centered u^{n+1/2} */
        push_particles(px, py, vx, vy, vz, np, 0.5 * P.dt, 0.0, Ex, Ey, Ez, Bx, By, Bz, &P);
        deposit_moments(px, py, vx, vy, vz, np, wp, ni_h, ux_h, uy_h, uz_h,
                        NULL, NULL, NULL, NULL, NULL, NULL, 0, &P, w1, dep_buf);

        /* (f) Corrected time-centered E^{n+1/2} */
        compute_E(ni_h, ux_h, uy_h, uz_h, Bx, By, Bz, Jx, Jy, Jz, Ex, Ey, Ez, w1, w2, w3, w4, w5, &P);

        /* (g) Second half-step Boris push v^{n+1/2} -> v^{n+1} and drift x^{n+1/2} -> x^{n+1} */
        push_particles(px, py, vx, vy, vz, np, 0.5 * P.dt, 0.5 * P.dt, Ex, Ey, Ez, Bx, By, Bz, &P);

        /* (h) Advance B^{n+1/2} -> B^{n+1} using centered (ni^{n+1/2}, u^{n+1/2}) */
        advance_B_rk4(Az, Bz, Bx0, By0, ni_h, ux_h, uy_h, uz_h, 0.5 * P.dt, P.subcycles / 2 > 0 ? P.subcycles / 2 : 2,
                      Bx, By, Jx, Jy, Jz, Ex, Ey, Ez, w1, w2, w3, w4, w5,
                      k1A, k1B, k2A, k2B, k3A, k3B, k4A, k4B, tmpA, tmpB, &P);

        /* Update (ni, ux, uy, uz) for next step's predictor */
        memcpy(ni, ni_h, (size_t)N * sizeof(double));
        memcpy(ux, ux_h, (size_t)N * sizeof(double));
        memcpy(uy, uy_h, (size_t)N * sizeof(double));
        memcpy(uz, uz_h, (size_t)N * sizeof(double));
    }
    fclose(fdiag);

    /* Write FPC velocity-space maps (averaged over fpc_nsamp snapshots) */
    if (fpc_nsamp > 0) {
        snprintf(fname, sizeof(fname), "%s_fpc.csv", P.out_prefix);
        FILE *ffpc = fopen(fname, "w");
        if (ffpc) {
            fprintf(ffpc, "ivpar,ivperp,vpar,vperp,Cperp_in,Cpar_in,f_in,Cperp_out,Cpar_out,f_out\n");
            double dvpar = (2.0 * FPC_VMAX) / (double)FPC_NVPAR;
            double dvperp = FPC_VMAX / (double)FPC_NVPERP;
            double invs = 1.0 / ((double)fpc_nsamp * (double)N);
            for (int i = 0; i < FPC_NVPAR; i++) {
                double vp = -FPC_VMAX + (i + 0.5) * dvpar;
                for (int j = 0; j < FPC_NVPERP; j++) {
                    double vr = (j + 0.5) * dvperp;
                    int b = i * FPC_NVPERP + j;
                    fprintf(ffpc, "%d,%d,%.5f,%.5f,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n",
                            i, j, vp, vr,
                            fpc_perp_in[b]*invs,  fpc_par_in[b]*invs,  fdist_in[b]*invs,
                            fpc_perp_out[b]*invs, fpc_par_out[b]*invs, fdist_out[b]*invs);
                }
            }
            fclose(ffpc);
        }
    }

    printf("DONE %s | cum_neg_ptheta=%.4e (in=%.4e, out=%.4e) | cum_PiD=%.4e (in=%.4e, out=%.4e) | fpc_nsamp=%d\n",
           P.out_prefix, cum_ptheta_all, cum_ptheta_in, cum_ptheta_out,
           cum_PiD_all, cum_PiD_in, cum_PiD_out, fpc_nsamp);

    return 0;
}
