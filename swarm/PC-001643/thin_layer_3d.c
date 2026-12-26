/*
 * thin_layer_3d.c — Full 3D triply periodic thin-layer Navier-Stokes DNS
 * Domain: Lx = Ly = 2*pi, Lz = H = 2*pi / q_fund
 * Governing equations:
 *   du/dt + div(u \otimes u) = -grad p + nu grad^2 u - alpha u_bar + f(x,y,t)
 *   div u = 0
 * where u_bar is the vertical average (kz = 0 mode), and f acts strictly on
 * horizontal components of kz = 0 in [kf - dkf, kf + dkf].
 *
 * Conservative flux form needs only 3 c2r + 6 r2c = 9 3D FFTs per RK2 stage,
 * with exact 2/3-rule dealiasing and integrating-factor RK2.
 *
 * Build:
 *   gcc -O3 -march=native thin_layer_3d.c -L/lib/x86_64-linux-gnu -l:libfftw3.so.3 -lm -o thin_layer_3d
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef double fftw_complex[2];
typedef struct fftw_plan_s *fftw_plan;
#define FFTW_MEASURE 0U
#define FFTW_ESTIMATE (1U << 6)

extern void *fftw_malloc(size_t n);
extern void fftw_free(void *p);
extern fftw_plan fftw_plan_dft_r2c_3d(int n0, int n1, int n2, double *in, fftw_complex *out, unsigned flags);
extern fftw_plan fftw_plan_dft_c2r_3d(int n0, int n1, int n2, fftw_complex *in, double *out, unsigned flags);
extern void fftw_execute_dft_r2c(const fftw_plan p, double *in, fftw_complex *out);
extern void fftw_execute_dft_c2r(const fftw_plan p, fftw_complex *in, double *out);
extern void fftw_destroy_plan(fftw_plan p);

static uint64_t rng_s[4];
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static void rng_seed(uint64_t seed) {
    uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
    for (int i = 0; i < 4; i++) {
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        rng_s[i] = z ^ (z >> 31);
        z += 0x9e3779b97f4a7c15ULL;
    }
}
static inline double rng_u(void) {
    const uint64_t result = rotl(rng_s[1] * 5, 7) * 9;
    const uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0]; rng_s[3] ^= rng_s[1];
    rng_s[1] ^= rng_s[2]; rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t; rng_s[3] = rotl(rng_s[3], 45);
    return (result >> 11) * (1.0 / 9007199254740992.0);
}
static int has_spare = 0;
static double spare_g = 0.0;
static inline double rng_gauss(void) {
    if (has_spare) { has_spare = 0; return spare_g; }
    double u1 = rng_u(); if (u1 < 1e-300) u1 = 1e-300;
    double u2 = rng_u();
    double r = sqrt(-2.0 * log(u1));
    spare_g = r * sin(2.0 * M_PI * u2);
    has_spare = 1;
    return r * cos(2.0 * M_PI * u2);
}

static inline int k_of(int i, int N) { return (i <= N/2) ? i : i - N; }

typedef struct {
    int Nx, Ny, Nz, nzh;
    size_t nr, nc;
    double inv_nr, q;
    int kx_cut, ky_cut, kz_cut;
    fftw_plan pr2c, pc2r;
    double *rwrk;
    fftw_complex *cwrk;
    int nforce;
    size_t *f_idx;
    double *f_kx, *f_ky, *f_k;
} Grid3;

static fftw_complex *alloc_c(size_t n) {
    fftw_complex *p = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * n);
    memset(p, 0, sizeof(fftw_complex) * n);
    return p;
}
static double *alloc_r(size_t n) {
    double *p = (double *)fftw_malloc(sizeof(double) * n);
    memset(p, 0, sizeof(double) * n);
    return p;
}

static inline int is_kept(int ix, int iy, int iz, const Grid3 *g) {
    return (abs(ix) <= g->kx_cut && abs(iy) <= g->ky_cut && abs(iz) <= g->kz_cut);
}
static inline double mode_mult3(int iz, int Nz) {
    return (iz == 0 || iz == Nz/2) ? 1.0 : 2.0;
}

static void grid3_init(Grid3 *g, int Nx, int Ny, int Nz, double q, double kf, double dkf, unsigned flag) {
    g->Nx = Nx; g->Ny = Ny; g->Nz = Nz; g->nzh = Nz/2 + 1;
    g->nr = (size_t)Nx * Ny * Nz;
    g->nc = (size_t)Nx * Ny * g->nzh;
    g->inv_nr = 1.0 / (double)g->nr;
    g->q = q;
    g->kx_cut = (Nx - 1) / 3; g->ky_cut = (Ny - 1) / 3; g->kz_cut = (Nz - 1) / 3;
    g->rwrk = alloc_r(g->nr);
    g->cwrk = alloc_c(g->nc);
    g->pr2c = fftw_plan_dft_r2c_3d(Nx, Ny, Nz, g->rwrk, g->cwrk, flag);
    g->pc2r = fftw_plan_dft_c2r_3d(Nx, Ny, Nz, g->cwrk, g->rwrk, flag);

    /* Count forcing modes at iz=0, strictly upper half-plane to avoid conjugate double-count */
    int nf = 0;
    for (int i = 0; i < Nx; i++) {
        int ix = k_of(i, Nx);
        for (int j = 0; j < Ny; j++) {
            int iy = k_of(j, Ny);
            if (!is_kept(ix, iy, 0, g)) continue;
            double km = hypot((double)ix, (double)iy);
            if (km < kf - dkf || km > kf + dkf || km == 0.0) continue;
            if (iy < 0 || (iy == 0 && ix <= 0)) continue;
            nf++;
        }
    }
    g->nforce = nf;
    g->f_idx = (size_t *)malloc(sizeof(size_t) * (nf + 1));
    g->f_kx = (double *)malloc(sizeof(double) * (nf + 1));
    g->f_ky = (double *)malloc(sizeof(double) * (nf + 1));
    g->f_k = (double *)malloc(sizeof(double) * (nf + 1));
    int p = 0;
    for (int i = 0; i < Nx; i++) {
        int ix = k_of(i, Nx);
        for (int j = 0; j < Ny; j++) {
            int iy = k_of(j, Ny);
            if (!is_kept(ix, iy, 0, g)) continue;
            double km = hypot((double)ix, (double)iy);
            if (km < kf - dkf || km > kf + dkf || km == 0.0) continue;
            if (iy < 0 || (iy == 0 && ix <= 0)) continue;
            g->f_idx[p] = ((size_t)i * Ny + j) * g->nzh + 0;
            g->f_kx[p] = (double)ix;
            g->f_ky[p] = (double)iy;
            g->f_k[p] = km;
            p++;
        }
    }
}

static void grid3_free(Grid3 *g) {
    fftw_destroy_plan(g->pr2c); fftw_destroy_plan(g->pc2r);
    fftw_free(g->rwrk); fftw_free(g->cwrk);
    free(g->f_idx); free(g->f_kx); free(g->f_ky); free(g->f_k);
}

static inline void c2r3(const Grid3 *g, const fftw_complex *in, double *out) {
    memcpy(g->cwrk, in, sizeof(fftw_complex) * g->nc);
    fftw_execute_dft_c2r(g->pc2r, g->cwrk, out);
}
static inline void r2c3(const Grid3 *g, double *in, fftw_complex *out) {
    fftw_execute_dft_r2c(g->pr2c, in, out);
    double s = g->inv_nr;
    int Nx=g->Nx, Ny=g->Ny, nzh=g->nzh;
    for (int i = 0; i < Nx; i++) {
        int ix = k_of(i, Nx);
        int okx = (abs(ix) <= g->kx_cut);
        for (int j = 0; j < Ny; j++) {
            int iy = k_of(j, Ny);
            int okxy = okx && (abs(iy) <= g->ky_cut);
            size_t base = ((size_t)i * Ny + j) * nzh;
            for (int k = 0; k < nzh; k++) {
                if (okxy && k <= g->kz_cut) {
                    out[base + k][0] *= s;
                    out[base + k][1] *= s;
                } else {
                    out[base + k][0] = 0.0;
                    out[base + k][1] = 0.0;
                }
            }
        }
    }
}

typedef struct {
    double *ux, *uy, *uz;
    double *t1, *t2, *t3, *t4, *t5, *t6;
    fftw_complex *c1, *c2, *c3, *c4, *c5, *c6;
} Work3;

static Work3 work3_alloc(const Grid3 *g) {
    Work3 w;
    w.ux=alloc_r(g->nr); w.uy=alloc_r(g->nr); w.uz=alloc_r(g->nr);
    w.t1=alloc_r(g->nr); w.t2=alloc_r(g->nr); w.t3=alloc_r(g->nr);
    w.t4=alloc_r(g->nr); w.t5=alloc_r(g->nr); w.t6=alloc_r(g->nr);
    w.c1=alloc_c(g->nc); w.c2=alloc_c(g->nc); w.c3=alloc_c(g->nc);
    w.c4=alloc_c(g->nc); w.c5=alloc_c(g->nc); w.c6=alloc_c(g->nc);
    return w;
}
static void work3_free(Work3 *w) {
    fftw_free(w->ux); fftw_free(w->uy); fftw_free(w->uz);
    fftw_free(w->t1); fftw_free(w->t2); fftw_free(w->t3);
    fftw_free(w->t4); fftw_free(w->t5); fftw_free(w->t6);
    fftw_free(w->c1); fftw_free(w->c2); fftw_free(w->c3);
    fftw_free(w->c4); fftw_free(w->c5); fftw_free(w->c6);
}

static void rhs3(const Grid3 *g, Work3 *w,
                 const fftw_complex *uxh, const fftw_complex *uyh, const fftw_complex *uzh,
                 fftw_complex *rx, fftw_complex *ry, fftw_complex *rz) {
    c2r3(g, uxh, w->ux); c2r3(g, uyh, w->uy); c2r3(g, uzh, w->uz);
    for (size_t i = 0; i < g->nr; i++) {
        double a=w->ux[i], b=w->uy[i], c=w->uz[i];
        w->t1[i] = a*a; w->t2[i] = b*b; w->t3[i] = c*c;
        w->t4[i] = a*b; w->t5[i] = a*c; w->t6[i] = b*c;
    }
    r2c3(g, w->t1, w->c1); r2c3(g, w->t2, w->c2); r2c3(g, w->t3, w->c3);
    r2c3(g, w->t4, w->c4); r2c3(g, w->t5, w->c5); r2c3(g, w->t6, w->c6);

    int Nx=g->Nx, Ny=g->Ny, nzh=g->nzh;
    double q = g->q;
    for (int i = 0; i < Nx; i++) {
        double kx = (double)k_of(i, Nx);
        for (int j = 0; j < Ny; j++) {
            double ky = (double)k_of(j, Ny);
            size_t base = ((size_t)i * Ny + j) * nzh;
            for (int k = 0; k < nzh; k++) {
                size_t idx = base + k;
                if (!is_kept(k_of(i,Nx), k_of(j,Ny), k, g)) {
                    rx[idx][0]=rx[idx][1]=ry[idx][0]=ry[idx][1]=rz[idx][0]=rz[idx][1]=0.0;
                    continue;
                }
                double kz = q * (double)k;
                double k2 = kx*kx + ky*ky + kz*kz;
                /* -N = -i(kx T1 + ky T4 + kz T5, kx T4 + ky T2 + kz T6, kx T5 + ky T6 + kz T3) */
                double nxr =  (kx*w->c1[idx][1] + ky*w->c4[idx][1] + kz*w->c5[idx][1]);
                double nxi = -(kx*w->c1[idx][0] + ky*w->c4[idx][0] + kz*w->c5[idx][0]);
                double nyr =  (kx*w->c4[idx][1] + ky*w->c2[idx][1] + kz*w->c6[idx][1]);
                double nyi = -(kx*w->c4[idx][0] + ky*w->c2[idx][0] + kz*w->c6[idx][0]);
                double nzr =  (kx*w->c5[idx][1] + ky*w->c6[idx][1] + kz*w->c3[idx][1]);
                double nzi = -(kx*w->c5[idx][0] + ky*w->c6[idx][0] + kz*w->c3[idx][0]);
                if (k2 > 0.0) {
                    double dotr = (kx*nxr + ky*nyr + kz*nzr) / k2;
                    double doti = (kx*nxi + ky*nyi + kz*nzi) / k2;
                    nxr -= kx*dotr; nxi -= kx*doti;
                    nyr -= ky*dotr; nyi -= ky*doti;
                    nzr -= kz*dotr; nzi -= kz*doti;
                } else {
                    nxr=nxi=nyr=nyi=nzr=nzi=0.0;
                }
                rx[idx][0]=nxr; rx[idx][1]=nxi;
                ry[idx][0]=nyr; ry[idx][1]=nyi;
                rz[idx][0]=nzr; rz[idx][1]=nzi;
            }
        }
    }
}

static void apply_forcing3(const Grid3 *g, fftw_complex *uxh, fftw_complex *uyh, double eps, double dt,
                           double *fx_r, double *fx_i, double *fy_r, double *fy_i) {
    if (eps <= 0.0 || g->nforce == 0) return;
    double sig_u = sqrt(eps * dt / (double)g->nforce);
    double inv_s2 = 1.0 / sqrt(2.0);
    int Nx=g->Nx, Ny=g->Ny, nzh=g->nzh;
    for (int p = 0; p < g->nforce; p++) {
        size_t idx = g->f_idx[p];
        int ix = (int)g->f_kx[p], iy = (int)g->f_ky[p];
        /* Solenoidal unit vector in 2D: e = (-ky, kx) / k */
        double ex = -g->f_ky[p] / g->f_k[p];
        double ey =  g->f_kx[p] / g->f_k[p];
        double gr = rng_gauss() * inv_s2 * sig_u;
        double gi = rng_gauss() * inv_s2 * sig_u;
        double dxr = ex * gr, dxi = ex * gi;
        double dyr = ey * gr, dyi = ey * gi;
        fx_r[p]=dxr; fx_i[p]=dxi; fy_r[p]=dyr; fy_i[p]=dyi;
        uxh[idx][0] += dxr; uxh[idx][1] += dxi;
        uyh[idx][0] += dyr; uyh[idx][1] += dyi;
        /* Mirror conjugate mode (-ix, -iy, 0) on the iz=0 plane! */
        int mi = (ix == 0) ? 0 : (ix > 0 ? Nx - ix : -ix);
        int mj = (iy == 0) ? 0 : (iy > 0 ? Ny - iy : -iy);
        size_t midx = ((size_t)mi * Ny + mj) * nzh + 0;
        uxh[midx][0] += dxr; uxh[midx][1] -= dxi;
        uyh[midx][0] += dyr; uyh[midx][1] -= dyi;
    }
}

static void add_half_forcing3(const Grid3 *g, fftw_complex *uxh, fftw_complex *uyh, double half_fac_val,
                              double nu, double alpha, double dt,
                              const double *fx_r, const double *fx_i, const double *fy_r, const double *fy_i,
                              double *dE_out) {
    (void)half_fac_val;
    int Nx=g->Nx, Ny=g->Ny, nzh=g->nzh;
    double dE = 0.0;
    for (int p = 0; p < g->nforce; p++) {
        size_t idx = g->f_idx[p];
        int ix = (int)g->f_kx[p], iy = (int)g->f_ky[p];
        double k2 = g->f_k[p] * g->f_k[p];
        double h = exp(-0.5 * (nu * k2 + alpha) * dt);
        double dxr = h*fx_r[p], dxi = h*fx_i[p], dyr = h*fy_r[p], dyi = h*fy_i[p];
        double olde = uxh[idx][0]*uxh[idx][0]+uxh[idx][1]*uxh[idx][1]
                    + uyh[idx][0]*uyh[idx][0]+uyh[idx][1]*uyh[idx][1];
        uxh[idx][0] += dxr; uxh[idx][1] += dxi;
        uyh[idx][0] += dyr; uyh[idx][1] += dyi;
        double newe = uxh[idx][0]*uxh[idx][0]+uxh[idx][1]*uxh[idx][1]
                    + uyh[idx][0]*uyh[idx][0]+uyh[idx][1]*uyh[idx][1];
        dE += (newe - olde);
        int mi = (ix == 0) ? 0 : (ix > 0 ? Nx - ix : -ix);
        int mj = (iy == 0) ? 0 : (iy > 0 ? Ny - iy : -iy);
        size_t midx = ((size_t)mi * Ny + mj) * nzh + 0;
        uxh[midx][0] += dxr; uxh[midx][1] -= dxi;
        uyh[midx][0] += dyr; uyh[midx][1] -= dyi;
    }
    *dE_out = dE;
}

static void diag3(const Grid3 *g, double nu, double alpha,
                  const fftw_complex *uxh, const fftw_complex *uyh, const fftw_complex *uzh,
                  double *E2D, double *E3D, double *E1, double *E2, double *Ege2, double *Euz0,
                  double *diss2D, double *diss3D) {
    int Nx=g->Nx, Ny=g->Ny, Nz=g->Nz, nzh=g->nzh;
    double q=g->q;
    double e2=0, e3=0, e1=0, eh2=0, eg2=0, euz=0, d2=0, d3=0;
    for (int i = 0; i < Nx; i++) {
        double kx = (double)k_of(i, Nx);
        for (int j = 0; j < Ny; j++) {
            double ky = (double)k_of(j, Ny);
            size_t base = ((size_t)i * Ny + j) * nzh;
            for (int k = 0; k < nzh; k++) {
                if (!is_kept(k_of(i,Nx), k_of(j,Ny), k, g)) continue;
                size_t idx = base + k;
                double mm = mode_mult3(k, Nz);
                double u2 = uxh[idx][0]*uxh[idx][0]+uxh[idx][1]*uxh[idx][1]
                          + uyh[idx][0]*uyh[idx][0]+uyh[idx][1]*uyh[idx][1]
                          + uzh[idx][0]*uzh[idx][0]+uzh[idx][1]*uzh[idx][1];
                double kz = q * k;
                double k2 = kx*kx + ky*ky + kz*kz;
                double ek = 0.5 * mm * u2;
                if (k == 0) {
                    e2 += ek;
                    euz += 0.5 * mm * (uzh[idx][0]*uzh[idx][0]+uzh[idx][1]*uzh[idx][1]);
                    d2 += mm * (nu*k2 + alpha) * u2;
                } else {
                    e3 += ek;
                    d3 += mm * nu * k2 * u2;
                    if (k == 1) e1 += ek;
                    else if (k == 2) eh2 += ek;
                    if (k >= 2) eg2 += ek;
                }
            }
        }
    }
    *E2D=e2; *E3D=e3; *E1=e1; *E2=eh2; *Ege2=eg2; *Euz0=euz; *diss2D=d2; *diss3D=d3;
}

static void init_vel3(const Grid3 *g, fftw_complex *uxh, fftw_complex *uyh, fftw_complex *uzh,
                      double kf, double E2D0, double E3D0) {
    int Nx=g->Nx, Ny=g->Ny, Nz=g->Nz, nzh=g->nzh;
    double q = g->q;
    double e2 = 0.0, e3 = 0.0;
    /* Populate 2D strictly Hermitian modes on iz=0 */
    for (int i = 0; i < Nx; i++) {
        int ix = k_of(i, Nx);
        for (int j = 0; j < Ny; j++) {
            int iy = k_of(j, Ny);
            if (!is_kept(ix, iy, 0, g)) continue;
            if (iy < 0 || (iy == 0 && ix <= 0)) continue;
            double km = hypot((double)ix, (double)iy);
            if (km >= kf - 1.5 && km <= kf + 1.5 && km > 0) {
                double ex = -iy/km, ey = ix/km;
                double gr = rng_gauss(), gi = rng_gauss();
                size_t idx = ((size_t)i * Ny + j) * nzh;
                uxh[idx][0]=ex*gr; uxh[idx][1]=ex*gi;
                uyh[idx][0]=ey*gr; uyh[idx][1]=ey*gi;
                int mi = (ix == 0) ? 0 : (ix > 0 ? Nx - ix : -ix);
                int mj = (iy == 0) ? 0 : (iy > 0 ? Ny - iy : -iy);
                size_t midx = ((size_t)mi * Ny + mj) * nzh;
                uxh[midx][0]=ex*gr; uxh[midx][1]=-ex*gi;
                uyh[midx][0]=ey*gr; uyh[midx][1]=-ey*gi;
                e2 += gr*gr + gi*gi;
            }
        }
    }
    /* Populate 3D modes at iz >= 1 */
    for (int i = 0; i < Nx; i++) {
        int ix = k_of(i, Nx);
        for (int j = 0; j < Ny; j++) {
            int iy = k_of(j, Ny);
            double km = hypot((double)ix, (double)iy);
            if (km < 1.0 || km > 2.5*kf) continue;
            double env = exp(-0.5*(km-kf)*(km-kf)/(0.5*kf*0.5*kf));
            for (int k = 1; k < nzh; k++) {
                if (!is_kept(ix, iy, k, g)) continue;
                size_t idx = ((size_t)i * Ny + j) * nzh + k;
                double kx = ix, ky = iy, kz = q*k;
                double k2 = kx*kx+ky*ky+kz*kz;
                double ax=env*rng_gauss(), ai=env*rng_gauss();
                double bx=env*rng_gauss(), bi=env*rng_gauss();
                double cx=env*rng_gauss(), ci=env*rng_gauss();
                double dr=(kx*ax+ky*bx+kz*cx)/k2, di=(kx*ai+ky*bi+kz*ci)/k2;
                ax-=kx*dr; ai-=kx*di; bx-=ky*dr; bi-=ky*di; cx-=kz*dr; ci-=kz*di;
                uxh[idx][0]=ax; uxh[idx][1]=ai; uyh[idx][0]=bx; uyh[idx][1]=bi; uzh[idx][0]=cx; uzh[idx][1]=ci;
                e3 += 0.5*mode_mult3(k,Nz)*(ax*ax+ai*ai+bx*bx+bi*bi+cx*cx+ci*ci);
            }
        }
    }
    double s2 = (e2 > 0) ? sqrt(E2D0 / e2) : 0.0;
    double s3 = (e3 > 0) ? sqrt(E3D0 / e3) : 0.0;
    for (int i = 0; i < Nx; i++) for (int j = 0; j < Ny; j++) {
        size_t base = ((size_t)i * Ny + j) * nzh;
        uxh[base][0]*=s2; uxh[base][1]*=s2; uyh[base][0]*=s2; uyh[base][1]*=s2;
        for (int k = 1; k < nzh; k++) {
            uxh[base+k][0]*=s3; uxh[base+k][1]*=s3;
            uyh[base+k][0]*=s3; uyh[base+k][1]*=s3;
            uzh[base+k][0]*=s3; uzh[base+k][1]*=s3;
        }
    }
}

static int run_tests3(void) {
    printf("=== Running thin_layer_3d unit tests ===\n");
    Grid3 g; grid3_init(&g, 32, 32, 12, 8.0, 4.0, 1.0, FFTW_ESTIMATE);
    Work3 w = work3_alloc(&g);
    rng_seed(99);
    fftw_complex *ux=alloc_c(g.nc), *uy=alloc_c(g.nc), *uz=alloc_c(g.nc);
    fftw_complex *t1[3], *k1[3], *k2[3], *k3[3], *k4[3];
    for (int f=0;f<3;f++){ t1[f]=alloc_c(g.nc); k1[f]=alloc_c(g.nc); k2[f]=alloc_c(g.nc); k3[f]=alloc_c(g.nc); k4[f]=alloc_c(g.nc); }
    init_vel3(&g, ux, uy, uz, 4.0, 0.6, 0.4);
    double e2,e3,e1,eh2,eg2,euz,d2,d3;
    diag3(&g, 0, 0, ux, uy, uz, &e2,&e3,&e1,&eh2,&eg2,&euz,&d2,&d3);
    double Et0 = e2 + e3, dt = 0.002;
    for (int s=0;s<100;s++){
        rhs3(&g,&w, ux,uy,uz, k1[0],k1[1],k1[2]);
        for (size_t i=0;i<g.nc;i++){ t1[0][i][0]=ux[i][0]+0.5*dt*k1[0][i][0]; t1[0][i][1]=ux[i][1]+0.5*dt*k1[0][i][1];
            t1[1][i][0]=uy[i][0]+0.5*dt*k1[1][i][0]; t1[1][i][1]=uy[i][1]+0.5*dt*k1[1][i][1];
            t1[2][i][0]=uz[i][0]+0.5*dt*k1[2][i][0]; t1[2][i][1]=uz[i][1]+0.5*dt*k1[2][i][1]; }
        rhs3(&g,&w, t1[0],t1[1],t1[2], k2[0],k2[1],k2[2]);
        for (size_t i=0;i<g.nc;i++){ t1[0][i][0]=ux[i][0]+0.5*dt*k2[0][i][0]; t1[0][i][1]=ux[i][1]+0.5*dt*k2[0][i][1];
            t1[1][i][0]=uy[i][0]+0.5*dt*k2[1][i][0]; t1[1][i][1]=uy[i][1]+0.5*dt*k2[1][i][1];
            t1[2][i][0]=uz[i][0]+0.5*dt*k2[2][i][0]; t1[2][i][1]=uz[i][1]+0.5*dt*k2[2][i][1]; }
        rhs3(&g,&w, t1[0],t1[1],t1[2], k3[0],k3[1],k3[2]);
        for (size_t i=0;i<g.nc;i++){ t1[0][i][0]=ux[i][0]+dt*k3[0][i][0]; t1[0][i][1]=ux[i][1]+dt*k3[0][i][1];
            t1[1][i][0]=uy[i][0]+dt*k3[1][i][0]; t1[1][i][1]=uy[i][1]+dt*k3[1][i][1];
            t1[2][i][0]=uz[i][0]+dt*k3[2][i][0]; t1[2][i][1]=uz[i][1]+dt*k3[2][i][1]; }
        rhs3(&g,&w, t1[0],t1[1],t1[2], k4[0],k4[1],k4[2]);
        for (size_t i=0;i<g.nc;i++){
            ux[i][0]+=(dt/6.0)*(k1[0][i][0]+2*k2[0][i][0]+2*k3[0][i][0]+k4[0][i][0]);
            ux[i][1]+=(dt/6.0)*(k1[0][i][1]+2*k2[0][i][1]+2*k3[0][i][1]+k4[0][i][1]);
            uy[i][0]+=(dt/6.0)*(k1[1][i][0]+2*k2[1][i][0]+2*k3[1][i][0]+k4[1][i][0]);
            uy[i][1]+=(dt/6.0)*(k1[1][i][1]+2*k2[1][i][1]+2*k3[1][i][1]+k4[1][i][1]);
            uz[i][0]+=(dt/6.0)*(k1[2][i][0]+2*k2[2][i][0]+2*k3[2][i][0]+k4[2][i][0]);
            uz[i][1]+=(dt/6.0)*(k1[2][i][1]+2*k2[2][i][1]+2*k3[2][i][1]+k4[2][i][1]);
        }
    }
    diag3(&g, 0, 0, ux, uy, uz, &e2,&e3,&e1,&eh2,&eg2,&euz,&d2,&d3);
    /* Verify Hermitian symmetry via max imaginary part of c2r(ux) check indirectly by energy balance */
    printf("Test 1 (3D inviscid E consv): dE/E = %.3e (E2D->%.4f, E3D->%.4f, E1=%.4f, E2=%.4f)\n",
           fabs(e2+e3-Et0)/Et0, e2, e3, e1, eh2);
    /* Verify forcing rate with zero initial field */
    memset(ux,0,sizeof(fftw_complex)*g.nc); memset(uy,0,sizeof(fftw_complex)*g.nc); memset(uz,0,sizeof(fftw_complex)*g.nc);
    double *fxr=calloc(g.nforce+1,8), *fxi=calloc(g.nforce+1,8), *fyr=calloc(g.nforce+1,8), *fyi=calloc(g.nforce+1,8);
    double sE=0;
    for (int r=0;r<1000;r++) {
        apply_forcing3(&g, ux, uy, 1.0, 0.01, fxr, fxi, fyr, fyi);
        diag3(&g,0,0,ux,uy,uz,&e2,&e3,&e1,&eh2,&eg2,&euz,&d2,&d3);
        sE = e2;
    }
    printf("Test 2 (3D forcing injection rate): E/(eps*T) = %.4f (nforce=%d)\n", sE/10.0, g.nforce);
    free(fxr); free(fxi); free(fyr); free(fyi);
    for (int f=0;f<3;f++){ fftw_free(t1[f]); fftw_free(k1[f]); fftw_free(k2[f]); fftw_free(k3[f]); fftw_free(k4[f]); }
    fftw_free(ux); fftw_free(uy); fftw_free(uz);
    work3_free(&w); grid3_free(&g);
    return 0;
}

static double now_s(void) {
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

int main(int argc, char **argv) {
    if (argc > 1 && !strcmp(argv[1], "--test")) return run_tests3();
    int Nx=128, Ny=128, Nz=8;
    double q=20.0, kf=8.0, dkf=1.0, eps=1.0, nu=0.005, alpha=1.0;
    double dt=0.005, tspin=10.0, tend=150.0, diag_dt=0.2, e3d0=1e-3;
    uint64_t seed=777;
    char out_csv[512] = "out3d.csv";
    for (int i=1;i<argc;i++){
        if (!strcmp(argv[i],"--N") && i+1<argc){ Nx=Ny=atoi(argv[++i]); }
        else if (!strcmp(argv[i],"--Nz") && i+1<argc) Nz=atoi(argv[++i]);
        else if (!strcmp(argv[i],"--q") && i+1<argc) q=atof(argv[++i]);
        else if (!strcmp(argv[i],"--kf") && i+1<argc) kf=atof(argv[++i]);
        else if (!strcmp(argv[i],"--dkf") && i+1<argc) dkf=atof(argv[++i]);
        else if (!strcmp(argv[i],"--eps") && i+1<argc) eps=atof(argv[++i]);
        else if (!strcmp(argv[i],"--nu") && i+1<argc) nu=atof(argv[++i]);
        else if (!strcmp(argv[i],"--alpha") && i+1<argc) alpha=atof(argv[++i]);
        else if (!strcmp(argv[i],"--dt") && i+1<argc) dt=atof(argv[++i]);
        else if (!strcmp(argv[i],"--tspin") && i+1<argc) tspin=atof(argv[++i]);
        else if (!strcmp(argv[i],"--tend") && i+1<argc) tend=atof(argv[++i]);
        else if (!strcmp(argv[i],"--diag") && i+1<argc) diag_dt=atof(argv[++i]);
        else if (!strcmp(argv[i],"--e3d0") && i+1<argc) e3d0=atof(argv[++i]);
        else if (!strcmp(argv[i],"--seed") && i+1<argc) seed=strtoull(argv[++i],NULL,10);
        else if (!strcmp(argv[i],"--out") && i+1<argc) strncpy(out_csv,argv[++i],511);
        else { fprintf(stderr, "Unknown arg: %s\n", argv[i]); return 1; }
    }
    rng_seed(seed);
    Grid3 g; grid3_init(&g, Nx, Ny, Nz, q, kf, dkf, FFTW_MEASURE);
    Work3 w = work3_alloc(&g);
    fftw_complex *ux=alloc_c(g.nc), *uy=alloc_c(g.nc), *uz=alloc_c(g.nc);
    fftw_complex *uxp=alloc_c(g.nc), *uyp=alloc_c(g.nc), *uzp=alloc_c(g.nc);
    fftw_complex *r1x=alloc_c(g.nc), *r1y=alloc_c(g.nc), *r1z=alloc_c(g.nc);
    fftw_complex *r2x=alloc_c(g.nc), *r2y=alloc_c(g.nc), *r2z=alloc_c(g.nc);
    double *ef = (double *)malloc(sizeof(double) * g.nc);
    for (int i=0;i<Nx;i++){ double kx=k_of(i,Nx);
        for (int j=0;j<Ny;j++){ double ky=k_of(j,Ny);
            size_t base = ((size_t)i*Ny+j)*g.nzh;
            for (int k=0;k<g.nzh;k++){ double kz=q*k;
                double lam = nu*(kx*kx+ky*ky+kz*kz) + (k==0 ? alpha : 0.0);
                ef[base+k] = exp(-lam*dt);
            }
        }
    }
    double E0 = fmin(2.0, fmax(0.05, eps/(alpha + nu*kf*kf)));
    init_vel3(&g, ux, uy, uz, kf, E0, e3d0);
    double *fxr=calloc(g.nforce+1,8), *fxi=calloc(g.nforce+1,8), *fyr=calloc(g.nforce+1,8), *fyi=calloc(g.nforce+1,8);

    int nsteps = (int)llround(tend/dt), nspin = (int)llround(tspin/dt);
    int diag_every = (int)llround(diag_dt/dt); if (diag_every<1) diag_every=1;
    FILE *fp = fopen(out_csv, "w");
    fprintf(fp, "t,E2D,E3D,E1,E2,Ege2,Euz0,diss2D,diss3D,inj\n");
    printf("# 3D Nx=%d Ny=%d Nz=%d q=%.3f kf=%.1f nu=%.6g alpha=%.6g dt=%.5g tend=%.1f seed=%llu nforce=%d\n",
           Nx,Ny,Nz,q,kf,nu,alpha,dt,tend,(unsigned long long)seed,g.nforce);
    fflush(stdout);
    double t0 = now_s(), sum_inj=0; int n_inj=0;
    for (int s=0; s<nsteps; s++){
        rhs3(&g,&w, ux,uy,uz, r1x,r1y,r1z);
        for (size_t i=0;i<g.nc;i++){ double f=ef[i];
            uxp[i][0]=f*(ux[i][0]+dt*r1x[i][0]); uxp[i][1]=f*(ux[i][1]+dt*r1x[i][1]);
            uyp[i][0]=f*(uy[i][0]+dt*r1y[i][0]); uyp[i][1]=f*(uy[i][1]+dt*r1y[i][1]);
            uzp[i][0]=f*(uz[i][0]+dt*r1z[i][0]); uzp[i][1]=f*(uz[i][1]+dt*r1z[i][1]);
        }
        apply_forcing3(&g, uxp, uyp, eps, dt, fxr, fxi, fyr, fyi);
        rhs3(&g,&w, uxp,uyp,uzp, r2x,r2y,r2z);
        for (size_t i=0;i<g.nc;i++){ double f=ef[i];
            ux[i][0]=f*ux[i][0]+0.5*dt*(f*r1x[i][0]+r2x[i][0]);
            ux[i][1]=f*ux[i][1]+0.5*dt*(f*r1x[i][1]+r2x[i][1]);
            uy[i][0]=f*uy[i][0]+0.5*dt*(f*r1y[i][0]+r2y[i][0]);
            uy[i][1]=f*uy[i][1]+0.5*dt*(f*r1y[i][1]+r2y[i][1]);
            uz[i][0]=f*uz[i][0]+0.5*dt*(f*r1z[i][0]+r2z[i][0]);
            uz[i][1]=f*uz[i][1]+0.5*dt*(f*r1z[i][1]+r2z[i][1]);
        }
        double dE=0;
        add_half_forcing3(&g, ux, uy, 0, nu, alpha, dt, fxr, fxi, fyr, fyi, &dE);
        sum_inj += dE/dt; n_inj++;
        double t = (s+1)*dt;
        if ((s+1) >= nspin && (s+1) % diag_every == 0){
            double e2,e3,e1,eh2,eg2,euz,d2,d3;
            diag3(&g, nu, alpha, ux,uy,uz, &e2,&e3,&e1,&eh2,&eg2,&euz,&d2,&d3);
            if (!isfinite(e2)||!isfinite(e3)){ fprintf(stderr,"BLOWUP 3D t=%.4f\n",t); fclose(fp); return 2; }
            fprintf(fp, "%.5f,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    t,e2,e3,e1,eh2,eg2,euz,d2,d3,sum_inj/n_inj);
            sum_inj=0; n_inj=0;
        }
    }
    fclose(fp);
    printf("# DONE 3D %.2fs (%.2f ms/step) -> %s\n", now_s()-t0, 1000.0*(now_s()-t0)/nsteps, out_csv);
    return 0;
}
