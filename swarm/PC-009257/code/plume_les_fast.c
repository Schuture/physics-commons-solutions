/*
 * plume_les_fast.c -- Spatially developing 3D incompressible Boussinesq LES solver
 *                     (PC-009257). Identical discretization to plume_les.c, with
 *                     branchless direct-pointer interior loops for ~3x faster f64
 *                     execution (verified to machine precision against plume_les.c).
 *
 * Compile:
 *   gcc -O3 -march=native -fopenmp -Wall -Wextra -Wno-unused-parameter \
 *       work/PC-009257/plume_les_fast.c -l:libfftw3.so.3 -lm -o work/PC-009257/plume_les
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>

typedef void *fftw_plan;
#define FFTW_RODFT01 8
#define FFTW_RODFT10 9
#define FFTW_ESTIMATE (1U << 6)

extern fftw_plan fftw_plan_r2r_2d(int n0, int n1, double *in, double *out,
                                  int kind0, int kind1, unsigned flags);
extern void fftw_execute_r2r(const fftw_plan p, double *in, double *out);
extern void fftw_destroy_plan(fftw_plan p);
extern void *fftw_malloc(size_t n);
extern void fftw_free(void *p);

static inline double maxd(double a, double b) { return a > b ? a : b; }
static inline double mind(double a, double b) { return a < b ? a : b; }
static inline double clampd(double x, double lo, double hi) {
    return x < lo ? lo : (x > hi ? hi : x);
}
static inline int clampi(int x, int lo, int hi) {
    return x < lo ? lo : (x > hi ? hi : x);
}

static inline double vanleer(double r) {
    return (r <= 0.0) ? 0.0 : ((2.0 * r) / (1.0 + r));
}

static inline double tvd_face_flux(double uf, double fm2, double fm1, double fp1, double fp2) {
    if (uf >= 0.0) {
        double d1 = fp1 - fm1;
        double d0 = fm1 - fm2;
        double r = (fabs(d1) > 1e-30) ? (d0 / d1) : 0.0;
        return uf * (fm1 + 0.5 * vanleer(r) * d1);
    } else {
        double d1 = fm1 - fp1;
        double d0 = fp1 - fp2;
        double r = (fabs(d1) > 1e-30) ? (d0 / d1) : 0.0;
        return uf * (fp1 + 0.5 * vanleer(r) * d1);
    }
}

typedef struct {
    int nx, ny, nz;
    double lx, ly, lz;
    double dx, dy, dz;
    double Re0, Pr, Sc, Ri0, cV, Prt, Sct;
    int n_plumes;
    double sep, D_in, w0, b0, c0, pert_amp;
    int heat_mode; /* 0=none, 1=scalar (G_h * chi * c), 2=fixed-per-plume */
    double G_h, z1, z2, delta_h, fixed_Fdot_per_plume;
    double cfl, dt_max, t_end, t_spin, t_blk;
    int diag_every, n_threads, unit_test;
    char out_dir[512];
} Config;

static void default_config(Config *cfg) {
    memset(cfg, 0, sizeof(*cfg));
    cfg->nx = 32; cfg->ny = 24; cfg->nz = 48;
    cfg->lx = 12.0; cfg->ly = 10.0; cfg->lz = 18.0;
    cfg->Re0 = 2000.0; cfg->Pr = 0.7; cfg->Sc = 0.7; cfg->Ri0 = 0.5;
    cfg->cV = 0.07; cfg->Prt = 0.7; cfg->Sct = 0.7;
    cfg->n_plumes = 1; cfg->sep = 3.0; cfg->D_in = 1.0;
    cfg->w0 = 1.0; cfg->b0 = 0.5; cfg->c0 = 1.0;
    cfg->pert_amp = 0.04;
    cfg->heat_mode = 0; cfg->G_h = 0.0;
    cfg->z1 = 2.0; cfg->z2 = 10.0; cfg->delta_h = 0.5;
    cfg->cfl = 0.30; cfg->dt_max = 0.03;
    cfg->t_end = 5.0; cfg->t_spin = 2.0; cfg->t_blk = 1.0;
    cfg->diag_every = 10; cfg->n_threads = 1; cfg->unit_test = 0;
    strcpy(cfg->out_dir, "work/PC-009257/test_run");
}

static void parse_args(Config *cfg, int argc, char **argv) {
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--nx") && i + 1 < argc) cfg->nx = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--ny") && i + 1 < argc) cfg->ny = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--nz") && i + 1 < argc) cfg->nz = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--lx") && i + 1 < argc) cfg->lx = atof(argv[++i]);
        else if (!strcmp(argv[i], "--ly") && i + 1 < argc) cfg->ly = atof(argv[++i]);
        else if (!strcmp(argv[i], "--lz") && i + 1 < argc) cfg->lz = atof(argv[++i]);
        else if (!strcmp(argv[i], "--re") && i + 1 < argc) cfg->Re0 = atof(argv[++i]);
        else if (!strcmp(argv[i], "--pr") && i + 1 < argc) cfg->Pr = atof(argv[++i]);
        else if (!strcmp(argv[i], "--sc") && i + 1 < argc) cfg->Sc = atof(argv[++i]);
        else if (!strcmp(argv[i], "--ri") && i + 1 < argc) { cfg->Ri0 = atof(argv[++i]); cfg->b0 = cfg->Ri0 * cfg->w0 * cfg->w0 / cfg->D_in; }
        else if (!strcmp(argv[i], "--cv") && i + 1 < argc) cfg->cV = atof(argv[++i]);
        else if (!strcmp(argv[i], "--n_plumes") && i + 1 < argc) cfg->n_plumes = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--sep") && i + 1 < argc) cfg->sep = atof(argv[++i]);
        else if (!strcmp(argv[i], "--pert") && i + 1 < argc) cfg->pert_amp = atof(argv[++i]);
        else if (!strcmp(argv[i], "--heat_mode") && i + 1 < argc) cfg->heat_mode = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--gh") && i + 1 < argc) cfg->G_h = atof(argv[++i]);
        else if (!strcmp(argv[i], "--z1") && i + 1 < argc) cfg->z1 = atof(argv[++i]);
        else if (!strcmp(argv[i], "--z2") && i + 1 < argc) cfg->z2 = atof(argv[++i]);
        else if (!strcmp(argv[i], "--delta_h") && i + 1 < argc) cfg->delta_h = atof(argv[++i]);
        else if (!strcmp(argv[i], "--fixed_fdot") && i + 1 < argc) cfg->fixed_Fdot_per_plume = atof(argv[++i]);
        else if (!strcmp(argv[i], "--cfl") && i + 1 < argc) cfg->cfl = atof(argv[++i]);
        else if (!strcmp(argv[i], "--dt_max") && i + 1 < argc) cfg->dt_max = atof(argv[++i]);
        else if (!strcmp(argv[i], "--t_end") && i + 1 < argc) cfg->t_end = atof(argv[++i]);
        else if (!strcmp(argv[i], "--t_spin") && i + 1 < argc) cfg->t_spin = atof(argv[++i]);
        else if (!strcmp(argv[i], "--t_blk") && i + 1 < argc) cfg->t_blk = atof(argv[++i]);
        else if (!strcmp(argv[i], "--diag_every") && i + 1 < argc) cfg->diag_every = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--threads") && i + 1 < argc) cfg->n_threads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--unit_test") && i + 1 < argc) cfg->unit_test = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--out") && i + 1 < argc) strncpy(cfg->out_dir, argv[++i], 511);
    }
    cfg->dx = cfg->lx / cfg->nx;
    cfg->dy = cfg->ly / cfg->ny;
    cfg->dz = cfg->lz / cfg->nz;
}

static inline size_t idx_c(const Config *c, int i, int j, int k) { return ((size_t)k * c->ny + j) * c->nx + i; }
static inline size_t idx_u(const Config *c, int i, int j, int k) { return ((size_t)k * c->ny + j) * (c->nx + 1) + i; }
static inline size_t idx_v(const Config *c, int i, int j, int k) { return ((size_t)k * (c->ny + 1) + j) * c->nx + i; }
static inline size_t idx_w(const Config *c, int i, int j, int k) { return ((size_t)k * c->ny + j) * c->nx + i; }

typedef struct {
    fftw_plan fwd, inv;
    double **buf;
    double *lam_xy;
    int n_threads, nx, ny, nz;
    double dx, dy, dz;
} PoissonSolver;

static PoissonSolver *poisson_create(const Config *c, int n_threads) {
    PoissonSolver *ps = calloc(1, sizeof(PoissonSolver));
    ps->nx = c->nx; ps->ny = c->ny; ps->nz = c->nz;
    ps->dx = c->dx; ps->dy = c->dy; ps->dz = c->dz;
    ps->n_threads = n_threads;
    ps->buf = malloc(n_threads * sizeof(double *));
    for (int t = 0; t < n_threads; t++)
        ps->buf[t] = fftw_malloc((size_t)c->ny * c->nx * sizeof(double));
    ps->fwd = fftw_plan_r2r_2d(c->ny, c->nx, ps->buf[0], ps->buf[0], FFTW_RODFT10, FFTW_RODFT10, FFTW_ESTIMATE);
    ps->inv = fftw_plan_r2r_2d(c->ny, c->nx, ps->buf[0], ps->buf[0], FFTW_RODFT01, FFTW_RODFT01, FFTW_ESTIMATE);
    ps->lam_xy = malloc((size_t)c->ny * c->nx * sizeof(double));
    const double pi = 3.14159265358979323846;
    for (int j = 0; j < c->ny; j++) {
        double ly = -4.0 / (c->dy * c->dy) * pow(sin(pi * (j + 1) / (2.0 * c->ny)), 2.0);
        for (int i = 0; i < c->nx; i++) {
            double lx = -4.0 / (c->dx * c->dx) * pow(sin(pi * (i + 1) / (2.0 * c->nx)), 2.0);
            ps->lam_xy[(size_t)j * c->nx + i] = lx + ly;
        }
    }
    return ps;
}

static void poisson_destroy(PoissonSolver *ps) {
    fftw_destroy_plan(ps->fwd);
    fftw_destroy_plan(ps->inv);
    for (int t = 0; t < ps->n_threads; t++) fftw_free(ps->buf[t]);
    free(ps->buf); free(ps->lam_xy); free(ps);
}

static void poisson_solve(PoissonSolver *ps, double *p) {
    const int nx = ps->nx, ny = ps->ny, nz = ps->nz;
    const size_t nxy = (size_t)nx * ny;
    const double inv_dz2 = 1.0 / (ps->dz * ps->dz);
    const double norm = 1.0 / (4.0 * (double)nx * (double)ny);

    #pragma omp parallel for schedule(static)
    for (int k = 0; k < nz; k++) {
        int tid = omp_get_thread_num();
        double *b = ps->buf[tid];
        double *src = p + (size_t)k * nxy;
        memcpy(b, src, nxy * sizeof(double));
        fftw_execute_r2r(ps->fwd, b, b);
        memcpy(src, b, nxy * sizeof(double));
    }

    #pragma omp parallel
    {
        double *c_prime = malloc((size_t)nz * sizeof(double));
        double *d_prime = malloc((size_t)nz * sizeof(double));
        #pragma omp for schedule(static)
        for (size_t m = 0; m < nxy; m++) {
            double lxy = ps->lam_xy[m];
            double diag = lxy - inv_dz2;
            c_prime[0] = inv_dz2 / diag;
            d_prime[0] = p[m] / diag;
            for (int k = 1; k < nz - 1; k++) {
                diag = lxy - 2.0 * inv_dz2;
                double denom = diag - inv_dz2 * c_prime[k - 1];
                c_prime[k] = inv_dz2 / denom;
                d_prime[k] = (p[(size_t)k * nxy + m] - inv_dz2 * d_prime[k - 1]) / denom;
            }
            if (nz > 1) {
                diag = lxy - 3.0 * inv_dz2;
                double denom = diag - inv_dz2 * c_prime[nz - 2];
                d_prime[nz - 1] = (p[(size_t)(nz - 1) * nxy + m] - inv_dz2 * d_prime[nz - 2]) / denom;
            }
            p[(size_t)(nz - 1) * nxy + m] = d_prime[nz - 1];
            for (int k = nz - 2; k >= 0; k--)
                p[(size_t)k * nxy + m] = d_prime[k] - c_prime[k] * p[(size_t)(k + 1) * nxy + m];
        }
        free(c_prime); free(d_prime);
    }

    #pragma omp parallel for schedule(static)
    for (int k = 0; k < nz; k++) {
        int tid = omp_get_thread_num();
        double *b = ps->buf[tid];
        double *src = p + (size_t)k * nxy;
        memcpy(b, src, nxy * sizeof(double));
        fftw_execute_r2r(ps->inv, b, b);
        for (size_t m = 0; m < nxy; m++) src[m] = b[m] * norm;
    }
}

static inline double chi_hiz(const Config *c, double z) {
    if (c->heat_mode == 0 || c->z2 <= c->z1) return 0.0;
    return 0.5 * (tanh((z - c->z1) / c->delta_h) - tanh((z - c->z2) / c->delta_h));
}

static double inlet_mask(const Config *c, double x, double y, int *which_plume) {
    double cx = 0.5 * c->lx, cy = 0.5 * c->ly, r0 = 0.5 * c->D_in;
    double sm = maxd(0.5 * c->dx, 0.05 * c->D_in);
    if (c->n_plumes == 1) {
        if (which_plume) *which_plume = 0;
        return 0.5 * (1.0 - tanh((hypot(x - cx, y - cy) - r0) / sm));
    } else {
        double m1 = 0.5 * (1.0 - tanh((hypot(x - (cx - 0.5 * c->sep), y - cy) - r0) / sm));
        double m2 = 0.5 * (1.0 - tanh((hypot(x - (cx + 0.5 * c->sep), y - cy) - r0) / sm));
        if (which_plume) *which_plume = (m1 >= m2) ? 0 : 1;
        return clampd(m1 + m2, 0.0, 1.0);
    }
}

static double fixed_heat_profile(const Config *c, double x, double y, double z) {
    double chi = chi_hiz(c, z);
    if (chi <= 1e-12) return 0.0;
    double cx = 0.5 * c->lx, cy = 0.5 * c->ly;
    double sig = 0.5 * c->D_in + 0.08 * z;
    double inv2s2 = 1.0 / (2.0 * sig * sig);
    double norm = 1.0 / (2.0 * 3.14159265358979323846 * sig * sig);
    if (c->n_plumes == 1) {
        double r2 = (x - cx) * (x - cx) + (y - cy) * (y - cy);
        return c->fixed_Fdot_per_plume * chi * norm * exp(-r2 * inv2s2);
    } else {
        double r1 = (x - (cx - 0.5 * c->sep)) * (x - (cx - 0.5 * c->sep)) + (y - cy) * (y - cy);
        double r2 = (x - (cx + 0.5 * c->sep)) * (x - (cx + 0.5 * c->sep)) + (y - cy) * (y - cy);
        return c->fixed_Fdot_per_plume * chi * norm * (exp(-r1 * inv2s2) + exp(-r2 * inv2s2));
    }
}

static double inlet_pert(const Config *c, double x, double y, double t, int id) {
    if (c->pert_amp <= 0.0) return 0.0;
    double cx = 0.5 * c->lx + ((c->n_plumes == 2) ? (id == 0 ? -0.5 * c->sep : 0.5 * c->sep) : 0.0);
    double cy = 0.5 * c->ly;
    double rx = x - cx, ry = y - cy;
    double th = atan2(ry, rx);
    double r = hypot(rx, ry) / (0.5 * c->D_in);
    double ph = 1.73 * id;
    double s1 = sin(th + 2.1 * t + ph) * sin(3.14159 * mind(r, 1.0));
    double s2 = sin(2.0 * th - 3.7 * t + 0.9 + ph) * sin(3.14159 * mind(r, 1.0));
    double s3 = cos(3.0 * th + 5.3 * t - 1.1 + ph) * r * exp(-r * r);
    return c->pert_amp * (0.45 * s1 + 0.35 * s2 + 0.20 * s3);
}

static inline double get_sc_bc(const Config *cf, const double *f, int i, int j, int k,
                               const double *u, const double *v, const double *w,
                               const double *inlet_val) {
    if (i < 0) {
        int jj = clampi(j, 0, cf->ny - 1), kk = clampi(k, 0, cf->nz - 1);
        return (u[idx_u(cf, 0, jj, kk)] > 0.0) ? -f[idx_c(cf, 0, jj, kk)] : f[idx_c(cf, 0, jj, kk)];
    }
    if (i >= cf->nx) {
        int jj = clampi(j, 0, cf->ny - 1), kk = clampi(k, 0, cf->nz - 1);
        return (u[idx_u(cf, cf->nx, jj, kk)] < 0.0) ? -f[idx_c(cf, cf->nx - 1, jj, kk)] : f[idx_c(cf, cf->nx - 1, jj, kk)];
    }
    if (j < 0) {
        int kk = clampi(k, 0, cf->nz - 1);
        return (v[idx_v(cf, i, 0, kk)] > 0.0) ? -f[idx_c(cf, i, 0, kk)] : f[idx_c(cf, i, 0, kk)];
    }
    if (j >= cf->ny) {
        int kk = clampi(k, 0, cf->nz - 1);
        return (v[idx_v(cf, i, cf->ny, kk)] < 0.0) ? -f[idx_c(cf, i, cf->ny - 1, kk)] : f[idx_c(cf, i, cf->ny - 1, kk)];
    }
    if (k < 0) return 2.0 * inlet_val[(size_t)j * cf->nx + i] - f[idx_c(cf, i, j, 0)];
    if (k >= cf->nz) {
        return (w[idx_w(cf, i, j, cf->nz)] < 0.0) ? -f[idx_c(cf, i, j, cf->nz - 1)] : f[idx_c(cf, i, j, cf->nz - 1)];
    }
    return f[idx_c(cf, i, j, k)];
}

static inline double get_u(const Config *c, const double *u, int i, int j, int k) {
    i = clampi(i, 0, c->nx);
    j = clampi(j, 0, c->ny - 1);
    if (k < 0) return -u[idx_u(c, i, j, 0)];
    k = (k >= c->nz) ? c->nz - 1 : k;
    return u[idx_u(c, i, j, k)];
}
static inline double get_v(const Config *c, const double *v, int i, int j, int k) {
    i = clampi(i, 0, c->nx - 1);
    j = clampi(j, 0, c->ny);
    if (k < 0) return -v[idx_v(c, i, j, 0)];
    k = (k >= c->nz) ? c->nz - 1 : k;
    return v[idx_v(c, i, j, k)];
}
static inline double get_w(const Config *c, const double *w, int i, int j, int k) {
    return w[idx_w(c, clampi(i, 0, c->nx - 1), clampi(j, 0, c->ny - 1), clampi(k, 0, c->nz))];
}
static inline double get_nut(const Config *c, const double *nut, int i, int j, int k) {
    return nut[idx_c(c, clampi(i, 0, c->nx - 1), clampi(j, 0, c->ny - 1), clampi(k, 0, c->nz - 1))];
}

static void compute_vreman(const Config *c, const double * __restrict__ u,
                           const double * __restrict__ v, const double * __restrict__ w,
                           double * __restrict__ nut, double *nut_max_out) {
    const int nx = c->nx, ny = c->ny, nz = c->nz;
    const size_t nxy = (size_t)nx * ny;
    if (c->cV <= 0.0) {
        memset(nut, 0, nxy * nz * sizeof(double));
        *nut_max_out = 0.0;
        return;
    }
    const double dx = c->dx, dy = c->dy, dz = c->dz;
    const double invdx = 1.0 / dx, invdy = 1.0 / dy, invdz = 1.0 / dz;
    const double dx2 = dx * dx, dy2 = dy * dy, dz2 = dz * dz;
    const double inv2dx = 0.5 * invdx, inv2dy = 0.5 * invdy, inv2dz = 0.5 * invdz;
    const double cap = 20.0 / c->Re0 + 0.25 * c->w0 * dx;
    const double cV = c->cV;
    const int su = nx + 1;
    const size_t suxy = (size_t)su * ny;
    const size_t svxy = (size_t)nx * (ny + 1);
    double nmax = 0.0;

    #pragma omp parallel for reduction(max:nmax) schedule(static)
    for (int k = 0; k < nz; k++) {
        int interior_k = (k >= 1 && k < nz - 1);
        for (int j = 0; j < ny; j++) {
            int interior_jk = interior_k && (j >= 1 && j < ny - 1);
            if (interior_jk) {
                size_t cid = (size_t)k * nxy + (size_t)j * nx;
                size_t uid = (size_t)k * suxy + (size_t)j * su;
                size_t vid = (size_t)k * svxy + (size_t)j * nx;
                size_t wid = cid;
                for (int i = 1; i < nx - 1; i++) {
                    size_t ic = cid + i, iu = uid + i, iv = vid + i, iw = wid + i;
                    double a11 = (u[iu + 1] - u[iu]) * invdx;
                    double a22 = (v[iv + nx] - v[iv]) * invdy;
                    double a33 = (w[iw + nxy] - w[iw]) * invdz;
                    double a21 = 0.5 * ((u[iu + su] + u[iu + su + 1]) - (u[iu - su] + u[iu - su + 1])) * inv2dy;
                    double a31 = 0.5 * ((u[iu + suxy] + u[iu + suxy + 1]) - (u[iu - suxy] + u[iu - suxy + 1])) * inv2dz;
                    double a12 = 0.5 * ((v[iv + 1] + v[iv + 1 + nx]) - (v[iv - 1] + v[iv - 1 + nx])) * inv2dx;
                    double a32 = 0.5 * ((v[iv + svxy] + v[iv + svxy + nx]) - (v[iv - svxy] + v[iv - svxy + nx])) * inv2dz;
                    double a13 = 0.5 * ((w[iw + 1] + w[iw + 1 + nxy]) - (w[iw - 1] + w[iw - 1 + nxy])) * inv2dx;
                    double a23 = 0.5 * ((w[iw + nx] + w[iw + nx + nxy]) - (w[iw - nx] + w[iw - nx + nxy])) * inv2dy;

                    double aij2 = a11*a11 + a12*a12 + a13*a13 + a21*a21 + a22*a22 + a23*a23 + a31*a31 + a32*a32 + a33*a33;
                    double val = 0.0;
                    if (aij2 >= 1e-24) {
                        double b11 = dx2*a11*a11 + dy2*a21*a21 + dz2*a31*a31;
                        double b22 = dx2*a12*a12 + dy2*a22*a22 + dz2*a32*a32;
                        double b33 = dx2*a13*a13 + dy2*a23*a23 + dz2*a33*a33;
                        double b12 = dx2*a11*a12 + dy2*a21*a22 + dz2*a31*a32;
                        double b13 = dx2*a11*a13 + dy2*a21*a23 + dz2*a31*a33;
                        double b23 = dx2*a12*a13 + dy2*a22*a23 + dz2*a32*a33;
                        double Bb = b11*b22 - b12*b12 + b11*b33 - b13*b13 + b22*b33 - b23*b23;
                        if (Bb > 0.0) { val = cV * sqrt(Bb / aij2); if (val > cap) val = cap; }
                    }
                    nut[ic] = val;
                    if (val > nmax) nmax = val;
                }
            }
            /* Boundary points on this (j, k) line */
            for (int i = 0; i < nx; i++) {
                if (interior_jk && i == 1) { i = nx - 2; continue; }
                double a11 = (get_u(c,u,i+1,j,k) - get_u(c,u,i,j,k)) * invdx;
                double a22 = (get_v(c,v,i,j+1,k) - get_v(c,v,i,j,k)) * invdy;
                double a33 = (get_w(c,w,i,j,k+1) - get_w(c,w,i,j,k)) * invdz;
                double a21 = 0.5 * ((get_u(c,u,i,j+1,k)+get_u(c,u,i+1,j+1,k)) - (get_u(c,u,i,j-1,k)+get_u(c,u,i+1,j-1,k))) * inv2dy;
                double a31 = 0.5 * ((get_u(c,u,i,j,k+1)+get_u(c,u,i+1,j,k+1)) - (get_u(c,u,i,j,k-1)+get_u(c,u,i+1,j,k-1))) * inv2dz;
                double a12 = 0.5 * ((get_v(c,v,i+1,j,k)+get_v(c,v,i+1,j+1,k)) - (get_v(c,v,i-1,j,k)+get_v(c,v,i-1,j+1,k))) * inv2dx;
                double a32 = 0.5 * ((get_v(c,v,i,j,k+1)+get_v(c,v,i,j+1,k+1)) - (get_v(c,v,i,j,k-1)+get_v(c,v,i,j+1,k-1))) * inv2dz;
                double a13 = 0.5 * ((get_w(c,w,i+1,j,k)+get_w(c,w,i+1,j,k+1)) - (get_w(c,w,i-1,j,k)+get_w(c,w,i-1,j,k+1))) * inv2dx;
                double a23 = 0.5 * ((get_w(c,w,i,j+1,k)+get_w(c,w,i,j+1,k+1)) - (get_w(c,w,i,j-1,k)+get_w(c,w,i,j-1,k+1))) * inv2dy;
                double aij2 = a11*a11 + a12*a12 + a13*a13 + a21*a21 + a22*a22 + a23*a23 + a31*a31 + a32*a32 + a33*a33;
                double val = 0.0;
                if (aij2 >= 1e-24) {
                    double b11 = dx2*a11*a11 + dy2*a21*a21 + dz2*a31*a31;
                    double b22 = dx2*a12*a12 + dy2*a22*a22 + dz2*a32*a32;
                    double b33 = dx2*a13*a13 + dy2*a23*a23 + dz2*a33*a33;
                    double b12 = dx2*a11*a12 + dy2*a21*a22 + dz2*a31*a32;
                    double b13 = dx2*a11*a13 + dy2*a21*a23 + dz2*a31*a33;
                    double b23 = dx2*a12*a13 + dy2*a22*a23 + dz2*a32*a33;
                    double Bb = b11*b22 - b12*b12 + b11*b33 - b13*b13 + b22*b33 - b23*b23;
                    if (Bb > 0.0) { val = cV * sqrt(Bb / aij2); if (val > cap) val = cap; }
                }
                nut[idx_c(c,i,j,k)] = val;
                if (val > nmax) nmax = val;
            }
        }
    }
    *nut_max_out = nmax;
}

static void compute_rhs(
    const Config *c,
    const double * __restrict__ u, const double * __restrict__ v, const double * __restrict__ w,
    const double * __restrict__ b, const double * __restrict__ cs, const double * __restrict__ nut,
    const double * __restrict__ b_in, const double * __restrict__ c_in,
    double * __restrict__ ru, double * __restrict__ rv, double * __restrict__ rw,
    double * __restrict__ rb, double * __restrict__ rc, double u_conv_top
) {
    const int nx = c->nx, ny = c->ny, nz = c->nz;
    const int su = nx + 1;
    const size_t nxy = (size_t)nx * ny;
    const size_t suxy = (size_t)su * ny;
    const size_t svxy = (size_t)nx * (ny + 1);
    const double dx = c->dx, dy = c->dy, dz = c->dz;
    const double idx = 1.0 / dx, idy = 1.0 / dy, idz = 1.0 / dz;
    const double idx2 = idx * idx, idy2 = idy * idy, idz2 = idz * idz;
    const double nu0 = 1.0 / c->Re0;
    const double kb0 = nu0 / c->Pr, kc0 = nu0 / c->Sc;
    const double invPrt = 1.0 / c->Prt, invSct = 1.0 / c->Sct;

    /* u-momentum */
    #pragma omp parallel for schedule(static)
    for (int k = 0; k < nz; k++) {
        int ik = (k >= 1 && k < nz - 1);
        for (int j = 0; j < ny; j++) {
            int ijk = ik && (j >= 1 && j < ny - 1);
            if (ijk) {
                size_t uid = (size_t)k * suxy + (size_t)j * su;
                size_t vid = (size_t)k * svxy + (size_t)j * nx;
                size_t cid = (size_t)k * nxy + (size_t)j * nx;
                for (int i = 1; i < nx; i++) {
                    size_t iu = uid + i, iv = vid + i, ic = cid + i;
                    double u_c = u[iu];
                    double ue = 0.5 * (u_c + u[iu + 1]), uw = 0.5 * (u[iu - 1] + u_c);
                    double vn = 0.5 * (v[iv - 1 + nx] + v[iv + nx]), vs = 0.5 * (v[iv - 1] + v[iv]);
                    double un = 0.5 * (u_c + u[iu + su]), us = 0.5 * (u[iu - su] + u_c);
                    double wt = 0.5 * (w[ic - 1 + nxy] + w[ic + nxy]), wb = 0.5 * (w[ic - 1] + w[ic]);
                    double ut = 0.5 * (u_c + u[iu + suxy]), ub = 0.5 * (u[iu - suxy] + u_c);
                    double nc = nut[ic], nw = nut[ic - 1];
                    double nu_n = nu0 + 0.25 * (nw + nc + nut[ic - 1 + nx] + nut[ic + nx]);
                    double nu_s = nu0 + 0.25 * (nut[ic - 1 - nx] + nut[ic - nx] + nw + nc);
                    double nu_t = nu0 + 0.25 * (nw + nc + nut[ic - 1 + nxy] + nut[ic + nxy]);
                    double nu_b = nu0 + 0.25 * (nut[ic - 1 - nxy] + nut[ic - nxy] + nw + nc);
                    double adv = (ue*ue - uw*uw)*idx + (vn*un - vs*us)*idy + (wt*ut - wb*ub)*idz;
                    double dif = ((nu0 + nc)*(u[iu+1]-u_c) - (nu0 + nw)*(u_c-u[iu-1]))*idx2
                               + (nu_n*(u[iu+su]-u_c) - nu_s*(u_c-u[iu-su]))*idy2
                               + (nu_t*(u[iu+suxy]-u_c) - nu_b*(u_c-u[iu-suxy]))*idz2;
                    ru[iu] = -adv + dif;
                }
            }
            for (int i = 0; i <= nx; i++) {
                if (ijk && i == 1) { i = nx - 1; continue; }
                double u_c = u[idx_u(c,i,j,k)];
                double ue = 0.5 * (u_c + get_u(c,u,i+1,j,k)), uw = 0.5 * (get_u(c,u,i-1,j,k) + u_c);
                double vn = 0.5 * (get_v(c,v,i-1,j+1,k) + get_v(c,v,i,j+1,k)), vs = 0.5 * (get_v(c,v,i-1,j,k) + get_v(c,v,i,j,k));
                double un = 0.5 * (u_c + get_u(c,u,i,j+1,k)), us = 0.5 * (get_u(c,u,i,j-1,k) + u_c);
                double wt = 0.5 * (get_w(c,w,i-1,j,k+1) + get_w(c,w,i,j,k+1)), wb = 0.5 * (get_w(c,w,i-1,j,k) + get_w(c,w,i,j,k));
                double ut = 0.5 * (u_c + get_u(c,u,i,j,k+1)), ub = 0.5 * (get_u(c,u,i,j,k-1) + u_c);
                double nu_e = nu0 + get_nut(c,nut,i,j,k), nu_w = nu0 + get_nut(c,nut,i-1,j,k);
                double nu_n = nu0 + 0.25*(get_nut(c,nut,i-1,j,k)+get_nut(c,nut,i,j,k)+get_nut(c,nut,i-1,j+1,k)+get_nut(c,nut,i,j+1,k));
                double nu_s = nu0 + 0.25*(get_nut(c,nut,i-1,j-1,k)+get_nut(c,nut,i,j-1,k)+get_nut(c,nut,i-1,j,k)+get_nut(c,nut,i,j,k));
                double nu_t = nu0 + 0.25*(get_nut(c,nut,i-1,j,k)+get_nut(c,nut,i,j,k)+get_nut(c,nut,i-1,j,k+1)+get_nut(c,nut,i,j,k+1));
                double nu_b = nu0 + 0.25*(get_nut(c,nut,i-1,j,k-1)+get_nut(c,nut,i,j,k-1)+get_nut(c,nut,i-1,j,k)+get_nut(c,nut,i,j,k));
                ru[idx_u(c,i,j,k)] = -((ue*ue-uw*uw)*idx + (vn*un-vs*us)*idy + (wt*ut-wb*ub)*idz)
                    + (nu_e*(get_u(c,u,i+1,j,k)-u_c)-nu_w*(u_c-get_u(c,u,i-1,j,k)))*idx2
                    + (nu_n*(get_u(c,u,i,j+1,k)-u_c)-nu_s*(u_c-get_u(c,u,i,j-1,k)))*idy2
                    + (nu_t*(get_u(c,u,i,j,k+1)-u_c)-nu_b*(u_c-get_u(c,u,i,j,k-1)))*idz2;
                /* Dong et al. (2014) backflow stabilization on open lateral normal faces & top tangential cells */
                if (i == 0 && u_c > 0.0) ru[idx_u(c,i,j,k)] -= 0.5 * u_c * u_c * idx;
                else if (i == nx && u_c < 0.0) ru[idx_u(c,i,j,k)] += 0.5 * u_c * u_c * idx;
                if (k == nz - 1) {
                    double wt_f = 0.5 * (get_w(c,w,i-1,j,nz) + get_w(c,w,i,j,nz));
                    if (wt_f < 0.0) ru[idx_u(c,i,j,k)] += 0.5 * wt_f * u_c * idz;
                }
            }
        }
    }

    /* v-momentum */
    #pragma omp parallel for schedule(static)
    for (int k = 0; k < nz; k++) {
        int ik = (k >= 1 && k < nz - 1);
        for (int j = 0; j <= ny; j++) {
            int ijk = ik && (j >= 1 && j < ny);
            if (ijk) {
                size_t uid = (size_t)k * suxy + (size_t)j * su;
                size_t vid = (size_t)k * svxy + (size_t)j * nx;
                size_t cid = (size_t)k * nxy + (size_t)j * nx;
                for (int i = 1; i < nx - 1; i++) {
                    size_t iu = uid + i, iv = vid + i, ic = cid + i;
                    double v_c = v[iv];
                    double ue = 0.5 * (u[iu - su + 1] + u[iu + 1]), uw = 0.5 * (u[iu - su] + u[iu]);
                    double ve = 0.5 * (v_c + v[iv + 1]), vw = 0.5 * (v[iv - 1] + v_c);
                    double vn = 0.5 * (v_c + v[iv + nx]), vs = 0.5 * (v[iv - nx] + v_c);
                    double wt = 0.5 * (w[ic - nx + nxy] + w[ic + nxy]), wb = 0.5 * (w[ic - nx] + w[ic]);
                    double vt = 0.5 * (v_c + v[iv + svxy]), vb = 0.5 * (v[iv - svxy] + v_c);
                    double nc = nut[ic], ns = nut[ic - nx];
                    double nu_e = nu0 + 0.25 * (ns + nut[ic - nx + 1] + nc + nut[ic + 1]);
                    double nu_w = nu0 + 0.25 * (nut[ic - nx - 1] + ns + nut[ic - 1] + nc);
                    double nu_t = nu0 + 0.25 * (ns + nc + nut[ic - nx + nxy] + nut[ic + nxy]);
                    double nu_b = nu0 + 0.25 * (nut[ic - nx - nxy] + nut[ic - nxy] + ns + nc);
                    double adv = (ue*ve - uw*vw)*idx + (vn*vn - vs*vs)*idy + (wt*vt - wb*vb)*idz;
                    double dif = (nu_e*(v[iv+1]-v_c) - nu_w*(v_c-v[iv-1]))*idx2
                               + ((nu0 + nc)*(v[iv+nx]-v_c) - (nu0 + ns)*(v_c-v[iv-nx]))*idy2
                               + (nu_t*(v[iv+svxy]-v_c) - nu_b*(v_c-v[iv-svxy]))*idz2;
                    rv[iv] = -adv + dif;
                }
            }
            for (int i = 0; i < nx; i++) {
                if (ijk && i == 1) { i = nx - 2; continue; }
                double v_c = v[idx_v(c,i,j,k)];
                double ue = 0.5 * (get_u(c,u,i+1,j-1,k) + get_u(c,u,i+1,j,k)), uw = 0.5 * (get_u(c,u,i,j-1,k) + get_u(c,u,i,j,k));
                double ve = 0.5 * (v_c + get_v(c,v,i+1,j,k)), vw = 0.5 * (get_v(c,v,i-1,j,k) + v_c);
                double vn = 0.5 * (v_c + get_v(c,v,i,j+1,k)), vs = 0.5 * (get_v(c,v,i,j-1,k) + v_c);
                double wt = 0.5 * (get_w(c,w,i,j-1,k+1) + get_w(c,w,i,j,k+1)), wb = 0.5 * (get_w(c,w,i,j-1,k) + get_w(c,w,i,j,k));
                double vt = 0.5 * (v_c + get_v(c,v,i,j,k+1)), vb = 0.5 * (get_v(c,v,i,j,k-1) + v_c);
                double nu_e = nu0 + 0.25*(get_nut(c,nut,i,j-1,k)+get_nut(c,nut,i+1,j-1,k)+get_nut(c,nut,i,j,k)+get_nut(c,nut,i+1,j,k));
                double nu_w = nu0 + 0.25*(get_nut(c,nut,i-1,j-1,k)+get_nut(c,nut,i,j-1,k)+get_nut(c,nut,i-1,j,k)+get_nut(c,nut,i,j,k));
                double nu_n = nu0 + get_nut(c,nut,i,j,k), nu_s = nu0 + get_nut(c,nut,i,j-1,k);
                double nu_t = nu0 + 0.25*(get_nut(c,nut,i,j-1,k)+get_nut(c,nut,i,j,k)+get_nut(c,nut,i,j-1,k+1)+get_nut(c,nut,i,j,k+1));
                double nu_b = nu0 + 0.25*(get_nut(c,nut,i,j-1,k-1)+get_nut(c,nut,i,j,k-1)+get_nut(c,nut,i,j-1,k)+get_nut(c,nut,i,j,k));
                rv[idx_v(c,i,j,k)] = -((ue*ve-uw*vw)*idx + (vn*vn-vs*vs)*idy + (wt*vt-wb*vb)*idz)
                    + (nu_e*(get_v(c,v,i+1,j,k)-v_c)-nu_w*(v_c-get_v(c,v,i-1,j,k)))*idx2
                    + (nu_n*(get_v(c,v,i,j+1,k)-v_c)-nu_s*(v_c-get_v(c,v,i,j-1,k)))*idy2
                    + (nu_t*(get_v(c,v,i,j,k+1)-v_c)-nu_b*(v_c-get_v(c,v,i,j,k-1)))*idz2;
                /* Dong et al. (2014) backflow stabilization on open lateral normal faces & top tangential cells */
                if (j == 0 && v_c > 0.0) rv[idx_v(c,i,j,k)] -= 0.5 * v_c * v_c * idy;
                else if (j == ny && v_c < 0.0) rv[idx_v(c,i,j,k)] += 0.5 * v_c * v_c * idy;
                if (k == nz - 1) {
                    double wt_f = 0.5 * (get_w(c,w,i,j-1,nz) + get_w(c,w,i,j,nz));
                    if (wt_f < 0.0) rv[idx_v(c,i,j,k)] += 0.5 * wt_f * v_c * idz;
                }
            }
        }
    }

    /* w-momentum (k=1..nz) */
    #pragma omp parallel for schedule(static)
    for (int k = 1; k <= nz; k++) {
        if (k == nz) {
            for (int j = 0; j < ny; j++) {
                size_t row = (size_t)nz * nxy + (size_t)j * nx;
                for (int i = 0; i < nx; i++) {
                    double w_c = w[row + i];
                    double uc = maxd(u_conv_top, maxd(w_c, 0.0));
                    /* Dong et al. (2014) backflow kinetic-energy stabilization */
                    double bf = (w_c < 0.0) ? (-0.75 * w_c * fabs(w_c) * idz) : 0.0;
                    rw[row + i] = -uc * (w_c - w[row - nxy + i]) * idz + bf;
                }
            }
            continue;
        }
        int ik = (k < nz - 1);
        for (int j = 0; j < ny; j++) {
            int ijk = ik && (j >= 1 && j < ny - 1);
            if (ijk) {
                size_t uid = (size_t)k * suxy + (size_t)j * su;
                size_t vid = (size_t)k * svxy + (size_t)j * nx;
                size_t cid = (size_t)k * nxy + (size_t)j * nx;
                for (int i = 1; i < nx - 1; i++) {
                    size_t iu = uid + i, iv = vid + i, ic = cid + i;
                    double w_c = w[ic];
                    double ue = 0.5 * (u[iu - suxy + 1] + u[iu + 1]), uw = 0.5 * (u[iu - suxy] + u[iu]);
                    double we = 0.5 * (w_c + w[ic + 1]), ww = 0.5 * (w[ic - 1] + w_c);
                    double vn = 0.5 * (v[iv - svxy + nx] + v[iv + nx]), vs = 0.5 * (v[iv - svxy] + v[iv]);
                    double wn = 0.5 * (w_c + w[ic + nx]), ws = 0.5 * (w[ic - nx] + w_c);
                    double wt = 0.5 * (w_c + w[ic + nxy]), wb = 0.5 * (w[ic - nxy] + w_c);
                    double nc = nut[ic], nb = nut[ic - nxy];
                    double nu_e = nu0 + 0.25 * (nb + nut[ic - nxy + 1] + nc + nut[ic + 1]);
                    double nu_w = nu0 + 0.25 * (nut[ic - nxy - 1] + nb + nut[ic - 1] + nc);
                    double nu_n = nu0 + 0.25 * (nb + nut[ic - nxy + nx] + nc + nut[ic + nx]);
                    double nu_s = nu0 + 0.25 * (nut[ic - nxy - nx] + nb + nut[ic - nx] + nc);
                    double adv = (ue*we - uw*ww)*idx + (vn*wn - vs*ws)*idy + (wt*wt - wb*wb)*idz;
                    double dif = (nu_e*(w[ic+1]-w_c) - nu_w*(w_c-w[ic-1]))*idx2
                               + (nu_n*(w[ic+nx]-w_c) - nu_s*(w_c-w[ic-nx]))*idy2
                               + ((nu0 + nc)*(w[ic+nxy]-w_c) - (nu0 + nb)*(w_c-w[ic-nxy]))*idz2;
                    rw[ic] = -adv + dif + 0.5 * (b[ic - nxy] + b[ic]);
                }
            }
            for (int i = 0; i < nx; i++) {
                if (ijk && i == 1) { i = nx - 2; continue; }
                double w_c = w[idx_w(c,i,j,k)];
                double ue = 0.5 * (get_u(c,u,i+1,j,k-1) + get_u(c,u,i+1,j,k)), uw = 0.5 * (get_u(c,u,i,j,k-1) + get_u(c,u,i,j,k));
                double we = 0.5 * (w_c + get_w(c,w,i+1,j,k)), ww = 0.5 * (get_w(c,w,i-1,j,k) + w_c);
                double vn = 0.5 * (get_v(c,v,i,j+1,k-1) + get_v(c,v,i,j+1,k)), vs = 0.5 * (get_v(c,v,i,j,k-1) + get_v(c,v,i,j,k));
                double wn = 0.5 * (w_c + get_w(c,w,i,j+1,k)), ws = 0.5 * (get_w(c,w,i,j-1,k) + w_c);
                double wt = 0.5 * (w_c + get_w(c,w,i,j,k+1)), wb = 0.5 * (get_w(c,w,i,j,k-1) + w_c);
                double nu_e = nu0 + 0.25*(get_nut(c,nut,i,j,k-1)+get_nut(c,nut,i+1,j,k-1)+get_nut(c,nut,i,j,k)+get_nut(c,nut,i+1,j,k));
                double nu_w = nu0 + 0.25*(get_nut(c,nut,i-1,j,k-1)+get_nut(c,nut,i,j,k-1)+get_nut(c,nut,i-1,j,k)+get_nut(c,nut,i,j,k));
                double nu_n = nu0 + 0.25*(get_nut(c,nut,i,j,k-1)+get_nut(c,nut,i,j+1,k-1)+get_nut(c,nut,i,j,k)+get_nut(c,nut,i,j+1,k));
                double nu_s = nu0 + 0.25*(get_nut(c,nut,i,j-1,k-1)+get_nut(c,nut,i,j,k-1)+get_nut(c,nut,i,j-1,k)+get_nut(c,nut,i,j,k));
                double nu_t = nu0 + get_nut(c,nut,i,j,k), nu_b = nu0 + get_nut(c,nut,i,j,k-1);
                rw[idx_w(c,i,j,k)] = -((ue*we-uw*ww)*idx + (vn*wn-vs*ws)*idy + (wt*wt-wb*wb)*idz)
                    + (nu_e*(get_w(c,w,i+1,j,k)-w_c)-nu_w*(w_c-get_w(c,w,i-1,j,k)))*idx2
                    + (nu_n*(get_w(c,w,i,j+1,k)-w_c)-nu_s*(w_c-get_w(c,w,i,j-1,k)))*idy2
                    + (nu_t*(get_w(c,w,i,j,k+1)-w_c)-nu_b*(w_c-get_w(c,w,i,j,k-1)))*idz2
                    + 0.5 * (b[idx_c(c,i,j,k-1)] + b[idx_c(c,i,j,k)]);
            }
        }
    }

    /* Scalars b and c (TVD van Leer, branchless direct-pointer interior) */
    #pragma omp parallel for schedule(static)
    for (int k = 0; k < nz; k++) {
        double zc = (k + 0.5) * dz;
        double chi = chi_hiz(c, zc);
        int ik = (k >= 2 && k < nz - 2);
        for (int j = 0; j < ny; j++) {
            double yc = (j + 0.5) * dy;
            int ijk = ik && (j >= 2 && j < ny - 2);
            if (ijk) {
                size_t uid = (size_t)k * suxy + (size_t)j * su;
                size_t vid = (size_t)k * svxy + (size_t)j * nx;
                size_t cid = (size_t)k * nxy + (size_t)j * nx;
                for (int i = 2; i < nx - 2; i++) {
                    size_t id = cid + i, iu = uid + i, iv = vid + i;
                    double ue = u[iu + 1], uw = u[iu];
                    double vn = v[iv + nx], vs = v[iv];
                    double wt = w[id + nxy], wb = w[id];
                    double nc = nut[id];
                    double nce = 0.5 * (nc + nut[id + 1]), ncw = 0.5 * (nc + nut[id - 1]);
                    double ncn = 0.5 * (nc + nut[id + nx]), ncs = 0.5 * (nc + nut[id - nx]);
                    double nct = 0.5 * (nc + nut[id + nxy]), ncb = 0.5 * (nc + nut[id - nxy]);

                    /* c */
                    double cc = cs[id];
                    double cxm1 = cs[id - 1], cxp1 = cs[id + 1], cym1 = cs[id - nx], cyp1 = cs[id + nx], czm1 = cs[id - nxy], czp1 = cs[id + nxy];
                    double fx_c = (tvd_face_flux(ue, cxm1, cc, cxp1, cs[id + 2]) - tvd_face_flux(uw, cs[id - 2], cxm1, cc, cxp1)) * idx;
                    double fy_c = (tvd_face_flux(vn, cym1, cc, cyp1, cs[id + 2*nx]) - tvd_face_flux(vs, cs[id - 2*nx], cym1, cc, cyp1)) * idy;
                    double fz_c = (tvd_face_flux(wt, czm1, cc, czp1, cs[id + 2*nxy]) - tvd_face_flux(wb, cs[id - 2*nxy], czm1, cc, czp1)) * idz;
                    rc[id] = -(fx_c + fy_c + fz_c)
                        + ((kc0 + nce*invSct)*(cxp1-cc) - (kc0 + ncw*invSct)*(cc-cxm1))*idx2
                        + ((kc0 + ncn*invSct)*(cyp1-cc) - (kc0 + ncs*invSct)*(cc-cym1))*idy2
                        + ((kc0 + nct*invSct)*(czp1-cc) - (kc0 + ncb*invSct)*(cc-czm1))*idz2;

                    /* b */
                    double bc = b[id];
                    double bxm1 = b[id - 1], bxp1 = b[id + 1], bym1 = b[id - nx], byp1 = b[id + nx], bzm1 = b[id - nxy], bzp1 = b[id + nxy];
                    double fx_b = (tvd_face_flux(ue, bxm1, bc, bxp1, b[id + 2]) - tvd_face_flux(uw, b[id - 2], bxm1, bc, bxp1)) * idx;
                    double fy_b = (tvd_face_flux(vn, bym1, bc, byp1, b[id + 2*nx]) - tvd_face_flux(vs, b[id - 2*nx], bym1, bc, byp1)) * idy;
                    double fz_b = (tvd_face_flux(wt, bzm1, bc, bzp1, b[id + 2*nxy]) - tvd_face_flux(wb, b[id - 2*nxy], bzm1, bc, bzp1)) * idz;
                    double q_src = 0.0;
                    if (c->heat_mode == 1) q_src = c->G_h * chi * maxd(cc, 0.0);
                    else if (c->heat_mode == 2) q_src = fixed_heat_profile(c, (i + 0.5)*dx, yc, zc);
                    rb[id] = -(fx_b + fy_b + fz_b)
                        + ((kb0 + nce*invPrt)*(bxp1-bc) - (kb0 + ncw*invPrt)*(bc-bxm1))*idx2
                        + ((kb0 + ncn*invPrt)*(byp1-bc) - (kb0 + ncs*invPrt)*(bc-bym1))*idy2
                        + ((kb0 + nct*invPrt)*(bzp1-bc) - (kb0 + ncb*invPrt)*(bc-bzm1))*idz2
                        + q_src;
                }
            }
            for (int i = 0; i < nx; i++) {
                if (ijk && i == 2) { i = nx - 3; continue; }
                size_t id = idx_c(c, i, j, k);
                double ue = u[idx_u(c,i+1,j,k)], uw = u[idx_u(c,i,j,k)];
                double vn = v[idx_v(c,i,j+1,k)], vs = v[idx_v(c,i,j,k)];
                double wt = w[idx_w(c,i,j,k+1)], wb = w[idx_w(c,i,j,k)];
                double nc = nut[id];
                double nce = 0.5*(nc + get_nut(c,nut,i+1,j,k)), ncw = 0.5*(nc + get_nut(c,nut,i-1,j,k));
                double ncn = 0.5*(nc + get_nut(c,nut,i,j+1,k)), ncs = 0.5*(nc + get_nut(c,nut,i,j-1,k));
                double nct = 0.5*(nc + get_nut(c,nut,i,j,k+1)), ncb = 0.5*(nc + get_nut(c,nut,i,j,k-1));

                double cc = cs[id];
                double cm1x = get_sc_bc(c,cs,i-1,j,k,u,v,w,c_in), cm2x = get_sc_bc(c,cs,i-2,j,k,u,v,w,c_in);
                double cp1x = get_sc_bc(c,cs,i+1,j,k,u,v,w,c_in), cp2x = get_sc_bc(c,cs,i+2,j,k,u,v,w,c_in);
                double cm1y = get_sc_bc(c,cs,i,j-1,k,u,v,w,c_in), cm2y = get_sc_bc(c,cs,i,j-2,k,u,v,w,c_in);
                double cp1y = get_sc_bc(c,cs,i,j+1,k,u,v,w,c_in), cp2y = get_sc_bc(c,cs,i,j+2,k,u,v,w,c_in);
                double cm1z = get_sc_bc(c,cs,i,j,k-1,u,v,w,c_in), cm2z = get_sc_bc(c,cs,i,j,k-2,u,v,w,c_in);
                double cp1z = get_sc_bc(c,cs,i,j,k+1,u,v,w,c_in), cp2z = get_sc_bc(c,cs,i,j,k+2,u,v,w,c_in);
                rc[id] = -((tvd_face_flux(ue,cm1x,cc,cp1x,cp2x)-tvd_face_flux(uw,cm2x,cm1x,cc,cp1x))*idx
                          +(tvd_face_flux(vn,cm1y,cc,cp1y,cp2y)-tvd_face_flux(vs,cm2y,cm1y,cc,cp1y))*idy
                          +(tvd_face_flux(wt,cm1z,cc,cp1z,cp2z)-tvd_face_flux(wb,cm2z,cm1z,cc,cp1z))*idz)
                    + ((kc0+nce*invSct)*(cp1x-cc)-(kc0+ncw*invSct)*(cc-cm1x))*idx2
                    + ((kc0+ncn*invSct)*(cp1y-cc)-(kc0+ncs*invSct)*(cc-cm1y))*idy2
                    + ((kc0+nct*invSct)*(cp1z-cc)-(kc0+ncb*invSct)*(cc-cm1z))*idz2;

                double bc = b[id];
                double bm1x = get_sc_bc(c,b,i-1,j,k,u,v,w,b_in), bm2x = get_sc_bc(c,b,i-2,j,k,u,v,w,b_in);
                double bp1x = get_sc_bc(c,b,i+1,j,k,u,v,w,b_in), bp2x = get_sc_bc(c,b,i+2,j,k,u,v,w,b_in);
                double bm1y = get_sc_bc(c,b,i,j-1,k,u,v,w,b_in), bm2y = get_sc_bc(c,b,i,j-2,k,u,v,w,b_in);
                double bp1y = get_sc_bc(c,b,i,j+1,k,u,v,w,b_in), bp2y = get_sc_bc(c,b,i,j+2,k,u,v,w,b_in);
                double bm1z = get_sc_bc(c,b,i,j,k-1,u,v,w,b_in), bm2z = get_sc_bc(c,b,i,j,k-2,u,v,w,b_in);
                double bp1z = get_sc_bc(c,b,i,j,k+1,u,v,w,b_in), bp2z = get_sc_bc(c,b,i,j,k+2,u,v,w,b_in);
                double q_src = 0.0;
                if (c->heat_mode == 1) q_src = c->G_h * chi * maxd(cc, 0.0);
                else if (c->heat_mode == 2) q_src = fixed_heat_profile(c, (i + 0.5)*dx, yc, zc);
                rb[id] = -((tvd_face_flux(ue,bm1x,bc,bp1x,bp2x)-tvd_face_flux(uw,bm2x,bm1x,bc,bp1x))*idx
                          +(tvd_face_flux(vn,bm1y,bc,bp1y,bp2y)-tvd_face_flux(vs,bm2y,bm1y,bc,bp1y))*idy
                          +(tvd_face_flux(wt,bm1z,bc,bp1z,bp2z)-tvd_face_flux(wb,bm2z,bm1z,bc,bp1z))*idz)
                    + ((kb0+nce*invPrt)*(bp1x-bc)-(kb0+ncw*invPrt)*(bc-bm1x))*idx2
                    + ((kb0+ncn*invPrt)*(bp1y-bc)-(kb0+ncs*invPrt)*(bc-bm1y))*idy2
                    + ((kb0+nct*invPrt)*(bp1z-bc)-(kb0+ncb*invPrt)*(bc-bm1z))*idz2
                    + q_src;
            }
        }
    }
}

static void project(const Config *c, PoissonSolver *ps,
                    double *u, double *v, double *w, double *p,
                    double dt, double *max_div_out) {
    const int nx = c->nx, ny = c->ny, nz = c->nz;
    const double idx = 1.0 / c->dx, idy = 1.0 / c->dy, idz = 1.0 / c->dz;
    const double inv_dt = 1.0 / dt;

    #pragma omp parallel for schedule(static)
    for (int k = 0; k < nz; k++) {
        for (int j = 0; j < ny; j++) {
            for (int i = 0; i < nx; i++) {
                p[idx_c(c,i,j,k)] = ((u[idx_u(c,i+1,j,k)] - u[idx_u(c,i,j,k)]) * idx
                                   + (v[idx_v(c,i,j+1,k)] - v[idx_v(c,i,j,k)]) * idy
                                   + (w[idx_w(c,i,j,k+1)] - w[idx_w(c,i,j,k)]) * idz) * inv_dt;
            }
        }
    }
    poisson_solve(ps, p);

    #pragma omp parallel for schedule(static)
    for (int k = 0; k < nz; k++) {
        for (int j = 0; j < ny; j++) {
            u[idx_u(c,0,j,k)] -= dt * (2.0 * p[idx_c(c,0,j,k)]) * idx;
            for (int i = 1; i < nx; i++) u[idx_u(c,i,j,k)] -= dt * (p[idx_c(c,i,j,k)] - p[idx_c(c,i-1,j,k)]) * idx;
            u[idx_u(c,nx,j,k)] -= dt * (-2.0 * p[idx_c(c,nx-1,j,k)]) * idx;
        }
    }
    #pragma omp parallel for schedule(static)
    for (int k = 0; k < nz; k++) {
        for (int i = 0; i < nx; i++) v[idx_v(c,i,0,k)] -= dt * (2.0 * p[idx_c(c,i,0,k)]) * idy;
        for (int j = 1; j < ny; j++)
            for (int i = 0; i < nx; i++) v[idx_v(c,i,j,k)] -= dt * (p[idx_c(c,i,j,k)] - p[idx_c(c,i,j-1,k)]) * idy;
        for (int i = 0; i < nx; i++) v[idx_v(c,i,ny,k)] -= dt * (-2.0 * p[idx_c(c,i,ny-1,k)]) * idy;
    }
    #pragma omp parallel for schedule(static)
    for (int k = 1; k < nz; k++)
        for (int j = 0; j < ny; j++)
            for (int i = 0; i < nx; i++) w[idx_w(c,i,j,k)] -= dt * (p[idx_c(c,i,j,k)] - p[idx_c(c,i,j,k-1)]) * idz;
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < ny; j++)
        for (int i = 0; i < nx; i++) w[idx_w(c,i,j,nz)] -= dt * (-2.0 * p[idx_c(c,i,j,nz-1)]) * idz;

    if (max_div_out) {
        double md = 0.0;
        #pragma omp parallel for reduction(max:md) schedule(static)
        for (int k = 0; k < nz; k++)
            for (int j = 0; j < ny; j++)
                for (int i = 0; i < nx; i++) {
                    double ad = fabs((u[idx_u(c,i+1,j,k)] - u[idx_u(c,i,j,k)]) * idx
                                   + (v[idx_v(c,i,j+1,k)] - v[idx_v(c,i,j,k)]) * idy
                                   + (w[idx_w(c,i,j,k+1)] - w[idx_w(c,i,j,k)]) * idz);
                    if (ad > md) md = ad;
                }
        *max_div_out = md;
    }
}

static int run_poisson_unit_test(const Config *c) {
    const double pi = 3.14159265358979323846;
    int nx = c->nx, ny = c->ny, nz = c->nz;
    size_t nc = (size_t)nx * ny * nz;
    double *rhs = malloc(nc * sizeof(double)), *exact = malloc(nc * sizeof(double));
    PoissonSolver *ps = poisson_create(c, c->n_threads);
    int mx = 2, my = 3, mz = 2;
    double lx = -4.0/(c->dx*c->dx)*pow(sin(pi*mx/(2.0*nx)), 2.0);
    double ly = -4.0/(c->dy*c->dy)*pow(sin(pi*my/(2.0*ny)), 2.0);
    double kz = pi * (mz - 0.5) / c->lz;
    double lz = -4.0/(c->dz*c->dz)*pow(sin(0.5*kz*c->dz), 2.0);
    double lam = lx + ly + lz;
    for (int k = 0; k < nz; k++) {
        double z = (k + 0.5) * c->dz;
        for (int j = 0; j < ny; j++) {
            double y = (j + 0.5) * c->dy;
            for (int i = 0; i < nx; i++) {
                double val = sin(pi*mx*((i+0.5)*c->dx)/c->lx) * sin(pi*my*y/c->ly) * cos(kz*z);
                exact[idx_c(c,i,j,k)] = val; rhs[idx_c(c,i,j,k)] = lam * val;
            }
        }
    }
    poisson_solve(ps, rhs);
    double max_err = 0.0;
    for (size_t m = 0; m < nc; m++) { double e = fabs(rhs[m] - exact[m]); if (e > max_err) max_err = e; }
    printf("[UNIT-TEST 1] Poisson (%dx%dx%d, threads=%d): max_err = %.3e (PASS=%d)\n", nx, ny, nz, c->n_threads, max_err, max_err < 1e-12);
    double t0 = omp_get_wtime();
    for (int it = 0; it < 20; it++) {
        for (size_t m = 0; m < nc; m++) rhs[m] = lam * exact[m];
        poisson_solve(ps, rhs);
    }
    printf("[BENCH] Poisson solve: %.4f s/call\n", (omp_get_wtime() - t0) / 20.0);
    poisson_destroy(ps); free(rhs); free(exact);
    return (max_err < 1e-12) ? 0 : 1;
}

int main(int argc, char **argv) {
    Config c; default_config(&c); parse_args(&c, argc, argv);
    if (c.n_threads < 1) c.n_threads = 1;
    omp_set_num_threads(c.n_threads);
    if (c.unit_test == 1) return run_poisson_unit_test(&c);

    const int nx = c.nx, ny = c.ny, nz = c.nz;
    const size_t nc = (size_t)nx * ny * nz;
    const size_t nu = (size_t)(nx + 1) * ny * nz;
    const size_t nv = (size_t)nx * (ny + 1) * nz;
    const size_t nw = (size_t)nx * ny * (nz + 1);
    const double dA = c.dx * c.dy;

    double *u = calloc(nu, sizeof(double)), *v = calloc(nv, sizeof(double)), *w = calloc(nw, sizeof(double));
    double *b = calloc(nc, sizeof(double)), *cs = calloc(nc, sizeof(double)), *p = calloc(nc, sizeof(double)), *nut = calloc(nc, sizeof(double));
    double *ru = calloc(nu, sizeof(double)), *ru_old = calloc(nu, sizeof(double));
    double *rv = calloc(nv, sizeof(double)), *rv_old = calloc(nv, sizeof(double));
    double *rw = calloc(nw, sizeof(double)), *rw_old = calloc(nw, sizeof(double));
    double *rb = calloc(nc, sizeof(double)), *rb_old = calloc(nc, sizeof(double));
    double *rc = calloc(nc, sizeof(double)), *rc_old = calloc(nc, sizeof(double));
    double *b_in = calloc((size_t)nx * ny, sizeof(double)), *c_in = calloc((size_t)nx * ny, sizeof(double));
    double *in_mask = calloc((size_t)nx * ny, sizeof(double));
    int *in_id = calloc((size_t)nx * ny, sizeof(int));

    for (int j = 0; j < ny; j++) {
        double y = (j + 0.5) * c.dy;
        for (int i = 0; i < nx; i++) {
            int id = 0; double m = inlet_mask(&c, (i + 0.5) * c.dx, y, &id);
            size_t ij = (size_t)j * nx + i;
            in_mask[ij] = m; in_id[ij] = id; b_in[ij] = c.b0 * m; c_in[ij] = c.c0 * m;
        }
    }
    double Q_in0 = 0, F_in0 = 0, Cf_in0 = 0, A_in0 = 0;
    for (size_t m = 0; m < (size_t)nx * ny; m++) {
        A_in0 += in_mask[m] * dA; Q_in0 += c.w0 * in_mask[m] * dA;
        F_in0 += c.w0 * b_in[m] * in_mask[m] * dA; Cf_in0 += c.w0 * c_in[m] * in_mask[m] * dA;
    }

    double *avg_w = calloc((size_t)nx * nz, sizeof(double)), *avg_b = calloc((size_t)nx * nz, sizeof(double)), *avg_c = calloc((size_t)nx * nz, sizeof(double));
    double *avg_w2 = calloc((size_t)nx * nz, sizeof(double)), *avg_wb = calloc((size_t)nx * nz, sizeof(double)), *avg_wc = calloc((size_t)nx * nz, sizeof(double));
    double *acc_Q = calloc(nz, sizeof(double)), *acc_M = calloc(nz, sizeof(double)), *acc_B = calloc(nz, sizeof(double));
    double *acc_F = calloc(nz, sizeof(double)), *acc_Cf = calloc(nz, sizeof(double)), *acc_Ci = calloc(nz, sizeof(double));
    double *acc_Qh = calloc(nz, sizeof(double)), *acc_Qlat = calloc(nz, sizeof(double));

    int do_3d_mean = (nc <= 5000000);
    double *m3_w = do_3d_mean ? calloc(nc, sizeof(double)) : NULL;
    double *m3_b = do_3d_mean ? calloc(nc, sizeof(double)) : NULL;
    double *m3_c = do_3d_mean ? calloc(nc, sizeof(double)) : NULL;
    double *m3_ww = do_3d_mean ? calloc(nc, sizeof(double)) : NULL;
    double *m3_wb = do_3d_mean ? calloc(nc, sizeof(double)) : NULL;
    double *m3_wc = do_3d_mean ? calloc(nc, sizeof(double)) : NULL;
    double *m3_p = do_3d_mean ? calloc(nc, sizeof(double)) : NULL;
    double *m3_wp = do_3d_mean ? calloc(nc, sizeof(double)) : NULL;
    double *m3_www = do_3d_mean ? calloc(nc, sizeof(double)) : NULL;

    int max_blks = 64;
    double *blk_Q = calloc((size_t)max_blks * nz, sizeof(double)), *blk_M = calloc((size_t)max_blks * nz, sizeof(double));
    double *blk_Qp = calloc((size_t)max_blks * nz, sizeof(double));
    double *blk_F = calloc((size_t)max_blks * nz, sizeof(double)), *blk_Cf = calloc((size_t)max_blks * nz, sizeof(double));
    double *blk_cm = calloc((size_t)max_blks * nz, sizeof(double)), *blk_wm = calloc((size_t)max_blks * nz, sizeof(double));
    int *blk_cnt = calloc(max_blks, sizeof(int));

    PoissonSolver *ps = poisson_create(&c, c.n_threads);
    char cmd[640]; snprintf(cmd, sizeof(cmd), "mkdir -p %s", c.out_dir);
    if (system(cmd) != 0) fprintf(stderr, "WARN: mkdir failed for %s\n", c.out_dir);

    for (int j = 0; j < ny; j++)
        for (int i = 0; i < nx; i++) w[idx_w(&c, i, j, 0)] = c.w0 * in_mask[(size_t)j * nx + i];

    double t = 0.0, dt_old = 0.0, max_div = 0.0, max_c_over = 0.0, min_c_under = 0.0;
    int step = 0, n_samples = 0;
    double t_wall0 = omp_get_wtime();

    while (t < c.t_end - 1e-12) {
        for (int j = 0; j < ny; j++) {
            double y = (j + 0.5) * c.dy;
            for (int i = 0; i < nx; i++) {
                double m = in_mask[(size_t)j * nx + i];
                w[idx_w(&c, i, j, 0)] = (m > 1e-6) ? maxd(0.0, c.w0 * (1.0 + inlet_pert(&c, (i+0.5)*c.dx, y, t, in_id[(size_t)j*nx+i]))) * m : 0.0;
            }
        }
        double nut_max = 0.0;
        compute_vreman(&c, u, v, w, nut, &nut_max);

        double umax = 0.1 * c.w0, wtop_sum = 0.0;
        #pragma omp parallel for reduction(max:umax) schedule(static)
        for (size_t m = 0; m < nu; m++) { double a = fabs(u[m]); if (a > umax) umax = a; }
        #pragma omp parallel for reduction(max:umax) schedule(static)
        for (size_t m = 0; m < nv; m++) { double a = fabs(v[m]); if (a > umax) umax = a; }
        #pragma omp parallel for reduction(max:umax) schedule(static)
        for (size_t m = 0; m < nw; m++) { double a = fabs(w[m]); if (a > umax) umax = a; }
        for (int j = 0; j < ny; j++)
            for (int i = 0; i < nx; i++) wtop_sum += maxd(0.0, w[idx_w(&c,i,j,nz)]);
        double u_conv_top = maxd(0.25 * c.w0, wtop_sum / (double)(nx * ny));

        double dmin = mind(c.dx, mind(c.dy, c.dz));
        double dt = mind(c.dt_max, mind(c.cfl * dmin / maxd(umax, u_conv_top),
                         0.12 * dmin * dmin / maxd((1.0 / c.Re0) + nut_max / mind(c.Prt, c.Sct), 1e-12)));
        if (step > 0 && dt > 1.15 * dt_old) dt = 1.15 * dt_old;
        if (t + dt > c.t_end) dt = c.t_end - t;
        if (!isfinite(umax) || umax > 1e4) {
            fprintf(stderr, "ABORT: velocity blowup at step=%d t=%.4f umax=%.3e\n", step, t, umax);
            return 2;
        }
        if (umax > 8.0 && step % 200 == 0) {
            int bi=0,bj=0,bk=0; char bch='u'; double bv=0;
            for (int k=0;k<nz;k++) for (int j=0;j<ny;j++) for (int i=0;i<=nx;i++) { double a=fabs(u[idx_u(&c,i,j,k)]); if (a>bv){bv=a;bi=i;bj=j;bk=k;bch='u';} }
            for (int k=0;k<nz;k++) for (int j=0;j<=ny;j++) for (int i=0;i<nx;i++) { double a=fabs(v[idx_v(&c,i,j,k)]); if (a>bv){bv=a;bi=i;bj=j;bk=k;bch='v';} }
            for (int k=0;k<=nz;k++) for (int j=0;j<ny;j++) for (int i=0;i<nx;i++) { double a=fabs(w[idx_w(&c,i,j,k)]); if (a>bv){bv=a;bi=i;bj=j;bk=k;bch='w';} }
            fprintf(stderr, "  LOC step=%d t=%.3f max=%c(%d,%d,%d)=%.3f (%d,%d,%d)\n", step, t, bch, bi, bj, bk, bv, nx, ny, nz);
        }

        compute_rhs(&c, u, v, w, b, cs, nut, b_in, c_in, ru, rv, rw, rb, rc, u_conv_top);
        double a0 = (step == 0) ? 1.0 : (1.0 + 0.5 * dt / dt_old);
        double a1 = (step == 0) ? 0.0 : (-0.5 * dt / dt_old);

        #pragma omp parallel for schedule(static)
        for (size_t m = 0; m < nu; m++) { u[m] += dt * (a0 * ru[m] + a1 * ru_old[m]); ru_old[m] = ru[m]; }
        #pragma omp parallel for schedule(static)
        for (size_t m = 0; m < nv; m++) { v[m] += dt * (a0 * rv[m] + a1 * rv_old[m]); rv_old[m] = rv[m]; }
        #pragma omp parallel for schedule(static)
        for (size_t m = (size_t)nx * ny; m < nw; m++) { w[m] += dt * (a0 * rw[m] + a1 * rw_old[m]); rw_old[m] = rw[m]; }
        #pragma omp parallel for schedule(static)
        for (size_t m = 0; m < nc; m++) {
            b[m] += dt * (a0 * rb[m] + a1 * rb_old[m]); rb_old[m] = rb[m];
            cs[m] += dt * (a0 * rc[m] + a1 * rc_old[m]); rc_old[m] = rc[m];
        }

        project(&c, ps, u, v, w, p, dt, &max_div);

        double cmax = -1e9, cmin = 1e9;
        #pragma omp parallel for reduction(max:cmax) reduction(min:cmin) schedule(static)
        for (size_t m = 0; m < nc; m++) { if (cs[m] > cmax) cmax = cs[m]; if (cs[m] < cmin) cmin = cs[m]; }
        if (cmax - 1.0 > max_c_over) max_c_over = cmax - 1.0;
        if (cmin < min_c_under) min_c_under = cmin;

        dt_old = dt; t += dt; step++;

        if (t >= c.t_spin && (step % c.diag_every == 0 || t >= c.t_end - 1e-12)) {
            n_samples++;
            int bi = clampi((int)((t - c.t_spin) / maxd(c.t_blk, 1e-6)), 0, max_blks - 1);
            blk_cnt[bi]++;
            int jc0 = ny / 2 - 1, jc1 = ny / 2;
            #pragma omp parallel for schedule(static)
            for (int k = 0; k < nz; k++) {
                double zc = (k + 0.5) * c.dz, chi = chi_hiz(&c, zc);
                double Qk = 0, Qpk = 0, Mk = 0, Bk = 0, Fk = 0, Cfk = 0, Cik = 0, Qhk = 0, cmk = 0, wmk = 0;
                for (int j = 0; j < ny; j++) {
                    double yc = (j + 0.5) * c.dy;
                    for (int i = 0; i < nx; i++) {
                        size_t id = idx_c(&c,i,j,k);
                        double wc = 0.5 * (w[idx_w(&c,i,j,k)] + w[idx_w(&c,i,j,k+1)]);
                        double bc = b[id], cc = cs[id], pc = p[id];
                        Qk += wc * dA; Mk += wc * wc * dA; Bk += bc * dA;
                        if (wc > 0.0 && cc > 0.005) Qpk += wc * dA;
                        Fk += wc * bc * dA; Cfk += wc * cc * dA; Cik += cc * dA;
                        if (c.heat_mode == 1) Qhk += c.G_h * chi * maxd(cc, 0.0) * dA;
                        else if (c.heat_mode == 2) Qhk += fixed_heat_profile(&c, (i+0.5)*c.dx, yc, zc) * dA;
                        if (cc > cmk) cmk = cc;
                        if (wc > wmk) wmk = wc;
                        if (do_3d_mean) {
                            m3_w[id] += wc; m3_b[id] += bc; m3_c[id] += cc;
                            m3_ww[id] += wc * wc; m3_wb[id] += wc * bc; m3_wc[id] += wc * cc;
                            m3_p[id] += pc; m3_wp[id] += wc * pc; m3_www[id] += wc * wc * wc;
                        }
                    }
                }
                double Qlat = 0.0;
                for (int j = 0; j < ny; j++) Qlat += (u[idx_u(&c,0,j,k)] - u[idx_u(&c,nx,j,k)]) * c.dy;
                for (int i = 0; i < nx; i++) Qlat += (v[idx_v(&c,i,0,k)] - v[idx_v(&c,i,ny,k)]) * c.dx;
                acc_Q[k] += Qk; acc_M[k] += Mk; acc_B[k] += Bk; acc_F[k] += Fk;
                acc_Cf[k] += Cfk; acc_Ci[k] += Cik; acc_Qh[k] += Qhk; acc_Qlat[k] += Qlat;
                blk_Q[(size_t)bi*nz+k] += Qk; blk_Qp[(size_t)bi*nz+k] += Qpk; blk_M[(size_t)bi*nz+k] += Mk;
                blk_F[(size_t)bi*nz+k] += Fk; blk_Cf[(size_t)bi*nz+k] += Cfk;
                blk_cm[(size_t)bi*nz+k] += cmk; blk_wm[(size_t)bi*nz+k] += wmk;
                for (int i = 0; i < nx; i++) {
                    double wc = 0.25 * (w[idx_w(&c,i,jc0,k)] + w[idx_w(&c,i,jc0,k+1)] + w[idx_w(&c,i,jc1,k)] + w[idx_w(&c,i,jc1,k+1)]);
                    double bc = 0.5 * (b[idx_c(&c,i,jc0,k)] + b[idx_c(&c,i,jc1,k)]);
                    double cc = 0.5 * (cs[idx_c(&c,i,jc0,k)] + cs[idx_c(&c,i,jc1,k)]);
                    size_t s2 = (size_t)k * nx + i;
                    avg_w[s2] += wc; avg_b[s2] += bc; avg_c[s2] += cc;
                    avg_w2[s2] += wc * wc; avg_wb[s2] += wc * bc; avg_wc[s2] += wc * cc;
                }
            }
        }
        if (step % 200 == 0 || step == 1 || t >= c.t_end - 1e-12) {
            double el = omp_get_wtime() - t_wall0;
            printf("step=%5d t=%7.3f dt=%.4f umax=%.3f nutmax=%.4f div=%.2e c=[%.3f,%.3f] wall=%.2fs (%.4fs/step)\n",
                   step, t, dt, umax, nut_max, max_div, cmin, cmax, el, el / step);
            fflush(stdout);
        }
    }

    double t_wall = omp_get_wtime() - t_wall0;
    printf("DONE: %d steps in %.2f s (%.4f s/step), n_samples=%d, max_div=%.2e, c_overshoot=%.2e, c_undershoot=%.2e\n",
           step, t_wall, t_wall / maxd(step, 1), n_samples, max_div, max_c_over, min_c_under);

    char path[640];
    snprintf(path, sizeof(path), "%s/profiles.csv", c.out_dir);
    FILE *fp = fopen(path, "w");
    if (fp && n_samples > 0) {
        fprintf(fp, "z,Q_tot,M_tot,B_tot,F_tot,Cf_tot,C_int,Q_heat_dA,Q_lat_per_dz,"
                    "Q_m,M_m,F_m,Cf_m,beta_tot,gamma_tot,theta_tot,theta_f\n");
        double invN = 1.0 / n_samples;
        for (int k = 0; k < nz; k++) {
            double zc = (k + 0.5) * c.dz;
            double Qt = acc_Q[k]*invN, Mt = acc_M[k]*invN, Bt = acc_B[k]*invN;
            double Ft = acc_F[k]*invN, Cft = acc_Cf[k]*invN, Cit = acc_Ci[k]*invN;
            double Qht = acc_Qh[k]*invN, Qlt = acc_Qlat[k]*invN;
            double Qm = 0, Mm = 0, Fm = 0, Cfm = 0, Mtot_p = 0, Gtot_p = 0, wmax_m = 0.0;
            if (do_3d_mean) {
                for (int j = 0; j < ny; j++)
                    for (int i = 0; i < nx; i++) {
                        double wm = m3_w[idx_c(&c,i,j,k)] * invN;
                        if (wm > wmax_m) wmax_m = wm;
                    }
                double wthr = 0.02 * wmax_m;
                for (int j = 0; j < ny; j++)
                    for (int i = 0; i < nx; i++) {
                        size_t id = idx_c(&c,i,j,k);
                        double wm = m3_w[id] * invN, bm = m3_b[id] * invN, cm = m3_c[id] * invN;
                        if (wm > wthr) {
                            Qm += wm * dA; Mm += wm * wm * dA; Fm += wm * bm * dA; Cfm += wm * cm * dA;
                            Mtot_p += (m3_ww[id]*invN + m3_p[id]*invN) * dA;
                            Gtot_p += (m3_www[id]*invN + 2.0 * m3_wp[id]*invN) * dA;
                        }
                    }
            }
            double beta_g = (Mm > 1e-12) ? (Mtot_p / Mm) : 0.0;
            double gamma_g = (Qm > 1e-12 && Mm > 1e-12) ? (Gtot_p * Qm / (Mm * Mm)) : 0.0;
            double theta_g = (Mm > 1e-12 && Bt > 1e-12) ? (Ft * Qm / (Mm * Bt)) : 0.0;
            double theta_f = (Ft > 1e-12) ? ((Ft - Fm) / Ft) : 0.0;
            fprintf(fp, "%.5f,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                        "%.8e,%.8e,%.8e,%.8e,%.6f,%.6f,%.6f,%.6f\n",
                    zc, Qt, Mt, Bt, Ft, Cft, Cit, Qht, Qlt, Qm, Mm, Fm, Cfm, beta_g, gamma_g, theta_g, theta_f);
        }
        fclose(fp);
    }

    if (n_samples > 0) {
        double invN = 1.0 / n_samples;
        for (size_t m = 0; m < (size_t)nx * nz; m++) {
            avg_w[m] *= invN; avg_b[m] *= invN; avg_c[m] *= invN;
            avg_w2[m] *= invN; avg_wb[m] *= invN; avg_wc[m] *= invN;
        }
        snprintf(path, sizeof(path), "%s/centerplane.bin", c.out_dir);
        fp = fopen(path, "wb");
        if (fp) {
            fwrite(avg_w, sizeof(double), (size_t)nx * nz, fp);
            fwrite(avg_b, sizeof(double), (size_t)nx * nz, fp);
            fwrite(avg_c, sizeof(double), (size_t)nx * nz, fp);
            fwrite(avg_w2, sizeof(double), (size_t)nx * nz, fp);
            fwrite(avg_wb, sizeof(double), (size_t)nx * nz, fp);
            fwrite(avg_wc, sizeof(double), (size_t)nx * nz, fp);
            fclose(fp);
        }
        snprintf(path, sizeof(path), "%s/blocks.csv", c.out_dir);
        fp = fopen(path, "w");
        if (fp) {
            fprintf(fp, "block,z,Q,Qp,M,F,Cf,cmax,wmax,cnt\n");
            for (int bi = 0; bi < max_blks; bi++) {
                if (blk_cnt[bi] == 0) continue;
                double ib = 1.0 / blk_cnt[bi];
                for (int k = 0; k < nz; k++) {
                    size_t id = (size_t)bi * nz + k;
                    fprintf(fp, "%d,%.5f,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d\n",
                            bi, (k+0.5)*c.dz, blk_Q[id]*ib, blk_Qp[id]*ib, blk_M[id]*ib,
                            blk_F[id]*ib, blk_Cf[id]*ib, blk_cm[id]*ib, blk_wm[id]*ib, blk_cnt[bi]);
                }
            }
            fclose(fp);
        }
    }

    snprintf(path, sizeof(path), "%s/meta.json", c.out_dir);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "{\n"
                "  \"nx\": %d, \"ny\": %d, \"nz\": %d,\n"
                "  \"lx\": %.6f, \"ly\": %.6f, \"lz\": %.6f,\n"
                "  \"Re0\": %.3f, \"Pr\": %.4f, \"Sc\": %.4f, \"Ri0\": %.4f, \"cV\": %.4f,\n"
                "  \"n_plumes\": %d, \"sep\": %.4f, \"pert\": %.4f,\n"
                "  \"heat_mode\": %d, \"G_h\": %.6f, \"z1\": %.4f, \"z2\": %.4f, \"delta_h\": %.4f,\n"
                "  \"fixed_Fdot_per_plume\": %.8e,\n"
                "  \"A_in0\": %.8e, \"Q_in0\": %.8e, \"F_in0\": %.8e, \"Cf_in0\": %.8e,\n"
                "  \"t_end\": %.4f, \"t_spin\": %.4f, \"t_blk\": %.4f,\n"
                "  \"steps\": %d, \"n_samples\": %d, \"wall_s\": %.4f, \"s_per_step\": %.6f,\n"
                "  \"max_div\": %.6e, \"c_overshoot\": %.6e, \"c_undershoot\": %.6e, \"threads\": %d\n"
                "}\n",
                nx, ny, nz, c.lx, c.ly, c.lz, c.Re0, c.Pr, c.Sc, c.Ri0, c.cV,
                c.n_plumes, c.sep, c.pert_amp, c.heat_mode, c.G_h, c.z1, c.z2, c.delta_h,
                c.fixed_Fdot_per_plume, A_in0, Q_in0, F_in0, Cf_in0,
                c.t_end, c.t_spin, c.t_blk, step, n_samples, t_wall, t_wall / maxd(step, 1),
                max_div, max_c_over, min_c_under, c.n_threads);
        fclose(fp);
    }

    poisson_destroy(ps);
    free(u); free(v); free(w); free(b); free(cs); free(p); free(nut);
    free(ru); free(ru_old); free(rv); free(rv_old); free(rw); free(rw_old);
    free(rb); free(rb_old); free(rc); free(rc_old);
    free(b_in); free(c_in); free(in_mask); free(in_id);
    free(avg_w); free(avg_b); free(avg_c); free(avg_w2); free(avg_wb); free(avg_wc);
    free(acc_Q); free(acc_M); free(acc_B); free(acc_F); free(acc_Cf); free(acc_Ci); free(acc_Qh); free(acc_Qlat);
    free(blk_Q); free(blk_Qp); free(blk_M); free(blk_F); free(blk_Cf); free(blk_cm); free(blk_wm); free(blk_cnt);
    if (do_3d_mean) {
        free(m3_w); free(m3_b); free(m3_c); free(m3_ww); free(m3_wb); free(m3_wc); free(m3_p); free(m3_wp); free(m3_www);
    }
    return 0;
}
