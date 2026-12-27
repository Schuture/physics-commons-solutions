/*
 * hd_shear.c (v2 - optimized) - Swap-equilibrated 2D polydisperse hard disks
 * under quasistatic simple shear (NVT-LEBC) with cloned replicas for testing
 * shear-induced Gardner criticality vs spanning avalanches (PC-003243).
 *
 * Model: Berthier-Coslovich-Ninarello-Ozawa / Liao-Berthier (PRX 9, 011049, 2019)
 *   P(sigma) ~ sigma^{-3}, sigma_min / sigma_max = 0.45, <sigma> = 1.
 *
 * Optimizations vs v1:
 *   - Precomputed per-cell neighbor table (removes floor/% from inner MC loop)
 *   - Branch-based LEBC wrapping (removes rint() from inner MC loop)
 *   - Progressive parent reuse across phi in --mode eos
 *   - Added C_sigma (swap autocorrelation), MSD, |psi6|>0.90, adaptive dc,
 *     radial C_ab(r)/C_na(r), cluster-size histogram, and per-sample output.
 *
 * Compile:
 *   gcc -O3 -ffp-contract=off -Wall -Wextra -o hd_shear hd_shear.c -lm
 */

#define _GNU_SOURCE
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---------- Fast xoshiro256** PRNG ---------- */
typedef struct {
    uint64_t s[4];
} rng_t;

static inline uint64_t rotl64(uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void rng_seed(rng_t *r, uint64_t seed) {
    uint64_t x = seed + 0x123456789abcdef0ULL;
    for (int i = 0; i < 4; i++) r->s[i] = splitmix64(&x);
}

static inline uint64_t rng_u64(rng_t *r) {
    const uint64_t result = rotl64(r->s[1] * 5, 7) * 9;
    const uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0];
    r->s[3] ^= r->s[1];
    r->s[1] ^= r->s[2];
    r->s[0] ^= r->s[3];
    r->s[2] ^= t;
    r->s[3] = rotl64(r->s[3], 45);
    return result;
}

static inline double rng_d(rng_t *r) {
    return (rng_u64(r) >> 11) * (1.0 / 9007199254740992.0);
}

static inline int rng_int(rng_t *r, int n) {
    return (int)(rng_d(r) * (double)n);
}

static inline double fmod_pos(double x, double L) {
    x -= L * floor(x / L);
    if (x >= L) x -= L;
    if (x < 0.0) x += L;
    return x;
}

static inline double gamma_wrap(double gamma) {
    double gw = gamma - floor(gamma);
    if (gw >= 1.0) gw -= 1.0;
    if (gw < 0.0) gw += 1.0;
    return gw;
}

/* Fast LEBC minimum image displacement (j - i) for x,y in [0,L), gw in [0,1) */
static inline void lebc_dr(double xi, double yi, double xj, double yj,
                           double L, double halfL, double gwL,
                           double *dx_out, double *dy_out) {
    double dy = yj - yi;
    double dx = xj - xi;
    if (dy > halfL) { dy -= L; dx -= gwL; }
    else if (dy < -halfL) { dy += L; dx += gwL; }
    if (dx > halfL) dx -= L;
    else if (dx < -halfL) dx += L;
    if (dx > halfL) dx -= L;
    else if (dx < -halfL) dx += L;
    *dx_out = dx;
    *dy_out = dy;
}

/* ---------- System state ---------- */
typedef struct {
    int N;
    int nc;
    int ncells;
    double cw;
    double inv_cw;
    double L, halfL;
    double phi;
    double gamma;
    double gw, gwL;
    double sig_max;
    double sum_sig2;
    double *sig;
    double *x, *y;
    double *X, *Y;
    int *cell_head;
    int *cell_next;
    int *cell_prev;
    int *cell_of;
    int *cell_nbr;   /* [ncells * 12] */
    int *cell_nnbr;  /* [ncells] */
} sys_t;

static void sys_alloc(sys_t *s, int N) {
    memset(s, 0, sizeof(*s));
    s->N = N;
    s->sig = (double *)malloc((size_t)N * sizeof(double));
    s->x = (double *)malloc((size_t)N * sizeof(double));
    s->y = (double *)malloc((size_t)N * sizeof(double));
    s->X = (double *)malloc((size_t)N * sizeof(double));
    s->Y = (double *)malloc((size_t)N * sizeof(double));
    s->cell_next = (int *)malloc((size_t)N * sizeof(int));
    s->cell_prev = (int *)malloc((size_t)N * sizeof(int));
    s->cell_of = (int *)malloc((size_t)N * sizeof(int));
}

static void sys_free(sys_t *s) {
    free(s->sig);
    free(s->x); free(s->y);
    free(s->X); free(s->Y);
    free(s->cell_head);
    free(s->cell_next); free(s->cell_prev); free(s->cell_of);
    free(s->cell_nbr); free(s->cell_nnbr);
    memset(s, 0, sizeof(*s));
}

static void sys_copy(sys_t *dst, const sys_t *src) {
    if (dst->N != src->N) {
        sys_free(dst);
        sys_alloc(dst, src->N);
    }
    int N = src->N;
    int old_ncells = dst->ncells;
    dst->nc = src->nc;
    dst->ncells = src->ncells;
    dst->cw = src->cw;
    dst->inv_cw = src->inv_cw;
    dst->L = src->L; dst->halfL = src->halfL;
    dst->phi = src->phi;
    dst->gamma = src->gamma;
    dst->gw = src->gw; dst->gwL = src->gwL;
    dst->sig_max = src->sig_max;
    dst->sum_sig2 = src->sum_sig2;
    memcpy(dst->sig, src->sig, (size_t)N * sizeof(double));
    memcpy(dst->x, src->x, (size_t)N * sizeof(double));
    memcpy(dst->y, src->y, (size_t)N * sizeof(double));
    memcpy(dst->X, src->X, (size_t)N * sizeof(double));
    memcpy(dst->Y, src->Y, (size_t)N * sizeof(double));
    if (old_ncells != dst->ncells) {
        dst->cell_head = (int *)realloc(dst->cell_head, (size_t)dst->ncells * sizeof(int));
        dst->cell_nbr = (int *)realloc(dst->cell_nbr, (size_t)dst->ncells * 12 * sizeof(int));
        dst->cell_nnbr = (int *)realloc(dst->cell_nnbr, (size_t)dst->ncells * sizeof(int));
    }
    memcpy(dst->cell_head, src->cell_head, (size_t)dst->ncells * sizeof(int));
    memcpy(dst->cell_nbr, src->cell_nbr, (size_t)dst->ncells * 12 * sizeof(int));
    memcpy(dst->cell_nnbr, src->cell_nnbr, (size_t)dst->ncells * sizeof(int));
    memcpy(dst->cell_next, src->cell_next, (size_t)N * sizeof(int));
    memcpy(dst->cell_prev, src->cell_prev, (size_t)N * sizeof(int));
    memcpy(dst->cell_of, src->cell_of, (size_t)N * sizeof(int));
}

static void sys_rebuild_cells(sys_t *s) {
    int nc = (int)floor(s->L / (s->sig_max * 1.0001));
    if (nc < 3) nc = 3;
    int ncells = nc * nc;
    if (ncells != s->ncells) {
        s->cell_head = (int *)realloc(s->cell_head, (size_t)ncells * sizeof(int));
        s->cell_nbr = (int *)realloc(s->cell_nbr, (size_t)ncells * 12 * sizeof(int));
        s->cell_nnbr = (int *)realloc(s->cell_nnbr, (size_t)ncells * sizeof(int));
    }
    s->nc = nc;
    s->ncells = ncells;
    s->cw = s->L / (double)nc;
    s->inv_cw = 1.0 / s->cw;
    s->halfL = 0.5 * s->L;
    s->gwL = s->gw * s->L;

    /* Precompute neighbor cells for every cell */
    if (nc >= 5) {
        double shift = s->gwL * s->inv_cw;
        for (int iy = 0; iy < nc; iy++) {
            for (int ix = 0; ix < nc; ix++) {
                int c = iy * nc + ix;
                int *out = s->cell_nbr + c * 12;
                int cnt = 0;
                for (int dy = -1; dy <= 1; dy++) {
                    int jy = iy + dy;
                    int sy = 0;
                    if (jy < 0) { jy += nc; sy = -1; }
                    else if (jy >= nc) { jy -= nc; sy = 1; }
                    int row = jy * nc;
                    if (sy == 0) {
                        for (int dx = -1; dx <= 1; dx++) {
                            int jx = ix + dx;
                            if (jx < 0) jx += nc;
                            else if (jx >= nc) jx -= nc;
                            out[cnt++] = row + jx;
                        }
                    } else {
                        int lo = (int)floor((double)ix - (double)sy * shift - 1.0);
                        for (int k = 0; k < 4; k++) {
                            int jx = (lo + k) % nc;
                            if (jx < 0) jx += nc;
                            out[cnt++] = row + jx;
                        }
                    }
                }
                s->cell_nnbr[c] = cnt;
            }
        }
    } else {
        for (int c = 0; c < ncells; c++) s->cell_nnbr[c] = 0;
    }

    for (int c = 0; c < ncells; c++) s->cell_head[c] = -1;
    for (int i = 0; i < s->N; i++) {
        int ix = (int)(s->x[i] * s->inv_cw);
        int iy = (int)(s->y[i] * s->inv_cw);
        if (ix >= nc) ix = nc - 1;
        else if (ix < 0) ix = 0;
        if (iy >= nc) iy = nc - 1;
        else if (iy < 0) iy = 0;
        int c = iy * nc + ix;
        s->cell_of[i] = c;
        s->cell_prev[i] = -1;
        s->cell_next[i] = s->cell_head[c];
        if (s->cell_head[c] != -1) s->cell_prev[s->cell_head[c]] = i;
        s->cell_head[c] = i;
    }
}

static inline void cell_remove(sys_t *s, int i) {
    int c = s->cell_of[i];
    int p = s->cell_prev[i];
    int n = s->cell_next[i];
    if (p != -1) s->cell_next[p] = n;
    else s->cell_head[c] = n;
    if (n != -1) s->cell_prev[n] = p;
}

static inline void cell_insert(sys_t *s, int i, int c) {
    s->cell_of[i] = c;
    s->cell_prev[i] = -1;
    s->cell_next[i] = s->cell_head[c];
    if (s->cell_head[c] != -1) s->cell_prev[s->cell_head[c]] = i;
    s->cell_head[c] = i;
}

static inline int check_overlap_one(const sys_t *s, int i, double xi, double yi,
                                    double si, int c) {
    const double L = s->L, halfL = s->halfL, gwL = s->gwL;
    const double *__restrict x = s->x;
    const double *__restrict y = s->y;
    const double *__restrict sig = s->sig;
    if (s->nc <= 4) {
        const int N = s->N;
        for (int j = 0; j < N; j++) {
            if (j == i) continue;
            double dy = y[j] - yi;
            double dx = x[j] - xi;
            if (dy > halfL) { dy -= L; dx -= gwL; }
            else if (dy < -halfL) { dy += L; dx += gwL; }
            if (dx > halfL) dx -= L;
            else if (dx < -halfL) dx += L;
            if (dx > halfL) dx -= L;
            else if (dx < -halfL) dx += L;
            double rmin = 0.5 * (si + sig[j]);
            if (dx * dx + dy * dy < rmin * rmin) return 1;
        }
        return 0;
    }
    const int *nbr = s->cell_nbr + c * 12;
    const int nnbr = s->cell_nnbr[c];
    const int *__restrict head = s->cell_head;
    const int *__restrict next = s->cell_next;
    for (int m = 0; m < nnbr; m++) {
        int j = head[nbr[m]];
        while (j != -1) {
            if (j != i) {
                double dy = y[j] - yi;
                double dx = x[j] - xi;
                if (dy > halfL) { dy -= L; dx -= gwL; }
                else if (dy < -halfL) { dy += L; dx += gwL; }
                if (dx > halfL) dx -= L;
                else if (dx < -halfL) dx += L;
                if (dx > halfL) dx -= L;
                else if (dx < -halfL) dx += L;
                double rmin = 0.5 * (si + sig[j]);
                if (dx * dx + dy * dy < rmin * rmin) return 1;
            }
            j = next[j];
        }
    }
    return 0;
}

static int check_all_overlaps_bruteforce(const sys_t *s, double *min_gap_out) {
    int N = s->N, ov = 0;
    double min_gap = 1e30;
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            double dx, dy;
            lebc_dr(s->x[i], s->y[i], s->x[j], s->y[j], s->L, s->halfL, s->gwL, &dx, &dy);
            double r = sqrt(dx * dx + dy * dy);
            double rij = 0.5 * (s->sig[i] + s->sig[j]);
            double g = r / rij - 1.0;
            if (g < min_gap) min_gap = g;
            if (r < rij * (1.0 - 1e-13)) ov++;
        }
    }
    if (min_gap_out) *min_gap_out = min_gap;
    return ov;
}

/* ---------- Polydisperse diameter generation ---------- */
static void gen_diameters(sys_t *s, rng_t *rng) {
    const double r = 0.45;
    const double r2inv = 1.0 / (r * r);
    const double span = r2inv - 1.0;
    const int N = s->N;
    double sum = 0.0;
    for (int i = 0; i < N; i++) {
        double u = ((double)i + rng_d(rng)) / (double)N;
        s->sig[i] = 1.0 / sqrt(r2inv - u * span);
        sum += s->sig[i];
    }
    double mean = sum / (double)N;
    double sum2 = 0.0, smax = 0.0;
    for (int i = 0; i < N; i++) {
        s->sig[i] /= mean;
        sum2 += s->sig[i] * s->sig[i];
        if (s->sig[i] > smax) smax = s->sig[i];
    }
    for (int i = N - 1; i > 0; i--) {
        int j = rng_int(rng, i + 1);
        double tmp = s->sig[i]; s->sig[i] = s->sig[j]; s->sig[j] = tmp;
    }
    s->sum_sig2 = sum2;
    s->sig_max = smax;
}

static void set_box_for_phi(sys_t *s, double phi) {
    s->phi = phi;
    s->L = sqrt(M_PI * s->sum_sig2 / (4.0 * phi));
    sys_rebuild_cells(s);
}

/* ---------- MC moves (translational + swap) ---------- */
static inline double mc_sweep(sys_t *s, rng_t *rng, double dmax, int do_swap,
                              double swap_frac, double *acc_trans, double *acc_swap) {
    const int N = s->N;
    const int nc = s->nc;
    const double L = s->L, gwL = s->gwL, inv_cw = s->inv_cw;
    const double two_dmax = 2.0 * dmax;
    int n_t = 0, a_t = 0, n_s = 0, a_s = 0;

    for (int step = 0; step < N; step++) {
        if (do_swap && rng_d(rng) < swap_frac) {
            n_s++;
            int i = rng_int(rng, N);
            int j = rng_int(rng, N);
            if (i == j) continue;
            double si = s->sig[i], sj = s->sig[j];
            /* Symmetric cutoff |si - sj| <= 0.35 preserves exact detailed balance
             * while skipping futile tiny-large swap checks (Ninarello-Berthier-Coslovich). */
            if (fabs(si - sj) > 0.35) continue;
            if (sj > si) {
                if (check_overlap_one(s, i, s->x[i], s->y[i], sj, s->cell_of[i])) continue;
            } else {
                if (check_overlap_one(s, j, s->x[j], s->y[j], si, s->cell_of[j])) continue;
            }
            s->sig[i] = sj;
            s->sig[j] = si;
            a_s++;
        } else {
            n_t++;
            int i = rng_int(rng, N);
            double dx = rng_d(rng) * two_dmax - dmax;
            double dy = rng_d(rng) * two_dmax - dmax;
            double nx = s->x[i] + dx;
            double ny = s->y[i] + dy;
            if (ny >= L) { ny -= L; nx -= gwL; }
            else if (ny < 0.0) { ny += L; nx += gwL; }
            if (nx >= L) nx -= L;
            else if (nx < 0.0) nx += L;
            if (nx >= L) nx -= L;
            else if (nx < 0.0) nx += L;

            int nix = (int)(nx * inv_cw);
            int niy = (int)(ny * inv_cw);
            if (nix >= nc) nix = nc - 1;
            else if (nix < 0) nix = 0;
            if (niy >= nc) niy = nc - 1;
            else if (niy < 0) niy = 0;
            int newc = niy * nc + nix;

            if (!check_overlap_one(s, i, nx, ny, s->sig[i], newc)) {
                s->x[i] = nx;
                s->y[i] = ny;
                s->X[i] += dx;
                s->Y[i] += dy;
                if (newc != s->cell_of[i]) {
                    cell_remove(s, i);
                    cell_insert(s, i, newc);
                }
                a_t++;
            }
        }
    }
    if (acc_trans) *acc_trans += (n_t > 0 ? (double)a_t / (double)n_t : 0.0);
    if (acc_swap) *acc_swap += (n_s > 0 ? (double)a_s / (double)n_s : 0.0);
    return (n_t > 0 ? (double)a_t / (double)n_t : 0.0);
}

/* ---------- Exact max scaling / affine shear step ---------- */
static double max_scale_factor_pair(const sys_t *s, int *imin_out, int *jmin_out) {
    int N = s->N, nc = s->nc;
    double L = s->L, halfL = s->halfL, gwL = s->gwL;
    double smin = 1e30;
    int imin = 0, jmin = 1;
    for (int i = 0; i < N; i++) {
        double xi = s->x[i], yi = s->y[i], si = s->sig[i];
        if (nc <= 4) {
            for (int j = i + 1; j < N; j++) {
                double dx, dy;
                lebc_dr(xi, yi, s->x[j], s->y[j], L, halfL, gwL, &dx, &dy);
                double rmin = 0.5 * (si + s->sig[j]);
                double rat = (dx * dx + dy * dy) / (rmin * rmin);
                if (rat < smin) { smin = rat; imin = i; jmin = j; }
            }
        } else {
            int c = s->cell_of[i];
            const int *nbr = s->cell_nbr + c * 12;
            int nnbr = s->cell_nnbr[c];
            for (int m = 0; m < nnbr; m++) {
                int j = s->cell_head[nbr[m]];
                while (j != -1) {
                    if (j > i) {
                        double dx, dy;
                        lebc_dr(xi, yi, s->x[j], s->y[j], L, halfL, gwL, &dx, &dy);
                        double rmin = 0.5 * (si + s->sig[j]);
                        double rat = (dx * dx + dy * dy) / (rmin * rmin);
                        if (rat < smin) { smin = rat; imin = i; jmin = j; }
                    }
                    j = s->cell_next[j];
                }
            }
        }
    }
    if (imin_out) *imin_out = imin;
    if (jmin_out) *jmin_out = jmin;
    return sqrt(smin);
}

static double max_scale_factor(const sys_t *s) {
    return max_scale_factor_pair(s, NULL, NULL);
}

static int try_move_particle(sys_t *s, rng_t *rng, int i, double dmax) {
    const int nc = s->nc;
    const double L = s->L, gwL = s->gwL, inv_cw = s->inv_cw;
    double dx = (2.0 * rng_d(rng) - 1.0) * dmax;
    double dy = (2.0 * rng_d(rng) - 1.0) * dmax;
    double nx = s->x[i] + dx, ny = s->y[i] + dy;
    if (ny >= L) { ny -= L; nx -= gwL; }
    else if (ny < 0.0) { ny += L; nx += gwL; }
    if (nx >= L) nx -= L;
    else if (nx < 0.0) nx += L;
    if (nx >= L) nx -= L;
    else if (nx < 0.0) nx += L;
    int nix = (int)(nx * inv_cw), niy = (int)(ny * inv_cw);
    if (nix >= nc) nix = nc - 1;
    else if (nix < 0) nix = 0;
    if (niy >= nc) niy = nc - 1;
    else if (niy < 0) niy = 0;
    int newc = niy * nc + nix;
    if (!check_overlap_one(s, i, nx, ny, s->sig[i], newc)) {
        s->x[i] = nx; s->y[i] = ny;
        s->X[i] += dx; s->Y[i] += dy;
        if (newc != s->cell_of[i]) { cell_remove(s, i); cell_insert(s, i, newc); }
        return 1;
    }
    return 0;
}

/* Harmonic overlap-removal helper (used ONLY for fast initial parent setup before exact hard-disk swap MC!) */
static int remove_overlaps_soft(sys_t *s, int max_iter) {
    int N = s->N;
    double *fx = (double *)calloc((size_t)N, sizeof(double));
    double *fy = (double *)calloc((size_t)N, sizeof(double));
    double step = 0.08;
    int converged = 0;
    for (int it = 0; it < max_iter; it++) {
        memset(fx, 0, (size_t)N * sizeof(double));
        memset(fy, 0, (size_t)N * sizeof(double));
        double max_ov = 0.0;
        int n_ov = 0;
        double L = s->L, halfL = s->halfL, gwL = s->gwL;
        for (int i = 0; i < N; i++) {
            double xi = s->x[i], yi = s->y[i], si = s->sig[i];
            if (s->nc <= 4) {
                for (int j = i + 1; j < N; j++) {
                    double dx, dy;
                    lebc_dr(xi, yi, s->x[j], s->y[j], L, halfL, gwL, &dx, &dy);
                    double rmin = 0.5 * (si + s->sig[j]);
                    double r2 = dx * dx + dy * dy;
                    if (r2 < rmin * rmin) {
                        double r = sqrt(r2);
                        if (r < 1e-12) { dx = 1e-6; dy = 0.0; r = 1e-6; }
                        double ov = rmin - r;
                        if (ov / rmin > max_ov) max_ov = ov / rmin;
                        n_ov++;
                        double f = (ov < 1e-8 ? 1e-8 : ov) / r;
                        fx[i] -= f * dx; fy[i] -= f * dy;
                        fx[j] += f * dx; fy[j] += f * dy;
                    }
                }
            } else {
                int c = s->cell_of[i];
                const int *nbr = s->cell_nbr + c * 12;
                int nnbr = s->cell_nnbr[c];
                for (int m = 0; m < nnbr; m++) {
                    int j = s->cell_head[nbr[m]];
                    while (j != -1) {
                        if (j > i) {
                            double dx, dy;
                            lebc_dr(xi, yi, s->x[j], s->y[j], L, halfL, gwL, &dx, &dy);
                            double rmin = 0.5 * (si + s->sig[j]);
                            double r2 = dx * dx + dy * dy;
                            if (r2 < rmin * rmin) {
                                double r = sqrt(r2);
                                if (r < 1e-12) { dx = 1e-6; dy = 0.0; r = 1e-6; }
                                double ov = rmin - r;
                                if (ov / rmin > max_ov) max_ov = ov / rmin;
                                n_ov++;
                                double f = (ov < 1e-8 ? 1e-8 : ov) / r;
                                fx[i] -= f * dx; fy[i] -= f * dy;
                                fx[j] += f * dx; fy[j] += f * dy;
                            }
                        }
                        j = s->cell_next[j];
                    }
                }
            }
        }
        if (n_ov == 0) { converged = 1; break; }
        double max_f = 0.0;
        for (int i = 0; i < N; i++) {
            double fm = sqrt(fx[i] * fx[i] + fy[i] * fy[i]);
            if (fm > max_f) max_f = fm;
        }
        double sc = step;
        if (max_f * sc > 0.15) sc = 0.15 / max_f;
        /* Push slightly past exact touching when tiny residual overlaps remain */
        double boost = (max_ov < 1e-6 ? 1.8 : 1.0);
        for (int i = 0; i < N; i++) {
            double dx = boost * sc * fx[i];
            double dy = boost * sc * fy[i];
            double nx = s->x[i] + dx, ny = s->y[i] + dy;
            if (ny >= L) { ny -= L; nx -= gwL; }
            else if (ny < 0.0) { ny += L; nx += gwL; }
            nx = fmod_pos(nx, L);
            s->x[i] = nx; s->y[i] = ny;
            s->X[i] += dx; s->Y[i] += dy;
        }
        sys_rebuild_cells(s);
        if (it % 25 == 24 && step < 0.45) step *= 1.1;
    }
    if (!converged) {
        double mg; int ovb = check_all_overlaps_bruteforce(s, &mg);
        fprintf(stderr, "  soft_debug phi=%.5f ov_bf=%d min_gap=%.3e\n", s->phi, ovb, mg);
    }
    free(fx); free(fy);
    return converged;
}

static void compress_soft_to_phi(sys_t *s, rng_t *rng, double phi_target) {
    /* Fast, guaranteed-overlap-free initial setup up to phi_g using harmonic relaxation
     * + random swap/trans jitter; strictly followed by eq_sweeps of exact hard-disk swap MC. */
    while (s->phi < phi_target * (1.0 - 1e-12)) {
        double next_phi = s->phi + 0.025;
        if (next_phi > phi_target) next_phi = phi_target;
        double lam = sqrt(s->phi / next_phi);
        double newL = s->L * lam;
        for (int i = 0; i < s->N; i++) {
            s->x[i] = fmod_pos(s->x[i] * lam, newL);
            s->y[i] = fmod_pos(s->y[i] * lam, newL);
            s->X[i] *= lam; s->Y[i] *= lam;
        }
        s->L = newL;
        s->phi = M_PI * s->sum_sig2 / (4.0 * newL * newL);
        sys_rebuild_cells(s);
        if (!remove_overlaps_soft(s, 3000)) {
            int ok = 0;
            for (int retry = 0; retry < 12 && !ok; retry++) {
                double dj = 0.05;
                for (int i = 0; i < s->N; i++) {
                    double dx = (2.0 * rng_d(rng) - 1.0) * dj;
                    double dy = (2.0 * rng_d(rng) - 1.0) * dj;
                    double nx = fmod_pos(s->x[i] + dx, s->L);
                    double ny = fmod_pos(s->y[i] + dy, s->L);
                    s->x[i] = nx; s->y[i] = ny; s->X[i] += dx; s->Y[i] += dy;
                }
                if (retry >= 4) {
                    for (int t = 0; t < s->N / 10 + 1; t++) {
                        int a = rng_int(rng, s->N), b = rng_int(rng, s->N);
                        double tmp = s->sig[a]; s->sig[a] = s->sig[b]; s->sig[b] = tmp;
                    }
                }
                sys_rebuild_cells(s);
                ok = remove_overlaps_soft(s, 8000);
            }
            if (!ok) {
                fprintf(stderr, "FATAL: soft overlap removal failed at phi=%.6f (N=%d)\n", s->phi, s->N);
                exit(3);
            }
        }
        /* Brief swap+trans relaxation at intermediate step */
        double dmax = 0.08;
        for (int k = 0; k < 40; k++) {
            double a = mc_sweep(s, rng, dmax, 1, 0.25, NULL, NULL);
            if (k % 10 == 9) { if (a > 0.42) dmax *= 1.15; else if (a < 0.25) dmax *= 0.85; }
        }
    }
    /* Strict zero-overlap assertion */
    int N = s->N;
    for (int i = 0; i < N; i++) {
        if (check_overlap_one(s, i, s->x[i], s->y[i], s->sig[i], s->cell_of[i])) {
            fprintf(stderr, "FATAL: overlap after compress_soft_to_phi at phi=%.6f (N=%d)\n", s->phi, N);
            exit(3);
        }
    }
}

static double compress_to_phi(sys_t *s, rng_t *rng, double phi_target,
                              int do_swap, double swap_frac,
                              int sweeps_per_step, double dmax_init,
                              int allow_abort_jam) {
    double dmax = dmax_init;
    int iter = 0;
    while (s->phi < phi_target * (1.0 - 1e-12)) {
        int imin = 0, jmin = 1;
        double smax = max_scale_factor_pair(s, &imin, &jmin);
        double lam_target = sqrt(s->phi / phi_target);
        double lam_min = 1.0 / smax;
        double lam = lam_target;
        if (lam < lam_min) lam = 1.0 - 0.82 * (1.0 - lam_min);
        if (lam > 1.0) lam = 1.0;
        double newL = s->L * lam;
        for (int i = 0; i < s->N; i++) {
            s->x[i] = fmod_pos(s->x[i] * lam, newL);
            s->y[i] = fmod_pos(s->y[i] * lam, newL);
            s->X[i] *= lam;
            s->Y[i] *= lam;
        }
        s->L = newL;
        s->phi = M_PI * s->sum_sig2 / (4.0 * newL * newL);
        sys_rebuild_cells(s);
        if (s->phi >= phi_target * (1.0 - 1e-12)) break;

        /* Always locally unstick tightest pair (imin, jmin) plus neighbors, and run global sweeps periodically */
        for (int l = 0; l < 25; l++) {
            try_move_particle(s, rng, imin, dmax);
            try_move_particle(s, rng, jmin, dmax);
        }
        if (iter % 4 == 0 || smax - 1.0 < 1e-5) {
            int nsw = sweeps_per_step;
            if (nsw > 200) nsw = 200;
            double acc_sum = 0.0;
            for (int k = 0; k < nsw; k++) {
                acc_sum += mc_sweep(s, rng, dmax, do_swap, swap_frac, NULL, NULL);
                if ((k + 1) % 20 == 0) {
                    double a = acc_sum / 20.0; acc_sum = 0.0;
                    if (a > 0.42) dmax *= 1.15;
                    else if (a < 0.25) dmax *= 0.85;
                    if (dmax > 0.5 * s->sig_max) dmax = 0.5 * s->sig_max;
                    if (dmax < 1e-9) dmax = 1e-9;
                }
            }
        }
        iter++;
        if (iter > 12000 || (allow_abort_jam && smax - 1.0 < 1e-8 && iter > 300)) {
            if (allow_abort_jam) {
                fprintf(stderr, "WARN: compression jammed at phi=%.6f (target %.6f, iter=%d)\n",
                        s->phi, phi_target, iter);
                break;
            }
            fprintf(stderr, "FATAL: compression stalled at phi=%.6f (target %.6f, N=%d, iter=%d)\n",
                    s->phi, phi_target, s->N, iter);
            exit(3);
        }
    }
    return dmax;
}

static double max_shear_step(const sys_t *s, int sign, double cap) {
    int N = s->N, nc = s->nc;
    double L = s->L, halfL = s->halfL, gwL = s->gwL;
    double smin = cap;
    double d_sign = (double)sign;
    for (int i = 0; i < N; i++) {
        double xi = s->x[i], yi = s->y[i], si = s->sig[i];
        if (nc <= 4) {
            for (int j = i + 1; j < N; j++) {
                double dx, dy;
                lebc_dr(xi, yi, s->x[j], s->y[j], L, halfL, gwL, &dx, &dy);
                double rmin = 0.5 * (si + s->sig[j]);
                if (fabs(dy) >= rmin) continue;
                if ((dx * d_sign) * dy >= 0.0) continue;
                double disc = rmin * rmin - dy * dy;
                double hit = (fabs(dx) - (disc > 0.0 ? sqrt(disc) : 0.0)) / fabs(dy);
                if (hit < 0.0) hit = 0.0;
                if (hit < smin) smin = hit;
            }
        } else {
            int c = s->cell_of[i];
            const int *nbr = s->cell_nbr + c * 12;
            int nnbr = s->cell_nnbr[c];
            for (int m = 0; m < nnbr; m++) {
                int j = s->cell_head[nbr[m]];
                while (j != -1) {
                    if (j > i) {
                        double dx, dy;
                        lebc_dr(xi, yi, s->x[j], s->y[j], L, halfL, gwL, &dx, &dy);
                        double rmin = 0.5 * (si + s->sig[j]);
                        if (fabs(dy) < rmin && (dx * d_sign) * dy < 0.0) {
                            double disc = rmin * rmin - dy * dy;
                            double hit = (fabs(dx) - (disc > 0.0 ? sqrt(disc) : 0.0)) / fabs(dy);
                            if (hit < 0.0) hit = 0.0;
                            if (hit < smin) smin = hit;
                        }
                    }
                    j = s->cell_next[j];
                }
            }
        }
    }
    return smin;
}

static void apply_affine_shear(sys_t *s, double dg) {
    double L = s->L;
    s->gamma += dg;
    s->gw = gamma_wrap(s->gamma);
    for (int i = 0; i < s->N; i++) {
        s->x[i] = fmod_pos(s->x[i] + dg * s->y[i], L);
        s->X[i] += dg * s->Y[i];
    }
    sys_rebuild_cells(s);
}

static void init_random_config(sys_t *s, rng_t *rng, double phi_init) {
    gen_diameters(s, rng);
    set_box_for_phi(s, phi_init);
    int N = s->N;
    int m = (int)ceil(sqrt((double)N));
    double sp = s->L / (double)m;
    int placed = 0;
    for (int iy = 0; iy < m && placed < N; iy++) {
        for (int ix = 0; ix < m && placed < N; ix++) {
            s->x[placed] = ((double)ix + 0.5) * sp;
            s->y[placed] = ((double)iy + 0.5) * sp;
            s->X[placed] = s->x[placed];
            s->Y[placed] = s->y[placed];
            placed++;
        }
    }
    s->gamma = 0.0; s->gw = 0.0;
    sys_rebuild_cells(s);
    double smax = max_scale_factor(s);
    if (smax <= 1.0) {
        double expand = 1.05 / smax;
        s->L *= expand;
        for (int i = 0; i < N; i++) {
            s->x[i] *= expand; s->y[i] *= expand;
            s->X[i] = s->x[i]; s->Y[i] = s->y[i];
        }
        s->phi = M_PI * s->sum_sig2 / (4.0 * s->L * s->L);
        sys_rebuild_cells(s);
    }
    double dmax = 0.15;
    for (int k = 0; k < 200; k++) {
        double a = mc_sweep(s, rng, dmax, 1, 0.2, NULL, NULL);
        if (k % 20 == 19) {
            if (a > 0.45) dmax *= 1.15;
            else if (a < 0.25) dmax *= 0.85;
        }
    }
}

/* ---------- Dual-scale virial contact histogram ---------- */
/* Fine range [0, 0.004] (dh=0.0005) accurate up to Z~1000; coarse [0, 0.024] (dh=0.003) for low Z. */
#define ZBINS 8
static const double H_FINE = 0.004;
static const double H_COARSE = 0.024;

typedef struct {
    double n_samples;
    double z_fine[ZBINS], s_fine[ZBINS];
    double z_coarse[ZBINS], s_coarse[ZBINS];
} virial_acc_t;

static void virial_reset(virial_acc_t *va) { memset(va, 0, sizeof(*va)); }

static void virial_accum(const sys_t *s, virial_acc_t *va) {
    int N = s->N, nc = s->nc;
    double L = s->L, halfL = s->halfL, gwL = s->gwL;
    double inv_df = (double)ZBINS / H_FINE;
    double inv_dc = (double)ZBINS / H_COARSE;
    for (int i = 0; i < N; i++) {
        double xi = s->x[i], yi = s->y[i], si = s->sig[i];
        if (nc <= 4) {
            for (int j = i + 1; j < N; j++) {
                double dx, dy;
                lebc_dr(xi, yi, s->x[j], s->y[j], L, halfL, gwL, &dx, &dy);
                double rmin = 0.5 * (si + s->sig[j]);
                double rmax = rmin * (1.0 + H_COARSE);
                double r2 = dx * dx + dy * dy;
                if (r2 < rmax * rmax) {
                    double r = sqrt(r2);
                    double h = r / rmin - 1.0;
                    double w = -(dx * dy) / (r * rmin);
                    int bc = (int)(h * inv_dc);
                    if (bc >= 0 && bc < ZBINS) {
                        va->z_coarse[bc] += 1.0;
                        va->s_coarse[bc] += w;
                    }
                    if (h < H_FINE) {
                        int bf = (int)(h * inv_df);
                        if (bf >= 0 && bf < ZBINS) {
                            va->z_fine[bf] += 1.0;
                            va->s_fine[bf] += w;
                        }
                    }
                }
            }
        } else {
            int c = s->cell_of[i];
            const int *nbr = s->cell_nbr + c * 12;
            int nnbr = s->cell_nnbr[c];
            for (int m = 0; m < nnbr; m++) {
                int j = s->cell_head[nbr[m]];
                while (j != -1) {
                    if (j > i) {
                        double dx, dy;
                        lebc_dr(xi, yi, s->x[j], s->y[j], L, halfL, gwL, &dx, &dy);
                        double rmin = 0.5 * (si + s->sig[j]);
                        double rmax = rmin * (1.0 + H_COARSE);
                        double r2 = dx * dx + dy * dy;
                        if (r2 < rmax * rmax) {
                            double r = sqrt(r2);
                            double h = r / rmin - 1.0;
                            double w = -(dx * dy) / (r * rmin);
                            int bc = (int)(h * inv_dc);
                            if (bc >= 0 && bc < ZBINS) {
                                va->z_coarse[bc] += 1.0;
                                va->s_coarse[bc] += w;
                            }
                            if (h < H_FINE) {
                                int bf = (int)(h * inv_df);
                                if (bf >= 0 && bf < ZBINS) {
                                    va->z_fine[bf] += 1.0;
                                    va->s_fine[bf] += w;
                                }
                            }
                        }
                    }
                    j = s->cell_next[j];
                }
            }
        }
    }
    va->n_samples += 1.0;
}

static void virial_extract(const virial_acc_t *va, int N, double *Z_out, double *S_out) {
    if (va->n_samples <= 0.0) { *Z_out = 0.0; *S_out = 0.0; return; }
    /* Choose fine scale if first 4 bins each have >= 15 counts */
    int use_fine = 1;
    for (int b = 0; b < 4; b++) {
        if (va->z_fine[b] < 15.0) { use_fine = 0; break; }
    }
    const double *zh = (use_fine ? va->z_fine : va->z_coarse);
    const double *sh = (use_fine ? va->s_fine : va->s_coarse);
    double dh = (use_fine ? H_FINE : H_COARSE) / (double)ZBINS;
    int nb = 4;
    /* Log-linear extrapolation for Z (exact for exponential gap density e^{-c Z h}) */
    double sx = 0.0, sx2 = 0.0, sly = 0.0, sxly = 0.0, sys = 0.0, sxys = 0.0;
    int ok_log = 1;
    for (int b = 0; b < nb; b++) {
        double h = ((double)b + 0.5) * dh;
        double yz = (zh[b] / va->n_samples) / ((double)N * dh);
        double ys = (sh[b] / va->n_samples) / ((double)N * dh);
        if (yz <= 0.0) ok_log = 0;
        else { double ly = log(yz); sly += ly; sxly += h * ly; }
        sx += h; sx2 += h * h;
        sys += ys; sxys += h * ys;
    }
    double denom = (double)nb * sx2 - sx * sx;
    double az;
    if (ok_log) {
        double a_log = (sx2 * sly - sx * sxly) / denom;
        az = exp(a_log);
    } else {
        double syz = 0.0, sxyz = 0.0;
        for (int b = 0; b < nb; b++) {
            double h = ((double)b + 0.5) * dh;
            double yz = (zh[b] / va->n_samples) / ((double)N * dh);
            syz += yz; sxyz += h * yz;
        }
        az = (sx2 * syz - sx * sxyz) / denom;
    }
    double as = (sx2 * sys - sx * sxys) / denom;
    if (az < 0.0) az = 0.0;
    *Z_out = 1.0 + 0.5 * az;
    *S_out = as;
}

static void virtual_virial(const sys_t *s, double eps_v, double eps_s,
                           double *ov_c_out, double *ov_sp_out, double *ov_sm_out) {
    int N = s->N;
    double L = s->L, halfL = s->halfL, gwL = s->gwL;
    int ov_c = 0, ov_sp = 0, ov_sm = 0;
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            double dx, dy;
            lebc_dr(s->x[i], s->y[i], s->x[j], s->y[j], L, halfL, gwL, &dx, &dy);
            double rmin = 0.5 * (s->sig[i] + s->sig[j]);
            double r2 = dx * dx + dy * dy;
            double rc = rmin * (1.0 + eps_v);
            if (r2 < rc * rc) ov_c = 1;
            double dxp = dx + eps_s * dy;
            if (dxp * dxp + dy * dy < rmin * rmin) ov_sp = 1;
            double dxm = dx - eps_s * dy;
            if (dxm * dxm + dy * dy < rmin * rmin) ov_sm = 1;
        }
    }
    *ov_c_out = (double)ov_c;
    *ov_sp_out = (double)ov_sp;
    *ov_sm_out = (double)ov_sm;
}

/* ---------- Hexatic order |Psi_6| and strict crystalline fraction (|psi6_i|>0.90) ---------- */
static void compute_psi6(const sys_t *s, double *psi6_glob, double *fcryst90) {
    int N = s->N, nc = s->nc;
    double L = s->L, halfL = s->halfL, gwL = s->gwL;
    double sum_re = 0.0, sum_im = 0.0;
    int ncryst = 0;
    for (int i = 0; i < N; i++) {
        double ri = 0.0, ii = 0.0;
        int cnt = 0;
        double xi = s->x[i], yi = s->y[i], si = s->sig[i];
        if (nc <= 4) {
            for (int j = 0; j < N; j++) {
                if (j == i) continue;
                double dx, dy;
                lebc_dr(xi, yi, s->x[j], s->y[j], L, halfL, gwL, &dx, &dy);
                double rcut = 1.45 * 0.5 * (si + s->sig[j]);
                if (dx * dx + dy * dy < rcut * rcut) {
                    double th = atan2(dy, dx);
                    ri += cos(6.0 * th); ii += sin(6.0 * th); cnt++;
                }
            }
        } else {
            int c = s->cell_of[i];
            const int *nbr = s->cell_nbr + c * 12;
            int nnbr = s->cell_nnbr[c];
            for (int m = 0; m < nnbr; m++) {
                int j = s->cell_head[nbr[m]];
                while (j != -1) {
                    if (j != i) {
                        double dx, dy;
                        lebc_dr(xi, yi, s->x[j], s->y[j], L, halfL, gwL, &dx, &dy);
                        double rcut = 1.45 * 0.5 * (si + s->sig[j]);
                        if (dx * dx + dy * dy < rcut * rcut) {
                            double th = atan2(dy, dx);
                            ri += cos(6.0 * th); ii += sin(6.0 * th); cnt++;
                        }
                    }
                    j = s->cell_next[j];
                }
            }
        }
        if (cnt > 0) {
            ri /= (double)cnt; ii /= (double)cnt;
            sum_re += ri; sum_im += ii;
            if (ri * ri + ii * ii > 0.81) ncryst++; /* |psi6_i| > 0.90 */
        }
    }
    *psi6_glob = sqrt(sum_re * sum_re + sum_im * sum_im) / (double)N;
    *fcryst90 = (double)ncryst / (double)N;
}

/* ---------- Neighbor list ---------- */
typedef struct {
    int N;
    int *offset;
    int *nbr;
    int cap;
    int total;
} nlist_t;

static void nlist_init(nlist_t *nl, int N) {
    nl->N = N;
    nl->offset = (int *)malloc((size_t)(N + 1) * sizeof(int));
    nl->cap = N * 24;
    nl->nbr = (int *)malloc((size_t)nl->cap * sizeof(int));
    nl->total = 0;
}

static void nlist_free(nlist_t *nl) {
    free(nl->offset); free(nl->nbr);
    memset(nl, 0, sizeof(*nl));
}

static void nlist_build_2sig(const sys_t *s, double rcut, nlist_t *nl) {
    int N = s->N, nc = s->nc;
    double L = s->L, halfL = s->halfL, gwL = s->gwL;
    double rcut2 = rcut * rcut;
    int pos = 0;
    int rad = (int)ceil(rcut * s->inv_cw);
    if (2 * rad + 2 >= nc) {
        for (int i = 0; i < N; i++) {
            nl->offset[i] = pos;
            double xi = s->x[i], yi = s->y[i];
            for (int j = 0; j < N; j++) {
                if (j == i) continue;
                double dx, dy;
                lebc_dr(xi, yi, s->x[j], s->y[j], L, halfL, gwL, &dx, &dy);
                if (dx * dx + dy * dy < rcut2) {
                    if (pos >= nl->cap) {
                        nl->cap *= 2;
                        nl->nbr = (int *)realloc(nl->nbr, (size_t)nl->cap * sizeof(int));
                    }
                    nl->nbr[pos++] = j;
                }
            }
        }
    } else {
        double shift = gwL * s->inv_cw;
        for (int i = 0; i < N; i++) {
            nl->offset[i] = pos;
            double xi = s->x[i], yi = s->y[i];
            int c = s->cell_of[i];
            int ix = c % nc, iy = c / nc;
            for (int dyc = -rad; dyc <= rad; dyc++) {
                int jy = iy + dyc;
                int sy = 0;
                if (jy < 0) { jy += nc; sy = -1; }
                else if (jy >= nc) { jy -= nc; sy = 1; }
                int row = jy * nc;
                int lo, hi;
                if (sy == 0) { lo = ix - rad; hi = ix + rad; }
                else {
                    lo = (int)floor((double)ix - (double)sy * shift) - rad;
                    hi = lo + 2 * rad + 1;
                }
                for (int tx = lo; tx <= hi; tx++) {
                    int jx = tx % nc; if (jx < 0) jx += nc;
                    int j = s->cell_head[row + jx];
                    while (j != -1) {
                        if (j != i) {
                            double dx, dy;
                            lebc_dr(xi, yi, s->x[j], s->y[j], L, halfL, gwL, &dx, &dy);
                            if (dx * dx + dy * dy < rcut2) {
                                if (pos >= nl->cap) {
                                    nl->cap *= 2;
                                    nl->nbr = (int *)realloc(nl->nbr, (size_t)nl->cap * sizeof(int));
                                }
                                nl->nbr[pos++] = j;
                            }
                        }
                        j = s->cell_next[j];
                    }
                }
            }
        }
    }
    nl->offset[N] = pos;
    nl->total = pos;
}

static double bond_fraction(const sys_t *s0, const nlist_t *nl0, const sys_t *s1, double rcut) {
    int N = s0->N;
    double rcut2 = rcut * rcut;
    int kept = 0, tot = 0;
    for (int i = 0; i < N; i++) {
        for (int p = nl0->offset[i]; p < nl0->offset[i + 1]; p++) {
            int j = nl0->nbr[p];
            if (j <= i) continue;
            tot++;
            double dx, dy;
            lebc_dr(s1->x[i], s1->y[i], s1->x[j], s1->y[j], s1->L, s1->halfL, s1->gwL, &dx, &dy);
            if (dx * dx + dy * dy < rcut2) kept++;
        }
    }
    return (tot > 0 ? (double)kept / (double)tot : 0.0);
}

/* ---------- Cluster & topological LEBC wrapping analysis ---------- */
#define N_CHIST 16 /* log2 bins: [1], [2], [3..4], [5..8], ... up to 32768 */

typedef struct {
    double f_act;
    double s_max;
    double s_mean_all;
    double s_mean_nonspan;
    int n_clusters;
    int spans;
    double l_max;
    double rg_weight;
    double num_s2rg2;
    double den_s2;
} cluster_res_t;

static void analyze_clusters(const sys_t *s, const nlist_t *nl,
                             const uint8_t *active,
                             int *visited, int *queue,
                             double *ux, double *uy,
                             double *chist_opt,
                             cluster_res_t *res) {
    memset(res, 0, sizeof(*res));
    int N = s->N;
    double L = s->L, halfL = s->halfL, gwL = s->gwL;
    int n_act = 0;
    for (int i = 0; i < N; i++) {
        visited[i] = 0;
        if (active[i]) n_act++;
    }
    res->f_act = (double)n_act / (double)N;
    if (n_act == 0) return;

    double sum_s = 0.0, sum_s2 = 0.0, sum_s2_ns = 0.0, sum_s_ns = 0.0;
    double sum_s2rg2 = 0.0;
    int smax = 0;
    double lmax = 0.0;
    int any_span = 0;
    int ncl = 0;

    for (int i = 0; i < N; i++) {
        if (!active[i] || visited[i]) continue;
        ncl++;
        int head = 0, tail = 0;
        visited[i] = ncl;
        queue[tail++] = i;
        ux[i] = 0.0; uy[i] = 0.0;
        int cspan = 0;
        double minx = 0.0, maxx = 0.0, miny = 0.0, maxy = 0.0;
        double cx = 0.0, cy = 0.0;
        while (head < tail) {
            int u = queue[head++];
            double xu = ux[u], yu = uy[u];
            if (xu < minx) minx = xu;
            if (xu > maxx) maxx = xu;
            if (yu < miny) miny = yu;
            if (yu > maxy) maxy = yu;
            cx += xu; cy += yu;
            for (int p = nl->offset[u]; p < nl->offset[u + 1]; p++) {
                int v = nl->nbr[p];
                if (!active[v]) continue;
                double dx, dy;
                lebc_dr(s->x[u], s->y[u], s->x[v], s->y[v], L, halfL, gwL, &dx, &dy);
                double nx = xu + dx, ny = yu + dy;
                if (!visited[v]) {
                    visited[v] = ncl;
                    ux[v] = nx; uy[v] = ny;
                    queue[tail++] = v;
                } else if (visited[v] == ncl) {
                    double ddx = nx - ux[v], ddy = ny - uy[v];
                    if (ddx * ddx + ddy * ddy > 0.25 * L * L) cspan = 1;
                }
            }
        }
        int sz = tail;
        if (chist_opt) {
            int b = 0; int t = sz;
            while (t > 1 && b < N_CHIST - 1) { t >>= 1; b++; }
            chist_opt[b] += 1.0;
        }
        cx /= (double)sz; cy /= (double)sz;
        double rg2 = 0.0;
        for (int k = 0; k < sz; k++) {
            int v = queue[k];
            double dx = ux[v] - cx, dy = uy[v] - cy;
            rg2 += dx * dx + dy * dy;
        }
        rg2 /= (double)sz;
        double lx = maxx - minx, ly = maxy - miny;
        double lc = (lx > ly ? lx : ly);
        if (lc > lmax) lmax = lc;
        if (lc >= L * 0.99) cspan = 1;
        if (cspan) any_span = 1;
        if (sz > smax) smax = sz;
        double ds = (double)sz;
        sum_s += ds; sum_s2 += ds * ds; sum_s2rg2 += ds * ds * rg2;
        if (!cspan) { sum_s_ns += ds; sum_s2_ns += ds * ds; }
    }
    res->s_max = (double)smax;
    res->s_mean_all = (sum_s > 0.0 ? sum_s2 / sum_s : 0.0);
    res->s_mean_nonspan = (sum_s_ns > 0.0 ? sum_s2_ns / sum_s_ns : 0.0);
    res->n_clusters = ncl;
    res->spans = any_span;
    res->l_max = lmax;
    res->num_s2rg2 = sum_s2rg2;
    res->den_s2 = sum_s2;
    res->rg_weight = (sum_s2 > 0.0 ? sqrt(sum_s2rg2 / sum_s2) : 0.0);
    (void)sum_s_ns;
}

/* ---------- Structure factor S(q) ---------- */
static void compute_Sq_modes(const sys_t *s, const double *f,
                             double *Sq_y1, double *Sq_y2, double *Sq_x1, double *var_out) {
    int N = s->N;
    double mean = 0.0;
    for (int i = 0; i < N; i++) mean += f[i];
    mean /= (double)N;
    double var = 0.0;
    for (int i = 0; i < N; i++) { double d = f[i] - mean; var += d * d; }
    var /= (double)N;
    *var_out = var;
    if (var <= 1e-30) { *Sq_y1 = 0.0; *Sq_y2 = 0.0; *Sq_x1 = 0.0; return; }
    double q1 = 2.0 * M_PI / s->L;
    double q2 = 4.0 * M_PI / s->L;
    double cy1 = 0.0, sy1 = 0.0, cy2 = 0.0, sy2 = 0.0, cx1 = 0.0, sx1 = 0.0;
    double kx = q1, ky = -s->gw * q1;
    for (int i = 0; i < N; i++) {
        double df = f[i] - mean;
        double py1 = q1 * s->y[i]; cy1 += df * cos(py1); sy1 += df * sin(py1);
        double py2 = q2 * s->y[i]; cy2 += df * cos(py2); sy2 += df * sin(py2);
        double px1 = kx * s->x[i] + ky * s->y[i]; cx1 += df * cos(px1); sx1 += df * sin(px1);
    }
    double norm = (double)N * var;
    *Sq_y1 = (cy1 * cy1 + sy1 * sy1) / norm;
    *Sq_y2 = (cy2 * cy2 + sy2 * sy2) / norm;
    *Sq_x1 = (cx1 * cx1 + sx1 * sx1) / norm;
}

/* ---------- Radial spatial correlation C(r) of a scalar field ---------- */
#define N_CBINS 24
static const double C_DR = 0.8;

static void accum_corr_r(const sys_t *s, const double *f, double *num, double *den) {
    int N = s->N;
    double mean = 0.0;
    for (int i = 0; i < N; i++) mean += f[i];
    mean /= (double)N;
    double var = 0.0;
    for (int i = 0; i < N; i++) { double d = f[i] - mean; var += d * d; }
    var /= (double)N;
    if (var <= 1e-28) return;
    double inv_var = 1.0 / var;
    double L = s->L, halfL = s->halfL, gwL = s->gwL;
    double rmax = halfL;
    if (rmax > N_CBINS * C_DR) rmax = N_CBINS * C_DR;
    double rmax2 = rmax * rmax;
    double inv_dr = 1.0 / C_DR;
    int stride = (N > 512 ? 2 : 1); /* subsample source centers slightly for N>=1024 */
    for (int i = 0; i < N; i += stride) {
        double dfi = f[i] - mean;
        double xi = s->x[i], yi = s->y[i];
        for (int j = i + 1; j < N; j++) {
            double dx, dy;
            lebc_dr(xi, yi, s->x[j], s->y[j], L, halfL, gwL, &dx, &dy);
            double r2 = dx * dx + dy * dy;
            if (r2 < rmax2) {
                int b = (int)(sqrt(r2) * inv_dr);
                if (b >= 0 && b < N_CBINS) {
                    num[b] += dfi * (f[j] - mean) * inv_var;
                    den[b] += 1.0;
                }
            }
        }
    }
}

/* ---------- Falk-Langer D^2_min & cage-relative displacement ---------- */
static void compute_d2min_cr(const sys_t *s_prev, const nlist_t *nl,
                             const double *Xp, const double *Yp,
                             const double *Xc, const double *Yc,
                             double dgamma_step,
                             double *d2min_out, double *du_cr_out) {
    int N = s_prev->N;
    double L = s_prev->L, halfL = s_prev->halfL, gwL = s_prev->gwL;
    for (int i = 0; i < N; i++) {
        double uix = Xc[i] - Xp[i] - dgamma_step * Yp[i];
        double uiy = Yc[i] - Yp[i];
        int p0 = nl->offset[i], p1 = nl->offset[i + 1];
        int nn = p1 - p0;
        if (nn < 3) { d2min_out[i] = 0.0; du_cr_out[i] = 0.0; continue; }
        double sum_ux = 0.0, sum_uy = 0.0;
        double A00 = 0.0, A01 = 0.0, A11 = 0.0;
        double X00 = 0.0, X01 = 0.0, X10 = 0.0, X11 = 0.0;
        for (int p = p0; p < p1; p++) {
            int j = nl->nbr[p];
            double dx0, dy0;
            lebc_dr(s_prev->x[i], s_prev->y[i], s_prev->x[j], s_prev->y[j], L, halfL, gwL, &dx0, &dy0);
            double ujx = Xc[j] - Xp[j] - dgamma_step * Yp[j];
            double ujy = Yc[j] - Yp[j];
            sum_ux += ujx; sum_uy += ujy;
            double dx1 = dx0 + (ujx - uix);
            double dy1 = dy0 + (ujy - uiy);
            A00 += dx0 * dx0; A01 += dx0 * dy0; A11 += dy0 * dy0;
            X00 += dx1 * dx0; X01 += dx1 * dy0;
            X10 += dy1 * dx0; X11 += dy1 * dy0;
        }
        double du_x = uix - sum_ux / (double)nn;
        double du_y = uiy - sum_uy / (double)nn;
        du_cr_out[i] = sqrt(du_x * du_x + du_y * du_y);

        double det = A00 * A11 - A01 * A01;
        if (fabs(det) < 1e-12) { d2min_out[i] = du_x * du_x + du_y * du_y; continue; }
        double inv00 = A11 / det, inv01 = -A01 / det, inv11 = A00 / det;
        double F00 = X00 * inv00 + X01 * inv01;
        double F01 = X00 * inv01 + X01 * inv11;
        double F10 = X10 * inv00 + X11 * inv01;
        double F11 = X10 * inv01 + X11 * inv11;
        double d2 = 0.0;
        for (int p = p0; p < p1; p++) {
            int j = nl->nbr[p];
            double dx0, dy0;
            lebc_dr(s_prev->x[i], s_prev->y[i], s_prev->x[j], s_prev->y[j], L, halfL, gwL, &dx0, &dy0);
            double ujx = Xc[j] - Xp[j] - dgamma_step * Yp[j];
            double ujy = Yc[j] - Yp[j];
            double dx1 = dx0 + (ujx - uix);
            double dy1 = dy0 + (ujy - uiy);
            double rx = dx1 - (F00 * dx0 + F01 * dy0);
            double ry = dy1 - (F10 * dx0 + F11 * dy0);
            d2 += rx * rx + ry * ry;
        }
        d2min_out[i] = d2 / (double)nn;
    }
}

/* ---------- Helper: cage-relative Delta ---------- */
static void compute_delta_cr_vec(int N, const nlist_t *nl,
                                 const double *Xa, const double *Ya,
                                 const double *Xb, const double *Yb,
                                 double *di2_out, double *D_out) {
    double sum = 0.0;
    for (int i = 0; i < N; i++) {
        double rx = Xa[i] - Xb[i];
        double ry = Ya[i] - Yb[i];
        int p0 = nl->offset[i], p1 = nl->offset[i + 1];
        int nn = p1 - p0;
        if (nn > 0) {
            double sx = 0.0, sy = 0.0;
            for (int p = p0; p < p1; p++) {
                int j = nl->nbr[p];
                sx += Xa[j] - Xb[j];
                sy += Ya[j] - Yb[j];
            }
            rx -= sx / (double)nn;
            ry -= sy / (double)nn;
        }
        double d2 = rx * rx + ry * ry;
        di2_out[i] = d2;
        sum += d2;
    }
    *D_out = sum / (double)N;
}

/* ---------- Overlap-free shear stepper ---------- */
static void shear_clone_to(sys_t *s, rng_t *rng, double gamma_target,
                           int sweeps_total, double dmax_cap, double dg_sub_cap,
                           double *dmax_io) {
    double dg_total = gamma_target - s->gamma;
    if (fabs(dg_total) < 1e-15) return;
    int sign = (dg_total > 0.0 ? 1 : -1);
    double rem = fabs(dg_total);
    double dmax = *dmax_io;
    int sweeps_done = 0;
    int sub_iter = 0;
    while (rem > 1e-14) {
        double cap = (rem < dg_sub_cap ? rem : dg_sub_cap);
        double smax = max_shear_step(s, sign, cap);
        double step;
        int need_extra_relax = 0;
        if (smax >= cap) step = cap;
        else {
            step = 0.6 * smax;
            if (step < 1e-12) { step = 0.0; need_extra_relax = 1; }
        }
        if (step > 0.0) {
            apply_affine_shear(s, (double)sign * step);
            rem -= step;
        }
        int nsw = 0;
        if (need_extra_relax) nsw = 20;
        else {
            int target_done = (int)llround((double)sweeps_total * (1.0 - rem / fabs(dg_total)));
            nsw = target_done - sweeps_done;
            if (nsw < 2 && rem > 1e-14) nsw = 2;
        }
        double acc = 0.0; int nacc = 0;
        for (int k = 0; k < nsw; k++) {
            acc += mc_sweep(s, rng, dmax, 0, 0.0, NULL, NULL);
            nacc++;
            if (nacc == 25) {
                double a = acc / 25.0; acc = 0.0; nacc = 0;
                if (a > 0.42) dmax *= 1.15;
                else if (a < 0.25) dmax *= 0.85;
                if (dmax > dmax_cap) dmax = dmax_cap;
                if (dmax < 1e-9) dmax = 1e-9;
            }
        }
        if (nacc > 0) {
            double a = acc / (double)nacc;
            if (a > 0.42) dmax *= 1.05;
            else if (a < 0.25) dmax *= 0.95;
            if (dmax > dmax_cap) dmax = dmax_cap;
            if (dmax < 1e-9) dmax = 1e-9;
        }
        sweeps_done += nsw;
        sub_iter++;
        if (sub_iter > 200000) {
            fprintf(stderr, "WARN: shear_clone_to stalled at gamma=%.6f (target %.6f, rem=%.3e)\n",
                    s->gamma, gamma_target, rem);
            break;
        }
    }
    *dmax_io = dmax;
}

/* ---------- Equilibrate parent at phi_g using swap MC ---------- */
static double equilibrate_parent(sys_t *parent, rng_t *rng, double phi_g,
                                 int eq_sweeps, double swap_frac,
                                 double *Z_out, double *psi6_out, double *fcryst90_out,
                                 double *bond_kept_out, double *csig_out, double *msd_out) {
    init_random_config(parent, rng, 0.55);
    compress_soft_to_phi(parent, rng, phi_g);
    double dmax = 0.08;
    int tune_sw = (eq_sweeps / 5 > 500 ? eq_sweeps / 5 : 500);
    if (tune_sw > 4000) tune_sw = 4000;
    double acc_t = 0.0, acc_s = 0.0;
    for (int k = 0; k < tune_sw; k++) {
        double a = mc_sweep(parent, rng, dmax, 1, swap_frac, &acc_t, &acc_s);
        if ((k + 1) % 50 == 0) {
            if (a > 0.42) dmax *= 1.15;
            else if (a < 0.25) dmax *= 0.85;
            if (dmax > 0.5 * parent->sig_max) dmax = 0.5 * parent->sig_max;
            if (dmax < 1e-6) dmax = 1e-6;
        }
    }
    sys_t snap;
    memset(&snap, 0, sizeof(snap));
    nlist_t nl;
    nlist_init(&nl, parent->N);
    int half = eq_sweeps / 2;
    virial_acc_t va;
    virial_reset(&va);
    double bkept = 1.0, csig = 1.0, msd = 0.0;
    for (int k = 0; k < eq_sweeps; k++) {
        if (k == half) {
            sys_copy(&snap, parent);
            nlist_build_2sig(&snap, 1.5, &nl);
        }
        mc_sweep(parent, rng, dmax, 1, swap_frac, &acc_t, &acc_s);
        if (k >= half && (k - half) % 25 == 0) virial_accum(parent, &va);
    }
    if (eq_sweeps >= 2) {
        bkept = bond_fraction(&snap, &nl, parent, 1.5);
        double num = 0.0, den = 0.0, m = 0.0;
        for (int i = 0; i < parent->N; i++) {
            double dx = parent->X[i] - snap.X[i];
            double dy = parent->Y[i] - snap.Y[i];
            m += dx * dx + dy * dy;
            double d0 = snap.sig[i] - 1.0;
            double d1 = parent->sig[i] - 1.0;
            num += d0 * d1; den += d0 * d0;
        }
        msd = m / (double)parent->N;
        csig = (den > 1e-30 ? num / den : 0.0);
    }
    double Z, S;
    virial_extract(&va, parent->N, &Z, &S);
    double p6, fc90;
    compute_psi6(parent, &p6, &fc90);
    if (Z_out) *Z_out = Z;
    if (psi6_out) *psi6_out = p6;
    if (fcryst90_out) *fcryst90_out = fc90;
    if (bond_kept_out) *bond_kept_out = bkept;
    if (csig_out) *csig_out = csig;
    if (msd_out) *msd_out = msd;
    sys_free(&snap);
    nlist_free(&nl);
    return dmax;
}

/* ---------- Unit tests ---------- */
static int run_tests(void) {
    printf("=== Running unit tests for hd_shear v2 ===\n");
    rng_t rng; rng_seed(&rng, 42);
    int fail = 0;

    /* Test 1: Precomputed LEBC cell-list vs brute force */
    int sizes[3] = {64, 128, 256};
    double gammas[5] = {0.0, 0.23, 0.50, 0.87, 1.37};
    for (int si = 0; si < 3; si++) {
        sys_t s; sys_alloc(&s, sizes[si]);
        init_random_config(&s, &rng, 0.65);
        for (int gi = 0; gi < 5; gi++) {
            s.gamma = gammas[gi]; s.gw = gamma_wrap(s.gamma);
            sys_rebuild_cells(&s);
            int mism = 0;
            for (int t = 0; t < 500; t++) {
                int i = rng_int(&rng, s.N);
                double nx = fmod_pos(s.x[i] + (2.0 * rng_d(&rng) - 1.0) * 1.5, s.L);
                double ny = fmod_pos(s.y[i] + (2.0 * rng_d(&rng) - 1.0) * 1.5, s.L);
                int nix = (int)(nx * s.inv_cw); if (nix >= s.nc) nix = s.nc - 1;
                int niy = (int)(ny * s.inv_cw); if (niy >= s.nc) niy = s.nc - 1;
                int c_res = check_overlap_one(&s, i, nx, ny, s.sig[i], niy * s.nc + nix);
                int b_res = 0;
                for (int j = 0; j < s.N; j++) {
                    if (j == i) continue;
                    double dx, dy;
                    lebc_dr(nx, ny, s.x[j], s.y[j], s.L, s.halfL, s.gwL, &dx, &dy);
                    double rmin = 0.5 * (s.sig[i] + s.sig[j]);
                    if (dx * dx + dy * dy < rmin * rmin) { b_res = 1; break; }
                }
                if (c_res != b_res) mism++;
            }
            if (mism > 0) { printf("FAIL Test 1: N=%d gamma=%.2f mism=%d\n", sizes[si], gammas[gi], mism); fail++; }
        }
        sys_free(&s);
    }
    if (!fail) printf("PASS Test 1: Precomputed LEBC cell-list matches brute force (7500 checks)\n");

    /* Test 2: High-stress contact histogram Z and sigma_xy vs Eppenga-Frenkel virtual scaling/shear */
    {
        sys_t s; sys_alloc(&s, 128);
        double Zeq, p6, fc, bk, cs, msd;
        double dmax = equilibrate_parent(&s, &rng, 0.82, 20000, 0.2, &Zeq, &p6, &fc, &bk, &cs, &msd);
        dmax = compress_to_phi(&s, &rng, 0.84, 0, 0.0, 20, dmax, 0);
        shear_clone_to(&s, &rng, 0.06, 4000, 0.2, 0.001, &dmax);
        double mg; int ov = check_all_overlaps_bruteforce(&s, &mg);
        virial_acc_t va; virial_reset(&va);
        double vc = 0.0, vp = 0.0, vm = 0.0;
        double eps_v = 5e-5, eps_s = 5e-5;
        int nsamp = 30000;
        for (int k = 0; k < nsamp; k++) {
            for (int m = 0; m < 4; m++) mc_sweep(&s, &rng, dmax, 0, 0.0, NULL, NULL);
            virial_accum(&s, &va);
            double tc, tp, tm;
            virtual_virial(&s, eps_v, eps_s, &tc, &tp, &tm);
            vc += tc; vp += tp; vm += tm;
        }
        double Z_h, S_h; virial_extract(&va, s.N, &Z_h, &S_h);
        double pc = vc / nsamp, pp = vp / nsamp, pm = vm / nsamp;
        double Z_v = 1.0 + (-log(1.0 - pc)) / (2.0 * s.N * eps_v);
        /* One-sided virtual overlap detects closing pairs only: S = (P_ov(+e) - P_ov(-e)) / (N * e) */
        double S_v = ((-log(1.0 - pp)) - (-log(1.0 - pm))) / (s.N * eps_s);
        printf("Test 2 (N=128 phi=0.84 gamma=0.06): Z_hist=%.3f Z_virt=%.3f (pc=%.3f) | S_hist=%.3f S_virt=%.3f (pp=%.3f pm=%.3f) | ov=%d\n",
               Z_h, Z_v, pc, S_h, S_v, pp, pm, ov);
        if (ov) fail++;
        if (fabs(Z_h - Z_v) / Z_v > 0.05) { printf("FAIL Test 2 Z mismatch\n"); fail++; }
        if (fabs(S_h - S_v) / fabs(S_v) > 0.12) { printf("FAIL Test 2 S mismatch\n"); fail++; }
        sys_free(&s);
    }

    /* Test 3: Eq benchmark & swap equilibration metrics at phi_g=0.820 */
    {
        sys_t s; sys_alloc(&s, 256);
        double Zeq, p6, fc90, bk, cs, msd;
        double dmax = equilibrate_parent(&s, &rng, 0.820, 40000, 0.2, &Zeq, &p6, &fc90, &bk, &cs, &msd);
        printf("Test 3 (N=256 phi=0.820 eq=40k): Z_eq=%.2f |psi6|=%.4f fcryst90=%.4f bond_kept=%.4f C_sig=%.4f MSD=%.4f\n",
               Zeq, p6, fc90, bk, cs, msd);
        shear_clone_to(&s, &rng, 0.20, 2000, 0.2, 0.001, &dmax);
        double mg; int ov = check_all_overlaps_bruteforce(&s, &mg);
        printf("Test 3 after shear gamma=0.20: ov=%d min_gap=%.3e\n", ov, mg);
        if (ov) fail++;
        sys_free(&s);
    }

    /* Test 4: Uniform shift invariance */
    {
        sys_t s; sys_alloc(&s, 64);
        init_random_config(&s, &rng, 0.65);
        nlist_t nl; nlist_init(&nl, s.N); nlist_build_2sig(&s, 2.0, &nl);
        double *Xb = (double *)malloc((size_t)s.N * sizeof(double));
        double *Yb = (double *)malloc((size_t)s.N * sizeof(double));
        double *di2 = (double *)malloc((size_t)s.N * sizeof(double));
        for (int i = 0; i < s.N; i++) { Xb[i] = s.X[i] + 3.14; Yb[i] = s.Y[i] - 2.71; }
        double d2_cr; compute_delta_cr_vec(s.N, &nl, s.X, s.Y, Xb, Yb, di2, &d2_cr);
        printf("Test 4 (uniform shift invariance): d2_cr=%.3e\n", d2_cr);
        if (d2_cr > 1e-24) fail++;
        free(Xb); free(Yb); free(di2); nlist_free(&nl); sys_free(&s);
    }

    printf("=== Unit tests finished: %d failures ===\n", fail);
    return fail;
}

/* ---------- Swap MC Equilibration convergence check ---------- */
static int run_eq_check(int N, double phi_g, int n_samples, uint64_t seed) {
    printf("# mode=eq_check N=%d phi_g=%.4f n_samples=%d seed=%llu\n", N, phi_g, n_samples, (unsigned long long)seed);
    printf("eq_sweeps Z psi6 fcryst90 bond_kept C_sig MSD\n");
    int eqs[] = {5000, 15000, 40000, 100000};
    for (int ei = 0; ei < 4; ei++) {
        double sz = 0, sp = 0, sf = 0, sb = 0, sc = 0, sm = 0;
        for (int sidx = 0; sidx < n_samples; sidx++) {
            rng_t rng; rng_seed(&rng, seed + (uint64_t)sidx * 100003ULL + (uint64_t)ei * 997ULL);
            sys_t parent; sys_alloc(&parent, N);
            double Z, p6, fc, bk, cs, msd;
            equilibrate_parent(&parent, &rng, phi_g, eqs[ei], 0.2, &Z, &p6, &fc, &bk, &cs, &msd);
            sz += Z; sp += p6; sf += fc; sb += bk; sc += cs; sm += msd;
            sys_free(&parent);
        }
        printf("%d %.3f %.4f %.4f %.4f %.4f %.4f\n",
               eqs[ei], sz / n_samples, sp / n_samples, sf / n_samples,
               sb / n_samples, sc / n_samples, sm / n_samples);
        fflush(stdout);
    }
    return 0;
}

/* ---------- Progressive EOS & compression Gardner benchmark ---------- */
static int run_eos(int N, double phi_g, int eq_sweeps, int n_samples, int n_clones,
                   int comp_sweeps, uint64_t seed) {
    printf("# mode=eos N=%d phi_g=%.4f eq_sweeps=%d n_samples=%d n_clones=%d comp_sweeps=%d seed=%llu\n",
           N, phi_g, eq_sweeps, n_samples, n_clones, comp_sweeps, (unsigned long long)seed);
    double phis[] = {0.805, 0.815, 0.820, 0.830, 0.840, 0.848, 0.855, 0.860, 0.864};
    int nphi = (int)(sizeof(phis) / sizeof(phis[0]));
    printf("phi Z psi6 fcryst90 Delta_raw Delta_cr Delta_AB_cr chi_AB chi_tilde chi_bar skew\n");

    int npairs = n_clones * (n_clones - 1) / 2;
    int max_p = n_samples * npairs;
    double *pair_D = (double *)malloc((size_t)nphi * (size_t)max_p * sizeof(double));
    double *samp_D = (double *)malloc((size_t)nphi * (size_t)n_samples * sizeof(double));
    double *di2 = (double *)malloc((size_t)N * sizeof(double));
    double *di2_sum = (double *)calloc((size_t)nphi * (size_t)N, sizeof(double));
    double *di4_sum = (double *)calloc((size_t)nphi * (size_t)N, sizeof(double));
    double *Z_acc = (double *)calloc((size_t)nphi, sizeof(double));
    double *p6_acc = (double *)calloc((size_t)nphi, sizeof(double));
    double *fc_acc = (double *)calloc((size_t)nphi, sizeof(double));
    double *Draw_acc = (double *)calloc((size_t)nphi, sizeof(double));
    double *Dcr_acc = (double *)calloc((size_t)nphi, sizeof(double));
    int *pcnt = (int *)calloc((size_t)nphi, sizeof(int));

    for (int sidx = 0; sidx < n_samples; sidx++) {
        rng_t prng; rng_seed(&prng, seed + (uint64_t)sidx * 100003ULL);
        sys_t parent; sys_alloc(&parent, N);
        double Zeq, p6eq, fceq, bk, cs, msd;
        double dmax0 = equilibrate_parent(&parent, &prng, phi_g, eq_sweeps, 0.2, &Zeq, &p6eq, &fceq, &bk, &cs, &msd);

        sys_t *cl = (sys_t *)calloc((size_t)n_clones, sizeof(sys_t));
        rng_t *crng = (rng_t *)malloc((size_t)n_clones * sizeof(rng_t));
        double *dmax_c = (double *)malloc((size_t)n_clones * sizeof(double));
        for (int c = 0; c < n_clones; c++) {
            rng_seed(&crng[c], seed + (uint64_t)sidx * 100003ULL + (uint64_t)(c + 1) * 7919ULL);
            sys_copy(&cl[c], &parent);
            dmax_c[c] = dmax0;
        }
        sys_free(&parent);
        nlist_t nl; nlist_init(&nl, N);
        double *X0 = (double *)malloc((size_t)N * sizeof(double));
        double *Y0 = (double *)malloc((size_t)N * sizeof(double));

        for (int ip = 0; ip < nphi; ip++) {
            double phi_t = phis[ip];
            if (phi_t < phi_g - 1e-6) continue;
            virial_acc_t va; virial_reset(&va);
            double s_d_cr = 0.0, s_d_raw = 0.0;
            for (int c = 0; c < n_clones; c++) {
                if (phi_t > cl[c].phi * (1.0 + 1e-12)) {
                    dmax_c[c] = compress_to_phi(&cl[c], &crng[c], phi_t, 0, 0.0, 20, dmax_c[c], 1);
                }
                int tw = comp_sweeps / 2;
                double acc = 0.0;
                for (int k = 0; k < tw; k++) {
                    acc += mc_sweep(&cl[c], &crng[c], dmax_c[c], 0, 0.0, NULL, NULL);
                    if ((k + 1) % 50 == 0) {
                        double a = acc / 50.0; acc = 0.0;
                        if (a > 0.42) dmax_c[c] *= 1.15;
                        else if (a < 0.25) dmax_c[c] *= 0.85;
                        if (dmax_c[c] > 0.5 * cl[c].sig_max) dmax_c[c] = 0.5 * cl[c].sig_max;
                        if (dmax_c[c] < 1e-9) dmax_c[c] = 1e-9;
                    }
                }
                memcpy(X0, cl[c].X, (size_t)N * sizeof(double));
                memcpy(Y0, cl[c].Y, (size_t)N * sizeof(double));
                for (int k = 0; k < comp_sweeps - tw; k++) {
                    mc_sweep(&cl[c], &crng[c], dmax_c[c], 0, 0.0, NULL, NULL);
                    if (k % 50 == 0) virial_accum(&cl[c], &va);
                }
                double dr = 0.0;
                for (int i = 0; i < N; i++) {
                    double dx = cl[c].X[i] - X0[i], dy = cl[c].Y[i] - Y0[i];
                    dr += dx * dx + dy * dy;
                }
                s_d_raw += dr / (double)N;
                nlist_build_2sig(&cl[c], 2.0, &nl);
                double dc; compute_delta_cr_vec(N, &nl, cl[c].X, cl[c].Y, X0, Y0, di2, &dc);
                s_d_cr += dc;
            }
            double Z, S; virial_extract(&va, N, &Z, &S);
            double p6, fc; compute_psi6(&cl[0], &p6, &fc);
            Z_acc[ip] += Z; p6_acc[ip] += p6; fc_acc[ip] += fc;
            Draw_acc[ip] += s_d_raw / n_clones; Dcr_acc[ip] += s_d_cr / n_clones;

            double sD = 0.0;
            nlist_build_2sig(&cl[0], 2.0, &nl);
            for (int a = 0; a < n_clones; a++) {
                for (int b = a + 1; b < n_clones; b++) {
                    double Dab; compute_delta_cr_vec(N, &nl, cl[a].X, cl[a].Y, cl[b].X, cl[b].Y, di2, &Dab);
                    pair_D[(size_t)ip * max_p + pcnt[ip]++] = Dab;
                    sD += Dab;
                    for (int i = 0; i < N; i++) {
                        di2_sum[(size_t)ip * N + i] += di2[i];
                        di4_sum[(size_t)ip * N + i] += di2[i] * di2[i];
                    }
                }
            }
            samp_D[(size_t)ip * n_samples + sidx] = sD / npairs;
        }
        for (int c = 0; c < n_clones; c++) sys_free(&cl[c]);
        free(cl); free(crng); free(dmax_c); free(X0); free(Y0); nlist_free(&nl);
    }

    for (int ip = 0; ip < nphi; ip++) {
        if (pcnt[ip] == 0) continue;
        int np = pcnt[ip];
        double *pD = pair_D + (size_t)ip * max_p;
        double *sD = samp_D + (size_t)ip * n_samples;
        double m = 0.0, v2 = 0.0, v3 = 0.0, vs = 0.0, c0 = 0.0;
        for (int p = 0; p < np; p++) m += pD[p];
        m /= np;
        for (int p = 0; p < np; p++) { double d = pD[p] - m; v2 += d * d; v3 += d * d * d; }
        v2 /= np; v3 /= np;
        for (int s = 0; s < n_samples; s++) { double d = sD[s] - m; vs += d * d; }
        vs /= n_samples;
        for (int i = 0; i < N; i++) {
            double mi = di2_sum[(size_t)ip * N + i] / np;
            double m2i = di4_sum[(size_t)ip * N + i] / np;
            c0 += (m2i - mi * mi);
        }
        c0 /= N;
        double skew = (v2 > 1e-30 ? v3 / pow(v2, 1.5) : 0.0);
        printf("%.4f %.3f %.4f %.4f %.6f %.6f %.6f %.3f %.3f %.3f %.3f\n",
               phis[ip], Z_acc[ip] / n_samples, p6_acc[ip] / n_samples, fc_acc[ip] / n_samples,
               Draw_acc[ip] / n_samples, Dcr_acc[ip] / n_samples, m,
               (c0 > 1e-30 ? N * v2 / c0 : 0.0),
               (c0 > 1e-30 ? N * (v2 - vs) / c0 : 0.0),
               (c0 > 1e-30 ? N * vs / c0 : 0.0), skew);
    }
    free(pair_D); free(samp_D); free(di2); free(di2_sum); free(di4_sum);
    free(Z_acc); free(p6_acc); free(fc_acc); free(Draw_acc); free(Dcr_acc); free(pcnt);
    return 0;
}

/* ---------- Full cloned quasistatic shear simulation ---------- */
#define N_THR 4
static const double DC_ABS[N_THR] = {0.06, 0.10, 0.15, 0.22};

typedef struct {
    int N;
    double phi_g, phi;
    int eq_sweeps;
    int n_samples;
    int n_clones;
    int n_steps;
    double dgamma;
    int tw_sweeps;
    int samp_sweeps;
    int samp_every;
    double dg_sub_cap;
    uint64_t seed;
    char out_summary[512];
    char out_samp[512];
    char out_pairs[512];
    char out_corr[512];
    char out_chist[512];
    int verbose;
    int check_ov;
    double rev_gammas[8];
    int n_rev;
} cfg_t;

typedef struct {
    double Z, stress, dsig_drop_sum, dsig_drop_max;
    int n_drops, n_clone_steps;
    double psi6, fcryst90;
    double Delta_intra, Delta_raw_intra, Delta_ab, Delta_ab_half, Delta_ab_ta;
    double chi_raw_alpha_sum; int n_chi_alpha;
    double Sq_ab_y1, Sq_ab_y2, Sq_ab_x1; int n_Sq_ab;
    double Sq_na_y1, Sq_na_y2, Sq_na_x1; int n_Sq_na;
    double du_mean, du2_mean, d2min_mean, d2min2_mean;
    double f_act[N_THR], s_max[N_THR], s_mean_all[N_THR], s_mean_ns[N_THR];
    double p_span[N_THR], l_max[N_THR], rg2_num[N_THR], rg2_den[N_THR];
    double f_act_ad, s_max_ad, p_span_ad, l_max_ad, rg2_num_ad, rg2_den_ad;
    double ab_fact[2], ab_smax[2], ab_pspan[2], ab_lmax[2];
    int n_ab_pairs;
    double chist_010[N_CHIST];
    double chist_015[N_CHIST];
    double cab_num[N_CBINS], cab_den[N_CBINS];
    double cna_num[N_CBINS], cna_den[N_CBINS];
} step_acc_t;

static int run_shear(const cfg_t *cfg) {
    int N = cfg->N;
    int n_steps = cfg->n_steps;
    int n_samples = cfg->n_samples;
    int n_clones = cfg->n_clones;
    int npairs = n_clones * (n_clones - 1) / 2;
    int tot_pairs = n_samples * npairs;
    size_t nstep1 = (size_t)(n_steps + 1);
    clock_t t0 = clock();

    step_acc_t *acc = (step_acc_t *)calloc(nstep1, sizeof(step_acc_t));
    double *pair_D = (double *)malloc(nstep1 * (size_t)tot_pairs * sizeof(double));
    double *pair_D_ta = (double *)malloc(nstep1 * (size_t)tot_pairs * sizeof(double));
    double *samp_D = (double *)malloc(nstep1 * (size_t)n_samples * sizeof(double));
    double *samp_D_ta = (double *)malloc(nstep1 * (size_t)n_samples * sizeof(double));
    double *di2_sum = (double *)calloc(nstep1 * (size_t)N, sizeof(double));
    double *di4_sum = (double *)calloc(nstep1 * (size_t)N, sizeof(double));
    double *di2_ta_sum = (double *)calloc(nstep1 * (size_t)N, sizeof(double));
    double *di4_ta_sum = (double *)calloc(nstep1 * (size_t)N, sizeof(double));
    double eq_Z_sum = 0.0, eq_p6_sum = 0.0, eq_bk_sum = 0.0, eq_cs_sum = 0.0, eq_msd_sum = 0.0;

    FILE *fp_samp = NULL;
    if (cfg->out_samp[0]) {
        fp_samp = fopen(cfg->out_samp, "w");
        if (fp_samp) fprintf(fp_samp, "ig gamma sample Z stress psi6 fcryst90 Delta_intra Delta_ab Delta_ab_ta chi_alpha dsig_neg_mean du_mean d2min_mean f010 smax010 span010 lmax010 f015 smax015 span015 lmax015 f_ad smax_ad span_ad ab_smax010 ab_span010 Sq_ab_y1 Sq_na_y1\n");
    }
    FILE *fp_pairs = NULL;
    if (cfg->out_pairs[0]) {
        fp_pairs = fopen(cfg->out_pairs, "w");
        if (fp_pairs) fprintf(fp_pairs, "ig gamma sample pair Dab Dab_ta\n");
    }

    sys_t parent; memset(&parent, 0, sizeof(parent));
    sys_t *cl = (sys_t *)calloc((size_t)n_clones, sizeof(sys_t));
    sys_t *snap_prev = (sys_t *)calloc((size_t)n_clones, sizeof(sys_t));
    rng_t *crng = (rng_t *)malloc((size_t)n_clones * sizeof(rng_t));
    double *dmax_c = (double *)malloc((size_t)n_clones * sizeof(double));
    double *prev_stress = (double *)calloc((size_t)n_clones, sizeof(double));

    size_t cN = (size_t)n_clones * (size_t)N;
    double *X_prev_ta = (double *)malloc(cN * sizeof(double));
    double *Y_prev_ta = (double *)malloc(cN * sizeof(double));
    double *X_cur_ta = (double *)malloc(cN * sizeof(double));
    double *Y_cur_ta = (double *)malloc(cN * sizeof(double));
    double *X_mid = (double *)malloc(cN * sizeof(double));
    double *Y_mid = (double *)malloc(cN * sizeof(double));
    double *X_win0 = (double *)malloc(cN * sizeof(double));
    double *Y_win0 = (double *)malloc(cN * sizeof(double));

    double *di2 = (double *)malloc((size_t)N * sizeof(double));
    double *di2_ta = (double *)malloc((size_t)N * sizeof(double));
    double *d2min = (double *)malloc((size_t)N * sizeof(double));
    double *du_cr = (double *)malloc((size_t)N * sizeof(double));
    uint8_t *active = (uint8_t *)malloc((size_t)N);
    int *visited = (int *)malloc((size_t)N * sizeof(int));
    int *queue = (int *)malloc((size_t)N * sizeof(int));
    double *ux = (double *)malloc((size_t)N * sizeof(double));
    double *uy = (double *)malloc((size_t)N * sizeof(double));
    double *pair_alpha_D = (double *)malloc((size_t)npairs * sizeof(double));
    double *pair_alpha_c0 = (double *)calloc((size_t)N, sizeof(double));
    double *pair_alpha_c0_2 = (double *)calloc((size_t)N, sizeof(double));
    nlist_t nl_ref, nl_step;
    nlist_init(&nl_ref, N);
    nlist_init(&nl_step, N);

    for (int sidx = 0; sidx < n_samples; sidx++) {
        rng_t prng; rng_seed(&prng, cfg->seed + (uint64_t)sidx * 1000003ULL);
        sys_alloc(&parent, N);
        double Zeq, p6eq, fceq, bk, cs, msd;
        double dmax0 = equilibrate_parent(&parent, &prng, cfg->phi_g, cfg->eq_sweeps, 0.2,
                                          &Zeq, &p6eq, &fceq, &bk, &cs, &msd);
        eq_Z_sum += Zeq; eq_p6_sum += p6eq; eq_bk_sum += bk; eq_cs_sum += cs; eq_msd_sum += msd;

        for (int c = 0; c < n_clones; c++) {
            rng_seed(&crng[c], cfg->seed + (uint64_t)sidx * 1000003ULL + (uint64_t)(c + 1) * 7919ULL);
            sys_copy(&cl[c], &parent);
            if (cfg->phi > cfg->phi_g * (1.0 + 1e-12)) {
                dmax_c[c] = compress_to_phi(&cl[c], &crng[c], cfg->phi, 0, 0.0, 16, dmax0, 0);
            } else {
                dmax_c[c] = dmax0;
            }
            if (fabs(cl[c].phi - cfg->phi) > 1e-6) {
                fprintf(stderr, "FATAL: sample %d clone %d phi=%.6f != target %.6f\n", sidx, c, cl[c].phi, cfg->phi);
                return 3;
            }
            if (cfg->check_ov && c == 0) {
                for (int i = 0; i < N; i++) {
                    if (check_overlap_one(&cl[c], i, cl[c].x[i], cl[c].y[i], cl[c].sig[i], cl[c].cell_of[i])) {
                        fprintf(stderr, "FATAL: overlap after compression sample=%d i=%d\n", sidx, i);
                        return 2;
                    }
                }
            }
            prev_stress[c] = 0.0;
        }
        sys_free(&parent);

        for (int ig = 0; ig <= n_steps; ig++) {
            double gamma_t = (double)ig * cfg->dgamma;
            double stress_step_sum = 0.0, Z_step_sum = 0.0, dintra_samp = 0.0;
            double dsig_neg_s = 0.0, du_s = 0.0, d2m_s = 0.0;
            double f010_s = 0.0, sm010_s = 0.0, sp010_s = 0.0, lm010_s = 0.0;
            double f015_s = 0.0, sm015_s = 0.0, sp015_s = 0.0, lm015_s = 0.0;
            double fad_s = 0.0, smad_s = 0.0, spad_s = 0.0;
            double sqna_s = 0.0; int nsqna_s = 0;

            for (int c = 0; c < n_clones; c++) {
                if (ig > 0) {
                    shear_clone_to(&cl[c], &crng[c], gamma_t, cfg->tw_sweeps / 2,
                                   0.5 * cl[c].sig_max, cfg->dg_sub_cap, &dmax_c[c]);
                }
                int tw_fix = (ig == 0 ? cfg->tw_sweeps : cfg->tw_sweeps - cfg->tw_sweeps / 2);
                int tw_half = tw_fix / 2;
                double acc_mc = 0.0;
                for (int k = 0; k < tw_fix; k++) {
                    acc_mc += mc_sweep(&cl[c], &crng[c], dmax_c[c], 0, 0.0, NULL, NULL);
                    if ((k + 1) % 50 == 0) {
                        double a = acc_mc / 50.0; acc_mc = 0.0;
                        if (a > 0.42) dmax_c[c] *= 1.15;
                        else if (a < 0.25) dmax_c[c] *= 0.85;
                        if (dmax_c[c] > 0.5 * cl[c].sig_max) dmax_c[c] = 0.5 * cl[c].sig_max;
                        if (dmax_c[c] < 1e-9) dmax_c[c] = 1e-9;
                    }
                    if (k == tw_half) {
                        memcpy(X_mid + (size_t)c * N, cl[c].X, (size_t)N * sizeof(double));
                        memcpy(Y_mid + (size_t)c * N, cl[c].Y, (size_t)N * sizeof(double));
                    }
                }
                memcpy(X_win0 + (size_t)c * N, cl[c].X, (size_t)N * sizeof(double));
                memcpy(Y_win0 + (size_t)c * N, cl[c].Y, (size_t)N * sizeof(double));
                double *xta = X_cur_ta + (size_t)c * N;
                double *yta = Y_cur_ta + (size_t)c * N;
                memset(xta, 0, (size_t)N * sizeof(double));
                memset(yta, 0, (size_t)N * sizeof(double));
                virial_acc_t va_c; virial_reset(&va_c);
                int n_samp = 0;
                for (int k = 0; k < cfg->samp_sweeps; k++) {
                    mc_sweep(&cl[c], &crng[c], dmax_c[c], 0, 0.0, NULL, NULL);
                    if ((k + 1) % cfg->samp_every == 0) {
                        virial_accum(&cl[c], &va_c);
                        for (int i = 0; i < N; i++) { xta[i] += cl[c].X[i]; yta[i] += cl[c].Y[i]; }
                        n_samp++;
                    }
                }
                if (n_samp > 0) {
                    double inv_n = 1.0 / (double)n_samp;
                    for (int i = 0; i < N; i++) { xta[i] *= inv_n; yta[i] *= inv_n; }
                } else {
                    memcpy(xta, cl[c].X, (size_t)N * sizeof(double));
                    memcpy(yta, cl[c].Y, (size_t)N * sizeof(double));
                }
                double Zc, Sc; virial_extract(&va_c, N, &Zc, &Sc);
                Z_step_sum += Zc; stress_step_sum += Sc;

                nlist_build_2sig(&cl[c], 2.0, &nl_step);
                double Dintra;
                compute_delta_cr_vec(N, &nl_step, cl[c].X, cl[c].Y,
                                     X_win0 + (size_t)c * N, Y_win0 + (size_t)c * N, di2, &Dintra);
                acc[ig].Delta_intra += Dintra;
                dintra_samp += Dintra;
                double Draw = 0.0;
                for (int i = 0; i < N; i++) {
                    double dx = cl[c].X[i] - X_win0[(size_t)c * N + i];
                    double dy = cl[c].Y[i] - Y_win0[(size_t)c * N + i];
                    Draw += dx * dx + dy * dy;
                }
                acc[ig].Delta_raw_intra += Draw / (double)N;

                if (ig > 0) {
                    double dsig = Sc - prev_stress[c];
                    acc[ig].n_clone_steps++;
                    if (dsig < 0.0) {
                        acc[ig].n_drops++;
                        acc[ig].dsig_drop_sum += (-dsig);
                        dsig_neg_s += (-dsig);
                        if (-dsig > acc[ig].dsig_drop_max) acc[ig].dsig_drop_max = -dsig;
                    }
                    nlist_build_2sig(&snap_prev[c], 2.0, &nl_step);
                    compute_d2min_cr(&snap_prev[c], &nl_step,
                                     X_prev_ta + (size_t)c * N, Y_prev_ta + (size_t)c * N,
                                     xta, yta, cfg->dgamma, d2min, du_cr);
                    double dum = 0.0, du2m = 0.0, d2m = 0.0, d2m2 = 0.0;
                    for (int i = 0; i < N; i++) {
                        dum += du_cr[i]; du2m += du_cr[i] * du_cr[i];
                        d2m += d2min[i]; d2m2 += d2min[i] * d2min[i];
                    }
                    acc[ig].du_mean += dum / N; acc[ig].du2_mean += du2m / N;
                    acc[ig].d2min_mean += d2m / N; acc[ig].d2min2_mean += d2m2 / N;
                    du_s += dum / N; d2m_s += d2m / N;

                    double sqy1, sqy2, sqx1, varf;
                    compute_Sq_modes(&snap_prev[c], d2min, &sqy1, &sqy2, &sqx1, &varf);
                    if (varf > 1e-24) {
                        acc[ig].Sq_na_y1 += sqy1; acc[ig].Sq_na_y2 += sqy2; acc[ig].Sq_na_x1 += sqx1;
                        acc[ig].n_Sq_na++;
                        sqna_s += sqy1; nsqna_s++;
                    }
                    if (cfg->out_corr[0] && (ig % 4 == 0 || ig == n_steps) && c < 2) {
                        accum_corr_r(&snap_prev[c], d2min, acc[ig].cna_num, acc[ig].cna_den);
                    }
                    for (int ti = 0; ti < N_THR; ti++) {
                        double thr = DC_ABS[ti];
                        for (int i = 0; i < N; i++) active[i] = (du_cr[i] > thr ? 1 : 0);
                        cluster_res_t cr;
                        double *ch = (ti == 1 ? acc[ig].chist_010 : (ti == 2 ? acc[ig].chist_015 : NULL));
                        analyze_clusters(&snap_prev[c], &nl_step, active, visited, queue, ux, uy, ch, &cr);
                        acc[ig].f_act[ti] += cr.f_act;
                        acc[ig].s_max[ti] += cr.s_max;
                        acc[ig].s_mean_all[ti] += cr.s_mean_all;
                        acc[ig].s_mean_ns[ti] += cr.s_mean_nonspan;
                        acc[ig].p_span[ti] += (double)cr.spans;
                        acc[ig].l_max[ti] += cr.l_max;
                        acc[ig].rg2_num[ti] += cr.num_s2rg2;
                        acc[ig].rg2_den[ti] += cr.den_s2;
                        if (ti == 1) { f010_s += cr.f_act; sm010_s += cr.s_max; sp010_s += cr.spans; lm010_s += cr.l_max; }
                        if (ti == 2) { f015_s += cr.f_act; sm015_s += cr.s_max; sp015_s += cr.spans; lm015_s += cr.l_max; }
                    }
                    /* Adaptive threshold: 3 * sqrt(Dintra), clamped [0.06, 0.35] */
                    double thr_ad = 3.0 * sqrt(Dintra > 0.0 ? Dintra : 0.0);
                    if (thr_ad < 0.06) thr_ad = 0.06;
                    if (thr_ad > 0.35) thr_ad = 0.35;
                    for (int i = 0; i < N; i++) active[i] = (du_cr[i] > thr_ad ? 1 : 0);
                    cluster_res_t cra;
                    analyze_clusters(&snap_prev[c], &nl_step, active, visited, queue, ux, uy, NULL, &cra);
                    acc[ig].f_act_ad += cra.f_act; acc[ig].s_max_ad += cra.s_max;
                    acc[ig].p_span_ad += (double)cra.spans; acc[ig].l_max_ad += cra.l_max;
                    acc[ig].rg2_num_ad += cra.num_s2rg2; acc[ig].rg2_den_ad += cra.den_s2;
                    fad_s += cra.f_act; smad_s += cra.s_max; spad_s += cra.spans;
                }
                prev_stress[c] = Sc;
            }

            if (cfg->check_ov && sidx == 0 && (ig % 10 == 0 || ig == n_steps)) {
                double mg; int ov = check_all_overlaps_bruteforce(&cl[0], &mg);
                if (ov > 0) { fprintf(stderr, "FATAL: overlap at ig=%d ov=%d mg=%.3e\n", ig, ov, mg); return 2; }
            }

            double Z_s = Z_step_sum / n_clones;
            double S_s = stress_step_sum / n_clones;
            double p6, fc90; compute_psi6(&cl[0], &p6, &fc90);
            acc[ig].Z += Z_s; acc[ig].stress += S_s;
            acc[ig].psi6 += p6; acc[ig].fcryst90 += fc90;

            nlist_build_2sig(&cl[0], 2.0, &nl_ref);
            double sD_samp = 0.0, sD_ta_samp = 0.0, sD_mid_samp = 0.0;
            double absm010_s = 0.0, absp010_s = 0.0;
            memset(pair_alpha_c0, 0, (size_t)N * sizeof(double));
            memset(pair_alpha_c0_2, 0, (size_t)N * sizeof(double));
            double sum_sqy1 = 0.0, sum_sqy2 = 0.0, sum_sqx1 = 0.0; int nsq_a = 0;
            int p_local = 0;
            for (int a = 0; a < n_clones; a++) {
                for (int b = a + 1; b < n_clones; b++) {
                    double Dab, Dab_ta, Dab_mid;
                    compute_delta_cr_vec(N, &nl_ref, cl[a].X, cl[a].Y, cl[b].X, cl[b].Y, di2, &Dab);
                    compute_delta_cr_vec(N, &nl_ref,
                                         X_cur_ta + (size_t)a * N, Y_cur_ta + (size_t)a * N,
                                         X_cur_ta + (size_t)b * N, Y_cur_ta + (size_t)b * N,
                                         di2_ta, &Dab_ta);
                    compute_delta_cr_vec(N, &nl_ref,
                                         X_mid + (size_t)a * N, Y_mid + (size_t)a * N,
                                         X_mid + (size_t)b * N, Y_mid + (size_t)b * N,
                                         d2min, &Dab_mid);

                    int gidx = sidx * npairs + p_local;
                    pair_D[(size_t)ig * tot_pairs + gidx] = Dab;
                    pair_D_ta[(size_t)ig * tot_pairs + gidx] = Dab_ta;
                    pair_alpha_D[p_local] = Dab;
                    sD_samp += Dab; sD_ta_samp += Dab_ta; sD_mid_samp += Dab_mid;
                    for (int i = 0; i < N; i++) {
                        di2_sum[(size_t)ig * N + i] += di2[i];
                        di4_sum[(size_t)ig * N + i] += di2[i] * di2[i];
                        di2_ta_sum[(size_t)ig * N + i] += di2_ta[i];
                        di4_ta_sum[(size_t)ig * N + i] += di2_ta[i] * di2_ta[i];
                        pair_alpha_c0[i] += di2[i];
                        pair_alpha_c0_2[i] += di2[i] * di2[i];
                    }
                    double sqy1, sqy2, sqx1, varf;
                    compute_Sq_modes(&cl[0], di2_ta, &sqy1, &sqy2, &sqx1, &varf);
                    if (varf > 1e-24) { sum_sqy1 += sqy1; sum_sqy2 += sqy2; sum_sqx1 += sqx1; nsq_a++; }
                    if (cfg->out_corr[0] && (ig % 4 == 0 || ig == n_steps) && p_local < 3) {
                        accum_corr_r(&cl[0], di2_ta, acc[ig].cab_num, acc[ig].cab_den);
                    }
                    for (int ti = 0; ti < 2; ti++) {
                        double thr2 = DC_ABS[ti + 1] * DC_ABS[ti + 1];
                        for (int i = 0; i < N; i++) active[i] = (di2_ta[i] > thr2 ? 1 : 0);
                        cluster_res_t cr;
                        analyze_clusters(&cl[0], &nl_ref, active, visited, queue, ux, uy, NULL, &cr);
                        acc[ig].ab_fact[ti] += cr.f_act; acc[ig].ab_smax[ti] += cr.s_max;
                        acc[ig].ab_pspan[ti] += (double)cr.spans; acc[ig].ab_lmax[ti] += cr.l_max;
                        if (ti == 0) { absm010_s += cr.s_max; absp010_s += cr.spans; }
                    }
                    acc[ig].n_ab_pairs++;
                    if (fp_pairs) {
                        fprintf(fp_pairs, "%d %.5f %d %d %.7f %.7f\n", ig, gamma_t, sidx, p_local, Dab, Dab_ta);
                    }
                    p_local++;
                }
            }
            samp_D[(size_t)ig * n_samples + sidx] = sD_samp / npairs;
            samp_D_ta[(size_t)ig * n_samples + sidx] = sD_ta_samp / npairs;
            acc[ig].Delta_ab += sD_samp / npairs;
            acc[ig].Delta_ab_ta += sD_ta_samp / npairs;
            acc[ig].Delta_ab_half += sD_mid_samp / npairs;
            if (nsq_a > 0) {
                acc[ig].Sq_ab_y1 += sum_sqy1 / nsq_a;
                acc[ig].Sq_ab_y2 += sum_sqy2 / nsq_a;
                acc[ig].Sq_ab_x1 += sum_sqx1 / nsq_a;
                acc[ig].n_Sq_ab++;
            }
            double chi_a = 0.0;
            if (npairs >= 2) {
                double ma = sD_samp / npairs, va = 0.0;
                for (int p = 0; p < npairs; p++) { double d = pair_alpha_D[p] - ma; va += d * d; }
                va /= npairs;
                double c0a = 0.0;
                for (int i = 0; i < N; i++) {
                    double m = pair_alpha_c0[i] / npairs;
                    double m2 = pair_alpha_c0_2[i] / npairs;
                    c0a += (m2 - m * m);
                }
                c0a /= N;
                if (c0a > 1e-24) {
                    chi_a = (double)N * va / c0a;
                    acc[ig].chi_raw_alpha_sum += chi_a;
                    acc[ig].n_chi_alpha++;
                }
            }
            if (fp_samp) {
                fprintf(fp_samp, "%d %.5f %d %.3f %.4f %.4f %.4f %.7f %.7f %.7f %.4f %.5f %.6f %.6f %.6f %.3f %.4f %.4f %.6f %.3f %.4f %.4f %.6f %.3f %.4f %.3f %.4f %.4f %.4f\n",
                        ig, gamma_t, sidx, Z_s, S_s, p6, fc90,
                        dintra_samp / n_clones, sD_samp / npairs, sD_ta_samp / npairs, chi_a,
                        dsig_neg_s / n_clones, du_s / n_clones, d2m_s / n_clones,
                        f010_s / n_clones, sm010_s / n_clones, sp010_s / n_clones, lm010_s / n_clones,
                        f015_s / n_clones, sm015_s / n_clones, sp015_s / n_clones, lm015_s / n_clones,
                        fad_s / n_clones, smad_s / n_clones, spad_s / n_clones,
                        absm010_s / npairs, absp010_s / npairs,
                        (nsq_a > 0 ? sum_sqy1 / nsq_a : 0.0),
                        (nsqna_s > 0 ? sqna_s / nsqna_s : 0.0));
            }
            for (int c = 0; c < n_clones; c++) sys_copy(&snap_prev[c], &cl[c]);
            memcpy(X_prev_ta, X_cur_ta, cN * sizeof(double));
            memcpy(Y_prev_ta, Y_cur_ta, cN * sizeof(double));
        }

        for (int c = 0; c < n_clones; c++) { sys_free(&cl[c]); sys_free(&snap_prev[c]); }
        if (cfg->verbose) {
            fprintf(stderr, "  sample %d/%d done (elapsed %.1fs)\n",
                    sidx + 1, n_samples, (double)(clock() - t0) / CLOCKS_PER_SEC);
        }
    }
    if (fp_samp) fclose(fp_samp);
    if (fp_pairs) fclose(fp_pairs);

    if (cfg->out_corr[0]) {
        FILE *fpc = fopen(cfg->out_corr, "w");
        if (fpc) {
            fprintf(fpc, "ig gamma r C_ab C_na\n");
            for (int ig = 0; ig <= n_steps; ig++) {
                if (ig % 4 != 0 && ig != n_steps) continue;
                for (int b = 0; b < N_CBINS; b++) {
                    if (acc[ig].cab_den[b] <= 0.0 && acc[ig].cna_den[b] <= 0.0) continue;
                    fprintf(fpc, "%d %.5f %.3f %.6f %.6f\n",
                            ig, ig * cfg->dgamma, (b + 0.5) * C_DR,
                            (acc[ig].cab_den[b] > 0 ? acc[ig].cab_num[b] / acc[ig].cab_den[b] : 0.0),
                            (acc[ig].cna_den[b] > 0 ? acc[ig].cna_num[b] / acc[ig].cna_den[b] : 0.0));
                }
            }
            fclose(fpc);
        }
    }
    if (cfg->out_chist[0]) {
        FILE *fph = fopen(cfg->out_chist, "w");
        if (fph) {
            fprintf(fph, "ig gamma bin s_lo s_hi count_010 count_015\n");
            for (int ig = 1; ig <= n_steps; ig++) {
                for (int b = 0; b < N_CHIST; b++) {
                    if (acc[ig].chist_010[b] == 0.0 && acc[ig].chist_015[b] == 0.0) continue;
                    int slo = (b == 0 ? 1 : (1 << b));
                    int shi = (b == 0 ? 1 : ((1 << (b + 1)) - 1));
                    fprintf(fph, "%d %.5f %d %d %d %.0f %.0f\n",
                            ig, ig * cfg->dgamma, b, slo, shi,
                            acc[ig].chist_010[b], acc[ig].chist_015[b]);
                }
            }
            fclose(fph);
        }
    }

    FILE *fp = (cfg->out_summary[0] ? fopen(cfg->out_summary, "w") : stdout);
    if (!fp) { fprintf(stderr, "ERROR: cannot open %s\n", cfg->out_summary); return 1; }
    double L_box = sqrt(M_PI * (double)N * 1.05259 / (4.0 * cfg->phi));
    double elapsed = (double)(clock() - t0) / CLOCKS_PER_SEC;
    fprintf(fp, "# PC-003243 mode=shear N=%d L_approx=%.4f phi_g=%.4f phi=%.4f eq_sweeps=%d n_samples=%d n_clones=%d dgamma=%.5f n_steps=%d tw_sweeps=%d samp_sweeps=%d dg_sub=%.5f seed=%llu eq_Z=%.3f eq_psi6=%.4f eq_bond_kept=%.4f eq_Csig=%.4f eq_MSD=%.4f elapsed_s=%.2f\n",
            N, L_box, cfg->phi_g, cfg->phi, cfg->eq_sweeps, n_samples, n_clones,
            cfg->dgamma, n_steps, cfg->tw_sweeps, cfg->samp_sweeps, cfg->dg_sub_cap,
            (unsigned long long)cfg->seed,
            eq_Z_sum / n_samples, eq_p6_sum / n_samples, eq_bk_sum / n_samples,
            eq_cs_sum / n_samples, eq_msd_sum / n_samples, elapsed);
    fprintf(fp, "ig gamma Z stress psi6 fcryst90 "
                "Delta_intra Delta_raw_intra Delta_ab Delta_ab_half Delta_ab_ta "
                "chi_ab chi_tilde chi_bar chi_alpha chi_raw_rel skew_ab binder_ab "
                "chi_ab_ta chi_tilde_ta chi_bar_ta skew_ab_ta binder_ab_ta "
                "Sq_ab_y1 Sq_ab_y2 Sq_ab_x1 Sq_na_y1 Sq_na_y2 Sq_na_x1 "
                "n_drops_frac dsig_drop_mean dsig_drop_max du_mean d2min_mean "
                "fact_006 smax_006 smean_006 smean_ns_006 pspan_006 lmax_006 rg_006 "
                "fact_010 smax_010 smean_010 smean_ns_010 pspan_010 lmax_010 rg_010 "
                "fact_015 smax_015 smean_015 smean_ns_015 pspan_015 lmax_015 rg_015 "
                "fact_022 smax_022 smean_022 smean_ns_022 pspan_022 lmax_022 rg_022 "
                "fact_ad smax_ad pspan_ad lmax_ad rg_ad "
                "ab_fact_010 ab_smax_010 ab_pspan_010 ab_lmax_010 "
                "ab_fact_015 ab_smax_015 ab_pspan_015 ab_lmax_015\n");

    for (int ig = 0; ig <= n_steps; ig++) {
        double gamma_t = ig * cfg->dgamma;
        double *pD = pair_D + (size_t)ig * tot_pairs;
        double *pDt = pair_D_ta + (size_t)ig * tot_pairs;
        double *sD = samp_D + (size_t)ig * n_samples;
        double *sDt = samp_D_ta + (size_t)ig * n_samples;
        double mD = 0, mDt = 0;
        for (int p = 0; p < tot_pairs; p++) { mD += pD[p]; mDt += pDt[p]; }
        mD /= tot_pairs; mDt /= tot_pairs;
        double v2 = 0, v3 = 0, v4 = 0, vt2 = 0, vt3 = 0, vt4 = 0;
        for (int p = 0; p < tot_pairs; p++) {
            double d = pD[p] - mD; v2 += d*d; v3 += d*d*d; v4 += d*d*d*d;
            double dt = pDt[p] - mDt; vt2 += dt*dt; vt3 += dt*dt*dt; vt4 += dt*dt*dt*dt;
        }
        v2 /= tot_pairs; v3 /= tot_pairs; v4 /= tot_pairs;
        vt2 /= tot_pairs; vt3 /= tot_pairs; vt4 /= tot_pairs;
        double vs = 0, vst = 0;
        for (int sidx = 0; sidx < n_samples; sidx++) {
            double d = sD[sidx] - mD; vs += d*d;
            double dt = sDt[sidx] - mDt; vst += dt*dt;
        }
        vs /= n_samples; vst /= n_samples;
        double c0 = 0, c0t = 0;
        for (int i = 0; i < N; i++) {
            double mi = di2_sum[(size_t)ig * N + i] / tot_pairs;
            double m2i = di4_sum[(size_t)ig * N + i] / tot_pairs;
            c0 += (m2i - mi*mi);
            double mit = di2_ta_sum[(size_t)ig * N + i] / tot_pairs;
            double m2it = di4_ta_sum[(size_t)ig * N + i] / tot_pairs;
            c0t += (m2it - mit*mit);
        }
        c0 /= N; c0t /= N;

        double nc_tot = (double)(n_samples * n_clones);
        double ncs = (acc[ig].n_clone_steps > 0 ? acc[ig].n_clone_steps : 1.0);
        double nab = (acc[ig].n_ab_pairs > 0 ? acc[ig].n_ab_pairs : 1.0);
        double nsq_ab = (acc[ig].n_Sq_ab > 0 ? acc[ig].n_Sq_ab : 1.0);
        double nsq_na = (acc[ig].n_Sq_na > 0 ? acc[ig].n_Sq_na : 1.0);
        double nca = (acc[ig].n_chi_alpha > 0 ? acc[ig].n_chi_alpha : 1.0);

        fprintf(fp, "%d %.5f %.3f %.4f %.4f %.4f "
                    "%.7f %.7f %.7f %.7f %.7f "
                    "%.4f %.4f %.4f %.4f %.4f %.4f %.4f "
                    "%.4f %.4f %.4f %.4f %.4f "
                    "%.4f %.4f %.4f %.4f %.4f %.4f "
                    "%.4f %.5f %.5f %.6f %.6f",
                ig, gamma_t, acc[ig].Z / n_samples, acc[ig].stress / n_samples,
                acc[ig].psi6 / n_samples, acc[ig].fcryst90 / n_samples,
                acc[ig].Delta_intra / nc_tot, acc[ig].Delta_raw_intra / nc_tot,
                mD, acc[ig].Delta_ab_half / n_samples, mDt,
                (c0 > 1e-30 ? N * v2 / c0 : 0.0),
                (c0 > 1e-30 ? N * (v2 - vs) / c0 : 0.0),
                (c0 > 1e-30 ? N * vs / c0 : 0.0),
                acc[ig].chi_raw_alpha_sum / nca,
                (mD > 1e-30 ? N * v2 / (mD * mD) : 0.0),
                (v2 > 1e-30 ? v3 / pow(v2, 1.5) : 0.0),
                (v2 > 1e-30 ? 0.5 * (3.0 - v4 / (v2 * v2)) : 0.0),
                (c0t > 1e-30 ? N * vt2 / c0t : 0.0),
                (c0t > 1e-30 ? N * (vt2 - vst) / c0t : 0.0),
                (c0t > 1e-30 ? N * vst / c0t : 0.0),
                (vt2 > 1e-30 ? vt3 / pow(vt2, 1.5) : 0.0),
                (vt2 > 1e-30 ? 0.5 * (3.0 - vt4 / (vt2 * vt2)) : 0.0),
                acc[ig].Sq_ab_y1 / nsq_ab, acc[ig].Sq_ab_y2 / nsq_ab, acc[ig].Sq_ab_x1 / nsq_ab,
                acc[ig].Sq_na_y1 / nsq_na, acc[ig].Sq_na_y2 / nsq_na, acc[ig].Sq_na_x1 / nsq_na,
                (ig > 0 ? acc[ig].n_drops / ncs : 0.0),
                (acc[ig].n_drops > 0 ? acc[ig].dsig_drop_sum / acc[ig].n_drops : 0.0),
                acc[ig].dsig_drop_max,
                (ig > 0 ? acc[ig].du_mean / ncs : 0.0),
                (ig > 0 ? acc[ig].d2min_mean / ncs : 0.0));
        for (int ti = 0; ti < N_THR; ti++) {
            double rg = (acc[ig].rg2_den[ti] > 0.0 ? sqrt(acc[ig].rg2_num[ti] / acc[ig].rg2_den[ti]) : 0.0);
            fprintf(fp, " %.6f %.3f %.3f %.3f %.4f %.3f %.3f",
                    (ig > 0 ? acc[ig].f_act[ti] / ncs : 0.0),
                    (ig > 0 ? acc[ig].s_max[ti] / ncs : 0.0),
                    (ig > 0 ? acc[ig].s_mean_all[ti] / ncs : 0.0),
                    (ig > 0 ? acc[ig].s_mean_ns[ti] / ncs : 0.0),
                    (ig > 0 ? acc[ig].p_span[ti] / ncs : 0.0),
                    (ig > 0 ? acc[ig].l_max[ti] / ncs : 0.0), rg);
        }
        double rgad = (acc[ig].rg2_den_ad > 0.0 ? sqrt(acc[ig].rg2_num_ad / acc[ig].rg2_den_ad) : 0.0);
        fprintf(fp, " %.6f %.3f %.4f %.3f %.3f",
                (ig > 0 ? acc[ig].f_act_ad / ncs : 0.0),
                (ig > 0 ? acc[ig].s_max_ad / ncs : 0.0),
                (ig > 0 ? acc[ig].p_span_ad / ncs : 0.0),
                (ig > 0 ? acc[ig].l_max_ad / ncs : 0.0), rgad);
        for (int ti = 0; ti < 2; ti++) {
            fprintf(fp, " %.6f %.3f %.4f %.3f",
                    acc[ig].ab_fact[ti] / nab, acc[ig].ab_smax[ti] / nab,
                    acc[ig].ab_pspan[ti] / nab, acc[ig].ab_lmax[ti] / nab);
        }
        fprintf(fp, "\n");
    }
    if (cfg->out_summary[0]) fclose(fp);

    free(acc); free(pair_D); free(pair_D_ta); free(samp_D); free(samp_D_ta);
    free(di2_sum); free(di4_sum); free(di2_ta_sum); free(di4_ta_sum);
    free(cl); free(snap_prev); free(crng); free(dmax_c); free(prev_stress);
    free(X_prev_ta); free(Y_prev_ta); free(X_cur_ta); free(Y_cur_ta);
    free(X_mid); free(Y_mid); free(X_win0); free(Y_win0);
    free(di2); free(di2_ta); free(d2min); free(du_cr);
    free(active); free(visited); free(queue); free(ux); free(uy);
    free(pair_alpha_D); free(pair_alpha_c0); free(pair_alpha_c0_2);
    nlist_free(&nl_ref); nlist_free(&nl_step);
    return 0;
}

/* ---------- Reversibility protocol ---------- */
static int run_reversibility(const cfg_t *cfg) {
    int N = cfg->N;
    printf("# mode=reversibility N=%d phi_g=%.4f phi=%.4f eq_sweeps=%d n_samples=%d tw_sweeps=%d dgamma=%.4f seed=%llu\n",
           N, cfg->phi_g, cfg->phi, cfg->eq_sweeps, cfg->n_samples, cfg->tw_sweeps, cfg->dgamma, (unsigned long long)cfg->seed);
    printf("gamma0 sample Delta_rev Delta_rev_max f_rev_010 span_rev_010 Delta_rev_half Z0 Z_end\n");
    nlist_t nl; nlist_init(&nl, N);
    double *di2 = (double *)malloc((size_t)N * sizeof(double));
    uint8_t *active = (uint8_t *)malloc((size_t)N);
    int *visited = (int *)malloc((size_t)N * sizeof(int));
    int *queue = (int *)malloc((size_t)N * sizeof(int));
    double *ux = (double *)malloc((size_t)N * sizeof(double));
    double *uy = (double *)malloc((size_t)N * sizeof(double));

    for (int sidx = 0; sidx < cfg->n_samples; sidx++) {
        rng_t prng; rng_seed(&prng, cfg->seed + (uint64_t)sidx * 1000003ULL);
        sys_t base; sys_alloc(&base, N);
        double Zeq, p6, fc, bk, cs, msd;
        double dmax0 = equilibrate_parent(&base, &prng, cfg->phi_g, cfg->eq_sweeps, 0.2, &Zeq, &p6, &fc, &bk, &cs, &msd);
        if (cfg->phi > cfg->phi_g * (1.0 + 1e-12)) dmax0 = compress_to_phi(&base, &prng, cfg->phi, 0, 0.0, 16, dmax0, 0);
        for (int k = 0; k < cfg->tw_sweeps; k++) mc_sweep(&base, &prng, dmax0, 0, 0.0, NULL, NULL);
        nlist_build_2sig(&base, 2.0, &nl);
        virial_acc_t va0; virial_reset(&va0);
        for (int k = 0; k < 200; k++) { mc_sweep(&base, &prng, dmax0, 0, 0.0, NULL, NULL); if (k % 10 == 0) virial_accum(&base, &va0); }
        double Z0, S0; virial_extract(&va0, N, &Z0, &S0);

        for (int gi = 0; gi < cfg->n_rev; gi++) {
            double g0 = cfg->rev_gammas[gi];
            sys_t cur, mid; memset(&cur, 0, sizeof(cur)); memset(&mid, 0, sizeof(mid));
            sys_copy(&cur, &base);
            rng_t rng; rng_seed(&rng, cfg->seed + (uint64_t)sidx * 1000003ULL + (uint64_t)(gi + 1) * 997ULL);
            double dmax = dmax0;
            int ns = (int)llround(g0 / cfg->dgamma); if (ns < 1) ns = 1;
            double dg = g0 / ns;
            double g_half = 0.5 * g0;
            int saved_mid = 0;
            for (int k = 1; k <= ns; k++) {
                shear_clone_to(&cur, &rng, k * dg, cfg->tw_sweeps, 0.5 * cur.sig_max, cfg->dg_sub_cap, &dmax);
                if (!saved_mid && k * dg >= g_half) { sys_copy(&mid, &cur); saved_mid = 1; }
            }
            double d_half = 0.0; int got_half = 0;
            for (int k = ns - 1; k >= 0; k--) {
                shear_clone_to(&cur, &rng, k * dg, cfg->tw_sweeps, 0.5 * cur.sig_max, cfg->dg_sub_cap, &dmax);
                if (saved_mid && !got_half && fabs(k * dg - g_half) < 0.51 * dg) {
                    nlist_t nl_m; nlist_init(&nl_m, N); nlist_build_2sig(&mid, 2.0, &nl_m);
                    compute_delta_cr_vec(N, &nl_m, mid.X, mid.Y, cur.X, cur.Y, di2, &d_half);
                    nlist_free(&nl_m); got_half = 1;
                }
            }
            virial_acc_t va1; virial_reset(&va1);
            for (int k = 0; k < 200; k++) { mc_sweep(&cur, &rng, dmax, 0, 0.0, NULL, NULL); if (k % 10 == 0) virial_accum(&cur, &va1); }
            double Z1, S1; virial_extract(&va1, N, &Z1, &S1);
            double drev; compute_delta_cr_vec(N, &nl, base.X, base.Y, cur.X, cur.Y, di2, &drev);
            double dmax_i = 0.0;
            for (int i = 0; i < N; i++) {
                double d = sqrt(di2[i]); if (d > dmax_i) dmax_i = d;
                active[i] = (d > 0.10 ? 1 : 0);
            }
            cluster_res_t cr; analyze_clusters(&base, &nl, active, visited, queue, ux, uy, NULL, &cr);
            printf("%.4f %d %.7f %.4f %.5f %d %.7f %.2f %.2f\n", g0, sidx, drev, dmax_i, cr.f_act, cr.spans, d_half, Z0, Z1);
            fflush(stdout);
            sys_free(&cur); if (saved_mid) sys_free(&mid);
        }
        sys_free(&base);
    }
    nlist_free(&nl); free(di2); free(active); free(visited); free(queue); free(ux); free(uy);
    return 0;
}

/* ---------- CLI ---------- */
int main(int argc, char **argv) {
    char mode[32] = "shear";
    cfg_t cfg; memset(&cfg, 0, sizeof(cfg));
    cfg.N = 128; cfg.phi_g = 0.820; cfg.phi = 0.840;
    cfg.eq_sweeps = 30000; cfg.n_samples = 8; cfg.n_clones = 8;
    cfg.n_steps = 30; cfg.dgamma = 0.005;
    cfg.tw_sweeps = 2000; cfg.samp_sweeps = 1000; cfg.samp_every = 25;
    cfg.dg_sub_cap = 0.001; cfg.seed = 12345; cfg.check_ov = 1;

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--mode") && i + 1 < argc) strncpy(mode, argv[++i], 31);
        else if (!strcmp(argv[i], "--N") && i + 1 < argc) cfg.N = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--phi_g") && i + 1 < argc) cfg.phi_g = atof(argv[++i]);
        else if (!strcmp(argv[i], "--phi") && i + 1 < argc) cfg.phi = atof(argv[++i]);
        else if (!strcmp(argv[i], "--eq_sweeps") && i + 1 < argc) cfg.eq_sweeps = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--n_samples") && i + 1 < argc) cfg.n_samples = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--n_clones") && i + 1 < argc) cfg.n_clones = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--n_steps") && i + 1 < argc) cfg.n_steps = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--dgamma") && i + 1 < argc) cfg.dgamma = atof(argv[++i]);
        else if (!strcmp(argv[i], "--tw_sweeps") && i + 1 < argc) cfg.tw_sweeps = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--samp_sweeps") && i + 1 < argc) cfg.samp_sweeps = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--samp_every") && i + 1 < argc) cfg.samp_every = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--dg_sub") && i + 1 < argc) cfg.dg_sub_cap = atof(argv[++i]);
        else if (!strcmp(argv[i], "--seed") && i + 1 < argc) cfg.seed = strtoull(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "--out") && i + 1 < argc) strncpy(cfg.out_summary, argv[++i], 511);
        else if (!strcmp(argv[i], "--out_samp") && i + 1 < argc) strncpy(cfg.out_samp, argv[++i], 511);
        else if (!strcmp(argv[i], "--out_pairs") && i + 1 < argc) strncpy(cfg.out_pairs, argv[++i], 511);
        else if (!strcmp(argv[i], "--out_corr") && i + 1 < argc) strncpy(cfg.out_corr, argv[++i], 511);
        else if (!strcmp(argv[i], "--out_chist") && i + 1 < argc) strncpy(cfg.out_chist, argv[++i], 511);
        else if (!strcmp(argv[i], "--verbose")) cfg.verbose = 1;
        else if (!strcmp(argv[i], "--no_check_ov")) cfg.check_ov = 0;
        else if (!strcmp(argv[i], "--rev_gammas") && i + 1 < argc) {
            char *p = argv[++i];
            while (*p && cfg.n_rev < 8) { cfg.rev_gammas[cfg.n_rev++] = strtod(p, &p); if (*p == ',') p++; }
        } else { fprintf(stderr, "Unknown arg: %s\n", argv[i]); return 1; }
    }
    if (!strcmp(mode, "test")) return run_tests();
    if (!strcmp(mode, "eq_check")) return run_eq_check(cfg.N, cfg.phi_g, cfg.n_samples, cfg.seed);
    if (!strcmp(mode, "eos")) return run_eos(cfg.N, cfg.phi_g, cfg.eq_sweeps, cfg.n_samples, cfg.n_clones, cfg.tw_sweeps, cfg.seed);
    if (!strcmp(mode, "shear")) return run_shear(&cfg);
    if (!strcmp(mode, "reversibility")) {
        if (cfg.n_rev == 0) {
            double defs[] = {0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.15};
            for (int k = 0; k < 7; k++) cfg.rev_gammas[k] = defs[k];
            cfg.n_rev = 7;
        }
        return run_reversibility(&cfg);
    }
    fprintf(stderr, "Unknown mode: %s\n", mode);
    return 1;
}
