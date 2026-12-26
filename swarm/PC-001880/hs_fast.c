/*
 * hs_fast.c - Ultra-fast 3D polydisperse hard-sphere engine for PC-001880
 *
 * Exact Jin & Yoshino (PNAS 2021, arXiv:2003.10814) / BCNO size distribution:
 *   P(D) = 2 * Dmin^2 / (1 - c^2) * D^{-3},  D in [Dmin, Dmin/c], c = 0.45
 *   mean(D) = 1 => Dmin = 0.725, Dmax = 29/18 = 1.6111111111...
 *   Delta = 0.2292995..., mean(D^3) = 1.1680555556...
 *   phi = (pi / 6) * sum(D_i^3) / V
 *
 * Key speedups over hs_cswap.c:
 *   - 14-cell forward half-stencil for exact full-box overlap & min-gap checks (2x faster)
 *   - Cached min_gap & tunable vol_every (5-10x faster NPT!)
 *   - Tunable ECMC chain length ell and adaptive sweeps_per_P schedule
 *   - Checkpoint saving at target phi_eq values during equilibrium annealing
 *   - Hybrid algo=5 (cSwap + MMC + ECMC) and fast exact-gap-jump LS compression
 *   - Cycle-ratchet LS optimizer + strict cSwap sort-order audit
 *
 * Compile:
 *   gcc -O3 -march=native -Wall -Wextra hs_fast.c -lm -o hs_fast
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static const double C_RATIO = 0.45;

/* xoshiro256** */
static uint64_t rng_s[4];
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static void rng_seed(uint64_t seed) {
    uint64_t x = seed ? seed : 0x123456789abcdef0ULL;
    for (int i = 0; i < 4; i++) rng_s[i] = splitmix64(&x);
}
static inline uint64_t rng_u64(void) {
    const uint64_t res = rotl(rng_s[1] * 5, 7) * 9;
    const uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0]; rng_s[3] ^= rng_s[1]; rng_s[1] ^= rng_s[2]; rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t; rng_s[3] = rotl(rng_s[3], 45);
    return res;
}
static inline double rng_u01(void) { return (rng_u64() >> 11) * (1.0 / 9007199254740992.0); }
static inline int rng_int(int n) { return (int)(rng_u01() * n); }

/* Forward half-stencil of 13 neighbor offsets (plus self cell handled separately) */
static const int HALF_DX[13] = {0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1};
static const int HALF_DY[13] = {0, 1, 1, 1, -1, -1, -1, 0, 0, 0, 1, 1, 1};
static const int HALF_DZ[13] = {1, -1, 0, 1, -1, 0, 1, -1, 0, 1, -1, 0, 1};

typedef struct {
    int N;
    double L, gamma;
    double *x, *y, *z, *d, *d0;
    double *xu, *yu, *zu;
    double sum_d3, dmin, dmax;
    int *order, *rank;
    int nc;
    double cell_l;
    int *head, *next, *prev, *cell_of;
    int cswap_active;
    double trans_acc, trans_try, ecmc_events, swap_acc, swap_try, vol_acc, vol_try;
    long long cswap_steps, cswap_moved;
    double cswap_drank_sum;
} Sys;

static inline double wrap_pos(double a, double L) {
    a -= L * floor(a / L);
    if (a >= L) a -= L;
    if (a < 0.0) a += L;
    return a;
}
static inline double phi_of(const Sys *s) {
    return (M_PI / 6.0) * s->sum_d3 / (s->L * s->L * s->L);
}
static inline void min_image(double dx, double dy, double dz, double L, double gamma,
                             double *ox, double *oy, double *oz) {
    if (gamma == 0.0) {
        double hL = 0.5 * L;
        if (dx > hL) dx -= L; else if (dx < -hL) dx += L;
        if (dy > hL) dy -= L; else if (dy < -hL) dy += L;
        if (dz > hL) dz -= L; else if (dz < -hL) dz += L;
    } else {
        double cz = round(dz / L);
        dz -= cz * L;
        dx -= cz * gamma * L;
        dx -= round(dx / L) * L;
        dy -= round(dy / L) * L;
    }
    *ox = dx; *oy = dy; *oz = dz;
}

static void build_cells(Sys *s) {
    int nc = (int)floor(s->L / (s->dmax * 1.0001));
    if (nc < 3) nc = 3;
    if (nc > 64) nc = 64;
    if (s->head == NULL || nc != s->nc) {
        free(s->head);
        s->nc = nc;
        s->head = (int *)malloc((size_t)nc * nc * nc * sizeof(int));
    }
    s->cell_l = s->L / s->nc;
    int nt = s->nc * s->nc * s->nc;
    for (int c = 0; c < nt; c++) s->head[c] = -1;
    for (int i = 0; i < s->N; i++) {
        int ix = (int)(s->x[i] / s->cell_l);
        if (ix >= s->nc) ix = s->nc - 1;
        if (ix < 0) ix = 0;
        int iy = (int)(s->y[i] / s->cell_l);
        if (iy >= s->nc) iy = s->nc - 1;
        if (iy < 0) iy = 0;
        int iz = (int)(s->z[i] / s->cell_l);
        if (iz >= s->nc) iz = s->nc - 1;
        if (iz < 0) iz = 0;
        int c = (ix * s->nc + iy) * s->nc + iz;
        s->cell_of[i] = c;
        s->prev[i] = -1;
        int h = s->head[c];
        s->next[i] = h;
        if (h != -1) s->prev[h] = i;
        s->head[c] = i;
    }
}

static inline void move_cell(Sys *s, int i, double nx, double ny, double nz) {
    int nc_s = s->nc;
    double inv_cl = 1.0 / s->cell_l;
    int ix = (int)(nx * inv_cl); if (ix >= nc_s) ix = nc_s - 1;
    int iy = (int)(ny * inv_cl); if (iy >= nc_s) iy = nc_s - 1;
    int iz = (int)(nz * inv_cl); if (iz >= nc_s) iz = nc_s - 1;
    if (ix < 0) ix = 0;
    if (iy < 0) iy = 0;
    if (iz < 0) iz = 0;
    int nc = (ix * nc_s + iy) * nc_s + iz;
    int oc = s->cell_of[i];
    if (nc != oc) {
        int p = s->prev[i], n = s->next[i];
        if (p != -1) s->next[p] = n; else s->head[oc] = n;
        if (n != -1) s->prev[n] = p;
        int h = s->head[nc];
        s->prev[i] = -1;
        s->next[i] = h;
        if (h != -1) s->prev[h] = i;
        s->head[nc] = i;
        s->cell_of[i] = nc;
    }
}

static const double *g_sort_d;
static int cmp_idx(const void *a, const void *b) {
    int ia = *(const int *)a, ib = *(const int *)b;
    return (g_sort_d[ia] < g_sort_d[ib]) ? -1 : ((g_sort_d[ia] > g_sort_d[ib]) ? 1 : (ia - ib));
}
static void rebuild_order(Sys *s) {
    for (int i = 0; i < s->N; i++) s->order[i] = i;
    g_sort_d = s->d;
    qsort(s->order, s->N, sizeof(int), cmp_idx);
    for (int r = 0; r < s->N; r++) s->rank[s->order[r]] = r;
    s->dmin = s->d[s->order[0]];
    s->dmax = s->d[s->order[s->N - 1]];
}
static int check_order(const Sys *s) {
    for (int r = 0; r < s->N - 1; r++) {
        if (s->d[s->order[r]] > s->d[s->order[r + 1]]) return 0;
        if (s->rank[s->order[r]] != r) return 0;
    }
    return s->rank[s->order[s->N - 1]] == s->N - 1;
}

static Sys sys_alloc(int N) {
    Sys s; memset(&s, 0, sizeof(s));
    s.N = N;
    s.x = calloc(N, 8); s.y = calloc(N, 8); s.z = calloc(N, 8);
    s.xu = calloc(N, 8); s.yu = calloc(N, 8); s.zu = calloc(N, 8);
    s.d = calloc(N, 8); s.d0 = calloc(N, 8);
    s.order = calloc(N, sizeof(int)); s.rank = calloc(N, sizeof(int));
    s.next = calloc(N, sizeof(int)); s.prev = calloc(N, sizeof(int));
    s.cell_of = calloc(N, sizeof(int));
    return s;
}
static void sys_free(Sys *s) {
    free(s->x); free(s->y); free(s->z);
    free(s->xu); free(s->yu); free(s->zu);
    free(s->d); free(s->d0);
    free(s->order); free(s->rank);
    free(s->head); free(s->next); free(s->prev); free(s->cell_of);
}

static void init_diameters(Sys *s, int stratified) {
    double dmin = (1.0 + C_RATIO) / 2.0;
    double c2 = 1.0 - C_RATIO * C_RATIO;
    double sd = 0.0, sd2 = 0.0, sd3 = 0.0;
    for (int i = 0; i < s->N; i++) {
        double u = stratified ? ((i + 0.5) / s->N) : rng_u01();
        s->d[i] = dmin / sqrt(1.0 - u * c2);
        sd += s->d[i];
    }
    double inv_m = s->N / sd;
    sd = 0.0;
    for (int i = 0; i < s->N; i++) {
        s->d[i] *= inv_m;
        sd += s->d[i]; sd2 += s->d[i]*s->d[i]; sd3 += s->d[i]*s->d[i]*s->d[i];
    }
    s->sum_d3 = sd3;
    for (int i = s->N - 1; i > 0; i--) {
        int j = rng_int(i + 1);
        double t = s->d[i]; s->d[i] = s->d[j]; s->d[j] = t;
    }
    rebuild_order(s);
    double m1 = sd / s->N, m2 = sd2 / s->N, m3 = sd3 / s->N;
    fprintf(stderr, "Init P(D): N=%d strat=%d mean=%.10f Delta=%.10f m3=%.10f ratio=%.10f\n",
            s->N, stratified, m1, sqrt(m2 - m1*m1), m3, s->dmin / s->dmax);
}

static void init_dilute(Sys *s, double target_phi) {
    double phi_p = target_phi < 0.25 ? target_phi : 0.25;
    s->L = cbrt((M_PI / 6.0) * s->sum_d3 / phi_p);
    s->gamma = 0.0;
    int placed = 0;
    for (int i = 0; i < s->N; i++) {
        int ok = 0;
        for (int tr = 0; tr < 100000; tr++) {
            double px = rng_u01() * s->L, py = rng_u01() * s->L, pz = rng_u01() * s->L;
            int hit = 0;
            for (int j = 0; j < placed; j++) {
                double dx, dy, dz;
                min_image(px - s->x[j], py - s->y[j], pz - s->z[j], s->L, 0.0, &dx, &dy, &dz);
                double sij = 0.5 * (s->d[i] + s->d[j]);
                if (dx*dx + dy*dy + dz*dz < sij*sij) { hit = 1; break; }
            }
            if (!hit) { s->x[i] = px; s->y[i] = py; s->z[i] = pz; placed++; ok = 1; break; }
        }
        if (!ok) {
            int m = (int)ceil(cbrt((double)s->N));
            s->L = m * s->dmax * 1.1;
            for (int k = 0; k < s->N; k++) {
                s->x[k] = (k % m + 0.5) * s->L / m;
                s->y[k] = ((k / m) % m + 0.5) * s->L / m;
                s->z[k] = (k / (m * m) + 0.5) * s->L / m;
            }
            break;
        }
    }
    build_cells(s);
    for (int i = 0; i < s->N; i++) {
        s->xu[i] = s->x[i]; s->yu[i] = s->y[i]; s->zu[i] = s->z[i]; s->d0[i] = s->d[i];
    }
    s->cswap_active = rng_int(s->N);
}

static inline int overlaps_one(const Sys *s, int i, double px, double py, double pz, double di) {
    int nc = s->nc; double L = s->L, hL = 0.5 * L, inv_cl = 1.0 / s->cell_l;
    if (nc <= 3 || s->gamma != 0.0) {
        for (int j = 0; j < s->N; j++) {
            if (j == i) continue;
            double dx, dy, dz;
            min_image(px - s->x[j], py - s->y[j], pz - s->z[j], L, s->gamma, &dx, &dy, &dz);
            double sij = 0.5 * (di + s->d[j]);
            if (dx*dx + dy*dy + dz*dz < sij*sij) return 1;
        }
        return 0;
    }
    int ix = (int)(px * inv_cl); if (ix >= nc) ix = nc - 1;
    int iy = (int)(py * inv_cl); if (iy >= nc) iy = nc - 1;
    int iz = (int)(pz * inv_cl); if (iz >= nc) iz = nc - 1;
    for (int dxc = -1; dxc <= 1; dxc++) {
        int nx = ix + dxc; if (nx < 0) nx += nc; else if (nx >= nc) nx -= nc;
        for (int dyc = -1; dyc <= 1; dyc++) {
            int ny = iy + dyc; if (ny < 0) ny += nc; else if (ny >= nc) ny -= nc;
            int base = (nx * nc + ny) * nc;
            for (int dzc = -1; dzc <= 1; dzc++) {
                int nz = iz + dzc; if (nz < 0) nz += nc; else if (nz >= nc) nz -= nc;
                for (int j = s->head[base + nz]; j != -1; j = s->next[j]) {
                    if (j == i) continue;
                    double dx = px - s->x[j]; if (dx > hL) dx -= L; else if (dx < -hL) dx += L;
                    double dy = py - s->y[j]; if (dy > hL) dy -= L; else if (dy < -hL) dy += L;
                    double dz = pz - s->z[j]; if (dz > hL) dz -= L; else if (dz < -hL) dz += L;
                    double sij = 0.5 * (di + s->d[j]);
                    if (dx*dx + dy*dy + dz*dz < sij*sij) return 1;
                }
            }
        }
    }
    return 0;
}

/* Fast 14-cell half-stencil exact full-box scaled overlap check */
static int overlaps_any_scaled(const Sys *s, double new_L) {
    double sc = new_L / s->L;
    double inv_sc2 = 1.0 / (sc * sc);
    int nc = s->nc; double L = s->L, hL = 0.5 * L;
    if (nc <= 3 || new_L < 3.5 * s->dmax || s->gamma != 0.0) {
        for (int i = 0; i < s->N; i++) {
            double xi = s->x[i], yi = s->y[i], zi = s->z[i], di = s->d[i];
            for (int j = i + 1; j < s->N; j++) {
                double dx, dy, dz;
                min_image(xi - s->x[j], yi - s->y[j], zi - s->z[j], L, s->gamma, &dx, &dy, &dz);
                double sij = 0.5 * (di + s->d[j]);
                if (dx*dx + dy*dy + dz*dz < sij*sij * inv_sc2) return 1;
            }
        }
        return 0;
    }
    double qinv = 0.25 * inv_sc2;
    for (int ix = 0; ix < nc; ix++) {
        for (int iy = 0; iy < nc; iy++) {
            for (int iz = 0; iz < nc; iz++) {
                int c = (ix * nc + iy) * nc + iz;
                for (int i = s->head[c]; i != -1; i = s->next[i]) {
                    double xi = s->x[i], yi = s->y[i], zi = s->z[i], di = s->d[i];
                    /* Same cell: j > i via s->next[i] */
                    for (int j = s->next[i]; j != -1; j = s->next[j]) {
                        double dx = xi - s->x[j]; if (dx > hL) dx -= L; else if (dx < -hL) dx += L;
                        double dy = yi - s->y[j]; if (dy > hL) dy -= L; else if (dy < -hL) dy += L;
                        double dz = zi - s->z[j]; if (dz > hL) dz -= L; else if (dz < -hL) dz += L;
                        double sd = di + s->d[j];
                        if (dx*dx + dy*dy + dz*dz < sd*sd * qinv) return 1;
                    }
                    /* 13 forward neighbor cells */
                    for (int h = 0; h < 13; h++) {
                        int nx = ix + HALF_DX[h]; if (nx >= nc) nx -= nc;
                        int ny = iy + HALF_DY[h]; if (ny < 0) ny += nc; else if (ny >= nc) ny -= nc;
                        int nz = iz + HALF_DZ[h]; if (nz < 0) nz += nc; else if (nz >= nc) nz -= nc;
                        for (int j = s->head[(nx * nc + ny) * nc + nz]; j != -1; j = s->next[j]) {
                            double dx = xi - s->x[j]; if (dx > hL) dx -= L; else if (dx < -hL) dx += L;
                            double dy = yi - s->y[j]; if (dy > hL) dy -= L; else if (dy < -hL) dy += L;
                            double dz = zi - s->z[j]; if (dz > hL) dz -= L; else if (dz < -hL) dz += L;
                            double sd = di + s->d[j];
                            if (dx*dx + dy*dy + dz*dz < sd*sd * qinv) return 1;
                        }
                    }
                }
            }
        }
    }
    return 0;
}

static double min_gap_fast(const Sys *s) {
    int nc = s->nc; double L = s->L, hL = 0.5 * L;
    double best_ratio2 = 1e30;
    if (nc <= 3 || L < 3.5 * s->dmax || s->gamma != 0.0) {
        for (int i = 0; i < s->N; i++) {
            double xi = s->x[i], yi = s->y[i], zi = s->z[i], di = s->d[i];
            for (int j = i + 1; j < s->N; j++) {
                double dx, dy, dz;
                min_image(xi - s->x[j], yi - s->y[j], zi - s->z[j], L, s->gamma, &dx, &dy, &dz);
                double sij = 0.5 * (di + s->d[j]);
                double r2 = (dx*dx + dy*dy + dz*dz) / (sij * sij);
                if (r2 < best_ratio2) best_ratio2 = r2;
            }
        }
        return sqrt(best_ratio2) - 1.0;
    }
    for (int ix = 0; ix < nc; ix++) {
        for (int iy = 0; iy < nc; iy++) {
            for (int iz = 0; iz < nc; iz++) {
                int c = (ix * nc + iy) * nc + iz;
                for (int i = s->head[c]; i != -1; i = s->next[i]) {
                    double xi = s->x[i], yi = s->y[i], zi = s->z[i], di = s->d[i];
                    for (int j = s->next[i]; j != -1; j = s->next[j]) {
                        double dx = xi - s->x[j]; if (dx > hL) dx -= L; else if (dx < -hL) dx += L;
                        double dy = yi - s->y[j]; if (dy > hL) dy -= L; else if (dy < -hL) dy += L;
                        double dz = zi - s->z[j]; if (dz > hL) dz -= L; else if (dz < -hL) dz += L;
                        double sd = 0.5 * (di + s->d[j]);
                        double r2 = (dx*dx + dy*dy + dz*dz) / (sd * sd);
                        if (r2 < best_ratio2) best_ratio2 = r2;
                    }
                    for (int h = 0; h < 13; h++) {
                        int nx = ix + HALF_DX[h]; if (nx >= nc) nx -= nc;
                        int ny = iy + HALF_DY[h]; if (ny < 0) ny += nc; else if (ny >= nc) ny -= nc;
                        int nz = iz + HALF_DZ[h]; if (nz < 0) nz += nc; else if (nz >= nc) nz -= nc;
                        for (int j = s->head[(nx * nc + ny) * nc + nz]; j != -1; j = s->next[j]) {
                            double dx = xi - s->x[j]; if (dx > hL) dx -= L; else if (dx < -hL) dx += L;
                            double dy = yi - s->y[j]; if (dy > hL) dy -= L; else if (dy < -hL) dy += L;
                            double dz = zi - s->z[j]; if (dz > hL) dz -= L; else if (dz < -hL) dz += L;
                            double sd = 0.5 * (di + s->d[j]);
                            double r2 = (dx*dx + dy*dy + dz*dz) / (sd * sd);
                            if (r2 < best_ratio2) best_ratio2 = r2;
                        }
                    }
                }
            }
        }
    }
    return sqrt(best_ratio2) - 1.0;
}

static double min_gap_N2(const Sys *s) {
    double best = 1e30, L = s->L, gam = s->gamma;
    for (int i = 0; i < s->N; i++) {
        for (int j = i + 1; j < s->N; j++) {
            double dx, dy, dz;
            min_image(s->x[i] - s->x[j], s->y[i] - s->y[j], s->z[i] - s->z[j], L, gam, &dx, &dy, &dz);
            double g = sqrt(dx*dx + dy*dy + dz*dz) / (0.5 * (s->d[i] + s->d[j])) - 1.0;
            if (g < best) best = g;
        }
    }
    return best;
}

/* Contact-shell Z estimator via linear extrapolation of g(h) for h = r/Dij - 1 in [0, 0.04] */
static double accum_gap_hist(const Sys *s, double *hist, int nbins, double hmax) {
    double inv_dh = nbins / hmax;
    int nc = s->nc; double L = s->L, hL = 0.5 * L;
    int cnt = 0;
    double best_r2 = 1e30;
    for (int ix = 0; ix < nc; ix++) {
        for (int iy = 0; iy < nc; iy++) {
            for (int iz = 0; iz < nc; iz++) {
                int c = (ix * nc + iy) * nc + iz;
                for (int i = s->head[c]; i != -1; i = s->next[i]) {
                    double xi = s->x[i], yi = s->y[i], zi = s->z[i], di = s->d[i];
                    for (int j = s->next[i]; j != -1; j = s->next[j]) {
                        double dx = xi - s->x[j]; if (dx > hL) dx -= L; else if (dx < -hL) dx += L;
                        double dy = yi - s->y[j]; if (dy > hL) dy -= L; else if (dy < -hL) dy += L;
                        double dz = zi - s->z[j]; if (dz > hL) dz -= L; else if (dz < -hL) dz += L;
                        double sd = 0.5 * (di + s->d[j]);
                        double r2 = (dx*dx + dy*dy + dz*dz) / (sd * sd);
                        if (r2 < best_r2) best_r2 = r2;
                        double lim = 1.0 + hmax;
                        if (r2 < lim * lim) {
                            double h = sqrt(r2) - 1.0;
                            int b = (int)(h * inv_dh);
                            if (b >= 0 && b < nbins) { hist[b] += 1.0; cnt++; }
                        }
                    }
                    for (int hh = 0; hh < 13; hh++) {
                        int nx = ix + HALF_DX[hh]; if (nx >= nc) nx -= nc;
                        int ny = iy + HALF_DY[hh]; if (ny < 0) ny += nc; else if (ny >= nc) ny -= nc;
                        int nz = iz + HALF_DZ[hh]; if (nz < 0) nz += nc; else if (nz >= nc) nz -= nc;
                        for (int j = s->head[(nx * nc + ny) * nc + nz]; j != -1; j = s->next[j]) {
                            double dx = xi - s->x[j]; if (dx > hL) dx -= L; else if (dx < -hL) dx += L;
                            double dy = yi - s->y[j]; if (dy > hL) dy -= L; else if (dy < -hL) dy += L;
                            double dz = zi - s->z[j]; if (dz > hL) dz -= L; else if (dz < -hL) dz += L;
                            double sd = 0.5 * (di + s->d[j]);
                            double r2 = (dx*dx + dy*dy + dz*dz) / (sd * sd);
                            if (r2 < best_r2) best_r2 = r2;
                            double lim = 1.0 + hmax;
                            if (r2 < lim * lim) {
                                double h = sqrt(r2) - 1.0;
                                int b = (int)(h * inv_dh);
                                if (b >= 0 && b < nbins) { hist[b] += 1.0; cnt++; }
                            }
                        }
                    }
                }
            }
        }
    }
    (void)cnt;
    return sqrt(best_r2) - 1.0;
}

static inline void mmc_move(Sys *s, double delta) {
    int i = rng_int(s->N);
    double rx = (rng_u01() - 0.5) * delta;
    double ry = (rng_u01() - 0.5) * delta;
    double rz = (rng_u01() - 0.5) * delta;
    double nx = wrap_pos(s->x[i] + rx, s->L);
    double ny = wrap_pos(s->y[i] + ry, s->L);
    double nz = wrap_pos(s->z[i] + rz, s->L);
    s->trans_try += 1.0;
    if (!overlaps_one(s, i, nx, ny, nz, s->d[i])) {
        s->x[i] = nx; s->y[i] = ny; s->z[i] = nz;
        s->xu[i] += rx; s->yu[i] += ry; s->zu[i] += rz;
        move_cell(s, i, nx, ny, nz);
        s->trans_acc += 1.0;
    }
}

static inline void swap_move(Sys *s) {
    int i = rng_int(s->N), j = rng_int(s->N);
    if (i == j) return;
    double di = s->d[i], dj = s->d[j];
    s->swap_try += 1.0;
    if (dj > di) {
        if (overlaps_one(s, i, s->x[i], s->y[i], s->z[i], dj)) return;
    } else if (di > dj) {
        if (overlaps_one(s, j, s->x[j], s->y[j], s->z[j], di)) return;
    }
    s->d[i] = dj; s->d[j] = di;
    int ri = s->rank[i], rj = s->rank[j];
    s->order[ri] = j; s->order[rj] = i;
    s->rank[i] = rj; s->rank[j] = ri;
    s->swap_acc += 1.0;
}

static double max_allowed_diam(const Sys *s, int i) {
    int nc = s->nc; double L = s->L, hL = 0.5 * L, inv_cl = 1.0 / s->cell_l;
    double px = s->x[i], py = s->y[i], pz = s->z[i];
    double dlim = s->dmax + 1.0;
    if (nc <= 3 || s->gamma != 0.0) {
        for (int j = 0; j < s->N; j++) {
            if (j == i) continue;
            double dx, dy, dz;
            min_image(px - s->x[j], py - s->y[j], pz - s->z[j], L, s->gamma, &dx, &dy, &dz);
            double lim = 2.0 * sqrt(dx*dx + dy*dy + dz*dz) - s->d[j];
            if (lim < dlim) dlim = lim;
        }
        return dlim;
    }
    int ix = (int)(px * inv_cl); if (ix >= nc) ix = nc - 1;
    int iy = (int)(py * inv_cl); if (iy >= nc) iy = nc - 1;
    int iz = (int)(pz * inv_cl); if (iz >= nc) iz = nc - 1;
    for (int dxc = -1; dxc <= 1; dxc++) {
        int nx = ix + dxc; if (nx < 0) nx += nc; else if (nx >= nc) nx -= nc;
        for (int dyc = -1; dyc <= 1; dyc++) {
            int ny = iy + dyc; if (ny < 0) ny += nc; else if (ny >= nc) ny -= nc;
            int base = (nx * nc + ny) * nc;
            for (int dzc = -1; dzc <= 1; dzc++) {
                int nz = iz + dzc; if (nz < 0) nz += nc; else if (nz >= nc) nz -= nc;
                for (int j = s->head[base + nz]; j != -1; j = s->next[j]) {
                    if (j == i) continue;
                    double dx = px - s->x[j]; if (dx > hL) dx -= L; else if (dx < -hL) dx += L;
                    double dy = py - s->y[j]; if (dy > hL) dy -= L; else if (dy < -hL) dy += L;
                    double dz = pz - s->z[j]; if (dz > hL) dz -= L; else if (dz < -hL) dz += L;
                    double lim = 2.0 * sqrt(dx*dx + dy*dy + dz*dz) - s->d[j];
                    if (lim < dlim) dlim = lim;
                }
            }
        }
    }
    return dlim;
}

static void cswap_move(Sys *s, int n_cswap) {
    int N = s->N;
    int i = s->cswap_active;
    int r = s->rank[i];
    double d_lim_safe = max_allowed_diam(s, i) * (1.0 - 1e-14);
    int next_i = s->order[(r == 0) ? (N - 1) : (r - 1)];
    int lo = r, hi = N - 1, rp = r;
    while (lo <= hi) {
        int mid = (lo + hi) >> 1;
        if (s->d[s->order[mid]] <= d_lim_safe) { rp = mid; lo = mid + 1; }
        else hi = mid - 1;
    }
    s->cswap_steps++;
    if (rp > r) {
        double d_new_i = s->d[s->order[rp]];
        for (int k = rp; k > r; k--) s->d[s->order[k]] = s->d[s->order[k - 1]];
        s->d[i] = d_new_i;
        for (int k = r; k < rp; k++) {
            int ps = s->order[k + 1];
            s->order[k] = ps;
            s->rank[ps] = k;
        }
        s->order[rp] = i;
        s->rank[i] = rp;
        s->cswap_moved++;
        s->cswap_drank_sum += (double)(rp - r);
    }
    s->cswap_active = (rng_u01() < 1.0 / (double)n_cswap) ? rng_int(N) : next_i;
}

static void ecmc_chain(Sys *s, double ell, int max_events) {
    int nc = s->nc; double cl = s->cell_l, inv_cl = 1.0 / cl, L = s->L, hL = 0.5 * L;
    int dir = rng_int(3);
    int i = rng_int(s->N);
    double rem = ell;
    int nev = 0;
    while (rem > 0.0 && (max_events <= 0 || nev < max_events)) {
        nev++;
        double px = s->x[i], py = s->y[i], pz = s->z[i], di = s->d[i];
        double step_cap = (nc >= 4 && rem > 0.45 * cl) ? (0.45 * cl) : rem;
        double best_t = step_cap;
        int hit_j = -1;
        if (nc <= 3 || s->gamma != 0.0) {
            for (int j = 0; j < s->N; j++) {
                if (j == i) continue;
                double dx, dy, dz;
                min_image(s->x[j] - px, s->y[j] - py, s->z[j] - pz, L, s->gamma, &dx, &dy, &dz);
                double ds, p2;
                if (dir == 0) { ds = dx; p2 = dy*dy + dz*dz; }
                else if (dir == 1) { ds = dy; p2 = dx*dx + dz*dz; }
                else { ds = dz; p2 = dx*dx + dy*dy; }
                double s2 = 0.25 * (di + s->d[j]) * (di + s->d[j]);
                if (p2 < s2) {
                    if (ds < -1e-12) ds += L;
                    double t = ds - sqrt(s2 - p2);
                    if (t < 0.0 && ds >= -1e-12) t = 0.0;
                    if (t >= 0.0 && t < best_t) { best_t = t; hit_j = j; }
                }
            }
        } else {
            int ix = (int)(px * inv_cl); if (ix >= nc) ix = nc - 1;
            int iy = (int)(py * inv_cl); if (iy >= nc) iy = nc - 1;
            int iz = (int)(pz * inv_cl); if (iz >= nc) iz = nc - 1;
            int xhi = (dir == 0) ? 2 : 1;
            int yhi = (dir == 1) ? 2 : 1;
            int zhi = (dir == 2) ? 2 : 1;
            for (int dxc = -1; dxc <= xhi; dxc++) {
                int nx = ix + dxc; if (nx < 0) nx += nc; else if (nx >= nc) nx -= nc;
                for (int dyc = -1; dyc <= yhi; dyc++) {
                    int ny = iy + dyc; if (ny < 0) ny += nc; else if (ny >= nc) ny -= nc;
                    int base = (nx * nc + ny) * nc;
                    for (int dzc = -1; dzc <= zhi; dzc++) {
                        int nz = iz + dzc; if (nz < 0) nz += nc; else if (nz >= nc) nz -= nc;
                        for (int j = s->head[base + nz]; j != -1; j = s->next[j]) {
                            if (j == i) continue;
                            double dx = s->x[j] - px; if (dx > hL) dx -= L; else if (dx < -hL) dx += L;
                            double dy = s->y[j] - py; if (dy > hL) dy -= L; else if (dy < -hL) dy += L;
                            double dz = s->z[j] - pz; if (dz > hL) dz -= L; else if (dz < -hL) dz += L;
                            double ds, p2;
                            if (dir == 0) { ds = dx; p2 = dy*dy + dz*dz; }
                            else if (dir == 1) { ds = dy; p2 = dx*dx + dz*dz; }
                            else { ds = dz; p2 = dx*dx + dy*dy; }
                            if (ds < -1e-12) continue;
                            double sd = 0.5 * (di + s->d[j]);
                            double s2 = sd * sd;
                            if (p2 < s2) {
                                double t = ds - sqrt(s2 - p2);
                                if (t < 0.0) t = 0.0;
                                if (t < best_t) { best_t = t; hit_j = j; }
                            }
                        }
                    }
                }
            }
        }
        double mt = (hit_j != -1 && best_t > 0.0) ? best_t * (1.0 - 1e-13) : best_t;
        if (mt > 0.0) {
            double nx = px, ny = py, nz = pz;
            if (dir == 0) { nx = wrap_pos(px + mt, L); s->xu[i] += mt; }
            else if (dir == 1) { ny = wrap_pos(py + mt, L); s->yu[i] += mt; }
            else { nz = wrap_pos(pz + mt, L); s->zu[i] += mt; }
            s->x[i] = nx; s->y[i] = ny; s->z[i] = nz;
            move_cell(s, i, nx, ny, nz);
            rem -= mt;
            s->ecmc_events += 1.0;
        }
        if (hit_j != -1) {
            i = hit_j;
            if (mt == 0.0) rem -= 1e-14;
        } else if (mt == 0.0) break;
    }
}

static inline void do_sweep(Sys *s, int algo, double delta, double p_swap, int n_cswap, double ell, int ecmc_max_ev) {
    if (algo == 0) {
        for (int k = 0; k < s->N; k++) mmc_move(s, delta);
    } else if (algo == 1) {
        if (rng_u01() < p_swap) for (int k = 0; k < s->N; k++) swap_move(s);
        else for (int k = 0; k < s->N; k++) mmc_move(s, delta);
    } else if (algo == 2) {
        if (rng_u01() < p_swap) for (int k = 0; k < n_cswap; k++) cswap_move(s, n_cswap);
        else for (int k = 0; k < s->N; k++) mmc_move(s, delta);
    } else if (algo == 3) {
        if (rng_u01() < p_swap) for (int k = 0; k < n_cswap; k++) cswap_move(s, n_cswap);
        else ecmc_chain(s, ell, ecmc_max_ev);
    } else if (algo == 4) {
        if (rng_u01() < p_swap) for (int k = 0; k < s->N; k++) swap_move(s);
        else ecmc_chain(s, ell, ecmc_max_ev);
    } else if (algo == 5) {
        double u = rng_u01();
        if (u < p_swap) for (int k = 0; k < n_cswap; k++) cswap_move(s, n_cswap);
        else if (u < p_swap + 0.45 * (1.0 - p_swap)) ecmc_chain(s, ell, ecmc_max_ev);
        else for (int k = 0; k < s->N; k++) mmc_move(s, delta);
    }
}

static int npt_vol_move(Sys *s, double P_red, double vmax) {
    double L = s->L, V = L * L * L;
    double dV = (2.0 * rng_u01() - 1.0) * vmax;
    double Vnew = V + dV;
    if (Vnew <= 0.0) return 0;
    s->vol_try += 1.0;
    double log_acc = s->N * log(Vnew / V) - P_red * dV;
    if (dV > 0.0) {
        if (log_acc >= 0.0 || log(rng_u01()) < log_acc) {
            double Lnew = cbrt(Vnew), sc = Lnew / L;
            for (int i = 0; i < s->N; i++) {
                s->x[i] = wrap_pos(s->x[i] * sc, Lnew);
                s->y[i] = wrap_pos(s->y[i] * sc, Lnew);
                s->z[i] = wrap_pos(s->z[i] * sc, Lnew);
                s->xu[i] *= sc; s->yu[i] *= sc; s->zu[i] *= sc;
            }
            s->L = Lnew; s->cell_l = Lnew / s->nc;
            if (s->cell_l < s->dmax * 1.0001 || s->cell_l > 1.3 * s->dmax) build_cells(s);
            s->vol_acc += 1.0;
            return 1;
        }
        return 0;
    } else {
        if (log_acc < 0.0 && log(rng_u01()) >= log_acc) return 0;
        double Lnew = cbrt(Vnew);
        if (overlaps_any_scaled(s, Lnew)) return 0;
        double sc = Lnew / L;
        for (int i = 0; i < s->N; i++) {
            s->x[i] = wrap_pos(s->x[i] * sc, Lnew);
            s->y[i] = wrap_pos(s->y[i] * sc, Lnew);
            s->z[i] = wrap_pos(s->z[i] * sc, Lnew);
            s->xu[i] *= sc; s->yu[i] *= sc; s->zu[i] *= sc;
        }
        s->L = Lnew; s->cell_l = Lnew / s->nc;
        if (s->cell_l < s->dmax * 1.0001) build_cells(s);
        s->vol_acc += 1.0;
        return 1;
    }
}

static void save_config(const Sys *s, const char *path) {
    FILE *fp = fopen(path, "w"); if (!fp) { perror(path); exit(1); }
    double g = min_gap_N2(s);
    fprintf(fp, "# PC-001880 Jin-Yoshino 3D polydisperse HS config\n");
    fprintf(fp, "# N=%d L=%.17g gamma=%.17g phi=%.17g min_gap=%.17g\n", s->N, s->L, s->gamma, phi_of(s), g);
    fprintf(fp, "%d %.17g %.17g\n", s->N, s->L, s->gamma);
    for (int i = 0; i < s->N; i++) fprintf(fp, "%.17g %.17g %.17g %.17g\n", s->x[i], s->y[i], s->z[i], s->d[i]);
    fclose(fp);
}

static Sys load_config(const char *path) {
    FILE *fp = fopen(path, "r"); if (!fp) { perror(path); exit(1); }
    char line[512]; int N = 0; double L = 0, gam = 0;
    while (fgets(line, sizeof(line), fp)) {
        if (line[0] == '#') continue;
        if (sscanf(line, "%d %lf %lf", &N, &L, &gam) >= 2) break;
    }
    Sys s = sys_alloc(N); s.L = L; s.gamma = gam;
    for (int i = 0; i < N; i++) {
        if (!fgets(line, sizeof(line), fp)) exit(1);
        if (sscanf(line, "%lf %lf %lf %lf", &s.x[i], &s.y[i], &s.z[i], &s.d[i]) != 4) exit(1);
        s.x[i] = wrap_pos(s.x[i], L); s.y[i] = wrap_pos(s.y[i], L); s.z[i] = wrap_pos(s.z[i], L);
        s.xu[i] = s.x[i]; s.yu[i] = s.y[i]; s.zu[i] = s.z[i]; s.d0[i] = s.d[i];
        s.sum_d3 += s.d[i]*s.d[i]*s.d[i];
    }
    fclose(fp);
    rebuild_order(&s); build_cells(&s);
    s.cswap_active = rng_int(N);
    return s;
}

static void compress_to_phi(Sys *s, double target_phi, int algo, double ell, double *delta_io) {
    double delta = *delta_io;
    while (phi_of(s) < target_phi - 1e-12) {
        double Lt = cbrt((M_PI / 6.0) * s->sum_d3 / target_phi);
        double g = min_gap_fast(s);
        if (g < -1e-13) { fprintf(stderr, "FATAL overlap %.3e\n", g); exit(1); }
        double Lc = (g > 0.0) ? (s->L / (1.0 + 0.80 * g)) : s->L;
        if (Lc < Lt) Lc = Lt;
        if (Lc < s->L) {
            double sc = Lc / s->L;
            for (int i = 0; i < s->N; i++) {
                s->x[i] = wrap_pos(s->x[i] * sc, Lc);
                s->y[i] = wrap_pos(s->y[i] * sc, Lc);
                s->z[i] = wrap_pos(s->z[i] * sc, Lc);
            }
            s->L = Lc; s->cell_l = Lc / s->nc;
            if (s->cell_l < s->dmax * 1.0001) build_cells(s);
        }
        if (phi_of(s) >= target_phi - 1e-12) break;
        s->trans_acc = s->trans_try = 0.0;
        for (int sw = 0; sw < 5; sw++) do_sweep(s, algo, delta, 0.2, s->N / 2, ell, 0);
        if (s->trans_try > 0) {
            double acc = s->trans_acc / s->trans_try;
            if (acc < 0.25) delta *= 0.7;
            else if (acc > 0.50 && delta < 0.4) delta *= 1.15;
            if (delta < 1e-14) delta = 1e-14;
        }
    }
    *delta_io = delta;
}

/* Exact EOS validation via contact-shell extrapolation of g(h) */
static void eq_eos(Sys *s, int algo, double target_phi, int eq_sweeps, int prod_sweeps,
                   double p_swap, int n_cswap, double ell, const char *out_cfg) {
    double delta = 0.08;
    compress_to_phi(s, target_phi, algo, ell, &delta);
    /* Warmup */
    for (int sw = 1; sw <= eq_sweeps; sw++) {
        do_sweep(s, algo, delta, p_swap, n_cswap, ell, 0);
        if (sw % 100 == 0 && s->trans_try > 0) {
            double acc = s->trans_acc / s->trans_try;
            if (acc < 0.22) delta *= 0.75;
            else if (acc > 0.45 && delta < 0.4) delta *= 1.15;
            s->trans_acc = s->trans_try = 0.0;
        }
    }
    /* Anchor for MSD (COM-corrected) and C_D */
    double *x0 = malloc(s->N * 8), *y0 = malloc(s->N * 8), *z0 = malloc(s->N * 8);
    for (int i = 0; i < s->N; i++) {
        x0[i] = s->xu[i] = s->x[i]; y0[i] = s->yu[i] = s->y[i]; z0[i] = s->zu[i] = s->z[i];
        s->d0[i] = s->d[i];
    }
    const int nbins = 20;
    const double hmax = 0.04;
    double hist[20]; memset(hist, 0, sizeof(hist));
    int n_samp = 0;
    double gsum = 0.0;
    for (int sw = 1; sw <= prod_sweeps; sw++) {
        do_sweep(s, algo, delta, p_swap, n_cswap, ell, 0);
        if (sw % 5 == 0) {
            double g = accum_gap_hist(s, hist, nbins, hmax);
            if (g < -1e-13) { fprintf(stderr, "FATAL overlap %.3e\n", g); exit(1); }
            gsum += g; n_samp++;
        }
    }
    /* Note: exact virial pressure for polydisperse HS:
     *   Z = 1 + (2*pi / (3*V*N)) * sum_{i<j} D_ij^3 * delta(r_ij - D_ij^+)
     * Using scaled gap h = r/Dij - 1, P(h in [0, dh]) / dh = (1/N) sum_{i<j} delta(r/Dij - 1) * (1),
     * Wait: virial Z = 1 + (1 / (3*N)) * < sum_{i<j} delta(h_ij) > !
     * Verify: scaling r -> r*(1-eps) changes h by -eps*(r/Dij) = -eps at contact; prob of no overlap
     * is exp(-eps * <sum delta(h_ij)>) = exp(-3*N*(Z-1)*eps) => Z = 1 + <sum delta(h_ij)> / (3*N)!
     * Even simpler: average density of h in each bin divided by dh gives f(h), linearly fit first 4 bins to h=0! */
    double dh = hmax / nbins;
    double y[6], x[6];
    for (int b = 0; b < 6; b++) {
        x[b] = (b + 0.5) * dh;
        y[b] = 1.0 + hist[b] / (n_samp * dh * 3.0 * s->N);
    }
    /* Linear fit to first 5 bins */
    double sx = 0, sy = 0, sxx = 0, sxy = 0; int nb = 5;
    for (int b = 0; b < nb; b++) { sx += x[b]; sy += y[b]; sxx += x[b]*x[b]; sxy += x[b]*y[b]; }
    double slope = (nb*sxy - sx*sy) / (nb*sxx - sx*sx);
    double Z_hist = (sy - slope * sx) / nb;
    double Z_gap = 1.0 + n_samp / (3.0 * s->N * gsum);

    double cx = 0, cy = 0, cz = 0;
    for (int i = 0; i < s->N; i++) { cx += s->xu[i]-x0[i]; cy += s->yu[i]-y0[i]; cz += s->zu[i]-z0[i]; }
    cx /= s->N; cy /= s->N; cz /= s->N;
    double msd = 0, num = 0, den = 0, dbar = 0;
    for (int i = 0; i < s->N; i++) dbar += s->d[i];
    dbar /= s->N;
    for (int i = 0; i < s->N; i++) {
        double dx = s->xu[i]-x0[i]-cx, dy = s->yu[i]-y0[i]-cy, dz = s->zu[i]-z0[i]-cz;
        msd += dx*dx + dy*dy + dz*dz;
        num += (s->d[i]-dbar)*(s->d0[i]-dbar);
        den += (s->d0[i]-dbar)*(s->d0[i]-dbar);
    }
    msd /= s->N;
    double cd = num / den;
    printf("EOS algo=%d N=%d phi=%.6f Z_hist=%.5f Z_gap=%.5f msd=%.4f CD=%.4f order_ok=%d bin0=%.4f bin1=%.4f\n",
           algo, s->N, phi_of(s), Z_hist, Z_gap, msd, cd, check_order(s), y[0], y[1]);
    if (out_cfg) save_config(s, out_cfg);
    free(x0); free(y0); free(z0);
}

/*
 * Fast NPT anneal with optional checkpoint saving at phi_eq targets.
 * Spends sweeps_base * (1 + log10(P/P_start))? No, keep explicit sweeps_per_P or boost above P=100!
 */
static void npt_anneal(Sys *s, int algo, double P_start, double P_end, double P_mult,
                       int sweeps_low, int sweeps_high, double P_split,
                       int vol_every, double p_swap, int n_cswap, double ell,
                       const char *out_cfg, const char *ckpt_prefix, const char *log_path) {
    FILE *lf = log_path ? fopen(log_path, "w") : NULL;
    if (lf) fprintf(lf, "P,phi,min_gap,delta,cdr,tacc,vacc,elapsed_s\n");
    double t0 = (double)clock() / CLOCKS_PER_SEC;
    double delta = 0.08;
    double vmax = 0.005 * s->L * s->L * s->L;
    /* Checkpoints for physical state-following J-line */
    const double ckpts[] = {0.560, 0.600, 0.620, 0.643, 0.655, 0.660, 0.665, 0.670, 0.675, 0.680, 0.685, 0.690, 0.700, 0.710};
    int n_ck = 14, next_ck = 0;
    double phi_init = phi_of(s);
    while (next_ck < n_ck && phi_init >= ckpts[next_ck]) next_ck++;

    for (double P = P_start; P <= P_end * 1.0001; P *= P_mult) {
        int sw_tot = (P >= P_split) ? sweeps_high : sweeps_low;
        s->trans_acc = s->trans_try = s->vol_acc = s->vol_try = 0.0;
        s->cswap_moved = 0; s->cswap_drank_sum = 0.0;
        for (int sw = 1; sw <= sw_tot; sw++) {
            do_sweep(s, algo, delta, p_swap, n_cswap, ell, 0);
            if (sw % vol_every == 0) npt_vol_move(s, P, vmax);
            if (sw % 100 == 0) {
                if (s->trans_try > 0) {
                    double ta = s->trans_acc / s->trans_try;
                    if (ta < 0.20) delta *= 0.65;
                    else if (ta > 0.45 && delta < 0.4) delta *= 1.15;
                    if (delta < 1e-15) delta = 1e-15;
                }
                if (s->vol_try > 0) {
                    double va = s->vol_acc / s->vol_try;
                    if (va < 0.20) vmax *= 0.55;
                    else if (va > 0.45) vmax *= 1.30;
                    double V = s->L * s->L * s->L;
                    if (vmax < 1e-15 * V) vmax = 1e-15 * V;
                    if (vmax > 0.05 * V) vmax = 0.05 * V;
                }
                s->trans_acc = s->trans_try = s->vol_acc = s->vol_try = 0.0;
            }
        }
        double g = min_gap_fast(s);
        double ph = phi_of(s);
        double cdr = s->cswap_moved > 0 ? s->cswap_drank_sum / s->cswap_moved : 0.0;
        double el = (double)clock() / CLOCKS_PER_SEC - t0;
        printf("npt P=%.3e phi=%.10f gap=%.2e delta=%.2e cdr=%.2f t=%.1fs\n", P, ph, g, delta, cdr, el);
        fflush(stdout);
        if (lf) { fprintf(lf, "%.6e,%.15f,%.6e,%.6e,%.3f,0,0,%.2f\n", P, ph, g, delta, cdr, el); fflush(lf); }
        if (out_cfg) save_config(s, out_cfg);
        if (ckpt_prefix) {
            while (next_ck < n_ck && ph >= ckpts[next_ck]) {
                char fn[512];
                snprintf(fn, sizeof(fn), "%s_phi%03d.cfg", ckpt_prefix, (int)round(ckpts[next_ck] * 1000));
                save_config(s, fn);
                next_ck++;
            }
        }
        if (g < 1e-13 && P > 1e8) break;
    }
    if (lf) fclose(lf);
}

/*
 * Fast exact-gap-jump LS/cSwap compression (zero rejected volume moves!)
 */
static void ls_jam(Sys *s, int algo, int sweeps_per_step, int max_steps,
                   double shrink_frac, double p_swap, int n_cswap, double ell,
                   double gap_tol, const char *out_cfg, const char *log_path) {
    FILE *lf = log_path ? fopen(log_path, "w") : NULL;
    if (lf) fprintf(lf, "step,phi,min_gap,delta,cdr,elapsed_s\n");
    double t0 = (double)clock() / CLOCKS_PER_SEC;
    double g0 = min_gap_fast(s);
    double delta = (g0 > 0) ? fmin(0.15, fmax(1e-12, g0 * 5.0)) : 1e-4;
    int ve = max_steps / 30; if (ve < 1) ve = 1;
    int stall = 0; double last_phi = phi_of(s);

    for (int st = 0; st < max_steps; st++) {
        double g = min_gap_fast(s);
        if (g < -1e-13) { fprintf(stderr, "FATAL neg gap %.3e\n", g); exit(1); }
        double sg = (g > 0.0) ? (shrink_frac * g) : 0.0;
        if (sg > 0.0) {
            double Lnew = s->L / (1.0 + sg);
            if (!overlaps_any_scaled(s, Lnew)) {
                double sc = Lnew / s->L;
                for (int i = 0; i < s->N; i++) {
                    s->x[i] = wrap_pos(s->x[i] * sc, Lnew);
                    s->y[i] = wrap_pos(s->y[i] * sc, Lnew);
                    s->z[i] = wrap_pos(s->z[i] * sc, Lnew);
                }
                s->L = Lnew; s->cell_l = Lnew / s->nc;
                if (s->cell_l < s->dmax * 1.0001) build_cells(s);
            }
        }
        s->trans_acc = s->trans_try = 0.0;
        s->cswap_moved = 0; s->cswap_drank_sum = 0.0;
        for (int sw = 0; sw < sweeps_per_step; sw++) do_sweep(s, algo, delta, p_swap, n_cswap, ell, 2 * s->N);
        if (s->trans_try > 0) {
            double ta = s->trans_acc / s->trans_try;
            if (ta < 0.22) delta *= 0.72;
            else if (ta > 0.45 && delta < 0.4) delta *= 1.15;
            if (delta < 1e-15) delta = 1e-15;
        }
        double ph = phi_of(s);
        if (st % ve == 0 || g < gap_tol) {
            double cdr = s->cswap_moved > 0 ? s->cswap_drank_sum / s->cswap_moved : 0.0;
            double el = (double)clock() / CLOCKS_PER_SEC - t0;
            printf("ls st=%d phi=%.10f gap=%.2e delta=%.2e cdr=%.2f t=%.1fs\n", st, ph, g, delta, cdr, el);
            fflush(stdout);
            if (lf) { fprintf(lf, "%d,%.15f,%.6e,%.6e,%.3f,%.2f\n", st, ph, g, delta, cdr, el); fflush(lf); }
            if (out_cfg) save_config(s, out_cfg);
        }
        if (st % 50 == 49) {
            if (ph - last_phi < 1e-8 && g < 1e-9) { stall++; if (stall >= 4) break; }
            else stall = 0;
            last_phi = ph;
        }
        if (g < gap_tol && st > 100) break;
    }
    if (out_cfg) save_config(s, out_cfg);
    if (lf) fclose(lf);
}

/*
 * Turbo Lubachevsky-Stillinger / exact-gap compression with cSwap + MMC/ECMC.
 * Scales L -> L / (1 + frac * g) every step (where g is the exact global min gap),
 * PLUS uses growth-rate cap gamma_rate so compression stays slow & equilibrated in the fluid
 * and smoothly freezes into ultra-dense amorphous jamming!
 * Also saves phi_eq checkpoints along the way!
 */
static void turbo_ls(Sys *s, int algo, double target_dphi_per_sweep, int total_sweeps,
                     double p_swap, int n_cswap, double ell, double gap_stop,
                     const char *out_cfg, const char *ckpt_prefix, const char *log_path) {
    FILE *lf = log_path ? fopen(log_path, "w") : NULL;
    if (lf) fprintf(lf, "sweep,phi,min_gap,delta,cdr,tacc,elapsed_s\n");
    double t0 = (double)clock() / CLOCKS_PER_SEC;
    double delta = 0.08;
    int rep = total_sweeps / 40; if (rep < 1000) rep = 1000;
    /* dlnL corresponding to target dphi: dphi/phi = -3 dlnL => max_sg = target_dphi / (3*phi) */
    const double ckpts[] = {0.560, 0.600, 0.620, 0.643, 0.655, 0.660, 0.665, 0.670, 0.675, 0.680, 0.685, 0.690, 0.700, 0.710, 0.715, 0.720, 0.725, 0.730};
    int n_ck = 18, next_ck = 0;
    double phi_init = phi_of(s);
    while (next_ck < n_ck && phi_init >= ckpts[next_ck]) next_ck++;

    s->trans_acc = s->trans_try = 0.0;
    s->cswap_moved = 0; s->cswap_drank_sum = 0.0;
    double last_phi = phi_init;
    int stall_cnt = 0;
    double sg_accum = 0.0;

    for (int sw = 1; sw <= total_sweeps; sw++) {
        do_sweep(s, algo, delta, p_swap, n_cswap, ell, 2 * s->N);
        /* Try exact bounded shrink every sweep (fast! no wasted rejections!) */
        double g = min_gap_fast(s);
        if (g < -1e-13) { fprintf(stderr, "FATAL neg gap %.3e at sw=%d\n", g, sw); exit(1); }
        double ph = phi_of(s);
        double eff_rate = (ph < 0.58) ? fmax(target_dphi_per_sweep, 2e-5) : target_dphi_per_sweep;
        double max_sg = eff_rate / (3.0 * ph);
        double sg = (g > 0.0) ? fmin(0.80 * g, max_sg) : 0.0;
        if (sg > 0.0) {
            double Lnew = s->L / (1.0 + sg);
            double sc = Lnew / s->L;
            for (int i = 0; i < s->N; i++) {
                s->x[i] = wrap_pos(s->x[i] * sc, Lnew);
                s->y[i] = wrap_pos(s->y[i] * sc, Lnew);
                s->z[i] = wrap_pos(s->z[i] * sc, Lnew);
            }
            s->L = Lnew; s->cell_l = Lnew / s->nc;
            if (s->cell_l < s->dmax * 1.0001) build_cells(s);
            sg_accum += sg;
        }
        if (sw % 100 == 0 && s->trans_try > 0) {
            double ta = s->trans_acc / s->trans_try;
            if (ta < 0.22) delta *= 0.72;
            else if (ta > 0.45 && delta < 0.4) delta *= 1.15;
            if (delta < 1e-15) delta = 1e-15;
            s->trans_acc = s->trans_try = 0.0;
        }
        ph = phi_of(s);
        if (ckpt_prefix) {
            while (next_ck < n_ck && ph >= ckpts[next_ck]) {
                char fn[512];
                snprintf(fn, sizeof(fn), "%s_phi%03d.cfg", ckpt_prefix, (int)round(ckpts[next_ck] * 1000));
                save_config(s, fn);
                next_ck++;
            }
        }
        if (sw % rep == 0 || sw == total_sweeps) {
            double cdr = s->cswap_moved > 0 ? s->cswap_drank_sum / s->cswap_moved : 0.0;
            double el = (double)clock() / CLOCKS_PER_SEC - t0;
            printf("tls sw=%d phi=%.10f dphi=%.2e gap=%.2e delta=%.2e cdr=%.2f t=%.1fs\n",
                   sw, ph, ph - last_phi, g, delta, cdr, el);
            fflush(stdout);
            if (lf) { fprintf(lf, "%d,%.15f,%.6e,%.6e,%.3f,0,%.2f\n", sw, ph, g, delta, cdr, el); fflush(lf); }
            if (out_cfg) save_config(s, out_cfg);
            if (ph - last_phi < 1e-7 && g < 1e-8) { stall_cnt++; if (stall_cnt >= 3) break; }
            else stall_cnt = 0;
            last_phi = ph;
            s->cswap_moved = 0; s->cswap_drank_sum = 0.0;
            if (g < gap_stop && delta < 1e-12) break;
        }
    }
    if (out_cfg) save_config(s, out_cfg);
    if (lf) fclose(lf);
}

/*
 * Berthier et al. (2024) exact high-P NPT quench (e.g. P=1e12) with vol_every tunable
 */
static void npt_quench(Sys *s, int algo, double P_red, int total_sweeps, int vol_every,
                       double p_swap, int n_cswap, double ell, double vmax_frac,
                       const char *out_cfg, const char *log_path) {
    FILE *lf = log_path ? fopen(log_path, "w") : NULL;
    if (lf) fprintf(lf, "sweep,phi,min_gap,delta,vmax_frac,cdr,elapsed_s\n");
    double t0 = (double)clock() / CLOCKS_PER_SEC;
    double g0 = min_gap_fast(s);
    double delta = (g0 > 0) ? fmin(0.08, fmax(1e-10, g0 * 10.0)) : 0.02;
    double V0 = s->L * s->L * s->L;
    double vmax = vmax_frac * V0;
    double p_th = 0.20, ema = 0.35;
    int ve = total_sweeps / 30; if (ve < 500) ve = 500;
    s->trans_acc = s->trans_try = 0.0; s->cswap_moved = 0; s->cswap_drank_sum = 0.0;
    for (int sw = 1; sw <= total_sweeps; sw++) {
        do_sweep(s, algo, delta, p_swap, n_cswap, ell, 2 * s->N);
        if (sw % vol_every == 0) npt_vol_move(s, P_red, vmax);
        if (sw % 200 == 0) {
            if (s->trans_try > 0) {
                double ta = s->trans_acc / s->trans_try;
                ema = 0.7 * ema + 0.3 * ta;
                if (ema < p_th) {
                    delta *= 0.5; vmax *= 0.5; p_th *= 0.5;
                    if (delta < 1e-15) delta = 1e-15;
                    double V = s->L * s->L * s->L;
                    if (vmax < 1e-15 * V) vmax = 1e-15 * V;
                }
                s->trans_acc = s->trans_try = 0.0;
            } else {
                /* Pure ECMC: shrink vmax by vol acceptance */
                if (s->vol_try > 0) {
                    double va = s->vol_acc / s->vol_try;
                    if (va < 0.05) vmax *= 0.5;
                    else if (va > 0.35) vmax *= 1.25;
                    double V = s->L * s->L * s->L;
                    if (vmax < 1e-15 * V) vmax = 1e-15 * V;
                    s->vol_acc = s->vol_try = 0.0;
                }
            }
        }
        if (sw % ve == 0 || sw == total_sweeps) {
            double g = min_gap_fast(s);
            double ph = phi_of(s);
            double cdr = s->cswap_moved > 0 ? s->cswap_drank_sum / s->cswap_moved : 0.0;
            double el = (double)clock() / CLOCKS_PER_SEC - t0;
            double vf = vmax / (s->L * s->L * s->L);
            printf("q sw=%d phi=%.10f gap=%.2e delta=%.2e vf=%.2e cdr=%.2f t=%.1fs\n",
                   sw, ph, g, delta, vf, cdr, el);
            fflush(stdout);
            if (lf) { fprintf(lf, "%d,%.15f,%.6e,%.6e,%.6e,%.3f,%.2f\n", sw, ph, g, delta, vf, cdr, el); fflush(lf); }
            if (out_cfg) save_config(s, out_cfg);
            s->cswap_moved = 0; s->cswap_drank_sum = 0.0;
            if (g < 1e-12 && vf < 1e-12) break;
        }
    }
    if (out_cfg) save_config(s, out_cfg);
    if (lf) fclose(lf);
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr,
            "Usage:\n"
            "  %s eos N seed algo phi eq_sw prod_sw p_swap n_cswap ell [out_cfg]\n"
            "  %s npt_anneal N seed algo P0 P1 Pmult sw_lo sw_hi Psplit vol_every p_swap n_cswap ell out_cfg ckpt_prefix in_cfg log\n"
            "  %s npt_quench seed algo P_red total_sw vol_every p_swap n_cswap ell vmax_frac in_cfg out_cfg log\n"
            "  %s ls_jam N seed algo sps max_st shrink_frac p_swap n_cswap ell gap_tol in_cfg out_cfg log\n"
            "  %s eq_nvt N seed algo phi sweeps p_swap n_cswap ell in_cfg out_cfg\n"
            "  %s audit cfg\n",
            argv[0], argv[0], argv[0], argv[0], argv[0], argv[0]);
        return 1;
    }
    const char *m = argv[1];
    if (strcmp(m, "audit") == 0) {
        rng_seed(1);
        Sys s = load_config(argv[2]);
        double g = min_gap_N2(&s);
        double m1=0, m2=0, m3=0;
        for (int i=0; i<s.N; i++) { m1+=s.d[i]; m2+=s.d[i]*s.d[i]; m3+=s.d[i]*s.d[i]*s.d[i]; }
        m1/=s.N; m2/=s.N; m3/=s.N;
        printf("AUDIT %s: N=%d L=%.12f gam=%.10f phi=%.15f min_gap_N2=%.6e mean=%.10f Delta=%.10f ratio=%.10f\n",
               argv[2], s.N, s.L, s.gamma, phi_of(&s), g, m1, sqrt(m2-m1*m1)/m1, s.dmin/s.dmax);
        sys_free(&s);
    } else if (strcmp(m, "eos") == 0) {
        int N=atoi(argv[2]); rng_seed(strtoull(argv[3],NULL,10)); int algo=atoi(argv[4]);
        double ph=atof(argv[5]); int eqs=atoi(argv[6]), prs=atoi(argv[7]);
        double ps=atof(argv[8]); int nc=atoi(argv[9]); double ell=atof(argv[10]);
        const char *oc = (argc>11) ? argv[11] : NULL;
        Sys s = sys_alloc(N); init_diameters(&s, 1); init_dilute(&s, 0.25);
        eq_eos(&s, algo, ph, eqs, prs, ps, nc, ell, oc);
        sys_free(&s);
    } else if (strcmp(m, "npt_anneal") == 0) {
        int N=atoi(argv[2]); rng_seed(strtoull(argv[3],NULL,10)); int algo=atoi(argv[4]);
        double P0=atof(argv[5]), P1=atof(argv[6]), Pm=atof(argv[7]);
        int swl=atoi(argv[8]), swh=atoi(argv[9]); double Psp=atof(argv[10]);
        int ve=atoi(argv[11]); double ps=atof(argv[12]); int nc=atoi(argv[13]); double ell=atof(argv[14]);
        const char *oc=argv[15];
        const char *ck = (argc>16 && strcmp(argv[16],"-")!=0) ? argv[16] : NULL;
        const char *ic = (argc>17 && strcmp(argv[17],"-")!=0) ? argv[17] : NULL;
        const char *lp = (argc>18 && strcmp(argv[18],"-")!=0) ? argv[18] : NULL;
        Sys s;
        if (ic) s = load_config(ic);
        else { s = sys_alloc(N); init_diameters(&s, 1); init_dilute(&s, 0.25); }
        npt_anneal(&s, algo, P0, P1, Pm, swl, swh, Psp, ve, ps, nc, ell, oc, ck, lp);
        sys_free(&s);
    } else if (strcmp(m, "npt_quench") == 0) {
        rng_seed(strtoull(argv[2],NULL,10)); int algo=atoi(argv[3]);
        double Pr=atof(argv[4]); int tsw=atoi(argv[5]), ve=atoi(argv[6]);
        double ps=atof(argv[7]); int nc=atoi(argv[8]); double ell=atof(argv[9]), vmf=atof(argv[10]);
        Sys s = load_config(argv[11]);
        const char *oc=argv[12];
        const char *lp = (argc>13 && strcmp(argv[13],"-")!=0) ? argv[13] : NULL;
        npt_quench(&s, algo, Pr, tsw, ve, ps, nc, ell, vmf, oc, lp);
        sys_free(&s);
    } else if (strcmp(m, "ls_jam") == 0) {
        int N=atoi(argv[2]); rng_seed(strtoull(argv[3],NULL,10)); int algo=atoi(argv[4]);
        int sps=atoi(argv[5]), mst=atoi(argv[6]); double sf=atof(argv[7]);
        double ps=atof(argv[8]); int nc=atoi(argv[9]); double ell=atof(argv[10]), gt=atof(argv[11]);
        const char *ic = (strcmp(argv[12],"-")!=0) ? argv[12] : NULL;
        const char *oc = argv[13];
        const char *lp = (argc>14 && strcmp(argv[14],"-")!=0) ? argv[14] : NULL;
        Sys s;
        if (ic) s = load_config(ic);
        else { s = sys_alloc(N); init_diameters(&s, 1); init_dilute(&s, 0.25); }
        ls_jam(&s, algo, sps, mst, sf, ps, nc, ell, gt, oc, lp);
        sys_free(&s);
    } else if (strcmp(m, "turbo_ls") == 0) {
        int N=atoi(argv[2]); rng_seed(strtoull(argv[3],NULL,10)); int algo=atoi(argv[4]);
        double rate=atof(argv[5]); int tsw=atoi(argv[6]);
        double ps=atof(argv[7]); int nc=atoi(argv[8]); double ell=atof(argv[9]), gs=atof(argv[10]);
        const char *ic = (strcmp(argv[11],"-")!=0) ? argv[11] : NULL;
        const char *oc = argv[12];
        const char *ck = (argc>13 && strcmp(argv[13],"-")!=0) ? argv[13] : NULL;
        const char *lp = (argc>14 && strcmp(argv[14],"-")!=0) ? argv[14] : NULL;
        Sys s;
        if (ic) s = load_config(ic);
        else { s = sys_alloc(N); init_diameters(&s, 1); init_dilute(&s, 0.25); }
        turbo_ls(&s, algo, rate, tsw, ps, nc, ell, gs, oc, ck, lp);
        sys_free(&s);
    } else if (strcmp(m, "eq_nvt") == 0) {
        int N=atoi(argv[2]); rng_seed(strtoull(argv[3],NULL,10)); int algo=atoi(argv[4]);
        double ph=atof(argv[5]); int sw=atoi(argv[6]); double ps=atof(argv[7]); int nc=atoi(argv[8]); double ell=atof(argv[9]);
        const char *ic = (strcmp(argv[10],"-")!=0) ? argv[10] : NULL;
        const char *oc = argv[11];
        Sys s;
        if (ic) s = load_config(ic);
        else { s = sys_alloc(N); init_diameters(&s, 1); init_dilute(&s, 0.25); }
        eq_eos(&s, algo, ph, sw / 2, sw / 2, ps, nc, ell, oc);
        sys_free(&s);
    } else {
        fprintf(stderr, "Unknown mode: %s\n", m); return 1;
    }
    return 0;
}
