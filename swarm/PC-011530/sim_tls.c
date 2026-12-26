/*
 * sim_tls.c - Fast 3D polydisperse soft-sphere glass generator (swap MC),
 * landscape explorer (Bussi MD + FIRE quench), CI-NEB, and 1D Schrodinger solver.
 *
 * Model: Ninarello, Berthier, Coslovich, PRX 7, 021039 (2017)
 *        (identical to Khomenko et al. PRL 2020 / PRM 2021, Ciarella et al. Nat. Commun. 2023,
 *         and Cang & Wang arXiv:2612.13895v1).
 *
 * Optimizations: per-system Verlet pair list (exact rebuild check), Marsaglia-Tsang exact
 * Chi^2 sampler for Bussi thermostat, FIRE minimizer with adaptive timestep.
 *
 * Compile: gcc -O3 -Wall -Wextra -o sim_tls sim_tls.c -lm
 */
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static const double XC = 1.25;
static const double EPS_NA = 0.2;
static const double SIG_MIN = 0.73;
static const double SIG_MAX = 1.62;
static double C0, C2, C4;

static void init_pot_consts(void) {
    double xc2 = XC * XC;
    double xc12 = pow(XC, 12.0);
    C0 = -28.0 / xc12;
    C2 =  48.0 / (xc12 * xc2);
    C4 = -21.0 / (xc12 * xc2 * xc2);
}

/* xoshiro256** PRNG */
typedef struct { uint64_t s[4]; int has_g; double g_cache; } rng_t;
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_u64(rng_t *r) {
    uint64_t res = rotl(r->s[1] * 5ULL, 7) * 9ULL;
    uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0]; r->s[3] ^= r->s[1]; r->s[1] ^= r->s[2]; r->s[0] ^= r->s[3];
    r->s[2] ^= t; r->s[3] = rotl(r->s[3], 45);
    return res;
}
static inline void rng_seed(rng_t *r, uint64_t seed) {
    uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
    for (int i = 0; i < 4; i++) {
        z += 0x9e3779b97f4a7c15ULL;
        uint64_t x = z;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        r->s[i] = x ^ (x >> 31);
    }
    r->has_g = 0; r->g_cache = 0.0;
}
static inline double rng_uni(rng_t *r) {
    return (rng_u64(r) >> 11) * (1.0 / 9007199254740992.0);
}
static inline double rng_gauss(rng_t *r) {
    if (r->has_g) { r->has_g = 0; return r->g_cache; }
    double u1 = rng_uni(r); if (u1 < 1e-30) u1 = 1e-30;
    double u2 = rng_uni(r);
    double mag = sqrt(-2.0 * log(u1));
    r->g_cache = mag * sin(2.0 * M_PI * u2);
    r->has_g = 1;
    return mag * cos(2.0 * M_PI * u2);
}
/* Exact Gamma(shape, 1) via Marsaglia & Tsang (2000) for shape >= 1 */
static double rng_gamma(rng_t *r, double shape) {
    double d = shape - 1.0 / 3.0;
    double c = 1.0 / sqrt(9.0 * d);
    for (;;) {
        double x, v;
        do {
            x = rng_gauss(r);
            v = 1.0 + c * x;
        } while (v <= 0.0);
        v = v * v * v;
        double u = rng_uni(r);
        if (u < 1.0 - 0.0331 * x * x * x * x) return d * v;
        if (log(u) < 0.5 * x * x + d * (1.0 - v + log(v))) return d * v;
    }
}

static inline double min_img(double dx, double L, double invL) {
    double hL = 0.5 * L;
    if (dx > hL) { dx -= L; if (dx > hL) dx -= L * nearbyint(dx * invL); }
    else if (dx < -hL) { dx += L; if (dx < -hL) dx += L * nearbyint(-dx * invL); }
    return dx;
}
static inline double pair_sig(double si, double sj) {
    return 0.5 * (si + sj) * (1.0 - EPS_NA * fabs(si - sj));
}

typedef struct {
    int N;
    double rho, L, invL;
    double *r, *sig, *f, *v;
    /* cell list (used for swap MC and Verlet builds) */
    int nc, ncell;
    double cell_sz;
    int *head, *next, *prev, *cid;
    /* Verlet neighbor list (pairs i < j) */
    int n_pairs, cap_pairs;
    int *pi, *pj;
    double *psij, *prc2, *pis2;
    double *r_ref;
    double skin;
    int vlist_valid;
} sys_t;

static void sys_alloc(sys_t *s, int N, double rho) {
    s->N = N; s->rho = rho;
    s->L = cbrt((double)N / rho);
    s->invL = 1.0 / s->L;
    s->r   = (double*)calloc(3 * N, sizeof(double));
    s->sig = (double*)calloc(N, sizeof(double));
    s->f   = (double*)calloc(3 * N, sizeof(double));
    s->v   = (double*)calloc(3 * N, sizeof(double));
    double rcut_max = XC * SIG_MAX;
    s->nc = (int)floor(s->L / rcut_max);
    if (s->nc < 3) s->nc = 3;
    s->ncell = s->nc * s->nc * s->nc;
    s->cell_sz = s->L / s->nc;
    s->head = (int*)malloc(s->ncell * sizeof(int));
    s->next = (int*)malloc(N * sizeof(int));
    s->prev = (int*)malloc(N * sizeof(int));
    s->cid  = (int*)malloc(N * sizeof(int));
    s->skin = 0.25;
    s->cap_pairs = N * 60;
    s->n_pairs = 0;
    s->pi = (int*)malloc(s->cap_pairs * sizeof(int));
    s->pj = (int*)malloc(s->cap_pairs * sizeof(int));
    s->psij = (double*)malloc(s->cap_pairs * sizeof(double));
    s->prc2 = (double*)malloc(s->cap_pairs * sizeof(double));
    s->pis2 = (double*)malloc(s->cap_pairs * sizeof(double));
    s->r_ref = (double*)malloc(3 * N * sizeof(double));
    s->vlist_valid = 0;
}

static void sys_free(sys_t *s) {
    free(s->r); free(s->sig); free(s->f); free(s->v);
    free(s->head); free(s->next); free(s->prev); free(s->cid);
    free(s->pi); free(s->pj); free(s->psij); free(s->prc2); free(s->pis2);
    free(s->r_ref);
}

static inline int pos_to_cell(const sys_t *s, double x, double y, double z) {
    double wx = x - s->L * floor(x * s->invL);
    double wy = y - s->L * floor(y * s->invL);
    double wz = z - s->L * floor(z * s->invL);
    int ix = (int)floor(wx / s->cell_sz);
    int iy = (int)floor(wy / s->cell_sz);
    int iz = (int)floor(wz / s->cell_sz);
    if (ix >= s->nc) ix = s->nc - 1;
    if (ix < 0) ix = 0;
    if (iy >= s->nc) iy = s->nc - 1;
    if (iy < 0) iy = 0;
    if (iz >= s->nc) iz = s->nc - 1;
    if (iz < 0) iz = 0;
    return (ix * s->nc + iy) * s->nc + iz;
}

static void cell_rebuild(sys_t *s, const double *pos) {
    for (int c = 0; c < s->ncell; c++) s->head[c] = -1;
    for (int i = 0; i < s->N; i++) {
        int c = pos_to_cell(s, pos[3*i], pos[3*i+1], pos[3*i+2]);
        s->cid[i] = c;
        s->prev[i] = -1;
        s->next[i] = s->head[c];
        if (s->head[c] >= 0) s->prev[s->head[c]] = i;
        s->head[c] = i;
    }
}

static inline void cell_move(sys_t *s, int i, int newc) {
    int oldc = s->cid[i];
    if (oldc == newc) return;
    if (s->prev[i] >= 0) s->next[s->prev[i]] = s->next[i];
    else s->head[oldc] = s->next[i];
    if (s->next[i] >= 0) s->prev[s->next[i]] = s->prev[i];
    s->cid[i] = newc;
    s->prev[i] = -1;
    s->next[i] = s->head[newc];
    if (s->head[newc] >= 0) s->prev[s->head[newc]] = i;
    s->head[newc] = i;
}

/* Rebuild Verlet neighbor list for position array pos (uses cell list with cell range covering rcut+skin) */
static void vlist_build(sys_t *s, const double *pos) {
    int N = s->N, nc = s->nc;
    double L = s->L, invL = s->invL;
    cell_rebuild(s, pos);
    int rng_c = (int)ceil((XC * SIG_MAX + s->skin) / s->cell_sz);
    if (2 * rng_c + 1 >= nc) rng_c = nc / 2; /* ensure no double counting via j > i */
    /* Handle even nc gracefully by checking full range and j > i + dedup? Wait: for N=1500, nc=5, cell_sz=2.289,
       rcut_max+skin = 2.025+0.45 = 2.475 > 2.289 => rng_c=2 covers 5 cells (exact whole box if nc=5).
       For larger N, nc >= 6, rng_c=2 covers 5 cells cleanly without wrapping twice! */
    int use_full = (2 * rng_c + 1 > nc); /* for nc=5, rng_c=1 => 3 < 5 => uses fast 27-cell list! */
    int np = 0;
    if (use_full) {
        /* For small N (<= ~2000), simple O(N^2) build happens rarely and is exact */
        for (int i = 0; i < N; i++) {
            double xi = pos[3*i], yi = pos[3*i+1], zi = pos[3*i+2], si = s->sig[i];
            for (int j = i + 1; j < N; j++) {
                double rx = min_img(xi - pos[3*j], L, invL);
                double ry = min_img(yi - pos[3*j+1], L, invL);
                double rz = min_img(zi - pos[3*j+2], L, invL);
                double r2 = rx*rx + ry*ry + rz*rz;
                double sij = pair_sig(si, s->sig[j]);
                double rlim = XC * sij + s->skin;
                if (r2 < rlim * rlim) {
                    if (np >= s->cap_pairs) {
                        s->cap_pairs *= 2;
                        s->pi = (int*)realloc(s->pi, s->cap_pairs * sizeof(int));
                        s->pj = (int*)realloc(s->pj, s->cap_pairs * sizeof(int));
                        s->psij = (double*)realloc(s->psij, s->cap_pairs * sizeof(double));
                        s->prc2 = (double*)realloc(s->prc2, s->cap_pairs * sizeof(double));
                        s->pis2 = (double*)realloc(s->pis2, s->cap_pairs * sizeof(double));
                    }
                    s->pi[np] = i; s->pj[np] = j;
                    s->psij[np] = sij;
                    double rc = XC * sij;
                    s->prc2[np] = rc * rc;
                    s->pis2[np] = 1.0 / (sij * sij);
                    np++;
                }
            }
        }
    } else {
        for (int i = 0; i < N; i++) {
            double xi = pos[3*i], yi = pos[3*i+1], zi = pos[3*i+2], si = s->sig[i];
            int c = s->cid[i];
            int ix = c / (nc * nc), iy = (c / nc) % nc, iz = c % nc;
            for (int dx = -rng_c; dx <= rng_c; dx++) {
                int jx = (ix + dx + nc) % nc;
                for (int dy = -rng_c; dy <= rng_c; dy++) {
                    int jy = (iy + dy + nc) % nc;
                    int base = (jx * nc + jy) * nc;
                    for (int dz = -rng_c; dz <= rng_c; dz++) {
                        int jz = (iz + dz + nc) % nc;
                        int j = s->head[base + jz];
                        while (j >= 0) {
                            if (j > i) {
                                double rx = min_img(xi - pos[3*j], L, invL);
                                double ry = min_img(yi - pos[3*j+1], L, invL);
                                double rz = min_img(zi - pos[3*j+2], L, invL);
                                double r2 = rx*rx + ry*ry + rz*rz;
                                double sij = pair_sig(si, s->sig[j]);
                                double rlim = XC * sij + s->skin;
                                if (r2 < rlim * rlim) {
                                    if (np >= s->cap_pairs) {
                                        s->cap_pairs *= 2;
                                        s->pi = (int*)realloc(s->pi, s->cap_pairs * sizeof(int));
                                        s->pj = (int*)realloc(s->pj, s->cap_pairs * sizeof(int));
                                        s->psij = (double*)realloc(s->psij, s->cap_pairs * sizeof(double));
                                        s->prc2 = (double*)realloc(s->prc2, s->cap_pairs * sizeof(double));
                                        s->pis2 = (double*)realloc(s->pis2, s->cap_pairs * sizeof(double));
                                    }
                                    s->pi[np] = i; s->pj[np] = j;
                                    s->psij[np] = sij;
                                    double rc = XC * sij;
                                    s->prc2[np] = rc * rc;
                                    s->pis2[np] = 1.0 / (sij * sij);
                                    np++;
                                }
                            }
                            j = s->next[j];
                        }
                    }
                }
            }
        }
    }
    s->n_pairs = np;
    memcpy(s->r_ref, pos, 3 * N * sizeof(double));
    s->vlist_valid = 1;
}

static inline void vlist_check(sys_t *s, const double *pos) {
    if (!s->vlist_valid) { vlist_build(s, pos); return; }
    double thresh2 = (0.5 * s->skin) * (0.5 * s->skin);
    double L = s->L, invL = s->invL;
    int N = s->N;
    for (int i = 0; i < N; i++) {
        double dx = min_img(pos[3*i]   - s->r_ref[3*i],   L, invL);
        double dy = min_img(pos[3*i+1] - s->r_ref[3*i+1], L, invL);
        double dz = min_img(pos[3*i+2] - s->r_ref[3*i+2], L, invL);
        if (dx*dx + dy*dy + dz*dz > thresh2) {
            vlist_build(s, pos);
            return;
        }
    }
}

/* Single particle local energy (for MC moves, uses cell list) */
static double particle_energy(const sys_t *s, int i, double xi, double yi, double zi, double si, int skip_j) {
    double e = 0.0;
    double L = s->L, invL = s->invL;
    int nc = s->nc;
    int c = pos_to_cell(s, xi, yi, zi);
    int ix = c / (nc * nc), iy = (c / nc) % nc, iz = c % nc;
    for (int dx = -1; dx <= 1; dx++) {
        int jx = (ix + dx + nc) % nc;
        for (int dy = -1; dy <= 1; dy++) {
            int jy = (iy + dy + nc) % nc;
            int base = (jx * nc + jy) * nc;
            for (int dz = -1; dz <= 1; dz++) {
                int jz = (iz + dz + nc) % nc;
                int j = s->head[base + jz];
                while (j >= 0) {
                    if (j != i && j != skip_j) {
                        double rx = min_img(xi - s->r[3*j], L, invL);
                        double ry = min_img(yi - s->r[3*j+1], L, invL);
                        double rz = min_img(zi - s->r[3*j+2], L, invL);
                        double r2 = rx*rx + ry*ry + rz*rz;
                        double sij = pair_sig(si, s->sig[j]);
                        double rc = XC * sij;
                        if (r2 < rc * rc) {
                            double x2 = r2 / (sij * sij);
                            if (x2 < 1e-4) return 1e30;
                            double invx2 = 1.0 / x2;
                            double invx6 = invx2 * invx2 * invx2;
                            e += invx6 * invx6 + C0 + C2 * x2 + C4 * x2 * x2;
                        }
                    }
                    j = s->next[j];
                }
            }
        }
    }
    return e;
}

/* Exact cell-list E and F (for self-test verification) */
static double compute_ef_cell(sys_t *s, const double *pos, double *force) {
    int N = s->N, nc = s->nc;
    double L = s->L, invL = s->invL;
    cell_rebuild(s, pos);
    memset(force, 0, 3 * N * sizeof(double));
    double E = 0.0;
    for (int i = 0; i < N; i++) {
        double xi = pos[3*i], yi = pos[3*i+1], zi = pos[3*i+2], si = s->sig[i];
        int c = s->cid[i];
        int ix = c / (nc * nc), iy = (c / nc) % nc, iz = c % nc;
        for (int dx = -1; dx <= 1; dx++) {
            int jx = (ix + dx + nc) % nc;
            for (int dy = -1; dy <= 1; dy++) {
                int jy = (iy + dy + nc) % nc;
                int base = (jx * nc + jy) * nc;
                for (int dz = -1; dz <= 1; dz++) {
                    int jz = (iz + dz + nc) % nc;
                    int j = s->head[base + jz];
                    while (j >= 0) {
                        if (j > i) {
                            double rx = min_img(xi - pos[3*j], L, invL);
                            double ry = min_img(yi - pos[3*j+1], L, invL);
                            double rz = min_img(zi - pos[3*j+2], L, invL);
                            double r2 = rx*rx + ry*ry + rz*rz;
                            double sij = pair_sig(si, s->sig[j]);
                            double rc = XC * sij;
                            if (r2 < rc * rc) {
                                double is2 = 1.0 / (sij * sij);
                                double x2 = r2 * is2;
                                double invx2 = 1.0 / x2;
                                double invx6 = invx2 * invx2 * invx2;
                                double invx12 = invx6 * invx6;
                                E += invx12 + C0 + C2 * x2 + C4 * x2 * x2;
                                double fac = (12.0 * invx12 * invx2 - 2.0 * C2 - 4.0 * C4 * x2) * is2;
                                double fx = fac * rx, fy = fac * ry, fz = fac * rz;
                                force[3*i] += fx; force[3*i+1] += fy; force[3*i+2] += fz;
                                force[3*j] -= fx; force[3*j+1] -= fy; force[3*j+2] -= fz;
                            }
                        }
                        j = s->next[j];
                    }
                }
            }
        }
    }
    return E;
}

static double compute_ef_novc(sys_t *s, const double *pos, double *force) {
    int N = s->N, np = s->n_pairs;
    double L = s->L, invL = s->invL;
    memset(force, 0, 3 * N * sizeof(double));
    double E = 0.0;
    const int * restrict pi = s->pi;
    const int * restrict pj = s->pj;
    const double * restrict prc2 = s->prc2;
    const double * restrict pis2 = s->pis2;
    for (int p = 0; p < np; p++) {
        int i = pi[p], j = pj[p];
        double rx = min_img(pos[3*i]   - pos[3*j],   L, invL);
        double ry = min_img(pos[3*i+1] - pos[3*j+1], L, invL);
        double rz = min_img(pos[3*i+2] - pos[3*j+2], L, invL);
        double r2 = rx*rx + ry*ry + rz*rz;
        if (r2 < prc2[p]) {
            double is2 = pis2[p];
            double x2 = r2 * is2;
            double invx2 = 1.0 / x2;
            double invx6 = invx2 * invx2 * invx2;
            double invx12 = invx6 * invx6;
            E += invx12 + C0 + C2 * x2 + C4 * x2 * x2;
            double fac = (12.0 * invx12 * invx2 - 2.0 * C2 - 4.0 * C4 * x2) * is2;
            double fx = fac * rx, fy = fac * ry, fz = fac * rz;
            force[3*i] += fx; force[3*i+1] += fy; force[3*i+2] += fz;
            force[3*j] -= fx; force[3*j+1] -= fy; force[3*j+2] -= fz;
        }
    }
    return E;
}

/* Fast Verlet-list E and F */
static double compute_ef(sys_t *s, const double *pos, double *force) {
    vlist_check(s, pos);
    return compute_ef_novc(s, pos, force);
}

static double energy_at_novc(const sys_t *s, const double *pos) {
    int np = s->n_pairs;
    double L = s->L, invL = s->invL;
    double E = 0.0;
    const int * restrict pi = s->pi;
    const int * restrict pj = s->pj;
    const double * restrict prc2 = s->prc2;
    const double * restrict pis2 = s->pis2;
    for (int p = 0; p < np; p++) {
        int i = pi[p], j = pj[p];
        double rx = min_img(pos[3*i]   - pos[3*j],   L, invL);
        double ry = min_img(pos[3*i+1] - pos[3*j+1], L, invL);
        double rz = min_img(pos[3*i+2] - pos[3*j+2], L, invL);
        double r2 = rx*rx + ry*ry + rz*rz;
        if (r2 < prc2[p]) {
            double x2 = r2 * pis2[p];
            double invx2 = 1.0 / x2;
            double invx6 = invx2 * invx2 * invx2;
            E += invx6 * invx6 + C0 + C2 * x2 + C4 * x2 * x2;
        }
    }
    return E;
}

/* Build Verlet union list covering pairs within XC*sij + margin of EITHER rA OR rB */
static void vlist_build_union(sys_t *s, const double *rA, const double *rB, double margin) {
    int N = s->N;
    double L = s->L, invL = s->invL;
    int np = 0;
    for (int i = 0; i < N; i++) {
        double xai = rA[3*i], yai = rA[3*i+1], zai = rA[3*i+2];
        double xbi = rB[3*i], ybi = rB[3*i+1], zbi = rB[3*i+2];
        double si = s->sig[i];
        for (int j = i + 1; j < N; j++) {
            double sij = pair_sig(si, s->sig[j]);
            double rlim = XC * sij + margin;
            double rlim2 = rlim * rlim;
            double rx = min_img(xai - rA[3*j], L, invL);
            double ry = min_img(yai - rA[3*j+1], L, invL);
            double rz = min_img(zai - rA[3*j+2], L, invL);
            int keep = (rx*rx + ry*ry + rz*rz < rlim2);
            if (!keep) {
                rx = min_img(xbi - rB[3*j], L, invL);
                ry = min_img(ybi - rB[3*j+1], L, invL);
                rz = min_img(zbi - rB[3*j+2], L, invL);
                keep = (rx*rx + ry*ry + rz*rz < rlim2);
            }
            if (keep) {
                if (np >= s->cap_pairs) {
                    s->cap_pairs *= 2;
                    s->pi = (int*)realloc(s->pi, s->cap_pairs * sizeof(int));
                    s->pj = (int*)realloc(s->pj, s->cap_pairs * sizeof(int));
                    s->psij = (double*)realloc(s->psij, s->cap_pairs * sizeof(double));
                    s->prc2 = (double*)realloc(s->prc2, s->cap_pairs * sizeof(double));
                    s->pis2 = (double*)realloc(s->pis2, s->cap_pairs * sizeof(double));
                }
                s->pi[np] = i; s->pj[np] = j;
                s->psij[np] = sij;
                double rc = XC * sij;
                s->prc2[np] = rc * rc;
                s->pis2[np] = 1.0 / (sij * sij);
                np++;
            }
        }
    }
    s->n_pairs = np;
    s->vlist_valid = 0; /* union list is only for novc NEB calls */
}

/* Removed unused energy_at wrapper */

static void init_polydisperse(sys_t *s, rng_t *rng) {
    /* Exact stratified Ninarello (2017) polydispersity: P(sig) ~ sig^-3, ratio 0.45, normalized to <sig>=1.00000 */
    double a = 1.0 / (SIG_MIN * SIG_MIN);
    double b = 1.0 / (SIG_MAX * SIG_MAX);
    double sum = 0.0;
    for (int i = 0; i < s->N; i++) {
        double u = (i + 0.5) / s->N;
        s->sig[i] = 1.0 / sqrt(a - u * (a - b));
        sum += s->sig[i];
    }
    double mean = sum / s->N;
    for (int i = 0; i < s->N; i++) s->sig[i] /= mean;
    /* Fisher-Yates shuffle diameters */
    for (int i = s->N - 1; i > 0; i--) {
        int j = (int)(rng_u64(rng) % (i + 1));
        double tmp = s->sig[i]; s->sig[i] = s->sig[j]; s->sig[j] = tmp;
    }
    for (int i = 0; i < s->N; i++) {
        s->r[3*i]   = rng_uni(rng) * s->L;
        s->r[3*i+1] = rng_uni(rng) * s->L;
        s->r[3*i+2] = rng_uni(rng) * s->L;
    }
    cell_rebuild(s, s->r);
    s->vlist_valid = 0;
}

static void wrap_all(sys_t *s) {
    for (int k = 0; k < 3 * s->N; k++) s->r[k] -= s->L * floor(s->r[k] * s->invL);
}

static void com_aligned_disp(const sys_t *s, const double *a, const double *b, double *d,
                             double *d_tot, double *d_max, double *pr, int *top_idx, double *top_dr, int ntop) {
    int N = s->N;
    double L = s->L, invL = s->invL;
    double mx = 0, my = 0, mz = 0;
    for (int i = 0; i < N; i++) {
        double dx = min_img(b[3*i]   - a[3*i],   L, invL);
        double dy = min_img(b[3*i+1] - a[3*i+1], L, invL);
        double dz = min_img(b[3*i+2] - a[3*i+2], L, invL);
        d[3*i] = dx; d[3*i+1] = dy; d[3*i+2] = dz;
        mx += dx; my += dy; mz += dz;
    }
    mx /= N; my /= N; mz /= N;
    double sum2 = 0, sum4 = 0, dmax = 0;
    for (int k = 0; k < ntop; k++) { top_idx[k] = -1; top_dr[k] = -1.0; }
    for (int i = 0; i < N; i++) {
        d[3*i] -= mx; d[3*i+1] -= my; d[3*i+2] -= mz;
        double r2 = d[3*i]*d[3*i] + d[3*i+1]*d[3*i+1] + d[3*i+2]*d[3*i+2];
        double dr = sqrt(r2);
        sum2 += r2;
        sum4 += r2 * r2;
        if (dr > dmax) dmax = dr;
        if (dr > top_dr[ntop-1]) {
            int pos = ntop - 1;
            while (pos > 0 && dr > top_dr[pos-1]) {
                top_dr[pos] = top_dr[pos-1];
                top_idx[pos] = top_idx[pos-1];
                pos--;
            }
            top_dr[pos] = dr;
            top_idx[pos] = i;
        }
    }
    *d_tot = sqrt(sum2);
    *d_max = dmax;
    *pr = (sum4 > 0) ? (sum2 * sum2 / sum4) : 0.0;
}

static double fire_minimize(sys_t *s, double ftol, int max_iter, int *out_iters, double *out_fmax) {
    int n3 = 3 * s->N;
    double *vel = (double*)calloc(n3, sizeof(double));
    double dt = 0.025, dt_max = 0.15, alpha = 0.15, alpha0 = 0.15;
    int n_pos = 0, N_min = 5;
    double f_inc = 1.15, f_dec = 0.5, f_alpha = 0.99;
    double E = compute_ef(s, s->r, s->f);
    double fmax = 0;
    int it;
    for (it = 0; it < max_iter; it++) {
        fmax = 0;
        double P = 0, f2 = 0, v2 = 0;
        for (int k = 0; k < n3; k++) {
            double fk = s->f[k];
            if (fabs(fk) > fmax) fmax = fabs(fk);
            P += fk * vel[k];
            f2 += fk * fk;
            v2 += vel[k] * vel[k];
        }
        if (fmax < ftol) break;
        if (P > 0.0) {
            double scale = (f2 > 0) ? sqrt(v2 / f2) : 0.0;
            for (int k = 0; k < n3; k++) vel[k] = (1.0 - alpha) * vel[k] + alpha * scale * s->f[k];
            n_pos++;
            if (n_pos > N_min) {
                dt = (dt * f_inc < dt_max) ? dt * f_inc : dt_max;
                alpha *= f_alpha;
            }
        } else {
            n_pos = 0;
            dt *= f_dec;
            if (dt < 1e-6) dt = 1e-6;
            alpha = alpha0;
            memset(vel, 0, n3 * sizeof(double));
        }
        double max_disp = 0;
        for (int k = 0; k < n3; k++) {
            vel[k] += dt * s->f[k];
            double d = fabs(vel[k] * dt);
            if (d > max_disp) max_disp = d;
        }
        double step_scale = (max_disp > 0.05) ? (0.05 / max_disp) : 1.0;
        for (int k = 0; k < n3; k++) s->r[k] += step_scale * vel[k] * dt;
        wrap_all(s);
        E = compute_ef(s, s->r, s->f);
    }
    free(vel);
    if (out_iters) *out_iters = it;
    if (out_fmax) *out_fmax = fmax;
    return E;
}

static int cmp_dbl(const void *a, const void *b) {
    double da = *(const double*)a, db = *(const double*)b;
    return (da > db) - (da < db);
}

static void contact_stats(sys_t *s, double *out_z, double *out_med_force, double *out_med_prestress, double *out_P) {
    vlist_check(s, s->r);
    int N = s->N, np = s->n_pairs;
    double L = s->L, invL = s->invL;
    double *frc = (double*)malloc((np + 1) * sizeof(double));
    double *pre = (double*)malloc((np + 1) * sizeof(double));
    int nc = 0;
    double vir = 0.0;
    for (int p = 0; p < np; p++) {
        int i = s->pi[p], j = s->pj[p];
        double rx = min_img(s->r[3*i]   - s->r[3*j],   L, invL);
        double ry = min_img(s->r[3*i+1] - s->r[3*j+1], L, invL);
        double rz = min_img(s->r[3*i+2] - s->r[3*j+2], L, invL);
        double r2 = rx*rx + ry*ry + rz*rz;
        if (r2 < s->prc2[p]) {
            double is2 = s->pis2[p];
            double sij = s->psij[p];
            double x2 = r2 * is2;
            double x = sqrt(x2);
            double invx2 = 1.0 / x2;
            double invx6 = invx2 * invx2 * invx2;
            double invx12 = invx6 * invx6;
            double dvdx = -12.0 * invx12 / x + 2.0 * C2 * x + 4.0 * C4 * x2 * x;
            double d2vdx2 = 156.0 * invx12 * invx2 + 2.0 * C2 + 12.0 * C4 * x2;
            double fmag = fabs(dvdx) / sij;
            double ps = (d2vdx2 > 0) ? fabs(dvdx) / (x * d2vdx2) : 0.0;
            frc[nc] = fmag;
            pre[nc] = ps;
            nc++;
            vir += fmag * sqrt(r2);
        }
    }
    *out_z = (2.0 * nc) / N;
    *out_P = vir / (3.0 * L * L * L);
    if (nc > 0) {
        qsort(frc, nc, sizeof(double), cmp_dbl);
        qsort(pre, nc, sizeof(double), cmp_dbl);
        *out_med_force = frc[nc / 2];
        *out_med_prestress = pre[nc / 2];
    } else {
        *out_med_force = 0; *out_med_prestress = 0;
    }
    free(frc); free(pre);
}

static void swap_mc(sys_t *s, rng_t *rng, double T, int n_sweeps, double p_swap, double dsig_max,
                    double *out_e, double *out_acc_disp, double *out_acc_swap) {
    double beta = 1.0 / T;
    double step = (T < 0.12) ? 0.07 : ((T < 0.3) ? 0.12 : 0.22);
    long n_d = 0, a_d = 0, n_s = 0, a_s = 0;
    double L = s->L, invL = s->invL;
    int N = s->N;
    cell_rebuild(s, s->r);
    for (int sw = 0; sw < n_sweeps; sw++) {
        for (int m = 0; m < N; m++) {
            if (rng_uni(rng) < p_swap) {
                int i = (int)(rng_u64(rng) % N);
                int j = (int)(rng_u64(rng) % N);
                if (i == j) continue;
                double si = s->sig[i], sj = s->sig[j];
                if (fabs(si - sj) > dsig_max) continue;
                n_s++;
                double e_old = particle_energy(s, i, s->r[3*i], s->r[3*i+1], s->r[3*i+2], si, j)
                             + particle_energy(s, j, s->r[3*j], s->r[3*j+1], s->r[3*j+2], sj, i);
                double e_new = particle_energy(s, i, s->r[3*i], s->r[3*i+1], s->r[3*i+2], sj, j)
                             + particle_energy(s, j, s->r[3*j], s->r[3*j+1], s->r[3*j+2], si, i);
                double dE = e_new - e_old;
                if (dE <= 0.0 || rng_uni(rng) < exp(-beta * dE)) {
                    s->sig[i] = sj; s->sig[j] = si;
                    a_s++;
                }
            } else {
                int i = (int)(rng_u64(rng) % N);
                n_d++;
                double xo = s->r[3*i], yo = s->r[3*i+1], zo = s->r[3*i+2];
                double xn = xo + (2.0 * rng_uni(rng) - 1.0) * step;
                double yn = yo + (2.0 * rng_uni(rng) - 1.0) * step;
                double zn = zo + (2.0 * rng_uni(rng) - 1.0) * step;
                xn -= L * floor(xn * invL);
                yn -= L * floor(yn * invL);
                zn -= L * floor(zn * invL);
                double e_old = particle_energy(s, i, xo, yo, zo, s->sig[i], -1);
                double e_new = particle_energy(s, i, xn, yn, zn, s->sig[i], -1);
                double dE = e_new - e_old;
                if (dE <= 0.0 || rng_uni(rng) < exp(-beta * dE)) {
                    s->r[3*i] = xn; s->r[3*i+1] = yn; s->r[3*i+2] = zn;
                    cell_move(s, i, pos_to_cell(s, xn, yn, zn));
                    a_d++;
                }
            }
        }
        if (n_sweeps >= 100 && sw > 0 && sw < n_sweeps / 5 && (sw % 20 == 0) && n_d > 0) {
            double acc = (double)a_d / n_d;
            if (acc > 0.50) step *= 1.1;
            else if (acc < 0.35) step *= 0.9;
            if (step > 0.5) step = 0.5;
            if (step < 0.01) step = 0.01;
        }
    }
    s->vlist_valid = 0; /* diameters & positions changed */
    if (out_e) *out_e = compute_ef(s, s->r, s->f) / N;
    if (out_acc_disp) *out_acc_disp = (n_d > 0) ? (double)a_d / n_d : 0;
    if (out_acc_swap) *out_acc_swap = (n_s > 0) ? (double)a_s / n_s : 0;
}

static void bussi_rescale(sys_t *s, rng_t *rng, double T, double dt, double tau) {
    int n3 = 3 * s->N;
    double K = 0.0;
    for (int k = 0; k < n3; k++) K += 0.5 * s->v[k] * s->v[k];
    if (K < 1e-30) {
        for (int k = 0; k < n3; k++) s->v[k] = sqrt(T) * rng_gauss(rng);
        return;
    }
    int dof = n3 - 3;
    double K_tgt = 0.5 * dof * T;
    double c = exp(-dt / tau);
    double R1 = rng_gauss(rng);
    /* Exact sum of (dof-1) squared Gaussians = 2 * Gamma((dof-1)/2, 1) */
    double sum_R2 = 2.0 * rng_gamma(rng, 0.5 * (dof - 1));
    double fac = (1.0 - c) * K_tgt / (dof * K);
    double alpha2 = c + fac * (sum_R2 + R1 * R1) + 2.0 * R1 * sqrt(c * fac);
    double alpha = (alpha2 > 0.0) ? sqrt(alpha2) : 0.0;
    for (int k = 0; k < n3; k++) s->v[k] *= alpha;
}

static void zero_com_vel(sys_t *s) {
    double vx = 0, vy = 0, vz = 0;
    for (int i = 0; i < s->N; i++) { vx += s->v[3*i]; vy += s->v[3*i+1]; vz += s->v[3*i+2]; }
    vx /= s->N; vy /= s->N; vz /= s->N;
    for (int i = 0; i < s->N; i++) { s->v[3*i] -= vx; s->v[3*i+1] -= vy; s->v[3*i+2] -= vz; }
}

static void init_vel(sys_t *s, rng_t *rng, double T) {
    for (int k = 0; k < 3 * s->N; k++) s->v[k] = sqrt(T) * rng_gauss(rng);
    zero_com_vel(s);
}

static void md_run(sys_t *s, rng_t *rng, double T, int nsteps, double dt, double tau) {
    int n3 = 3 * s->N;
    compute_ef(s, s->r, s->f);
    for (int st = 0; st < nsteps; st++) {
        for (int k = 0; k < n3; k++) {
            s->v[k] += 0.5 * dt * s->f[k];
            s->r[k] += dt * s->v[k];
        }
        wrap_all(s);
        compute_ef(s, s->r, s->f);
        for (int k = 0; k < n3; k++) s->v[k] += 0.5 * dt * s->f[k];
        if (T > 0.0 && tau > 0.0) bussi_rescale(s, rng, T, dt, tau);
    }
    zero_com_vel(s);
}

/* ==================== 1D Schrodinger Solver ==================== */
static int sturm_count(int n, const double *d, const double *e2, double x) {
    int cnt = 0;
    double p = d[0] - x;
    if (p < 0.0) cnt++;
    for (int i = 1; i < n; i++) {
        if (fabs(p) < 1e-300) p = (p >= 0.0) ? 1e-300 : -1e-300;
        p = (d[i] - x) - e2[i] / p;
        if (p < 0.0) cnt++;
    }
    return cnt;
}

static void tridiag_lowest3(int n, const double *d, double off, double evals[3]) {
    double lo = 1e30, hi = -1e30, aoff = fabs(off);
    for (int i = 0; i < n; i++) {
        double r = (i == 0 || i == n - 1) ? aoff : 2.0 * aoff;
        if (d[i] - r < lo) lo = d[i] - r;
        if (d[i] + r > hi) hi = d[i] + r;
    }
    double *e2 = (double*)malloc(n * sizeof(double));
    e2[0] = 0.0;
    for (int i = 1; i < n; i++) e2[i] = off * off;
    for (int k = 0; k < 3; k++) {
        double a = (k == 0) ? lo - 1e-6 : evals[k - 1] - 1e-12;
        double b = hi + 1e-6;
        while (sturm_count(n, d, e2, a) > k) a -= (b - a);
        while (sturm_count(n, d, e2, b) <= k) b += (b - a);
        for (int it = 0; it < 90; it++) {
            double mid = 0.5 * (a + b);
            if (b - a < 1e-14 * (1.0 + fabs(mid))) break;
            if (sturm_count(n, d, e2, mid) <= k) a = mid;
            else b = mid;
        }
        evals[k] = 0.5 * (a + b);
    }
    free(e2);
}

static inline double hermite_eval(double s0, double s1, double E0, double g0, double E1, double g1, double s) {
    double h = s1 - s0;
    if (h <= 0.0) return E0;
    double t = (s - s0) / h;
    double t2 = t * t, t3 = t2 * t;
    return (2*t3 - 3*t2 + 1) * E0 + (t3 - 2*t2 + t) * h * g0 + (-2*t3 + 3*t2) * E1 + (t3 - t2) * h * g1;
}

static double solve_1d_schrodinger(int ngrid, const double *V, double ds, double Lambda, double ev[3]) {
    double *diag = (double*)malloc(ngrid * sizeof(double));
    double kin = 0.5 * Lambda * Lambda / (ds * ds);
    for (int i = 0; i < ngrid; i++) diag[i] = 2.0 * kin + V[i];
    tridiag_lowest3(ngrid, diag, -kin, ev);
    free(diag);
    return ev[1] - ev[0];
}

/* ==================== CI-NEB + Splitting ==================== */
typedef struct {
    int converged, single_barrier, iters, n_img;
    double E_A, E_B, dE, E_saddle, V_b, V_b_rev;
    double delta, d_AB, d_max, PR_AB, S_wkb;
    double k_L, k_R, k_saddle;
    double Eq_chord, Eq_harm;
    double E0_chord, E1_chord, E2_chord;
    double E0_harm, E1_harm, E2_harm;
    double D0_chord, D0_harm;
    int top_idx[10];
    double top_dr[10];
} dw_res_t;

static double directional_curv(sys_t *s, const double *r0, const double *u_unit, double *tmp, double *f1, double *f2) {
    int n3 = 3 * s->N;
    double h = 1e-4;
    for (int k = 0; k < n3; k++) tmp[k] = r0[k] + h * u_unit[k];
    compute_ef(s, tmp, f1);
    for (int k = 0; k < n3; k++) tmp[k] = r0[k] - h * u_unit[k];
    compute_ef(s, tmp, f2);
    double dot = 0.0;
    for (int k = 0; k < n3; k++) dot -= (f1[k] - f2[k]) * u_unit[k];
    return dot / (2.0 * h);
}

static void run_cineb(sys_t *s, const double *rA, const double *rB, int n_img, double k_spr,
                      double ftol, int max_iter, double Lambda, int ngrid, dw_res_t *res) {
    memset(res, 0, sizeof(*res));
    res->n_img = n_img;
    int N = s->N, n3 = 3 * N;
    double L = s->L, invL = s->invL;

    double *dAB = (double*)malloc(n3 * sizeof(double));
    com_aligned_disp(s, rA, rB, dAB, &res->d_AB, &res->d_max, &res->PR_AB, res->top_idx, res->top_dr, 10);

    double *imgs   = (double*)malloc((size_t)n_img * n3 * sizeof(double));
    double *f_true = (double*)malloc((size_t)n_img * n3 * sizeof(double));
    double *f_neb  = (double*)malloc((size_t)n_img * n3 * sizeof(double));
    double *vel    = (double*)calloc((size_t)n_img * n3, sizeof(double));
    double *E      = (double*)malloc(n_img * sizeof(double));
    double *tau    = (double*)malloc(n3 * sizeof(double));
    double *dp     = (double*)malloc(n3 * sizeof(double));
    double *dm     = (double*)malloc(n3 * sizeof(double));
    double *arc    = (double*)malloc(n_img * sizeof(double));
    double *g_tan  = (double*)malloc(n_img * sizeof(double));

    for (int m = 0; m < n_img; m++) {
        double frac = (double)m / (n_img - 1);
        double *rm = imgs + (size_t)m * n3;
        for (int k = 0; k < n3; k++) {
            double x = rA[k] + frac * dAB[k];
            rm[k] = x - L * floor(x * invL);
        }
    }
    /* Tight union Verlet list covering rA and rB + 0.55 margin (only ~1.5x normal contact pairs!) */
    double old_skin = s->skin;
    vlist_build_union(s, imgs, imgs + (size_t)(n_img - 1) * n3, 0.55);

    E[0] = compute_ef_novc(s, imgs, f_true);
    E[n_img-1] = compute_ef_novc(s, imgs + (size_t)(n_img-1)*n3, f_true + (size_t)(n_img-1)*n3);
    res->E_A = E[0]; res->E_B = E[n_img-1]; res->dE = E[n_img-1] - E[0];

    double dt = 0.015, dt_max = 0.08, alpha = 0.1, alpha0 = 0.1;
    int n_pos = 0, N_min = 5;
    double f_inc = 1.1, f_dec = 0.5, f_alpha = 0.99;
    int n_int = n_img - 2;
    int it;
    double fmax = 0;
    for (it = 0; it < max_iter; it++) {
        int imax = 1;
        for (int m = 1; m < n_img - 1; m++) {
            E[m] = compute_ef_novc(s, imgs + (size_t)m * n3, f_true + (size_t)m * n3);
            if (E[m] > E[imax]) imax = m;
        }
        int use_ci = (it >= 40);
        fmax = 0.0;
        double P = 0, f2 = 0, v2 = 0;
        for (int m = 1; m < n_img - 1; m++) {
            const double *rm = imgs + (size_t)m * n3;
            const double *rp = imgs + (size_t)(m + 1) * n3;
            const double *rn = imgs + (size_t)(m - 1) * n3;
            double np2 = 0, nm2 = 0;
            for (int k = 0; k < n3; k++) {
                dp[k] = min_img(rp[k] - rm[k], L, invL);
                dm[k] = min_img(rm[k] - rn[k], L, invL);
                np2 += dp[k]*dp[k];
                nm2 += dm[k]*dm[k];
            }
            double len_p = sqrt(np2), len_m = sqrt(nm2);
            if (E[m+1] > E[m] && E[m] > E[m-1]) {
                memcpy(tau, dp, n3 * sizeof(double));
            } else if (E[m+1] < E[m] && E[m] < E[m-1]) {
                memcpy(tau, dm, n3 * sizeof(double));
            } else {
                double dEp = fabs(E[m+1] - E[m]), dEm = fabs(E[m-1] - E[m]);
                double dEmax = (dEp > dEm) ? dEp : dEm, dEmin = (dEp < dEm) ? dEp : dEm;
                if (E[m+1] > E[m-1]) {
                    for (int k = 0; k < n3; k++) tau[k] = dp[k]*dEmax + dm[k]*dEmin;
                } else {
                    for (int k = 0; k < n3; k++) tau[k] = dp[k]*dEmin + dm[k]*dEmax;
                }
            }
            double tnorm = 0;
            for (int k = 0; k < n3; k++) tnorm += tau[k]*tau[k];
            tnorm = (tnorm > 0) ? 1.0 / sqrt(tnorm) : 0.0;
            for (int k = 0; k < n3; k++) tau[k] *= tnorm;

            const double *ft = f_true + (size_t)m * n3;
            double fdot = 0;
            for (int k = 0; k < n3; k++) fdot += ft[k] * tau[k];
            double *fn = f_neb + (size_t)m * n3;
            if (use_ci && m == imax) {
                for (int k = 0; k < n3; k++) fn[k] = ft[k] - 2.0 * fdot * tau[k];
            } else {
                double fspr = k_spr * (len_p - len_m);
                for (int k = 0; k < n3; k++) fn[k] = (ft[k] - fdot * tau[k]) + fspr * tau[k];
            }
            double *vm = vel + (size_t)m * n3;
            for (int k = 0; k < n3; k++) {
                if (fabs(fn[k]) > fmax) fmax = fabs(fn[k]);
                P += fn[k] * vm[k];
                f2 += fn[k] * fn[k];
                v2 += vm[k] * vm[k];
            }
        }
        if (fmax < ftol && use_ci) { res->converged = 1; break; }
        if (P > 0.0) {
            double sc = (f2 > 0) ? sqrt(v2 / f2) : 0.0;
            for (int m = 1; m < n_img - 1; m++) {
                double *vm = vel + (size_t)m * n3;
                double *fn = f_neb + (size_t)m * n3;
                for (int k = 0; k < n3; k++) vm[k] = (1.0 - alpha) * vm[k] + alpha * sc * fn[k];
            }
            n_pos++;
            if (n_pos > N_min) {
                dt = (dt * f_inc < dt_max) ? dt * f_inc : dt_max;
                alpha *= f_alpha;
            }
        } else {
            n_pos = 0;
            dt *= f_dec;
            if (dt < 1e-6) dt = 1e-6;
            alpha = alpha0;
            memset(vel + n3, 0, (size_t)n_int * n3 * sizeof(double));
        }
        double max_disp = 0;
        for (int m = 1; m < n_img - 1; m++) {
            double *vm = vel + (size_t)m * n3;
            double *fn = f_neb + (size_t)m * n3;
            for (int k = 0; k < n3; k++) {
                vm[k] += dt * fn[k];
                double d = fabs(vm[k] * dt);
                if (d > max_disp) max_disp = d;
            }
        }
        double step_scale = (max_disp > 0.04) ? (0.04 / max_disp) : 1.0;
        for (int m = 1; m < n_img - 1; m++) {
            double *rm = imgs + (size_t)m * n3;
            double *vm = vel + (size_t)m * n3;
            for (int k = 0; k < n3; k++) {
                double x = rm[k] + step_scale * vm[k] * dt;
                rm[k] = x - L * floor(x * invL);
            }
        }
    }
    res->iters = it;

    /* Exact arc lengths & tangential derivatives */
    arc[0] = 0.0;
    for (int m = 1; m < n_img; m++) {
        const double *rm = imgs + (size_t)m * n3;
        const double *rn = imgs + (size_t)(m - 1) * n3;
        double d2 = 0;
        for (int k = 0; k < n3; k++) {
            double dk = min_img(rm[k] - rn[k], L, invL);
            d2 += dk * dk;
        }
        arc[m] = arc[m-1] + sqrt(d2);
    }
    double delta = arc[n_img-1];
    res->delta = delta;

    for (int m = 0; m < n_img; m++) {
        if (m == 0) {
            for (int k = 0; k < n3; k++) tau[k] = min_img(imgs[n3 + k] - imgs[k], L, invL);
        } else if (m == n_img - 1) {
            for (int k = 0; k < n3; k++) tau[k] = min_img(imgs[(size_t)m*n3 + k] - imgs[(size_t)(m-1)*n3 + k], L, invL);
        } else {
            double dEp = fabs(E[m+1] - E[m]), dEm = fabs(E[m-1] - E[m]);
            double dEmax = (dEp > dEm) ? dEp : dEm, dEmin = (dEp < dEm) ? dEp : dEm;
            for (int k = 0; k < n3; k++) {
                dp[k] = min_img(imgs[(size_t)(m+1)*n3 + k] - imgs[(size_t)m*n3 + k], L, invL);
                dm[k] = min_img(imgs[(size_t)m*n3 + k] - imgs[(size_t)(m-1)*n3 + k], L, invL);
            }
            if (E[m+1] > E[m] && E[m] > E[m-1]) memcpy(tau, dp, n3*sizeof(double));
            else if (E[m+1] < E[m] && E[m] < E[m-1]) memcpy(tau, dm, n3*sizeof(double));
            else if (E[m+1] > E[m-1]) for (int k = 0; k < n3; k++) tau[k] = dp[k]*dEmax + dm[k]*dEmin;
            else for (int k = 0; k < n3; k++) tau[k] = dp[k]*dEmin + dm[k]*dEmax;
        }
        double tn = 0; for (int k = 0; k < n3; k++) tn += tau[k]*tau[k];
        tn = (tn > 0) ? 1.0/sqrt(tn) : 0.0;
        double gt = 0;
        const double *ft = f_true + (size_t)m * n3;
        for (int k = 0; k < n3; k++) gt -= ft[k] * (tau[k] * tn);
        g_tan[m] = gt;
    }
    g_tan[0] = 0.0; g_tan[n_img-1] = 0.0;

    double Emax = -1e30; int imax = 0;
    for (int m = 0; m < n_img; m++) if (E[m] > Emax) { Emax = E[m]; imax = m; }
    double Emin = (E[0] < E[n_img-1]) ? E[0] : E[n_img-1];
    double Ehi  = (E[0] > E[n_img-1]) ? E[0] : E[n_img-1];
    res->E_saddle = Emax;
    res->V_b = Emax - Emin;
    res->V_b_rev = Emax - Ehi;
    res->S_wkb = (res->V_b > 0) ? delta * sqrt(2.0 * res->V_b) : 0.0;

    int sb = (imax > 0 && imax < n_img - 1 && res->V_b_rev > 1e-5);
    if (sb) {
        double best_rise = E[0];
        for (int m = 1; m <= imax; m++) {
            if (E[m] < best_rise - 1e-5) { sb = 0; break; }
            if (E[m] > best_rise) best_rise = E[m];
        }
        double best_fall = E[imax];
        for (int m = imax + 1; m < n_img; m++) {
            if (E[m] > best_fall + 1e-5) { sb = 0; break; }
            if (E[m] < best_fall) best_fall = E[m];
        }
    }
    res->single_barrier = sb;

    double *uL = dp, *uR = dm;
    double nL = 0, nR = 0;
    for (int k = 0; k < n3; k++) {
        uL[k] = min_img(imgs[k] - imgs[n3 + k], L, invL);
        uR[k] = min_img(imgs[(size_t)(n_img-1)*n3 + k] - imgs[(size_t)(n_img-2)*n3 + k], L, invL);
        nL += uL[k]*uL[k]; nR += uR[k]*uR[k];
    }
    nL = (nL > 0) ? 1.0/sqrt(nL) : 0.0; nR = (nR > 0) ? 1.0/sqrt(nR) : 0.0;
    for (int k = 0; k < n3; k++) { uL[k] *= nL; uR[k] *= nR; }

    double *tmp = (double*)malloc(n3 * sizeof(double));
    double *f1 = f_neb, *f2 = f_neb + n3;
    res->k_L = directional_curv(s, imgs, uL, tmp, f1, f2);
    res->k_R = directional_curv(s, imgs + (size_t)(n_img-1)*n3, uR, tmp, f1, f2);
    if (imax > 0 && imax < n_img - 1) {
        for (int k = 0; k < n3; k++) tau[k] = min_img(imgs[(size_t)(imax+1)*n3 + k] - imgs[(size_t)(imax-1)*n3 + k], L, invL);
        double tn = 0; for (int k = 0; k < n3; k++) tn += tau[k]*tau[k];
        if (tn > 0) { tn = 1.0/sqrt(tn); for (int k = 0; k < n3; k++) tau[k] *= tn; }
        res->k_saddle = directional_curv(s, imgs + (size_t)imax*n3, tau, tmp, f1, f2);
    }

    if (delta > 1e-6) {
        double pad = 0.6 * delta;
        if (pad < 0.25) pad = 0.25;
        double s_lo = -pad, s_hi = delta + pad;
        double ds = (s_hi - s_lo) / (ngrid - 1);
        double *Vc = (double*)malloc(ngrid * sizeof(double));
        double *Vh = (double*)malloc(ngrid * sizeof(double));
        double Vcap = Emin + 2.0;
        int seg = 0;
        for (int g = 0; g < ngrid; g++) {
            double sc = s_lo + g * ds;
            if (sc < 0.0) {
                double dist = -sc;
                double vh = E[0] + 0.5 * (res->k_L > 0 ? res->k_L : 0.0) * dist * dist;
                Vh[g] = (vh < Vcap) ? vh : Vcap;
                for (int k = 0; k < n3; k++) tmp[k] = imgs[k] + dist * uL[k];
                double vc = energy_at_novc(s, tmp);
                if (vc < E[0]) vc = E[0];
                Vc[g] = (vc < Vcap) ? vc : Vcap;
            } else if (sc > delta) {
                double dist = sc - delta;
                double vh = E[n_img-1] + 0.5 * (res->k_R > 0 ? res->k_R : 0.0) * dist * dist;
                Vh[g] = (vh < Vcap) ? vh : Vcap;
                for (int k = 0; k < n3; k++) tmp[k] = imgs[(size_t)(n_img-1)*n3 + k] + dist * uR[k];
                double vc = energy_at_novc(s, tmp);
                if (vc < E[n_img-1]) vc = E[n_img-1];
                Vc[g] = (vc < Vcap) ? vc : Vcap;
            } else {
                while (seg < n_img - 2 && arc[seg + 1] < sc) seg++;
                double v = hermite_eval(arc[seg], arc[seg+1], E[seg], g_tan[seg], E[seg+1], g_tan[seg+1], sc);
                Vc[g] = v; Vh[g] = v;
            }
        }
        for (int g = 0; g < ngrid; g++) { Vc[g] -= Emin; Vh[g] -= Emin; }
        double evc[3], evh[3];
        res->Eq_chord = solve_1d_schrodinger(ngrid, Vc, ds, Lambda, evc);
        res->Eq_harm  = solve_1d_schrodinger(ngrid, Vh, ds, Lambda, evh);
        res->E0_chord = evc[0]; res->E1_chord = evc[1]; res->E2_chord = evc[2];
        res->E0_harm  = evh[0]; res->E1_harm  = evh[1]; res->E2_harm  = evh[2];
        double dEabs = fabs(res->dE);
        res->D0_chord = (res->Eq_chord > dEabs) ? sqrt(res->Eq_chord*res->Eq_chord - dEabs*dEabs) : 0.0;
        res->D0_harm  = (res->Eq_harm  > dEabs) ? sqrt(res->Eq_harm*res->Eq_harm   - dEabs*dEabs) : 0.0;
        free(Vc); free(Vh);
    }

    s->skin = old_skin;
    s->vlist_valid = 0;
    free(tmp); free(dAB); free(imgs); free(f_true); free(f_neb); free(vel);
    free(E); free(tau); free(dp); free(dm); free(arc); free(g_tan);
}

static void save_is_bin(const char *path, const sys_t *s, const double *pos, double E) {
    FILE *fp = fopen(path, "wb");
    if (!fp) { fprintf(stderr, "Cannot write %s\n", path); exit(1); }
    int32_t N = s->N;
    fwrite(&N, sizeof(int32_t), 1, fp);
    fwrite(&s->L, sizeof(double), 1, fp);
    fwrite(&E, sizeof(double), 1, fp);
    fwrite(s->sig, sizeof(double), N, fp);
    fwrite(pos, sizeof(double), 3 * N, fp);
    fclose(fp);
}

static void load_is_bin(const char *path, sys_t *s, double **pos_out, double *E_out) {
    FILE *fp = fopen(path, "rb");
    if (!fp) { fprintf(stderr, "Cannot open %s\n", path); exit(1); }
    int32_t N; double L, E;
    if (fread(&N, sizeof(int32_t), 1, fp) != 1 || fread(&L, sizeof(double), 1, fp) != 1 || fread(&E, sizeof(double), 1, fp) != 1) exit(1);
    sys_alloc(s, N, (double)N / (L*L*L));
    if (fread(s->sig, sizeof(double), N, fp) != (size_t)N) exit(1);
    *pos_out = (double*)malloc(3 * N * sizeof(double));
    if (fread(*pos_out, sizeof(double), 3 * N, fp) != (size_t)(3 * N)) exit(1);
    memcpy(s->r, *pos_out, 3 * N * sizeof(double));
    s->vlist_valid = 0;
    *E_out = E;
    fclose(fp);
}

/* ==================== Self-tests ==================== */
static int run_selftest(void) {
    init_pot_consts();
    printf("=== sim_tls selftest ===\n");
    rng_t rng; rng_seed(&rng, 42);
    sys_t s; sys_alloc(&s, 1500, 1.0);
    init_polydisperse(&s, &rng);
    double e0;
    swap_mc(&s, &rng, 0.5, 40, 0.2, 0.2, &e0, NULL, NULL);
    /* Verify Verlet == cell list exact match */
    double *fc = (double*)malloc(3 * s.N * sizeof(double));
    double *fv = (double*)malloc(3 * s.N * sizeof(double));
    double Ec = compute_ef_cell(&s, s.r, fc);
    s.vlist_valid = 0;
    double Ev = compute_ef(&s, s.r, fv);
    double max_vf = 0;
    for (int k = 0; k < 3 * s.N; k++) {
        double d = fabs(fc[k] - fv[k]);
        if (d > max_vf) max_vf = d;
    }
    printf("Verlet vs cell: |dE|=%.3e max|dF|=%.3e (n_pairs=%d)\n", fabs(Ec - Ev), max_vf, s.n_pairs);
    free(fc); free(fv);
    if (fabs(Ec - Ev) > 1e-11 || max_vf > 1e-11) return 1;

    /* Gamma sampler check: mean=shape, var=shape */
    double sum = 0, sum2 = 0; int ns = 20000; double sh = 2248.0;
    for (int i = 0; i < ns; i++) { double g = rng_gamma(&rng, sh); sum += g; sum2 += g*g; }
    double mean = sum/ns, var = sum2/ns - mean*mean;
    printf("Gamma(%.0f): mean=%.2f var=%.1f (exact mean=%.0f var=%.0f)\n", sh, mean, var, sh, sh);

    /* Timing for N=1500 at Tf=0.104 (600 swap sweeps) + FIRE quench */
    clock_t t0 = clock();
    swap_mc(&s, &rng, 0.104, 600, 0.2, 0.2, &e0, NULL, NULL);
    double t_mc = (double)(clock() - t0) / CLOCKS_PER_SEC;
    t0 = clock();
    int fit = 0; double fmax = 0;
    double E_is = fire_minimize(&s, 1e-9, 5000, &fit, &fmax);
    double t_fire = (double)(clock() - t0) / CLOCKS_PER_SEC;
    double z, mf, mp, P;
    contact_stats(&s, &z, &mf, &mp, &P);
    printf("N=1500 Tf=0.104: 600 swap-MC=%.2fs (e=%.4f) | FIRE=%.3fs (%d it, fmax=%.2e, e_IS=%.5f)\n",
           t_mc, e0, t_fire, fit, fmax, E_is/s.N);
    printf("  contacts: z=%.2f med_force=%.4f med_prestress=%.4f P=%.4f\n", z, mf, mp, P);
                /* Also check Verlet vs cell at N=1000 (nc=4!) */
    sys_free(&s);
    sys_alloc(&s, 1000, 1.0);
    init_polydisperse(&s, &rng);
    swap_mc(&s, &rng, 0.5, 20, 0.2, 0.2, &e0, NULL, NULL);
    fc = (double*)malloc(3 * s.N * sizeof(double));
    fv = (double*)malloc(3 * s.N * sizeof(double));
    Ec = compute_ef_cell(&s, s.r, fc);
    s.vlist_valid = 0;
    Ev = compute_ef(&s, s.r, fv);
    max_vf = 0;
    for (int k = 0; k < 3 * s.N; k++) { double d = fabs(fc[k]-fv[k]); if (d > max_vf) max_vf = d; }
    printf("N=1000 (nc=%d cell_sz=%.3f) Verlet vs cell: |dE|=%.3e max|dF|=%.3e\n", s.nc, s.cell_sz, fabs(Ec-Ev), max_vf);
    free(fc); free(fv);
    if (fabs(Ec-Ev) > 1e-11 || max_vf > 1e-11) return 1;
    sys_free(&s);
    printf("=== SELFTEST PASSED ===\n");
    return 0;
}

typedef struct { double E; double *r; int visits; } is_entry_t;
static int find_is(const sys_t *s, is_entry_t *pool, int n_pool, double E, const double *r) {
    int N = s->N;
    double L = s->L, invL = s->invL;
    for (int p = n_pool - 1; p >= 0; p--) {
        if (fabs(pool[p].E - E) > 5e-4) continue;
        double mx = 0, my = 0, mz = 0;
        for (int i = 0; i < N; i++) {
            mx += min_img(r[3*i]   - pool[p].r[3*i],   L, invL);
            my += min_img(r[3*i+1] - pool[p].r[3*i+1], L, invL);
            mz += min_img(r[3*i+2] - pool[p].r[3*i+2], L, invL);
        }
        mx /= N; my /= N; mz /= N;
        double dmax2 = 0;
        for (int i = 0; i < N; i++) {
            double dx = min_img(r[3*i]   - pool[p].r[3*i],   L, invL) - mx;
            double dy = min_img(r[3*i+1] - pool[p].r[3*i+1], L, invL) - my;
            double dz = min_img(r[3*i+2] - pool[p].r[3*i+2], L, invL) - mz;
            double r2 = dx*dx + dy*dy + dz*dz;
            if (r2 > dmax2) { dmax2 = r2; if (dmax2 > 0.05*0.05) break; }
        }
        if (dmax2 <= 0.05*0.05) return p;
    }
    return -1;
}

typedef struct { int a, b, t_ab, t_ba, from_is0; } edge_t;
static int find_edge(edge_t *edges, int n_edges, int a, int b) {
    for (int i = 0; i < n_edges; i++) if (edges[i].a == a && edges[i].b == b) return i;
    return -1;
}

/* Mode: sample <outdir> <gid_start> <gid_end> <N> <Tf> <mc_sweeps> <Texp> <n_rep> <n_cyc> <tau_q_steps> <n_img> <dE_max> <keep_large_prob> <n_shots> <shot_steps> <Lambda> */
static int run_sample(int argc, char **argv) {
    if (argc < 18) {
        fprintf(stderr, "Usage: sim_tls sample outdir gid_start gid_end N Tf mc_sweeps Texp n_rep n_cyc tau_q_steps n_img dE_max keep_large_prob n_shots shot_steps Lambda\n");
        return 1;
    }
    init_pot_consts();
    const char *outdir = argv[2];
    int gid_start = atoi(argv[3]);
    int gid_end   = atoi(argv[4]);
    int N         = atoi(argv[5]);
    double Tf     = atof(argv[6]);
    int mc_sweeps = atoi(argv[7]);
    double Texp   = atof(argv[8]);
    int n_rep     = atoi(argv[9]);
    int n_cyc     = atoi(argv[10]);
    int tau_q_st  = atoi(argv[11]);
    int n_img     = atoi(argv[12]);
    double dE_max = atof(argv[13]);
    double keep_large_prob = atof(argv[14]);
    int n_shots   = atoi(argv[15]);
    int shot_st   = atoi(argv[16]);
    double Lambda = atof(argv[17]);
    int ngrid = 1000;
    double dt_md = 0.005, tau_th = 0.2;
    int max_pool = 4000, max_edges = 8000;
    double E_thr = 2.0 * M_PI * Lambda * Lambda;

    char csv_path[512], meta_path[512];
    snprintf(csv_path, sizeof(csv_path), "%s/dw_catalog_%d_%d.csv", outdir, gid_start, gid_end);
    snprintf(meta_path, sizeof(meta_path), "%s/glasses_%d_%d.csv", outdir, gid_start, gid_end);
    FILE *fp = fopen(csv_path, "w");
    FILE *fm = fopen(meta_path, "w");
    if (!fp || !fm) { fprintf(stderr, "Cannot open output files in %s\n", outdir); return 1; }
    fprintf(fp, "gid,is_a,is_b,from_is0,t_ab,t_ba,E_A,E_B,dE,V_b,V_b_rev,delta,d_AB,d_max,PR_AB,S_wkb,"
                "k_L,k_R,k_saddle,Eq_chord,Eq_harm,D0_chord,D0_harm,E0_c,E1_c,E2_c,E0_h,E1_h,E2_h,"
                "converged,single_barrier,iters,n_img,is_a_file,is_b_file,top_idx,top_dr,top_sig\n");
    fprintf(fm, "gid,N,L,Tf,Texp,e_eq,e_IS0,z,med_force,med_prestress,P,acc_disp,acc_swap,"
                "n_is,n_hop_tot,n_cyc_tot,hop_rate,n_shot_hops,n_edges,n_neb,n_dw,n_tls_c,n_s1_c,n_s1_h,elapsed_s\n");

    int n3 = 3 * N;
    double *r_work = (double*)malloc(n3 * sizeof(double));
    double *d_tmp  = (double*)malloc(n3 * sizeof(double));
    int b_saved_global = 0;

    for (int gid = gid_start; gid < gid_end; gid++) {
        clock_t tg0 = clock();
        rng_t rng; rng_seed(&rng, 1000003ULL * (uint64_t)(gid + 1) + (uint64_t)(Tf * 1e6) + 7919ULL * (uint64_t)N);
        sys_t s; sys_alloc(&s, N, 1.0);
        init_polydisperse(&s, &rng);

        double e_eq = 0, ad = 0, as = 0;
        swap_mc(&s, &rng, 1.0, 50, 0.2, 0.2, &e_eq, NULL, NULL);
        if (Tf < 0.3)  swap_mc(&s, &rng, 0.3,  50, 0.2, 0.2, &e_eq, NULL, NULL);
        if (Tf < 0.15) swap_mc(&s, &rng, 0.15, 80, 0.2, 0.2, &e_eq, NULL, NULL);
        swap_mc(&s, &rng, Tf, mc_sweeps, 0.2, 0.2, &e_eq, &ad, &as);

        /* Short aging check: 1 swap-MC call finished; also refine IS_0 with strict tol */
        double t_mc_s = (double)(clock() - tg0) / CLOCKS_PER_SEC;
        int fit0 = 0; double fmax0 = 0;
        double E_is0 = fire_minimize(&s, 1e-10, 8000, &fit0, &fmax0);
        double z, mf, mp, P;
        contact_stats(&s, &z, &mf, &mp, &P);
        double t_is0_s = (double)(clock() - tg0) / CLOCKS_PER_SEC;
        fprintf(stderr, "  [g%04d] mc=%.1fs is0=%.1fs (e_IS0=%.5f z=%.2f fmax=%.1e)\n", gid, t_mc_s, t_is0_s - t_mc_s, E_is0/N, z, fmax0);
        fflush(stderr);

        is_entry_t *pool = (is_entry_t*)calloc(max_pool, sizeof(is_entry_t));
        int *saved_is_flag = (int*)calloc(max_pool, sizeof(int));
        int n_pool = 1;
        pool[0].E = E_is0;
        pool[0].r = (double*)malloc(n3 * sizeof(double));
        memcpy(pool[0].r, s.r, n3 * sizeof(double));
        pool[0].visits = 1;

        char is0_path[512];
        snprintf(is0_path, sizeof(is0_path), "%s/is_g%04d_i%04d.bin", outdir, gid, 0);
        save_is_bin(is0_path, &s, pool[0].r, pool[0].E);
        saved_is_flag[0] = 1;

        edge_t *edges = (edge_t*)calloc(max_edges, sizeof(edge_t));
        int n_edges = 0;

        /* Protocol A: direct short MD shots starting from IS_0 */
        int n_shot_hops = 0;
        for (int sh = 0; sh < n_shots; sh++) {
            memcpy(s.r, pool[0].r, n3 * sizeof(double));
            init_vel(&s, &rng, Texp);
            md_run(&s, &rng, Texp, shot_st, dt_md, tau_th);
            int fit; double fm_q;
            double Eq = fire_minimize(&s, 2e-5, 900, &fit, &fm_q);
            int idx = find_is(&s, pool, n_pool, Eq, s.r);
            if (idx < 0 && n_pool < max_pool) {
                idx = n_pool++;
                pool[idx].E = Eq;
                pool[idx].r = (double*)malloc(n3 * sizeof(double));
                memcpy(pool[idx].r, s.r, n3 * sizeof(double));
                pool[idx].visits = 0;
            }
            if (idx > 0) {
                pool[idx].visits++;
                n_shot_hops++;
                int ei = find_edge(edges, n_edges, 0, idx);
                if (ei < 0 && n_edges < max_edges) {
                    ei = n_edges++;
                    edges[ei].a = 0; edges[ei].b = idx;
                    edges[ei].t_ab = 0; edges[ei].t_ba = 0; edges[ei].from_is0 = 1;
                }
                if (ei >= 0) { edges[ei].t_ab++; edges[ei].from_is0 = 1; }
            }
        }

        /* Protocol B: continuous MD replicas starting from IS_0 */
        double t_sh_s = (double)(clock() - tg0) / CLOCKS_PER_SEC;
        fprintf(stderr, "  [g%04d] shots=%.1fs (n_shot_hops=%d pool=%d)\n", gid, t_sh_s - t_is0_s, n_shot_hops, n_pool);
        fflush(stderr);
        int n_hop_tot = 0, n_cyc_tot = 0;
        for (int rep = 0; rep < n_rep; rep++) {
            memcpy(s.r, pool[0].r, n3 * sizeof(double));
            init_vel(&s, &rng, Texp);
            md_run(&s, &rng, Texp, tau_q_st, dt_md, tau_th);
            int cur_idx = 0;
            for (int cyc = 0; cyc < n_cyc; cyc++) {
                md_run(&s, &rng, Texp, tau_q_st, dt_md, tau_th);
                memcpy(r_work, s.r, n3 * sizeof(double));
                int fit; double fm_q;
                double Eq = fire_minimize(&s, 2e-5, 900, &fit, &fm_q);
                int idx = find_is(&s, pool, n_pool, Eq, s.r);
                if (idx < 0 && n_pool < max_pool) {
                    idx = n_pool++;
                    pool[idx].E = Eq;
                    pool[idx].r = (double*)malloc(n3 * sizeof(double));
                    memcpy(pool[idx].r, s.r, n3 * sizeof(double));
                    pool[idx].visits = 0;
                }
                if (cyc % 100 == 99) {
                    double KE = 0; for (int k = 0; k < n3; k++) KE += 0.5 * s.v[k] * s.v[k];
                    fprintf(stderr, "    rep=%d cyc=%d t=%.1fs T_inst=%.4f pool=%d hops=%d\n",
                            rep, cyc+1, (double)(clock()-tg0)/CLOCKS_PER_SEC, 2.0*KE/(n3-3), n_pool, n_hop_tot);
                    fflush(stderr);
                }
                memcpy(s.r, r_work, n3 * sizeof(double));
                n_cyc_tot++;
                if (idx >= 0 && idx != cur_idx) {
                    pool[idx].visits++;
                    n_hop_tot++;
                    int a = (cur_idx < idx) ? cur_idx : idx;
                    int b = (cur_idx < idx) ? idx : cur_idx;
                    int ei = find_edge(edges, n_edges, a, b);
                    if (ei < 0 && n_edges < max_edges) {
                        ei = n_edges++;
                        edges[ei].a = a; edges[ei].b = b;
                        edges[ei].t_ab = 0; edges[ei].t_ba = 0;
                        edges[ei].from_is0 = (a == 0) ? 1 : 0;
                    }
                    if (ei >= 0) {
                        if (cur_idx == a) edges[ei].t_ab++;
                        else edges[ei].t_ba++;
                    }
                    cur_idx = idx;
                }
            }
        }

        /* Add close low-asymmetry non-consecutive IS pairs from the pool (Ciarella et al. 2023 insight!) */
        int n_rev_edges = n_edges;
        int n_extra_pairs = 0;
        for (int i = 0; i < n_pool && n_edges < max_edges && n_extra_pairs < 25; i++) {
            for (int j = i + 1; j < n_pool && n_edges < max_edges && n_extra_pairs < 25; j++) {
                double dEabs = fabs(pool[i].E - pool[j].E);
                if (dEabs > 0.010) continue;
                if (find_edge(edges, n_rev_edges, i, j) >= 0) continue;
                int tidx[10]; double tdr[10]; double d_tot, d_max, pr;
                com_aligned_disp(&s, pool[i].r, pool[j].r, d_tmp, &d_tot, &d_max, &pr, tidx, tdr, 10);
                if (d_tot <= 0.90 && d_max >= 0.18 && d_max <= 0.90 && pr <= 10.0) {
                    edges[n_edges].a = i; edges[n_edges].b = j;
                    edges[n_edges].t_ab = 0; edges[n_edges].t_ba = 0;
                    edges[n_edges].from_is0 = (i == 0) ? 1 : 0;
                    n_edges++; n_extra_pairs++;
                }
            }
        }
        /* Evaluate CI-NEB + 1D Schrodinger on candidate edges (prioritize reversible & from_is0!) */
        double t_wk_s = (double)(clock() - tg0) / CLOCKS_PER_SEC;
        fprintf(stderr, "  [g%04d] walk=%.1fs (hops=%d/%d pool=%d edges=%d+%d)\n", gid, t_wk_s - t_sh_s, n_hop_tot, n_cyc_tot, n_pool, n_rev_edges, n_extra_pairs);
        fflush(stderr);
        int n_neb = 0, n_dw = 0, n_tls_c = 0, n_s1_c = 0, n_s1_h = 0;
        /* Pass 0: reversible or from_is0; Pass 1: walk1 / extra with tight compact filter */
        for (int pass = 0; pass < 2; pass++) {
        for (int ei = 0; ei < n_edges; ei++) {
            int is_rev = (edges[ei].t_ab >= 1 && edges[ei].t_ba >= 1);
            int is_pri = is_rev || edges[ei].from_is0;
            if (pass == 0 && !is_pri) continue;
            if (pass == 1 && is_pri) continue;
            int ia = edges[ei].a, ib = edges[ei].b;
            int t_ab = edges[ei].t_ab, t_ba = edges[ei].t_ba;
            if (pool[ib].E < pool[ia].E) {
                int tmpi = ia; ia = ib; ib = tmpi;
                int tmpt = t_ab; t_ab = t_ba; t_ba = tmpt;
            }
            double dEabs = fabs(pool[ib].E - pool[ia].E);
            int keep = (dEabs <= dE_max) || (edges[ei].t_ab + edges[ei].t_ba >= 1 && rng_uni(&rng) < keep_large_prob) || (edges[ei].from_is0 && dEabs <= 0.05);
            if (!keep) continue;
            int tidx[10]; double tdr[10]; double d_tot, d_max, pr;
            com_aligned_disp(&s, pool[ia].r, pool[ib].r, d_tmp, &d_tot, &d_max, &pr, tidx, tdr, 10);
            if (d_tot > 1.3 || d_max < 0.08) continue;
            if (pass == 1 && (d_tot > 1.0 || pr > 15.0)) continue;
            if (n_neb >= 70 && !edges[ei].from_is0) continue;
            if (n_neb >= 95) break;
            /* Refine endpoints ia and ib to strict tol 1e-9 before NEB if not yet refined */
            if (!saved_is_flag[ia]) {
                memcpy(s.r, pool[ia].r, n3 * sizeof(double));
                pool[ia].E = fire_minimize(&s, 1e-9, 3000, NULL, NULL);
                memcpy(pool[ia].r, s.r, n3 * sizeof(double));
            }
            n_neb++;
            dw_res_t res;
            int neb_it = (pass == 0) ? 900 : 550;
            run_cineb(&s, pool[ia].r, pool[ib].r, n_img, 1.0, 5e-5, neb_it, Lambda, ngrid, &res);
            /* Also re-run if low-QS candidate has negative E0 or didn't converge */
            if (res.single_barrier && (res.Eq_chord < 6.0 * E_thr || res.E0_chord < -1e-6) && !res.converged) {
                run_cineb(&s, pool[ia].r, pool[ib].r, n_img, 1.0, 1e-5, 2000, Lambda, ngrid, &res);
            }
            char isa_name[256] = "", isb_name[256] = "";
            if (res.single_barrier) {
                n_dw++;
                int is_s1c = (res.Eq_chord < 3.0 * E_thr);
                int is_s1h = (res.Eq_harm  < 3.0 * E_thr);
                if (res.Eq_chord < 0.0015) n_tls_c++;
                if (is_s1c) n_s1_c++;
                if (is_s1h) n_s1_h++;

                snprintf(isa_name, sizeof(isa_name), "is_g%04d_i%04d.bin", gid, ia);
                if (!saved_is_flag[ia]) {
                    char isa_path[512];
                    snprintf(isa_path, sizeof(isa_path), "%s/%s", outdir, isa_name);
                    save_is_bin(isa_path, &s, pool[ia].r, pool[ia].E);
                    saved_is_flag[ia] = 1;
                }
                /* Save partner IS_b for NEB image convergence checks on all S1 and first 20 DWs */
                if ((is_s1c && b_saved_global < 80) || b_saved_global < 20) {
                    snprintf(isb_name, sizeof(isb_name), "is_g%04d_i%04d.bin", gid, ib);
                    if (!saved_is_flag[ib]) {
                        char isb_path[512];
                        snprintf(isb_path, sizeof(isb_path), "%s/%s", outdir, isb_name);
                        save_is_bin(isb_path, &s, pool[ib].r, pool[ib].E);
                        saved_is_flag[ib] = 1;
                    }
                    b_saved_global++;
                }
            }
            fprintf(fp, "%d,%d,%d,%d,%d,%d,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.6f,%.10f,"
                        "%.6f,%.6f,%.6f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,"
                        "%d,%d,%d,%d,%s,%s,",
                    gid, ia, ib, edges[ei].from_is0, t_ab, t_ba,
                    res.E_A, res.E_B, res.dE, res.V_b, res.V_b_rev, res.delta,
                    res.d_AB, res.d_max, res.PR_AB, res.S_wkb,
                    res.k_L, res.k_R, res.k_saddle,
                    res.Eq_chord, res.Eq_harm, res.D0_chord, res.D0_harm,
                    res.E0_chord, res.E1_chord, res.E2_chord,
                    res.E0_harm, res.E1_harm, res.E2_harm,
                    res.converged, res.single_barrier, res.iters, res.n_img, isa_name, isb_name);
            for (int k = 0; k < 10; k++) fprintf(fp, "%s%d", k ? ";" : "", res.top_idx[k]);
            fprintf(fp, ",");
            for (int k = 0; k < 10; k++) fprintf(fp, "%s%.6f", k ? ";" : "", res.top_dr[k]);
            fprintf(fp, ",");
            for (int k = 0; k < 10; k++) fprintf(fp, "%s%.6f", k ? ";" : "", res.top_idx[k] >= 0 ? s.sig[res.top_idx[k]] : -1.0);
            fprintf(fp, "\n");
            if (n_neb % 10 == 0) fflush(fp);
        }
        } /* end pass loop */
        fflush(fp);

        double elapsed = (double)(clock() - tg0) / CLOCKS_PER_SEC;
        double hop_rate = (n_cyc_tot > 0) ? (double)n_hop_tot / n_cyc_tot : 0.0;
        fprintf(fm, "%d,%d,%.10f,%.6f,%.6f,%.6f,%.6f,%.3f,%.4f,%.4f,%.4f,%.4f,%.4f,%d,%d,%d,%.4f,%d,%d,%d,%d,%d,%d,%d,%.2f\n",
                gid, N, s.L, Tf, Texp, e_eq, E_is0 / N, z, mf, mp, P, ad, as,
                n_pool, n_hop_tot, n_cyc_tot, hop_rate, n_shot_hops, n_edges, n_neb, n_dw, n_tls_c, n_s1_c, n_s1_h, elapsed);
        fflush(fm);
        printf("[g%04d] Tf=%.3f e_IS0=%.5f z=%.2f ps=%.4f hop=%.2f sh=%d pool=%d neb=%d DW=%d TLS_c=%d S1_c=%d S1_h=%d (%.1fs)\n",
               gid, Tf, E_is0/N, z, mp, hop_rate, n_shot_hops, n_pool, n_neb, n_dw, n_tls_c, n_s1_c, n_s1_h, elapsed);
        fflush(stdout);

        for (int p = 0; p < n_pool; p++) free(pool[p].r);
        free(pool); free(saved_is_flag); free(edges);
        sys_free(&s);
    }
    free(r_work); free(d_tmp);
    fclose(fp); fclose(fm);
    return 0;
}

static int run_check_neb(int argc, char **argv) {
    if (argc < 7) { fprintf(stderr, "Usage: sim_tls check_neb a.bin b.bin n_img Lambda ngrid\n"); return 1; }
    init_pot_consts();
    sys_t sa, sb; double *ra, *rb, Ea, Eb;
    load_is_bin(argv[2], &sa, &ra, &Ea);
    load_is_bin(argv[3], &sb, &rb, &Eb);
    int n_img = atoi(argv[4]);
    double Lambda = atof(argv[5]);
    int ngrid = atoi(argv[6]);
    dw_res_t res;
    run_cineb(&sa, ra, rb, n_img, 1.0, 1e-5, 3000, Lambda, ngrid, &res);
    printf("n_img=%d ngrid=%d conv=%d sb=%d it=%d Vb=%.8f delta=%.8f Eq_c=%.8e Eq_h=%.8e D0_c=%.8e D0_h=%.8e\n",
           n_img, ngrid, res.converged, res.single_barrier, res.iters,
           res.V_b, res.delta, res.Eq_chord, res.Eq_harm, res.D0_chord, res.D0_harm);
    free(ra); free(rb); sys_free(&sa); sys_free(&sb);
    return 0;
}

static int run_eqcheck(int argc, char **argv) {
    (void)argc;
    init_pot_consts();
    int N = atoi(argv[2]); double Tf = atof(argv[3]);
    rng_t rng; rng_seed(&rng, 777 + (uint64_t)(Tf * 1e6));
    sys_t s; sys_alloc(&s, N, 1.0);
    init_polydisperse(&s, &rng);
    double e = 0, ad = 0, as = 0;
    swap_mc(&s, &rng, 1.0, 50, 0.2, 0.2, &e, NULL, NULL);
    swap_mc(&s, &rng, 0.3, 50, 0.2, 0.2, &e, NULL, NULL);
    swap_mc(&s, &rng, 0.15, 80, 0.2, 0.2, &e, NULL, NULL);
    double *r_bk = (double*)malloc(3 * N * sizeof(double));
    double *sig_bk = (double*)malloc(N * sizeof(double));
    int steps[] = {500, 500, 1000, 2000};
    int tot = 0;
    for (int i = 0; i < 4; i++) {
        swap_mc(&s, &rng, Tf, steps[i], 0.2, 0.2, &e, &ad, &as);
        tot += steps[i];
        memcpy(r_bk, s.r, 3 * N * sizeof(double));
        memcpy(sig_bk, s.sig, N * sizeof(double));
        double Eis = fire_minimize(&s, 1e-9, 4000, NULL, NULL) / N;
        printf("Tf=%.3f sweeps=%4d e_eq=%.5f e_IS=%.5f acc_d=%.3f acc_s=%.3f\n", Tf, tot, e, Eis, ad, as);
        memcpy(s.r, r_bk, 3 * N * sizeof(double));
        memcpy(s.sig, sig_bk, N * sizeof(double));
    }
    free(r_bk); free(sig_bk); sys_free(&s);
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "Usage: sim_tls [selftest|sample|check_neb|eqcheck] ...\n"); return 1; }
    if (strcmp(argv[1], "selftest") == 0) return run_selftest();
    if (strcmp(argv[1], "sample") == 0) return run_sample(argc, argv);
    if (strcmp(argv[1], "check_neb") == 0) return run_check_neb(argc, argv);
    if (strcmp(argv[1], "eqcheck") == 0) return run_eqcheck(argc, argv);
    fprintf(stderr, "Unknown mode: %s\n", argv[1]);
    return 1;
}
