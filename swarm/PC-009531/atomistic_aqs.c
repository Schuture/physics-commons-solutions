/*
 * atomistic_aqs.c — 2D polydisperse soft-disk glass (Ozawa et al., PRR 4, 023227 (2022))
 * with Swap MC preparation, elongated soft-seed insertion, Lees-Edwards AQS shear (FIRE),
 * and Patinet/Barbot frozen-matrix local yield-threshold measurements ahead of band tips
 * vs bulk at two annealing levels (PC-009531).
 *
 * Single-threaded, deterministic PRNG (xoshiro256**).
 * Usage:
 *   ./atomistic_aqs <N> <T_ini> <Da> <Db> <n_swap_sweeps> <dgamma> <gmax> <seed> <out_prefix>
 * Outputs:
 *   <out_prefix>_curve.csv   : gamma, sigma, energy, dmin2_seed, dmin2_tip, dmin2_bulk, sig_seed, sig_tip, sig_bulk
 *   <out_prefix>_thresh.csv  : stage, region, xc, yc, sig0_loc, sigY_loc, x_loc, gamma_loc_yield
 *   <out_prefix>_field.csv   : x, y, d, in_seed, sig_i, dmin2_step, dx_na, dy_na  (at pre-yield & peak drop)
 */

#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

/* ---------- Deterministic PRNG ---------- */
static uint64_t rng_s[4];
static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static void rng_seed(uint64_t seed) {
    uint64_t x = seed + 0x9876543210fedcbaULL;
    for (int i = 0; i < 4; i++) rng_s[i] = splitmix64(&x);
}
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_u64(void) {
    uint64_t res = rotl(rng_s[1] * 5, 7) * 9;
    uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0]; rng_s[3] ^= rng_s[1];
    rng_s[1] ^= rng_s[2]; rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t; rng_s[3] = rotl(rng_s[3], 45);
    return res;
}
static inline double rng_u01(void) {
    return (rng_u64() >> 11) * (1.0 / 9007199254740992.0);
}

/* ---------- Ozawa 2022 model constants ---------- */
#define RCUT 1.25
#define EPS_NA 0.2
#define D_RATIO 0.449
static const double C0 = -28.0 / (RCUT * RCUT * RCUT * RCUT * RCUT * RCUT * RCUT * RCUT * RCUT * RCUT * RCUT * RCUT);
static double c0, c1, c2;
static void init_constants(void) {
    double uc2 = RCUT * RCUT;
    double uc12 = pow(RCUT, -12.0);
    double uc14 = uc12 / uc2;
    double uc16 = uc14 / uc2;
    c0 = -28.0 * uc12;
    c1 =  48.0 * uc14;
    c2 = -21.0 * uc16;
    (void)C0;
}

typedef struct {
    int N;
    double L, invL;
    double gamma; /* Lees-Edwards strain */
    double *x, *y, *d;
    double *fx, *fy, *sig_i;
    uint8_t *in_seed;
    /* Cell list */
    int ncell;
    double cell_size, inv_cell;
    int *head, *next;
} Sys;

static inline void wrap_le(double *x, double *y, double L, double gamma) {
    double sy = floor(*y / L);
    *y -= sy * L;
    *x -= sy * gamma * L;
    *x -= floor(*x / L) * L;
}

static inline void mic_le(double *dx, double *dy, double L, double gamma) {
    double sy = round(*dy / L);
    *dy -= sy * L;
    *dx -= sy * gamma * L;
    *dx -= round(*dx / L) * L;
}

static inline double pair_dij(double di, double dj) {
    return 0.5 * (di + dj) * (1.0 - EPS_NA * fabs(di - dj));
}

static inline double pair_energy(double r2, double dij) {
    double rc2 = RCUT * RCUT * dij * dij;
    if (r2 >= rc2) return 0.0;
    double inv_d2 = 1.0 / (dij * dij);
    double u2 = r2 * inv_d2;
    double inv_u2 = 1.0 / u2;
    double inv_u6 = inv_u2 * inv_u2 * inv_u2;
    return inv_u6 * inv_u6 + c0 + c1 * u2 + c2 * u2 * u2;
}

static inline double pair_ef(double r2, double dij, double *dv_over_r) {
    double rc2 = RCUT * RCUT * dij * dij;
    if (r2 >= rc2) { *dv_over_r = 0.0; return 0.0; }
    double inv_d2 = 1.0 / (dij * dij);
    double u2 = r2 * inv_d2;
    double inv_u2 = 1.0 / u2;
    double inv_u6 = inv_u2 * inv_u2 * inv_u2;
    double inv_u12 = inv_u6 * inv_u6;
    double e = inv_u12 + c0 + c1 * u2 + c2 * u2 * u2;
    /* dV/dr / r = (2 * dV/d(u2)) * inv_d2 */
    *dv_over_r = ( -12.0 * inv_u12 * inv_u2 + 2.0 * c1 + 4.0 * c2 * u2 ) * inv_d2;
    return e;
}

static void build_cells(Sys *s) {
    double L = s->L;
    int nc = s->ncell;
    memset(s->head, -1, (size_t)nc * nc * sizeof(int));
    for (int i = 0; i < s->N; i++) {
        double xi = s->x[i], yi = s->y[i];
        wrap_le(&xi, &yi, L, s->gamma);
        s->x[i] = xi; s->y[i] = yi;
        int cx = (int)(xi * s->inv_cell);
        int cy = (int)(yi * s->inv_cell);
        if (cx < 0) cx = 0;
        if (cx >= nc) cx = nc - 1;
        if (cy < 0) cy = 0;
        if (cy >= nc) cy = nc - 1;
        int c = cy * nc + cx;
        s->next[i] = s->head[c];
        s->head[c] = i;
    }
}

/* Note: for Lees-Edwards, neighbors of cell cy=0 or cy=nc-1 shift in x!
   Simple exact trick: when iterating dy = -1..1 across boundary, just loop over
   ALL cells cx2 in 0..nc-1? No, compute exact x-shift s_shift = -sy*gamma*L and
   wrap cell index around cx +- 2! Actually checking 3 cells centered at shifted cx is exact
   if cell_size >= max_rcut (since shift fraction maps to integer cell offset + [0,1)). */
static double compute_forces_stress(Sys *s, double *out_sigma) {
    int N = s->N, nc = s->ncell;
    double L = s->L, gam = s->gamma;
    memset(s->fx, 0, (size_t)N * sizeof(double));
    memset(s->fy, 0, (size_t)N * sizeof(double));
    memset(s->sig_i, 0, (size_t)N * sizeof(double));
    build_cells(s);

    double etot = 0.0, stot = 0.0;
    double gam_wrapped = gam - round(gam); /* in [-0.5, 0.5] */
    double shift_cells = gam_wrapped * L * s->inv_cell;

    for (int i = 0; i < N; i++) {
        double xi = s->x[i], yi = s->y[i], di = s->d[i];
        int cx = (int)(xi * s->inv_cell);
        int cy = (int)(yi * s->inv_cell);
        if (cx >= nc) cx = nc - 1;
        if (cy >= nc) cy = nc - 1;
        for (int dyc = -1; dyc <= 1; dyc++) {
            int ncy = cy + dyc;
            double x_shift = 0.0;
            int extra_shift = 0;
            if (ncy < 0) {
                ncy += nc;
                x_shift = shift_cells;
                extra_shift = 1;
            } else if (ncy >= nc) {
                ncy -= nc;
                x_shift = -shift_cells;
                extra_shift = 1;
            }
            if (!extra_shift) {
                for (int dxc = -1; dxc <= 1; dxc++) {
                    int ncx = cx + dxc;
                    if (ncx < 0) ncx += nc;
                    else if (ncx >= nc) ncx -= nc;
                    for (int j = s->head[ncy * nc + ncx]; j >= 0; j = s->next[j]) {
                        if (j <= i) continue;
                        double dx = xi - s->x[j];
                        double dy = yi - s->y[j];
                        mic_le(&dx, &dy, L, gam);
                        double r2 = dx * dx + dy * dy;
                        double dij = pair_dij(di, s->d[j]);
                        double dvr;
                        double e = pair_ef(r2, dij, &dvr);
                        if (e != 0.0 || dvr != 0.0) {
                            double fxij = -dvr * dx, fyij = -dvr * dy;
                            s->fx[i] += fxij; s->fy[i] += fyij;
                            s->fx[j] -= fxij; s->fy[j] -= fyij;
                            etot += e;
                            double sij = dx * dy * dvr; /* x_ij y_ij / r * v'(r) */
                            stot += sij;
                            s->sig_i[i] += 0.5 * sij;
                            s->sig_i[j] += 0.5 * sij;
                        }
                    }
                }
            } else {
                /* Check shifted cx +- 2 to be 100% safe for any fractional cell offset */
                int c0x = (int)floor(cx + x_shift);
                for (int dxc = -2; dxc <= 2; dxc++) {
                    int ncx = (c0x + dxc) % nc;
                    if (ncx < 0) ncx += nc;
                    for (int j = s->head[ncy * nc + ncx]; j >= 0; j = s->next[j]) {
                        if (j <= i) continue;
                        double dx = xi - s->x[j];
                        double dy = yi - s->y[j];
                        mic_le(&dx, &dy, L, gam);
                        double r2 = dx * dx + dy * dy;
                        double dij = pair_dij(di, s->d[j]);
                        double dvr;
                        double e = pair_ef(r2, dij, &dvr);
                        if (e != 0.0 || dvr != 0.0) {
                            double fxij = -dvr * dx, fyij = -dvr * dy;
                            s->fx[i] += fxij; s->fy[i] += fyij;
                            s->fx[j] -= fxij; s->fy[j] -= fyij;
                            etot += e;
                            double sij = dx * dy * dvr;
                            stot += sij;
                            s->sig_i[i] += 0.5 * sij;
                            s->sig_i[j] += 0.5 * sij;
                        }
                    }
                }
            }
        }
    }
    if (out_sigma) *out_sigma = stot / (double)N;
    return etot;
}

static double single_particle_energy(Sys *s, int i, double xi, double yi, double di) {
    double L = s->L, gam = s->gamma;
    int nc = s->ncell;
    double gam_wrapped = gam - round(gam);
    double shift_cells = gam_wrapped * L * s->inv_cell;
    int cx = (int)(xi * s->inv_cell);
    int cy = (int)(yi * s->inv_cell);
    if (cx < 0) cx = 0;
    if (cx >= nc) cx = nc - 1;
    if (cy < 0) cy = 0;
    if (cy >= nc) cy = nc - 1;
    double e = 0.0;
    for (int dyc = -1; dyc <= 1; dyc++) {
        int ncy = cy + dyc;
        int extra = 0; double x_shift = 0.0;
        if (ncy < 0) { ncy += nc; x_shift = shift_cells; extra = 1; }
        else if (ncy >= nc) { ncy -= nc; x_shift = -shift_cells; extra = 1; }
        int dmin = extra ? -2 : -1, dmax = extra ? 2 : 1;
        int c0x = extra ? (int)floor(cx + x_shift) : cx;
        for (int dxc = dmin; dxc <= dmax; dxc++) {
            int ncx = (c0x + dxc) % nc;
            if (ncx < 0) ncx += nc;
            for (int j = s->head[ncy * nc + ncx]; j >= 0; j = s->next[j]) {
                if (j == i) continue;
                double dx = xi - s->x[j];
                double dy = yi - s->y[j];
                mic_le(&dx, &dy, L, gam);
                e += pair_energy(dx * dx + dy * dy, pair_dij(di, s->d[j]));
            }
        }
    }
    return e;
}

/* Remove particle i from cell c and insert into cell cnew */
static void move_cell(Sys *s, int i, int old_c, int new_c) {
    if (old_c == new_c) return;
    int *p = &s->head[old_c];
    while (*p >= 0 && *p != i) p = &s->next[*p];
    if (*p == i) *p = s->next[i];
    s->next[i] = s->head[new_c];
    s->head[new_c] = i;
}

static void swap_mc(Sys *s, double T, int nsweeps, const uint8_t *allowed, int n_allowed,
                    const int *allowed_list, double dr_max) {
    double invT = 1.0 / T;
    double L = s->L;
    int nc = s->ncell;
    build_cells(s);
    int N_act = allowed_list ? n_allowed : s->N;
    if (N_act < 2) return;
    for (int sw = 0; sw < nsweeps; sw++) {
        for (int st = 0; st < N_act; st++) {
            if (rng_u01() < 0.2) {
                /* Swap move */
                int a = (int)(rng_u64() % (uint64_t)N_act);
                int b = (int)(rng_u64() % (uint64_t)N_act);
                if (a == b) continue;
                int i = allowed_list ? allowed_list[a] : a;
                int j = allowed_list ? allowed_list[b] : b;
                double di = s->d[i], dj = s->d[j];
                if (fabs(di - dj) < 1e-12) continue;
                double eold = single_particle_energy(s, i, s->x[i], s->y[i], di)
                            + single_particle_energy(s, j, s->x[j], s->y[j], dj);
                /* Subtract double-counted i-j interaction */
                double dx = s->x[i] - s->x[j], dy = s->y[i] - s->y[j];
                mic_le(&dx, &dy, L, s->gamma);
                double r2 = dx * dx + dy * dy;
                double dij_old = pair_dij(di, dj);
                eold -= pair_energy(r2, dij_old);
                s->d[i] = dj; s->d[j] = di;
                double enew = single_particle_energy(s, i, s->x[i], s->y[i], dj)
                            + single_particle_energy(s, j, s->x[j], s->y[j], di)
                            - pair_energy(r2, dij_old); /* d_ij symmetric */
                double dE = enew - eold;
                if (dE > 0.0 && rng_u01() >= exp(-dE * invT)) {
                    s->d[i] = di; s->d[j] = dj;
                }
            } else {
                int a = (int)(rng_u64() % (uint64_t)N_act);
                int i = allowed_list ? allowed_list[a] : a;
                (void)allowed;
                double ox = s->x[i], oy = s->y[i];
                double nx = ox + dr_max * (2.0 * rng_u01() - 1.0);
                double ny = oy + dr_max * (2.0 * rng_u01() - 1.0);
                wrap_le(&nx, &ny, L, s->gamma);
                double eold = single_particle_energy(s, i, ox, oy, s->d[i]);
                double enew = single_particle_energy(s, i, nx, ny, s->d[i]);
                double dE = enew - eold;
                if (dE <= 0.0 || rng_u01() < exp(-dE * invT)) {
                    int ocx = (int)(ox * s->inv_cell), ocy = (int)(oy * s->inv_cell);
                    if (ocx >= nc) ocx = nc - 1;
                    if (ocy >= nc) ocy = nc - 1;
                    int oc = ocy * nc + ocx;
                    int ncx = (int)(nx * s->inv_cell), ncy = (int)(ny * s->inv_cell);
                    if (ncx >= nc) ncx = nc - 1;
                    if (ncy >= nc) ncy = nc - 1;
                    int newc = ncy * nc + ncx;
                    s->x[i] = nx; s->y[i] = ny;
                    move_cell(s, i, oc, newc);
                }
            }
        }
    }
}

/* ---------- FIRE energy minimization (mask[i]==1 means free, NULL means all free) ---------- */
static double fire_minimize(Sys *s, const uint8_t *mask, double ftol, int max_steps, double *out_sigma) {
    int N = s->N;
    double *vx = (double *)calloc((size_t)N, sizeof(double));
    double *vy = (double *)calloc((size_t)N, sizeof(double));
    double dt = 0.005, dt_max = 0.05, alpha = 0.1;
    int n_pos = 0;
    double e = compute_forces_stress(s, out_sigma);
    for (int step = 0; step < max_steps; step++) {
        double fmax2 = 0.0, P = 0.0, v2 = 0.0, f2 = 0.0;
        for (int i = 0; i < N; i++) {
            if (mask && !mask[i]) { vx[i] = 0.0; vy[i] = 0.0; continue; }
            double fx = s->fx[i], fy = s->fy[i];
            double fm2 = fx * fx + fy * fy;
            if (fm2 > fmax2) fmax2 = fm2;
            P += fx * vx[i] + fy * vy[i];
            v2 += vx[i] * vx[i] + vy[i] * vy[i];
            f2 += fm2;
        }
        if (sqrt(fmax2) < ftol) break;
        if (P > 0.0) {
            n_pos++;
            if (n_pos > 5) {
                dt = (dt * 1.1 < dt_max) ? dt * 1.1 : dt_max;
                alpha *= 0.99;
            }
        } else {
            n_pos = 0;
            dt *= 0.5;
            alpha = 0.1;
            memset(vx, 0, (size_t)N * sizeof(double));
            memset(vy, 0, (size_t)N * sizeof(double));
        }
        double scale = (f2 > 1e-30 && v2 > 0.0) ? alpha * sqrt(v2 / f2) : 0.0;
        double om = 1.0 - alpha;
        for (int i = 0; i < N; i++) {
            if (mask && !mask[i]) continue;
            double fx = s->fx[i], fy = s->fy[i];
            vx[i] = om * vx[i] + scale * fx;
            vy[i] = om * vy[i] + scale * fy;
            vx[i] += dt * fx;
            vy[i] += dt * fy;
            double dx = dt * vx[i], dy = dt * vy[i];
            double step_len2 = dx * dx + dy * dy;
            if (step_len2 > 0.01) {
                double sc = 0.1 / sqrt(step_len2);
                dx *= sc; dy *= sc;
            }
            s->x[i] += dx; s->y[i] += dy;
        }
        e = compute_forces_stress(s, out_sigma);
    }
    free(vx); free(vy);
    return e;
}

static void save_copy(const Sys *src, double *x, double *y) {
    memcpy(x, src->x, (size_t)src->N * sizeof(double));
    memcpy(y, src->y, (size_t)src->N * sizeof(double));
}
static void load_copy(Sys *dst, const double *x, const double *y, double gam) {
    memcpy(dst->x, x, (size_t)dst->N * sizeof(double));
    memcpy(dst->y, y, (size_t)dst->N * sizeof(double));
    dst->gamma = gam;
}

/* Fast local patch force/stress: only computes interactions involving inner (mask==1) particles
   against a pre-selected neighbor pool (particles within R_free + RCUT*dmax + 0.5). */
static void compute_patch_forces(Sys *s, const int *inner, int n_in, const int *pool, int n_pool,
                                 const uint8_t *mask, double *out_sig_loc) {
    double L = s->L, gam = s->gamma;
    for (int k = 0; k < n_in; k++) {
        int i = inner[k];
        s->fx[i] = 0.0; s->fy[i] = 0.0; s->sig_i[i] = 0.0;
    }
    for (int a = 0; a < n_in; a++) {
        int i = inner[a];
        double xi = s->x[i], yi = s->y[i], di = s->d[i];
        for (int b = 0; b < n_pool; b++) {
            int j = pool[b];
            if (j == i) continue;
            if (mask[j] && j < i) continue;
            double dx = xi - s->x[j];
            double dy = yi - s->y[j];
            mic_le(&dx, &dy, L, gam);
            double r2 = dx * dx + dy * dy;
            double dij = pair_dij(di, s->d[j]);
            double dvr;
            pair_ef(r2, dij, &dvr);
            if (dvr != 0.0) {
                double fxij = -dvr * dx, fyij = -dvr * dy;
                s->fx[i] += fxij; s->fy[i] += fyij;
                double sij = dx * dy * dvr;
                s->sig_i[i] += 0.5 * sij;
                if (mask[j]) {
                    s->fx[j] -= fxij; s->fy[j] -= fyij;
                    s->sig_i[j] += 0.5 * sij;
                }
            }
        }
    }
    double sig_sum = 0.0;
    for (int k = 0; k < n_in; k++) sig_sum += s->sig_i[inner[k]];
    *out_sig_loc = sig_sum / (double)n_in;
}

static void fire_patch_minimize(Sys *s, const int *inner, int n_in, const int *pool, int n_pool,
                                const uint8_t *mask, double ftol, int max_steps, double *out_sig_loc) {
    double *vx = (double *)calloc((size_t)n_in, sizeof(double));
    double *vy = (double *)calloc((size_t)n_in, sizeof(double));
    double dt = 0.008, dt_max = 0.06, alpha = 0.1;
    int n_pos = 0;
    compute_patch_forces(s, inner, n_in, pool, n_pool, mask, out_sig_loc);
    for (int step = 0; step < max_steps; step++) {
        double fmax2 = 0.0, P = 0.0, v2 = 0.0, f2 = 0.0;
        for (int k = 0; k < n_in; k++) {
            int i = inner[k];
            double fx = s->fx[i], fy = s->fy[i];
            double fm2 = fx * fx + fy * fy;
            if (fm2 > fmax2) fmax2 = fm2;
            P += fx * vx[k] + fy * vy[k];
            v2 += vx[k] * vx[k] + vy[k] * vy[k];
            f2 += fm2;
        }
        if (sqrt(fmax2) < ftol) break;
        if (P > 0.0) {
            n_pos++;
            if (n_pos > 5) {
                dt = (dt * 1.1 < dt_max) ? dt * 1.1 : dt_max;
                alpha *= 0.99;
            }
        } else {
            n_pos = 0; dt *= 0.5; alpha = 0.1;
            memset(vx, 0, (size_t)n_in * sizeof(double));
            memset(vy, 0, (size_t)n_in * sizeof(double));
        }
        double scale = (f2 > 1e-30 && v2 > 0.0) ? alpha * sqrt(v2 / f2) : 0.0;
        double om = 1.0 - alpha;
        for (int k = 0; k < n_in; k++) {
            int i = inner[k];
            double fx = s->fx[i], fy = s->fy[i];
            vx[k] = om * vx[k] + scale * fx + dt * fx;
            vy[k] = om * vy[k] + scale * fy + dt * fy;
            double dx = dt * vx[k], dy = dt * vy[k];
            double sl2 = dx * dx + dy * dy;
            if (sl2 > 0.01) { double sc = 0.1 / sqrt(sl2); dx *= sc; dy *= sc; }
            s->x[i] += dx; s->y[i] += dy;
        }
        compute_patch_forces(s, inner, n_in, pool, n_pool, mask, out_sig_loc);
    }
    free(vx); free(vy);
}

/* Measure frozen-matrix local yield stress x_loc at (xc, yc) within radius R_free */
static void measure_local_yield(Sys *s, double xc, double yc, double R_free,
                                double *out_sig0, double *out_sigY, double *out_x, double *out_gloc) {
    int N = s->N;
    double L = s->L, gam0 = s->gamma;
    double *bx = (double *)malloc((size_t)N * sizeof(double));
    double *by = (double *)malloc((size_t)N * sizeof(double));
    double *px = (double *)malloc((size_t)N * sizeof(double));
    double *py = (double *)malloc((size_t)N * sizeof(double));
    uint8_t *mask = (uint8_t *)calloc((size_t)N, 1);
    int *inner = (int *)malloc((size_t)N * sizeof(int));
    int *pool = (int *)malloc((size_t)N * sizeof(int));
    int n_in = 0, n_pool = 0;

    save_copy(s, bx, by);
    double R2 = R_free * R_free;
    double Rpool = R_free + 3.0; /* well beyond RCUT*dmax ~ 2.02 + affine shear shift */
    double Rpool2 = Rpool * Rpool;
    for (int i = 0; i < N; i++) {
        double dx = s->x[i] - xc, dy = s->y[i] - yc;
        mic_le(&dx, &dy, L, gam0);
        double d2 = dx * dx + dy * dy;
        if (d2 <= Rpool2) {
            pool[n_pool++] = i;
            if (d2 <= R2) {
                mask[i] = 1;
                inner[n_in++] = i;
            }
        }
    }
    double sig0 = 0.0;
    compute_patch_forces(s, inner, n_in, pool, n_pool, mask, &sig0);

    double dg = 0.0025;
    double prev_sig = sig0;
    double sig_max = sig0;
    double g_yield = -1.0;
    save_copy(s, px, py);
    for (int st = 1; st <= 140; st++) {
        /* Apply affine simple shear dg to pool particles only (outer stays frozen affinely) */
        s->gamma += dg;
        for (int b = 0; b < n_pool; b++) {
            int i = pool[b];
            double dy = s->y[i] - yc;
            dy -= round(dy / L) * L;
            s->x[i] += dg * dy;
        }
        double sig_loc = 0.0;
        fire_patch_minimize(s, inner, n_in, pool, n_pool, mask, 1e-6, 300, &sig_loc);
        double max_jump = 0.0;
        for (int k = 0; k < n_in; k++) {
            int i = inner[k];
            double dy0 = py[i] - yc; dy0 -= round(dy0 / L) * L;
            double ax = px[i] + dg * dy0, ay = py[i];
            double dx = s->x[i] - ax, dy = s->y[i] - ay;
            mic_le(&dx, &dy, L, s->gamma);
            double j = sqrt(dx * dx + dy * dy);
            if (j > max_jump) max_jump = j;
        }
        if (sig_loc > sig_max) sig_max = sig_loc;
        if (st >= 2 && (sig_loc - prev_sig < -0.005 || max_jump > 0.15)) {
            g_yield = st * dg;
            break;
        }
        prev_sig = sig_loc;
        save_copy(s, px, py);
    }
    *out_sig0 = sig0;
    *out_sigY = sig_max;
    *out_x = sig_max - sig0;
    *out_gloc = g_yield;
    load_copy(s, bx, by, gam0);
    compute_forces_stress(s, NULL);
    free(bx); free(by); free(px); free(py); free(mask); free(inner); free(pool);
}

/* Compute Falk-Langer D_min^2 between (x0, y0, gam0) and current state (s) */
static void compute_dmin2(const Sys *s, const double *x0, const double *y0, double gam0,
                          double r_nn, double *dmin2_out) {
    int N = s->N;
    double L = s->L, gam = s->gamma;
    double r2_nn = r_nn * r_nn;
    for (int i = 0; i < N; i++) {
        /* Fit best affine J mapping d0 -> d1 over neighbors within r_nn */
        double A00 = 0, A01 = 0, A11 = 0;
        double B00 = 0, B01 = 0, B10 = 0, B11 = 0;
        int nn = 0;
        double xi0 = x0[i], yi0 = y0[i], xi = s->x[i], yi = s->y[i];
        /* Use cell list? N <= 4000 so direct check only for sparse calls is ~10 ms */
        for (int j = 0; j < N; j++) {
            if (j == i) continue;
            double dx0 = x0[j] - xi0, dy0 = y0[j] - yi0;
            mic_le(&dx0, &dy0, L, gam0);
            if (dx0 * dx0 + dy0 * dy0 > r2_nn) continue;
            double dx1 = s->x[j] - xi, dy1 = s->y[j] - yi;
            mic_le(&dx1, &dy1, L, gam);
            A00 += dx0 * dx0; A01 += dx0 * dy0; A11 += dy0 * dy0;
            B00 += dx1 * dx0; B01 += dx1 * dy0;
            B10 += dy1 * dx0; B11 += dy1 * dy0;
            nn++;
        }
        double det = A00 * A11 - A01 * A01;
        if (nn < 3 || fabs(det) < 1e-12) { dmin2_out[i] = 0.0; continue; }
        double iA00 = A11 / det, iA01 = -A01 / det, iA11 = A00 / det;
        double J00 = B00 * iA00 + B01 * iA01;
        double J01 = B00 * iA01 + B01 * iA11;
        double J10 = B10 * iA00 + B11 * iA01;
        double J11 = B10 * iA01 + B11 * iA11;
        double d2 = 0.0;
        for (int j = 0; j < N; j++) {
            if (j == i) continue;
            double dx0 = x0[j] - xi0, dy0 = y0[j] - yi0;
            mic_le(&dx0, &dy0, L, gam0);
            if (dx0 * dx0 + dy0 * dy0 > r2_nn) continue;
            double dx1 = s->x[j] - xi, dy1 = s->y[j] - yi;
            mic_le(&dx1, &dy1, L, gam);
            double ex = dx1 - (J00 * dx0 + J01 * dy0);
            double ey = dy1 - (J10 * dx0 + J11 * dy0);
            d2 += ex * ex + ey * ey;
        }
        dmin2_out[i] = d2 / nn;
    }
}

int main(int argc, char **argv) {
    if (argc < 10) {
        fprintf(stderr, "Usage: %s <N> <T_ini> <Da> <Db> <n_swap> <dgamma> <gmax> <seed> <out_prefix>\n", argv[0]);
        return 1;
    }
    init_constants();
    int N = atoi(argv[1]);
    double T_ini = atof(argv[2]);
    double Da = atof(argv[3]);
    double Db = atof(argv[4]);
    int n_swap = atoi(argv[5]);
    double dgamma = atof(argv[6]);
    double gmax = atof(argv[7]);
    uint64_t seed = strtoull(argv[8], NULL, 10);
    const char *prefix = argv[9];
    rng_seed(seed);

    Sys s;
    s.N = N;
    s.L = sqrt((double)N);
    s.invL = 1.0 / s.L;
    s.gamma = 0.0;
    s.x = (double *)malloc((size_t)N * sizeof(double));
    s.y = (double *)malloc((size_t)N * sizeof(double));
    s.d = (double *)malloc((size_t)N * sizeof(double));
    s.fx = (double *)malloc((size_t)N * sizeof(double));
    s.fy = (double *)malloc((size_t)N * sizeof(double));
    s.sig_i = (double *)malloc((size_t)N * sizeof(double));
    s.in_seed = (uint8_t *)calloc((size_t)N, 1);

    /* Sample polydisperse diameters f(d) = A d^-3, mean d = 1 */
    double r = D_RATIO;
    double dmin = 0.5 * (1.0 + r);
    double dmax = dmin / r;
    for (int i = 0; i < N; i++) {
        double u = rng_u01();
        s.d[i] = dmin / sqrt(1.0 - u * (1.0 - r * r));
        s.x[i] = rng_u01() * s.L;
        s.y[i] = rng_u01() * s.L;
    }
    s.ncell = (int)floor(s.L / (RCUT * dmax));
    if (s.ncell < 4) s.ncell = 4;
    s.cell_size = s.L / s.ncell;
    s.inv_cell = 1.0 / s.cell_size;
    s.head = (int *)malloc((size_t)s.ncell * s.ncell * sizeof(int));
    s.next = (int *)malloc((size_t)N * sizeof(int));

    /* Stage 1: melt/relax at high T, then swap MC anneal to T_ini */
    swap_mc(&s, 1.0, 200, NULL, 0, NULL, 0.25);
    double dr_mc = (T_ini < 0.08) ? 0.08 : 0.14;
    swap_mc(&s, T_ini, n_swap, NULL, 0, NULL, dr_mc);

    /* Stage 2: mark elongated ellipsoidal seed centered at (L/2, L/2) and heat at T_h = 10.0 */
    int *seed_list = (int *)malloc((size_t)N * sizeof(int));
    int n_seed = 0;
    if (Da > 0.0 && Db > 0.0) {
        double cx = 0.5 * s.L, cy = 0.5 * s.L;
        double rx2 = 0.25 * Da * Da, ry2 = 0.25 * Db * Db;
        for (int i = 0; i < N; i++) {
            double dx = s.x[i] - cx, dy = s.y[i] - cy;
            if (dx * dx / rx2 + dy * dy / ry2 <= 1.0) {
                s.in_seed[i] = 1;
                seed_list[n_seed++] = i;
            }
        }
        swap_mc(&s, 10.0, 400, s.in_seed, n_seed, seed_list, 0.30);
    }

    /* Stage 3: quench to T=0 inherent structure */
    double sig = 0.0;
    double e0 = fire_minimize(&s, NULL, 1e-8, 20000, &sig);
    double *x0 = (double *)malloc((size_t)N * sizeof(double));
    double *y0 = (double *)malloc((size_t)N * sizeof(double));
    double *dmin2 = (double *)calloc((size_t)N, sizeof(double));
    save_copy(&s, x0, y0);
    printf("Init N=%d L=%.2f T_ini=%.3f Da=%.1f Db=%.1f n_seed=%d e0/N=%.5f sig0=%.5f\n",
           N, s.L, T_ini, Da, Db, n_seed, e0 / N, sig);
    fflush(stdout);

    /* Open outputs */
    char fcurve[512], fthresh[512];
    snprintf(fcurve, sizeof(fcurve), "%s_curve.csv", prefix);
    snprintf(fthresh, sizeof(fthresh), "%s_thresh.csv", prefix);
    FILE *fc = fopen(fcurve, "w");
    FILE *ft = fopen(fthresh, "w");
    if (!fc || !ft) { perror("fopen"); return 1; }
    fprintf(fc, "gamma,sigma,e_per_N,sig_seed,sig_tip,sig_bulk,dmin2_seed,dmin2_tip,dmin2_bulk\n");
    fprintf(ft, "stage,gamma,region,xc,yc,sig0_loc,sigY_loc,x_loc,gamma_loc_yield\n");

    double cx = 0.5 * s.L, cy = 0.5 * s.L;
    double R_tip_probe = 4.0;
    /* Probe centers: right/left tip ahead, seed center, and 3 bulk sites far from band */
    double probes_x[6] = { cx + 0.5 * Da + 4.0, cx - 0.5 * Da - 4.0, cx, cx, cx + 0.35 * s.L, cx - 0.35 * s.L };
    double probes_y[6] = { cy, cy, cy, cy + 0.35 * s.L, cy + 0.35 * s.L, cy - 0.35 * s.L };
    const char *pnames[6] = { "tip_R", "tip_L", "seed_c", "bulk_1", "bulk_2", "bulk_3" };

    /* Measure local yield thresholds at gamma = 0 */
    for (int p = 0; p < 6; p++) {
        double s0l, sYl, xl, gl;
        measure_local_yield(&s, probes_x[p], probes_y[p], 4.5, &s0l, &sYl, &xl, &gl);
        fprintf(ft, "init,0.0,%s,%.2f,%.2f,%.6f,%.6f,%.6f,%.5f\n",
                pnames[p], probes_x[p], probes_y[p], s0l, sYl, xl, gl);
    }
    fflush(ft);

    int nsteps = (int)round(gmax / dgamma);
    int measured_mid = 0;
    double sig_prev = sig;
    double dmin2_prev_sig = 0.0;
    double max_drop = 0.0, gamma_drop = 0.0;
    (void)dmin2_prev_sig;

    for (int st = 1; st <= nsteps; st++) {
        /* Affine shear step */
        s.gamma += dgamma;
        for (int i = 0; i < N; i++) s.x[i] += dgamma * s.y[i];
        double e = fire_minimize(&s, NULL, 1e-7, 4000, &sig);
        if (sig - sig_prev < max_drop) { max_drop = sig - sig_prev; gamma_drop = s.gamma; }

        /* Average stress in seed, tip, bulk */
        double s_seed = 0, s_tip = 0, s_bulk = 0;
        int n_s = 0, n_t = 0, n_b = 0;
        for (int i = 0; i < N; i++) {
            double dx = s.x[i] - cx, dy = s.y[i] - cy;
            mic_le(&dx, &dy, s.L, s.gamma);
            if (s.in_seed[i]) { s_seed += s.sig_i[i]; n_s++; }
            else if (fabs(dy) <= R_tip_probe && fabs(fabs(dx) - 0.5 * Da - 3.5) <= 3.5) { s_tip += s.sig_i[i]; n_t++; }
            else if (fabs(dy) > 0.25 * s.L) { s_bulk += s.sig_i[i]; n_b++; }
        }
        /* Periodically compute D_min^2 */
        double d_seed = -1, d_tip = -1, d_bulk = -1;
        if (st % 5 == 0 || st == nsteps || sig - sig_prev < -0.005) {
            compute_dmin2(&s, x0, y0, 0.0, 3.0, dmin2);
            d_seed = 0; d_tip = 0; d_bulk = 0;
            for (int i = 0; i < N; i++) {
                double dx = s.x[i] - cx, dy = s.y[i] - cy;
                mic_le(&dx, &dy, s.L, s.gamma);
                if (s.in_seed[i]) d_seed += dmin2[i];
                else if (fabs(dy) <= R_tip_probe && fabs(fabs(dx) - 0.5 * Da - 3.5) <= 3.5) d_tip += dmin2[i];
                else if (fabs(dy) > 0.25 * s.L) d_bulk += dmin2[i];
            }
            if (n_s) d_seed /= n_s;
            if (n_t) d_tip /= n_t;
            if (n_b) d_bulk /= n_b;
        }
        fprintf(fc, "%.5f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n",
                s.gamma, sig, e / N,
                n_s ? s_seed / n_s : 0.0, n_t ? s_tip / n_t : 0.0, n_b ? s_bulk / n_b : 0.0,
                d_seed, d_tip, d_bulk);

        /* Measure arrested-embryo tip vs bulk thresholds right after the seed yields
           (sig_seed drops >= 0.08 below global sig), or fallback at gamma >= 0.075 */
        if (!measured_mid && ((n_s > 0 && s_seed / n_s < sig - 0.08) || s.gamma >= 0.075)) {
            measured_mid = 1;
            for (int p = 0; p < 6; p++) {
                double s0l, sYl, xl, gl;
                measure_local_yield(&s, probes_x[p], probes_y[p], 4.5, &s0l, &sYl, &xl, &gl);
                fprintf(ft, "arrested_embryo,%.5f,%s,%.2f,%.2f,%.6f,%.6f,%.6f,%.5f\n",
                        s.gamma, pnames[p], probes_x[p], probes_y[p], s0l, sYl, xl, gl);
            }
            fflush(ft); fflush(fc);
            /* Also dump 1D profile along band axis (|dy| <= 4.0) */
            char fprof[512];
            snprintf(fprof, sizeof(fprof), "%s_prof.csv", prefix);
            FILE *fp = fopen(fprof, "w");
            if (fp) {
                fprintf(fp, "dx_bin,n_part,sig_mean,dmin2_mean\n");
                int nbins = 24;
                double bsum_s[24] = {0}, bsum_d[24] = {0};
                int bcnt[24] = {0};
                compute_dmin2(&s, x0, y0, 0.0, 3.0, dmin2);
                for (int i = 0; i < N; i++) {
                    double dx = s.x[i] - cx, dy = s.y[i] - cy;
                    mic_le(&dx, &dy, s.L, s.gamma);
                    if (fabs(dy) <= 4.0) {
                        int b = (int)floor((fabs(dx) / (0.5 * s.L)) * nbins);
                        if (b >= 0 && b < nbins) {
                            bsum_s[b] += s.sig_i[i];
                            bsum_d[b] += dmin2[i];
                            bcnt[b]++;
                        }
                    }
                }
                for (int b = 0; b < nbins; b++) {
                    double xc_b = (b + 0.5) * (0.5 * s.L) / nbins;
                    fprintf(fp, "%.3f,%d,%.6f,%.6f\n", xc_b, bcnt[b],
                            bcnt[b] ? bsum_s[b] / bcnt[b] : 0.0,
                            bcnt[b] ? bsum_d[b] / bcnt[b] : 0.0);
                }
                fclose(fp);
            }
            printf("  [arrested_embryo g=%.4f sig=%.4f s_seed=%.4f s_tip=%.4f s_bulk=%.4f d2_seed=%.3f d2_tip=%.3f]\n",
                   s.gamma, sig, n_s ? s_seed / n_s : 0, n_t ? s_tip / n_t : 0, n_b ? s_bulk / n_b : 0, d_seed, d_tip);
            fflush(stdout);
        }
        sig_prev = sig;
    }

    printf("Done N=%d T_ini=%.3f Da=%.1f seed=%llu: max_drop=%.5f at g=%.4f\n",
           N, T_ini, Da, (unsigned long long)seed, max_drop, gamma_drop);
    fclose(fc); fclose(ft);
    free(s.x); free(s.y); free(s.d); free(s.fx); free(s.fy); free(s.sig_i); free(s.in_seed);
    free(s.head); free(s.next); free(seed_list); free(x0); free(y0); free(dmin2);
    return 0;
}
