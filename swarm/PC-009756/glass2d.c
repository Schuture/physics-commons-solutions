/*
 * glass2d.c - 2D swap-equilibrated polydisperse soft-disk glass (Ozawa-Berthier-Biroli-Tarjus model)
 * Exact inverse-power-law potential r^-12 with C^2 cutoff at r_cut = 1.25 * d_ij,
 * diameter distribution f(d) = A d^-3, d_min/d_max = 0.449, mean(d) = 1, rho = 1, eps = 0.2.
 * Includes:
 *   - Lees-Edwards periodic boundary conditions with cell list
 *   - Swap Monte Carlo equilibration (P_swap = 0.2)
 *   - FIRE energy minimization (fixed-strain, Lees-Edwards)
 *   - Patinet-Vandembroucq-Falk frozen-matrix local yield strain/stress probe
 *   - Full AQS simple shear trajectory with microplastic event & shear-band diagnostics
 *   - Optional configuration dump for exact Hessian / soft-mode / cubic-fold analysis in Python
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

/* Model constants */
static const double R_RATIO = 0.449;
static const double EPS_NA  = 0.2;
static const double XC      = 1.25;
static const double XC2     = 1.5625;
static double D_MIN, D_MAX, C0, C1, C2;

static void init_model_constants(void) {
    D_MIN = (1.0 + R_RATIO) * 0.5;
    D_MAX = D_MIN / R_RATIO;
    double xc12 = pow(XC, -12.0);
    double xc14 = pow(XC, -14.0);
    double xc16 = pow(XC, -16.0);
    C0 = -28.0 * xc12;
    C1 =  48.0 * xc14;
    C2 = -21.0 * xc16;
}

/* xoshiro256** PRNG */
typedef struct { uint64_t s[4]; } rng_t;
static inline uint64_t rotl(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}
static inline uint64_t rng_u64(rng_t *r) {
    const uint64_t result = rotl(r->s[1] * 5, 7) * 9;
    const uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0]; r->s[3] ^= r->s[1];
    r->s[1] ^= r->s[2]; r->s[0] ^= r->s[3];
    r->s[2] ^= t; r->s[3] = rotl(r->s[3], 45);
    return result;
}
static inline double rng_d(rng_t *r) {
    return (rng_u64(r) >> 11) * (1.0 / 9007199254740992.0);
}
static void rng_seed(rng_t *r, uint64_t seed) {
    uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
    for (int i = 0; i < 4; i++) {
        z += 0x9e3779b97f4a7c15ULL;
        uint64_t x = z;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        r->s[i] = x ^ (x >> 31);
    }
}

typedef struct {
    int N;
    double L, invL, gamma, gam_wrap;
    double *x, *y, *d;
    double *fx, *fy;
    double *vx, *vy;
    int *mobile;          /* optional mask for frozen-matrix local yield probe */
    int ncx, ncy;
    double cx_len, cy_len;
    int *head, *next, *cell_of;
    /* Fast Verlet neighbor list for fixed-gamma FIRE relaxation */
    int nl_valid;
    int *nl_i, *nl_j;
    int nl_count, nl_cap;
    double *nl_x0, *nl_y0;
    double nl_skin;
} sys_t;

static inline double wrap_gam(double g) {
    double w = g - floor(g + 0.5);
    return w;
}

static inline void le_min_img(double dx_in, double dy_in, double L, double invL, double gw,
                              double *dx_out, double *dy_out) {
    double sy = floor(dy_in * invL + 0.5);
    double dy = dy_in - sy * L;
    double dx = dx_in - sy * gw * L;
    dx -= floor(dx * invL + 0.5) * L;
    *dx_out = dx;
    *dy_out = dy;
}

static inline void le_wrap_pos(double *x, double *y, double L, double invL, double gw) {
    double sy = floor((*y) * invL);
    *y -= sy * L;
    *x -= sy * gw * L;
    *x -= floor((*x) * invL) * L;
    if (*x >= L) *x -= L;
    if (*y >= L) *y -= L;
}

static inline double dij_pair(double di, double dj) {
    double ad = fabs(di - dj);
    return 0.5 * (di + dj) * (1.0 - EPS_NA * ad);
}

/* Returns potential v(u) and sets dv_dr_over_r = v'(r)/r where u = (r/dij)^2 */
static inline double pair_pot_force(double r2, double dij, double *dv_r) {
    double inv_d2 = 1.0 / (dij * dij);
    double u = r2 * inv_d2;
    if (u >= XC2) { *dv_r = 0.0; return 0.0; }
    double inv_u = 1.0 / u;
    double inv_u2 = inv_u * inv_u;
    double inv_u6 = inv_u2 * inv_u2 * inv_u2;
    double v = inv_u6 + C0 + C1 * u + C2 * u * u;
    /* dv/du = -6 u^-7 + C1 + 2 C2 u; v'(r)/r = 2 * inv_d2 * dv/du */
    double dv_du = -6.0 * inv_u6 * inv_u + C1 + 2.0 * C2 * u;
    *dv_r = 2.0 * inv_d2 * dv_du;
    return v;
}

static inline double pair_pot_only(double r2, double dij) {
    double u = r2 / (dij * dij);
    if (u >= XC2) return 0.0;
    double inv_u = 1.0 / u;
    double inv_u2 = inv_u * inv_u;
    double inv_u6 = inv_u2 * inv_u2 * inv_u2;
    return inv_u6 + C0 + C1 * u + C2 * u * u;
}

static sys_t *sys_alloc(int N) {
    sys_t *s = calloc(1, sizeof(sys_t));
    s->N = N;
    s->L = sqrt((double)N); /* rho = 1 */
    s->invL = 1.0 / s->L;
    s->gamma = 0.0;
    s->gam_wrap = 0.0;
    s->x = malloc(N * sizeof(double));
    s->y = malloc(N * sizeof(double));
    s->d = malloc(N * sizeof(double));
    s->fx = calloc(N, sizeof(double));
    s->fy = calloc(N, sizeof(double));
    s->vx = calloc(N, sizeof(double));
    s->vy = calloc(N, sizeof(double));
    s->mobile = NULL;

    double rcut_max = XC * D_MAX; /* max possible cutoff */
    int nc = (int)floor(s->L / rcut_max);
    if (nc < 4) nc = 4;
    s->ncx = nc;
    s->ncy = nc;
    s->cx_len = s->L / nc;
    s->cy_len = s->L / nc;
    s->head = malloc(nc * nc * sizeof(int));
    s->next = malloc(N * sizeof(int));
    s->cell_of = malloc(N * sizeof(int));
    s->nl_valid = 0;
    s->nl_cap = N * 24;
    s->nl_i = malloc(s->nl_cap * sizeof(int));
    s->nl_j = malloc(s->nl_cap * sizeof(int));
    s->nl_count = 0;
    s->nl_x0 = malloc(N * sizeof(double));
    s->nl_y0 = malloc(N * sizeof(double));
    s->nl_skin = 0.25;
    return s;
}

static void sys_free(sys_t *s) {
    free(s->x); free(s->y); free(s->d);
    free(s->fx); free(s->fy); free(s->vx); free(s->vy);
    if (s->mobile) free(s->mobile);
    free(s->head); free(s->next); free(s->cell_of);
    free(s->nl_i); free(s->nl_j); free(s->nl_x0); free(s->nl_y0);
    free(s);
}

static void build_cells(sys_t *s) {
    int ntot = s->ncx * s->ncy;
    for (int c = 0; c < ntot; c++) s->head[c] = -1;
    double inv_cx = s->ncx * s->invL;
    double inv_cy = s->ncy * s->invL;
    for (int i = 0; i < s->N; i++) {
        le_wrap_pos(&s->x[i], &s->y[i], s->L, s->invL, s->gam_wrap);
        int cx = (int)(s->x[i] * inv_cx);
        int cy = (int)(s->y[i] * inv_cy);
        if (cx < 0) cx = 0;
        if (cx >= s->ncx) cx = s->ncx - 1;
        if (cy < 0) cy = 0;
        if (cy >= s->ncy) cy = s->ncy - 1;
        int c = cy * s->ncx + cx;
        s->cell_of[i] = c;
        s->next[i] = s->head[c];
        s->head[c] = i;
    }
}

static inline void move_particle_cell(sys_t *s, int i, double newx, double newy) {
    int oldc = s->cell_of[i];
    double inv_cx = s->ncx * s->invL;
    double inv_cy = s->ncy * s->invL;
    int cx = (int)(newx * inv_cx);
    int cy = (int)(newy * inv_cy);
    if (cx < 0) cx = 0;
    if (cx >= s->ncx) cx = s->ncx - 1;
    if (cy < 0) cy = 0;
    if (cy >= s->ncy) cy = s->ncy - 1;
    int newc = cy * s->ncx + cx;
    s->x[i] = newx;
    s->y[i] = newy;
    if (newc != oldc) {
        int prev = -1, cur = s->head[oldc];
        while (cur != i) { prev = cur; cur = s->next[cur]; }
        if (prev < 0) s->head[oldc] = s->next[i];
        else s->next[prev] = s->next[i];
        s->next[i] = s->head[newc];
        s->head[newc] = i;
        s->cell_of[i] = newc;
    }
}

/* Energy of single particle i with neighbors (excluding excl) */
static double particle_energy(const sys_t *s, int i, double xi, double yi, double di, int excl) {
    int ncx = s->ncx, ncy = s->ncy;
    double L = s->L, invL = s->invL, gw = s->gam_wrap;
    double inv_cx = ncx * invL, inv_cy = ncy * invL;
    int cx0 = (int)(xi * inv_cx);
    int cy0 = (int)(yi * inv_cy);
    if (cx0 < 0) cx0 = 0;
    if (cx0 >= ncx) cx0 = ncx - 1;
    if (cy0 < 0) cy0 = 0;
    if (cy0 >= ncy) cy0 = ncy - 1;
    double rcut_max2 = (XC * D_MAX) * (XC * D_MAX);
    double e = 0.0;
    for (int dcy = -1; dcy <= 1; dcy++) {
        int cy = cy0 + dcy;
        int shift_y = 0;
        if (cy < 0) { cy += ncy; shift_y = -1; }
        else if (cy >= ncy) { cy -= ncy; shift_y = 1; }
        /* Lees-Edwards shift of cell lookup in x */
        double x_shifted = xi - shift_y * gw * L;
        x_shifted -= floor(x_shifted * invL) * L;
        int cx_base = (shift_y == 0) ? cx0 : (int)(x_shifted * inv_cx);
        int dx_lo = (shift_y == 0 || fabs(gw) < 1e-12) ? -1 : -2;
        int dx_hi = (shift_y == 0 || fabs(gw) < 1e-12) ?  1 :  2;
        if (dx_hi - dx_lo + 1 >= ncx) { dx_lo = 0; dx_hi = ncx - 1; }
        for (int dcx = dx_lo; dcx <= dx_hi; dcx++) {
            int cx = cx_base + dcx;
            cx %= ncx; if (cx < 0) cx += ncx;
            for (int j = s->head[cy * ncx + cx]; j >= 0; j = s->next[j]) {
                if (j == i || j == excl) continue;
                double dx, dy;
                le_min_img(xi - s->x[j], yi - s->y[j], L, invL, gw, &dx, &dy);
                double r2 = dx * dx + dy * dy;
                if (r2 < rcut_max2) {
                    e += pair_pot_only(r2, dij_pair(di, s->d[j]));
                }
            }
        }
    }
    return e;
}

/* Full forces, energy, shear stress sigma_xy, pressure P (virial/2V), and Born shear modulus G_B */
static void compute_forces(sys_t *s, double *U_out, double *sig_out, double *P_out, double *GB_out) {
    int N = s->N, ncx = s->ncx, ncy = s->ncy;
    double L = s->L, invL = s->invL, gw = s->gam_wrap;
    double inv_cx = ncx * invL, inv_cy = ncy * invL;
    memset(s->fx, 0, N * sizeof(double));
    memset(s->fy, 0, N * sizeof(double));
    double U = 0.0, vir_xy = 0.0, vir_p = 0.0, gb = 0.0;
    double rcut_max2 = (XC * D_MAX) * (XC * D_MAX);
    int need_gb = (GB_out != NULL);

    for (int i = 0; i < N; i++) {
        double xi = s->x[i], yi = s->y[i], di = s->d[i];
        int cx0 = (int)(xi * inv_cx);
        int cy0 = (int)(yi * inv_cy);
        if (cx0 >= ncx) cx0 = ncx - 1;
        if (cy0 >= ncy) cy0 = ncy - 1;
        for (int dcy = -1; dcy <= 1; dcy++) {
            int cy = cy0 + dcy;
            int shift_y = 0;
            if (cy < 0) { cy += ncy; shift_y = -1; }
            else if (cy >= ncy) { cy -= ncy; shift_y = 1; }
            double x_shifted = xi - shift_y * gw * L;
            x_shifted -= floor(x_shifted * invL) * L;
            int cx_base = (shift_y == 0) ? cx0 : (int)(x_shifted * inv_cx);
            int dx_lo = (shift_y == 0 || fabs(gw) < 1e-12) ? -1 : -2;
            int dx_hi = (shift_y == 0 || fabs(gw) < 1e-12) ?  1 :  2;
            if (dx_hi - dx_lo + 1 >= ncx) { dx_lo = 0; dx_hi = ncx - 1; }
            for (int dcx = dx_lo; dcx <= dx_hi; dcx++) {
                int cx = (cx_base + dcx) % ncx;
                if (cx < 0) cx += ncx;
                for (int j = s->head[cy * ncx + cx]; j >= 0; j = s->next[j]) {
                    if (j <= i) continue;
                    double dx, dy;
                    le_min_img(xi - s->x[j], yi - s->y[j], L, invL, gw, &dx, &dy);
                    double r2 = dx * dx + dy * dy;
                    if (r2 < rcut_max2) {
                        double dij = dij_pair(di, s->d[j]);
                        double inv_d2 = 1.0 / (dij * dij);
                        double u = r2 * inv_d2;
                        if (u < XC2) {
                            double inv_u = 1.0 / u;
                            double inv_u2 = inv_u * inv_u;
                            double inv_u6 = inv_u2 * inv_u2 * inv_u2;
                            U += inv_u6 + C0 + C1 * u + C2 * u * u;
                            double dv_du = -6.0 * inv_u6 * inv_u + C1 + 2.0 * C2 * u;
                            double dv_r = 2.0 * inv_d2 * dv_du; /* v'(r)/r */
                            double fpair_x = -dv_r * dx;
                            double fpair_y = -dv_r * dy;
                            s->fx[i] += fpair_x; s->fy[i] += fpair_y;
                            s->fx[j] -= fpair_x; s->fy[j] -= fpair_y;
                            vir_xy += dv_r * dx * dy;
                            vir_p  -= dv_r * r2;
                            if (need_gb) {
                                /* d^2 v / dgamma^2 = (v''(r)/r^2 - v'(r)/r^3) (dx dy)^2 + (v'(r)/r) dy^2 */
                                double d2v_du2 = 42.0 * inv_u6 * inv_u2 + 2.0 * C2;
                                double coeff = 4.0 * inv_d2 * inv_d2 * d2v_du2;
                                gb += coeff * (dx * dy) * (dx * dy) + dv_r * dy * dy;
                            }
                        }
                    }
                }
            }
        }
    }
    double invV = s->invL * s->invL;
    if (U_out)   *U_out = U;
    if (sig_out) *sig_out = vir_xy * invV;
    if (P_out)   *P_out = 0.5 * vir_p * invV;
    if (GB_out)  *GB_out = gb * invV;
}

/* Brute-force force computation for exact verification */
static void compute_forces_brute(sys_t *s, double *U_out, double *sig_out, double *GB_out) {
    int N = s->N;
    memset(s->fx, 0, N * sizeof(double));
    memset(s->fy, 0, N * sizeof(double));
    double U = 0.0, vir_xy = 0.0, gb = 0.0;
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            double dx, dy;
            le_min_img(s->x[i] - s->x[j], s->y[i] - s->y[j], s->L, s->invL, s->gam_wrap, &dx, &dy);
            double r2 = dx * dx + dy * dy;
            double dij = dij_pair(s->d[i], s->d[j]);
            double inv_d2 = 1.0 / (dij * dij);
            double u = r2 * inv_d2;
            if (u < XC2) {
                double inv_u = 1.0 / u;
                double inv_u2 = inv_u * inv_u;
                double inv_u6 = inv_u2 * inv_u2 * inv_u2;
                U += inv_u6 + C0 + C1 * u + C2 * u * u;
                double dv_du = -6.0 * inv_u6 * inv_u + C1 + 2.0 * C2 * u;
                double dv_r = 2.0 * inv_d2 * dv_du;
                s->fx[i] -= dv_r * dx; s->fy[i] -= dv_r * dy;
                s->fx[j] += dv_r * dx; s->fy[j] += dv_r * dy;
                vir_xy += dv_r * dx * dy;
                double d2v_du2 = 42.0 * inv_u6 * inv_u2 + 2.0 * C2;
                gb += 4.0 * inv_d2 * inv_d2 * d2v_du2 * dx * dx * dy * dy + dv_r * dy * dy;
            }
        }
    }
    double invV = s->invL * s->invL;
    *U_out = U;
    *sig_out = vir_xy * invV;
    *GB_out = gb * invV;
}

/* Check for ncx < 5 where cell list might wrap onto same cell twice - guard handles it?
 * Actually if ncx >= 5, dcx in [-2..2] is always distinct mod ncx. Enforce ncx >= 5 if L >= 10.1.
 */

static void init_random_config(sys_t *s, rng_t *rng) {
    double a = 1.0 / (D_MIN * D_MIN);
    double b = 1.0 / (D_MAX * D_MAX);
    for (int i = 0; i < s->N; i++) {
        double u = rng_d(rng);
        s->d[i] = 1.0 / sqrt(a - u * (a - b));
    }
    /* Place on jittered grid to avoid huge initial overlaps */
    int ng = (int)ceil(sqrt((double)s->N));
    double sp = s->L / ng;
    for (int i = 0; i < s->N; i++) {
        int gx = i % ng, gy = i / ng;
        s->x[i] = (gx + 0.5 + 0.3 * (rng_d(rng) - 0.5)) * sp;
        s->y[i] = (gy + 0.5 + 0.3 * (rng_d(rng) - 0.5)) * sp;
        le_wrap_pos(&s->x[i], &s->y[i], s->L, s->invL, s->gam_wrap);
    }
    s->gamma = 0.0;
    s->gam_wrap = 0.0;
    build_cells(s);
}

/* Swap MC: nsweeps sweeps (each sweep = N attempted moves, P_swap = 0.2) */
static void swap_mc(sys_t *s, rng_t *rng, double T, int nsweeps, double *dr_io,
                    double *acc_t_out, double *acc_s_out, int print_every) {
    int N = s->N;
    double beta = 1.0 / T;
    double dr = *dr_io;
    int64_t n_t = 0, a_t = 0, n_s = 0, a_s = 0;
    int64_t bt = 0, bat = 0;
    for (int sw = 0; sw < nsweeps; sw++) {
        for (int m = 0; m < N; m++) {
            if (rng_d(rng) < 0.2) {
                /* Swap move */
                int i = (int)(rng_u64(rng) % (uint64_t)N);
                int j = (int)(rng_u64(rng) % (uint64_t)N);
                if (i == j) continue;
                double di = s->d[i], dj = s->d[j];
                if (fabs(di - dj) < 1e-12) continue;
                n_s++;
                double e_old = particle_energy(s, i, s->x[i], s->y[i], di, j)
                             + particle_energy(s, j, s->x[j], s->y[j], dj, i);
                double e_new = particle_energy(s, i, s->x[i], s->y[i], dj, j)
                             + particle_energy(s, j, s->x[j], s->y[j], di, i);
                double dE = e_new - e_old;
                if (dE <= 0.0 || rng_d(rng) < exp(-beta * dE)) {
                    s->d[i] = dj; s->d[j] = di;
                    a_s++;
                }
            } else {
                /* Translation move */
                int i = (int)(rng_u64(rng) % (uint64_t)N);
                double ox = s->x[i], oy = s->y[i], di = s->d[i];
                double nx = ox + (2.0 * rng_d(rng) - 1.0) * dr;
                double ny = oy + (2.0 * rng_d(rng) - 1.0) * dr;
                le_wrap_pos(&nx, &ny, s->L, s->invL, s->gam_wrap);
                n_t++; bt++;
                double e_old = particle_energy(s, i, ox, oy, di, -1);
                double e_new = particle_energy(s, i, nx, ny, di, -1);
                double dE = e_new - e_old;
                if (dE <= 0.0 || rng_d(rng) < exp(-beta * dE)) {
                    move_particle_cell(s, i, nx, ny);
                    a_t++; bat++;
                }
            }
        }
        /* Adapt step size during first 20% of sweeps */
        if (sw < nsweeps / 5 && (sw + 1) % 50 == 0 && bt > 0) {
            double acc = (double)bat / (double)bt;
            if (acc > 0.45) dr *= 1.15;
            else if (acc < 0.30) dr *= 0.85;
            if (dr > 0.5) dr = 0.5;
            if (dr < 1e-4) dr = 1e-4;
            bt = 0; bat = 0;
        }
        if (print_every > 0 && (sw + 1) % print_every == 0) {
            double U, sig, P;
            compute_forces(s, &U, &sig, &P, NULL);
            printf("  sw=%d e=%.8f P=%.6f sig=%.6f dr=%.4f at=%.3f as=%.3f\n",
                   sw + 1, U / N, P, sig, dr,
                   n_t ? (double)a_t / n_t : 0.0,
                   n_s ? (double)a_s / n_s : 0.0);
        }
    }
    *dr_io = dr;
    if (acc_t_out) *acc_t_out = n_t ? (double)a_t / n_t : 0.0;
    if (acc_s_out) *acc_s_out = n_s ? (double)a_s / n_s : 0.0;
}

static void build_nlist(sys_t *s) {
    build_cells(s);
    int N = s->N, ncx = s->ncx, ncy = s->ncy;
    double L = s->L, invL = s->invL, gw = s->gam_wrap;
    double inv_cx = ncx * invL, inv_cy = ncy * invL;
    double rlist_max = XC * D_MAX + s->nl_skin;
    double rlist_max2 = rlist_max * rlist_max;
    int cnt = 0;
    for (int i = 0; i < N; i++) {
        double xi = s->x[i], yi = s->y[i], di = s->d[i];
        s->nl_x0[i] = xi; s->nl_y0[i] = yi;
        int cx0 = (int)(xi * inv_cx);
        int cy0 = (int)(yi * inv_cy);
        if (cx0 >= ncx) cx0 = ncx - 1;
        if (cy0 >= ncy) cy0 = ncy - 1;
        int dspan_y = (rlist_max > s->cy_len) ? 2 : 1;
        for (int dcy = -dspan_y; dcy <= dspan_y; dcy++) {
            int cy = cy0 + dcy;
            int shift_y = 0;
            while (cy < 0) { cy += ncy; shift_y--; }
            while (cy >= ncy) { cy -= ncy; shift_y++; }
            double x_shifted = xi - shift_y * gw * L;
            x_shifted -= floor(x_shifted * invL) * L;
            int cx_base = (shift_y == 0) ? cx0 : (int)(x_shifted * inv_cx);
            int dx_lim = (rlist_max > s->cx_len) ? 2 : 1;
            if (shift_y != 0 && fabs(gw) >= 1e-12) dx_lim += 1;
            if (2 * dx_lim + 1 >= ncx) { dx_lim = 0; }
            int xlo = (2 * dx_lim + 1 >= ncx || (dx_lim == 0 && ncx <= 5)) ? 0 : -dx_lim;
            int xhi = (xlo == 0 && ncx <= 5) ? ncx - 1 : dx_lim;
            for (int dcx = xlo; dcx <= xhi; dcx++) {
                int cx = (cx_base + dcx) % ncx;
                if (cx < 0) cx += ncx;
                for (int j = s->head[cy * ncx + cx]; j >= 0; j = s->next[j]) {
                    if (j <= i) continue;
                    double dx, dy;
                    le_min_img(xi - s->x[j], yi - s->y[j], L, invL, gw, &dx, &dy);
                    double r2 = dx * dx + dy * dy;
                    double rc = XC * dij_pair(di, s->d[j]) + s->nl_skin;
                    if (r2 < rlist_max2 && r2 < rc * rc) {
                        if (cnt >= s->nl_cap) {
                            s->nl_cap *= 2;
                            s->nl_i = realloc(s->nl_i, s->nl_cap * sizeof(int));
                            s->nl_j = realloc(s->nl_j, s->nl_cap * sizeof(int));
                        }
                        s->nl_i[cnt] = i; s->nl_j[cnt] = j; cnt++;
                    }
                }
            }
        }
    }
    s->nl_count = cnt;
    s->nl_valid = 1;
}

static inline int nlist_needs_rebuild(const sys_t *s) {
    if (!s->nl_valid) return 1;
    double thr2 = (0.45 * s->nl_skin) * (0.45 * s->nl_skin);
    double L = s->L, invL = s->invL, gw = s->gam_wrap;
    for (int i = 0; i < s->N; i++) {
        if (s->mobile && !s->mobile[i]) continue;
        double dx, dy;
        le_min_img(s->x[i] - s->nl_x0[i], s->y[i] - s->nl_y0[i], L, invL, gw, &dx, &dy);
        if (dx * dx + dy * dy > thr2) return 1;
    }
    return 0;
}

static void compute_forces_nlist(sys_t *s, double *U_out, double *sig_out, double *P_out, double *GB_out) {
    if (nlist_needs_rebuild(s)) build_nlist(s);
    int N = s->N, np = s->nl_count;
    double L = s->L, invL = s->invL, gw = s->gam_wrap;
    memset(s->fx, 0, N * sizeof(double));
    memset(s->fy, 0, N * sizeof(double));
    double U = 0.0, vir_xy = 0.0, vir_p = 0.0, gb = 0.0;
    int need_gb = (GB_out != NULL);
    for (int k = 0; k < np; k++) {
        int i = s->nl_i[k], j = s->nl_j[k];
        if (s->mobile && !s->mobile[i] && !s->mobile[j]) continue;
        double dx, dy;
        le_min_img(s->x[i] - s->x[j], s->y[i] - s->y[j], L, invL, gw, &dx, &dy);
        double dij = dij_pair(s->d[i], s->d[j]);
        double inv_d2 = 1.0 / (dij * dij);
        double u = (dx * dx + dy * dy) * inv_d2;
        if (u < XC2) {
            double inv_u = 1.0 / u;
            double inv_u2 = inv_u * inv_u;
            double inv_u6 = inv_u2 * inv_u2 * inv_u2;
            U += inv_u6 + C0 + C1 * u + C2 * u * u;
            double dv_du = -6.0 * inv_u6 * inv_u + C1 + 2.0 * C2 * u;
            double dv_r = 2.0 * inv_d2 * dv_du;
            double fpx = -dv_r * dx, fpy = -dv_r * dy;
            s->fx[i] += fpx; s->fy[i] += fpy;
            s->fx[j] -= fpx; s->fy[j] -= fpy;
            vir_xy += dv_r * dx * dy;
            vir_p  -= dv_r * (dx * dx + dy * dy);
            if (need_gb) {
                double d2v_du2 = 42.0 * inv_u6 * inv_u2 + 2.0 * C2;
                gb += 4.0 * inv_d2 * inv_d2 * d2v_du2 * (dx * dy) * (dx * dy) + dv_r * dy * dy;
            }
        }
    }
    double invV = invL * invL;
    if (U_out)   *U_out = U;
    if (sig_out) *sig_out = vir_xy * invV;
    if (P_out)   *P_out = 0.5 * vir_p * invV;
    if (GB_out)  *GB_out = gb * invV;
}

/* FIRE 2.0 minimization (tuned for stiff r^-12 soft disks, lambda_max ~ 1000-2000 -> dt_max=0.055) */
static int fire_minimize(sys_t *s, double ftol, int max_iter, double *U_out, double *sig_out,
                         double *P_out, double *GB_out, double *fmax_out) {
    int N = s->N;
    double dt = 0.02, dt_max = 0.055, dt_min = 1e-4;
    double f_inc = 1.1, f_dec = 0.5, f_alpha = 0.99, alpha0 = 0.25;
    double alpha = alpha0;
    int n_min = 5, n_pos = 0, n_neg = 0;
    double U = 0.0, sig = 0.0, P = 0.0, GB = 0.0;

    memset(s->vx, 0, N * sizeof(double));
    memset(s->vy, 0, N * sizeof(double));
    s->nl_valid = 0;
    compute_forces_nlist(s, &U, &sig, &P, NULL);

    double fmax = 0.0;
    int it;
    for (it = 0; it < max_iter; it++) {
        double Pdot = 0.0, vv = 0.0, ff = 0.0;
        fmax = 0.0;
        if (!s->mobile) {
            for (int i = 0; i < N; i++) {
                double fx = s->fx[i], fy = s->fy[i];
                double vx = s->vx[i], vy = s->vy[i];
                double f2 = fx * fx + fy * fy;
                if (f2 > fmax) fmax = f2;
                Pdot += fx * vx + fy * vy;
                vv += vx * vx + vy * vy;
                ff += f2;
            }
        } else {
            for (int i = 0; i < N; i++) {
                if (!s->mobile[i]) continue;
                double fx = s->fx[i], fy = s->fy[i];
                double vx = s->vx[i], vy = s->vy[i];
                double f2 = fx * fx + fy * fy;
                if (f2 > fmax) fmax = f2;
                Pdot += fx * vx + fy * vy;
                vv += vx * vx + vy * vy;
                ff += f2;
            }
        }
        fmax = sqrt(fmax);
        if (fmax < ftol) break;

        if (Pdot > 0.0) {
            n_pos++; n_neg = 0;
            if (n_pos > n_min) {
                dt = dt * f_inc;
                if (dt > dt_max) dt = dt_max;
                alpha *= f_alpha;
            }
            if (ff > 0.0) {
                double c_v = 1.0 - alpha;
                double c_f = alpha * sqrt(vv / ff);
                for (int i = 0; i < N; i++) {
                    if (s->mobile && !s->mobile[i]) continue;
                    s->vx[i] = c_v * s->vx[i] + c_f * s->fx[i];
                    s->vy[i] = c_v * s->vy[i] + c_f * s->fy[i];
                }
            }
        } else {
            n_pos = 0; n_neg++;
            if (n_neg > 400) break;
            for (int i = 0; i < N; i++) {
                if (s->mobile && !s->mobile[i]) continue;
                s->x[i] -= 0.5 * dt * s->vx[i];
                s->y[i] -= 0.5 * dt * s->vy[i];
                s->vx[i] = 0.0;
                s->vy[i] = 0.0;
            }
            dt *= f_dec;
            if (dt < dt_min) dt = dt_min;
            alpha = alpha0;
        }

        double max_disp = 0.0;
        for (int i = 0; i < N; i++) {
            if (s->mobile && !s->mobile[i]) continue;
            s->vx[i] += dt * s->fx[i];
            s->vy[i] += dt * s->fy[i];
            double dx = dt * s->vx[i], dy = dt * s->vy[i];
            double d2 = dx * dx + dy * dy;
            if (d2 > max_disp) max_disp = d2;
        }
        double scale = 1.0;
        max_disp = sqrt(max_disp);
        if (max_disp > 0.04) scale = 0.04 / max_disp;
        for (int i = 0; i < N; i++) {
            if (s->mobile && !s->mobile[i]) continue;
            s->x[i] += scale * dt * s->vx[i];
            s->y[i] += scale * dt * s->vy[i];
            if (scale < 1.0) { s->vx[i] *= scale; s->vy[i] *= scale; }
        }
        compute_forces_nlist(s, &U, &sig, &P, NULL);
    }

    if (s->mobile) {
        int *sav = s->mobile; s->mobile = NULL;
        build_cells(s);
        compute_forces(s, &U, &sig, &P, GB_out ? &GB : NULL);
        s->mobile = sav;
    } else if (GB_out) {
        build_cells(s);
        compute_forces(s, &U, &sig, &P, &GB);
    }
    if (U_out) *U_out = U;
    if (sig_out) *sig_out = sig;
    if (P_out) *P_out = P;
    if (GB_out) *GB_out = GB;
    if (fmax_out) *fmax_out = fmax;
    return it;
}

static void apply_affine_shear(sys_t *s, double dgamma) {
    s->gamma += dgamma;
    s->gam_wrap = wrap_gam(s->gamma);
    for (int i = 0; i < s->N; i++) {
        s->x[i] += dgamma * s->y[i];
    }
    build_cells(s);
}

static void copy_state(const sys_t *src, double *x, double *y, double *d, double *gamma) {
    memcpy(x, src->x, src->N * sizeof(double));
    memcpy(y, src->y, src->N * sizeof(double));
    if (d) memcpy(d, src->d, src->N * sizeof(double));
    if (gamma) *gamma = src->gamma;
}

static void restore_state(sys_t *dst, const double *x, const double *y, const double *d, double gamma) {
    memcpy(dst->x, x, dst->N * sizeof(double));
    memcpy(dst->y, y, dst->N * sizeof(double));
    if (d) memcpy(dst->d, d, dst->N * sizeof(double));
    dst->gamma = gamma;
    dst->gam_wrap = wrap_gam(gamma);
    build_cells(dst);
}

/* Measure exact global shear modulus G0 by small finite-difference +/- eps_g with minimization */
static double measure_G0(sys_t *s, double ftol) {
    int N = s->N;
    double *xb = malloc(N * sizeof(double));
    double *yb = malloc(N * sizeof(double));
    double g0;
    copy_state(s, xb, yb, NULL, &g0);
    double eps = 1e-5;
    double sig_p, sig_m;
    apply_affine_shear(s, eps);
    fire_minimize(s, ftol, 20000, NULL, &sig_p, NULL, NULL, NULL);
    restore_state(s, xb, yb, NULL, g0);
    apply_affine_shear(s, -eps);
    fire_minimize(s, ftol, 20000, NULL, &sig_m, NULL, NULL, NULL);
    restore_state(s, xb, yb, NULL, g0);
    free(xb); free(yb);
    return (sig_p - sig_m) / (2.0 * eps);
}

/* Compute shear-band localization metrics on non-affine displacement field (ux, uy) */
static void band_metrics(const sys_t *s, const double *ux, const double *uy,
                         double *d2_sum, double *d2_max, double *pr_part,
                         double *var_y, double *var_x, double *best_slice_frac,
                         int *best_axis) {
    int N = s->N;
    int nb = (int)floor(s->L / 2.5);
    if (nb < 6) nb = 6;
    if (nb > 64) nb = 64;
    double *by = calloc(nb, sizeof(double));
    double *bx = calloc(nb, sizeof(double));
    int *cy_cnt = calloc(nb, sizeof(int));
    int *cx_cnt = calloc(nb, sizeof(int));
    double s1 = 0.0, s2 = 0.0, dm = 0.0;
    for (int i = 0; i < N; i++) {
        double m2 = ux[i] * ux[i] + uy[i] * uy[i];
        s1 += m2;
        s2 += m2 * m2;
        if (m2 > dm) dm = m2;
        int iy = (int)(s->y[i] * s->invL * nb);
        int ix = (int)(s->x[i] * s->invL * nb);
        if (iy < 0) iy = 0;
        if (iy >= nb) iy = nb - 1;
        if (ix < 0) ix = 0;
        if (ix >= nb) ix = nb - 1;
        by[iy] += m2; cy_cnt[iy]++;
        bx[ix] += m2; cx_cnt[ix]++;
    }
    *d2_sum = s1;
    *d2_max = dm;
    *pr_part = (s2 > 0.0) ? (s1 * s1) / (N * s2) : 1.0;
    double my = 0.0, mx = 0.0, max_by = 0.0, max_bx = 0.0;
    for (int b = 0; b < nb; b++) {
        double py = cy_cnt[b] ? by[b] / s1 : 0.0;
        double px = cx_cnt[b] ? bx[b] / s1 : 0.0;
        if (py > max_by) max_by = py;
        if (px > max_bx) max_bx = px;
        my += py; mx += px;
    }
    double uy_var = 0.0, ux_var = 0.0;
    double unif = 1.0 / nb;
    for (int b = 0; b < nb; b++) {
        double py = (s1 > 0.0) ? by[b] / s1 : unif;
        double px = (s1 > 0.0) ? bx[b] / s1 : unif;
        uy_var += (py - unif) * (py - unif);
        ux_var += (px - unif) * (px - unif);
    }
    *var_y = uy_var * nb; /* 0 = uniform, nb-1 = single slice */
    *var_x = ux_var * nb;
    if (max_by >= max_bx) { *best_slice_frac = max_by; *best_axis = 0; } /* horizontal band (const y) */
    else { *best_slice_frac = max_bx; *best_axis = 1; } /* vertical band (const x) */
    free(by); free(bx); free(cy_cnt); free(cx_cnt);
}

/* Fast Patinet-Vandembroucq-Falk frozen-matrix local yield probe on extracted local patch sublists! */
static void patinet_local_yield(sys_t *s, double Rp, int ngrid, double dgam_p, double gmax_p,
                                double ftol, double *gy_out, double *tauy_out, double *sig0_out) {
    int N = s->N;
    double Rp2 = Rp * Rp;
    double Rout = Rp + 2.8; /* frozen shell thickness >= max cutoff + max shear disp */
    double Rout2 = Rout * Rout;
    double rcut_max2 = (XC * D_MAX) * (XC * D_MAX);
    double rlist2 = (XC * D_MAX + 0.5) * (XC * D_MAX + 0.5);
    double area_p = M_PI * Rp2;
    double sp = s->L / ngrid;

    int *sub_mob = malloc(N * sizeof(int));
    double *px = malloc(N * sizeof(double)), *py = malloc(N * sizeof(double)), *pd = malloc(N * sizeof(double));
    double *pxp = malloc(N * sizeof(double)), *pyp = malloc(N * sizeof(double));
    double *pfx = malloc(N * sizeof(double)), *pfy = malloc(N * sizeof(double));
    double *pvx = malloc(N * sizeof(double)), *pvy = malloc(N * sizeof(double));
    int *pi = malloc(N * 16 * sizeof(int)), *pj = malloc(N * 16 * sizeof(int));

    int idx = 0;
    for (int gy = 0; gy < ngrid; gy++) {
        for (int gx = 0; gx < ngrid; gx++) {
            double cx = (gx + 0.5) * sp;
            double cy = (gy + 0.5) * sp;
            int ns = 0, nmob = 0;
            for (int i = 0; i < N; i++) {
                double dx, dy;
                le_min_img(s->x[i] - cx, s->y[i] - cy, s->L, s->invL, 0.0, &dx, &dy);
                double r2 = dx * dx + dy * dy;
                if (r2 <= Rout2) {
                    px[ns] = dx; py[ns] = dy; pd[ns] = s->d[i];
                    sub_mob[ns] = (r2 <= Rp2) ? 1 : 0;
                    if (sub_mob[ns]) nmob++;
                    ns++;
                }
            }
            /* Build static neighbor list (only pairs with >=1 mobile particle) */
            int npair = 0;
            for (int a = 0; a < ns; a++) {
                for (int b = a + 1; b < ns; b++) {
                    if (!sub_mob[a] && !sub_mob[b]) continue;
                    double dx = px[a] - px[b], dy = py[a] - py[b];
                    if (dx * dx + dy * dy < rlist2) {
                        pi[npair] = a; pj[npair] = b; npair++;
                    }
                }
            }
            /* Local patch virial helper (inline macro/loop) */
            double s0_patch = 0.0;
            for (int q = 0; q < npair; q++) {
                int a = pi[q], b = pj[q];
                double dx = px[a] - px[b], dy = py[a] - py[b];
                double r2 = dx * dx + dy * dy;
                if (r2 < rcut_max2) {
                    double dij = dij_pair(pd[a], pd[b]), id2 = 1.0 / (dij * dij), u = r2 * id2;
                    if (u < XC2) {
                        double iu = 1.0 / u, iu6 = iu * iu * iu * iu * iu * iu;
                        double dvr = 2.0 * id2 * (-6.0 * iu6 * iu + C1 + 2.0 * C2 * u);
                        s0_patch += (sub_mob[a] && sub_mob[b] ? 1.0 : 0.5) * dvr * dx * dy;
                    }
                }
            }
            s0_patch /= area_p;
            double sig_prev = s0_patch;
            double g_y = gmax_p, tau_y = 0.0;
            int nsteps = (int)ceil(gmax_p / dgam_p);

            for (int st = 1; st <= nsteps; st++) {
                memcpy(pxp, px, ns * sizeof(double));
                memcpy(pyp, py, ns * sizeof(double));
                for (int a = 0; a < ns; a++) px[a] += dgam_p * py[a];
                /* Fast patch FIRE 2.0 */
                memset(pvx, 0, ns * sizeof(double));
                memset(pvy, 0, ns * sizeof(double));
                double dt = 0.02, dt_max = 0.055, alpha = 0.25;
                int npos = 0, nneg = 0;
                double sig_cur = 0.0;
                for (int it = 0; it < 2000; it++) {
                    memset(pfx, 0, ns * sizeof(double));
                    memset(pfy, 0, ns * sizeof(double));
                    double vir = 0.0;
                    for (int q = 0; q < npair; q++) {
                        int a = pi[q], b = pj[q];
                        double dx = px[a] - px[b], dy = py[a] - py[b];
                        double r2 = dx * dx + dy * dy;
                        if (r2 < rcut_max2) {
                            double dij = dij_pair(pd[a], pd[b]), id2 = 1.0 / (dij * dij), u = r2 * id2;
                            if (u < XC2) {
                                double iu = 1.0 / u, iu6 = iu * iu * iu * iu * iu * iu;
                                double dvr = 2.0 * id2 * (-6.0 * iu6 * iu + C1 + 2.0 * C2 * u);
                                double fx = -dvr * dx, fy = -dvr * dy;
                                pfx[a] += fx; pfy[a] += fy; pfx[b] -= fx; pfy[b] -= fy;
                                vir += (sub_mob[a] && sub_mob[b] ? 1.0 : 0.5) * dvr * dx * dy;
                            }
                        }
                    }
                    sig_cur = vir / area_p;
                    double fmax2 = 0.0, Pdot = 0.0, vv = 0.0, ff = 0.0;
                    for (int a = 0; a < ns; a++) {
                        if (!sub_mob[a]) continue;
                        double f2 = pfx[a]*pfx[a] + pfy[a]*pfy[a];
                        if (f2 > fmax2) fmax2 = f2;
                        Pdot += pfx[a]*pvx[a] + pfy[a]*pvy[a];
                        vv += pvx[a]*pvx[a] + pvy[a]*pvy[a];
                        ff += f2;
                    }
                    if (fmax2 < ftol * ftol) break;
                    if (Pdot > 0.0) {
                        npos++; nneg = 0;
                        if (npos > 5) { dt *= 1.1; if (dt > dt_max) dt = dt_max; alpha *= 0.99; }
                        if (ff > 0.0) {
                            double cv = 1.0 - alpha, cf = alpha * sqrt(vv / ff);
                            for (int a = 0; a < ns; a++) if (sub_mob[a]) { pvx[a] = cv*pvx[a] + cf*pfx[a]; pvy[a] = cv*pvy[a] + cf*pfy[a]; }
                        }
                    } else {
                        npos = 0; nneg++;
                        if (nneg > 200) break;
                        for (int a = 0; a < ns; a++) if (sub_mob[a]) { px[a] -= 0.5*dt*pvx[a]; py[a] -= 0.5*dt*pvy[a]; pvx[a] = pvy[a] = 0.0; }
                        dt *= 0.5; if (dt < 1e-4) dt = 1e-4; alpha = 0.25;
                    }
                    double md2 = 0.0;
                    for (int a = 0; a < ns; a++) if (sub_mob[a]) {
                        pvx[a] += dt * pfx[a]; pvy[a] += dt * pfy[a];
                        double d2 = (dt*pvx[a])*(dt*pvx[a]) + (dt*pvy[a])*(dt*pvy[a]);
                        if (d2 > md2) md2 = d2;
                    }
                    double sc = (md2 > 0.0016) ? (0.04 / sqrt(md2)) : 1.0;
                    for (int a = 0; a < ns; a++) if (sub_mob[a]) {
                        px[a] += sc * dt * pvx[a]; py[a] += sc * dt * pvy[a];
                        if (sc < 1.0) { pvx[a] *= sc; pvy[a] *= sc; }
                    }
                }
                double max_na2 = 0.0;
                for (int a = 0; a < ns; a++) {
                    if (!sub_mob[a]) continue;
                    double dx = px[a] - (pxp[a] + dgam_p * pyp[a]);
                    double dy = py[a] - pyp[a];
                    double d2 = dx * dx + dy * dy;
                    if (d2 > max_na2) max_na2 = d2;
                }
                double dsig_p = sig_cur - sig_prev;
                if (st > 1 && (dsig_p < -0.02 || max_na2 > 0.09)) {
                    g_y = (st - 0.5) * dgam_p;
                    tau_y = sig_prev;
                    break;
                }
                sig_prev = sig_cur;
            }
            (void)nmob;
            gy_out[idx] = g_y;
            tauy_out[idx] = tau_y;
            sig0_out[idx] = s0_patch;
            idx++;
        }
    }
    free(sub_mob); free(px); free(py); free(pd); free(pxp); free(pyp);
    free(pfx); free(pfy); free(pvx); free(pvy); free(pi); free(pj);
}

static void save_config_bin(const char *path, const sys_t *s) {
    FILE *fp = fopen(path, "wb");
    if (!fp) { fprintf(stderr, "Failed to open %s\n", path); exit(1); }
    int32_t N = s->N;
    double header[3] = {s->L, s->gamma, (double)N};
    fwrite(&N, sizeof(int32_t), 1, fp);
    fwrite(header, sizeof(double), 3, fp);
    fwrite(s->x, sizeof(double), s->N, fp);
    fwrite(s->y, sizeof(double), s->N, fp);
    fwrite(s->d, sizeof(double), s->N, fp);
    fclose(fp);
}

static void save_disp_bin(const char *path, int N, double gamma, double dsig,
                          const double *x, const double *y, const double *ux, const double *uy) {
    FILE *fp = fopen(path, "wb");
    if (!fp) { fprintf(stderr, "Failed to open %s\n", path); exit(1); }
    int32_t n32 = N;
    fwrite(&n32, sizeof(int32_t), 1, fp);
    fwrite(&gamma, sizeof(double), 1, fp);
    fwrite(&dsig, sizeof(double), 1, fp);
    fwrite(x, sizeof(double), N, fp);
    fwrite(y, sizeof(double), N, fp);
    fwrite(ux, sizeof(double), N, fp);
    fwrite(uy, sizeof(double), N, fp);
    fclose(fp);
}

/* Mode: verify */
static void run_verify(void) {
    rng_t rng; rng_seed(&rng, 12345);
    sys_t *s = sys_alloc(256);
    init_random_config(s, &rng);
    double dr = 0.1;
    swap_mc(s, &rng, 0.2, 200, &dr, NULL, NULL, 0);
    /* Test at nonzero gamma! */
    apply_affine_shear(s, 0.37);
    double U1, sig1, P1, GB1;
    compute_forces(s, &U1, &sig1, &P1, &GB1);
    double *fx1 = malloc(s->N * sizeof(double));
    double *fy1 = malloc(s->N * sizeof(double));
    memcpy(fx1, s->fx, s->N * sizeof(double));
    memcpy(fy1, s->fy, s->N * sizeof(double));

    double U2, sig2, GB2;
    compute_forces_brute(s, &U2, &sig2, &GB2);
    double fdiff = 0.0;
    for (int i = 0; i < s->N; i++) {
        double ex = fabs(fx1[i] - s->fx[i]), ey = fabs(fy1[i] - s->fy[i]);
        if (ex > fdiff) fdiff = ex;
        if (ey > fdiff) fdiff = ey;
    }
    printf("Cell vs brute @ gamma=0.37: dU=%.3e dsig=%.3e dGB=%.3e dfmax=%.3e\n",
           fabs(U1 - U2), fabs(sig1 - sig2), fabs(GB1 - GB2), fdiff);

    /* Finite-difference checks for force, stress, and G_B */
    double eps = 1e-6;
    int pi = 17;
    double ox = s->x[pi];
    s->x[pi] = ox + eps; build_cells(s);
    double Up, Um, sigp, sigm;
    compute_forces(s, &Up, NULL, NULL, NULL);
    s->x[pi] = ox - eps; build_cells(s);
    compute_forces(s, &Um, NULL, NULL, NULL);
    s->x[pi] = ox; build_cells(s);
    printf("FD force check: -dU/dx=%.10f fx=%.10f err=%.3e\n",
           -(Up - Um) / (2 * eps), fx1[pi], fabs(-(Up - Um) / (2 * eps) - fx1[pi]));

    double *xb = malloc(s->N * sizeof(double)), *yb = malloc(s->N * sizeof(double)), g0;
    copy_state(s, xb, yb, NULL, &g0);
    apply_affine_shear(s, eps); compute_forces(s, &Up, &sigp, NULL, NULL);
    restore_state(s, xb, yb, NULL, g0);
    apply_affine_shear(s, -eps); compute_forces(s, &Um, &sigm, NULL, NULL);
    restore_state(s, xb, yb, NULL, g0);
    double V = s->L * s->L;
    printf("FD stress check: (dU/dg)/V=%.10f sig=%.10f err=%.3e\n",
           (Up - Um) / (2 * eps * V), sig1, fabs((Up - Um) / (2 * eps * V) - sig1));
    printf("FD G_B check:    dsig/dg=%.10f  GB=%.10f  err=%.3e\n",
           (sigp - sigm) / (2 * eps), GB1, fabs((sigp - sigm) / (2 * eps) - GB1));

    /* Check LE wrap periodicity: gamma = 0.37 vs gamma = 1.37 */
    apply_affine_shear(s, 1.0);
    double U3, sig3, GB3;
    compute_forces(s, &U3, &sig3, NULL, &GB3);
    printf("LE wrap gamma+1: dU=%.3e dsig=%.3e dGB=%.3e\n",
           fabs(U3 - U1), fabs(sig3 - sig1), fabs(GB3 - GB1));

    /* Verify minimization and G0 */
    restore_state(s, xb, yb, NULL, 0.0);
    double fmax;
    int it = fire_minimize(s, 1e-11, 50000, &U1, &sig1, &P1, &GB1, &fmax);
    double G0 = measure_G0(s, 1e-11);
    printf("FIRE: it=%d e=%.8f P=%.6f sig=%.3e GB=%.6f G0=%.6f fmax=%.3e\n",
           it, U1 / s->N, P1, sig1, GB1, G0, fmax);

    free(fx1); free(fy1); free(xb); free(yb);
    sys_free(s);
}

/* Mode: equil_test N Tini nsweeps seed */
static void run_equil_test(int N, double Tini, int nsweeps, uint64_t seed) {
    rng_t rng; rng_seed(&rng, seed);
    sys_t *s = sys_alloc(N);
    init_random_config(s, &rng);
    double dr = 0.15;
    printf("Equil test N=%d Tini=%.4f nsweeps=%d seed=%llu\n", N, Tini, nsweeps, (unsigned long long)seed);
    /* Warmup at T=0.20 first (500 sweeps), then quench to Tini */
    swap_mc(s, &rng, 0.20, 500, &dr, NULL, NULL, 0);
    double pe = (double)(nsweeps / 20);
    if (pe < 100) pe = 100;
    swap_mc(s, &rng, Tini, nsweeps, &dr, NULL, NULL, (int)pe);
    /* Also report inherent structure energy */
    double U, sig, P, GB, fmax;
    int it = fire_minimize(s, 1e-10, 50000, &U, &sig, &P, &GB, &fmax);
    printf("  IS: it=%d e_IS=%.8f P_IS=%.6f sig_IS=%.6f GB_IS=%.6f fmax=%.3e\n",
           it, U / N, P, sig, GB, fmax);
    sys_free(s);
}

/* Mode: run N Tini nsweeps seed_start nsamples dgam gmax ftol out_prefix save_cfg patinet_ngrid patinet_Rp */
static void run_ensemble(int N, double Tini, int nsweeps, uint64_t seed_start, int nsamples,
                         double dgam, double gmax, double ftol, const char *out_prefix,
                         int save_cfg, int p_ngrid, double p_Rp) {
    char sum_path[512];
    snprintf(sum_path, sizeof(sum_path), "%s_summary.csv", out_prefix);
    FILE *fsum = fopen(sum_path, "w");
    if (!fsum) { fprintf(stderr, "Cannot write %s\n", sum_path); exit(1); }
    fprintf(fsum, "sample,seed,N,Tini,e_eq,e0,P0,sig0,GB0,G0,fmax0,n_fire0,"
                  "gam_f,sig_before_f,dsig_f,d2sum_f,d2max_f,pr_f,vary_f,varx_f,sfrac_f,axis_f,"
                  "gam_peak,sig_peak,sig_final,gam_first_ev,dsig_first_ev,"
                  "gam_drop03,gam_drop05,gam_maxdrop_all,dsig_maxdrop_all,gam_dg01,"
                  "pat_min,pat_mean,pat_std,pat_q10,pat_nfail\n");

    char trj_path[512];
    snprintf(trj_path, sizeof(trj_path), "%s_traj.csv", out_prefix);
    FILE *ftraj = fopen(trj_path, "w");
    fprintf(ftraj, "sample,step,gam,sig,sig_aff,e,dsig_drop,d2sum,d2max,pr,vary,varx,sfrac,nplast\n");

    FILE *fpat = NULL;
    if (p_ngrid > 0) {
        char pat_path[512];
        snprintf(pat_path, sizeof(pat_path), "%s_patinet.csv", out_prefix);
        fpat = fopen(pat_path, "w");
        fprintf(fpat, "sample,patch,gam_y,tau_y,sig0\n");
    }

    int nsteps = (int)floor(gmax / dgam + 0.5);
    double *xprev = malloc(N * sizeof(double));
    double *yprev = malloc(N * sizeof(double));
    double *ux = malloc(N * sizeof(double));
    double *uy = malloc(N * sizeof(double));
    double *ux_max = malloc(N * sizeof(double));
    double *uy_max = malloc(N * sizeof(double));
    double *x_max = malloc(N * sizeof(double));
    double *y_max = malloc(N * sizeof(double));
    double *ux_first = malloc(N * sizeof(double));
    double *uy_first = malloc(N * sizeof(double));
    double *x_first = malloc(N * sizeof(double));
    double *y_first = malloc(N * sizeof(double));

    double t0 = (double)clock() / CLOCKS_PER_SEC;
    for (int k = 0; k < nsamples; k++) {
        uint64_t seed = seed_start + (uint64_t)k;
        rng_t rng; rng_seed(&rng, seed);
        sys_t *s = sys_alloc(N);
        init_random_config(s, &rng);
        double dr = 0.15;
        /* Fast staged annealing to help equilibration at low Tini */
        if (Tini < 0.12) {
            swap_mc(s, &rng, 0.18, 400, &dr, NULL, NULL, 0);
            swap_mc(s, &rng, 0.10, 800, &dr, NULL, NULL, 0);
        }
        if (Tini < 0.065) {
            swap_mc(s, &rng, 0.07, 1500, &dr, NULL, NULL, 0);
        }
        double t_s0 = (double)clock() / CLOCKS_PER_SEC;
        double at, as;
        swap_mc(s, &rng, Tini, nsweeps, &dr, &at, &as, 0);
        double t_s1 = (double)clock() / CLOCKS_PER_SEC;
        double U_eq;
        build_cells(s);
        compute_forces(s, &U_eq, NULL, NULL, NULL);
        double e_eq = U_eq / N;

        /* Minimize to inherent structure at gamma = 0 */
        double U0, sig0, P0, GB0, fmax0;
        int n_fire0 = fire_minimize(s, ftol, 100000, &U0, &sig0, &P0, &GB0, &fmax0);
        double e0 = U0 / N;
        double G0 = measure_G0(s, ftol);
        double t_s2 = (double)clock() / CLOCKS_PER_SEC;

        if (save_cfg) {
            char cpath[512];
            snprintf(cpath, sizeof(cpath), "%s_cfg_%04d.bin", out_prefix, k);
            save_config_bin(cpath, s);
        }

        /* Optional Patinet frozen-matrix local yield strain probe */
        double pat_min = -1.0, pat_mean = -1.0, pat_std = -1.0, pat_q10 = -1.0;
        int pat_nfail = 0;
        if (p_ngrid > 0) {
            int np = p_ngrid * p_ngrid;
            double *gy = malloc(np * sizeof(double));
            double *ty = malloc(np * sizeof(double));
            double *s0p = malloc(np * sizeof(double));
            patinet_local_yield(s, p_Rp, p_ngrid, 0.002, 0.25, ftol > 1e-8 ? ftol : 1e-8, gy, ty, s0p);
            double sum = 0.0, sum2 = 0.0, mn = 1e9;
            for (int p = 0; p < np; p++) {
                fprintf(fpat, "%d,%d,%.6f,%.6f,%.6f\n", k, p, gy[p], ty[p], s0p[p]);
                sum += gy[p]; sum2 += gy[p] * gy[p];
                if (gy[p] < mn) mn = gy[p];
                if (gy[p] < 0.249) pat_nfail++;
            }
            pat_min = mn;
            pat_mean = sum / np;
            double v = sum2 / np - pat_mean * pat_mean;
            pat_std = v > 0 ? sqrt(v) : 0.0;
            /* sort for q10 */
            for (int a = 0; a < np; a++)
                for (int b = a + 1; b < np; b++)
                    if (gy[b] < gy[a]) { double tmp = gy[a]; gy[a] = gy[b]; gy[b] = tmp; }
            int iq = (int)floor(0.10 * (np - 1));
            pat_q10 = gy[iq];
            free(gy); free(ty); free(s0p);
        }

        double t_s3 = (double)clock() / CLOCKS_PER_SEC;
        /* AQS shear loading */
        double sig_prev = sig0;
        double gam_f = -1.0, sig_before_f = 0.0, dsig_f = -1.0;
        double d2sum_f = 0.0, d2max_f = 0.0, pr_f = 0.0, vary_f = 0.0, varx_f = 0.0, sfrac_f = 0.0;
        int axis_f = -1;
        double gam_peak = 0.0, sig_peak = sig0;
        double gam_first_ev = -1.0, dsig_first_ev = 0.0;
        double gam_drop03 = -1.0, gam_drop05 = -1.0, gam_dg01 = -1.0;
        double gam_maxdrop_all = -1.0, dsig_maxdrop_all = -1.0;
        double sig_cur = sig0;
        int has_first = 0;
        double gam_first_saved = 0.0, dsig_first_saved = 0.0;
        /* Track largest drop near overshoot (gam <= 0.12) separately from full-window max drop */
        double sig_peak_ov = sig0; (void)sig_peak_ov;

        for (int st = 1; st <= nsteps; st++) {
            copy_state(s, xprev, yprev, NULL, NULL);
            apply_affine_shear(s, dgam);
            double sig_aff;
            compute_forces(s, NULL, &sig_aff, NULL, NULL);
            double U_cur, P_cur, fmax_c;
            fire_minimize(s, ftol, 20000, &U_cur, &sig_cur, &P_cur, NULL, &fmax_c);
            double e_cur = U_cur / N;
            double dsig_drop = sig_prev - sig_cur; /* positive = stress drop! */
            int nplast = 0;
            for (int i = 0; i < N; i++) {
                double x_aff = xprev[i] + dgam * yprev[i];
                double dx, dy;
                le_min_img(s->x[i] - x_aff, s->y[i] - yprev[i], s->L, s->invL, s->gam_wrap, &dx, &dy);
                ux[i] = dx; uy[i] = dy;
                if (dx * dx + dy * dy > 0.01) nplast++;
            }
            double d2s, d2m, pr, vy, vx, sf; int ax;
            band_metrics(s, ux, uy, &d2s, &d2m, &pr, &vy, &vx, &sf, &ax);

            if (sig_cur > sig_peak) { sig_peak = sig_cur; gam_peak = s->gamma; }
            if (gam_first_ev < 0.0 && dsig_drop > 1e-4) {
                gam_first_ev = s->gamma; dsig_first_ev = dsig_drop;
            }
            if (!has_first && dsig_drop > 2e-4) {
                has_first = 1; gam_first_saved = s->gamma; dsig_first_saved = dsig_drop;
                memcpy(x_first, s->x, N * sizeof(double));
                memcpy(y_first, s->y, N * sizeof(double));
                memcpy(ux_first, ux, N * sizeof(double));
                memcpy(uy_first, uy, N * sizeof(double));
            }
            if (gam_drop03 < 0.0 && dsig_drop >= 0.03) gam_drop03 = s->gamma;
            if (gam_drop05 < 0.0 && dsig_drop >= 0.05) gam_drop05 = s->gamma;
            if (gam_dg01 < 0.0 && d2s > 0.01 * N) gam_dg01 = s->gamma;

            if (dsig_drop > dsig_maxdrop_all) {
                dsig_maxdrop_all = dsig_drop; gam_maxdrop_all = s->gamma;
            }
            /* Primary gam_f: largest single-step drop while near/at the overshoot (s->gamma <= 0.125 and sig_prev >= 0.75 * sig_peak) */
            if (s->gamma <= 0.125 && sig_prev >= 0.75 * sig_peak && dsig_drop > dsig_f) {
                dsig_f = dsig_drop; gam_f = s->gamma; sig_before_f = sig_prev;
                d2sum_f = d2s; d2max_f = d2m; pr_f = pr;
                vary_f = vy; varx_f = vx; sfrac_f = sf; axis_f = ax;
                memcpy(x_max, s->x, N * sizeof(double));
                memcpy(y_max, s->y, N * sizeof(double));
                memcpy(ux_max, ux, N * sizeof(double));
                memcpy(uy_max, uy, N * sizeof(double));
            }

            /* Record every step for compact trajectory (enables exact early-loading plastic strain fits!) */
            fprintf(ftraj, "%d,%d,%.6f,%.7f,%.7f,%.8f,%.7f,%.5f,%.5f,%.5f,%.4f,%.4f,%.4f,%d\n",
                    k, st, s->gamma, sig_cur, sig_aff, e_cur, dsig_drop, d2s, d2m, pr, vy, vx, sf, nplast);
            sig_prev = sig_cur;
        }
        /* Save displacement fields for sample k if save_cfg */
        if (save_cfg) {
            char dpath[512];
            snprintf(dpath, sizeof(dpath), "%s_drop_%04d.bin", out_prefix, k);
            save_disp_bin(dpath, N, gam_f, dsig_f, x_max, y_max, ux_max, uy_max);
            if (has_first) {
                snprintf(dpath, sizeof(dpath), "%s_first_%04d.bin", out_prefix, k);
                save_disp_bin(dpath, N, gam_first_saved, dsig_first_saved, x_first, y_first, ux_first, uy_first);
            }
        }

        fprintf(fsum, "%d,%llu,%d,%.4f,%.8f,%.8f,%.6f,%.7f,%.6f,%.6f,%.3e,%d,"
                      "%.6f,%.7f,%.7f,%.5f,%.5f,%.5f,%.4f,%.4f,%.4f,%d,"
                      "%.6f,%.7f,%.7f,%.6f,%.7f,"
                      "%.6f,%.6f,%.6f,%.7f,%.6f,"
                      "%.6f,%.6f,%.6f,%.6f,%d\n",
                k, (unsigned long long)seed, N, Tini, e_eq, e0, P0, sig0, GB0, G0, fmax0, n_fire0,
                gam_f, sig_before_f, dsig_f, d2sum_f, d2max_f, pr_f, vary_f, varx_f, sfrac_f, axis_f,
                gam_peak, sig_peak, sig_cur, gam_first_ev, dsig_first_ev,
                gam_drop03, gam_drop05, gam_maxdrop_all, dsig_maxdrop_all, gam_dg01,
                pat_min, pat_mean, pat_std, pat_q10, pat_nfail);
        fflush(fsum); fflush(ftraj); if (fpat) fflush(fpat);
        if ((k + 1) % 5 == 0 || k == 0 || k == nsamples - 1) {
            double dt = (double)clock() / CLOCKS_PER_SEC - t0;
            printf("[%d/%d] dt=%.1fs (mc=%.1f f0=%.1f pat=%.1f aqs=%.1f) e0=%.6f G0=%.3f gam_f=%.5f dsig_f=%.5f gam_pk=%.5f vary=%.2f varx=%.2f pat_min=%.3f at=%.2f as=%.2f\n",
                   k + 1, nsamples, dt, t_s1-t_s0, t_s2-t_s1, t_s3-t_s2, ((double)clock()/CLOCKS_PER_SEC)-t_s3, e0, G0, gam_f, dsig_f, gam_peak, vary_f, varx_f, pat_min, at, as);
            fflush(stdout);
        }
        sys_free(s);
    }

    free(xprev); free(yprev); free(ux); free(uy);
    free(ux_max); free(uy_max); free(x_max); free(y_max);
    free(ux_first); free(uy_first); free(x_first); free(y_first);
    fclose(fsum); fclose(ftraj); if (fpat) fclose(fpat);
}

int main(int argc, char **argv) {
    init_model_constants();
    if (argc < 2) {
        fprintf(stderr, "Usage:\n"
                        "  %s verify\n"
                        "  %s equil_test N Tini nsweeps seed\n"
                        "  %s run N Tini nsweeps seed_start nsamples dgam gmax ftol out_prefix save_cfg p_ngrid p_Rp\n",
                argv[0], argv[0], argv[0]);
        return 1;
    }
    if (strcmp(argv[1], "verify") == 0) {
        run_verify();
    } else if (strcmp(argv[1], "equil_test") == 0) {
        if (argc < 6) return 1;
        run_equil_test(atoi(argv[2]), atof(argv[3]), atoi(argv[4]), strtoull(argv[5], NULL, 10));
    } else if (strcmp(argv[1], "run") == 0) {
        if (argc < 14) return 1;
        run_ensemble(atoi(argv[2]), atof(argv[3]), atoi(argv[4]),
                     strtoull(argv[5], NULL, 10), atoi(argv[6]),
                     atof(argv[7]), atof(argv[8]), atof(argv[9]),
                     argv[10], atoi(argv[11]), atoi(argv[12]), atof(argv[13]));
    } else {
        fprintf(stderr, "Unknown mode: %s\n", argv[1]);
        return 1;
    }
    return 0;
}
