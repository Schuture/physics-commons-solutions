#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>

// Fast xoshiro256** RNG
static uint64_t rng_s[4];
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_next(void) {
    uint64_t r = rotl(rng_s[1] * 5, 7) * 9;
    uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0]; rng_s[3] ^= rng_s[1]; rng_s[1] ^= rng_s[2]; rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t; rng_s[3] = rotl(rng_s[3], 45);
    return r;
}
static inline void rng_seed(uint64_t seed) {
    uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
    for (int i = 0; i < 4; i++) {
        z += 0x9e3779b97f4a7c15ULL;
        uint64_t x = z;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        rng_s[i] = x ^ (x >> 31);
    }
}
static inline double rng_u(void) { return (rng_next() >> 11) * (1.0 / 9007199254740992.0); }
static inline double rng_n(void) {
    double u1 = rng_u(); if (u1 < 1e-15) u1 = 1e-15;
    return sqrt(-2.0 * log(u1)) * cos(6.28318530717958647692 * rng_u());
}

// Exact Singh, Ozawa, Berthier (PRM 4, 025603, 2020) 2D polydisperse soft-sphere model
#define RCUT 1.25
#define R2C  (RCUT * RCUT)
static double c0, c2, c4, dmin, dmax, max_rcut, skin = 0.40;

static void init_model(void) {
    double r12 = pow(RCUT, 12);
    c0 = -28.0 / r12;
    c2 = 48.0 / (r12 * R2C);
    c4 = -21.0 / (r12 * R2C * R2C);
    double alpha = 0.45;
    dmax = (1.0 + alpha) / (2.0 * alpha); // 1.611111...
    dmin = alpha * dmax;                  // 0.725
    max_rcut = RCUT * dmax;               // ~2.014
}

static inline double pair_dij(double di, double dj) {
    return 0.5 * (di + dj) * (1.0 - 0.2 * fabs(di - dj));
}

static inline double pair_u(double r2, double di, double dj) {
    double dij = pair_dij(di, dj);
    double q2 = r2 / (dij * dij);
    if (q2 >= R2C) return 0.0;
    double iq2 = 1.0 / q2;
    double iq6 = iq2 * iq2 * iq2;
    return iq6 * iq6 + c0 + c2 * q2 + c4 * q2 * q2;
}

typedef struct {
    int N, nx, ny;
    double L, rho, strain;
    double *x, *y, *d, *fx, *fy, *vx, *vy;
    // Reference positions for Verlet rebuild and D2min
    double *xr, *yr, *x0, *y0;
    double strain0, strain_ref;
    // Cell lists
    int *head, *next;
    double cx, cy;
    // Verlet neighbor list (unique pairs i < j)
    int *nli, *nlj;
    int npairs, cap_pairs;
    int n_rebuilds;
} Sys;

static inline void min_image(double dx, double dy, double L, double g, double *rdx, double *rdy) {
    double halfL = 0.5 * L;
    // wrap g into [-0.5, 0.5] so box tilt stays small
    double gw = g - nearbyint(g);
    if (dy > halfL) { dy -= L; dx -= gw * L; }
    else if (dy < -halfL) { dy += L; dx += gw * L; }
    dx -= L * nearbyint(dx / L);
    *rdx = dx; *rdy = dy;
}

static inline void wrap_pos(double *x, double *y, double L, double g) {
    double gw = g - nearbyint(g);
    double ky = floor(*y / L);
    if (ky != 0.0) { *y -= ky * L; *x -= ky * gw * L; }
    *x -= L * floor(*x / L);
}

static Sys *create_sys(int N, double rho, uint64_t seed) {
    rng_seed(seed);
    Sys *s = calloc(1, sizeof(Sys));
    s->N = N; s->rho = rho; s->L = sqrt(N / rho); s->strain = 0.0;
    s->x = malloc(N * sizeof(double)); s->y = malloc(N * sizeof(double));
    s->d = malloc(N * sizeof(double));
    s->fx = calloc(N, sizeof(double)); s->fy = calloc(N, sizeof(double));
    s->vx = calloc(N, sizeof(double)); s->vy = calloc(N, sizeof(double));
    s->xr = malloc(N * sizeof(double)); s->yr = malloc(N * sizeof(double));
    s->x0 = malloc(N * sizeof(double)); s->y0 = malloc(N * sizeof(double));
    double rlist = max_rcut + skin;
    s->nx = (int)(s->L / rlist); if (s->nx < 3) s->nx = 3;
    s->ny = s->nx;
    s->cx = s->L / s->nx; s->cy = s->L / s->ny;
    s->head = malloc(s->nx * s->ny * sizeof(int));
    s->next = malloc(N * sizeof(int));
    s->cap_pairs = N * 20;
    s->nli = malloc(s->cap_pairs * sizeof(int));
    s->nlj = malloc(s->cap_pairs * sizeof(int));
    double inv_a2 = 1.0 / (dmin * dmin), inv_b2 = 1.0 / (dmax * dmax);
    for (int i = 0; i < N; i++) {
        s->d[i] = 1.0 / sqrt(inv_a2 - rng_u() * (inv_a2 - inv_b2));
        s->x[i] = rng_u() * s->L;
        s->y[i] = rng_u() * s->L;
    }
    return s;
}

static void free_sys(Sys *s) {
    free(s->x); free(s->y); free(s->d); free(s->fx); free(s->fy);
    free(s->vx); free(s->vy); free(s->xr); free(s->yr); free(s->x0); free(s->y0);
    free(s->head); free(s->next); free(s->nli); free(s->nlj); free(s);
}

static void build_cells(Sys *s) {
    int nc = s->nx * s->ny;
    for (int c = 0; c < nc; c++) s->head[c] = -1;
    double icx = 1.0 / s->cx, icy = 1.0 / s->cy;
    for (int i = 0; i < s->N; i++) {
        wrap_pos(&s->x[i], &s->y[i], s->L, s->strain);
        int ix = (int)(s->x[i] * icx); if (ix < 0) ix = 0; if (ix >= s->nx) ix = s->nx - 1;
        int iy = (int)(s->y[i] * icy); if (iy < 0) iy = 0; if (iy >= s->ny) iy = s->ny - 1;
        int c = iy * s->nx + ix;
        s->next[i] = s->head[c]; s->head[c] = i;
    }
}

static void build_verlet(Sys *s) {
    build_cells(s);
    int nx = s->nx, ny = s->ny;
    double L = s->L, g = s->strain, gw = g - nearbyint(g);
    double rl = max_rcut + skin, rl2 = rl * rl;
    int np = 0;
    for (int iy = 0; iy < ny; iy++) {
        for (int ix = 0; ix < nx; ix++) {
            int c1 = iy * nx + ix;
            for (int i = s->head[c1]; i != -1; i = s->next[i]) {
                double xi = s->x[i], yi = s->y[i];
                // Same cell (j > i)
                for (int j = s->next[i]; j != -1; j = s->next[j]) {
                    double dx, dy; min_image(xi - s->x[j], yi - s->y[j], L, g, &dx, &dy);
                    if (dx*dx + dy*dy < rl2) {
                        if (np >= s->cap_pairs) {
                            s->cap_pairs *= 2;
                            s->nli = realloc(s->nli, s->cap_pairs*sizeof(int));
                            s->nlj = realloc(s->nlj, s->cap_pairs*sizeof(int));
                        }
                        s->nli[np] = i; s->nlj[np] = j; np++;
                    }
                }
                // Neighbor cells: dy=0, dx=+1; dy=+1, dx=-1..1 (plus LE shift window)
                int dxs_0[] = {1};
                for (int k = 0; k < 1; k++) {
                    int jx = (ix + dxs_0[k] + nx) % nx;
                    int c2 = iy * nx + jx;
                    if (c2 == c1) continue;
                    for (int j = s->head[c2]; j != -1; j = s->next[j]) {
                        double dx, dy; min_image(xi - s->x[j], yi - s->y[j], L, g, &dx, &dy);
                        if (dx*dx + dy*dy < rl2) {
                            if (np >= s->cap_pairs) {
                                s->cap_pairs *= 2;
                                s->nli = realloc(s->nli, s->cap_pairs*sizeof(int));
                                s->nlj = realloc(s->nlj, s->cap_pairs*sizeof(int));
                            }
                            s->nli[np] = i; s->nlj[np] = j; np++;
                        }
                    }
                }
                int jy = (iy + 1) % ny;
                int x_shift = 0;
                if (iy == ny - 1) {
                    // LE shifts x by -gw*L when going y: L -> 0
                    x_shift = (int)floor(-gw * nx + 0.5);
                }
                // Search dx in [-2, 2] on boundary row (or [-1, 1] inside) to guarantee zero missed pairs
                int lo = (iy == ny - 1) ? -2 : -1;
                int hi = (iy == ny - 1) ?  2 :  1;
                for (int ddx = lo; ddx <= hi; ddx++) {
                    int jx = ((ix + x_shift + ddx) % nx + nx) % nx;
                    int c2 = jy * nx + jx;
                    if (iy == ny - 1 && hi - lo + 1 >= nx && ddx > lo + nx - 1) continue;
                    for (int j = s->head[c2]; j != -1; j = s->next[j]) {
                        double dx, dy; min_image(xi - s->x[j], yi - s->y[j], L, g, &dx, &dy);
                        if (dx*dx + dy*dy < rl2) {
                            if (np >= s->cap_pairs) {
                                s->cap_pairs *= 2;
                                s->nli = realloc(s->nli, s->cap_pairs*sizeof(int));
                                s->nlj = realloc(s->nlj, s->cap_pairs*sizeof(int));
                            }
                            s->nli[np] = i; s->nlj[np] = j; np++;
                        }
                    }
                }
            }
        }
    }
    // Wait: if iy == ny - 1 and nx <= 4, two ddx could hit the same jx! Deduplicate safely only needed if nx <= 4 (N <= 64).
    // For safety when ny==nx<=5, enforce jx visited mask if desired; all our runs have N>=256 -> L>=16 -> nx>=6.
    s->npairs = np;
    memcpy(s->xr, s->x, s->N * sizeof(double));
    memcpy(s->yr, s->y, s->N * sizeof(double));
    s->strain_ref = s->strain;
    s->n_rebuilds++;
}

static inline int need_rebuild(Sys *s) {
    double max_dr = 0.0, L = s->L;
    double dg = fabs(s->strain - s->strain_ref);
    double g = s->strain;
    for (int i = 0; i < s->N; i++) {
        double dx, dy; min_image(s->x[i] - s->xr[i], s->y[i] - s->yr[i], L, g, &dx, &dy);
        double d2 = dx*dx + dy*dy;
        if (d2 > max_dr) max_dr = d2;
    }
    double disp = sqrt(max_dr) + 0.5 * dg * L;
    return (2.0 * disp > 0.9 * skin);
}

static double forces_verlet(Sys *s, double *sig_out, double *p_out) {
    int N = s->N;
    double L = s->L, g = s->strain;
    for (int i = 0; i < N; i++) { s->fx[i] = 0.0; s->fy[i] = 0.0; }
    double U = 0.0, sxy = 0.0, vir = 0.0;
    const int *nli = s->nli, *nlj = s->nlj;
    const double *x = s->x, *y = s->y, *d = s->d;
    double *fx = s->fx, *fy = s->fy;
    for (int p = 0; p < s->npairs; p++) {
        int i = nli[p], j = nlj[p];
        double dx, dy; min_image(x[i] - x[j], y[i] - y[j], L, g, &dx, &dy);
        double r2 = dx*dx + dy*dy;
        double dij = pair_dij(d[i], d[j]);
        double inv_d2 = 1.0 / (dij * dij);
        double q2 = r2 * inv_d2;
        if (q2 < R2C) {
            double iq2 = 1.0 / q2;
            double iq6 = iq2 * iq2 * iq2;
            double iq12 = iq6 * iq6;
            U += iq12 + c0 + c2 * q2 + c4 * q2 * q2;
            double fmag = inv_d2 * (12.0 * iq12 * iq2 - 2.0 * c2 - 4.0 * c4 * q2);
            double fxij = fmag * dx, fyij = fmag * dy;
            fx[i] += fxij; fy[i] += fyij;
            fx[j] -= fxij; fy[j] -= fyij;
            sxy += dx * fyij;
            vir += dx * fxij + dy * fyij;
        }
    }
    if (sig_out) *sig_out = -sxy / (L * L); // Repulsive pair compressed at (dx<0, dy>0) under +shear gives fmag>0, fyij>0, dx*fyij<0 => -sxy/V > 0 resists +shear.
    if (p_out) *p_out = 0.5 * vir / (L * L);
    return U;
}

// Local energy of particle i using cell lists (for fast MC & swap MC)
static double particle_energy(Sys *s, int i, double xi, double yi, double di) {
    int nx = s->nx, ny = s->ny;
    double L = s->L, g = s->strain;
    int ix = (int)(xi / s->cx); if (ix < 0) ix = 0; if (ix >= nx) ix = nx - 1;
    int iy = (int)(yi / s->cy); if (iy < 0) iy = 0; if (iy >= ny) iy = ny - 1;
    double e = 0.0;
    for (int dy = -1; dy <= 1; dy++) {
        int jy = (iy + dy + ny) % ny;
        for (int dx = -1; dx <= 1; dx++) {
            int jx = (ix + dx + nx) % nx;
            for (int j = s->head[jy * nx + jx]; j != -1; j = s->next[j]) {
                if (j == i) continue;
                double rdx, rdy; min_image(xi - s->x[j], yi - s->y[j], L, g, &rdx, &rdy);
                double dij = pair_dij(di, s->d[j]);
                double q2 = (rdx*rdx + rdy*rdy) / (dij * dij);
                if (q2 < R2C) {
                    double iq2 = 1.0 / q2;
                    double iq6 = iq2 * iq2 * iq2;
                    e += iq6 * iq6 + c0 + c2 * q2 + c4 * q2 * q2;
                }
            }
        }
    }
    return e;
}

// Update cell list when particle i moves from (ox, oy) to (nxp, nyp)
static void cell_move(Sys *s, int i, double ox, double oy, double nxp, double nyp) {
    int oix = (int)(ox / s->cx); if (oix < 0) oix = 0; if (oix >= s->nx) oix = s->nx - 1;
    int oiy = (int)(oy / s->cy); if (oiy < 0) oiy = 0; if (oiy >= s->ny) oiy = s->ny - 1;
    int nix = (int)(nxp / s->cx); if (nix < 0) nix = 0; if (nix >= s->nx) nix = s->nx - 1;
    int niy = (int)(nyp / s->cy); if (niy < 0) niy = 0; if (niy >= s->ny) niy = s->ny - 1;
    int oc = oiy * s->nx + oix, nc = niy * s->nx + nix;
    if (oc == nc) return;
    int prev = -1, cur = s->head[oc];
    while (cur != -1 && cur != i) { prev = cur; cur = s->next[cur]; }
    if (cur == i) {
        if (prev == -1) s->head[oc] = s->next[i]; else s->next[prev] = s->next[i];
    }
    s->next[i] = s->head[nc]; s->head[nc] = i;
}

// Compute hexatic order: global |<psi6>| (crystal test) and local <|psi6|>
static void hexatic_psi6(Sys *s, double *glob_out, double *loc_out) {
    build_verlet(s);
    int N = s->N;
    double *re = calloc(N, sizeof(double)), *im = calloc(N, sizeof(double));
    int *cnt = calloc(N, sizeof(int));
    double L = s->L, g = s->strain;
    for (int p = 0; p < s->npairs; p++) {
        int i = s->nli[p], j = s->nlj[p];
        double dx, dy; min_image(s->x[j] - s->x[i], s->y[j] - s->y[i], L, g, &dx, &dy);
        double dij = pair_dij(s->d[i], s->d[j]);
        if (dx*dx + dy*dy < (1.45 * dij) * (1.45 * dij)) {
            double ang = 6.0 * atan2(dy, dx);
            double c = cos(ang), sn = sin(ang);
            re[i] += c; im[i] += sn; cnt[i]++;
            re[j] += c; im[j] += sn; cnt[j]++;
        }
    }
    double sum_loc = 0.0, gre = 0.0, gim = 0.0;
    for (int i = 0; i < N; i++) {
        if (cnt[i] > 0) {
            double ri = re[i] / cnt[i], ii = im[i] / cnt[i];
            sum_loc += sqrt(ri*ri + ii*ii);
            gre += ri; gim += ii;
        }
    }
    free(re); free(im); free(cnt);
    *glob_out = sqrt(gre*gre + gim*gim) / N;
    *loc_out = sum_loc / N;
}

// FIRE energy minimization (exact AQS minimizer)
static double fire_minimize(Sys *s, double ftol, int max_steps, double *sig_out) {
    int N = s->N;
    for (int i = 0; i < N; i++) { s->vx[i] = 0.0; s->vy[i] = 0.0; }
    double dt = 0.005, dt_max = 0.05, alpha = 0.1;
    int np_pos = 0;
    build_verlet(s);
    double U = forces_verlet(s, sig_out, NULL);
    for (int step = 0; step < max_steps; step++) {
        // Check force max
        double fmax2 = 0.0, P = 0.0, vnorm2 = 0.0, fnorm2 = 0.0;
        for (int i = 0; i < N; i++) {
            double fi2 = s->fx[i]*s->fx[i] + s->fy[i]*s->fy[i];
            if (fi2 > fmax2) fmax2 = fi2;
            fnorm2 += fi2;
            vnorm2 += s->vx[i]*s->vx[i] + s->vy[i]*s->vy[i];
            P += s->fx[i]*s->vx[i] + s->fy[i]*s->vy[i];
        }
        if (sqrt(fmax2) < ftol) break;
        if (P > 0.0) {
            np_pos++;
            if (np_pos > 5) {
                dt = (dt * 1.1 < dt_max) ? dt * 1.1 : dt_max;
                alpha *= 0.99;
            }
        } else {
            np_pos = 0;
            dt *= 0.5; if (dt < 1e-5) dt = 1e-5;
            alpha = 0.1;
            for (int i = 0; i < N; i++) { s->vx[i] = 0.0; s->vy[i] = 0.0; }
        }
        if (fnorm2 > 0.0 && vnorm2 > 0.0) {
            double scale = alpha * sqrt(vnorm2 / fnorm2);
            double om = 1.0 - alpha;
            for (int i = 0; i < N; i++) {
                s->vx[i] = om * s->vx[i] + scale * s->fx[i];
                s->vy[i] = om * s->vy[i] + scale * s->fy[i];
            }
        }
        // Semi-implicit Euler step with displacement cap
        double maxstep = 0.05;
        double maxd = 0.0;
        for (int i = 0; i < N; i++) {
            s->vx[i] += s->fx[i] * dt;
            s->vy[i] += s->fy[i] * dt;
            double dm = sqrt(s->vx[i]*s->vx[i] + s->vy[i]*s->vy[i]) * dt;
            if (dm > maxd) maxd = dm;
        }
        double fac = (maxd > maxstep) ? (maxstep / maxd) : 1.0;
        for (int i = 0; i < N; i++) {
            s->x[i] += s->vx[i] * dt * fac;
            s->y[i] += s->vy[i] * dt * fac;
            wrap_pos(&s->x[i], &s->y[i], s->L, s->strain);
        }
        if (need_rebuild(s)) build_verlet(s);
        U = forces_verlet(s, sig_out, NULL);
    }
    return U;
}

// Compute gentle initial relaxation (steepest descent with force cap) before MC
static void soft_relax(Sys *s, int steps) {
    int N = s->N;
    build_verlet(s);
    for (int st = 0; st < steps; st++) {
        forces_verlet(s, NULL, NULL);
        for (int i = 0; i < N; i++) {
            double f2 = s->fx[i]*s->fx[i] + s->fy[i]*s->fy[i];
            double fm = sqrt(f2);
            double scale = (fm > 10.0) ? (0.01 / fm) : 0.001;
            s->x[i] += scale * s->fx[i];
            s->y[i] += scale * s->fy[i];
            wrap_pos(&s->x[i], &s->y[i], s->L, s->strain);
        }
        if ((st % 10) == 9 || need_rebuild(s)) build_verlet(s);
    }
}

// Swap Monte Carlo equilibration at temperature Tp (returns mean acceptance rates)
static void swap_mc(Sys *s, double Tp, int nsweeps, double *acc_t, double *acc_sw) {
    int N = s->N;
    double invT = 1.0 / Tp;
    double dr_max = 0.02 + 0.22 * sqrt(Tp); if (dr_max > 0.25) dr_max = 0.25;
    double p_swap = 0.20;
    long nt = 0, at = 0, ns = 0, as = 0;
    long nt_blk = 0, at_blk = 0;
    build_cells(s);
    for (int sw = 0; sw < nsweeps; sw++) {
        for (int k = 0; k < N; k++) {
            if (rng_u() < p_swap) {
                ns++;
                int i = (int)(rng_u() * N);
                int j = (int)(rng_u() * N);
                if (i == j) continue;
                double di = s->d[i], dj = s->d[j];
                double e_old = particle_energy(s, i, s->x[i], s->y[i], di)
                             + particle_energy(s, j, s->x[j], s->y[j], dj);
                double e_new = particle_energy(s, i, s->x[i], s->y[i], dj)
                             + particle_energy(s, j, s->x[j], s->y[j], di);
                double de = e_new - e_old;
                if (de <= 0.0 || rng_u() < exp(-invT * de)) {
                    s->d[i] = dj; s->d[j] = di; as++;
                }
            } else {
                nt++; nt_blk++;
                int i = (int)(rng_u() * N);
                double ox = s->x[i], oy = s->y[i], di = s->d[i];
                double nx = ox + (2.0 * rng_u() - 1.0) * dr_max;
                double ny = oy + (2.0 * rng_u() - 1.0) * dr_max;
                wrap_pos(&nx, &ny, s->L, s->strain);
                double e_old = particle_energy(s, i, ox, oy, di);
                double e_new = particle_energy(s, i, nx, ny, di);
                double de = e_new - e_old;
                if (de <= 0.0 || rng_u() < exp(-invT * de)) {
                    s->x[i] = nx; s->y[i] = ny;
                    cell_move(s, i, ox, oy, nx, ny);
                    at++; at_blk++;
                }
            }
        }
        // Adapt dr_max during first 200 sweeps only
        if (sw < 200 && (sw + 1) % 20 == 0 && nt_blk > 0) {
            double rate = (double)at_blk / nt_blk;
            if (rate < 0.35) dr_max *= 0.80;
            else if (rate > 0.55) dr_max *= 1.20;
            if (dr_max < 0.005) dr_max = 0.005;
            if (dr_max > 0.35) dr_max = 0.35;
            nt_blk = 0; at_blk = 0;
        }
    }
    if (acc_t) *acc_t = (nt > 0) ? (double)at / nt : 0.0;
    if (acc_sw) *acc_sw = (ns > 0) ? (double)as / ns : 0.0;
}

// Falk-Langer D2min between (x0, y0, strain0) and (x, y, strain), cutoff rc=2.5
static void compute_d2min(Sys *s, const double *x0, const double *y0, double g0,
                          double *d2min, double *pr_out, double *xi_out) {
    int N = s->N;
    double L = s->L, g = s->strain, rc = 2.5, rc2 = rc * rc;
    // Build cell list on reference (x0, y0)
    int nx = (int)(L / rc); if (nx < 3) nx = 3;
    int ny = nx;
    double cx = L / nx, cy = L / ny;
    int *head = malloc(nx * ny * sizeof(int));
    int *next = malloc(N * sizeof(int));
    for (int c = 0; c < nx*ny; c++) head[c] = -1;
    for (int i = 0; i < N; i++) {
        double xi = x0[i], yi = y0[i]; wrap_pos(&xi, &yi, L, g0);
        int ix = (int)(xi / cx); if (ix>=nx) ix=nx-1; if (ix<0) ix=0;
        int iy = (int)(yi / cy); if (iy>=ny) iy=ny-1; if (iy<0) iy=0;
        int c = iy*nx + ix; next[i] = head[c]; head[c] = i;
    }
    double s1 = 0.0, s2 = 0.0;
    for (int i = 0; i < N; i++) {
        double xi0 = x0[i], yi0 = y0[i]; wrap_pos(&xi0, &yi0, L, g0);
        int ix = (int)(xi0 / cx); if (ix>=nx) ix=nx-1; if (ix<0) ix=0;
        int iy = (int)(yi0 / cy); if (iy>=ny) iy=ny-1; if (iy<0) iy=0;
        double Y00=0, Y01=0, Y11=0, X00=0, X01=0, X10=0, X11=0;
        int nb = 0;
        // Collect neighbors in small stack buffer
        double rx0[64], ry0[64], rx1[64], ry1[64];
        for (int dy = -1; dy <= 1; dy++) {
            int jy = (iy + dy + ny) % ny;
            for (int dx = -2; dx <= 2; dx++) {
                if (dy == 0 && (dx < -1 || dx > 1)) continue;
                int jx = (ix + dx + nx) % nx;
                for (int j = head[jy*nx+jx]; j != -1; j = next[j]) {
                    if (j == i) continue;
                    double dx0, dy0; min_image(x0[j] - x0[i], y0[j] - y0[i], L, g0, &dx0, &dy0);
                    if (dx0*dx0 + dy0*dy0 < rc2 && nb < 64) {
                        double dx1, dy1; min_image(s->x[j] - s->x[i], s->y[j] - s->y[i], L, g, &dx1, &dy1);
                        rx0[nb]=dx0; ry0[nb]=dy0; rx1[nb]=dx1; ry1[nb]=dy1;
                        Y00 += dx0*dx0; Y01 += dx0*dy0; Y11 += dy0*dy0;
                        X00 += dx1*dx0; X01 += dx1*dy0; X10 += dy1*dx0; X11 += dy1*dy0;
                        nb++;
                    }
                }
            }
        }
        double det = Y00*Y11 - Y01*Y01;
        if (nb < 3 || fabs(det) < 1e-12) { d2min[i] = 0.0; continue; }
        double iY00 = Y11/det, iY01 = -Y01/det, iY11 = Y00/det;
        double J00 = X00*iY00 + X01*iY01;
        double J01 = X00*iY01 + X01*iY11;
        double J10 = X10*iY00 + X11*iY01;
        double J11 = X10*iY01 + X11*iY11;
        double e = 0.0;
        for (int k = 0; k < nb; k++) {
            double ex = rx1[k] - (J00*rx0[k] + J01*ry0[k]);
            double ey = ry1[k] - (J10*rx0[k] + J11*ry0[k]);
            e += ex*ex + ey*ey;
        }
        d2min[i] = e;
        s1 += e; s2 += e*e;
    }
    *pr_out = (s2 > 0.0) ? (s1*s1)/(N*s2) : 1.0;

    // Bin D2min onto grid of spacing ~1.0 to compute chord-length spacing (Singh-Ozawa-Berthier threshold = 2.0)
    int G = (int)floor(L); if (G < 8) G = 8;
    double *grid = calloc(G*G, sizeof(double));
    int *gcnt = calloc(G*G, sizeof(int));
    for (int i = 0; i < N; i++) {
        double xi = x0[i], yi = y0[i]; wrap_pos(&xi, &yi, L, g0);
        int gx = (int)(xi / L * G); if (gx>=G) gx=G-1;
        int gy = (int)(yi / L * G); if (gy>=G) gy=G-1;
        grid[gy*G+gx] += d2min[i]; gcnt[gy*G+gx]++;
    }
    double thr = 2.0;
    for (int k = 0; k < G*G; k++) if (gcnt[k] > 0) grid[k] /= gcnt[k];
    double csum = 0.0; long ccnt = 0;
    for (int y = 0; y < G; y++) {
        int on=0, off=0;
        for (int x = 0; x < G; x++) { if (grid[y*G+x]>=thr) on=1; else off=1; }
        if (!on || !off) continue;
        int st = 0; while (grid[y*G+st] < thr) st++;
        int run = 0;
        for (int k = 1; k <= G; k++) {
            int x = (st+k)%G;
            if (grid[y*G+x] < thr) run++;
            else if (run > 0) { csum += run * (L / G); ccnt++; run = 0; }
        }
    }
    for (int x = 0; x < G; x++) {
        int on=0, off=0;
        for (int y = 0; y < G; y++) { if (grid[y*G+x]>=thr) on=1; else off=1; }
        if (!on || !off) continue;
        int st = 0; while (grid[st*G+x] < thr) st++;
        int run = 0;
        for (int k = 1; k <= G; k++) {
            int y = (st+k)%G;
            if (grid[y*G+x] < thr) run++;
            else if (run > 0) { csum += run * (L / G); ccnt++; run = 0; }
        }
    }
    *xi_out = (ccnt > 0) ? (csum / ccnt) : L;
    free(grid); free(gcnt); free(head); free(next);
}

static void save_cfg(Sys *s, const char *fn) {
    FILE *fp = fopen(fn, "wb");
    if (!fp) { fprintf(stderr, "Cannot write %s\n", fn); exit(1); }
    fwrite(&s->N, sizeof(int), 1, fp);
    fwrite(&s->L, sizeof(double), 1, fp);
    fwrite(&s->strain, sizeof(double), 1, fp);
    fwrite(s->x, sizeof(double), s->N, fp);
    fwrite(s->y, sizeof(double), s->N, fp);
    fwrite(s->d, sizeof(double), s->N, fp);
    fclose(fp);
}

static Sys *load_cfg(const char *fn) {
    FILE *fp = fopen(fn, "rb");
    if (!fp) { fprintf(stderr, "Cannot read %s\n", fn); exit(1); }
    int N; double L, g;
    if (fread(&N, sizeof(int), 1, fp) != 1 || fread(&L, sizeof(double), 1, fp) != 1 || fread(&g, sizeof(double), 1, fp) != 1) {
        fprintf(stderr, "Corrupt cfg %s\n", fn); exit(1);
    }
    Sys *s = create_sys(N, N/(L*L), 1);
    s->strain = g;
    if (fread(s->x, sizeof(double), N, fp) != (size_t)N ||
        fread(s->y, sizeof(double), N, fp) != (size_t)N ||
        fread(s->d, sizeof(double), N, fp) != (size_t)N) {
        fprintf(stderr, "Truncated cfg %s\n", fn); exit(1);
    }
    fclose(fp);
    return s;
}

int main(int argc, char **argv) {
    init_model();
    const char *mode = "prep";
    int N = 1000, sweeps = 5000, dump_interval = 100;
    double Tp = 0.045, T = 0.0, gdot = 1e-4, dt = 0.005, gmax = 0.20, dgam = 2e-4, ftol = 1e-7;
    uint64_t seed = 1;
    const char *in_fn = NULL, *out_fn = NULL, *curve_fn = NULL, *snap_fn = NULL;
    double g_dump = 0.14;

    for (int i = 1; i < argc; i++) {
        if (strncmp(argv[i], "mode=", 5) == 0) mode = argv[i]+5;
        else if (strncmp(argv[i], "N=", 2) == 0) N = atoi(argv[i]+2);
        else if (strncmp(argv[i], "Tp=", 3) == 0) Tp = atof(argv[i]+3);
        else if (strncmp(argv[i], "T=", 2) == 0) T = atof(argv[i]+2);
        else if (strncmp(argv[i], "gdot=", 5) == 0) gdot = atof(argv[i]+5);
        else if (strncmp(argv[i], "dt=", 3) == 0) dt = atof(argv[i]+3);
        else if (strncmp(argv[i], "gmax=", 5) == 0) gmax = atof(argv[i]+5);
        else if (strncmp(argv[i], "dgam=", 5) == 0) dgam = atof(argv[i]+5);
        else if (strncmp(argv[i], "ftol=", 5) == 0) ftol = atof(argv[i]+5);
        else if (strncmp(argv[i], "sweeps=", 7) == 0) sweeps = atoi(argv[i]+7);
        else if (strncmp(argv[i], "seed=", 5) == 0) seed = strtoull(argv[i]+5, NULL, 10);
        else if (strncmp(argv[i], "in=", 3) == 0) in_fn = argv[i]+3;
        else if (strncmp(argv[i], "out=", 4) == 0) out_fn = argv[i]+4;
        else if (strncmp(argv[i], "curve=", 6) == 0) curve_fn = argv[i]+6;
        else if (strncmp(argv[i], "snap=", 5) == 0) snap_fn = argv[i]+5;
        else if (strncmp(argv[i], "g_dump=", 7) == 0) g_dump = atof(argv[i]+7);
        else if (strncmp(argv[i], "dump_int=", 9) == 0) dump_interval = atoi(argv[i]+9);
    }

    clock_t t0 = clock();
    if (strcmp(mode, "check_grad") == 0) {
        Sys *s = create_sys(256, 1.0, seed);
        soft_relax(s, 300);
        double sig_tmp; fire_minimize(s, 1e-4, 300, &sig_tmp);
        s->strain = 0.17;
        build_verlet(s);
        double sig, p; double U0 = forces_verlet(s, &sig, &p);
        double eps = 1e-6, max_f_err = 0.0;
        for (int i = 0; i < 20; i++) {
            double ox = s->x[i], oy = s->y[i];
            s->x[i] = ox + eps; double Up = forces_verlet(s, NULL, NULL);
            s->x[i] = ox - eps; double Um = forces_verlet(s, NULL, NULL);
            s->x[i] = ox;
            double fnum = -(Up - Um) / (2.0 * eps);
            // restore fx,fy
            forces_verlet(s, &sig, &p);
            double err = fabs(fnum - s->fx[i]) / (1.0 + fabs(s->fx[i]));
            if (err > max_f_err) max_f_err = err;
            s->y[i] = oy + eps; Up = forces_verlet(s, NULL, NULL);
            s->y[i] = oy - eps; Um = forces_verlet(s, NULL, NULL);
            s->y[i] = oy;
            forces_verlet(s, &sig, &p);
            fnum = -(Up - Um) / (2.0 * eps);
            err = fabs(fnum - s->fy[i]) / (1.0 + fabs(s->fy[i]));
            if (err > max_f_err) max_f_err = err;
        }
        // Check affine strain derivative dU/dg / V == sig
        double dg = 1e-6;
        double *sx = malloc(s->N*sizeof(double)); memcpy(sx, s->x, s->N*sizeof(double));
        double sg = s->strain;
        for (int i = 0; i < s->N; i++) s->x[i] = sx[i] + dg * s->y[i];
        s->strain = sg + dg; build_verlet(s); double Ugp = forces_verlet(s, NULL, NULL);
        for (int i = 0; i < s->N; i++) s->x[i] = sx[i] - dg * s->y[i];
        s->strain = sg - dg; build_verlet(s); double Ugm = forces_verlet(s, NULL, NULL);
        double sig_fd = (Ugp - Ugm) / (2.0 * dg * s->L * s->L);
        printf("CHECK_GRAD max_rel_f_err=%.3e sig_vir=%.10f sig_fd=%.10f sig_err=%.3e U=%.6f\n",
               max_f_err, sig, sig_fd, fabs(sig - sig_fd), U0/s->N);
        free(sx); free_sys(s);
    } else if (strcmp(mode, "prep") == 0) {
        Sys *s = create_sys(N, 1.0, seed);
        soft_relax(s, 300);
        // Anneal gently down to Tp in 3 quick stages
        double at, asw;
        swap_mc(s, 0.30, sweeps / 10, &at, &asw);
        swap_mc(s, 0.12, sweeps / 5, &at, &asw);
        swap_mc(s, Tp, sweeps, &at, &asw);
        double psi6_g, psi6_l; hexatic_psi6(s, &psi6_g, &psi6_l);
        double sig = 0.0;
        double U_eq = forces_verlet(s, &sig, NULL) / N;
        double U_is = fire_minimize(s, 1e-8, 50000, &sig) / N;
        if (out_fn) save_cfg(s, out_fn);
        double el = (double)(clock() - t0) / CLOCKS_PER_SEC;
        printf("PREP N=%d L=%.3f Tp=%.4f sweeps=%d seed=%llu acc_t=%.3f acc_sw=%.3f psi6_g=%.4f psi6_l=%.4f U_eq=%.5f U_is=%.5f sig0=%.5f elapsed=%.2fs\n",
               N, s->L, Tp, sweeps, (unsigned long long)seed, at, asw, psi6_g, psi6_l, U_eq, U_is, sig, el);
        free_sys(s);
    } else if (strcmp(mode, "aqs") == 0) {
        Sys *s = load_cfg(in_fn);
        double sig0; fire_minimize(s, ftol, 50000, &sig0);
        memcpy(s->x0, s->x, s->N*sizeof(double));
        memcpy(s->y0, s->y, s->N*sizeof(double));
        s->strain0 = s->strain;
        int nsteps = (int)round(gmax / dgam);
        FILE *cf = curve_fn ? fopen(curve_fn, "w") : NULL;
        if (cf) fprintf(cf, "# gamma sig U\n");
        double pk_s = -1e9, pk_g = 0.0, mn_s = 1e9, mn_g = 0.0;
        double max_drop = 0.0, drop_g = 0.0, prev_s = sig0;
        double *d2 = malloc(s->N * sizeof(double));
        double *px = malloc(s->N * sizeof(double)), *py = malloc(s->N * sizeof(double));
        double *bx = malloc(s->N * sizeof(double)), *by = malloc(s->N * sizeof(double));
        double *ax = malloc(s->N * sizeof(double)), *ay = malloc(s->N * sizeof(double));
        double pg = s->strain, bg = 0, ag = 0;
        memcpy(px, s->x, s->N*sizeof(double)); memcpy(py, s->y, s->N*sizeof(double));
        for (int st = 1; st <= nsteps; st++) {
            double old_g = s->strain;
            s->strain += dgam;
            for (int i = 0; i < s->N; i++) {
                s->x[i] += dgam * s->y[i];
                wrap_pos(&s->x[i], &s->y[i], s->L, s->strain);
            }
            if (need_rebuild(s)) build_verlet(s);
            double sig; double U = fire_minimize(s, ftol, 50000, &sig) / s->N;
            if (cf) fprintf(cf, "%.6f %.8f %.8f\n", s->strain, sig, U);
            if (sig > pk_s) { pk_s = sig; pk_g = s->strain; mn_s = sig; mn_g = s->strain; }
            else if (sig < mn_s) { mn_s = sig; mn_g = s->strain; }
            if (prev_s - sig > max_drop) {
                max_drop = prev_s - sig; drop_g = s->strain;
                memcpy(bx, px, s->N*sizeof(double)); memcpy(by, py, s->N*sizeof(double)); bg = pg;
                memcpy(ax, s->x, s->N*sizeof(double)); memcpy(ay, s->y, s->N*sizeof(double)); ag = s->strain;
            }
            prev_s = sig; pg = s->strain;
            memcpy(px, s->x, s->N*sizeof(double)); memcpy(py, s->y, s->N*sizeof(double));
            (void)old_g;
        }
        if (cf) fclose(cf);
        // D2min over total [0, g_post] and over peak single drop [bg, ag]
        double pr_tot, xi_tot, pr_drp, xi_drp;
        compute_d2min(s, s->x0, s->y0, s->strain0, d2, &pr_tot, &xi_tot);
        // Swap state to post-drop for drop D2min
        double save_g = s->strain; s->strain = ag;
        memcpy(s->x, ax, s->N*sizeof(double)); memcpy(s->y, ay, s->N*sizeof(double));
        compute_d2min(s, bx, by, bg, d2, &pr_drp, &xi_drp);
        if (snap_fn) {
            FILE *sf = fopen(snap_fn, "w");
            for (int i = 0; i < s->N; i++) fprintf(sf, "%.4f %.4f %.5f\n", bx[i], by[i], d2[i]);
            fclose(sf);
        }
        double el = (double)(clock() - t0) / CLOCKS_PER_SEC;
        printf("AQS N=%d L=%.3f dgam=%.5f spk=%.5f gpk=%.5f smin=%.5f dsig=%.5f max_step_drop=%.5f drop_g=%.5f pr_drp=%.5f xi_drp=%.3f pr_tot=%.5f xi_tot=%.3f elapsed=%.2fs\n",
               s->N, s->L, dgam, pk_s, pk_g, mn_s, pk_s - mn_s, max_drop, drop_g, pr_drp, xi_drp, pr_tot, xi_tot, el);
        (void)save_g;
        free(d2); free(px); free(py); free(bx); free(by); free(ax); free(ay); free_sys(s);
    } else if (strcmp(mode, "dyn") == 0) {
        rng_seed(seed);
        Sys *s = load_cfg(in_fn);
        double sig0; fire_minimize(s, 1e-8, 50000, &sig0);
        // Brief thermal equilibration at T (zero shear) so velocities/vibrations match T
        double noise_amp = sqrt(2.0 * T * dt);
        int eq_steps = (T > 0.0) ? (int)(50.0 / dt) : 0;
        build_verlet(s);
        for (int st = 0; st < eq_steps; st++) {
            forces_verlet(s, NULL, NULL);
            for (int i = 0; i < s->N; i++) {
                s->x[i] += s->fx[i] * dt + noise_amp * rng_n();
                s->y[i] += s->fy[i] * dt + noise_amp * rng_n();
                wrap_pos(&s->x[i], &s->y[i], s->L, s->strain);
            }
            if ((st % 10) == 9 && need_rebuild(s)) build_verlet(s);
        }
        memcpy(s->x0, s->x, s->N*sizeof(double));
        memcpy(s->y0, s->y, s->N*sizeof(double));
        s->strain0 = s->strain;

        long nsteps = (long)round(gmax / (gdot * dt));
        long sample_every = nsteps / 400; if (sample_every < 1) sample_every = 1;
        FILE *cf = curve_fn ? fopen(curve_fn, "w") : NULL;
        if (cf) fprintf(cf, "# gamma sig U\n");
        double *d2 = malloc(s->N * sizeof(double));
        double *px_pk = malloc(s->N * sizeof(double)), *py_pk = malloc(s->N * sizeof(double));
        double *px_mn = malloc(s->N * sizeof(double)), *py_mn = malloc(s->N * sizeof(double));
        double pg_pk = 0.0, pg_mn = 0.0;
        double pk_s = -1e9, pk_g = 0.0, mn_s = 1e9, mn_g = 0.0;
        double sum_sig = 0.0, sum_U = 0.0; int cnt_s = 0;
        int dumped = 0;
        double pr_dump = 0.0, xi_dump = 0.0;
        double pr_tot = 0.0, xi_tot = 0.0, pr_drop = 0.0, xi_drop = 0.0;
        double sig_win[2000], gam_win[2000]; int nwin = 0;
        double sig_at_end = 0.0, U_eq0 = 0.0;
        double sig_init_check; U_eq0 = forces_verlet(s, &sig_init_check, NULL) / s->N;

        for (long st = 1; st <= nsteps; st++) {
            if (need_rebuild(s)) build_verlet(s);
            double sig; double U = forces_verlet(s, &sig, NULL) / s->N;
            double dg = gdot * dt;
            s->strain += dg;
            for (int i = 0; i < s->N; i++) {
                double dx = (gdot * s->y[i] + s->fx[i]) * dt;
                double dy = s->fy[i] * dt;
                if (T > 0.0) { dx += noise_amp * rng_n(); dy += noise_amp * rng_n(); }
                if (!isfinite(dx) || !isfinite(dy) || fabs(dx) > 0.5*s->L || fabs(dy) > 0.5*s->L) {
                    fprintf(stderr, "INSTAB st=%ld i=%d T=%.2e dt=%.4f dx=%.3e dy=%.3e f=(%.2e,%.2e)\n", st, i, T, dt, dx, dy, s->fx[i], s->fy[i]);
                    exit(2);
                }
                s->x[i] += dx; s->y[i] += dy;
                wrap_pos(&s->x[i], &s->y[i], s->L, s->strain);
            }
            sum_sig += sig; sum_U += U; cnt_s++;
            if (st % sample_every == 0 || st == nsteps) {
                double ms = sum_sig / cnt_s, mU = sum_U / cnt_s;
                sum_sig = 0.0; sum_U = 0.0; cnt_s = 0;
                if (cf) fprintf(cf, "%.6f %.8f %.8f\n", s->strain, ms, mU);
                if (nwin < 2000) { sig_win[nwin] = ms; gam_win[nwin] = s->strain; nwin++; }
                sig_at_end = ms;
                if (ms > pk_s && s->strain < 0.90 * gmax) {
                    pk_s = ms; pk_g = s->strain; mn_s = ms; mn_g = s->strain;
                    memcpy(px_pk, s->x, s->N*sizeof(double)); memcpy(py_pk, s->y, s->N*sizeof(double)); pg_pk = s->strain;
                    memcpy(px_mn, s->x, s->N*sizeof(double)); memcpy(py_mn, s->y, s->N*sizeof(double)); pg_mn = s->strain;
                } else if (ms < mn_s) {
                    mn_s = ms; mn_g = s->strain;
                    memcpy(px_mn, s->x, s->N*sizeof(double)); memcpy(py_mn, s->y, s->N*sizeof(double)); pg_mn = s->strain;
                }
            }
            if (!dumped && s->strain >= g_dump) {
                compute_d2min(s, s->x0, s->y0, s->strain0, d2, &pr_dump, &xi_dump);
                if (snap_fn) {
                    FILE *sf = fopen(snap_fn, "w");
                    for (int i = 0; i < s->N; i++) fprintf(sf, "%.4f %.4f %.5f\n", s->x0[i], s->y0[i], d2[i]);
                    fclose(sf);
                }
                dumped = 1;
            }
        }
        if (cf) fclose(cf);
        // Compute 10%-90% drop width from sampled curve (stopping at first major trough rebound)
        int ipk = 0; for (int k = 1; k < nwin; k++) if (gam_win[k] < 0.90*gmax && sig_win[k] > sig_win[ipk]) ipk = k;
        int imn = ipk; double rmin = sig_win[ipk];
        for (int k = ipk+1; k < nwin; k++) {
            if (sig_win[k] < rmin) { rmin = sig_win[k]; imn = k; }
            if ((sig_win[ipk] - rmin) > 0.05 && (sig_win[k] - rmin) > 0.025) break;
        }
        double dsig = sig_win[ipk] - sig_win[imn];
        double s10 = sig_win[ipk] - 0.1*dsig, s90 = sig_win[ipk] - 0.9*dsig;
        double g10 = gam_win[ipk], g90 = gam_win[imn]; int f10=0, f90=0;
        for (int k = ipk; k < imn; k++) {
            if (!f10 && sig_win[k+1] <= s10 && sig_win[k] > sig_win[k+1]) { g10 = gam_win[k] + (sig_win[k]-s10)/(sig_win[k]-sig_win[k+1])*(gam_win[k+1]-gam_win[k]); f10=1; }
            if (!f90 && sig_win[k+1] <= s90 && sig_win[k] > sig_win[k+1]) { g90 = gam_win[k] + (sig_win[k]-s90)/(sig_win[k]-sig_win[k+1])*(gam_win[k+1]-gam_win[k]); f90=1; }
        }
        compute_d2min(s, s->x0, s->y0, s->strain0, d2, &pr_tot, &xi_tot);
        // Compute D2min strictly across [pk_g, mn_g]
        s->strain = pg_mn; memcpy(s->x, px_mn, s->N*sizeof(double)); memcpy(s->y, py_mn, s->N*sizeof(double));
        compute_d2min(s, px_pk, py_pk, pg_pk, d2, &pr_drop, &xi_drop);
        double el = (double)(clock() - t0) / CLOCKS_PER_SEC;
        printf("DYN N=%d L=%.3f T=%.3e gdot=%.3e dt=%.4f seed=%llu U0=%.5f spk=%.5f gpk=%.5f smin=%.5f dsig=%.5f dgam1090=%.5f tau=%.2f pr_drop=%.5f xi_drop=%.3f pr_dump=%.5f xi_dump=%.3f pr_tot=%.5f xi_tot=%.3f sig_end=%.5f rebuilds=%d elapsed=%.2fs\n",
               s->N, s->L, T, gdot, dt, (unsigned long long)seed, U_eq0, sig_win[ipk], gam_win[ipk], sig_win[imn], dsig, g90-g10, (g90-g10)/gdot, pr_drop, xi_drop, pr_dump, xi_dump, pr_tot, xi_tot, sig_at_end, s->n_rebuilds, el);
        (void)dump_interval; (void)pg_pk; (void)mn_g;
        free(d2); free(px_pk); free(py_pk); free(px_mn); free(py_mn); free_sys(s);
    }
    return 0;
}
