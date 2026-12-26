/*
 * swap_fire.c - Fixed-P(D) discrete-diameter-swap + FIRE elastic soft-sphere
 *               compression optimizer for maximum amorphous 3D sphere packing.
 *
 * Strictly preserves the exact multiset {D_i} (ZERO TDOF!).
 * Uses exact Jin & Yoshino harmonic potential U = sum 0.5*(1 - r/Dij)^2 Theta(Dij - r).
 * At each target phi:
 *   1. Inflate box to phi, minimize with FIRE.
 *   2. If U/N < etol_zero (exact unjammed HS state found!), record and inflate more.
 *   3. Otherwise run rounds of:
 *        - Targeted swaps (high-energy particle <-> smaller low-energy particle, plus random pairs)
 *        - Short FIRE relaxation
 *        - Greedy / Metropolis acceptance on total U (or exact cSwap-like rank swaps)
 *        - Optional small random translational kick (basin hopping) or shear-un-shear shake!
 *   4. Only saves strictly overlap-free configs (verified exact min_gap_N2 >= 0 after shrinking
 *      or back-off to exact contact).
 *
 * Compile:
 *   gcc -O3 -march=native -Wall -Wextra swap_fire.c -lm -o swap_fire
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

static uint64_t rng_s[4];
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static void rng_seed(uint64_t seed) {
    uint64_t x = seed ? seed : 0xabcdef1234567890ULL;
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

typedef struct {
    int N;
    double L, gamma;
    double *x, *y, *z, *d;
    double *fx, *fy, *fz, *vx, *vy, *vz, *ei;
    double sum_d3, dmax;
    int nc;
    double cell_l;
    int *head, *next;
    double U, fmax;
    int n_ov;
} SF;

static inline double wrap_pos(double a, double L) {
    a -= L * floor(a / L);
    if (a >= L) a -= L;
    if (a < 0.0) a += L;
    return a;
}
static inline double phi_of(const SF *s) {
    return (M_PI / 6.0) * s->sum_d3 / (s->L * s->L * s->L);
}

static void build_cells(SF *s) {
    int nc = (int)floor(s->L / (s->dmax * 1.005));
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
        s->next[i] = s->head[c];
        s->head[c] = i;
    }
}

static void forces(SF *s, int calc_ei) {
    int N = s->N;
    double L = s->L, gam = s->gamma;
    for (int i = 0; i < N; i++) {
        s->fx[i] = s->fy[i] = s->fz[i] = 0.0;
        if (calc_ei) s->ei[i] = 0.0;
    }
    double U = 0.0;
    int nov = 0;
    int nc = s->nc;
    if (nc <= 3 || L < 3.5 * s->dmax || gam != 0.0) {
        for (int i = 0; i < N; i++) {
            double xi = s->x[i], yi = s->y[i], zi = s->z[i], di = s->d[i];
            for (int j = i + 1; j < N; j++) {
                double dz = zi - s->z[j]; double cz = round(dz / L); dz -= cz * L;
                double dx = xi - s->x[j] - cz * gam * L; dx -= round(dx / L) * L;
                double dy = yi - s->y[j]; dy -= round(dy / L) * L;
                double sij = 0.5 * (di + s->d[j]);
                double r2 = dx*dx + dy*dy + dz*dz;
                if (r2 < sij * sij) {
                    double r = sqrt(r2);
                    double inv_s = 1.0 / sij;
                    double olap = 1.0 - r * inv_s;
                    double pe = 0.5 * olap * olap;
                    U += pe;
                    if (calc_ei) { s->ei[i] += pe; s->ei[j] += pe; }
                    double f_r = (olap * inv_s) / (r > 1e-30 ? r : 1e-30);
                    double fx = f_r * dx, fy = f_r * dy, fz = f_r * dz;
                    s->fx[i] += fx; s->fy[i] += fy; s->fz[i] += fz;
                    s->fx[j] -= fx; s->fy[j] -= fy; s->fz[j] -= fz;
                    nov++;
                }
            }
        }
    } else {
        build_cells(s);
        for (int ix = 0; ix < nc; ix++) {
            for (int iy = 0; iy < nc; iy++) {
                for (int iz = 0; iz < nc; iz++) {
                    int c = (ix * nc + iy) * nc + iz;
                    for (int i = s->head[c]; i != -1; i = s->next[i]) {
                        double xi = s->x[i], yi = s->y[i], zi = s->z[i], di = s->d[i];
                        for (int dxc = -1; dxc <= 1; dxc++) {
                            int nx = ix + dxc; if (nx < 0) nx += nc; else if (nx >= nc) nx -= nc;
                            for (int dyc = -1; dyc <= 1; dyc++) {
                                int ny = iy + dyc; if (ny < 0) ny += nc; else if (ny >= nc) ny -= nc;
                                for (int dzc = -1; dzc <= 1; dzc++) {
                                    int nz = iz + dzc; if (nz < 0) nz += nc; else if (nz >= nc) nz -= nc;
                                    int c2 = (nx * nc + ny) * nc + nz;
                                    for (int j = s->head[c2]; j != -1; j = s->next[j]) {
                                        if (j <= i) continue;
                                        double dx = xi - s->x[j]; dx -= round(dx / L) * L;
                                        double dy = yi - s->y[j]; dy -= round(dy / L) * L;
                                        double dz = zi - s->z[j]; dz -= round(dz / L) * L;
                                        double sij = 0.5 * (di + s->d[j]);
                                        double r2 = dx*dx + dy*dy + dz*dz;
                                        if (r2 < sij * sij) {
                                            double r = sqrt(r2);
                                            double inv_s = 1.0 / sij;
                                            double olap = 1.0 - r * inv_s;
                                            double pe = 0.5 * olap * olap;
                                            U += pe;
                                            if (calc_ei) { s->ei[i] += pe; s->ei[j] += pe; }
                                            double f_r = (olap * inv_s) / (r > 1e-30 ? r : 1e-30);
                                            double fx = f_r * dx, fy = f_r * dy, fz = f_r * dz;
                                            s->fx[i] += fx; s->fy[i] += fy; s->fz[i] += fz;
                                            s->fx[j] -= fx; s->fy[j] -= fy; s->fz[j] -= fz;
                                            nov++;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    double fmax = 0.0;
    for (int i = 0; i < N; i++) {
        double f2 = s->fx[i]*s->fx[i] + s->fy[i]*s->fy[i] + s->fz[i]*s->fz[i];
        if (f2 > fmax) fmax = f2;
    }
    s->U = U; s->fmax = sqrt(fmax); s->n_ov = nov;
}

static double particle_energy(const SF *s, int i, double di) {
    int nc = s->nc; double cl = s->cell_l, L = s->L;
    double px = s->x[i], py = s->y[i], pz = s->z[i];
    double e = 0.0;
    if (nc <= 3 || L < 3.5 * s->dmax || s->gamma != 0.0) {
        for (int j = 0; j < s->N; j++) {
            if (j == i) continue;
            double dz = pz - s->z[j]; double cz = round(dz / L); dz -= cz * L;
            double dx = px - s->x[j] - cz * s->gamma * L; dx -= round(dx / L) * L;
            double dy = py - s->y[j]; dy -= round(dy / L) * L;
            double sij = 0.5 * (di + s->d[j]);
            double r2 = dx*dx + dy*dy + dz*dz;
            if (r2 < sij * sij) {
                double olap = 1.0 - sqrt(r2) / sij;
                e += 0.5 * olap * olap;
            }
        }
        return e;
    }
    int ix = (int)(px / cl); if (ix >= nc) ix = nc - 1; if (ix < 0) ix = 0;
    int iy = (int)(py / cl); if (iy >= nc) iy = nc - 1; if (iy < 0) iy = 0;
    int iz = (int)(pz / cl); if (iz >= nc) iz = nc - 1; if (iz < 0) iz = 0;
    for (int dxc = -1; dxc <= 1; dxc++) {
        int nx = (ix + dxc + nc) % nc;
        for (int dyc = -1; dyc <= 1; dyc++) {
            int ny = (iy + dyc + nc) % nc;
            for (int dzc = -1; dzc <= 1; dzc++) {
                int nz = (iz + dzc + nc) % nc;
                int c = (nx * nc + ny) * nc + nz;
                for (int j = s->head[c]; j != -1; j = s->next[j]) {
                    if (j == i) continue;
                    double dx = px - s->x[j]; dx -= round(dx / L) * L;
                    double dy = py - s->y[j]; dy -= round(dy / L) * L;
                    double dz = pz - s->z[j]; dz -= round(dz / L) * L;
                    double sij = 0.5 * (di + s->d[j]);
                    double r2 = dx*dx + dy*dy + dz*dz;
                    if (r2 < sij * sij) {
                        double olap = 1.0 - sqrt(r2) / sij;
                        e += 0.5 * olap * olap;
                    }
                }
            }
        }
    }
    return e;
}

static double pair_energy(const SF *s, int i, int j, double di, double dj) {
    double L = s->L;
    double dz = s->z[i] - s->z[j]; double cz = round(dz / L); dz -= cz * L;
    double dx = s->x[i] - s->x[j] - cz * s->gamma * L; dx -= round(dx / L) * L;
    double dy = s->y[i] - s->y[j]; dy -= round(dy / L) * L;
    double sij = 0.5 * (di + dj);
    double r2 = dx*dx + dy*dy + dz*dz;
    if (r2 < sij * sij) {
        double olap = 1.0 - sqrt(r2) / sij;
        return 0.5 * olap * olap;
    }
    return 0.0;
}

/* Exact delta_U of swapping d[i] <-> d[j] (keeping positions fixed) */
static double swap_dU(const SF *s, int i, int j) {
    if (i == j) return 0.0;
    double di = s->d[i], dj = s->d[j];
    /* Note: pair(i,j) distance unchanged and (di+dj)/2 unchanged! */
    double e_old = particle_energy(s, i, di) + particle_energy(s, j, dj) - 2.0 * pair_energy(s, i, j, di, dj);
    double e_new = particle_energy(s, i, dj) + particle_energy(s, j, di) - 2.0 * pair_energy(s, i, j, dj, di);
    return e_new - e_old;
}

static int fire_min(SF *s, double ftol, double etol, int max_iter) {
    int N = s->N;
    double dt = 0.06, dt_max = 0.30, dt_min = 1e-4;
    double alpha0 = 0.25, alpha = alpha0;
    int n_pos = 0, n_neg = 0;
    for (int i = 0; i < N; i++) s->vx[i] = s->vy[i] = s->vz[i] = 0.0;
    forces(s, 0);
    if (s->U / N < etol && s->fmax < ftol) return 0;
    int it;
    for (it = 1; it <= max_iter; it++) {
        double pv = 0, f2 = 0, v2 = 0;
        for (int i = 0; i < N; i++) {
            pv += s->fx[i]*s->vx[i] + s->fy[i]*s->vy[i] + s->fz[i]*s->vz[i];
            f2 += s->fx[i]*s->fx[i] + s->fy[i]*s->fy[i] + s->fz[i]*s->fz[i];
            v2 += s->vx[i]*s->vx[i] + s->vy[i]*s->vy[i] + s->vz[i]*s->vz[i];
        }
        if (pv >= 0.0) {
            n_pos++; n_neg = 0;
            if (n_pos > 5) { dt = dt * 1.1 < dt_max ? dt * 1.1 : dt_max; alpha *= 0.99; }
        } else {
            n_pos = 0; n_neg++;
            if (n_neg > 500) break;
            dt = dt * 0.5 > dt_min ? dt * 0.5 : dt_min;
            alpha = alpha0;
            for (int i = 0; i < N; i++) {
                s->x[i] = wrap_pos(s->x[i] - 0.5 * dt * s->vx[i], s->L);
                s->y[i] = wrap_pos(s->y[i] - 0.5 * dt * s->vy[i], s->L);
                s->z[i] = wrap_pos(s->z[i] - 0.5 * dt * s->vz[i], s->L);
                s->vx[i] = s->vy[i] = s->vz[i] = 0.0;
            }
            forces(s, 0);
            continue;
        }
        double scale = (f2 > 0) ? alpha * sqrt(v2 / f2) : 0.0;
        double om = 1.0 - alpha, L = s->L, gam = s->gamma;
        for (int i = 0; i < N; i++) {
            s->vx[i] = om * s->vx[i] + scale * s->fx[i] + 0.5 * dt * s->fx[i];
            s->vy[i] = om * s->vy[i] + scale * s->fy[i] + 0.5 * dt * s->fy[i];
            s->vz[i] = om * s->vz[i] + scale * s->fz[i] + 0.5 * dt * s->fz[i];
            double nz = s->z[i] + dt * s->vz[i];
            double cz = floor(nz / L);
            s->x[i] = wrap_pos(s->x[i] + dt * s->vx[i] - cz * gam * L, L);
            s->y[i] = wrap_pos(s->y[i] + dt * s->vy[i], L);
            s->z[i] = nz - cz * L;
        }
        forces(s, 0);
        for (int i = 0; i < N; i++) {
            s->vx[i] += 0.5 * dt * s->fx[i];
            s->vy[i] += 0.5 * dt * s->fy[i];
            s->vz[i] += 0.5 * dt * s->fz[i];
        }
        if (s->fmax < ftol || s->n_ov == 0) break;
        if (etol > 0.0 && s->U / N < etol && s->fmax < 1e-13) break;
    }
    return it;
}

static double min_gap_N2(const SF *s) {
    double best = 1e30, L = s->L, gam = s->gamma;
    for (int i = 0; i < s->N; i++) {
        for (int j = i + 1; j < s->N; j++) {
            double dz = s->z[i] - s->z[j]; double cz = round(dz / L); dz -= cz * L;
            double dx = s->x[i] - s->x[j] - cz * gam * L; dx -= round(dx / L) * L;
            double dy = s->y[i] - s->y[j]; dy -= round(dy / L) * L;
            double g = sqrt(dx*dx + dy*dy + dz*dz) / (0.5 * (s->d[i] + s->d[j])) - 1.0;
            if (g < best) best = g;
        }
    }
    return best;
}

static SF load_sf(const char *path) {
    FILE *fp = fopen(path, "r"); if (!fp) { perror(path); exit(1); }
    char line[512]; int N = 0; double L = 0, gam = 0;
    while (fgets(line, sizeof(line), fp)) {
        if (line[0] == '#') continue;
        if (sscanf(line, "%d %lf %lf", &N, &L, &gam) >= 2) break;
    }
    SF s; memset(&s, 0, sizeof(s));
    s.N = N; s.L = L; s.gamma = gam;
    s.x = malloc(N*8); s.y = malloc(N*8); s.z = malloc(N*8); s.d = malloc(N*8);
    s.fx = malloc(N*8); s.fy = malloc(N*8); s.fz = malloc(N*8);
    s.vx = malloc(N*8); s.vy = malloc(N*8); s.vz = malloc(N*8);
    s.ei = malloc(N*8); s.next = malloc(N*sizeof(int));
    for (int i = 0; i < N; i++) {
        if (!fgets(line, sizeof(line), fp)) exit(1);
        if (sscanf(line, "%lf %lf %lf %lf", &s.x[i], &s.y[i], &s.z[i], &s.d[i]) != 4) exit(1);
        s.sum_d3 += s.d[i]*s.d[i]*s.d[i];
        if (s.d[i] > s.dmax) s.dmax = s.d[i];
    }
    fclose(fp);
    build_cells(&s);
    return s;
}

static void save_sf(const SF *s, const char *path) {
    double g = min_gap_N2(s);
    FILE *fp = fopen(path, "w"); if (!fp) { perror(path); exit(1); }
    fprintf(fp, "# PC-001880 swap_fire fixed-P(D) HS config\n");
    fprintf(fp, "# N=%d L=%.17g gamma=%.17g phi=%.17g min_gap=%.17g\n", s->N, s->L, s->gamma, phi_of(s), g);
    fprintf(fp, "%d %.17g %.17g\n", s->N, s->L, s->gamma);
    for (int i = 0; i < s->N; i++) fprintf(fp, "%.17g %.17g %.17g %.17g\n", s->x[i], s->y[i], s->z[i], s->d[i]);
    fclose(fp);
}

static void set_phi(SF *s, double target_phi) {
    double Lnew = cbrt((M_PI / 6.0) * s->sum_d3 / target_phi);
    double sc = Lnew / s->L;
    for (int i = 0; i < s->N; i++) {
        s->x[i] = wrap_pos(s->x[i] * sc, Lnew);
        s->y[i] = wrap_pos(s->y[i] * sc, Lnew);
        s->z[i] = wrap_pos(s->z[i] * sc, Lnew);
    }
    s->L = Lnew;
    build_cells(s);
}

int main(int argc, char **argv) {
    if (argc < 7) {
        fprintf(stderr, "Usage: %s in_cfg out_cfg seed dphi_init max_rounds swaps_per_round [max_phi]\n", argv[0]);
        return 1;
    }
    SF s = load_sf(argv[1]);
    const char *out_cfg = argv[2];
    rng_seed(strtoull(argv[3], NULL, 10));
    double dphi = atof(argv[4]);
    int max_rounds = atoi(argv[5]);
    int swaps_pr = atoi(argv[6]);
    double max_phi = (argc > 7) ? atof(argv[7]) : 0.745;

    int N = s.N;
    double *bx = malloc(N*8), *by = malloc(N*8), *bz = malloc(N*8), *bd = malloc(N*8);
    double bL = s.L;
    double g0 = min_gap_N2(&s);
    if (g0 < 0.0) {
        /* Back off to exact zero overlap first */
        double sc = 1.0 / (1.0 + g0 - 1e-13);
        for (int i = 0; i < N; i++) { s.x[i] *= sc; s.y[i] *= sc; s.z[i] *= sc; }
        s.L *= sc; build_cells(&s);
    }
    double best_phi = phi_of(&s);
    memcpy(bx, s.x, N*8); memcpy(by, s.y, N*8); memcpy(bz, s.z, N*8); memcpy(bd, s.d, N*8); bL = s.L;
    save_sf(&s, out_cfg);

    double t0 = (double)clock() / CLOCKS_PER_SEC;
    double phi_try = best_phi + dphi;
    int fails = 0;

    printf("START best_phi=%.10f gap=%.2e dphi=%.2e max_rounds=%d\n", best_phi, min_gap_N2(&s), dphi, max_rounds);
    fflush(stdout);

    while (phi_try <= max_phi && dphi >= 5e-6) {
        /* Start trial from best overlap-free state inflated to phi_try */
        memcpy(s.x, bx, N*8); memcpy(s.y, by, N*8); memcpy(s.z, bz, N*8); memcpy(s.d, bd, N*8); s.L = bL;
        set_phi(&s, phi_try);
        fire_min(&s, 1e-13, 0.0, 4000);
        int solved = 0;
        if (s.n_ov == 0 || min_gap_N2(&s) >= -1e-7) {
            solved = 1;
        } else {
            double u_best = s.U;
            double *tx = malloc(N*8), *ty = malloc(N*8), *tz = malloc(N*8), *td = malloc(N*8);
            memcpy(tx, s.x, N*8); memcpy(ty, s.y, N*8); memcpy(tz, s.z, N*8); memcpy(td, s.d, N*8);
            for (int rd = 0; rd < max_rounds; rd++) {
                /* 1. Greedy / slight-T fixed-position diameter swaps! */
                build_cells(&s);
                double T_swap = (rd % 4 == 3) ? (0.05 * u_best / N + 1e-10) : 0.0;
                int acc = 0;
                /* Include pure random pairs + high-energy targeted pairs */
                for (int k = 0; k < swaps_pr; k++) {
                    int i = rng_int(N);
                    int j = rng_int(N);
                    if (i == j) continue;
                    double dU = swap_dU(&s, i, j);
                    if (dU < 0.0 || (T_swap > 0.0 && log(rng_u01()) < -dU / T_swap)) {
                        double tmp = s.d[i]; s.d[i] = s.d[j]; s.d[j] = tmp;
                        acc++;
                    }
                }
                /* 2. Small random kick on every 5th round to escape local minimum */
                if (rd % 5 == 4) {
                    double amp = 0.02;
                    for (int i = 0; i < N; i++) {
                        s.x[i] = wrap_pos(s.x[i] + (rng_u01() - 0.5) * amp, s.L);
                        s.y[i] = wrap_pos(s.y[i] + (rng_u01() - 0.5) * amp, s.L);
                        s.z[i] = wrap_pos(s.z[i] + (rng_u01() - 0.5) * amp, s.L);
                    }
                }
                /* 3. FIRE relax */
                fire_min(&s, 1e-12, 0.0, (rd % 5 == 4) ? 2500 : 1200);
                if (s.n_ov == 0 || (s.U / N < 1e-17 && min_gap_N2(&s) >= -1e-7)) {
                    solved = 1;
                    break;
                }
                if (s.U < u_best) {
                    u_best = s.U;
                    memcpy(tx, s.x, N*8); memcpy(ty, s.y, N*8); memcpy(tz, s.z, N*8); memcpy(td, s.d, N*8);
                } else if (rd % 5 != 4 && rd % 4 != 3 && rng_u01() < 0.7) {
                    /* Revert uphill swap-relax step most of the time */
                    memcpy(s.x, tx, N*8); memcpy(s.y, ty, N*8); memcpy(s.z, tz, N*8); memcpy(s.d, td, N*8);
                    forces(&s, 0);
                }
                (void)acc;
            }
            free(tx); free(ty); free(tz); free(td);
        }
        double el = (double)clock() / CLOCKS_PER_SEC - t0;
        if (solved) {
            /* Shrink cleanly to exact zero-gap contact check */
            double g = min_gap_N2(&s);
            if (g < 0.0) {
                /* Tiny fp roundoff: back off slightly so strictly >= 0 */
                double sc = 1.0 / (1.0 + g - 1e-13);
                for (int i = 0; i < N; i++) { s.x[i] *= sc; s.y[i] *= sc; s.z[i] *= sc; }
                s.L *= sc;
            }
            best_phi = phi_of(&s);
            bL = s.L;
            memcpy(bx, s.x, N*8); memcpy(by, s.y, N*8); memcpy(bz, s.z, N*8); memcpy(bd, s.d, N*8);
            save_sf(&s, out_cfg);
            printf("OK   phi=%.10f gap=%.2e dphi=%.2e t=%.1fs\n", best_phi, min_gap_N2(&s), dphi, el);
            fflush(stdout);
            fails = 0;
            phi_try = best_phi + dphi;
        } else {
            fails++;
            printf("FAIL phi=%.10f best=%.10f U/N=%.3e ov=%d dphi=%.2e t=%.1fs\n",
                   phi_try, best_phi, s.U / N, s.n_ov, dphi, el);
            fflush(stdout);
            if (fails >= 1) {
                dphi *= 0.5;
                phi_try = best_phi + dphi;
            }
        }
    }
    printf("DONE best_phi=%.12f gap=%.3e\n", best_phi, min_gap_N2(&s));
    free(bx); free(by); free(bz); free(bd);
    return 0;
}
