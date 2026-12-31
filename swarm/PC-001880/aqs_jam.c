/*
 * aqs_jam.c - 3D harmonic soft-sphere FIRE minimization, ARC isotropic jamming,
 *             and AQS shear-jamming boundary tracer (Lees-Edwards PBC).
 *
 * Exact Jin & Yoshino (PNAS 2021, arXiv:2003.10814) potential:
 *   U = sum_{i<j} 0.5 * (1 - r_ij / D_ij)^2 * Theta(D_ij - r_ij),   D_ij = (D_i + D_j)/2
 *
 * Compile:
 *   gcc -O3 -march=native -Wall -Wextra aqs_jam.c -lm -o aqs_jam
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct {
    int N;
    double L;
    double gamma;
    double *x, *y, *z, *d;
    double *fx, *fy, *fz;
    double *vx, *vy, *vz;
    double sum_d3, dmax;
    /* Cell list */
    int nc;
    double cell_l;
    int *head, *next;
    /* Exact Lees-Edwards Verlet pair list */
    int vl_n, vl_cap;
    int *vl_i, *vl_j;
    double *vl_sij;
    double *xr, *yr, *zr;
    double vl_L, vl_gamma, vl_skin;
    /* Observables */
    double U, P, sigma_xz, G_A, fmax;
    int n_contacts;
} SS;

static inline double wrap_pos(double a, double L) {
    a -= L * floor(a / L);
    if (a >= L) a -= L;
    if (a < 0.0) a += L;
    return a;
}

static inline double phi_of(const SS *s) {
    return (M_PI / 6.0) * s->sum_d3 / (s->L * s->L * s->L);
}

static void build_cells(SS *s) {
    int nc = (int)floor(s->L / (s->dmax * 1.01));
    if (nc < 3) nc = 3;
    if (nc > 64) nc = 64;
    if (s->head == NULL || nc != s->nc) {
        free(s->head);
        s->nc = nc;
        s->head = (int *)malloc((size_t)nc * nc * nc * sizeof(int));
    }
    s->cell_l = s->L / s->nc;
    int ntot = s->nc * s->nc * s->nc;
    for (int c = 0; c < ntot; c++) s->head[c] = -1;
    for (int i = 0; i < s->N; i++) {
        int ix = (int)(s->x[i] / s->cell_l);
        int iy = (int)(s->y[i] / s->cell_l);
        int iz = (int)(s->z[i] / s->cell_l);
        if (ix >= s->nc) ix = s->nc - 1;
        if (ix < 0) ix = 0;
        if (iy >= s->nc) iy = s->nc - 1;
        if (iy < 0) iy = 0;
        if (iz >= s->nc) iz = s->nc - 1;
        if (iz < 0) iz = 0;
        int c = (ix * s->nc + iy) * s->nc + iz;
        s->next[i] = s->head[c];
        s->head[c] = i;
    }
}

static void build_verlet(SS *s, double skin) {
    int N = s->N;
    double L = s->L, hL = 0.5 * L, gam = s->gamma, gamL = gam * L;
    s->vl_skin = skin;
    s->vl_L = L;
    s->vl_gamma = gam;
    for (int i = 0; i < N; i++) {
        s->xr[i] = s->x[i]; s->yr[i] = s->y[i]; s->zr[i] = s->z[i];
    }
    int cnt = 0;
    double rmax = s->dmax + skin;
    int nc_vl = (int)floor(L / (rmax * 1.001));
    if (N <= 1200 || nc_vl <= 3) {
        for (int i = 0; i < N; i++) {
            double xi = s->x[i], yi = s->y[i], zi = s->z[i], di = s->d[i];
            for (int j = i + 1; j < N; j++) {
                double dz = zi - s->z[j];
                double dx = xi - s->x[j];
                if (dz > hL) { dz -= L; dx -= gamL; }
                else if (dz < -hL) { dz += L; dx += gamL; }
                while (dx > hL) dx -= L;
                while (dx < -hL) dx += L;
                double dy = yi - s->y[j];
                if (dy > hL) dy -= L; else if (dy < -hL) dy += L;
                double sij = 0.5 * (di + s->d[j]);
                double rc = sij + skin;
                if (dx*dx + dy*dy + dz*dz < rc * rc) {
                    if (cnt >= s->vl_cap) {
                        s->vl_cap = s->vl_cap ? s->vl_cap * 2 : N * 16;
                        s->vl_i = (int *)realloc(s->vl_i, (size_t)s->vl_cap * sizeof(int));
                        s->vl_j = (int *)realloc(s->vl_j, (size_t)s->vl_cap * sizeof(int));
                        s->vl_sij = (double *)realloc(s->vl_sij, (size_t)s->vl_cap * sizeof(double));
                    }
                    s->vl_i[cnt] = i; s->vl_j[cnt] = j; s->vl_sij[cnt] = sij;
                    cnt++;
                }
            }
        }
    } else {
        if (nc_vl > 48) nc_vl = 48;
        if (s->head == NULL || nc_vl != s->nc) {
            free(s->head);
            s->nc = nc_vl;
            s->head = (int *)malloc((size_t)nc_vl * nc_vl * nc_vl * sizeof(int));
        }
        s->cell_l = L / nc_vl;
        int ntot = nc_vl * nc_vl * nc_vl;
        for (int c = 0; c < ntot; c++) s->head[c] = -1;
        double inv_cl = 1.0 / s->cell_l;
        for (int i = 0; i < N; i++) {
            int ix = (int)(s->x[i] * inv_cl); if (ix >= nc_vl) ix = nc_vl - 1; if (ix < 0) ix = 0;
            int iy = (int)(s->y[i] * inv_cl); if (iy >= nc_vl) iy = nc_vl - 1; if (iy < 0) iy = 0;
            int iz = (int)(s->z[i] * inv_cl); if (iz >= nc_vl) iz = nc_vl - 1; if (iz < 0) iz = 0;
            int c = (ix * nc_vl + iy) * nc_vl + iz;
            s->next[i] = s->head[c]; s->head[c] = i;
        }
        for (int ix = 0; ix < nc_vl; ix++) {
            for (int iy = 0; iy < nc_vl; iy++) {
                for (int iz = 0; iz < nc_vl; iz++) {
                    int c = (ix * nc_vl + iy) * nc_vl + iz;
                    for (int i = s->head[c]; i != -1; i = s->next[i]) {
                        double xi = s->x[i], yi = s->y[i], zi = s->z[i], di = s->d[i];
                        for (int dzc = -1; dzc <= 1; dzc++) {
                            int nz = iz + dzc, wz = 0;
                            if (nz < 0) { nz += nc_vl; wz = 1; }
                            else if (nz >= nc_vl) { nz -= nc_vl; wz = 1; }
                            int xlo = (wz && gam != 0.0) ? 0 : ix - 1;
                            int xhi = (wz && gam != 0.0) ? nc_vl - 1 : ix + 1;
                            for (int dxc = xlo; dxc <= xhi; dxc++) {
                                int nx = (dxc + nc_vl) % nc_vl;
                                for (int dyc = -1; dyc <= 1; dyc++) {
                                    int ny = iy + dyc;
                                    if (ny < 0) ny += nc_vl; else if (ny >= nc_vl) ny -= nc_vl;
                                    int c2 = (nx * nc_vl + ny) * nc_vl + nz;
                                    for (int j = s->head[c2]; j != -1; j = s->next[j]) {
                                        if (j <= i) continue;
                                        double dz = zi - s->z[j];
                                        double dx = xi - s->x[j];
                                        if (dz > hL) { dz -= L; dx -= gamL; }
                                        else if (dz < -hL) { dz += L; dx += gamL; }
                                        while (dx > hL) dx -= L;
                                        while (dx < -hL) dx += L;
                                        double dy = yi - s->y[j];
                                        if (dy > hL) dy -= L; else if (dy < -hL) dy += L;
                                        double sij = 0.5 * (di + s->d[j]);
                                        double rc = sij + skin;
                                        if (dx*dx + dy*dy + dz*dz < rc * rc) {
                                            if (cnt >= s->vl_cap) {
                                                s->vl_cap = s->vl_cap ? s->vl_cap * 2 : N * 16;
                                                s->vl_i = (int *)realloc(s->vl_i, (size_t)s->vl_cap * sizeof(int));
                                                s->vl_j = (int *)realloc(s->vl_j, (size_t)s->vl_cap * sizeof(int));
                                                s->vl_sij = (double *)realloc(s->vl_sij, (size_t)s->vl_cap * sizeof(double));
                                            }
                                            s->vl_i[cnt] = i; s->vl_j[cnt] = j; s->vl_sij[cnt] = sij;
                                            cnt++;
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
    s->vl_n = cnt;
}

static inline int vl_needs_rebuild(const SS *s) {
    if (s->vl_skin <= 0.0 || s->L != s->vl_L || s->gamma != s->vl_gamma) return 1;
    double L = s->L, hL = 0.5 * L, gamL = s->gamma * L;
    double lim2 = 0.20 * s->vl_skin * s->vl_skin; /* (0.447 * skin)^2 */
    for (int i = 0; i < s->N; i++) {
        double dz = s->z[i] - s->zr[i];
        double dx = s->x[i] - s->xr[i];
        if (dz > hL) { dz -= L; dx -= gamL; }
        else if (dz < -hL) { dz += L; dx += gamL; }
        while (dx > hL) dx -= L;
        while (dx < -hL) dx += L;
        double dy = s->y[i] - s->yr[i];
        if (dy > hL) dy -= L; else if (dy < -hL) dy += L;
        if (dx*dx + dy*dy + dz*dz > lim2) return 1;
    }
    return 0;
}

static void forces(SS *s, int use_n2) {
    int N = s->N;
    double L = s->L, hL = 0.5 * L, gam = s->gamma, gamL = gam * L;
    double inv_V = 1.0 / (L * L * L);
    for (int i = 0; i < N; i++) s->fx[i] = s->fy[i] = s->fz[i] = 0.0;
    double U = 0.0, Psum = 0.0, sxz = 0.0, ga = 0.0;
    int nc_cnt = 0;

    if (use_n2) {
        for (int i = 0; i < N; i++) {
            double xi = s->x[i], yi = s->y[i], zi = s->z[i], di = s->d[i];
            for (int j = i + 1; j < N; j++) {
                double dz = zi - s->z[j];
                double cz = round(dz / L);
                dz -= cz * L;
                double dx = xi - s->x[j] - cz * gam * L;
                dx -= round(dx / L) * L;
                double dy = yi - s->y[j];
                dy -= round(dy / L) * L;
                double sij = 0.5 * (di + s->d[j]);
                double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 < sij * sij) {
                    double r = sqrt(r2);
                    double inv_s = 1.0 / sij;
                    double olap = 1.0 - r * inv_s;
                    U += 0.5 * olap * olap;
                    double fmag = olap * inv_s;
                    double inv_r = r > 1e-30 ? 1.0 / r : 0.0;
                    double f_r = fmag * inv_r;
                    double fx = f_r * dx, fy = f_r * dy, fz = f_r * dz;
                    s->fx[i] += fx; s->fy[i] += fy; s->fz[i] += fz;
                    s->fx[j] -= fx; s->fy[j] -= fy; s->fz[j] -= fz;
                    Psum += fmag * r;
                    sxz += f_r * dx * dz;
                    double nx = dx * inv_r, nz = dz * inv_r;
                    double Up = -fmag;
                    double Upp = inv_s * inv_s;
                    ga += Upp * r2 * nx * nx * nz * nz + Up * r * nz * nz * (1.0 - nx * nx);
                    nc_cnt++;
                }
            }
        }
    } else {
        if (vl_needs_rebuild(s)) build_verlet(s, 0.25);
        int np = s->vl_n;
        const int *vi = s->vl_i, *vj = s->vl_j;
        const double *vsij = s->vl_sij;
        const double *x = s->x, *y = s->y, *z = s->z;
        double *fxa = s->fx, *fya = s->fy, *fza = s->fz;
        for (int k = 0; k < np; k++) {
            int i = vi[k], j = vj[k];
            double dz = z[i] - z[j];
            double dx = x[i] - x[j];
            if (dz > hL) { dz -= L; dx -= gamL; }
            else if (dz < -hL) { dz += L; dx += gamL; }
            while (dx > hL) dx -= L;
            while (dx < -hL) dx += L;
            double dy = y[i] - y[j];
            if (dy > hL) dy -= L; else if (dy < -hL) dy += L;
            double sij = vsij[k];
            double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 < sij * sij) {
                double r = sqrt(r2);
                double inv_s = 1.0 / sij;
                double olap = 1.0 - r * inv_s;
                U += 0.5 * olap * olap;
                double fmag = olap * inv_s;
                double inv_r = r > 1e-30 ? 1.0 / r : 0.0;
                double f_r = fmag * inv_r;
                double fx = f_r * dx, fy = f_r * dy, fz = f_r * dz;
                fxa[i] += fx; fya[i] += fy; fza[i] += fz;
                fxa[j] -= fx; fya[j] -= fy; fza[j] -= fz;
                Psum += fmag * r;
                sxz += f_r * dx * dz;
                double nxx = dx * inv_r, nzz = dz * inv_r;
                double Up = -fmag;
                double Upp = inv_s * inv_s;
                ga += Upp * r2 * nxx * nxx * nzz * nzz + Up * r * nzz * nzz * (1.0 - nxx * nxx);
                nc_cnt++;
            }
        }
    }
    double fmax = 0.0;
    for (int i = 0; i < N; i++) {
        double f2 = s->fx[i]*s->fx[i] + s->fy[i]*s->fy[i] + s->fz[i]*s->fz[i];
        if (f2 > fmax) fmax = f2;
    }
    s->U = U;
    s->P = Psum * inv_V / 3.0;
    s->sigma_xz = sxz * inv_V;
    s->G_A = ga * inv_V;
    s->fmax = sqrt(fmax);
    s->n_contacts = nc_cnt;
}

/* FIRE 2.0 minimizer (Guenole et al. 2020) */
static int fire_minimize(SS *s, double ftol, double etol, int max_iter) {
    int N = s->N;
    double dt = 0.05, dt_max = 0.25, dt_min = 1e-4;
    double alpha0 = 0.25, alpha = alpha0;
    double finc = 1.1, fdec = 0.5, falpha = 0.99;
    int n_min = 5, n_pos = 0, n_neg = 0;
    for (int i = 0; i < N; i++) s->vx[i] = s->vy[i] = s->vz[i] = 0.0;
    forces(s, 0);
    if (s->U / N < etol && s->fmax < ftol) return 0;

    int it;
    for (it = 1; it <= max_iter; it++) {
        /* P = F . v */
        double pv = 0.0, f2 = 0.0, v2 = 0.0;
        for (int i = 0; i < N; i++) {
            pv += s->fx[i]*s->vx[i] + s->fy[i]*s->vy[i] + s->fz[i]*s->vz[i];
            f2 += s->fx[i]*s->fx[i] + s->fy[i]*s->fy[i] + s->fz[i]*s->fz[i];
            v2 += s->vx[i]*s->vx[i] + s->vy[i]*s->vy[i] + s->vz[i]*s->vz[i];
        }
        if (pv >= 0.0) {
            n_pos++; n_neg = 0;
            if (n_pos > n_min) {
                dt = dt * finc < dt_max ? dt * finc : dt_max;
                alpha *= falpha;
            }
        } else {
            n_pos = 0; n_neg++;
            if (n_neg > 2000) break;
            dt = dt * fdec > dt_min ? dt * fdec : dt_min;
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
        double scale = (f2 > 0.0) ? alpha * sqrt(v2 / f2) : 0.0;
        double om = 1.0 - alpha;
        double gam = s->gamma, L = s->L;
        for (int i = 0; i < N; i++) {
            s->vx[i] = om * s->vx[i] + scale * s->fx[i] + 0.5 * dt * s->fx[i];
            s->vy[i] = om * s->vy[i] + scale * s->fy[i] + 0.5 * dt * s->fy[i];
            s->vz[i] = om * s->vz[i] + scale * s->fz[i] + 0.5 * dt * s->fz[i];
            double nz_raw = s->z[i] + dt * s->vz[i];
            double cz = floor(nz_raw / L);
            s->x[i] = wrap_pos(s->x[i] + dt * s->vx[i] - cz * gam * L, L);
            s->y[i] = wrap_pos(s->y[i] + dt * s->vy[i], L);
            s->z[i] = nz_raw - cz * L;
        }
        forces(s, 0);
        for (int i = 0; i < N; i++) {
            s->vx[i] += 0.5 * dt * s->fx[i];
            s->vy[i] += 0.5 * dt * s->fy[i];
            s->vz[i] += 0.5 * dt * s->fz[i];
        }
        if (s->fmax < ftol) break;
        if (s->U / N < etol && s->fmax < 1e-11) break;
    }
    return it;
}

static SS load_ss(const char *path) {
    FILE *fp = fopen(path, "r");
    if (!fp) { perror(path); exit(1); }
    char line[512];
    int N = 0; double L = 0.0, gam = 0.0;
    while (fgets(line, sizeof(line), fp)) {
        if (line[0] == '#') continue;
        if (sscanf(line, "%d %lf %lf", &N, &L, &gam) >= 2) break;
    }
    SS s; memset(&s, 0, sizeof(s));
    s.N = N; s.L = L; s.gamma = gam;
    s.x = (double *)malloc(N * sizeof(double));
    s.y = (double *)malloc(N * sizeof(double));
    s.z = (double *)malloc(N * sizeof(double));
    s.d = (double *)malloc(N * sizeof(double));
    s.fx = (double *)malloc(N * sizeof(double));
    s.fy = (double *)malloc(N * sizeof(double));
    s.fz = (double *)malloc(N * sizeof(double));
    s.vx = (double *)malloc(N * sizeof(double));
    s.vy = (double *)malloc(N * sizeof(double));
    s.vz = (double *)malloc(N * sizeof(double));
    s.xr = (double *)calloc(N, sizeof(double));
    s.yr = (double *)calloc(N, sizeof(double));
    s.zr = (double *)calloc(N, sizeof(double));
    s.next = (int *)malloc(N * sizeof(int));
    s.sum_d3 = 0.0; s.dmax = 0.0;
    for (int i = 0; i < N; i++) {
        if (!fgets(line, sizeof(line), fp)) { fprintf(stderr, "EOF\n"); exit(1); }
        if (sscanf(line, "%lf %lf %lf %lf", &s.x[i], &s.y[i], &s.z[i], &s.d[i]) != 4) exit(1);
        s.sum_d3 += s.d[i] * s.d[i] * s.d[i];
        if (s.d[i] > s.dmax) s.dmax = s.d[i];
    }
    fclose(fp);
    build_cells(&s);
    return s;
}

static void save_ss(const SS *s, const char *path) {
    FILE *fp = fopen(path, "w");
    if (!fp) { perror(path); exit(1); }
    fprintf(fp, "# PC-001880 harmonic SS minimized cfg\n");
    fprintf(fp, "# N=%d L=%.17g gamma=%.17g phi=%.17g e_mech=%.17g P=%.17g fmax=%.17g\n",
            s->N, s->L, s->gamma, phi_of(s), s->U / s->N, s->P, s->fmax);
    fprintf(fp, "%d %.17g %.17g\n", s->N, s->L, s->gamma);
    for (int i = 0; i < s->N; i++) {
        fprintf(fp, "%.17g %.17g %.17g %.17g\n", s->x[i], s->y[i], s->z[i], s->d[i]);
    }
    fclose(fp);
}

static void free_ss(SS *s) {
    free(s->x); free(s->y); free(s->z); free(s->d);
    free(s->fx); free(s->fy); free(s->fz);
    free(s->vx); free(s->vy); free(s->vz);
    free(s->xr); free(s->yr); free(s->zr);
    free(s->vl_i); free(s->vl_j); free(s->vl_sij);
    free(s->head); free(s->next);
}

static void set_phi(SS *s, double target_phi) {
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

static void copy_pos(const SS *s, double *bx, double *by, double *bz, double *bL, double *bg) {
    memcpy(bx, s->x, s->N * sizeof(double));
    memcpy(by, s->y, s->N * sizeof(double));
    memcpy(bz, s->z, s->N * sizeof(double));
    *bL = s->L; *bg = s->gamma;
}

static void restore_pos(SS *s, const double *bx, const double *by, const double *bz, double bL, double bg) {
    memcpy(s->x, bx, s->N * sizeof(double));
    memcpy(s->y, by, s->N * sizeof(double));
    memcpy(s->z, bz, s->N * sizeof(double));
    s->L = bL; s->gamma = bg;
    s->vl_skin = 0.0; /* force Verlet rebuild */
    build_cells(s);
}

static void apply_shear(SS *s, double dgamma) {
    double L = s->L;
    s->gamma += dgamma;
    for (int i = 0; i < s->N; i++) {
        s->x[i] = wrap_pos(s->x[i] + dgamma * s->z[i], L);
    }
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr,
            "Usage:\n"
            "  %s eval_moduli in_cfg dphi out_cfg ftol max_iter\n"
            "  %s arc_bisect in_cfg phi_lo phi_hi tol ftol max_iter [out_jam_cfg]\n"
            "  %s sj_scan in_cfg phi_target dgamma gamma_max ftol max_iter [bisect_tol] [out_cfg]\n"
            "  %s sj_sweep in_cfg phi_list_start phi_list_end phi_step dgamma gamma_max ftol max_iter\n",
            argv[0], argv[0], argv[0], argv[0]);
        return 1;
    }
    const char *mode = argv[1];
    if (strcmp(mode, "eval_moduli") == 0) {
        SS s = load_ss(argv[2]);
        double dphi = atof(argv[3]);
        const char *out_cfg = argv[4];
        double ftol = atof(argv[5]);
        int max_it = atoi(argv[6]);
        double phi0 = phi_of(&s);
        set_phi(&s, phi0 + dphi);
        int it = fire_minimize(&s, ftol, 0.0, max_it);
        printf("MODULI phi0=%.12f phi=%.12f dphi=%.3e it=%d e_mech=%.6e P=%.6e sxz=%.6e G_A=%.6e fmax=%.3e Nc=%d\n",
               phi0, phi_of(&s), dphi, it, s.U / s.N, s.P, s.sigma_xz, s.G_A, s.fmax, s.n_contacts);
        save_ss(&s, out_cfg);
        free_ss(&s);
    } else if (strcmp(mode, "arc_bisect") == 0) {
        /* Athermal rapid compression (ARC) from saved initial config: finds exact phi_IJ via bisection */
        SS s = load_ss(argv[2]);
        double lo = atof(argv[3]), hi = atof(argv[4]), tol = atof(argv[5]);
        double ftol = atof(argv[6]); int max_it = atoi(argv[7]);
        const char *out_cfg = (argc > 8) ? argv[8] : NULL;
        double *x0 = (double *)malloc(s.N * sizeof(double));
        double *y0 = (double *)malloc(s.N * sizeof(double));
        double *z0 = (double *)malloc(s.N * sizeof(double));
        double L0, g0;
        copy_pos(&s, x0, y0, z0, &L0, &g0);

        /* Verify bracket */
        double e_lo, e_hi;
        restore_pos(&s, x0, y0, z0, L0, g0); set_phi(&s, lo); fire_minimize(&s, ftol, 1e-18, max_it); e_lo = s.U / s.N;
        restore_pos(&s, x0, y0, z0, L0, g0); set_phi(&s, hi); fire_minimize(&s, ftol, 1e-18, max_it); e_hi = s.U / s.N;
        printf("BRACKET lo=%.8f e_lo=%.3e | hi=%.8f e_hi=%.3e\n", lo, e_lo, hi, e_hi);
        while (hi - lo > tol) {
            double mid = 0.5 * (lo + hi);
            restore_pos(&s, x0, y0, z0, L0, g0);
            set_phi(&s, mid);
            int it = fire_minimize(&s, ftol, 1e-17, max_it);
            double em = s.U / s.N;
            printf("  mid=%.8f e=%.3e P=%.3e fmax=%.2e it=%d\n", mid, em, s.P, s.fmax, it);
            fflush(stdout);
            if (em > 1e-16) {
                hi = mid;
                if (out_cfg) save_ss(&s, out_cfg);
            } else {
                lo = mid;
            }
        }
        printf("PHI_IJ=%.8f [%.8f, %.8f]\n", 0.5 * (lo + hi), lo, hi);
        free(x0); free(y0); free(z0);
        free_ss(&s);
    } else if (strcmp(mode, "sj_scan") == 0) {
        SS s = load_ss(argv[2]);
        double phi_t = atof(argv[3]);
        double dgamma = atof(argv[4]);
        double gmax = atof(argv[5]);
        double ftol = atof(argv[6]);
        int max_it = atoi(argv[7]);
        double btol = (argc > 8) ? atof(argv[8]) : 1e-4;
        const char *out_cfg = (argc > 9) ? argv[9] : NULL;

        set_phi(&s, phi_t);
        fire_minimize(&s, ftol, 1e-17, max_it);
        double e0 = s.U / s.N;
        if (e0 > 1e-16) {
            printf("SJ phi=%.8f gamma_j=0.000000 (IJ) e=%.3e P=%.3e fmax=%.2e\n", phi_t, e0, s.P, s.fmax);
            if (out_cfg) save_ss(&s, out_cfg);
            free_ss(&s);
            return 0;
        }
        double *xp = (double *)malloc(s.N * sizeof(double));
        double *yp = (double *)malloc(s.N * sizeof(double));
        double *zp = (double *)malloc(s.N * sizeof(double));
        double Lp, gp;
        int jammed = 0;
        int nst = (int)ceil(fabs(gmax) / fabs(dgamma));
        double sgn = dgamma >= 0 ? 1.0 : -1.0;
        for (int st = 1; st <= nst; st++) {
            copy_pos(&s, xp, yp, zp, &Lp, &gp);
            apply_shear(&s, dgamma);
            int it = fire_minimize(&s, ftol, 1e-17, max_it);
            double em = s.U / s.N;
            if (em > 1e-16) {
                /* Bisect between gp and s.gamma starting from saved previous unjammed state */
                double glo = 0.0, ghi = dgamma;
                while (fabs(ghi - glo) > btol) {
                    double gmid = 0.5 * (glo + ghi);
                    restore_pos(&s, xp, yp, zp, Lp, gp);
                    apply_shear(&s, gmid);
                    fire_minimize(&s, ftol, 1e-17, max_it);
                    if (s.U / s.N > 1e-16) ghi = gmid;
                    else glo = gmid;
                }
                restore_pos(&s, xp, yp, zp, Lp, gp);
                apply_shear(&s, ghi);
                fire_minimize(&s, ftol, 1e-17, max_it);
                double gj = s.gamma;
                /* Test reversibility: shear back to 0 in steps of -dgamma */
                double *xinit = xp; (void)xinit;
                printf("SJ phi=%.8f gamma_j=%.7f e=%.3e P=%.3e sxz=%.3e Nc=%d fmax=%.2e it=%d\n",
                       phi_t, gj, s.U / s.N, s.P, s.sigma_xz, s.n_contacts, s.fmax, it);
                fflush(stdout);
                if (out_cfg) save_ss(&s, out_cfg);
                jammed = 1;
                break;
            }
            if (st % 5 == 0) {
                printf("  scan phi=%.6f gamma=%.5f e=%.3e\n", phi_t, s.gamma, em);
                fflush(stdout);
            }
            if (sgn * s.gamma >= fabs(gmax) - 1e-12) break;
        }
        if (!jammed) printf("SJ phi=%.8f UNJAMMED up to gamma=%.4f\n", phi_t, s.gamma);
        free(xp); free(yp); free(zp);
        free_ss(&s);
    } else if (strcmp(mode, "sj_sweep") == 0) {
        /* Decompress from initial config (e.g. deep cSwap jammed or eq) to each phi in [phi_lo, phi_hi]
         * and find exact gamma_j(phi) + test reversibility back to gamma = 0! */
        SS s = load_ss(argv[2]);
        double p0 = atof(argv[3]), p1 = atof(argv[4]), dp = atof(argv[5]);
        double dgamma = atof(argv[6]), gmax = atof(argv[7]);
        double ftol = atof(argv[8]); int max_it = atoi(argv[9]);
        double *x0 = (double *)malloc(s.N * sizeof(double));
        double *y0 = (double *)malloc(s.N * sizeof(double));
        double *z0 = (double *)malloc(s.N * sizeof(double));
        double *xp = (double *)malloc(s.N * sizeof(double));
        double *yp = (double *)malloc(s.N * sizeof(double));
        double *zp = (double *)malloc(s.N * sizeof(double));
        double L0, g0, Lp, gp;
        copy_pos(&s, x0, y0, z0, &L0, &g0);
        printf("phi,gamma_j,jammed,e_mech,P,sigma_xz,Nc,fmax,rev_rmsd\n");
        fflush(stdout);
        for (double phi_t = p0; phi_t <= p1 + 1e-12; phi_t += dp) {
            restore_pos(&s, x0, y0, z0, L0, g0);
            set_phi(&s, phi_t);
            fire_minimize(&s, ftol, 1e-17, max_it);
            if (s.U / s.N > 1e-16) {
                printf("%.8f,0.0,1,%.6e,%.6e,%.6e,%d,%.3e,0.0\n", phi_t, s.U/s.N, s.P, s.sigma_xz, s.n_contacts, s.fmax);
                fflush(stdout);
                continue;
            }
            /* Save unjammed state at gamma=0 for reversibility check */
            double *xr0 = (double *)malloc(s.N * sizeof(double));
            double *yr0 = (double *)malloc(s.N * sizeof(double));
            double *zr0 = (double *)malloc(s.N * sizeof(double));
            memcpy(xr0, s.x, s.N * sizeof(double));
            memcpy(yr0, s.y, s.N * sizeof(double));
            memcpy(zr0, s.z, s.N * sizeof(double));
            int jammed = 0;
            double sgn = dgamma >= 0 ? 1.0 : -1.0;
            int nst = (int)ceil(fabs(gmax) / fabs(dgamma));
            for (int st = 1; st <= nst; st++) {
                copy_pos(&s, xp, yp, zp, &Lp, &gp);
                apply_shear(&s, dgamma);
                fire_minimize(&s, ftol, 1e-17, max_it);
                if (s.U / s.N > 1e-16) {
                    double glo = 0.0, ghi = dgamma;
                    while (fabs(ghi - glo) > 2e-4) {
                        double gmid = 0.5 * (glo + ghi);
                        restore_pos(&s, xp, yp, zp, Lp, gp);
                        apply_shear(&s, gmid);
                        fire_minimize(&s, ftol, 1e-17, max_it);
                        if (s.U / s.N > 1e-16) ghi = gmid; else glo = gmid;
                    }
                    restore_pos(&s, xp, yp, zp, Lp, gp);
                    apply_shear(&s, ghi);
                    fire_minimize(&s, ftol, 1e-17, max_it);
                    double gj = s.gamma, ej = s.U / s.N, Pj = s.P, sxz = s.sigma_xz, fm = s.fmax;
                    int Ncj = s.n_contacts;
                    /* Reverse back to gamma = 0 to check reversibility */
                    int nrev = (int)ceil(fabs(gj) / fabs(dgamma));
                    for (int rv = 0; rv < nrev; rv++) {
                        double dg = -sgn * fmin(fabs(dgamma), fabs(s.gamma));
                        apply_shear(&s, dg);
                        fire_minimize(&s, ftol, 1e-17, max_it / 2);
                    }
                    double rmsd = 0.0;
                    for (int i = 0; i < s.N; i++) {
                        double dx = s.x[i] - xr0[i]; dx -= round(dx / s.L) * s.L;
                        double dy = s.y[i] - yr0[i]; dy -= round(dy / s.L) * s.L;
                        double dz = s.z[i] - zr0[i]; dz -= round(dz / s.L) * s.L;
                        rmsd += dx*dx + dy*dy + dz*dz;
                    }
                    rmsd = sqrt(rmsd / s.N);
                    printf("%.8f,%.7f,1,%.6e,%.6e,%.6e,%d,%.3e,%.6e\n",
                           phi_t, gj, ej, Pj, sxz, Ncj, fm, rmsd);
                    fflush(stdout);
                    jammed = 1;
                    break;
                }
                if (sgn * s.gamma >= fabs(gmax) - 1e-12) break;
            }
            if (!jammed) {
                printf("%.8f,%.7f,0,%.6e,%.6e,%.6e,%d,%.3e,-1.0\n",
                       phi_t, s.gamma, s.U/s.N, s.P, s.sigma_xz, s.n_contacts, s.fmax);
                fflush(stdout);
            }
            free(xr0); free(yr0); free(zr0);
        }
        free(x0); free(y0); free(z0); free(xp); free(yp); free(zp);
        free_ss(&s);
    } else {
        fprintf(stderr, "Unknown mode: %s\n", mode);
        return 1;
    }
    return 0;
}
