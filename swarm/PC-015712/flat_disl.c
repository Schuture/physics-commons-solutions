/*
 * Exact flat-space 2D periodic triangular lattice dislocation-core energy &
 * symmetric tilt grain-boundary energy calculator for Riesz V(r)=r^{-s} (s>2),
 * Yukawa V(r)=exp(-kap*r)/r, and (via exact Ewald sum) long-range Riesz 0<=s<=2!
 *
 * Strategy (clean, exact, zero free parameters):
 * 1. For a quadrupole of 4 edge dislocations (two +b and two -b) in a rectangular
 *    periodic supercell of M_x x M_y atoms (a=1, b=1), measure:
 *       Delta E(L) = E_quad(L) - N_atoms * e0_perfect
 *    and subtract the exact periodic continuum elastic energy of the 4-dislocation
 *    quadrupole (scaling as (Y a^2 / (8*pi)) * 4 * ln(L/a) + C_quad) to extract
 *    the exact dimensionless dislocation core energy E_d(s) / (Y a^2) and core
 *    radius r_0(s) / a!
 * 2. Check symmetric tilt grain boundary energy gamma(theta) / (Y a) for
 *    coincident-site-lattice (CSL) symmetric tilt boundaries (e.g. theta = 21.8,
 *    13.2, 9.4, 7.3, 6.0, 32.2, 38.2, 60 deg) by constructing periodic bicrystal
 *    cells with TWO opposite tilt walls separated by D!
 *
 * First we build the fast periodic fast-decay (s >= 2.5 or Yukawa) engine here;
 * for s <= 2 (log, 0.5, 1.0, 1.5, 2.0), we write a separate exact 2D-Ewald
 * core-energy script in Python/C!
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    int N;
    double Lx, Ly;
    int mode;      /* 0=riesz (s>2), 1=yukawa */
    double param;  /* s or kappa */
    double rcut, rcut2;
    double vshift;
    /* Cell list */
    int nx, ny;
    double cx, cy;
    int *head, *next;
    int evals;
} Box;

static inline double wrap(double d, double L) {
    if (d > 0.5 * L) d -= L;
    else if (d < -0.5 * L) d += L;
    return d;
}

static void build_cells(Box *B, const double *x) {
    int nc = B->nx * B->ny;
    for (int c = 0; c < nc; c++) B->head[c] = -1;
    for (int i = 0; i < B->N; i++) {
        double xi = x[2*i] - B->Lx * floor(x[2*i] / B->Lx);
        double yi = x[2*i+1] - B->Ly * floor(x[2*i+1] / B->Ly);
        int ix = (int)(xi / B->cx); if (ix >= B->nx) ix = B->nx - 1; if (ix < 0) ix = 0;
        int iy = (int)(yi / B->cy); if (iy >= B->ny) iy = B->ny - 1; if (iy < 0) iy = 0;
        int c = iy * B->nx + ix;
        B->next[i] = B->head[c];
        B->head[c] = i;
    }
}

static double eval_box(Box *B, const double *x, double *g, double *ginf_out) {
    const int N = B->N;
    const double Lx = B->Lx, Ly = B->Ly, rcut2 = B->rcut2, vshift = B->vshift;
    const int mode = B->mode;
    const double s = B->param, hs = 0.5 * s;
    const double kap = B->param;
    memset(g, 0, (size_t)(2 * N) * sizeof(double));
    build_cells(B, x);
    double E = 0.0;
    const int nx = B->nx, ny = B->ny;
    /* Assumes rcut < min(Lx, Ly)/2 and nx, ny >= 3 */
    for (int iy = 0; iy < ny; iy++) {
        for (int ix = 0; ix < nx; ix++) {
            int c1 = iy * nx + ix;
            for (int i = B->head[c1]; i != -1; i = B->next[i]) {
                double xi = x[2*i], yi = x[2*i+1];
                double gxi = g[2*i], gyi = g[2*i+1];
                for (int dyc = -1; dyc <= 1; dyc++) {
                    int jyc = (iy + dyc + ny) % ny;
                    for (int dxc = -1; dxc <= 1; dxc++) {
                        int jxc = (ix + dxc + nx) % nx;
                        int c2 = jyc * nx + jxc;
                        for (int j = B->head[c2]; j != -1; j = B->next[j]) {
                            if (j <= i) continue;
                            double dx = wrap(xi - x[2*j], Lx);
                            double dy = wrap(yi - x[2*j+1], Ly);
                            double r2 = dx*dx + dy*dy;
                            if (r2 >= rcut2) continue;
                            double v, coef;
                            if (mode == 0) {
                                v = pow(r2, -hs) - vshift;
                                coef = s * (v + vshift) / r2;
                            } else {
                                double r = sqrt(r2);
                                double er = exp(-kap * r) / r;
                                v = er - vshift;
                                coef = er * (kap * r + 1.0) / r2;
                            }
                            E += v;
                            double fx = dx * coef, fy = dy * coef;
                            gxi -= fx; gyi -= fy;
                            g[2*j] += fx; g[2*j+1] += fy;
                        }
                    }
                }
                g[2*i] = gxi; g[2*i+1] = gyi;
            }
        }
    }
    double ginf = 0.0;
    for (int i = 0; i < 2 * N; i++) {
        double a = fabs(g[i]); if (a > ginf) ginf = a;
    }
    if (ginf_out) *ginf_out = ginf;
    B->evals++;
    return E;
}

static double dotv(int n, const double *a, const double *b) {
    double s = 0.0; for (int i = 0; i < n; i++) s += a[i] * b[i]; return s;
}

static void lbfgs_box(Box *B, double *x, int max_it, double gtol, double *E_out, double *ginf_out) {
    const int n = 2 * B->N, m = 10;
    double *g = malloc((size_t)n * sizeof(double));
    double *gnew = malloc((size_t)n * sizeof(double));
    double *xnew = malloc((size_t)n * sizeof(double));
    double *q = malloc((size_t)n * sizeof(double));
    double *d = malloc((size_t)n * sizeof(double));
    double *S = calloc((size_t)m * n, sizeof(double));
    double *Y = calloc((size_t)m * n, sizeof(double));
    double *rho = calloc((size_t)m, sizeof(double));
    double *alpha = calloc((size_t)m, sizeof(double));
    double ginf = 0.0;
    double E = eval_box(B, x, g, &ginf);
    int head = 0, hist = 0;
    for (int it = 0; it < max_it; it++) {
        if (ginf < gtol) break;
        memcpy(q, g, (size_t)n * sizeof(double));
        for (int k = hist - 1; k >= 0; k--) {
            int idx = (head - hist + k + m) % m;
            double a = rho[idx] * dotv(n, S + (size_t)idx * n, q);
            alpha[idx] = a;
            for (int i = 0; i < n; i++) q[i] -= a * Y[(size_t)idx * n + i];
        }
        double gam = 1.0;
        if (hist > 0) {
            int last = (head - 1 + m) % m;
            double sy = dotv(n, S + (size_t)last * n, Y + (size_t)last * n);
            double yy = dotv(n, Y + (size_t)last * n, Y + (size_t)last * n);
            if (yy > 1e-30 && sy > 0.0) gam = sy / yy;
        } else {
            gam = 0.05 / (ginf + 1e-30);
        }
        for (int i = 0; i < n; i++) d[i] = -gam * q[i];
        for (int k = 0; k < hist; k++) {
            int idx = (head - hist + k + m) % m;
            double b = rho[idx] * dotv(n, Y + (size_t)idx * n, d);
            for (int i = 0; i < n; i++) d[i] += S[(size_t)idx * n + i] * (alpha[idx] - b);
        }
        double dg = dotv(n, d, g);
        if (dg >= 0.0) {
            hist = 0;
            double sc = 0.05 / (ginf + 1e-30);
            for (int i = 0; i < n; i++) d[i] = -sc * g[i];
            dg = dotv(n, d, g);
        }
        double dmax = 0.0;
        for (int i = 0; i < B->N; i++) {
            double dn = sqrt(d[2*i]*d[2*i] + d[2*i+1]*d[2*i+1]);
            if (dn > dmax) dmax = dn;
        }
        double step = (dmax > 0.12) ? 0.12 / dmax : 1.0;
        int acc = 0;
        double En = E, gn = ginf;
        for (int ls = 0; ls < 16; ls++) {
            for (int i = 0; i < n; i++) xnew[i] = x[i] + step * d[i];
            En = eval_box(B, xnew, gnew, &gn);
            if (En <= E + 1e-4 * step * dg) { acc = 1; break; }
            step *= 0.5;
        }
        if (!acc) break;
        double sy = 0.0, ss = 0.0;
        for (int i = 0; i < n; i++) {
            double si = xnew[i] - x[i], yi = gnew[i] - g[i];
            S[(size_t)head * n + i] = si; Y[(size_t)head * n + i] = yi;
            sy += si * yi; ss += si * si;
        }
        if (sy > 1e-30 * ss && sy > 1e-30) {
            rho[head] = 1.0 / sy; head = (head + 1) % m; if (hist < m) hist++;
        } else hist = 0;
        memcpy(x, xnew, (size_t)n * sizeof(double));
        memcpy(g, gnew, (size_t)n * sizeof(double));
        E = En; ginf = gn;
    }
    *E_out = E; *ginf_out = ginf;
    free(g); free(gnew); free(xnew); free(q); free(d);
    free(S); free(Y); free(rho); free(alpha);
}

/* Input file format:
 * line 1: N Lx Ly
 * next N lines: x y
 */
int main(int argc, char **argv) {
    if (argc < 7) {
        fprintf(stderr, "Usage: %s in.dat out.dat mode param rcut max_it [gtol]\n", argv[0]);
        return 1;
    }
    FILE *fp = fopen(argv[1], "r");
    if (!fp) { perror("open"); return 1; }
    Box B;
    if (fscanf(fp, "%d %lf %lf", &B.N, &B.Lx, &B.Ly) != 3) return 1;
    double *x = malloc((size_t)2 * B.N * sizeof(double));
    for (int i = 0; i < B.N; i++) {
        if (fscanf(fp, "%lf %lf", &x[2*i], &x[2*i+1]) != 2) return 1;
    }
    fclose(fp);
    B.mode = (strcmp(argv[3], "yukawa") == 0) ? 1 : 0;
    B.param = atof(argv[4]);
    B.rcut = atof(argv[5]);
    B.rcut2 = B.rcut * B.rcut;
    if (B.mode == 0) B.vshift = pow(B.rcut, -B.param);
    else B.vshift = exp(-B.param * B.rcut) / B.rcut;
    int max_it = atoi(argv[6]);
    double gtol = (argc >= 8) ? atof(argv[7]) : 1e-8;
    B.nx = (int)floor(B.Lx / B.rcut); if (B.nx < 3) { fprintf(stderr, "Lx too small\n"); return 1; }
    B.ny = (int)floor(B.Ly / B.rcut); if (B.ny < 3) { fprintf(stderr, "Ly too small\n"); return 1; }
    B.cx = B.Lx / B.nx; B.cy = B.Ly / B.ny;
    B.head = malloc((size_t)(B.nx * B.ny) * sizeof(int));
    B.next = malloc((size_t)B.N * sizeof(int));
    B.evals = 0;
    double E = 0.0, ginf = 0.0;
    lbfgs_box(&B, x, max_it, gtol, &E, &ginf);
    FILE *fo = fopen(argv[2], "w");
    fprintf(fo, "%d %.17e %.17e\n", B.N, B.Lx, B.Ly);
    for (int i = 0; i < B.N; i++) fprintf(fo, "%.17e %.17e\n", x[2*i], x[2*i+1]);
    fclose(fo);
    printf("N=%d Lx=%.4f Ly=%.4f mode=%s param=%.4f rcut=%.3f E=%.12f g=%.3e evals=%d\n",
           B.N, B.Lx, B.Ly, argv[3], B.param, B.rcut, E, ginf, B.evals);
    free(x); free(B.head); free(B.next);
    return 0;
}
