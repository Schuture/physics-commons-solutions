/*
 * Fast pure-CPU single-threaded Riemannian L-BFGS + Barzilai-Borwein optimizer
 * for N particles on the unit sphere S^2 interacting via:
 *   mode 0: Logarithmic (s=0):   V(r) = -log(r)
 *   mode 1: Coulomb (s=1):       V(r) = 1/r
 *   mode 2: Riesz (general s>0): V(r) = 1/r^s
 *   mode 3: Yukawa:              V(r) = exp(-kappa * r) / r
 *
 * Uses Neumaier compensated summation for reported energies and Riemannian
 * tangential gradients on (S^2)^N. Compile with:
 *   gcc -O3 -march=native -ffast-math -fno-associative-math -o sphere_opt sphere_opt.c -lm
 * Wait: NO -ffast-math so Neumaier compensation is NEVER optimized away!
 *   gcc -O3 -march=native -o sphere_opt sphere_opt.c -lm
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static inline void neumaier_add(double *sum, double *c, double x) {
    double t = *sum + x;
    if (fabs(*sum) >= fabs(x)) {
        *c += (*sum - t) + x;
    } else {
        *c += (x - t) + *sum;
    }
    *sum = t;
}

typedef struct {
    int N;
    int mode;       /* 0=log, 1=coulomb, 2=riesz, 3=yukawa */
    double param;   /* s for riesz, kappa for yukawa */
    double rcut2;   /* cutoff^2 for yukawa (0 = none) */
    int use_comp;   /* 1 = Neumaier compensated energy */
    int evals;
} Prob;

static void normalize_all(int N, double *x) {
    for (int i = 0; i < N; i++) {
        double xi = x[3*i], yi = x[3*i+1], zi = x[3*i+2];
        double inv = 1.0 / sqrt(xi*xi + yi*yi + zi*zi);
        x[3*i] = xi * inv;
        x[3*i+1] = yi * inv;
        x[3*i+2] = zi * inv;
    }
}

/* Compute exact E and Euclidean gradient g (projected to tangent plane after). */
static double eval_eg(Prob *P, const double *x, double *g, double *ginf_out) {
    const int N = P->N;
    const int mode = P->mode;
    const double s = P->param;
    const double half_s = 0.5 * s;
    const double half_sp2 = half_s + 1.0;
    const double kap = P->param;
    const double rcut2 = P->rcut2;
    const int comp = P->use_comp;

    memset(g, 0, (size_t)(3 * N) * sizeof(double));
    double E = 0.0, Ec = 0.0;

    for (int i = 0; i < N; i++) {
        const double xi = x[3*i], yi = x[3*i+1], zi = x[3*i+2];
        double gxi = g[3*i], gyi = g[3*i+1], gzi = g[3*i+2];
        if (mode == 1) {
            for (int j = i + 1; j < N; j++) {
                double dx = xi - x[3*j];
                double dy = yi - x[3*j+1];
                double dz = zi - x[3*j+2];
                double r2 = dx*dx + dy*dy + dz*dz;
                double inv_r = 1.0 / sqrt(r2);
                double inv_r3 = inv_r / r2;
                if (comp) neumaier_add(&E, &Ec, inv_r);
                else E += inv_r;
                double fx = dx * inv_r3;
                double fy = dy * inv_r3;
                double fz = dz * inv_r3;
                gxi -= fx; gyi -= fy; gzi -= fz;
                g[3*j] += fx; g[3*j+1] += fy; g[3*j+2] += fz;
            }
        } else if (mode == 0) {
            for (int j = i + 1; j < N; j++) {
                double dx = xi - x[3*j];
                double dy = yi - x[3*j+1];
                double dz = zi - x[3*j+2];
                double r2 = dx*dx + dy*dy + dz*dz;
                double v = -0.5 * log(r2);
                double inv_r2 = 1.0 / r2;
                if (comp) neumaier_add(&E, &Ec, v);
                else E += v;
                double fx = dx * inv_r2;
                double fy = dy * inv_r2;
                double fz = dz * inv_r2;
                gxi -= fx; gyi -= fy; gzi -= fz;
                g[3*j] += fx; g[3*j+1] += fy; g[3*j+2] += fz;
            }
        } else if (mode == 2) {
            if (fabs(s - 2.0) < 1e-12) {
                for (int j = i + 1; j < N; j++) {
                    double dx = xi - x[3*j];
                    double dy = yi - x[3*j+1];
                    double dz = zi - x[3*j+2];
                    double r2 = dx*dx + dy*dy + dz*dz;
                    double ir2 = 1.0 / r2;
                    double coef = 2.0 * ir2 * ir2;
                    if (comp) neumaier_add(&E, &Ec, ir2);
                    else E += ir2;
                    double fx = dx * coef, fy = dy * coef, fz = dz * coef;
                    gxi -= fx; gyi -= fy; gzi -= fz;
                    g[3*j] += fx; g[3*j+1] += fy; g[3*j+2] += fz;
                }
            } else if (fabs(s - 3.0) < 1e-12) {
                for (int j = i + 1; j < N; j++) {
                    double dx = xi - x[3*j];
                    double dy = yi - x[3*j+1];
                    double dz = zi - x[3*j+2];
                    double r2 = dx*dx + dy*dy + dz*dz;
                    double ir = 1.0 / sqrt(r2);
                    double ir2 = 1.0 / r2;
                    double v = ir * ir2;
                    double coef = 3.0 * v * ir2;
                    if (comp) neumaier_add(&E, &Ec, v);
                    else E += v;
                    double fx = dx * coef, fy = dy * coef, fz = dz * coef;
                    gxi -= fx; gyi -= fy; gzi -= fz;
                    g[3*j] += fx; g[3*j+1] += fy; g[3*j+2] += fz;
                }
            } else if (fabs(s - 4.0) < 1e-12) {
                for (int j = i + 1; j < N; j++) {
                    double dx = xi - x[3*j];
                    double dy = yi - x[3*j+1];
                    double dz = zi - x[3*j+2];
                    double r2 = dx*dx + dy*dy + dz*dz;
                    double ir2 = 1.0 / r2;
                    double v = ir2 * ir2;
                    double coef = 4.0 * v * ir2;
                    if (comp) neumaier_add(&E, &Ec, v);
                    else E += v;
                    double fx = dx * coef, fy = dy * coef, fz = dz * coef;
                    gxi -= fx; gyi -= fy; gzi -= fz;
                    g[3*j] += fx; g[3*j+1] += fy; g[3*j+2] += fz;
                }
            } else if (fabs(s - 6.0) < 1e-12) {
                for (int j = i + 1; j < N; j++) {
                    double dx = xi - x[3*j];
                    double dy = yi - x[3*j+1];
                    double dz = zi - x[3*j+2];
                    double r2 = dx*dx + dy*dy + dz*dz;
                    double ir2 = 1.0 / r2;
                    double v = ir2 * ir2 * ir2;
                    double coef = 6.0 * v * ir2;
                    if (comp) neumaier_add(&E, &Ec, v);
                    else E += v;
                    double fx = dx * coef, fy = dy * coef, fz = dz * coef;
                    gxi -= fx; gyi -= fy; gzi -= fz;
                    g[3*j] += fx; g[3*j+1] += fy; g[3*j+2] += fz;
                }
            } else if (fabs(s - 12.0) < 1e-12) {
                for (int j = i + 1; j < N; j++) {
                    double dx = xi - x[3*j];
                    double dy = yi - x[3*j+1];
                    double dz = zi - x[3*j+2];
                    double r2 = dx*dx + dy*dy + dz*dz;
                    double ir2 = 1.0 / r2;
                    double ir6 = ir2 * ir2 * ir2;
                    double v = ir6 * ir6;
                    double coef = 12.0 * v * ir2;
                    if (comp) neumaier_add(&E, &Ec, v);
                    else E += v;
                    double fx = dx * coef, fy = dy * coef, fz = dz * coef;
                    gxi -= fx; gyi -= fy; gzi -= fz;
                    g[3*j] += fx; g[3*j+1] += fy; g[3*j+2] += fz;
                }
            } else {
                for (int j = i + 1; j < N; j++) {
                    double dx = xi - x[3*j];
                    double dy = yi - x[3*j+1];
                    double dz = zi - x[3*j+2];
                    double r2 = dx*dx + dy*dy + dz*dz;
                    double v = pow(r2, -half_s);
                    double coef = s * v / r2;
                    if (comp) neumaier_add(&E, &Ec, v);
                    else E += v;
                    double fx = dx * coef, fy = dy * coef, fz = dz * coef;
                    gxi -= fx; gyi -= fy; gzi -= fz;
                    g[3*j] += fx; g[3*j+1] += fy; g[3*j+2] += fz;
                }
            }
        } else { /* Yukawa: exp(-kap * r) / r */
            for (int j = i + 1; j < N; j++) {
                double dx = xi - x[3*j];
                double dy = yi - x[3*j+1];
                double dz = zi - x[3*j+2];
                double r2 = dx*dx + dy*dy + dz*dz;
                if (rcut2 > 0.0 && r2 > rcut2) continue;
                double r = sqrt(r2);
                double ir = 1.0 / r;
                double v = exp(-kap * r) * ir;
                double coef = v * (kap * r + 1.0) / r2;
                if (comp) neumaier_add(&E, &Ec, v);
                else E += v;
                double fx = dx * coef, fy = dy * coef, fz = dz * coef;
                gxi -= fx; gyi -= fy; gzi -= fz;
                g[3*j] += fx; g[3*j+1] += fy; g[3*j+2] += fz;
            }
        }
        g[3*i] = gxi; g[3*i+1] = gyi; g[3*i+2] = gzi;
    }
    (void)half_sp2;

    /* Project gradient onto tangent space of S^2 */
    double ginf = 0.0;
    for (int i = 0; i < N; i++) {
        double xi = x[3*i], yi = x[3*i+1], zi = x[3*i+2];
        double dot = xi*g[3*i] + yi*g[3*i+1] + zi*g[3*i+2];
        double gxi = g[3*i] - dot*xi;
        double gyi = g[3*i+1] - dot*yi;
        double gzi = g[3*i+2] - dot*zi;
        g[3*i] = gxi; g[3*i+1] = gyi; g[3*i+2] = gzi;
        double a = fabs(gxi); if (a > ginf) ginf = a;
        a = fabs(gyi); if (a > ginf) ginf = a;
        a = fabs(gzi); if (a > ginf) ginf = a;
    }
    if (ginf_out) *ginf_out = ginf;
    P->evals++;
    return E + Ec;
}

static double dotv(int n, const double *a, const double *b) {
    double s = 0.0;
    for (int i = 0; i < n; i++) s += a[i] * b[i];
    return s;
}

/* Riemannian L-BFGS (transported softly by re-projecting onto tangent plane) + BB polish */
static void optimize(Prob *P, double *x, int max_lbfgs, int max_bb, double gtol,
                     double *E_out, double *ginf_out) {
    const int n = 3 * P->N;
    const int m = 10;
    double *g = (double *)malloc((size_t)n * sizeof(double));
    double *gnew = (double *)malloc((size_t)n * sizeof(double));
    double *xnew = (double *)malloc((size_t)n * sizeof(double));
    double *q = (double *)malloc((size_t)n * sizeof(double));
    double *d = (double *)malloc((size_t)n * sizeof(double));
    double *S = (double *)calloc((size_t)m * n, sizeof(double));
    double *Y = (double *)calloc((size_t)m * n, sizeof(double));
    double *rho = (double *)calloc((size_t)m, sizeof(double));
    double *alpha = (double *)calloc((size_t)m, sizeof(double));

    normalize_all(P->N, x);
    double ginf = 0.0;
    double E = eval_eg(P, x, g, &ginf);

    /* Estimate typical initial scale for safe first step */
    double ell = sqrt(4.0 * M_PI / P->N);
    double max_step = 0.15 * ell;

    int head = 0, hist = 0;
    for (int it = 0; it < max_lbfgs; it++) {
        if (ginf < gtol) break;
        memcpy(q, g, (size_t)n * sizeof(double));
        for (int k = hist - 1; k >= 0; k--) {
            int idx = (head - hist + k + m) % m;
            double a = rho[idx] * dotv(n, S + (size_t)idx * n, q);
            alpha[idx] = a;
            for (int i = 0; i < n; i++) q[i] -= a * Y[(size_t)idx * n + i];
        }
        double gamma = 1.0;
        if (hist > 0) {
            int last = (head - 1 + m) % m;
            double sy = dotv(n, S + (size_t)last * n, Y + (size_t)last * n);
            double yy = dotv(n, Y + (size_t)last * n, Y + (size_t)last * n);
            if (yy > 1e-30 && sy > 0.0) gamma = sy / yy;
        } else {
            /* Safe scaled steepest descent for step 0 */
            gamma = 0.05 * ell / (ginf + 1e-30);
        }
        for (int i = 0; i < n; i++) d[i] = gamma * q[i];
        for (int k = 0; k < hist; k++) {
            int idx = (head - hist + k + m) % m;
            double b = rho[idx] * dotv(n, Y + (size_t)idx * n, d);
            for (int i = 0; i < n; i++) d[i] += S[(size_t)idx * n + i] * (alpha[idx] - b);
        }
        for (int i = 0; i < n; i++) d[i] = -d[i];
        /* Project d to tangent plane */
        for (int i = 0; i < P->N; i++) {
            double dot = x[3*i]*d[3*i] + x[3*i+1]*d[3*i+1] + x[3*i+2]*d[3*i+2];
            d[3*i] -= dot * x[3*i]; d[3*i+1] -= dot * x[3*i+1]; d[3*i+2] -= dot * x[3*i+2];
        }
        double dg = dotv(n, d, g);
        if (dg >= 0.0) {
            /* Reset history */
            hist = 0;
            double scale = 0.05 * ell / (ginf + 1e-30);
            for (int i = 0; i < n; i++) d[i] = -scale * g[i];
            dg = dotv(n, d, g);
        }
        /* Clamp max per-particle step */
        double dmax = 0.0;
        for (int i = 0; i < P->N; i++) {
            double dn = sqrt(d[3*i]*d[3*i] + d[3*i+1]*d[3*i+1] + d[3*i+2]*d[3*i+2]);
            if (dn > dmax) dmax = dn;
        }
        double step = 1.0;
        if (dmax > max_step) step = max_step / dmax;

        /* Backtracking Armijo line search (with fallback to accept smaller gradient) */
        int accepted = 0;
        double Enew = E, ginf_new = ginf;
        for (int ls = 0; ls < 12; ls++) {
            for (int i = 0; i < n; i++) xnew[i] = x[i] + step * d[i];
            normalize_all(P->N, xnew);
            Enew = eval_eg(P, xnew, gnew, &ginf_new);
            if (Enew <= E + 1e-4 * step * dg || (Enew <= E + 1e-12 * fabs(E) && ginf_new < 0.99 * ginf)) {
                accepted = 1;
                break;
            }
            step *= 0.5;
        }
        if (!accepted) {
            /* Switch to BB polishing */
            break;
        }
        /* Compute s = xnew - x, y = gnew - g */
        double sy = 0.0, ss = 0.0;
        for (int i = 0; i < n; i++) {
            double si = xnew[i] - x[i];
            double yi = gnew[i] - g[i];
            S[(size_t)head * n + i] = si;
            Y[(size_t)head * n + i] = yi;
            sy += si * yi;
            ss += si * si;
        }
        if (sy > 1e-30 * ss && sy > 1e-30) {
            rho[head] = 1.0 / sy;
            head = (head + 1) % m;
            if (hist < m) hist++;
        } else {
            hist = 0;
        }
        memcpy(x, xnew, (size_t)n * sizeof(double));
        memcpy(g, gnew, (size_t)n * sizeof(double));
        E = Enew;
        ginf = ginf_new;
    }

    /* Gradient-only Barzilai-Borwein polishing (alternating BB1/BB2, handles E ~ 1e7 roundoff!) */
    double *xprev = (double *)malloc((size_t)n * sizeof(double));
    double *gprev = (double *)malloc((size_t)n * sizeof(double));
    double step_bb = 0.0;
    if (ginf > gtol && max_bb > 0) {
        /* Initial step from tiny probe along -g */
        double alpha0 = 1e-5 * ell / (ginf + 1e-30);
        for (int i = 0; i < n; i++) xnew[i] = x[i] - alpha0 * g[i];
        normalize_all(P->N, xnew);
        double gn = 0.0;
        double En = eval_eg(P, xnew, gnew, &gn);
        double sy = 0.0, ss = 0.0, yy = 0.0;
        for (int i = 0; i < n; i++) {
            double si = xnew[i] - x[i];
            double yi = gnew[i] - g[i];
            ss += si*si; sy += si*yi; yy += yi*yi;
        }
        step_bb = (sy > 0.0) ? ss / sy : alpha0;
        memcpy(xprev, x, (size_t)n * sizeof(double));
        memcpy(gprev, g, (size_t)n * sizeof(double));
        memcpy(x, xnew, (size_t)n * sizeof(double));
        memcpy(g, gnew, (size_t)n * sizeof(double));
        E = En; ginf = gn;

        double best_g = ginf;
        int stall = 0;
        for (int it = 0; it < max_bb; it++) {
            if (ginf < gtol) break;
            /* Clamp single step size */
            double a = step_bb;
            if (a * ginf > 0.02 * ell) a = 0.02 * ell / ginf;
            if (a <= 0.0 || !isfinite(a)) a = 1e-6 * ell / (ginf + 1e-30);
            for (int i = 0; i < n; i++) xnew[i] = x[i] - a * g[i];
            normalize_all(P->N, xnew);
            En = eval_eg(P, xnew, gnew, &gn);
            sy = 0.0; ss = 0.0; yy = 0.0;
            for (int i = 0; i < n; i++) {
                double si = xnew[i] - x[i];
                double yi = gnew[i] - g[i];
                ss += si*si; sy += si*yi; yy += yi*yi;
            }
            if (it % 2 == 0) {
                step_bb = (sy > 0.0) ? ss / sy : (yy > 0.0 ? sqrt(ss / yy) : a);
            } else {
                step_bb = (sy > 0.0 && yy > 0.0) ? sy / yy : a;
            }
            memcpy(xprev, x, (size_t)n * sizeof(double));
            memcpy(gprev, g, (size_t)n * sizeof(double));
            memcpy(x, xnew, (size_t)n * sizeof(double));
            memcpy(g, gnew, (size_t)n * sizeof(double));
            E = En; ginf = gn;
            if (ginf < best_g * 0.999) { best_g = ginf; stall = 0; }
            else { stall++; if (stall > 120) break; }
        }
    }

    /* Final compensated energy evaluation */
    int old_comp = P->use_comp;
    P->use_comp = 1;
    E = eval_eg(P, x, g, &ginf);
    P->use_comp = old_comp;
    *E_out = E;
    *ginf_out = ginf;

    free(g); free(gnew); free(xnew); free(q); free(d);
    free(S); free(Y); free(rho); free(alpha);
    free(xprev); free(gprev);
}

int main(int argc, char **argv) {
    if (argc < 7) {
        fprintf(stderr, "Usage: %s in.dat out.dat mode param max_lbfgs max_bb [gtol] [rcut]\n", argv[0]);
        fprintf(stderr, "  mode: log | coulomb | riesz | yukawa\n");
        return 1;
    }
    const char *in_path = argv[1];
    const char *out_path = argv[2];
    const char *mode_str = argv[3];
    double param = atof(argv[4]);
    int max_lbfgs = atoi(argv[5]);
    int max_bb = atoi(argv[6]);
    double gtol = (argc >= 8) ? atof(argv[7]) : 1e-8;
    double rcut = (argc >= 9) ? atof(argv[8]) : 0.0;

    int mode = -1;
    if (strcmp(mode_str, "log") == 0) mode = 0;
    else if (strcmp(mode_str, "coulomb") == 0) mode = 1;
    else if (strcmp(mode_str, "riesz") == 0) mode = 2;
    else if (strcmp(mode_str, "yukawa") == 0) mode = 3;
    else { fprintf(stderr, "Unknown mode: %s\n", mode_str); return 1; }

    FILE *fp = fopen(in_path, "r");
    if (!fp) { perror("open input"); return 1; }
    int cap = 1024, N = 0;
    double *x = (double *)malloc((size_t)3 * cap * sizeof(double));
    double a, b, c;
    while (fscanf(fp, "%lf %lf %lf", &a, &b, &c) == 3) {
        if (N >= cap) {
            cap *= 2;
            x = (double *)realloc(x, (size_t)3 * cap * sizeof(double));
        }
        x[3*N] = a; x[3*N+1] = b; x[3*N+2] = c;
        N++;
    }
    fclose(fp);

    Prob P;
    P.N = N;
    P.mode = mode;
    P.param = param;
    P.rcut2 = rcut * rcut;
    P.use_comp = (N >= 1500 && mode == 1) ? 1 : 0;
    P.evals = 0;

    /* Initial energy */
    double *g0 = (double *)malloc((size_t)3 * N * sizeof(double));
    double ginf0 = 0.0;
    P.use_comp = 1;
    double E0 = eval_eg(&P, x, g0, &ginf0);
    P.use_comp = 0;
    free(g0);

    double E1 = 0.0, ginf1 = 0.0;
    optimize(&P, x, max_lbfgs, max_bb, gtol, &E1, &ginf1);

    FILE *fo = fopen(out_path, "w");
    if (!fo) { perror("open output"); return 1; }
    for (int i = 0; i < N; i++) {
        fprintf(fo, "%.17e %.17e %.17e\n", x[3*i], x[3*i+1], x[3*i+2]);
    }
    fclose(fo);
    printf("N=%d mode=%s param=%.4f E0=%.12f g0=%.3e E=%.12f g=%.3e evals=%d\n",
           N, mode_str, param, E0, ginf0, E1, ginf1, P.evals);
    free(x);
    return 0;
}
