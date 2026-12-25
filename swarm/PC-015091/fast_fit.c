/*
 * Fast 1-core binary-output triangle-network local model fitter (ca, cb, cg <= 6).
 * Minimizes L = 1/8 * sum_{k=0..6} (E_k(q,r,s,X,Y,Z) - E_tgt_k)^2
 * over q in Delta_{ca-1}, r in Delta_{cb-1}, s in Delta_{cg-1},
 * and X in [-1,1]^{cb x cg}, Y in [-1,1]^{cg x ca}, Z in [-1,1]^{ca x cb}
 * using Spectral Projected Gradient (Barzilai-Borwein + nonmonotone Armijo)
 * with exact Duchi simplex projection and box clipping!
 *
 * Usage:
 *   ./fast_fit fit <ca> <cb> <cg> <n_restarts> <max_iter> <seed> <E0> ... <E6>
 *   ./fast_fit scan <targets_file> <n_restarts> <max_iter> <seed>
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXC 6
#define MAXP (3*MAXC + 3*MAXC*MAXC)

/* xorshift64* PRNG */
static uint64_t rng_state;
static inline uint64_t rng_u64(void) {
    uint64_t x = rng_state;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    rng_state = x;
    return x * 0x2545F4914F6CDD1DULL;
}
static inline double rng_u01(void) {
    return (rng_u64() >> 11) * (1.0 / 9007199254740992.0);
}
static inline double rng_unif(double a, double b) {
    return a + (b - a) * rng_u01();
}

/* Exact Euclidean projection onto probability simplex of size n (n <= 6). */
static void proj_simplex(const double *v, double *out, int n) {
    double u[MAXC];
    for (int i = 0; i < n; i++) u[i] = v[i];
    /* Insertion sort descending */
    for (int i = 1; i < n; i++) {
        double key = u[i];
        int j = i - 1;
        while (j >= 0 && u[j] < key) { u[j+1] = u[j]; j--; }
        u[j+1] = key;
    }
    double cssv = 0.0, theta = 0.0;
    int rho = 0;
    for (int i = 0; i < n; i++) {
        cssv += u[i];
        double t = (cssv - 1.0) / (i + 1);
        if (u[i] - t > 0.0) { rho = i; theta = t; }
    }
    for (int i = 0; i < n; i++) {
        double val = v[i] - theta;
        out[i] = val > 0.0 ? val : 0.0;
    }
}

static inline void project_all(const double *x, double *out, int ca, int cb, int cg) {
    int n1 = ca, n2 = ca + cb, n3 = ca + cb + cg;
    int nxyz = cb*cg + cg*ca + ca*cb;
    proj_simplex(x, out, ca);
    proj_simplex(x + n1, out + n1, cb);
    proj_simplex(x + n2, out + n2, cg);
    for (int i = 0; i < nxyz; i++) {
        double v = x[n3 + i];
        if (v < -1.0) v = -1.0;
        else if (v > 1.0) v = 1.0;
        out[n3 + i] = v;
    }
}

static double eval_fg(const double *x, double *g, double *E_out,
                      int ca, int cb, int cg, const double *E_tgt, int need_grad) {
    const double *q = x;
    const double *r = x + ca;
    const double *s = x + ca + cb;
    int n3 = ca + cb + cg;
    const double *X = x + n3;
    const double *Y = X + cb * cg;
    const double *Z = Y + cg * ca;

    double Xs[MAXC] = {0}, rX[MAXC] = {0};
    double Yq[MAXC] = {0}, sY[MAXC] = {0};
    double Zr[MAXC] = {0}, qZ[MAXC] = {0};

    for (int b = 0; b < cb; b++) {
        double sum = 0.0, rb = r[b];
        for (int k = 0; k < cg; k++) {
            double xbk = X[b*cg + k];
            sum += xbk * s[k];
            rX[k] += rb * xbk;
        }
        Xs[b] = sum;
    }
    for (int k = 0; k < cg; k++) {
        double sum = 0.0, sk = s[k];
        for (int a = 0; a < ca; a++) {
            double yka = Y[k*ca + a];
            sum += yka * q[a];
            sY[a] += sk * yka;
        }
        Yq[k] = sum;
    }
    for (int a = 0; a < ca; a++) {
        double sum = 0.0, qa = q[a];
        for (int b = 0; b < cb; b++) {
            double zab = Z[a*cb + b];
            sum += zab * r[b];
            qZ[b] += qa * zab;
        }
        Zr[a] = sum;
    }

    double eA = 0.0, eB = 0.0, eC = 0.0;
    double eAB = 0.0, eBC = 0.0, eAC = 0.0;
    for (int b = 0; b < cb; b++) { eA += r[b] * Xs[b]; eAC += r[b] * Xs[b] * qZ[b]; }
    for (int k = 0; k < cg; k++) { eB += s[k] * Yq[k]; eAB += s[k] * rX[k] * Yq[k]; }
    for (int a = 0; a < ca; a++) { eC += q[a] * Zr[a]; eBC += q[a] * sY[a] * Zr[a]; }

    /* XY[b,a] = sum_k r[b] X[b,k] s[k] Y[k,a] */
    double XY[MAXC][MAXC];
    for (int b = 0; b < cb; b++) {
        double rb = r[b];
        for (int a = 0; a < ca; a++) {
            double sum = 0.0;
            for (int k = 0; k < cg; k++) sum += X[b*cg + k] * (s[k] * Y[k*ca + a]);
            XY[b][a] = rb * sum;
        }
    }
    double eABC = 0.0;
    for (int a = 0; a < ca; a++) {
        double sum = 0.0;
        for (int b = 0; b < cb; b++) sum += Z[a*cb + b] * XY[b][a];
        eABC += q[a] * sum;
    }

    double E[7] = {eA, eB, eC, eAB, eBC, eAC, eABC};
    if (E_out) for (int i = 0; i < 7; i++) E_out[i] = E[i];

    double loss = 0.0, d[7];
    for (int i = 0; i < 7; i++) {
        double df = E[i] - E_tgt[i];
        loss += df * df;
        d[i] = 0.25 * df;
    }
    loss *= 0.125;
    if (!need_grad) return loss;

    double YZ[MAXC][MAXC], ZX[MAXC][MAXC];
    for (int k = 0; k < cg; k++) {
        double sk = s[k];
        for (int b = 0; b < cb; b++) {
            double sum = 0.0;
            for (int a = 0; a < ca; a++) sum += Y[k*ca + a] * (q[a] * Z[a*cb + b]);
            YZ[k][b] = sk * sum;
        }
    }
    for (int a = 0; a < ca; a++) {
        double qa = q[a];
        for (int k = 0; k < cg; k++) {
            double sum = 0.0;
            for (int b = 0; b < cb; b++) sum += Z[a*cb + b] * (r[b] * X[b*cg + k]);
            ZX[a][k] = qa * sum;
        }
    }

    double *gq = g;
    double *gr = g + ca;
    double *gs = g + ca + cb;
    double *gX = g + n3;
    double *gY = gX + cb * cg;
    double *gZ = gY + cg * ca;

    for (int a = 0; a < ca; a++) {
        double t3 = 0.0, t5 = 0.0, t6 = 0.0;
        for (int k = 0; k < cg; k++) t3 += (s[k] * rX[k]) * Y[k*ca + a];
        for (int b = 0; b < cb; b++) {
            t5 += Z[a*cb + b] * (r[b] * Xs[b]);
            t6 += Z[a*cb + b] * XY[b][a];
        }
        gq[a] = d[1]*sY[a] + d[2]*Zr[a] + d[3]*t3 + d[4]*sY[a]*Zr[a] + d[5]*t5 + d[6]*t6;
    }
    for (int b = 0; b < cb; b++) {
        double t3 = 0.0, t4 = 0.0, t6 = 0.0;
        for (int k = 0; k < cg; k++) {
            t3 += X[b*cg + k] * (s[k] * Yq[k]);
            t6 += X[b*cg + k] * YZ[k][b];
        }
        for (int a = 0; a < ca; a++) t4 += (q[a] * sY[a]) * Z[a*cb + b];
        gr[b] = d[0]*Xs[b] + d[2]*qZ[b] + d[3]*t3 + d[4]*t4 + d[5]*Xs[b]*qZ[b] + d[6]*t6;
    }
    for (int k = 0; k < cg; k++) {
        double t4 = 0.0, t5 = 0.0, t6 = 0.0;
        for (int a = 0; a < ca; a++) {
            t4 += Y[k*ca + a] * (q[a] * Zr[a]);
            t6 += Y[k*ca + a] * ZX[a][k];
        }
        for (int b = 0; b < cb; b++) t5 += (r[b] * qZ[b]) * X[b*cg + k];
        gs[k] = d[0]*rX[k] + d[1]*Yq[k] + d[3]*rX[k]*Yq[k] + d[4]*t4 + d[5]*t5 + d[6]*t6;
    }

    for (int b = 0; b < cb; b++) {
        double rb = r[b];
        double d05 = d[0] + d[5]*qZ[b];
        for (int k = 0; k < cg; k++) {
            gX[b*cg + k] = rb * (s[k] * (d05 + d[3]*Yq[k]) + d[6]*YZ[k][b]);
        }
    }
    for (int k = 0; k < cg; k++) {
        double sk = s[k];
        double d13 = d[1] + d[3]*rX[k];
        for (int a = 0; a < ca; a++) {
            gY[k*ca + a] = sk * (q[a] * (d13 + d[4]*Zr[a]) + d[6]*ZX[a][k]);
        }
    }
    for (int a = 0; a < ca; a++) {
        double qa = q[a];
        double d24 = d[2] + d[4]*sY[a];
        for (int b = 0; b < cb; b++) {
            gZ[a*cb + b] = qa * (r[b] * (d24 + d[5]*Xs[b]) + d[6]*XY[b][a]);
        }
    }
    return loss;
}

static void init_point(double *x, int ca, int cb, int cg, int mode) {
    int n3 = ca + cb + cg;
    int nxyz = cb*cg + cg*ca + ca*cb;
    double raw[MAXC];
    /* Dirichlet(1) or Dirichlet(0.5) via -log(u) */
    double expo = (mode % 4 == 0) ? 1.5 : 1.0;
    for (int seg = 0; seg < 3; seg++) {
        int c = (seg == 0) ? ca : (seg == 1 ? cb : cg);
        int off = (seg == 0) ? 0 : (seg == 1 ? ca : ca + cb);
        double sum = 0.0;
        for (int i = 0; i < c; i++) {
            double u = rng_u01();
            if (u < 1e-12) u = 1e-12;
            raw[i] = pow(-log(u), expo);
            sum += raw[i];
        }
        for (int i = 0; i < c; i++) x[off + i] = raw[i] / sum;
    }
    int m = mode % 3;
    if (m == 0) {
        for (int i = 0; i < nxyz; i++) x[n3 + i] = rng_unif(-1.0, 1.0);
    } else if (m == 1) {
        for (int i = 0; i < nxyz; i++) x[n3 + i] = (rng_u01() < 0.5 ? -1.0 : 1.0) * rng_unif(0.6, 1.0);
    } else {
        for (int i = 0; i < nxyz; i++) x[n3 + i] = (rng_u01() < 0.5 ? -1.0 : 1.0);
    }
}

/* Spectral Projected Gradient (Birgin-Martinez-Raydan 2000) */
static double spg_solve(double *x, int ca, int cb, int cg, const double *E_tgt, int max_iter, double tol_loss) {
    int n = ca + cb + cg + cb*cg + cg*ca + ca*cb;
    double g[MAXP], x_new[MAXP], g_new[MAXP], d[MAXP], tmp[MAXP];
    double fhist[10];
    int mhist = 10;

    double f = eval_fg(x, g, NULL, ca, cb, cg, E_tgt, 1);
    for (int i = 0; i < mhist; i++) fhist[i] = f;
    double alpha = 1.0;

    for (int it = 0; it < max_iter; it++) {
        if (f < tol_loss) break;
        /* d = P(x - alpha * g) - x */
        for (int i = 0; i < n; i++) tmp[i] = x[i] - alpha * g[i];
        project_all(tmp, d, ca, cb, cg);
        double gd = 0.0, dnorm = 0.0;
        for (int i = 0; i < n; i++) {
            d[i] -= x[i];
            gd += g[i] * d[i];
            dnorm += fabs(d[i]);
        }
        /* Check optimality using step=1 */
        if (dnorm < 1e-13 * (1.0 + alpha)) {
            for (int i = 0; i < n; i++) tmp[i] = x[i] - g[i];
            project_all(tmp, tmp, ca, cb, cg);
            double pg = 0.0;
            for (int i = 0; i < n; i++) {
                double df = fabs(tmp[i] - x[i]);
                if (df > pg) pg = df;
            }
            if (pg < 1e-11) break;
        }
        if (gd >= 0.0) {
            alpha = 1.0;
            for (int i = 0; i < n; i++) tmp[i] = x[i] - g[i];
            project_all(tmp, d, ca, cb, cg);
            gd = 0.0;
            for (int i = 0; i < n; i++) { d[i] -= x[i]; gd += g[i] * d[i]; }
            if (gd >= -1e-22) break;
        }

        double fmax = fhist[0];
        for (int i = 1; i < mhist; i++) if (fhist[i] > fmax) fmax = fhist[i];

        double lam = 1.0;
        double f_new = f;
        int ok = 0;
        for (int ls = 0; ls < 18; ls++) {
            for (int i = 0; i < n; i++) x_new[i] = x[i] + lam * d[i];
            f_new = eval_fg(x_new, g_new, NULL, ca, cb, cg, E_tgt, 0);
            if (f_new <= fmax + 1e-4 * lam * gd) { ok = 1; break; }
            double lam_t = -0.5 * lam * lam * gd / (f_new - f - lam * gd + 1e-30);
            if (lam_t >= 0.1 * lam && lam_t <= 0.9 * lam) lam = lam_t;
            else lam *= 0.5;
        }
        if (!ok) {
            /* Try direct small steepest step */
            break;
        }
        eval_fg(x_new, g_new, NULL, ca, cb, cg, E_tgt, 1);

        double sty = 0.0, sts = 0.0, yty = 0.0;
        for (int i = 0; i < n; i++) {
            double si = x_new[i] - x[i];
            double yi = g_new[i] - g[i];
            sts += si * si;
            sty += si * yi;
            yty += yi * yi;
            x[i] = x_new[i];
            g[i] = g_new[i];
        }
        f = f_new;
        fhist[it % mhist] = f;

        if (sty <= 1e-24) {
            alpha = 1e4;
        } else if (it & 1) {
            alpha = sts / sty;
        } else {
            alpha = sty / (yty + 1e-30);
        }
        if (alpha < 1e-8) alpha = 1e-8;
        else if (alpha > 1e8) alpha = 1e8;
    }
    return f;
}

static double fit_best(int ca, int cb, int cg, const double *E_tgt, int n_restarts, int max_iter,
                       double tol_stop, double *best_x_out) {
    int n = ca + cb + cg + cb*cg + cg*ca + ca*cb;
    double best_f = 1e30, x[MAXP], best_x[MAXP];
    for (int r = 0; r < n_restarts; r++) {
        init_point(x, ca, cb, cg, r);
        double f = spg_solve(x, ca, cb, cg, E_tgt, max_iter, tol_stop);
        if (f < best_f) {
            best_f = f;
            memcpy(best_x, x, n * sizeof(double));
            if (best_f < tol_stop) break;
        }
    }
    if (best_x_out) memcpy(best_x_out, best_x, n * sizeof(double));
    return best_f;
}

static double min_prob(const double *E) {
    double mp = 1e9;
    double s[2] = {1.0, -1.0};
    for (int ia = 0; ia < 2; ia++)
        for (int ib = 0; ib < 2; ib++)
            for (int ic = 0; ic < 2; ic++) {
                double a = s[ia], b = s[ib], c = s[ic];
                double p = 0.125 * (1.0 + E[0]*a + E[1]*b + E[2]*c
                                    + E[3]*a*b + E[4]*b*c + E[5]*a*c + E[6]*a*b*c);
                if (p < mp) mp = p;
            }
    return mp;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "Usage: %s fit ca cb cg n_restarts max_iter seed E0..E6\n", argv[0]);
        fprintf(stderr, "   or: %s scan targets_file n_restarts max_iter seed [ca cb cg]\n", argv[0]);
        return 1;
    }
    if (strcmp(argv[1], "fit") == 0) {
        if (argc < 15) return 1;
        int ca = atoi(argv[2]), cb = atoi(argv[3]), cg = atoi(argv[4]);
        int nr = atoi(argv[5]), mi = atoi(argv[6]);
        rng_state = strtoull(argv[7], NULL, 10) | 1ULL;
        double E_tgt[7], best_x[MAXP], E_got[7];
        for (int i = 0; i < 7; i++) E_tgt[i] = atof(argv[8 + i]);
        double f = fit_best(ca, cb, cg, E_tgt, nr, mi, 1e-18, best_x);
        eval_fg(best_x, NULL, E_got, ca, cb, cg, E_tgt, 0);
        printf("loss=%.12e dist=%.10f minp=%.6f\n", f, sqrt(f), min_prob(E_got));
        printf("E_got:");
        for (int i = 0; i < 7; i++) printf(" %.12f", E_got[i]);
        printf("\n");
        int n = ca + cb + cg + cb*cg + cg*ca + ca*cb;
        printf("x:");
        for (int i = 0; i < n; i++) printf(" %.12f", best_x[i]);
        printf("\n");
        return 0;
    } else if (strcmp(argv[1], "scan") == 0) {
        const char *fname = argv[2];
        int nr = atoi(argv[3]), mi = atoi(argv[4]);
        rng_state = strtoull(argv[5], NULL, 10) | 1ULL;
        FILE *fp = fopen(fname, "r");
        if (!fp) { perror("fopen"); return 1; }
        char name[128];
        double E_tgt[7], x6[MAXP], E6[7];
        int idx = 0, n_nl = 0;
        while (fscanf(fp, "%127s %lf %lf %lf %lf %lf %lf %lf",
                      name, &E_tgt[0], &E_tgt[1], &E_tgt[2], &E_tgt[3],
                      &E_tgt[4], &E_tgt[5], &E_tgt[6]) == 8) {
            idx++;
            double f3 = fit_best(3, 3, 3, E_tgt, nr, mi, 1e-10, NULL);
            double d3 = sqrt(f3);
            if (d3 < 3e-4) continue;
            n_nl++;
            double f4 = fit_best(4, 4, 4, E_tgt, nr, mi, 1e-10, NULL);
            double f5 = fit_best(5, 5, 5, E_tgt, nr, mi, 1e-10, NULL);
            double f6 = fit_best(6, 6, 6, E_tgt, nr, mi, 1e-10, x6);
            double d4 = sqrt(f4), d5 = sqrt(f5), d6 = sqrt(f6);
            if (d3 - d4 > 5e-5 || d4 - d5 > 5e-5 || d5 - d6 > 5e-5) {
                eval_fg(x6, NULL, E6, 6, 6, 6, E_tgt, 0);
                printf("CAND %-20s d3=%.7f d4=%.7f d5=%.7f d6=%.7f | 3-4=%+.2e 4-5=%+.2e 5-6=%+.2e minp6=%.5f\n",
                       name, d3, d4, d5, d6, d3-d4, d4-d5, d5-d6, min_prob(E6));
                fflush(stdout);
            }
        }
        fclose(fp);
        printf("SCAN_DONE total=%d nonlocal=%d\n", idx, n_nl);
        return 0;
    } else if (strcmp(argv[1], "minimax") == 0) {
        /* Adversarial pursuit: maximize dist(P in L_{cbig}, L_{csmall}).
         * Usage: ./fast_fit minimax ca1 cb1 cg1 ca0 cb0 cg0 n_trials n_steps nr_small seed
         */
        int ca1 = atoi(argv[2]), cb1 = atoi(argv[3]), cg1 = atoi(argv[4]);
        int ca0 = atoi(argv[5]), cb0 = atoi(argv[6]), cg0 = atoi(argv[7]);
        int n_trials = atoi(argv[8]), n_steps = atoi(argv[9]), nr_sm = atoi(argv[10]);
        rng_state = strtoull(argv[11], NULL, 10) | 1ULL;
        int n1 = ca1 + cb1 + cg1 + cb1*cg1 + cg1*ca1 + ca1*cb1;
        double best_dist = 0.0, best_E[7] = {0}, best_x[MAXP] = {0};
        double x[MAXP], x_sm[MAXP], E_big[7], E_sm[7], g_x[MAXP], tmp[MAXP];
        for (int t = 0; t < n_trials; t++) {
            init_point(x, ca1, cb1, cg1, t);
            double step = 0.35;
            for (int st = 0; st < n_steps; st++) {
                eval_fg(x, NULL, E_big, ca1, cb1, cg1, E_big, 0);
                double f_sm = fit_best(ca0, cb0, cg0, E_big, nr_sm, 350, 1e-12, x_sm);
                double d_sm = sqrt(f_sm);
                if (d_sm > best_dist && d_sm > 1e-4) {
                    /* Verify with 6x restarts! */
                    double f_chk = fit_best(ca0, cb0, cg0, E_big, nr_sm * 6, 600, 1e-13, x_sm);
                    double d_chk = sqrt(f_chk);
                    if (d_chk > best_dist) {
                        best_dist = d_chk;
                        memcpy(best_E, E_big, 7*sizeof(double));
                        memcpy(best_x, x, n1*sizeof(double));
                        printf("  [t=%d s=%d] (%d%d%d) vs (%d%d%d): dist=%.7f minp=%.5f\n",
                               t, st, ca1, cb1, cg1, ca0, cb0, cg0, best_dist, min_prob(best_E));
                        fflush(stdout);
                    }
                }
                eval_fg(x_sm, NULL, E_sm, ca0, cb0, cg0, E_big, 0);
                /* Move x to INCREASE ||E(x) - E_sm||^2! Gradient of ||E(x)-E_sm||^2/8 is g_x;
                 * evaluate eval_fg(x, g_x, ..., E_sm, 1) and step along +g_x, then project! */
                eval_fg(x, g_x, NULL, ca1, cb1, cg1, E_sm, 1);
                double ng = 0.0;
                for (int i = 0; i < n1; i++) ng += g_x[i] * g_x[i];
                ng = sqrt(ng);
                if (ng < 1e-10) {
                    for (int i = 0; i < n1; i++) tmp[i] = x[i] + step * rng_unif(-1.0, 1.0);
                } else {
                    for (int i = 0; i < n1; i++) tmp[i] = x[i] + step * g_x[i] / ng;
                }
                project_all(tmp, x, ca1, cb1, cg1);
                step *= 0.96;
            }
        }
        printf("MINIMAX_DONE (%d%d%d) vs (%d%d%d): best_dist=%.8f minp=%.5f\n",
               ca1, cb1, cg1, ca0, cb0, cg0, best_dist, min_prob(best_E));
        printf("BEST_E:");
        for (int i = 0; i < 7; i++) printf(" %.10f", best_E[i]);
        printf("\nBEST_X:");
        for (int i = 0; i < n1; i++) printf(" %.10f", best_x[i]);
        printf("\n");
        return 0;
    }
    return 1;
}
