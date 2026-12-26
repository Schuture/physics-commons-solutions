#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PI 3.14159265358979323846
#define SQRT3 1.73205080756887729353
#define MAX_P 512

/* Gauss-Legendre nodes/weights on [-1, 1] via Newton-Raphson */
static void leggauss(int n, double *x, double *w) {
    int m = (n + 1) / 2;
    for (int i = 0; i < m; i++) {
        double z = cos(PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 50; it++) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; j++) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z;
            z = z1 - p1 / pp;
            if (fabs(z - z1) < 1e-15) break;
        }
        x[i] = -z;
        x[n - 1 - i] = z;
        double wi = 2.0 / ((1.0 - z * z) * pp * pp);
        w[i] = wi;
        w[n - 1 - i] = wi;
    }
}

static int cmp_double(const void *a, const void *b) {
    double da = *(const double *)a, db = *(const double *)b;
    return (da > db) - (da < db);
}

static int build_pgrid(double Lam, const double *breaks, int nb, int n_fine, int n_med, int n_coarse,
                       double *p_out, double *w_out) {
    double pts[32];
    int np = 0;
    pts[np++] = 0.0;
    pts[np++] = Lam;
    for (int i = 0; i < nb && np < 30; i++) {
        if (breaks[i] > 1e-6 && breaks[i] < Lam - 1e-6) pts[np++] = breaks[i];
    }
    qsort(pts, np, sizeof(double), cmp_double);
    /* deduplicate */
    int m = 1;
    for (int i = 1; i < np; i++) {
        if (pts[i] - pts[m - 1] > 1e-4) pts[m++] = pts[i];
    }
    double gx[64], gw[64];
    int idx = 0;
    for (int s = 0; s < m - 1; s++) {
        double a = pts[s], b = pts[s + 1];
        double span = b - a;
        int n = (span < 120.0) ? n_fine : ((span < 550.0) ? n_med : n_coarse);
        if (n > 64) n = 64;
        if (idx + n > MAX_P) n = MAX_P - idx;
        leggauss(n, gx, gw);
        double half = 0.5 * span, mid = 0.5 * (a + b);
        for (int k = 0; k < n; k++) {
            p_out[idx] = mid + half * gx[k];
            w_out[idx] = half * gw[k];
            idx++;
        }
    }
    return idx;
}

/* Cyclic Jacobi eigensolver for real symmetric N x N matrix (row-major).
   Returns eigenvalues in d[0..N-1] and eigenvectors as columns of V[i*N + j]. */
static void jacobi_sym(int n, double *A, double *d, double *V) {
    for (int i = 0; i < n; i++) {
        d[i] = A[i * n + i];
        for (int j = 0; j < n; j++) V[i * n + j] = (i == j) ? 1.0 : 0.0;
    }
    for (int sweep = 0; sweep < 20; sweep++) {
        double off = 0.0;
        for (int i = 0; i < n - 1; i++)
            for (int j = i + 1; j < n; j++)
                off += A[i * n + j] * A[i * n + j];
        if (off < 1e-22 * (1.0 + d[0] * d[0])) break;
        double thresh = (sweep < 3) ? (0.2 * sqrt(off) / (n * n)) : 0.0;
        for (int p = 0; p < n - 1; p++) {
            for (int q = p + 1; q < n; q++) {
                double apq = A[p * n + q];
                double aapq = fabs(apq);
                if (sweep >= 3 && aapq < 1e-15 * (fabs(d[p]) + fabs(d[q]) + 1e-30)) {
                    A[p * n + q] = 0.0;
                    A[q * n + p] = 0.0;
                    continue;
                }
                if (aapq <= thresh) continue;
                double h = d[q] - d[p];
                double t;
                if (fabs(h) + 1e16 * aapq == fabs(h)) {
                    t = apq / h;
                } else {
                    double theta = 0.5 * h / apq;
                    t = 1.0 / (fabs(theta) + sqrt(1.0 + theta * theta));
                    if (theta < 0.0) t = -t;
                }
                double c = 1.0 / sqrt(1.0 + t * t);
                double s = t * c;
                double tau = s / (1.0 + c);
                double ha = t * apq;
                d[p] -= ha;
                d[q] += ha;
                A[p * n + q] = 0.0;
                A[q * n + p] = 0.0;
                for (int r = 0; r < p; r++) {
                    double g = A[r * n + p], h2 = A[r * n + q];
                    A[r * n + p] = g - s * (h2 + g * tau);
                    A[r * n + q] = h2 + s * (g - h2 * tau);
                    A[p * n + r] = A[r * n + p];
                    A[q * n + r] = A[r * n + q];
                }
                for (int r = p + 1; r < q; r++) {
                    double g = A[p * n + r], h2 = A[r * n + q];
                    A[p * n + r] = g - s * (h2 + g * tau);
                    A[r * n + q] = h2 + s * (g - h2 * tau);
                    A[r * n + p] = A[p * n + r];
                    A[q * n + r] = A[r * n + q];
                }
                for (int r = q + 1; r < n; r++) {
                    double g = A[p * n + r], h2 = A[q * n + r];
                    A[p * n + r] = g - s * (h2 + g * tau);
                    A[q * n + r] = h2 + s * (g - h2 * tau);
                    A[r * n + p] = A[p * n + r];
                    A[r * n + q] = A[q * n + r];
                }
                for (int r = 0; r < n; r++) {
                    double g = V[r * n + p], h2 = V[r * n + q];
                    V[r * n + p] = g - s * (h2 + g * tau);
                    V[r * n + q] = h2 + s * (g - h2 * tau);
                }
            }
        }
    }
}

static inline void thermal_fn(double e, double T, double *fe, double *df, double *s_term) {
    double ae = fabs(e);
    if (T <= 1e-6) {
        *fe = ae;
        *df = (e >= 0.0) ? 1.0 : -1.0;
        *s_term = 0.0;
        return;
    }
    double x = ae / T;
    if (x > 40.0) {
        double ex = exp(-x);
        *fe = ae + 2.0 * T * ex;
        *df = (e >= 0.0) ? (1.0 - 2.0 * ex) : (-1.0 + 2.0 * ex);
        *s_term = 2.0 * (1.0 + x) * ex;
    } else {
        double ex = exp(-x);
        double lp = log1p(ex);
        *fe = ae + 2.0 * T * lp;
        *df = tanh(0.5 * e / T);
        *s_term = 2.0 * (lp + x * ex / (1.0 + ex));
    }
}

/* Accumulate 4x4 block contribution (factor 1.0 because M2 = -M1) */
static void accum_4x4(double p, double pref, double T,
                      double m1, double m2, double mu1, double mu2, double d,
                      int i1, int i2, int id, int imu1, int imu2,
                      double *Om, double *s_acc, double *dM, double *dD, double *dmu) {
    double A[16] = {0}, ev[4], V[16];
    A[0] = m1 - mu1; A[5] = -m1 - mu1; A[10] = mu2 + m2; A[15] = mu2 - m2;
    A[1] = A[4] = p; A[11] = A[14] = p;
    A[3] = A[12] = -d; A[6] = A[9] = d;
    if (fabs(d) < 1e-14) {
        /* Analytic fast path */
        double E1 = sqrt(p * p + m1 * m1), E2 = sqrt(p * p + m2 * m2);
        double e_arr[4] = {E1 - mu1, -E1 - mu1, E2 + mu2, -E2 + mu2};
        double dm1_arr[4] = {m1 / E1, -m1 / E1, 0, 0};
        double dm2_arr[4] = {0, 0, m2 / E2, -m2 / E2};
        double dmu1_arr[4] = {-1, -1, 0, 0};
        double dmu2_arr[4] = {0, 0, 1, 1};
        for (int k = 0; k < 4; k++) {
            double fe, df, st;
            thermal_fn(e_arr[k], T, &fe, &df, &st);
            *Om += pref * fe;
            *s_acc -= pref * st;
            double wt = pref * df;
            dM[i1] += wt * dm1_arr[k];
            dM[i2] += wt * dm2_arr[k];
            dmu[imu1] += wt * dmu1_arr[k];
            dmu[imu2] += wt * dmu2_arr[k];
        }
        return;
    }
    if (fabs(m1 - m2) < 1e-11) {
        /* Analytic 2SC-like equal-mass formula! */
        double E = sqrt(p * p + m1 * m1);
        double mub = 0.5 * (mu1 + mu2), dm = 0.5 * (mu2 - mu1);
        double ep = sqrt((E + mub) * (E + mub) + d * d);
        double em = sqrt((E - mub) * (E - mub) + d * d);
        double e_arr[4] = {em + dm, em - dm, ep + dm, ep - dm};
        /* Note: signs of e_arr: wait, e1 = +/- em + dm -> use |x| symmetry:
           M1 eigs are +em+dm, -em+dm, +ep+dm, -ep+dm! */
        e_arr[0] = em + dm; e_arr[1] = -em + dm; e_arr[2] = ep + dm; e_arr[3] = -ep + dm;
        double dep_dm = (E + mub) * (m1 / E) / ep;
        double dem_dm = (E - mub) * (m1 / E) / em;
        double dep_dmu = (E + mub) / ep;
        double dem_dmu = -(E - mub) / em;
        double dep_dd = d / ep, dem_dd = d / em;
        double df_e[4];
        for (int k = 0; k < 4; k++) {
            double fe, df, st;
            thermal_fn(e_arr[k], T, &fe, &df, &st);
            *Om += pref * fe;
            *s_acc -= pref * st;
            df_e[k] = pref * df;
        }
        double wm = df_e[0] - df_e[1];
        double wp = df_e[2] - df_e[3];
        double wd = df_e[0] + df_e[1] + df_e[2] + df_e[3];
        double dm_tot = wm * dem_dm + wp * dep_dm;
        dM[i1] += 0.5 * dm_tot;
        dM[i2] += 0.5 * dm_tot;
        double dmu_b = wm * dem_dmu + wp * dep_dmu;
        dmu[imu1] += 0.5 * dmu_b - 0.5 * wd;
        dmu[imu2] += 0.5 * dmu_b + 0.5 * wd;
        dD[id] += wm * dem_dd + wp * dep_dd;
        /* Fallback check for unequal m1, m2? No, fabs(m1-m2)<1e-11 handled here, else Jacobi! */
        return;
    }
    jacobi_sym(4, A, ev, V);
    for (int k = 0; k < 4; k++) {
        double fe, df, st;
        thermal_fn(ev[k], T, &fe, &df, &st);
        *Om += pref * fe;
        *s_acc -= pref * st;
        double wt = pref * df;
        double v0 = V[0 * 4 + k], v1 = V[1 * 4 + k], v2 = V[2 * 4 + k], v3 = V[3 * 4 + k];
        dM[i1] += wt * (v0 * v0 - v1 * v1);
        dM[i2] += wt * (v2 * v2 - v3 * v3);
        dmu[imu1] += wt * (-v0 * v0 - v1 * v1);
        dmu[imu2] += wt * (v2 * v2 + v3 * v3);
        dD[id] += wt * 2.0 * (-v0 * v3 + v1 * v2);
    }
}

/* Accumulate 12x12 block contribution (factor 0.5) */
static void accum_12x12(double p, double pref_full, double T,
                        double Mu, double Md, double Ms,
                        double mur, double mdg, double msb,
                        double D1, double D2, double D3,
                        double *Om, double *s_acc, double *dM, double *dD, double *dmu) {
    /* If D1==0 && D2==0, decomposes into 4x4 (ur, dg, D3) + unpaired sb! */
    if (fabs(D1) < 1e-14 && fabs(D2) < 1e-14) {
        accum_4x4(p, pref_full, T, Mu, Md, mur, mdg, D3, 0, 1, 2, 0, 4, Om, s_acc, dM, dD, dmu);
        double Es = sqrt(p * p + Ms * Ms);
        double es_arr[2] = {Es - msb, Es + msb};
        for (int k = 0; k < 2; k++) {
            double fe, df, st;
            thermal_fn(es_arr[k], T, &fe, &df, &st);
            *Om += pref_full * fe;
            *s_acc -= pref_full * st;
            double wt = pref_full * df;
            dM[2] += wt * (Ms / Es);
            dmu[8] += wt * ((k == 0) ? -1.0 : 1.0);
        }
        return;
    }
    double pref = 0.5 * pref_full;
    double A[144];
    memset(A, 0, sizeof(A));
    double ev[12], V[144];
    /* u_r (0..3) */
    A[0 * 12 + 0] = -Mu - mur; A[1 * 12 + 1] = Mu - mur;
    A[2 * 12 + 2] = mur - Mu;  A[3 * 12 + 3] = mur + Mu;
    A[0 * 12 + 1] = A[1 * 12 + 0] = p; A[2 * 12 + 3] = A[3 * 12 + 2] = p;
    /* d_g (4..7) */
    A[4 * 12 + 4] = -Md - mdg; A[5 * 12 + 5] = Md - mdg;
    A[6 * 12 + 6] = mdg - Md;  A[7 * 12 + 7] = mdg + Md;
    A[4 * 12 + 5] = A[5 * 12 + 4] = p; A[6 * 12 + 7] = A[7 * 12 + 6] = p;
    /* s_b (8..11) */
    A[8 * 12 + 8] = -Ms - msb; A[9 * 12 + 9] = Ms - msb;
    A[10 * 12 + 10] = msb - Ms; A[11 * 12 + 11] = msb + Ms;
    A[8 * 12 + 9] = A[9 * 12 + 8] = p; A[10 * 12 + 11] = A[11 * 12 + 10] = p;
    /* D3 (ur, dg) */
    A[0 * 12 + 7] = A[7 * 12 + 0] = -D3; A[1 * 12 + 6] = A[6 * 12 + 1] = D3;
    A[2 * 12 + 5] = A[5 * 12 + 2] = D3;  A[3 * 12 + 4] = A[4 * 12 + 3] = -D3;
    /* D2 (ur, sb) */
    A[0 * 12 + 11] = A[11 * 12 + 0] = -D2; A[1 * 12 + 10] = A[10 * 12 + 1] = D2;
    A[2 * 12 + 9]  = A[9 * 12 + 2]  = D2;  A[3 * 12 + 8]  = A[8 * 12 + 3]  = -D2;
    /* D1 (dg, sb) */
    A[4 * 12 + 11] = A[11 * 12 + 4] = -D1; A[5 * 12 + 10] = A[10 * 12 + 5] = D1;
    A[6 * 12 + 9]  = A[9 * 12 + 6]  = D1;  A[7 * 12 + 8]  = A[8 * 12 + 7]  = -D1;

    jacobi_sym(12, A, ev, V);
    for (int k = 0; k < 12; k++) {
        double fe, df, st;
        thermal_fn(ev[k], T, &fe, &df, &st);
        *Om += pref * fe;
        *s_acc -= pref * st;
        double wt = pref * df;
        double v[12];
        for (int r = 0; r < 12; r++) v[r] = V[r * 12 + k];
        dM[0] += wt * (-v[0]*v[0] + v[1]*v[1] - v[2]*v[2] + v[3]*v[3]);
        dmu[0] += wt * (-v[0]*v[0] - v[1]*v[1] + v[2]*v[2] + v[3]*v[3]);
        dM[1] += wt * (-v[4]*v[4] + v[5]*v[5] - v[6]*v[6] + v[7]*v[7]);
        dmu[4] += wt * (-v[4]*v[4] - v[5]*v[5] + v[6]*v[6] + v[7]*v[7]);
        dM[2] += wt * (-v[8]*v[8] + v[9]*v[9] - v[10]*v[10] + v[11]*v[11]);
        dmu[8] += wt * (-v[8]*v[8] - v[9]*v[9] + v[10]*v[10] + v[11]*v[11]);
        dD[2] += wt * 2.0 * (-v[0]*v[7] + v[1]*v[6] + v[2]*v[5] - v[3]*v[4]);
        dD[1] += wt * 2.0 * (-v[0]*v[11] + v[1]*v[10] + v[2]*v[9] - v[3]*v[8]);
        dD[0] += wt * 2.0 * (-v[4]*v[11] + v[5]*v[10] + v[6]*v[9] - v[7]*v[8]);
    }
}

/* Note: verify accum_4x4 fast path when m1==m2 and d!=0:
   M1 has (0,0)=m-mu1, (1,1)=-m-mu1, (2,2)=mu2+m, (3,3)=mu2-m,
   (0,1)=p, (2,3)=p, (0,3)=-d, (1,2)=d.
   Wait: check if M1's exact eigs equal +/- sqrt((E +/- mub)^2 + d^2) + dm!
   Actually we verify this in test! */

void njl_eval_loop(double Lp, double lam_ratio, int scheme, /* 0=sharp, 1=rg_min */
                   double mu_q, double mu_Q, double mu_3, double mu_8, double T,
                   const double *M, const double *D,
                   int n_fine, int n_med, int n_coarse,
                   double *Om_out, double *s_out, double *dM_out, double *dD_out, double *dmu_out) {
    double Lam = (scheme == 0) ? Lp : lam_ratio * Lp;
    double mc[3] = {mu_3 + mu_8 / SQRT3, -mu_3 + mu_8 / SQRT3, -2.0 * mu_8 / SQRT3};
    double mf[3] = {mu_q + (2.0 / 3.0) * mu_Q, mu_q - (1.0 / 3.0) * mu_Q, mu_q - (1.0 / 3.0) * mu_Q};
    double mur = mf[0] + mc[0], mug = mf[0] + mc[1], mub = mf[0] + mc[2];
    double mdr = mf[1] + mc[0], mdg = mf[1] + mc[1], mdb = mf[1] + mc[2];
    double msr = mf[2] + mc[0], msg = mf[2] + mc[1], msb = mf[2] + mc[2];

    double breaks[16];
    int nb = 0;
    if (scheme == 1) breaks[nb++] = Lp;
    breaks[nb++] = 1500.0;
    double w_sm = (T > 8.0) ? (4.0 * T) : 32.0;
    double mu_min = mf[0], mu_max = mf[0];
    if (mf[1] < mu_min) mu_min = mf[1];
    if (mf[1] > mu_max) mu_max = mf[1];
    breaks[nb++] = mu_min - w_sm;
    breaks[nb++] = mu_min;
    breaks[nb++] = mu_max;
    breaks[nb++] = mu_max + w_sm;
    if (mu_min > 80.0 && scheme == 1) breaks[nb++] = 350.0;

    double p[MAX_P], w[MAX_P];
    int np = build_pgrid(Lam, breaks, nb, n_fine, n_med, n_coarse, p, w);

    double Om = 0.0, s_acc = 0.0;
    double dM[3] = {0}, dD[3] = {0}, dmu[9] = {0};

    double inv2pi2 = 1.0 / (2.0 * PI * PI);
    int all_zero_D = (fabs(D[0]) < 1e-14 && fabs(D[1]) < 1e-14 && fabs(D[2]) < 1e-14);
    for (int i = 0; i < np; i++) {
        double pi = p[i];
        double pref = -inv2pi2 * w[i] * pi * pi;
        if (all_zero_D) {
            /* Ultra-fast unpaired path */
            for (int f = 0; f < 3; f++) {
                double Mf = M[f];
                double E = sqrt(pi * pi + Mf * Mf);
                for (int c = 0; c < 3; c++) {
                    double mu = mf[f] + mc[c];
                    double fe1, df1, st1, fe2, df2, st2;
                    thermal_fn(E - mu, T, &fe1, &df1, &st1);
                    thermal_fn(E + mu, T, &fe2, &df2, &st2);
                    Om += pref * (fe1 + fe2);
                    s_acc -= pref * (st1 + st2);
                    dM[f] += pref * (df1 + df2) * (Mf / E);
                    dmu[f * 3 + c] += pref * (-df1 + df2);
                }
            }
            if (scheme == 1 && pi > Lp) {
                double dMv[3] = {0};
                double prefv = -pref;
                for (int f = 0; f < 3; f++) {
                    double Mf = M[f];
                    double E = sqrt(pi * pi + Mf * Mf);
                    Om += prefv * 6.0 * E;
                    dM[f] += prefv * 6.0 * (Mf / E);
                }
                (void)dMv;
            }
            continue;
        }
        /* Paired path */
        accum_4x4(pi, pref, T, M[1], M[0], mdr, mug, D[2], 1, 0, 2, 3, 1, &Om, &s_acc, dM, dD, dmu);
        accum_4x4(pi, pref, T, M[2], M[0], msr, mub, D[1], 2, 0, 1, 6, 2, &Om, &s_acc, dM, dD, dmu);
        accum_4x4(pi, pref, T, M[2], M[1], msg, mdb, D[0], 2, 1, 0, 7, 5, &Om, &s_acc, dM, dD, dmu);
        accum_12x12(pi, pref, T, M[0], M[1], M[2], mur, mdg, msb, D[0], D[1], D[2], &Om, &s_acc, dM, dD, dmu);

        if (scheme == 1 && pi > Lp) {
            double prefv = -pref;
            double dummy_s = 0.0, dummy_mu[9] = {0};
            accum_4x4(pi, prefv, 0.0, M[1], M[0], 0.0, 0.0, D[2], 1, 0, 2, 3, 1, &Om, &dummy_s, dM, dD, dummy_mu);
            accum_4x4(pi, prefv, 0.0, M[2], M[0], 0.0, 0.0, D[1], 2, 0, 1, 6, 2, &Om, &dummy_s, dM, dD, dummy_mu);
            accum_4x4(pi, prefv, 0.0, M[2], M[1], 0.0, 0.0, D[0], 2, 1, 0, 7, 5, &Om, &dummy_s, dM, dD, dummy_mu);
            accum_12x12(pi, prefv, 0.0, M[0], M[1], M[2], 0.0, 0.0, 0.0, D[0], D[1], D[2], &Om, &dummy_s, dM, dD, dummy_mu);
        }
    }

    if (scheme == 1 && !all_zero_D) {
        double c = (1.0 / (PI * PI)) * log(lam_ratio);
        double a3 = 0.25 * (mur + mdg) * (mur + mdg) + 0.25 * (mug + mdr) * (mug + mdr);
        double a2 = 0.25 * (mur + msb) * (mur + msb) + 0.25 * (mub + msr) * (mub + msr);
        double a1 = 0.25 * (mdg + msb) * (mdg + msb) + 0.25 * (mdb + msg) * (mdb + msg);
        Om += c * (a3 * D[2] * D[2] + a2 * D[1] * D[1] + a1 * D[0] * D[0]);
        dD[2] += c * 2.0 * a3 * D[2];
        dD[1] += c * 2.0 * a2 * D[1];
        dD[0] += c * 2.0 * a1 * D[0];
        dmu[0] += c * (0.5 * (mur + mdg) * D[2] * D[2] + 0.5 * (mur + msb) * D[1] * D[1]);
        dmu[1] += c * (0.5 * (mug + mdr) * D[2] * D[2]);
        dmu[2] += c * (0.5 * (mub + msr) * D[1] * D[1]);
        dmu[3] += c * (0.5 * (mug + mdr) * D[2] * D[2]);
        dmu[4] += c * (0.5 * (mur + mdg) * D[2] * D[2] + 0.5 * (mdg + msb) * D[0] * D[0]);
        dmu[5] += c * (0.5 * (mdb + msg) * D[0] * D[0]);
        dmu[6] += c * (0.5 * (mub + msr) * D[1] * D[1]);
        dmu[7] += c * (0.5 * (mdb + msg) * D[0] * D[0]);
        dmu[8] += c * (0.5 * (mur + msb) * D[1] * D[1] + 0.5 * (mdg + msb) * D[0] * D[0]);
    }

    *Om_out = Om;
    *s_out = s_acc;
    for (int i = 0; i < 3; i++) { dM_out[i] = dM[i]; dD_out[i] = dD[i]; }
    for (int i = 0; i < 9; i++) dmu_out[i] = dmu[i];
}

/* Simple Gaussian elimination for small linear system A x = b (n <= 8) */
static int solve_lin(int n, double *A, double *b, double *x) {
    double M[8][9];
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) M[i][j] = A[i * n + j];
        M[i][n] = b[i];
    }
    for (int k = 0; k < n; k++) {
        int piv = k;
        double mx = fabs(M[k][k]);
        for (int i = k + 1; i < n; i++) {
            if (fabs(M[i][k]) > mx) { mx = fabs(M[i][k]); piv = i; }
        }
        if (mx < 1e-18) return 0;
        if (piv != k) {
            for (int j = k; j <= n; j++) {
                double tmp = M[k][j]; M[k][j] = M[piv][j]; M[piv][j] = tmp;
            }
        }
        for (int i = k + 1; i < n; i++) {
            double f = M[i][k] / M[k][k];
            for (int j = k; j <= n; j++) M[i][j] -= f * M[k][j];
        }
    }
    for (int i = n - 1; i >= 0; i--) {
        double s = M[i][n];
        for (int j = i + 1; j < n; j++) s -= M[i][j] * x[j];
        x[i] = s / M[i][i];
    }
    return 1;
}

static void eval_res(int phase, int neutral_color,
                     double Lp, double mud, double ms, double GL2, double KL5, double H_over_G,
                     double lam_ratio, int scheme, double mu_q, double mu_Q, double T,
                     int nf, int nm, int nc,
                     const double *x, double *r, double *Om_tot, double *s_tot, double *nq_out, double *nQ_out) {
    double G = GL2 / (Lp * Lp);
    double K = KL5 / (Lp * Lp * Lp * Lp * Lp);
    double H = H_over_G * G;
    double m[3] = {mud, mud, ms};
    double M[3] = {x[0], x[1], x[2]};
    double D[3] = {0, 0, 0};
    double mu3 = 0.0, mu8 = 0.0;
    if (phase == 1) { /* 2SC: D3, exact SU(2)_rg => mu3=0, solve (M0,M1,M2,D3,mu8)! */
        D[2] = x[3];
        if (neutral_color) { mu3 = 0.0; mu8 = x[4]; }
    } else if (phase == 2) { /* CFL: D1, D2, D3 */
        D[0] = x[3]; D[1] = x[4]; D[2] = x[5];
        if (neutral_color) { mu3 = x[6]; mu8 = x[7]; }
    } else if (phase == 3) { /* dSC: D1, D3 */
        D[0] = x[3]; D[2] = x[4];
        if (neutral_color) { mu3 = x[5]; mu8 = x[6]; }
    } else if (phase == 4) { /* sSC: D1, D2 */
        D[0] = x[3]; D[1] = x[4];
        if (neutral_color) { mu3 = x[5]; mu8 = x[6]; }
    }

    double Om_loop, s_loop, phi[3], dD[3], dmu[9];
    njl_eval_loop(Lp, lam_ratio, scheme, mu_q, mu_Q, mu3, mu8, T, M, D, nf, nm, nc,
                  &Om_loop, &s_loop, phi, dD, dmu);

    r[0] = M[0] - (m[0] - 4.0 * G * phi[0] + 2.0 * K * phi[1] * phi[2]);
    r[1] = M[1] - (m[1] - 4.0 * G * phi[1] + 2.0 * K * phi[0] * phi[2]);
    r[2] = M[2] - (m[2] - 4.0 * G * phi[2] + 2.0 * K * phi[0] * phi[1]);
    double n3 = -(dmu[0] - dmu[1] + dmu[3] - dmu[4] + dmu[6] - dmu[7]);
    double n8 = -(dmu[0] + dmu[1] - 2.0 * dmu[2] + dmu[3] + dmu[4] - 2.0 * dmu[5] + dmu[6] + dmu[7] - 2.0 * dmu[8]) / SQRT3;

    if (phase == 1) {
        r[3] = D[2] + 2.0 * H * dD[2];
        if (neutral_color) { r[4] = n8 * 1e-4; }
    } else if (phase == 2) {
        r[3] = D[0] + 2.0 * H * dD[0];
        r[4] = D[1] + 2.0 * H * dD[1];
        r[5] = D[2] + 2.0 * H * dD[2];
        if (neutral_color) { r[6] = n3 * 1e-4; r[7] = n8 * 1e-4; }
    } else if (phase == 3) {
        r[3] = D[0] + 2.0 * H * dD[0];
        r[4] = D[2] + 2.0 * H * dD[2];
        if (neutral_color) { r[5] = n3 * 1e-4; r[6] = n8 * 1e-4; }
    } else if (phase == 4) {
        r[3] = D[0] + 2.0 * H * dD[0];
        r[4] = D[1] + 2.0 * H * dD[1];
        if (neutral_color) { r[5] = n3 * 1e-4; r[6] = n8 * 1e-4; }
    }

    if (Om_tot) {
        double V = 2.0 * G * (phi[0]*phi[0] + phi[1]*phi[1] + phi[2]*phi[2]) - 4.0 * K * phi[0]*phi[1]*phi[2];
        if (H > 0.0) V += (D[0]*D[0] + D[1]*D[1] + D[2]*D[2]) / (4.0 * H);
        *Om_tot = V + Om_loop;
        *s_tot = s_loop;
        double nq = 0.0;
        for (int i = 0; i < 9; i++) nq -= dmu[i];
        double nQ = -((2.0/3.0)*(dmu[0]+dmu[1]+dmu[2]) - (1.0/3.0)*(dmu[3]+dmu[4]+dmu[5]) - (1.0/3.0)*(dmu[6]+dmu[7]+dmu[8]));
        *nq_out = nq;
        *nQ_out = nQ;
    }
}

/* Solve stationary point via damped Newton with adaptive Jacobian.
   out = [Om, s, nq, nQ, M0, M1, M2, D0, D1, D2, mu3, mu8, max_res, ok] (14 doubles) */
int njl_solve(int phase, int neutral_color,
              double Lp, double mud, double ms, double GL2, double KL5, double H_over_G,
              double lam_ratio, int scheme, double mu_q, double mu_Q, double T,
              int nf, int nm, int nc, double tol, int max_iter,
              const double *x_init, double *out) {
    int dim = 3;
    if (phase == 1) dim = neutral_color ? 5 : 4;
    else if (phase == 2) dim = neutral_color ? 8 : 6;
    else if (phase == 3 || phase == 4) dim = neutral_color ? 7 : 5;

    double x[8], r[8], rp[8], J[64], dx[8], xn[8], rn[8];
    for (int i = 0; i < dim; i++) x[i] = x_init[i];

    int ok = 0;
    double norm = 1e30;
    for (int it = 0; it < max_iter; it++) {
        eval_res(phase, neutral_color, Lp, mud, ms, GL2, KL5, H_over_G, lam_ratio, scheme,
                 mu_q, mu_Q, T, nf, nm, nc, x, r, NULL, NULL, NULL, NULL);
        norm = 0.0;
        double n2 = 0.0;
        for (int i = 0; i < dim; i++) {
            if (fabs(r[i]) > norm) norm = fabs(r[i]);
            n2 += r[i] * r[i];
        }
        if (norm < tol) { ok = 1; break; }
        /* Finite-difference Jacobian of exact analytic residual */
        for (int j = 0; j < dim; j++) {
            double h = 1e-4 * (1.0 + fabs(x[j]));
            double xsave = x[j];
            x[j] = xsave + h;
            eval_res(phase, neutral_color, Lp, mud, ms, GL2, KL5, H_over_G, lam_ratio, scheme,
                     mu_q, mu_Q, T, nf, nm, nc, x, rp, NULL, NULL, NULL, NULL);
            x[j] = xsave;
            for (int i = 0; i < dim; i++) J[i * dim + j] = (rp[i] - r[i]) / h;
        }
        double rhs[8];
        for (int i = 0; i < dim; i++) rhs[i] = -r[i];
        if (!solve_lin(dim, J, rhs, dx)) {
            /* Add small Levenberg-Marquardt damping */
            for (int i = 0; i < dim; i++) J[i * dim + i] += 1e-4;
            if (!solve_lin(dim, J, rhs, dx)) break;
        }
        /* Clamp huge steps */
        double max_step = 0.0;
        for (int i = 0; i < dim; i++) if (fabs(dx[i]) > max_step) max_step = fabs(dx[i]);
        double scale = (max_step > 120.0) ? (120.0 / max_step) : 1.0;

        /* Backtracking line search */
        double alpha = scale;
        int accepted = 0;
        for (int ls = 0; ls < 12; ls++) {
            for (int i = 0; i < dim; i++) {
                xn[i] = x[i] + alpha * dx[i];
                if (i < 3 && xn[i] < 0.0) xn[i] = fabs(xn[i]) * 0.5 + 0.1;
                if (i >= 3 && ((phase == 1 && i == 3) || (phase == 2 && i < 6) || ((phase == 3 || phase == 4) && i < 5))) {
                    if (xn[i] < 0.0) xn[i] = fabs(xn[i]) * 0.5;
                }
            }
            eval_res(phase, neutral_color, Lp, mud, ms, GL2, KL5, H_over_G, lam_ratio, scheme,
                     mu_q, mu_Q, T, nf, nm, nc, xn, rn, NULL, NULL, NULL, NULL);
            double n2_new = 0.0;
            for (int i = 0; i < dim; i++) n2_new += rn[i] * rn[i];
            if (n2_new < n2 || n2_new < tol * tol) {
                for (int i = 0; i < dim; i++) x[i] = xn[i];
                accepted = 1;
                break;
            }
            alpha *= 0.5;
        }
        if (!accepted) {
            /* take small damped step */
            for (int i = 0; i < dim; i++) {
                xn[i] = x[i] + 0.05 * scale * dx[i];
                if (i < 3 && xn[i] < 0.0) xn[i] = 0.5;
                x[i] = xn[i];
            }
        }
    }
    double Om, s, nq, nQ;
    eval_res(phase, neutral_color, Lp, mud, ms, GL2, KL5, H_over_G, lam_ratio, scheme,
             mu_q, mu_Q, T, nf, nm, nc, x, r, &Om, &s, &nq, &nQ);
    norm = 0.0;
    for (int i = 0; i < dim; i++) if (fabs(r[i]) > norm) norm = fabs(r[i]);
    if (norm < tol) ok = 1;

    double M[3] = {x[0], x[1], x[2]}, D[3] = {0, 0, 0}, mu3 = 0.0, mu8 = 0.0;
    if (phase == 1) { D[2] = fabs(x[3]); if (neutral_color) { mu3 = 0.0; mu8 = x[4]; } }
    else if (phase == 2) { D[0] = fabs(x[3]); D[1] = fabs(x[4]); D[2] = fabs(x[5]); if (neutral_color) { mu3 = x[6]; mu8 = x[7]; } }
    else if (phase == 3) { D[0] = fabs(x[3]); D[2] = fabs(x[4]); if (neutral_color) { mu3 = x[5]; mu8 = x[6]; } }
    else if (phase == 4) { D[0] = fabs(x[3]); D[1] = fabs(x[4]); if (neutral_color) { mu3 = x[5]; mu8 = x[6]; } }

    out[0] = Om; out[1] = s; out[2] = nq; out[3] = nQ;
    out[4] = M[0]; out[5] = M[1]; out[6] = M[2];
    out[7] = D[0]; out[8] = D[1]; out[9] = D[2];
    out[10] = mu3; out[11] = mu8; out[12] = norm; out[13] = (double)ok;
    return ok;
}
