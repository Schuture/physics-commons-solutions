/*
 * Exact O(1/N) static transverse chi_T^(1)(q) and longitudinal chi^(1)(q)
 * response functions of the 3D unitary (and BCS/BEC) Sp(2N) Fermi gas at T = 0.
 *
 * Units: hbar = m = 1. At unitarity: mu = 1, inv_a = 0, Delta_0 = alpha = 1.162200561796...
 *
 * Key features in v3:
 *   - Merged transverse kernel (mode 0 A||x and mode 1 A||y in one pass, 2x faster)
 *   - Real 2x2 Nambu algebra + py -> -py symmetry (phi in [0, pi])
 *   - Two-center partition-of-unity fermion grid (smooth at all K)
 *   - High-res 1D M0 grid (np1d=80, nct1d=40) eliminating high-K quadrature noise
 *   - 3-panel K grid: [0, K_ir] + [K_ir, 5.0] + [5.0, K_max] resolving Goldstone IR (K~q)
 *   - Exact causal A_+ subtraction (transverse) and exact J2/J3_1/J3_2 A_ref (longitudinal)
 *   - Shifted-grid eval_f1_thermo matching VSR2007 Eqs. (1.2), (1.4), (3.35), (3.36) to 4 digits
 *   - Optional mode 'dyn' deferred to separate check script; this computes exact static response.
 *
 * Compile: gcc -O3 -Wall -march=native -o calc_1overN_v3 calc_1overN_v3.c -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct { double complex m[2][2]; } Mat2;
typedef struct { double a, b, c, d; } RMat2;

static inline RMat2 rmul(RMat2 A, RMat2 B) {
    RMat2 C = {
        A.a*B.a + A.b*B.c, A.a*B.b + A.b*B.d,
        A.c*B.a + A.d*B.c, A.c*B.b + A.d*B.d
    };
    return C;
}

static inline void tr_tau(RMat2 A, RMat2 B, double *t00, double *t11, double *it01, double *it10) {
    double ad = A.a * B.d, da = A.d * B.a, bb = A.b * B.b, cc = A.c * B.c;
    *t00  = ad + da + bb + cc;
    *t11  = ad + da - bb - cc;
    *it01 = da - ad + cc - bb;
    *it10 = ad - da + cc - bb;
}

static inline double complex mat2_tr_mul(Mat2 A, Mat2 B) {
    return A.m[0][0]*B.m[0][0] + A.m[0][1]*B.m[1][0]
         + A.m[1][0]*B.m[0][1] + A.m[1][1]*B.m[1][1];
}

static inline Mat2 mat2_mul(Mat2 A, Mat2 B) {
    Mat2 C;
    C.m[0][0] = A.m[0][0]*B.m[0][0] + A.m[0][1]*B.m[1][0];
    C.m[0][1] = A.m[0][0]*B.m[0][1] + A.m[0][1]*B.m[1][1];
    C.m[1][0] = A.m[1][0]*B.m[0][0] + A.m[1][1]*B.m[1][0];
    C.m[1][1] = A.m[1][0]*B.m[0][1] + A.m[1][1]*B.m[1][1];
    return C;
}

static inline Mat2 mat2_inv(Mat2 A) {
    double complex det = A.m[0][0]*A.m[1][1] - A.m[0][1]*A.m[1][0];
    double complex id = 1.0 / det;
    Mat2 R;
    R.m[0][0] =  A.m[1][1] * id;
    R.m[0][1] = -A.m[0][1] * id;
    R.m[1][0] = -A.m[1][0] * id;
    R.m[1][1] =  A.m[0][0] * id;
    return R;
}

static void leggauss(int n, double *x, double *w) {
    int m = (n + 1) / 2;
    for (int i = 0; i < m; i++) {
        double z = cos(M_PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int iter = 0; iter < 100; iter++) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; j++) {
                double p3 = p2; p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z;
            z = z1 - p1 / pp;
            if (fabs(z - z1) < 1e-15) break;
        }
        x[i] = -z; x[n - 1 - i] = z;
        double wi = 2.0 / ((1.0 - z * z) * pp * pp);
        w[i] = wi; w[n - 1 - i] = wi;
    }
}

static inline double complex I3_val(int s0, double complex z0,
                                    int s1, double complex z1,
                                    int s2, double complex z2) {
    int nU = (s0 < 0) + (s1 < 0) + (s2 < 0);
    if (nU == 0 || nU == 3) return 0.0;
    double complex U[2], L[2];
    int iu = 0, il = 0;
    if (s0 < 0) U[iu++] = z0; else L[il++] = z0;
    if (s1 < 0) U[iu++] = z1; else L[il++] = z1;
    if (s2 < 0) U[iu++] = z2; else L[il++] = z2;
    if (nU == 1) return -1.0 / ((L[0] - U[0]) * (L[1] - U[0]));
    return 1.0 / ((L[0] - U[0]) * (L[0] - U[1]));
}

static inline double complex I4_val(int s0, double complex z0,
                                    int s1, double complex z1,
                                    int s2, double complex z2,
                                    int s3, double complex z3) {
    int nU = (s0 < 0) + (s1 < 0) + (s2 < 0) + (s3 < 0);
    if (nU == 0 || nU == 4) return 0.0;
    double complex U[3], L[3];
    int iu = 0, il = 0;
    if (s0 < 0) U[iu++] = z0; else L[il++] = z0;
    if (s1 < 0) U[iu++] = z1; else L[il++] = z1;
    if (s2 < 0) U[iu++] = z2; else L[il++] = z2;
    if (s3 < 0) U[iu++] = z3; else L[il++] = z3;
    if (nU == 1) return -1.0 / ((L[0] - U[0]) * (L[1] - U[0]) * (L[2] - U[0]));
    if (nU == 3) return -1.0 / ((L[0] - U[0]) * (L[0] - U[1]) * (L[0] - U[2]));
    double complex a1 = U[0], a2 = U[1], b1 = L[0], b2 = L[1];
    return (b1 + b2 - a1 - a2) / ((b1 - a1) * (b2 - a1) * (b1 - a2) * (b2 - a2));
}

typedef struct { double E; RMat2 P[2]; } PropP;

static inline PropP make_propP(double vx, double vy, double vz, double mu, double D) {
    double xi = 0.5 * (vx*vx + vy*vy + vz*vz) - mu;
    double E = sqrt(xi*xi + D*D);
    double h3 = xi / E, h1 = -D / E;
    PropP p;
    p.E = E;
    p.P[0] = (RMat2){ 0.5*(1.0 - h3), -0.5*h1, -0.5*h1, 0.5*(1.0 + h3) };
    p.P[1] = (RMat2){ 0.5*(1.0 + h3),  0.5*h1,  0.5*h1, 0.5*(1.0 - h3) };
    return p;
}

typedef struct {
    int n_p, n_ct, n_phi;
    double *p, *wp;
    double *ct, *wct;
    double *cphi, *sphi;
    double dphi;
    int n_p1d, n_ct1d;
    double *p1d, *wp1d, *ct1d, *wct1d;
    double fx[16], fw[16];
} FermGrid;

static FermGrid build_ferm_grid(int np1, int np2, int nct, int nphi, double p_split,
                                int np1d, int nct1d) {
    FermGrid g;
    g.n_p = np1 + np2; g.n_ct = nct; g.n_phi = nphi;
    g.p = malloc(g.n_p * sizeof(double));
    g.wp = malloc(g.n_p * sizeof(double));
    double *t = malloc((np1 > np2 ? np1 : np2) * sizeof(double));
    double *w = malloc((np1 > np2 ? np1 : np2) * sizeof(double));
    leggauss(np1, t, w);
    for (int i = 0; i < np1; i++) {
        double p = 0.5 * p_split * (t[i] + 1.0);
        double dp = 0.5 * p_split * w[i];
        g.p[i] = p;
        g.wp[i] = p * p * dp / (4.0 * M_PI * M_PI);
    }
    leggauss(np2, t, w);
    for (int i = 0; i < np2; i++) {
        double y = 0.5 * (t[i] + 1.0) / p_split;
        double p = 1.0 / y;
        double dp = (0.5 / p_split) / (y * y) * w[i];
        g.p[np1 + i] = p;
        g.wp[np1 + i] = p * p * dp / (4.0 * M_PI * M_PI);
    }
    g.ct = malloc(nct * sizeof(double));
    g.wct = malloc(nct * sizeof(double));
    leggauss(nct, g.ct, g.wct);
    g.cphi = malloc(nphi * sizeof(double));
    g.sphi = malloc(nphi * sizeof(double));
    g.dphi = 1.0 / nphi;
    for (int i = 0; i < nphi; i++) {
        double phi = (i + 0.5) * (M_PI / nphi);
        g.cphi[i] = cos(phi);
        g.sphi[i] = sin(phi);
    }
    g.n_p1d = 2 * np1d; g.n_ct1d = nct1d;
    g.p1d = malloc(g.n_p1d * sizeof(double));
    g.wp1d = malloc(g.n_p1d * sizeof(double));
    double *t1 = malloc((np1d > nct1d ? np1d : nct1d) * sizeof(double));
    double *w1 = malloc((np1d > nct1d ? np1d : nct1d) * sizeof(double));
    leggauss(np1d, t1, w1);
    for (int i = 0; i < np1d; i++) {
        double p = 0.5 * p_split * (t1[i] + 1.0);
        double dp = 0.5 * p_split * w1[i];
        g.p1d[i] = p; g.wp1d[i] = p * p * dp / (4.0 * M_PI * M_PI);
        double y = 0.5 * (t1[i] + 1.0) / p_split;
        double q = 1.0 / y;
        double dq = (0.5 / p_split) / (y * y) * w1[i];
        g.p1d[np1d + i] = q; g.wp1d[np1d + i] = q * q * dq / (4.0 * M_PI * M_PI);
    }
    g.ct1d = malloc(nct1d * sizeof(double));
    g.wct1d = malloc(nct1d * sizeof(double));
    leggauss(nct1d, g.ct1d, g.wct1d);
    double tf[16], wf[16];
    leggauss(16, tf, wf);
    for (int i = 0; i < 16; i++) { g.fx[i] = 0.5*(tf[i]+1.0); g.fw[i] = 0.5*wf[i]; }
    free(t); free(w); free(t1); free(w1);
    return g;
}

static void free_ferm_grid(FermGrid *g) {
    free(g->p); free(g->wp); free(g->ct); free(g->wct);
    free(g->cphi); free(g->sphi);
    free(g->p1d); free(g->wp1d); free(g->ct1d); free(g->wct1d);
}

static double gap_rhs(double mu, double D, double inv_a) {
    double t[160], w[160];
    leggauss(160, t, w);
    double s = 0.0, ps = 4.0;
    for (int i = 0; i < 160; i++) {
        double p = 0.5 * ps * (t[i] + 1.0), dp = 0.5 * ps * w[i];
        double xi = 0.5 * p * p - mu, E = sqrt(xi*xi + D*D);
        s += dp * (p*p / (2.0*E) - 1.0);
        double y = 0.5 * (t[i] + 1.0) / ps, dy = 0.5 / ps * w[i];
        double q = 1.0 / y, xq = 0.5*q*q - mu, Eq = sqrt(xq*xq + D*D);
        s += dy / (y*y) * (q*q / (2.0*Eq) - 1.0);
    }
    return s / (2.0 * M_PI * M_PI) + inv_a / (4.0 * M_PI);
}

static void solve_bcs_gen(double mu, double inv_a, double *D_out, double *n0_out, double *xi0_out, double *c0_out) {
    double lo = 1e-5, hi = 30.0;
    for (int it = 0; it < 120; it++) {
        double mid = 0.5 * (lo + hi);
        if (gap_rhs(mu, mid, inv_a) > 0) lo = mid; else hi = mid;
    }
    double D = 0.5 * (lo + hi);
    double t[160], w[160];
    leggauss(160, t, w);
    double n0 = 0.0, ps = 4.0;
    for (int i = 0; i < 160; i++) {
        double p = 0.5 * ps * (t[i] + 1.0), dp = 0.5 * ps * w[i];
        double xi = 0.5*p*p - mu, E = sqrt(xi*xi + D*D);
        double emx = (xi > 0) ? D*D/(E+xi) : E - xi;
        n0 += dp * p*p * emx / E;
        double y = 0.5 * (t[i] + 1.0) / ps, dy = 0.5 / ps * w[i];
        double q = 1.0/y, xq = 0.5*q*q - mu, Eq = sqrt(xq*xq + D*D);
        double emxq = (xq > 0) ? D*D/(Eq+xq) : Eq - xq;
        n0 += dy / (y*y) * q*q * emxq / Eq;
    }
    n0 /= (2.0 * M_PI * M_PI);
    double kF = pow(3.0 * M_PI * M_PI * n0, 1.0/3.0);
    double eF = 0.5 * kF * kF;
    double xi0 = mu / eF;
    double c0 = (mu > 0) ? pow(2.0, 2.5) / (15.0 * M_PI * M_PI * pow(xi0, 1.5)) : 0.0;
    *D_out = D; *n0_out = n0; *xi0_out = xi0; *c0_out = c0;
}

/* Exact shifted M0(K, iW) and A_+(K, iW) (two-center off if K < 2, on if K >= 2) */
static void eval_M0(double K, double W, double mu, double D, double inv_a, const FermGrid *g,
                    Mat2 *M0, double complex *Ap_out) {
    double complex z = 0.25 * K * K - I * W;
    double complex sqz = csqrt(z);
    int shift = (cabs(z) > 0.5);
    double complex Aref = -inv_a / (4.0 * M_PI) + (shift
        ? (sqz / (4.0 * M_PI) - mu / (4.0 * M_PI * sqz))
        : (sqz / (4.0 * M_PI)));
    double complex sumAp = 0.0, sumAm = 0.0;
    double sumB = 0.0;
    int tc = (K >= 2.0);
    for (int ip = 0; ip < g->n_p1d; ip++) {
        double p = g->p1d[ip], wp = g->wp1d[ip];
        double ep = 0.5 * p * p, xp = ep - mu;
        double Ep = sqrt(xp*xp + D*D);
        double emx_p = (xp > 0) ? D*D/(Ep+xp) : Ep - xp;
        double vp2 = 0.5 * emx_p / Ep;
        double uvp = 0.5 * D / Ep;
        double dEp = emx_p - mu;
        double p4 = p*p*p*p;
        for (int ic = 0; ic < g->n_ct1d; ic++) {
            double q2 = p*p + K*K - 2.0*p*K*g->ct1d[ic];
            double wt = wp * g->wct1d[ic];
            if (tc) { double q4 = q2*q2; wt *= (2.0 * q4 / (p4 + q4)); }
            double eq = 0.5 * q2, xq = eq - mu;
            double Eq = sqrt(xq*xq + D*D);
            double emx_q = (xq > 0) ? D*D/(Eq+xq) : Eq - xq;
            double vq2 = 0.5 * emx_q / Eq;
            double uvq = 0.5 * D / Eq;
            double dEq = emx_q - mu;
            double complex S0 = ep + eq - I * W;
            double complex SE = Ep + Eq - I * W;
            double complex invSE = 1.0 / SE;
            double complex fAp;
            if (shift) {
                double complex invS0 = 1.0 / S0;
                if (tc) {
                    fAp = (emx_p + emx_q) * invS0 * invSE
                        + 2.0 * mu * (dEp + dEq) * invS0 * invS0 * invSE
                        + (vp2 + vq2 - vp2 * vq2) * invSE;
                } else {
                    fAp = 2.0 * emx_p * invS0 * invSE
                        + 4.0 * mu * dEp * invS0 * invS0 * invSE
                        + (2.0 * vp2 - vp2 * vq2) * invSE;
                }
            } else {
                if (tc) fAp = (dEp + dEq) / S0 * invSE + (vp2 + vq2 - vp2 * vq2) * invSE;
                else    fAp = 2.0 * dEp / S0 * invSE + (2.0 * vp2 - vp2 * vq2) * invSE;
            }
            sumAp += wt * fAp;
            sumAm += -wt * vp2 * vq2 * conj(invSE);
            sumB  += wt * uvp * uvq * 2.0 * creal(invSE);
        }
    }
    double complex Ap = Aref + sumAp;
    double complex A = Ap + sumAm;
    M0->m[0][0] = 2.0 * (creal(A) + sumB);
    M0->m[1][1] = 2.0 * (creal(A) - sumB);
    M0->m[0][1] = 2.0 * cimag(A);
    M0->m[1][0] = -M0->m[0][1];
    if (Ap_out) *Ap_out = Ap;
}

/* Shifted (single-center) M0 for exact f1 thermodynamics (validated to 4 digits vs VSR2007) */
static void eval_M0_1c(double K, double W, double mu, double D, double inv_a, const FermGrid *g,
                       double *det_out, double *detap_out) {
    double complex z = 0.25 * K * K - I * W;
    double complex sqz = csqrt(z);
    int shift = (cabs(z) > 0.5);
    double complex Aref = -inv_a / (4.0 * M_PI) + (shift
        ? (sqz / (4.0 * M_PI) - mu / (4.0 * M_PI * sqz))
        : (sqz / (4.0 * M_PI)));
    double complex sumAp = 0.0, sumAm = 0.0;
    double sumB = 0.0;
    for (int ip = 0; ip < g->n_p1d; ip++) {
        double p = g->p1d[ip], wp = g->wp1d[ip];
        double ep = 0.5 * p * p, xp = ep - mu;
        double Ep = sqrt(xp*xp + D*D);
        double emx_p = (xp > 0) ? D*D/(Ep+xp) : Ep - xp;
        double vp2 = 0.5 * emx_p / Ep;
        double uvp = 0.5 * D / Ep;
        double dEp = emx_p - mu;
        for (int ic = 0; ic < g->n_ct1d; ic++) {
            double wt = wp * g->wct1d[ic];
            double q2 = p*p + K*K - 2.0*p*K*g->ct1d[ic];
            double eq = 0.5 * q2, xq = eq - mu;
            double Eq = sqrt(xq*xq + D*D);
            double emx_q = (xq > 0) ? D*D/(Eq+xq) : Eq - xq;
            double vq2 = 0.5 * emx_q / Eq;
            double uvq = 0.5 * D / Eq;
            double complex S0 = ep + eq - I * W;
            double complex SE = Ep + Eq - I * W;
            double complex invSE = 1.0 / SE;
            double complex fAp;
            if (shift) {
                double complex invS0 = 1.0 / S0;
                fAp = 2.0 * emx_p * invS0 * invSE
                    + 4.0 * mu * dEp * invS0 * invS0 * invSE
                    + (2.0 * vp2 - vp2 * vq2) * invSE;
            } else {
                fAp = 2.0 * dEp / S0 * invSE + (2.0 * vp2 - vp2 * vq2) * invSE;
            }
            sumAp += wt * fAp;
            sumAm += -wt * vp2 * vq2 * conj(invSE);
            sumB  += wt * uvp * uvq * 2.0 * creal(invSE);
        }
    }
    double complex Ap = Aref + sumAp;
    double complex A = Ap + sumAm;
    double ar = creal(A), ai = cimag(A), apr = creal(Ap), api = cimag(Ap);
    *det_out   = 4.0 * (ar*ar + ai*ai - sumB*sumB);
    *detap_out = 4.0 * (apr*apr + api*api);
}

static inline double complex J2_ana(double complex a, double complex b, double q) {
    double complex sq = csqrt(a) + csqrt(b);
    if (fabs(q) < 1e-8) return 1.0 / (4.0 * M_PI * sq);
    return catan(q / (2.0 * sq)) / (2.0 * M_PI * q);
}

static inline double complex J3_1_ana(double complex a, double complex b, double q) {
    double complex sqa = csqrt(a), sq = sqa + csqrt(b);
    return 1.0 / (2.0 * M_PI * sqa * (4.0 * sq * sq + q * q));
}

static void eval_Aref_TB(double Kx, double Kz, double W, double q, double mu_ref, double inv_a,
                         const FermGrid *g,
                         double complex *Aref_out, double complex *Tref_out, double complex *Bref_out) {
    double K2 = Kx*Kx + Kz*Kz;
    double Kpz = Kz + q, Kmz = Kz - q;
    double complex a  = 0.25 * K2 - 2.0 * mu_ref - I * W;
    double complex bp = 0.25 * (Kx*Kx + Kpz*Kpz) - 2.0 * mu_ref - I * W;
    double complex bm = 0.25 * (Kx*Kx + Kmz*Kmz) - 2.0 * mu_ref - I * W;
    *Aref_out = -inv_a / (4.0 * M_PI) + csqrt(a) / (4.0 * M_PI);
    if (Tref_out) *Tref_out = -2.0 * J2_ana(a, bp, q);
    if (Bref_out) {
        double complex j31 = J3_1_ana(a, bp, q) + J3_1_ana(a, bm, q);
        double complex j32 = 0.0;
        if (fabs(q) < 1e-8) {
            j32 = j31;
        } else {
            for (int i = 0; i < 16; i++) {
                double x = g->fx[i];
                double complex Ax = a + x * (1.0 - x) * q * q;
                double qeff = (2.0 * x - 1.0) * q;
                j32 += g->fw[i] * (J3_1_ana(Ax, bp, qeff) + J3_1_ana(Ax, bm, qeff));
            }
        }
        *Bref_out = -2.0 * (j31 + j32);
    }
}

static void eval_rpa_long(double q, double mu, double D, double inv_a, const FermGrid *g,
                          double *chi0_out, double *r0_out, double *dchi0_dD_out) {
    double h = 1e-5, res1 = 0.0;
    for (int id = 0; id < 2; id++) {
        double Dc = (id == 0) ? D : D + h;
        double Inn = 0.0, In1 = 0.0, I11 = -inv_a / (2.0 * M_PI);
        for (int ip = 0; ip < g->n_p1d; ip++) {
            double k = g->p1d[ip], wk = g->wp1d[ip];
            for (int ic = 0; ic < g->n_ct1d; ic++) {
                double wt = wk * g->wct1d[ic];
                double ct = g->ct1d[ic];
                double x1 = 0.5 * (k*k + 0.25*q*q + k*q*ct) - mu;
                double x2 = 0.5 * (k*k + 0.25*q*q - k*q*ct) - mu;
                double E1 = sqrt(x1*x1 + Dc*Dc), E2 = sqrt(x2*x2 + Dc*Dc);
                double denom = E1 * E2 * (E1 + E2);
                Inn += wt * (-(x1*x2 - Dc*Dc - E1*E2) / denom);
                In1 += wt * (Dc * (x1 + x2) / denom);
                I11 += wt * (2.0 * (E1 + E2 - k*k) / (k*k * (E1 + E2))
                             + (E1*E2 - x1*x2 + Dc*Dc) / denom);
            }
        }
        if (id == 0) {
            *r0_out = -In1 / I11;
            *chi0_out = -(Inn + In1 * In1 / I11);
        } else {
            double r_fix = *r0_out;
            res1 = -(Inn - 2.0 * r_fix * In1 - r_fix * r_fix * I11);
        }
    }
    if (dchi0_dD_out) *dchi0_dD_out = (res1 - *chi0_out) / h;
}

static void eval_rpa_trans(double q, double mu, double D, const FermGrid *g,
                           double *chiT0_out, double *dchiT0_dD_out) {
    double h = 1e-5, vals[2];
    for (int id = 0; id < 2; id++) {
        double Dc = (id == 0) ? D : D + h;
        double IT = 0.0;
        for (int ip = 0; ip < g->n_p1d; ip++) {
            double k = g->p1d[ip], wk = g->wp1d[ip];
            for (int ic = 0; ic < g->n_ct1d; ic++) {
                double wt = wk * g->wct1d[ic];
                double ct = g->ct1d[ic];
                double x1 = 0.5 * (k*k + 0.25*q*q + k*q*ct) - mu;
                double x2 = 0.5 * (k*k + 0.25*q*q - k*q*ct) - mu;
                double E1 = sqrt(x1*x1 + Dc*Dc), E2 = sqrt(x2*x2 + Dc*Dc);
                double num = -Dc*Dc * (x1 - x2)*(x1 - x2) / (x1*x2 + Dc*Dc + E1*E2);
                double kx2 = 0.5 * k*k * (1.0 - ct*ct);
                IT += wt * kx2 * num / (E1 * E2 * (E1 + E2));
            }
        }
        vals[id] = IT;
    }
    *chiT0_out = vals[0];
    if (dchiT0_dD_out) *dchiT0_dD_out = (vals[1] - vals[0]) / h;
}

/* Merged transverse accumulator: computes A||x (Tx, Bx, Tpx, Bpx) AND A||y (By, Bpy) simultaneously! */
static inline void accum_TB_trans(double p1x, double p1y, double p1z,
                                  double p2x, double p2y, double p2z,
                                  double qz, double W, double mu, double D, double wt0,
                                  double complex Tx[2][2], double complex Bx[2][2],
                                  double complex By[2][2],
                                  double complex *Tpx, double complex *Bpx, double complex *Bpy) {
    double vx1 = p1x, vx2 = p2x, vy = p1y;
    PropP pr1  = make_propP(p1x, p1y, p1z, mu, D);
    PropP pr1p = make_propP(p1x, p1y, p1z + qz, mu, D);
    PropP pr1m = (qz == 0.0) ? pr1p : make_propP(p1x, p1y, p1z - qz, mu, D);
    PropP pr2  = make_propP(p2x, p2y, p2z, mu, D);
    PropP pr2p = make_propP(p2x, p2y, p2z + qz, mu, D);
    PropP pr2m = (qz == 0.0) ? pr2p : make_propP(p2x, p2y, p2z - qz, mu, D);

    double complex w1s = -0.5 * I * W, w2s = 0.5 * I * W;
    double complex Z1[2]  = { -pr1.E  + w1s, pr1.E  + w1s };
    double complex Z1p[2] = { -pr1p.E + w1s, pr1p.E + w1s };
    double complex Z1m[2] = { -pr1m.E + w1s, pr1m.E + w1s };
    double complex Z2[2]  = { -pr2.E  + w2s, pr2.E  + w2s };
    double complex Z2p[2] = { -pr2p.E + w2s, pr2p.E + w2s };
    double complex Z2m[2] = { -pr2m.E + w2s, pr2m.E + w2s };

    double wx1 = wt0 * vx1, wx2 = wt0 * vx2;
    for (int sa = 0; sa < 2; sa++) { int ssa = sa ? 1 : -1;
    for (int sb = 0; sb < 2; sb++) { int ssb = sb ? 1 : -1;
        RMat2 M1 = rmul(pr1p.P[sa], pr1.P[sb]);
        RMat2 M2 = rmul(pr2p.P[sa], pr2.P[sb]);
        for (int sc = 0; sc < 2; sc++) { int ssc = sc ? 1 : -1;
            if (sa == sb && sb == sc) continue;
            double complex iv1 = wx1 * I3_val(ssa, Z1p[sa], ssb, Z1[sb], ssc, Z2[sc]);
            if (iv1 != 0.0) {
                double t00, t11, it01, it10;
                tr_tau(M1, pr2.P[sc], &t00, &t11, &it01, &it10);
                Tx[0][0] += iv1 * t00; Tx[1][1] += iv1 * t11;
                Tx[0][1] += iv1 * (I * it01); Tx[1][0] += iv1 * (I * it10);
                if (sa == 1 && sb == 1 && sc == 0) *Tpx += iv1 * (M1.a * pr2.P[0].d);
            }
            double complex iv2 = wx2 * I3_val(ssc, Z1p[sc], ssa, Z2p[sa], ssb, Z2[sb]);
            if (iv2 != 0.0) {
                double t00, t11, it01, it10;
                tr_tau(pr1p.P[sc], M2, &t00, &t11, &it01, &it10);
                Tx[0][0] += iv2 * t00; Tx[1][1] += iv2 * t11;
                Tx[0][1] += iv2 * (I * it01); Tx[1][0] += iv2 * (I * it10);
                if (sc == 1 && sa == 0 && sb == 0) *Tpx += iv2 * (pr1p.P[1].a * M2.d);
            }
        }
    }}

    int nqdir = (qz == 0.0) ? 1 : 2;
    double qfac = (qz == 0.0) ? 2.0 : 1.0;
    double fx11 = qfac * wt0 * vx1 * vx1, fx22 = qfac * wt0 * vx2 * vx2, fx12 = qfac * wt0 * vx1 * vx2;
    double fyy  = qfac * wt0 * vy * vy;
    for (int iq = 0; iq < nqdir; iq++) {
        RMat2 *P1q = (iq == 0) ? pr1p.P : pr1m.P;
        RMat2 *P2q = (iq == 0) ? pr2p.P : pr2m.P;
        double complex *Z1q = (iq == 0) ? Z1p : Z1m;
        double complex *Z2q = (iq == 0) ? Z2p : Z2m;
        for (int sa = 0; sa < 2; sa++) { int ssa = sa ? 1 : -1;
        for (int sb = 0; sb < 2; sb++) { int ssb = sb ? 1 : -1;
            RMat2 L1 = rmul(pr1.P[sa], P1q[sb]);
            RMat2 L2 = rmul(pr2.P[sa], P2q[sb]);
            for (int sc = 0; sc < 2; sc++) { int ssc = sc ? 1 : -1;
                RMat2 L1c = rmul(L1, pr1.P[sc]);
                RMat2 L2c = rmul(L2, pr2.P[sc]);
                for (int sd = 0; sd < 2; sd++) { int ssd = sd ? 1 : -1;
                    if (sa == sb && sb == sc && sc == sd) continue;
                    double complex j1 = I4_val(ssa, Z1[sa], ssb, Z1q[sb], ssc, Z1[sc], ssd, Z2[sd]);
                    if (j1 != 0.0) {
                        double t00, t11, it01, it10;
                        tr_tau(L1c, pr2.P[sd], &t00, &t11, &it01, &it10);
                        double complex c1x = fx11 * j1, c1y = fyy * j1;
                        Bx[0][0] += c1x * t00; Bx[1][1] += c1x * t11;
                        Bx[0][1] += c1x * (I * it01); Bx[1][0] += c1x * (I * it10);
                        By[0][0] += c1y * t00; By[1][1] += c1y * t11;
                        By[0][1] += c1y * (I * it01); By[1][0] += c1y * (I * it10);
                        if (sa == 1 && sb == 1 && sc == 1 && sd == 0) {
                            double ap = L1c.a * pr2.P[0].d;
                            *Bpx += c1x * ap; *Bpy += c1y * ap;
                        }
                    }
                    double complex j2 = I4_val(ssd, Z1[sd], ssa, Z2[sa], ssb, Z2q[sb], ssc, Z2[sc]);
                    if (j2 != 0.0) {
                        double t00, t11, it01, it10;
                        tr_tau(pr1.P[sd], L2c, &t00, &t11, &it01, &it10);
                        double complex c2x = fx22 * j2, c2y = fyy * j2;
                        Bx[0][0] += c2x * t00; Bx[1][1] += c2x * t11;
                        Bx[0][1] += c2x * (I * it01); Bx[1][0] += c2x * (I * it10);
                        By[0][0] += c2y * t00; By[1][1] += c2y * t11;
                        By[0][1] += c2y * (I * it01); By[1][0] += c2y * (I * it10);
                        if (sd == 1 && sa == 0 && sb == 0 && sc == 0) {
                            double ap = pr1.P[1].a * L2c.d;
                            *Bpx += c2x * ap; *Bpy += c2y * ap;
                        }
                    }
                    double complex j3 = I4_val(ssa, Z1[sa], ssb, Z1q[sb], ssc, Z2q[sc], ssd, Z2[sd]);
                    if (j3 != 0.0) {
                        RMat2 R3 = rmul(P2q[sc], pr2.P[sd]);
                        double t00, t11, it01, it10;
                        tr_tau(L1, R3, &t00, &t11, &it01, &it10);
                        double complex c3x = fx12 * j3, c3y = fyy * j3;
                        Bx[0][0] += c3x * t00; Bx[1][1] += c3x * t11;
                        Bx[0][1] += c3x * (I * it01); Bx[1][0] += c3x * (I * it10);
                        By[0][0] += c3y * t00; By[1][1] += c3y * t11;
                        By[0][1] += c3y * (I * it01); By[1][0] += c3y * (I * it10);
                        if (sa == 1 && sb == 1 && sc == 0 && sd == 0) {
                            double ap = L1.a * R3.d;
                            *Bpx += c3x * ap; *Bpy += c3y * ap;
                        }
                    }
                }
            }
        }}
    }
}

static inline void accum_TB_long(double p1x, double p1y, double p1z,
                                 double p2x, double p2y, double p2z,
                                 double qz, double W, double mu, double D, double r0, double wt0,
                                 double complex T[2][2], double complex B[2][2]) {
    PropP pr1  = make_propP(p1x, p1y, p1z, mu, D);
    PropP pr1p = make_propP(p1x, p1y, p1z + qz, mu, D);
    PropP pr1m = (qz == 0.0) ? pr1p : make_propP(p1x, p1y, p1z - qz, mu, D);
    PropP pr2  = make_propP(p2x, p2y, p2z, mu, D);
    PropP pr2p = make_propP(p2x, p2y, p2z + qz, mu, D);
    PropP pr2m = (qz == 0.0) ? pr2p : make_propP(p2x, p2y, p2z - qz, mu, D);

    double complex w1s = -0.5 * I * W, w2s = 0.5 * I * W;
    double complex Z1[2]  = { -pr1.E  + w1s, pr1.E  + w1s };
    double complex Z1p[2] = { -pr1p.E + w1s, pr1p.E + w1s };
    double complex Z1m[2] = { -pr1m.E + w1s, pr1m.E + w1s };
    double complex Z2[2]  = { -pr2.E  + w2s, pr2.E  + w2s };
    double complex Z2p[2] = { -pr2p.E + w2s, pr2p.E + w2s };
    double complex Z2m[2] = { -pr2m.E + w2s, pr2m.E + w2s };

    RMat2 V = { 1.0, -r0, -r0, -1.0 };
    RMat2 P1V[2], P1pV[2], P1mV[2], P2V[2], P2pV[2], P2mV[2];
    for (int s = 0; s < 2; s++) {
        P1V[s] = rmul(pr1.P[s], V); P1pV[s] = rmul(pr1p.P[s], V); P1mV[s] = rmul(pr1m.P[s], V);
        P2V[s] = rmul(pr2.P[s], V); P2pV[s] = rmul(pr2p.P[s], V); P2mV[s] = rmul(pr2m.P[s], V);
    }

    for (int sa = 0; sa < 2; sa++) { int ssa = sa ? 1 : -1;
    for (int sb = 0; sb < 2; sb++) { int ssb = sb ? 1 : -1;
        RMat2 M1 = rmul(P1pV[sa], pr1.P[sb]);
        RMat2 M2 = rmul(P2pV[sa], pr2.P[sb]);
        for (int sc = 0; sc < 2; sc++) { int ssc = sc ? 1 : -1;
            if (sa == sb && sb == sc) continue;
            double complex iv1 = wt0 * I3_val(ssa, Z1p[sa], ssb, Z1[sb], ssc, Z2[sc]);
            if (iv1 != 0.0) {
                double t00, t11, it01, it10;
                tr_tau(M1, pr2.P[sc], &t00, &t11, &it01, &it10);
                T[0][0] += iv1 * t00; T[1][1] += iv1 * t11;
                T[0][1] += iv1 * (I * it01); T[1][0] += iv1 * (I * it10);
            }
            double complex iv2 = wt0 * I3_val(ssc, Z1p[sc], ssa, Z2p[sa], ssb, Z2[sb]);
            if (iv2 != 0.0) {
                double t00, t11, it01, it10;
                tr_tau(pr1p.P[sc], M2, &t00, &t11, &it01, &it10);
                T[0][0] += iv2 * t00; T[1][1] += iv2 * t11;
                T[0][1] += iv2 * (I * it01); T[1][0] += iv2 * (I * it10);
            }
        }
    }}

    int nqdir = (qz == 0.0) ? 1 : 2;
    double qfac = (qz == 0.0) ? 2.0 : 1.0;
    double fw = qfac * wt0;
    for (int iq = 0; iq < nqdir; iq++) {
        RMat2 *P1q  = (iq == 0) ? pr1p.P : pr1m.P;
        RMat2 *P1qV = (iq == 0) ? P1pV   : P1mV;
        RMat2 *P2qV = (iq == 0) ? P2pV   : P2mV;
        double complex *Z1q = (iq == 0) ? Z1p : Z1m;
        double complex *Z2q = (iq == 0) ? Z2p : Z2m;
        for (int sa = 0; sa < 2; sa++) { int ssa = sa ? 1 : -1;
        for (int sb = 0; sb < 2; sb++) { int ssb = sb ? 1 : -1;
            RMat2 L1 = rmul(P1V[sa], P1qV[sb]);
            RMat2 L2 = rmul(P2V[sa], P2qV[sb]);
            RMat2 L3 = rmul(P1V[sa], P1q[sb]);
            for (int sc = 0; sc < 2; sc++) { int ssc = sc ? 1 : -1;
                RMat2 L1c = rmul(L1, pr1.P[sc]);
                RMat2 L2c = rmul(L2, pr2.P[sc]);
                for (int sd = 0; sd < 2; sd++) { int ssd = sd ? 1 : -1;
                    if (sa == sb && sb == sc && sc == sd) continue;
                    double complex iv1 = fw * I4_val(ssa, Z1[sa], ssb, Z1q[sb], ssc, Z1[sc], ssd, Z2[sd]);
                    if (iv1 != 0.0) {
                        double t00, t11, it01, it10;
                        tr_tau(L1c, pr2.P[sd], &t00, &t11, &it01, &it10);
                        B[0][0] += iv1 * t00; B[1][1] += iv1 * t11;
                        B[0][1] += iv1 * (I * it01); B[1][0] += iv1 * (I * it10);
                    }
                    double complex iv2 = fw * I4_val(ssd, Z1[sd], ssa, Z2[sa], ssb, Z2q[sb], ssc, Z2[sc]);
                    if (iv2 != 0.0) {
                        double t00, t11, it01, it10;
                        tr_tau(pr1.P[sd], L2c, &t00, &t11, &it01, &it10);
                        B[0][0] += iv2 * t00; B[1][1] += iv2 * t11;
                        B[0][1] += iv2 * (I * it01); B[1][0] += iv2 * (I * it10);
                    }
                    double complex iv3 = fw * I4_val(ssa, Z1[sa], ssb, Z1q[sb], ssc, Z2q[sc], ssd, Z2[sd]);
                    if (iv3 != 0.0) {
                        RMat2 R3 = rmul(P2qV[sc], pr2.P[sd]);
                        double t00, t11, it01, it10;
                        tr_tau(L3, R3, &t00, &t11, &it01, &it10);
                        B[0][0] += iv3 * t00; B[1][1] += iv3 * t11;
                        B[0][1] += iv3 * (I * it01); B[1][0] += iv3 * (I * it10);
                    }
                }
            }
        }}
    }
}

static void eval_TB_trans_both(double Kx, double Kz, double W, double qz,
                               double mu, double D, const FermGrid *g,
                               Mat2 *Tx_out, Mat2 *Bx_out, Mat2 *By_out,
                               double complex *Tpx_out, double complex *Bpx_out, double complex *Bpy_out) {
    double complex Tx[2][2] = {{0}}, Bx[2][2] = {{0}}, By[2][2] = {{0}};
    double complex Tpx = 0.0, Bpx = 0.0, Bpy = 0.0;
    int two_center = (Kx*Kx + Kz*Kz > 4.0);
    for (int ip = 0; ip < g->n_p; ip++) {
        double p = g->p[ip], wp = g->wp[ip], p4 = p*p*p*p;
        for (int ic = 0; ic < g->n_ct; ic++) {
            double ct = g->ct[ic], st = sqrt(1.0 - ct*ct);
            double wt0 = wp * g->wct[ic] * g->dphi;
            double pz = p * ct, pp = p * st;
            for (int ih = 0; ih < g->n_phi; ih++) {
                double px = pp * g->cphi[ih], py = pp * g->sphi[ih];
                if (!two_center) {
                    accum_TB_trans(px, py, pz, px - Kx, py, pz - Kz, qz, W, mu, D, wt0,
                                   Tx, Bx, By, &Tpx, &Bpx, &Bpy);
                } else {
                    double p2x = px - Kx, p2z = pz - Kz;
                    double r2 = p2x*p2x + py*py + p2z*p2z;
                    double w1 = (r2 * r2) / (p4 + r2 * r2);
                    accum_TB_trans(px, py, pz, p2x, py, p2z, qz, W, mu, D, wt0 * w1,
                                   Tx, Bx, By, &Tpx, &Bpx, &Bpy);
                    double p1x = px + Kx, p1z = pz + Kz;
                    double r1 = p1x*p1x + py*py + p1z*p1z;
                    double w2 = (r1 * r1) / (p4 + r1 * r1);
                    accum_TB_trans(p1x, py, p1z, px, py, pz, qz, W, mu, D, wt0 * w2,
                                   Tx, Bx, By, &Tpx, &Bpx, &Bpy);
                }
            }
        }
    }
    for (int a=0;a<2;a++) for (int b=0;b<2;b++) {
        Tx_out->m[a][b] = Tx[a][b]; Bx_out->m[a][b] = Bx[a][b]; By_out->m[a][b] = By[a][b];
    }
    *Tpx_out = Tpx; *Bpx_out = Bpx; *Bpy_out = Bpy;
}

static void eval_TB_long(double Kx, double Kz, double W, double qz,
                         double mu, double D, double r0, const FermGrid *g,
                         Mat2 *T_out, Mat2 *B_out) {
    double complex T[2][2] = {{0}}, B[2][2] = {{0}};
    int two_center = (Kx*Kx + Kz*Kz > 4.0);
    for (int ip = 0; ip < g->n_p; ip++) {
        double p = g->p[ip], wp = g->wp[ip], p4 = p*p*p*p;
        for (int ic = 0; ic < g->n_ct; ic++) {
            double ct = g->ct[ic], st = sqrt(1.0 - ct*ct);
            double wt0 = wp * g->wct[ic] * g->dphi;
            double pz = p * ct, pp = p * st;
            for (int ih = 0; ih < g->n_phi; ih++) {
                double px = pp * g->cphi[ih], py = pp * g->sphi[ih];
                if (!two_center) {
                    accum_TB_long(px, py, pz, px - Kx, py, pz - Kz, qz, W, mu, D, r0, wt0, T, B);
                } else {
                    double p2x = px - Kx, p2z = pz - Kz;
                    double r2 = p2x*p2x + py*py + p2z*p2z;
                    double w1 = (r2 * r2) / (p4 + r2 * r2);
                    accum_TB_long(px, py, pz, p2x, py, p2z, qz, W, mu, D, r0, wt0 * w1, T, B);
                    double p1x = px + Kx, p1z = pz + Kz;
                    double r1 = p1x*p1x + py*py + p1z*p1z;
                    double w2 = (r1 * r1) / (p4 + r1 * r1);
                    accum_TB_long(p1x, py, p1z, px, py, pz, qz, W, mu, D, r0, wt0 * w2, T, B);
                }
            }
        }
    }
    for (int a=0;a<2;a++) for (int b=0;b<2;b++) { T_out->m[a][b] = T[a][b]; B_out->m[a][b] = B[a][b]; }
}

/* Exact O(1/N) thermodynamics using shifted single-center M0_1c (matches VSR2007 to 4 digits) */
static void eval_f1_thermo(double mu, double D, double inv_a, const FermGrid *g,
                           double Kmax, double *f1_out, double *dmu_out, double *dD_out) {
    int nK = 32, nW = 40;
    double Kmid = 5.0, h = 0.002;
    double *tK = malloc(nK * sizeof(double)), *wK = malloc(nK * sizeof(double));
    leggauss(nK, tK, wK);
    double *tW = malloc(nW * sizeof(double)), *wW = malloc(nW * sizeof(double));
    leggauss(nW, tW, wW);
    /* 5 evaluations: (mu,D), (mu,D+h), (mu,D+2h), (mu-h,D), (mu-2h,D) */
    double mus[5] = { mu, mu, mu, mu - h, mu - 2*h };
    double Ds[5]  = { D, D + h, D + 2*h, D, D };
    double vals[5] = {0};
    for (int ie = 0; ie < 5; ie++) {
        double sf = 0.0;
        for (int ik = 0; ik < 2 * nK; ik++) {
            double K, dK;
            if (ik < nK) {
                K = 0.5 * Kmid * (tK[ik] + 1.0); dK = 0.5 * Kmid * wK[ik];
            } else {
                int j = ik - nK;
                double y = 1.0/Kmax + 0.5*(1.0/Kmid - 1.0/Kmax)*(tK[j] + 1.0);
                K = 1.0/y; dK = 0.5*(1.0/Kmid - 1.0/Kmax)/(y*y) * wK[j];
            }
            double sc = (mu < 0.0) ? fmax(0.05, 0.25*K*K + 0.6*K) : fmax(1.0, 0.25*K*K + 2.0*fabs(mu)); /* FIXED sc! */
            double sw = 0.0;
            for (int iw = 0; iw < 2 * nW; iw++) {
                double W, dW;
                if (iw < nW) {
                    W = sc * 0.5 * (tW[iw] + 1.0); dW = sc * 0.5 * wW[iw];
                } else {
                    int j = iw - nW;
                    double s = 0.5 * (tW[j] + 1.0);
                    W = sc / (s * s); dW = sc * 2.0 / (s * s * s) * (0.5 * wW[j]);
                }
                double det, detap;
                eval_M0_1c(K, W, mus[ie], Ds[ie], inv_a, g, &det, &detap);
                sw += dW * log(det / detap);
            }
            sf += (K*K*dK / (4.0*M_PI*M_PI*M_PI)) * sw;
        }
        vals[ie] = sf;
    }
    free(tK); free(wK); free(tW); free(wW);
    *f1_out  = vals[0];
    *dD_out  = (-3.0*vals[0] + 4.0*vals[1] - vals[2]) / (2.0*h);
    *dmu_out = ( 3.0*vals[0] - 4.0*vals[3] + vals[4]) / (2.0*h);
}

/* 3-panel K grid: [0, K_ir] (nK_ir), [K_ir, 5.0] (nK_mid), [5.0, Kmax] (nK_hi, 1/K map) */
static void eval_response_3p(int is_long, double q, double mu, double D, double inv_a, double r0,
                             const FermGrid *g, int nK_ir, int nK_mid, int nK_hi, int nW, int nctK,
                             double K_ir, double K_mid, double Kmax, int verbose,
                             double *tot_out, double *px_out, double *py_out,
                             double *ir_out, double *hi_out) {
    int nKt = nK_ir + nK_mid + nK_hi;
    double *Ks = malloc(nKt * sizeof(double)), *dKs = malloc(nKt * sizeof(double));
    double *t1 = malloc(nKt * sizeof(double)), *w1 = malloc(nKt * sizeof(double));
    leggauss(nK_ir, t1, w1);
    for (int i = 0; i < nK_ir; i++) {
        Ks[i] = 0.5 * K_ir * (t1[i] + 1.0); dKs[i] = 0.5 * K_ir * w1[i];
    }
    leggauss(nK_mid, t1, w1);
    for (int i = 0; i < nK_mid; i++) {
        Ks[nK_ir + i] = K_ir + 0.5 * (K_mid - K_ir) * (t1[i] + 1.0);
        dKs[nK_ir + i] = 0.5 * (K_mid - K_ir) * w1[i];
    }
    leggauss(nK_hi, t1, w1);
    for (int i = 0; i < nK_hi; i++) {
        double y = 1.0/Kmax + 0.5*(1.0/K_mid - 1.0/Kmax)*(t1[i] + 1.0);
        Ks[nK_ir + nK_mid + i] = 1.0/y;
        dKs[nK_ir + nK_mid + i] = 0.5*(1.0/K_mid - 1.0/Kmax)/(y*y) * w1[i];
    }
    free(t1); free(w1);

    /* Proven 2-panel W-map: [0, sc] (nW_cur) + [sc, inf) via s=sqrt(sc/W) (nW_cur).
     * Use higher nW on K >= K_mid (2*nW) to eliminate high-K longitudinal noise at negligible cost! */
    int nW_hi = 2 * nW;
    double *tW_lo = malloc(nW * sizeof(double)), *wW_lo = malloc(nW * sizeof(double));
    double *tW_hi = malloc(nW_hi * sizeof(double)), *wW_hi = malloc(nW_hi * sizeof(double));
    leggauss(nW, tW_lo, wW_lo);
    leggauss(nW_hi, tW_hi, wW_hi);
    int nct_use = nctK;
    double *tc = malloc(nct_use * sizeof(double)), *wc = malloc(nct_use * sizeof(double));
    leggauss(nct_use, tc, wc);

    double tot = 0.0, tot_x = 0.0, tot_y = 0.0, tot_ir = 0.0, tot_hi = 0.0;
    for (int ik = 0; ik < nKt; ik++) {
        double K = Ks[ik], dK = dKs[ik];
        double sc = (mu < 0.0) ? fmax(0.05, 0.25*K*K + 0.6*K) : fmax(1.0, 0.25*K*K + 2.0*fabs(mu));
        double mu_ref = (K >= 4.0 || mu < 0.0) ? mu : -0.5;
        int nw_cur = (ik >= nK_ir + nK_mid) ? nW_hi : nW;
        double *tW = (ik >= nK_ir + nK_mid) ? tW_hi : tW_lo;
        double *wW = (ik >= nK_ir + nK_mid) ? wW_hi : wW_lo;
        double kbin = 0.0, kbin_x = 0.0, kbin_y = 0.0;
        for (int ic = 0; ic < nct_use; ic++) {
            double ctK = tc[ic], stK = sqrt(1.0 - ctK*ctK);
            double Kx = K * stK, Kz = K * ctK;
            double Kp = sqrt(Kx*Kx + (Kz + q)*(Kz + q));
            for (int iw = 0; iw < 2 * nw_cur; iw++) {
                double W, dW;
                if (iw < nw_cur) { W = sc * 0.5 * (tW[iw] + 1.0); dW = sc * 0.5 * wW[iw]; }
                else { int j = iw - nw_cur; double s = 0.5 * (tW[j] + 1.0); W = sc / (s * s); dW = sc * 2.0 / (s * s * s) * (0.5 * wW[j]); }
                double wt = (K*K*dK * wc[ic] * dW) / (8.0*M_PI*M_PI*M_PI);

                Mat2 M1, M2; double complex Ap1, Ap2;
                eval_M0(K,  W, mu, D, inv_a, g, &M1, &Ap1);
                eval_M0(Kp, W, mu, D, inv_a, g, &M2, &Ap2);
                Mat2 invM1 = mat2_inv(M1), invM2 = mat2_inv(M2);

                if (!is_long) {
                    Mat2 Tx, Bx, By; double complex Tpx, Bpx, Bpy;
                    eval_TB_trans_both(Kx, Kz, W, q, mu, D, g, &Tx, &Bx, &By, &Tpx, &Bpx, &Bpy);
                    Mat2 T21 = {{{ Tx.m[0][0], -Tx.m[1][0] }, { -Tx.m[0][1], Tx.m[1][1] }}};
                    double raw_x = creal(mat2_tr_mul(invM1, Bx) - mat2_tr_mul(mat2_mul(invM1, Tx), mat2_mul(invM2, T21)));
                    double ap_x  = 2.0 * creal(Bpx / Ap1 - (Tpx * Tpx) / (Ap1 * Ap2));
                    double raw_y = creal(mat2_tr_mul(invM1, By));
                    double ap_y  = 2.0 * creal(Bpy / Ap1);
                    double dx = raw_x - ap_x, dy = raw_y - ap_y;
                    kbin_x += wt * dx;
                    kbin_y += wt * dy;
                    kbin   += wt * 0.5 * (dx + dy);
                } else {
                    Mat2 T12, B1;
                    eval_TB_long(Kx, Kz, W, q, mu, D, r0, g, &T12, &B1);
                    Mat2 T21 = {{{ T12.m[0][0], -T12.m[1][0] }, { -T12.m[0][1], T12.m[1][1] }}};
                    double raw = creal(mat2_tr_mul(invM1, B1) - mat2_tr_mul(mat2_mul(invM1, T12), mat2_mul(invM2, T21)));
                    double complex Ar1, Tr12, Br1, Ar2;
                    eval_Aref_TB(Kx, Kz, W, q, mu_ref, inv_a, g, &Ar1, &Tr12, &Br1);
                    eval_Aref_TB(Kx, Kz + q, W, -q, mu_ref, inv_a, g, &Ar2, NULL, NULL);
                    double ap = 2.0 * creal(Br1 / Ar1 - (Tr12 * Tr12) / (Ar1 * Ar2));
                    kbin += wt * (raw - ap);
                }
            }
        }
        tot += kbin; tot_x += kbin_x; tot_y += kbin_y;
        if (ik < nK_ir) tot_ir += kbin;
        if (ik >= nK_ir + nK_mid) tot_hi += kbin;
        if (verbose) {
            printf("    K=%6.3f: dK*val=%+12.5e  cum=%+12.5e\n", K, kbin/dK, tot);
        }
    }
    *tot_out = tot;
    if (px_out) *px_out = tot_x;
    if (py_out) *py_out = tot_y;
    if (ir_out) *ir_out = tot_ir;
    if (hi_out) *hi_out = tot_hi;
    free(Ks); free(dKs); free(tW_lo); free(wW_lo); free(tW_hi); free(wW_hi); free(tc); free(wc);
}

int main(int argc, char **argv) {
    if (argc < 11) {
        fprintf(stderr, "Usage: %s run np1 np2 nct nphi nKir nKmid nKhi nW nctK Kmax [mu] [inv_a] [verbose] [qlist] [p_split] [np1d] [nct1d]\n", argv[0]);
        return 1;
    }
    int np1 = atoi(argv[2]), np2 = atoi(argv[3]), nct = atoi(argv[4]), nphi = atoi(argv[5]);
    int nKir = atoi(argv[6]), nKmid = atoi(argv[7]), nKhi = atoi(argv[8]);
    int nW = atoi(argv[9]), nctK = atoi(argv[10]);
    double Kmax = atof(argv[11]);
    double mu = (argc > 12) ? atof(argv[12]) : 1.0;
    double inv_a = (argc > 13) ? atof(argv[13]) : 0.0;
    int verbose = (argc > 14) ? atoi(argv[14]) : 0;
    const char *qstr = (argc > 15) ? argv[15] : "0.0,0.05,0.10,0.15,0.20";
    double p_split = (argc > 16) ? atof(argv[16]) : 3.0;
    int np1d = (argc > 17) ? atoi(argv[17]) : 80;
    int nct1d = (argc > 18) ? atoi(argv[18]) : 40;

    /* Parse q list */
    double qs[16]; int nq = 0;
    char qbuf[256]; strncpy(qbuf, qstr, 255); qbuf[255] = 0;
    for (char *tok = strtok(qbuf, ","); tok && nq < 16; tok = strtok(NULL, ","))
        qs[nq++] = atof(tok);

    double D, n0, xi0, c0;
    solve_bcs_gen(mu, inv_a, &D, &n0, &xi0, &c0);
    double kF = pow(3.0 * M_PI * M_PI * n0, 1.0/3.0);
    printf("CONFIG: p=(%d,%d,%d,%d) ps=%.1f p1d=(%d,%d) K=(%d,%d,%d,W=%d,ctK=%d) Kmax=%.1f | mu=%.4f inv_a=%.4f 1/(kFa)=%.6f\n",
           np1, np2, nct, nphi, p_split, np1d, nct1d, nKir, nKmid, nKhi, nW, nctK, Kmax, mu, inv_a, inv_a/kF);
    printf("N=inf: D=%.10f n0=%.10f kF=%.10f xi0=%.10f c0=%.10f\n", D, n0, kF, xi0, c0);
    fflush(stdout);

    FermGrid g = build_ferm_grid(np1, np2, nct, nphi, p_split, np1d, nct1d);
    double f1 = 0.0, df1_dmu = 0.0, df1_dD = 0.0;
    eval_f1_thermo(mu, D, inv_a, &g, 40.0, &f1, &df1_dmu, &df1_dD);
    Mat2 M00; eval_M0(0.0, 0.0, mu, D, inv_a, &g, &M00, NULL);
    double dD1 = -df1_dD / creal(M00.m[0][0]);
    double euler = (inv_a == 0.0 && mu > 0.0) ? 0.4 * (mu * df1_dmu + D * df1_dD) : 0.0;
    printf("THERMO (Kmax=40): f1=%+.9f df1/dmu=%+.9f(/n0=%+.5f) df1/dD=%+.9f(/n0=%+.5f) M11=%.9f dD1=%+.9f Euler=%+.9f\n",
           f1, df1_dmu, df1_dmu/n0, df1_dD, df1_dD/n0, creal(M00.m[0][0]), dD1, euler);
    fflush(stdout);

    printf("\n=== TRANSVERSE ===\n");
    for (int iq = 0; iq < nq; iq++) {
        double q = qs[iq];
        double Kir = 0.5;
        double Pq, Px, Py, Pir, Phi;
        eval_response_3p(0, q, mu, D, inv_a, 0.0, &g, nKir, nKmid, nKhi, nW, nctK,
                         Kir, 5.0, Kmax, (verbose && iq == 1), &Pq, &Px, &Py, &Pir, &Phi);
        double chiT0 = 0.0, dchiT0 = 0.0;
        if (q > 0.0) eval_rpa_trans(q, mu, D, &g, &chiT0, &dchiT0);
        double chiT1 = Pq + dD1 * dchiT0;
        double q2 = q * q;
        printf("T q=%.3f: P=%+.9e (Px=%+.6e Py=%+.6e ir=%+.3e hi=%+.3e) gap=%+.9e chiT1=%+.9e chiT1/q2=%+.8f chiT0/q2=%+.8f\n",
               q, Pq, Px, Py, Pir, Phi, dD1*dchiT0, chiT1, q>0?chiT1/q2:0.0, q>0?chiT0/q2:0.0);
        fflush(stdout);
    }

    printf("\n=== LONGITUDINAL ===\n");
    for (int iq = 0; iq < nq; iq++) {
        double q = qs[iq];
        double Kir = 0.5;
        double chi0, r0, dchi0;
        eval_rpa_long(q, mu, D, inv_a, &g, &chi0, &r0, &dchi0);
        double dir, Pir, Phi;
        eval_response_3p(1, q, mu, D, inv_a, r0, &g, nKir, nKmid, nKhi, nW, nctK,
                         Kir, 5.0, Kmax, (verbose && iq == 1), &dir, NULL, NULL, &Pir, &Phi);
        double chi1 = dir + dD1 * dchi0;
        printf("L q=%.3f: dir=%+.9f (ir=%+.3e hi=%+.3e) gap=%+.9e chi1=%+.9f chi0=%+.9f r0=%+.7f\n",
               q, dir, Pir, Phi, dD1*dchi0, chi1, chi0, r0);
        fflush(stdout);
    }
    free_ferm_grid(&g);
    return 0;
}
