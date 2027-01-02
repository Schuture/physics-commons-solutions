#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static inline void chi_and_prime(double u, double *chi_out, double *chip_out) {
    if (u <= 1e-30) {
        *chi_out = 1.0;
        *chip_out = 0.0;
        return;
    }
    if (u >= 1.0 - 1e-15) {
        *chi_out = 1.0 - (M_PI * M_PI) / 6.0;
        double d = 1.0 - u;
        *chip_out = -1.0 - 0.5 * d - (d * d) / 3.0;
        return;
    }
    double chi_val;
    if (u <= 0.5) {
        double li2 = 0.0, zp = u;
        for (int n = 1; n <= 55; n++) {
            double term = zp / ((double)n * (double)n);
            li2 += term;
            if (term < 1e-17) break;
            zp *= u;
        }
        chi_val = 1.0 - log(u) * log1p(-u) - li2;
    } else {
        double z = 1.0 - u;
        double li2 = 0.0, zp = z;
        for (int n = 1; n <= 55; n++) {
            double term = zp / ((double)n * (double)n);
            li2 += term;
            if (term < 1e-17) break;
            zp *= z;
        }
        chi_val = 1.0 - (M_PI * M_PI) / 6.0 + li2;
    }
    *chi_out = chi_val;
    if (fabs(1.0 - u) < 1e-8) {
        double d = 1.0 - u;
        *chip_out = -1.0 - 0.5 * d - (d * d) / 3.0 - (d * d * d) / 4.0;
    } else {
        *chip_out = log(u) / (1.0 - u);
    }
}

static inline double chi_only(double u) {
    if (u <= 1e-30) return 1.0;
    if (u >= 1.0 - 1e-15) return 1.0 - (M_PI * M_PI) / 6.0;
    if (u <= 0.5) {
        double li2 = 0.0, zp = u;
        for (int n = 1; n <= 55; n++) {
            double term = zp / ((double)n * (double)n);
            li2 += term;
            if (term < 1e-17) break;
            zp *= u;
        }
        return 1.0 - log(u) * log1p(-u) - li2;
    } else {
        double z = 1.0 - u;
        double li2 = 0.0, zp = z;
        for (int n = 1; n <= 55; n++) {
            double term = zp / ((double)n * (double)n);
            li2 += term;
            if (term < 1e-17) break;
            zp *= z;
        }
        return 1.0 - (M_PI * M_PI) / 6.0 + li2;
    }
}

/* Exact full-quadrature energy E/(Y R^2) and gradient dE/d(phi_{i,a}) for 12*m arms.
 * Supports arbitrary th_end (including q_rem != 0).
 * verts, e1s, e2s: (12, 3) row-major
 * xs, ws: (nq,) Gauss-Legendre mapped nodes in [cos(th_end), 1] and weights
 * q_rem: 1 - 6*(1 - cos(th_end))
 * phis: (12*m,) azimuth angles in radians
 * grad_out: (12*m,) output gradient
 */
double exact_free_arms_energy_grad(
    int m, int nq,
    const double *verts, const double *e1s, const double *e2s,
    const double *xs, const double *ws, double q_rem,
    const double *phis, double *grad_out
) {
    int n_arms = 12 * m;
    double st[64], qk[64];
    double scale_q = 6.0 / (double)m;
    for (int k = 0; k < nq; k++) {
        double s2 = 1.0 - xs[k] * xs[k];
        st[k] = (s2 > 0.0) ? sqrt(s2) : 0.0;
        qk[k] = scale_q * ws[k];
    }

    double *d_arm = (double *)malloc((size_t)n_arms * 3 * sizeof(double));
    double *t_arm = (double *)malloc((size_t)n_arms * 3 * sizeof(double));
    int *v_idx = (int *)malloc((size_t)n_arms * sizeof(int));

    for (int i = 0; i < 12; i++) {
        const double *e1 = e1s + 3 * i;
        const double *e2 = e2s + 3 * i;
        for (int a = 0; a < m; a++) {
            int idx = i * m + a;
            v_idx[idx] = i;
            double cp = cos(phis[idx]);
            double sp = sin(phis[idx]);
            d_arm[3 * idx + 0] = cp * e1[0] + sp * e2[0];
            d_arm[3 * idx + 1] = cp * e1[1] + sp * e2[1];
            d_arm[3 * idx + 2] = cp * e1[2] + sp * e2[2];
            t_arm[3 * idx + 0] = -sp * e1[0] + cp * e2[0];
            t_arm[3 * idx + 1] = -sp * e1[1] + cp * e2[1];
            t_arm[3 * idx + 2] = -sp * e1[2] + cp * e2[2];
            grad_out[idx] = 0.0;
        }
    }

    /* Single-arm self-energy (identical for all 12*m arms) */
    double e_self_1 = 0.0;
    for (int k = 0; k < nq; k++) {
        e_self_1 += qk[k] * qk[k]; /* chi(0) = 1 */
        for (int l = k + 1; l < nq; l++) {
            double dot = xs[k] * xs[l] + st[k] * st[l];
            double u = 0.5 * (1.0 - dot);
            if (u < 0.0) u = 0.0;
            e_self_1 += 2.0 * qk[k] * qk[l] * chi_only(u);
        }
    }

    double E_sum = (double)n_arms * e_self_1;
    const double fac = M_PI / 72.0;

    /* Distinct arm pairs (A < B) */
    for (int A = 0; A < n_arms; A++) {
        int i = v_idx[A];
        const double *vA = verts + 3 * i;
        const double *dA = d_arm + 3 * A;
        const double *tA = t_arm + 3 * A;
        double gA = 0.0;

        for (int B = A + 1; B < n_arms; B++) {
            int j = v_idx[B];
            const double *vB = verts + 3 * j;
            const double *dB = d_arm + 3 * B;
            const double *tB = t_arm + 3 * B;

            double vv = vA[0]*vB[0] + vA[1]*vB[1] + vA[2]*vB[2];
            double vd = vA[0]*dB[0] + vA[1]*dB[1] + vA[2]*dB[2];
            double dv = dA[0]*vB[0] + dA[1]*vB[1] + dA[2]*vB[2];
            double dd = dA[0]*dB[0] + dA[1]*dB[1] + dA[2]*dB[2];

            double tv = tA[0]*vB[0] + tA[1]*vB[1] + tA[2]*vB[2];
            double td = tA[0]*dB[0] + tA[1]*dB[1] + tA[2]*dB[2];
            double vt = vA[0]*tB[0] + vA[1]*tB[1] + vA[2]*tB[2];
            double dt = dA[0]*tB[0] + dA[1]*tB[1] + dA[2]*tB[2];

            double pair_E = 0.0;
            double pair_gA = 0.0;
            double pair_gB = 0.0;

            for (int k = 0; k < nq; k++) {
                double xk = xs[k], sk = st[k], q_k = qk[k];
                double c1 = xk * vv + sk * dv;
                double c2 = xk * vd + sk * dd;
                double tA_vB_sk = sk * tv;
                double tA_dB_sk = sk * td;
                double pA_tB = xk * vt + sk * dt;
                for (int l = 0; l < nq; l++) {
                    double dot = c1 * xs[l] + c2 * st[l];
                    if (dot > 1.0) dot = 1.0;
                    else if (dot < -1.0) dot = -1.0;
                    double u = 0.5 * (1.0 - dot);
                    double ch, chp;
                    chi_and_prime(u, &ch, &chp);
                    double w = q_k * qk[l];
                    pair_E += w * ch;
                    double wp = w * chp;
                    pair_gA += wp * (tA_vB_sk * xs[l] + tA_dB_sk * st[l]);
                    pair_gB += wp * (pA_tB * st[l]);
                }
            }
            E_sum += 2.0 * pair_E;
            gA += pair_gA;
            grad_out[B] += pair_gB;
        }
        grad_out[A] += gA;
    }

    /* Handle q_rem != 0 (when th_end < theta_c) */
    if (fabs(q_rem) > 1e-14) {
        /* Vertex-vertex */
        for (int i = 0; i < 12; i++) {
            E_sum += q_rem * q_rem; /* self */
            const double *vi = verts + 3 * i;
            for (int j = i + 1; j < 12; j++) {
                const double *vj = verts + 3 * j;
                double dot = vi[0]*vj[0] + vi[1]*vj[1] + vi[2]*vj[2];
                if (dot > 1.0) dot = 1.0; else if (dot < -1.0) dot = -1.0;
                E_sum += 2.0 * q_rem * q_rem * chi_only(0.5 * (1.0 - dot));
            }
        }
        /* Arm-vertex */
        for (int A = 0; A < n_arms; A++) {
            int i = v_idx[A];
            const double *vA = verts + 3 * i;
            const double *dA = d_arm + 3 * A;
            const double *tA = t_arm + 3 * A;
            double gA = 0.0;
            for (int j = 0; j < 12; j++) {
                const double *vB = verts + 3 * j;
                double vv = vA[0]*vB[0] + vA[1]*vB[1] + vA[2]*vB[2];
                double dv = dA[0]*vB[0] + dA[1]*vB[1] + dA[2]*vB[2];
                double tv = tA[0]*vB[0] + tA[1]*vB[1] + tA[2]*vB[2];
                for (int k = 0; k < nq; k++) {
                    double dot = xs[k] * vv + st[k] * dv;
                    if (dot > 1.0) dot = 1.0; else if (dot < -1.0) dot = -1.0;
                    double ch, chp;
                    chi_and_prime(0.5 * (1.0 - dot), &ch, &chp);
                    double w = qk[k] * q_rem;
                    E_sum += 2.0 * w * ch;
                    if (j != i) {
                        gA += w * chp * (st[k] * tv);
                    }
                }
            }
            grad_out[A] += gA;
        }
    }

    for (int A = 0; A < n_arms; A++) {
        grad_out[A] *= -fac;
    }

    free(d_arm);
    free(t_arm);
    free(v_idx);
    return fac * E_sum;
}

/* ============================================================================
 * Ultra-fast Surrogate Table Builder + Bicubic Hermite Evaluator + C L-BFGS
 * ============================================================================
 * Because V_cls(th1, th2) is independent of m (just scale by 1/m^2!), we
 * precompute exact values and exact analytical partial derivatives (V, V1, V2, V12)
 * on periodic grids for:
 *   - cls 0 (NN):   N0 x N0 periodic grid (exact bicubic Hermite patch per cell!)
 *   - cls 1 (NNN):  N1 x N1 periodic grid
 *   - cls 2 (Anti): N2 1D periodic grid in s = th1 + th2 (exact cubic Hermite!)
 *   - same vertex:  NS 1D grid in dphi in [0, pi] (exact cubic Hermite for dphi >= dmin,
 *                   exact quadrature fallback if dphi < dmin!)
 */

typedef struct {
    int nq;
    double xs[64], st[64], q1[64]; /* q1 = 6 * ws (unit-charge single arm) */
    double e_self_unit; /* (pi/72) * sum q1_k q1_l chi */
    /* Precomputed 2D Hermite tables: 4 doubles per grid node: (f, f1, f2, f12) */
    int N0, N1, N2, NS;
    double *tab0; /* 4 * N0 * N0 */
    double *tab1; /* 4 * N1 * N1 */
    double *tab2; /* 2 * N2 : (f, f') on [0, 2*pi) */
    double *tabS; /* 2 * (NS + 1) : (f, f') on [dmin, pi] */
    double dmin_S;
    /* 66 vertex pairs */
    int pair_cls[66], pair_i[66], pair_j[66];
    double pair_psi_i[66], pair_psi_j[66];
    /* Store geometry for exact calls */
    double verts[36], e1s[36], e2s[36];
} SurrogateModel;

/* Compute exact single-unit-arm pair energy 2*(pi/72)*sum q1_k q1_l chi
 * and derivatives wrt (th1, th2), plus mixed derivative d2V/(dth1 dth2)
 * for two vertices with geodesic angle beta (vA=(0,0,1), tAB=(1,0,0), n=(0,1,0);
 * vB=(sin b, 0, cos b), tBA=(-cos b, 0, sin b), nB=(0,-1,0)).
 */
static void eval_unit_pair_2d(
    int nq, const double *xs, const double *st, const double *q1,
    double beta, double th1, double th2,
    double *V_out, double *V1_out, double *V2_out
) {
    double sb = sin(beta), cb = cos(beta);
    double c1 = cos(th1), s1 = sin(th1);
    double c2 = cos(th2), s2 = sin(th2);
    /* vA=(0,0,1), dA=(c1, s1, 0), tA=(-s1, c1, 0)
     * vB=(sb, 0, cb), dB=(-cb*c2, -s2, sb*c2), tB=(cb*s2, -c2, -sb*s2) */
    double vv = cb;
    double vd = sb * c2;
    double dv = sb * c1;
    double dd = -cb * c1 * c2 - s1 * s2;

    double tv = -sb * s1;
    double td = cb * s1 * c2 - c1 * s2;
    double vt = -sb * s2;
    double dt = cb * c1 * s2 - s1 * c2;

    double E = 0.0, g1 = 0.0, g2 = 0.0;
    for (int k = 0; k < nq; k++) {
        double xk = xs[k], sk = st[k], qk = q1[k];
        double a1 = xk * vv + sk * dv;
        double a2 = xk * vd + sk * dd;
        double tv_sk = sk * tv;
        double td_sk = sk * td;
        double pA_tB = xk * vt + sk * dt;
        for (int l = 0; l < nq; l++) {
            double dot = a1 * xs[l] + a2 * st[l];
            if (dot > 1.0) dot = 1.0; else if (dot < -1.0) dot = -1.0;
            double ch, chp;
            chi_and_prime(0.5 * (1.0 - dot), &ch, &chp);
            double w = qk * q1[l];
            E += w * ch;
            double wp = w * chp;
            g1 += wp * (tv_sk * xs[l] + td_sk * st[l]);
            g2 += wp * (pA_tB * st[l]);
        }
    }
    const double fac = M_PI / 72.0;
    *V_out = 2.0 * fac * E;
    *V1_out = -fac * g1;
    *V2_out = -fac * g2;
}

static void eval_unit_same_1d(
    int nq, const double *xs, const double *st, const double *q1,
    double dphi, double *V_out, double *Vd_out
) {
    /* Same vertex: beta = 0, vA=vB=(0,0,1), dA=(1,0,0), dB=(cos dphi, sin dphi, 0),
     * tB=(-sin dphi, cos dphi, 0). dot(pA, pB) = xk*xl + sk*sl*cos(dphi),
     * d(dot)/d(dphi) = -sk*sl*sin(dphi), so du/d(dphi) = +0.5*sk*sl*sin(dphi). */
    double cd = cos(dphi), sd = sin(dphi);
    double E = 0.0, g = 0.0;
    for (int k = 0; k < nq; k++) {
        double xk = xs[k], sk = st[k], qk = q1[k];
        for (int l = 0; l < nq; l++) {
            double dot = xk * xs[l] + sk * st[l] * cd;
            if (dot > 1.0) dot = 1.0; else if (dot < -1.0) dot = -1.0;
            double ch, chp;
            chi_and_prime(0.5 * (1.0 - dot), &ch, &chp);
            double w = qk * q1[l];
            E += w * ch;
            g += w * chp * (sk * st[l] * sd);
        }
    }
    const double fac = M_PI / 72.0;
    *V_out = 2.0 * fac * E;
    *Vd_out = fac * g; /* 2 * fac * 0.5 * g = fac * g! Check sign: chp < 0, sd > 0 -> Vd < 0 (repulsive!) */
}

static void eval_unit_anti_1d(
    int nq, const double *xs, const double *st, const double *q1,
    double s_ang, double *V_out, double *Vs_out
) {
    /* Antipodal: vA=(0,0,1), vB=(0,0,-1), dA.dB = cos(s_ang), dot = -xk*xl + sk*sl*cos(s_ang) */
    double cs = cos(s_ang), ss = sin(s_ang);
    double E = 0.0, g = 0.0;
    for (int k = 0; k < nq; k++) {
        double xk = xs[k], sk = st[k], qk = q1[k];
        for (int l = 0; l < nq; l++) {
            double dot = -xk * xs[l] + sk * st[l] * cs;
            if (dot > 1.0) dot = 1.0; else if (dot < -1.0) dot = -1.0;
            double ch, chp;
            chi_and_prime(0.5 * (1.0 - dot), &ch, &chp);
            double w = qk * q1[l];
            E += w * ch;
            g += w * chp * (sk * st[l] * ss);
        }
    }
    const double fac = M_PI / 72.0;
    *V_out = 2.0 * fac * E;
    *Vs_out = fac * g;
}

SurrogateModel *surrogate_create(
    int nq, const double *verts, const double *e1s, const double *e2s,
    const double *xs, const double *ws,
    int N0, int N1, int N2, int NS
) {
    SurrogateModel *S = (SurrogateModel *)calloc(1, sizeof(SurrogateModel));
    S->nq = nq;
    memcpy(S->verts, verts, 36 * sizeof(double));
    memcpy(S->e1s, e1s, 36 * sizeof(double));
    memcpy(S->e2s, e2s, 36 * sizeof(double));
    for (int k = 0; k < nq; k++) {
        S->xs[k] = xs[k];
        double s2 = 1.0 - xs[k] * xs[k];
        S->st[k] = (s2 > 0.0) ? sqrt(s2) : 0.0;
        S->q1[k] = 6.0 * ws[k];
    }
    double e_self = 0.0;
    for (int k = 0; k < nq; k++) {
        e_self += S->q1[k] * S->q1[k];
        for (int l = k + 1; l < nq; l++) {
            double dot = S->xs[k] * S->xs[l] + S->st[k] * S->st[l];
            double u = 0.5 * (1.0 - dot);
            if (u < 0.0) u = 0.0;
            e_self += 2.0 * S->q1[k] * S->q1[l] * chi_only(u);
        }
    }
    S->e_self_unit = (M_PI / 72.0) * e_self;

    /* Build 66 vertex pairs */
    int p = 0;
    for (int i = 0; i < 12; i++) {
        const double *vi = verts + 3 * i;
        const double *e1i = e1s + 3 * i;
        const double *e2i = e2s + 3 * i;
        for (int j = i + 1; j < 12; j++) {
            const double *vj = verts + 3 * j;
            const double *e1j = e1s + 3 * j;
            const double *e2j = e2s + 3 * j;
            double d = vi[0]*vj[0] + vi[1]*vj[1] + vi[2]*vj[2];
            int cls = (d > 0.2) ? 0 : ((d > -0.9) ? 1 : 2);
            double psi_ij, psi_ji;
            if (cls == 0 || cls == 1) {
                double tij[3] = {vj[0] - d*vi[0], vj[1] - d*vi[1], vj[2] - d*vi[2]};
                double n1 = sqrt(tij[0]*tij[0] + tij[1]*tij[1] + tij[2]*tij[2]);
                tij[0] /= n1; tij[1] /= n1; tij[2] /= n1;
                double tji[3] = {vi[0] - d*vj[0], vi[1] - d*vj[1], vi[2] - d*vj[2]};
                double n2 = sqrt(tji[0]*tji[0] + tji[1]*tji[1] + tji[2]*tji[2]);
                tji[0] /= n2; tji[1] /= n2; tji[2] /= n2;
                psi_ij = atan2(tij[0]*e2i[0]+tij[1]*e2i[1]+tij[2]*e2i[2],
                               tij[0]*e1i[0]+tij[1]*e1i[1]+tij[2]*e1i[2]);
                psi_ji = atan2(tji[0]*e2j[0]+tji[1]*e2j[1]+tji[2]*e2j[2],
                               tji[0]*e1j[0]+tji[1]*e1j[1]+tji[2]*e1j[2]);
            } else {
                psi_ij = 0.0;
                psi_ji = atan2(e1i[0]*e2j[0]+e1i[1]*e2j[1]+e1i[2]*e2j[2],
                               e1i[0]*e1j[0]+e1i[1]*e1j[1]+e1i[2]*e1j[2]);
            }
            S->pair_cls[p] = cls;
            S->pair_i[p] = i;
            S->pair_j[p] = j;
            S->pair_psi_i[p] = psi_ij;
            S->pair_psi_j[p] = psi_ji;
            p++;
        }
    }

    /* Precompute 2D grids with exact (f, f1, f2) and central-diff f12 */
    S->N0 = N0; S->N1 = N1; S->N2 = N2; S->NS = NS;
    S->dmin_S = 0.02; /* ~1.15 deg; below this use exact formula */
    S->tab0 = (double *)malloc((size_t)4 * N0 * N0 * sizeof(double));
    S->tab1 = (double *)malloc((size_t)4 * N1 * N1 * sizeof(double));
    S->tab2 = (double *)malloc((size_t)2 * N2 * sizeof(double));
    S->tabS = (double *)malloc((size_t)2 * (NS + 1) * sizeof(double));

    double beta0 = acos(1.0 / sqrt(5.0));
    double beta1 = acos(-1.0 / sqrt(5.0));
    double h0 = 2.0 * M_PI / (double)N0;
    for (int a = 0; a < N0; a++) {
        double th1 = a * h0;
        for (int b = 0; b < N0; b++) {
            double th2 = b * h0;
            double v, v1, v2;
            eval_unit_pair_2d(nq, S->xs, S->st, S->q1, beta0, th1, th2, &v, &v1, &v2);
            int idx = 4 * (a * N0 + b);
            S->tab0[idx + 0] = v;
            S->tab0[idx + 1] = v1;
            S->tab0[idx + 2] = v2;
        }
    }
    for (int a = 0; a < N0; a++) {
        int am = (a - 1 + N0) % N0, ap = (a + 1) % N0;
        for (int b = 0; b < N0; b++) {
            int bm = (b - 1 + N0) % N0, bp = (b + 1) % N0;
            double d12_a = (S->tab0[4 * (ap * N0 + b) + 2] - S->tab0[4 * (am * N0 + b) + 2]) / (2.0 * h0);
            double d12_b = (S->tab0[4 * (a * N0 + bp) + 1] - S->tab0[4 * (a * N0 + bm) + 1]) / (2.0 * h0);
            S->tab0[4 * (a * N0 + b) + 3] = 0.5 * (d12_a + d12_b);
        }
    }

    double h1 = 2.0 * M_PI / (double)N1;
    for (int a = 0; a < N1; a++) {
        double th1 = a * h1;
        for (int b = 0; b < N1; b++) {
            double th2 = b * h1;
            double v, v1, v2;
            eval_unit_pair_2d(nq, S->xs, S->st, S->q1, beta1, th1, th2, &v, &v1, &v2);
            int idx = 4 * (a * N1 + b);
            S->tab1[idx + 0] = v;
            S->tab1[idx + 1] = v1;
            S->tab1[idx + 2] = v2;
        }
    }
    for (int a = 0; a < N1; a++) {
        int am = (a - 1 + N1) % N1, ap = (a + 1) % N1;
        for (int b = 0; b < N1; b++) {
            int bm = (b - 1 + N1) % N1, bp = (b + 1) % N1;
            double d12_a = (S->tab1[4 * (ap * N1 + b) + 2] - S->tab1[4 * (am * N1 + b) + 2]) / (2.0 * h1);
            double d12_b = (S->tab1[4 * (a * N1 + bp) + 1] - S->tab1[4 * (a * N1 + bm) + 1]) / (2.0 * h1);
            S->tab1[4 * (a * N1 + b) + 3] = 0.5 * (d12_a + d12_b);
        }
    }

    double h2 = 2.0 * M_PI / (double)N2;
    for (int a = 0; a < N2; a++) {
        double v, vp;
        eval_unit_anti_1d(nq, S->xs, S->st, S->q1, a * h2, &v, &vp);
        S->tab2[2 * a + 0] = v;
        S->tab2[2 * a + 1] = vp;
    }

    double hS = (M_PI - S->dmin_S) / (double)NS;
    for (int a = 0; a <= NS; a++) {
        double v, vp;
        eval_unit_same_1d(nq, S->xs, S->st, S->q1, S->dmin_S + a * hS, &v, &vp);
        S->tabS[2 * a + 0] = v;
        S->tabS[2 * a + 1] = vp;
    }
    return S;
}

void surrogate_free(SurrogateModel *S) {
    if (!S) return;
    free(S->tab0);
    free(S->tab1);
    free(S->tab2);
    free(S->tabS);
    free(S);
}

static inline double wrap_2pi(double x) {
    double r = fmod(x, 2.0 * M_PI);
    return (r < 0.0) ? (r + 2.0 * M_PI) : r;
}

/* Exact bicubic Hermite interpolation on periodic N x N grid */
static inline void interp_2d_hermite(
    const double *tab, int N, double th1, double th2,
    double *v_out, double *v1_out, double *v2_out
) {
    const double inv_h = (double)N / (2.0 * M_PI);
    const double h = (2.0 * M_PI) / (double)N;
    double x = wrap_2pi(th1) * inv_h;
    double y = wrap_2pi(th2) * inv_h;
    int i0 = (int)x; if (i0 >= N) i0 = N - 1;
    int j0 = (int)y; if (j0 >= N) j0 = N - 1;
    int i1 = (i0 + 1 == N) ? 0 : (i0 + 1);
    int j1 = (j0 + 1 == N) ? 0 : (j0 + 1);
    double u = x - (double)i0;
    double v = y - (double)j0;

    double u2 = u * u, u3 = u2 * u;
    double v2 = v * v, v3 = v2 * v;
    double hu0 = 2.0*u3 - 3.0*u2 + 1.0, hu1 = -2.0*u3 + 3.0*u2;
    double hu2 = u3 - 2.0*u2 + u,       hu3 = u3 - u2;
    double dhu0 = 6.0*u2 - 6.0*u,       dhu1 = -6.0*u2 + 6.0*u;
    double dhu2 = 3.0*u2 - 4.0*u + 1.0, dhu3 = 3.0*u2 - 2.0*u;

    double hv0 = 2.0*v3 - 3.0*v2 + 1.0, hv1 = -2.0*v3 + 3.0*v2;
    double hv2 = v3 - 2.0*v2 + v,       hv3 = v3 - v2;
    double dhv0 = 6.0*v2 - 6.0*v,       dhv1 = -6.0*v2 + 6.0*v;
    double dhv2 = 3.0*v2 - 4.0*v + 1.0, dhv3 = 3.0*v2 - 2.0*v;

    const double *c00 = tab + 4 * (i0 * N + j0);
    const double *c10 = tab + 4 * (i1 * N + j0);
    const double *c01 = tab + 4 * (i0 * N + j1);
    const double *c11 = tab + 4 * (i1 * N + j1);

    /* Combine along u first for each of the 4 v-basis slots */
    double a0 = hu0*c00[0] + hu1*c10[0] + h*(hu2*c00[1] + hu3*c10[1]);
    double a1 = hu0*c01[0] + hu1*c11[0] + h*(hu2*c01[1] + hu3*c11[1]);
    double a2 = h*(hu0*c00[2] + hu1*c10[2] + h*(hu2*c00[3] + hu3*c10[3]));
    double a3 = h*(hu0*c01[2] + hu1*c11[2] + h*(hu2*c01[3] + hu3*c11[3]));

    double da0 = dhu0*c00[0] + dhu1*c10[0] + h*(dhu2*c00[1] + dhu3*c10[1]);
    double da1 = dhu0*c01[0] + dhu1*c11[0] + h*(dhu2*c01[1] + dhu3*c11[1]);
    double da2 = h*(dhu0*c00[2] + dhu1*c10[2] + h*(dhu2*c00[3] + dhu3*c10[3]));
    double da3 = h*(dhu0*c01[2] + dhu1*c11[2] + h*(dhu2*c01[3] + dhu3*c11[3]));

    *v_out  = a0*hv0 + a1*hv1 + a2*hv2 + a3*hv3;
    *v1_out = (da0*hv0 + da1*hv1 + da2*hv2 + da3*hv3) * inv_h;
    *v2_out = (a0*dhv0 + a1*dhv1 + a2*dhv2 + a3*dhv3) * inv_h;
}

static inline void interp_1d_periodic_hermite(
    const double *tab, int N, double s, double *v_out, double *vp_out
) {
    const double inv_h = (double)N / (2.0 * M_PI);
    const double h = (2.0 * M_PI) / (double)N;
    double x = wrap_2pi(s) * inv_h;
    int i0 = (int)x; if (i0 >= N) i0 = N - 1;
    int i1 = (i0 + 1 == N) ? 0 : (i0 + 1);
    double u = x - (double)i0;
    double u2 = u * u, u3 = u2 * u;
    double f0 = tab[2 * i0], d0 = tab[2 * i0 + 1];
    double f1 = tab[2 * i1], d1 = tab[2 * i1 + 1];
    *v_out  = (2*u3 - 3*u2 + 1)*f0 + (-2*u3 + 3*u2)*f1 + h*((u3 - 2*u2 + u)*d0 + (u3 - u2)*d1);
    *vp_out = ((6*u2 - 6*u)*f0 + (-6*u2 + 6*u)*f1) * inv_h + (3*u2 - 4*u + 1)*d0 + (3*u2 - 2*u)*d1;
}

static inline void interp_same_1d(
    const SurrogateModel *S, double dphi_signed, double *v_out, double *vd_out
) {
    /* Map signed diff to [-pi, pi] */
    double d = fmod(dphi_signed + M_PI, 2.0 * M_PI);
    if (d < 0.0) d += 2.0 * M_PI;
    d -= M_PI;
    double sgn = (d >= 0.0) ? 1.0 : -1.0;
    double ad = fabs(d);
    if (ad < S->dmin_S) {
        double v, vd;
        eval_unit_same_1d(S->nq, S->xs, S->st, S->q1, ad, &v, &vd);
        *v_out = v;
        *vd_out = sgn * vd;
        return;
    }
    const double h = (M_PI - S->dmin_S) / (double)S->NS;
    const double inv_h = 1.0 / h;
    double x = (ad - S->dmin_S) * inv_h;
    int i0 = (int)x;
    if (i0 >= S->NS) i0 = S->NS - 1;
    if (i0 < 0) i0 = 0;
    double u = x - (double)i0;
    double u2 = u * u, u3 = u2 * u;
    double f0 = S->tabS[2 * i0],     d0 = S->tabS[2 * i0 + 1];
    double f1 = S->tabS[2 * (i0+1)], d1 = S->tabS[2 * (i0+1) + 1];
    *v_out = (2*u3 - 3*u2 + 1)*f0 + (-2*u3 + 3*u2)*f1 + h*((u3 - 2*u2 + u)*d0 + (u3 - u2)*d1);
    double vp = ((6*u2 - 6*u)*f0 + (-6*u2 + 6*u)*f1) * inv_h + (3*u2 - 4*u + 1)*d0 + (3*u2 - 2*u)*d1;
    *vd_out = sgn * vp;
}

double surrogate_energy_grad(const SurrogateModel *S, int m, const double *phis, double *grad) {
    int n_arms = 12 * m;
    for (int k = 0; k < n_arms; k++) grad[k] = 0.0;
    double inv_m2 = 1.0 / ((double)m * (double)m);
    double E = 12.0 * (double)m * S->e_self_unit;

    /* Intra-vertex arm-arm repulsion */
    for (int i = 0; i < 12; i++) {
        int base = i * m;
        for (int a = 0; a < m; a++) {
            double pa = phis[base + a];
            for (int b = a + 1; b < m; b++) {
                double v, vd;
                interp_same_1d(S, pa - phis[base + b], &v, &vd);
                E += v;
                grad[base + a] += vd;
                grad[base + b] -= vd;
            }
        }
    }

    /* Inter-vertex arm-arm interactions across 66 vertex pairs */
    for (int p = 0; p < 66; p++) {
        int cls = S->pair_cls[p];
        int bi = S->pair_i[p] * m;
        int bj = S->pair_j[p] * m;
        double psi_i = S->pair_psi_i[p];
        double psi_j = S->pair_psi_j[p];
        if (cls == 0) {
            for (int a = 0; a < m; a++) {
                double th1 = phis[bi + a] - psi_i;
                double ga = 0.0;
                for (int b = 0; b < m; b++) {
                    double v, v1, v2;
                    interp_2d_hermite(S->tab0, S->N0, th1, phis[bj + b] - psi_j, &v, &v1, &v2);
                    E += v;
                    ga += v1;
                    grad[bj + b] += v2;
                }
                grad[bi + a] += ga;
            }
        } else if (cls == 1) {
            for (int a = 0; a < m; a++) {
                double th1 = phis[bi + a] - psi_i;
                double ga = 0.0;
                for (int b = 0; b < m; b++) {
                    double v, v1, v2;
                    interp_2d_hermite(S->tab1, S->N1, th1, phis[bj + b] - psi_j, &v, &v1, &v2);
                    E += v;
                    ga += v1;
                    grad[bj + b] += v2;
                }
                grad[bi + a] += ga;
            }
        } else {
            for (int a = 0; a < m; a++) {
                double th1 = phis[bi + a] - psi_i;
                double ga = 0.0;
                for (int b = 0; b < m; b++) {
                    double v, vp;
                    interp_1d_periodic_hermite(S->tab2, S->N2, th1 + phis[bj + b] - psi_j, &v, &vp);
                    E += v;
                    ga += vp;
                    grad[bj + b] += vp;
                }
                grad[bi + a] += ga;
            }
        }
    }

    for (int k = 0; k < n_arms; k++) grad[k] *= inv_m2;
    return E * inv_m2;
}

/* ============================================================================
 * Fast L-BFGS Optimizer in C (with strong Wolfe / Armijo backtracking line search)
 * ============================================================================ */
static double dot_vec(int n, const double *a, const double *b) {
    double s = 0.0;
    for (int i = 0; i < n; i++) s += a[i] * b[i];
    return s;
}

static double max_abs(int n, const double *a) {
    double mx = 0.0;
    for (int i = 0; i < n; i++) {
        double v = fabs(a[i]);
        if (v > mx) mx = v;
    }
    return mx;
}

int lbfgs_optimize_surrogate(
    const SurrogateModel *S, int m, double *x,
    int maxiter, double gtol, double *f_out, double *ginf_out
) {
    int n = 12 * m;
    const int M = 20;
    double *g = (double *)malloc((size_t)n * sizeof(double));
    double *x_new = (double *)malloc((size_t)n * sizeof(double));
    double *g_new = (double *)malloc((size_t)n * sizeof(double));
    double *q = (double *)malloc((size_t)n * sizeof(double));
    double *d = (double *)malloc((size_t)n * sizeof(double));
    double *s_hist = (double *)malloc((size_t)M * n * sizeof(double));
    double *y_hist = (double *)malloc((size_t)M * n * sizeof(double));
    double rho[20], alpha_arr[20];

    double f = surrogate_energy_grad(S, m, x, g);
    int k_hist = 0, head = 0;
    int iter = 0;

    for (iter = 0; iter < maxiter; iter++) {
        double ginf = max_abs(n, g);
        if (ginf <= gtol) break;

        /* Two-loop L-BFGS direction */
        memcpy(q, g, (size_t)n * sizeof(double));
        int cnt = (k_hist < M) ? k_hist : M;
        for (int i = cnt - 1; i >= 0; i--) {
            int idx = (head - cnt + i + M) % M;
            double a = rho[idx] * dot_vec(n, s_hist + (size_t)idx * n, q);
            alpha_arr[i] = a;
            const double *yi = y_hist + (size_t)idx * n;
            for (int j = 0; j < n; j++) q[j] -= a * yi[j];
        }
        double gamma = 1.0;
        if (cnt > 0) {
            int last = (head - 1 + M) % M;
            double yy = dot_vec(n, y_hist + (size_t)last * n, y_hist + (size_t)last * n);
            if (yy > 1e-40) gamma = 1.0 / (rho[last] * yy);
        } else {
            gamma = (ginf > 1e-30) ? (0.15 / ginf) : 1.0;
        }
        for (int j = 0; j < n; j++) d[j] = gamma * q[j];
        for (int i = 0; i < cnt; i++) {
            int idx = (head - cnt + i + M) % M;
            double b = rho[idx] * dot_vec(n, y_hist + (size_t)idx * n, d);
            const double *si = s_hist + (size_t)idx * n;
            double diff = alpha_arr[i] - b;
            for (int j = 0; j < n; j++) d[j] += diff * si[j];
        }
        for (int j = 0; j < n; j++) d[j] = -d[j];

        double dg = dot_vec(n, d, g);
        if (dg >= 0.0) {
            k_hist = 0;
            double sc = (ginf > 1e-30) ? (0.05 / ginf) : 1.0;
            for (int j = 0; j < n; j++) d[j] = -sc * g[j];
            dg = dot_vec(n, d, g);
        }

        double dmax = max_abs(n, d);
        double step = (dmax > 0.6) ? (0.6 / dmax) : 1.0;
        double f_new = f;
        int ok = 0;
        for (int ls = 0; ls < 30; ls++) {
            for (int j = 0; j < n; j++) x_new[j] = x[j] + step * d[j];
            f_new = surrogate_energy_grad(S, m, x_new, g_new);
            if (f_new <= f + 1e-4 * step * dg) {
                ok = 1;
                break;
            }
            step *= 0.5;
        }
        if (!ok) {
            if (k_hist > 0) {
                k_hist = 0;
                continue;
            }
            break;
        }

        double *si = s_hist + (size_t)head * n;
        double *yi = y_hist + (size_t)head * n;
        for (int j = 0; j < n; j++) {
            si[j] = x_new[j] - x[j];
            yi[j] = g_new[j] - g[j];
        }
        double sy = dot_vec(n, si, yi);
        double ss = dot_vec(n, si, si);
        double yy = dot_vec(n, yi, yi);
        if (sy > 1e-12 * sqrt(ss * yy) && sy > 1e-35) {
            rho[head] = 1.0 / sy;
            head = (head + 1) % M;
            k_hist++;
        }

        memcpy(x, x_new, (size_t)n * sizeof(double));
        memcpy(g, g_new, (size_t)n * sizeof(double));
        f = f_new;
    }

    for (int j = 0; j < n; j++) x[j] = wrap_2pi(x[j]);
    *f_out = f;
    *ginf_out = max_abs(n, g);
    free(g); free(x_new); free(g_new); free(q); free(d); free(s_hist); free(y_hist);
    return iter;
}

/* Fast L-BFGS Optimizer directly on EXACT full-quadrature energy & gradient */
int lbfgs_optimize_exact(
    int m, int nq,
    const double *verts, const double *e1s, const double *e2s,
    const double *xs, const double *ws, double q_rem,
    double *x, int maxiter, double gtol, double *f_out, double *ginf_out
) {
    int n = 12 * m;
    const int M = 25;
    double *g = (double *)malloc((size_t)n * sizeof(double));
    double *x_new = (double *)malloc((size_t)n * sizeof(double));
    double *g_new = (double *)malloc((size_t)n * sizeof(double));
    double *q = (double *)malloc((size_t)n * sizeof(double));
    double *d = (double *)malloc((size_t)n * sizeof(double));
    double *s_hist = (double *)malloc((size_t)M * n * sizeof(double));
    double *y_hist = (double *)malloc((size_t)M * n * sizeof(double));
    double rho[25], alpha_arr[25];

    double f = exact_free_arms_energy_grad(m, nq, verts, e1s, e2s, xs, ws, q_rem, x, g);
    int k_hist = 0, head = 0;
    int iter = 0;

    for (iter = 0; iter < maxiter; iter++) {
        double ginf = max_abs(n, g);
        if (ginf <= gtol) break;

        memcpy(q, g, (size_t)n * sizeof(double));
        int cnt = (k_hist < M) ? k_hist : M;
        for (int i = cnt - 1; i >= 0; i--) {
            int idx = (head - cnt + i + M) % M;
            double a = rho[idx] * dot_vec(n, s_hist + (size_t)idx * n, q);
            alpha_arr[i] = a;
            const double *yi = y_hist + (size_t)idx * n;
            for (int j = 0; j < n; j++) q[j] -= a * yi[j];
        }
        double gamma = 1.0;
        if (cnt > 0) {
            int last = (head - 1 + M) % M;
            double yy = dot_vec(n, y_hist + (size_t)last * n, y_hist + (size_t)last * n);
            if (yy > 1e-40) gamma = 1.0 / (rho[last] * yy);
        } else {
            /* Starting near surrogate min: pick tiny probing step if ginf small, else 0.05 */
            gamma = (ginf > 1e-30) ? (fmin(0.05, 1e4 * ginf) / ginf) : 1.0;
            if (gamma < 1.0) gamma = 0.05 / ginf;
        }
        for (int j = 0; j < n; j++) d[j] = gamma * q[j];
        for (int i = 0; i < cnt; i++) {
            int idx = (head - cnt + i + M) % M;
            double b = rho[idx] * dot_vec(n, y_hist + (size_t)idx * n, d);
            const double *si = s_hist + (size_t)idx * n;
            double diff = alpha_arr[i] - b;
            for (int j = 0; j < n; j++) d[j] += diff * si[j];
        }
        for (int j = 0; j < n; j++) d[j] = -d[j];

        double dg = dot_vec(n, d, g);
        if (dg >= 0.0) {
            k_hist = 0;
            double sc = (ginf > 1e-30) ? (0.01 / ginf) : 1.0;
            for (int j = 0; j < n; j++) d[j] = -sc * g[j];
            dg = dot_vec(n, d, g);
        }

        double dmax = max_abs(n, d);
        double step = (dmax > 0.5) ? (0.5 / dmax) : 1.0;
        double f_new = f;
        int ok = 0;
        for (int ls = 0; ls < 16; ls++) {
            for (int j = 0; j < n; j++) x_new[j] = x[j] + step * d[j];
            f_new = exact_free_arms_energy_grad(m, nq, verts, e1s, e2s, xs, ws, q_rem, x_new, g_new);
            if (f_new <= f + 1e-4 * step * dg) {
                ok = 1;
                break;
            }
            if (fabs(step * dg) < 1e-17 && max_abs(n, g_new) < ginf) {
                ok = 1;
                break;
            }
            step *= 0.5;
        }
        if (!ok) {
            if (ginf < 1e-9) break;
            if (k_hist > 0) {
                k_hist = 0;
                continue;
            }
            break;
        }

        double *si = s_hist + (size_t)head * n;
        double *yi = y_hist + (size_t)head * n;
        for (int j = 0; j < n; j++) {
            si[j] = x_new[j] - x[j];
            yi[j] = g_new[j] - g[j];
        }
        double sy = dot_vec(n, si, yi);
        double ss = dot_vec(n, si, si);
        double yy = dot_vec(n, yi, yi);
        if (sy > 1e-12 * sqrt(ss * yy) && sy > 1e-35) {
            rho[head] = 1.0 / sy;
            head = (head + 1) % M;
            k_hist++;
        }

        memcpy(x, x_new, (size_t)n * sizeof(double));
        memcpy(g, g_new, (size_t)n * sizeof(double));
        f = f_new;
    }

    for (int j = 0; j < n; j++) x[j] = wrap_2pi(x[j]);
    *f_out = f;
    *ginf_out = max_abs(n, g);
    free(g); free(x_new); free(g_new); free(q); free(d); free(s_hist); free(y_hist);
    return iter;
}

/* Batch multi-start L-BFGS on surrogate */
void lbfgs_batch_surrogate(
    const SurrogateModel *S, int m, int n_starts,
    double *xs_batch, int maxiter, double gtol,
    double *fs_out, double *ginfs_out
) {
    int n = 12 * m;
    for (int s = 0; s < n_starts; s++) {
        lbfgs_optimize_surrogate(S, m, xs_batch + (size_t)s * n, maxiter, gtol,
                                 fs_out + s, ginfs_out + s);
    }
}
