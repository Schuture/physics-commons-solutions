/*
 * Fast cache-local exact-tilt causal GD DMFT solver for d->inf harmonic soft spheres.
 * Exact Volterra-Gaussian-bridge reformulation with analytical exp(h_0) elimination.
 *
 * Also dumps the final-time two-time slice (R(t_max, t'), MR(t_max, t'), MC(t_max, t'),
 * C(t_max, t')) to <out_csv>.row.csv to verify TTI directly!
 *
 * Compile: gcc -O3 -march=native -funroll-loops dmft_eq_fast.c -lm -o dmft_eq_fast
 * Usage:   ./dmft_eq_fast phi T_g dt t_max n_mc seed h_pad out_csv [n_corr=1] [geom_r=1.0] [dt_cap=0.1]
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

typedef struct { uint64_t s[4]; } rng_t;
static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static void rng_seed(rng_t *r, uint64_t seed) {
    uint64_t x = seed + 0x123456789abcdefULL;
    for (int i = 0; i < 4; i++) r->s[i] = splitmix64(&x);
}
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_u64(rng_t *r) {
    uint64_t res = rotl(r->s[1] * 5, 7) * 9;
    uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0]; r->s[3] ^= r->s[1]; r->s[1] ^= r->s[2]; r->s[0] ^= r->s[3];
    r->s[2] ^= t; r->s[3] = rotl(r->s[3], 45);
    return res;
}
static inline double rng_u(rng_t *r) { return ((rng_u64(r) >> 11) + 0.5) * (1.0 / 9007199254740992.0); }
static inline double rng_n(rng_t *r) {
    return sqrt(-2.0 * log(rng_u(r))) * cos(2.0 * M_PI * rng_u(r));
}

static double erfcx_d(double x) {
    if (x < 26.0) return exp(x * x) * erfc(x);
    double inv2x2 = 0.5 / (x * x), sum = 1.0, term = 1.0;
    for (int k = 1; k <= 12; k++) { term *= -(2 * k - 1) * inv2x2; sum += term; }
    return sum / (sqrt(M_PI) * x);
}
static double log_erfc_d(double x) {
    if (x < 26.0) return log(erfc(x));
    return -x * x + log(erfcx_d(x));
}
static double norm_ppf(double p) {
    if (p <= 1e-16) p = 1e-16;
    if (p >= 1.0 - 1e-16) p = 1.0 - 1e-16;
    static const double a[] = {
        -3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
        1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00
    };
    static const double b[] = {
        -5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
        6.680131188771972e+01, -1.328068155288572e+01
    };
    static const double c[] = {
        -7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
        -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00
    };
    static const double d[] = {
        7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
        3.754408661907416e+00
    };
    double q, r, x;
    if (p < 0.02425) {
        q = sqrt(-2.0 * log(p));
        x = (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1.0);
    } else if (p <= 1.0 - 0.02425) {
        q = p - 0.5; r = q * q;
        x = (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q / (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1.0);
    } else {
        q = sqrt(-2.0 * log(1.0 - p));
        x = -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1.0);
    }
    double e = 0.5 * erfc(-x / M_SQRT2) - p;
    double u = e * sqrt(2.0 * M_PI) * exp(0.5 * x * x);
    return x - u / (1.0 + 0.5 * x * u);
}
static double sample_trunc_normal_gt(double mu, double s, double lower, double u, rng_t *rng) {
    double a = (lower - mu) / s;
    if (a < 3.5) {
        double p_lo = 0.5 * erfc(-a / M_SQRT2);
        return mu + s * norm_ppf(p_lo + u * (1.0 - p_lo));
    }
    double alpha = 0.5 * (a + sqrt(a * a + 4.0));
    while (1) {
        double z = a - log(rng_u(rng)) / alpha;
        if (log(rng_u(rng)) <= -0.5 * (z - alpha) * (z - alpha)) return mu + s * z;
    }
}
static double log_P_harm(double A, double beta_g, double h) {
    if (A <= 1e-30) return h - beta_g * ((h < 0.0) ? 0.5 * h * h : 0.0);
    if (beta_g == 0.0) return h;
    double mu = h + 0.5 * A, s = sqrt(A), x1 = -mu / (M_SQRT2 * s);
    double log_t1 = h - M_LN2 + log_erfc_d(x1);
    if (isinf(beta_g)) return log_t1;
    double fac = 1.0 + beta_g * A, x2 = mu / sqrt(2.0 * A * fac);
    double log_e2 = (x2 <= 0.0) ? (-0.5 * beta_g * mu * mu / fac + log_erfc_d(x2))
                                : (-0.5 * mu * mu / A + log(erfcx_d(x2)));
    double log_t2 = h - 0.5 * log(fac) - M_LN2 + log_e2;
    double mx = (log_t1 > log_t2) ? log_t1 : log_t2;
    return mx + log(exp(log_t1 - mx) + exp(log_t2 - mx));
}
static double sample_h0_given_ht(double ht, double A, double beta_g, rng_t *rng) {
    if (A <= 1e-30) return ht;
    if (beta_g == 0.0) return ht + 0.5 * A + sqrt(A) * rng_n(rng);
    double mu = ht + 0.5 * A, s = sqrt(A);
    if (isinf(beta_g)) return sample_trunc_normal_gt(mu, s, 0.0, rng_u(rng), rng);
    double x1 = -mu / (M_SQRT2 * s), log_t1 = -M_LN2 + log_erfc_d(x1);
    double fac = 1.0 + beta_g * A, x2 = mu / sqrt(2.0 * A * fac);
    double log_e2 = (x2 <= 0.0) ? (-0.5 * beta_g * mu * mu / fac + log_erfc_d(x2))
                                : (-0.5 * mu * mu / A + log(erfcx_d(x2)));
    double log_t2 = -0.5 * log(fac) - M_LN2 + log_e2;
    double mx = (log_t1 > log_t2) ? log_t1 : log_t2;
    double w1 = exp(log_t1 - mx), w2 = exp(log_t2 - mx);
    if (rng_u(rng) < w1 / (w1 + w2)) return sample_trunc_normal_gt(mu, s, 0.0, rng_u(rng), rng);
    return -sample_trunc_normal_gt(-mu / fac, s / sqrt(fac), 0.0, rng_u(rng), rng);
}
static void sample_ht_pair(int n_mc, double A, double beta_g, double h_pad,
                           double u_strat, rng_t *rng, double *ht_out, double *w_out) {
    if (beta_g == 0.0) {
        double u = (u_strat < 1e-16) ? 1e-16 : u_strat;
        *ht_out = h_pad + log(u);
        *w_out = exp(h_pad) / n_mc;
        return;
    }
    double s_p = isinf(beta_g) ? fmax(sqrt(A), 0.1) : sqrt(A + 1.0 / beta_g);
    double mu_p = s_p * s_p;
    double y = sample_trunc_normal_gt(0.0, s_p, mu_p - h_pad, u_strat, rng);
    double ht = mu_p - y;
    double x_c = (mu_p - h_pad) / (M_SQRT2 * s_p);
    double log_Z_p = -M_LN2 + log_erfc_d(x_c);
    double z = (ht - mu_p) / s_p;
    double log_pdf = -0.5 * log(2.0 * M_PI) - log(s_p) - 0.5 * z * z - log_Z_p;
    double lw = log_P_harm(A, beta_g, ht) - log_pdf;
    *ht_out = ht;
    *w_out = (lw < -740.0) ? 0.0 : exp(lw) / n_mc;
}

/* Exact symmetric eigendecomposition via Householder tridiagonalization (tred2)
 * + implicit-shift QL (tqli), clipping negative eigenvalues (100% immune to
 * non-PSD MC noise in C!). Returns rank r kept, fills L_out (m x r row-major)
 * such that L_out * L_out^T ≈ A_psd.
 */
static double pythag_d(double a, double b) {
    double aa = fabs(a), ab = fabs(b);
    if (aa > ab) { double r = ab / aa; return aa * sqrt(1.0 + r * r); }
    if (ab == 0.0) return 0.0;
    double r = aa / ab;
    return ab * sqrt(1.0 + r * r);
}
static int eigh_factor(int m, double *A, double *L_out, double tol_rel, double *d, double *e) {
    /* tred2: reduces symmetric A (m x m) to tridiagonal (d, e), Q stored in A */
    for (int i = m - 1; i > 0; i--) {
        int l = i - 1;
        double h = 0.0, scale = 0.0;
        if (l > 0) {
            for (int k = 0; k <= l; k++) scale += fabs(A[(size_t)i * m + k]);
            if (scale == 0.0) {
                e[i] = A[(size_t)i * m + l];
            } else {
                for (int k = 0; k <= l; k++) {
                    A[(size_t)i * m + k] /= scale;
                    h += A[(size_t)i * m + k] * A[(size_t)i * m + k];
                }
                double f = A[(size_t)i * m + l];
                double g = (f >= 0.0) ? -sqrt(h) : sqrt(h);
                e[i] = scale * g;
                h -= f * g;
                A[(size_t)i * m + l] = f - g;
                f = 0.0;
                for (int j = 0; j <= l; j++) {
                    A[(size_t)j * m + i] = A[(size_t)i * m + j] / h;
                    g = 0.0;
                    for (int k = 0; k <= j; k++) g += A[(size_t)j * m + k] * A[(size_t)i * m + k];
                    for (int k = j + 1; k <= l; k++) g += A[(size_t)k * m + j] * A[(size_t)i * m + k];
                    e[j] = g / h;
                    f += e[j] * A[(size_t)i * m + j];
                }
                double hh = f / (h + h);
                for (int j = 0; j <= l; j++) {
                    f = A[(size_t)i * m + j];
                    g = e[j] - hh * f;
                    e[j] = g;
                    for (int k = 0; k <= j; k++)
                        A[(size_t)j * m + k] -= (f * e[k] + g * A[(size_t)i * m + k]);
                }
            }
        } else {
            e[i] = A[(size_t)i * m + l];
        }
        d[i] = h;
    }
    d[0] = 0.0; e[0] = 0.0;
    for (int i = 0; i < m; i++) {
        int l = i - 1;
        if (d[i] != 0.0) {
            for (int j = 0; j <= l; j++) {
                double g = 0.0;
                for (int k = 0; k <= l; k++) g += A[(size_t)i * m + k] * A[(size_t)k * m + j];
                for (int k = 0; k <= l; k++) A[(size_t)k * m + j] -= g * A[(size_t)k * m + i];
            }
        }
        d[i] = A[(size_t)i * m + i];
        A[(size_t)i * m + i] = 1.0;
        for (int j = 0; j <= l; j++) { A[(size_t)j * m + i] = 0.0; A[(size_t)i * m + j] = 0.0; }
    }
    /* tqli: eigenvalues in d, eigenvectors as columns of A */
    for (int i = 1; i < m; i++) e[i - 1] = e[i];
    e[m - 1] = 0.0;
    for (int l = 0; l < m; l++) {
        int iter = 0, mm;
        do {
            for (mm = l; mm < m - 1; mm++) {
                double dd = fabs(d[mm]) + fabs(d[mm + 1]);
                if (fabs(e[mm]) + dd == dd) break;
            }
            if (mm != l) {
                if (iter++ >= 60) break;
                double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
                double r = pythag_d(g, 1.0);
                g = d[mm] - d[l] + e[l] / (g + ((g >= 0.0) ? fabs(r) : -fabs(r)));
                double s = 1.0, c = 1.0, p = 0.0;
                int i;
                for (i = mm - 1; i >= l; i--) {
                    double f = s * e[i], b = c * e[i];
                    r = pythag_d(f, g);
                    e[i + 1] = r;
                    if (r == 0.0) { d[i + 1] -= p; e[mm] = 0.0; break; }
                    s = f / r; c = g / r;
                    g = d[i + 1] - p;
                    r = (d[i] - g) * s + 2.0 * c * b;
                    p = s * r;
                    d[i + 1] = g + p;
                    g = c * r - b;
                    for (int k = 0; k < m; k++) {
                        f = A[(size_t)k * m + i + 1];
                        A[(size_t)k * m + i + 1] = s * A[(size_t)k * m + i] + c * f;
                        A[(size_t)k * m + i] = c * A[(size_t)k * m + i] - s * f;
                    }
                }
                if (r == 0.0 && i >= l) continue;
                d[l] -= p; e[l] = g; e[mm] = 0.0;
            }
        } while (mm != l);
    }
    double max_ev = 0.0;
    for (int i = 0; i < m; i++) if (d[i] > max_ev) max_ev = d[i];
    if (max_ev <= 1e-30) return 0;
    double tol = fmax(0.0, tol_rel * max_ev);
    int rank = 0;
    for (int j = 0; j < m; j++) {
        if (d[j] > tol) {
            double sq = sqrt(d[j]);
            for (int i = 0; i < m; i++) L_out[(size_t)i * m + rank] = A[(size_t)i * m + j] * sq;
            rank++;
        }
    }
    /* Repack row-major to stride=rank */
    if (rank < m && rank > 0) {
        for (int i = 1; i < m; i++)
            memmove(L_out + (size_t)i * rank, L_out + (size_t)i * m, (size_t)rank * sizeof(double));
    }
    return rank;
}

static void compute_row_fast(
    int N, int i, const double *t, const double *R, const double *C, const double *Dr,
    double phi_hat, double beta_g, int n_mc, double h_pad, uint64_t seed,
    double *kappa_i, double *c_i, double *p_i, double *e_i,
    double *mc_row, double *mr_row,
    double *W, double *WT, double *R2T, double *L, double *Ltmp, double *diag,
    double *cond_cov, double *cond_mean, double *gain,
    double *hn, double *q_adj, double *u_perm, double *z_vec, double *inv_d, int *neg_idx
) {
    rng_t rng; rng_seed(&rng, seed);
    for (int m = 0; m < n_mc; m++) u_perm[m] = (m + rng_u(&rng)) / n_mc;
    for (int m = n_mc - 1; m > 0; m--) {
        int j = (int)(rng_u(&rng) * (m + 1)); if (j > m) j = m;
        double tmp = u_perm[m]; u_perm[m] = u_perm[j]; u_perm[j] = tmp;
    }
    if (i == 0) {
        double c0 = 0.0, p0 = 0.0, e0 = 0.0;
        for (int m = 0; m < n_mc; m++) {
            double ht, w_ht;
            sample_ht_pair(n_mc, 0.0, beta_g, 0.0, u_perm[m], &rng, &ht, &w_ht);
            if (ht < 0.0) {
                double pref = 0.5 * phi_hat * w_ht;
                c0 += pref; p0 -= pref * ht; e0 += 0.5 * pref * ht * ht;
            }
        }
        *c_i = c0; *p_i = p0; *e_i = e0; *kappa_i = c0 - p0;
        mc_row[0] = 2.0 * e0; mr_row[0] = c0;
        return;
    }

    int st = i + 1;
    for (int a = 0; a < st; a++) {
        for (int b = 0; b <= a; b++) {
            double tw = 0.0;
            if (a > 0) {
                if (b == 0) tw = 0.5 * (t[1] - t[0]);
                else if (b == a) tw = 0.5 * (t[a] - t[a - 1]);
                else tw = 0.5 * (t[b + 1] - t[b - 1]);
            }
            double r2 = 2.0 * R[(size_t)a * N + b];
            double w = r2 * tw;
            W[(size_t)a * st + b] = w;
            WT[(size_t)b * st + a] = w;
            R2T[(size_t)b * st + a] = r2;
        }
        inv_d[a] = 1.0 / (1.0 + W[(size_t)a * st + a]);
    }

    int mid = i - 1, rank = 0;
    double Ki = 2.0 * C[(size_t)i * N + i];
    double mu_ti = Dr[i] - Ki;
    if (mid > 0) {
        for (int a = 0; a < mid; a++) {
            int ia = a + 1;
            double kai = 2.0 * C[(size_t)ia * N + i];
            double g = (Ki > 1e-30) ? (kai / Ki) : 0.0;
            gain[a] = g;
            cond_mean[a] = (Dr[ia] - kai) - g * mu_ti;
        }
        for (int a = 0; a < mid; a++) {
            int ia = a + 1;
            double kai = 2.0 * C[(size_t)ia * N + i];
            for (int b = 0; b <= a; b++) {
                int ib = b + 1;
                double v = 2.0 * C[(size_t)ia * N + ib];
                if (Ki > 1e-30) v -= kai * (2.0 * C[(size_t)ib * N + i]) / Ki;
                cond_cov[(size_t)a * mid + b] = v;
                cond_cov[(size_t)b * mid + a] = v;
            }
        }
        rank = eigh_factor(mid, cond_cov, L, 1e-10, diag, Ltmp);
    }

    double A_i = 2.0 * Dr[i];
    double c_acc = 0.0, p_acc = 0.0, e_acc = 0.0;
    memset(mc_row, 0, (size_t)st * sizeof(double));
    memset(mr_row, 0, (size_t)st * sizeof(double));

    for (int m = 0; m < n_mc; m++) {
        double ht, w_ht;
        sample_ht_pair(n_mc, A_i, beta_g, h_pad, u_perm[m], &rng, &ht, &w_ht);
        double h0 = sample_h0_given_ht(ht, A_i, beta_g, &rng);
        double val_i = ht - h0;
        for (int r = 0; r < rank; r++) z_vec[r] = rng_n(&rng);

        int n_neg = 0;
        if (h0 < 0.0) { hn[0] = h0; neg_idx[n_neg++] = 0; } else hn[0] = 0.0;
        for (int a = 1; a < st; a++) {
            double g_free;
            if (a == i) g_free = ht;
            else {
                int ma = a - 1;
                double wm = cond_mean[ma] + gain[ma] * val_i;
                const double *La = L + (size_t)ma * rank;
                for (int r = 0; r < rank; r++) wm += La[r] * z_vec[r];
                g_free = h0 + wm;
            }
            double sum = 0.0;
            if (n_neg > 0) {
                const double *Wa = W + (size_t)a * st;
                for (int k = 0; k < n_neg; k++) { int b = neg_idx[k]; sum += Wa[b] * hn[b]; }
            }
            double rhs = g_free - sum;
            if (rhs < 0.0) { hn[a] = rhs * inv_d[a]; neg_idx[n_neg++] = a; }
            else hn[a] = 0.0;
        }
        if (n_neg > 0 && neg_idx[n_neg - 1] == i) {
            double pref = 0.5 * phi_hat * w_ht;
            double hni = hn[i], p_hni = pref * hni;
            c_acc += pref; p_acc -= p_hni; e_acc += 0.5 * p_hni * hni;
            for (int k = 0; k < n_neg; k++) { int b = neg_idx[k]; mc_row[b] += p_hni * hn[b]; }

            /* Exact O(dt^2) sparse adjoint solve on active indices ONLY:
             *   H(b, b) = D_b, so MR[i, i] += pref!
             *   For b < i: (I + W diag(D))_{>b, >b} H(>b, b) = R2(>b, b) D_b (1 - 0.5*(t[b+1]-t[b])*D_b)!
             */
            q_adj[n_neg - 1] = inv_d[i];
            for (int kb = n_neg - 2; kb >= 0; kb--) {
                int b = neg_idx[kb];
                const double *WTb = WT + (size_t)b * st;
                double s = 0.0;
                for (int ka = kb + 1; ka < n_neg; ka++) s += WTb[neg_idx[ka]] * q_adj[ka];
                q_adj[kb] = -s * inv_d[b];
            }
            mr_row[i] += pref;
            for (int kb = 0; kb < n_neg - 1; kb++) {
                int b = neg_idx[kb];
                const double *R2b = R2T + (size_t)b * st;
                double s = 0.0;
                for (int ka = kb + 1; ka < n_neg; ka++) s += R2b[neg_idx[ka]] * q_adj[ka];
                mr_row[b] += pref * (1.0 - 0.5 * (t[b + 1] - t[b])) * s;
            }
        }
    }
    *c_i = c_acc; *p_i = p_acc; *e_i = e_acc; *kappa_i = c_acc - p_acc;
}

static void advance_R_C(
    int N, int i, const double *t, const double *kappa, const double *MR, const double *MC,
    double k_i, const double *mr_i, const double *mc_i,
    const double *R, const double *C, double *R_row, double *C_row, double *tw_buf
) {
    double dt_i = t[i] - t[i - 1];
    double *tw_p = tw_buf, *tw_c = tw_buf + N;
    for (int s = 0; s < i; s++) {
        if (i == 1) tw_p[s] = 0.0;
        else if (s == 0) tw_p[s] = 0.5 * (t[1] - t[0]);
        else if (s == i - 1) tw_p[s] = 0.5 * (t[i - 1] - t[i - 2]);
        else tw_p[s] = 0.5 * (t[s + 1] - t[s - 1]);
    }
    for (int s = 0; s <= i; s++) {
        if (s == 0) tw_c[s] = 0.5 * (t[1] - t[0]);
        else if (s == i) tw_c[s] = 0.5 * dt_i;
        else tw_c[s] = 0.5 * (t[s + 1] - t[s - 1]);
    }
    const double *MRp = MR + (size_t)(i - 1) * N, *MCp = MC + (size_t)(i - 1) * N;
    double kp = kappa[i - 1];
    double inv_coeff = 1.0 / (1.0 + 0.5 * dt_i * (k_i - tw_c[i] * mr_i[i]));
    R_row[i] = 0.5;
    for (int b = 0; b < i; b++) {
        double int_p = 0.0, int_c = 0.0;
        if (b < i - 1) {
            int_p += 0.5 * (t[b + 1] - t[b]) * MRp[b] * R[(size_t)b * N + b];
            for (int s = b + 1; s < i - 1; s++) int_p += tw_p[s] * MRp[s] * R[(size_t)s * N + b];
            int_p += 0.5 * (t[i - 1] - t[i - 2]) * MRp[i - 1] * R[(size_t)(i - 1) * N + b];
        }
        int_c += 0.5 * (t[b + 1] - t[b]) * mr_i[b] * R[(size_t)b * N + b];
        for (int s = b + 1; s < i; s++) int_c += tw_c[s] * mr_i[s] * R[(size_t)s * N + b];
        double rhs_p = -kp * R[(size_t)(i - 1) * N + b] + int_p;
        R_row[b] = (R[(size_t)(i - 1) * N + b] + 0.5 * dt_i * (rhs_p + int_c)) * inv_coeff;
    }
    C_row[0] = 0.0;
    for (int b = 1; b < i; b++) {
        double src_p = 0.0, src_c = 0.0;
        const double *Rb = R + (size_t)b * N;
        for (int s = 0; s <= b; s++) {
            double twb = (s == 0) ? 0.5 * (t[1] - t[0]) : (s == b) ? 0.5 * (t[b] - t[b - 1]) : 0.5 * (t[s + 1] - t[s - 1]);
            src_p += twb * MCp[s] * Rb[s];
            src_c += twb * mc_i[s] * Rb[s];
        }
        double int_p = 0.0, int_c = 0.0;
        for (int s = 0; s < i; s++) {
            int_p += tw_p[s] * MRp[s] * C[(size_t)s * N + b];
            int_c += tw_c[s] * mr_i[s] * C[(size_t)s * N + b];
        }
        double rhs_p = -kp * C[(size_t)(i - 1) * N + b] + int_p + src_p;
        C_row[b] = (C[(size_t)(i - 1) * N + b] + 0.5 * dt_i * (rhs_p + int_c + src_c)) * inv_coeff;
    }
    double rhs_dp = -kp * C[(size_t)(i - 1) * N + (i - 1)];
    const double *Rp = R + (size_t)(i - 1) * N;
    for (int s = 0; s < i; s++) {
        rhs_dp += tw_p[s] * MRp[s] * C[(size_t)s * N + (i - 1)];
        rhs_dp += tw_p[s] * MCp[s] * Rp[s];
    }
    double int_mr = 0.0, src_dc = 0.0;
    for (int s = 0; s < i; s++) int_mr += tw_c[s] * mr_i[s] * C_row[s];
    for (int s = 0; s <= i; s++) src_dc += tw_c[s] * mc_i[s] * R_row[s];
    double cd = (C[(size_t)(i - 1) * N + (i - 1)] + dt_i * (rhs_dp + int_mr + src_dc)) / (1.0 + dt_i * (k_i - tw_c[i] * mr_i[i]));
    C_row[i] = (cd < 0.0) ? 0.0 : cd;
}

int main(int argc, char **argv) {
    if (argc < 9) {
        fprintf(stderr, "Usage: %s phi T_g dt t_max n_mc seed h_pad out_csv [n_corr=1] [geom_r=1.0] [dt_cap=0.1]\n", argv[0]);
        return 1;
    }
    double phi_hat = atof(argv[1]), T_g = atof(argv[2]), dt = atof(argv[3]), t_max = atof(argv[4]);
    int n_mc = atoi(argv[5]);
    uint64_t seed = (uint64_t)strtoull(argv[6], NULL, 10);
    double h_pad = atof(argv[7]);
    const char *out_csv = argv[8];
    int n_corr = (argc >= 10) ? atoi(argv[9]) : 1;
    double geom_r = (argc >= 11) ? atof(argv[10]) : 1.0;
    double dt_cap = (argc >= 12) ? atof(argv[11]) : 0.1;
    double beta_g = (T_g <= 0.0) ? INFINITY : (isinf(T_g) ? 0.0 : 1.0 / T_g);

    /* Build grid: uniform if geom_r <= 1.0, else dt up to t=1.0 then grow by geom_r capped at dt_cap */
    int cap = 4096, N = 0;
    double *t = (double *)malloc((size_t)cap * sizeof(double));
    t[N++] = 0.0;
    double cur_dt = dt;
    while (t[N - 1] < t_max - 1e-12) {
        double nxt = t[N - 1] + cur_dt;
        if (nxt > t_max) nxt = t_max;
        if (N >= cap) { cap *= 2; t = (double *)realloc(t, (size_t)cap * sizeof(double)); }
        t[N++] = nxt;
        if (geom_r > 1.0 && t[N - 1] >= 1.0) {
            cur_dt *= geom_r;
            if (cur_dt > dt_cap) cur_dt = dt_cap;
        }
    }

    size_t NN = (size_t)N * N;
    double *R = (double *)calloc(NN, sizeof(double));
    double *C = (double *)calloc(NN, sizeof(double));
    double *MC = (double *)calloc(NN, sizeof(double));
    double *MR = (double *)calloc(NN, sizeof(double));
    double *kappa = (double *)calloc(N, sizeof(double));
    double *c = (double *)calloc(N, sizeof(double));
    double *p = (double *)calloc(N, sizeof(double));
    double *e = (double *)calloc(N, sizeof(double));
    double *Dr = (double *)calloc(N, sizeof(double));

    double *W = (double *)malloc(NN * sizeof(double));
    double *WT = (double *)malloc(NN * sizeof(double));
    double *R2T = (double *)malloc(NN * sizeof(double));
    double *L = (double *)malloc(NN * sizeof(double));
    double *Ltmp = (double *)malloc(NN * sizeof(double));
    double *cond_cov = (double *)malloc(NN * sizeof(double));
    double *diag = (double *)malloc(N * sizeof(double));
    double *cond_mean = (double *)malloc(N * sizeof(double));
    double *gain = (double *)malloc(N * sizeof(double));
    double *hn = (double *)malloc(N * sizeof(double));
    double *q_adj = (double *)malloc(N * sizeof(double));
    double *z_vec = (double *)malloc(N * sizeof(double));
    double *inv_d = (double *)malloc(N * sizeof(double));
    int *neg_idx = (int *)malloc(N * sizeof(int));
    int n_mc0 = (n_mc < 20000) ? 20000 : n_mc;
    double *u_perm = (double *)malloc((size_t)n_mc0 * sizeof(double));
    double *R_row = (double *)malloc(N * sizeof(double));
    double *C_row = (double *)malloc(N * sizeof(double));
    double *mc_row = (double *)malloc(N * sizeof(double));
    double *mr_row = (double *)malloc(N * sizeof(double));
    double *mc_pred = (double *)malloc(N * sizeof(double));
    double *mr_pred = (double *)malloc(N * sizeof(double));
    double *tw_buf = (double *)malloc(2 * N * sizeof(double));

    clock_t t0 = clock();
    R[0] = 0.5; C[0] = 0.0; Dr[0] = 0.0;
    compute_row_fast(N, 0, t, R, C, Dr, phi_hat, beta_g, n_mc0, 0.0, seed,
                     &kappa[0], &c[0], &p[0], &e[0], mc_row, mr_row,
                     W, WT, R2T, L, Ltmp, diag, cond_cov, cond_mean, gain, hn, q_adj, u_perm, z_vec, inv_d, neg_idx);
    MC[0] = mc_row[0]; MR[0] = mr_row[0];

    double min_R = 0.5;
    for (int i = 1; i < N; i++) {
        double k_pred = kappa[i - 1];
        for (int b = 0; b < i; b++) { mc_pred[b] = MC[(size_t)(i - 1) * N + b]; mr_pred[b] = MR[(size_t)(i - 1) * N + b]; }
        mc_pred[i] = MC[(size_t)(i - 1) * N + (i - 1)];
        mr_pred[i] = MR[(size_t)(i - 1) * N + (i - 1)];
        advance_R_C(N, i, t, kappa, MR, MC, k_pred, mr_pred, mc_pred, R, C, R_row, C_row, tw_buf);

        double k_i = k_pred, c_i = 0.0, p_i = 0.0, e_i = 0.0;
        for (int cr = 0; cr < n_corr; cr++) {
            for (int b = 0; b <= i; b++) {
                R[(size_t)i * N + b] = R_row[b];
                if (b < i) R[(size_t)b * N + i] = 0.0;
                C[(size_t)i * N + b] = C_row[b];
                C[(size_t)b * N + i] = C_row[b];
            }
            Dr[i] = C_row[i];
            compute_row_fast(N, i, t, R, C, Dr, phi_hat, beta_g, n_mc, h_pad,
                             seed + (uint64_t)i * 100003ULL + (uint64_t)cr * 7919ULL,
                             &k_i, &c_i, &p_i, &e_i, mc_row, mr_row,
                             W, WT, R2T, L, Ltmp, diag, cond_cov, cond_mean, gain, hn, q_adj, u_perm, z_vec, inv_d, neg_idx);
            advance_R_C(N, i, t, kappa, MR, MC, k_i, mr_row, mc_row, R, C, R_row, C_row, tw_buf);
        }
        for (int b = 0; b <= i; b++) {
            R[(size_t)i * N + b] = R_row[b];
            if (R_row[b] < min_R) min_R = R_row[b];
            C[(size_t)i * N + b] = C_row[b];
            C[(size_t)b * N + i] = C_row[b];
            MC[(size_t)i * N + b] = mc_row[b];
            MC[(size_t)b * N + i] = mc_row[b];
            MR[(size_t)i * N + b] = mr_row[b];
        }
        Dr[i] = C_row[i];
        kappa[i] = k_i; c[i] = c_i; p[i] = p_i; e[i] = e_i;
    }
    double wall = (double)(clock() - t0) / CLOCKS_PER_SEC;

    FILE *fp = fopen(out_csv, "w");
    fprintf(fp, "t,e,p,c,kappa,Dr,MC_tt,MC_t0,MR_t0,R_t0,chi_int,v2\n");
    for (int i = 0; i < N; i++) {
        double chi_int = 0.0;
        for (int s = 0; s < i; s++) chi_int += 0.5 * (R[(size_t)i * N + s] + R[(size_t)i * N + s + 1]) * (t[s + 1] - t[s]);
        double v2 = 0.0;
        if (i == 0) v2 = MC[0];
        else if (i < N - 1) v2 = -(e[i + 1] - e[i - 1]) / (t[i + 1] - t[i - 1]);
        else v2 = -(e[i] - e[i - 1]) / (t[i] - t[i - 1]);
        fprintf(fp, "%.6f,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g\n",
                t[i], e[i], p[i], c[i], kappa[i], Dr[i],
                MC[(size_t)i * N + i], MC[(size_t)i * N], MR[(size_t)i * N], R[(size_t)i * N], chi_int, v2);
    }
    fclose(fp);

    /* Dump final row slice for TTI verification */
    char row_csv[512];
    snprintf(row_csv, sizeof(row_csv), "%s.row.csv", out_csv);
    FILE *fr = fopen(row_csv, "w");
    fprintf(fr, "tp,tau,R,MR,MC,C,Delta\n");
    for (int b = 0; b < N; b++) {
        double Delta = Dr[N - 1] + Dr[b] - 2.0 * C[(size_t)(N - 1) * N + b];
        fprintf(fr, "%.6f,%.6f,%.10g,%.10g,%.10g,%.10g,%.10g\n",
                t[b], t[N - 1] - t[b], R[(size_t)(N - 1) * N + b],
                MR[(size_t)(N - 1) * N + b], MC[(size_t)(N - 1) * N + b],
                C[(size_t)(N - 1) * N + b], Delta);
    }
    fclose(fr);

    double chi_end = 0.0;
    for (int s = 0; s < N - 1; s++) chi_end += 0.5 * (R[(size_t)(N - 1) * N + s] + R[(size_t)(N - 1) * N + s + 1]) * (t[s + 1] - t[s]);
    printf("DONE phi=%.4f Tg=%.6g dt=%.4f t_max=%.2f N=%d n_mc=%d nc=%d wall=%.2fs minR=%.2e | "
           "e=%.6f p=%.6f c=%.5f k=%.5f Dr=%.6f MC_mid=%.6f chi_R=%.5f\n",
           phi_hat, T_g, dt, t_max, N, n_mc, n_corr, wall, min_R,
           e[N - 1], p[N - 1], c[N - 1], kappa[N - 1], Dr[N - 1],
           MC[(size_t)(N - 1) * N + (N / 2)], 2.0 * chi_end);
    fflush(stdout);

    free(t); free(R); free(C); free(MC); free(MR);
    free(kappa); free(c); free(p); free(e); free(Dr);
    free(W); free(WT); free(R2T); free(L); free(Ltmp); free(cond_cov); free(diag);
    free(cond_mean); free(gain); free(hn); free(q_adj); free(z_vec); free(inv_d); free(neg_idx);
    free(u_perm); free(R_row); free(C_row); free(mc_row); free(mr_row); free(mc_pred); free(mr_pred); free(tw_buf);
    return 0;
}
