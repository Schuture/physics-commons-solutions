#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

/*
 * Fast single-threaded Lazy Blended Pairwise Conditional Gradients (BPCG)
 * for zero-marginal bipartite correlation polytope L_m = conv{ a b^T : a, b in {-1, +1}^m }.
 * Minimizes 0.5 * || X - P ||_F^2.
 * Follows Algorithm 2 of Designolle et al., PRR 5, 043059 (2023) (arXiv:2302.04721).
 *
 * Output file format (exact deterministic atoms + float64 weights, later verified/rationalized in Python):
 *   m n_atoms
 *   For each atom: w a_0..a_{m-1} b_0..b_{m-1}  (each a_i, b_j in {-1, +1})
 */

static uint64_t rng_state = 88172645463325252ULL;
static inline uint64_t xorshift64(void) {
    uint64_t x = rng_state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    return rng_state = x;
}
static inline double rand_u(void) {
    return (xorshift64() >> 11) * (1.0 / 9007199254740992.0);
}

static inline int8_t sgn_pos(double v) {
    return (v >= 0.0) ? 1 : -1;
}

static void lmo_heuristic(int m, const double *M, int8_t *out_a, int8_t *out_b, int restarts) {
    /* Maximize a^T M b over a, b in {-1, +1}^m */
    int8_t a[128], b[128];
    double best = -1e30;
    for (int r = 0; r < restarts; r++) {
        for (int i = 0; i < m; i++) a[i] = (xorshift64() & 1) ? 1 : -1;
        double prev = -1e30;
        for (int it = 0; it < 30; it++) {
            for (int j = 0; j < m; j++) {
                double s = 0.0;
                for (int i = 0; i < m; i++) s += a[i] * M[i * m + j];
                b[j] = sgn_pos(s);
            }
            double val = 0.0;
            for (int i = 0; i < m; i++) {
                double s = 0.0;
                const double *row = M + i * m;
                for (int j = 0; j < m; j++) s += row[j] * b[j];
                a[i] = sgn_pos(s);
                val += a[i] * s;
            }
            if (val <= prev + 1e-12) break;
            prev = val;
        }
        if (prev > best) {
            best = prev;
            memcpy(out_a, a, m);
            memcpy(out_b, b, m);
        }
    }
    /* Canonicalize a[0] = +1 */
    if (out_a[0] < 0) {
        for (int i = 0; i < m; i++) { out_a[i] = -out_a[i]; out_b[i] = -out_b[i]; }
    }
}

static inline double atom_dot_mat(int m, const double *G, const int8_t *a, const int8_t *b) {
    double s = 0.0;
    for (int i = 0; i < m; i++) {
        double rs = 0.0;
        const double *row = G + i * m;
        for (int j = 0; j < m; j++) rs += row[j] * b[j];
        s += a[i] * rs;
    }
    return s;
}

static inline double atom_dot_atom(int m, const int8_t *a1, const int8_t *b1, const int8_t *a2, const int8_t *b2) {
    int sa = 0, sb = 0;
    for (int i = 0; i < m; i++) sa += a1[i] * a2[i];
    for (int j = 0; j < m; j++) sb += b1[j] * b2[j];
    return (double)(sa * sb);
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "Usage: %s input_P.txt output_cert.txt max_iter target_dist [restarts] [seed]\n", argv[0]);
        return 1;
    }
    const char *in_path = argv[1];
    const char *out_path = argv[2];
    int max_iter = atoi(argv[3]);
    double tol = atof(argv[4]);
    int restarts = (argc >= 6) ? atoi(argv[5]) : 40;
    if (argc >= 7) rng_state = (uint64_t)strtoull(argv[6], NULL, 10) + 123456789ULL;

    FILE *fp = fopen(in_path, "r");
    if (!fp) { perror("open input"); return 1; }
    int m = 0;
    if (fscanf(fp, "%d", &m) != 1 || m <= 0 || m > 128) {
        fprintf(stderr, "bad m=%d\n", m); return 1;
    }
    int mm = m * m;
    double *P = calloc(mm, sizeof(double));
    for (int i = 0; i < mm; i++) {
        if (fscanf(fp, "%lf", &P[i]) != 1) { fprintf(stderr, "bad P\n"); return 1; }
    }
    fclose(fp);

    int max_atoms = 150000;
    int8_t *A_store = malloc((size_t)max_atoms * m);
    int8_t *B_store = malloc((size_t)max_atoms * m);
    double *W = calloc(max_atoms, sizeof(double));
    double *X = calloc(mm, sizeof(double));
    double *G = calloc(mm, sizeof(double));
    double *M = calloc(mm, sizeof(double));
    double *dot_cache = calloc(max_atoms, sizeof(double)); /* <G, d_k> */
    double *P_dot = calloc(max_atoms, sizeof(double));     /* <P, d_k> */
    int n_atoms = 0;

    /* Initial atom from LMO(-P) = maximize <P, d> */
    int8_t af[128], bf[128];
    lmo_heuristic(m, P, af, bf, restarts * 2);
    memcpy(A_store, af, m);
    memcpy(B_store, bf, m);
    W[0] = 1.0;
    P_dot[0] = atom_dot_mat(m, P, af, bf);
    n_atoms = 1;
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++)
            X[i * m + j] = (double)(af[i] * bf[j]);

    double dist2 = 0.0;
    for (int i = 0; i < mm; i++) { G[i] = X[i] - P[i]; dist2 += G[i] * G[i]; }
    double Phi = 0.5 * dist2;
    double K_lazy = 1.5;

    /* Recompute dot_cache initially */
    dot_cache[0] = atom_dot_mat(m, G, A_store, B_store);
    double g_dot_X = dot_cache[0];
    int lmo_calls = 0;
    int it = 0;
    double best_dist = sqrt(dist2);

    for (it = 0; it < max_iter; it++) {
        if ((it & 2047) == 0) {
            /* Periodic exact re-sync to eliminate floating drift */
            memset(X, 0, mm * sizeof(double));
            for (int k = 0; k < n_atoms; k++) {
                double w = W[k];
                const int8_t *ak = A_store + (size_t)k * m;
                const int8_t *bk = B_store + (size_t)k * m;
                for (int i = 0; i < m; i++) {
                    double wa = w * ak[i];
                    double *xrow = X + i * m;
                    for (int j = 0; j < m; j++) xrow[j] += wa * bk[j];
                }
            }
            dist2 = 0.0;
            for (int i = 0; i < mm; i++) { G[i] = X[i] - P[i]; dist2 += G[i] * G[i]; }
            g_dot_X = 0.0;
            for (int k = 0; k < n_atoms; k++) {
                dot_cache[k] = atom_dot_mat(m, G, A_store + (size_t)k * m, B_store + (size_t)k * m);
                g_dot_X += W[k] * dot_cache[k];
            }
            best_dist = sqrt(dist2);
            if (best_dist <= tol) break;
        }
        double dist = sqrt(dist2);
        if (dist <= tol) { best_dist = dist; break; }

        /* Find away (max dot_cache) and best local (min dot_cache) */
        int i_away = 0, i_loc = 0;
        double d_away = dot_cache[0], d_loc = dot_cache[0];
        for (int k = 1; k < n_atoms; k++) {
            double v = dot_cache[k];
            if (v > d_away) { d_away = v; i_away = k; }
            if (v < d_loc)  { d_loc  = v; i_loc  = k; }
        }

        double gap_pw = d_away - d_loc;
        if (n_atoms > 1 && gap_pw >= Phi) {
            /* Pairwise step on cached active set: dir = d_loc - d_away */
            const int8_t *al = A_store + (size_t)i_loc * m;
            const int8_t *bl = B_store + (size_t)i_loc * m;
            const int8_t *aa = A_store + (size_t)i_away * m;
            const int8_t *ba = B_store + (size_t)i_away * m;
            double same = atom_dot_atom(m, al, bl, aa, ba);
            double denom = 2.0 * (double)mm - 2.0 * same;
            double gamma_max = W[i_away];
            double gamma = (denom > 1e-12) ? (gap_pw / denom) : 0.0;
            if (gamma > gamma_max) gamma = gamma_max;
            if (gamma > 0.0) {
                /* Update X, G, dist2, g_dot_X, dot_cache */
                dist2 += -2.0 * gamma * gap_pw + gamma * gamma * denom;
                if (dist2 < 0.0) dist2 = 0.0;
                for (int i = 0; i < m; i++) {
                    double *xrow = X + i * m;
                    double *grow = G + i * m;
                    int ali = al[i], aai = aa[i];
                    for (int j = 0; j < m; j++) {
                        double del = gamma * (double)(ali * bl[j] - aai * ba[j]);
                        xrow[j] += del;
                        grow[j] += del;
                    }
                }
                /* Exact update of dot_cache[k] += gamma * (<d_loc, d_k> - <d_away, d_k>) */
                for (int k = 0; k < n_atoms; k++) {
                    const int8_t *ak = A_store + (size_t)k * m;
                    const int8_t *bk = B_store + (size_t)k * m;
                    dot_cache[k] += gamma * (atom_dot_atom(m, al, bl, ak, bk) - atom_dot_atom(m, aa, ba, ak, bk));
                }
                W[i_loc] += gamma;
                W[i_away] -= gamma;
                if (W[i_away] <= 1e-15) {
                    /* Drop i_away by swapping with last */
                    int last = n_atoms - 1;
                    if (i_away != last) {
                        memcpy(A_store + (size_t)i_away * m, A_store + (size_t)last * m, m);
                        memcpy(B_store + (size_t)i_away * m, B_store + (size_t)last * m, m);
                        W[i_away] = W[last];
                        dot_cache[i_away] = dot_cache[last];
                        P_dot[i_away] = P_dot[last];
                    }
                    n_atoms--;
                }
                g_dot_X = 0.0;
                for (int k = 0; k < n_atoms; k++) g_dot_X += W[k] * dot_cache[k];
            } else {
                Phi *= 0.5;
            }
        } else {
            /* Call LMO heuristic on M = -G */
            for (int i = 0; i < mm; i++) M[i] = -G[i];
            lmo_heuristic(m, M, af, bf, restarts);
            lmo_calls++;
            double d_fw = atom_dot_mat(m, G, af, bf);
            double gap_fw = g_dot_X - d_fw;
            if (gap_fw >= Phi / K_lazy) {
                /* FW step: dir = d_fw - X */
                double d_fw_dot_X = atom_dot_mat(m, X, af, bf);
                double X_norm2 = 0.0;
                for (int i = 0; i < mm; i++) X_norm2 += X[i] * X[i];
                double denom = (double)mm - 2.0 * d_fw_dot_X + X_norm2;
                double gamma = (denom > 1e-12) ? (gap_fw / denom) : 0.0;
                if (gamma > 1.0) gamma = 1.0;
                /* Check if (af, bf) already exists */
                int found = -1;
                for (int k = 0; k < n_atoms; k++) {
                    if (memcmp(A_store + (size_t)k * m, af, m) == 0 &&
                        memcmp(B_store + (size_t)k * m, bf, m) == 0) {
                        found = k; break;
                    }
                }
                /* Also check exact pairwise step against i_away (often much better!) */
                const int8_t *aa = A_store + (size_t)i_away * m;
                const int8_t *ba = B_store + (size_t)i_away * m;
                double pw_gap = d_away - d_fw;
                double same_pw = atom_dot_atom(m, af, bf, aa, ba);
                double pw_denom = 2.0 * (double)mm - 2.0 * same_pw;
                double pw_gamma = (pw_denom > 1e-12) ? (pw_gap / pw_denom) : 0.0;
                if (pw_gamma > W[i_away]) pw_gamma = W[i_away];
                double pw_red = 2.0 * pw_gamma * pw_gap - pw_gamma * pw_gamma * pw_denom;
                double fw_red = 2.0 * gamma * gap_fw - gamma * gamma * denom;

                if (n_atoms > 1 && pw_red > fw_red && pw_gamma > 0.0) {
                    /* Pairwise with new LMO atom! */
                    dist2 -= pw_red;
                    if (dist2 < 0.0) dist2 = 0.0;
                    for (int i = 0; i < m; i++) {
                        double *xrow = X + i * m;
                        double *grow = G + i * m;
                        int afi = af[i], aai = aa[i];
                        for (int j = 0; j < m; j++) {
                            double del = pw_gamma * (double)(afi * bf[j] - aai * ba[j]);
                            xrow[j] += del;
                            grow[j] += del;
                        }
                    }
                    if (found < 0) {
                        if (n_atoms >= max_atoms) { fprintf(stderr, "max_atoms hit\n"); break; }
                        found = n_atoms++;
                        memcpy(A_store + (size_t)found * m, af, m);
                        memcpy(B_store + (size_t)found * m, bf, m);
                        W[found] = 0.0;
                        P_dot[found] = atom_dot_mat(m, P, af, bf);
                        dot_cache[found] = atom_dot_mat(m, G, af, bf);
                    }
                    for (int k = 0; k < n_atoms; k++) {
                        if (k == found) continue;
                        const int8_t *ak = A_store + (size_t)k * m;
                        const int8_t *bk = B_store + (size_t)k * m;
                        dot_cache[k] += pw_gamma * (atom_dot_atom(m, af, bf, ak, bk) - atom_dot_atom(m, aa, ba, ak, bk));
                    }
                    /* Recompute dot_cache[found] accurately since G was updated before storing */
                    dot_cache[found] = atom_dot_mat(m, G, af, bf);
                    W[found] += pw_gamma;
                    W[i_away] -= pw_gamma;
                    if (W[i_away] <= 1e-15) {
                        int last = n_atoms - 1;
                        if (i_away != last) {
                            memcpy(A_store + (size_t)i_away * m, A_store + (size_t)last * m, m);
                            memcpy(B_store + (size_t)i_away * m, B_store + (size_t)last * m, m);
                            W[i_away] = W[last];
                            dot_cache[i_away] = dot_cache[last];
                            P_dot[i_away] = P_dot[last];
                        }
                        n_atoms--;
                    }
                    dist2 = 0.0;
                    for (int i = 0; i < mm; i++) dist2 += G[i] * G[i];
                    g_dot_X = 0.0;
                    for (int k = 0; k < n_atoms; k++) g_dot_X += W[k] * dot_cache[k];
                } else {
                    /* Standard FW step */
                    dist2 -= fw_red;
                    if (dist2 < 0.0) dist2 = 0.0;
                    double one_m = 1.0 - gamma;
                    for (int i = 0; i < m; i++) {
                        double *xrow = X + i * m;
                        double *grow = G + i * m;
                        int afi = af[i];
                        for (int j = 0; j < m; j++) {
                            double nv = one_m * xrow[j] + gamma * (double)(afi * bf[j]);
                            xrow[j] = nv;
                            grow[j] = nv - P[i * m + j];
                        }
                    }
                    if (found < 0) {
                        if (n_atoms >= max_atoms) { fprintf(stderr, "max_atoms hit\n"); break; }
                        found = n_atoms++;
                        memcpy(A_store + (size_t)found * m, af, m);
                        memcpy(B_store + (size_t)found * m, bf, m);
                        W[found] = 0.0;
                    }
                    for (int k = 0; k < n_atoms; k++) W[k] *= one_m;
                    W[found] += gamma;
                    /* Update dot_cache via <G_new, d_k> = (1-gamma)*<G_old, d_k> + gamma*(<d_fw, d_k> - <P, d_k>) */
                    /* Recompute cleanly if gamma > 0.01 or update via X_old; simplest: direct recompute is O(n_atoms*m) using P_dot? */
                    /* Note <G_new, d_k> = (1-gamma)*<G_old, d_k> + gamma*<d_fw, d_k> - gamma*P_dot[k] */
                    /* We can just compute P_dot for new atom */
                    P_dot[found] = atom_dot_mat(m, P, af, bf);
                    for (int k = 0; k < n_atoms; k++) {
                        if (k == found) continue;
                        const int8_t *ak = A_store + (size_t)k * m;
                        const int8_t *bk = B_store + (size_t)k * m;
                        dot_cache[k] = one_m * dot_cache[k] + gamma * (atom_dot_atom(m, af, bf, ak, bk) - P_dot[k]);
                    }
                    dot_cache[found] = atom_dot_mat(m, G, af, bf);
                    dist2 = 0.0;
                    for (int i = 0; i < mm; i++) dist2 += G[i] * G[i];
                    g_dot_X = 0.0;
                    for (int k = 0; k < n_atoms; k++) g_dot_X += W[k] * dot_cache[k];
                }
            } else {
                Phi *= 0.5;
                if (Phi < 1e-12) {
                    /* Refresh Phi from dist2 / 2? No, gap was tiny -> done! */
                    break;
                }
            }
        }
    }

    /* Final exact X and residual */
    memset(X, 0, mm * sizeof(double));
    double wsum = 0.0;
    int nz = 0;
    for (int k = 0; k < n_atoms; k++) {
        if (W[k] <= 0.0) continue;
        nz++;
        wsum += W[k];
        const int8_t *ak = A_store + (size_t)k * m;
        const int8_t *bk = B_store + (size_t)k * m;
        for (int i = 0; i < m; i++) {
            double wa = W[k] * ak[i];
            double *xrow = X + i * m;
            for (int j = 0; j < m; j++) xrow[j] += wa * bk[j];
        }
    }
    dist2 = 0.0;
    for (int i = 0; i < mm; i++) { double d = X[i] - P[i]; dist2 += d * d; }
    double final_dist = sqrt(dist2);
    printf("BPCG done: m=%d it=%d lmo=%d atoms=%d wsum=%.15f dist=%.8e nu2=%.10f\n",
           m, it, lmo_calls, nz, wsum, final_dist, 1.0 / (1.0 + final_dist));

    FILE *fo = fopen(out_path, "w");
    if (!fo) { perror("open output"); return 1; }
    fprintf(fo, "%d %d\n", m, nz);
    for (int k = 0; k < n_atoms; k++) {
        if (W[k] <= 0.0) continue;
        fprintf(fo, "%.17g", W[k]);
        const int8_t *ak = A_store + (size_t)k * m;
        const int8_t *bk = B_store + (size_t)k * m;
        for (int i = 0; i < m; i++) fprintf(fo, " %d", (int)ak[i]);
        for (int j = 0; j < m; j++) fprintf(fo, " %d", (int)bk[j]);
        fprintf(fo, "\n");
    }
    fclose(fo);
    return 0;
}
