#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

/* Fast xoshiro256** PRNG */
static uint64_t rng_s[4];
static inline uint64_t rotl(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}
static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static void rng_seed(uint64_t seed) {
    for (int i = 0; i < 4; i++) rng_s[i] = splitmix64(&seed);
}
static inline uint64_t rng_next(void) {
    const uint64_t result = rotl(rng_s[1] * 5, 7) * 9;
    const uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0];
    rng_s[3] ^= rng_s[1];
    rng_s[1] ^= rng_s[2];
    rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t;
    rng_s[3] = rotl(rng_s[3], 45);
    return result;
}

static uint64_t rand_buf = 0;
static int rand_bits = 0;
static uint64_t rand32_buf = 0;
static int rand32_have = 0;

static inline uint32_t rng_u32(void) {
    if (rand32_have) {
        rand32_have = 0;
        return (uint32_t)(rand32_buf >> 32);
    }
    rand32_buf = rng_next();
    rand32_have = 1;
    return (uint32_t)rand32_buf;
}

static int lam_mode = 0; /* 0: general 64-bit, 1: lam=1 (2-bit exact), 2: lam=1/3 (3-bit exact) */
static uint64_t th_sleep = 0, th_left = 0;
static uint32_t th_sleep32 = 0, th_left32 = 0;

static void set_lambda(double lambda) {
    if (fabs(lambda - 1.0) < 1e-15) {
        lam_mode = 1;
    } else if (fabs(lambda - 1.0 / 3.0) < 1e-12) {
        lam_mode = 2;
    } else {
        lam_mode = 0;
    }
    long double p_s = (long double)lambda / (1.0L + (long double)lambda);
    long double p_sl = ((long double)lambda + 0.5L) / (1.0L + (long double)lambda);
    const long double scale64 = 18446744073709551616.0L;
    const long double scale32 = 4294967296.0L;
    th_sleep = (uint64_t)(p_s * scale64);
    th_left = (uint64_t)(p_sl * scale64);
    th_sleep32 = (uint32_t)(p_s * scale32 + 0.5L);
    th_left32 = (uint32_t)(p_sl * scale32 + 0.5L);
}

typedef struct {
    int n;
    int x0;
    double lambda;
    int *cfg;
    int *stack;
    uint8_t *in_stack;
    int top;
} ARW;

static ARW *arw_create(int n, double lambda) {
    ARW *a = (ARW *)malloc(sizeof(ARW));
    if (!a) { perror("malloc"); exit(1); }
    a->n = n;
    a->x0 = (n + 1) / 2;
    a->lambda = lambda;
    a->cfg = (int *)calloc((size_t)(n + 2), sizeof(int));
    a->stack = (int *)malloc((size_t)(n + 2) * sizeof(int));
    a->in_stack = (uint8_t *)calloc((size_t)(n + 2), sizeof(uint8_t));
    a->top = 0;
    return a;
}

static void arw_free(ARW *a) {
    free(a->cfg); free(a->stack); free(a->in_stack); free(a);
}

static inline void arw_stabilize(ARW *a, int init_mode,
                                 int *out_min_v, int *out_max_v,
                                 int64_t *out_jumps, int *out_exits,
                                 int64_t *out_sleeps,
                                 int *out_ex_l, int *out_ex_r) {
    const int n = a->n;
    const unsigned un = (unsigned)n;
    int *cfg = a->cfg;
    int *stack = a->stack;
    uint8_t *in_stack = a->in_stack;
    int top = a->top;
    int min_v = n + 1, max_v = 0;
    int64_t jumps = 0, sleeps = 0;
    int ex_l = 0, ex_r = 0;
    int cur = 0;

    if (init_mode == 1) {
        cur = a->x0;
        min_v = cur;
        max_v = cur;
    }

    if (lam_mode == 1) {
        /* Exact lambda=1: 2 bits per lone step (0,1 sleep; 2 left; 3 right) */
        for (;;) {
            if (cur == 0) {
                while (top > 0) {
                    int s = stack[--top];
                    in_stack[s] = 0;
                    if (cfg[s] >= 1) {
                        cur = s;
                        if (cur < min_v) min_v = cur;
                        if (cur > max_v) max_v = cur;
                        break;
                    }
                }
                if (cur == 0) break;
            }
            int c = cfg[cur];
            if (c == 1) {
                if (rand_bits < 2) { rand_buf = rng_next(); rand_bits = 64; }
                uint64_t code = rand_buf & 3ULL;
                rand_buf >>= 2;
                rand_bits -= 2;
                if (code < 2ULL) {
                    cfg[cur] = -1;
                    sleeps++;
                    cur = 0;
                } else {
                    cfg[cur] = 0;
                    jumps++;
                    int nxt = cur + ((code == 2ULL) ? -1 : 1);
                    if ((unsigned)(nxt - 1) >= un) {
                        if (nxt == 0) ex_l++; else ex_r++;
                        cur = 0;
                    } else {
                        if (nxt < min_v) min_v = nxt;
                        if (nxt > max_v) max_v = nxt;
                        int nc = cfg[nxt];
                        cfg[nxt] = (nc == -1) ? 2 : (nc + 1);
                        cur = nxt;
                    }
                }
            } else {
                cfg[cur] = c - 1;
                if (!in_stack[cur]) { in_stack[cur] = 1; stack[top++] = cur; }
                if (rand_bits == 0) { rand_buf = rng_next(); rand_bits = 64; }
                int nxt = cur + ((rand_buf & 1ULL) ? 1 : -1);
                rand_buf >>= 1;
                rand_bits--;
                jumps++;
                if ((unsigned)(nxt - 1) >= un) {
                    if (nxt == 0) ex_l++; else ex_r++;
                } else {
                    if (nxt < min_v) min_v = nxt;
                    if (nxt > max_v) max_v = nxt;
                    int nc = cfg[nxt];
                    cfg[nxt] = (nc == -1) ? 2 : (nc + 1);
                    cur = nxt;
                }
            }
        }
    } else if (lam_mode == 2) {
        /* Exact lambda=1/3: p_sleep=1/4, p_L=3/8, p_R=3/8; 3 bits per lone step */
        for (;;) {
            if (cur == 0) {
                while (top > 0) {
                    int s = stack[--top];
                    in_stack[s] = 0;
                    if (cfg[s] >= 1) {
                        cur = s;
                        if (cur < min_v) min_v = cur;
                        if (cur > max_v) max_v = cur;
                        break;
                    }
                }
                if (cur == 0) break;
            }
            int c = cfg[cur];
            if (c == 1) {
                if (rand_bits < 3) { rand_buf = rng_next(); rand_bits = 64; }
                uint64_t code = rand_buf & 7ULL;
                rand_buf >>= 3;
                rand_bits -= 3;
                if (code < 2ULL) {
                    cfg[cur] = -1;
                    sleeps++;
                    cur = 0;
                } else {
                    cfg[cur] = 0;
                    jumps++;
                    int nxt = cur + ((code < 5ULL) ? -1 : 1);
                    if ((unsigned)(nxt - 1) >= un) {
                        if (nxt == 0) ex_l++; else ex_r++;
                        cur = 0;
                    } else {
                        if (nxt < min_v) min_v = nxt;
                        if (nxt > max_v) max_v = nxt;
                        int nc = cfg[nxt];
                        cfg[nxt] = (nc == -1) ? 2 : (nc + 1);
                        cur = nxt;
                    }
                }
            } else {
                cfg[cur] = c - 1;
                if (!in_stack[cur]) { in_stack[cur] = 1; stack[top++] = cur; }
                if (rand_bits == 0) { rand_buf = rng_next(); rand_bits = 64; }
                int nxt = cur + ((rand_buf & 1ULL) ? 1 : -1);
                rand_buf >>= 1;
                rand_bits--;
                jumps++;
                if ((unsigned)(nxt - 1) >= un) {
                    if (nxt == 0) ex_l++; else ex_r++;
                } else {
                    if (nxt < min_v) min_v = nxt;
                    if (nxt > max_v) max_v = nxt;
                    int nc = cfg[nxt];
                    cfg[nxt] = (nc == -1) ? 2 : (nc + 1);
                    cur = nxt;
                }
            }
        }
    } else {
        /* Exact 64-bit threshold for arbitrary lambda (zero rounding error beyond 2^-64) */
        const uint64_t ts = th_sleep, tl = th_left;
        for (;;) {
            if (cur == 0) {
                while (top > 0) {
                    int s = stack[--top];
                    in_stack[s] = 0;
                    if (cfg[s] >= 1) {
                        cur = s;
                        if (cur < min_v) min_v = cur;
                        if (cur > max_v) max_v = cur;
                        break;
                    }
                }
                if (cur == 0) break;
            }
            int c = cfg[cur];
            if (c == 1) {
                uint64_t r = rng_next();
                if (r < ts) {
                    cfg[cur] = -1;
                    sleeps++;
                    cur = 0;
                } else {
                    cfg[cur] = 0;
                    jumps++;
                    int nxt = cur + ((r < tl) ? -1 : 1);
                    if ((unsigned)(nxt - 1) >= un) {
                        if (nxt == 0) ex_l++; else ex_r++;
                        cur = 0;
                    } else {
                        if (nxt < min_v) min_v = nxt;
                        if (nxt > max_v) max_v = nxt;
                        int nc = cfg[nxt];
                        cfg[nxt] = (nc == -1) ? 2 : (nc + 1);
                        cur = nxt;
                    }
                }
            } else {
                cfg[cur] = c - 1;
                if (!in_stack[cur]) { in_stack[cur] = 1; stack[top++] = cur; }
                if (rand_bits == 0) { rand_buf = rng_next(); rand_bits = 64; }
                int nxt = cur + ((rand_buf & 1ULL) ? 1 : -1);
                rand_buf >>= 1;
                rand_bits--;
                jumps++;
                if ((unsigned)(nxt - 1) >= un) {
                    if (nxt == 0) ex_l++; else ex_r++;
                } else {
                    if (nxt < min_v) min_v = nxt;
                    if (nxt > max_v) max_v = nxt;
                    int nc = cfg[nxt];
                    cfg[nxt] = (nc == -1) ? 2 : (nc + 1);
                    cur = nxt;
                }
            }
        }
    }

    a->top = top;
    *out_min_v = min_v;
    *out_max_v = max_v;
    *out_jumps = jumps;
    *out_exits = ex_l + ex_r;
    *out_sleeps = sleeps;
    *out_ex_l = ex_l;
    *out_ex_r = ex_r;
}

static int arw_sample_exact(ARW *a, int64_t *out_jumps) {
    int n = a->n;
    a->top = 0;
    for (int i = 1; i <= n; i++) {
        a->cfg[i] = 1;
        a->in_stack[i] = 1;
        a->stack[a->top++] = i;
    }
    a->cfg[0] = 0;
    a->cfg[n + 1] = 0;
    int mn, mx, ex, el, er;
    int64_t jmp, slp;
    arw_stabilize(a, 0, &mn, &mx, &jmp, &ex, &slp, &el, &er);
    if (out_jumps) *out_jumps = jmp;
    int cnt = 0;
    for (int i = 1; i <= n; i++) {
        if (a->cfg[i] == -1) cnt++;
        else if (a->cfg[i] != 0) {
            fprintf(stderr, "ERROR: unstable site %d = %d\n", i, a->cfg[i]);
            exit(2);
        }
    }
    return cnt;
}

static void arw_step_center(ARW *a, int *particle_count,
                            int *out_R, int *out_A, int *out_dL, int *out_dR,
                            int64_t *out_jumps, int *out_exits,
                            int64_t *out_sleeps, int *out_el, int *out_er) {
    int x0 = a->x0;
    a->cfg[x0] = (a->cfg[x0] == -1) ? 2 : 1;
    (*particle_count) += 1;
    int mn, mx, ex, el, er;
    int64_t jmp, slp;
    arw_stabilize(a, 1, &mn, &mx, &jmp, &ex, &slp, &el, &er);
    (*particle_count) -= ex;
    int dl = x0 - mn;
    int dr = mx - x0;
    *out_dL = dl;
    *out_dR = dr;
    *out_R = (dl > dr) ? dl : dr;
    *out_A = mx - mn + 1;
    *out_jumps = jmp;
    *out_exits = ex;
    *out_sleeps = slp;
    *out_el = el;
    *out_er = er;
}

int main(int argc, char **argv) {
    if (argc < 8) {
        fprintf(stderr, "Usage: %s chain n lambda M T seed hist_out [max_lag]\n", argv[0]);
        return 1;
    }
    if (strcmp(argv[1], "chain") != 0) {
        fprintf(stderr, "Unknown mode %s\n", argv[1]);
        return 1;
    }

    int n = atoi(argv[2]);
    double lambda = atof(argv[3]);
    int M = atoi(argv[4]);
    int T = atoi(argv[5]);
    uint64_t seed = strtoull(argv[6], NULL, 10);
    const char *hist_out = argv[7];
    int maxlag_req = (argc >= 9) ? atoi(argv[8]) : 64;
    int stride_prof = (T >= 200) ? (T / 50) : 1;

    rng_seed(seed);
    set_lambda(lambda);
    ARW *a = arw_create(n, lambda);
    int x0 = a->x0;
    int m_max = (x0 - 1 > n - x0) ? (x0 - 1) : (n - x0);
    int m_min_side = (x0 - 1 < n - x0) ? (x0 - 1) : (n - x0);

    int64_t *rhist = (int64_t *)calloc((size_t)(n + 2), sizeof(int64_t));
    int64_t *ex_by_r = (int64_t *)calloc((size_t)(n + 2), sizeof(int64_t));
    int64_t *dlhist = (int64_t *)calloc((size_t)(n + 2), sizeof(int64_t));
    int64_t *drhist = (int64_t *)calloc((size_t)(n + 2), sizeof(int64_t));
    int64_t *ahist = (int64_t *)calloc((size_t)(n + 2), sizeof(int64_t));
    int64_t *ohist = (int64_t *)calloc((size_t)(n + 1), sizeof(int64_t));
    const int JBINS = 64;
    int64_t *jhist = (int64_t *)calloc((size_t)JBINS, sizeof(int64_t));

    const int NBINS = 20;
    double *prof_sum = (double *)calloc((size_t)NBINS, sizeof(double));
    const int BEDGE = 64;
    int bedge = (n / 2 < BEDGE) ? (n / 2) : BEDGE;
    double *edge_sum = (double *)calloc((size_t)bedge, sizeof(double));
    int64_t prof_cnt = 0;

    /* Fixed centered subintervals L = 16, 32, 64, 128, 256, 512, 1024, 2048, 4096 (<= n/2) */
    const int fixL_all[9] = {16, 32, 64, 128, 256, 512, 1024, 2048, 4096};
    int nfix = 0;
    int fixL[9], fixA[9], fixB[9];
    for (int k = 0; k < 9; k++) {
        if (fixL_all[k] <= n / 2) {
            int L = fixL_all[k];
            fixL[nfix] = L;
            fixA[nfix] = x0 - L / 2;
            fixB[nfix] = fixA[nfix] + L - 1;
            nfix++;
        }
    }
    double *chain_fix_m[9], *chain_fix_v[9];
    for (int k = 0; k < nfix; k++) {
        chain_fix_m[k] = (double *)calloc((size_t)M, sizeof(double));
        chain_fix_v[k] = (double *)calloc((size_t)M, sizeof(double));
    }

    const double fracs[] = {0.01, 0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.48};
    const int NF = 12;
    int mthr[12];
    for (int j = 0; j < NF; j++) mthr[j] = (int)floor(fracs[j] * n);

    double *chain_p = (double *)calloc((size_t)(M * NF), sizeof(double));
    double *chain_pmax = (double *)calloc((size_t)M, sizeof(double));
    double *chain_pmmin = (double *)calloc((size_t)M, sizeof(double));
    double *chain_occ = (double *)calloc((size_t)M, sizeof(double));
    double *chain_var_occ = (double *)calloc((size_t)M, sizeof(double));
    double *chain_jmp = (double *)calloc((size_t)M, sizeof(double));
    double *chain_ex = (double *)calloc((size_t)M, sizeof(double));
    double *chain_p1 = (double *)calloc((size_t)(M * NF), sizeof(double)); /* first half of chain */
    double *chain_p2 = (double *)calloc((size_t)(M * NF), sizeof(double)); /* second half of chain */
    double *t0_p = (double *)calloc((size_t)NF, sizeof(double));
    double t0_pmax = 0, t0_occ = 0, t0_occ2 = 0, t0_jmp = 0, t0_ex = 0;

    int maxlag = (T / 2 < maxlag_req) ? (T / 2) : maxlag_req;
    int8_t *buf10 = (int8_t *)malloc((size_t)T);
    int8_t *buf25 = (int8_t *)malloc((size_t)T);
    int8_t *buf40 = (int8_t *)malloc((size_t)T);
    double *occ_buf = (double *)malloc((size_t)T * sizeof(double));
    double *ac10 = (double *)calloc((size_t)(maxlag + 1), sizeof(double));
    double *ac25 = (double *)calloc((size_t)(maxlag + 1), sizeof(double));
    double *ac40 = (double *)calloc((size_t)(maxlag + 1), sizeof(double));
    double *ac_occ = (double *)calloc((size_t)(maxlag + 1), sizeof(double));

    int64_t total_init_jumps = 0, total_av_jumps = 0, total_av_exits = 0, total_av_sleeps = 0;
    int64_t total_ex_l = 0, total_ex_r = 0;
    int64_t hit_tot[12] = {0}, hit_max_tot = 0, hit_mmin_tot = 0;
    double ex_hit_tot[12] = {0}, jmp_hit_tot[12] = {0};
    double ex_max_tot = 0, jmp_max_tot = 0;
    int64_t total_steps = (int64_t)M * T;
    double sum_R = 0, sum_A = 0, sum_dL = 0, sum_dR = 0, sum_ex_pos = 0;
    int64_t cnt_ex_pos = 0;
    int halfT = T / 2;

    struct timespec ts0, ts1;
    clock_gettime(CLOCK_MONOTONIC, &ts0);

    for (int mc = 0; mc < M; mc++) {
        int64_t init_jmp = 0;
        int occ = arw_sample_exact(a, &init_jmp);
        total_init_jumps += init_jmp;

        double c_occ = 0, c_jmp = 0, c_ex = 0;
        int64_t c_hit[12] = {0}, c_h1[12] = {0}, c_h2[12] = {0};
        int64_t c_hit_max = 0, c_hit_mmin = 0;
        double c_fix_s[9] = {0}, c_fix_s2[9] = {0};
        int64_t c_fix_cnt = 0;

        for (int t = 0; t < T; t++) {
            ohist[occ]++;
            c_occ += occ;
            occ_buf[t] = (double)occ;

            if (t == 0) { t0_occ += occ; t0_occ2 += (double)occ * occ; }
            if (t % stride_prof == 0) {
                for (int b = 0; b < NBINS; b++) {
                    int lo = 1 + (int)((int64_t)b * n / NBINS);
                    int hi = (int)((int64_t)(b + 1) * n / NBINS);
                    int s = 0;
                    for (int x = lo; x <= hi; x++) if (a->cfg[x] == -1) s++;
                    prof_sum[b] += (double)s / (hi - lo + 1);
                }
                for (int d = 0; d < bedge; d++) {
                    int sl = (a->cfg[1 + d] == -1) ? 1 : 0;
                    int sr = (a->cfg[n - d] == -1) ? 1 : 0;
                    edge_sum[d] += 0.5 * (sl + sr);
                }
                prof_cnt++;
                for (int k = 0; k < nfix; k++) {
                    int s = 0;
                    for (int x = fixA[k]; x <= fixB[k]; x++) if (a->cfg[x] == -1) s++;
                    c_fix_s[k] += s;
                    c_fix_s2[k] += (double)s * s;
                }
                c_fix_cnt++;
            }

            int R, A, dl, dr, ex, el, er;
            int64_t jmp, slp;
            arw_step_center(a, &occ, &R, &A, &dl, &dr, &jmp, &ex, &slp, &el, &er);

            rhist[R]++;
            ex_by_r[R] += ex;
            dlhist[dl]++; drhist[dr]++; ahist[A]++;
            int jbin = 0;
            if (jmp > 0) {
                jbin = 63 - __builtin_clzll((unsigned long long)jmp);
                if (jbin >= JBINS) jbin = JBINS - 1;
            }
            jhist[jbin]++;

            total_av_jumps += jmp; total_av_exits += ex; total_av_sleeps += slp;
            total_ex_l += el; total_ex_r += er;
            c_jmp += jmp; c_ex += ex;
            sum_R += R; sum_A += A; sum_dL += dl; sum_dR += dr;
            if (ex > 0) { sum_ex_pos += ex; cnt_ex_pos++; }

            if (t == 0) {
                t0_jmp += jmp; t0_ex += ex;
                for (int j = 0; j < NF; j++) if (R >= mthr[j]) t0_p[j] += 1.0;
                if (R >= m_max) t0_pmax += 1.0;
            }
            for (int j = 0; j < NF; j++) {
                if (R >= mthr[j]) {
                    c_hit[j]++; ex_hit_tot[j] += ex; jmp_hit_tot[j] += jmp;
                    hit_tot[j]++;
                    if (t < halfT) c_h1[j]++; else c_h2[j]++;
                }
            }
            if (R >= m_max) { c_hit_max++; hit_max_tot++; ex_max_tot += ex; jmp_max_tot += jmp; }
            if (R >= m_min_side) { c_hit_mmin++; hit_mmin_tot++; }
            buf10[t] = (R >= mthr[3]) ? 1 : 0;
            buf25[t] = (R >= mthr[6]) ? 1 : 0;
            buf40[t] = (R >= mthr[9]) ? 1 : 0;
        }

        double mu_c = c_occ / T;
        double vo = 0;
        for (int t = 0; t < T; t++) { double d = occ_buf[t] - mu_c; vo += d * d; }
        chain_occ[mc] = mu_c;
        chain_var_occ[mc] = vo / T;
        chain_jmp[mc] = c_jmp / T;
        chain_ex[mc] = c_ex / T;
        for (int j = 0; j < NF; j++) {
            chain_p[mc * NF + j] = (double)c_hit[j] / T;
            chain_p1[mc * NF + j] = halfT > 0 ? (double)c_h1[j] / halfT : 0.0;
            chain_p2[mc * NF + j] = (T - halfT) > 0 ? (double)c_h2[j] / (T - halfT) : 0.0;
        }
        chain_pmax[mc] = (double)c_hit_max / T;
        chain_pmmin[mc] = (double)c_hit_mmin / T;
        for (int k = 0; k < nfix; k++) {
            double sm = c_fix_s[k] / c_fix_cnt;
            chain_fix_m[k][mc] = sm;
            chain_fix_v[k][mc] = c_fix_s2[k] / c_fix_cnt - sm * sm;
        }

        if (maxlag >= 1 && T > maxlag) {
            double m10 = (double)c_hit[3] / T;
            double m25 = (double)c_hit[6] / T;
            double m40 = (double)c_hit[9] / T;
            for (int t = 0; t < T - maxlag; t++) {
                double d10 = buf10[t] - m10;
                double d25 = buf25[t] - m25;
                double d40 = buf40[t] - m40;
                double doc = occ_buf[t] - mu_c;
                for (int lag = 0; lag <= maxlag; lag++) {
                    ac10[lag] += d10 * (buf10[t + lag] - m10);
                    ac25[lag] += d25 * (buf25[t + lag] - m25);
                    ac40[lag] += d40 * (buf40[t + lag] - m40);
                    ac_occ[lag] += doc * (occ_buf[t + lag] - mu_c);
                }
            }
        }
    }

    clock_gettime(CLOCK_MONOTONIC, &ts1);
    double elapsed = (ts1.tv_sec - ts0.tv_sec) + 1e-9 * (ts1.tv_nsec - ts0.tv_nsec);

    double mean_occ = 0, var_occ = 0;
    for (int i = 0; i <= n; i++) mean_occ += (double)i * ohist[i];
    mean_occ /= total_steps;
    for (int i = 0; i <= n; i++) { double d = i - mean_occ; var_occ += d * d * ohist[i]; }
    var_occ /= total_steps;

    double mu_occ = 0, se_occ = 0, mu_var = 0, se_var = 0, mu_jmp = 0, se_jmp = 0, mu_ex = 0, se_ex = 0;
    for (int mc = 0; mc < M; mc++) {
        mu_occ += chain_occ[mc]; mu_var += chain_var_occ[mc];
        mu_jmp += chain_jmp[mc]; mu_ex += chain_ex[mc];
    }
    mu_occ /= M; mu_var /= M; mu_jmp /= M; mu_ex /= M;
    if (M > 1) {
        for (int mc = 0; mc < M; mc++) {
            double d;
            d = chain_occ[mc] - mu_occ; se_occ += d * d;
            d = chain_var_occ[mc] - mu_var; se_var += d * d;
            d = chain_jmp[mc] - mu_jmp; se_jmp += d * d;
            d = chain_ex[mc] - mu_ex; se_ex += d * d;
        }
        se_occ = sqrt(se_occ / (M * (M - 1)));
        se_var = sqrt(se_var / (M * (M - 1)));
        se_jmp = sqrt(se_jmp / (M * (M - 1)));
        se_ex = sqrt(se_ex / (M * (M - 1)));
    }
    double exact_jmp = (double)x0 * (n + 1 - x0);

    double mu_p[12], se_p[12];
    for (int j = 0; j < NF; j++) {
        double s = 0, s2 = 0;
        for (int mc = 0; mc < M; mc++) { double v = chain_p[mc * NF + j]; s += v; s2 += v * v; }
        mu_p[j] = s / M;
        se_p[j] = (M > 1) ? sqrt(fmax(0.0, (s2 / M - mu_p[j] * mu_p[j]) / (M - 1))) : 0.0;
    }
    double mu_pmax = 0, s2_pmax = 0, mu_pmmin = 0, s2_pmmin = 0;
    for (int mc = 0; mc < M; mc++) {
        mu_pmax += chain_pmax[mc]; s2_pmax += chain_pmax[mc] * chain_pmax[mc];
        mu_pmmin += chain_pmmin[mc]; s2_pmmin += chain_pmmin[mc] * chain_pmmin[mc];
    }
    mu_pmax /= M; mu_pmmin /= M;
    double se_pmax = (M > 1) ? sqrt(fmax(0.0, (s2_pmax / M - mu_pmax * mu_pmax) / (M - 1))) : 0.0;
    double se_pmmin = (M > 1) ? sqrt(fmax(0.0, (s2_pmmin / M - mu_pmmin * mu_pmmin) / (M - 1))) : 0.0;

    printf("n=%d x0=%d lam=%.6g mode=%d M=%d T=%d t=%.2fs jmp=%.1f+/-%.1f (z=%.2f) ex=%.5f+/-%.5f P(ex>0)=%.5f E[ex|max]=%.4f rho=%.6f+/-%.6f var=%.4f+/-%.4f E[R]=%.3f\n",
           n, x0, lambda, lam_mode, M, T, elapsed, mu_jmp, se_jmp,
           se_jmp > 0 ? (mu_jmp - exact_jmp) / se_jmp : 0.0,
           mu_ex, se_ex, (double)cnt_ex_pos / total_steps,
           hit_max_tot ? ex_max_tot / hit_max_tot : 0.0,
           mean_occ / n, se_occ / n, var_occ, se_var, sum_R / total_steps);
    fflush(stdout);

    FILE *fp = fopen(hist_out, "w");
    if (!fp) { perror("fopen"); return 1; }
    fprintf(fp, "# n=%d x0=%d lambda=%.10g lam_mode=%d M=%d T=%d seed=%llu elapsed=%.6f\n",
            n, x0, lambda, lam_mode, M, T, (unsigned long long)seed, elapsed);
    fprintf(fp, "# rho=%.10f se_rho=%.10f var_occ=%.10f se_var=%.10f av_jmp=%.6f se_jmp=%.6f exact_jmp=%.6f av_ex=%.8f se_ex=%.8f p_ex_pos=%.10f e_ex_pos=%.10f mean_R=%.8f mean_A=%.8f mean_dL=%.8f mean_dR=%.8f\n",
            mean_occ / n, se_occ / n, var_occ, se_var, mu_jmp, se_jmp, exact_jmp,
            mu_ex, se_ex, (double)cnt_ex_pos / total_steps,
            cnt_ex_pos ? sum_ex_pos / cnt_ex_pos : 0.0,
            sum_R / total_steps, sum_A / total_steps, sum_dL / total_steps, sum_dR / total_steps);
    fprintf(fp, "# init_jmp_per_M=%.4f sleeps_per_step=%.4f ex_l=%.8f ex_r=%.8f t0_occ=%.6f t0_occ2=%.6f t0_jmp=%.6f t0_ex=%.6f t0_pmax=%.8f\n",
            (double)total_init_jumps / M, (double)total_av_sleeps / total_steps,
            (double)total_ex_l / total_steps, (double)total_ex_r / total_steps,
            t0_occ / M, t0_occ2 / M, t0_jmp / M, t0_ex / M, t0_pmax / M);
    fprintf(fp, "# fixsub");
    for (int k = 0; k < nfix; k++) {
        double sm = 0, sm2 = 0, sv = 0, sv2 = 0;
        for (int mc = 0; mc < M; mc++) {
            sm += chain_fix_m[k][mc]; sm2 += chain_fix_m[k][mc] * chain_fix_m[k][mc];
            sv += chain_fix_v[k][mc]; sv2 += chain_fix_v[k][mc] * chain_fix_v[k][mc];
        }
        sm /= M; sv /= M;
        double bvar = fmax(0.0, sm2 / M - sm * sm);
        double pv = sv + bvar;
        double vse = (M > 1) ? sqrt(fmax(0.0, (sv2 / M - sv * sv) / (M - 1))) : 0.0;
        fprintf(fp, " L=%d:rho=%.8f:var=%.8f:se=%.8f", fixL[k], sm / fixL[k], pv, vse);
    }
    fprintf(fp, "\n# prof");
    for (int b = 0; b < NBINS; b++) fprintf(fp, " %.8f", prof_sum[b] / prof_cnt);
    fprintf(fp, "\n# edge");
    for (int d = 0; d < bedge; d++) fprintf(fp, " %.8f", edge_sum[d] / prof_cnt);
    fprintf(fp, "\n# fracs");
    for (int j = 0; j < NF; j++) {
        fprintf(fp, " %.2f:%d:%.10f:%.10f:%.10f:%.8f:%.4f",
                fracs[j], mthr[j], mu_p[j], se_p[j], t0_p[j] / M,
                hit_tot[j] ? ex_hit_tot[j] / hit_tot[j] : 0.0,
                hit_tot[j] ? jmp_hit_tot[j] / hit_tot[j] : 0.0);
    }
    fprintf(fp, " mmin:%d:%.10f:%.10f max:%d:%.10f:%.10f:%.8f:%.4f\n",
            m_min_side, mu_pmmin, se_pmmin,
            m_max, mu_pmax, se_pmax,
            hit_max_tot ? ex_max_tot / hit_max_tot : 0.0,
            hit_max_tot ? jmp_max_tot / hit_max_tot : 0.0);
    fprintf(fp, "# per_chain_occ");
    for (int mc = 0; mc < M; mc++) fprintf(fp, " %.10f", chain_occ[mc]);
    fprintf(fp, "\n# per_chain_p");
    for (int mc = 0; mc < M; mc++) {
        fprintf(fp, " ");
        for (int j = 0; j < NF; j++) fprintf(fp, "%.10g%s", chain_p[mc * NF + j], j + 1 < NF ? "," : "");
        fprintf(fp, ",%.10g", chain_pmax[mc]);
    }
    fprintf(fp, "\n");
    int64_t rem = total_steps;
    for (int r = 0; r <= m_max; r++) {
        fprintf(fp, "R %d %lld %.10f %lld\n", r, (long long)rhist[r], (double)rem / total_steps, (long long)ex_by_r[r]);
        rem -= rhist[r];
    }
    rem = total_steps;
    for (int r = 0; r <= x0 - 1; r++) {
        if (dlhist[r] > 0) fprintf(fp, "DL %d %lld %.10f\n", r, (long long)dlhist[r], (double)rem / total_steps);
        rem -= dlhist[r];
    }
    rem = total_steps;
    for (int r = 0; r <= n - x0; r++) {
        if (drhist[r] > 0) fprintf(fp, "DR %d %lld %.10f\n", r, (long long)drhist[r], (double)rem / total_steps);
        rem -= drhist[r];
    }
    rem = total_steps;
    for (int A = 1; A <= n; A++) {
        if (ahist[A] > 0) fprintf(fp, "A %d %lld %.10f\n", A, (long long)ahist[A], (double)rem / total_steps);
        rem -= ahist[A];
    }
    if (maxlag >= 1 && T > maxlag) {
        double c10 = ac10[0], c25 = ac25[0], c40 = ac40[0], co = ac_occ[0];
        for (int lag = 0; lag <= maxlag; lag++) {
            fprintf(fp, "AC %d %.8f %.8f %.8f %.8f\n", lag,
                    c10 > 0 ? ac10[lag] / c10 : 0.0,
                    c25 > 0 ? ac25[lag] / c25 : 0.0,
                    c40 > 0 ? ac40[lag] / c40 : 0.0,
                    co > 0 ? ac_occ[lag] / co : 0.0);
        }
    }
    for (int i = 0; i < JBINS; i++) if (jhist[i] > 0) fprintf(fp, "J %d %lld\n", i, (long long)jhist[i]);
    for (int i = 0; i <= n; i++) if (ohist[i] > 0) fprintf(fp, "O %d %lld\n", i, (long long)ohist[i]);
    fclose(fp);

    free(rhist); free(ex_by_r); free(dlhist); free(drhist); free(ahist); free(ohist); free(jhist);
    free(prof_sum); free(edge_sum);
    for (int k = 0; k < nfix; k++) { free(chain_fix_m[k]); free(chain_fix_v[k]); }
    free(chain_p); free(chain_pmax); free(chain_pmmin); free(chain_occ); free(chain_var_occ);
    free(chain_jmp); free(chain_ex); free(chain_p1); free(chain_p2);
    free(t0_p); free(buf10); free(buf25); free(buf40); free(occ_buf);
    free(ac10); free(ac25); free(ac40); free(ac_occ);
    arw_free(a);
    return 0;
}
