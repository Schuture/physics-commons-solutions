/*
 * epm2d.c - 2D lattice elastoplastic model (Pollard & Fielding, PRR 4, 043037, 2022)
 * Exact continuum-wavevector Fourier Eshelby propagator:
 *   G(q) = -4 q_x^2 q_y^2 / (q_x^2 + q_y^2)^2  (q != 0), G(0) = 0
 * Real-space kernel E(dx, dy) = IFFT(G) has E(0,0) ~ -0.5708, E(0,1) ~ +0.0790.
 * Supports initial distributions:
 *   dist=0: Gaussian(0, l0^2) with fixed lc = 1, force-balanced before shear
 *   dist=1: Beta(alpha, alpha) on [-1,1] with variance l0^2, fixed lc = 1, force-balanced
 *   dist=2: Fixed l = 0, Weibull(k, mean=1) local yield thresholds lc with variance l0^2
 *           (after first yield, redraw lc ~ Weibull(mean=1, var=0.25))
 * Exact extremal AQS driving (jumps to least stable site; optional min_dg=0.001 check).
 * Fast hybrid stress propagation: direct O(N^2) for single events / small avalanches,
 * radix-2 2D FFT for large avalanches (simultaneous yielding count > 32).
 * Records unloaded local gap observables, early-loading observables, and failure strain gam_f.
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

/* xoshiro256** PRNG */
typedef struct { uint64_t s[4]; } rng_t;
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_u64(rng_t *r) {
    const uint64_t res = rotl(r->s[1] * 5, 7) * 9;
    const uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0]; r->s[3] ^= r->s[1];
    r->s[1] ^= r->s[2]; r->s[0] ^= r->s[3];
    r->s[2] ^= t; r->s[3] = rotl(r->s[3], 45);
    return res;
}
static inline double rng_d(rng_t *r) { return (rng_u64(r) >> 11) * (1.0 / 9007199254740992.0); }
static inline double rng_gauss(rng_t *r) {
    double u1 = rng_d(r); if (u1 < 1e-15) u1 = 1e-15;
    double u2 = rng_d(r);
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}
static double rng_gamma(rng_t *r, double alpha) {
    if (alpha < 1.0) {
        double u = rng_d(r); if (u < 1e-15) u = 1e-15;
        return rng_gamma(r, alpha + 1.0) * pow(u, 1.0 / alpha);
    }
    double d = alpha - 1.0 / 3.0;
    double c = 1.0 / sqrt(9.0 * d);
    for (;;) {
        double x, v;
        do { x = rng_gauss(r); v = 1.0 + c * x; } while (v <= 0.0);
        v = v * v * v;
        double u = rng_d(r);
        if (u < 1.0 - 0.0331 * (x * x) * (x * x)) return d * v;
        if (log(u) < 0.5 * x * x + d * (1.0 - v + log(v))) return d * v;
    }
}
static void rng_seed(rng_t *r, uint64_t seed) {
    uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
    for (int i = 0; i < 4; i++) {
        z += 0x9e3779b97f4a7c15ULL;
        uint64_t x = z;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        r->s[i] = x ^ (x >> 31);
    }
}

/* Simple iterative radix-2 1D FFT (n power of 2) */
static void fft1d(double *re, double *im, int n, int inv) {
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) {
            double t = re[i]; re[i] = re[j]; re[j] = t;
            t = im[i]; im[i] = im[j]; im[j] = t;
        }
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = 2.0 * M_PI / len * (inv ? 1.0 : -1.0);
        double wlr = cos(ang), wli = sin(ang);
        for (int i = 0; i < n; i += len) {
            double wr = 1.0, wi = 0.0;
            int half = len >> 1;
            for (int j = 0; j < half; j++) {
                double ur = re[i + j], ui = im[i + j];
                double vr = re[i + j + half] * wr - im[i + j + half] * wi;
                double vi = re[i + j + half] * wi + im[i + j + half] * wr;
                re[i + j] = ur + vr; im[i + j] = ui + vi;
                re[i + j + half] = ur - vr; im[i + j + half] = ui - vi;
                double nwr = wr * wlr - wi * wli;
                wi = wr * wli + wi * wlr;
                wr = nwr;
            }
        }
    }
    if (inv) {
        double invn = 1.0 / n;
        for (int i = 0; i < n; i++) { re[i] *= invn; im[i] *= invn; }
    }
}

static void fft2d(double *re, double *im, int N, int inv, double *tmp_r, double *tmp_i) {
    for (int y = 0; y < N; y++) fft1d(re + y * N, im + y * N, N, inv);
    for (int x = 0; x < N; x++) {
        for (int y = 0; y < N; y++) { tmp_r[y] = re[y * N + x]; tmp_i[y] = im[y * N + x]; }
        fft1d(tmp_r, tmp_i, N, inv);
        for (int y = 0; y < N; y++) { re[y * N + x] = tmp_r[y]; im[y * N + x] = tmp_i[y]; }
    }
}

static double weibull_k_from_l0(double l0) {
    double target = l0 * l0;
    double lo = 1.0, hi = 200.0;
    while (tgamma(1.0 + 2.0 / hi) / (tgamma(1.0 + 1.0 / hi) * tgamma(1.0 + 1.0 / hi)) - 1.0 > target) hi *= 2.0;
    for (int it = 0; it < 100; it++) {
        double mid = 0.5 * (lo + hi);
        double g1 = tgamma(1.0 + 1.0 / mid);
        double val = tgamma(1.0 + 2.0 / mid) / (g1 * g1) - 1.0;
        if (val > target) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

static void build_propagator(int N, double *Gq, double *Er, double *tmp_r, double *tmp_i) {
    double *re = calloc(N * N, sizeof(double));
    double *im = calloc(N * N, sizeof(double));
    for (int iy = 0; iy < N; iy++) {
        int ky = (iy <= N / 2) ? iy : iy - N;
        double qy = (2.0 * M_PI * ky) / N;
        for (int ix = 0; ix < N; ix++) {
            int kx = (ix <= N / 2) ? ix : ix - N;
            double qx = (2.0 * M_PI * kx) / N;
            double q2 = qx * qx + qy * qy;
            double g = 0.0;
            if (q2 > 0.0) g = -4.0 * qx * qx * qy * qy / (q2 * q2);
            Gq[iy * N + ix] = g;
            re[iy * N + ix] = g;
        }
    }
    fft2d(re, im, N, 1, tmp_r, tmp_i);
    for (int i = 0; i < N * N; i++) Er[i] = re[i];
    free(re); free(im);
}

static int cmp_double(const void *a, const void *b) {
    double da = *(const double *)a, db = *(const double *)b;
    return (da > db) - (da < db);
}

/* Compute strain heterogeneity delta_gamma across streamlines (Pollard & Fielding Sec III.B) */
static double calc_delta_gamma(const double *cum_dl, int N, double *row_tmp) {
    /* cum_dl[y*N + x] = total plastic strain released at site (x,y);
     * Wait: streamline strain gamma(y) = gamma_bar + row_mean(cum_dl) - mean(cum_dl) */
    double tot = 0.0;
    for (int y = 0; y < N; y++) {
        double s = 0.0;
        for (int x = 0; x < N; x++) s += cum_dl[y * N + x];
        row_tmp[y] = s / N;
        tot += row_tmp[y];
    }
    double m = tot / N, v = 0.0;
    for (int y = 0; y < N; y++) { double d = row_tmp[y] - m; v += d * d; }
    return sqrt(v / N);
}

int main(int argc, char **argv) {
    if (argc < 9) {
        fprintf(stderr, "Usage: %s N dist l0 seed_start nsamples init_bal out_prefix save_E_only\n"
                        "  dist: 0=Gaussian, 1=Beta, 2=Weibull_thresholds\n"
                        "  init_bal: 0=no initial FB, 1=FB via (G), 2=FB via (1+G)\n", argv[0]);
        return 1;
    }
    int N = atoi(argv[1]);
    int dist = atoi(argv[2]);
    double l0 = atof(argv[3]);
    uint64_t seed_start = strtoull(argv[4], NULL, 10);
    int nsamples = atoi(argv[5]);
    int init_bal = atoi(argv[6]);
    const char *out_prefix = argv[7];
    int mode_e = atoi(argv[8]);

    int NN = N * N;
    double *Gq = malloc(NN * sizeof(double));
    double *Er = malloc(NN * sizeof(double));
    double *tmp_r = malloc(N * sizeof(double));
    double *tmp_i = malloc(N * sizeof(double));
    build_propagator(N, Gq, Er, tmp_r, tmp_i);

    if (mode_e) {
        double sum2 = 0.0;
        for (int i = 0; i < NN; i++) sum2 += Er[i] * Er[i];
        printf("N=%d E(0,0)=%.6f E(0,1)=%.6f E(1,1)=%.6f E(0,2)=%.6f E(0,5)=%.6f sumE2=%.6f\n",
               N, Er[0], Er[1], Er[N + 1], Er[2], Er[5], sum2);
        free(Gq); free(Er); free(tmp_r); free(tmp_i);
        return 0;
    }

    double beta_alpha = 1.0;
    double w_k = 1.0, w_lam = 1.0;
    double w_k_post = weibull_k_from_l0(0.5);
    double w_lam_post = 1.0 / tgamma(1.0 + 1.0 / w_k_post);
    if (dist == 1) beta_alpha = 0.5 * (1.0 / (l0 * l0) - 1.0);
    if (dist == 2) { w_k = weibull_k_from_l0(l0); w_lam = 1.0 / tgamma(1.0 + 1.0 / w_k); }

    double *l = malloc(NN * sizeof(double));
    double *lc = malloc(NN * sizeof(double));
    double *cum_dl = malloc(NN * sizeof(double));
    double *re = malloc(NN * sizeof(double));
    double *im = malloc(NN * sizeof(double));
    double *row_tmp = malloc(N * sizeof(double));
    double *col_tmp = malloc(N * sizeof(double));
    double *gap_top = malloc(NN * sizeof(double));
    int *yielded_once = malloc(NN * sizeof(int));
    int *aval_list = malloc(NN * sizeof(int));
    double *aval_dl = malloc(NN * sizeof(double));
    int *y_cnt = malloc(N * sizeof(int));
    int *x_cnt = malloc(N * sizeof(int));

    char sum_path[512];
    snprintf(sum_path, sizeof(sum_path), "%s_summary.csv", out_prefix);
    FILE *fsum = fopen(sum_path, "w");
    if (!fsum) { fprintf(stderr, "Cannot open %s\n", sum_path); return 1; }
    fprintf(fsum, "sample,seed,N,dist,l0,init_bal,gap_mean,gap_std,gap_skew,"
                  "x1,x2,x3,x5,x10,min_line_mean,min_w2,min_w4,min_w8,min_w16,"
                  "gam_1,gam_f,sig_before_f,dsig_f,s_f,axis_f,gam_peak,sig_peak,sig_ss,"
                  "gam_dg01,dsig_total,np_before_f,n_steps_before_f,max_aval_before_f,dg_before_f,"
                  "np_at_090,smax_at_090,dg_at_090,np_at_095,smax_at_095,dg_at_095,"
                  "np_g1p01,smax_g1p01,np_g1p02,smax_g1p02,np_g1p05,smax_g1p05,f_fail_in_1st,band_frac_f\n");

    double lw = 0.02;
    double invNN = 1.0 / NN;
    double sum_e2 = 0.0;
    for (int i = 0; i < NN; i++) sum_e2 += Er[i] * Er[i];

    /* Save exact post-balance empirical gap distribution from sample 0 for theory checks */
    char gap_path[512];
    snprintf(gap_path, sizeof(gap_path), "%s_gap0.bin", out_prefix);

    double t0 = (double)clock() / CLOCKS_PER_SEC;
    for (int k = 0; k < nsamples; k++) {
        uint64_t seed = seed_start + (uint64_t)k;
        rng_t rng; rng_seed(&rng, seed);

        /* Initialize */
        if (dist == 0) {
            for (int i = 0; i < NN; i++) { l[i] = l0 * rng_gauss(&rng); lc[i] = 1.0; }
        } else if (dist == 1) {
            for (int i = 0; i < NN; i++) {
                double g1 = rng_gamma(&rng, beta_alpha);
                double g2 = rng_gamma(&rng, beta_alpha);
                double b = g1 / (g1 + g2);
                l[i] = 2.0 * b - 1.0;
                lc[i] = 1.0;
            }
        } else {
            for (int i = 0; i < NN; i++) {
                double u = rng_d(&rng); if (u < 1e-15) u = 1e-15;
                l[i] = 0.0;
                lc[i] = w_lam * pow(-log(u), 1.0 / w_k);
            }
        }

        /* Initial force balance (only if dist != 2 and init_bal > 0) */
        if (dist != 2 && init_bal > 0) {
            double mean0 = 0.0;
            for (int i = 0; i < NN; i++) { re[i] = l[i]; im[i] = 0.0; mean0 += l[i]; }
            mean0 *= invNN;
            fft2d(re, im, N, 0, tmp_r, tmp_i);
            for (int i = 0; i < NN; i++) {
                double fac = (i == 0) ? 1.0 : (init_bal == 1 ? -Gq[i] : (1.0 + Gq[i]));
                re[i] *= fac; im[i] *= fac;
            }
            fft2d(re, im, N, 1, tmp_r, tmp_i);
            for (int i = 0; i < NN; i++) l[i] = re[i];
            (void)mean0;
        }
        if (k == 0) {
            FILE *fg = fopen(gap_path, "wb");
            if (fg) {
                for (int i = 0; i < NN; i++) gap_top[i] = lc[i] - l[i];
                fwrite(gap_top, sizeof(double), NN, fg);
                fclose(fg);
            }
        }

        /* Unloaded gap observables */
        double gm = 0.0, g2 = 0.0, g3 = 0.0;
        for (int i = 0; i < NN; i++) {
            double x = lc[i] - l[i];
            gap_top[i] = x;
            gm += x;
        }
        gm *= invNN;
        for (int i = 0; i < NN; i++) {
            double dx = gap_top[i] - gm;
            g2 += dx * dx; g3 += dx * dx * dx;
        }
        double gstd = sqrt(g2 * invNN);
        double gskew = (gstd > 0) ? (g3 * invNN) / (gstd * gstd * gstd) : 0.0;
        /* Partial top-10 smallest gaps */
        double top10[10];
        for (int t = 0; t < 10; t++) top10[t] = 1e9;
        for (int i = 0; i < NN; i++) {
            double x = gap_top[i];
            if (x < top10[9]) {
                int p = 9;
                while (p > 0 && x < top10[p - 1]) { top10[p] = top10[p - 1]; p--; }
                top10[p] = x;
            }
        }
        /* Line & contiguous window min mean gaps along x and y */
        double min_line = 1e9, min_w2 = 1e9, min_w4 = 1e9, min_w8 = 1e9, min_w16 = 1e9;
        for (int y = 0; y < N; y++) {
            double rs = 0.0;
            for (int x = 0; x < N; x++) rs += gap_top[y * N + x];
            if (rs / N < min_line) min_line = rs / N;
            for (int x = 0; x < N; x++) {
                double s2 = gap_top[y * N + x] + gap_top[y * N + ((x + 1) & (N - 1))];
                if (s2 * 0.5 < min_w2) min_w2 = s2 * 0.5;
                double s4 = s2 + gap_top[y * N + ((x + 2) & (N - 1))] + gap_top[y * N + ((x + 3) & (N - 1))];
                if (s4 * 0.25 < min_w4) min_w4 = s4 * 0.25;
                double s8 = s4;
                for (int w = 4; w < 8; w++) s8 += gap_top[y * N + ((x + w) & (N - 1))];
                if (s8 * 0.125 < min_w8) min_w8 = s8 * 0.125;
                double s16 = s8;
                for (int w = 8; w < 16; w++) s16 += gap_top[y * N + ((x + w) & (N - 1))];
                if (s16 / 16.0 < min_w16) min_w16 = s16 / 16.0;
            }
        }
        for (int x = 0; x < N; x++) {
            double cs = 0.0;
            for (int y = 0; y < N; y++) cs += gap_top[y * N + x];
            if (cs / N < min_line) min_line = cs / N;
            for (int y = 0; y < N; y++) {
                double s2 = gap_top[y * N + x] + gap_top[((y + 1) & (N - 1)) * N + x];
                if (s2 * 0.5 < min_w2) min_w2 = s2 * 0.5;
                double s4 = s2 + gap_top[((y + 2) & (N - 1)) * N + x] + gap_top[((y + 3) & (N - 1)) * N + x];
                if (s4 * 0.25 < min_w4) min_w4 = s4 * 0.25;
                double s8 = s4;
                for (int w = 4; w < 8; w++) s8 += gap_top[((y + w) & (N - 1)) * N + x];
                if (s8 * 0.125 < min_w8) min_w8 = s8 * 0.125;
                double s16 = s8;
                for (int w = 8; w < 16; w++) s16 += gap_top[((y + w) & (N - 1)) * N + x];
                if (s16 / 16.0 < min_w16) min_w16 = s16 / 16.0;
            }
        }

        /* Extremal AQS shear */
        memset(cum_dl, 0, NN * sizeof(double));
        memset(yielded_once, 0, NN * sizeof(int));
        double gamma = 0.0, sig = 0.0;
        for (int i = 0; i < NN; i++) sig += l[i];
        sig *= invNN;
        double gam_1 = -1.0, gam_f = -1.0, sig_before_f = 0.0, dsig_f = -1.0, gam_peak = 0.0, sig_peak = sig;
        double gam_dg01 = -1.0, band_frac_f = 0.0;
        int s_f = 0, axis_f = -1;
        int np_tot = 0, n_steps = 0, max_aval_cur = 0;
        int np_before_f = 0, n_steps_before_f = 0, max_aval_before_f = 0;
        double dg_before_f = 0.0;
        int np_90 = -1, smax_90 = 0, np_95 = -1, smax_95 = 0;
        double dg_90 = 0.0, dg_95 = 0.0;
        int np_g1p01 = -1, smax_g1p01 = 0, np_g1p02 = -1, smax_g1p02 = 0, np_g1p05 = -1, smax_g1p05 = 0;
        int f_fail_in_1st = 0;
        int max_strain_steps = 500000;
        double gmax = 1.6;
        double sig_ss_acc = 0.0; int sig_ss_cnt = 0;
        double dg_cur = 0.0;

        for (int st = 0; st < max_strain_steps && gamma < gmax; st++) {
            /* Find minimum gap (handle already >= lc too) */
            double dmin = lc[0] - l[0];
            for (int i = 1; i < NN; i++) {
                double g = lc[i] - l[i];
                if (g < dmin) dmin = g;
            }
            if (dmin < 0.0) dmin = 0.0;
            double dgam = dmin + 1e-12;
            double gam_next = gamma + dgam;

            /* Record fixed-strain snapshots strictly BEFORE advancing past target */
            if (np_90 < 0 && gam_next > 0.90 * 1.0 && gamma <= 0.90) { np_90 = np_tot; smax_90 = max_aval_cur; dg_90 = dg_cur; }
            if (np_95 < 0 && gam_next > 0.95 * 1.0 && gamma <= 0.95) { np_95 = np_tot; smax_95 = max_aval_cur; dg_95 = dg_cur; }
            if (gam_1 >= 0.0) {
                if (np_g1p01 < 0 && gam_next > gam_1 + 0.01) { np_g1p01 = np_tot; smax_g1p01 = max_aval_cur; }
                if (np_g1p02 < 0 && gam_next > gam_1 + 0.02) { np_g1p02 = np_tot; smax_g1p02 = max_aval_cur; }
                if (np_g1p05 < 0 && gam_next > gam_1 + 0.05) { np_g1p05 = np_tot; smax_g1p05 = max_aval_cur; }
            }

            /* Apply affine strain */
            for (int i = 0; i < NN; i++) l[i] += dgam;
            gamma = gam_next;
            sig += dgam;
            if (gam_1 < 0.0) gam_1 = gamma;
            if (sig > sig_peak) { sig_peak = sig; gam_peak = gamma; }
            double sig_before = sig;
            int np_prev_step = np_tot;
            int max_aval_prev = max_aval_cur;
            double dg_prev_step = dg_cur;

            /* Trigger avalanche */
            int s_aval = 0;
            double dl_tot_step = 0.0;
            int iter_safety = 0;
            memset(y_cnt, 0, N * sizeof(int));
            memset(x_cnt, 0, N * sizeof(int));

            while (iter_safety < 20000) {
                int na = 0;
                for (int i = 0; i < NN; i++) {
                    if (l[i] >= lc[i]) {
                        double lnew;
                        if (dist != 2) {
                            lnew = lw * rng_gauss(&rng);
                        } else {
                            lnew = 0.0;
                            double u = rng_d(&rng); if (u < 1e-15) u = 1e-15;
                            lc[i] = w_lam_post * pow(-log(u), 1.0 / w_k_post);
                        }
                        double dl = l[i] - lnew;
                        aval_list[na] = i;
                        aval_dl[na] = dl;
                        na++;
                        cum_dl[i] += dl;
                        yielded_once[i] = 1;
                        y_cnt[i / N]++; x_cnt[i % N]++;
                        dl_tot_step += dl;
                    }
                }
                if (na == 0) break;
                s_aval += na;
                iter_safety++;
                if (na <= 4) {
                    /* Direct real-space propagation */
                    for (int a = 0; a < na; a++) {
                        int idx = aval_list[a];
                        int x0 = idx % N, y0 = idx / N;
                        double dl = aval_dl[a];
                        double off = dl * invNN;
                        for (int y = 0; y < N; y++) {
                            int dy = (y - y0) & (N - 1);
                            const double *Erow = Er + dy * N;
                            double *lrow = l + y * N;
                            for (int x = 0; x < N; x++) {
                                lrow[x] += dl * Erow[(x - x0) & (N - 1)] - off;
                            }
                        }
                    }
                } else {
                    /* FFT propagation */
                    memset(re, 0, NN * sizeof(double));
                    memset(im, 0, NN * sizeof(double));
                    for (int a = 0; a < na; a++) re[aval_list[a]] += aval_dl[a];
                    fft2d(re, im, N, 0, tmp_r, tmp_i);
                    for (int i = 0; i < NN; i++) {
                        double fac = (i == 0) ? -invNN : Gq[i];
                        re[i] *= fac; im[i] *= fac;
                    }
                    /* Fix zero mode: re[0] = -sum(dl) = -NN * dSig, so IFFT gives -sum(dl)/NN! Wait:
                     * fft2d forward has no 1/NN, inverse has 1/NN, so setting fac=-1.0 gives -sum(dl)/NN! */
                    double sum_dl_batch = 0.0;
                    for (int a = 0; a < na; a++) sum_dl_batch += aval_dl[a];
                    re[0] = -sum_dl_batch; im[0] = 0.0;
                    fft2d(re, im, N, 1, tmp_r, tmp_i);
                    for (int i = 0; i < NN; i++) l[i] += re[i];
                }
            }
            np_tot += s_aval;
            n_steps++;
            if (s_aval > max_aval_cur) max_aval_cur = s_aval;
            double dsig = dl_tot_step * invNN;
            sig -= dsig;
            dg_cur = calc_delta_gamma(cum_dl, N, row_tmp);
            if (gam_dg01 < 0.0 && dg_cur >= 0.1) gam_dg01 = gamma;

            if (dsig > dsig_f) {
                dsig_f = dsig; gam_f = gamma; sig_before_f = sig_before; s_f = s_aval;
                np_before_f = np_prev_step; n_steps_before_f = n_steps - 1;
                max_aval_before_f = max_aval_prev; dg_before_f = dg_prev_step;
                f_fail_in_1st = (n_steps == 1) ? 1 : 0;
                int my = 0, mx = 0;
                for (int i = 0; i < N; i++) {
                    if (y_cnt[i] > my) my = y_cnt[i];
                    if (x_cnt[i] > mx) mx = x_cnt[i];
                }
                if (my >= mx) { axis_f = 0; band_frac_f = s_aval ? (double)my / s_aval : 0.0; }
                else { axis_f = 1; band_frac_f = s_aval ? (double)mx / s_aval : 0.0; }
            }

            if (gamma > 1.2) { sig_ss_acc += sig; sig_ss_cnt++; }
            /* Fast exit once catastrophic shear-band drop > 0.08 occurred (post-yield steady state
             * does not change gam_f; keep 0.02 extra strain to confirm no larger secondary drop). */
            if (dsig_f > 0.08 && gamma > gam_f + 0.02) break;
            if (dsig_f > 0.05 && sig < sig_peak - 0.12 && gamma > gam_peak + 0.05) break;
        }
        double sig_ss = sig_ss_cnt ? sig_ss_acc / sig_ss_cnt : sig;
        fprintf(fsum, "%d,%llu,%d,%d,%.4f,%d,%.6f,%.6f,%.4f,"
                      "%.7f,%.7f,%.7f,%.7f,%.7f,%.6f,%.6f,%.6f,%.6f,%.6f,"
                      "%.7f,%.7f,%.6f,%.6f,%d,%d,%.7f,%.6f,%.6f,"
                      "%.7f,%.6f,%d,%d,%d,%.6e,"
                      "%d,%d,%.6e,%d,%d,%.6e,"
                      "%d,%d,%d,%d,%d,%d,%d,%.4f\n",
                k, (unsigned long long)seed, N, dist, l0, init_bal, gm, gstd, gskew,
                top10[0], top10[1], top10[2], top10[4], top10[9],
                min_line, min_w2, min_w4, min_w8, min_w16,
                gam_1, gam_f, sig_before_f, dsig_f, s_f, axis_f, gam_peak, sig_peak, sig_ss,
                gam_dg01, sig_peak - sig_ss, np_before_f, n_steps_before_f, max_aval_before_f, dg_before_f,
                np_90, smax_90, dg_90, np_95, smax_95, dg_95,
                np_g1p01, smax_g1p01, np_g1p02, smax_g1p02, np_g1p05, smax_g1p05, f_fail_in_1st, band_frac_f);
        if ((k + 1) % 50 == 0 || k == nsamples - 1) {
            double dt = (double)clock() / CLOCKS_PER_SEC - t0;
            printf("[N=%d d=%d l0=%.3f %d/%d] dt=%.1fs last gam1=%.4f gamf=%.4f dsig=%.3f s_f=%d np_bf=%d\n",
                   N, dist, l0, k + 1, nsamples, dt, gam_1, gam_f, dsig_f, s_f, np_before_f);
            fflush(stdout);
        }
    }
    (void)sum_e2; (void)col_tmp;
    fclose(fsum);
    free(Gq); free(Er); free(tmp_r); free(tmp_i);
    free(l); free(lc); free(cum_dl); free(re); free(im);
    free(row_tmp); free(col_tmp); free(gap_top); free(yielded_once);
    free(aval_list); free(aval_dl); free(y_cnt); free(x_cnt);
    return 0;
}
