/*
 * epm2d_replay.c - Replay the exact unloaded initial fields of epm2d.c with
 * independent post-yield random draws (and deterministic lw=0 post-yield
 * relaxation for dist != 2) to measure how much failure-strain variance is
 * encoded in the full unloaded stress/threshold field.
 *
 * Usage:
 *   epm2d_replay N dist l0 seed_start nsamples init_bal out_csv [post_seed_offset] [verify_orig_n]
 *     post_seed_offset: offset added to seed for independent post-yield RNG (default 1000000)
 *     verify_orig_n:    number of initial samples for which to also re-run the original
 *                       post-yield RNG stream as a bit-for-bit verification check (default 5;
 *                       use -1 for all samples).
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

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

typedef struct {
    double gam_f;
    double dsig_f;
    int s_f;
    int np_before_f;
} run_out_t;

static run_out_t run_aqs(
    int N, int dist, double lw, double w_k_post, double w_lam_post,
    const double *l_init, const double *lc_init,
    const double *Gq, const double *Er,
    double *l, double *lc, double *re, double *im, double *tmp_r, double *tmp_i,
    int *aval_list, double *aval_dl, rng_t *rng_post, int det_zero_lw
) {
    int NN = N * N;
    double invNN = 1.0 / NN;
    memcpy(l, l_init, NN * sizeof(double));
    memcpy(lc, lc_init, NN * sizeof(double));

    double gamma = 0.0, sig = 0.0;
    for (int i = 0; i < NN; i++) sig += l[i];
    sig *= invNN;

    double gam_f = -1.0, dsig_f = -1.0, gam_peak = 0.0, sig_peak = sig;
    int s_f = 0, np_tot = 0, np_before_f = 0;
    int max_strain_steps = 500000;
    double gmax = 1.6;

    for (int st = 0; st < max_strain_steps && gamma < gmax; st++) {
        double dmin = lc[0] - l[0];
        for (int i = 1; i < NN; i++) {
            double g = lc[i] - l[i];
            if (g < dmin) dmin = g;
        }
        if (dmin < 0.0) dmin = 0.0;
        double dgam = dmin + 1e-12;
        gamma += dgam;
        for (int i = 0; i < NN; i++) l[i] += dgam;
        sig += dgam;
        if (sig > sig_peak) { sig_peak = sig; gam_peak = gamma; }
        int np_prev_step = np_tot;

        int s_aval = 0;
        double dl_tot_step = 0.0;
        int iter_safety = 0;
        while (iter_safety < 20000) {
            int na = 0;
            for (int i = 0; i < NN; i++) {
                if (l[i] >= lc[i]) {
                    double lnew;
                    if (dist != 2) {
                        lnew = det_zero_lw ? 0.0 : (lw * rng_gauss(rng_post));
                    } else {
                        lnew = 0.0;
                        double u = rng_d(rng_post); if (u < 1e-15) u = 1e-15;
                        lc[i] = w_lam_post * pow(-log(u), 1.0 / w_k_post);
                    }
                    double dl = l[i] - lnew;
                    aval_list[na] = i;
                    aval_dl[na] = dl;
                    na++;
                    dl_tot_step += dl;
                }
            }
            if (na == 0) break;
            s_aval += na;
            iter_safety++;
            if (na <= 4) {
                for (int a = 0; a < na; a++) {
                    int idx = aval_list[a];
                    int x0 = idx % N, y0 = idx / N;
                    double dl = aval_dl[a];
                    double off = dl * invNN;
                    for (int y = 0; y < N; y++) {
                        int dy = (y - y0) & (N - 1);
                        const double *Erow = Er + dy * N;
                        double *lrow = l + y * N;
                        int x;
                        for (x = 0; x < x0; x++) {
                            lrow[x] += dl * Erow[x - x0 + N] - off;
                        }
                        for (x = x0; x < N; x++) {
                            lrow[x] += dl * Erow[x - x0] - off;
                        }
                    }
                }
            } else {
                memset(re, 0, NN * sizeof(double));
                memset(im, 0, NN * sizeof(double));
                double sum_dl_batch = 0.0;
                for (int a = 0; a < na; a++) {
                    re[aval_list[a]] += aval_dl[a];
                    sum_dl_batch += aval_dl[a];
                }
                fft2d(re, im, N, 0, tmp_r, tmp_i);
                for (int i = 0; i < NN; i++) {
                    double fac = (i == 0) ? -invNN : Gq[i];
                    re[i] *= fac; im[i] *= fac;
                }
                re[0] = -sum_dl_batch; im[0] = 0.0;
                fft2d(re, im, N, 1, tmp_r, tmp_i);
                for (int i = 0; i < NN; i++) l[i] += re[i];
            }
        }
        np_tot += s_aval;
        double dsig = dl_tot_step * invNN;
        sig -= dsig;
        if (dsig > dsig_f) {
            dsig_f = dsig; gam_f = gamma; s_f = s_aval;
            np_before_f = np_prev_step;
        }
        if (dsig_f > 0.08 && gamma > gam_f + 0.02) break;
        if (dsig_f > 0.05 && sig < sig_peak - 0.12 && gamma > gam_peak + 0.05) break;
    }
    run_out_t out = { gam_f, dsig_f, s_f, np_before_f };
    return out;
}

int main(int argc, char **argv) {
    if (argc < 8) {
        fprintf(stderr, "Usage: %s N dist l0 seed_start nsamples init_bal out_csv [post_seed_offset] [verify_orig_n] [lw]\n", argv[0]);
        return 1;
    }
    int N = atoi(argv[1]);
    int dist = atoi(argv[2]);
    double l0 = atof(argv[3]);
    uint64_t seed_start = strtoull(argv[4], NULL, 10);
    int nsamples = atoi(argv[5]);
    int init_bal = atoi(argv[6]);
    const char *out_csv = argv[7];
    uint64_t post_offset = (argc >= 9) ? strtoull(argv[8], NULL, 10) : 1000000ULL;
    int verify_orig_n = (argc >= 10) ? atoi(argv[9]) : 5;
    double lw = (argc >= 11) ? atof(argv[10]) : 0.02;

    int NN = N * N;
    double *Gq = malloc(NN * sizeof(double));
    double *Er = malloc(NN * sizeof(double));
    double *tmp_r = malloc(N * sizeof(double));
    double *tmp_i = malloc(N * sizeof(double));
    build_propagator(N, Gq, Er, tmp_r, tmp_i);

    double beta_alpha = (dist == 1) ? 0.5 * (1.0 / (l0 * l0) - 1.0) : 1.0;
    double w_k = (dist == 2) ? weibull_k_from_l0(l0) : 1.0;
    double w_lam = (dist == 2) ? (1.0 / tgamma(1.0 + 1.0 / w_k)) : 1.0;
    double w_k_post = weibull_k_from_l0(0.5);
    double w_lam_post = 1.0 / tgamma(1.0 + 1.0 / w_k_post);

    double *l_init = malloc(NN * sizeof(double));
    double *lc_init = malloc(NN * sizeof(double));
    double *l = malloc(NN * sizeof(double));
    double *lc = malloc(NN * sizeof(double));
    double *re = malloc(NN * sizeof(double));
    double *im = malloc(NN * sizeof(double));
    int *aval_list = malloc(NN * sizeof(int));
    double *aval_dl = malloc(NN * sizeof(double));

    FILE *fp = fopen(out_csv, "w");
    if (!fp) { fprintf(stderr, "Cannot open %s\n", out_csv); return 1; }
    fprintf(fp, "sample,seed,N,dist,l0,gam_f_orig_check,gam_f_rerun,gam_f_det0,dsig_f_rerun,np_bf_rerun\n");

    for (int k = 0; k < nsamples; k++) {
        uint64_t seed = seed_start + (uint64_t)k;
        rng_t rng; rng_seed(&rng, seed);

        if (dist == 0) {
            for (int i = 0; i < NN; i++) { l_init[i] = l0 * rng_gauss(&rng); lc_init[i] = 1.0; }
        } else if (dist == 1) {
            for (int i = 0; i < NN; i++) {
                double g1 = rng_gamma(&rng, beta_alpha);
                double g2 = rng_gamma(&rng, beta_alpha);
                l_init[i] = 2.0 * (g1 / (g1 + g2)) - 1.0;
                lc_init[i] = 1.0;
            }
        } else {
            for (int i = 0; i < NN; i++) {
                double u = rng_d(&rng); if (u < 1e-15) u = 1e-15;
                l_init[i] = 0.0;
                lc_init[i] = w_lam * pow(-log(u), 1.0 / w_k);
            }
        }

        if (dist != 2 && init_bal > 0) {
            for (int i = 0; i < NN; i++) { re[i] = l_init[i]; im[i] = 0.0; }
            fft2d(re, im, N, 0, tmp_r, tmp_i);
            for (int i = 0; i < NN; i++) {
                double fac = (i == 0) ? 1.0 : (init_bal == 1 ? -Gq[i] : (1.0 + Gq[i]));
                re[i] *= fac; im[i] *= fac;
            }
            fft2d(re, im, N, 1, tmp_r, tmp_i);
            for (int i = 0; i < NN; i++) l_init[i] = re[i];
        }

        double gf_orig_check = -1.0;
        if (verify_orig_n < 0 || k < verify_orig_n) {
            rng_t rng_orig = rng;
            run_out_t o0 = run_aqs(N, dist, lw, w_k_post, w_lam_post, l_init, lc_init,
                                   Gq, Er, l, lc, re, im, tmp_r, tmp_i, aval_list, aval_dl, &rng_orig, 0);
            gf_orig_check = o0.gam_f;
        }

        rng_t rng_p1; rng_seed(&rng_p1, seed + post_offset);
        run_out_t o1 = run_aqs(N, dist, lw, w_k_post, w_lam_post, l_init, lc_init,
                               Gq, Er, l, lc, re, im, tmp_r, tmp_i, aval_list, aval_dl, &rng_p1, 0);

        double gf_det = -1.0;
        if (dist != 2) {
            rng_t rng_dummy; rng_seed(&rng_dummy, 0);
            run_out_t od = run_aqs(N, dist, 0.0, w_k_post, w_lam_post, l_init, lc_init,
                                   Gq, Er, l, lc, re, im, tmp_r, tmp_i, aval_list, aval_dl, &rng_dummy, 1);
            gf_det = od.gam_f;
        }

        fprintf(fp, "%d,%llu,%d,%d,%.4f,%.7f,%.7f,%.7f,%.6f,%d\n",
                k, (unsigned long long)seed, N, dist, l0,
                gf_orig_check, o1.gam_f, gf_det, o1.dsig_f, o1.np_before_f);
    }

    fclose(fp);
    free(Gq); free(Er); free(tmp_r); free(tmp_i);
    free(l_init); free(lc_init); free(l); free(lc);
    free(re); free(im); free(aval_list); free(aval_dl);
    return 0;
}
