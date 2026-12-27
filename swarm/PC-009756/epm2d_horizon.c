/*
 * epm2d_horizon.c - Pre-failure event horizon probe for the 2D Gaussian EPM.
 *
 * Starting from the exact unloaded initial stress field of epm2d.c (init_bal=1),
 * advances up to K_pre deterministic (lw=0) AQS plastic steps (stopping early if
 * a spanning shear band s >= N/2 already occurred, in which case the exact
 * deterministic failure strain is recorded), and from the resulting partially
 * scarred stress field evaluates the static single-seed 2D Eshelby runaway
 * strain g2d_span(K_pre) (no further pre-failure rearrangements allowed).
 *
 * Bridges K_pre = 0 (strictly unloaded static Eshelby nucleus) to K_pre = inf
 * (full deterministic replay det0).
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

typedef struct { double gap; int idx; } site_t;
static int cmp_site(const void *a, const void *b) {
    double da = ((const site_t *)a)->gap, db = ((const site_t *)b)->gap;
    return (da > db) - (da < db);
}

static int propagate_avalanche(int N, const double *Gq, const double *Er, double *l,
                               double *re, double *im, double *tr, double *ti,
                               int *al, double *adl, int stop_at_span) {
    int NN = N * N;
    double invNN = 1.0 / NN;
    int s = 0, it = 0;
    int max_it = stop_at_span ? 500 : 20000;
    while (it < max_it && (!stop_at_span || s < N / 2)) {
        int na = 0;
        for (int i = 0; i < NN; i++) {
            if (l[i] >= 1.0) {
                al[na] = i; adl[na] = l[i]; na++;
            }
        }
        if (na == 0) break;
        s += na; it++;
        if (na <= 4) {
            for (int a = 0; a < na; a++) {
                int idx = al[a], x0 = idx % N, y0 = idx / N;
                double dl = adl[a], off = dl * invNN;
                for (int y = 0; y < N; y++) {
                    int dy = (y - y0) & (N - 1);
                    const double *Erow = Er + dy * N;
                    double *lr = l + y * N;
                    for (int x = 0; x < x0; x++) lr[x] += dl * Erow[x - x0 + N] - off;
                    for (int x = x0; x < N; x++) lr[x] += dl * Erow[x - x0] - off;
                }
            }
        } else {
            memset(re, 0, NN * sizeof(double));
            memset(im, 0, NN * sizeof(double));
            double sdl = 0.0;
            for (int a = 0; a < na; a++) { re[al[a]] += adl[a]; sdl += adl[a]; }
            fft2d(re, im, N, 0, tr, ti);
            for (int i = 0; i < NN; i++) { re[i] *= Gq[i]; im[i] *= Gq[i]; }
            re[0] = -sdl; im[0] = 0.0;
            fft2d(re, im, N, 1, tr, ti);
            for (int i = 0; i < NN; i++) l[i] += re[i];
        }
    }
    return s;
}

static double eval_static_2d_span(int N, const double *Gq, const double *Er,
                                  const double *l_cur, double gam_cur, int max_cand,
                                  double *l2, double *re, double *im, double *tr, double *ti,
                                  int *al, double *adl, site_t *sites) {
    int NN = N * N;
    for (int i = 0; i < NN; i++) {
        sites[i].gap = 1.0 - l_cur[i];
        sites[i].idx = i;
    }
    qsort(sites, NN, sizeof(site_t), cmp_site);
    int lim = (max_cand < NN) ? max_cand : NN;
    for (int c = 0; c < lim; c++) {
        int idx0 = sites[c].idx;
        double dgam = sites[c].gap;
        if (dgam < 0.0) dgam = 0.0;
        for (int i = 0; i < NN; i++) {
            double g = 1.0 - l_cur[i];
            if (i == idx0) l2[i] = 1.0;
            else if (g <= dgam) l2[i] = 0.0;
            else l2[i] = l_cur[i] + dgam;
        }
        int s = propagate_avalanche(N, Gq, Er, l2, re, im, tr, ti, al, adl, 1);
        if (s >= N / 2) return gam_cur + dgam;
    }
    return -1.0;
}

int main(int argc, char **argv) {
    if (argc < 6) {
        fprintf(stderr, "Usage: %s N l0 seed_start nsamples out_csv\n", argv[0]);
        return 1;
    }
    int N = atoi(argv[1]);
    double l0 = atof(argv[2]);
    uint64_t seed_start = strtoull(argv[3], NULL, 10);
    int nsamples = atoi(argv[4]);
    const char *out_csv = argv[5];

    const int K_list[] = {0, 1, 2, 5, 10, 20, 40};
    const int nK = 7;

    int NN = N * N;
    double *Gq = malloc(NN * sizeof(double));
    double *Er = malloc(NN * sizeof(double));
    double *re = calloc(NN, sizeof(double));
    double *im = calloc(NN, sizeof(double));
    double *tr = malloc(N * sizeof(double));
    double *ti = malloc(N * sizeof(double));
    for (int iy = 0; iy < N; iy++) {
        int ky = (iy <= N / 2) ? iy : iy - N;
        double qy = (2.0 * M_PI * ky) / N;
        for (int ix = 0; ix < N; ix++) {
            int kx = (ix <= N / 2) ? ix : ix - N;
            double qx = (2.0 * M_PI * kx) / N;
            double q2 = qx * qx + qy * qy;
            double g = (q2 > 0.0) ? -4.0 * qx * qx * qy * qy / (q2 * q2) : 0.0;
            Gq[iy * N + ix] = g; re[iy * N + ix] = g;
        }
    }
    fft2d(re, im, N, 1, tr, ti);
    memcpy(Er, re, NN * sizeof(double));

    double *l = malloc(NN * sizeof(double));
    double *l2 = malloc(NN * sizeof(double));
    int *al = malloc(NN * sizeof(int));
    double *adl = malloc(NN * sizeof(double));
    site_t *sites = malloc(NN * sizeof(site_t));

    FILE *fp = fopen(out_csv, "w");
    fprintf(fp, "sample,seed,N,l0,g_K0,g_K1,g_K2,g_K5,g_K10,g_K20,g_K40,failed_by_K40\n");

    for (int k = 0; k < nsamples; k++) {
        uint64_t seed = seed_start + (uint64_t)k;
        rng_t rng; rng_seed(&rng, seed);
        for (int i = 0; i < NN; i++) { re[i] = l0 * rng_gauss(&rng); im[i] = 0.0; }
        fft2d(re, im, N, 0, tr, ti);
        for (int i = 0; i < NN; i++) {
            double fac = (i == 0) ? 1.0 : -Gq[i];
            re[i] *= fac; im[i] *= fac;
        }
        fft2d(re, im, N, 1, tr, ti);
        for (int i = 0; i < NN; i++) l[i] = re[i];

        double gam = 0.0;
        int failed = 0;
        double gam_fail = -1.0;
        double g_out[7];

        int ki = 0;
        if (K_list[ki] == 0) {
            g_out[ki] = eval_static_2d_span(N, Gq, Er, l, gam, 400, l2, re, im, tr, ti, al, adl, sites);
            ki++;
        }

        for (int st = 1; st <= K_list[nK - 1] && ki < nK; st++) {
            if (!failed) {
                double dmin = 1.0 - l[0];
                for (int i = 1; i < NN; i++) {
                    double g = 1.0 - l[i];
                    if (g < dmin) dmin = g;
                }
                if (dmin < 0.0) dmin = 0.0;
                double dgam = dmin + 1e-12;
                gam += dgam;
                for (int i = 0; i < NN; i++) l[i] += dgam;
                int s = propagate_avalanche(N, Gq, Er, l, re, im, tr, ti, al, adl, 0);
                if (s >= N / 2) {
                    failed = 1;
                    gam_fail = gam;
                }
            }
            if (st == K_list[ki]) {
                if (failed) g_out[ki] = gam_fail;
                else g_out[ki] = eval_static_2d_span(N, Gq, Er, l, gam, 400, l2, re, im, tr, ti, al, adl, sites);
                ki++;
            }
        }

        fprintf(fp, "%d,%llu,%d,%.4f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%d\n",
                k, (unsigned long long)seed, N, l0,
                g_out[0], g_out[1], g_out[2], g_out[3], g_out[4], g_out[5], g_out[6], failed);
    }

    fclose(fp);
    free(Gq); free(Er); free(re); free(im); free(tr); free(ti);
    free(l); free(l2); free(al); free(adl); free(sites);
    return 0;
}
