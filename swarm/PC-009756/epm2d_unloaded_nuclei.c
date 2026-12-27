/*
 * epm2d_unloaded_nuclei.c - Strictly unloaded multi-site Eshelby-nucleus probe
 * on the exact initial stress fields of epm2d.c (NO pre-failure rearrangements).
 *
 * For each specimen (exact same init RNG & force balance as epm2d.c):
 *   1. Sort sites by ascending unloaded gap x_i = 1 - l_init[i].
 *   2. Level 1 (1D undisturbed Eshelby line): For each candidate trigger site i0
 *      at strain gamma0 = x[i0], propagate a deterministic single-seed event
 *      (l_new = 0, drop = 1) along its undisturbed x-row and y-column using E(0, dx)
 *      (sites with x_j < gamma0 treated as already relaxed / inert). Record the
 *      minimum gamma0 reaching 1D cascade size >= 2, 4, 8, and N/2.
 *   3. Level 2 (2D undisturbed Eshelby field): Same single-seed test on the
 *      undisturbed 2D field (sites with x_j < gamma0 treated as already relaxed
 *      to l_j = 0 with NO prior Eshelby kicks). Record the minimum gamma0 reaching
 *      2D cascade size >= 2, 4, 16, and N/2 (spanning band).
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

static int run_1d_seed(int N, const double *E1d, const double *line_gap, int pos0, double gam0, double *l1, int *al, double *adl) {
    for (int i = 0; i < N; i++) {
        if (i == pos0) l1[i] = 1.0;
        else if (line_gap[i] <= gam0) l1[i] = 0.0; /* already relaxed */
        else l1[i] = 1.0 - line_gap[i] + gam0;
    }
    int s = 0, it = 0;
    while (it < 400 && s < N / 2) {
        int na = 0;
        for (int i = 0; i < N; i++) {
            if (l1[i] >= 1.0) {
                al[na] = i; adl[na] = l1[i]; na++;
                l1[i] = 0.0;
            }
        }
        if (na == 0) break;
        s += na; it++;
        for (int a = 0; a < na; a++) {
            int p0 = al[a]; double dl = adl[a];
            for (int i = 0; i < N; i++) {
                if (i == p0) l1[i] += dl * (1.0 + E1d[0]);
                else l1[i] += dl * E1d[(i - p0) & (N - 1)];
            }
        }
    }
    return s;
}

static int run_2d_seed(int N, const double *Gq, const double *Er, const double *gap_init,
                       int idx0, double gam0, double *l2, double *re, double *im,
                       double *tr, double *ti, int *al, double *adl) {
    int NN = N * N;
    double invNN = 1.0 / NN;
    for (int i = 0; i < NN; i++) {
        if (i == idx0) l2[i] = 1.0;
        else if (gap_init[i] <= gam0) l2[i] = 0.0; /* already relaxed, no prior kick */
        else l2[i] = 1.0 - gap_init[i] + gam0;
    }
    int s = 0, it = 0;
    while (it < 500 && s < N / 2) {
        int na = 0;
        for (int i = 0; i < NN; i++) {
            if (l2[i] >= 1.0) {
                al[na] = i; adl[na] = l2[i]; na++;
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
                    double *lr = l2 + y * N;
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
            for (int i = 0; i < NN; i++) l2[i] += re[i];
        }
    }
    return s;
}

int main(int argc, char **argv) {
    if (argc < 7) {
        fprintf(stderr, "Usage: %s N l0 seed_start nsamples max_cand out_csv\n", argv[0]);
        return 1;
    }
    int N = atoi(argv[1]);
    double l0 = atof(argv[2]);
    uint64_t seed_start = strtoull(argv[3], NULL, 10);
    int nsamples = atoi(argv[4]);
    int max_cand = atoi(argv[5]);
    const char *out_csv = argv[6];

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
    double *E1d = malloc(N * sizeof(double));
    for (int x = 0; x < N; x++) E1d[x] = Er[x];

    double *gap = malloc(NN * sizeof(double));
    double *l2 = malloc(NN * sizeof(double));
    double *l1 = malloc(N * sizeof(double));
    double *line_g = malloc(N * sizeof(double));
    int *al = malloc(NN * sizeof(int));
    double *adl = malloc(NN * sizeof(double));
    site_t *sites = malloc(NN * sizeof(site_t));

    FILE *fp = fopen(out_csv, "w");
    fprintf(fp, "sample,seed,N,l0,x1,g1d_k2,g1d_k4,g1d_k8,g1d_span,g2d_k2,g2d_k4,g2d_k16,g2d_span\n");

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
        for (int i = 0; i < NN; i++) {
            gap[i] = 1.0 - re[i];
            sites[i].gap = gap[i];
            sites[i].idx = i;
        }
        qsort(sites, NN, sizeof(site_t), cmp_site);

        double g1d_k2 = -1, g1d_k4 = -1, g1d_k8 = -1, g1d_span = -1;
        double g2d_k2 = -1, g2d_k4 = -1, g2d_k16 = -1, g2d_span = -1;
        int lim = (max_cand < NN) ? max_cand : NN;

        /* 1D single-seed scan (fast: scan up to 2000 candidates) */
        int lim1 = (2000 < NN) ? 2000 : NN;
        for (int c = 0; c < lim1 && g1d_span < 0; c++) {
            int idx = sites[c].idx;
            double g0 = sites[c].gap;
            int x0 = idx % N, y0 = idx / N;
            for (int x = 0; x < N; x++) line_g[x] = gap[y0 * N + x];
            int sx = run_1d_seed(N, E1d, line_g, x0, g0, l1, al, adl);
            for (int y = 0; y < N; y++) line_g[y] = gap[y * N + x0];
            int sy = run_1d_seed(N, E1d, line_g, y0, g0, l1, al, adl);
            int sm = (sx > sy) ? sx : sy;
            if (g1d_k2 < 0 && sm >= 2) g1d_k2 = g0;
            if (g1d_k4 < 0 && sm >= 4) g1d_k4 = g0;
            if (g1d_k8 < 0 && sm >= 8) g1d_k8 = g0;
            if (g1d_span < 0 && sm >= N / 2) g1d_span = g0;
        }

        /* 2D single-seed undisturbed scan */
        for (int c = 0; c < lim && g2d_span < 0; c++) {
            int idx = sites[c].idx;
            double g0 = sites[c].gap;
            int s2 = run_2d_seed(N, Gq, Er, gap, idx, g0, l2, re, im, tr, ti, al, adl);
            if (g2d_k2 < 0 && s2 >= 2) g2d_k2 = g0;
            if (g2d_k4 < 0 && s2 >= 4) g2d_k4 = g0;
            if (g2d_k16 < 0 && s2 >= 16) g2d_k16 = g0;
            if (g2d_span < 0 && s2 >= N / 2) g2d_span = g0;
        }

        fprintf(fp, "%d,%llu,%d,%.4f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f\n",
                k, (unsigned long long)seed, N, l0, sites[0].gap,
                g1d_k2, g1d_k4, g1d_k8, g1d_span,
                g2d_k2, g2d_k4, g2d_k16, g2d_span);
    }

    fclose(fp);
    free(Gq); free(Er); free(re); free(im); free(tr); free(ti); free(E1d);
    free(gap); free(l2); free(l1); free(line_g); free(al); free(adl); free(sites);
    return 0;
}
