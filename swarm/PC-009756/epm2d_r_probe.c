/*
 * epm2d_r_probe.c - Direct measurement of the runaway shear-band nucleation probability
 * r(gamma) for a single triggering plastic event placed at the origin at strain gamma:
 *   1. r_1D(gamma): exact 1D line with E(0, y) propagator (captures non-contiguous skipping!)
 *   2. r_2D(gamma): exact 2D surviving undisturbed lattice with full Eshelby propagator
 *      (captures 2D off-line branching + skipping, isolating pre-failure history/scars!)
 * Uses the exact same continuum-wavevector Eshelby kernel as epm2d.c.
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
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * rng_d(r));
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
        if (i < j) { double t = re[i]; re[i] = re[j]; re[j] = t; t = im[i]; im[i] = im[j]; im[j] = t; }
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = 2.0 * M_PI / len * (inv ? 1.0 : -1.0);
        double wlr = cos(ang), wli = sin(ang);
        for (int i = 0; i < n; i += len) {
            double wr = 1.0, wi = 0.0;
            int half = len >> 1;
            for (int j = 0; j < half; j++) {
                double ur = re[i+j], ui = im[i+j];
                double vr = re[i+j+half]*wr - im[i+j+half]*wi;
                double vi = re[i+j+half]*wi + im[i+j+half]*wr;
                re[i+j] = ur+vr; im[i+j] = ui+vi;
                re[i+j+half] = ur-vr; im[i+j+half] = ui-vi;
                double nwr = wr*wlr - wi*wli;
                wi = wr*wli + wi*wlr; wr = nwr;
            }
        }
    }
    if (inv) { double invn = 1.0/n; for (int i=0;i<n;i++){re[i]*=invn;im[i]*=invn;} }
}
static void fft2d(double *re, double *im, int N, int inv, double *tr, double *ti) {
    for (int y=0;y<N;y++) fft1d(re+y*N, im+y*N, N, inv);
    for (int x=0;x<N;x++) {
        for (int y=0;y<N;y++) { tr[y]=re[y*N+x]; ti[y]=im[y*N+x]; }
        fft1d(tr, ti, N, inv);
        for (int y=0;y<N;y++) { re[y*N+x]=tr[y]; im[y*N+x]=ti[y]; }
    }
}

/* Sample from truncated normal N(0, sd^2) conditioned on X < upper */
static inline double trunc_gauss(rng_t *rng, double sd, double upper) {
    if (upper > 4.0 * sd) {
        double x;
        do { x = sd * rng_gauss(rng); } while (x >= upper);
        return x;
    }
    /* Rejection for moderately negative upper */
    double u = upper / sd;
    if (u > -2.0) {
        double x;
        do { x = rng_gauss(rng); } while (x >= u);
        return sd * x;
    }
    /* Far-tail exponential proposal */
    double alpha = -u;
    for (;;) {
        double z = alpha - log(1.0 - rng_d(rng)) / alpha;
        double acc = exp(-0.5 * (z - alpha) * (z - alpha));
        if (rng_d(rng) < acc) return -sd * z;
    }
}

int main(int argc, char **argv) {
    if (argc < 7) {
        fprintf(stderr, "Usage: %s N l0 init_bal g_lo g_hi n_grid n_trials out_csv\n", argv[0]);
        return 1;
    }
    int N = atoi(argv[1]);
    double l0 = atof(argv[2]);
    int init_bal = atoi(argv[3]);
    double g_lo = atof(argv[4]);
    double g_hi = atof(argv[5]);
    int n_grid = atoi(argv[6]);
    int n_trials = atoi(argv[7]);
    const char *out_csv = argv[8];

    int NN = N * N;
    double *Gq = malloc(NN * sizeof(double));
    double *Er = malloc(NN * sizeof(double));
    double *re = calloc(NN, sizeof(double));
    double *im = calloc(NN, sizeof(double));
    double *tr = malloc(N * sizeof(double));
    double *ti = malloc(N * sizeof(double));
    for (int iy=0;iy<N;iy++) {
        int ky = (iy <= N/2) ? iy : iy - N;
        double qy = 2.0 * M_PI * ky / N;
        for (int ix=0;ix<N;ix++) {
            int kx = (ix <= N/2) ? ix : ix - N;
            double qx = 2.0 * M_PI * kx / N;
            double q2 = qx*qx + qy*qy;
            double g = (q2 > 0) ? -4.0*qx*qx*qy*qy/(q2*q2) : 0.0;
            Gq[iy*N+ix] = g; re[iy*N+ix] = g;
        }
    }
    fft2d(re, im, N, 1, tr, ti);
    memcpy(Er, re, NN * sizeof(double));
    double *E1d = malloc(N * sizeof(double));
    for (int x=0;x<N;x++) E1d[x] = Er[x];

    double var_fac = (init_bal == 1) ? 0.452063 : (init_bal == 2 ? 0.31048 : 1.0);
    double sd = l0 * sqrt(var_fac);
    double lw = 0.02;
    double invNN = 1.0 / NN;

    double *l1 = malloc(N * sizeof(double));
    double *l2 = malloc(NN * sizeof(double));
    int *alist = malloc(NN * sizeof(int));
    double *adl = malloc(NN * sizeof(double));
    rng_t rng; rng_seed(&rng, 777777 + (uint64_t)(l0 * 1e6));

    FILE *fp = fopen(out_csv, "w");
    fprintf(fp, "N,l0,init_bal,gam,r_1d,r_2d_span,r_2d_big,mean_s_2d\n");

    for (int gi = 0; gi < n_grid; gi++) {
        double gam = g_lo + (g_hi - g_lo) * (n_grid > 1 ? (double)gi / (n_grid - 1) : 0.0);
        int hit1 = 0, hit2_span = 0, hit2_big = 0;
        double sum_s2 = 0.0;

        /* 1D trials (surviving sites conditioned on X > gam, i.e., l0_init < 1 - gam) */
        for (int t = 0; t < n_trials; t++) {
            for (int x = 0; x < N; x++) l1[x] = gam + trunc_gauss(&rng, sd, 1.0 - gam);
            l1[0] = 1.0;
            int s = 0, it = 0;
            while (it < 500) {
                int na = 0;
                for (int x = 0; x < N; x++) {
                    if (l1[x] >= 1.0) {
                        double lnew = lw * rng_gauss(&rng);
                        double dl = l1[x] - lnew;
                        alist[na] = x; adl[na] = dl; na++;
                        l1[x] = lnew;
                    }
                }
                if (na == 0) break;
                s += na; it++;
                for (int a = 0; a < na; a++) {
                    int x0 = alist[a]; double dl = adl[a];
                    for (int x = 0; x < N; x++) {
                        if (x == x0) { l1[x] += dl * (1.0 + E1d[0]); continue; }
                        l1[x] += dl * E1d[(x - x0) & (N - 1)];
                    }
                }
                if (s >= N / 2) { hit1++; break; }
            }
        }

        /* 2D trials (surviving sites conditioned on X > gam, ignoring spatial init correlation) */
        int n2 = n_trials;
        if (n2 > 200) n2 = 200;
        for (int t = 0; t < n2; t++) {
            for (int i = 0; i < NN; i++) l2[i] = gam + trunc_gauss(&rng, sd, 1.0 - gam);
            l2[0] = 1.0;
            int s = 0, it = 0;
            while (it < 2000) {
                int na = 0;
                for (int i = 0; i < NN; i++) {
                    if (l2[i] >= 1.0) {
                        double lnew = lw * rng_gauss(&rng);
                        double dl = l2[i] - lnew;
                        alist[na] = i; adl[na] = dl; na++;
                    }
                }
                if (na == 0) break;
                s += na; it++;
                if (na <= 4) {
                    for (int a = 0; a < na; a++) {
                        int idx = alist[a], x0 = idx % N, y0 = idx / N;
                        double dl = adl[a], off = dl * invNN;
                        for (int y = 0; y < N; y++) {
                            const double *Erow = Er + ((y - y0) & (N - 1)) * N;
                            double *lr = l2 + y * N;
                            for (int x = 0; x < N; x++) lr[x] += dl * Erow[(x - x0) & (N - 1)] - off;
                        }
                    }
                } else {
                    memset(re, 0, NN * sizeof(double)); memset(im, 0, NN * sizeof(double));
                    double sdl = 0.0;
                    for (int a = 0; a < na; a++) { re[alist[a]] += adl[a]; sdl += adl[a]; }
                    fft2d(re, im, N, 0, tr, ti);
                    for (int i = 0; i < NN; i++) { re[i] *= Gq[i]; im[i] *= Gq[i]; }
                    re[0] = -sdl; im[0] = 0.0;
                    fft2d(re, im, N, 1, tr, ti);
                    for (int i = 0; i < NN; i++) l2[i] += re[i];
                }
                if (s >= 2 * N) break;
            }
            if (s >= N / 2) hit2_span++;
            if (s >= 2 * N) hit2_big++;
            sum_s2 += s;
        }
        fprintf(fp, "%d,%.4f,%d,%.6f,%.5f,%.5f,%.5f,%.2f\n",
                N, l0, init_bal, gam, (double)hit1 / n_trials,
                (double)hit2_span / n2, (double)hit2_big / n2, sum_s2 / n2);
    }
    fclose(fp);
    printf("Wrote %s\n", out_csv);
    free(Gq); free(Er); free(re); free(im); free(tr); free(ti);
    free(E1d); free(l1); free(l2); free(alist); free(adl);
    return 0;
}
