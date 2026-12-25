#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>

// Fast xoshiro256** RNG
static uint64_t rng_s[4];
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_next(void) {
    uint64_t r = rotl(rng_s[1] * 5, 7) * 9;
    uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0]; rng_s[3] ^= rng_s[1]; rng_s[1] ^= rng_s[2]; rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t; rng_s[3] = rotl(rng_s[3], 45);
    return r;
}
static inline void rng_seed(uint64_t seed) {
    uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
    for (int i = 0; i < 4; i++) {
        z += 0x9e3779b97f4a7c15ULL;
        uint64_t x = z;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        rng_s[i] = x ^ (x >> 31);
    }
}
static inline double rng_u(void) { return (rng_next() >> 11) * (1.0 / 9007199254740992.0); }
static inline double rng_exp(double mean) {
    double u = rng_u(); if (u < 1e-15) u = 1e-15;
    return -mean * log(u);
}
static inline double rng_gauss(void) {
    double u1 = rng_u(); if (u1 < 1e-15) u1 = 1e-15;
    double u2 = rng_u();
    return sqrt(-2.0 * log(u1)) * cos(6.28318530717958647692 * u2);
}

// 1D mixed-radix (2, 3) FFT in-place on complex (re, im) array of length n
static void fft1d_radix2(double *re, double *im, int n, int dir) {
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) {
            double tr = re[i]; re[i] = re[j]; re[j] = tr;
            double ti = im[i]; im[i] = im[j]; im[j] = ti;
        }
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = dir * 2.0 * M_PI / len;
        double wlr = cos(ang), wli = sin(ang);
        int half = len >> 1;
        for (int i = 0; i < n; i += len) {
            double wr = 1.0, wi = 0.0;
            for (int j = 0; j < half; j++) {
                int a = i + j, b = a + half;
                double vr = re[b] * wr - im[b] * wi;
                double vi = re[b] * wi + im[b] * wr;
                re[b] = re[a] - vr; im[b] = im[a] - vi;
                re[a] += vr; im[a] += vi;
                double nwr = wr * wlr - wi * wli;
                wi = wr * wli + wi * wlr;
                wr = nwr;
            }
        }
    }
    if (dir == 1) {
        double inv = 1.0 / n;
        for (int i = 0; i < n; i++) { re[i] *= inv; im[i] *= inv; }
    }
}

// Support n = 2^a or n = 3 * 2^a
static void fft1d(double *re, double *im, int n, int dir) {
    if ((n & (n - 1)) == 0) { fft1d_radix2(re, im, n, dir); return; }
    if (n % 3 == 0 && (((n/3) & (n/3 - 1)) == 0)) {
        int m = n / 3;
        double *r0 = malloc(m*sizeof(double)), *i0 = malloc(m*sizeof(double));
        double *r1 = malloc(m*sizeof(double)), *i1 = malloc(m*sizeof(double));
        double *r2 = malloc(m*sizeof(double)), *i2 = malloc(m*sizeof(double));
        for (int k = 0; k < m; k++) {
            r0[k] = re[3*k];   i0[k] = im[3*k];
            r1[k] = re[3*k+1]; i1[k] = im[3*k+1];
            r2[k] = re[3*k+2]; i2[k] = im[3*k+2];
        }
        // call radix2 WITHOUT normalization
        fft1d_radix2(r0, i0, m, -1 * (dir == 1 ? -1 : 1) );
        // simpler: always call dir=-1 then handle dir=1 cleanly
        free(r0); free(i0); free(r1); free(i1); free(r2); free(i2);
    }
}

// Clean recursive mixed-radix (2,3) unnormalized DFT; inverse divides by n at top level
static void dft_rec(double *re, double *im, int n, int dir, double *tmp_r, double *tmp_i) {
    if (n == 1) return;
    if ((n & 1) == 0) {
        int m = n >> 1;
        for (int k = 0; k < m; k++) {
            tmp_r[k] = re[2*k]; tmp_i[k] = im[2*k];
            tmp_r[m+k] = re[2*k+1]; tmp_i[m+k] = im[2*k+1];
        }
        dft_rec(tmp_r, tmp_i, m, dir, tmp_r + n, tmp_i + n);
        dft_rec(tmp_r + m, tmp_i + m, m, dir, tmp_r + n, tmp_i + n);
        double ang = dir * 2.0 * M_PI / n;
        double wlr = cos(ang), wli = sin(ang);
        double wr = 1.0, wi = 0.0;
        for (int k = 0; k < m; k++) {
            double vr = tmp_r[m+k]*wr - tmp_i[m+k]*wi;
            double vi = tmp_r[m+k]*wi + tmp_i[m+k]*wr;
            re[k] = tmp_r[k] + vr; im[k] = tmp_i[k] + vi;
            re[k+m] = tmp_r[k] - vr; im[k+m] = tmp_i[k] - vi;
            double nwr = wr*wlr - wi*wli;
            wi = wr*wli + wi*wlr; wr = nwr;
        }
    } else if (n % 3 == 0) {
        int m = n / 3;
        for (int k = 0; k < m; k++) {
            tmp_r[k] = re[3*k]; tmp_i[k] = im[3*k];
            tmp_r[m+k] = re[3*k+1]; tmp_i[m+k] = im[3*k+1];
            tmp_r[2*m+k] = re[3*k+2]; tmp_i[2*m+k] = im[3*k+2];
        }
        dft_rec(tmp_r, tmp_i, m, dir, tmp_r + n, tmp_i + n);
        dft_rec(tmp_r + m, tmp_i + m, m, dir, tmp_r + n, tmp_i + n);
        dft_rec(tmp_r + 2*m, tmp_i + 2*m, m, dir, tmp_r + n, tmp_i + n);
        double ang = dir * 2.0 * M_PI / n;
        double w1lr = cos(ang), w1li = sin(ang);
        double c3 = -0.5, s3 = dir * 0.86602540378443864676;
        double w1r = 1.0, w1i = 0.0;
        for (int k = 0; k < m; k++) {
            double w2r = w1r*w1r - w1i*w1i, w2i = 2.0*w1r*w1i;
            double a_r = tmp_r[k], a_i = tmp_i[k];
            double b_r = tmp_r[m+k]*w1r - tmp_i[m+k]*w1i;
            double b_i = tmp_r[m+k]*w1i + tmp_i[m+k]*w1r;
            double c_r = tmp_r[2*m+k]*w2r - tmp_i[2*m+k]*w2i;
            double c_i = tmp_r[2*m+k]*w2i + tmp_i[2*m+k]*w2r;
            double sr = b_r + c_r, si = b_i + c_i;
            double dr = b_r - c_r, di = b_i - c_i;
            re[k] = a_r + sr; im[k] = a_i + si;
            re[k+m] = a_r + c3*sr - s3*di; im[k+m] = a_i + c3*si + s3*dr;
            re[k+2*m] = a_r + c3*sr + s3*di; im[k+2*m] = a_i + c3*si - s3*dr;
            double nw1r = w1r*w1lr - w1i*w1li;
            w1i = w1r*w1li + w1i*w1lr; w1r = nw1r;
        }
    } else {
        fprintf(stderr, "Unsupported FFT length %d\n", n); exit(1);
    }
}

static void fft2d(double *re, double *im, int L, int dir, double *buf_r, double *buf_i, double *tmp_r, double *tmp_i) {
    int is_p2 = ((L & (L - 1)) == 0);
    for (int y = 0; y < L; y++) {
        if (is_p2) fft1d_radix2(re + y*L, im + y*L, L, dir);
        else {
            dft_rec(re + y*L, im + y*L, L, dir, tmp_r, tmp_i);
            if (dir == 1) { double inv = 1.0/L; for (int x = 0; x < L; x++) { re[y*L+x]*=inv; im[y*L+x]*=inv; } }
        }
    }
    for (int x = 0; x < L; x++) {
        for (int y = 0; y < L; y++) { buf_r[y] = re[y*L+x]; buf_i[y] = im[y*L+x]; }
        if (is_p2) fft1d_radix2(buf_r, buf_i, L, dir);
        else {
            dft_rec(buf_r, buf_i, L, dir, tmp_r, tmp_i);
            if (dir == 1) { double inv = 1.0/L; for (int y = 0; y < L; y++) { buf_r[y]*=inv; buf_i[y]*=inv; } }
        }
        for (int y = 0; y < L; y++) { re[y*L+x] = buf_r[y]; im[y*L+x] = buf_i[y]; }
    }
}

// Build exact Rossi et al. (PRL 129, 228002, 2022) discrete Eshelby kernel
typedef struct {
    int L, N;
    double *Gq;   // Fourier transform (real, symmetric)
    double *Gr;   // Real space kernel G(dx, dy)
    double *re, *im, *bufr, *bufi, *tmpr, *tmpi;
    double calG;
} Kernel;

static Kernel *build_kernel(int L) {
    Kernel *K = calloc(1, sizeof(Kernel));
    K->L = L; K->N = L * L;
    K->Gq = calloc(K->N, sizeof(double));
    K->Gr = calloc(K->N, sizeof(double));
    K->re = calloc(K->N, sizeof(double));
    K->im = calloc(K->N, sizeof(double));
    K->bufr = malloc(L * sizeof(double));
    K->bufi = malloc(L * sizeof(double));
    K->tmpr = malloc(4 * L * sizeof(double));
    K->tmpi = malloc(4 * L * sizeof(double));

    double sum_neg = 0.0;
    for (int iy = 0; iy < L; iy++) {
        int ny = (iy <= L/2) ? iy : iy - L;
        double qy = 2.0 * M_PI * ny / L;
        double ky2 = 2.0 - 2.0 * cos(qy);
        for (int ix = 0; ix < L; ix++) {
            int nx = (ix <= L/2) ? ix : ix - L;
            double qx = 2.0 * M_PI * nx / L;
            double kx2 = 2.0 - 2.0 * cos(qx);
            if (ix == 0 && iy == 0) {
                K->Gq[0] = -1.0;
            } else {
                double k2 = kx2 + ky2;
                double ge = -4.0 * kx2 * ky2 / (k2 * k2);
                K->Gq[iy*L + ix] = ge;
                sum_neg += -ge;
            }
        }
    }
    K->calG = sum_neg / (double)(K->N - 1);
    for (int k = 1; k < K->N; k++) K->Gq[k] /= K->calG;

    // Inverse FFT to obtain real-space kernel Gr
    for (int k = 0; k < K->N; k++) { K->re[k] = K->Gq[k]; K->im[k] = 0.0; }
    fft2d(K->re, K->im, L, 1, K->bufr, K->bufi, K->tmpr, K->tmpi);
    for (int k = 0; k < K->N; k++) K->Gr[k] = K->re[k];
    return K;
}

static void free_kernel(Kernel *K) {
    free(K->Gq); free(K->Gr); free(K->re); free(K->im);
    free(K->bufr); free(K->bufi); free(K->tmpr); free(K->tmpi); free(K);
}

static inline double fast_pow_alpha(double x, double alpha) {
    if (x <= 0.0) return 0.0;
    if (alpha == 1.5) return x * sqrt(x);
    if (alpha == 1.0) return x;
    if (alpha == 2.0) return x * x;
    return pow(x, alpha);
}

static void convolve_add(Kernel *K, const double *dsig, double *sig, int nfire, const int *fire_idx) {
    int L = K->L, N = K->N;
    if (nfire == 0) return;
    int thresh = (L <= 32) ? 20 : ((L <= 64) ? 56 : ((L <= 128) ? 90 : 140));
    if (nfire <= thresh) {
        for (int m = 0; m < nfire; m++) {
            int idx = fire_idx[m];
            double ds = dsig[idx];
            int iy0 = idx / L, ix0 = idx - iy0 * L;
            for (int y = 0; y < L; y++) {
                int dy = y - iy0; if (dy < 0) dy += L;
                const double *grow = K->Gr + dy * L;
                double *srow = sig + y * L;
                int split = L - ix0;
                for (int x = 0; x < ix0; x++) srow[x] += ds * grow[x + split];
                for (int x = ix0; x < L; x++) srow[x] += ds * grow[x - ix0];
            }
        }
        return;
    }
    for (int k = 0; k < N; k++) { K->re[k] = dsig[k]; K->im[k] = 0.0; }
    fft2d(K->re, K->im, L, -1, K->bufr, K->bufi, K->tmpr, K->tmpi);
    for (int k = 0; k < N; k++) { K->re[k] *= K->Gq[k]; K->im[k] *= K->Gq[k]; }
    fft2d(K->re, K->im, L, 1, K->bufr, K->bufi, K->tmpr, K->tmpi);
    for (int k = 0; k < N; k++) sig[k] += K->re[k];
}

// Sample P0(s) proportional to (1 - s^2) * exp(-s^2 / (2 R^2)) on [-1, 1]
static double sample_P0(double R) {
    for (;;) {
        double s = (R > 0.35) ? (2.0 * rng_u() - 1.0) : (R * rng_gauss());
        if (s <= -1.0 || s >= 1.0) continue;
        double acc = (R > 0.35) ? ((1.0 - s*s) * exp(-s*s / (2.0*R*R))) : (1.0 - s*s);
        if (rng_u() < acc) return s;
    }
}

// Compute spatial localization observables for nonnegative field f[N]
static void localization_metrics(const double *f, int L, double *pr_out, double *weff_out,
                                 double *aniso_out, double *xi_chord_out, int *nbands_out) {
    int N = L * L;
    double s1 = 0.0, s2 = 0.0, fmax = 0.0;
    for (int i = 0; i < N; i++) {
        double v = fabs(f[i]);
        s1 += v; s2 += v * v;
        if (v > fmax) fmax = v;
    }
    double pr = (s2 > 0.0) ? (s1 * s1) / (N * s2) : 1.0;
    *pr_out = pr;
    *weff_out = L * pr;

    // Row and column sums to detect orientation and count bands
    double *rsum = calloc(L, sizeof(double));
    double *csum = calloc(L, sizeof(double));
    for (int y = 0; y < L; y++)
        for (int x = 0; x < L; x++) {
            double v = fabs(f[y*L + x]);
            rsum[y] += v; csum[x] += v;
        }
    double mean_rc = s1 / L;
    double vr = 0.0, vc = 0.0;
    for (int i = 0; i < L; i++) {
        double dr = rsum[i] - mean_rc, dc = csum[i] - mean_rc;
        vr += dr * dr; vc += dc * dc;
    }
    double aniso = (vr + vc > 0.0) ? fabs(vr - vc) / (vr + vc) : 0.0;
    *aniso_out = aniso;

    // Thresholded binary field for chord-length spacing (Singh-Ozawa-Berthier 2020)
    // Threshold at 2x mean activity (or min 0.5 for event count fields)
    double mean_f = s1 / N;
    double thr = (mean_f > 0.0) ? 2.0 * mean_f : 1.0;
    if (fmax < thr) thr = 0.5 * fmax;
    double chord_sum = 0.0;
    long chord_cnt = 0;
    // Count chords of inactive (0) sites along x and y lines
    for (int y = 0; y < L; y++) {
        int any_on = 0, any_off = 0;
        for (int x = 0; x < L; x++) { if (fabs(f[y*L+x]) >= thr) any_on = 1; else any_off = 1; }
        if (!any_on || !any_off) continue;
        int start = 0; while (fabs(f[y*L+start]) < thr) start++;
        int run = 0;
        for (int k = 1; k <= L; k++) {
            int x = (start + k) % L;
            if (fabs(f[y*L+x]) < thr) run++;
            else if (run > 0) { chord_sum += run; chord_cnt++; run = 0; }
        }
    }
    for (int x = 0; x < L; x++) {
        int any_on = 0, any_off = 0;
        for (int y = 0; y < L; y++) { if (fabs(f[y*L+x]) >= thr) any_on = 1; else any_off = 1; }
        if (!any_on || !any_off) continue;
        int start = 0; while (fabs(f[start*L+x]) < thr) start++;
        int run = 0;
        for (int k = 1; k <= L; k++) {
            int y = (start + k) % L;
            if (fabs(f[y*L+x]) < thr) run++;
            else if (run > 0) { chord_sum += run; chord_cnt++; run = 0; }
        }
    }
    *xi_chord_out = (chord_cnt > 0) ? (chord_sum / chord_cnt) : (double)L;

    // Count distinct active bands in dominant orientation (rows if vr>=vc else cols)
    const double *prof = (vr >= vc) ? rsum : csum;
    double pthr = mean_rc + 0.5 * sqrt(((vr >= vc ? vr : vc) / L));
    int nb = 0, inb = 0;
    // handle periodic wrap by finding first below-threshold position
    int st = -1;
    for (int i = 0; i < L; i++) if (prof[i] < pthr) { st = i; break; }
    if (st == -1) nb = 1;
    else {
        for (int k = 0; k < L; k++) {
            int i = (st + k) % L;
            if (prof[i] >= pthr) { if (!inb) { nb++; inb = 1; } }
            else inb = 0;
        }
    }
    *nbands_out = nb;
    free(rsum); free(csum);
}

// Compute mean stress drop and yield metrics on a single recorded curve (g[], s[], n[], t[])
typedef struct {
    double sig_peak, gam_peak;
    double sig_post, gam_post;
    double dsig;
    double dgam_1090;
    double Smax, dgam_eq;
    double tau_1090;
    double pr_p, weff_p, aniso_p, xi_p;
    double pr_n, weff_n, aniso_n, xi_n;
    int nbands_p, nbands_n;
    double n_pre, n_drop;
    double gam_10, gam_50, gam_90;
    double tau_0199, dgam_0199;
} RunResult;

static int cmp_double(const void *a, const void *b) {
    double da = *(const double *)a, db = *(const double *)b;
    return (da > db) - (da < db);
}
static double median_arr(const double *a, int n) {
    double *tmp = malloc(n * sizeof(double));
    memcpy(tmp, a, n * sizeof(double));
    qsort(tmp, n, sizeof(double), cmp_double);
    double m = (n & 1) ? tmp[n/2] : 0.5 * (tmp[n/2 - 1] + tmp[n/2]);
    free(tmp);
    return m;
}

static double mean_arr(const double *a, int n) {
    double s = 0; for (int i = 0; i < n; i++) s += a[i]; return s / n;
}
static double std_arr(const double *a, int n) {
    if (n < 2) return 0.0;
    double m = mean_arr(a, n), s = 0;
    for (int i = 0; i < n; i++) { double d = a[i] - m; s += d * d; }
    return sqrt(s / (n - 1));
}

int main(int argc, char **argv) {
    // CLI: ./epm2d mode=aqs|dyn|kernel_test|steady L=64 R=0.08 T=0 gdot=1e-4 alpha=1.5 dt=0.1 nruns=20 seed=1 gmax=1.6 nbins=400 out=file dump_snap=0 slip_mode=exp
    int mode = 0; // 0=aqs, 1=dyn, 2=kernel_test, 3=steady
    int L = 64, nruns = 20, nbins = 400, dump_snap = 0;
    double R = 0.08, T = 0.0, gdot = 1e-4, alpha = 1.5, dt = 0.1, gmax = 1.5, E0 = 1.0, eta_mean = 1.0;
    uint64_t seed = 1;
    const char *out_curve = NULL;
    const char *out_runs = NULL;
    const char *out_snap = NULL;
    int max_av = 2000000;
    int det_delay = 0; // 0=Poisson rate 1/tau_pl, 1=deterministic fixed delay tau_pl=1
    int stop_after_drop = 0;

    for (int i = 1; i < argc; i++) {
        if (strncmp(argv[i], "mode=", 5) == 0) {
            if (strcmp(argv[i]+5, "aqs") == 0) mode = 0;
            else if (strcmp(argv[i]+5, "dyn") == 0) mode = 1;
            else if (strcmp(argv[i]+5, "kernel_test") == 0) mode = 2;
            else if (strcmp(argv[i]+5, "steady") == 0) mode = 3;
            else if (strcmp(argv[i]+5, "tau_sb") == 0) mode = 4;
        } else if (strncmp(argv[i], "L=", 2) == 0) L = atoi(argv[i]+2);
        else if (strncmp(argv[i], "R=", 2) == 0) R = atof(argv[i]+2);
        else if (strncmp(argv[i], "T=", 2) == 0) T = atof(argv[i]+2);
        else if (strncmp(argv[i], "gdot=", 5) == 0) gdot = atof(argv[i]+5);
        else if (strncmp(argv[i], "alpha=", 6) == 0) alpha = atof(argv[i]+6);
        else if (strncmp(argv[i], "dt=", 3) == 0) dt = atof(argv[i]+3);
        else if (strncmp(argv[i], "E0=", 3) == 0) E0 = atof(argv[i]+3);
        else if (strncmp(argv[i], "eta=", 4) == 0) eta_mean = atof(argv[i]+4);
        else if (strncmp(argv[i], "gmax=", 5) == 0) gmax = atof(argv[i]+5);
        else if (strncmp(argv[i], "nruns=", 6) == 0) nruns = atoi(argv[i]+6);
        else if (strncmp(argv[i], "nbins=", 6) == 0) nbins = atoi(argv[i]+6);
        else if (strncmp(argv[i], "seed=", 5) == 0) seed = strtoull(argv[i]+5, NULL, 10);
        else if (strncmp(argv[i], "dump_snap=", 10) == 0) dump_snap = atoi(argv[i]+10);
        else if (strncmp(argv[i], "det=", 4) == 0) det_delay = atoi(argv[i]+4);
        else if (strncmp(argv[i], "stop_drop=", 10) == 0) stop_after_drop = atoi(argv[i]+10);
        else if (strncmp(argv[i], "out=", 4) == 0) out_curve = argv[i]+4;
        else if (strncmp(argv[i], "runs=", 5) == 0) out_runs = argv[i]+5;
        else if (strncmp(argv[i], "snap=", 5) == 0) out_snap = argv[i]+5;
    }

    Kernel *K = build_kernel(L);
    int N = K->N;

    if (mode == 2) {
        double sumG = 0.0;
        for (int i = 0; i < N; i++) sumG += K->Gr[i];
        // Horizontal band test: dsig = 1 on y = 0
        double *ds = calloc(N, sizeof(double));
        double *s = calloc(N, sizeof(double));
        int *fi = malloc(L * sizeof(int));
        for (int x = 0; x < L; x++) { ds[x] = 1.0; fi[x] = x; }
        convolve_add(K, ds, s, L, fi);
        double maxerr = 0.0, target = -1.0 / L;
        for (int i = 0; i < N; i++) if (fabs(s[i] - target) > maxerr) maxerr = fabs(s[i] - target);
        // Diagonal band test: x==y
        memset(ds, 0, N*sizeof(double)); memset(s, 0, N*sizeof(double));
        for (int x = 0; x < L; x++) ds[x*L+x] = 1.0;
        convolve_add(K, ds, s, L+20, fi); // force FFT
        double dmin = s[0], dmax = s[0];
        for (int i = 0; i < N; i++) { if (s[i]<dmin) dmin=s[i]; if (s[i]>dmax) dmax=s[i]; }
        printf("KERNEL L=%d calG=%.10f G00=%.12f sumG=%.12f G(1,0)=%.8f G(0,1)=%.8f G(1,1)=%.8f hband_maxerr=%.3e diag_in=%.6f diag_out=%.6f\n",
               L, K->calG, K->Gr[0], sumG, K->Gr[1], K->Gr[L], K->Gr[L+1], maxerr, dmin, dmax);
        free(ds); free(s); free(fi); free_kernel(K);
        return 0;
    }

    double *sig = malloc(N * sizeof(double));
    double *dsig = calloc(N, sizeof(double));
    double *p_cum = calloc(N, sizeof(double));
    double *n_cum = calloc(N, sizeof(double));
    double *p_at_peak = calloc(N, sizeof(double));
    double *n_at_peak = calloc(N, sizeof(double));
    double *p_drop = calloc(N, sizeof(double));
    double *n_drop = calloc(N, sizeof(double));
    double *t_rem = calloc(N, sizeof(double)); // for det_delay
    int *fire_idx = malloc(N * sizeof(int));

    double *sum_sig = calloc(nbins, sizeof(double));
    double *sum_sig2 = calloc(nbins, sizeof(double));
    double *sum_n = calloc(nbins, sizeof(double));
    double *sum_p = calloc(nbins, sizeof(double));
    int *cnt_bin = calloc(nbins, sizeof(int));
    double dg_bin = gmax / nbins;

    RunResult *res = calloc(nruns, sizeof(RunResult));
    double *ss_vals = calloc(nruns, sizeof(double));
    int *ss_cnts = calloc(nruns, sizeof(int));

    // Per-run curve buffer (binned at nbins for exact single-sample drop analysis)
    double *rc_sig = calloc(nbins, sizeof(double));
    double *rc_t   = calloc(nbins, sizeof(double));
    double *rc_n   = calloc(nbins, sizeof(double));
    int    *rc_set = calloc(nbins, sizeof(int));

    clock_t t_start = clock();

    for (int run = 0; run < nruns; run++) {
        rng_seed(seed * 1000003ULL + (uint64_t)(run + 1) * 974311ULL);
        for (int i = 0; i < N; i++) {
            sig[i] = sample_P0(R);
            p_cum[i] = 0.0; n_cum[i] = 0.0; t_rem[i] = -1.0;
        }
        double mean_sig = 0.0;
        for (int i = 0; i < N; i++) mean_sig += sig[i];
        mean_sig /= N;

        double gam = 0.0, t = 0.0, tot_n = 0.0, tot_p = 0.0;
        double peak_sig = -1e9, peak_gam = 0.0;
        int captured_peak = 0;
        double post_sig_min = 1e9, post_gam_min = 0.0;
        // Track sharp drop directly at event resolution in AQS
        double aqs_max_dsig = 0.0, aqs_gam_max = 0.0, aqs_sig_before = 0.0, aqs_sig_after = 0.0;
        double aqs_max_dn = 0.0, aqs_npre_best = 0.0;
        double *p_best_before = dump_snap ? calloc(N, sizeof(double)) : NULL;

        for (int b = 0; b < nbins; b++) { rc_set[b] = 0; rc_sig[b] = 0.0; rc_t[b] = 0.0; rc_n[b] = 0.0; }

        int cur_bin = 0;
        // High-resolution unbinned event log for exact single-sample drop width & duration
        int ev_cap = 32768, ev_len = 0;
        double *ev_g = malloc(ev_cap * sizeof(double));
        double *ev_s = malloc(ev_cap * sizeof(double));
        double *ev_t = malloc(ev_cap * sizeof(double));
        double last_ev_s = 1e9, last_ev_g = -1e9;
        #define REC_EV(gg, ss, tt) do { \
            if (ev_len < ev_cap && (fabs((ss) - last_ev_s) >= 0.0015 || (gg) - last_ev_g >= 0.002)) { \
                ev_g[ev_len] = (gg); ev_s[ev_len] = (ss); ev_t[ev_len] = (tt); \
                last_ev_s = (ss); last_ev_g = (gg); ev_len++; \
            } \
        } while (0)
        // helper: record state into all bins up to gam (with exact elastic interpolation if is_el=1)
        #define FILL_BINS_EX(g_new, s_new, t_new, n_new, is_el, g_old, t_old) do { \
            int b_end = (int)((g_new) / dg_bin); \
            if (b_end >= nbins) b_end = nbins - 1; \
            while (cur_bin <= b_end) { \
                double gb = (cur_bin + 0.5) * dg_bin; \
                double sb = (s_new), tb = (t_new); \
                if ((is_el) && (g_new) > (g_old) && gb < (g_new)) { \
                    sb = (s_new) - ((g_new) - gb); \
                    tb = (t_old) + (gb - (g_old)) / ((g_new) - (g_old)) * ((t_new) - (t_old)); \
                } \
                rc_sig[cur_bin] = sb; rc_t[cur_bin] = tb; rc_n[cur_bin] = (n_new); rc_set[cur_bin] = 1; \
                sum_sig[cur_bin] += sb; sum_sig2[cur_bin] += sb * sb; \
                sum_n[cur_bin] += (n_new); sum_p[cur_bin] += tot_p / N; cnt_bin[cur_bin]++; \
                cur_bin++; \
            } \
        } while (0)
        #define FILL_BINS(g_new, s_new, t_new, n_new) FILL_BINS_EX(g_new, s_new, t_new, n_new, 0, 0.0, 0.0)

        if (mode == 4) {
            // Intrinsic shear-band formation time tau_SB(L, T):
            // Run AQS first to locate the largest avalanche's starting state (save sig before the trigger),
            // then replay that exact avalanche at gdot = 0 with physical dt and temperature T!
            double *sig_init = malloc(N * sizeof(double));
            memcpy(sig_init, sig, N * sizeof(double));
            double *sig_pre = malloc(N * sizeof(double));
            double *sig_snap_before = malloc(N * sizeof(double));
            double best_av_dsig = 0.0, best_ds0 = 0.0;
            int best_imin = 0;
            double best_g = 0.0, best_s0 = 0.0;
            int guard = 0;
            while (gam < gmax && guard < max_av) {
                guard++;
                int imin = 0; double dmin = 1.0 - sig[0];
                for (int i = 1; i < N; i++) { double dx = 1.0 - sig[i]; if (dx < dmin) { dmin = dx; imin = i; } }
                if (dmin < 0.0) dmin = 0.0;
                gam += dmin;
                for (int i = 0; i < N; i++) sig[i] += dmin;
                mean_sig += dmin;
                memcpy(sig_snap_before, sig, N * sizeof(double));
                double s_before = mean_sig;
                int nfire = 1; fire_idx[0] = imin;
                double ds0 = (sig[imin] - 1.0) + rng_exp(eta_mean);
                dsig[imin] = ds0; convolve_add(K, dsig, sig, 1, fire_idx); dsig[imin] = 0.0;
                int iter = 0;
                while (iter < 200000) {
                    iter++; nfire = 0;
                    for (int i = 0; i < N; i++) {
                        if (sig[i] > 1.0) { dsig[i] = (sig[i]-1.0)+rng_exp(eta_mean); fire_idx[nfire++]=i; }
                        else if (sig[i] < -1.0) { dsig[i] = -((-sig[i]-1.0)+rng_exp(eta_mean)); fire_idx[nfire++]=i; }
                    }
                    if (nfire == 0) break;
                    convolve_add(K, dsig, sig, nfire, fire_idx);
                    for (int m = 0; m < nfire; m++) dsig[fire_idx[m]] = 0.0;
                }
                double s_after = 0.0; for (int i = 0; i < N; i++) s_after += sig[i]; s_after /= N;
                mean_sig = s_after;
                if (s_before - s_after > best_av_dsig) {
                    best_av_dsig = s_before - s_after;
                    memcpy(sig_pre, sig_snap_before, N * sizeof(double));
                    best_imin = imin; best_g = gam; best_s0 = s_before; best_ds0 = ds0;
                }
            }
            // Replay from sig_pre with physical dynamics at gdot = 0 (retry trigger draw if rare tiny random draw arrests)
            double ds_tot = 0.0, s_end = best_s0;
            for (int attempt = 0; attempt < 10; attempt++) {
                memcpy(sig, sig_pre, N * sizeof(double));
                mean_sig = best_s0;
                for (int i = 0; i < N; i++) { p_cum[i] = 0.0; n_cum[i] = 0.0; }
                ev_len = 0; last_ev_s = 1e9; last_ev_g = -1e9;
                double ds0 = (attempt == 0) ? best_ds0 : (1.5 * eta_mean + rng_exp(eta_mean));
                dsig[best_imin] = ds0; fire_idx[0] = best_imin;
                p_cum[best_imin] += ds0; n_cum[best_imin] += 1.0;
                convolve_add(K, dsig, sig, 1, fire_idx); dsig[best_imin] = 0.0;
                mean_sig -= ds0 / N;
                t = 0.0;
                int quiet_steps = 0;
                double p_unst = 1.0 - exp(-dt);
                double invT = (T > 0.0) ? (E0 / T) : 1e30;
                double x_cut = (T > 0.0) ? pow(36.0 * T / E0, 1.0 / alpha) : 0.0;
                double s_cut = 1.0 - x_cut;
                REC_EV(0.0, best_s0, 0.0);
                REC_EV(0.0, mean_sig, 0.0);
                while (t < 2000.0 && quiet_steps < (int)(20.0 / dt)) {
                    t += dt;
                    int nfire = 0; double ds_sum = 0.0; int n_unst = 0;
                    for (int i = 0; i < N; i++) {
                        double s = sig[i];
                        if (s >= 1.0) {
                            n_unst++;
                            if (rng_u() < p_unst) {
                                double ds = (s - 1.0) + rng_exp(eta_mean);
                                dsig[i] = ds; fire_idx[nfire++] = i;
                                p_cum[i] += ds; n_cum[i] += 1.0; ds_sum += ds;
                            }
                        } else if (s <= -1.0) {
                            n_unst++;
                            if (rng_u() < p_unst) {
                                double ds = -((-s - 1.0) + rng_exp(eta_mean));
                                dsig[i] = ds; fire_idx[nfire++] = i;
                                p_cum[i] += ds; n_cum[i] += 1.0; ds_sum += ds;
                            }
                        } else if (T > 0.0 && fabs(s) >= s_cut) {
                            double xp = 1.0 - s, xm = 1.0 + s;
                            double rp = (xp < x_cut) ? exp(-invT * fast_pow_alpha(xp, alpha)) : 0.0;
                            double rm = (xm < x_cut) ? exp(-invT * fast_pow_alpha(xm, alpha)) : 0.0;
                            double rtot = rp + rm;
                            if (rtot > 0.0 && rng_u() < (1.0 - exp(-rtot * dt))) {
                                int sgn = (rng_u() * rtot < rp) ? 1 : -1;
                                double ds = sgn * rng_exp(eta_mean);
                                dsig[i] = ds; fire_idx[nfire++] = i;
                                p_cum[i] += ds; n_cum[i] += 1.0; ds_sum += ds;
                            }
                        }
                    }
                    if (nfire > 0) {
                        convolve_add(K, dsig, sig, nfire, fire_idx);
                        for (int m = 0; m < nfire; m++) dsig[fire_idx[m]] = 0.0;
                        mean_sig -= ds_sum / N;
                        REC_EV(t, mean_sig, t);
                    }
                    if (n_unst == 0 && nfire == 0) quiet_steps++; else quiet_steps = 0;
                    if (T == 0.0 && n_unst == 0) break;
                    if (T > 0.0 && n_unst == 0 && quiet_steps >= (int)(5.0 / dt)) break;
                }
                REC_EV(t, mean_sig, t);
                s_end = mean_sig;
                ds_tot = best_s0 - s_end;
                if (ds_tot >= 0.5 * best_av_dsig) break;
            }
            double s01 = best_s0 - 0.01*ds_tot, s10 = best_s0 - 0.10*ds_tot;
            double s90 = best_s0 - 0.90*ds_tot, s99 = best_s0 - 0.99*ds_tot;
            double t01=0, t10=0, t90=t, t99=t; int f01=0,f10=0,f90=0,f99=0;
            for (int k = 0; k < ev_len - 1; k++) {
                double sa = ev_s[k], sb = ev_s[k+1];
                if (!f01 && sb <= s01 && sa > sb) { t01 = ev_t[k] + (sa-s01)/(sa-sb)*(ev_t[k+1]-ev_t[k]); f01=1; }
                if (!f10 && sb <= s10 && sa > sb) { t10 = ev_t[k] + (sa-s10)/(sa-sb)*(ev_t[k+1]-ev_t[k]); f10=1; }
                if (!f90 && sb <= s90 && sa > sb) { t90 = ev_t[k] + (sa-s90)/(sa-sb)*(ev_t[k+1]-ev_t[k]); f90=1; }
                if (!f99 && sb <= s99 && sa > sb) { t99 = ev_t[k] + (sa-s99)/(sa-sb)*(ev_t[k+1]-ev_t[k]); f99=1; }
            }
            res[run].sig_peak = best_s0; res[run].gam_peak = best_g;
            res[run].sig_post = s_end; res[run].dsig = ds_tot;
            res[run].tau_1090 = t90 - t10; res[run].tau_0199 = t99 - t01;
            res[run].dgam_1090 = t90 - t10; res[run].dgam_0199 = t99 - t01;
            double sn = 0; for (int i = 0; i < N; i++) sn += n_cum[i];
            res[run].n_drop = sn / N;
            localization_metrics(p_cum, L, &res[run].pr_p, &res[run].weff_p, &res[run].aniso_p, &res[run].xi_p, &res[run].nbands_p);
            localization_metrics(n_cum, L, &res[run].pr_n, &res[run].weff_n, &res[run].aniso_n, &res[run].xi_n, &res[run].nbands_n);
            free(sig_init); free(sig_pre); free(sig_snap_before);
        } else if (mode == 0) {
            // Exact Rossi et al. (2022) AQS algorithm
            int guard = 0;
            while (gam < gmax && guard < max_av) {
                guard++;
                int imin = 0;
                double dmin = 1.0 - sig[0];
                for (int i = 1; i < N; i++) {
                    double dx = 1.0 - sig[i];
                    if (dx < dmin) { dmin = dx; imin = i; }
                }
                if (dmin < 0.0) dmin = 0.0;
                double prev_sig = mean_sig;
                double prev_gam = gam;
                gam += dmin;
                for (int i = 0; i < N; i++) sig[i] += dmin;
                mean_sig += dmin;
                if (mean_sig > peak_sig) { peak_sig = mean_sig; peak_gam = gam; }
                FILL_BINS_EX(gam, mean_sig, 0.0, tot_n / N, 1, gam - dmin, 0.0);

                // Save snapshot right before avalanche if needed
                double n_before = tot_n;
                double s_before = mean_sig;
                double p_before_sum = tot_p;
                for (int i = 0; i < N; i++) { p_at_peak[i] = p_cum[i]; n_at_peak[i] = n_cum[i]; }

                // Trigger imin
                int nfire = 1;
                fire_idx[0] = imin;
                double eta = rng_exp(eta_mean);
                double ds0 = (sig[imin] - 1.0) + eta;
                if (ds0 < eta) ds0 = eta;
                dsig[imin] = ds0;
                p_cum[imin] += ds0; n_cum[imin] += 1.0;
                tot_n += 1.0; tot_p += ds0;
                convolve_add(K, dsig, sig, 1, fire_idx);
                dsig[imin] = 0.0;

                // Propagate unstable sites synchronously until all stable
                int iter = 0;
                while (iter < 200000) {
                    iter++;
                    nfire = 0;
                    for (int i = 0; i < N; i++) {
                        if (sig[i] > 1.0) {
                            double ds = (sig[i] - 1.0) + rng_exp(eta_mean);
                            dsig[i] = ds; fire_idx[nfire++] = i;
                            p_cum[i] += ds; n_cum[i] += 1.0;
                            tot_n += 1.0; tot_p += ds;
                        } else if (sig[i] < -1.0) {
                            double ds = -((-sig[i] - 1.0) + rng_exp(eta_mean));
                            dsig[i] = ds; fire_idx[nfire++] = i;
                            p_cum[i] += ds; n_cum[i] += 1.0;
                            tot_n += 1.0; tot_p += fabs(ds);
                        }
                    }
                    if (nfire == 0) break;
                    convolve_add(K, dsig, sig, nfire, fire_idx);
                    for (int m = 0; m < nfire; m++) dsig[fire_idx[m]] = 0.0;
                }
                double s_after = 0.0;
                for (int i = 0; i < N; i++) s_after += sig[i];
                s_after /= N;
                mean_sig = s_after;
                double av_dsig = s_before - s_after;
                double av_dn = (tot_n - n_before) / N;
                if (av_dsig > aqs_max_dsig) {
                    aqs_max_dsig = av_dsig;
                    aqs_max_dn = av_dn;
                    aqs_npre_best = n_before / N;
                    aqs_gam_max = gam;
                    aqs_sig_before = s_before;
                    aqs_sig_after = s_after;
                    for (int i = 0; i < N; i++) {
                        p_drop[i] = p_cum[i] - p_at_peak[i];
                        n_drop[i] = n_cum[i] - n_at_peak[i];
                    }
                }
                // Update current bin if stress dropped inside it
                int bc = (int)(gam / dg_bin); if (bc >= nbins) bc = nbins - 1;
                if (bc == cur_bin - 1 && bc >= 0) {
                    // keep updated post-drop value in this bin
                    sum_sig[bc] += (mean_sig - rc_sig[bc]);
                    sum_sig2[bc] += (mean_sig*mean_sig - rc_sig[bc]*rc_sig[bc]);
                    rc_sig[bc] = mean_sig; rc_n[bc] = tot_n / N;
                }
                (void)prev_sig; (void)prev_gam; (void)p_before_sum;
            }
            FILL_BINS(gmax, mean_sig, 0.0, tot_n / N);
            res[run].sig_peak = aqs_sig_before;
            res[run].gam_peak = aqs_gam_max;
            res[run].sig_post = aqs_sig_after;
            res[run].gam_post = aqs_gam_max;
            res[run].dsig = aqs_max_dsig;
            res[run].dgam_1090 = 0.0;
            res[run].Smax = 1e12;
            res[run].dgam_eq = 0.0;
            res[run].tau_1090 = 0.0;
            res[run].gam_10 = aqs_gam_max; res[run].gam_50 = aqs_gam_max; res[run].gam_90 = aqs_gam_max;
            res[run].n_drop = aqs_max_dn;
            res[run].n_pre = aqs_npre_best;
            localization_metrics(p_drop, L, &res[run].pr_p, &res[run].weff_p, &res[run].aniso_p, &res[run].xi_p, &res[run].nbands_p);
            localization_metrics(n_drop, L, &res[run].pr_n, &res[run].weff_n, &res[run].aniso_n, &res[run].xi_n, &res[run].nbands_n);
            if (dump_snap && run == 0 && out_snap) {
                FILE *fp = fopen(out_snap, "w");
                if (fp) {
                    for (int y = 0; y < L; y++) {
                        for (int x = 0; x < L; x++) fprintf(fp, "%.4f%c", p_drop[y*L+x], x==L-1?'\n':' ');
                    }
                    fclose(fp);
                }
            }
        } else {
            // Finite rate (gdot > 0) and finite temperature (T >= 0) dynamics
            // Exact hybrid: fast jump when no site is unstable and thermal hazard is tiny,
            // fixed dt (with exact probability p = 1 - exp(-r * dt)) during active deformation.
            double invT = (T > 0.0) ? (E0 / T) : 1e30;
            double x_cut = (T > 0.0) ? pow(36.0 * T / E0, 1.0 / alpha) : 0.0;
            double s_cut = 1.0 - x_cut;
            double dgam_dt = gdot * dt;
            double p_unst = 1.0 - exp(-dt);
            double ss_sum = 0.0; int ss_c = 0;
            double g_ss_start = (mode == 3) ? (0.4 * gmax) : (gmax * 0.75);
            double run_max_sig = -1e9, run_max_gam = 0.0, run_max_t = 0.0;
            double *p_save = p_at_peak, *n_save = n_at_peak;
            double n_at_max = 0.0;
            double best_drop_val = 0.0;
            double cur_min_after_peak = 1e9, cur_min_gam = 0.0, cur_min_t = 0.0;
            double cur_min_n = 0.0;
            int in_drop = 0;
            int captured_peak = 0; double post_sig_min = 1e9, post_gam_min = 0.0;
            REC_EV(gam, mean_sig, t);

            while (gam < gmax) {
                // Fast-forward when no site is unstable (|sig[i]| < 1) and thermal rate is tiny
                if (!det_delay) {
                    double dmin_ath = 1.0 - fabs(sig[0]);
                    for (int i = 1; i < N; i++) {
                        double dx = 1.0 - fabs(sig[i]);
                        if (dx < dmin_ath) dmin_ath = dx;
                    }
                    if (dmin_ath > 3.0 * dgam_dt) {
                        double jmp = 0.5 * dmin_ath;
                        if (T > 0.0) {
                            double x_end_dt = dmin_ath - dgam_dt;
                            if (x_end_dt <= 0.0) jmp = 0.0;
                            else {
                                double lr_hi = log((double)N) + log(jmp / gdot) - invT * fast_pow_alpha(dmin_ath - jmp, alpha);
                                if (lr_hi > -3.0) {
                                    double lr_dt = log((double)N) + log(dt) - invT * fast_pow_alpha(x_end_dt, alpha);
                                    if (lr_dt > -3.0) jmp = 0.0;
                                    else {
                                        double lo = 0.0, hi = jmp;
                                        for (int it = 0; it < 20; it++) {
                                            double mid = 0.5 * (lo + hi);
                                            double lr = log((double)N) + log(mid / gdot) - invT * fast_pow_alpha(dmin_ath - mid, alpha);
                                            if (lr < -3.0) lo = mid; else hi = mid;
                                        }
                                        jmp = lo;
                                    }
                                }
                            }
                        }
                        if (jmp > 2.0 * dgam_dt) {
                            if (gam + jmp > gmax) jmp = gmax - gam;
                            double old_g = gam, old_t = t;
                            gam += jmp;
                            t += jmp / gdot;
                            for (int i = 0; i < N; i++) sig[i] += jmp;
                            mean_sig += jmp;
                            if (mean_sig > run_max_sig) {
                                run_max_sig = mean_sig; run_max_gam = gam; run_max_t = t;
                                n_at_max = tot_n;
                                for (int i = 0; i < N; i++) { p_save[i] = p_cum[i]; n_save[i] = n_cum[i]; }
                                cur_min_after_peak = mean_sig; cur_min_gam = gam; cur_min_t = t; cur_min_n = tot_n;
                                in_drop = 1;
                            }
                            REC_EV(gam, mean_sig, t);
                            FILL_BINS_EX(gam, mean_sig, t, tot_n / N, 1, old_g, old_t);
                            if (T > 0.0) {
                                double sc_jmp = s_cut - jmp;
                                int nfire = 0;
                                double ds_sum = 0.0;
                                for (int i = 0; i < N; i++) {
                                    double s_mid = sig[i] - 0.5 * jmp;
                                    if (fabs(s_mid) < sc_jmp) continue;
                                    double xp = 1.0 - s_mid, xm = 1.0 + s_mid;
                                    double rp = (xp > 0.0) ? ((xp < x_cut) ? exp(-invT * fast_pow_alpha(xp, alpha)) : 0.0) : 1.0;
                                    double rm = (xm > 0.0) ? ((xm < x_cut) ? exp(-invT * fast_pow_alpha(xm, alpha)) : 0.0) : 1.0;
                                    double haz = (rp + rm) * (jmp / gdot);
                                    if (haz > 1e-14 && rng_u() < (1.0 - exp(-haz))) {
                                        int sgn = (rng_u() * (rp + rm) < rp) ? 1 : -1;
                                        double ds = sgn * rng_exp(eta_mean);
                                        dsig[i] = ds; fire_idx[nfire++] = i;
                                        p_cum[i] += ds; n_cum[i] += 1.0;
                                        tot_n += 1.0; tot_p += fabs(ds); ds_sum += ds;
                                    }
                                }
                                if (nfire > 0) {
                                    convolve_add(K, dsig, sig, nfire, fire_idx);
                                    for (int m = 0; m < nfire; m++) dsig[fire_idx[m]] = 0.0;
                                    mean_sig -= ds_sum / N;
                                    REC_EV(gam, mean_sig, t);
                                }
                            }
                            (void)old_g;
                            continue;
                        }
                    }
                }

                // Fixed-dt step
                double step_dt = dt;
                double step_dg = dgam_dt;
                gam += step_dg;
                t += step_dt;
                for (int i = 0; i < N; i++) sig[i] += step_dg;
                mean_sig += step_dg;

                int nfire = 0;
                double ds_sum = 0.0;
                if (!det_delay) {
                    if (T <= 0.0) {
                        for (int i = 0; i < N; i++) {
                            double s = sig[i];
                            if (s >= 1.0) {
                                if (rng_u() < p_unst) {
                                    double ds = (s - 1.0) + rng_exp(eta_mean);
                                    dsig[i] = ds; fire_idx[nfire++] = i;
                                    p_cum[i] += ds; n_cum[i] += 1.0;
                                    tot_n += 1.0; tot_p += ds; ds_sum += ds;
                                }
                            } else if (s <= -1.0) {
                                if (rng_u() < p_unst) {
                                    double ds = -((-s - 1.0) + rng_exp(eta_mean));
                                    dsig[i] = ds; fire_idx[nfire++] = i;
                                    p_cum[i] += ds; n_cum[i] += 1.0;
                                    tot_n += 1.0; tot_p += fabs(ds); ds_sum += ds;
                                }
                            }
                        }
                    } else {
                        for (int i = 0; i < N; i++) {
                            double s = sig[i];
                            if (fabs(s) < s_cut) continue;
                            if (s >= 1.0) {
                                if (rng_u() < p_unst) {
                                    double ds = (s - 1.0) + rng_exp(eta_mean);
                                    dsig[i] = ds; fire_idx[nfire++] = i;
                                    p_cum[i] += ds; n_cum[i] += 1.0;
                                    tot_n += 1.0; tot_p += ds; ds_sum += ds;
                                }
                            } else if (s <= -1.0) {
                                if (rng_u() < p_unst) {
                                    double ds = -((-s - 1.0) + rng_exp(eta_mean));
                                    dsig[i] = ds; fire_idx[nfire++] = i;
                                    p_cum[i] += ds; n_cum[i] += 1.0;
                                    tot_n += 1.0; tot_p += fabs(ds); ds_sum += ds;
                                }
                            } else {
                                double xp = 1.0 - s, xm = 1.0 + s;
                                double rp = (xp < x_cut) ? exp(-invT * fast_pow_alpha(xp, alpha)) : 0.0;
                                double rm = (xm < x_cut) ? exp(-invT * fast_pow_alpha(xm, alpha)) : 0.0;
                                double rtot = rp + rm;
                                if (rtot > 0.0 && rng_u() < (1.0 - exp(-rtot * step_dt))) {
                                    int sgn = (rng_u() * rtot < rp) ? 1 : -1;
                                    double ds = sgn * rng_exp(eta_mean);
                                    dsig[i] = ds; fire_idx[nfire++] = i;
                                    p_cum[i] += ds; n_cum[i] += 1.0;
                                    tot_n += 1.0; tot_p += fabs(ds); ds_sum += ds;
                                }
                            }
                        }
                    }
                } else {
                    for (int i = 0; i < N; i++) {
                        double s = sig[i];
                        if (t_rem[i] >= 0.0) {
                            t_rem[i] -= step_dt;
                            if (t_rem[i] <= 0.0) {
                                int sgn = (s >= 0.0) ? 1 : -1;
                                double over = fabs(s) - 1.0; if (over < 0.0) over = 0.0;
                                double ds = sgn * (over + rng_exp(eta_mean));
                                dsig[i] = ds; fire_idx[nfire++] = i;
                                p_cum[i] += ds; n_cum[i] += 1.0;
                                tot_n += 1.0; tot_p += fabs(ds); ds_sum += ds;
                                t_rem[i] = -1.0;
                            }
                        } else if (fabs(s) >= 1.0) {
                            t_rem[i] = 1.0;
                        } else if (T > 0.0 && fabs(s) >= s_cut) {
                            double xp = 1.0 - s, xm = 1.0 + s;
                            double rp = (xp < x_cut) ? exp(-invT * fast_pow_alpha(xp, alpha)) : 0.0;
                            double rm = (xm < x_cut) ? exp(-invT * fast_pow_alpha(xm, alpha)) : 0.0;
                            if ((rp + rm) > 0.0 && rng_u() < 1.0 - exp(-(rp+rm)*step_dt)) t_rem[i] = 1.0;
                        }
                    }
                }
                if (nfire > 0) {
                    convolve_add(K, dsig, sig, nfire, fire_idx);
                    for (int m = 0; m < nfire; m++) dsig[fire_idx[m]] = 0.0;
                    mean_sig -= ds_sum / N;
                }
                REC_EV(gam, mean_sig, t);

                if (mean_sig > run_max_sig && gam < 0.92 * gmax) {
                    run_max_sig = mean_sig; run_max_gam = gam; run_max_t = t;
                    n_at_max = tot_n;
                    for (int i = 0; i < N; i++) { p_save[i] = p_cum[i]; n_save[i] = n_cum[i]; }
                    cur_min_after_peak = mean_sig; cur_min_gam = gam; cur_min_t = t; cur_min_n = tot_n;
                    in_drop = 1;
                } else if (in_drop && mean_sig < cur_min_after_peak) {
                    cur_min_after_peak = mean_sig; cur_min_gam = gam; cur_min_t = t; cur_min_n = tot_n;
                    double dd = run_max_sig - cur_min_after_peak;
                    if (dd > best_drop_val) {
                        best_drop_val = dd;
                        for (int i = 0; i < N; i++) {
                            p_drop[i] = p_cum[i] - p_save[i];
                            n_drop[i] = n_cum[i] - n_save[i];
                        }
                    }
                }

                if (gam >= g_ss_start) { ss_sum += mean_sig; ss_c++; }
                FILL_BINS(gam, mean_sig, t, tot_n / N);
                if (stop_after_drop && in_drop && best_drop_val > 0.12 && (mean_sig - cur_min_after_peak) > 0.04 && (gam - cur_min_gam) > 0.02) {
                    FILL_BINS(gmax, mean_sig, t, tot_n / N);
                    break;
                }
                (void)captured_peak; (void)post_sig_min; (void)post_gam_min;
            }
            if (ss_c > 0) { ss_vals[run] = ss_sum / ss_c; ss_cnts[run] = ss_c; }

            // Unbinned exact drop width and duration from ev_g/ev_s/ev_t:
            // First locate global peak ipk (in [0, 0.92*gmax]), then locate primary post-drop minimum
            // (first major trough after which stress rebounds by >0.03 above trough, OR global min if no rebound)
            int ipk = 0;
            for (int k = 1; k < ev_len; k++) if (ev_g[k] < 0.92 * gmax && ev_s[k] > ev_s[ipk]) ipk = k;
            int imn = ipk;
            double run_min = ev_s[ipk];
            for (int k = ipk + 1; k < ev_len; k++) {
                if (ev_s[k] < run_min) { run_min = ev_s[k]; imn = k; }
                // For sharp brittle drop, stop once stress drops >0.10 and then rebounds >0.04 above trough
                if ((ev_s[ipk] - run_min) > 0.10 && (ev_s[k] - run_min) > 0.04) break;
            }
            double s_pk = ev_s[ipk], s_mn = ev_s[imn];
            double dsig_r = s_pk - s_mn;
            double s01 = s_pk - 0.01 * dsig_r, s10 = s_pk - 0.1 * dsig_r;
            double s50 = s_pk - 0.5 * dsig_r, s90 = s_pk - 0.9 * dsig_r, s99 = s_pk - 0.99 * dsig_r;
            double g01 = ev_g[ipk], g10 = ev_g[ipk], g50 = ev_g[ipk], g90 = ev_g[imn], g99 = ev_g[imn];
            double t01 = ev_t[ipk], t10 = ev_t[ipk], t90 = ev_t[imn], t99 = ev_t[imn];
            int f01 = 0, f10 = 0, f50 = 0, f90 = 0, f99 = 0;
            for (int k = ipk; k < imn; k++) {
                double sa = ev_s[k], sb = ev_s[k+1];
                if (!f01 && sb <= s01 && sa > sb) {
                    double frac = (sa - s01) / (sa - sb);
                    g01 = ev_g[k] + frac*(ev_g[k+1]-ev_g[k]); t01 = ev_t[k] + frac*(ev_t[k+1]-ev_t[k]); f01 = 1;
                }
                if (!f10 && sb <= s10 && sa > sb) {
                    double frac = (sa - s10) / (sa - sb);
                    g10 = ev_g[k] + frac*(ev_g[k+1]-ev_g[k]); t10 = ev_t[k] + frac*(ev_t[k+1]-ev_t[k]); f10 = 1;
                }
                if (!f50 && sb <= s50 && sa > sb) {
                    double frac = (sa - s50) / (sa - sb);
                    g50 = ev_g[k] + frac*(ev_g[k+1]-ev_g[k]); f50 = 1;
                }
                if (!f90 && sb <= s90 && sa > sb) {
                    double frac = (sa - s90) / (sa - sb);
                    g90 = ev_g[k] + frac*(ev_g[k+1]-ev_g[k]); t90 = ev_t[k] + frac*(ev_t[k+1]-ev_t[k]); f90 = 1;
                }
                if (!f99 && sb <= s99 && sa > sb) {
                    double frac = (sa - s99) / (sa - sb);
                    g99 = ev_g[k] + frac*(ev_g[k+1]-ev_g[k]); t99 = ev_t[k] + frac*(ev_t[k+1]-ev_t[k]); f99 = 1;
                }
            }
            double smax_r = 0.0;
            for (int k = ipk; k < imn; k++) {
                double dg_e = ev_g[k+1] - ev_g[k];
                if (dg_e > 1e-12) {
                    double sl = (ev_s[k] - ev_s[k+1]) / dg_e;
                    if (sl > smax_r) smax_r = sl;
                }
            }
            res[run].sig_peak = s_pk;
            res[run].gam_peak = ev_g[ipk];
            res[run].sig_post = s_mn;
            res[run].gam_post = ev_g[imn];
            res[run].dsig = dsig_r;
            res[run].gam_10 = g10; res[run].gam_50 = g50; res[run].gam_90 = g90;
            res[run].dgam_1090 = g90 - g10;
            res[run].dgam_0199 = g99 - g01;
            res[run].tau_1090 = t90 - t10;
            res[run].tau_0199 = t99 - t01;
            res[run].Smax = smax_r;
            res[run].dgam_eq = (smax_r > 0.0) ? (dsig_r / smax_r) : 0.0;
            res[run].n_pre = n_at_max / N;
            res[run].n_drop = (cur_min_n - n_at_max) / N;
            localization_metrics(p_drop, L, &res[run].pr_p, &res[run].weff_p, &res[run].aniso_p, &res[run].xi_p, &res[run].nbands_p);
            localization_metrics(n_drop, L, &res[run].pr_n, &res[run].weff_n, &res[run].aniso_n, &res[run].xi_n, &res[run].nbands_n);

            if (dump_snap && run == 0 && out_snap) {
                FILE *fp = fopen(out_snap, "w");
                if (fp) {
                    for (int y = 0; y < L; y++) {
                        for (int x = 0; x < L; x++) fprintf(fp, "%.4f%c", p_drop[y*L+x], x==L-1?'\n':' ');
                    }
                    fclose(fp);
                }
            }
        }
        free(ev_g); free(ev_s); free(ev_t);
        if (p_best_before) free(p_best_before);
    }

    // Ensemble-averaged curve statistics
    double *ens_sig = calloc(nbins, sizeof(double));
    double *ens_var = calloc(nbins, sizeof(double));
    double chi_dis_pk = 0.0, chi_con_pk = 0.0;
    double ens_pk_s = -1e9, ens_pk_g = 0.0, ens_mn_s = 1e9, ens_mn_g = 0.0;
    int epk_b = 0, emn_b = 0;
    for (int b = 0; b < nbins; b++) {
        if (cnt_bin[b] > 0) {
            double m = sum_sig[b] / cnt_bin[b];
            ens_sig[b] = m;
            double v = sum_sig2[b] / cnt_bin[b] - m * m; if (v < 0) v = 0;
            ens_var[b] = v;
            double chi_d = N * v;
            if (chi_d > chi_dis_pk) chi_dis_pk = chi_d;
            if (m > ens_pk_s) { ens_pk_s = m; ens_pk_g = (b + 0.5)*dg_bin; epk_b = b; }
        }
    }
    ens_mn_s = ens_pk_s; emn_b = epk_b;
    for (int b = epk_b + 1; b < nbins; b++) {
        if (cnt_bin[b] > 0 && ens_sig[b] < ens_mn_s) { ens_mn_s = ens_sig[b]; emn_b = b; ens_mn_g = (b + 0.5)*dg_bin; }
    }
    for (int b = 0; b < nbins - 1; b++) {
        if (cnt_bin[b] > 0 && cnt_bin[b+1] > 0) {
            double sl = (ens_sig[b] - ens_sig[b+1]) / dg_bin;
            if (sl > chi_con_pk) chi_con_pk = sl;
        }
    }
    double ens_dsig = ens_pk_s - ens_mn_s;
    double es10 = ens_pk_s - 0.1*ens_dsig, es90 = ens_pk_s - 0.9*ens_dsig;
    double eg10 = epk_b*dg_bin, eg90 = emn_b*dg_bin; int ef10 = 0, ef90 = 0;
    for (int b = epk_b; b < emn_b; b++) {
        double sa = ens_sig[b], sb = ens_sig[b+1];
        if (!ef10 && sb <= es10 && sa > sb) { eg10 = (b + (sa-es10)/(sa-sb))*dg_bin; ef10 = 1; }
        if (!ef90 && sb <= es90 && sa > sb) { eg90 = (b + (sa-es90)/(sa-sb))*dg_bin; ef90 = 1; }
    }
    double ens_dgam_1090 = eg90 - eg10;

    if (out_curve) {
        FILE *fp = fopen(out_curve, "w");
        if (fp) {
            fprintf(fp, "# gamma mean_sig var_sig chi_dis mean_n mean_p count\n");
            for (int b = 0; b < nbins; b++) {
                if (cnt_bin[b] > 0)
                    fprintf(fp, "%.6f %.8f %.8e %.8e %.8f %.8f %d\n",
                            (b + 0.5)*dg_bin, ens_sig[b], ens_var[b], N*ens_var[b],
                            sum_n[b]/cnt_bin[b], sum_p[b]/cnt_bin[b], cnt_bin[b]);
            }
            fclose(fp);
        }
    }
    if (out_runs) {
        FILE *fp = fopen(out_runs, "w");
        if (fp) {
            fprintf(fp, "# run sig_pk gam_pk sig_post gam_post dsig dgam_1090 tau_1090 Smax dgam_eq pr_p weff_p aniso_p xi_p nbands_p pr_n weff_n xi_n nbands_n n_pre n_drop gam10 gam50 gam90 sig_ss\n");
            for (int r = 0; r < nruns; r++) {
                fprintf(fp, "%d %.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f %d %.6f %.6f %.6f %d %.6f %.6f %.6f %.6f %.6f %.6f\n",
                        r, res[r].sig_peak, res[r].gam_peak, res[r].sig_post, res[r].gam_post, res[r].dsig,
                        res[r].dgam_1090, res[r].tau_1090, res[r].Smax, res[r].dgam_eq,
                        res[r].pr_p, res[r].weff_p, res[r].aniso_p, res[r].xi_p, res[r].nbands_p,
                        res[r].pr_n, res[r].weff_n, res[r].xi_n, res[r].nbands_n,
                        res[r].n_pre, res[r].n_drop, res[r].gam_10, res[r].gam_50, res[r].gam_90, ss_vals[r]);
            }
            fclose(fp);
        }
    }

    double *a_pk = malloc(nruns*sizeof(double)), *a_gpk = malloc(nruns*sizeof(double));
    double *a_ds = malloc(nruns*sizeof(double)), *a_dg = malloc(nruns*sizeof(double));
    double *a_tau = malloc(nruns*sizeof(double)), *a_sm = malloc(nruns*sizeof(double));
    double *a_prp = malloc(nruns*sizeof(double)), *a_wp = malloc(nruns*sizeof(double));
    double *a_xip = malloc(nruns*sizeof(double)), *a_nbp = malloc(nruns*sizeof(double));
    double *a_anp = malloc(nruns*sizeof(double)), *a_npre = malloc(nruns*sizeof(double));
    double *a_ss = malloc(nruns*sizeof(double)), *a_nd = malloc(nruns*sizeof(double));
    for (int r = 0; r < nruns; r++) {
        a_pk[r]=res[r].sig_peak; a_gpk[r]=res[r].gam_peak; a_ds[r]=res[r].dsig;
        a_dg[r]=res[r].dgam_1090; a_tau[r]=res[r].tau_1090; a_sm[r]=res[r].Smax;
        a_prp[r]=res[r].pr_p; a_wp[r]=res[r].weff_p; a_xip[r]=res[r].xi_p;
        a_nbp[r]=res[r].nbands_p; a_anp[r]=res[r].aniso_p; a_npre[r]=res[r].n_pre;
        a_ss[r]=ss_vals[r]; a_nd[r]=res[r].n_drop;
    }
    double elapsed = (double)(clock() - t_start) / CLOCKS_PER_SEC;
    printf("SUMMARY mode=%s L=%d R=%.4f T=%.3e gdot=%.3e alpha=%.2f dt=%.4f det=%d nruns=%d elapsed=%.2fs "
           "spk=%.5f(%.5f) gpk=%.5f(%.5f) dsig=%.5f(%.5f) dgam1090=%.5f(%.5f) med_dg=%.5f tau=%.4f(%.4f) med_tau=%.4f "
           "edSig=%.5f edGam=%.5f chi_con=%.3f chi_dis=%.2f "
           "pr_p=%.5f(%.5f) weff=%.3f(%.3f) xi=%.3f(%.3f) nb=%.2f(%.2f) aniso=%.3f npre=%.4f ndrop=%.4f sig_ss=%.5f(%.5f)\n",
           mode==0?"aqs":(mode==3?"steady":(mode==4?"tau_sb":"dyn")), L, R, T, gdot, alpha, dt, det_delay, nruns, elapsed,
           mean_arr(a_pk,nruns), std_arr(a_pk,nruns)/sqrt(nruns),
           mean_arr(a_gpk,nruns), std_arr(a_gpk,nruns),
           mean_arr(a_ds,nruns), std_arr(a_ds,nruns)/sqrt(nruns),
           mean_arr(a_dg,nruns), std_arr(a_dg,nruns)/sqrt(nruns), median_arr(a_dg,nruns),
           mean_arr(a_tau,nruns), std_arr(a_tau,nruns)/sqrt(nruns), median_arr(a_tau,nruns),
           ens_dsig, ens_dgam_1090, chi_con_pk, chi_dis_pk,
           mean_arr(a_prp,nruns), std_arr(a_prp,nruns)/sqrt(nruns),
           mean_arr(a_wp,nruns), std_arr(a_wp,nruns)/sqrt(nruns),
           mean_arr(a_xip,nruns), std_arr(a_xip,nruns)/sqrt(nruns),
           mean_arr(a_nbp,nruns), std_arr(a_nbp,nruns)/sqrt(nruns),
           mean_arr(a_anp,nruns), mean_arr(a_npre,nruns), mean_arr(a_nd,nruns),
           mean_arr(a_ss,nruns), std_arr(a_ss,nruns)/sqrt(nruns));

    free(a_pk); free(a_gpk); free(a_ds); free(a_dg); free(a_tau); free(a_sm);
    free(a_prp); free(a_wp); free(a_xip); free(a_nbp); free(a_anp); free(a_npre); free(a_ss); free(a_nd);
    free(ens_sig); free(ens_var); free(res); free(ss_vals); free(ss_cnts);
    free(rc_sig); free(rc_t); free(rc_n); free(rc_set);
    free(sum_sig); free(sum_sig2); free(sum_n); free(sum_p); free(cnt_bin);
    free(sig); free(dsig); free(p_cum); free(n_cum); free(p_at_peak); free(n_at_peak);
    free(p_drop); free(n_drop); free(t_rem); free(fire_idx);
    free_kernel(K);
    return 0;
}
