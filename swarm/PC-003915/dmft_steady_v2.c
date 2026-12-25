/*
 * Exact steady-state d->infinity Dynamical Mean-Field Theory (DMFT) solver v2
 * for athermal overdamped harmonic spheres (vbar(h) = 0.5*h^2*theta(-h),
 * ell=1, eps=1, hat_zeta=1) under:
 *   mode=0 (RF): independent, time-independent Gaussian random forces
 *                (relative drift speed v = v0 deterministic; f0_hat = zeta_eff * v0)
 *   mode=1 (SH): constant simple shear rate gammadot = v0
 *                (relative drift speed v = v0 * |g2|, g2 ~ N(0,1))
 *   mode=2 (AQRD_g2): Agoritsas (2009.08944) Eq. (9) Gaussian-norm c_tilde
 *                     (v = v0 * |g2| with RF-type stress definition)
 *
 * Key numerical improvements over v1:
 *   - Precomputed twiddle-factor radix-2 FFT (~4x faster)
 *   - O(dt^2) Crank-Nicolson / trapezoidal adjoint for M_R(0, -tau)
 *   - Exact warm-start from dumped kernel files for continuation sweeps
 *   - Convergence check & adaptive stopping on max relative residual
 *   - Reports sample SE for c, p, e, sig_dir and checks all exact sum rules:
 *       (1) kap = c - p == int_0^inf M_R(tau) dtau  (chi_end -> 0)
 *       (2) sig_dir == sig_MR  (Stein's lemma)
 *       (3) sig_MR == sig_PB = 2*zeta*Cv(0)/v0  (exact power balance)
 *       (4) min(R) check (ensures h* > 0 contributes identically zero)
 *   - Also supports optional h_max > 0 check to verify zero h* > 0 contribution.
 *
 * Usage:
 *   dmft_steady_v2 mode phi v0 T1 dt M maxiter mix tol seed [dump_file] [init_file] [strat_g2] [hmax]
 *
 * Compile: gcc -O3 -Wall work/PC-003915/dmft_steady_v2.c -lm -o work/PC-003915/dmft_steady_v2
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static uint64_t rng_state;
static inline void rng_seed(uint64_t s) { rng_state = s ? s : 88172645463325252ULL; }
static inline double randu(void) {
    uint64_t x = rng_state;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    rng_state = x;
    return ((x * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0);
}
static inline double randn(void) {
    double u1 = randu(); if (u1 < 1e-15) u1 = 1e-15;
    double u2 = randu();
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

/* Precomputed FFT plan */
typedef struct {
    int n;
    int *bitrev;
    double *cos_tbl; /* length n/2 for forward; negate sin for inverse */
    double *sin_tbl;
} FFTPlan;

static FFTPlan make_fft_plan(int n) {
    FFTPlan pl;
    pl.n = n;
    pl.bitrev = malloc(n * sizeof(int));
    int logn = 0;
    for (int t = n; t > 1; t >>= 1) logn++;
    for (int i = 0; i < n; i++) {
        int r = 0, x = i;
        for (int b = 0; b < logn; b++) { r = (r << 1) | (x & 1); x >>= 1; }
        pl.bitrev[i] = r;
    }
    pl.cos_tbl = malloc((n / 2) * sizeof(double));
    pl.sin_tbl = malloc((n / 2) * sizeof(double));
    for (int k = 0; k < n / 2; k++) {
        double ang = -2.0 * M_PI * k / n;
        pl.cos_tbl[k] = cos(ang);
        pl.sin_tbl[k] = sin(ang);
    }
    return pl;
}

static void free_fft_plan(FFTPlan *pl) {
    free(pl->bitrev); free(pl->cos_tbl); free(pl->sin_tbl);
}

static void fft_exec(const FFTPlan *pl, double *re, double *im, int inv) {
    int n = pl->n;
    const int *br = pl->bitrev;
    for (int i = 0; i < n; i++) {
        int j = br[i];
        if (i < j) {
            double tr = re[i]; re[i] = re[j]; re[j] = tr;
            double ti = im[i]; im[i] = im[j]; im[j] = ti;
        }
    }
    double sgn = inv ? -1.0 : 1.0;
    for (int len = 2; len <= n; len <<= 1) {
        int half = len >> 1;
        int step = n / len;
        for (int i = 0; i < n; i += len) {
            for (int j = 0; j < half; j++) {
                int idx = j * step;
                double wr = pl->cos_tbl[idx];
                double wi = sgn * pl->sin_tbl[idx];
                double ur = re[i + j], ui = im[i + j];
                double vr = re[i + j + half] * wr - im[i + j + half] * wi;
                double vi = re[i + j + half] * wi + im[i + j + half] * wr;
                re[i + j] = ur + vr; im[i + j] = ui + vi;
                re[i + j + half] = ur - vr; im[i + j + half] = ui - vi;
            }
        }
    }
    if (inv) {
        double invn = 1.0 / n;
        for (int i = 0; i < n; i++) { re[i] *= invn; im[i] *= invn; }
    }
}

static int next_pow2(int x) { int p = 1; while (p < x) p <<= 1; return p; }

/* Solve zeta*R(tau) + int_0^tau chi_hat(tau-u) R(u) du = 1/2 by trapezoidal rule */
static void solve_R(const double *chi_hat, double *R, int N, double dt, double zeta) {
    R[0] = 0.5 / zeta;
    double diag = zeta + 0.5 * dt * chi_hat[0];
    for (int n = 1; n <= N; n++) {
        double sum = 0.5 * dt * chi_hat[n] * R[0];
        for (int j = 1; j < n; j++) sum += dt * chi_hat[n - j] * R[j];
        R[n] = (0.5 - sum) / diag;
    }
}

/* Linearly interpolate kernel array src (length Ns+1, step dt_s) onto dst (length Nd+1, step dt_d) */
static void load_init_kernels(const char *path, double *MC, double *chi_hat, int N, double dt) {
    FILE *fp = fopen(path, "r");
    if (!fp) { fprintf(stderr, "Cannot open init file %s\n", path); exit(1); }
    int cap = 1024, cnt = 0;
    double *ts = malloc(cap * sizeof(double));
    double *ms = malloc(cap * sizeof(double));
    double *cs = malloc(cap * sizeof(double));
    char line[512];
    while (fgets(line, sizeof(line), fp)) {
        if (line[0] == '#') continue;
        double t, mc, mr, ch;
        if (sscanf(line, "%lf %lf %lf %lf", &t, &mc, &mr, &ch) == 4) {
            if (cnt >= cap) {
                cap *= 2;
                ts = realloc(ts, cap * sizeof(double));
                ms = realloc(ms, cap * sizeof(double));
                cs = realloc(cs, cap * sizeof(double));
            }
            ts[cnt] = t; ms[cnt] = mc; cs[cnt] = ch; cnt++;
        }
    }
    fclose(fp);
    if (cnt < 2) { free(ts); free(ms); free(cs); return; }
    for (int k = 0; k <= N; k++) {
        double t = k * dt;
        if (t >= ts[cnt - 1]) { MC[k] = 0.0; chi_hat[k] = 0.0; }
        else {
            int lo = 0, hi = cnt - 1;
            while (hi - lo > 1) { int mid = (lo + hi) / 2; if (ts[mid] <= t) lo = mid; else hi = mid; }
            double a = (t - ts[lo]) / (ts[hi] - ts[lo]);
            MC[k] = (1.0 - a) * ms[lo] + a * ms[hi];
            chi_hat[k] = (1.0 - a) * cs[lo] + a * cs[hi];
        }
    }
    free(ts); free(ms); free(cs);
}

/* Exact dilute benchmark */
static void dilute_theory(double phi, double v0, int mode,
                          double *c_out, double *p_out, double *e_out, double *sig_out) {
    double zeta = 1.0;
    int ng = (mode == 0) ? 1 : 80;
    int nu = 120;
    double du_max = 22.0;
    double c = 0, p = 0, e = 0, sig = 0;
    for (int ig = 0; ig < ng; ig++) {
        double g2, wg;
        if (mode == 0) { g2 = 1.0; wg = 1.0; }
        else {
            double dg = 6.0 / ng;
            g2 = (ig + 0.5) * dg;
            wg = 2.0 * dg * exp(-0.5 * g2 * g2) / sqrt(2.0 * M_PI);
        }
        double v = v0 * g2;
        if (v < 1e-12) continue;
        double ci = 0, pi = 0, ei = 0, si = 0;
        for (int iu = 0; iu < nu; iu++) {
            double u = (iu + 0.5) * (du_max / nu);
            double wu = (du_max / nu) * exp(-u);
            double s0 = -sqrt(2.0 * u) / v;
            double s_end = zeta + 2.0 / v + sqrt(2.0 * u) / v;
            int ns = 400;
            double ds = (s_end - s0) / ns;
            double sc = 0, sp = 0, se = 0, ss = 0;
            for (int k = 0; k < ns; k++) {
                double s = s0 + (k + 0.5) * ds;
                double h = zeta * v * v * (s - zeta) + zeta * v * v * (zeta - s0) * exp(-(s - s0) / zeta);
                if (h >= 0.0) break;
                sc += ds;
                sp += (-h) * ds;
                se += 0.5 * h * h * ds;
                ss += (v * s * g2) * h * ds;
            }
            ci += wu * sc; pi += wu * sp; ei += wu * se; si += wu * ss;
        }
        double pref = 0.5 * phi * v / sqrt(2.0 * M_PI);
        c += wg * pref * ci; p += wg * pref * pi; e += wg * pref * ei; sig += wg * pref * si;
    }
    *c_out = c; *p_out = p; *e_out = e; *sig_out = sig;
}

int main(int argc, char **argv) {
    int mode = (argc > 1) ? atoi(argv[1]) : 0;      /* 0=RF, 1=SH, 2=AQRD_g2 */
    double phi = (argc > 2) ? atof(argv[2]) : 1.0;
    double v0 = (argc > 3) ? atof(argv[3]) : 1.0;
    double T1 = (argc > 4) ? atof(argv[4]) : 12.0;
    double dt = (argc > 5) ? atof(argv[5]) : 0.04;
    int M = (argc > 6) ? atoi(argv[6]) : 12000;
    int maxiter = (argc > 7) ? atoi(argv[7]) : 60;
    double mix = (argc > 8) ? atof(argv[8]) : 0.4;
    double tol = (argc > 9) ? atof(argv[9]) : 1e-4;
    uint64_t seed = (argc > 10) ? strtoull(argv[10], NULL, 10) : 12345ULL;
    const char *dump = (argc > 11 && strcmp(argv[11], "-") != 0) ? argv[11] : NULL;
    const char *init = (argc > 12 && strcmp(argv[12], "-") != 0) ? argv[12] : NULL;
    int strat_g2 = (argc > 13) ? atoi(argv[13]) : 1; /* 1=stratified half-normal g2 for SH */
    double hmax = (argc > 14) ? atof(argv[14]) : 0.0; /* >0 checks h* in (0, hmax] */
    int verbose = (argc > 15) ? atoi(argv[15]) : 1;

    double zeta = 1.0;
    int N = (int)llround(T1 / dt);
    T1 = N * dt;
    int Nfft = next_pow2(4 * (N + 1));
    FFTPlan plan = make_fft_plan(Nfft);

    double *chi_hat = calloc(N + 1, sizeof(double));
    double *MC = calloc(N + 1, sizeof(double));
    double *MR = calloc(N + 1, sizeof(double));
    double *MR22 = calloc(N + 1, sizeof(double));
    double *chi22 = calloc(N + 1, sizeof(double));
    double *R = calloc(N + 1, sizeof(double));
    double *Cv = calloc(N + 1, sizeof(double));
    double *Delta_na = calloc(N + 1, sizeof(double));

    double *chi_hat_new = calloc(N + 1, sizeof(double));
    double *MC_new = calloc(N + 1, sizeof(double));
    double *MR_new = calloc(N + 1, sizeof(double));
    double *MR22_new = calloc(N + 1, sizeof(double));

    double *reM = calloc(Nfft, sizeof(double));
    double *imM = calloc(Nfft, sizeof(double));
    double *reC = calloc(Nfft, sizeof(double));
    double *imC = calloc(Nfft, sizeof(double));
    double *SpecV = calloc(Nfft, sizeof(double));
    double *reV = calloc(Nfft, sizeof(double));
    double *imV = calloc(Nfft, sizeof(double));

    double *yfree = malloc((N + 1) * sizeof(double));
    double *W = malloc((N + 1) * sizeof(double));
    double *h = malloc((N + 1) * sizeof(double));
    double *f = malloc((N + 1) * sizeof(double));
    double *Hr = malloc((N + 1) * sizeof(double));
    int *act_idx = malloc((N + 1) * sizeof(int));
    int *perm_h = malloc(M * sizeof(int));
    int *perm_g = malloc(M * sizeof(int));

    int warm = 0;
    if (init) {
        load_init_kernels(init, MC, chi_hat, N, dt);
        warm = 1;
    }

    double c_dil, p_dil, e_dil, sig_dil;
    dilute_theory(phi, v0, mode == 0 ? 0 : 1, &c_dil, &p_dil, &e_dil, &sig_dil);
    if (verbose) {
        printf("# mode=%s phi=%.4f v0=%.6g T1=%.3f dt=%.5f N=%d Nfft=%d M=%d maxiter=%d mix=%.2f tol=%.1e seed=%llu hmax=%.2f warm=%d\n",
               mode == 0 ? "RF" : (mode == 1 ? "SH" : "AQRD_g2"),
               phi, v0, T1, dt, N, Nfft, M, maxiter, mix, tol, (unsigned long long)seed, hmax, warm);
        printf("# dilute_exact: c=%.6f p=%.6f e=%.6f sig=%.6f\n", c_dil, p_dil, e_dil, sig_dil);
        printf("# iter   c         p         e         kap       intMR     sig_dir   sig_MR    sig_PB    D_na      Cv0       zeta_eff  relM      relChi    negSpec  minR\n");
    }

    double c_obs = 0, p_obs = 0, e_obs = 0, sig_dir = 0, sig_MR = 0, sig_PB = 0;
    double c_se = 0, p_se = 0, e_se = 0, sig_se = 0;
    double D_na = 0, Cv0 = 0, zeta_eff = 1.0, intMR = 0, chi_end = 0, neg_spec_frac = 0, min_R = 0.5;
    double mc_end_frac = 0, chi_end_frac = 0, relM = 1.0, relChi = 1.0;
    int converged = 0, it_done = 0;
    int half = Nfft / 2;
    double inv_2zeta = 0.5 / zeta;
    double denom_imp = 1.0 + dt * inv_2zeta;
    double pref_hmax = exp(hmax);

    for (int it = 0; it < maxiter; it++) {
        it_done = it + 1;
        solve_R(chi_hat, R, N, dt, zeta);
        min_R = R[0];
        for (int n = 1; n <= N; n++) if (R[n] < min_R) min_R = R[n];

        memset(reM, 0, Nfft * sizeof(double));
        memset(imM, 0, Nfft * sizeof(double));
        memset(reC, 0, Nfft * sizeof(double));
        memset(imC, 0, Nfft * sizeof(double));

        reM[0] = MC[0];
        for (int n = 1; n <= N; n++) {
            double tap = 1.0;
            if (n > 0.9 * N) {
                double x = (n - 0.9 * N) / (0.1 * N);
                tap = 0.5 * (1.0 + cos(M_PI * x));
            }
            reM[n] = MC[n] * tap;
            reM[Nfft - n] = MC[n] * tap;
        }
        fft_exec(&plan, reM, imM, 0);

        reC[0] = 0.5 * chi_hat[0];
        for (int n = 1; n <= N; n++) {
            double tap = 1.0;
            if (n > 0.9 * N) {
                double x = (n - 0.9 * N) / (0.1 * N);
                tap = 0.5 * (1.0 + cos(M_PI * x));
            }
            reC[n] = ((n == N) ? 0.5 : 1.0) * chi_hat[n] * tap;
        }
        fft_exec(&plan, reC, imC, 0);

        double pos_sum = 0.0, neg_sum = 0.0;
        for (int k = 0; k < Nfft; k++) {
            double mk = reM[k] * dt;
            if (mk < 0.0) { neg_sum += -mk; mk = 0.0; }
            else pos_sum += mk;
            double chr = zeta + dt * reC[k];
            double chi = -dt * imC[k];
            SpecV[k] = mk / (chr * chr + chi * chi);
            reV[k] = 0.5 * SpecV[k] / dt;
            imV[k] = 0.0;
        }
        neg_spec_frac = (pos_sum > 0.0) ? (neg_sum / pos_sum) : 0.0;
        fft_exec(&plan, reV, imV, 1);
        for (int n = 0; n <= N; n++) Cv[n] = reV[n];
        Cv0 = Cv[0];

        double int_ch = 0.5 * dt * (chi_hat[0] + chi_hat[N]);
        for (int n = 1; n < N; n++) int_ch += dt * chi_hat[n];
        zeta_eff = zeta + int_ch;
        double int_mc = 0.5 * dt * (MC[0] + MC[N]);
        for (int n = 1; n < N; n++) int_mc += dt * MC[n];
        D_na = 0.5 * int_mc / (zeta_eff * zeta_eff);

        Delta_na[0] = 0.0;
        double cumCv = 0.0, cumUCv = 0.0;
        for (int n = 1; n <= N; n++) {
            double u0 = (n - 1) * dt, u1 = n * dt;
            cumCv += 0.5 * dt * (Cv[n - 1] + Cv[n]);
            cumUCv += 0.5 * dt * (u0 * Cv[n - 1] + u1 * Cv[n]);
            double val = 2.0 * (u1 * cumCv - cumUCv);
            Delta_na[n] = (val > 0.0) ? val : 0.0;
        }
        int has_noise = (pos_sum > 1e-18);
        if (!has_noise) { Cv0 = 0.0; D_na = 0.0; for (int n = 0; n <= N; n++) Delta_na[n] = 0.0; }

        /* Precompute sqrt amplitude table for FFT noise generation */
        double s0_amp = sqrt(Nfft * SpecV[0] / dt);
        double sh_amp = sqrt(Nfft * SpecV[half] / dt);
        /* Store into reC temporarily? Allocate small static or use imC */
        for (int k = 1; k < half; k++) imC[k] = sqrt(Nfft * SpecV[k] / (2.0 * dt));

        /* Common random numbers for smooth fixed-point convergence */
        rng_seed(seed);
        for (int m = 0; m < M; m++) { perm_h[m] = m; perm_g[m] = m; }
        for (int m = M - 1; m > 0; m--) {
            int j = (int)(randu() * (m + 1)); if (j > m) j = m;
            int t = perm_h[m]; perm_h[m] = perm_h[j]; perm_h[j] = t;
        }
        for (int m = M - 1; m > 0; m--) {
            int j = (int)(randu() * (m + 1)); if (j > m) j = m;
            int t = perm_g[m]; perm_g[m] = perm_g[j]; perm_g[j] = t;
        }

        memset(MC_new, 0, (N + 1) * sizeof(double));
        memset(MR_new, 0, (N + 1) * sizeof(double));
        memset(MR22_new, 0, (N + 1) * sizeof(double));
        double sum_c = 0, sum_p = 0, sum_e = 0, sum_sig = 0;
        double sum_c2 = 0, sum_p2 = 0, sum_e2 = 0, sum_sig2 = 0;

        for (int m = 0; m < M; m++) {
            double *vf = NULL;
            if (has_noise) {
                if ((m & 1) == 0) {
                    reV[0] = s0_amp * randn(); imV[0] = s0_amp * randn();
                    reV[half] = sh_amp * randn(); imV[half] = sh_amp * randn();
                    for (int k = 1; k < half; k++) {
                        double sk = imC[k];
                        double a1 = sk * randn(), b1 = sk * randn();
                        double a2 = sk * randn(), b2 = sk * randn();
                        reV[k] = a1 - b2; imV[k] = b1 + a2;
                        reV[Nfft - k] = a1 + b2; imV[Nfft - k] = -b1 + a2;
                    }
                    fft_exec(&plan, reV, imV, 1);
                }
                vf = ((m & 1) == 0) ? reV : imV;
                yfree[N] = 0.0;
                for (int k = 1; k <= N; k++) {
                    int idx = N - k;
                    yfree[idx] = yfree[idx + 1] - 0.5 * dt * (vf[idx] + vf[idx + 1]);
                }
            } else {
                for (int n = 0; n <= N; n++) yfree[n] = 0.0;
            }

            double gt = randn();
            double g2 = 1.0;
            if (mode == 1 || mode == 2) {
                if (strat_g2) {
                    /* stratified half-normal |g2| via inverse erf? Use Box-Muller or quantile approximation via rational inverse normal */
                    double p_u = (perm_g[m] + randu()) / (double)M;
                    /* map p_u in (0,1) to N(0,1) using Beasley-Springer-Moro approximation */
                    double q = p_u - 0.5;
                    double xg;
                    if (fabs(q) <= 0.425) {
                        double r = 0.180625 - q * q;
                        xg = q * (((((((2509.0809287301226727 * r + 33430.575583588128105) * r + 67265.770927008700853) * r + 45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r + 133.14166789178437745) * r + 3.387132872796366608) /
                                 (((((((5226.4952788513547616 * r + 28729.085735721942674) * r + 39307.89580009271061) * r + 21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r + 42.313330701600911252) * r + 1.0);
                    } else {
                        double r = (q > 0) ? (1.0 - p_u) : p_u;
                        if (r < 1e-15) r = 1e-15;
                        r = sqrt(-log(r));
                        if (r <= 5.0) {
                            r -= 1.6;
                            xg = (((((((7.7454501427834140764e-4 * r + 0.0227238449892691845833) * r + 0.24178072517745061177) * r + 1.27045825245236838258) * r + 3.64784832476320460504) * r + 5.7694972214606914055) * r + 4.6303378461565452959) * r + 1.42343711074968357734) /
                                 (((((((1.05075007164441684324e-9 * r + 5.475938084995344946e-4) * r + 0.0151986665636164571966) * r + 0.14810397642748007459) * r + 0.68976733498510000455) * r + 1.6763848301838038494) * r + 2.05319162663775882187) * r + 1.0);
                        } else {
                            r -= 5.0;
                            xg = (((((((2.01033439929228813265e-7 * r + 2.71155556874348757815e-5) * r + 0.0012426609473880784386) * r + 0.026532189526576123093) * r + 0.29656057182850489123) * r + 1.7848265399172913358) * r + 5.4637849111641143699) * r + 6.6579046435011037772) /
                                 (((((((2.04426310338993978564e-15 * r + 1.4215117583164458887e-7) * r + 1.8463183175100546818e-5) * r + 7.868691311456132591e-4) * r + 0.0148753612908506148525) * r + 0.13692988092273580531) * r + 0.59983220655588793769) * r + 1.0);
                        }
                        if (q < 0) xg = -xg;
                    }
                    g2 = xg;
                } else {
                    g2 = randn();
                }
            }
            double v = v0 * fabs(g2);
            double g2sq = g2 * g2;

            double u_strat = (perm_h[m] + randu()) / (double)M;
            if (u_strat < 1e-13) u_strat = 1e-13;
            double hs = hmax + log(u_strat);
            double w_hs = pref_hmax;

            for (int n = 0; n <= N; n++) {
                double tau = (N - n) * dt;
                W[n] = -gt * v * tau + 0.5 * v * v * tau * tau + Delta_na[N - n] + yfree[n];
            }

            /* Forward Volterra integration using trapezoidal rule on active contacts */
            int n_act = 0;
            for (int n = 0; n <= N; n++) {
                double pred = hs + W[n];
                for (int p = 0; p < n_act; p++) {
                    int j = act_idx[p];
                    double wj = (j == 0) ? 0.5 * dt : dt;
                    pred += 2.0 * wj * R[n - j] * f[j];
                }
                if (pred < 0.0) {
                    double hn = pred / denom_imp;
                    h[n] = hn;
                    f[n] = -hn;
                    act_idx[n_act++] = n;
                } else {
                    h[n] = pred;
                    f[n] = 0.0;
                }
            }

            if (n_act > 0 && act_idx[n_act - 1] == N) {
                double fN = f[N];
                double sv = -gt * fabs(g2) * fN;
                sum_c += w_hs; sum_c2 += w_hs * w_hs;
                sum_p += w_hs * fN; sum_p2 += w_hs * w_hs * fN * fN;
                sum_e += w_hs * 0.5 * fN * fN; sum_e2 += w_hs * w_hs * 0.25 * fN * fN * fN * fN;
                sum_sig += w_hs * sv; sum_sig2 += w_hs * w_hs * sv * sv;

                for (int p = 0; p < n_act; p++) {
                    int j = act_idx[p];
                    MC_new[N - j] += w_hs * fN * f[j];
                }

                /* O(dt^2) trapezoidal adjoint for H_r(0, t_j) = v''(h_N) * H_r(0, t_j):
                 * Continuum equation (for s = t_j < 0):
                 *   H_r(0, s) + 2 * int_s^0 dt' R(t'-s) v''(h(t')) H_r(t', s) ...
                 * Better: adjoint of delta y(t) + 2 int_0^t R(t-u) v''(u) delta y(u) du = 2 int_0^t R(t-u) v''(u) dP(u):
                 *   g(u) + 2 v''(u) int_u^0 R(t-u) g(t) dt = 2 v''(0) R(-u)
                 *   and H_r(0, u) = v''(u) * [2 R(-u) - 2 int_u^0 R(t-u) v''(t) H_r(t, u)...] = g(u)!
                 * Check with R(t)=1/2, v''=1 on [s,0]:
                 *   g(u) + int_u^0 g(t) dt = 1 => g(0)=1, g'(u) = g(u) => g(u) = exp(u) = exp(-tau)!
                 * EXACT! Notice NO 1/w_j division, NO endpoint jump, pure O(dt^2) trapezoid!
                 * Discretize int_u^0 R(t-u) g(t) dt on active set:
                 *   For active j = act_idx[p]:
                 *   g_j + 2 * [ 0.5*dt*R_0*g_j + sum_{q>p} w_q*R_{i-j}*g_i ] = 2*R_{N-j}
                 *   where w_q = 0.5*dt if q==n_act-1 (i==N) else dt!
                 *   Check at p=n_act-1 (j=N): g_N = 2*R_0 = 1/zeta!
                 *   Wait: for j=N, the integral over [0, 0] is 0, so g_N = 2*R_0 = 1/zeta!
                 *   For j = N-1 (adjacent active): g_{N-1}*(1 + dt*R_0) = 2*R_1 - dt*R_1*g_N!
                 *   Check R=1/2: g_{N-1} = (1 - 0.5*dt)/(1 + 0.5*dt) = exp(-dt) + O(dt^3)! EXACT!
                 */
                double diag_g = 1.0 + dt * R[0];
                Hr[n_act - 1] = 2.0 * R[0];
                MR_new[0] += w_hs * Hr[n_act - 1];
                MR22_new[0] += w_hs * Hr[n_act - 1] * g2sq;
                for (int p = n_act - 2; p >= 0; p--) {
                    int j = act_idx[p];
                    double s = 0.0;
                    for (int q = p + 1; q < n_act; q++) {
                        int iq = act_idx[q];
                        double wq = (q == n_act - 1) ? 0.5 * dt : dt;
                        s += wq * R[iq - j] * Hr[q];
                    }
                    double gj = (2.0 * R[N - j] - 2.0 * s) / diag_g;
                    Hr[p] = gj;
                    int k = N - j;
                    double mr_val = w_hs * gj;
                    MR_new[k] += mr_val;
                    MR22_new[k] += mr_val * g2sq;
                }
            }
        }

        double pref = 0.5 * phi / M;
        c_obs = pref * sum_c; p_obs = pref * sum_p; e_obs = pref * sum_e; sig_dir = pref * sum_sig;
        double sfac = 0.5 * phi / sqrt((double)M);
        c_se = sfac * sqrt(fmax(0.0, sum_c2 / M - (sum_c / M) * (sum_c / M)));
        p_se = sfac * sqrt(fmax(0.0, sum_p2 / M - (sum_p / M) * (sum_p / M)));
        e_se = sfac * sqrt(fmax(0.0, sum_e2 / M - (sum_e / M) * (sum_e / M)));
        sig_se = sfac * sqrt(fmax(0.0, sum_sig2 / M - (sum_sig / M) * (sum_sig / M)));

        for (int k = 0; k <= N; k++) {
            MC_new[k] *= pref;
            MR_new[k] *= pref;
            MR22_new[k] *= pref;
        }
        double kap = c_obs - p_obs;
        double cum = 0.0;
        for (int k = 1; k <= N; k++) cum += 0.5 * dt * (MR_new[k - 1] + MR_new[k]);
        intMR = cum;
        chi_end = kap - cum;

        double cum_rev = 0.0, cum22 = 0.0;
        chi_hat_new[N] = 0.0; chi22[N] = 0.0;
        for (int k = N - 1; k >= 0; k--) {
            cum_rev += 0.5 * dt * (MR_new[k] + MR_new[k + 1]);
            cum22 += 0.5 * dt * (MR22_new[k] + MR22_new[k + 1]);
            chi_hat_new[k] = cum_rev;
            chi22[k] = cum22;
        }
        double int_chi_raw = 0.0, int_chi22 = 0.0;
        for (int k = 0; k <= N; k++) {
            double w = (k == 0 || k == N) ? 0.5 * dt : dt;
            int_chi_raw += w * chi_hat_new[k];
            int_chi22 += w * chi22[k];
        }
        sig_MR = v0 * ((mode == 1) ? int_chi22 : int_chi_raw);
        sig_PB = (has_noise || it > 0) ? (2.0 * zeta * Cv0 / v0) : 0.0;

        double maxdM = 0.0, maxdChi = 0.0;
        for (int k = 0; k <= N; k++) {
            double dM = fabs(MC_new[k] - MC[k]);
            double dC = fabs(chi_hat_new[k] - chi_hat[k]);
            if (dM > maxdM) maxdM = dM;
            if (dC > maxdChi) maxdChi = dC;
        }
        relM = (MC_new[0] > 1e-12) ? maxdM / MC_new[0] : maxdM;
        relChi = (chi_hat_new[0] > 1e-12) ? maxdChi / chi_hat_new[0] : maxdChi;
        mc_end_frac = (MC_new[0] > 1e-12) ? fabs(MC_new[N]) / MC_new[0] : 0.0;
        chi_end_frac = (chi_hat_new[0] > 1e-12) ? fabs(chi_end) / chi_hat_new[0] : 0.0;

        if (verbose) {
            printf("%5d  %8.5f  %8.5f  %8.5f  %8.5f  %8.5f  %8.5f  %8.5f  %8.5f  %8.5f  %8.5f  %8.5f  %8.2e  %8.2e  %7.2e %6.3f\n",
                   it, c_obs, p_obs, e_obs, kap, intMR, sig_dir, sig_MR, sig_PB, D_na, Cv0, zeta_eff, relM, relChi, neg_spec_frac, min_R);
            fflush(stdout);
        }

        double m_eff = (it == 0 && !warm) ? 1.0 : mix;
        for (int k = 0; k <= N; k++) {
            MC[k] = (1.0 - m_eff) * MC[k] + m_eff * MC_new[k];
            chi_hat[k] = (1.0 - m_eff) * chi_hat[k] + m_eff * chi_hat_new[k];
            MR[k] = (1.0 - m_eff) * MR[k] + m_eff * MR_new[k];
            MR22[k] = (1.0 - m_eff) * MR22[k] + m_eff * MR22_new[k];
        }
        if (it >= 2 && fmax(relM, relChi) < tol) { converged = 1; break; }
    }

    /* Recompute Cv0 and sig_PB once on converged MC, chi_hat so PB is self-consistent */
    solve_R(chi_hat, R, N, dt, zeta);
    memset(reM, 0, Nfft * sizeof(double)); memset(imM, 0, Nfft * sizeof(double));
    memset(reC, 0, Nfft * sizeof(double)); memset(imC, 0, Nfft * sizeof(double));
    reM[0] = MC[0];
    for (int n = 1; n <= N; n++) {
        double tap = (n > 0.9 * N) ? 0.5 * (1.0 + cos(M_PI * (n - 0.9 * N) / (0.1 * N))) : 1.0;
        reM[n] = MC[n] * tap; reM[Nfft - n] = MC[n] * tap;
    }
    fft_exec(&plan, reM, imM, 0);
    reC[0] = 0.5 * chi_hat[0];
    for (int n = 1; n <= N; n++) {
        double tap = (n > 0.9 * N) ? 0.5 * (1.0 + cos(M_PI * (n - 0.9 * N) / (0.1 * N))) : 1.0;
        reC[n] = ((n == N) ? 0.5 : 1.0) * chi_hat[n] * tap;
    }
    fft_exec(&plan, reC, imC, 0);
    double cv0_final = 0.0;
    for (int k = 0; k < Nfft; k++) {
        double mk = reM[k] * dt; if (mk < 0.0) mk = 0.0;
        double chr = zeta + dt * reC[k], chi = -dt * imC[k];
        cv0_final += 0.5 * mk / (chr * chr + chi * chi) / (Nfft * dt);
    }
    double sig_PB_final = 2.0 * zeta * cv0_final / v0;
    double int_ch_f = 0.5 * dt * (chi_hat[0] + chi_hat[N]);
    for (int n = 1; n < N; n++) int_ch_f += dt * chi_hat[n];
    zeta_eff = zeta + int_ch_f;
    double f0_hat = zeta_eff * v0;
    double sig_RF_exact = int_ch_f * v0;

    printf("# SUMMARY mode=%s phi=%.6f v0=%.8g T1=%.3f dt=%.5f M=%d it=%d conv=%d c=%.6f(%.6f) p=%.6f(%.6f) e=%.6f(%.6f) sig_dir=%.6f(%.6f) sig_MR=%.6f sig_PB=%.6f D_na=%.6f zeta_eff=%.6f f0_hat=%.6f sig_RF=%.6f chi_end=%.6f chi_end_f=%.4f mc_end_f=%.4f negSpec=%.2e minR=%.4f\n",
           mode == 0 ? "RF" : (mode == 1 ? "SH" : "AQRD_g2"),
           phi, v0, T1, dt, M, it_done, converged,
           c_obs, c_se, p_obs, p_se, e_obs, e_se, sig_dir, sig_se,
           sig_MR, sig_PB_final, D_na, zeta_eff, f0_hat, sig_RF_exact,
           chi_end, chi_end_frac, mc_end_frac, neg_spec_frac, min_R);

    if (dump) {
        FILE *fp = fopen(dump, "w");
        if (fp) {
            fprintf(fp, "# tau MC MR chi_hat MR22 chi22 R Cv Delta_na\n");
            for (int k = 0; k <= N; k++) {
                fprintf(fp, "%.6f %.8e %.8e %.8e %.8e %.8e %.8e %.8e %.8e\n",
                        k * dt, MC[k], MR[k], chi_hat[k], MR22[k], chi22[k], R[k], Cv[k], Delta_na[k]);
            }
            fclose(fp);
        }
    }

    free_fft_plan(&plan);
    free(chi_hat); free(MC); free(MR); free(MR22); free(chi22); free(R); free(Cv); free(Delta_na);
    free(chi_hat_new); free(MC_new); free(MR_new); free(MR22_new);
    free(reM); free(imM); free(reC); free(imC); free(SpecV); free(reV); free(imV);
    free(yfree); free(W); free(h); free(f); free(Hr); free(act_idx); free(perm_h); free(perm_g);
    return 0;
}
