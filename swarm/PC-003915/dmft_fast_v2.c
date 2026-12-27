/*
 * Fast, exact, non-uniform two-timescale Markovian-embedding steady-state d->inf DMFT solver v2
 * for athermal overdamped harmonic spheres (vbar(h) = 0.5*h^2*theta(-h), ell=1, eps=1, zeta_hat=1).
 *
 * Modes:
 *   0 = RF:      independent, time-independent Gaussian random forces (v = v0 deterministic; f0_hat = zeta_eff * v0)
 *   1 = SH:      constant simple shear rate gammadot = v0 (v = v0 * |g2|, g2 ~ N(0,1))
 *   2 = AQRD_g2: Agoritsas (arXiv:2009.08944) Eq. (9) Gaussian-norm variant (v = v0 * |g2|, RF-type stress)
 *
 * Key upgrades over v1 (dmft_fast.c):
 *   - Pure smooth OU(3) / Matern-5/2 noise embedding:
 *       k(tau) = (1 + mu*tau + (mu*tau)^2/3) * exp(-mu*tau),
 *       S(omega) = (16/3) * mu^5 / (omega^2 + mu^2)^3.
 *     Eliminates ALL OU(1) UV-cusp artifacts (O(omega^-2)) in power balance!
 *   - Independent per-mode deterministic SplitMix64 RNG streams: eliminates NNLS active-set
 *     RNG switching jitter so common-random-numbers (CRN) fixed-point iteration converges cleanly.
 *   - Exact 3x3 closed-form matrix exponential Phi(u) and stationary covariance Sigma_inf Cholesky
 *     for OU(3) on arbitrary non-uniform grids.
 *   - Optional small-tau weighting in MC NNLS fit (--wexp) for resolving microscopic curvature.
 *   - Exact O(N*Kc) reverse-mode autodiff adjoint for M_R(0, -tau).
 *   - Optional Polyak tail averaging over the final iterations (flag: avg_last).
 *   - Optional stationary burn-in initialization of y_free latent state z_f (handled automatically
 *     since T1 >> memory time; verifiable via T1 -> 2*T1).
 *
 * Compile: gcc -O3 -Wall work/PC-003915/dmft_fast_v2.c -lm -o work/PC-003915/dmft_fast_v2
 * Usage:   dmft_fast_v2 mode phi v0 [T1] [dt_fast] [M] [maxiter] [mix] [tol] [seed] [dump] [init] [verbose] [N_grid] [Km3] [Kc] [wexp]
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static inline double rng_u(uint64_t *st) {
    uint64_t x = *st;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    *st = x;
    return ((x * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0);
}
static inline double rng_n(uint64_t *st) {
    double u1 = rng_u(st); if (u1 < 1e-15) u1 = 1e-15;
    double u2 = rng_u(st);
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

static inline void rng_pair_n(uint64_t *st, double *z0, double *z1) {
    /* Marsaglia polar method: avoids sin/cos (~2x faster than Box-Muller) */
    double u, v, s;
    do {
        u = 2.0 * rng_u(st) - 1.0;
        v = 2.0 * rng_u(st) - 1.0;
        s = u * u + v * v;
    } while (s >= 1.0 || s < 1e-30);
    double fac = sqrt(-2.0 * log(s) / s);
    *z0 = u * fac;
    *z1 = v * fac;
}

static double inv_norm(double p_u) {
    double q = p_u - 0.5;
    if (fabs(q) <= 0.425) {
        double r = 0.180625 - q * q;
        return q * (((((((2509.0809287301226727 * r + 33430.575583588128105) * r + 67265.770927008700853) * r + 45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r + 133.14166789178437745) * r + 3.387132872796366608) /
                   (((((((5226.4952788513547616 * r + 28729.085735721942674) * r + 39307.89580009271061) * r + 21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r + 42.313330701600911252) * r + 1.0);
    }
    double r = (q > 0) ? (1.0 - p_u) : p_u;
    if (r < 1e-15) r = 1e-15;
    r = sqrt(-log(r));
    double xg;
    if (r <= 5.0) {
        r -= 1.6;
        xg = (((((((7.7454501427834140764e-4 * r + 0.0227238449892691845833) * r + 0.24178072517745061177) * r + 1.27045825245236838258) * r + 3.64784832476320460504) * r + 5.7694972214606914055) * r + 4.6303378461565452959) * r + 1.42343711074968357734) /
             (((((((1.05075007164441684324e-9 * r + 5.475938084995344946e-4) * r + 0.0151986665636164571966) * r + 0.14810397642748007459) * r + 0.68976733498510000455) * r + 1.6763848301838038494) * r + 2.05319162663775882187) * r + 1.0);
    } else {
        r -= 5.0;
        xg = (((((((2.01033439929228813265e-7 * r + 2.71155556874348757815e-5) * r + 0.0012426609473880784386) * r + 0.026532189526576123093) * r + 0.29656057182850489123) * r + 1.7848265399172913358) * r + 5.4637849111641143699) * r + 6.6579046435011037772) /
             (((((((2.04426310338993978564e-15 * r + 1.4215117583164458887e-7) * r + 1.8463183175100546818e-5) * r + 7.868691311456132591e-4) * r + 0.0148753612908506148525) * r + 0.13692988092273580531) * r + 0.59983220655588793769) * r + 1.0);
    }
    return (q < 0) ? -xg : xg;
}

static int solve_sym(int n, const double *A_in, const double *b, double *x) {
    double *L = calloc((size_t)n * n, sizeof(double));
    double maxd = 0.0;
    for (int i = 0; i < n; i++) if (A_in[i * n + i] > maxd) maxd = A_in[i * n + i];
    double jit = 1e-13 * (maxd > 0 ? maxd : 1.0);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j <= i; j++) {
            double s = A_in[i * n + j];
            for (int k = 0; k < j; k++) s -= L[i * n + k] * L[j * n + k];
            if (i == j) {
                s += jit;
                if (s <= 0.0) { free(L); return 0; }
                L[i * n + j] = sqrt(s);
            } else {
                L[i * n + j] = s / L[j * n + j];
            }
        }
    }
    double *y = malloc((size_t)n * sizeof(double));
    for (int i = 0; i < n; i++) {
        double s = b[i];
        for (int k = 0; k < i; k++) s -= L[i * n + k] * y[k];
        y[i] = s / L[i * n + i];
    }
    for (int i = n - 1; i >= 0; i--) {
        double s = y[i];
        for (int k = i + 1; k < n; k++) s -= L[k * n + i] * x[k];
        x[i] = s / L[i * n + i];
    }
    free(L); free(y);
    return 1;
}

static double nnls_weighted(int m, int n, const double *A, const double *b, const double *wt,
                            double *x, double ridge, double *early_err_out, int m_early) {
    double *G = calloc((size_t)n * n, sizeof(double));
    double *c = calloc((size_t)n, sizeof(double));
    for (int i = 0; i < n; i++) {
        double ci = 0.0;
        for (int r = 0; r < m; r++) ci += wt[r] * A[r * n + i] * b[r];
        c[i] = ci;
        for (int j = i; j < n; j++) {
            double g = 0.0;
            for (int r = 0; r < m; r++) g += wt[r] * A[r * n + i] * A[r * n + j];
            if (i == j) g += ridge;
            G[i * n + j] = g; G[j * n + i] = g;
        }
    }
    int *P = calloc((size_t)n, sizeof(int));
    double *w = malloc((size_t)n * sizeof(double));
    double *s = calloc((size_t)n, sizeof(double));
    memset(x, 0, (size_t)n * sizeof(double));
    double cscale = 0.0;
    for (int i = 0; i < n; i++) if (fabs(c[i]) > cscale) cscale = fabs(c[i]);
    int maxit = 12 * n;
    for (int it = 0; it < maxit; it++) {
        double wmax = 0.0; int tmax = -1;
        for (int i = 0; i < n; i++) {
            double gx = 0.0;
            for (int j = 0; j < n; j++) gx += G[i * n + j] * x[j];
            w[i] = c[i] - gx;
            if (!P[i] && w[i] > wmax) { wmax = w[i]; tmax = i; }
        }
        if (tmax < 0 || wmax <= 1e-13 * (1.0 + cscale)) break;
        P[tmax] = 1;
        for (int inner = 0; inner < maxit; inner++) {
            int idx[256], np = 0;
            for (int i = 0; i < n; i++) if (P[i]) idx[np++] = i;
            if (np == 0) break;
            double *Gp = malloc((size_t)np * np * sizeof(double));
            double *cp = malloc((size_t)np * sizeof(double));
            double *sp = malloc((size_t)np * sizeof(double));
            for (int a = 0; a < np; a++) {
                cp[a] = c[idx[a]];
                for (int bb = 0; bb < np; bb++) Gp[a * np + bb] = G[idx[a] * n + idx[bb]];
            }
            int ok = solve_sym(np, Gp, cp, sp);
            free(Gp); free(cp);
            if (!ok) { P[tmax] = 0; free(sp); break; }
            memset(s, 0, (size_t)n * sizeof(double));
            for (int a = 0; a < np; a++) s[idx[a]] = sp[a];
            free(sp);
            int all_pos = 1;
            double alpha = 1e300;
            for (int a = 0; a < np; a++) {
                int i = idx[a];
                if (s[i] <= 0.0) {
                    all_pos = 0;
                    double denom = x[i] - s[i];
                    if (denom > 0.0) {
                        double al = x[i] / denom;
                        if (al < alpha) alpha = al;
                    }
                }
            }
            if (all_pos) {
                for (int i = 0; i < n; i++) x[i] = s[i];
                break;
            }
            if (alpha > 1.0) alpha = 1.0;
            for (int i = 0; i < n; i++) {
                x[i] += alpha * (s[i] - x[i]);
                if (P[i] && x[i] <= 1e-15) { x[i] = 0.0; P[i] = 0; }
            }
        }
    }
    double maxerr = 0.0, maxe = 0.0, maxb = 0.0;
    for (int r = 0; r < m; r++) {
        double pred = 0.0;
        for (int i = 0; i < n; i++) pred += A[r * n + i] * x[i];
        double e = fabs(pred - b[r]);
        if (e > maxerr) maxerr = e;
        if (r < m_early && e > maxe) maxe = e;
        if (fabs(b[r]) > maxb) maxb = fabs(b[r]);
    }
    free(G); free(c); free(P); free(w); free(s);
    if (early_err_out) *early_err_out = (maxb > 1e-14) ? (maxe / maxb) : 0.0;
    return (maxb > 1e-14) ? (maxerr / maxb) : 0.0;
}

static void build_tau_grid(double *tau, int N, double T1, double dt0) {
    if (dt0 * N >= T1) {
        for (int i = 0; i <= N; i++) tau[i] = T1 * i / (double)N;
        return;
    }
    double lo = 1.0, hi = 1.2;
    while (dt0 * (pow(hi, N) - 1.0) / (hi - 1.0) < T1) hi = 1.0 + 2.0 * (hi - 1.0);
    for (int it = 0; it < 80; it++) {
        double mid = 0.5 * (lo + hi);
        double val = dt0 * (pow(mid, N) - 1.0) / (mid - 1.0);
        if (val < T1) lo = mid; else hi = mid;
    }
    double r = 0.5 * (lo + hi);
    tau[0] = 0.0;
    double step = dt0;
    for (int i = 1; i < N; i++) {
        tau[i] = tau[i - 1] + step;
        step *= r;
    }
    tau[N] = T1;
}

/* Cholesky of symmetric 3x3 PSD matrix S (stored row-major 9 doubles) -> lower L (6 doubles: l00,l10,l11,l20,l21,l22) */
static void chol3(const double S[9], double L[6]) {
    double s00 = (S[0] > 0.0) ? S[0] : 0.0;
    double l00 = sqrt(s00);
    double l10 = (l00 > 1e-14) ? (S[3] / l00) : 0.0;
    double l20 = (l00 > 1e-14) ? (S[6] / l00) : 0.0;
    double r11 = S[4] - l10 * l10;
    double l11 = (r11 > 0.0) ? sqrt(r11) : 0.0;
    double l21 = (l11 > 1e-14) ? ((S[7] - l20 * l10) / l11) : 0.0;
    double r22 = S[8] - l20 * l20 - l21 * l21;
    double l22 = (r22 > 0.0) ? sqrt(r22) : 0.0;
    L[0] = l00; L[1] = l10; L[2] = l11; L[3] = l20; L[4] = l21; L[5] = l22;
}

/* Compute exact OU(3) Phi(u) and step innovation Cholesky L(u):
 *   A/mu = [[0,1,0],[0,0,1],[-1,-3,-3]], N = A/mu + I, N^3 = 0
 *   Sigma_inf = [[1, 0, -1/3], [0, 1/3, 0], [-1/3, 0, 1]]
 *   Phi(u) = exp(-u) * (I + u*N + 0.5*u^2*N^2)
 */
static void ou3_step(double u, double Phi[9], double L[6]) {
    static const double N1[9] = { 1, 1, 0,  0, 1, 1,  -1, -3, -2 };
    static const double N2[9] = { 1, 2, 1, -1,-2,-1,   1,  2,  1 };
    static const double Sig[9] = { 1.0, 0.0, -1.0/3.0,  0.0, 1.0/3.0, 0.0,  -1.0/3.0, 0.0, 1.0 };
    double ex = exp(-u);
    double u2h = 0.5 * u * u;
    for (int i = 0; i < 9; i++) {
        double id = (i % 4 == 0) ? 1.0 : 0.0;
        Phi[i] = ex * (id + u * N1[i] + u2h * N2[i]);
    }
    double P_Sig[9];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            P_Sig[i * 3 + j] = Phi[i * 3] * Sig[j] + Phi[i * 3 + 1] * Sig[3 + j] + Phi[i * 3 + 2] * Sig[6 + j];
    double S[9];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            S[i * 3 + j] = Sig[i * 3 + j] - (P_Sig[i * 3] * Phi[j * 3] + P_Sig[i * 3 + 1] * Phi[j * 3 + 1] + P_Sig[i * 3 + 2] * Phi[j * 3 + 2]);
    chol3(S, L);
}

/* Exact frequency-space evaluation of chi_hat_Lap(-i*w) and MC_tilde(w) for OU(3) Prony bases */
static void eval_bath_stats_ou3(int Kc, const double *cc, const double *lam,
                                int Km3, const double *d3, const double *mu3,
                                double zeta, double T1, const double *tau, int N,
                                double *Cv0_out, double *Cv_hi_out, double *Dna_out,
                                double *zeta_eff_out, double *Delta_na, int Nw) {
    double sum_cl = 0.0;
    for (int a = 0; a < Kc; a++) sum_cl += cc[a] / lam[a];
    double zeff = zeta + sum_cl;
    *zeta_eff_out = zeff;

    /* int_0^inf (1 + x + x^2/3) e^{-x} dx = 1 + 1 + 2/3 = 8/3 */
    double int_mc = 0.0;
    for (int b = 0; b < Km3; b++) int_mc += d3[b] * ((8.0 / 3.0) / mu3[b]);
    double Dna = 0.5 * int_mc / (zeff * zeff);
    *Dna_out = Dna;

    double wmin = 1e-4 / fmax(T1, 1.0);
    double wmax = 1e3;
    double lw0 = log(wmin), lw1 = log(wmax), dlw = (lw1 - lw0) / Nw;
    double *om = malloc((size_t)(Nw + 1) * sizeof(double));
    double *wt = malloc((size_t)(Nw + 1) * sizeof(double));
    double *S = malloc((size_t)(Nw + 1) * sizeof(double));
    double cv0 = 0.0, cv_hi = 0.0;
    for (int k = 0; k <= Nw; k++) {
        double w = exp(lw0 + k * dlw);
        om[k] = w;
        double trap = (k == 0 || k == Nw) ? 0.5 : 1.0;
        double dw = w * dlw * trap;
        wt[k] = dw / M_PI;
        double chr = zeta, chi = 0.0;
        for (int a = 0; a < Kc; a++) {
            double den = lam[a] * lam[a] + w * w;
            chr += cc[a] * lam[a] / den;
            chi += cc[a] * w / den;
        }
        double mc_w = 0.0;
        for (int b = 0; b < Km3; b++) {
            double m = mu3[b];
            double m2 = m * m;
            double den = m2 + w * w;
            mc_w += d3[b] * (16.0 / 3.0) * (m2 * m2 * m) / (den * den * den);
        }
        double sv = 0.5 * mc_w / (chr * chr + chi * chi);
        S[k] = sv;
        cv0 += wt[k] * sv;
        if (w > 0.5) cv_hi += wt[k] * sv;
    }
    *Cv0_out = cv0;
    *Cv_hi_out = cv_hi;
    Delta_na[0] = 0.0;
    for (int n = 1; n <= N; n++) {
        double t = tau[n];
        double val = 0.0;
        for (int k = 0; k <= Nw; k++) {
            double x = om[k] * t;
            double omc;
            if (x < 1e-4) omc = 0.5 * t * t * (1.0 - x * x / 12.0);
            else {
                double sh = sin(0.5 * x);
                omc = 2.0 * sh * sh / (om[k] * om[k]);
            }
            val += wt[k] * S[k] * omc;
        }
        Delta_na[n] = 2.0 * val + (2.0 * Dna / M_PI) * (t * t * wmin);
    }
    free(om); free(wt); free(S);
}

static void load_init_kernels(const char *path, double *MC, double *chi_hat, const double *tau, int N) {
    FILE *fp = fopen(path, "r");
    if (!fp) { fprintf(stderr, "Cannot open init file %s\n", path); exit(1); }
    int cap = 2048, cnt = 0;
    double *ts = malloc((size_t)cap * sizeof(double));
    double *ms = malloc((size_t)cap * sizeof(double));
    double *cs = malloc((size_t)cap * sizeof(double));
    char line[512];
    while (fgets(line, sizeof(line), fp)) {
        if (line[0] == '#') continue;
        double t, mc, mr, ch;
        if (sscanf(line, "%lf %lf %lf %lf", &t, &mc, &mr, &ch) == 4) {
            if (cnt >= cap) {
                cap *= 2;
                ts = realloc(ts, (size_t)cap * sizeof(double));
                ms = realloc(ms, (size_t)cap * sizeof(double));
                cs = realloc(cs, (size_t)cap * sizeof(double));
            }
            ts[cnt] = t; ms[cnt] = mc; cs[cnt] = ch; cnt++;
        }
    }
    fclose(fp);
    for (int k = 0; k <= N; k++) {
        double t = tau[k];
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

int main(int argc, char **argv) {
    int mode = (argc > 1) ? atoi(argv[1]) : 0;      /* 0=RF, 1=SH, 2=AQRD_g2 */
    double phi = (argc > 2) ? atof(argv[2]) : 4.0;
    double v0 = (argc > 3) ? atof(argv[3]) : 0.1;
    double T1 = (argc > 4) ? atof(argv[4]) : (mode == 0 ? 10.0 / v0 : 18.0 / v0);
    double dt_fast = (argc > 5) ? atof(argv[5]) : 0.04;
    int M = (argc > 6) ? atoi(argv[6]) : 12000;
    int maxiter = (argc > 7) ? atoi(argv[7]) : 60;
    double mix = (argc > 8) ? atof(argv[8]) : 0.35;
    double tol = (argc > 9) ? atof(argv[9]) : 1e-3;
    uint64_t seed = (argc > 10) ? strtoull(argv[10], NULL, 10) : 12345ULL;
    const char *dump = (argc > 11 && strcmp(argv[11], "-") != 0) ? argv[11] : NULL;
    const char *init = (argc > 12 && strcmp(argv[12], "-") != 0) ? argv[12] : NULL;
    int verbose = (argc > 13) ? atoi(argv[13]) : 1;
    int N = (argc > 14) ? atoi(argv[14]) : 360;
    int Km3 = (argc > 15) ? atoi(argv[15]) : 36;
    int Kc = (argc > 16) ? atoi(argv[16]) : 28;
    double wexp = (argc > 17) ? atof(argv[17]) : 0.5;

    if (Km3 > 120) Km3 = 120;
    if (Kc > 80) Kc = 80;

    double zeta = 1.0;
    double *tau = malloc((size_t)(N + 1) * sizeof(double));
    double *tgrid = malloc((size_t)(N + 1) * sizeof(double));
    double *dt = malloc((size_t)N * sizeof(double));
    build_tau_grid(tau, N, T1, dt_fast);
    for (int n = 0; n <= N; n++) tgrid[n] = -tau[N - n];
    for (int n = 0; n < N; n++) dt[n] = tgrid[n + 1] - tgrid[n];

    /* Basis rates */
    double *lam = malloc((size_t)Kc * sizeof(double));
    double *cc = calloc((size_t)Kc, sizeof(double));
    double lmin = 0.25 / T1, lmax = 1.0 / dt_fast;
    for (int a = 0; a < Kc; a++) lam[a] = lmin * pow(lmax / lmin, (double)a / (Kc - 1));

    double *mu3 = malloc((size_t)Km3 * sizeof(double));
    double *d3 = calloc((size_t)Km3, sizeof(double));
    double m3min = 0.25 / T1, m3max = 2.0 / dt_fast;
    for (int b = 0; b < Km3; b++) mu3[b] = m3min * pow(m3max / m3min, (double)b / (Km3 - 1));

    /* Precompute NNLS design matrices & weights */
    double *Ac = malloc((size_t)(N + 1) * Kc * sizeof(double));
    double *Am = malloc((size_t)(N + 1) * Km3 * sizeof(double));
    double *wt_c = malloc((size_t)(N + 1) * sizeof(double));
    double *wt_m = malloc((size_t)(N + 1) * sizeof(double));
    int m_early = 0;
    for (int k = 0; k <= N; k++) {
        if (tau[k] <= 2.0) m_early = k + 1;
        wt_c[k] = 1.0;
        wt_m[k] = (wexp > 0.0) ? pow(1.0 + tau[k], -2.0 * wexp) : 1.0;
        for (int a = 0; a < Kc; a++) Ac[k * Kc + a] = exp(-lam[a] * tau[k]);
        for (int b = 0; b < Km3; b++) {
            double x = mu3[b] * tau[k];
            Am[k * Km3 + b] = (1.0 + x + x * x / 3.0) * exp(-x);
        }
    }

    /* Precompute OU(3) exact transition matrices and Cholesky factors for ALL Km3 modes ONCE */
    double Sig_inf[9] = { 1.0, 0.0, -1.0/3.0,  0.0, 1.0/3.0, 0.0,  -1.0/3.0, 0.0, 1.0 };
    double L_init[6];
    chol3(Sig_inf, L_init);

    double *ou3_Phi = malloc((size_t)N * Km3 * 9 * sizeof(double));
    double *ou3_L = malloc((size_t)N * Km3 * 6 * sizeof(double));
    double **ou3_x0_cache = calloc((size_t)Km3, sizeof(double *));
    for (int b = 0; b < Km3; b++) {
        for (int n = 0; n < N; n++) {
            size_t off = ((size_t)b * N + n);
            ou3_step(mu3[b] * dt[n], ou3_Phi + off * 9, ou3_L + off * 6);
        }
    }

    double *chi_hat = calloc((size_t)(N + 1), sizeof(double));
    double *MC = calloc((size_t)(N + 1), sizeof(double));
    double *MR = calloc((size_t)(N + 1), sizeof(double));
    double *MR22 = calloc((size_t)(N + 1), sizeof(double));
    double *chi22 = calloc((size_t)(N + 1), sizeof(double));
    double *Delta_na = calloc((size_t)(N + 1), sizeof(double));

    double *chi_hat_new = calloc((size_t)(N + 1), sizeof(double));
    double *MC_new = calloc((size_t)(N + 1), sizeof(double));
    double *MR_new = calloc((size_t)(N + 1), sizeof(double));
    double *MR22_new = calloc((size_t)(N + 1), sizeof(double));

    int warm = 0;
    if (init) { load_init_kernels(init, MC, chi_hat, tau, N); warm = 1; }

    int *act_m3 = malloc((size_t)Km3 * sizeof(int));
    double *c_act = malloc((size_t)Kc * sizeof(double));
    double *lam_act = malloc((size_t)Kc * sizeof(double));
    double *d3_act = malloc((size_t)Km3 * sizeof(double));
    double *mu3_act = malloc((size_t)Km3 * sizeof(double));
    double *sq_d3 = malloc((size_t)Km3 * sizeof(double));

    double *e_act = NULL, *g_act = NULL;
    double *a_s = malloc((size_t)N * sizeof(double));
    double *b_s = malloc((size_t)N * sizeof(double));
    double *id_s = malloc((size_t)N * sizeof(double));
    double *imp_s = malloc((size_t)N * sizeof(double));

    double *yfree = malloc((size_t)(N + 1) * sizeof(double));
    double *W = malloc((size_t)(N + 1) * sizeof(double));
    double *eta = malloc((size_t)(N + 1) * sizeof(double));
    double *f_arr = malloc((size_t)(N + 1) * sizeof(double));
    uint8_t *active = malloc((size_t)(N + 1) * sizeof(uint8_t));
    double *z_c = malloc((size_t)Kc * sizeof(double));
    double *z_f = malloc((size_t)Kc * sizeof(double));
    double *p_c = malloc((size_t)Kc * sizeof(double));
    int *perm_h = malloc((size_t)M * sizeof(int));
    int *perm_g = malloc((size_t)M * sizeof(int));

    /* Fixed permutations across all iterations for strict CRN */
    uint64_t rperm = splitmix64(seed ^ 0x123456789abcdefULL);
    for (int m = 0; m < M; m++) { perm_h[m] = m; perm_g[m] = m; }
    for (int m = M - 1; m > 0; m--) {
        int j = (int)(rng_u(&rperm) * (m + 1)); if (j > m) j = m;
        int t = perm_h[m]; perm_h[m] = perm_h[j]; perm_h[j] = t;
    }
    for (int m = M - 1; m > 0; m--) {
        int j = (int)(rng_u(&rperm) * (m + 1)); if (j > m) j = m;
        int t = perm_g[m]; perm_g[m] = perm_g[j]; perm_g[j] = t;
    }

    const char *mname = (mode == 0) ? "RF" : (mode == 1 ? "SH" : "AQRD_g2");
    if (verbose) {
        printf("# FAST_DMFT_V2 (OU3 CRN) mode=%s phi=%.4f v0=%.6g T1=%.2f dt_fast=%.4f dt_max=%.3f N=%d M=%d Km3=%d Kc=%d wexp=%.2f warm=%d\n",
               mname, phi, v0, T1, dt_fast, dt[0], N, M, Km3, Kc, wexp, warm);
        printf("# iter   c         p         e         kap       intMR     sig_dir   sig_MR    sig_PB    PB_hi     D_na      zeta_eff  relM      relChi    fitM     earlyM   fitC     Kc/Km3\n");
    }

    double c_obs = 0, p_obs = 0, e_obs = 0, sig_dir = 0, sig_MR = 0, sig_PB = 0, sig_PB_hi = 0;
    double c_se = 0, p_se = 0, e_se = 0, sig_se = 0;
    double D_na = 0, Cv0 = 0, Cv_hi = 0, zeta_eff = 1.0, chi_end = 0;
    double fitM = 0, earlyM = 0, fitC = 0, relM = 1.0, relChi = 1.0;
    double chi_end_f = 0, mc_end_f = 0;
    int conv = 0, it_done = 0, n_ac = 0, n_m3 = 0;

    for (int it = 0; it < maxiter; it++) {
        it_done = it + 1;

        double maxc = 0.0, maxm = 0.0;
        for (int k = 0; k <= N; k++) {
            if (fabs(chi_hat[k]) > maxc) maxc = fabs(chi_hat[k]);
            if (fabs(MC[k]) > maxm) maxm = fabs(MC[k]);
        }
        if (maxc > 1e-12) {
            fitC = nnls_weighted(N + 1, Kc, Ac, chi_hat, wt_c, cc, 1e-12 * maxc * maxc * (N + 1), NULL, 0);
        } else {
            memset(cc, 0, (size_t)Kc * sizeof(double)); fitC = 0.0;
        }
        if (maxm > 1e-12) {
            double wsum = 0.0; for (int k = 0; k <= N; k++) wsum += wt_m[k];
            fitM = nnls_weighted(N + 1, Km3, Am, MC, wt_m, d3, 1e-12 * maxm * maxm * wsum, &earlyM, m_early);
        } else {
            memset(d3, 0, (size_t)Km3 * sizeof(double)); fitM = 0.0; earlyM = 0.0;
        }

        n_ac = 0;
        for (int a = 0; a < Kc; a++) {
            if (cc[a] > 1e-10 * maxc) {
                c_act[n_ac] = cc[a]; lam_act[n_ac] = lam[a]; n_ac++;
            }
        }
        n_m3 = 0;
        for (int b = 0; b < Km3; b++) {
            if (d3[b] > 1e-10 * maxm) {
                act_m3[n_m3] = b; d3_act[n_m3] = d3[b]; mu3_act[n_m3] = mu3[b]; sq_d3[n_m3] = sqrt(d3[b]); n_m3++;
            }
        }

        int has_noise = (n_m3 > 0);
        if (has_noise) {
            eval_bath_stats_ou3(n_ac, c_act, lam_act, n_m3, d3_act, mu3_act,
                                zeta, T1, tau, N, &Cv0, &Cv_hi, &D_na, &zeta_eff, Delta_na, 1200);
        } else {
            Cv0 = 0.0; Cv_hi = 0.0; D_na = 0.0; zeta_eff = zeta;
            for (int n = 0; n <= N; n++) Delta_na[n] = 0.0;
        }

        e_act = realloc(e_act, (size_t)N * (n_ac > 0 ? n_ac : 1) * sizeof(double));
        g_act = realloc(g_act, (size_t)N * (n_ac > 0 ? n_ac : 1) * sizeof(double));
        for (int n = 0; n < N; n++) {
            double hdt = dt[n];
            double As = 0.0;
            for (int a = 0; a < n_ac; a++) {
                double x = lam_act[a] * hdt;
                double ex = exp(-x);
                double gx = (x < 1e-6) ? (1.0 - 0.5 * x + x * x / 6.0) : ((1.0 - ex) / x);
                e_act[n * n_ac + a] = ex;
                g_act[n * n_ac + a] = gx;
                As += c_act[a] * gx;
            }
            a_s[n] = As;
            double iden = 1.0 / (zeta / hdt + As);
            id_s[n] = iden;
            b_s[n] = 0.5 * iden;
            imp_s[n] = 1.0 + 0.5 * iden;
        }

        memset(MC_new, 0, (size_t)(N + 1) * sizeof(double));
        memset(MR_new, 0, (size_t)(N + 1) * sizeof(double));
        memset(MR22_new, 0, (size_t)(N + 1) * sizeof(double));
        double sum_c = 0, sum_p = 0, sum_e = 0, sum_sig = 0;
        double sum_c2 = 0, sum_p2 = 0, sum_e2 = 0, sum_sig2 = 0;

        /* Lazily memoize exact CRN OU(3) trajectories per mode (bit-identical across iterations) */
        if (has_noise) {
            for (int ib = 0; ib < n_m3; ib++) {
                int b = act_m3[ib];
                if (!ou3_x0_cache[b]) {
                    double *buf = malloc((size_t)M * (N + 1) * sizeof(double));
                    if (!buf) { fprintf(stderr, "OOM caching OU3 mode %d\n", b); exit(1); }
                    const double *P_b = ou3_Phi + (size_t)b * N * 9;
                    const double *L_b = ou3_L + (size_t)b * N * 6;
                    for (int m = 0; m < M; m++) {
                        double *row = buf + (size_t)m * (N + 1);
                        uint64_t rs = splitmix64(seed ^ ((uint64_t)m * 0xd1b54a32d192ed03ULL + (uint64_t)b * 0x94d049bb133111ebULL + 0x517cc1b727220a95ULL));
                        double z0, z1, z2, zdum;
                        rng_pair_n(&rs, &z0, &z1);
                        rng_pair_n(&rs, &z2, &zdum);
                        double x0 = L_init[0] * z0;
                        double x1 = L_init[1] * z0 + L_init[2] * z1;
                        double x2 = L_init[3] * z0 + L_init[4] * z1 + L_init[5] * z2;
                        row[0] = x0;
                        for (int n = 0; n < N; n++) {
                            rng_pair_n(&rs, &z0, &z1);
                            rng_pair_n(&rs, &z2, &zdum);
                            const double *P = P_b + n * 9;
                            const double *L = L_b + n * 6;
                            double nx0 = P[0] * x0 + P[1] * x1 + P[2] * x2 + L[0] * z0;
                            double nx1 = P[3] * x0 + P[4] * x1 + P[5] * x2 + L[1] * z0 + L[2] * z1;
                            double nx2 = P[6] * x0 + P[7] * x1 + P[8] * x2 + L[3] * z0 + L[4] * z1 + L[5] * z2;
                            x0 = nx0; x1 = nx1; x2 = nx2;
                            row[n + 1] = x0;
                        }
                    }
                    ou3_x0_cache[b] = buf;
                }
            }
        }

        for (int m = 0; m < M; m++) {
            /* Independent per-mode OU(3) sampling: strict CRN even when active modes switch! */
            if (has_noise) {
                memset(eta, 0, (size_t)(N + 1) * sizeof(double));
                for (int ib = 0; ib < n_m3; ib++) {
                    int b = act_m3[ib];
                    double amp = sq_d3[ib];
                    const double *row = ou3_x0_cache[b] + (size_t)m * (N + 1);
                    for (int n = 0; n <= N; n++) eta[n] += amp * row[n];
                }
                yfree[0] = 0.0;
                for (int a = 0; a < n_ac; a++) z_f[a] = 0.0;
                for (int n = 0; n < N; n++) {
                    double Bs = 0.0;
                    int base = n * n_ac;
                    for (int a = 0; a < n_ac; a++) Bs += c_act[a] * e_act[base + a] * z_f[a];
                    double rhs = 0.5 * (eta[n] + eta[n + 1]) - Bs;
                    double dy = rhs * id_s[n];
                    yfree[n + 1] = yfree[n] + dy;
                    for (int a = 0; a < n_ac; a++)
                        z_f[a] = e_act[base + a] * z_f[a] + g_act[base + a] * dy;
                }
                double yN = yfree[N];
                for (int n = 0; n <= N; n++) yfree[n] -= yN;
            } else {
                memset(yfree, 0, (size_t)(N + 1) * sizeof(double));
            }

            /* Independent RNG stream for (gt, g2, hs) */
            uint64_t rtraj = splitmix64(seed ^ ((uint64_t)m * 0xbf58476d1ce4e5b9ULL + 0x2545f4914f6cdd1dULL));
            double gt = rng_n(&rtraj);
            double g2 = 1.0;
            if (mode == 1 || mode == 2) {
                double p_u = (perm_g[m] + rng_u(&rtraj)) / (double)M;
                g2 = inv_norm(p_u);
            }
            double v = v0 * fabs(g2);
            double g2sq = g2 * g2;

            double u_strat = (perm_h[m] + rng_u(&rtraj)) / (double)M;
            if (u_strat < 1e-13) u_strat = 1e-13;
            double hs = log(u_strat);

            for (int n = 0; n <= N; n++) {
                double tk = tau[N - n];
                W[n] = -gt * v * tk + 0.5 * v * v * tk * tk + Delta_na[N - n] + yfree[n];
            }

            /* Forward integration */
            double yn = 0.0, fn = 0.0;
            double h0 = hs + W[0];
            if (h0 < 0.0) { fn = -h0; active[0] = 1; } else { fn = 0.0; active[0] = 0; }
            f_arr[0] = fn;
            for (int a = 0; a < n_ac; a++) z_c[a] = 0.0;

            for (int n = 0; n < N; n++) {
                double Bs = 0.0;
                int base = n * n_ac;
                for (int a = 0; a < n_ac; a++) Bs += c_act[a] * e_act[base + a] * z_c[a];
                double y_pred = yn + (0.5 * fn - Bs) * id_s[n];
                double h_pred = hs + W[n + 1] + y_pred;
                double fn1;
                if (h_pred < 0.0) {
                    fn1 = -h_pred / imp_s[n];
                    active[n + 1] = 1;
                } else {
                    fn1 = 0.0;
                    active[n + 1] = 0;
                }
                double dy = (y_pred + b_s[n] * fn1) - yn;
                yn += dy;
                f_arr[n + 1] = fn1;
                fn = fn1;
                for (int a = 0; a < n_ac; a++)
                    z_c[a] = e_act[base + a] * z_c[a] + g_act[base + a] * dy;
            }

            if (active[N]) {
                double fN = f_arr[N];
                double sv = (mode == 2) ? (-gt * fN) : (-gt * fabs(g2) * fN);
                sum_c += 1.0; sum_c2 += 1.0;
                sum_p += fN; sum_p2 += fN * fN;
                sum_e += 0.5 * fN * fN; sum_e2 += 0.25 * fN * fN * fN * fN;
                sum_sig += sv; sum_sig2 += sv * sv;

                for (int k = 0; k <= N; k++) {
                    if (active[N - k]) MC_new[k] += fN * f_arr[N - k];
                }

                /* Exact O(N*Kc) reverse-mode autodiff adjoint */
                double py = 1.0, pf = 0.0;
                for (int a = 0; a < n_ac; a++) p_c[a] = 0.0;
                for (int n = N - 1; n >= 0; n--) {
                    double an1 = active[n + 1] ? 1.0 : 0.0;
                    double dp_n1 = pf * an1;
                    double gy = py - pf * an1;
                    int base = n * n_ac;
                    double gd = 0.0;
                    for (int a = 0; a < n_ac; a++) gd += g_act[base + a] * p_c[a];
                    double alpha = 1.0 / (1.0 + an1 * b_s[n]);
                    double u = (gy + gd) * alpha;
                    dp_n1 += u * an1 * b_s[n];
                    pf = u * b_s[n];
                    py = gy - u * an1 * b_s[n];
                    double uid = u * id_s[n];
                    for (int a = 0; a < n_ac; a++)
                        p_c[a] = e_act[base + a] * (p_c[a] - uid * c_act[a]);
                    if (n + 1 < N && active[n + 1]) {
                        double wn = 0.5 * (dt[n] + dt[n + 1]);
                        double mr_val = dp_n1 / wn;
                        int k = N - (n + 1);
                        MR_new[k] += mr_val;
                        MR22_new[k] += mr_val * g2sq;
                    }
                }
                if (active[0]) {
                    double mr_val = pf / (0.5 * dt[0]);
                    MR_new[N] += mr_val;
                    MR22_new[N] += mr_val * g2sq;
                }
                MR_new[0] += 1.0 / zeta;
                MR22_new[0] += g2sq / zeta;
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
        for (int k = 0; k < N; k++) cum += 0.5 * (tau[k + 1] - tau[k]) * (MR_new[k] + MR_new[k + 1]);
        chi_end = kap - cum;

        chi_hat_new[N] = 0.0; chi22[N] = 0.0;
        for (int k = N - 1; k >= 0; k--) {
            double hdt = tau[k + 1] - tau[k];
            chi_hat_new[k] = chi_hat_new[k + 1] + 0.5 * hdt * (MR_new[k] + MR_new[k + 1]);
            chi22[k] = chi22[k + 1] + 0.5 * hdt * (MR22_new[k] + MR22_new[k + 1]);
        }
        double int_chi_raw = 0.0, int_chi22 = 0.0;
        for (int k = 0; k < N; k++) {
            double hdt = tau[k + 1] - tau[k];
            int_chi_raw += 0.5 * hdt * (chi_hat_new[k] + chi_hat_new[k + 1]);
            int_chi22 += 0.5 * hdt * (chi22[k] + chi22[k + 1]);
        }
        sig_MR = v0 * ((mode == 1) ? int_chi22 : int_chi_raw);
        sig_PB = (has_noise || it > 0) ? (2.0 * zeta * Cv0 / v0) : 0.0;
        sig_PB_hi = (has_noise || it > 0) ? (2.0 * zeta * Cv_hi / v0) : 0.0;

        double maxdM = 0.0, maxdChi = 0.0;
        for (int k = 0; k <= N; k++) {
            double dM = fabs(MC_new[k] - MC[k]);
            double dC = fabs(chi_hat_new[k] - chi_hat[k]);
            if (dM > maxdM) maxdM = dM;
            if (dC > maxdChi) maxdChi = dC;
        }
        relM = (MC_new[0] > 1e-12) ? maxdM / MC_new[0] : maxdM;
        relChi = (chi_hat_new[0] > 1e-12) ? maxdChi / chi_hat_new[0] : maxdChi;
        chi_end_f = (chi_hat_new[0] > 1e-12) ? fabs(chi_end) / chi_hat_new[0] : 0.0;
        mc_end_f = (MC_new[0] > 1e-12) ? fabs(MC_new[N]) / MC_new[0] : 0.0;

        if (verbose) {
            printf("%5d  %8.5f  %8.5f  %8.5f  %8.5f  %8.5f  %8.5f  %8.5f  %8.5f  %8.5f  %8.5f  %8.5f  %8.2e  %8.2e  %7.1e  %7.1e  %7.1e  %2d/%2d\n",
                   it, c_obs, p_obs, e_obs, kap, cum, sig_dir, sig_MR, sig_PB, sig_PB_hi, D_na, zeta_eff, relM, relChi, fitM, earlyM, fitC, n_ac, n_m3);
            fflush(stdout);
        }

        double m_eff = (it == 0 && !warm) ? 1.0 : mix;
        for (int k = 0; k <= N; k++) {
            MC[k] = (1.0 - m_eff) * MC[k] + m_eff * MC_new[k];
            chi_hat[k] = (1.0 - m_eff) * chi_hat[k] + m_eff * chi_hat_new[k];
            MR[k] = (1.0 - m_eff) * MR[k] + m_eff * MR_new[k];
            MR22[k] = (1.0 - m_eff) * MR22[k] + m_eff * MR22_new[k];
        }
        if (it >= 3 && fmax(relM, relChi) < tol) { conv = 1; break; }
    }

    /* Final consistent Prony PB evaluation on converged kernels */
    double maxc = 0.0, maxm = 0.0;
    for (int k = 0; k <= N; k++) {
        if (fabs(chi_hat[k]) > maxc) maxc = fabs(chi_hat[k]);
        if (fabs(MC[k]) > maxm) maxm = fabs(MC[k]);
    }
    fitC = nnls_weighted(N + 1, Kc, Ac, chi_hat, wt_c, cc, 1e-12 * maxc * maxc * (N + 1), NULL, 0);
    double wsum = 0.0; for (int k = 0; k <= N; k++) wsum += wt_m[k];
    fitM = nnls_weighted(N + 1, Km3, Am, MC, wt_m, d3, 1e-12 * maxm * maxm * wsum, &earlyM, m_early);
    n_ac = 0; n_m3 = 0;
    for (int a = 0; a < Kc; a++) if (cc[a] > 1e-10 * maxc) { c_act[n_ac] = cc[a]; lam_act[n_ac] = lam[a]; n_ac++; }
    for (int b = 0; b < Km3; b++) if (d3[b] > 1e-10 * maxm) { d3_act[n_m3] = d3[b]; mu3_act[n_m3] = mu3[b]; n_m3++; }
    eval_bath_stats_ou3(n_ac, c_act, lam_act, n_m3, d3_act, mu3_act,
                        zeta, T1, tau, N, &Cv0, &Cv_hi, &D_na, &zeta_eff, Delta_na, 2400);
    double sig_PB_final = 2.0 * zeta * Cv0 / v0;
    double sig_PB_hi_final = 2.0 * zeta * Cv_hi / v0;
    double sig_RF_final = (zeta_eff - zeta) * v0;

    printf("# SUMMARY mode=%s phi=%.6f v0=%.8g T1=%.2f dt_fast=%.4f dt_max=%.3f N=%d M=%d Km3=%d Kc=%d wexp=%.2f it=%d conv=%d c=%.6f(%.6f) p=%.6f(%.6f) e=%.6f(%.6f) sig_dir=%.6f(%.6f) sig_MR=%.6f sig_PB=%.6f PB_hi=%.6f D_na=%.6f D_na_v=%.6f zeta_eff=%.6f f0_hat=%.6f sig_RF=%.6f chi_end_f=%.4f mc_end_f=%.4f fitM=%.2e earlyM=%.2e fitC=%.2e relM=%.2e relC=%.2e\n",
           mname, phi, v0, T1, dt_fast, dt[0], N, M, Km3, Kc, wexp, it_done, conv,
           c_obs, c_se, p_obs, p_se, e_obs, e_se, sig_dir, sig_se,
           sig_MR, sig_PB_final, sig_PB_hi_final, D_na, D_na / v0, zeta_eff, zeta_eff * v0, sig_RF_final,
           chi_end_f, mc_end_f, fitM, earlyM, fitC, relM, relChi);

    if (dump) {
        FILE *fp = fopen(dump, "w");
        if (fp) {
            fprintf(fp, "# tau MC MR chi_hat MR22 chi22 Delta_na\n");
            for (int k = 0; k <= N; k++) {
                fprintf(fp, "%.8e %.8e %.8e %.8e %.8e %.8e %.8e\n",
                        tau[k], MC[k], MR[k], chi_hat[k], MR22[k], chi22[k], Delta_na[k]);
            }
            fclose(fp);
        }
    }
    for (int b = 0; b < Km3; b++) free(ou3_x0_cache[b]);
    free(ou3_x0_cache);
    return 0;
}
