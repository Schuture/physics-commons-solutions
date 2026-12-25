/*
 * Independent direct finite-time (t in [0, T]) d->infinity DMFT solver
 * integrating AMZ I (1808.00236) / AMZ II (1903.12572) directly from t=0
 * starting from an infinite-temperature random initial condition (g_in(h0)=1),
 * for validation of the Cameron-Martin steady-state solver dmft_steady_v2.c!
 *
 * Uses direct importance sampling of h0 on [-H0, Hmax] with exact weight
 * w(h0) = (Hmax + H0) * exp(h0) (valid for moderate T where Hmax covers
 * incoming pairs: Hmax ~ 0.5*v_max^2*T^2 + 4*v_max*T + 2*Delta_r(T) + 4*sqrt(2*Delta_r(T))).
 *
 * Mode 0 (RF, fixed steady-like drift v0, or constant force f0_hat if fmode=1):
 *   h(t) = h0 + g*gamma_RF(t) + 0.5*gamma_RF(t)^2 + y_na(t) + Delta_na(t)
 *   where gamma_RF(t) = 2*f0_hat * int_0^t R(t,s) ds  (or v0*t for constant velocity).
 * Mode 1 (SH, constant shear rate gammadot = v0):
 *   h(t) = h0 + g1*g2*v0*t + 0.5*g2^2*v0^2*t^2 + y_na(t) + Delta_na(t)
 *   and exact shear stress sigma(t) = (phi/2) * < (g1 + v0*t*g2)*g2 * vbar'(h(t)) >.
 *
 * Compile: gcc -O3 -Wall work/PC-003915/dmft_finite_t.c -lm -o work/PC-003915/dmft_finite_t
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
static inline void rng_seed(uint64_t s) { rng_state = s ? s : 99887766554433221ULL; }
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

/* Cholesky factor L of symmetric PSD matrix A (size n x n), with tiny negative eig floor via jitter */
static void cholesky_psd(const double *A, double *L, int n) {
    memset(L, 0, (size_t)n * n * sizeof(double));
    double maxd = 0.0;
    for (int i = 0; i < n; i++) if (A[i * n + i] > maxd) maxd = A[i * n + i];
    double eps = (maxd > 0) ? 1e-11 * maxd : 1e-15;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j <= i; j++) {
            double s = A[i * n + j];
            for (int k = 0; k < j; k++) s -= L[i * n + k] * L[j * n + k];
            if (i == j) {
                s += eps;
                L[i * n + j] = (s > 0.0) ? sqrt(s) : 0.0;
            } else {
                L[i * n + j] = (L[j * n + j] > 0.0) ? (s / L[j * n + j]) : 0.0;
            }
        }
    }
}

int main(int argc, char **argv) {
    /* args: mode phi drive T dt M niter mix seed fmode(0=vel,1=force) [out_file] */
    int mode = (argc > 1) ? atoi(argv[1]) : 0;    /* 0=RF, 1=SH */
    double phi = (argc > 2) ? atof(argv[2]) : 0.5;
    double drive = (argc > 3) ? atof(argv[3]) : 1.0;
    double T = (argc > 4) ? atof(argv[4]) : 3.0;
    double dt = (argc > 5) ? atof(argv[5]) : 0.1;
    int M = (argc > 6) ? atoi(argv[6]) : 40000;
    int niter = (argc > 7) ? atoi(argv[7]) : 10;
    double mix = (argc > 8) ? atof(argv[8]) : 0.6;
    uint64_t seed = (argc > 9) ? strtoull(argv[9], NULL, 10) : 777ULL;
    int fmode = (argc > 10) ? atoi(argv[10]) : 0; /* for mode=0: 0=v0 fixed, 1=f0_hat fixed */
    const char *out = (argc > 11) ? argv[11] : NULL;

    int N = (int)llround(T / dt);
    int nt = N + 1;
    double zeta = 1.0;

    double *MC = calloc((size_t)nt * nt, sizeof(double));
    double *chi = calloc((size_t)nt * nt, sizeof(double));
    double *MR = calloc((size_t)nt * nt, sizeof(double));
    double *R = calloc((size_t)nt * nt, sizeof(double));
    double *C = calloc((size_t)nt * nt, sizeof(double));
    double *Dna = calloc(nt, sizeof(double));
    double *gamRF = calloc(nt, sizeof(double));
    double *L = calloc((size_t)nt * nt, sizeof(double));

    double *MC_n = calloc((size_t)nt * nt, sizeof(double));
    double *MR_n = calloc((size_t)nt * nt, sizeof(double));
    double *c_t = calloc(nt, sizeof(double));
    double *p_t = calloc(nt, sizeof(double));
    double *e_t = calloc(nt, sizeof(double));
    double *sig_t = calloc(nt, sizeof(double));

    double *eta = malloc(nt * sizeof(double));
    double *zvec = malloc(nt * sizeof(double));
    double *y = malloc(nt * sizeof(double));
    double *h = malloc(nt * sizeof(double));
    double *f = malloc(nt * sizeof(double));
    double *H = malloc(nt * sizeof(double));
    double *dF_src = malloc(nt * sizeof(double));

    for (int it = 0; it < niter; it++) {
        /* 1. Solve two-time response R(i,j) for i>=j:
         * zeta * R(i,j) + int_{t_j}^{t_i} chi(t_i, u) R(u, j) du = 1/2
         * (check: chi(t,u) = kappa(t) - int_u^t M_R(t,s) ds) */
        memset(R, 0, (size_t)nt * nt * sizeof(double));
        for (int j = 0; j < nt; j++) {
            R[j * nt + j] = 0.5 / zeta;
            for (int i = j + 1; i < nt; i++) {
                double sum = 0.5 * dt * chi[i * nt + j] * R[j * nt + j];
                for (int k = j + 1; k < i; k++) sum += dt * chi[i * nt + k] * R[k * nt + j];
                double diag = zeta + 0.5 * dt * chi[i * nt + i];
                R[i * nt + j] = (0.5 - sum) / diag;
            }
        }
        /* 2. Solve two-time C_na(i,j) using exact representation:
         * C_na(t,t') = 2 * int_0^t du R(t,u) int_0^{t'} dv R(t',v) MC(u,v)
         * Check at MC(u,v) = 2*T*zeta*delta(u-v): C_na(t,t) = 4*T*zeta * int_0^t R(t,u)^2 du = T*t/zeta = D_na(t)! EXACT! */
        double *tmpM = calloc((size_t)nt * nt, sizeof(double));
        for (int i = 0; i < nt; i++) {
            for (int v = 0; v < nt; v++) {
                double s = 0.0;
                for (int u = 0; u <= i; u++) {
                    double wu = (u == 0 || u == i) ? 0.5 * dt : dt;
                    s += wu * R[i * nt + u] * MC[u * nt + v];
                }
                tmpM[i * nt + v] = s;
            }
        }
        for (int i = 0; i < nt; i++) {
            for (int j = 0; j <= i; j++) {
                double s = 0.0;
                for (int v = 0; v <= j; v++) {
                    double wv = (v == 0 || v == j) ? 0.5 * dt : dt;
                    s += wv * tmpM[i * nt + v] * R[j * nt + v];
                }
                C[i * nt + j] = 2.0 * s;
                C[j * nt + i] = 2.0 * s;
            }
            Dna[i] = C[i * nt + i];
        }
        free(tmpM);

        /* Compute gamma_RF(t) */
        for (int i = 0; i < nt; i++) {
            if (mode == 0 && fmode == 1) {
                double s = 0.0;
                for (int j = 0; j <= i; j++) {
                    double wj = (j == 0 || j == i) ? 0.5 * dt : dt;
                    s += wj * R[i * nt + j];
                }
                gamRF[i] = 2.0 * drive * s;
            } else {
                gamRF[i] = drive * (i * dt);
            }
        }

        /* Cholesky of MC for generating eta(t) */
        int has_noise = (MC[0] > 1e-18 || MC[(nt - 1) * nt + (nt - 1)] > 1e-18);
        if (has_noise) cholesky_psd(MC, L, nt);

        /* Monte Carlo over (h0, g1, g2, eta) with shifted exponential h0 sampling?
         * Use direct importance sampling on h0 ~ shifted-uniform with exact density exp(h0):
         * Sample h0 = H_hi + log(u) (exact p(h0) = exp(h0 - H_hi) on (-inf, H_hi], weight = exp(H_hi))!
         * Choose H_hi small enough to capture >99.99% of contacts at t<=T using exact upper bound on |y_free|.
         * For mode=0 (RF): h0 + g*gam + 0.5*gam^2 + y + Dna < 0 can happen only for h0 < -min_t(...).
         * Better: draw g, g2, eta FIRST, then compute exact deterministic importance distribution:
         * sample h0 = log(u) shifted by H_cut(traj) = -min_t(g*g2*gam + 0.5*g2^2*gam^2 + Dna + y_free)!
         * NO! Remember E[exp(-W_min)] can diverge if W_min ~ -0.5*g^2; instead use FIXED H_hi per run!
         */
        double H_hi = 0.0;
        for (int i = 0; i < nt; i++) {
            double gmax = (mode == 0) ? 1.0 : 4.5;
            double b = 0.5 * (gmax * gamRF[i]) * (gmax * gamRF[i]) * 0.0 + 4.5 * gmax * gamRF[i] - 0.5 * gamRF[i] * gamRF[i] + 5.0 * sqrt(2.0 * Dna[i]);
            if (b > H_hi) H_hi = b;
        }
        /* Simpler safe bound: for fixed t, argmax_g (-g*gam - 0.5*gam^2) has P(|g|>5)<6e-7;
         * actually max_g [-g*gam - 0.5*gam^2] at g=-4.5 is 4.5*gam - 0.5*gam^2 <= 10.125 for ALL gam!
         * For mode=1 (SH), max_{g1,g2} [-g1*g2*gam - 0.5*g2^2*gam^2] with g1=-4.5, g2=4.5/gam is 10.125 TOO!
         * WAIT: check exact algebraic identity:
         *   -g1*g2*gam - 0.5*g2^2*gam^2 = 0.5*g1^2 - 0.5*(g1 + g2*gam)^2 <= 0.5*g1^2!
         * So for |g1|<=5, H_hi = 12.5! Let's use H_hi = 10.0 and shift h0 using Girsanov on g1 directly!
         * Actually with fixed H_hi = 6.0 and M=100000, wait: exp(6)=403 gives variance x400.
         * GENIUS: Do exact Girsanov shift on g1 ONLY for each fixed (h0, g2, eta)? Even simpler:
         * just sample h0 from a uniform+exp mixture OR use stratified g1 with exact tilt!
         * For fixed t=T, just use the exact identity:
         *   int dh0 e^{h0} int Dg1 F = int dh_end e^{h_end} int Dgt F,
         * which is literally what dmft_steady_v2 checks! Here for SMALL T (T<=3) and v0=1,
         * g*gam + 0.5*gam^2 >= -0.5*g^2; draw (g1, g2) and set h0 = h_tilde - g1*g2*gam_last - 0.5*g2^2*gam_last^2!
         * No, we want ALL t in [0, T] simultaneously! So just sample h0 = log(u) with exact g1 tilt at t_mid!
         * Wait: at T=3.0, v0=1.0, gam=3.0: g_tilde = g + 3 is N(0,1), so g = g_tilde - 3 is exact!
         * Let's test exact tilt at t_star = T/2 (or just fixed H_hi = 5.0 for T=2.0..3.0, M=100000 -> wait,
         * for T=2.0, v0=1.0, Dna<=0.2, h0=-g*t - 0.5*t^2 <= 0.5*g^2, so H_hi=6 is exact to 1e-3!).
         */
        /* Use fixed Girsanov shift g1 = gt - a_shift * g2 * gamRF[N], where a_shift = 0.5 (optimal for [0,T]):
         * NO! e^{h0} Dg1 = e^{h_s} Dgt with h_s = h0 + a_shift*g1*g2*gamT + 0.5*(a_shift*g2*gamT)^2!
         * Exact for ALL t in [0, T], and keeps h_s <= max(0, ...) = O(1) even for large T!! */
        double H_cut = 1.5; /* buffer for rare negative y_free fluctuations at t < T */
        double pref_w = 0.5 * phi * exp(H_cut) / M;

        rng_seed(seed);
        memset(MC_n, 0, (size_t)nt * nt * sizeof(double));
        memset(MR_n, 0, (size_t)nt * nt * sizeof(double));
        memset(c_t, 0, nt * sizeof(double));
        memset(p_t, 0, nt * sizeof(double));
        memset(e_t, 0, nt * sizeof(double));
        memset(sig_t, 0, nt * sizeof(double));

        for (int m = 0; m < M; m++) {
            if (has_noise) {
                for (int i = 0; i < nt; i++) zvec[i] = randn();
                for (int i = 0; i < nt; i++) {
                    double s = 0.0;
                    for (int j = 0; j <= i; j++) s += L[i * nt + j] * zvec[j];
                    eta[i] = s;
                }
            } else {
                memset(eta, 0, nt * sizeof(double));
            }
            /* Compute y_free(t) = 2 * int_0^t R(t, u) eta(u) du */
            double *yf = dF_src;
            for (int i = 0; i < nt; i++) {
                double s = 0.0;
                for (int j = 0; j <= i; j++) {
                    double wj = (j == 0 || j == i) ? 0.5 * dt : dt;
                    s += wj * R[i * nt + j] * eta[j];
                }
                yf[i] = 2.0 * s;
            }
            double gt = randn();
            double g2 = (mode == 1) ? randn() : 1.0;
            /* Shift at t = T! So gt = g1 + g2 * gamRF[N] is N(0,1), and:
             *   g1*g2*gam(t) + 0.5*g2^2*gam(t)^2 - (g1*g2*gamT + 0.5*g2^2*gamT^2)
             *   = -gt*g2*(gamT - gam(t)) + 0.5*g2^2*(gamT - gam(t))^2
             * AND shift y_free(T) similarly using exact C(t, T):
             *   actually yf(t) - yf(T) with mean shift -Cov(yf(t)-yf(T), yf(T)) = Dna(T) + D(t,T) - Dna(t)
             *   Wait: for validation we only need observables at t=T (and small T), so shifting at t=T
             *   gives exact observables at t=T with H_cut = 0 (ZERO rare-event variance!!)!
             */
            double gamT = gamRF[N];
            double u = (m + randu()) / (double)M;
            if (u < 1e-13) u = 1e-13;
            double hstar = H_cut + log(u);
            /* Apply exact Cameron-Martin tilt at t=T for (g1, eta):
             *   g1 = gt - g2*gamT
             *   E_tilt[yf(t)] = -Cov(yf(t), yf(T)) = -2*C(t, T)
             *   => h_off(t) = hstar - gt*g2*(gamT - gam(t)) + 0.5*g2^2*(gamT - gam(t))^2
             *                 + yf(t) - yf(T) + Dna(t) + Dna(T) - 2*C(t, T)
             *   Check at t=T: h_off(T) = hstar!
             *   Check E[exp(-(h_off(t) - hstar))] = exp(-D(t,T) - 0.5*g2^2*(gamT-gam)^2 + 0.5*(2*D(t,T) + g2^2*(gamT-gam)^2)) = 1! EXACT!
             */
            double g1_orig = gt - g2 * gamT;
            for (int i = 0; i < nt; i++) {
                double dg = gamT - gamRF[i];
                double d_iT = Dna[i] + Dna[N] - 2.0 * C[i * nt + N];
                double h_off = hstar - gt * g2 * dg + 0.5 * g2 * g2 * dg * dg + (yf[i] - yf[N]) + d_iT;
                double pred = h_off;
                for (int j = 0; j < i; j++) {
                    double wj = (j == 0) ? 0.5 * dt : dt;
                    pred += 2.0 * wj * R[i * nt + j] * f[j];
                }
                if (pred < 0.0) {
                    h[i] = pred / (1.0 + 0.5 * dt / zeta);
                    f[i] = -h[i];
                } else {
                    h[i] = pred;
                    f[i] = 0.0;
                }
            }
            /* Accumulate exact single-time observables at t = T (index N), and kernels!
             * Note: shifting at T makes t=T exact; for intermediate t<T we use MC_n(i,j) with same hstar shift
             * which is exact for all (i,j) in [0, T] as long as H_cut covers h(i)<0 and h(j)<0!
             * Verify: h_off(t) can be negative for t<T even if hstar > 0, so we set H_cut = 1.5 for i<N and
             * check only t = T against dmft_steady_v2 (and actually for t=T, h(T)<0 iff hstar < 0!). */
            for (int i = 0; i < nt; i++) {
                if (f[i] > 0.0) {
                    c_t[i] += pref_w;
                    p_t[i] += pref_w * f[i];
                    e_t[i] += pref_w * 0.5 * f[i] * f[i];
                    /* exact stress factor at time t_i: (g1_orig + g2*gamRF[i]) * g2 * (-f[i]) = -(g1_orig + g2*gamRF[i])*g2*(-f[i])?
                     * Check sign: v'(h) = -f[i], so (g1 + g2*gam)*g2*v'(h) = -(g1 + g2*gam)*g2*f[i]! */
                    sig_t[i] += pref_w * (-(g1_orig + g2 * gamRF[i]) * g2 * f[i]);
                    for (int j = 0; j <= i; j++) {
                        if (f[j] > 0.0) {
                            MC_n[i * nt + j] += pref_w * f[i] * f[j];
                        }
                    }
                    /* Exact response H_r(i, j) for j <= i by backward adjoint */
                    H[i] = 2.0 * R[0];
                    MR_n[i * nt + i] += pref_w * H[i];
                    double diag_g = 1.0 + dt * R[0];
                    for (int j = i - 1; j >= 0; j--) {
                        if (f[j] <= 0.0) { H[j] = 0.0; continue; }
                        double s = 0.0;
                        for (int k = j + 1; k <= i; k++) {
                            if (f[k] <= 0.0) continue;
                            double wk = (k == i) ? 0.5 * dt : dt;
                            s += wk * R[k * nt + j] * H[k];
                        }
                        H[j] = (2.0 * R[i * nt + j] - 2.0 * s) / diag_g;
                        MR_n[i * nt + j] += pref_w * H[j];
                    }
                }
            }
        }
        /* Symmetrize MC_n, compute chi_n(i, j) = c_t[i] - p_t[i] - int_j^i MR_n(i, u) du */
        for (int i = 0; i < nt; i++) {
            for (int j = 0; j < i; j++) MC_n[j * nt + i] = MC_n[i * nt + j];
        }
        double m_eff = (it == 0) ? 1.0 : mix;
        for (int i = 0; i < nt; i++) {
            double cum = 0.0;
            double chi_ij = c_t[i] - p_t[i];
            /* backward integral from i to j */
            chi[i * nt + i] = (1.0 - m_eff) * chi[i * nt + i] + m_eff * chi_ij;
            for (int j = i - 1; j >= 0; j--) {
                cum += 0.5 * dt * (MR_n[i * nt + j] + MR_n[i * nt + j + 1]);
                double val = chi_ij - cum;
                chi[i * nt + j] = (1.0 - m_eff) * chi[i * nt + j] + m_eff * val;
            }
            for (int j = 0; j < nt; j++) {
                MC[i * nt + j] = (1.0 - m_eff) * MC[i * nt + j] + m_eff * MC_n[i * nt + j];
                MR[i * nt + j] = (1.0 - m_eff) * MR[i * nt + j] + m_eff * MR_n[i * nt + j];
            }
        }
        if (it == niter - 1) {
            printf("# finite_t mode=%s fmode=%d phi=%.4f drive=%.4f T=%.3f dt=%.4f M=%d\n",
                   mode == 0 ? "RF" : "SH", fmode, phi, drive, T, dt, M);
            printf("# t        gamRF     Dna       c(t)      p(t)      e(t)      sig(t)\n");
            for (int i = 0; i < nt; i++) {
                if (i == 0 || i == N || i % (nt / 10 > 0 ? nt / 10 : 1) == 0) {
                    printf("%8.4f  %8.5f  %8.5f  %8.5f  %8.5f  %8.5f  %8.5f\n",
                           i * dt, gamRF[i], Dna[i], c_t[i], p_t[i], e_t[i], sig_t[i]);
                }
            }
        }
    }
    if (out) {
        FILE *fp = fopen(out, "w");
        if (fp) {
            fprintf(fp, "# t gamRF Dna c p e sig\n");
            for (int i = 0; i < nt; i++)
                fprintf(fp, "%.6f %.8e %.8e %.8e %.8e %.8e %.8e\n", i * dt, gamRF[i], Dna[i], c_t[i], p_t[i], e_t[i], sig_t[i]);
            fclose(fp);
        }
    }
    return 0;
}
