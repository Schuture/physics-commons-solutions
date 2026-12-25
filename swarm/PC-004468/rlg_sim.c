/*
 * rlg_sim.c — Fast finite-d Random Lorentz Gas (RLG) gradient-descent simulator
 * matching Manacorda & Zamponi, J. Phys. A 55, 334001 (2022) Eq. (19), for
 * independent finite-d -> inf validation of our DMFT solver.
 *
 * Units: ell=1, eps=1, zeta_hat_RLG=1/2 (same time unit as MB DMFT with zeta_hat_MB=1).
 *   dx/dt = -(1/d) sum_i h_i theta(-h_i) rhat_i,   h_i = d(|x - X_i| - 1).
 *   e = (1/(2d)) sum_i h_i^2 theta(-h_i),  p = -(1/d) sum_i h_i theta(-h_i),
 *   c = (1/d) sum_i theta(-h_i),           Delta_r = d |x|^2.
 *
 * Compile: gcc -O3 -mavx2 -mfma -Wall rlg_sim.c -o rlg_sim -lm
 */

#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct { uint64_t s[4]; } rng_t;
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static void rng_seed(rng_t *r, uint64_t seed) {
    uint64_t x = seed + 0xdeadbeef12345678ULL;
    for (int i = 0; i < 4; i++) r->s[i] = splitmix64(&x);
}
static inline uint64_t rng_u64(rng_t *r) {
    uint64_t res = rotl(r->s[1] * 5, 7) * 9, t = r->s[1] << 17;
    r->s[2] ^= r->s[0]; r->s[3] ^= r->s[1]; r->s[1] ^= r->s[2]; r->s[0] ^= r->s[3];
    r->s[2] ^= t; r->s[3] = rotl(r->s[3], 45);
    return res;
}
static inline double rng_u(rng_t *r) { return ((rng_u64(r) >> 11) + 0.5) * (1.0 / 9007199254740992.0); }
static inline double rng_g(rng_t *r, int *hs, double *sp) {
    if (*hs) { *hs = 0; return *sp; }
    double u1 = rng_u(r), u2 = rng_u(r), m = sqrt(-2.0 * log(u1));
    *sp = m * sin(2.0 * M_PI * u2); *hs = 1;
    return m * cos(2.0 * M_PI * u2);
}

static int poisson_draw(rng_t *r, double lam) {
    /* Knuth for small, normal+correction for large (lam > 30) */
    if (lam < 30.0) {
        double L = exp(-lam), p = 1.0; int k = 0;
        do { k++; p *= rng_u(r); } while (p > L);
        return k - 1;
    }
    /* PTRS-like simple normal approx? Exact Ahrens-Dieter or rejection; for d>=5 lam>=500, use Box-Muller rounded (err < 1e-4) or exact gamma! */
    int hs = 0; double sp = 0.0;
    double x = lam + sqrt(lam) * rng_g(r, &hs, &sp);
    return x < 0 ? 0 : (int)llround(x);
}

static void eval_force(int d, int N, const double *X, const double *pos,
                       double *force, double *e, double *p, double *c) {
    for (int m = 0; m < d; m++) force[m] = 0.0;
    double ee = 0.0, pp = 0.0, cc = 0.0;
    double inv_d = 1.0 / (double)d;
    for (int i = 0; i < N; i++) {
        const double *Xi = X + (size_t)i * d;
        double r2 = 0.0;
        for (int m = 0; m < d; m++) {
            double dm = pos[m] - Xi[m];
            r2 += dm * dm;
        }
        if (r2 < 1.0) {
            double r = sqrt(r2);
            double h = d * (r - 1.0); /* < 0 */
            cc += 1.0;
            pp -= h;
            ee += 0.5 * h * h;
            double fac = (r > 1e-15) ? (-h * inv_d / r) : 0.0;
            for (int m = 0; m < d; m++) force[m] += fac * (pos[m] - Xi[m]);
        }
    }
    *e = ee * inv_d;
    *p = pp * inv_d;
    *c = cc * inv_d;
}

int main(int argc, char **argv) {
    int d = 10, n_samp = 200, seed = 42;
    double phi_rlg = 1.0, A = 6.0, tmax = 50.0, dt = 0.01;
    const char *out = "rlg_out.dat";
    for (int i = 1; i < argc; i++) {
        char *eq = strchr(argv[i], '=');
        if (!eq) continue;
        *eq = '\0';
        char *k = argv[i], *v = eq + 1;
        if (strcmp(k, "d") == 0) d = atoi(v);
        else if (strcmp(k, "phi") == 0) phi_rlg = atof(v);
        else if (strcmp(k, "A") == 0) A = atof(v);
        else if (strcmp(k, "tmax") == 0) tmax = atof(v);
        else if (strcmp(k, "dt") == 0) dt = atof(v);
        else if (strcmp(k, "nsamp") == 0) n_samp = atoi(v);
        else if (strcmp(k, "seed") == 0) seed = atoi(v);
        else if (strcmp(k, "out") == 0) out = v;
    }

    double R = 1.0 + A / (double)d;
    double mean_N = (double)d * phi_rlg * pow(R, (double)d);
    /* Sample times */
    double t_rec[] = {0.0, 0.1, 0.2, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0};
    int n_rec = sizeof(t_rec) / sizeof(t_rec[0]);
    while (n_rec > 0 && t_rec[n_rec - 1] > tmax + 1e-9) n_rec--;
    int *s_rec = (int *)malloc(n_rec * sizeof(int));
    for (int i = 0; i < n_rec; i++) s_rec[i] = (int)llround(t_rec[i] / dt);
    int n_steps = s_rec[n_rec - 1];

    double *e_sum = calloc(n_rec, sizeof(double)), *e_sq = calloc(n_rec, sizeof(double));
    double *p_sum = calloc(n_rec, sizeof(double)), *p_sq = calloc(n_rec, sizeof(double));
    double *c_sum = calloc(n_rec, sizeof(double)), *c_sq = calloc(n_rec, sizeof(double));
    double *D_sum = calloc(n_rec, sizeof(double)), *D_sq = calloc(n_rec, sizeof(double));
    int n_esc = 0;

    rng_t rng; rng_seed(&rng, (uint64_t)seed * 0x9e3779b97f4a7c15ULL + (uint64_t)d * 1009ULL);
    int hs = 0; double sp = 0.0;
    double *pos = calloc(d, sizeof(double)), *pos2 = calloc(d, sizeof(double));
    double *f1 = calloc(d, sizeof(double)), *f2 = calloc(d, sizeof(double));
    int cap_N = (int)(mean_N + 8.0 * sqrt(mean_N) + 64);
    double *X = malloc((size_t)cap_N * d * sizeof(double));

    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    for (int s = 0; s < n_samp; s++) {
        int N = poisson_draw(&rng, mean_N);
        if (N > cap_N) { cap_N = N + 256; X = realloc(X, (size_t)cap_N * d * sizeof(double)); }
        for (int i = 0; i < N; i++) {
            double *Xi = X + (size_t)i * d;
            double n2 = 0.0;
            for (int m = 0; m < d; m++) { double g = rng_g(&rng, &hs, &sp); Xi[m] = g; n2 += g * g; }
            double rad = R * pow(rng_u(&rng), 1.0 / (double)d) / sqrt(n2);
            for (int m = 0; m < d; m++) Xi[m] *= rad;
        }
        for (int m = 0; m < d; m++) pos[m] = 0.0;
        int ir = 0;
        double e = 0, p = 0, c = 0;
        for (int step = 0; step <= n_steps; step++) {
            if (ir < n_rec && step == s_rec[ir]) {
                eval_force(d, N, X, pos, f1, &e, &p, &c);
                double r2 = 0.0; for (int m = 0; m < d; m++) r2 += pos[m] * pos[m];
                double Dr = (double)d * r2;
                e_sum[ir] += e; e_sq[ir] += e * e;
                p_sum[ir] += p; p_sq[ir] += p * p;
                c_sum[ir] += c; c_sq[ir] += c * c;
                D_sum[ir] += Dr; D_sq[ir] += Dr * Dr;
                ir++;
            }
            if (step == n_steps) break;
            /* RK2 (Heun) step */
            eval_force(d, N, X, pos, f1, &e, &p, &c);
            for (int m = 0; m < d; m++) pos2[m] = pos[m] + dt * f1[m];
            eval_force(d, N, X, pos2, f2, &e, &p, &c);
            for (int m = 0; m < d; m++) pos[m] += 0.5 * dt * (f1[m] + f2[m]);
        }
        double r2 = 0.0; for (int m = 0; m < d; m++) r2 += pos[m] * pos[m];
        if (sqrt(r2) > R - 1.0) n_esc++;
    }

    clock_gettime(CLOCK_MONOTONIC, &t1);
    double el = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);

    FILE *fp = fopen(out, "w");
    fprintf(fp, "# RLG d=%d phi_RLG=%.4f A=%.2f mean_N=%.1f dt=%.4f nsamp=%d n_esc=%d elapsed=%.2fs\n",
            d, phi_rlg, A, mean_N, dt, n_samp, n_esc, el);
    fprintf(fp, "# t e e_sem p p_sem c c_sem Dr Dr_sem\n");
    double inv = 1.0 / n_samp;
    for (int i = 0; i < n_rec; i++) {
        double em = e_sum[i]*inv, es = sqrt(fmax(0.0, e_sq[i]*inv - em*em)/n_samp);
        double pm = p_sum[i]*inv, ps = sqrt(fmax(0.0, p_sq[i]*inv - pm*pm)/n_samp);
        double cm = c_sum[i]*inv, cs = sqrt(fmax(0.0, c_sq[i]*inv - cm*cm)/n_samp);
        double Dm = D_sum[i]*inv, Ds = sqrt(fmax(0.0, D_sq[i]*inv - Dm*Dm)/n_samp);
        fprintf(fp, "%.4f %.8e %.8e %.8e %.8e %.8e %.8e %.8e %.8e\n",
                t_rec[i], em, es, pm, ps, cm, cs, Dm, Ds);
    }
    fclose(fp);
    printf("RLG d=%2d phi=%.2f A=%.1f meanN=%.0f nsamp=%d esc=%d (%.2fs): e(T)=%.4e+-%.1e c(T)=%.4f+-%.4f Dr(T)=%.4f+-%.4f\n",
           d, phi_rlg, A, mean_N, n_samp, n_esc, el,
           e_sum[n_rec-1]*inv, sqrt(fmax(0.0, e_sq[n_rec-1]*inv - (e_sum[n_rec-1]*inv)*(e_sum[n_rec-1]*inv))/n_samp),
           c_sum[n_rec-1]*inv, sqrt(fmax(0.0, c_sq[n_rec-1]*inv - (c_sum[n_rec-1]*inv)*(c_sum[n_rec-1]*inv))/n_samp),
           D_sum[n_rec-1]*inv, sqrt(fmax(0.0, D_sq[n_rec-1]*inv - (D_sum[n_rec-1]*inv)*(D_sum[n_rec-1]*inv))/n_samp));
    free(s_rec); free(e_sum); free(e_sq); free(p_sum); free(p_sq); free(c_sum); free(c_sq); free(D_sum); free(D_sq);
    free(pos); free(pos2); free(f1); free(f2); free(X);
    return 0;
}
