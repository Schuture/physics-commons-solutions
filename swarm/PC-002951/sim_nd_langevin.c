/*
 * General d=2,3 canonical BAOAB Langevin simulator for stealthy hyperuniform potentials.
 *
 * Box [0, 2*pi)^d, N particles, half-space integer wavevectors 0 < |k|^2 <= k2_c (M modes),
 * chi = M / (d * (N - 1)).
 * Potential: Phi(r) = 0.5 * sum_{m=1}^M v[m] * |sum_{j=1}^N exp(-i k_m . r_j)|^2.
 * Equipartition at T = 0.5 * N * eps_t gives <S(k_m)> = eps_t / v[m].
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>

static uint64_t s[4];
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_next(void) {
    const uint64_t result = rotl(s[1] * 5, 7) * 9;
    const uint64_t t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
    s[2] ^= t; s[3] = rotl(s[3], 45);
    return result;
}
static inline double rng_u(void) { return (rng_next() >> 11) * 0x1.0p-53; }
static int has_spare = 0;
static double spare = 0.0;
static inline double rng_n(void) {
    if (has_spare) { has_spare = 0; return spare; }
    double u, v, r2;
    do {
        u = 2.0 * rng_u() - 1.0;
        v = 2.0 * rng_u() - 1.0;
        r2 = u * u + v * v;
    } while (r2 >= 1.0 || r2 == 0.0);
    double fac = sqrt(-2.0 * log(r2) / r2);
    spare = v * fac; has_spare = 1;
    return u * fac;
}
static void rng_seed(uint64_t seed) {
    has_spare = 0;
    for (int i = 0; i < 4; i++) {
        seed += 0x9e3779b97f4a7c15ULL;
        uint64_t z = seed;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        s[i] = z ^ (z >> 31);
    }
}

static int build_kvecs(int d, int k2_max, int **kout) {
    int kmax = (int)floor(sqrt((double)k2_max) + 1e-9);
    int cap = 1024, M = 0;
    int *kv = malloc((size_t)cap * d * sizeof(int));
    if (d == 2) {
        for (int kx = -kmax; kx <= kmax; kx++) {
            for (int ky = -kmax; ky <= kmax; ky++) {
                int k2 = kx*kx + ky*ky;
                if (k2 == 0 || k2 > k2_max) continue;
                if (kx > 0 || (kx == 0 && ky > 0)) {
                    if (M == cap) { cap *= 2; kv = realloc(kv, (size_t)cap * d * sizeof(int)); }
                    kv[M*2] = kx; kv[M*2+1] = ky; M++;
                }
            }
        }
    } else if (d == 3) {
        for (int kx = -kmax; kx <= kmax; kx++) {
            for (int ky = -kmax; ky <= kmax; ky++) {
                for (int kz = -kmax; kz <= kmax; kz++) {
                    int k2 = kx*kx + ky*ky + kz*kz;
                    if (k2 == 0 || k2 > k2_max) continue;
                    if (kx > 0 || (kx == 0 && (ky > 0 || (ky == 0 && kz > 0)))) {
                        if (M == cap) { cap *= 2; kv = realloc(kv, (size_t)cap * d * sizeof(int)); }
                        kv[M*3] = kx; kv[M*3+1] = ky; kv[M*3+2] = kz; M++;
                    }
                }
            }
        }
    }
    *kout = kv;
    return M;
}

static void compute_forces(int d, int N, int M, const double *x, const int *kv, const double *vk,
                           double *F, double *ctab, double *stab, double *Cm, double *Sm) {
    for (int m = 0; m < M; m++) {
        double cm = 0.0, sm = 0.0;
        double *cm_row = ctab + (size_t)m * N;
        double *sm_row = stab + (size_t)m * N;
        if (d == 2) {
            int kx = kv[2*m], ky = kv[2*m+1];
            for (int j = 0; j < N; j++) {
                double ang = kx * x[2*j] + ky * x[2*j+1];
                double c = cos(ang), sn = sin(ang);
                cm_row[j] = c; sm_row[j] = sn;
                cm += c; sm += sn;
            }
        } else {
            int kx = kv[3*m], ky = kv[3*m+1], kz = kv[3*m+2];
            for (int j = 0; j < N; j++) {
                double ang = kx * x[3*j] + ky * x[3*j+1] + kz * x[3*j+2];
                double c = cos(ang), sn = sin(ang);
                cm_row[j] = c; sm_row[j] = sn;
                cm += c; sm += sn;
            }
        }
        Cm[m] = cm; Sm[m] = sm;
    }
    for (int i = 0; i < N * d; i++) F[i] = 0.0;
    for (int m = 0; m < M; m++) {
        double vm = vk[m];
        double cm = Cm[m] * vm, sm = Sm[m] * vm;
        const double *cm_row = ctab + (size_t)m * N;
        const double *sm_row = stab + (size_t)m * N;
        if (d == 2) {
            int kx = kv[2*m], ky = kv[2*m+1];
            for (int j = 0; j < N; j++) {
                double t = cm * sm_row[j] - sm * cm_row[j];
                F[2*j]   += kx * t;
                F[2*j+1] += ky * t;
            }
        } else {
            int kx = kv[3*m], ky = kv[3*m+1], kz = kv[3*m+2];
            for (int j = 0; j < N; j++) {
                double t = cm * sm_row[j] - sm * cm_row[j];
                F[3*j]   += kx * t;
                F[3*j+1] += ky * t;
                F[3*j+2] += kz * t;
            }
        }
    }
}

int main(int argc, char **argv) {
    if (argc < 13) {
        fprintf(stderr, "Usage: %s d N k2_c k2_meas eps_t pot_type n_blk blk_meas meas_every dt gamma_frac seed\n", argv[0]);
        return 1;
    }
    int d = atoi(argv[1]);
    int N = atoi(argv[2]);
    int k2_c = atoi(argv[3]);
    int k2_meas = atoi(argv[4]);
    double eps_t = atof(argv[5]);
    int pot_type = atoi(argv[6]);
    int n_blk = atoi(argv[7]);
    int blk_meas = atoi(argv[8]);
    int meas_every = atoi(argv[9]);
    double dt = atof(argv[10]);
    double gamma_frac = atof(argv[11]);
    uint64_t seed = (uint64_t)strtoull(argv[12], NULL, 10);
    rng_seed(seed);

    int *kc = NULL, *km = NULL;
    int M = build_kvecs(d, k2_c, &kc);
    int Mm = build_kvecs(d, k2_meas, &km);

    double *x = malloc((size_t)N * d * sizeof(double));
    double *p = malloc((size_t)N * d * sizeof(double));
    double *F = malloc((size_t)N * d * sizeof(double));
    double *vk = malloc((size_t)M * sizeof(double));
    double *ctab = malloc((size_t)M * N * sizeof(double));
    double *stab = malloc((size_t)M * N * sizeof(double));
    double *Cm = malloc((size_t)M * sizeof(double));
    double *Sm = malloc((size_t)M * sizeof(double));
    double *Sk_blk = calloc((size_t)Mm, sizeof(double));
    double *Sk_mean = calloc((size_t)Mm, sizeof(double));
    double *Sk_m2 = calloc((size_t)Mm, sizeof(double));

    double omega_max = 0.0;
    for (int m = 0; m < M; m++) {
        int k2 = 0;
        for (int a = 0; a < d; a++) k2 += kc[m*d+a] * kc[m*d+a];
        if (pot_type == 0) vk[m] = 1.0;
        else if (pot_type == 1) vk[m] = (double)k2_c / (double)k2;
        else vk[m] = 1.0 - 0.5 * sqrt((double)k2 / (k2_c + 0.5));
        double om = sqrt(0.5 * N * k2 * vk[m]);
        if (om > omega_max) omega_max = om;
    }
    double T = 0.5 * N * eps_t;
    double sqrtT = sqrt(T);
    double gamma = gamma_frac * omega_max;
    double c1 = exp(-gamma * dt);
    double c2 = sqrt(1.0 - c1 * c1) * sqrtT;

    for (int i = 0; i < N * d; i++) {
        x[i] = 2.0 * M_PI * rng_u();
        p[i] = sqrtT * rng_n();
    }
    compute_forces(d, N, M, x, kc, vk, F, ctab, stab, Cm, Sm);

    long n_eq = (long)5 * blk_meas * meas_every;
    if (n_eq < 10000) n_eq = 10000;
    for (long st = 0; st < n_eq; st++) {
        for (int i = 0; i < N * d; i++) p[i] += 0.5 * dt * F[i];
        for (int i = 0; i < N * d; i++) x[i] += 0.5 * dt * p[i];
        for (int i = 0; i < N * d; i++) p[i] = c1 * p[i] + c2 * rng_n();
        for (int i = 0; i < N * d; i++) x[i] += 0.5 * dt * p[i];
        compute_forces(d, N, M, x, kc, vk, F, ctab, stab, Cm, Sm);
        for (int i = 0; i < N * d; i++) p[i] += 0.5 * dt * F[i];
    }

    for (int b = 0; b < n_blk; b++) {
        for (int m = 0; m < Mm; m++) Sk_blk[m] = 0.0;
        for (int k = 0; k < blk_meas; k++) {
            for (int st = 0; st < meas_every; st++) {
                for (int i = 0; i < N * d; i++) p[i] += 0.5 * dt * F[i];
                for (int i = 0; i < N * d; i++) x[i] += 0.5 * dt * p[i];
                for (int i = 0; i < N * d; i++) p[i] = c1 * p[i] + c2 * rng_n();
                for (int i = 0; i < N * d; i++) x[i] += 0.5 * dt * p[i];
                compute_forces(d, N, M, x, kc, vk, F, ctab, stab, Cm, Sm);
                for (int i = 0; i < N * d; i++) p[i] += 0.5 * dt * F[i];
            }
            for (int m = 0; m < Mm; m++) {
                double cm = 0.0, sm = 0.0;
                if (d == 2) {
                    int kx = km[2*m], ky = km[2*m+1];
                    for (int j = 0; j < N; j++) {
                        double ang = kx * x[2*j] + ky * x[2*j+1];
                        cm += cos(ang); sm += sin(ang);
                    }
                } else {
                    int kx = km[3*m], ky = km[3*m+1], kz = km[3*m+2];
                    for (int j = 0; j < N; j++) {
                        double ang = kx * x[3*j] + ky * x[3*j+1] + kz * x[3*j+2];
                        cm += cos(ang); sm += sin(ang);
                    }
                }
                Sk_blk[m] += (cm*cm + sm*sm) / N;
            }
        }
        for (int m = 0; m < Mm; m++) {
            double val = Sk_blk[m] / blk_meas;
            double delta = val - Sk_mean[m];
            Sk_mean[m] += delta / (b + 1);
            Sk_m2[m] += delta * (val - Sk_mean[m]);
        }
    }

    double chi = (double)M / (double)(d * (N - 1));
    printf("# d=%d N=%d M=%d k2_c=%d chi=%.6f eps_t=%.2e pot=%d dt=%.6f n_blk=%d blk=%d every=%d\n",
           d, N, M, k2_c, chi, eps_t, pot_type, dt, n_blk, blk_meas, meas_every);
    for (int m = 0; m < Mm; m++) {
        int k2 = 0;
        for (int a = 0; a < d; a++) k2 += km[m*d+a] * km[m*d+a];
        double se = (n_blk > 1) ? sqrt(Sk_m2[m] / ((n_blk - 1) * n_blk)) : 0.0;
        if (d == 2) printf("%d %d %d %.8f %.8f\n", k2, km[2*m], km[2*m+1], Sk_mean[m], se);
        else printf("%d %d %d %d %.8f %.8f\n", k2, km[3*m], km[3*m+1], km[3*m+2], Sk_mean[m], se);
    }
    free(kc); free(km); free(x); free(p); free(F); free(vk);
    free(ctab); free(stab); free(Cm); free(Sm); free(Sk_blk); free(Sk_mean); free(Sk_m2);
    return 0;
}
