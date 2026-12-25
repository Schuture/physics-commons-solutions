/*
 * 1D canonical BAOAB Langevin simulator for stealthy hyperuniform potentials.
 *
 * Box [0, 2*pi), N particles x_j, M independently constrained modes m=1..M
 * (symmetric set K = {-M,..,-1,1,..,M}, chi = M / (N - 1)).
 * Potential: Phi(x) = 0.5 * sum_{m=1}^M v[m] * |sum_{j=1}^N exp(-i m x_j)|^2.
 * Equipartition at T = 0.5 * N * eps_t gives <S(m)> = eps_t / v[m] for m=1..M.
 * pot_type: 0 => v[m] = 1 (step), 1 => v[m] = (M/m)^2 (equal frequency),
 *           2 => v[m] = 1 - m/(M+0.5) (linear tent).
 * Outputs block-averaged S(q) = <|n(q)|^2>/N and standard error across n_blocks.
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

static void compute_forces(int N, int M, const double *x, const double *mv, double *F,
                           double *ctab, double *stab, double *Cm, double *Sm) {
    for (int m = 1; m <= M; m++) { Cm[m] = 0.0; Sm[m] = 0.0; }
    for (int j = 0; j < N; j++) {
        double c1 = cos(x[j]), s1 = sin(x[j]);
        double c = c1, sn = s1;
        double *cj = ctab + j * (M + 1);
        double *sj = stab + j * (M + 1);
        for (int m = 1; m <= M; m++) {
            cj[m] = c; sj[m] = sn;
            Cm[m] += c; Sm[m] += sn;
            double tmp = c * c1 - sn * s1;
            sn = sn * c1 + c * s1;
            c = tmp;
        }
    }
    for (int j = 0; j < N; j++) {
        const double *cj = ctab + j * (M + 1);
        const double *sj = stab + j * (M + 1);
        double fj = 0.0;
        for (int m = 1; m <= M; m++) {
            fj += mv[m] * (Cm[m] * sj[m] - Sm[m] * cj[m]);
        }
        F[j] = fj;
    }
}

static void measure_Sk(int N, int M, int qmax, const double *x, double *Cq, double *Sq,
                       double *Sk_blk, double *Sin_sum) {
    for (int q = 1; q <= qmax; q++) { Cq[q] = 0.0; Sq[q] = 0.0; }
    for (int j = 0; j < N; j++) {
        double c1 = cos(x[j]), s1 = sin(x[j]);
        double c = c1, sn = s1;
        for (int q = 1; q <= qmax; q++) {
            Cq[q] += c; Sq[q] += sn;
            double tmp = c * c1 - sn * s1;
            sn = sn * c1 + c * s1;
            c = tmp;
        }
    }
    double invN = 1.0 / N;
    for (int q = 1; q <= qmax; q++) {
        double sq = (Cq[q]*Cq[q] + Sq[q]*Sq[q]) * invN;
        Sk_blk[q] += sq;
        if (q <= M) Sin_sum[q] += sq;
    }
}

int main(int argc, char **argv) {
    if (argc < 11) {
        fprintf(stderr, "Usage: %s N M eps_t pot_type n_blocks blk_meas meas_every dt gamma_frac seed [qmax]\n", argv[0]);
        return 1;
    }
    int N = atoi(argv[1]);
    int M = atoi(argv[2]);
    double eps_t = atof(argv[3]);
    int pot_type = atoi(argv[4]);
    int n_blocks = atoi(argv[5]);
    int blk_meas = atoi(argv[6]);
    int meas_every = atoi(argv[7]);
    double dt = atof(argv[8]);
    double gamma_frac = atof(argv[9]);
    uint64_t seed = (uint64_t)strtoull(argv[10], NULL, 10);
    int qmax = (argc >= 12) ? atoi(argv[11]) : (int)(3.5 * M + 3);
    rng_seed(seed);

    double *x = malloc(N * sizeof(double));
    double *p = malloc(N * sizeof(double));
    double *F = malloc(N * sizeof(double));
    double *v = malloc((M + 1) * sizeof(double));
    double *mv = malloc((M + 1) * sizeof(double));
    double *ctab = malloc((size_t)N * (M + 1) * sizeof(double));
    double *stab = malloc((size_t)N * (M + 1) * sizeof(double));
    double *Cm = malloc((M + 1) * sizeof(double));
    double *Sm = malloc((M + 1) * sizeof(double));
    double *Cq = malloc((qmax + 1) * sizeof(double));
    double *Sq = malloc((qmax + 1) * sizeof(double));
    double *Sk_blk = calloc(qmax + 1, sizeof(double));
    double *Sk_mean = calloc(qmax + 1, sizeof(double));
    double *Sk_m2 = calloc(qmax + 1, sizeof(double));
    double *Sin_sum = calloc(M + 1, sizeof(double));

    double omega_max = 0.0;
    for (int m = 1; m <= M; m++) {
        if (pot_type == 0) v[m] = 1.0;
        else if (pot_type == 1) v[m] = ((double)M * M) / ((double)m * m);
        else if (pot_type == 2) v[m] = 1.0 - (double)m / (M + 0.5);
        else v[m] = 1.0;
        mv[m] = m * v[m];
        double om = m * sqrt(0.5 * N * v[m]);
        if (om > omega_max) omega_max = om;
    }
    double T = 0.5 * N * eps_t;
    double sqrtT = sqrt(T);
    double gamma = gamma_frac * omega_max;
    double c1 = exp(-gamma * dt);
    double c2 = sqrt(1.0 - c1 * c1) * sqrtT;

    for (int j = 0; j < N; j++) {
        x[j] = 2.0 * M_PI * rng_u();
        p[j] = sqrtT * rng_n();
    }
    compute_forces(N, M, x, mv, F, ctab, stab, Cm, Sm);

    long n_equil = (long)5 * blk_meas * meas_every;
    if (n_equil < 20000) n_equil = 20000;
    for (long step = 0; step < n_equil; step++) {
        for (int j = 0; j < N; j++) p[j] += 0.5 * dt * F[j];
        for (int j = 0; j < N; j++) x[j] += 0.5 * dt * p[j];
        for (int j = 0; j < N; j++) p[j] = c1 * p[j] + c2 * rng_n();
        for (int j = 0; j < N; j++) x[j] += 0.5 * dt * p[j];
        compute_forces(N, M, x, mv, F, ctab, stab, Cm, Sm);
        for (int j = 0; j < N; j++) p[j] += 0.5 * dt * F[j];
    }

    for (int b = 0; b < n_blocks; b++) {
        for (int q = 1; q <= qmax; q++) Sk_blk[q] = 0.0;
        for (int k = 0; k < blk_meas; k++) {
            for (int st = 0; st < meas_every; st++) {
                for (int j = 0; j < N; j++) p[j] += 0.5 * dt * F[j];
                for (int j = 0; j < N; j++) x[j] += 0.5 * dt * p[j];
                for (int j = 0; j < N; j++) p[j] = c1 * p[j] + c2 * rng_n();
                for (int j = 0; j < N; j++) x[j] += 0.5 * dt * p[j];
                compute_forces(N, M, x, mv, F, ctab, stab, Cm, Sm);
                for (int j = 0; j < N; j++) p[j] += 0.5 * dt * F[j];
            }
            measure_Sk(N, M, qmax, x, Cq, Sq, Sk_blk, Sin_sum);
        }
        for (int q = 1; q <= qmax; q++) {
            double val = Sk_blk[q] / blk_meas;
            double delta = val - Sk_mean[q];
            Sk_mean[q] += delta / (b + 1);
            Sk_m2[q] += delta * (val - Sk_mean[q]);
        }
    }

    double n_tot = (double)n_blocks * blk_meas;
    double max_rel = 0.0, mean_Sin = 0.0;
    for (int m = 1; m <= M; m++) {
        double sm = Sin_sum[m] / n_tot;
        double targ = eps_t / v[m];
        double err = fabs(sm / targ - 1.0);
        if (err > max_rel) max_rel = err;
        mean_Sin += sm;
    }
    mean_Sin /= M;
    double chi = (double)M / (double)(N - 1);
    printf("# N=%d M=%d chi=%.6f eps_t=%.2e pot=%d dt=%.6f gamma=%.3f n_blk=%d blk=%d every=%d mean_Sin=%.3e max_rel_Sin=%.4f\n",
           N, M, chi, eps_t, pot_type, dt, gamma, n_blocks, blk_meas, meas_every, mean_Sin, max_rel);
    for (int q = 1; q <= qmax; q++) {
        double se = (n_blocks > 1) ? sqrt(Sk_m2[q] / ((n_blocks - 1) * n_blocks)) : 0.0;
        printf("%d %.6f %.8f %.8f\n", q, (double)q / (M + 0.5), Sk_mean[q], se);
    }
    free(x); free(p); free(F); free(v); free(mv); free(ctab); free(stab);
    free(Cm); free(Sm); free(Cq); free(Sq); free(Sk_blk); free(Sk_mean); free(Sk_m2); free(Sin_sum);
    return 0;
}
