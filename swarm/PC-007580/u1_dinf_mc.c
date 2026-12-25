/*
 * Exact zero-sign-problem Monte Carlo for the d -> infinity U(1)-conserving
 * Haar-random brickwork 4-copy transfer matrix in the Z-monomial basis.
 *
 * Uses the doubly stochastic Markov chain (ZR + ZL)/4 from z_tables.h
 * (verified against exact matrix multiplication in verify_u1_dinf.py).
 * Full 128-bit random masks are used for bulk SSEP flips (exact for T <= 62).
 *
 * Compile: gcc -O3 u1_dinf_mc.c -lm -o u1_dinf_mc
 * Run:     ./u1_dinf_mc [r0|wr|all]
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include "z_tables.h"

static uint64_t rng_s[4];
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_next(void) {
    const uint64_t result = rotl(rng_s[1] * 5, 7) * 9;
    const uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0]; rng_s[3] ^= rng_s[1]; rng_s[1] ^= rng_s[2]; rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t; rng_s[3] = rotl(rng_s[3], 45);
    return result;
}
static inline void seed_rng(uint64_t seed) {
    rng_s[0] = 0x9e3779b97f4a7c15ULL ^ seed;
    rng_s[1] = 0xbf58476d1ce4e5b9ULL ^ (seed * 6364136223846793005ULL);
    rng_s[2] = 0x94d049bb133111ebULL ^ (seed * 1442695040888963407ULL);
    rng_s[3] = 0x123456789abcdef0ULL;
    for (int i = 0; i < 20; i++) rng_next();
}
static inline int popc128(unsigned __int128 x) {
    return __builtin_popcountll((uint64_t)x) + __builtin_popcountll((uint64_t)(x >> 64));
}

static inline void step_one(unsigned __int128 *S1, unsigned __int128 *S2, int *w, int *y,
                            const unsigned __int128 M_even, const unsigned __int128 M_odd) {
    int p = (*w) & 1;
    unsigned __int128 Ml = p ? M_odd : M_even;
    unsigned __int128 wmask = ((unsigned __int128)1) << (*w);
    unsigned __int128 d1 = (((*S1) ^ ((*S1) >> 1)) & Ml) & ~wmask;
    unsigned __int128 d2 = (((*S2) ^ ((*S2) >> 1)) & Ml) & ~wmask;
    if (d1) {
        uint64_t lo = rng_next(), hi = rng_next();
        unsigned __int128 flip1 = ((((unsigned __int128)hi) << 64) | lo) & d1;
        *S1 ^= flip1 | (flip1 << 1);
    }
    if (d2) {
        uint64_t lo = rng_next(), hi = rng_next();
        unsigned __int128 flip2 = ((((unsigned __int128)hi) << 64) | lo) & d2;
        *S2 ^= flip2 | (flip2 << 1);
    }
    int inp = (int)((((*S1) >> (*w)) & 3) | ((((*S2) >> (*w)) & 3) << 2));
    uint64_t rhop = rng_next();
    int hop = (int)(rhop & 1);
    double u = (rhop >> 11) * (1.0 / 9007199254740992.0);
    const int *out_tbl = hop ? ZL_out[inp] : ZR_out[inp];
    const double *cdf_tbl = hop ? ZL_cdf[inp] : ZR_cdf[inp];
    int nt = hop ? ZL_n[inp] : ZR_n[inp];
    int idx = 0;
    while (idx < nt - 1 && u > cdf_tbl[idx]) idx++;
    int out = out_tbl[idx];
    unsigned __int128 wpair = ((unsigned __int128)3) << (*w);
    *S1 = ((*S1) & ~wpair) | (((unsigned __int128)(out & 3)) << (*w));
    *S2 = ((*S2) & ~wpair) | (((unsigned __int128)((out >> 2) & 3)) << (*w));
    if (hop == 0) (*w)--;
    else { (*w)++; (*y)++; }
}

static void run_r0(int T, long long N, uint64_t seed) {
    const unsigned __int128 M_even = (((unsigned __int128)0x5555555555555555ULL) << 64) | 0x5555555555555555ULL;
    const unsigned __int128 M_odd  = (((unsigned __int128)0xAAAAAAAAAAAAAAAAULL) << 64) | 0xAAAAAAAAAAAAAAAAULL;
    seed_rng(seed);
    long long cZ[64] = {0}, cW[64] = {0}, cZ0[64] = {0}, cW0[64] = {0};
    long long cZs[5][5] = {0}, cWs[5][5] = {0};
    double sum_nZ[64] = {0};
    for (long long tr = 0; tr < N; tr++) {
        unsigned __int128 S1 = 0, S2 = 0;
        int w = 64, y = 0, hit = 0;
        for (int tau = 1; tau <= T; tau++) {
            step_one(&S1, &S2, &w, &y, M_even, M_odd);
            int nZ = popc128(S1) + popc128(S2);
            sum_nZ[tau] += nZ;
            if (nZ == 0) {
                if (tau <= 4) { cZs[tau][y]++; if (!hit) cWs[tau][y]++; }
                cZ[tau]++;
                if (!hit) cW[tau]++;
                if ((tau % 2 == 0) && y == tau / 2) {
                    cZ0[tau]++;
                    if (!hit) cW0[tau]++;
                }
                hit = 1;
            }
        }
    }
    printf("=== r=0 exact d->inf MC (T=%d, N=%lld, seed=%llu, 128-bit flips) ===\n",
           T, N, (unsigned long long)seed);
    for (int tau = 1; tau <= 4; tau++) {
        double sc = (double)(1LL << (2 * tau)) / N;
        printf("check tau=%d cZ*4^t:", tau);
        for (int y = 0; y <= tau; y++) printf(" %.5f", cZs[tau][y] * sc);
        printf(" | cW0*4^t:");
        for (int y = 0; y <= tau; y++) printf(" %.5f", cWs[tau][y] * sc);
        printf("\n");
    }
    printf("tau |     u_t(all)     f_t(all)  f/u(all) +/- err    |     u(x=0)     f(x=0)  f/u(x=0) +/- err    | cntW0  mean_nZ\n");
    for (int tau = 2; tau <= T; tau += 2) {
        double uA = (double)cZ[tau] / N, fA = (double)cW[tau] / N;
        double rA = cZ[tau] ? (double)cW[tau] / cZ[tau] : 0.0;
        double eA = cZ[tau] ? sqrt(rA * (1.0 - rA) / cZ[tau]) : 0.0;
        double u0 = (double)cZ0[tau] / N, f0 = (double)cW0[tau] / N;
        double r0 = cZ0[tau] ? (double)cW0[tau] / cZ0[tau] : 0.0;
        double e0 = cZ0[tau] ? sqrt(r0 * (1.0 - r0) / cZ0[tau]) : 0.0;
        printf("%3d | %12.5e %12.5e %8.5f +/- %.5f | %10.4e %10.4e %8.5f +/- %.5f | %5lld %8.3f\n",
               tau, uA, fA, rA, eA, u0, f0, r0, e0, cW0[tau], sum_nZ[tau] / N);
    }
    fflush(stdout);
}

static void run_wr(long long N) {
    const unsigned __int128 M_even = (((unsigned __int128)0x5555555555555555ULL) << 64) | 0x5555555555555555ULL;
    const unsigned __int128 M_odd  = (((unsigned __int128)0xAAAAAAAAAAAAAAAAULL) << 64) | 0xAAAAAAAAAAAAAAAAULL;
    int cfg[3][2] = {{1, 36}, {2, 44}, {3, 48}};
    for (int ci = 0; ci < 3; ci++) {
        int r = cfg[ci][0];
        int T = cfg[ci][1];
        seed_rng(5000 + r * 313);
        long long cZ[64] = {0}, cW[64] = {0}, cZ0[64] = {0}, cW0[64] = {0};
        unsigned __int128 initS1 = 0, initS2 = 0;
        if (r == 1) { initS1 = ((unsigned __int128)2) << 64; initS2 = ((unsigned __int128)2) << 64; }
        if (r == 2) { initS1 = ((unsigned __int128)(2 | 8)) << 64; initS2 = ((unsigned __int128)(2 | 8)) << 64; }
        if (r == 3) { initS1 = ((unsigned __int128)(2 | 8 | 32)) << 64; initS2 = ((unsigned __int128)(2 | 8 | 32)) << 64; }
        for (long long tr = 0; tr < N; tr++) {
            unsigned __int128 S1 = initS1, S2 = initS2;
            int w = 64, y = 0, hit = 0;
            for (int tau = 1; tau <= T; tau++) {
                step_one(&S1, &S2, &w, &y, M_even, M_odd);
                int nZ = popc128(S1) + popc128(S2);
                if (nZ <= 2 * r) {
                    cZ[tau]++;
                    if (!hit) cW[tau]++;
                    if ((tau % 2 == 0) && y == tau / 2) {
                        cZ0[tau]++; if (!hit) cW0[tau]++;
                    }
                    hit = 1;
                }
            }
        }
        printf("\n=== r=%d fixed-particle subspace S^(%d) (T=%d, N=%lld) ===\n", r, r, T, N);
        printf("tau |   P(Z,all)   P(W,all)   W/Z(all) +/- err    |   W/Z(x=0) +/- err    | cntW\n");
        for (int tau = 4; tau <= T; tau += 4) {
            double rA = cZ[tau] ? (double)cW[tau] / cZ[tau] : 0.0;
            double eA = cZ[tau] ? sqrt(rA * (1.0 - rA) / cZ[tau]) : 0.0;
            double r0 = cZ0[tau] ? (double)cW0[tau] / cZ0[tau] : 0.0;
            double e0 = cZ0[tau] ? sqrt(r0 * (1.0 - r0) / cZ0[tau]) : 0.0;
            printf("%3d | %10.3e %10.3e %9.5f +/- %.5f | %9.5f +/- %.5f | %lld\n",
                   tau, (double)cZ[tau]/N, (double)cW[tau]/N, rA, eA, r0, e0, cW[tau]);
        }
        fflush(stdout);
    }
}

int main(int argc, char **argv) {
    const char *mode = (argc > 1) ? argv[1] : "all";
    long long N0 = (argc > 2) ? atoll(argv[2]) : 60000000LL;
    long long Nr = (argc > 3) ? atoll(argv[3]) : 20000000LL;
    if (strcmp(mode, "r0") == 0 || strcmp(mode, "all") == 0) run_r0(40, N0, 42ULL);
    if (strcmp(mode, "wr") == 0 || strcmp(mode, "all") == 0) run_wr(Nr);
    return 0;
}
