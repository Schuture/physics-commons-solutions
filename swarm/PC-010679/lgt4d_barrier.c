#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>

static uint64_t rng_state = 12345678901234567ULL;
static inline uint64_t xorshift64(void) {
    uint64_t x = rng_state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    return rng_state = x;
}
static inline double rand_u(void) {
    return (xorshift64() >> 11) * (1.0 / 9007199254740992.0);
}

// Umbrella sampling for 4D cubic Z2 LGT with harmonic bias 0.5 * K * (p - p0)^2
// where p = S_s / (3*V) (mode=0) or p = S_s0 / (3*L^3) (mode=1).
// Prints JSON histogram over [ps_lo, ps_hi] with nbins bins (exact detailed balance!).
// Usage: lgt4d_barrier L Lt bs bt mode p0 K ps_lo ps_hi nbins nsweeps seed init_hot
int main(int argc, char **argv) {
    if (argc < 14) {
        fprintf(stderr, "Usage: %s L Lt bs bt mode p0 K ps_lo ps_hi nbins nsweeps seed init_hot\n", argv[0]);
        return 1;
    }
    int L = atoi(argv[1]), Lt = atoi(argv[2]);
    double bs = atof(argv[3]), bt = atof(argv[4]);
    int mode = atoi(argv[5]);
    double p0 = atof(argv[6]), K = atof(argv[7]);
    double ps_lo = atof(argv[8]), ps_hi = atof(argv[9]);
    int nbins = atoi(argv[10]), nsweeps = atoi(argv[11]);
    rng_state = strtoull(argv[12], NULL, 10) + 987654321ULL;
    int init_hot = atoi(argv[13]);

    int V3 = L * L * L, V = V3 * Lt;
    int8_t *U = (int8_t *)malloc((size_t)4 * V);
    if (!U) return 2;
    for (int i = 0; i < 4 * V; i++)
        U[i] = init_hot ? (rand_u() < 0.5 ? 1 : -1) : 1;

    int s1 = L, s2 = L * L, s3 = V3;
    int stride[4] = {1, s1, s2, s3};
    int norm = (mode == 0) ? (3 * V) : (3 * V3);

    // Compute exact initial S_s and S_s0
    int S_s = 0, S_s0 = 0;
    for (int t = 0; t < Lt; t++)
        for (int z = 0; z < L; z++) {
            int zp = (z + 1 == L) ? 0 : z + 1;
            int dz = (zp - z) * s2;
            for (int y = 0; y < L; y++) {
                int yp = (y + 1 == L) ? 0 : y + 1;
                int dy = (yp - y) * s1;
                for (int x = 0; x < L; x++) {
                    int xp = (x + 1 == L) ? 0 : x + 1;
                    int dx = xp - x;
                    int b = x + y * s1 + z * s2 + t * s3;
                    int p01 = U[b] * U[b + dx + V] * U[b + dy] * U[b + V];
                    int p02 = U[b] * U[b + dx + 2 * V] * U[b + dz] * U[b + 2 * V];
                    int p12 = U[b + V] * U[b + dy + 2 * V] * U[b + dz + V] * U[b + 2 * V];
                    S_s += p01 + p02 + p12;
                    if (t == 0) S_s0 += p01 + p02 + p12;
                }
            }
        }

    int64_t *H = (int64_t *)calloc(nbins, sizeof(int64_t));
    double inv_w = nbins / (ps_hi - ps_lo);
    int n_therm = nsweeps / 3;
    double sum_p = 0, sum_p2 = 0;
    int64_t n_meas = 0;

    for (int sw = 0; sw < nsweeps; sw++) {
        for (int t = 0; t < Lt; t++) {
            int tp = (t + 1 == Lt) ? 0 : t + 1;
            int tm = (t == 0) ? Lt - 1 : t - 1;
            for (int z = 0; z < L; z++) {
                int zp = (z + 1 == L) ? 0 : z + 1;
                int zm = (z == 0) ? L - 1 : z - 1;
                for (int y = 0; y < L; y++) {
                    int yp = (y + 1 == L) ? 0 : y + 1;
                    int ym = (y == 0) ? L - 1 : y - 1;
                    for (int x = 0; x < L; x++) {
                        int xp = (x + 1 == L) ? 0 : x + 1;
                        int xm = (x == 0) ? L - 1 : x - 1;
                        int coord[4] = {x, y, z, t};
                        int cp[4] = {xp, yp, zp, tp};
                        int cm[4] = {xm, ym, zm, tm};
                        int base = x + y * s1 + z * s2 + t * s3;
                        for (int mu = 0; mu < 4; mu++) {
                            int b_pmu = base + (cp[mu] - coord[mu]) * stride[mu];
                            int ss = 0, st = 0;
                            for (int nu = 0; nu < 4; nu++) {
                                if (nu == mu) continue;
                                int dpn = (cp[nu] - coord[nu]) * stride[nu];
                                int dmn = (cm[nu] - coord[nu]) * stride[nu];
                                int stap = U[base + dpn + mu * V] * U[base + nu * V] * U[b_pmu + nu * V]
                                         + U[base + dmn + mu * V] * U[base + dmn + nu * V] * U[b_pmu + dmn + nu * V];
                                if (mu == 3 || nu == 3) st += stap;
                                else ss += stap;
                            }
                            int8_t u = U[base + mu * V];
                            int dS_s = -2 * u * ss;
                            int dS_t = -2 * u * st;
                            double ds = -(bs * dS_s + bt * dS_t);
                            if (mu < 3 && (mode == 0 || t == 0)) {
                                double p_old = (double)(mode == 0 ? S_s : S_s0) / norm;
                                double p_new = (double)((mode == 0 ? S_s : S_s0) + dS_s) / norm;
                                ds += 0.5 * K * ((p_new - p0) * (p_new - p0) - (p_old - p0) * (p_old - p0));
                            }
                            if (ds <= 0.0 || rand_u() < exp(-ds)) {
                                U[base + mu * V] = -u;
                                S_s += dS_s;
                                if (mu < 3 && t == 0) S_s0 += dS_s;
                            }
                        }
                    }
                }
            }
        }
        if (sw >= n_therm) {
            double p = (double)(mode == 0 ? S_s : S_s0) / norm;
            sum_p += p;
            sum_p2 += p * p;
            n_meas++;
            int b = (int)floor((p - ps_lo) * inv_w);
            if (b >= 0 && b < nbins) H[b]++;
        }
    }
    double mp = sum_p / n_meas, sp = sqrt(fmax(0.0, sum_p2 / n_meas - mp * mp));
    printf("{\"p0\":%.4f,\"K\":%.1f,\"mean_p\":%.5f,\"std_p\":%.5f,\"H\":[", p0, K, mp, sp);
    for (int b = 0; b < nbins; b++) printf("%s%lld", b ? "," : "", (long long)H[b]);
    printf("]}\n");
    free(U); free(H);
    return 0;
}
