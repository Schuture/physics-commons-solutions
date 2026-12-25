#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>

// Fast xorshift64 RNG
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

// 4D Z2 LGT on LxLxLxLt periodic lattice (mu = 0,1,2 spatial, mu = 3 temporal)
// Action: -beta_s * sum_{space plaq} U_p - beta_t * sum_{time plaq} U_p
int main(int argc, char **argv) {
    if (argc < 6) {
        fprintf(stderr, "Usage: %s L Lt beta_s beta_t nsweeps init(0=cold,1=hot) [seed]\n", argv[0]);
        return 1;
    }
    int L = atoi(argv[1]);
    int Lt = atoi(argv[2]);
    double bs = atof(argv[3]);
    double bt = atof(argv[4]);
    int nsweeps = atoi(argv[5]);
    int init_hot = atoi(argv[6]);
    if (argc >= 8) rng_state = strtoull(argv[7], NULL, 10) + 1234567ULL;

    int V = L * L * L * Lt;
    int8_t *U = (int8_t *)malloc((size_t)4 * V);
    if (!U) return 2;
    for (int i = 0; i < 4 * V; i++) {
        U[i] = init_hot ? (rand_u() < 0.5 ? 1 : -1) : 1;
    }

    int s0 = 1, s1 = L, s2 = L * L, s3 = L * L * L;
    int stride[4] = {s0, s1, s2, s3};
    int dim[4] = {L, L, L, Lt};

    // Precompute staple lookup tables? Too much mem for large L? 4*V*6*3*4 bytes ~ 72*V bytes (for 8^4: 300KB!).
    // Actually just index arithmetic is fast and tiny RAM!
    double exp_s[7], exp_t[7];
    // For a link in dir mu: 6 staples (3 pairs of +nu, -nu for nu != mu).
    // If mu == 3 (temporal): all 6 plaquettes are temporal (beta_t).
    // If mu < 3 (spatial): 4 spatial (beta_s), 2 temporal (beta_t).
    int n_therm = nsweeps / 3;
    double sum_ps = 0, sum_pt = 0, sum_ps2 = 0, sum_pt2 = 0;
    int n_meas = 0;
    // Polyakov loop P(x,y,z) = prod_{t=0..Lt-1} U[x,y,z,t,3]
    double sum_PP[8] = {0}; // r = 0..min(L/2,7)

    int max_r = L / 2;
    if (max_r > 7) max_r = 7;

    int8_t *P = (int8_t *)malloc(L * L * L);

    // Precompute acceptance table: dS = 2 * U * (bs * ss + bt * st)
    // ss in {-4,-2,0,2,4}, st in {-2,0,2} (for spatial) or ss=0, st in {-6,-4,-2,0,2,4,6} (temporal)
    double acc_sp[5][3]; // idx (ss+4)/2, (st+2)/2
    for (int i = 0; i < 5; i++)
        for (int j = 0; j < 3; j++) {
            double ds = 2.0 * (bs * (2*i - 4) + bt * (2*j - 2));
            acc_sp[i][j] = ds <= 0 ? 1.0 : exp(-ds);
        }
    double acc_tm[7]; // (st+6)/2
    for (int i = 0; i < 7; i++) {
        double ds = 2.0 * bt * (2*i - 6);
        acc_tm[i] = ds <= 0 ? 1.0 : exp(-ds);
    }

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
                        int base = x + y*s1 + z*s2 + t*s3;
                        for (int mu = 0; mu < 4; mu++) {
                            int b_pmu = base + (cp[mu] - coord[mu]) * stride[mu];
                            int ss = 0, st = 0;
                            for (int nu = 0; nu < 4; nu++) {
                                if (nu == mu) continue;
                                int dpn = (cp[nu] - coord[nu]) * stride[nu];
                                int dmn = (cm[nu] - coord[nu]) * stride[nu];
                                int stap = U[base + dpn + mu*V] * U[base + nu*V] * U[b_pmu + nu*V]
                                         + U[base + dmn + mu*V] * U[base + dmn + nu*V] * U[b_pmu + dmn + nu*V];
                                if (mu == 3 || nu == 3) st += stap;
                                else ss += stap;
                            }
                            int8_t u = U[base + mu*V];
                            double p;
                            if (mu == 3) {
                                int idx = (u * st + 6) >> 1;
                                p = acc_tm[idx];
                            } else {
                                int is = (u * ss + 4) >> 1;
                                int it = (u * st + 2) >> 1;
                                p = acc_sp[is][it];
                            }
                            if (p >= 1.0 || rand_u() < p) {
                                U[base + mu*V] = -u;
                            }
                        }
                    }
                }
            }
        }
        if (sw >= n_therm && (sw % 2 == 0)) {
            double ps = 0, pt = 0;
            for (int t = 0; t < Lt; t++) {
                int tp = (t + 1 == Lt) ? 0 : t + 1;
                for (int z = 0; z < L; z++) {
                    int zp = (z + 1 == L) ? 0 : z + 1;
                    for (int y = 0; y < L; y++) {
                        int yp = (y + 1 == L) ? 0 : y + 1;
                        for (int x = 0; x < L; x++) {
                            int xp = (x + 1 == L) ? 0 : x + 1;
                            int cp[4] = {xp, yp, zp, tp};
                            int coord[4] = {x, y, z, t};
                            int b = x + y*s1 + z*s2 + t*s3;
                            for (int mu = 0; mu < 4; mu++) {
                                int b_pmu = b + (cp[mu] - coord[mu]) * stride[mu];
                                for (int nu = mu + 1; nu < 4; nu++) {
                                    int b_pnu = b + (cp[nu] - coord[nu]) * stride[nu];
                                    int w = U[b + mu*V] * U[b_pmu + nu*V] * U[b_pnu + mu*V] * U[b + nu*V];
                                    if (nu == 3) pt += w;
                                    else ps += w;
                                }
                            }
                        }
                    }
                }
            }
            ps /= (3.0 * V);
            pt /= (3.0 * V);
            sum_ps += ps; sum_pt += pt;
            sum_ps2 += ps*ps; sum_pt2 += pt*pt;
            // Polyakov loop correlator
            for (int z = 0; z < L; z++)
                for (int y = 0; y < L; y++)
                    for (int x = 0; x < L; x++) {
                        int8_t p = 1;
                        int b = x + y*s1 + z*s2;
                        for (int t = 0; t < Lt; t++) p *= U[b + t*s3 + 3*V];
                        P[b] = p;
                    }
            for (int r = 0; r <= max_r; r++) {
                double c = 0;
                for (int z = 0; z < L; z++)
                    for (int y = 0; y < L; y++)
                        for (int x = 0; x < L; x++) {
                            int8_t p0 = P[x + y*s1 + z*s2];
                            c += p0 * P[((x+r)%L) + y*s1 + z*s2];
                            c += p0 * P[x + ((y+r)%L)*s1 + z*s2];
                            c += p0 * P[x + y*s1 + ((z+r)%L)*s2];
                        }
                sum_PP[r] += c / (3.0 * L * L * L);
            }
            n_meas++;
        }
    }
    double mps = sum_ps / n_meas, mpt = sum_pt / n_meas;
    double sps = sqrt(fmax(0.0, sum_ps2/n_meas - mps*mps));
    double spt = sqrt(fmax(0.0, sum_pt2/n_meas - mpt*mpt));
    printf("L=%d Lt=%d bs=%.4f bt=%.4f hot=%d | <Ps>=%.4f(std=%.4f) <Pt>=%.4f(std=%.4f) | PP:",
           L, Lt, bs, bt, init_hot, mps, sps, mpt, spt);
    for (int r = 1; r <= max_r; r++) printf(" r%d=%.4f", r, sum_PP[r]/n_meas);
    printf("\n");
    free(U); free(P);
    return 0;
}
