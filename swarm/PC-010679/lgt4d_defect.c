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

// 4D Z2 LGT measuring Polyakov correlators PP(r), block std errors,
// and exact defect-sector observables <Ps>_{0,r}, <Pt>_{0,r}, and flux-tube profile
// <Bp(on axis)>_{0,r} - <Bp> vs <Bp(off axis)>_{0,r} - <Bp>.
// Usage: lgt4d_defect L Lt bs bt nsweeps init(0=cold,1=hot) seed [nblocks]
int main(int argc, char **argv) {
    if (argc < 8) {
        fprintf(stderr, "Usage: %s L Lt bs bt nsweeps init seed [nblocks]\n", argv[0]);
        return 1;
    }
    int L = atoi(argv[1]);
    int Lt = atoi(argv[2]);
    double bs = atof(argv[3]);
    double bt = atof(argv[4]);
    int nsweeps = atoi(argv[5]);
    int init_hot = atoi(argv[6]);
    rng_state = strtoull(argv[7], NULL, 10) + 1234567ULL;
    int nblocks = (argc >= 9) ? atoi(argv[8]) : 20;

    int V = L * L * L * Lt;
    int V3 = L * L * L;
    int8_t *U = (int8_t *)malloc((size_t)4 * V);
    int8_t *P = (int8_t *)malloc((size_t)V3);
    int *ps_slice = (int *)malloc((size_t)V3 * sizeof(int)); // sum over t of 3 spatial plaq at (x,y,z)
    if (!U || !P || !ps_slice) return 2;

    for (int i = 0; i < 4 * V; i++)
        U[i] = init_hot ? (rand_u() < 0.5 ? 1 : -1) : 1;

    int s0 = 1, s1 = L, s2 = L * L, s3 = V3;
    int stride[4] = {s0, s1, s2, s3};

    double acc_sp[5][3];
    for (int i = 0; i < 5; i++)
        for (int j = 0; j < 3; j++) {
            double ds = 2.0 * (bs * (2 * i - 4) + bt * (2 * j - 2));
            acc_sp[i][j] = ds <= 0 ? 1.0 : exp(-ds);
        }
    double acc_tm[7];
    for (int i = 0; i < 7; i++) {
        double ds = 2.0 * bt * (2 * i - 6);
        acc_tm[i] = ds <= 0 ? 1.0 : exp(-ds);
    }

    int max_r = L / 2;
    if (max_r > 6) max_r = 6;
    int n_therm = nsweeps / 3;
    int n_eff = nsweeps - n_therm;
    int meas_every = 2;
    int total_meas = n_eff / meas_every;
    if (total_meas < nblocks) nblocks = (total_meas > 0 ? total_meas : 1);
    int blk_size = total_meas / nblocks;

    // Accumulators per block
    double blk_ps[64] = {0}, blk_pt[64] = {0};
    double blk_PP[64][7] = {{0}};
    double blk_psPP[64][7] = {{0}};
    double blk_ptPP[64][7] = {{0}};
    double blk_onPP[64][7] = {{0}};  // avg Bp on the 4 plaquettes sharing each link of the line 0->r
    double blk_offPP[64][7] = {{0}}; // avg Bp shifted transversely by 1 (midpoint, perp)
    int blk_cnt[64] = {0};
    int cur_meas = 0;

    // Track tunneling: count fraction of sweeps in hot vs cold? Output min/max ps too.
    double min_ps = 2.0, max_ps = -2.0;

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
                            double p = (mu == 3) ? acc_tm[(u * st + 6) >> 1]
                                                 : acc_sp[(u * ss + 4) >> 1][(u * st + 2) >> 1];
                            if (p >= 1.0 || rand_u() < p) U[base + mu * V] = -u;
                        }
                    }
                }
            }
        }
        if (sw >= n_therm && ((sw - n_therm) % meas_every == 0)) {
            int bi = cur_meas / blk_size;
            if (bi >= nblocks) continue;
            cur_meas++;

            // Compute spatial plaquettes summed over t for each (x,y,z) and each orientation (01, 02, 12)
            double sp = 0, tp_sum = 0;
            // Store per-site per-t? Memory is small, just compute avg over t per (x,y,z) for 01, 02, 12!
            // Actually use integer sum over t for exactness.
            for (int b3 = 0; b3 < V3; b3++) ps_slice[b3] = 0;
            // Also keep per-(x,y,z) orientation averages as needed for axis-line Bp (only x-axis, y-axis, z-axis!)
            for (int t = 0; t < Lt; t++) {
                int tp = (t + 1 == Lt) ? 0 : t + 1;
                int dt = (tp - t) * s3;
                for (int z = 0; z < L; z++) {
                    int zp = (z + 1 == L) ? 0 : z + 1;
                    int dz = (zp - z) * s2;
                    for (int y = 0; y < L; y++) {
                        int yp = (y + 1 == L) ? 0 : y + 1;
                        int dy = (yp - y) * s1;
                        for (int x = 0; x < L; x++) {
                            int xp = (x + 1 == L) ? 0 : x + 1;
                            int dx = (xp - x);
                            int b3 = x + y * s1 + z * s2;
                            int b = b3 + t * s3;
                            int p01 = U[b] * U[b + dx + V] * U[b + dy] * U[b + V];
                            int p02 = U[b] * U[b + dx + 2 * V] * U[b + dz] * U[b + 2 * V];
                            int p12 = U[b + V] * U[b + dy + 2 * V] * U[b + dz + V] * U[b + 2 * V];
                            sp += p01 + p02 + p12;
                            // Wait: store p01+p02+p12 in ps_slice only for bulk; for on/off axis we recompute below
                            tp_sum += U[b + 3 * V] * U[b + dt] * U[b + dx + 3 * V] * U[b];
                            tp_sum += U[b + 3 * V] * U[b + dt + V] * U[b + dy + 3 * V] * U[b + V];
                            tp_sum += U[b + 3 * V] * U[b + dt + 2 * V] * U[b + dz + 3 * V] * U[b + 2 * V];
                        }
                    }
                }
            }
            double ps = sp / (3.0 * V);
            double pt = tp_sum / (3.0 * V);
            if (ps < min_ps) min_ps = ps;
            if (ps > max_ps) max_ps = ps;
            blk_ps[bi] += ps;
            blk_pt[bi] += pt;

            // Polyakov loops
            for (int b3 = 0; b3 < V3; b3++) {
                int8_t p = 1;
                for (int t = 0; t < Lt; t++) p *= U[b3 + t * s3 + 3 * V];
                P[b3] = p;
            }
            // Accumulate PP(r) over all sites and 3 axes; also measure flux-tube profile along axis pairs
            // For speed, subsample every 2nd site in x,y,z? Actually L<=8 so V3<=512, full sum is instant!
            // Store per-x-link avg over t of the 4 plaquettes touching link (x,y,z, dir=0)
            // Wait: 4 plaquettes touching x-link (x,y,z): p01(x,y,z), p01(x,y-1,z), p02(x,y,z), p02(x,y,z-1).
            for (int z = 0; z < L; z++) {
                int zp = (z + 1 == L) ? 0 : z + 1;
                int zm = (z == 0) ? L - 1 : z - 1;
                int dz = (zp - z) * s2, dzm = (zm - z) * s2;
                for (int y = 0; y < L; y++) {
                    int yp = (y + 1 == L) ? 0 : y + 1;
                    int ym = (y == 0) ? L - 1 : y - 1;
                    int dy = (yp - y) * s1, dym = (ym - y) * s1;
                    for (int x = 0; x < L; x++) {
                        int xp = (x + 1 == L) ? 0 : x + 1;
                        int dx = xp - x;
                        int b3 = x + y * s1 + z * s2;
                        int s_pl = 0;
                        for (int t = 0; t < Lt; t++) {
                            int b = b3 + t * s3;
                            int p01_a = U[b] * U[b + dx + V] * U[b + dy] * U[b + V];
                            int p01_b = U[b + dym] * U[b + dym + dx + V] * U[b] * U[b + dym + V];
                            int p02_a = U[b] * U[b + dx + 2 * V] * U[b + dz] * U[b + 2 * V];
                            int p02_b = U[b + dzm] * U[b + dzm + dx + 2 * V] * U[b] * U[b + dzm + 2 * V];
                            s_pl += p01_a + p01_b + p02_a + p02_b;
                        }
                        ps_slice[b3] = s_pl; // sum over t and 4 plaquettes around x-link at b3
                    }
                }
            }
            for (int r = 1; r <= max_r; r++) {
                double c = 0, on_s = 0, off_s = 0;
                double c_x = 0;
                for (int z = 0; z < L; z++) {
                    int z_off = (z + L / 2) % L;
                    for (int y = 0; y < L; y++) {
                        int y_off = (y + L / 2) % L;
                        for (int x = 0; x < L; x++) {
                            int b0 = x + y * s1 + z * s2;
                            int8_t p0 = P[b0];
                            int px = p0 * P[((x + r) % L) + y * s1 + z * s2];
                            int py = p0 * P[x + ((y + r) % L) * s1 + z * s2];
                            int pz = p0 * P[x + y * s1 + ((z + r) % L) * s2];
                            c += px + py + pz;
                            c_x += px;
                            // Avg over the r links on the straight x-segment from x to x+r
                            int sum_on = 0, sum_off = 0;
                            for (int k = 0; k < r; k++) {
                                int xk = (x + k) % L;
                                sum_on += ps_slice[xk + y * s1 + z * s2];
                                sum_off += ps_slice[xk + y_off * s1 + z_off * s2];
                            }
                            on_s += px * (sum_on / (4.0 * Lt * r));
                            off_s += px * (sum_off / (4.0 * Lt * r));
                        }
                    }
                }
                double pp_all = c / (3.0 * V3);
                blk_PP[bi][r] += pp_all;
                blk_psPP[bi][r] += ps * pp_all;
                blk_ptPP[bi][r] += pt * pp_all;
                blk_onPP[bi][r] += on_s / V3;
                blk_offPP[bi][r] += off_s / V3;
            }
            blk_cnt[bi]++;
        }
    }

    // Compute means and block standard errors
    double mps = 0, sps2 = 0, mpt = 0, spt2 = 0;
    for (int b = 0; b < nblocks; b++) {
        blk_ps[b] /= blk_cnt[b];
        blk_pt[b] /= blk_cnt[b];
        mps += blk_ps[b];
        mpt += blk_pt[b];
    }
    mps /= nblocks;
    mpt /= nblocks;
    for (int b = 0; b < nblocks; b++) {
        sps2 += (blk_ps[b] - mps) * (blk_ps[b] - mps);
        spt2 += (blk_pt[b] - mpt) * (blk_pt[b] - mpt);
    }
    double err_ps = (nblocks > 1) ? sqrt(sps2 / (nblocks * (nblocks - 1))) : 0.0;
    double err_pt = (nblocks > 1) ? sqrt(spt2 / (nblocks * (nblocks - 1))) : 0.0;

    printf("{\"L\":%d,\"Lt\":%d,\"bs\":%.6f,\"bt\":%.6f,\"hot\":%d,\"nblocks\":%d,\"nmeas\":%d,"
           "\"Ps\":%.6f,\"err_Ps\":%.6f,\"min_Ps\":%.4f,\"max_Ps\":%.4f,"
           "\"Pt\":%.6f,\"err_Pt\":%.6f,\"PP\":{",
           L, Lt, bs, bt, init_hot, nblocks, cur_meas, mps, err_ps, min_ps, max_ps, mpt, err_pt);

    for (int r = 1; r <= max_r; r++) {
        double m = 0, v = 0, m_ps = 0, m_pt = 0, m_on = 0, m_off = 0;
        for (int b = 0; b < nblocks; b++) {
            double x = blk_PP[b][r] / blk_cnt[b];
            m += x;
            m_ps += blk_psPP[b][r] / blk_cnt[b];
            m_pt += blk_ptPP[b][r] / blk_cnt[b];
            m_on += blk_onPP[b][r] / blk_cnt[b];
            m_off += blk_offPP[b][r] / blk_cnt[b];
        }
        m /= nblocks; m_ps /= nblocks; m_pt /= nblocks; m_on /= nblocks; m_off /= nblocks;
        for (int b = 0; b < nblocks; b++) {
            double x = blk_PP[b][r] / blk_cnt[b];
            v += (x - m) * (x - m);
        }
        double err = (nblocks > 1) ? sqrt(v / (nblocks * (nblocks - 1))) : 0.0;
        // Jackknife error for ratio m_on/m, m_off/m
        double ps_d = (fabs(m) > 1e-8) ? m_ps / m : 0.0;
        double pt_d = (fabs(m) > 1e-8) ? m_pt / m : 0.0;
        double on_d = (fabs(m) > 1e-8) ? m_on / m : 0.0;
        double off_d = (fabs(m) > 1e-8) ? m_off / m : 0.0;
        if (r > 1) printf(",");
        printf("\"%d\":{\"val\":%.6f,\"err\":%.6f,\"Ps_def\":%.6f,\"Pt_def\":%.6f,\"on_def\":%.6f,\"off_def\":%.6f}",
               r, m, err, ps_d, pt_d, on_d, off_d);
    }
    printf("}}\n");
    free(U); free(P); free(ps_slice);
    return 0;
}
