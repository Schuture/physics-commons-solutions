// sim_glass.cpp
// High-speed AVX2-vectorized C++17 Molecular Dynamics + FIRE Inherent-Structure Quenching
// for 3D Kob-Andersen binary mixtures (LJ-KA 2:1, LJ-KA 80:20, WCA-KA 80:20).
//
// Potential: u_{ab}(r) = 4 eps_{ab} [ (sig_{ab}/r)^12 - (sig_{ab}/r)^6 ] - u_{ab}(rc_{ab})
//   sig_AA = 1.0, sig_AB = 0.80, sig_BB = 0.88
//   eps_AA = 1.0, eps_AB = 1.50, eps_BB = 0.50
//   LJ:  rc_{ab} = 2.5 * sig_{ab}
//   WCA: rc_{ab} = 2^(1/6) * sig_{ab}
//
// Double-precision integration (time-reversible MTK Nose-Hoover NVT) with
// unit-stride SIMD-vectorized full neighbor list force kernel (split by neighbor species).
//
// Compile: g++ -O3 -march=native -ffast-math -funroll-loops -std=c++17 sim_glass.cpp -o sim_glass -lm

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>

struct Params {
    std::string model = "lj_ka21"; // lj_ka21, lj_ka8020, wca_ka8020
    int N = 1002;
    double rho = 1.40;
    double fracB = 1.0 / 3.0;
    double T = 0.55;
    double dt = 0.005;
    double tau_T = 0.5;
    double t_eq = 2000.0;
    double t_prod = 4000.0;
    double dt_samp = 2.0;
    int do_is = 1;
    int fire_max_steps = 120;
    double fire_tol = 1e-2;
    uint64_t seed = 42;
    std::string out_prefix = "traj";
    std::string init_file = "";
    std::string save_ckpt = "";
};

static const double SIG[2][2] = {{1.0, 0.80}, {0.80, 0.88}};
static const double EPS[2][2] = {{1.0, 1.50}, {1.50, 0.50}};

struct System {
    int N;
    double L, invL, halfL;
    float Lf, invLf;
    bool is_wca;
    double rc[2][2], rc2[2][2], rlist2_ab[2][2], u_shift[2][2], sig2[2][2], eps4[2][2], eps24[2][2];
    float rc2_f[2][2], u_shift_f[2][2], sig2_f[2][2], eps4_f[2][2], eps24_f[2][2];
    double rc_max, rlist_max, skin, half_skin2;

    std::vector<int> type;
    std::vector<double> x, y, z;       // wrapped in [0, L)
    std::vector<double> ux, uy, uz;    // unwrapped
    std::vector<double> vx, vy, vz;
    std::vector<double> fx, fy, fz;
    std::vector<float> xf, yf, zf;     // float copy for SIMD force kernel

    // Full neighbor lists per particle i, split by neighbor species s in {0, 1}
    std::vector<int> nb_head[2], nb_count[2], nb_idx[2];
    std::vector<double> ref_x, ref_y, ref_z;
    int ncell;
    std::vector<int> cell_head, cell_next;
    int rebuild_count = 0;

    double xi = 0.0;

    void init_tables(bool wca) {
        is_wca = wca;
        rc_max = 0.0;
        skin = wca ? 0.50 : 0.45;
        const double two16 = std::pow(2.0, 1.0 / 6.0);
        for (int a = 0; a < 2; ++a) {
            for (int b = 0; b < 2; ++b) {
                double s = SIG[a][b], e = EPS[a][b];
                sig2[a][b] = s * s;
                eps4[a][b] = 4.0 * e;
                eps24[a][b] = 24.0 * e;
                rc[a][b] = wca ? (two16 * s) : (2.5 * s);
                rc2[a][b] = rc[a][b] * rc[a][b];
                double rl = rc[a][b] + skin;
                rlist2_ab[a][b] = rl * rl;
                double sr2 = sig2[a][b] / rc2[a][b];
                double sr6 = sr2 * sr2 * sr2;
                u_shift[a][b] = 4.0 * e * (sr6 * sr6 - sr6);
                if (rc[a][b] > rc_max) rc_max = rc[a][b];

                rc2_f[a][b] = (float)rc2[a][b];
                sig2_f[a][b] = (float)sig2[a][b];
                eps4_f[a][b] = (float)eps4[a][b];
                eps24_f[a][b] = (float)eps24[a][b];
                u_shift_f[a][b] = (float)u_shift[a][b];
            }
        }
        rlist_max = rc_max + skin;
        half_skin2 = 0.25 * skin * skin;
    }

    void alloc(int n, double rho, double fracB, bool wca) {
        N = n;
        L = std::cbrt((double)N / rho);
        invL = 1.0 / L;
        halfL = 0.5 * L;
        Lf = (float)L;
        invLf = (float)invL;
        init_tables(wca);

        type.resize(N);
        int NB = (int)std::llround(N * fracB);
        int NA = N - NB;
        for (int i = 0; i < NA; ++i) type[i] = 0;
        for (int i = NA; i < N; ++i) type[i] = 1;

        x.assign(N, 0.0); y.assign(N, 0.0); z.assign(N, 0.0);
        ux.assign(N, 0.0); uy.assign(N, 0.0); uz.assign(N, 0.0);
        vx.assign(N, 0.0); vy.assign(N, 0.0); vz.assign(N, 0.0);
        fx.assign(N, 0.0); fy.assign(N, 0.0); fz.assign(N, 0.0);
        xf.assign(N, 0.0f); yf.assign(N, 0.0f); zf.assign(N, 0.0f);
        ref_x.assign(N, 0.0); ref_y.assign(N, 0.0); ref_z.assign(N, 0.0);

        ncell = std::max(3, (int)std::floor(L / rlist_max));
        cell_head.assign(ncell * ncell * ncell, -1);
        cell_next.assign(N, -1);
        for (int s = 0; s < 2; ++s) {
            nb_head[s].assign(N, 0);
            nb_count[s].assign(N, 0);
            nb_idx[s].reserve(N * (wca ? 20 : 120));
        }
    }

    inline double wrap(double v) const {
        v -= L * std::floor(v * invL);
        if (v >= L) v -= L;
        if (v < 0.0) v += L;
        return v;
    }

    inline double min_img(double d) const {
        if (d > halfL) d -= L;
        else if (d < -halfL) d += L;
        return d;
    }

    void build_nlist_from(const std::vector<double>& px,
                          const std::vector<double>& py,
                          const std::vector<double>& pz) {
        nb_idx[0].clear(); nb_idx[1].clear();
        for (int i = 0; i < N; ++i) {
            xf[i] = (float)px[i]; yf[i] = (float)py[i]; zf[i] = (float)pz[i];
            ref_x[i] = px[i]; ref_y[i] = py[i]; ref_z[i] = pz[i];
        }
        const float* __restrict__ XF = xf.data();
        const float* __restrict__ YF = yf.data();
        const float* __restrict__ ZF = zf.data();
        const int* __restrict__ T = type.data();
        const float rl2_f[2][2] = {
            {(float)rlist2_ab[0][0], (float)rlist2_ab[0][1]},
            {(float)rlist2_ab[1][0], (float)rlist2_ab[1][1]}
        };

        int nc = ncell;
        if (nc <= 3) {
            // Fast vectorized float O(N^2) build for small boxes
            std::vector<float> r2buf(N);
            for (int i = 0; i < N; ++i) {
                nb_head[0][i] = (int)nb_idx[0].size();
                nb_head[1][i] = (int)nb_idx[1].size();
                float xi_f = XF[i], yi_f = YF[i], zi_f = ZF[i];
                int ti = T[i];
                #pragma GCC ivdep
                for (int j = 0; j < N; ++j) {
                    float dx = xi_f - XF[j]; dx -= Lf * std::rintf(dx * invLf);
                    float dy = yi_f - YF[j]; dy -= Lf * std::rintf(dy * invLf);
                    float dz = zi_f - ZF[j]; dz -= Lf * std::rintf(dz * invLf);
                    r2buf[j] = dx * dx + dy * dy + dz * dz;
                }
                const float r2_0 = rl2_f[ti][0], r2_1 = rl2_f[ti][1];
                for (int j = 0; j < N; ++j) {
                    if (j == i) continue;
                    int tj = T[j];
                    if (r2buf[j] < (tj == 0 ? r2_0 : r2_1)) nb_idx[tj].push_back(j);
                }
                nb_count[0][i] = (int)nb_idx[0].size() - nb_head[0][i];
                nb_count[1][i] = (int)nb_idx[1].size() - nb_head[1][i];
            }
        } else {
            std::fill(cell_head.begin(), cell_head.end(), -1);
            float invcs = (float)nc / Lf;
            for (int i = 0; i < N; ++i) {
                int cx = std::min(nc - 1, std::max(0, (int)(XF[i] * invcs)));
                int cy = std::min(nc - 1, std::max(0, (int)(YF[i] * invcs)));
                int cz = std::min(nc - 1, std::max(0, (int)(ZF[i] * invcs)));
                int cid = (cx * nc + cy) * nc + cz;
                cell_next[i] = cell_head[cid];
                cell_head[cid] = i;
            }
            for (int i = 0; i < N; ++i) {
                nb_head[0][i] = (int)nb_idx[0].size();
                nb_head[1][i] = (int)nb_idx[1].size();
                float xi_f = XF[i], yi_f = YF[i], zi_f = ZF[i];
                int ti = T[i];
                int cx = std::min(nc - 1, std::max(0, (int)(xi_f * invcs)));
                int cy = std::min(nc - 1, std::max(0, (int)(yi_f * invcs)));
                int cz = std::min(nc - 1, std::max(0, (int)(zi_f * invcs)));
                for (int ox = -1; ox <= 1; ++ox) {
                    int nx = cx + ox; if (nx < 0) nx += nc; else if (nx >= nc) nx -= nc;
                    for (int oy = -1; oy <= 1; ++oy) {
                        int ny = cy + oy; if (ny < 0) ny += nc; else if (ny >= nc) ny -= nc;
                        for (int oz = -1; oz <= 1; ++oz) {
                            int nz = cz + oz; if (nz < 0) nz += nc; else if (nz >= nc) nz -= nc;
                            int cid = (nx * nc + ny) * nc + nz;
                            for (int j = cell_head[cid]; j != -1; j = cell_next[j]) {
                                if (j == i) continue;
                                float dx = xi_f - XF[j]; dx -= Lf * std::rintf(dx * invLf);
                                float dy = yi_f - YF[j]; dy -= Lf * std::rintf(dy * invLf);
                                float dz = zi_f - ZF[j]; dz -= Lf * std::rintf(dz * invLf);
                                int tj = T[j];
                                if (dx * dx + dy * dy + dz * dz < rl2_f[ti][tj]) nb_idx[tj].push_back(j);
                            }
                        }
                    }
                }
                nb_count[0][i] = (int)nb_idx[0].size() - nb_head[0][i];
                nb_count[1][i] = (int)nb_idx[1].size() - nb_head[1][i];
            }
        }
        rebuild_count++;
    }

    bool need_rebuild(const std::vector<double>& px,
                      const std::vector<double>& py,
                      const std::vector<double>& pz) const {
        for (int i = 0; i < N; ++i) {
            double dx = min_img(px[i] - ref_x[i]);
            double dy = min_img(py[i] - ref_y[i]);
            double dz = min_img(pz[i] - ref_z[i]);
            if (dx * dx + dy * dy + dz * dz > half_skin2) return true;
        }
        return false;
    }

    // Blazing-fast AVX2 8-wide unit-stride SIMD force kernel (full neighbor list, zero scatter, zero branches)
    double compute_forces_on(const std::vector<double>& px,
                             const std::vector<double>& py,
                             const std::vector<double>& pz,
                             std::vector<double>& pfx,
                             std::vector<double>& pfy,
                             std::vector<double>& pfz) {
        for (int i = 0; i < N; ++i) {
            xf[i] = (float)px[i]; yf[i] = (float)py[i]; zf[i] = (float)pz[i];
        }
        const float* __restrict__ XF = xf.data();
        const float* __restrict__ YF = yf.data();
        const float* __restrict__ ZF = zf.data();
        const int* __restrict__ T = type.data();
        const float locL = Lf, locInvL = invLf;

        alignas(32) float tx[512], ty[512], tz[512];
        double pe_twice = 0.0;

        for (int i = 0; i < N; ++i) {
            float xi_f = XF[i], yi_f = YF[i], zi_f = ZF[i];
            int ti = T[i];
            float fxi = 0.0f, fyi = 0.0f, fzi = 0.0f, pei = 0.0f;

            for (int s = 0; s < 2; ++s) {
                int M = nb_count[s][i];
                if (M == 0) continue;
                const int* __restrict__ nb = &nb_idx[s][nb_head[s][i]];
                const float loc_rc2 = rc2_f[ti][s];
                const float loc_s2  = sig2_f[ti][s];
                const float loc_e4  = eps4_f[ti][s];
                const float loc_e24 = eps24_f[ti][s];
                const float loc_ush = u_shift_f[ti][s];

                // Gather into L1-resident aligned buffer (handles arbitrary M in chunks of 512)
                for (int off = 0; off < M; off += 512) {
                    int cnt = std::min(512, M - off);
                    for (int k = 0; k < cnt; ++k) {
                        int j = nb[off + k];
                        tx[k] = XF[j]; ty[k] = YF[j]; tz[k] = ZF[j];
                    }
                    #pragma GCC ivdep
                    for (int k = 0; k < cnt; ++k) {
                        float dx = xi_f - tx[k]; dx -= locL * std::rintf(dx * locInvL);
                        float dy = yi_f - ty[k]; dy -= locL * std::rintf(dy * locInvL);
                        float dz = zi_f - tz[k]; dz -= locL * std::rintf(dz * locInvL);
                        float r2 = dx * dx + dy * dy + dz * dz;
                        float mask = (r2 < loc_rc2) ? 1.0f : 0.0f;
                        float invr2 = mask / (r2 + 1e-12f);
                        float sr2 = loc_s2 * invr2;
                        float sr6 = sr2 * sr2 * sr2;
                        float sr12 = sr6 * sr6;
                        pei += mask * (loc_e4 * (sr12 - sr6) - loc_ush);
                        float fm = loc_e24 * (2.0f * sr12 - sr6) * invr2;
                        fxi += fm * dx;
                        fyi += fm * dy;
                        fzi += fm * dz;
                    }
                }
            }
            pfx[i] = (double)fxi;
            pfy[i] = (double)fyi;
            pfz[i] = (double)fzi;
            pe_twice += (double)pei;
        }
        return 0.5 * pe_twice;
    }

    void init_lattice(uint64_t seed, double Tinit) {
        std::mt19937_64 rng(seed);
        int m = (int)std::ceil(std::cbrt((double)N));
        double a = L / m;
        int idx = 0;
        for (int ix = 0; ix < m && idx < N; ++ix)
            for (int iy = 0; iy < m && idx < N; ++iy)
                for (int iz = 0; iz < m && idx < N; ++iz) {
                    x[idx] = (ix + 0.5) * a;
                    y[idx] = (iy + 0.5) * a;
                    z[idx] = (iz + 0.5) * a;
                    ux[idx] = x[idx]; uy[idx] = y[idx]; uz[idx] = z[idx];
                    idx++;
                }
        std::shuffle(type.begin(), type.end(), rng);
        draw_velocities(rng, Tinit);
        build_nlist_from(x, y, z);
        compute_forces_on(x, y, z, fx, fy, fz);
    }

    void draw_velocities(std::mt19937_64& rng, double T) {
        std::normal_distribution<double> nd(0.0, std::sqrt(T));
        double svx = 0, svy = 0, svz = 0;
        for (int i = 0; i < N; ++i) {
            vx[i] = nd(rng); vy[i] = nd(rng); vz[i] = nd(rng);
            svx += vx[i]; svy += vy[i]; svz += vz[i];
        }
        svx /= N; svy /= N; svz /= N;
        double ke = 0.0;
        for (int i = 0; i < N; ++i) {
            vx[i] -= svx; vy[i] -= svy; vz[i] -= svz;
            ke += 0.5 * (vx[i] * vx[i] + vy[i] * vy[i] + vz[i] * vz[i]);
        }
        double scale = std::sqrt(1.5 * (N - 1) * T / ke);
        for (int i = 0; i < N; ++i) {
            vx[i] *= scale; vy[i] *= scale; vz[i] *= scale;
        }
        xi = 0.0;
    }

    void zero_com_velocity() {
        double svx = 0, svy = 0, svz = 0;
        for (int i = 0; i < N; ++i) { svx += vx[i]; svy += vy[i]; svz += vz[i]; }
        svx /= N; svy /= N; svz /= N;
        for (int i = 0; i < N; ++i) { vx[i] -= svx; vy[i] -= svy; vz[i] -= svz; }
    }

    double step_nh(double dt, double T_target, double tau_T) {
        const double dof = 3.0 * (N - 1);
        const double Q = dof * T_target * tau_T * tau_T;
        const double hdt = 0.5 * dt;

        double ke = 0.0;
        for (int i = 0; i < N; ++i) ke += 0.5 * (vx[i] * vx[i] + vy[i] * vy[i] + vz[i] * vz[i]);
        double G = (2.0 * ke - dof * T_target) / Q;
        xi += 0.5 * hdt * G;
        double s1 = std::exp(-hdt * xi);
        for (int i = 0; i < N; ++i) { vx[i] *= s1; vy[i] *= s1; vz[i] *= s1; }
        ke *= s1 * s1;
        G = (2.0 * ke - dof * T_target) / Q;
        xi += 0.5 * hdt * G;

        for (int i = 0; i < N; ++i) {
            vx[i] += hdt * fx[i];
            vy[i] += hdt * fy[i];
            vz[i] += hdt * fz[i];
            double dx = dt * vx[i], dy = dt * vy[i], dz = dt * vz[i];
            ux[i] += dx; uy[i] += dy; uz[i] += dz;
            x[i] = wrap(x[i] + dx);
            y[i] = wrap(y[i] + dy);
            z[i] = wrap(z[i] + dz);
        }

        if (need_rebuild(x, y, z)) build_nlist_from(x, y, z);
        double pe = compute_forces_on(x, y, z, fx, fy, fz);

        ke = 0.0;
        for (int i = 0; i < N; ++i) {
            vx[i] += hdt * fx[i];
            vy[i] += hdt * fy[i];
            vz[i] += hdt * fz[i];
            ke += 0.5 * (vx[i] * vx[i] + vy[i] * vy[i] + vz[i] * vz[i]);
        }

        G = (2.0 * ke - dof * T_target) / Q;
        xi += 0.5 * hdt * G;
        double s2 = std::exp(-hdt * xi);
        for (int i = 0; i < N; ++i) { vx[i] *= s2; vy[i] *= s2; vz[i] *= s2; }
        ke *= s2 * s2;
        G = (2.0 * ke - dof * T_target) / Q;
        xi += 0.5 * hdt * G;
        return pe;
    }

    std::pair<double, int> quench_fire(std::vector<double>& is_ux,
                                       std::vector<double>& is_uy,
                                       std::vector<double>& is_uz,
                                       int max_steps, double frms_tol) {
        std::vector<double> qx = x, qy = y, qz = z;
        std::vector<double> qvx(N, 0.0), qvy(N, 0.0), qvz(N, 0.0);
        std::vector<double> qfx(N, 0.0), qfy(N, 0.0), qfz(N, 0.0);
        is_ux = ux; is_uy = uy; is_uz = uz;

        int rb_before = rebuild_count;
        double pe = compute_forces_on(qx, qy, qz, qfx, qfy, qfz);

        double dt_f = 0.005;
        const double dt_max = 0.030;
        const double dt_min = 1e-4;
        const double f_inc = 1.1;
        const double f_dec = 0.5;
        const double alpha_start = 0.1;
        const double f_alpha = 0.99;
        const int N_min = 5;
        double alpha = alpha_start;
        int n_pos = 0;
        int step = 0;
        const double max_disp = 0.05;

        for (step = 0; step < max_steps; ++step) {
            double f2sum = 0.0;
            for (int i = 0; i < N; ++i)
                f2sum += qfx[i] * qfx[i] + qfy[i] * qfy[i] + qfz[i] * qfz[i];
            if (f2sum < 3.0 * N * frms_tol * frms_tol) break;

            double P = 0.0, v2sum = 0.0;
            for (int i = 0; i < N; ++i) {
                qvx[i] += dt_f * qfx[i];
                qvy[i] += dt_f * qfy[i];
                qvz[i] += dt_f * qfz[i];
                P += qvx[i] * qfx[i] + qvy[i] * qfy[i] + qvz[i] * qfz[i];
                v2sum += qvx[i] * qvx[i] + qvy[i] * qvy[i] + qvz[i] * qvz[i];
            }
            if (P > 0.0) {
                double ratio = (f2sum > 0.0) ? std::sqrt(v2sum / f2sum) : 0.0;
                double c1 = 1.0 - alpha, c2 = alpha * ratio;
                for (int i = 0; i < N; ++i) {
                    qvx[i] = c1 * qvx[i] + c2 * qfx[i];
                    qvy[i] = c1 * qvy[i] + c2 * qfy[i];
                    qvz[i] = c1 * qvz[i] + c2 * qfz[i];
                }
                n_pos++;
                if (n_pos > N_min) { dt_f = std::min(dt_f * f_inc, dt_max); alpha *= f_alpha; }
            } else {
                std::fill(qvx.begin(), qvx.end(), 0.0);
                std::fill(qvy.begin(), qvy.end(), 0.0);
                std::fill(qvz.begin(), qvz.end(), 0.0);
                dt_f = std::max(dt_f * f_dec, dt_min);
                alpha = alpha_start;
                n_pos = 0;
            }

            double max_dr2 = 0.0;
            for (int i = 0; i < N; ++i) {
                double dx = dt_f * qvx[i], dy = dt_f * qvy[i], dz = dt_f * qvz[i];
                double dr2 = dx * dx + dy * dy + dz * dz;
                if (dr2 > max_dr2) max_dr2 = dr2;
            }
            double eff_dt = (max_dr2 > max_disp * max_disp) ? (dt_f * max_disp / std::sqrt(max_dr2)) : dt_f;
            for (int i = 0; i < N; ++i) {
                double dx = eff_dt * qvx[i], dy = eff_dt * qvy[i], dz = eff_dt * qvz[i];
                is_ux[i] += dx; is_uy[i] += dy; is_uz[i] += dz;
                qx[i] = wrap(qx[i] + dx);
                qy[i] = wrap(qy[i] + dy);
                qz[i] = wrap(qz[i] + dz);
            }
            if (need_rebuild(qx, qy, qz)) build_nlist_from(qx, qy, qz);
            pe = compute_forces_on(qx, qy, qz, qfx, qfy, qfz);
        }

        if (rebuild_count != rb_before || need_rebuild(x, y, z)) build_nlist_from(x, y, z);
        return {pe, step};
    }

    void save_checkpoint(const std::string& path) const {
        std::ofstream f(path, std::ios::binary);
        int32_t n32 = N;
        f.write((char*)&n32, 4); f.write((char*)&L, 8);
        f.write((char*)type.data(), N * sizeof(int));
        f.write((char*)x.data(), N * sizeof(double));
        f.write((char*)y.data(), N * sizeof(double));
        f.write((char*)z.data(), N * sizeof(double));
        f.write((char*)vx.data(), N * sizeof(double));
        f.write((char*)vy.data(), N * sizeof(double));
        f.write((char*)vz.data(), N * sizeof(double));
        f.write((char*)&xi, sizeof(double));
    }

    bool load_checkpoint(const std::string& path) {
        std::ifstream f(path, std::ios::binary);
        if (!f) return false;
        int32_t n32 = 0; double Lfile = 0.0;
        f.read((char*)&n32, 4); f.read((char*)&Lfile, 8);
        if (n32 != N || std::abs(Lfile - L) > 1e-6) return false;
        f.read((char*)type.data(), N * sizeof(int));
        f.read((char*)x.data(), N * sizeof(double));
        f.read((char*)y.data(), N * sizeof(double));
        f.read((char*)z.data(), N * sizeof(double));
        f.read((char*)vx.data(), N * sizeof(double));
        f.read((char*)vy.data(), N * sizeof(double));
        f.read((char*)vz.data(), N * sizeof(double));
        f.read((char*)&xi, sizeof(double));
        for (int i = 0; i < N; ++i) {
            x[i] = wrap(x[i]); y[i] = wrap(y[i]); z[i] = wrap(z[i]);
            ux[i] = x[i]; uy[i] = y[i]; uz[i] = z[i];
        }
        build_nlist_from(x, y, z);
        compute_forces_on(x, y, z, fx, fy, fz);
        return true;
    }
};

void parse_args(int argc, char** argv, Params& p) {
    for (int i = 1; i < argc; ++i) {
        std::string k = argv[i];
        auto next = [&]() -> std::string { return argv[++i]; };
        if (k == "--model") p.model = next();
        else if (k == "--N") p.N = std::stoi(next());
        else if (k == "--T") p.T = std::stod(next());
        else if (k == "--dt") p.dt = std::stod(next());
        else if (k == "--tau_T") p.tau_T = std::stod(next());
        else if (k == "--t_eq") p.t_eq = std::stod(next());
        else if (k == "--t_prod") p.t_prod = std::stod(next());
        else if (k == "--dt_samp") p.dt_samp = std::stod(next());
        else if (k == "--do_is") p.do_is = std::stoi(next());
        else if (k == "--fire_steps") p.fire_max_steps = std::stoi(next());
        else if (k == "--fire_tol") p.fire_tol = std::stod(next());
        else if (k == "--seed") p.seed = std::stoull(next());
        else if (k == "--out") p.out_prefix = next();
        else if (k == "--init") p.init_file = next();
        else if (k == "--save_ckpt") p.save_ckpt = next();
        else { std::cerr << "Unknown arg: " << k << "\n"; std::exit(1); }
    }
    if (p.model == "lj_ka21") { p.rho = 1.40; p.fracB = 1.0 / 3.0; }
    else if (p.model == "lj_ka8020") { p.rho = 1.20; p.fracB = 0.20; }
    else if (p.model == "wca_ka8020") { p.rho = 1.20; p.fracB = 0.20; }
    else { std::cerr << "Unknown model: " << p.model << "\n"; std::exit(1); }
}

int main(int argc, char** argv) {
    Params p;
    parse_args(argc, argv, p);
    bool is_wca = (p.model == "wca_ka8020");
    auto t_start = std::chrono::steady_clock::now();

    System sys;
    sys.alloc(p.N, p.rho, p.fracB, is_wca);
    std::mt19937_64 rng(p.seed);

    if (!p.init_file.empty()) {
        if (!sys.load_checkpoint(p.init_file)) {
            std::cerr << "Failed to load checkpoint " << p.init_file << "\n";
            return 1;
        }
        sys.draw_velocities(rng, p.T);
    } else {
        double T_high = std::max(2.0, 2.5 * p.T);
        sys.init_lattice(p.seed, T_high);
        int melt_steps = (int)std::llround(40.0 / p.dt);
        for (int s = 0; s < melt_steps; ++s) {
            sys.step_nh(p.dt, T_high, p.tau_T);
            if ((s & 1023) == 0) sys.zero_com_velocity();
        }
        int cool_steps = (int)std::llround(60.0 / p.dt);
        for (int s = 0; s < cool_steps; ++s) {
            double frac = (double)(s + 1) / cool_steps;
            sys.step_nh(p.dt, T_high + frac * (p.T - T_high), p.tau_T);
            if ((s & 1023) == 0) sys.zero_com_velocity();
        }
    }

    int eq_steps = (int)std::llround(p.t_eq / p.dt);
    double pe_q3 = 0, pe_q4 = 0; int c3 = 0, c4 = 0;
    for (int s = 0; s < eq_steps; ++s) {
        double pe = sys.step_nh(p.dt, p.T, p.tau_T);
        if ((s & 4095) == 0) sys.zero_com_velocity();
        if (s >= eq_steps / 2 && (s % 200 == 0)) {
            if (s < 3 * eq_steps / 4) { pe_q3 += pe / p.N; c3++; }
            else { pe_q4 += pe / p.N; c4++; }
        }
    }
    sys.zero_com_velocity();
    for (int i = 0; i < p.N; ++i) { sys.ux[i] = sys.x[i]; sys.uy[i] = sys.y[i]; sys.uz[i] = sys.z[i]; }
    auto t_after_eq = std::chrono::steady_clock::now();

    if (p.t_prod <= 0.0) {
        if (!p.save_ckpt.empty()) sys.save_checkpoint(p.save_ckpt);
        double sec = std::chrono::duration<double>(t_after_eq - t_start).count();
        std::printf("EQ_DONE model=%s N=%d T=%.4f sec=%.2f pe_q3=%.5f pe_q4=%.5f rb=%d\n",
                    p.model.c_str(), p.N, p.T, sec, c3 ? pe_q3 / c3 : 0.0, c4 ? pe_q4 / c4 : 0.0,
                    sys.rebuild_count);
        std::fflush(stdout);
        return 0;
    }

    int steps_per_samp = std::max(1, (int)std::llround(p.dt_samp / p.dt));
    double actual_dt_samp = steps_per_samp * p.dt;
    int n_frames = (int)std::floor(p.t_prod / actual_dt_samp) + 1;

    std::string traj_path = p.out_prefix + ".bin";
    std::ofstream fout(traj_path, std::ios::binary);
    int32_t magic = 0x474C4153, n32 = p.N, nf32 = n_frames, dis32 = p.do_is;
    fout.write((char*)&magic, 4); fout.write((char*)&n32, 4);
    fout.write((char*)&nf32, 4);  fout.write((char*)&dis32, 4);
    fout.write((char*)&sys.L, 8); fout.write((char*)&p.T, 8);
    fout.write((char*)&actual_dt_samp, 8);
    std::vector<int32_t> t32(p.N);
    for (int i = 0; i < p.N; ++i) t32[i] = sys.type[i];
    fout.write((char*)t32.data(), p.N * 4);

    std::vector<float> buf(3 * p.N);
    std::vector<double> is_ux, is_uy, is_uz;
    double pe_sum = 0, pe_is_sum = 0, T_sum = 0;
    double pe_h1 = 0, pe_h2 = 0, pe_is_h1 = 0, pe_is_h2 = 0;
    int nh1 = 0, nh2 = 0;
    long long total_fire_steps = 0;
    double fire_sec = 0.0;

    auto write_frame = [&](int fidx, double pe_cur) {
        double ke = 0.0;
        for (int i = 0; i < p.N; ++i) {
            ke += 0.5 * (sys.vx[i] * sys.vx[i] + sys.vy[i] * sys.vy[i] + sys.vz[i] * sys.vz[i]);
            buf[3 * i + 0] = (float)sys.ux[i];
            buf[3 * i + 1] = (float)sys.uy[i];
            buf[3 * i + 2] = (float)sys.uz[i];
        }
        T_sum += 2.0 * ke / (3.0 * (p.N - 1));
        pe_sum += pe_cur / p.N;
        fout.write((char*)buf.data(), 3 * p.N * sizeof(float));

        double pe_is = 0.0;
        if (p.do_is) {
            auto tf0 = std::chrono::steady_clock::now();
            auto [peq, fsteps] = sys.quench_fire(is_ux, is_uy, is_uz, p.fire_max_steps, p.fire_tol);
            fire_sec += std::chrono::duration<double>(std::chrono::steady_clock::now() - tf0).count();
            pe_is = peq / p.N;
            total_fire_steps += fsteps;
            pe_is_sum += pe_is;
            for (int i = 0; i < p.N; ++i) {
                buf[3 * i + 0] = (float)is_ux[i];
                buf[3 * i + 1] = (float)is_uy[i];
                buf[3 * i + 2] = (float)is_uz[i];
            }
            fout.write((char*)buf.data(), 3 * p.N * sizeof(float));
        }
        if (fidx < n_frames / 2) { pe_h1 += pe_cur / p.N; pe_is_h1 += pe_is; nh1++; }
        else { pe_h2 += pe_cur / p.N; pe_is_h2 += pe_is; nh2++; }
    };

    double pe_cur = sys.compute_forces_on(sys.x, sys.y, sys.z, sys.fx, sys.fy, sys.fz);
    write_frame(0, pe_cur);

    for (int f = 1; f < n_frames; ++f) {
        for (int s = 0; s < steps_per_samp; ++s) pe_cur = sys.step_nh(p.dt, p.T, p.tau_T);
        if ((f & 15) == 0) sys.zero_com_velocity();
        write_frame(f, pe_cur);
    }
    fout.close();
    if (!p.save_ckpt.empty()) sys.save_checkpoint(p.save_ckpt);

    auto t_end = std::chrono::steady_clock::now();
    double eq_sec = std::chrono::duration<double>(t_after_eq - t_start).count();
    double prod_sec = std::chrono::duration<double>(t_end - t_after_eq).count();
    std::printf("DONE model=%s N=%d L=%.4f T=%.4f(meas=%.4f) F=%d dt_s=%.2f "
                "pe=%.5f(h1=%.5f,h2=%.5f) pe_is=%.5f(h1=%.5f,h2=%.5f) "
                "avg_fire=%.1f rb=%d nb=%zu eq_s=%.2f prod_s=%.2f fire_s=%.2f\n",
                p.model.c_str(), p.N, sys.L, p.T, T_sum / n_frames, n_frames, actual_dt_samp,
                pe_sum / n_frames, nh1 ? pe_h1 / nh1 : 0.0, nh2 ? pe_h2 / nh2 : 0.0,
                p.do_is ? pe_is_sum / n_frames : 0.0,
                (p.do_is && nh1) ? pe_is_h1 / nh1 : 0.0,
                (p.do_is && nh2) ? pe_is_h2 / nh2 : 0.0,
                p.do_is ? (double)total_fire_steps / n_frames : 0.0,
                sys.rebuild_count,
                sys.nb_idx[0].size() + sys.nb_idx[1].size(),
                eq_sec, prod_sec, fire_sec);
    std::fflush(stdout);
    return 0;
}
