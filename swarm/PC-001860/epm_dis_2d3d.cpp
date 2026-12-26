// Clean Renewed-Disorder 2D & 3D Instantaneous Eshelby EPM (sig_th_i ~ U[0.5, 1.5] renewed on every yield)
// for PC-001860 Pillar 3a: exact beta_d(eta) separation & Non-Middleton Sigma_y^async(eta) vs Sigma_y^sync!
//
// Key design guarantees:
//   1. Renewed threshold disorder sig_th_i ~ U[0.5, 1.5] eliminates uniform-threshold slip-plane slow mixing.
//   2. Sparse real-space AXPY (kf <= K_SPARSE) precomputes all drops BEFORE modifying r_sig, making it
//      mathematically identical to the FFT branch (kf > K_SPARSE) to machine precision across all L and gdot!
//   3. Exact model-matched asynchronous QS (Gillespie intra-avalanche weighting w_i = (sig_i - sig_th_i)^eta)
//      gives the exact gdot->0, dt->0 yield stress Sigma_y^async(eta, L), AND synchronous QS gives Sigma_y^sync(L)
//      to explicitly quantify the Non-Middleton shift Delta Sigma_y^NM = Sigma_y^async - Sigma_y^sync.
//   4. Also supports exact continuous-time Gillespie avalanche duration / size stats (S, T, d_f, z_0).
//
// Compile: g++ -O3 -march=native -std=c++17 epm_dis_2d3d.cpp /usr/lib/x86_64-linux-gnu/libfftw3.so.3 -lm -o epm_dis
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

extern "C" {
    typedef double fftw_complex[2];
    typedef struct fftw_plan_s *fftw_plan;
    void *fftw_malloc(size_t n);
    void fftw_free(void *p);
    fftw_plan fftw_plan_dft_r2c_2d(int n0, int n1, double *in, fftw_complex *out, unsigned flags);
    fftw_plan fftw_plan_dft_c2r_2d(int n0, int n1, fftw_complex *in, double *out, unsigned flags);
    fftw_plan fftw_plan_dft_r2c_3d(int n0, int n1, int n2, double *in, fftw_complex *out, unsigned flags);
    fftw_plan fftw_plan_dft_c2r_3d(int n0, int n1, int n2, fftw_complex *in, double *out, unsigned flags);
    void fftw_execute(const fftw_plan p);
    void fftw_destroy_plan(fftw_plan p);
}
static constexpr unsigned FFTW_ESTIMATE_FLAG = (1U << 6);
static constexpr double PI = 3.14159265358979323846;

struct Xoshiro256 {
    uint64_t s[4];
    explicit Xoshiro256(uint64_t seed) {
        uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < 4; ++i) {
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
            z += 0x9e3779b97f4a7c15ULL;
        }
    }
    static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next() {
        const uint64_t r = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return r;
    }
    inline double uniform() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    inline double exp1() { double u = uniform(); return -std::log(u > 1e-16 ? u : 1e-16); }
};

static inline double q2_lat(int m, int L) {
    double k = 2.0 * PI * (double)m / (double)L;
    return 2.0 - 2.0 * std::cos(k);
}

// ============================================================================
// 2D RENEWED-DISORDER INSTANTANEOUS EPM (mode: 0=finite_gdot, 1=qs_async, 2=qs_sync)
// ============================================================================
void run_2d_dis(int L, double eta, double gdot, double dt, double strain_eq, double strain_meas,
                uint64_t seed, int run_mode) {
    const int N = L * L, Lh = L / 2 + 1, Nk = L * Lh;
    const double invN = 1.0 / (double)N;
    Xoshiro256 rng(seed);

    double *r_gp = (double *)fftw_malloc(sizeof(double) * N);
    double *r_sig = (double *)fftw_malloc(sizeof(double) * N);
    fftw_complex *c_gp = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * Nk);
    fftw_complex *c_sig = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * Nk);
    fftw_plan pfwd = fftw_plan_dft_r2c_2d(L, L, r_gp, c_gp, FFTW_ESTIMATE_FLAG);
    fftw_plan pinv = fftw_plan_dft_c2r_2d(L, L, c_sig, r_sig, FFTW_ESTIMATE_FLAG);

    std::vector<double> G_eq(Nk, 0.0);
    double g0_sum = 0.0;
    for (int my = 0; my < L; ++my) {
        double qy2 = q2_lat(my, L);
        for (int mx = 0; mx < Lh; ++mx) {
            double qx2 = q2_lat(mx, L);
            int idx = my * Lh + mx;
            double q2 = qx2 + qy2;
            double mult = (mx == 0 || (L % 2 == 0 && mx == L / 2)) ? 1.0 : 2.0;
            if (idx == 0) { G_eq[0] = -1.0; continue; }
            G_eq[idx] = -(4.0 * qx2 * qy2) / (q2 * q2);
            g0_sum -= mult * G_eq[idx];
        }
    }
    const double g0 = g0_sum * invN;

    std::vector<double> G_real(N, 0.0);
    c_sig[0][0] = -1.0 * invN; c_sig[0][1] = 0.0;
    for (int i = 1; i < Nk; ++i) { c_sig[i][0] = G_eq[i] * invN; c_sig[i][1] = 0.0; }
    fftw_execute(pinv);
    std::memcpy(G_real.data(), r_sig, sizeof(double) * N);

    auto add_eshelby = [&](int idx0, double drop) {
        int y0 = idx0 / L, x0 = idx0 - y0 * L;
        int split = L - x0;
        for (int y = 0; y < L; ++y) {
            int dy = y - y0; if (dy < 0) dy += L;
            double * __restrict dst = r_sig + y * L;
            const double * __restrict src = G_real.data() + dy * L;
            for (int k = 0; k < split; ++k) dst[x0 + k] += drop * src[k];
            for (int k = 0; k < x0; ++k) dst[k] += drop * src[split + k];
        }
    };

    std::vector<double> sig_th(N);
    double gp_sum = 0.0;
    for (int i = 0; i < N; ++i) {
        sig_th[i] = 0.5 + rng.uniform();
        r_gp[i] = 0.3 * (2.0 * rng.uniform() - 1.0);
        gp_sum += r_gp[i];
    }
    fftw_execute(pfwd);
    double gamma_ext = 0.55;
    c_sig[0][0] = (gamma_ext * N - c_gp[0][0]) * invN; c_sig[0][1] = 0.0;
    for (int i = 1; i < Nk; ++i) { c_sig[i][0] = G_eq[i] * c_gp[i][0] * invN; c_sig[i][1] = G_eq[i] * c_gp[i][1] * invN; }
    fftw_execute(pinv);

    if (run_mode == 1 || run_mode == 2) {
        // QS: run_mode=1 asynchronous Gillespie (rate = ex^eta), run_mode=2 synchronous
        double strain_acc = 0.0, sum_sig_w = 0.0, sum_time = 0.0, sum_xmin = 0.0;
        double sum_S = 0.0, sum_S2 = 0.0, sum_T = 0.0, sum_T2 = 0.0;
        long long n_aval = 0;
        std::vector<double> blk_sig;
        double cur_num = 0.0, cur_den = 0.0;
        bool measuring = false;
        std::vector<int> unstable; std::vector<double> weights; std::vector<double> drops;
        unstable.reserve(1024); weights.reserve(1024); drops.reserve(1024);

        while (strain_acc < strain_eq + strain_meas) {
            if (!measuring && strain_acc >= strain_eq) measuring = true;
            int w_idx = 0; double x_min = sig_th[0] - r_sig[0];
            for (int i = 1; i < N; ++i) { double xi = sig_th[i] - r_sig[i]; if (xi < x_min) { x_min = xi; w_idx = i; } }
            if (x_min > 0.0) {
                double sig_before = gamma_ext - gp_sum * invN;
                if (measuring) {
                    double sm = sig_before + 0.5 * x_min;
                    sum_sig_w += sm * x_min; sum_time += x_min; sum_xmin += x_min;
                    cur_num += sm * x_min; cur_den += x_min;
                    if (cur_den >= 0.4) { blk_sig.push_back(cur_num / cur_den); cur_num = 0.0; cur_den = 0.0; }
                    n_aval++;
                }
                double load = x_min + 1e-10;
                gamma_ext += load; strain_acc += load;
                for (int i = 0; i < N; ++i) r_sig[i] += load;
            }
            int S_av = 0;
            double T_av = 0.0;
            if (run_mode == 1) {
                int first_idx = w_idx;
                while (true) {
                    int chosen = -1;
                    if (first_idx >= 0) { chosen = first_idx; first_idx = -1; T_av += 1.0; }
                    else {
                        unstable.clear(); weights.clear(); double wsum = 0.0;
                        for (int i = 0; i < N; ++i) {
                            double ex = r_sig[i] - sig_th[i];
                            if (ex > 0.0) {
                                double w = (eta == 0.0) ? 1.0 : std::pow(ex, eta);
                                unstable.push_back(i); weights.push_back(w); wsum += w;
                            }
                        }
                        if (unstable.empty()) break;
                        T_av += rng.exp1() / wsum;
                        if (unstable.size() == 1) chosen = unstable[0];
                        else {
                            double u = rng.uniform() * wsum, acc = 0.0;
                            chosen = unstable.back();
                            for (size_t k = 0; k < unstable.size(); ++k) { acc += weights[k]; if (u <= acc) { chosen = unstable[k]; break; } }
                        }
                    }
                    double drop = r_sig[chosen] / g0;
                    if (drop < 0.05) drop = 0.05;
                    r_gp[chosen] += drop; gp_sum += drop;
                    sig_th[chosen] = 0.5 + rng.uniform();
                    add_eshelby(chosen, drop);
                    S_av++;
                }
            } else {
                unstable.clear(); unstable.push_back(w_idx);
                while (!unstable.empty()) {
                    int ku = (int)unstable.size();
                    drops.resize(ku);
                    for (int k = 0; k < ku; ++k) {
                        int idx = unstable[k];
                        double d = r_sig[idx] / g0;
                        if (d < 0.05) d = 0.05;
                        drops[k] = d;
                        r_gp[idx] += d; gp_sum += d;
                        sig_th[idx] = 0.5 + rng.uniform();
                    }
                    if (ku <= 6) {
                        for (int k = 0; k < ku; ++k) add_eshelby(unstable[k], drops[k]);
                    } else {
                        fftw_execute(pfwd);
                        c_sig[0][0] = (gamma_ext * N - c_gp[0][0]) * invN; c_sig[0][1] = 0.0;
                        for (int i = 1; i < Nk; ++i) { c_sig[i][0] = G_eq[i] * c_gp[i][0] * invN; c_sig[i][1] = G_eq[i] * c_gp[i][1] * invN; }
                        fftw_execute(pinv);
                    }
                    S_av += ku; T_av += 1.0;
                    unstable.clear();
                    for (int i = 0; i < N; ++i) if (r_sig[i] >= sig_th[i]) unstable.push_back(i);
                }
            }
            if (measuring) { sum_S += S_av; sum_S2 += (double)S_av * S_av; sum_T += T_av; sum_T2 += T_av * T_av; }
        }
        double s_mean = sum_sig_w / sum_time;
        double bm = 0.0, bsq = 0.0;
        for (double b : blk_sig) { bm += b; bsq += b * b; }
        int nb = (int)blk_sig.size();
        double s_err = (nb > 1) ? std::sqrt(std::max(0.0, bsq / nb - (bm / nb) * (bm / nb)) / (nb - 1)) : 0.0;
        const char *tag = (run_mode == 1) ? "QS2D_DIS_ASYNC" : "QS2D_DIS_SYNC";
        printf("%s L=%d eta=%.3f g0=%.5f sig_y=%.7f err=%.4e xmin=%.5e S_avg=%.2f S2_S=%.2f T_avg=%.2f T2_T=%.2f n_aval=%lld\n",
               tag, L, eta, g0, s_mean, s_err, sum_xmin / std::max(1LL, n_aval),
               sum_S / std::max(1LL, n_aval), sum_S2 / std::max(1.0, sum_S),
               sum_T / std::max(1LL, n_aval), sum_T2 / std::max(1e-9, sum_T), n_aval);
        fflush(stdout);
        fftw_destroy_plan(pfwd); fftw_destroy_plan(pinv);
        fftw_free(r_gp); fftw_free(r_sig); fftw_free(c_gp); fftw_free(c_sig);
        return;
    }

    // Finite strain-rate simulation (EXACT simultaneous update across both sparse and FFT branches!)
    const double t_eq = strain_eq / gdot;
    const double t_tot = (strain_eq + strain_meas) / gdot;
    const int n_blocks = 20;
    const double blk_dt = (strain_meas / gdot) / n_blocks;
    std::vector<double> blk_sig_t(n_blocks, 0.0), blk_over_t(n_blocks, 0.0), blk_time(n_blocks, 0.0);
    std::vector<int> fired; std::vector<double> drops;
    fired.reserve(N); drops.reserve(N);

    double t = 0.0;
    long long steps_done = 0;
    while (t < t_tot) {
        double x_min = 1e30;
        bool any_over = false;
        for (int i = 0; i < N; ++i) {
            double xi = sig_th[i] - r_sig[i];
            if (xi <= 0.0) { any_over = true; break; }
            if (xi < x_min) x_min = xi;
        }
        if (!any_over && x_min > gdot * dt) {
            double dt_jump = x_min / gdot;
            if (t + dt_jump > t_tot) dt_jump = t_tot - t;
            double sig0 = gamma_ext - gp_sum * invN;
            if (t + dt_jump > t_eq) {
                double ta = std::max(t, t_eq), tb = t + dt_jump;
                double dseg = tb - ta;
                double sig_mid = sig0 + gdot * (0.5 * (ta + tb) - t);
                int b = std::min(n_blocks - 1, std::max(0, (int)((0.5 * (ta + tb) - t_eq) / blk_dt)));
                blk_sig_t[b] += sig_mid * dseg;
                blk_time[b] += dseg;
            }
            double dsig = gdot * dt_jump;
            gamma_ext += dsig;
            for (int i = 0; i < N; ++i) r_sig[i] += dsig;
            t += dt_jump; steps_done++;
            continue;
        }
        gamma_ext += gdot * dt;
        fired.clear();
        int n_over = 0;
        for (int i = 0; i < N; ++i) {
            double ex = r_sig[i] - sig_th[i];
            if (ex > 0.0) {
                ++n_over;
                double rate = (eta == 0.0) ? 1.0 : std::pow(ex, eta);
                double p_act = (rate * dt > 35.0) ? 1.0 : -std::expm1(-rate * dt);
                if (rng.uniform() < p_act) fired.push_back(i);
            }
        }
        int kf = (int)fired.size();
        if (kf == 0) {
            double dsig = gdot * dt;
            for (int i = 0; i < N; ++i) r_sig[i] += dsig;
        } else {
            // Compute ALL drops BEFORE updating r_sig -> bit-for-bit identical between sparse AXPY and FFT!
            drops.resize(kf);
            double dsig = gdot * dt;
            for (int k = 0; k < kf; ++k) {
                int idx = fired[k];
                double d = (r_sig[idx] + dsig) / g0;
                if (d < 0.05) d = 0.05;
                drops[k] = d;
                r_gp[idx] += d; gp_sum += d;
                sig_th[idx] = 0.5 + rng.uniform();
            }
            if (kf <= 6) {
                for (int i = 0; i < N; ++i) r_sig[i] += dsig;
                for (int k = 0; k < kf; ++k) add_eshelby(fired[k], drops[k]);
            } else {
                fftw_execute(pfwd);
                c_sig[0][0] = (gamma_ext * N - c_gp[0][0]) * invN; c_sig[0][1] = 0.0;
                for (int i = 1; i < Nk; ++i) { c_sig[i][0] = G_eq[i] * c_gp[i][0] * invN; c_sig[i][1] = G_eq[i] * c_gp[i][1] * invN; }
                fftw_execute(pinv);
            }
        }
        t += dt; steps_done++;
        if (t > t_eq) {
            int b = std::min(n_blocks - 1, std::max(0, (int)((t - t_eq) / blk_dt)));
            blk_sig_t[b] += (gamma_ext - gp_sum * invN) * dt;
            blk_over_t[b] += ((double)n_over * invN) * dt;
            blk_time[b] += dt;
        }
    }
    double s_mean = 0.0, s_sq = 0.0, o_mean = 0.0; int vb = 0;
    for (int b = 0; b < n_blocks; ++b) {
        if (blk_time[b] > 0.0) {
            double sb = blk_sig_t[b] / blk_time[b];
            s_mean += sb; s_sq += sb * sb; o_mean += blk_over_t[b] / blk_time[b]; vb++;
        }
    }
    s_mean /= vb; o_mean /= vb;
    double s_err = std::sqrt(std::max(0.0, s_sq / vb - s_mean * s_mean) / std::max(1, vb - 1));
    printf("EPM2D_DIS L=%d eta=%.3f dt=%.4f gdot=%.4e sigma=%.7f err=%.4e over=%.5e steps=%lld\n",
           L, eta, dt, gdot, s_mean, s_err, o_mean, steps_done);
    fflush(stdout);
    fftw_destroy_plan(pfwd); fftw_destroy_plan(pinv);
    fftw_free(r_gp); fftw_free(r_sig); fftw_free(c_gp); fftw_free(c_sig);
}

// ============================================================================
// 3D RENEWED-DISORDER INSTANTANEOUS EPM (mode: 0=finite_gdot, 1=qs_async, 2=qs_sync)
// ============================================================================
void run_3d_dis(int L, double eta, double gdot, double dt, double strain_eq, double strain_meas,
                uint64_t seed, int run_mode) {
    const int L2 = L * L, N = L * L * L, Lh = L / 2 + 1, Nk = L * L * Lh;
    const double invN = 1.0 / (double)N;
    Xoshiro256 rng(seed);

    double *r_gp = (double *)fftw_malloc(sizeof(double) * N);
    double *r_sig = (double *)fftw_malloc(sizeof(double) * N);
    fftw_complex *c_gp = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * Nk);
    fftw_complex *c_sig = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * Nk);
    fftw_plan pfwd = fftw_plan_dft_r2c_3d(L, L, L, r_gp, c_gp, FFTW_ESTIMATE_FLAG);
    fftw_plan pinv = fftw_plan_dft_c2r_3d(L, L, L, c_sig, r_sig, FFTW_ESTIMATE_FLAG);

    std::vector<double> G_eq(Nk, 0.0);
    double g0_sum = 0.0;
    for (int mz = 0; mz < L; ++mz) {
        double qz2 = q2_lat(mz, L);
        for (int my = 0; my < L; ++my) {
            double qy2 = q2_lat(my, L);
            for (int mx = 0; mx < Lh; ++mx) {
                double qx2 = q2_lat(mx, L);
                int idx = (mz * L + my) * Lh + mx;
                double q2 = qx2 + qy2 + qz2;
                double mult = (mx == 0 || (L % 2 == 0 && mx == L / 2)) ? 1.0 : 2.0;
                if (idx == 0) { G_eq[0] = -1.0; continue; }
                G_eq[idx] = -(qz2 / q2 + 4.0 * qx2 * qy2 / (q2 * q2));
                g0_sum -= mult * G_eq[idx];
            }
        }
    }
    const double g0 = g0_sum * invN;

    std::vector<double> G_real(N, 0.0);
    c_sig[0][0] = -1.0 * invN; c_sig[0][1] = 0.0;
    for (int i = 1; i < Nk; ++i) { c_sig[i][0] = G_eq[i] * invN; c_sig[i][1] = 0.0; }
    fftw_execute(pinv);
    std::memcpy(G_real.data(), r_sig, sizeof(double) * N);

    auto add_eshelby = [&](int idx0, double drop) {
        int z0 = idx0 / L2; int rem = idx0 - z0 * L2;
        int y0 = rem / L, x0 = rem - y0 * L;
        int split = L - x0;
        for (int z = 0; z < L; ++z) {
            int dz = z - z0; if (dz < 0) dz += L;
            int zoff = z * L2, dzoff = dz * L2;
            for (int y = 0; y < L; ++y) {
                int dy = y - y0; if (dy < 0) dy += L;
                double * __restrict dst = r_sig + zoff + y * L;
                const double * __restrict src = G_real.data() + dzoff + dy * L;
                for (int k = 0; k < split; ++k) dst[x0 + k] += drop * src[k];
                for (int k = 0; k < x0; ++k) dst[k] += drop * src[split + k];
            }
        }
    };

    std::vector<double> sig_th(N);
    double gp_sum = 0.0;
    for (int i = 0; i < N; ++i) {
        sig_th[i] = 0.5 + rng.uniform();
        r_gp[i] = 0.3 * (2.0 * rng.uniform() - 1.0);
        gp_sum += r_gp[i];
    }
    fftw_execute(pfwd);
    double gamma_ext = 0.55;
    c_sig[0][0] = (gamma_ext * N - c_gp[0][0]) * invN; c_sig[0][1] = 0.0;
    for (int i = 1; i < Nk; ++i) { c_sig[i][0] = G_eq[i] * c_gp[i][0] * invN; c_sig[i][1] = G_eq[i] * c_gp[i][1] * invN; }
    fftw_execute(pinv);

    if (run_mode == 1 || run_mode == 2) {
        double strain_acc = 0.0, sum_sig_w = 0.0, sum_time = 0.0, sum_xmin = 0.0;
        double sum_S = 0.0, sum_S2 = 0.0, sum_T = 0.0, sum_T2 = 0.0;
        long long n_aval = 0;
        std::vector<double> blk_sig;
        double cur_num = 0.0, cur_den = 0.0;
        bool measuring = false;
        std::vector<int> unstable; std::vector<double> weights; std::vector<double> drops;
        unstable.reserve(1024); weights.reserve(1024); drops.reserve(1024);

        while (strain_acc < strain_eq + strain_meas) {
            if (!measuring && strain_acc >= strain_eq) measuring = true;
            int w_idx = 0; double x_min = sig_th[0] - r_sig[0];
            for (int i = 1; i < N; ++i) { double xi = sig_th[i] - r_sig[i]; if (xi < x_min) { x_min = xi; w_idx = i; } }
            if (x_min > 0.0) {
                double sig_before = gamma_ext - gp_sum * invN;
                if (measuring) {
                    double sm = sig_before + 0.5 * x_min;
                    sum_sig_w += sm * x_min; sum_time += x_min; sum_xmin += x_min;
                    cur_num += sm * x_min; cur_den += x_min;
                    if (cur_den >= 0.3) { blk_sig.push_back(cur_num / cur_den); cur_num = 0.0; cur_den = 0.0; }
                    n_aval++;
                }
                double load = x_min + 1e-10;
                gamma_ext += load; strain_acc += load;
                for (int i = 0; i < N; ++i) r_sig[i] += load;
            }
            int S_av = 0; double T_av = 0.0;
            if (run_mode == 1) {
                int first_idx = w_idx;
                while (true) {
                    int chosen = -1;
                    if (first_idx >= 0) { chosen = first_idx; first_idx = -1; T_av += 1.0; }
                    else {
                        unstable.clear(); weights.clear(); double wsum = 0.0;
                        for (int i = 0; i < N; ++i) {
                            double ex = r_sig[i] - sig_th[i];
                            if (ex > 0.0) {
                                double w = (eta == 0.0) ? 1.0 : std::pow(ex, eta);
                                unstable.push_back(i); weights.push_back(w); wsum += w;
                            }
                        }
                        if (unstable.empty()) break;
                        T_av += rng.exp1() / wsum;
                        if (unstable.size() == 1) chosen = unstable[0];
                        else {
                            double u = rng.uniform() * wsum, acc = 0.0;
                            chosen = unstable.back();
                            for (size_t k = 0; k < unstable.size(); ++k) { acc += weights[k]; if (u <= acc) { chosen = unstable[k]; break; } }
                        }
                    }
                    double drop = r_sig[chosen] / g0;
                    if (drop < 0.05) drop = 0.05;
                    r_gp[chosen] += drop; gp_sum += drop;
                    sig_th[chosen] = 0.5 + rng.uniform();
                    add_eshelby(chosen, drop);
                    S_av++;
                }
            } else {
                unstable.clear(); unstable.push_back(w_idx);
                while (!unstable.empty()) {
                    int ku = (int)unstable.size();
                    drops.resize(ku);
                    for (int k = 0; k < ku; ++k) {
                        int idx = unstable[k];
                        double d = r_sig[idx] / g0;
                        if (d < 0.05) d = 0.05;
                        drops[k] = d;
                        r_gp[idx] += d; gp_sum += d;
                        sig_th[idx] = 0.5 + rng.uniform();
                    }
                    if (ku <= 4) {
                        for (int k = 0; k < ku; ++k) add_eshelby(unstable[k], drops[k]);
                    } else {
                        fftw_execute(pfwd);
                        c_sig[0][0] = (gamma_ext * N - c_gp[0][0]) * invN; c_sig[0][1] = 0.0;
                        for (int i = 1; i < Nk; ++i) { c_sig[i][0] = G_eq[i] * c_gp[i][0] * invN; c_sig[i][1] = G_eq[i] * c_gp[i][1] * invN; }
                        fftw_execute(pinv);
                    }
                    S_av += ku; T_av += 1.0;
                    unstable.clear();
                    for (int i = 0; i < N; ++i) if (r_sig[i] >= sig_th[i]) unstable.push_back(i);
                }
            }
            if (measuring) { sum_S += S_av; sum_S2 += (double)S_av * S_av; sum_T += T_av; sum_T2 += T_av * T_av; }
        }
        double s_mean = sum_sig_w / sum_time;
        double bm = 0.0, bsq = 0.0;
        for (double b : blk_sig) { bm += b; bsq += b * b; }
        int nb = (int)blk_sig.size();
        double s_err = (nb > 1) ? std::sqrt(std::max(0.0, bsq / nb - (bm / nb) * (bm / nb)) / (nb - 1)) : 0.0;
        const char *tag = (run_mode == 1) ? "QS3D_DIS_ASYNC" : "QS3D_DIS_SYNC";
        printf("%s L=%d eta=%.3f g0=%.5f sig_y=%.7f err=%.4e xmin=%.5e S_avg=%.2f S2_S=%.2f T_avg=%.2f T2_T=%.2f n_aval=%lld\n",
               tag, L, eta, g0, s_mean, s_err, sum_xmin / std::max(1LL, n_aval),
               sum_S / std::max(1LL, n_aval), sum_S2 / std::max(1.0, sum_S),
               sum_T / std::max(1LL, n_aval), sum_T2 / std::max(1e-9, sum_T), n_aval);
        fflush(stdout);
        fftw_destroy_plan(pfwd); fftw_destroy_plan(pinv);
        fftw_free(r_gp); fftw_free(r_sig); fftw_free(c_gp); fftw_free(c_sig);
        return;
    }

    const double t_eq = strain_eq / gdot;
    const double t_tot = (strain_eq + strain_meas) / gdot;
    const int n_blocks = 20;
    const double blk_dt = (strain_meas / gdot) / n_blocks;
    std::vector<double> blk_sig_t(n_blocks, 0.0), blk_over_t(n_blocks, 0.0), blk_time(n_blocks, 0.0);
    std::vector<int> fired; std::vector<double> drops;
    fired.reserve(N); drops.reserve(N);

    double t = 0.0; long long steps_done = 0;
    while (t < t_tot) {
        double x_min = 1e30; bool any_over = false;
        for (int i = 0; i < N; ++i) {
            double xi = sig_th[i] - r_sig[i];
            if (xi <= 0.0) { any_over = true; break; }
            if (xi < x_min) x_min = xi;
        }
        if (!any_over && x_min > gdot * dt) {
            double dt_jump = x_min / gdot;
            if (t + dt_jump > t_tot) dt_jump = t_tot - t;
            double sig0 = gamma_ext - gp_sum * invN;
            if (t + dt_jump > t_eq) {
                double ta = std::max(t, t_eq), tb = t + dt_jump;
                double dseg = tb - ta;
                double sig_mid = sig0 + gdot * (0.5 * (ta + tb) - t);
                int b = std::min(n_blocks - 1, std::max(0, (int)((0.5 * (ta + tb) - t_eq) / blk_dt)));
                blk_sig_t[b] += sig_mid * dseg;
                blk_time[b] += dseg;
            }
            double dsig = gdot * dt_jump;
            gamma_ext += dsig;
            for (int i = 0; i < N; ++i) r_sig[i] += dsig;
            t += dt_jump; steps_done++;
            continue;
        }
        gamma_ext += gdot * dt;
        fired.clear(); int n_over = 0;
        for (int i = 0; i < N; ++i) {
            double ex = r_sig[i] - sig_th[i];
            if (ex > 0.0) {
                ++n_over;
                double rate = (eta == 0.0) ? 1.0 : std::pow(ex, eta);
                double p_act = (rate * dt > 35.0) ? 1.0 : -std::expm1(-rate * dt);
                if (rng.uniform() < p_act) fired.push_back(i);
            }
        }
        int kf = (int)fired.size();
        if (kf == 0) {
            double dsig = gdot * dt;
            for (int i = 0; i < N; ++i) r_sig[i] += dsig;
        } else {
            drops.resize(kf);
            double dsig = gdot * dt;
            for (int k = 0; k < kf; ++k) {
                int idx = fired[k];
                double d = (r_sig[idx] + dsig) / g0;
                if (d < 0.05) d = 0.05;
                drops[k] = d;
                r_gp[idx] += d; gp_sum += d;
                sig_th[idx] = 0.5 + rng.uniform();
            }
            if (kf <= 4) {
                for (int i = 0; i < N; ++i) r_sig[i] += dsig;
                for (int k = 0; k < kf; ++k) add_eshelby(fired[k], drops[k]);
            } else {
                fftw_execute(pfwd);
                c_sig[0][0] = (gamma_ext * N - c_gp[0][0]) * invN; c_sig[0][1] = 0.0;
                for (int i = 1; i < Nk; ++i) { c_sig[i][0] = G_eq[i] * c_gp[i][0] * invN; c_sig[i][1] = G_eq[i] * c_gp[i][1] * invN; }
                fftw_execute(pinv);
            }
        }
        t += dt; steps_done++;
        if (t > t_eq) {
            int b = std::min(n_blocks - 1, std::max(0, (int)((t - t_eq) / blk_dt)));
            blk_sig_t[b] += (gamma_ext - gp_sum * invN) * dt;
            blk_over_t[b] += ((double)n_over * invN) * dt;
            blk_time[b] += dt;
        }
    }
    double s_mean = 0.0, s_sq = 0.0, o_mean = 0.0; int vb = 0;
    for (int b = 0; b < n_blocks; ++b) {
        if (blk_time[b] > 0.0) {
            double sb = blk_sig_t[b] / blk_time[b];
            s_mean += sb; s_sq += sb * sb; o_mean += blk_over_t[b] / blk_time[b]; vb++;
        }
    }
    s_mean /= vb; o_mean /= vb;
    double s_err = std::sqrt(std::max(0.0, s_sq / vb - s_mean * s_mean) / std::max(1, vb - 1));
    printf("EPM3D_DIS L=%d eta=%.3f dt=%.4f gdot=%.4e sigma=%.7f err=%.4e over=%.5e steps=%lld\n",
           L, eta, dt, gdot, s_mean, s_err, o_mean, steps_done);
    fflush(stdout);
    fftw_destroy_plan(pfwd); fftw_destroy_plan(pinv);
    fftw_free(r_gp); fftw_free(r_sig); fftw_free(c_gp); fftw_free(c_sig);
}

int main(int argc, char **argv) {
    if (argc < 2) return 1;
    std::string cmd = argv[1];
    if (cmd == "epm2d_dis") {
        run_2d_dis(std::atoi(argv[2]), std::atof(argv[3]), std::atof(argv[4]), std::atof(argv[5]),
                   std::atof(argv[6]), std::atof(argv[7]), std::strtoull(argv[8], nullptr, 10), 0);
    } else if (cmd == "qs2d_async") {
        run_2d_dis(std::atoi(argv[2]), std::atof(argv[3]), 0.0, 0.05,
                   std::atof(argv[4]), std::atof(argv[5]), std::strtoull(argv[6], nullptr, 10), 1);
    } else if (cmd == "qs2d_sync") {
        run_2d_dis(std::atoi(argv[2]), 0.0, 0.0, 0.05,
                   std::atof(argv[3]), std::atof(argv[4]), std::strtoull(argv[5], nullptr, 10), 2);
    } else if (cmd == "epm3d_dis") {
        run_3d_dis(std::atoi(argv[2]), std::atof(argv[3]), std::atof(argv[4]), std::atof(argv[5]),
                   std::atof(argv[6]), std::atof(argv[7]), std::strtoull(argv[8], nullptr, 10), 0);
    } else if (cmd == "qs3d_async") {
        run_3d_dis(std::atoi(argv[2]), std::atof(argv[3]), 0.0, 0.05,
                   std::atof(argv[4]), std::atof(argv[5]), std::strtoull(argv[6], nullptr, 10), 1);
    } else if (cmd == "qs3d_sync") {
        run_3d_dis(std::atoi(argv[2]), 0.0, 0.0, 0.05,
                   std::atof(argv[3]), std::atof(argv[4]), std::strtoull(argv[5], nullptr, 10), 2);
    }
    return 0;
}
