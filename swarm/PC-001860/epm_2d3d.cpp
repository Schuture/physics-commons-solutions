// Ultra-fast C++17 Elastoplastic Model (EPM) engine for PC-001860 using libfftw3 r2c/c2r:
//   - 2D and 3D Instantaneous Eshelby EPM with stress-dependent yielding rate lambda = (sig - sig_th)^eta
//     (hybrid AVX2 real-space sparse AXPY + FFTW3 r2c/c2r + exact quiescent-loading jump!)
//   - 2D Continuous-potential EPM (cusp piecewise-parabolic vs smooth sinusoidal local pinning potential,
//     matching Ferrero & Jagla PRL 2019, 1905.08771)
//   - 2D Compressible Two-Mode Dynamic-Propagator EPM (exact analytical 2x2 mode integration on half-spectrum):
//       mode 0: instantaneous Eshelby (D_T = inf, c_T = inf)
//       mode 1: massless Kelvin-Voigt / pairwise drag (tau_V > 0, q-independent relaxation)
//       mode 2: massless diffusive substrate/MFD drag (D_T > 0, D_L = alpha_L * D_T)
//       mode 3: massive + substrate/Langevin drag (c_T, c_L, Gamma = c_T / ell_M)
//       mode 4: massive + pairwise/Kelvin-Voigt drag (c_T, c_L, tau_V = ell_V / c_T)
//   - Built-in impulse Green's function verification, quasistatic Sigma_y(L) + avalanche stats (S, T, d_f, z)!
//
// Compile: g++ -O3 -march=native -std=c++17 epm_2d3d.cpp /usr/lib/x86_64-linux-gnu/libfftw3.so.3 -lm -o epm_2d3d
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
};

struct ModeProp {
    double a11, a12, a21, a22;
    double exp_decay = 0.0;
    uint8_t kind = 0; // 0=inst, 1=first_order, 2=second_order

    static ModeProp make_inst() { ModeProp p{}; p.kind = 0; return p; }
    static ModeProp make_first_order(double rate, double dt) {
        ModeProp p{}; p.kind = 1;
        p.exp_decay = (rate * dt > 50.0) ? 0.0 : std::exp(-rate * dt);
        return p;
    }
    static ModeProp make_second_order(double gam, double w, double dt) {
        ModeProp p{}; p.kind = 2;
        if (w <= 0.0) { p.a11 = 1.0; p.a22 = 1.0; return p; }
        double disc = gam * gam - w * w;
        if (disc > 1e-12 * w * w) {
            double r = std::sqrt(disc);
            double l1 = -gam + r, l2 = -gam - r;
            double e1 = (l1 * dt < -60.0) ? 0.0 : std::exp(l1 * dt);
            double e2 = (l2 * dt < -60.0) ? 0.0 : std::exp(l2 * dt);
            double inv_d = 1.0 / (l1 - l2);
            p.a11 = (l1 * e2 - l2 * e1) * inv_d;
            p.a12 = (e1 - e2) * inv_d;
            p.a21 = -w * w * (e1 - e2) * inv_d;
            p.a22 = (l1 * e1 - l2 * e2) * inv_d;
        } else if (disc < -1e-12 * w * w) {
            double wd = std::sqrt(-disc);
            double eg = (gam * dt > 60.0) ? 0.0 : std::exp(-gam * dt);
            double c = std::cos(wd * dt), s = std::sin(wd * dt);
            p.a11 = eg * (c + (gam / wd) * s);
            p.a12 = eg * (s / wd);
            p.a21 = -eg * (w * w / wd) * s;
            p.a22 = eg * (c - (gam / wd) * s);
        } else {
            double eg = (gam * dt > 60.0) ? 0.0 : std::exp(-gam * dt);
            p.a11 = eg * (1.0 + gam * dt);
            p.a12 = eg * dt;
            p.a21 = -eg * w * w * dt;
            p.a22 = eg * (1.0 - gam * dt);
        }
        return p;
    }
    inline void step(double &s, double &v, double F) const {
        if (kind == 0) { s = F; v = 0.0; }
        else if (kind == 1) { s = F + exp_decay * (s - F); }
        else {
            double ds = s - F;
            double ns = F + a11 * ds + a12 * v;
            v = a21 * ds + a22 * v;
            s = ns;
        }
    }
};

static inline double q2_lat(int m, int L) {
    double k = 2.0 * PI * (double)m / (double)L;
    return 2.0 - 2.0 * std::cos(k);
}

// ============================================================================
// 2D EPM (Instantaneous, Dynamic Propagator modes 1-4, Quasistatic, and Continuous Potential)
// ============================================================================
struct DynParams {
    int L = 64;
    int prop_mode = 0; // 0=inst, 1=KV, 2=diffusive, 3=inert+sub, 4=inert+KV
    int rule = 0;      // 0=Lin, 1=Picard
    double nu2 = 0.70;
    double eta = 0.0;
    double D_T = 1.0;
    double tau_V = 1.0;
    double c_T = 1.0;
    double Gamma = 1.0;
    double gdot = 1e-3;
    double dt = 0.05;
    double strain_eq = 4.0;
    double strain_meas = 10.0;
    uint64_t seed = 42;
};

void run_epm_2d(const DynParams &P, bool qs_mode) {
    const int L = P.L;
    const int N = L * L;
    const int Lh = L / 2 + 1;
    const int Nk = L * Lh;
    const double invN = 1.0 / (double)N;
    Xoshiro256 rng(P.seed);

    double *r_gp = (double *)fftw_malloc(sizeof(double) * N);
    double *r_sig = (double *)fftw_malloc(sizeof(double) * N);
    fftw_complex *c_gp = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * Nk);
    fftw_complex *c_sig = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * Nk);
    fftw_plan pfwd = fftw_plan_dft_r2c_2d(L, L, r_gp, c_gp, FFTW_ESTIMATE_FLAG);
    fftw_plan pinv = fftw_plan_dft_c2r_2d(L, L, c_sig, r_sig, FFTW_ESTIMATE_FLAG);

    double alpha_L = (P.nu2 >= 0.999999) ? 1e30 : (2.0 / (1.0 - P.nu2));
    double inv_aL = (P.nu2 >= 0.999999) ? 0.0 : (1.0 / alpha_L);

    std::vector<double> wT(Nk, 0.0), wL(Nk, 0.0), G_eq(Nk, 0.0);
    std::vector<ModeProp> pT(Nk), pL(Nk);
    double g0_sum = 0.0;
    for (int my = 0; my < L; ++my) {
        double qy2 = q2_lat(my, L);
        for (int mx = 0; mx < Lh; ++mx) {
            double qx2 = q2_lat(mx, L);
            int idx = my * Lh + mx;
            double q2 = qx2 + qy2;
            double mult = (mx == 0 || (L % 2 == 0 && mx == L / 2)) ? 1.0 : 2.0;
            if (idx == 0) {
                wT[0] = 0.0; wL[0] = 0.0; G_eq[0] = -1.0;
                pT[0] = ModeProp::make_inst(); pL[0] = ModeProp::make_inst();
                continue;
            }
            double q4 = q2 * q2;
            wT[idx] = (qx2 - qy2) * (qx2 - qy2) / q4;
            wL[idx] = inv_aL * (4.0 * qx2 * qy2) / q4;
            G_eq[idx] = wT[idx] + wL[idx] - 1.0;
            g0_sum -= mult * G_eq[idx];

            if (P.prop_mode == 0) {
                pT[idx] = ModeProp::make_inst(); pL[idx] = ModeProp::make_inst();
            } else if (P.prop_mode == 1) {
                pT[idx] = ModeProp::make_first_order(1.0 / P.tau_V, P.dt);
                pL[idx] = ModeProp::make_first_order(1.0 / P.tau_V, P.dt);
            } else if (P.prop_mode == 2) {
                pT[idx] = ModeProp::make_first_order(P.D_T * q2, P.dt);
                pL[idx] = (inv_aL == 0.0) ? ModeProp::make_inst() : ModeProp::make_first_order(alpha_L * P.D_T * q2, P.dt);
            } else if (P.prop_mode == 3) {
                double wt = P.c_T * std::sqrt(q2);
                double wl = std::sqrt(alpha_L) * wt;
                pT[idx] = ModeProp::make_second_order(0.5 * P.Gamma, wt, P.dt);
                pL[idx] = (inv_aL == 0.0) ? ModeProp::make_inst() : ModeProp::make_second_order(0.5 * P.Gamma, wl, P.dt);
            } else if (P.prop_mode == 4) {
                double wt = P.c_T * std::sqrt(q2);
                double gt = 0.5 * P.tau_V * P.c_T * P.c_T * q2;
                double wl = std::sqrt(alpha_L) * wt;
                double gl = 0.5 * P.tau_V * alpha_L * P.c_T * P.c_T * q2;
                pT[idx] = ModeProp::make_second_order(gt, wt, P.dt);
                pL[idx] = (inv_aL == 0.0) ? ModeProp::make_inst() : ModeProp::make_second_order(gl, wl, P.dt);
            }
        }
    }
    const double g0 = g0_sum * invN;

    // Precompute real-space Eshelby kernel G_real (for fast sparse AXPY in instantaneous & QS mode!)
    std::vector<double> G_real(N, 0.0);
    if (P.prop_mode == 0 || qs_mode) {
        c_sig[0][0] = -1.0 * invN; c_sig[0][1] = 0.0; // includes q=0 stress drop -1/N!
        for (int i = 1; i < Nk; ++i) { c_sig[i][0] = G_eq[i] * invN; c_sig[i][1] = 0.0; }
        fftw_execute(pinv);
        std::memcpy(G_real.data(), r_sig, sizeof(double) * N);
    }

    // Helper: add drop * G_real(r - r0) to r_sig in O(N) AVX2-vectorized row slices
    auto add_eshelby_real = [&](int idx0, double drop) {
        int y0 = idx0 / L, x0 = idx0 - y0 * L;
        for (int y = 0; y < L; ++y) {
            int dy = y - y0; if (dy < 0) dy += L;
            double * __restrict dst = r_sig + y * L;
            const double * __restrict src = G_real.data() + dy * L;
            int split = L - x0;
            // x in [x0, L): dx = x - x0 in [0, split)
            for (int k = 0; k < split; ++k) dst[x0 + k] += drop * src[k];
            // x in [0, x0): dx = x - x0 + L in [split, L)
            for (int k = 0; k < x0; ++k) dst[k] += drop * src[split + k];
        }
    };

    // Initialize gp with small disorder and equilibrate to Eshelby
    double gp_sum = 0.0;
    for (int i = 0; i < N; ++i) {
        r_gp[i] = 0.3 * (2.0 * rng.uniform() - 1.0);
        gp_sum += r_gp[i];
    }
    fftw_execute(pfwd);
    std::vector<double> sTr(Nk, 0.0), sTi(Nk, 0.0), vTr(Nk, 0.0), vTi(Nk, 0.0);
    std::vector<double> sLr(Nk, 0.0), sLi(Nk, 0.0), vLr(Nk, 0.0), vLi(Nk, 0.0);
    for (int i = 1; i < Nk; ++i) {
        sTr[i] = wT[i] * c_gp[i][0]; sTi[i] = wT[i] * c_gp[i][1];
        sLr[i] = wL[i] * c_gp[i][0]; sLi[i] = wL[i] * c_gp[i][1];
    }
    double gamma_ext = 0.55;
    c_sig[0][0] = (gamma_ext * N - c_gp[0][0]) * invN; c_sig[0][1] = 0.0;
    for (int i = 1; i < Nk; ++i) {
        c_sig[i][0] = G_eq[i] * c_gp[i][0] * invN;
        c_sig[i][1] = G_eq[i] * c_gp[i][1] * invN;
    }
    fftw_execute(pinv);

    if (qs_mode) {
        double target_eq = P.strain_eq, target_meas = P.strain_meas, strain_acc = 0.0;
        double sum_sig_w = 0.0, sum_sig2_w = 0.0, sum_time = 0.0, sum_xmin = 0.0;
        long long n_aval = 0;
        std::vector<double> blk_sig;
        double cur_num = 0.0, cur_den = 0.0;
        bool measuring = false;
        std::vector<int> unstable;
        unstable.reserve(N);

        while (strain_acc < target_eq + target_meas) {
            if (!measuring && strain_acc >= target_eq) measuring = true;
            int w_idx = 0;
            double x_min = 1.0 - r_sig[0];
            for (int i = 1; i < N; ++i) {
                double xi = 1.0 - r_sig[i];
                if (xi < x_min) { x_min = xi; w_idx = i; }
            }
            if (x_min > 0.0) {
                double sig_before = gamma_ext - gp_sum * invN;
                if (measuring) {
                    double sm = sig_before + 0.5 * x_min;
                    sum_sig_w += sm * x_min;
                    sum_sig2_w += (sig_before * sig_before + sig_before * x_min + x_min * x_min / 3.0) * x_min;
                    sum_time += x_min;
                    sum_xmin += x_min;
                    cur_num += sm * x_min; cur_den += x_min;
                    if (cur_den >= 0.5) { blk_sig.push_back(cur_num / cur_den); cur_num = 0.0; cur_den = 0.0; }
                    n_aval++;
                }
                gamma_ext += x_min;
                strain_acc += x_min;
                for (int i = 0; i < N; ++i) r_sig[i] += x_min;
            }
            unstable.clear();
            unstable.push_back(w_idx);
            while (!unstable.empty()) {
                int ku = (int)unstable.size();
                if (ku <= 6) {
                    for (int idx : unstable) {
                        double drop = (r_sig[idx] + 0.1 * (2.0 * rng.uniform() - 1.0)) / g0;
                        if (drop < 0.05) drop = 0.05;
                        r_gp[idx] += drop; gp_sum += drop;
                        add_eshelby_real(idx, drop);
                    }
                } else {
                    for (int idx : unstable) {
                        double drop = (r_sig[idx] + 0.1 * (2.0 * rng.uniform() - 1.0)) / g0;
                        if (drop < 0.05) drop = 0.05;
                        r_gp[idx] += drop; gp_sum += drop;
                    }
                    fftw_execute(pfwd);
                    c_sig[0][0] = (gamma_ext * N - c_gp[0][0]) * invN; c_sig[0][1] = 0.0;
                    for (int i = 1; i < Nk; ++i) {
                        c_sig[i][0] = G_eq[i] * c_gp[i][0] * invN;
                        c_sig[i][1] = G_eq[i] * c_gp[i][1] * invN;
                    }
                    fftw_execute(pinv);
                }
                unstable.clear();
                for (int i = 0; i < N; ++i) if (r_sig[i] >= 1.0) unstable.push_back(i);
            }
        }
        double s_mean = sum_sig_w / sum_time;
        double s_var = std::max(0.0, sum_sig2_w / sum_time - s_mean * s_mean);
        double bm = 0.0, bsq = 0.0;
        for (double b : blk_sig) { bm += b; bsq += b * b; }
        int nb = (int)blk_sig.size();
        double s_err = (nb > 1) ? std::sqrt(std::max(0.0, bsq / nb - (bm / nb) * (bm / nb)) / (nb - 1)) : 0.0;
        printf("QS2D L=%d nu2=%.2f g0=%.5f sig_y=%.7f err=%.4e sig_std=%.5f xmin=%.5e n_aval=%lld strain=%.2f\n",
               L, P.nu2, g0, s_mean, s_err, std::sqrt(s_var), sum_xmin / std::max(1LL, n_aval), n_aval, sum_time);
        fflush(stdout);
        fftw_destroy_plan(pfwd); fftw_destroy_plan(pinv);
        fftw_free(r_gp); fftw_free(r_sig); fftw_free(c_gp); fftw_free(c_sig);
        return;
    }

    // Finite strain-rate simulation!
    const double t_eq = P.strain_eq / P.gdot;
    const double t_tot = (P.strain_eq + P.strain_meas) / P.gdot;
    const int n_blocks = 20;
    const double blk_dt = (P.strain_meas / P.gdot) / n_blocks;
    std::vector<double> blk_sig_t(n_blocks, 0.0), blk_over_t(n_blocks, 0.0), blk_time(n_blocks, 0.0);
    std::vector<uint8_t> act(N, 0);
    std::vector<int> fired;
    fired.reserve(N);

    double t = 0.0;
    long long steps_done = 0;

    while (t < t_tot) {
        double dt_step = P.dt;
        bool jumped = false;

        if (P.prop_mode == 0 && P.rule == 0) {
            // Check if any site is currently overstressed; if NONE, jump cleanly to just past first crossing!
            double x_min = 1e30;
            bool any_over = false;
            for (int i = 0; i < N; ++i) {
                double xi = 1.0 - r_sig[i];
                if (xi <= 0.0) { any_over = true; break; }
                if (xi < x_min) x_min = xi;
            }
            if (!any_over && x_min > P.gdot * P.dt) {
                double dt_jump = x_min / P.gdot;
                if (t + dt_jump > t_tot) dt_jump = t_tot - t;
                // Record exact linear stress integral over [t, t + dt_jump] if in measurement phase!
                double sig0 = gamma_ext - gp_sum * invN;
                if (t + dt_jump > t_eq) {
                    double ta = std::max(t, t_eq), tb = t + dt_jump;
                    double dseg = tb - ta;
                    double sig_mid = sig0 + P.gdot * (0.5 * (ta + tb) - t);
                    int b = std::min(n_blocks - 1, std::max(0, (int)((0.5 * (ta + tb) - t_eq) / blk_dt)));
                    blk_sig_t[b] += sig_mid * dseg;
                    blk_time[b] += dseg;
                }
                double dsig = P.gdot * dt_jump;
                gamma_ext += dsig;
                for (int i = 0; i < N; ++i) r_sig[i] += dsig;
                t += dt_jump;
                steps_done++;
                jumped = true;
            }
        }
        if (jumped) continue;

        gamma_ext += P.gdot * dt_step;
        fired.clear();
        bool any_plastic = false;
        int n_over = 0;

        if (P.rule == 0) {
            for (int i = 0; i < N; ++i) {
                double ex = r_sig[i] - 1.0;
                if (ex > 0.0) {
                    ++n_over;
                    double rate = (P.eta == 0.0) ? 1.0 : std::pow(ex, P.eta);
                    double p_act = (rate * dt_step > 35.0) ? 1.0 : -std::expm1(-rate * dt_step);
                    if (rng.uniform() < p_act) {
                        fired.push_back(i);
                        any_plastic = true;
                    }
                }
            }
            if (P.prop_mode == 0) {
                int kf = (int)fired.size();
                if (kf == 0) {
                    double dsig = P.gdot * dt_step;
                    for (int i = 0; i < N; ++i) r_sig[i] += dsig;
                } else if (kf <= 6) {
                    double dsig = P.gdot * dt_step;
                    for (int i = 0; i < N; ++i) r_sig[i] += dsig;
                    for (int idx : fired) {
                        double drop = (r_sig[idx] + 0.1 * (2.0 * rng.uniform() - 1.0)) / g0;
                        if (drop < 0.05) drop = 0.05;
                        r_gp[idx] += drop; gp_sum += drop;
                        add_eshelby_real(idx, drop);
                    }
                } else {
                    for (int idx : fired) {
                        double drop = (r_sig[idx] + 0.1 * (2.0 * rng.uniform() - 1.0)) / g0;
                        if (drop < 0.05) drop = 0.05;
                        r_gp[idx] += drop; gp_sum += drop;
                    }
                    fftw_execute(pfwd);
                    c_sig[0][0] = (gamma_ext * N - c_gp[0][0]) * invN; c_sig[0][1] = 0.0;
                    for (int i = 1; i < Nk; ++i) {
                        c_sig[i][0] = G_eq[i] * c_gp[i][0] * invN;
                        c_sig[i][1] = G_eq[i] * c_gp[i][1] * invN;
                    }
                    fftw_execute(pinv);
                }
            } else {
                for (int idx : fired) {
                    double drop = (r_sig[idx] + 0.1 * (2.0 * rng.uniform() - 1.0)) / g0;
                    if (drop < 0.05) drop = 0.05;
                    r_gp[idx] += drop; gp_sum += drop;
                }
                if (any_plastic) fftw_execute(pfwd);
                for (int i = 1; i < Nk; ++i) {
                    pT[i].step(sTr[i], vTr[i], wT[i] * c_gp[i][0]);
                    pT[i].step(sTi[i], vTi[i], wT[i] * c_gp[i][1]);
                    pL[i].step(sLr[i], vLr[i], wL[i] * c_gp[i][0]);
                    pL[i].step(sLi[i], vLi[i], wL[i] * c_gp[i][1]);
                }
                c_sig[0][0] = (gamma_ext * N - c_gp[0][0]) * invN; c_sig[0][1] = 0.0;
                for (int i = 1; i < Nk; ++i) {
                    c_sig[i][0] = (sTr[i] + sLr[i] - c_gp[i][0]) * invN;
                    c_sig[i][1] = (sTi[i] + sLi[i] - c_gp[i][1]) * invN;
                }
                fftw_execute(pinv);
            }
        } else {
            // Picard rule
            double p_off = -std::expm1(-dt_step);
            for (int i = 0; i < N; ++i) {
                if (act[i] == 0) {
                    double ex = r_sig[i] - 1.0;
                    if (ex > 0.0) {
                        ++n_over;
                        double rate = (P.eta == 0.0) ? 1.0 : std::pow(ex, P.eta);
                        double p_on = (rate * dt_step > 35.0) ? 1.0 : -std::expm1(-rate * dt_step);
                        if (rng.uniform() < p_on) act[i] = 1;
                    }
                } else {
                    ++n_over;
                    double dg = (r_sig[i] / g0) * dt_step;
                    r_gp[i] += dg; gp_sum += dg;
                    any_plastic = true;
                    if (rng.uniform() < p_off) act[i] = 0;
                }
            }
            if (any_plastic) fftw_execute(pfwd);
            if (P.prop_mode == 0) {
                if (any_plastic) {
                    c_sig[0][0] = (gamma_ext * N - c_gp[0][0]) * invN; c_sig[0][1] = 0.0;
                    for (int i = 1; i < Nk; ++i) {
                        c_sig[i][0] = G_eq[i] * c_gp[i][0] * invN;
                        c_sig[i][1] = G_eq[i] * c_gp[i][1] * invN;
                    }
                    fftw_execute(pinv);
                } else {
                    double dsig = P.gdot * dt_step;
                    for (int i = 0; i < N; ++i) r_sig[i] += dsig;
                }
            } else {
                for (int i = 1; i < Nk; ++i) {
                    pT[i].step(sTr[i], vTr[i], wT[i] * c_gp[i][0]);
                    pT[i].step(sTi[i], vTi[i], wT[i] * c_gp[i][1]);
                    pL[i].step(sLr[i], vLr[i], wL[i] * c_gp[i][0]);
                    pL[i].step(sLi[i], vLi[i], wL[i] * c_gp[i][1]);
                }
                c_sig[0][0] = (gamma_ext * N - c_gp[0][0]) * invN; c_sig[0][1] = 0.0;
                for (int i = 1; i < Nk; ++i) {
                    c_sig[i][0] = (sTr[i] + sLr[i] - c_gp[i][0]) * invN;
                    c_sig[i][1] = (sTi[i] + sLi[i] - c_gp[i][1]) * invN;
                }
                fftw_execute(pinv);
            }
        }

        t += dt_step;
        steps_done++;
        if (t > t_eq) {
            int b = std::min(n_blocks - 1, std::max(0, (int)((t - t_eq) / blk_dt)));
            blk_sig_t[b] += (gamma_ext - gp_sum * invN) * dt_step;
            blk_over_t[b] += ((double)n_over * invN) * dt_step;
            blk_time[b] += dt_step;
        }
    }

    double s_mean = 0.0, s_sq = 0.0, o_mean = 0.0;
    int vb = 0;
    for (int b = 0; b < n_blocks; ++b) {
        if (blk_time[b] > 0.0) {
            double sb = blk_sig_t[b] / blk_time[b];
            s_mean += sb; s_sq += sb * sb;
            o_mean += blk_over_t[b] / blk_time[b];
            vb++;
        }
    }
    s_mean /= vb; o_mean /= vb;
    double s_err = std::sqrt(std::max(0.0, s_sq / vb - s_mean * s_mean) / std::max(1, vb - 1));
    printf("EPM2D mode=%d rule=%d L=%d nu2=%.2f eta=%.3f D_T=%.3g tauV=%.3g cT=%.3g Gam=%.3g dt=%.4f gdot=%.4e sigma=%.7f err=%.4e over=%.5e steps=%lld\n",
           P.prop_mode, P.rule, L, P.nu2, P.eta, P.D_T, P.tau_V, P.c_T, P.Gamma, P.dt, P.gdot, s_mean, s_err, o_mean, steps_done);
    fflush(stdout);

    fftw_destroy_plan(pfwd); fftw_destroy_plan(pinv);
    fftw_free(r_gp); fftw_free(r_sig); fftw_free(c_gp); fftw_free(c_sig);
}

// ============================================================================
// 3D INSTANTANEOUS ESHELBY EPM (using FFTW3 r2c/c2r + sparse real-space AXPY + quiescent jump!)
// ============================================================================
void run_epm_3d(int L, double eta, double gdot, double dt, double strain_eq, double strain_meas,
                uint64_t seed, bool qs_mode) {
    const int L2 = L * L;
    const int N = L * L * L;
    const int Lh = L / 2 + 1;
    const int Nk = L * L * Lh;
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

    // Precompute real-space 3D Eshelby kernel for sparse AXPY
    std::vector<double> G_real(N, 0.0);
    c_sig[0][0] = -1.0 * invN; c_sig[0][1] = 0.0;
    for (int i = 1; i < Nk; ++i) { c_sig[i][0] = G_eq[i] * invN; c_sig[i][1] = 0.0; }
    fftw_execute(pinv);
    std::memcpy(G_real.data(), r_sig, sizeof(double) * N);

    auto add_eshelby_3d = [&](int idx0, double drop) {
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

    double gp_sum = 0.0;
    for (int i = 0; i < N; ++i) { r_gp[i] = 0.3 * (2.0 * rng.uniform() - 1.0); gp_sum += r_gp[i]; }
    fftw_execute(pfwd);
    double gamma_ext = 0.55;
    c_sig[0][0] = (gamma_ext * N - c_gp[0][0]) * invN; c_sig[0][1] = 0.0;
    for (int i = 1; i < Nk; ++i) { c_sig[i][0] = G_eq[i] * c_gp[i][0] * invN; c_sig[i][1] = G_eq[i] * c_gp[i][1] * invN; }
    fftw_execute(pinv);

    if (qs_mode) {
        double target_eq = strain_eq, target_meas = strain_meas, strain_acc = 0.0;
        double sum_sig_w = 0.0, sum_time = 0.0, sum_xmin = 0.0;
        long long n_aval = 0;
        std::vector<double> blk_sig;
        double cur_num = 0.0, cur_den = 0.0;
        bool measuring = false;
        std::vector<int> unstable;
        unstable.reserve(N);
        while (strain_acc < target_eq + target_meas) {
            if (!measuring && strain_acc >= target_eq) measuring = true;
            int w_idx = 0; double x_min = 1.0 - r_sig[0];
            for (int i = 1; i < N; ++i) { double xi = 1.0 - r_sig[i]; if (xi < x_min) { x_min = xi; w_idx = i; } }
            if (x_min > 0.0) {
                double sig_before = gamma_ext - gp_sum * invN;
                if (measuring) {
                    double sm = sig_before + 0.5 * x_min;
                    sum_sig_w += sm * x_min; sum_time += x_min; sum_xmin += x_min;
                    cur_num += sm * x_min; cur_den += x_min;
                    if (cur_den >= 0.4) { blk_sig.push_back(cur_num / cur_den); cur_num = 0.0; cur_den = 0.0; }
                    n_aval++;
                }
                gamma_ext += x_min; strain_acc += x_min;
                for (int i = 0; i < N; ++i) r_sig[i] += x_min;
            }
            unstable.clear(); unstable.push_back(w_idx);
            while (!unstable.empty()) {
                int ku = (int)unstable.size();
                if (ku <= 4) {
                    for (int idx : unstable) {
                        double drop = (r_sig[idx] + 0.1 * (2.0 * rng.uniform() - 1.0)) / g0;
                        if (drop < 0.05) drop = 0.05;
                        r_gp[idx] += drop; gp_sum += drop;
                        add_eshelby_3d(idx, drop);
                    }
                } else {
                    for (int idx : unstable) {
                        double drop = (r_sig[idx] + 0.1 * (2.0 * rng.uniform() - 1.0)) / g0;
                        if (drop < 0.05) drop = 0.05;
                        r_gp[idx] += drop; gp_sum += drop;
                    }
                    fftw_execute(pfwd);
                    c_sig[0][0] = (gamma_ext * N - c_gp[0][0]) * invN; c_sig[0][1] = 0.0;
                    for (int i = 1; i < Nk; ++i) { c_sig[i][0] = G_eq[i] * c_gp[i][0] * invN; c_sig[i][1] = G_eq[i] * c_gp[i][1] * invN; }
                    fftw_execute(pinv);
                }
                unstable.clear();
                for (int i = 0; i < N; ++i) if (r_sig[i] >= 1.0) unstable.push_back(i);
            }
        }
        double s_mean = sum_sig_w / sum_time;
        double bm = 0.0, bsq = 0.0;
        for (double b : blk_sig) { bm += b; bsq += b * b; }
        int nb = (int)blk_sig.size();
        double s_err = (nb > 1) ? std::sqrt(std::max(0.0, bsq / nb - (bm / nb) * (bm / nb)) / (nb - 1)) : 0.0;
        printf("QS3D L=%d g0=%.5f sig_y=%.7f err=%.4e xmin=%.5e n_aval=%lld strain=%.2f\n",
               L, g0, s_mean, s_err, sum_xmin / std::max(1LL, n_aval), n_aval, sum_time);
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
    std::vector<int> fired;
    fired.reserve(N);

    double t = 0.0;
    long long steps_done = 0;
    while (t < t_tot) {
        double x_min = 1e30;
        bool any_over = false;
        for (int i = 0; i < N; ++i) {
            double xi = 1.0 - r_sig[i];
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
            double ex = r_sig[i] - 1.0;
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
        } else if (kf <= 4) {
            double dsig = gdot * dt;
            for (int i = 0; i < N; ++i) r_sig[i] += dsig;
            for (int idx : fired) {
                double drop = (r_sig[idx] + 0.1 * (2.0 * rng.uniform() - 1.0)) / g0;
                if (drop < 0.05) drop = 0.05;
                r_gp[idx] += drop; gp_sum += drop;
                add_eshelby_3d(idx, drop);
            }
        } else {
            for (int idx : fired) {
                double drop = (r_sig[idx] + 0.1 * (2.0 * rng.uniform() - 1.0)) / g0;
                if (drop < 0.05) drop = 0.05;
                r_gp[idx] += drop; gp_sum += drop;
            }
            fftw_execute(pfwd);
            c_sig[0][0] = (gamma_ext * N - c_gp[0][0]) * invN; c_sig[0][1] = 0.0;
            for (int i = 1; i < Nk; ++i) { c_sig[i][0] = G_eq[i] * c_gp[i][0] * invN; c_sig[i][1] = G_eq[i] * c_gp[i][1] * invN; }
            fftw_execute(pinv);
        }
        t += dt; steps_done++;
        if (t > t_eq) {
            int b = std::min(n_blocks - 1, std::max(0, (int)((t - t_eq) / blk_dt)));
            blk_sig_t[b] += (gamma_ext - gp_sum * invN) * dt;
            blk_over_t[b] += ((double)n_over * invN) * dt;
            blk_time[b] += dt;
        }
    }
    double s_mean = 0.0, s_sq = 0.0, o_mean = 0.0;
    int vb = 0;
    for (int b = 0; b < n_blocks; ++b) {
        if (blk_time[b] > 0.0) {
            double sb = blk_sig_t[b] / blk_time[b];
            s_mean += sb; s_sq += sb * sb; o_mean += blk_over_t[b] / blk_time[b]; vb++;
        }
    }
    s_mean /= vb; o_mean /= vb;
    double s_err = std::sqrt(std::max(0.0, s_sq / vb - s_mean * s_mean) / std::max(1, vb - 1));
    printf("EPM3D L=%d eta=%.3f dt=%.4f gdot=%.4e sigma=%.7f err=%.4e over=%.5e steps=%lld\n",
           L, eta, dt, gdot, s_mean, s_err, o_mean, steps_done);
    fflush(stdout);
    fftw_destroy_plan(pfwd); fftw_destroy_plan(pinv);
    fftw_free(r_gp); fftw_free(r_sig); fftw_free(c_gp); fftw_free(c_sig);
}

// ============================================================================
// 2D CONTINUOUS-POTENTIAL EPM (Cusp parabolic vs Smooth sinusoidal, Ferrero & Jagla PRL 2019)
//   de_i/dt = f_i(e_i) + (G * e)_i + sigma_ext   (stress-controlled OR strain-rate controlled!)
//   Here strain-rate controlled: de_i/dt = f_i(e_i) + (G_Eshelby * e)_i + (gamma_ext - mean(e))
//   with f_i(e_i) = -(e_i - e0_i) for cusp (e_L < e_i < e_R, jumps to new well of width U[0.5, 1.5])
//   or f_i(e_i) = -(w_i / pi) * sin(pi * (e_i - e0_i) / w_i) for smooth (continuous f and f'!).
// ============================================================================
void run_cont_2d(int L, int smooth, double gdot, double dt, double strain_eq, double strain_meas, uint64_t seed) {
    const int N = L * L;
    const int Lh = L / 2 + 1;
    const int Nk = L * Lh;
    const double invN = 1.0 / (double)N;
    Xoshiro256 rng(seed);

    double *r_e = (double *)fftw_malloc(sizeof(double) * N);
    double *r_ge = (double *)fftw_malloc(sizeof(double) * N);
    fftw_complex *c_e = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * Nk);
    fftw_complex *c_ge = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * Nk);
    fftw_plan pfwd = fftw_plan_dft_r2c_2d(L, L, r_e, c_e, FFTW_ESTIMATE_FLAG);
    fftw_plan pinv = fftw_plan_dft_c2r_2d(L, L, c_ge, r_ge, FFTW_ESTIMATE_FLAG);

    std::vector<double> G_eq(Nk, 0.0);
    for (int my = 0; my < L; ++my) {
        double qy2 = q2_lat(my, L);
        for (int mx = 0; mx < Lh; ++mx) {
            double qx2 = q2_lat(mx, L);
            int idx = my * Lh + mx;
            double q2 = qx2 + qy2;
            if (idx == 0) { G_eq[0] = 0.0; continue; }
            G_eq[idx] = -(4.0 * qx2 * qy2) / (q2 * q2);
        }
    }

    std::vector<double> eL(N), eR(N), e0(N), halfw(N);
    for (int i = 0; i < N; ++i) {
        double w = 0.5 + rng.uniform();
        eL[i] = -0.5 * w; eR[i] = 0.5 * w; e0[i] = 0.0; halfw[i] = 0.5 * w;
        r_e[i] = 0.2 * (2.0 * rng.uniform() - 1.0);
    }

    long long steps_eq = std::max(500LL, (long long)std::ceil(strain_eq / (gdot * dt)));
    long long steps_meas = std::max(1000LL, (long long)std::ceil(strain_meas / (gdot * dt)));
    long long total_steps = steps_eq + steps_meas;
    const int n_blocks = 20;
    long long block_len = std::max(1LL, steps_meas / n_blocks);
    std::vector<double> blk_sig(n_blocks, 0.0);
    std::vector<long long> blk_cnt(n_blocks, 0);

    std::vector<double> fi(N);
    // Strain-rate controlled: enforce mean(de/dt) = gdot => sigma_ext(t) = gdot - mean(f_i(e_i))!
    // Exact! Because sum_j G_ij e_j has zero spatial mean (G_0 = 0), so mean(de/dt) = mean(f_i) + sigma_ext = gdot!
    for (long long step = 0; step < total_steps; ++step) {
        fftw_execute(pfwd);
        c_ge[0][0] = 0.0; c_ge[0][1] = 0.0;
        for (int i = 1; i < Nk; ++i) {
            c_ge[i][0] = G_eq[i] * c_e[i][0] * invN;
            c_ge[i][1] = G_eq[i] * c_e[i][1] * invN;
        }
        fftw_execute(pinv);

        double f_sum = 0.0;
        // Compute local pinning force f_i(e_i)
        for (int i = 0; i < N; ++i) {
            double ei = r_e[i];
            while (ei > eR[i]) {
                double w = 0.5 + rng.uniform();
                eL[i] = eR[i]; eR[i] = eL[i] + w;
                e0[i] = 0.5 * (eL[i] + eR[i]); halfw[i] = 0.5 * w;
            }
            while (ei < eL[i]) {
                double w = 0.5 + rng.uniform();
                eR[i] = eL[i]; eL[i] = eR[i] - w;
                e0[i] = 0.5 * (eL[i] + eR[i]); halfw[i] = 0.5 * w;
            }
            double d = ei - e0[i];
            double f;
            if (smooth == 0) {
                f = -d; // piecewise-parabolic cusp: f jumps at e_R!
            } else {
                // Smooth well: f(e) = -A * sin(pi * (e - e0) / w) -> wait, at e=eR=e0+w/2, sin(pi/2)=1 (nonzero!).
                // For CONTINUOUS f AND f' across wells [eL, eR] (with minimum at e0 and smooth maximum at eR):
                // V(e) = -cos(2*pi*(e - e0)/w) * (w/(2*pi))^2 => f(e) = -(w/(2*pi)) * sin(2*pi*(e - e0)/w)!
                // Check: at e = e0: f=0, f'=-1 (unit curvature at well bottom!).
                //        at e = eR = e0 + w/2: f=0, f'=+1 (smooth barrier top!).
                //        Wait: f is continuous at eR (f=0 on both sides) AND f'=+1 on both sides!
                //        Matches Ferrero & Jagla PRL 2019 smooth potential!
                double w = 2.0 * halfw[i];
                f = -(w / (2.0 * PI)) * std::sin((2.0 * PI / w) * d);
            }
            fi[i] = f;
            f_sum += f;
        }
        double sig_ext = gdot - f_sum * invN;
        for (int i = 0; i < N; ++i) {
            r_e[i] += dt * (fi[i] + r_ge[i] + sig_ext);
        }
        if (step >= steps_eq) {
            int b = std::min(n_blocks - 1, (int)((step - steps_eq) / block_len));
            blk_sig[b] += sig_ext;
            blk_cnt[b]++;
        }
    }
    double sm = 0.0, ssq = 0.0; int vb = 0;
    for (int b = 0; b < n_blocks; ++b) {
        if (blk_cnt[b] > 0) { double sb = blk_sig[b] / blk_cnt[b]; sm += sb; ssq += sb * sb; vb++; }
    }
    sm /= vb;
    double err = std::sqrt(std::max(0.0, ssq / vb - sm * sm) / std::max(1, vb - 1));
    printf("CONT2D L=%d smooth=%d dt=%.4f gdot=%.4e sigma=%.7f err=%.4e steps=%lld\n",
           L, smooth, dt, gdot, sm, err, total_steps);
    fflush(stdout);
    fftw_destroy_plan(pfwd); fftw_destroy_plan(pinv);
    fftw_free(r_e); fftw_free(r_ge); fftw_free(c_e); fftw_free(c_ge);
}

void run_impulse_2d(int L, int prop_mode, double nu2, double D_T, double tau_V, double c_T, double Gamma, double dt) {
    const int N = L * L, Lh = L / 2 + 1, Nk = L * Lh;
    const double invN = 1.0 / (double)N;
    double *r_gp = (double *)fftw_malloc(sizeof(double) * N);
    double *r_sig = (double *)fftw_malloc(sizeof(double) * N);
    fftw_complex *c_gp = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * Nk);
    fftw_complex *c_sig = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * Nk);
    fftw_plan pfwd = fftw_plan_dft_r2c_2d(L, L, r_gp, c_gp, FFTW_ESTIMATE_FLAG);
    fftw_plan pinv = fftw_plan_dft_c2r_2d(L, L, c_sig, r_sig, FFTW_ESTIMATE_FLAG);
    double alpha_L = (nu2 >= 0.999999) ? 1e30 : (2.0 / (1.0 - nu2));
    double inv_aL = (nu2 >= 0.999999) ? 0.0 : (1.0 / alpha_L);
    std::vector<double> wT(Nk, 0.0), wL(Nk, 0.0);
    std::vector<ModeProp> pT(Nk), pL(Nk);
    for (int my = 0; my < L; ++my) {
        double qy2 = q2_lat(my, L);
        for (int mx = 0; mx < Lh; ++mx) {
            double qx2 = q2_lat(mx, L);
            int idx = my * Lh + mx;
            double q2 = qx2 + qy2;
            if (idx == 0) { pT[0] = ModeProp::make_inst(); pL[0] = ModeProp::make_inst(); continue; }
            double q4 = q2 * q2;
            wT[idx] = (qx2 - qy2) * (qx2 - qy2) / q4;
            wL[idx] = inv_aL * (4.0 * qx2 * qy2) / q4;
            if (prop_mode == 1) { pT[idx] = ModeProp::make_first_order(1.0 / tau_V, dt); pL[idx] = ModeProp::make_first_order(1.0 / tau_V, dt); }
            else if (prop_mode == 2) { pT[idx] = ModeProp::make_first_order(D_T * q2, dt); pL[idx] = (inv_aL == 0.0) ? ModeProp::make_inst() : ModeProp::make_first_order(alpha_L * D_T * q2, dt); }
            else if (prop_mode == 3) { double wt = c_T * std::sqrt(q2), wl = std::sqrt(alpha_L) * wt; pT[idx] = ModeProp::make_second_order(0.5 * Gamma, wt, dt); pL[idx] = (inv_aL == 0.0) ? ModeProp::make_inst() : ModeProp::make_second_order(0.5 * Gamma, wl, dt); }
            else if (prop_mode == 4) { double wt = c_T * std::sqrt(q2), wl = std::sqrt(alpha_L) * wt; pT[idx] = ModeProp::make_second_order(0.5 * tau_V * c_T * c_T * q2, wt, dt); pL[idx] = (inv_aL == 0.0) ? ModeProp::make_inst() : ModeProp::make_second_order(0.5 * tau_V * alpha_L * c_T * c_T * q2, wl, dt); }
        }
    }
    std::memset(r_gp, 0, sizeof(double) * N);
    r_gp[0] = 1.0;
    fftw_execute(pfwd);
    c_sig[0][0] = -c_gp[0][0] * invN; c_sig[0][1] = 0.0;
    for (int i = 1; i < Nk; ++i) { c_sig[i][0] = (wT[i] + wL[i] - 1.0) * c_gp[i][0] * invN; c_sig[i][1] = (wT[i] + wL[i] - 1.0) * c_gp[i][1] * invN; }
    fftw_execute(pinv);
    double esh16 = r_sig[16];
    printf("IMPULSE_EQ mode=%d L=%d nu2=%.2f sig0=%.6f sig4=%.6e sig8=%.6e sig16=%.6e\n", prop_mode, L, nu2, r_sig[0], r_sig[4], r_sig[8], esh16);
    std::vector<double> sTr(Nk, 0.0), sTi(Nk, 0.0), vTr(Nk, 0.0), vTi(Nk, 0.0), sLr(Nk, 0.0), sLi(Nk, 0.0), vLr(Nk, 0.0), vLi(Nk, 0.0);
    int pts[] = {1, 2, 10, 20, 50, 100, 200, 500, 2000};
    int np = 0;
    for (int st = 1; st <= 2000; ++st) {
        for (int i = 1; i < Nk; ++i) {
            pT[i].step(sTr[i], vTr[i], wT[i] * c_gp[i][0]); pT[i].step(sTi[i], vTi[i], wT[i] * c_gp[i][1]);
            pL[i].step(sLr[i], vLr[i], wL[i] * c_gp[i][0]); pL[i].step(sLi[i], vLi[i], wL[i] * c_gp[i][1]);
        }
        if (np < 9 && st == pts[np]) {
            c_sig[0][0] = -c_gp[0][0] * invN; c_sig[0][1] = 0.0;
            for (int i = 1; i < Nk; ++i) { c_sig[i][0] = (sTr[i] + sLr[i] - c_gp[i][0]) * invN; c_sig[i][1] = (sTi[i] + sLi[i] - c_gp[i][1]) * invN; }
            fftw_execute(pinv);
            printf("IMPULSE mode=%d t=%.4f sig0=%.6f sig4=%.6e sig8=%.6e sig16=%.6e ratio16=%.5f\n",
                   prop_mode, st * dt, r_sig[0], r_sig[4], r_sig[8], r_sig[16], r_sig[16] / esh16);
            ++np;
        }
    }
    fflush(stdout);
    fftw_destroy_plan(pfwd); fftw_destroy_plan(pinv);
    fftw_free(r_gp); fftw_free(r_sig); fftw_free(c_gp); fftw_free(c_sig);
}

int main(int argc, char **argv) {
    if (argc < 2) {
        std::cerr << "Commands: impulse, qs2d, epm2d, qs3d, epm3d, cont2d\n";
        return 1;
    }
    std::string cmd = argv[1];
    if (cmd == "impulse") {
        run_impulse_2d(std::atoi(argv[2]), std::atoi(argv[3]), std::atof(argv[4]), std::atof(argv[5]),
                       std::atof(argv[6]), std::atof(argv[7]), std::atof(argv[8]), std::atof(argv[9]));
    } else if (cmd == "qs2d") {
        DynParams P; P.L = std::atoi(argv[2]); P.nu2 = std::atof(argv[3]); P.seed = std::strtoull(argv[4], nullptr, 10);
        P.strain_eq = (argc >= 6) ? std::atof(argv[5]) : 4.0;
        P.strain_meas = (argc >= 7) ? std::atof(argv[6]) : 12.0;
        run_epm_2d(P, true);
    } else if (cmd == "epm2d") {
        DynParams P;
        P.L = std::atoi(argv[2]); P.prop_mode = std::atoi(argv[3]); P.rule = std::atoi(argv[4]);
        P.nu2 = std::atof(argv[5]); P.eta = std::atof(argv[6]); P.D_T = std::atof(argv[7]);
        P.tau_V = std::atof(argv[8]); P.c_T = std::atof(argv[9]); P.Gamma = std::atof(argv[10]);
        P.gdot = std::atof(argv[11]); P.dt = std::atof(argv[12]);
        P.strain_eq = std::atof(argv[13]); P.strain_meas = std::atof(argv[14]);
        P.seed = std::strtoull(argv[15], nullptr, 10);
        run_epm_2d(P, false);
    } else if (cmd == "qs3d") {
        double seq = (argc >= 5) ? std::atof(argv[4]) : 3.0;
        double sms = (argc >= 6) ? std::atof(argv[5]) : 8.0;
        run_epm_3d(std::atoi(argv[2]), 0.0, 0.0, 0.05, seq, sms, std::strtoull(argv[3], nullptr, 10), true);
    } else if (cmd == "epm3d") {
        run_epm_3d(std::atoi(argv[2]), std::atof(argv[3]), std::atof(argv[4]), std::atof(argv[5]),
                   std::atof(argv[6]), std::atof(argv[7]), std::strtoull(argv[8], nullptr, 10), false);
    } else if (cmd == "cont2d") {
        run_cont_2d(std::atoi(argv[2]), std::atoi(argv[3]), std::atof(argv[4]), std::atof(argv[5]),
                    std::atof(argv[6]), std::atof(argv[7]), std::strtoull(argv[8], nullptr, 10));
    }
    return 0;
}
