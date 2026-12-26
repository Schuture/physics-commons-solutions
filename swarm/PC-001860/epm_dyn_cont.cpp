// Variational 2D Dynamic-Propagator Continuous-Potential EPM + Renewed-Disorder 2D/3D Stochastic EPM
// for PC-001860 (Universality of the asymptotic Herschel-Bulkley exponent of amorphous solids).
//
// Part A: Variational 2D Continuous-Potential EPM coupled to exact 2-mode compressible continuum propagators:
//   tau_pl * d(gp_i)/dt = sig_el_i + f_pin,i(gp_i)
//   sig_el(q != 0, t) = s_T(q, t) + s_L(q, t) - mu * gp(q, t),   sig_el(0, t) = mu * (gamma_ext(t) - mean(gp))
//   Modes:
//     0: instantaneous Eshelby (rho=0, zeta=0, eta_v=0; z_prop=0)
//     1: massless Kelvin-Voigt / pairwise drag (rho=0, zeta=0, tau_V=eta_v/mu > 0; z_prop=0; sig_tot = sig_el + tau_V*gdot)
//     2: massless diffusive substrate/MFD drag (rho=0, D_T=mu/zeta > 0, D_L=alpha_L*D_T; z_prop=2)
//     3: massive + substrate/Langevin drag (c_T, c_L, Gamma=zeta/rho=c_T/ell_M; acoustic -> diffusive across ell_M)
//     4: massive + pairwise/Kelvin-Voigt drag (c_T, c_L, tau_V=ell_V/c_T; KV -> underdamped acoustic across ell_V)
//   Pinning potentials (random well widths w_i ~ U[0.5, 1.5] renewed on every crossing):
//     smooth=0: piecewise-parabolic cusp well (k_p=1.0), discontinuous force jump at e_R -> sharp barrier (eta=0)
//     smooth=1: C^1-smooth sinusoidal well (k_p=3.0 > mu=1.0), quadratic saddle-node -> smooth barrier (eta=1/2)
//   Exact Lyapunov energy balance at imposed gdot:
//     Sigma_tot * gdot = <tau_pl (dgp/dt)^2 + zeta |du/dt|^2 + 2 eta_v (d eps/dt)^2> >= 0.
//
// Part B: Renewed-disorder 2D & 3D Instantaneous Stochastic EPM (sig_th_i ~ U[0.5, 1.5] renewed on each yield)
//   eliminating uniform-threshold slip-plane slow mixing, WITH exact model-matched asynchronous QS Sigma_y(L)!
//
// Compile: g++ -O3 -march=native -std=c++17 epm_dyn_cont.cpp /usr/lib/x86_64-linux-gnu/libfftw3.so.3 -lm -o epm_dyn_cont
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
    double a11 = 0.0, a12 = 0.0, a21 = 0.0, a22 = 0.0;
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
// PART A: VARIATIONAL 2D CONTINUOUS-POTENTIAL DYNAMIC-PROPAGATOR EPM
// ============================================================================
struct ContParams {
    int L = 64;
    int prop_mode = 0; // 0=inst, 1=KV, 2=diffusive, 3=inert+sub, 4=inert+KV
    int smooth = 0;    // 0=cusp (k_p=1.0, eta=0), 1=smooth sinusoidal (k_p=3.0, eta=1/2)
    double nu2 = 0.70;
    double D_T = 1.0;
    double tau_V = 1.0;
    double c_T = 2.0;
    double Gamma = 0.5;
    double gdot = 1e-3;
    double dt = 0.05;
    double strain_eq = 3.0;
    double strain_meas = 8.0;
    uint64_t seed = 42;
};

void run_cont_dyn_2d(const ContParams &P, bool qs_mode) {
    const int L = P.L;
    const int N = L * L;
    const int Lh = L / 2 + 1;
    const int Nk = L * Lh;
    const double invN = 1.0 / (double)N;
    const double kp = (P.smooth == 0) ? 1.0 : 3.0;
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
    for (int my = 0; my < L; ++my) {
        double qy2 = q2_lat(my, L);
        for (int mx = 0; mx < Lh; ++mx) {
            double qx2 = q2_lat(mx, L);
            int idx = my * Lh + mx;
            double q2 = qx2 + qy2;
            if (idx == 0) {
                wT[0] = 0.0; wL[0] = 0.0; G_eq[0] = -1.0;
                pT[0] = ModeProp::make_inst(); pL[0] = ModeProp::make_inst();
                continue;
            }
            double q4 = q2 * q2;
            wT[idx] = (qx2 - qy2) * (qx2 - qy2) / q4;
            wL[idx] = inv_aL * (4.0 * qx2 * qy2) / q4;
            G_eq[idx] = wT[idx] + wL[idx] - 1.0;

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

    // Initialize local pinning wells [eL, eR] with random widths w ~ U[0.5, 1.5]
    std::vector<double> eL(N), eR(N), e0(N), w_well(N);
    double gp_sum = 0.0;
    for (int i = 0; i < N; ++i) {
        double w = 0.5 + rng.uniform();
        eL[i] = -0.5 * w; eR[i] = 0.5 * w; e0[i] = 0.0; w_well[i] = w;
        r_gp[i] = 0.1 * w * (2.0 * rng.uniform() - 1.0);
        gp_sum += r_gp[i];
    }
    fftw_execute(pfwd);
    std::vector<double> sTr(Nk, 0.0), sTi(Nk, 0.0), vTr(Nk, 0.0), vTi(Nk, 0.0);
    std::vector<double> sLr(Nk, 0.0), sLi(Nk, 0.0), vLr(Nk, 0.0), vLi(Nk, 0.0);
    for (int i = 1; i < Nk; ++i) {
        sTr[i] = wT[i] * c_gp[i][0]; sTi[i] = wT[i] * c_gp[i][1];
        sLr[i] = wL[i] * c_gp[i][0]; sLi[i] = wL[i] * c_gp[i][1];
    }

    double gamma_ext = 0.35;
    auto compute_sig = [&]() {
        fftw_execute(pfwd);
        if (P.prop_mode == 0) {
            c_sig[0][0] = (gamma_ext * N - c_gp[0][0]) * invN; c_sig[0][1] = 0.0;
            for (int i = 1; i < Nk; ++i) {
                c_sig[i][0] = G_eq[i] * c_gp[i][0] * invN;
                c_sig[i][1] = G_eq[i] * c_gp[i][1] * invN;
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
        }
        fftw_execute(pinv);
    };

    auto step_gp = [&](double dt_use, double &max_v, double &diss_pl, int &n_cross) {
        max_v = 0.0;
        diss_pl = 0.0;
        n_cross = 0;
        double dgp_sum = 0.0;
        for (int i = 0; i < N; ++i) {
            double gpi = r_gp[i];
            double f;
            if (P.smooth == 0) {
                f = -kp * (gpi - e0[i]);
            } else {
                double w = w_well[i];
                f = -(kp * w / (2.0 * PI)) * std::sin((2.0 * PI / w) * (gpi - e0[i]));
            }
            double vel = r_sig[i] + f;
            double av = std::abs(vel);
            if (av > max_v) max_v = av;
            diss_pl += vel * vel;
            double ngp = gpi + dt_use * vel;
            r_gp[i] = ngp;
            dgp_sum += ngp - gpi;
            while (ngp > eR[i]) {
                double w = 0.5 + rng.uniform();
                eL[i] = eR[i]; eR[i] = eL[i] + w;
                e0[i] = 0.5 * (eL[i] + eR[i]); w_well[i] = w;
                n_cross++;
            }
            while (ngp < eL[i]) {
                double w = 0.5 + rng.uniform();
                eR[i] = eL[i]; eL[i] = eR[i] - w;
                e0[i] = 0.5 * (eL[i] + eR[i]); w_well[i] = w;
                n_cross++;
            }
        }
        gp_sum += dgp_sum;
    };

    // Initial stress field
    c_sig[0][0] = (gamma_ext * N - c_gp[0][0]) * invN; c_sig[0][1] = 0.0;
    for (int i = 1; i < Nk; ++i) {
        c_sig[i][0] = G_eq[i] * c_gp[i][0] * invN;
        c_sig[i][1] = G_eq[i] * c_gp[i][1] * invN;
    }
    fftw_execute(pinv);

    if (qs_mode) {
        // Exact slow-loading quasistatic protocol (for Mode 0, 1, 2, 3, 4!):
        // Apply small discrete strain steps dgamma, relax at fixed gamma_ext until quiescent,
        // measuring mean stress <Sigma>, avalanche sizes S = sum(n_cross) and durations T!
        // Note: For smooth=0 and Mode 0, we can also check equilibrium; here we use an adaptive
        // protocol: increment gamma_ext by dgam = 2e-3 / sqrt(N/1024) whenever quiescent!
        const double dgam = 1.5e-3 * (64.0 / (double)L);
        const double v_tol = 2e-3;
        double strain_acc = 0.0;
        double sum_sig_w = 0.0, sum_w = 0.0;
        double sum_T = 0.0, sum_T2 = 0.0, sum_S = 0.0, sum_S2 = 0.0;
        long long n_aval = 0;
        std::vector<double> blk_sig;
        double b_num = 0.0, b_den = 0.0;
        bool measuring = false;

        // First pre-shear rapidly at moderate rate to reach steady state before QS measurement
        double pre_gdot = 2e-2;
        long long pre_steps = (long long)(P.strain_eq / (pre_gdot * P.dt));
        for (long long s = 0; s < pre_steps; ++s) {
            gamma_ext += pre_gdot * P.dt;
            double mv, dp; int nc;
            step_gp(P.dt, mv, dp, nc);
            compute_sig();
        }
        // Relax to rest
        for (int r = 0; r < 4000; ++r) {
            double mv, dp; int nc;
            step_gp(P.dt, mv, dp, nc);
            compute_sig();
            if (mv < v_tol && r > 20) break;
        }
        measuring = true;
        while (strain_acc < P.strain_meas) {
            double sig_before = gamma_ext - gp_sum * invN;
            gamma_ext += dgam;
            strain_acc += dgam;
            double sig_after_load = sig_before + dgam;
            // Update stress by +dgam
            for (int i = 0; i < N; ++i) r_sig[i] += dgam;
            int tot_cross = 0;
            int relax_steps = 0;
            while (relax_steps < 50000) {
                double mv, dp; int nc;
                step_gp(P.dt, mv, dp, nc);
                compute_sig();
                tot_cross += nc;
                relax_steps++;
                if (mv < v_tol && nc == 0) {
                    // For inertial modes 3/4, also ensure mode velocities are small
                    if (P.prop_mode == 3 || P.prop_mode == 4) {
                        double vmax = 0.0;
                        for (int i = 1; i < Nk; ++i) {
                            vmax = std::max(vmax, std::abs(vTr[i]) + std::abs(vTi[i]));
                        }
                        if (vmax * invN < 5e-4) break;
                    } else {
                        break;
                    }
                }
            }
            double sig_end = gamma_ext - gp_sum * invN;
            double sm = 0.5 * (sig_before + sig_after_load);
            sum_sig_w += sm * dgam; sum_w += dgam;
            b_num += sm * dgam; b_den += dgam;
            if (b_den >= 0.4) { blk_sig.push_back(b_num / b_den); b_num = 0.0; b_den = 0.0; }
            if (tot_cross > 0) {
                double T = relax_steps * P.dt;
                sum_S += tot_cross; sum_S2 += (double)tot_cross * tot_cross;
                sum_T += T; sum_T2 += T * T;
                n_aval++;
            }
        }
        double s_mean = sum_sig_w / sum_w;
        double bm = 0.0, bsq = 0.0;
        for (double b : blk_sig) { bm += b; bsq += b * b; }
        int nb = (int)blk_sig.size();
        double s_err = (nb > 1) ? std::sqrt(std::max(0.0, bsq / nb - (bm / nb) * (bm / nb)) / (nb - 1)) : 0.0;
        double S_mean = (n_aval > 0) ? (sum_S / n_aval) : 0.0;
        double T_mean = (n_aval > 0) ? (sum_T / n_aval) : 0.0;
        double S2_S = (sum_S > 0) ? (sum_S2 / sum_S) : 0.0;
        double T2_T = (sum_T > 0) ? (sum_T2 / sum_T) : 0.0;
        printf("QSCONT2D mode=%d smooth=%d L=%d nu2=%.2f D_T=%.3g tauV=%.3g cT=%.3g Gam=%.3g sig_y=%.7f err=%.4e n_aval=%lld S_avg=%.2f S2_S=%.2f T_avg=%.2f T2_T=%.2f\n",
               P.prop_mode, P.smooth, L, P.nu2, P.D_T, P.tau_V, P.c_T, P.Gamma, s_mean, s_err, n_aval, S_mean, S2_S, T_mean, T2_T);
        fflush(stdout);
        fftw_destroy_plan(pfwd); fftw_destroy_plan(pinv);
        fftw_free(r_gp); fftw_free(r_sig); fftw_free(c_gp); fftw_free(c_sig);
        return;
    }

    // Finite strain-rate steady-state simulation
    const long long steps_eq = std::max(400LL, (long long)std::ceil(P.strain_eq / (P.gdot * P.dt)));
    const long long steps_meas = std::max(800LL, (long long)std::ceil(P.strain_meas / (P.gdot * P.dt)));
    const long long total_steps = steps_eq + steps_meas;
    const int n_blocks = 20;
    const long long blk_len = std::max(1LL, steps_meas / n_blocks);
    std::vector<double> blk_sig(n_blocks, 0.0), blk_diss(n_blocks, 0.0);
    std::vector<long long> blk_cnt(n_blocks, 0);

    for (long long step = 0; step < total_steps; ++step) {
        gamma_ext += P.gdot * P.dt;
        double mv, dp; int nc;
        step_gp(P.dt, mv, dp, nc);
        compute_sig();
        if (step >= steps_eq) {
            int b = std::min(n_blocks - 1, (int)((step - steps_eq) / blk_len));
            blk_sig[b] += (gamma_ext - gp_sum * invN);
            blk_diss[b] += dp * invN;
            blk_cnt[b]++;
        }
    }

    double sm = 0.0, ssq = 0.0, dm = 0.0;
    int vb = 0;
    for (int b = 0; b < n_blocks; ++b) {
        if (blk_cnt[b] > 0) {
            double sb = blk_sig[b] / blk_cnt[b];
            sm += sb; ssq += sb * sb;
            dm += blk_diss[b] / blk_cnt[b];
            vb++;
        }
    }
    sm /= vb; dm /= vb;
    double err = std::sqrt(std::max(0.0, ssq / vb - sm * sm) / std::max(1, vb - 1));
    double sig_tot = sm + ((P.prop_mode == 1 || P.prop_mode == 4) ? P.tau_V * P.gdot : 0.0);
    printf("CONTDYN2D mode=%d smooth=%d L=%d nu2=%.2f D_T=%.3g tauV=%.3g cT=%.3g Gam=%.3g dt=%.4f gdot=%.4e sig_el=%.7f sig_tot=%.7f err=%.4e diss_pl=%.5e steps=%lld\n",
           P.prop_mode, P.smooth, L, P.nu2, P.D_T, P.tau_V, P.c_T, P.Gamma, P.dt, P.gdot, sm, sig_tot, err, dm, total_steps);
    fflush(stdout);

    fftw_destroy_plan(pfwd); fftw_destroy_plan(pinv);
    fftw_free(r_gp); fftw_free(r_sig); fftw_free(c_gp); fftw_free(c_sig);
}

// ============================================================================
// PART B: RENEWED-DISORDER 3D INSTANTANEOUS EPM (sig_th_i ~ U[0.5, 1.5])
//         + EXACT MODEL-MATCHED ASYNCHRONOUS QS SIGMA_Y(L)!
// ============================================================================
void run_epm3d_dis(int L, double eta, double gdot, double dt, double strain_eq, double strain_meas,
                   uint64_t seed, bool qs_async) {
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

    std::vector<double> sig_th(N);
    double gp_sum = 0.0;
    for (int i = 0; i < N; ++i) {
        sig_th[i] = 0.5 + rng.uniform(); // renewed U[0.5, 1.5]
        r_gp[i] = 0.3 * (2.0 * rng.uniform() - 1.0);
        gp_sum += r_gp[i];
    }
    fftw_execute(pfwd);
    double gamma_ext = 0.50;
    c_sig[0][0] = (gamma_ext * N - c_gp[0][0]) * invN; c_sig[0][1] = 0.0;
    for (int i = 1; i < Nk; ++i) { c_sig[i][0] = G_eq[i] * c_gp[i][0] * invN; c_sig[i][1] = G_eq[i] * c_gp[i][1] * invN; }
    fftw_execute(pinv);

    if (qs_async) {
        // EXACT model-matched asynchronous QS (Gillespie intra-avalanche dynamics with rate (sig - sig_th)^eta!)
        // When no site is unstable, load minimally by x_min = min_i (sig_th_i - sig_i) + 1e-9,
        // then during the avalanche pick the next unstable site to yield with probability proportional to (sig_i - sig_th_i)^eta!
        // Notice: at eta=0 this picks uniformly among unstable sites (exact dt->0 limit of asynchronous Lin dynamics!);
        // at eta>0 it weights by (sig_i - sig_th_i)^eta (exact dt->0, gdot->0 limit of Lin dynamics at that eta!).
        double strain_acc = 0.0, sum_sig_w = 0.0, sum_time = 0.0, sum_xmin = 0.0;
        long long n_aval = 0;
        std::vector<double> blk_sig;
        double cur_num = 0.0, cur_den = 0.0;
        bool measuring = false;
        std::vector<int> unstable;
        std::vector<double> weights;
        unstable.reserve(1024); weights.reserve(1024);

        while (strain_acc < strain_eq + strain_meas) {
            if (!measuring && strain_acc >= strain_eq) measuring = true;
            int w_idx = 0;
            double x_min = sig_th[0] - r_sig[0];
            for (int i = 1; i < N; ++i) {
                double xi = sig_th[i] - r_sig[i];
                if (xi < x_min) { x_min = xi; w_idx = i; }
            }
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
            // Gillespie intra-avalanche sequence (exact gdot->0, dt->0 asynchronous limit!)
            int first_idx = w_idx;
            while (true) {
                int chosen = -1;
                if (first_idx >= 0) {
                    chosen = first_idx;
                    first_idx = -1;
                } else {
                    unstable.clear(); weights.clear();
                    double wsum = 0.0;
                    for (int i = 0; i < N; ++i) {
                        double ex = r_sig[i] - sig_th[i];
                        if (ex > 0.0) {
                            double w = (eta == 0.0) ? 1.0 : std::pow(ex, eta);
                            unstable.push_back(i);
                            weights.push_back(w);
                            wsum += w;
                        }
                    }
                    if (unstable.empty()) break;
                    if (unstable.size() == 1) {
                        chosen = unstable[0];
                    } else {
                        double u = rng.uniform() * wsum;
                        double acc = 0.0;
                        chosen = unstable.back();
                        for (size_t k = 0; k < unstable.size(); ++k) {
                            acc += weights[k];
                            if (u <= acc) { chosen = unstable[k]; break; }
                        }
                    }
                }
                double drop = r_sig[chosen] / g0;
                if (drop < 0.05) drop = 0.05;
                r_gp[chosen] += drop; gp_sum += drop;
                sig_th[chosen] = 0.5 + rng.uniform();
                add_eshelby_3d(chosen, drop);
            }
        }
        double s_mean = sum_sig_w / sum_time;
        double bm = 0.0, bsq = 0.0;
        for (double b : blk_sig) { bm += b; bsq += b * b; }
        int nb = (int)blk_sig.size();
        double s_err = (nb > 1) ? std::sqrt(std::max(0.0, bsq / nb - (bm / nb) * (bm / nb)) / (nb - 1)) : 0.0;
        printf("QS3D_ASYNC L=%d eta=%.3f g0=%.5f sig_y=%.7f err=%.4e xmin=%.5e n_aval=%lld strain=%.2f\n",
               L, eta, g0, s_mean, s_err, sum_xmin / std::max(1LL, n_aval), n_aval, sum_time);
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
        } else if (kf <= 4) {
            double dsig = gdot * dt;
            for (int i = 0; i < N; ++i) r_sig[i] += dsig;
            for (int idx : fired) {
                double drop = r_sig[idx] / g0;
                if (drop < 0.05) drop = 0.05;
                r_gp[idx] += drop; gp_sum += drop;
                sig_th[idx] = 0.5 + rng.uniform();
                add_eshelby_3d(idx, drop);
            }
        } else {
            for (int idx : fired) {
                double drop = r_sig[idx] / g0;
                if (drop < 0.05) drop = 0.05;
                r_gp[idx] += drop; gp_sum += drop;
                sig_th[idx] = 0.5 + rng.uniform();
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
    printf("EPM3D_DIS L=%d eta=%.3f dt=%.4f gdot=%.4e sigma=%.7f err=%.4e over=%.5e steps=%lld\n",
           L, eta, dt, gdot, s_mean, s_err, o_mean, steps_done);
    fflush(stdout);
    fftw_destroy_plan(pfwd); fftw_destroy_plan(pinv);
    fftw_free(r_gp); fftw_free(r_sig); fftw_free(c_gp); fftw_free(c_sig);
}

// Also exact model-matched asynchronous QS for our original 2D uniform-threshold EPM (epm2d_inst_results.json!)
void run_qs2d_async_orig(int L, double nu2, double eta, double strain_eq, double strain_meas, uint64_t seed) {
    const int N = L * L, Lh = L / 2 + 1, Nk = L * Lh;
    const double invN = 1.0 / (double)N;
    Xoshiro256 rng(seed);
    double *r_gp = (double *)fftw_malloc(sizeof(double) * N);
    double *r_sig = (double *)fftw_malloc(sizeof(double) * N);
    fftw_complex *c_gp = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * Nk);
    fftw_complex *c_sig = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * Nk);
    fftw_plan pfwd = fftw_plan_dft_r2c_2d(L, L, r_gp, c_gp, FFTW_ESTIMATE_FLAG);
    fftw_plan pinv = fftw_plan_dft_c2r_2d(L, L, c_sig, r_sig, FFTW_ESTIMATE_FLAG);

    double alpha_L = (nu2 >= 0.999999) ? 1e30 : (2.0 / (1.0 - nu2));
    double inv_aL = (nu2 >= 0.999999) ? 0.0 : (1.0 / alpha_L);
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
            double q4 = q2 * q2;
            G_eq[idx] = (qx2 - qy2) * (qx2 - qy2) / q4 + inv_aL * (4.0 * qx2 * qy2) / q4 - 1.0;
            g0_sum -= mult * G_eq[idx];
        }
    }
    const double g0 = g0_sum * invN;
    std::vector<double> G_real(N, 0.0);
    c_sig[0][0] = -1.0 * invN; c_sig[0][1] = 0.0;
    for (int i = 1; i < Nk; ++i) { c_sig[i][0] = G_eq[i] * invN; c_sig[i][1] = 0.0; }
    fftw_execute(pinv);
    std::memcpy(G_real.data(), r_sig, sizeof(double) * N);
    auto add_eshelby_real = [&](int idx0, double drop) {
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
    double gp_sum = 0.0;
    for (int i = 0; i < N; ++i) { r_gp[i] = 0.3 * (2.0 * rng.uniform() - 1.0); gp_sum += r_gp[i]; }
    fftw_execute(pfwd);
    double gamma_ext = 0.55;
    c_sig[0][0] = (gamma_ext * N - c_gp[0][0]) * invN; c_sig[0][1] = 0.0;
    for (int i = 1; i < Nk; ++i) { c_sig[i][0] = G_eq[i] * c_gp[i][0] * invN; c_sig[i][1] = G_eq[i] * c_gp[i][1] * invN; }
    fftw_execute(pinv);

    double strain_acc = 0.0, sum_sig_w = 0.0, sum_time = 0.0, sum_xmin = 0.0;
    long long n_aval = 0;
    std::vector<double> blk_sig;
    double cur_num = 0.0, cur_den = 0.0;
    bool measuring = false;
    std::vector<int> unstable; std::vector<double> weights;
    unstable.reserve(1024); weights.reserve(1024);
    while (strain_acc < strain_eq + strain_meas) {
        if (!measuring && strain_acc >= strain_eq) measuring = true;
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
            double load = x_min + 1e-10;
            gamma_ext += load; strain_acc += load;
            for (int i = 0; i < N; ++i) r_sig[i] += load;
        }
        int first_idx = w_idx;
        while (true) {
            int chosen = -1;
            if (first_idx >= 0) { chosen = first_idx; first_idx = -1; }
            else {
                unstable.clear(); weights.clear(); double wsum = 0.0;
                for (int i = 0; i < N; ++i) {
                    double ex = r_sig[i] - 1.0;
                    if (ex > 0.0) {
                        double w = (eta == 0.0) ? 1.0 : std::pow(ex, eta);
                        unstable.push_back(i); weights.push_back(w); wsum += w;
                    }
                }
                if (unstable.empty()) break;
                if (unstable.size() == 1) chosen = unstable[0];
                else {
                    double u = rng.uniform() * wsum, acc = 0.0;
                    chosen = unstable.back();
                    for (size_t k = 0; k < unstable.size(); ++k) { acc += weights[k]; if (u <= acc) { chosen = unstable[k]; break; } }
                }
            }
            double drop = (r_sig[chosen] + 0.1 * (2.0 * rng.uniform() - 1.0)) / g0;
            if (drop < 0.05) drop = 0.05;
            r_gp[chosen] += drop; gp_sum += drop;
            add_eshelby_real(chosen, drop);
        }
    }
    double s_mean = sum_sig_w / sum_time;
    double bm = 0.0, bsq = 0.0;
    for (double b : blk_sig) { bm += b; bsq += b * b; }
    int nb = (int)blk_sig.size();
    double s_err = (nb > 1) ? std::sqrt(std::max(0.0, bsq / nb - (bm / nb) * (bm / nb)) / (nb - 1)) : 0.0;
    printf("QS2D_ASYNC L=%d nu2=%.2f eta=%.3f g0=%.5f sig_y=%.7f err=%.4e xmin=%.5e n_aval=%lld strain=%.2f\n",
           L, nu2, eta, g0, s_mean, s_err, sum_xmin / std::max(1LL, n_aval), n_aval, sum_time);
    fflush(stdout);
    fftw_destroy_plan(pfwd); fftw_destroy_plan(pinv);
    fftw_free(r_gp); fftw_free(r_sig); fftw_free(c_gp); fftw_free(c_sig);
}

int main(int argc, char **argv) {
    if (argc < 2) {
        std::cerr << "Commands: contdyn2d, qscont2d, epm3d_dis, qs3d_async, qs2d_async\n";
        return 1;
    }
    std::string cmd = argv[1];
    if (cmd == "contdyn2d" || cmd == "qscont2d") {
        ContParams P;
        P.L = std::atoi(argv[2]); P.prop_mode = std::atoi(argv[3]); P.smooth = std::atoi(argv[4]);
        P.nu2 = std::atof(argv[5]); P.D_T = std::atof(argv[6]); P.tau_V = std::atof(argv[7]);
        P.c_T = std::atof(argv[8]); P.Gamma = std::atof(argv[9]);
        P.gdot = std::atof(argv[10]); P.dt = std::atof(argv[11]);
        P.strain_eq = std::atof(argv[12]); P.strain_meas = std::atof(argv[13]);
        P.seed = std::strtoull(argv[14], nullptr, 10);
        run_cont_dyn_2d(P, cmd == "qscont2d");
    } else if (cmd == "epm3d_dis") {
        run_epm3d_dis(std::atoi(argv[2]), std::atof(argv[3]), std::atof(argv[4]), std::atof(argv[5]),
                      std::atof(argv[6]), std::atof(argv[7]), std::strtoull(argv[8], nullptr, 10), false);
    } else if (cmd == "qs3d_async") {
        run_epm3d_dis(std::atoi(argv[2]), std::atof(argv[3]), 0.0, 0.05,
                      std::atof(argv[4]), std::atof(argv[5]), std::strtoull(argv[6], nullptr, 10), true);
    } else if (cmd == "qs2d_async") {
        run_qs2d_async_orig(std::atoi(argv[2]), std::atof(argv[3]), std::atof(argv[4]),
                            std::atof(argv[5]), std::atof(argv[6]), std::strtoull(argv[7], nullptr, 10));
    }
    return 0;
}
