// epm_dynamic.cpp
// High-precision 2D Elastoplastic Model with exact finite-time continuum elastic propagators:
//   - inst : Instantaneous Eshelby propagator (D_T = infinity)
//   - kv   : Massless Kelvin-Voigt overdamped propagator (q-independent tau_KV = eta/mu)
//   - diff : Compressible overdamped diffusive Navier-Cauchy propagator (Gamma du/dt = div sigma^el)
//   - ball : Critically-damped ballistic elastic wave propagator (finite c_T, c_L; zeta = 1)
// Combined with uniform (eta = 0) or saddle-node progressive (eta = 0.5) local yielding kinetics,
// in both quasistatic (qs) and finite-strain-rate (fsr) shear protocols.
//
// Key algorithmic properties:
//   1. Fused single-c2r Fourier update keeping sigma_eq in Fourier space (1 r2c + 1 c2r per active step).
//   2. Exact Lipschitz-bounded exponential free-relaxation jump when n_active == 0 and no site is
//      over threshold, mathematically guaranteeing zero missed threshold crossings.
//   3. Exact Gillespie KMC jump once lag L1 bound decays below tolerance with >=1 unstable site.
//
// Compile:
//   g++ -O3 -std=c++20 -march=native epm_dynamic.cpp /lib/x86_64-linux-gnu/libfftw3.so.3 -lm -o epm_dynamic

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <string>
#include <vector>

extern "C" {
typedef double fftw_complex[2];
typedef struct fftw_plan_s* fftw_plan;
void* fftw_malloc(size_t n);
void fftw_free(void* p);
fftw_plan fftw_plan_dft_r2c_2d(int n0, int n1, double* in, fftw_complex* out, unsigned flags);
fftw_plan fftw_plan_dft_c2r_2d(int n0, int n1, fftw_complex* in, double* out, unsigned flags);
void fftw_execute(const fftw_plan p);
void fftw_destroy_plan(fftw_plan p);
}
static constexpr unsigned FFTW_MEASURE_FLAG = 0U;

struct Config {
    std::string mode = "qs";        // qs, fsr, impulse
    std::string prop = "diff";      // inst, kv, diff, ball
    int L = 64;
    double nu2 = 0.70;              // 2D Poisson ratio (0.70 = Puosi 2014 2D LJ glass; 1.0 = incompressible)
    double DT = 4.0;                // Transverse elastic diffusivity (for diff)
    double tau_kv = 1.0;            // Kelvin-Voigt relaxation time (for kv)
    double cT = 2.0;                // Transverse wave speed (for ball)
    double dt = 0.1;                // Base time step
    double tau_on = 1.0;            // Activation time scale
    double tau_off = 1.0;           // Plastic healing time scale
    double tau_p = 1.0;             // Local plastic relaxation time scale
    double eta = 0.0;               // Progressive rate exponent: lambda = (1/tau_on) * (sigma - sigma_Y)^eta
    int disorder = 0;               // 0: uniform sigma_Y=1.0; 1: Uniform[0.5, 1.5] redrawn on heal
    double kappa = 1.0;             // q=0 mode coupling (-G(0) = kappa)
    // QS parameters
    double warm_strain = 12.0;
    int n_aval = 10000;
    int measure_corr = 0;
    int max_corr_dt = 64;
    double corr_dt_bin = 1.0;
    // FSR parameters
    double gdot = 1e-3;
    double fsr_warm_strain = 10.0;
    double fsr_meas_strain = 30.0;
    double spec_dt = 0.5;
    // General
    uint64_t seed = 12345;
    std::string out_prefix = "out";
};

struct Rng {
    uint64_t s[4];
    static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    explicit Rng(uint64_t seed) {
        uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < 4; ++i) {
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
            z += 0x9e3779b97f4a7c15ULL;
        }
    }
    inline uint64_t next_u64() {
        const uint64_t res = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return res;
    }
    inline double uniform() {
        return (next_u64() >> 11) * (1.0 / 9007199254740992.0);
    }
    inline double exp_unit() {
        double u = uniform();
        if (u < 1e-300) u = 1e-300;
        return -std::log(u);
    }
};

static inline double phi1(double x) {
    if (x < 1e-6) return 1.0 - 0.5 * x + (1.0 / 6.0) * x * x - (1.0 / 24.0) * x * x * x;
    if (x > 50.0) return 1.0 / x;
    return -std::expm1(-x) / x;
}

static inline double psi_h_crit(double x) {
    if (x < 1e-4) {
        double x2 = x * x;
        return 1.0 - (1.0 / 6.0) * x2 + (1.0 / 12.0) * x2 * x - (1.0 / 40.0) * x2 * x2;
    }
    if (x > 50.0) return 2.0 / x;
    return (2.0 - (2.0 + x) * std::exp(-x)) / x;
}

struct EPM {
    Config cfg;
    int L, N, Nyq, Nk;
    double invN;
    Rng rng;

    std::vector<double> sigma;      // current total shear stress sigma_i(t)
    std::vector<double> sigma_eq;   // equilibrium Eshelby stress (synced lazily when seq_dirty)
    std::vector<double> sigma_y;    // local yield thresholds
    std::vector<uint8_t> active;    // n_i in {0, 1}
    bool seq_dirty = false;

    double* r_buf = nullptr;
    fftw_complex* c_buf = nullptr;
    fftw_plan plan_r2c = nullptr;
    fftw_plan plan_c2r = nullptr;

    std::vector<double> Geq_k;
    std::vector<double> WT_k, WL_k;
    std::vector<double> omT_k, omL_k;
    std::vector<double> mult_k;

    // Equilibrium stress & lag modes in Fourier space (all scaled by 1/N for c2r)
    std::vector<double> seq_re, seq_im;
    std::vector<double> hT_re, hT_im, hL_re, hL_im;
    std::vector<double> vT_re, vT_im, vL_re, vL_im;

    // Permanently cached propagators for base cfg.dt
    std::vector<double> eT_dt, eL_dt, pT_dt, pL_dt;
    std::vector<double> bh11_T, bh12_T, bh21_T, bh22_T, bfh_T, bfv_T;
    std::vector<double> bh11_L, bh12_L, bh21_L, bh22_L, bfh_L, bfv_L;

    bool is_inst = false;
    bool is_ball = false;
    bool is_incomp = false;

    EPM(const Config& c) : cfg(c), L(c.L), N(c.L * c.L), Nyq(c.L / 2 + 1), Nk(c.L * (c.L / 2 + 1)),
                           invN(1.0 / double(c.L * c.L)), rng(c.seed) {
        is_inst = (cfg.prop == "inst");
        is_ball = (cfg.prop == "ball");
        is_incomp = (cfg.nu2 >= 1.0 - 1e-12);

        sigma.assign(N, 0.0);
        sigma_eq.assign(N, 0.0);
        sigma_y.assign(N, 1.0);
        active.assign(N, 0);

        r_buf = static_cast<double*>(fftw_malloc(sizeof(double) * N));
        c_buf = static_cast<fftw_complex*>(fftw_malloc(sizeof(fftw_complex) * Nk));
        plan_r2c = fftw_plan_dft_r2c_2d(L, L, r_buf, c_buf, FFTW_MEASURE_FLAG);
        plan_c2r = fftw_plan_dft_c2r_2d(L, L, c_buf, r_buf, FFTW_MEASURE_FLAG);

        Geq_k.assign(Nk, 0.0);
        WT_k.assign(Nk, 0.0);
        WL_k.assign(Nk, 0.0);
        omT_k.assign(Nk, 0.0);
        omL_k.assign(Nk, 0.0);
        mult_k.assign(Nk, 1.0);

        seq_re.assign(Nk, 0.0); seq_im.assign(Nk, 0.0);
        hT_re.assign(Nk, 0.0); hT_im.assign(Nk, 0.0);
        hL_re.assign(Nk, 0.0); hL_im.assign(Nk, 0.0);
        if (is_ball) {
            vT_re.assign(Nk, 0.0); vT_im.assign(Nk, 0.0);
            vL_re.assign(Nk, 0.0); vL_im.assign(Nk, 0.0);
        }

        double ratio_T_to_L = is_incomp ? 0.0 : 0.5 * (1.0 - cfg.nu2);
        double alpha_nu = is_incomp ? 1.0 : 0.5 * (1.0 + cfg.nu2);
        double DL = is_incomp ? 0.0 : cfg.DT / ratio_T_to_L;
        double cL = is_incomp ? 0.0 : cfg.cT / std::sqrt(ratio_T_to_L);

        const double two_pi_over_L = 2.0 * M_PI / double(L);
        for (int ix = 0; ix < L; ++ix) {
            double qx2 = 2.0 - 2.0 * std::cos(two_pi_over_L * ix);
            for (int iy = 0; iy < Nyq; ++iy) {
                double qy2 = 2.0 - 2.0 * std::cos(two_pi_over_L * iy);
                int idx = ix * Nyq + iy;
                mult_k[idx] = (iy == 0 || (L % 2 == 0 && iy == L / 2)) ? 1.0 : 2.0;
                if (ix == 0 && iy == 0) {
                    Geq_k[idx] = -cfg.kappa * invN;
                } else {
                    double q2 = qx2 + qy2;
                    double q4 = q2 * q2;
                    double wt = ((qx2 - qy2) * (qx2 - qy2)) / q4;
                    double wl = ratio_T_to_L * (4.0 * qx2 * qy2) / q4;
                    double geq = -alpha_nu * (4.0 * qx2 * qy2) / q4;
                    Geq_k[idx] = geq * invN;
                    WT_k[idx] = wt * invN;
                    WL_k[idx] = wl * invN;
                    if (cfg.prop == "diff") {
                        omT_k[idx] = cfg.DT * q2;
                        omL_k[idx] = is_incomp ? 0.0 : DL * q2;
                    } else if (cfg.prop == "kv") {
                        omT_k[idx] = 1.0 / cfg.tau_kv;
                        omL_k[idx] = is_incomp ? 0.0 : (1.0 / (cfg.tau_kv * ratio_T_to_L));
                    } else if (cfg.prop == "ball") {
                        double q = std::sqrt(q2);
                        omT_k[idx] = cfg.cT * q;
                        omL_k[idx] = is_incomp ? 0.0 : cL * q;
                    }
                }
            }
        }
        precompute_base_dt();
        init_state();
    }

    ~EPM() {
        if (plan_r2c) fftw_destroy_plan(plan_r2c);
        if (plan_c2r) fftw_destroy_plan(plan_c2r);
        if (r_buf) fftw_free(r_buf);
        if (c_buf) fftw_free(c_buf);
    }

    inline double draw_threshold() {
        if (cfg.disorder == 0) return 1.0;
        return 0.5 + rng.uniform();
    }

    void sync_sigma_eq_from_fourier() {
        if (!seq_dirty) return;
        for (int k = 0; k < Nk; ++k) {
            c_buf[k][0] = seq_re[k];
            c_buf[k][1] = seq_im[k];
        }
        fftw_execute(plan_c2r);
        std::memcpy(sigma_eq.data(), r_buf, sizeof(double) * N);
        seq_dirty = false;
    }

    void push_sigma_eq_to_fourier() {
        std::memcpy(r_buf, sigma_eq.data(), sizeof(double) * N);
        fftw_execute(plan_r2c);
        for (int k = 0; k < Nk; ++k) {
            seq_re[k] = c_buf[k][0] * invN;
            seq_im[k] = c_buf[k][1] * invN;
        }
        seq_dirty = false;
    }

    void shift_uniform_stress(double ds) {
        seq_re[0] += ds;
        for (int i = 0; i < N; ++i) sigma[i] += ds;
        if (!seq_dirty) {
            for (int i = 0; i < N; ++i) sigma_eq[i] += ds;
        }
    }

    void init_state() {
        double mean = 0.0;
        for (int i = 0; i < N; ++i) {
            sigma_y[i] = draw_threshold();
            sigma_eq[i] = (rng.uniform() - 0.5) * 0.5;
            mean += sigma_eq[i];
            active[i] = 0;
        }
        mean *= invN;
        for (int i = 0; i < N; ++i) {
            sigma_eq[i] -= mean;
            sigma[i] = sigma_eq[i];
        }
        push_sigma_eq_to_fourier();
        clear_lag();
    }

    void clear_lag() {
        std::fill(hT_re.begin(), hT_re.end(), 0.0);
        std::fill(hT_im.begin(), hT_im.end(), 0.0);
        std::fill(hL_re.begin(), hL_re.end(), 0.0);
        std::fill(hL_im.begin(), hL_im.end(), 0.0);
        if (is_ball) {
            std::fill(vT_re.begin(), vT_re.end(), 0.0);
            std::fill(vT_im.begin(), vT_im.end(), 0.0);
            std::fill(vL_re.begin(), vL_re.end(), 0.0);
            std::fill(vL_im.begin(), vL_im.end(), 0.0);
        }
        sync_sigma_eq_from_fourier();
        sigma = sigma_eq;
    }

    void precompute_base_dt() {
        double dt_val = cfg.dt;
        if (is_inst) return;
        if (!is_ball) {
            eT_dt.resize(Nk); eL_dt.resize(Nk);
            pT_dt.resize(Nk); pL_dt.resize(Nk);
            for (int k = 0; k < Nk; ++k) {
                double xT = omT_k[k] * dt_val;
                eT_dt[k] = std::exp(-xT);
                pT_dt[k] = WT_k[k] * phi1(xT);
                if (!is_incomp) {
                    double xL = omL_k[k] * dt_val;
                    eL_dt[k] = std::exp(-xL);
                    pL_dt[k] = WL_k[k] * phi1(xL);
                } else {
                    eL_dt[k] = 0.0; pL_dt[k] = 0.0;
                }
            }
        } else {
            bh11_T.resize(Nk); bh12_T.resize(Nk); bh21_T.resize(Nk); bh22_T.resize(Nk);
            bfh_T.resize(Nk);  bfv_T.resize(Nk);
            bh11_L.resize(Nk); bh12_L.resize(Nk); bh21_L.resize(Nk); bh22_L.resize(Nk);
            bfh_L.resize(Nk);  bfv_L.resize(Nk);
            for (int k = 0; k < Nk; ++k) {
                double wT = omT_k[k], xT = wT * dt_val, eT = std::exp(-xT);
                bh11_T[k] = eT * (1.0 + xT);
                bh12_T[k] = eT * dt_val;
                bh21_T[k] = -eT * wT * wT * dt_val;
                bh22_T[k] = eT * (1.0 - xT);
                bfh_T[k]  = WT_k[k] * psi_h_crit(xT);
                bfv_T[k]  = (dt_val > 0.0) ? (WT_k[k] * (1.0 - eT * (1.0 + xT)) / dt_val) : 0.0;
                if (!is_incomp) {
                    double wL = omL_k[k], xL = wL * dt_val, eL = std::exp(-xL);
                    bh11_L[k] = eL * (1.0 + xL);
                    bh12_L[k] = eL * dt_val;
                    bh21_L[k] = -eL * wL * wL * dt_val;
                    bh22_L[k] = eL * (1.0 - xL);
                    bfh_L[k]  = WL_k[k] * psi_h_crit(xL);
                    bfv_L[k]  = (dt_val > 0.0) ? (WL_k[k] * (1.0 - eL * (1.0 + xL)) / dt_val) : 0.0;
                } else {
                    bh11_L[k] = bh12_L[k] = bh21_L[k] = bh22_L[k] = bfh_L[k] = bfv_L[k] = 0.0;
                }
            }
        }
    }

    // Returns (H1_bound, dH1_dt_bound):
    //   |h(r, t')| <= H1_bound  and  |dh(r, t')/dt'| <= dH1_dt_bound  for ALL r and ALL t' >= t!
    std::pair<double, double> lag_bounds() const {
        if (is_inst) return {0.0, 0.0};
        double h1 = 0.0, dh1 = 0.0;
        if (!is_ball) {
            for (int k = 1; k < Nk; ++k) {
                double mT = std::hypot(hT_re[k], hT_im[k]);
                double mk = mult_k[k];
                h1  += mk * mT;
                dh1 += mk * omT_k[k] * mT;
                if (!is_incomp) {
                    double mL = std::hypot(hL_re[k], hL_im[k]);
                    h1  += mk * mL;
                    dh1 += mk * omL_k[k] * mL;
                }
            }
        } else {
            for (int k = 1; k < Nk; ++k) {
                double wT = omT_k[k];
                double ahT = std::hypot(hT_re[k], hT_im[k]);
                double avT = std::hypot(vT_re[k], vT_im[k]);
                double mk = mult_k[k];
                h1  += mk * (ahT + (wT > 0 ? avT / wT : 0.0));
                dh1 += mk * (wT * ahT + avT);
                if (!is_incomp) {
                    double wL = omL_k[k];
                    double ahL = std::hypot(hL_re[k], hL_im[k]);
                    double avL = std::hypot(vL_re[k], vL_im[k]);
                    h1  += mk * (ahL + (wL > 0 ? avL / wL : 0.0));
                    dh1 += mk * (wL * ahL + avL);
                }
            }
        }
        return {h1, dh1};
    }

    // Exact free-relaxation jump of arbitrary dt_jump (when dgamma == 0, gdot == 0).
    // Does NOT touch cached base-dt tables; performs ONE c2r FFT.
    void free_relax_jump(double dt_jump) {
        if (is_inst) return;
        c_buf[0][0] = seq_re[0];
        c_buf[0][1] = 0.0;
        if (!is_ball) {
            for (int k = 1; k < Nk; ++k) {
                double eT = std::exp(-omT_k[k] * dt_jump);
                hT_re[k] *= eT; hT_im[k] *= eT;
                double re = seq_re[k] + hT_re[k];
                double im = seq_im[k] + hT_im[k];
                if (!is_incomp) {
                    double eL = std::exp(-omL_k[k] * dt_jump);
                    hL_re[k] *= eL; hL_im[k] *= eL;
                    re += hL_re[k];
                    im += hL_im[k];
                }
                c_buf[k][0] = re;
                c_buf[k][1] = im;
            }
        } else {
            for (int k = 1; k < Nk; ++k) {
                double wT = omT_k[k], xT = wT * dt_jump, eT = std::exp(-xT);
                double nhTr = eT * ((1.0 + xT) * hT_re[k] + dt_jump * vT_re[k]);
                double nhTi = eT * ((1.0 + xT) * hT_im[k] + dt_jump * vT_im[k]);
                double nvTr = eT * (-wT * wT * dt_jump * hT_re[k] + (1.0 - xT) * vT_re[k]);
                double nvTi = eT * (-wT * wT * dt_jump * hT_im[k] + (1.0 - xT) * vT_im[k]);
                hT_re[k] = nhTr; hT_im[k] = nhTi; vT_re[k] = nvTr; vT_im[k] = nvTi;
                double re = seq_re[k] + nhTr;
                double im = seq_im[k] + nhTi;
                if (!is_incomp) {
                    double wL = omL_k[k], xL = wL * dt_jump, eL = std::exp(-xL);
                    double nhLr = eL * ((1.0 + xL) * hL_re[k] + dt_jump * vL_re[k]);
                    double nhLi = eL * ((1.0 + xL) * hL_im[k] + dt_jump * vL_im[k]);
                    double nvLr = eL * (-wL * wL * dt_jump * hL_re[k] + (1.0 - xL) * vL_re[k]);
                    double nvLi = eL * (-wL * wL * dt_jump * hL_im[k] + (1.0 - xL) * vL_im[k]);
                    hL_re[k] = nhLr; hL_im[k] = nhLi; vL_re[k] = nvLr; vL_im[k] = nvLi;
                    re += nhLr; im += nhLi;
                }
                c_buf[k][0] = re;
                c_buf[k][1] = im;
            }
        }
        fftw_execute(plan_c2r);
        std::memcpy(sigma.data(), r_buf, sizeof(double) * N);
    }

    // Fused base-dt elastic step with dgamma already in r_buf (ONLY 1 r2c + 1 c2r!).
    void elastic_step_base_dt(double dsigma_ext, bool has_dgamma) {
        if (is_inst) {
            if (has_dgamma) {
                fftw_execute(plan_r2c);
                seq_re[0] += Geq_k[0] * c_buf[0][0] + dsigma_ext;
                c_buf[0][0] = seq_re[0]; c_buf[0][1] = 0.0;
                for (int k = 1; k < Nk; ++k) {
                    seq_re[k] += Geq_k[k] * c_buf[k][0];
                    seq_im[k] += Geq_k[k] * c_buf[k][1];
                    c_buf[k][0] = seq_re[k];
                    c_buf[k][1] = seq_im[k];
                }
                fftw_execute(plan_c2r);
                std::memcpy(sigma.data(), r_buf, sizeof(double) * N);
                sigma_eq = sigma;
                seq_dirty = false;
            } else if (dsigma_ext != 0.0) {
                shift_uniform_stress(dsigma_ext);
            }
            return;
        }

        if (has_dgamma) {
            fftw_execute(plan_r2c);
            seq_re[0] += Geq_k[0] * c_buf[0][0] + dsigma_ext;
            c_buf[0][0] = seq_re[0]; c_buf[0][1] = 0.0;
            seq_dirty = true;
            if (!is_ball) {
                for (int k = 1; k < Nk; ++k) {
                    double dgr = c_buf[k][0], dgi = c_buf[k][1];
                    seq_re[k] += Geq_k[k] * dgr;
                    seq_im[k] += Geq_k[k] * dgi;
                    hT_re[k] = eT_dt[k] * hT_re[k] - pT_dt[k] * dgr;
                    hT_im[k] = eT_dt[k] * hT_im[k] - pT_dt[k] * dgi;
                    double re = seq_re[k] + hT_re[k];
                    double im = seq_im[k] + hT_im[k];
                    if (!is_incomp) {
                        hL_re[k] = eL_dt[k] * hL_re[k] - pL_dt[k] * dgr;
                        hL_im[k] = eL_dt[k] * hL_im[k] - pL_dt[k] * dgi;
                        re += hL_re[k];
                        im += hL_im[k];
                    }
                    c_buf[k][0] = re;
                    c_buf[k][1] = im;
                }
            } else {
                for (int k = 1; k < Nk; ++k) {
                    double dgr = c_buf[k][0], dgi = c_buf[k][1];
                    seq_re[k] += Geq_k[k] * dgr;
                    seq_im[k] += Geq_k[k] * dgi;
                    double nhTr = bh11_T[k] * hT_re[k] + bh12_T[k] * vT_re[k] - bfh_T[k] * dgr;
                    double nhTi = bh11_T[k] * hT_im[k] + bh12_T[k] * vT_im[k] - bfh_T[k] * dgi;
                    double nvTr = bh21_T[k] * hT_re[k] + bh22_T[k] * vT_re[k] + bfv_T[k] * dgr;
                    double nvTi = bh21_T[k] * hT_im[k] + bh22_T[k] * vT_im[k] + bfv_T[k] * dgi;
                    hT_re[k] = nhTr; hT_im[k] = nhTi; vT_re[k] = nvTr; vT_im[k] = nvTi;
                    double re = seq_re[k] + nhTr;
                    double im = seq_im[k] + nhTi;
                    if (!is_incomp) {
                        double nhLr = bh11_L[k] * hL_re[k] + bh12_L[k] * vL_re[k] - bfh_L[k] * dgr;
                        double nhLi = bh11_L[k] * hL_im[k] + bh12_L[k] * vL_im[k] - bfh_L[k] * dgi;
                        double nvLr = bh21_L[k] * hL_re[k] + bh22_L[k] * vL_re[k] + bfv_L[k] * dgr;
                        double nvLi = bh21_L[k] * hL_im[k] + bh22_L[k] * vL_im[k] + bfv_L[k] * dgi;
                        hL_re[k] = nhLr; hL_im[k] = nhLi; vL_re[k] = nvLr; vL_im[k] = nvLi;
                        re += nhLr; im += nhLi;
                    }
                    c_buf[k][0] = re;
                    c_buf[k][1] = im;
                }
            }
            fftw_execute(plan_c2r);
            std::memcpy(sigma.data(), r_buf, sizeof(double) * N);
        } else {
            seq_re[0] += dsigma_ext;
            if (dsigma_ext != 0.0) seq_dirty = true;
            c_buf[0][0] = seq_re[0]; c_buf[0][1] = 0.0;
            if (!is_ball) {
                for (int k = 1; k < Nk; ++k) {
                    hT_re[k] *= eT_dt[k]; hT_im[k] *= eT_dt[k];
                    double re = seq_re[k] + hT_re[k];
                    double im = seq_im[k] + hT_im[k];
                    if (!is_incomp) {
                        hL_re[k] *= eL_dt[k]; hL_im[k] *= eL_dt[k];
                        re += hL_re[k]; im += hL_im[k];
                    }
                    c_buf[k][0] = re; c_buf[k][1] = im;
                }
            } else {
                for (int k = 1; k < Nk; ++k) {
                    double nhTr = bh11_T[k] * hT_re[k] + bh12_T[k] * vT_re[k];
                    double nhTi = bh11_T[k] * hT_im[k] + bh12_T[k] * vT_im[k];
                    double nvTr = bh21_T[k] * hT_re[k] + bh22_T[k] * vT_re[k];
                    double nvTi = bh21_T[k] * hT_im[k] + bh22_T[k] * vT_im[k];
                    hT_re[k] = nhTr; hT_im[k] = nhTi; vT_re[k] = nvTr; vT_im[k] = nvTi;
                    double re = seq_re[k] + nhTr;
                    double im = seq_im[k] + nhTi;
                    if (!is_incomp) {
                        double nhLr = bh11_L[k] * hL_re[k] + bh12_L[k] * vL_re[k];
                        double nhLi = bh11_L[k] * hL_im[k] + bh12_L[k] * vL_im[k];
                        double nvLr = bh21_L[k] * hL_re[k] + bh22_L[k] * vL_re[k];
                        double nvLi = bh21_L[k] * hL_im[k] + bh22_L[k] * vL_im[k];
                        hL_re[k] = nhLr; hL_im[k] = nhLi; vL_re[k] = nvLr; vL_im[k] = nvLi;
                        re += nhLr; im += nhLi;
                    }
                    c_buf[k][0] = re; c_buf[k][1] = im;
                }
            }
            fftw_execute(plan_c2r);
            std::memcpy(sigma.data(), r_buf, sizeof(double) * N);
        }
    }

    inline double activation_rate(double excess) const {
        if (excess <= 0.0) return 0.0;
        if (cfg.eta == 0.0) return 1.0 / cfg.tau_on;
        if (cfg.eta == 0.5) return std::sqrt(excess) / cfg.tau_on;
        return std::pow(excess, cfg.eta) / cfg.tau_on;
    }

    struct StepStats {
        int n_active = 0;
        int n_newly_act = 0;
        double sum_dgamma = 0.0;
        double sum_dissip = 0.0;
    };

    StepStats step_base_dt(double gdot_ext, std::vector<int>* newly_activated = nullptr) {
        StepStats st;
        if (newly_activated) newly_activated->clear();

        double inv_taup_dt = cfg.dt / cfg.tau_p;
        bool has_act = false;
        for (int i = 0; i < N; ++i) {
            if (active[i]) {
                double dg = sigma[i] * inv_taup_dt;
                r_buf[i] = dg;
                st.sum_dgamma += dg;
                st.sum_dissip += dg * sigma[i];
                has_act = true;
            } else {
                r_buf[i] = 0.0;
            }
        }

        elastic_step_base_dt(gdot_ext * cfg.dt, has_act);

        double p_off = -std::expm1(-cfg.dt / cfg.tau_off);
        double p_on_unif = -std::expm1(-cfg.dt / cfg.tau_on);
        for (int i = 0; i < N; ++i) {
            if (active[i]) {
                if (rng.uniform() < p_off) {
                    active[i] = 0;
                    if (cfg.disorder) sigma_y[i] = draw_threshold();
                } else {
                    st.n_active++;
                }
            } else {
                double exc = sigma[i] - sigma_y[i];
                if (exc > 0.0) {
                    double p_on = (cfg.eta == 0.0) ? p_on_unif : (-std::expm1(-activation_rate(exc) * cfg.dt));
                    if (rng.uniform() < p_on) {
                        active[i] = 1;
                        st.n_active++;
                        st.n_newly_act++;
                        if (newly_activated) newly_activated->push_back(i);
                    }
                }
            }
        }
        return st;
    }

    // Mode 1: Impulse Green's function verification
    void run_impulse() {
        std::fill(sigma_eq.begin(), sigma_eq.end(), 0.0);
        push_sigma_eq_to_fourier();
        clear_lag();
        // Exact impulse gamma_pl(0,0) = 1 at t=0:
        std::fill(r_buf, r_buf + N, 0.0);
        r_buf[0] = 1.0;
        fftw_execute(plan_r2c);
        seq_re[0] += Geq_k[0] * c_buf[0][0];
        for (int k = 1; k < Nk; ++k) {
            double dgr = c_buf[k][0], dgi = c_buf[k][1];
            seq_re[k] += Geq_k[k] * dgr;
            seq_im[k] += Geq_k[k] * dgi;
            hT_re[k] -= WT_k[k] * dgr;
            hT_im[k] -= WT_k[k] * dgi;
            if (!is_incomp) {
                hL_re[k] -= WL_k[k] * dgr;
                hL_im[k] -= WL_k[k] * dgi;
            }
        }
        seq_dirty = true;
        sync_sigma_eq_from_fourier();
        free_relax_jump(2.0);
        std::cout << std::setprecision(10);
        std::cout << "# Impulse test (optimized): prop=" << cfg.prop << " L=" << L << " nu2=" << cfg.nu2
                  << " DT=" << cfg.DT << " t=2.0\n";
        int pts[][2] = {{0,0}, {2,0}, {4,0}, {8,0}, {16,0}, {32,0}, {64,0}, {4,4}, {8,8}, {16,16}, {32,32}};
        for (auto& pt : pts) {
            if (pt[0] < L && pt[1] < L) {
                int idx = pt[0] * L + pt[1];
                std::cout << pt[0] << " " << pt[1] << " " << sigma[idx] << " " << sigma_eq[idx] << "\n";
            }
        }
    }

    // Mode 2: Quasistatic avalanche simulation
    void run_qs() {
        // Fast finite-rate warmup to reach steady state
        double gdot_warm = 5e-3;
        int warm_steps = std::max(200, int(cfg.warm_strain / (gdot_warm * cfg.dt)));
        for (int s = 0; s < warm_steps; ++s) step_base_dt(gdot_warm);

        auto finish_quiescent = [&](bool record,
                                    double& S_pl, double& T_dur, double& T_act_tot,
                                    int& n_events, int& n_uniq,
                                    double& rg, double& lx, double& ly,
                                    std::vector<double>* prof_acc,
                                    std::vector<std::vector<int>>* bin_sites,
                                    std::vector<int>& visited_mark, int mark_id) {
            double t_cur = 0.0;
            double t_last_act = 0.0;
            S_pl = 0.0;
            T_act_tot = 0.0;
            n_events = 0;
            n_uniq = 0;
            int n_act = 0;
            for (int i = 0; i < N; ++i) if (active[i]) {
                n_act++;
                n_events++;
                if (record) {
                    visited_mark[i] = mark_id;
                    n_uniq++;
                    if (bin_sites && !bin_sites->empty()) (*bin_sites)[0].push_back(i);
                }
            }

            std::vector<double> act_series;
            std::vector<double> time_series;
            std::vector<int> newly;
            newly.reserve(64);

            int max_steps = 20000000;
            int step_cnt = 0;

            while (step_cnt < max_steps) {
                step_cnt++;
                if (n_act > 0) {
                    auto st = step_base_dt(0.0, record ? &newly : nullptr);
                    t_cur += cfg.dt;
                    S_pl += st.sum_dgamma;
                    T_act_tot += cfg.dt;
                    t_last_act = t_cur;
                    n_events += st.n_newly_act;
                    n_act = st.n_active;
                    if (record) {
                        act_series.push_back(st.sum_dissip / cfg.dt);
                        time_series.push_back(t_cur);
                        int b = int(t_cur / cfg.corr_dt_bin);
                        for (int idx : newly) {
                            if (visited_mark[idx] != mark_id) {
                                visited_mark[idx] = mark_id;
                                n_uniq++;
                            }
                            if (bin_sites && b >= 0 && b < int(bin_sites->size())) {
                                (*bin_sites)[b].push_back(idx);
                            }
                        }
                    }
                } else {
                    // n_act == 0: sync sigma_eq once and inspect exact bounds
                    sync_sigma_eq_from_fourier();
                    auto [H1, dH1] = lag_bounds();

                    double min_stab_eq = 1e30, min_unstab_eq = 1e30;
                    double min_margin_now = 1e30, min_unstab_now = 1e30;
                    double rate_sum = 0.0;
                    int n_unstab_now = 0, n_unstab_eq = 0;
                    for (int i = 0; i < N; ++i) {
                        double x_eq = sigma_y[i] - sigma_eq[i];
                        if (x_eq > 0.0) {
                            if (x_eq < min_stab_eq) min_stab_eq = x_eq;
                        } else {
                            n_unstab_eq++;
                            if (-x_eq < min_unstab_eq) min_unstab_eq = -x_eq;
                        }
                        double x_now = sigma_y[i] - sigma[i];
                        if (x_now > 0.0) {
                            if (x_now < min_margin_now) min_margin_now = x_now;
                        } else {
                            n_unstab_now++;
                            double ex = -x_now;
                            if (ex < min_unstab_now) min_unstab_now = ex;
                            rate_sum += activation_rate(ex);
                        }
                    }

                    // Case A: Mathematically proven termination
                    if (n_unstab_eq == 0 && n_unstab_now == 0 && H1 < min_stab_eq) {
                        clear_lag();
                        break;
                    }

                    // Case B: Exact Gillespie KMC jump once lag is negligible and >=1 unstable site exists
                    if (n_unstab_eq > 0 && (is_inst || (H1 < 1e-2 * min_unstab_eq && H1 < 1e-2 * min_stab_eq && H1 < 1e-5))) {
                        clear_lag();
                        double rtot = 0.0;
                        for (int i = 0; i < N; ++i) {
                            double ex = sigma[i] - sigma_y[i];
                            if (ex > 0.0) rtot += activation_rate(ex);
                        }
                        if (rtot <= 0.0) break;
                        double dt_kmc = rng.exp_unit() / rtot;
                        t_cur += dt_kmc;
                        double u = rng.uniform() * rtot;
                        double acc = 0.0;
                        int pick = -1;
                        for (int i = 0; i < N; ++i) {
                            double ex = sigma[i] - sigma_y[i];
                            if (ex > 0.0) {
                                acc += activation_rate(ex);
                                if (acc >= u) { pick = i; break; }
                            }
                        }
                        if (pick < 0) {
                            for (int i = N - 1; i >= 0; --i) if (sigma[i] > sigma_y[i]) { pick = i; break; }
                        }
                        active[pick] = 1;
                        n_act = 1;
                        n_events++;
                        t_last_act = t_cur;
                        if (record) {
                            if (visited_mark[pick] != mark_id) {
                                visited_mark[pick] = mark_id;
                                n_uniq++;
                            }
                            int b = int(t_cur / cfg.corr_dt_bin);
                            if (bin_sites && b >= 0 && b < int(bin_sites->size())) {
                                (*bin_sites)[b].push_back(pick);
                            }
                        }
                        continue;
                    }

                    // Case C: Exact Lipschitz jump when no site is currently over threshold!
                    if (n_unstab_now == 0) {
                        double dt_safe = (dH1 > 1e-30) ? (0.8 * min_margin_now / dH1) : 1e6;
                        if (dt_safe > cfg.dt * 1.05) {
                            double dt_jump = std::min(dt_safe, 1e6);
                            free_relax_jump(dt_jump);
                            t_cur += dt_jump;
                            continue;
                        }
                    } else {
                        // Case D-adaptive: >=1 site is over threshold with small total rate_sum;
                        // take exact midpoint-hazard adaptive free-relaxation step!
                        double dt_rate = 0.05 / std::max(rate_sum, 1e-12);
                        double dt_lip  = (dH1 > 1e-30) ? (0.25 * std::min(min_margin_now, min_unstab_now) / dH1) : 1e6;
                        double dt_ad = std::min({dt_rate, dt_lip, 50.0});
                        if (dt_ad > cfg.dt * 1.2) {
                            // Store old rates for unstable sites (sparse list)
                            std::vector<std::pair<int, double>> old_r;
                            old_r.reserve(n_unstab_now);
                            for (int i = 0; i < N; ++i) {
                                double ex = sigma[i] - sigma_y[i];
                                if (ex > 0.0) old_r.push_back({i, activation_rate(ex)});
                            }
                            free_relax_jump(dt_ad);
                            t_cur += dt_ad;
                            newly.clear();
                            // Evaluate trapezoidal hazard for previously unstable sites (no new sites crossed since dt_ad <= 0.25*min_margin/dH1)
                            for (auto [idx, r_old] : old_r) {
                                double ex_new = sigma[idx] - sigma_y[idx];
                                double r_new = (ex_new > 0.0) ? activation_rate(ex_new) : 0.0;
                                double p_on = -std::expm1(-0.5 * (r_old + r_new) * dt_ad);
                                if (rng.uniform() < p_on) {
                                    active[idx] = 1;
                                    n_act++;
                                    n_events++;
                                    if (record) newly.push_back(idx);
                                }
                            }
                            // Also check if any new site somehow crossed (defensive check)
                            for (int i = 0; i < N; ++i) {
                                if (!active[i]) {
                                    double ex = sigma[i] - sigma_y[i];
                                    if (ex > 0.0) {
                                        // Only if not already in old_r
                                        bool seen = false;
                                        for (auto& pr : old_r) if (pr.first == i) { seen = true; break; }
                                        if (!seen) {
                                            double p_on = -std::expm1(-0.5 * activation_rate(ex) * dt_ad);
                                            if (rng.uniform() < p_on) {
                                                active[i] = 1;
                                                n_act++;
                                                n_events++;
                                                if (record) newly.push_back(i);
                                            }
                                        }
                                    }
                                }
                            }
                            if (n_act > 0) {
                                t_last_act = t_cur;
                                if (record) {
                                    int b = int(t_cur / cfg.corr_dt_bin);
                                    for (int idx : newly) {
                                        if (visited_mark[idx] != mark_id) {
                                            visited_mark[idx] = mark_id;
                                            n_uniq++;
                                        }
                                        if (bin_sites && b >= 0 && b < int(bin_sites->size())) {
                                            (*bin_sites)[b].push_back(idx);
                                        }
                                    }
                                }
                            }
                            continue;
                        }
                    }

                    // Case D: base-dt free-relaxation step
                    auto st = step_base_dt(0.0, record ? &newly : nullptr);
                    t_cur += cfg.dt;
                    n_act = st.n_active;
                    n_events += st.n_newly_act;
                    if (n_act > 0) {
                        t_last_act = t_cur;
                        if (record) {
                            int b = int(t_cur / cfg.corr_dt_bin);
                            for (int idx : newly) {
                                if (visited_mark[idx] != mark_id) {
                                    visited_mark[idx] = mark_id;
                                    n_uniq++;
                                }
                                if (bin_sites && b >= 0 && b < int(bin_sites->size())) {
                                    (*bin_sites)[b].push_back(idx);
                                }
                            }
                        }
                    }
                }
            }

            T_dur = t_last_act;

            rg = 0.0; lx = 0.0; ly = 0.0;
            if (record && n_uniq > 1) {
                double cx = 0, sx = 0, cy = 0, sy = 0;
                const double ang = 2.0 * M_PI / double(L);
                for (int ix = 0; ix < L; ++ix) {
                    double cxi = std::cos(ang * ix), sxi = std::sin(ang * ix);
                    for (int iy = 0; iy < L; ++iy) {
                        if (visited_mark[ix * L + iy] == mark_id) {
                            cx += cxi; sx += sxi;
                            cy += std::cos(ang * iy); sy += std::sin(ang * iy);
                        }
                    }
                }
                double x0 = std::atan2(sx, cx) / ang; if (x0 < 0) x0 += L;
                double y0 = std::atan2(sy, cy) / ang; if (y0 < 0) y0 += L;
                double r2_sum = 0.0;
                double xmin_d = 1e9, xmax_d = -1e9, ymin_d = 1e9, ymax_d = -1e9;
                for (int ix = 0; ix < L; ++ix) {
                    double dx = ix - x0;
                    if (dx > 0.5 * L) dx -= L;
                    if (dx < -0.5 * L) dx += L;
                    for (int iy = 0; iy < L; ++iy) {
                        if (visited_mark[ix * L + iy] == mark_id) {
                            double dy = iy - y0;
                            if (dy > 0.5 * L) dy -= L;
                            if (dy < -0.5 * L) dy += L;
                            r2_sum += dx * dx + dy * dy;
                            if (dx < xmin_d) xmin_d = dx;
                            if (dx > xmax_d) xmax_d = dx;
                            if (dy < ymin_d) ymin_d = dy;
                            if (dy > ymax_d) ymax_d = dy;
                        }
                    }
                }
                rg = std::sqrt(r2_sum / double(n_uniq));
                lx = xmax_d - xmin_d + 1.0;
                ly = ymax_d - ymin_d + 1.0;
            }

            if (record && prof_acc && T_dur > 0.0 && !act_series.empty()) {
                int nb = int(prof_acc->size());
                std::vector<double> loc(nb, 0.0);
                double tot_a = 0.0;
                for (size_t k = 0; k < act_series.size(); ++k) {
                    double u = time_series[k] / T_dur;
                    int b = int(u * nb);
                    if (b >= nb) b = nb - 1;
                    if (b < 0) b = 0;
                    loc[b] += act_series[k];
                    tot_a += act_series[k];
                }
                double norm = (tot_a * cfg.dt) / T_dur;
                if (norm > 0.0) {
                    for (int b = 0; b < nb; ++b) {
                        double avg_bin = (loc[b] * cfg.dt) / (T_dur / nb);
                        (*prof_acc)[b] += avg_bin / norm;
                    }
                }
            }
        };

        std::vector<int> visited_mark(N, 0);
        int mark_id = 0;
        double d1, d2, d3, d4, d5, d6; int i1, i2;
        finish_quiescent(false, d1, d2, d3, i1, i2, d4, d5, d6, nullptr, nullptr, visited_mark, 0);

        int qs_warm = std::max(400, 4 * L);
        for (int a = 0; a < qs_warm; ++a) {
            sync_sigma_eq_from_fourier();
            double xmin = 1e30; int imin = 0;
            for (int i = 0; i < N; ++i) {
                double x = sigma_y[i] - sigma_eq[i];
                if (x < xmin) { xmin = x; imin = i; }
            }
            shift_uniform_stress(xmin);
            active[imin] = 1;
            finish_quiescent(false, d1, d2, d3, i1, i2, d4, d5, d6, nullptr, nullptr, visited_mark, 0);
        }

        std::ofstream fav(cfg.out_prefix + "_aval.tsv");
        fav << std::setprecision(8);
        fav << "id\txmin\tsigma_bar\tS_pl\tT_dur\tT_act\tn_events\tn_uniq\tRg\tlx\tly\n";

        const int PX_BINS = 120;
        const double PX_LO = -6.0, PX_HI = 0.4;
        std::vector<double> px_hist(PX_BINS, 0.0);
        long long px_total = 0;

        const int PROF_BINS = 40;
        double win_lo[4] = {10.0, 40.0, 160.0, 640.0};
        double win_hi[4] = {40.0, 160.0, 640.0, 2560.0};
        std::vector<double> prof[4];
        int prof_cnt[4] = {0, 0, 0, 0};
        for (int w = 0; w < 4; ++w) prof[w].assign(PROF_BINS, 0.0);

        int halfL = L / 2;
        int n_lags = cfg.measure_corr ? cfg.max_corr_dt : 0;
        int x0_trans = std::min(halfL / 2, std::max(8, L / 8));
        std::vector<std::vector<double>> C_axis(n_lags, std::vector<double>(halfL + 1, 0.0));
        std::vector<std::vector<double>> C_axis_t0(n_lags, std::vector<double>(halfL + 1, 0.0));
        std::vector<std::vector<double>> C_trans(n_lags, std::vector<double>(halfL + 1, 0.0));
        std::vector<double> C_pair_tot(n_lags, 0.0);
        std::vector<double> C_pair_t0_tot(n_lags, 0.0);
        std::vector<std::vector<int>> bin_sites(cfg.measure_corr ? (n_lags * 4) : 0);

        int px_stride = std::max(1, cfg.n_aval / 400);

        for (int a = 0; a < cfg.n_aval; ++a) {
            sync_sigma_eq_from_fourier();
            double xmin = 1e30; int imin = 0;
            double sbar = seq_re[0];
            for (int i = 0; i < N; ++i) {
                double x = sigma_y[i] - sigma_eq[i];
                if (x < xmin) { xmin = x; imin = i; }
            }

            if (a % px_stride == 0) {
                for (int i = 0; i < N; ++i) {
                    double x = sigma_y[i] - sigma_eq[i];
                    if (x > 0.0) {
                        double lx10 = std::log10(x);
                        int b = int((lx10 - PX_LO) / (PX_HI - PX_LO) * PX_BINS);
                        if (b >= 0 && b < PX_BINS) px_hist[b] += 1.0;
                        px_total++;
                    }
                }
            }

            shift_uniform_stress(xmin);
            active[imin] = 1;

            mark_id++;
            if (cfg.measure_corr) {
                for (auto& v : bin_sites) v.clear();
            }

            double S_pl, T_dur, T_act, Rg, lx, ly;
            int n_ev, n_un;
            std::vector<double> tmp_prof(PROF_BINS, 0.0);
            finish_quiescent(true, S_pl, T_dur, T_act, n_ev, n_un, Rg, lx, ly,
                             &tmp_prof, cfg.measure_corr ? &bin_sites : nullptr,
                             visited_mark, mark_id);

            fav << a << "\t" << xmin << "\t" << (sbar + xmin) << "\t" << S_pl << "\t"
                << T_dur << "\t" << T_act << "\t" << n_ev << "\t" << n_un << "\t"
                << Rg << "\t" << lx << "\t" << ly << "\n";

            for (int w = 0; w < 4; ++w) {
                if (T_dur >= win_lo[w] && T_dur < win_hi[w]) {
                    for (int b = 0; b < PROF_BINS; ++b) prof[w][b] += tmp_prof[b];
                    prof_cnt[w]++;
                }
            }

            if (cfg.measure_corr && n_ev >= 2) {
                int max_b = int(bin_sites.size());
                int last_b = 0;
                for (int b = 0; b < max_b; ++b) if (!bin_sites[b].empty()) last_b = b;

                if (!bin_sites[0].empty()) {
                    for (int lag = 1; lag < n_lags && lag <= last_b; ++lag) {
                        if (bin_sites[lag].empty()) continue;
                        const auto& v0 = bin_sites[0];
                        const auto& v1 = bin_sites[lag];
                        C_pair_t0_tot[lag] += double(v0.size()) * double(v1.size());
                        for (int i0 : v0) {
                            int x0 = i0 / L, y0 = i0 % L;
                            for (int i1 : v1) {
                                int dx = std::abs(i1 / L - x0); if (dx > halfL) dx = L - dx;
                                int dy = std::abs(i1 % L - y0); if (dy > halfL) dy = L - dy;
                                if (dy == 0) C_axis_t0[lag][dx] += 1.0;
                                if (dx == 0) C_axis_t0[lag][dy] += 1.0;
                            }
                        }
                    }
                }
                for (int b0 = 0; b0 <= last_b; ++b0) {
                    if (bin_sites[b0].empty()) continue;
                    const auto& v0 = bin_sites[b0];
                    for (int lag = 1; lag < n_lags && b0 + lag <= last_b; ++lag) {
                        if (bin_sites[b0 + lag].empty()) continue;
                        const auto& v1 = bin_sites[b0 + lag];
                        C_pair_tot[lag] += double(v0.size()) * double(v1.size());
                        for (int i0 : v0) {
                            int x0 = i0 / L, y0 = i0 % L;
                            for (int i1 : v1) {
                                int dx = std::abs(i1 / L - x0); if (dx > halfL) dx = L - dx;
                                int dy = std::abs(i1 % L - y0); if (dy > halfL) dy = L - dy;
                                if (dy == 0) C_axis[lag][dx] += 1.0;
                                if (dx == 0) C_axis[lag][dy] += 1.0;
                                if (dx == x0_trans) C_trans[lag][dy] += 1.0;
                                if (dy == x0_trans) C_trans[lag][dx] += 1.0;
                            }
                        }
                    }
                }
            }
        }
        fav.close();

        std::ofstream fpx(cfg.out_prefix + "_px.tsv");
        fpx << "x_mid\tP_x\tcount\n";
        double dlog = (PX_HI - PX_LO) / PX_BINS;
        for (int b = 0; b < PX_BINS; ++b) {
            double xlo = std::pow(10.0, PX_LO + b * dlog);
            double xhi = std::pow(10.0, PX_LO + (b + 1) * dlog);
            double xmid = std::sqrt(xlo * xhi);
            double pdf = (px_total > 0) ? (px_hist[b] / (double(px_total) * (xhi - xlo))) : 0.0;
            fpx << xmid << "\t" << pdf << "\t" << px_hist[b] << "\n";
        }
        fpx.close();

        std::ofstream fpr(cfg.out_prefix + "_prof.tsv");
        fpr << "u";
        for (int w = 0; w < 4; ++w) fpr << "\tw" << w << "_n" << prof_cnt[w];
        fpr << "\n";
        for (int b = 0; b < PROF_BINS; ++b) {
            fpr << (b + 0.5) / PROF_BINS;
            for (int w = 0; w < 4; ++w) {
                double val = (prof_cnt[w] > 0) ? (prof[w][b] / prof_cnt[w]) : 0.0;
                fpr << "\t" << val;
            }
            fpr << "\n";
        }
        fpr.close();

        if (cfg.measure_corr) {
            std::ofstream fc(cfg.out_prefix + "_corr.tsv");
            fc << "# x0_trans=" << x0_trans << " corr_dt_bin=" << cfg.corr_dt_bin << " L=" << L << "\n";
            fc << "lag\tdt\tdist\tC_axis\tC_axis_t0\tC_trans\n";
            for (int lag = 1; lag < n_lags; ++lag) {
                double bg_all = C_pair_tot[lag] * invN;
                double bg_t0  = C_pair_t0_tot[lag] * invN;
                if (C_pair_tot[lag] <= 0.0) continue;
                for (int r = 0; r <= halfL; ++r) {
                    double mult_ax = (r == 0 || r == halfL) ? 2.0 : 4.0;
                    double mult_tr = (r == 0 || r == halfL) ? 4.0 : 8.0;
                    double c_ax = (C_axis[lag][r] / mult_ax) - bg_all;
                    double c_t0 = (C_pair_t0_tot[lag] > 0.0) ? ((C_axis_t0[lag][r] / mult_ax) - bg_t0) : 0.0;
                    double c_tr = (C_trans[lag][r] / mult_tr) - bg_all;
                    fc << lag << "\t" << (lag * cfg.corr_dt_bin) << "\t" << r << "\t"
                       << c_ax << "\t" << c_t0 << "\t" << c_tr << "\n";
                }
            }
            fc.close();
        }
    }

    // Mode 3: Finite-strain-rate (FSR) steady shear
    void run_fsr() {
        int warm_steps = int(std::ceil(cfg.fsr_warm_strain / (cfg.gdot * cfg.dt)));
        int meas_steps = int(std::ceil(cfg.fsr_meas_strain / (cfg.gdot * cfg.dt)));
        // Always pre-shear by 20 strain at fast rate to completely erase initial condition before target-rate warmup
        double gfast = std::max(cfg.gdot, 5e-3);
        int fast_steps = int(std::ceil(20.0 / (gfast * cfg.dt)));
        for (int s = 0; s < fast_steps; ++s) step_base_dt(gfast);
        for (int s = 0; s < warm_steps; ++s) step_base_dt(cfg.gdot);

        const int NBLOCKS = 20;
        int blk_len = std::max(1, meas_steps / NBLOCKS);
        int spec_stride = std::max(1, int(std::round(cfg.spec_dt / cfg.dt)));

        double sum_sig = 0.0, sum_sig2 = 0.0;
        double sum_act = 0.0, sum_act2 = 0.0;
        double sum_gpl = 0.0;
        double act_min = 1e30, act_max = 0.0;
        std::vector<double> blk_sig(NBLOCKS, 0.0);
        std::vector<int> blk_cnt(NBLOCKS, 0);

        std::ofstream fts(cfg.out_prefix + "_ts.tsv");
        fts << std::setprecision(7);
        fts << "t\tsigma\tA_dissip\tdgamma_pl_rate\tn_act\n";

        double acc_dissip = 0.0, acc_gpl = 0.0, acc_sig = 0.0;
        int acc_cnt = 0;

        for (int s = 0; s < meas_steps; ++s) {
            auto st = step_base_dt(cfg.gdot);
            double sbar = seq_re[0]; // Exact spatial mean of sigma(r) in O(1)!

            double A = st.sum_dissip / cfg.dt;
            double gpl_rate = (st.sum_dgamma * invN) / cfg.dt;

            sum_sig += sbar;
            sum_sig2 += sbar * sbar;
            sum_act += A;
            sum_act2 += A * A;
            sum_gpl += gpl_rate;
            if (A < act_min) act_min = A;
            if (A > act_max) act_max = A;

            int b = std::min(NBLOCKS - 1, s / blk_len);
            blk_sig[b] += sbar;
            blk_cnt[b]++;

            acc_dissip += A;
            acc_gpl += gpl_rate;
            acc_sig += sbar;
            acc_cnt++;
            if (acc_cnt >= spec_stride) {
                fts << ((s + 1) * cfg.dt) << "\t" << (acc_sig / acc_cnt) << "\t"
                    << (acc_dissip / acc_cnt) << "\t" << (acc_gpl / acc_cnt) << "\t"
                    << st.n_active << "\n";
                acc_dissip = acc_gpl = acc_sig = 0.0;
                acc_cnt = 0;
            }
        }
        fts.close();

        double mean_sig = sum_sig / meas_steps;
        double var_sig = std::max(0.0, sum_sig2 / meas_steps - mean_sig * mean_sig);
        double mean_act = sum_act / meas_steps;
        double rms_act = std::sqrt(sum_act2 / meas_steps);
        double mean_gpl = sum_gpl / meas_steps;

        double bmean = 0.0; int bvalid = 0;
        for (int b = 0; b < NBLOCKS; ++b) if (blk_cnt[b] > 0) { blk_sig[b] /= blk_cnt[b]; bmean += blk_sig[b]; bvalid++; }
        bmean /= std::max(1, bvalid);
        double bvar = 0.0;
        for (int b = 0; b < NBLOCKS; ++b) if (blk_cnt[b] > 0) bvar += (blk_sig[b] - bmean) * (blk_sig[b] - bmean);
        double se_sig = (bvalid > 1) ? std::sqrt(bvar / (bvalid * (bvalid - 1))) : 0.0;

        std::ofstream fsum(cfg.out_prefix + "_fsr.tsv");
        fsum << std::setprecision(10);
        fsum << "prop\tL\teta\tnu2\tDT\ttau_kv\tcT\tdt\tgdot\tmean_sig\tse_sig\tstd_sig\tmean_gpl\tmean_act\trms_act\tR_K\n";
        fsum << cfg.prop << "\t" << L << "\t" << cfg.eta << "\t" << cfg.nu2 << "\t"
             << cfg.DT << "\t" << cfg.tau_kv << "\t" << cfg.cT << "\t" << cfg.dt << "\t"
             << cfg.gdot << "\t" << mean_sig << "\t" << se_sig << "\t" << std::sqrt(var_sig) << "\t"
             << mean_gpl << "\t" << mean_act << "\t" << rms_act << "\t"
             << (act_max > 0 ? act_min / act_max : 0.0) << "\n";
        fsum.close();
    }
};

static void parse_args(int argc, char** argv, Config& c) {
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next_val = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << a << "\n"; std::exit(1); }
            return argv[++i];
        };
        if (a == "--mode") c.mode = next_val();
        else if (a == "--prop") c.prop = next_val();
        else if (a == "--L") c.L = std::stoi(next_val());
        else if (a == "--nu2") c.nu2 = std::stod(next_val());
        else if (a == "--DT") c.DT = std::stod(next_val());
        else if (a == "--tau_kv") c.tau_kv = std::stod(next_val());
        else if (a == "--cT") c.cT = std::stod(next_val());
        else if (a == "--dt") c.dt = std::stod(next_val());
        else if (a == "--tau_on") c.tau_on = std::stod(next_val());
        else if (a == "--tau_off") c.tau_off = std::stod(next_val());
        else if (a == "--tau_p") c.tau_p = std::stod(next_val());
        else if (a == "--eta") c.eta = std::stod(next_val());
        else if (a == "--disorder") c.disorder = std::stoi(next_val());
        else if (a == "--kappa") c.kappa = std::stod(next_val());
        else if (a == "--warm_strain") c.warm_strain = std::stod(next_val());
        else if (a == "--n_aval") c.n_aval = std::stoi(next_val());
        else if (a == "--measure_corr") c.measure_corr = std::stoi(next_val());
        else if (a == "--max_corr_dt") c.max_corr_dt = std::stoi(next_val());
        else if (a == "--corr_dt_bin") c.corr_dt_bin = std::stod(next_val());
        else if (a == "--gdot") c.gdot = std::stod(next_val());
        else if (a == "--fsr_warm") c.fsr_warm_strain = std::stod(next_val());
        else if (a == "--fsr_meas") c.fsr_meas_strain = std::stod(next_val());
        else if (a == "--spec_dt") c.spec_dt = std::stod(next_val());
        else if (a == "--seed") c.seed = std::stoull(next_val());
        else if (a == "--out") c.out_prefix = next_val();
        else { std::cerr << "Unknown arg: " << a << "\n"; std::exit(1); }
    }
}

int main(int argc, char** argv) {
    Config cfg;
    parse_args(argc, argv, cfg);
    EPM sim(cfg);
    if (cfg.mode == "impulse") sim.run_impulse();
    else if (cfg.mode == "qs") sim.run_qs();
    else if (cfg.mode == "fsr") sim.run_fsr();
    else { std::cerr << "Unknown mode: " << cfg.mode << "\n"; return 1; }
    return 0;
}
