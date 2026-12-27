// halo_mc.cpp — Continuous-time jump-diffusion Fokker-Planck / Monte Carlo (a, j) evolution
// of PBH binaries inside (A) Stasenko (2025, arXiv:2506.11290) top-hat clusters and
// (B) Aljaf & Cholis (2026, arXiv:2512.12227) evolving mixed PBH+CDM NFW halos.
//
// Calibrated equal-mass scattering parameters from self-contained Suite 2 (src/threebody_kernels.cpp,
// written to data/kernels_suite2.json and passed via CLI by run_halo_experiments.py):
//   q=1, mu3=0.5, j0=0.01, v_inf=0.1 (Mikkola-Tanikawa LogH+BS):
//     gamma_close ~ 1.634, mean_dE_rel_close ~ 0.458 (med 0.253), c_tide_halo_equiv ~ 3.00
//
// Time integration (revised to guarantee strict time-step convergence):
//   - Strong encounters (r_p <= eta_p * a) are sampled as an exact continuous-time Poisson
//     (event-driven / Gillespie) process, eliminating multi-encounter saturation when tau_inv * dt > 1.
//   - Weak distant tidal diffusion uses the exact bounded focusing-to-geometric transition
//     F_geom(u) = 1 + 2u - 2u^2 ln(1 + 1/u) in [1, 2] (for u = eta_p a sigma^2 / (3 G m))
//     and 2D Jacobi/Wright-Fisher disk diffusion on j in [0, 1] (preserving exact thermal
//     equilibrium P_th(j) = 2j with zero flux / no sticky wall at j = 1, matching Heggie-Rasio
//     (1 - j^2) vanishing of eccentricity kicks at j -> 1).
//   - Between strong encounters, GW radiation (adaptive RK4 Peters 1964) and weak tidal diffusion
//     are advanced via Strang splitting with adaptive step size dt controlled by --eps_j,
//     resolving the diffusive loss-cone crossing time t_lc = j_lc^2 / D_0.
//   - Optional --legacy_fixed_steps <N> retains the original fixed-log-step loop for direct
//     diagnostic comparison against the converged continuous-time integrator.
//
// Build: g++ -O3 -std=c++17 -pthread halo_mc.cpp -o halo_mc
// Core budget: <= 2 threads.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

static constexpr double PI = 3.14159265358979323846;
static constexpr double G_SI = 6.67430e-11;
static constexpr double C_SI = 2.99792458e8;
static constexpr double MSUN = 1.98847e30;
static constexpr double PC = 3.085677581491367e16;
static constexpr double GPC = 1e9 * PC;
static constexpr double YR = 365.25 * 86400.0;
static constexpr double MYR = 1e6 * YR;
static constexpr double GYR = 1e9 * YR;
static constexpr double AU = 1.495978707e11;
static constexpr double KM_S = 1e3;

// Planck 2018 / Stasenko 2025 cosmology
static constexpr double H0_SI = 0.674 * 100e3 / (1e6 * PC);
static constexpr double OM_M = 0.315;
static constexpr double OM_DM = 0.264;
static constexpr double F_DM_FRAC = OM_DM / OM_M;
static constexpr double Z_EQ = 3402.0;
static constexpr double S_EQ = 1.0 / (1.0 + Z_EQ);
static constexpr double RHO_C0 = 3.0 * H0_SI * H0_SI / (8.0 * PI * G_SI);
static constexpr double RHO_DM0 = OM_DM * RHO_C0;
static constexpr double RHO_EQ = RHO_DM0 * (1.0 + Z_EQ) * (1.0 + Z_EQ) * (1.0 + Z_EQ);
static constexpr double T0_SI = 13.7904 * GYR;

// Self-contained Suite-2 calibrated equal-mass defaults (overridden via CLI from data/kernels_suite2.json)
static constexpr double GAMMA_CLOSE_DEF = 1.634;
static constexpr double MEAN_DE_HARD_DEF = 0.458;
static constexpr double C_TIDE_DEF = 3.00;

// Fast deterministic RNG (xoshiro256**)
struct RNG {
    uint64_t s[4];
    explicit RNG(uint64_t seed) {
        uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < 4; ++i) {
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
            z += 0x9e3779b97f4a7c15ULL;
        }
    }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next_u64() {
        const uint64_t res = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return res;
    }
    inline double uniform() { return (next_u64() >> 11) * (1.0 / 9007199254740992.0); }
    inline double normal() {
        double u1 = std::max(1e-300, uniform());
        double u2 = uniform();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * PI * u2);
    }
    inline double exp1() { return -std::log(std::max(1e-300, uniform())); }
};

// Exact Peters (1964) GW derivatives in (a, j) where j = sqrt(1 - e^2)
static inline void peters_deriv(double a, double j, double m, double &da, double &dj) {
    double j_safe = std::max(j, 1e-12);
    double j2 = j_safe * j_safe;
    double e2 = std::max(0.0, 1.0 - j2);
    double e4 = e2 * e2;
    double c_gw = (G_SI * G_SI * G_SI * m * m * m * 2.0) / (C_SI * C_SI * C_SI * C_SI * C_SI);
    double inv_a3 = 1.0 / (a * a * a);
    double j5 = j2 * j2 * j_safe;
    double j7 = j5 * j2;
    da = -(64.0 / 5.0) * c_gw * inv_a3 / j7 * (1.0 + (73.0 / 24.0) * e2 + (37.0 / 96.0) * e4);
    dj = (304.0 / 15.0) * c_gw * (inv_a3 / a) / (j5 * j_safe) * e2 * (1.0 + (121.0 / 304.0) * e2);
}

// Exact Peters (1964) coalescence time estimate for equal mass m
static inline double t_gw_peters(double a, double j, double m) {
    double c5_G3m3 = (C_SI * C_SI * C_SI * C_SI * C_SI) / (G_SI * G_SI * G_SI * m * m * m);
    double a4 = a * a * a * a;
    double j2 = j * j;
    double j7 = j2 * j2 * j2 * j;
    double t_low = (3.0 / 170.0) * c5_G3m3 * a4 * j7;
    static constexpr double jg[7] = {0.0, 0.01, 0.05, 0.2, 0.5, 0.9, 1.0};
    static constexpr double rg[7] = {1.0, 0.9857, 0.9322, 0.7770, 0.6050, 0.5429, 0.5534};
    double jc = std::clamp(j, 0.0, 1.0);
    double corr = rg[6];
    for (int k = 0; k < 6; ++k) {
        if (jc <= jg[k + 1]) {
            double f = (jc - jg[k]) / (jg[k + 1] - jg[k]);
            corr = rg[k] + f * (rg[k + 1] - rg[k]);
            break;
        }
    }
    return t_low * corr;
}

// Advance (a, j) under pure GW radiation for duration dt; returns true if merged (a <= 3 R_s)
static bool advance_gw(double &a, double &j, double m, double dt, double &t_merge_offset) {
    double r_s_bin = 2.0 * G_SI * (2.0 * m) / (C_SI * C_SI);
    double a_min = 3.0 * r_s_bin;
    if (a <= a_min) { t_merge_offset = 0.0; return true; }
    double tgw = t_gw_peters(a, j, m);
    if (tgw > 50.0 * dt) {
        double da, dj;
        peters_deriv(a, j, m, da, dj);
        double a_new = a + da * dt;
        double j_new = std::min(1.0, j + dj * dt);
        if (a_new > 0.8 * a && a_new > a_min && j_new < 1.5 * j) {
            a = a_new; j = j_new;
            return false;
        }
    }
    double t_rem = dt;
    double t_done = 0.0;
    int guard = 0;
    while (t_rem > 0.0 && guard < 2000) {
        ++guard;
        double da1, dj1;
        peters_deriv(a, j, m, da1, dj1);
        double dt_a = (da1 < 0.0) ? (0.12 * a / (-da1)) : t_rem;
        double dt_j = (dj1 > 0.0 && j < 0.999) ? (0.20 * j / dj1) : t_rem;
        double h = std::min({t_rem, dt_a, dt_j});
        if (h <= 0.0 || t_gw_peters(a, j, m) <= 1.05 * h) {
            t_merge_offset = t_done + std::min(t_rem, t_gw_peters(a, j, m));
            a = a_min;
            return true;
        }
        double da2, dj2, da3, dj3, da4, dj4;
        double a2 = std::max(a_min * 0.5, a + 0.5 * h * da1), j2 = std::min(1.0, std::max(1e-12, j + 0.5 * h * dj1));
        peters_deriv(a2, j2, m, da2, dj2);
        double a3 = std::max(a_min * 0.5, a + 0.5 * h * da2), j3 = std::min(1.0, std::max(1e-12, j + 0.5 * h * dj2));
        peters_deriv(a3, j3, m, da3, dj3);
        double a4 = std::max(a_min * 0.5, a + h * da3), j4 = std::min(1.0, std::max(1e-12, j + h * dj3));
        peters_deriv(a4, j4, m, da4, dj4);
        double a_next = a + (h / 6.0) * (da1 + 2.0 * da2 + 2.0 * da3 + da4);
        double j_next = std::min(1.0, std::max(1e-12, j + (h / 6.0) * (dj1 + 2.0 * dj2 + 2.0 * dj3 + dj4)));
        if (a_next <= a_min) {
            double frac = std::clamp((a - a_min) / std::max(a - a_next, 1e-30), 0.0, 1.0);
            t_merge_offset = t_done + frac * h;
            a = a_min; j = j_next;
            return true;
        }
        a = a_next; j = j_next;
        t_rem -= h;
        t_done += h;
    }
    return false;
}

// Exact bounded focusing-to-geometric transition factor for distant tidal (Delta j)^2 integral:
//   F_geom(u) = (eta_p a)^2 * int_{eta_p a}^inf 2(r_p + r_0) / [r_p^3 (r_p + 2 r_0)] dr_p
//             = 1 + 2u - 2u^2 ln(1 + 1/u) in [1, 2], where u = eta_p a / (2 r_0) = eta_p a sig^2 / (3 G m).
static inline double tidal_f_geom(double u) {
    if (u <= 1e-6) return 1.0 + 2.0 * u;
    if (u >= 1e4) return 2.0 - 2.0 / (3.0 * u);
    return 1.0 + 2.0 * u - 2.0 * u * u * std::log1p(1.0 / u);
}

// 2D Jacobi / Wright-Fisher disk diffusion step on j in [0, 1]:
//   Fokker-Planck: dP/dt = (D_0 / 4) d/dj [ (1 - j^2) j d/dj (P / j) ]
//   - Preserves exact thermal equilibrium P_th(j) = 2j on [0, 1] with zero flux at j = 1.
//   - Reduces identically to isotropic 2D Brownian motion with <|Delta j|^2> = D_0 * dt at j << 1.
//   - Matches Heggie & Rasio (1996) (1 - j^2) vanishing of eccentricity kicks at j -> 1.
static inline double step_jacobi_disk(double j, double var_step, RNG &rng) {
    if (var_step <= 1e-18) return j;
    double drift_fac = std::max(0.0, 1.0 - 0.5 * var_step);
    double one_m_j2 = std::max(0.0, 1.0 - j * j);
    double sd = std::sqrt(0.5 * var_step * one_m_j2);
    double jx = j * drift_fac + sd * rng.normal();
    double jy = sd * rng.normal();
    double r = std::hypot(jx, jy);
    while (r > 1.0) r = std::abs(2.0 - r);
    return std::max(1e-9, r);
}

// Self-test: (1) Peters invariant conservation & merger time, (2) Jacobi disk detailed balance P_th(j) = 2j
static int run_selftest() {
    double m = 30.0 * MSUN;
    double a0 = 1.0 * AU, j0 = 0.05;
    double e0 = std::sqrt(1.0 - j0 * j0);
    auto peters_c0 = [](double a, double e) {
        double e2 = e * e;
        return a * (1.0 - e2) / (std::pow(e, 12.0 / 19.0) * std::pow(1.0 + 121.0 / 304.0 * e2, 870.0 / 2299.0));
    };
    double c0_init = peters_c0(a0, e0);
    double tgw0 = t_gw_peters(a0, j0, m);
    double a = a0, j = j0, toff = 0.0;
    bool merged = advance_gw(a, j, m, 0.9 * tgw0, toff);
    double e1 = std::sqrt(std::max(0.0, 1.0 - j * j));
    double c0_fin = peters_c0(a, e1);
    double rel_c0 = std::abs(c0_fin - c0_init) / c0_init;
    double a2 = a0, j2 = j0, toff2 = 0.0;
    bool merged2 = advance_gw(a2, j2, m, 1.5 * tgw0, toff2);
    double rel_t = std::abs(toff2 - tgw0) / tgw0;

    // Test 2: Jacobi disk stationary distribution P_th(j) = 2j (<j> = 2/3, <j^2> = 1/2, no pileup at j>0.99)
    RNG rng(2026);
    int N_j = 20000;
    double sum_j = 0.0, sum_j2 = 0.0;
    int cnt_hi = 0;
    for (int i = 0; i < N_j; ++i) {
        double jj = 0.05;
        for (int s = 0; s < 400; ++s) jj = step_jacobi_disk(jj, 0.02, rng); // total D*t = 8.0 >> 1
        sum_j += jj;
        sum_j2 += jj * jj;
        if (jj > 0.99) ++cnt_hi;
    }
    double mean_j = sum_j / N_j;
    double mean_j2 = sum_j2 / N_j;
    double f_hi = double(cnt_hi) / N_j; // exact for P(j)=2j is 1 - 0.99^2 = 0.0199
    bool ok_peters = (rel_c0 < 1e-3 && !merged && merged2 && rel_t < 0.01);
    bool ok_jacobi = (std::abs(mean_j - 2.0/3.0) < 0.01 && std::abs(mean_j2 - 0.5) < 0.01 && std::abs(f_hi - 0.0199) < 0.005);
    std::cout << "[selftest] Peters c0 drift = " << rel_c0
              << " | merged@0.9t=" << merged << " merged@1.5t=" << merged2
              << " | t_mer/t_gw_approx = " << toff2 / tgw0 << " (rel=" << rel_t << ")\n"
              << "[selftest] Jacobi disk P_th(j)=2j: <j>=" << mean_j << " (exact 0.6667)"
              << " <j^2>=" << mean_j2 << " (exact 0.5000)"
              << " P(j>0.99)=" << f_hi << " (exact 0.0199)\n";
    return (ok_peters && ok_jacobi) ? 0 : 1;
}

// ============================================================================
// MODE A: Stasenko (2025, arXiv:2506.11290) sharp j_cut vs continuous FP/MC
// ============================================================================
struct StasenkoCfg {
    double m_msun = 10.0;
    double delta_pbh = 1.0;
    double sigma_kms = 10.0;
    double f_pbh = 0.01;
    double rho_pbh_scale = 1.0; // 1.0 = Stasenko cluster (140 rho_eq d^4); <1 = CDM-diluted
    double j_cut = 0.5;
    double eta_p = 1.0;         // hard scattering pericenter r_p <= eta_p * a
    double gamma_j = GAMMA_CLOSE_DEF;
    double mean_dE = MEAN_DE_HARD_DEF;
    double c_tide = C_TIDE_DEF;
    double v_esc_fac = 2.0;     // v_esc = v_esc_fac * sigma
    double t_start_yr = 0.0;
    int mode = 0;               // 0=sharp_jcut, 1=cont_mc, 2=noHardJmix, 3=noTide, 4=noRecoil
    int n_bin = 250000;
    double eps_j = 0.15;        // adaptive continuous-time diffusion step accuracy control
    int legacy_fixed_steps = 0; // >0 runs original fixed log-step loop for diagnostic comparison
    uint64_t seed = 42;
};

static std::vector<double> run_stasenko_sharp(const StasenkoCfg &cfg, const std::vector<double> &t_edges, double &T_out) {
    double m = cfg.m_msun * MSUN;
    double delta = cfg.delta_pbh;
    double sig = cfg.sigma_kms * KM_S;
    double rho_pbh = cfg.rho_pbh_scale * 140.0 * RHO_EQ * std::pow(delta, 4.0);
    // Physical mean PBH separation at t_eq: xbar = (m / rho_PBH,eq)^(1/3) = (S_EQ / cbrt(delta)) * cbrt(m / RHO_DM0)
    double xbar = (S_EQ / std::cbrt(delta)) * std::cbrt(m / RHO_DM0);
    double c5_G3m3 = std::pow(C_SI, 5.0) / (G_SI * G_SI * G_SI * m * m * m);
    double T = (3.0 / 170.0) * c5_G3m3 * std::pow(xbar, 4.0) * std::pow(delta, 4.0 / 3.0);
    T_out = T;
    double a_h = G_SI * m / (2.0 * sig * sig);
    double pref_R = (cfg.f_pbh * RHO_DM0 / m) * (GPC * GPC * GPC) * YR;

    int nb = static_cast<int>(t_edges.size()) - 1;
    std::vector<double> rate(nb, 0.0);
    for (int i = 0; i < nb; ++i) {
        double t = std::sqrt(t_edges[i] * t_edges[i + 1]);
        double jmin = std::pow(t / T, 3.0 / 37.0) * std::pow(delta, 16.0 / 37.0);
        if (jmin >= 1.0) continue;
        int nj = 256;
        double lj0 = std::log(jmin), lj1 = 0.0;
        double dlj = (lj1 - lj0) / nj;
        double sum = 0.0;
        for (int k = 0; k < nj; ++k) {
            double j = std::exp(lj0 + (k + 0.5) * dlj);
            double a = std::pow((170.0 / 3.0) * (G_SI * G_SI * G_SI * m * m * m) * t / (std::pow(C_SI, 5.0) * std::pow(j, 7.0)), 0.25);
            double tau_inv = (2.0 * std::sqrt(2.0 * PI) / m) * rho_pbh * sig * (cfg.eta_p * a) * (cfg.eta_p * a)
                             * (1.0 + 3.0 * G_SI * m / (cfg.eta_p * a * sig * sig));
            double t_eff = std::max(0.0, t - cfg.t_start_yr * YR);
            double S = (a <= a_h && j > cfg.j_cut) ? 1.0 : std::exp(-std::min(700.0, t_eff * tau_inv));
            sum += std::pow(j, -29.0 / 8.0) * S * dlj;
        }
        double dPdt = (3.0 / 16.0) * (delta * delta / T) * std::pow(t / T, -5.0 / 8.0) * sum;
        rate[i] = pref_R * dPdt;
    }
    return rate;
}

static void run_stasenko_mc(const StasenkoCfg &cfg, const std::vector<double> &t_edges,
                            std::vector<double> &rate_out, std::vector<double> &rate_se_out,
                            double &frac_ejected_merged, double &frac_ionized, double &avg_steps_out) {
    double m = cfg.m_msun * MSUN;
    double delta = cfg.delta_pbh;
    double sig = cfg.sigma_kms * KM_S;
    double rho_pbh = cfg.rho_pbh_scale * 140.0 * RHO_EQ * std::pow(delta, 4.0);
    double n_pbh = rho_pbh / m;
    double xbar = (S_EQ / std::cbrt(delta)) * std::cbrt(m / RHO_DM0);
    double c5_G3m3 = std::pow(C_SI, 5.0) / (G_SI * G_SI * G_SI * m * m * m);
    double T = (3.0 / 170.0) * c5_G3m3 * std::pow(xbar, 4.0) * std::pow(delta, 4.0 / 3.0);
    double a_h = G_SI * m / (2.0 * sig * sig);
    double v_esc = cfg.v_esc_fac * sig;
    double pref_R = (cfg.f_pbh * RHO_DM0 / m) * (GPC * GPC * GPC) * YR;

    double lnt_min = std::log(1e2 * YR);
    double lnt_max = std::log(1e18 * YR);
    int nb = static_cast<int>(t_edges.size()) - 1;
    double lnt_e0 = std::log(t_edges.front()), lnt_e1 = std::log(t_edges.back());
    double d_lnt_bin = (lnt_e1 - lnt_e0) / nb;

    double t_sim_min = 1e2 * YR;
    double t_sim_max = t_edges.back();
    double t_act_start = cfg.t_start_yr * YR;

    std::vector<double> ts_leg;
    if (cfg.legacy_fixed_steps > 0) {
        ts_leg.resize(cfg.legacy_fixed_steps + 1);
        for (int s = 0; s <= cfg.legacy_fixed_steps; ++s) {
            ts_leg[s] = t_sim_min * std::pow(t_sim_max / t_sim_min, static_cast<double>(s) / cfg.legacy_fixed_steps);
        }
    }

    int n_threads = (cfg.n_bin >= 20000) ? 2 : 1;
    std::vector<std::vector<double>> th_sum(n_threads, std::vector<double>(nb, 0.0));
    std::vector<std::vector<double>> th_sq(n_threads, std::vector<double>(nb, 0.0));
    std::vector<double> th_ej_m(n_threads, 0.0), th_ion(n_threads, 0.0), th_tot_m(n_threads, 0.0);
    std::vector<uint64_t> th_steps(n_threads, 0);

    auto worker = [&](int tid) {
        RNG rng(cfg.seed + static_cast<uint64_t>(tid) * 1000003ULL);
        int i0 = (cfg.n_bin * tid) / n_threads;
        int i1 = (cfg.n_bin * (tid + 1)) / n_threads;
        double norm_N = 1.0 / cfg.n_bin;
        for (int idx = i0; idx < i1; ++idx) {
            double lnt_i = lnt_min + (lnt_max - lnt_min) * rng.uniform();
            double tgw_i = std::exp(lnt_i);
            double jmin_i = std::pow(tgw_i / T, 3.0 / 37.0) * std::pow(delta, 16.0 / 37.0);
            if (jmin_i >= 1.0) continue;
            double lj_min = std::log(jmin_i);
            double lj_i = lj_min * rng.uniform();
            double j = std::exp(lj_i);
            double a = std::pow((170.0 / 3.0) * (G_SI * G_SI * G_SI * m * m * m) * tgw_i / (std::pow(C_SI, 5.0) * std::pow(j, 7.0)), 0.25);

            double vol = (lnt_max - lnt_min) * (-lj_min);
            double w = (3.0 / 16.0) * (delta * delta) * std::pow(tgw_i / T, 3.0 / 8.0) * std::pow(j, -29.0 / 8.0) * vol * norm_N;

            if (cfg.legacy_fixed_steps > 0) {
                // Legacy fixed-log-step loop retained ONLY for diagnostic comparison
                bool ejected = false, alive = true;
                for (int s = 0; s < cfg.legacy_fixed_steps && alive; ++s) {
                    double t_cur = ts_leg[s], dt = ts_leg[s + 1] - ts_leg[s];
                    double t_off = 0.0;
                    if (advance_gw(a, j, m, dt, t_off)) {
                        double t_mer = t_cur + t_off;
                        if (t_mer >= t_edges.front() && t_mer < t_edges.back()) {
                            int b = std::clamp(static_cast<int>((std::log(t_mer) - lnt_e0) / d_lnt_bin), 0, nb - 1);
                            th_sum[tid][b] += w; th_sq[tid][b] += w * w; th_tot_m[tid] += w;
                            if (ejected) th_ej_m[tid] += w;
                        }
                        alive = false; break;
                    }
                    if (ejected || t_cur + dt < t_act_start) continue;
                    if ((cfg.mode == 1 || cfg.mode == 4) && cfg.c_tide > 0.0 && j < 0.999) {
                        double dj2_rate = cfg.c_tide * 0.5 * std::sqrt(2.0 * PI) * G_SI * rho_pbh * a
                                          / (sig * cfg.eta_p * cfg.eta_p)
                                          * (1.0 + 2.0 * cfg.eta_p * a * sig * sig / (3.0 * G_SI * m));
                        double var_step = dj2_rate * dt;
                        if (var_step > 1e-18) {
                            if (var_step > 0.2) {
                                double j_th = std::sqrt(std::max(1e-12, rng.uniform()));
                                double frac = 1.0 - std::exp(-var_step);
                                j = std::sqrt((1.0 - frac) * j * j + frac * j_th * j_th);
                            } else {
                                double sd = std::sqrt(0.5 * var_step);
                                j = std::min(1.0, std::max(1e-6, std::hypot(j + sd * rng.normal(), sd * rng.normal())));
                            }
                        }
                    }
                    double tau_inv = 2.0 * std::sqrt(2.0 * PI) * n_pbh * sig * (cfg.eta_p * a) * (cfg.eta_p * a)
                                     * (1.0 + 3.0 * G_SI * m / (cfg.eta_p * a * sig * sig));
                    if (rng.uniform() < 1.0 - std::exp(-std::min(700.0, tau_inv * dt))) {
                        if (a > a_h) {
                            double lnL = std::log(std::max(1.5, 1.1 * a * sig * sig / (G_SI * m)));
                            double p_ion = std::clamp(0.45 + 0.1 * lnL / (1.0 + lnL), 0.3, 0.95);
                            if (cfg.mode == 2 || rng.uniform() < p_ion) { th_ion[tid] += w; alive = false; break; }
                            a *= (1.0 + 0.3 * rng.exp1());
                            j = std::pow(std::max(1e-12, rng.uniform()), 0.5);
                        } else if (cfg.mode == 2) {
                            j = 0.99;
                        } else {
                            double dE_rel = cfg.mean_dE * rng.exp1();
                            double eps_abs = G_SI * m * m / (2.0 * a);
                            double v_rec = (1.0 / 3.0) * std::sqrt(3.0 * eps_abs * dE_rel / m);
                            a /= (1.0 + dE_rel);
                            j = std::min(1.0, std::max(1e-6, std::pow(std::max(1e-30, rng.uniform()), 1.0 / cfg.gamma_j)));
                            if (cfg.mode != 4 && v_rec > v_esc) ejected = true;
                        }
                    }
                }
                th_steps[tid] += cfg.legacy_fixed_steps;
                continue;
            }

            // Converged continuous-time event-driven + adaptive Strang-split SDE integrator
            double t = t_sim_min;
            bool ejected = false;
            bool use_tide = ((cfg.mode == 1 || cfg.mode == 4) && cfg.c_tide > 0.0);
            double haz_rem = rng.exp1();
            int guard = 0;
            while (t < t_sim_max && guard < 250000) {
                ++guard;
                if (ejected || (t < t_act_start)) {
                    double t_seg_end = ejected ? t_sim_max : std::min(t_sim_max, t_act_start);
                    double t_off = 0.0;
                    if (advance_gw(a, j, m, t_seg_end - t, t_off)) {
                        double t_mer = t + t_off;
                        if (t_mer >= t_edges.front() && t_mer < t_edges.back()) {
                            int b = std::clamp(static_cast<int>((std::log(t_mer) - lnt_e0) / d_lnt_bin), 0, nb - 1);
                            th_sum[tid][b] += w;
                            th_sq[tid][b] += w * w;
                            th_tot_m[tid] += w;
                            if (ejected) th_ej_m[tid] += w;
                        }
                        break;
                    }
                    t = t_seg_end;
                    if (ejected) break;
                    continue;
                }

                double tau_inv = 2.0 * std::sqrt(2.0 * PI) * n_pbh * sig * (cfg.eta_p * a) * (cfg.eta_p * a)
                                 * (1.0 + 3.0 * G_SI * m / (cfg.eta_p * a * sig * sig));
                double dt_enc = haz_rem / std::max(tau_inv, 1e-40);

                double dt = std::min(t_sim_max - t, dt_enc);
                double tgw = t_gw_peters(a, j, m);
                // Keep a(t) and tau_inv(a) accurate during GW inspiral in ALL modes
                if (dt > 0.1 * tgw && dt_enc < 5.0 * tgw) {
                    dt = std::min(dt, std::max(0.1 * tgw, 1e-6 * t));
                }
                double dj2_rate = 0.0;
                if (use_tide) {
                    double u_geom = cfg.eta_p * a * sig * sig / (3.0 * G_SI * m);
                    dj2_rate = cfg.c_tide * 0.5 * std::sqrt(2.0 * PI) * G_SI * rho_pbh * a
                               / (sig * cfg.eta_p * cfg.eta_p) * tidal_f_geom(u_geom);
                    double tgw_circ = (3.0 / 170.0) * c5_G3m3 * a * a * a * a;
                    double j_lc = std::min(1.0, std::pow(1.0 / std::max(dj2_rate * tgw_circ, 1e-60), 0.2));
                    double j_scale = std::max(j, j_lc);
                    double var_cap = std::min(0.03, 2.0 * cfg.eps_j * cfg.eps_j * j_scale * j_scale);
                    double dt_diff = var_cap / std::max(dj2_rate, 1e-40);
                    double dt_gw = std::max(0.2 * tgw, 0.2 * cfg.eps_j * cfg.eps_j * j_lc * j_lc / std::max(dj2_rate, 1e-40));
                    dt = std::min({dt, dt_diff, dt_gw});
                }
                bool do_enc = (dt == dt_enc && t + dt < t_sim_max);

                // Strang splitting: half tidal diffusion -> exact Peters RK4 GW -> half tidal diffusion
                double var_half = 0.5 * dj2_rate * dt;
                if (use_tide && var_half > 1e-18) {
                    j = step_jacobi_disk(j, var_half, rng);
                }
                double t_off = 0.0;
                if (advance_gw(a, j, m, dt, t_off)) {
                    double t_mer = t + t_off;
                    if (t_mer >= t_edges.front() && t_mer < t_edges.back()) {
                        int b = std::clamp(static_cast<int>((std::log(t_mer) - lnt_e0) / d_lnt_bin), 0, nb - 1);
                        th_sum[tid][b] += w;
                        th_sq[tid][b] += w * w;
                        th_tot_m[tid] += w;
                    }
                    break;
                }
                if (use_tide && var_half > 1e-18) {
                    j = step_jacobi_disk(j, var_half, rng);
                }

                t += dt;
                if (do_enc) {
                    haz_rem = rng.exp1();
                    if (a > a_h) {
                        double lnL = std::log(std::max(1.5, 1.1 * a * sig * sig / (G_SI * m)));
                        double p_ion = std::clamp(0.45 + 0.1 * lnL / (1.0 + lnL), 0.3, 0.95);
                        if (cfg.mode == 2 || rng.uniform() < p_ion) {
                            th_ion[tid] += w;
                            break;
                        }
                        a *= (1.0 + 0.3 * rng.exp1());
                        j = std::pow(std::max(1e-12, rng.uniform()), 0.5);
                    } else {
                        if (cfg.mode == 2) {
                            j = 0.99;
                        } else {
                            double dE_rel = cfg.mean_dE * rng.exp1();
                            double eps_abs = G_SI * m * m / (2.0 * a);
                            double v_rec = (1.0 / 3.0) * std::sqrt(3.0 * eps_abs * dE_rel / m);
                            a /= (1.0 + dE_rel);
                            j = std::min(1.0, std::max(1e-9, std::pow(std::max(1e-30, rng.uniform()), 1.0 / cfg.gamma_j)));
                            if (cfg.mode != 4 && v_rec > v_esc) {
                                ejected = true;
                            }
                        }
                    }
                } else {
                    haz_rem -= tau_inv * dt;
                    if (haz_rem < 0.0) haz_rem = 0.0;
                }
            }
            th_steps[tid] += guard;
        }
    };

    std::vector<std::thread> threads;
    for (int t = 0; t < n_threads; ++t) threads.emplace_back(worker, t);
    for (auto &th : threads) th.join();

    rate_out.assign(nb, 0.0);
    rate_se_out.assign(nb, 0.0);
    double tot_m = 0.0, ej_m = 0.0, ion = 0.0;
    uint64_t tot_steps = 0;
    for (int t = 0; t < n_threads; ++t) {
        tot_m += th_tot_m[t]; ej_m += th_ej_m[t]; ion += th_ion[t]; tot_steps += th_steps[t];
        for (int b = 0; b < nb; ++b) {
            rate_out[b] += th_sum[t][b];
            rate_se_out[b] += th_sq[t][b];
        }
    }
    for (int b = 0; b < nb; ++b) {
        double dt_bin = t_edges[b + 1] - t_edges[b];
        rate_se_out[b] = pref_R * std::sqrt(rate_se_out[b]) / dt_bin;
        rate_out[b] = pref_R * rate_out[b] / dt_bin;
    }
    frac_ejected_merged = (tot_m > 0.0) ? (ej_m / tot_m) : 0.0;
    frac_ionized = ion;
    avg_steps_out = double(tot_steps) / std::max(1, cfg.n_bin);
}

// ============================================================================
// MODE B: Evolving Mixed PBH+CDM NFW Halos (testing 2512.12227 Eq. 15!)
// ============================================================================
struct ShellSnap {
    double M_shell_kg, rho_env, v_disp;
};
struct HaloTable {
    int n_t = 0, n_h = 0, n_sh = 0;
    std::vector<double> t_edges;
    std::vector<double> M0;
    std::vector<double> dn_w;
    std::vector<ShellSnap> shells;
};

static bool load_halo_grid(const std::string &path, HaloTable &ht) {
    std::ifstream in(path);
    if (!in) return false;
    in >> ht.n_t >> ht.n_h >> ht.n_sh;
    ht.t_edges.resize(ht.n_t + 1);
    for (int s = 0; s <= ht.n_t; ++s) in >> ht.t_edges[s];
    ht.M0.resize(ht.n_h);
    ht.dn_w.resize(ht.n_h * ht.n_t);
    ht.shells.resize(ht.n_h * ht.n_t * ht.n_sh);
    for (int h = 0; h < ht.n_h; ++h) {
        in >> ht.M0[h];
        for (int s = 0; s < ht.n_t; ++s) {
            in >> ht.dn_w[h * ht.n_t + s];
            for (int i = 0; i < ht.n_sh; ++i) {
                auto &sh = ht.shells[(h * ht.n_t + s) * ht.n_sh + i];
                in >> sh.M_shell_kg >> sh.rho_env >> sh.v_disp;
            }
        }
    }
    return true;
}

struct CosmoCfg {
    std::string grid_path;
    std::string out_path;
    double m_msun = 30.0;
    double f_pbh = 1.0;
    double f_bin = 0.5;
    int dyn_mode = 0;       // 0=iso_only, 1=aljaf_ode_purePBH, 2=mixed_ode_cdm, 3=mixed_mc_cont
    int n_bin = 12000;
    double gamma_j = GAMMA_CLOSE_DEF;
    double mean_dE = MEAN_DE_HARD_DEF;
    double c_tide = C_TIDE_DEF;
    double eps_j = 0.20;
    uint64_t seed = 12345;
};

static void run_cosmo_halo(const CosmoCfg &cfg) {
    HaloTable ht;
    if (!load_halo_grid(cfg.grid_path, ht)) {
        std::cerr << "Failed to load halo grid: " << cfg.grid_path << "\n";
        std::exit(2);
    }
    double m = cfg.m_msun * MSUN;
    double c5_G3m3 = std::pow(C_SI, 5.0) / (G_SI * G_SI * G_SI * m * m * m);
    double t_start = ht.t_edges.front();
    double lnt_min = std::log(std::max(0.5 * t_start, 1e5 * YR));
    double lnt_max = std::log(1e4 * T0_SI);

    struct BinInit { double a, j, w; };
    std::vector<BinInit> init_pop;
    init_pop.reserve(cfg.n_bin);
    {
        RNG rng(cfg.seed);
        for (int k = 0; k < cfg.n_bin; ++k) {
            double lnt_i = lnt_min + (lnt_max - lnt_min) * rng.uniform();
            double tgw_i = std::exp(lnt_i);
            double j_ch = std::clamp(0.015 * std::pow(std::max(cfg.f_pbh, 1e-4), 16.0 / 37.0)
                                     * std::pow(cfg.m_msun / 10.0, 5.0 / 37.0)
                                     * std::pow(tgw_i / T0_SI, 3.0 / 37.0), 2e-4, 0.5);
            double w_k = std::pow(tgw_i / T0_SI, 3.0 / 37.0) * (lnt_max - lnt_min) / cfg.n_bin;
            double u_j = rng.uniform();
            double j_exact = j_ch * std::sqrt(u_j / std::max(1.0 - u_j, 1e-8));
            if (j_exact > 1.0) j_exact = 0.9999 * std::pow(rng.uniform(), 0.5);
            double a0 = std::pow((170.0 / 3.0) * (G_SI * G_SI * G_SI * m * m * m) * tgw_i / (std::pow(C_SI, 5.0) * std::pow(j_exact, 7.0)), 0.25);
            double t_off = 0.0;
            if (advance_gw(a0, j_exact, m, t_start, t_off)) continue;
            init_pop.push_back({a0, j_exact, w_k});
        }
    }

    std::vector<double> iso_mer(ht.n_t, 0.0);
    double iso_wt_tot = 0.0;
    for (const auto &bi : init_pop) {
        iso_wt_tot += bi.w;
        double a = bi.a, j = bi.j;
        for (int s = 0; s < ht.n_t; ++s) {
            double dt = ht.t_edges[s + 1] - ht.t_edges[s];
            double t_off = 0.0;
            if (advance_gw(a, j, m, dt, t_off)) {
                iso_mer[s] += bi.w;
                break;
            }
        }
    }

    double f_int_eff = (cfg.dyn_mode == 1) ? 1.0 : (cfg.f_pbh * F_DM_FRAC);
    std::vector<double> halo_mer_rate(ht.n_t, 0.0), halo_ion_rate(ht.n_t, 0.0);
    std::vector<double> halo_M_in_tot(ht.n_t, 0.0), halo_hard_mer(ht.n_t, 0.0), halo_soft_mer(ht.n_t, 0.0);

    int n_threads = (cfg.dyn_mode == 0) ? 1 : 2;
    std::vector<std::vector<double>> th_mer(n_threads, std::vector<double>(ht.n_t, 0.0));
    std::vector<std::vector<double>> th_ion(n_threads, std::vector<double>(ht.n_t, 0.0));
    std::vector<std::vector<double>> th_Min(n_threads, std::vector<double>(ht.n_t, 0.0));
    std::vector<std::vector<double>> th_hard(n_threads, std::vector<double>(ht.n_t, 0.0));
    std::vector<std::vector<double>> th_soft(n_threads, std::vector<double>(ht.n_t, 0.0));

    auto halo_worker = [&](int tid) {
        RNG rng(cfg.seed + 7777ULL + static_cast<uint64_t>(tid) * 999983ULL);
        for (int h = tid; h < ht.n_h; h += n_threads) {
            for (int i = 0; i < ht.n_sh; ++i) {
                double M_sh_end = ht.shells[(h * ht.n_t + (ht.n_t - 1)) * ht.n_sh + i].M_shell_kg;
                int n_sub = std::min(static_cast<int>(init_pop.size()), cfg.n_bin);
                std::vector<double> f_in(ht.n_t, 0.0);
                double f_prev = 0.0;
                for (int s = 0; s < ht.n_t; ++s) {
                    double fv = (M_sh_end > 0.0) ? std::clamp(ht.shells[(h * ht.n_t + s) * ht.n_sh + i].M_shell_kg / M_sh_end, f_prev, 1.0) : 0.0;
                    f_in[s] = fv;
                    f_prev = fv;
                    th_Min[tid][s] += ht.dn_w[h * ht.n_t + s] * ht.shells[(h * ht.n_t + s) * ht.n_sh + i].M_shell_kg;
                }

                double B_hh = std::sqrt(3.0) / 2.0;
                double H_hh = 7.6 * B_hh;
                std::vector<double> sh_mer(ht.n_t, 0.0), sh_ion(ht.n_t, 0.0);
                std::vector<double> sh_hard(ht.n_t, 0.0), sh_soft(ht.n_t, 0.0);
                std::vector<double> sh_wt_ent(ht.n_t, 0.0);

                for (int k = 0; k < n_sub; ++k) {
                    const auto &bi = init_pop[k];
                    double a = bi.a, j = bi.j;
                    double u_ent = rng.uniform();
                    bool inside = false, ejected = false;
                    bool was_hard_act = false, was_soft_act = false;
                    bool alive = true;
                    double haz_rem = rng.exp1();
                    for (int s = 0; s < ht.n_t; ++s) {
                        if (!inside && f_in[s] >= u_ent) inside = true;
                        if (inside) sh_wt_ent[s] += bi.w;
                        if (!alive) continue;
                        double dt = ht.t_edges[s + 1] - ht.t_edges[s];
                        if (!inside) {
                            double t_off = 0.0;
                            if (advance_gw(a, j, m, dt, t_off)) alive = false;
                            continue;
                        }
                        const auto &sh = ht.shells[(h * ht.n_t + s) * ht.n_sh + i];
                        double rho_int = f_int_eff * sh.rho_env;
                        double v_d = std::max(sh.v_disp, 1.0);
                        double a_h = G_SI * m / (2.0 * v_d * v_d);
                        double n_int = rho_int / m;

                        if (cfg.dyn_mode == 1 || cfg.dyn_mode == 2) {
                            if (a <= a_h) {
                                int nsub = 4;
                                double dts = dt / nsub;
                                bool merged = false;
                                for (int q = 0; q < nsub; ++q) {
                                    double da_h = -G_SI * H_hh * rho_int / v_d * a * a;
                                    double e = std::sqrt(std::max(0.0, 1.0 - j * j));
                                    double K_ecc = 0.20;
                                    double de_h = G_SI * H_hh * K_ecc * rho_int / v_d * a;
                                    double t_off = 0.0;
                                    if (advance_gw(a, j, m, dts, t_off)) { merged = true; break; }
                                    a = std::max(1e-3 * a, a + da_h * dts);
                                    double e_new = std::clamp(e + de_h * dts, 0.0, 0.999999);
                                    j = std::max(1e-5, std::sqrt(1.0 - e_new * e_new));
                                    if (std::abs(da_h * dts) > 0.02 * a) was_hard_act = true;
                                }
                                if (merged) {
                                    sh_mer[s] += bi.w;
                                    if (was_hard_act) sh_hard[s] += bi.w;
                                    alive = false;
                                }
                            } else if (a > 1.81 * a_h) {
                                double lam = std::max(1.2, 1.1 * a * v_d * v_d / (G_SI * m));
                                double lnL = std::log(lam);
                                double inv_tevap = 16.0 * std::sqrt(PI) * B_hh * rho_int * G_SI * a * lnL / (std::sqrt(3.0) * v_d);
                                double inv_tejc = 80.0 * std::sqrt(PI) * B_hh * G_SI * rho_int * a / (3.0 * std::sqrt(3.0) * v_d);
                                double p_ion = 1.0 - std::exp(-std::min(700.0, dt * (inv_tevap + inv_tejc)));
                                if (rng.uniform() < p_ion) {
                                    sh_ion[s] += bi.w;
                                    alive = false;
                                } else {
                                    double da_s = 16.0 * std::sqrt(PI / 3.0) * B_hh * G_SI * rho_int / v_d * lnL * a * a;
                                    double t_off = 0.0;
                                    if (advance_gw(a, j, m, dt, t_off)) {
                                        sh_mer[s] += bi.w;
                                        if (was_soft_act) sh_soft[s] += bi.w;
                                        alive = false;
                                    } else {
                                        a += da_s * dt;
                                        was_soft_act = true;
                                    }
                                }
                            } else {
                                double t_off = 0.0;
                                if (advance_gw(a, j, m, dt, t_off)) {
                                    sh_mer[s] += bi.w;
                                    alive = false;
                                }
                            }
                        } else if (cfg.dyn_mode == 3) {
                            // Continuous-time adaptive event-driven + Strang-split Jacobi diffusion inside shell step dt
                            double t_rem = dt;
                            int sub_guard = 0;
                            while (t_rem > 0.0 && alive && sub_guard < 4000) {
                                ++sub_guard;
                                if (ejected || rho_int <= 0.0) {
                                    double t_off = 0.0;
                                    if (advance_gw(a, j, m, t_rem, t_off)) {
                                        sh_mer[s] += bi.w;
                                        if (was_hard_act) sh_hard[s] += bi.w;
                                        if (was_soft_act) sh_soft[s] += bi.w;
                                        alive = false;
                                    }
                                    t_rem = 0.0;
                                    break;
                                }
                                double tau_inv = 2.0 * std::sqrt(2.0 * PI) * n_int * v_d * a * a
                                                 * (1.0 + 3.0 * G_SI * m / (a * v_d * v_d));
                                double dt_enc = haz_rem / std::max(tau_inv, 1e-40);
                                double u_geom = a * v_d * v_d / (3.0 * G_SI * m);
                                double dj2_rate = (cfg.c_tide > 0.0)
                                    ? (cfg.c_tide * 0.5 * std::sqrt(2.0 * PI) * G_SI * rho_int * a / v_d * tidal_f_geom(u_geom))
                                    : 0.0;
                                double sub_dt = std::min(t_rem, dt_enc);
                                if (dj2_rate > 0.0) {
                                    double tgw_circ = (3.0 / 170.0) * c5_G3m3 * a * a * a * a;
                                    double j_lc = std::min(1.0, std::pow(1.0 / std::max(dj2_rate * tgw_circ, 1e-60), 0.2));
                                    double j_sc = std::max(j, j_lc);
                                    double dt_diff = std::min(0.03, 2.0 * cfg.eps_j * cfg.eps_j * j_sc * j_sc) / std::max(dj2_rate, 1e-40);
                                    double dt_gw = std::max(0.2 * t_gw_peters(a, j, m), 0.2 * cfg.eps_j * cfg.eps_j * j_lc * j_lc / std::max(dj2_rate, 1e-40));
                                    sub_dt = std::min({sub_dt, dt_diff, dt_gw});
                                }
                                bool do_enc = (sub_dt == dt_enc && sub_dt < t_rem);
                                double var_half = 0.5 * dj2_rate * sub_dt;
                                if (var_half > 1e-18) j = step_jacobi_disk(j, var_half, rng);
                                double t_off = 0.0;
                                if (advance_gw(a, j, m, sub_dt, t_off)) {
                                    sh_mer[s] += bi.w;
                                    if (was_hard_act) sh_hard[s] += bi.w;
                                    if (was_soft_act) sh_soft[s] += bi.w;
                                    alive = false;
                                    break;
                                }
                                if (var_half > 1e-18) j = step_jacobi_disk(j, var_half, rng);
                                t_rem -= sub_dt;
                                if (do_enc) {
                                    haz_rem = rng.exp1();
                                    if (a <= a_h) {
                                        double dE_rel = cfg.mean_dE * rng.exp1();
                                        double eps_abs = G_SI * m * m / (2.0 * a);
                                        double v_rec = (1.0 / 3.0) * std::sqrt(3.0 * eps_abs * dE_rel / m);
                                        a /= (1.0 + dE_rel);
                                        j = std::min(1.0, std::max(1e-9, std::pow(std::max(1e-30, rng.uniform()), 1.0 / cfg.gamma_j)));
                                        was_hard_act = true;
                                        if (v_rec > 2.0 * v_d) ejected = true;
                                    } else {
                                        double lnL = std::log(std::max(1.2, 1.1 * a * v_d * v_d / (G_SI * m)));
                                        double p_ion = std::clamp(0.45 + 0.1 * lnL / (1.0 + lnL), 0.3, 0.95);
                                        if (rng.uniform() < p_ion) {
                                            sh_ion[s] += bi.w;
                                            alive = false;
                                            break;
                                        }
                                        a *= (1.0 + 0.3 * rng.exp1());
                                        j = std::pow(std::max(1e-12, rng.uniform()), 0.5);
                                        was_soft_act = true;
                                    }
                                } else {
                                    haz_rem -= tau_inv * sub_dt;
                                    if (haz_rem < 0.0) haz_rem = 0.0;
                                }
                            }
                        }
                    }
                }
                for (int s = 0; s < ht.n_t; ++s) {
                    double M_sh = ht.shells[(h * ht.n_t + s) * ht.n_sh + i].M_shell_kg;
                    double mass_wt = ht.dn_w[h * ht.n_t + s] * M_sh;
                    if (sh_wt_ent[s] > 0.0) {
                        th_mer[tid][s] += mass_wt * (sh_mer[s] / sh_wt_ent[s]);
                        th_ion[tid][s] += mass_wt * (sh_ion[s] / sh_wt_ent[s]);
                        th_hard[tid][s] += mass_wt * (sh_hard[s] / sh_wt_ent[s]);
                        th_soft[tid][s] += mass_wt * (sh_soft[s] / sh_wt_ent[s]);
                    }
                }
            }
        }
    };

    if (cfg.dyn_mode != 0) {
        std::vector<std::thread> threads;
        for (int t = 0; t < n_threads; ++t) threads.emplace_back(halo_worker, t);
        for (auto &th : threads) th.join();
    }

    for (int t = 0; t < n_threads; ++t) {
        for (int s = 0; s < ht.n_t; ++s) {
            halo_mer_rate[s] += th_mer[t][s];
            halo_ion_rate[s] += th_ion[t][s];
            halo_M_in_tot[s] += th_Min[t][s];
            halo_hard_mer[s] += th_hard[t][s];
            halo_soft_mer[s] += th_soft[t][s];
        }
    }

    std::ofstream out(cfg.out_path);
    out << "s,t_start_Gyr,t_mid_Gyr,t_end_Gyr,f_in_hmf,iso_frac_step,halo_frac_step,ratio_halo_to_iso,total_ratio_to_iso,ion_frac_step,hard_mer_share,soft_mer_share\n";
    double rho_m0_kg = OM_M * RHO_C0;
    for (int s = 0; s < ht.n_t; ++s) {
        double f_in = halo_M_in_tot[s] / rho_m0_kg;
        double f_out = std::max(0.0, 1.0 - f_in);
        double iso_f = (iso_wt_tot > 0.0) ? (iso_mer[s] / iso_wt_tot) : 0.0;
        double halo_f = (halo_M_in_tot[s] > 0.0) ? (halo_mer_rate[s] / halo_M_in_tot[s]) : 0.0;
        double ion_f = (halo_M_in_tot[s] > 0.0) ? (halo_ion_rate[s] / halo_M_in_tot[s]) : 0.0;
        double r_hi = (iso_f > 0.0) ? (halo_f / iso_f) : 1.0;
        double r_tot = f_out + f_in * r_hi;
        double h_sh = (halo_mer_rate[s] > 0.0) ? (halo_hard_mer[s] / halo_mer_rate[s]) : 0.0;
        double s_sh = (halo_mer_rate[s] > 0.0) ? (halo_soft_mer[s] / halo_mer_rate[s]) : 0.0;
        double tmid = 0.5 * (ht.t_edges[s] + ht.t_edges[s + 1]);
        out << s << "," << std::setprecision(8)
            << ht.t_edges[s] / GYR << "," << tmid / GYR << "," << ht.t_edges[s + 1] / GYR << ","
            << f_in << "," << iso_f << "," << halo_f << "," << r_hi << "," << r_tot << ","
            << ion_f << "," << h_sh << "," << s_sh << "\n";
    }
}

int main(int argc, char **argv) {
    if (argc < 2) {
        std::cerr << "Usage: halo_mc selftest | stasenko ... | cosmo_halo ...\n";
        return 1;
    }
    std::string cmd = argv[1];
    if (cmd == "selftest") return run_selftest();

    if (cmd == "stasenko") {
        StasenkoCfg cfg;
        std::string out_path = "stasenko_out.csv";
        int n_bins = 40;
        double t_lo_yr = 1e4, t_hi_yr = 13.7904e9;
        for (int i = 2; i < argc; ++i) {
            std::string k = argv[i];
            auto nextd = [&]() { return std::stod(argv[++i]); };
            auto nexti = [&]() { return std::stoi(argv[++i]); };
            if (k == "--m") cfg.m_msun = nextd();
            else if (k == "--delta") cfg.delta_pbh = nextd();
            else if (k == "--sigma") cfg.sigma_kms = nextd();
            else if (k == "--f") cfg.f_pbh = nextd();
            else if (k == "--rho_scale") cfg.rho_pbh_scale = nextd();
            else if (k == "--jcut") cfg.j_cut = nextd();
            else if (k == "--etap") cfg.eta_p = nextd();
            else if (k == "--gamma") cfg.gamma_j = nextd();
            else if (k == "--mean_dE") cfg.mean_dE = nextd();
            else if (k == "--c_tide") cfg.c_tide = nextd();
            else if (k == "--vesc") cfg.v_esc_fac = nextd();
            else if (k == "--t_start_yr") cfg.t_start_yr = nextd();
            else if (k == "--mode") cfg.mode = nexti();
            else if (k == "--n_bin") cfg.n_bin = nexti();
            else if (k == "--eps_j") cfg.eps_j = nextd();
            else if (k == "--legacy_fixed_steps") cfg.legacy_fixed_steps = nexti();
            else if (k == "--n_steps") { /* kept for backward CLI compatibility; ignored unless --legacy_fixed_steps */ (void)nexti(); }
            else if (k == "--n_bins") n_bins = nexti();
            else if (k == "--seed") cfg.seed = static_cast<uint64_t>(std::stoull(argv[++i]));
            else if (k == "--out") out_path = argv[++i];
        }
        std::vector<double> t_edges(n_bins + 1);
        for (int i = 0; i <= n_bins; ++i) {
            t_edges[i] = t_lo_yr * YR * std::pow(t_hi_yr / t_lo_yr, static_cast<double>(i) / n_bins);
        }
        double T_out = 0.0;
        auto r_sharp = run_stasenko_sharp(cfg, t_edges, T_out);
        std::vector<double> r_mc(n_bins, 0.0), r_se(n_bins, 0.0);
        double frac_ej = 0.0, frac_ion = 0.0, avg_steps = 0.0;
        if (cfg.mode != 0) {
            run_stasenko_mc(cfg, t_edges, r_mc, r_se, frac_ej, frac_ion, avg_steps);
        }
        std::ofstream out(out_path);
        out << "# mode=" << cfg.mode << " m=" << cfg.m_msun << " delta=" << cfg.delta_pbh
            << " sigma=" << cfg.sigma_kms << " f=" << cfg.f_pbh << " rho_scale=" << cfg.rho_pbh_scale
            << " eps_j=" << cfg.eps_j << " legacy_steps=" << cfg.legacy_fixed_steps
            << " avg_steps=" << avg_steps
            << " frac_ej_merged=" << frac_ej << " frac_ion=" << frac_ion << "\n";
        out << "t_mid_yr,t_lo_yr,t_hi_yr,R_sharp,R_mc,R_mc_se\n";
        for (int i = 0; i < n_bins; ++i) {
            double tm = std::sqrt(t_edges[i] * t_edges[i + 1]);
            out << std::setprecision(8)
                << tm / YR << "," << t_edges[i] / YR << "," << t_edges[i + 1] / YR << ","
                << r_sharp[i] << "," << (cfg.mode == 0 ? r_sharp[i] : r_mc[i]) << "," << r_se[i] << "\n";
        }
        return 0;
    }

    if (cmd == "cosmo_halo") {
        CosmoCfg cfg;
        for (int i = 2; i < argc; ++i) {
            std::string k = argv[i];
            auto nextd = [&]() { return std::stod(argv[++i]); };
            auto nexti = [&]() { return std::stoi(argv[++i]); };
            if (k == "--grid") cfg.grid_path = argv[++i];
            else if (k == "--out") cfg.out_path = argv[++i];
            else if (k == "--m") cfg.m_msun = nextd();
            else if (k == "--f") cfg.f_pbh = nextd();
            else if (k == "--fbin") cfg.f_bin = nextd();
            else if (k == "--dyn_mode") cfg.dyn_mode = nexti();
            else if (k == "--n_bin") cfg.n_bin = nexti();
            else if (k == "--gamma") cfg.gamma_j = nextd();
            else if (k == "--mean_dE") cfg.mean_dE = nextd();
            else if (k == "--c_tide") cfg.c_tide = nextd();
            else if (k == "--eps_j") cfg.eps_j = nextd();
            else if (k == "--seed") cfg.seed = static_cast<uint64_t>(std::stoull(argv[++i]));
        }
        run_cosmo_halo(cfg);
        return 0;
    }

    std::cerr << "Unknown command: " << cmd << "\n";
    return 1;
}
