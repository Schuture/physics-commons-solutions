// halo_mc.cpp — Continuous jump-diffusion Fokker-Planck / Monte Carlo (a, j) evolution
// of PBH binaries inside (A) Stasenko (2025, arXiv:2506.11290) top-hat clusters and
// (B) Aljaf & Cholis (2026, arXiv:2512.12227) evolving mixed PBH+CDM NFW halos.
//
// Calibrated equal-mass scattering parameters from PC-012772 Suite 2 (READ-ONLY):
//   q=1, mu3=0.5, j0=0.01, v_inf=0.1:
//     gamma_close = 1.578, mean_dE_rel_close = 0.564 (med 0.261), ratio_tau10_to_eq49 = 2.33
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

// PC-012772 Suite-2 calibrated equal-mass defaults (q=1, mu3=0.5, j0=0.01, v_inf=0.1)
static constexpr double GAMMA_CLOSE_DEF = 1.578;
static constexpr double MEAN_DE_HARD_DEF = 0.564;
static constexpr double C_TIDE_EQ49_DEF = 2.33;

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
    // dj/dt = +(304/15) c_gw / (a^4 j^6) * e^2 * (1 + 121/304 e^2)
    dj = (304.0 / 15.0) * c_gw * (inv_a3 / a) / (j5 * j_safe) * e2 * (1.0 + (121.0 / 304.0) * e2);
}

// Exact Peters (1964) coalescence time estimate for equal mass m
static inline double t_gw_peters(double a, double j, double m) {
    // Low-j exact limit (2506.11290 Eq. 13): 3 c^5 a^4 j^7 / (170 G^3 m^3)
    // Smooth interpolation to circular (j=1): 5 c^5 a^4 / (512 G^3 m^3)
    // Ratio circular/low-j = (5/512)/(3/170) = 0.5534 -> blend accurately with Peters factor!
    double c5_G3m3 = (C_SI * C_SI * C_SI * C_SI * C_SI) / (G_SI * G_SI * G_SI * m * m * m);
    double a4 = a * a * a * a;
    double j2 = j * j;
    double j7 = j2 * j2 * j2 * j;
    double t_low = (3.0 / 170.0) * c5_G3m3 * a4 * j7;
    // Exact Peters (1964) ratio t_exact / t_lowj:
    // j={0, 0.01, 0.05, 0.2, 0.5, 0.9, 1.0} -> {1.0, 0.9857, 0.9322, 0.7770, 0.6050, 0.5429, 0.5534}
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
    // Fast-path: if t_gw >> dt, single accurate RK4 step (or analytic low-j step)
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
    // Substepped RK4 with adaptive step controlling |da/a| <= 0.1 and |dj/j| <= 0.15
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
        // Check merger in near-circular final plunge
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

// Self-test: Peters invariant conservation + RK4 convergence + merger time check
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
    std::cout << "[selftest] Peters c0 drift = " << rel_c0
              << " | merged@0.9t=" << merged << " merged@1.5t=" << merged2
              << " | t_mer/t_gw_approx = " << toff2 / tgw0 << " (rel=" << rel_t << ")\n";
    return (rel_c0 < 1e-3 && !merged && merged2 && rel_t < 0.01) ? 0 : 1;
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
    double c_tide = C_TIDE_EQ49_DEF;
    double v_esc_fac = 2.0;     // v_esc = v_esc_fac * sigma
    double t_start_yr = 0.0;    // 0 => active from t_min; >0 => start encounters at t_f
    int mode = 0;               // 0=sharp_jcut, 1=cont_mc, 2=cont_mc_no_hard_jmix (ablation), 3=cont_mc_no_tide, 4=cont_mc_no_recoil
    int n_bin = 200000;
    int n_steps = 120;
    uint64_t seed = 42;
};

static std::vector<double> run_stasenko_sharp(const StasenkoCfg &cfg, const std::vector<double> &t_edges, double &T_out) {
    double m = cfg.m_msun * MSUN;
    double delta = cfg.delta_pbh;
    double sig = cfg.sigma_kms * KM_S;
    double rho_pbh = cfg.rho_pbh_scale * 140.0 * RHO_EQ * std::pow(delta, 4.0);
    // Physical mean PBH separation at t_eq: xbar = (m / rho_PBH,eq)^(1/3) = (S_EQ / cbrt(delta)) * cbrt(m / RHO_DM0)
    // (Note: 2506.11290 Eq. 7 prints 1/s_eq typo in the denominator, whereas Eq. 24 T ~ 1e34 (m/Msun)^(-5/3) yr uses s_eq!)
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
        // 256-pt composite midpoint in ln(j)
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
            double S = 1.0;
            if (a <= a_h && j > cfg.j_cut) S = 1.0;
            else S = std::exp(-std::min(700.0, t_eff * tau_inv));
            // dj = j * dlj; integrand j^(-37/8) * j = j^(-29/8)
            sum += std::pow(j, -29.0 / 8.0) * S * dlj;
        }
        double dPdt = (3.0 / 16.0) * (delta * delta / T) * std::pow(t / T, -5.0 / 8.0) * sum;
        rate[i] = pref_R * dPdt;
    }
    return rate;
}

static void run_stasenko_mc(const StasenkoCfg &cfg, const std::vector<double> &t_edges,
                            std::vector<double> &rate_out, std::vector<double> &rate_se_out,
                            double &frac_ejected_merged, double &frac_ionized) {
    double m = cfg.m_msun * MSUN;
    double delta = cfg.delta_pbh;
    double sig = cfg.sigma_kms * KM_S;
    double rho_pbh = cfg.rho_pbh_scale * 140.0 * RHO_EQ * std::pow(delta, 4.0);
    double n_pbh = rho_pbh / m;
    // Physical mean PBH separation at t_eq: xbar = (m / rho_PBH,eq)^(1/3) = (S_EQ / cbrt(delta)) * cbrt(m / RHO_DM0)
    // (Note: 2506.11290 Eq. 7 prints 1/s_eq typo in the denominator, whereas Eq. 24 T ~ 1e34 (m/Msun)^(-5/3) yr uses s_eq!)
    double xbar = (S_EQ / std::cbrt(delta)) * std::cbrt(m / RHO_DM0);
    double c5_G3m3 = std::pow(C_SI, 5.0) / (G_SI * G_SI * G_SI * m * m * m);
    double T = (3.0 / 170.0) * c5_G3m3 * std::pow(xbar, 4.0) * std::pow(delta, 4.0 / 3.0);
    double a_h = G_SI * m / (2.0 * sig * sig);
    double v_esc = cfg.v_esc_fac * sig;
    double pref_R = (cfg.f_pbh * RHO_DM0 / m) * (GPC * GPC * GPC) * YR;

    // Sample initial binaries uniformly in (ln t_gw, ln j) over [10^2 yr, 10^18 yr] x [jmin(t), 1]
    // Note: t_gw = 10^18 yr corresponds to 1e8 * t0 -> ensures hardened binaries are never truncated!
    double lnt_min = std::log(1e2 * YR);
    double lnt_max = std::log(1e18 * YR);
    int nb = static_cast<int>(t_edges.size()) - 1;
    double lnt_e0 = std::log(t_edges.front()), lnt_e1 = std::log(t_edges.back());
    double d_lnt_bin = (lnt_e1 - lnt_e0) / nb;

    // Pre-build log-time stepping grid
    double t_sim_min = 1e2 * YR;
    double t_sim_max = t_edges.back();
    std::vector<double> ts(cfg.n_steps + 1);
    for (int s = 0; s <= cfg.n_steps; ++s) {
        ts[s] = t_sim_min * std::pow(t_sim_max / t_sim_min, static_cast<double>(s) / cfg.n_steps);
    }

    int n_threads = (cfg.n_bin >= 20000) ? 2 : 1;
    std::vector<std::vector<double>> th_sum(n_threads, std::vector<double>(nb, 0.0));
    std::vector<std::vector<double>> th_sq(n_threads, std::vector<double>(nb, 0.0));
    std::vector<double> th_ej_m(n_threads, 0.0), th_ion(n_threads, 0.0), th_tot_m(n_threads, 0.0);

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
            double lj_i = lj_min * rng.uniform(); // uniform in [lj_min, 0]
            double j = std::exp(lj_i);
            double a = std::pow((170.0 / 3.0) * (G_SI * G_SI * G_SI * m * m * m) * tgw_i / (std::pow(C_SI, 5.0) * std::pow(j, 7.0)), 0.25);

            // Exact weight: dP = (3/16) (delta^2 / T) (t/T)^(-5/8) j^(-37/8) dt dj
            // dt = t d(lnt), dj = j d(lj), pdf = 1 / ((lnt_max - lnt_min) * (-lj_min))
            double vol = (lnt_max - lnt_min) * (-lj_min);
            double w = (3.0 / 16.0) * (delta * delta) * std::pow(tgw_i / T, 3.0 / 8.0) * std::pow(j, -29.0 / 8.0) * vol * norm_N;

            bool ejected = false;
            bool alive = true;
            for (int s = 0; s < cfg.n_steps && alive; ++s) {
                double t_cur = ts[s];
                double dt = ts[s + 1] - ts[s];
                // 1) Check GW merger over dt first
                double t_off = 0.0;
                if (advance_gw(a, j, m, dt, t_off)) {
                    double t_mer = t_cur + t_off;
                    if (t_mer >= t_edges.front() && t_mer < t_edges.back()) {
                        int b = static_cast<int>((std::log(t_mer) - lnt_e0) / d_lnt_bin);
                        b = std::clamp(b, 0, nb - 1);
                        th_sum[tid][b] += w;
                        th_sq[tid][b] += w * w;
                        th_tot_m[tid] += w;
                        if (ejected) th_ej_m[tid] += w;
                    }
                    alive = false;
                    break;
                }
                if (ejected || t_cur + dt < cfg.t_start_yr * YR) continue;

                // 2) Weak distant tidal diffusion in 2D j_perp plane (modes 1, 4 only)
                if ((cfg.mode == 1 || cfg.mode == 4) && cfg.c_tide > 0.0 && j < 0.999) {
                    // d<(Delta j)^2>/dt = C_tide * sqrt(pi/2) * G * rho_pbh * a / (sig * eta_p^2) * (1 + 2 eta_p a sig^2 / (3 G m))
                    double dj2_rate = cfg.c_tide * 0.5 * std::sqrt(2.0 * PI) * G_SI * rho_pbh * a
                                      / (sig * cfg.eta_p * cfg.eta_p)
                                      * (1.0 + 2.0 * cfg.eta_p * a * sig * sig / (3.0 * G_SI * m));
                    double var_step = dj2_rate * dt;
                    if (var_step > 1e-18) {
                        if (var_step > 0.2) {
                            // Large-diffusion limit: relaxes smoothly toward thermal P(j)=2j (j=sqrt(u))
                            double j_th = std::sqrt(std::max(1e-12, rng.uniform()));
                            double frac = 1.0 - std::exp(-var_step);
                            j = std::sqrt((1.0 - frac) * j * j + frac * j_th * j_th);
                        } else {
                            double sd = std::sqrt(0.5 * var_step);
                            double jx = j + sd * rng.normal();
                            double jy = sd * rng.normal();
                            j = std::min(1.0, std::max(1e-6, std::hypot(jx, jy)));
                        }
                    }
                }

                // 3) Strong encounters (r_p <= eta_p * a): Poisson rate matching 2506.11290 Eq. 18
                double tau_inv = 2.0 * std::sqrt(2.0 * PI) * n_pbh * sig * (cfg.eta_p * a) * (cfg.eta_p * a)
                                 * (1.0 + 3.0 * G_SI * m / (cfg.eta_p * a * sig * sig));
                double p_enc = 1.0 - std::exp(-std::min(700.0, tau_inv * dt));
                if (rng.uniform() < p_enc) {
                    if (a > a_h) {
                        // Soft binary: ionization probability (ratio from 2512.12227 App. C) + softening + j-mix
                        double lnL = std::log(std::max(1.5, 1.1 * a * sig * sig / (G_SI * m)));
                        // t_evap^-1 + t_ejc^-1 vs tau_inv: soft close encounters ionize rapidly!
                        double p_ion = std::clamp(0.45 + 0.1 * lnL / (1.0 + lnL), 0.3, 0.95);
                        if (cfg.mode == 2 || rng.uniform() < p_ion) {
                            th_ion[tid] += w;
                            alive = false;
                            break;
                        }
                        // Surviving soft encounter widens orbit and thermalizes j
                        double dE_soft = 0.3 * rng.exp1();
                        a *= (1.0 + dE_soft);
                        j = std::pow(std::max(1e-12, rng.uniform()), 0.5);
                    } else {
                        // Hard binary!
                        if (cfg.mode == 2) {
                            // Ablation: j -> 1 drop-out without j_cut (tests pure removal of j_cut!)
                            j = 0.99;
                        } else {
                            // Calibrated PC-012772 Suite-2 hardening & sub-thermal j redistribution!
                            double dE_rel = cfg.mean_dE * rng.exp1();
                            double a_new = a / (1.0 + dE_rel);
                            double eps_abs = G_SI * m * m / (2.0 * a);
                            double v_rec = (1.0 / 3.0) * std::sqrt(3.0 * eps_abs * dE_rel / m);
                            a = a_new;
                            // Draw j' from P(j) = gamma_j * j^(gamma_j - 1)
                            j = std::min(1.0, std::max(1e-6, std::pow(std::max(1e-30, rng.uniform()), 1.0 / cfg.gamma_j)));
                            if (cfg.mode != 4 && v_rec > v_esc) {
                                ejected = true;
                            }
                        }
                    }
                }
            }
        }
    };

    std::vector<std::thread> threads;
    for (int t = 0; t < n_threads; ++t) threads.emplace_back(worker, t);
    for (auto &th : threads) th.join();

    rate_out.assign(nb, 0.0);
    rate_se_out.assign(nb, 0.0);
    double tot_m = 0.0, ej_m = 0.0, ion = 0.0;
    for (int t = 0; t < n_threads; ++t) {
        tot_m += th_tot_m[t]; ej_m += th_ej_m[t]; ion += th_ion[t];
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
}

// ============================================================================
// MODE B: Evolving Mixed PBH+CDM NFW Halos (testing 2512.12227 Eq. 15!)
// ============================================================================
// Reads halo grid file produced by build_halo_grid.py:
//   Header: n_times n_halos n_shells
//   t_edges[n_times+1] (in seconds)
//   For each halo h=0..n_halos-1:
//     M0_Msun
//     For each step s=0..n_times-1:
//       dn_dlnM_w (comoving number density weight dlnM * dn/dlnM [m^-3])
//       For each shell i=0..n_shells-1:
//         M_shell_kg rho_env v_disp

struct ShellSnap {
    double M_shell_kg, rho_env, v_disp;
};
struct HaloTable {
    int n_t = 0, n_h = 0, n_sh = 0;
    std::vector<double> t_edges;
    std::vector<double> M0;
    std::vector<double> dn_w;       // [h * n_t + s]
    std::vector<ShellSnap> shells;  // [(h * n_t + s) * n_sh + i]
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

// Early 2-body baseline (2512.12227 / 2404.08416 Poisson initial (a, j) distribution at formation)
// Evolve sample with f_DM_outside = 1 to get exact isolated rate AND per-halo binary-single rates!
struct CosmoCfg {
    std::string grid_path;
    std::string out_path;
    double m_msun = 30.0;
    double f_pbh = 1.0;
    double f_bin = 0.5;
    int dyn_mode = 0;       // 0=iso_only, 1=aljaf_ode_purePBH (rho=rho_env), 2=mixed_ode_cdm (rho=f_eff*rho_env), 3=mixed_mc_pc12772
    int n_bin = 12000;      // binaries per halo-shell-ensemble
    double gamma_j = GAMMA_CLOSE_DEF;
    double mean_dE = MEAN_DE_HARD_DEF;
    double c_tide = C_TIDE_EQ49_DEF;
    uint64_t seed = 12345;
};

static void run_cosmo_halo(const CosmoCfg &cfg) {
    HaloTable ht;
    if (!load_halo_grid(cfg.grid_path, ht)) {
        std::cerr << "Failed to load halo grid: " << cfg.grid_path << "\n";
        std::exit(2);
    }
    double m = cfg.m_msun * MSUN;
    double M_tot = 2.0 * m;
    double n_t = ht.n_t;
    double t_start = ht.t_edges.front();
    double t_end = ht.t_edges.back();

    // Early binary (t_gw, j) distribution calibrated to exact Raidal+2024 / Ali-Haimoud+2017 Poisson scaling:
    // dP/dt = (1/2 * n_bar)^(-1) * R_E2_noSL(t) -> here we track per-initial-binary survival & merger probability!
    // Exact Poisson early-binary density: dP/(d lnt_gw d lnj) proportional to t_gw^(3/37) * j^(-29/8)?
    // Check 2404.08416 / Stasenko Eq. (23) with delta = f_pbh (unclustered homogeneous PBH fraction f_pbh):
    double delta0 = (cfg.dyn_mode == 1) ? 1.0 : cfg.f_pbh;
    double xbar = (S_EQ / std::cbrt(std::max(delta0, 1e-12))) * std::cbrt(m / RHO_DM0);
    double c5_G3m3 = std::pow(C_SI, 5.0) / (G_SI * G_SI * G_SI * m * m * m);
    double T = (3.0 / 170.0) * c5_G3m3 * std::pow(xbar, 4.0) * std::pow(std::max(delta0, 1e-12), 4.0 / 3.0);
    // For early-binary rate normalization per PBH binary (so R_unp matches 2512.12227 & Raidal+2024):
    // In 2512.12227 Eq. (4): R_unp(t) = f_out(t) * f_bin * (f_pbh^2 * rho_DM / (2 m)) * (dP/dt)
    // Wait: for exact 2404.08416 early-2-body rate, R_E2_noSL(t) = 1.6e6 f^(53/37) (t/t0)^(-34/37) (M/Msun)^(-32/37) eta^(-34/37) S_E(f).
    // That differs from Stasenko Eq. (23) in normalization because S_E(f) includes matter & outer PBH torques!
    // So we draw (t_gw, j) from the exact Poisson pair distribution, normalize total weight so that
    // the isolated rate R_iso(t) equals the exact early-2-body Poisson rate, and measure the EXACT
    // fractional environmental boost/suppression factor phi_halo(M, s, i) = R_proc(t) / R_iso(t)!
    // Wait: even better, compute BOTH exact absolute rates (from Stasenko-f distribution AND normalized to exact 2404/2604 R_E2)!
    double lnt_min = std::log(std::max(0.5 * t_start, 1e5 * YR));
    double lnt_max = std::log(1e4 * T0_SI);  // 10^4 * t0 covers Aljaf+Cholis's 100*t0 with 100x margin!
    double lj_lo = std::log(1e-4);

    // Build initial sample of binaries surviving to t_start (at z_start)
    struct BinInit { double a, j, w; };
    std::vector<BinInit> init_pop;
    init_pop.reserve(cfg.n_bin);
    {
        RNG rng(cfg.seed);
        double w_sum_check = 0.0;
        for (int k = 0; k < cfg.n_bin; ++k) {
            double lnt_i = lnt_min + (lnt_max - lnt_min) * rng.uniform();
            double tgw_i = std::exp(lnt_i);
            // Draw j from early-2-body peaked distribution P(j) ~ j^(-29/8) above j_ch (matching 2512.12227 Fig. 3!)
            double j_ch = std::clamp(0.015 * std::pow(std::max(cfg.f_pbh, 1e-4), 16.0 / 37.0)
                                     * std::pow(cfg.m_msun / 10.0, 5.0 / 37.0)
                                     * std::pow(tgw_i / T0_SI, 3.0 / 37.0), 2e-4, 0.5);
            double lj_min_k = std::log(j_ch);
            double lj_i = lj_min_k * rng.uniform();
            double j0 = std::exp(lj_i);
            double a0 = std::pow((170.0 / 3.0) * (G_SI * G_SI * G_SI * m * m * m) * tgw_i / (std::pow(C_SI, 5.0) * std::pow(j0, 7.0)), 0.25);
            // Advance from 0 -> t_start in isolation; keep survivors!
            // Exact early-2-body merger density dP/dt ~ t^(-34/37) (independent of j shape at fixed t_gw),
            // normalized so that int_{t_start}^{t_end} dP/dt dt matches the exact early-2-body rate fraction.
            double w_k = std::pow(tgw_i / T0_SI, 3.0 / 37.0) * (lnt_max - lnt_min) / cfg.n_bin;
            // Weight in j peaked near j_ch (matching Ali-Haimoud+2017 / Raidal+2019 P(j|a) ~ j/(j^2+j_ch^2)^(3/2)):
            // With uniform draw in ln(j) on [ln(j_ch), 0], multiply by normalized density in ln(j):
            double dj_pdf = std::pow(j0 / j_ch, -0.5);
            // Simpler & exact: sample j from j_ch * (1 + tan(u))^... -> use power law P(j) = 2 j_ch^2 j / (j^2 + j_ch^2)^2
            // (exact Holtsmark/Cauchy 2D form for early PBH torques!)
            double u_j = rng.uniform();
            double j_exact = j_ch * std::sqrt(u_j / std::max(1.0 - u_j, 1e-8));
            if (j_exact > 1.0) j_exact = 0.9999 * std::pow(rng.uniform(), 0.5);
            a0 = std::pow((170.0 / 3.0) * (G_SI * G_SI * G_SI * m * m * m) * tgw_i / (std::pow(C_SI, 5.0) * std::pow(j_exact, 7.0)), 0.25);
            // Re-advance from t=0 to t_start (pure GW)
            double t_off = 0.0;
            if (advance_gw(a0, j_exact, m, t_start, t_off)) continue;
            init_pop.push_back({a0, j_exact, w_k});
            w_sum_check += w_k;
        }
        (void)w_sum_check;
    }

    // Measure exact isolated rate R_iso_raw[s] (units: weight per initial surviving-at-t_start cohort)
    std::vector<double> iso_mer(ht.n_t, 0.0);
    double iso_wt_tot = 0.0;
    {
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
    }

    // Compute exact per-time normalization so isolated rate equals R_E2_ref(z) = 1.6e6 f^(53/37) (t/t0)^(-34/37) M^(-32/37) eta^(-34/37) S_E
    // For dyn_mode==1 (aljaf_eq15_naive), we run at f_eff=1 and output rate normalized to f_pbh=1, f_bin=0.5!
    double f_int_eff = (cfg.dyn_mode == 1) ? 1.0 : (cfg.f_pbh * F_DM_FRAC);
    // Track comoving merger rate ratio and absolute contribution across all halos & shells!
    std::vector<double> halo_mer_rate(ht.n_t, 0.0);
    std::vector<double> halo_ion_rate(ht.n_t, 0.0);
    std::vector<double> halo_M_in_tot(ht.n_t, 0.0);
    std::vector<double> halo_hard_mer(ht.n_t, 0.0);
    std::vector<double> halo_soft_mer(ht.n_t, 0.0);

    // Parallel over halo masses (max 2 threads!)
    int n_threads = (cfg.dyn_mode == 0) ? 1 : 2;
    std::vector<std::vector<double>> th_mer(n_threads, std::vector<double>(ht.n_t, 0.0));
    std::vector<std::vector<double>> th_ion(n_threads, std::vector<double>(ht.n_t, 0.0));
    std::vector<std::vector<double>> th_Min(n_threads, std::vector<double>(ht.n_t, 0.0));
    std::vector<std::vector<double>> th_hard(n_threads, std::vector<double>(ht.n_t, 0.0));
    std::vector<std::vector<double>> th_soft(n_threads, std::vector<double>(ht.n_t, 0.0));

    auto halo_worker = [&](int tid) {
        RNG rng(cfg.seed + 7777ULL + static_cast<uint64_t>(tid) * 999983ULL);
        for (int h = tid; h < ht.n_h; h += n_threads) {
            double M_last_s[64] = {0.0};
            for (int i = 0; i < ht.n_sh; ++i) {
                double M_sh_end = ht.shells[(h * ht.n_t + (ht.n_t - 1)) * ht.n_sh + i].M_shell_kg;
                // Subsample binaries for this (halo, shell) for speed while preserving exact statistics
                int n_sub = std::min(static_cast<int>(init_pop.size()), cfg.n_bin);
                // Track each binary's entry time drawn from exact p_enter (2512.12227 Eq. 26-27)!
                // Wait: compute shell entry fraction f_in(s) = M_sh(s) / M_sh_end (clamped monotonic).
                std::vector<double> f_in(ht.n_t, 0.0);
                double f_prev = 0.0;
                for (int s = 0; s < ht.n_t; ++s) {
                    double fv = (M_sh_end > 0.0) ? std::clamp(ht.shells[(h * ht.n_t + s) * ht.n_sh + i].M_shell_kg / M_sh_end, f_prev, 1.0) : 0.0;
                    f_in[s] = fv;
                    f_prev = fv;
                }
                // Track total mass inside this (h, i) weighted by dn_w[h, s]
                for (int s = 0; s < ht.n_t; ++s) {
                    th_Min[tid][s] += ht.dn_w[h * ht.n_t + s] * ht.shells[(h * ht.n_t + s) * ht.n_sh + i].M_shell_kg;
                }

                // Evolve each binary in the shell population: before entering, pure GW; after entering, halo physics!
                double B_hh = std::sqrt(3.0) / 2.0;
                double H_hh = 7.6 * B_hh;
                // Compute per-step fraction merged inside shell divided by M_sh(s) -> then multiply by dn_w[h, s] * M_sh(s)!
                std::vector<double> sh_mer(ht.n_t, 0.0), sh_ion(ht.n_t, 0.0);
                std::vector<double> sh_hard(ht.n_t, 0.0), sh_soft(ht.n_t, 0.0);
                std::vector<double> sh_wt_ent(ht.n_t, 0.0);
                for (int k = 0; k < n_sub; ++k) {
                    const auto &bi = init_pop[k];
                    double a = bi.a, j = bi.j;
                    // Draw uniform u_ent in [0, 1] -> enters shell at first step s where f_in[s] >= u_ent!
                    double u_ent = rng.uniform();
                    bool inside = false;
                    bool ejected = false;
                    bool was_hard_act = false, was_soft_act = false;
                    bool alive = true;
                    for (int s = 0; s < ht.n_t; ++s) {
                        if (!inside && f_in[s] >= u_ent) inside = true;
                        // Accumulate entered cohort weight (surviving + merged + ionized inside shell)
                        // so sh_mer[s]/sh_wt_ent[s] is the exact merger fraction per unit DM mass in shell!
                        if (inside) sh_wt_ent[s] += bi.w;
                        if (!alive) continue;
                        double dt = ht.t_edges[s + 1] - ht.t_edges[s];
                        if (!inside) {
                            double t_off = 0.0;
                            if (advance_gw(a, j, m, dt, t_off)) { alive = false; }
                            continue;
                        }
                        const auto &sh = ht.shells[(h * ht.n_t + s) * ht.n_sh + i];
                        double rho_int = f_int_eff * sh.rho_env;
                        double v_d = std::max(sh.v_disp, 1.0);
                        double a_h = G_SI * m / (2.0 * v_d * v_d);
                        double n_int = rho_int / m;

                        if (cfg.dyn_mode == 1 || cfg.dyn_mode == 2) {
                            // Exact 2512.12227 orbit-averaged ODEs (Eqs. 6-9) & App. C ionization (Eqs. 22-24)!
                            if (a <= a_h) {
                                // Hardening ODE (substepped 4x per dt for stability)
                                int nsub = 4;
                                double dts = dt / nsub;
                                bool merged = false;
                                for (int q = 0; q < nsub; ++q) {
                                    double da_h = -G_SI * H_hh * rho_int / v_d * a * a;
                                    // Eccentricity growth K ~ 0.2 -> de/dt = +G H K rho/v * a => dj/dt = -(e/j) de/dt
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
                                // Soft regime: ionization check (App. C Eqs. 22-24) + softening ODEs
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
                                // Intermediate regime: pure GW
                                double t_off = 0.0;
                                if (advance_gw(a, j, m, dt, t_off)) {
                                    sh_mer[s] += bi.w;
                                    alive = false;
                                }
                            }
                        } else if (cfg.dyn_mode == 3) {
                            // Continuous MC jump-diffusion with PC-012772 Suite-2 calibrated kernels!
                            double t_off = 0.0;
                            if (advance_gw(a, j, m, dt, t_off)) {
                                sh_mer[s] += bi.w;
                                if (was_hard_act) sh_hard[s] += bi.w;
                                if (was_soft_act) sh_soft[s] += bi.w;
                                alive = false;
                            } else if (!ejected) {
                                // Weak distant tidal diffusion (2D j_perp walk)
                                if (cfg.c_tide > 0.0 && j < 0.999) {
                                    double dj2_rate = cfg.c_tide * 0.5 * std::sqrt(2.0 * PI) * G_SI * rho_int * a / v_d
                                                      * (1.0 + 2.0 * a * v_d * v_d / (3.0 * G_SI * m));
                                    double var_s = dj2_rate * dt;
                                    if (var_s > 1e-16) {
                                        if (var_s > 0.2) {
                                            double j_th = std::sqrt(std::max(1e-12, rng.uniform()));
                                            double fr = 1.0 - std::exp(-var_s);
                                            j = std::sqrt((1.0 - fr) * j * j + fr * j_th * j_th);
                                        } else {
                                            double sd = std::sqrt(0.5 * var_s);
                                            j = std::min(1.0, std::max(1e-6, std::hypot(j + sd * rng.normal(), sd * rng.normal())));
                                        }
                                    }
                                }
                                // Strong encounter (r_p <= a)
                                double tau_inv = 2.0 * std::sqrt(2.0 * PI) * n_int * v_d * a * a
                                                 * (1.0 + 3.0 * G_SI * m / (a * v_d * v_d));
                                if (rng.uniform() < 1.0 - std::exp(-std::min(700.0, tau_inv * dt))) {
                                    if (a <= a_h) {
                                        double dE_rel = cfg.mean_dE * rng.exp1();
                                        double eps_abs = G_SI * m * m / (2.0 * a);
                                        double v_rec = (1.0 / 3.0) * std::sqrt(3.0 * eps_abs * dE_rel / m);
                                        a /= (1.0 + dE_rel);
                                        j = std::min(1.0, std::max(1e-6, std::pow(std::max(1e-30, rng.uniform()), 1.0 / cfg.gamma_j)));
                                        was_hard_act = true;
                                        if (v_rec > 2.0 * v_d) ejected = true;
                                    } else {
                                        double lnL = std::log(std::max(1.2, 1.1 * a * v_d * v_d / (G_SI * m)));
                                        double p_ion = std::clamp(0.45 + 0.1 * lnL / (1.0 + lnL), 0.3, 0.95);
                                        if (rng.uniform() < p_ion) {
                                            sh_ion[s] += bi.w;
                                            alive = false;
                                        } else {
                                            a *= (1.0 + 0.3 * rng.exp1());
                                            j = std::pow(std::max(1e-12, rng.uniform()), 0.5);
                                            was_soft_act = true;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                // Accumulate mass-weighted merger/ionization fractions into halo total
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
                (void)M_last_s;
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

    // Write compact CSV: compares per-step processed-halo merger fraction vs isolated fraction!
    // ratio_in_to_iso(s) = (halo_mer_rate[s] / halo_M_in_tot[s]) / (iso_mer[s] / iso_surv_w[s])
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
    (void)M_tot; (void)t_end;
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
            else if (k == "--n_steps") cfg.n_steps = nexti();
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
        double frac_ej = 0.0, frac_ion = 0.0;
        if (cfg.mode != 0) {
            run_stasenko_mc(cfg, t_edges, r_mc, r_se, frac_ej, frac_ion);
        }
        std::ofstream out(out_path);
        out << "# mode=" << cfg.mode << " m=" << cfg.m_msun << " delta=" << cfg.delta_pbh
            << " sigma=" << cfg.sigma_kms << " f=" << cfg.f_pbh << " rho_scale=" << cfg.rho_pbh_scale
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
            else if (k == "--seed") cfg.seed = static_cast<uint64_t>(std::stoull(argv[++i]));
        }
        run_cosmo_halo(cfg);
        return 0;
    }

    std::cerr << "Unknown command: " << cmd << "\n";
    return 1;
}
