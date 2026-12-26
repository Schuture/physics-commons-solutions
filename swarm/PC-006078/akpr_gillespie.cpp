// Exact Gillespie CTMC + Importance-Sampled Extrinsic Protein Covariation
// for Adaptive Kinetic Proofreading (AKPR, Francois et al. 2013 PNAS PMC3593884).
//
// Compile: g++ -O3 -std=c++20 -march=native -o .tmp/PC-006078/akpr_gillespie submission/PC-006078/akpr_gillespie.cpp
// Run: OMP_NUM_THREADS=1 ... ./.tmp/PC-006078/akpr_gillespie

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

struct Params {
    int N = 5;
    int R_tot = 30000;
    double kappa = 1e-4;
    double phi0 = 0.09;
    double b0 = 0.04;
    double K_on = 0.2;
    double C_S = 500.0;
    double gamma = 1.2e-6;
    double S_T0 = 600000.0;
};

struct TrajResult {
    double cn_mean;      // exact time-averaged (1/T) \int_0^T C_N(t) dt
    double t_first_on;   // first time cumulative \int_0^t C_N dt >= K_on * T (-1 if never)
    int activated;       // 1 if cn_mean >= K_on
};

// Fast xoshiro256** PRNG
struct Rng {
    uint64_t s[4];
    explicit Rng(uint64_t seed) {
        for (int i = 0; i < 4; ++i) {
            seed += 0x9e3779b97f4a7c15ULL;
            uint64_t z = seed;
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
        }
    }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next_u64() {
        uint64_t res = rotl(s[1] * 5, 7) * 9;
        uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return res;
    }
    inline double u01() {
        return (next_u64() >> 11) * (1.0 / 9007199254740992.0);
    }
    inline double normal() {
        double u1 = std::max(1e-16, u01());
        double u2 = u01();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(6.28318530717958647692 * u2);
    }
};

// Exact Gillespie CTMC of AKPR for a single cell with (phi, S_T).
// If k_S <= 0: quasistatic SHP-1 S = S_T * c[1] / (c[1] + C_S) (Francois 2013).
// If k_S > 0: dynamic SHP-1 dS/dt = k_S * (S_T * c[1]/(c[1]+C_S) - S) updated exactly over each dt.
TrajResult run_gillespie_akpr(const Params& p, int L, double tau,
                              double phi, double S_T, double T,
                              Rng& rng, double k_S = -1.0) {
    const int N = p.N;
    const double nu = 1.0 / tau;
    int c[10] = {0};
    int c_tot = 0;
    double S = 0.0;
    double t = 0.0;
    double int_cn = 0.0;
    const double thresh_int = p.K_on * T;
    double t_first = -1.0;

    while (t < T) {
        if (k_S <= 0.0) {
            S = (S_T > 0.0 && c[1] > 0) ? (S_T * c[1] / (c[1] + p.C_S)) : 0.0;
        }
        const double beta = p.b0 + p.gamma * S;
        const int R_free = p.R_tot - c_tot;
        const int L_free = L - c_tot;
        const double a_bind = p.kappa * static_cast<double>(R_free) * static_cast<double>(L_free);
        const double a_unbind = nu * static_cast<double>(c_tot);

        // Sum of c[0..N-1] and c[1..N]
        const int sum_fwd = c_tot - c[N];
        const int sum_bwd = c_tot - c[0];
        const double a_fwd = phi * static_cast<double>(sum_fwd);
        const double a_bwd = beta * static_cast<double>(sum_bwd);
        const double a_tot = a_bind + a_unbind + a_fwd + a_bwd;

        if (a_tot <= 0.0) {
            double dt = T - t;
            if (c[N] > 0) {
                if (t_first < 0.0 && int_cn + c[N] * dt >= thresh_int) {
                    t_first = t + (thresh_int - int_cn) / c[N];
                }
                int_cn += c[N] * dt;
            }
            break;
        }

        double u1 = std::max(1e-16, rng.u01());
        double dt = -std::log(u1) / a_tot;
        if (t + dt >= T) {
            double rem = T - t;
            if (c[N] > 0) {
                if (t_first < 0.0 && int_cn + c[N] * rem >= thresh_int) {
                    t_first = t + (thresh_int - int_cn) / c[N];
                }
                int_cn += c[N] * rem;
            }
            break;
        }

        if (c[N] > 0) {
            if (t_first < 0.0 && int_cn + c[N] * dt >= thresh_int) {
                t_first = t + (thresh_int - int_cn) / c[N];
            }
            int_cn += c[N] * dt;
        }
        t += dt;

        if (k_S > 0.0) {
            double S_eq = (S_T > 0.0 && c[1] > 0) ? (S_T * c[1] / (c[1] + p.C_S)) : 0.0;
            S = S_eq + (S - S_eq) * std::exp(-k_S * dt);
        }

        double r = rng.u01() * a_tot;
        if (r < a_bind) {
            c[0]++;
            c_tot++;
        } else if ((r -= a_bind) < a_unbind) {
            // Choose state i proportional to c[i]
            double target = r / nu;
            int acc = 0;
            for (int i = 0; i <= N; ++i) {
                acc += c[i];
                if (target < acc || i == N) {
                    c[i]--;
                    c_tot--;
                    break;
                }
            }
        } else if ((r -= a_unbind) < a_fwd) {
            double target = r / phi;
            int acc = 0;
            for (int i = 0; i < N; ++i) {
                acc += c[i];
                if (target < acc || i == N - 1) {
                    c[i]--;
                    c[i + 1]++;
                    break;
                }
            }
        } else {
            r -= a_fwd;
            double target = r / beta;
            int acc = 0;
            for (int i = 1; i <= N; ++i) {
                acc += c[i];
                if (target < acc || i == N) {
                    c[i]--;
                    c[i - 1]++;
                    break;
                }
            }
        }
    }

    double cn_mean = int_cn / T;
    return TrajResult{cn_mean, t_first, (cn_mean >= p.K_on) ? 1 : 0};
}

struct StatResult {
    double mean_p;
    double se_p;
    double mean_cn;
    double q50_cn;
    double q90_cn;
    double q99_cn;
    double mean_t_on;
    double ess_frac;
    double ess_abs;
    int n_hits;
};

// Run N_traj trajectories either directly (w_origin=1.0) or via 2-component defensive mixture IS:
//   q(z) = w_origin * N(0, I_2) + (1 - w_origin) * N((z1_tilt, z2_tilt), prop_scale^2 I_2).
// Because q(z) >= w_origin * p(z) everywhere, the likelihood ratio p(z)/q(z) <= 1/w_origin is
// strictly bounded, preventing ESS collapse even when intrinsic noise shifts the bulk near origin!
StatResult run_population_akpr(const Params& p, int L, double tau, double T,
                               double sx, double sy, double rho, bool mean_norm,
                               int N_traj, uint64_t seed,
                               double z1_tilt = 0.0, double z2_tilt = 0.0, double prop_scale = 1.0,
                               double k_S = -1.0,
                               std::vector<double>* out_cn = nullptr,
                               double w_origin = 0.0) {
    Rng rng(seed);
    const double mu_x = mean_norm ? (-0.5 * sx * sx) : 0.0;
    const double mu_y = mean_norm ? (-0.5 * sy * sy) : 0.0;
    const double s_cond = sx * std::sqrt(std::max(0.0, 1.0 - rho * rho));
    const bool use_is = (z1_tilt != 0.0 || z2_tilt != 0.0 || prop_scale != 1.0);
    const double inv_s2 = 1.0 / (prop_scale * prop_scale);

    std::vector<double> w_act(N_traj, 0.0);
    std::vector<double> cns(N_traj, 0.0);
    double sum_w_cn = 0.0;
    double sum_t_on = 0.0;
    int n_on = 0;
    int n_hits = 0;

    for (int i = 0; i < N_traj; ++i) {
        double z1, z2;
        if (!use_is) {
            z1 = rng.normal();
            z2 = rng.normal();
        } else if (w_origin > 0.0 && rng.u01() < w_origin) {
            z1 = rng.normal();
            z2 = rng.normal();
        } else {
            z1 = z1_tilt + prop_scale * rng.normal();
            z2 = z2_tilt + prop_scale * rng.normal();
        }
        double u = mu_x + rho * sx * z1 + s_cond * z2;
        double v = mu_y + sy * z1;
        double phi = p.phi0 * std::exp(u);
        double S_T = p.S_T0 * std::exp(v);

        TrajResult tr = run_gillespie_akpr(p, L, tau, phi, S_T, T, rng, k_S);
        double w = 1.0;
        if (use_is) {
            double r2_p = z1 * z1 + z2 * z2;
            double d1 = z1 - z1_tilt, d2 = z2 - z2_tilt;
            double r2_t = (d1 * d1 + d2 * d2) * inv_s2;
            // Exact ratio p(z) / q(z) where common (2*pi)^-1 cancels:
            // p_unnorm = exp(-0.5*r2_p), q_unnorm = w_origin*exp(-0.5*r2_p) + (1-w_origin)*inv_s2*exp(-0.5*r2_t)
            double log_ratio_t = 0.5 * (r2_p - r2_t);
            double denom = w_origin + (1.0 - w_origin) * inv_s2 * std::exp(std::clamp(log_ratio_t, -700.0, 700.0));
            w = 1.0 / denom;
        }
        if (tr.activated) n_hits++;
        w_act[i] = tr.activated ? w : 0.0;
        cns[i] = tr.cn_mean;
        sum_w_cn += w * tr.cn_mean;
        if (tr.activated && tr.t_first_on >= 0.0) {
            sum_t_on += tr.t_first_on;
            n_on++;
        }
    }

    double mean_p = 0.0;
    for (double x : w_act) mean_p += x;
    mean_p /= N_traj;
    double var_p = 0.0;
    for (double x : w_act) {
        double d = x - mean_p;
        var_p += d * d;
    }
    double se_p = std::sqrt(var_p / (static_cast<double>(N_traj) * (N_traj - 1)));

    // Effective sample size among hits: ESS = (sum w_hit)^2 / sum w_hit^2
    double sw = 0.0, sw2 = 0.0;
    for (double x : w_act) { sw += x; sw2 += x * x; }
    double ess_abs = (sw2 > 0.0) ? ((sw * sw) / sw2) : 0.0;
    double ess_frac = ess_abs / N_traj;

    if (out_cn) *out_cn = cns;
    std::vector<double> cns_sorted = cns;
    std::sort(cns_sorted.begin(), cns_sorted.end());
    auto qval = [&](double q) {
        size_t idx = std::min(cns_sorted.size() - 1, static_cast<size_t>(q * cns_sorted.size()));
        return cns_sorted[idx];
    };

    return StatResult{
        mean_p, se_p, sum_w_cn / N_traj,
        qval(0.50), qval(0.90), qval(0.99),
        (n_on > 0) ? (sum_t_on / n_on) : -1.0,
        ess_frac, ess_abs, n_hits
    };
}

int main() {
    Params p;
    const double sx = std::sqrt(std::log(1.0 + 0.32 * 0.32));
    const double sy = std::sqrt(std::log(1.0 + 0.62 * 0.62));
    const double rho_exp = 0.40 * sy / sx; // 0.73007...
    const double T_ref = 100.0;            // matches Francois 2013 (20s / 100s = 0.2 = K_on)

    std::ofstream jf("data/akpr_gillespie_results.json");
    jf << std::setprecision(10);
    jf << "{\n";

    // -------------------------------------------------------------------------
    // 1. Benchmark: Fixed-WT intrinsic noise dose-response (Francois 2013 Fig 4A)
    //    + Correlated vs Uncorrelated OT-1 extrinsic+intrinsic dose-response
    // -------------------------------------------------------------------------
    std::cout << "=== 1. Dose-Response Curves (tau=10s, T=100s) ===\n";
    jf << "  \"agonist_dose_response_tau10\": [\n";
    std::vector<int> L_list = {1, 3, 10, 20, 30, 100, 300, 1000, 3000, 10000};
    for (size_t idx = 0; idx < L_list.size(); ++idx) {
        int L = L_list[idx];
        int nt = (L <= 300) ? 4000 : ((L <= 1000) ? 2000 : ((L <= 3000) ? 1000 : 500));
        auto r_wt  = run_population_akpr(p, L, 10.0, T_ref, 0.0, 0.0, 0.0, true, nt, 1000 + idx);
        auto r_cor = run_population_akpr(p, L, 10.0, T_ref, sx, sy, rho_exp, true, nt, 2000 + idx);
        auto r_unc = run_population_akpr(p, L, 10.0, T_ref, sx, sy, 0.0, true, nt, 3000 + idx);
        std::cout << "  L=" << std::setw(5) << L
                  << " | WT_intr=" << std::fixed << std::setprecision(4) << r_wt.mean_p
                  << " (t=" << std::setprecision(1) << r_wt.mean_t_on << "s)"
                  << " | OT1_corr=" << std::setprecision(4) << r_cor.mean_p
                  << " | OT1_unc=" << r_unc.mean_p << "\n";
        jf << "    {\"L\": " << L << ", \"N_traj\": " << nt
           << ", \"WT_p\": " << r_wt.mean_p << ", \"WT_se\": " << r_wt.se_p << ", \"WT_ton\": " << r_wt.mean_t_on
           << ", \"corr_p\": " << r_cor.mean_p << ", \"corr_se\": " << r_cor.se_p << ", \"corr_q50_cn\": " << r_cor.q50_cn
           << ", \"unc_p\": " << r_unc.mean_p << ", \"unc_se\": " << r_unc.se_p << ", \"unc_q50_cn\": " << r_unc.q50_cn
           << "}" << (idx + 1 < L_list.size() ? "," : "") << "\n";
    }
    jf << "  ],\n";

    // -------------------------------------------------------------------------
    // 2. Weak Self-Ligand Stochastic Tails (L=10^4 & L=10^5, tau=1.5..3.0s)
    //    Comparing: Pure Intrinsic (WT), Correlated OT-1 (rho=0.73), Uncorrelated (rho=0),
    //    and Near-Perfect Covariation (rho=0.98) -> exposes intrinsic noise floor!
    // -------------------------------------------------------------------------
    std::cout << "\n=== 2. Weak Self-Ligand Stochastic Tails (Direct + Importance Sampling) ===\n";
    jf << "  \"self_stochastic_tails\": [\n";
    struct SelfCase {
        std::string label;
        int L;
        double tau;
        double rho;
        double sx_use;
        double sy_use;
        int nt;
        double z1_tilt;
        double z2_tilt;
        double prop_scale;
        double w_origin;
    };
    // 2-component defensive mixture IS (w_origin > 0) bounds weights <= 1/w_origin everywhere,
    // guaranteeing high ESS even when intrinsic molecular noise dominates near the origin!
    std::vector<SelfCase> scases = {
        // L=10^4, tau=3s: direct MC + defensive mixture IS cross-check
        {"L1e4_tau3_WT_intr",       10000, 3.0, 0.0,     0.0, 0.0, 2000, 0.0,  0.0, 1.0,  0.0},
        {"L1e4_tau3_OT1_corr_dir",  10000, 3.0, rho_exp, sx,  sy,  1500, 0.0,  0.0, 1.0,  0.0},
        {"L1e4_tau3_OT1_corr_IS",   10000, 3.0, rho_exp, sx,  sy,  1500, -0.7, 1.3, 1.25, 0.30},
        {"L1e4_tau3_OT1_unc_dir",   10000, 3.0, 0.0,     sx,  sy,  1500, 0.0,  0.0, 1.0,  0.0},
        {"L1e4_tau3_OT1_unc_IS",    10000, 3.0, 0.0,     sx,  sy,  1500, -0.9, 1.0, 1.25, 0.30},
        {"L1e4_tau3_rho98_dir",     10000, 3.0, 0.98,    sx,  sy,  2000, 0.0,  0.0, 1.0,  0.0},
        // L=10^4, tau=2.5s: direct WT + defensive mixture IS with high ESS
        {"L1e4_tau2.5_WT_intr",     10000, 2.5, 0.0,     0.0, 0.0, 3000, 0.0,  0.0, 1.0,  0.0},
        {"L1e4_tau2.5_OT1_corr_IS", 10000, 2.5, rho_exp, sx,  sy,  1500, -0.7, 1.7, 1.3,  0.25},
        {"L1e4_tau2.5_OT1_unc_IS",  10000, 2.5, 0.0,     sx,  sy,  1500, -1.2, 1.3, 1.3,  0.25},
        {"L1e4_tau2.5_rho98_mixIS", 10000, 2.5, 0.98,    sx,  sy,  3000, -0.3, 1.5, 1.3,  0.60},
        // L=10^4, tau=2.0s: direct WT (5000 trajs) + defensive mixture IS
        {"L1e4_tau2.0_WT_intr",     10000, 2.0, 0.0,     0.0, 0.0, 5000, 0.0,  0.0, 1.0,  0.0},
        {"L1e4_tau2.0_OT1_corr_IS", 10000, 2.0, rho_exp, sx,  sy,  2000, -0.8, 2.1, 1.3,  0.25},
        {"L1e4_tau2.0_OT1_unc_IS",  10000, 2.0, 0.0,     sx,  sy,  2000, -1.5, 1.7, 1.3,  0.25},
        {"L1e4_tau2.0_rho98_mixIS", 10000, 2.0, 0.98,    sx,  sy,  5000, -0.3, 1.8, 1.3,  0.70},
        // L=10^4, tau=1.5s: deep tail via defensive mixture IS (high ESS)
        {"L1e4_tau1.5_OT1_corr_IS", 10000, 1.5, rho_exp, sx,  sy,  2500, -0.8, 2.7, 1.3,  0.20},
        {"L1e4_tau1.5_OT1_unc_IS",  10000, 1.5, 0.0,     sx,  sy,  2000, -1.7, 2.2, 1.3,  0.20},
        // L=10^5, tau=3.0s & tau=2.0s (exact Gillespie verification at high density)
        {"L1e5_tau3.0_OT1_corr_dir",100000,3.0, rho_exp, sx,  sy,   300, 0.0,  0.0, 1.0,  0.0},
        {"L1e5_tau3.0_OT1_unc_dir",100000, 3.0, 0.0,     sx,  sy,   300, 0.0,  0.0, 1.0,  0.0},
        {"L1e5_tau2.0_OT1_corr_IS",100000, 2.0, rho_exp, sx,  sy,   500, -0.6, 1.5, 1.25, 0.25},
        {"L1e5_tau2.0_OT1_unc_IS", 100000, 2.0, 0.0,     sx,  sy,   500, -1.2, 1.2, 1.25, 0.25},
    };
    for (size_t i = 0; i < scases.size(); ++i) {
        const auto& c = scases[i];
        auto r = run_population_akpr(p, c.L, c.tau, T_ref, c.sx_use, c.sy_use, c.rho,
                                     true, c.nt, 5000 + i * 17,
                                     c.z1_tilt, c.z2_tilt, c.prop_scale, -1.0, nullptr, c.w_origin);
        std::cout << "  " << std::setw(26) << c.label
                  << " | P_FP=" << std::scientific << std::setprecision(4) << r.mean_p
                  << " +/- " << std::setprecision(2) << r.se_p
                  << " | hits=" << std::setw(4) << r.n_hits
                  << " | ESS=" << std::fixed << std::setprecision(1) << r.ess_abs
                  << " (frac=" << std::setprecision(3) << r.ess_frac << ")\n";
        jf << "    {\"label\": \"" << c.label << "\", \"L\": " << c.L << ", \"tau\": " << c.tau
           << ", \"rho\": " << c.rho << ", \"N_traj\": " << c.nt
           << ", \"z1_tilt\": " << c.z1_tilt << ", \"z2_tilt\": " << c.z2_tilt
           << ", \"w_origin\": " << c.w_origin
           << ", \"P_FP\": " << r.mean_p << ", \"se\": " << r.se_p
           << ", \"mean_cn\": " << r.mean_cn << ", \"n_hits\": " << r.n_hits
           << ", \"ess_abs\": " << r.ess_abs << ", \"ess_frac\": " << r.ess_frac
           << "}" << (i + 1 < scases.size() ? "," : "") << "\n";
    }
    jf << "  ],\n";

    // -------------------------------------------------------------------------
    // 3. Convergence & Window / Dynamic-SHP1 Sensitivity Checks
    //    (N_traj: 1000 -> 20000; T: 100, 200, 300, 600s; dynamic SHP-1 tau_S=5s, 20s)
    // -------------------------------------------------------------------------
    std::cout << "\n=== 3. Convergence (N_traj, Window T, Quasistatic vs Dynamic SHP-1) ===\n";
    jf << "  \"convergence\": {\n";
    jf << "    \"N_traj_sweep_L30_tau10_corr\": [\n";
    std::vector<int> nt_list = {1000, 4000, 10000, 20000};
    for (size_t i = 0; i < nt_list.size(); ++i) {
        auto r = run_population_akpr(p, 30, 10.0, T_ref, sx, sy, rho_exp, true, nt_list[i], 9000 + i);
        std::cout << "  N_traj=" << std::setw(5) << nt_list[i]
                  << " -> P_TP(30, 10s, corr)=" << std::fixed << std::setprecision(5) << r.mean_p
                  << " +/- " << r.se_p << "\n";
        jf << "      {\"N_traj\": " << nt_list[i] << ", \"P_TP\": " << r.mean_p << ", \"se\": " << r.se_p << "}"
           << (i + 1 < nt_list.size() ? "," : "") << "\n";
    }
    jf << "    ],\n";

    jf << "    \"N_traj_sweep_L1e4_tau3_corr\": [\n";
    std::vector<int> nt_self = {500, 1000, 2000, 4000};
    for (size_t i = 0; i < nt_self.size(); ++i) {
        auto r = run_population_akpr(p, 10000, 3.0, T_ref, sx, sy, rho_exp, true, nt_self[i], 9100 + i);
        std::cout << "  N_traj=" << std::setw(5) << nt_self[i]
                  << " -> P_FP(1e4, 3s, corr)=" << std::fixed << std::setprecision(5) << r.mean_p
                  << " +/- " << r.se_p << "\n";
        jf << "      {\"N_traj\": " << nt_self[i] << ", \"P_FP\": " << r.mean_p << ", \"se\": " << r.se_p << "}"
           << (i + 1 < nt_self.size() ? "," : "") << "\n";
    }
    jf << "    ],\n";

    jf << "    \"window_T_sweep_L1e4_tau3_corr\": [\n";
    std::vector<double> T_list = {50.0, 100.0, 200.0, 300.0, 600.0};
    for (size_t i = 0; i < T_list.size(); ++i) {
        int nt_t = (T_list[i] <= 200.0) ? 800 : 400;
        auto r_c = run_population_akpr(p, 10000, 3.0, T_list[i], sx, sy, rho_exp, true, nt_t, 9500 + i);
        auto r_w = run_population_akpr(p, 10000, 3.0, T_list[i], 0.0, 0.0, 0.0, true, nt_t, 9600 + i);
        std::cout << "  T=" << std::setw(5) << T_list[i] << "s"
                  << " -> P_FP(corr)=" << std::fixed << std::setprecision(5) << r_c.mean_p
                  << " +/- " << r_c.se_p << " | WT_intr=" << r_w.mean_p << " +/- " << r_w.se_p << "\n";
        jf << "      {\"T\": " << T_list[i] << ", \"N_traj\": " << nt_t << ", \"P_FP_corr\": " << r_c.mean_p << ", \"se_corr\": " << r_c.se_p
           << ", \"P_FP_WT_intr\": " << r_w.mean_p << ", \"se_WT\": " << r_w.se_p << "}"
           << (i + 1 < T_list.size() ? "," : "") << "\n";
    }
    jf << "    ],\n";

    jf << "    \"dynamic_SHP1_check_L1e4_tau3_corr\": [\n";
    std::vector<double> kS_list = {-1.0, 1.0, 0.2, 0.05}; // QS, tau_S=1s, 5s, 20s
    for (size_t i = 0; i < kS_list.size(); ++i) {
        auto r_c = run_population_akpr(p, 10000, 3.0, T_ref, sx, sy, rho_exp, true, 800, 9800 + i, 0.0, 0.0, 1.0, kS_list[i]);
        std::cout << "  k_S=" << std::setw(5) << kS_list[i]
                  << " -> P_FP(1e4, 3s, corr)=" << std::fixed << std::setprecision(5) << r_c.mean_p
                  << " +/- " << r_c.se_p << "\n";
        jf << "      {\"k_S\": " << kS_list[i] << ", \"P_FP_corr\": " << r_c.mean_p << ", \"se_corr\": " << r_c.se_p << "}"
           << (i + 1 < kS_list.size() ? "," : "") << "\n";
    }
    jf << "    ]\n";
    jf << "  },\n";

    // -------------------------------------------------------------------------
    // 4. Full Response Distribution Quantiles & Histogram of C_N_bar(T=100s)
    //    for L=30 (tau=10s), L=10^4 (tau=3s), L=10^4 (tau=5s)
    // -------------------------------------------------------------------------
    jf << "  \"response_distributions\": [\n";
    struct DistCase { std::string name; int L; double tau; double rho; double sx_u; double sy_u; };
    std::vector<DistCase> dcases = {
        {"ag_L30_tau10_WT_intr",  30,    10.0, 0.0,     0.0, 0.0},
        {"ag_L30_tau10_OT1_corr", 30,    10.0, rho_exp, sx,  sy},
        {"ag_L30_tau10_OT1_unc",  30,    10.0, 0.0,     sx,  sy},
        {"int_L1e3_tau5_OT1_corr",1000,  5.0,  rho_exp, sx,  sy},
        {"int_L1e3_tau5_OT1_unc", 1000,  5.0,  0.0,     sx,  sy},
        {"self_L1e4_tau3_OT1_corr",10000,3.0,  rho_exp, sx,  sy},
        {"self_L1e4_tau3_OT1_unc", 10000,3.0,  0.0,     sx,  sy},
    };
    for (size_t i = 0; i < dcases.size(); ++i) {
        const auto& dc = dcases[i];
        std::vector<double> cns;
        int n_dist = (dc.L <= 1000) ? 5000 : 1200;
        auto r = run_population_akpr(p, dc.L, dc.tau, T_ref, dc.sx_u, dc.sy_u, dc.rho, true, n_dist, 12000 + i, 0, 0, 1.0, -1.0, &cns);
        std::sort(cns.begin(), cns.end());
        auto q = [&](double p_) { return cns[std::min(cns.size()-1, static_cast<size_t>(p_ * cns.size()))]; };
        jf << "    {\"name\": \"" << dc.name << "\", \"L\": " << dc.L << ", \"tau\": " << dc.tau
           << ", \"P_act\": " << r.mean_p << ", \"se\": " << r.se_p
           << ", \"mean\": " << r.mean_cn
           << ", \"q10\": " << q(0.10) << ", \"q25\": " << q(0.25) << ", \"q50\": " << q(0.50)
           << ", \"q75\": " << q(0.75) << ", \"q90\": " << q(0.90) << ", \"q95\": " << q(0.95)
           << ", \"q99\": " << q(0.99) << ", \"q995\": " << q(0.995) << "}"
           << (i + 1 < dcases.size() ? "," : "") << "\n";
    }
    jf << "  ]\n";
    jf << "}\n";
    jf.close();
    std::cout << "\nSaved akpr_gillespie_results.json cleanly.\n";
    return 0;
}
