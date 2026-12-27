// Targeted supplementary stochastic checks for Lipniacki et al. (2008):
//  1. 3-component defensive mixture IS on self(1e5, 2 s, rho=0.95) (origin + intermediate
//     peak-saddle + endpoint-saddle) to resolve peak-ppERK rare tail with high Kish ESS.
//  2. 6-minute (T = 360 s, Lipniacki Sec. 3.2 window) verification of weak-self activation
//     and suppression at L = 10^5, tau = 2 s (both unc direct MC and corr 3-component IS).
//
// Compile & run from inside the submission folder:
//   g++ -O3 -std=c++20 -pthread -o lipniacki_stochastic_extra lipniacki_stochastic_extra.cpp
//   ./lipniacki_stochastic_extra

#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <thread>
#include <vector>

#define LIPNIACKI_STOCHASTIC_NO_MAIN
#include "lipniacki_stochastic.cpp"

struct Mix3Result {
    std::string name;
    int N_cell;
    double rho;
    double T_rec, T_end;
    MetricStat end300, max300, max360, auc300;
    double wall_s;
};

// 3-Component Defensive Mixture IS:
//   q(z) = w0 * N(0, I2) + w1 * N(z_mid, s1^2 I2) + w2 * N(z_far, s2^2 I2)
Mix3Result run_mix3_full(const std::string& name, int N1, double d1, double sx, double sy, double rho,
                         double T_rec, double T_end, int N_cell, uint64_t seed,
                         double w0, double w1, double z1m, double z2m, double sm,
                         double z1f, double z2f, double sf) {
    auto t0 = std::chrono::steady_clock::now();
    std::vector<CellTraj> trajs(N_cell);
    const double mu_x = -0.5 * sx * sx;
    const double mu_y = -0.5 * sy * sy;
    const double s_cond = sx * std::sqrt(std::max(0.0, 1.0 - rho * rho));
    const double w2 = std::max(0.0, 1.0 - w0 - w1);
    const double inv_sm2 = 1.0 / (sm * sm);
    const double inv_sf2 = 1.0 / (sf * sf);
    const bool direct = (w0 >= 0.999999);

    auto worker = [&](int i0, int i1) {
        for (int i = i0; i < i1; ++i) {
            Rng rng(seed + static_cast<uint64_t>(i) * 0x9e3779b97f4a7c15ULL);
            double z1, z2, w = 1.0;
            if (direct) {
                z1 = rng.normal();
                z2 = rng.normal();
            } else {
                double u = rng.u01();
                if (u < w0) {
                    z1 = rng.normal();
                    z2 = rng.normal();
                } else if (u < w0 + w1) {
                    z1 = z1m + sm * rng.normal();
                    z2 = z2m + sm * rng.normal();
                } else {
                    z1 = z1f + sf * rng.normal();
                    z2 = z2f + sf * rng.normal();
                }
                double p_d = std::exp(-0.5 * (z1 * z1 + z2 * z2));
                double d1m = z1 - z1m, d2m = z2 - z2m;
                double q_m = inv_sm2 * std::exp(-0.5 * (d1m * d1m + d2m * d2m) * inv_sm2);
                double d1f = z1 - z1f, d2f = z2 - z2f;
                double q_f = inv_sf2 * std::exp(-0.5 * (d1f * d1f + d2f * d2f) * inv_sf2);
                double q_d = w0 * p_d + w1 * q_m + w2 * q_f;
                w = p_d / q_d;
            }
            LipParams p;
            p.d1 = d1;
            p.tp = 0.05 * std::exp(mu_x + rho * sx * z1 + s_cond * z2);
            p.SHP_tot = SHP0 * std::exp(mu_y + sy * z1);
            CellTraj tr = run_full_gillespie(N1, p, T_rec, T_end, rng, 0.0);
            tr.weight = w;
            trajs[i] = tr;
        }
    };
    int half = N_cell / 2;
    std::thread th0(worker, 0, half), th1(worker, half, N_cell);
    th0.join(); th1.join();

    double wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    Mix3Result r;
    r.name = name; r.N_cell = N_cell; r.rho = rho; r.T_rec = T_rec; r.T_end = T_end;
    r.end300 = calc_metric(trajs, N_cell, [](const CellTraj& c){ return c.ppERK_end >= 0.5; });
    r.max300 = calc_metric(trajs, N_cell, [](const CellTraj& c){ return c.ppERK_max_rec >= 0.5; });
    r.max360 = calc_metric(trajs, N_cell, [](const CellTraj& c){ return c.ppERK_max_end >= 0.5; });
    r.auc300 = calc_metric(trajs, N_cell, [](const CellTraj& c){ return c.erk_auc >= 0.25; });
    r.wall_s = wall_s;
    std::cout << "  " << std::setw(28) << r.name << " [N=" << std::setw(4) << N_cell << "]"
              << " | end300=" << std::scientific << std::setprecision(4) << r.end300.P << "±" << r.end300.se
              << " (ess=" << std::fixed << std::setprecision(1) << r.end300.ess << ")"
              << " | max300=" << std::scientific << std::setprecision(4) << r.max300.P << "±" << r.max300.se
              << " (ess=" << std::fixed << std::setprecision(1) << r.max300.ess << ")"
              << " | max360=" << std::scientific << std::setprecision(4) << r.max360.P << "±" << r.max360.se
              << " (" << std::fixed << std::setprecision(1) << wall_s << "s)\n" << std::flush;
    return r;
}

int main() {
    const double sx = std::sqrt(std::log(1.0 + 0.32 * 0.32));
    const double sy = std::sqrt(std::log(1.0 + 0.62 * 0.62));
    const double rho_exp = 0.40 * sy / sx;
    std::cout << "=== Lipniacki (2008) Supplementary 3-Component IS & 360 s Window Checks ===\n" << std::flush;

    std::vector<Mix3Result> out;
    // 1. High-ESS 3-component defensive mixture IS on self(1e5, 2s, rho=0.95) (T=300s & 360s)
    //    Components: 0.15 origin + 0.40 intermediate peak bridge (-1.8, 0.7, s=1.25) + 0.45 endpoint saddle (-3.13, 0.84, s=1.15)
    out.push_back(run_mix3_full("self_L1e5_tau2_rho95_IS3", 100000, 0.50, sx, sy, 0.95,
                                300.0, 360.0, 1500, 9101,
                                0.15, 0.40, -1.80, 0.70, 1.25, -3.13, 0.84, 1.15));

    // 2. 6-minute (360 s) window check for headline weak-self L=1e5, tau=2s (unc direct + corr 3-component IS)
    out.push_back(run_mix3_full("self_L1e5_tau2_unc_360s", 100000, 0.50, sx, sy, 0.0,
                                300.0, 360.0, 1000, 9102,
                                1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0));
    out.push_back(run_mix3_full("self_L1e5_tau2_corr_360s_IS3", 100000, 0.50, sx, sy, rho_exp,
                                300.0, 360.0, 1000, 9103,
                                0.20, 0.35, -1.30, 1.00, 1.20, -2.08, 1.50, 1.15));

    std::ofstream jf("data/lipniacki_stochastic_extra.json");
    jf << std::setprecision(10) << "{\n  \"supplementary_checks\": [\n";
    for (size_t i = 0; i < out.size(); ++i) {
        const auto& r = out[i];
        jf << "    {\"name\": \"" << r.name << "\", \"N_cell\": " << r.N_cell
           << ", \"rho\": " << r.rho << ", \"T_rec\": " << r.T_rec << ", \"T_end\": " << r.T_end
           << ", \"P_end300\": " << r.end300.P << ", \"se_end300\": " << r.end300.se
           << ", \"hits_end300\": " << r.end300.hits << ", \"ess_end300\": " << r.end300.ess
           << ", \"P_max300\": " << r.max300.P << ", \"se_max300\": " << r.max300.se
           << ", \"hits_max300\": " << r.max300.hits << ", \"ess_max300\": " << r.max300.ess
           << ", \"P_max360\": " << r.max360.P << ", \"se_max360\": " << r.max360.se
           << ", \"hits_max360\": " << r.max360.hits << ", \"ess_max360\": " << r.max360.ess
           << ", \"P_auc300\": " << r.auc300.P << ", \"se_auc300\": " << r.auc300.se
           << ", \"wall_s\": " << r.wall_s << "}"
           << (i + 1 < out.size() ? "," : "") << "\n";
    }
    jf << "  ]\n}\n";
    jf.close();
    std::cout << "Saved data/lipniacki_stochastic_extra.json cleanly.\n" << std::flush;
    return 0;
}
