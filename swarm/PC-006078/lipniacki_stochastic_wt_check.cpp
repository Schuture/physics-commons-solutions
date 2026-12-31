// Stochastic Protein-Response Curve & Wild-Type Reference Verification for Lipniacki et al. (2008)
// at L = 30, tau = 10 s (d1 = 0.1 / s, T_rec = 300 s, T_end = 360 s).
//
// Purpose:
//  1. Directly test full 51-reaction Gillespie activation at fixed non-WT protein levels
//     (t_p = 0.5x..2.0x WT; SHP-1 = 0.5x, 2.0x WT; mean-normalized median), verifying that
//     fixed-WT values (67.4% endpoint, 79.4% peak) are wild-type reference values rather than
//     an upper bound / ceiling (activation reaches 99-100% at 2x t_p or 0.5x SHP-1, and also
//     at the population level when mean t_p or SHP-1 is shifted).
//  2. Characterize the smooth intrinsic stochastic transition curve P_intr(t_p, SHP-1)
//     (midpoint, transition width, local stochastic slope) and high-precision hybrid
//     rho -> 1 behavior under mean-normalized vs median-normalized OT-1 distributions.
//
// Compile & run from inside the submission folder:
//   g++ -O3 -std=c++20 -pthread -o lipniacki_stochastic_wt_check lipniacki_stochastic_wt_check.cpp
//   ./lipniacki_stochastic_wt_check

#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#define LIPNIACKI_STOCHASTIC_NO_MAIN
#include "lipniacki_stochastic.cpp"

struct CheckResult {
    std::string name;
    std::string mode;
    double tp_base;
    double shp_base;
    double sx, sy, rho;
    bool mean_norm;
    int N_cell;
    MetricStat end300, max300, max360, auc300;
    double wall_s;
};

CheckResult run_check(const std::string& name, bool full_ssa,
                      double tp_base, double shp_base,
                      double sx, double sy, double rho, bool mean_norm,
                      int N_cell, uint64_t seed) {
    auto t0 = std::chrono::steady_clock::now();
    std::vector<CellTraj> trajs(N_cell);
    const double mu_x = mean_norm ? (-0.5 * sx * sx) : 0.0;
    const double mu_y = mean_norm ? (-0.5 * sy * sy) : 0.0;
    const double s_cond = sx * std::sqrt(std::max(0.0, 1.0 - rho * rho));
    const double T_rec = 300.0, T_end = 360.0;

    auto worker = [&](int i0, int i1) {
        for (int i = i0; i < i1; ++i) {
            Rng rng(seed + static_cast<uint64_t>(i) * 0x9e3779b97f4a7c15ULL);
            LipParams p;
            p.d1 = 0.10;
            double x_scale = tp_base;
            double y_scale = shp_base;
            if (sx > 0.0 || sy > 0.0) {
                double z1 = rng.normal();
                double z2 = rng.normal();
                if (sx > 0.0) x_scale *= std::exp(mu_x + rho * sx * z1 + s_cond * z2);
                if (sy > 0.0) y_scale *= std::exp(mu_y + sy * z1);
            }
            p.tp = 0.05 * x_scale;
            p.SHP_tot = SHP0 * y_scale;
            CellTraj tr = full_ssa
                ? run_full_gillespie(30, p, T_rec, T_end, rng, 0.0)
                : run_hybrid_complex(30, p, T_rec, T_end, rng, 0.01);
            tr.weight = 1.0;
            trajs[i] = tr;
        }
    };
    int half = N_cell / 2;
    std::thread th0(worker, 0, half), th1(worker, half, N_cell);
    th0.join(); th1.join();

    double wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    CheckResult r;
    r.name = name;
    r.mode = full_ssa ? "full_gillespie" : "hybrid_complex";
    r.tp_base = tp_base; r.shp_base = shp_base;
    r.sx = sx; r.sy = sy; r.rho = rho; r.mean_norm = mean_norm;
    r.N_cell = N_cell;
    r.end300 = calc_metric(trajs, N_cell, [](const CellTraj& c){ return c.ppERK_end >= 0.5; });
    r.max300 = calc_metric(trajs, N_cell, [](const CellTraj& c){ return c.ppERK_max_rec >= 0.5; });
    r.max360 = calc_metric(trajs, N_cell, [](const CellTraj& c){ return c.ppERK_max_end >= 0.5; });
    r.auc300 = calc_metric(trajs, N_cell, [](const CellTraj& c){ return c.erk_auc >= 0.25; });
    r.wall_s = wall_s;
    std::cout << "  " << std::setw(28) << r.name
              << " [" << (full_ssa ? "FULL" : "HYB ") << " N=" << std::setw(4) << N_cell << "]"
              << " | end=" << std::fixed << std::setprecision(4) << r.end300.P << "±" << r.end300.se
              << " max300=" << r.max300.P << "±" << r.max300.se
              << " max360=" << r.max360.P
              << " (" << std::setprecision(1) << wall_s << "s)\n" << std::flush;
    return r;
}

std::string res_to_json(const CheckResult& r) {
    std::ostringstream o;
    o << std::setprecision(10)
      << "{\"name\": \"" << r.name << "\", \"mode\": \"" << r.mode << "\""
      << ", \"tp_base\": " << r.tp_base << ", \"shp_base\": " << r.shp_base
      << ", \"sx\": " << r.sx << ", \"sy\": " << r.sy << ", \"rho\": " << r.rho
      << ", \"mean_norm\": " << (r.mean_norm ? "true" : "false")
      << ", \"N_cell\": " << r.N_cell
      << ", \"P_end300\": " << r.end300.P << ", \"se_end300\": " << r.end300.se << ", \"hits_end300\": " << r.end300.hits
      << ", \"P_max300\": " << r.max300.P << ", \"se_max300\": " << r.max300.se << ", \"hits_max300\": " << r.max300.hits
      << ", \"P_max360\": " << r.max360.P << ", \"se_max360\": " << r.max360.se << ", \"hits_max360\": " << r.max360.hits
      << ", \"P_auc300\": " << r.auc300.P << ", \"se_auc300\": " << r.auc300.se
      << ", \"wall_s\": " << r.wall_s << "}";
    return o.str();
}

int main() {
    auto t_global = std::chrono::steady_clock::now();
    const double sx = std::sqrt(std::log(1.0 + 0.32 * 0.32));
    const double sy = std::sqrt(std::log(1.0 + 0.62 * 0.62));
    const double rho_exp = 0.40 * sy / sx;
    const double med_x = std::exp(-0.5 * sx * sx);
    const double med_y = std::exp(-0.5 * sy * sy);

    std::cout << "=== Lipniacki (2008) L=30, tau=10s Stochastic Protein-Response Verification ===\n" << std::flush;

    // 1. Fast Complex-Only Hybrid characterization of P_intr(tp, SHP-1) and rho -> 1 limits
    std::cout << "\n--- 1. Hybrid 1D/2D Stochastic Response Surface & rho -> 1 Checks ---\n" << std::flush;
    std::vector<CheckResult> hyb_tp, hyb_shp, hyb_2d, hyb_pop;
    std::vector<double> tp_vals = {0.40, 0.50, 0.60, 0.70, 0.8236, 0.90, 1.00, 1.15, 1.30, 1.50, 2.00};
    for (size_t i = 0; i < tp_vals.size(); ++i) {
        std::ostringstream nm; nm << "hyb_tp_" << std::fixed << std::setprecision(4) << tp_vals[i];
        hyb_tp.push_back(run_check(nm.str(), false, tp_vals[i], 1.0, 0.0, 0.0, 0.0, true, 2000, 7100 + i));
    }
    std::vector<double> shp_vals = {0.35, 0.50, 0.70, 0.85, 1.00, 1.20, 1.50, 2.00};
    for (size_t i = 0; i < shp_vals.size(); ++i) {
        std::ostringstream nm; nm << "hyb_shp_" << std::fixed << std::setprecision(2) << shp_vals[i];
        hyb_shp.push_back(run_check(nm.str(), false, 1.0, shp_vals[i], 0.0, 0.0, 0.0, true, 2000, 7200 + i));
    }
    // 2D local grid around WT to measure exact stochastic iso-probability slope s_stoch at WT
    std::vector<std::pair<double, double>> pts2d = {
        {0.85, 0.80}, {1.00, 0.80}, {1.18, 0.80},
        {0.85, 1.25}, {1.00, 1.25}, {1.18, 1.25},
        {med_x, med_y}
    };
    for (size_t i = 0; i < pts2d.size(); ++i) {
        std::ostringstream nm;
        nm << "hyb_2d_tp" << std::fixed << std::setprecision(3) << pts2d[i].first
           << "_shp" << pts2d[i].second;
        hyb_2d.push_back(run_check(nm.str(), false, pts2d[i].first, pts2d[i].second, 0.0, 0.0, 0.0, true, 4000, 7300 + i));
    }
    // Population checks: mean-norm vs median-norm across rho, plus shifted-mean populations
    hyb_pop.push_back(run_check("hyb_pop_mean_rho0",    false, 1.0, 1.0, sx, sy, 0.0,     true,  6000, 7401));
    hyb_pop.push_back(run_check("hyb_pop_mean_rho73",   false, 1.0, 1.0, sx, sy, rho_exp, true,  6000, 7402));
    hyb_pop.push_back(run_check("hyb_pop_mean_rho95",   false, 1.0, 1.0, sx, sy, 0.95,    true,  6000, 7403));
    hyb_pop.push_back(run_check("hyb_pop_mean_rho100",  false, 1.0, 1.0, sx, sy, 1.0,     true,  6000, 7404));
    hyb_pop.push_back(run_check("hyb_pop_med_rho0",     false, 1.0, 1.0, sx, sy, 0.0,     false, 6000, 7405));
    hyb_pop.push_back(run_check("hyb_pop_med_rho73",    false, 1.0, 1.0, sx, sy, rho_exp, false, 6000, 7406));
    hyb_pop.push_back(run_check("hyb_pop_med_rho95",    false, 1.0, 1.0, sx, sy, 0.95,    false, 6000, 7407));
    hyb_pop.push_back(run_check("hyb_pop_med_rho100",   false, 1.0, 1.0, sx, sy, 1.0,     false, 6000, 7408));
    hyb_pop.push_back(run_check("hyb_pop_tp2x_corr",    false, 2.0, 1.0, sx, sy, rho_exp, true,  4000, 7409));
    hyb_pop.push_back(run_check("hyb_pop_shp05x_corr",  false, 1.0, 0.5, sx, sy, rho_exp, true,  4000, 7410));

    // 2. Full 51-Reaction Exact Gillespie Verification (fixed protein sweep + shifted-mean populations)
    std::cout << "\n--- 2. Full 51-Reaction Exact Gillespie Protein-Response & Shifted-Mean Checks ---\n" << std::flush;
    std::vector<CheckResult> full_fixed, full_pop;
    full_fixed.push_back(run_check("full_fixed_tp0.50",      true, 0.50,   1.00, 0.0, 0.0, 0.0, true, 400, 8101));
    full_fixed.push_back(run_check("full_fixed_tp0.70",      true, 0.70,   1.00, 0.0, 0.0, 0.0, true, 400, 8102));
    full_fixed.push_back(run_check("full_fixed_tp0.8236",    true, 0.8236, 1.00, 0.0, 0.0, 0.0, true, 400, 8103));
    full_fixed.push_back(run_check("full_fixed_tp1.25",      true, 1.25,   1.00, 0.0, 0.0, 0.0, true, 400, 8104));
    full_fixed.push_back(run_check("full_fixed_tp1.50",      true, 1.50,   1.00, 0.0, 0.0, 0.0, true, 400, 8105));
    full_fixed.push_back(run_check("full_fixed_tp2.00",      true, 2.00,   1.00, 0.0, 0.0, 0.0, true, 400, 8106));
    full_fixed.push_back(run_check("full_fixed_shp0.50",     true, 1.00,   0.50, 0.0, 0.0, 0.0, true, 400, 8107));
    full_fixed.push_back(run_check("full_fixed_shp2.00",     true, 1.00,   2.00, 0.0, 0.0, 0.0, true, 400, 8108));
    full_fixed.push_back(run_check("full_fixed_meannorm_med",true, med_x,  med_y,0.0, 0.0, 0.0, true, 400, 8109));

    full_pop.push_back(run_check("full_pop_tp2x_corr",   true, 2.0, 1.0, sx, sy, rho_exp, true, 400, 8201));
    full_pop.push_back(run_check("full_pop_shp05x_corr", true, 1.0, 0.5, sx, sy, rho_exp, true, 400, 8202));

    double total_wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_global).count();
    std::ofstream jf("data/lipniacki_stochastic_wt_check.json");
    jf << std::setprecision(10) << "{\n"
       << "  \"total_wall_s\": " << total_wall << ",\n";
    auto write_arr = [&](const std::string& key, const std::vector<CheckResult>& v, bool comma) {
        jf << "  \"" << key << "\": [\n";
        for (size_t i = 0; i < v.size(); ++i)
            jf << "    " << res_to_json(v[i]) << (i + 1 < v.size() ? "," : "") << "\n";
        jf << "  ]" << (comma ? "," : "") << "\n";
    };
    write_arr("full_fixed_sweep", full_fixed, true);
    write_arr("full_shifted_populations", full_pop, true);
    write_arr("hybrid_tp_sweep", hyb_tp, true);
    write_arr("hybrid_shp_sweep", hyb_shp, true);
    write_arr("hybrid_2d_local", hyb_2d, true);
    write_arr("hybrid_population_limits", hyb_pop, false);
    jf << "}\n";
    jf.close();
    std::cout << "\nSaved data/lipniacki_stochastic_wt_check.json cleanly in "
              << std::fixed << std::setprecision(1) << total_wall << " s.\n" << std::flush;
    return 0;
}
