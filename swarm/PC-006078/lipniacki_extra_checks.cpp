// Fast targeted convergence & dual-necessity check for Lipniacki 2008 Dual-Feedback model
// Includes NV={61, 121, 241} quadrature convergence, deep rare tail tau=1.5s, and
// variance hierarchy check (asymmetric vs swapped vs symmetric).
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

// Reuse exact solver from lipniacki_dual_feedback.cpp by excluding main via a quick copy-free include?
// Better: standalone clean minimal wrapper using exact same equations (already verified to 2.5e-10 vs SciPy).
#define main lipniacki_orig_main
#include "lipniacki_dual_feedback.cpp"
#undef main

int main() {
    const double sx = std::sqrt(std::log(1.0 + 0.32 * 0.32));
    const double sy = std::sqrt(std::log(1.0 + 0.62 * 0.62));
    const double rho_exp = 0.40 * sy / sx;

    std::ofstream jf("data/lipniacki_extra_checks.json");
    jf << std::setprecision(10) << "{\n";

    // 1. NV grid convergence for self_L1e5_tau2 and ag_L30_tau10 (rtol=1e-6 vs 1e-8)
    std::cout << "=== 1. Lipniacki Boundary Quadrature Convergence (NV = 61, 121, 241) ===\n";
    jf << "  \"nv_convergence\": [\n";
    std::vector<int> nvs = {61, 121, 241};
    std::vector<double> vs241, g_ag30, g_s3, g_s2, g_s15;
    for (size_t k = 0; k < nvs.size(); ++k) {
        int NV = nvs[k];
        std::vector<double> vs(NV), ga(NV), gs2(NV);
        for (int i = 0; i < NV; ++i) {
            vs[i] = -3.8 + 7.6 * i / (NV - 1);
            ga[i]  = find_tp_boundary(std::exp(vs[i]), 30.0, 0.10, 1.0, 0.5, false, 300.0);
            gs2[i] = find_tp_boundary(std::exp(vs[i]), 1e5,  0.50, 1.0, 0.5, false, 300.0);
        }
        double pa  = prob_above_curve(vs, ga,  sx, sy, rho_exp, true);
        double ps2 = prob_above_curve(vs, gs2, sx, sy, rho_exp, true);
        double ps2_u = prob_above_curve(vs, gs2, sx, sy, 0.0, true);
        std::cout << "  NV=" << std::setw(3) << NV
                  << " | P_TP(30,10s)=" << std::fixed << std::setprecision(8) << pa
                  << " | P_FP(1e5,2s,corr)=" << std::scientific << ps2
                  << " | P_FP(1e5,2s,unc)=" << ps2_u << "\n";
        jf << "    {\"NV\": " << NV << ", \"P_TP_30_10s\": " << pa
           << ", \"P_FP_1e5_2s_corr\": " << ps2 << ", \"P_FP_1e5_2s_unc\": " << ps2_u << "}"
           << (k + 1 < nvs.size() ? "," : "") << "\n";
        if (NV == 241) { vs241 = vs; g_ag30 = ga; g_s2 = gs2; }
    }
    jf << "  ],\n";

    // Also compute deep rare tail at tau = 1.5s (d1 = 1/1.5) and tau = 3s on NV = 121
    int NV = 121;
    std::vector<double> vs121(NV), gs15(NV), gs3(NV), gag10(NV);
    for (int i = 0; i < NV; ++i) {
        vs121[i] = -3.8 + 7.6 * i / (NV - 1);
        gs15[i]  = find_tp_boundary(std::exp(vs121[i]), 1e5, 1.0/1.5, 1.0, 0.5, false, 300.0);
        gs3[i]   = find_tp_boundary(std::exp(vs121[i]), 1e5, 1.0/3.0, 1.0, 0.5, false, 300.0);
        gag10[i] = find_tp_boundary(std::exp(vs121[i]), 30.0, 0.10,   1.0, 0.5, false, 300.0);
    }
    double p15_c = prob_above_curve(vs121, gs15, sx, sy, rho_exp, true);
    double p15_u = prob_above_curve(vs121, gs15, sx, sy, 0.0,     true);
    double p15_95 = prob_above_curve(vs121, gs15, sx, sy, 0.95,   true);
    int i0 = NV / 2;
    double s15_wt = (gs15[i0 + 1] - gs15[i0 - 1]) / (vs121[i0 + 1] - vs121[i0 - 1]);
    std::cout << "\n=== 2. Deep Weak-Self Tail (L=1e5, tau=1.5s) in Lipniacki 2008 ===\n";
    std::cout << "  g(0)=" << std::fixed << std::setprecision(4) << gs15[i0]
              << " s_WT=" << s15_wt
              << " | P_corr=" << std::scientific << p15_c
              << " | P_unc=" << p15_u << " (ratio=" << std::fixed << std::setprecision(1) << (p15_u / p15_c) << "x)"
              << " | P_rho95=" << std::scientific << p15_95 << "\n";
    jf << "  \"deep_tail_L1e5_tau1.5\": {\"g_at_WT\": " << gs15[i0] << ", \"slope_at_WT\": " << s15_wt
       << ", \"P_corr\": " << p15_c << ", \"P_unc\": " << p15_u
       << ", \"suppression_ratio\": " << (p15_u / p15_c) << ", \"P_rho95\": " << p15_95 << "},\n";

    // 3. Fine beta-sweep (dbeta = 0.01) for BOTH fixed-median (Theorem 2) and fixed-mean
    //    on ag_L30_tau10, ag_L1e4_tau10, self_L1e5_tau3, self_L1e5_tau2, self_L1e5_tau1.5
    std::vector<double> gag1e4(NV), g_noerk_ag30(NV), g_noerk_ag1e4(NV), g_noerk_s3(NV);
    int n_clamp_noerk = 0;
    for (int i = 0; i < NV; ++i) {
        gag1e4[i]        = find_tp_boundary(std::exp(vs121[i]), 1e4,  0.10,    1.0, 0.5, false, 300.0);
        g_noerk_ag30[i]  = find_tp_boundary(std::exp(vs121[i]), 30.0, 0.10,    0.0, 0.5, false, 300.0);
        g_noerk_ag1e4[i] = find_tp_boundary(std::exp(vs121[i]), 1e4,  0.10,    0.0, 0.5, false, 300.0);
        g_noerk_s3[i]    = find_tp_boundary(std::exp(vs121[i]), 1e5,  1.0/3.0, 0.0, 0.5, false, 300.0);
        if (std::abs(g_noerk_ag30[i]) > 9.0 || std::abs(g_noerk_ag1e4[i]) > 9.0 || std::abs(g_noerk_s3[i]) > 9.0) n_clamp_noerk++;
    }
    auto minmax_str = [](const std::vector<double>& a) {
        auto [mn, mx] = std::minmax_element(a.begin(), a.end());
        return std::pair<double,double>{*mn, *mx};
    };
    auto mm30 = minmax_str(g_noerk_ag30), mm1e4 = minmax_str(g_noerk_ag1e4), mms3 = minmax_str(g_noerk_s3);
    std::cout << "\n=== 2b. NoERKFB Boundary Clamp Audit (domain v in [-3.8, 3.8]) ===\n";
    std::cout << "  clamp_hits=" << n_clamp_noerk
              << " | ag30:[" << mm30.first << "," << mm30.second << "]"
              << " | ag1e4:[" << mm1e4.first << "," << mm1e4.second << "]"
              << " | self3s:[" << mms3.first << "," << mms3.second << "]\n";
    jf << "  \"noerkfb_clamp_audit\": {\"clamp_hits\": " << n_clamp_noerk
       << ", \"ag30_min\": " << mm30.first << ", \"ag30_max\": " << mm30.second
       << ", \"ag1e4_min\": " << mm1e4.first << ", \"ag1e4_max\": " << mm1e4.second
       << ", \"self3s_min\": " << mms3.first << ", \"self3s_max\": " << mms3.second << "},\n";

    std::cout << "\n=== 2c. Fine Beta-Sweep Optima (Fixed-Median vs Fixed-Mean, dbeta=0.01) ===\n";
    const double sig_res = sx * std::sqrt(1.0 - rho_exp * rho_exp);
    jf << "  \"fine_beta_optima\": {\n";
    for (int nm = 0; nm < 2; ++nm) {
        bool mean_norm = (nm == 1);
        std::string ntag = mean_norm ? "mean" : "median";
        auto scan_opt = [&](const std::vector<double>& vs_u, const std::vector<double>& g_u, bool maximize) {
            double best_b = 0.0, best_p = maximize ? -1.0 : 2.0;
            double p0 = 0.0, p04 = 0.0, p10 = 0.0, p13 = 0.0;
            double b_cross = -1.0;
            for (int k = 0; k <= 150; ++k) {
                double b = 0.01 * k;
                double sxb = std::sqrt(sig_res * sig_res + (b * sy) * (b * sy));
                double rhob = (b * sy) / sxb;
                double p = prob_above_curve(vs_u, g_u, sxb, sy, rhob, mean_norm);
                if (k == 0) p0 = p;
                if (k == 40) p04 = p;
                if (k == 100) p10 = p;
                if (k == 130) p13 = p;
                if ((maximize && p > best_p) || (!maximize && p < best_p)) { best_p = p; best_b = b; }
            }
            // crossover past best_b where performance returns to p0
            for (int k = static_cast<int>(std::round(best_b * 100)) + 1; k <= 150; ++k) {
                double b = 0.01 * k;
                double sxb = std::sqrt(sig_res * sig_res + (b * sy) * (b * sy));
                double rhob = (b * sy) / sxb;
                double p = prob_above_curve(vs_u, g_u, sxb, sy, rhob, mean_norm);
                if ((maximize && p <= p0) || (!maximize && p >= p0)) { b_cross = b; break; }
            }
            return std::array<double, 7>{best_b, best_p, p0, p04, p10, p13, b_cross};
        };
        auto o_ag30  = scan_opt(vs121, gag10,  true);
        auto o_ag1e4 = scan_opt(vs121, gag1e4, true);
        auto o_s3    = scan_opt(vs121, gs3,    false);
        auto o_s2    = scan_opt(vs241, g_s2,   false);
        auto o_s15   = scan_opt(vs121, gs15,   false);
        auto pr = [&](const char* lbl, const std::array<double,7>& o) {
            std::cout << "  [" << std::setw(6) << ntag << "] " << std::setw(14) << lbl
                      << ": beta*=" << std::fixed << std::setprecision(2) << o[0]
                      << " P*=" << std::scientific << std::setprecision(4) << o[1]
                      << " | P(0)=" << o[2] << " P(0.4)=" << o[3] << " P(1.0)=" << o[4]
                      << " | cross=" << std::fixed << std::setprecision(2) << o[6] << "\n";
        };
        pr("P_TP(30,10s)",  o_ag30);
        pr("P_TP(1e4,10s)", o_ag1e4);
        pr("P_FP(1e5,3s)",  o_s3);
        pr("P_FP(1e5,2s)",  o_s2);
        pr("P_FP(1e5,1.5s)",o_s15);
        auto jarr = [](const std::array<double,7>& o) {
            std::ostringstream oss;
            oss << std::setprecision(10)
                << "{\"beta_opt\": " << o[0] << ", \"P_opt\": " << o[1]
                << ", \"P_beta0\": " << o[2] << ", \"P_beta04\": " << o[3]
                << ", \"P_beta10\": " << o[4] << ", \"P_beta13\": " << o[5]
                << ", \"beta_crossover\": " << o[6] << "}";
            return oss.str();
        };
        jf << "    \"" << ntag << "\": {\n"
           << "      \"P_TP_30_10s\": " << jarr(o_ag30) << ",\n"
           << "      \"P_TP_1e4_10s\": " << jarr(o_ag1e4) << ",\n"
           << "      \"P_FP_1e5_3s\": " << jarr(o_s3) << ",\n"
           << "      \"P_FP_1e5_2s\": " << jarr(o_s2) << ",\n"
           << "      \"P_FP_1e5_1.5s\": " << jarr(o_s15) << "\n"
           << "    }" << (nm == 0 ? "," : "") << "\n";
    }
    jf << "  },\n";

    // 3. Variance hierarchy test in Dual-Feedback model
    std::cout << "\n=== 3. Variance Hierarchy Test in Dual-Feedback Model ===\n";
    jf << "  \"variance_hierarchy\": [\n";
    struct VH { std::string tag; double sx_t; double sy_t; double rho_t; };
    std::vector<VH> vhs = {
        {"OT1_asym_rho0",   sx,   sy,   0.0},
        {"OT1_asym_rho73",  sx,   sy,   rho_exp},
        {"OT1_asym_rho95",  sx,   sy,   0.95},
        {"Swapped_rho0",    0.60, 0.30, 0.0},
        {"Swapped_rho73",   0.60, 0.30, rho_exp},
        {"Swapped_rho95",   0.60, 0.30, 0.95},
        {"SymHigh_rho0",    0.60, sy,   0.0},
        {"SymHigh_rho73",   0.60, sy,   rho_exp},
        {"SymHigh_rho95",   0.60, sy,   0.95},
    };
    for (size_t i = 0; i < vhs.size(); ++i) {
        auto& h = vhs[i];
        double ptp = prob_above_curve(vs121, gag10, h.sx_t, h.sy_t, h.rho_t, true);
        double ps3 = prob_above_curve(vs121, gs3,   h.sx_t, h.sy_t, h.rho_t, true);
        double ps2 = prob_above_curve(vs241, g_s2,  h.sx_t, h.sy_t, h.rho_t, true);
        double ps15 = prob_above_curve(vs121, gs15, h.sx_t, h.sy_t, h.rho_t, true);
        std::cout << "  " << std::setw(16) << h.tag
                  << " | P_TP(30)=" << std::fixed << std::setprecision(4) << ptp
                  << " | P_FP(3s)=" << std::scientific << std::setprecision(3) << ps3
                  << " | P_FP(2s)=" << ps2 << " | P_FP(1.5s)=" << ps15 << "\n";
        jf << "    {\"tag\": \"" << h.tag << "\", \"sx\": " << h.sx_t << ", \"sy\": " << h.sy_t << ", \"rho\": " << h.rho_t
           << ", \"P_TP_30\": " << ptp << ", \"P_FP_3s\": " << ps3
           << ", \"P_FP_2s\": " << ps2 << ", \"P_FP_1.5s\": " << ps15 << "}"
           << (i + 1 < vhs.size() ? "," : "") << "\n";
    }
    jf << "  ]\n}\n";
    jf.close();
    return 0;
}
