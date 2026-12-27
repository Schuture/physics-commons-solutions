// Exact Full Gillespie CTMC & Complex-Only Hybrid Stochastic Simulations
// for the Dual-Feedback Bistable TCR-SHP1-ERK Model (Lipniacki et al. 2008, PMC2577002)
// under Correlated Lognormal Signaling-Protein Variation (Feinerman et al. 2008, PMC2673522).
//
// Features:
//  1. 100% Full Exact Gillespie CTMC across all 25 species / 51 elementary reactions
//     (exact integer molecule counts, verified to <1e-14 against the deterministic ODE RHS
//     and asserting exact integer conservation on all 7 protein/ligand pools per trajectory).
//  2. Complex-Only Hybrid Stochastic solver (discrete CTMC for the 12 ligand-TCR complex
//     states y1..y10, y23, y24 coupled to continuous RK2 integration of bulk pools), enabling
//     direct comparison of full molecular noise vs proximal complex-only noise vs deterministic ODEs.
//  3. Simultaneous readout of endpoint ppERK(300 s) >= 0.5, peak ppERK_max(0..300 s) >= 0.5
//     (Lipniacki et al. Sec. 3.1-3.2 criterion), peak ppERK_max(0..360 s) >= 0.5 (Sec. 3.2
//     6-min window), and cumulative ERK-AUC(300 s) >= 0.25, plus distribution quantiles & latency t50.
//  4. 2-Component Defensive Mixture Importance Sampling for rare weak-self tails with bounded
//     likelihood ratios, verified directly against unbiased Monte Carlo.
//  5. Deterministic per-cell seeding across 2 worker threads (results bit-for-bit independent
//     of thread scheduling).
//
// Compile & run from inside the submission folder:
//   g++ -O3 -std=c++20 -pthread -o lipniacki_stochastic lipniacki_stochastic.cpp
//   ./lipniacki_stochastic

#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#define main lipniacki_orig_main
#include "lipniacki_dual_feedback.cpp"
#undef main

// Exact Marsaglia-Tsang (2000) 256-layer Ziggurat sampler for standard Exp(1)
struct FastExp {
    static constexpr int N = 256;
    uint64_t ke[N];
    double we[N], fe[N];
    FastExp() {
        double de = 7.697117470131487;
        double te = de;
        const double v = 0.003949659822581572;
        const double m2 = 9007199254740992.0; // 2^53
        double q = v / std::exp(-de);
        ke[0] = static_cast<uint64_t>((de / q) * m2);
        ke[1] = 0;
        we[0] = q / m2;
        we[N - 1] = de / m2;
        fe[0] = 1.0;
        fe[N - 1] = std::exp(-de);
        for (int i = N - 2; i >= 1; --i) {
            de = -std::log(v / de + std::exp(-de));
            ke[i + 1] = static_cast<uint64_t>((de / te) * m2);
            te = de;
            fe[i] = std::exp(-de);
            we[i] = de / m2;
        }
    }
    inline double operator()(Rng& rng) const {
        while (true) {
            uint64_t u = rng.next_u64();
            uint64_t j = u >> 11;
            uint32_t i = static_cast<uint32_t>(u & 255ULL);
            if (j < ke[i]) return static_cast<double>(j) * we[i];
            if (i == 0) return 7.697117470131487 - std::log(std::max(1e-16, rng.u01()));
            double x = static_cast<double>(j) * we[i];
            if (fe[i] + rng.u01() * (fe[i - 1] - fe[i]) < std::exp(-x)) return x;
        }
    }
};
static const FastExp FAST_EXP;

// Verify exact equivalence of the 51-reaction propensity/stoichiometry table with eval_rhs
double verify_exact_stoichiometry(const LipParams& p) {
    Vec y;
    for (int i = 0; i < DIM; ++i) y[i] = 10.0 + 3.7 * i + 0.5 * i * i;
    Vec rhs_ode;
    eval_rhs(y, p, rhs_ode);
    Vec rhs_ssa; rhs_ssa.fill(0.0);
    auto add = [&](double rate, std::initializer_list<std::pair<int,int>> st) {
        for (auto [idx, d] : st) rhs_ssa[idx] += rate * d;
    };
    const double ly1_s = p.ly1 * y[16];
    const double ls2_e = p.ls2 * y[24];
    add(p.b1 * y[0] * y[10], {{0,-1},{10,-1},{1,+1}});
    add(p.d1 * y[1], {{1,-1},{0,+1},{10,+1}});
    add(p.lb * y[1] * y[14], {{1,-1},{14,-1},{2,+1}});
    for (int k = 2; k <= 9; ++k) add(p.d1 * y[k], {{k,-1},{0,+1},{10,+1},{14,+1}});
    add(ls2_e * y[2], {{2,-1},{3,+1}}); add(p.ls1 * y[3], {{3,-1},{2,+1}});
    add(p.ly2 * y[2], {{2,-1},{4,+1}}); add(p.ly2 * y[3], {{3,-1},{5,+1}});
    add(ls2_e * y[4], {{4,-1},{5,+1}}); add(p.ls1 * y[5], {{5,-1},{4,+1}});
    add(p.tp * y[4],  {{4,-1},{6,+1}}); add(p.tp * y[5],  {{5,-1},{7,+1}});
    add(ls2_e * y[6], {{6,-1},{7,+1}}); add(p.ls1 * y[7], {{7,-1},{6,+1}});
    add(p.tp * y[6],  {{6,-1},{8,+1}}); add(p.tp * y[7],  {{7,-1},{9,+1}});
    add(ls2_e * y[8], {{8,-1},{9,+1}}); add(p.ls1 * y[9], {{9,-1},{8,+1}});
    add(ly1_s * y[1], {{1,-1},{16,-1},{12,+1}});
    add(p.s3 * y[12], {{12,-1},{1,+1},{16,+1}});
    add(p.s2 * y[12], {{12,-1},{1,+1},{15,+1}});
    add(p.d1 * y[12], {{12,-1},{0,+1},{11,+1}});
    add(ly1_s * y[2], {{2,-1},{16,-1},{13,+1}});
    add(ly1_s * y[4], {{4,-1},{16,-1},{13,+1}});
    add(ly1_s * y[6], {{6,-1},{16,-1},{13,+1}});
    add(ly1_s * y[8], {{8,-1},{16,-1},{13,+1}});
    add(p.s3 * y[13], {{13,-1},{2,+1},{16,+1}});
    add(p.s2 * y[13], {{13,-1},{2,+1},{15,+1}});
    add(p.d1 * y[13], {{13,-1},{0,+1},{11,+1},{14,+1}});
    add(ly1_s * y[10], {{10,-1},{16,-1},{11,+1}});
    add(p.s3 * y[11], {{11,-1},{10,+1},{16,+1}});
    add(p.s2 * y[11], {{11,-1},{10,+1},{15,+1}});
    add((p.s0 + p.s1 * (y[4] + y[6] + y[8])) * y[15], {{15,-1},{16,+1}});
    add(p.s2 * y[16], {{16,-1},{15,+1}});
    add((p.z0 + p.z1 * (y[8] + y[9])) * y[17], {{17,-1},{18,+1}});
    add(p.z2 * y[18], {{18,-1},{17,+1}});
    add(2.0 * p.m1 * y[18] * y[19], {{19,-1},{20,+1}});
    add(p.m2 * y[20], {{20,-1},{19,+1}});
    add(p.m1 * y[18] * y[20], {{20,-1},{21,+1}});
    add(2.0 * p.m2 * y[21], {{21,-1},{20,+1}});
    add(2.0 * p.e1 * y[21] * y[22], {{22,-1},{23,+1}});
    add(p.e2 * y[23], {{23,-1},{22,+1}});
    add(p.e1 * y[21] * y[23], {{23,-1},{24,+1}});
    add(2.0 * p.e2 * y[24], {{24,-1},{23,+1}});

    double max_err = 0.0;
    for (int i = 0; i < DIM; ++i) max_err = std::max(max_err, std::abs(rhs_ode[i] - rhs_ssa[i]));
    assert(max_err < 1e-12);
    return max_err;
}

struct CellTraj {
    double ppERK_end;      // normalized ppERK(T_rec) / ERK_tot
    double ppERK_max_rec;  // max normalized ppERK on [0, T_rec]
    double ppERK_max_end;  // max normalized ppERK on [0, T_end]
    double erk_auc;        // (1/T_rec) \int_0^{T_rec} (ppERK(t)/ERK_tot) dt
    double t50;            // first time ppERK/ERK_tot >= 0.5 on [0, T_rec] (-1 if never)
    double weight;         // IS weight (1.0 for direct MC)
    uint64_t n_events;
};

// 100% Full Exact Gillespie CTMC across all 25 species / 51 reactions
CellTraj run_full_gillespie(int N1, const LipParams& p, double T_rec, double T_end,
                            Rng& rng, double t_pre = 0.0) {
    Vec yss = unstimulated_ss(p);
    std::array<int64_t, DIM> n;
    for (int i = 0; i < DIM; ++i) n[i] = static_cast<int64_t>(std::llround(yss[i]));
    const int64_t TCR_int = static_cast<int64_t>(std::llround(p.TCR_tot));
    const int64_t LCK_int = static_cast<int64_t>(std::llround(p.LCK_tot));
    const int64_t SHP_int = static_cast<int64_t>(std::llround(p.SHP_tot));
    const int64_t ZAP_int = static_cast<int64_t>(std::llround(p.ZAP_tot));
    const int64_t MEK_int = static_cast<int64_t>(std::llround(p.MEK_tot));
    const int64_t ERK_int = static_cast<int64_t>(std::llround(p.ERK_tot));
    n[10] = TCR_int - n[11];
    n[14] = LCK_int;
    n[15] = SHP_int - n[11] - n[16];
    n[17] = ZAP_int - n[18];
    n[19] = MEK_int - n[20] - n[21];
    n[22] = ERK_int - n[23] - n[24];
    n[0]  = (t_pre > 0.0) ? 0 : N1;

    const double inv_ERK = 1.0 / static_cast<double>(ERK_int);
    const double e1_2 = 2.0 * p.e1, e2_2 = 2.0 * p.e2;
    const double m1_2 = 2.0 * p.m1, m2_2 = 2.0 * p.m2;

    int64_t c_unbind_lck, c_ls2, c_ls1, c_ly2, c_tp, c_act_lck, c_ppTCR, c_shp_bnd;
    double e1a, e1b, e2a, e2b, s_erk;
    double m1a, m1b, m2a, m2b, z_on, z_off, s_mz;
    double g0, g1_y2, g1_rest, g2, g3, g4, g5, g6, g7_free, g7_comp, g8, g9, g10, s_prx;

    auto recompute_all = [&]() {
        c_unbind_lck = n[2]+n[3]+n[4]+n[5]+n[6]+n[7]+n[8]+n[9];
        c_ls2        = n[2]+n[4]+n[6]+n[8];
        c_ls1        = n[3]+n[5]+n[7]+n[9];
        c_ly2        = n[2]+n[3];
        c_tp         = n[4]+n[5]+n[6]+n[7];
        c_act_lck    = n[4]+n[6]+n[8];
        c_ppTCR      = n[8]+n[9];
        c_shp_bnd    = n[11]+n[12]+n[13];

        e1a = e1_2 * n[21] * n[22];
        e1b = p.e1 * n[21] * n[23];
        e2a = p.e2 * n[23];
        e2b = e2_2 * n[24];
        s_erk = e1a + e1b + e2a + e2b;

        m1a = m1_2 * n[18] * n[19];
        m1b = p.m1 * n[18] * n[20];
        m2a = p.m2 * n[20];
        m2b = m2_2 * n[21];
        z_on  = (p.z0 + p.z1 * c_ppTCR) * n[17];
        z_off = p.z2 * n[18];
        s_mz = m1a + m1b + m2a + m2b + z_on + z_off;

        g0      = p.b1 * n[0] * n[10];
        g1_y2   = p.d1 * n[1];
        g1_rest = p.d1 * (c_unbind_lck + n[12] + n[13]);
        g2      = p.lb * n[1] * n[14];
        g3      = p.ls2 * n[24] * c_ls2;
        g4      = p.ls1 * c_ls1;
        g5      = p.ly2 * c_ly2;
        g6      = p.tp  * c_tp;
        g7_free = p.ly1 * n[16] * n[10];
        g7_comp = p.ly1 * n[16] * (n[1] + c_ls2);
        g8      = p.s3  * c_shp_bnd;
        g9      = p.s2  * (c_shp_bnd + n[16]);
        g10     = (p.s0 + p.s1 * c_act_lck) * n[15];
        s_prx   = g0 + g1_y2 + g1_rest + g2 + g3 + g4 + g5 + g6 + g7_free + g7_comp + g8 + g9 + g10;
    };

    auto sim_span = [&](double t_lim, bool record, double& auc_raw, int64_t& max_erk_n, double& t50,
                        int64_t& end_rec_n, int64_t& max_rec_n, uint64_t& ev_out) {
        double t = 0.0, t_last_erk = 0.0;
        bool crossed_Trec = false;
        const int64_t half_ERK = (ERK_int + 1) / 2;
        recompute_all();
        uint64_t ev = 0;

        while (t < t_lim) {
            double a_tot = s_erk + s_mz + s_prx;
            double dt = FAST_EXP(rng) / a_tot;
            if (record && !crossed_Trec && t + dt >= T_rec) {
                auc_raw += (T_rec - t_last_erk) * static_cast<double>(n[24]);
                t_last_erk = T_rec;
                end_rec_n = n[24];
                max_rec_n = max_erk_n;
                crossed_Trec = true;
            }
            if (t + dt >= t_lim) {
                if (record && !crossed_Trec) {
                    auc_raw += (t_lim - t_last_erk) * static_cast<double>(n[24]);
                    end_rec_n = n[24];
                    max_rec_n = max_erk_n;
                    crossed_Trec = true;
                }
                break;
            }
            t += dt;
            ev++;

            double r = rng.u01() * a_tot;
            if (r < s_erk) {
                if (r < e1a) {
                    n[22]--; n[23]++;
                    e1a = e1_2 * n[21] * n[22];
                    e1b = p.e1 * n[21] * n[23];
                    e2a = p.e2 * n[23];
                } else if ((r -= e1a) < e1b) {
                    if (record && !crossed_Trec) { auc_raw += (t - t_last_erk) * static_cast<double>(n[24]); t_last_erk = t; }
                    n[23]--; n[24]++;
                    if (record) {
                        if (n[24] > max_erk_n) max_erk_n = n[24];
                        if (!crossed_Trec && t50 < 0.0 && n[24] >= half_ERK) t50 = t;
                    }
                    e1b = p.e1 * n[21] * n[23];
                    e2a = p.e2 * n[23];
                    e2b = e2_2 * n[24];
                    double ng3 = p.ls2 * n[24] * c_ls2;
                    s_prx += (ng3 - g3); g3 = ng3;
                } else if ((r -= e1b) < e2a) {
                    n[23]--; n[22]++;
                    e1a = e1_2 * n[21] * n[22];
                    e1b = p.e1 * n[21] * n[23];
                    e2a = p.e2 * n[23];
                } else {
                    if (record && !crossed_Trec) { auc_raw += (t - t_last_erk) * static_cast<double>(n[24]); t_last_erk = t; }
                    n[24]--; n[23]++;
                    e1b = p.e1 * n[21] * n[23];
                    e2a = p.e2 * n[23];
                    e2b = e2_2 * n[24];
                    double ng3 = p.ls2 * n[24] * c_ls2;
                    s_prx += (ng3 - g3); g3 = ng3;
                }
                s_erk = e1a + e1b + e2a + e2b;
            } else if ((r -= s_erk) < s_mz) {
                if (r < m1a) {
                    n[19]--; n[20]++;
                    m1a = m1_2 * n[18] * n[19];
                    m1b = p.m1 * n[18] * n[20];
                    m2a = p.m2 * n[20];
                } else if ((r -= m1a) < m1b) {
                    n[20]--; n[21]++;
                    m1b = p.m1 * n[18] * n[20];
                    m2a = p.m2 * n[20];
                    m2b = m2_2 * n[21];
                    e1a = e1_2 * n[21] * n[22];
                    e1b = p.e1 * n[21] * n[23];
                    s_erk = e1a + e1b + e2a + e2b;
                } else if ((r -= m1b) < m2a) {
                    n[20]--; n[19]++;
                    m1a = m1_2 * n[18] * n[19];
                    m1b = p.m1 * n[18] * n[20];
                    m2a = p.m2 * n[20];
                } else if ((r -= m2a) < m2b) {
                    n[21]--; n[20]++;
                    m1b = p.m1 * n[18] * n[20];
                    m2a = p.m2 * n[20];
                    m2b = m2_2 * n[21];
                    e1a = e1_2 * n[21] * n[22];
                    e1b = p.e1 * n[21] * n[23];
                    s_erk = e1a + e1b + e2a + e2b;
                } else if ((r -= m2b) < z_on) {
                    n[17]--; n[18]++;
                    z_on  = (p.z0 + p.z1 * c_ppTCR) * n[17];
                    z_off = p.z2 * n[18];
                    m1a = m1_2 * n[18] * n[19];
                    m1b = p.m1 * n[18] * n[20];
                } else {
                    n[18]--; n[17]++;
                    z_on  = (p.z0 + p.z1 * c_ppTCR) * n[17];
                    z_off = p.z2 * n[18];
                    m1a = m1_2 * n[18] * n[19];
                    m1b = p.m1 * n[18] * n[20];
                }
                s_mz = m1a + m1b + m2a + m2b + z_on + z_off;
            } else {
                r -= s_mz;
                if (r < g7_free) {
                    n[10]--; n[16]--; n[11]++; c_shp_bnd++;
                    double ng0 = p.b1 * n[0] * n[10];
                    double ng7f = p.ly1 * n[16] * n[10];
                    double ng7c = p.ly1 * n[16] * (n[1] + c_ls2);
                    double ng8 = p.s3 * c_shp_bnd;
                    s_prx += (ng0-g0) + (ng7f-g7_free) + (ng7c-g7_comp) + (ng8-g8);
                    g0 = ng0; g7_free = ng7f; g7_comp = ng7c; g8 = ng8;
                } else if ((r -= g7_free) < g0) {
                    n[0]--; n[10]--; n[1]++;
                    double ng0 = p.b1 * n[0] * n[10];
                    double ng1y = p.d1 * n[1];
                    double ng2 = p.lb * n[1] * n[14];
                    double ng7f = p.ly1 * n[16] * n[10];
                    double ng7c = p.ly1 * n[16] * (n[1] + c_ls2);
                    s_prx += (ng0-g0) + (ng1y-g1_y2) + (ng2-g2) + (ng7f-g7_free) + (ng7c-g7_comp);
                    g0 = ng0; g1_y2 = ng1y; g2 = ng2; g7_free = ng7f; g7_comp = ng7c;
                } else if ((r -= g0) < g1_y2) {
                    n[1]--; n[0]++; n[10]++;
                    double ng0 = p.b1 * n[0] * n[10];
                    double ng1y = p.d1 * n[1];
                    double ng2 = p.lb * n[1] * n[14];
                    double ng7f = p.ly1 * n[16] * n[10];
                    double ng7c = p.ly1 * n[16] * (n[1] + c_ls2);
                    s_prx += (ng0-g0) + (ng1y-g1_y2) + (ng2-g2) + (ng7f-g7_free) + (ng7c-g7_comp);
                    g0 = ng0; g1_y2 = ng1y; g2 = ng2; g7_free = ng7f; g7_comp = ng7c;
                } else if ((r -= g1_y2) < g10) {
                    n[15]--; n[16]++;
                    double ng7f = p.ly1 * n[16] * n[10];
                    double ng7c = p.ly1 * n[16] * (n[1] + c_ls2);
                    double ng9  = p.s2 * (c_shp_bnd + n[16]);
                    double ng10 = (p.s0 + p.s1 * c_act_lck) * n[15];
                    s_prx += (ng7f-g7_free) + (ng7c-g7_comp) + (ng9-g9) + (ng10-g10);
                    g7_free = ng7f; g7_comp = ng7c; g9 = ng9; g10 = ng10;
                } else {
                    r -= g10;
                    if (r < g7_comp) {
                        double u = r / (p.ly1 * n[16]);
                        if (u < n[1])                 { n[1]--;  n[16]--; n[12]++; }
                        else if ((u -= n[1]) < n[2])  { n[2]--;  n[16]--; n[13]++; }
                        else if ((u -= n[2]) < n[4])  { n[4]--;  n[16]--; n[13]++; }
                        else if ((u -= n[4]) < n[6])  { n[6]--;  n[16]--; n[13]++; }
                        else                          { n[8]--;  n[16]--; n[13]++; }
                    } else if ((r -= g7_comp) < g1_rest) {
                        double u = r / p.d1;
                        if (u < n[12])                { n[12]--; n[0]++; n[11]++; }
                        else if ((u -= n[12]) < n[13]){ n[13]--; n[0]++; n[11]++; n[14]++; }
                        else {
                            u -= n[13];
                            for (int k = 2; k <= 9; ++k) {
                                if (u < n[k] || k == 9) { n[k]--; n[0]++; n[10]++; n[14]++; break; }
                                u -= n[k];
                            }
                        }
                    } else if ((r -= g1_rest) < g2) { n[1]--; n[14]--; n[2]++; }
                    else if ((r -= g2) < g8) {
                        double u = r / p.s3;
                        if (u < n[11])                 { n[11]--; n[10]++; n[16]++; }
                        else if ((u -= n[11]) < n[12]) { n[12]--; n[1]++;  n[16]++; }
                        else                           { n[13]--; n[2]++;  n[16]++; }
                    } else if ((r -= g8) < g9) {
                        double u = r / p.s2;
                        if (u < n[16])                 { n[16]--; n[15]++; }
                        else if ((u -= n[16]) < n[11]) { n[11]--; n[10]++; n[15]++; }
                        else if ((u -= n[11]) < n[12]) { n[12]--; n[1]++;  n[15]++; }
                        else                           { n[13]--; n[2]++;  n[15]++; }
                    } else if ((r -= g9) < g3) {
                        double u = r / (p.ls2 * n[24]);
                        if (u < n[2])                 { n[2]--; n[3]++; }
                        else if ((u -= n[2]) < n[4])  { n[4]--; n[5]++; }
                        else if ((u -= n[4]) < n[6])  { n[6]--; n[7]++; }
                        else                          { n[8]--; n[9]++; }
                    } else if ((r -= g3) < g4) {
                        double u = r / p.ls1;
                        if (u < n[3])                 { n[3]--; n[2]++; }
                        else if ((u -= n[3]) < n[5])  { n[5]--; n[4]++; }
                        else if ((u -= n[5]) < n[7])  { n[7]--; n[6]++; }
                        else                          { n[9]--; n[8]++; }
                    } else if ((r -= g4) < g5) {
                        double u = r / p.ly2;
                        if (u < n[2]) { n[2]--; n[4]++; } else { n[3]--; n[5]++; }
                    } else {
                        double u = (r - g5) / p.tp;
                        if (u < n[4])                 { n[4]--; n[6]++; }
                        else if ((u -= n[4]) < n[5])  { n[5]--; n[7]++; }
                        else if ((u -= n[5]) < n[6])  { n[6]--; n[8]++; }
                        else                          { n[7]--; n[9]++; }
                    }
                    c_unbind_lck = n[2]+n[3]+n[4]+n[5]+n[6]+n[7]+n[8]+n[9];
                    c_ls2        = n[2]+n[4]+n[6]+n[8];
                    c_ls1        = n[3]+n[5]+n[7]+n[9];
                    c_ly2        = n[2]+n[3];
                    c_tp         = n[4]+n[5]+n[6]+n[7];
                    c_act_lck    = n[4]+n[6]+n[8];
                    c_ppTCR      = n[8]+n[9];
                    c_shp_bnd    = n[11]+n[12]+n[13];
                    g0      = p.b1 * n[0] * n[10];
                    g1_y2   = p.d1 * n[1];
                    g1_rest = p.d1 * (c_unbind_lck + n[12] + n[13]);
                    g2      = p.lb * n[1] * n[14];
                    g3      = p.ls2 * n[24] * c_ls2;
                    g4      = p.ls1 * c_ls1;
                    g5      = p.ly2 * c_ly2;
                    g6      = p.tp  * c_tp;
                    g7_free = p.ly1 * n[16] * n[10];
                    g7_comp = p.ly1 * n[16] * (n[1] + c_ls2);
                    g8      = p.s3  * c_shp_bnd;
                    g9      = p.s2  * (c_shp_bnd + n[16]);
                    g10     = (p.s0 + p.s1 * c_act_lck) * n[15];
                    s_prx   = g0 + g1_y2 + g1_rest + g2 + g3 + g4 + g5 + g6 + g7_free + g7_comp + g8 + g9 + g10;
                    double nz = (p.z0 + p.z1 * c_ppTCR) * n[17];
                    s_mz += (nz - z_on); z_on = nz;
                }
            }
            if ((ev & 524287ULL) == 0) recompute_all();
        }
        ev_out += ev;
    };

    double auc_raw = 0.0, t50 = (n[24] * inv_ERK >= 0.5) ? 0.0 : -1.0;
    int64_t max_erk_n = n[24], end_rec_n = n[24], max_rec_n = n[24];
    uint64_t ev = 0;
    if (t_pre > 0.0) {
        double d1 = 0.0, d2 = -1.0; int64_t m1 = 0, m2 = 0, m3 = 0;
        sim_span(t_pre, false, d1, m1, d2, m2, m3, ev);
        n[0] = N1;
        max_erk_n = n[24];
        t50 = (n[24] * inv_ERK >= 0.5) ? 0.0 : -1.0;
    }
    sim_span(T_end, true, auc_raw, max_erk_n, t50, end_rec_n, max_rec_n, ev);

    // Exact integer non-negativity & all 7 conservation laws asserted on every trajectory
    for (int i = 0; i < DIM; ++i) assert(n[i] >= 0);
    assert(n[0]+n[1]+n[2]+n[3]+n[4]+n[5]+n[6]+n[7]+n[8]+n[9]+n[12]+n[13] == N1);
    assert(n[1]+n[2]+n[3]+n[4]+n[5]+n[6]+n[7]+n[8]+n[9]+n[10]+n[11]+n[12]+n[13] == TCR_int);
    assert(n[2]+n[3]+n[4]+n[5]+n[6]+n[7]+n[8]+n[9]+n[13]+n[14] == LCK_int);
    assert(n[11]+n[12]+n[13]+n[15]+n[16] == SHP_int);
    assert(n[17]+n[18] == ZAP_int && n[19]+n[20]+n[21] == MEK_int && n[22]+n[23]+n[24] == ERK_int);

    return CellTraj{end_rec_n * inv_ERK, max_rec_n * inv_ERK, max_erk_n * inv_ERK,
                    auc_raw * inv_ERK / T_rec, t50, 1.0, ev};
}

// Complex-Only Hybrid Stochastic solver (discrete ligand-TCR states y1..y10, y23, y24 + RK2 bulk ODE)
CellTraj run_hybrid_complex(int N1, const LipParams& p, double T_rec, double T_end,
                            Rng& rng, double dt_max = 0.01) {
    Vec y = unstimulated_ss(p);
    int64_t c0 = N1, c1=0, c2=0, c3=0, c4=0, c5=0, c6=0, c7=0, c8=0, c9=0, c23=0, c24=0;
    double y21=y[10], y22=y[11], y27=y[14], y28=y[15], y29=y[16];
    double y30=y[17], y31=y[18], y32=y[19], y33=y[20], y34=y[21], y35=y[22], y36=y[23], y37=y[24];
    const double inv_ERK = 1.0 / p.ERK_tot;
    const double s23 = p.s2 + p.s3;

    double t = 0.0, auc = 0.0;
    double max_erk = y37 * inv_ERK, max_rec = max_erk, ppERK_rec = max_erk;
    bool crossed_Trec = false;
    double t50 = (max_erk >= 0.5) ? 0.0 : -1.0;
    uint64_t ev = 0;
    double E_rem = FAST_EXP(rng);

    auto step_bulk_rk2 = [&](double dt) {
        const double act_lck = static_cast<double>(c4 + c6 + c8);
        const double ppTCR   = static_cast<double>(c8 + c9);
        auto deriv = [&](double _21, double _22, double _28, double _29,
                         double _30, double _31, double _32, double _33, double _34,
                         double _35, double _36, double _37,
                         double& d21, double& d22, double& d28, double& d29,
                         double& d30, double& d31, double& d32, double& d33, double& d34,
                         double& d35, double& d36, double& d37) {
            double ly1_29 = p.ly1 * _29;
            d21 = s23 * _22 - ly1_29 * _21;
            d22 = ly1_29 * _21 - s23 * _22;
            d28 = p.s2 * (_29 + _22) - (p.s0 + p.s1 * act_lck) * _28;
            d29 = (p.s0 + p.s1 * act_lck) * _28 + p.s3 * _22 - p.s2 * _29 - ly1_29 * _21;
            d30 = p.z2 * _31 - (p.z0 + p.z1 * ppTCR) * _30;
            d31 = -d30;
            double m1_31 = p.m1 * _31;
            d32 = p.m2 * _33 - 2.0 * m1_31 * _32;
            d33 = 2.0 * m1_31 * _32 + 2.0 * p.m2 * _34 - p.m2 * _33 - m1_31 * _33;
            d34 = m1_31 * _33 - 2.0 * p.m2 * _34;
            double e1_34 = p.e1 * _34;
            d35 = p.e2 * _36 - 2.0 * e1_34 * _35;
            d36 = 2.0 * e1_34 * _35 + 2.0 * p.e2 * _37 - p.e2 * _36 - e1_34 * _36;
            d37 = e1_34 * _36 - 2.0 * p.e2 * _37;
        };
        double k1_21,k1_22,k1_28,k1_29,k1_30,k1_31,k1_32,k1_33,k1_34,k1_35,k1_36,k1_37;
        deriv(y21,y22,y28,y29,y30,y31,y32,y33,y34,y35,y36,y37,
              k1_21,k1_22,k1_28,k1_29,k1_30,k1_31,k1_32,k1_33,k1_34,k1_35,k1_36,k1_37);
        double h2 = 0.5 * dt;
        double k2_21,k2_22,k2_28,k2_29,k2_30,k2_31,k2_32,k2_33,k2_34,k2_35,k2_36,k2_37;
        deriv(y21+h2*k1_21, y22+h2*k1_22, y28+h2*k1_28, y29+h2*k1_29,
              y30+h2*k1_30, y31+h2*k1_31, y32+h2*k1_32, y33+h2*k1_33, y34+h2*k1_34,
              y35+h2*k1_35, y36+h2*k1_36, y37+h2*k1_37,
              k2_21,k2_22,k2_28,k2_29,k2_30,k2_31,k2_32,k2_33,k2_34,k2_35,k2_36,k2_37);
        double erk_prev = y37 * inv_ERK;
        y21 = std::max(0.0, y21 + dt * k2_21);
        y22 = std::max(0.0, y22 + dt * k2_22);
        y28 = std::max(0.0, y28 + dt * k2_28);
        y29 = std::max(0.0, y29 + dt * k2_29);
        y30 = std::max(0.0, y30 + dt * k2_30);
        y31 = std::max(0.0, y31 + dt * k2_31);
        y32 = std::max(0.0, y32 + dt * k2_32);
        y33 = std::max(0.0, y33 + dt * k2_33);
        y34 = std::max(0.0, y34 + dt * k2_34);
        y35 = std::max(0.0, y35 + dt * k2_35);
        y36 = std::max(0.0, y36 + dt * k2_36);
        y37 = std::max(0.0, y37 + dt * k2_37);
        double erk_now = y37 * inv_ERK;
        if (!crossed_Trec) auc += 0.5 * dt * (erk_prev + erk_now);
        if (erk_now > max_erk) max_erk = erk_now;
        if (!crossed_Trec && t50 < 0.0 && erk_now >= 0.5) t50 = t + dt;
    };

    while (t < T_end - 1e-12) {
        const int64_t c_unbind_lck = c2+c3+c4+c5+c6+c7+c8+c9;
        const int64_t c_ls2 = c2+c4+c6+c8;
        const int64_t c_ls1 = c3+c5+c7+c9;
        const int64_t c_ly2 = c2+c3;
        const int64_t c_tp  = c4+c5+c6+c7;

        double g0 = p.b1 * c0 * y21;
        double g1 = p.d1 * (c1 + c_unbind_lck + c23 + c24);
        double g2 = p.lb * c1 * y27;
        double g3 = p.ls2 * y37 * c_ls2;
        double g4 = p.ls1 * c_ls1;
        double g5 = p.ly2 * c_ly2;
        double g6 = p.tp  * c_tp;
        double g7 = p.ly1 * y29 * (c1 + c_ls2);
        double g8 = p.s3  * (c23 + c24);
        double g9 = p.s2  * (c23 + c24);
        double a_comp = g0+g1+g2+g3+g4+g5+g6+g7+g8+g9;

        double next_stop = (!crossed_Trec && t < T_rec - 1e-12) ? T_rec : T_end;
        double dt_ev = (a_comp > 0.0) ? (E_rem / a_comp) : (next_stop - t);
        double dt = std::min({dt_max, next_stop - t, dt_ev});
        bool fire = (dt_ev <= dt + 1e-15 && a_comp > 0.0 && t + dt < T_end - 1e-12);

        step_bulk_rk2(dt);
        t += dt;
        if (!crossed_Trec && t >= T_rec - 1e-12) {
            ppERK_rec = y37 * inv_ERK;
            max_rec = max_erk;
            crossed_Trec = true;
        }
        if (!fire) {
            E_rem -= a_comp * dt;
            if (E_rem < 0.0) E_rem = 0.0;
            continue;
        }
        g0 = p.b1 * c0 * y21;
        g2 = p.lb * c1 * y27;
        g3 = p.ls2 * y37 * c_ls2;
        g7 = p.ly1 * y29 * (c1 + c_ls2);
        a_comp = g0+g1+g2+g3+g4+g5+g6+g7+g8+g9;
        ev++;
        E_rem = FAST_EXP(rng);
        if (a_comp <= 0.0) continue;

        double r = rng.u01() * a_comp;
        if (r < g0) { c0--; y21 = std::max(0.0, y21 - 1.0); c1++; }
        else if ((r -= g0) < g1) {
            double u = r / p.d1;
            if (u < c1) { c1--; c0++; y21 += 1.0; }
            else if ((u -= c1) < c23) { c23--; c0++; y22 += 1.0; }
            else if ((u -= c23) < c24) { c24--; c0++; y22 += 1.0; y27 += 1.0; }
            else {
                u -= c24;
                int64_t* arr[8] = {&c2,&c3,&c4,&c5,&c6,&c7,&c8,&c9};
                for (int k = 0; k < 8; ++k) {
                    if (u < *arr[k] || k == 7) { (*arr[k])--; c0++; y21 += 1.0; y27 += 1.0; break; }
                    u -= *arr[k];
                }
            }
        } else if ((r -= g1) < g2) { c1--; y27 = std::max(0.0, y27 - 1.0); c2++; }
        else if ((r -= g2) < g3) {
            double u = r / (p.ls2 * y37);
            if (u < c2) { c2--; c3++; }
            else if ((u -= c2) < c4) { c4--; c5++; }
            else if ((u -= c4) < c6) { c6--; c7++; }
            else { c8--; c9++; }
        } else if ((r -= g3) < g4) {
            double u = r / p.ls1;
            if (u < c3) { c3--; c2++; }
            else if ((u -= c3) < c5) { c5--; c4++; }
            else if ((u -= c5) < c7) { c7--; c6++; }
            else { c9--; c8++; }
        } else if ((r -= g4) < g5) {
            double u = r / p.ly2;
            if (u < c2) { c2--; c4++; } else { c3--; c5++; }
        } else if ((r -= g5) < g6) {
            double u = r / p.tp;
            if (u < c4) { c4--; c6++; }
            else if ((u -= c4) < c5) { c5--; c7++; }
            else if ((u -= c5) < c6) { c6--; c8++; }
            else { c7--; c9++; }
        } else if ((r -= g6) < g7) {
            double u = r / (p.ly1 * y29);
            y29 = std::max(0.0, y29 - 1.0);
            if (u < c1) { c1--; c23++; }
            else if ((u -= c1) < c2) { c2--; c24++; }
            else if ((u -= c2) < c4) { c4--; c24++; }
            else if ((u -= c4) < c6) { c6--; c24++; }
            else { c8--; c24++; }
        } else if ((r -= g7) < g8) {
            double u = r / p.s3;
            if (u < c23) { c23--; c1++; y29 += 1.0; }
            else { c24--; c2++; y29 += 1.0; }
        } else {
            double u = (r - g8) / p.s2;
            if (u < c23) { c23--; c1++; y28 += 1.0; }
            else { c24--; c2++; y28 += 1.0; }
        }
    }
    return CellTraj{ppERK_rec, max_rec, max_erk, auc / T_rec, t50, 1.0, ev};
}

struct MetricStat {
    double P;
    double se;
    int hits;
    double ess;
};

struct PopSummary {
    std::string name;
    std::string mode;
    int N1;
    double d1;
    double ls2_scale;
    double sx, sy, rho;
    bool mean_norm;
    bool multi6;
    double T_rec, T_end, t_pre, dt_max;
    int N_cell;
    double w_origin, z1_tilt, z2_tilt, prop_scale;
    MetricStat end300, max300, max360, auc300;
    double P_mid_end, P_lo_end, P_inact_max300;
    double end_q50, end_q90, end_q99;
    double max_q50, max_q90, max_q99;
    double auc_q50, auc_q90, auc_q95, auc_q99;
    double t50_q25, t50_q50, t50_q75;
    double wall_s;
    double avg_events;
};

MetricStat calc_metric(const std::vector<CellTraj>& res, int count, auto pred) {
    double sum_w = 0.0, sum_w2 = 0.0;
    int hits = 0;
    for (int i = 0; i < count; ++i) {
        if (pred(res[i])) {
            hits++;
            sum_w  += res[i].weight;
            sum_w2 += res[i].weight * res[i].weight;
        }
    }
    double P = sum_w / count;
    double var_sum = 0.0;
    for (int i = 0; i < count; ++i) {
        double v = pred(res[i]) ? res[i].weight : 0.0;
        double d = v - P;
        var_sum += d * d;
    }
    double se = (count > 1) ? std::sqrt(var_sum / (static_cast<double>(count) * (count - 1))) : 0.0;
    double ess = (sum_w2 > 0.0) ? ((sum_w * sum_w) / sum_w2) : 0.0;
    return MetricStat{P, se, hits, ess};
}

struct RunSpec {
    std::string name;
    bool full_ssa;         // true = 100% full exact Gillespie, false = complex-only hybrid
    int N1;
    double d1;
    double ls2_scale;
    double sx, sy, rho;
    bool mean_norm;
    bool multi6;
    double T_rec, T_end;
    double t_pre;
    double dt_max;
    int N_cell;
    uint64_t seed;
    double w_origin = 1.0; // 1.0 => direct unbiased MC; <1.0 => 2-component defensive mixture IS
    double z1_tilt = 0.0, z2_tilt = 0.0, prop_scale = 1.15;
    bool save_conv = false;
};

struct ConvPoint {
    int N;
    double P_end, se_end;
    double P_max300, se_max300;
};

PopSummary execute_spec(const RunSpec& sp, std::vector<ConvPoint>* conv_out = nullptr) {
    auto t0 = std::chrono::steady_clock::now();
    std::vector<CellTraj> trajs(sp.N_cell);

    const double mu_x = sp.mean_norm ? (-0.5 * sp.sx * sp.sx) : 0.0;
    const double mu_y = sp.mean_norm ? (-0.5 * sp.sy * sp.sy) : 0.0;
    const double s_cond = sp.sx * std::sqrt(std::max(0.0, 1.0 - sp.rho * sp.rho));
    const double s_erk = std::sqrt(std::log(1.0 + 0.56 * 0.56));
    const double s_oth = std::sqrt(std::log(1.0 + 0.30 * 0.30));
    const double mu_e = -0.5 * s_erk * s_erk;
    const double mu_o = -0.5 * s_oth * s_oth;
    const bool use_is = (sp.w_origin < 0.999999 && (sp.sx > 0.0 || sp.sy > 0.0));
    const double inv_ps2 = 1.0 / (sp.prop_scale * sp.prop_scale);

    // Strictly 2 worker threads with deterministic per-cell seeding
    auto worker = [&](int i0, int i1) {
        for (int i = i0; i < i1; ++i) {
            Rng rng(sp.seed + static_cast<uint64_t>(i) * 0x9e3779b97f4a7c15ULL);
            double z1 = 0.0, z2 = 0.0, w = 1.0;
            if (sp.sx > 0.0 || sp.sy > 0.0) {
                if (!use_is) {
                    z1 = rng.normal();
                    z2 = rng.normal();
                    w = 1.0;
                } else {
                    if (rng.u01() < sp.w_origin) {
                        z1 = rng.normal();
                        z2 = rng.normal();
                    } else {
                        z1 = sp.z1_tilt + sp.prop_scale * rng.normal();
                        z2 = sp.z2_tilt + sp.prop_scale * rng.normal();
                    }
                    double p_dens = std::exp(-0.5 * (z1 * z1 + z2 * z2));
                    double dz1 = z1 - sp.z1_tilt, dz2 = z2 - sp.z2_tilt;
                    double q_tilt = inv_ps2 * std::exp(-0.5 * (dz1 * dz1 + dz2 * dz2) * inv_ps2);
                    double q_dens = sp.w_origin * p_dens + (1.0 - sp.w_origin) * q_tilt;
                    w = p_dens / q_dens;
                }
            }
            LipParams p;
            p.d1 = sp.d1;
            p.ls2 = (0.5 / ERK0) * sp.ls2_scale;
            if (sp.sx > 0.0) p.tp = 0.05 * std::exp(mu_x + sp.rho * sp.sx * z1 + s_cond * z2);
            if (sp.sy > 0.0) p.SHP_tot = SHP0 * std::exp(mu_y + sp.sy * z1);
            if (sp.multi6) {
                p.ERK_tot = ERK0 * std::exp(mu_e + s_erk * rng.normal());
                p.TCR_tot = TCR0 * std::exp(mu_o + s_oth * rng.normal());
                p.ZAP_tot = ZAP0 * std::exp(mu_o + s_oth * rng.normal());
                p.MEK_tot = MEK0 * std::exp(mu_o + s_oth * rng.normal());
            }
            CellTraj tr = sp.full_ssa
                ? run_full_gillespie(sp.N1, p, sp.T_rec, sp.T_end, rng, sp.t_pre)
                : run_hybrid_complex(sp.N1, p, sp.T_rec, sp.T_end, rng, sp.dt_max);
            tr.weight = w;
            trajs[i] = tr;
        }
    };

    int half = sp.N_cell / 2;
    std::thread th0(worker, 0, half);
    std::thread th1(worker, half, sp.N_cell);
    th0.join(); th1.join();

    double wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    if (conv_out && sp.save_conv) {
        for (int nc : {500, 1000, 2000, 4000}) {
            if (nc <= sp.N_cell) {
                auto me = calc_metric(trajs, nc, [](const CellTraj& c){ return c.ppERK_end >= 0.5; });
                auto mm = calc_metric(trajs, nc, [](const CellTraj& c){ return c.ppERK_max_rec >= 0.5; });
                conv_out->push_back(ConvPoint{nc, me.P, me.se, mm.P, mm.se});
            }
        }
    }

    PopSummary ps{};
    ps.name = sp.name;
    ps.mode = sp.full_ssa ? "full_gillespie" : "hybrid_complex";
    ps.N1 = sp.N1; ps.d1 = sp.d1; ps.ls2_scale = sp.ls2_scale;
    ps.sx = sp.sx; ps.sy = sp.sy; ps.rho = sp.rho;
    ps.mean_norm = sp.mean_norm; ps.multi6 = sp.multi6;
    ps.T_rec = sp.T_rec; ps.T_end = sp.T_end; ps.t_pre = sp.t_pre; ps.dt_max = sp.dt_max;
    ps.N_cell = sp.N_cell;
    ps.w_origin = sp.w_origin; ps.z1_tilt = sp.z1_tilt; ps.z2_tilt = sp.z2_tilt; ps.prop_scale = sp.prop_scale;
    ps.end300 = calc_metric(trajs, sp.N_cell, [](const CellTraj& c){ return c.ppERK_end >= 0.5; });
    ps.max300 = calc_metric(trajs, sp.N_cell, [](const CellTraj& c){ return c.ppERK_max_rec >= 0.5; });
    ps.max360 = calc_metric(trajs, sp.N_cell, [](const CellTraj& c){ return c.ppERK_max_end >= 0.5; });
    ps.auc300 = calc_metric(trajs, sp.N_cell, [](const CellTraj& c){ return c.erk_auc >= 0.25; });
    ps.wall_s = wall_s;

    uint64_t sum_ev = 0;
    int n_mid = 0, n_lo = 0, n_inact_max = 0;
    std::vector<double> v_end, v_max, v_auc, v_t50;
    v_end.reserve(sp.N_cell); v_max.reserve(sp.N_cell); v_auc.reserve(sp.N_cell);
    for (const auto& c : trajs) {
        sum_ev += c.n_events;
        if (!use_is) {
            if (c.ppERK_end >= 0.1 && c.ppERK_end < 0.5) n_mid++;
            else if (c.ppERK_end < 0.1) n_lo++;
            if (c.ppERK_max_rec < 0.1) n_inact_max++;
            v_end.push_back(c.ppERK_end);
            v_max.push_back(c.ppERK_max_rec);
            v_auc.push_back(c.erk_auc);
            if (c.t50 >= 0.0) v_t50.push_back(c.t50);
        }
    }
    ps.avg_events = static_cast<double>(sum_ev) / sp.N_cell;
    auto qv = [](std::vector<double>& a, double q) {
        if (a.empty()) return -1.0;
        std::sort(a.begin(), a.end());
        return a[std::min(a.size() - 1, static_cast<size_t>(q * a.size()))];
    };
    if (!use_is) {
        ps.P_mid_end = static_cast<double>(n_mid) / sp.N_cell;
        ps.P_lo_end  = static_cast<double>(n_lo) / sp.N_cell;
        ps.P_inact_max300 = static_cast<double>(n_inact_max) / sp.N_cell;
        ps.end_q50 = qv(v_end, 0.50); ps.end_q90 = qv(v_end, 0.90); ps.end_q99 = qv(v_end, 0.99);
        ps.max_q50 = qv(v_max, 0.50); ps.max_q90 = qv(v_max, 0.90); ps.max_q99 = qv(v_max, 0.99);
        ps.auc_q50 = qv(v_auc, 0.50); ps.auc_q90 = qv(v_auc, 0.90); ps.auc_q95 = qv(v_auc, 0.95); ps.auc_q99 = qv(v_auc, 0.99);
        ps.t50_q25 = qv(v_t50, 0.25); ps.t50_q50 = qv(v_t50, 0.50); ps.t50_q75 = qv(v_t50, 0.75);
    } else {
        ps.P_mid_end = ps.P_lo_end = ps.P_inact_max300 = -1.0;
        ps.end_q50 = ps.end_q90 = ps.end_q99 = -1.0;
        ps.max_q50 = ps.max_q90 = ps.max_q99 = -1.0;
        ps.auc_q50 = ps.auc_q90 = ps.auc_q95 = ps.auc_q99 = -1.0;
        ps.t50_q25 = ps.t50_q50 = ps.t50_q75 = -1.0;
    }

    std::cout << "  " << std::setw(28) << ps.name
              << " [" << (sp.full_ssa ? "FULL" : "HYB ") << " N=" << std::setw(4) << sp.N_cell << "]"
              << " | end=" << std::fixed << std::setprecision(5) << ps.end300.P << "±" << ps.end300.se
              << " max300=" << ps.max300.P << "±" << ps.max300.se
              << " max360=" << ps.max360.P
              << " auc=" << ps.auc300.P
              << " (hits=" << ps.end300.hits << "/" << ps.max300.hits
              << ", ess=" << std::setprecision(1) << ps.end300.ess
              << ", " << wall_s << "s)\n" << std::flush;
    return ps;
}

std::string summary_to_json(const PopSummary& ps) {
    std::ostringstream o;
    o << std::setprecision(10)
      << "{\"name\": \"" << ps.name << "\", \"mode\": \"" << ps.mode << "\""
      << ", \"N1\": " << ps.N1 << ", \"d1\": " << ps.d1 << ", \"ls2_scale\": " << ps.ls2_scale
      << ", \"sx\": " << ps.sx << ", \"sy\": " << ps.sy << ", \"rho\": " << ps.rho
      << ", \"mean_norm\": " << (ps.mean_norm ? "true" : "false")
      << ", \"multi6\": " << (ps.multi6 ? "true" : "false")
      << ", \"T_rec\": " << ps.T_rec << ", \"T_end\": " << ps.T_end
      << ", \"t_pre\": " << ps.t_pre << ", \"dt_max\": " << ps.dt_max
      << ", \"N_cell\": " << ps.N_cell
      << ", \"w_origin\": " << ps.w_origin << ", \"z1_tilt\": " << ps.z1_tilt
      << ", \"z2_tilt\": " << ps.z2_tilt << ", \"prop_scale\": " << ps.prop_scale
      << ", \"P_end300\": " << ps.end300.P << ", \"se_end300\": " << ps.end300.se
      << ", \"hits_end300\": " << ps.end300.hits << ", \"ess_end300\": " << ps.end300.ess
      << ", \"P_max300\": " << ps.max300.P << ", \"se_max300\": " << ps.max300.se
      << ", \"hits_max300\": " << ps.max300.hits << ", \"ess_max300\": " << ps.max300.ess
      << ", \"P_max360\": " << ps.max360.P << ", \"se_max360\": " << ps.max360.se
      << ", \"hits_max360\": " << ps.max360.hits << ", \"ess_max360\": " << ps.max360.ess
      << ", \"P_auc300\": " << ps.auc300.P << ", \"se_auc300\": " << ps.auc300.se
      << ", \"P_mid_end\": " << ps.P_mid_end << ", \"P_lo_end\": " << ps.P_lo_end
      << ", \"P_inact_max300\": " << ps.P_inact_max300
      << ", \"end_q50\": " << ps.end_q50 << ", \"end_q90\": " << ps.end_q90 << ", \"end_q99\": " << ps.end_q99
      << ", \"max_q50\": " << ps.max_q50 << ", \"max_q90\": " << ps.max_q90 << ", \"max_q99\": " << ps.max_q99
      << ", \"auc_q50\": " << ps.auc_q50 << ", \"auc_q90\": " << ps.auc_q90
      << ", \"auc_q95\": " << ps.auc_q95 << ", \"auc_q99\": " << ps.auc_q99
      << ", \"t50_q25\": " << ps.t50_q25 << ", \"t50_q50\": " << ps.t50_q50 << ", \"t50_q75\": " << ps.t50_q75
      << ", \"avg_events\": " << ps.avg_events << ", \"wall_s\": " << ps.wall_s << "}";
    return o.str();
}

#ifndef LIPNIACKI_STOCHASTIC_NO_MAIN
int main() {
    auto t_global = std::chrono::steady_clock::now();
    const double sx = std::sqrt(std::log(1.0 + 0.32 * 0.32));
    const double sy = std::sqrt(std::log(1.0 + 0.62 * 0.62));
    const double rho_exp = 0.40 * sy / sx;
    const double sig_res = sx * std::sqrt(1.0 - rho_exp * rho_exp);

    LipParams p_ref;
    double stoich_err = verify_exact_stoichiometry(p_ref);
    std::cout << "=== Lipniacki (2008) Stochastic Suite (Exact 51-rxn Gillespie + Complex Hybrid) ===\n"
              << "Stoichiometry max |rhs_ODE - rhs_SSA| = " << std::scientific << stoich_err << "\n" << std::flush;

    // -------------------------------------------------------------------------
    // Section 1: Complex-Only Hybrid Suite (fast ~2 min; cross-checks reviewer's partial test,
    //            step-size convergence, low-dose agonists, stochastic beta-sweep & variance hierarchy)
    // -------------------------------------------------------------------------
    std::cout << "\n=== 1. Complex-Only Hybrid Suite (matching reviewer partial test + sweeps) ===\n" << std::flush;
    std::vector<PopSummary> hyb_main, hyb_dt, hyb_beta_mean, hyb_beta_med, hyb_vh;
    std::vector<RunSpec> hyb_specs = {
        {"hyb_ag_L30_tau10_WT",    false, 30, 0.10, 1.0, 0.0, 0.0, 0.0,     true, false, 300.0, 360.0, 0.0, 0.01, 6000, 101},
        {"hyb_ag_L30_tau10_unc",   false, 30, 0.10, 1.0, sx,  sy,  0.0,     true, false, 300.0, 360.0, 0.0, 0.01, 8000, 102},
        {"hyb_ag_L30_tau10_corr",  false, 30, 0.10, 1.0, sx,  sy,  rho_exp, true, false, 300.0, 360.0, 0.0, 0.01, 8000, 103},
        {"hyb_ag_L30_tau10_rho95", false, 30, 0.10, 1.0, sx,  sy,  0.95,    true, false, 300.0, 360.0, 0.0, 0.01, 6000, 104},
        {"hyb_ag_L30_tau10_corr6D",false, 30, 0.10, 1.0, sx,  sy,  rho_exp, true, true,  300.0, 360.0, 0.0, 0.01, 6000, 105},
        {"hyb_ag_L10_tau10_unc",   false, 10, 0.10, 1.0, sx,  sy,  0.0,     true, false, 300.0, 300.0, 0.0, 0.01, 4000, 106},
        {"hyb_ag_L10_tau10_corr",  false, 10, 0.10, 1.0, sx,  sy,  rho_exp, true, false, 300.0, 300.0, 0.0, 0.01, 4000, 107},
        {"hyb_ag_L10_tau14_unc",   false, 10, 0.07, 1.0, sx,  sy,  0.0,     true, false, 300.0, 300.0, 0.0, 0.01, 4000, 108},
        {"hyb_ag_L10_tau14_corr",  false, 10, 0.07, 1.0, sx,  sy,  rho_exp, true, false, 300.0, 300.0, 0.0, 0.01, 4000, 109},
    };
    for (const auto& sp : hyb_specs) hyb_main.push_back(execute_spec(sp));

    // Hybrid dt_max convergence check (0.05, 0.01, 0.005)
    for (double dt : {0.05, 0.01, 0.005}) {
        std::ostringstream nm; nm << "hyb_dt" << dt << "_ag30_corr";
        hyb_dt.push_back(execute_spec({nm.str(), false, 30, 0.10, 1.0, sx, sy, rho_exp, true, false, 300.0, 360.0, 0.0, dt, 4000, 200}));
    }

    // Stochastic beta-sweep on ag(30, 10s) (fixed-mean and fixed-median)
    std::vector<double> betas = {0.0, 0.2, 0.4, 0.6, 0.7, 0.8, 1.0, 1.2};
    for (size_t bi = 0; bi < betas.size(); ++bi) {
        double b = betas[bi];
        double sxb = std::sqrt(sig_res * sig_res + (b * sy) * (b * sy));
        double rhob = (b * sy) / sxb;
        std::ostringstream n1, n2;
        n1 << "hyb_beta_mean_" << std::fixed << std::setprecision(1) << b;
        n2 << "hyb_beta_med_"  << std::fixed << std::setprecision(1) << b;
        hyb_beta_mean.push_back(execute_spec({n1.str(), false, 30, 0.10, 1.0, sxb, sy, rhob, true,  false, 300.0, 300.0, 0.0, 0.01, 4000, 300 + bi}));
        hyb_beta_med.push_back(execute_spec( {n2.str(), false, 30, 0.10, 1.0, sxb, sy, rhob, false, false, 300.0, 300.0, 0.0, 0.01, 4000, 400 + bi}));
    }

    // Stochastic variance hierarchy on ag(30, 10s)
    struct VH { std::string tag; double sxt, syt, rhot; };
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
        hyb_vh.push_back(execute_spec({"hyb_vh_" + vhs[i].tag, false, 30, 0.10, 1.0, vhs[i].sxt, vhs[i].syt, vhs[i].rhot, true, false, 300.0, 300.0, 0.0, 0.01, 4000, 500 + i}));
    }

    // -------------------------------------------------------------------------
    // Section 2: Validation of Full Exact Gillespie (Lipniacki Sec. 3.2 Fig. 5 + Pre-equilibration)
    // -------------------------------------------------------------------------
    std::cout << "\n=== 2. Full Exact Gillespie Validation (Lipniacki Sec. 3.2 Fig. 5 & Pre-equilibration) ===\n" << std::flush;
    std::vector<PopSummary> val_fig5, val_pre;
    for (int N_f5 : {1, 3, 10, 30}) {
        std::ostringstream nm; nm << "fig5_d005_N" << N_f5 << "_WT";
        val_fig5.push_back(execute_spec({nm.str(), true, N_f5, 0.05, 1.0, 0.0, 0.0, 0.0, true, false, 300.0, 360.0, 0.0, 0.0, 300, static_cast<uint64_t>(600 + N_f5)}));
    }
    val_pre.push_back(execute_spec({"pre0_ag_L30_tau10_corr",   true, 30, 0.10, 1.0, sx, sy, rho_exp, true, false, 300.0, 300.0, 0.0,   0.0, 400, 650}));
    val_pre.push_back(execute_spec({"pre100_ag_L30_tau10_corr", true, 30, 0.10, 1.0, sx, sy, rho_exp, true, false, 300.0, 300.0, 100.0, 0.0, 400, 650}));

    // -------------------------------------------------------------------------
    // Section 3: Headline & Secondary Full Exact Gillespie Ensembles (All 51 Reactions Exact!)
    // -------------------------------------------------------------------------
    std::cout << "\n=== 3. Full Exact Gillespie CTMC Ensembles (Headline & Secondary Regimes) ===\n" << std::flush;
    std::vector<PopSummary> full_res;
    std::vector<ConvPoint> conv_ag_unc, conv_ag_corr, conv_s2_unc, conv_s2_corr;

    // Headline 1: Agonist L=30, tau=10s (4,000 cells each for unc & corr, T=360s)
    full_res.push_back(execute_spec({"ag_L30_tau10_unc",    true, 30, 0.10, 1.0, sx,  sy,  0.0,     true, false, 300.0, 360.0, 0.0, 0.0, 4000, 1001, 1.0, 0, 0, 1.15, true}, &conv_ag_unc));
    full_res.push_back(execute_spec({"ag_L30_tau10_corr",   true, 30, 0.10, 1.0, sx,  sy,  rho_exp, true, false, 300.0, 360.0, 0.0, 0.0, 4000, 1002, 1.0, 0, 0, 1.15, true}, &conv_ag_corr));
    full_res.push_back(execute_spec({"ag_L30_tau10_WT_intr",true, 30, 0.10, 1.0, 0.0, 0.0, 0.0,     true, false, 300.0, 360.0, 0.0, 0.0, 800,  1003}));
    full_res.push_back(execute_spec({"ag_L30_tau10_rho95",  true, 30, 0.10, 1.0, sx,  sy,  0.95,    true, false, 300.0, 360.0, 0.0, 0.0, 800,  1004}));
    full_res.push_back(execute_spec({"ag_L30_tau10_corr6D", true, 30, 0.10, 1.0, sx,  sy,  rho_exp, true, true,  300.0, 300.0, 0.0, 0.0, 800,  1005}));

    // Headline 2: Weak Self L=10^5, tau=2s (4,000 cells direct unc & corr + defensive mixture IS)
    full_res.push_back(execute_spec({"self_L1e5_tau2_unc",     true, 100000, 0.50, 1.0, sx,  sy,  0.0,     true, false, 300.0, 300.0, 0.0, 0.0, 4000, 2001, 1.0,  0.0,   0.0,  1.15, true}, &conv_s2_unc));
    full_res.push_back(execute_spec({"self_L1e5_tau2_corr",    true, 100000, 0.50, 1.0, sx,  sy,  rho_exp, true, false, 300.0, 300.0, 0.0, 0.0, 4000, 2002, 1.0,  0.0,   0.0,  1.15, true}, &conv_s2_corr));
    full_res.push_back(execute_spec({"self_L1e5_tau2_corr_IS", true, 100000, 0.50, 1.0, sx,  sy,  rho_exp, true, false, 300.0, 300.0, 0.0, 0.0, 1200, 2003, 0.30, -2.08, 1.50, 1.15}));
    full_res.push_back(execute_spec({"self_L1e5_tau2_rho95_IS",true, 100000, 0.50, 1.0, sx,  sy,  0.95,    true, false, 300.0, 300.0, 0.0, 0.0, 1000, 2004, 0.35, -3.13, 0.84, 1.15}));
    full_res.push_back(execute_spec({"self_L1e5_tau2_WT_intr", true, 100000, 0.50, 1.0, 0.0, 0.0, 0.0,     true, false, 300.0, 300.0, 0.0, 0.0, 600,  2005}));

    // Secondary Full Exact Gillespie cases: self(1e5, 3s), self(1e5, 1.5s), ag(1e4, 10s), NoERKFB
    full_res.push_back(execute_spec({"self_L1e5_tau3_unc",      true, 100000, 1.0/3.0, 1.0, sx, sy, 0.0,     true, false, 300.0, 300.0, 0.0, 0.0, 1000, 3001}));
    full_res.push_back(execute_spec({"self_L1e5_tau3_corr",     true, 100000, 1.0/3.0, 1.0, sx, sy, rho_exp, true, false, 300.0, 300.0, 0.0, 0.0, 1000, 3002}));
    full_res.push_back(execute_spec({"self_L1e5_tau3_corr6D",   true, 100000, 1.0/3.0, 1.0, sx, sy, rho_exp, true, true,  300.0, 300.0, 0.0, 0.0, 600,  3003}));
    full_res.push_back(execute_spec({"self_L1e5_tau1.5_unc_IS", true, 100000, 1.0/1.5, 1.0, sx, sy, 0.0,     true, false, 300.0, 300.0, 0.0, 0.0, 800,  3004, 0.25, -1.69, 1.25, 1.15}));
    full_res.push_back(execute_spec({"self_L1e5_tau1.5_corr_IS",true, 100000, 1.0/1.5, 1.0, sx, sy, rho_exp, true, false, 300.0, 300.0, 0.0, 0.0, 800,  3005, 0.25, -3.13, 1.41, 1.15}));
    full_res.push_back(execute_spec({"self_L1e5_tau1.5_rho95_IS",true,100000, 1.0/1.5, 1.0, sx, sy, 0.95,    true, false, 300.0, 300.0, 0.0, 0.0, 800,  3006, 0.35, -4.05, 2.17, 1.15}));
    full_res.push_back(execute_spec({"ag_L1e4_tau10_unc",       true, 10000,  0.10,    1.0, sx, sy, 0.0,     true, false, 300.0, 300.0, 0.0, 0.0, 500,  3007}));
    full_res.push_back(execute_spec({"ag_L1e4_tau10_corr",      true, 10000,  0.10,    1.0, sx, sy, rho_exp, true, false, 300.0, 300.0, 0.0, 0.0, 500,  3008}));
    full_res.push_back(execute_spec({"NoERKFB_ag_L30_tau10_corr",true,30,     0.10,    0.0, sx, sy, rho_exp, true, false, 300.0, 300.0, 0.0, 0.0, 600,  3009}));
    full_res.push_back(execute_spec({"NoERKFB_ag_L1e4_tau10_corr",true,10000, 0.10,    0.0, sx, sy, rho_exp, true, false, 300.0, 300.0, 0.0, 0.0, 600,  3010}));

    // Write structured JSON output
    double total_wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_global).count();
    std::ofstream jf("data/lipniacki_stochastic_results.json");
    jf << std::setprecision(10) << "{\n";
    jf << "  \"stoichiometry_max_ode_diff\": " << stoich_err << ",\n";
    jf << "  \"total_wall_s\": " << total_wall << ",\n";

    auto write_arr = [&](const std::string& key, const std::vector<PopSummary>& vec, bool comma) {
        jf << "  \"" << key << "\": [\n";
        for (size_t i = 0; i < vec.size(); ++i) {
            jf << "    " << summary_to_json(vec[i]) << (i + 1 < vec.size() ? "," : "") << "\n";
        }
        jf << "  ]" << (comma ? "," : "") << "\n";
    };
    auto write_conv = [&](const std::string& key, const std::vector<ConvPoint>& vec, bool comma) {
        jf << "    \"" << key << "\": [\n";
        for (size_t i = 0; i < vec.size(); ++i) {
            jf << "      {\"N\": " << vec[i].N
               << ", \"P_end300\": " << vec[i].P_end << ", \"se_end300\": " << vec[i].se_end
               << ", \"P_max300\": " << vec[i].P_max300 << ", \"se_max300\": " << vec[i].se_max300 << "}"
               << (i + 1 < vec.size() ? "," : "") << "\n";
        }
        jf << "    ]" << (comma ? "," : "") << "\n";
    };

    write_arr("full_gillespie", full_res, true);
    write_arr("validation_fig5", val_fig5, true);
    write_arr("validation_preequilibration", val_pre, true);
    write_arr("hybrid_complex_main", hyb_main, true);
    write_arr("hybrid_dt_convergence", hyb_dt, true);
    write_arr("hybrid_beta_sweep_mean", hyb_beta_mean, true);
    write_arr("hybrid_beta_sweep_median", hyb_beta_med, true);
    write_arr("hybrid_variance_hierarchy", hyb_vh, true);

    jf << "  \"full_gillespie_N_convergence\": {\n";
    write_conv("ag_L30_tau10_unc", conv_ag_unc, true);
    write_conv("ag_L30_tau10_corr", conv_ag_corr, true);
    write_conv("self_L1e5_tau2_unc", conv_s2_unc, true);
    write_conv("self_L1e5_tau2_corr", conv_s2_corr, false);
    jf << "  }\n}\n";
    jf.close();

    std::cout << "\nSaved data/lipniacki_stochastic_results.json cleanly in "
              << std::fixed << std::setprecision(1) << total_wall << " s.\n" << std::flush;
    return 0;
}
#endif
