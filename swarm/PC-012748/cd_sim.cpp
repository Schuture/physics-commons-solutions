// cd_sim.cpp — Multi-species Fe-9Cr cluster dynamics simulator (pulsed vs steady)
// Selected parameter sources and model choices (see solution.md):
//   - He et al., J. Nucl. Mater. 601, 155325 (2024): rho_d, d_gb, 15% SIA bias,
//     E_m(V1)=0.60 eV, E_m(I1)=0.27 eV, E_m(He1)=0.08 eV, K_avg=4.2e-8 dpa/s, 8.8 appm He/dpa.
//   - Xolotl Fe network (ORNL-Fusion/xolotl, BSD-3-Clause): a0=0.287 nm, D0=1e-7 m^2/s,
//     r_V(m)=r_I(m)=(a0/2)*(3m/pi)^(1/3), r_He1=0.30 nm, capillary V_m/He_pV_m binding laws,
//     V2-V4 & He2-He3 mobility scaling, heTrapTable[1..8].
//   - Assumed small-SIA binding energies I2=0.83, I3=0.92, I4=1.64 eV.
//   - Fu & Willaime, C. R. Physique 9 (2008), Table 2, reaction 3: He1V1 binding energy = 2.30 eV (sensitivity vs Xolotl 0.873 eV).
//   - Nordlund et al., Nature Comm. 9, 1084 (2018): arc-dpa Fe (Ed=40 eV, b=-0.568, c=0.286 -> xi~0.327 at 15.5 keV).
//
// Integrator: TR-BDF2 with the explicit-species Jacobian at frozen tails.
// Sink/recombination/trap-mutation counters and lumped tails monitor balance.

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;
static constexpr double KB = 8.617333262e-5; // eV/K

struct Params {
    // Geometry & microstructure (He et al. 2024 + Xolotl)
    double a0 = 0.287e-9;         // m
    double rho_d = 1.5e15;        // m^-2
    double d_gb = 50.0e-6;        // m
    double bias_I = 1.15;         // 15% SIA dislocation bias (He et al. 2024)
    double bias_V = 1.00;
    double bias_He = 1.00;
    int sink_model = 0;           // 0: k_d^2 = Z*rho_d + 24/d_gb^2; 1: Xolotl log formula

    // Mobilities (He et al. 2024 Fe-9Cr baseline + Xolotl prefactors)
    double D0 = 1.0e-7;           // m^2/s
    double Em_I1 = 0.27;          // eV
    double Em_V1 = 0.60;          // eV
    double Em_V2 = 0.62;          // eV (Xolotl / Fu et al. 2005)
    double Em_V3 = 0.37;          // eV
    double Em_V4 = 0.48;          // eV
    double Em_He1 = 0.08;         // eV
    double Em_I2 = 9.99;          // immobile by default (>5 eV); set 0.42 for mobile I2 test
    int mobile_V24 = 1;           // 1: V2..V4 mobile; 0: only V1 mobile
    int mobile_He23 = 1;          // 1: He2..He3 mobile; 0: only He1 mobile

    // Binding energies
    double Eb_V_bulk = 1.73;      // eV (Xolotl)
    double Eb_V_surf = 2.59;      // eV (Xolotl)
    double Eb_HeV_log = 2.50;     // eV (Xolotl)
    double Eb_I_bulk = 4.88;      // eV (Xolotl)
    double Eb_I_inf = 3.77;       // eV (SIA formation energy capillary asymptote)
    double Eb_I2 = 0.83;          // eV (model input)
    double Eb_I3 = 0.92;          // eV (model input)
    double Eb_I4 = 1.64;          // eV (model input)
    double Eb_He2 = 0.50;         // eV (Xolotl)
    double Eb_Hen = 1.00;         // eV (Xolotl, n>=3)
    double Eb_He1V1 = 2.30;       // eV (alpha Fe, Fu & Willaime 2008); set <0 to use Xolotl formula (0.873 eV)
    double Eb_He_from_HeV = 5.0;  // eV (Xolotl default fallback; sensitivity check e.g. 2.3-5.0)
    int allow_I_diss = 1;         // 1: allow I_n -> I_{n-1}+I_1; 0: Xolotl no I dissociation
    int allow_trap_mut = 1;       // 1: He_p -> He_p V1 + I1 using heTrapTable

    // Radii
    double r_He1 = 0.30e-9;       // m (Xolotl Constants.h)
    int loop_radius_2d = 0;       // 0: spherical Xolotl radius; 1: 2D platelet loop radius for I_n (n>=4)

    // Network truncation
    int N_I = 30;
    int N_V = 30;
    int N_Hp = 8;
    int N_He = 10;
    int N_VH = 16;

    // Irradiation source
    double K_avg = 4.2e-8;        // dpa/s (time-averaged)
    double he_appm_dpa = 8.8;     // appm He / dpa (He et al. 2024 Table 1)
    double xi_surv = 0.327;       // arc-dpa efficiency at T_d=15.5 keV (Nordlund 2018)
    double f_I_cl = 0.30;         // fraction of surviving SIAs created in clusters (I2..I4)
    double f_V_cl = 0.20;         // fraction of surviving Vs created in clusters (V2..V3)
    double total_dpa = 0.01;      // total target dpa
    double total_time = -1.0;     // if >0, overrides total_dpa = K_avg * total_time

    // Pulsing parameters
    int pulsed = 0;               // 0: continuous at K_avg; 1: pulsed rectangular
    double tau_p = 1.0e-6;        // pulse ON duration [s]
    double t_off = 1.0 - 1.0e-6;  // pulse OFF duration [s]

    // Cascade overlap & ballistic breakup (optional)
    int overlap_on = 0;
    double K_ov = 1.495e5;        // dpa/s (V_c=5000 a0^3, dt_c=100 ns, N_d=155 NRT)
    double alpha_ov = 0.5;        // recombination fraction per overlapping active cascade
    double b_bal = 0.0;           // ballistic breakup coefficient [dpa^-1] (e.g. 0..30 rpa/dpa)

    // Transient post-pulse thermal spike T(t) = T0 + dT_spike * exp(-(t_in_cycle)/tau_T)
    double T0 = 573.0;            // K
    double dT_spike = 0.0;        // K
    double tau_T = 1.0e-4;        // s

    // Numerics
    double rtol = 1.0e-5;
    double atol = 1.0e2;          // m^-3 (physical cluster scales are 1e12-1e25 m^-3)
    int max_exact_pulses = 400;   // only relevant in diagnostic macro mode
    double macro_rel_tol = 0.03;  // max allowed relative state jump per macro-step
    double macro_growth = 1.5;
    int force_exact = 1;          // integrate every pulse. 0 allows unreliable macro extrapolation
    int legacy_estimator = 0;     // 1 replays the original time-step rule for diagnosis
    int quiet = 1;
    std::string dump_dist = "";   // optional CSV path for final size distribution
    std::string dump_trace = "";  // optional CSV path for time trace
    std::string tag = "run";
};

struct Spec {
    int type; // 0:I_n, 1:V_m, 2:He_p, 3:He_p V_m
    int he, v, i;
    double r;
    double D0;
    double Em;
    int mobile;
};

struct BimolRxn {
    int r1, r2;
    int p1;     // -1 none, >=0 species idx, -10 I_tail, -11 V_tail, -12 HV_tail
    int p2;     // usually -1
    int tail_he, tail_v, tail_i; // stoichiometry added to tail if p1 <= -10
    double geom; // 4*pi*(r1+r2) * (0.5 if r1==r2 else 1.0)
    int is_recomb; // 1 if opposite defect annihilation count tracked
    int n_recomb;  // number of Frenkel pairs annihilated
};

struct DissRxn {
    int src;
    int p1, p2;    // product indices (always >=0)
    double geom;   // 4*pi*(r_p1 + r_p2)
    double Eb;     // eV
    int d_mode;    // 0: normal detailed balance; 1: trap mutation (exothermic cap if Eb<=0)
    int mob_p1, mob_p2; // species whose D enters k+ (usually p1,p2)
    int is_tm;     // 1 if Frenkel pair created (He_p -> He_pV1 + I1)
};

struct SinkRxn {
    int src;
    double bias;
    int defect_kind; // 0:I, 1:V, 2:He
    int count;
    double k2_extra; // fixed sink strength m^-2
};

struct Network {
    Params P;
    double Omega_a, rho_a;
    std::vector<Spec> sp;
    // Indices
    int idx_I(int n) const { return n - 1; } // 1..N_I
    int idx_V(int m) const { return P.N_I + (m - 1); } // 1..N_V
    int idx_Hp(int p) const { return P.N_I + P.N_V + (p - 1); } // 1..N_Hp
    int idx_HV(int p, int m) const { return P.N_I + P.N_V + P.N_Hp + (p - 1) * P.N_VH + (m - 1); }
    int n_sp = 0;
    // Tail state indices:
    int t_CI, t_MI, t_CV, t_MV, t_CHV, t_HeHV, t_VHV;
    // Conservation counters:
    int c_SI, c_SV, c_SHe, c_RIV, c_InjI, c_InjV, c_InjHe, c_TM;
    int n_tot = 0;

    std::vector<BimolRxn> bimol;
    std::vector<DissRxn> diss;
    std::vector<SinkRxn> sinks;
    // Production weights per unit dpa (multiplied by rho_a * K_eff)
    std::vector<std::pair<int, double>> prod;
    double unit_I = 0, unit_V = 0, unit_He = 0;

    double radius_V(int m) const { return 0.5 * P.a0 * std::cbrt(3.0 * m / PI); }
    double radius_I(int n) const {
        if (P.loop_radius_2d && n >= 4) {
            double b = 0.5 * std::sqrt(3.0) * P.a0; // <111>/2 Burgers vector
            return std::sqrt(n * Omega_a / (PI * b));
        }
        return 0.5 * P.a0 * std::cbrt(3.0 * n / PI);
    }
    double radius_He(int p) const {
        double a3 = P.a0 * P.a0 * P.a0;
        double t1 = std::cbrt(3.0 / (4.0 * PI) * 0.1 * a3 * p);
        double t2 = std::cbrt(3.0 / (4.0 * PI) * 0.1 * a3);
        return P.r_He1 + t1 - t2;
    }

    double Eb_V(int m) const {
        if (m <= 1) return 10.0;
        return P.Eb_V_bulk - P.Eb_V_surf * (std::pow(m, 2.0/3.0) - std::pow(m - 1, 2.0/3.0));
    }
    double Eb_I(int n) const {
        if (n <= 1) return 10.0;
        if (n == 2) return P.Eb_I2;
        if (n == 3) return P.Eb_I3;
        if (n == 4) return P.Eb_I4;
        // Capillary interpolation to E_f^I anchored at I2 (Fu et al. / Soneda)
        double frac = (std::pow(n, 2.0/3.0) - std::pow(n - 1, 2.0/3.0)) / (std::pow(2.0, 2.0/3.0) - 1.0);
        return P.Eb_I_inf - (P.Eb_I_inf - P.Eb_I2) * frac;
    }
    double Eb_HV_emitV(int p, int m) const {
        if (p == 1 && m == 1 && P.Eb_He1V1 > 0.0) return P.Eb_He1V1;
        double be = P.Eb_V_bulk - P.Eb_V_surf * (std::pow(m, 2.0/3.0) - std::pow(m - 1, 2.0/3.0))
                  + P.Eb_HeV_log * std::log(1.0 + double(p) / double(m));
        return std::min(5.0, std::max(-5.0, be));
    }
    double Eb_HV_emitI(int p, int m) const {
        double be = P.Eb_I_bulk + P.Eb_V_surf * (std::pow(m, 2.0/3.0) - std::pow(m - 1, 2.0/3.0))
                  - P.Eb_HeV_log * std::log(1.0 + double(p) / double(m));
        return std::min(5.0, std::max(-5.0, be));
    }

    double k2_sink(double r, double bias) const {
        double k2_gb = 24.0 / (P.d_gb * P.d_gb);
        if (P.sink_model == 1) {
            double r0 = P.a0 * 0.75 * std::sqrt(3.0);
            double arg = PI * P.rho_d * (r + r0) * (r + r0);
            double kd = -4.0 * PI * P.rho_d / std::log(std::min(0.5, arg));
            return bias * kd + k2_gb;
        }
        return bias * P.rho_d + k2_gb;
    }

    void build(const Params& pin) {
        P = pin;
        Omega_a = 0.5 * P.a0 * P.a0 * P.a0;
        rho_a = 1.0 / Omega_a;
        sp.clear(); bimol.clear(); diss.clear(); sinks.clear(); prod.clear();

        // 1. I_n
        for (int n = 1; n <= P.N_I; ++n) {
            Spec s{0, 0, 0, n, radius_I(n), 0.0, 9.99, 0};
            if (n == 1) { s.D0 = P.D0; s.Em = P.Em_I1; s.mobile = 1; }
            else if (n == 2 && P.Em_I2 < 5.0) { s.D0 = 0.5 * P.D0; s.Em = P.Em_I2; s.mobile = 1; }
            sp.push_back(s);
        }
        // 2. V_m
        for (int m = 1; m <= P.N_V; ++m) {
            Spec s{1, 0, m, 0, radius_V(m), 0.0, 9.99, 0};
            if (m == 1) { s.D0 = P.D0; s.Em = P.Em_V1; s.mobile = 1; }
            else if (P.mobile_V24 && m == 2) { s.D0 = P.D0 / 2.0; s.Em = P.Em_V2; s.mobile = 1; }
            else if (P.mobile_V24 && m == 3) { s.D0 = P.D0 / 3.0; s.Em = P.Em_V3; s.mobile = 1; }
            else if (P.mobile_V24 && m == 4) { s.D0 = P.D0 / 4.0; s.Em = P.Em_V4; s.mobile = 1; }
            sp.push_back(s);
        }
        // 3. He_p
        for (int p = 1; p <= P.N_Hp; ++p) {
            Spec s{2, p, 0, 0, radius_He(p), 0.0, 9.99, 0};
            if (p == 1) { s.D0 = P.D0; s.Em = P.Em_He1; s.mobile = 1; }
            else if (P.mobile_He23 && p == 2) { s.D0 = P.D0 / 2.0; s.Em = P.Em_He1; s.mobile = 1; }
            else if (P.mobile_He23 && p == 3) { s.D0 = P.D0 / 3.0; s.Em = P.Em_He1; s.mobile = 1; }
            sp.push_back(s);
        }
        // 4. He_p V_m
        for (int p = 1; p <= P.N_He; ++p) {
            for (int m = 1; m <= P.N_VH; ++m) {
                Spec s{3, p, m, 0, radius_V(m), 0.0, 9.99, 0};
                sp.push_back(s);
            }
        }
        n_sp = (int)sp.size();
        t_CI = n_sp; t_MI = n_sp + 1;
        t_CV = n_sp + 2; t_MV = n_sp + 3;
        t_CHV = n_sp + 4; t_HeHV = n_sp + 5; t_VHV = n_sp + 6;
        c_SI = n_sp + 7; c_SV = n_sp + 8; c_SHe = n_sp + 9;
        c_RIV = n_sp + 10; c_InjI = n_sp + 11; c_InjV = n_sp + 12;
        c_InjHe = n_sp + 13; c_TM = n_sp + 14;
        n_tot = n_sp + 15;

        // Sinks for mobile species
        for (int i = 0; i < n_sp; ++i) {
            if (!sp[i].mobile) continue;
            if (sp[i].type == 0)
                sinks.push_back({i, P.bias_I, 0, sp[i].i, k2_sink(sp[i].r, P.bias_I)});
            else if (sp[i].type == 1)
                sinks.push_back({i, P.bias_V, 1, sp[i].v, k2_sink(sp[i].r, P.bias_V)});
            else if (sp[i].type == 2)
                sinks.push_back({i, P.bias_He, 2, sp[i].he, k2_sink(sp[i].r, P.bias_He)});
        }

        // Bimolecular reactions: iterate unordered pairs (i <= j) where at least one is mobile
        auto add_rxn = [&](int a, int b, int p1, int p2, int the, int tv, int ti, int rc, int nrc) {
            double g = 4.0 * PI * (sp[a].r + sp[b].r) * (a == b ? 0.5 : 1.0);
            bimol.push_back({a, b, p1, p2, the, tv, ti, g, rc, nrc});
        };

        for (int a = 0; a < n_sp; ++a) {
            for (int b = a; b < n_sp; ++b) {
                if (!sp[a].mobile && !sp[b].mobile) continue;
                const Spec& A = sp[a];
                const Spec& B = sp[b];
                // Skip He_p + I_n (no bound I-He complex in core Xolotl Fe network)
                if ((A.type == 0 && B.type == 2) || (A.type == 2 && B.type == 0)) continue;

                // I + I -> I_{n1+n2}
                if (A.type == 0 && B.type == 0) {
                    int n = A.i + B.i;
                    if (n <= P.N_I) add_rxn(a, b, idx_I(n), -1, 0, 0, 0, 0, 0);
                    else add_rxn(a, b, -10, -1, 0, 0, n, 0, 0);
                }
                // I + V -> annihilation or remainder
                else if (A.type == 0 && B.type == 1) {
                    int d = B.v - A.i;
                    int nr = std::min(A.i, B.v);
                    if (d == 0) add_rxn(a, b, -1, -1, 0, 0, 0, 1, nr);
                    else if (d > 0) add_rxn(a, b, idx_V(d), -1, 0, 0, 0, 1, nr);
                    else add_rxn(a, b, idx_I(-d), -1, 0, 0, 0, 1, nr);
                }
                // I + He_p V_m -> He_p V_{m-n} (if m<=n -> He_p + I_{n-m})
                else if (A.type == 0 && B.type == 3) {
                    int dm = B.v - A.i;
                    int nr = std::min(A.i, B.v);
                    if (dm > 0) {
                        add_rxn(a, b, idx_HV(B.he, dm), -1, 0, 0, 0, 1, nr);
                    } else if (dm == 0) {
                        if (B.he <= P.N_Hp) add_rxn(a, b, idx_Hp(B.he), -1, 0, 0, 0, 1, nr);
                        else add_rxn(a, b, idx_Hp(P.N_Hp), -1, 0, 0, 0, 1, nr); // shouldn't happen unless I_n mobile
                    } else {
                        int remI = -dm;
                        int hp = std::min(B.he, P.N_Hp);
                        add_rxn(a, b, idx_Hp(hp), idx_I(remI), 0, 0, 0, 1, nr);
                    }
                }
                // V + V -> V_{m1+m2}
                else if (A.type == 1 && B.type == 1) {
                    int m = A.v + B.v;
                    if (m <= P.N_V) add_rxn(a, b, idx_V(m), -1, 0, 0, 0, 0, 0);
                    else add_rxn(a, b, -11, -1, 0, m, 0, 0, 0);
                }
                // V + He_p -> He_p V_m
                else if (A.type == 1 && B.type == 2) {
                    if (B.he <= P.N_He && A.v <= P.N_VH)
                        add_rxn(a, b, idx_HV(B.he, A.v), -1, 0, 0, 0, 0, 0);
                    else
                        add_rxn(a, b, -12, -1, B.he, A.v, 0, 0, 0);
                }
                // V + He_p V_m -> He_p V_{m+v}
                else if (A.type == 1 && B.type == 3) {
                    int nm = A.v + B.v;
                    if (nm <= P.N_VH) add_rxn(a, b, idx_HV(B.he, nm), -1, 0, 0, 0, 0, 0);
                    else add_rxn(a, b, -12, -1, B.he, nm, 0, 0, 0);
                }
                // He + He -> He_{p1+p2} (cap at N_Hp, self-trap to He_p V1 + I1 if enabled and overflow)
                else if (A.type == 2 && B.type == 2) {
                    int np = A.he + B.he;
                    if (np <= P.N_Hp) {
                        add_rxn(a, b, idx_Hp(np), -1, 0, 0, 0, 0, 0);
                    } else if (np <= P.N_He && P.allow_trap_mut) {
                        // Immediate trap mutation above N_Hp=8 (exothermic in Xolotl table)
                        add_rxn(a, b, idx_HV(np, 1), idx_I(1), 0, 0, 0, 0, -1); // -1 signals TM pair creation
                    } else {
                        // Inherited overflow closure. Counts TM and one V in
                        // the mixed tail, but omits its matching I. See the
                        // low-dose inventory limit in solution.md, section 5.
                        add_rxn(a, b, -12, -1, np, 1, 0, 0, -1);
                    }
                }
                // He_p + He_q V_m -> He_{p+q} V_m
                else if (A.type == 2 && B.type == 3) {
                    int np = A.he + B.he;
                    if (np <= P.N_He) add_rxn(a, b, idx_HV(np, B.v), -1, 0, 0, 0, 0, 0);
                    else add_rxn(a, b, -12, -1, np, B.v, 0, 0, 0);
                }
            }
        }

        // Dissociation reactions
        // I_n -> I_{n-1} + I_1
        if (P.allow_I_diss) {
            for (int n = 2; n <= P.N_I; ++n) {
                int s = idx_I(n), p1 = idx_I(n - 1), p2 = idx_I(1);
                diss.push_back({s, p1, p2, 4.0*PI*(sp[p1].r + sp[p2].r), Eb_I(n), 0, p1, p2, 0});
            }
        }
        // V_m -> V_{m-1} + V_1
        for (int m = 2; m <= P.N_V; ++m) {
            int s = idx_V(m), p1 = idx_V(m - 1), p2 = idx_V(1);
            diss.push_back({s, p1, p2, 4.0*PI*(sp[p1].r + sp[p2].r), Eb_V(m), 0, p1, p2, 0});
        }
        // He_p -> He_{p-1} + He_1
        for (int p = 2; p <= P.N_Hp; ++p) {
            int s = idx_Hp(p), p1 = idx_Hp(p - 1), p2 = idx_Hp(1);
            double eb = (p == 2) ? P.Eb_He2 : P.Eb_Hen;
            diss.push_back({s, p1, p2, 4.0*PI*(sp[p1].r + sp[p2].r), eb, 0, p1, p2, 0});
        }
        // Trap mutation: He_p -> He_p V1 + I1 (Xolotl heTrapTable[1..8])
        if (P.allow_trap_mut) {
            static constexpr double heTrap[9] = {0.0, 4.31, 2.90, 2.02, 1.09, 0.58, 0.13, -0.25, -0.59};
            for (int p = 1; p <= std::min(P.N_Hp, 8); ++p) {
                if (p > P.N_He) continue;
                int s = idx_Hp(p), p1 = idx_HV(p, 1), p2 = idx_I(1);
                diss.push_back({s, p1, p2, 4.0*PI*(sp[p1].r + sp[p2].r), heTrap[p], 1, p1, p2, 1});
            }
        }
        // He_p V_m dissociations: V1 emission, He1 emission, and I1 emission (Frenkel punching)
        for (int p = 1; p <= P.N_He; ++p) {
            for (int m = 1; m <= P.N_VH; ++m) {
                int s = idx_HV(p, m);
                // Emit V1 -> (m==1 ? He_p : He_p V_{m-1}) + V1
                if (m == 1) {
                    if (p <= P.N_Hp) {
                        int p1 = idx_Hp(p), p2 = idx_V(1);
                        double eb = Eb_HV_emitV(p, 1);
                        diss.push_back({s, p1, p2, 4.0*PI*(sp[p1].r + sp[p2].r), eb, 0, p1, p2, 0});
                    }
                } else {
                    int p1 = idx_HV(p, m - 1), p2 = idx_V(1);
                    diss.push_back({s, p1, p2, 4.0*PI*(sp[p1].r + sp[p2].r), Eb_HV_emitV(p, m), 0, p1, p2, 0});
                }
                // Emit He1 -> (p==1 ? V_m : He_{p-1} V_m) + He1
                if (p == 1) {
                    if (m <= P.N_V && P.Eb_He_from_HeV < 4.9) {
                        int p1 = idx_V(m), p2 = idx_Hp(1);
                        diss.push_back({s, p1, p2, 4.0*PI*(sp[p1].r + sp[p2].r), P.Eb_He_from_HeV, 0, p1, p2, 0});
                    }
                } else if (P.Eb_He_from_HeV < 4.9) {
                    int p1 = idx_HV(p - 1, m), p2 = idx_Hp(1);
                    diss.push_back({s, p1, p2, 4.0*PI*(sp[p1].r + sp[p2].r), P.Eb_He_from_HeV, 0, p1, p2, 0});
                }
                // Emit I1 (trap mutation / loop punching): He_p V_m -> He_p V_{m+1} + I1
                if (m + 1 <= P.N_VH && P.allow_trap_mut) {
                    int p1 = idx_HV(p, m + 1), p2 = idx_I(1);
                    double eb = Eb_HV_emitI(p, m);
                    if (eb < 3.5) { // skip completely dead reactions (eb>=3.5 eV) for cleanliness
                        diss.push_back({s, p1, p2, 4.0*PI*(sp[p1].r + sp[p2].r), eb, 1, p1, p2, 1});
                    }
                }
            }
        }

        // Primary damage production per unit dpa (multiplied by rho_a * K_eff(t))
        // Surviving defect fractions distributed into monomers and small cascade clusters
        double xi = P.xi_surv;
        double fI = std::max(0.0, std::min(0.8, P.f_I_cl));
        double fV = std::max(0.0, std::min(0.8, P.f_V_cl));
        prod.push_back({idx_I(1), xi * (1.0 - fI)});
        if (fI > 0.0) {
            // Split clustered SIAs: 50% I2, 30% I3, 20% I4 (in units of defect count)
            prod.push_back({idx_I(2), xi * fI * 0.50 / 2.0});
            prod.push_back({idx_I(3), xi * fI * 0.30 / 3.0});
            prod.push_back({idx_I(4), xi * fI * 0.20 / 4.0});
        }
        prod.push_back({idx_V(1), xi * (1.0 - fV)});
        if (fV > 0.0) {
            // Split clustered Vs: 60% V2, 40% V3
            prod.push_back({idx_V(2), xi * fV * 0.60 / 2.0});
            prod.push_back({idx_V(3), xi * fV * 0.40 / 3.0});
        }
        double he_per_dpa = P.he_appm_dpa * 1.0e-6;
        if (he_per_dpa > 0.0) prod.push_back({idx_Hp(1), he_per_dpa});

        unit_I = xi;
        unit_V = xi;
        unit_He = he_per_dpa;
    }

    struct TempRates {
        std::vector<double> D;
        std::vector<double> k_bi;
        std::vector<double> k_diss;
        std::vector<double> k_sink;
    };

    void eval_rates(double T, TempRates& R) const {
        R.D.assign(n_sp, 0.0);
        for (int i = 0; i < n_sp; ++i) {
            if (sp[i].mobile) R.D[i] = sp[i].D0 * std::exp(-sp[i].Em / (KB * T));
        }
        R.k_bi.resize(bimol.size());
        for (size_t e = 0; e < bimol.size(); ++e) {
            const auto& rx = bimol[e];
            R.k_bi[e] = rx.geom * (R.D[rx.r1] + R.D[rx.r2]);
        }
        R.k_diss.resize(diss.size());
        for (size_t e = 0; e < diss.size(); ++e) {
            const auto& rx = diss[e];
            double kp = rx.geom * (R.D[rx.mob_p1] + R.D[rx.mob_p2]);
            double eb = rx.Eb;
            if (rx.d_mode == 1 && eb < 0.0) {
                // Exothermic trap mutation: use zero barrier
                // Use capped detailed-balance floor eb=0 -> rate <= kp/Omega_a
                eb = 0.0;
            }
            double arg = -eb / (KB * T);
            R.k_diss[e] = (arg < -700.0) ? 0.0 : (kp / Omega_a) * std::exp(arg);
        }
        R.k_sink.resize(sinks.size());
        for (size_t e = 0; e < sinks.size(); ++e) {
            R.k_sink[e] = sinks[e].k2_extra * R.D[sinks[e].src];
        }
    }

    double temp_at(double t_in_cycle, int pulse_on_phase) const {
        (void)pulse_on_phase;
        if (P.dT_spike <= 0.0 || !P.pulsed) return P.T0;
        return P.T0 + P.dT_spike * std::exp(-t_in_cycle / P.tau_T);
    }

    double K_eff_at(int is_on) const {
        double K = P.pulsed ? (is_on ? P.K_avg * (P.tau_p + P.t_off) / P.tau_p : 0.0) : P.K_avg;
        if (P.overlap_on && K > 0.0) {
            double Lambda = K / P.K_ov;
            K *= std::exp(-P.alpha_ov * Lambda);
        }
        return K;
    }

    // The TR-BDF2 solver freezes tails in its Newton iterations. The SciPy
    // interface also differentiates the tail and balance equations (full=true).
    void eval_rhs_jac(const double* y, const TempRates& R, double K_raw, double K_eff,
                      double* f, double* J, double* aux_rate, bool full = false) const {
        const int stride = full ? n_tot : n_sp;
        std::fill(f, f + n_sp, 0.0);
        if (J) std::fill(J, J + (size_t)stride * stride, 0.0);
        if (aux_rate) std::fill(aux_rate, aux_rate + (n_tot - n_sp), 0.0);

        auto addJ = [&](int row, int col, double val) {
            if (J) J[(size_t)row * stride + col] += val;
        };

        // Source injection
        if (K_eff > 0.0) {
            double s = rho_a * K_eff;
            for (const auto& pr : prod) f[pr.first] += s * pr.second;
            if (aux_rate) {
                aux_rate[c_InjI - n_sp] += s * unit_I;
                aux_rate[c_InjV - n_sp] += s * unit_V;
                aux_rate[c_InjHe - n_sp] += s * unit_He;
            }
        }

        // Fixed dislocation/GB sinks
        for (size_t e = 0; e < sinks.size(); ++e) {
            const auto& sk = sinks[e];
            double ks = R.k_sink[e];
            double ys = y[sk.src];
            f[sk.src] -= ks * ys;
            addJ(sk.src, sk.src, -ks);
            if (full) addJ(c_SI + sk.defect_kind, sk.src, ks * sk.count);
            if (aux_rate) {
                if (sk.defect_kind == 0) aux_rate[c_SI - n_sp] += ks * ys * sk.count;
                else if (sk.defect_kind == 1) aux_rate[c_SV - n_sp] += ks * ys * sk.count;
                else aux_rate[c_SHe - n_sp] += ks * ys * sk.count;
            }
        }

        // Evolving sink absorption of mobile species onto tail clusters.
        auto apply_tail_sink = [&](int mob, double C_tail, double M_tail, int tail_M_idx,
                                   int kind, int is_loop_tail, double bias_mob, double He_tail_idx) {
            (void)He_tail_idx;
            if (C_tail <= 0.0 || !sp[mob].mobile) return;
            double dm = R.D[mob];
            if (dm <= 0.0) return;
            double mean_sz = std::max(double(is_loop_tail ? P.N_I + 1 : P.N_V + 1), M_tail / std::max(C_tail, 1e-300));
            double r_t = is_loop_tail ? radius_I((int)std::round(mean_sz)) : radius_V((int)std::round(mean_sz));
            double kt = 4.0 * PI * (sp[mob].r + r_t) * dm * bias_mob * C_tail;
            double ym = y[mob];
            f[mob] -= kt * ym;
            addJ(mob, mob, -kt);
            if (J && full) {
                // Tail radius is piecewise constant (rounded mean size).
                int ct = is_loop_tail ? t_CI : (tail_M_idx == t_MV ? t_CV : t_CHV);
                double dC = (kt / C_tail) * ym;
                auto addFlux = [&](int row, double factor) {
                    addJ(row, mob, factor * kt);
                    addJ(row, ct, factor * dC);
                };
                addJ(mob, ct, -dC);
                if (kind == 2) addFlux(t_HeHV, sp[mob].he);
                else {
                    int count = kind == 0 ? sp[mob].i : sp[mob].v;
                    bool annihilate = is_loop_tail ? kind == 1 : kind == 0;
                    addFlux(tail_M_idx, annihilate ? -count : count);
                    if (annihilate) addFlux(c_RIV, count);
                }
            }
            if (aux_rate) {
                double flux = kt * ym;
                if (is_loop_tail) {
                    if (kind == 0) aux_rate[tail_M_idx - n_sp] += flux * sp[mob].i;
                    else if (kind == 1) {
                        aux_rate[tail_M_idx - n_sp] -= flux * sp[mob].v;
                        aux_rate[c_RIV - n_sp] += flux * sp[mob].v;
                    }
                } else {
                    if (kind == 1) aux_rate[tail_M_idx - n_sp] += flux * sp[mob].v;
                    else if (kind == 0) {
                        aux_rate[tail_M_idx - n_sp] -= flux * sp[mob].i;
                        aux_rate[c_RIV - n_sp] += flux * sp[mob].i;
                    } else if (kind == 2) {
                        // Absorbed into HV tail if void/HV tail
                        aux_rate[t_HeHV - n_sp] += flux * sp[mob].he;
                    }
                }
            }
        };

        // Tail absorption: pure I_tail absorbs I1 & V1..V4; pure V_tail absorbs V1..V4, I1; HV_tail absorbs V1..V4, I1, He1..3
        double CI_t = y[t_CI], MI_t = y[t_MI];
        double CV_t = y[t_CV], MV_t = y[t_MV];
        double CHV_t = y[t_CHV], HeHV_t = y[t_HeHV], VHV_t = y[t_VHV];
        if (CI_t > 0.0 || CV_t > 0.0 || CHV_t > 0.0) {
            for (int m = 0; m < n_sp; ++m) {
                if (!sp[m].mobile) continue;
                int tp = sp[m].type;
                if (CI_t > 0.0 && tp == 0)
                    apply_tail_sink(m, CI_t, MI_t, t_MI, 0, 1, P.bias_I, -1);
                if (CI_t > 0.0 && tp == 1)
                    apply_tail_sink(m, CI_t, MI_t, t_MI, 1, 1, 1.0, -1);
                if (CV_t > 0.0 && tp == 1)
                    apply_tail_sink(m, CV_t, MV_t, t_MV, 1, 0, 1.0, -1);
                if (CV_t > 0.0 && tp == 0)
                    apply_tail_sink(m, CV_t, MV_t, t_MV, 0, 0, 1.0, -1);
                if (CHV_t > 0.0) {
                    if (tp == 1) apply_tail_sink(m, CHV_t, VHV_t, t_VHV, 1, 0, 1.0, t_HeHV);
                    else if (tp == 0) apply_tail_sink(m, CHV_t, VHV_t, t_VHV, 0, 0, 1.0, t_HeHV);
                    else if (tp == 2) apply_tail_sink(m, CHV_t, VHV_t, t_VHV, 2, 0, 1.0, t_HeHV);
                }
            }
        }
        (void)HeHV_t;

        // Bimolecular reactions
        for (size_t e = 0; e < bimol.size(); ++e) {
            const auto& rx = bimol[e];
            double k = R.k_bi[e];
            if (k == 0.0) continue;
            double ya = y[rx.r1], yb = y[rx.r2];
            double rate = k * ya * yb;
            double d_a = k * yb;
            double d_b = k * ya;

            if (rx.r1 == rx.r2) {
                // a + a -> p1 (+p2); note k already contains 1/2
                f[rx.r1] -= 2.0 * rate;
                addJ(rx.r1, rx.r1, -4.0 * k * ya);
                if (rx.p1 >= 0) {
                    f[rx.p1] += rate;
                    addJ(rx.p1, rx.r1, 2.0 * k * ya);
                }
                if (rx.p2 >= 0) {
                    f[rx.p2] += rate;
                    addJ(rx.p2, rx.r1, 2.0 * k * ya);
                }
            } else {
                f[rx.r1] -= rate;
                f[rx.r2] -= rate;
                addJ(rx.r1, rx.r1, -d_a); addJ(rx.r1, rx.r2, -d_b);
                addJ(rx.r2, rx.r1, -d_a); addJ(rx.r2, rx.r2, -d_b);
                if (rx.p1 >= 0) {
                    f[rx.p1] += rate;
                    addJ(rx.p1, rx.r1, d_a); addJ(rx.p1, rx.r2, d_b);
                }
                if (rx.p2 >= 0) {
                    f[rx.p2] += rate;
                    addJ(rx.p2, rx.r1, d_a); addJ(rx.p2, rx.r2, d_b);
                }
            }
            if (J && full) {
                auto addFlux = [&](int row, double factor) {
                    addJ(row, rx.r1, factor * d_a);
                    addJ(row, rx.r2, factor * d_b);
                };
                if (rx.p1 == -10) { addFlux(t_CI, 1); addFlux(t_MI, rx.tail_i); }
                if (rx.p1 == -11) { addFlux(t_CV, 1); addFlux(t_MV, rx.tail_v); }
                if (rx.p1 == -12) {
                    addFlux(t_CHV, 1); addFlux(t_HeHV, rx.tail_he); addFlux(t_VHV, rx.tail_v);
                }
                if (rx.is_recomb) addFlux(c_RIV, rx.n_recomb);
                if (rx.n_recomb == -1) addFlux(c_TM, 1);
            }
            if (aux_rate) {
                if (rx.p1 == -10) { aux_rate[t_CI - n_sp] += rate; aux_rate[t_MI - n_sp] += rate * rx.tail_i; }
                else if (rx.p1 == -11) { aux_rate[t_CV - n_sp] += rate; aux_rate[t_MV - n_sp] += rate * rx.tail_v; }
                else if (rx.p1 == -12) {
                    aux_rate[t_CHV - n_sp] += rate;
                    aux_rate[t_HeHV - n_sp] += rate * rx.tail_he;
                    aux_rate[t_VHV - n_sp] += rate * rx.tail_v;
                }
                if (rx.is_recomb) aux_rate[c_RIV - n_sp] += rate * rx.n_recomb;
                if (rx.n_recomb == -1) aux_rate[c_TM - n_sp] += rate;
            }
        }

        // Dissociation reactions
        for (size_t e = 0; e < diss.size(); ++e) {
            const auto& rx = diss[e];
            double k = R.k_diss[e];
            if (k == 0.0) continue;
            double ys = y[rx.src];
            double rate = k * ys;
            f[rx.src] -= rate;
            f[rx.p1] += rate;
            f[rx.p2] += rate;
            addJ(rx.src, rx.src, -k);
            addJ(rx.p1, rx.src, k);
            addJ(rx.p2, rx.src, k);
            if (full && rx.is_tm) addJ(c_TM, rx.src, k);
            if (aux_rate && rx.is_tm) aux_rate[c_TM - n_sp] += rate;
        }

        // Optional ballistic cluster breakup / re-solution (proportional to instantaneous K_raw)
        if (P.b_bal > 0.0 && K_raw > 0.0) {
            double b0 = P.b_bal * K_raw;
            for (int i = 0; i < n_sp; ++i) {
                const auto& S = sp[i];
                double yi = y[i];
                if (S.type == 0 && S.i >= 2) {
                    // I_n -> I_{n-1} + I_1 at rate b0
                    int p1 = idx_I(S.i - 1), p2 = idx_I(1);
                    f[i] -= b0 * yi; f[p1] += b0 * yi; f[p2] += b0 * yi;
                    addJ(i, i, -b0); addJ(p1, i, b0); addJ(p2, i, b0);
                } else if (S.type == 1 && S.v >= 2) {
                    int p1 = idx_V(S.v - 1), p2 = idx_V(1);
                    f[i] -= b0 * yi; f[p1] += b0 * yi; f[p2] += b0 * yi;
                    addJ(i, i, -b0); addJ(p1, i, b0); addJ(p2, i, b0);
                } else if (S.type == 2 && S.he >= 2) {
                    int p1 = idx_Hp(S.he - 1), p2 = idx_Hp(1);
                    f[i] -= b0 * yi; f[p1] += b0 * yi; f[p2] += b0 * yi;
                    addJ(i, i, -b0); addJ(p1, i, b0); addJ(p2, i, b0);
                } else if (S.type == 3) {
                    // He re-solution from He_p V_m -> (He_{p-1} V_m or V_m) + He_1
                    int p1 = (S.he == 1) ? idx_V(S.v) : idx_HV(S.he - 1, S.v);
                    int p2 = idx_Hp(1);
                    f[i] -= b0 * yi; f[p1] += b0 * yi; f[p2] += b0 * yi;
                    addJ(i, i, -b0); addJ(p1, i, b0); addJ(p2, i, b0);
                }
            }
        }
    }
};

// Fast sparse-aware LU factorization using pre-built immobile-first, mobile-last permutation
// (arrowhead sparsity: ~200 almost-tridiagonal immobile rows + <=8 mobile rows at the end).
// Pivot among the active rows of each column.
struct SparseArrow {
    int n = 0;
    std::vector<int> perm;    // new_idx -> old_idx
    std::vector<int> invp;    // old_idx -> new_idx
    // Active column/row list for matrix updates (static sparsity + fill-in)
    std::vector<std::vector<int>> row_nz; // sorted cols > k for each row
};

// Reorder dense matrix J using perm, then perform sparse-skipping LU
// Skip structurally zero entries.
static bool lu_factor_fast(int n, std::vector<double>& A, std::vector<int>& piv,
                           std::vector<int>& active_cols, std::vector<int>& active_rows) {
    piv.resize(n);
    for (int i = 0; i < n; ++i) piv[i] = i;
    // Build dynamic active column lists for nonzero entries in upper triangle?
    // Even cleaner & cache-friendly: row-oriented sparse list using flat mark array + per-row nonzero vector!
    static thread_local std::vector<std::vector<int>> rnz;
    static thread_local std::vector<uint8_t> mark;
    if ((int)rnz.size() != n) { rnz.resize(n); mark.assign(n, 0); }
    for (int i = 0; i < n; ++i) {
        rnz[i].clear();
        const double* row = &A[(size_t)i * n];
        for (int j = 0; j < n; ++j) if (row[j] != 0.0) rnz[i].push_back(j);
    }
    (void)active_cols; (void)active_rows;
    // Build column->rows incidence for pivoting & elimination (only active rows with i >= k and A[i,k] != 0)
    static thread_local std::vector<std::vector<int>> cnz;
    if ((int)cnz.size() != n) cnz.resize(n);
    for (int j = 0; j < n; ++j) cnz[j].clear();
    for (int i = 0; i < n; ++i) for (int j : rnz[i]) cnz[j].push_back(i);

    for (int k = 0; k < n; ++k) {
        // Choose pivot only among rows that actually have a nonzero in column k (and row >= k)
        int pm = k;
        double mx = std::fabs(A[(size_t)k * n + k]);
        for (int i : cnz[k]) {
            if (i <= k) continue;
            double v = std::fabs(A[(size_t)i * n + k]);
            if (v > mx) { mx = v; pm = i; }
        }
        if (mx < 1e-300) return false;
        if (pm != k) {
            std::swap(piv[k], piv[pm]);
            // Swap full row storage for columns in union(rnz[k], rnz[pm])
            for (int j : rnz[k]) mark[j] = 1;
            for (int j : rnz[pm]) if (!mark[j]) { mark[j] = 2; }
            for (int j : rnz[k]) {
                std::swap(A[(size_t)k * n + j], A[(size_t)pm * n + j]);
                mark[j] = 0;
            }
            for (int j : rnz[pm]) {
                if (mark[j] == 2) {
                    std::swap(A[(size_t)k * n + j], A[(size_t)pm * n + j]);
                    mark[j] = 0;
                }
            }
            // Update cnz membership for swapped rows
            for (int j : rnz[k]) for (int& r : cnz[j]) { if (r == k) r = -1 - pm; }
            for (int j : rnz[pm]) for (int& r : cnz[j]) { if (r == pm) r = k; }
            for (int j : rnz[k]) for (int& r : cnz[j]) { if (r == -1 - pm) r = pm; }
            std::swap(rnz[k], rnz[pm]);
        }
        double inv = 1.0 / A[(size_t)k * n + k];
        // Build list of nonzero columns j > k in pivot row k
        static thread_local std::vector<int> kcols;
        kcols.clear();
        for (int j : rnz[k]) {
            if (j > k && A[(size_t)k * n + j] != 0.0) { kcols.push_back(j); mark[j] = 1; }
        }
        // Snapshot rows i > k with nonzero in col k
        static thread_local std::vector<int> erows;
        erows.clear();
        for (int i : cnz[k]) if (i > k) erows.push_back(i);
        double* row_k = &A[(size_t)k * n];
        for (int i : erows) {
            double* row_i = &A[(size_t)i * n];
            double fac = row_i[k] * inv;
            row_i[k] = fac;
            if (fac == 0.0) continue;
            for (int j : kcols) {
                bool was_zero = (row_i[j] == 0.0);
                row_i[j] -= fac * row_k[j];
                if (was_zero && row_i[j] != 0.0) {
                    rnz[i].push_back(j);
                    cnz[j].push_back(i);
                }
            }
        }
        for (int j : kcols) mark[j] = 0;
    }
    return true;
}

static void lu_solve_fast(int n, const std::vector<double>& LU, const std::vector<int>& piv,
                          const std::vector<int>& perm, const std::vector<int>& invp,
                          const std::vector<double>& b_orig, std::vector<double>& x_orig) {
    static thread_local std::vector<double> x;
    x.resize(n);
    for (int i = 0; i < n; ++i) x[i] = b_orig[perm[piv[i]]];
    // L solve (skip zeros!)
    for (int i = 1; i < n; ++i) {
        double s = x[i];
        const double* row = &LU[(size_t)i * n];
        for (int j = 0; j < i; ++j) if (row[j] != 0.0) s -= row[j] * x[j];
        x[i] = s;
    }
    // U solve (skip zeros!)
    for (int i = n - 1; i >= 0; --i) {
        double s = x[i];
        const double* row = &LU[(size_t)i * n];
        for (int j = i + 1; j < n; ++j) if (row[j] != 0.0) s -= row[j] * x[j];
        x[i] = s / row[i];
    }
    x_orig.resize(n);
    for (int i = 0; i < n; ++i) x_orig[i] = x[invp[i]];
}

struct SolverWS {
    int n, n_aux;
    std::vector<double> f0, f1, f_tmp, J, LU, rhs, dx, y_try, y_mid, aux0, aux1, aux_mid;
    std::vector<int> piv, perm, invp, ac, ar;
    bool lu_valid = false;
    double lu_hd = -1.0;
    SolverWS(const Network& net)
        : n(net.n_sp), n_aux(net.n_tot - net.n_sp), f0(n), f1(n), f_tmp(n),
          J((size_t)n * n), LU((size_t)n * n), rhs(n), dx(n),
          y_try(net.n_tot), y_mid(net.n_tot), aux0(n_aux), aux1(n_aux), aux_mid(n_aux),
          perm(n), invp(n) {
        // Immobile species first (reverse order so dissociation flows mostly lower-tri -> minimal fill-in!),
        // mobile species last (arrowhead border <= 8 cols!).
        int pos = 0;
        for (int i = n - 1; i >= 0; --i) if (!net.sp[i].mobile) { perm[pos] = i; invp[i] = pos++; }
        for (int i = 0; i < n; ++i) if (net.sp[i].mobile) { perm[pos] = i; invp[i] = pos++; }
    }
};

// Advance one implicit step: y - hd * f(y) = target, reusing LU across iterations & stages!
static bool be_step(const Network& net, const Network::TempRates& R, double K_raw, double K_eff,
                    const std::vector<double>& y0, double hd, std::vector<double>& y_out,
                    SolverWS& ws, const double* target_const = nullptr) {
    int n = ws.n;
    for (int i = 0; i < net.n_tot; ++i) ws.y_try[i] = y0[i];

    double prev_err = 1e300;
    bool refactored = false;
    for (int it = 0; it < 12; ++it) {
        bool need_lu = (!ws.lu_valid || std::fabs(hd - ws.lu_hd) > 1e-12 * ws.lu_hd);
        net.eval_rhs_jac(ws.y_try.data(), R, K_raw, K_eff, ws.f_tmp.data(),
                         need_lu ? ws.J.data() : nullptr, ws.aux1.data());
        double err = 0.0;
        for (int i = 0; i < n; ++i) {
            double target = target_const ? target_const[i] : y0[i];
            double g = ws.y_try[i] - target - hd * ws.f_tmp[i];
            ws.rhs[i] = -g;
            double sc = net.P.atol + net.P.rtol * std::max(std::fabs(y0[i]), std::fabs(ws.y_try[i]));
            err = std::max(err, std::fabs(g) / sc);
        }
        if (err < 1e-4) {
            y_out.resize(net.n_tot);
            for (int i = 0; i < n; ++i) y_out[i] = std::max(0.0, ws.y_try[i]);
            for (int i = 0; i < ws.n_aux; ++i) y_out[n + i] = y0[n + i] + hd * ws.aux1[i];
            return true;
        }
        if (need_lu || (it >= 2 && err > 0.3 * prev_err && !refactored)) {
            if (!need_lu) {
                net.eval_rhs_jac(ws.y_try.data(), R, K_raw, K_eff, ws.f_tmp.data(), ws.J.data(), ws.aux1.data());
                refactored = true;
            }
            for (int i = 0; i < n; ++i) {
                int oi = ws.perm[i];
                double* lrow = &ws.LU[(size_t)i * n];
                const double* jrow = &ws.J[(size_t)oi * n];
                for (int j = 0; j < n; ++j) lrow[j] = -hd * jrow[ws.perm[j]];
                lrow[i] += 1.0;
            }
            if (!lu_factor_fast(n, ws.LU, ws.piv, ws.ac, ws.ar)) { ws.lu_valid = false; return false; }
            ws.lu_valid = true;
            ws.lu_hd = hd;
        }
        prev_err = err;
        lu_solve_fast(n, ws.LU, ws.piv, ws.perm, ws.invp, ws.rhs, ws.dx);
        double max_rel = 0.0;
        for (int i = 0; i < n; ++i) {
            ws.y_try[i] += ws.dx[i];
            if (ws.y_try[i] < 0.0) ws.y_try[i] = 0.0;
            double sc = net.P.atol + net.P.rtol * std::max(std::fabs(y0[i]), std::fabs(ws.y_try[i]));
            max_rel = std::max(max_rel, std::fabs(ws.dx[i]) / sc);
        }
        if (max_rel < 1e-3 && err < 1e-2) {
            net.eval_rhs_jac(ws.y_try.data(), R, K_raw, K_eff, ws.f_tmp.data(), nullptr, ws.aux1.data());
            y_out.resize(net.n_tot);
            for (int i = 0; i < n; ++i) y_out[i] = std::max(0.0, ws.y_try[i]);
            for (int i = 0; i < ws.n_aux; ++i) y_out[n + i] = y0[n + i] + hd * ws.aux1[i];
            return true;
        }
    }
    ws.lu_valid = false;
    return false;
}

// Integrate [t_start, t_end] with adaptive TR-BDF2 and a stage divided difference.
// Handles optional time-varying T(t_in_cycle).
static void integrate_interval(const Network& net, std::vector<double>& y,
                               double t_start, double t_end, int is_on,
                               double t_cycle_offset, SolverWS& ws,
                               double h_init = -1.0, int* n_steps_out = nullptr) {
    static constexpr double GAM = 2.0 - 1.4142135623730950488; // 2 - sqrt(2)
    static constexpr double W1 = (1.0 - GAM) / (2.0 - GAM);
    static constexpr double W2 = 1.0 / (2.0 - GAM);
    double K_raw = net.P.pulsed ? (is_on ? net.P.K_avg * (net.P.tau_p + net.P.t_off) / net.P.tau_p : 0.0) : net.P.K_avg;
    double K_eff = net.K_eff_at(is_on);

    double span = t_end - t_start;
    if (span <= 0.0) return;
    double h = (h_init > 0.0) ? std::min(h_init, span) : std::min(span, is_on ? span / 4.0 : std::max(1e-11, span * 1e-4));
    double t = t_start;
    Network::TempRates R;
    double T_cached = -1.0;
    ws.lu_valid = false;
    std::vector<double> y_g(net.n_tot), y_2(net.n_tot), y_be(net.n_tot), c_vec(net.n_sp);
    int steps = 0;

    while (t < t_end - 1e-15 * std::max(1.0, t_end)) {
        if (h > t_end - t) h = t_end - t;
        double T_mid = net.temp_at(t_cycle_offset + (t - t_start) + 0.5 * h, is_on);
        if (std::fabs(T_mid - T_cached) > 0.25 || T_cached < 0.0) {
            net.eval_rates(T_mid, R);
            T_cached = T_mid;
            ws.lu_valid = false;
        }
        // Check if spike is changing rapidly -> limit step to keep dT <= 10 K
        if (net.P.dT_spike > 0.0 && net.P.pulsed) {
            double tc = t_cycle_offset + (t - t_start);
            double dTdt = (net.P.dT_spike / net.P.tau_T) * std::exp(-tc / net.P.tau_T);
            if (dTdt * h > 10.0) h = std::max(1e-14, 10.0 / dTdt);
            if (h > t_end - t) h = t_end - t;
        }

        // Stage 1: Trapezoidal step from t to t + GAM*h
        net.eval_rhs_jac(y.data(), R, K_raw, K_eff, ws.f0.data(), nullptr, ws.aux0.data());
        for (int i = 0; i < ws.n; ++i) c_vec[i] = y[i] + 0.5 * GAM * h * ws.f0[i];
        bool ok = be_step(net, R, K_raw, K_eff, y, 0.5 * GAM * h, y_g, ws, c_vec.data());
        if (ok) {
            // Stage 2: BDF2 step to t + h using (y, y_g)
            net.eval_rhs_jac(y_g.data(), R, K_raw, K_eff, ws.f1.data(), nullptr, ws.aux_mid.data());
            double a_y = (1.0 - GAM) * (1.0 - GAM) / (GAM * (2.0 - GAM));
            double a_g = 1.0 / (GAM * (2.0 - GAM));
            double b_2 = (1.0 - GAM) / (2.0 - GAM);
            for (int i = 0; i < ws.n; ++i) c_vec[i] = (a_g * y_g[i] - a_y * y[i]);
            ok = be_step(net, R, K_raw, K_eff, y_g, b_2 * h, y_2, ws, c_vec.data());
            // Exact TR-BDF2 quadrature weights for aux/conservation counters:
            // w0 = w1 = 1 / (2*(2-GAM)), w2 = (1-GAM)/(2-GAM) = b_2; sum = 1.0 identically!
            if (ok) {
                double wg = 0.5 / (2.0 - GAM);
                for (int i = 0; i < ws.n_aux; ++i) {
                    y_2[ws.n + i] = y[ws.n + i] + h * (wg * ws.aux0[i] + wg * ws.aux_mid[i] + b_2 * ws.aux1[i]);
                }
            }
            (void)W1; (void)W2;
        }
        // For smooth y, d = -h^2 y''' / 2 + O(h^3), with units of density / time.
        // The TR-BDF2 local defect has leading magnitude |k_err h^3 y'''|.
        // The old h^2*d formula underweights short steps. Retain it for replay only.
        double err = 10.0;
        if (ok) {
            net.eval_rhs_jac(y_2.data(), R, K_raw, K_eff, ws.f_tmp.data(), nullptr, nullptr);
            double k_err = (-3.0 * GAM * GAM + 4.0 * GAM - 2.0) / (12.0 * (2.0 - GAM));
            err = 0.0;
            for (int i = 0; i < ws.n; ++i) {
                double d = (1.0 / GAM) * (ws.f1[i] - ws.f0[i]) - (1.0 / (1.0 - GAM)) * (ws.f_tmp[i] - ws.f1[i]);
                double est = net.P.legacy_estimator ? std::fabs(k_err * h * h * d)
                                                    : std::fabs(2.0 * k_err * h * d);
                double sc = net.P.atol + net.P.rtol * std::max(std::fabs(y[i]), std::fabs(y_2[i]));
                err = std::max(err, est / sc);
            }
        }
        if (ok && err <= 1.0) {
            y.swap(y_2);
            t += h;
            steps++;
            double fac = (err < 1e-6) ? 4.0 : std::min(4.0, std::max(0.5, 0.9 * std::pow(err, -1.0 / 3.0)));
            h *= fac;
        } else {
            h *= (ok ? std::max(0.1, std::min(0.5, 0.8 * std::pow(err, -1.0 / 3.0))) : 0.25);
            if (h < 1e-18 * std::max(1.0, span)) {
                // Emergency tiny BE step
                ok = be_step(net, R, K_raw, K_eff, y, std::min(1e-15, t_end - t), y_be, ws, nullptr);
                if (!ok) { std::cerr << "FATAL step failure at t=" << t << "\n"; std::exit(2); }
                y.swap(y_be);
                t += std::min(1e-15, t_end - t);
                steps++;
            }
        }
    }
    if (n_steps_out) *n_steps_out += steps;
}

struct Summary {
    double t = 0, dpa = 0;
    double C_I1 = 0, C_V1 = 0, C_He1 = 0;
    double N_Icl = 0, mean_Icl = 0, M_Icl = 0;     // I_n (n>=2) + I_tail
    double N_Vcl = 0, mean_Vcl = 0, M_Vcl = 0;     // V_m (m>=2) + V_tail
    double N_HV = 0, mean_V_HV = 0, mean_He_HV = 0, M_He_HV = 0, M_V_HV = 0; // He_p V_m + HV_tail
    double N_Hep = 0; // He_p (p>=2)
    double swelling = 0; // Omega_a * (all V in clusters + HeV)
    double cons_err_I = 0, cons_err_V = 0, cons_err_He = 0;
    double f_tail_I = 0, f_tail_V = 0, f_tail_HV = 0;
    double R_IV = 0, S_I = 0, S_V = 0, S_He = 0;
    double wall_s = 0;
    int n_steps = 0, n_pulses_exact = 0, n_macro = 0;
};

static Summary summarize(const Network& net, const std::vector<double>& y, double t, double dpa) {
    Summary s;
    s.t = t; s.dpa = dpa;
    s.C_I1 = y[net.idx_I(1)];
    s.C_V1 = y[net.idx_V(1)];
    s.C_He1 = y[net.idx_Hp(1)];
    double I_tot = s.C_I1, V_tot = s.C_V1, He_tot = s.C_He1;
    for (int n = 2; n <= net.P.N_I; ++n) {
        double c = y[net.idx_I(n)];
        s.N_Icl += c; s.M_Icl += n * c; I_tot += n * c;
    }
    s.N_Icl += y[net.t_CI]; s.M_Icl += y[net.t_MI]; I_tot += y[net.t_MI];
    s.mean_Icl = (s.N_Icl > 1e-30) ? s.M_Icl / s.N_Icl : 0.0;
    s.f_tail_I = (s.M_Icl > 1e-30) ? y[net.t_MI] / s.M_Icl : 0.0;

    for (int m = 2; m <= net.P.N_V; ++m) {
        double c = y[net.idx_V(m)];
        s.N_Vcl += c; s.M_Vcl += m * c; V_tot += m * c;
    }
    s.N_Vcl += y[net.t_CV]; s.M_Vcl += y[net.t_MV]; V_tot += y[net.t_MV];
    s.mean_Vcl = (s.N_Vcl > 1e-30) ? s.M_Vcl / s.N_Vcl : 0.0;
    s.f_tail_V = (s.M_Vcl > 1e-30) ? y[net.t_MV] / s.M_Vcl : 0.0;

    for (int p = 2; p <= net.P.N_Hp; ++p) {
        double c = y[net.idx_Hp(p)];
        s.N_Hep += c; He_tot += p * c;
    }
    for (int p = 1; p <= net.P.N_He; ++p) {
        for (int m = 1; m <= net.P.N_VH; ++m) {
            double c = y[net.idx_HV(p, m)];
            s.N_HV += c; s.M_He_HV += p * c; s.M_V_HV += m * c;
            He_tot += p * c; V_tot += m * c;
        }
    }
    s.N_HV += y[net.t_CHV]; s.M_He_HV += y[net.t_HeHV]; s.M_V_HV += y[net.t_VHV];
    He_tot += y[net.t_HeHV]; V_tot += y[net.t_VHV];
    s.mean_V_HV = (s.N_HV > 1e-30) ? s.M_V_HV / s.N_HV : 0.0;
    s.mean_He_HV = (s.N_HV > 1e-30) ? s.M_He_HV / s.N_HV : 0.0;
    s.f_tail_HV = (s.M_V_HV > 1e-30) ? y[net.t_VHV] / s.M_V_HV : 0.0;

    s.swelling = net.Omega_a * (s.M_Vcl + s.M_V_HV);
    s.R_IV = y[net.c_RIV]; s.S_I = y[net.c_SI]; s.S_V = y[net.c_SV]; s.S_He = y[net.c_SHe];
    double I_exp = y[net.c_InjI] + y[net.c_TM];
    double V_exp = y[net.c_InjV] + y[net.c_TM];
    double He_exp = y[net.c_InjHe];
    s.cons_err_I = std::fabs((I_tot + s.S_I + s.R_IV) - I_exp) / std::max(I_exp, 1.0);
    s.cons_err_V = std::fabs((V_tot + s.S_V + s.R_IV) - V_exp) / std::max(V_exp, 1.0);
    s.cons_err_He = (He_exp > 0) ? std::fabs((He_tot + s.S_He) - He_exp) / He_exp : 0.0;
    return s;
}

static Summary run_sim(const Params& P) {
    auto t0 = std::chrono::steady_clock::now();
    Network net;
    net.build(P);
    SolverWS ws(net);
    std::vector<double> y(net.n_tot, 0.0);

    double T_total = (P.total_time > 0.0) ? P.total_time : P.total_dpa / P.K_avg;
    std::ofstream ftr;
    if (!P.dump_trace.empty()) {
        ftr.open(P.dump_trace);
        ftr << "t,dpa,C_I1,C_V1,C_He1,N_Icl,mean_Icl,N_Vcl,mean_Vcl,N_HV,mean_V_HV,mean_He_HV,swelling\n";
    }
    auto log_tr = [&](double t, double dpa) {
        if (!ftr.is_open()) return;
        auto s = summarize(net, y, t, dpa);
        ftr << std::setprecision(8) << t << "," << dpa << "," << s.C_I1 << "," << s.C_V1 << "," << s.C_He1
            << "," << s.N_Icl << "," << s.mean_Icl << "," << s.N_Vcl << "," << s.mean_Vcl
            << "," << s.N_HV << "," << s.mean_V_HV << "," << s.mean_He_HV << "," << s.swelling << "\n";
    };

    int n_steps = 0, n_exact = 0, n_macro = 0;
    double dpa_done = 0.0;

    if (!P.pulsed) {
        // Continuous irradiation — log logarithmically spaced trace points
        if (ftr.is_open()) {
            double t = 0.0;
            for (int k = 0; k <= 60; ++k) {
                double tn = T_total * std::pow(10.0, -6.0 + 6.0 * k / 60.0);
                if (tn > T_total) tn = T_total;
                if (tn > t) {
                    integrate_interval(net, y, t, tn, 1, 0.0, ws, -1.0, &n_steps);
                    t = tn;
                }
                log_tr(t, t * P.K_avg);
            }
        } else {
            integrate_interval(net, y, 0.0, T_total, 1, 0.0, ws, -1.0, &n_steps);
        }
        dpa_done = T_total * P.K_avg;
    } else {
        double T_cyc = P.tau_p + P.t_off;
        double n_cyc_tot_d = T_total / T_cyc;
        double cyc_done = 0.0;
        double next_log_d = 1e-6;
        double K_inst = P.K_avg * T_cyc / P.tau_p;
        auto do_one_pulse = [&](std::vector<double>& st) {
            integrate_interval(net, st, 0.0, P.tau_p, 1, 0.0, ws, -1.0, &n_steps);
            integrate_interval(net, st, 0.0, P.t_off, 0, P.tau_p, ws, -1.0, &n_steps);
            n_exact++;
        };

        // Adaptive error-controlled RK2 (Heun) stroboscopic cycle-map integrator!
        // Advances discrete pulse map Phi(y) directly via adaptive macro-step M (double or float integer cycles).
        // force_exact=1 resolves each pulse numerically, without cycle extrapolation.
        int init_exact = P.force_exact ? (int)std::ceil(n_cyc_tot_d) : std::min((int)std::ceil(n_cyc_tot_d), 10);
        double cyc_target = n_cyc_tot_d;
        double M_cur = 1.0;

        while (cyc_done < cyc_target - 1e-12) {
            double rem = cyc_target - cyc_done;
            if (rem < 1.0 - 1e-12) {
                double dt = rem * T_cyc;
                double on = std::min(dt, P.tau_p);
                integrate_interval(net, y, 0.0, on, 1, 0.0, ws, -1.0, &n_steps);
                if (dt > P.tau_p) integrate_interval(net, y, 0.0, dt - P.tau_p, 0, P.tau_p, ws, -1.0, &n_steps);
                cyc_done = cyc_target;
                // Irradiation is over once the ON part is over. A fractional
                // cycle does not in general deliver that fraction of a shot.
                dpa_done += K_inst * on;
                break;
            }
            if (P.force_exact || cyc_done < init_exact || n_cyc_tot_d <= P.max_exact_pulses || rem < 3.0) {
                do_one_pulse(y);
                cyc_done += 1.0;
                dpa_done = cyc_done * K_inst * P.tau_p;
                if (ftr.is_open() && (cyc_done >= next_log_d * n_cyc_tot_d || cyc_done <= 5)) {
                    log_tr(cyc_done * T_cyc, dpa_done);
                    while (next_log_d * n_cyc_tot_d <= cyc_done) next_log_d *= 1.35;
                }
                continue;
            }
            // Evaluate dy1 = Phi(y) - y once per macro-step attempt base
            std::vector<double> y1 = y;
            do_one_pulse(y1);
            cyc_done += 1.0;
            rem = cyc_target - cyc_done;
            std::vector<double> dy1(net.n_tot);
            for (int i = 0; i < net.n_tot; ++i) dy1[i] = y1[i] - y[i];

            // Scale-aware floor prevents tiny newborn species from pinning M=1
            double pop_I = 0, pop_V = 0, pop_HV = 0;
            for (int n = 1; n <= net.P.N_I; ++n) pop_I += y1[net.idx_I(n)];
            for (int m = 1; m <= net.P.N_V; ++m) pop_V += y1[net.idx_V(m)];
            for (int p = 1; p <= net.P.N_He; ++p) for (int m = 1; m <= net.P.N_VH; ++m) pop_HV += y1[net.idx_HV(p, m)];
            auto species_scale = [&](int i) -> double {
                double base = 1e14;
                if (i < net.n_sp) {
                    int tp = net.sp[i].type;
                    if (tp == 0) base = std::max(1e14, 5e-3 * pop_I);
                    else if (tp == 1) base = std::max(1e14, 5e-3 * pop_V);
                    else if (tp == 3) base = std::max(1e14, 5e-3 * pop_HV);
                } else if (i == net.t_CI || i == net.t_MI) base = std::max(1e14, 5e-3 * pop_I);
                else if (i == net.t_CV || i == net.t_MV) base = std::max(1e14, 5e-3 * pop_V);
                else if (i >= net.t_CHV && i < net.n_sp + 7) base = std::max(1e14, 5e-3 * pop_HV);
                return std::max(base, std::fabs(y1[i]));
            };

            // Try adaptive M (halving on rejection, growing up to 3x on clean acceptance)
            double M_try = std::min({rem - 0.0, std::max(2.0, M_cur), std::max(2.0, cyc_done * 2.0)});
            bool accepted = false;
            std::vector<double> y_new(net.n_tot), y_pred(net.n_tot), y_pred1(net.n_tot);
            for (int attempt = 0; attempt < 8; ++attempt) {
                double M = std::floor(M_try);
                if (M < 2.0) break;
                bool neg_pred = false;
                for (int i = 0; i < net.n_tot; ++i) {
                    double yp = y1[i] + M * dy1[i];
                    if (i < net.n_sp && net.sp[i].mobile) {
                        // Allow slowly accumulating mobile species (e.g. V1 at 373 K where tau_V ~ t_off) to extrapolate cleanly;
                        // only clamp fast-relaxing mobile species that would overshoot below 0.
                        y_pred[i] = (yp < 0.0) ? y1[i] * 0.5 : yp;
                        if (yp < -0.5 * std::max(1e15, y1[i]) && y1[i] > 1e16) { neg_pred = true; break; }
                        continue;
                    }
                    y_pred[i] = yp;
                    if (i < net.n_sp && y_pred[i] < -1e-2 * species_scale(i)) { neg_pred = true; break; }
                    if (y_pred[i] < 0.0) y_pred[i] = 0.0;
                }
                if (neg_pred) { M_try *= 0.4; continue; }
                y_pred1 = y_pred;
                do_one_pulse(y_pred1);
                double max_curv = 0.0;
                bool ok = true;
                for (int i = 0; i < net.n_tot; ++i) {
                    double dy2 = y_pred1[i] - y_pred[i];
                    if (i < net.n_sp && net.sp[i].mobile) {
                        double yn = y1[i] + 0.5 * M * (dy1[i] + dy2);
                        if (yn < -0.2 * std::max(1e15, y1[i]) && y1[i] > 1e16) { ok = false; break; }
                        y_new[i] = (yn < 0.0) ? 0.0 : yn;
                        if (y1[i] > 1e16 || y_new[i] > 1e16) {
                            double cerr = 0.5 * M * std::fabs(dy2 - dy1[i]) / std::max(1e16, std::max(y1[i], y_new[i]));
                            max_curv = std::max(max_curv, cerr);
                        }
                        continue;
                    }
                    double yn = y1[i] + 0.5 * M * (dy1[i] + dy2);
                    if (i < net.n_sp && yn < -1e-2 * species_scale(i)) { ok = false; break; }
                    y_new[i] = (yn < 0.0) ? 0.0 : yn;
                    if (i < net.n_sp + 7) {
                        double sc = species_scale(i);
                        double cerr = 0.5 * M * std::fabs(dy2 - dy1[i]) / sc;
                        max_curv = std::max(max_curv, cerr);
                    }
                }
                if (ok && max_curv <= P.macro_rel_tol) {
                    y.swap(y_new);
                    cyc_done += M;
                    n_macro++;
                    double fac = (max_curv < 1e-4) ? 3.5 : std::min(3.5, std::max(1.2, 0.85 * std::sqrt(P.macro_rel_tol / max_curv)));
                    M_cur = M * fac;
                    accepted = true;
                    break;
                }
                if (ok && max_curv > 0.0) {
                    M_try = M * std::max(0.2, std::min(0.6, 0.8 * std::sqrt(P.macro_rel_tol / max_curv)));
                } else {
                    M_try *= 0.4;
                }
            }
            if (!accepted) {
                y.swap(y1);
                M_cur = 1.0;
            }
            dpa_done = cyc_done * K_inst * P.tau_p;
            if (ftr.is_open() && cyc_done >= next_log_d * n_cyc_tot_d) {
                log_tr(cyc_done * T_cyc, dpa_done);
                while (next_log_d * n_cyc_tot_d <= cyc_done) next_log_d *= 1.35;
            }
        }
        if (ftr.is_open()) log_tr(T_total, dpa_done);
    }

    if (!P.dump_dist.empty()) {
        std::ofstream fd(P.dump_dist);
        fd << "type,he,v,i,r_nm,conc_m3\n";
        for (int k = 0; k < net.n_sp; ++k) {
            const auto& S = net.sp[k];
            if (y[k] > 1e-6)
                fd << S.type << "," << S.he << "," << S.v << "," << S.i << ","
                   << std::setprecision(6) << S.r * 1e9 << "," << std::setprecision(8) << y[k] << "\n";
        }
        if (y[net.t_CI] > 1e-6) fd << "10,0,0," << (y[net.t_MI]/y[net.t_CI]) << ",0," << y[net.t_CI] << "\n";
        if (y[net.t_CV] > 1e-6) fd << "11,0," << (y[net.t_MV]/y[net.t_CV]) << ",0,0," << y[net.t_CV] << "\n";
        if (y[net.t_CHV] > 1e-6) fd << "12," << (y[net.t_HeHV]/y[net.t_CHV]) << "," << (y[net.t_VHV]/y[net.t_CHV]) << ",0,0," << y[net.t_CHV] << "\n";
    }

    Summary s = summarize(net, y, T_total, dpa_done);
    s.n_steps = n_steps; s.n_pulses_exact = n_exact; s.n_macro = n_macro;
    s.wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return s;
}

static void print_header() {
    std::cout << "tag,T0,pulsed,tau_p,t_off,K_avg,K_inst,t_end,dpa,"
                 "C_I1,C_V1,C_He1,N_Icl,mean_Icl,N_Vcl,mean_Vcl,N_HV,mean_V_HV,mean_He_HV,swelling,"
                 "f_tail_I,f_tail_V,f_tail_HV,cons_I,cons_V,cons_He,R_IV,S_I,S_V,S_He,"
                 "n_steps,n_exact,n_macro,wall_s\n";
}

static void print_row(const Params& P, const Summary& s) {
    double K_inst = P.pulsed ? P.K_avg * (P.tau_p + P.t_off) / P.tau_p : P.K_avg;
    std::cout << P.tag << "," << std::setprecision(8)
              << P.T0 << "," << P.pulsed << "," << P.tau_p << "," << P.t_off << ","
              << P.K_avg << "," << K_inst << "," << s.t << "," << s.dpa << ","
              << s.C_I1 << "," << s.C_V1 << "," << s.C_He1 << ","
              << s.N_Icl << "," << s.mean_Icl << "," << s.N_Vcl << "," << s.mean_Vcl << ","
              << s.N_HV << "," << s.mean_V_HV << "," << s.mean_He_HV << "," << s.swelling << ","
              << s.f_tail_I << "," << s.f_tail_V << "," << s.f_tail_HV << ","
              << s.cons_err_I << "," << s.cons_err_V << "," << s.cons_err_He << ","
              << s.R_IV << "," << s.S_I << "," << s.S_V << "," << s.S_He << ","
              << s.n_steps << "," << s.n_pulses_exact << "," << s.n_macro << "," << s.wall_s << "\n";
}

static void apply_kv(Params& P, const std::string& kv) {
    auto eq = kv.find('=');
    if (eq == std::string::npos) return;
    std::string k = kv.substr(0, eq), v = kv.substr(eq + 1);
    auto d = [&]() { return std::stod(v); };
    auto i = [&]() { return std::stoi(v); };
    if (k == "tag") P.tag = v;
    else if (k == "T0") P.T0 = d();
    else if (k == "pulsed") P.pulsed = i();
    else if (k == "tau_p") P.tau_p = d();
    else if (k == "t_off") P.t_off = d();
    else if (k == "K_avg") P.K_avg = d();
    else if (k == "he_appm_dpa") P.he_appm_dpa = d();
    else if (k == "xi_surv") P.xi_surv = d();
    else if (k == "f_I_cl") P.f_I_cl = d();
    else if (k == "f_V_cl") P.f_V_cl = d();
    else if (k == "total_dpa") P.total_dpa = d();
    else if (k == "total_time") P.total_time = d();
    else if (k == "rho_d") P.rho_d = d();
    else if (k == "bias_I") P.bias_I = d();
    else if (k == "sink_model") P.sink_model = i();
    else if (k == "Em_V1") P.Em_V1 = d();
    else if (k == "Em_I1") P.Em_I1 = d();
    else if (k == "Em_He1") P.Em_He1 = d();
    else if (k == "Eb_I2") P.Eb_I2 = d();
    else if (k == "Eb_He1V1") P.Eb_He1V1 = d();
    else if (k == "Eb_HeV_log") P.Eb_HeV_log = d();
    else if (k == "Eb_V_bulk") P.Eb_V_bulk = d();
    else if (k == "Eb_V_surf") P.Eb_V_surf = d();
    else if (k == "Eb_He_from_HeV") P.Eb_He_from_HeV = d();
    else if (k == "allow_I_diss") P.allow_I_diss = i();
    else if (k == "allow_trap_mut") P.allow_trap_mut = i();
    else if (k == "mobile_V24") P.mobile_V24 = i();
    else if (k == "mobile_He23") P.mobile_He23 = i();
    else if (k == "loop_radius_2d") P.loop_radius_2d = i();
    else if (k == "Em_I2") P.Em_I2 = d();
    else if (k == "N_I") P.N_I = i();
    else if (k == "N_V") P.N_V = i();
    else if (k == "N_He") P.N_He = i();
    else if (k == "N_VH") P.N_VH = i();
    else if (k == "overlap_on") P.overlap_on = i();
    else if (k == "K_ov") P.K_ov = d();
    else if (k == "alpha_ov") P.alpha_ov = d();
    else if (k == "b_bal") P.b_bal = d();
    else if (k == "dT_spike") P.dT_spike = d();
    else if (k == "tau_T") P.tau_T = d();
    else if (k == "rtol") P.rtol = d();
    else if (k == "atol") P.atol = d();
    else if (k == "max_exact_pulses") P.max_exact_pulses = i();
    else if (k == "macro_rel_tol") P.macro_rel_tol = d();
    else if (k == "force_exact") P.force_exact = i();
    else if (k == "legacy_estimator") P.legacy_estimator = i();
    else if (k == "dump_dist") P.dump_dist = v;
    else if (k == "dump_trace") P.dump_trace = v;
    else { std::cerr << "Unknown param: " << k << "\n"; std::exit(1); }
}

// Mode:
//   cd_sim --batch <stdin: one job per line of key=val tokens>
//   cd_sim key=val ...
#ifndef CD_SIM_LIBRARY
int main(int argc, char** argv) {
    if (argc >= 2 && std::string(argv[1]) == "--batch") {
        // Optional header suppression via --no-header
        bool hdr = true;
        for (int i = 2; i < argc; ++i) if (std::string(argv[i]) == "--no-header") hdr = false;
        if (hdr) print_header();
        std::string line;
        while (std::getline(std::cin, line)) {
            if (line.empty() || line[0] == '#') continue;
            Params P;
            std::istringstream iss(line);
            std::string tok;
            while (iss >> tok) apply_kv(P, tok);
            Summary s = run_sim(P);
            print_row(P, s);
            std::cout.flush();
        }
        return 0;
    }
    Params P;
    bool hdr = true;
    for (int i = 1; i < argc; ++i) {
        std::string a(argv[i]);
        if (a == "--no-header") hdr = false;
        else apply_kv(P, a);
    }
    if (hdr) print_header();
    Summary s = run_sim(P);
    print_row(P, s);
    return 0;
}
#endif
