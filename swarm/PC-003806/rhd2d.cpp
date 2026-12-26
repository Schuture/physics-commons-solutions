// rhd2d.cpp — 2D Axisymmetric (r, theta) HLLC/HLLE Radiation Hydrodynamics for Pop III Disks
// Includes: exact geometric pressure-source conservation, angular-momentum conservation,
// Case-B EUV ray-tracing + photoheating, calibrated Ly-alpha radiation pressure
// (off / fixed MF=50 [Chen+2026] / Nebrin+2025 destruction + 2A leakage factor),
// and optional prescribed bipolar outflow/jet inside theta < theta_jet.
//
// Compile: g++ -O3 -march=native -fopenmp rhd2d.cpp -o rhd2d
//
#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <string>
#include <algorithm>
#include <iomanip>
#include <chrono>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "atomic_rates.hpp"

using namespace lya;

constexpr double GAMMA = 5.0 / 3.0;
constexpr double GM1   = GAMMA - 1.0;

struct Cons { double rho, mr, mt, lp, E; };
struct Prim { double rho, vr, vt, vp, P; };

inline double mu_of_x(double x) {
    // Primordial X=0.753, Y=0.247: neutral atomic -> (X+Y/4)^-1 = 1.227; H II + He I -> (2X+Y/4)^-1 = 0.638
    return 1.227 / (1.0 + 0.923 * std::clamp(x, 0.0, 1.0));
}

inline Prim cons_to_prim(const Cons& u, double rs, double rho_fl, double P_fl) {
    double rho = std::max(u.rho, rho_fl);
    double inv = 1.0 / rho;
    double vr = u.mr * inv;
    double vt = u.mt * inv;
    double vp = u.lp / std::max(rho * rs, 1e-30);
    double ek = 0.5 * rho * (vr * vr + vt * vt + vp * vp);
    double P = std::max(GM1 * (u.E - ek), P_fl);
    return {rho, vr, vt, vp, P};
}

inline Cons prim_to_cons(const Prim& w, double rs) {
    double ek = 0.5 * w.rho * (w.vr * w.vr + w.vt * w.vt + w.vp * w.vp);
    return {w.rho, w.rho * w.vr, w.rho * w.vt, w.rho * rs * w.vp, w.P / GM1 + ek};
}

inline double sound_speed(const Prim& w) {
    return std::sqrt(GAMMA * w.P / std::max(w.rho, 1e-30));
}

// HLLE flux along normal direction (dir=0: r, dir=1: theta)
// Note: pressure is stored separately so exact FV geometric pressure source is applied!
inline void hlle_flux(const Prim& wL, const Prim& wR, double rs, int dir,
                      Cons& F, double& P_face) {
    Cons uL = prim_to_cons(wL, rs), uR = prim_to_cons(wR, rs);
    double vnL = (dir == 0) ? wL.vr : wL.vt;
    double vnR = (dir == 0) ? wR.vr : wR.vt;
    double cL = sound_speed(wL), cR = sound_speed(wR);
    double sL = std::min({vnL - cL, vnR - cR, 0.0});
    double sR = std::max({vnL + cL, vnR + cR, 0.0});
    auto flux_fn = [&](const Prim& w, const Cons& u, double vn) -> Cons {
        Cons f;
        f.rho = u.rho * vn;
        f.mr  = u.mr * vn + ((dir == 0) ? w.P : 0.0);
        f.mt  = u.mt * vn + ((dir == 1) ? w.P : 0.0);
        f.lp  = u.lp * vn;
        f.E   = (u.E + w.P) * vn;
        return f;
    };
    Cons fL = flux_fn(wL, uL, vnL), fR = flux_fn(wR, uR, vnR);
    double denom = std::max(sR - sL, 1e-30);
    // HLL average
    F.rho = (sR * fL.rho - sL * fR.rho + sL * sR * (uR.rho - uL.rho)) / denom;
    F.mr  = (sR * fL.mr  - sL * fR.mr  + sL * sR * (uR.mr  - uL.mr))  / denom;
    F.mt  = (sR * fL.mt  - sL * fR.mt  + sL * sR * (uR.mt  - uL.mt))  / denom;
    F.lp  = (sR * fL.lp  - sL * fR.lp  + sL * sR * (uR.lp  - uL.lp))  / denom;
    F.E   = (sR * fL.E   - sL * fR.E   + sL * sR * (uR.E   - uL.E))   / denom;
    P_face = (sR * wL.P - sL * wR.P) / denom;
    // Separate pressure flux so geometric pressure balance is exact:
    if (dir == 0) F.mr -= P_face;
    else          F.mt -= P_face;
}

inline double minmod(double a, double b) {
    if (a * b <= 0.0) return 0.0;
    return (std::abs(a) < std::abs(b)) ? a : b;
}

struct RHDOpt {
    std::string mode = "disk"; // "spitzer" or "disk"
    int Nr = 80;
    int Nt = 40;
    double r_in_au = 0.2;
    double r_out_au = 1000.0;
    double t_end_kyr = 15.0;
    double M_star = 60.0;      // Msun
    double Q_lyc_override = 0.0;
    double n_mid_1au = 1e11;   // disk midplane n_H at 1 au [cm^-3]
    double p_rho = 1.5;
    double H_over_R = 0.20;
    double n_env_1au = 1e10;   // polar infall envelope n_H at 1 au [cm^-3]
    double eps_ff = 0.5;       // infall velocity / v_ff
    double T_neut = 1000.0;
    double T_HII = 15000.0;
    double f_H2 = 1e-5;
    // Feedback toggles
    int euv_on = 1;
    int lya_mode = 0;          // 0=off, 1=fixed MF=50 (Chen+2026), 2=Nebrin+2025 pd + leakage
    double lya_leak = 1.0;     // geometric leakage factor from Stage 2A (applied when lya_mode=2)
    double lya_MF_fixed = 50.0;
    int lya_shell_wt = 1;      // 1 = concentrate near ionization front, 0 = uniform per H I
    double jet_mdot_msun_yr = 0.0; // prescribed bipolar outflow rate (both poles) [Msun/yr]
    double jet_v_kms = 100.0;      // bipolar outflow speed [km/s]
    double jet_theta_deg = 15.0;   // half-opening angle
    double spitzer_n0 = 1e4;
    double cfl = 0.30;
    int max_steps = 200000;
    int out_every = 10;
    std::string dump_ts = "";
    std::string dump_final = "";
};

int main(int argc, char** argv) {
    RHDOpt opt;
    for (int a = 1; a < argc; ++a) {
        std::string s(argv[a]);
        auto next = [&]() -> std::string { return (a + 1 < argc) ? argv[++a] : ""; };
        if (s == "--mode") opt.mode = next();
        else if (s == "--Nr") opt.Nr = std::stoi(next());
        else if (s == "--Nt") opt.Nt = std::stoi(next());
        else if (s == "--r_in_au") opt.r_in_au = std::stod(next());
        else if (s == "--r_out_au") opt.r_out_au = std::stod(next());
        else if (s == "--t_end_kyr") opt.t_end_kyr = std::stod(next());
        else if (s == "--M_star") opt.M_star = std::stod(next());
        else if (s == "--Q_lyc") opt.Q_lyc_override = std::stod(next());
        else if (s == "--n_mid_1au") opt.n_mid_1au = std::stod(next());
        else if (s == "--n_env_1au") opt.n_env_1au = std::stod(next());
        else if (s == "--H_over_R") opt.H_over_R = std::stod(next());
        else if (s == "--eps_ff") opt.eps_ff = std::stod(next());
        else if (s == "--T_neut") opt.T_neut = std::stod(next());
        else if (s == "--T_HII") opt.T_HII = std::stod(next());
        else if (s == "--fH2") opt.f_H2 = std::stod(next());
        else if (s == "--euv") opt.euv_on = std::stoi(next());
        else if (s == "--lya_mode") opt.lya_mode = std::stoi(next());
        else if (s == "--lya_leak") opt.lya_leak = std::stod(next());
        else if (s == "--lya_MF") opt.lya_MF_fixed = std::stod(next());
        else if (s == "--lya_shell") opt.lya_shell_wt = std::stoi(next());
        else if (s == "--jet_mdot") opt.jet_mdot_msun_yr = std::stod(next());
        else if (s == "--jet_v") opt.jet_v_kms = std::stod(next());
        else if (s == "--jet_theta") opt.jet_theta_deg = std::stod(next());
        else if (s == "--spitzer_n0") opt.spitzer_n0 = std::stod(next());
        else if (s == "--cfl") opt.cfl = std::stod(next());
        else if (s == "--max_steps") opt.max_steps = std::stoi(next());
        else if (s == "--dump_ts") opt.dump_ts = next();
        else if (s == "--dump_final") opt.dump_final = next();
    }

    auto t_wall0 = std::chrono::steady_clock::now();
    const bool is_spitzer = (opt.mode == "spitzer");
    const int Nr = opt.Nr, Nt = opt.Nt;
    const double r_in = (is_spitzer ? 0.01 * PC_CM : opt.r_in_au * AU_CM);
    const double r_out = (is_spitzer ? 0.8 * PC_CM : opt.r_out_au * AU_CM);
    const double t_end = opt.t_end_kyr * 1.0e3 * YR_SEC;
    const double M_star_g = is_spitzer ? 0.0 : opt.M_star * M_SUN;
    const double Q_lyc = (opt.Q_lyc_override > 0.0) ? opt.Q_lyc_override
                       : (is_spitzer ? 1.0e49 : pop3_Q_LyC(opt.M_star));
    const double L_lya = (2.0 / 3.0) * E_LYA * Q_lyc;
    const double jet_th = opt.jet_theta_deg * PI / 180.0;
    const double rho_fl = is_spitzer ? 1e-26 : 1e-22;
    const double P_fl   = is_spitzer ? 1e-18 : 1e-12;
    const double X_H = 0.753;
    const double rho_per_nH = M_H / X_H; // 1.328 * m_H

    // Grid (log-spaced r, uniform theta in [0, pi/2])
    std::vector<double> rf(Nr + 1), rc(Nr), dr(Nr);
    if (is_spitzer) {
        for (int i = 0; i <= Nr; ++i) rf[i] = r_in + (r_out - r_in) * i / Nr;
    } else {
        double lr = std::log(r_out / r_in);
        for (int i = 0; i <= Nr; ++i) rf[i] = r_in * std::exp(lr * i / Nr);
    }
    for (int i = 0; i < Nr; ++i) {
        rc[i] = is_spitzer ? 0.5 * (rf[i] + rf[i + 1]) : std::sqrt(rf[i] * rf[i + 1]);
        dr[i] = rf[i + 1] - rf[i];
    }
    std::vector<double> tf(Nt + 1), tc(Nt), dt_ang(Nt), muf(Nt + 1);
    for (int j = 0; j <= Nt; ++j) {
        tf[j] = 0.5 * PI * j / Nt;
        muf[j] = std::cos(tf[j]);
    }
    for (int j = 0; j < Nt; ++j) {
        tc[j] = 0.5 * (tf[j] + tf[j + 1]);
        dt_ang[j] = tf[j + 1] - tf[j];
    }

    auto ij = [&](int i, int j) { return i * Nt + j; };
    std::vector<double> vol(Nr * Nt), Ar((Nr + 1) * Nt), At(Nr * (Nt + 1)), rs(Nr * Nt);
    for (int i = 0; i < Nr; ++i) {
        double dvr = (rf[i+1]*rf[i+1]*rf[i+1] - rf[i]*rf[i]*rf[i]) / 3.0;
        for (int j = 0; j < Nt; ++j) {
            double dmu = muf[j] - muf[j + 1];
            vol[ij(i, j)] = 2.0 * PI * dvr * dmu; // single hemisphere (multiply by 2 for total!)
            Ar[ij(i, j)]  = 2.0 * PI * rf[i] * rf[i] * dmu;
            if (i == Nr - 1) Ar[ij(Nr, j)] = 2.0 * PI * rf[Nr] * rf[Nr] * dmu;
            At[i * (Nt + 1) + j] = PI * (rf[i+1]*rf[i+1] - rf[i]*rf[i]) * std::sin(tf[j]);
            if (j == Nt - 1) At[i * (Nt + 1) + Nt] = 0.0;
            rs[ij(i, j)] = rc[i] * std::max(std::sin(tc[j]), 1e-6);
        }
    }

    // Initialize state & outer boundary template
    std::vector<Cons> U(Nr * Nt), Unew(Nr * Nt);
    std::vector<Prim> W(Nr * Nt), W_out(Nt);
    std::vector<double> xHII(Nr * Nt, 0.0), fr_lya(Nr * Nt, 0.0), MF_ray(Nt, 0.0), R_ion(Nt, r_in);
    std::vector<double> N_HI_ray(Nt, 0.0);

    for (int i = 0; i < Nr; ++i) {
        double r = rc[i];
        double r_au = r / AU_CM;
        double h_r = std::min(opt.H_over_R * std::pow(r_au, 0.12), 0.35);
        double vK = is_spitzer ? 0.0 : std::sqrt(G_GRAV * M_star_g / r);
        double vff = std::sqrt(2.0) * vK;
        for (int j = 0; j < Nt; ++j) {
            Prim w;
            if (is_spitzer) {
                w.rho = opt.spitzer_n0 * rho_per_nH;
                w.vr = w.vt = w.vp = 0.0;
                w.P = (w.rho / (mu_of_x(0.0) * M_H)) * K_B * opt.T_neut;
            } else {
                double ct = std::cos(tc[j]), st = std::sin(tc[j]);
                double zH = ct / h_r;
                double n_disk = opt.n_mid_1au * std::pow(r_au, -opt.p_rho) * std::exp(-0.5 * zH * zH);
                double n_env  = opt.n_env_1au * std::pow(r_au, -1.5);
                double nH = n_disk + n_env;
                double f_d = n_disk / nH;
                w.rho = nH * rho_per_nH;
                w.P = (w.rho / (mu_of_x(0.0) * M_H)) * K_B * opt.T_neut;
                // Rotationally supported disk + infalling envelope
                double cs2 = w.P / w.rho;
                double vp_eq = std::sqrt(std::max(vK * vK * st - (opt.p_rho + 1.0) * cs2 / std::max(st, 0.1), 0.0));
                w.vp = f_d * vp_eq * (st > 0.1 ? 1.0 : 0.0);
                w.vr = -(1.0 - f_d) * opt.eps_ff * vff;
                w.vt = 0.0;
            }
            int m = ij(i, j);
            W[m] = w;
            U[m] = prim_to_cons(w, rs[m]);
            if (i == Nr - 1) W_out[j] = w;
        }
    }

    // Radiation update (EUV ray-tracing + Ly-alpha force)
    auto update_rad = [&]() {
        double alpha_B = ALPHA_B_1E4 * std::pow(opt.T_HII / 1.0e4, -0.7);
        double Q_per_sr = Q_lyc / (4.0 * PI);
        // Compute per-ray polar opening angle proxy for leakage (Stage 2A calibration)
        std::vector<double> ray_NHI(Nt, 0.0);
        double max_NHI = 0.0;

        #pragma omp parallel for schedule(static)
        for (int j = 0; j < Nt; ++j) {
            // 1. EUV ray-trace (exact Case-B recombination balance!)
            double rec_cum = 0.0;
            double Ri = r_in;
            bool trapped = true;
            for (int i = 0; i < Nr; ++i) {
                int m = ij(i, j);
                double nH = W[m].rho / rho_per_nH;
                double drec = alpha_B * nH * nH * (rf[i+1]*rf[i+1]*rf[i+1] - rf[i]*rf[i]*rf[i]) / 3.0; // exact per sr
                if (opt.euv_on) {
                    if (rec_cum + drec <= Q_per_sr) {
                        xHII[m] = 1.0;
                        Ri = rf[i + 1];
                    } else if (trapped) {
                        double frac = std::max(Q_per_sr - rec_cum, 0.0) / std::max(drec, 1e-300);
                        xHII[m] = std::clamp(frac, 0.0, 1.0);
                        Ri = rf[i] + frac * dr[i];
                        trapped = false;
                    } else {
                        xHII[m] = 0.0;
                    }
                    rec_cum += drec;
                } else {
                    xHII[m] = 0.0;
                }
            }
            R_ion[j] = Ri;

            // 2. Neutral H I column outside ionization front
            double NHI = 0.0, n_num = 0.0;
            for (int i = 0; i < Nr; ++i) {
                int m = ij(i, j);
                double nHI = (W[m].rho / rho_per_nH) * (1.0 - xHII[m]);
                NHI += nHI * dr[i];
                n_num += nHI * nHI * dr[i];
            }
            N_HI_ray[j] = NHI;
            ray_NHI[j] = NHI;

            // 3. Ly-alpha force multiplier along ray
            double MFj = 0.0;
            if (!is_spitzer && opt.lya_mode > 0 && NHI > 1e16 && opt.euv_on) {
                double n_eff = n_num / std::max(NHI, 1.0);
                double tau_j = NHI * sigma0_HI(opt.T_neut);
                if (opt.lya_mode == 1) {
                    MFj = opt.lya_MF_fixed;
                } else {
                    double pd_j = nebrin_pd(n_eff, opt.T_neut, opt.f_H2, 1e-5, 20.0, true, true, true).p_d_total;
                    // Smooth transition: scale by Stage 2A leakage penalty inside optically thinner cavity
                    MFj = nebrin_MF_fit(tau_j, opt.T_neut, pd_j, std::min(Ri / r_out, 0.5), true) * opt.lya_leak;
                }
            }
            MF_ray[j] = MFj;

            // Deposit radial Ly-alpha radiation force along ray:
            // int_r f_r * 4 pi r^2 dr = MF_j * L_lya / c
            if (MFj > 0.0 && NHI > 1e16) {
                // Option 1: shell-concentrated near ionization front (tau_shell = 0.05 * NHI or exponential decay)
                // Option 0: uniform per neutral H atom
                double wsum = 0.0;
                double cum = 0.0;
                double NHI_scale = std::max(0.05 * NHI, 1e21);
                for (int i = 0; i < Nr; ++i) {
                    int m = ij(i, j);
                    double nHI = (W[m].rho / rho_per_nH) * (1.0 - xHII[m]);
                    double dN = nHI * dr[i];
                    double wt = opt.lya_shell_wt ? (dN * std::exp(-cum / NHI_scale)) : dN;
                    wsum += wt;
                    cum += dN;
                }
                cum = 0.0;
                for (int i = 0; i < Nr; ++i) {
                    int m = ij(i, j);
                    double nHI = (W[m].rho / rho_per_nH) * (1.0 - xHII[m]);
                    double dN = nHI * dr[i];
                    double wt = opt.lya_shell_wt ? (nHI * std::exp(-cum / NHI_scale)) : nHI;
                    fr_lya[m] = (MFj * L_lya / (4.0 * PI * rc[i] * rc[i] * C_LIGHT)) * (wt / std::max(wsum, 1e-300));
                    cum += dN;
                }
            } else {
                for (int i = 0; i < Nr; ++i) fr_lya[ij(i, j)] = 0.0;
            }
        }
        for (int j = 0; j < Nt; ++j) max_NHI = std::max(max_NHI, ray_NHI[j]);
        (void)max_NHI;
    };

    // Jet solid angle (both poles, store hemisphere rate = jet_mdot/2)
    double jet_Omega_hem = 2.0 * PI * (1.0 - std::cos(jet_th));
    double jet_rho_inj = 0.0;
    double jet_v_cm = opt.jet_v_kms * 1.0e5;
    if (opt.jet_mdot_msun_yr > 0.0) {
        double mdot_hem = 0.5 * opt.jet_mdot_msun_yr * M_SUN / YR_SEC;
        jet_rho_inj = mdot_hem / (jet_Omega_hem * r_in * r_in * jet_v_cm);
    }

    // Time-series output
    std::ofstream ts_ofs;
    if (!opt.dump_ts.empty()) {
        ts_ofs.open(opt.dump_ts);
        ts_ofs << "t_kyr,R_ion_pole_au,R_ion_15_au,R_ion_eq_au,N_HI_pole,Mdot_in_msun_yr,Mdot_out_msun_yr,MF_pole,f_break\n";
    }

    double t = 0.0;
    int step = 0;
    double next_out = 0.0;
    double dt_out = t_end / 40.0;
    double max_R_ion_pole = 0.0, t_break_kyr = -1.0;
    double M_acc_cum = 0.0;
    double r_break_au = 0.5 * opt.r_out_au;

    // Precompute gravity array
    std::vector<double> g_r(Nr);
    for (int i = 0; i < Nr; ++i) g_r[i] = -G_GRAV * M_star_g / (rc[i] * rc[i]);

    // Main loop
    std::vector<Cons> Fr((Nr + 1) * Nt), Ft(Nr * (Nt + 1));
    std::vector<double> Pr_f((Nr + 1) * Nt), Pt_f(Nr * (Nt + 1));

    while (t < t_end && step < opt.max_steps) {
        update_rad();

        // Compute CFL timestep
        double dt = 1e30;
        #pragma omp parallel for reduction(min:dt) schedule(static)
        for (int i = 0; i < Nr; ++i) {
            for (int j = 0; j < Nt; ++j) {
                int m = ij(i, j);
                double cs = sound_speed(W[m]);
                double dtr = dr[i] / (std::abs(W[m].vr) + cs + 1e-10);
                double dtt = rc[i] * dt_ang[j] / (std::abs(W[m].vt) + cs + 1e-10);
                dt = std::min(dt, std::min(dtr, dtt));
            }
        }
        dt *= opt.cfl;
        if (t + dt > t_end) dt = t_end - t;

        // Track diagnostics
        if (t >= next_out || step == 0 || t + dt >= t_end) {
            double R_p = R_ion[0] / AU_CM;
            double R_15 = R_ion[std::min((int)(15.0 / 90.0 * Nt), Nt - 1)] / AU_CM;
            double R_eq = R_ion[Nt - 1] / AU_CM;
            if (is_spitzer) { R_p = R_ion[0] / PC_CM; R_eq = R_ion[Nt - 1] / PC_CM; }
            double mdot_in = 0.0, mdot_out = 0.0;
            for (int j = 0; j < Nt; ++j) {
                double vr0 = W[ij(0, j)].vr;
                double flux = 2.0 * Ar[ij(0, j)] * W[ij(0, j)].rho * vr0; // both hemispheres
                if (vr0 < 0.0) mdot_in += -flux;
                else           mdot_out += flux;
            }
            int nb = 0;
            for (int j = 0; j < Nt; ++j) if (R_ion[j] >= r_break_au * AU_CM) ++nb;
            double f_brk = (double)nb / Nt;
            if (R_p > max_R_ion_pole) max_R_ion_pole = R_p;
            if (!is_spitzer && t_break_kyr < 0.0 && R_p >= r_break_au) t_break_kyr = t / (1e3 * YR_SEC);
            if (!opt.dump_ts.empty()) {
                ts_ofs << std::setprecision(6)
                       << t / (1e3 * YR_SEC) << "," << R_p << "," << R_15 << "," << R_eq << ","
                       << N_HI_ray[0] << "," << mdot_in / (M_SUN / YR_SEC) << ","
                       << mdot_out / (M_SUN / YR_SEC) << "," << MF_ray[0] << "," << f_brk << "\n";
            }
            next_out += dt_out;
        }

        // Compute radial fluxes (PLM minmod reconstruction!)
        #pragma omp parallel for schedule(static)
        for (int j = 0; j < Nt; ++j) {
            for (int i = 0; i <= Nr; ++i) {
                Prim wL, wR;
                double rs_f = rf[i] * std::max(std::sin(tc[j]), 1e-6);
                if (i == 0) {
                    // Inner boundary: diode sink OR prescribed bipolar jet!
                    wR = W[ij(0, j)];
                    if (!is_spitzer && jet_rho_inj > 0.0 && tc[j] < jet_th) {
                        wL.rho = jet_rho_inj;
                        wL.vr  = jet_v_cm;
                        wL.vt  = 0.0;
                        wL.vp  = 0.0;
                        wL.P   = (wL.rho / (mu_of_x(0.5) * M_H)) * K_B * 5000.0;
                    } else {
                        wL = wR;
                        wL.vr = std::min(wR.vr, 0.0); // diode (no spurious outflow from sink)
                    }
                } else if (i == Nr) {
                    wL = W[ij(Nr - 1, j)];
                    wR = is_spitzer ? W[ij(Nr - 1, j)] : W_out[j];
                    if (is_spitzer) wR.vr = 0.0;
                } else {
                    const Prim& w0 = W[ij(i - 1, j)];
                    const Prim& w1 = W[ij(i, j)];
                    double s0_rho = (i >= 2) ? minmod(w0.rho - W[ij(i-2,j)].rho, w1.rho - w0.rho) : 0.0;
                    double s1_rho = (i + 1 < Nr) ? minmod(w1.rho - w0.rho, W[ij(i+1,j)].rho - w1.rho) : 0.0;
                    double s0_vr  = (i >= 2) ? minmod(w0.vr - W[ij(i-2,j)].vr, w1.vr - w0.vr) : 0.0;
                    double s1_vr  = (i + 1 < Nr) ? minmod(w1.vr - w0.vr, W[ij(i+1,j)].vr - w1.vr) : 0.0;
                    double s0_vt  = (i >= 2) ? minmod(w0.vt - W[ij(i-2,j)].vt, w1.vt - w0.vt) : 0.0;
                    double s1_vt  = (i + 1 < Nr) ? minmod(w1.vt - w0.vt, W[ij(i+1,j)].vt - w1.vt) : 0.0;
                    double s0_vp  = (i >= 2) ? minmod(w0.vp - W[ij(i-2,j)].vp, w1.vp - w0.vp) : 0.0;
                    double s1_vp  = (i + 1 < Nr) ? minmod(w1.vp - w0.vp, W[ij(i+1,j)].vp - w1.vp) : 0.0;
                    double s0_P   = (i >= 2) ? minmod(w0.P - W[ij(i-2,j)].P, w1.P - w0.P) : 0.0;
                    double s1_P   = (i + 1 < Nr) ? minmod(w1.P - w0.P, W[ij(i+1,j)].P - w1.P) : 0.0;
                    wL = {std::max(w0.rho + 0.5*s0_rho, rho_fl), w0.vr + 0.5*s0_vr, w0.vt + 0.5*s0_vt, w0.vp + 0.5*s0_vp, std::max(w0.P + 0.5*s0_P, P_fl)};
                    wR = {std::max(w1.rho - 0.5*s1_rho, rho_fl), w1.vr - 0.5*s1_vr, w1.vt - 0.5*s1_vt, w1.vp - 0.5*s1_vp, std::max(w1.P - 0.5*s1_P, P_fl)};
                }
                hlle_flux(wL, wR, rs_f, 0, Fr[ij(i, j)], Pr_f[ij(i, j)]);
            }
        }

        // Compute theta fluxes (reflecting axis & equator)
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < Nr; ++i) {
            for (int j = 0; j <= Nt; ++j) {
                int fid = i * (Nt + 1) + j;
                double rs_f = rc[i] * std::max(std::sin(tf[j]), 1e-6);
                if (j == 0) {
                    Ft[fid] = {0, 0, 0, 0, 0};
                    Pt_f[fid] = W[ij(i, 0)].P;
                } else if (j == Nt) {
                    Ft[fid] = {0, 0, 0, 0, 0};
                    Pt_f[fid] = W[ij(i, Nt - 1)].P;
                } else {
                    const Prim& w0 = W[ij(i, j - 1)];
                    const Prim& w1 = W[ij(i, j)];
                    double s0_rho = (j >= 2) ? minmod(w0.rho - W[ij(i,j-2)].rho, w1.rho - w0.rho) : 0.0;
                    double s1_rho = (j + 1 < Nt) ? minmod(w1.rho - w0.rho, W[ij(i,j+1)].rho - w1.rho) : 0.0;
                    double s0_vr  = (j >= 2) ? minmod(w0.vr - W[ij(i,j-2)].vr, w1.vr - w0.vr) : 0.0;
                    double s1_vr  = (j + 1 < Nt) ? minmod(w1.vr - w0.vr, W[ij(i,j+1)].vr - w1.vr) : 0.0;
                    double s0_vt  = (j >= 2) ? minmod(w0.vt - W[ij(i,j-2)].vt, w1.vt - w0.vt) : 0.0;
                    double s1_vt  = (j + 1 < Nt) ? minmod(w1.vt - w0.vt, W[ij(i,j+1)].vt - w1.vt) : 0.0;
                    double s0_vp  = (j >= 2) ? minmod(w0.vp - W[ij(i,j-2)].vp, w1.vp - w0.vp) : 0.0;
                    double s1_vp  = (j + 1 < Nt) ? minmod(w1.vp - w0.vp, W[ij(i,j+1)].vp - w1.vp) : 0.0;
                    double s0_P   = (j >= 2) ? minmod(w0.P - W[ij(i,j-2)].P, w1.P - w0.P) : 0.0;
                    double s1_P   = (j + 1 < Nt) ? minmod(w1.P - w0.P, W[ij(i,j+1)].P - w1.P) : 0.0;
                    Prim wL = {std::max(w0.rho + 0.5*s0_rho, rho_fl), w0.vr + 0.5*s0_vr, w0.vt + 0.5*s0_vt, w0.vp + 0.5*s0_vp, std::max(w0.P + 0.5*s0_P, P_fl)};
                    Prim wR = {std::max(w1.rho - 0.5*s1_rho, rho_fl), w1.vr - 0.5*s1_vr, w1.vt - 0.5*s1_vt, w1.vp - 0.5*s1_vp, std::max(w1.P - 0.5*s1_P, P_fl)};
                    hlle_flux(wL, wR, rs_f, 1, Ft[fid], Pt_f[fid]);
                }
            }
        }

        // Accumulate inner mass accretion
        for (int j = 0; j < Nt; ++j) {
            if (Fr[ij(0, j)].rho < 0.0) M_acc_cum += (-2.0 * Ar[ij(0, j)] * Fr[ij(0, j)].rho) * dt;
        }

        // Conservative update + exact geometric pressure balance + gravity + Ly-alpha + fast photoheating EOS
        #pragma omp parallel for collapse(2) schedule(static)
        for (int i = 0; i < Nr; ++i) {
            for (int j = 0; j < Nt; ++j) {
                int m = ij(i, j);
                double iv = 1.0 / vol[m];
                double ArL = Ar[ij(i, j)], ArR = Ar[ij(i + 1, j)];
                int fidL = i * (Nt + 1) + j, fidR = fidL + 1;
                double AtL = At[fidL], AtR = At[fidR];
                const Cons& frL = Fr[ij(i, j)];
                const Cons& frR = Fr[ij(i + 1, j)];
                const Cons& ftL = Ft[fidL];
                const Cons& ftR = Ft[fidR];

                Cons un = U[m];
                un.rho -= dt * iv * ((ArR * frR.rho - ArL * frL.rho) + (AtR * ftR.rho - AtL * ftL.rho));
                un.mr  -= dt * iv * ((ArR * frR.mr  - ArL * frL.mr)  + (AtR * ftR.mr  - AtL * ftL.mr));
                un.mt  -= dt * iv * ((ArR * frR.mt  - ArL * frL.mt)  + (AtR * ftR.mt  - AtL * ftL.mt));
                un.lp  -= dt * iv * ((ArR * frR.lp  - ArL * frL.lp)  + (AtR * ftR.lp  - AtL * ftL.lp));
                un.E   -= dt * iv * ((ArR * frR.E   - ArL * frL.E)   + (AtR * ftR.E   - AtL * ftL.E));

                // Exact FV pressure-gradient forces (zero spurious force in uniform P!)
                double dPdr = (Pr_f[ij(i + 1, j)] - Pr_f[ij(i, j)]) / dr[i];
                double dPdt = (Pt_f[fidR] - Pt_f[fidL]) / (rc[i] * dt_ang[j]);
                un.mr -= dt * dPdr;
                un.mt -= dt * dPdt;

                // Velocity geometric terms + gravity + Ly-alpha force
                const Prim& w = W[m];
                double cot_t = std::cos(tc[j]) / std::max(std::sin(tc[j]), 1e-4);
                double f_tot_r = w.rho * g_r[i] + fr_lya[m];
                un.mr += dt * (w.rho * (w.vt * w.vt + w.vp * w.vp) / rc[i] + f_tot_r);
                un.mt += dt * (w.rho * (w.vp * w.vp * cot_t - w.vr * w.vt) / rc[i]);
                un.E  += dt * w.vr * f_tot_r;

                // Two-phase isothermal EOS: instantaneously enforces T_eq(x) every step
                // (radiates away shock/compressional heating; see solution.md Sec. 2.2 & 6.3).
                Prim wn = cons_to_prim(un, rs[m], rho_fl, P_fl);
                // Cap velocity magnitude at 1500 km/s (1.5e8 cm/s) to avoid runaway in floor cells
                double vmax = 1.5e8;
                double vm = std::sqrt(wn.vr*wn.vr + wn.vt*wn.vt + wn.vp*wn.vp);
                if (vm > vmax) { double sc = vmax / vm; wn.vr *= sc; wn.vt *= sc; wn.vp *= sc; }
                double x = xHII[m];
                double T_eq = (1.0 - x) * opt.T_neut + x * opt.T_HII;
                double P_eq = (wn.rho / (mu_of_x(x) * M_H)) * K_B * T_eq;
                wn.P = P_eq;
                Unew[m] = prim_to_cons(wn, rs[m]);
                W[m] = wn;
            }
        }
        U.swap(Unew);
        t += dt;
        ++step;
    }

    // Final diagnostics
    update_rad();
    double mdot_in_f = 0.0;
    for (int j = 0; j < Nt; ++j) if (W[ij(0, j)].vr < 0.0) mdot_in_f += -2.0 * Ar[ij(0, j)] * W[ij(0, j)].rho * W[ij(0, j)].vr;
    double R_p = R_ion[0] / (is_spitzer ? PC_CM : AU_CM);
    double R_eq = R_ion[Nt - 1] / (is_spitzer ? PC_CM : AU_CM);
    double dt_wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_wall0).count();
    std::cout << std::setprecision(5)
              << "RHD2D mode=" << opt.mode << " Nr=" << Nr << " Nt=" << Nt
              << " rin=" << opt.r_in_au << " M*=" << opt.M_star
              << " euv=" << opt.euv_on << " lya=" << opt.lya_mode << " leak=" << opt.lya_leak
              << " jet_mdot=" << opt.jet_mdot_msun_yr << " jet_v=" << opt.jet_v_kms
              << " t_kyr=" << t / (1e3 * YR_SEC) << " steps=" << step
              << " R_ion_pole=" << R_p << " R_ion_eq=" << R_eq
              << " max_R_ion_pole=" << max_R_ion_pole << " t_break_kyr=" << t_break_kyr
              << " N_HI_pole=" << N_HI_ray[0] << " MF_pole=" << MF_ray[0]
              << " M_acc_msun=" << M_acc_cum / M_SUN
              << " Mdot_final=" << mdot_in_f / (M_SUN / YR_SEC)
              << " dt_s=" << dt_wall << "\n";

    if (!opt.dump_final.empty()) {
        std::ofstream ofs(opt.dump_final);
        ofs << "r_au,theta_deg,rho,nH,vr_kms,vt_kms,vp_kms,xHII,fr_lya\n";
        for (int i = 0; i < Nr; ++i)
            for (int j = 0; j < Nt; ++j) {
                int m = ij(i, j);
                ofs << std::setprecision(7)
                    << rc[i] / AU_CM << "," << tc[j] * 180.0 / PI << ","
                    << W[m].rho << "," << W[m].rho / rho_per_nH << ","
                    << W[m].vr / 1e5 << "," << W[m].vt / 1e5 << "," << W[m].vp / 1e5 << ","
                    << xHII[m] << "," << fr_lya[m] << "\n";
            }
    }
    return 0;
}
