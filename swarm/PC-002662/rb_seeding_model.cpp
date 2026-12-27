// rb_seeding_model.cpp
// Exact Relativistic Equatorial Guiding-Center + Faraday-Exact Multi-Pulse
// Dipolarization Front + Flow-Braking Detailed-Balance Turbulent mu-Diffusion Model
// for PC-002662 (Radiation-Belt Seeding from Magnetotail Flow Braking).
//
// Physics & Exact Identities:
//   - CODATA 2018 SI units (R_E = 6.3712e6 m, B_E = 3.12e-5 T, m_e c^2 = 510.99895 keV).
//   - Background equatorial field B_z0(r, phi) = B_E (R_E/r)^3 - B_tail(r, phi)
//     calibrated to empirical MMS + THEMIS radial B_z(X) profile.
//   - Faraday-exact multi-pulse impulsive dipolarization front train via exact vector potential:
//       r * dA_phi(r, phi, t) = sum_{k=0}^{N_pulses-1} A0 * g(phi) * F_k(r, t) * W_k(t),
//       dB_z = (1/r) d_r(r dA_phi),   E_{ind,phi} = -(1/r) d_t(r dA_phi),  E_{ind,r} = 0,
//     satisfying d_t(dB_z) + (1/r) d_r(r E_{ind,phi}) == 0 identically to machine precision.
//     Each pulse rises smoothly, propagates Earthward from r_start -> r_brake, and piles up
//     stably during the substorm expansion phase (no artificial fast pullback) so E_ind -> 0
//     smoothly as dr_f/dt -> 0 and dW_up/dt -> 0, leaving an exact static post-dipolarization
//     field in which H(r, phi) = (gamma - 1) m_e c^2 - e Phi_bg is strictly conserved.
//   - Exact relativistic drift (electrons q = -e):
//       dr/dt   = E_phi/B_z + g_pitch * (mu / (gamma * e * r * B_z)) * dB_z/dphi
//       r dphi/dt = -E_r/B_z - g_pitch * (mu / (gamma * e * B_z)) * dB_z/dr
//   - Flow-braking turbulent non-adiabatic mu-diffusion obeying EXACT detailed balance
//     d_t f = d_mu (D_{mu,mu}(mu) d_mu f), D_{mu,mu} = nu_0 * turb_scale * S_wake * R(B,E) * mu^2:
//       d(ln mu) = [1 - (E/E_*)/(1 + E/E_*) * (gamma + 1)/(2*gamma)] * nu_eff * dt + sqrt(2*nu_eff) * dW.
//   - Closed-drift-shell trapping verified explicitly against dayside magnetopause r_MP = 10 R_E
//     using the exact conserved post-pulse Hamiltonian H(r, phi) = (gamma - 1) m_e c^2 - e Phi_bg.
//
// Build: g++ -O3 -march=native -fno-math-errno -fno-trapping-math -std=c++17 -fopenmp \
//            submission/PC-002662/rb_seeding_model.cpp -o ./.tmp/PC-002662/rb_seeding_model
// Run with OMP_NUM_THREADS=2.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

static constexpr double PI     = 3.14159265358979323846;
static constexpr double R_E    = 6.3712e6;               // m
static constexpr double B_E    = 3.12e-5;                // T (31,200 nT)
static constexpr double E_CHG  = 1.602176634e-19;        // C
static constexpr double MASS_E = 9.1093837015e-31;       // kg
static constexpr double C_LIG  = 2.99792458e8;           // m/s
static constexpr double MC2_J  = MASS_E * C_LIG * C_LIG; // J
static constexpr double MC2_KEV = MC2_J / (1e3 * E_CHG); // 510.99895 keV
static constexpr double OMEGA_E = 7.292115e-5;           // rad/s
static constexpr double KEV_J  = 1e3 * E_CHG;            // J per keV
static constexpr double MEV_G_TO_JT = 1e10 * E_CHG;      // 1 MeV/G in J/T

struct ModelParams {
    std::string mode = "run";
    double dt = 0.25;            // s
    double T_max = 600.0;        // s (auto-extended if n_pulses > 1 unless explicitly set)
    int T_max_set = 0;
    int N_p = 80000;
    uint64_t seed = 42;
    // Background stretched-tail depression calibrated to MMS+THEMIS radial B_z(X)
    double tail_amp_nT = 18.0;   // tail current-sheet depression scale at midnight
    double E_conv_mVm = 0.20;    // dawn-to-dusk background convection E (mV/m)
    double r_MP = 10.0;          // dayside magnetopause standoff distance (R_E)
    // Impulsive dipolarization front (DF) / dipolarizing flux bundle (DFB) pulse(s)
    int n_pulses = 1;            // 1 = single BBF; 2-5 = multi-BBF substorm train
    double pulse_dt = 180.0;     // inter-pulse cadence (s)
    double dB_DF_nT = 24.0;      // peak DF B_z enhancement at r_ref = 8.5 R_E (nT)
    double r_start = 13.5;       // R_E
    double r_brake = 5.0;        // R_E (inner flow-braking penetration radius)
    double tau_brake = 85.0;     // s (braking e-folding time => v_0 ~ 637 km/s)
    double w_r = 1.6;            // DFB radial half-width (R_E; total DFB thickness ~ 3.2 R_E)
    double mlt_width = 2.2;      // azimuthal Gaussian sigma in MLT hours (1 hr = pi/12 rad)
    double t_subside = 280.0;    // smooth channel subsidence center time after pulse onset (s)
    double w_subside = 70.0;     // smooth subsidence half-width (s)
    // Braking-region turbulent mu-diffusion calibrated to THEMIS/MMS braking E_perp spectra
    double turb_scale = 1.0;     // 0.0 = purely adiabatic DF; 1.0 = empirical braking turbulence
    double nu0_turb = 0.0050;    // base mu-diffusion rate (s^-1) in braking wake peak
    double r_turb_in = 5.5;      // inner edge of turbulent braking zone (R_E)
    double r_turb_out = 12.5;    // outer edge of turbulent braking zone (R_E)
    double B_res_nT = 45.0;      // magnetic roll-off scale for electron Band III/IV resonance (nT)
    double E_res_keV = 150.0;    // energy roll-off scale E_* (keV)
    // Upstream plasma-sheet electron 3D kappa distribution (exact thermodynamic Te: <E> = 1.5*Te)
    double r_in_inj = 6.5;       // inner radius of nightside plasma-sheet feeder sector (R_E)
    double r_out_inj = 13.5;     // outer radius of feeder sector (R_E)
    double n_ps_cm3 = 0.35;      // cm^-3
    double Te_ps_keV = 1.5;      // thermodynamic Te (keV) -> <E_0> = 1.5 * Te_ps_keV exactly
    double kappa_ps = 5.0;       // kappa spectral index (> 1.5)
    double dz_sheet_RE = 1.5;    // effective equatorial plasma-sheet full thickness (R_E)
    double g_pitch = 1.0;        // 1.0 = equatorial (alpha_eq=90 deg); 0.85 ~ isotropic bounce-avg
    int pure_dipole = 0;         // 1 = pure dipole only (Benchmark 1)
    int n_Lbins = 12;            // radial L bins in [4.0, 7.0]
};

struct Field2D {
    double Bz;      // T
    double dBz_dr;  // T / m
    double dBz_dphi;// T / rad
    double dBz_dt;  // T / s
    double Er;      // V / m
    double Ephi;    // V / m
    double Phi_bg;  // V (corotation + convection potential)
    double S_wake;  // dimensionless [0,1] braking-zone turbulence intensity
};

inline double wrap_dphi(double phi, double phi0) {
    double d = phi - phi0;
    while (d > PI) d -= 2.0 * PI;
    while (d < -PI) d += 2.0 * PI;
    return d;
}

inline void eval_field(double r_RE, double phi, double t, const ModelParams& P, Field2D& F) {
    double r_m = r_RE * R_E;
    double inv_r3 = 1.0 / (r_RE * r_RE * r_RE);
    double B_dip = B_E * inv_r3;
    double dBdip_dr = -3.0 * B_dip / r_m;

    if (P.pure_dipole) {
        F.Bz = B_dip; F.dBz_dr = dBdip_dr; F.dBz_dphi = 0.0; F.dBz_dt = 0.0;
        F.Er = 0.0; F.Ephi = 0.0; F.Phi_bg = 0.0; F.S_wake = 0.0;
        return;
    }

    // 1. Smooth nightside stretched-tail depression calibrated directly to empirical THEMIS+MMS B_z(X):
    //    Midnight B_z0: ~245 nT (5 R_E) -> ~76 nT (6.6 R_E) -> ~24 nT (8.8 R_E) -> ~11 nT (11 R_E) -> ~6 nT (16 R_E)
    double night_w = 0.5 * (1.0 - std::cos(phi)); // 1 at midnight (pi), 0 at noon (0)
    double dnight_dphi = 0.5 * std::sin(phi);
    double st_arg = (r_RE - 6.0) / 1.2;
    double s_tail = 0.5 * (1.0 + std::tanh(st_arg));
    double ch_st = std::cosh(st_arg);
    double ds_tail_dr = (0.5 / (1.2 * R_E)) / (ch_st * ch_st);

    double exp_dep = std::exp(-(r_RE - 6.8) * (r_RE - 6.8) / 18.0);
    double B_dep_r = (44.0e-9) * s_tail * exp_dep;
    double dBdep_dr = (44.0e-9) * exp_dep
                    * (ds_tail_dr - s_tail * (2.0 * (r_RE - 6.8) / (18.0 * R_E)));

    double fl_arg = (r_RE - 11.0) / 2.5;
    double B_fl = 4.5e-9 * 0.5 * (1.0 + std::tanh(fl_arg));
    double ch_fl = std::cosh(fl_arg);
    double dBfl_dr = 4.5e-9 * (0.5 / (2.5 * R_E)) / (ch_fl * ch_fl);

    double Bz0 = B_dip - B_dep_r * night_w + B_fl * night_w;
    double dBz0_dr = dBdip_dr - dBdep_dr * night_w + dBfl_dr * night_w;
    double dBz0_dphi = (-B_dep_r + B_fl) * dnight_dphi;

    // 2. Superposition of N_pulses Faraday-exact dipolarization front pulses
    double sigma_phi = P.mlt_width * (PI / 12.0);
    double dphi = wrap_dphi(phi, PI);
    double g_phi = std::exp(-0.5 * (dphi / sigma_phi) * (dphi / sigma_phi));
    double dg_dphi = -(dphi / (sigma_phi * sigma_phi)) * g_phi;

    double A0 = 2.0 * 8.5 * P.w_r * R_E * R_E * (P.dB_DF_nT * 1e-9);
    double w_m = P.w_r * R_E;

    double dBz_DF = 0.0, ddBz_dr = 0.0, ddBz_dphi = 0.0, ddBz_dt = 0.0, Ephi_ind = 0.0;
    double wake_sum = 0.0;
    double rad_gate = 0.5 * (1.0 + std::tanh((r_RE - P.r_turb_in) / 0.6))
                    * 0.5 * (1.0 - std::tanh((r_RE - P.r_turb_out) / 0.8));

    if (P.dB_DF_nT != 0.0) {
        // Each DFB pulse rises smoothly, propagates Earthward from r_start -> r_brake, and
        // piles up permanently during the substorm expansion phase (no artificial fast pullback),
        // so E_ind -> 0 smoothly as dr_f/dt -> 0 and dW_up/dt -> 0, leaving an exact static post-DF field.
        double pulse_scale = 1.0 / std::sqrt((double)P.n_pulses); // moderate pileup amplitude per pulse in multi-BBF trains
        double A_each = A0 * pulse_scale;
        for (int kp = 0; kp < P.n_pulses; ++kp) {
            double tp = t - kp * P.pulse_dt;
            if (tp < -60.0) continue;

            double tp_pos = std::max(0.0, tp);
            double exp_t = (tp_pos > 1e4) ? 0.0 : std::exp(-tp_pos / P.tau_brake);
            double rf = P.r_brake + (P.r_start - P.r_brake) * exp_t;
            double drf_dt = (tp > 0.0 && tp_pos <= 1e4) ? (-(P.r_start - P.r_brake) * exp_t / P.tau_brake) : 0.0;

            double up_arg = (tp - 20.0) / 10.0;
            double W_t = (up_arg > 20.0) ? 1.0 : 0.5 * (1.0 + std::tanh(up_arg));
            double ch_up = (std::abs(up_arg) > 20.0) ? 1e10 : std::cosh(up_arg);
            double dW_dt = (std::abs(up_arg) > 20.0) ? 0.0 : ((0.5 / 10.0) / (ch_up * ch_up));

            double u = (r_RE - rf) / P.w_r;
            double thu = std::tanh(u);
            double sechu = 1.0 / std::cosh(u);
            double sechu2 = sechu * sechu;
            double F_rad = 0.5 * (1.0 + thu);
            double dF_dr = 0.5 * sechu2 / w_m;
            double d2F_dr2 = -sechu2 * thu / (w_m * w_m);
            double dF_dt = -(drf_dt / P.w_r) * 0.5 * sechu2;
            double d2F_drdt = (drf_dt / P.w_r) * sechu2 * thu / w_m;

            dBz_DF    += (A_each / r_m) * g_phi * dF_dr * W_t;
            ddBz_dr   += (A_each * g_phi * W_t) * (d2F_dr2 / r_m - dF_dr / (r_m * r_m));
            ddBz_dphi += (A_each / r_m) * dg_dphi * dF_dr * W_t;
            ddBz_dt   += (A_each / r_m) * g_phi * (d2F_drdt * W_t + dF_dr * dW_dt);
            Ephi_ind  += -(A_each / r_m) * g_phi * (dF_dt * W_t + F_rad * dW_dt);

            double front_gate = 0.5 * (1.0 + std::tanh((r_RE - (rf - 0.5 * P.w_r)) / 0.6));
            double time_gate = (tp_pos > 1e4) ? 0.0 : (W_t * std::exp(-std::max(0.0, tp - 45.0) / 140.0));
            wake_sum += rad_gate * front_gate * g_phi * time_gate;
        }
    }

    // 3. Steady background corotation + dawn-to-dusk convection electric field
    double E_conv = P.E_conv_mVm * 1e-3;
    double Phi_bg = -OMEGA_E * B_E * R_E * R_E * R_E / r_m - E_conv * r_m * std::sin(phi);
    double Er_bg  = -OMEGA_E * B_E * R_E * R_E * R_E / (r_m * r_m) + E_conv * std::sin(phi);
    double Ephi_bg = E_conv * std::cos(phi);

    F.Bz = std::max(Bz0 + dBz_DF, 2.0e-9);
    F.dBz_dr = dBz0_dr + ddBz_dr;
    F.dBz_dphi = dBz0_dphi + ddBz_dphi;
    F.dBz_dt = ddBz_dt;
    F.Er = Er_bg;
    F.Ephi = Ephi_bg + Ephi_ind;
    F.Phi_bg = Phi_bg;
    F.S_wake = std::min(1.0, wake_sum);
}

// ============================================================================
// BENCHMARK 1: Pure Dipole Exact Relativistic Drift Period & Invariant Conservation
// ============================================================================
void run_bench_dipole() {
    ModelParams P;
    P.pure_dipole = 1; P.turb_scale = 0.0; P.dB_DF_nT = 0.0; P.E_conv_mVm = 0.0;
    std::cout << "{\n  \"benchmark\": \"pure_dipole\",\n  \"cases\": [\n";
    struct Case { double L; double E_keV; double dt; };
    std::vector<Case> cases = {
        {4.5,  30.0, 0.5},
        {5.0, 100.0, 0.5},
        {5.5, 100.0, 0.5},
        {6.5, 300.0, 0.25},
    };
    for (size_t ci = 0; ci < cases.size(); ++ci) {
        auto C = cases[ci];
        double r = C.L, phi = PI;
        double B0 = B_E / (r * r * r);
        double gam0 = 1.0 + C.E_keV / MC2_KEV;
        double mu = (gam0 * gam0 - 1.0) * MC2_J / (2.0 * B0);
        double omega_ana = 3.0 * mu / (gam0 * E_CHG * (r * R_E) * (r * R_E));
        double tau_ana = 2.0 * PI / omega_ana;

        int nsteps = (int)std::round(tau_ana / C.dt);
        double dt = tau_ana / nsteps;
        double max_r_err = 0.0, max_gam_err = 0.0;

        auto rhs = [&](double rq, double phiq, double& dr_RE, double& dphi) {
            Field2D F; eval_field(rq, phiq, 0.0, P, F);
            double gam = std::sqrt(1.0 + 2.0 * mu * F.Bz / MC2_J);
            double rm = rq * R_E;
            double vr = F.Ephi / F.Bz + (mu / (gam * E_CHG * rm * F.Bz)) * F.dBz_dphi;
            double vphi = -F.Er / F.Bz - (mu / (gam * E_CHG * F.Bz)) * F.dBz_dr;
            dr_RE = vr / R_E;
            dphi = vphi / rm;
        };
        for (int st = 0; st < nsteps; ++st) {
            double k1r, k1p, k2r, k2p, k3r, k3p, k4r, k4p;
            rhs(r, phi, k1r, k1p);
            rhs(r + 0.5*dt*k1r, phi + 0.5*dt*k1p, k2r, k2p);
            rhs(r + 0.5*dt*k2r, phi + 0.5*dt*k2p, k3r, k3p);
            rhs(r + dt*k3r, phi + dt*k3p, k4r, k4p);
            r += (dt/6.0)*(k1r + 2*k2r + 2*k3r + k4r);
            phi += (dt/6.0)*(k1p + 2*k2p + 2*k3p + k4p);
            double Bnow = B_E / (r*r*r);
            double gam = std::sqrt(1.0 + 2.0 * mu * Bnow / MC2_J);
            max_r_err = std::max(max_r_err, std::abs(r - C.L) / C.L);
            max_gam_err = std::max(max_gam_err, std::abs(gam - gam0) / (gam0 - 1.0));
        }
        double period_rel_err = std::abs((phi - PI) - 2.0 * PI) / (2.0 * PI);
        std::cout << "    {\"L\": " << C.L << ", \"E_keV\": " << C.E_keV
                  << ", \"mu_MeV_G\": " << std::setprecision(6) << mu / MEV_G_TO_JT
                  << ", \"tau_drift_s\": " << std::setprecision(8) << tau_ana
                  << ", \"period_rel_err\": " << period_rel_err
                  << ", \"max_L_rel_err\": " << max_r_err
                  << ", \"max_E_rel_err\": " << max_gam_err << "}"
                  << (ci + 1 < cases.size() ? "," : "") << "\n";
    }
    std::cout << "  ]\n}\n";
}

// ============================================================================
// BENCHMARK 2: Exact Multi-Pulse Faraday Law & Adiabatic Betatron Work Identity
// ============================================================================
void run_bench_betatron() {
    ModelParams P;
    P.turb_scale = 0.0;
    P.n_pulses = 3;
    std::mt19937_64 rng(777);
    std::uniform_real_distribution<double> Ur(4.5, 14.0), Uphi(0.0, 2.0*PI), Ut(0.0, 800.0);

    double max_faraday = 0.0;
    double h = 1e-4;
    for (int i = 0; i < 300; ++i) {
        double r = Ur(rng), phi = Uphi(rng), t = Ut(rng);
        Field2D fc, frp, frm, fpp, fpm;
        eval_field(r, phi, t, P, fc);
        eval_field(r + h, phi, t, P, frp); eval_field(r - h, phi, t, P, frm);
        eval_field(r, phi + h, t, P, fpp); eval_field(r, phi - h, t, P, fpm);
        double d_rEphi_dr = ((r + h)*R_E*frp.Ephi - (r - h)*R_E*frm.Ephi) / (2.0 * h * R_E);
        double dEr_dphi = (fpp.Er - fpm.Er) / (2.0 * h);
        double curlEz = (d_rEphi_dr - dEr_dphi) / (r * R_E);
        max_faraday = std::max(max_faraday, std::abs(fc.dBz_dt + curlEz));
    }

    double max_betatron_err = 0.0;
    double mean_r0 = 0.0, mean_rf = 0.0, mean_E0 = 0.0, mean_Ef = 0.0;
    double dt = 0.25;
    int nsteps = 2000; // 500 s
    int N_test = 200;
    P.n_pulses = 1;
    for (int i = 0; i < N_test; ++i) {
        double r = 7.0 + 3.5 * (i / (double)N_test);
        double phi = PI + 0.15 * std::sin(i * 1.7);
        double E0_keV = 15.0;
        Field2D f0; eval_field(r, phi, 0.0, P, f0);
        double gam0 = 1.0 + E0_keV / MC2_KEV;
        double mu = (gam0*gam0 - 1.0) * MC2_J / (2.0 * f0.Bz);
        double E_init = (gam0 - 1.0) * MC2_J;
        double W_work = 0.0, t = 0.0;
        mean_r0 += r / N_test; mean_E0 += E0_keV / N_test;

        auto rhs = [&](double rq, double phiq, double tq, double& dr_RE, double& dphi, double& dW) {
            Field2D F; eval_field(rq, phiq, tq, P, F);
            double gam = std::sqrt(1.0 + 2.0 * mu * F.Bz / MC2_J);
            double rm = rq * R_E;
            double vr = F.Ephi / F.Bz + (mu / (gam * E_CHG * rm * F.Bz)) * F.dBz_dphi;
            double vphi = -F.Er / F.Bz - (mu / (gam * E_CHG * F.Bz)) * F.dBz_dr;
            dr_RE = vr / R_E;
            dphi = vphi / rm;
            dW = (mu / gam) * F.dBz_dt - E_CHG * (F.Er * vr + F.Ephi * vphi);
        };
        for (int st = 0; st < nsteps; ++st) {
            double k1r, k1p, k1w, k2r, k2p, k2w, k3r, k3p, k3w, k4r, k4p, k4w;
            rhs(r, phi, t, k1r, k1p, k1w);
            rhs(r+0.5*dt*k1r, phi+0.5*dt*k1p, t+0.5*dt, k2r, k2p, k2w);
            rhs(r+0.5*dt*k2r, phi+0.5*dt*k2p, t+0.5*dt, k3r, k3p, k3w);
            rhs(r+dt*k3r, phi+dt*k3p, t+dt, k4r, k4p, k4w);
            r += (dt/6.0)*(k1r + 2*k2r + 2*k3r + k4r);
            phi += (dt/6.0)*(k1p + 2*k2p + 2*k3p + k4p);
            W_work += (dt/6.0)*(k1w + 2*k2w + 2*k3w + k4w);
            t += dt;
            if (r < 2.2 || r > 18.0) break;
        }
        Field2D ff; eval_field(r, phi, t, P, ff);
        double gamf = std::sqrt(1.0 + 2.0 * mu * ff.Bz / MC2_J);
        double E_fin = (gamf - 1.0) * MC2_J;
        max_betatron_err = std::max(max_betatron_err, std::abs((E_fin - E_init) - W_work) / std::max(E_fin, E_init));
        mean_rf += r / N_test; mean_Ef += (gamf - 1.0) * MC2_KEV / N_test;
    }

    std::cout << "{\n  \"benchmark\": \"faraday_and_adiabatic_betatron\",\n"
              << "  \"max_faraday_err_T_s\": " << std::setprecision(10) << max_faraday << ",\n"
              << "  \"max_betatron_energy_identity_rel_err\": " << max_betatron_err << ",\n"
              << "  \"sample_mean_r0_RE\": " << mean_r0 << ", \"sample_mean_rf_RE\": " << mean_rf << ",\n"
              << "  \"sample_mean_E0_keV\": " << mean_E0 << ", \"sample_mean_Ef_keV\": " << mean_Ef << "\n}\n";
}

// ============================================================================
// BENCHMARK 3: Exact Fokker-Planck Power-Law Amplification & Detailed Balance
// ============================================================================
void run_bench_fp_mu() {
    // Part A: Constant nu -> exact analytical power-law amplification f(mu,tau)/f(mu,0) = exp(nu*tau*q*(q-1))
    //         for f_0(mu) ~ mu^{-q} on [mu_min, mu_max] -> evaluate well inside interior [20, 80].
    double nu = 0.005, tau = 40.0; // nu*tau = 0.20, sigma^2 = 0.40
    double q = 3.0;                // exact amp = exp(0.2 * 3 * 2) = exp(1.2) = 3.320117
    double amp_exact = std::exp(nu * tau * q * (q - 1.0));
    int Np = 400000;
    double dt = 0.25;
    int nsteps = (int)std::round(tau / dt);
    double sqrt_dt = std::sqrt(dt);
    double cnt0 = 0.0, cntf = 0.0;
    double mu_min = 1.0;

    #pragma omp parallel reduction(+:cnt0,cntf)
    {
        #pragma omp for schedule(static)
        for (int i = 0; i < Np; ++i) {
            std::mt19937_64 rng(99991ULL + (uint64_t)i * 1442695040888963407ULL);
            std::uniform_real_distribution<double> U01(0.0, 1.0);
            std::normal_distribution<double> N01(0.0, 1.0);
            // Sample exact Pareto f(mu) = (q-1) * mu_min^(q-1) * mu^{-q}
            double mu = mu_min * std::pow(1.0 - U01(rng), -1.0 / (q - 1.0));
            if (mu >= 15.0 && mu < 60.0) cnt0 += 1.0;
            for (int st = 0; st < nsteps; ++st) {
                mu *= std::exp(nu * dt + std::sqrt(2.0 * nu) * N01(rng) * sqrt_dt);
            }
            if (mu >= 15.0 && mu < 60.0) cntf += 1.0;
        }
    }
    double amp_mc = cntf / std::max(cnt0, 1.0);

    // Part B: Detailed-balance check with energy-dependent R_res(E) = 1/(1 + E/E_star)
    //         Start uniform f(mu) = const on [10, 400] MeV/G in B = 20 nT -> interior [80, 220] MeV/G must stay flat!
    double B0 = 20.0e-9, E_star = 150.0;
    double db_c0 = 0.0, db_cf = 0.0;
    int Np_db = 200000;
    int nsteps_db = 160; // 40 s
    #pragma omp parallel reduction(+:db_c0,db_cf)
    {
        #pragma omp for schedule(static)
        for (int i = 0; i < Np_db; ++i) {
            std::mt19937_64 rng(77773ULL + (uint64_t)i * 6364136223846793005ULL);
            std::uniform_real_distribution<double> U(10.0, 400.0);
            std::normal_distribution<double> N01(0.0, 1.0);
            double mu_mg = U(rng);
            if (mu_mg >= 100.0 && mu_mg < 200.0) db_c0 += 1.0;
            double mu = mu_mg * MEV_G_TO_JT;
            for (int st = 0; st < nsteps_db; ++st) {
                double gam = std::sqrt(1.0 + 2.0 * mu * B0 / MC2_J);
                double E_keV = (gam - 1.0) * MC2_KEV;
                double R = 1.0 / (1.0 + E_keV / E_star);
                double nu_eff = nu * R;
                double dlnR_dlnmu = -((E_keV / E_star) / (1.0 + E_keV / E_star)) * ((gam + 1.0) / (2.0 * gam));
                double drift_ln = (1.0 + dlnR_dlnmu) * nu_eff * dt;
                double mu_n = mu * std::exp(drift_ln + std::sqrt(2.0 * nu_eff) * N01(rng) * sqrt_dt);
                // Reflecting boundaries at [10, 400] MeV/G
                double m_lo = 10.0 * MEV_G_TO_JT, m_hi = 400.0 * MEV_G_TO_JT;
                if (mu_n < m_lo) mu_n = m_lo + (m_lo - mu_n);
                if (mu_n > m_hi) mu_n = m_hi - (mu_n - m_hi);
                mu = std::clamp(mu_n, m_lo, m_hi);
            }
            double muf_mg = mu / MEV_G_TO_JT;
            if (muf_mg >= 100.0 && muf_mg < 200.0) db_cf += 1.0;
        }
    }
    double db_ratio = db_cf / std::max(db_c0, 1.0);

    std::cout << "{\n  \"benchmark\": \"fp_mu_diffusion_and_detailed_balance\",\n"
              << std::setprecision(8)
              << "  \"powerlaw_q\": " << q << ", \"nu_tau\": " << nu * tau << ",\n"
              << "  \"amp_exact\": " << amp_exact << ", \"amp_mc\": " << amp_mc
              << ", \"amp_rel_err\": " << std::abs(amp_mc - amp_exact) / amp_exact << ",\n"
              << "  \"detailed_balance_interior_ratio\": " << db_ratio
              << ", \"detailed_balance_abs_err\": " << std::abs(db_ratio - 1.0) << "\n}\n";
}

// Exact closed-drift-shell check on the EXACT asymptotic static post-dipolarization field (t -> inf, E_ind == 0)
inline bool is_closed_trapped(double r_RE, double phi, double mu, const ModelParams& P_post, double& L_noon) {
    if (r_RE >= P_post.r_MP || r_RE <= 2.0) { L_noon = r_RE; return false; }
    Field2D Fst; eval_field(r_RE, phi, 1e6, P_post, Fst);
    double gam = std::sqrt(1.0 + 2.0 * mu * Fst.Bz / MC2_J);
    double H_now = (gam - 1.0) * MC2_J - E_CHG * Fst.Phi_bg;

    auto H_at_noon = [&](double rn) -> double {
        Field2D Fn; eval_field(rn, 0.0, 1e6, P_post, Fn);
        double gn = std::sqrt(1.0 + 2.0 * mu * Fn.Bz / MC2_J);
        return (gn - 1.0) * MC2_J - E_CHG * Fn.Phi_bg;
    };
    double H_in = H_at_noon(2.0);
    double H_mp = H_at_noon(P_post.r_MP);
    if (H_now <= H_mp) { L_noon = P_post.r_MP + 1.0; return false; }
    if (H_now >= H_in) { L_noon = 2.0; return true; }
    double lo = 2.0, hi = P_post.r_MP;
    for (int it = 0; it < 32; ++it) {
        double mid = 0.5 * (lo + hi);
        if (H_at_noon(mid) > H_now) lo = mid; else hi = mid;
    }
    L_noon = 0.5 * (lo + hi);
    return (L_noon < P_post.r_MP);
}

// Exact 3D kappa sampling with exact thermodynamic temperature Te (<E> = 1.5 * Te):
// E = (kappa - 1.5) * Te * (G1 / G2), G1 ~ Gamma(1.5), G2 ~ Gamma(kappa - 0.5).
inline double sample_kappa_keV(std::mt19937_64& rng, double Te_keV, double kappa) {
    std::gamma_distribution<double> g1(1.5, 1.0);
    std::gamma_distribution<double> g2(kappa - 0.5, 1.0);
    double x = g1(rng) / std::max(g2(rng), 1e-12);
    return (kappa - 1.5) * Te_keV * x;
}

void run_production(ModelParams P) {
    // Ensure T_max allows the last pulse to brake completely (E_ind -> 0, exact static post-DF field)
    double T_needed = (P.n_pulses - 1) * P.pulse_dt + 5.0 * P.tau_brake + 180.0;
    if (!P.T_max_set) P.T_max = std::max(P.T_max, T_needed);

    // Measure peak inductive electric field |E_phi,ind| and max dB_z of the pulse for physical auditing
    double peak_Ephi_mVm = 0.0, peak_dBz_nT = 0.0;
    ModelParams P_bg = P; P_bg.dB_DF_nT = 0.0;
    for (double tq = 0.0; tq <= std::min(P.T_max, 250.0); tq += 2.0) {
        for (double rq = 5.0; rq <= 13.0; rq += 0.25) {
            Field2D f1, f0;
            eval_field(rq, PI, tq, P, f1);
            eval_field(rq, PI, 0.0, P_bg, f0);
            peak_Ephi_mVm = std::max(peak_Ephi_mVm, std::abs(f1.Ephi - f0.Ephi) * 1e3);
            peak_dBz_nT = std::max(peak_dBz_nT, (f1.Bz - f0.Bz) * 1e9);
        }
    }

    double r_in_inj = P.r_in_inj, r_out_inj = P.r_out_inj;
    double sigma_phi = P.mlt_width * (PI / 12.0);
    double dphi_half = std::min(PI * 0.5, 2.0 * sigma_phi);
    double V_feeder = 0.5 * (r_out_inj*r_out_inj - r_in_inj*r_in_inj) * (2.0 * dphi_half) * P.dz_sheet_RE * R_E * R_E * R_E;
    double N_phys_total = (P.n_ps_cm3 * 1e6) * V_feeder;
    double w_macro = N_phys_total / (double)P.N_p;

    std::vector<double> L_edges;
    for (int k = 0; k <= P.n_Lbins; ++k) L_edges.push_back(4.0 + 3.5 * k / (double)P.n_Lbins); // [4.0, 7.5]
    L_edges.push_back(10.0);
    int nb = (int)L_edges.size() - 1;

    const double mu_bins_lo[5] = { 30.0,  75.0, 150.0, 300.0, 600.0};
    const double mu_bins_hi[5] = { 75.0, 150.0, 300.0, 600.0, 1200.0};

    int nsteps = std::max(1, (int)std::round(P.T_max / P.dt));
    double dt = P.T_max / nsteps;
    double sqrt_dt = std::sqrt(dt);

    int nthreads = omp_get_max_threads();
    std::vector<std::vector<double>> thr_L_cnt(nthreads, std::vector<double>(nb, 0.0));
    std::vector<std::vector<double>> thr_L_seed_cnt(nthreads, std::vector<double>(nb, 0.0));
    std::vector<std::vector<double>> thr_L_E_J(nthreads, std::vector<double>(nb, 0.0));
    std::vector<std::vector<double>> thr_L_seed_E_J(nthreads, std::vector<double>(nb, 0.0));
    std::vector<std::vector<double>> thr_mu_45_65(nthreads, std::vector<double>(5, 0.0));
    std::vector<std::vector<double>> thr_mu_45_75(nthreads, std::vector<double>(5, 0.0));
    std::vector<std::vector<double>> thr_mu_init(nthreads, std::vector<double>(5, 0.0));

    double tot_trap_orb = 0, tot_seed_orb = 0, tot_seed_E_J = 0;
    double tot_seed_init_cnt = 0, tot_seed_init_E_J = 0;
    double sum_E0_keV = 0, sum_Ef_keV = 0, sum_dmu_turb_keV = 0, sum_betatron_keV = 0, sum_lnmu2 = 0;
    double tot_trap_45_65 = 0, tot_seed_45_65 = 0, tot_seed100_45_65 = 0, tot_seed_E_45_65_J = 0;
    double tot_trap_45_75 = 0, tot_seed_45_75 = 0, tot_seed_E_45_75_J = 0;

    #pragma omp parallel reduction(+:tot_trap_orb,tot_seed_orb,tot_seed_E_J,tot_seed_init_cnt,tot_seed_init_E_J,sum_E0_keV,sum_Ef_keV,sum_dmu_turb_keV,sum_betatron_keV,sum_lnmu2,tot_trap_45_65,tot_seed_45_65,tot_seed100_45_65,tot_seed_E_45_65_J,tot_trap_45_75,tot_seed_45_75,tot_seed_E_45_75_J)
    {
        int tid = omp_get_thread_num();
        #pragma omp for schedule(dynamic, 256)
        for (int i = 0; i < P.N_p; ++i) {
            std::mt19937_64 rng(P.seed * 6364136223846793005ULL + (uint64_t)i * 1442695040888963407ULL + 1ULL);
            std::uniform_real_distribution<double> U01(0.0, 1.0);
            std::normal_distribution<double> N01(0.0, 1.0);

            double r = std::sqrt(r_in_inj*r_in_inj + U01(rng) * (r_out_inj*r_out_inj - r_in_inj*r_in_inj));
            double phi = PI + (2.0 * U01(rng) - 1.0) * dphi_half;
            double E0_keV = sample_kappa_keV(rng, P.Te_ps_keV, P.kappa_ps);
            if (E0_keV < 0.05) E0_keV = 0.05;
            if (E0_keV > 1000.0) E0_keV = 1000.0;

            Field2D f_cur; eval_field(r, phi, 0.0, P, f_cur);
            double gam0 = 1.0 + E0_keV / MC2_KEV;
            double mu0 = (gam0 * gam0 - 1.0) * MC2_J / (2.0 * f_cur.Bz);
            double mu = mu0;
            double mu0_MeVG = mu0 / MEV_G_TO_JT;
            for (int mb = 0; mb < 5; ++mb) {
                if (mu0_MeVG >= mu_bins_lo[mb] && mu0_MeVG < mu_bins_hi[mb]) thr_mu_init[tid][mb] += 1.0;
            }
            if (E0_keV >= 30.0 && E0_keV <= 300.0) {
                tot_seed_init_cnt += 1.0;
                tot_seed_init_E_J += E0_keV * KEV_J * w_macro;
            }

            double t = 0.0;
            double W_turb_J = 0.0, W_beta_J = 0.0;
            bool lost = false;

            for (int st = 0; st < nsteps; ++st) {
                // Step 1: Cached RK2 midpoint relativistic guiding-center drift step
                double gam1 = std::sqrt(1.0 + 2.0 * mu * f_cur.Bz / MC2_J);
                double rm1 = r * R_E;
                double k1r = (f_cur.Ephi / f_cur.Bz + P.g_pitch * (mu / (gam1 * E_CHG * rm1 * f_cur.Bz)) * f_cur.dBz_dphi) / R_E;
                double k1p = (-f_cur.Er / f_cur.Bz - P.g_pitch * (mu / (gam1 * E_CHG * f_cur.Bz)) * f_cur.dBz_dr) / rm1;

                double r_mid = std::clamp(r + 0.5 * dt * k1r, 2.0, 20.0);
                double phi_mid = phi + 0.5 * dt * k1p;
                Field2D f_mid; eval_field(r_mid, phi_mid, t + 0.5 * dt, P, f_mid);
                double gam2 = std::sqrt(1.0 + 2.0 * mu * f_mid.Bz / MC2_J);
                double rm2 = r_mid * R_E;
                double k2r = (f_mid.Ephi / f_mid.Bz + P.g_pitch * (mu / (gam2 * E_CHG * rm2 * f_mid.Bz)) * f_mid.dBz_dphi) / R_E;
                double k2p = (-f_mid.Er / f_mid.Bz - P.g_pitch * (mu / (gam2 * E_CHG * f_mid.Bz)) * f_mid.dBz_dr) / rm2;

                double r_new = r + dt * k2r;
                double phi_new = phi + dt * k2p;
                double t_new = t + dt;

                if (r_new < 2.2 || r_new > 18.0) { lost = true; break; }

                Field2D f_new; eval_field(r_new, phi_new, t_new, P, f_new);
                double gam_after_drift = std::sqrt(1.0 + 2.0 * mu * f_new.Bz / MC2_J);
                W_beta_J += (gam_after_drift - gam1) * MC2_J;

                // Step 2: Detailed-balance braking-region turbulent non-adiabatic mu-diffusion
                if (P.turb_scale > 0.0 && f_new.S_wake > 1e-4) {
                    double E_now_keV = (gam_after_drift - 1.0) * MC2_KEV;
                    double B_ratio = f_new.Bz / (P.B_res_nT * 1e-9);
                    double E_ratio = E_now_keV / P.E_res_keV;
                    double R_res = 1.0 / ((1.0 + B_ratio * B_ratio) * (1.0 + E_ratio));
                    double nu_eff = P.nu0_turb * P.turb_scale * f_new.S_wake * R_res;
                    if (nu_eff > 1e-10) {
                        double dW = N01(rng) * sqrt_dt;
                        // Exact detailed-balance Ito drift on ln(mu) (Theorem 2!)
                        double dlnR_dlnmu = -(E_ratio / (1.0 + E_ratio)) * ((gam_after_drift + 1.0) / (2.0 * gam_after_drift));
                        double drift_ln = (1.0 + dlnR_dlnmu) * nu_eff * dt;
                        double mu_next = mu * std::exp(drift_ln + std::sqrt(2.0 * nu_eff) * dW);
                        double gam_cap = 1.0 + 2000.0 / MC2_KEV;
                        double mu_cap = (gam_cap * gam_cap - 1.0) * MC2_J / (2.0 * f_new.Bz);
                        mu_next = std::min(mu_next, mu_cap);
                        double gam_after_turb = std::sqrt(1.0 + 2.0 * mu_next * f_new.Bz / MC2_J);
                        W_turb_J += (gam_after_turb - gam_after_drift) * MC2_J;
                        mu = mu_next;
                    }
                }

                r = r_new; phi = phi_new; t = t_new; f_cur = f_new;
            }

            if (lost) continue;
            double gamf = std::sqrt(1.0 + 2.0 * mu * f_cur.Bz / MC2_J);
            double Ef_keV = (gamf - 1.0) * MC2_KEV;
            double Ef_J = Ef_keV * KEV_J;

            sum_E0_keV += E0_keV;
            sum_Ef_keV += Ef_keV;
            sum_dmu_turb_keV += W_turb_J / KEV_J;
            sum_betatron_keV += W_beta_J / KEV_J;
            double lnr = std::log(std::max(mu, 1e-30) / std::max(mu0, 1e-30));
            sum_lnmu2 += lnr * lnr;

            double L_noon = 0.0;
            bool trapped = is_closed_trapped(r, phi, mu, P, L_noon);
            if (trapped) {
                tot_trap_orb += 1.0;
                bool is_seed = (Ef_keV >= 30.0 && Ef_keV <= 300.0);
                bool is_seed100 = (Ef_keV >= 100.0 && Ef_keV <= 300.0);
                if (is_seed) {
                    tot_seed_orb += 1.0;
                    tot_seed_E_J += Ef_J * w_macro;
                }
                double muf_MeVG = mu / MEV_G_TO_JT;
                if (L_noon >= 4.5 && L_noon <= 6.5) {
                    tot_trap_45_65 += 1.0;
                    if (is_seed) {
                        tot_seed_45_65 += 1.0;
                        tot_seed_E_45_65_J += Ef_J * w_macro;
                    }
                    if (is_seed100) tot_seed100_45_65 += 1.0;
                    for (int mb = 0; mb < 5; ++mb) {
                        if (muf_MeVG >= mu_bins_lo[mb] && muf_MeVG < mu_bins_hi[mb]) thr_mu_45_65[tid][mb] += 1.0;
                    }
                }
                if (L_noon >= 4.5 && L_noon <= 7.5) {
                    tot_trap_45_75 += 1.0;
                    if (is_seed) {
                        tot_seed_45_75 += 1.0;
                        tot_seed_E_45_75_J += Ef_J * w_macro;
                    }
                    for (int mb = 0; mb < 5; ++mb) {
                        if (muf_MeVG >= mu_bins_lo[mb] && muf_MeVG < mu_bins_hi[mb]) thr_mu_45_75[tid][mb] += 1.0;
                    }
                }
                for (int b = 0; b < nb; ++b) {
                    if (L_noon >= L_edges[b] && L_noon < L_edges[b + 1]) {
                        thr_L_cnt[tid][b] += 1.0;
                        thr_L_E_J[tid][b] += Ef_J * w_macro;
                        if (is_seed) {
                            thr_L_seed_cnt[tid][b] += 1.0;
                            thr_L_seed_E_J[tid][b] += Ef_J * w_macro;
                        }
                        break;
                    }
                }
            }
        }
    }

    std::vector<double> L_cnt(nb, 0), L_scnt(nb, 0), L_EJ(nb, 0), L_sEJ(nb, 0);
    std::vector<double> mu_45_65(5, 0), mu_45_75(5, 0), mu_init(5, 0);
    for (int t = 0; t < nthreads; ++t) {
        for (int b = 0; b < nb; ++b) {
            L_cnt[b] += thr_L_cnt[t][b]; L_scnt[b] += thr_L_seed_cnt[t][b];
            L_EJ[b] += thr_L_E_J[t][b]; L_sEJ[b] += thr_L_seed_E_J[t][b];
        }
        for (int mb = 0; mb < 5; ++mb) {
            mu_45_65[mb] += thr_mu_45_65[t][mb];
            mu_45_75[mb] += thr_mu_45_75[t][mb];
            mu_init[mb] += thr_mu_init[t][mb];
        }
    }

    double invNp = 1.0 / (double)P.N_p;
    std::cout << "{\n  \"params\": {\"dt\": " << P.dt << ", \"T_max\": " << P.T_max << ", \"N_p\": " << P.N_p
              << ", \"n_Lbins\": " << P.n_Lbins << ", \"seed\": " << P.seed
              << ", \"n_pulses\": " << P.n_pulses << ", \"dB_DF_nT\": " << P.dB_DF_nT
              << ", \"r_brake\": " << P.r_brake << ", \"w_r\": " << P.w_r
              << ", \"mlt_width\": " << P.mlt_width << ", \"turb_scale\": " << P.turb_scale
              << ", \"nu0_turb\": " << P.nu0_turb << ", \"Te_ps_keV\": " << P.Te_ps_keV
              << ", \"kappa_ps\": " << P.kappa_ps << ", \"n_ps_cm3\": " << P.n_ps_cm3
              << ", \"g_pitch\": " << P.g_pitch << "},\n";
    std::cout << std::setprecision(7);
    std::cout << "  \"summary\": {\n"
              << "    \"peak_Ephi_ind_mVm\": " << peak_Ephi_mVm << ",\n"
              << "    \"peak_dBz_DF_nT\": " << peak_dBz_nT << ",\n"
              << "    \"V_feeder_m3\": " << V_feeder << ",\n"
              << "    \"N_phys_feeder\": " << N_phys_total << ",\n"
              << "    \"mean_E0_keV\": " << sum_E0_keV * invNp << ",\n"
              << "    \"mean_Ef_keV\": " << sum_Ef_keV * invNp << ",\n"
              << "    \"mean_W_betatron_keV\": " << sum_betatron_keV * invNp << ",\n"
              << "    \"mean_W_turb_keV\": " << sum_dmu_turb_keV * invNp << ",\n"
              << "    \"rms_lnmu\": " << std::sqrt(sum_lnmu2 * invNp) << ",\n"
              << "    \"init_seed_30_300_frac\": " << tot_seed_init_cnt * invNp << ",\n"
              << "    \"init_seed_30_300_E_TJ\": " << tot_seed_init_E_J * 1e-12 << ",\n"
              << "    \"trapped_all_frac\": " << tot_trap_orb * invNp << ",\n"
              << "    \"trapped_seed_30_300_frac\": " << tot_seed_orb * invNp << ",\n"
              << "    \"trapped_seed_30_300_E_TJ\": " << tot_seed_E_J * 1e-12 << ",\n"
              << "    \"trapped_L4p5_6p5_frac\": " << tot_trap_45_65 * invNp << ",\n"
              << "    \"trapped_L4p5_6p5_seed_frac\": " << tot_seed_45_65 * invNp << ",\n"
              << "    \"trapped_L4p5_6p5_seed100_frac\": " << tot_seed100_45_65 * invNp << ",\n"
              << "    \"trapped_L4p5_6p5_seed_E_TJ\": " << tot_seed_E_45_65_J * 1e-12 << ",\n"
              << "    \"trapped_L4p5_6p5_seed_power_GW\": " << (tot_seed_E_45_65_J / P.T_max) * 1e-9 << ",\n"
              << "    \"trapped_L4p5_7p5_frac\": " << tot_trap_45_75 * invNp << ",\n"
              << "    \"trapped_L4p5_7p5_seed_frac\": " << tot_seed_45_75 * invNp << ",\n"
              << "    \"trapped_L4p5_7p5_seed_E_TJ\": " << tot_seed_E_45_75_J * 1e-12 << "\n"
              << "  },\n";
    std::cout << "  \"mu_channels\": [\n";
    for (int mb = 0; mb < 5; ++mb) {
        std::cout << "    {\"mu_lo_MeVG\": " << mu_bins_lo[mb] << ", \"mu_hi_MeVG\": " << mu_bins_hi[mb]
                  << ", \"init_frac\": " << mu_init[mb] * invNp
                  << ", \"trapped_L4p5_6p5_frac\": " << mu_45_65[mb] * invNp
                  << ", \"trapped_L4p5_7p5_frac\": " << mu_45_75[mb] * invNp << "}"
                  << (mb < 4 ? "," : "") << "\n";
    }
    std::cout << "  ],\n  \"L_profile\": [\n";
    for (int b = 0; b < nb; ++b) {
        std::cout << "    {\"L_lo\": " << L_edges[b] << ", \"L_hi\": " << L_edges[b+1]
                  << ", \"trapped_frac\": " << L_cnt[b] * invNp
                  << ", \"seed_frac\": " << L_scnt[b] * invNp
                  << ", \"E_all_TJ\": " << L_EJ[b] * 1e-12
                  << ", \"E_seed_TJ\": " << L_sEJ[b] * 1e-12
                  << ", \"mean_E_trapped_keV\": " << (L_cnt[b] > 0 ? (L_EJ[b] / (L_cnt[b] * w_macro * KEV_J)) : 0.0) << "}"
                  << (b + 1 < nb ? "," : "") << "\n";
    }
    std::cout << "  ]\n}\n";
}

int main(int argc, char** argv) {
    ModelParams P;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto nd = [&]() { return (i + 1 < argc) ? std::atof(argv[++i]) : 0.0; };
        auto ni = [&]() { return (i + 1 < argc) ? std::atoi(argv[++i]) : 0; };
        if (a == "--mode" && i + 1 < argc) P.mode = argv[++i];
        else if (a == "--dt") P.dt = nd();
        else if (a == "--T_max") { P.T_max = nd(); P.T_max_set = 1; }
        else if (a == "--N_p") P.N_p = ni();
        else if (a == "--n_Lbins") P.n_Lbins = ni();
        else if (a == "--seed") P.seed = (uint64_t)std::strtoull(argv[++i], nullptr, 10);
        else if (a == "--n_pulses") P.n_pulses = ni();
        else if (a == "--pulse_dt") P.pulse_dt = nd();
        else if (a == "--dB_DF_nT") P.dB_DF_nT = nd();
        else if (a == "--r_brake") P.r_brake = nd();
        else if (a == "--w_r") P.w_r = nd();
        else if (a == "--mlt_width") P.mlt_width = nd();
        else if (a == "--turb_scale") P.turb_scale = nd();
        else if (a == "--nu0_turb") P.nu0_turb = nd();
        else if (a == "--Te_ps_keV") P.Te_ps_keV = nd();
        else if (a == "--kappa_ps") P.kappa_ps = nd();
        else if (a == "--n_ps_cm3") P.n_ps_cm3 = nd();
        else if (a == "--g_pitch") P.g_pitch = nd();
        else if (a == "--E_conv_mVm") P.E_conv_mVm = nd();
    }
    if (P.mode == "bench_dipole") run_bench_dipole();
    else if (P.mode == "bench_betatron") run_bench_betatron();
    else if (P.mode == "bench_fp_mu") run_bench_fp_mu();
    else run_production(P);
    return 0;
}
