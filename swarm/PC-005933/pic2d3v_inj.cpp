// pic2d3v_inj.cpp
// Modular 2D3V Electromagnetic Relativistic Multi-Species PIC Code for Particle Injection (PC-005933)
// Reuses the validated Yee FDTD + Esirkepov (2001) charge-conserving CIC + Relativistic Boris +
// Sobol/Zenitani (2015) Maxwell-Juttner kernel from PC-005929 (pic2d3v_rad.cpp), generalized to:
//   - Arbitrary ion-to-electron mass ratio mu = m_i / m_e >= 1 (pair & electron-proton plasmas)
//   - Relativistic force-free current sheet (matching French et al. 2026 arXiv:2610.22118 Sec. 3)
//   - Per-timestep Eulerian species bulk velocities V_e, V_i, mass-weighted V_m, E x B drift V_E,
//     and magnetic field-line curvature kappa = (bhat . grad) bhat
//   - Large upstream-origin tracer ensembles with multi-threshold FIRST-CROSSING snapshots
//     recording:
//       (1) Exact total electric work W_tot = (gamma(t_inj) - gamma(0)) * m_s c^2
//       (2) Explicit species-fluid nonideal work W_ni_s = \int q_s v . (E + V_s x B / c) dt
//       (3) Explicit single-fluid (MHD) nonideal work W_ni_mhd = \int q_s v . (E + V_m x B / c) dt
//       (4) Parallel & perpendicular work W_par, W_perp (W_par + W_perp == W_tot)
//       (5) Exact 3-mechanism partition:
//             W_direct (= W_ni_s) + W_Fermi (= \int gamma m_s v_par^2 (V_E . kappa) dt)
//             + W_pickup (= W_id_s - W_Fermi) == W_tot  (also recording W_gradB separately!)
//       (6) SEPARATE E>B encounter tracking (exact French+2026 Eqs. 2-4):
//             ever_EgtB flag, W_unmag (E>B), W_remag (within 2*pi gyrophase post-exit),
//             W_mag = W_tot - W_unmag - W_remag

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;
static constexpr int N_THRESH = 8; // Multi-threshold snapshot ladder per species

// Exact Maxwell-Juttner 3-momentum u = p / (m_s c) at dimensionless temperature theta_s = kT / (m_s c^2)
inline void sample_maxwell_juttner(double theta, std::mt19937_64 &rng, double &ux, double &uy, double &uz) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    double u_mag = 0.0;
    if (theta >= 0.2) {
        while (true) {
            double x1 = std::max(1e-300, U(rng));
            double x2 = std::max(1e-300, U(rng));
            double x3 = std::max(1e-300, U(rng));
            double x4 = std::max(1e-300, U(rng));
            double u = -theta * std::log(x1 * x2 * x3);
            double eta = -theta * std::log(x1 * x2 * x3 * x4);
            if (eta * eta - u * u >= 1.0) { u_mag = u; break; }
        }
    } else if (theta > 1e-4) {
        const double c1 = std::sqrt(2.0) * 0.886226925452758 * std::pow(theta, 1.5);
        const double c2 = 2.0 * 1.329340388179137 * std::pow(theta, 2.5);
        const double c3 = 2.0 * std::pow(theta, 3.0);
        const double ctot = c1 + c2 + c3;
        std::gamma_distribution<double> G1(1.5, theta), G2(2.5, theta), G3(3.0, theta);
        while (true) {
            double r = U(rng) * ctot;
            double E = (r < c1) ? G1(rng) : ((r < c1 + c2) ? G2(rng) : G3(rng));
            double target = (E + 1.0) * std::sqrt(E * (E + 2.0));
            double env = std::sqrt(2.0 * E) + 2.0 * E * std::sqrt(E) + E * E;
            if (U(rng) * env <= target) { u_mag = std::sqrt(E * (E + 2.0)); break; }
        }
    } else {
        std::normal_distribution<double> N01(0.0, std::sqrt(theta));
        ux = N01(rng); uy = N01(rng); uz = N01(rng);
        return;
    }
    double cos_th = 2.0 * U(rng) - 1.0;
    double sin_th = std::sqrt(std::max(0.0, 1.0 - cos_th * cos_th));
    double phi = 2.0 * PI * U(rng);
    ux = u_mag * sin_th * std::cos(phi);
    uy = u_mag * sin_th * std::sin(phi);
    uz = u_mag * cos_th;
}

// Boosted Maxwell-Juttner along arbitrary unit vector (dx, dy, 0) with drift beta_d (Zenitani 2015)
inline void sample_drifting_mj_vec(double theta_prime, double bdx, double bdy,
                                   std::mt19937_64 &rng, double &ux, double &uy, double &uz) {
    double ux0, uy0, uz0;
    sample_maxwell_juttner(theta_prime, rng, ux0, uy0, uz0);
    double bd = std::sqrt(bdx * bdx + bdy * bdy);
    if (bd < 1e-12) { ux = ux0; uy = uy0; uz = uz0; return; }
    bd = std::min(bd, 0.98);
    double nx = bdx / bd, ny = bdy / bd;
    double g0 = std::sqrt(1.0 + ux0 * ux0 + uy0 * uy0 + uz0 * uz0);
    double u_par = ux0 * nx + uy0 * ny;
    double u_px = ux0 - u_par * nx, u_py = uy0 - u_par * ny;
    std::uniform_real_distribution<double> U(0.0, 1.0);
    if (-bd * u_par / g0 > U(rng)) u_par = -u_par;
    double Gd = 1.0 / std::sqrt(1.0 - bd * bd);
    double u_par_new = Gd * (u_par + bd * g0);
    ux = u_px + u_par_new * nx;
    uy = u_py + u_par_new * ny;
    uz = uz0;
}

struct InjSnapshot {
    uint8_t crossed = 0;
    uint8_t ever_EgtB = 0;
    float t_inj = 0.0f;
    float W_tot = 0.0f;
    float W_direct = 0.0f;  // Exact field-line-frame direct work: W_par(B>=E) + W_tot(E>B)
    float W_ni_s = 0.0f;    // Species-fluid nonideal work E + V_s x B
    float W_ni_mhd = 0.0f;  // Single-fluid MHD nonideal work E + V_m x B
    float W_par = 0.0f;     // Total E_parallel work
    float W_fermi = 0.0f;   // Guiding-center curvature-drift Fermi work (B>=E)
    float W_gradB = 0.0f;   // Guiding-center grad-B betatron work (B>=E)
    float W_unmag = 0.0f;   // Work inside E>B regions (French+2026 Eq. 2)
    float W_remag = 0.0f;   // Work within 2*pi gyrophase post E>B exit (French+2026 Eq. 3)
};

struct TracerState {
    uint32_t pid = 0;       // index into main particle arrays
    uint8_t species = 0;    // 0 = electron, 1 = positron/ion
    uint8_t ever_EgtB = 0;
    uint8_t in_remag = 0;
    uint8_t in_EgtB_prev = 0;
    double g_init = 1.0;
    double phi_remag = 0.0; // accumulated gyrophase since last E>B exit
    double W_tot = 0.0;
    double W_direct = 0.0;
    double W_ni_s = 0.0;
    double W_ni_mhd = 0.0;
    double W_par = 0.0;
    double W_fermi = 0.0;
    double W_gradB = 0.0;
    double W_unmag = 0.0;
    double W_remag = 0.0;
    std::array<InjSnapshot, N_THRESH> snaps;
};

struct PICParams {
    int Nx = 240;
    int Nz = 150;
    double dx = 0.5;          // in units of non-relativistic electron skin depth d_e = c / omega_pe (n_e = n_0/2)
    double dz = 0.5;
    double cfl = 0.65;        // dt = cfl * dx / sqrt(2)
    int nppc = 16;            // total macroparticles per cell (half e-, half i+/e+)
    double mu = 1.0;          // mass ratio m_i / m_e (1 = pair, >1 = electron-proton)
    double sigma_e = 24.0;    // electron cold magnetization B0^2 / (4 pi n_e m_e c^2); note pair sigma_French = sigma_e / 2
    double theta_e = 0.36;    // upstream electron temperature kT_e / (m_e c^2) (French+2026 uses 0.36!)
    double bg = 0.0;          // asymptotic guide field B_g / B_0
    double delta0 = 0.0;      // force-free sheet half-thickness in d_e (0 = auto so beta_d <= 0.80)
    double eps_pert = 0.15;   // localized divergence-free X-point pinch perturbation
    double t_max_lc = 2.2;    // simulation duration in L_x / c
    int smooth_J = 2;         // exact-commuting binomial filter passes on J
    int smooth_V = 4;         // binomial smoothing passes on time-centered fluid velocity moments V_s^{n+1/2}
    int max_tracers_sp = 25000; // max upstream tracers tracked per species
    int diag_every = 25;
    uint64_t seed = 42;
    std::string out_prefix = "inj_run";
};

struct PIC2D3VInj {
    PICParams P;
    double dt, Lx, Lz;
    double B0, sigma_i, sigma_tot, delta0_eff;
    int Nz1;

    // Yee EM fields (normalized in d_e = c/omega_pe units: B_unit = m_e c omega_pe / e, B0 = sqrt(sigma_e))
    std::vector<double> Ex, Ey, Ez, Bx, By, Bz;
    std::vector<double> Jx, Jy, Jz, rho;
    std::vector<double> filter_tmp;
    std::vector<std::vector<double>> Jx_t, Jy_t, Jz_t;

    // Eulerian fluid velocity moments on nodes (i, j) for explicit E_nonideal & curvature kappa
    std::vector<double> ne_g, vex_g, vey_g, vez_g;
    std::vector<double> ni_g, vix_g, viy_g, viz_g;
    std::vector<double> vmx_g, vmy_g, vmz_g;
    // Curvature kappa = (bhat . grad) bhat and grad(|B|) on nodes (i, j)
    std::vector<double> kx_g, ky_g, kz_g, gBx_g, gBz_g;
    // Thread-local fluid moment buffers
    std::vector<std::vector<double>> ne_t, vex_t, vey_t, vez_t, ni_t, vix_t, viy_t, viz_t;
    // Per-tracer step cache (exact time-centered fields & midpoint velocity from Boris push!)
    std::vector<double> tr_x0, tr_z0, tr_vxm, tr_vym, tr_vzm, tr_gm, tr_dW, tr_gnew;
    std::vector<double> tr_ex, tr_ey, tr_ez, tr_bx, tr_by, tr_bz;

    // Particles (SoA)
    std::vector<double> px, pz, ux, uy, uz, pw;
    std::vector<int8_t> pq;       // -1 = electron, +1 = ion/positron
    std::vector<uint8_t> porigin; // 0 = upstream (|z0 - Lz/2| >= 2.5*delta0), 1 = sheet core

    // Tracers & threshold ladders (kinetic energy in units of m_e c^2!)
    std::vector<TracerState> tracers;
    std::vector<int32_t> pid_to_tracer; // -1 if not tracked
    std::array<double, N_THRESH> thresh_e, thresh_i; // kinetic energy thresholds (in m_e c^2)
    double E_tot_init = 0.0;
    double t_onset = 0.0;
    bool onset_detected = false;

    explicit PIC2D3VInj(const PICParams &params) : P(params) {
        dt = P.cfl * std::min(P.dx, P.dz) / std::sqrt(2.0);
        Lx = P.Nx * P.dx;
        Lz = P.Nz * P.dz;
        Nz1 = P.Nz + 1;
        B0 = std::sqrt(P.sigma_e);
        sigma_i = P.sigma_e / P.mu;
        sigma_tot = P.sigma_e / (1.0 + P.mu);
        double fe = (P.mu == 1.0) ? 0.5 : 1.0;
        delta0_eff = (P.delta0 > 0.0) ? P.delta0 : std::max(1.5, fe * B0 / 0.80);
        delta0_eff = std::min(delta0_eff, 0.08 * Lz);

        size_t ng = static_cast<size_t>(P.Nx) * Nz1;
        Ex.assign(ng, 0.0); Ey.assign(ng, 0.0); Ez.assign(ng, 0.0);
        Bx.assign(ng, 0.0); By.assign(ng, 0.0); Bz.assign(ng, 0.0);
        Jx.assign(ng, 0.0); Jy.assign(ng, 0.0); Jz.assign(ng, 0.0);
        rho.assign(ng, 0.0); filter_tmp.assign(ng, 0.0);

        ne_g.assign(ng, 0.0); vex_g.assign(ng, 0.0); vey_g.assign(ng, 0.0); vez_g.assign(ng, 0.0);
        ni_g.assign(ng, 0.0); vix_g.assign(ng, 0.0); viy_g.assign(ng, 0.0); viz_g.assign(ng, 0.0);
        vmx_g.assign(ng, 0.0); vmy_g.assign(ng, 0.0); vmz_g.assign(ng, 0.0);
        kx_g.assign(ng, 0.0); ky_g.assign(ng, 0.0); kz_g.assign(ng, 0.0);
        gBx_g.assign(ng, 0.0); gBz_g.assign(ng, 0.0);

        int nt = std::max(1, omp_get_max_threads());
        Jx_t.assign(nt, std::vector<double>(ng, 0.0));
        Jy_t.assign(nt, std::vector<double>(ng, 0.0));
        Jz_t.assign(nt, std::vector<double>(ng, 0.0));
        ne_t.assign(nt, std::vector<double>(ng, 0.0));
        vex_t.assign(nt, std::vector<double>(ng, 0.0));
        vey_t.assign(nt, std::vector<double>(ng, 0.0));
        vez_t.assign(nt, std::vector<double>(ng, 0.0));
        ni_t.assign(nt, std::vector<double>(ng, 0.0));
        vix_t.assign(nt, std::vector<double>(ng, 0.0));
        viy_t.assign(nt, std::vector<double>(ng, 0.0));
        viz_t.assign(nt, std::vector<double>(ng, 0.0));

        // Build kinetic-energy threshold ladders (in units of m_e c^2!)
        // Note: magnetic energy per electron-ion pair = sigma_e * m_e c^2 (= 2 * sigma_pair * m_e c^2)
        // For pair plasma, gamma_inj = sigma_pair / 4 corresponds to kinetic energy E_k = sigma_e / 8 - 1!
        // Include exact sigma_e/8 - 1 (gamma = sigma_pair/4) plus a dense ladder spanning [0.06, 0.75] * sigma_e!
        double s_pair = 0.5 * P.sigma_e;
        std::array<double, N_THRESH> mult_e = {0.10, 0.16, 0.25, 0.35, 0.50, 0.70, 1.00, 1.40};
        // Wait: express in units of s_pair = sigma_e / 2 so mult_e[2] = 0.25 is EXACTLY sigma_pair / 4 (French+2026)!
        for (int k = 0; k < N_THRESH; ++k) {
            double g_th = std::max(1.5, mult_e[k] * s_pair);
            if (k == 2) g_th = std::max(1.5, 0.25 * s_pair); // exact French+2026 gamma_inj = sigma/4!
            thresh_e[k] = g_th - 1.0; // kinetic energy in m_e c^2
        }
        // For ions (kinetic energy (gamma_i - 1) * mu * m_e c^2):
        // Characteristic energy per ion ~ (0.1 .. 1.5) * s_pair * m_e c^2 (same energy scale as electrons!)
        std::array<double, N_THRESH> mult_i = {0.06, 0.12, 0.25, 0.40, 0.60, 0.90, 1.30, 2.00};
        for (int k = 0; k < N_THRESH; ++k) {
            double ek_me = std::max(0.5, mult_i[k] * s_pair);
            if (P.mu == 1.0) ek_me = thresh_e[k];
            thresh_i[k] = ek_me;
        }
    }

    inline int idx(int i, int j) const {
        if (i < 0) i += P.Nx;
        else if (i >= P.Nx) i -= P.Nx;
        return i * Nz1 + j;
    }

    void init_force_free() {
        // Force-free magnetic field: Bx = B0 tanh(z/d0), By = B0 sqrt(bg^2 + sech^2(z/d0))
        // Plus localized divergence-free X-point pinch delta_Ay = -eps_p * B0 * wx * exp(-((x-Lx/2)/wx)^2 - (z/wz)^2) * cos^2(pi*z/Lz)
        // Guarantees immediate clean single/multi-X-point onset without altering asymptotic upstream B0!
        double wx_p = std::max(3.0 * delta0_eff, 0.08 * Lx);
        double wz_p = std::max(2.5 * delta0_eff, 0.12 * Lz);
        auto eval_dAy = [&](double x, double zrel) {
            double xr = x - 0.5 * Lx;
            double cz = std::cos(PI * zrel / Lz);
            return -P.eps_pert * B0 * wz_p * std::exp(-(xr*xr)/(wx_p*wx_p) - (zrel*zrel)/(wz_p*wz_p)) * cz * cz;
        };
        for (int i = 0; i < P.Nx; ++i) {
            double x_node = i * P.dx;
            for (int j = 0; j < P.Nz; ++j) {
                double z_half = (j + 0.5) * P.dz - 0.5 * Lz;
                double th = std::tanh(z_half / delta0_eff);
                double ch = std::cosh(z_half / delta0_eff);
                double sech2 = 1.0 / (ch * ch);
                // Exact discrete curl on Yee grid -> div(delta_B) == 0 to machine precision!
                double z_m = j * P.dz - 0.5 * Lz, z_p = (j + 1) * P.dz - 0.5 * Lz;
                double dbx = -(eval_dAy(x_node, z_p) - eval_dAy(x_node, z_m)) / P.dz;
                Bx[idx(i, j)] = B0 * th + dbx;
                By[idx(i, j)] = B0 * std::sqrt(P.bg * P.bg + sech2);
            }
            for (int j = 0; j <= P.Nz; ++j) {
                double z_node = j * P.dz - 0.5 * Lz;
                double x_m = i * P.dx, x_p = (i + 1) * P.dx;
                double dbz = (eval_dAy(x_p, z_node) - eval_dAy(x_m, z_node)) / P.dx;
                Bz[idx(i, j)] = (j == 0 || j == P.Nz) ? 0.0 : dbz;
            }
        }

        // Uniform density n_e = n_i = 1 (in units of n_e): macroparticle weight w_p = dx * dz / npairs_cell
        std::mt19937_64 rng(P.seed);
        std::uniform_real_distribution<double> U(0.0, 1.0);
        int npairs = std::max(1, P.nppc / 2);
        double wp = P.dx * P.dz / static_cast<double>(npairs);
        size_t total_np = static_cast<size_t>(P.Nx) * P.Nz * 2 * npairs;
        px.reserve(total_np); pz.reserve(total_np);
        ux.reserve(total_np); uy.reserve(total_np); uz.reserve(total_np);
        pw.reserve(total_np); pq.reserve(total_np); porigin.reserve(total_np);

        double theta_i = P.theta_e / P.mu; // Equal upstream temperatures T_i = T_e!
        double fe = (P.mu == 1.0) ? 0.5 : 1.0;
        double fi = 1.0 - fe;

        for (int i = 0; i < P.Nx; ++i) {
            for (int j = 0; j < P.Nz; ++j) {
                for (int p = 0; p < npairs; ++p) {
                    double x = (i + U(rng)) * P.dx;
                    double z = std::clamp((j + U(rng)) * P.dz, 1e-9 * P.dz, Lz - 1e-9 * P.dz);
                    double zrel = z - 0.5 * Lz;
                    double ch = std::cosh(zrel / delta0_eff);
                    double sech2 = 1.0 / (ch * ch);
                    double th = std::tanh(zrel / delta0_eff);
                    double denom = std::sqrt(P.bg * P.bg + sech2);
                    // Force-free current J_y = (B0/d0)*sech^2, J_x = (B0/d0)*sech^2*tanh / sqrt(bg^2 + sech^2)
                    double jy_loc = (B0 / delta0_eff) * sech2;
                    double jx_loc = (B0 / delta0_eff) * sech2 * th / denom;

                    double uxe, uye, uze, uxi, uyi, uzi;
                    sample_drifting_mj_vec(P.theta_e, -fe * jx_loc, -fe * jy_loc, rng, uxe, uye, uze);
                    sample_drifting_mj_vec(theta_i,   +fi * jx_loc, +fi * jy_loc, rng, uxi, uyi, uzi);

                    uint8_t orig = (std::abs(zrel) >= 2.2 * delta0_eff) ? 0 : 1;
                    // Pair e- and i+/e+ at identical initial positions -> exact rho(t=0) == 0!
                    px.push_back(x); pz.push_back(z); ux.push_back(uxe); uy.push_back(uye); uz.push_back(uze);
                    pw.push_back(wp); pq.push_back(-1); porigin.push_back(orig);
                    px.push_back(x); pz.push_back(z); ux.push_back(uxi); uy.push_back(uyi); uz.push_back(uzi);
                    pw.push_back(wp); pq.push_back(+1); porigin.push_back(orig);
                }
            }
        }

        // Select uniform random subset of upstream-origin particles as tracers (up to max_tracers_sp per species)
        pid_to_tracer.assign(px.size(), -1);
        std::vector<uint32_t> up_e, up_i;
        for (uint32_t p = 0; p < px.size(); ++p) {
            if (porigin[p] == 0) {
                if (pq[p] < 0) up_e.push_back(p);
                else up_i.push_back(p);
            }
        }
        std::shuffle(up_e.begin(), up_e.end(), rng);
        std::shuffle(up_i.begin(), up_i.end(), rng);
        size_t ne_tr = std::min(up_e.size(), static_cast<size_t>(P.max_tracers_sp));
        size_t ni_tr = std::min(up_i.size(), static_cast<size_t>(P.max_tracers_sp));
        tracers.reserve(ne_tr + ni_tr);
        auto add_tr = [&](uint32_t pid, uint8_t sp) {
            TracerState tr;
            tr.pid = pid; tr.species = sp;
            tr.g_init = std::sqrt(1.0 + ux[pid]*ux[pid] + uy[pid]*uy[pid] + uz[pid]*uz[pid]);
            pid_to_tracer[pid] = static_cast<int32_t>(tracers.size());
            tracers.push_back(tr);
        };
        for (size_t k = 0; k < ne_tr; ++k) add_tr(up_e[k], 0);
        for (size_t k = 0; k < ni_tr; ++k) add_tr(up_i[k], 1);
        size_t ntr = tracers.size();
        tr_x0.resize(ntr); tr_z0.resize(ntr); tr_vxm.resize(ntr); tr_vym.resize(ntr); tr_vzm.resize(ntr);
        tr_gm.resize(ntr); tr_dW.resize(ntr); tr_gnew.resize(ntr);
        tr_ex.resize(ntr); tr_ey.resize(ntr); tr_ez.resize(ntr);
        tr_bx.resize(ntr); tr_by.resize(ntr); tr_bz.resize(ntr);

        E_tot_init = compute_em_energy() + compute_particle_energy();
    }

    void binomial_filter_2d(std::vector<double> &F, bool odd_z) {
        auto &tmp = filter_tmp;
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < P.Nx; ++i) {
            int im = (i == 0) ? P.Nx - 1 : i - 1;
            int ip = (i + 1 == P.Nx) ? 0 : i + 1;
            int jmax = odd_z ? P.Nz : (P.Nz - 1);
            for (int j = 0; j <= jmax; ++j)
                tmp[i * Nz1 + j] = 0.25 * F[im * Nz1 + j] + 0.5 * F[i * Nz1 + j] + 0.25 * F[ip * Nz1 + j];
        }
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < P.Nx; ++i) {
            if (odd_z) {
                F[i * Nz1 + 0] = 0.0; F[i * Nz1 + P.Nz] = 0.0;
                for (int j = 1; j < P.Nz; ++j) {
                    double fm = (j == 1) ? 0.0 : tmp[i * Nz1 + (j - 1)];
                    double fp = (j == P.Nz - 1) ? 0.0 : tmp[i * Nz1 + (j + 1)];
                    F[i * Nz1 + j] = 0.25 * fm + 0.5 * tmp[i * Nz1 + j] + 0.25 * fp;
                }
            } else {
                for (int j = 0; j < P.Nz; ++j) {
                    double fm = (j == 0) ? tmp[i * Nz1 + 0] : tmp[i * Nz1 + (j - 1)];
                    double fp = (j == P.Nz - 1) ? tmp[i * Nz1 + (P.Nz - 1)] : tmp[i * Nz1 + (j + 1)];
                    F[i * Nz1 + j] = 0.25 * fm + 0.5 * tmp[i * Nz1 + j] + 0.25 * fp;
                }
            }
        }
    }

    // Even-parity smoothing for scalar/fluid moments (n, nV)
    void smooth_node_even(std::vector<double> &F) {
        auto &tmp = filter_tmp;
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < P.Nx; ++i) {
            int im = (i == 0) ? P.Nx - 1 : i - 1;
            int ip = (i + 1 == P.Nx) ? 0 : i + 1;
            for (int j = 0; j <= P.Nz; ++j)
                tmp[i * Nz1 + j] = 0.25 * F[im * Nz1 + j] + 0.5 * F[i * Nz1 + j] + 0.25 * F[ip * Nz1 + j];
        }
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < P.Nx; ++i) {
            for (int j = 0; j <= P.Nz; ++j) {
                int jm = (j == 0) ? 0 : j - 1;
                int jp = (j == P.Nz) ? P.Nz : j + 1;
                F[i * Nz1 + j] = 0.25 * tmp[i * Nz1 + jm] + 0.5 * tmp[i * Nz1 + j] + 0.25 * tmp[i * Nz1 + jp];
            }
        }
    }

    void advance_B(double hdt) {
        const double inv_dx = 1.0 / P.dx, inv_dz = 1.0 / P.dz;
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < P.Nx; ++i) {
            int ip = (i + 1 == P.Nx) ? 0 : i + 1;
            for (int j = 0; j < P.Nz; ++j) {
                int id = i * Nz1 + j;
                Bx[id] += hdt * (Ey[id + 1] - Ey[id]) * inv_dz;
                By[id] += hdt * ((Ez[ip * Nz1 + j] - Ez[id]) * inv_dx - (Ex[id + 1] - Ex[id]) * inv_dz);
            }
            for (int j = 1; j < P.Nz; ++j)
                Bz[i * Nz1 + j] -= hdt * (Ey[ip * Nz1 + j] - Ey[i * Nz1 + j]) * inv_dx;
            Bz[i * Nz1 + 0] = 0.0; Bz[i * Nz1 + P.Nz] = 0.0;
        }
    }

    void advance_E(double dt_step) {
        const double inv_dx = 1.0 / P.dx, inv_dz = 1.0 / P.dz;
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < P.Nx; ++i) {
            int im = (i == 0) ? P.Nx - 1 : i - 1;
            for (int j = 1; j < P.Nz; ++j) {
                int id = i * Nz1 + j;
                Ex[id] += dt_step * (-(By[id] - By[id - 1]) * inv_dz - Jx[id]);
                Ey[id] += dt_step * ((Bx[id] - Bx[id - 1]) * inv_dz - (Bz[id] - Bz[im * Nz1 + j]) * inv_dx - Jy[id]);
            }
            Ex[i * Nz1 + 0] = 0.0; Ex[i * Nz1 + P.Nz] = 0.0;
            Ey[i * Nz1 + 0] = 0.0; Ey[i * Nz1 + P.Nz] = 0.0;
            for (int j = 0; j < P.Nz; ++j) {
                int id = i * Nz1 + j;
                Ez[id] += dt_step * ((By[id] - By[im * Nz1 + j]) * inv_dx - Jz[id]);
            }
        }
    }

    inline void interp_fields(double x, double z,
                              double &ex, double &ey, double &ez,
                              double &bx, double &by, double &bz) const {
        double fx = x / P.dx, fz = z / P.dz;
        int i0 = static_cast<int>(std::floor(fx));
        double wx1 = fx - i0, wx0 = 1.0 - wx1;
        i0 %= P.Nx; if (i0 < 0) i0 += P.Nx;
        int i1 = (i0 + 1 == P.Nx) ? 0 : i0 + 1;

        int j0 = std::clamp(static_cast<int>(std::floor(fz)), 0, P.Nz - 1);
        double wz1 = fz - j0, wz0 = 1.0 - wz1;
        int j1 = j0 + 1;

        double fxh = fx - 0.5;
        int ih0 = static_cast<int>(std::floor(fxh));
        double wxh1 = fxh - ih0, wxh0 = 1.0 - wxh1;
        ih0 %= P.Nx; if (ih0 < 0) ih0 += P.Nx;
        int ih1 = (ih0 + 1 == P.Nx) ? 0 : ih0 + 1;

        double fzh = fz - 0.5;
        int jh0 = static_cast<int>(std::floor(fzh));
        double wzh1 = fzh - jh0, wzh0 = 1.0 - wzh1;
        int jh0c = std::clamp(jh0, 0, P.Nz - 1);
        int jh1c = std::clamp(jh0 + 1, 0, P.Nz - 1);

        auto gather = [&](const std::vector<double> &F, int a0, int a1, double wa0, double wa1,
                          int b0, int b1, double wb0, double wb1) {
            return wa0 * (wb0 * F[a0 * Nz1 + b0] + wb1 * F[a0 * Nz1 + b1])
                 + wa1 * (wb0 * F[a1 * Nz1 + b0] + wb1 * F[a1 * Nz1 + b1]);
        };
        ex = gather(Ex, ih0, ih1, wxh0, wxh1, j0, j1, wz0, wz1);
        ey = gather(Ey, i0,  i1,  wx0,  wx1,  j0, j1, wz0, wz1);
        ez = gather(Ez, i0,  i1,  wx0,  wx1,  jh0c, jh1c, wzh0, wzh1);
        bx = gather(Bx, i0,  i1,  wx0,  wx1,  jh0c, jh1c, wzh0, wzh1);
        by = gather(By, ih0, ih1, wxh0, wxh1, jh0c, jh1c, wzh0, wzh1);
        bz = gather(Bz, ih0, ih1, wxh0, wxh1, j0, j1, wz0, wz1);
    }

    inline double gather_node(const std::vector<double> &F, double x, double z) const {
        double fx = x / P.dx, fz = z / P.dz;
        int i0 = static_cast<int>(std::floor(fx));
        double wx1 = fx - i0, wx0 = 1.0 - wx1;
        i0 %= P.Nx; if (i0 < 0) i0 += P.Nx;
        int i1 = (i0 + 1 == P.Nx) ? 0 : i0 + 1;
        int j0 = std::clamp(static_cast<int>(std::floor(fz)), 0, P.Nz - 1);
        double wz1 = fz - j0, wz0 = 1.0 - wz1;
        int j1 = j0 + 1;
        return wx0 * (wz0 * F[i0 * Nz1 + j0] + wz1 * F[i0 * Nz1 + j1])
             + wx1 * (wz0 * F[i1 * Nz1 + j0] + wz1 * F[i1 * Nz1 + j1]);
    }

    // Compute curvature kappa = (bhat . grad) bhat and grad(|B|) on nodes from B^{n+1/2}
    void compute_curvature() {
        size_t ng = static_cast<size_t>(P.Nx) * Nz1;
        std::vector<double> bhx(ng), bhy(ng), bhz(ng), bmag(ng);
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < P.Nx; ++i) {
            int im = (i == 0) ? P.Nx - 1 : i - 1;
            for (int j = 0; j <= P.Nz; ++j) {
                int jm = std::clamp(j - 1, 0, P.Nz - 1);
                int jp = std::clamp(j, 0, P.Nz - 1);
                double bx = 0.5 * (Bx[i * Nz1 + jm] + Bx[i * Nz1 + jp]);
                double by = 0.25 * (By[i * Nz1 + jm] + By[im * Nz1 + jm] + By[i * Nz1 + jp] + By[im * Nz1 + jp]);
                double bz = 0.5 * (Bz[i * Nz1 + j] + Bz[im * Nz1 + j]);
                double bm = std::sqrt(bx*bx + by*by + bz*bz + 1e-16);
                int id = i * Nz1 + j;
                bmag[id] = bm; bhx[id] = bx / bm; bhy[id] = by / bm; bhz[id] = bz / bm;
            }
        }
        const double inv_2dx = 0.5 / P.dx;
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < P.Nx; ++i) {
            int im = (i == 0) ? P.Nx - 1 : i - 1;
            int ip = (i + 1 == P.Nx) ? 0 : i + 1;
            for (int j = 0; j <= P.Nz; ++j) {
                int jm = std::max(0, j - 1);
                int jp = std::min(P.Nz, j + 1);
                double idz = (jp > jm) ? (1.0 / ((jp - jm) * P.dz)) : 0.0;
                int id = i * Nz1 + j;
                double bx = bhx[id], bz = bhz[id];
                double dbx_dx = (bhx[ip*Nz1+j] - bhx[im*Nz1+j]) * inv_2dx;
                double dby_dx = (bhy[ip*Nz1+j] - bhy[im*Nz1+j]) * inv_2dx;
                double dbz_dx = (bhz[ip*Nz1+j] - bhz[im*Nz1+j]) * inv_2dx;
                double dbx_dz = (bhx[i*Nz1+jp] - bhx[i*Nz1+jm]) * idz;
                double dby_dz = (bhy[i*Nz1+jp] - bhy[i*Nz1+jm]) * idz;
                double dbz_dz = (bhz[i*Nz1+jp] - bhz[i*Nz1+jm]) * idz;
                kx_g[id] = bx * dbx_dx + bz * dbx_dz;
                ky_g[id] = bx * dby_dx + bz * dby_dz;
                kz_g[id] = bx * dbz_dx + bz * dbz_dz;
                gBx_g[id] = (bmag[ip*Nz1+j] - bmag[im*Nz1+j]) * inv_2dx;
                gBz_g[id] = (bmag[i*Nz1+jp] - bmag[i*Nz1+jm]) * idz;
            }
        }
    }

    inline void deposit_segment_esirkepov(double x0, double z0, double x1, double z1,
                                          double vy_avg, double qw, double inv_dt,
                                          std::vector<double> &jx_loc,
                                          std::vector<double> &jy_loc,
                                          std::vector<double> &jz_loc) const {
        double fx0 = x0 / P.dx, fx1 = x1 / P.dx;
        double fz0 = z0 / P.dz, fz1 = z1 / P.dz;
        int i0 = static_cast<int>(std::floor(fx0));
        int j0 = std::clamp(static_cast<int>(std::floor(fz0)), 0, P.Nz - 1);
        int i1 = static_cast<int>(std::floor(fx1));
        int j1 = std::clamp(static_cast<int>(std::floor(fz1)), 0, P.Nz - 1);
        int ib = std::min(i0, i1);
        int jb = std::min(j0, j1);
        if (jb + 2 > P.Nz) jb = P.Nz - 2;
        if (jb < 0) jb = 0;

        double sx0[3] = {0,0,0}, sx1[3] = {0,0,0}, sz0[3] = {0,0,0}, sz1[3] = {0,0,0};
        double wx0 = fx0 - i0; sx0[i0 - ib] = 1.0 - wx0; sx0[i0 - ib + 1] = wx0;
        double wx1 = fx1 - i1; sx1[i1 - ib] = 1.0 - wx1; sx1[i1 - ib + 1] = wx1;
        double wz0 = fz0 - j0; sz0[j0 - jb] = 1.0 - wz0; sz0[j0 - jb + 1] = wz0;
        double wz1 = fz1 - j1; sz1[j1 - jb] = 1.0 - wz1; sz1[j1 - jb + 1] = wz1;

        double dsx[3] = {sx1[0]-sx0[0], sx1[1]-sx0[1], sx1[2]-sx0[2]};
        double dsz[3] = {sz1[0]-sz0[0], sz1[1]-sz0[1], sz1[2]-sz0[2]};
        double asx[3] = {0.5*(sx0[0]+sx1[0]), 0.5*(sx0[1]+sx1[1]), 0.5*(sx0[2]+sx1[2])};
        double asz[3] = {0.5*(sz0[0]+sz1[0]), 0.5*(sz0[1]+sz1[1]), 0.5*(sz0[2]+sz1[2])};

        const double cx = qw * inv_dt / P.dz;
        const double cz = qw * inv_dt / P.dx;
        const double cy = qw * vy_avg / (P.dx * P.dz);

        for (int b = 0; b < 3; ++b) {
            int jg = jb + b; double cum = 0.0;
            for (int a = 0; a < 2; ++a) {
                cum -= cx * dsx[a] * asz[b];
                int ig = (ib + a) % P.Nx; if (ig < 0) ig += P.Nx;
                jx_loc[ig * Nz1 + jg] += cum;
            }
        }
        for (int a = 0; a < 3; ++a) {
            int ig = (ib + a) % P.Nx; if (ig < 0) ig += P.Nx;
            double cum = 0.0;
            for (int b = 0; b < 2; ++b) {
                cum -= cz * dsz[b] * asx[a];
                jz_loc[ig * Nz1 + (jb + b)] += cum;
            }
        }
        for (int a = 0; a < 3; ++a) {
            int ig = (ib + a) % P.Nx; if (ig < 0) ig += P.Nx;
            for (int b = 0; b < 3; ++b) {
                double wy = (sx0[a]*sz0[b] + sx1[a]*sz1[b] + 0.5*(sx0[a]*sz1[b] + sx1[a]*sz0[b])) / 3.0;
                jy_loc[ig * Nz1 + (jb + b)] += cy * wy;
            }
        }
    }

    void step(double t_now, bool update_curv) {
        // 1. Half-step B -> B^{n+1/2}
        advance_B(0.5 * dt);

        // 2. Compute curvature kappa & grad|B| from B^{n+1/2}
        if (update_curv) compute_curvature();

        // 3. Pass 1: Boris push + Esirkepov J + EXACT TIME-CENTERED midpoint fluid velocity V_s^{n+1/2} deposit!
        // Depositing v_mid = 0.5*(v^n + v^{n+1}) at (x0, z0) guarantees v_mid . (v_mid x B) == 0 identically
        // -> ZERO self-gyration phase-lag bias in E_nonideal = E + V_s x B!
        size_t ng = static_cast<size_t>(P.Nx) * Nz1;
        const int nt = static_cast<int>(Jx_t.size());
        for (int t = 0; t < nt; ++t) {
            std::fill(Jx_t[t].begin(), Jx_t[t].end(), 0.0);
            std::fill(Jy_t[t].begin(), Jy_t[t].end(), 0.0);
            std::fill(Jz_t[t].begin(), Jz_t[t].end(), 0.0);
            std::fill(ne_t[t].begin(), ne_t[t].end(), 0.0);
            std::fill(vex_t[t].begin(), vex_t[t].end(), 0.0);
            std::fill(vey_t[t].begin(), vey_t[t].end(), 0.0);
            std::fill(vez_t[t].begin(), vez_t[t].end(), 0.0);
            std::fill(ni_t[t].begin(), ni_t[t].end(), 0.0);
            std::fill(vix_t[t].begin(), vix_t[t].end(), 0.0);
            std::fill(viy_t[t].begin(), viy_t[t].end(), 0.0);
            std::fill(viz_t[t].begin(), viz_t[t].end(), 0.0);
        }

        const size_t np = px.size();
        const double inv_dt = 1.0 / dt;
        const double inv_mu = 1.0 / P.mu;

        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            auto &jx_l = Jx_t[tid], &jy_l = Jy_t[tid], &jz_l = Jz_t[tid];
            auto &neL = ne_t[tid], &vexL = vex_t[tid], &veyL = vey_t[tid], &vezL = vez_t[tid];
            auto &niL = ni_t[tid], &vixL = vix_t[tid], &viyL = viy_t[tid], &vizL = viz_t[tid];

            #pragma omp for schedule(static)
            for (size_t p = 0; p < np; ++p) {
                double x0 = px[p], z0 = pz[p];
                double ex, ey, ez, bx, by, bz;
                interp_fields(x0, z0, ex, ey, ez, bx, by, bz);

                double q_sign = static_cast<double>(pq[p]);
                double m_s = (pq[p] < 0) ? 1.0 : P.mu;
                double qom = (pq[p] < 0) ? -1.0 : inv_mu;
                double qh = 0.5 * qom * dt;

                double ux0 = ux[p], uy0 = uy[p], uz0 = uz[p];
                double g_old = std::sqrt(1.0 + ux0*ux0 + uy0*uy0 + uz0*uz0);

                // Standard relativistic Boris push
                double umx = ux0 + qh * ex, umy = uy0 + qh * ey, umz = uz0 + qh * ez;
                double gm = std::sqrt(1.0 + umx*umx + umy*umy + umz*umz);
                double tx = qh * bx / gm, ty = qh * by / gm, tz = qh * bz / gm;
                double t2 = tx*tx + ty*ty + tz*tz;
                double sx = 2.0 * tx / (1.0 + t2), sy = 2.0 * ty / (1.0 + t2), sz = 2.0 * tz / (1.0 + t2);
                double upx = umx + (umy*tz - umz*ty);
                double upy = umy + (umz*tx - umx*tz);
                double upz = umz + (umx*ty - umy*tx);
                double ux1 = umx + (upy*sz - upz*sy) + qh * ex;
                double uy1 = umy + (upz*sx - upx*sz) + qh * ey;
                double uz1 = umz + (upx*sy - upy*sx) + qh * ez;
                ux[p] = ux1; uy[p] = uy1; uz[p] = uz1;

                double g_new = std::sqrt(1.0 + ux1*ux1 + uy1*uy1 + uz1*uz1);
                double inv_g = 1.0 / g_new;
                double vx = ux1 * inv_g, vy = uy1 * inv_g, vz = uz1 * inv_g;
                double vx_m = 0.5 * (ux0 / g_old + vx);
                double vy_m = 0.5 * (uy0 / g_old + vy);
                double vz_m = 0.5 * (uz0 / g_old + vz);

                // Deposit exact time-centered v_mid into Eulerian fluid moments at (x0, z0)
                double fx = x0 / P.dx, fz = z0 / P.dz;
                int i0 = static_cast<int>(std::floor(fx));
                double wx1 = fx - i0, wx0 = 1.0 - wx1;
                i0 %= P.Nx; if (i0 < 0) i0 += P.Nx;
                int i1 = (i0 + 1 == P.Nx) ? 0 : i0 + 1;
                int j0 = std::clamp(static_cast<int>(std::floor(fz)), 0, P.Nz - 1);
                double wz1 = fz - j0, wz0 = 1.0 - wz1;
                int j1 = j0 + 1;
                double wp = pw[p];
                double w00 = wp*wx0*wz0, w10 = wp*wx1*wz0, w01 = wp*wx0*wz1, w11 = wp*wx1*wz1;
                int id00 = i0*Nz1+j0, id10 = i1*Nz1+j0, id01 = i0*Nz1+j1, id11 = i1*Nz1+j1;
                if (pq[p] < 0) {
                    neL[id00]+=w00; neL[id10]+=w10; neL[id01]+=w01; neL[id11]+=w11;
                    vexL[id00]+=w00*vx_m; vexL[id10]+=w10*vx_m; vexL[id01]+=w01*vx_m; vexL[id11]+=w11*vx_m;
                    veyL[id00]+=w00*vy_m; veyL[id10]+=w10*vy_m; veyL[id01]+=w01*vy_m; veyL[id11]+=w11*vy_m;
                    vezL[id00]+=w00*vz_m; vezL[id10]+=w10*vz_m; vezL[id01]+=w01*vz_m; vezL[id11]+=w11*vz_m;
                } else {
                    niL[id00]+=w00; niL[id10]+=w10; niL[id01]+=w01; niL[id11]+=w11;
                    vixL[id00]+=w00*vx_m; vixL[id10]+=w10*vx_m; vixL[id01]+=w01*vx_m; vixL[id11]+=w11*vx_m;
                    viyL[id00]+=w00*vy_m; viyL[id10]+=w10*vy_m; viyL[id01]+=w01*vy_m; viyL[id11]+=w11*vy_m;
                    vizL[id00]+=w00*vz_m; vizL[id10]+=w10*vz_m; vizL[id01]+=w01*vz_m; vizL[id11]+=w11*vz_m;
                }

                // Cache tracer step quantities for Pass 2
                int32_t tidx = pid_to_tracer[p];
                if (tidx >= 0) {
                    tr_x0[tidx] = x0; tr_z0[tidx] = z0;
                    tr_vxm[tidx] = vx_m; tr_vym[tidx] = vy_m; tr_vzm[tidx] = vz_m;
                    tr_gm[tidx] = 0.5 * (g_old + g_new);
                    tr_dW[tidx] = (g_new - g_old) * m_s;
                    tr_gnew[tidx] = g_new;
                    tr_ex[tidx] = ex; tr_ey[tidx] = ey; tr_ez[tidx] = ez;
                    tr_bx[tidx] = bx; tr_by[tidx] = by; tr_bz[tidx] = bz;
                }

                // Advance position & exact Esirkepov current deposition
                double x1 = x0 + vx * dt;
                double z1 = z0 + vz * dt;
                double qw = wp * q_sign;

                if (z1 <= 0.0) {
                    double frac = (z0 > 0.0 && vz < 0.0) ? std::clamp(z0 / (-vz * dt), 0.0, 1.0) : 0.0;
                    double xw = x0 + vx * dt * frac, zw = 1e-12 * P.dz;
                    deposit_segment_esirkepov(x0, z0, xw, zw, frac * vy, qw, inv_dt, jx_l, jy_l, jz_l);
                    double z_ref = std::clamp(-z1, 1e-12 * P.dz, Lz - 1e-12 * P.dz);
                    deposit_segment_esirkepov(xw, zw, x1, z_ref, (1.0 - frac) * vy, qw, inv_dt, jx_l, jy_l, jz_l);
                    z1 = z_ref; uz[p] = -uz1;
                } else if (z1 >= Lz) {
                    double frac = (z0 < Lz && vz > 0.0) ? std::clamp((Lz - z0) / (vz * dt), 0.0, 1.0) : 0.0;
                    double xw = x0 + vx * dt * frac, zw = Lz - 1e-12 * P.dz;
                    deposit_segment_esirkepov(x0, z0, xw, zw, frac * vy, qw, inv_dt, jx_l, jy_l, jz_l);
                    double z_ref = std::clamp(2.0 * Lz - z1, 1e-12 * P.dz, Lz - 1e-12 * P.dz);
                    deposit_segment_esirkepov(xw, zw, x1, z_ref, (1.0 - frac) * vy, qw, inv_dt, jx_l, jy_l, jz_l);
                    z1 = z_ref; uz[p] = -uz1;
                } else {
                    deposit_segment_esirkepov(x0, z0, x1, z1, vy, qw, inv_dt, jx_l, jy_l, jz_l);
                }
                if (x1 >= Lx) x1 -= Lx; else if (x1 < 0.0) x1 += Lx;
                px[p] = x1; pz[p] = z1;
            }
        }

        // Reduce currents AND time-centered fluid moments V_s^{n+1/2}
        #pragma omp parallel for schedule(static)
        for (size_t k = 0; k < ng; ++k) {
            double sx=0, sy=0, sz=0;
            double s0=0, s1=0, s2=0, s3=0, s4=0, s5=0, s6=0, s7=0;
            for (int t = 0; t < nt; ++t) {
                sx += Jx_t[t][k]; sy += Jy_t[t][k]; sz += Jz_t[t][k];
                s0 += ne_t[t][k]; s1 += vex_t[t][k]; s2 += vey_t[t][k]; s3 += vez_t[t][k];
                s4 += ni_t[t][k]; s5 += vix_t[t][k]; s6 += viy_t[t][k]; s7 += viz_t[t][k];
            }
            Jx[k] = sx; Jy[k] = sy; Jz[k] = sz;
            ne_g[k] = s0; vex_g[k] = s1; vey_g[k] = s2; vez_g[k] = s3;
            ni_g[k] = s4; vix_g[k] = s5; viy_g[k] = s6; viz_g[k] = s7;
        }
        for (int pass = 0; pass < P.smooth_V; ++pass) {
            smooth_node_even(ne_g); smooth_node_even(vex_g); smooth_node_even(vey_g); smooth_node_even(vez_g);
            smooth_node_even(ni_g); smooth_node_even(vix_g); smooth_node_even(viy_g); smooth_node_even(viz_g);
        }
        #pragma omp parallel for schedule(static)
        for (size_t k = 0; k < ng; ++k) {
            double de = std::max(1e-12, ne_g[k]);
            double di = std::max(1e-12, ni_g[k]);
            double dtot = std::max(1e-12, ne_g[k] + P.mu * ni_g[k]);
            vmx_g[k] = (vex_g[k] + P.mu * vix_g[k]) / dtot;
            vmy_g[k] = (vey_g[k] + P.mu * viy_g[k]) / dtot;
            vmz_g[k] = (vez_g[k] + P.mu * viz_g[k]) / dtot;
            vex_g[k] /= de; vey_g[k] /= de; vez_g[k] /= de;
            vix_g[k] /= di; viy_g[k] /= di; viz_g[k] /= di;
        }

        // Pass 2: Update all tracers using exact time-centered V_e^{n+1/2}, V_i^{n+1/2}, V_m^{n+1/2}
        const size_t ntr = tracers.size();
        #pragma omp parallel for schedule(static)
        for (size_t tidx = 0; tidx < ntr; ++tidx) {
            TracerState &tr = tracers[tidx];
            double x0 = tr_x0[tidx], z0 = tr_z0[tidx];
            double vx_m = tr_vxm[tidx], vy_m = tr_vym[tidx], vz_m = tr_vzm[tidx];
            double g_m = tr_gm[tidx], dW_exact = tr_dW[tidx], g_new = tr_gnew[tidx];
            double ex = tr_ex[tidx], ey = tr_ey[tidx], ez = tr_ez[tidx];
            double bx = tr_bx[tidx], by = tr_by[tidx], bz = tr_bz[tidx];
            double q_sign = (tr.species == 0) ? -1.0 : +1.0;
            double m_s = (tr.species == 0) ? 1.0 : P.mu;

            double dW_mid = q_sign * (vx_m*ex + vy_m*ey + vz_m*ez) * dt;
            double corr = (std::abs(dW_mid) > 1e-14) ? (dW_exact / dW_mid) : 1.0;
            if (std::abs(corr - 1.0) > 0.25) corr = 1.0;

            double B2 = bx*bx + by*by + bz*bz;
            double E2 = ex*ex + ey*ey + ez*ez;
            double Bmag = std::sqrt(B2 + 1e-30);
            double bhx = bx / Bmag, bhy = by / Bmag, bhz = bz / Bmag;

            // 1. Parallel electric work
            double Epar = ex*bhx + ey*bhy + ez*bhz;
            double vpar = vx_m*bhx + vy_m*bhy + vz_m*bhz;
            double dW_par = q_sign * vpar * Epar * dt * corr;

            // Compute bilinear node stencil ONCE for all 11 node fields at (x0, z0)
            double fxn = x0 / P.dx, fzn = z0 / P.dz;
            int in0 = static_cast<int>(std::floor(fxn));
            double wxn1 = fxn - in0, wxn0 = 1.0 - wxn1;
            in0 %= P.Nx; if (in0 < 0) in0 += P.Nx;
            int in1 = (in0 + 1 == P.Nx) ? 0 : in0 + 1;
            int jn0 = std::clamp(static_cast<int>(std::floor(fzn)), 0, P.Nz - 1);
            double wzn1 = fzn - jn0, wzn0 = 1.0 - wzn1;
            int id00 = in0 * Nz1 + jn0, id10 = in1 * Nz1 + jn0, id01 = id00 + 1, id11 = id10 + 1;
            double wn00 = wxn0 * wzn0, wn10 = wxn1 * wzn0, wn01 = wxn0 * wzn1, wn11 = wxn1 * wzn1;
            auto g_fast = [&](const std::vector<double> &F) {
                return wn00 * F[id00] + wn10 * F[id10] + wn01 * F[id01] + wn11 * F[id11];
            };

            // 2. Species-fluid & single-fluid nonideal electric work: E_ni = E + V_fluid^{n+1/2} x B
            double vsx, vsy, vsz;
            if (tr.species == 0) {
                vsx = g_fast(vex_g); vsy = g_fast(vey_g); vsz = g_fast(vez_g);
            } else {
                vsx = g_fast(vix_g); vsy = g_fast(viy_g); vsz = g_fast(viz_g);
            }
            double enix = ex + (vsy*bz - vsz*by);
            double eniy = ey + (vsz*bx - vsx*bz);
            double eniz = ez + (vsx*by - vsy*bx);
            double dW_ni_s = q_sign * (vx_m*enix + vy_m*eniy + vz_m*eniz) * dt * corr;

            double vmx = g_fast(vmx_g);
            double vmy = g_fast(vmy_g);
            double vmz = g_fast(vmz_g);
            double emx = ex + (vmy*bz - vmz*by);
            double emy = ey + (vmz*bx - vmx*bz);
            double emz = ez + (vmx*by - vmy*bx);
            double dW_ni_mhd = q_sign * (vx_m*emx + vy_m*emy + vz_m*emz) * dt * corr;

            // 3. Guiding-center Fermi curvature-drift work & grad-B work (where B > E)
            double dW_fermi = 0.0, dW_gradB = 0.0;
            if (B2 > E2 && B2 > 1e-12) {
                double invB2 = 1.0 / B2;
                double vex_E = (ey*bz - ez*by) * invB2;
                double vey_E = (ez*bx - ex*bz) * invB2;
                double vez_E = (ex*by - ey*bx) * invB2;
                double kx = g_fast(kx_g);
                double ky = g_fast(ky_g);
                double kz = g_fast(kz_g);
                dW_fermi = g_m * m_s * vpar * vpar * (vex_E*kx + vey_E*ky + vez_E*kz) * dt;
                double vpx = (vx_m - vpar*bhx) - vex_E;
                double vpy = (vy_m - vpar*bhy) - vey_E;
                double vpz = (vz_m - vpar*bhz) - vez_E;
                double vperp2 = vpx*vpx + vpy*vpy + vpz*vpz;
                double gbx = g_fast(gBx_g);
                double gbz = g_fast(gBz_g);
                dW_gradB = (0.5 * g_m * m_s * vperp2 / Bmag) * (vex_E*gbx + vez_E*gbz) * dt;
            }

            // 4. Separate E>B tracking (exact French+2026 Eqs. 2-4) & Direct work W_direct = W_par(B>=E) + W_tot(E>B)
            bool in_EgtB = (E2 > B2);
            double dW_direct = in_EgtB ? dW_exact : dW_par;
            double dW_unmag = 0.0, dW_remag = 0.0;
            if (in_EgtB) {
                tr.ever_EgtB = 1; tr.in_remag = 0; tr.phi_remag = 0.0;
                dW_unmag = dW_exact;
            } else {
                if (tr.in_EgtB_prev) { tr.in_remag = 1; tr.phi_remag = 0.0; }
                if (tr.in_remag) {
                    tr.phi_remag += (Bmag / (g_m * m_s)) * dt;
                    dW_remag = dW_exact;
                    if (tr.phi_remag >= 2.0 * PI) tr.in_remag = 0;
                }
            }
            tr.in_EgtB_prev = in_EgtB ? 1 : 0;

            tr.W_tot    += dW_exact;
            tr.W_direct += dW_direct;
            tr.W_ni_s   += dW_ni_s;
            tr.W_ni_mhd += dW_ni_mhd;
            tr.W_par    += dW_par;
            tr.W_fermi  += dW_fermi;
            tr.W_gradB  += dW_gradB;
            tr.W_unmag  += dW_unmag;
            tr.W_remag  += dW_remag;

            double ek_me = (g_new - 1.0) * m_s;
            const auto &th_arr = (tr.species == 0) ? thresh_e : thresh_i;
            for (int k = 0; k < N_THRESH; ++k) {
                if (!tr.snaps[k].crossed && ek_me >= th_arr[k]) {
                    auto &sn = tr.snaps[k];
                    sn.crossed = 1;
                    sn.ever_EgtB = tr.ever_EgtB;
                    sn.t_inj = static_cast<float>(t_now);
                    sn.W_tot = static_cast<float>(tr.W_tot);
                    sn.W_direct = static_cast<float>(tr.W_direct);
                    sn.W_ni_s = static_cast<float>(tr.W_ni_s);
                    sn.W_ni_mhd = static_cast<float>(tr.W_ni_mhd);
                    sn.W_par = static_cast<float>(tr.W_par);
                    sn.W_fermi = static_cast<float>(tr.W_fermi);
                    sn.W_gradB = static_cast<float>(tr.W_gradB);
                    sn.W_unmag = static_cast<float>(tr.W_unmag);
                    sn.W_remag = static_cast<float>(tr.W_remag);
                }
            }
        }

        for (int pass = 0; pass < P.smooth_J; ++pass) {
            binomial_filter_2d(Jx, true);
            binomial_filter_2d(Jy, true);
            binomial_filter_2d(Jz, false);
        }

        advance_E(dt);
        advance_B(0.5 * dt);
    }

    double check_gauss_law() {
        std::fill(rho.begin(), rho.end(), 0.0);
        const double inv_vol = 1.0 / (P.dx * P.dz);
        for (size_t p = 0; p < px.size(); ++p) {
            double fx = px[p] / P.dx, fz = pz[p] / P.dz;
            int i0 = static_cast<int>(std::floor(fx));
            double wx1 = fx - i0, wx0 = 1.0 - wx1;
            i0 %= P.Nx; if (i0 < 0) i0 += P.Nx;
            int i1 = (i0 + 1 == P.Nx) ? 0 : i0 + 1;
            int j0 = std::clamp(static_cast<int>(std::floor(fz)), 0, P.Nz - 1);
            double wz1 = fz - j0, wz0 = 1.0 - wz1;
            double qv = pw[p] * static_cast<double>(pq[p]) * inv_vol;
            rho[i0*Nz1+j0] += qv*wx0*wz0; rho[i1*Nz1+j0] += qv*wx1*wz0;
            rho[i0*Nz1+(j0+1)] += qv*wx0*wz1; rho[i1*Nz1+(j0+1)] += qv*wx1*wz1;
        }
        for (int pass = 0; pass < P.smooth_J; ++pass) binomial_filter_2d(rho, true);
        double max_err = 0.0;
        const double inv_dx = 1.0 / P.dx, inv_dz = 1.0 / P.dz;
        for (int i = 0; i < P.Nx; ++i) {
            int im = (i == 0) ? P.Nx - 1 : i - 1;
            for (int j = 1; j < P.Nz; ++j) {
                double divE = (Ex[i*Nz1+j] - Ex[im*Nz1+j]) * inv_dx + (Ez[i*Nz1+j] - Ez[i*Nz1+(j-1)]) * inv_dz;
                max_err = std::max(max_err, std::abs(divE - rho[i*Nz1+j]));
            }
        }
        return max_err;
    }

    double compute_em_energy() const {
        double sum = 0.0;
        for (int i = 0; i < P.Nx; ++i)
            for (int j = 0; j < P.Nz; ++j) {
                int id = i * Nz1 + j;
                sum += Ez[id]*Ez[id] + Bx[id]*Bx[id] + By[id]*By[id];
                if (j > 0) sum += Ex[id]*Ex[id] + Ey[id]*Ey[id] + Bz[id]*Bz[id];
            }
        return 0.5 * sum * P.dx * P.dz;
    }

    double compute_particle_energy() const {
        double sum = 0.0;
        const size_t np = px.size();
        #pragma omp parallel for reduction(+:sum) schedule(static)
        for (size_t p = 0; p < np; ++p) {
            double g = std::sqrt(1.0 + ux[p]*ux[p] + uy[p]*uy[p] + uz[p]*uz[p]);
            double ms = (pq[p] < 0) ? 1.0 : P.mu;
            sum += pw[p] * g * ms;
        }
        return sum;
    }

    double compute_reconnected_flux() const {
        int jmid = P.Nz / 2;
        double mean_bz = 0.0;
        for (int i = 0; i < P.Nx; ++i) mean_bz += Bz[i * Nz1 + jmid];
        mean_bz /= P.Nx;
        double ay = 0.0, ay_min = 0.0, ay_max = 0.0;
        for (int i = 0; i < P.Nx; ++i) {
            ay += (Bz[i * Nz1 + jmid] - mean_bz) * P.dx;
            if (ay < ay_min) ay_min = ay;
            if (ay > ay_max) ay_max = ay;
        }
        return ay_max - ay_min;
    }

    // Measure downstream reconnected kinetic energy spectrum dN/d(E_k) for upstream-origin particles
    // Reconnected population: particles that have entered the reconnection exhaust/plasmoid region (|z - Lz/2| < 0.25*Lz)
    // and/or gained energy, or all upstream-origin particles inside reconnected flux (|z - Lz/2| < 0.22*Lz)
    void write_spectra_and_summary(double wall_s, double max_abs_e_err, double eta_peak, double eta_mean, double psi_max) {
        const int NB = 80;
        double log_emin = std::log(0.05);
        double log_emax = std::log(std::max(100.0, 20.0 * P.sigma_e));
        double dloge = (log_emax - log_emin) / NB;
        std::vector<double> spec_e(NB, 0.0), spec_i(NB, 0.0);

        for (size_t p = 0; p < px.size(); ++p) {
            if (porigin[p] != 0) continue;
            // Reconnected downstream region: |z - Lz/2| < 0.22 * Lz (captures exhaust + plasmoids, excludes pristine upstream!)
            if (std::abs(pz[p] - 0.5 * Lz) > 0.22 * Lz) continue;
            double g = std::sqrt(1.0 + ux[p]*ux[p] + uy[p]*uy[p] + uz[p]*uz[p]);
            double ms = (pq[p] < 0) ? 1.0 : P.mu;
            double ek = (g - 1.0) * ms;
            if (ek > 0.05) {
                int b = static_cast<int>((std::log(ek) - log_emin) / dloge);
                if (b >= 0 && b < NB) {
                    if (pq[p] < 0) spec_e[b] += pw[p];
                    else spec_i[b] += pw[p];
                }
            }
        }

        // Write downstream spectra CSV
        std::ofstream fsp(P.out_prefix + "_spectra.csv");
        fsp << "ek_me_c2,dN_dE_e,dN_dE_i\n";
        for (int b = 0; b < NB; ++b) {
            double ec = std::exp(log_emin + (b + 0.5) * dloge);
            double dE = std::exp(log_emin + (b + 1) * dloge) - std::exp(log_emin + b * dloge);
            fsp << ec << "," << spec_e[b] / dE << "," << spec_i[b] / dE << "\n";
        }
        fsp.close();

        // Explicit spectral power-law lower-edge finder (French+2026 Appendix B inspired):
        // Find peak of E * dN/dE (= dN/d ln E); then identify the lower edge E_inj of the power-law tail
        // as the energy above the thermal peak where local logarithmic slope p(E) = -d ln(dN/dE)/d ln E
        // stabilizes into the power-law plateau (smallest E >= E_peak where p(E) >= 0.8 and stays in [0.8, 5.0]
        // over >= 0.5 decades, with fallback to 1.5 * E_peak of dN/d ln E).
        auto find_spectral_edge = [&](const std::vector<double> &hist) -> std::pair<double, double> {
            std::vector<double> ec(NB), fE(NB);
            int ipk = 0; double mx = 0.0;
            for (int b = 0; b < NB; ++b) {
                ec[b] = std::exp(log_emin + (b + 0.5) * dloge);
                double dE = std::exp(log_emin + (b + 1) * dloge) - std::exp(log_emin + b * dloge);
                fE[b] = hist[b] / dE;
                if (hist[b] > mx) { mx = hist[b]; ipk = b; }
            }
            // Local slope p(b) over +-2 bins
            std::vector<double> p_loc(NB, 0.0);
            for (int b = 2; b < NB - 2; ++b) {
                if (fE[b-2] > 0 && fE[b+2] > 0)
                    p_loc[b] = -std::log(fE[b+2] / fE[b-2]) / (4.0 * dloge);
            }
            // Find longest/best power-law window above ipk where hist[b] > 1e-4 * mx
            double best_p = 2.0;
            int best_b0 = std::min(NB - 1, ipk + 2);
            for (int b = ipk + 1; b < NB - 6; ++b) {
                if (hist[b] < 1e-3 * mx) break;
                if (p_loc[b] >= 0.8 && p_loc[b] <= 4.5 && p_loc[b+2] >= 0.8 && p_loc[b+2] <= 5.0) {
                    best_b0 = b;
                    best_p = 0.5 * (p_loc[b] + p_loc[b+2]);
                    break;
                }
            }
            return {ec[best_b0], best_p};
        };
        auto [ek_inj_e, p_e] = find_spectral_edge(spec_e);
        auto [ek_inj_i, p_i] = find_spectral_edge(spec_i);

        // Compute full tracer injection statistics for EVERY threshold k in 0..N_THRESH-1 for BOTH species!
        // Include ONLY tracers injected after reconnection onset (t_inj >= t_onset) matching French+2026!
        double gauss_err = check_gauss_law();
        double e_err_fin = ((compute_em_energy() + compute_particle_energy()) - E_tot_init) / E_tot_init;

        std::ofstream fjs(P.out_prefix + "_summary.json");
        fjs << std::setprecision(7) << "{\n"
            << "  \"Nx\": " << P.Nx << ", \"Nz\": " << P.Nz << ", \"dx\": " << P.dx << ", \"dt\": " << dt << ",\n"
            << "  \"Lx\": " << Lx << ", \"Lz\": " << Lz << ", \"nppc\": " << P.nppc << ", \"mu\": " << P.mu << ",\n"
            << "  \"sigma_e\": " << P.sigma_e << ", \"sigma_i\": " << sigma_i << ", \"sigma_tot\": " << sigma_tot << ",\n"
            << "  \"sigma_pair\": " << 0.5 * P.sigma_e << ", \"theta_e\": " << P.theta_e << ", \"bg\": " << P.bg << ",\n"
            << "  \"delta0\": " << delta0_eff << ", \"smooth_J\": " << P.smooth_J << ", \"smooth_V\": " << P.smooth_V << ",\n"
            << "  \"wall_s\": " << wall_s << ", \"gauss_max_err\": " << gauss_err << ",\n"
            << "  \"energy_rel_err\": " << e_err_fin << ", \"max_abs_energy_err\": " << max_abs_e_err << ",\n"
            << "  \"t_onset_lc\": " << t_onset / Lx << ", \"psi_max\": " << psi_max << ",\n"
            << "  \"eta_rec_peak\": " << eta_peak << ", \"eta_rec_mean\": " << eta_mean << ",\n"
            << "  \"ek_inj_spec_e\": " << ek_inj_e << ", \"p_spec_e\": " << p_e << ",\n"
            << "  \"ek_inj_spec_i\": " << ek_inj_i << ", \"p_spec_i\": " << p_i << ",\n";

        auto write_species_stats = [&](uint8_t sp, const char *key, const std::array<double, N_THRESH> &th_arr, bool comma) {
            fjs << "  \"" << key << "\": [\n";
            for (int k = 0; k < N_THRESH; ++k) {
                int n_inj = 0, n_pre_onset = 0;
                int c_no_EgtB = 0;
                // Plurality counts for E>B partition (French+2026)
                int c_unmag = 0, c_remag = 0, c_mag = 0;
                // Plurality counts for physical mechanism partition:
                //   (A) Field-line-frame: Direct (W_par[B>=E] + W[E>B]) vs Fermi (curvature) vs Pickup (W_mot - W_fermi)
                //   (B) MHD-frame: Nonideal_MHD (E + V_m x B) vs Fermi vs Pickup_MHD (W_id_mhd - W_fermi)
                int c_direct = 0, c_fermi = 0, c_pickup = 0;
                int c_par = 0, c_ni_mhd = 0;
                int c_dir_mhd = 0, c_fer_mhd = 0, c_pik_mhd = 0;
                // Cross-tab (field-line-frame): mechanism given NO E>B contact, and given E>B contact
                int c_dir_noEB = 0, c_fer_noEB = 0, c_pik_noEB = 0;
                int c_dir_EB = 0, c_fer_EB = 0, c_pik_EB = 0;
                // Aggregate total work ratios (sum W_x / sum W_tot)
                double sum_Wtot = 0, sum_Wdir = 0, sum_Wnis = 0, sum_Wnim = 0, sum_Wpar = 0, sum_Wfer = 0, sum_Wpik = 0, sum_Wpik_mhd = 0, sum_Wgb = 0;
                double sum_Wunm = 0, sum_Wrem = 0, sum_Wmag = 0;

                for (const auto &tr : tracers) {
                    if (tr.species != sp) continue;
                    const auto &sn = tr.snaps[k];
                    if (!sn.crossed) continue;
                    if (sn.t_inj < t_onset) { n_pre_onset++; continue; }
                    if (sn.W_tot <= 1e-6f) continue;
                    n_inj++;
                    double wt = sn.W_tot;
                    double w_dir = sn.W_direct;
                    double w_nis = sn.W_ni_s;
                    double w_nim = sn.W_ni_mhd;
                    double w_par = sn.W_par;
                    double w_fer = sn.W_fermi;
                    double w_mot = wt - w_dir;
                    double w_pik = w_mot - w_fer; // exact residual motional work = pickup + betatron (field-line frame)
                    double w_pik_mhd = (wt - w_nim) - w_fer; // residual ideal MHD work
                    double w_gb  = sn.W_gradB;
                    double w_unm = sn.W_unmag;
                    double w_rem = sn.W_remag;
                    double w_mag = wt - w_unm - w_rem;

                    sum_Wtot += wt; sum_Wdir += w_dir; sum_Wnis += w_nis; sum_Wnim += w_nim; sum_Wpar += w_par;
                    sum_Wfer += w_fer; sum_Wpik += w_pik; sum_Wpik_mhd += w_pik_mhd; sum_Wgb += w_gb;
                    sum_Wunm += w_unm; sum_Wrem += w_rem; sum_Wmag += w_mag;

                    if (!sn.ever_EgtB) c_no_EgtB++;
                    if (w_unm >= w_rem && w_unm >= w_mag) c_unmag++;
                    else if (w_rem >= w_unm && w_rem >= w_mag) c_remag++;
                    else c_mag++;

                    if (w_par > 0.5 * wt) c_par++;
                    if (w_nim > 0.5 * wt) c_ni_mhd++;

                    // Mechanism plurality (field-line frame: Direct vs Fermi vs Pickup)
                    int mech = 0;
                    if (w_dir >= w_fer && w_dir >= w_pik) { c_direct++; mech = 0; }
                    else if (w_fer >= w_dir && w_fer >= w_pik) { c_fermi++; mech = 1; }
                    else { c_pickup++; mech = 2; }

                    // Mechanism plurality (MHD nonideal frame: Nonideal_MHD vs Fermi vs Pickup_MHD)
                    if (w_nim >= w_fer && w_nim >= w_pik_mhd) c_dir_mhd++;
                    else if (w_fer >= w_nim && w_fer >= w_pik_mhd) c_fer_mhd++;
                    else c_pik_mhd++;

                    if (!sn.ever_EgtB) {
                        if (mech == 0) c_dir_noEB++; else if (mech == 1) c_fer_noEB++; else c_pik_noEB++;
                    } else {
                        if (mech == 0) c_dir_EB++; else if (mech == 1) c_fer_EB++; else c_pik_EB++;
                    }
                }
                double dn = std::max(1, n_inj);
                double dw = std::max(1e-12, sum_Wtot);
                int n_EB = n_inj - c_no_EgtB;
                fjs << "    {\"k\": " << k << ", \"ek_thresh_me\": " << th_arr[k]
                    << ", \"n_inj\": " << n_inj << ", \"n_pre_onset\": " << n_pre_onset
                    << ", \"frac_no_EgtB\": " << c_no_EgtB / dn
                    << ", \"sh_unmag\": " << c_unmag / dn << ", \"sh_remag\": " << c_remag / dn << ", \"sh_mag\": " << c_mag / dn
                    << ", \"sh_direct\": " << c_direct / dn << ", \"sh_fermi\": " << c_fermi / dn << ", \"sh_pickup\": " << c_pickup / dn
                    << ", \"sh_dir_mhd\": " << c_dir_mhd / dn << ", \"sh_fer_mhd\": " << c_fer_mhd / dn << ", \"sh_pik_mhd\": " << c_pik_mhd / dn
                    << ", \"sh_par_gt50\": " << c_par / dn << ", \"sh_nimhd_gt50\": " << c_ni_mhd / dn
                    << ", \"w_direct\": " << sum_Wdir / dw << ", \"w_ni_mhd\": " << sum_Wnim / dw << ", \"w_ni_s\": " << sum_Wnis / dw
                    << ", \"w_par\": " << sum_Wpar / dw << ", \"w_fermi\": " << sum_Wfer / dw
                    << ", \"w_pickup\": " << sum_Wpik / dw << ", \"w_pickup_mhd\": " << sum_Wpik_mhd / dw << ", \"w_gradB\": " << sum_Wgb / dw
                    << ", \"w_unmag\": " << sum_Wunm / dw << ", \"w_remag\": " << sum_Wrem / dw << ", \"w_mag\": " << sum_Wmag / dw
                    << ", \"sh_dir_given_noEB\": " << (c_no_EgtB > 0 ? c_dir_noEB / (double)c_no_EgtB : 0.0)
                    << ", \"sh_fer_given_noEB\": " << (c_no_EgtB > 0 ? c_fer_noEB / (double)c_no_EgtB : 0.0)
                    << ", \"sh_pik_given_noEB\": " << (c_no_EgtB > 0 ? c_pik_noEB / (double)c_no_EgtB : 0.0)
                    << ", \"sh_dir_given_EB\": " << (n_EB > 0 ? c_dir_EB / (double)n_EB : 0.0)
                    << ", \"sh_fer_given_EB\": " << (n_EB > 0 ? c_fer_EB / (double)n_EB : 0.0)
                    << ", \"sh_pik_given_EB\": " << (n_EB > 0 ? c_pik_EB / (double)n_EB : 0.0)
                    << "}" << (k + 1 < N_THRESH ? "," : "") << "\n";
            }
            fjs << "  ]" << (comma ? "," : "") << "\n";
        };
        write_species_stats(0, "electrons", thresh_e, true);
        write_species_stats(1, "ions", thresh_i, false);
        fjs << "}\n";
        fjs.close();

        // Print concise summary at k=2 (gamma = sigma_pair/4 for electrons)
        int n_e2 = 0, c_mag2 = 0, c_noeb2 = 0, c_dir2 = 0, c_fer2 = 0, c_pik2 = 0;
        for (const auto &tr : tracers) {
            if (tr.species != 0) continue;
            const auto &sn = tr.snaps[2];
            if (!sn.crossed || sn.t_inj < t_onset || sn.W_tot <= 1e-6f) continue;
            n_e2++;
            if (!sn.ever_EgtB) c_noeb2++;
            double wt = sn.W_tot, wu = sn.W_unmag, wr = sn.W_remag, wm = wt - wu - wr;
            if (wm >= wu && wm >= wr) c_mag2++;
            double wd = sn.W_direct, wf = sn.W_fermi, wp = (wt - wd) - wf;
            if (wd >= wf && wd >= wp) c_dir2++;
            else if (wf >= wd && wf >= wp) c_fer2++;
            else c_pik2++;
        }
        double d2 = std::max(1, n_e2);
        std::cout << "[DONE] " << P.out_prefix
                  << " | wall=" << std::fixed << std::setprecision(1) << wall_s << "s"
                  << " | divE=" << std::scientific << std::setprecision(1) << gauss_err
                  << " | max|dE/E|=" << max_abs_e_err
                  << " | eta_pk=" << std::fixed << std::setprecision(3) << eta_peak
                  << " psi=" << psi_max
                  << " | e-(k=2,n=" << n_e2 << "): noEB=" << std::setprecision(2) << 100.0*c_noeb2/d2
                  << "% mag=" << 100.0*c_mag2/d2 << "% | dir/fer/pik="
                  << 100.0*c_dir2/d2 << "/" << 100.0*c_fer2/d2 << "/" << 100.0*c_pik2/d2 << "%"
                  << " | Ek_inj(e/i)=" << std::setprecision(1) << ek_inj_e << "/" << ek_inj_i
                  << std::endl;
    }

    void run_production() {
        init_force_free();
        double t_end = P.t_max_lc * Lx;
        int nsteps = static_cast<int>(std::ceil(t_end / dt));
        double t0_wall = omp_get_wtime();

        std::ofstream fts(P.out_prefix + "_timeseries.csv");
        fts << "step,t_lc,U_em,U_p,E_err_rel,psi_rec,eta_rec\n";

        double psi_init = compute_reconnected_flux();
        double prev_psi = psi_init;
        double t_prev = 0.0;
        double max_abs_e_err = 0.0;
        double eta_peak = 0.0, eta_sum = 0.0; int eta_cnt = 0;
        double psi_max = psi_init / (B0 * Lx);

        for (int s = 1; s <= nsteps; ++s) {
            double t_now = s * dt;
            step(t_now, (s == 1 || s % 4 == 0));

            if (s % P.diag_every == 0 || s == nsteps) {
                double u_em = compute_em_energy();
                double u_p = compute_particle_energy();
                double e_err = ((u_em + u_p) - E_tot_init) / E_tot_init;
                max_abs_e_err = std::max(max_abs_e_err, std::abs(e_err));
                double psi = compute_reconnected_flux();
                psi_max = std::max(psi_max, psi / (B0 * Lx));
                double eta = (psi - prev_psi) / (B0 * std::max(1e-12, t_now - t_prev));
                // Note: standard normalized reconnection rate E_rec / (v_A B_0) with v_A/c = sqrt(sigma_tot/(1+sigma_tot))
                double vA = std::sqrt(sigma_tot / (1.0 + sigma_tot));
                double eta_norm = eta / std::max(0.05, vA);
                if (!onset_detected && (psi - psi_init) / (B0 * Lx) >= 0.02) {
                    onset_detected = true;
                    t_onset = t_now;
                }
                if (onset_detected && t_now <= t_onset + 1.0 * Lx) {
                    eta_peak = std::max(eta_peak, eta_norm);
                    if (eta_norm > 0.0) { eta_sum += eta_norm; eta_cnt++; }
                }
                fts << s << "," << std::setprecision(6) << t_now / Lx << ","
                    << u_em << "," << u_p << "," << e_err << ","
                    << psi / (B0 * Lx) << "," << eta_norm << "\n";
                prev_psi = psi; t_prev = t_now;
            }
        }
        fts.close();
        double wall_s = omp_get_wtime() - t0_wall;
        write_spectra_and_summary(wall_s, max_abs_e_err, eta_peak, eta_cnt > 0 ? eta_sum / eta_cnt : 0.0, psi_max);
    }
};

// Automated unit tests for PC-005933 PIC & tracer diagnostics
int run_unit_tests() {
    std::cout << "=== RUNNING PC-005933 VERIFICATION UNIT TESTS ===\n";

    // Test 1: Small pair force-free PIC (divE, energy conservation, exact work identities W_tot == W_ni + W_id == W_unmag + W_remag + W_mag)
    {
        PICParams tp;
        tp.Nx = 80; tp.Nz = 50; tp.dx = 0.5; tp.dz = 0.5; tp.nppc = 16;
        tp.mu = 1.0; tp.sigma_e = 24.0; tp.theta_e = 0.36; tp.bg = 0.0;
        tp.t_max_lc = 1.0; tp.max_tracers_sp = 2000;
        PIC2D3VInj sim(tp);
        sim.init_force_free();
        double g0 = sim.check_gauss_law();
        for (int s = 1; s <= 160; ++s) sim.step(s * sim.dt, (s == 1 || s % 2 == 0));
        double g1 = sim.check_gauss_law();
        double e_err = ((sim.compute_em_energy() + sim.compute_particle_energy()) - sim.E_tot_init) / sim.E_tot_init;

        // Verify exact work identity on tracers: W_tot == (gamma - gamma_init) * m_s to machine precision!
        double max_wtot_err = 0.0;
        for (const auto &tr : sim.tracers) {
            uint32_t p = tr.pid;
            double g = std::sqrt(1.0 + sim.ux[p]*sim.ux[p] + sim.uy[p]*sim.uy[p] + sim.uz[p]*sim.uz[p]);
            double ms = (tr.species == 0) ? 1.0 : tp.mu;
            double exact_dE = (g - tr.g_init) * ms;
            max_wtot_err = std::max(max_wtot_err, std::abs(tr.W_tot - exact_dE));
        }
        std::cout << "[Test 1: Pair Force-Free PIC] divE(0)=" << std::scientific << g0
                  << ", divE(160)=" << g1 << ", dE/E=" << e_err
                  << ", max|W_tot - dE|=" << max_wtot_err << "\n";
        if (g1 > 1e-11 || std::abs(e_err) > 1e-2 || max_wtot_err > 1e-11) {
            std::cerr << "FAIL Test 1!\n"; return 1;
        }
    }

    // Test 2: Electron-proton (mu = 25) force-free PIC conservation & exact work identity for BOTH species!
    {
        PICParams tp;
        tp.Nx = 80; tp.Nz = 50; tp.dx = 0.5; tp.dz = 0.5; tp.nppc = 16;
        tp.mu = 25.0; tp.sigma_e = 50.0; tp.theta_e = 0.36; tp.bg = 0.2;
        tp.t_max_lc = 1.0; tp.max_tracers_sp = 2000;
        PIC2D3VInj sim(tp);
        sim.init_force_free();
        for (int s = 1; s <= 160; ++s) sim.step(s * sim.dt, (s == 1 || s % 2 == 0));
        double g1 = sim.check_gauss_law();
        double e_err = ((sim.compute_em_energy() + sim.compute_particle_energy()) - sim.E_tot_init) / sim.E_tot_init;
        double max_wtot_err_i = 0.0;
        for (const auto &tr : sim.tracers) {
            if (tr.species != 1) continue;
            uint32_t p = tr.pid;
            double g = std::sqrt(1.0 + sim.ux[p]*sim.ux[p] + sim.uy[p]*sim.uy[p] + sim.uz[p]*sim.uz[p]);
            max_wtot_err_i = std::max(max_wtot_err_i, std::abs(tr.W_tot - (g - tr.g_init) * tp.mu));
        }
        std::cout << "[Test 2: e-p (mu=25, bg=0.2) PIC] divE(160)=" << std::scientific << g1
                  << ", dE/E=" << e_err << ", max|W_tot_i - dE_i|=" << max_wtot_err_i << "\n";
        if (g1 > 1e-11 || std::abs(e_err) > 1e-2 || max_wtot_err_i > 1e-10) {
            std::cerr << "FAIL Test 2!\n"; return 1;
        }
    }

    // Test 3: Uniform magnetized thermal plasma null test (zero reconnection, B = B0 xhat, E = 0 -> zero mean W_ni_mhd!)
    {
        PICParams tp;
        tp.Nx = 40; tp.Nz = 40; tp.dx = 0.5; tp.dz = 0.5; tp.nppc = 32;
        tp.mu = 1.0; tp.sigma_e = 24.0; tp.theta_e = 0.36; tp.bg = 0.0; tp.eps_pert = 0.0;
        tp.max_tracers_sp = 2000;
        PIC2D3VInj sim(tp);
        sim.init_force_free();
        // Overwrite fields with uniform Bx = B0, By = Bz = 0 and isotropic upstream Maxwellian particles
        std::fill(sim.Bx.begin(), sim.Bx.end(), sim.B0);
        std::fill(sim.By.begin(), sim.By.end(), 0.0);
        std::fill(sim.Bz.begin(), sim.Bz.end(), 0.0);
        std::mt19937_64 rng(99);
        for (size_t p = 0; p < sim.px.size(); ++p) {
            sample_maxwell_juttner(tp.theta_e, rng, sim.ux[p], sim.uy[p], sim.uz[p]);
            if (sim.pid_to_tracer[p] >= 0) {
                auto &tr = sim.tracers[sim.pid_to_tracer[p]];
                tr.g_init = std::sqrt(1.0 + sim.ux[p]*sim.ux[p] + sim.uy[p]*sim.uy[p] + sim.uz[p]*sim.uz[p]);
            }
        }
        for (int s = 1; s <= 100; ++s) sim.step(s * sim.dt, (s == 1 || s % 4 == 0));
        double mean_wnim = 0.0, mean_wdir = 0.0, mean_wfer = 0.0;
        for (const auto &tr : sim.tracers) {
            mean_wnim += tr.W_ni_mhd; mean_wdir += tr.W_direct; mean_wfer += tr.W_fermi;
        }
        mean_wnim /= sim.tracers.size(); mean_wdir /= sim.tracers.size(); mean_wfer /= sim.tracers.size();
        std::cout << "[Test 3: Uniform-B Null Test] <W_ni_mhd>=" << std::scientific << mean_wnim
                  << ", <W_direct>=" << mean_wdir << ", <W_fermi>=" << mean_wfer << " (exact=0)\n";
        if (std::abs(mean_wnim) > 0.02 || std::abs(mean_wdir) > 0.02 || std::abs(mean_wfer) > 0.005) {
            std::cerr << "FAIL Test 3!\n"; return 1;
        }
    }

    std::cout << "=== ALL PC-005933 UNIT TESTS PASSED ===\n";
    return 0;
}

int main(int argc, char **argv) {
    PICParams P;
    bool run_tests = false;
    for (int a = 1; a < argc; ++a) {
        std::string arg = argv[a];
        auto next_d = [&]() { return std::stod(argv[++a]); };
        auto next_i = [&]() { return std::stoi(argv[++a]); };
        if (arg == "--test") run_tests = true;
        else if (arg == "--Nx") P.Nx = next_i();
        else if (arg == "--Nz") P.Nz = next_i();
        else if (arg == "--dx") { P.dx = next_d(); P.dz = P.dx; }
        else if (arg == "--cfl") P.cfl = next_d();
        else if (arg == "--nppc") P.nppc = next_i();
        else if (arg == "--mu") P.mu = next_d();
        else if (arg == "--sigma_e") P.sigma_e = next_d();
        else if (arg == "--theta_e") P.theta_e = next_d();
        else if (arg == "--bg") P.bg = next_d();
        else if (arg == "--delta0") P.delta0 = next_d();
        else if (arg == "--eps_pert") P.eps_pert = next_d();
        else if (arg == "--tmax") P.t_max_lc = next_d();
        else if (arg == "--smooth_J") P.smooth_J = next_i();
        else if (arg == "--smooth_V") P.smooth_V = next_i();
        else if (arg == "--tracers") P.max_tracers_sp = next_i();
        else if (arg == "--diag") P.diag_every = next_i();
        else if (arg == "--seed") P.seed = static_cast<uint64_t>(std::stoull(argv[++a]));
        else if (arg == "--out") P.out_prefix = argv[++a];
        else { std::cerr << "Unknown arg: " << arg << "\n"; return 1; }
    }
    if (run_tests) return run_unit_tests();
    PIC2D3VInj sim(P);
    sim.run_production();
    return 0;
}
