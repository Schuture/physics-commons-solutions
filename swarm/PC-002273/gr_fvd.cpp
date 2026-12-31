#include <algorithm>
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
#ifdef _OPENMP
#include <omp.h>
#endif

// 1D spherically symmetric GR + quartic scalar field + perfect radiation fluid
// + optional covariant energy transfer Q_nu = -Gamma_phi (u.dphi) d_nu phi
// + optional 1+log slicing (A != 1) + Berger-Oliger 1D AMR (factor-2 subcycled)
// Matches Ning, Zeng, Cai, Wang (arXiv:2601.21878) Eqs. (1)-(30) in geodesic
// slicing (slicing=0) and Gamma_phi=0, with cell-centered parity grid at r=0.
// Upgraded with non-singular (B*E_fl, B*S_r_fl) 5th-order Shu-Osher WENO5-Z + LLF
// fluid HRSC (exact at r=0) and strongly hyperbolic C2 momentum-constraint damping
// under 1+log slicing, plus exact origin restriction in Berger-Oliger AMR.

static constexpr int NVAR = 10; // R, U, rho, v, B, Gam, K, phi, Pi, A
static constexpr int NG = 3;    // Ghost cells (4th-order FD needs 2, 6th-order KO needs 3)

enum Var { iR = 0, iU, iRho, iV, iB, iGam, iK, iPhi, iPi, iA };

static const double PARITY[NVAR] = {
    -1.0, // R odd
    -1.0, // U odd
    +1.0, // rho even
    -1.0, // v odd
    +1.0, // B even
    +1.0, // Gam even
    +1.0, // K even
    +1.0, // phi even
    +1.0, // Pi even
    +1.0  // A even
};

struct Params {
    double phi_T = 0.1;
    double lam = 20.0;
    double VF = 5e-5;
    double ri = 10.0;
    double rmax = 50.0;
    double l_wall = -1.0; // if <0, use ri/10
    double w = 1.0 / 3.0;
    double ti = 0.5;
    double tmax = 400.0;
    int N = 5000;
    int max_refine = 1; // 1 = uniform, 2/4/8/16/32 = Berger-Oliger AMR
    double cfl = 0.45;
    double ko_eps = 0.01;
    double amr_thresh = 0.05; // refine where |dphi/dr| > thresh * max|dphi/dr|
    int amr_pad = 16;         // buffer cells on each side per level
    int amr_regrid = 20;      // regrid every K coarse steps
    double Gamma_phi = 0.0;   // covariant scalar->fluid damping rate (units H_i=1)
    int slicing = 0;          // 0 = geodesic (A=1), 1 = 1+log (dA/dt = -n_bm * A * (K - K_b))
    double n_bm = 1.0;        // Bona-Masso coefficient for slicing=1
    int fluid_hrsc = 1;
    double c_damp_B = 0.0;    // optional C1 damping on B (default 0.0)
    double c_damp_K = -1.0;   // <0 => auto (6.0 for slicing!=0, 0.0 for slicing==0)
    std::string trace_path = "";       // 1 = conservative WENO5-Z + LLF for fluid (shock-capturing), 0 = centered 4th-order FD
    int init_mode = 0;        // 0 = 2601.21878 Eq (23) compensated, 1 = constraint-solved supercooled wall
    double alpha_sc = -1.0;   // if >0 in init_mode=1, sets VF = rhob * alpha_sc / (1 + alpha_sc)
    double rho_floor = 1e-18;
    double v_cap = 0.9995;
    bool use_thin_wall_init = false;
    bool dump_profile = false;
    std::string profile_path = "";
    bool stop_after_ah = true;
    double post_ah_time = 2.0; // evolve slightly past AH to confirm Type B bifurcation
    std::string tag = "run";
};

struct Result {
    std::string tag;
    std::string outcome; // TypeB, TypeA, Dispersal, Unresolved, Failed
    double t_end = 0.0;
    double t_H = 0.0;
    double t_V = 0.0;
    double tH_over_tV = 0.0;
    double t_sigma = 0.0;
    double delta_tH_pt = 0.0;   // (rho_tot(0) - rho_b) / rho_b at t_H
    double delta_tH_avg = 0.0;  // volume-averaged excess inside wall at t_H
    double t_AH = -1.0;
    double r_AH = -1.0;
    double R_AH = -1.0;
    double M_AH = -1.0;
    double twoM_over_R = -1.0;
    double U_AH = 0.0;
    double Gam_AH = 0.0;
    double min_Gam = 1.0;
    double Theta_m_AH = 0.0;
    double R_max_post = -1.0;
    double M_post = -1.0;
    double M_AH_over_MH = -1.0; // M_AH / (t_H) since M_H = 1/(2H) = t_H in RD
    double H2_norm_end = 0.0;   // 2601.21878 Eq (51b)
    double H2_rel_end = 0.0;    // ||H||_2 / ||M'||_2
    double H2_norm_tH = 0.0;
    double H2_norm_max = 0.0;
    double energy_phi_init = 0.0;
    double energy_phi_end = 0.0;
    double Q_transferred = 0.0; // integrated covariant transfer
    int steps = 0;
    bool hit_tmax = false;
    bool hit_nan = false;
    double phi_center_tH = 0.0;
    double phi_center_end = 0.0;
    double A_min = 1.0;
    double A_max = 1.0;
    double r_wall_tH = -1.0;
    double rho_in_tH = 0.0;
    double rho_out_tH = 0.0;
    double t_throat = -1.0;
    double r_throat = -1.0;
    double M_throat = -1.0;
    double R_throat = -1.0;
    bool bifurcated = false;
    double wall_time_s = 0.0;
};

static inline double potential_V(double phi, const Params& p) {
    double x = phi / p.phi_T;
    double x2 = x * x;
    return (1.0 + p.lam * x2 - (2.0 * p.lam + 4.0) * x2 * x + (p.lam + 3.0) * x2 * x2) * p.VF;
}

static inline double potential_dV(double phi, const Params& p) {
    double x = phi / p.phi_T;
    return (2.0 * p.lam * x - 3.0 * (2.0 * p.lam + 4.0) * x * x + 4.0 * (p.lam + 3.0) * x * x * x) * (p.VF / p.phi_T);
}

static inline double thin_wall_width(const Params& p) {
    return std::sqrt(2.0) * p.phi_T / std::sqrt((p.lam + 6.0) * p.VF);
}

static inline double thin_wall_sigma(const Params& p) {
    return std::pow(p.lam, 1.5) * p.phi_T * std::sqrt(2.0 * p.VF) / (6.0 * (p.lam + 3.0));
}

// FLRW radiation-dominated background with t_i = 0.5, a_i = 1, H_i = 1, w = 1/3
static inline void flrw_bg(double t, double w, double& a, double& H, double& adot, double& K_b, double& rho_b) {
    double alpha = 2.0 / (3.0 * (1.0 + w));
    double ti = alpha;
    a = std::pow(t / ti, alpha);
    H = alpha / t;
    adot = a * H;
    K_b = -3.0 * H;
    rho_b = 3.0 * H * H / (8.0 * M_PI);
}

// A single 1D grid level (stores cell-centered data over [i0, i0+n-1] in level index space)
// Coordinates: r(i) = (i + 0.5) * dr.
struct Level {
    int ref_ratio = 1; // relative to base level
    int i0 = 0;        // global cell index (at this level's spacing) of first interior cell
    int n = 0;         // number of interior cells
    double dr = 0.0;
    double dt = 0.0;
    double t = 0.0;
    // Flat storage: u[v * stride + k], stride = n + 2*NG
    int stride = 0;
    std::vector<double> u, u_prev, u_tmp, k1, k2, k3, k4;

    void alloc(int i0_, int n_, double dr_, int rr_) {
        i0 = i0_;
        n = n_;
        dr = dr_;
        ref_ratio = rr_;
        stride = n + 2 * NG;
        size_t sz = (size_t)NVAR * stride;
        u.assign(sz, 0.0);
        u_prev.assign(sz, 0.0);
        u_tmp.assign(sz, 0.0);
        k1.assign(sz, 0.0);
        k2.assign(sz, 0.0);
        k3.assign(sz, 0.0);
        k4.assign(sz, 0.0);
    }

    inline double& at(std::vector<double>& buf, int v, int j) { return buf[(size_t)v * stride + (j + NG)]; }
    inline double at(const std::vector<double>& buf, int v, int j) const { return buf[(size_t)v * stride + (j + NG)]; }
    inline double r_of(int j) const { return (i0 + j + 0.5) * dr; }
};

// Apply physical boundary conditions on base level (level 0)
static void apply_base_bc(Level& lv, const Params& p, double t) {
    double a, H, adot, Kb, rhob;
    flrw_bg(t, p.w, a, H, adot, Kb, rhob);
    // Inner boundary r=0 (i0 == 0): parity reflection for cell-centered grid
    for (int g = 0; g < NG; ++g) {
        int dst = -1 - g;
        int src = g;
        for (int v = 0; v < NVAR; ++v) {
            lv.at(lv.u, v, dst) = PARITY[v] * lv.at(lv.u, v, src);
        }
    }
    // Outer boundary r=rmax: analytic FLRW pure-radiation true-vacuum solution
    for (int g = 0; g < NG; ++g) {
        int dst = lv.n + g;
        double r = lv.r_of(dst);
        lv.at(lv.u, iR, dst) = a * r;
        lv.at(lv.u, iU, dst) = adot * r;
        lv.at(lv.u, iRho, dst) = rhob;
        lv.at(lv.u, iV, dst) = 0.0;
        lv.at(lv.u, iB, dst) = a;
        lv.at(lv.u, iGam, dst) = 1.0;
        lv.at(lv.u, iK, dst) = Kb;
        lv.at(lv.u, iPhi, dst) = p.phi_T;
        lv.at(lv.u, iPi, dst) = 0.0;
        lv.at(lv.u, iA, dst) = 1.0;
    }
}

static void apply_buf_base_bc(Level& lv, std::vector<double>& buf, const Params& p, double t) {
    double a, H, adot, Kb, rhob;
    flrw_bg(t, p.w, a, H, adot, Kb, rhob);
    for (int g = 0; g < NG; ++g) {
        int dst = -1 - g;
        int src = g;
        for (int v = 0; v < NVAR; ++v) {
            lv.at(buf, v, dst) = PARITY[v] * lv.at(buf, v, src);
        }
    }
    for (int g = 0; g < NG; ++g) {
        int dst = lv.n + g;
        double r = lv.r_of(dst);
        lv.at(buf, iR, dst) = a * r;
        lv.at(buf, iU, dst) = adot * r;
        lv.at(buf, iRho, dst) = rhob;
        lv.at(buf, iV, dst) = 0.0;
        lv.at(buf, iB, dst) = a;
        lv.at(buf, iGam, dst) = 1.0;
        lv.at(buf, iK, dst) = Kb;
        lv.at(buf, iPhi, dst) = p.phi_T;
        lv.at(buf, iPi, dst) = 0.0;
        lv.at(buf, iA, dst) = 1.0;
    }
}

// Interpolate parent cell-centered data (buf_old at t_old, buf_new at t_new) at (r, t_query)
static double sample_parent_cubic(const Level& par, const std::vector<double>& buf_p, int v, double r) {
    double x = r / par.dr - 0.5 - par.i0; // continuous index in parent interior
    int ic = (int)std::floor(x);
    double s = x - ic;
    // Clamp to valid stencil [ic-1 .. ic+2] inside [-NG, par.n+NG-1]
    if (ic - 1 < -NG) ic = -NG + 1;
    if (ic + 2 >= par.n + NG) ic = par.n + NG - 3;
    double y0 = par.at(buf_p, v, ic - 1);
    double y1 = par.at(buf_p, v, ic);
    double y2 = par.at(buf_p, v, ic + 1);
    double y3 = par.at(buf_p, v, ic + 2);
    // Lagrange cubic
    double w0 = -s * (s - 1.0) * (s - 2.0) / 6.0;
    double w1 = (s + 1.0) * (s - 1.0) * (s - 2.0) / 2.0;
    double w2 = -(s + 1.0) * s * (s - 2.0) / 2.0;
    double w3 = (s + 1.0) * s * (s - 1.0) / 6.0;
    return w0 * y0 + w1 * y1 + w2 * y2 + w3 * y3;
}

static void fill_fine_ghosts(Level& fine, std::vector<double>& buf, const Level& par, double t_query, const Params& p) {
    double frac = 0.0;
    double dt_p = par.t - (par.t - par.dt); // par.dt
    if (par.dt > 0.0) {
        frac = (t_query - (par.t - par.dt)) / par.dt;
        if (frac < 0.0) frac = 0.0;
        if (frac > 1.0) frac = 1.0;
    }
    double a, H, adot, Kb, rhob;
    flrw_bg(t_query, p.w, a, H, adot, Kb, rhob);
    int global_max_fine = p.N * fine.ref_ratio;

    auto fill_one = [&](int j) {
        int gi = fine.i0 + j;
        if (gi < 0) {
            int src = -1 - gi - fine.i0; // reflect across r=0
            if (src >= 0 && src < fine.n) {
                for (int v = 0; v < NVAR; ++v) buf[(size_t)v * fine.stride + (j + NG)] = PARITY[v] * buf[(size_t)v * fine.stride + (src + NG)];
            } else {
                double r = -fine.r_of(j);
                for (int v = 0; v < NVAR; ++v) {
                    double v0 = sample_parent_cubic(par, par.u_prev, v, r);
                    double v1 = sample_parent_cubic(par, par.u, v, r);
                    fine.at(buf, v, j) = PARITY[v] * ((1.0 - frac) * v0 + frac * v1);
                }
            }
            return;
        }
        if (gi >= global_max_fine) {
            double r = fine.r_of(j);
            fine.at(buf, iR, j) = a * r;
            fine.at(buf, iU, j) = adot * r;
            fine.at(buf, iRho, j) = rhob;
            fine.at(buf, iV, j) = 0.0;
            fine.at(buf, iB, j) = a;
            fine.at(buf, iGam, j) = 1.0;
            fine.at(buf, iK, j) = Kb;
            fine.at(buf, iPhi, j) = p.phi_T;
            fine.at(buf, iPi, j) = 0.0;
            fine.at(buf, iA, j) = 1.0;
            return;
        }
        double r = fine.r_of(j);
        for (int v = 0; v < NVAR; ++v) {
            double v0 = sample_parent_cubic(par, par.u_prev, v, r);
            double v1 = sample_parent_cubic(par, par.u, v, r);
            fine.at(buf, v, j) = (1.0 - frac) * v0 + frac * v1;
        }
    };

    for (int g = 0; g < NG; ++g) {
        fill_one(-1 - g);
        fill_one(fine.n + g);
    }
}

// WENO5-Z left reconstruction at face j+1/2 from (q_{j-2}, q_{j-1}, q_j, q_{j+1}, q_{j+2})
static inline double weno5z_recon(double qm2, double qm1, double q0, double qp1, double qp2) {
    double p0 = (2.0 * qm2 - 7.0 * qm1 + 11.0 * q0) / 6.0;
    double p1 = (-qm1 + 5.0 * q0 + 2.0 * qp1) / 6.0;
    double p2 = (2.0 * q0 + 5.0 * qp1 - qp2) / 6.0;
    double b0 = (13.0 / 12.0) * (qm2 - 2.0 * qm1 + q0) * (qm2 - 2.0 * qm1 + q0)
              + 0.25 * (qm2 - 4.0 * qm1 + 3.0 * q0) * (qm2 - 4.0 * qm1 + 3.0 * q0);
    double b1 = (13.0 / 12.0) * (qm1 - 2.0 * q0 + qp1) * (qm1 - 2.0 * q0 + qp1)
              + 0.25 * (qm1 - qp1) * (qm1 - qp1);
    double b2 = (13.0 / 12.0) * (q0 - 2.0 * qp1 + qp2) * (q0 - 2.0 * qp1 + qp2)
              + 0.25 * (3.0 * q0 - 4.0 * qp1 + qp2) * (3.0 * q0 - 4.0 * qp1 + qp2);
    double tau5 = std::abs(b0 - b2);
    const double eps = 1e-40;
    double r0 = tau5 / (b0 + eps);
    double r1 = tau5 / (b1 + eps);
    double r2 = tau5 / (b2 + eps);
    double a0 = 0.1 * (1.0 + r0 * r0);
    double a1 = 0.6 * (1.0 + r1 * r1);
    double a2 = 0.3 * (1.0 + r2 * r2);
    double inv_sum = 1.0 / (a0 + a1 + a2);
    return (a0 * p0 + a1 * p1 + a2 * p2) * inv_sum;
}

static inline double minmod(double a, double b) {
    if (a * b <= 0.0) return 0.0;
    return (std::abs(a) < std::abs(b)) ? a : b;
}

static inline void prim_from_cons(double Et, double St, double R, double B, double w, double rho_floor, double v_cap,
                                  double& rho_out, double& v_out) {
    (void)R;
    double vol = std::max(1e-12, B);
    double E = std::max(rho_floor, Et / vol);
    double S = St / vol;
    double xi_max = (1.0 + w) * v_cap / (1.0 + w * v_cap * v_cap);
    double xi = S / E;
    if (xi > xi_max) xi = xi_max;
    if (xi < -xi_max) xi = -xi_max;
    double opw = 1.0 + w;
    double disc = std::max(0.0, opw * opw - 4.0 * w * xi * xi);
    double v = (2.0 * xi) / (opw + std::sqrt(disc));
    if (v > v_cap) v = v_cap;
    if (v < -v_cap) v = -v_cap;
    double rho = E * (1.0 - v * v) / (1.0 + w * v * v);
    if (rho < rho_floor) rho = rho_floor;
    rho_out = rho;
    v_out = v;
}

// Compute RHS of the 10-variable system on a level.
// When p.fluid_hrsc != 0, rhs[iRho] and rhs[iV] store conservative d(R^2 B E_fl)/dt and d(R^2 B S_r_fl)/dt.
static void compute_rhs(const Level& lv, const std::vector<double>& u, std::vector<double>& rhs, double t, const Params& p) {
    const double inv12dr = 1.0 / (12.0 * lv.dr);
    const double inv12dr2 = 1.0 / (12.0 * lv.dr * lv.dr);
    const double invdr = 1.0 / lv.dr;
    const double ko_fac = p.ko_eps / (64.0 * lv.dr);
    const double w = p.w;
    const double cs = std::sqrt(w);
    const int str = lv.stride;
    double a_bg, H_bg, adot_bg, K_bg, rho_bg;
    flrw_bg(t, w, a_bg, H_bg, adot_bg, K_bg, rho_bg);

    const double* pR = &u[(size_t)iR * str + NG];
    const double* pU = &u[(size_t)iU * str + NG];
    const double* pRho = &u[(size_t)iRho * str + NG];
    const double* pV = &u[(size_t)iV * str + NG];
    const double* pB = &u[(size_t)iB * str + NG];
    const double* pGam = &u[(size_t)iGam * str + NG];
    const double* pK = &u[(size_t)iK * str + NG];
    const double* pPhi = &u[(size_t)iPhi * str + NG];
    const double* pPi = &u[(size_t)iPi * str + NG];
    const double* pA = &u[(size_t)iA * str + NG];

    // If HRSC enabled, precompute 5th-order Shu-Osher FD WENO5-Z + LLF fluxes for non-singular
    // Valencia densities Q = (B E_fl, B S_r_fl), F = (A S_r_fl, A P_r_fl) (exact at r=0 with no R^2 volume error).
    std::vector<double> FE_face, FS_face;
    if (p.fluid_hrsc != 0) {
        FE_face.resize(lv.n + 1, 0.0);
        FS_face.resize(lv.n + 1, 0.0);
        const int ntot = lv.n + 2 * NG;
        std::vector<double> QE(ntot), QS(ntot), FE(ntot), FS(ntot), lam_arr(ntot);
        for (int k = -NG; k < lv.n + NG; ++k) {
            double rk = std::max(p.rho_floor, pRho[k]);
            double vk = std::max(-p.v_cap, std::min(p.v_cap, pV[k]));
            double Bk = std::max(1e-12, pB[k]);
            double Ak = (p.slicing == 0) ? 1.0 : std::max(1e-6, pA[k]);
            double v2 = vk * vk;
            double omv2 = 1.0 - v2;
            double Ek = (1.0 + w * v2) / omv2 * rk;
            double Prk = (w + v2) / omv2 * rk;
            double Srk = (1.0 + w) / omv2 * rk * vk;
            int idx = k + NG;
            QE[idx] = Bk * Ek;
            QS[idx] = Bk * Srk;
            FE[idx] = Ak * Srk;
            FS[idx] = Ak * Prk;
            lam_arr[idx] = (Ak / Bk) * (std::abs(vk) + cs) / (1.0 + std::abs(vk) * cs);
        }
        for (int f = 0; f <= lv.n; ++f) {
            int j = f - 1; // face between j and j+1; stencil k = j-2 .. j+3
            double alpha = 0.0;
            for (int m = -2; m <= 3; ++m) alpha = std::max(alpha, lam_arr[j + m + NG]);
            double fpE[5], fmE[5], fpS[5], fmS[5];
            for (int m = 0; m < 5; ++m) {
                int kL = j - 2 + m + NG;
                int kR = j + 3 - m + NG;
                fpE[m] = 0.5 * (FE[kL] + alpha * QE[kL]);
                fmE[m] = 0.5 * (FE[kR] - alpha * QE[kR]);
                fpS[m] = 0.5 * (FS[kL] + alpha * QS[kL]);
                fmS[m] = 0.5 * (FS[kR] - alpha * QS[kR]);
            }
            if (lv.i0 == 0 && f == 0) {
                // Exact parity at r=0: F_E odd => FE_face[0]=0; F_S even => fmS = fpS
                FE_face[0] = 0.0;
                FS_face[0] = weno5z_recon(fpS[0], fpS[1], fpS[2], fpS[3], fpS[4])
                           + weno5z_recon(fmS[0], fmS[1], fmS[2], fmS[3], fmS[4]);
            } else {
                FE_face[f] = weno5z_recon(fpE[0], fpE[1], fpE[2], fpE[3], fpE[4])
                           + weno5z_recon(fmE[0], fmE[1], fmE[2], fmE[3], fmE[4]);
                FS_face[f] = weno5z_recon(fpS[0], fpS[1], fpS[2], fpS[3], fpS[4])
                           + weno5z_recon(fmS[0], fmS[1], fmS[2], fmS[3], fmS[4]);
            }
        }
    }

    for (int j = 0; j < lv.n; ++j) {
        double R = pR[j];
        if (R < 1e-14) R = 1e-14;
        double U = pU[j];
        double rho = pRho[j];
        if (rho < p.rho_floor) rho = p.rho_floor;
        double v = pV[j];
        if (v > p.v_cap) v = p.v_cap;
        if (v < -p.v_cap) v = -p.v_cap;
        double B = pB[j];
        if (B < 1e-12) B = 1e-12;
        double Gam = pGam[j];
        double K = pK[j];
        double phi = pPhi[j];
        double Pi = pPi[j];
        double A = (p.slicing == 0) ? 1.0 : std::max(pA[j], 1e-6);

        // 4th-order first derivatives
        double dR = (-pR[j + 2] + 8.0 * pR[j + 1] - 8.0 * pR[j - 1] + pR[j - 2]) * inv12dr;
        double dU = (-pU[j + 2] + 8.0 * pU[j + 1] - 8.0 * pU[j - 1] + pU[j - 2]) * inv12dr;
        double dB = (-pB[j + 2] + 8.0 * pB[j + 1] - 8.0 * pB[j - 1] + pB[j - 2]) * inv12dr;
        double drho = (-pRho[j + 2] + 8.0 * pRho[j + 1] - 8.0 * pRho[j - 1] + pRho[j - 2]) * inv12dr;
        double dv = (-pV[j + 2] + 8.0 * pV[j + 1] - 8.0 * pV[j - 1] + pV[j - 2]) * inv12dr;
        double dphi = (-pPhi[j + 2] + 8.0 * pPhi[j + 1] - 8.0 * pPhi[j - 1] + pPhi[j - 2]) * inv12dr;
        double ddphi = (-pPhi[j + 2] + 16.0 * pPhi[j + 1] - 30.0 * pPhi[j] + 16.0 * pPhi[j - 1] - pPhi[j - 2]) * inv12dr2;
        double dA = 0.0, ddA = 0.0;
        if (p.slicing != 0) {
            dA = (-pA[j + 2] + 8.0 * pA[j + 1] - 8.0 * pA[j - 1] + pA[j - 2]) * inv12dr;
            ddA = (-pA[j + 2] + 16.0 * pA[j + 1] - 30.0 * pA[j] + 16.0 * pA[j - 1] - pA[j - 2]) * inv12dr2;
        }

        double Phir = dphi / B;
        double v2 = v * v;
        double omv2 = 1.0 - v2;
        double omwv2 = 1.0 - w * v2;
        double invB = 1.0 / B;
        double invR = 1.0 / R;

        double Vf = potential_V(phi, p);
        double dVf = potential_dV(phi, p);

        // Total stress-energy in Eulerian orthonormal basis (n, e_1, e_2, e_3)
        double E_fl = (1.0 + w * v2) / omv2 * rho;
        double Pr_fl = (w + v2) / omv2 * rho;
        double Pt_fl = w * rho;
        double Sr_fl = (1.0 + w) / omv2 * rho * v;

        double E_sc = 0.5 * Pi * Pi + 0.5 * Phir * Phir + Vf;
        double Pr_sc = 0.5 * Pi * Pi + 0.5 * Phir * Phir - Vf;
        double Pt_sc = 0.5 * Pi * Pi - 0.5 * Phir * Phir - Vf;
        double Sr_sc = -Pi * Phir;

        double E_tot = E_fl + E_sc;
        double Pr_tot = Pr_fl + Pr_sc;
        double Pt_tot = Pt_fl + Pt_sc;
        double Sr_tot = Sr_fl + Sr_sc;

        // Covariant energy-momentum transfer in (-,+,+,+):
        // Q_nu = -Gamma_phi (u.dphi) d_nu phi; nabla^mu T^(sc)_mu_nu = -Q_nu, nabla^mu T^(fl)_mu_nu = +Q_nu
        // (so fluid gains energy +qE = -Q_0 = +Gamma_phi (u.dphi) Pi in rest frame for Gamma_phi > 0).
        double qE = 0.0, qr = 0.0, dphi_u = 0.0;
        if (p.Gamma_phi > 0.0) {
            double gam_v = 1.0 / std::sqrt(omv2);
            dphi_u = gam_v * (Pi + v * Phir);
            qE = p.Gamma_phi * dphi_u * Pi;
            qr = -p.Gamma_phi * dphi_u * Phir;
        }

        double K2UR = K + 2.0 * U * invR;
        double a_r = dA / (A * B); // A'/(AB)

        // Metric evolution (checked against 2601.21878 Eqs. 18a-18i for A=1, Gamma_phi=0)
        double rhsR = A * U;
        double rhsU = -A * (0.5 * (1.0 + U * U - Gam * Gam) * invR + 4.0 * M_PI * R * Pr_tot) + Gam * dA * invB;
        // Smooth outer-boundary taper for constraint damping (zero in last 8 cells of base grid)
        double r_cur = lv.r_of(j);
        double outer_w = (r_cur < 0.9 * p.rmax) ? 1.0 : std::max(0.0, (p.rmax - r_cur) / (0.1 * p.rmax));
        double C1_res = dR - B * Gam;
        double C2_res = dU + B * Gam * K2UR - 4.0 * M_PI * B * R * Sr_tot;
        double eff_kB = p.c_damp_B;
        double eff_kK = (p.c_damp_K >= 0.0) ? p.c_damp_K : ((p.slicing != 0) ? 6.0 : 0.0);
        double a_t = std::min(1.0, std::max(0.0, A));
        double dK_loc = K - K_bg;
        double core_w = (p.slicing == 0) ? 1.0 : (a_t * a_t * a_t * a_t / (1.0 + 0.04 * dK_loc * dK_loc));
        double dB_damp = outer_w * core_w * eff_kB * A * Gam * C1_res;
        double rhsB = -A * B * K2UR + dB_damp;
        double rhsGam = 4.0 * M_PI * A * R * Sr_tot + U * dA * invB;
        double lapA = (p.slicing == 0) ? 0.0 : (ddA + (2.0 * dR * invR - dB * invB) * dA) * (invB * invB);
        double rhsK = -lapA + A * (K2UR * K2UR + 2.0 * (U * invR) * (U * invR) + 4.0 * M_PI * (E_tot + Pr_tot + 2.0 * Pt_tot))
                    - outer_w * core_w * eff_kK * A * (Gam * invB) * C2_res;

        // Fluid evolution
        double rhsRho = 0.0, rhsV = 0.0;
        if (p.fluid_hrsc != 0) {
            double AB = A * B;
            double SE = AB * (K2UR * Pr_fl - 2.0 * U * invR * (E_fl + Pt_fl) - 2.0 * Gam * invR * Sr_fl - Sr_fl * a_r + qE) + dB_damp * E_fl;
            double SS = AB * (K * Sr_fl - 2.0 * Gam * invR * (v * Sr_fl) - E_fl * a_r + qr) + dB_damp * Sr_fl;
            rhsRho = -(FE_face[j + 1] - FE_face[j]) * invdr + SE;
            rhsV   = -(FS_face[j + 1] - FS_face[j]) * invdr + SS;
        } else {
            // Original 4th-order centered primitive FD (SymPy-verified generalization for A != 1 and (qE, qr))
            double Dt_rho = (1.0 + w) * rho / omwv2 * (-v2 * K2UR + K - 2.0 * v * Gam * invR - dv * invB)
                          - (1.0 - w) / omwv2 * drho * v * invB;
            double Dt_v = omv2 * v / omwv2 * (K2UR - w * K + 2.0 * w * v * Gam * invR)
                        - omv2 * omv2 * w / ((1.0 + w) * omwv2) * (drho / rho) * invB
                        - (1.0 - w) / omwv2 * dv * v * invB;
            if (p.slicing != 0) {
                double sE_a = 2.0 * Sr_fl * a_r;
                double sM_a = (E_fl + Pr_fl) * a_r;
                double qE_tot = qE - sE_a;
                double qr_tot = qr - sM_a;
                double dEdr = (1.0 + w * v2) / omv2;
                double dEdv = 2.0 * (1.0 + w) * rho * v / (omv2 * omv2);
                double dSdr = (1.0 + w) * v / omv2;
                double dSdv = (1.0 + w) * rho * (1.0 + v2) / (omv2 * omv2);
                double det = dEdr * dSdv - dEdv * dSdr;
                Dt_rho += (dSdv * qE_tot - dEdv * qr_tot) / det;
                Dt_v   += (-dSdr * qE_tot + dEdr * qr_tot) / det;
            } else if (p.Gamma_phi > 0.0) {
                double dEdr = (1.0 + w * v2) / omv2;
                double dEdv = 2.0 * (1.0 + w) * rho * v / (omv2 * omv2);
                double dSdr = (1.0 + w) * v / omv2;
                double dSdv = (1.0 + w) * rho * (1.0 + v2) / (omv2 * omv2);
                double det = dEdr * dSdv - dEdv * dSdr;
                Dt_rho += (dSdv * qE - dEdv * qr) / det;
                Dt_v   += (-dSdr * qE + dEdr * qr) / det;
            }
            rhsRho = A * Dt_rho;
            rhsV = A * Dt_v;
        }

        // Scalar field evolution
        double rhsPhi = A * Pi;
        double lapPhi = (ddphi + (2.0 * dR * invR - dB * invB) * dphi) * (invB * invB);
        double rhsPi = A * (K * Pi + lapPhi + a_r * Phir - dVf - p.Gamma_phi * dphi_u);

        // Slicing equation
        double rhsA = (p.slicing == 0) ? 0.0 : (-p.n_bm * A * (K - K_bg));

        // 6th-order Kreiss-Oliger dissipation (omitted on fluid when HRSC LLF is active)
        auto ko = [&](const double* ptr) {
            return ko_fac * (ptr[j + 3] - 6.0 * ptr[j + 2] + 15.0 * ptr[j + 1] - 20.0 * ptr[j]
                           + 15.0 * ptr[j - 1] - 6.0 * ptr[j - 2] + ptr[j - 3]);
        };

        rhs[(size_t)iR * str + (j + NG)] = rhsR + ko(pR);
        rhs[(size_t)iU * str + (j + NG)] = rhsU + ko(pU);
        rhs[(size_t)iRho * str + (j + NG)] = rhsRho + ((p.fluid_hrsc != 0) ? 0.0 : ko(pRho));
        rhs[(size_t)iV * str + (j + NG)] = rhsV + ((p.fluid_hrsc != 0) ? 0.0 : ko(pV));
        rhs[(size_t)iB * str + (j + NG)] = rhsB + ko(pB);
        rhs[(size_t)iGam * str + (j + NG)] = rhsGam + ko(pGam);
        rhs[(size_t)iK * str + (j + NG)] = rhsK + ko(pK);
        rhs[(size_t)iPhi * str + (j + NG)] = rhsPhi + ko(pPhi);
        rhs[(size_t)iPi * str + (j + NG)] = rhsPi + ko(pPi);
        rhs[(size_t)iA * str + (j + NG)] = rhsA + ((p.slicing == 0) ? 0.0 : ko(pA));
    }
}

static void init_base_level(Level& lv, const Params& p) {
    double dr = p.rmax / p.N;
    lv.alloc(0, p.N, dr, 1);
    lv.t = p.ti;
    lv.dt = p.cfl * dr;
    double l_w = (p.l_wall > 0.0) ? p.l_wall : (p.ri / 10.0);
    double rhob = 3.0 / (8.0 * M_PI);
    double VF_use = (p.init_mode == 1 && p.alpha_sc > 0.0) ? (rhob * p.alpha_sc / (1.0 + p.alpha_sc)) : p.VF;
    Params p_eff = p;
    p_eff.VF = VF_use;

    // For init_mode=1, integrate exact Hamiltonian constraint d(Gam^2)/dr = (1 + 3r^2 - Gam^2)/r - 8 pi r Gam E_tot(r)
    std::vector<double> gam_init(lv.n, 1.0);
    if (p.init_mode == 1) {
        double rho_pre = std::max(p.rho_floor, rhob - VF_use);
        auto E_of_r = [&](double r) {
            double th = std::tanh((r - p.ri) / l_w);
            double phi = 0.5 * p_eff.phi_T * (1.0 + th);
            double dphi = 0.5 * p_eff.phi_T * (1.0 - th * th) / l_w;
            double rho_fl = rho_pre + (rhob - rho_pre) * 0.5 * (1.0 + th);
            return rho_fl + 0.5 * dphi * dphi + potential_V(phi, p_eff);
        };
        auto rhs_y = [&](double r, double y) {
            if (r < 1e-10) return 0.0;
            double gm = std::sqrt(std::max(1e-12, y));
            return (1.0 + 3.0 * r * r - y) / r - 8.0 * M_PI * r * gm * E_of_r(r);
        };
        double r_cur = 0.0, y_cur = 1.0;
        for (int j = 0; j < lv.n; ++j) {
            double r_tgt = lv.r_of(j);
            int nsub = 4;
            double h = (r_tgt - r_cur) / nsub;
            for (int s = 0; s < nsub; ++s) {
                double rc = r_cur + s * h;
                if (rc < 1e-12) {
                    // Taylor around r=0: y = 1 - (8pi/3)*(E(0) - rhob)*r^2
                    y_cur = 1.0 - (8.0 * M_PI / 3.0) * (E_of_r(h) - rhob) * h * h;
                } else {
                    double k1 = rhs_y(rc, y_cur);
                    double k2 = rhs_y(rc + 0.5 * h, y_cur + 0.5 * h * k1);
                    double k3 = rhs_y(rc + 0.5 * h, y_cur + 0.5 * h * k2);
                    double k4 = rhs_y(rc + h, y_cur + h * k3);
                    y_cur += (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
                }
                if (y_cur < 1e-6) y_cur = 1e-6;
            }
            r_cur = r_tgt;
            gam_init[j] = std::sqrt(y_cur);
        }
    }

    for (int j = 0; j < lv.n; ++j) {
        double r = lv.r_of(j);
        double th = std::tanh((r - p.ri) / l_w);
        double phi = 0.5 * p_eff.phi_T * (1.0 + th);
        double sech2 = 1.0 - th * th;
        double dphi = 0.5 * p_eff.phi_T * sech2 / l_w;
        double Vf = potential_V(phi, p_eff);
        double rho = 0.0, Gam = 1.0, K = -3.0;
        if (p.init_mode == 1) {
            double rho_pre = std::max(p.rho_floor, rhob - VF_use);
            rho = rho_pre + (rhob - rho_pre) * 0.5 * (1.0 + th);
            Gam = gam_init[j];
            K = -2.0 - 1.0 / Gam; // exact momentum constraint for S_r=0, B=1, U=r, R=r
        } else {
            rho = rhob - 0.5 * dphi * dphi - Vf;
            if (rho < p.rho_floor) rho = p.rho_floor;
        }
        lv.at(lv.u, iR, j) = r;
        lv.at(lv.u, iU, j) = r;
        lv.at(lv.u, iRho, j) = rho;
        lv.at(lv.u, iV, j) = 0.0;
        lv.at(lv.u, iB, j) = 1.0;
        lv.at(lv.u, iGam, j) = Gam;
        lv.at(lv.u, iK, j) = K;
        lv.at(lv.u, iPhi, j) = phi;
        lv.at(lv.u, iPi, j) = 0.0;
        lv.at(lv.u, iA, j) = 1.0;
    }
    apply_base_bc(lv, p, lv.t);
    lv.u_prev = lv.u;
}

// Compute composite level diagnostics (constraint norm H2 from Eq. 51b, horizon check, delta(t_H))
struct Diag {
    double H2_norm = 0.0;
    double H2_rel = 0.0;
    bool has_ah = false;
    bool has_throat = false;
    double r_AH = -1.0, R_AH = -1.0, M_AH = -1.0, U_AH = 0.0, Gam_AH = 0.0, Theta_m_AH = 0.0;
    double min_Gam = 1.0, r_throat = -1.0, R_throat = -1.0, M_throat = -1.0;
    double A_min = 1.0, A_max = 1.0;
    double E_phi_tot = 0.0;
    double Q_rate = 0.0;
    double rho_in = 0.0, rho_out = 0.0, r_wall = 0.0;
    double delta_avg = 0.0;
    double phi_0 = 0.0;
    double max_rho_tot = 0.0;
};

static Diag compute_diag(const std::vector<Level>& levels, const Params& p, double t) {
    Diag d;
    const Level& base = levels[0];
    double inv12dr = 1.0 / (12.0 * base.dr);
    double a_bg, H_bg, adot_bg, K_bg, rho_bg;
    flrw_bg(t, p.w, a_bg, H_bg, adot_bg, K_bg, rho_bg);

    // Construct composite profile on base grid (restrict fine levels into scratch copy)
    std::vector<double> u = base.u;
    for (size_t li = 1; li < levels.size(); ++li) {
        const Level& fl = levels[li];
        int rr = fl.ref_ratio;
        int j_start = fl.i0 / rr;
        int j_end = (fl.i0 + fl.n) / rr;
        if (j_start < 0) j_start = 0;
        if (j_end > base.n) j_end = base.n;
        for (int jb = j_start; jb < j_end; ++jb) {
            int f_beg = jb * rr - fl.i0;
            if (f_beg < 0 || f_beg + rr > fl.n) continue;
            for (int v = 0; v < NVAR; ++v) {
                double sum = 0.0;
                for (int q = 0; q < rr; ++q) sum += fl.at(fl.u, v, f_beg + q);
                u[(size_t)v * base.stride + (jb + NG)] = sum / rr;
            }
        }
    }
    // Refill ghost cells on u copy
    Level tmp_lv;
    tmp_lv.i0 = base.i0; tmp_lv.n = base.n; tmp_lv.dr = base.dr; tmp_lv.stride = base.stride;
    apply_buf_base_bc(tmp_lv, u, p, t);

    int str = base.stride;
    const double* pR = &u[(size_t)iR * str + NG];
    const double* pU = &u[(size_t)iU * str + NG];
    const double* pRho = &u[(size_t)iRho * str + NG];
    const double* pV = &u[(size_t)iV * str + NG];
    const double* pB = &u[(size_t)iB * str + NG];
    const double* pGam = &u[(size_t)iGam * str + NG];
    const double* pPhi = &u[(size_t)iPhi * str + NG];
    const double* pPi = &u[(size_t)iPi * str + NG];
    const double* pA = &u[(size_t)iA * str + NG];

    // Wall radius = point where phi crosses 0.5 * phi_T (innermost)
    d.r_wall = 0.0;
    bool found_wall = false;
    double sum_H2 = 0.0, sum_Mp2 = 0.0;
    double sum_excess = 0.0, sum_vol = 0.0;
    double E_phi = 0.0, Q_rt = 0.0;
    double prev_Tp = 1e99;

    // Precompute M(j)
    std::vector<double> M_arr(base.n + 2 * NG, 0.0);
    for (int j = -NG; j < base.n + NG; ++j) {
        double R = pR[j], U = pU[j], Gam = pGam[j];
        M_arr[j + NG] = 0.5 * R * (1.0 + U * U - Gam * Gam);
    }

    d.phi_0 = pPhi[0];
    d.rho_out = rho_bg;
    d.rho_in = (1.0 + p.w * pV[0] * pV[0]) / (1.0 - pV[0] * pV[0]) * pRho[0]
             + 0.5 * pPi[0] * pPi[0] + potential_V(pPhi[0], p);

    for (int j = 0; j < base.n; ++j) {
        double r = base.r_of(j);
        double R = pR[j];
        double U = pU[j];
        double Gam = pGam[j];
        double B = pB[j];
        double A = (p.slicing == 0) ? 1.0 : pA[j];
        double rho = std::max(pRho[j], p.rho_floor);
        double v = std::max(-p.v_cap, std::min(p.v_cap, pV[j]));
        double phi = pPhi[j];
        double Pi = pPi[j];
        double dphi = (-pPhi[j + 2] + 8.0 * pPhi[j + 1] - 8.0 * pPhi[j - 1] + pPhi[j - 2]) * inv12dr;
        double Phir = dphi / B;
        double E_fl = (1.0 + p.w * v * v) / (1.0 - v * v) * rho;
        double Sr_fl = (1.0 + p.w) / (1.0 - v * v) * rho * v;
        double E_sc = 0.5 * Pi * Pi + 0.5 * Phir * Phir + potential_V(phi, p);
        double Sr_sc = -Pi * Phir;
        double E_tot = E_fl + E_sc;
        double Sr_tot = Sr_fl + Sr_sc;

        if (E_tot > d.max_rho_tot) d.max_rho_tot = E_tot;
        if (A < d.A_min) d.A_min = A;
        if (A > d.A_max) d.A_max = A;

        double dM = (-M_arr[j + 2 + NG] + 8.0 * M_arr[j + 1 + NG] - 8.0 * M_arr[j - 1 + NG] + M_arr[j - 2 + NG]) * inv12dr;
        double Mp_rhs = 4.0 * M_PI * R * R * B * (Gam * E_tot + U * Sr_tot);
        double H_res = dM - Mp_rhs;
        sum_H2 += H_res * H_res;
        sum_Mp2 += Mp_rhs * Mp_rhs;

        double dV = 4.0 * M_PI * R * R * B * base.dr;
        E_phi += E_sc * dV;
        if (p.Gamma_phi > 0.0) {
            double dphi_u = (Pi + v * Phir) / std::sqrt(1.0 - v * v);
            Q_rt += p.Gamma_phi * dphi_u * dphi_u * A * dV;
        }

        if (!found_wall && j > 0 && pPhi[j - 1] <= 0.5 * p.phi_T && phi >= 0.5 * p.phi_T) {
            double frac = (0.5 * p.phi_T - pPhi[j - 1]) / std::max(1e-30, phi - pPhi[j - 1]);
            d.r_wall = base.r_of(j - 1) + frac * base.dr;
            found_wall = true;
        }
        if (!found_wall) {
            sum_excess += (E_tot - rho_bg) * dV;
            sum_vol += dV;
        }

        if (Gam < d.min_Gam) {
            d.min_Gam = Gam;
            d.r_throat = r;
            d.R_throat = R;
            d.M_throat = M_arr[j + NG];
        }
        if (j > 0 && pGam[j - 1] > 0.0 && Gam <= 0.0) {
            d.has_throat = true;
        }

        double Tp = (R > 1e-12) ? (std::sqrt(2.0) / R) * (U + Gam) : 1e99;
        double Tm = (R > 1e-12) ? (std::sqrt(2.0) / R) * (U - Gam) : -1e99;
        // Detect black-hole apparent / bifurcating trapping horizon: Theta+ <= 0 (outermost first occurrence)
        if (Tp <= 0.0 && !d.has_ah && j > 0 && R > 1e-8) {
            double frac = (prev_Tp > 0.0 && prev_Tp > Tp) ? prev_Tp / (prev_Tp - Tp) : 0.5;
            d.has_ah = true;
            d.r_AH = base.r_of(j - 1) + frac * base.dr;
            d.R_AH = pR[j - 1] + frac * (R - pR[j - 1]);
            d.U_AH = pU[j - 1] + frac * (U - pU[j - 1]);
            d.Gam_AH = pGam[j - 1] + frac * (Gam - pGam[j - 1]);
            d.M_AH = 0.5 * d.R_AH * (1.0 + d.U_AH * d.U_AH - d.Gam_AH * d.Gam_AH);
            d.Theta_m_AH = (std::sqrt(2.0) / d.R_AH) * (d.U_AH - d.Gam_AH);
        }
        prev_Tp = Tp;
    }

    // Eq. (51b) of 2601.21878: (1/N)*sqrt(sum |H_i|^2) — note: they wrote 1/N * sqrt(sum), we also report relative L2!
    d.H2_norm = std::sqrt(sum_H2) / base.n;
    d.H2_rel = (sum_Mp2 > 0.0) ? std::sqrt(sum_H2 / sum_Mp2) : 0.0;
    d.E_phi_tot = E_phi;
    d.Q_rate = Q_rt;
    d.delta_avg = (sum_vol > 0.0) ? (sum_excess / (sum_vol * rho_bg)) : 0.0;

    // Also scan fine levels directly for sharper AH/throat detection
    for (size_t li = 1; li < levels.size(); ++li) {
        const Level& fl = levels[li];
        double fprev = 1e99;
        for (int j = 0; j < fl.n; ++j) {
            double R = fl.at(fl.u, iR, j);
            double U = fl.at(fl.u, iU, j);
            double Gam = fl.at(fl.u, iGam, j);
            if (Gam < d.min_Gam) {
                d.min_Gam = Gam;
                d.r_throat = fl.r_of(j);
                d.R_throat = R;
                d.M_throat = 0.5 * R * (1.0 + U * U - Gam * Gam);
            }
            if (j > 0 && fl.at(fl.u, iGam, j - 1) > 0.0 && Gam <= 0.0) d.has_throat = true;
            double Tp = (R > 1e-12) ? (std::sqrt(2.0) / R) * (U + Gam) : 1e99;
            if (Tp <= 0.0 && !d.has_ah && j > 0 && R > 1e-8) {
                double frac = (fprev > 0.0 && fprev > Tp) ? fprev / (fprev - Tp) : 0.5;
                d.has_ah = true;
                d.r_AH = fl.r_of(j - 1) + frac * fl.dr;
                d.R_AH = fl.at(fl.u, iR, j - 1) + frac * (R - fl.at(fl.u, iR, j - 1));
                d.U_AH = fl.at(fl.u, iU, j - 1) + frac * (U - fl.at(fl.u, iU, j - 1));
                d.Gam_AH = fl.at(fl.u, iGam, j - 1) + frac * (Gam - fl.at(fl.u, iGam, j - 1));
                d.M_AH = 0.5 * d.R_AH * (1.0 + d.U_AH * d.U_AH - d.Gam_AH * d.Gam_AH);
                d.Theta_m_AH = (std::sqrt(2.0) / d.R_AH) * (d.U_AH - d.Gam_AH);
            }
            fprev = Tp;
        }
    }
    return d;
}

// Regrid fine levels based on |dphi/dr| indicator on parent level
static void regrid(std::vector<Level>& levels, const Params& p) {
    int max_lv = 0;
    int rr = 1;
    while (rr < p.max_refine) { rr *= 2; max_lv++; }
    if (max_lv == 0) return;

    // Ensure levels array has size max_lv+1
    if ((int)levels.size() < max_lv + 1) levels.resize(max_lv + 1);

    for (int li = 1; li <= max_lv; ++li) {
        const Level& par = levels[li - 1];
        if (par.n == 0) { levels[li].n = 0; continue; }
        double max_grad = 0.0;
        std::vector<double> grad(par.n, 0.0);
        for (int j = 0; j < par.n; ++j) {
            double g = std::abs(par.at(par.u, iPhi, j + 1) - par.at(par.u, iPhi, j - 1)) / (2.0 * par.dr);
            grad[j] = g;
            if (g > max_grad) max_grad = g;
        }
        int jmin = par.n, jmax = -1;
        double thr = p.amr_thresh * max_grad;
        if (max_grad > 1e-8) {
            for (int j = 0; j < par.n; ++j) {
                if (grad[j] >= thr) {
                    if (j < jmin) jmin = j;
                    if (j > jmax) jmax = j;
                }
            }
        }
        if (jmax < jmin) {
            levels[li].n = 0;
            continue;
        }
        int pad = p.amr_pad;
        int p0 = std::max(0, jmin - pad);
        if (par.i0 == 0 && p0 < 32) p0 = 0;
        int p1 = std::min(par.n - 1, jmax + pad);
        int new_i0 = 2 * (par.i0 + p0);
        int new_n = 2 * (p1 - p0 + 1);
        int new_rr = par.ref_ratio * 2;
        double new_dr = par.dr * 0.5;

        Level old = std::move(levels[li]);
        levels[li].alloc(new_i0, new_n, new_dr, new_rr);
        levels[li].t = par.t;
        levels[li].dt = par.dt * 0.5;

        for (int j = 0; j < new_n; ++j) {
            int gi = new_i0 + j;
            if (old.n > 0 && gi >= old.i0 && gi < old.i0 + old.n) {
                int oj = gi - old.i0;
                for (int v = 0; v < NVAR; ++v) levels[li].at(levels[li].u, v, j) = old.at(old.u, v, oj);
            } else {
                double r = levels[li].r_of(j);
                for (int v = 0; v < NVAR; ++v) levels[li].at(levels[li].u, v, j) = sample_parent_cubic(par, par.u, v, r);
            }
        }
        fill_fine_ghosts(levels[li], levels[li].u, par, levels[li].t, p);
        levels[li].u_prev = levels[li].u;
    }
}

static void rk4_step_level(Level& lv, const Level* par, const Params& p) {
    lv.u_prev = lv.u;
    double t0 = lv.t;
    double dt = lv.dt;
    auto apply_bc = [&](std::vector<double>& buf, double tq) {
        if (par == nullptr) apply_buf_base_bc(lv, buf, p, tq);
        else fill_fine_ghosts(lv, buf, *par, tq, p);
    };

    // For conservative HRSC fluid, cache initial conserved (Et0, St0) = (R^2 B E_fl, R^2 B S_r_fl)
    std::vector<double> Et0, St0;
    if (p.fluid_hrsc != 0) {
        Et0.resize(lv.n);
        St0.resize(lv.n);
        for (int j = 0; j < lv.n; ++j) {
            double B = std::max(1e-12, lv.at(lv.u, iB, j));
            double rho = std::max(p.rho_floor, lv.at(lv.u, iRho, j));
            double v = std::max(-p.v_cap, std::min(p.v_cap, lv.at(lv.u, iV, j)));
            double vol = B;
            Et0[j] = vol * (1.0 + p.w * v * v) / (1.0 - v * v) * rho;
            St0[j] = vol * (1.0 + p.w) / (1.0 - v * v) * rho * v;
        }
    }

    auto update_stage = [&](std::vector<double>& dst, const std::vector<double>& k, double fac) {
        for (int v = 0; v < NVAR; ++v) {
            if (p.fluid_hrsc != 0 && (v == iRho || v == iV)) continue;
            for (int j = 0; j < lv.n; ++j) {
                dst[(size_t)v * lv.stride + (j + NG)] = lv.u[(size_t)v * lv.stride + (j + NG)] + fac * k[(size_t)v * lv.stride + (j + NG)];
            }
        }
        if (p.fluid_hrsc != 0) {
            for (int j = 0; j < lv.n; ++j) {
                double R = std::max(1e-14, lv.at(dst, iR, j));
                double B = std::max(1e-12, lv.at(dst, iB, j));
                double Et = Et0[j] + fac * lv.at(k, iRho, j);
                double St = St0[j] + fac * lv.at(k, iV, j);
                double rho, vv;
                prim_from_cons(Et, St, R, B, p.w, p.rho_floor, p.v_cap, rho, vv);
                lv.at(dst, iRho, j) = rho;
                lv.at(dst, iV, j) = vv;
            }
        }
    };

    apply_bc(lv.u, t0);
    compute_rhs(lv, lv.u, lv.k1, t0, p);

    update_stage(lv.u_tmp, lv.k1, 0.5 * dt);
    apply_bc(lv.u_tmp, t0 + 0.5 * dt);
    compute_rhs(lv, lv.u_tmp, lv.k2, t0 + 0.5 * dt, p);

    update_stage(lv.u_tmp, lv.k2, 0.5 * dt);
    apply_bc(lv.u_tmp, t0 + 0.5 * dt);
    compute_rhs(lv, lv.u_tmp, lv.k3, t0 + 0.5 * dt, p);

    update_stage(lv.u_tmp, lv.k3, dt);
    apply_bc(lv.u_tmp, t0 + dt);
    compute_rhs(lv, lv.u_tmp, lv.k4, t0 + dt, p);

    for (int v = 0; v < NVAR; ++v) {
        if (p.fluid_hrsc != 0 && (v == iRho || v == iV)) continue;
        for (int j = 0; j < lv.n; ++j) {
            size_t idx = (size_t)v * lv.stride + (j + NG);
            lv.u[idx] += (dt / 6.0) * (lv.k1[idx] + 2.0 * lv.k2[idx] + 2.0 * lv.k3[idx] + lv.k4[idx]);
        }
    }
    if (p.fluid_hrsc != 0) {
        for (int j = 0; j < lv.n; ++j) {
            double R = std::max(1e-14, lv.at(lv.u, iR, j));
            double B = std::max(1e-12, lv.at(lv.u, iB, j));
            size_t idxE = (size_t)iRho * lv.stride + (j + NG);
            size_t idxS = (size_t)iV * lv.stride + (j + NG);
            double Et = Et0[j] + (dt / 6.0) * (lv.k1[idxE] + 2.0 * lv.k2[idxE] + 2.0 * lv.k3[idxE] + lv.k4[idxE]);
            double St = St0[j] + (dt / 6.0) * (lv.k1[idxS] + 2.0 * lv.k2[idxS] + 2.0 * lv.k3[idxS] + lv.k4[idxS]);
            double rho, vv;
            prim_from_cons(Et, St, R, B, p.w, p.rho_floor, p.v_cap, rho, vv);
            lv.at(lv.u, iRho, j) = rho;
            lv.at(lv.u, iV, j) = vv;
        }
    }

    // Enforce safe bounds on rho, v, B, A
    for (int j = 0; j < lv.n; ++j) {
        double& rho = lv.at(lv.u, iRho, j);
        if (rho < p.rho_floor) rho = p.rho_floor;
        double& v = lv.at(lv.u, iV, j);
        if (v > p.v_cap) v = p.v_cap;
        if (v < -p.v_cap) v = -p.v_cap;
        double& B = lv.at(lv.u, iB, j);
        if (B < 1e-12) B = 1e-12;
        if (p.slicing != 0) {
            double& A = lv.at(lv.u, iA, j);
            if (A < 1e-6) A = 1e-6;
        } else {
            lv.at(lv.u, iA, j) = 1.0;
        }
    }
    lv.t = t0 + dt;
    apply_bc(lv.u, lv.t);
}

static void restrict_to_parent(const Level& fine, Level& par) {
    if (fine.n == 0) return;
    // Only restrict interior cells away from fine boundary buffer (leave 4 parent cells buffer)
    int j0 = (fine.i0 - 2 * par.i0) / 2;
    int j1 = (fine.i0 + fine.n - 2 * par.i0) / 2;
    int jb_start = (fine.i0 == 0 && par.i0 == 0) ? 0 : std::max(0, j0 + 2);
    int jb_end = std::min(par.n, j1 - 2);
    for (int jb = jb_start; jb < jb_end; ++jb) {
        int jf = 2 * (par.i0 + jb) - fine.i0;
        if (jf < 0 || jf + 1 >= fine.n) continue;
        for (int v = 0; v < NVAR; ++v) {
            par.at(par.u, v, jb) = 0.5 * (fine.at(fine.u, v, jf) + fine.at(fine.u, v, jf + 1));
        }
    }
}

static void advance_recursive(std::vector<Level>& levels, int li, const Params& p) {
    const Level* par = (li > 0) ? &levels[li - 1] : nullptr;
    rk4_step_level(levels[li], par, p);
    if (li + 1 < (int)levels.size() && levels[li + 1].n > 0) {
        advance_recursive(levels, li + 1, p);
        advance_recursive(levels, li + 1, p);
        restrict_to_parent(levels[li + 1], levels[li]);
        if (par == nullptr) apply_base_bc(levels[li], p, levels[li].t);
        else fill_fine_ghosts(levels[li], levels[li].u, *par, levels[li].t, p);
    }
}

static Result run_sim(const Params& p_in) {
    Params p = p_in;
    if (p.init_mode == 1 && p.alpha_sc > 0.0) p.VF = (3.0 / (8.0 * M_PI)) * p.alpha_sc / (1.0 + p.alpha_sc);
    double wall0 = 0.0;
#ifdef _OPENMP
    wall0 = omp_get_wtime();
#endif
    Result res;
    res.tag = p.tag;
    res.t_H = p.ri * p.ri / (4.0 * p.ti);
    res.t_V = 0.5 * std::sqrt(3.0 / (8.0 * M_PI * p.VF));
    res.tH_over_tV = res.t_H / res.t_V;
    res.t_sigma = 1.0 / (2.0 * M_PI * thin_wall_sigma(p));

    std::vector<Level> levels(1);
    init_base_level(levels[0], p);
    if (p.max_refine > 1) regrid(levels, p);

    Diag d0 = compute_diag(levels, p, levels[0].t);
    res.energy_phi_init = d0.E_phi_tot;

    bool recorded_tH = false;
    bool recorded_ah = false;
    bool recorded_throat = false;
    double Q_int = 0.0;
    double prev_Q_rate = d0.Q_rate;
    double prev_t = levels[0].t;
    double max_phi_0_since_dip = 0.0;
    double diag_dt = std::min(0.05, 0.01 * std::max(0.1, res.t_H));
    int diag_every = std::max(1, (int)std::round(diag_dt / levels[0].dt));
    int disp_count = 0;

    std::ofstream prof_out;
    double next_prof_t = p.ti;
    if (p.dump_profile && !p.profile_path.empty()) {
        prof_out.open(p.profile_path);
        prof_out << "# t r R U rho v B Gam K phi Pi A Tp Tm M\n";
    }
    std::ofstream trace_out;
    double next_trace_t = p.ti;
    if (!p.trace_path.empty()) {
        trace_out.open(p.trace_path);
        trace_out << "tag,ri,N,max_ref,Gamma_phi,t,min_Gam,min_UpGam,max_Cexc,rho0_over_rhob,phi0,E_phi,max_C1_orig,H2_rel\n";
    }
    auto dump_trace = [&](double t, const Diag& d_cur) {
        if (!trace_out.is_open()) return;
        const Level& b0 = levels[0];
        double a_bg, H_bg, adot_bg, K_bg, rho_bg;
        flrw_bg(t, p.w, a_bg, H_bg, adot_bg, K_bg, rho_bg);
        double min_UpG = 1e9, max_Cexc = 0.0, max_C1 = 0.0;
        double inv12dr = 1.0 / (12.0 * b0.dr);
        for (int j = 0; j < b0.n; ++j) {
            double R = b0.at(b0.u, iR, j), U = b0.at(b0.u, iU, j), G = b0.at(b0.u, iGam, j), B = b0.at(b0.u, iB, j);
            if (U + G < min_UpG) min_UpG = U + G;
            if (b0.r_of(j) < 2.0 && R > 1e-12) {
                double M = 0.5 * R * (1.0 + U * U - G * G);
                double M_bg = (4.0 * M_PI / 3.0) * rho_bg * R * R * R;
                double Cexc = 2.0 * (M - M_bg) / R;
                if (Cexc > max_Cexc) max_Cexc = Cexc;
            }
            if (j < 20) {
                double dR = (-b0.at(b0.u,iR,j+2)+8*b0.at(b0.u,iR,j+1)-8*b0.at(b0.u,iR,j-1)+b0.at(b0.u,iR,j-2))*inv12dr;
                max_C1 = std::max(max_C1, std::abs(dR - B * G) / std::max(1e-12, B));
            }
        }
        trace_out << p.tag << "," << p.ri << "," << p.N << "," << p.max_refine << "," << p.Gamma_phi << ","
                  << std::setprecision(7) << t << "," << d_cur.min_Gam << "," << min_UpG << ","
                  << max_Cexc << "," << (b0.at(b0.u, iRho, 0) / rho_bg) << ","
                  << b0.at(b0.u, iPhi, 0) << "," << d_cur.E_phi_tot << "," << max_C1 << "," << d_cur.H2_rel << "\n";
    };
    if (trace_out.is_open()) dump_trace(levels[0].t, d0);

    auto dump_prof = [&](double t) {
        if (!prof_out.is_open()) return;
        const Level& b = levels[0];
        int step_out = std::max(1, b.n / 500);
        for (int j = 0; j < b.n; j += step_out) {
            double R = b.at(b.u, iR, j), U = b.at(b.u, iU, j), Gam = b.at(b.u, iGam, j);
            double Tp = std::sqrt(2.0) / R * (U + Gam);
            double Tm = std::sqrt(2.0) / R * (U - Gam);
            double M = 0.5 * R * (1.0 + U * U - Gam * Gam);
            prof_out << t << " " << b.r_of(j) << " " << R << " " << U << " "
                     << b.at(b.u, iRho, j) << " " << b.at(b.u, iV, j) << " "
                     << b.at(b.u, iB, j) << " " << Gam << " " << b.at(b.u, iK, j) << " "
                     << b.at(b.u, iPhi, j) << " " << b.at(b.u, iPi, j) << " "
                     << b.at(b.u, iA, j) << " " << Tp << " " << Tm << " " << M << "\n";
        }
        prof_out << "\n";
    };
    if (prof_out.is_open()) dump_prof(levels[0].t);

    while (levels[0].t < p.tmax - 1e-12) {
        // Clamp final dt if close to tmax
        advance_recursive(levels, 0, p);
        res.steps++;
        double t = levels[0].t;

        if (p.max_refine > 1 && res.steps % p.amr_regrid == 0) {
            regrid(levels, p);
        }

        // Quick NaN check at every step on base
        bool bad = false;
        for (int j = 0; j < levels[0].n; j += std::max(1, levels[0].n / 64)) {
            if (!std::isfinite(levels[0].at(levels[0].u, iR, j)) ||
                !std::isfinite(levels[0].at(levels[0].u, iRho, j)) ||
                !std::isfinite(levels[0].at(levels[0].u, iPhi, j))) {
                bad = true; break;
            }
        }
        if (bad) { res.hit_nan = true; break; }

        bool need_tH = (!recorded_tH && t >= res.t_H);
        bool at_tmax = (t >= p.tmax - 1e-12);
        bool need_diag = (res.steps % diag_every == 0) || need_tH || recorded_ah || at_tmax;
        if (!need_diag) continue;

        Diag d = compute_diag(levels, p, t);
        if (!std::isfinite(d.H2_norm)) { res.hit_nan = true; break; }
        Q_int += 0.5 * (prev_Q_rate + d.Q_rate) * (t - prev_t);
        prev_Q_rate = d.Q_rate;
        prev_t = t;
        res.H2_norm_max = std::max(res.H2_norm_max, d.H2_norm);
        res.A_min = std::min(res.A_min, d.A_min);
        res.A_max = std::max(res.A_max, d.A_max);
        if (d.min_Gam < res.min_Gam) res.min_Gam = d.min_Gam;

        if (prof_out.is_open() && t >= next_prof_t + 10.0) {
            dump_prof(t);
            next_prof_t = t;
        }
        if (trace_out.is_open() && (t >= next_trace_t + 0.1 - 1e-9 || d.has_ah || at_tmax)) {
            dump_trace(t, d);
            if (t >= next_trace_t + 0.1 - 1e-9) next_trace_t = t;
        }

        if (need_tH) {
            recorded_tH = true;
            res.delta_tH_pt = (d.rho_in - d.rho_out) / d.rho_out;
            res.delta_tH_avg = d.delta_avg;
            res.rho_in_tH = d.rho_in;
            res.rho_out_tH = d.rho_out;
            res.r_wall_tH = d.r_wall;
            res.phi_center_tH = d.phi_0;
            res.H2_norm_tH = d.H2_norm;
        }

        if (d.has_throat && !recorded_throat) {
            recorded_throat = true;
            res.t_throat = t;
            res.r_throat = d.r_throat;
            res.R_throat = d.R_throat;
            res.M_throat = d.M_throat;
        }

        if (d.has_ah && !recorded_ah) {
            recorded_ah = true;
            res.t_AH = t;
            res.r_AH = d.r_AH;
            res.R_AH = d.R_AH;
            res.M_AH = d.M_AH;
            res.twoM_over_R = (d.R_AH > 0) ? (2.0 * d.M_AH / d.R_AH) : -1.0;
            res.U_AH = d.U_AH;
            res.Gam_AH = d.Gam_AH;
            res.Theta_m_AH = d.Theta_m_AH;
            res.M_AH_over_MH = d.M_AH / res.t_H;
            res.R_max_post = d.R_AH;
            res.M_post = d.M_AH;
            res.H2_norm_end = d.H2_norm;
            res.H2_rel_end = d.H2_rel;
            res.energy_phi_end = d.E_phi_tot;
            res.Q_transferred = Q_int;
            res.phi_center_end = d.phi_0;
            // Classify bifurcating (Type B) vs direct apparent horizon (Type A)
            // Type B: wormhole throat (Gamma <= 0) formed, and |Theta^-| small relative to 2*sqrt(2)/R
            // Check exact criterion: Gam_AH <= 0.05 or throat formed at/before AH near r_AH
            double norm_scale = std::sqrt(2.0) / std::max(1e-8, d.R_AH);
            if (d.Gam_AH <= 0.05 || (d.has_throat && d.r_throat <= d.r_AH + 2.0 * levels[0].dr) || std::abs(d.Theta_m_AH) < 0.05 * norm_scale) {
                res.bifurcated = true;
                res.outcome = "TypeB";
            } else {
                res.outcome = "TypeA";
            }
            if (prof_out.is_open()) dump_prof(t);
            if (p.stop_after_ah && p.post_ah_time <= 0.0) break;
        } else if (recorded_ah) {
            if (d.has_ah && d.M_AH > res.M_post) res.M_post = d.M_AH;
            if (t >= res.t_AH + p.post_ah_time) {
                res.H2_norm_end = d.H2_norm;
                res.H2_rel_end = d.H2_rel;
                res.energy_phi_end = d.E_phi_tot;
                res.Q_transferred = Q_int;
                break;
            }
        }

        // Dispersal check: require t past both horizon crossing and wall infall+bounce,
        // scalar settled near true vacuum, and no collapsing overdensity anywhere on the grid.
        double t_disp_min = std::max(2.0 * p.ti, std::max(1.2 * res.t_H, p.ti + 2.5 * p.ri + 0.6));
        if (!recorded_ah && t > t_disp_min) {
            if (std::abs(d.phi_0 - p.phi_T) < 0.35 * p.phi_T && d.r_wall <= 1e-6) {
                max_phi_0_since_dip = std::max(max_phi_0_since_dip, std::abs(d.phi_0 - p.phi_T));
                double a_bg, H_bg, adot_bg, K_bg, rho_bg;
                flrw_bg(t, p.w, a_bg, H_bg, adot_bg, K_bg, rho_bg);
                if (d.max_rho_tot < 2.5 * rho_bg && d.min_Gam > 0.5) disp_count++;
                else disp_count = 0;
                if (disp_count >= 10) {
                    res.outcome = "Dispersal";
                    res.H2_norm_end = d.H2_norm;
                    res.H2_rel_end = d.H2_rel;
                    res.energy_phi_end = d.E_phi_tot;
                    res.Q_transferred = Q_int;
                    res.phi_center_end = d.phi_0;
                    break;
                }
            }
            // Late-time dispersal exit only well after wall bounce and when density is near background
            double a_bg, H_bg, adot_bg, K_bg, rho_bg;
            flrw_bg(t, p.w, a_bg, H_bg, adot_bg, K_bg, rho_bg);
            if (t > std::max(2.5 * res.t_H, p.ti + 4.0 * p.ri + 1.2) && d.r_wall <= 1e-6
                && d.min_Gam > 0.7 && d.max_rho_tot < 3.0 * rho_bg && std::abs(d.phi_0 - p.phi_T) < 0.35 * p.phi_T) {
                res.outcome = "Dispersal";
                res.H2_norm_end = d.H2_norm;
                res.H2_rel_end = d.H2_rel;
                res.energy_phi_end = d.E_phi_tot;
                res.Q_transferred = Q_int;
                res.phi_center_end = d.phi_0;
                break;
            }
        }

        if (at_tmax) {
            res.hit_tmax = true;
            res.H2_norm_end = d.H2_norm;
            res.H2_rel_end = d.H2_rel;
            res.energy_phi_end = d.E_phi_tot;
            res.Q_transferred = Q_int;
            res.phi_center_end = d.phi_0;
            // If evolved cleanly past bounce with no AH and weak gravity (min_Gam > 0.7), classify as Dispersal
            if (!recorded_ah) res.outcome = (d.min_Gam > 0.75 && res.min_Gam > 0.65) ? "Dispersal" : "Unresolved";
        }
    }
    res.t_end = levels[0].t;
    if (res.hit_nan && res.outcome.empty()) res.outcome = "Failed";
    if (res.outcome.empty()) res.outcome = "Unresolved";
    if (prof_out.is_open()) prof_out.close();
    if (trace_out.is_open()) trace_out.close();
#ifdef _OPENMP
    res.wall_time_s = omp_get_wtime() - wall0;
#endif
    return res;
}

static void print_header() {
    std::cout << "tag,outcome,phi_T,lam,VF,ri,rmax,l_wall,N,max_ref,Gamma_phi,slicing,n_bm,ko_eps,"
              << "t_H,t_V,tH_tV,t_sigma,delta_pt,delta_avg,t_AH,r_AH,R_AH,M_AH,twoM_R,M_AH_MH,"
              << "U_AH,Gam_AH,min_Gam,Theta_m_AH,t_throat,M_post,H2_end,H2_rel,H2_tH,H2_max,"
              << "E_phi_0,E_phi_end,Q_trans,A_min,A_max,phi_0_tH,phi_0_end,t_end,steps,wall_s\n";
}

static void print_row(const Params& p, const Result& r) {
    std::cout << p.tag << "," << r.outcome << "," << std::setprecision(8)
              << p.phi_T << "," << p.lam << "," << p.VF << "," << p.ri << "," << p.rmax << ","
              << (p.l_wall > 0 ? p.l_wall : p.ri / 10.0) << "," << p.N << "," << p.max_refine << ","
              << p.Gamma_phi << "," << p.slicing << "," << p.n_bm << "," << p.ko_eps << ","
              << r.t_H << "," << r.t_V << "," << r.tH_over_tV << "," << r.t_sigma << ","
              << r.delta_tH_pt << "," << r.delta_tH_avg << ","
              << r.t_AH << "," << r.r_AH << "," << r.R_AH << "," << r.M_AH << "," << r.twoM_over_R << ","
              << r.M_AH_over_MH << "," << r.U_AH << "," << r.Gam_AH << "," << r.min_Gam << ","
              << r.Theta_m_AH << "," << r.t_throat << "," << r.M_post << ","
              << r.H2_norm_end << "," << r.H2_rel_end << "," << r.H2_norm_tH << "," << r.H2_norm_max << ","
              << r.energy_phi_init << "," << r.energy_phi_end << "," << r.Q_transferred << ","
              << r.A_min << "," << r.A_max << "," << r.phi_center_tH << "," << r.phi_center_end << ","
              << r.t_end << "," << r.steps << "," << r.wall_time_s << "\n";
}

static bool parse_line(const std::string& line, Params& p) {
    if (line.empty() || line[0] == '#') return false;
    std::istringstream ss(line);
    std::string tok;
    while (ss >> tok) {
        auto eq = tok.find('=');
        if (eq == std::string::npos) continue;
        std::string k = tok.substr(0, eq), v = tok.substr(eq + 1);
        if (k == "tag") p.tag = v;
        else if (k == "phi_T") p.phi_T = std::stod(v);
        else if (k == "lam") p.lam = std::stod(v);
        else if (k == "VF") p.VF = std::stod(v);
        else if (k == "ri") p.ri = std::stod(v);
        else if (k == "rmax") p.rmax = std::stod(v);
        else if (k == "l_wall") p.l_wall = std::stod(v);
        else if (k == "N") p.N = std::stoi(v);
        else if (k == "max_refine") p.max_refine = std::stoi(v);
        else if (k == "cfl") p.cfl = std::stod(v);
        else if (k == "ko_eps") p.ko_eps = std::stod(v);
        else if (k == "Gamma_phi") p.Gamma_phi = std::stod(v);
        else if (k == "slicing") p.slicing = std::stoi(v);
        else if (k == "n_bm") p.n_bm = std::stod(v);
        else if (k == "fluid_hrsc") p.fluid_hrsc = std::stoi(v);
        else if (k == "c_damp_B") p.c_damp_B = std::stod(v);
        else if (k == "c_damp_K") p.c_damp_K = std::stod(v);
        else if (k == "trace_path") p.trace_path = v;
        else if (k == "init_mode") p.init_mode = std::stoi(v);
        else if (k == "alpha_sc") p.alpha_sc = std::stod(v);
        else if (k == "tmax") p.tmax = std::stod(v);
        else if (k == "post_ah_time") p.post_ah_time = std::stod(v);
        else if (k == "amr_thresh") p.amr_thresh = std::stod(v);
        else if (k == "amr_pad") p.amr_pad = std::stoi(v);
        else if (k == "amr_regrid") p.amr_regrid = std::stoi(v);
        else if (k == "dump_profile") p.dump_profile = (std::stoi(v) != 0);
        else if (k == "profile_path") p.profile_path = v;
    }
    return true;
}

int main(int argc, char** argv) {
    Params base;
    std::string batch_file;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--batch" && i + 1 < argc) { batch_file = argv[++i]; continue; }
        if (a.find('=') != std::string::npos) {
            parse_line(a, base);
        }
    }
    if (batch_file.empty()) {
        if (base.init_mode == 1 && base.alpha_sc > 0.0) base.VF = (3.0 / (8.0 * M_PI)) * base.alpha_sc / (1.0 + base.alpha_sc);
        print_header();
        Result r = run_sim(base);
        print_row(base, r);
        return 0;
    }
    std::vector<Params> jobs;
    std::ifstream in(batch_file);
    if (!in.is_open()) { std::cerr << "Cannot open batch file\n"; return 1; }
    std::string line;
    while (std::getline(in, line)) {
        Params p = base;
        if (parse_line(line, p)) {
            if (p.init_mode == 1 && p.alpha_sc > 0.0) p.VF = (3.0 / (8.0 * M_PI)) * p.alpha_sc / (1.0 + p.alpha_sc);
            jobs.push_back(p);
        }
    }
    std::vector<Result> results(jobs.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < jobs.size(); ++i) {
        results[i] = run_sim(jobs[i]);
    }
    print_header();
    for (size_t i = 0; i < jobs.size(); ++i) print_row(jobs[i], results[i]);
    return 0;
}
