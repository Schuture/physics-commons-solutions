// 2.5D Axisymmetric Spherical-Polar (r, theta, phi) HLLC Finite-Volume Hydro Solver for PC-002282
// Modes:
//   sod    : 1D Cartesian shock tube
//   sedov  : 2D spherical blast wave
//   bondi  : 2D steady spherical transonic accretion
//   bubble : 2D uniform-ambient isotropic wind bubble or collimated jet cocoon
//   jet    : 2.5D collimated jet in an exact rotationally + pressure-supported self-similar
//            accreting flattened disk + hydrostatic polar corona (with implicit r-phi viscosity)
// Build (single-thread for multi-run parallelism):
//   g++ -O3 -march=native -fno-math-errno -std=c++17 jet2d_hllc.cpp -o jet2d_hllc -lm
// Or with OpenMP (run with OMP_NUM_THREADS=2):
//   g++ -O3 -march=native -fno-math-errno -fopenmp -std=c++17 jet2d_hllc.cpp -o jet2d_hllc -lm

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr double PI = 3.14159265358979323846;

struct Prim {
    double rho, vr, vt, vp, p, tr;
};

struct Cons {
    double rho, mr, mt, Lphi, E, rho_tr;
};

struct Config {
    std::string mode = "jet";
    int nr = 96, nt = 48;
    double r_in = 1.0, r_out = 25.0;
    double gam = 5.0 / 3.0;
    double t_end = 20.0;
    double cfl = 0.35;
    double GM = 1.0;
    // Jet parameters (normalized units: r0=1, rho_eq(r0)=1, GM=1 => v_K(r0)=1, t_ff(r0)=1)
    double theta_j_deg = 30.0;
    double L_j = 0.0;       // total two-sided luminosity
    double v_j = 25.0;      // injection speed
    double M_j = 10.0;      // injection Mach number
    double rho_j_floor = 1e-4;
    // Flattened rotating nucleus parameters
    double beta = 1.5;      // radial density slope rho ~ r^-beta
    double h_over_r = 0.25; // equatorial disk aspect ratio H/R = c_T / v_K
    double delta_p = 0.1;   // polar-to-equatorial density ratio
    double chi_cool = 1e9;  // cooling ratio t_cool(r0)/t_ff(r0) (>=1e5 means adiabatic)
    double T_eq_fac = 1.0;  // cooling floor relative to ambient equilibrium temperature T_init
    double v_in_frac = 0.25;// steady equatorial infall speed / v_K(r)
    double p_floor = 1e-10;
    double rho_floor = 1e-10;
    std::string out_csv = "diag.csv";
    std::string out_snap = "";
    int n_diag = 80;
};

inline Prim cons_to_prim(const Cons& u, double inv_Rcell, double gam, double rho_fl, double p_fl, bool is_1d) {
    double rho = std::max(u.rho, rho_fl);
    double inv_rho = 1.0 / rho;
    double vr = u.mr * inv_rho;
    double vt = u.mt * inv_rho;
    double vp = is_1d ? 0.0 : (u.Lphi * inv_rho * inv_Rcell);
    double ke = 0.5 * rho * (vr * vr + vt * vt + vp * vp);
    double eint = u.E - ke;
    double p = std::max((gam - 1.0) * eint, p_fl);
    double tr = std::clamp(u.rho_tr * inv_rho, 0.0, 1.0);
    return {rho, vr, vt, vp, p, tr};
}

inline Cons prim_to_cons(const Prim& w, double Rcell, double gam, bool is_1d) {
    double ke = 0.5 * w.rho * (w.vr * w.vr + w.vt * w.vt + w.vp * w.vp);
    double Lphi = is_1d ? 0.0 : (w.rho * Rcell * w.vp);
    return {w.rho, w.rho * w.vr, w.rho * w.vt, Lphi, w.p / (gam - 1.0) + ke, w.rho * w.tr};
}

inline double vanleer(double a, double b) {
    double ab = a * b;
    if (ab <= 0.0) return 0.0;
    return 2.0 * ab / (a + b);
}

inline void hllc_flux(const Prim& wl, const Prim& wr, double ll, double lr, bool radial,
                      double gam, double inv_gm1, double gp1_2g,
                      double& f_rho, double& f_mn, double& f_mt, double& f_Lphi, double& f_E, double& f_tr) {
    double unl = radial ? wl.vr : wl.vt;
    double utl = radial ? wl.vt : wl.vr;
    double unr = radial ? wr.vr : wr.vt;
    double utr = radial ? wr.vt : wr.vr;

    double cl = std::sqrt(gam * wl.p / wl.rho);
    double cr = std::sqrt(gam * wr.p / wr.rho);

    double p_bar = 0.5 * (wl.p + wr.p);
    double rho_bar = 0.5 * (wl.rho + wr.rho);
    double c_bar = 0.5 * (cl + cr);
    double p_star = std::max(0.0, p_bar - 0.5 * (unr - unl) * rho_bar * c_bar);

    double ql = (p_star <= wl.p) ? 1.0 : std::sqrt(1.0 + gp1_2g * (p_star / wl.p - 1.0));
    double qr = (p_star <= wr.p) ? 1.0 : std::sqrt(1.0 + gp1_2g * (p_star / wr.p - 1.0));

    double sl = std::min(unl - cl * ql, std::min(unl - cl, unr - cr));
    double sr = std::max(unr + cr * qr, std::max(unl + cl, unr + cr));

    double sl_ml = sl - unl;
    double sr_mr = sr - unr;
    double r_sl = wl.rho * sl_ml;
    double r_sr = wr.rho * sr_mr;
    double den = r_sl - r_sr;
    double sm = (std::abs(den) > 1e-30) ? ((wr.p - wl.p + r_sl * unl - r_sr * unr) / den) : 0.5 * (unl + unr);

    double El = wl.p * inv_gm1 + 0.5 * wl.rho * (unl * unl + utl * utl + wl.vp * wl.vp);
    double Er = wr.p * inv_gm1 + 0.5 * wr.rho * (unr * unr + utr * utr + wr.vp * wr.vp);

    if (sl >= 0.0) {
        f_rho = wl.rho * unl;
        f_mn = f_rho * unl + wl.p;
        f_mt = f_rho * utl;
        f_E = (El + wl.p) * unl;
        f_tr = f_rho * wl.tr;
        f_Lphi = f_rho * ll;
    } else if (sr <= 0.0) {
        f_rho = wr.rho * unr;
        f_mn = f_rho * unr + wr.p;
        f_mt = f_rho * utr;
        f_E = (Er + wr.p) * unr;
        f_tr = f_rho * wr.tr;
        f_Lphi = f_rho * lr;
    } else if (sm >= 0.0) {
        double d = sl - sm;
        double fac = (std::abs(d) > 1e-30) ? (r_sl / d) : wl.rho;
        double u_E = fac * (El / wl.rho + (sm - unl) * (sm + wl.p / r_sl));
        f_rho = wl.rho * unl + sl * (fac - wl.rho);
        f_mn = wl.rho * unl * unl + wl.p + sl * (fac * sm - wl.rho * unl);
        f_mt = wl.rho * unl * utl + sl * (fac * utl - wl.rho * utl);
        f_E = (El + wl.p) * unl + sl * (u_E - El);
        f_tr = f_rho * wl.tr;
        f_Lphi = f_rho * ll;
    } else {
        double d = sr - sm;
        double fac = (std::abs(d) > 1e-30) ? (r_sr / d) : wr.rho;
        double u_E = fac * (Er / wr.rho + (sm - unr) * (sm + wr.p / r_sr));
        f_rho = wr.rho * unr + sr * (fac - wr.rho);
        f_mn = wr.rho * unr * unr + wr.p + sr * (fac * sm - wr.rho * unr);
        f_mt = wr.rho * unr * utr + sr * (fac * utr - wr.rho * utr);
        f_E = (Er + wr.p) * unr + sr * (u_E - Er);
        f_tr = f_rho * wr.tr;
        f_Lphi = f_rho * lr;
    }
}

static void solve_bondi_profile(double r, double gam, double GM, double rho_inf, double c_inf,
                                double& rho_out, double& vr_out, double& p_out) {
    double r_B = GM / (c_inf * c_inf);
    double lam = (std::abs(gam - 5.0 / 3.0) < 1e-6) ? 0.25 :
                 std::pow(0.5, (gam + 1.0) / (2.0 * (gam - 1.0))) *
                 std::pow((5.0 - 3.0 * gam) / 4.0, -(5.0 - 3.0 * gam) / (2.0 * (gam - 1.0)));
    double Mdot = 4.0 * PI * lam * rho_inf * c_inf * r_B * r_B;
    double r_s = (5.0 - 3.0 * gam) / 4.0 * r_B;
    double K = Mdot / (4.0 * PI * r * r * rho_inf);
    auto f = [&](double v) {
        double rr = K / v;
        return 0.5 * v * v + c_inf * c_inf / (gam - 1.0) * (std::pow(rr, gam - 1.0) - 1.0) - GM / r;
    };
    double v_min = std::pow(c_inf * c_inf * std::pow(K, gam - 1.0), 1.0 / (gam + 1.0));
    double lo, hi;
    if (r <= r_s) {
        lo = v_min;
        hi = std::max(10.0 * v_min, 5.0 * std::sqrt(2.0 * GM / r + c_inf * c_inf));
        while (f(hi) < 0.0) hi *= 2.0;
    } else {
        lo = 1e-12 * c_inf;
        hi = v_min;
        while (f(lo) < 0.0 && lo > 1e-30) lo *= 0.1;
    }
    for (int it = 0; it < 100; ++it) {
        double mid = 0.5 * (lo + hi);
        double fm = f(mid);
        if ((r <= r_s && fm < 0.0) || (r > r_s && fm > 0.0)) lo = mid;
        else hi = mid;
        if (std::abs(hi - lo) <= 1e-13 * mid) break;
    }
    double v = 0.5 * (lo + hi);
    double rr = K / v;
    rho_out = rho_inf * rr;
    vr_out = -v;
    p_out = (rho_inf * c_inf * c_inf / gam) * std::pow(rr, gam);
}

// Exact steady-state 2.5D self-similar rotating disk + hydrostatic polar corona:
//   rho = (r/r_in)^-beta * [delta_p + (1 - delta_p) * sin(th)^n]
//   P   = (GM/r) * (r/r_in)^-beta * [delta_p*(1 - 0.5*u0^2)/(beta+1) + (1 - delta_p)*h^2*sin(th)^n]
//   v_r = -u0 * sqrt(GM/r)
//   v_phi^2 = (rho_disk / rho) * [1 - 0.5*u0^2 - (beta+1)*h^2] * (GM/r)
//   n = (1 - 0.5*u0^2)/h^2 - (beta + 1)
// With beta = 1.5, gamma = 5/3, and kinematic r-phi viscosity nu(r) = (2/3)*u0*sqrt(GM*r)
// (with local viscous heat radiated away), ALL 5 equations have zero analytic residual.
static inline Prim ambient_disk_state(double r, double th, const Config& c) {
    double h = c.h_over_r;
    double u0 = c.v_in_frac;
    double b = c.beta;
    double f_infall = 1.0 - 0.5 * u0 * u0;
    double n = f_infall / (h * h) - (b + 1.0);
    double sth = std::max(std::sin(th), 0.0);
    double disk_ang = std::pow(sth, n);
    double r_fac = std::pow(r / c.r_in, -b);
    double rho_cor = r_fac * c.delta_p;
    double rho_disk = r_fac * (1.0 - c.delta_p) * disk_ang;
    double rho = rho_cor + rho_disk;
    double vK2 = c.GM / r;
    double p_cor = rho_cor * vK2 * f_infall / (b + 1.0);
    double p_disk = rho_disk * vK2 * (h * h);
    double p = p_cor + p_disk;
    double vp_disk2 = std::max(f_infall - (b + 1.0) * h * h, 0.0) * vK2;
    double vp = std::sqrt((rho_disk / std::max(rho, 1e-30)) * vp_disk2);
    double vr = -u0 * std::sqrt(vK2);
    return {rho, vr, 0.0, vp, p, 0.0};
}

int main(int argc, char** argv) {
    Config cfg;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next_d = [&]() { return std::atof(argv[++i]); };
        auto next_i = [&]() { return std::atoi(argv[++i]); };
        if (a == "--mode") cfg.mode = argv[++i];
        else if (a == "--nr") cfg.nr = next_i();
        else if (a == "--nt") cfg.nt = next_i();
        else if (a == "--r_in") cfg.r_in = next_d();
        else if (a == "--r_out") cfg.r_out = next_d();
        else if (a == "--gam") cfg.gam = next_d();
        else if (a == "--t_end") cfg.t_end = next_d();
        else if (a == "--cfl") cfg.cfl = next_d();
        else if (a == "--GM") cfg.GM = next_d();
        else if (a == "--theta_j") cfg.theta_j_deg = next_d();
        else if (a == "--L_j") cfg.L_j = next_d();
        else if (a == "--v_j") cfg.v_j = next_d();
        else if (a == "--M_j") cfg.M_j = next_d();
        else if (a == "--beta") cfg.beta = next_d();
        else if (a == "--hr") cfg.h_over_r = next_d();
        else if (a == "--delta_p") cfg.delta_p = next_d();
        else if (a == "--chi_cool") cfg.chi_cool = next_d();
        else if (a == "--T_eq_fac") cfg.T_eq_fac = next_d();
        else if (a == "--v_in_frac") cfg.v_in_frac = next_d();
        else if (a == "--out") cfg.out_csv = argv[++i];
        else if (a == "--snap") cfg.out_snap = argv[++i];
        else if (a == "--n_diag") cfg.n_diag = next_i();
    }

    const int nr = cfg.nr, nt = cfg.nt, ng = 2;
    const int nrt = nr + 2 * ng, ntt = nt + 2 * ng;
    auto idx = [&](int i, int j) { return i * ntt + j; };
    const bool is_1d = (cfg.mode == "sod");
    const bool is_jet_mode = (cfg.mode == "jet");
    const bool has_grav = (cfg.mode == "bondi" || cfg.mode == "jet");
    const double inv_gm1 = 1.0 / (cfg.gam - 1.0);
    const double gp1_2g = (cfg.gam + 1.0) / (2.0 * cfg.gam);
    const double nu0 = is_jet_mode ? ((2.0 / 3.0) * cfg.v_in_frac) : 0.0;

    // Grid coordinates
    std::vector<double> re(nrt + 1), rc(nrt), dr_cell(nrt), te(ntt + 1), tc(ntt);
    double dth = is_1d ? 0.0 : ((0.5 * PI) / nt);
    if (is_1d) {
        double dx = (cfg.r_out - cfg.r_in) / nr;
        for (int i = 0; i <= nrt; ++i) re[i] = cfg.r_in + (i - ng) * dx;
        for (int i = 0; i < nrt; ++i) { rc[i] = 0.5 * (re[i] + re[i + 1]); dr_cell[i] = re[i + 1] - re[i]; }
        for (int j = 0; j <= ntt; ++j) te[j] = 0.0;
        for (int j = 0; j < ntt; ++j) tc[j] = 0.5 * PI;
    } else {
        if (cfg.mode == "sedov") {
            double dr = (cfg.r_out - cfg.r_in) / nr;
            for (int i = 0; i <= nrt; ++i) re[i] = cfg.r_in + (i - ng) * dr;
        } else {
            double dlr = std::log(cfg.r_out / cfg.r_in) / nr;
            for (int i = 0; i <= nrt; ++i) re[i] = cfg.r_in * std::exp((i - ng) * dlr);
        }
        for (int i = 0; i < nrt; ++i) { rc[i] = 0.5 * (re[i] + re[i + 1]); dr_cell[i] = re[i + 1] - re[i]; }
        for (int j = 0; j <= ntt; ++j) te[j] = (j - ng) * dth;
        for (int j = 0; j < ntt; ++j) tc[j] = 0.5 * (te[j] + te[j + 1]);
    }

    // Precompute exact finite-volume geometry tables (eliminates trig in inner loops)
    std::vector<double> vol(nrt * ntt), inv_vol(nrt * ntt), Rcell(nrt * ntt), inv_Rcell(nrt * ntt);
    std::vector<double> inv_rgeom(nrt), grav_r(nrt), sin_tc(ntt), cot_tc(ntt), sin_te(ntt + 1);
    std::vector<double> Ar_tbl((nr + 1) * ntt), At_tbl(nr * (nt + 1));
    std::vector<double> Ar_diff_V(nrt * ntt), At_diff_V(nrt * ntt);
    std::vector<double> inv_Rf_r((nr + 1) * ntt), inv_Rf_t(nr * (nt + 1));
    std::vector<double> nu_face(nr + 1);

    for (int j = 0; j < ntt; ++j) {
        double s = is_1d ? 1.0 : std::max(std::abs(std::sin(tc[j])), 1e-12);
        sin_tc[j] = s;
        cot_tc[j] = is_1d ? 0.0 : (std::cos(tc[j]) / s);
    }
    for (int j = 0; j <= ntt; ++j) {
        sin_te[j] = is_1d ? 1.0 : std::max(std::sin(std::clamp(te[j], 0.0, 0.5 * PI)), 0.0);
    }
    for (int i = 0; i < nrt; ++i) {
        double r0 = std::max(re[i], 0.0), r1 = std::max(re[i + 1], 0.0);
        double rg = (is_1d || (r1 <= r0)) ? 1.0 : ((2.0 / 3.0) * (r1 * r1 * r1 - r0 * r0 * r0) / std::max(r1 * r1 - r0 * r0, 1e-30));
        inv_rgeom[i] = 1.0 / std::max(rg, 1e-30);
        grav_r[i] = has_grav ? (-cfg.GM / (rc[i] * rc[i])) : 0.0;
        for (int j = 0; j < ntt; ++j) {
            int id = idx(i, j);
            if (is_1d) {
                vol[id] = dr_cell[i];
                Rcell[id] = 1.0;
            } else {
                double t0 = std::clamp(te[j], 0.0, 0.5 * PI);
                double t1 = std::clamp(te[j + 1], 0.0, 0.5 * PI);
                double dcos = std::max(std::cos(t0) - std::cos(t1), 1e-30);
                vol[id] = (2.0 * PI / 3.0) * (r1 * r1 * r1 - r0 * r0 * r0) * dcos;
                Rcell[id] = rc[i] * sin_tc[j];
            }
            inv_vol[id] = 1.0 / std::max(vol[id], 1e-30);
            inv_Rcell[id] = 1.0 / std::max(Rcell[id], 1e-30);
        }
    }
    for (int i_f = 0; i_f <= nr; ++i_f) {
        double rf = std::max(re[ng + i_f], 0.0);
        nu_face[i_f] = nu0 * std::sqrt(cfg.GM * std::max(rf, 1e-30));
        for (int j = 0; j < ntt; ++j) {
            int k = i_f * ntt + j;
            if (is_1d) {
                Ar_tbl[k] = 1.0;
                inv_Rf_r[k] = 1.0;
            } else {
                double t0 = std::clamp(te[j], 0.0, 0.5 * PI);
                double t1 = std::clamp(te[j + 1], 0.0, 0.5 * PI);
                Ar_tbl[k] = 2.0 * PI * rf * rf * std::max(std::cos(t0) - std::cos(t1), 1e-30);
                inv_Rf_r[k] = 1.0 / std::max(rf * sin_tc[j], 1e-30);
            }
        }
    }
    for (int i_c = 0; i_c < nr; ++i_c) {
        int i = ng + i_c;
        double r0 = std::max(re[i], 0.0), r1 = std::max(re[i + 1], 0.0);
        for (int j_f = 0; j_f <= nt; ++j_f) {
            int k = i_c * (nt + 1) + j_f;
            if (is_1d) {
                At_tbl[k] = 0.0;
                inv_Rf_t[k] = 1.0;
            } else {
                double stf = sin_te[ng + j_f];
                At_tbl[k] = PI * (r1 * r1 - r0 * r0) * stf;
                inv_Rf_t[k] = (stf > 1e-12) ? (1.0 / (rc[i] * stf)) : 0.0;
            }
        }
        for (int j_c = 0; j_c < nt; ++j_c) {
            int j = ng + j_c;
            int id = idx(i, j);
            Ar_diff_V[id] = (Ar_tbl[(i_c + 1) * ntt + j] - Ar_tbl[i_c * ntt + j]) * inv_vol[id];
            At_diff_V[id] = (At_tbl[i_c * (nt + 1) + j_c + 1] - At_tbl[i_c * (nt + 1) + j_c]) * inv_vol[id];
        }
    }

    // Jet nozzle solid angle and injection primitive state
    double th_j_rad = cfg.theta_j_deg * PI / 180.0;
    double A_nozzle_one = 0.0;
    int j_jet_max = -1;
    for (int j = ng; j < ng + nt; ++j) {
        if (tc[j] <= th_j_rad) {
            A_nozzle_one += Ar_tbl[0 * ntt + j];
            j_jet_max = j;
        }
    }
    if (j_jet_max < ng && (cfg.mode == "jet" || cfg.mode == "bubble")) {
        j_jet_max = ng;
        A_nozzle_one = Ar_tbl[0 * ntt + ng];
    }
    double A_nozzle_tot = 2.0 * A_nozzle_one;
    double p_over_r_j = cfg.v_j * cfg.v_j / (cfg.gam * cfg.M_j * cfg.M_j);
    double e_flux_per_rho = cfg.v_j * (0.5 * cfg.v_j * cfg.v_j + (cfg.gam * inv_gm1) * p_over_r_j);
    double rho_j = (A_nozzle_tot > 0.0 && cfg.L_j > 0.0) ? std::max(cfg.L_j / (A_nozzle_tot * e_flux_per_rho), cfg.rho_j_floor) : 0.0;
    double p_j = rho_j * p_over_r_j;
    Prim w_jet{rho_j, cfg.v_j, 0.0, 0.0, p_j, 1.0};

    // Precompute inner/outer power-law factors & outer ambient ghost states for jet mode
    std::vector<double> in_rho_fac(ng), in_p_fac(ng), in_v_fac(ng), out_v_fac(ng);
    for (int g = 1; g <= ng; ++g) {
        double rin_ratio = rc[ng - g] / rc[ng];
        in_rho_fac[g - 1] = std::pow(rin_ratio, -cfg.beta);
        in_p_fac[g - 1]   = std::pow(rin_ratio, -(cfg.beta + 1.0));
        in_v_fac[g - 1]   = std::pow(rin_ratio, -0.5);
        double rout_ratio = rc[ng + nr - 1 + g] / rc[ng + nr - 1];
        out_v_fac[g - 1]  = std::pow(rout_ratio, -0.5);
    }
    const double alpha_in_om  = std::pow(rc[ng - 1] / rc[ng], -1.5);
    const double alpha_out_om = std::pow(rc[ng + nr] / rc[ng + nr - 1], -1.5);

    std::vector<Cons> outer_amb_cons(ng * ntt);
    std::vector<double> outer_amb_om(ntt, 0.0);
    if (is_jet_mode) {
        for (int j = 0; j < ntt; ++j) {
            double th_eff = std::clamp(tc[j], 0.5 * dth, 0.5 * PI - 0.5 * dth);
            for (int g = 1; g <= ng; ++g) {
                int ig = ng + nr - 1 + g;
                Prim wa = ambient_disk_state(rc[ig], th_eff, cfg);
                if (j < ng) wa.vp = -wa.vp;
                outer_amb_cons[(g - 1) * ntt + j] = prim_to_cons(wa, Rcell[idx(ig, j)], cfg.gam, is_1d);
                if (g == 1) outer_amb_om[j] = wa.vp / rc[ig];
            }
        }
    }

    // Initialize state
    std::vector<Cons> U(nrt * ntt), U1(nrt * ntt), U0(nrt * ntt);
    std::vector<double> P_init(nrt * ntt, 1.0), rho_init(nrt * ntt, 1.0);
    double bondi_Mdot_exact = 0.0;
    std::vector<Prim> bondi_in_ghost(ng), bondi_out_ghost(ng);
    std::vector<double> bondi_exact_rho(nr, 1.0);
    if (cfg.mode == "bondi") {
        double lam = (std::abs(cfg.gam - 5.0 / 3.0) < 1e-6) ? 0.25 :
                     std::pow(0.5, (cfg.gam + 1.0) / (2.0 * (cfg.gam - 1.0))) *
                     std::pow((5.0 - 3.0 * cfg.gam) / 4.0, -(5.0 - 3.0 * cfg.gam) / (2.0 * (cfg.gam - 1.0)));
        bondi_Mdot_exact = 4.0 * PI * lam;
        for (int g = 1; g <= ng; ++g) {
            double rh, vr, p;
            solve_bondi_profile(std::max(rc[ng - g], 0.05 * cfg.r_in), cfg.gam, cfg.GM, 1.0, 1.0, rh, vr, p);
            bondi_in_ghost[g - 1] = {rh, vr, 0.0, 0.0, p, 0.0};
            solve_bondi_profile(rc[ng + nr - 1 + g], cfg.gam, cfg.GM, 1.0, 1.0, rh, vr, p);
            bondi_out_ghost[g - 1] = {rh, vr, 0.0, 0.0, p, 0.0};
        }
    }

    for (int i = ng; i < ng + nr; ++i) {
        double r = rc[i];
        double rh_b = 1.0, vr_b = 0.0, p_b = 1.0;
        if (cfg.mode == "bondi") {
            solve_bondi_profile(r, cfg.gam, cfg.GM, 1.0, 1.0, rh_b, vr_b, p_b);
            bondi_exact_rho[i - ng] = rh_b;
        }
        for (int j = ng; j < ng + nt; ++j) {
            Prim w{1.0, 0.0, 0.0, 0.0, 1.0, 0.0};
            if (cfg.mode == "sod") {
                w = (r < 0.5 * (cfg.r_in + cfg.r_out)) ? Prim{1.0, 0.0, 0.0, 0.0, 1.0, 1.0}
                                                      : Prim{0.125, 0.0, 0.0, 0.0, 0.1, 0.0};
            } else if (cfg.mode == "sedov") {
                double r_init_b = cfg.r_in + 3.0 * dr_cell[ng];
                double v_ball = (2.0 * PI / 3.0) * (r_init_b * r_init_b * r_init_b - cfg.r_in * cfg.r_in * cfg.r_in);
                double e0 = (r < r_init_b) ? (0.5 / v_ball) : (1e-6 * inv_gm1);
                w = {1.0, 0.0, 0.0, 0.0, (cfg.gam - 1.0) * e0, (r < r_init_b) ? 1.0 : 0.0};
            } else if (cfg.mode == "bondi") {
                w = {rh_b, vr_b, 0.0, 0.0, p_b, 0.0};
            } else if (cfg.mode == "bubble") {
                w = {1.0, 0.0, 0.0, 0.0, 1e-4, 0.0};
            } else {
                w = ambient_disk_state(r, tc[j], cfg);
            }
            int id = idx(i, j);
            U[id] = prim_to_cons(w, Rcell[id], cfg.gam, is_1d);
            P_init[id] = w.p;
            rho_init[id] = w.rho;
        }
    }

    auto apply_bcs = [&](std::vector<Cons>& S) {
        if (is_1d) {
            for (int j = 0; j < ntt; ++j) {
                for (int g = 1; g <= ng; ++g) {
                    S[idx(ng - g, j)] = S[idx(ng, j)];
                    S[idx(ng + nr - 1 + g, j)] = S[idx(ng + nr - 1, j)];
                }
            }
            return;
        }
        // Polar axis & equator reflection
        for (int i = ng; i < ng + nr; ++i) {
            for (int g = 1; g <= ng; ++g) {
                Cons a = S[idx(i, ng + g - 1)];
                a.mt = -a.mt;
                a.Lphi = -a.Lphi;
                S[idx(i, ng - g)] = a;
                Cons b = S[idx(i, ng + nt - g)];
                b.mt = -b.mt;
                S[idx(i, ng + nt - 1 + g)] = b;
            }
        }
        // Radial BCs
        for (int j = 0; j < ntt; ++j) {
            bool is_jet = (cfg.mode == "jet" || cfg.mode == "bubble") && cfg.L_j > 0.0 && (j >= ng && j <= j_jet_max);
            Prim w_in = cons_to_prim(S[idx(ng, j)], inv_Rcell[idx(ng, j)], cfg.gam, cfg.rho_floor, cfg.p_floor, is_1d);
            Prim w_out = cons_to_prim(S[idx(ng + nr - 1, j)], inv_Rcell[idx(ng + nr - 1, j)], cfg.gam, cfg.rho_floor, cfg.p_floor, is_1d);
            for (int g = 1; g <= ng; ++g) {
                int ig = ng - g;
                if (is_jet) {
                    S[idx(ig, j)] = prim_to_cons(w_jet, Rcell[idx(ig, j)], cfg.gam, is_1d);
                } else if (cfg.mode == "sedov") {
                    Cons a = S[idx(ng + g - 1, j)];
                    a.mr = -a.mr;
                    S[idx(ig, j)] = a;
                } else if (cfg.mode == "bondi") {
                    S[idx(ig, j)] = prim_to_cons(bondi_in_ghost[g - 1], Rcell[idx(ig, j)], cfg.gam, is_1d);
                } else if (is_jet_mode) {
                    Prim wg = w_in;
                    wg.tr = 0.0;
                    if (w_in.vr < 0.0) {
                        wg.rho = std::max(w_in.rho * in_rho_fac[g - 1], cfg.rho_floor);
                        wg.p   = std::max(w_in.p   * in_p_fac[g - 1], cfg.p_floor);
                        wg.vr  = w_in.vr * in_v_fac[g - 1];
                        wg.vp  = w_in.vp * in_v_fac[g - 1];
                    } else {
                        wg.vr = 0.0;
                        double dp = w_in.rho * (cfg.GM / (rc[ng] * rc[ng]) - w_in.vp * w_in.vp / rc[ng]) * (rc[ng] - rc[ig]);
                        wg.p  = std::max(w_in.p + dp, cfg.p_floor);
                        wg.vp = w_in.vp * in_v_fac[g - 1];
                    }
                    S[idx(ig, j)] = prim_to_cons(wg, Rcell[idx(ig, j)], cfg.gam, is_1d);
                } else {
                    Prim wg = w_in;
                    if (wg.vr > 0.0) wg.vr = 0.0;
                    wg.tr = 0.0;
                    S[idx(ig, j)] = prim_to_cons(wg, Rcell[idx(ig, j)], cfg.gam, is_1d);
                }
            }
            for (int g = 1; g <= ng; ++g) {
                int ig = ng + nr - 1 + g;
                if (cfg.mode == "bondi") {
                    S[idx(ig, j)] = prim_to_cons(bondi_out_ghost[g - 1], Rcell[idx(ig, j)], cfg.gam, is_1d);
                } else if (is_jet_mode) {
                    if (w_out.vr < 0.0 && w_out.tr < 0.01) {
                        S[idx(ig, j)] = outer_amb_cons[(g - 1) * ntt + j];
                    } else {
                        Prim wg = w_out;
                        wg.vp = w_out.vp * out_v_fac[g - 1];
                        S[idx(ig, j)] = prim_to_cons(wg, Rcell[idx(ig, j)], cfg.gam, is_1d);
                    }
                } else {
                    S[idx(ig, j)] = S[idx(ng + nr - 1, j)];
                }
            }
        }
    };

    std::vector<Prim> W(nrt * ntt);
    std::vector<double> Lspec(nrt * ntt);
    std::vector<double> Fr_r((nr + 1) * ntt), Fr_mn((nr + 1) * ntt), Fr_mt((nr + 1) * ntt),
                        Fr_L((nr + 1) * ntt), Fr_E((nr + 1) * ntt), Fr_tr((nr + 1) * ntt);
    std::vector<double> Ft_r(nr * (nt + 1)), Ft_mn(nr * (nt + 1)), Ft_mt(nr * (nt + 1)),
                        Ft_L(nr * (nt + 1)), Ft_E(nr * (nt + 1)), Ft_tr(nr * (nt + 1));

    auto compute_rhs = [&](const std::vector<Cons>& S, std::vector<Cons>& dU, double dt) {
        #pragma omp parallel for collapse(2)
        for (int i = 0; i < nrt; ++i) {
            for (int j = 0; j < ntt; ++j) {
                int id = idx(i, j);
                W[id] = cons_to_prim(S[id], inv_Rcell[id], cfg.gam, cfg.rho_floor, cfg.p_floor, is_1d);
                Lspec[id] = is_1d ? 0.0 : (Rcell[id] * W[id].vp);
            }
        }

        // Radial fluxes
        #pragma omp parallel for
        for (int i_f = 0; i_f <= nr; ++i_f) {
            int il = ng + i_f - 1, ir = ng + i_f;
            for (int j = ng; j < ng + nt; ++j) {
                const Prim &wm = W[idx(il - 1, j)], &w0 = W[idx(il, j)], &w1 = W[idx(ir, j)], &wp = W[idx(ir + 1, j)];
                Prim wl, wr;
                wl.rho = std::max(w0.rho + 0.5 * vanleer(w0.rho - wm.rho, w1.rho - w0.rho), cfg.rho_floor);
                wl.vr  = w0.vr  + 0.5 * vanleer(w0.vr  - wm.vr,  w1.vr  - w0.vr);
                wl.vt  = w0.vt  + 0.5 * vanleer(w0.vt  - wm.vt,  w1.vt  - w0.vt);
                wl.p   = std::max(w0.p   + 0.5 * vanleer(w0.p   - wm.p,   w1.p   - w0.p),   cfg.p_floor);
                wl.tr  = std::clamp(w0.tr + 0.5 * vanleer(w0.tr - wm.tr,  w1.tr  - w0.tr),  0.0, 1.0);

                wr.rho = std::max(w1.rho - 0.5 * vanleer(w1.rho - w0.rho, wp.rho - w1.rho), cfg.rho_floor);
                wr.vr  = w1.vr  - 0.5 * vanleer(w1.vr  - w0.vr,  wp.vr  - w1.vr);
                wr.vt  = w1.vt  - 0.5 * vanleer(w1.vt  - w0.vt,  wp.vt  - w1.vt);
                wr.p   = std::max(w1.p   - 0.5 * vanleer(w1.p   - w0.p,   wp.p   - w1.p),   cfg.p_floor);
                wr.tr  = std::clamp(w1.tr - 0.5 * vanleer(w1.tr - w0.tr,  wp.tr  - w1.tr),  0.0, 1.0);

                int k = i_f * ntt + j;
                double ll = 0.0, lr = 0.0;
                if (is_jet_mode) {
                    double lm = Lspec[idx(il - 1, j)], l0 = Lspec[idx(il, j)], l1 = Lspec[idx(ir, j)], lp = Lspec[idx(ir + 1, j)];
                    ll = l0 + 0.5 * vanleer(l0 - lm, l1 - l0);
                    lr = l1 - 0.5 * vanleer(l1 - l0, lp - l1);
                    wl.vp = ll * inv_Rf_r[k];
                    wr.vp = lr * inv_Rf_r[k];
                } else {
                    wl.vp = wr.vp = 0.0;
                }

                double fr, fmn, fmt, fL, fE, ftr;
                hllc_flux(wl, wr, ll, lr, true, cfg.gam, inv_gm1, gp1_2g, fr, fmn, fmt, fL, fE, ftr);
                double A = Ar_tbl[k];
                Fr_r[k] = fr * A; Fr_mn[k] = fmn * A; Fr_mt[k] = fmt * A;
                Fr_L[k] = fL * A; Fr_E[k] = fE * A; Fr_tr[k] = ftr * A;
            }
        }

        // Polar fluxes
        if (!is_1d) {
            #pragma omp parallel for
            for (int i_c = 0; i_c < nr; ++i_c) {
                int i = ng + i_c;
                for (int j_f = 0; j_f <= nt; ++j_f) {
                    int k = i_c * (nt + 1) + j_f;
                    double A = At_tbl[k];
                    if (A <= 1e-30) {
                        Ft_r[k] = Ft_mn[k] = Ft_mt[k] = Ft_L[k] = Ft_E[k] = Ft_tr[k] = 0.0;
                        continue;
                    }
                    int jl = ng + j_f - 1, jr = ng + j_f;
                    const Prim &wm = W[idx(i, jl - 1)], &w0 = W[idx(i, jl)], &w1 = W[idx(i, jr)], &wp = W[idx(i, jr + 1)];
                    Prim wl, wr;
                    wl.rho = std::max(w0.rho + 0.5 * vanleer(w0.rho - wm.rho, w1.rho - w0.rho), cfg.rho_floor);
                    wl.vr  = w0.vr  + 0.5 * vanleer(w0.vr  - wm.vr,  w1.vr  - w0.vr);
                    wl.vt  = w0.vt  + 0.5 * vanleer(w0.vt  - wm.vt,  w1.vt  - w0.vt);
                    wl.p   = std::max(w0.p   + 0.5 * vanleer(w0.p   - wm.p,   w1.p   - w0.p),   cfg.p_floor);
                    wl.tr  = std::clamp(w0.tr + 0.5 * vanleer(w0.tr - wm.tr,  w1.tr  - w0.tr),  0.0, 1.0);

                    wr.rho = std::max(w1.rho - 0.5 * vanleer(w1.rho - w0.rho, wp.rho - w1.rho), cfg.rho_floor);
                    wr.vr  = w1.vr  - 0.5 * vanleer(w1.vr  - w0.vr,  wp.vr  - w1.vr);
                    wr.vt  = w1.vt  - 0.5 * vanleer(w1.vt  - w0.vt,  wp.vt  - w1.vt);
                    wr.p   = std::max(w1.p   - 0.5 * vanleer(w1.p   - w0.p,   wp.p   - w1.p),   cfg.p_floor);
                    wr.tr  = std::clamp(w1.tr - 0.5 * vanleer(w1.tr - w0.tr,  wp.tr  - w1.tr),  0.0, 1.0);

                    double ll = 0.0, lr = 0.0;
                    if (is_jet_mode) {
                        double lm = Lspec[idx(i, jl - 1)], l0 = Lspec[idx(i, jl)], l1 = Lspec[idx(i, jr)], lp = Lspec[idx(i, jr + 1)];
                        ll = l0 + 0.5 * vanleer(l0 - lm, l1 - l0);
                        lr = l1 - 0.5 * vanleer(l1 - l0, lp - l1);
                        wl.vp = ll * inv_Rf_t[k];
                        wr.vp = lr * inv_Rf_t[k];
                    } else {
                        wl.vp = wr.vp = 0.0;
                    }

                    double fr, fmn, fmt, fL, fE, ftr;
                    hllc_flux(wl, wr, ll, lr, false, cfg.gam, inv_gm1, gp1_2g, fr, fmn, fmt, fL, fE, ftr);
                    Ft_r[k] = fr * A; Ft_mt[k] = fmn * A; Ft_mn[k] = fmt * A;
                    Ft_L[k] = fL * A; Ft_E[k] = fE * A; Ft_tr[k] = ftr * A;
                }
            }
        }

        // Cell update
        #pragma omp parallel for collapse(2)
        for (int i_c = 0; i_c < nr; ++i_c) {
            for (int j_c = 0; j_c < nt; ++j_c) {
                int i = ng + i_c, j = ng + j_c;
                int id = idx(i, j);
                double iV = inv_vol[id];
                int kr0 = i_c * ntt + j, kr1 = (i_c + 1) * ntt + j;
                double div_r  = -(Fr_r[kr1]  - Fr_r[kr0])  * iV;
                double div_mr = -(Fr_mn[kr1] - Fr_mn[kr0]) * iV;
                double div_mt = -(Fr_mt[kr1] - Fr_mt[kr0]) * iV;
                double div_L  = -(Fr_L[kr1]  - Fr_L[kr0])  * iV;
                double div_E  = -(Fr_E[kr1]  - Fr_E[kr0])  * iV;
                double div_tr = -(Fr_tr[kr1] - Fr_tr[kr0]) * iV;

                if (!is_1d) {
                    int kt0 = i_c * (nt + 1) + j_c, kt1 = kt0 + 1;
                    div_r  -= (Ft_r[kt1]  - Ft_r[kt0])  * iV;
                    div_mr -= (Ft_mn[kt1] - Ft_mn[kt0]) * iV;
                    div_mt -= (Ft_mt[kt1] - Ft_mt[kt0]) * iV;
                    div_L  -= (Ft_L[kt1]  - Ft_L[kt0])  * iV;
                    div_E  -= (Ft_E[kt1]  - Ft_E[kt0])  * iV;
                    div_tr -= (Ft_tr[kt1] - Ft_tr[kt0]) * iV;

                    const Prim& w = W[id];
                    double irg = inv_rgeom[i];
                    div_mr += w.p * Ar_diff_V[id] + w.rho * (w.vt * w.vt + w.vp * w.vp) * irg;
                    div_mt += w.p * At_diff_V[id] + w.rho * (w.vp * w.vp * cot_tc[j] - w.vr * w.vt) * irg;
                    if (has_grav) {
                        double g = grav_r[i];
                        div_mr += w.rho * g;
                        div_E  += w.rho * w.vr * g;
                    }
                }
                Cons out;
                out.rho = std::max(S[id].rho + dt * div_r, cfg.rho_floor);
                out.mr  = S[id].mr + dt * div_mr;
                out.mt  = S[id].mt + dt * div_mt;
                out.Lphi = is_jet_mode ? (S[id].Lphi + dt * div_L) : 0.0;
                out.rho_tr = std::clamp(S[id].rho_tr + dt * div_tr, 0.0, out.rho);
                double vp_new = is_jet_mode ? (out.Lphi * inv_Rcell[id] / out.rho) : 0.0;
                double ke = 0.5 * (out.mr * out.mr + out.mt * out.mt) / out.rho + 0.5 * out.rho * vp_new * vp_new;
                out.E = std::max(S[id].E + dt * div_E, ke + cfg.p_floor * inv_gm1);
                dU[id] = out;
            }
        }
    };

    // Unconditionally stable implicit tridiagonal radial r-phi viscous angular-momentum transport.
    // Updates Lphi = rho * R * v_phi conservatively and adjusts E by the exact mechanical work
    // Delta(0.5 * rho * v_phi^2), leaving internal energy e_int strictly untouched (local viscous
    // dissipation radiated away, preserving exact disk scale height while leaving shock heating adiabatic).
    std::vector<double> tri_a(nr), tri_b(nr), tri_c(nr), tri_d(nr), tri_x(nr), C_face(nr + 1);
    auto apply_viscosity = [&](std::vector<Cons>& S, double dt) {
        if (!is_jet_mode || nu0 <= 0.0) return;
        for (int j_c = 0; j_c < nt; ++j_c) {
            int j = ng + j_c;
            bool is_noz = (cfg.L_j > 0.0 && j <= j_jet_max);
            // Face diffusivities C_{i_f} (common sin(theta_j) cancelled from both sides)
            for (int i_f = 0; i_f <= nr; ++i_f) {
                if (i_f == 0 && is_noz) { C_face[0] = 0.0; continue; }
                int il = ng + i_f - 1, ir = ng + i_f;
                double rl = (i_f == 0) ? (S[idx(ng, j)].rho * in_rho_fac[0]) : S[idx(il, j)].rho;
                double rr = (i_f == nr) ? S[idx(ng + nr - 1, j)].rho : S[idx(ir, j)].rho;
                if (i_f == nr) {
                    Prim wout = cons_to_prim(S[idx(ng + nr - 1, j)], inv_Rcell[idx(ng + nr - 1, j)], cfg.gam, cfg.rho_floor, cfg.p_floor, false);
                    if (wout.vr < 0.0 && wout.tr < 0.01) rr = outer_amb_cons[0 * ntt + j].rho;
                    else rr = wout.rho * std::pow(rc[ng + nr] / rc[ng + nr - 1], -cfg.beta);
                }
                double rho_f = std::sqrt(std::max(rl * rr, cfg.rho_floor * cfg.rho_floor));
                double rf = re[ng + i_f];
                double Ar = Ar_tbl[i_f * ntt + j];
                C_face[i_f] = (rf * rf * rho_f * nu_face[i_f] * Ar) / (rc[ir] - rc[il]);
            }

            // Build tridiagonal system for omega_i = v_phi / r_i
            for (int i_c = 0; i_c < nr; ++i_c) {
                int i = ng + i_c;
                int id = idx(i, j);
                double rho = std::max(S[id].rho, cfg.rho_floor);
                double vp_old = S[id].Lphi * inv_Rcell[id] / rho;
                double om_old = vp_old / rc[i];
                double M = vol[id] * rho * rc[i] * rc[i];

                double a_i = -dt * C_face[i_c];
                double c_i = -dt * C_face[i_c + 1];
                double b_i = M + dt * (C_face[i_c] + C_face[i_c + 1]);
                double d_i = M * om_old;

                if (i_c == 0) {
                    a_i = 0.0;
                    if (!is_noz) {
                        // omega_{-1} = alpha_in_om * omega_0 -> flux term -C0*(omega_0 - alpha_in*omega_0)
                        b_i = M + dt * (C_face[1] + C_face[0] * (1.0 - alpha_in_om));
                    }
                }
                if (i_c == nr - 1) {
                    c_i = 0.0;
                    Prim wout = cons_to_prim(S[id], inv_Rcell[id], cfg.gam, cfg.rho_floor, cfg.p_floor, false);
                    if (wout.vr < 0.0 && wout.tr < 0.01) {
                        d_i += dt * C_face[nr] * outer_amb_om[j];
                    } else {
                        b_i = M + dt * (C_face[nr - 1] + C_face[nr] * (1.0 - alpha_out_om));
                    }
                }
                tri_a[i_c] = a_i; tri_b[i_c] = b_i; tri_c[i_c] = c_i; tri_d[i_c] = d_i;
            }
            // Thomas algorithm
            for (int i_c = 1; i_c < nr; ++i_c) {
                double m = tri_a[i_c] / tri_b[i_c - 1];
                tri_b[i_c] -= m * tri_c[i_c - 1];
                tri_d[i_c] -= m * tri_d[i_c - 1];
            }
            tri_x[nr - 1] = tri_d[nr - 1] / tri_b[nr - 1];
            for (int i_c = nr - 2; i_c >= 0; --i_c) {
                tri_x[i_c] = (tri_d[i_c] - tri_c[i_c] * tri_x[i_c + 1]) / tri_b[i_c];
            }
            // Update Lphi and mechanical azimuthal KE (keeping internal energy strictly unchanged)
            for (int i_c = 0; i_c < nr; ++i_c) {
                int i = ng + i_c;
                int id = idx(i, j);
                double rho = std::max(S[id].rho, cfg.rho_floor);
                double vp_old = S[id].Lphi * inv_Rcell[id] / rho;
                double vp_new = rc[i] * tri_x[i_c];
                S[id].Lphi = rho * Rcell[id] * vp_new;
                S[id].E += 0.5 * rho * (vp_new * vp_new - vp_old * vp_old);
            }
        }
    };

    auto apply_cooling = [&](std::vector<Cons>& S, double dt) {
        if (cfg.chi_cool >= 1e5 || !is_jet_mode) return;
        double t_ff0 = std::sqrt(cfg.r_in * cfg.r_in * cfg.r_in / cfg.GM);
        double t_c0 = cfg.chi_cool * t_ff0;
        #pragma omp parallel for collapse(2)
        for (int i = ng; i < ng + nr; ++i) {
            for (int j = ng; j < ng + nt; ++j) {
                int id = idx(i, j);
                Prim w = cons_to_prim(S[id], inv_Rcell[id], cfg.gam, cfg.rho_floor, cfg.p_floor, is_1d);
                double p_eq = cfg.T_eq_fac * P_init[id] * (w.rho / std::max(rho_init[id], cfg.rho_floor));
                if (w.p > p_eq) {
                    double tc_loc = std::max(t_c0 / std::max(w.rho, 1e-4), 1e-4 * dt);
                    double e_int = w.p * inv_gm1;
                    double e_eq = p_eq * inv_gm1;
                    double e_new = e_eq + (e_int - e_eq) * std::exp(-dt / tc_loc);
                    double ke = 0.5 * w.rho * (w.vr * w.vr + w.vt * w.vt + w.vp * w.vp);
                    S[id].E = e_new + ke;
                }
            }
        }
    };

    std::ofstream fcsv(cfg.out_csv);
    if (cfg.mode == "jet" || cfg.mode == "bubble") {
        fcsv << "t,Mdot_in_r0,Mdot_in_3r0,r_head,theta_c_deg,theta_c_tr_deg,E_cocoon,broken_out"
             << ",Mdot_in_r0_gt_thj,Mdot_in_3r0_gt_thj"
             << ",Mdot_in_r0_gt15,Mdot_in_r0_gt30,Mdot_in_r0_gt45"
             << ",Mdot_in_3r0_gt15,Mdot_in_3r0_gt30,Mdot_in_3r0_gt45"
             << ",rho_eq_r0,rho_45_r0,rho_pole_r0,rho_eq_3r0,rho_45_3r0\n";
    } else if (cfg.mode == "sedov") {
        fcsv << "t,r_shock,E_tot\n";
    } else if (cfg.mode == "bondi") {
        fcsv << "t,Mdot_in,Mdot_exact,max_rel_err_rho\n";
    }

    int i_3r = ng;
    while (i_3r < ng + nr - 1 && rc[i_3r] < 3.0 * cfg.r_in) ++i_3r;
    int j45 = ng + nt / 2;

    double t = 0.0;
    double dt_diag = cfg.t_end / std::max(cfg.n_diag, 1);
    double next_diag = 0.0;
    int step = 0;

    auto write_diag = [&]() {
        if (cfg.mode == "jet" || cfg.mode == "bubble") {
            double Mdot_r0 = 0.0, Mdot_3r0 = 0.0;
            double Mdot_r0_gt_thj = 0.0, Mdot_3r0_gt_thj = 0.0;
            double Mdot_r0_gt15 = 0.0, Mdot_r0_gt30 = 0.0, Mdot_r0_gt45 = 0.0;
            double Mdot_3r0_gt15 = 0.0, Mdot_3r0_gt30 = 0.0, Mdot_3r0_gt45 = 0.0;
            double th15 = 15.0 * PI / 180.0, th30 = 30.0 * PI / 180.0, th45 = 45.0 * PI / 180.0;
            double r_head = cfg.r_in, th_c = 0.0, th_c_tr = 0.0, E_coc = 0.0;
            for (int j = ng; j < ng + nt; ++j) {
                Prim w0 = cons_to_prim(U[idx(ng, j)], inv_Rcell[idx(ng, j)], cfg.gam, cfg.rho_floor, cfg.p_floor, is_1d);
                double A_c0 = Ar_tbl[0 * ntt + j] * (rc[ng] * rc[ng]) / (re[ng] * re[ng]);
                double dM0 = (w0.vr < 0.0) ? (2.0 * (-w0.rho * w0.vr) * A_c0) : 0.0;
                if (cfg.L_j <= 0.0 || j > j_jet_max) Mdot_r0 += dM0;
                if (j > j_jet_max) Mdot_r0_gt_thj += dM0;
                if (tc[j] > th15) Mdot_r0_gt15 += dM0;
                if (tc[j] > th30) Mdot_r0_gt30 += dM0;
                if (tc[j] > th45) Mdot_r0_gt45 += dM0;

                Prim w3 = cons_to_prim(U[idx(i_3r, j)], inv_Rcell[idx(i_3r, j)], cfg.gam, cfg.rho_floor, cfg.p_floor, is_1d);
                double A_c3 = Ar_tbl[(i_3r - ng) * ntt + j] * (rc[i_3r] * rc[i_3r]) / (re[i_3r] * re[i_3r]);
                double dM3 = (w3.vr < 0.0) ? (2.0 * (-w3.rho * w3.vr) * A_c3) : 0.0;
                Mdot_3r0 += dM3;
                if (j > j_jet_max) Mdot_3r0_gt_thj += dM3;
                if (tc[j] > th15) Mdot_3r0_gt15 += dM3;
                if (tc[j] > th30) Mdot_3r0_gt30 += dM3;
                if (tc[j] > th45) Mdot_3r0_gt45 += dM3;
            }
            for (int i = ng; i < ng + nr; ++i) {
                for (int j = ng; j < ng + nt; ++j) {
                    int id = idx(i, j);
                    Prim w = cons_to_prim(U[id], inv_Rcell[id], cfg.gam, cfg.rho_floor, cfg.p_floor, is_1d);
                    if (w.tr > 0.01 && rc[i] > r_head) r_head = rc[i];
                    if (w.tr > 0.01 && rc[i] >= 1.5 * cfg.r_in && tc[j] > th_c_tr) th_c_tr = tc[j];
                    if (w.p > 2.5 * P_init[id] || w.tr > 0.01) {
                        if (rc[i] >= 1.5 * cfg.r_in && rc[i] <= 12.0 * cfg.r_in && tc[j] > th_c) th_c = tc[j];
                        double e_ex = (w.p - P_init[id]) * inv_gm1 + 0.5 * w.rho * (w.vr * w.vr + w.vt * w.vt);
                        if (e_ex > 0.0) E_coc += 2.0 * e_ex * vol[id];
                    }
                }
            }
            double rho_eq0 = U[idx(ng, ng + nt - 1)].rho;
            double rho_450 = U[idx(ng, j45)].rho;
            double rho_po0 = U[idx(ng, ng)].rho;
            double rho_eq3 = U[idx(i_3r, ng + nt - 1)].rho;
            double rho_453 = U[idx(i_3r, j45)].rho;
            int brk = (r_head >= 0.85 * cfg.r_out) ? 1 : 0;
            fcsv << t << "," << Mdot_r0 << "," << Mdot_3r0 << "," << r_head << ","
                 << th_c * 180.0 / PI << "," << th_c_tr * 180.0 / PI << "," << E_coc << "," << brk
                 << "," << Mdot_r0_gt_thj << "," << Mdot_3r0_gt_thj
                 << "," << Mdot_r0_gt15 << "," << Mdot_r0_gt30 << "," << Mdot_r0_gt45
                 << "," << Mdot_3r0_gt15 << "," << Mdot_3r0_gt30 << "," << Mdot_3r0_gt45
                 << "," << rho_eq0 << "," << rho_450 << "," << rho_po0
                 << "," << rho_eq3 << "," << rho_453 << "\n";
        } else if (cfg.mode == "sedov") {
            double r_sh = cfg.r_in, p_max = 0.0, E_tot = 0.0;
            for (int i = ng; i < ng + nr; ++i) {
                Prim w = cons_to_prim(U[idx(i, ng)], inv_Rcell[idx(i, ng)], cfg.gam, cfg.rho_floor, cfg.p_floor, is_1d);
                if (w.p > p_max) { p_max = w.p; r_sh = rc[i]; }
                for (int j = ng; j < ng + nt; ++j) E_tot += 2.0 * U[idx(i, j)].E * vol[idx(i, j)];
            }
            fcsv << t << "," << r_sh << "," << E_tot << "\n";
        } else if (cfg.mode == "bondi") {
            double Mdot_in = 0.0, max_err = 0.0;
            for (int j = ng; j < ng + nt; ++j) {
                Prim w0 = cons_to_prim(U[idx(ng, j)], inv_Rcell[idx(ng, j)], cfg.gam, cfg.rho_floor, cfg.p_floor, is_1d);
                double A_c0 = Ar_tbl[0 * ntt + j] * (rc[ng] * rc[ng]) / (re[ng] * re[ng]);
                Mdot_in += 2.0 * (-w0.rho * w0.vr) * A_c0;
            }
            for (int i = ng; i < ng + nr; ++i) {
                double rh = bondi_exact_rho[i - ng];
                double err = std::abs(U[idx(i, ng + nt / 2)].rho - rh) / rh;
                if (!std::isfinite(err)) max_err = err;
                else max_err = std::max(max_err, err);
            }
            fcsv << t << "," << Mdot_in << "," << bondi_Mdot_exact << "," << max_err << "\n";
        }
    };

    apply_bcs(U);
    write_diag();
    next_diag += dt_diag;

    double dt_jet_cap = 1e30;
    if ((cfg.mode == "jet" || cfg.mode == "bubble") && cfg.L_j > 0.0) {
        double cs_j = std::sqrt(cfg.gam * w_jet.p / w_jet.rho);
        dt_jet_cap = dr_cell[ng] / (std::abs(w_jet.vr) + cs_j + 1e-30);
    }

    while (t < cfg.t_end - 1e-12 * cfg.t_end) {
        double inv_dt_max = 0.0;
        #pragma omp parallel for reduction(max:inv_dt_max) collapse(2)
        for (int i = ng; i < ng + nr; ++i) {
            for (int j = ng; j < ng + nt; ++j) {
                int id = idx(i, j);
                Prim w = cons_to_prim(U[id], inv_Rcell[id], cfg.gam, cfg.rho_floor, cfg.p_floor, is_1d);
                double cs = std::sqrt(cfg.gam * w.p / w.rho);
                double inv_dt = (std::abs(w.vr) + cs) / dr_cell[i];
                if (!is_1d) inv_dt += (std::abs(w.vt) + cs) / (rc[i] * dth);
                if (inv_dt > inv_dt_max) inv_dt_max = inv_dt;
            }
        }
        double dt_min = std::min(1.0 / std::max(inv_dt_max, 1e-30), dt_jet_cap);
        double dt = cfg.cfl * dt_min;
        if (t + dt > cfg.t_end) dt = cfg.t_end - t;

        // Strang-split implicit radial viscosity + SSP-RK2 HLLC hydro + cooling
        if (is_jet_mode) apply_viscosity(U, 0.5 * dt);
        U0 = U;
        apply_bcs(U0);
        compute_rhs(U0, U1, dt);
        apply_bcs(U1);
        compute_rhs(U1, U, dt);
        #pragma omp parallel for collapse(2)
        for (int i = ng; i < ng + nr; ++i) {
            for (int j = ng; j < ng + nt; ++j) {
                int id = idx(i, j);
                U[id].rho    = 0.5 * (U0[id].rho    + U[id].rho);
                U[id].mr     = 0.5 * (U0[id].mr     + U[id].mr);
                U[id].mt     = 0.5 * (U0[id].mt     + U[id].mt);
                U[id].Lphi   = 0.5 * (U0[id].Lphi   + U[id].Lphi);
                U[id].E      = 0.5 * (U0[id].E      + U[id].E);
                U[id].rho_tr = 0.5 * (U0[id].rho_tr + U[id].rho_tr);
            }
        }
        if (is_jet_mode) apply_viscosity(U, 0.5 * dt);
        apply_cooling(U, dt);
        t += dt;
        ++step;
        if (t >= next_diag - 1e-12 || t >= cfg.t_end - 1e-12) {
            write_diag();
            next_diag += dt_diag;
        }
    }
    fcsv.close();

    if (!cfg.out_snap.empty()) {
        std::ofstream fs(cfg.out_snap);
        if (cfg.mode == "sod") {
            fs << "x,rho,vx,p\n";
            for (int i = ng; i < ng + nr; ++i) {
                Prim w = cons_to_prim(U[idx(i, ng)], inv_Rcell[idx(i, ng)], cfg.gam, cfg.rho_floor, cfg.p_floor, is_1d);
                fs << rc[i] << "," << w.rho << "," << w.vr << "," << w.p << "\n";
            }
        } else {
            fs << "r,theta,rho,vr,vt,vp,p,tr\n";
            for (int i = ng; i < ng + nr; ++i)
                for (int j = ng; j < ng + nt; ++j) {
                    int id = idx(i, j);
                    Prim w = cons_to_prim(U[id], inv_Rcell[id], cfg.gam, cfg.rho_floor, cfg.p_floor, is_1d);
                    fs << rc[i] << "," << tc[j] << "," << w.rho << "," << w.vr << "," << w.vt << "," << w.vp << "," << w.p << "," << w.tr << "\n";
                }
        }
        fs.close();
    }
    std::cout << "mode=" << cfg.mode << " grid=" << nr << "x" << nt << " steps=" << step << " t_end=" << t << "\n";
    return 0;
}
