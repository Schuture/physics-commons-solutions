// 2D Axisymmetric Spherical-Polar (r, theta) HLLC Finite-Volume Hydro Solver for PC-002282
// Supports modes: sod (1D Cartesian), sedov (2D spherical), bondi (steady spherical gravity),
//                 bubble (isotropic/collimated uniform cocoon), jet (flattened gravitating cooling nucleus).
// Build: g++ -O3 -fopenmp -std=c++17 jet2d_hllc.cpp -o jet2d_hllc -lm
// Run cap: OMP_NUM_THREADS=2

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <omp.h>

static constexpr double PI = 3.14159265358979323846;

struct Prim {
    double rho, vr, vt, p, tr; // tr = passive jet tracer [0,1]
};

struct Cons {
    double rho, mr, mt, E, rho_tr;
};

struct Config {
    std::string mode = "jet";
    int nr = 128, nt = 64;
    double r_in = 1.0, r_out = 50.0;
    double gam = 5.0 / 3.0;
    double t_end = 10.0;
    double cfl = 0.35;
    double GM = 1.0;
    // Jet params (normalized units: r0=1, rho0=1, vK(r0)=sqrt(GM/r0)=1)
    double theta_j_deg = 15.0;
    double L_j = 1.0;       // total two-sided luminosity
    double v_j = 10.0;      // injection speed
    double M_j = 10.0;      // injection Mach number
    double rho_j_floor = 1e-4;
    // Nucleus params
    double beta = 1.5;      // radial density slope rho ~ r^-beta
    double h_over_r = 0.25; // equatorial disk aspect ratio H/R
    double delta_p = 0.1;   // polar-to-equatorial density ratio
    double chi_cool = 1e9;  // cooling ratio t_cool(r0)/t_ff(r0) (>=1e6 means adiabatic)
    double T_eq_fac = 0.1;  // cooling equilibrium pressure factor relative to P_init
    double v_in_frac = 0.5; // initial equatorial infall speed / v_K(r)
    double p_floor = 1e-10;
    double rho_floor = 1e-10;
    std::string out_csv = "diag.csv";
    std::string out_snap = "";
    int n_diag = 50;
};

inline Prim cons_to_prim(const Cons& u, double gam, double rho_fl, double p_fl) {
    double rho = std::max(u.rho, rho_fl);
    double vr = u.mr / rho;
    double vt = u.mt / rho;
    double ke = 0.5 * rho * (vr * vr + vt * vt);
    double eint = u.E - ke;
    double p = std::max((gam - 1.0) * eint, p_fl);
    double tr = std::clamp(u.rho_tr / rho, 0.0, 1.0);
    return {rho, vr, vt, p, tr};
}

inline Cons prim_to_cons(const Prim& w, double gam) {
    double ke = 0.5 * w.rho * (w.vr * w.vr + w.vt * w.vt);
    return {w.rho, w.rho * w.vr, w.rho * w.vt, w.p / (gam - 1.0) + ke, w.rho * w.tr};
}

inline double minmod(double a, double b) {
    if (a * b <= 0.0) return 0.0;
    return (std::abs(a) < std::abs(b)) ? a : b;
}

inline double vanleer(double a, double b) {
    if (a * b <= 0.0) return 0.0;
    return 2.0 * a * b / (a + b);
}

// 1D HLLC Riemann solver along normal direction (vn = normal vel, vt = transverse vel)
inline void hllc_flux(const Prim& wl, const Prim& wr, bool radial, double gam,
                      double& f_rho, double& f_mn, double& f_mt, double& f_E, double& f_tr) {
    double unl = radial ? wl.vr : wl.vt;
    double utl = radial ? wl.vt : wl.vr;
    double unr = radial ? wr.vr : wr.vt;
    double utr = radial ? wr.vt : wr.vr;

    double cl = std::sqrt(gam * wl.p / wl.rho);
    double cr = std::sqrt(gam * wr.p / wr.rho);

    // PVRS pressure estimate for robust wave speeds (Toro 2009 Eq. 10.61)
    double p_bar = 0.5 * (wl.p + wr.p);
    double rho_bar = 0.5 * (wl.rho + wr.rho);
    double c_bar = 0.5 * (cl + cr);
    double p_star = std::max(0.0, p_bar - 0.5 * (unr - unl) * rho_bar * c_bar);

    auto q_k = [gam](double ps, double pk) {
        if (ps <= pk) return 1.0;
        return std::sqrt(1.0 + (gam + 1.0) / (2.0 * gam) * (ps / pk - 1.0));
    };

    double sl = unl - cl * q_k(p_star, wl.p);
    double sr = unr + cr * q_k(p_star, wr.p);
    // Einfeldt safeguard
    sl = std::min(sl, std::min(unl - cl, unr - cr));
    sr = std::max(sr, std::max(unl + cl, unr + cr));

    double num = wr.p - wl.p + wl.rho * unl * (sl - unl) - wr.rho * unr * (sr - unr);
    double den = wl.rho * (sl - unl) - wr.rho * (sr - unr);
    double sm = (std::abs(den) > 1e-30) ? (num / den) : 0.5 * (unl + unr);

    double El = wl.p / (gam - 1.0) + 0.5 * wl.rho * (unl * unl + utl * utl);
    double Er = wr.p / (gam - 1.0) + 0.5 * wr.rho * (unr * unr + utr * utr);

    if (sl >= 0.0) {
        f_rho = wl.rho * unl;
        f_mn = wl.rho * unl * unl + wl.p;
        f_mt = wl.rho * unl * utl;
        f_E = (El + wl.p) * unl;
        f_tr = wl.rho * wl.tr * unl;
    } else if (sr <= 0.0) {
        f_rho = wr.rho * unr;
        f_mn = wr.rho * unr * unr + wr.p;
        f_mt = wr.rho * unr * utr;
        f_E = (Er + wr.p) * unr;
        f_tr = wr.rho * wr.tr * unr;
    } else if (sm >= 0.0) {
        double d = sl - sm;
        double fac = (std::abs(d) > 1e-30) ? (wl.rho * (sl - unl) / d) : wl.rho;
        double u_rho = fac;
        double u_mn = fac * sm;
        double u_mt = fac * utl;
        double u_E = fac * (El / wl.rho + (sm - unl) * (sm + wl.p / (wl.rho * (sl - unl))));
        double u_tr = fac * wl.tr;
        f_rho = wl.rho * unl + sl * (u_rho - wl.rho);
        f_mn = wl.rho * unl * unl + wl.p + sl * (u_mn - wl.rho * unl);
        f_mt = wl.rho * unl * utl + sl * (u_mt - wl.rho * utl);
        f_E = (El + wl.p) * unl + sl * (u_E - El);
        f_tr = wl.rho * wl.tr * unl + sl * (u_tr - wl.rho * wl.tr);
    } else {
        double d = sr - sm;
        double fac = (std::abs(d) > 1e-30) ? (wr.rho * (sr - unr) / d) : wr.rho;
        double u_rho = fac;
        double u_mn = fac * sm;
        double u_mt = fac * utr;
        double u_E = fac * (Er / wr.rho + (sm - unr) * (sm + wr.p / (wr.rho * (sr - unr))));
        double u_tr = fac * wr.tr;
        f_rho = wr.rho * unr + sr * (u_rho - wr.rho);
        f_mn = wr.rho * unr * unr + wr.p + sr * (u_mn - wr.rho * unr);
        f_mt = wr.rho * unr * utr + sr * (u_mt - wr.rho * utr);
        f_E = (Er + wr.p) * unr + sr * (u_E - Er);
        f_tr = wr.rho * wr.tr * unr + sr * (u_tr - wr.rho * wr.tr);
    }
}

// Exact steady spherical Bondi accretion profile (returns (rho, vr, p) at radius r)
// Normalized: GM=1, rho_inf=1, c_inf=1 => r_B = GM/c_inf^2 = 1, r_s = (5 - 3 gam)/4 * r_B
static void solve_bondi_profile(double r, double gam, double GM, double rho_inf, double c_inf,
                                double& rho_out, double& vr_out, double& p_out) {
    double r_B = GM / (c_inf * c_inf);
    double lam = (std::abs(gam - 5.0 / 3.0) < 1e-6) ? 0.25 :
                 std::pow(0.5, (gam + 1.0) / (2.0 * (gam - 1.0))) *
                 std::pow((5.0 - 3.0 * gam) / 4.0, -(5.0 - 3.0 * gam) / (2.0 * (gam - 1.0)));
    double Mdot = 4.0 * PI * lam * rho_inf * c_inf * r_B * r_B;
    double r_s = (5.0 - 3.0 * gam) / 4.0 * r_B;
    // Bernoulli: 0.5 * v^2 + c_inf^2/(gam-1) * (rho_r^(gam-1) - 1) - GM/r = 0
    // with rho_r = Mdot / (4 pi r^2 |v| rho_inf)
    double K = Mdot / (4.0 * PI * r * r * rho_inf);
    auto f = [&](double v) {
        double rr = K / v;
        return 0.5 * v * v + c_inf * c_inf / (gam - 1.0) * (std::pow(rr, gam - 1.0) - 1.0) - GM / r;
    };
    // Sonic speed at r: solve df/dv = 0 => v^2 = c_inf^2 * (K/v)^(gam-1) => v_min^(gam+1) = c_inf^2 * K^(gam-1)
    double v_min = std::pow(c_inf * c_inf * std::pow(K, gam - 1.0), 1.0 / (gam + 1.0));
    double lo, hi;
    if (r <= r_s) {
        // Supersonic inward branch: v > v_min
        lo = v_min;
        hi = std::max(10.0 * v_min, 5.0 * std::sqrt(2.0 * GM / r + c_inf * c_inf));
        while (f(hi) < 0.0) hi *= 2.0;
    } else {
        // Subsonic outer branch: 0 < v < v_min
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

static inline double rho_nucleus(double r, double th, const Config& c) {
    double cth = std::cos(th);
    double f_ang = c.delta_p + (1.0 - c.delta_p) * std::exp(-(cth * cth) / (2.0 * c.h_over_r * c.h_over_r));
    return std::pow(r / c.r_in, -c.beta) * f_ang;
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
        else if (a == "--v_in_frac") cfg.v_in_frac = next_d();
        else if (a == "--out") cfg.out_csv = argv[++i];
        else if (a == "--snap") cfg.out_snap = argv[++i];
        else if (a == "--n_diag") cfg.n_diag = next_i();
    }

    const int nr = cfg.nr, nt = cfg.nt;
    const int ng = 2; // ghost cells on each side
    const int nrt = nr + 2 * ng, ntt = nt + 2 * ng;
    auto idx = [&](int i, int j) { return i * ntt + j; };

    // Build grid edges
    std::vector<double> re(nrt + 1), rc(nrt), te(ntt + 1), tc(ntt);
    bool is_1d = (cfg.mode == "sod");
    if (is_1d) {
        double dx = (cfg.r_out - cfg.r_in) / nr;
        for (int i = 0; i <= nrt; ++i) re[i] = cfg.r_in + (i - ng) * dx;
        for (int i = 0; i < nrt; ++i) rc[i] = 0.5 * (re[i] + re[i + 1]);
        for (int j = 0; j <= ntt; ++j) te[j] = 0.0;
        for (int j = 0; j < ntt; ++j) tc[j] = 0.5 * PI;
    } else {
        double dlr = std::log(cfg.r_out / cfg.r_in) / nr;
        if (cfg.mode == "sedov") {
            // Linear radial grid for crisp Sedov shock near center
            double dr = (cfg.r_out - cfg.r_in) / nr;
            for (int i = 0; i <= nrt; ++i) re[i] = cfg.r_in + (i - ng) * dr;
        } else {
            for (int i = 0; i <= nrt; ++i) re[i] = cfg.r_in * std::exp((i - ng) * dlr);
        }
        for (int i = 0; i < nrt; ++i) rc[i] = 0.5 * (re[i] + re[i + 1]);
        double dt = (0.5 * PI) / nt;
        for (int j = 0; j <= ntt; ++j) te[j] = (j - ng) * dt;
        for (int j = 0; j < ntt; ++j) tc[j] = 0.5 * (te[j] + te[j + 1]);
    }

    // Exact spherical-polar geometric factors (or Cartesian 1D for Sod)
    std::vector<double> vol(nrt * ntt), Ar(nrt * ntt + ntt), At(nrt * ntt);
    for (int i = 0; i < nrt; ++i) {
        double r0 = std::max(re[i], 0.0), r1 = std::max(re[i + 1], 0.0);
        for (int j = 0; j < ntt; ++j) {
            if (is_1d) {
                vol[idx(i, j)] = re[i + 1] - re[i];
                Ar[idx(i, j)] = 1.0;
                At[idx(i, j)] = 0.0;
            } else {
                double t0 = std::clamp(te[j], 0.0, 0.5 * PI);
                double t1 = std::clamp(te[j + 1], 0.0, 0.5 * PI);
                double dcos = std::cos(t0) - std::cos(t1);
                vol[idx(i, j)] = (2.0 * PI / 3.0) * (r1 * r1 * r1 - r0 * r0 * r0) * std::max(dcos, 1e-30);
                Ar[idx(i, j)] = 2.0 * PI * r0 * r0 * std::max(dcos, 1e-30);
                At[idx(i, j)] = PI * (r1 * r1 - r0 * r0) * std::sin(t0);
            }
        }
    }
    // Right-most Ar face helper
    auto Ar_face = [&](int i_face, int j) {
        if (is_1d) return 1.0;
        double rf = std::max(re[i_face], 0.0);
        double t0 = std::clamp(te[j], 0.0, 0.5 * PI);
        double t1 = std::clamp(te[j + 1], 0.0, 0.5 * PI);
        return 2.0 * PI * rf * rf * std::max(std::cos(t0) - std::cos(t1), 1e-30);
    };
    auto At_face = [&](int i, int j_face) {
        if (is_1d) return 0.0;
        double r0 = std::max(re[i], 0.0), r1 = std::max(re[i + 1], 0.0);
        double tf = std::clamp(te[j_face], 0.0, 0.5 * PI);
        return PI * (r1 * r1 - r0 * r0) * std::sin(tf);
    };

    // Jet nozzle solid angle (one hemisphere: 0 <= th <= th_j; two-sided = 2 * omega_1)
    double th_j_rad = cfg.theta_j_deg * PI / 180.0;
    double A_nozzle_one = 0.0;
    int j_jet_max = -1;
    for (int j = ng; j < ng + nt; ++j) {
        if (tc[j] <= th_j_rad) {
            A_nozzle_one += Ar_face(ng, j);
            j_jet_max = j;
        }
    }
    if (j_jet_max < ng && (cfg.mode == "jet" || cfg.mode == "bubble")) {
        j_jet_max = ng;
        A_nozzle_one = Ar_face(ng, ng);
    }
    double A_nozzle_tot = 2.0 * A_nozzle_one;
    // Jet injection primitive state from L_j (two-sided), v_j, M_j:
    // L_j = A_tot * v_j * (0.5 * rho_j * v_j^2 + gam/(gam-1) * p_j)
    // p_j = rho_j * v_j^2 / (gam * M_j^2)
    double p_over_r_j = cfg.v_j * cfg.v_j / (cfg.gam * cfg.M_j * cfg.M_j);
    double e_flux_per_rho = cfg.v_j * (0.5 * cfg.v_j * cfg.v_j + (cfg.gam / (cfg.gam - 1.0)) * p_over_r_j);
    double rho_j = (A_nozzle_tot > 0 && cfg.L_j > 0.0) ? std::max(cfg.L_j / (A_nozzle_tot * e_flux_per_rho), cfg.rho_j_floor) : 0.0;
    double p_j = rho_j * p_over_r_j;
    Prim w_jet{rho_j, cfg.v_j, 0.0, p_j, 1.0};

    // Initialize state
    std::vector<Cons> U(nrt * ntt), U1(nrt * ntt), U0(nrt * ntt);
    std::vector<double> P_init(nrt * ntt, 1.0), rho_init(nrt * ntt, 1.0);
    double bondi_Mdot_exact = 0.0;
    if (cfg.mode == "bondi") {
        // Exact Bondi at gam=1.4 or 1.5 (strict transonic) with GM=1, rho_inf=1, c_inf=1
        double lam = (std::abs(cfg.gam - 5.0 / 3.0) < 1e-6) ? 0.25 :
                     std::pow(0.5, (cfg.gam + 1.0) / (2.0 * (cfg.gam - 1.0))) *
                     std::pow((5.0 - 3.0 * cfg.gam) / 4.0, -(5.0 - 3.0 * cfg.gam) / (2.0 * (cfg.gam - 1.0)));
        bondi_Mdot_exact = 4.0 * PI * lam;
    }

    for (int i = ng; i < ng + nr; ++i) {
        double r = rc[i];
        for (int j = ng; j < ng + nt; ++j) {
            double th = tc[j];
            Prim w{1.0, 0.0, 0.0, 1.0, 0.0};
            if (cfg.mode == "sod") {
                w = (r < 0.5 * (cfg.r_in + cfg.r_out)) ? Prim{1.0, 0.0, 0.0, 1.0, 1.0} : Prim{0.125, 0.0, 0.0, 0.1, 0.0};
            } else if (cfg.mode == "sedov") {
                // Energy E0 = 1.0 (full sphere; half-sphere = 0.5) inside r < r_init
                double r_init_b = cfg.r_in + 3.0 * (re[ng + 1] - re[ng]);
                double v_ball = (2.0 * PI / 3.0) * (r_init_b * r_init_b * r_init_b - cfg.r_in * cfg.r_in * cfg.r_in);
                double e0 = (r < r_init_b) ? (0.5 / v_ball) : 1e-6 / (cfg.gam - 1.0);
                w = {1.0, 0.0, 0.0, (cfg.gam - 1.0) * e0, (r < r_init_b) ? 1.0 : 0.0};
            } else if (cfg.mode == "bondi") {
                double rh, vr, p;
                solve_bondi_profile(r, cfg.gam, cfg.GM, 1.0, 1.0, rh, vr, p);
                w = {rh, vr, 0.0, p, 0.0};
            } else if (cfg.mode == "bubble") {
                w = {1.0, 0.0, 0.0, 1e-4, 0.0};
            } else { // "jet" in flattened gravitating nucleus
                double rh = rho_nucleus(r, th, cfg);
                // Virial temperature profile: cs^2 = GM / ((beta + 1) * r) -> P ~ rho * GM / (gam*(beta+1)*r)
                double p = rh * cfg.GM / (cfg.gam * (cfg.beta + 1.0) * r);
                // Mild equatorial infall v_r = -v_in_frac * sqrt(GM/r) * exp(-cos^2/(2*H/R^2))
                double cth = std::cos(th);
                double disk_w = std::exp(-(cth * cth) / (2.0 * cfg.h_over_r * cfg.h_over_r));
                double vr = -cfg.v_in_frac * std::sqrt(cfg.GM / r) * disk_w;
                w = {rh, vr, 0.0, p, 0.0};
            }
            U[idx(i, j)] = prim_to_cons(w, cfg.gam);
            P_init[idx(i, j)] = w.p;
            rho_init[idx(i, j)] = w.rho;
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
        // Polar axis (th=0) & equator (th=pi/2): reflection
        for (int i = ng; i < ng + nr; ++i) {
            for (int g = 1; g <= ng; ++g) {
                Cons a = S[idx(i, ng + g - 1)]; a.mt = -a.mt;
                S[idx(i, ng - g)] = a;
                Cons b = S[idx(i, ng + nt - g)]; b.mt = -b.mt;
                S[idx(i, ng + nt - 1 + g)] = b;
            }
        }
        // Radial inner BC
        for (int j = 0; j < ntt; ++j) {
            bool is_jet = (cfg.mode == "jet" || cfg.mode == "bubble") && cfg.L_j > 0.0 && (j >= ng && j <= j_jet_max);
            for (int g = 1; g <= ng; ++g) {
                if (is_jet) {
                    S[idx(ng - g, j)] = prim_to_cons(w_jet, cfg.gam);
                } else if (cfg.mode == "sedov") {
                    Cons a = S[idx(ng + g - 1, j)]; a.mr = -a.mr;
                    S[idx(ng - g, j)] = a;
                } else if (cfg.mode == "bondi") {
                    double rh, vr, p;
                    solve_bondi_profile(std::max(rc[ng - g], 0.05 * cfg.r_in), cfg.gam, cfg.GM, 1.0, 1.0, rh, vr, p);
                    S[idx(ng - g, j)] = prim_to_cons({rh, vr, 0.0, p, 0.0}, cfg.gam);
                } else {
                    // Diode accretion sink (allows inflow, blocks unphysical outflow from BH!)
                    Prim w = cons_to_prim(S[idx(ng, j)], cfg.gam, cfg.rho_floor, cfg.p_floor);
                    if (w.vr > 0.0) w.vr = 0.0;
                    w.tr = 0.0;
                    S[idx(ng - g, j)] = prim_to_cons(w, cfg.gam);
                }
            }
            // Radial outer BC
            for (int g = 1; g <= ng; ++g) {
                if (cfg.mode == "bondi") {
                    double rh, vr, p;
                    solve_bondi_profile(rc[ng + nr - 1 + g], cfg.gam, cfg.GM, 1.0, 1.0, rh, vr, p);
                    S[idx(ng + nr - 1 + g, j)] = prim_to_cons({rh, vr, 0.0, p, 0.0}, cfg.gam);
                } else if (cfg.mode == "jet") {
                    Prim w = cons_to_prim(S[idx(ng + nr - 1, j)], cfg.gam, cfg.rho_floor, cfg.p_floor);
                    // Feed outer ambient disk gently if inflowing, zero-gradient if outflowing
                    if (w.vr < 0.0) {
                        double r_g = rc[ng + nr - 1 + g];
                        double rh = rho_nucleus(r_g, tc[j], cfg);
                        double p = rh * cfg.GM / (cfg.gam * (cfg.beta + 1.0) * r_g);
                        double cth = std::cos(tc[j]);
                        double dw = std::exp(-(cth * cth) / (2.0 * cfg.h_over_r * cfg.h_over_r));
                        S[idx(ng + nr - 1 + g, j)] = prim_to_cons({rh, -cfg.v_in_frac * std::sqrt(cfg.GM / r_g) * dw, 0.0, p, 0.0}, cfg.gam);
                    } else {
                        S[idx(ng + nr - 1 + g, j)] = S[idx(ng + nr - 1, j)];
                    }
                } else {
                    S[idx(ng + nr - 1 + g, j)] = S[idx(ng + nr - 1, j)];
                }
            }
        }
    };

    // RHS buffers
    std::vector<Prim> W(nrt * ntt);
    std::vector<double> Fr_r((nr + 1) * ntt), Fr_mn((nr + 1) * ntt), Fr_mt((nr + 1) * ntt), Fr_E((nr + 1) * ntt), Fr_tr((nr + 1) * ntt);
    std::vector<double> Ft_r(nr * (nt + 1)), Ft_mn(nr * (nt + 1)), Ft_mt(nr * (nt + 1)), Ft_E(nr * (nt + 1)), Ft_tr(nr * (nt + 1));

    auto compute_rhs = [&](const std::vector<Cons>& S, std::vector<Cons>& dU, double dt) {
        #pragma omp parallel for collapse(2)
        for (int i = 0; i < nrt; ++i)
            for (int j = 0; j < ntt; ++j)
                W[idx(i, j)] = cons_to_prim(S[idx(i, j)], cfg.gam, cfg.rho_floor, cfg.p_floor);

        // Radial fluxes (face i_f in [0..nr], between cell ng+i_f-1 and ng+i_f)
        #pragma omp parallel for
        for (int i_f = 0; i_f <= nr; ++i_f) {
            int il = ng + i_f - 1, ir = ng + i_f;
            for (int j = ng; j < ng + nt; ++j) {
                Prim wl, wr;
                auto recon = [&](double qm, double q0, double qp, double& ql, double& qr) {
                    double s = vanleer(q0 - qm, qp - q0);
                    ql = q0 - 0.5 * s; qr = q0 + 0.5 * s;
                };
                double tmp;
                // Left state (right edge of cell il)
                recon(W[idx(il - 1, j)].rho, W[idx(il, j)].rho, W[idx(ir, j)].rho, tmp, wl.rho);
                recon(W[idx(il - 1, j)].vr,  W[idx(il, j)].vr,  W[idx(ir, j)].vr,  tmp, wl.vr);
                recon(W[idx(il - 1, j)].vt,  W[idx(il, j)].vt,  W[idx(ir, j)].vt,  tmp, wl.vt);
                recon(W[idx(il - 1, j)].p,   W[idx(il, j)].p,   W[idx(ir, j)].p,   tmp, wl.p);
                recon(W[idx(il - 1, j)].tr,  W[idx(il, j)].tr,  W[idx(ir, j)].tr,  tmp, wl.tr);
                // Right state (left edge of cell ir)
                recon(W[idx(il, j)].rho, W[idx(ir, j)].rho, W[idx(ir + 1, j)].rho, wr.rho, tmp);
                recon(W[idx(il, j)].vr,  W[idx(ir, j)].vr,  W[idx(ir + 1, j)].vr,  wr.vr,  tmp);
                recon(W[idx(il, j)].vt,  W[idx(ir, j)].vt,  W[idx(ir + 1, j)].vt,  wr.vt,  tmp);
                recon(W[idx(il, j)].p,   W[idx(ir, j)].p,   W[idx(ir + 1, j)].p,   wr.p,   tmp);
                recon(W[idx(il, j)].tr,  W[idx(ir, j)].tr,  W[idx(ir + 1, j)].tr,  wr.tr,  tmp);
                wl.rho = std::max(wl.rho, cfg.rho_floor); wr.rho = std::max(wr.rho, cfg.rho_floor);
                wl.p = std::max(wl.p, cfg.p_floor); wr.p = std::max(wr.p, cfg.p_floor);
                wl.tr = std::clamp(wl.tr, 0.0, 1.0); wr.tr = std::clamp(wr.tr, 0.0, 1.0);

                double fr, fmn, fmt, fE, ftr;
                hllc_flux(wl, wr, true, cfg.gam, fr, fmn, fmt, fE, ftr);
                double A = Ar_face(ng + i_f, j);
                int k = i_f * ntt + j;
                Fr_r[k] = fr * A; Fr_mn[k] = fmn * A; Fr_mt[k] = fmt * A; Fr_E[k] = fE * A; Fr_tr[k] = ftr * A;
            }
        }

        // Polar fluxes (skip for 1D Sod)
        if (!is_1d) {
            #pragma omp parallel for
            for (int i_c = 0; i_c < nr; ++i_c) {
                int i = ng + i_c;
                for (int j_f = 0; j_f <= nt; ++j_f) {
                    int jl = ng + j_f - 1, jr = ng + j_f;
                    double A = At_face(i, ng + j_f);
                    int k = i_c * (nt + 1) + j_f;
                    if (A <= 1e-30) {
                        Ft_r[k] = Ft_mn[k] = Ft_mt[k] = Ft_E[k] = Ft_tr[k] = 0.0;
                        continue;
                    }
                    Prim wl, wr;
                    double tmp;
                    auto recon = [&](double qm, double q0, double qp, double& ql, double& qr) {
                        double s = vanleer(q0 - qm, qp - q0);
                        ql = q0 - 0.5 * s; qr = q0 + 0.5 * s;
                    };
                    recon(W[idx(i, jl - 1)].rho, W[idx(i, jl)].rho, W[idx(i, jr)].rho, tmp, wl.rho);
                    recon(W[idx(i, jl - 1)].vr,  W[idx(i, jl)].vr,  W[idx(i, jr)].vr,  tmp, wl.vr);
                    recon(W[idx(i, jl - 1)].vt,  W[idx(i, jl)].vt,  W[idx(i, jr)].vt,  tmp, wl.vt);
                    recon(W[idx(i, jl - 1)].p,   W[idx(i, jl)].p,   W[idx(i, jr)].p,   tmp, wl.p);
                    recon(W[idx(i, jl - 1)].tr,  W[idx(i, jl)].tr,  W[idx(i, jr)].tr,  tmp, wl.tr);
                    recon(W[idx(i, jl)].rho, W[idx(i, jr)].rho, W[idx(i, jr + 1)].rho, wr.rho, tmp);
                    recon(W[idx(i, jl)].vr,  W[idx(i, jr)].vr,  W[idx(i, jr + 1)].vr,  wr.vr,  tmp);
                    recon(W[idx(i, jl)].vt,  W[idx(i, jr)].vt,  W[idx(i, jr + 1)].vt,  wr.vt,  tmp);
                    recon(W[idx(i, jl)].p,   W[idx(i, jr)].p,   W[idx(i, jr + 1)].p,   wr.p,   tmp);
                    recon(W[idx(i, jl)].tr,  W[idx(i, jr)].tr,  W[idx(i, jr + 1)].tr,  wr.tr,  tmp);
                    wl.rho = std::max(wl.rho, cfg.rho_floor); wr.rho = std::max(wr.rho, cfg.rho_floor);
                    wl.p = std::max(wl.p, cfg.p_floor); wr.p = std::max(wr.p, cfg.p_floor);
                    wl.tr = std::clamp(wl.tr, 0.0, 1.0); wr.tr = std::clamp(wr.tr, 0.0, 1.0);
                    double fr, fmn, fmt, fE, ftr;
                    hllc_flux(wl, wr, false, cfg.gam, fr, fmn, fmt, fE, ftr);
                    // Note: hllc_flux returns f_mn (theta mom), f_mt (r mom)
                    Ft_r[k] = fr * A; Ft_mt[k] = fmn * A; Ft_mn[k] = fmt * A; Ft_E[k] = fE * A; Ft_tr[k] = ftr * A;
                }
            }
        }

        // Update dU = S + dt * RHS
        bool has_grav = (cfg.mode == "bondi" || cfg.mode == "jet");
        #pragma omp parallel for collapse(2)
        for (int i_c = 0; i_c < nr; ++i_c) {
            for (int j_c = 0; j_c < nt; ++j_c) {
                int i = ng + i_c, j = ng + j_c;
                int id = idx(i, j);
                double V = vol[id];
                int kr0 = i_c * ntt + j, kr1 = (i_c + 1) * ntt + j;
                double div_r = -(Fr_r[kr1] - Fr_r[kr0]) / V;
                double div_mr = -(Fr_mn[kr1] - Fr_mn[kr0]) / V;
                double div_mt = -(Fr_mt[kr1] - Fr_mt[kr0]) / V;
                double div_E = -(Fr_E[kr1] - Fr_E[kr0]) / V;
                double div_tr = -(Fr_tr[kr1] - Fr_tr[kr0]) / V;

                if (!is_1d) {
                    int kt0 = i_c * (nt + 1) + j_c, kt1 = i_c * (nt + 1) + j_c + 1;
                    div_r  -= (Ft_r[kt1] - Ft_r[kt0]) / V;
                    div_mr -= (Ft_mn[kt1] - Ft_mn[kt0]) / V;
                    div_mt -= (Ft_mt[kt1] - Ft_mt[kt0]) / V;
                    div_E  -= (Ft_E[kt1] - Ft_E[kt0]) / V;
                    div_tr -= (Ft_tr[kt1] - Ft_tr[kt0]) / V;

                    const Prim& w = W[id];
                    double r = rc[i];
                    // Exact discrete geometric pressure source terms -> zero residual for constant P!
                    double Ar0 = Ar_face(i, j), Ar1 = Ar_face(i + 1, j);
                    double At0 = At_face(i, j), At1 = At_face(i, j + 1);
                    div_mr += w.p * (Ar1 - Ar0) / V + w.rho * w.vt * w.vt / r;
                    div_mt += w.p * (At1 - At0) / V - w.rho * w.vr * w.vt / r;

                    if (has_grav) {
                        double g = -cfg.GM / (r * r);
                        div_mr += w.rho * g;
                        div_E += w.rho * w.vr * g;
                    }
                }
                Cons out;
                out.rho = std::max(S[id].rho + dt * div_r, cfg.rho_floor);
                out.mr = S[id].mr + dt * div_mr;
                out.mt = S[id].mt + dt * div_mt;
                out.rho_tr = std::clamp(S[id].rho_tr + dt * div_tr, 0.0, out.rho);
                double ke = 0.5 * (out.mr * out.mr + out.mt * out.mt) / out.rho;
                out.E = std::max(S[id].E + dt * div_E, ke + cfg.p_floor / (cfg.gam - 1.0));
                dU[id] = out;
            }
        }
    };

    auto apply_cooling = [&](std::vector<Cons>& S, double dt) {
        if (cfg.chi_cool >= 1e5 || cfg.mode != "jet") return;
        // Free-fall cooling calibration at r_in: t_ff(r_in) = sqrt(r_in^3 / GM)
        // Local radiative cooling time t_cool = chi_cool * t_ff0 * (rho_init_0 / rho) * (P/rho) / (P_0/rho_0)
        // (represents bremsstrahlung / constant-efficiency cooling scaled by local density!)
        double t_ff0 = std::sqrt(cfg.r_in * cfg.r_in * cfg.r_in / cfg.GM);
        double t_c0 = cfg.chi_cool * t_ff0;
        #pragma omp parallel for collapse(2)
        for (int i = ng; i < ng + nr; ++i) {
            for (int j = ng; j < ng + nt; ++j) {
                int id = idx(i, j);
                Prim w = cons_to_prim(S[id], cfg.gam, cfg.rho_floor, cfg.p_floor);
                double p_eq = cfg.T_eq_fac * P_init[id] * (w.rho / std::max(rho_init[id], cfg.rho_floor));
                if (w.p > p_eq) {
                    // Constant cooling time scaled inversely with density: t_cool = t_c0 * (1 / rho)
                    double tc_loc = std::max(t_c0 / std::max(w.rho, 1e-4), 1e-4 * dt);
                    double e_int = w.p / (cfg.gam - 1.0);
                    double e_eq = p_eq / (cfg.gam - 1.0);
                    double e_new = e_eq + (e_int - e_eq) * std::exp(-dt / tc_loc);
                    double ke = 0.5 * w.rho * (w.vr * w.vr + w.vt * w.vt);
                    S[id].E = e_new + ke;
                }
            }
        }
    };

    // Output diagnostic CSV
    std::ofstream fcsv(cfg.out_csv);
    if (cfg.mode == "jet" || cfg.mode == "bubble") {
        fcsv << "t,Mdot_in_r0,Mdot_in_3r0,r_head,theta_c_deg,theta_c_tr_deg,E_cocoon,broken_out"
             << ",Mdot_in_r0_gt_thj,Mdot_in_3r0_gt_thj"
             << ",Mdot_in_r0_gt15,Mdot_in_r0_gt30,Mdot_in_r0_gt45"
             << ",Mdot_in_3r0_gt15,Mdot_in_3r0_gt30,Mdot_in_3r0_gt45\n";
    } else if (cfg.mode == "sedov") {
        fcsv << "t,r_shock,E_tot\n";
    } else if (cfg.mode == "bondi") {
        fcsv << "t,Mdot_in,Mdot_exact,max_rel_err_rho\n";
    }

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
            int i_3r = ng;
            while (i_3r < ng + nr - 1 && rc[i_3r] < 3.0 * cfg.r_in) ++i_3r;
            double r_head = cfg.r_in;
            double th_c = 0.0;
            double th_c_tr = 0.0;
            double E_coc = 0.0;
            for (int j = ng; j < ng + nt; ++j) {
                Prim w0 = cons_to_prim(U[idx(ng, j)], cfg.gam, cfg.rho_floor, cfg.p_floor);
                double A_c0 = Ar_face(ng, j) * (rc[ng] * rc[ng]) / (re[ng] * re[ng]);
                double dM0 = (w0.vr < 0.0) ? (2.0 * (-w0.rho * w0.vr) * A_c0) : 0.0;
                if (cfg.L_j <= 0.0 || j > j_jet_max) Mdot_r0 += dM0;
                if (j > j_jet_max) Mdot_r0_gt_thj += dM0;
                if (tc[j] > th15) Mdot_r0_gt15 += dM0;
                if (tc[j] > th30) Mdot_r0_gt30 += dM0;
                if (tc[j] > th45) Mdot_r0_gt45 += dM0;

                Prim w3 = cons_to_prim(U[idx(i_3r, j)], cfg.gam, cfg.rho_floor, cfg.p_floor);
                double A_c3 = Ar_face(i_3r, j) * (rc[i_3r] * rc[i_3r]) / (re[i_3r] * re[i_3r]);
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
                    Prim w = cons_to_prim(U[id], cfg.gam, cfg.rho_floor, cfg.p_floor);
                    if (w.tr > 0.01 && rc[i] > r_head) r_head = rc[i];
                    if (w.tr > 0.01 && rc[i] >= 1.5 * cfg.r_in && tc[j] > th_c_tr) th_c_tr = tc[j];
                    if (w.p > 2.5 * P_init[id] || w.tr > 0.01) {
                        if (rc[i] >= 1.5 * cfg.r_in && rc[i] <= 12.0 * cfg.r_in && tc[j] > th_c)
                            th_c = tc[j];
                        double e_ex = (w.p - P_init[id]) / (cfg.gam - 1.0) + 0.5 * w.rho * (w.vr * w.vr + w.vt * w.vt);
                        if (e_ex > 0.0) E_coc += 2.0 * e_ex * vol[id];
                    }
                }
            }
            int brk = (r_head >= 0.85 * cfg.r_out) ? 1 : 0;
            fcsv << t << "," << Mdot_r0 << "," << Mdot_3r0 << "," << r_head << ","
                 << th_c * 180.0 / PI << "," << th_c_tr * 180.0 / PI << "," << E_coc << "," << brk
                 << "," << Mdot_r0_gt_thj << "," << Mdot_3r0_gt_thj
                 << "," << Mdot_r0_gt15 << "," << Mdot_r0_gt30 << "," << Mdot_r0_gt45
                 << "," << Mdot_3r0_gt15 << "," << Mdot_3r0_gt30 << "," << Mdot_3r0_gt45 << "\n";
        } else if (cfg.mode == "sedov") {
            double r_sh = cfg.r_in, p_max = 0.0, E_tot = 0.0;
            for (int i = ng; i < ng + nr; ++i) {
                Prim w = cons_to_prim(U[idx(i, ng)], cfg.gam, cfg.rho_floor, cfg.p_floor);
                if (w.p > p_max) { p_max = w.p; r_sh = rc[i]; }
                for (int j = ng; j < ng + nt; ++j) {
                    E_tot += 2.0 * U[idx(i, j)].E * vol[idx(i, j)];
                }
            }
            fcsv << t << "," << r_sh << "," << E_tot << "\n";
        } else if (cfg.mode == "bondi") {
            double Mdot_in = 0.0, max_err = 0.0;
            for (int j = ng; j < ng + nt; ++j) {
                Prim w0 = cons_to_prim(U[idx(ng, j)], cfg.gam, cfg.rho_floor, cfg.p_floor);
                double A_c0 = Ar_face(ng, j) * (rc[ng] * rc[ng]) / (re[ng] * re[ng]);
                Mdot_in += 2.0 * (-w0.rho * w0.vr) * A_c0;
            }
            for (int i = ng; i < ng + nr; ++i) {
                double rh, vr, p;
                solve_bondi_profile(rc[i], cfg.gam, cfg.GM, 1.0, 1.0, rh, vr, p);
                Prim w = cons_to_prim(U[idx(i, ng + nt / 2)], cfg.gam, cfg.rho_floor, cfg.p_floor);
                double err = std::abs(w.rho - rh) / rh;
                if (!std::isfinite(err)) max_err = err;
                else max_err = std::max(max_err, err);
            }
            fcsv << t << "," << Mdot_in << "," << bondi_Mdot_exact << "," << max_err << "\n";
        }
    };

    apply_bcs(U);
    write_diag();
    next_diag += dt_diag;

    while (t < cfg.t_end - 1e-12 * cfg.t_end) {
        // Compute CFL timestep
        double dt_min = 1e30;
        #pragma omp parallel for reduction(min:dt_min) collapse(2)
        for (int i = ng; i < ng + nr; ++i) {
            for (int j = ng; j < ng + nt; ++j) {
                Prim w = cons_to_prim(U[idx(i, j)], cfg.gam, cfg.rho_floor, cfg.p_floor);
                double cs = std::sqrt(cfg.gam * w.p / w.rho);
                double dr = re[i + 1] - re[i];
                double dt_r = dr / (std::abs(w.vr) + cs + 1e-30);
                double dt_cell = dt_r;
                if (!is_1d) {
                    double dth_len = rc[i] * (te[j + 1] - te[j]);
                    double dt_t = dth_len / (std::abs(w.vt) + cs + 1e-30);
                    dt_cell = 1.0 / (1.0 / dt_r + 1.0 / dt_t);
                }
                if (dt_cell < dt_min) dt_min = dt_cell;
            }
        }
        if ((cfg.mode == "jet" || cfg.mode == "bubble") && cfg.L_j > 0.0) {
            double cs_j = std::sqrt(cfg.gam * w_jet.p / w_jet.rho);
            double dr0 = re[ng + 1] - re[ng];
            double dt_jet = dr0 / (std::abs(w_jet.vr) + cs_j + 1e-30);
            if (dt_jet < dt_min) dt_min = dt_jet;
        }
        double dt = cfg.cfl * dt_min;
        if (t + dt > cfg.t_end) dt = cfg.t_end - t;
        // SSP-RK2
        U0 = U;
        apply_bcs(U0);
        compute_rhs(U0, U1, dt);
        apply_bcs(U1);
        compute_rhs(U1, U, dt);
        #pragma omp parallel for collapse(2)
        for (int i = ng; i < ng + nr; ++i) {
            for (int j = ng; j < ng + nt; ++j) {
                int id = idx(i, j);
                U[id].rho = 0.5 * (U0[id].rho + U[id].rho);
                U[id].mr  = 0.5 * (U0[id].mr  + U[id].mr);
                U[id].mt  = 0.5 * (U0[id].mt  + U[id].mt);
                U[id].E   = 0.5 * (U0[id].E   + U[id].E);
                U[id].rho_tr = 0.5 * (U0[id].rho_tr + U[id].rho_tr);
            }
        }
        apply_cooling(U, dt);
        t += dt;
        ++step;
        if (t >= next_diag - 1e-12 || t >= cfg.t_end - 1e-12) {
            write_diag();
            next_diag += dt_diag;
        }
    }
    fcsv.close();

    // Final snapshot (1D profile for Sod, or 2D array for jet/bubble/sedov)
    if (!cfg.out_snap.empty()) {
        std::ofstream fs(cfg.out_snap);
        if (cfg.mode == "sod") {
            fs << "x,rho,vx,p\n";
            for (int i = ng; i < ng + nr; ++i) {
                Prim w = cons_to_prim(U[idx(i, ng)], cfg.gam, cfg.rho_floor, cfg.p_floor);
                fs << rc[i] << "," << w.rho << "," << w.vr << "," << w.p << "\n";
            }
        } else {
            fs << "r,theta,rho,vr,vt,p,tr\n";
            for (int i = ng; i < ng + nr; ++i)
                for (int j = ng; j < ng + nt; ++j) {
                    Prim w = cons_to_prim(U[idx(i, j)], cfg.gam, cfg.rho_floor, cfg.p_floor);
                    fs << rc[i] << "," << tc[j] << "," << w.rho << "," << w.vr << "," << w.vt << "," << w.p << "," << w.tr << "\n";
                }
        }
        fs.close();
    }
    std::cout << "mode=" << cfg.mode << " grid=" << nr << "x" << nt << " steps=" << step << " t_end=" << t << "\n";
    return 0;
}
