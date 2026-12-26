// Unified, high-performance 3D glass-former simulation & elasticity/entropy engine
// Supports: KA_LJ (C2), KA_LJ_SF (C1 shifted-force benchmark), KA_WCA (C1),
//           IPL6 (C2), IPL12 (C2), IPL18 (C2), WAHN (C2)
// Modes:
//   unit_test  : verifies NVE, NPT, finite-diff shear modulus vs Hessian, harmonic limit, IPL identity
//   ti_isotherm: isothermal EOS Z(rho) at T_ref from dilute gas to target rho (with exact analytical B2)
//   run_nvt    : single-T NVT equilibration + NVE production (stress ACF C_sigma(t), F_s(q,t), quenches, Hessian, in-basin heating)
//   run_npt    : single-T Hybrid MD+Volume-MC NPT equilibration + production (density, alpha_P, kappa_T, enthalpy, quenches, Hessian, NVE C_sigma(t) at <rho>)
//   pt_nvt     : Parallel Tempering NVT across a ladder of T's + NVE production & Hessian analysis at each T
//   pt_npt     : Parallel Tempering NPT across a ladder of T's + production & Hessian analysis at each T
//
// Compile: g++ -O3 -march=native -std=c++17 glass_engine.cpp -llapack -lblas -lm -o glass_engine

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

extern "C" {
void dsyevd_(const char* jobz, const char* uplo, const int* n, double* a,
             const int* lda, double* w, double* work, const int* lwork,
             int* iwork, const int* liwork, int* info);
}

static constexpr double PI = 3.1415926535897932384626433832795;

enum ModelType {
    M_KA_LJ = 0,
    M_KA_LJ_SF = 1,
    M_KA_WCA = 2,
    M_IPL6 = 3,
    M_IPL12 = 4,
    M_IPL18 = 5,
    M_WAHN = 6
};

struct PairParams {
    double eps;
    double e4;
    double sig;
    double sig2;
    double rc;
    double rc2;
    double inv_rc2;
    double c0, c2, c4; // for C2-smooth polynomial: c0 + c2*(r/rc)^2 + c4*(r/rc)^4
    double e4_c0, e4_2c2_irc2, e4_4c4_irc4, e4_8c4_irc4;
    double sf_v0, sf_v1; // for C1 shifted-force: v(r) - v0 - v1*(r - rc)
    int ipl_n;
    bool is_lj;
    bool is_c2;
};

struct Model {
    ModelType type;
    std::string name;
    double xA;
    double mass[2];
    PairParams pp[2][2];
    double max_rc;
    double q_peak; // wavevector for F_s(q, t)

    void init(const std::string& mname, double rc_override = -1.0) {
        name = mname;
        double sig[2][2], eps[2][2], rcfac = 2.5;
        int ipl_n = 0;
        bool is_lj = true, is_c2 = true;

        if (mname == "KA_LJ" || mname == "KA_LJ_SF" || mname == "KA_WCA" ||
            mname == "IPL6" || mname == "IPL12" || mname == "IPL18") {
            xA = 0.8;
            mass[0] = 1.0; mass[1] = 1.0;
            sig[0][0] = 1.0;  sig[0][1] = sig[1][0] = 0.8;  sig[1][1] = 0.88;
            eps[0][0] = 1.0;  eps[0][1] = eps[1][0] = 1.5;  eps[1][1] = 0.5;
            q_peak = 7.25;
            if (mname == "KA_LJ") {
                type = M_KA_LJ; rcfac = 2.5; is_lj = true; is_c2 = true;
            } else if (mname == "KA_LJ_SF") {
                type = M_KA_LJ_SF; rcfac = 2.5; is_lj = true; is_c2 = false;
            } else if (mname == "KA_WCA") {
                type = M_KA_WCA; rcfac = std::pow(2.0, 1.0/6.0); is_lj = true; is_c2 = false;
            } else if (mname == "IPL6") {
                type = M_IPL6; rcfac = 2.5; is_lj = false; ipl_n = 6; is_c2 = true;
            } else if (mname == "IPL12") {
                type = M_IPL12; rcfac = 2.0; is_lj = false; ipl_n = 12; is_c2 = true;
            } else {
                type = M_IPL18; rcfac = 1.8; is_lj = false; ipl_n = 18; is_c2 = true;
            }
        } else if (mname == "WAHN") {
            type = M_WAHN;
            xA = 0.5;
            mass[0] = 1.0; mass[1] = 2.0;
            sig[0][0] = 1.0;  sig[0][1] = sig[1][0] = 1.1;  sig[1][1] = 1.2;
            eps[0][0] = 1.0;  eps[0][1] = eps[1][0] = 1.0;  eps[1][1] = 1.0;
            rcfac = 2.5; is_lj = true; is_c2 = true;
            q_peak = 6.2;
        } else {
            std::cerr << "Unknown model: " << mname << "\n";
            std::exit(1);
        }
        if (rc_override > 0.0) rcfac = rc_override;

        max_rc = 0.0;
        for (int a = 0; a < 2; ++a) {
            for (int b = 0; b < 2; ++b) {
                PairParams& p = pp[a][b];
                p.eps = eps[a][b];
                p.e4 = 4.0 * p.eps;
                p.sig = sig[a][b];
                p.sig2 = p.sig * p.sig;
                p.rc = rcfac * p.sig;
                p.rc2 = p.rc * p.rc;
                p.inv_rc2 = 1.0 / p.rc2;
                p.is_lj = is_lj;
                p.is_c2 = is_c2;
                p.ipl_n = ipl_n;
                p.c0 = p.c2 = p.c4 = 0.0;
                p.sf_v0 = p.sf_v1 = 0.0;

                // Evaluate bare dimensionless potential f(x) at x = r/rc = 1, where s = sig/rc
                double s = p.sig / p.rc;
                double f0, f1, f2; // derivatives w.r.t. x = r/rc at x=1 (in units of 4*eps)
                if (is_lj) {
                    double s6 = std::pow(s, 6);
                    double s12 = s6 * s6;
                    f0 = s12 - s6;
                    f1 = -12.0 * s12 + 6.0 * s6;
                    f2 = 156.0 * s12 - 42.0 * s6;
                } else {
                    double sn = std::pow(s, ipl_n);
                    f0 = sn;
                    f1 = -double(ipl_n) * sn;
                    f2 = double(ipl_n) * double(ipl_n + 1) * sn;
                }
                if (is_c2) {
                    // f(x) + c0 + c2 x^2 + c4 x^4 = 0, f'+2c2+4c4=0, f''+2c2+12c4=0 at x=1
                    p.c4 = (f1 - f2) / 8.0;
                    p.c2 = (-3.0 * f1 + f2) / 4.0;
                    p.c0 = -f0 - p.c2 - p.c4;
                } else {
                    // C1 shifted-force: v(r) = 4*eps*(f(r/rc) - f0 - f1*(r/rc - 1))
                    p.sf_v0 = 4.0 * p.eps * f0;
                    p.sf_v1 = 4.0 * p.eps * f1 / p.rc;
                }
                p.e4_c0 = p.e4 * p.c0;
                p.e4_2c2_irc2 = p.e4 * 2.0 * p.c2 * p.inv_rc2;
                p.e4_4c4_irc4 = p.e4 * 4.0 * p.c4 * p.inv_rc2 * p.inv_rc2;
                p.e4_8c4_irc4 = p.e4 * 8.0 * p.c4 * p.inv_rc2 * p.inv_rc2;
                if (p.rc > max_rc) max_rc = p.rc;
            }
        }
    }

    // Returns v(r), v'(r)/r, and (v''(r) - v'(r)/r)/r^2 for pair (a,b) at distance r (r < rc)
    inline void eval_pair(int a, int b, double r2, double& v, double& vp_over_r, double& vpp_m_vpr_over_r2) const {
        const PairParams& p = pp[a][b];
        double inv_r2 = 1.0 / r2;
        if (p.is_lj) {
            double sr2 = p.sig2 * inv_r2;
            double sr6 = sr2 * sr2 * sr2;
            double sr12 = sr6 * sr6;
            double bare_v = p.e4 * (sr12 - sr6);
            double bare_vpr = p.e4 * (-12.0 * sr12 + 6.0 * sr6) * inv_r2;
            double bare_c = p.e4 * (168.0 * sr12 - 48.0 * sr6) * inv_r2 * inv_r2;
            if (p.is_c2) {
                double x2 = r2 * p.inv_rc2;
                v = bare_v + p.e4 * (p.c0 + p.c2 * x2 + p.c4 * x2 * x2);
                vp_over_r = bare_vpr + p.e4_2c2_irc2 + p.e4_4c4_irc4 * r2;
                vpp_m_vpr_over_r2 = bare_c + p.e4_8c4_irc4;
            } else {
                double r = std::sqrt(r2);
                double inv_r = 1.0 / r;
                v = bare_v - p.sf_v0 - p.sf_v1 * (r - p.rc);
                vp_over_r = bare_vpr - p.sf_v1 * inv_r;
                vpp_m_vpr_over_r2 = bare_c + p.sf_v1 * inv_r * inv_r2;
            }
        } else {
            double sr2 = p.sig2 * inv_r2;
            double srn;
            if (p.ipl_n == 6) srn = sr2 * sr2 * sr2;
            else if (p.ipl_n == 12) { double s6 = sr2*sr2*sr2; srn = s6*s6; }
            else if (p.ipl_n == 18) { double s6 = sr2*sr2*sr2; srn = s6*s6*s6; }
            else srn = std::pow(sr2, 0.5 * p.ipl_n);
            double nd = double(p.ipl_n);
            double bare_v = p.e4 * srn;
            double bare_vpr = -p.e4 * nd * srn * inv_r2;
            double bare_c = p.e4 * nd * (nd + 2.0) * srn * inv_r2 * inv_r2;
            double x2 = r2 * p.inv_rc2;
            v = bare_v + p.e4 * (p.c0 + p.c2 * x2 + p.c4 * x2 * x2);
            vp_over_r = bare_vpr + p.e4_2c2_irc2 + p.e4_4c4_irc4 * r2;
            vpp_m_vpr_over_r2 = bare_c + p.e4_8c4_irc4;
        }
    }

    // Fast force+energy-only version (skips v'' when compute_born == false)
    inline void eval_pair_fast(int a, int b, double r2, double& v, double& vp_over_r) const {
        const PairParams& p = pp[a][b];
        double inv_r2 = 1.0 / r2;
        if (p.is_lj) {
            double sr2 = p.sig2 * inv_r2;
            double sr6 = sr2 * sr2 * sr2;
            double sr12 = sr6 * sr6;
            double bare_v = p.e4 * (sr12 - sr6);
            double bare_vpr = p.e4 * (-12.0 * sr12 + 6.0 * sr6) * inv_r2;
            if (p.is_c2) {
                double x2 = r2 * p.inv_rc2;
                v = bare_v + p.e4 * (p.c0 + p.c2 * x2 + p.c4 * x2 * x2);
                vp_over_r = bare_vpr + p.e4_2c2_irc2 + p.e4_4c4_irc4 * r2;
            } else {
                double r = std::sqrt(r2);
                v = bare_v - p.sf_v0 - p.sf_v1 * (r - p.rc);
                vp_over_r = bare_vpr - p.sf_v1 / r;
            }
        } else {
            double sr2 = p.sig2 * inv_r2;
            double srn;
            if (p.ipl_n == 6) srn = sr2 * sr2 * sr2;
            else if (p.ipl_n == 12) { double s6 = sr2*sr2*sr2; srn = s6*s6; }
            else if (p.ipl_n == 18) { double s6 = sr2*sr2*sr2; srn = s6*s6*s6; }
            else srn = std::pow(sr2, 0.5 * p.ipl_n);
            double nd = double(p.ipl_n);
            double x2 = r2 * p.inv_rc2;
            v = p.e4 * (srn + p.c0 + p.c2 * x2 + p.c4 * x2 * x2);
            vp_over_r = -p.e4 * nd * srn * inv_r2 + p.e4_2c2_irc2 + p.e4_4c4_irc4 * r2;
        }
    }

    // Analytical 2nd virial coefficient B2(T) via composite Gauss-Legendre quadrature
    double compute_B2(double T) const {
        double beta = 1.0 / T;
        double xs[2] = {xA, 1.0 - xA};
        double B2 = 0.0;
        const int nseg = 2000;
        for (int a = 0; a < 2; ++a) {
            for (int b = 0; b < 2; ++b) {
                double rc = pp[a][b].rc;
                double dr = rc / nseg;
                double integral = 0.0;
                for (int k = 0; k < nseg; ++k) {
                    double r = (k + 0.5) * dr;
                    double v, dummy1, dummy2;
                    eval_pair(a, b, r * r, v, dummy1, dummy2);
                    double boltz = (beta * v > 500.0) ? 0.0 : std::exp(-beta * v);
                    integral += (1.0 - boltz) * r * r * dr;
                }
                B2 += xs[a] * xs[b] * 2.0 * PI * integral;
            }
        }
        return B2;
    }
};

struct State {
    int N, NA, NB;
    double L, invL, V, rho;
    std::vector<int> type;
    std::vector<double> mass, inv_mass, sqrt_mass;
    std::vector<double> x, y, z;
    std::vector<double> vx, vy, vz;
    std::vector<double> fx, fy, fz;

    // Verlet neighbor list
    double skin = 0.35;
    std::vector<double> x0, y0, z0;
    std::vector<int> nl_head, nl_list;
    bool nl_valid = false;
    double nl_L = -1.0;

    // Instantaneous observables from last force calc
    double U = 0.0;
    double P_vir = 0.0;
    double vir[6] = {0}; // xx, yy, zz, xy, xz, yz: -(1/V) sum (v'/r) r_a r_b
    double G_born_simple = 0.0; // isotropic 5-channel average Born modulus
    double G_born_lagr = 0.0;   // isotropic Lagrangian Born modulus

    void init_lattice(int N_in, double rho_in, const Model& m, std::mt19937_64& rng) {
        N = N_in;
        NA = int(std::llround(m.xA * N));
        NB = N - NA;
        rho = rho_in;
        V = double(N) / rho;
        L = std::cbrt(V);
        invL = 1.0 / L;
        type.assign(N, 0);
        for (int i = NA; i < N; ++i) type[i] = 1;
        std::shuffle(type.begin(), type.end(), rng);

        mass.resize(N); inv_mass.resize(N); sqrt_mass.resize(N);
        for (int i = 0; i < N; ++i) {
            mass[i] = m.mass[type[i]];
            inv_mass[i] = 1.0 / mass[i];
            sqrt_mass[i] = std::sqrt(mass[i]);
        }
        x.resize(N); y.resize(N); z.resize(N);
        vx.assign(N, 0.0); vy.assign(N, 0.0); vz.assign(N, 0.0);
        fx.assign(N, 0.0); fy.assign(N, 0.0); fz.assign(N, 0.0);
        x0.resize(N); y0.resize(N); z0.resize(N);

        // Place on simple cubic grid with small jitter
        int M = int(std::ceil(std::cbrt(double(N))));
        double a = L / M;
        std::uniform_real_distribution<double> u(-0.15 * a, 0.15 * a);
        int idx = 0;
        for (int ix = 0; ix < M && idx < N; ++ix)
            for (int iy = 0; iy < M && idx < N; ++iy)
                for (int iz = 0; iz < M && idx < N; ++iz) {
                    x[idx] = std::fmod((ix + 0.5) * a + u(rng) + L, L);
                    y[idx] = std::fmod((iy + 0.5) * a + u(rng) + L, L);
                    z[idx] = std::fmod((iz + 0.5) * a + u(rng) + L, L);
                    idx++;
                }
        nl_valid = false;
        // Force-capped steepest descent to remove any initial particle overlaps safely
        for (int s = 0; s < 300; ++s) {
            compute_forces(m, false);
            double maxf = 0.0;
            for (int i = 0; i < N; ++i) {
                double fn = std::sqrt(fx[i]*fx[i] + fy[i]*fy[i] + fz[i]*fz[i]);
                if (fn > maxf) maxf = fn;
                double step = 0.015 / std::max(1.0, fn);
                x[i] += step * fx[i];
                y[i] += step * fy[i];
                z[i] += step * fz[i];
            }
            wrap();
            if (maxf < 10.0 && s > 40) break;
        }
        nl_valid = false;
    }

    void draw_velocities(double T, std::mt19937_64& rng) {
        std::normal_distribution<double> nd(0.0, 1.0);
        double px = 0, py = 0, pz = 0, Mtot = 0;
        for (int i = 0; i < N; ++i) {
            double s = std::sqrt(T * inv_mass[i]);
            vx[i] = s * nd(rng);
            vy[i] = s * nd(rng);
            vz[i] = s * nd(rng);
            px += mass[i] * vx[i];
            py += mass[i] * vy[i];
            pz += mass[i] * vz[i];
            Mtot += mass[i];
        }
        px /= Mtot; py /= Mtot; pz /= Mtot;
        for (int i = 0; i < N; ++i) {
            vx[i] -= px; vy[i] -= py; vz[i] -= pz;
        }
        // Rescale to exact T for 3N-3 DOF
        double K = kinetic_energy();
        double scale = std::sqrt((1.5 * (N - 1) * T) / K);
        for (int i = 0; i < N; ++i) {
            vx[i] *= scale; vy[i] *= scale; vz[i] *= scale;
        }
    }

    double kinetic_energy() const {
        double K = 0.0;
        for (int i = 0; i < N; ++i)
            K += 0.5 * mass[i] * (vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i]);
        return K;
    }

    void wrap() {
        for (int i = 0; i < N; ++i) {
            x[i] -= L * std::floor(x[i] / L);
            y[i] -= L * std::floor(y[i] / L);
            z[i] -= L * std::floor(z[i] / L);
        }
    }

    inline double min_img(double d) const {
        return d - L * std::nearbyint(d * invL);
    }

    bool need_rebuild() const {
        if (!nl_valid || std::abs(nl_L - L) > 1e-12) return true;
        double maxd2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double dx = min_img(x[i] - x0[i]);
            double dy = min_img(y[i] - y0[i]);
            double dz = min_img(z[i] - z0[i]);
            double d2 = dx*dx + dy*dy + dz*dz;
            if (d2 > maxd2) maxd2 = d2;
        }
        return maxd2 > 0.24 * skin * skin;
    }

    void build_nl(const Model& m) {
        double rcut_nl = m.max_rc + skin;
        double rcut_nl2 = rcut_nl * rcut_nl;
        nl_head.assign(N + 1, 0);
        nl_list.clear();

        int ncell = int(std::floor(L / rcut_nl));
        if (ncell < 3 || N <= 300) {
            // Direct O(N^2) build (very fast for N <= 300)
            for (int i = 0; i < N; ++i) {
                nl_head[i] = int(nl_list.size());
                double xi = x[i], yi = y[i], zi = z[i];
                for (int j = i + 1; j < N; ++j) {
                    double dx = min_img(xi - x[j]);
                    double dy = min_img(yi - y[j]);
                    double dz = min_img(zi - z[j]);
                    if (dx*dx + dy*dy + dz*dz < rcut_nl2) nl_list.push_back(j);
                }
            }
            nl_head[N] = int(nl_list.size());
        } else {
            // Cell list build O(N)
            int ntot = ncell * ncell * ncell;
            std::vector<int> head(ntot, -1), next(N, -1);
            double inv_cl = double(ncell) / L;
            std::vector<int> cix(N), ciy(N), ciz(N);
            for (int i = 0; i < N; ++i) {
                int ix = int(std::floor((x[i] - L * std::floor(x[i]/L)) * inv_cl)) % ncell;
                int iy = int(std::floor((y[i] - L * std::floor(y[i]/L)) * inv_cl)) % ncell;
                int iz = int(std::floor((z[i] - L * std::floor(z[i]/L)) * inv_cl)) % ncell;
                if (ix < 0) ix += ncell; if (iy < 0) iy += ncell; if (iz < 0) iz += ncell;
                cix[i] = ix; ciy[i] = iy; ciz[i] = iz;
                int c = (ix * ncell + iy) * ncell + iz;
                next[i] = head[c];
                head[c] = i;
            }
            for (int i = 0; i < N; ++i) {
                nl_head[i] = int(nl_list.size());
                double xi = x[i], yi = y[i], zi = z[i];
                int ix0 = cix[i], iy0 = ciy[i], iz0 = ciz[i];
                for (int ox = -1; ox <= 1; ++ox) {
                    int ix = (ix0 + ox + ncell) % ncell;
                    for (int oy = -1; oy <= 1; ++oy) {
                        int iy = (iy0 + oy + ncell) % ncell;
                        for (int oz = -1; oz <= 1; ++oz) {
                            int iz = (iz0 + oz + ncell) % ncell;
                            int c = (ix * ncell + iy) * ncell + iz;
                            for (int j = head[c]; j != -1; j = next[j]) {
                                if (j <= i) continue;
                                double dx = min_img(xi - x[j]);
                                double dy = min_img(yi - y[j]);
                                double dz = min_img(zi - z[j]);
                                if (dx*dx + dy*dy + dz*dz < rcut_nl2) nl_list.push_back(j);
                            }
                        }
                    }
                }
            }
            nl_head[N] = int(nl_list.size());
        }
        x0 = x; y0 = y; z0 = z;
        nl_L = L;
        nl_valid = true;
    }

    void compute_forces(const Model& m, bool compute_born = false) {
        if (need_rebuild()) build_nl(m);
        std::fill(fx.begin(), fx.end(), 0.0);
        std::fill(fy.begin(), fy.end(), 0.0);
        std::fill(fz.begin(), fz.end(), 0.0);
        U = 0.0;
        double vxx = 0, vyy = 0, vzz = 0, vxy = 0, vxz = 0, vyz = 0;
        double gb_lagr_sum = 0.0;
        double gb_iso_sum = 0.0;

        for (int i = 0; i < N; ++i) {
            double xi = x[i], yi = y[i], zi = z[i];
            int ti = type[i];
            double fxi = 0, fyi = 0, fzi = 0;
            int start = nl_head[i], end = nl_head[i + 1];
            for (int idx = start; idx < end; ++idx) {
                int j = nl_list[idx];
                double dx = min_img(xi - x[j]);
                double dy = min_img(yi - y[j]);
                double dz = min_img(zi - z[j]);
                double r2 = dx*dx + dy*dy + dz*dz;
                int tj = type[j];
                if (r2 < m.pp[ti][tj].rc2) {
                    double v, vpr, c_val = 0.0;
                    if (compute_born) m.eval_pair(ti, tj, r2, v, vpr, c_val);
                    else m.eval_pair_fast(ti, tj, r2, v, vpr);
                    U += v;
                    double fmag = -vpr; // F_i = -(v'/r) * dr
                    double dfx = fmag * dx, dfy = fmag * dy, dfz = fmag * dz;
                    fxi += dfx; fyi += dfy; fzi += dfz;
                    fx[j] -= dfx; fy[j] -= dfy; fz[j] -= dfz;
                    vxx += fmag * dx * dx;
                    vyy += fmag * dy * dy;
                    vzz += fmag * dz * dz;
                    vxy += fmag * dx * dy;
                    vxz += fmag * dx * dz;
                    vyz += fmag * dy * dz;
                    if (compute_born) {
                        // Exact 5-channel isotropic Born modulus:
                        // Note: for each pair, (v'' - v'/r)/r^2 = c_val,
                        // r^2 v'' - r v' = c_val * r^4
                        // r^2 v'' + 4 r v' = c_val * r^4 + 5 * r^2 * vpr
                        double r4 = r2 * r2;
                        double lagr_pair = c_val * r4;
                        double simp_pair = lagr_pair + 5.0 * r2 * vpr;
                        gb_lagr_sum += lagr_pair;
                        gb_iso_sum += simp_pair;
                    }
                }
            }
            fx[i] += fxi; fy[i] += fyi; fz[i] += fzi;
        }
        double invV = 1.0 / V;
        vir[0] = vxx * invV; vir[1] = vyy * invV; vir[2] = vzz * invV;
        vir[3] = vxy * invV; vir[4] = vxz * invV; vir[5] = vyz * invV;
        P_vir = (vxx + vyy + vzz) * invV / 3.0;
        if (compute_born) {
            G_born_lagr = gb_lagr_sum / (15.0 * V);
            G_born_simple = gb_iso_sum / (15.0 * V);
        }
    }

    // Fast energy-only calculation for MC volume moves (exact with direct rescale)
    double compute_energy_only(const Model& m, double L_new) const {
        double scale = L_new / L;
        double U_new = 0.0;
        // If scale is close to 1 and max_rc/scale < max_rc + skin, we can use nl?
        // To be 100% exact even on compression, use cell list or direct check!
        double rcut_max = m.max_rc;
        int ncell = int(std::floor(L_new / rcut_max));
        if (ncell < 3 || N <= 300) {
            for (int i = 0; i < N; ++i) {
                double xi = x[i] * scale, yi = y[i] * scale, zi = z[i] * scale;
                int ti = type[i];
                for (int j = i + 1; j < N; ++j) {
                    double dx = xi - x[j] * scale; dx -= L_new * std::round(dx / L_new);
                    double dy = yi - y[j] * scale; dy -= L_new * std::round(dy / L_new);
                    double dz = zi - z[j] * scale; dz -= L_new * std::round(dz / L_new);
                    double r2 = dx*dx + dy*dy + dz*dz;
                    int tj = type[j];
                    if (r2 < m.pp[ti][tj].rc2) {
                        double v, d1, d2;
                        m.eval_pair(ti, tj, r2, v, d1, d2);
                        U_new += v;
                    }
                }
            }
        } else {
            int ntot = ncell * ncell * ncell;
            std::vector<int> head(ntot, -1), next(N, -1);
            std::vector<double> xn(N), yn(N), zn(N);
            std::vector<int> cix(N), ciy(N), ciz(N);
            double inv_cl = double(ncell) / L_new;
            for (int i = 0; i < N; ++i) {
                xn[i] = x[i] * scale; yn[i] = y[i] * scale; zn[i] = z[i] * scale;
                int ix = int(std::floor((xn[i] - L_new * std::floor(xn[i]/L_new)) * inv_cl)) % ncell;
                int iy = int(std::floor((yn[i] - L_new * std::floor(yn[i]/L_new)) * inv_cl)) % ncell;
                int iz = int(std::floor((zn[i] - L_new * std::floor(zn[i]/L_new)) * inv_cl)) % ncell;
                if (ix < 0) ix += ncell; if (iy < 0) iy += ncell; if (iz < 0) iz += ncell;
                cix[i] = ix; ciy[i] = iy; ciz[i] = iz;
                int c = (ix * ncell + iy) * ncell + iz;
                next[i] = head[c]; head[c] = i;
            }
            for (int i = 0; i < N; ++i) {
                double xi = xn[i], yi = yn[i], zi = zn[i];
                int ti = type[i];
                int ix0 = cix[i], iy0 = ciy[i], iz0 = ciz[i];
                for (int ox = -1; ox <= 1; ++ox) {
                    int ix = (ix0 + ox + ncell) % ncell;
                    for (int oy = -1; oy <= 1; ++oy) {
                        int iy = (iy0 + oy + ncell) % ncell;
                        for (int oz = -1; oz <= 1; ++oz) {
                            int iz = (iz0 + oz + ncell) % ncell;
                            int c = (ix * ncell + iy) * ncell + iz;
                            for (int j = head[c]; j != -1; j = next[j]) {
                                if (j <= i) continue;
                                double dx = xi - xn[j]; dx -= L_new * std::round(dx / L_new);
                                double dy = yi - yn[j]; dy -= L_new * std::round(dy / L_new);
                                double dz = zi - zn[j]; dz -= L_new * std::round(dz / L_new);
                                double r2 = dx*dx + dy*dy + dz*dz;
                                int tj = type[j];
                                if (r2 < m.pp[ti][tj].rc2) {
                                    double v, d1, d2;
                                    m.eval_pair(ti, tj, r2, v, d1, d2);
                                    U_new += v;
                                }
                            }
                        }
                    }
                }
            }
        }
        return U_new;
    }

    // 5 orthonormal shear stress components (virial + kinetic)
    // All 5 have identical variance (k_B T / V) * C_sigma(0) by SO(3) isotropy
    void get_shear_stresses(double s_vir[5], double s_tot[5]) const {
        double kxx = 0, kyy = 0, kzz = 0, kxy = 0, kxz = 0, kyz = 0;
        for (int i = 0; i < N; ++i) {
            double mi = mass[i];
            kxx += mi * vx[i] * vx[i];
            kyy += mi * vy[i] * vy[i];
            kzz += mi * vz[i] * vz[i];
            kxy += mi * vx[i] * vy[i];
            kxz += mi * vx[i] * vz[i];
            kyz += mi * vy[i] * vz[i];
        }
        double invV = 1.0 / V;
        kxx *= invV; kyy *= invV; kzz *= invV;
        kxy *= invV; kxz *= invV; kyz *= invV;

        s_vir[0] = vir[3];
        s_vir[1] = vir[4];
        s_vir[2] = vir[5];
        s_vir[3] = 0.5 * (vir[0] - vir[1]);
        s_vir[4] = (vir[0] + vir[1] - 2.0 * vir[2]) / (2.0 * std::sqrt(3.0));

        // Total stress sigma = -(kin + vir) -> note sign matches, vir = -(1/V)sum (v'/r)r_a r_b = +(1/V)sum f r
        // Wait: sigma_ab = -(1/V)(sum m v_a v_b + sum r_a F_b) -> both kin and vir have SAME sign!
        // Wait: check ideal gas + repulsive! Repulsive fmag = -v'/r > 0, so vir = +(1/V) sum fmag dx dy = -(1/V) sum (v'/r) dx dy.
        // And kinetic term in P_ab = +(1/V)(sum m v_a v_b + sum fmag r_a r_b)! YES, SAME SIGN!
        s_tot[0] = s_vir[0] + kxy;
        s_tot[1] = s_vir[1] + kxz;
        s_tot[2] = s_vir[2] + kyz;
        s_tot[3] = s_vir[3] + 0.5 * (kxx - kyy);
        s_tot[4] = s_vir[4] + (kxx + kyy - 2.0 * kzz) / (2.0 * std::sqrt(3.0));
    }

    // Bussi-Donadio-Parrinello CSVR thermostat (exact canonical distribution on 3N-3 DOF)
    void csvr_thermostat(double T, double dt, double tau_T, std::mt19937_64& rng) {
        int nf = 3 * N - 3;
        double K = kinetic_energy();
        if (K <= 1e-30) { draw_velocities(T, rng); return; }
        double K_bar = 0.5 * nf * T;
        double c = std::exp(-dt / tau_T);
        std::normal_distribution<double> nd(0.0, 1.0);
        double R1 = nd(rng);
        // Sum of (nf-1) squared standard normals via gamma distribution
        std::gamma_distribution<double> gd(0.5 * (nf - 1), 2.0);
        double sumR2 = gd(rng);
        double K_new = K * c + (K_bar / nf) * (1.0 - c) * (R1 * R1 + sumR2)
                       + 2.0 * std::sqrt(K * (K_bar / nf) * c * (1.0 - c)) * R1;
        double alpha = std::sqrt(std::max(K_new, 1e-30) / K);
        for (int i = 0; i < N; ++i) {
            vx[i] *= alpha; vy[i] *= alpha; vz[i] *= alpha;
        }
    }

    void step_vv(const Model& m, double dt) {
        double hdt = 0.5 * dt;
        for (int i = 0; i < N; ++i) {
            double c = hdt * inv_mass[i];
            vx[i] += c * fx[i];
            vy[i] += c * fy[i];
            vz[i] += c * fz[i];
            x[i] += dt * vx[i];
            y[i] += dt * vy[i];
            z[i] += dt * vz[i];
        }
        compute_forces(m, false);
        for (int i = 0; i < N; ++i) {
            double c = hdt * inv_mass[i];
            vx[i] += c * fx[i];
            vy[i] += c * fy[i];
            vz[i] += c * fz[i];
        }
    }

    // BAOAB Langevin step (exact canonical sampling on every harmonic mode independently!)
    void step_baoab(const Model& m, double dt, double T, double gamma_lang, std::mt19937_64& rng) {
        double hdt = 0.5 * dt;
        double c1 = std::exp(-gamma_lang * dt);
        double c2 = std::sqrt(std::max(0.0, 1.0 - c1 * c1) * T);
        std::normal_distribution<double> nd(0.0, 1.0);
        // B (half kick) + A (half drift)
        for (int i = 0; i < N; ++i) {
            double im = inv_mass[i];
            vx[i] += hdt * im * fx[i];
            vy[i] += hdt * im * fy[i];
            vz[i] += hdt * im * fz[i];
            x[i] += hdt * vx[i];
            y[i] += hdt * vy[i];
            z[i] += hdt * vz[i];
        }
        // O (exact OU velocity update, remove COM drift)
        double px = 0, py = 0, pz = 0, Mtot = 0;
        for (int i = 0; i < N; ++i) {
            double sc = c2 * std::sqrt(inv_mass[i]);
            vx[i] = c1 * vx[i] + sc * nd(rng);
            vy[i] = c1 * vy[i] + sc * nd(rng);
            vz[i] = c1 * vz[i] + sc * nd(rng);
            px += mass[i] * vx[i]; py += mass[i] * vy[i]; pz += mass[i] * vz[i];
            Mtot += mass[i];
        }
        px /= Mtot; py /= Mtot; pz /= Mtot;
        for (int i = 0; i < N; ++i) {
            vx[i] -= px; vy[i] -= py; vz[i] -= pz;
        }
        // A (half drift)
        for (int i = 0; i < N; ++i) {
            x[i] += hdt * vx[i];
            y[i] += hdt * vy[i];
            z[i] += hdt * vz[i];
        }
        // Force + B (half kick)
        compute_forces(m, false);
        for (int i = 0; i < N; ++i) {
            double im = inv_mass[i];
            vx[i] += hdt * im * fx[i];
            vy[i] += hdt * im * fy[i];
            vz[i] += hdt * im * fz[i];
        }
    }

    bool mc_volume_move(const Model& m, double T, double P_target, double dlnV, std::mt19937_64& rng) {
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        double delta = (2.0 * u01(rng) - 1.0) * dlnV;
        double V_new = V * std::exp(delta);
        double L_new = std::cbrt(V_new);
        if (L_new < 2.02 * m.max_rc) return false;
        double U_new = compute_energy_only(m, L_new);
        double beta = 1.0 / T;
        double dH = beta * ((U_new - U) + P_target * (V_new - V)) - (N + 1.0) * delta;
        if (dH <= 0.0 || u01(rng) < std::exp(-dH)) {
            double scale = L_new / L;
            for (int i = 0; i < N; ++i) {
                x[i] *= scale; y[i] *= scale; z[i] *= scale;
            }
            L = L_new; invL = 1.0 / L; V = V_new; rho = double(N) / V;
            nl_valid = false;
            compute_forces(m, false);
            return true;
        }
        return false;
    }

    // FIRE 2.0 energy minimization (quench to inherent structure)
    int fire_quench(const Model& m, double ftol = 1e-11, int max_steps = 15000, double dt0 = 0.005) {
        std::vector<double> qvx(N, 0.0), qvy(N, 0.0), qvz(N, 0.0);
        double dt = dt0, dt_max = 10.0 * dt0, dt_min = 0.02 * dt0;
        double alpha = 0.25, alpha0 = 0.25;
        int n_pos = 0;
        compute_forces(m, false);
        int step = 0;
        for (; step < max_steps; ++step) {
            double fmax = 0.0, f2 = 0.0, v2 = 0.0, P = 0.0;
            for (int i = 0; i < N; ++i) {
                double fxi = fx[i], fyi = fy[i], fzi = fz[i];
                fmax = std::max(fmax, std::max(std::abs(fxi), std::max(std::abs(fyi), std::abs(fzi))));
                f2 += fxi*fxi + fyi*fyi + fzi*fzi;
                v2 += qvx[i]*qvx[i] + qvy[i]*qvy[i] + qvz[i]*qvz[i];
                P += fxi*qvx[i] + fyi*qvy[i] + fzi*qvz[i];
            }
            if (fmax < ftol) break;
            if (P > 0.0) {
                n_pos++;
                if (n_pos > 5) {
                    dt = std::min(dt * 1.1, dt_max);
                    alpha *= 0.99;
                }
                double ratio = (f2 > 1e-30) ? std::sqrt(v2 / f2) : 0.0;
                for (int i = 0; i < N; ++i) {
                    qvx[i] = (1.0 - alpha) * qvx[i] + alpha * ratio * fx[i];
                    qvy[i] = (1.0 - alpha) * qvy[i] + alpha * ratio * fy[i];
                    qvz[i] = (1.0 - alpha) * qvz[i] + alpha * ratio * fz[i];
                }
            } else {
                n_pos = 0;
                dt = std::max(dt * 0.5, dt_min);
                alpha = alpha0;
                std::fill(qvx.begin(), qvx.end(), 0.0);
                std::fill(qvy.begin(), qvy.end(), 0.0);
                std::fill(qvz.begin(), qvz.end(), 0.0);
            }
            // Semi-implicit Euler step (unit mass for minimization)
            for (int i = 0; i < N; ++i) {
                qvx[i] += dt * fx[i];
                qvy[i] += dt * fy[i];
                qvz[i] += dt * fz[i];
                double disp2 = dt*dt*(qvx[i]*qvx[i] + qvy[i]*qvy[i] + qvz[i]*qvz[i]);
                double max_disp = 0.05;
                if (disp2 > max_disp * max_disp) {
                    double sc = max_disp / std::sqrt(disp2);
                    qvx[i] *= sc; qvy[i] *= sc; qvz[i] *= sc;
                }
                x[i] += dt * qvx[i];
                y[i] += dt * qvy[i];
                z[i] += dt * qvz[i];
            }
            compute_forces(m, false);
        }
        compute_forces(m, true);
        return step;
    }
};

struct HessianResult {
    double e_IS;
    double P_IS;
    double G_born_simple;
    double G_born_lagr;
    double G_NA;
    double G_IS;
    double G_born_5[5];
    double G_NA_5[5];
    double mean_ln_omega;     // (1/N) * sum_{a=4}^{3N} ln(omega_a)
    double mean_ln_omega_all; // exact (1/(3N-3)) * sum ln(omega_a)
    double s_harm_offset;     // s_harm(T) = (3 - 3/N)*(1 + ln(T)) - mean_ln_omega + s_COM(T)  [hbar=1]
    int n_neg;
    // Spectral soft-mode audit: cumulative G_NA and mode count in 10 log-spaced omega bins + QLM (PR < 0.1)
    double G_NA_qlm;          // contribution to G_NA from quasilocalized modes (PR < 0.1)
    double frac_modes_qlm;    // fraction of modes with PR < 0.1
    double mean_ln_w_qlm;     // contribution to (1/N) sum ln(w) from PR < 0.1 (relative to mean)
    std::vector<double> bin_gna; // 12 bins in omega: [0,1,2,3,4,6,8,12,16,24,36,inf]
    std::vector<double> bin_cnt;
    std::vector<double> bin_lnw;
};

static const std::vector<double> OMEGA_EDGES = {0.0, 1.0, 2.0, 3.0, 4.5, 6.0, 8.0, 11.0, 15.0, 20.0, 30.0, 1e9};

HessianResult analyze_hessian(const State& st, const Model& m) {
    int N = st.N;
    int dim = 3 * N;
    std::vector<double> D(size_t(dim) * size_t(dim), 0.0); // mass-weighted dynamical matrix (column-major)
    // 5 affine shear force vectors Xi^(c) (mass-weighted: Xi_i / sqrt(m_i))
    std::vector<double> Xi(5 * dim, 0.0);
    double gb_ch[5] = {0, 0, 0, 0, 0};
    double gb_lagr_ch[5] = {0, 0, 0, 0, 0};

    for (int i = 0; i < N; ++i) {
        int ti = st.type[i];
        double xi = st.x[i], yi = st.y[i], zi = st.z[i];
        double inv_sm_i = 1.0 / st.sqrt_mass[i];
        for (int j = i + 1; j < N; ++j) {
            double dx = st.min_img(xi - st.x[j]);
            double dy = st.min_img(yi - st.y[j]);
            double dz = st.min_img(zi - st.z[j]);
            double r2 = dx*dx + dy*dy + dz*dz;
            int tj = st.type[j];
            if (r2 >= m.pp[ti][tj].rc2) continue;

            double v, vpr, c_val;
            m.eval_pair(ti, tj, r2, v, vpr, c_val);
            double dr[3] = {dx, dy, dz};
            double inv_sm_j = 1.0 / st.sqrt_mass[j];
            double w_ij = inv_sm_i * inv_sm_j;
            double w_ii = inv_sm_i * inv_sm_i;
            double w_jj = inv_sm_j * inv_sm_j;

            // 3x3 pair stiffness block K_ab = c_val * dr_a * dr_b + vpr * delta_ab
            for (int a = 0; a < 3; ++a) {
                for (int b = 0; b < 3; ++b) {
                    double kab = c_val * dr[a] * dr[b] + (a == b ? vpr : 0.0);
                    int ri = 3 * i + a, ci = 3 * i + b;
                    int rj = 3 * j + a, cj = 3 * j + b;
                    D[size_t(ci) * dim + ri] += kab * w_ii;
                    D[size_t(cj) * dim + rj] += kab * w_jj;
                    D[size_t(cj) * dim + ri] -= kab * w_ij;
                    D[size_t(ci) * dim + rj] -= kab * w_ij;
                }
            }

            // 5 orthonormal traceless symmetric shear channels:
            // c=0: xy, c=1: xz, c=2: yz, c=3: (xx-yy)/2, c=4: (xx+yy-2zz)/(2*sqrt(3))
            // For each shear strain E_ab (with Frobenius norm E:E = 1/2, matching pure shear E_xy=E_yx=1/2):
            //   r^T E r:
            //   c=0: dx*dy
            //   c=1: dx*dz
            //   c=2: dy*dz
            //   c=3: 0.5*(dx*dx - dy*dy)
            //   c=4: (dx*dx + dy*dy - 2*dz*dz)/(2*sqrt(3))
            // Exact pure-shear Born modulus = (1/V) sum [c_val*(r^T E r)^2 + vpr * (r^T (2 E^2) r)]
            // Check 2 E^2 for each channel:
            //   c=0: 0.5*(dx^2 + dy^2)
            //   c=1: 0.5*(dx^2 + dz^2)
            //   c=2: 0.5*(dy^2 + dz^2)
            //   c=3: 0.5*(dx^2 + dy^2)
            //   c=4: (1/6)*(dx^2 + dy^2 + 4*dz^2)
            // Check isotropic average of r^T(2E^2)r: (1/3) r^2 for ALL 5 channels!
            double s3 = 1.0 / (2.0 * std::sqrt(3.0));
            double rEr[5] = {
                dx * dy,
                dx * dz,
                dy * dz,
                0.5 * (dx * dx - dy * dy),
                (dx * dx + dy * dy - 2.0 * dz * dz) * s3
            };
            double r2E2r[5] = {
                0.5 * (dx * dx + dy * dy),
                0.5 * (dx * dx + dz * dz),
                0.5 * (dy * dy + dz * dz),
                0.5 * (dx * dx + dy * dy),
                (dx * dx + dy * dy + 4.0 * dz * dz) / 6.0
            };
            // Exact Xi_ia = d/dr_ia (sum (v'/r) r^T E r)
            //   = c_val * (r^T E r) * dr_a + vpr * (2 E r)_a
            // (The vpr*(2Er)_a term sums to zero at exact force balance F_i=0, but including it is exact even at finite residual force!)
            double twoEr[5][3] = {
                {dy, dx, 0.0},
                {dz, 0.0, dx},
                {0.0, dz, dy},
                {dx, -dy, 0.0},
                {dx / std::sqrt(3.0), dy / std::sqrt(3.0), -2.0 * dz / std::sqrt(3.0)}
            };
            for (int c = 0; c < 5; ++c) {
                double lagr = c_val * rEr[c] * rEr[c];
                gb_lagr_ch[c] += lagr;
                gb_ch[c] += lagr + vpr * r2E2r[c];
                for (int a = 0; a < 3; ++a) {
                    double xi_val = c_val * rEr[c] * dr[a] + vpr * twoEr[c][a];
                    Xi[c * dim + 3 * i + a] += xi_val * inv_sm_i;
                    Xi[c * dim + 3 * j + a] -= xi_val * inv_sm_j;
                }
            }
        }
    }

    // Diagonalize D using LAPACK dsyevd_
    std::vector<double> eigvals(dim, 0.0);
    char jobz = 'V', uplo = 'U';
    int info = 0, lwork = -1, liwork = -1;
    double wkopt = 0.0; int iwkopt = 0;
    dsyevd_(&jobz, &uplo, &dim, D.data(), &dim, eigvals.data(), &wkopt, &lwork, &iwkopt, &liwork, &info);
    lwork = int(wkopt); liwork = iwkopt;
    std::vector<double> work(lwork);
    std::vector<int> iwork(liwork);
    dsyevd_(&jobz, &uplo, &dim, D.data(), &dim, eigvals.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
    if (info != 0) {
        std::cerr << "dsyevd failed with info=" << info << "\n";
        std::exit(1);
    }

    HessianResult res;
    res.e_IS = st.U / double(N);
    res.P_IS = st.P_vir;
    res.n_neg = 0;
    res.mean_ln_omega = 0.0;
    res.G_NA_qlm = 0.0;
    res.frac_modes_qlm = 0.0;
    res.mean_ln_w_qlm = 0.0;
    int nbins = int(OMEGA_EDGES.size()) - 1;
    res.bin_gna.assign(nbins, 0.0);
    res.bin_cnt.assign(nbins, 0.0);
    res.bin_lnw.assign(nbins, 0.0);

    double invV = 1.0 / st.V;
    double gna_ch[5] = {0, 0, 0, 0, 0};

    // Identify the 3 translational zero modes (smallest |lambda|)
    int n_pos = 0;
    int n_qlm = 0;
    for (int k = 0; k < dim; ++k) {
        double lam = eigvals[k];
        if (k < 3 && std::abs(lam) < 1e-6) continue; // translational zero modes
        if (lam <= 1e-8) {
            if (lam < -1e-6) res.n_neg++;
            continue;
        }
        n_pos++;
        double w = std::sqrt(lam);
        double lnw = std::log(w);
        res.mean_ln_omega += lnw;

        const double* evec = &D[size_t(k) * dim];
        // Compute participation ratio PR = 1 / (N * sum_i |e_i|^4)
        double sum4 = 0.0;
        for (int i = 0; i < N; ++i) {
            double e0 = evec[3*i], e1 = evec[3*i+1], e2 = evec[3*i+2];
            double norm2 = e0*e0 + e1*e1 + e2*e2;
            sum4 += norm2 * norm2;
        }
        double PR = 1.0 / (double(N) * sum4);

        // Projections onto 5 shear channels
        double gna_mode_avg = 0.0;
        for (int c = 0; c < 5; ++c) {
            const double* xic = &Xi[c * dim];
            double dot = 0.0;
            for (int m_idx = 0; m_idx < dim; ++m_idx) dot += xic[m_idx] * evec[m_idx];
            double contrib = (dot * dot / lam) * invV;
            gna_ch[c] += contrib;
            gna_mode_avg += 0.2 * contrib;
        }

        if (PR < 0.1) {
            n_qlm++;
            res.G_NA_qlm += gna_mode_avg;
            res.mean_ln_w_qlm += lnw;
        }
        for (int b = 0; b < nbins; ++b) {
            if (w >= OMEGA_EDGES[b] && w < OMEGA_EDGES[b + 1]) {
                res.bin_gna[b] += gna_mode_avg;
                res.bin_cnt[b] += 1.0;
                res.bin_lnw[b] += lnw;
                break;
            }
        }
    }

    res.mean_ln_omega /= double(N);
    res.mean_ln_omega_all = (n_pos > 0) ? (res.mean_ln_omega * double(N) / double(n_pos)) : 0.0;
    res.frac_modes_qlm = double(n_qlm) / double(std::max(1, n_pos));
    res.mean_ln_w_qlm /= double(N);
    for (int b = 0; b < nbins; ++b) {
        res.bin_cnt[b] /= double(std::max(1, n_pos));
        res.bin_lnw[b] /= double(N);
    }

    double gb_avg = 0, gbl_avg = 0, gna_avg = 0;
    for (int c = 0; c < 5; ++c) {
        res.G_born_5[c] = gb_ch[c] * invV;
        res.G_NA_5[c] = gna_ch[c];
        gb_avg += 0.2 * res.G_born_5[c];
        gbl_avg += 0.2 * (gb_lagr_ch[c] * invV);
        gna_avg += 0.2 * gna_ch[c];
    }
    res.G_born_simple = gb_avg;
    res.G_born_lagr = gbl_avg;
    res.G_NA = gna_avg;
    res.G_IS = gb_avg - gna_avg;
    return res;
}

// Compute exact s_harm(T) in hbar=1 units matching s_id(T, rho)
double compute_s_harm(const State& st, double T, double mean_ln_omega) {
    double Mtot = 0.0;
    for (int i = 0; i < st.N; ++i) Mtot += st.mass[i];
    double s_vib = (3.0 - 3.0 / st.N) * (1.0 + std::log(T)) - mean_ln_omega;
    double s_com = (1.5 + std::log(st.V * std::pow(Mtot * T / (2.0 * PI), 1.5))) / st.N;
    return s_vib + s_com;
}

double compute_s_id(const State& st, const Model& m, double T) {
    double xA = double(st.NA) / st.N;
    double xB = double(st.NB) / st.N;
    // Exact finite-N ideal gas entropy using lgamma(NA+1) + lgamma(NB+1)
    double ln_fact = (std::lgamma(st.NA + 1.0) + std::lgamma(st.NB + 1.0)) / st.N;
    double ln_V = std::log(st.V);
    double ln_m = xA * std::log(m.mass[0]) + xB * std::log(m.mass[1]);
    // S_id / N = 1.5 + ln V - (ln(NA!)+ln(NB!))/N + 1.5*ln(T/(2*pi)) + 1.5*sum x_a ln m_a
    return 1.5 + ln_V - ln_fact + 1.5 * std::log(T / (2.0 * PI)) + 1.5 * ln_m;
}

// Direct finite-difference Lees-Edwards simple-shear modulus (for exact unit test!)
double finite_diff_simple_shear_G(const State& st_is, const Model& m, bool relax, double gamma = 1e-5) {
    auto eval_sheared_U = [&](double g) -> double {
        State s = st_is;
        // Convert to fractional coords, shear box H = [[L, g*L, 0], [0, L, 0], [0, 0, L]]
        // Minimize in fractional coords if relax == true
        int N = s.N;
        double L = s.L;
        std::vector<double> sx(N), sy(N), sz(N);
        for (int i = 0; i < N; ++i) {
            sx[i] = s.x[i] / L; sy[i] = s.y[i] / L; sz[i] = s.z[i] / L;
        }
        auto calc_U_F = [&](std::vector<double>& fx_out, std::vector<double>& fy_out, std::vector<double>& fz_out) -> double {
            fx_out.assign(N, 0.0); fy_out.assign(N, 0.0); fz_out.assign(N, 0.0);
            double U = 0.0;
            for (int i = 0; i < N; ++i) {
                int ti = s.type[i];
                for (int j = i + 1; j < N; ++j) {
                    double dsx = sx[i] - sx[j]; dsx -= std::round(dsx);
                    double dsy = sy[i] - sy[j]; dsy -= std::round(dsy);
                    double dsz = sz[i] - sz[j]; dsz -= std::round(dsz);
                    double dx = L * (dsx + g * dsy);
                    double dy = L * dsy;
                    double dz = L * dsz;
                    double r2 = dx*dx + dy*dy + dz*dz;
                    int tj = s.type[j];
                    if (r2 < m.pp[ti][tj].rc2) {
                        double v, vpr, c_val;
                        m.eval_pair(ti, tj, r2, v, vpr, c_val);
                        U += v;
                        double fm = -vpr;
                        // Force in Cartesian coords; gradient w.r.t. s_x is L*F_x, w.r.t. s_y is L*(F_y + g*F_x)
                        double fxi = fm * dx, fyi = fm * dy, fzi = fm * dz;
                        fx_out[i] += fxi; fy_out[i] += fyi; fz_out[i] += fzi;
                        fx_out[j] -= fxi; fy_out[j] -= fyi; fz_out[j] -= fzi;
                    }
                }
            }
            return U;
        };
        std::vector<double> fx, fy, fz;
        double U = calc_U_F(fx, fy, fz);
        if (!relax) return U;
        // FIRE in Cartesian displacement (dsx = (drx - g*dry)/L, dsy = dry/L, dsz = drz/L)
        std::vector<double> vx(N, 0.0), vy(N, 0.0), vz(N, 0.0);
        double dt = 0.005, alpha = 0.25;
        int npos = 0;
        for (int step = 0; step < 12000; ++step) {
            double fmax = 0, f2 = 0, v2 = 0, P = 0;
            for (int i = 0; i < N; ++i) {
                fmax = std::max(fmax, std::max(std::abs(fx[i]), std::max(std::abs(fy[i]), std::abs(fz[i]))));
                f2 += fx[i]*fx[i] + fy[i]*fy[i] + fz[i]*fz[i];
                v2 += vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i];
                P += fx[i]*vx[i] + fy[i]*vy[i] + fz[i]*vz[i];
            }
            if (fmax < 1e-12) break;
            if (P > 0) {
                npos++;
                if (npos > 5) { dt = std::min(dt * 1.1, 0.05); alpha *= 0.99; }
                double rat = std::sqrt(v2 / std::max(f2, 1e-30));
                for (int i = 0; i < N; ++i) {
                    vx[i] = (1 - alpha)*vx[i] + alpha*rat*fx[i];
                    vy[i] = (1 - alpha)*vy[i] + alpha*rat*fy[i];
                    vz[i] = (1 - alpha)*vz[i] + alpha*rat*fz[i];
                }
            } else {
                npos = 0; dt = std::max(dt * 0.5, 1e-4); alpha = 0.25;
                std::fill(vx.begin(), vx.end(), 0.0);
                std::fill(vy.begin(), vy.end(), 0.0);
                std::fill(vz.begin(), vz.end(), 0.0);
            }
            for (int i = 0; i < N; ++i) {
                vx[i] += dt * fx[i]; vy[i] += dt * fy[i]; vz[i] += dt * fz[i];
                double drx = dt * vx[i], dry = dt * vy[i], drz = dt * vz[i];
                sx[i] += (drx - g * dry) / L;
                sy[i] += dry / L;
                sz[i] += drz / L;
            }
            U = calc_U_F(fx, fy, fz);
        }
        return U;
    };
    double U0 = eval_sheared_U(0.0);
    double Up = eval_sheared_U(+gamma);
    double Um = eval_sheared_U(-gamma);
    return (Up - 2.0 * U0 + Um) / (gamma * gamma * st_is.V);
}

// Measure in-basin anharmonic energy e_anh(T') and in-basin stress fluctuation G_fluct(T')
struct BasinWarmResult {
    double e_anh_T;      // e_anh(T) at target T
    double s_anh_T;      // exact integral int_0^T (de_anh/dT')/T' dT'
    double G_fluct_T;    // <G_Born> - (V/T) Var(sigma_vir) inside basin at T
    double G_born_T;     // <G_Born> inside basin at T
    double escape_frac;  // fraction of grid points that escaped basin
};

BasinWarmResult measure_basin_anharmonic(const State& st_is, const Model& m, double T,
                                         double dt, int n_grid, int n_equil, int n_prod,
                                         std::mt19937_64& rng) {
    // Warm inherent structure across safe low-T' grid [0.04*T, ..., 0.38*T] to extract exact
    // in-basin anharmonic energy e_anh(T') = c2*T'^2 + c3*T'^3 without basin hopping,
    // plus one short in-basin run at T'=T to measure G_fluct(T) as cross-check of G_pl(T).
    int n_low = std::max(3, n_grid - 1);
    std::vector<double> Tg(n_low), eanh(n_low, 0.0);
    std::vector<bool> ok(n_low, false);
    int n_esc = 0;
    double gamma_lang = 3.0;

    for (int k = 0; k < n_low; ++k) {
        double frac = 0.04 + 0.34 * double(k) / double(std::max(1, n_low - 1));
        Tg[k] = frac * T;
        State s = st_is;
        s.draw_velocities(Tg[k], rng);
        s.compute_forces(m, false);
        for (int step = 0; step < n_equil; ++step)
            s.step_baoab(m, dt, Tg[k], gamma_lang, rng);
        double sumU = 0.0;
        int nsamp = 0;
        for (int step = 0; step < n_prod; ++step) {
            s.step_baoab(m, dt, Tg[k], gamma_lang, rng);
            if ((step + 1) % 5 == 0) {
                sumU += s.U / s.N;
                nsamp++;
            }
        }
        // Check basin preservation via quick quench
        State sq = s;
        sq.fire_quench(m, 1e-5, 350, 0.01);
        bool escaped = (std::abs(sq.U / sq.N - st_is.U / st_is.N) > 5e-4);
        if (escaped) n_esc++;
        ok[k] = !escaped;
        double mean_epot = sumU / nsamp;
        double harm_epot = st_is.U / st_is.N + 1.5 * (1.0 - 1.0 / s.N) * Tg[k];
        eanh[k] = mean_epot - harm_epot;
    }

    // Fit y(T') = e_anh(T') / T'^2 = c2 + c3 * T' on unescaped points
    std::vector<double> ok_T, ok_y;
    for (int k = 0; k < n_low; ++k) {
        if (ok[k]) { ok_T.push_back(Tg[k]); ok_y.push_back(eanh[k] / (Tg[k] * Tg[k])); }
    }
    double c2 = 0.0, c3 = 0.0;
    if (ok_T.size() >= 2) {
        double mT = 0, mY = 0;
        for (size_t i = 0; i < ok_T.size(); ++i) { mT += ok_T[i]; mY += ok_y[i]; }
        mT /= ok_T.size(); mY /= ok_T.size();
        double num = 0, den = 0;
        for (size_t i = 0; i < ok_T.size(); ++i) {
            num += (ok_T[i] - mT) * (ok_y[i] - mY);
            den += (ok_T[i] - mT) * (ok_T[i] - mT);
        }
        c3 = (den > 1e-12) ? (num / den) : 0.0;
        c2 = mY - c3 * mT;
    } else if (ok_T.size() == 1) {
        c2 = ok_y[0];
    }
    // Exact analytical integral of (de_anh/dT')/T' for e_anh = c2*T'^2 + c3*T'^3:
    // e_anh(T) = c2*T^2 + c3*T^3, s_anh(T) = 2*c2*T + 1.5*c3*T^2
    double e_anh_T = (c2 + c3 * T) * T * T;
    double s_anh_T = 2.0 * c2 * T + 1.5 * c3 * T * T;

    // Short in-basin run at T'=T for G_fluct cross-check
    State sT = st_is;
    sT.draw_velocities(T, rng);
    sT.compute_forces(m, false);
    for (int step = 0; step < n_equil; ++step)
        sT.step_baoab(m, dt, T, gamma_lang, rng);
    double sumGB = 0.0, sumS[5] = {0}, sumS2[5] = {0};
    int nsT = 0, ngb = 0;
    for (int step = 0; step < n_prod; ++step) {
        sT.step_baoab(m, dt, T, gamma_lang, rng);
        if ((step + 1) % 5 == 0) {
            if ((step + 1) % 25 == 0) { sT.compute_forces(m, true); sumGB += sT.G_born_simple; ngb++; }
            double sv[5], stot[5];
            sT.get_shear_stresses(sv, stot);
            for (int c = 0; c < 5; ++c) { sumS[c] += sv[c]; sumS2[c] += sv[c] * sv[c]; }
            nsT++;
        }
    }
    double G_born_last = sumGB / std::max(1, ngb);
    double var_avg = 0.0;
    for (int c = 0; c < 5; ++c) {
        double mu = sumS[c] / nsT;
        var_avg += 0.2 * (sumS2[c] / nsT - mu * mu);
    }
    double G_fluct_last = G_born_last - (sT.V / T) * var_avg;

    BasinWarmResult out;
    out.e_anh_T = e_anh_T;
    out.s_anh_T = s_anh_T;
    out.G_fluct_T = G_fluct_last;
    out.G_born_T = G_born_last;
    out.escape_frac = double(n_esc) / double(n_low);
    return out;
}

// Measure stress ACF C_sigma(t) and self-intermediate scattering function F_s(q, t) in pure NVE
struct DynResult {
    double G0_tot;       // C_sigma_tot(0) = rho*T + G_born_simple
    double G_born_eq;    // <G_born_simple>
    double tau_alpha;    // F_s(q, tau_alpha) = 1/e
    double G_pl;         // low-variance Wittmer-Xu-Baschnagel plateau modulus G_SF(t_pl)
    double G_pl_acf;     // direct stress ACF C_sigma(t_pl) at same t_pl (cross-check)
    double t_pl;         // extracted plateau window time
    double dE_rel;       // NVE energy drift
    std::vector<double> lags;
    std::vector<double> c_sig;
    std::vector<double> g_sf;
    std::vector<double> fs_q;
};

DynResult measure_dynamics_nve(const State& st_eq, const Model& m, double T,
                               double dt, int n_steps, int sample_stride,
                               std::mt19937_64& rng) {
    State s = st_eq;
    // Brief NVT thermalization before releasing to NVE
    s.compute_forces(m, false);
    for (int i = 0; i < 400; ++i) {
        s.step_vv(m, dt);
        s.csvr_thermostat(T, dt, 20.0 * dt, rng);
    }
    double E0 = s.U + s.kinetic_energy();

    int n_frames = n_steps / sample_stride;
    std::vector<std::array<double, 5>> stot_hist(n_frames);
    std::vector<std::array<double, 5>> svir_hist(n_frames);
    // Track unwrapped positions for F_s(q, t)
    std::vector<double> ux = s.x, uy = s.y, uz = s.z;
    std::vector<double> px = s.x, py = s.y, pz = s.z;
    // Store unwrapped coords on sparse frames for F_s
    int pos_stride = std::max(1, n_frames / 400);
    std::vector<std::vector<double>> pos_x, pos_y, pos_z;
    std::vector<int> pos_frame_idx;

    double sum_GB = 0.0, sum_T = 0.0;
    double max_dE = 0.0;

    for (int f = 0; f < n_frames; ++f) {
        for (int k = 0; k < sample_stride; ++k) {
            s.step_vv(m, dt);
        }
        // Unwrap displacement since last frame
        for (int i = 0; i < s.N; ++i) {
            ux[i] += s.min_img(s.x[i] - px[i]);
            uy[i] += s.min_img(s.y[i] - py[i]);
            uz[i] += s.min_img(s.z[i] - pz[i]);
            px[i] = s.x[i]; py[i] = s.y[i]; pz[i] = s.z[i];
        }
        bool need_gb = (f % 10 == 0);
        if (need_gb) { s.compute_forces(m, true); sum_GB += s.G_born_simple; }
        double K = s.kinetic_energy();
        sum_T += 2.0 * K / (3.0 * s.N - 3.0);
        double dE = std::abs((s.U + K - E0) / std::max(1.0, std::abs(E0)));
        if (dE > max_dE) max_dE = dE;

        double sv[5], stot[5];
        s.get_shear_stresses(sv, stot);
        for (int c = 0; c < 5; ++c) {
            svir_hist[f][c] = sv[c];
            stot_hist[f][c] = stot[c];
        }
        if (f % pos_stride == 0) {
            pos_x.push_back(ux); pos_y.push_back(uy); pos_z.push_back(uz);
            pos_frame_idx.push_back(f);
        }
    }

    double T_meas = sum_T / n_frames;
    int n_gb = (n_frames + 9) / 10;
    double G_born_eq = sum_GB / n_gb;

    // Build log-spaced lag indices in frames
    std::vector<int> lag_f;
    lag_f.push_back(0);
    for (int df = 1; df < n_frames / 2; ) {
        lag_f.push_back(df);
        int next_df = int(std::ceil(df * 1.18));
        if (next_df <= df) next_df = df + 1;
        df = next_df;
    }

    DynResult res;
    res.G_born_eq = G_born_eq;
    res.dE_rel = max_dE;
    res.lags.resize(lag_f.size());
    res.c_sig.resize(lag_f.size());
    res.g_sf.resize(lag_f.size());

    // Prefix sums of svir and svir^2 for O(N) exact window-variance G_SF(dt) (Wittmer-Xu-Baschnagel 2013)
    std::vector<std::array<double, 5>> pref1(n_frames + 1), pref2(n_frames + 1);
    pref1[0].fill(0.0); pref2[0].fill(0.0);
    for (int f = 0; f < n_frames; ++f) {
        for (int c = 0; c < 5; ++c) {
            double v = svir_hist[f][c];
            pref1[f + 1][c] = pref1[f][c] + v;
            pref2[f + 1][c] = pref2[f][c] + v * v;
        }
    }

    double prefac = s.V / T_meas;
    for (size_t li = 0; li < lag_f.size(); ++li) {
        int df = lag_f[li];
        res.lags[li] = df * sample_stride * dt;
        double acc = 0.0;
        int cnt = n_frames - df;
        int ostr = std::max(1, cnt / 6000);
        int norig = 0;
        for (int t0 = 0; t0 < cnt; t0 += ostr) {
            double dot = 0.0;
            for (int c = 0; c < 5; ++c)
                dot += stot_hist[t0][c] * stot_hist[t0 + df][c];
            acc += 0.2 * dot;
            norig++;
        }
        res.c_sig[li] = prefac * (acc / norig);

        // Exact window-variance G_SF(W) over windows of length W = df + 1 frames
        if (df == 0) {
            res.g_sf[li] = G_born_eq;
        } else {
            int W = df + 1;
            int nwin = n_frames - W + 1;
            int wstr = std::max(1, nwin / 3000);
            double var_sum = 0.0;
            int nw = 0;
            double invW = 1.0 / double(W);
            for (int t0 = 0; t0 < nwin; t0 += wstr) {
                double v5 = 0.0;
                for (int c = 0; c < 5; ++c) {
                    double m1 = (pref1[t0 + W][c] - pref1[t0][c]) * invW;
                    double m2 = (pref2[t0 + W][c] - pref2[t0][c]) * invW;
                    v5 += (m2 - m1 * m1);
                }
                var_sum += 0.2 * v5;
                nw++;
            }
            res.g_sf[li] = G_born_eq - prefac * (var_sum / nw);
        }
    }
    res.G0_tot = res.c_sig[0];

    // Compute F_s(q, t) from pos snapshots
    double q = m.q_peak;
    int np = int(pos_x.size());
    res.tau_alpha = -1.0;
    std::vector<double> fs_t, fs_val;
    for (int dp = 1; dp < np / 2; ) {
        double dt_lag = (pos_frame_idx[dp] - pos_frame_idx[0]) * sample_stride * dt;
        double acc = 0.0;
        int cnt = np - dp;
        int ostr = std::max(1, cnt / 60);
        int norig = 0;
        for (int p0 = 0; p0 < cnt; p0 += ostr) {
            double s_cos = 0.0;
            for (int i = 0; i < s.N; ++i) {
                double dx = pos_x[p0 + dp][i] - pos_x[p0][i];
                double dy = pos_y[p0 + dp][i] - pos_y[p0][i];
                double dz = pos_z[p0 + dp][i] - pos_z[p0][i];
                s_cos += (std::cos(q * dx) + std::cos(q * dy) + std::cos(q * dz)) / 3.0;
            }
            acc += s_cos / s.N;
            norig++;
        }
        double fv = acc / norig;
        fs_t.push_back(dt_lag);
        fs_val.push_back(fv);
        int next_dp = int(std::ceil(dp * 1.25));
        if (next_dp <= dp) next_dp = dp + 1;
        dp = next_dp;
    }
    res.fs_q = fs_val;
    double inv_e = std::exp(-1.0);
    for (size_t k = 0; k + 1 < fs_val.size(); ++k) {
        if (fs_val[k] >= inv_e && fs_val[k+1] < inv_e) {
            double w = (std::log(fs_val[k]) - (-1.0)) / (std::log(fs_val[k]) - std::log(std::max(1e-6, fs_val[k+1])));
            res.tau_alpha = fs_t[k] * std::pow(fs_t[k+1] / fs_t[k], w);
            break;
        }
    }
    if (res.tau_alpha < 0 && !fs_val.empty() && fs_val[0] < inv_e) {
        res.tau_alpha = fs_t[0];
    }

    // Extract plateau modulus G_pl from the low-variance Wittmer-Xu-Baschnagel stress-fluctuation curve G_SF(dt)
    // Minimum of |d G_SF / d ln dt| in the caging window [t_min_pl, t_max_pl]
    double best_slope = 1e30;
    int best_idx = -1;
    double t_min_pl = 0.6;
    double t_max_pl = (res.tau_alpha > 3.0) ? std::min(0.45 * res.tau_alpha, res.lags.back() * 0.7)
                                            : std::min(2.5, res.lags.back() * 0.7);
    if (res.tau_alpha < 0.0) t_max_pl = res.lags.back() * 0.7; // deeply supercooled (tau > sim window): plateau extends across whole window!
    for (size_t k = 1; k + 1 < res.lags.size(); ++k) {
        if (res.lags[k] < t_min_pl || res.lags[k] > t_max_pl) continue;
        if (res.g_sf[k] <= 0.0) continue;
        double slope = std::abs(res.g_sf[k+1] - res.g_sf[k-1]) / std::log(res.lags[k+1] / res.lags[k-1]);
        if (slope < best_slope) {
            best_slope = slope;
            best_idx = int(k);
        }
    }
    if (best_idx >= 0) {
        res.G_pl = res.g_sf[best_idx];
        res.G_pl_acf = res.c_sig[best_idx];
        res.t_pl = res.lags[best_idx];
    } else {
        size_t k0 = 0;
        for (size_t k = 0; k < res.lags.size(); ++k)
            if (std::abs(res.lags[k] - 1.0) < std::abs(res.lags[k0] - 1.0)) k0 = k;
        res.G_pl = res.g_sf[k0];
        res.G_pl_acf = res.c_sig[k0];
        res.t_pl = res.lags[k0];
    }
    return res;
}

// ============================================================================
// UNIT TESTS
// ============================================================================
void run_unit_tests() {
    std::cout << "=== RUNNING COMPREHENSIVE UNIT TESTS ===\n";
    std::mt19937_64 rng(12345);
    std::vector<std::string> models = {"KA_LJ", "KA_LJ_SF", "KA_WCA", "IPL6", "IPL12", "IPL18", "WAHN"};
    for (const auto& mname : models) {
        Model m; m.init(mname);
        double rho = (mname == "WAHN") ? 0.75 : ((mname == "IPL6") ? 1.0 : 1.2);
        double T = (mname == "IPL18") ? 3.0 : ((mname == "IPL12") ? 2.0 : 1.0);
        State st; st.init_lattice(180, rho, m, rng);
        st.draw_velocities(T, rng);
        st.compute_forces(m, false);
        double dt = 0.002;
        for (int step = 0; step < 3000; ++step) {
            st.step_vv(m, dt);
            st.csvr_thermostat(T, dt, 0.05, rng);
        }
        // 1. NVE energy conservation check
        double E0 = st.U + st.kinetic_energy();
        double max_dE = 0.0;
        for (int step = 0; step < 500; ++step) {
            st.step_vv(m, dt);
            double dE = std::abs((st.U + st.kinetic_energy() - E0) / std::max(1.0, std::abs(E0)));
            if (dE > max_dE) max_dE = dE;
        }
        // 2. Quench and check Hessian vs finite-difference Lees-Edwards simple shear!
        State sq = st;
        int qsteps = sq.fire_quench(m, 1e-12, 15000, 0.005);
        HessianResult hr = analyze_hessian(sq, m);
        double G_born_fd = finite_diff_simple_shear_G(sq, m, false, 1e-5);
        double G_is_fd = finite_diff_simple_shear_G(sq, m, true, 1e-5);
        // Note: finite_diff_simple_shear_G does xy simple shear, so compare to channel 0!
        // For exact xy simple shear: Born = G_lagr_0 + (1/V)sum (v'/r) y^2 (whereas hr.G_born_5[0] uses 0.5*(x^2+y^2))
        // Compute exact xy simple-shear Born for comparison:
        double gb_xy_exact = hr.G_born_5[0] + 0.5 * (sq.vir[0] - sq.vir[1]); // Wait: P_yy - 0.5*(P_xx+P_yy) = 0.5*(P_yy-P_xx), sign: vir[0]=P_xx, vir[1]=P_yy; -P_yy vs -0.5*(P_xx+P_yy) differs by +0.5*(P_xx - P_yy)
        double gis_xy_exact = gb_xy_exact - hr.G_NA_5[0];

        std::cout << std::fixed << std::setprecision(6)
                  << "Model=" << std::setw(8) << mname
                  << " | NVE_dE=" << std::scientific << std::setprecision(2) << max_dE
                  << std::fixed << std::setprecision(6)
                  << " | qsteps=" << std::setw(4) << qsteps
                  << " | n_neg=" << hr.n_neg
                  << " | GB_xy_ana=" << gb_xy_exact << " vs FD=" << G_born_fd
                  << " (err=" << std::scientific << std::setprecision(2) << std::abs(gb_xy_exact - G_born_fd) << ")"
                  << std::fixed << std::setprecision(6)
                  << " | GIS_xy_ana=" << gis_xy_exact << " vs FD=" << G_is_fd
                  << " (err=" << std::scientific << std::setprecision(2) << std::abs(gis_xy_exact - G_is_fd) << ")";
        if (!m.pp[0][0].is_lj) {
            int n = m.pp[0][0].ipl_n;
            double ipl_pred = (double(n) * (n - 3.0) / 15.0) * rho * hr.e_IS;
            std::cout << std::fixed << std::setprecision(4)
                      << " | IPL_Born_iso=" << hr.G_born_simple << " vs n(n-3)/15*u=" << ipl_pred
                      << " (ratio=" << hr.G_born_simple / ipl_pred << ")";
        }
        std::cout << "\n";
    }

    // 3. Harmonic-limit stress-fluctuation check on KA_LJ at low T' = 0.002 inside fixed basin
    {
        Model m; m.init("KA_LJ");
        State st; st.init_lattice(180, 1.2, m, rng);
        st.draw_velocities(0.55, rng);
        st.compute_forces(m, false);
        for (int step = 0; step < 6000; ++step) {
            st.step_vv(m, 0.004);
            st.csvr_thermostat(0.55, 0.004, 0.08, rng);
        }
        st.fire_quench(m, 1e-12, 15000, 0.008);
        HessianResult hr = analyze_hessian(st, m);
        BasinWarmResult bw = measure_basin_anharmonic(st, m, 0.002, 0.003, 3, 2000, 15000, rng);
        std::cout << std::fixed << std::setprecision(5)
                  << "Harmonic limit check (KA_LJ T'=0.002): G_IS=" << hr.G_IS
                  << " vs G_fluct=" << bw.G_fluct_T
                  << " (rel_diff=" << std::abs(bw.G_fluct_T - hr.G_IS)/hr.G_IS << "), e_anh=" << bw.e_anh_T << "\n";
    }

    // 4. Hybrid MD+MC NPT pressure check on KA_LJ at T=1.0, P=5.0
    {
        Model m; m.init("KA_LJ");
        State st; st.init_lattice(180, 1.06, m, rng);
        st.draw_velocities(1.0, rng);
        st.compute_forces(m, false);
        double P_target = 5.0;
        double sumP = 0.0, sumRho = 0.0;
        int nacc = 0, ntry = 0, nsamp = 0;
        for (int step = 0; step < 25000; ++step) {
            st.step_vv(m, 0.004);
            st.csvr_thermostat(1.0, 0.004, 0.08, rng);
            if ((step + 1) % 20 == 0) {
                ntry++;
                if (st.mc_volume_move(m, 1.0, P_target, 0.018, rng)) nacc++;
            }
            if (step >= 5000 && (step + 1) % 10 == 0) {
                double T_inst = 2.0 * st.kinetic_energy() / (3.0 * st.N - 3.0);
                sumP += st.rho * T_inst + st.P_vir;
                sumRho += st.rho;
                nsamp++;
            }
        }
        std::cout << std::fixed << std::setprecision(5)
                  << "NPT check (KA_LJ T=1.0 P_target=5.0): <P>=" << sumP/nsamp
                  << " <rho>=" << sumRho/nsamp << " acc=" << double(nacc)/ntry << "\n";
    }
    std::cout << "=== UNIT TESTS COMPLETE ===\n";
}

// ============================================================================
// ISOTHERMAL THERMODYNAMIC INTEGRATION LEG (ideal gas -> target rho at T_ref)
// ============================================================================
void run_ti_isotherm(const Model& m, int N, double T_ref, double rho_max, int n_pts,
                     double dt, int n_equil, int n_prod, uint64_t seed, const std::string& out_csv) {
    std::mt19937_64 rng(seed);
    double B2 = m.compute_B2(T_ref);
    std::ofstream ofs(out_csv);
    ofs << std::setprecision(10);
    ofs << "# model=" << m.name << " N=" << N << " T_ref=" << T_ref << " B2=" << B2 << "\n";
    ofs << "rho,Z,Z_err,epot,epot_err,f_ex,s_ex,s_id,s_tot\n";

    std::vector<double> rhos(n_pts + 1), integrands(n_pts + 1);
    std::vector<double> Zs(n_pts + 1), Zerrs(n_pts + 1), epots(n_pts + 1), eerrs(n_pts + 1);
    rhos[0] = 0.0;
    integrands[0] = B2;
    Zs[0] = 1.0; Zerrs[0] = 0.0; epots[0] = 0.0; eerrs[0] = 0.0;

    for (int k = 1; k <= n_pts; ++k) {
        // Denser grid near low and high rho using smooth spacing
        double u = double(k) / double(n_pts);
        double rho = rho_max * (0.25 * u + 0.75 * u * u);
        if (k == n_pts) rho = rho_max;
        rhos[k] = rho;

        State st; st.init_lattice(N, rho, m, rng);
        st.draw_velocities(T_ref, rng);
        st.compute_forces(m, false);
        // Gentle warmup if overlaps exist
        for (int step = 0; step < 500; ++step) {
            st.step_vv(m, 0.25 * dt);
            st.csvr_thermostat(T_ref, 0.25 * dt, 5.0 * dt, rng);
        }
        for (int step = 0; step < n_equil; ++step) {
            st.step_vv(m, dt);
            st.csvr_thermostat(T_ref, dt, 20.0 * dt, rng);
        }
        const int nblocks = 10;
        int bsteps = std::max(100, n_prod / nblocks);
        std::vector<double> bZ(nblocks), bE(nblocks);
        for (int b = 0; b < nblocks; ++b) {
            double sP = 0, sE = 0;
            int ns = 0;
            for (int step = 0; step < bsteps; ++step) {
                st.step_vv(m, dt);
                st.csvr_thermostat(T_ref, dt, 20.0 * dt, rng);
                if ((step + 1) % 5 == 0) {
                    sP += st.P_vir;
                    sE += st.U / st.N;
                    ns++;
                }
            }
            bZ[b] = 1.0 + (sP / ns) / (rho * T_ref);
            bE[b] = sE / ns;
        }
        auto mean_se = [](const std::vector<double>& v, double& mu, double& se) {
            mu = std::accumulate(v.begin(), v.end(), 0.0) / v.size();
            double s2 = 0; for (double x : v) s2 += (x - mu)*(x - mu);
            se = std::sqrt(s2 / (v.size() * (v.size() - 1)));
        };
        mean_se(bZ, Zs[k], Zerrs[k]);
        mean_se(bE, epots[k], eerrs[k]);
        integrands[k] = (Zs[k] - 1.0) / rho;

        // Trapezoidal cumulative integral from 0 to rho
        double f_ex = 0.0;
        for (int j = 0; j < k; ++j)
            f_ex += 0.5 * (integrands[j] + integrands[j + 1]) * (rhos[j + 1] - rhos[j]);
        f_ex *= T_ref;
        double s_ex = (epots[k] - f_ex) / T_ref;
        double s_id = compute_s_id(st, m, T_ref);
        double s_tot = s_id + s_ex;
        ofs << rho << "," << Zs[k] << "," << Zerrs[k] << "," << epots[k] << "," << eerrs[k]
            << "," << f_ex << "," << s_ex << "," << s_id << "," << s_tot << "\n";
        ofs.flush();
    }
}

// ============================================================================
// PARALLEL TEMPERING NVT / NPT + FULL ELASTICITY, ENTROPY & SPECTRAL ANALYSIS
// ============================================================================
struct PTConfig {
    Model m;
    int N;
    bool is_npt;
    double rho_init;
    double P_target;
    std::vector<double> Ts; // ascending order!
    double dt;
    int n_equil_sweeps;   // each sweep = steps_per_sweep MD steps + PT swap attempt
    int n_prod_sweeps;
    int steps_per_sweep;
    int n_quenches;       // number of independent snapshots to quench & diagonalize per T
    int n_basin_warm;     // number of quenched snapshots to warm for s_anh & G_fluct
    int nve_steps;        // NVE production steps for C_sigma(t) and F_s(q, t)
    int nve_runs;         // independent NVE trajectories per T
    double ftol;          // FIRE force tolerance
    uint64_t seed;
    std::string out_prefix;
};

void run_pt(const PTConfig& cfg) {
    std::mt19937_64 rng(cfg.seed);
    int M = int(cfg.Ts.size());
    std::vector<State> reps(M);
    std::vector<double> dlnV(M, 0.015);
    for (int r = 0; r < M; ++r) {
        reps[r].init_lattice(cfg.N, cfg.rho_init, cfg.m, rng);
        reps[r].draw_velocities(cfg.Ts[r], rng);
        reps[r].compute_forces(cfg.m, false);
        // Gentle overlap removal
        for (int step = 0; step < 600; ++step) {
            reps[r].step_vv(cfg.m, 0.25 * cfg.dt);
            reps[r].csvr_thermostat(cfg.Ts[r], 0.25 * cfg.dt, 5.0 * cfg.dt, rng);
        }
    }

    std::vector<int> swap_try(M - 1, 0), swap_acc(M - 1, 0);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    auto do_sweep = [&](int sweep_idx, bool adapt_dlnV) {
        for (int r = 0; r < M; ++r) {
            double Tr = cfg.Ts[r];
            int vtry = 0, vacc = 0;
            for (int step = 0; step < cfg.steps_per_sweep; ++step) {
                reps[r].step_vv(cfg.m, cfg.dt);
                reps[r].csvr_thermostat(Tr, cfg.dt, 25.0 * cfg.dt, rng);
                if (cfg.is_npt && (step + 1) % 25 == 0) {
                    vtry++;
                    if (reps[r].mc_volume_move(cfg.m, Tr, cfg.P_target, dlnV[r], rng)) vacc++;
                }
            }
            if (cfg.is_npt && adapt_dlnV && vtry > 0) {
                double rate = double(vacc) / vtry;
                if (rate < 0.25) dlnV[r] *= 0.92;
                else if (rate > 0.55) dlnV[r] *= 1.08;
                dlnV[r] = std::clamp(dlnV[r], 0.001, 0.15);
            }
        }
        // Replica exchange attempt (alternating even/odd pairs)
        int parity = sweep_idx & 1;
        for (int r = parity; r + 1 < M; r += 2) {
            swap_try[r]++;
            double b1 = 1.0 / cfg.Ts[r], b2 = 1.0 / cfg.Ts[r + 1];
            double H1 = reps[r].U + (cfg.is_npt ? cfg.P_target * reps[r].V : 0.0);
            double H2 = reps[r + 1].U + (cfg.is_npt ? cfg.P_target * reps[r + 1].V : 0.0);
            // Exact PT acceptance: exp((b1 - b2) * (H1 - H2))
            double arg = (b1 - b2) * (H1 - H2);
            if (arg >= 0.0 || u01(rng) < std::exp(arg)) {
                swap_acc[r]++;
                std::swap(reps[r], reps[r + 1]);
                // Rescale velocities to match new replica temperatures
                double s1 = std::sqrt(cfg.Ts[r] / cfg.Ts[r + 1]);
                double s2 = 1.0 / s1;
                for (int i = 0; i < cfg.N; ++i) {
                    reps[r].vx[i] *= s1; reps[r].vy[i] *= s1; reps[r].vz[i] *= s1;
                    reps[r+1].vx[i] *= s2; reps[r+1].vy[i] *= s2; reps[r+1].vz[i] *= s2;
                }
            }
        }
    };

    // Equilibration phase
    for (int sw = 0; sw < cfg.n_equil_sweeps; ++sw) {
        do_sweep(sw, sw < cfg.n_equil_sweeps / 2);
    }

    // Reset swap stats for production
    std::fill(swap_try.begin(), swap_try.end(), 0);
    std::fill(swap_acc.begin(), swap_acc.end(), 0);

    // Production accumulators (10 blocks per T for exact block SEs)
    const int nblocks = 10;
    int sw_per_blk = std::max(1, cfg.n_prod_sweeps / nblocks);
    int total_prod_sw = sw_per_blk * nblocks;

    std::vector<std::vector<double>> blk_epot(M, std::vector<double>(nblocks, 0.0));
    std::vector<std::vector<double>> blk_rho(M, std::vector<double>(nblocks, 0.0));
    std::vector<std::vector<double>> blk_v(M, std::vector<double>(nblocks, 0.0));
    std::vector<std::vector<double>> blk_h(M, std::vector<double>(nblocks, 0.0));
    std::vector<std::vector<double>> blk_P(M, std::vector<double>(nblocks, 0.0));
    std::vector<std::vector<double>> blk_GB(M, std::vector<double>(nblocks, 0.0));
    std::vector<std::vector<double>> blk_cv_fluct(M, std::vector<double>(nblocks, 0.0));
    std::vector<std::vector<double>> blk_alpha_fluct(M, std::vector<double>(nblocks, 0.0));
    std::vector<std::vector<double>> blk_kappa_fluct(M, std::vector<double>(nblocks, 0.0));

    // Store snapshots for quenching, Hessian, anharmonic warming, and NVE dynamics
    int q_stride = std::max(1, total_prod_sw / cfg.n_quenches);
    int nve_stride = std::max(1, total_prod_sw / std::max(1, cfg.nve_runs));
    std::vector<std::vector<State>> q_snaps(M), nve_snaps(M);

    for (int blk = 0; blk < nblocks; ++blk) {
        std::vector<double> sE(M, 0), sE2(M, 0), sV(M, 0), sV2(M, 0), sEV(M, 0), sH(M, 0), sH2(M, 0), sHV(M, 0);
        std::vector<double> sRho(M, 0), sP(M, 0), sGB(M, 0);
        int cnt = 0;
        for (int k = 0; k < sw_per_blk; ++k) {
            int sw = blk * sw_per_blk + k;
            do_sweep(sw, false);
            cnt++;
            for (int r = 0; r < M; ++r) {
                reps[r].compute_forces(cfg.m, true);
                double ep = reps[r].U / cfg.N;
                double v = reps[r].V / cfg.N;
                double h = ep + 1.5 * cfg.Ts[r] + (cfg.is_npt ? cfg.P_target * v : 0.0);
                double Tinst = 2.0 * reps[r].kinetic_energy() / (3.0 * cfg.N - 3.0);
                double Pinst = reps[r].rho * Tinst + reps[r].P_vir;
                sE[r] += ep; sE2[r] += ep * ep;
                sV[r] += v; sV2[r] += v * v;
                sEV[r] += ep * v;
                sH[r] += h; sH2[r] += h * h; sHV[r] += h * v;
                sRho[r] += reps[r].rho;
                sP[r] += Pinst;
                sGB[r] += reps[r].G_born_simple;

                if ((sw + 1) % q_stride == 0 && int(q_snaps[r].size()) < cfg.n_quenches)
                    q_snaps[r].push_back(reps[r]);
                if (cfg.nve_runs > 0 && (sw + 1) % nve_stride == 0 && int(nve_snaps[r].size()) < cfg.nve_runs)
                    nve_snaps[r].push_back(reps[r]);
            }
        }
        for (int r = 0; r < M; ++r) {
            double Tr = cfg.Ts[r];
            double mE = sE[r] / cnt, mV = sV[r] / cnt, mH = sH[r] / cnt;
            blk_epot[r][blk] = mE;
            blk_v[r][blk] = mV;
            blk_rho[r][blk] = sRho[r] / cnt;
            blk_h[r][blk] = mH;
            blk_P[r][blk] = sP[r] / cnt;
            blk_GB[r][blk] = sGB[r] / cnt;
            double varE = sE2[r] / cnt - mE * mE;
            double varV = sV2[r] / cnt - mV * mV;
            double varH = sH2[r] / cnt - mH * mH;
            double covHV = sHV[r] / cnt - mH * mV;
            blk_cv_fluct[r][blk] = cfg.is_npt ? (1.5 + cfg.N * varH / (Tr * Tr))
                                              : (1.5 + cfg.N * varE / (Tr * Tr));
            blk_alpha_fluct[r][blk] = cfg.N * covHV / (mV * Tr * Tr);
            blk_kappa_fluct[r][blk] = cfg.N * varV / (mV * Tr);
        }
    }

    // Write summary CSV & spectral CSV
    std::ofstream ofs(cfg.out_prefix + "_summary.csv");
    std::ofstream sfs(cfg.out_prefix + "_spectra.csv");
    ofs << std::setprecision(9);
    sfs << std::setprecision(9);
    ofs << "# model=" << cfg.m.name << " N=" << cfg.N << " ensemble=" << (cfg.is_npt ? "NPT" : "NVT")
        << " P_target=" << cfg.P_target << " rho_init=" << cfg.rho_init
        << " dt=" << cfg.dt << " n_quenches=" << cfg.n_quenches << "\n";
    ofs << "T,rho,rho_err,v,v_err,P,P_err,epot,epot_err,htot,htot_err,"
        << "c_fluct,c_fluct_err,alphaP,alphaP_err,kappaT,kappaT_err,"
        << "G_born_eq,G_born_eq_err,e_IS,e_IS_err,P_IS,P_IS_err,"
        << "G_born_IS,G_born_IS_err,G_born_lagr_IS,G_NA_IS,G_NA_IS_err,G_IS,G_IS_err,"
        << "mean_ln_w,mean_ln_w_err,s_harm,s_harm_err,s_id,"
        << "e_anh,e_anh_err,s_anh,s_anh_err,G_fluct,G_fluct_err,esc_frac,"
        << "G_pl,G_pl_err,G_pl_acf,G_pl_acf_err,G0_tot,tau_alpha,nve_dE,G_NA_qlm,frac_qlm,n_neg_tot,swap_acc_up\n";

    sfs << "T,bin_lo,bin_hi,G_NA_bin,cnt_bin,lnw_bin\n";

    auto mean_se = [](const std::vector<double>& v, double& mu, double& se) {
        if (v.empty()) { mu = 0; se = 0; return; }
        mu = std::accumulate(v.begin(), v.end(), 0.0) / v.size();
        if (v.size() < 2) { se = 0; return; }
        double s2 = 0; for (double x : v) s2 += (x - mu) * (x - mu);
        se = std::sqrt(s2 / (v.size() * (v.size() - 1)));
    };

    for (int r = 0; r < M; ++r) {
        double Tr = cfg.Ts[r];
        double rho_m, rho_e, v_m, v_e, P_m, P_e, ep_m, ep_e, h_m, h_e;
        double cf_m, cf_e, al_m, al_e, ka_m, ka_e, gbeq_m, gbeq_e;
        mean_se(blk_rho[r], rho_m, rho_e);
        mean_se(blk_v[r], v_m, v_e);
        mean_se(blk_P[r], P_m, P_e);
        mean_se(blk_epot[r], ep_m, ep_e);
        mean_se(blk_h[r], h_m, h_e);
        mean_se(blk_cv_fluct[r], cf_m, cf_e);
        mean_se(blk_alpha_fluct[r], al_m, al_e);
        mean_se(blk_kappa_fluct[r], ka_m, ka_e);
        mean_se(blk_GB[r], gbeq_m, gbeq_e);

        // Quench & Hessian analysis on stored snapshots
        std::vector<double> veIS, vPIS, vGBIS, vGBL, vGNA, vGIS, vlnw, vsharm, vGNAqlm, vfqlm;
        int nbins = int(OMEGA_EDGES.size()) - 1;
        std::vector<double> sum_bgna(nbins, 0), sum_bcnt(nbins, 0), sum_blnw(nbins, 0);
        int n_neg_tot = 0;

        std::vector<double> veanh, vsanh, vGfluct, vesc;
        int nq = int(q_snaps[r].size());
        for (int qi = 0; qi < nq; ++qi) {
            State sq = q_snaps[r][qi];
            sq.fire_quench(cfg.m, cfg.ftol, 20000, 0.008);
            HessianResult hr = analyze_hessian(sq, cfg.m);
            n_neg_tot += hr.n_neg;
            if (hr.n_neg > 0) continue; // skip rare unrelaxed saddles
            veIS.push_back(hr.e_IS);
            vPIS.push_back(hr.P_IS);
            vGBIS.push_back(hr.G_born_simple);
            vGBL.push_back(hr.G_born_lagr);
            vGNA.push_back(hr.G_NA);
            vGIS.push_back(hr.G_IS);
            vlnw.push_back(hr.mean_ln_omega);
            vsharm.push_back(compute_s_harm(sq, Tr, hr.mean_ln_omega));
            vGNAqlm.push_back(hr.G_NA_qlm);
            vfqlm.push_back(hr.frac_modes_qlm);
            for (int b = 0; b < nbins; ++b) {
                sum_bgna[b] += hr.bin_gna[b];
                sum_bcnt[b] += hr.bin_cnt[b];
                sum_blnw[b] += hr.bin_lnw[b];
            }
            if (int(veanh.size()) < cfg.n_basin_warm) {
                BasinWarmResult bw = measure_basin_anharmonic(sq, cfg.m, Tr, cfg.dt, 5, 600, 2000, rng);
                veanh.push_back(bw.e_anh_T);
                vsanh.push_back(bw.s_anh_T);
                vGfluct.push_back(bw.G_fluct_T);
                vesc.push_back(bw.escape_frac);
            }
        }
        int nvalid = int(veIS.size());
        for (int b = 0; b < nbins; ++b) {
            double denom = double(std::max(1, nvalid));
            sfs << Tr << "," << OMEGA_EDGES[b] << "," << OMEGA_EDGES[b + 1] << ","
                << sum_bgna[b] / denom << "," << sum_bcnt[b] / denom << "," << sum_blnw[b] / denom << "\n";
        }

        // NVE dynamics for G_pl(T) (both G_SF and direct C_sigma cross-check) and tau_alpha(T)
        std::vector<double> vGpl, vGpl_acf, vG0, vtau;
        double max_dE = 0.0;
        for (size_t ni = 0; ni < nve_snaps[r].size(); ++ni) {
            State sn = nve_snaps[r][ni];
            DynResult dr = measure_dynamics_nve(sn, cfg.m, Tr, cfg.dt, cfg.nve_steps, 5, rng);
            vGpl.push_back(dr.G_pl);
            vGpl_acf.push_back(dr.G_pl_acf);
            vG0.push_back(dr.G0_tot);
            if (dr.tau_alpha > 0) vtau.push_back(dr.tau_alpha);
            if (dr.dE_rel > max_dE) max_dE = dr.dE_rel;
        }

        double eIS_m, eIS_e, PIS_m, PIS_e, GBIS_m, GBIS_e, GBL_m, GBL_e, GNA_m, GNA_e, GIS_m, GIS_e;
        double lnw_m, lnw_e, sh_m, sh_e, eanh_m, eanh_e, sanh_m, sanh_e, Gfl_m, Gfl_e, esc_m, esc_e;
        double Gpl_m, Gpl_e, Gpla_m, Gpla_e, G0_m, G0_e, tau_m, tau_e, gnaq_m, gnaq_e, fq_m, fq_e;
        mean_se(veIS, eIS_m, eIS_e);
        mean_se(vPIS, PIS_m, PIS_e);
        mean_se(vGBIS, GBIS_m, GBIS_e);
        mean_se(vGBL, GBL_m, GBL_e);
        mean_se(vGNA, GNA_m, GNA_e);
        mean_se(vGIS, GIS_m, GIS_e);
        mean_se(vlnw, lnw_m, lnw_e);
        mean_se(vsharm, sh_m, sh_e);
        mean_se(veanh, eanh_m, eanh_e);
        mean_se(vsanh, sanh_m, sanh_e);
        mean_se(vGfluct, Gfl_m, Gfl_e);
        mean_se(vesc, esc_m, esc_e);
        mean_se(vGpl, Gpl_m, Gpl_e);
        mean_se(vGpl_acf, Gpla_m, Gpla_e);
        mean_se(vG0, G0_m, G0_e);
        mean_se(vtau, tau_m, tau_e);
        mean_se(vGNAqlm, gnaq_m, gnaq_e);
        mean_se(vfqlm, fq_m, fq_e);

        // Compute s_id at exact equilibrium mean rho_m
        State sdummy = reps[r];
        sdummy.rho = rho_m; sdummy.V = double(cfg.N) / rho_m;
        double s_id = compute_s_id(sdummy, cfg.m, Tr);
        double sw_rate = (r + 1 < M && swap_try[r] > 0) ? double(swap_acc[r]) / swap_try[r] : 0.0;

        ofs << Tr << "," << rho_m << "," << rho_e << "," << v_m << "," << v_e << ","
            << P_m << "," << P_e << "," << ep_m << "," << ep_e << "," << h_m << "," << h_e << ","
            << cf_m << "," << cf_e << "," << al_m << "," << al_e << "," << ka_m << "," << ka_e << ","
            << gbeq_m << "," << gbeq_e << "," << eIS_m << "," << eIS_e << "," << PIS_m << "," << PIS_e << ","
            << GBIS_m << "," << GBIS_e << "," << GBL_m << "," << GNA_m << "," << GNA_e << "," << GIS_m << "," << GIS_e << ","
            << lnw_m << "," << lnw_e << "," << sh_m << "," << sh_e << "," << s_id << ","
            << eanh_m << "," << eanh_e << "," << sanh_m << "," << sanh_e << "," << Gfl_m << "," << Gfl_e << "," << esc_m << ","
            << Gpl_m << "," << Gpl_e << "," << Gpla_m << "," << Gpla_e << "," << G0_m << "," << tau_m << "," << max_dE << ","
            << gnaq_m << "," << fq_m << "," << n_neg_tot << "," << sw_rate << "\n";
        ofs.flush();
        sfs.flush();
    }
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: glass_engine <unit_test|ti_isotherm|pt_nvt|pt_npt> [options]\n";
        return 1;
    }
    std::string mode = argv[1];
    if (mode == "unit_test") {
        run_unit_tests();
        return 0;
    }

    // Parse key=value arguments
    std::string model_name = "KA_LJ", out_path = "out";
    int N = 256, n_pts = 20, n_equil = 4000, n_prod = 10000;
    int steps_per_sweep = 100, n_quenches = 20, n_basin_warm = 6, nve_steps = 8000, nve_runs = 4;
    double T_ref = 5.0, rho = 1.2, P_target = 0.0, dt = 0.004, rc_override = -1.0, ftol = 1e-11;
    uint64_t seed = 42;
    std::vector<double> Ts;

    for (int i = 2; i < argc; ++i) {
        std::string arg = argv[i];
        auto pos = arg.find('=');
        if (pos == std::string::npos) continue;
        std::string k = arg.substr(0, pos), v = arg.substr(pos + 1);
        if (k == "model") model_name = v;
        else if (k == "out") out_path = v;
        else if (k == "N") N = std::stoi(v);
        else if (k == "n_pts") n_pts = std::stoi(v);
        else if (k == "n_equil") n_equil = std::stoi(v);
        else if (k == "n_prod") n_prod = std::stoi(v);
        else if (k == "sps") steps_per_sweep = std::stoi(v);
        else if (k == "n_quenches") n_quenches = std::stoi(v);
        else if (k == "n_warm") n_basin_warm = std::stoi(v);
        else if (k == "nve_steps") nve_steps = std::stoi(v);
        else if (k == "nve_runs") nve_runs = std::stoi(v);
        else if (k == "T_ref") T_ref = std::stod(v);
        else if (k == "rho") rho = std::stod(v);
        else if (k == "P") P_target = std::stod(v);
        else if (k == "dt") dt = std::stod(v);
        else if (k == "rc") rc_override = std::stod(v);
        else if (k == "ftol") ftol = std::stod(v);
        else if (k == "seed") seed = std::stoull(v);
        else if (k == "Ts") {
            std::stringstream ss(v);
            std::string tok;
            while (std::getline(ss, tok, ',')) Ts.push_back(std::stod(tok));
        }
    }

    Model m;
    m.init(model_name, rc_override);

    if (mode == "ti_isotherm") {
        run_ti_isotherm(m, N, T_ref, rho, n_pts, dt, n_equil, n_prod, seed, out_path);
    } else if (mode == "pt_nvt" || mode == "pt_npt") {
        PTConfig cfg;
        cfg.m = m;
        cfg.N = N;
        cfg.is_npt = (mode == "pt_npt");
        cfg.rho_init = rho;
        cfg.P_target = P_target;
        cfg.Ts = Ts;
        std::sort(cfg.Ts.begin(), cfg.Ts.end());
        cfg.dt = dt;
        cfg.n_equil_sweeps = n_equil;
        cfg.n_prod_sweeps = n_prod;
        cfg.steps_per_sweep = steps_per_sweep;
        cfg.n_quenches = n_quenches;
        cfg.n_basin_warm = n_basin_warm;
        cfg.nve_steps = nve_steps;
        cfg.nve_runs = nve_runs;
        cfg.ftol = ftol;
        cfg.seed = seed;
        cfg.out_prefix = out_path;
        run_pt(cfg);
    } else {
        std::cerr << "Unknown mode: " << mode << "\n";
        return 1;
    }
    return 0;
}
