// PC-002786: Self-consistent collisionless N-body solver (C++/OpenMP)
// Modes:
//   --mode sph    : Mean-field spherical shell (or exact sorted shells) + smooth
//                   multi-burst central Hernquist baryonic potential (outflows,
//                   10 Gyr isolation, softening & Power-radius convergence).
//   --mode merge  : Live 3D host halo (shrinking-sphere recentered spherical mean-field
//                   + exact frame-inertial recoil) bombarded by moving, tidally-stripped
//                   NFW subhaloes with Chandrasekhar dynamical friction.
//   --mode scf3d  : Full 3D Hernquist-Ostriker (1992) multipole SCF (n_max, l_max<=4)
//                   cross-check allowing live non-spherical tidal deformation during mergers.
//
// Units: kpc, Msun, Gyr  (G = 4.498502151575286e-6 kpc^3 Msun^-1 Gyr^-2;
//                         1 kpc/Gyr = 0.977813106 km/s)
// Compile: g++ -O3 -fopenmp -std=c++17 scf_nbody.cpp -o scf_nbody

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#include <omp.h>

static constexpr double G_GRAV = 4.498502151575286e-6; // kpc^3 Msun^-1 Gyr^-2
static constexpr double PI = 3.14159265358979323846;
static constexpr double H_VAL = 0.674;
static constexpr double OMEGA_M = 0.315;
static constexpr double OMEGA_L = 0.685;
static constexpr double RHO_CRIT_0 = 277.536627 * H_VAL * H_VAL; // Msun/kpc^3

struct Params {
    std::string mode = "sph";
    double M200 = 1.0e8;
    double c200 = 20.0;
    double z_form = 0.0;
    int N = 100000;
    double t_end = 10.0;      // Gyr
    double dt = 0.002;        // Gyr (2 Myr)
    double eps_soft = 0.015;  // kpc (15 pc)
    int n_bins = 400;         // radial mean-field grid
    int exact_shells = 0;     // 1 = sorted exact cumulative shells (2-body noise test)
    int scf_nmax = 16;
    int scf_lmax = 4;
    uint64_t seed = 42;
    std::string burst_file = "";
    std::string merger_file = "";
    std::string out_file = "";
};

struct BurstEvent {
    double t0, t1, t2, t3; // slow inflow M_lo->M_hi [t0,t1], hold M_hi [t1,t2], blowout M_hi->M_lo [t2,t3]
    double M_gas_hi, M_gas_lo, a_gas;
};

struct StarGrowth {
    double t_start, t_end, M_star_final, a_star;
};

struct MergerEvent {
    double M_sub, c_sub, z_sub, t_inject;
    double x, y, z, vx, vy, vz;
    double r_s, R_200, F_c, rho_s;
    double r_tid_min;
    double M_cur;
    bool active = false;
    bool done = false;
};

static inline double nfw_F(double x) {
    return std::log(1.0 + x) - x / (1.0 + x);
}

static inline double r200_kpc(double M200, double z) {
    double rc = RHO_CRIT_0 * (OMEGA_M * std::pow(1.0 + z, 3.0) + OMEGA_L);
    return std::cbrt(3.0 * M200 / (4.0 * PI * 200.0 * rc));
}

// Smooth Kazantzidis+2004 exponentially-truncated NFW profile (guarantees f(E) > 0)
struct TruncNFW {
    double M200, c, z, R200, rs, rho_s, r_dec, alpha_k, M_tot;
    // Grids for Eddington inversion
    int n_r = 1600;
    std::vector<double> r_g, rho_g, M_g, Psi_g;
    int n_E = 400;
    std::vector<double> E_g, f_g, logf_g;

    TruncNFW(double M2, double c2, double zf) : M200(M2), c(c2), z(zf) {
        R200 = r200_kpc(M200, z);
        rs = R200 / c;
        rho_s = M200 / (4.0 * PI * rs * rs * rs * nfw_F(c));
        r_dec = 0.2 * R200;
        // Match log-derivative at R200: -(1 + 3c)/(1+c) = alpha_k - R200/r_dec
        alpha_k = R200 / r_dec - (1.0 + 3.0 * c) / (1.0 + c);
        build_tables();
    }

    double rho(double r) const {
        if (r <= R200) {
            double x = r / rs;
            return rho_s / (x * (1.0 + x) * (1.0 + x));
        }
        double rho_R = rho_s / (c * (1.0 + c) * (1.0 + c));
        return rho_R * std::pow(r / R200, alpha_k) * std::exp(-(r - R200) / r_dec);
    }

    void build_tables() {
        double r_min = 1.0e-5 * R200;
        double r_max = 6.0 * R200;
        r_g.resize(n_r); rho_g.resize(n_r); M_g.resize(n_r); Psi_g.resize(n_r);
        double dlnr = std::log(r_max / r_min) / (n_r - 1);
        for (int i = 0; i < n_r; ++i) {
            r_g[i] = r_min * std::exp(i * dlnr);
            rho_g[i] = rho(r_g[i]);
        }
        // Enclosed mass M(<r) by trapezoid in ln r
        M_g[0] = 2.0 * PI * r_g[0] * r_g[0] * r_g[0] * rho_g[0]; // rho ~ 1/r => M ~ 2pi rho_s rs r^2
        for (int i = 1; i < n_r; ++i) {
            double dr = r_g[i] - r_g[i - 1];
            double f0 = 4.0 * PI * r_g[i - 1] * r_g[i - 1] * rho_g[i - 1];
            double f1 = 4.0 * PI * r_g[i] * r_g[i] * rho_g[i];
            M_g[i] = M_g[i - 1] + 0.5 * (f0 + f1) * dr;
        }
        M_tot = M_g.back();
        // Relative potential Psi(r) = int_r^inf G M(r')/r'^2 dr' + GM_tot/r_max
        Psi_g[n_r - 1] = G_GRAV * M_tot / r_max;
        for (int i = n_r - 2; i >= 0; --i) {
            double dr = r_g[i + 1] - r_g[i];
            double g0 = G_GRAV * M_g[i] / (r_g[i] * r_g[i]);
            double g1 = G_GRAV * M_g[i + 1] / (r_g[i + 1] * r_g[i + 1]);
            Psi_g[i] = Psi_g[i + 1] + 0.5 * (g0 + g1) * dr;
        }
        // First and second derivatives of rho w.r.t. Psi (decreasing Psi with i)
        std::vector<double> drho_dPsi(n_r), d2rho_dPsi2(n_r);
        for (int i = 1; i < n_r - 1; ++i) {
            drho_dPsi[i] = (rho_g[i + 1] - rho_g[i - 1]) / (Psi_g[i + 1] - Psi_g[i - 1]);
        }
        drho_dPsi[0] = (rho_g[1] - rho_g[0]) / (Psi_g[1] - Psi_g[0]);
        drho_dPsi[n_r - 1] = 0.0;
        for (int i = 1; i < n_r - 1; ++i) {
            d2rho_dPsi2[i] = (drho_dPsi[i + 1] - drho_dPsi[i - 1]) / (Psi_g[i + 1] - Psi_g[i - 1]);
        }
        d2rho_dPsi2[0] = d2rho_dPsi2[1];
        d2rho_dPsi2[n_r - 1] = 0.0;

        // Build Psi-ascending arrays for interpolation
        std::vector<double> Pa(n_r), d2a(n_r);
        for (int i = 0; i < n_r; ++i) {
            Pa[i] = Psi_g[n_r - 1 - i];
            d2a[i] = d2rho_dPsi2[n_r - 1 - i];
        }
        auto interp_d2 = [&](double P) {
            if (P <= Pa.front() || P >= Pa.back()) return 0.0;
            auto it = std::lower_bound(Pa.begin(), Pa.end(), P);
            int idx = int(it - Pa.begin());
            double t = (P - Pa[idx - 1]) / (Pa[idx] - Pa[idx - 1]);
            return d2a[idx - 1] + t * (d2a[idx] - d2a[idx - 1]);
        };

        // Eddington integral: f(E) = (1/(sqrt(8)*pi^2)) * int_0^E d2rho/dPsi2 / sqrt(E-Psi) dPsi
        // Substitute Psi = E * sin^2(theta) => dPsi/sqrt(E-Psi) = 2 * sqrt(E) * sin(theta) dtheta!
        double Psi_min = Psi_g.back();
        double Psi_max = Psi_g.front();
        E_g.resize(n_E); f_g.resize(n_E); logf_g.resize(n_E);
        double log_emin = std::log(Psi_min * 1.001);
        double log_emax = std::log(Psi_max * 0.999);
        const int n_th = 160;
        const double dth = (0.5 * PI) / n_th;
        for (int ie = 0; ie < n_E; ++ie) {
            double E = std::exp(log_emin + (log_emax - log_emin) * ie / (n_E - 1));
            E_g[ie] = E;
            double sum = 0.0;
            for (int k = 0; k < n_th; ++k) {
                double th = (k + 0.5) * dth;
                double s = std::sin(th);
                double P = E * s * s;
                sum += 2.0 * std::sqrt(E) * s * interp_d2(P) * dth;
            }
            double fv = sum / (std::sqrt(8.0) * PI * PI);
            f_g[ie] = std::max(fv, 0.0);
            logf_g[ie] = (fv > 1e-40) ? std::log(fv) : -92.0;
        }
    }

    double psi_at(double r) const {
        if (r <= r_g.front()) return Psi_g.front();
        if (r >= r_g.back()) return G_GRAV * M_tot / r;
        auto it = std::lower_bound(r_g.begin(), r_g.end(), r);
        int idx = int(it - r_g.begin());
        double t = std::log(r / r_g[idx - 1]) / std::log(r_g[idx] / r_g[idx - 1]);
        return Psi_g[idx - 1] + t * (Psi_g[idx] - Psi_g[idx - 1]);
    }

    double f_at(double E) const {
        if (E <= E_g.front() || E >= E_g.back()) return 0.0;
        double lE = std::log(E);
        double le0 = std::log(E_g.front()), le1 = std::log(E_g.back());
        double u = (lE - le0) / (le1 - le0) * (n_E - 1);
        int idx = std::min(std::max(int(u), 0), n_E - 2);
        double t = u - idx;
        return f_g[idx] + t * (f_g[idx + 1] - f_g[idx]);
    }

    double sample_r(double u_cdf) const {
        double target = u_cdf * M_tot;
        auto it = std::lower_bound(M_g.begin(), M_g.end(), target);
        if (it == M_g.begin()) return r_g.front();
        if (it == M_g.end()) return r_g.back();
        int idx = int(it - M_g.begin());
        double t = (target - M_g[idx - 1]) / std::max(M_g[idx] - M_g[idx - 1], 1e-30);
        return r_g[idx - 1] + t * (r_g[idx] - r_g[idx - 1]);
    }
};

// Smooth cosine ramp in [0, 1]
static inline double cos_ramp(double s) {
    if (s <= 0.0) return 0.0;
    if (s >= 1.0) return 1.0;
    return 0.5 * (1.0 - std::cos(PI * s));
}

// Compute baryonic central mass M_bar(r, t) and scale a_bar (sum of Hernquist components)
// Each burst B covers one non-overlapping cycle [t0, t3]:
//   [t0, t1]: slow cosine inflow  M_lo -> M_hi  (adiabatic gas assembly, zero turn-on shock)
//   [t1, t2]: dense peak phase    M_hi
//   [t2, t3]: SN-driven blowout   M_hi -> M_lo  (impulsive on timescale tau = t3 - t2)
//   outside [t0, t3]: 0 (no double counting across N_burst cycles!)
static inline double bar_accel_r(double r, double t, double eps,
                                 const std::vector<BurstEvent>& bursts,
                                 const std::vector<StarGrowth>& stars) {
    double ar = 0.0;
    for (const auto& b : bursts) {
        if (t < b.t0 || t >= b.t3) continue;
        double mg = 0.0;
        if (t < b.t1) {
            double s = (t - b.t0) / std::max(b.t1 - b.t0, 1e-9);
            mg = b.M_gas_lo + (b.M_gas_hi - b.M_gas_lo) * cos_ramp(s);
        } else if (t < b.t2) {
            mg = b.M_gas_hi;
        } else {
            double s = (t - b.t2) / std::max(b.t3 - b.t2, 1e-9);
            mg = b.M_gas_hi + (b.M_gas_lo - b.M_gas_hi) * cos_ramp(s);
        }
        if (mg > 0.0) {
            double rs = std::sqrt(r * r + eps * eps);
            double den = rs + b.a_gas;
            ar -= G_GRAV * mg / (den * den);
        }
    }
    for (const auto& st : stars) {
        double ms = 0.0;
        if (t >= st.t_end) ms = st.M_star_final;
        else if (t > st.t_start) ms = st.M_star_final * (t - st.t_start) / std::max(st.t_end - st.t_start, 1e-9);
        if (ms > 0.0) {
            double rs = std::sqrt(r * r + eps * eps);
            double den = rs + st.a_star;
            ar -= G_GRAV * ms / (den * den);
        }
    }
    return ar;
}

// Radial log-grid enclosed mass & density from live particles
struct RadialField {
    int n_bins;
    double r_min, r_max, dlnr, inv_dlnr;
    std::vector<double> r_edge, m_enc, rho_bin, sig1d;

    RadialField(int nb, double rmin, double rmax)
        : n_bins(nb), r_min(rmin), r_max(rmax),
          dlnr(std::log(rmax / rmin) / nb), inv_dlnr(nb / std::log(rmax / rmin)),
          r_edge(nb + 1), m_enc(nb + 1, 0.0), rho_bin(nb, 0.0), sig1d(nb, 0.0) {
        for (int i = 0; i <= nb; ++i) r_edge[i] = rmin * std::exp(i * dlnr);
    }

    void rebuild(const std::vector<double>& x, const std::vector<double>& y, const std::vector<double>& z,
                 const std::vector<double>& vx, const std::vector<double>& vy, const std::vector<double>& vz,
                 double cx, double cy, double cz, double cvx, double cvy, double cvz, double mp) {
        int N = int(x.size());
        std::vector<double> mbin(n_bins, 0.0), v2bin(n_bins, 0.0);
        double m_in = 0.0;
        #pragma omp parallel
        {
            std::vector<double> ml(n_bins, 0.0), vl(n_bins, 0.0);
            double mi_l = 0.0;
            #pragma omp for nowait
            for (int i = 0; i < N; ++i) {
                double dx = x[i] - cx, dy = y[i] - cy, dz = z[i] - cz;
                double r = std::sqrt(dx * dx + dy * dy + dz * dz);
                if (r < r_min) { mi_l += mp; continue; }
                int b = int(std::log(r / r_min) * inv_dlnr);
                if (b >= n_bins) continue;
                ml[b] += mp;
                double dvx = vx[i] - cvx, dvy = vy[i] - cvy, dvz = vz[i] - cvz;
                vl[b] += dvx * dvx + dvy * dvy + dvz * dvz;
            }
            #pragma omp critical
            {
                m_in += mi_l;
                for (int b = 0; b < n_bins; ++b) { mbin[b] += ml[b]; v2bin[b] += vl[b]; }
            }
        }
        m_enc[0] = m_in;
        for (int b = 0; b < n_bins; ++b) {
            m_enc[b + 1] = m_enc[b] + mbin[b];
            double vol = (4.0 * PI / 3.0) * (std::pow(r_edge[b + 1], 3.0) - std::pow(r_edge[b], 3.0));
            rho_bin[b] = mbin[b] / vol;
            double cnt = mbin[b] / mp;
            sig1d[b] = (cnt >= 5.0) ? std::sqrt(v2bin[b] / (3.0 * cnt)) : 0.0;
        }
    }

    inline double M_at(double r) const {
        if (r <= r_min) return m_enc[0] * (r / r_min) * (r / r_min); // cusp ~ r^2
        if (r >= r_max) return m_enc[n_bins];
        double u = std::log(r / r_min) * inv_dlnr;
        int b = std::min(std::max(int(u), 0), n_bins - 1);
        double t = u - b;
        // Linear interpolation in enclosed mass inside bin b
        return m_enc[b] + t * (m_enc[b + 1] - m_enc[b]);
    }

    inline void rho_sig_at(double r, double& rho_o, double& sig_o) const {
        if (r < r_min || r >= r_max) { rho_o = 0.0; sig_o = 1e-3; return; }
        int b = std::min(std::max(int(std::log(r / r_min) * inv_dlnr), 0), n_bins - 1);
        rho_o = rho_bin[b];
        sig_o = std::max(sig1d[b], 1e-3);
    }
};

// High-accuracy all-particle shrinking-sphere center (used ONLY for post-run measurement!)
static void find_center_final(const std::vector<double>& x, const std::vector<double>& y, const std::vector<double>& z,
                              double R_start, double R_min, double& cx, double& cy, double& cz) {
    int N = int(x.size());
    double rad = R_start;
    while (rad > R_min) {
        double sx = 0, sy = 0, sz = 0;
        int cnt = 0;
        double r2 = rad * rad;
        #pragma omp parallel for reduction(+:sx,sy,sz,cnt)
        for (int i = 0; i < N; ++i) {
            double dx = x[i] - cx, dy = y[i] - cy, dz = z[i] - cz;
            if (dx * dx + dy * dy + dz * dz <= r2) {
                sx += x[i]; sy += y[i]; sz += z[i]; ++cnt;
            }
        }
        if (cnt < 300) break;
        cx = sx / cnt; cy = sy / cnt; cz = sz / cnt;
        rad *= 0.72;
    }
}

// ---------------------------------------------------------------------------
// 3D Hernquist-Ostriker (1992) Multipole SCF Solver (n_max, l_max <= 4)
// ---------------------------------------------------------------------------
struct SCFSolver {
    int nmax, lmax;
    double a_scf, mp;
    // Coefficients S_{nlm}, T_{nlm} stored flat: [n][l][m]
    std::vector<double> S, T;
    std::vector<double> I_nl; // normalization factors
    std::vector<double> fact; // factorials

    SCFSolver(int nm, int lm, double a, double mpart) : nmax(nm), lmax(lm), a_scf(a), mp(mpart) {
        int sz = (nmax + 1) * (lmax + 1) * (lmax + 1);
        S.assign(sz, 0.0); T.assign(sz, 0.0);
        fact.resize(2 * lmax + 3, 1.0);
        for (int i = 2; i <= 2 * lmax + 2; ++i) fact[i] = fact[i - 1] * i;
        I_nl.assign((nmax + 1) * (lmax + 1), 0.0);
        for (int l = 0; l <= lmax; ++l) {
            for (int n = 0; n <= nmax; ++n) {
                double Knl = 0.5 * n * (n + 4.0 * l + 3.0) + (l + 1.0) * (2.0 * l + 1.0);
                double g1 = std::tgamma(n + 4.0 * l + 3.0);
                double fn = 1.0; for (int k = 2; k <= n; ++k) fn *= k;
                double Anl = std::pow(2.0, 8.0 * l + 6.0) / (4.0 * PI * Knl) *
                    (fn * (n + 2.0 * l + 1.5) * std::pow(std::tgamma(2.0 * l + 1.5), 2.0)) / g1;
                I_nl[n * (lmax + 1) + l] = 4.0 * PI * Anl;
            }
        }
    }

    inline int idx(int n, int l, int m) const { return (n * (lmax + 1) + l) * (lmax + 1) + m; }

    // Associated Legendre P_l^m(x) and dP_l^m/dx for l <= 4, 0 <= m <= l (Condon-Shortley omitted, cancels!)
    void assoc_leg(double ct, double st, double P[5][5], double dP[5][5]) const {
        for (int l = 0; l <= lmax; ++l) for (int m = 0; m <= l; ++m) { P[l][m] = 0.0; dP[l][m] = 0.0; }
        P[0][0] = 1.0;
        if (lmax >= 1) { P[1][0] = ct; P[1][1] = st; }
        for (int l = 2; l <= lmax; ++l) {
            P[l][l] = (2 * l - 1) * st * P[l - 1][l - 1];
            P[l][l - 1] = (2 * l - 1) * ct * P[l - 1][l - 1];
            for (int m = 0; m <= l - 2; ++m) {
                P[l][m] = ((2 * l - 1) * ct * P[l - 1][m] - (l + m - 1) * P[l - 2][m]) / (l - m);
            }
        }
        // dP_l^m / d(theta) (safe even at st=0 using identities!)
        double s_safe = (st > 1e-12) ? st : 1e-12;
        for (int l = 1; l <= lmax; ++l) {
            for (int m = 0; m <= l; ++m) {
                // dP/dtheta = m*(ct/st)*P[l][m] - P[l][m+1] (with Condon-Shortley off => +P[l][m+1]!)
                double p_next = (m + 1 <= l) ? P[l][m + 1] : 0.0;
                dP[l][m] = (m > 0 ? m * ct / s_safe * P[l][m] : 0.0) + p_next;
                // Wait: verify l=1, m=0: P=cos -> dP/dth = -sin! With +P[1][1]=+sin, WRONG sign!
                // Correct without Condon-Shortley: dP_l^m/dtheta = m*(ct/st)*P[l][m] - P[l][m+1]!
                dP[l][m] = (m > 0 ? m * ct / s_safe * P[l][m] : 0.0) - p_next;
            }
        }
    }

    // Ultraspherical (Gegenbauer) polynomials C_n^(2l+3/2)(xi) and derivative dC/dxi (stack buffer, zero heap alloc!)
    inline void gegenbauer(double xi, int l, double C[32], double dC[32]) const {
        double alpha = 2.0 * l + 1.5;
        C[0] = 1.0; dC[0] = 0.0;
        if (nmax >= 1) { C[1] = 2.0 * alpha * xi; dC[1] = 2.0 * alpha; }
        for (int n = 2; n <= nmax; ++n) {
            double c1 = 2.0 * (n + alpha - 1.0) / n;
            double c2 = (n + 2.0 * alpha - 2.0) / n;
            C[n] = c1 * xi * C[n - 1] - c2 * C[n - 2];
            dC[n] = c1 * (C[n - 1] + xi * dC[n - 1]) - c2 * dC[n - 2];
        }
    }

    void compute_coeffs(const std::vector<double>& x, const std::vector<double>& y, const std::vector<double>& z,
                        double cx, double cy, double cz) {
        std::fill(S.begin(), S.end(), 0.0);
        std::fill(T.begin(), T.end(), 0.0);
        int N = int(x.size());
        #pragma omp parallel
        {
            std::vector<double> Sl(S.size(), 0.0), Tl(T.size(), 0.0);
            double C[32], dC[32];
            double P[5][5], dP[5][5];
            #pragma omp for nowait
            for (int i = 0; i < N; ++i) {
                double dx = x[i] - cx, dy = y[i] - cy, dz = z[i] - cz;
                double r = std::sqrt(dx * dx + dy * dy + dz * dz);
                if (r < 1e-12) continue;
                double s = r / a_scf;
                double inv_sp1 = 1.0 / (s + 1.0);
                double xi = (s - 1.0) * inv_sp1;
                double ct = dz / r;
                double st = std::sqrt(std::max(1.0 - ct * ct, 0.0));
                double phi = std::atan2(dy, dx);
                assoc_leg(ct, st, P, dP);
                double cosm[5], sinm[5];
                for (int m = 0; m <= lmax; ++m) { cosm[m] = std::cos(m * phi); sinm[m] = std::sin(m * phi); }
                double rad_l = inv_sp1;
                double s_fac = s * inv_sp1 * inv_sp1;
                for (int l = 0; l <= lmax; ++l) {
                    gegenbauer(xi, l, C, dC);
                    for (int n = 0; n <= nmax; ++n) {
                        double phi_nl = rad_l * C[n] * mp;
                        for (int m = 0; m <= l; ++m) {
                            double pf = phi_nl * P[l][m];
                            int k = idx(n, l, m);
                            Sl[k] += pf * cosm[m];
                            Tl[k] += pf * sinm[m];
                        }
                    }
                    rad_l *= s_fac;
                }
            }
            #pragma omp critical
            {
                for (size_t k = 0; k < S.size(); ++k) { S[k] += Sl[k]; T[k] += Tl[k]; }
            }
        }
        // Apply HO92 normalization factor A_nl * (2l+1)/(4pi) * (l-m)!/(l+m)! * (2 - delta_{m0}) / a_scf
        // Note: I_nl stores 4pi * A_nl, so multiply by (2l+1)/(4pi) * ... = (2l+1) * (l-m)!/(l+m)! * (2-delta_{m0}) * Anl / a_scf
        for (int n = 0; n <= nmax; ++n) {
            for (int l = 0; l <= lmax; ++l) {
                double norm_nl = I_nl[n * (lmax + 1) + l] / (4.0 * PI * a_scf); // = Anl / a_scf
                for (int m = 0; m <= l; ++m) {
                    double nlm = (2.0 * l + 1.0) * (fact[l - m] / fact[l + m]) * (m == 0 ? 1.0 : 2.0);
                    double fac = norm_nl * nlm;
                    int k = idx(n, l, m);
                    S[k] *= fac;
                    T[k] *= fac;
                }
            }
        }
    }

    inline void accel_at(double dx, double dy, double dz, double& ax, double& ay, double& az) const {
        double r = std::sqrt(dx * dx + dy * dy + dz * dz);
        if (r < 1e-8) { ax = ay = az = 0.0; return; }
        double s = r / a_scf;
        double inv_sp1 = 1.0 / (s + 1.0);
        double xi = (s - 1.0) * inv_sp1;
        double dxi_dr = 2.0 * inv_sp1 * inv_sp1 / a_scf;
        double ct = dz / r;
        double st = std::sqrt(std::max(1.0 - ct * ct, 0.0));
        double rho_xy = std::sqrt(dx * dx + dy * dy);
        double cp = (rho_xy > 1e-12) ? dx / rho_xy : 1.0;
        double sp = (rho_xy > 1e-12) ? dy / rho_xy : 0.0;
        double phi = std::atan2(dy, dx);
        double cosm[5], sinm[5];
        for (int m = 0; m <= lmax; ++m) { cosm[m] = std::cos(m * phi); sinm[m] = std::sin(m * phi); }

        double P[5][5], dP[5][5];
        assoc_leg(ct, st, P, dP);
        double C[32], dC[32];
        double ar = 0.0, ath = 0.0, aph = 0.0;
        double rad_l = inv_sp1;
        double s_fac = s * inv_sp1 * inv_sp1;
        double sm1 = 0.0, sl = 1.0;
        for (int l = 0; l <= lmax; ++l) {
            gegenbauer(xi, l, C, dC);
            // d(rad_l)/dr = (1/a_scf) * [ l*s^(l-1)/(1+s)^(2l+1) - (2l+1)*s^l/(1+s)^(2l+2) ]
            double drad_dr = (rad_l * ((l > 0 ? l / std::max(s, 1e-12) : 0.0) - (2 * l + 1) * inv_sp1)) / a_scf;
            for (int m = 0; m <= l; ++m) {
                double sum_v = 0.0, sum_dv = 0.0;
                for (int n = 0; n <= nmax; ++n) {
                    int k = idx(n, l, m);
                    double c_ang = S[k] * cosm[m] + T[k] * sinm[m];
                    sum_v += c_ang * C[n];
                    sum_dv += c_ang * dC[n];
                }
                double rad_sum = rad_l * sum_v;
                double drad_sum = drad_dr * sum_v + rad_l * dxi_dr * sum_dv;
                ar += drad_sum * P[l][m];
                ath += rad_sum * dP[l][m];
                if (m > 0 && st > 1e-10) {
                    double dsum_dphi = 0.0;
                    for (int n = 0; n <= nmax; ++n) {
                        int k = idx(n, l, m);
                        dsum_dphi += m * (-S[k] * sinm[m] + T[k] * cosm[m]) * C[n];
                    }
                    aph += (rad_l * dsum_dphi * P[l][m]) / st;
                }
            }
            rad_l *= s_fac;
            (void)sm1; (void)sl;
        }
        ar *= G_GRAV;
        ath *= G_GRAV / r;
        aph *= G_GRAV / r;
        // Spherical -> Cartesian unit vectors
        ax = ar * st * cp + ath * ct * cp - aph * sp;
        ay = ar * st * sp + ath * ct * sp + aph * cp;
        az = ar * ct - ath * st;
    }
};

// Subhalo acceleration & Chandrasekhar DF
static inline void subhalo_accel_on_point(const MergerEvent& sub, double px, double py, double pz,
                                          double eps, double& ax, double& ay, double& az) {
    if (!sub.active || sub.M_cur <= 0.0) { ax = ay = az = 0.0; return; }
    double rx = px - sub.x, ry = py - sub.y, rz = pz - sub.z;
    double r = std::sqrt(rx * rx + ry * ry + rz * rz + eps * eps);
    double r_eff = std::min(r, std::max(sub.r_tid_min, 1e-4));
    double M_enc = std::min(sub.M_cur, 4.0 * PI * std::pow(sub.r_s, 3.0) * sub.rho_s * nfw_F(r_eff / sub.r_s));
    double fac = -G_GRAV * M_enc / (r * r * r);
    ax = fac * rx; ay = fac * ry; az = fac * rz;
}

static void write_profile(const std::string& path, const Params& p, const TruncNFW& ic,
                          const std::vector<double>& x, const std::vector<double>& y, const std::vector<double>& z,
                          double cx, double cy, double cz, double mp, double E0, double Ef, double dE_rel, double elapsed_s,
                          double bound_frac) {
    const int nb = 32;
    double rmin = 0.002 * ic.R200; // ~9 pc at 1e7, ~20 pc at 1e8, ~42 pc at 1e9, ~200 pc at 1e11
    double rmax = 1.5 * ic.R200;
    double dlnr = std::log(rmax / rmin) / nb;
    std::vector<double> cnt(nb, 0.0), r_mean(nb, 0.0);
    int N = int(x.size());
    for (int i = 0; i < N; ++i) {
        double dx = x[i] - cx, dy = y[i] - cy, dz = z[i] - cz;
        double r = std::sqrt(dx * dx + dy * dy + dz * dz);
        if (r < rmin || r >= rmax) continue;
        int b = int(std::log(r / rmin) * (nb / std::log(rmax / rmin)));
        if (b >= 0 && b < nb) { cnt[b] += 1.0; r_mean[b] += r; }
    }
    std::vector<double> rc(nb), rho(nb), rho_err(nb);
    for (int b = 0; b < nb; ++b) {
        double r0 = rmin * std::exp(b * dlnr), r1 = rmin * std::exp((b + 1) * dlnr);
        double vol = (4.0 * PI / 3.0) * (r1 * r1 * r1 - r0 * r0 * r0);
        rc[b] = (cnt[b] > 0) ? (r_mean[b] / cnt[b]) : std::sqrt(r0 * r1);
        rho[b] = cnt[b] * mp / vol;
        rho_err[b] = std::sqrt(std::max(cnt[b], 1.0)) * mp / vol;
    }
    std::ofstream os(path);
    os << std::setprecision(8);
    os << "# mode=" << p.mode << " M200=" << p.M200 << " c200=" << p.c200 << " z=" << p.z_form
       << " R200=" << ic.R200 << " rs=" << ic.rs << " M_tot=" << ic.M_tot
       << " N=" << p.N << " dt=" << p.dt << " t_end=" << p.t_end << " eps=" << p.eps_soft
       << " cx=" << cx << " cy=" << cy << " cz=" << cz
       << " E0=" << E0 << " Ef=" << Ef
       << " dE_rel=" << dE_rel << " bound_frac=" << bound_frac << " wall_s=" << elapsed_s << "\n";
    os << "# r_kpc rho_Msun_kpc3 rho_err count\n";
    for (int b = 0; b < nb; ++b) {
        os << rc[b] << " " << rho[b] << " " << rho_err[b] << " " << cnt[b] << "\n";
    }
}

static std::pair<std::vector<BurstEvent>, std::vector<StarGrowth>> load_bursts(const std::string& path) {
    std::vector<BurstEvent> bs;
    std::vector<StarGrowth> ss;
    if (path.empty()) return {bs, ss};
    std::ifstream is(path);
    std::string tag;
    while (is >> tag) {
        if (tag == "#") { std::string rest; std::getline(is, rest); continue; }
        if (tag == "B") {
            BurstEvent b;
            is >> b.t0 >> b.t1 >> b.t2 >> b.t3 >> b.M_gas_hi >> b.M_gas_lo >> b.a_gas;
            bs.push_back(b);
        } else if (tag == "S") {
            StarGrowth s;
            is >> s.t_start >> s.t_end >> s.M_star_final >> s.a_star;
            ss.push_back(s);
        }
    }
    return {bs, ss};
}

static std::vector<MergerEvent> load_mergers(const std::string& path) {
    std::vector<MergerEvent> ms;
    if (path.empty()) return ms;
    std::ifstream is(path);
    std::string tag;
    while (is >> tag) {
        if (tag == "#") { std::string rest; std::getline(is, rest); continue; }
        if (tag == "M") {
            MergerEvent m;
            is >> m.M_sub >> m.c_sub >> m.z_sub >> m.t_inject >> m.x >> m.y >> m.z >> m.vx >> m.vy >> m.vz;
            m.R_200 = r200_kpc(m.M_sub, m.z_sub);
            m.r_s = m.R_200 / m.c_sub;
            m.F_c = nfw_F(m.c_sub);
            m.rho_s = m.M_sub / (4.0 * PI * std::pow(m.r_s, 3.0) * m.F_c);
            m.r_tid_min = m.R_200;
            m.M_cur = m.M_sub;
            ms.push_back(m);
        }
    }
    return ms;
}

int main(int argc, char** argv) {
    Params p;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() { return std::string(argv[++i]); };
        if (a == "--mode") p.mode = next();
        else if (a == "--M200") p.M200 = std::stod(next());
        else if (a == "--c200") p.c200 = std::stod(next());
        else if (a == "--z") p.z_form = std::stod(next());
        else if (a == "--N") p.N = std::stoi(next());
        else if (a == "--t-end") p.t_end = std::stod(next());
        else if (a == "--dt") p.dt = std::stod(next());
        else if (a == "--eps") p.eps_soft = std::stod(next());
        else if (a == "--n-bins") p.n_bins = std::stoi(next());
        else if (a == "--exact-shells") p.exact_shells = std::stoi(next());
        else if (a == "--scf-nmax") p.scf_nmax = std::stoi(next());
        else if (a == "--scf-lmax") p.scf_lmax = std::stoi(next());
        else if (a == "--seed") p.seed = std::stoull(next());
        else if (a == "--burst-file") p.burst_file = next();
        else if (a == "--merger-file") p.merger_file = next();
        else if (a == "--out") p.out_file = next();
    }

    double t_wall0 = omp_get_wtime();
    TruncNFW ic(p.M200, p.c200, p.z_form);
    double mp = ic.M_tot / p.N;

    // Sample exact isotropic Eddington-inversion ICs
    std::vector<double> x(p.N), y(p.N), z(p.N), vx(p.N), vy(p.N), vz(p.N);
    std::mt19937_64 rng(p.seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    for (int i = 0; i < p.N; ++i) {
        double r = ic.sample_r(std::max(U(rng), 1e-12));
        double psi = ic.psi_at(r);
        double vmax = std::sqrt(2.0 * psi);
        // Find max of v^2 * f(psi - 0.5*v^2) on coarse grid (safety factor 1.25)
        double gmax = 0.0;
        for (int k = 1; k < 32; ++k) {
            double vt = vmax * k / 32.0;
            double gv = vt * vt * ic.f_at(psi - 0.5 * vt * vt);
            if (gv > gmax) gmax = gv;
        }
        gmax *= 1.35;
        double v = 0.0;
        for (int tries = 0; tries < 500; ++tries) {
            double vt = U(rng) * vmax;
            double gv = vt * vt * ic.f_at(psi - 0.5 * vt * vt);
            if (U(rng) * gmax <= gv) { v = vt; break; }
        }
        double ct = 2.0 * U(rng) - 1.0, st = std::sqrt(std::max(1.0 - ct * ct, 0.0)), ph = 2.0 * PI * U(rng);
        x[i] = r * st * std::cos(ph); y[i] = r * st * std::sin(ph); z[i] = r * ct;
        ct = 2.0 * U(rng) - 1.0; st = std::sqrt(std::max(1.0 - ct * ct, 0.0)); ph = 2.0 * PI * U(rng);
        vx[i] = v * st * std::cos(ph); vy[i] = v * st * std::sin(ph); vz[i] = v * ct;
    }

    auto [bursts, stars] = load_bursts(p.burst_file);
    auto mergers = load_mergers(p.merger_file);

    double cx = 0.0, cy = 0.0, cz = 0.0, cvx = 0.0, cvy = 0.0, cvz = 0.0;
    RadialField rf(p.n_bins, 2.0e-4 * ic.R200, 6.0 * ic.R200);
    rf.rebuild(x, y, z, vx, vy, vz, cx, cy, cz, cvx, cvy, cvz, mp);

    // Exact initial total energy E0 (for isolated energy-conservation audit)
    auto total_energy = [&]() {
        double K = 0.0, W = 0.0;
        #pragma omp parallel for reduction(+:K,W)
        for (int i = 0; i < p.N; ++i) {
            double dx = x[i] - cx, dy = y[i] - cy, dz = z[i] - cz;
            double r = std::sqrt(dx * dx + dy * dy + dz * dz);
            double dvx = vx[i] - cvx, dvy = vy[i] - cvy, dvz = vz[i] - cvz;
            K += 0.5 * mp * (dvx * dvx + dvy * dvy + dvz * dvz);
            W += -0.5 * mp * G_GRAV * rf.M_at(std::max(r, p.eps_soft)) / std::sqrt(r * r + p.eps_soft * p.eps_soft);
        }
        // More exact W using particle potential Psi(r) = int_r^inf G M / r^2 dr
        std::vector<double> psi_b(rf.n_bins + 1, 0.0);
        psi_b[rf.n_bins] = G_GRAV * rf.m_enc[rf.n_bins] / rf.r_max;
        for (int b = rf.n_bins - 1; b >= 0; --b) {
            double r0 = rf.r_edge[b], r1 = rf.r_edge[b + 1];
            psi_b[b] = psi_b[b + 1] + 0.5 * G_GRAV * (rf.m_enc[b] / (r0 * r0) + rf.m_enc[b + 1] / (r1 * r1)) * (r1 - r0);
        }
        double W2 = 0.0;
        #pragma omp parallel for reduction(+:W2)
        for (int i = 0; i < p.N; ++i) {
            double dx = x[i] - cx, dy = y[i] - cy, dz = z[i] - cz;
            double r = std::sqrt(dx * dx + dy * dy + dz * dz);
            double ps = psi_b[rf.n_bins] * rf.r_max / std::max(r, rf.r_max);
            if (r < rf.r_max) {
                if (r <= rf.r_min) ps = psi_b[0];
                else {
                    double u = std::log(r / rf.r_min) * rf.inv_dlnr;
                    int b = std::min(std::max(int(u), 0), rf.n_bins - 1);
                    ps = psi_b[b] + (u - b) * (psi_b[b + 1] - psi_b[b]);
                }
            }
            W2 += -0.5 * mp * ps;
        }
        return K + W2;
    };
    double E0 = total_energy();

    std::vector<double> ax(p.N), ay(p.N), az(p.N);
    std::unique_ptr<SCFSolver> scf;
    if (p.mode == "scf3d") {
        // Hernquist scale a_scf ~ 1.4 r_s gives excellent match to NFW shape!
        scf = std::make_unique<SCFSolver>(p.scf_nmax, p.scf_lmax, 1.4 * ic.rs, mp);
    }

    auto compute_accels = [&](double t, double acx, double acy, double acz) {
        if (p.mode == "sph" && p.exact_shells) {
            // Exact sorted spherical-shell cumulative mass M(<r_i) = (i+0.5)*m_p
            std::vector<int> ord(p.N);
            std::iota(ord.begin(), ord.end(), 0);
            std::vector<double> rrad(p.N);
            for (int i = 0; i < p.N; ++i) rrad[i] = std::sqrt(x[i] * x[i] + y[i] * y[i] + z[i] * z[i]);
            std::sort(ord.begin(), ord.end(), [&](int a, int b) { return rrad[a] < rrad[b]; });
            #pragma omp parallel for
            for (int k = 0; k < p.N; ++k) {
                int i = ord[k];
                double r = rrad[i];
                double m_in = (k + 0.5) * mp;
                double ar = -G_GRAV * m_in / (r * r + p.eps_soft * p.eps_soft) + bar_accel_r(r, t, p.eps_soft, bursts, stars);
                double invr = 1.0 / std::max(r, 1e-12);
                ax[i] = ar * x[i] * invr; ay[i] = ar * y[i] * invr; az[i] = ar * z[i] * invr;
            }
            return;
        }
        if (p.mode == "scf3d") {
            scf->compute_coeffs(x, y, z, cx, cy, cz);
            #pragma omp parallel for
            for (int i = 0; i < p.N; ++i) {
                double lax, lay, laz;
                scf->accel_at(x[i] - cx, y[i] - cy, z[i] - cz, lax, lay, laz);
                for (const auto& sub : mergers) {
                    double sax, say, saz;
                    subhalo_accel_on_point(sub, x[i], y[i], z[i], p.eps_soft, sax, say, saz);
                    lax += sax; lay += say; laz += saz;
                }
                ax[i] = lax - acx; ay[i] = lay - acy; az[i] = laz - acz;
            }
            return;
        }
        // 'sph' (smooth mean field) or 'merge' (live recentered spherical + moving subhaloes + recoil)
        #pragma omp parallel for
        for (int i = 0; i < p.N; ++i) {
            double dx = x[i] - cx, dy = y[i] - cy, dz = z[i] - cz;
            double r = std::sqrt(dx * dx + dy * dy + dz * dz);
            double invr = 1.0 / std::max(r, 1e-12);
            double ar = -G_GRAV * rf.M_at(r) / (r * r + p.eps_soft * p.eps_soft);
            if (!bursts.empty() || !stars.empty()) ar += bar_accel_r(r, t, p.eps_soft, bursts, stars);
            double lax = ar * dx * invr, lay = ar * dy * invr, laz = ar * dz * invr;
            if (p.mode == "merge") {
                for (const auto& sub : mergers) {
                    double sax, say, saz;
                    subhalo_accel_on_point(sub, x[i], y[i], z[i], p.eps_soft, sax, say, saz);
                    lax += sax; lay += say; laz += saz;
                }
                lax -= acx; lay -= acy; laz -= acz;
            }
            ax[i] = lax; ay[i] = lay; az[i] = laz;
        }
    };

    // Host cusp recoil acceleration from active subhaloes
    auto cusp_recoil = [&]() {
        double acx = 0.0, acy = 0.0, acz = 0.0;
        for (const auto& sub : mergers) {
            double sax, say, saz;
            subhalo_accel_on_point(sub, cx, cy, cz, std::max(0.05 * ic.rs, p.eps_soft), sax, say, saz);
            acx += sax; acy += say; acz += saz;
        }
        return std::tuple<double, double, double>(acx, acy, acz);
    };

    // Advance subhaloes in the co-moving cusp frame (cx=cvx=0): subtract fictitious -a_cusp!
    auto step_subhaloes = [&](double t, double dt, double acx, double acy, double acz) {
        for (auto& sub : mergers) {
            if (!sub.active && !sub.done && t >= sub.t_inject) {
                sub.active = true;
            }
            if (!sub.active) continue;
            double rx = sub.x - cx, ry = sub.y - cy, rz = sub.z - cz;
            double r = std::sqrt(rx * rx + ry * ry + rz * rz);
            double dvx = sub.vx - cvx, dvy = sub.vy - cvy, dvz = sub.vz - cvz;
            double v = std::sqrt(dvx * dvx + dvy * dvy + dvz * dvz);
            double Mh = rf.M_at(r);
            double rh, sg;
            rf.rho_sig_at(r, rh, sg);
            // Host gravity - fictitious acceleration of the cusp frame
            double fac_g = -G_GRAV * Mh / (std::pow(r * r + p.eps_soft * p.eps_soft, 1.5));
            double sax = fac_g * rx - acx, say = fac_g * ry - acy, saz = fac_g * rz - acz;
            // Chandrasekhar dynamical friction
            if (v > 1e-4 && rh > 0.0 && sub.M_cur > 0.0) {
                double X = v / (std::sqrt(2.0) * sg);
                double erf_term = std::erf(X) - (2.0 * X / std::sqrt(PI)) * std::exp(-X * X);
                double lnL = 0.5 * std::log(1.0 + std::pow(r / std::max(sub.r_s, 0.02 * ic.R200), 2.0));
                lnL = std::max(lnL, 0.5);
                double df = -4.0 * PI * G_GRAV * G_GRAV * sub.M_cur * rh * lnL * erf_term / (v * v * v);
                sax += df * dvx; say += df * dvy; saz += df * dvz;
            }
            sub.vx += sax * dt; sub.vy += say * dt; sub.vz += saz * dt;
            sub.x += sub.vx * dt; sub.y += sub.vy * dt; sub.z += sub.vz * dt;
            // Jacobi tidal radius stripping (smooth over orbital fraction)
            double r_new = std::sqrt(std::pow(sub.x - cx, 2) + std::pow(sub.y - cy, 2) + std::pow(sub.z - cz, 2));
            if (r_new > 1e-3 && Mh > 0.0) {
                double rt = r_new * std::cbrt(sub.M_cur / (3.0 * Mh));
                if (rt < sub.r_tid_min) {
                    double m_t = 4.0 * PI * std::pow(sub.r_s, 3.0) * sub.rho_s * nfw_F(std::max(rt, 1e-4) / sub.r_s);
                    double t_dyn = std::sqrt(r_new * r_new * r_new / (G_GRAV * std::max(Mh, 1.0)));
                    double frac = std::min(dt / std::max(0.5 * t_dyn, dt), 1.0);
                    sub.r_tid_min = sub.r_tid_min + frac * (rt - sub.r_tid_min);
                    sub.M_cur = std::min(sub.M_cur, sub.M_cur + frac * (std::min(m_t, sub.M_cur) - sub.M_cur));
                }
            }
            if (sub.M_cur < 1e-4 * sub.M_sub) { sub.active = false; sub.done = true; }
        }
    };

    int n_steps = int(std::round(p.t_end / p.dt));
    double acx0 = 0.0, acy0 = 0.0, acz0 = 0.0;
    if (p.mode == "merge" || p.mode == "scf3d") std::tie(acx0, acy0, acz0) = cusp_recoil();
    compute_accels(0.0, acx0, acy0, acz0);

    for (int step = 0; step < n_steps; ++step) {
        double t = step * p.dt;
        double hdt = 0.5 * p.dt;
        // Kick 1 + Drift
        #pragma omp parallel for
        for (int i = 0; i < p.N; ++i) {
            vx[i] += hdt * ax[i]; vy[i] += hdt * ay[i]; vz[i] += hdt * az[i];
            x[i] += p.dt * vx[i]; y[i] += p.dt * vy[i]; z[i] += p.dt * vz[i];
        }
        if (p.mode == "merge" || p.mode == "scf3d") {
            // Exact co-moving cusp frame (cx=cvx=0): fictitious -a_cusp is applied to both
            // DM particles (in compute_accels) and subhaloes (in step_subhaloes), with NO
            // double-subtraction of cx/cvx and ZERO centering-jitter random walk!
            step_subhaloes(t + hdt, p.dt, acx0, acy0, acz0);
            std::tie(acx0, acy0, acz0) = cusp_recoil();
        }
        if (!p.exact_shells && p.mode != "scf3d") {
            // Update mean-field density every step for sph (fast!) or every 2 steps for merge
            if (p.mode == "sph" || step % 2 == 0) {
                rf.rebuild(x, y, z, vx, vy, vz, cx, cy, cz, cvx, cvy, cvz, mp);
            }
        }
        compute_accels(t + p.dt, acx0, acy0, acz0);
        // Kick 2
        #pragma omp parallel for
        for (int i = 0; i < p.N; ++i) {
            vx[i] += hdt * ax[i]; vy[i] += hdt * ay[i]; vz[i] += hdt * az[i];
        }
    }

    // Final all-particle shrinking-sphere recenter (ONLY when mergers occurred, zero dynamical feedback!)
    if ((p.mode == "merge" || p.mode == "scf3d") && !mergers.empty()) {
        double cx_f = cx, cy_f = cy, cz_f = cz;
        find_center_final(x, y, z, 0.5 * ic.R200, 0.015 * ic.R200, cx_f, cy_f, cz_f);
        cx = cx_f; cy = cy_f; cz = cz_f;
    }
    rf.rebuild(x, y, z, vx, vy, vz, cx, cy, cz, cvx, cvy, cvz, mp);
    double Ef = total_energy();
    double dE_rel = (Ef - E0) / std::max(std::abs(E0), 1e-30);
    // Bound fraction (within 2 R200)
    int n_bound = 0;
    #pragma omp parallel for reduction(+:n_bound)
    for (int i = 0; i < p.N; ++i) {
        double dx = x[i] - cx, dy = y[i] - cy, dz = z[i] - cz;
        double r = std::sqrt(dx * dx + dy * dy + dz * dz);
        if (r < 2.0 * ic.R200) ++n_bound;
    }
    double bound_frac = double(n_bound) / p.N;
    double elapsed_s = omp_get_wtime() - t_wall0;

    if (!p.out_file.empty()) {
        write_profile(p.out_file, p, ic, x, y, z, cx, cy, cz, mp, E0, Ef, dE_rel, elapsed_s, bound_frac);
    }
    std::cout << "DONE mode=" << p.mode << " M200=" << p.M200 << " N=" << p.N
              << " E0=" << E0 << " Ef=" << Ef
              << " dE_rel=" << dE_rel << " bound=" << bound_frac
              << " c_off=" << std::sqrt(cx*cx + cy*cy + cz*cz)
              << " wall_s=" << elapsed_s << "\n";
    return 0;
}
