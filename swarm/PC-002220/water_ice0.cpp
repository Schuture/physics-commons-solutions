// C++17 MD + ring/Ice-I/Q12 observables + staged sampling + shooting.
// The structural labels and Q12 boundaries have limited finite-seed sensitivity.
//
// Units (metal):
//   distance: A, energy: eV, mass: amu (H2O = 18.0153), time: ps
//   temperature: K (kB = 8.617333262e-5 eV/K), pressure: bar (1 eV/A^3 = 1.602176634e6 bar)
//   acc = 9648.533212 * force / mass [A / ps^2]
//
// Potentials:
//   mW    : Molinero & Moore, JPCB 113, 4008 (2009) Stillinger-Weber potential.
//   ML-mW : Chan et al., Nat. Commun. 10, 379 (2019), Table 3, Stillinger-Weber.
//   ML-BOP: Chan et al., Nat. Commun. 10, 379 (2019), PMC6342926 Table 3 Tersoff potential.
//
// Compile: g++ -O3 -std=c++17 -fopenmp water_ice0.cpp -o water_ice0

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <filesystem>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <sstream>
#include <string>
#include <vector>

static constexpr double kB = 8.617333262e-5;          // eV / K
static constexpr double MASS_H2O = 18.0153;           // amu
static constexpr double F_TO_ACC = 9648.533212;       // (eV/A)/amu -> A/ps^2
static constexpr double EVA3_TO_BAR = 1.602176634e6;  // eV/A^3 -> bar
static constexpr double EV_TO_KCAL = 23.06054783;     // eV -> kcal/mol
static constexpr double AMU_A3_TO_G_CM3 = 1.6605390666;
static constexpr double PI = 3.14159265358979323846;

struct MWParams {
    double eps = 6.189 / 23.06054783;
    double sigma = 2.3925;
    double a = 1.8;
    double lambda = 23.15;
    double gamma = 1.2;
    double costh0 = -1.0 / 3.0;
    double A = 7.049556277;
    double B = 0.6022245584;
    double p = 4.0;
    double rcut = 1.8 * 2.3925; // 4.3065 A
};

// ML-mW parameters (Chan et al. 2019, PMC6342926 Table 3; Stillinger-Weber form)
static MWParams make_mlmw_params() {
    MWParams p;
    p.eps = 0.297284;
    p.sigma = 1.884015;
    p.a = 2.124872;
    p.lambda = 24.673877;
    p.gamma = 1.207943;
    p.costh0 = -0.279667;
    p.A = 7.111598;
    p.B = 1.991526;
    p.p = 4.011214;
    p.rcut = p.a * p.sigma; // 4.00329 A
    return p;
}

struct MLBOPParams {
    double A = 1684.301476;
    double B = 473.621419;
    double lam1 = 2.750522;
    double lam2 = 2.199640;
    double R = 3.282761;
    double D = 0.270511;
    double beta = 1e-6;
    double n = 0.770018;
    double c = 77638.534354;
    double d = 16.148387;
    double costh0 = -0.471029;
    double rcut = 3.282761 + 0.270511; // 3.553272 A
};

struct XorShift64 {
    uint64_t s;
    bool has_spare = false;
    double spare = 0.0;
    explicit XorShift64(uint64_t seed) : s(seed ? seed : 88172645463325252ULL) {}
    inline uint64_t next() {
        uint64_t x = s; x ^= x << 13; x ^= x >> 7; x ^= x << 17; s = x; return x;
    }
    inline double uniform() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    inline double normal() {
        if (has_spare) { has_spare = false; return spare; }
        double u1 = std::max(1e-15, uniform()), u2 = uniform();
        double mag = std::sqrt(-2.0 * std::log(u1));
        spare = mag * std::sin(2.0 * PI * u2);
        has_spare = true;
        return mag * std::cos(2.0 * PI * u2);
    }
    // Exact Marsaglia-Tsang Gamma(alpha, 1) for alpha >= 1
    inline double gamma(double alpha) {
        double d = alpha - 1.0 / 3.0;
        double c = 1.0 / std::sqrt(9.0 * d);
        while (true) {
            double x, v;
            do {
                x = normal();
                v = 1.0 + c * x;
            } while (v <= 0.0);
            v = v * v * v;
            double u = std::max(1e-15, uniform());
            if (u < 1.0 - 0.0331 * x * x * x * x) return d * v;
            if (std::log(u) < 0.5 * x * x + d * (1.0 - v + std::log(v))) return d * v;
        }
    }
};

struct SimBox {
    int N = 0;
    double Lx = 30.0, Ly = 30.0, Lz = 30.0;
    std::vector<double> x, y, z, vx, vy, vz, fx, fy, fz;
    double pe = 0.0, vir = 0.0;
    std::string model = "mW";
    MWParams mw;
    MLBOPParams bop;

    // Cell-list & Verlet list buffers
    int nx = 1, ny = 1, nz = 1;
    std::vector<int> head, next_atom;
    std::vector<int> v_off, v_idx;
    bool v_valid = false;
    double v_skin = 0.8, v_rc_built = 0.0, v_disp_cum = 0.0;

    // Generic neighbor-list buffer (used by analysis routines)
    std::vector<int> n_off, n_idx;
    std::vector<double> n_rx, n_ry, n_rz, n_r;

    void resize(int n) {
        N = n;
        x.assign(N, 0); y.assign(N, 0); z.assign(N, 0);
        vx.assign(N, 0); vy.assign(N, 0); vz.assign(N, 0);
        fx.assign(N, 0); fy.assign(N, 0); fz.assign(N, 0);
        next_atom.assign(N, -1);
        n_off.assign(N + 1, 0);
        v_off.assign(N + 1, 0);
        v_valid = false;
    }

    inline bool is_sw() const { return (model == "mW" || model == "ML-mW"); }
    inline const MWParams &swp() const { return (model == "ML-mW") ? mlmw : mw; }
    MWParams mlmw = make_mlmw_params();

    inline double rcut() const { return is_sw() ? swp().rcut : bop.rcut; }

    inline void min_img(double &dx, double &dy, double &dz) const {
        if (dx > 0.5 * Lx) dx -= Lx; else if (dx < -0.5 * Lx) dx += Lx;
        if (dy > 0.5 * Ly) dy -= Ly; else if (dy < -0.5 * Ly) dy += Ly;
        if (dz > 0.5 * Lz) dz -= Lz; else if (dz < -0.5 * Lz) dz += Lz;
    }

    inline void wrap_all() {
        for (int i = 0; i < N; ++i) {
            x[i] -= Lx * std::floor(x[i] / Lx);
            y[i] -= Ly * std::floor(y[i] / Ly);
            z[i] -= Lz * std::floor(z[i] / Lz);
        }
    }

    void build_cell_list(double rc) {
        nx = std::max(1, (int)std::floor(Lx / rc));
        ny = std::max(1, (int)std::floor(Ly / rc));
        nz = std::max(1, (int)std::floor(Lz / rc));
        head.assign(nx * ny * nz, -1);
        double ixL = nx / Lx, iyL = ny / Ly, izL = nz / Lz;
        for (int i = 0; i < N; ++i) {
            int cx = std::min(nx - 1, std::max(0, (int)std::floor(x[i] * ixL)));
            int cy = std::min(ny - 1, std::max(0, (int)std::floor(y[i] * iyL)));
            int cz = std::min(nz - 1, std::max(0, (int)std::floor(z[i] * izL)));
            int cid = (cz * ny + cy) * nx + cx;
            next_atom[i] = head[cid];
            head[cid] = i;
        }
    }

    void build_verlet() {
        double rc = rcut();
        double vrc = rc + v_skin;
        double vrc2 = vrc * vrc;
        build_cell_list(vrc);
        v_idx.clear();
        v_idx.reserve(N * 28);
        v_off[0] = 0;
        bool use_all = (nx < 3 || ny < 3 || nz < 3);
        double ixL = nx / Lx, iyL = ny / Ly, izL = nz / Lz;
        for (int i = 0; i < N; ++i) {
            double xi = x[i], yi = y[i], zi = z[i];
            if (use_all) {
                for (int j = 0; j < N; ++j) {
                    if (j == i) continue;
                    double dx = x[j] - xi, dy = y[j] - yi, dz = z[j] - zi;
                    min_img(dx, dy, dz);
                    if (dx * dx + dy * dy + dz * dz < vrc2) v_idx.push_back(j);
                }
            } else {
                int cx = std::min(nx - 1, std::max(0, (int)std::floor(xi * ixL)));
                int cy = std::min(ny - 1, std::max(0, (int)std::floor(yi * iyL)));
                int cz = std::min(nz - 1, std::max(0, (int)std::floor(zi * izL)));
                for (int dzc = -1; dzc <= 1; ++dzc) {
                    int cz2 = (cz + dzc + nz) % nz;
                    for (int dyc = -1; dyc <= 1; ++dyc) {
                        int cy2 = (cy + dyc + ny) % ny;
                        for (int dxc = -1; dxc <= 1; ++dxc) {
                            int cx2 = (cx + dxc + nx) % nx;
                            int j = head[(cz2 * ny + cy2) * nx + cx2];
                            while (j != -1) {
                                if (j != i) {
                                    double dx = x[j] - xi, dy = y[j] - yi, dz = z[j] - zi;
                                    min_img(dx, dy, dz);
                                    if (dx * dx + dy * dy + dz * dz < vrc2) v_idx.push_back(j);
                                }
                                j = next_atom[j];
                            }
                        }
                    }
                }
            }
            v_off[i + 1] = (int)v_idx.size();
        }
        v_valid = true;
        v_rc_built = vrc;
        v_disp_cum = 0.0;
    }

    void build_nlist(double rc) {
        double rc2 = rc * rc;
        build_cell_list(rc);
        n_idx.clear(); n_rx.clear(); n_ry.clear(); n_rz.clear(); n_r.clear();
        n_idx.reserve(N * 20); n_rx.reserve(N * 20); n_ry.reserve(N * 20); n_rz.reserve(N * 20); n_r.reserve(N * 20);
        n_off[0] = 0;
        bool use_all = (nx < 3 || ny < 3 || nz < 3);
        double ixL = nx / Lx, iyL = ny / Ly, izL = nz / Lz;
        for (int i = 0; i < N; ++i) {
            double xi = x[i], yi = y[i], zi = z[i];
            if (use_all) {
                for (int j = 0; j < N; ++j) {
                    if (j == i) continue;
                    double dx = x[j] - xi, dy = y[j] - yi, dz = z[j] - zi;
                    min_img(dx, dy, dz);
                    double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 < rc2) {
                        n_idx.push_back(j); n_rx.push_back(dx); n_ry.push_back(dy); n_rz.push_back(dz);
                        n_r.push_back(std::sqrt(r2));
                    }
                }
            } else {
                int cx = std::min(nx - 1, std::max(0, (int)std::floor(xi * ixL)));
                int cy = std::min(ny - 1, std::max(0, (int)std::floor(yi * iyL)));
                int cz = std::min(nz - 1, std::max(0, (int)std::floor(zi * izL)));
                for (int dzc = -1; dzc <= 1; ++dzc) {
                    int cz2 = (cz + dzc + nz) % nz;
                    for (int dyc = -1; dyc <= 1; ++dyc) {
                        int cy2 = (cy + dyc + ny) % ny;
                        for (int dxc = -1; dxc <= 1; ++dxc) {
                            int cx2 = (cx + dxc + nx) % nx;
                            int j = head[(cz2 * ny + cy2) * nx + cx2];
                            while (j != -1) {
                                if (j != i) {
                                    double dx = x[j] - xi, dy = y[j] - yi, dz = z[j] - zi;
                                    min_img(dx, dy, dz);
                                    double r2 = dx * dx + dy * dy + dz * dz;
                                    if (r2 < rc2) {
                                        n_idx.push_back(j); n_rx.push_back(dx); n_ry.push_back(dy); n_rz.push_back(dz);
                                        n_r.push_back(std::sqrt(r2));
                                    }
                                }
                                j = next_atom[j];
                            }
                        }
                    }
                }
            }
            n_off[i + 1] = (int)n_idx.size();
        }
    }

    void compute_forces(bool force_rebuild = false) {
        std::fill(fx.begin(), fx.end(), 0.0);
        std::fill(fy.begin(), fy.end(), 0.0);
        std::fill(fz.begin(), fz.end(), 0.0);
        pe = 0.0; vir = 0.0;
        double rc = rcut();
        double rc2 = rc * rc;
        if (force_rebuild || !v_valid || 2.0 * v_disp_cum >= v_skin) build_verlet();

        if (is_sw()) {
            const MWParams &sp = swp();
            const double eps = sp.eps, sig = sp.sigma, a_sig = sp.rcut;
            const double A = sp.A, B = sp.B, lam = sp.lambda, gam_sig = sp.gamma * sig, cth0 = sp.costh0;
            const double pexp = sp.p;
            const bool p_is_4 = (std::abs(pexp - 4.0) < 1e-12);
            const double lam_eps = lam * eps, A_eps = A * eps;
            const double sig4 = sig * sig * sig * sig;

            for (int i = 0; i < N; ++i) {
                double xi = x[i], yi = y[i], zi = z[i];
                int s0 = v_off[i], s1 = v_off[i + 1];
                int m = 0;
                double g3[64], dg3[64], invr[64], ux[64], uy[64], uz[64], rrx[64], rry[64], rrz[64];
                int nb_j[64];
                double fix = 0.0, fiy = 0.0, fiz = 0.0;
                for (int idx = s0; idx < s1; ++idx) {
                    int j = v_idx[idx];
                    double dx = x[j] - xi, dy = y[j] - yi, dz = z[j] - zi;
                    min_img(dx, dy, dz);
                    double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 >= rc2) continue;
                    if (m >= 64) { std::fprintf(stderr, "FATAL: SW neighbor overflow >64\n"); std::exit(2); }
                    double r = std::sqrt(r2), ir = 1.0 / r;
                    nb_j[m] = j;
                    rrx[m] = dx; rry[m] = dy; rrz[m] = dz;
                    invr[m] = ir;
                    ux[m] = dx * ir; uy[m] = dy * ir; uz[m] = dz * ir;
                    double dr = r - a_sig, idr = 1.0 / dr;
                    double gv = std::exp(gam_sig * idr);
                    g3[m] = gv;
                    dg3[m] = gv * (-gam_sig * idr * idr);
                    if (j > i) {
                        double srp;
                        if (p_is_4) { double ir2 = ir * ir; srp = sig4 * ir2 * ir2; }
                        else { srp = std::pow(sig * ir, pexp); }
                        double e2 = std::exp(sig * idr);
                        double poly = B * srp - 1.0;
                        pe += A_eps * poly * e2;
                        double du2 = A_eps * e2 * (-pexp * B * srp * ir - poly * sig * idr * idr);
                        double fij_mag = -du2 * ir;
                        double fxx = fij_mag * dx, fyy = fij_mag * dy, fzz = fij_mag * dz;
                        fx[j] += fxx; fy[j] += fyy; fz[j] += fzz;
                        fix -= fxx; fiy -= fyy; fiz -= fzz;
                        vir += fxx * dx + fyy * dy + fzz * dz;
                    }
                    ++m;
                }
                for (int a = 0; a < m; ++a) {
                    int j = nb_j[a];
                    double ir_ij = invr[a], dx_ij = rrx[a], dy_ij = rry[a], dz_ij = rrz[a];
                    double uax = ux[a], uay = uy[a], uaz = uz[a];
                    double ga = g3[a], dga = dg3[a];
                    for (int b = a + 1; b < m; ++b) {
                        int k = nb_j[b];
                        double ir_ik = invr[b], dx_ik = rrx[b], dy_ik = rry[b], dz_ik = rrz[b];
                        double ubx = ux[b], uby = uy[b], ubz = uz[b];
                        double cth = uax * ubx + uay * uby + uaz * ubz;
                        double dth = cth - cth0;
                        double gg = ga * g3[b];
                        double ld = lam_eps * dth;
                        pe += ld * dth * gg;
                        double pref_ang = 2.0 * ld * gg;
                        double rad_j = ld * dth * dga * g3[b];
                        double rad_k = ld * dth * ga * dg3[b];
                        double fjx = -(rad_j * uax + pref_ang * (ubx - cth * uax) * ir_ij);
                        double fjy = -(rad_j * uay + pref_ang * (uby - cth * uay) * ir_ij);
                        double fjz = -(rad_j * uaz + pref_ang * (ubz - cth * uaz) * ir_ij);
                        double fkx = -(rad_k * ubx + pref_ang * (uax - cth * ubx) * ir_ik);
                        double fky = -(rad_k * uby + pref_ang * (uay - cth * uby) * ir_ik);
                        double fkz = -(rad_k * ubz + pref_ang * (uaz - cth * ubz) * ir_ik);
                        fx[j] += fjx; fy[j] += fjy; fz[j] += fjz;
                        fx[k] += fkx; fy[k] += fky; fz[k] += fkz;
                        fix -= (fjx + fkx); fiy -= (fjy + fky); fiz -= (fjz + fkz);
                        vir += (fjx * dx_ij + fjy * dy_ij + fjz * dz_ij)
                             + (fkx * dx_ik + fky * dy_ik + fkz * dz_ik);
                    }
                }
                fx[i] += fix; fy[i] += fiy; fz[i] += fiz;
            }
        } else {
            // ML-BOP Tersoff (Chan et al. 2019, PMC6342926 Table 3)
            const double A = bop.A, B = bop.B, l1 = bop.lam1, l2 = bop.lam2;
            const double R = bop.R, D = bop.D, RmD = R - D, RpD = R + D;
            const double beta = bop.beta, nexp = bop.n;
            const double c2 = bop.c * bop.c, d2 = bop.d * bop.d, c2d2 = c2 / d2;
            const double h = bop.costh0;
            const double beta_n = std::pow(beta, nexp);
            const double pi_2D = PI / (2.0 * D);
            const double inv_2n = -1.0 / (2.0 * nexp);

            for (int i = 0; i < N; ++i) {
                double xi = x[i], yi = y[i], zi = z[i];
                int s0 = v_off[i], s1 = v_off[i + 1];
                int m = 0;
                int nb_j[64];
                double rx[64], ry[64], rz[64], ir[64], ux[64], uy[64], uz[64];
                double fc_v[64], dfc_v[64], fR_v[64], dfR_v[64], fA_v[64], dfA_v[64];
                for (int idx = s0; idx < s1; ++idx) {
                    int j = v_idx[idx];
                    double dx = x[j] - xi, dy = y[j] - yi, dz = z[j] - zi;
                    min_img(dx, dy, dz);
                    double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 >= rc2) continue;
                    if (m >= 64) { std::fprintf(stderr, "FATAL: ML-BOP neighbor overflow >64\n"); std::exit(2); }
                    double r = std::sqrt(r2), inv = 1.0 / r;
                    nb_j[m] = j;
                    rx[m] = dx; ry[m] = dy; rz[m] = dz; ir[m] = inv;
                    ux[m] = dx * inv; uy[m] = dy * inv; uz[m] = dz * inv;
                    if (r <= RmD) { fc_v[m] = 1.0; dfc_v[m] = 0.0; }
                    else if (r >= RpD) { fc_v[m] = 0.0; dfc_v[m] = 0.0; }
                    else {
                        double arg = pi_2D * (r - R);
                        fc_v[m] = 0.5 - 0.5 * std::sin(arg);
                        dfc_v[m] = -0.5 * pi_2D * std::cos(arg);
                    }
                    fR_v[m] = A * std::exp(-l1 * r); dfR_v[m] = -l1 * fR_v[m];
                    fA_v[m] = -B * std::exp(-l2 * r); dfA_v[m] = -l2 * fA_v[m];
                    ++m;
                }
                double fix = 0.0, fiy = 0.0, fiz = 0.0;
                for (int a = 0; a < m; ++a) {
                    int j = nb_j[a];
                    double fcij = fc_v[a], dfcij = dfc_v[a];
                    double fR = fR_v[a], dfR = dfR_v[a];
                    double fA = fA_v[a], dfA = dfA_v[a];
                    double zeta = 0.0;
                    double g_v[64], dg_v[64], cth_v[64];
                    for (int b = 0; b < m; ++b) {
                        if (b == a) continue;
                        double cth = ux[a] * ux[b] + uy[a] * uy[b] + uz[a] * uz[b];
                        cth_v[b] = cth;
                        double dh = cth - h;
                        double denom = d2 + dh * dh;
                        double g = 1.0 + c2d2 - c2 / denom;
                        double dg = 2.0 * c2 * dh / (denom * denom);
                        g_v[b] = g; dg_v[b] = dg;
                        zeta += fc_v[b] * g;
                    }
                    double bz = beta_n * std::pow(std::max(0.0, zeta), nexp);
                    double one_p = 1.0 + bz;
                    double bij = std::pow(one_p, inv_2n);
                    double db_dz = (zeta > 1e-18)
                        ? (-0.5 * beta_n * std::pow(zeta, nexp - 1.0) * std::pow(one_p, inv_2n - 1.0))
                        : 0.0;
                    pe += 0.5 * fcij * (fR + bij * fA);
                    double de_dr = 0.5 * (dfcij * (fR + bij * fA) + fcij * (dfR + bij * dfA));
                    double fjx = -de_dr * ux[a], fjy = -de_dr * uy[a], fjz = -de_dr * uz[a];
                    fx[j] += fjx; fy[j] += fjy; fz[j] += fjz;
                    fix -= fjx; fiy -= fjy; fiz -= fjz;
                    vir += fjx * rx[a] + fjy * ry[a] + fjz * rz[a];

                    double pref_z = 0.5 * fcij * fA * db_dz;
                    if (pref_z != 0.0) {
                        for (int b = 0; b < m; ++b) {
                            if (b == a) continue;
                            int k = nb_j[b];
                            double cth = cth_v[b], g = g_v[b], dg = dg_v[b];
                            double ang_j = pref_z * fc_v[b] * dg * ir[a];
                            double tjx = -ang_j * (ux[b] - cth * ux[a]);
                            double tjy = -ang_j * (uy[b] - cth * uy[a]);
                            double tjz = -ang_j * (uz[b] - cth * uz[a]);
                            fx[j] += tjx; fy[j] += tjy; fz[j] += tjz;
                            fix -= tjx; fiy -= tjy; fiz -= tjz;
                            vir += tjx * rx[a] + tjy * ry[a] + tjz * rz[a];
                            double rad_k = pref_z * dfc_v[b] * g;
                            double ang_k = pref_z * fc_v[b] * dg * ir[b];
                            double tkx = -(rad_k * ux[b] + ang_k * (ux[a] - cth * ux[b]));
                            double tky = -(rad_k * uy[b] + ang_k * (uy[a] - cth * uy[b]));
                            double tkz = -(rad_k * uz[b] + ang_k * (uz[a] - cth * uz[b]));
                            fx[k] += tkx; fy[k] += tky; fz[k] += tkz;
                            fix -= tkx; fiy -= tky; fiz -= tkz;
                            vir += tkx * rx[b] + tky * ry[b] + tkz * rz[b];
                        }
                    }
                }
                fx[i] += fix; fy[i] += fiy; fz[i] += fiz;
            }
        }
    }

    inline double kinetic_energy() const {
        double ke = 0.0;
        for (int i = 0; i < N; ++i) ke += vx[i] * vx[i] + vy[i] * vy[i] + vz[i] * vz[i];
        return 0.5 * MASS_H2O * ke / F_TO_ACC;
    }

    inline int dof() const { return std::max(1, 3 * N - 3); }

    inline double inst_temp() const {
        return (2.0 * kinetic_energy()) / (dof() * kB);
    }

    inline double inst_press_bar() const {
        double V = Lx * Ly * Lz;
        return EVA3_TO_BAR * ((2.0 * kinetic_energy() + vir) / (3.0 * V));
    }

    inline double density_g_cm3() const {
        return (N * MASS_H2O * AMU_A3_TO_G_CM3) / (Lx * Ly * Lz);
    }

    void remove_com_vel() {
        double mvx = 0, mvy = 0, mvz = 0;
        for (int i = 0; i < N; ++i) { mvx += vx[i]; mvy += vy[i]; mvz += vz[i]; }
        mvx /= N; mvy /= N; mvz /= N;
        for (int i = 0; i < N; ++i) { vx[i] -= mvx; vy[i] -= mvy; vz[i] -= mvz; }
    }

    void init_velocities(double T, XorShift64 &rng) {
        double sig = std::sqrt(kB * T * F_TO_ACC / MASS_H2O);
        for (int i = 0; i < N; ++i) {
            vx[i] = sig * rng.normal(); vy[i] = sig * rng.normal(); vz[i] = sig * rng.normal();
        }
        remove_com_vel();
        double Ts = inst_temp();
        if (Ts > 0) {
            double sc = std::sqrt(T / Ts);
            for (int i = 0; i < N; ++i) { vx[i] *= sc; vy[i] *= sc; vz[i] *= sc; }
        }
    }

    // Exact Bussi-Donadio-Parrinello CSVR using Marsaglia-Tsang Gamma draw (nf = 3N - 3)
    void csvr_thermostat(double T_tgt, double dt, double tau_T, XorShift64 &rng) {
        double ke = kinetic_energy();
        int nf = dof();
        double ke_tgt = 0.5 * nf * kB * T_tgt;
        if (ke <= 1e-30) return;
        double c = std::exp(-dt / tau_T);
        double R1 = rng.normal();
        double sum_r2 = (nf > 1) ? (2.0 * rng.gamma(0.5 * (nf - 1))) : 0.0;
        double ratio = ke_tgt / (nf * ke);
        double ke_new = ke * (c + (1.0 - c) * ratio * (R1 * R1 + sum_r2)
                              + 2.0 * R1 * std::sqrt(c * (1.0 - c) * ratio));
        double alpha = std::sqrt(std::max(0.0, ke_new / ke));
        for (int i = 0; i < N; ++i) { vx[i] *= alpha; vy[i] *= alpha; vz[i] *= alpha; }
    }

    void berendsen_barostat(double P_tgt_bar, double dt, double tau_P, double beta_T = 4.5e-5) {
        double P = inst_press_bar();
        double mu3 = 1.0 - (beta_T * dt / tau_P) * (P_tgt_bar - P);
        mu3 = std::max(0.97, std::min(1.03, mu3));
        double mu = std::cbrt(mu3);
        Lx *= mu; Ly *= mu; Lz *= mu;
        for (int i = 0; i < N; ++i) { x[i] *= mu; y[i] *= mu; z[i] *= mu; }
        if (mu < 1.0) v_disp_cum += (1.0 - mu) * v_rc_built;
        else v_disp_cum += (mu - 1.0) * v_rc_built;
    }

    void step_md(double dt, double T_tgt, double P_tgt, bool npt, XorShift64 &rng,
                 double tau_T = 0.2, double tau_P = 2.0) {
        double half_dt_a = 0.5 * dt * F_TO_ACC / MASS_H2O;
        double max_d2 = 0.0;
        for (int i = 0; i < N; ++i) {
            vx[i] += half_dt_a * fx[i];
            vy[i] += half_dt_a * fy[i];
            vz[i] += half_dt_a * fz[i];
            double dx = dt * vx[i], dy = dt * vy[i], dz = dt * vz[i];
            x[i] += dx; y[i] += dy; z[i] += dz;
            double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 > max_d2) max_d2 = d2;
        }
        v_disp_cum += std::sqrt(max_d2);
        wrap_all();
        compute_forces();
        for (int i = 0; i < N; ++i) {
            vx[i] += half_dt_a * fx[i];
            vy[i] += half_dt_a * fy[i];
            vz[i] += half_dt_a * fz[i];
        }
        csvr_thermostat(T_tgt, dt, tau_T, rng);
        if (npt) {
            berendsen_barostat(P_tgt, dt, tau_P);
            wrap_all();
        }
    }

    void build_Ih(int nx_c, int ny_c, int nz_c, double a = 4.50, double c = 7.35) {
        double bx = a, by = a * std::sqrt(3.0), bz = c;
        double cor[8][3] = {
            {0.0, 0.0, 0.0}, {0.0, 0.0, 3.0 / 8.0},
            {0.0, 1.0 / 3.0, 7.0 / 8.0}, {0.0, 1.0 / 3.0, 4.0 / 8.0},
            {0.5, 0.5, 0.0}, {0.5, 0.5, 3.0 / 8.0},
            {0.5, 5.0 / 6.0, 7.0 / 8.0}, {0.5, 5.0 / 6.0, 4.0 / 8.0},
        };
        resize(8 * nx_c * ny_c * nz_c);
        Lx = nx_c * bx; Ly = ny_c * by; Lz = nz_c * bz;
        int id = 0;
        for (int iz = 0; iz < nz_c; ++iz)
            for (int iy = 0; iy < ny_c; ++iy)
                for (int ix = 0; ix < nx_c; ++ix)
                    for (int k = 0; k < 8; ++k) {
                        x[id] = (ix + cor[k][0]) * bx;
                        y[id] = (iy + cor[k][1]) * by;
                        z[id] = (iz + cor[k][2]) * bz;
                        ++id;
                    }
        wrap_all();
    }

    void build_Ic(int nx_c, int ny_c, int nz_c, double a = 6.36) {
        double b[8][3] = {
            {0.0, 0.0, 0.0}, {0.0, 0.5, 0.5}, {0.5, 0.0, 0.5}, {0.5, 0.5, 0.0},
            {0.25, 0.25, 0.25}, {0.25, 0.75, 0.75}, {0.75, 0.25, 0.75}, {0.75, 0.75, 0.25}
        };
        resize(8 * nx_c * ny_c * nz_c);
        Lx = nx_c * a; Ly = ny_c * a; Lz = nz_c * a;
        int id = 0;
        for (int iz = 0; iz < nz_c; ++iz)
            for (int iy = 0; iy < ny_c; ++iy)
                for (int ix = 0; ix < nx_c; ++ix)
                    for (int k = 0; k < 8; ++k) {
                        x[id] = (ix + b[k][0]) * a;
                        y[id] = (iy + b[k][1]) * a;
                        z[id] = (iz + b[k][2]) * a;
                        ++id;
                    }
        wrap_all();
    }

    void init_liquid_grid(int N_box, XorShift64 &rng, double sp = 3.12) {
        int m = (int)std::ceil(std::cbrt((double)N_box));
        resize(N_box);
        double L_init = std::cbrt((double)N_box) * sp;
        Lx = Ly = Lz = L_init;
        int id = 0;
        for (int iz = 0; iz < m && id < N_box; ++iz)
            for (int iy = 0; iy < m && id < N_box; ++iy)
                for (int ix = 0; ix < m && id < N_box; ++ix) {
                    x[id] = (ix + 0.5) * (L_init / m) + 0.15 * rng.normal();
                    y[id] = (iy + 0.5) * (L_init / m) + 0.15 * rng.normal();
                    z[id] = (iz + 0.5) * (L_init / m) + 0.15 * rng.normal();
                    ++id;
                }
        wrap_all();
    }

    void load_xyz_box(const std::string &path) {
        std::ifstream fi(path);
        if (!fi) { std::fprintf(stderr, "FATAL: cannot open %s\n", path.c_str()); std::exit(1); }
        int n; fi >> n >> Lx >> Ly >> Lz;
        resize(n);
        for (int i = 0; i < n; ++i) fi >> x[i] >> y[i] >> z[i];
        wrap_all();
    }

    void save_xyz_box(const std::string &path) const {
        std::ofstream fo(path);
        fo << N << " " << Lx << " " << Ly << " " << Lz << "\n";
        for (int i = 0; i < N; ++i) fo << x[i] << " " << y[i] << " " << z[i] << "\n";
    }
};

// ---------------------------------------------------------------------------
// Orthonormal spherical harmonics Y_{3,m} (CHILL+) and Y_{12,m} (Russo 2014 / Leoni 2019 Q12)
// ---------------------------------------------------------------------------
inline void y3m_vec(double ux, double uy, double uz, std::complex<double> out[7]) {
    double c = uz, s = std::sqrt(std::max(0.0, 1.0 - c * c));
    double phi = std::atan2(uy, ux);
    std::complex<double> e1(std::cos(phi), std::sin(phi)), e2 = e1 * e1, e3 = e2 * e1;
    double p0 = c * (5.0 * c * c - 3.0) * 0.5;
    double p1 = -1.5 * s * (5.0 * c * c - 1.0) * std::sqrt(1.0 / 12.0);
    double p2 = 15.0 * c * s * s * std::sqrt(1.0 / 120.0);
    double p3 = -15.0 * s * s * s * std::sqrt(1.0 / 720.0);
    out[3] = std::complex<double>(p0, 0.0);
    out[4] = p1 * e1; out[2] = -std::conj(out[4]);
    out[5] = p2 * e2; out[1] =  std::conj(out[5]);
    out[6] = p3 * e3; out[0] = -std::conj(out[6]);
}

// Compute Y_{12,m}(u) for m = 0..12 using normalized associated Legendre upward recurrence (overflow-free!)
struct Y12Tables {
    double c1[13][13]{}, c2[13][13]{}, dstep[13]{}, fstep[13]{};
    double p00;
    Y12Tables() {
        p00 = 1.0 / std::sqrt(4.0 * PI);
        for (int m = 1; m <= 12; ++m) {
            dstep[m] = -std::sqrt((2.0 * m + 1.0) / (2.0 * m));
        }
        for (int m = 0; m <= 11; ++m) {
            fstep[m] = std::sqrt(2.0 * m + 3.0);
        }
        for (int m = 0; m <= 10; ++m) {
            for (int l = m + 2; l <= 12; ++l) {
                double lm = (double)(l * l - m * m);
                double l1m = (double)((l - 1) * (l - 1) - m * m);
                c1[l][m] = std::sqrt((4.0 * l * l - 1.0) / lm);
                c2[l][m] = std::sqrt(((2.0 * l + 1.0) * l1m) / ((2.0 * l - 3.0) * lm));
            }
        }
    }
};
static const Y12Tables Y12T;

inline void y12m_pos(double ux, double uy, double uz, std::complex<double> out[13]) {
    double c = std::max(-1.0, std::min(1.0, uz));
    double s = std::sqrt(std::max(0.0, 1.0 - c * c));
    double rxy = std::sqrt(ux * ux + uy * uy);
    std::complex<double> e1 = (rxy > 1e-14) ? std::complex<double>(ux / rxy, uy / rxy) : std::complex<double>(1.0, 0.0);
    std::complex<double> em[13];
    em[0] = 1.0;
    for (int m = 1; m <= 12; ++m) em[m] = em[m - 1] * e1;

    double pmm = Y12T.p00;
    for (int m = 0; m <= 12; ++m) {
        if (m > 0) pmm *= Y12T.dstep[m] * s;
        double plm;
        if (m == 12) {
            plm = pmm;
        } else {
            double pm1m = Y12T.fstep[m] * c * pmm;
            if (m == 11) {
                plm = pm1m;
            } else {
                double pprev = pmm, pcur = pm1m;
                for (int l = m + 2; l <= 12; ++l) {
                    double pnext = Y12T.c1[l][m] * c * pcur - Y12T.c2[l][m] * pprev;
                    pprev = pcur; pcur = pnext;
                }
                plm = pcur;
            }
        }
        out[m] = plm * em[m];
    }
}

struct StructStats {
    // CHILL+ Ice I
    int n_Ic = 0, n_Ih = 0, n_I1 = 0, n_I1_max = 0, n_I1_surf = 0;
    int n_Ic_in_max = 0, n_Ih_in_max = 0;
    // Leoni 2019 / Russo 2014 coarse-grained Q12 crystallinity (>12 of 16 NN with S_ij > 0.75)
    int n_Q12 = 0, n_Q12_max = 0, n_Q12_12 = 0;
    // Ring topology on 4-NN graph
    int n_I0_ring = 0, n_555566 = 0, n_555766 = 0, n_666666 = 0;
    int n_iso_5ring = 0;   // sum of the mixed iso5_flag, no neighbor veto
    int n_iso5_core = 0, n_I0_ring_core = 0, n_I0_qt08_core = 0, n_I0_Q12_core = 0;
    int n_I0_qt08 = 0;         // I0_ring with q_tet >= 0.80
    int n_I0_Q12 = 0;          // I0_ring AND Q12-crystalline (>12/16)
    int n_I0_Q12_nonI1 = 0;    // I0_Q12 AND NOT CHILL+ Ice I
    int n_I1_Q12 = 0;          // Q12-crystalline AND (CHILL+ or 666666)
    // Connected clusters
    int n_c0_ring_max = 0, n_c0_qt08_max = 0, n_c0_4a_max = 0, n_c0_Q12_max = 0;
    int n_c0_ring_max_nonI1 = 0; // max connected I0_ring NOT touching max_I1
    // Interfacial shell around max_I1 (all non-max_I1 molecules bonded within r_hb to max_I1)
    int n_shell_I1 = 0, n_I0_ring_int = 0, n_I0_qt08_int = 0, n_I0_4a_int = 0, n_I0_Q12_int = 0;
    int n_iso5_int = 0;
    // Interfacial shell around max_Q12
    int n_shell_Q12 = 0, n_I0_ring_int_Q12 = 0, n_I0_Q12_in_maxQ12 = 0;
    double qtet_mean = 0.0;
    std::vector<int> ic_flag, ih_flag, in_max_Q12;
    std::vector<int> ice1_flag, q12_flag, i0_ring_flag, i0_4a_flag, i0_qt08_flag, i0_q12_flag, iso5_flag, in_max_I1;
};

// Search at most 6.2 A for the 16 neighbors used by Q12.
StructStats analyze_ice_structures(SimBox &box, double r_hb = 3.5, int ring_max = 8,
                                   double qtet_min = 0.0, bool compute_q12 = true, int q12_nconn_min = 13) {
    int N = box.N;
    double r_search = compute_q12 ? 6.2 : r_hb;
    box.build_nlist(r_search);

    std::vector<std::vector<int>> adj4(N), adjF(N), nn16;
    if (compute_q12) nn16.resize(N);
    std::vector<double> qtet(N, 0.0);
    double qtet_sum = 0.0;
    std::vector<std::pair<double, int>> cands; cands.reserve(64);

    for (int i = 0; i < N; ++i) {
        int s0 = box.n_off[i], s1 = box.n_off[i + 1];
        cands.clear();
        for (int a = s0; a < s1; ++a) {
            double r = box.n_r[a];
            int j = box.n_idx[a];
            cands.push_back({r, j});
            if (r < r_hb) adjF[i].push_back(j);
        }
        std::sort(cands.begin(), cands.end());
        if (compute_q12) {
            int k16 = std::min(16, (int)cands.size());
            nn16[i].reserve(k16);
            for (int k = 0; k < k16; ++k) nn16[i].push_back(cands[k].second);
        }
        // 4 closest bonded neighbors within r_hb
        int k4 = 0;
        for (const auto &p : cands) {
            if (p.first >= r_hb || k4 >= 4) break;
            adj4[i].push_back(p.second);
            ++k4;
        }
        if (k4 == 4) {
            double ux[4], uy[4], uz[4];
            for (int k = 0; k < 4; ++k) {
                int j = adj4[i][k];
                double dx = box.x[j] - box.x[i], dy = box.y[j] - box.y[i], dz = box.z[j] - box.z[i];
                box.min_img(dx, dy, dz);
                double ir = 1.0 / std::sqrt(dx * dx + dy * dy + dz * dz);
                ux[k] = dx * ir; uy[k] = dy * ir; uz[k] = dz * ir;
            }
            double s = 0.0;
            for (int a = 0; a < 4; ++a)
                for (int b = a + 1; b < 4; ++b) {
                    double ct = ux[a] * ux[b] + uy[a] * uy[b] + uz[a] * uz[b];
                    s += (ct + 1.0 / 3.0) * (ct + 1.0 / 3.0);
                }
            qtet[i] = 1.0 - 0.375 * s;
            qtet_sum += qtet[i];
        }
    }

    // Symmetrized 4-NN ring graph
    std::vector<std::vector<int>> rgraph(N);
    for (int i = 0; i < N; ++i) {
        for (int j : adj4[i]) {
            if (std::find(rgraph[i].begin(), rgraph[i].end(), j) == rgraph[i].end()) rgraph[i].push_back(j);
            if (std::find(rgraph[j].begin(), rgraph[j].end(), i) == rgraph[j].end()) rgraph[j].push_back(i);
        }
    }

    StructStats st;
    st.qtet_mean = qtet_sum / N;
    st.ice1_flag.assign(N, 0);
    st.q12_flag.assign(N, 0);
    st.i0_ring_flag.assign(N, 0);
    st.i0_4a_flag.assign(N, 0);
    st.i0_qt08_flag.assign(N, 0);
    st.i0_q12_flag.assign(N, 0);
    st.iso5_flag.assign(N, 0);
    st.in_max_I1.assign(N, 0);

    // 1. CHILL+ (Ic: 4 stag, Ih: 3 stag + 1 ecl)
    std::vector<std::array<std::complex<double>, 7>> q3(N);
    std::vector<double> q3n(N, 0.0);
    for (int i = 0; i < N; ++i) {
        for (int m = 0; m < 7; ++m) q3[i][m] = 0.0;
        if (adj4[i].size() < 4) continue;
        for (int j : adj4[i]) {
            double dx = box.x[j] - box.x[i], dy = box.y[j] - box.y[i], dz = box.z[j] - box.z[i];
            box.min_img(dx, dy, dz);
            double ir = 1.0 / std::sqrt(dx * dx + dy * dy + dz * dz);
            std::complex<double> y[7];
            y3m_vec(dx * ir, dy * ir, dz * ir, y);
            for (int m = 0; m < 7; ++m) q3[i][m] += y[m];
        }
        double n2 = 0.0;
        for (int m = 0; m < 7; ++m) n2 += std::norm(q3[i][m]);
        q3n[i] = std::sqrt(n2);
    }
    st.ic_flag.assign(N, 0); st.ih_flag.assign(N, 0);
    auto &is_ic = st.ic_flag;
    auto &is_ih = st.ih_flag;
    for (int i = 0; i < N; ++i) {
        if (adj4[i].size() < 4 || q3n[i] < 1e-12) continue;
        int n_stag = 0, n_ecl = 0;
        for (int j : adj4[i]) {
            if (q3n[j] < 1e-12) continue;
            std::complex<double> dot = 0.0;
            for (int m = 0; m < 7; ++m) dot += q3[i][m] * std::conj(q3[j][m]);
            double c = dot.real() / (q3n[i] * q3n[j]);
            if (c <= -0.80) ++n_stag;
            else if (c >= -0.35 && c <= 0.25) ++n_ecl;
        }
        if (n_stag == 4) { ++st.n_Ic; is_ic[i] = 1; st.ice1_flag[i] = 1; }
        else if (n_stag == 3 && n_ecl == 1) { ++st.n_Ih; is_ih[i] = 1; st.ice1_flag[i] = 1; }
    }
    st.n_I1 = st.n_Ic + st.n_Ih;

    // 2. Coarse-grained Q12 (Leoni 2019 / Russo 2014: 16 NN, S_ij > 0.75, n_conn > 12)
    if (compute_q12) {
        std::vector<std::array<std::complex<double>, 13>> q12(N), Q12(N);
        std::vector<double> Q12n(N, 0.0);
        for (int i = 0; i < N; ++i) {
            for (int m = 0; m <= 12; ++m) q12[i][m] = 0.0;
            int nb = (int)nn16[i].size();
            if (nb == 0) continue;
            double inv_nb = 1.0 / nb;
            for (int j : nn16[i]) {
                double dx = box.x[j] - box.x[i], dy = box.y[j] - box.y[i], dz = box.z[j] - box.z[i];
                box.min_img(dx, dy, dz);
                double ir = 1.0 / std::sqrt(dx * dx + dy * dy + dz * dz);
                std::complex<double> y[13];
                y12m_pos(dx * ir, dy * ir, dz * ir, y);
                for (int m = 0; m <= 12; ++m) q12[i][m] += y[m];
            }
            for (int m = 0; m <= 12; ++m) q12[i][m] *= inv_nb;
        }
        for (int i = 0; i < N; ++i) {
            for (int m = 0; m <= 12; ++m) Q12[i][m] = q12[i][m];
            int cnt = 1;
            for (int j : nn16[i]) {
                for (int m = 0; m <= 12; ++m) Q12[i][m] += q12[j][m];
                ++cnt;
            }
            double inv_c = 1.0 / cnt;
            for (int m = 0; m <= 12; ++m) Q12[i][m] *= inv_c;
            double n2 = std::norm(Q12[i][0]);
            for (int m = 1; m <= 12; ++m) n2 += 2.0 * std::norm(Q12[i][m]);
            Q12n[i] = std::sqrt(n2);
        }
        for (int i = 0; i < N; ++i) {
            if (Q12n[i] < 1e-12 || nn16[i].size() < 16) continue;
            int nconn = 0;
            for (int j : nn16[i]) {
                if (Q12n[j] < 1e-12) continue;
                double dot = Q12[i][0].real() * Q12[j][0].real();
                for (int m = 1; m <= 12; ++m) {
                    dot += 2.0 * (Q12[i][m].real() * Q12[j][m].real() + Q12[i][m].imag() * Q12[j][m].imag());
                }
                if (dot / (Q12n[i] * Q12n[j]) > 0.75) ++nconn;
            }
            if (nconn >= 12) ++st.n_Q12_12;
            if (nconn >= q12_nconn_min) { st.q12_flag[i] = 1; ++st.n_Q12; }
        }
    }

    // 3. Exact 4-NN shortest-ring signature
    std::vector<int> dist(N, -1), qbuf(N), touched;
    touched.reserve(128);
    std::vector<int> is_666666(N, 0);
    for (int i = 0; i < N; ++i) {
        if ((int)adj4[i].size() != 4 || qtet[i] < qtet_min) continue;
        std::array<int, 6> rings;
        int ri = 0;
        bool has5 = false;
        int max_d = ring_max - 2;
        for (int a = 0; a < 4; ++a) {
            int src = adj4[i][a];
            touched.clear();
            int qh = 0, qt = 0;
            qbuf[qt++] = src; dist[src] = 0; touched.push_back(src);
            while (qh < qt) {
                int u = qbuf[qh++];
                if (dist[u] >= max_d) continue;
                for (int v : rgraph[u]) {
                    if (v == i || dist[v] != -1) continue;
                    dist[v] = dist[u] + 1;
                    qbuf[qt++] = v;
                    touched.push_back(v);
                }
            }
            for (int b = a + 1; b < 4; ++b) {
                int dst = adj4[i][b];
                int d = dist[dst];
                int rlen = (d >= 0) ? (d + 2) : 99;
                rings[ri++] = rlen;
                if (rlen == 5) has5 = true;
            }
            for (int u : touched) dist[u] = -1;
        }
        int n5 = 0, n6 = 0, n7 = 0;
        for (int v : rings) { if (v == 5) ++n5; else if (v == 6) ++n6; else if (v == 7) ++n7; }
        if (n6 == 6) { is_666666[i] = 1; ++st.n_666666; }
        if (n5 == 4 && n6 == 2) {
            st.i0_ring_flag[i] = 1; st.i0_4a_flag[i] = 1; ++st.n_555566; ++st.n_I0_ring;
        } else if (n5 == 3 && n6 == 2 && n7 == 1) {
            st.i0_ring_flag[i] = 1; ++st.n_555766; ++st.n_I0_ring;
        } else if (has5) {
            // Identical definition in the whole box, core, shell and outside.
            // A neighbor with an exact ring signature is allowed.
            st.iso5_flag[i] = 1;
            ++st.n_iso_5ring;
        }
        if (st.i0_ring_flag[i]) {
            if (qtet[i] >= 0.80) { st.i0_qt08_flag[i] = 1; ++st.n_I0_qt08; }
            if (st.q12_flag[i]) {
                st.i0_q12_flag[i] = 1; ++st.n_I0_Q12;
                if (!st.ice1_flag[i]) ++st.n_I0_Q12_nonI1;
            }
        }
        if (st.q12_flag[i] && (st.ice1_flag[i] || is_666666[i])) ++st.n_I1_Q12;
    }

    // Helper lambda for largest connected component on adjF
    std::vector<int> vis(N, 0);
    auto largest_cc = [&](const std::vector<int> &flag, int &best_root, const std::vector<int> *exclude) {
        std::fill(vis.begin(), vis.end(), 0);
        int best = 0; best_root = -1;
        for (int i = 0; i < N; ++i) {
            if (!flag[i] || vis[i] || (exclude && (*exclude)[i])) continue;
            int qh = 0, qt = 0;
            qbuf[qt++] = i; vis[i] = 1;
            while (qh < qt) {
                int u = qbuf[qh++];
                for (int v : adjF[u]) {
                    if (flag[v] && !vis[v] && !(exclude && (*exclude)[v])) { vis[v] = 1; qbuf[qt++] = v; }
                }
            }
            if (qt > best) { best = qt; best_root = i; }
        }
        return best;
    };

    int root_I1 = -1, root_Q12 = -1, dummy = -1;
    st.n_I1_max = largest_cc(st.ice1_flag, root_I1, nullptr);
    if (root_I1 >= 0) {
        std::fill(vis.begin(), vis.end(), 0);
        int qh = 0, qt = 0;
        qbuf[qt++] = root_I1; vis[root_I1] = 1; st.in_max_I1[root_I1] = 1;
        while (qh < qt) {
            int u = qbuf[qh++];
            if (is_ic[u]) ++st.n_Ic_in_max;
            if (is_ih[u]) ++st.n_Ih_in_max;
            bool is_surf = false;
            for (int v : adjF[u]) {
                if (!st.ice1_flag[v]) is_surf = true;
                else if (!vis[v]) { vis[v] = 1; st.in_max_I1[v] = 1; qbuf[qt++] = v; }
            }
            if (is_surf) ++st.n_I1_surf;
        }
    }

    // Interfacial shell around max_I1 (bonded within r_hb to max_I1, excluding max_I1 itself)
    std::vector<int> touch_I1(N, 0);
    if (st.n_I1_max > 0) {
        for (int i = 0; i < N; ++i) {
            if (st.in_max_I1[i]) {
                touch_I1[i] = 1;
                st.n_iso5_core += st.iso5_flag[i];
                st.n_I0_ring_core += st.i0_ring_flag[i];
                st.n_I0_qt08_core += st.i0_qt08_flag[i];
                st.n_I0_Q12_core += st.i0_q12_flag[i];
                continue;
            }
            bool nb = false;
            for (int j : adjF[i]) if (st.in_max_I1[j]) { nb = true; break; }
            if (nb) {
                touch_I1[i] = 1;
                ++st.n_shell_I1;
                if (st.i0_ring_flag[i]) ++st.n_I0_ring_int;
                if (st.i0_qt08_flag[i]) ++st.n_I0_qt08_int;
                if (st.i0_4a_flag[i]) ++st.n_I0_4a_int;
                if (st.i0_q12_flag[i]) ++st.n_I0_Q12_int;
                if (st.iso5_flag[i]) ++st.n_iso5_int;
            }
        }
    }

    st.n_c0_ring_max = largest_cc(st.i0_ring_flag, dummy, nullptr);
    st.n_c0_qt08_max = largest_cc(st.i0_qt08_flag, dummy, nullptr);
    st.n_c0_4a_max = largest_cc(st.i0_4a_flag, dummy, nullptr);
    st.n_c0_Q12_max = largest_cc(st.i0_q12_flag, dummy, nullptr);
    st.n_c0_ring_max_nonI1 = largest_cc(st.i0_ring_flag, dummy, &touch_I1);

    if (compute_q12) {
        st.in_max_Q12.assign(N, 0);
        st.n_Q12_max = largest_cc(st.q12_flag, root_Q12, nullptr);
        if (root_Q12 >= 0) {
            auto &in_max_Q = st.in_max_Q12;
            std::fill(vis.begin(), vis.end(), 0);
            int qh = 0, qt = 0;
            qbuf[qt++] = root_Q12; vis[root_Q12] = 1; in_max_Q[root_Q12] = 1;
            while (qh < qt) {
                int u = qbuf[qh++];
                if (st.i0_q12_flag[u]) ++st.n_I0_Q12_in_maxQ12;
                for (int v : adjF[u]) if (st.q12_flag[v] && !vis[v]) { vis[v] = 1; in_max_Q[v] = 1; qbuf[qt++] = v; }
            }
            for (int i = 0; i < N; ++i) {
                if (in_max_Q[i]) continue;
                bool nb = false;
                for (int j : adjF[i]) if (in_max_Q[j]) { nb = true; break; }
                if (nb) {
                    ++st.n_shell_Q12;
                    if (st.i0_ring_flag[i]) ++st.n_I0_ring_int_Q12;
                }
            }
        }
    }
    return st;
}

// The outside region excludes both the largest Ice-I component and its shell.
struct Partition {
    int n, core, shell;
    int outside() const { return n - core - shell; }
    double enrichment(const Partition &sites) const {
        if (core < 0 || shell < 0 || outside() < 0 ||
            core > sites.core || shell > sites.shell || outside() > sites.outside())
            throw std::logic_error("motif counts violate core/shell/outside partition");
        if (!sites.shell || sites.outside() <= 0 || !outside())
            return std::numeric_limits<double>::quiet_NaN();
        return (double(shell) / sites.shell) / (double(outside()) / sites.outside());
    }
};

struct SurfaceFrame {
    Partition sites, iso5, ring, qt08, q12;
    int nQ, c0;
    SurfaceFrame(const StructStats &st, int N) :
        sites{N, st.n_I1_max, st.n_shell_I1},
        iso5{st.n_iso_5ring, st.n_iso5_core, st.n_iso5_int},
        ring{st.n_I0_ring, st.n_I0_ring_core, st.n_I0_ring_int},
        qt08{st.n_I0_qt08, st.n_I0_qt08_core, st.n_I0_qt08_int},
        q12{st.n_I0_Q12, st.n_I0_Q12_core, st.n_I0_Q12_int},
        nQ(st.n_Q12_max), c0(st.n_c0_Q12_max) {}
    bool eligible(int limit) const {
        return sites.core >= 5 && sites.core < limit && sites.shell > 0 && sites.outside() > 20;
    }
    static void header(std::ostream &o) {
        for (const char *key : {"N", "iso5", "ring", "qt08", "q12"})
            for (const char *region : {"", "_core", "_shell", "_outside"})
                o << "," << key << region;
        o << ",Qmax,c0";
    }
    void write(std::ostream &o) const {
        for (const Partition &p : {sites, iso5, ring, qt08, q12})
            o << "," << p.n << "," << p.core << "," << p.shell << "," << p.outside();
        o << "," << nQ << "," << c0;
    }
};

// Each motif has its own number of valid denominators. Zero shell hits with
// positive outside count are real zeroes. An undefined ratio is never a zero.
struct Mean {
    double sum = 0;
    int n = 0;
    void add(double x) { if (std::isfinite(x)) { sum += x; ++n; } }
    void merge(const Mean &other) { sum += other.sum; n += other.n; }
    double value() const { return n ? sum / n : std::numeric_limits<double>::quiet_NaN(); }
};

struct SurfaceMeans {
    Mean ring, qt08, q12, iso5;
    void add(const SurfaceFrame &f) {
        ring.add(f.ring.enrichment(f.sites));
        qt08.add(f.qt08.enrichment(f.sites));
        q12.add(f.q12.enrichment(f.sites));
        iso5.add(f.iso5.enrichment(f.sites));
    }
    void merge(const SurfaceMeans &o) {
        ring.merge(o.ring); qt08.merge(o.qt08); q12.merge(o.q12); iso5.merge(o.iso5);
    }
    void add_segment(const SurfaceMeans &o) {
        ring.add(o.ring.value()); qt08.add(o.qt08.value());
        q12.add(o.q12.value()); iso5.add(o.iso5.value());
    }
};

// Track per-segment / per-trajectory Ice-0 statistics (shared between nucleate, liquid_bg, and ffs!)
struct SegStats {
    int max_c0_ring = 0, max_c0_qt08 = 0, max_c0_4a = 0, max_c0_q12 = 0, max_c0_ring_nonI1 = 0;
    int max_c0_ring_pre = 0, max_c0_qt08_pre = 0, max_c0_4a_pre = 0, max_c0_q12_pre = 0;
    int max_c0_q12_i1eq0 = 0;
    int max_i0_ring_int = 0, max_i0_qt08_int = 0, max_i0_4a_int = 0, max_i0_q12_int = 0;
    int max_i0_q12_in_maxq = 0, max_q12 = 0, max_i1 = 0;
    SurfaceMeans esurf;
    std::vector<SurfaceFrame> frames; // populated only with --audit 1
    double i0_ring_frac_sum = 0.0, i0_qt08_frac_sum = 0.0, i0_q12_frac_sum = 0.0, iso5_frac_sum = 0.0, q12_frac_sum = 0.0;
    int n_esurf_obs = 0, n_obs = 0;
    double t_c0_q12_ge1 = -1.0, t_c0_q12_ge2 = -1.0, t_c0_q12_ge4 = -1.0;
    double t_c0_qt08_ge4 = -1.0, t_c0_qt08_ge6 = -1.0, t_c0_4a_ge2 = -1.0, t_i1_ge10 = -1.0;

    void update(const StructStats &st, int N, double t_ps, int i1_B, bool audit = false) {
        SurfaceFrame f(st, N);
        if (audit) frames.push_back(f);
        if (st.n_I1_max > max_i1) max_i1 = st.n_I1_max;
        if (st.n_Q12_max > max_q12) max_q12 = st.n_Q12_max;
        if (st.n_c0_ring_max > max_c0_ring) max_c0_ring = st.n_c0_ring_max;
        if (st.n_c0_ring_max_nonI1 > max_c0_ring_nonI1) max_c0_ring_nonI1 = st.n_c0_ring_max_nonI1;
        if (st.n_c0_qt08_max > max_c0_qt08) max_c0_qt08 = st.n_c0_qt08_max;
        if (st.n_c0_4a_max > max_c0_4a) max_c0_4a = st.n_c0_4a_max;
        if (st.n_c0_Q12_max > max_c0_q12) max_c0_q12 = st.n_c0_Q12_max;
        if (st.n_I0_Q12_in_maxQ12 > max_i0_q12_in_maxq) max_i0_q12_in_maxq = st.n_I0_Q12_in_maxQ12;

        if (st.n_I1_max == 0 && st.n_c0_Q12_max > max_c0_q12_i1eq0) max_c0_q12_i1eq0 = st.n_c0_Q12_max;
        if (st.n_I1_max <= 3) {
            if (st.n_c0_ring_max > max_c0_ring_pre) max_c0_ring_pre = st.n_c0_ring_max;
            if (st.n_c0_qt08_max > max_c0_qt08_pre) max_c0_qt08_pre = st.n_c0_qt08_max;
            if (st.n_c0_4a_max > max_c0_4a_pre) max_c0_4a_pre = st.n_c0_4a_max;
            if (st.n_c0_Q12_max > max_c0_q12_pre) max_c0_q12_pre = st.n_c0_Q12_max;
        }
        if (st.n_I1_max >= 5 && st.n_I1_max < i1_B && st.n_shell_I1 > 0) {
            if (st.n_I0_ring_int > max_i0_ring_int) max_i0_ring_int = st.n_I0_ring_int;
            if (st.n_I0_qt08_int > max_i0_qt08_int) max_i0_qt08_int = st.n_I0_qt08_int;
            if (st.n_I0_4a_int > max_i0_4a_int) max_i0_4a_int = st.n_I0_4a_int;
            if (st.n_I0_Q12_int > max_i0_q12_int) max_i0_q12_int = st.n_I0_Q12_int;
            if (f.eligible(i1_B)) {
                esurf.add(f);
                ++n_esurf_obs;
            }
        }
        i0_ring_frac_sum += (double)st.n_I0_ring / N;
        i0_qt08_frac_sum += (double)st.n_I0_qt08 / N;
        i0_q12_frac_sum  += (double)st.n_I0_Q12 / N;
        iso5_frac_sum    += (double)st.n_iso_5ring / N;
        q12_frac_sum     += (double)st.n_Q12 / N;
        ++n_obs;
        if (t_c0_q12_ge1 < 0 && st.n_c0_Q12_max >= 1) t_c0_q12_ge1 = t_ps;
        if (t_c0_q12_ge2 < 0 && st.n_c0_Q12_max >= 2) t_c0_q12_ge2 = t_ps;
        if (t_c0_q12_ge4 < 0 && st.n_c0_Q12_max >= 4) t_c0_q12_ge4 = t_ps;
        if (t_c0_qt08_ge4 < 0 && st.n_c0_qt08_max >= 4) t_c0_qt08_ge4 = t_ps;
        if (t_c0_qt08_ge6 < 0 && st.n_c0_qt08_max >= 6) t_c0_qt08_ge6 = t_ps;
        if (t_c0_4a_ge2 < 0 && st.n_c0_4a_max >= 2) t_c0_4a_ge2 = t_ps;
        if (t_i1_ge10 < 0 && st.n_I1_max >= 10) t_i1_ge10 = t_ps;
    }

    static double min_pos(double a, double b) {
        if (a < 0) return b;
        if (b < 0) return a;
        return std::min(a, b);
    }

    void merge_from(const SegStats &o, double t_off = 0.0) {
        max_c0_ring = std::max(max_c0_ring, o.max_c0_ring);
        max_c0_ring_nonI1 = std::max(max_c0_ring_nonI1, o.max_c0_ring_nonI1);
        max_c0_qt08 = std::max(max_c0_qt08, o.max_c0_qt08);
        max_c0_4a   = std::max(max_c0_4a,   o.max_c0_4a);
        max_c0_q12  = std::max(max_c0_q12,  o.max_c0_q12);
        max_c0_ring_pre = std::max(max_c0_ring_pre, o.max_c0_ring_pre);
        max_c0_qt08_pre = std::max(max_c0_qt08_pre, o.max_c0_qt08_pre);
        max_c0_4a_pre   = std::max(max_c0_4a_pre,   o.max_c0_4a_pre);
        max_c0_q12_pre  = std::max(max_c0_q12_pre,  o.max_c0_q12_pre);
        max_c0_q12_i1eq0 = std::max(max_c0_q12_i1eq0, o.max_c0_q12_i1eq0);
        max_i0_ring_int = std::max(max_i0_ring_int, o.max_i0_ring_int);
        max_i0_qt08_int = std::max(max_i0_qt08_int, o.max_i0_qt08_int);
        max_i0_4a_int   = std::max(max_i0_4a_int,   o.max_i0_4a_int);
        max_i0_q12_int  = std::max(max_i0_q12_int,  o.max_i0_q12_int);
        max_i0_q12_in_maxq = std::max(max_i0_q12_in_maxq, o.max_i0_q12_in_maxq);
        max_q12 = std::max(max_q12, o.max_q12);
        max_i1  = std::max(max_i1,  o.max_i1);
        esurf.merge(o.esurf);
        i0_ring_frac_sum += o.i0_ring_frac_sum;
        i0_qt08_frac_sum += o.i0_qt08_frac_sum;
        i0_q12_frac_sum  += o.i0_q12_frac_sum;
        iso5_frac_sum    += o.iso5_frac_sum;
        q12_frac_sum     += o.q12_frac_sum;
        n_esurf_obs += o.n_esurf_obs;
        n_obs += o.n_obs;
        auto sh = [t_off](double t) { return (t >= 0) ? (t + t_off) : -1.0; };
        t_c0_q12_ge1  = min_pos(t_c0_q12_ge1,  sh(o.t_c0_q12_ge1));
        t_c0_q12_ge2  = min_pos(t_c0_q12_ge2,  sh(o.t_c0_q12_ge2));
        t_c0_q12_ge4  = min_pos(t_c0_q12_ge4,  sh(o.t_c0_q12_ge4));
        t_c0_qt08_ge4 = min_pos(t_c0_qt08_ge4, sh(o.t_c0_qt08_ge4));
        t_c0_qt08_ge6 = min_pos(t_c0_qt08_ge6, sh(o.t_c0_qt08_ge6));
        t_c0_4a_ge2   = min_pos(t_c0_4a_ge2,   sh(o.t_c0_4a_ge2));
        t_i1_ge10     = min_pos(t_i1_ge10,     sh(o.t_i1_ge10));
    }
};

#ifndef ICE0_LIBRARY
static std::vector<int> parse_int_list(const std::string &s) {
    std::vector<int> out;
    std::stringstream ss(s);
    std::string tok;
    while (std::getline(ss, tok, ',')) if (!tok.empty()) out.push_back(std::stoi(tok));
    return out;
}

int main(int argc, char **argv) {
    std::string mode = "selftest", model = "mW", cfg_file = "", out_pref = "out", rc_name = "i1";
    std::string lam_str = "0,6,12,20,32,48,72,100", shots_str = "80,80,80,80,80,80,80";
    double T = 210.0, P = 1.0, dt = 0.005, r_hb = 3.5, qtet_min = 0.0, tau_T = 0.2, tau_P = 2.0;
    int N_box = 1000, n_steps = 20000, eq_steps = 5000, stride = 250;
    int n_runs = 20, threads = 2, i1_B = 100, i1_A = 0, n_shots = 40;
    int ffs_M0 = 40, ffs_n0_max_steps = 200000, ffs_max_seg = 120000, q12_min = 13, use_npt = 1;
    bool audit = false;
    uint64_t seed = 42;
    for (int i = 1; i + 1 < argc; i += 2) {
        std::string k = argv[i], v = argv[i + 1];
        if (k == "--mode") mode = v;
        else if (k == "--audit") audit = std::stoi(v) != 0;
        else if (k == "--model") model = v;
        else if (k == "--rc") rc_name = v;
        else if (k == "--lams") lam_str = v;
        else if (k == "--fshots") shots_str = v;
        else if (k == "--M0") ffs_M0 = std::stoi(v);
        else if (k == "--n0steps") ffs_n0_max_steps = std::stoi(v);
        else if (k == "--segsteps") ffs_max_seg = std::stoi(v);
        else if (k == "--T") T = std::stod(v);
        else if (k == "--P") P = std::stod(v);
        else if (k == "--dt") dt = std::stod(v);
        else if (k == "--tauT") tau_T = std::stod(v);
        else if (k == "--tauP") tau_P = std::stod(v);
        else if (k == "--rhb") r_hb = std::stod(v);
        else if (k == "--qtet") qtet_min = std::stod(v);
        else if (k == "--q12min") q12_min = std::stoi(v);
        else if (k == "--npt") use_npt = std::stoi(v);
        else if (k == "--N") N_box = std::stoi(v);
        else if (k == "--steps") n_steps = std::stoi(v);
        else if (k == "--eq") eq_steps = std::stoi(v);
        else if (k == "--stride") stride = std::stoi(v);
        else if (k == "--nruns") n_runs = std::stoi(v);
        else if (k == "--threads") threads = std::stoi(v);
        else if (k == "--i1B") i1_B = std::stoi(v);
        else if (k == "--i1A") i1_A = std::stoi(v);
        else if (k == "--nshots") n_shots = std::stoi(v);
        else if (k == "--seed") seed = std::stoull(v);
        else if (k == "--cfg") cfg_file = v;
        else if (k == "--out") out_pref = v;
    }
    omp_set_num_threads(std::max(1, threads));
    bool npt = (use_npt != 0);

    if (mode == "selftest") {
        // Synthetic reference-region regression: 12 core + 10 shell + 100
        // outside, with 6 + 8 + 75 mixed sites. A second observation has
        // zero outside hits. A third has no eligible core.
        {
            StructStats s;
            s.n_I1_max=12; s.n_shell_I1=10;
            s.n_iso5_core=6; s.n_iso5_int=8; s.n_iso_5ring=89;
            s.n_I0_ring=11; s.n_I0_ring_core=1;
            SegStats a,b;
            a.update(s,122,0.,85,true);
            s.n_iso_5ring=14;
            b.update(s,122,.5,85,true);
            s.n_I1_max=1;
            b.update(s,122,1.,85,true);
            if (b.esurf.iso5.n || !std::isnan(b.esurf.iso5.value()))
                throw std::logic_error("zero reference counted as an observation");
            a.merge_from(b);
            if (a.n_esurf_obs!=2 || a.esurf.iso5.n!=1 ||
                std::abs(a.esurf.iso5.value()-16./15.)>1e-12 ||
                a.esurf.ring.n!=2 || a.esurf.ring.value()!=0 || a.esurf.q12.n!=0)
                throw std::logic_error("core, shell or valid-denominator regression");
            std::printf("SELFTEST surface partition, zero hits, empty reference and merge OK\n");
        }
        // Verify Y12 addition theorem: sum_{m=-12}^{12} |Y12,m(u)|^2 = 25/(4*pi)
        double max_y12_err = 0.0, target = 25.0 / (4.0 * PI);
        XorShift64 r0(123);
        for (int k = 0; k < 50; ++k) {
            double ux = r0.normal(), uy = r0.normal(), uz = r0.normal();
            double ir = 1.0 / std::sqrt(ux * ux + uy * uy + uz * uz);
            std::complex<double> y[13];
            y12m_pos(ux * ir, uy * ir, uz * ir, y);
            double s = std::norm(y[0]);
            for (int m = 1; m <= 12; ++m) s += 2.0 * std::norm(y[m]);
            max_y12_err = std::max(max_y12_err, std::abs(s - target) / target);
        }
        std::printf("SELFTEST Y12 addition_theorem max_rel_err=%.2e\n", max_y12_err);

        for (const char *mdl : {"mW", "ML-mW", "ML-BOP"}) {
            SimBox b; b.model = mdl; b.build_Ih(2, 2, 2);
            XorShift64 rng(7);
            for (int i = 0; i < b.N; ++i) {
                b.x[i] += 0.12 * rng.normal(); b.y[i] += 0.12 * rng.normal(); b.z[i] += 0.12 * rng.normal();
            }
            b.wrap_all();
            b.compute_forces(true);
            auto fx0 = b.fx, fy0 = b.fy, fz0 = b.fz;
            double max_rel = 0.0, h = 1e-5;
            for (int i = 0; i < 8; ++i) {
                double f_an[3] = {fx0[i], fy0[i], fz0[i]};
                for (int d = 0; d < 3; ++d) {
                    auto &coord = (d == 0) ? b.x[i] : ((d == 1) ? b.y[i] : b.z[i]);
                    double orig = coord;
                    coord = orig + h; b.compute_forces(true); double ep = b.pe;
                    coord = orig - h; b.compute_forces(true); double em = b.pe;
                    coord = orig;
                    double f_num = -(ep - em) / (2.0 * h);
                    max_rel = std::max(max_rel, std::abs(f_an[d] - f_num) / std::max(1e-6, std::abs(f_num)));
                }
            }
            b.compute_forces(true);
            double vir_an = b.vir, eps_v = 1e-5;
            auto scale_box = [&](double s) {
                b.Lx *= s; b.Ly *= s; b.Lz *= s;
                for (int i = 0; i < b.N; ++i) { b.x[i] *= s; b.y[i] *= s; b.z[i] *= s; }
            };
            scale_box(std::exp(eps_v)); b.compute_forces(true); double epv = b.pe; scale_box(std::exp(-eps_v));
            scale_box(std::exp(-eps_v)); b.compute_forces(true); double emv = b.pe; scale_box(std::exp(eps_v));
            double vir_num = -(epv - emv) / (2.0 * eps_v);
            double vir_err = std::abs(vir_an - vir_num) / std::max(1e-6, std::abs(vir_num));
            std::printf("SELFTEST %s: force_max_rel=%.2e virial_rel=%.2e\n", mdl, max_rel, vir_err);

            SimBox bih; bih.model = mdl; bih.build_Ih(3, 3, 2); bih.compute_forces(true);
            auto sih = analyze_ice_structures(bih, 3.5, 8, 0.0, true, q12_min);
            SimBox bic; bic.model = mdl; bic.build_Ic(3, 3, 3); bic.compute_forces(true);
            auto sic = analyze_ice_structures(bic, 3.5, 8, 0.0, true, q12_min);
            std::printf("CRYST %s Ih(N=%d): U=%.4f rho=%.3f Ic=%d Ih=%d Q12=%d(>=12:%d) I0_ring=%d I0_Q12=%d iso5=%d qtet=%.3f\n",
                        mdl, bih.N, bih.pe * EV_TO_KCAL / bih.N, bih.density_g_cm3(),
                        sih.n_Ic, sih.n_Ih, sih.n_Q12, sih.n_Q12_12, sih.n_I0_ring, sih.n_I0_Q12, sih.n_iso_5ring, sih.qtet_mean);
            std::printf("CRYST %s Ic(N=%d): U=%.4f rho=%.3f Ic=%d Ih=%d Q12=%d(>=12:%d) I0_ring=%d I0_Q12=%d iso5=%d qtet=%.3f\n",
                        mdl, bic.N, bic.pe * EV_TO_KCAL / bic.N, bic.density_g_cm3(),
                        sic.n_Ic, sic.n_Ih, sic.n_Q12, sic.n_Q12_12, sic.n_I0_ring, sic.n_I0_Q12, sic.n_iso_5ring, sic.qtet_mean);
            if (!cfg_file.empty()) {
                SimBox bi0; bi0.model = mdl; bi0.load_xyz_box(cfg_file); bi0.compute_forces(true);
                auto si0 = analyze_ice_structures(bi0, 3.5, 8, 0.0, true, q12_min);
                std::printf("CRYST %s Ice0(N=%d): U=%.4f rho=%.3f Ic=%d Ih=%d Q12=%d(>=12:%d) I0_ring=%d(4a=%d,8i=%d) I0_qt08=%d I0_Q12=%d iso5=%d maxC0=%d qtet=%.3f\n",
                            mdl, bi0.N, bi0.pe * EV_TO_KCAL / bi0.N, bi0.density_g_cm3(),
                            si0.n_Ic, si0.n_Ih, si0.n_Q12, si0.n_Q12_12, si0.n_I0_ring, si0.n_555566, si0.n_555766,
                            si0.n_I0_qt08, si0.n_I0_Q12, si0.n_iso_5ring, si0.n_c0_ring_max, si0.qtet_mean);
            }
        }
        return 0;
    }

    if (mode == "analyze") {
        // Post-hoc order-parameter sensitivity on a list of XYZ snapshots (cfg_file = CSV whose 1st col is path)
        std::ifstream fs(cfg_file);
        std::string hdr; std::getline(fs, hdr);
        std::ofstream fo(out_pref);
        fo << "path,n_I1_max,n_Ic,n_Ih,n_I1_surf,n_shell_I1,n_Q12_max,n_I0_ring,n_I0_qt08,n_I0_4a,n_I0_Q12,"
              "n_I0_ring_int,n_I0_qt08_int,n_I0_4a_int,n_I0_Q12_int,n_I0_Q12_in_maxQ12,n_c0_ring_max,n_c0_qt08_max,n_c0_Q12_max,n_iso5,"
              "n_iso5_core,n_iso5_int,n_iso5_outside,n_I0_ring_core,n_I0_qt08_core,n_I0_Q12_core,N\n";
        std::string ln;
        while (std::getline(fs, ln)) {
            if (ln.empty()) continue;
            std::string path = ln.substr(0, ln.find(','));
            SimBox b; b.model = model; b.load_xyz_box(path);
            auto st = analyze_ice_structures(b, r_hb, 8, qtet_min, true, q12_min);
            fo << path << "," << st.n_I1_max << "," << st.n_Ic_in_max << "," << st.n_Ih_in_max << ","
               << st.n_I1_surf << "," << st.n_shell_I1 << "," << st.n_Q12_max << ","
               << st.n_I0_ring << "," << st.n_I0_qt08 << "," << st.n_555566 << "," << st.n_I0_Q12 << ","
               << st.n_I0_ring_int << "," << st.n_I0_qt08_int << "," << st.n_I0_4a_int << "," << st.n_I0_Q12_int << ","
               << st.n_I0_Q12_in_maxQ12 << "," << st.n_c0_ring_max << "," << st.n_c0_qt08_max << "," << st.n_c0_Q12_max << ","
               << st.n_iso_5ring << "," << st.n_iso5_core << "," << st.n_iso5_int << ","
               << SurfaceFrame(st, b.N).iso5.outside() << "," << st.n_I0_ring_core << ","
               << st.n_I0_qt08_core << "," << st.n_I0_Q12_core << "," << b.N << "\n";
        }
        std::printf("ANALYZE done -> %s\n", out_pref.c_str());
        return 0;
    }

    if (mode == "bench") {
        SimBox b; b.model = model; XorShift64 rng(seed);
        b.init_liquid_grid(N_box, rng);
        b.init_velocities(T, rng); b.compute_forces(true);
        double t0 = omp_get_wtime();
        for (int s = 0; s < n_steps; ++s) b.step_md(dt, T, P, npt, rng, tau_T, tau_P);
        double el = omp_get_wtime() - t0;
        std::printf("BENCH %s N=%d steps=%d dt=%.4f elapsed=%.3f s (%.3f M atom-steps/s, %.2f ns/min)\n",
                    model.c_str(), N_box, n_steps, dt, el, (double)N_box * n_steps / (el * 1e6),
                    (n_steps * dt / 1000.0) / (el / 60.0));
        return 0;
    }

    if (mode == "eos") {
        SimBox b; b.model = model; XorShift64 rng(seed);
        if (!cfg_file.empty()) b.load_xyz_box(cfg_file);
        else {
            b.init_liquid_grid(N_box, rng);
            b.init_velocities(360.0, rng); b.compute_forces(true);
            for (int s = 0; s < 1500; ++s) b.step_md(dt, 360.0, P, npt, rng, tau_T, tau_P);
        }
        b.init_velocities(T, rng); b.compute_forces(true);
        for (int s = 0; s < eq_steps; ++s) b.step_md(dt, T, P, npt, rng, tau_T, tau_P);
        double rho_s = 0, u_s = 0, t_s = 0, p_s = 0, cnt = 0;
        double i1_s = 0, q12_s = 0, i0r_s = 0, i0q_s = 0, i012_s = 0, iso5_s = 0, c0r_s = 0, c0q_s = 0, c012_s = 0;
        int n_st = 0;
        for (int s = 1; s <= n_steps; ++s) {
            b.step_md(dt, T, P, npt, rng, tau_T, tau_P);
            if (s % 10 == 0) {
                rho_s += b.density_g_cm3();
                u_s += b.pe * EV_TO_KCAL / b.N;
                t_s += b.inst_temp();
                p_s += b.inst_press_bar();
                cnt += 1.0;
            }
            if (s % stride == 0) {
                auto st = analyze_ice_structures(b, r_hb, 8, qtet_min, true, q12_min);
                i1_s += st.n_I1; q12_s += st.n_Q12; i0r_s += st.n_I0_ring; i0q_s += st.n_I0_qt08;
                i012_s += st.n_I0_Q12; iso5_s += st.n_iso_5ring;
                c0r_s += st.n_c0_ring_max; c0q_s += st.n_c0_qt08_max; c012_s += st.n_c0_Q12_max;
                ++n_st;
            }
        }
        double ns = std::max(1, n_st);
        std::printf("EOS %s N=%d T=%.1f P=%.1f: T_avg=%.2f P_avg=%.1f rho=%.4f U=%.4f kcal/mol H=%.4f eV | "
                    "I1=%.2f Q12=%.2f I0_ring=%.1f(maxC=%.1f) I0_qt08=%.2f(maxC=%.2f) I0_Q12=%.3f(maxC=%.3f) iso5=%.1f\n",
                    model.c_str(), b.N, T, P, t_s / cnt, p_s / cnt, rho_s / cnt, u_s / cnt,
                    (u_s / cnt) / EV_TO_KCAL + 1.5 * kB * (t_s / cnt),
                    i1_s / ns, q12_s / ns, i0r_s / ns, c0r_s / ns, i0q_s / ns, c0q_s / ns,
                    i012_s / ns, c012_s / ns, iso5_s / ns);
        if (out_pref != "out") b.save_xyz_box(out_pref);
        return 0;
    }

    if (mode == "liquid_bg" || mode == "nucleate") {
        bool is_bg = (mode == "liquid_bg");
        struct RunRec {
            int run_id = 0, nucleated = 0;
            double t_nucl_ps = 0.0, t_end_ps = 0.0, vol_avg = 0.0;
            SegStats seg;
            int n_Ic_end = 0, n_Ih_end = 0, n_Q12_end = 0;
        };
        std::vector<RunRec> recs(n_runs);
        std::string snap_dir = out_pref + "_snaps";
        if (!is_bg) { int rc = std::system(("mkdir -p " + snap_dir).c_str()); (void)rc; }
        std::vector<std::string> snap_meta(n_runs);

        #pragma omp parallel for schedule(dynamic, 1)
        for (int ir = 0; ir < n_runs; ++ir) {
            XorShift64 rng(seed + 1000003ULL * (uint64_t)(ir + 1));
            SimBox b; b.model = model;
            b.init_liquid_grid(N_box, rng);
            b.init_velocities(360.0, rng); b.compute_forces(true);
            for (int s = 0; s < 1500; ++s) b.step_md(dt, 360.0, P, npt, rng, tau_T, tau_P);
            b.init_velocities(T, rng); b.compute_forces(true);
            for (int s = 0; s < eq_steps; ++s) b.step_md(dt, T, P, npt, rng, tau_T, tau_P);

            RunRec rc{}; rc.run_id = ir;
            double vsum = 0.0; int vcnt = 0;
            int saved_lo = 0, saved_hi = 0, saved_qhi = 0;
            std::ostringstream sm;
            for (int s = 1; s <= n_steps; ++s) {
                b.step_md(dt, T, P, npt, rng, tau_T, tau_P);
                if (s % stride == 0) {
                    vsum += b.Lx * b.Ly * b.Lz; ++vcnt;
                    auto st = analyze_ice_structures(b, r_hb, 8, qtet_min, true, q12_min);
                    rc.seg.update(st, b.N, s * dt, i1_B);
                    int op = (rc_name == "q12") ? st.n_Q12_max : st.n_I1_max;
                    if (!is_bg && st.n_I1_max >= 12 && st.n_I1_max <= 40) {
                        if (st.n_I0_qt08_int == 0 && saved_lo < 2) {
                            std::string fn = snap_dir + "/r" + std::to_string(ir) + "_lo" + std::to_string(saved_lo) + ".xyz";
                            b.save_xyz_box(fn);
                            sm << fn << "," << st.n_I1_max << "," << st.n_Ic_in_max << "," << st.n_Ih_in_max << ","
                               << st.n_I1_surf << "," << st.n_shell_I1 << "," << st.n_Q12_max << ","
                               << st.n_I0_ring_int << "," << st.n_I0_qt08_int << "," << st.n_I0_4a_int << ","
                               << st.n_I0_Q12_int << "," << st.n_c0_Q12_max << "," << st.n_c0_ring_max << "\n";
                            ++saved_lo;
                        } else if (st.n_I0_Q12_int >= 1 && saved_qhi < 2) {
                            std::string fn = snap_dir + "/r" + std::to_string(ir) + "_qhi" + std::to_string(saved_qhi) + ".xyz";
                            b.save_xyz_box(fn);
                            sm << fn << "," << st.n_I1_max << "," << st.n_Ic_in_max << "," << st.n_Ih_in_max << ","
                               << st.n_I1_surf << "," << st.n_shell_I1 << "," << st.n_Q12_max << ","
                               << st.n_I0_ring_int << "," << st.n_I0_qt08_int << "," << st.n_I0_4a_int << ","
                               << st.n_I0_Q12_int << "," << st.n_c0_Q12_max << "," << st.n_c0_ring_max << "\n";
                            ++saved_qhi;
                        } else if (st.n_I0_qt08_int >= 2 && saved_hi < 2) {
                            std::string fn = snap_dir + "/r" + std::to_string(ir) + "_hi" + std::to_string(saved_hi) + ".xyz";
                            b.save_xyz_box(fn);
                            sm << fn << "," << st.n_I1_max << "," << st.n_Ic_in_max << "," << st.n_Ih_in_max << ","
                               << st.n_I1_surf << "," << st.n_shell_I1 << "," << st.n_Q12_max << ","
                               << st.n_I0_ring_int << "," << st.n_I0_qt08_int << "," << st.n_I0_4a_int << ","
                               << st.n_I0_Q12_int << "," << st.n_c0_Q12_max << "," << st.n_c0_ring_max << "\n";
                            ++saved_hi;
                        }
                    }
                    rc.t_end_ps = s * dt;
                    if (op >= i1_B) {
                        rc.nucleated = 1; rc.t_nucl_ps = s * dt;
                        rc.n_Ic_end = st.n_Ic; rc.n_Ih_end = st.n_Ih; rc.n_Q12_end = st.n_Q12;
                        break;
                    }
                }
            }
            rc.vol_avg = (vcnt > 0) ? vsum / vcnt : (b.Lx * b.Ly * b.Lz);
            recs[ir] = rc; snap_meta[ir] = sm.str();
        }
        std::ofstream fo(out_pref + "_runs.csv");
        fo << "run_id,nucleated,t_nucl_ps,t_end_ps,vol_avg,"
              "max_c0_ring,max_c0_qt08,max_c0_4a,max_c0_q12,"
              "max_c0_ring_pre,max_c0_qt08_pre,max_c0_4a_pre,max_c0_q12_pre,"
              "max_i0_ring_int,max_i0_qt08_int,max_i0_4a_int,max_i0_q12_int,max_i0_q12_in_maxq,"
              "max_q12,max_i1,esurf_ring,esurf_qt08,esurf_q12,esurf_iso5,"
              "f_i0_ring,f_i0_qt08,f_i0_q12,f_iso5,f_q12,"
              "dt_q12_1_i10,dt_q12_2_i10,dt_qt08_4_i10,dt_4a_2_i10,n_Ic_end,n_Ih_end,n_Q12_end\n";
        if (!is_bg) {
            std::ofstream fsm(out_pref + "_snaps.csv");
            fsm << "path,n_I1_max,n_Ic_max,n_Ih_max,n_I1_surf,n_shell_I1,n_Q12_max,"
                   "n_i0_ring_int,n_i0_qt08_int,n_i0_4a_int,n_i0_q12_int,n_c0_q12_max,n_c0_ring_max\n";
            for (int ir = 0; ir < n_runs; ++ir) fsm << snap_meta[ir];
        }
        int n_nuc = 0, n_eval = 0;
        double t_tot = 0, v_tot = 0, f_q12_1 = 0, f_q12_2 = 0, f_qt8_6 = 0, f_4a_2 = 0;
        double f_q12_1p = 0; SurfaceMeans totals;
        for (int ir = 0; ir < n_runs; ++ir) {
            const auto &rc = recs[ir]; const auto &sg = rc.seg;
            double no = std::max(1, sg.n_obs);
            auto dt_rel = [](double t1, double t2) { return (t1 >= 0 && t2 >= 0) ? (t1 - t2) : 1e9; };
            fo << rc.run_id << "," << rc.nucleated << "," << rc.t_nucl_ps << "," << rc.t_end_ps << "," << rc.vol_avg << ","
               << sg.max_c0_ring << "," << sg.max_c0_qt08 << "," << sg.max_c0_4a << "," << sg.max_c0_q12 << ","
               << sg.max_c0_ring_pre << "," << sg.max_c0_qt08_pre << "," << sg.max_c0_4a_pre << "," << sg.max_c0_q12_pre << ","
               << sg.max_i0_ring_int << "," << sg.max_i0_qt08_int << "," << sg.max_i0_4a_int << "," << sg.max_i0_q12_int << ","
               << sg.max_i0_q12_in_maxq << "," << sg.max_q12 << "," << sg.max_i1 << ","
               << sg.esurf.ring.value() << "," << sg.esurf.qt08.value() << "," << sg.esurf.q12.value() << "," << sg.esurf.iso5.value() << ","
               << sg.i0_ring_frac_sum / no << "," << sg.i0_qt08_frac_sum / no << "," << sg.i0_q12_frac_sum / no << ","
               << sg.iso5_frac_sum / no << "," << sg.q12_frac_sum / no << ","
               << dt_rel(sg.t_c0_q12_ge1, sg.t_i1_ge10) << "," << dt_rel(sg.t_c0_q12_ge2, sg.t_i1_ge10) << ","
               << dt_rel(sg.t_c0_qt08_ge4, sg.t_i1_ge10) << "," << dt_rel(sg.t_c0_4a_ge2, sg.t_i1_ge10) << ","
               << rc.n_Ic_end << "," << rc.n_Ih_end << "," << rc.n_Q12_end << "\n";
            t_tot += rc.t_end_ps; v_tot += rc.vol_avg;
            if (rc.nucleated) ++n_nuc;
            if (is_bg ? (!rc.nucleated) : (rc.nucleated != 0)) {
                ++n_eval;
                if (sg.max_c0_q12 >= 1) f_q12_1 += 1;
                if (sg.max_c0_q12 >= 2) f_q12_2 += 1;
                if (sg.max_c0_q12_pre >= 1) f_q12_1p += 1;
                if (sg.max_c0_qt08 >= 6) f_qt8_6 += 1;
                if (sg.max_c0_4a >= 2) f_4a_2 += 1;
                totals.add_segment(sg.esurf);
            }
        }
        double V_m3 = (v_tot / n_runs) * 1e-30, t_s = t_tot * 1e-12;
        double J = (n_nuc > 0 && t_s > 0) ? (n_nuc / (V_m3 * t_s)) : 0.0;
        std::printf("%s %s N=%d T=%.1f nuc=%d/%d J=%.2e m^-3 s^-1 | eval=%d I0_Q12>=1:%.2f >=2:%.2f pre>=1:%.2f | qt08>=6:%.2f 4a>=2:%.2f | Esurf(ring=%.2f qt08=%.2f Q12=%.2f iso5=%.2f)\n",
                    is_bg ? "BG" : "NUCL", model.c_str(), N_box, T, n_nuc, n_runs, J, n_eval,
                    n_eval ? f_q12_1 / n_eval : 0, n_eval ? f_q12_2 / n_eval : 0, n_eval ? f_q12_1p / n_eval : 0,
                    n_eval ? f_qt8_6 / n_eval : 0, n_eval ? f_4a_2 / n_eval : 0,
                    totals.ring.value(), totals.qt08.value(), totals.q12.value(), totals.iso5.value());
        return 0;
    }

    if (mode == "ffs") {
        // Discrete, velocity-refreshed forward-flux trials up to a user-chosen last milestone.
        // Interfaces: lams[0] = basin A ceiling, lams[1]..lams[K] = progressive milestones (lams[K] = basin B).
        auto lams = parse_int_list(lam_str);
        auto fshots = parse_int_list(shots_str);
        int K = (int)lams.size() - 1;
        if (K < 2 || (int)fshots.size() < K - 1) {
            std::fprintf(stderr, "FATAL: need >=3 lambdas and K-1 fshots\n"); return 1;
        }
        std::string ffs_dir = out_pref + "_snaps";
        std::filesystem::create_directories(ffs_dir);
        int lamA = lams[0], lam1 = lams[1], lamB = lams[K];
        auto get_op = [&](const StructStats &st) { return (rc_name == "q12") ? st.n_Q12_max : st.n_I1_max; };

        struct PoolItem {
            SimBox box;
            int parent_idx = -1;
            int root_idx = -1;
            int stage = 0;
            double t_cum_ps = 0.0;
            SegStats seg_self;
            std::string snap_path;
            int n_I1_max = 0, n_Ic_max = 0, n_Ih_max = 0, n_I1_surf = 0, n_shell_I1 = 0, n_Q12_max = 0;
            int n_i0_ring_int = 0, n_i0_qt08_int = 0, n_i0_4a_int = 0, n_i0_q12_int = 0, n_c0_q12_max = 0, n_c0_ring_max = 0;
        };

        // Stage 0 collects forward crossings after re-entry into the low-Q12 (or I1) basin.
        std::vector<PoolItem> pool1;
        std::vector<SegStats> bg_segs; // intervals ending at a return to A after at least 10 ps
        double tot_A_ps = 0.0, vol_sum = 0.0;
        int vol_cnt = 0;

        int per_worker_steps = ffs_n0_max_steps;
        int n_w = std::max(1, n_runs);
        std::vector<std::vector<PoolItem>> w_hits(n_w);
        std::vector<std::vector<SegStats>> w_bgs(n_w);
        std::vector<double> w_tA(n_w, 0.0), w_vsum(n_w, 0.0);
        std::vector<int> w_vcnt(n_w, 0);

        #pragma omp parallel for schedule(dynamic, 1)
        for (int iw = 0; iw < n_w; ++iw) {
            XorShift64 rng(seed + 1000003ULL * (uint64_t)(iw + 1));
            SimBox b; b.model = model;
            b.init_liquid_grid(N_box, rng);
            b.init_velocities(360.0, rng); b.compute_forces(true);
            for (int s = 0; s < 1500; ++s) b.step_md(dt, 360.0, P, npt, rng, tau_T, tau_P);
            b.init_velocities(T, rng); b.compute_forces(true);
            for (int s = 0; s < eq_steps; ++s) b.step_md(dt, T, P, npt, rng, tau_T, tau_P);

            bool in_A = false, armed = false;
            SegStats cur_seg;
            double seg_t0 = 0.0;
            for (int s = 1; s <= per_worker_steps; ++s) {
                b.step_md(dt, T, P, npt, rng, tau_T, tau_P);
                if (s % stride != 0) continue;
                if (audit && s % 10000 == 0)
                    std::fprintf(stderr, "source %d: %d steps, %zu crossings, %zu backgrounds\n",
                                 iw, s, w_hits[iw].size(), w_bgs[iw].size());
                w_vsum[iw] += b.Lx * b.Ly * b.Lz; ++w_vcnt[iw];
                auto st = analyze_ice_structures(b, r_hb, 8, qtet_min, true, q12_min);
                int op = get_op(st);
                double t_ps = s * dt;
                if (!armed) {
                    if (op <= lamA) { armed = true; in_A = true; cur_seg = SegStats{}; seg_t0 = t_ps; cur_seg.update(st, b.N, 0.0, lamB, audit); }
                    continue;
                }
                // Accumulate exact h_A dwell time (all steps from arming in A until crossing lam1)
                if (armed) w_tA[iw] += stride * dt;
                cur_seg.update(st, b.N, t_ps - seg_t0, lamB, audit);
                if (op >= lam1) {
                    // Forward crossing from A -> lam1! Save snapshot & crossing stats!
                    PoolItem it;
                    it.box = b;
                    it.stage = 1;
                    it.t_cum_ps = t_ps - seg_t0;
                    it.seg_self = cur_seg;
                    it.n_I1_max = st.n_I1_max; it.n_Ic_max = st.n_Ic_in_max; it.n_Ih_max = st.n_Ih_in_max;
                    it.n_I1_surf = st.n_I1_surf; it.n_shell_I1 = st.n_shell_I1; it.n_Q12_max = st.n_Q12_max;
                    it.n_i0_ring_int = st.n_I0_ring_int; it.n_i0_qt08_int = st.n_I0_qt08_int;
                    it.n_i0_4a_int = st.n_I0_4a_int; it.n_i0_q12_int = st.n_I0_Q12_int;
                    it.n_c0_q12_max = st.n_c0_Q12_max; it.n_c0_ring_max = st.n_c0_ring_max;
                    w_hits[iw].push_back(std::move(it));
                    // Wait until re-entry into A before arming next crossing
                    armed = false; in_A = false;
                    // Check global stop softly
                    int tot_h = 0;
                    #pragma omp critical
                    { tot_h = (int)w_hits[iw].size(); }
                    (void)tot_h;
                } else if (op <= lamA) {
                    if (!in_A) { in_A = true; }
                    // Flush completed A-basin fluctuation segment every ~10 ps for matched null control!
                    if (t_ps - seg_t0 >= 10.0) {
                        w_bgs[iw].push_back(cur_seg);
                        cur_seg = SegStats{}; seg_t0 = t_ps;
                    }
                } else {
                    in_A = false;
                }
            }
        }
        int next_id = 0;
        for (int iw = 0; iw < n_w; ++iw) {
            tot_A_ps += w_tA[iw]; vol_sum += w_vsum[iw]; vol_cnt += w_vcnt[iw];
            for (auto &it : w_hits[iw]) {
                it.root_idx = next_id++;
                pool1.push_back(std::move(it));
            }
            for (auto &bg : w_bgs[iw]) bg_segs.push_back(bg);
        }
        // Keep the total number of first crossings separate from the size of the pool.
        int N0_tot = (int)pool1.size();
        double V_avg_A3 = (vol_cnt > 0) ? (vol_sum / vol_cnt) : (30.0 * 30.0 * 30.0);
        double Phi0 = (N0_tot > 0 && tot_A_ps > 0) ? (N0_tot / (V_avg_A3 * 1e-30 * tot_A_ps * 1e-12)) : 0.0;
        std::printf("FFS_S0 %s rc=%s N=%d T=%.1f lamA=%d lam1=%d: N0=%d tA=%.1f ps V=%.1f A^3 Phi0=%.3e m^-3 s^-1 bg_segs=%zu\n",
                    model.c_str(), rc_name.c_str(), N_box, T, lamA, lam1, N0_tot, tot_A_ps, V_avg_A3, Phi0, bg_segs.size());
        std::fflush(stdout);
        // Save Stage-0 background segments CSV
        {
            std::ofstream fbg(out_pref + "_bg_segs.csv");
            fbg << "n_obs,max_c0_ring,max_c0_qt08,max_c0_4a,max_c0_q12,max_q12,max_i1,f_i0_ring,f_i0_qt08,f_i0_q12,f_iso5,f_q12\n";
            std::ofstream fab;
            if (audit) {
                fab.open(out_pref + "_bg_frames.csv");
                fab << "segment,obs";
                SurfaceFrame::header(fab);
                fab << "\n";
            }
            for (size_t k = 0; k < bg_segs.size(); ++k) {
                const auto &bg = bg_segs[k];
                if (audit) {
                    for (size_t i = 0; i < bg.frames.size(); ++i) {
                        fab << k << "," << i;
                        bg.frames[i].write(fab);
                        fab << "\n";
                    }
                }
                double no = std::max(1, bg.n_obs);
                fbg << bg.n_obs << "," << bg.max_c0_ring << "," << bg.max_c0_qt08 << "," << bg.max_c0_4a << "," << bg.max_c0_q12 << ","
                    << bg.max_q12 << "," << bg.max_i1 << "," << bg.i0_ring_frac_sum / no << "," << bg.i0_qt08_frac_sum / no << ","
                    << bg.i0_q12_frac_sum / no << "," << bg.iso5_frac_sum / no << "," << bg.q12_frac_sum / no << "\n";
            }
        }
        if (N0_tot == 0) {
            std::printf("FFS ABORT: zero A->lam1 crossings; increase n0steps or lower lam1.\n");
            return 0;
        }
        if ((int)pool1.size() > ffs_M0) {
            XorShift64 shuf(seed + 999991ULL);
            for (int i = (int)pool1.size() - 1; i > 0; --i) {
                int j = (int)(shuf.next() % (uint64_t)(i + 1));
                std::swap(pool1[i], pool1[j]);
            }
            pool1.resize(ffs_M0);
        }

        // Save pool history across all stages for exact lineage backtracking
        std::vector<std::vector<PoolItem>> pools(K + 1);
        pools[1] = std::move(pool1);

        // Save stage-1 crossing segments and the subsequent trials, including failures.
        std::ofstream fa;
        if (audit) {
            fa.open(out_pref + "_frames.csv");
            if (!fa) throw std::runtime_error("cannot write frames");
            fa << "stage,trial,root,obs";
            SurfaceFrame::header(fa);
            fa << "\n";
        }
        std::ofstream fs1(out_pref + "_stage_stats.csv");
        fs1 << std::setprecision(15);
        fs1 << "stage,succ,parent,root,t_ps,n_obs,max_c0_ring,max_c0_ring_nonI1,max_c0_qt08,max_c0_4a,max_c0_q12,"
               "max_c0_ring_pre,max_c0_qt08_pre,max_c0_4a_pre,max_c0_q12_pre,max_c0_q12_i1eq0,"
               "max_i0_ring_int,max_i0_qt08_int,max_i0_4a_int,max_i0_q12_int,max_i0_q12_in_maxq,"
               "esurf_ring,esurf_qt08,esurf_q12,esurf_iso5,n_esurf_obs,"
               "n_esurf_ring,n_esurf_qt08,n_esurf_q12,n_esurf_iso5\n";
        std::ofstream fsnap(out_pref + "_snaps.csv");
        fsnap << "path,stage,n_I1_max,n_Ic_max,n_Ih_max,n_I1_surf,n_shell_I1,n_Q12_max,"
                 "n_i0_ring_int,n_i0_qt08_int,n_i0_4a_int,n_i0_q12_int,n_c0_q12_max,n_c0_ring_max\n";

        auto write_seg = [&](int stg, int trial, int succ, int par, int rt, double tps, const SegStats &sg) {
            fs1 << stg << "," << succ << "," << par << "," << rt << "," << tps << "," << sg.n_obs << ","
                << sg.max_c0_ring << "," << sg.max_c0_ring_nonI1 << "," << sg.max_c0_qt08 << "," << sg.max_c0_4a << "," << sg.max_c0_q12 << ","
                << sg.max_c0_ring_pre << "," << sg.max_c0_qt08_pre << "," << sg.max_c0_4a_pre << "," << sg.max_c0_q12_pre << "," << sg.max_c0_q12_i1eq0 << ","
                << sg.max_i0_ring_int << "," << sg.max_i0_qt08_int << "," << sg.max_i0_4a_int << "," << sg.max_i0_q12_int << ","
                << sg.max_i0_q12_in_maxq << ","
                << sg.esurf.ring.value() << "," << sg.esurf.qt08.value() << "," << sg.esurf.q12.value() << "," << sg.esurf.iso5.value() << ","
                << sg.n_esurf_obs << "," << sg.esurf.ring.n << "," << sg.esurf.qt08.n
                << "," << sg.esurf.q12.n << "," << sg.esurf.iso5.n << "\n";
            if (audit) {
                for (size_t i = 0; i < sg.frames.size(); ++i) {
                    fa << stg << "," << trial << "," << rt << "," << i;
                    sg.frames[i].write(fa);
                    fa << "\n";
                }
            }
        };
        for (size_t i = 0; i < pools[1].size(); ++i) {
            write_seg(1, int(i), 1, -1, pools[1][i].root_idx, pools[1][i].t_cum_ps, pools[1][i].seg_self);
        }

        fs1.flush(); fa.flush();
        double J_cum = Phi0;
        double rel_var = (N0_tot > 0) ? (1.0 / N0_tot) : 0.0;
        for (int k = 1; k < K; ++k) {
            int lam_next = lams[k + 1];
            int nsh = fshots[k - 1];
            int psz = (int)pools[k].size();
            if (psz == 0) { std::printf("FFS ABORT at stage %d: empty pool\n", k); break; }

            struct ShotOut { int succ = 0, par = 0, rt = 0; double t_ps = 0.0; SegStats seg; PoolItem item; };
            std::vector<ShotOut> outs(nsh);

            #pragma omp parallel for schedule(dynamic, 1)
            for (int sh = 0; sh < nsh; ++sh) {
                XorShift64 rng(seed + 100000007ULL * (uint64_t)k + 7919ULL * (uint64_t)(sh + 1));
                int pid = (int)(rng.next() % (uint64_t)psz);
                const PoolItem &par = pools[k][pid];
                SimBox b = par.box;
                b.init_velocities(T, rng);
                b.compute_forces(true);
                SegStats sg;
                int succ = 0; double t_ps = 0.0;
                for (int s = 1; s <= ffs_max_seg; ++s) {
                    b.step_md(dt, T, P, npt, rng, tau_T, tau_P);
                    if (s % stride != 0) continue;
                    t_ps = s * dt;
                    auto st = analyze_ice_structures(b, r_hb, 8, qtet_min, true, q12_min);
                    sg.update(st, b.N, t_ps, lamB, audit);
                    int op = get_op(st);
                    if (op >= lam_next) {
                        succ = 1;
                        outs[sh].item.box = b;
                        outs[sh].item.parent_idx = pid;
                        outs[sh].item.root_idx = par.root_idx;
                        outs[sh].item.stage = k + 1;
                        outs[sh].item.t_cum_ps = par.t_cum_ps + t_ps;
                        outs[sh].item.seg_self = sg;
                        outs[sh].item.n_I1_max = st.n_I1_max; outs[sh].item.n_Ic_max = st.n_Ic_in_max; outs[sh].item.n_Ih_max = st.n_Ih_in_max;
                        outs[sh].item.n_I1_surf = st.n_I1_surf; outs[sh].item.n_shell_I1 = st.n_shell_I1; outs[sh].item.n_Q12_max = st.n_Q12_max;
                        outs[sh].item.n_i0_ring_int = st.n_I0_ring_int; outs[sh].item.n_i0_qt08_int = st.n_I0_qt08_int;
                        outs[sh].item.n_i0_4a_int = st.n_I0_4a_int; outs[sh].item.n_i0_q12_int = st.n_I0_Q12_int;
                        outs[sh].item.n_c0_q12_max = st.n_c0_Q12_max; outs[sh].item.n_c0_ring_max = st.n_c0_ring_max;
                        break;
                    }
                    if (op <= lamA) { succ = 0; break; }
                }
                outs[sh].succ = succ; outs[sh].par = pid; outs[sh].rt = par.root_idx;
                outs[sh].t_ps = t_ps; outs[sh].seg = sg;
            }
            int nsuc = 0, nfail = 0;
            for (int sh = 0; sh < nsh; ++sh) {
                write_seg(k + 1, sh, outs[sh].succ, outs[sh].par, outs[sh].rt, outs[sh].t_ps, outs[sh].seg);
                if (outs[sh].succ) {
                    // Save up to 40 snapshots per intermediate stage (for committor shooting!)
                    if (nsuc < 40 && lams[k + 1] >= 10 && lams[k + 1] <= 60) {
                        std::string fn = ffs_dir + "/s" + std::to_string(k + 1) + "_" + std::to_string(nsuc) + ".xyz";
                        outs[sh].item.box.save_xyz_box(fn);
                        const auto &it = outs[sh].item;
                        fsnap << fn << "," << (k + 1) << "," << it.n_I1_max << "," << it.n_Ic_max << "," << it.n_Ih_max << ","
                              << it.n_I1_surf << "," << it.n_shell_I1 << "," << it.n_Q12_max << ","
                              << it.n_i0_ring_int << "," << it.n_i0_qt08_int << "," << it.n_i0_4a_int << ","
                              << it.n_i0_q12_int << "," << it.n_c0_q12_max << "," << it.n_c0_ring_max << "\n";
                    }
                    pools[k + 1].push_back(std::move(outs[sh].item));
                    ++nsuc;
                } else {
                    ++nfail;
                }
            }
            double pk = (double)nsuc / nsh;
            J_cum *= pk;
            if (nsuc > 0) rel_var += (1.0 - pk) / (nsh * pk);
            std::printf("FFS_S%d %s lam=%d->%d: succ=%d/%d P=%.4f (cum J=%.3e m^-3 s^-1)\n",
                        k, model.c_str(), lams[k], lam_next, nsuc, nsh, pk, J_cum);
            std::fflush(stdout); fs1.flush(); fsnap.flush(); fa.flush();
            if (nsuc == 0) break;
        }

        // Trace lineages to the last requested Q12 or I1 milestone only.
        std::ofstream fpath(out_pref + "_paths.csv");
        fpath << "path_id,root_id,t_tot_ps,"
                 "max_c0_ring,max_c0_ring_nonI1,max_c0_qt08,max_c0_4a,max_c0_q12,"
                 "max_c0_ring_pre,max_c0_qt08_pre,max_c0_4a_pre,max_c0_q12_pre,max_c0_q12_i1eq0,"
                 "max_i0_ring_int,max_i0_qt08_int,max_i0_4a_int,max_i0_q12_int,max_i0_q12_in_maxq,"
                 "esurf_ring,esurf_qt08,esurf_q12,esurf_iso5,dt_q12_1_i10,n_Ic_end,n_Ih_end\n";
        int np = (int)pools[K].size();
        int c_q12_1 = 0, c_q12_2 = 0, c_q12_1p = 0, c_qt8_6 = 0, c_4a_2 = 0;
        SurfaceMeans totals;
        for (int p = 0; p < np; ++p) {
            SegStats full;
            std::vector<std::pair<int, int>> chain;
            int idx = p;
            for (int stg = K; stg >= 1; --stg) {
                chain.push_back({stg, idx});
                idx = pools[stg][idx].parent_idx;
            }
            double t_off = 0.0;
            for (auto it = chain.rbegin(); it != chain.rend(); ++it) {
                const auto &pi = pools[it->first][it->second];
                full.merge_from(pi.seg_self, t_off);
                t_off = pi.t_cum_ps;
            }
            double dt_rel = (full.t_c0_q12_ge1 >= 0 && full.t_i1_ge10 >= 0) ? (full.t_c0_q12_ge1 - full.t_i1_ge10) : 1e9;
            fpath << p << "," << pools[K][p].root_idx << "," << pools[K][p].t_cum_ps << ","
                  << full.max_c0_ring << "," << full.max_c0_ring_nonI1 << "," << full.max_c0_qt08 << "," << full.max_c0_4a << "," << full.max_c0_q12 << ","
                  << full.max_c0_ring_pre << "," << full.max_c0_qt08_pre << "," << full.max_c0_4a_pre << "," << full.max_c0_q12_pre << "," << full.max_c0_q12_i1eq0 << ","
                  << full.max_i0_ring_int << "," << full.max_i0_qt08_int << "," << full.max_i0_4a_int << "," << full.max_i0_q12_int << ","
                  << full.max_i0_q12_in_maxq << ","
                  << full.esurf.ring.value() << "," << full.esurf.qt08.value() << ","
                  << full.esurf.q12.value() << "," << full.esurf.iso5.value() << ","
                  << dt_rel << "," << pools[K][p].n_Ic_max << "," << pools[K][p].n_Ih_max << "\n";
            if (full.max_c0_q12 >= 1) ++c_q12_1;
            if (full.max_c0_q12 >= 2) ++c_q12_2;
            if (full.max_c0_q12_pre >= 1) ++c_q12_1p;
            if (full.max_c0_qt08 >= 6) ++c_qt8_6;
            if (full.max_c0_4a >= 2) ++c_4a_2;
            totals.add_segment(full.esurf);
        }
        std::printf("FFS_DONE %s N=%d T=%.1f J=%.3e m^-3 s^-1 (rel_se=%.2f) | paths=%d | "
                    "I0_Q12>=1:%.2f >=2:%.2f pre>=1:%.2f | qt08>=6:%.2f 4a>=2:%.2f | Esurf(ring=%.2f qt08=%.2f Q12=%.2f iso5=%.2f)\n",
                    model.c_str(), N_box, T, J_cum, std::sqrt(rel_var), np,
                    np ? (double)c_q12_1 / np : 0, np ? (double)c_q12_2 / np : 0, np ? (double)c_q12_1p / np : 0,
                    np ? (double)c_qt8_6 / np : 0, np ? (double)c_4a_2 / np : 0,
                    totals.ring.value(), totals.qt08.value(), totals.q12.value(), totals.iso5.value());
        return 0;
    }

    if (mode == "ffs_from") {
        // Continue FFS stages from a saved snapshot list CSV (1st col = path)
        auto lams = parse_int_list(lam_str);
        auto fshots = parse_int_list(shots_str);
        int K = (int)lams.size() - 1;
        if (K < 2 || (int)fshots.size() < K - 1) { std::fprintf(stderr, "FATAL: bad lams/fshots\n"); return 1; }
        int lamA = lams[0], lamB = lams[K];
        auto get_op = [&](const StructStats &st) { return (rc_name == "q12") ? st.n_Q12_max : st.n_I1_max; };
        std::ifstream fl(cfg_file);
        std::string hdr; std::getline(fl, hdr);
        std::vector<SimBox> cur_pool;
        std::string ln;
        while (std::getline(fl, ln)) {
            if (ln.empty()) continue;
            std::string p = ln.substr(0, ln.find(','));
            SimBox b; b.model = model; b.load_xyz_box(p);
            cur_pool.push_back(std::move(b));
        }
        std::printf("FFS_FROM %s rc=%s T=%.1f loaded=%zu lams=%s\n", model.c_str(), rc_name.c_str(), T, cur_pool.size(), lam_str.c_str());
        std::fflush(stdout);
        std::ofstream fo(out_pref + "_cont.csv");
        fo << "stage,succ,t_ps,max_c0_ring,max_c0_qt08,max_c0_4a,max_c0_q12,max_i0_ring_int,max_i0_qt08_int,max_i0_q12_int,max_i0_q12_in_maxq,esurf_ring,esurf_qt08,esurf_iso5,n_esurf_obs,n_Ic_end,n_Ih_end\n";
        double P_tot = 1.0;
        for (int k = 1; k < K; ++k) {
            int lam_next = lams[k + 1], nsh = fshots[k - 1], psz = (int)cur_pool.size();
            if (psz == 0) break;
            struct SO { int succ = 0, nIc = 0, nIh = 0; double t_ps = 0.0; SegStats seg; SimBox box; };
            std::vector<SO> outs(nsh);
            #pragma omp parallel for schedule(dynamic, 1)
            for (int sh = 0; sh < nsh; ++sh) {
                XorShift64 rng(seed + 100000007ULL * (uint64_t)k + 7919ULL * (uint64_t)(sh + 1));
                SimBox b = cur_pool[rng.next() % (uint64_t)psz];
                b.init_velocities(T, rng); b.compute_forces(true);
                SegStats sg; int succ = 0; double t_ps = 0.0;
                for (int s = 1; s <= ffs_max_seg; ++s) {
                    b.step_md(dt, T, P, npt, rng, tau_T, tau_P);
                    if (s % stride != 0) continue;
                    t_ps = s * dt;
                    auto st = analyze_ice_structures(b, r_hb, 8, qtet_min, true, q12_min);
                    sg.update(st, b.N, t_ps, lamB, audit);
                    int op = get_op(st);
                    if (op >= lam_next) { succ = 1; outs[sh].nIc = st.n_Ic; outs[sh].nIh = st.n_Ih; outs[sh].box = std::move(b); break; }
                    if (op <= lamA) { succ = 0; break; }
                }
                outs[sh].succ = succ; outs[sh].t_ps = t_ps; outs[sh].seg = sg;
            }
            std::vector<SimBox> next_pool;
            int nsuc = 0;
            for (int sh = 0; sh < nsh; ++sh) {
                const auto &sg = outs[sh].seg;
                fo << (k + 1) << "," << outs[sh].succ << "," << outs[sh].t_ps << ","
                   << sg.max_c0_ring << "," << sg.max_c0_qt08 << "," << sg.max_c0_4a << "," << sg.max_c0_q12 << ","
                   << sg.max_i0_ring_int << "," << sg.max_i0_qt08_int << "," << sg.max_i0_q12_int << "," << sg.max_i0_q12_in_maxq << ","
                   << sg.esurf.ring.value() << "," << sg.esurf.qt08.value() << "," << sg.esurf.iso5.value() << ","
                   << sg.n_esurf_obs << "," << outs[sh].nIc << "," << outs[sh].nIh << "\n";
                if (outs[sh].succ) { next_pool.push_back(std::move(outs[sh].box)); ++nsuc; }
            }
            double pk = (double)nsuc / nsh; P_tot *= pk;
            std::printf("FFS_CS%d %s lam=%d->%d: succ=%d/%d P=%.4f (P_tot=%.4f)\n",
                        k, model.c_str(), lams[k], lam_next, nsuc, nsh, pk, P_tot);
            std::fflush(stdout); fo.flush();
            cur_pool = std::move(next_pool);
        }
        return 0;
    }

    if (mode == "shoot") {
        // Accepts 1-column path CSV (or full snaps CSV; reads 1st column as path and computes exact StructStats on b0!)
        std::ifstream fs(cfg_file);
        std::string hdr; std::getline(fs, hdr);
        std::vector<std::string> paths;
        std::string ln;
        while (std::getline(fs, ln)) {
            if (ln.empty()) continue;
            paths.push_back(ln.substr(0, ln.find(',')));
        }
        std::vector<StructStats> init_st(paths.size());
        std::vector<std::array<int, 3>> res(paths.size());
        std::ofstream fo(out_pref + "_committor.csv");
        fo << "path,n_I1,n_Ic,n_Ih,n_I1_surf,n_shell_I1,n_Q12_max,"
              "n_i0_ring_int,n_i0_qt08_int,n_i0_4a_int,n_i0_q12_int,n_i0_q12_in_maxq,"
              "n_c0_q12_max,n_c0_ring_max,toB,toA,undec,pB,pB_se\n";
        fo.flush();
        auto get_op = [&](const StructStats &st) { return (rc_name == "q12") ? st.n_Q12_max : st.n_I1_max; };
        #pragma omp parallel for schedule(dynamic, 1)
        for (size_t k = 0; k < paths.size(); ++k) {
            SimBox b0; b0.model = model; b0.load_xyz_box(paths[k]);
            init_st[k] = analyze_ice_structures(b0, r_hb, 8, qtet_min, true, q12_min);
            int toB = 0, toA = 0, undec = 0;
            for (int sh = 0; sh < n_shots; ++sh) {
                XorShift64 rng(seed + 1000003ULL * (k + 1) + 7919ULL * (sh + 1));
                SimBox b = b0;
                b.init_velocities(T, rng);
                b.compute_forces(true);
                bool done = false;
                for (int s = 1; s <= n_steps; ++s) {
                    b.step_md(dt, T, P, npt, rng, tau_T, tau_P);
                    if (s % stride == 0) {
                        auto st = analyze_ice_structures(b, r_hb, 8, qtet_min, (rc_name == "q12"), q12_min);
                        int op = get_op(st);
                        if (op >= i1_B) { ++toB; done = true; break; }
                        if (op <= i1_A) { ++toA; done = true; break; }
                    }
                }
                if (!done) ++undec;
            }
            res[k] = {toB, toA, undec};
            int td = toB + toA;
            double pb = td > 0 ? (double)toB / td : 0.0;
            double se = td > 0 ? std::sqrt(pb * (1.0 - pb) / td) : 0.0;
            const auto &st = init_st[k];
            #pragma omp critical
            {
                fo << paths[k] << "," << st.n_I1_max << "," << st.n_Ic_in_max << "," << st.n_Ih_in_max << ","
                   << st.n_I1_surf << "," << st.n_shell_I1 << "," << st.n_Q12_max << ","
                   << st.n_I0_ring_int << "," << st.n_I0_qt08_int << "," << st.n_I0_4a_int << ","
                   << st.n_I0_Q12_int << "," << st.n_I0_Q12_in_maxQ12 << ","
                   << st.n_c0_Q12_max << "," << st.n_c0_ring_max << ","
                   << toB << "," << toA << "," << undec << "," << pb << "," << se << "\n";
                fo.flush();
                std::printf("  SNAP %zu/%zu %s Q12=%d I1=%d inQ12=%d qt8int=%d -> toB=%d toA=%d undec=%d pB=%.3f\n",
                            k + 1, paths.size(), paths[k].c_str(), st.n_Q12_max, st.n_I1_max,
                            st.n_I0_Q12_in_maxQ12, st.n_I0_qt08_int, toB, toA, undec, pb);
                std::fflush(stdout);
            }
        }
        std::printf("SHOOT %s done %zu snaps x %d shots -> %s_committor.csv\n",
                    model.c_str(), paths.size(), n_shots, out_pref.c_str());
        std::fflush(stdout);
        return 0;
    }

    return 1;
}

#endif // ICE0_LIBRARY
