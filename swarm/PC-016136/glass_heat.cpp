// glass_heat.cpp — Single-threaded 2D polydisperse soft-disk MD + hybrid swap-MC
// Model: Berthier et al., Nat. Commun. 10, 1508 (2019); Herrero et al., PNAS 120, e2220824120 (2023)
//
// Compile: g++ -O3 -march=native -std=c++17 glass_heat.cpp -o glass_heat -lm
// Note: Set OMP_NUM_THREADS=1 (pure single-threaded C++, no OpenMP).

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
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

static constexpr double PI = 3.14159265358979323846;
static constexpr double SIGMA_MAX = 1.62;
static constexpr double SIGMA_MIN = 0.45 * SIGMA_MAX; // 0.729
static constexpr double EPS_NA = 0.2;
static constexpr double RC_FAC = 1.25;
static constexpr double RC_FAC2 = RC_FAC * RC_FAC;
static constexpr double RC2_INV = 1.0 / RC_FAC2;
static constexpr double RC12_INV = RC2_INV * RC2_INV * RC2_INV * RC2_INV * RC2_INV * RC2_INV;
static constexpr double C0 = -28.0 * RC12_INV;
static constexpr double C2 = 48.0 * RC12_INV * RC2_INV;
static constexpr double C4 = -21.0 * RC12_INV * RC2_INV * RC2_INV;
static constexpr double MAX_CUT = RC_FAC * SIGMA_MAX; // 2.025
static constexpr double NB_BOND_FAC = 1.35;           // first minimum of g(r/sigma_ij), Herrero 2023
static constexpr double MAX_BOND_CUT = NB_BOND_FAC * SIGMA_MAX; // 2.187

inline double sigma_ij(double si, double sj) {
    return 0.5 * (si + sj) * (1.0 - EPS_NA * std::abs(si - sj));
}

inline double wrap_delta(double d, double L, double hL) {
    if (d > hL) d -= L;
    else if (d < -hL) d += L;
    return d;
}

inline double wrap_pos(double r, double L) {
    if (r >= L) { r -= L; if (r >= L) r = std::fmod(r, L); }
    else if (r < 0.0) { r += L; if (r < 0.0) { r = std::fmod(r, L); if (r < 0.0) r += L; } }
    return r;
}

struct ConfigIO {
    int N = 0;
    double L = 0.0;
    double T = 0.0;
    double P = 0.0;
    std::vector<double> x, y, vx, vy, sig;
};

static bool save_config(const std::string &path, const ConfigIO &c) {
    std::ofstream out(path, std::ios::binary);
    if (!out) return false;
    uint32_t magic = 0x50443244; // "PD2D"
    out.write((char *)&magic, 4);
    out.write((char *)&c.N, 4);
    out.write((char *)&c.L, 8);
    out.write((char *)&c.T, 8);
    out.write((char *)&c.P, 8);
    out.write((char *)c.x.data(), 8 * c.N);
    out.write((char *)c.y.data(), 8 * c.N);
    out.write((char *)c.vx.data(), 8 * c.N);
    out.write((char *)c.vy.data(), 8 * c.N);
    out.write((char *)c.sig.data(), 8 * c.N);
    return out.good();
}

static bool load_config(const std::string &path, ConfigIO &c) {
    std::ifstream in(path, std::ios::binary);
    if (!in) return false;
    uint32_t magic = 0;
    in.read((char *)&magic, 4);
    if (magic != 0x50443244) return false;
    in.read((char *)&c.N, 4);
    in.read((char *)&c.L, 8);
    in.read((char *)&c.T, 8);
    in.read((char *)&c.P, 8);
    c.x.resize(c.N); c.y.resize(c.N);
    c.vx.resize(c.N); c.vy.resize(c.N);
    c.sig.resize(c.N);
    in.read((char *)c.x.data(), 8 * c.N);
    in.read((char *)c.y.data(), 8 * c.N);
    in.read((char *)c.vx.data(), 8 * c.N);
    in.read((char *)c.vy.data(), 8 * c.N);
    in.read((char *)c.sig.data(), 8 * c.N);
    return in.good();
}

struct Sim {
    int N = 0;
    double L = 0.0;
    std::vector<double> x, y, vx, vy, fx, fy, sig;
    // Reference positions (unwrapped for displacement/F_s if needed)
    std::vector<double> x_ref, y_ref, ux, uy; // unwrapped coords relative to init
    // Cell list
    int nx = 0, ny = 0, ncells = 0;
    double inv_cs = 0.0;
    std::vector<int> head, next;
    // Verlet neighbor list (half-shell: j > i or ordered in cell scan)
    double skin = 0.40;
    double L_at_build = 0.0;
    std::vector<double> xb, yb;
    std::vector<int> nb_off, nb_j;
    int nb_builds = 0;
    // Thermodynamic accumulators
    double pe = 0.0, vir = 0.0; // vir = sum_{i<j} r_ij . F_ij; P = (KE + 0.5*vir) / L^2 in 2D
    // Thermostat / barostat states (MTK 2D)
    double xi = 0.0, v_xi = 0.0;
    double eps = 0.0, v_eps = 0.0;
    double xi_p = 0.0, v_xi_p = 0.0;
    std::mt19937_64 rng;

    Sim(int N_, double rho, uint64_t seed, bool norm_sig_mean = false) : N(N_), rng(seed) {
        L = std::sqrt(N / rho);
        alloc();
        double sm2 = 1.0 / (SIGMA_MIN * SIGMA_MIN);
        double sM2 = 1.0 / (SIGMA_MAX * SIGMA_MAX);
        std::uniform_real_distribution<double> uni(0.0, 1.0);
        double smean = 0.0;
        for (int i = 0; i < N; ++i) {
            double u = uni(rng);
            sig[i] = 1.0 / std::sqrt(sm2 - u * (sm2 - sM2));
            smean += sig[i];
        }
        smean /= N;
        if (norm_sig_mean) {
            for (int i = 0; i < N; ++i) sig[i] /= smean;
        }
        int side = (int)std::ceil(std::sqrt((double)N));
        double sp = L / side;
        for (int i = 0; i < N; ++i) {
            int ix = i % side, iy = i / side;
            x[i] = wrap_pos((ix + 0.5 + 0.05 * (uni(rng) - 0.5)) * sp, L);
            y[i] = wrap_pos((iy + 0.5 + 0.05 * (uni(rng) - 0.5)) * sp, L);
        }
        reset_unwrapped();
        build_verlet();
        compute_forces_verlet();
    }

    explicit Sim(const ConfigIO &c, uint64_t seed) : N(c.N), L(c.L), rng(seed) {
        alloc();
        x = c.x; y = c.y; vx = c.vx; vy = c.vy; sig = c.sig;
        reset_unwrapped();
        build_verlet();
        compute_forces_verlet();
    }

    void alloc() {
        x.assign(N, 0.0); y.assign(N, 0.0);
        vx.assign(N, 0.0); vy.assign(N, 0.0);
        fx.assign(N, 0.0); fy.assign(N, 0.0);
        sig.assign(N, 1.0);
        x_ref.assign(N, 0.0); y_ref.assign(N, 0.0);
        ux.assign(N, 0.0); uy.assign(N, 0.0);
        xb.assign(N, 0.0); yb.assign(N, 0.0);
        next.assign(N, -1);
        nb_off.assign(N + 1, 0);
        nb_j.reserve(N * 12);
    }

    ConfigIO to_config(double T_label, double P_label) const {
        ConfigIO c;
        c.N = N; c.L = L; c.T = T_label; c.P = P_label;
        c.x = x; c.y = y; c.vx = vx; c.vy = vy; c.sig = sig;
        return c;
    }

    void reset_unwrapped() {
        x_ref = x; y_ref = y;
        std::fill(ux.begin(), ux.end(), 0.0);
        std::fill(uy.begin(), uy.end(), 0.0);
    }

    void init_vel(double T) {
        std::normal_distribution<double> g(0.0, std::sqrt(T));
        double px = 0.0, py = 0.0;
        for (int i = 0; i < N; ++i) { vx[i] = g(rng); vy[i] = g(rng); px += vx[i]; py += vy[i]; }
        px /= N; py /= N;
        double ke = 0.0;
        for (int i = 0; i < N; ++i) {
            vx[i] -= px; vy[i] -= py;
            ke += 0.5 * (vx[i] * vx[i] + vy[i] * vy[i]);
        }
        double sc = std::sqrt((N - 1) * T / ke);
        for (int i = 0; i < N; ++i) { vx[i] *= sc; vy[i] *= sc; }
    }

    void zero_com_vel() {
        double px = 0.0, py = 0.0;
        for (int i = 0; i < N; ++i) { px += vx[i]; py += vy[i]; }
        px /= N; py /= N;
        for (int i = 0; i < N; ++i) { vx[i] -= px; vy[i] -= py; }
    }

    double ke() const {
        double k = 0.0;
        for (int i = 0; i < N; ++i) k += 0.5 * (vx[i] * vx[i] + vy[i] * vy[i]);
        return k;
    }

    double pressure() const {
        return (ke() + 0.5 * vir) / (L * L);
    }

    double temp() const {
        return ke() / N;
    }

    void build_cells(double min_cut) {
        int n = std::max(3, (int)std::floor(L / min_cut));
        if (n != nx) {
            nx = ny = n;
            ncells = nx * ny;
            head.assign(ncells, -1);
        } else {
            std::fill(head.begin(), head.end(), -1);
        }
        inv_cs = nx / L;
        for (int i = 0; i < N; ++i) {
            int cx = (int)(x[i] * inv_cs);
            int cy = (int)(y[i] * inv_cs);
            if (cx >= nx) cx = nx - 1; else if (cx < 0) cx = 0;
            if (cy >= ny) cy = ny - 1; else if (cy < 0) cy = 0;
            int c = cy * nx + cx;
            next[i] = head[c];
            head[c] = i;
        }
    }

    void build_verlet() {
        // Store half-list: for each i, all j > i with r < rc_ij + skin
        double max_sig = *std::max_element(sig.begin(), sig.end());
        double r_list_max = RC_FAC * max_sig + skin;
        build_cells(r_list_max);
        // Temporary adjacency using cell list
        // First collect into temporary vector of vectors? Faster: just iterate cells in order
        // For small N (<=65k) with ~12 neighbors/particle, vector<int> per particle or 2-pass is fast
        // Use flat arrays via a per-particle temporary bucket with average capacity
        std::vector<std::vector<int>> tmp(N);
        for (int i = 0; i < N; ++i) tmp[i].reserve(10);
        const double hL = 0.5 * L;
        static const int ox[4] = {1, -1, 0, 1};
        static const int oy[4] = {0, 1, 1, 1};
        for (int cy = 0; cy < ny; ++cy) {
            for (int cx = 0; cx < nx; ++cx) {
                int c = cy * nx + cx;
                for (int i = head[c]; i != -1; i = next[i]) {
                    double xi = x[i], yi = y[i], si = sig[i];
                    for (int j = next[i]; j != -1; j = next[j]) {
                        double dx = wrap_delta(xi - x[j], L, hL);
                        double dy = wrap_delta(yi - y[j], L, hL);
                        double rl = RC_FAC * sigma_ij(si, sig[j]) + skin;
                        if (dx * dx + dy * dy < rl * rl) {
                            int a = i < j ? i : j;
                            int b = i < j ? j : i;
                            tmp[a].push_back(b);
                        }
                    }
                    for (int k = 0; k < 4; ++k) {
                        int ncx = cx + ox[k]; if (ncx < 0) ncx += nx; else if (ncx >= nx) ncx -= nx;
                        int ncy = cy + oy[k]; if (ncy >= ny) ncy -= ny;
                        int nc = ncy * nx + ncx;
                        for (int j = head[nc]; j != -1; j = next[j]) {
                            double dx = wrap_delta(xi - x[j], L, hL);
                            double dy = wrap_delta(yi - y[j], L, hL);
                            double rl = RC_FAC * sigma_ij(si, sig[j]) + skin;
                            if (dx * dx + dy * dy < rl * rl) {
                                int a = i < j ? i : j;
                                int b = i < j ? j : i;
                                tmp[a].push_back(b);
                            }
                        }
                    }
                }
            }
        }
        nb_j.clear();
        nb_off[0] = 0;
        for (int i = 0; i < N; ++i) {
            nb_j.insert(nb_j.end(), tmp[i].begin(), tmp[i].end());
            nb_off[i + 1] = (int)nb_j.size();
        }
        xb = x; yb = y;
        L_at_build = L;
        nb_builds++;
    }

    inline bool need_rebuild() const {
        double dmax_lim = 0.45 * skin;
        double dscale = std::abs(L - L_at_build) / L_at_build;
        // Box shrink makes pairs closer by up to dscale * r_list_max
        double eff_lim = dmax_lim - 0.5 * dscale * (MAX_CUT + skin);
        if (eff_lim <= 0.0) return true;
        double lim2 = eff_lim * eff_lim;
        double hL = 0.5 * L;
        double s = L / L_at_build;
        for (int i = 0; i < N; ++i) {
            double dx = wrap_delta(x[i] - xb[i] * s, L, hL);
            double dy = wrap_delta(y[i] - yb[i] * s, L, hL);
            if (dx * dx + dy * dy > lim2) return true;
        }
        return false;
    }

    void compute_forces_verlet() {
        std::fill(fx.begin(), fx.end(), 0.0);
        std::fill(fy.begin(), fy.end(), 0.0);
        double pe_acc = 0.0, vir_acc = 0.0;
        const double hL = 0.5 * L;
        for (int i = 0; i < N; ++i) {
            double xi = x[i], yi = y[i], si = sig[i];
            double fxi = 0.0, fyi = 0.0;
            int start = nb_off[i], end = nb_off[i + 1];
            for (int idx = start; idx < end; ++idx) {
                int j = nb_j[idx];
                double dx = xi - x[j];
                if (dx > hL) dx -= L; else if (dx < -hL) dx += L;
                double dy = yi - y[j];
                if (dy > hL) dy -= L; else if (dy < -hL) dy += L;
                double sij = 0.5 * (si + sig[j]) * (1.0 - EPS_NA * std::abs(si - sig[j]));
                double rc2 = RC_FAC2 * sij * sij;
                double r2 = dx * dx + dy * dy;
                if (r2 < rc2) {
                    double inv_sij2 = 1.0 / (sij * sij);
                    double x2 = r2 * inv_sij2;
                    double ix2 = 1.0 / x2;
                    double ix6 = ix2 * ix2 * ix2;
                    double ix12 = ix6 * ix6;
                    pe_acc += ix12 + C0 + C2 * x2 + C4 * x2 * x2;
                    double rf = 12.0 * ix12 - 2.0 * C2 * x2 - 4.0 * C4 * x2 * x2;
                    double ffac = rf / r2;
                    double dfx = ffac * dx, dfy = ffac * dy;
                    fxi += dfx; fyi += dfy;
                    fx[j] -= dfx; fy[j] -= dfy;
                    vir_acc += rf;
                }
            }
            fx[i] += fxi; fy[i] += fyi;
        }
        pe = pe_acc;
        vir = vir_acc;
    }

    void compute_forces_bruteforce(double &pe_out, double &vir_out,
                                   std::vector<double> &fx_out, std::vector<double> &fy_out) const {
        fx_out.assign(N, 0.0); fy_out.assign(N, 0.0);
        pe_out = 0.0; vir_out = 0.0;
        double hL = 0.5 * L;
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                double dx = wrap_delta(x[i] - x[j], L, hL);
                double dy = wrap_delta(y[i] - y[j], L, hL);
                double sij = sigma_ij(sig[i], sig[j]);
                double rc2 = RC_FAC2 * sij * sij;
                double r2 = dx * dx + dy * dy;
                if (r2 < rc2) {
                    double x2 = r2 / (sij * sij);
                    double ix2 = 1.0 / x2;
                    double ix12 = ix2 * ix2 * ix2; ix12 *= ix12;
                    pe_out += ix12 + C0 + C2 * x2 + C4 * x2 * x2;
                    double rf = 12.0 * ix12 - 2.0 * C2 * x2 - 4.0 * C4 * x2 * x2;
                    double ffac = rf / r2;
                    fx_out[i] += ffac * dx; fy_out[i] += ffac * dy;
                    fx_out[j] -= ffac * dx; fy_out[j] -= ffac * dy;
                    vir_out += rf;
                }
            }
        }
    }

    // Remove initial overlaps (soft steepest descent)
    void relax_overlaps(int steps = 500) {
        for (int s = 0; s < steps; ++s) {
            for (int i = 0; i < N; ++i) {
                double f2 = fx[i] * fx[i] + fy[i] * fy[i];
                double sc = (f2 > 100.0) ? 10.0 / std::sqrt(f2) : 1.0;
                x[i] = wrap_pos(x[i] + 0.002 * fx[i] * sc, L);
                y[i] = wrap_pos(y[i] + 0.002 * fy[i] * sc, L);
            }
            if (need_rebuild()) build_verlet();
            compute_forces_verlet();
        }
        reset_unwrapped();
    }

    static inline double sinhx_over_x(double z) {
        if (std::abs(z) < 1e-4) return 1.0 + z * z / 6.0 + z * z * z * z / 120.0;
        return std::sinh(z) / z;
    }

    // Single symmetric reversible MTK step in 2D: mode 0=NVE, 1=NVT, 2=NPH, 3=NPT
    // Optionally freeze particles with frozen[i]==1 (for slit/cavity equilibration)
    void step_md(double dt, int mode, double T_target, double P_target,
                 double tau_T = 1.0, double tau_P = 3.0,
                 const std::vector<uint8_t> *frozen = nullptr) {
        const double hdt = 0.5 * dt;
        const bool use_T = (mode == 1 || mode == 3);
        const bool use_P = (mode == 2 || mode == 3);
        int n_unf = 0;
        if (frozen) {
            for (int i = 0; i < N; ++i) if (!(*frozen)[i]) n_unf++;
        } else {
            n_unf = N;
        }
        const int g = 2 * std::max(1, n_unf);
        const double Q = g * T_target * tau_T * tau_T;
        const double W = (2 * N + 2) * T_target * tau_P * tau_P;
        const double Q_p = T_target * tau_T * tau_T;

        // First half thermostat/barostat kick
        if (use_T) {
            double k = ke();
            v_xi_p += 0.5 * hdt * (W * v_eps * v_eps - T_target) / Q_p;
            v_xi += 0.5 * hdt * (2.0 * k - g * T_target) / Q;
            double s_v = std::exp(-v_xi * hdt);
            double s_p = std::exp(-v_xi_p * hdt);
            xi += v_xi * hdt;
            xi_p += v_xi_p * hdt;
            if (use_P) v_eps *= s_p;
            for (int i = 0; i < N; ++i) {
                if (frozen && (*frozen)[i]) continue;
                vx[i] *= s_v; vy[i] *= s_v;
            }
            v_xi += 0.5 * hdt * (2.0 * ke() - g * T_target) / Q;
            v_xi_p += 0.5 * hdt * (W * v_eps * v_eps - T_target) / Q_p;
        }
        if (use_P) {
            double k = ke();
            double V = L * L;
            double Pint = (k + 0.5 * vir) / V;
            double G_eps = 2.0 * V * (Pint - P_target) + (2.0 * k) / N;
            v_eps += hdt * G_eps / W;
            double alpha = (1.0 + 1.0 / N) * v_eps;
            double s_v = std::exp(-alpha * hdt);
            double c2 = std::exp(-alpha * 0.5 * hdt) * sinhx_over_x(alpha * 0.5 * hdt);
            for (int i = 0; i < N; ++i) {
                if (frozen && (*frozen)[i]) continue;
                vx[i] = vx[i] * s_v + hdt * fx[i] * c2;
                vy[i] = vy[i] * s_v + hdt * fy[i] * c2;
            }
            double s_L = std::exp(v_eps * dt);
            double c_r = std::exp(v_eps * hdt) * sinhx_over_x(v_eps * hdt);
            L *= s_L;
            eps += v_eps * dt;
            for (int i = 0; i < N; ++i) {
                double dxu = dt * vx[i] * c_r;
                double dyu = dt * vy[i] * c_r;
                x[i] = wrap_pos(x[i] * s_L + dxu, L);
                y[i] = wrap_pos(y[i] * s_L + dyu, L);
                // Track unwrapped displacement from reference (affine-subtracted)
                ux[i] += dxu;
                uy[i] += dyu;
            }
        } else {
            for (int i = 0; i < N; ++i) {
                if (frozen && (*frozen)[i]) continue;
                vx[i] += hdt * fx[i];
                vy[i] += hdt * fy[i];
                double dxu = dt * vx[i];
                double dyu = dt * vy[i];
                x[i] = wrap_pos(x[i] + dxu, L);
                y[i] = wrap_pos(y[i] + dyu, L);
                ux[i] += dxu;
                uy[i] += dyu;
            }
        }

        if (need_rebuild()) build_verlet();
        compute_forces_verlet();

        if (use_P) {
            double alpha = (1.0 + 1.0 / N) * v_eps;
            double s_v = std::exp(-alpha * hdt);
            double c2 = std::exp(-alpha * 0.5 * hdt) * sinhx_over_x(alpha * 0.5 * hdt);
            for (int i = 0; i < N; ++i) {
                if (frozen && (*frozen)[i]) continue;
                vx[i] = vx[i] * s_v + hdt * fx[i] * c2;
                vy[i] = vy[i] * s_v + hdt * fy[i] * c2;
            }
            double k = ke();
            double V = L * L;
            double Pint = (k + 0.5 * vir) / V;
            double G_eps = 2.0 * V * (Pint - P_target) + (2.0 * k) / N;
            v_eps += hdt * G_eps / W;
        } else {
            for (int i = 0; i < N; ++i) {
                if (frozen && (*frozen)[i]) continue;
                vx[i] += hdt * fx[i];
                vy[i] += hdt * fy[i];
            }
        }

        if (use_T) {
            double k = ke();
            v_xi_p += 0.5 * hdt * (W * v_eps * v_eps - T_target) / Q_p;
            v_xi += 0.5 * hdt * (2.0 * k - g * T_target) / Q;
            double s_v = std::exp(-v_xi * hdt);
            double s_p = std::exp(-v_xi_p * hdt);
            xi += v_xi * hdt;
            xi_p += v_xi_p * hdt;
            if (use_P) v_eps *= s_p;
            for (int i = 0; i < N; ++i) {
                if (frozen && (*frozen)[i]) continue;
                vx[i] *= s_v; vy[i] *= s_v;
            }
            v_xi += 0.5 * hdt * (2.0 * ke() - g * T_target) / Q;
            v_xi_p += 0.5 * hdt * (W * v_eps * v_eps - T_target) / Q_p;
        }
    }

    // Local energy of particle i (excluding excluded particle excl) using cell list
    double local_energy_cell(int i, double si, int excl) const {
        double xi = x[i], yi = y[i];
        int cx = (int)(xi * inv_cs); if (cx >= nx) cx = nx - 1; else if (cx < 0) cx = 0;
        int cy = (int)(yi * inv_cs); if (cy >= ny) cy = ny - 1; else if (cy < 0) cy = 0;
        double hL = 0.5 * L;
        double e = 0.0;
        for (int dyc = -1; dyc <= 1; ++dyc) {
            int ncy = cy + dyc; if (ncy < 0) ncy += ny; else if (ncy >= ny) ncy -= ny;
            for (int dxc = -1; dxc <= 1; ++dxc) {
                int ncx = cx + dxc; if (ncx < 0) ncx += nx; else if (ncx >= nx) ncx -= nx;
                int nc = ncy * nx + ncx;
                for (int j = head[nc]; j != -1; j = next[j]) {
                    if (j == i || j == excl) continue;
                    double dx = wrap_delta(xi - x[j], L, hL);
                    double dy = wrap_delta(yi - y[j], L, hL);
                    double sij = sigma_ij(si, sig[j]);
                    double rc2 = RC_FAC2 * sij * sij;
                    double r2 = dx * dx + dy * dy;
                    if (r2 < rc2) {
                        double x2 = r2 / (sij * sij);
                        double ix2 = 1.0 / x2;
                        double ix12 = ix2 * ix2 * ix2; ix12 *= ix12;
                        e += ix12 + C0 + C2 * x2 + C4 * x2 * x2;
                    }
                }
            }
        }
        return e;
    }

    // Exact detailed-balance Metropolis diameter swap sweep (symmetric proposal: |si - sj| < dmax)
    int swap_sweep(int n_attempts, double T, double dmax = 0.25) {
        double max_sig = *std::max_element(sig.begin(), sig.end());
        build_cells(RC_FAC * max_sig);
        std::uniform_int_distribution<int> pid(0, N - 1);
        std::uniform_real_distribution<double> uni(0.0, 1.0);
        int accepted = 0;
        double beta = 1.0 / T;
        for (int a = 0; a < n_attempts; ++a) {
            int i = pid(rng);
            int j = pid(rng);
            if (i == j) continue;
            double si = sig[i], sj = sig[j];
            if (std::abs(si - sj) > dmax) continue;
            double hL = 0.5 * L;
            // Energy of pair (i,j) is invariant under si <-> sj because sigma_ij is symmetric!
            double e_old = local_energy_cell(i, si, j) + local_energy_cell(j, sj, i);
            double e_new = local_energy_cell(i, sj, j) + local_energy_cell(j, si, i);
            double dE = e_new - e_old;
            if (dE <= 0.0 || uni(rng) < std::exp(-beta * dE)) {
                sig[i] = sj;
                sig[j] = si;
                accepted++;
            }
            (void)hL;
        }
        // Rebuild neighbor list since diameters changed (cutoffs changed!)
        build_verlet();
        compute_forces_verlet();
        return accepted;
    }

    // Conserved quantity for NPH/NPT testing
    double conserved_H(int mode, double T_target, double P_target, double tau_T, double tau_P) const {
        double V = L * L;
        double H = ke() + pe;
        if (mode == 2 || mode == 3) {
            double W = (2 * N + 2) * T_target * tau_P * tau_P;
            H += P_target * V + 0.5 * W * v_eps * v_eps;
        }
        if (mode == 1 || mode == 3) {
            double Q = 2 * N * T_target * tau_T * tau_T;
            double Q_p = T_target * tau_T * tau_T;
            H += 0.5 * Q * v_xi * v_xi + 2 * N * T_target * xi
               + 0.5 * Q_p * v_xi_p * v_xi_p + T_target * xi_p;
        }
        return H;
    }

    // Build initial bond neighbor lists (r_ij / sigma_ij < 1.35)
    void build_bonds(std::vector<std::vector<int>> &bonds, double fac = NB_BOND_FAC) const {
        bonds.assign(N, {});
        double max_sig = *std::max_element(sig.begin(), sig.end());
        double r_cut_max = fac * max_sig;
        // Build temporary cell list
        int n = std::max(3, (int)std::floor(L / r_cut_max));
        double ics = n / L;
        std::vector<int> hd(n * n, -1), nx_l(N, -1);
        for (int i = 0; i < N; ++i) {
            int cx = std::min(n - 1, std::max(0, (int)(x[i] * ics)));
            int cy = std::min(n - 1, std::max(0, (int)(y[i] * ics)));
            int c = cy * n + cx;
            nx_l[i] = hd[c]; hd[c] = i;
        }
        double hL = 0.5 * L;
        static const int ox[4] = {1, -1, 0, 1};
        static const int oy[4] = {0, 1, 1, 1};
        for (int cy = 0; cy < n; ++cy) {
            for (int cx = 0; cx < n; ++cx) {
                int c = cy * n + cx;
                for (int i = hd[c]; i != -1; i = nx_l[i]) {
                    double xi = x[i], yi = y[i], si = sig[i];
                    for (int j = nx_l[i]; j != -1; j = nx_l[j]) {
                        double dx = wrap_delta(xi - x[j], L, hL);
                        double dy = wrap_delta(yi - y[j], L, hL);
                        double rc = fac * sigma_ij(si, sig[j]);
                        if (dx * dx + dy * dy < rc * rc) {
                            bonds[i].push_back(j);
                            bonds[j].push_back(i);
                        }
                    }
                    for (int k = 0; k < 4; ++k) {
                        int ncx = cx + ox[k]; if (ncx < 0) ncx += n; else if (ncx >= n) ncx -= n;
                        int ncy = cy + oy[k]; if (ncy >= n) ncy -= n;
                        int nc = ncy * n + ncx;
                        for (int j = hd[nc]; j != -1; j = nx_l[j]) {
                            double dx = wrap_delta(xi - x[j], L, hL);
                            double dy = wrap_delta(yi - y[j], L, hL);
                            double rc = fac * sigma_ij(si, sig[j]);
                            if (dx * dx + dy * dy < rc * rc) {
                                bonds[i].push_back(j);
                                bonds[j].push_back(i);
                            }
                        }
                    }
                }
            }
        }
    }

    // Compute C_B^i(t) using current positions against initial bond list (fac=1.35)
    void compute_cb(const std::vector<std::vector<int>> &bonds, std::vector<double> &cb,
                    double fac = NB_BOND_FAC) const {
        cb.resize(N);
        double hL = 0.5 * L;
        double fac2 = fac * fac;
        for (int i = 0; i < N; ++i) {
            const auto &bi = bonds[i];
            int n0 = (int)bi.size();
            if (n0 == 0) { cb[i] = 1.0; continue; }
            int kept = 0;
            double xi = x[i], yi = y[i], si = sig[i];
            for (int j : bi) {
                double dx = wrap_delta(xi - x[j], L, hL);
                double dy = wrap_delta(yi - y[j], L, hL);
                double sij = sigma_ij(si, sig[j]);
                if (dx * dx + dy * dy < fac2 * sij * sij) kept++;
            }
            cb[i] = (double)kept / (double)n0;
        }
    }

    // Cage-relative displacement & F_s(q*, t) at q* = 6.9 (average over 8 directions)
    double compute_fs_cr(const std::vector<std::vector<int>> &bonds, double qstar = 6.9) const {
        static const double ang[8] = {0, PI/4, PI/2, 3*PI/4, PI, 5*PI/4, 3*PI/2, 7*PI/4};
        double sum = 0.0;
        for (int i = 0; i < N; ++i) {
            double cux = 0.0, cuy = 0.0;
            const auto &bi = bonds[i];
            if (!bi.empty()) {
                for (int j : bi) { cux += ux[j]; cuy += uy[j]; }
                cux /= bi.size(); cuy /= bi.size();
            }
            double du_x = ux[i] - cux, du_y = uy[i] - cuy;
            for (int a = 0; a < 8; ++a) {
                double qx = qstar * std::cos(ang[a]), qy = qstar * std::sin(ang[a]);
                sum += std::cos(qx * du_x + qy * du_y);
            }
        }
        return sum / (8.0 * N);
    }

    double compute_fs_self(double qstar = 6.9) const {
        static const double ang[8] = {0, PI/4, PI/2, 3*PI/4, PI, 5*PI/4, 3*PI/2, 7*PI/4};
        double sum = 0.0;
        for (int i = 0; i < N; ++i) {
            for (int a = 0; a < 8; ++a) {
                double qx = qstar * std::cos(ang[a]), qy = qstar * std::sin(ang[a]);
                sum += std::cos(qx * ux[i] + qy * uy[i]);
            }
        }
        return sum / (8.0 * N);
    }

    // Spatial diagnostics at current time: S4(q), g4(r), chord lengths, cluster count, shuffled null
    void compute_spatial_diag(const std::string &prefix, double t, double T_cur,
                              const std::vector<double> &cb,
                              const std::vector<double> &x0, const std::vector<double> &y0,
                              double L0, double cb_thresh, double ac_main,
                              const std::vector<std::vector<int>> &bonds,
                              std::ostream &summary_out,
                              bool compute_s4_g4 = true) const {
        // Binary indicator b_i = 1 (liquid) if cb[i] <= cb_thresh, else 0
        std::vector<double> b(N), dcb(N);
        double xl = 0.0, cb_mean = 0.0;
        for (int i = 0; i < N; ++i) {
            b[i] = (cb[i] <= cb_thresh) ? 1.0 : 0.0;
            xl += b[i];
            cb_mean += cb[i];
        }
        xl /= N; cb_mean /= N;
        double var_b = 0.0, var_cb = 0.0;
        std::vector<double> db(N);
        for (int i = 0; i < N; ++i) {
            db[i] = b[i] - xl;
            dcb[i] = cb[i] - cb_mean;
            var_b += db[i] * db[i];
            var_cb += dcb[i] * dcb[i];
        }
        var_b /= N; var_cb /= N;

        // Also compute cage-relative overlap indicator: |du_i| > 0.22 (a=0.22)
        std::vector<double> dcr(N);
        double xl_cr = 0.0;
        for (int i = 0; i < N; ++i) {
            double cux = 0.0, cuy = 0.0;
            const auto &bi = bonds[i];
            if (!bi.empty()) {
                for (int j : bi) { cux += ux[j]; cuy += uy[j]; }
                cux /= bi.size(); cuy /= bi.size();
            }
            double dux = ux[i] - cux, duy = uy[i] - cuy;
            double m = (dux * dux + duy * duy > 0.22 * 0.22) ? 1.0 : 0.0;
            dcr[i] = m;
            xl_cr += m;
        }
        xl_cr /= N;
        for (int i = 0; i < N; ++i) dcr[i] -= xl_cr;

        // --- 1. Exact S_4(q, t) using initial reference positions r_i(0) in box L0 ---
        if (compute_s4_g4) {
        // Use exact discrete wavevectors q = (2*pi/L0) * (mx, my) for small q (mx^2+my^2 <= m2_max)
        // plus sampled directions for larger q up to q = 8.0
        int nmax = std::min(22, std::max(8, (int)std::floor(2.2 * L0 / (2.0 * PI))));
        double dq = 2.0 * PI / L0;
        // Group into logarithmic/linear q bins
        std::vector<double> q_edges;
        // Fine exact shells for small q: 1, 2, 3, ..., 16 * dq
        for (int m = 1; m <= 16; ++m) q_edges.push_back((m + 0.5) * dq);
        double q_cur = 16.5 * dq;
        while (q_cur < 2.2) { q_cur *= 1.15; q_edges.push_back(q_cur); }
        int nbins = (int)q_edges.size();
        std::vector<double> q_sum(nbins, 0.0), s4b_sum(nbins, 0.0), s4cb_sum(nbins, 0.0), s4cr_sum(nbins, 0.0);
        std::vector<int> q_cnt(nbins, 0);

        // Precompute trig tables for fast exact sum (1D separable!)
        std::vector<double> cx_t((nmax + 1) * N), sx_t((nmax + 1) * N);
        std::vector<double> cy_t((nmax + 1) * N), sy_t((nmax + 1) * N);
        for (int i = 0; i < N; ++i) {
            double ax = dq * x0[i], ay = dq * y0[i];
            double c1x = std::cos(ax), s1x = std::sin(ax);
            double c1y = std::cos(ay), s1y = std::sin(ay);
            cx_t[i] = 1.0; sx_t[i] = 0.0;
            cy_t[i] = 1.0; sy_t[i] = 0.0;
            for (int m = 1; m <= nmax; ++m) {
                int p = (m - 1) * N + i, q = m * N + i;
                cx_t[q] = cx_t[p] * c1x - sx_t[p] * s1x;
                sx_t[q] = sx_t[p] * c1x + cx_t[p] * s1x;
                cy_t[q] = cy_t[p] * c1y - sy_t[p] * s1y;
                sy_t[q] = sy_t[p] * c1y + cy_t[p] * s1y;
            }
        }
        // Only evaluate (mx, my) in upper half-plane (symmetry q <-> -q)
        for (int mx = -nmax; mx <= nmax; ++mx) {
            int amx = std::abs(mx);
            double sgnx = (mx < 0) ? -1.0 : 1.0;
            const double *cpx = &cx_t[amx * N];
            const double *spx = &sx_t[amx * N];
            for (int my = 0; my <= nmax; ++my) {
                if (my == 0 && mx <= 0) continue;
                double qmag = dq * std::sqrt((double)(mx * mx + my * my));
                if (qmag >= q_edges.back()) continue;
                // Subsample at large |m| to stay super fast (keep all m^2 <= 100!)
                int m2 = mx * mx + my * my;
                if (m2 > 144 && ((std::abs(mx) + my) % 2 != 0)) continue;
                if (m2 > 300 && ((std::abs(mx) % 2 != 0) || (my % 2 != 0))) continue;
                int bin = (int)(std::lower_bound(q_edges.begin(), q_edges.end(), qmag) - q_edges.begin());
                if (bin >= nbins) continue;
                const double *cpy = &cy_t[my * N];
                const double *spy = &sy_t[my * N];
                double r_b = 0, i_b = 0, r_c = 0, i_c = 0, r_r = 0, i_r = 0;
                for (int k = 0; k < N; ++k) {
                    double cs = cpx[k] * cpy[k] - (sgnx * spx[k]) * spy[k];
                    double sn = (sgnx * spx[k]) * cpy[k] + cpx[k] * spy[k];
                    double vb = db[k], vc = dcb[k], vr = dcr[k];
                    r_b += vb * cs; i_b += vb * sn;
                    r_c += vc * cs; i_c += vc * sn;
                    r_r += vr * cs; i_r += vr * sn;
                }
                q_sum[bin] += qmag;
                s4b_sum[bin] += (r_b * r_b + i_b * i_b) / N;
                s4cb_sum[bin] += (r_c * r_c + i_c * i_c) / N;
                s4cr_sum[bin] += (r_r * r_r + i_r * i_r) / N;
                q_cnt[bin]++;
            }
        }
        // Save S_4(q)
        std::ostringstream fn_s4;
        fn_s4 << prefix << "_s4_xl" << std::fixed << std::setprecision(2) << xl << ".csv";
        {
            std::ofstream out(fn_s4.str());
            out << "# t=" << t << " T=" << T_cur << " L0=" << L0 << " N=" << N
                << " xl=" << xl << " var_b=" << var_b << " cb_mean=" << cb_mean
                << " var_cb=" << var_cb << " xl_cr=" << xl_cr << "\n";
            out << "q,S4_bin,S4_cb,S4_cr,nvec\n";
            for (int b_i = 0; b_i < nbins; ++b_i) {
                if (q_cnt[b_i] == 0) continue;
                out << std::setprecision(8)
                    << q_sum[b_i] / q_cnt[b_i] << ","
                    << s4b_sum[b_i] / q_cnt[b_i] << ","
                    << s4cb_sum[b_i] / q_cnt[b_i] << ","
                    << s4cr_sum[b_i] / q_cnt[b_i] << ","
                    << q_cnt[b_i] << "\n";
            }
        }

        // --- 2. Connected real-space mobility correlation g_4(r) (subsampled pairs if N>16384) ---
        double dr = 0.5;
        double rmax = std::min(0.5 * L0, 60.0);
        int nr = (int)(rmax / dr);
        std::vector<double> g4b(nr, 0.0), g4cb(nr, 0.0), gcnt(nr, 0.0);
        int stride = (N > 12000) ? 4 : (N > 5000 ? 2 : 1);
        double hL0 = 0.5 * L0;
        double rmax2 = rmax * rmax;
        for (int i = 0; i < N; i += stride) {
            double xi = x0[i], yi = y0[i], dbi = db[i], dci = dcb[i];
            for (int j = i + 1; j < N; ++j) {
                double dx = wrap_delta(xi - x0[j], L0, hL0);
                double dy = wrap_delta(yi - y0[j], L0, hL0);
                double r2 = dx * dx + dy * dy;
                if (r2 >= rmax2) continue;
                int rb = (int)(std::sqrt(r2) / dr);
                if (rb >= 0 && rb < nr) {
                    g4b[rb] += dbi * db[j];
                    g4cb[rb] += dci * dcb[j];
                    gcnt[rb] += 1.0;
                }
            }
        }
        std::ostringstream fn_g4;
        fn_g4 << prefix << "_g4_xl" << std::fixed << std::setprecision(2) << xl << ".csv";
        {
            std::ofstream out(fn_g4.str());
            out << "# t=" << t << " T=" << T_cur << " L0=" << L0 << " xl=" << xl
                << " var_b=" << var_b << " var_cb=" << var_cb << "\n";
            out << "r,g4_bin_norm,g4_cb_norm,npairs\n";
            for (int rb = 0; rb < nr; ++rb) {
                if (gcnt[rb] < 1.0) continue;
                double rval = (rb + 0.5) * dr;
                double gb = (var_b > 1e-12) ? (g4b[rb] / gcnt[rb]) / var_b : 0.0;
                double gc = (var_cb > 1e-12) ? (g4cb[rb] / gcnt[rb]) / var_cb : 0.0;
                out << std::setprecision(7) << rval << "," << gb << "," << gc << "," << (long long)gcnt[rb] << "\n";
            }
        }
        } // end if (compute_s4_g4)

        // --- 3. Chord-length distribution & connected-component liquid pockets ---
        auto analyze_grid_cb = [&](const std::vector<double> &cb_in, double ac, double &l_liq, double &l_gla,
                                   int &n_clus, int &n_clus_ge2, int &max_clus, double &d_nn,
                                   double &xl_grid, double &mean_clus_sz, bool save_chords) {
            int M = std::max(4, (int)std::round(L / ac));
            double cell = L / M;
            std::vector<double> csum(M * M, 0.0);
            std::vector<int> ccnt(M * M, 0);
            for (int i = 0; i < N; ++i) {
                int gx = std::min(M - 1, std::max(0, (int)(x[i] / cell)));
                int gy = std::min(M - 1, std::max(0, (int)(y[i] / cell)));
                int id = gy * M + gx;
                csum[id] += cb_in[i];
                ccnt[id]++;
            }
            // State: 1 = liquid (mean cb <= cb_thresh), 0 = glass (empty cells inherit neighbor or 0)
            std::vector<uint8_t> st(M * M, 0);
            int nliq = 0;
            for (int id = 0; id < M * M; ++id) {
                if (ccnt[id] > 0 && (csum[id] / ccnt[id]) <= cb_thresh) { st[id] = 1; nliq++; }
            }
            xl_grid = (double)nliq / (M * M);
            // Chord lengths along x and y with PBC
            std::vector<int> ch_l, ch_g;
            auto scan_line = [&](bool along_x) {
                for (int a = 0; a < M; ++a) {
                    // Check uniform line
                    int s0 = along_x ? st[a * M + 0] : st[0 * M + a];
                    bool all_same = true;
                    for (int b = 1; b < M; ++b) {
                        int sb = along_x ? st[a * M + b] : st[b * M + a];
                        if (sb != s0) { all_same = false; break; }
                    }
                    if (all_same) {
                        if (s0 == 1) ch_l.push_back(M);
                        else ch_g.push_back(M);
                        continue;
                    }
                    // Find first transition to handle PBC cleanly
                    int start = 0;
                    for (int b = 1; b < M; ++b) {
                        int sb = along_x ? st[a * M + b] : st[b * M + a];
                        int sp = along_x ? st[a * M + b - 1] : st[(b - 1) * M + a];
                        if (sb != sp) { start = b; break; }
                    }
                    int cur_s = along_x ? st[a * M + start] : st[start * M + a];
                    int run = 1;
                    for (int k = 1; k < M; ++k) {
                        int b = (start + k) % M;
                        int sb = along_x ? st[a * M + b] : st[b * M + a];
                        if (sb == cur_s) run++;
                        else {
                            if (cur_s == 1) ch_l.push_back(run); else ch_g.push_back(run);
                            cur_s = sb; run = 1;
                        }
                    }
                    if (cur_s == 1) ch_l.push_back(run); else ch_g.push_back(run);
                }
            };
            scan_line(true); scan_line(false);
            double sl = 0, sg = 0;
            for (int v : ch_l) sl += v;
            for (int v : ch_g) sg += v;
            l_liq = ch_l.empty() ? 0.0 : (sl / ch_l.size()) * cell;
            l_gla = ch_g.empty() ? 0.0 : (sg / ch_g.size()) * cell;

            if (save_chords && !ch_l.empty()) {
                std::ostringstream fn_ch;
                fn_ch << prefix << "_chords_xl" << std::fixed << std::setprecision(2) << xl << ".csv";
                std::ofstream out(fn_ch.str());
                out << "# cell=" << cell << " M=" << M << " l_liq=" << l_liq << " l_gla=" << l_gla << "\n";
                std::vector<int> hist_l(M + 1, 0), hist_g(M + 1, 0);
                for (int v : ch_l) hist_l[v]++;
                for (int v : ch_g) hist_g[v]++;
                out << "len,count_liq,count_gla\n";
                for (int k = 1; k <= M; ++k) {
                    if (hist_l[k] || hist_g[k]) out << k * cell << "," << hist_l[k] << "," << hist_g[k] << "\n";
                }
            }

            // Connected components (4-connected with PBC) of liquid cells
            std::vector<int> vis(M * M, -1);
            std::vector<double> cx_cl, cy_cl;
            n_clus = 0; n_clus_ge2 = 0; max_clus = 0;
            std::vector<int> qstack;
            for (int id = 0; id < M * M; ++id) {
                if (!st[id] || vis[id] != -1) continue;
                qstack.clear(); qstack.push_back(id); vis[id] = n_clus;
                int x0c = id % M, y0c = id / M;
                double sx_c = 0.0, sy_c = 0.0;
                int sz = 0;
                while (!qstack.empty()) {
                    int u = qstack.back(); qstack.pop_back();
                    int ux_c = u % M, uy_c = u / M;
                    // unwrap relative to seed cell
                    int dx_c = ux_c - x0c; if (dx_c > M/2) dx_c -= M; else if (dx_c < -M/2) dx_c += M;
                    int dy_c = uy_c - y0c; if (dy_c > M/2) dy_c -= M; else if (dy_c < -M/2) dy_c += M;
                    sx_c += dx_c; sy_c += dy_c;
                    sz++;
                    static const int d4x[4] = {1, -1, 0, 0};
                    static const int d4y[4] = {0, 0, 1, -1};
                    for (int k = 0; k < 4; ++k) {
                        int vx_c = (ux_c + d4x[k] + M) % M;
                        int vy_c = (uy_c + d4y[k] + M) % M;
                        int v = vy_c * M + vx_c;
                        if (st[v] && vis[v] == -1) { vis[v] = n_clus; qstack.push_back(v); }
                    }
                }
                if (sz > max_clus) max_clus = sz;
                if (sz >= 2) {
                    n_clus_ge2++;
                    cx_cl.push_back(wrap_pos((x0c + sx_c / sz + 0.5) * cell, L));
                    cy_cl.push_back(wrap_pos((y0c + sy_c / sz + 0.5) * cell, L));
                }
                n_clus++;
            }
            d_nn = 0.0;
            if (cx_cl.size() >= 2) {
                double hLc = 0.5 * L;
                for (size_t i = 0; i < cx_cl.size(); ++i) {
                    double best2 = 1e30;
                    for (size_t j = 0; j < cx_cl.size(); ++j) {
                        if (i == j) continue;
                        double dx = wrap_delta(cx_cl[i] - cx_cl[j], L, hLc);
                        double dy = wrap_delta(cy_cl[i] - cy_cl[j], L, hLc);
                        double r2 = dx * dx + dy * dy;
                        if (r2 < best2) best2 = r2;
                    }
                    d_nn += std::sqrt(best2);
                }
                d_nn /= cx_cl.size();
            }
            mean_clus_sz = (n_clus > 0) ? ((double)nliq / (double)n_clus) : 0.0;
        };

        double l_l = 0, l_g = 0, dnn = 0, xlg = 0, msz = 0;
        int nc = 0, nc2 = 0, mxc = 0;
        analyze_grid_cb(cb, ac_main, l_l, l_g, nc, nc2, mxc, dnn, xlg, msz, compute_s4_g4);
        double Lp = (nc > 0) ? L / std::sqrt((double)nc) : 0.0;
        double Lp2 = (nc2 > 0) ? L / std::sqrt((double)nc2) : 0.0;

        // Spatially shuffled null control (16 random permutations of cb across particle positions)
        double Lp_shuf = 0.0, msz_shuf = 0.0;
        {
            std::vector<double> cb_shuf = cb;
            std::mt19937_64 srng((uint64_t)N * 1000003ULL + (uint64_t)std::llround(t * 100.0) + 17ULL);
            int n_perm = 16, n_ok = 0;
            for (int pr = 0; pr < n_perm; ++pr) {
                std::shuffle(cb_shuf.begin(), cb_shuf.end(), srng);
                double sl1 = 0, sg1 = 0, dnn1 = 0, xlg1 = 0, msz1 = 0;
                int c1 = 0, c2 = 0, mc1 = 0;
                analyze_grid_cb(cb_shuf, ac_main, sl1, sg1, c1, c2, mc1, dnn1, xlg1, msz1, false);
                if (c1 > 0) {
                    Lp_shuf += L / std::sqrt((double)c1);
                    msz_shuf += msz1;
                    n_ok++;
                }
            }
            if (n_ok > 0) { Lp_shuf /= n_ok; msz_shuf /= n_ok; }
        }

        summary_out << std::setprecision(7)
                    << t << "," << T_cur << "," << L << "," << L0 << ","
                    << xl << "," << cb_mean << "," << var_b << "," << var_cb << "," << xl_cr << ","
                    << l_l << "," << l_g << "," << nc << "," << nc2 << "," << mxc << ","
                    << Lp << "," << Lp2 << "," << dnn << "," << xlg << "," << ac_main << ","
                    << msz << "," << Lp_shuf << "," << msz_shuf << "\n";
        summary_out.flush();

        // Grid sensitivity check around x_l = 0.5
        if (xl > 0.45 && xl < 0.55) {
            std::ofstream gs(prefix + "_grid_sens.csv", std::ios::app);
            static bool hdr_done = false;
            if (!hdr_done) { gs << "ac,t,xl,xl_grid,l_liq,l_gla,n_clus,n_clus_ge2,Lp,Lp_ge2,d_nn\n"; hdr_done = true; }
            for (double ac : {1.10, 1.47, 2.00}) {
                double ll2, lg2, dnn2, xlg2, msz2; int c1, c2, mc;
                analyze_grid_cb(cb, ac, ll2, lg2, c1, c2, mc, dnn2, xlg2, msz2, false);
                gs << ac << "," << t << "," << xl << "," << xlg2 << "," << ll2 << "," << lg2 << ","
                   << c1 << "," << c2 << "," << (c1 > 0 ? L / std::sqrt((double)c1) : 0.0) << ","
                   << (c2 > 0 ? L / std::sqrt((double)c2) : 0.0) << "," << dnn2 << "\n";
            }
        }
    }

    void save_snapshot_cb(const std::string &path, const std::vector<double> &cb, double t, double xl) const {
        std::ofstream out(path);
        out << "# N=" << N << " L=" << L << " t=" << t << " xl=" << xl << "\n";
        out << "x,y,sig,cb\n";
        for (int i = 0; i < N; ++i) {
            out << std::setprecision(6) << x[i] << "," << y[i] << "," << sig[i] << "," << cb[i] << "\n";
        }
    }
};

// Simple CLI arg parser
static std::string get_arg(int argc, char **argv, const std::string &key, const std::string &def = "") {
    for (int i = 1; i + 1 < argc; ++i) {
        if (std::string(argv[i]) == key) return std::string(argv[i + 1]);
    }
    return def;
}
static bool has_flag(int argc, char **argv, const std::string &key) {
    for (int i = 1; i < argc; ++i) if (std::string(argv[i]) == key) return true;
    return false;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        std::cerr << "Usage: glass_heat <test|eq|cool|heat|front> [options]\n";
        return 1;
    }
    std::string mode = argv[1];
    auto t_wall0 = std::chrono::steady_clock::now();

    if (mode == "test") {
        // 1. Force/energy/virial Verlet vs brute force
        Sim s(256, 1.0, 12345);
        s.relax_overlaps(600);
        s.init_vel(0.25);
        std::vector<double> fxb, fyb; double peb, virb;
        s.compute_forces_verlet();
        s.compute_forces_bruteforce(peb, virb, fxb, fyb);
        double max_df = 0.0;
        for (int i = 0; i < s.N; ++i) {
            max_df = std::max(max_df, std::hypot(s.fx[i] - fxb[i], s.fy[i] - fyb[i]));
        }
        printf("[TEST 1] Verlet vs BF: dPE=%.3e dVir=%.3e max|dF|=%.3e\n",
               std::abs(s.pe - peb), std::abs(s.vir - virb), max_df);

        // Check sigma distribution stats
        double smean = 0.0, s2 = 0.0;
        for (double si : s.sig) { smean += si; s2 += si * si; }
        smean /= s.N; s2 /= s.N;
        printf("[TEST 1b] <sig>=%.5f std/mean=%.5f min=%.4f max=%.4f\n",
               smean, std::sqrt(s2 - smean * smean) / smean,
               *std::min_element(s.sig.begin(), s.sig.end()),
               *std::max_element(s.sig.begin(), s.sig.end()));

        // 2. NVE energy conservation
        double H0 = s.ke() + s.pe;
        double max_dH = 0.0;
        for (int step = 0; step < 2000; ++step) {
            s.step_md(0.005, 0, 0.25, 0.0);
            max_dH = std::max(max_dH, std::abs((s.ke() + s.pe) - H0));
        }
        printf("[TEST 2] NVE (dt=0.005, 2000 steps): max|dE|/N=%.3e\n", max_dH / s.N);

        // 3. NPH enthalpy conservation
        double P0 = s.pressure();
        s.v_eps = 0.0;
        double Hp0 = s.conserved_H(2, 0.25, P0, 1.0, 3.0);
        double max_dHp = 0.0;
        for (int step = 0; step < 2000; ++step) {
            s.step_md(0.005, 2, 0.25, P0, 1.0, 3.0);
            max_dHp = std::max(max_dHp, std::abs(s.conserved_H(2, 0.25, P0, 1.0, 3.0) - Hp0));
        }
        printf("[TEST 3] NPH (dt=0.005, 2000 steps): max|dH'|/N=%.3e\n", max_dHp / s.N);

        // 4. NPT equilibrium + swap acceptance check
        Sim s2_sim(1024, 1.0, 777);
        s2_sim.relax_overlaps(500);
        s2_sim.init_vel(0.035);
        int acc = 0, att = 0;
        for (int blk = 0; blk < 1000; ++blk) {
            for (int k = 0; k < 10; ++k) s2_sim.step_md(0.01, 1, 0.035, 0.0, 1.0, 3.0);
            acc += s2_sim.swap_sweep(2 * s2_sim.N, 0.035, 0.25);
            att += 2 * s2_sim.N;
        }
        double Psum = 0, PEsum = 0, Tsum = 0;
        int nmeas = 0;
        for (int blk = 0; blk < 500; ++blk) {
            for (int k = 0; k < 10; ++k) s2_sim.step_md(0.01, 1, 0.035, 0.0, 1.0, 3.0);
            s2_sim.swap_sweep(2 * s2_sim.N, 0.035, 0.25);
            Psum += s2_sim.pressure(); PEsum += s2_sim.pe / s2_sim.N; Tsum += s2_sim.temp(); nmeas++;
        }
        printf("[TEST 4] NVT swap T=0.035 rho=1.0: P=%.4f (Herrero2023: 2.31) PE/N=%.5f T=%.5f swap_acc=%.3f\n",
               Psum / nmeas, PEsum / nmeas, Tsum / nmeas, (double)acc / att);

        // 5. Throughput benchmark at N=4096 and N=16384
        for (int Nb : {4096, 16384}) {
            Sim sb(Nb, 1.0, 42);
            sb.relax_overlaps(400);
            sb.init_vel(0.15);
            int nst = (Nb == 4096) ? 10000 : 3000;
            auto t0 = std::chrono::steady_clock::now();
            for (int k = 0; k < nst; ++k) sb.step_md(0.01, 3, 0.15, 2.31, 1.0, 3.0);
            double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            printf("[TEST 5] N=%5d Verlet NPT: %.1f ns/(part*step) rebuilds=%d (every %.1f steps) rho=%.4f\n",
                   Nb, sec * 1e9 / ((double)Nb * nst), sb.nb_builds, (double)nst / std::max(1, sb.nb_builds),
                   Nb / (sb.L * sb.L));
        }
        return 0;
    }

    if (mode == "eq") {
        // Equilibrate via hybrid swap-MD (in NVT or NPT), save config, then optionally measure pure-MD equilibrium dynamics
        int N = std::stoi(get_arg(argc, argv, "--N", "4096"));
        double T = std::stod(get_arg(argc, argv, "--T", "0.15"));
        double P = std::stod(get_arg(argc, argv, "--P", "2.31"));
        double rho0 = std::stod(get_arg(argc, argv, "--rho", "1.0"));
        double dt = std::stod(get_arg(argc, argv, "--dt", "0.01"));
        double t_eq = std::stod(get_arg(argc, argv, "--t_eq", "200"));
        double t_dyn = std::stod(get_arg(argc, argv, "--t_dyn", "0"));
        double n_swap = std::stod(get_arg(argc, argv, "--nswap", "2.0"));
        bool use_nvt = has_flag(argc, argv, "--nvt");
        bool do_diag = has_flag(argc, argv, "--diag");
        bool s4_at_50_only = has_flag(argc, argv, "--s4_at_50_only");
        double xl_stop = std::stod(get_arg(argc, argv, "--xl_stop", "0.90"));
        uint64_t seed = std::stoull(get_arg(argc, argv, "--seed", "1"));
        std::string in_cfg = get_arg(argc, argv, "--in", "");
        std::string out_cfg = get_arg(argc, argv, "--out", "");
        std::string prefix = get_arg(argc, argv, "--prefix", "");

        Sim s = [&]() {
            if (!in_cfg.empty()) {
                ConfigIO c;
                if (!load_config(in_cfg, c)) { std::cerr << "Failed to load " << in_cfg << "\n"; std::exit(2); }
                Sim tmp(c, seed);
                tmp.init_vel(T);
                return tmp;
            } else {
                Sim tmp(N, rho0, seed);
                tmp.relax_overlaps(600);
                tmp.init_vel(T);
                return tmp;
            }
        }();
        N = s.N;
        int md_mode = use_nvt ? 1 : 3;
        int blk_steps = std::max(1, (int)std::round(0.1 / dt));
        int n_blks = (int)std::round(t_eq / (blk_steps * dt));
        int n_att = (int)std::round(n_swap * N);

        double pe_sum = 0, rho_sum = 0, p_sum = 0, t_sum = 0; int nm = 0;
        for (int b = 0; b < n_blks; ++b) {
            for (int k = 0; k < blk_steps; ++k) s.step_md(dt, md_mode, T, P, 1.0, 3.0);
            if (n_att > 0) s.swap_sweep(n_att, T, 0.25);
            if (b >= n_blks / 2) {
                pe_sum += s.pe / N;
                rho_sum += N / (s.L * s.L);
                p_sum += s.pressure();
                t_sum += s.temp();
                nm++;
            }
        }
        // Short pure-MD settle so velocities/barostat are relaxed without swaps
        int settle = (int)std::round(10.0 / dt);
        for (int k = 0; k < settle; ++k) s.step_md(dt, md_mode, T, P, 1.0, 3.0);
        if (!out_cfg.empty()) save_config(out_cfg, s.to_config(T, P));
        printf("[EQ] N=%d T=%.4f mode=%s nswap=%.1f t_eq=%.1f | <T>=%.5f <rho>=%.5f <P>=%.4f <PE/N>=%.5f\n",
               N, T, use_nvt ? "NVT" : "NPT", n_swap, t_eq,
               nm ? t_sum / nm : s.temp(), nm ? rho_sum / nm : N / (s.L * s.L),
               nm ? p_sum / nm : s.pressure(), nm ? pe_sum / nm : s.pe / N);

        if (t_dyn > 0 && !prefix.empty()) {
            s.reset_unwrapped();
            std::vector<double> x0 = s.x, y0 = s.y;
            double L0 = s.L;
            std::vector<std::vector<int>> bonds;
            s.build_bonds(bonds);
            std::ofstream tr(prefix + "_eq_trace.csv");
            tr << "t,T,rho,P,PE,CB,xl,Fs_cr,Fs_self\n";
            std::ofstream diag_s(prefix + "_diag.csv");
            diag_s << "t,T,L,L0,xl,cb_mean,var_b,var_cb,xl_cr,l_liq,l_gla,n_clus,n_clus_ge2,max_clus,Lp,Lp_ge2,d_nn,xl_grid,ac,mean_clus_sz,Lp_shuf,mean_sz_shuf\n";
            std::vector<double> cb;
            int total_steps = (int)std::round(t_dyn / dt);
            int next_meas = 1;
            double meas_fac = 1.08;
            bool diag_done = false;
            std::vector<double> all_ms = {0.05, 0.10, 0.20, 0.35, 0.50, 0.65};
            std::vector<double> milestones;
            for (double m : all_ms) if (m <= xl_stop + 1e-6) milestones.push_back(m);
            size_t ms_idx = 0;
            int check_every = std::max(5, (int)std::round(0.2 / dt));
            for (int step = 1; step <= total_steps; ++step) {
                s.step_md(dt, md_mode, T, P, 1.0, 3.0);
                bool do_trace = (step >= next_meas || step == total_steps);
                bool do_ms_check = (do_diag && ms_idx < milestones.size() && (step % check_every == 0));
                if (do_trace || do_ms_check) {
                    double tcur = step * dt;
                    s.compute_cb(bonds, cb);
                    double cbm = 0, xl = 0;
                    for (double v : cb) { cbm += v; if (v <= 0.5) xl += 1.0; }
                    cbm /= N; xl /= N;
                    if (do_trace) {
                        double fscr = s.compute_fs_cr(bonds, 6.9);
                        double fss = s.compute_fs_self(6.9);
                        tr << std::setprecision(7) << tcur << "," << s.temp() << "," << N / (s.L * s.L)
                           << "," << s.pressure() << "," << s.pe / N << "," << cbm << "," << xl
                           << "," << fscr << "," << fss << "\n";
                        tr.flush();
                        next_meas = std::max(step + 1, (int)std::round(next_meas * meas_fac));
                    }
                    if (do_diag && ms_idx < milestones.size() && xl >= milestones[ms_idx]) {
                        bool run_s4 = (!s4_at_50_only) || (milestones[ms_idx] >= 0.45 && milestones[ms_idx] <= 0.55);
                        s.compute_spatial_diag(prefix, tcur, s.temp(), cb, x0, y0, L0, 0.5, 1.47, bonds, diag_s, run_s4);
                        while (ms_idx < milestones.size() && xl >= milestones[ms_idx]) ms_idx++;
                        if (ms_idx >= milestones.size()) diag_done = true;
                    }
                    if (xl >= xl_stop && (!do_diag || diag_done) && (xl_stop < 0.89 || cbm < 0.05)) break;
                }
            }
        }
        double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_wall0).count();
        printf("[EQ DONE] wall=%.2fs\n", sec);
        return 0;
    }

    if (mode == "cool") {
        // Conventional linear liquid cooling (ZERO swaps!) from T_start down to T_end at rate gamma_c
        int N = std::stoi(get_arg(argc, argv, "--N", "4096"));
        double T_start = std::stod(get_arg(argc, argv, "--T_start", "0.35"));
        double T_end = std::stod(get_arg(argc, argv, "--T_end", "0.035"));
        double gamma_c = std::stod(get_arg(argc, argv, "--gamma", "1e-3"));
        double P = std::stod(get_arg(argc, argv, "--P", "2.31"));
        double dt = std::stod(get_arg(argc, argv, "--dt", "0.01"));
        bool use_nvt = has_flag(argc, argv, "--nvt");
        double rho0 = std::stod(get_arg(argc, argv, "--rho", "1.0"));
        uint64_t seed = std::stoull(get_arg(argc, argv, "--seed", "1"));
        std::string in_cfg = get_arg(argc, argv, "--in", "");
        std::string out_cfg = get_arg(argc, argv, "--out", "glass.bin");
        std::string log_csv = get_arg(argc, argv, "--log", "");

        Sim s = [&]() {
            if (!in_cfg.empty()) {
                ConfigIO c;
                if (!load_config(in_cfg, c)) { std::cerr << "Failed to load " << in_cfg << "\n"; std::exit(2); }
                Sim tmp(c, seed);
                tmp.init_vel(T_start);
                return tmp;
            } else {
                Sim tmp(N, rho0, seed);
                tmp.relax_overlaps(600);
                tmp.init_vel(T_start);
                return tmp;
            }
        }();
        N = s.N;
        int md_mode = use_nvt ? 1 : 3;
        // Equilibrate briefly at T_start (100 tau is >> tau_alpha at T=0.35!)
        int eq_steps = (int)std::round(80.0 / dt);
        for (int k = 0; k < eq_steps; ++k) s.step_md(dt, md_mode, T_start, P, 1.0, 3.0);

        double total_t = (T_start - T_end) / gamma_c;
        long long total_steps = (long long)std::llround(total_t / dt);
        long long log_every = std::max(1LL, total_steps / 200);
        std::ofstream lg;
        if (!log_csv.empty()) {
            lg.open(log_csv);
            lg << "t,T_target,T,rho,P,PE\n";
        }
        for (long long step = 1; step <= total_steps; ++step) {
            double T_cur = T_start - gamma_c * (step * dt);
            if (T_cur < T_end) T_cur = T_end;
            s.step_md(dt, md_mode, T_cur, P, 1.0, 3.0);
            if (lg && (step % log_every == 0 || step == total_steps)) {
                lg << std::setprecision(7) << step * dt << "," << T_cur << "," << s.temp()
                   << "," << N / (s.L * s.L) << "," << s.pressure() << "," << s.pe / N << "\n";
            }
        }
        save_config(out_cfg, s.to_config(T_end, P));
        double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_wall0).count();
        printf("[COOL DONE] N=%d gamma=%.3e T=%.3f->%.3f rho=%.5f PE/N=%.5f P=%.4f wall=%.2fs\n",
               N, gamma_c, T_start, T_end, N / (s.L * s.L), s.pe / N, s.pressure(), sec);
        return 0;
    }

    if (mode == "heat") {
        // Pure MD heating (isothermal jump to T_h, or linear ramp gamma_h > 0)
        std::string in_cfg = get_arg(argc, argv, "--in", "");
        double T_h = std::stod(get_arg(argc, argv, "--T_h", "0.14"));
        double T_start = std::stod(get_arg(argc, argv, "--T_start", "-1"));
        double gamma_h = std::stod(get_arg(argc, argv, "--gamma_h", "0.0"));
        double P = std::stod(get_arg(argc, argv, "--P", "2.31"));
        double dt = std::stod(get_arg(argc, argv, "--dt", "0.01"));
        double t_max = std::stod(get_arg(argc, argv, "--t_max", "10000"));
        double cb_thresh = std::stod(get_arg(argc, argv, "--cb_thresh", "0.5"));
        double ac = std::stod(get_arg(argc, argv, "--ac", "1.47"));
        bool use_nvt = has_flag(argc, argv, "--nvt");
        bool save_snap = has_flag(argc, argv, "--snap");
        bool reset_after_exp = has_flag(argc, argv, "--reset_after_exp");
        bool s4_at_50_only = has_flag(argc, argv, "--s4_at_50_only");
        double xl_stop = std::stod(get_arg(argc, argv, "--xl_stop", "0.992"));
        uint64_t seed = std::stoull(get_arg(argc, argv, "--seed", "101"));
        std::string prefix = get_arg(argc, argv, "--prefix", "heat");

        ConfigIO c;
        if (!load_config(in_cfg, c)) { std::cerr << "Failed to load " << in_cfg << "\n"; return 2; }
        Sim s(c, seed);
        double T_init_target = (gamma_h > 0.0 && T_start > 0.0) ? T_start : T_h;
        s.init_vel(T_init_target);
        s.v_eps = 0.0; s.v_xi = 0.0; s.v_xi_p = 0.0;
        int md_mode = use_nvt ? 1 : 3;

        if (reset_after_exp && gamma_h == 0.0) {
            // Optional control check: measure C_B relative to quickly expanded state G
            int est = (int)std::round(2.0 / dt);
            for (int k = 0; k < est; ++k) s.step_md(dt, md_mode, T_h, P, 1.0, 3.0);
        }

        s.reset_unwrapped();
        std::vector<double> x0 = s.x, y0 = s.y;
        double L0 = s.L;
        std::vector<std::vector<int>> bonds;
        s.build_bonds(bonds);

        std::ofstream tr(prefix + "_trace.csv");
        tr << "t,T_target,T,rho,P,PE,CB,xl,xl_03,xl_07,Fs_cr\n";
        std::ofstream diag_s(prefix + "_diag.csv");
        diag_s << "t,T,L,L0,xl,cb_mean,var_b,var_cb,xl_cr,l_liq,l_gla,n_clus,n_clus_ge2,max_clus,Lp,Lp_ge2,d_nn,xl_grid,ac,mean_clus_sz,Lp_shuf,mean_sz_shuf\n";

        std::vector<double> all_ms = {0.02, 0.05, 0.10, 0.20, 0.35, 0.50, 0.65, 0.80, 0.90};
        std::vector<double> milestones;
        for (double m : all_ms) if (m <= xl_stop + 1e-6) milestones.push_back(m);
        size_t ms_idx = 0;
        bool snap_saved = false;
        std::vector<double> cb;
        long long total_steps = (long long)std::llround(t_max / dt);
        long long next_meas = std::max(1LL, (long long)std::round(0.2 / dt));
        double meas_fac = (gamma_h > 0.0) ? 1.03 : 1.05;
        long long max_lin_gap = (gamma_h > 0.0) ? (long long)std::round(1.0 / (gamma_h * dt) * 0.004) : (long long)std::round(25.0 / dt);
        if (max_lin_gap < 10) max_lin_gap = 10;
        long long ms_check_every = std::max(5LL, (long long)std::round(0.2 / dt));
        // Also measure frequently once xl starts rising so milestones are hit accurately!
        double t12 = -1, t90 = -1, t95 = -1, t99 = -1;
        double xl_prev = 0.0, t_prev = 0.0;

        auto interp = [](double x0v, double t0v, double x1v, double t1v, double xt) {
            return (x1v > x0v) ? (t0v + (t1v - t0v) * (xt - x0v) / (x1v - x0v)) : t1v;
        };

        for (long long step = 1; step <= total_steps; ++step) {
            double tcur = step * dt;
            double T_cur = (gamma_h > 0.0) ? (T_init_target + gamma_h * tcur) : T_h;
            s.step_md(dt, md_mode, T_cur, P, 1.0, 3.0);
            bool do_trace = (step >= next_meas || step == total_steps);
            bool do_ms_check = (ms_idx < milestones.size() && (step % ms_check_every == 0));
            if (do_trace || do_ms_check) {
                s.compute_cb(bonds, cb);
                double cbm = 0, xl = 0, xl03 = 0, xl07 = 0;
                for (double v : cb) {
                    cbm += v;
                    if (v <= cb_thresh) xl += 1.0;
                    if (v <= 0.3) xl03 += 1.0;
                    if (v <= 0.7) xl07 += 1.0;
                }
                cbm /= s.N; xl /= s.N; xl03 /= s.N; xl07 /= s.N;

                if (t12 < 0 && xl >= 0.50) t12 = interp(xl_prev, t_prev, xl, tcur, 0.50);
                if (t90 < 0 && xl >= 0.90) t90 = interp(xl_prev, t_prev, xl, tcur, 0.90);
                if (t95 < 0 && xl >= 0.95) t95 = interp(xl_prev, t_prev, xl, tcur, 0.95);
                if (t99 < 0 && xl >= 0.99) t99 = interp(xl_prev, t_prev, xl, tcur, 0.99);

                // Trigger spatial diag at milestone crossing
                bool hit_ms = false;
                if (ms_idx < milestones.size() && xl >= milestones[ms_idx]) {
                    hit_ms = true;
                    bool run_s4 = (!s4_at_50_only) || (milestones[ms_idx] >= 0.45 && milestones[ms_idx] <= 0.55);
                    s.compute_spatial_diag(prefix, tcur, T_cur, cb, x0, y0, L0, cb_thresh, ac, bonds, diag_s, run_s4);
                    if (save_snap && !snap_saved && xl >= 0.48) {
                        s.save_snapshot_cb(prefix + "_snap_xl05.csv", cb, tcur, xl);
                        snap_saved = true;
                    }
                    while (ms_idx < milestones.size() && xl >= milestones[ms_idx]) ms_idx++;
                }

                if (do_trace || hit_ms) {
                    double fscr = (step % 2 == 0 || xl > 0.01) ? s.compute_fs_cr(bonds, 6.9) : -1.0;
                    tr << std::setprecision(7) << tcur << "," << T_cur << "," << s.temp() << ","
                       << s.N / (s.L * s.L) << "," << s.pressure() << "," << s.pe / s.N << ","
                       << cbm << "," << xl << "," << xl03 << "," << xl07 << "," << fscr << "\n";
                    tr.flush();

                    // Adapt measurement spacing during active transformation
                    long long gap;
                    if (xl > 0.005 && xl < 0.96) {
                        double rate = (xl - xl_prev) / std::max(1e-9, tcur - t_prev);
                        if (rate > 1e-12) gap = (long long)std::round(0.018 / (rate * dt));
                        else gap = (long long)std::round(step * (meas_fac - 1.0));
                        gap = std::max(std::max(1LL, (long long)std::round(0.2 / dt)), std::min(gap, max_lin_gap));
                    } else {
                        gap = std::min(max_lin_gap, std::max(1LL, (long long)std::round(step * (meas_fac - 1.0))));
                    }
                    next_meas = step + gap;
                    xl_prev = xl; t_prev = tcur;
                }
                if (xl >= xl_stop) break;
            }
        }
        double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_wall0).count();
        printf("[HEAT DONE] %s N=%d T_h=%.4f gh=%.2e t12=%.2f t90=%.2f t95=%.2f t99=%.2f final_xl=%.4f wall=%.2fs\n",
               prefix.c_str(), s.N, T_h, gamma_h, t12, t90, t95, t99, xl_prev, sec);
        return 0;
    }

    if (mode == "front") {
        // Planar liquid slit invading glass matrix to measure v_2(T_h; T_f) (Herrero 2023 Fig. 3)
        std::string in_cfg = get_arg(argc, argv, "--in", "");
        double T_h = std::stod(get_arg(argc, argv, "--T_h", "0.14"));
        double P = std::stod(get_arg(argc, argv, "--P", "2.31"));
        double W0 = std::stod(get_arg(argc, argv, "--W0", "12.0")); // half-width of liquid slit
        double dt = std::stod(get_arg(argc, argv, "--dt", "0.01"));
        double t_max = std::stod(get_arg(argc, argv, "--t_max", "5000"));
        uint64_t seed = std::stoull(get_arg(argc, argv, "--seed", "202"));
        std::string out_csv = get_arg(argc, argv, "--out", "front.csv");

        ConfigIO c;
        if (!load_config(in_cfg, c)) { std::cerr << "Failed to load " << in_cfg << "\n"; return 2; }
        Sim s(c, seed);
        s.init_vel(T_h);
        // Quick NPT expansion to glass state G at (T_h, P)
        int est = (int)std::round(5.0 / dt);
        for (int k = 0; k < est; ++k) s.step_md(dt, 3, T_h, P, 1.0, 3.0);

        // Identify slit around x = L/2 with |x - L/2| < W0; freeze exterior
        double xmid = 0.5 * s.L;
        std::vector<uint8_t> frozen(s.N, 0);
        int n_liq0 = 0;
        for (int i = 0; i < s.N; ++i) {
            if (std::abs(s.x[i] - xmid) > W0) { frozen[i] = 1; s.vx[i] = 0; s.vy[i] = 0; }
            else n_liq0++;
        }
        // Melt slit at T=0.5 (NVT inside slit, gentle dt=0.002 to prevent boundary blowup)
        std::normal_distribution<double> g_hot(0.0, std::sqrt(0.5));
        double vx_s = 0, vy_s = 0; int nf = 0;
        for (int i = 0; i < s.N; ++i) if (!frozen[i]) { s.vx[i] = g_hot(s.rng); s.vy[i] = g_hot(s.rng); vx_s += s.vx[i]; vy_s += s.vy[i]; nf++; }
        if (nf > 0) { vx_s /= nf; vy_s /= nf; for (int i = 0; i < s.N; ++i) if (!frozen[i]) { s.vx[i] -= vx_s; s.vy[i] -= vy_s; } }
        s.v_xi = 0; s.v_xi_p = 0; s.v_eps = 0;
        int hot_steps = (int)std::round(25.0 / 0.005);
        for (int k = 0; k < hot_steps; ++k) s.step_md(0.005, 1, 0.5, P, 1.0, 3.0, &frozen);
        // Equilibrate slit at T_h
        std::normal_distribution<double> g_th(0.0, std::sqrt(T_h));
        for (int i = 0; i < s.N; ++i) if (!frozen[i]) { s.vx[i] = g_th(s.rng); s.vy[i] = g_th(s.rng); }
        s.v_xi = 0; s.v_xi_p = 0; s.v_eps = 0;
        int eq_steps = (int)std::round(30.0 / 0.005);
        for (int k = 0; k < eq_steps; ++k) s.step_md(0.005, 1, T_h, P, 1.0, 3.0, &frozen);

        // Unfreeze all and initialize glass velocities at T_h
        for (int i = 0; i < s.N; ++i) if (frozen[i]) { s.vx[i] = g_th(s.rng); s.vy[i] = g_th(s.rng); }
        s.zero_com_vel();
        s.v_eps = 0; s.v_xi = 0; s.v_xi_p = 0;
        s.reset_unwrapped();
        std::vector<std::vector<int>> bonds;
        s.build_bonds(bonds);
        std::vector<double> cb;

        std::ofstream out(out_csv);
        out << "t,T,L,xl,xl_bulk,w_eff\n";
        long long total_steps = (long long)std::llround(t_max / dt);
        long long meas_every = std::max(1LL, (long long)std::round(std::min(20.0, t_max / 100.0) / dt));
        for (long long step = 1; step <= total_steps; ++step) {
            s.step_md(dt, 3, T_h, P, 1.0, 3.0);
            if (step % meas_every == 0 || step == total_steps) {
                s.compute_cb(bonds, cb);
                int nl = 0, nb = 0, nb_l = 0;
                for (int i = 0; i < s.N; ++i) {
                    if (cb[i] <= 0.5) nl++;
                    if (std::abs(s.x[i] - 0.5 * s.L) > 0.38 * s.L) {
                        nb++;
                        if (cb[i] <= 0.5) nb_l++;
                    }
                }
                double xl = (double)nl / s.N;
                double xlb = (nb > 0) ? (double)nb_l / nb : 0.0;
                // Two fronts: total liquid width = xl * L -> each front moves by 0.5 * xl * L
                double w_eff = 0.5 * xl * s.L;
                out << std::setprecision(7) << step * dt << "," << s.temp() << "," << s.L
                    << "," << xl << "," << xlb << "," << w_eff << "\n";
                out.flush();
                if (xl > 0.65 || xlb > 0.15) break;
            }
        }
        double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_wall0).count();
        printf("[FRONT DONE] N=%d T_h=%.4f W0=%.1f wall=%.2fs\n", s.N, T_h, W0, sec);
        return 0;
    }

    std::cerr << "Unknown mode: " << mode << "\n";
    return 1;
}
