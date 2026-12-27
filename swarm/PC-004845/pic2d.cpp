// 2D3V Relativistic Electromagnetic PIC code (Yee + Boris + Villasenor-Buneman
// exact charge-conserving current deposition) for guide-field magnetic reconnection
// and non-reconnecting current-sheet controls (PC-004845).
//
// Units: c = 1, m_e = 1, e = 1, eps0 = 1, mu0 = 1, n0 = 1, d_e = 1, w_pe0 = 1.
// Coordinates: x (== L, periodic [0, Lx)), z (== N, conducting walls [0, Lz]),
//              y (== M, invariant out-of-plane direction).
// Right-handed (x, y, z) == (L, M, N) -> x cross y = z, y cross z = x, z cross x = y.
// Wait: L cross M = N, M cross N = L, N cross L = M -> exact match to (x, y, z)!
//
// Build: g++ -O3 -std=c++17 -fopenmp -march=native pic2d.cpp -o pic2d
// Run:   OMP_NUM_THREADS=4 ./pic2d --mode recon --eq ff --bg 2.0 --mi 25 ...

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <random>
#include <string>
#include <sys/stat.h>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

struct Config {
    std::string mode = "recon";     // recon | eq_ctrl | wave_ctrl | thin_ctrl | shear_ctrl
    std::string eq = "ff";          // ff (force-free) | harris
    std::string outdir = "out";
    double mi = 25.0;               // m_i / m_e
    double wpe_wce = 1.5;           // w_pe0 / w_ce0 -> B0 = 1 / wpe_wce
    double bg_ratio = 2.0;          // B_g / B0
    double beta_e = 0.4;            // upstream electron beta_e based on B0^2 (2 n0 Te / B0^2)
    double ti_te = 1.0;             // T_i / T_e
    double nb = 0.2;                // Harris background density ratio n_b / n0
    double Lx_di = 20.0;
    double Lz_di = 10.0;
    double delta_di = 0.5;          // current sheet half-width in d_i (or d_e if thin_ctrl)
    double delta_de = -1.0;         // override delta in d_e if > 0
    double dx = 0.5;                // in d_e
    double cfl = 0.85;              // fraction of 2D Yee CFL dt_cfl = 1/sqrt(1/dx^2+1/dz^2)
    double t_end_ci = 25.0;         // end time in Omega_ci0^{-1}
    double snap_dt_ci = 2.5;        // snapshot interval in Omega_ci0^{-1}
    int ppc = 100;                  // particles per cell per species (at n=1)
    double psi0_fac = 0.1;          // reconnection perturbation psi0 / (B0 * d_i)
    double wave_amp = 0.15;         // wave_ctrl: delta B / B0 (or shear flow amp)
    double wave_kx_m = 2.0;         // wave_ctrl: mode number in x
    int smooth_passes = 2;          // 1-2-1 binomial current smoothing passes
    int diag_every = 50;            // time-series diagnostic interval
    int avg_steps = 80;             // steps to time-average E,B (every step) & moments (every 4 steps) before each snap
    uint64_t seed = 42;
    int save_all_snaps = 0;
};

static double get_arg(int& i, int argc, char** argv) {
    if (i + 1 >= argc) { std::cerr << "Missing value for " << argv[i] << "\n"; exit(1); }
    return std::atof(argv[++i]);
}
static std::string get_sarg(int& i, int argc, char** argv) {
    if (i + 1 >= argc) { std::cerr << "Missing value for " << argv[i] << "\n"; exit(1); }
    return std::string(argv[++i]);
}

Config parse_args(int argc, char** argv) {
    Config c;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--mode") c.mode = get_sarg(i, argc, argv);
        else if (a == "--eq") c.eq = get_sarg(i, argc, argv);
        else if (a == "--outdir") c.outdir = get_sarg(i, argc, argv);
        else if (a == "--mi") c.mi = get_arg(i, argc, argv);
        else if (a == "--wpe_wce") c.wpe_wce = get_arg(i, argc, argv);
        else if (a == "--bg") c.bg_ratio = get_arg(i, argc, argv);
        else if (a == "--beta_e") c.beta_e = get_arg(i, argc, argv);
        else if (a == "--ti_te") c.ti_te = get_arg(i, argc, argv);
        else if (a == "--nb") c.nb = get_arg(i, argc, argv);
        else if (a == "--Lx_di") c.Lx_di = get_arg(i, argc, argv);
        else if (a == "--Lz_di") c.Lz_di = get_arg(i, argc, argv);
        else if (a == "--delta_di") c.delta_di = get_arg(i, argc, argv);
        else if (a == "--delta_de") c.delta_de = get_arg(i, argc, argv);
        else if (a == "--dx") c.dx = get_arg(i, argc, argv);
        else if (a == "--cfl") c.cfl = get_arg(i, argc, argv);
        else if (a == "--t_end") c.t_end_ci = get_arg(i, argc, argv);
        else if (a == "--snap_dt") c.snap_dt_ci = get_arg(i, argc, argv);
        else if (a == "--ppc") c.ppc = (int)get_arg(i, argc, argv);
        else if (a == "--psi0") c.psi0_fac = get_arg(i, argc, argv);
        else if (a == "--wave_amp") c.wave_amp = get_arg(i, argc, argv);
        else if (a == "--wave_kx") c.wave_kx_m = get_arg(i, argc, argv);
        else if (a == "--smooth") c.smooth_passes = (int)get_arg(i, argc, argv);
        else if (a == "--diag_every") c.diag_every = (int)get_arg(i, argc, argv);
        else if (a == "--avg_steps") c.avg_steps = (int)get_arg(i, argc, argv);
        else if (a == "--seed") c.seed = (uint64_t)std::strtoull(get_sarg(i, argc, argv).c_str(), nullptr, 10);
        else if (a == "--save_all_snaps") c.save_all_snaps = (int)get_arg(i, argc, argv);
        else { std::cerr << "Unknown arg: " << a << "\n"; exit(1); }
    }
    return c;
}

struct Particles {
    std::vector<double> x, z, ux, uy, uz, w;
    double q = -1.0, m = 1.0;
    size_t size() const { return x.size(); }
};

struct Grid {
    int nx, nz;
    double dx, dz, Lx, Lz;
    // Stride = nz1 = nz + 1
    int nz1;
    std::vector<double> Ex, Ey, Ez, Bx, By, Bz;
    std::vector<double> Jx, Jy, Jz, tmp;
    std::vector<double> rho;

    Grid(int nx_, int nz_, double dx_, double dz_)
        : nx(nx_), nz(nz_), dx(dx_), dz(dz_), Lx(nx_*dx_), Lz(nz_*dz_), nz1(nz_+1),
          Ex(nx_*nz1, 0), Ey(nx_*nz1, 0), Ez(nx_*nz1, 0),
          Bx(nx_*nz1, 0), By(nx_*nz1, 0), Bz(nx_*nz1, 0),
          Jx(nx_*nz1, 0), Jy(nx_*nz1, 0), Jz(nx_*nz1, 0),
          tmp(nx_*nz1, 0), rho(nx_*nz1, 0) {}

    inline int idx(int i, int j) const {
        if (i < 0) i += nx;
        else if (i >= nx) i -= nx;
        return i * nz1 + j;
    }
    inline int wrapi(int i) const {
        i %= nx;
        if (i < 0) i += nx;
        return i;
    }
};

// Deposit a single sub-segment from (x0,z0) to (x1,z1) lying inside one cell [i, i+1] x [j, j+1]
// (x0,x1 already mapped into [i*dx, (i+1)*dx], z0,z1 in [j*dz, (j+1)*dz]).
static inline void deposit_subseg(
    std::vector<double>& Jx, std::vector<double>& Jy, std::vector<double>& Jz,
    int nx, int nz1, double inv_dx, double inv_dz, double inv_dt,
    int i, int j, double u0, double w0, double u1, double w1,
    double q, double vy, double frac)
{
    int ip1 = (i + 1 == nx) ? 0 : i + 1;
    double du = u1 - u0;
    double dw = w1 - w0;
    double ubar = 0.5 * (u0 + u1);
    double wbar = 0.5 * (w0 + w1);
    double cx = q * inv_dt * inv_dz;
    double cz = q * inv_dt * inv_dx;
    double cy = q * vy * frac * inv_dx * inv_dz;

    Jx[i * nz1 + j]       += cx * du * (1.0 - wbar);
    Jx[i * nz1 + j + 1]   += cx * du * wbar;
    Jz[i * nz1 + j]       += cz * dw * (1.0 - ubar);
    Jz[ip1 * nz1 + j]     += cz * dw * ubar;

    Jy[i * nz1 + j]       += cy * (1.0 - ubar) * (1.0 - wbar);
    Jy[ip1 * nz1 + j]     += cy * ubar * (1.0 - wbar);
    Jy[i * nz1 + j + 1]   += cy * (1.0 - ubar) * wbar;
    Jy[ip1 * nz1 + j + 1] += cy * ubar * wbar;
}

// Recursively split a segment (x0,z0)->(x1,z1) at grid cell boundaries (exact VB).
static inline void deposit_segment_exact(
    std::vector<double>& Jx, std::vector<double>& Jy, std::vector<double>& Jz,
    int nx, int nz, int nz1, double dx, double dz, double inv_dx, double inv_dz, double inv_dt,
    double x0, double z0, double x1, double z1, double q, double vy, double total_frac)
{
    // Break at integer cell crossings in x and z using parametric t in [0,1]
    double rx0 = x0 * inv_dx, rx1 = x1 * inv_dx;
    double rz0 = z0 * inv_dz, rz1 = z1 * inv_dz;
    // Fast path for non-negative coordinates staying inside a single cell (vast majority of particles)
    if (rx0 >= 0.0 && rx1 >= 0.0 && rz0 >= 0.0 && rz1 >= 0.0) {
        int ci0 = (int)rx0, ci1 = (int)rx1;
        int cj0 = (int)rz0, cj1 = (int)rz1;
        if (ci0 == ci1 && cj0 == cj1) {
            int wi = (ci0 >= nx) ? (ci0 - nx) : ci0;
            if (wi >= nx) wi %= nx;
            int cj = (cj0 >= nz) ? (nz - 1) : cj0;
            double u0 = rx0 - ci0, u1 = rx1 - ci0;
            double w0 = rz0 - cj0, w1 = rz1 - cj0;
            if (cj0 >= nz) { w0 = 1.0; w1 = 1.0; }
            deposit_subseg(Jx, Jy, Jz, nx, nz1, inv_dx, inv_dz, inv_dt,
                           wi, cj, u0, w0, u1, w1, q, vy, total_frac);
            return;
        }
    }
    int ci0 = (int)std::floor(rx0), ci1 = (int)std::floor(rx1);
    int cj0 = (int)std::floor(rz0), cj1 = (int)std::floor(rz1);
    if (ci0 == ci1 && cj0 == cj1) {
        int wi = ci0 % nx;
        if (wi < 0) wi += nx;
        int cj = cj0;
        if (cj < 0) cj = 0;
        if (cj >= nz) cj = nz - 1;
        double u0 = std::max(0.0, std::min(1.0, rx0 - ci0));
        double u1 = std::max(0.0, std::min(1.0, rx1 - ci0));
        double w0 = std::max(0.0, std::min(1.0, rz0 - cj0));
        double w1 = std::max(0.0, std::min(1.0, rz1 - cj0));
        deposit_subseg(Jx, Jy, Jz, nx, nz1, inv_dx, inv_dz, inv_dt,
                       wi, cj, u0, w0, u1, w1, q, vy, total_frac);
        return;
    }
    double ts[8];
    int nt = 0;
    ts[nt++] = 0.0;
    double d_rx = rx1 - rx0, d_rz = rz1 - rz0;

    if (std::fabs(d_rx) > 1e-14) {
        int cmin = (int)std::floor(std::min(rx0, rx1));
        int cmax = (int)std::floor(std::max(rx0, rx1));
        for (int k = cmin + 1; k <= cmax; ++k) {
            double t = (k - rx0) / d_rx;
            if (t > 1e-12 && t < 1.0 - 1e-12 && nt < 7) ts[nt++] = t;
        }
    }
    if (std::fabs(d_rz) > 1e-14) {
        int cmin = (int)std::floor(std::min(rz0, rz1));
        int cmax = (int)std::floor(std::max(rz0, rz1));
        for (int k = cmin + 1; k <= cmax; ++k) {
            double t = (k - rz0) / d_rz;
            if (t > 1e-12 && t < 1.0 - 1e-12 && nt < 7) ts[nt++] = t;
        }
    }
    ts[nt++] = 1.0;
    // Insertion sort tiny array
    for (int a = 1; a < nt; ++a) {
        double v = ts[a];
        int b = a - 1;
        while (b >= 0 && ts[b] > v) { ts[b + 1] = ts[b]; --b; }
        ts[b + 1] = v;
    }

    for (int s = 0; s < nt - 1; ++s) {
        double ta = ts[s], tb = ts[s + 1];
        double dt_frac = tb - ta;
        if (dt_frac <= 1e-14) continue;
        double ax = rx0 + ta * d_rx, bx = rx0 + tb * d_rx;
        double az = rz0 + ta * d_rz, bz = rz0 + tb * d_rz;
        double mx = 0.5 * (ax + bx), mz = 0.5 * (az + bz);
        int ci = (int)std::floor(mx);
        int cj = (int)std::floor(mz);
        double u0 = ax - ci, u1 = bx - ci;
        double w0 = az - cj, w1 = bz - cj;
        // Clamp tiny rounding errors into [0,1]
        u0 = std::max(0.0, std::min(1.0, u0));
        u1 = std::max(0.0, std::min(1.0, u1));
        w0 = std::max(0.0, std::min(1.0, w0));
        w1 = std::max(0.0, std::min(1.0, w1));
        int wi = ci % nx;
        if (wi < 0) wi += nx;
        if (cj < 0) cj = 0;
        if (cj >= nz) cj = nz - 1;
        deposit_subseg(Jx, Jy, Jz, nx, nz1, inv_dx, inv_dz, inv_dt,
                       wi, cj, u0, w0, u1, w1, q, vy, total_frac * dt_frac);
    }
}

// Staggered CIC field interpolation at (x, z) in [0, Lx) x [0, Lz].
// Conducting wall parity: Ex, Ey, Bz odd at z=0, Lz (zero on wall);
//                         Ez, Bx, By even at z=0, Lz (zero normal derivative).
static inline double interp_stag(
    const std::vector<double>& F, int nx, int nz, int nz1,
    double sx, double sz, bool half_x, bool half_z, bool odd_z)
{
    double fx = half_x ? (sx - 0.5) : sx;
    double fz = half_z ? (sz - 0.5) : sz;
    int i0 = (int)std::floor(fx);
    double ax = fx - i0;
    int iw0 = i0 % nx; if (iw0 < 0) iw0 += nx;
    int iw1 = (iw0 + 1 == nx) ? 0 : iw0 + 1;

    int j0 = (int)std::floor(fz);
    double az = fz - j0;
    int j1 = j0 + 1;

    auto sample = [&](int iw, int j) -> double {
        if (half_z) {
            // values defined at j = 0 .. nz-1 (at z = j+0.5)
            if (j < 0) return odd_z ? -F[iw * nz1 + (-j - 1)] : F[iw * nz1 + (-j - 1)];
            if (j >= nz) return odd_z ? -F[iw * nz1 + (2 * nz - 1 - j)] : F[iw * nz1 + (2 * nz - 1 - j)];
            return F[iw * nz1 + j];
        } else {
            // values defined at j = 0 .. nz
            if (j < 0) return odd_z ? -F[iw * nz1 + (-j)] : F[iw * nz1 + (-j)];
            if (j > nz) return odd_z ? -F[iw * nz1 + (2 * nz - j)] : F[iw * nz1 + (2 * nz - j)];
            return F[iw * nz1 + j];
        }
    };

    double v00 = sample(iw0, j0), v10 = sample(iw1, j0);
    double v01 = sample(iw0, j1), v11 = sample(iw1, j1);
    return (1.0 - ax) * (1.0 - az) * v00 + ax * (1.0 - az) * v10
         + (1.0 - ax) * az * v01 + ax * az * v11;
}

void smooth_array(std::vector<double>& F, std::vector<double>& tmp, int nx, int nz, int nz1, bool wall_zero, bool half_z) {
    // 1-2-1 smoothing in x
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < nx; ++i) {
        int im = (i == 0) ? nx - 1 : i - 1;
        int ip = (i + 1 == nx) ? 0 : i + 1;
        int jmax = half_z ? nz : nz + 1;
        for (int j = 0; j < jmax; ++j) {
            tmp[i * nz1 + j] = 0.25 * F[im * nz1 + j] + 0.5 * F[i * nz1 + j] + 0.25 * F[ip * nz1 + j];
        }
    }
    // 1-2-1 smoothing in z (respect wall parity)
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < nx; ++i) {
        int base = i * nz1;
        if (half_z) {
            for (int j = 0; j < nz; ++j) {
                double fm = (j == 0) ? (wall_zero ? -tmp[base + 0] : tmp[base + 0]) : tmp[base + j - 1];
                double fp = (j == nz - 1) ? (wall_zero ? -tmp[base + nz - 1] : tmp[base + nz - 1]) : tmp[base + j + 1];
                F[base + j] = 0.25 * fm + 0.5 * tmp[base + j] + 0.25 * fp;
            }
        } else {
            for (int j = 0; j <= nz; ++j) {
                if (wall_zero && (j == 0 || j == nz)) { F[base + j] = 0.0; continue; }
                double fm = (j == 0) ? tmp[base + 1] : tmp[base + j - 1];
                double fp = (j == nz) ? tmp[base + nz - 1] : tmp[base + j + 1];
                F[base + j] = 0.25 * fm + 0.5 * tmp[base + j] + 0.25 * fp;
            }
        }
    }
}

void push_and_deposit(Particles& sp, Grid& g, double dt,
                      std::vector<std::vector<double>>& Jx_t,
                      std::vector<std::vector<double>>& Jy_t,
                      std::vector<std::vector<double>>& Jz_t) {
    const int nx = g.nx, nz = g.nz, nz1 = g.nz1;
    const double dx = g.dx, dz = g.dz, Lx = g.Lx, Lz = g.Lz;
    const double inv_dx = 1.0 / dx, inv_dz = 1.0 / dz, inv_dt = 1.0 / dt;
    const double qm_half_dt = 0.5 * (sp.q / sp.m) * dt;
    const size_t N = sp.size();

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        auto& Jx = Jx_t[tid];
        auto& Jy = Jy_t[tid];
        auto& Jz = Jz_t[tid];

        #pragma omp for schedule(static)
        for (size_t p = 0; p < N; ++p) {
            double x0 = sp.x[p], z0 = sp.z[p];
            double sx = x0 * inv_dx, sz = z0 * inv_dz;

            // Hoisted exact staggered CIC field interpolation (matches interp_stag identically)
            int i0 = (int)sx;
            if (i0 >= nx) i0 = nx - 1;
            int i1 = (i0 + 1 == nx) ? 0 : i0 + 1;
            double ax = sx - i0, mx = 1.0 - ax;

            double fx = sx - 0.5;
            int ih0, ih1; double axh;
            if (fx < 0.0) { ih0 = nx - 1; ih1 = 0; axh = fx + 1.0; }
            else { ih0 = (int)fx; ih1 = (ih0 + 1 == nx) ? 0 : ih0 + 1; axh = fx - ih0; }
            double mxh = 1.0 - axh;

            int j0, j1; double az;
            if (sz >= nz) { j0 = nz - 1; j1 = nz; az = 1.0; }
            else { j0 = (int)sz; j1 = j0 + 1; az = sz - j0; }
            double mz = 1.0 - az;

            double fz = sz - 0.5;
            int jh0, jh1; double azh;
            if (fz < 0.0) { jh0 = 0; jh1 = 0; azh = fz + 1.0; }
            else if (fz >= nz - 1) { jh0 = nz - 1; jh1 = nz - 1; azh = fz - (nz - 1); }
            else { jh0 = (int)fz; jh1 = jh0 + 1; azh = fz - jh0; }
            double mzh = 1.0 - azh;

            int b0 = i0 * nz1, b1 = i1 * nz1;
            int bh0 = ih0 * nz1, bh1 = ih1 * nz1;

            double w_ii_00 = mx * mz,   w_ii_10 = ax * mz,   w_ii_01 = mx * az,   w_ii_11 = ax * az;
            double w_hi_00 = mxh * mz,  w_hi_10 = axh * mz,  w_hi_01 = mxh * az,  w_hi_11 = axh * az;
            double w_ih_00 = mx * mzh,  w_ih_10 = ax * mzh,  w_ih_01 = mx * azh,  w_ih_11 = ax * azh;
            double w_hh_00 = mxh * mzh, w_hh_10 = axh * mzh, w_hh_01 = mxh * azh, w_hh_11 = axh * azh;

            double ex = w_hi_00*g.Ex[bh0+j0]  + w_hi_10*g.Ex[bh1+j0]  + w_hi_01*g.Ex[bh0+j1]  + w_hi_11*g.Ex[bh1+j1];
            double ey = w_ii_00*g.Ey[b0+j0]   + w_ii_10*g.Ey[b1+j0]   + w_ii_01*g.Ey[b0+j1]   + w_ii_11*g.Ey[b1+j1];
            double ez = w_ih_00*g.Ez[b0+jh0]  + w_ih_10*g.Ez[b1+jh0]  + w_ih_01*g.Ez[b0+jh1]  + w_ih_11*g.Ez[b1+jh1];
            double bx = w_ih_00*g.Bx[b0+jh0]  + w_ih_10*g.Bx[b1+jh0]  + w_ih_01*g.Bx[b0+jh1]  + w_ih_11*g.Bx[b1+jh1];
            double by = w_hh_00*g.By[bh0+jh0] + w_hh_10*g.By[bh1+jh0] + w_hh_01*g.By[bh0+jh1] + w_hh_11*g.By[bh1+jh1];
            double bz = w_hi_00*g.Bz[bh0+j0]  + w_hi_10*g.Bz[bh1+j0]  + w_hi_01*g.Bz[bh0+j1]  + w_hi_11*g.Bz[bh1+j1];

            // Relativistic Boris pusher
            double uxm = sp.ux[p] + qm_half_dt * ex;
            double uym = sp.uy[p] + qm_half_dt * ey;
            double uzm = sp.uz[p] + qm_half_dt * ez;

            double gamma = std::sqrt(1.0 + uxm*uxm + uym*uym + uzm*uzm);
            double fac = qm_half_dt / gamma;
            double tx = fac * bx, ty = fac * by, tz = fac * bz;
            double t2 = tx*tx + ty*ty + tz*tz;
            double sf = 2.0 / (1.0 + t2);
            double sx_b = sf * tx, sy_b = sf * ty, sz_b = sf * tz;

            double uxp = uxm + (uym * tz - uzm * ty);
            double uyp = uym + (uzm * tx - uxm * tz);
            double uzp = uzm + (uxm * ty - uym * tx);

            double ux1 = uxm + (uyp * sz_b - uzp * sy_b) + qm_half_dt * ex;
            double uy1 = uym + (uzp * sx_b - uxp * sz_b) + qm_half_dt * ey;
            double uz1 = uzm + (uxp * sy_b - uyp * sx_b) + qm_half_dt * ez;

            double g1 = std::sqrt(1.0 + ux1*ux1 + uy1*uy1 + uz1*uz1);
            double inv_g1 = 1.0 / g1;
            double vx = ux1 * inv_g1, vy = uy1 * inv_g1, vz = uz1 * inv_g1;

            double x1 = x0 + vx * dt;
            double z1 = z0 + vz * dt;
            double qw = sp.q * sp.w[p];

            // Handle specular wall reflection in z with exact split-segment deposit
            if (z1 < 0.0) {
                double f1 = z0 / (z0 - z1);
                double xm = x0 + f1 * (x1 - x0);
                deposit_segment_exact(Jx, Jy, Jz, nx, nz, nz1, dx, dz, inv_dx, inv_dz, inv_dt,
                                      x0, z0, xm, 0.0, qw, vy, f1);
                z1 = -z1;
                if (z1 > Lz) z1 = 2.0 * Lz - z1;
                deposit_segment_exact(Jx, Jy, Jz, nx, nz, nz1, dx, dz, inv_dx, inv_dz, inv_dt,
                                      xm, 0.0, x1, z1, qw, vy, 1.0 - f1);
                uz1 = -uz1;
            } else if (z1 > Lz) {
                double f1 = (Lz - z0) / (z1 - z0);
                double xm = x0 + f1 * (x1 - x0);
                deposit_segment_exact(Jx, Jy, Jz, nx, nz, nz1, dx, dz, inv_dx, inv_dz, inv_dt,
                                      x0, z0, xm, Lz, qw, vy, f1);
                z1 = 2.0 * Lz - z1;
                if (z1 < 0.0) z1 = -z1;
                deposit_segment_exact(Jx, Jy, Jz, nx, nz, nz1, dx, dz, inv_dx, inv_dz, inv_dt,
                                      xm, Lz, x1, z1, qw, vy, 1.0 - f1);
                uz1 = -uz1;
            } else {
                deposit_segment_exact(Jx, Jy, Jz, nx, nz, nz1, dx, dz, inv_dx, inv_dz, inv_dt,
                                      x0, z0, x1, z1, qw, vy, 1.0);
            }

            // Wrap x periodically into [0, Lx)
            if (x1 >= Lx) x1 -= Lx;
            else if (x1 < 0.0) x1 += Lx;
            if (x1 >= Lx) x1 = std::fmod(x1, Lx);
            if (x1 < 0.0) x1 = 0.0;
            z1 = std::max(0.0, std::min(Lz, z1));

            sp.x[p] = x1; sp.z[p] = z1;
            sp.ux[p] = ux1; sp.uy[p] = uy1; sp.uz[p] = uz1;
        }
    }
}

void push_vel_back_half(Particles& sp, const Grid& g, double dt) {
    const int nx = g.nx, nz = g.nz, nz1 = g.nz1;
    const double inv_dx = 1.0 / g.dx, inv_dz = 1.0 / g.dz;
    const double qm_half_dt = -0.5 * (sp.q / sp.m) * dt;
    const size_t N = sp.size();
    #pragma omp parallel for schedule(static)
    for (size_t p = 0; p < N; ++p) {
        double sx = sp.x[p] * inv_dx, sz = sp.z[p] * inv_dz;
        double ex = interp_stag(g.Ex, nx, nz, nz1, sx, sz, true,  false, true);
        double ey = interp_stag(g.Ey, nx, nz, nz1, sx, sz, false, false, true);
        double ez = interp_stag(g.Ez, nx, nz, nz1, sx, sz, false, true,  false);
        double bx = interp_stag(g.Bx, nx, nz, nz1, sx, sz, false, true,  false);
        double by = interp_stag(g.By, nx, nz, nz1, sx, sz, true,  true,  false);
        double bz = interp_stag(g.Bz, nx, nz, nz1, sx, sz, true,  false, true);
        double uxm = sp.ux[p] + qm_half_dt * ex;
        double uym = sp.uy[p] + qm_half_dt * ey;
        double uzm = sp.uz[p] + qm_half_dt * ez;
        double gamma = std::sqrt(1.0 + uxm*uxm + uym*uym + uzm*uzm);
        double fac = qm_half_dt / gamma;
        double tx = fac * bx, ty = fac * by, tz = fac * bz;
        double sf = 2.0 / (1.0 + tx*tx + ty*ty + tz*tz);
        double uxp = uxm + (uym * tz - uzm * ty);
        double uyp = uym + (uzm * tx - uxm * tz);
        double uzp = uzm + (uxm * ty - uym * tx);
        sp.ux[p] = uxm + (uyp * sf * tz - uzp * sf * ty) + qm_half_dt * ex;
        sp.uy[p] = uym + (uzp * sf * tx - uxp * sf * tz) + qm_half_dt * ey;
        sp.uz[p] = uzm + (uxp * sf * ty - uyp * sf * tx) + qm_half_dt * ez;
    }
}

void deposit_rho(const Particles& sp, Grid& g, bool clear) {
    if (clear) std::fill(g.rho.begin(), g.rho.end(), 0.0);
    const int nx = g.nx, nz = g.nz, nz1 = g.nz1;
    const double inv_dx = 1.0 / g.dx, inv_dz = 1.0 / g.dz, inv_vol = inv_dx * inv_dz;
    int nt = omp_get_max_threads();
    std::vector<std::vector<double>> rt(nt, std::vector<double>(nx * nz1, 0.0));
    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        auto& r = rt[tid];
        #pragma omp for schedule(static)
        for (size_t p = 0; p < sp.size(); ++p) {
            double sx = sp.x[p] * inv_dx, sz = sp.z[p] * inv_dz;
            int i0 = (int)std::floor(sx); double ax = sx - i0;
            i0 %= nx; if (i0 < 0) i0 += nx;
            int i1 = (i0 + 1 == nx) ? 0 : i0 + 1;
            int j0 = (int)std::floor(sz); double az = sz - j0;
            if (j0 < 0) { j0 = 0; az = 0.0; }
            if (j0 >= nz) { j0 = nz - 1; az = 1.0; }
            double qw = sp.q * sp.w[p] * inv_vol;
            r[i0 * nz1 + j0]     += qw * (1 - ax) * (1 - az);
            r[i1 * nz1 + j0]     += qw * ax * (1 - az);
            r[i0 * nz1 + j0 + 1] += qw * (1 - ax) * az;
            r[i1 * nz1 + j0 + 1] += qw * ax * az;
        }
    }
    for (int t = 0; t < nt; ++t) {
        for (size_t k = 0; k < g.rho.size(); ++k) g.rho[k] += rt[t][k];
    }
}

void write_f32_array(std::ofstream& ofs, const std::vector<double>& a) {
    std::vector<float> buf(a.size());
    for (size_t k = 0; k < a.size(); ++k) buf[k] = (float)a[k];
    ofs.write(reinterpret_cast<const char*>(buf.data()), buf.size() * sizeof(float));
}

struct SnapAccum {
    size_t M;
    int nf = 0, nm = 0;
    std::vector<double> Ex, Ey, Ez, Bx, By, Bz;
    std::vector<double> ne, uex, uey, uez, pex, pey, pez, mexx, meyy, mezz, mexy, mexz, meyz;
    std::vector<double> ni, uix, uiy, uiz;
    SnapAccum(size_t M_) : M(M_),
        Ex(M_,0), Ey(M_,0), Ez(M_,0), Bx(M_,0), By(M_,0), Bz(M_,0),
        ne(M_,0), uex(M_,0), uey(M_,0), uez(M_,0),
        pex(M_,0), pey(M_,0), pez(M_,0),
        mexx(M_,0), meyy(M_,0), mezz(M_,0), mexy(M_,0), mexz(M_,0), meyz(M_,0),
        ni(M_,0), uix(M_,0), uiy(M_,0), uiz(M_,0) {}
    void reset() {
        nf = 0; nm = 0;
        for (auto* v : {&Ex,&Ey,&Ez,&Bx,&By,&Bz,
                        &ne,&uex,&uey,&uez,&pex,&pey,&pez,&mexx,&meyy,&mezz,&mexy,&mexz,&meyz,
                        &ni,&uix,&uiy,&uiz})
            std::fill(v->begin(), v->end(), 0.0);
    }
    void add_fields(const Grid& g) {
        int nx = g.nx, nz = g.nz, nz1 = g.nz1;
        for (int i = 0; i < nx; ++i) {
            int im = (i == 0) ? nx - 1 : i - 1;
            for (int j = 0; j <= nz; ++j) {
                int k = i * nz1 + j;
                Ex[k] += 0.5 * (g.Ex[k] + g.Ex[im*nz1+j]);
                Ey[k] += g.Ey[k];
                Bz[k] += 0.5 * (g.Bz[k] + g.Bz[im*nz1+j]);
                double ezm = (j == 0) ? g.Ez[i*nz1+0] : g.Ez[k-1];
                double ezp = (j == nz) ? g.Ez[i*nz1+nz-1] : g.Ez[k];
                Ez[k] += 0.5 * (ezm + ezp);
                double bxm = (j == 0) ? g.Bx[i*nz1+0] : g.Bx[k-1];
                double bxp = (j == nz) ? g.Bx[i*nz1+nz-1] : g.Bx[k];
                Bx[k] += 0.5 * (bxm + bxp);
                double bym_l = (j == 0) ? g.By[im*nz1+0] : g.By[im*nz1+j-1];
                double byp_l = (j == nz) ? g.By[im*nz1+nz-1] : g.By[im*nz1+j];
                double bym_r = (j == 0) ? g.By[i*nz1+0] : g.By[k-1];
                double byp_r = (j == nz) ? g.By[i*nz1+nz-1] : g.By[k];
                By[k] += 0.25 * (bym_l + byp_l + bym_r + byp_r);
            }
        }
        nf++;
    }
    void add_moments(const Grid& g, const Particles& ele, const Particles& ion) {
        int nx = g.nx, nz = g.nz, nz1 = g.nz1;
        double inv_dx = 1.0 / g.dx, inv_dz = 1.0 / g.dz, inv_vol = inv_dx * inv_dz;
        for (size_t p = 0; p < ele.size(); ++p) {
            double sx = ele.x[p] * inv_dx, sz = ele.z[p] * inv_dz;
            int i0 = (int)std::floor(sx); double ax = sx - i0;
            i0 %= nx; if (i0 < 0) i0 += nx;
            int i1 = (i0 + 1 == nx) ? 0 : i0 + 1;
            int j0 = (int)std::floor(sz); double az = sz - j0;
            if (j0 < 0) { j0 = 0; az = 0.0; }
            if (j0 >= nz) { j0 = nz - 1; az = 1.0; }
            double w0 = ele.w[p] * inv_vol;
            double gam = std::sqrt(1.0 + ele.ux[p]*ele.ux[p] + ele.uy[p]*ele.uy[p] + ele.uz[p]*ele.uz[p]);
            double vx = ele.ux[p] / gam, vy = ele.uy[p] / gam, vz = ele.uz[p] / gam;
            double px = ele.m * ele.ux[p], py = ele.m * ele.uy[p], pz = ele.m * ele.uz[p];
            int ks[4] = { i0*nz1+j0, i1*nz1+j0, i0*nz1+j0+1, i1*nz1+j0+1 };
            double ws[4] = { w0*(1-ax)*(1-az), w0*ax*(1-az), w0*(1-ax)*az, w0*ax*az };
            for (int c_i = 0; c_i < 4; ++c_i) {
                int k = ks[c_i]; double wc = ws[c_i];
                ne[k] += wc;
                uex[k] += wc * vx; uey[k] += wc * vy; uez[k] += wc * vz;
                pex[k] += wc * px; pey[k] += wc * py; pez[k] += wc * pz;
                mexx[k] += wc * px * vx; meyy[k] += wc * py * vy; mezz[k] += wc * pz * vz;
                mexy[k] += wc * px * vy; mexz[k] += wc * px * vz; meyz[k] += wc * py * vz;
            }
        }
        for (size_t p = 0; p < ion.size(); ++p) {
            double sx = ion.x[p] * inv_dx, sz = ion.z[p] * inv_dz;
            int i0 = (int)std::floor(sx); double ax = sx - i0;
            i0 %= nx; if (i0 < 0) i0 += nx;
            int i1 = (i0 + 1 == nx) ? 0 : i0 + 1;
            int j0 = (int)std::floor(sz); double az = sz - j0;
            if (j0 < 0) { j0 = 0; az = 0.0; }
            if (j0 >= nz) { j0 = nz - 1; az = 1.0; }
            double w0 = ion.w[p] * inv_vol;
            double gam = std::sqrt(1.0 + ion.ux[p]*ion.ux[p] + ion.uy[p]*ion.uy[p] + ion.uz[p]*ion.uz[p]);
            double vx = ion.ux[p] / gam, vy = ion.uy[p] / gam, vz = ion.uz[p] / gam;
            int ks[4] = { i0*nz1+j0, i1*nz1+j0, i0*nz1+j0+1, i1*nz1+j0+1 };
            double ws[4] = { w0*(1-ax)*(1-az), w0*ax*(1-az), w0*(1-ax)*az, w0*ax*az };
            for (int c_i = 0; c_i < 4; ++c_i) {
                int k = ks[c_i]; double wc = ws[c_i];
                ni[k] += wc;
                uix[k] += wc * vx; uiy[k] += wc * vy; uiz[k] += wc * vz;
            }
        }
        nm++;
    }
    void write(const std::string& path, const Config& c, const Grid& g,
               double t_wpe, double t_ci, double B0, double vA0, double d_i) {
        int nx = g.nx, nz = g.nz, nz1 = g.nz1;
        double inf = 1.0 / std::max(nf, 1), inm = 1.0 / std::max(nm, 1);
        std::vector<double> Ex_o(M), Ey_o(M), Ez_o(M), Bx_o(M), By_o(M), Bz_o(M);
        std::vector<double> ne_o(M), uex_o(M), uey_o(M), uez_o(M);
        std::vector<double> Pexx(M,0), Peyy(M,0), Pezz(M,0), Pexy(M,0), Pexz(M,0), Peyz(M,0);
        std::vector<double> ni_o(M), uix_o(M), uiy_o(M), uiz_o(M);
        for (size_t k = 0; k < M; ++k) {
            Ex_o[k] = Ex[k]*inf; Ey_o[k] = Ey[k]*inf; Ez_o[k] = Ez[k]*inf;
            Bx_o[k] = Bx[k]*inf; By_o[k] = By[k]*inf; Bz_o[k] = Bz[k]*inf;
            int j = k % nz1;
            double wf = (j == 0 || j == nz) ? 2.0 * inm : inm;
            double n_e = ne[k] * wf; ne_o[k] = n_e;
            if (n_e > 1e-12) {
                double inv_n = 1.0 / n_e;
                double vx = uex[k]*wf*inv_n, vy = uey[k]*wf*inv_n, vz = uez[k]*wf*inv_n;
                uex_o[k] = vx; uey_o[k] = vy; uez_o[k] = vz;
                double pfx = pex[k]*wf, pfy = pey[k]*wf, pfz = pez[k]*wf;
                Pexx[k] = mexx[k]*wf - pfx*vx;
                Peyy[k] = meyy[k]*wf - pfy*vy;
                Pezz[k] = mezz[k]*wf - pfz*vz;
                Pexy[k] = mexy[k]*wf - 0.5*(pfx*vy + pfy*vx);
                Pexz[k] = mexz[k]*wf - 0.5*(pfx*vz + pfz*vx);
                Peyz[k] = meyz[k]*wf - 0.5*(pfy*vz + pfz*vy);
            }
            double n_i = ni[k] * wf; ni_o[k] = n_i;
            if (n_i > 1e-12) {
                double inv_n = 1.0 / n_i;
                uix_o[k] = uix[k]*wf*inv_n; uiy_o[k] = uiy[k]*wf*inv_n; uiz_o[k] = uiz[k]*wf*inv_n;
            }
        }
        std::ofstream ofs(path, std::ios::binary);
        int32_t hdr_i[4] = { nx, nz1, (int32_t)c.ppc, 20 };
        double hdr_d[12] = { g.dx, g.dz, g.Lx, g.Lz, t_wpe, t_ci, B0, vA0, d_i, c.mi, c.wpe_wce, c.bg_ratio };
        ofs.write(reinterpret_cast<const char*>(hdr_i), sizeof(hdr_i));
        ofs.write(reinterpret_cast<const char*>(hdr_d), sizeof(hdr_d));
        for (auto* arr : {&Ex_o,&Ey_o,&Ez_o,&Bx_o,&By_o,&Bz_o,
                          &ne_o,&uex_o,&uey_o,&uez_o,&Pexx,&Peyy,&Pezz,&Pexy,&Pexz,&Peyz,
                          &ni_o,&uix_o,&uiy_o,&uiz_o})
            write_f32_array(ofs, *arr);
        ofs.close();
    }
};

void save_snapshot(const std::string& path, const Config& c, const Grid& g,
                   const Particles& ele, const Particles& ion, double t_wpe, double t_ci,
                   double B0, double vA0, double d_i) {
    SnapAccum sa((size_t)g.nx * g.nz1);
    sa.add_fields(g);
    sa.add_moments(g, ele, ion);
    sa.write(path, c, g, t_wpe, t_ci, B0, vA0, d_i);
}

double compute_field_energy(const Grid& g) {
    double eE = 0.0, eB = 0.0;
    int nx = g.nx, nz = g.nz, nz1 = g.nz1;
    double vol = g.dx * g.dz;
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j <= nz; ++j) {
            double wt = (j == 0 || j == nz) ? 0.5 : 1.0;
            eE += wt * (g.Ex[i*nz1+j]*g.Ex[i*nz1+j] + g.Ey[i*nz1+j]*g.Ey[i*nz1+j]);
            eB += wt * (g.Bz[i*nz1+j]*g.Bz[i*nz1+j]);
            if (j < nz) {
                eE += g.Ez[i*nz1+j]*g.Ez[i*nz1+j];
                eB += g.Bx[i*nz1+j]*g.Bx[i*nz1+j] + g.By[i*nz1+j]*g.By[i*nz1+j];
            }
        }
    }
    return 0.5 * (eE + eB) * vol;
}

double compute_kin_energy(const Particles& sp) {
    double K = 0.0;
    #pragma omp parallel for reduction(+:K)
    for (size_t p = 0; p < sp.size(); ++p) {
        double u2 = sp.ux[p]*sp.ux[p] + sp.uy[p]*sp.uy[p] + sp.uz[p]*sp.uz[p];
        double gam = std::sqrt(1.0 + u2);
        K += sp.w[p] * sp.m * u2 / (gam + 1.0);
    }
    return K;
}

double max_divE_err(const Grid& g) {
    double mx = 0.0;
    double inv_dx = 1.0 / g.dx, inv_dz = 1.0 / g.dz;
    for (int i = 0; i < g.nx; ++i) {
        int im = (i == 0) ? g.nx - 1 : i - 1;
        for (int j = 1; j < g.nz; ++j) {
            double divE = (g.Ex[i*g.nz1+j] - g.Ex[im*g.nz1+j]) * inv_dx
                        + (g.Ez[i*g.nz1+j] - g.Ez[i*g.nz1+j-1]) * inv_dz;
            mx = std::max(mx, std::fabs(divE - g.rho[i*g.nz1+j]));
        }
    }
    return mx;
}

double max_divB_err(const Grid& g) {
    double mx = 0.0;
    double inv_dx = 1.0 / g.dx, inv_dz = 1.0 / g.dz;
    for (int i = 0; i < g.nx; ++i) {
        int ip = (i + 1 == g.nx) ? 0 : i + 1;
        for (int j = 0; j < g.nz; ++j) {
            double divB = (g.Bx[ip*g.nz1+j] - g.Bx[i*g.nz1+j]) * inv_dx
                        + (g.Bz[i*g.nz1+j+1] - g.Bz[i*g.nz1+j]) * inv_dz;
            mx = std::max(mx, std::fabs(divB));
        }
    }
    return mx;
}

// Reconnected flux psi = int_0^{Lx/2} B_z(x, z_mid) dx (half of max-min psi along midplane)
double compute_rec_flux(const Grid& g) {
    int jm = g.nz / 2;
    double psi = 0.0, pmin = 1e30, pmax = -1e30;
    for (int i = 0; i < g.nx; ++i) {
        pmin = std::min(pmin, psi);
        pmax = std::max(pmax, psi);
        psi += g.Bz[i * g.nz1 + jm] * g.dx;
    }
    return 0.5 * (pmax - pmin);
}

int main(int argc, char** argv) {
    Config c = parse_args(argc, argv);
    mkdir(c.outdir.c_str(), 0755);

    const double d_e = 1.0;
    const double d_i = std::sqrt(c.mi) * d_e;
    const double B0 = 1.0 / c.wpe_wce;      // since w_pe0=1, w_ce0=B0
    const double Bg = c.bg_ratio * B0;
    const double vA0 = B0 / std::sqrt(c.mi);
    const double w_ci0 = B0 / c.mi;
    const double delta = (c.delta_de > 0) ? c.delta_de : (c.mode == "thin_ctrl" ? 1.5 * d_e : c.delta_di * d_i);

    const double Lx = c.Lx_di * d_i;
    const double Lz = c.Lz_di * d_i;
    int nx = (int)std::round(Lx / c.dx);
    int nz = (int)std::round(Lz / c.dx);
    if (nx % 2) nx++;
    if (nz % 2) nz++;
    double dx = Lx / nx;
    double dz = Lz / nz;
    double dt_cfl = 1.0 / std::sqrt(1.0/(dx*dx) + 1.0/(dz*dz));
    double dt = c.cfl * dt_cfl;
    double t_end = c.t_end_ci / w_ci0;
    int nsteps = (int)std::ceil(t_end / dt);
    int snap_every = std::max(1, (int)std::round((c.snap_dt_ci / w_ci0) / dt));

    // Temperatures
    double Te, Ti;
    if (c.eq == "harris") {
        // n_hs(0) = 1.0, pressure balance 1.0 * (Te + Ti) = B0^2 / 2
        Te = 0.5 * B0 * B0 / (1.0 + c.ti_te);
        Ti = c.ti_te * Te;
    } else {
        // force-free: uniform n=1, beta_e = 2*n0*Te/B0^2
        Te = 0.5 * c.beta_e * B0 * B0;
        Ti = c.ti_te * Te;
    }
    double vte = std::sqrt(Te);
    double vti = std::sqrt(Ti / c.mi);
    double lamD = vte; // w_pe0 = 1

    std::cout << "PIC2D mode=" << c.mode << " eq=" << c.eq << " Bg/B0=" << c.bg_ratio
              << " mi/me=" << c.mi << " wpe/wce=" << c.wpe_wce
              << " nx=" << nx << " nz=" << nz << " dx=" << dx << " lamD=" << lamD
              << " dt=" << dt << " nsteps=" << nsteps << " ppc=" << c.ppc
              << " delta=" << delta << " vte=" << vte << " vti=" << vti
              << " vA0=" << vA0 << " threads=" << omp_get_max_threads() << "\n";

    Grid g(nx, nz, dx, dz);
    const double zc = 0.5 * Lz;

    // Initialize magnetic field B(x, z)
    double psi0 = (c.mode == "recon") ? (c.psi0_fac * B0 * d_i) : 0.0;
    double wave_amp = (c.mode == "wave_ctrl") ? (c.wave_amp * B0) : 0.0;
    double shear_amp = (c.mode == "shear_ctrl") ? (c.wave_amp * vA0) : 0.0;
    double kx_w = 2.0 * PI * c.wave_kx_m / Lx;

    // Bx at (i, j+0.5)
    for (int i = 0; i < nx; ++i) {
        double x_e = i * dx;
        double x_m = (i + 0.5) * dx;
        for (int j = 0; j < nz; ++j) {
            double z_e = j * dz;
            double z_m = (j + 0.5) * dz;
            double zm = z_m - zc;
            double sh = 1.0 / std::cosh(zm / delta);
            double th = std::tanh(zm / delta);

            double bx = B0 * th;
            if (c.mode == "recon") {
                // dpsi = psi0 * cos(2*pi*x/Lx) * cos(pi*(z-zc)/Lz)
                // dBx = -d(dpsi)/dz = +(pi/Lz)*psi0*cos(2pi*x/Lx)*sin(pi*(z-zc)/Lz)
                bx += (PI / Lz) * psi0 * std::cos(2.0 * PI * x_e / Lx) * std::sin(PI * zm / Lz);
            } else if (c.mode == "wave_ctrl") {
                // Propagating fast/Alfvenic perturbation across neutral sheet (zero reconnection X-point)
                // dBy = wave_amp * sin(kx*x) * cos(pi*zm/Lz), dEy = -v_ph * dBx_w
                // Actually let's put an oblique wave: dpsi_w = 0 (strictly Bz=0 at midplane? Or pure Ey/Bx wave!)
                // Pure 1D normal wave: dBx = wave_amp * cos(2*pi*zm/Lz), dEy = (wave_amp)*sin(2*pi*zm/Lz)
                // Wait: add x-dependence in By and Ey so it's realistic 2D MHD/KAW packet with NO topology change:
                bx += 0.5 * wave_amp * std::cos(kx_w * x_e) * std::cos(PI * zm / Lz);
            }
            g.Bx[i * g.nz1 + j] = bx;

            double zm_b = z_m - zc;
            double sh_b = 1.0 / std::cosh(zm_b / delta);
            double by = (c.eq == "harris") ? Bg : std::sqrt(Bg * Bg + B0 * B0 * sh_b * sh_b);
            if (c.mode == "wave_ctrl") {
                by += wave_amp * std::sin(kx_w * x_m) * std::cos(PI * zm_b / Lz);
            }
            g.By[i * g.nz1 + j] = by;
        }
        // Bz at (i+0.5, j)
        for (int j = 0; j <= nz; ++j) {
            double zm = j * dz - zc;
            double bz = 0.0;
            if (c.mode == "recon") {
                // dBz = +d(dpsi)/dx = -(2pi/Lx)*psi0*sin(2pi*x/Lx)*cos(pi*(z-zc)/Lz)
                // -> X-point at x = Lx/2 (since Bz > 0 for x > Lx/2 and Bx > 0 for z > zc), O-point at x = 0!
                bz = -(2.0 * PI / Lx) * psi0 * std::sin(2.0 * PI * x_m / Lx) * std::cos(PI * zm / Lz);
            } else if (c.mode == "wave_ctrl") {
                // Keep wave_ctrl div-free: dBx = (pi/Lz)*A*cos(kx*x)*sin(pi*zm/Lz), Wait — that has X-points!
                // Instead use a strictly NON-RECONNECTING magnetosonic/Alfvenic wave with Bz = 0 (only k_z) + By(x,z) shear Alfven wave!
                // Reset: pure Bz=0 -> exact 1D-normal B_L(z) + 2D B_y(x,z) + E_y(x,z) packet: NO topology change possible!
                bz = 0.0;
            }
            g.Bz[i * g.nz1 + j] = bz;
        }
    }
    if (c.mode == "wave_ctrl") {
        // Rewrite wave_ctrl cleanly to be EXACTLY div(B)=0 with Bz=0 everywhere and non-zero E_y, B_y, B_x(z)!
        // dBx(z) = 0.5*wave_amp * sin(2*pi*(z-zc)/Lz) (div-free since d_x = 0, Bz=0!)
        // dBy(x,z) = wave_amp * sin(kx*x) * cos(pi*(z-zc)/Lz)
        // dEy(x,z) = -vA_tot * dBx(z) + 0.5 * wave_amp * vA0 * sin(kx*x) * cos(pi*(z-zc)/Lz)
        // Wait: E_y nonzero across B_L=0 mimics realistic non-reconnecting LHDI/Alfven fluctuation!
        double vA_tot = std::sqrt(B0*B0 + Bg*Bg) / std::sqrt(c.mi);
        for (int i = 0; i < nx; ++i) {
            double x_e = i * dx;
            double x_m = (i + 0.5) * dx;
            for (int j = 0; j < nz; ++j) {
                double zm = (j + 0.5) * dz - zc;
                double sh = 1.0 / std::cosh(zm / delta);
                g.Bx[i * g.nz1 + j] = B0 * std::tanh(zm / delta) + 0.5 * wave_amp * std::sin(2.0 * PI * zm / Lz);
                g.By[i * g.nz1 + j] = ((c.eq == "harris") ? Bg : std::sqrt(Bg * Bg + B0 * B0 * sh * sh))
                                    + wave_amp * std::sin(kx_w * x_m) * std::cos(PI * zm / Lz);
            }
            for (int j = 0; j <= nz; ++j) {
                double zm = j * dz - zc;
                g.Bz[i * g.nz1 + j] = 0.0;
                // Wave Ey induces ExB/B^2 motion without changing topology (Bz=0)
                g.Ey[i * g.nz1 + j] = 0.5 * wave_amp * vA_tot * std::sin(kx_w * x_e) * std::cos(PI * zm / Lz)
                                    + 0.4 * wave_amp * vA0 * std::cos(PI * zm / Lz);
            }
        }
    }

    // Initialize particles
    Particles ele, ion;
    ele.q = -1.0; ele.m = 1.0;
    ion.q = +1.0; ion.m = c.mi;

    // Sample particles cell-by-cell with variable weight matching equilibrium density profile
    double avg_n = (c.eq == "harris") ? (c.nb + (2.0 * delta / Lz) * std::tanh(0.5 * Lz / delta)) : 1.0;
    size_t est_np = (size_t)nx * nz * c.ppc;
    ele.x.reserve(est_np); ele.z.reserve(est_np); ele.ux.reserve(est_np); ele.uy.reserve(est_np); ele.uz.reserve(est_np); ele.w.reserve(est_np);
    ion.x.reserve(est_np); ion.z.reserve(est_np); ion.ux.reserve(est_np); ion.uy.reserve(est_np); ion.uz.reserve(est_np); ion.w.reserve(est_np);

    // Pre-allocate deterministic per-cell RNG using seed
    std::mt19937_64 rng(c.seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::normal_distribution<double> G(0.0, 1.0);

    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < nz; ++j) {
            double zcell = (j + 0.5) * dz - zc;
            double n_loc = (c.eq == "harris") ? (c.nb + std::pow(1.0 / std::cosh(zcell / delta), 2)) : 1.0;
            // Weight chosen so constant ppc everywhere keeps sheet noise low!
            double w_loc = n_loc * (dx * dz) / c.ppc;

            for (int k = 0; k < c.ppc; ++k) {
                double px = (i + U(rng)) * dx;
                double pz = (j + U(rng)) * dz;
                double zm = pz - zc;
                double sh = 1.0 / std::cosh(zm / delta);
                double th = std::tanh(zm / delta);

                double udx_e = 0.0, udy_e = 0.0, udx_i = 0.0, udy_i = 0.0;
                if (c.eq == "harris") {
                    double n_hs = sh * sh;
                    double Jy = (B0 / delta) * n_hs;
                    double f_hs = n_hs / (c.nb + n_hs);
                    // Wait: split current by temperature ratio (exact Vlasov Harris equilibrium for the Harris population!)
                    // Here approximate with single drift of the local population weighted by f_hs; exact for small nb or T_i=T_e!
                    double u_tot_y = Jy / (c.nb + n_hs);
                    double fe = 1.0 / (1.0 + c.ti_te);
                    udy_e = -fe * u_tot_y;
                    udy_i = (1.0 - fe) * u_tot_y;
                } else {
                    // Force-free: J = curl(B) -> Jy = d_z Bx, Jx = -d_z By
                    double Jy = (B0 / delta) * sh * sh;
                    double By_loc = std::sqrt(Bg * Bg + B0 * B0 * sh * sh);
                    double Jx = (B0 * B0 / delta) * sh * sh * th / By_loc;
                    // Electrons carry all current (exact cold-fluid force-free, negligible ion drift)
                    udx_e = -Jx;
                    udy_e = -Jy;
                }
                if (c.mode == "shear_ctrl") {
                    // Strong non-reconnecting bipolar electron shear flow along L (x), zero Bz
                    udx_e += shear_amp * 2.0 * sh * sh * th;
                }
                // Quiet start pairing: put electron and ion at same position (px, pz) -> rho(t=0) = 0 identically!
                double vxe = udx_e + vte * G(rng);
                double vye = udy_e + vte * G(rng);
                double vze = vte * G(rng);
                double g_e = 1.0 / std::sqrt(std::max(0.05, 1.0 - (vxe*vxe + vye*vye + vze*vze)));
                ele.x.push_back(px); ele.z.push_back(pz);
                ele.ux.push_back(vxe * g_e); ele.uy.push_back(vye * g_e); ele.uz.push_back(vze * g_e);
                ele.w.push_back(w_loc);

                double vxi = udx_i + vti * G(rng);
                double vyi = udy_i + vti * G(rng);
                double vzi = vti * G(rng);
                double g_i = 1.0 / std::sqrt(std::max(0.05, 1.0 - (vxi*vxi + vyi*vyi + vzi*vzi)));
                ion.x.push_back(px); ion.z.push_back(pz);
                ion.ux.push_back(vxi * g_i); ion.uy.push_back(vyi * g_i); ion.uz.push_back(vzi * g_i);
                ion.w.push_back(w_loc);
            }
        }
    }

    // Half-step back particle velocities for leapfrog alignment
    push_vel_back_half(ele, g, dt);
    push_vel_back_half(ion, g, dt);

    // Check initial rho and energy
    deposit_rho(ele, g, true);
    deposit_rho(ion, g, false);
    double E0_field = compute_field_energy(g);
    double K0_e = compute_kin_energy(ele);
    double K0_i = compute_kin_energy(ion);
    double E0_tot = E0_field + K0_e + K0_i;

    std::ofstream ts_ofs(c.outdir + "/timeseries.csv");
    ts_ofs << "step,t_wpe,t_ci,psi_rec,E_field,K_e,K_i,E_tot,rel_dE,divE_err,divB_err\n";

    int nt = omp_get_max_threads();
    std::vector<std::vector<double>> Jx_t(nt, std::vector<double>(nx * g.nz1, 0.0));
    std::vector<std::vector<double>> Jy_t(nt, std::vector<double>(nx * g.nz1, 0.0));
    std::vector<std::vector<double>> Jz_t(nt, std::vector<double>(nx * g.nz1, 0.0));

    double inv_dx = 1.0 / dx, inv_dz = 1.0 / dz;
    double t_start_wall = omp_get_wtime();

    // Save initial snapshot
    save_snapshot(c.outdir + "/snap_0000.bin", c, g, ele, ion, 0.0, 0.0, B0, vA0, d_i);

    int snap_idx = 1;
    // Also save compact snapshot metadata check: write only t>=0 and final
    std::ofstream diag_note(c.outdir + "/params.json");
    diag_note << "{\"mode\":\"" << c.mode << "\",\"eq\":\"" << c.eq
              << "\",\"bg_ratio\":" << c.bg_ratio << ",\"mi\":" << c.mi
              << ",\"wpe_wce\":" << c.wpe_wce << ",\"beta_e\":" << c.beta_e
              << ",\"ti_te\":" << c.ti_te << ",\"nb\":" << c.nb
              << ",\"Lx_di\":" << c.Lx_di << ",\"Lz_di\":" << c.Lz_di
              << ",\"delta\":" << delta << ",\"dx\":" << dx << ",\"dz\":" << dz
              << ",\"dt\":" << dt << ",\"ppc\":" << c.ppc
              << ",\"smooth\":" << c.smooth_passes << ",\"B0\":" << B0
              << ",\"vA0\":" << vA0 << ",\"d_i\":" << d_i << ",\"lamD\":" << lamD
              << ",\"seed\":" << c.seed << "}\n";
    diag_note.close();
    SnapAccum s_acc((size_t)nx * g.nz1);
    int avg_steps = std::max(1, c.avg_steps);
    int mom_every = std::max(1, avg_steps / 20);
    for (int step = 1; step <= nsteps; ++step) {
        // 1. Half-step B: B^{n+1/2} = B^n - 0.5*dt*curl(E^n)
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < nx; ++i) {
            int ip = (i + 1 == nx) ? 0 : i + 1;
            for (int j = 0; j < nz; ++j) {
                int k = i * g.nz1 + j;
                g.Bx[k] += 0.5 * dt * (g.Ey[k + 1] - g.Ey[k]) * inv_dz;
                g.By[k] += 0.5 * dt * (-(g.Ex[k + 1] - g.Ex[k]) * inv_dz
                                       + (g.Ez[ip * g.nz1 + j] - g.Ez[k]) * inv_dx);
            }
            for (int j = 1; j < nz; ++j) {
                int k = i * g.nz1 + j;
                g.Bz[k] += -0.5 * dt * (g.Ey[ip * g.nz1 + j] - g.Ey[k]) * inv_dx;
            }
            g.Bz[i * g.nz1 + 0] = 0.0;
            g.Bz[i * g.nz1 + nz] = 0.0;
        }

        // 2. Push particles & deposit exact charge-conserving J^{n+1/2}
        for (int t = 0; t < nt; ++t) {
            std::fill(Jx_t[t].begin(), Jx_t[t].end(), 0.0);
            std::fill(Jy_t[t].begin(), Jy_t[t].end(), 0.0);
            std::fill(Jz_t[t].begin(), Jz_t[t].end(), 0.0);
        }
        push_and_deposit(ele, g, dt, Jx_t, Jy_t, Jz_t);
        push_and_deposit(ion, g, dt, Jx_t, Jy_t, Jz_t);

        #pragma omp parallel for schedule(static)
        for (size_t k = 0; k < g.Jx.size(); ++k) {
            double sx = 0, sy = 0, sz = 0;
            for (int t = 0; t < nt; ++t) { sx += Jx_t[t][k]; sy += Jy_t[t][k]; sz += Jz_t[t][k]; }
            g.Jx[k] = sx; g.Jy[k] = sy; g.Jz[k] = sz;
        }
        for (int sp = 0; sp < c.smooth_passes; ++sp) {
            smooth_array(g.Jx, g.tmp, nx, nz, g.nz1, true,  false);
            smooth_array(g.Jy, g.tmp, nx, nz, g.nz1, true,  false);
            smooth_array(g.Jz, g.tmp, nx, nz, g.nz1, false, true);
        }

        // 3. Second half-step B: B^{n+1} = B^{n+1/2} - 0.5*dt*curl(E^n)
        // (Actually wait: leapfrog E^{n+1} needs B^{n+1/2} and J^{n+1/2}; then B^{n+1} uses E^{n+1}!)
        // Update E^{n+1} = E^n + dt*(curl(B^{n+1/2}) - J^{n+1/2})
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < nx; ++i) {
            int im = (i == 0) ? nx - 1 : i - 1;
            for (int j = 1; j < nz; ++j) {
                int k = i * g.nz1 + j;
                g.Ex[k] += dt * (-(g.By[k] - g.By[k - 1]) * inv_dz - g.Jx[k]);
                g.Ey[k] += dt * ((g.Bx[k] - g.Bx[k - 1]) * inv_dz
                                 - (g.Bz[k] - g.Bz[im * g.nz1 + j]) * inv_dx - g.Jy[k]);
            }
            g.Ex[i * g.nz1 + 0] = 0.0; g.Ex[i * g.nz1 + nz] = 0.0;
            g.Ey[i * g.nz1 + 0] = 0.0; g.Ey[i * g.nz1 + nz] = 0.0;
            for (int j = 0; j < nz; ++j) {
                int k = i * g.nz1 + j;
                g.Ez[k] += dt * ((g.By[k] - g.By[im * g.nz1 + j]) * inv_dx - g.Jz[k]);
            }
        }

        // 4. Second half-step B^{n+1} = B^{n+1/2} - 0.5*dt*curl(E^{n+1})
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < nx; ++i) {
            int ip = (i + 1 == nx) ? 0 : i + 1;
            for (int j = 0; j < nz; ++j) {
                int k = i * g.nz1 + j;
                g.Bx[k] += 0.5 * dt * (g.Ey[k + 1] - g.Ey[k]) * inv_dz;
                g.By[k] += 0.5 * dt * (-(g.Ex[k + 1] - g.Ex[k]) * inv_dz
                                       + (g.Ez[ip * g.nz1 + j] - g.Ez[k]) * inv_dx);
            }
            for (int j = 1; j < nz; ++j) {
                int k = i * g.nz1 + j;
                g.Bz[k] += -0.5 * dt * (g.Ey[ip * g.nz1 + j] - g.Ey[k]) * inv_dx;
            }
        }

        if (step % c.diag_every == 0 || step == nsteps) {
            deposit_rho(ele, g, true);
            deposit_rho(ion, g, false);
            double Ef = compute_field_energy(g);
            double Ke = compute_kin_energy(ele);
            double Ki = compute_kin_energy(ion);
            double Et = Ef + Ke + Ki;
            double rel_dE = (Et - E0_tot) / E0_tot;
            double divE = max_divE_err(g);
            double divB = max_divB_err(g);
            double psi_r = compute_rec_flux(g) / (B0 * d_i);
            double t_wpe = step * dt, t_ci = t_wpe * w_ci0;
            ts_ofs << step << "," << t_wpe << "," << t_ci << "," << psi_r << ","
                   << Ef << "," << Ke << "," << Ki << "," << Et << ","
                   << rel_dE << "," << divE << "," << divB << "\n";
            ts_ofs.flush();
            if (step % (c.diag_every * 10) == 0 || step == nsteps) {
                double elap = omp_get_wtime() - t_start_wall;
                printf("  step %5d/%d  t_ci=%.2f  psi=%.4f  dE/E0=%+.3e  divE=%.2e  divB=%.2e  [%.1fs]\n",
                       step, nsteps, t_ci, psi_r, rel_dE, divE, divB, elap);
                fflush(stdout);
            }
        }

        int steps_to_snap = snap_every - (step % snap_every);
        if (steps_to_snap == snap_every) steps_to_snap = 0;
        int steps_to_end = nsteps - step;
        int dist = std::min(steps_to_snap, steps_to_end);
        if (dist < avg_steps) {
            s_acc.add_fields(g);
            if (dist % mom_every == 0) s_acc.add_moments(g, ele, ion);
        }
        if (step % snap_every == 0 || step == nsteps) {
            double t_wpe = step * dt, t_ci = t_wpe * w_ci0;
            char fname[256];
            std::snprintf(fname, sizeof(fname), "%s/snap_%04d.bin", c.outdir.c_str(), snap_idx++);
            s_acc.write(fname, c, g, t_wpe, t_ci, B0, vA0, d_i);
            s_acc.reset();
        }
    }
    ts_ofs.close();
    double elap = omp_get_wtime() - t_start_wall;
    std::cout << "DONE in " << elap << " s ("
              << (2.0 * ele.size() * nsteps / elap / 1e6) << " Mpart-pushes/s)\n";
    return 0;
}
