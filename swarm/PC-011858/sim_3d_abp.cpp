#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <vector>

// Fast single-threaded 3D overdamped spherical ABP simulator with cell lists.
// Supports:
//   mode=wca       : purely repulsive WCA spheres
//   mode=harmonic  : soft repulsive harmonic spheres F(r)=k*(d-r)
//   mode=lj        : attractive shifted Lennard-Jones (r_c = 2.5*sigma)
// Plus optional smooth compact sensing kernel W(r) = C_w * (1 - r^2/r_s^2)^2 (r < r_s):
//   chi != 0       : density-gradient aligning torque dq/dt = q x Omega + chi*(I - q q)*grad(rho_K)
//                    (chi < 0: turn down density gradient; chi > 0: turn up density gradient)
//   qs_amp > 0     : quorum-sensing speed v(rho_K) = v1 + (v0-v1)*0.5*(1 - tanh((rho_K - rho_w)/qs_w))
//                    (when qs_pure=1, pairwise WCA force is turned off -> pure 3D tQSAP-ABP)
//   dr_rho != 0    : density-dependent rotational diffusion D_R(rho_K) = D_R0 * (1 + dr_rho * rho_K)
//
// Integration: Euler-Maruyama for positions; exact Rodrigues / tangent-plane Brownian step
// on S^2 for orientations (with unit-vector renormalization).
// Diagnostics: periodic 3D coarse-grained density grid -> BFS connected vapor bubbles
// (volume V_i, equivalent radius R_i, centroid, sphericity, nearest-bubble surface gap)
// plus radial density and radial polarization profiles around the two tracked bubbles.

struct Params {
    std::string mode = "wca";
    std::string init = "two_bubble"; // two_bubble, one_bubble, slab
    double Lx = 32.0, Ly = 24.0, Lz = 24.0;
    double rho_liq = 0.85;
    double rho_gas = 0.05;
    double R1 = 4.0, R2 = 6.5;
    double v0 = 1.0;
    double v1 = 0.15;
    double Dr = 0.05;       // Pe = v0 / (sigma * Dr) for WCA (or l_o = v0/Dr)
    double Dt = 0.0;        // thermal translational diffusivity
    double eps_pot = 1.0;   // WCA/LJ energy scale / drag zeta (force coeff)
    double k_harm = 20.0;   // harmonic stiffness / zeta
    double r_s = 2.5;       // sensing kernel radius
    double chi = 0.0;       // density-gradient torque strength
    int qs_on = 0;          // 1 enables v(rho_K)
    int qs_pure = 0;        // 1 disables pairwise force (pure tQSAP-ABP)
    double rho_w = 1.5;     // QS threshold density
    double qs_w = 0.5;      // QS transition width
    double fmax = 50.0;     // force cap for stability during overlap relaxation
    double dt = 0.002;
    double t_melt = 2.0;    // short initial thermal/WCA melt with bubbles pinned (or 0)
    double t_total = 40.0;
    double t_sample = 1.0;
    double grid_dx = 1.0;
    double rho_thresh = 0.45;
    double smooth_sig = 0.9;
    int seed = 42;
    std::string out_csv = "out.csv";
    std::string prof_csv = "";
    int dump_xyz = 0;
    std::string xyz_path = "";
    double rho_fix = 0.0; // if >0, override particle count using uniform density
    double slab_frac = 0.55;
    double torque_cap = 20.0;
    double init_pol = 0.0; // optional initial outward radial orientation bias near bubble walls
    int grid_sense = 0;    // 1 = fast O(N) 3D Gaussian-smoothed grid for rhoK and grad(rhoK)
    double sense_sig = 1.5;
    double sense_dx = 1.0;
    double cg_var = 0.0;   // leading-order gradient QS coupling: rho_eff = rhoK - cg_var * |grad rhoK|^2
    double b0_var = 0.0;   // exact nonlocal variance QS coupling: rho_eff = rhoK - b0_var * Var_K(rhoK)
};

static inline double wrap(double x, double L) {
    if (x >= L) x -= L * std::floor(x / L);
    else if (x < 0.0) x += L * (std::floor(-x / L) + 1.0);
    if (x >= L) x = 0.0;
    return x;
}

static inline double min_img(double d, double L) {
    if (d > 0.5 * L) d -= L;
    else if (d < -0.5 * L) d += L;
    return d;
}

struct XorShift64 {
    uint64_t s;
    explicit XorShift64(uint64_t seed) : s(seed ? seed : 88172645463325252ULL) {}
    inline double uniform() {
        uint64_t x = s;
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        s = x;
        return (x >> 11) * (1.0 / 9007199254740992.0);
    }
    bool has_spare = false;
    double spare = 0.0;
    inline double normal() {
        if (has_spare) { has_spare = false; return spare; }
        double u, v, r2;
        do {
            u = 2.0 * uniform() - 1.0;
            v = 2.0 * uniform() - 1.0;
            r2 = u * u + v * v;
        } while (r2 >= 1.0 || r2 == 0.0);
        double fac = std::sqrt(-2.0 * std::log(r2) / r2);
        spare = v * fac;
        has_spare = true;
        return u * fac;
    }
};

struct Sim {
    Params p;
    int N = 0;
    std::vector<double> x, y, z;
    std::vector<double> qx, qy, qz;
    std::vector<double> fx, fy, fz;
    std::vector<double> rhoK, gx, gy, gz, varK;
    // cell list
    int nx, ny, nz, ncells;
    double cx, cy, cz, rcut, rcut2, r_pot, r_pot2;
    std::vector<int> head, next;
    XorShift64 rng;

    // 3D grid for bubble tracking
    int gnx, gny, gnz;
    double gdx, gdy, gdz;
    std::vector<double> grid_raw, grid_tmp, grid_sm;
    std::vector<int> label;
    // Gaussian 1D stencil
    std::vector<double> gkern;
    // Fast O(N) sensing grid (exact Gaussian kernel with sigma = sense_sig)
    int snx = 0, sny = 0, snz = 0;
    double sdx = 1.0, sdy = 1.0, sdz = 1.0;
    std::vector<double> s_raw, s_tmp, s_sm, s_gx, s_gy, s_gz, s_kern;
    std::vector<double> s_ksm, s_sq, s_ksm2;

    explicit Sim(const Params& params) : p(params), rng(uint64_t(params.seed) * 1000003ULL + 7ULL) {
        if (p.mode == "wca") r_pot = std::pow(2.0, 1.0 / 6.0);
        else if (p.mode == "harmonic") r_pot = 1.0;
        else if (p.mode == "lj") r_pot = 2.5;
        else { std::cerr << "Unknown mode: " << p.mode << "\n"; std::exit(1); }
        r_pot2 = r_pot * r_pot;
        bool need_sense = (p.chi != 0.0 || p.qs_on != 0);
        if (p.qs_pure && !p.grid_sense) rcut = p.r_s;
        else if (p.grid_sense) rcut = p.qs_pure ? 1.0 : r_pot;
        else rcut = need_sense ? std::max(r_pot, p.r_s) : r_pot;
        rcut2 = rcut * rcut;
        nx = std::max(3, int(std::floor(p.Lx / rcut)));
        ny = std::max(3, int(std::floor(p.Ly / rcut)));
        nz = std::max(3, int(std::floor(p.Lz / rcut)));
        cx = p.Lx / nx; cy = p.Ly / ny; cz = p.Lz / nz;
        ncells = nx * ny * nz;
        head.assign(ncells, -1);

        gnx = std::max(8, int(std::round(p.Lx / p.grid_dx)));
        gny = std::max(8, int(std::round(p.Ly / p.grid_dx)));
        gnz = std::max(8, int(std::round(p.Lz / p.grid_dx)));
        gdx = p.Lx / gnx; gdy = p.Ly / gny; gdz = p.Lz / gnz;
        grid_raw.assign(gnx * gny * gnz, 0.0);
        grid_tmp.assign(gnx * gny * gnz, 0.0);
        grid_sm.assign(gnx * gny * gnz, 0.0);
        label.assign(gnx * gny * gnz, -1);
        int kw = std::max(1, int(std::ceil(3.0 * p.smooth_sig / p.grid_dx)));
        gkern.resize(2 * kw + 1);
        double gsum = 0.0;
        for (int k = -kw; k <= kw; ++k) {
            double val = std::exp(-0.5 * std::pow(k * p.grid_dx / p.smooth_sig, 2));
            gkern[k + kw] = val;
            gsum += val;
        }
        for (auto& v : gkern) v /= gsum;

        if (p.grid_sense && need_sense) {
            snx = std::max(8, int(std::round(p.Lx / p.sense_dx)));
            sny = std::max(8, int(std::round(p.Ly / p.sense_dx)));
            snz = std::max(8, int(std::round(p.Lz / p.sense_dx)));
            sdx = p.Lx / snx; sdy = p.Ly / sny; sdz = p.Lz / snz;
            int sn = snx * sny * snz;
            s_raw.assign(sn, 0.0); s_tmp.assign(sn, 0.0); s_sm.assign(sn, 0.0);
            s_gx.assign(sn, 0.0); s_gy.assign(sn, 0.0); s_gz.assign(sn, 0.0);
            if (p.b0_var != 0.0) {
                s_ksm.assign(sn, 0.0); s_sq.assign(sn, 0.0); s_ksm2.assign(sn, 0.0);
            }
            int skw = std::max(1, int(std::ceil(3.0 * p.sense_sig / p.sense_dx)));
            s_kern.resize(2 * skw + 1);
            double ssum = 0.0;
            for (int k = -skw; k <= skw; ++k) {
                double val = std::exp(-0.5 * std::pow(k * p.sense_dx / p.sense_sig, 2));
                s_kern[k + skw] = val; ssum += val;
            }
            for (auto& v : s_kern) v /= ssum;
        }

        init_particles();
    }

    inline bool in_bubble(double px, double py, double pz, double& r_to_b) const {
        if (p.init == "two_bubble") {
            double dx1 = min_img(px - 0.25 * p.Lx, p.Lx);
            double dy1 = min_img(py - 0.5 * p.Ly, p.Ly);
            double dz1 = min_img(pz - 0.5 * p.Lz, p.Lz);
            double d1 = std::sqrt(dx1 * dx1 + dy1 * dy1 + dz1 * dz1);
            double dx2 = min_img(px - 0.75 * p.Lx, p.Lx);
            double dy2 = min_img(py - 0.5 * p.Ly, p.Ly);
            double dz2 = min_img(pz - 0.5 * p.Lz, p.Lz);
            double d2 = std::sqrt(dx2 * dx2 + dy2 * dy2 + dz2 * dz2);
            r_to_b = std::min(d1 - p.R1, d2 - p.R2);
            return (d1 < p.R1 || d2 < p.R2);
        } else if (p.init == "one_bubble") {
            double dx1 = min_img(px - 0.5 * p.Lx, p.Lx);
            double dy1 = min_img(py - 0.5 * p.Ly, p.Ly);
            double dz1 = min_img(pz - 0.5 * p.Lz, p.Lz);
            double d1 = std::sqrt(dx1 * dx1 + dy1 * dy1 + dz1 * dz1);
            r_to_b = d1 - p.R1;
            return (d1 < p.R1);
        } else if (p.init == "eos") {
            r_to_b = 100.0;
            return false;
        } else { // slab
            double dx1 = std::fabs(min_img(px - 0.5 * p.Lx, p.Lx));
            r_to_b = 0.5 * p.slab_frac * p.Lx - dx1;
            return (dx1 > 0.5 * p.slab_frac * p.Lx);
        }
    }

    void add_particle(double px, double py, double pz) {
        x.push_back(wrap(px, p.Lx));
        y.push_back(wrap(py, p.Ly));
        z.push_back(wrap(pz, p.Lz));
        double u = 2.0 * rng.uniform() - 1.0;
        double ph = 2.0 * M_PI * rng.uniform();
        double s = std::sqrt(std::max(0.0, 1.0 - u * u));
        double q1 = s * std::cos(ph), q2 = s * std::sin(ph), q3 = u;
        if (p.init_pol != 0.0 && (p.init == "two_bubble" || p.init == "one_bubble")) {
            double cx1 = (p.init == "two_bubble") ? 0.25 * p.Lx : 0.5 * p.Lx;
            double dx1 = min_img(px - cx1, p.Lx), dy1 = min_img(py - 0.5 * p.Ly, p.Ly), dz1 = min_img(pz - 0.5 * p.Lz, p.Lz);
            double d1 = std::sqrt(dx1*dx1 + dy1*dy1 + dz1*dz1);
            double ex = 0, ey = 0, ez = 0; bool hit = false;
            if (d1 > p.R1 - 1.0 && d1 < p.R1 + 2.0 && d1 > 1e-6) {
                ex = dx1/d1; ey = dy1/d1; ez = dz1/d1; hit = true;
            } else if (p.init == "two_bubble") {
                double dx2 = min_img(px - 0.75 * p.Lx, p.Lx), dy2 = min_img(py - 0.5 * p.Ly, p.Ly), dz2 = min_img(pz - 0.5 * p.Lz, p.Lz);
                double d2 = std::sqrt(dx2*dx2 + dy2*dy2 + dz2*dz2);
                if (d2 > p.R2 - 1.0 && d2 < p.R2 + 2.0 && d2 > 1e-6) {
                    ex = dx2/d2; ey = dy2/d2; ez = dz2/d2; hit = true;
                }
            }
            if (hit) {
                q1 += p.init_pol * ex; q2 += p.init_pol * ey; q3 += p.init_pol * ez;
                double inv = 1.0 / std::sqrt(q1*q1 + q2*q2 + q3*q3);
                q1 *= inv; q2 *= inv; q3 *= inv;
            }
        }
        qx.push_back(q1);
        qy.push_back(q2);
        qz.push_back(q3);
    }

    void init_particles() {
        // Build lattice spacing to hit rho_liq (simple cubic jittered or FCC)
        // FCC has 4 atoms per cell of side a: rho = 4 / a^3 => a = (4/rho)^(1/3)
        double a = std::cbrt(4.0 / p.rho_liq);
        int mx = std::max(1, int(std::round(p.Lx / a)));
        int my = std::max(1, int(std::round(p.Ly / a)));
        int mz = std::max(1, int(std::round(p.Lz / a)));
        double ax = p.Lx / mx, ay = p.Ly / my, az = p.Lz / mz;
        static const double basis[4][3] = {
            {0.0, 0.0, 0.0}, {0.5, 0.5, 0.0}, {0.5, 0.0, 0.5}, {0.0, 0.5, 0.5}
        };
        double a_gas = (p.rho_gas > 0) ? std::cbrt(4.0 / p.rho_gas) : 1e9;
        int gx_n = (p.rho_gas > 0) ? std::max(1, int(std::round(p.Lx / a_gas))) : 0;
        int gy_n = (p.rho_gas > 0) ? std::max(1, int(std::round(p.Ly / a_gas))) : 0;
        int gz_n = (p.rho_gas > 0) ? std::max(1, int(std::round(p.Lz / a_gas))) : 0;

        if (p.qs_pure) {
            // Pure tQSAP allows overlaps, place randomly at exact target densities
            double Vbox = p.Lx * p.Ly * p.Lz;
            int n_try = int(std::round(Vbox * p.rho_liq));
            // Estimate gas/liq volumes by Monte Carlo? Simpler: accept-reject over box
            int N_liq_est = 0, N_gas_est = 0;
            for (int i = 0; i < n_try; ++i) {
                double px = rng.uniform() * p.Lx;
                double py = rng.uniform() * p.Ly;
                double pz = rng.uniform() * p.Lz;
                double rb;
                if (!in_bubble(px, py, pz, rb)) {
                    add_particle(px, py, pz);
                    N_liq_est++;
                }
            }
            int n_gas_try = int(std::round(Vbox * p.rho_gas));
            for (int i = 0; i < n_gas_try; ++i) {
                double px = rng.uniform() * p.Lx;
                double py = rng.uniform() * p.Ly;
                double pz = rng.uniform() * p.Lz;
                double rb;
                if (in_bubble(px, py, pz, rb)) {
                    add_particle(px, py, pz);
                    N_gas_est++;
                }
            }
        } else {
            for (int ix = 0; ix < mx; ++ix)
              for (int iy = 0; iy < my; ++iy)
                for (int iz = 0; iz < mz; ++iz)
                  for (int b = 0; b < 4; ++b) {
                      double px = (ix + basis[b][0]) * ax + 0.02 * (rng.uniform() - 0.5);
                      double py = (iy + basis[b][1]) * ay + 0.02 * (rng.uniform() - 0.5);
                      double pz = (iz + basis[b][2]) * az + 0.02 * (rng.uniform() - 0.5);
                      double rb;
                      if (!in_bubble(px, py, pz, rb)) add_particle(px, py, pz);
                  }
            if (p.rho_gas > 0) {
                double agx = p.Lx / gx_n, agy = p.Ly / gy_n, agz = p.Lz / gz_n;
                for (int ix = 0; ix < gx_n; ++ix)
                  for (int iy = 0; iy < gy_n; ++iy)
                    for (int iz = 0; iz < gz_n; ++iz)
                      for (int b = 0; b < 4; ++b) {
                          double px = (ix + basis[b][0]) * agx;
                          double py = (iy + basis[b][1]) * agy;
                          double pz = (iz + basis[b][2]) * agz;
                          double rb;
                          if (in_bubble(px, py, pz, rb) && rb < -0.5) add_particle(px, py, pz);
                      }
            }
        }
        N = int(x.size());
        fx.assign(N, 0.0); fy.assign(N, 0.0); fz.assign(N, 0.0);
        rhoK.assign(N, 0.0); gx.assign(N, 0.0); gy.assign(N, 0.0); gz.assign(N, 0.0);
        varK.assign(N, 0.0);
        next.assign(N, -1);
    }

    void build_cells() {
        std::fill(head.begin(), head.end(), -1);
        for (int i = 0; i < N; ++i) {
            int ix = int(x[i] / cx); if (ix >= nx) ix = nx - 1;
            int iy = int(y[i] / cy); if (iy >= ny) iy = ny - 1;
            int iz = int(z[i] / cz); if (iz >= nz) iz = nz - 1;
            int c = (ix * ny + iy) * nz + iz;
            next[i] = head[c];
            head[c] = i;
        }
    }

    void smooth_sense_field(const std::vector<double>& src, std::vector<double>& dst) {
        int kw = int(s_kern.size()) / 2;
        for (int ix = 0; ix < snx; ++ix)
          for (int iy = 0; iy < sny; ++iy)
            for (int iz = 0; iz < snz; ++iz) {
                double s = 0.0;
                for (int k = -kw; k <= kw; ++k) s += s_kern[k + kw] * src[(((ix + k + snx) % snx) * sny + iy) * snz + iz];
                dst[(ix * sny + iy) * snz + iz] = s;
            }
        for (int ix = 0; ix < snx; ++ix)
          for (int iy = 0; iy < sny; ++iy)
            for (int iz = 0; iz < snz; ++iz) {
                double s = 0.0;
                for (int k = -kw; k <= kw; ++k) s += s_kern[k + kw] * dst[(ix * sny + ((iy + k + sny) % sny)) * snz + iz];
                s_tmp[(ix * sny + iy) * snz + iz] = s;
            }
        for (int ix = 0; ix < snx; ++ix)
          for (int iy = 0; iy < sny; ++iy)
            for (int iz = 0; iz < snz; ++iz) {
                double s = 0.0;
                for (int k = -kw; k <= kw; ++k) s += s_kern[k + kw] * s_tmp[(ix * sny + iy) * snz + ((iz + k + snz) % snz)];
                dst[(ix * sny + iy) * snz + iz] = s;
            }
    }

    void compute_grid_sensing() {
        std::fill(s_raw.begin(), s_raw.end(), 0.0);
        double inv_vc = 1.0 / (sdx * sdy * sdz);
        // Trilinear CIC deposition
        for (int i = 0; i < N; ++i) {
            double ux = x[i] / sdx - 0.5;
            double uy = y[i] / sdy - 0.5;
            double uz = z[i] / sdz - 0.5;
            int i0 = int(std::floor(ux)), j0 = int(std::floor(uy)), k0 = int(std::floor(uz));
            double fx_ = ux - i0, fy_ = uy - j0, fz_ = uz - k0;
            int ix0 = (i0 % snx + snx) % snx, ix1 = (ix0 + 1) % snx;
            int iy0 = (j0 % sny + sny) % sny, iy1 = (iy0 + 1) % sny;
            int iz0 = (k0 % snz + snz) % snz, iz1 = (iz0 + 1) % snz;
            double wx0 = (1.0 - fx_) * inv_vc, wx1 = fx_ * inv_vc;
            double wy0 = 1.0 - fy_, wy1 = fy_;
            double wz0 = 1.0 - fz_, wz1 = fz_;
            s_raw[(ix0 * sny + iy0) * snz + iz0] += wx0 * wy0 * wz0;
            s_raw[(ix0 * sny + iy0) * snz + iz1] += wx0 * wy0 * wz1;
            s_raw[(ix0 * sny + iy1) * snz + iz0] += wx0 * wy1 * wz0;
            s_raw[(ix0 * sny + iy1) * snz + iz1] += wx0 * wy1 * wz1;
            s_raw[(ix1 * sny + iy0) * snz + iz0] += wx1 * wy0 * wz0;
            s_raw[(ix1 * sny + iy0) * snz + iz1] += wx1 * wy0 * wz1;
            s_raw[(ix1 * sny + iy1) * snz + iz0] += wx1 * wy1 * wz0;
            s_raw[(ix1 * sny + iy1) * snz + iz1] += wx1 * wy1 * wz1;
        }
        smooth_sense_field(s_raw, s_sm);
        if (p.b0_var != 0.0) {
            smooth_sense_field(s_sm, s_ksm);
            for (int id = 0; id < snx * sny * snz; ++id) s_sq[id] = s_sm[id] * s_sm[id];
            smooth_sense_field(s_sq, s_ksm2);
        }
        if (p.chi != 0.0 || p.cg_var != 0.0) {
            double idx = 0.5 / sdx, idy = 0.5 / sdy, idz = 0.5 / sdz;
            for (int ix = 0; ix < snx; ++ix) {
                int ixm = (ix - 1 + snx) % snx, ixp = (ix + 1) % snx;
                for (int iy = 0; iy < sny; ++iy) {
                    int iym = (iy - 1 + sny) % sny, iyp = (iy + 1) % sny;
                    for (int iz = 0; iz < snz; ++iz) {
                        int izm = (iz - 1 + snz) % snz, izp = (iz + 1) % snz;
                        int id = (ix * sny + iy) * snz + iz;
                        s_gx[id] = (s_sm[(ixp * sny + iy) * snz + iz] - s_sm[(ixm * sny + iy) * snz + iz]) * idx;
                        s_gy[id] = (s_sm[(ix * sny + iyp) * snz + iz] - s_sm[(ix * sny + iym) * snz + iz]) * idy;
                        s_gz[id] = (s_sm[(ix * sny + iy) * snz + izp] - s_sm[(ix * sny + iy) * snz + izm]) * idz;
                    }
                }
            }
        }
        // Trilinear interpolation back to particles
        for (int i = 0; i < N; ++i) {
            double ux = x[i] / sdx - 0.5;
            double uy = y[i] / sdy - 0.5;
            double uz = z[i] / sdz - 0.5;
            int i0 = int(std::floor(ux)), j0 = int(std::floor(uy)), k0 = int(std::floor(uz));
            double fx_ = ux - i0, fy_ = uy - j0, fz_ = uz - k0;
            int ix0 = (i0 % snx + snx) % snx, ix1 = (ix0 + 1) % snx;
            int iy0 = (j0 % sny + sny) % sny, iy1 = (iy0 + 1) % sny;
            int iz0 = (k0 % snz + snz) % snz, iz1 = (iz0 + 1) % snz;
            double w000 = (1-fx_)*(1-fy_)*(1-fz_), w001 = (1-fx_)*(1-fy_)*fz_;
            double w010 = (1-fx_)*fy_*(1-fz_),     w011 = (1-fx_)*fy_*fz_;
            double w100 = fx_*(1-fy_)*(1-fz_),     w101 = fx_*(1-fy_)*fz_;
            double w110 = fx_*fy_*(1-fz_),         w111 = fx_*fy_*fz_;
            int a000=(ix0*sny+iy0)*snz+iz0, a001=(ix0*sny+iy0)*snz+iz1;
            int a010=(ix0*sny+iy1)*snz+iz0, a011=(ix0*sny+iy1)*snz+iz1;
            int a100=(ix1*sny+iy0)*snz+iz0, a101=(ix1*sny+iy0)*snz+iz1;
            int a110=(ix1*sny+iy1)*snz+iz0, a111=(ix1*sny+iy1)*snz+iz1;
            rhoK[i] = w000*s_sm[a000]+w001*s_sm[a001]+w010*s_sm[a010]+w011*s_sm[a011]
                     +w100*s_sm[a100]+w101*s_sm[a101]+w110*s_sm[a110]+w111*s_sm[a111];
            if (p.b0_var != 0.0) {
                double rk = rhoK[i];
                double ksm = w000*s_ksm[a000]+w001*s_ksm[a001]+w010*s_ksm[a010]+w011*s_ksm[a011]
                            +w100*s_ksm[a100]+w101*s_ksm[a101]+w110*s_ksm[a110]+w111*s_ksm[a111];
                double ksm2 = w000*s_ksm2[a000]+w001*s_ksm2[a001]+w010*s_ksm2[a010]+w011*s_ksm2[a011]
                             +w100*s_ksm2[a100]+w101*s_ksm2[a101]+w110*s_ksm2[a110]+w111*s_ksm2[a111];
                varK[i] = std::max(0.0, ksm2 - 2.0 * rk * ksm + rk * rk);
            }
            if (p.chi != 0.0 || p.cg_var != 0.0) {
                gx[i] = w000*s_gx[a000]+w001*s_gx[a001]+w010*s_gx[a010]+w011*s_gx[a011]
                       +w100*s_gx[a100]+w101*s_gx[a101]+w110*s_gx[a110]+w111*s_gx[a111];
                gy[i] = w000*s_gy[a000]+w001*s_gy[a001]+w010*s_gy[a010]+w011*s_gy[a011]
                       +w100*s_gy[a100]+w101*s_gy[a101]+w110*s_gy[a110]+w111*s_gy[a111];
                gz[i] = w000*s_gz[a000]+w001*s_gz[a001]+w010*s_gz[a010]+w011*s_gz[a011]
                       +w100*s_gz[a100]+w101*s_gz[a101]+w110*s_gz[a110]+w111*s_gz[a111];
            }
        }
    }

    void compute_forces_and_sensing() {
        std::fill(fx.begin(), fx.end(), 0.0);
        std::fill(fy.begin(), fy.end(), 0.0);
        std::fill(fz.begin(), fz.end(), 0.0);
        const bool need_sense = (p.chi != 0.0 || p.qs_on != 0);
        const bool pair_sense = (need_sense && !p.grid_sense);
        const bool do_force = (p.qs_pure == 0);
        if (need_sense && p.grid_sense) {
            compute_grid_sensing();
        }
        if (pair_sense) {
            std::fill(rhoK.begin(), rhoK.end(), 0.0);
            std::fill(gx.begin(), gx.end(), 0.0);
            std::fill(gy.begin(), gy.end(), 0.0);
            std::fill(gz.begin(), gz.end(), 0.0);
        }
        if (!do_force && !pair_sense) return;
        // Normalized 3D compact kernel: W(r) = C_w * (1 - r^2/r_s^2)^2 for r < r_s
        // int_0^{r_s} 4 pi r^2 (1 - r^2/r_s^2)^2 dr = 4 pi r_s^3 (1/3 - 2/5 + 1/7) = 4 pi r_s^3 * 8/105
        const double rs = p.r_s;
        const double rs2 = rs * rs;
        const double inv_rs2 = 1.0 / rs2;
        const double Cw = 105.0 / (32.0 * M_PI * rs * rs * rs);
        const double dW_fac = -4.0 * Cw * inv_rs2; // dW/dr * (1/r) = -4 Cw / rs^2 * (1 - r^2/rs^2)
        // Self-contribution to rhoK
        if (pair_sense) {
            for (int i = 0; i < N; ++i) rhoK[i] = Cw;
        }
        const int is_harm = (p.mode == "harmonic");
        const double eps24 = 24.0 * p.eps_pot;
        const double fmax = p.fmax;
        const double Lx = p.Lx, Ly = p.Ly, Lz = p.Lz;

        build_cells();
        for (int ix = 0; ix < nx; ++ix) {
          for (int iy = 0; iy < ny; ++iy) {
            for (int iz = 0; iz < nz; ++iz) {
              int c1 = (ix * ny + iy) * nz + iz;
              for (int i = head[c1]; i != -1; i = next[i]) {
                double xi = x[i], yi = y[i], zi = z[i];
                for (int dx_c = -1; dx_c <= 1; ++dx_c) {
                  int jx = ix + dx_c;
                  if (jx < 0) jx += nx; else if (jx >= nx) jx -= nx;
                  for (int dy_c = -1; dy_c <= 1; ++dy_c) {
                    int jy = iy + dy_c;
                    if (jy < 0) jy += ny; else if (jy >= ny) jy -= ny;
                    for (int dz_c = -1; dz_c <= 1; ++dz_c) {
                      int jz = iz + dz_c;
                      if (jz < 0) jz += nz; else if (jz >= nz) jz -= nz;
                      int c2 = (jx * ny + jy) * nz + jz;
                      if (c2 < c1) continue;
                      for (int j = head[c2]; j != -1; j = next[j]) {
                        if (c2 == c1 && j <= i) continue;
                        double dx = min_img(xi - x[j], Lx);
                        double dy = min_img(yi - y[j], Ly);
                        double dz = min_img(zi - z[j], Lz);
                        double r2 = dx * dx + dy * dy + dz * dz;
                        if (r2 >= rcut2 || r2 < 1e-18) continue;

                        if (do_force && r2 < r_pot2) {
                            double f_over_r = 0.0;
                            if (is_harm) {
                                double r = std::sqrt(r2);
                                f_over_r = p.k_harm * (1.0 - r) / r;
                            } else {
                                double inv_r2 = 1.0 / r2;
                                double inv_r6 = inv_r2 * inv_r2 * inv_r2;
                                f_over_r = eps24 * inv_r2 * inv_r6 * (2.0 * inv_r6 - 1.0);
                            }
                            double fmag2 = f_over_r * f_over_r * r2;
                            if (fmag2 > fmax * fmax) {
                                f_over_r *= fmax / std::sqrt(fmag2);
                            }
                            double dfx = f_over_r * dx;
                            double dfy = f_over_r * dy;
                            double dfz = f_over_r * dz;
                            fx[i] += dfx; fy[i] += dfy; fz[i] += dfz;
                            fx[j] -= dfx; fy[j] -= dfy; fz[j] -= dfz;
                        }
                        if (pair_sense && r2 < rs2) {
                            double u = 1.0 - r2 * inv_rs2;
                            double w = Cw * u * u;
                            rhoK[i] += w;
                            rhoK[j] += w;
                            if (p.chi != 0.0) {
                                // grad_{r_i} W(r_i - r_j) = (dW/dr * 1/r) * (r_i - r_j)
                                double dw = dW_fac * u;
                                double dgx = dw * dx;
                                double dgy = dw * dy;
                                double dgz = dw * dz;
                                gx[i] += dgx; gy[i] += dgy; gz[i] += dgz;
                                gx[j] -= dgx; gy[j] -= dgy; gz[j] -= dgz;
                            }
                        }
                      }
                    }
                  }
                }
              }
            }
          }
        }
    }

    void step(double dt, bool active_on) {
        compute_forces_and_sensing();
        double sq_2Dt = (p.Dt > 0.0) ? std::sqrt(2.0 * p.Dt * dt) : 0.0;
        double sq_2Dr = std::sqrt(2.0 * p.Dr * dt);
        double Lx = p.Lx, Ly = p.Ly, Lz = p.Lz;
        double tcap = p.torque_cap;
        for (int i = 0; i < N; ++i) {
            double vi = 0.0;
            if (active_on) {
                if (p.qs_on) {
                    double reff = rhoK[i];
                    if (p.b0_var != 0.0) {
                        reff = std::max(0.0, reff - p.b0_var * varK[i]);
                    } else if (p.cg_var != 0.0) {
                        double g2 = gx[i] * gx[i] + gy[i] * gy[i] + gz[i] * gz[i];
                        reff = std::max(0.0, reff - p.cg_var * g2);
                    }
                    vi = p.v1 + 0.5 * (p.v0 - p.v1) * (1.0 - std::tanh((reff - p.rho_w) / p.qs_w));
                } else {
                    vi = p.v0;
                }
            }
            double dx = (vi * qx[i] + fx[i]) * dt;
            double dy = (vi * qy[i] + fy[i]) * dt;
            double dz = (vi * qz[i] + fz[i]) * dt;
            if (sq_2Dt > 0.0) {
                dx += sq_2Dt * rng.normal();
                dy += sq_2Dt * rng.normal();
                dz += sq_2Dt * rng.normal();
            }
            x[i] = wrap(x[i] + dx, Lx);
            y[i] = wrap(y[i] + dy, Ly);
            z[i] = wrap(z[i] + dz, Lz);

            if (active_on) {
                double ox = qx[i], oy = qy[i], oz = qz[i];
                // Deterministic torque dq = chi * (I - q q) * g * dt
                double dqx = 0.0, dqy = 0.0, dqz = 0.0;
                if (p.chi != 0.0) {
                    double dot = ox * gx[i] + oy * gy[i] + oz * gz[i];
                    double tx = p.chi * (gx[i] - dot * ox);
                    double ty = p.chi * (gy[i] - dot * oy);
                    double tz = p.chi * (gz[i] - dot * oz);
                    double tm = std::sqrt(tx * tx + ty * ty + tz * tz);
                    if (tm > tcap) {
                        double sc = tcap / tm;
                        tx *= sc; ty *= sc; tz *= sc;
                    }
                    dqx = tx * dt; dqy = ty * dt; dqz = tz * dt;
                }
                // Rotational Brownian motion on S^2: exact tangent-space step via q x dW
                double wx = sq_2Dr * rng.normal();
                double wy = sq_2Dr * rng.normal();
                double wz = sq_2Dr * rng.normal();
                // q x w
                double rx = oy * wz - oz * wy;
                double ry = oz * wx - ox * wz;
                double rz = ox * wy - oy * wx;
                double nxq = ox + dqx + rx;
                double nyq = oy + dqy + ry;
                double nzq = oz + dqz + rz;
                double invn = 1.0 / std::sqrt(nxq * nxq + nyq * nyq + nzq * nzq);
                qx[i] = nxq * invn;
                qy[i] = nyq * invn;
                qz[i] = nzq * invn;
            }
        }
    }

    struct BubbleInfo {
        double vol = 0.0, R = 0.0, cx = 0.0, cy = 0.0, cz = 0.0;
        int cells = 0, surf_faces = 0;
        double sphericity = 0.0;
    };

    void smooth_grid() {
        std::fill(grid_raw.begin(), grid_raw.end(), 0.0);
        double inv_vc = 1.0 / (gdx * gdy * gdz);
        for (int i = 0; i < N; ++i) {
            int ix = int(x[i] / gdx); if (ix >= gnx) ix = gnx - 1;
            int iy = int(y[i] / gdy); if (iy >= gny) iy = gny - 1;
            int iz = int(z[i] / gdz); if (iz >= gnz) iz = gnz - 1;
            grid_raw[(ix * gny + iy) * gnz + iz] += inv_vc;
        }
        int kw = int(gkern.size()) / 2;
        // Separable 3D periodic Gaussian convolution: x -> y -> z
        for (int ix = 0; ix < gnx; ++ix)
          for (int iy = 0; iy < gny; ++iy)
            for (int iz = 0; iz < gnz; ++iz) {
                double s = 0.0;
                for (int k = -kw; k <= kw; ++k) {
                    int jx = (ix + k + gnx) % gnx;
                    s += gkern[k + kw] * grid_raw[(jx * gny + iy) * gnz + iz];
                }
                grid_sm[(ix * gny + iy) * gnz + iz] = s;
            }
        for (int ix = 0; ix < gnx; ++ix)
          for (int iy = 0; iy < gny; ++iy)
            for (int iz = 0; iz < gnz; ++iz) {
                double s = 0.0;
                for (int k = -kw; k <= kw; ++k) {
                    int jy = (iy + k + gny) % gny;
                    s += gkern[k + kw] * grid_sm[(ix * gny + jy) * gnz + iz];
                }
                grid_tmp[(ix * gny + iy) * gnz + iz] = s;
            }
        for (int ix = 0; ix < gnx; ++ix)
          for (int iy = 0; iy < gny; ++iy)
            for (int iz = 0; iz < gnz; ++iz) {
                double s = 0.0;
                for (int k = -kw; k <= kw; ++k) {
                    int jz = (iz + k + gnz) % gnz;
                    s += gkern[k + kw] * grid_tmp[(ix * gny + iy) * gnz + jz];
                }
                grid_sm[(ix * gny + iy) * gnz + iz] = s;
            }
    }

    std::vector<BubbleInfo> find_bubbles() {
        smooth_grid();
        std::fill(label.begin(), label.end(), -1);
        std::vector<BubbleInfo> bubs;
        double vc = gdx * gdy * gdz;
        double fa_x = gdy * gdz, fa_y = gdx * gdz, fa_z = gdx * gdy;
        static const int nb[6][3] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
        double thr = p.rho_thresh;
        std::queue<int> q;
        for (int idx = 0; idx < gnx * gny * gnz; ++idx) {
            if (grid_sm[idx] >= thr || label[idx] != -1) continue;
            int id = int(bubs.size());
            label[idx] = id;
            q.push(idx);
            // Use trigonometric (circular) mean for periodic centroid
            double csx = 0, snx = 0, csy = 0, sny = 0, csz = 0, snz = 0;
            int cnt = 0;
            double area = 0.0;
            while (!q.empty()) {
                int u = q.front(); q.pop();
                int iz = u % gnz;
                int iy = (u / gnz) % gny;
                int ix = u / (gny * gnz);
                cnt++;
                double thx = 2.0 * M_PI * (ix + 0.5) / gnx;
                double thy = 2.0 * M_PI * (iy + 0.5) / gny;
                double thz = 2.0 * M_PI * (iz + 0.5) / gnz;
                csx += std::cos(thx); snx += std::sin(thx);
                csy += std::cos(thy); sny += std::sin(thy);
                csz += std::cos(thz); snz += std::sin(thz);
                for (int d = 0; d < 6; ++d) {
                    int jx = (ix + nb[d][0] + gnx) % gnx;
                    int jy = (iy + nb[d][1] + gny) % gny;
                    int jz = (iz + nb[d][2] + gnz) % gnz;
                    int v = (jx * gny + jy) * gnz + jz;
                    if (grid_sm[v] >= thr) {
                        area += (d < 2) ? fa_x : ((d < 4) ? fa_y : fa_z);
                    } else if (label[v] == -1) {
                        label[v] = id;
                        q.push(v);
                    }
                }
            }
            BubbleInfo bi;
            bi.cells = cnt;
            bi.vol = cnt * vc;
            bi.R = std::cbrt(3.0 * bi.vol / (4.0 * M_PI));
            bi.cx = wrap(std::atan2(snx, csx) * p.Lx / (2.0 * M_PI), p.Lx);
            bi.cy = wrap(std::atan2(sny, csy) * p.Ly / (2.0 * M_PI), p.Ly);
            bi.cz = wrap(std::atan2(snz, csz) * p.Lz / (2.0 * M_PI), p.Lz);
            // Approximate smooth sphericity (note: staircased cube surface area is ~1.5x sphere area)
            bi.sphericity = (area > 0) ? (std::pow(M_PI, 1.0/3.0) * std::pow(6.0 * bi.vol, 2.0/3.0) / area) : 0.0;
            bubs.push_back(bi);
        }
        std::sort(bubs.begin(), bubs.end(), [](const BubbleInfo& a, const BubbleInfo& b){ return a.vol > b.vol; });
        return bubs;
    }

    // Track the two bubbles closest to initial centers (or largest two if merged/lost)
    std::pair<BubbleInfo, BubbleInfo> match_two(const std::vector<BubbleInfo>& bubs,
                                                double c1x, double c1y, double c1z,
                                                double c2x, double c2y, double c2z,
                                                int& id1, int& id2) const {
        id1 = -1; id2 = -1;
        double best1 = 1e9, best2 = 1e9;
        for (int i = 0; i < int(bubs.size()); ++i) {
            if (bubs[i].vol < 2.0) continue;
            double d1 = std::hypot(std::hypot(min_img(bubs[i].cx - c1x, p.Lx), min_img(bubs[i].cy - c1y, p.Ly)),
                                   min_img(bubs[i].cz - c1z, p.Lz));
            if (d1 < best1 && d1 < 7.0) { best1 = d1; id1 = i; }
        }
        for (int i = 0; i < int(bubs.size()); ++i) {
            if (i == id1 || bubs[i].vol < 2.0) continue;
            double d2 = std::hypot(std::hypot(min_img(bubs[i].cx - c2x, p.Lx), min_img(bubs[i].cy - c2y, p.Ly)),
                                   min_img(bubs[i].cz - c2z, p.Lz));
            if (d2 < best2 && d2 < 7.0) { best2 = d2; id2 = i; }
        }
        BubbleInfo b1 = (id1 >= 0) ? bubs[id1] : BubbleInfo{};
        BubbleInfo b2 = (id2 >= 0) ? bubs[id2] : BubbleInfo{};
        return {b1, b2};
    }

    // Measure average density in shell [R + 1.5, R + 3.0] outside a bubble (not overlapping other bubbles)
    void shell_stats(const BubbleInfo& b, double dr_in, double dr_out, double& rho_out, double& mr_int) const {
        if (b.R <= 0.1) { rho_out = 0; mr_int = 0; return; }
        double r_a = b.R + dr_in, r_b = b.R + dr_out;
        double r_i1 = std::max(0.0, b.R - 1.5), r_i2 = b.R + 1.5;
        int cnt = 0, cnt_i = 0;
        double mr_sum = 0.0;
        for (int i = 0; i < N; ++i) {
            double dx = min_img(x[i] - b.cx, p.Lx);
            double dy = min_img(y[i] - b.cy, p.Ly);
            double dz = min_img(z[i] - b.cz, p.Lz);
            double r = std::sqrt(dx * dx + dy * dy + dz * dz);
            if (r >= r_a && r < r_b) cnt++;
            if (r >= r_i1 && r < r_i2 && r > 1e-6) {
                mr_sum += (qx[i] * dx + qy[i] * dy + qz[i] * dz) / r;
                cnt_i++;
            }
        }
        double vshell = (4.0 / 3.0) * M_PI * (r_b * r_b * r_b - r_a * r_a * r_a);
        rho_out = cnt / vshell;
        mr_int = (cnt_i > 0) ? (mr_sum / cnt_i) : 0.0;
    }

    void write_profile(const std::string& path, const BubbleInfo& b1, const BubbleInfo& b2, double t) const {
        std::ofstream ofs(path, std::ios::app);
        double dr = 0.5;
        int nb = 24;
        for (int id = 1; id <= 2; ++id) {
            const BubbleInfo& b = (id == 1) ? b1 : b2;
            if (b.R <= 0.1) continue;
            std::vector<int> cnt(nb, 0);
            std::vector<double> mrs(nb, 0.0);
            for (int i = 0; i < N; ++i) {
                double dx = min_img(x[i] - b.cx, p.Lx);
                double dy = min_img(y[i] - b.cy, p.Ly);
                double dz = min_img(z[i] - b.cz, p.Lz);
                double r = std::sqrt(dx * dx + dy * dy + dz * dz);
                int k = int(r / dr);
                if (k >= 0 && k < nb) {
                    cnt[k]++;
                    if (r > 1e-6) mrs[k] += (qx[i] * dx + qy[i] * dy + qz[i] * dz) / r;
                }
            }
            for (int k = 0; k < nb; ++k) {
                double r0 = k * dr, r1 = (k + 1) * dr;
                double vs = (4.0 / 3.0) * M_PI * (r1 * r1 * r1 - r0 * r0 * r0);
                double rm = 0.5 * (r0 + r1);
                ofs << t << "," << id << "," << b.R << "," << rm << "," << cnt[k] / vs << ","
                    << ((cnt[k] > 0) ? mrs[k] / cnt[k] : 0.0) << "\n";
            }
        }
    }

    void run() {
        std::ofstream ofs(p.out_csv);
        if (p.init != "eos") {
            ofs << "t,N,nbub,V1,R1,c1x,c1y,c1z,sph1,rho_out1,mr1,V2,R2,c2x,c2y,c2z,sph2,rho_out2,mr2,Vtot_bub,Vother,gap12,max_bub_V\n";
        }
        if (!p.prof_csv.empty() && p.init != "eos") {
            std::ofstream pfs(p.prof_csv);
            pfs << "t,id,R_bub,r,rho,m_r\n";
        }
        if (p.init == "eos") {
            int nsteps = int(std::round(p.t_total / p.dt));
            int nsamp = std::max(1, int(std::round(p.t_sample / p.dt)));
            double Vbox = p.Lx * p.Ly * p.Lz;
            ofs << "t,N,rho,pC,Ubar,p_act,P_tot\n";
            const int is_harm = (p.mode == "harmonic");
            const double eps24 = 24.0 * p.eps_pot;
            for (int s = 1; s <= nsteps; ++s) {
                step(p.dt, true);
                if (s % nsamp == 0) {
                    double vir = 0.0;
                    for (int ix = 0; ix < nx; ++ix)
                      for (int iy = 0; iy < ny; ++iy)
                        for (int iz = 0; iz < nz; ++iz) {
                          int c1 = (ix*ny+iy)*nz+iz;
                          for (int i = head[c1]; i != -1; i = next[i])
                            for (int dc1=-1; dc1<=1; ++dc1) {
                              int jx=(ix+dc1+nx)%nx;
                              for (int dc2=-1; dc2<=1; ++dc2) {
                                int jy=(iy+dc2+ny)%ny;
                                for (int dc3=-1; dc3<=1; ++dc3) {
                                  int jz=(iz+dc3+nz)%nz;
                                  int c2=(jx*ny+jy)*nz+jz;
                                  if (c2 < c1) continue;
                                  for (int j = head[c2]; j != -1; j = next[j]) {
                                    if (c2 == c1 && j <= i) continue;
                                    double dx = min_img(x[i]-x[j], p.Lx);
                                    double dy = min_img(y[i]-y[j], p.Ly);
                                    double dz = min_img(z[i]-z[j], p.Lz);
                                    double r2 = dx*dx+dy*dy+dz*dz;
                                    if (r2 >= r_pot2 || r2 < 1e-18) continue;
                                    double f_or = 0.0;
                                    if (is_harm) { double r = std::sqrt(r2); f_or = p.k_harm*(1.0-r)/r; }
                                    else { double ir2=1.0/r2, ir6=ir2*ir2*ir2; f_or = eps24*ir2*ir6*(2.0*ir6-1.0); }
                                    vir += f_or * r2;
                                  }
                                }
                              }
                            }
                        }
                    double pC = vir / (3.0 * Vbox);
                    double ub = 0.0;
                    for (int i = 0; i < N; ++i) {
                        ub += (p.v0 + fx[i]*qx[i] + fy[i]*qy[i] + fz[i]*qz[i]) / p.v0;
                    }
                    ub /= N;
                    double rho = N / Vbox;
                    double pact = rho * (p.v0 * p.v0 / p.Dr) * ub / 6.0;
                    ofs << s*p.dt << "," << N << "," << rho << "," << pC << "," << ub << "," << pact << "," << (pC + pact) << "\n";
                    ofs.flush();
                }
            }
            return;
        }
        // Short passive relaxation if non-pure (resolves FCC/bubble overlap cleanly)
        if (!p.qs_pure && p.t_melt > 0.0) {
            int nmelt = int(std::round(p.t_melt / p.dt));
            // Keep initial bubble empty by gentle wall-free overdamped relaxation
            for (int s = 0; s < nmelt; ++s) {
                compute_forces_and_sensing();
                double sq = (p.Dt > 0.0) ? std::sqrt(2.0 * std::max(p.Dt, 0.05) * p.dt) : std::sqrt(2.0 * 0.05 * p.dt);
                for (int i = 0; i < N; ++i) {
                    double nx_ = wrap(x[i] + fx[i] * p.dt + sq * rng.normal(), p.Lx);
                    double ny_ = wrap(y[i] + fy[i] * p.dt + sq * rng.normal(), p.Ly);
                    double nz_ = wrap(z[i] + fz[i] * p.dt + sq * rng.normal(), p.Lz);
                    double rb;
                    if (!in_bubble(nx_, ny_, nz_, rb)) {
                        x[i] = nx_; y[i] = ny_; z[i] = nz_;
                    }
                }
            }
        }
        // Initial bubble centroids
        double c1x = 0.25 * p.Lx, c1y = 0.5 * p.Ly, c1z = 0.5 * p.Lz;
        double c2x = 0.75 * p.Lx, c2y = 0.5 * p.Ly, c2z = 0.5 * p.Lz;
        if (p.init == "one_bubble") { c1x = 0.5 * p.Lx; c2x = -999; }

        int nsteps = int(std::round(p.t_total / p.dt));
        int nsamp = std::max(1, int(std::round(p.t_sample / p.dt)));

        auto sample = [&](double t) {
            auto bubs = find_bubbles();
            double vtot = 0.0, vmax = 0.0;
            for (const auto& b : bubs) {
                vtot += b.vol;
                if (b.vol > vmax) vmax = b.vol;
            }
            if (p.init == "slab") {
                // Report slab density profile summary in V1/V2 cols
                double n_in = 0, n_out = 0;
                double w_in = p.slab_frac * p.Lx;
                for (int i = 0; i < N; ++i) {
                    double d = std::fabs(min_img(x[i] - 0.5 * p.Lx, p.Lx));
                    if (d < 0.25 * w_in) n_in++;
                    else if (d > 0.5 * p.Lx - 0.25 * (p.Lx - w_in)) n_out++;
                }
                double rho_in = n_in / (0.5 * w_in * p.Ly * p.Lz);
                double rho_out = n_out / (0.5 * (p.Lx - w_in) * p.Ly * p.Lz);
                ofs << t << "," << N << "," << bubs.size() << ","
                    << rho_in << ",0,0,0,0,0,0,0,"
                    << rho_out << ",0,0,0,0,0,0,0,"
                    << vtot << ",0,0," << vmax << "\n";
                ofs.flush();
                return;
            }
            int id1 = -1, id2 = -1;
            BubbleInfo b1, b2;
            if (p.init == "two_bubble") {
                auto pr = match_two(bubs, c1x, c1y, c1z, c2x, c2y, c2z, id1, id2);
                b1 = pr.first; b2 = pr.second;
                if (id1 >= 0) { c1x = b1.cx; c1y = b1.cy; c1z = b1.cz; }
                if (id2 >= 0) { c2x = b2.cx; c2y = b2.cy; c2z = b2.cz; }
            } else {
                auto pr = match_two(bubs, c1x, c1y, c1z, -999, 0, 0, id1, id2);
                b1 = pr.first;
                if (id1 >= 0) { c1x = b1.cx; c1y = b1.cy; c1z = b1.cz; }
            }
            double rho_out1, mr1, rho_out2, mr2;
            shell_stats(b1, 1.5, 3.0, rho_out1, mr1);
            shell_stats(b2, 1.5, 3.0, rho_out2, mr2);
            double vother = vtot - b1.vol - b2.vol;
            double gap12 = (id1 >= 0 && id2 >= 0) ?
                (std::hypot(std::hypot(min_img(b1.cx - b2.cx, p.Lx), min_img(b1.cy - b2.cy, p.Ly)),
                            min_img(b1.cz - b2.cz, p.Lz)) - b1.R - b2.R) : -1.0;
            ofs << t << "," << N << "," << bubs.size() << ","
                << b1.vol << "," << b1.R << "," << b1.cx << "," << b1.cy << "," << b1.cz << ","
                << b1.sphericity << "," << rho_out1 << "," << mr1 << ","
                << b2.vol << "," << b2.R << "," << b2.cx << "," << b2.cy << "," << b2.cz << ","
                << b2.sphericity << "," << rho_out2 << "," << mr2 << ","
                << vtot << "," << vother << "," << gap12 << "," << vmax << "\n";
            ofs.flush();
            if (!p.prof_csv.empty() && t >= 0.4 * p.t_total) {
                write_profile(p.prof_csv, b1, b2, t);
            }
        };

        sample(0.0);
        for (int s = 1; s <= nsteps; ++s) {
            step(p.dt, true);
            if (s % nsamp == 0) sample(s * p.dt);
        }
        std::cerr << "Done: N=" << N << " mode=" << p.mode << " chi=" << p.chi
                  << " qs=" << p.qs_on << " pure=" << p.qs_pure << " -> " << p.out_csv << "\n";
    }
};

static Params parse_args(int argc, char** argv) {
    Params p;
    for (int i = 1; i + 1 < argc; i += 2) {
        std::string k = argv[i], v = argv[i + 1];
        if (k == "--mode") p.mode = v;
        else if (k == "--init") p.init = v;
        else if (k == "--Lx") p.Lx = std::stod(v);
        else if (k == "--Ly") p.Ly = std::stod(v);
        else if (k == "--Lz") p.Lz = std::stod(v);
        else if (k == "--rho_liq") p.rho_liq = std::stod(v);
        else if (k == "--rho_gas") p.rho_gas = std::stod(v);
        else if (k == "--R1") p.R1 = std::stod(v);
        else if (k == "--R2") p.R2 = std::stod(v);
        else if (k == "--v0") p.v0 = std::stod(v);
        else if (k == "--v1") p.v1 = std::stod(v);
        else if (k == "--Dr") p.Dr = std::stod(v);
        else if (k == "--Dt") p.Dt = std::stod(v);
        else if (k == "--eps") p.eps_pot = std::stod(v);
        else if (k == "--k_harm") p.k_harm = std::stod(v);
        else if (k == "--r_s") p.r_s = std::stod(v);
        else if (k == "--chi") p.chi = std::stod(v);
        else if (k == "--qs_on") p.qs_on = std::stoi(v);
        else if (k == "--qs_pure") p.qs_pure = std::stoi(v);
        else if (k == "--rho_w") p.rho_w = std::stod(v);
        else if (k == "--qs_w") p.qs_w = std::stod(v);
        else if (k == "--fmax") p.fmax = std::stod(v);
        else if (k == "--torque_cap") p.torque_cap = std::stod(v);
        else if (k == "--init_pol") p.init_pol = std::stod(v);
        else if (k == "--grid_sense") p.grid_sense = std::stoi(v);
        else if (k == "--sense_sig") p.sense_sig = std::stod(v);
        else if (k == "--sense_dx") p.sense_dx = std::stod(v);
        else if (k == "--cg_var") p.cg_var = std::stod(v);
        else if (k == "--b0_var") p.b0_var = std::stod(v);
        else if (k == "--dt") p.dt = std::stod(v);
        else if (k == "--t_melt") p.t_melt = std::stod(v);
        else if (k == "--t_total") p.t_total = std::stod(v);
        else if (k == "--t_sample") p.t_sample = std::stod(v);
        else if (k == "--grid_dx") p.grid_dx = std::stod(v);
        else if (k == "--rho_thresh") p.rho_thresh = std::stod(v);
        else if (k == "--smooth_sig") p.smooth_sig = std::stod(v);
        else if (k == "--slab_frac") p.slab_frac = std::stod(v);
        else if (k == "--seed") p.seed = std::stoi(v);
        else if (k == "--out") p.out_csv = v;
        else if (k == "--prof") p.prof_csv = v;
        else { std::cerr << "Unknown arg: " << k << "\n"; std::exit(1); }
    }
    return p;
}

int main(int argc, char** argv) {
    Params p = parse_args(argc, argv);
    Sim sim(p);
    sim.run();
    return 0;
}
