// Fast single-threaded 3D 50:50 binary harmonic-sphere MD simulator
// Model: Kob & Berthier, PRL 110, 245702 (2013) [arXiv:1301.1795]; Berthier & Witten (2009).
// Potential: V(r) = 0.5 * eps * (1 - r / sigma_ab)^2 * Theta(sigma_ab - r)
// Parameters: sigma_00 = 1.0, sigma_01 = 1.2, sigma_11 = 1.4, rho = 0.6749715, m = eps = k_B = 1.
// Temperatures are passed and reported as T_rep = T * 1e4.
//
// Optimizations (exact, zero approximation):
//   - Half-shell cell list builds a symmetric Verlet neighbor list (skin r_skin = 0.40)
//   - Rebuilt automatically whenever max(|dr_i|) since last build exceeds 0.5 * r_skin
//   - xoshiro256** RNG + cached polar Box-Muller Gaussian generator
//   - Strictly single-threaded C++17 stdlib only.
//
// Modes:
//   bench : throughput benchmark + NVE energy drift test if nve=1
//   bulk  : equilibrate C0 (or load), pin fraction c, run eq and/or low-overlap liquid trajectories
//   seed  : equilibrate C0 (or load), pin fraction c, randomize exterior outside sphere/slab of
//           radius/half-width Rs (optionally mismatched seed), release mobile particles, evolve with
//           local BAOAB Langevin MD (or Andersen VV), output radial/planar overlap & energy profiles.
//   spont : start from fully randomized low-overlap liquid under fixed pins, track global q(t),
//           e_pot(t), MSD(t), and high-overlap cluster statistics (spontaneous nucleation test).

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;
static constexpr double SIGMA[2][2] = {{1.0, 1.2}, {1.2, 1.4}};
static constexpr double SIGMA2[2][2] = {{1.0, 1.44}, {1.44, 1.96}};
static constexpr double INV_SIGMA[2][2] = {{1.0, 1.0 / 1.2}, {1.0 / 1.2, 1.0 / 1.4}};
static constexpr double R_CUT_MAX = 1.4;
static constexpr double R_SKIN = 0.40;
static constexpr double R_LIST = R_CUT_MAX + R_SKIN;
static constexpr double R_LIST2 = R_LIST * R_LIST;
static constexpr double R_REBUILD2 = (0.48 * R_SKIN) * (0.48 * R_SKIN);
static constexpr double RHO_DEFAULT = 0.6749715;

// Fast high-quality xoshiro256** PRNG
struct RNG {
    uint64_t s[4];
    bool has_g = false;
    double spare_g = 0.0;

    explicit RNG(uint64_t seed) {
        uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < 4; ++i) {
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
            z += 0x9e3779b97f4a7c15ULL;
        }
    }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next_u64() {
        uint64_t res = rotl(s[1] * 5, 7) * 9;
        uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return res;
    }
    inline double uni() { return (next_u64() >> 11) * (1.0 / 9007199254740992.0); }
    inline double gauss() {
        if (has_g) { has_g = false; return spare_g; }
        double u, v, r2;
        do {
            u = 2.0 * uni() - 1.0;
            v = 2.0 * uni() - 1.0;
            r2 = u * u + v * v;
        } while (r2 >= 1.0 || r2 < 1e-30);
        double fac = std::sqrt(-2.0 * std::log(r2) / r2);
        spare_g = v * fac;
        has_g = true;
        return u * fac;
    }
    inline int randint(int n) { return static_cast<int>(next_u64() % static_cast<uint64_t>(n)); }
    template <class T> void shuffle(std::vector<T>& a) {
        for (int i = static_cast<int>(a.size()) - 1; i > 0; --i)
            std::swap(a[i], a[randint(i + 1)]);
    }
};

struct CellList {
    int nc = 1;
    double cell_size = 1.0, inv_cs = 1.0;
    std::vector<int> head, next;

    void init(double L, double rcut, int N) {
        nc = std::max(1, static_cast<int>(std::floor(L / rcut)));
        cell_size = L / nc;
        inv_cs = 1.0 / cell_size;
        head.assign(nc * nc * nc, -1);
        next.assign(N, -1);
    }
    inline int idx(int ix, int iy, int iz) const { return (ix * nc + iy) * nc + iz; }
    void build(const std::vector<double>& x, const std::vector<double>& y,
               const std::vector<double>& z) {
        std::fill(head.begin(), head.end(), -1);
        int N = static_cast<int>(x.size());
        for (int i = 0; i < N; ++i) {
            int ix = static_cast<int>(x[i] * inv_cs);
            int iy = static_cast<int>(y[i] * inv_cs);
            int iz = static_cast<int>(z[i] * inv_cs);
            if (ix >= nc) ix = nc - 1; else if (ix < 0) ix = 0;
            if (iy >= nc) iy = nc - 1; else if (iy < 0) iy = 0;
            if (iz >= nc) iz = nc - 1; else if (iz < 0) iz = 0;
            int c = idx(ix, iy, iz);
            next[i] = head[c];
            head[c] = i;
        }
    }
};

// Half-shell 13 forward neighbor offsets + self cell (0,0,0) handled separately
static constexpr int HALF_OFF[13][3] = {
    {1,0,0}, {1,1,0}, {1,-1,0}, {0,1,0},
    {0,0,1}, {1,0,1}, {-1,0,1}, {0,1,1}, {0,-1,1},
    {1,1,1}, {1,-1,1}, {-1,1,1}, {-1,-1,1}
};

struct System {
    int N = 0;
    double rho = RHO_DEFAULT;
    double L = 1.0, halfL = 0.5, invL = 1.0;
    std::vector<int> type;
    std::vector<uint8_t> frozen, pinned;
    std::vector<double> x, y, z, vx, vy, vz, fx, fy, fz;
    double pe = 0.0;

    // Verlet neighbor list
    CellList cl;
    std::vector<int> nb_i, nb_j; // flat list of pairs (i, j) with at least one non-frozen? Wait: store all pairs!
    std::vector<double> rx_build, ry_build, rz_build; // positions at last rebuild
    bool nl_valid = false;
    int nl_rebuilds = 0;

    void init_lattice(int N_, double rho_, RNG& rng) {
        N = N_; rho = rho_;
        L = std::cbrt(static_cast<double>(N) / rho);
        halfL = 0.5 * L; invL = 1.0 / L;
        type.assign(N, 0);
        frozen.assign(N, 0);
        pinned.assign(N, 0);
        x.resize(N); y.resize(N); z.resize(N);
        vx.assign(N, 0.0); vy.assign(N, 0.0); vz.assign(N, 0.0);
        fx.assign(N, 0.0); fy.assign(N, 0.0); fz.assign(N, 0.0);
        rx_build.assign(N, 0.0); ry_build.assign(N, 0.0); rz_build.assign(N, 0.0);
        int m = 1; while (m * m * m < N) ++m;
        double a = L / m; int idx = 0;
        for (int ix = 0; ix < m && idx < N; ++ix)
            for (int iy = 0; iy < m && idx < N; ++iy)
                for (int iz = 0; iz < m && idx < N; ++iz) {
                    x[idx] = wrap((ix + 0.5) * a + (rng.uni() - 0.5) * 0.1 * a);
                    y[idx] = wrap((iy + 0.5) * a + (rng.uni() - 0.5) * 0.1 * a);
                    z[idx] = wrap((iz + 0.5) * a + (rng.uni() - 0.5) * 0.1 * a);
                    ++idx;
                }
        for (int i = 0; i < N; ++i) type[i] = (i < N / 2) ? 0 : 1;
        rng.shuffle(type);
        cl.init(L, R_LIST, N);
        nl_valid = false;
    }

    inline double wrap(double r) const {
        if (r >= L) { r -= L; if (r >= L) r -= L * std::floor(r * invL); }
        else if (r < 0.0) { r += L; if (r < 0.0) r -= L * std::floor(r * invL); }
        return r;
    }
    inline double min_img(double d) const {
        if (d > halfL) d -= L;
        else if (d < -halfL) d += L;
        return d;
    }

    void assign_velocities(double T, RNG& rng) {
        double sd = std::sqrt(T);
        for (int i = 0; i < N; ++i) {
            if (frozen[i]) { vx[i] = vy[i] = vz[i] = 0.0; }
            else { vx[i] = sd * rng.gauss(); vy[i] = sd * rng.gauss(); vz[i] = sd * rng.gauss(); }
        }
    }

    void invalidate_nl() { nl_valid = false; }

    void rebuild_nl() {
        nb_i.clear(); nb_j.clear();
        cl.build(x, y, z);
        int nc = cl.nc;
        if (nc < 3) {
            for (int i = 0; i < N; ++i)
                for (int j = i + 1; j < N; ++j) {
                    if (frozen[i] && frozen[j]) continue;
                    double dx = min_img(x[i] - x[j]);
                    double dy = min_img(y[i] - y[j]);
                    double dz = min_img(z[i] - z[j]);
                    if (dx * dx + dy * dy + dz * dz < R_LIST2) {
                        nb_i.push_back(i); nb_j.push_back(j);
                    }
                }
        } else {
            for (int ix = 0; ix < nc; ++ix)
              for (int iy = 0; iy < nc; ++iy)
                for (int iz = 0; iz < nc; ++iz) {
                  int ci = cl.idx(ix, iy, iz);
                  for (int i = cl.head[ci]; i != -1; i = cl.next[i]) {
                    double xi = x[i], yi = y[i], zi = z[i];
                    uint8_t fi = frozen[i];
                    // same cell: j after i in linked list
                    for (int j = cl.next[i]; j != -1; j = cl.next[j]) {
                        if (fi && frozen[j]) continue;
                        double dx = min_img(xi - x[j]);
                        double dy = min_img(yi - y[j]);
                        double dz = min_img(zi - z[j]);
                        if (dx * dx + dy * dy + dz * dz < R_LIST2) {
                            nb_i.push_back(i); nb_j.push_back(j);
                        }
                    }
                    // 13 forward neighbor cells
                    for (int d = 0; d < 13; ++d) {
                        int jx = ix + HALF_OFF[d][0]; if (jx < 0) jx += nc; else if (jx >= nc) jx -= nc;
                        int jy = iy + HALF_OFF[d][1]; if (jy < 0) jy += nc; else if (jy >= nc) jy -= nc;
                        int jz = iz + HALF_OFF[d][2]; if (jz >= nc) jz -= nc;
                        int cj = cl.idx(jx, jy, jz);
                        for (int j = cl.head[cj]; j != -1; j = cl.next[j]) {
                            if (fi && frozen[j]) continue;
                            double dx = min_img(xi - x[j]);
                            double dy = min_img(yi - y[j]);
                            double dz = min_img(zi - z[j]);
                            if (dx * dx + dy * dy + dz * dz < R_LIST2) {
                                nb_i.push_back(i); nb_j.push_back(j);
                            }
                        }
                    }
                  }
                }
        }
        rx_build = x; ry_build = y; rz_build = z;
        nl_valid = true;
        ++nl_rebuilds;
    }

    inline bool need_rebuild() const {
        if (!nl_valid) return true;
        for (int i = 0; i < N; ++i) {
            if (frozen[i]) continue;
            double dx = x[i] - rx_build[i]; if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
            double dy = y[i] - ry_build[i]; if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
            double dz = z[i] - rz_build[i]; if (dz > halfL) dz -= L; else if (dz < -halfL) dz += L;
            if (dx * dx + dy * dy + dz * dz > R_REBUILD2) return true;
        }
        return false;
    }

    void compute_forces() {
        if (need_rebuild()) rebuild_nl();
        std::fill(fx.begin(), fx.end(), 0.0);
        std::fill(fy.begin(), fy.end(), 0.0);
        std::fill(fz.begin(), fz.end(), 0.0);
        double e_sum = 0.0;
        const int np = static_cast<int>(nb_i.size());
        const int* __restrict__ ni = nb_i.data();
        const int* __restrict__ nj = nb_j.data();
        const int* __restrict__ tp = type.data();
        const uint8_t* __restrict__ fr = frozen.data();
        const double* __restrict__ xx = x.data();
        const double* __restrict__ yy = y.data();
        const double* __restrict__ zz = z.data();
        double* __restrict__ fxx_a = fx.data();
        double* __restrict__ fyy_a = fy.data();
        double* __restrict__ fzz_a = fz.data();
        const double hL = halfL, LL = L;

        for (int k = 0; k < np; ++k) {
            int i = ni[k], j = nj[k];
            double dx = xx[i] - xx[j]; if (dx > hL) dx -= LL; else if (dx < -hL) dx += LL;
            double dy = yy[i] - yy[j]; if (dy > hL) dy -= LL; else if (dy < -hL) dy += LL;
            double dz = zz[i] - zz[j]; if (dz > hL) dz -= LL; else if (dz < -hL) dz += LL;
            double r2 = dx * dx + dy * dy + dz * dz;
            int ti = tp[i], tj = tp[j];
            double s2 = SIGMA2[ti][tj];
            if (r2 < s2) {
                double r = std::sqrt(r2);
                if (r < 1e-12) { r = 1e-12; dx = 1e-12; dy = 0.0; dz = 0.0; }
                double invs = INV_SIGMA[ti][tj];
                double ov = 1.0 - r * invs;
                e_sum += 0.5 * ov * ov;
                double fac = ov * invs / r;
                double fpx = fac * dx, fpy = fac * dy, fpz = fac * dz;
                if (!fr[i]) { fxx_a[i] += fpx; fyy_a[i] += fpy; fzz_a[i] += fpz; }
                if (!fr[j]) { fxx_a[j] -= fpx; fyy_a[j] -= fpy; fzz_a[j] -= fpz; }
            }
        }
        pe = e_sum;
    }

    // Per-particle potential energy (0.5 per pair; total sum == 0.5 * sum_i pei[i]... wait: 0.25 per particle * 2 = 0.5)
    std::vector<double> particle_pe() {
        if (need_rebuild()) rebuild_nl();
        std::vector<double> pei(N, 0.0);
        const int np = static_cast<int>(nb_i.size());
        for (int k = 0; k < np; ++k) {
            int i = nb_i[k], j = nb_j[k];
            double dx = min_img(x[i] - x[j]);
            double dy = min_img(y[i] - y[j]);
            double dz = min_img(z[i] - z[j]);
            double r2 = dx * dx + dy * dy + dz * dz;
            int ti = type[i], tj = type[j];
            if (r2 < SIGMA2[ti][tj]) {
                double ov = 1.0 - std::sqrt(r2) * INV_SIGMA[ti][tj];
                double e = 0.25 * ov * ov;
                pei[i] += e;
                pei[j] += e;
            }
        }
        return pei;
    }

    void step_baoab(double dt, double T, double gamma, RNG& rng,
                    bool use_wall = false, const std::string& geom = "sphere",
                    double cx = 0, double cy = 0, double cz = 0, double Rwall = 0) {
        double hdt = 0.5 * dt;
        double c1 = std::exp(-gamma * dt);
        double c2 = std::sqrt(T * (1.0 - c1 * c1));
        for (int i = 0; i < N; ++i) {
            if (frozen[i]) continue;
            vx[i] += hdt * fx[i]; vy[i] += hdt * fy[i]; vz[i] += hdt * fz[i];
            x[i] = wrap(x[i] + hdt * vx[i]);
            y[i] = wrap(y[i] + hdt * vy[i]);
            z[i] = wrap(z[i] + hdt * vz[i]);
            vx[i] = c1 * vx[i] + c2 * rng.gauss();
            vy[i] = c1 * vy[i] + c2 * rng.gauss();
            vz[i] = c1 * vz[i] + c2 * rng.gauss();
            x[i] = wrap(x[i] + hdt * vx[i]);
            y[i] = wrap(y[i] + hdt * vy[i]);
            z[i] = wrap(z[i] + hdt * vz[i]);
        }
        compute_forces();
        if (use_wall && Rwall > 0.0) {
            // Hard-ish restoring force preventing exterior particles from penetrating frozen seed
            const double kw = 20.0;
            for (int i = 0; i < N; ++i) {
                if (frozen[i]) continue;
                if (geom == "slab") {
                    double dz = min_img(z[i] - cz);
                    double adz = std::fabs(dz);
                    if (adz < Rwall) {
                        double sgn = (dz >= 0.0) ? 1.0 : -1.0;
                        fz[i] += kw * (Rwall - adz) * sgn;
                    }
                } else {
                    double dx = min_img(x[i] - cx);
                    double dy = min_img(y[i] - cy);
                    double dz = min_img(z[i] - cz);
                    double r = std::sqrt(dx*dx + dy*dy + dz*dz);
                    if (r < Rwall) {
                        if (r < 1e-8) { fz[i] += kw * Rwall; }
                        else {
                            double fac = kw * (Rwall - r) / r;
                            fx[i] += fac * dx; fy[i] += fac * dy; fz[i] += fac * dz;
                        }
                    }
                }
            }
        }
        for (int i = 0; i < N; ++i) {
            if (frozen[i]) continue;
            vx[i] += hdt * fx[i]; vy[i] += hdt * fy[i]; vz[i] += hdt * fz[i];
        }
    }

    void step_baoab_track(double dt, double T, double gamma, RNG& rng,
                          std::vector<double>& ux, std::vector<double>& uy, std::vector<double>& uz) {
        double hdt = 0.5 * dt;
        double c1 = std::exp(-gamma * dt);
        double c2 = std::sqrt(T * (1.0 - c1 * c1));
        for (int i = 0; i < N; ++i) {
            if (frozen[i]) continue;
            vx[i] += hdt * fx[i]; vy[i] += hdt * fy[i]; vz[i] += hdt * fz[i];
            double dx1 = hdt * vx[i], dy1 = hdt * vy[i], dz1 = hdt * vz[i];
            vx[i] = c1 * vx[i] + c2 * rng.gauss();
            vy[i] = c1 * vy[i] + c2 * rng.gauss();
            vz[i] = c1 * vz[i] + c2 * rng.gauss();
            double dx = dx1 + hdt * vx[i], dy = dy1 + hdt * vy[i], dz = dz1 + hdt * vz[i];
            x[i] = wrap(x[i] + dx); y[i] = wrap(y[i] + dy); z[i] = wrap(z[i] + dz);
            ux[i] += dx; uy[i] += dy; uz[i] += dz;
        }
        compute_forces();
        for (int i = 0; i < N; ++i) {
            if (frozen[i]) continue;
            vx[i] += hdt * fx[i]; vy[i] += hdt * fy[i]; vz[i] += hdt * fz[i];
        }
    }

    void step_nve(double dt) {
        double hdt = 0.5 * dt;
        for (int i = 0; i < N; ++i) {
            if (frozen[i]) continue;
            vx[i] += hdt * fx[i]; vy[i] += hdt * fy[i]; vz[i] += hdt * fz[i];
            x[i] = wrap(x[i] + dt * vx[i]);
            y[i] = wrap(y[i] + dt * vy[i]);
            z[i] = wrap(z[i] + dt * vz[i]);
        }
        compute_forces();
        for (int i = 0; i < N; ++i) {
            if (frozen[i]) continue;
            vx[i] += hdt * fx[i]; vy[i] += hdt * fy[i]; vz[i] += hdt * fz[i];
        }
    }

    void step_andersen_track(double dt, double T, double nu, RNG& rng,
                             std::vector<double>& ux, std::vector<double>& uy, std::vector<double>& uz) {
        double hdt = 0.5 * dt;
        double sd = std::sqrt(T);
        double pcoll = 1.0 - std::exp(-nu * dt);
        for (int i = 0; i < N; ++i) {
            if (frozen[i]) continue;
            vx[i] += hdt * fx[i]; vy[i] += hdt * fy[i]; vz[i] += hdt * fz[i];
            double dx = dt * vx[i], dy = dt * vy[i], dz = dt * vz[i];
            x[i] = wrap(x[i] + dx); y[i] = wrap(y[i] + dy); z[i] = wrap(z[i] + dz);
            ux[i] += dx; uy[i] += dy; uz[i] += dz;
        }
        compute_forces();
        for (int i = 0; i < N; ++i) {
            if (frozen[i]) continue;
            vx[i] += hdt * fx[i]; vy[i] += hdt * fy[i]; vz[i] += hdt * fz[i];
            if (rng.uni() < pcoll) {
                vx[i] = sd * rng.gauss(); vy[i] = sd * rng.gauss(); vz[i] = sd * rng.gauss();
            }
        }
    }

    double kinetic_energy() const {
        double ke = 0.0;
        for (int i = 0; i < N; ++i)
            if (!frozen[i]) ke += 0.5 * (vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i]);
        return ke;
    }
    double kinetic_temp() const {
        int nm = 0;
        for (auto f : frozen) if (!f) ++nm;
        return nm > 0 ? (2.0 * kinetic_energy()) / (3.0 * nm) : 0.0;
    }
    double mobile_pe_per_particle() {
        auto pei = particle_pe();
        double s = 0.0; int nm = 0;
        for (int i = 0; i < N; ++i) if (!pinned[i]) { s += pei[i]; ++nm; }
        return nm > 0 ? s / nm : 0.0;
    }

    void select_pins(double c, const std::string& pin_mode, RNG& rng) {
        pinned.assign(N, 0);
        int np = static_cast<int>(std::llround(c * N));
        if (np <= 0) return;
        if (np >= N) { std::fill(pinned.begin(), pinned.end(), 1); return; }
        if (pin_mode == "random") {
            std::vector<int> idx(N);
            std::iota(idx.begin(), idx.end(), 0);
            rng.shuffle(idx);
            for (int k = 0; k < np; ++k) pinned[idx[k]] = 1;
        } else if (pin_mode == "template") {
            // Kob & Berthier (2013) SM: equilibrate dense liquid of c*N particles at rho=0.672,
            // rescale coordinates to box L, then pin closest unique particles in C_bulk.
            const double rho_tmpl = 0.672;
            System tmpl;
            tmpl.init_lattice(np, rho_tmpl, rng);
            // For very small np (e.g. N=64, c<=0.20) where L_tmpl < 2*sigma_11 = 2.8,
            // use monodisperse species 0 (sigma_00 = 1.0, always < 0.5*L_tmpl for np >= 6).
            if (tmpl.L < 2.85) {
                std::fill(tmpl.type.begin(), tmpl.type.end(), 0);
            }
            double Ttmpl = 0.0010; // T_rep = 10.0 (equilibrated dense liquid at rho=0.672)
            double Thot_t = 0.01;
            tmpl.assign_velocities(Thot_t, rng);
            tmpl.compute_forces();
            for (int s = 0; s < 2000; ++s) tmpl.step_baoab(0.05, Thot_t, 1.0, rng);
            for (int s = 0; s < 4000; ++s) {
                double frac = static_cast<double>(s + 1) / 4000.0;
                double Tc = Thot_t * std::pow(Ttmpl / Thot_t, frac);
                tmpl.step_baoab(0.05, Tc, 1.0, rng);
            }
            for (int s = 0; s < 14000; ++s) tmpl.step_baoab(0.05, Ttmpl, 0.5, rng);
            double scale = L / tmpl.L;
            std::vector<uint8_t> used(N, 0);
            for (int k = 0; k < np; ++k) {
                double tx = wrap(tmpl.x[k] * scale);
                double ty = wrap(tmpl.y[k] * scale);
                double tz = wrap(tmpl.z[k] * scale);
                int best = -1; double best_d2 = 1e30;
                for (int i = 0; i < N; ++i) {
                    if (used[i]) continue;
                    double dx = min_img(x[i] - tx);
                    double dy = min_img(y[i] - ty);
                    double dz = min_img(z[i] - tz);
                    double d2 = dx*dx + dy*dy + dz*dz;
                    if (d2 < best_d2) { best_d2 = d2; best = i; }
                }
                if (best >= 0) { used[best] = 1; pinned[best] = 1; }
            }
        } else if (pin_mode == "dilute_template") {
            // Legacy (unrescaled) template at density c*rho for comparison with original submission
            System tmpl;
            tmpl.init_lattice(np, static_cast<double>(np) / (L * L * L), rng);
            double Ttmpl = 0.005;
            tmpl.assign_velocities(Ttmpl, rng);
            tmpl.compute_forces();
            for (int s = 0; s < 4000; ++s) tmpl.step_baoab(0.05, Ttmpl, 1.0, rng);
            std::vector<uint8_t> used(N, 0);
            for (int k = 0; k < np; ++k) {
                double tx = tmpl.x[k], ty = tmpl.y[k], tz = tmpl.z[k];
                int best = -1; double best_d2 = 1e30;
                for (int i = 0; i < N; ++i) {
                    if (used[i]) continue;
                    double dx = min_img(x[i] - tx);
                    double dy = min_img(y[i] - ty);
                    double dz = min_img(z[i] - tz);
                    double d2 = dx*dx + dy*dy + dz*dz;
                    if (d2 < best_d2) { best_d2 = d2; best = i; }
                }
                if (best >= 0) { used[best] = 1; pinned[best] = 1; }
            }
        } else {
            std::cerr << "Unknown pin_mode: " << pin_mode << "\n";
            std::exit(1);
        }
    }

    // Nearest-neighbor pin-pin spacing statistics (quantifies uniformity of pinning template)
    void pin_nn_stats(double& nn_mean, double& nn_cv, double& nn_min) const {
        std::vector<int> pidx;
        for (int i = 0; i < N; ++i) if (pinned[i]) pidx.push_back(i);
        int np = static_cast<int>(pidx.size());
        if (np < 2) { nn_mean = nn_cv = nn_min = 0.0; return; }
        std::vector<double> dnn(np, 1e30);
        for (int a = 0; a < np; ++a) {
            int ia = pidx[a];
            double best = 1e30;
            for (int b = 0; b < np; ++b) {
                if (a == b) continue;
                int ib = pidx[b];
                double dx = min_img(x[ia] - x[ib]);
                double dy = min_img(y[ia] - y[ib]);
                double dz = min_img(z[ia] - z[ib]);
                double d2 = dx*dx + dy*dy + dz*dz;
                if (d2 < best) best = d2;
            }
            dnn[a] = std::sqrt(best);
        }
        double s = 0.0, s2 = 0.0;
        nn_min = 1e30;
        for (double d : dnn) { s += d; s2 += d * d; if (d < nn_min) nn_min = d; }
        nn_mean = s / np;
        double var = std::max(0.0, s2 / np - nn_mean * nn_mean);
        nn_cv = nn_mean > 0.0 ? std::sqrt(var) / nn_mean : 0.0;
    }

    // Void/mobile-space percolation check on 3D periodic grid
    void check_percolation(double grid_spacing, double excl_scale,
                           int& perc_axes, double& largest_frac, double& free_frac) const {
        int ng = std::max(8, static_cast<int>(std::llround(L / grid_spacing)));
        double gs = L / ng;
        int total = ng * ng * ng;
        std::vector<uint8_t> occ(total, 0);
        for (int i = 0; i < N; ++i) {
            if (!pinned[i]) continue;
            double r_ex = excl_scale * SIGMA[type[i]][0];
            int rad = static_cast<int>(std::ceil(r_ex / gs)) + 1;
            int cx = static_cast<int>(x[i] / gs) % ng;
            int cy = static_cast<int>(y[i] / gs) % ng;
            int cz = static_cast<int>(z[i] / gs) % ng;
            double re2 = r_ex * r_ex;
            for (int ox = -rad; ox <= rad; ++ox) {
                int ix = (cx + ox + 10 * ng) % ng;
                double dx = min_img((ix + 0.5) * gs - x[i]);
                for (int oy = -rad; oy <= rad; ++oy) {
                    int iy = (cy + oy + 10 * ng) % ng;
                    double dy = min_img((iy + 0.5) * gs - y[i]);
                    for (int oz = -rad; oz <= rad; ++oz) {
                        int iz = (cz + oz + 10 * ng) % ng;
                        double dz = min_img((iz + 0.5) * gs - z[i]);
                        if (dx*dx + dy*dy + dz*dz < re2) occ[(ix * ng + iy) * ng + iz] = 1;
                    }
                }
            }
        }
        int nfree = 0; for (auto o : occ) if (!o) ++nfree;
        free_frac = static_cast<double>(nfree) / total;
        std::vector<int> vis(total, 0), uxv(total, 0), uyv(total, 0), uzv(total, 0);
        std::vector<int> qx, qy, qz;
        int largest = 0, best_wrap = 0;
        const int dirs[6][3] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
        for (int sx = 0; sx < ng; ++sx)
          for (int sy = 0; sy < ng; ++sy)
            for (int sz = 0; sz < ng; ++sz) {
              int s = (sx * ng + sy) * ng + sz;
              if (occ[s] || vis[s]) continue;
              vis[s] = 1; uxv[s] = uyv[s] = uzv[s] = 0;
              qx.clear(); qy.clear(); qz.clear();
              qx.push_back(sx); qy.push_back(sy); qz.push_back(sz);
              int wx_f = 0, wy_f = 0, wz_f = 0;
              size_t head = 0;
              while (head < qx.size()) {
                  int cx = qx[head], cy = qy[head], cz = qz[head];
                  int c = (cx * ng + cy) * ng + cz; ++head;
                  for (int d = 0; d < 6; ++d) {
                      int nx = cx + dirs[d][0], ny = cy + dirs[d][1], nz = cz + dirs[d][2];
                      int wx = uxv[c], wy = uyv[c], wz = uzv[c];
                      if (nx < 0) { nx += ng; --wx; } else if (nx >= ng) { nx -= ng; ++wx; }
                      if (ny < 0) { ny += ng; --wy; } else if (ny >= ng) { ny -= ng; ++wy; }
                      if (nz < 0) { nz += ng; --wz; } else if (nz >= ng) { nz -= ng; ++wz; }
                      int n = (nx * ng + ny) * ng + nz;
                      if (occ[n]) continue;
                      if (!vis[n]) {
                          vis[n] = 1; uxv[n] = wx; uyv[n] = wy; uzv[n] = wz;
                          qx.push_back(nx); qy.push_back(ny); qz.push_back(nz);
                      } else {
                          if (uxv[n] != wx) wx_f = 1;
                          if (uyv[n] != wy) wy_f = 1;
                          if (uzv[n] != wz) wz_f = 1;
                      }
                  }
              }
              if (static_cast<int>(qx.size()) > largest) {
                  largest = static_cast<int>(qx.size());
                  best_wrap = wx_f + wy_f + wz_f;
              }
            }
        perc_axes = best_wrap;
        largest_frac = nfree > 0 ? static_cast<double>(largest) / nfree : 0.0;
    }

    void save(const std::string& path) const {
        std::ofstream out(path);
        out << std::setprecision(17) << N << " " << rho << " " << L << "\n";
        for (int i = 0; i < N; ++i)
            out << type[i] << " " << (int)pinned[i] << " " << x[i] << " " << y[i] << " " << z[i] << "\n";
    }
    void load(const std::string& path) {
        std::ifstream in(path);
        if (!in) { std::cerr << "Failed to load " << path << "\n"; std::exit(1); }
        in >> N >> rho >> L;
        halfL = 0.5 * L; invL = 1.0 / L;
        type.resize(N); pinned.resize(N); frozen.assign(N, 0);
        x.resize(N); y.resize(N); z.resize(N);
        vx.assign(N, 0.0); vy.assign(N, 0.0); vz.assign(N, 0.0);
        fx.assign(N, 0.0); fy.assign(N, 0.0); fz.assign(N, 0.0);
        rx_build.assign(N, 0.0); ry_build.assign(N, 0.0); rz_build.assign(N, 0.0);
        for (int i = 0; i < N; ++i) {
            int p; in >> type[i] >> p >> x[i] >> y[i] >> z[i];
            pinned[i] = static_cast<uint8_t>(p);
        }
        cl.init(L, R_LIST, N);
        nl_valid = false;
    }
};

struct Reference {
    int N = 0;
    double L = 1.0, halfL = 0.5, invL = 1.0;
    std::vector<int> type;
    std::vector<uint8_t> pinned;
    std::vector<double> x, y, z;
    CellList cl;
    int nb = 1;
    double bsize = 0.55;
    std::vector<uint8_t> kb_occ, kb_has_pin;

    void init_from(const System& s, double kb_box = 0.55) {
        N = s.N; L = s.L; halfL = s.halfL; invL = s.invL;
        type = s.type; pinned = s.pinned; x = s.x; y = s.y; z = s.z;
        cl.init(L, 0.6, N);
        cl.build(x, y, z);
        nb = std::max(4, static_cast<int>(std::llround(L / kb_box)));
        bsize = L / nb;
        kb_occ.assign(nb * nb * nb, 0);
        kb_has_pin.assign(nb * nb * nb, 0);
        for (int i = 0; i < N; ++i) {
            int ix = std::min(nb - 1, std::max(0, static_cast<int>(x[i] / bsize)));
            int iy = std::min(nb - 1, std::max(0, static_cast<int>(y[i] / bsize)));
            int iz = std::min(nb - 1, std::max(0, static_cast<int>(z[i] / bsize)));
            int c = (ix * nb + iy) * nb + iz;
            if (pinned[i]) kb_has_pin[c] = 1;
            else kb_occ[c] = 1;
        }
    }

    void particle_overlap(int i, int ti, double xi, double yi, double zi, double a,
                          int& qc_same, int& qc_blind, int& q_self) const {
        double a2 = a * a;
        double dx0 = xi - x[i]; if (dx0 > halfL) dx0 -= L; else if (dx0 < -halfL) dx0 += L;
        double dy0 = yi - y[i]; if (dy0 > halfL) dy0 -= L; else if (dy0 < -halfL) dy0 += L;
        double dz0 = zi - z[i]; if (dz0 > halfL) dz0 -= L; else if (dz0 < -halfL) dz0 += L;
        q_self = (dx0*dx0 + dy0*dy0 + dz0*dz0 <= a2) ? 1 : 0;
        qc_same = 0; qc_blind = 0;
        int nc = cl.nc;
        int ix = std::min(nc - 1, std::max(0, static_cast<int>(xi * cl.inv_cs)));
        int iy = std::min(nc - 1, std::max(0, static_cast<int>(yi * cl.inv_cs)));
        int iz = std::min(nc - 1, std::max(0, static_cast<int>(zi * cl.inv_cs)));
        for (int ox = -1; ox <= 1; ++ox) {
            int jx = (ix + ox + nc) % nc;
            for (int oy = -1; oy <= 1; ++oy) {
                int jy = (iy + oy + nc) % nc;
                for (int oz = -1; oz <= 1; ++oz) {
                    int jz = (iz + oz + nc) % nc;
                    int cj = cl.idx(jx, jy, jz);
                    for (int j = cl.head[cj]; j != -1; j = cl.next[j]) {
                        if (pinned[j]) continue;
                        double dx = xi - x[j]; if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
                        double dy = yi - y[j]; if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
                        double dz = zi - z[j]; if (dz > halfL) dz -= L; else if (dz < -halfL) dz += L;
                        if (dx*dx + dy*dy + dz*dz <= a2) {
                            qc_blind = 1;
                            if (type[j] == ti) { qc_same = 1; return; }
                        }
                    }
                }
            }
        }
    }

    double kb_overlap_occ(const std::vector<uint8_t>& occ_a, const std::vector<uint8_t>& occ_b) const {
        int num = 0, den = 0;
        for (int c = 0; c < nb * nb * nb; ++c) {
            if (kb_has_pin[c]) continue;
            if (occ_a[c]) { ++den; if (occ_b[c]) ++num; }
        }
        return den > 0 ? static_cast<double>(num) / den : 0.0;
    }

    std::vector<uint8_t> kb_box_occ(const System& s) const {
        std::vector<uint8_t> occ(nb * nb * nb, 0);
        for (int i = 0; i < s.N; ++i) {
            if (s.pinned[i]) continue;
            int ix = std::min(nb - 1, std::max(0, static_cast<int>(s.x[i] / bsize)));
            int iy = std::min(nb - 1, std::max(0, static_cast<int>(s.y[i] / bsize)));
            int iz = std::min(nb - 1, std::max(0, static_cast<int>(s.z[i] / bsize)));
            occ[(ix * nb + iy) * nb + iz] = 1;
        }
        return occ;
    }

    // Normalized Kob-Berthier overlap: (# of unpinned boxes occupied in both) / (# occupied in ref)
    // Gives q_KB = 1 at t=0 and q_KB ~ 0.11 for independent configurations (matching Kob & Berthier 2013).
    double kb_overlap(const System& s) const {
        auto occ = kb_box_occ(s);
        int num = 0, den = 0;
        for (int c = 0; c < nb * nb * nb; ++c) {
            if (kb_has_pin[c] || !kb_occ[c]) continue;
            ++den;
            if (occ[c]) ++num;
        }
        return den > 0 ? static_cast<double>(num) / den : 0.0;
    }

    void kb_profile(const System& s, const std::string& geom, double cx, double cy, double cz,
                    double dr, int nbins, std::vector<double>& qkb_bin, std::vector<int>& nref_bin) const {
        std::vector<uint8_t> occ(nb * nb * nb, 0);
        for (int i = 0; i < s.N; ++i) {
            if (s.pinned[i]) continue;
            int ix = std::min(nb - 1, std::max(0, static_cast<int>(s.x[i] / bsize)));
            int iy = std::min(nb - 1, std::max(0, static_cast<int>(s.y[i] / bsize)));
            int iz = std::min(nb - 1, std::max(0, static_cast<int>(s.z[i] / bsize)));
            occ[(ix * nb + iy) * nb + iz] = 1;
        }
        qkb_bin.assign(nbins, 0.0);
        nref_bin.assign(nbins, 0);
        for (int ix = 0; ix < nb; ++ix) {
            double bx = (ix + 0.5) * bsize - cx; if (bx > halfL) bx -= L; else if (bx < -halfL) bx += L;
            for (int iy = 0; iy < nb; ++iy) {
                double by = (iy + 0.5) * bsize - cy; if (by > halfL) by -= L; else if (by < -halfL) by += L;
                for (int iz = 0; iz < nb; ++iz) {
                    int c = (ix * nb + iy) * nb + iz;
                    if (kb_has_pin[c] || !kb_occ[c]) continue;
                    double bz = (iz + 0.5) * bsize - cz; if (bz > halfL) bz -= L; else if (bz < -halfL) bz += L;
                    double d = (geom == "slab") ? std::fabs(bz) : std::sqrt(bx*bx + by*by + bz*bz);
                    int b = static_cast<int>(d / dr);
                    if (b >= 0 && b < nbins) {
                        nref_bin[b]++;
                        if (occ[c]) qkb_bin[b] += 1.0;
                    }
                }
            }
        }
        for (int b = 0; b < nbins; ++b)
            if (nref_bin[b] > 0) qkb_bin[b] /= nref_bin[b];
    }
};

// Largest connected cluster of high-overlap mobile particles (cutoff r_cl = 1.65)
static void high_q_clusters(const System& sys, const Reference& ref, double a_ov,
                            double r_cl, int& n_hq, int& max_cl, int& n_cl_ge5) {
    std::vector<int> hq;
    for (int i = 0; i < sys.N; ++i) {
        if (sys.pinned[i]) continue;
        int q1, q2, qs;
        ref.particle_overlap(i, sys.type[i], sys.x[i], sys.y[i], sys.z[i], a_ov, q1, q2, qs);
        if (q1) hq.push_back(i);
    }
    n_hq = static_cast<int>(hq.size());
    max_cl = 0; n_cl_ge5 = 0;
    if (n_hq == 0) return;
    std::vector<uint8_t> vis(n_hq, 0);
    double r2c = r_cl * r_cl;
    std::vector<int> st;
    for (int a = 0; a < n_hq; ++a) {
        if (vis[a]) continue;
        vis[a] = 1; st.clear(); st.push_back(a);
        int sz = 0;
        while (!st.empty()) {
            int u = st.back(); st.pop_back(); ++sz;
            int iu = hq[u];
            for (int v = 0; v < n_hq; ++v) {
                if (vis[v]) continue;
                int iv = hq[v];
                double dx = sys.min_img(sys.x[iu] - sys.x[iv]);
                double dy = sys.min_img(sys.y[iu] - sys.y[iv]);
                double dz = sys.min_img(sys.z[iu] - sys.z[iv]);
                if (dx*dx + dy*dy + dz*dz <= r2c) { vis[v] = 1; st.push_back(v); }
            }
        }
        if (sz > max_cl) max_cl = sz;
        if (sz >= 5) ++n_cl_ge5;
    }
}

static std::map<std::string, std::string> parse_args(int argc, char** argv) {
    std::map<std::string, std::string> kv;
    for (int i = 2; i < argc; ++i) {
        std::string s(argv[i]);
        auto p = s.find('=');
        if (p != std::string::npos) kv[s.substr(0, p)] = s.substr(p + 1);
    }
    return kv;
}
static double getd(const std::map<std::string, std::string>& kv, const std::string& k, double d) {
    auto it = kv.find(k); return it == kv.end() ? d : std::stod(it->second);
}
static int geti(const std::map<std::string, std::string>& kv, const std::string& k, int d) {
    auto it = kv.find(k); return it == kv.end() ? d : std::stoi(it->second);
}
static std::string gets(const std::map<std::string, std::string>& kv, const std::string& k, const std::string& d) {
    auto it = kv.find(k); return it == kv.end() ? d : it->second;
}

static void equilibrate_bulk(System& sys, double T, double t_eq, double dt, double gamma, RNG& rng) {
    double Thot = std::max(T * 20.0, 0.01);
    sys.assign_velocities(Thot, rng);
    sys.compute_forces();
    int nhot = static_cast<int>(std::llround(200.0 / dt));
    for (int s = 0; s < nhot; ++s) sys.step_baoab(dt, Thot, std::max(gamma, 0.5), rng);
    int ncool = static_cast<int>(std::llround(500.0 / dt));
    for (int s = 0; s < ncool; ++s) {
        double frac = static_cast<double>(s + 1) / std::max(1, ncool);
        double Tc = Thot * std::pow(T / Thot, frac);
        sys.step_baoab(dt, Tc, std::max(gamma, 0.5), rng);
    }
    int neq = static_cast<int>(std::llround(t_eq / dt));
    for (int s = 0; s < neq; ++s) sys.step_baoab(dt, T, gamma, rng);
}

static void randomize_exterior(System& sys, double T, double Thot, double t_hot,
                               double t_cool, double t_eq, double dt, double gamma, RNG& rng,
                               bool use_wall = false, const std::string& geom = "sphere",
                               double cx = 0, double cy = 0, double cz = 0, double Rwall = 0) {
    double ghot = std::max(gamma, 0.5);
    sys.invalidate_nl();
    sys.assign_velocities(Thot, rng);
    sys.compute_forces();
    int nhot = static_cast<int>(std::llround(t_hot / dt));
    for (int s = 0; s < nhot; ++s) sys.step_baoab(dt, Thot, ghot, rng, use_wall, geom, cx, cy, cz, Rwall);
    int ncool = static_cast<int>(std::llround(t_cool / dt));
    for (int s = 0; s < ncool; ++s) {
        double frac = static_cast<double>(s + 1) / std::max(1, ncool);
        double Tc = Thot * std::pow(T / Thot, frac);
        sys.step_baoab(dt, Tc, ghot, rng, use_wall, geom, cx, cy, cz, Rwall);
    }
    int neq = static_cast<int>(std::llround(t_eq / dt));
    for (int s = 0; s < neq; ++s) sys.step_baoab(dt, T, gamma, rng, use_wall, geom, cx, cy, cz, Rwall);
}

static double calc_fs(const System& sys, const std::vector<double>& ux,
                      const std::vector<double>& uy, const std::vector<double>& uz, double q) {
    double cx = 0.0, cy = 0.0, cz = 0.0;
    int nm = 0, np = 0;
    for (int i = 0; i < sys.N; ++i) {
        if (sys.pinned[i]) { ++np; continue; }
        cx += ux[i]; cy += uy[i]; cz += uz[i]; ++nm;
    }
    if (np == 0 && nm > 0) { cx /= nm; cy /= nm; cz /= nm; }
    else { cx = cy = cz = 0.0; }
    double s = 0.0;
    for (int i = 0; i < sys.N; ++i) {
        if (sys.pinned[i]) continue;
        s += (std::cos(q * (ux[i] - cx)) + std::cos(q * (uy[i] - cy)) + std::cos(q * (uz[i] - cz))) / 3.0;
    }
    return nm > 0 ? s / nm : 0.0;
}
static double calc_msd(const System& sys, const std::vector<double>& ux,
                       const std::vector<double>& uy, const std::vector<double>& uz) {
    double cx = 0.0, cy = 0.0, cz = 0.0;
    int nm = 0, np = 0;
    for (int i = 0; i < sys.N; ++i) {
        if (sys.pinned[i]) { ++np; continue; }
        cx += ux[i]; cy += uy[i]; cz += uz[i]; ++nm;
    }
    if (np == 0 && nm > 0) { cx /= nm; cy /= nm; cz /= nm; }
    else { cx = cy = cz = 0.0; }
    double s = 0.0;
    for (int i = 0; i < sys.N; ++i) {
        if (sys.pinned[i]) continue;
        double dx = ux[i] - cx, dy = uy[i] - cy, dz = uz[i] - cz;
        s += dx*dx + dy*dy + dz*dz;
    }
    return nm > 0 ? s / nm : 0.0;
}
static void calc_global_q(const System& sys, const Reference& ref, double a,
                          double& qc1, double& qc2, double& qs, double& qkb) {
    double s1 = 0, s2 = 0, s3 = 0; int nm = 0;
    for (int i = 0; i < sys.N; ++i) {
        if (sys.pinned[i]) continue;
        int q1, q2, q3;
        ref.particle_overlap(i, sys.type[i], sys.x[i], sys.y[i], sys.z[i], a, q1, q2, q3);
        s1 += q1; s2 += q2; s3 += q3; ++nm;
    }
    qc1 = nm > 0 ? s1 / nm : 0.0;
    qc2 = nm > 0 ? s2 / nm : 0.0;
    qs  = nm > 0 ? s3 / nm : 0.0;
    qkb = ref.kb_overlap(sys);
}

int main(int argc, char** argv) {
    if (argc < 2) { std::cerr << "Usage: sim_harmonic <bench|bulk|seed|spont|pt> [key=val ...]\n"; return 1; }
    std::string mode(argv[1]);
    auto kv = parse_args(argc, argv);

    int N = geti(kv, "N", 2000);
    double rho = getd(kv, "rho", RHO_DEFAULT);
    double T_rep = getd(kv, "T", 6.0);
    double T = T_rep * 1e-4;
    double c = getd(kv, "c", 0.20);
    double dt = getd(kv, "dt", 0.05);
    double gamma = getd(kv, "gamma", 0.2);
    double t_eq0 = getd(kv, "t_eq0", 5000.0);
    double t_run = getd(kv, "t_run", 20000.0);
    double a_ov = getd(kv, "a", 0.30);
    double kb_box = getd(kv, "kb_box", 0.55);
    uint64_t seed = static_cast<uint64_t>(std::stoull(gets(kv, "seed", "1")));
    std::string pin_mode = gets(kv, "pin_mode", "template");
    std::string save_c0 = gets(kv, "save_c0", "");
    std::string load_c0 = gets(kv, "load_c0", "");
    std::string out_path = gets(kv, "out", "");
    std::string thermo = gets(kv, "thermo", "baoab");
    RNG rng(seed);

    if (mode == "bench") {
        System sys;
        sys.init_lattice(N, rho, rng);
        equilibrate_bulk(sys, T, 200.0, dt, gamma, rng);
        int nsteps = geti(kv, "steps", 50000);
        int nve = geti(kv, "nve", 0);
        double e0 = sys.pe + sys.kinetic_energy();
        auto t0 = std::chrono::steady_clock::now();
        if (nve) {
            for (int s = 0; s < nsteps; ++s) sys.step_nve(dt);
        } else {
            for (int s = 0; s < nsteps; ++s) sys.step_baoab(dt, T, gamma, rng);
        }
        auto t1 = std::chrono::steady_clock::now();
        double sec = std::chrono::duration<double>(t1 - t0).count();
        double e1 = sys.pe + sys.kinetic_energy();
        std::cout << "N=" << N << " L=" << sys.L << " dt=" << dt << " nve=" << nve
                  << " steps=" << nsteps << " sec=" << sec << " steps/s=" << nsteps / sec
                  << " nl_rebuilds=" << sys.nl_rebuilds
                  << " T_kin=" << sys.kinetic_temp() * 1e4
                  << " pe/N=" << sys.pe / N
                  << " dE/E=" << (e1 - e0) / (std::fabs(e0) + 1e-30) << "\n";
        return 0;
    }

    System sys;
    int repin = geti(kv, "repin", 0);
    uint64_t pin_seed = static_cast<uint64_t>(std::stoull(gets(kv, "pin_seed", std::to_string(seed))));
    if (!load_c0.empty()) {
        sys.load(load_c0); N = sys.N;
        if (repin) {
            RNG prng(pin_seed);
            sys.select_pins(c, pin_mode, prng);
            if (!save_c0.empty()) sys.save(save_c0);
        }
    } else {
        sys.init_lattice(N, rho, rng);
        equilibrate_bulk(sys, T, t_eq0, dt, gamma, rng);
        RNG prng(pin_seed);
        sys.select_pins(c, pin_mode, prng);
        if (!save_c0.empty()) sys.save(save_c0);
    }

    double Thot = getd(kv, "Thot", 0.02); // 200 * 1e-4: well above T_on=10, well below V(0)=0.5
    double t_hot = getd(kv, "t_hot", 500.0);
    double t_cool = getd(kv, "t_cool", 1000.0);
    double t_liq_eq = getd(kv, "t_liq_eq", 500.0);
    int n_out = geti(kv, "n_out", 30);

    if (mode == "pt") {
        // Parallel tempering (replica-exchange MD) to determine equilibrium P(q), <q>, chi, skewness
        // directly for our simulator and pinning protocol (following Kob & Berthier 2013).
        int n_rep = geti(kv, "n_rep", 16);
        double Tmax_rep = getd(kv, "Tmax", 22.0);
        double Tmax = Tmax_rep * 1e-4;
        int swap_every = geti(kv, "swap_every", 1000);
        int sample_every = geti(kv, "sample_every", 2000);
        double burn_frac = getd(kv, "burn_frac", 0.25);

        Reference ref; ref.init_from(sys, kb_box);
        double nn_mean = 0, nn_cv = 0, nn_min = 0;
        sys.pin_nn_stats(nn_mean, nn_cv, nn_min);
        int n_mob = 0; for (auto p : sys.pinned) if (!p) ++n_mob;

        std::vector<double> temps(n_rep);
        for (int m = 0; m < n_rep; ++m)
            temps[m] = T * std::pow(Tmax / T, static_cast<double>(m) / std::max(1, n_rep - 1));

        std::vector<System> reps(n_rep, sys);
        std::vector<int> rep_state(n_rep, 0); // 0=none, 1=visited bottom, 2=visited top
        std::vector<int> rep_id(n_rep); std::iota(rep_id.begin(), rep_id.end(), 0);
        std::vector<int> round_trips(n_rep, 0);
        std::vector<std::vector<double>> ux(n_rep, std::vector<double>(N, 0.0)),
                                         uy(n_rep, std::vector<double>(N, 0.0)),
                                         uz(n_rep, std::vector<double>(N, 0.0));

        // Initialize replicas: "hot" (all from randomized low-overlap) or "mixed" (half C0, half low-overlap)
        std::string pt_init = gets(kv, "pt_init", "mixed");
        for (int m = 0; m < n_rep; ++m) {
            reps[m].frozen = reps[m].pinned;
            if (pt_init == "hot" || (pt_init == "mixed" && m % 2 == 1)) {
                randomize_exterior(reps[m], temps[m], Thot, 100.0, 200.0, 100.0, dt, std::max(gamma, 0.5), rng);
            }
            reps[m].assign_velocities(temps[m], rng);
            reps[m].invalidate_nl();
            reps[m].compute_forces();
        }
        rep_state[0] = 1;
        rep_state[n_rep - 1] = 2;

        int total_steps = static_cast<int>(std::llround(t_run / dt));
        int burn_steps = static_cast<int>(std::llround(burn_frac * total_steps));
        std::vector<int> att(n_rep - 1, 0), acc(n_rep - 1, 0);
        std::vector<double> qkb_samples, qcoll_samples;
        std::vector<std::vector<uint8_t>> occ_samples;
        int swap_parity = 0;

        for (int step = 1; step <= total_steps; ++step) {
            for (int m = 0; m < n_rep; ++m) {
                reps[m].step_baoab_track(dt, temps[m], gamma, rng, ux[m], uy[m], uz[m]);
            }
            if (step % swap_every == 0) {
                for (int m = swap_parity; m + 1 < n_rep; m += 2) {
                    att[m]++;
                    double dbeta = (1.0 / temps[m]) - (1.0 / temps[m + 1]);
                    double dU = reps[m].pe - reps[m + 1].pe;
                    double arg = dbeta * dU;
                    if (arg >= 0.0 || rng.uni() < std::exp(arg)) {
                        acc[m]++;
                        std::swap(reps[m], reps[m + 1]);
                        std::swap(ux[m], ux[m + 1]);
                        std::swap(uy[m], uy[m + 1]);
                        std::swap(uz[m], uz[m + 1]);
                        std::swap(rep_id[m], rep_id[m + 1]);
                        // Rescale velocities to match new temperatures
                        double s_lo = std::sqrt(temps[m] / temps[m + 1]);
                        double s_hi = 1.0 / s_lo;
                        for (int i = 0; i < N; ++i) {
                            if (!reps[m].frozen[i]) { reps[m].vx[i] *= s_lo; reps[m].vy[i] *= s_lo; reps[m].vz[i] *= s_lo; }
                            if (!reps[m + 1].frozen[i]) { reps[m + 1].vx[i] *= s_hi; reps[m + 1].vy[i] *= s_hi; reps[m + 1].vz[i] *= s_hi; }
                        }
                    }
                }
                swap_parity ^= 1;
                int id0 = rep_id[0], idH = rep_id[n_rep - 1];
                if (rep_state[id0] == 2) { round_trips[id0]++; rep_state[id0] = 1; }
                else if (rep_state[id0] == 0) rep_state[id0] = 1;
                if (rep_state[idH] == 1) rep_state[idH] = 2;
                else if (rep_state[idH] == 0) rep_state[idH] = 2;
            }
            if (step > burn_steps && step % sample_every == 0) {
                double qc1, qc2, qs, qkb;
                calc_global_q(reps[0], ref, a_ov, qc1, qc2, qs, qkb);
                qkb_samples.push_back(qkb);
                qcoll_samples.push_back(qc1);
                occ_samples.push_back(ref.kb_box_occ(reps[0]));
            }
        }

        auto calc_moments = [&](const std::vector<double>& v, double& mean, double& chi, double& skew) {
            if (v.empty()) { mean = chi = skew = 0.0; return; }
            double s = 0.0; for (double x : v) s += x; mean = s / v.size();
            double m2 = 0.0, m3 = 0.0;
            for (double x : v) { double d = x - mean; m2 += d*d; m3 += d*d*d; }
            m2 /= v.size(); m3 /= v.size();
            chi = n_mob * m2;
            skew = (m2 > 1e-18) ? m3 / std::pow(m2, 1.5) : 0.0;
        };
        double mq_kb, chi_kb, skew_kb, mq_c, chi_c, skew_c;
        calc_moments(qkb_samples, mq_kb, chi_kb, skew_kb);
        calc_moments(qcoll_samples, mq_c, chi_c, skew_c);

        // Mutual overlap between well-separated samples across the full post-burn-in run
        std::vector<double> qmut;
        size_t n_occ = occ_samples.size();
        size_t stride_occ = std::max<size_t>(1, n_occ / 300);
        std::vector<size_t> idx_occ;
        for (size_t i = 0; i < n_occ; i += stride_occ) idx_occ.push_back(i);
        for (size_t a = 0; a < idx_occ.size(); ++a)
            for (size_t b = a + 5; b < idx_occ.size(); ++b)
                qmut.push_back(ref.kb_overlap_occ(occ_samples[idx_occ[a]], occ_samples[idx_occ[b]]));
        double mq_mut, chi_mut, skew_mut;
        calc_moments(qmut, mq_mut, chi_mut, skew_mut);

        int tot_rt = std::accumulate(round_trips.begin(), round_trips.end(), 0);
        double min_acc = 1.0, mean_acc = 0.0;
        for (int m = 0; m < n_rep - 1; ++m) {
            double r = att[m] > 0 ? static_cast<double>(acc[m]) / att[m] : 0.0;
            if (r < min_acc) min_acc = r;
            mean_acc += r;
        }
        mean_acc /= std::max(1, n_rep - 1);
        double mean_msd = 0.0;
        for (int m = 0; m < n_rep; ++m) mean_msd += calc_msd(reps[m], ux[m], uy[m], uz[m]);
        mean_msd /= n_rep;

        std::ofstream fout; std::ostream* os = &std::cout;
        if (!out_path.empty()) { fout.open(out_path); os = &fout; }
        *os << "# mode=pt N=" << N << " L=" << sys.L << " T_rep=" << T_rep << " c=" << c
            << " pin_mode=" << pin_mode << " n_rep=" << n_rep << " Tmax=" << Tmax_rep
            << " t_run=" << t_run << " n_samples=" << qkb_samples.size()
            << " pin_nn_mean=" << nn_mean << " pin_nn_cv=" << nn_cv << " pin_nn_min=" << nn_min
            << " min_acc=" << min_acc << " mean_acc=" << mean_acc
            << " total_rt=" << tot_rt << " mean_msd=" << mean_msd << "\n";
        *os << "SUMMARY q_kb=" << mq_kb << " chi_kb=" << chi_kb << " skew_kb=" << skew_kb
            << " q_mut=" << mq_mut << " chi_mut=" << chi_mut << " skew_mut=" << skew_mut
            << " q_coll=" << mq_c << " chi_coll=" << chi_c << " skew_coll=" << skew_c << "\n";
        // Histogram of q_kb in 25 bins [0, 1]
        const int nbins_q = 25;
        std::vector<int> h_ref(nbins_q, 0), h_mut(nbins_q, 0);
        for (double q : qkb_samples) {
            int b = std::min(nbins_q - 1, std::max(0, static_cast<int>(q * nbins_q)));
            h_ref[b]++;
        }
        for (double q : qmut) {
            int b = std::min(nbins_q - 1, std::max(0, static_cast<int>(q * nbins_q)));
            h_mut[b]++;
        }
        for (int b = 0; b < nbins_q; ++b) {
            double qmid = (b + 0.5) / nbins_q;
            double pr = qkb_samples.empty() ? 0.0 : (h_ref[b] * nbins_q) / static_cast<double>(qkb_samples.size());
            double pm = qmut.empty() ? 0.0 : (h_mut[b] * nbins_q) / static_cast<double>(qmut.size());
            *os << "PQ " << std::fixed << std::setprecision(4) << qmid << " " << pr << " " << pm << "\n";
        }
        return 0;
    }

    if (mode == "bulk") {
        int perc_axes = 0; double lfrac = 0, ffrac = 0;
        sys.check_percolation(0.25, 0.70, perc_axes, lfrac, ffrac);
        double nn_mean = 0, nn_cv = 0, nn_min = 0;
        sys.pin_nn_stats(nn_mean, nn_cv, nn_min);
        Reference ref; ref.init_from(sys, kb_box);
        std::string phase = gets(kv, "phase", "both");

        std::ofstream fout; std::ostream* os = &std::cout;
        if (!out_path.empty()) { fout.open(out_path); os = &fout; }
        *os << "# mode=bulk N=" << N << " L=" << sys.L << " T_rep=" << T_rep << " c=" << c
            << " pin_mode=" << pin_mode << " pin_nn_mean=" << nn_mean << " pin_nn_cv=" << nn_cv
            << " pin_nn_min=" << nn_min << " dt=" << dt << " gamma=" << gamma
            << " thermo=" << thermo << " perc_axes=" << perc_axes
            << " largest_frac=" << lfrac << " free_frac=" << ffrac << " a=" << a_ov << "\n";
        *os << "# phase t msd fs_55 q_coll_same q_coll_blind q_self q_kb pe_mob T_kin\n";

        auto run_traj = [&](const std::string& label, System sr) {
            sr.frozen = sr.pinned; sr.invalidate_nl();
            sr.assign_velocities(T, rng); sr.compute_forces();
            std::vector<double> ux(N, 0.0), uy(N, 0.0), uz(N, 0.0);
            int total_steps = static_cast<int>(std::llround(t_run / dt));
            std::vector<int> outs = {0};
            for (int k = 0; k <= n_out; ++k) {
                double tf = t_run * std::pow(10.0, -3.5 + 3.5 * k / std::max(1, n_out));
                int st = std::min(total_steps, std::max(1, static_cast<int>(std::llround(tf / dt))));
                if (st != outs.back()) outs.push_back(st);
            }
            if (outs.back() != total_steps) outs.push_back(total_steps);
            size_t ni = 0;
            for (int step = 0; step <= total_steps; ++step) {
                if (ni < outs.size() && step == outs[ni]) {
                    double qc1, qc2, qs, qkb;
                    calc_global_q(sr, ref, a_ov, qc1, qc2, qs, qkb);
                    *os << label << " " << std::fixed << std::setprecision(2) << step * dt
                        << " " << std::scientific << std::setprecision(5) << calc_msd(sr, ux, uy, uz)
                        << " " << std::fixed << std::setprecision(5) << calc_fs(sr, ux, uy, uz, 5.5)
                        << " " << qc1 << " " << qc2 << " " << qs << " " << qkb
                        << " " << std::scientific << std::setprecision(6) << sr.mobile_pe_per_particle()
                        << " " << std::fixed << std::setprecision(4) << sr.kinetic_temp() * 1e4 << "\n";
                    os->flush(); ++ni;
                }
                if (step == total_steps) break;
                if (thermo == "andersen") sr.step_andersen_track(dt, T, gamma, rng, ux, uy, uz);
                else sr.step_baoab_track(dt, T, gamma, rng, ux, uy, uz);
            }
        };
        if (phase == "eq" || phase == "both") run_traj("eq", sys);
        if (phase == "liq" || phase == "both") {
            System sl = sys; sl.frozen = sl.pinned;
            randomize_exterior(sl, T, Thot, t_hot, t_cool, t_liq_eq, dt, gamma, rng);
            run_traj("liq", sl);
        }
        return 0;
    }

    if (mode == "spont") {
        int perc_axes = 0; double lfrac = 0, ffrac = 0;
        sys.check_percolation(0.25, 0.70, perc_axes, lfrac, ffrac);
        double nn_mean = 0, nn_cv = 0, nn_min = 0;
        sys.pin_nn_stats(nn_mean, nn_cv, nn_min);
        Reference ref; ref.init_from(sys, kb_box);
        double pe_eq = sys.mobile_pe_per_particle();
        sys.frozen = sys.pinned;
        randomize_exterior(sys, T, Thot, t_hot, t_cool, t_liq_eq, dt, gamma, rng);
        sys.assign_velocities(T, rng); sys.invalidate_nl(); sys.compute_forces();
        std::vector<double> ux(N, 0.0), uy(N, 0.0), uz(N, 0.0);

        std::ofstream fout; std::ostream* os = &std::cout;
        if (!out_path.empty()) { fout.open(out_path); os = &fout; }
        *os << "# mode=spont N=" << N << " L=" << sys.L << " T_rep=" << T_rep << " c=" << c
            << " pin_mode=" << pin_mode << " dt=" << dt << " gamma=" << gamma
            << " pe_eq=" << pe_eq << " perc_axes=" << perc_axes
            << " largest_frac=" << lfrac << " free_frac=" << ffrac << "\n";
        *os << "# t msd q_coll_same q_coll_blind q_self q_kb pe_mob n_hq max_cl n_cl_ge5 T_kin\n";
        int total_steps = static_cast<int>(std::llround(t_run / dt));
        int stride = std::max(1, total_steps / std::max(1, n_out));
        for (int step = 0; step <= total_steps; ++step) {
            if (step % stride == 0 || step == total_steps) {
                double qc1, qc2, qs, qkb;
                calc_global_q(sys, ref, a_ov, qc1, qc2, qs, qkb);
                int nhq = 0, mcl = 0, ncl5 = 0;
                high_q_clusters(sys, ref, a_ov, 1.65, nhq, mcl, ncl5);
                *os << std::fixed << std::setprecision(2) << step * dt
                    << " " << std::scientific << std::setprecision(4) << calc_msd(sys, ux, uy, uz)
                    << " " << std::fixed << std::setprecision(5) << qc1 << " " << qc2 << " " << qs << " " << qkb
                    << " " << std::scientific << std::setprecision(5) << sys.mobile_pe_per_particle()
                    << " " << nhq << " " << mcl << " " << ncl5
                    << " " << std::fixed << std::setprecision(3) << sys.kinetic_temp() * 1e4 << "\n";
                os->flush();
            }
            if (step == total_steps) break;
            sys.step_baoab_track(dt, T, gamma, rng, ux, uy, uz);
        }
        return 0;
    }

    if (mode == "seed") {
        std::string geom = gets(kv, "geom", "sphere");
        double Rs = getd(kv, "Rs", 3.5);
        double dr = getd(kv, "dr", 0.5);
        std::string out_spacing = gets(kv, "out_spacing", "lin");
        double cx = getd(kv, "cx", 0.5 * sys.L);
        double cy = getd(kv, "cy", 0.5 * sys.L);
        double cz = getd(kv, "cz", 0.5 * sys.L);
        std::string mismatch = gets(kv, "mismatch", ""); // "", "swap_types", "rand_seed"

        int perc_axes = 0; double lfrac = 0, ffrac = 0;
        sys.check_percolation(0.25, 0.70, perc_axes, lfrac, ffrac);
        double nn_mean = 0, nn_cv = 0, nn_min = 0;
        sys.pin_nn_stats(nn_mean, nn_cv, nn_min);
        Reference ref; ref.init_from(sys, kb_box);
        double pe_eq = sys.mobile_pe_per_particle();

        std::vector<uint8_t> in_seed(N, 0);
        int n_seed = 0, n_pin = 0;
        for (int i = 0; i < N; ++i) {
            if (sys.pinned[i]) { ++n_pin; continue; }
            double dx = sys.min_img(sys.x[i] - cx);
            double dy = sys.min_img(sys.y[i] - cy);
            double dz = sys.min_img(sys.z[i] - cz);
            double d = (geom == "slab") ? std::fabs(dz) : std::sqrt(dx*dx + dy*dy + dz*dz);
            if (d < Rs) { in_seed[i] = 1; ++n_seed; }
        }

        if (mismatch == "swap_types") {
            // Wrong-seed control: swap A<->B types strictly inside seed (preserves positions & global composition)
            std::vector<int> s0, s1;
            for (int i = 0; i < N; ++i)
                if (in_seed[i]) (sys.type[i] == 0 ? s0 : s1).push_back(i);
            int k = std::min(s0.size(), s1.size());
            rng.shuffle(s0); rng.shuffle(s1);
            for (int m = 0; m < k; ++m) std::swap(sys.type[s0[m]], sys.type[s1[m]]);
            // Relax swapped seed briefly in place before randomizing exterior
            for (int i = 0; i < N; ++i) sys.frozen[i] = in_seed[i] ? 0 : 1;
            sys.invalidate_nl(); sys.assign_velocities(T, rng); sys.compute_forces();
            for (int s = 0; s < 4000; ++s) sys.step_baoab(dt, T, std::max(gamma, 0.5), rng);
        }

        for (int i = 0; i < N; ++i) sys.frozen[i] = (sys.pinned[i] || in_seed[i]) ? 1 : 0;
        if (mismatch == "rand_seed") {
            // Control: randomize seed too (should start flat at q_rand)
            for (int i = 0; i < N; ++i) sys.frozen[i] = sys.pinned[i];
        }
        bool use_wall = (mismatch != "rand_seed" && Rs > 0.0);
        // Set barrier slightly inside Rs (at Rs) so exterior particles stay outside seed
        randomize_exterior(sys, T, Thot, t_hot, t_cool, t_liq_eq, dt, gamma, rng,
                           use_wall, geom, cx, cy, cz, Rs);

        // Count any intruder exterior particles inside seed region (should be 0 when use_wall=true)
        int n_intruder = 0;
        for (int i = 0; i < N; ++i) {
            if (sys.pinned[i] || in_seed[i]) continue;
            double dx = sys.min_img(sys.x[i] - cx);
            double dy = sys.min_img(sys.y[i] - cy);
            double dz = sys.min_img(sys.z[i] - cz);
            double d = (geom == "slab") ? std::fabs(dz) : std::sqrt(dx*dx + dy*dy + dz*dz);
            if (d < Rs) ++n_intruder;
        }
        // Release all mobile particles; keep ONLY pins frozen forever
        sys.frozen = sys.pinned;
        sys.invalidate_nl();
        sys.assign_velocities(T, rng);
        sys.compute_forces();

        // Check t=0 seed vs ext energy after releasing seed (so all mobile-mobile & mobile-pin pairs are counted)
        double pe_seed0 = 0.0, pe_ext0 = 0.0;
        int ns0 = 0, ne0 = 0;
        {
            auto pei0 = sys.particle_pe();
            for (int i = 0; i < N; ++i) {
                if (sys.pinned[i]) continue;
                if (in_seed[i]) { pe_seed0 += pei0[i]; ++ns0; }
                else { pe_ext0 += pei0[i]; ++ne0; }
            }
            if (ns0 > 0) pe_seed0 /= ns0;
            if (ne0 > 0) pe_ext0 /= ne0;
        }

        // Save initial membership for MSD tracking
        std::vector<uint8_t> init_ext(N, 0);
        for (int i = 0; i < N; ++i) init_ext[i] = (!sys.pinned[i] && !in_seed[i]) ? 1 : 0;

        double rmax = (geom == "slab") ? 0.5 * sys.L : std::sqrt(3.0) * 0.5 * sys.L;
        int nbins = std::max(1, static_cast<int>(std::ceil(rmax / dr)));
        std::vector<int> n_ref_bin(nbins, 0);
        for (int i = 0; i < N; ++i) {
            if (ref.pinned[i]) continue;
            double dx = sys.min_img(ref.x[i] - cx);
            double dy = sys.min_img(ref.y[i] - cy);
            double dz = sys.min_img(ref.z[i] - cz);
            double d = (geom == "slab") ? std::fabs(dz) : std::sqrt(dx*dx + dy*dy + dz*dz);
            int b = static_cast<int>(d / dr);
            if (b >= 0 && b < nbins) n_ref_bin[b]++;
        }
        std::vector<double> bin_vol(nbins, 0.0);
        for (int b = 0; b < nbins; ++b) {
            double r0 = b * dr, r1 = (b + 1) * dr;
            if (geom == "slab") bin_vol[b] = 2.0 * sys.L * sys.L * (std::min(r1, 0.5 * sys.L) - r0);
            else bin_vol[b] = (4.0 / 3.0) * PI * (r1*r1*r1 - r0*r0*r0);
        }

        std::ofstream fout; std::ostream* os = &std::cout;
        if (!out_path.empty()) { fout.open(out_path); os = &fout; }
        *os << "# mode=seed geom=" << geom << " N=" << N << " L=" << sys.L
            << " T_rep=" << T_rep << " c=" << c << " pin_mode=" << pin_mode
            << " pin_nn_mean=" << nn_mean << " pin_nn_cv=" << nn_cv << " pin_nn_min=" << nn_min
            << " Rs=" << Rs << " dr=" << dr << " dt=" << dt << " gamma=" << gamma
            << " thermo=" << thermo << " seed=" << seed
            << " n_pin=" << n_pin << " n_seed=" << n_seed << " n_intruder=" << n_intruder
            << " pe_eq=" << pe_eq << " pe_seed0=" << pe_seed0 << " pe_ext0=" << pe_ext0
            << " perc_axes=" << perc_axes << " largest_frac=" << lfrac
            << " free_frac=" << ffrac << " a=" << a_ov
            << " Thot=" << Thot << " t_hot=" << t_hot << " t_cool=" << t_cool
            << " t_liq_eq=" << t_liq_eq << " mismatch=" << mismatch << "\n";
        *os << "# G t q_all_same q_all_kb msd_seed msd_ext pe_all T_kin\n";
        *os << "# P t r_mid n_mob n_ref_mob rho_mob q_coll_same q_coll_blind q_self q_kb pe_mob\n";

        std::vector<double> ux(N, 0.0), uy(N, 0.0), uz(N, 0.0);
        int total_steps = static_cast<int>(std::llround(t_run / dt));
        std::vector<int> outs = {0};
        for (int k = 1; k <= n_out; ++k) {
            double tf = (out_spacing == "log")
                ? t_run * std::pow(10.0, -3.0 + 3.0 * (k - 1) / std::max(1, n_out - 1))
                : t_run * static_cast<double>(k) / n_out;
            int st = std::min(total_steps, std::max(1, static_cast<int>(std::llround(tf / dt))));
            if (st != outs.back()) outs.push_back(st);
        }
        if (outs.back() != total_steps) outs.push_back(total_steps);

        size_t ni = 0;
        for (int step = 0; step <= total_steps; ++step) {
            if (ni < outs.size() && step == outs[ni]) {
                auto pei = sys.particle_pe();
                std::vector<int> nmob_b(nbins, 0);
                std::vector<double> q1_b(nbins, 0.0), q2_b(nbins, 0.0), qs_b(nbins, 0.0), pe_b(nbins, 0.0);
                std::vector<double> qkb_b; std::vector<int> nref_kb;
                ref.kb_profile(sys, geom, cx, cy, cz, dr, nbins, qkb_b, nref_kb);
                double q1_all = 0, pe_all = 0, msd_s = 0, msd_e = 0;
                int n_m = 0, ns_c = 0, ne_c = 0;
                for (int i = 0; i < N; ++i) {
                    if (sys.pinned[i]) continue;
                    int q1, q2, qs;
                    ref.particle_overlap(i, sys.type[i], sys.x[i], sys.y[i], sys.z[i], a_ov, q1, q2, qs);
                    q1_all += q1; pe_all += pei[i]; ++n_m;
                    double r2 = ux[i]*ux[i] + uy[i]*uy[i] + uz[i]*uz[i];
                    if (init_ext[i]) { msd_e += r2; ++ne_c; } else { msd_s += r2; ++ns_c; }
                    double dx = sys.min_img(sys.x[i] - cx);
                    double dy = sys.min_img(sys.y[i] - cy);
                    double dz = sys.min_img(sys.z[i] - cz);
                    double d = (geom == "slab") ? std::fabs(dz) : std::sqrt(dx*dx + dy*dy + dz*dz);
                    int b = static_cast<int>(d / dr);
                    if (b >= 0 && b < nbins) {
                        nmob_b[b]++; q1_b[b] += q1; q2_b[b] += q2; qs_b[b] += qs; pe_b[b] += pei[i];
                    }
                }
                q1_all /= std::max(1, n_m); pe_all /= std::max(1, n_m);
                msd_s /= std::max(1, ns_c); msd_e /= std::max(1, ne_c);
                double qkb_all = ref.kb_overlap(sys);
                *os << "G " << std::fixed << std::setprecision(2) << step * dt
                    << " " << std::setprecision(5) << q1_all << " " << qkb_all
                    << " " << std::scientific << std::setprecision(4) << msd_s << " " << msd_e
                    << " " << pe_all << " " << std::fixed << std::setprecision(3) << sys.kinetic_temp() * 1e4 << "\n";
                for (int b = 0; b < nbins; ++b) {
                    if (nmob_b[b] == 0 && n_ref_bin[b] == 0) continue;
                    double rmid = (b + 0.5) * dr;
                    double invn = nmob_b[b] > 0 ? 1.0 / nmob_b[b] : 0.0;
                    double rhom = bin_vol[b] > 0 ? nmob_b[b] / bin_vol[b] : 0.0;
                    *os << "P " << std::fixed << std::setprecision(2) << step * dt
                        << " " << std::setprecision(3) << rmid
                        << " " << nmob_b[b] << " " << n_ref_bin[b]
                        << " " << std::setprecision(4) << rhom
                        << " " << std::setprecision(5) << q1_b[b] * invn
                        << " " << q2_b[b] * invn
                        << " " << qs_b[b] * invn
                        << " " << qkb_b[b]
                        << " " << std::scientific << std::setprecision(5) << pe_b[b] * invn << "\n";
                }
                os->flush(); ++ni;
            }
            if (step == total_steps) break;
            if (thermo == "andersen") sys.step_andersen_track(dt, T, gamma, rng, ux, uy, uz);
            else sys.step_baoab_track(dt, T, gamma, rng, ux, uy, uz);
        }
        return 0;
    }

    std::cerr << "Unknown mode: " << mode << "\n";
    return 1;
}
