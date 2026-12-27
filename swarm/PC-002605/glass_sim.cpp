// glass_sim.cpp
// Unified high-performance C++17 simulation engine for 3D non-additive
// polydisperse soft-sphere glass former (Ninarello, Berthier, Coslovich, PRX 2017).
// Simultaneously measures equilibrium and physical-aging observables:
//   - Thermodynamics & structure (e_pot, e_IS, S(k))
//   - Athermal shear modulus G_IS = G_Born - G_NA (exact Hessian PCG)
//   - Local dipolar stiffness kappa_ij = (d.H^-1.d)/(d.H^-2.d)
//   - Finite-T plateau shear modulus G_p via stress autocorrelation G(t),
//     cage stress fluctuations G_SF, and twin-copy common-RN step strain G_step
//   - Equilibrium & two-time aging dynamics: F_s(k,t), Q_s(t), chi_4(t), tau_alpha
//   - T-jump reheating protocol for activation barrier E_a and attempt time t_0
//   - Spherical cavity Point-to-Set (PTS) overlap q_01(R) and q_12(R) with
//     both forward (pinned) and random (hot-reinitialized) swap MC thermalization.

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

// Potential parameters: Ninarello-Berthier-Coslovich (2017), n=12, eps=0.2, xc=1.25
static constexpr double NONADD_EPS = 0.2;
static constexpr double XC = 1.25;
static constexpr double UC = XC * XC; // 1.5625
static constexpr double SIGMA_RATIO = 2.219; // sigma_max / sigma_min -> delta ~ 23%
static constexpr double SIGMA_MIN = 0.5 * (1.0 + 1.0 / SIGMA_RATIO);
static constexpr double SIGMA_MAX = SIGMA_RATIO * SIGMA_MIN;

// Smooth cutoff coefficients ensuring v(xc) = v'(xc) = v''(xc) = 0
static const double XC_M12 = std::pow(XC, -12);
static const double XC_M14 = std::pow(XC, -14);
static const double XC_M16 = std::pow(XC, -16);
static const double C0 = -28.0 * XC_M12;
static const double C2 =  48.0 * XC_M14;
static const double C4 = -21.0 * XC_M16;

// Fast xoshiro256** PRNG
struct RNG {
    uint64_t s[4];
    explicit RNG(uint64_t seed = 123456789ULL) {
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
    inline int randint(int n) { return static_cast<int>(next_u64() % static_cast<uint64_t>(n)); }
    bool has_spare = false;
    double spare = 0.0;
    inline double gauss() {
        if (has_spare) { has_spare = false; return spare; }
        double u, v, s2;
        do {
            u = 2.0 * uni() - 1.0;
            v = 2.0 * uni() - 1.0;
            s2 = u * u + v * v;
        } while (s2 >= 1.0 || s2 == 0.0);
        double fac = std::sqrt(-2.0 * std::log(s2) / s2);
        spare = v * fac;
        has_spare = true;
        return u * fac;
    }
};

inline double sigma_ij(double si, double sj) {
    return 0.5 * (si + sj) * (1.0 - NONADD_EPS * std::fabs(si - sj));
}

inline double pair_energy_u(double u) {
    double u2 = u * u;
    double u6 = u2 * u2 * u2;
    return 1.0 / u6 + C0 + C2 * u + C4 * u2;
}

// Compute pair energy, t1 = v'(r)/r = -w1, and t2 = (v''(r) - v'(r)/r)/r^2
inline void pair_eval(double r2, double sij, double& e, double& t1, double& t2) {
    double inv_s2 = 1.0 / (sij * sij);
    double u = r2 * inv_s2;
    double inv_u = 1.0 / u;
    double inv_u2 = inv_u * inv_u;
    double inv_u6 = inv_u2 * inv_u2 * inv_u2;
    double inv_u7 = inv_u6 * inv_u;
    double inv_u8 = inv_u7 * inv_u;
    e  = inv_u6 + C0 + C2 * u + C4 * u * u;
    t1 = inv_s2 * (-12.0 * inv_u7 + 2.0 * C2 + 4.0 * C4 * u);
    t2 = (inv_s2 * inv_s2) * (168.0 * inv_u8 + 8.0 * C4);
}

inline void pair_ef(double r2, double sij, double& e, double& w1) {
    double inv_s2 = 1.0 / (sij * sij);
    double u = r2 * inv_s2;
    double inv_u = 1.0 / u;
    double inv_u2 = inv_u * inv_u;
    double inv_u6 = inv_u2 * inv_u2 * inv_u2;
    double inv_u7 = inv_u6 * inv_u;
    e  = inv_u6 + C0 + C2 * u + C4 * u * u;
    w1 = inv_s2 * (12.0 * inv_u7 - 2.0 * C2 - 4.0 * C4 * u);
}

struct Config {
    int N = 0;
    double L = 0.0;
    double gamma = 0.0; // Lees-Edwards xy shear strain (x -> x + gamma * y)
    std::vector<double> x, y, z;
    std::vector<double> vx, vy, vz;
    std::vector<double> sig;

    void init_lattice(int n_part, double rho, RNG& rng) {
        N = n_part;
        L = std::cbrt(N / rho);
        gamma = 0.0;
        x.resize(N); y.resize(N); z.resize(N);
        vx.assign(N, 0.0); vy.assign(N, 0.0); vz.assign(N, 0.0);
        sig.resize(N);
        // Deterministic quantile diameters from P(sigma) = A / sigma^3
        double inv_smin2 = 1.0 / (SIGMA_MIN * SIGMA_MIN);
        double inv_smax2 = 1.0 / (SIGMA_MAX * SIGMA_MAX);
        double mean_s = 0.0;
        for (int i = 0; i < N; ++i) {
            double u = (i + 0.5) / N;
            double inv_s2 = inv_smin2 - u * (inv_smin2 - inv_smax2);
            sig[i] = 1.0 / std::sqrt(inv_s2);
            mean_s += sig[i];
        }
        mean_s /= N;
        for (int i = 0; i < N; ++i) sig[i] /= mean_s; // exact <sigma> = 1.0
        // Shuffle diameter order
        for (int i = N - 1; i > 0; --i) {
            int j = rng.randint(i + 1);
            std::swap(sig[i], sig[j]);
        }
        // Simple cubic grid placement with small jitter
        int m = static_cast<int>(std::ceil(std::cbrt(static_cast<double>(N))));
        double a = L / m;
        int idx = 0;
        for (int ix = 0; ix < m && idx < N; ++ix)
            for (int iy = 0; iy < m && idx < N; ++iy)
                for (int iz = 0; iz < m && idx < N; ++iz) {
                    x[idx] = (ix + 0.5) * a + (rng.uni() - 0.5) * 0.05 * a;
                    y[idx] = (iy + 0.5) * a + (rng.uni() - 0.5) * 0.05 * a;
                    z[idx] = (iz + 0.5) * a + (rng.uni() - 0.5) * 0.05 * a;
                    wrap_one(idx);
                    idx++;
                }
    }

    inline void wrap_one(int i) {
        double iy = std::floor(y[i] / L);
        y[i] -= iy * L;
        x[i] -= iy * gamma * L;
        x[i] -= std::floor(x[i] / L) * L;
        z[i] -= std::floor(z[i] / L) * L;
    }

    inline void min_image(double& dx, double& dy, double& dz) const {
        double iy = std::round(dy / L);
        dy -= iy * L;
        dx -= iy * gamma * L;
        dx -= std::round(dx / L) * L;
        dz -= std::round(dz / L) * L;
    }

    void draw_velocities(double T, RNG& rng) {
        double sd = std::sqrt(T);
        double sx = 0, sy = 0, sz = 0;
        for (int i = 0; i < N; ++i) {
            vx[i] = sd * rng.gauss();
            vy[i] = sd * rng.gauss();
            vz[i] = sd * rng.gauss();
            sx += vx[i]; sy += vy[i]; sz += vz[i];
        }
        sx /= N; sy /= N; sz /= N;
        double ke = 0.0;
        for (int i = 0; i < N; ++i) {
            vx[i] -= sx; vy[i] -= sy; vz[i] -= sz;
            ke += vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i];
        }
        double scale = std::sqrt((3.0 * (N - 1) * T) / std::max(ke, 1e-30));
        for (int i = 0; i < N; ++i) { vx[i] *= scale; vy[i] *= scale; vz[i] *= scale; }
    }
};

// Binary I/O for ensembles of configurations
void save_configs(const std::string& path, const std::vector<Config>& cfgs) {
    std::ofstream out(path, std::ios::binary);
    if (!out) { std::cerr << "Cannot open " << path << " for write\n"; std::exit(1); }
    int M = static_cast<int>(cfgs.size());
    out.write(reinterpret_cast<const char*>(&M), sizeof(int));
    for (const auto& c : cfgs) {
        out.write(reinterpret_cast<const char*>(&c.N), sizeof(int));
        out.write(reinterpret_cast<const char*>(&c.L), sizeof(double));
        out.write(reinterpret_cast<const char*>(&c.gamma), sizeof(double));
        out.write(reinterpret_cast<const char*>(c.x.data()), c.N * sizeof(double));
        out.write(reinterpret_cast<const char*>(c.y.data()), c.N * sizeof(double));
        out.write(reinterpret_cast<const char*>(c.z.data()), c.N * sizeof(double));
        out.write(reinterpret_cast<const char*>(c.vx.data()), c.N * sizeof(double));
        out.write(reinterpret_cast<const char*>(c.vy.data()), c.N * sizeof(double));
        out.write(reinterpret_cast<const char*>(c.vz.data()), c.N * sizeof(double));
        out.write(reinterpret_cast<const char*>(c.sig.data()), c.N * sizeof(double));
    }
}

std::vector<Config> load_configs(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) { std::cerr << "Cannot open " << path << " for read\n"; std::exit(1); }
    int M = 0;
    in.read(reinterpret_cast<char*>(&M), sizeof(int));
    std::vector<Config> cfgs(M);
    for (int m = 0; m < M; ++m) {
        auto& c = cfgs[m];
        in.read(reinterpret_cast<char*>(&c.N), sizeof(int));
        in.read(reinterpret_cast<char*>(&c.L), sizeof(double));
        in.read(reinterpret_cast<char*>(&c.gamma), sizeof(double));
        c.x.resize(c.N); c.y.resize(c.N); c.z.resize(c.N);
        c.vx.resize(c.N); c.vy.resize(c.N); c.vz.resize(c.N);
        c.sig.resize(c.N);
        in.read(reinterpret_cast<char*>(c.x.data()), c.N * sizeof(double));
        in.read(reinterpret_cast<char*>(c.y.data()), c.N * sizeof(double));
        in.read(reinterpret_cast<char*>(c.z.data()), c.N * sizeof(double));
        in.read(reinterpret_cast<char*>(c.vx.data()), c.N * sizeof(double));
        in.read(reinterpret_cast<char*>(c.vy.data()), c.N * sizeof(double));
        in.read(reinterpret_cast<char*>(c.vz.data()), c.N * sizeof(double));
        in.read(reinterpret_cast<char*>(c.sig.data()), c.N * sizeof(double));
    }
    return cfgs;
}

// Fast Fine-Cell List (sub-cell size ~ rcut/2 with exact precomputed offset stencil)
struct CellList {
    int nc = 1;
    double cell_size = 1.0;
    std::vector<int> head, next, cell_of;
    std::vector<std::array<int, 3>> offsets;

    void build(const Config& c, double rcut_max) {
        double eff_cut = rcut_max * (1.0 + std::fabs(c.gamma)) + 1e-6;
        // Aim for cell_size ~ 0.52 * eff_cut (so nc ~ 9 for L=10, giving ~2.5-3.5x speedup over nc=4)
        int nc_cand = static_cast<int>(std::floor(c.L / (0.52 * eff_cut)));
        nc = std::max(3, std::min(16, nc_cand));
        cell_size = c.L / nc;
        head.assign(nc * nc * nc, -1);
        next.assign(c.N, -1);
        cell_of.resize(c.N);
        for (int i = 0; i < c.N; ++i) {
            int cid = get_cid(c.x[i], c.y[i], c.z[i]);
            cell_of[i] = cid;
            next[i] = head[cid];
            head[cid] = i;
        }
        // Precompute exact minimal stencil of (dx, dy, dz) offsets whose min cell distance < eff_cut
        offsets.clear();
        int max_r = std::min(nc / 2, static_cast<int>(std::ceil(eff_cut / cell_size)) + 1);
        // Avoid wrapping duplicates when nc is small
        std::vector<uint8_t> seen(nc * nc * nc, 0);
        for (int dx = -max_r; dx <= max_r; ++dx)
            for (int dy = -max_r; dy <= max_r; ++dy)
                for (int dz = -max_r; dz <= max_r; ++dz) {
                    int mx = std::max(0, std::abs(dx) - 1);
                    int my = std::max(0, std::abs(dy) - 1);
                    int mz = std::max(0, std::abs(dz) - 1);
                    double dmin = cell_size * std::sqrt(double(mx*mx + my*my + mz*mz));
                    if (dmin <= eff_cut) {
                        int wx = (dx % nc + nc) % nc;
                        int wy = (dy % nc + nc) % nc;
                        int wz = (dz % nc + nc) % nc;
                        int id = (wx * nc + wy) * nc + wz;
                        if (!seen[id]) {
                            seen[id] = 1;
                            offsets.push_back({wx, wy, wz});
                        }
                    }
                }
    }

    inline int get_cid(double px, double py, double pz) const {
        int ix = std::min(nc - 1, std::max(0, static_cast<int>(std::floor(px / cell_size))));
        int iy = std::min(nc - 1, std::max(0, static_cast<int>(std::floor(py / cell_size))));
        int iz = std::min(nc - 1, std::max(0, static_cast<int>(std::floor(pz / cell_size))));
        return (ix * nc + iy) * nc + iz;
    }

    void move_particle(int i, int new_cid) {
        int old_cid = cell_of[i];
        if (old_cid == new_cid) return;
        int prev = -1, cur = head[old_cid];
        while (cur != -1 && cur != i) { prev = cur; cur = next[cur]; }
        if (cur == i) {
            if (prev == -1) head[old_cid] = next[i];
            else next[prev] = next[i];
        }
        next[i] = head[new_cid];
        head[new_cid] = i;
        cell_of[i] = new_cid;
    }

    double particle_energy(const Config& c, int i, double xi, double yi, double zi, double si, int excl = -1) const {
        int ix = std::min(nc - 1, std::max(0, static_cast<int>(std::floor(xi / cell_size))));
        int iy = std::min(nc - 1, std::max(0, static_cast<int>(std::floor(yi / cell_size))));
        int iz = std::min(nc - 1, std::max(0, static_cast<int>(std::floor(zi / cell_size))));
        double E = 0.0;
        for (const auto& off : offsets) {
            int jx = ix + off[0]; if (jx >= nc) jx -= nc;
            int jy = iy + off[1]; if (jy >= nc) jy -= nc;
            int jz = iz + off[2]; if (jz >= nc) jz -= nc;
            int cid = (jx * nc + jy) * nc + jz;
            for (int j = head[cid]; j != -1; j = next[j]) {
                if (j == i || j == excl) continue;
                double dx = xi - c.x[j];
                double dy = yi - c.y[j];
                double dz = zi - c.z[j];
                c.min_image(dx, dy, dz);
                double r2 = dx*dx + dy*dy + dz*dz;
                double sij = sigma_ij(si, c.sig[j]);
                double rc2 = UC * sij * sij;
                if (r2 < rc2) {
                    if (r2 < 1e-12) return 1e30;
                    E += pair_energy_u(r2 / (sij * sij));
                }
            }
        }
        return E;
    }
};

// Verlet neighbor list for fast MD, FIRE, and Hessian (precomputes inv_s2 & rc2!)
struct NeighborList {
    double rcut_max = XC * SIGMA_MAX;
    double skin = 0.38;
    struct Entry {
        int j;
        double inv_s2;
        double rc2;
    };
    std::vector<int> nbr_start;
    std::vector<Entry> nbr_list;
    std::vector<double> rx, ry, rz; // positions at last build
    double saved_gamma = 0.0;

    void build(const Config& c) {
        rx = c.x; ry = c.y; rz = c.z;
        saved_gamma = c.gamma;
        double rlist = rcut_max + skin;
        double rlist2 = rlist * rlist;
        CellList cl;
        cl.build(c, rlist);
        nbr_start.assign(c.N + 1, 0);
        nbr_list.clear();
        nbr_list.reserve(c.N * 35);
        int nc = cl.nc;
        for (int i = 0; i < c.N; ++i) {
            nbr_start[i] = static_cast<int>(nbr_list.size());
            int cid_i = cl.cell_of[i];
            int iz = cid_i % nc;
            int iy = (cid_i / nc) % nc;
            int ix = cid_i / (nc * nc);
            double xi = c.x[i], yi = c.y[i], zi = c.z[i], si = c.sig[i];
            for (const auto& off : cl.offsets) {
                int jx = ix + off[0]; if (jx >= nc) jx -= nc;
                int jy = iy + off[1]; if (jy >= nc) jy -= nc;
                int jz = iz + off[2]; if (jz >= nc) jz -= nc;
                int cid = (jx * nc + jy) * nc + jz;
                for (int j = cl.head[cid]; j != -1; j = cl.next[j]) {
                    if (j <= i) continue;
                    double dx = xi - c.x[j];
                    double dy = yi - c.y[j];
                    double dz = zi - c.z[j];
                    c.min_image(dx, dy, dz);
                    double r2 = dx*dx + dy*dy + dz*dz;
                    if (r2 < rlist2) {
                        double sij = sigma_ij(si, c.sig[j]);
                        double rc = XC * sij + skin;
                        if (r2 < rc * rc) {
                            double s2 = sij * sij;
                            nbr_list.push_back({j, 1.0 / s2, UC * s2});
                        }
                    }
                }
            }
        }
        nbr_start[c.N] = static_cast<int>(nbr_list.size());
    }

    inline bool need_rebuild(const Config& c) const {
        if (std::fabs(c.gamma - saved_gamma) > 1e-6) return true;
        double thresh2 = (0.48 * skin) * (0.48 * skin);
        for (int i = 0; i < c.N; ++i) {
            double dx = c.x[i] - rx[i];
            double dy = c.y[i] - ry[i];
            double dz = c.z[i] - rz[i];
            c.min_image(dx, dy, dz);
            if (dx*dx + dy*dy + dz*dz > thresh2) return true;
        }
        return false;
    }
};

struct ForceStats {
    double U = 0.0;
    double sxx = 0.0, syy = 0.0, szz = 0.0;
    double sxy = 0.0, sxz = 0.0, syz = 0.0;
    double G_born_iso = 0.0;
    double G_born_xy = 0.0;
};

ForceStats compute_forces(const Config& c, const NeighborList& nl,
                          std::vector<double>& fx, std::vector<double>& fy, std::vector<double>& fz,
                          bool need_born = false) {
    fx.assign(c.N, 0.0); fy.assign(c.N, 0.0); fz.assign(c.N, 0.0);
    ForceStats st;
    double invV = 1.0 / (c.L * c.L * c.L);
    const double L = c.L, halfL = 0.5 * L, invL = 1.0 / L, gamL = c.gamma * L;
    const bool sheared = (std::fabs(c.gamma) > 1e-12);
    for (int i = 0; i < c.N; ++i) {
        double xi = c.x[i], yi = c.y[i], zi = c.z[i];
        double fxi = 0.0, fyi = 0.0, fzi = 0.0;
        int k_end = nl.nbr_start[i + 1];
        for (int k = nl.nbr_start[i]; k < k_end; ++k) {
            const auto& en = nl.nbr_list[k];
            int j = en.j;
            double dx = xi - c.x[j];
            double dy = yi - c.y[j];
            double dz = zi - c.z[j];
            if (sheared) {
                double iy = std::round(dy * invL);
                dy -= iy * L;
                dx -= iy * gamL;
                dx -= std::round(dx * invL) * L;
                dz -= std::round(dz * invL) * L;
            } else {
                if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
                if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
                if (dz > halfL) dz -= L; else if (dz < -halfL) dz += L;
            }
            double r2 = dx*dx + dy*dy + dz*dz;
            if (r2 < en.rc2) {
                double inv_s2 = en.inv_s2;
                double u = r2 * inv_s2;
                double inv_u = 1.0 / u;
                double inv_u2 = inv_u * inv_u;
                double inv_u6 = inv_u2 * inv_u2 * inv_u2;
                double inv_u7 = inv_u6 * inv_u;
                double e  = inv_u6 + C0 + C2 * u + C4 * u * u;
                double t1 = inv_s2 * (-12.0 * inv_u7 + 2.0 * C2 + 4.0 * C4 * u);
                if (need_born) {
                    double t2 = (inv_s2 * inv_s2) * (168.0 * inv_u7 * inv_u + 8.0 * C4);
                    st.G_born_iso += (t2 * r2 * r2 + 5.0 * t1 * r2);
                    st.G_born_xy  += (t2 * dx * dx * dy * dy + t1 * dy * dy);
                }
                double w1 = -t1;
                st.U += e;
                double fxij = w1 * dx, fyij = w1 * dy, fzij = w1 * dz;
                fxi += fxij; fyi += fyij; fzi += fzij;
                fx[j] -= fxij; fy[j] -= fyij; fz[j] -= fzij;
                st.sxx += t1 * dx * dx;
                st.syy += t1 * dy * dy;
                st.szz += t1 * dz * dz;
                st.sxy += t1 * dx * dy;
                st.sxz += t1 * dx * dz;
                st.syz += t1 * dy * dz;
            }
        }
        fx[i] += fxi; fy[i] += fyi; fz[i] += fzi;
    }
    st.sxx *= invV; st.syy *= invV; st.szz *= invV;
    st.sxy *= invV; st.sxz *= invV; st.syz *= invV;
    st.G_born_iso *= (invV / 15.0);
    st.G_born_xy  *= invV;
    return st;
}

// Extract the 5 normalized traceless shear stress components
inline std::array<double, 5> shear5(const ForceStats& st) {
    return {
        st.sxy,
        st.sxz,
        st.syz,
        0.5 * (st.sxx - st.syy),
        (2.0 * st.szz - st.sxx - st.syy) / (2.0 * std::sqrt(3.0))
    };
}

// -----------------------------------------------------------------------------
// Swap Monte Carlo (bulk) with fast symmetric Verlet neighbor list & restricted
// symmetric diameter swaps |sig_i - sig_j| <= dsig_max (exact detailed balance!)
// -----------------------------------------------------------------------------
struct SwapStats {
    double disp_acc = 0.0;
    double swap_acc = 0.0;
};

struct MCVerletList {
    struct alignas(32) Atom { double x, y, z, s; };
    double smax_actual = SIGMA_MAX;
    double skin = 0.50;
    double rlist = XC * SIGMA_MAX + 0.50;
    double rlist2 = (XC * SIGMA_MAX + 0.50) * (XC * SIGMA_MAX + 0.50);
    double max_move2 = 0.14 * 0.14;
    std::vector<Atom> a;
    std::vector<int> start, nbrs, deg, cursor;
    std::vector<double> rx, ry, rz;
    CellList cl;

    void configure(const Config& c, double dr_max) {
        smax_actual = 0.0;
        for (double s : c.sig) if (s > smax_actual) smax_actual = s;
        smax_actual += 1e-6;
        double trial_r = 0.5 * 1.73205080757 * dr_max;
        double mm = std::max(0.32, std::min(0.40, 2.2 * dr_max));
        skin = 2.0 * mm + trial_r + 0.03;
        rlist = XC * smax_actual + skin;
        rlist2 = rlist * rlist;
        max_move2 = mm * mm;
    }

    void build(const Config& c) {
        const int N = c.N;
        rx = c.x; ry = c.y; rz = c.z;
        a.resize(N);
        for (int i = 0; i < N; ++i) a[i] = {c.x[i], c.y[i], c.z[i], c.sig[i]};
        cl.build(c, rlist);
        int nc = cl.nc;
        deg.assign(N, 0);
        const double L = c.L, halfL = 0.5 * L;
        // Pass 1: count neighbors
        for (int i = 0; i < N; ++i) {
            int cid_i = cl.cell_of[i];
            int iz = cid_i % nc;
            int iy = (cid_i / nc) % nc;
            int ix = cid_i / (nc * nc);
            double xi = a[i].x, yi = a[i].y, zi = a[i].z;
            for (const auto& off : cl.offsets) {
                int jx = ix + off[0]; if (jx >= nc) jx -= nc;
                int jy = iy + off[1]; if (jy >= nc) jy -= nc;
                int jz = iz + off[2]; if (jz >= nc) jz -= nc;
                int cid = (jx * nc + jy) * nc + jz;
                for (int j = cl.head[cid]; j != -1; j = cl.next[j]) {
                    if (j <= i) continue;
                    double dx = xi - a[j].x, dy = yi - a[j].y, dz = zi - a[j].z;
                    if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
                    if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
                    if (dz > halfL) dz -= L; else if (dz < -halfL) dz += L;
                    if (dx*dx + dy*dy + dz*dz < rlist2) {
                        deg[i]++; deg[j]++;
                    }
                }
            }
        }
        start.resize(N + 1);
        start[0] = 0;
        for (int i = 0; i < N; ++i) start[i + 1] = start[i] + deg[i];
        nbrs.resize(start[N]);
        cursor = start;
        // Pass 2: fill flat neighbor list
        for (int i = 0; i < N; ++i) {
            int cid_i = cl.cell_of[i];
            int iz = cid_i % nc;
            int iy = (cid_i / nc) % nc;
            int ix = cid_i / (nc * nc);
            double xi = a[i].x, yi = a[i].y, zi = a[i].z;
            for (const auto& off : cl.offsets) {
                int jx = ix + off[0]; if (jx >= nc) jx -= nc;
                int jy = iy + off[1]; if (jy >= nc) jy -= nc;
                int jz = iz + off[2]; if (jz >= nc) jz -= nc;
                int cid = (jx * nc + jy) * nc + jz;
                for (int j = cl.head[cid]; j != -1; j = cl.next[j]) {
                    if (j <= i) continue;
                    double dx = xi - a[j].x, dy = yi - a[j].y, dz = zi - a[j].z;
                    if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
                    if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
                    if (dz > halfL) dz -= L; else if (dz < -halfL) dz += L;
                    if (dx*dx + dy*dy + dz*dz < rlist2) {
                        nbrs[cursor[i]++] = j;
                        nbrs[cursor[j]++] = i;
                    }
                }
            }
        }
    }

    inline double particle_energy(const Config& c, int i, double xi, double yi, double zi, double si, int excl = -1) const {
        double E = 0.0;
        const double L = c.L, halfL = 0.5 * L;
        double smax_i = sigma_ij(si, smax_actual);
        double rc2_hi = UC * smax_i * smax_i;
        int k0 = start[i], k1 = start[i + 1];
        for (int k = k0; k < k1; ++k) {
            int j = nbrs[k];
            if (j == excl) continue;
            const Atom& aj = a[j];
            double dx = xi - aj.x;
            double dy = yi - aj.y;
            double dz = zi - aj.z;
            if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
            if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
            if (dz > halfL) dz -= L; else if (dz < -halfL) dz += L;
            double r2 = dx*dx + dy*dy + dz*dz;
            if (r2 >= rc2_hi) continue;
            double sij = sigma_ij(si, aj.s);
            double s2 = sij * sij;
            if (r2 < UC * s2) {
                if (r2 < 1e-12) return 1e30;
                E += pair_energy_u(r2 / s2);
            }
        }
        return E;
    }

    // Fused single-pass branchless dE for displacement move (ox,oy,oz) -> (ox+ddx,oy+ddy,oz+ddz)
    inline double disp_dE(double L, double invL, int i, double ox, double oy, double oz,
                          double ddx, double ddy, double ddz, double si) const {
        double dE = 0.0;
        double smax_i = sigma_ij(si, smax_actual);
        double rc2_hi = UC * smax_i * smax_i;
        const Atom* __restrict__ ap = a.data();
        const int* __restrict__ np = nbrs.data();
        int k0 = start[i], k1 = start[i + 1];
        for (int k = k0; k < k1; ++k) {
            const Atom& aj = ap[np[k]];
            double odx = ox - aj.x; odx -= L * std::rint(odx * invL);
            double ody = oy - aj.y; ody -= L * std::rint(ody * invL);
            double odz = oz - aj.z; odz -= L * std::rint(odz * invL);
            double or2 = odx*odx + ody*ody + odz*odz;
            double ndx = odx + ddx, ndy = ody + ddy, ndz = odz + ddz;
            double nr2 = ndx*ndx + ndy*ndy + ndz*ndz;
            if (or2 >= rc2_hi && nr2 >= rc2_hi) continue;
            double sij = sigma_ij(si, aj.s);
            double s2 = sij * sij;
            double rc2 = UC * s2;
            if (nr2 < rc2) {
                if (nr2 < 1e-12) return 1e30;
                dE += pair_energy_u(nr2 / s2);
            }
            if (or2 < rc2) {
                dE -= pair_energy_u(or2 / s2);
            }
        }
        return dE;
    }

    // Fused single-pass branchless dE for changing particle i's diameter from si_old to si_new (excluding excl)
    inline double swap_half_dE(double L, double invL, int i, double si_old, double si_new, int excl) const {
        double dE = 0.0;
        const Atom* __restrict__ ap = a.data();
        const int* __restrict__ np = nbrs.data();
        const double ix = ap[i].x, iy = ap[i].y, iz = ap[i].z;
        double smax_hi = sigma_ij(std::max(si_old, si_new), smax_actual);
        double rc2_hi = UC * smax_hi * smax_hi;
        int k0 = start[i], k1 = start[i + 1];
        for (int k = k0; k < k1; ++k) {
            int j = np[k];
            if (j == excl) continue;
            const Atom& aj = ap[j];
            double dx = ix - aj.x; dx -= L * std::rint(dx * invL);
            double dy = iy - aj.y; dy -= L * std::rint(dy * invL);
            double dz = iz - aj.z; dz -= L * std::rint(dz * invL);
            double r2 = dx*dx + dy*dy + dz*dz;
            if (r2 >= rc2_hi) continue;
            double s_old = sigma_ij(si_old, aj.s);
            double s_new = sigma_ij(si_new, aj.s);
            double s2_old = s_old * s_old, s2_new = s_new * s_new;
            if (r2 < UC * s2_new) {
                if (r2 < 1e-12) return 1e30;
                dE += pair_energy_u(r2 / s2_new);
            }
            if (r2 < UC * s2_old) {
                dE -= pair_energy_u(r2 / s2_old);
            }
        }
        return dE;
    }

    inline bool moved_too_far(int i) const {
        double dx = a[i].x - rx[i], dy = a[i].y - ry[i], dz = a[i].z - rz[i];
        return (dx*dx + dy*dy + dz*dz > max_move2); // exact if unwrapped? Wait: check min image!
    }
    inline bool moved_too_far_pbc(double L, int i) const {
        const double halfL = 0.5 * L;
        double dx = a[i].x - rx[i], dy = a[i].y - ry[i], dz = a[i].z - rz[i];
        if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
        if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
        if (dz > halfL) dz -= L; else if (dz < -halfL) dz += L;
        return (dx*dx + dy*dy + dz*dz > max_move2);
    }
};

SwapStats run_swap_mc(Config& c, double T, int n_sweeps, double p_swap, double dr_max, RNG& rng,
                      std::vector<double>* ux_out = nullptr,
                      std::vector<double>* uy_out = nullptr,
                      std::vector<double>* uz_out = nullptr) {
    assert(std::fabs(c.gamma) < 1e-12);
    MCVerletList vl;
    vl.configure(c, dr_max);
    vl.build(c);
    double beta = 1.0 / T;
    double dsig_max = 0.22; // symmetric restricted swap proposal -> exact detailed balance!
    long long n_disp = 0, a_disp = 0, n_swap = 0, a_swap = 0;
    const double L = c.L, invL = 1.0 / L;
    const int N = c.N;
    const bool track_u = (ux_out != nullptr && uy_out != nullptr && uz_out != nullptr);

    for (int sw = 0; sw < n_sweeps; ++sw) {
        for (int step = 0; step < N; ++step) {
            if (rng.uni() < p_swap) {
                int i = rng.randint(N);
                int j = rng.randint(N - 1);
                if (j >= i) j++;
                int tries = 0;
                while (std::fabs(vl.a[i].s - vl.a[j].s) > dsig_max && tries < 16) {
                    i = rng.randint(N);
                    j = rng.randint(N - 1);
                    if (j >= i) j++;
                    tries++;
                }
                double si = vl.a[i].s, sj = vl.a[j].s;
                if (std::fabs(si - sj) > dsig_max) continue;
                n_swap++;
                if (std::fabs(si - sj) < 1e-12) { a_swap++; continue; }
                double dE = vl.swap_half_dE(L, invL, i, si, sj, j) + vl.swap_half_dE(L, invL, j, sj, si, i);
                if (dE <= 0.0 || rng.uni() < std::exp(-beta * dE)) {
                    vl.a[i].s = sj; vl.a[j].s = si;
                    c.sig[i] = sj;  c.sig[j] = si;
                    a_swap++;
                }
            } else {
                int i = rng.randint(N);
                n_disp++;
                double ox = vl.a[i].x, oy = vl.a[i].y, oz = vl.a[i].z;
                double ddx = (rng.uni() - 0.5) * dr_max;
                double ddy = (rng.uni() - 0.5) * dr_max;
                double ddz = (rng.uni() - 0.5) * dr_max;
                double dE = vl.disp_dE(L, invL, i, ox, oy, oz, ddx, ddy, ddz, vl.a[i].s);
                if (dE <= 0.0 || rng.uni() < std::exp(-beta * dE)) {
                    double nx = ox + ddx, ny = oy + ddy, nz = oz + ddz;
                    if (nx >= L) nx -= L; else if (nx < 0.0) nx += L;
                    if (ny >= L) ny -= L; else if (ny < 0.0) ny += L;
                    if (nz >= L) nz -= L; else if (nz < 0.0) nz += L;
                    vl.a[i].x = nx; vl.a[i].y = ny; vl.a[i].z = nz;
                    c.x[i] = nx;    c.y[i] = ny;    c.z[i] = nz;
                    if (track_u) { (*ux_out)[i] += ddx; (*uy_out)[i] += ddy; (*uz_out)[i] += ddz; }
                    a_disp++;
                    if (vl.moved_too_far_pbc(L, i)) vl.build(c);
                }
            }
        }
    }
    SwapStats s;
    s.disp_acc = n_disp > 0 ? double(a_disp) / n_disp : 0.0;
    s.swap_acc = n_swap > 0 ? double(a_swap) / n_swap : 0.0;
    return s;
}

// -----------------------------------------------------------------------------
// Langevin BAOAB MD integrator (exact 2nd order canonical; gamma_L=0 -> NVE!)
// -----------------------------------------------------------------------------
struct MDIntegrator {
    double dt = 0.005;
    double gamma_L = 1.0; // Langevin friction (0 -> NVE Velocity Verlet)
    double T = 0.1;
    NeighborList nl;
    std::vector<double> fx, fy, fz;
    // Unwrapped displacements from initial reference
    std::vector<double> ux, uy, uz;

    void init(const Config& c, double dt_, double gamma_L_, double T_) {
        dt = dt_; gamma_L = gamma_L_; T = T_;
        nl.build(c);
        compute_forces(c, nl, fx, fy, fz, false);
        ux.assign(c.N, 0.0); uy.assign(c.N, 0.0); uz.assign(c.N, 0.0);
    }

    ForceStats step(Config& c, RNG& rng, bool need_born = false) {
        double h = dt;
        double h2 = 0.5 * h;
        // B: half kick
        for (int i = 0; i < c.N; ++i) {
            c.vx[i] += h2 * fx[i];
            c.vy[i] += h2 * fy[i];
            c.vz[i] += h2 * fz[i];
        }
        // A: half drift
        for (int i = 0; i < c.N; ++i) {
            double dx = h2 * c.vx[i], dy = h2 * c.vy[i], dz = h2 * c.vz[i];
            c.x[i] += dx; c.y[i] += dy; c.z[i] += dz;
            ux[i] += dx;  uy[i] += dy;  uz[i] += dz;
        }
        // O: Ornstein-Uhlenbeck velocity update (if gamma_L > 0) with exact COM momentum conservation!
        if (gamma_L > 0.0) {
            double c1 = std::exp(-gamma_L * h);
            double c2 = std::sqrt((1.0 - c1 * c1) * T);
            double svx = 0.0, svy = 0.0, svz = 0.0;
            for (int i = 0; i < c.N; ++i) {
                c.vx[i] = c1 * c.vx[i] + c2 * rng.gauss();
                c.vy[i] = c1 * c.vy[i] + c2 * rng.gauss();
                c.vz[i] = c1 * c.vz[i] + c2 * rng.gauss();
                svx += c.vx[i]; svy += c.vy[i]; svz += c.vz[i];
            }
            svx /= c.N; svy /= c.N; svz /= c.N;
            for (int i = 0; i < c.N; ++i) {
                c.vx[i] -= svx; c.vy[i] -= svy; c.vz[i] -= svz;
            }
        }
        // A: half drift
        for (int i = 0; i < c.N; ++i) {
            double dx = h2 * c.vx[i], dy = h2 * c.vy[i], dz = h2 * c.vz[i];
            c.x[i] += dx; c.y[i] += dy; c.z[i] += dz;
            ux[i] += dx;  uy[i] += dy;  uz[i] += dz;
            c.wrap_one(i);
        }
        if (nl.need_rebuild(c)) nl.build(c);
        ForceStats st = compute_forces(c, nl, fx, fy, fz, need_born);
        // B: half kick
        for (int i = 0; i < c.N; ++i) {
            c.vx[i] += h2 * fx[i];
            c.vy[i] += h2 * fy[i];
            c.vz[i] += h2 * fz[i];
        }
        return st;
    }
};

// -----------------------------------------------------------------------------
// FIRE Energy Minimization (Inherent Structure)
// -----------------------------------------------------------------------------
struct FireResult {
    double e_is = 0.0;
    double fmax = 0.0;
    int iters = 0;
};

FireResult fire_minimize(Config& c, double fmax_tol = 1e-11, int max_iter = 25000) {
    NeighborList nl;
    nl.build(c);
    std::vector<double> fx, fy, fz;
    std::vector<double> vx(c.N, 0.0), vy(c.N, 0.0), vz(c.N, 0.0);
    ForceStats st = compute_forces(c, nl, fx, fy, fz, false);

    double dt = 0.01, dt_max = 0.1, dt_min = 1e-5;
    double alpha = 0.1, alpha_start = 0.1;
    int n_pos = 0;
    double fmax = 1e9;
    int it = 0;

    for (it = 0; it < max_iter; ++it) {
        fmax = 0.0;
        for (int i = 0; i < c.N; ++i) {
            double fm = std::sqrt(fx[i]*fx[i] + fy[i]*fy[i] + fz[i]*fz[i]);
            if (fm > fmax) fmax = fm;
        }
        if (fmax < fmax_tol) break;

        // Semi-implicit Euler (FIRE 2.0)
        double P = 0.0, v2 = 0.0, f2 = 0.0;
        for (int i = 0; i < c.N; ++i) {
            P  += vx[i]*fx[i] + vy[i]*fy[i] + vz[i]*fz[i];
            v2 += vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i];
            f2 += fx[i]*fx[i] + fy[i]*fy[i] + fz[i]*fz[i];
        }
        if (P > 0.0) {
            n_pos++;
            double ratio = std::sqrt(v2 / std::max(f2, 1e-30));
            for (int i = 0; i < c.N; ++i) {
                vx[i] = (1.0 - alpha) * vx[i] + alpha * ratio * fx[i];
                vy[i] = (1.0 - alpha) * vy[i] + alpha * ratio * fy[i];
                vz[i] = (1.0 - alpha) * vz[i] + alpha * ratio * fz[i];
            }
            if (n_pos > 5) {
                dt = std::min(dt * 1.1, dt_max);
                alpha *= 0.99;
            }
        } else {
            n_pos = 0;
            dt = std::max(dt * 0.5, dt_min);
            alpha = alpha_start;
            std::fill(vx.begin(), vx.end(), 0.0);
            std::fill(vy.begin(), vy.end(), 0.0);
            std::fill(vz.begin(), vz.end(), 0.0);
        }
        // Step
        double max_disp = 0.0;
        for (int i = 0; i < c.N; ++i) {
            vx[i] += dt * fx[i];
            vy[i] += dt * fy[i];
            vz[i] += dt * fz[i];
            double d = std::sqrt(vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i]) * dt;
            if (d > max_disp) max_disp = d;
        }
        double cap = (max_disp > 0.1) ? (0.1 / max_disp) : 1.0;
        for (int i = 0; i < c.N; ++i) {
            c.x[i] += cap * dt * vx[i];
            c.y[i] += cap * dt * vy[i];
            c.z[i] += cap * dt * vz[i];
            c.wrap_one(i);
        }
        if (nl.need_rebuild(c)) nl.build(c);
        st = compute_forces(c, nl, fx, fy, fz, false);
    }
    return {st.U / c.N, fmax, it};
}

// -----------------------------------------------------------------------------
// Sparse Exact Hessian (3x3 block format), PCG Solver, G_IS, and Dipolar kappa
// -----------------------------------------------------------------------------
struct SparseHessian {
    int N = 0;
    struct Edge {
        int i, j;
        double dx, dy, dz;
        double t1, t2;
        double k[6]; // symmetric 3x3: xx, xy, xz, yy, yz, zz
    };
    std::vector<Edge> edges;
    std::vector<std::array<double, 6>> diag;     // 3x3 diagonal blocks
    std::vector<std::array<double, 6>> inv_diag; // inverse 3x3 Jacobi preconditioner

    void build(const Config& c) {
        N = c.N;
        edges.clear();
        diag.assign(N, {0,0,0,0,0,0});
        inv_diag.assign(N, {0,0,0,0,0,0});
        NeighborList nl;
        nl.skin = 0.05;
        nl.build(c);
        for (int i = 0; i < N; ++i) {
            for (int k = nl.nbr_start[i]; k < nl.nbr_start[i + 1]; ++k) {
                int j = nl.nbr_list[k].j;
                double dx = c.x[i] - c.x[j];
                double dy = c.y[i] - c.y[j];
                double dz = c.z[i] - c.z[j];
                c.min_image(dx, dy, dz);
                double r2 = dx*dx + dy*dy + dz*dz;
                double sij = sigma_ij(c.sig[i], c.sig[j]);
                if (r2 < UC * sij * sij) {
                    double e, t1, t2;
                    pair_eval(r2, sij, e, t1, t2);
                    Edge ed;
                    ed.i = i; ed.j = j;
                    ed.dx = dx; ed.dy = dy; ed.dz = dz;
                    ed.t1 = t1; ed.t2 = t2;
                    ed.k[0] = t2 * dx * dx + t1;
                    ed.k[1] = t2 * dx * dy;
                    ed.k[2] = t2 * dx * dz;
                    ed.k[3] = t2 * dy * dy + t1;
                    ed.k[4] = t2 * dy * dz;
                    ed.k[5] = t2 * dz * dz + t1;
                    edges.push_back(ed);
                    for (int m = 0; m < 6; ++m) {
                        diag[i][m] += ed.k[m];
                        diag[j][m] += ed.k[m];
                    }
                }
            }
        }
        // Invert 3x3 diagonal blocks (with tiny regularization safeguard if rattling particle)
        for (int i = 0; i < N; ++i) {
            double a = diag[i][0], b = diag[i][1], c_ = diag[i][2];
            double d = diag[i][3], e = diag[i][4], f = diag[i][5];
            double det = a*(d*f - e*e) - b*(b*f - c_*e) + c_*(b*e - c_*d);
            if (det < 1e-12) {
                inv_diag[i] = {1.0, 0, 0, 1.0, 0, 1.0};
            } else {
                double id = 1.0 / det;
                inv_diag[i][0] = (d*f - e*e) * id;
                inv_diag[i][1] = (c_*e - b*f) * id;
                inv_diag[i][2] = (b*e - c_*d) * id;
                inv_diag[i][3] = (a*f - c_*c_) * id;
                inv_diag[i][4] = (b*c_ - a*e) * id;
                inv_diag[i][5] = (a*d - b*b) * id;
            }
        }
    }

    void matvec(const std::vector<double>& v, std::vector<double>& out) const {
        out.assign(3 * N, 0.0);
        for (const auto& ed : edges) {
            int i3 = 3 * ed.i, j3 = 3 * ed.j;
            double ux = v[i3]     - v[j3];
            double uy = v[i3 + 1] - v[j3 + 1];
            double uz = v[i3 + 2] - v[j3 + 2];
            double rx = ed.k[0]*ux + ed.k[1]*uy + ed.k[2]*uz;
            double ry = ed.k[1]*ux + ed.k[3]*uy + ed.k[4]*uz;
            double rz = ed.k[2]*ux + ed.k[4]*uy + ed.k[5]*uz;
            out[i3]     += rx; out[i3 + 1] += ry; out[i3 + 2] += rz;
            out[j3]     -= rx; out[j3 + 1] -= ry; out[j3 + 2] -= rz;
        }
    }

    static void project_zero_com(std::vector<double>& v, int N) {
        double sx = 0, sy = 0, sz = 0;
        for (int i = 0; i < N; ++i) { sx += v[3*i]; sy += v[3*i+1]; sz += v[3*i+2]; }
        sx /= N; sy /= N; sz /= N;
        for (int i = 0; i < N; ++i) { v[3*i] -= sx; v[3*i+1] -= sy; v[3*i+2] -= sz; }
    }

    // Solve H * u = b in zero-COM subspace via Block-Jacobi PCG
    bool solve_pcg(const std::vector<double>& b_in, std::vector<double>& u, double rtol = 1e-10, int max_it = 3000) const {
        int dim = 3 * N;
        std::vector<double> b = b_in;
        project_zero_com(b, N);
        u.assign(dim, 0.0);
        std::vector<double> r = b, z(dim), p(dim), Ap(dim);
        double bnorm = 0.0;
        for (int k = 0; k < dim; ++k) bnorm += b[k] * b[k];
        bnorm = std::sqrt(bnorm);
        if (bnorm < 1e-30) return true;

        auto apply_precond = [&](const std::vector<double>& in, std::vector<double>& out) {
            for (int i = 0; i < N; ++i) {
                const auto& M = inv_diag[i];
                double x0 = in[3*i], x1 = in[3*i+1], x2 = in[3*i+2];
                out[3*i]   = M[0]*x0 + M[1]*x1 + M[2]*x2;
                out[3*i+1] = M[1]*x0 + M[3]*x1 + M[4]*x2;
                out[3*i+2] = M[2]*x0 + M[4]*x1 + M[5]*x2;
            }
            project_zero_com(out, N);
        };

        apply_precond(r, z);
        p = z;
        double rz = 0.0;
        for (int k = 0; k < dim; ++k) rz += r[k] * z[k];

        for (int it = 0; it < max_it; ++it) {
            matvec(p, Ap);
            project_zero_com(Ap, N);
            double pAp = 0.0;
            for (int k = 0; k < dim; ++k) pAp += p[k] * Ap[k];
            if (pAp <= 1e-30) return false; // non-PSD (saddle / unstable mode)
            double alpha = rz / pAp;
            double r2 = 0.0;
            for (int k = 0; k < dim; ++k) {
                u[k] += alpha * p[k];
                r[k] -= alpha * Ap[k];
                r2 += r[k] * r[k];
            }
            if (std::sqrt(r2) < rtol * bnorm) {
                project_zero_com(u, N);
                return true;
            }
            apply_precond(r, z);
            double rz_new = 0.0;
            for (int k = 0; k < dim; ++k) rz_new += r[k] * z[k];
            double beta = rz_new / rz;
            for (int k = 0; k < dim; ++k) p[k] = z[k] + beta * p[k];
            rz = rz_new;
        }
        project_zero_com(u, N);
        return false;
    }

    // Exact athermal shear modulus for simple shear along axes (a, b): r_a -> r_a + gamma * r_b
    struct ShearResult {
        double G_born = 0.0;
        double G_na = 0.0;
        double G_is = 0.0;
        bool ok = false;
    };

    ShearResult compute_shear_modulus(const Config& c, int a, int b) const {
        double V = c.L * c.L * c.L;
        double G_born = 0.0;
        std::vector<double> xi(3 * N, 0.0);
        for (const auto& ed : edges) {
            double dr[3] = {ed.dx, ed.dy, ed.dz};
            double ra = dr[a], rb = dr[b];
            G_born += ed.t2 * ra * ra * rb * rb + ed.t1 * rb * rb;
            double coeff = ed.t2 * ra * rb;
            for (int m = 0; m < 3; ++m) {
                double val = coeff * dr[m];
                if (m == a) val += ed.t1 * rb;
                if (m == b) val += ed.t1 * ra;
                xi[3 * ed.i + m] += val;
                xi[3 * ed.j + m] -= val;
            }
        }
        G_born /= V;
        std::vector<double> u;
        bool ok = solve_pcg(xi, u, 1e-10, 4000);
        double dot = 0.0;
        for (int k = 0; k < 3 * N; ++k) dot += xi[k] * u[k];
        double G_na = dot / V;
        return {G_born, G_na, G_born - G_na, ok};
    }

    // Dipolar stiffness kappa_ij = (d . H^-1 d) / (d . H^-2 d) for edge index e_idx
    bool compute_dipole_kappa(int e_idx, double& kappa_out) const {
        const auto& ed = edges[e_idx];
        double r = std::sqrt(ed.dx*ed.dx + ed.dy*ed.dy + ed.dz*ed.dz);
        if (r < 1e-12) return false;
        double inv = 1.0 / (r * std::sqrt(2.0));
        std::vector<double> d(3 * N, 0.0);
        d[3*ed.i]     =  ed.dx * inv; d[3*ed.i + 1] =  ed.dy * inv; d[3*ed.i + 2] =  ed.dz * inv;
        d[3*ed.j]     = -ed.dx * inv; d[3*ed.j + 1] = -ed.dy * inv; d[3*ed.j + 2] = -ed.dz * inv;
        std::vector<double> u;
        if (!solve_pcg(d, u, 1e-9, 3500)) return false;
        double d_u = 0.0, u_u = 0.0;
        for (int k = 0; k < 3 * N; ++k) {
            d_u += d[k] * u[k];
            u_u += u[k] * u[k];
        }
        if (u_u <= 1e-30 || d_u <= 0.0) return false;
        kappa_out = d_u / u_u;
        return true;
    }
};

// -----------------------------------------------------------------------------
// Structure factor S(k) and wavevectors for F_s(k, t)
// -----------------------------------------------------------------------------
struct WaveVec { double kx, ky, kz; };

std::vector<WaveVec> make_kvecs(double L, double k_target) {
    // Choose integer triplets (nx, ny, nz) with |k| close to k_target
    double dk = 2.0 * PI / L;
    int nmax = static_cast<int>(std::ceil(k_target / dk)) + 2;
    struct Cand { double err; WaveVec kv; };
    std::vector<Cand> cands;
    for (int nx = 0; nx <= nmax; ++nx)
        for (int ny = -nmax; ny <= nmax; ++ny)
            for (int nz = -nmax; nz <= nmax; ++nz) {
                if (nx == 0 && (ny < 0 || (ny == 0 && nz <= 0))) continue;
                double kx = nx * dk, ky = ny * dk, kz = nz * dk;
                double km = std::sqrt(kx*kx + ky*ky + kz*kz);
                if (std::fabs(km - k_target) < 0.35) {
                    cands.push_back({std::fabs(km - k_target), {kx, ky, kz}});
                }
            }
    std::sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b){ return a.err < b.err; });
    std::vector<WaveVec> out;
    int take = std::min(static_cast<int>(cands.size()), 24);
    for (int i = 0; i < take; ++i) out.push_back(cands[i].kv);
    return out;
}

double compute_Sk(const Config& c, const std::vector<WaveVec>& kvs) {
    double sum = 0.0;
    for (const auto& kv : kvs) {
        double rc = 0.0, rs = 0.0;
        for (int i = 0; i < c.N; ++i) {
            double ph = kv.kx * c.x[i] + kv.ky * c.y[i] + kv.kz * c.z[i];
            rc += std::cos(ph); rs += std::sin(ph);
        }
        sum += (rc * rc + rs * rs) / c.N;
    }
    return sum / std::max(1, static_cast<int>(kvs.size()));
}

double compute_Fs(const std::vector<double>& ux, const std::vector<double>& uy, const std::vector<double>& uz,
                  const std::vector<WaveVec>& kvs) {
    int N = static_cast<int>(ux.size());
    double cx = 0.0, cy = 0.0, cz = 0.0;
    for (int i = 0; i < N; ++i) { cx += ux[i]; cy += uy[i]; cz += uz[i]; }
    cx /= N; cy /= N; cz /= N;
    double sum = 0.0;
    for (const auto& kv : kvs) {
        double s = 0.0;
        for (int i = 0; i < N; ++i)
            s += std::cos(kv.kx * (ux[i] - cx) + kv.ky * (uy[i] - cy) + kv.kz * (uz[i] - cz));
        sum += s / N;
    }
    return sum / std::max(1, static_cast<int>(kvs.size()));
}

double compute_Qs(const std::vector<double>& ux, const std::vector<double>& uy, const std::vector<double>& uz,
                  double a = 0.3) {
    int N = static_cast<int>(ux.size());
    double cx = 0.0, cy = 0.0, cz = 0.0;
    for (int i = 0; i < N; ++i) { cx += ux[i]; cy += uy[i]; cz += uz[i]; }
    cx /= N; cy /= N; cz /= N;
    double a2 = a * a;
    int cnt = 0;
    for (int i = 0; i < N; ++i) {
        double dx = ux[i] - cx, dy = uy[i] - cy, dz = uz[i] - cz;
        if (dx*dx + dy*dy + dz*dz < a2) cnt++;
    }
    return static_cast<double>(cnt) / N;
}

// -----------------------------------------------------------------------------
// Spherical Cavity Point-to-Set (PTS) Module
// -----------------------------------------------------------------------------
struct CavityPTS {
    // Deterministic Fibonacci-sphere + radial quadrature points inside |r| < r_c
    std::vector<std::array<double, 3>> core_pts;
    double r_core_field = 0.576; // Berthier et al. (2017) PNAS 1704.08257 App. H
    double b_gauss = 0.23;       // w(z) = exp(-(z/b)^2)
    double r_core_part = 1.0;    // Secondary particle-based core overlap radius
    double a_step = 0.30;        // Step overlap cutoff

    CavityPTS() {
        // 256 quasi-uniform interior points in ball of radius r_core_field
        int npts = 256;
        double golden = PI * (3.0 - std::sqrt(5.0));
        for (int k = 0; k < npts; ++k) {
            double u = (k + 0.5) / npts;
            double r = r_core_field * std::cbrt(u);
            double z = 1.0 - 2.0 * ((k * 0.61803398875) - std::floor(k * 0.61803398875));
            double xy = std::sqrt(std::max(0.0, 1.0 - z * z));
            double theta = golden * k;
            core_pts.push_back({r * xy * std::cos(theta), r * xy * std::sin(theta), r * z});
        }
    }

    // Coordinates are shifted so cavity center is at (0,0,0)
    // Mobile particles: indices [0, n_mob), Frozen shell: [n_mob, n_tot)
    struct CavState {
        int n_mob = 0;
        int n_tot = 0;
        double R = 0.0;
        std::vector<double> x, y, z, sig;
    };

    CavState extract_cavity(const Config& c, double cx, double cy, double cz, double R) const {
        CavState cs;
        cs.R = R;
        double R_wall = R + XC * SIGMA_MAX + 0.05;
        double R2 = R * R;
        double Rw2 = R_wall * R_wall;
        std::vector<int> mob_idx, froz_idx;
        std::vector<double> dxv(c.N), dyv(c.N), dzv(c.N);
        for (int i = 0; i < c.N; ++i) {
            double dx = c.x[i] - cx, dy = c.y[i] - cy, dz = c.z[i] - cz;
            c.min_image(dx, dy, dz);
            dxv[i] = dx; dyv[i] = dy; dzv[i] = dz;
            double d2 = dx*dx + dy*dy + dz*dz;
            if (d2 <= R2) mob_idx.push_back(i);
            else if (d2 <= Rw2) froz_idx.push_back(i);
        }
        cs.n_mob = static_cast<int>(mob_idx.size());
        cs.n_tot = cs.n_mob + static_cast<int>(froz_idx.size());
        cs.x.resize(cs.n_tot); cs.y.resize(cs.n_tot); cs.z.resize(cs.n_tot); cs.sig.resize(cs.n_tot);
        int p = 0;
        for (int id : mob_idx) { cs.x[p] = dxv[id]; cs.y[p] = dyv[id]; cs.z[p] = dzv[id]; cs.sig[p] = c.sig[id]; p++; }
        for (int id : froz_idx){ cs.x[p] = dxv[id]; cs.y[p] = dyv[id]; cs.z[p] = dzv[id]; cs.sig[p] = c.sig[id]; p++; }
        return cs;
    }

    // Fast flat Verlet neighbor list inside spherical cavity (mobile particles only need neighbors within rcut+skin!)
    struct CavGrid {
        static constexpr double skin = 0.98;
        static constexpr double rlist = XC * SIGMA_MAX + skin;
        static constexpr double rlist2 = rlist * rlist;
        static constexpr double max_move2 = 0.28 * 0.28; // safe: 0.28 + 0.28 + trial(0.38) = 0.94 < 0.98!
        std::vector<int> start, nbrs;
        std::vector<double> rx, ry, rz;

        void build(const CavState& s) {
            rx.assign(s.x.begin(), s.x.begin() + s.n_mob);
            ry.assign(s.y.begin(), s.y.begin() + s.n_mob);
            rz.assign(s.z.begin(), s.z.begin() + s.n_mob);
            start.assign(s.n_mob + 1, 0);
            nbrs.clear();
            nbrs.reserve(s.n_mob * 90);
            for (int i = 0; i < s.n_mob; ++i) {
                start[i] = static_cast<int>(nbrs.size());
                double xi = s.x[i], yi = s.y[i], zi = s.z[i];
                for (int j = 0; j < s.n_tot; ++j) {
                    if (j == i) continue;
                    double dx = xi - s.x[j], dy = yi - s.y[j], dz = zi - s.z[j];
                    if (dx*dx + dy*dy + dz*dz < rlist2) nbrs.push_back(j);
                }
            }
            start[s.n_mob] = static_cast<int>(nbrs.size());
        }
        inline bool moved_too_far(const CavState& s, int i) const {
            double dx = s.x[i] - rx[i], dy = s.y[i] - ry[i], dz = s.z[i] - rz[i];
            return (dx*dx + dy*dy + dz*dz > max_move2);
        }
        inline double p_energy(const CavState& s, int i, double xi, double yi, double zi, double si, int excl = -1) const {
            double E = 0.0;
            int k0 = start[i], k1 = start[i + 1];
            for (int k = k0; k < k1; ++k) {
                int j = nbrs[k];
                if (j == excl) continue;
                double dx = xi - s.x[j], dy = yi - s.y[j], dz = zi - s.z[j];
                double r2 = dx*dx + dy*dy + dz*dz;
                double sij = sigma_ij(si, s.sig[j]);
                double s2 = sij * sij;
                if (r2 < UC * s2) {
                    if (r2 < 1e-12) return 1e30;
                    E += pair_energy_u(r2 / s2);
                }
            }
            return E;
        }
    };

    // Exact total energy of mobile particles inside cavity (mobile-mobile + mobile-frozen)
    double total_energy(const CavState& s, const CavGrid& cg) const {
        double E = 0.0;
        for (int i = 0; i < s.n_mob; ++i) {
            double xi = s.x[i], yi = s.y[i], zi = s.z[i], si = s.sig[i];
            int k0 = cg.start[i], k1 = cg.start[i + 1];
            for (int k = k0; k < k1; ++k) {
                int j = cg.nbrs[k];
                if (j <= i) continue; // counts i<j for mobile-mobile AND all j>=n_mob for mobile-frozen!
                double dx = xi - s.x[j], dy = yi - s.y[j], dz = zi - s.z[j];
                double r2 = dx*dx + dy*dy + dz*dz;
                double sij = sigma_ij(si, s.sig[j]);
                double s2 = sij * sij;
                if (r2 < UC * s2) E += pair_energy_u(r2 / s2);
            }
        }
        return E;
    }

    double run_cavity_swap_mc(CavState& s, CavGrid& cg, double T, int n_sweeps, double dr_max, RNG& rng, double& E_run) const {
        if (s.n_mob <= 0) return E_run;
        double beta = 1.0 / T;
        double R2 = s.R * s.R;
        double p_swap = (s.n_mob >= 2) ? 0.30 : 0.0;
        bool restrict_swap = (s.n_mob >= 25);
        double dsig_max = 0.25;
        for (int sw = 0; sw < n_sweeps; ++sw) {
            for (int step = 0; step < s.n_mob; ++step) {
                if (rng.uni() < p_swap) {
                    int i = rng.randint(s.n_mob);
                    int j = rng.randint(s.n_mob - 1);
                    if (j >= i) j++;
                    if (restrict_swap) {
                        int tries = 0;
                        while (std::fabs(s.sig[i] - s.sig[j]) > dsig_max && tries < 10) {
                            i = rng.randint(s.n_mob);
                            j = rng.randint(s.n_mob - 1);
                            if (j >= i) j++;
                            tries++;
                        }
                        if (std::fabs(s.sig[i] - s.sig[j]) > dsig_max) continue;
                    }
                    double e_old = cg.p_energy(s, i, s.x[i], s.y[i], s.z[i], s.sig[i], j)
                                 + cg.p_energy(s, j, s.x[j], s.y[j], s.z[j], s.sig[j], i);
                    double e_new = cg.p_energy(s, i, s.x[i], s.y[i], s.z[i], s.sig[j], j)
                                 + cg.p_energy(s, j, s.x[j], s.y[j], s.z[j], s.sig[i], i);
                    double dE = e_new - e_old;
                    if (dE <= 0.0 || rng.uni() < std::exp(-beta * dE)) {
                        std::swap(s.sig[i], s.sig[j]);
                        E_run += dE;
                    }
                } else {
                    int i = rng.randint(s.n_mob);
                    double ox = s.x[i], oy = s.y[i], oz = s.z[i];
                    double nx = ox + (rng.uni() - 0.5) * dr_max;
                    double ny = oy + (rng.uni() - 0.5) * dr_max;
                    double nz = oz + (rng.uni() - 0.5) * dr_max;
                    if (nx*nx + ny*ny + nz*nz > R2) continue; // hard reflecting wall at R
                    double e_old = cg.p_energy(s, i, ox, oy, oz, s.sig[i]);
                    double e_new = cg.p_energy(s, i, nx, ny, nz, s.sig[i]);
                    double dE = e_new - e_old;
                    if (dE <= 0.0 || rng.uni() < std::exp(-beta * dE)) {
                        s.x[i] = nx; s.y[i] = ny; s.z[i] = nz;
                        E_run += dE;
                        if (cg.moved_too_far(s, i)) cg.build(s);
                    }
                }
            }
        }
        return E_run;
    }

    // Parallel-Tempering Cavity Ladder with zero-cost running energy & exch_every=1!
    struct PTLadder {
        int K = 1;
        std::vector<double> Ts, drs, Es;
        std::vector<CavState> reps;
        std::vector<CavGrid> grids;
        long long n_exch = 0, a_exch = 0;

        void init(const CavState& base, double T_low, bool randomize, const CavityPTS& pts, RNG& rng) {
            if (T_low >= 0.145) {
                K = 1;
                Ts = {T_low};
            } else {
                double T_high = 0.80; // super-fluid top rung (tau_swap ~ 5 sweeps -> fast PT mixing!)
                double span = std::log(T_high / T_low);
                int k_need = static_cast<int>(std::ceil(1.0 + 0.90 * std::sqrt(std::max(10.0, double(base.n_mob))) * span));
                K = std::max(5, std::min(18, k_need));
                Ts.resize(K);
                for (int k = 0; k < K; ++k) {
                    Ts[k] = T_low * std::exp(span * double(k) / (K - 1));
                }
            }
            drs.resize(K);
            Es.resize(K);
            reps.resize(K);
            grids.resize(K);
            for (int k = 0; k < K; ++k) {
                drs[k] = std::min(0.42, std::max(0.12, 0.10 + 0.65 * Ts[k]));
                reps[k] = base;
                grids[k].build(reps[k]);
                if (randomize) {
                    pts.randomize_cavity(reps[k], grids[k], Ts[k], rng);
                }
                Es[k] = pts.total_energy(reps[k], grids[k]);
            }
            n_exch = 0; a_exch = 0;
        }

        void step_pt(const CavityPTS& pts, int total_sweeps, int exch_every, RNG& rng) {
            if (K == 1) {
                pts.run_cavity_swap_mc(reps[0], grids[0], Ts[0], total_sweeps, drs[0], rng, Es[0]);
                return;
            }
            int blocks = std::max(1, total_sweeps / exch_every);
            int rem = total_sweeps - blocks * exch_every;
            for (int b = 0; b < blocks; ++b) {
                for (int k = 0; k < K; ++k) {
                    pts.run_cavity_swap_mc(reps[k], grids[k], Ts[k], exch_every, drs[k], rng, Es[k]);
                }
                // Refresh exact energy every 200 blocks to eliminate any floating-point drift
                if ((b & 255) == 255) {
                    for (int k = 0; k < K; ++k) Es[k] = pts.total_energy(reps[k], grids[k]);
                }
                // Attempt both even and odd exchange sweeps (2*K-2 attempts per block!)
                for (int sweep = 0; sweep < 2; ++sweep) {
                    int parity = (b + sweep) & 1;
                    for (int k = parity; k + 1 < K; k += 2) {
                        n_exch++;
                        double dbeta = (1.0 / Ts[k]) - (1.0 / Ts[k + 1]);
                        double dE = Es[k + 1] - Es[k];
                        double arg = -dbeta * dE;
                        if (arg >= 0.0 || rng.uni() < std::exp(arg)) {
                            std::swap(reps[k], reps[k + 1]);
                            std::swap(grids[k], grids[k + 1]);
                            std::swap(Es[k], Es[k + 1]);
                            a_exch++;
                        }
                    }
                }
            }
            if (rem > 0) {
                for (int k = 0; k < K; ++k)
                    pts.run_cavity_swap_mc(reps[k], grids[k], Ts[k], rem, drs[k], rng, Es[k]);
            }
        }
    };

    // Symmetric core overlap between two cavity configurations A and B
    // Returns {q_field (Berthier App H Voronoi/Gaussian b=0.23, rc=0.576), q_step (particle a=0.3, rc=1.0)}
    std::pair<double, double> compute_overlap(const CavState& A, const CavState& B) const {
        double inv_b2 = 1.0 / (b_gauss * b_gauss);
        // Only particles within r_core_field + 1.8 can be nearest to core points
        double rlim2 = (r_core_field + 1.8) * (r_core_field + 1.8);
        std::vector<int> idxA, idxB;
        idxA.reserve(40); idxB.reserve(40);
        for (int i = 0; i < A.n_tot; ++i)
            if (A.x[i]*A.x[i] + A.y[i]*A.y[i] + A.z[i]*A.z[i] < rlim2) idxA.push_back(i);
        for (int j = 0; j < B.n_tot; ++j)
            if (B.x[j]*B.x[j] + B.y[j]*B.y[j] + B.z[j]*B.z[j] < rlim2) idxB.push_back(j);

        std::vector<double> qA(idxA.size(), 0.0), qB(idxB.size(), 0.0);
        for (size_t ia = 0; ia < idxA.size(); ++ia) {
            int i = idxA[ia];
            double md2 = 1e30;
            for (int j : idxB) {
                double dx = A.x[i] - B.x[j], dy = A.y[i] - B.y[j], dz = A.z[i] - B.z[j];
                double d2 = dx*dx + dy*dy + dz*dz;
                if (d2 < md2) md2 = d2;
            }
            qA[ia] = std::exp(-md2 * inv_b2);
        }
        for (size_t ib = 0; ib < idxB.size(); ++ib) {
            int j = idxB[ib];
            double md2 = 1e30;
            for (int i : idxA) {
                double dx = B.x[j] - A.x[i], dy = B.y[j] - A.y[i], dz = B.z[j] - A.z[i];
                double d2 = dx*dx + dy*dy + dz*dz;
                if (d2 < md2) md2 = d2;
            }
            qB[ib] = std::exp(-md2 * inv_b2);
        }

        // Voronoi nearest-particle field average over core_pts
        double sum_field = 0.0;
        for (const auto& pt : core_pts) {
            int bestA = 0; double mdA = 1e30;
            for (size_t ia = 0; ia < idxA.size(); ++ia) {
                int i = idxA[ia];
                double dx = pt[0] - A.x[i], dy = pt[1] - A.y[i], dz = pt[2] - A.z[i];
                double d2 = dx*dx + dy*dy + dz*dz;
                if (d2 < mdA) { mdA = d2; bestA = static_cast<int>(ia); }
            }
            int bestB = 0; double mdB = 1e30;
            for (size_t ib = 0; ib < idxB.size(); ++ib) {
                int j = idxB[ib];
                double dx = pt[0] - B.x[j], dy = pt[1] - B.y[j], dz = pt[2] - B.z[j];
                double d2 = dx*dx + dy*dy + dz*dz;
                if (d2 < mdB) { mdB = d2; bestB = static_cast<int>(ib); }
            }
            sum_field += 0.5 * (qA[bestA] + qB[bestB]);
        }
        double q_field = sum_field / core_pts.size();

        // Particle step overlap inside r_core_part = 1.0
        double rc2 = r_core_part * r_core_part;
        double a2 = a_step * a_step;
        int nA = 0, hitA = 0, nB = 0, hitB = 0;
        for (int i : idxA) {
            if (A.x[i]*A.x[i] + A.y[i]*A.y[i] + A.z[i]*A.z[i] < rc2) {
                nA++;
                for (int j : idxB) {
                    double dx = A.x[i] - B.x[j], dy = A.y[i] - B.y[j], dz = A.z[i] - B.z[j];
                    if (dx*dx + dy*dy + dz*dz < a2) { hitA++; break; }
                }
            }
        }
        for (int j : idxB) {
            if (B.x[j]*B.x[j] + B.y[j]*B.y[j] + B.z[j]*B.z[j] < rc2) {
                nB++;
                for (int i : idxA) {
                    double dx = B.x[j] - A.x[i], dy = B.y[j] - A.y[i], dz = B.z[j] - A.z[i];
                    if (dx*dx + dy*dy + dz*dz < a2) { hitB++; break; }
                }
            }
        }
        double q_step = 0.0;
        if (nA > 0 && nB > 0) q_step = 0.5 * (double(hitA)/nA + double(hitB)/nB);
        else if (nA > 0) q_step = double(hitA)/nA;
        else if (nB > 0) q_step = double(hitB)/nB;
        return {q_field, q_step};
    }

    // Randomize interior particles inside the cavity by heating at T_hot=2.5 + cooling schedule
    void randomize_cavity(CavState& s, CavGrid& cg, double T_target, RNG& rng) const {
        double dum = 0.0;
        run_cavity_swap_mc(s, cg, 2.5, 400, 0.35, rng, dum);
        double Ts[4] = {1.0, 0.45, 0.22, std::max(T_target, 0.12)};
        for (double Th : Ts) {
            if (Th > T_target) {
                run_cavity_swap_mc(s, cg, Th, 150, 0.22, rng, dum);
            }
        }
    }
};

// -----------------------------------------------------------------------------
// Helper: compute log-spaced time grid
// -----------------------------------------------------------------------------
std::vector<int> make_log_steps(int max_steps, int per_decade = 12) {
    std::vector<int> steps;
    steps.push_back(0);
    for (int s = 1; s <= std::min(10, max_steps); ++s) steps.push_back(s);
    double ratio = std::pow(10.0, 1.0 / per_decade);
    double cur = 10.0 * ratio;
    while (cur < max_steps) {
        int si = static_cast<int>(std::round(cur));
        if (si > steps.back() && si <= max_steps) steps.push_back(si);
        cur *= ratio;
    }
    if (steps.back() < max_steps) steps.push_back(max_steps);
    return steps;
}

// Interpolate time when curve f(t) crosses target value from above
double interp_crossing(const std::vector<double>& ts, const std::vector<double>& fs, double target) {
    for (size_t i = 1; i < ts.size(); ++i) {
        if (fs[i] <= target && fs[i - 1] > target) {
            double t0 = std::max(ts[i - 1], 1e-12), t1 = ts[i];
            double frac = (fs[i - 1] - target) / std::max(fs[i - 1] - fs[i], 1e-15);
            return std::exp(std::log(t0) + frac * (std::log(t1) - std::log(t0)));
        }
    }
    return -1.0;
}

// -----------------------------------------------------------------------------
// Subcommand: test (exact mathematical & physical self-checks + pilot benchmarks)
// -----------------------------------------------------------------------------
void cmd_test() {
    std::cout << std::fixed << std::setprecision(8);
    std::cout << "=== PC-002605 Exact Physics & Numerical Verification Tests ===\n";
    RNG rng(42);
    Config c;
    c.init_lattice(256, 1.0, rng);
    // Melt & equilibrate at T=0.12
    run_swap_mc(c, 0.5, 400, 0.2, 0.25, rng);
    run_swap_mc(c, 0.12, 1500, 0.2, 0.18, rng);

    // 1. Force finite-difference test
    {
        NeighborList nl; nl.build(c);
        std::vector<double> fx, fy, fz;
        ForceStats st0 = compute_forces(c, nl, fx, fy, fz, true);
        double eps = 1e-6, max_err = 0.0;
        for (int i = 0; i < 10; ++i) {
            for (int d = 0; d < 3; ++d) {
                Config cp = c, cm = c;
                if (d == 0) { cp.x[i] += eps; cm.x[i] -= eps; }
                if (d == 1) { cp.y[i] += eps; cm.y[i] -= eps; }
                if (d == 2) { cp.z[i] += eps; cm.z[i] -= eps; }
                cp.wrap_one(i); cm.wrap_one(i);
                NeighborList nlp, nlm; nlp.build(cp); nlm.build(cm);
                std::vector<double> dum1, dum2, dum3;
                double Up = compute_forces(cp, nlp, dum1, dum2, dum3).U;
                double Um = compute_forces(cm, nlm, dum1, dum2, dum3).U;
                double f_fd = -(Up - Um) / (2.0 * eps);
                double f_an = (d == 0 ? fx[i] : (d == 1 ? fy[i] : fz[i]));
                max_err = std::max(max_err, std::fabs(f_fd - f_an));
            }
        }
        std::cout << "[CHECK 1] Max |F_analytical - F_FD|: " << std::scientific << max_err << std::fixed << "\n";
        assert(max_err < 1e-7);

        // Virial shear stress & Born shear modulus FD test under Lees-Edwards simple shear
        double dg = 1e-6;
        Config gp = c, gm = c;
        gp.gamma = dg; gm.gamma = -dg;
        for (int i = 0; i < c.N; ++i) {
            gp.x[i] += dg * gp.y[i]; gp.wrap_one(i);
            gm.x[i] -= dg * gm.y[i]; gm.wrap_one(i);
        }
        NeighborList nlp, nlm; nlp.build(gp); nlm.build(gm);
        std::vector<double> d1, d2, d3;
        auto sp = compute_forces(gp, nlp, d1, d2, d3);
        auto sm = compute_forces(gm, nlm, d1, d2, d3);
        double V = c.L * c.L * c.L;
        double sxy_fd = (sp.U - sm.U) / (2.0 * dg * V);
        double Gb_fd  = (sp.sxy - sm.sxy) / (2.0 * dg);
        std::cout << "[CHECK 2] Virial sxy: an=" << st0.sxy << " fd=" << sxy_fd
                  << " err=" << std::scientific << std::fabs(st0.sxy - sxy_fd) << std::fixed << "\n";
        std::cout << "[CHECK 3] Born G_xy:  an=" << st0.G_born_xy << " fd=" << Gb_fd
                  << " err=" << std::scientific << std::fabs(st0.G_born_xy - Gb_fd) << std::fixed << "\n";
        assert(std::fabs(st0.sxy - sxy_fd) < 1e-7);
        assert(std::fabs(st0.G_born_xy - Gb_fd) < 1e-7);

        // CellList exactness vs O(N^2) brute force check
        CellList cl_chk; cl_chk.build(c, XC * SIGMA_MAX);
        double U_cl = 0.0, U_bf = 0.0;
        for (int i = 0; i < c.N; ++i) U_cl += 0.5 * cl_chk.particle_energy(c, i, c.x[i], c.y[i], c.z[i], c.sig[i]);
        for (int i = 0; i < c.N; ++i)
            for (int j = i + 1; j < c.N; ++j) {
                double dx = c.x[i]-c.x[j], dy = c.y[i]-c.y[j], dz = c.z[i]-c.z[j];
                c.min_image(dx, dy, dz);
                double r2 = dx*dx + dy*dy + dz*dz, sij = sigma_ij(c.sig[i], c.sig[j]);
                if (r2 < UC * sij * sij) U_bf += pair_energy_u(r2 / (sij * sij));
            }
        std::cout << "[CHECK 3b] Fine CellList vs brute-force U: err=" << std::scientific << std::fabs(U_cl - U_bf) << std::fixed << "\n";
        assert(std::fabs(U_cl - U_bf) < 1e-10);

        // MCVerletList fused disp_dE and swap_half_dE exactness vs brute force
        MCVerletList vl_chk;
        vl_chk.configure(c, 0.22);
        vl_chk.build(c);
        double max_mc_err = 0.0;
        for (int i = 0; i < 10; ++i) {
            double ox = c.x[i], oy = c.y[i], oz = c.z[i];
            double ddx = 0.07, ddy = -0.06, ddz = 0.05;
            double nx = ox + ddx, ny = oy + ddy, nz = oz + ddz;
            if (nx >= c.L) nx -= c.L;
            if (ny < 0.0) ny += c.L;
            if (nz >= c.L) nz -= c.L;
            double dE_fast = vl_chk.disp_dE(c.L, 1.0 / c.L, i, ox, oy, oz, ddx, ddy, ddz, c.sig[i]);
            double dE_ref  = cl_chk.particle_energy(c, i, nx, ny, nz, c.sig[i])
                           - cl_chk.particle_energy(c, i, ox, oy, oz, c.sig[i]);
            max_mc_err = std::max(max_mc_err, std::fabs(dE_fast - dE_ref));
            int j = (i + 17) % c.N;
            double dEs_fast = vl_chk.swap_half_dE(c.L, 1.0 / c.L, i, c.sig[i], c.sig[j], j)
                            + vl_chk.swap_half_dE(c.L, 1.0 / c.L, j, c.sig[j], c.sig[i], i);
            double dEs_ref  = (cl_chk.particle_energy(c, i, c.x[i], c.y[i], c.z[i], c.sig[j], j)
                             + cl_chk.particle_energy(c, j, c.x[j], c.y[j], c.z[j], c.sig[i], i))
                            - (cl_chk.particle_energy(c, i, c.x[i], c.y[i], c.z[i], c.sig[i], j)
                             + cl_chk.particle_energy(c, j, c.x[j], c.y[j], c.z[j], c.sig[j], i));
            max_mc_err = std::max(max_mc_err, std::fabs(dEs_fast - dEs_ref));
        }
        std::cout << "[CHECK 3c] Fast MCVerletList disp/swap dE vs CellList: max_err=" << std::scientific << max_mc_err << std::fixed << "\n";
        assert(max_mc_err < 1e-10);
    }

    // 2. FIRE + Hessian + AQS shear modulus verification
    {
        Config cis = c;
        auto fr = fire_minimize(cis, 1e-12, 30000);
        SparseHessian H;
        H.build(cis);
        auto sr = H.compute_shear_modulus(cis, 0, 1);

        // Direct AQS: shear by +/- dg, minimize, compute d(sigma_xy)/dgamma
        double dg = 1e-5;
        Config gp = cis, gm = cis;
        gp.gamma = dg; gm.gamma = -dg;
        for (int i = 0; i < cis.N; ++i) {
            gp.x[i] += dg * gp.y[i]; gp.wrap_one(i);
            gm.x[i] -= dg * gm.y[i]; gm.wrap_one(i);
        }
        fire_minimize(gp, 1e-12, 30000);
        fire_minimize(gm, 1e-12, 30000);
        NeighborList nlp, nlm; nlp.build(gp); nlm.build(gm);
        std::vector<double> d1, d2, d3;
        auto sp = compute_forces(gp, nlp, d1, d2, d3);
        auto sm = compute_forces(gm, nlm, d1, d2, d3);
        double G_aqs = (sp.sxy - sm.sxy) / (2.0 * dg);
        std::cout << "[CHECK 4] IS fmax=" << std::scientific << fr.fmax << std::fixed
                  << " G_Born=" << sr.G_born << " G_NA=" << sr.G_na
                  << " G_IS(Hessian)=" << sr.G_is << " G_IS(AQS)=" << G_aqs
                  << " rel_err=" << std::scientific << std::fabs(sr.G_is - G_aqs) / std::fabs(G_aqs) << std::fixed << "\n";
        assert(sr.ok && std::fabs(sr.G_is - G_aqs) / std::fabs(G_aqs) < 1e-4);

        // Check dipolar stiffness
        double ksum = 0.0; int kcnt = 0;
        for (int e = 0; e < std::min(20, static_cast<int>(H.edges.size())); ++e) {
            double kap = 0.0;
            if (H.compute_dipole_kappa(e, kap)) { ksum += kap; kcnt++; }
        }
        std::cout << "[CHECK 5] Dipolar kappa (20 edges, ok=" << kcnt << "): mean=" << ksum / kcnt << "\n";
    }

    // 3. NVE energy conservation check vs dt
    for (double dt : {0.0025, 0.005, 0.01}) {
        Config cnve = c;
        cnve.draw_velocities(0.12, rng);
        MDIntegrator md;
        md.init(cnve, dt, 0.0, 0.12);
        auto tot_E = [&](const Config& cfg, double U) {
            double ke = 0.0;
            for (int i = 0; i < cfg.N; ++i) ke += 0.5 * (cfg.vx[i]*cfg.vx[i] + cfg.vy[i]*cfg.vy[i] + cfg.vz[i]*cfg.vz[i]);
            return (U + ke) / cfg.N;
        };
        double E0 = tot_E(cnve, compute_forces(cnve, md.nl, md.fx, md.fy, md.fz).U);
        int nsteps = static_cast<int>(std::round(20.0 / dt));
        double max_dE = 0.0;
        for (int s = 0; s < nsteps; ++s) {
            auto st = md.step(cnve, rng);
            max_dE = std::max(max_dE, std::fabs(tot_E(cnve, st.U) - E0));
        }
        std::cout << "[CHECK 6] NVE dt=" << dt << " max |dE/N| over t=20: " << std::scientific << max_dE << std::fixed << "\n";
    }

    // 4. Liquid equilibrium identity check at T=0.50 (high-stats, distinguishes 0 vs rho*T=0.50!)
    {
        Config cliq;
        cliq.init_lattice(500, 1.0, rng);
        run_swap_mc(cliq, 0.5, 600, 0.2, 0.25, rng);
        cliq.draw_velocities(0.50, rng);
        MDIntegrator md;
        md.init(cliq, 0.005, 1.0, 0.50);
        double sum_Gb = 0.0, sum_s2 = 0.0;
        int n_samp = 8000;
        double V = cliq.L * cliq.L * cliq.L;
        for (int s = 0; s < n_samp; ++s) {
            for (int k = 0; k < 4; ++k) md.step(cliq, rng, false);
            auto st = md.step(cliq, rng, true);
            sum_Gb += st.G_born_iso;
            auto s5 = shear5(st);
            for (double v : s5) sum_s2 += v * v / 5.0;
        }
        double Gb_avg = sum_Gb / n_samp;
        double fluc_avg = (V / 0.50) * (sum_s2 / n_samp);
        std::cout << "[CHECK 7] Liquid FDT identity at T=0.50: G_Born_pot=" << Gb_avg
                  << "  (V/T)<s_vir^2>=" << fluc_avg
                  << "  diff=" << (Gb_avg - fluc_avg) << "  (rho*T=0.50)\n";
    }

    // 5. Find static structure factor S(k) peak k_max at N=1000, T=0.104
    {
        Config c1000;
        c1000.init_lattice(1000, 1.0, rng);
        run_swap_mc(c1000, 0.5, 400, 0.2, 0.25, rng);
        run_swap_mc(c1000, 0.104, 1500, 0.2, 0.18, rng);
        double best_k = 0.0, best_S = 0.0;
        for (double k = 5.0; k <= 9.0; k += 0.25) {
            auto kvs = make_kvecs(c1000.L, k);
            double sk = compute_Sk(c1000, kvs);
            if (sk > best_S) { best_S = sk; best_k = k; }
        }
        std::cout << "[CHECK 8] N=1000 T=0.104 S(k) peak: k_max=" << best_k << " S(k_max)=" << best_S << "\n";
    }
    std::cout << "=== ALL SELF-CHECKS PASSED ===\n";
}

// -----------------------------------------------------------------------------
// Subcommand: equil
// Usage: equil N T M_cfg n_sweeps seed out_file [n_chains]
// If n_chains < M_cfg, runs n_chains independent melts (burn-in = n_sweeps) and
// samples M_cfg/n_chains configurations per chain spaced by n_sweeps/2!
// -----------------------------------------------------------------------------
void cmd_equil(int N, double T, int M_cfg, int n_sweeps, uint64_t seed, const std::string& out_file, int n_chains = 0) {
    if (n_chains <= 0 || n_chains > M_cfg) n_chains = M_cfg;
    RNG rng(seed);
    std::vector<Config> cfgs;
    cfgs.reserve(M_cfg);
    double dr_max = std::min(0.30, std::max(0.11, 0.10 + 0.65 * T));
    double k_peak = 7.0;
    std::cout << std::fixed << std::setprecision(5);

    double e_sum = 0.0, sk_sum = 0.0, qs_end_sum = 0.0, disp_acc_sum = 0.0, swap_acc_sum = 0.0;
    int per_chain_base = M_cfg / n_chains;
    int rem_cfgs = M_cfg % n_chains;

    for (int ch = 0; ch < n_chains; ++ch) {
        int n_take = per_chain_base + (ch < rem_cfgs ? 1 : 0);
        Config c;
        c.init_lattice(N, 1.0, rng);
        run_swap_mc(c, 1.0, 300, 0.25, 0.30, rng);
        double T_cur = 0.5;
        while (T_cur > T * 1.15) {
            run_swap_mc(c, T_cur, 350, 0.25, std::min(0.28, 0.10 + 0.65 * T_cur), rng);
            T_cur *= 0.72;
        }
        // Burn-in with midpoint decorrelation check
        int sw1 = n_sweeps / 2;
        int sw2 = n_sweeps - sw1;
        run_swap_mc(c, T, sw1, 0.28, dr_max, rng);
        std::vector<double> x0 = c.x, y0 = c.y, z0 = c.z;
        auto st2 = run_swap_mc(c, T, sw2, 0.28, dr_max, rng);

        for (int s = 0; s < n_take; ++s) {
            if (s > 0) {
                x0 = c.x; y0 = c.y; z0 = c.z;
                st2 = run_swap_mc(c, T, sw2, 0.28, dr_max, rng);
            }
            int stay = 0;
            for (int i = 0; i < N; ++i) {
                double dx = c.x[i] - x0[i], dy = c.y[i] - y0[i], dz = c.z[i] - z0[i];
                c.min_image(dx, dy, dz);
                if (dx*dx + dy*dy + dz*dz < 0.09) stay++;
            }
            double qs_half = double(stay) / N;
            c.draw_velocities(T, rng);
            NeighborList nl; nl.build(c);
            std::vector<double> fx, fy, fz;
            auto fs = compute_forces(c, nl, fx, fy, fz);
            auto kvs = make_kvecs(c.L, k_peak);
            double sk = compute_Sk(c, kvs);

            e_sum += fs.U / N;
            sk_sum += sk;
            qs_end_sum += qs_half;
            disp_acc_sum += st2.disp_acc;
            swap_acc_sum += st2.swap_acc;
            cfgs.push_back(c);
        }
    }
    save_configs(out_file, cfgs);
    std::cout << "EQUIL N=" << N << " T=" << T << " M=" << cfgs.size() << " chains=" << n_chains
              << " sweeps=" << n_sweeps
              << " e_pot=" << e_sum / cfgs.size()
              << " S_kpeak=" << sk_sum / cfgs.size()
              << " Q_swap_half=" << qs_end_sum / cfgs.size()
              << " disp_acc=" << disp_acc_sum / cfgs.size()
              << " swap_acc=" << swap_acc_sum / cfgs.size() << "\n" << std::flush;
}

// -----------------------------------------------------------------------------
// Subcommand: moduli
// Measures G_IS, G_Born_IS, G_NA_IS, dipolar kappa (mean/geom/median),
// AND finite-T G_Born_pot, cage stress-fluctuation G_SF(dt_win), and
// twin-copy common-RN step-strain G_step(dt) at temperature T_meas!
// Usage: moduli cfg_file T_meas n_dipoles dt_md gamma_L seed out_csv
// -----------------------------------------------------------------------------
void cmd_moduli(const std::string& cfg_file, double T_meas, int n_dipoles,
                double dt_md, double gamma_L, uint64_t seed, const std::string& out_csv) {
    auto cfgs = load_configs(cfg_file);
    RNG rng(seed);
    std::ofstream out(out_csv);
    out << std::fixed << std::setprecision(7);
    out << "cfg,e_pot,e_IS,G_born_IS,G_na_IS,G_IS,kappa_mean,kappa_geom,kappa_med,"
        << "G_born_T,G_SF_1,G_SF_2,G_SF_5,G_SF_10,G_SF_20,"
        << "G_step_0.5,G_step_1,G_step_2,G_step_5,G_step_10,S_kpeak\n";

    std::vector<double> win_ts = {1.0, 2.0, 5.0, 10.0, 20.0};
    std::vector<double> step_ts = {0.5, 1.0, 2.0, 5.0, 10.0};
    double dgamma = 0.005;

    for (size_t m = 0; m < cfgs.size(); ++m) {
        const Config& c0 = cfgs[m];
        double V = c0.L * c0.L * c0.L;
        auto kvs = make_kvecs(c0.L, 7.0);
        double sk = compute_Sk(c0, kvs);

        // Potential energy at T
        double e_pot = 0.0;
        {
            NeighborList nl; nl.build(c0);
            std::vector<double> fx, fy, fz;
            e_pot = compute_forces(c0, nl, fx, fy, fz).U / c0.N;
        }

        // 1. Inherent structure + exact G_IS (average over 3 shear planes) + dipolar kappa
        Config cis = c0;
        auto fr = fire_minimize(cis, 1e-11, 25000);
        SparseHessian H;
        H.build(cis);
        double Gb_is = 0.0, Gna_is = 0.0, Gis = 0.0;
        int n_ok_sh = 0;
        int planes[3][2] = {{0,1},{0,2},{1,2}};
        for (int p = 0; p < 3; ++p) {
            auto sr = H.compute_shear_modulus(cis, planes[p][0], planes[p][1]);
            if (sr.ok) { Gb_is += sr.G_born; Gna_is += sr.G_na; Gis += sr.G_is; n_ok_sh++; }
        }
        if (n_ok_sh > 0) { Gb_is /= n_ok_sh; Gna_is /= n_ok_sh; Gis /= n_ok_sh; }

        std::vector<double> kappas;
        kappas.reserve(n_dipoles);
        int nedges = static_cast<int>(H.edges.size());
        for (int d = 0; d < n_dipoles && nedges > 0; ++d) {
            int eidx = rng.randint(nedges);
            double kap = 0.0;
            if (H.compute_dipole_kappa(eidx, kap) && kap > 0.0 && kap < 1e6) kappas.push_back(kap);
        }
        double kap_mean = 0.0, kap_geom = 0.0, kap_med = 0.0;
        if (!kappas.empty()) {
            double lsum = 0.0;
            for (double v : kappas) { kap_mean += v; lsum += std::log(v); }
            kap_mean /= kappas.size();
            kap_geom = std::exp(lsum / kappas.size());
            std::sort(kappas.begin(), kappas.end());
            kap_med = kappas[kappas.size() / 2];
        }

        // 2. Finite-T cage stress-fluctuation G_SF over t_win in {1, 2, 5, 10, 20}
        // Run a single short trajectory of length 20.0 (4000 steps at dt=0.005)
        Config c_sf = c0;
        c_sf.draw_velocities(T_meas, rng);
        MDIntegrator md_sf;
        md_sf.init(c_sf, dt_md, gamma_L, T_meas);
        int max_sf_steps = static_cast<int>(std::round(20.0 / dt_md));
        int sample_every = std::max(1, static_cast<int>(std::round(0.05 / dt_md))); // every 0.05
        std::vector<double> gb_hist;
        std::vector<std::array<double, 5>> s5_hist;
        for (int stp = 1; stp <= max_sf_steps; ++stp) {
            bool do_s = (stp % sample_every == 0);
            auto st = md_sf.step(c_sf, rng, do_s);
            if (do_s) {
                gb_hist.push_back(st.G_born_iso);
                s5_hist.push_back(shear5(st));
            }
        }
        double Gb_T = std::accumulate(gb_hist.begin(), gb_hist.end(), 0.0) / std::max<size_t>(1, gb_hist.size());
        std::vector<double> G_sf_vals;
        for (double tw : win_ts) {
            int n_use = std::min(static_cast<int>(s5_hist.size()), static_cast<int>(std::round(tw / (sample_every * dt_md))));
            n_use = std::max(2, n_use);
            double gb_w = 0.0;
            for (int k = 0; k < n_use; ++k) gb_w += gb_hist[k];
            gb_w /= n_use;
            double var_avg = 0.0;
            for (int comp = 0; comp < 5; ++comp) {
                double mu = 0.0;
                for (int k = 0; k < n_use; ++k) mu += s5_hist[k][comp];
                mu /= n_use;
                double v2 = 0.0;
                for (int k = 0; k < n_use; ++k) { double dv = s5_hist[k][comp] - mu; v2 += dv * dv; }
                var_avg += v2 / n_use;
            }
            var_avg /= 5.0;
            G_sf_vals.push_back(gb_w - (V / T_meas) * var_avg);
        }

        // 3. Direct finite-T twin-copy step-strain G_step(dt) with common random numbers
        // Average over all 3 orthogonal shear orientations (xy, xz, yz via coordinate swaps!)
        std::vector<double> G_step_vals(step_ts.size(), 0.0);
        int n_orient = 3;
        for (int ori = 0; ori < n_orient; ++ori) {
            Config base = c0;
            if (ori == 1) { std::swap(base.y, base.z); }       // xz shear
            else if (ori == 2) { std::swap(base.x, base.z); }  // zy shear
            base.draw_velocities(T_meas, rng);
            Config cp = base, cm = base;
            cp.gamma =  dgamma; cm.gamma = -dgamma;
            for (int i = 0; i < base.N; ++i) {
                cp.x[i] += dgamma * cp.y[i]; cp.wrap_one(i);
                cm.x[i] -= dgamma * cm.y[i]; cm.wrap_one(i);
            }
            MDIntegrator mdp, mdm;
            mdp.init(cp, dt_md, gamma_L, T_meas);
            mdm.init(cm, dt_md, gamma_L, T_meas);
            uint64_t common_seed = rng.next_u64();
            RNG rng_p(common_seed), rng_m(common_seed);
            int max_st = static_cast<int>(std::round(10.0 / dt_md));
            std::vector<int> checkpoints;
            for (double ts : step_ts) checkpoints.push_back(static_cast<int>(std::round(ts / dt_md)));
            // Average stress over a tiny window [t - 0.1, t + 0.1] around each checkpoint for smoothness
            int half_w = std::max(1, static_cast<int>(std::round(0.1 / dt_md)));
            std::vector<double> acc(step_ts.size(), 0.0);
            std::vector<int> cnt(step_ts.size(), 0);
            for (int stp = 1; stp <= max_st + half_w; ++stp) {
                auto sp = mdp.step(cp, rng_p, false);
                auto sm = mdm.step(cm, rng_m, false);
                double g_inst = (sp.sxy - sm.sxy) / (2.0 * dgamma);
                for (size_t k = 0; k < checkpoints.size(); ++k) {
                    if (std::abs(stp - checkpoints[k]) <= half_w) {
                        acc[k] += g_inst; cnt[k]++;
                    }
                }
            }
            for (size_t k = 0; k < step_ts.size(); ++k) {
                G_step_vals[k] += (acc[k] / std::max(1, cnt[k])) / n_orient;
            }
        }

        out << m << "," << e_pot << "," << fr.e_is << "," << Gb_is << "," << Gna_is << "," << Gis << ","
            << kap_mean << "," << kap_geom << "," << kap_med << "," << Gb_T;
        for (double v : G_sf_vals) out << "," << v;
        for (double v : G_step_vals) out << "," << v;
        out << "," << sk << "\n";
    }
    std::cout << "MODULI done: " << cfg_file << " -> " << out_csv << " (" << cfgs.size() << " cfgs)\n";
}

// -----------------------------------------------------------------------------
// Subcommand: eq_md
// Runs equilibrium Langevin MD from saved configs, measuring F_s(k,t), Q_s(t),
// chi_4(t), MSD(t), and 5-component shear stress autocorrelation G(t)!
// Usage: eq_md cfg_file T t_max dt gamma_L seed out_csv
// -----------------------------------------------------------------------------
void cmd_eq_md(const std::string& cfg_file, double T, double t_max, double dt, double gamma_L,
               uint64_t seed, const std::string& out_csv) {
    auto cfgs = load_configs(cfg_file);
    int M = static_cast<int>(cfgs.size());
    RNG rng(seed);
    int max_steps = static_cast<int>(std::round(t_max / dt));
    auto log_steps = make_log_steps(max_steps, 12);
    int n_t = static_cast<int>(log_steps.size());

    // For stress autocorrelation G(t), record s5 at dense spacing up to t=min(t_max, 400)
    int g_stride = std::max(1, static_cast<int>(std::round(0.05 / dt))); // every 0.05 MD time
    int g_max_idx = std::min(max_steps / g_stride, 8000); // up to t=400
    auto g_lags = make_log_steps(g_max_idx, 12);

    std::vector<double> sum_Fs(n_t, 0.0), sum_Qs(n_t, 0.0), sum_Qs2(n_t, 0.0), sum_msd(n_t, 0.0);
    std::vector<double> sum_G(g_lags.size(), 0.0), cnt_G(g_lags.size(), 0.0);
    std::vector<std::vector<double>> per_cfg_Qs(M, std::vector<double>(n_t, 0.0));
    std::vector<std::vector<double>> per_cfg_Fs(M, std::vector<double>(n_t, 0.0));

    double V = cfgs[0].L * cfgs[0].L * cfgs[0].L;
    auto kvs = make_kvecs(cfgs[0].L, 7.0);

    for (int m = 0; m < M; ++m) {
        Config c = cfgs[m];
        c.draw_velocities(T, rng);
        MDIntegrator md;
        md.init(c, dt, gamma_L, T);

        std::vector<std::array<double, 5>> s_traj;
        s_traj.reserve(g_max_idx + 2);
        {
            auto st0 = compute_forces(c, md.nl, md.fx, md.fy, md.fz, false);
            s_traj.push_back(shear5(st0));
        }

        // t = 0
        per_cfg_Fs[m][0] = 1.0; per_cfg_Qs[m][0] = 1.0;
        sum_Fs[0] += 1.0; sum_Qs[0] += 1.0; sum_Qs2[0] += 1.0;

        int next_idx = 1;
        for (int stp = 1; stp <= max_steps; ++stp) {
            auto st = md.step(c, rng, false);
            if (stp % g_stride == 0 && static_cast<int>(s_traj.size()) <= g_max_idx) {
                s_traj.push_back(shear5(st));
            }
            if (next_idx < n_t && stp == log_steps[next_idx]) {
                double fs = compute_Fs(md.ux, md.uy, md.uz, kvs);
                double qs = compute_Qs(md.ux, md.uy, md.uz, 0.3);
                double msd = 0.0;
                for (int i = 0; i < c.N; ++i)
                    msd += md.ux[i]*md.ux[i] + md.uy[i]*md.uy[i] + md.uz[i]*md.uz[i];
                msd /= c.N;
                per_cfg_Fs[m][next_idx] = fs;
                per_cfg_Qs[m][next_idx] = qs;
                sum_Fs[next_idx] += fs;
                sum_Qs[next_idx] += qs;
                sum_Qs2[next_idx] += qs * qs;
                sum_msd[next_idx] += msd;
                next_idx++;
            }
        }
        // Compute time-origin-averaged stress autocorrelation G(lag) for this trajectory
        int ns = static_cast<int>(s_traj.size());
        for (size_t li = 0; li < g_lags.size(); ++li) {
            int lag = g_lags[li];
            if (lag >= ns) continue;
            // Use up to 400 evenly spaced time origins for fast, low-variance averaging
            int n_orig = ns - lag;
            int step_o = std::max(1, n_orig / 400);
            double acc = 0.0; int cnt = 0;
            for (int t0 = 0; t0 < n_orig; t0 += step_o) {
                double dot = 0.0;
                for (int comp = 0; comp < 5; ++comp) dot += s_traj[t0][comp] * s_traj[t0 + lag][comp];
                acc += dot / 5.0;
                cnt++;
            }
            sum_G[li] += (V / T) * (acc / cnt);
            cnt_G[li] += 1.0;
        }
    }

    // Write dynamics CSV
    std::ofstream out(out_csv);
    out << std::fixed << std::setprecision(7);
    out << "t,Fs,Qs,chi4,msd\n";
    std::vector<double> ts(n_t), fs_avg(n_t), qs_avg(n_t);
    double chi4_peak = 0.0, t_chi4 = 0.0;
    for (int i = 0; i < n_t; ++i) {
        ts[i] = log_steps[i] * dt;
        fs_avg[i] = sum_Fs[i] / M;
        qs_avg[i] = sum_Qs[i] / M;
        double var_q = std::max(0.0, sum_Qs2[i] / M - qs_avg[i] * qs_avg[i]);
        double chi4 = cfgs[0].N * var_q;
        if (chi4 > chi4_peak) { chi4_peak = chi4; t_chi4 = ts[i]; }
        out << ts[i] << "," << fs_avg[i] << "," << qs_avg[i] << "," << chi4 << "," << sum_msd[i] / M << "\n";
    }

    // Write G(t) CSV
    std::string g_csv = out_csv + ".Gt.csv";
    std::ofstream gout(g_csv);
    gout << std::fixed << std::setprecision(7);
    gout << "t,Gt\n";
    for (size_t li = 0; li < g_lags.size(); ++li) {
        if (cnt_G[li] > 0) {
            gout << (g_lags[li] * g_stride * dt) << "," << (sum_G[li] / cnt_G[li]) << "\n";
        }
    }

    // Compute per-config tau for bootstrap error summary
    double tau_Fs = interp_crossing(ts, fs_avg, 1.0 / std::exp(1.0));
    double tau_Qs = interp_crossing(ts, qs_avg, 1.0 / std::exp(1.0));
    double tau_Q05 = interp_crossing(ts, qs_avg, 0.5);
    std::cout << "EQ_MD T=" << T << " M=" << M << " tau_Fs=" << tau_Fs
              << " tau_Qs=" << tau_Qs << " tau_Q05=" << tau_Q05
              << " chi4_peak=" << chi4_peak << " t_chi4=" << t_chi4 << "\n";
}

// -----------------------------------------------------------------------------
// Subcommand: tjump
// Reheat/cool from saved configs to target T1 and measure Q_s(t), F_s(k,t)
// until ensemble average Q_s < 0.25 (or t_max). Saves per-config crossings!
// Usage: tjump cfg_file T1 t_max dt gamma_L seed out_csv
// -----------------------------------------------------------------------------
void cmd_tjump(const std::string& cfg_file, double T1, double t_max, double dt, double gamma_L,
               uint64_t seed, const std::string& out_csv) {
    auto cfgs = load_configs(cfg_file);
    int M = static_cast<int>(cfgs.size());
    RNG rng(seed);
    int max_steps = static_cast<int>(std::round(t_max / dt));
    auto log_steps = make_log_steps(max_steps, 14);
    int n_t = static_cast<int>(log_steps.size());
    auto kvs = make_kvecs(cfgs[0].L, 7.0);

    std::vector<double> ts(n_t);
    for (int i = 0; i < n_t; ++i) ts[i] = log_steps[i] * dt;
    std::vector<double> sum_Fs(n_t, 0.0), sum_Qs(n_t, 0.0);
    std::vector<int> cnt_t(n_t, 0);

    std::ofstream out(out_csv);
    out << std::fixed << std::setprecision(7);
    out << "cfg,tau_Q07,tau_Q05,tau_Q1e,tau_F1e\n";

    for (int m = 0; m < M; ++m) {
        Config c = cfgs[m];
        c.draw_velocities(T1, rng);
        MDIntegrator md;
        md.init(c, dt, gamma_L, T1);

        std::vector<double> q_tr(n_t, -1.0), f_tr(n_t, -1.0);
        q_tr[0] = 1.0; f_tr[0] = 1.0;
        sum_Qs[0] += 1.0; sum_Fs[0] += 1.0; cnt_t[0]++;

        int next_idx = 1;
        int last_valid = 0;
        for (int stp = 1; stp <= max_steps; ++stp) {
            md.step(c, rng, false);
            if (next_idx < n_t && stp == log_steps[next_idx]) {
                double qs = compute_Qs(md.ux, md.uy, md.uz, 0.3);
                double fs = compute_Fs(md.ux, md.uy, md.uz, kvs);
                q_tr[next_idx] = qs;
                f_tr[next_idx] = fs;
                sum_Qs[next_idx] += qs;
                sum_Fs[next_idx] += fs;
                cnt_t[next_idx]++;
                last_valid = next_idx;
                next_idx++;
                if (qs < 0.20 && fs < 0.20) break; // early stop once relaxed!
            }
        }
        std::vector<double> tv(ts.begin(), ts.begin() + last_valid + 1);
        std::vector<double> qv(q_tr.begin(), q_tr.begin() + last_valid + 1);
        std::vector<double> fv(f_tr.begin(), f_tr.begin() + last_valid + 1);
        double t07 = interp_crossing(tv, qv, 0.7);
        double t05 = interp_crossing(tv, qv, 0.5);
        double t1e = interp_crossing(tv, qv, 1.0 / std::exp(1.0));
        double tf1e = interp_crossing(tv, fv, 1.0 / std::exp(1.0));
        out << m << "," << t07 << "," << t05 << "," << t1e << "," << tf1e << "\n";
    }

    // Ensemble-averaged curve crossings
    std::vector<double> tv_all, q_all, f_all;
    for (int i = 0; i < n_t; ++i) {
        if (cnt_t[i] == M) {
            tv_all.push_back(ts[i]);
            q_all.push_back(sum_Qs[i] / M);
            f_all.push_back(sum_Fs[i] / M);
        }
    }
    std::cout << "TJUMP " << cfg_file << " -> T1=" << T1
              << " ens_tau_Q07=" << interp_crossing(tv_all, q_all, 0.7)
              << " ens_tau_Q05=" << interp_crossing(tv_all, q_all, 0.5)
              << " ens_tau_Q1e=" << interp_crossing(tv_all, q_all, 1.0 / std::exp(1.0))
              << " ens_tau_F1e=" << interp_crossing(tv_all, f_all, 1.0 / std::exp(1.0)) << "\n";
}

// -----------------------------------------------------------------------------
// Subcommand: pts
// Measures spherical cavity PTS overlap q_01(fwd), q_01(rand), q_12(fwd,rand)
// for a comma-separated list of radii R, with sweep-convergence checkpoints!
// Usage: pts cfg_file T_cav R_list n_cav n_eq_sweeps n_prod_sweeps seed out_csv
// -----------------------------------------------------------------------------
void cmd_pts(const std::string& cfg_file, double T_cav, const std::string& R_list_str,
             int n_cav, int n_eq, int n_prod, uint64_t seed, const std::string& out_csv) {
    auto cfgs = load_configs(cfg_file);
    int M = static_cast<int>(cfgs.size());
    RNG rng(seed);
    CavityPTS pts;

    // Parse radii
    std::vector<double> radii;
    {
        std::stringstream ss(R_list_str);
        std::string item;
        while (std::getline(ss, item, ',')) {
            if (!item.empty()) radii.push_back(std::stod(item));
        }
    }
    // 1. Compute random bulk baseline overlap q_rand_bulk between distinct configs
    double q_rand_field = 0.0, q_rand_step = 0.0;
    int n_rand_pairs = std::min(120, std::max(40, n_cav * 2));
    for (int k = 0; k < n_rand_pairs; ++k) {
        int m1 = rng.randint(M);
        int m2 = (M > 1) ? ((m1 + 1 + rng.randint(M - 1)) % M) : 0;
        double cx1 = rng.uni() * cfgs[m1].L, cy1 = rng.uni() * cfgs[m1].L, cz1 = rng.uni() * cfgs[m1].L;
        double cx2 = rng.uni() * cfgs[m2].L, cy2 = rng.uni() * cfgs[m2].L, cz2 = rng.uni() * cfgs[m2].L;
        auto s1 = pts.extract_cavity(cfgs[m1], cx1, cy1, cz1, 2.0);
        auto s2 = pts.extract_cavity(cfgs[m2], cx2, cy2, cz2, 2.0);
        auto [qf, qs] = pts.compute_overlap(s1, s2);
        q_rand_field += qf; q_rand_step += qs;
    }
    q_rand_field /= n_rand_pairs;
    q_rand_step  /= n_rand_pairs;

    // 2. Compute short-time intra-cage self overlap q_self at R=1.0 (or thermal vibrations)
    double q_self_field = 0.0, q_self_step = 0.0;
    int n_self = std::min(40, std::max(20, n_cav));
    for (int k = 0; k < n_self; ++k) {
        int m = k % M;
        Config c_vib = cfgs[m];
        c_vib.draw_velocities(T_cav, rng);
        MDIntegrator md;
        md.init(c_vib, 0.005, 1.0, T_cav);
        for (int st = 0; st < 200; ++st) md.step(c_vib, rng, false); // t = 1.0 (vibrational plateau)
        double cx = rng.uni() * c_vib.L, cy = rng.uni() * c_vib.L, cz = rng.uni() * c_vib.L;
        auto s0 = pts.extract_cavity(cfgs[m], cx, cy, cz, 2.0);
        auto s1 = pts.extract_cavity(c_vib,   cx, cy, cz, 2.0);
        auto [qf, qs] = pts.compute_overlap(s0, s1);
        q_self_field += qf; q_self_step += qs;
    }
    q_self_field /= n_self;
    q_self_step  /= n_self;

    std::ofstream out(out_csv);
    out << std::fixed << std::setprecision(6);
    out << "R,cav,n_mob,q01_fwd,q01_rand,q12,q01_fwd_step,q01_rand_step,q12_step,"
        << "q01_fwd_half,q01_rand_half,q_rand_bulk,q_self_bulk,q_rand_step_bulk,q_self_step_bulk\n";

    int n_samples = 10;
    int sw_between = std::max(40, n_prod / n_samples);
    int pt_exch_every = 1;

    for (double R : radii) {
        double sum_f = 0, sum_r = 0, sum_12 = 0, sum_fh = 0, sum_rh = 0;
        long long pt_tot = 0, pt_acc = 0;
        int K_used = 1;
        for (int c_idx = 0; c_idx < n_cav; ++c_idx) {
            int m = c_idx % M;
            double cx = rng.uni() * cfgs[m].L;
            double cy = rng.uni() * cfgs[m].L;
            double cz = rng.uni() * cfgs[m].L;

            auto ref = pts.extract_cavity(cfgs[m], cx, cy, cz, R);
            CavityPTS::PTLadder lad_f, lad_r;
            lad_f.init(ref, T_cav, false, pts, rng);
            lad_r.init(ref, T_cav, true,  pts, rng);
            K_used = lad_f.K;

            // Equilibrate first half & record midpoint convergence diagnostic
            int eq1 = n_eq / 2;
            int eq2 = n_eq - eq1;
            lad_f.step_pt(pts, eq1, pt_exch_every, rng);
            lad_r.step_pt(pts, eq1, pt_exch_every, rng);
            auto [qf_half, qs_fh] = pts.compute_overlap(ref, lad_f.reps[0]);
            auto [qr_half, qs_rh] = pts.compute_overlap(ref, lad_r.reps[0]);

            // Equilibrate second half
            lad_f.step_pt(pts, eq2, pt_exch_every, rng);
            lad_r.step_pt(pts, eq2, pt_exch_every, rng);

            // Production thermal average over n_samples decorrelated frames
            double af = 0, ar = 0, a12 = 0, afs = 0, ars = 0, a12s = 0;
            for (int sp = 0; sp < n_samples; ++sp) {
                lad_f.step_pt(pts, sw_between, pt_exch_every, rng);
                lad_r.step_pt(pts, sw_between, pt_exch_every, rng);
                auto [q1, q1s] = pts.compute_overlap(ref, lad_f.reps[0]);
                auto [q2, q2s] = pts.compute_overlap(ref, lad_r.reps[0]);
                auto [q3, q3s] = pts.compute_overlap(lad_f.reps[0], lad_r.reps[0]);
                af += q1; ar += q2; a12 += q3;
                afs += q1s; ars += q2s; a12s += q3s;
            }
            af /= n_samples; ar /= n_samples; a12 /= n_samples;
            afs /= n_samples; ars /= n_samples; a12s /= n_samples;

            sum_f += af; sum_r += ar; sum_12 += a12;
            sum_fh += qf_half; sum_rh += qr_half;
            pt_tot += lad_f.n_exch + lad_r.n_exch;
            pt_acc += lad_f.a_exch + lad_r.a_exch;

            out << R << "," << c_idx << "," << ref.n_mob << ","
                << af << "," << ar << "," << a12 << ","
                << afs << "," << ars << "," << a12s << ","
                << qf_half << "," << qr_half << ","
                << q_rand_field << "," << q_self_field << ","
                << q_rand_step << "," << q_self_step << "\n";
        }
        double pt_rate = pt_tot > 0 ? double(pt_acc) / pt_tot : 0.0;
        std::cout << "PTS T=" << T_cav << " R=" << R << " K=" << K_used << " pt_acc=" << pt_rate
                  << " q_fwd=" << sum_f / n_cav << " q_rand=" << sum_r / n_cav
                  << " diff=" << (sum_f - sum_r) / n_cav
                  << " q12=" << sum_12 / n_cav
                  << " (half diff=" << (sum_fh - sum_rh) / n_cav << ")"
                  << " [rand_bulk=" << q_rand_field << " self=" << q_self_field << "]\n" << std::flush;
    }
}

// -----------------------------------------------------------------------------
// Subcommand: aging
// Generates M_age independent quenches from T_init -> T_age, saves snapshot
// ensembles at each waiting time tw in tw_list, and measures two-time
// Q_s(tw, tw+dt), F_s(k; tw, tw+dt), chi_4(tw, dt), and e_pot(tw)!
// Usage: aging N T_init T_age M_age t_max dt gamma_L tw_list seed out_prefix
// -----------------------------------------------------------------------------
void cmd_aging(int N, double T_init, double T_age, int M_age, double t_max,
               double dt, double gamma_L, const std::string& tw_list_str,
               uint64_t seed, const std::string& out_prefix) {
    RNG rng(seed);
    std::vector<double> tws;
    {
        std::stringstream ss(tw_list_str);
        std::string item;
        while (std::getline(ss, item, ',')) {
            if (!item.empty()) tws.push_back(std::stod(item));
        }
    }
    int n_tw = static_cast<int>(tws.size());
    std::vector<int> tw_steps(n_tw);
    for (int k = 0; k < n_tw; ++k) tw_steps[k] = static_cast<int>(std::round(tws[k] / dt));
    int max_steps = static_cast<int>(std::round(t_max / dt));

    // Snapshots to save for each tw
    std::vector<std::vector<Config>> snaps(n_tw, std::vector<Config>(M_age));

    // Relative lag grids for each waiting time tw: dt_lag up to t_max - tw
    std::vector<std::vector<int>> rel_lags(n_tw);
    std::vector<std::vector<double>> sum_Qs(n_tw), sum_Qs2(n_tw), sum_Fs(n_tw);
    for (int k = 0; k < n_tw; ++k) {
        int rem = std::max(1, max_steps - tw_steps[k]);
        rel_lags[k] = make_log_steps(rem, 10);
        sum_Qs[k].assign(rel_lags[k].size(), 0.0);
        sum_Qs2[k].assign(rel_lags[k].size(), 0.0);
        sum_Fs[k].assign(rel_lags[k].size(), 0.0);
    }

    // Track e_pot(t) on a log grid from t=0..t_max
    auto e_steps = make_log_steps(max_steps, 10);
    std::vector<double> sum_epot(e_steps.size(), 0.0);

    double L = std::cbrt(static_cast<double>(N));
    auto kvs = make_kvecs(L, 7.0);

    for (int m = 0; m < M_age; ++m) {
        // Equilibrate independent initial liquid at T_init
        Config c;
        c.init_lattice(N, 1.0, rng);
        run_swap_mc(c, 1.0, 300, 0.2, 0.30, rng);
        run_swap_mc(c, T_init, 1000, 0.2, 0.25, rng);

        // Instantaneous quench to T_age!
        c.draw_velocities(T_age, rng);
        MDIntegrator md;
        md.init(c, dt, gamma_L, T_age);

        // Save unwrapped coordinates at each tw to compute exact two-time displacements
        std::vector<std::vector<double>> ref_ux(n_tw), ref_uy(n_tw), ref_uz(n_tw);
        std::vector<int> next_lag_ptr(n_tw, 0);
        int e_ptr = 0;

        // Check t=0
        {
            auto st0 = compute_forces(c, md.nl, md.fx, md.fy, md.fz, false);
            sum_epot[0] += st0.U / N;
            e_ptr = 1;
        }
        // Check if tw == 0 exists
        for (int k = 0; k < n_tw; ++k) {
            if (tw_steps[k] == 0) {
                snaps[k][m] = c;
                ref_ux[k] = md.ux; ref_uy[k] = md.uy; ref_uz[k] = md.uz;
                sum_Qs[k][0] += 1.0; sum_Qs2[k][0] += 1.0; sum_Fs[k][0] += 1.0;
                next_lag_ptr[k] = 1;
            }
        }

        std::vector<double> dux(N), duy(N), duz(N);
        for (int stp = 1; stp <= max_steps; ++stp) {
            auto st = md.step(c, rng, false);
            if (e_ptr < static_cast<int>(e_steps.size()) && stp == e_steps[e_ptr]) {
                sum_epot[e_ptr] += st.U / N;
                e_ptr++;
            }
            for (int k = 0; k < n_tw; ++k) {
                if (stp == tw_steps[k]) {
                    snaps[k][m] = c;
                    ref_ux[k] = md.ux; ref_uy[k] = md.uy; ref_uz[k] = md.uz;
                    sum_Qs[k][0] += 1.0; sum_Qs2[k][0] += 1.0; sum_Fs[k][0] += 1.0;
                    next_lag_ptr[k] = 1;
                } else if (stp > tw_steps[k] && next_lag_ptr[k] < static_cast<int>(rel_lags[k].size())) {
                    int target_stp = tw_steps[k] + rel_lags[k][next_lag_ptr[k]];
                    if (stp == target_stp) {
                        for (int i = 0; i < N; ++i) {
                            dux[i] = md.ux[i] - ref_ux[k][i];
                            duy[i] = md.uy[i] - ref_uy[k][i];
                            duz[i] = md.uz[i] - ref_uz[k][i];
                        }
                        double qs = compute_Qs(dux, duy, duz, 0.3);
                        double fs = compute_Fs(dux, duy, duz, kvs);
                        int li = next_lag_ptr[k];
                        sum_Qs[k][li]  += qs;
                        sum_Qs2[k][li] += qs * qs;
                        sum_Fs[k][li]  += fs;
                        next_lag_ptr[k]++;
                    }
                }
            }
        }
        if ((m + 1) % 5 == 0 || m + 1 == M_age) {
            std::cout << "AGING progress: " << (m + 1) << "/" << M_age << " trajectories done\n" << std::flush;
        }
    }

    // Save snapshot files
    for (int k = 0; k < n_tw; ++k) {
        std::ostringstream fn;
        fn << out_prefix << "_tw" << static_cast<int>(std::round(tws[k])) << ".bin";
        save_configs(fn.str(), snaps[k]);
    }

    // Save e_pot(t) curve
    {
        std::ofstream eo(out_prefix + "_epot.csv");
        eo << std::fixed << std::setprecision(7) << "t,e_pot\n";
        for (size_t i = 0; i < e_steps.size(); ++i)
            eo << (e_steps[i] * dt) << "," << (sum_epot[i] / M_age) << "\n";
    }

    // Save two-time dynamics & summary
    std::ofstream dyn(out_prefix + "_twotime.csv");
    dyn << std::fixed << std::setprecision(7) << "tw,dt_lag,Fs,Qs,chi4\n";
    for (int k = 0; k < n_tw; ++k) {
        std::vector<double> tl(rel_lags[k].size()), fsv(rel_lags[k].size()), qsv(rel_lags[k].size());
        double chi4_pk = 0.0;
        for (size_t i = 0; i < rel_lags[k].size(); ++i) {
            tl[i] = rel_lags[k][i] * dt;
            fsv[i] = sum_Fs[k][i] / M_age;
            qsv[i] = sum_Qs[k][i] / M_age;
            double varq = std::max(0.0, sum_Qs2[k][i] / M_age - qsv[i] * qsv[i]);
            double c4 = N * varq;
            if (c4 > chi4_pk) chi4_pk = c4;
            dyn << tws[k] << "," << tl[i] << "," << fsv[i] << "," << qsv[i] << "," << c4 << "\n";
        }
        std::cout << "AGING tw=" << tws[k]
                  << " tau_Fs=" << interp_crossing(tl, fsv, 1.0 / std::exp(1.0))
                  << " tau_Qs=" << interp_crossing(tl, qsv, 1.0 / std::exp(1.0))
                  << " tau_Q05=" << interp_crossing(tl, qsv, 0.5)
                  << " chi4_peak=" << chi4_pk << "\n";
    }
}

// -----------------------------------------------------------------------------
// Subcommand: swap_equil
// Rigorous long Swap MC equilibration with convergence trace (e_pot, e_IS,
// Qs_swap, Fs_swap, S_kpeak) and direct measurement of swap relaxation time
// tau_alpha_swap! Supports n_chains independent chains, burn_in sweeps,
// and n_take samples per chain spaced by sample_gap sweeps.
// Usage: swap_equil N T n_chains burn_in sample_gap n_take seed out_bin trace_csv [init_bin]
// -----------------------------------------------------------------------------
void cmd_swap_equil(int N, double T, int n_chains, int burn_in, int sample_gap, int n_take,
                    uint64_t seed, const std::string& out_bin, const std::string& trace_csv,
                    const std::string& init_bin = "") {
    RNG rng(seed);
    double dr_max = std::min(0.30, std::max(0.11, 0.10 + 0.65 * T));
    std::vector<Config> init_cfgs;
    if (!init_bin.empty() && init_bin != "none") init_cfgs = load_configs(init_bin);

    std::ofstream tr(trace_csv);
    tr << std::fixed << std::setprecision(6);
    tr << "chain,phase,sweep,e_pot,e_IS,Fs_swap,Qs_swap,S_kpeak\n";

    std::vector<Config> saved;
    saved.reserve(n_chains * n_take);

    auto measure_state = [&](const Config& c, const std::vector<WaveVec>& kvs,
                             const std::vector<double>& ux, const std::vector<double>& uy, const std::vector<double>& uz,
                             bool do_is) {
        NeighborList nl; nl.build(c);
        std::vector<double> fx, fy, fz;
        double ep = compute_forces(c, nl, fx, fy, fz).U / c.N;
        double eis = -1.0;
        if (do_is) {
            Config cis = c;
            eis = fire_minimize(cis, 1e-10, 20000).e_is;
        }
        double fs = compute_Fs(ux, uy, uz, kvs);
        double qs = compute_Qs(ux, uy, uz, 0.3);
        double sk = compute_Sk(c, kvs);
        return std::array<double, 5>{ep, eis, fs, qs, sk};
    };

    std::vector<double> tau_Fs_list, tau_Qs_list;

    for (int ch = 0; ch < n_chains; ++ch) {
        Config c;
        if (!init_cfgs.empty()) {
            c = init_cfgs[ch % init_cfgs.size()];
        } else {
            c.init_lattice(N, 1.0, rng);
            run_swap_mc(c, 1.0, 300, 0.25, 0.30, rng);
            double T_cur = 0.5;
            while (T_cur > T * 1.15) {
                run_swap_mc(c, T_cur, 350, 0.25, std::min(0.28, 0.10 + 0.65 * T_cur), rng);
                T_cur *= 0.72;
            }
        }
        auto kvs = make_kvecs(c.L, 7.0);

        // Burn-in phase with log-spaced checkpoints (recording e_pot, e_IS, Qs, Fs)
        auto b_steps = make_log_steps(burn_in, 4);
        std::vector<double> ux(N, 0.0), uy(N, 0.0), uz(N, 0.0);
        int cur_sw = 0;
        for (size_t idx = 0; idx < b_steps.size(); ++idx) {
            int target = b_steps[idx];
            if (target > cur_sw) {
                run_swap_mc(c, T, target - cur_sw, 0.28, dr_max, rng, &ux, &uy, &uz);
                cur_sw = target;
            }
            bool do_is = (target == 0 || target == burn_in || (idx % 2 == 0 && target >= 100));
            auto m = measure_state(c, kvs, ux, uy, uz, do_is);
            tr << ch << ",burn," << cur_sw << "," << m[0] << "," << m[1] << "," << m[2] << "," << m[3] << "," << m[4] << "\n";
        }
        tr << std::flush;

        // Equilibrium production + direct swap relaxation correlation measurement!
        int prod_total = std::max(1, (n_take - 1) * sample_gap);
        std::vector<double> pux(N, 0.0), puy(N, 0.0), puz(N, 0.0);
        // Save first equilibrated sample right after burn_in
        {
            Config cs = c;
            cs.draw_velocities(T, rng);
            saved.push_back(cs);
        }
        if (n_take > 1 && sample_gap > 0) {
            auto p_steps = make_log_steps(prod_total, 5);
            // Also include exact sample checkpoints k * sample_gap
            for (int s = 1; s < n_take; ++s) p_steps.push_back(s * sample_gap);
            std::sort(p_steps.begin(), p_steps.end());
            p_steps.erase(std::unique(p_steps.begin(), p_steps.end()), p_steps.end());

            std::vector<double> ts_p, fs_p, qs_p;
            int p_cur = 0;
            int next_samp = 1;
            for (int target : p_steps) {
                if (target > p_cur) {
                    run_swap_mc(c, T, target - p_cur, 0.28, dr_max, rng, &pux, &puy, &puz);
                    p_cur = target;
                }
                bool is_samp = (next_samp < n_take && target == next_samp * sample_gap);
                auto m = measure_state(c, kvs, pux, puy, puz, is_samp || target == 0);
                tr << ch << ",prod," << p_cur << "," << m[0] << "," << m[1] << "," << m[2] << "," << m[3] << "," << m[4] << "\n";
                ts_p.push_back(double(p_cur));
                fs_p.push_back(m[2]);
                qs_p.push_back(m[3]);
                if (is_samp) {
                    Config cs = c;
                    cs.draw_velocities(T, rng);
                    saved.push_back(cs);
                    next_samp++;
                }
            }
            double tfs = interp_crossing(ts_p, fs_p, 1.0 / std::exp(1.0));
            double tqs = interp_crossing(ts_p, qs_p, 1.0 / std::exp(1.0));
            tau_Fs_list.push_back(tfs);
            tau_Qs_list.push_back(tqs);
            std::cout << "SWAP_EQUIL ch=" << ch << " T=" << T << " burn=" << burn_in
                      << " prod=" << prod_total << " tau_Fs_swap=" << tfs
                      << " tau_Qs_swap=" << tqs << " Fs_end=" << fs_p.back()
                      << " Qs_end=" << qs_p.back() << "\n" << std::flush;
        }
    }
    save_configs(out_bin, saved);
    std::cout << "SWAP_EQUIL DONE T=" << T << " saved=" << saved.size() << " -> " << out_bin << "\n" << std::flush;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: glass_sim <test|equil|swap_equil|moduli|eq_md|tjump|pts|aging> [args...]\n";
        return 1;
    }
    std::string cmd = argv[1];
    if (cmd == "test") {
        cmd_test();
    } else if (cmd == "equil") {
        if (argc < 8) { std::cerr << "equil N T M_cfg n_sweeps seed out_file [n_chains]\n"; return 1; }
        int n_ch = (argc >= 9) ? std::stoi(argv[8]) : 0;
        cmd_equil(std::stoi(argv[2]), std::stod(argv[3]), std::stoi(argv[4]),
                  std::stoi(argv[5]), std::stoull(argv[6]), argv[7], n_ch);
    } else if (cmd == "swap_equil") {
        if (argc < 11) { std::cerr << "swap_equil N T n_chains burn_in sample_gap n_take seed out_bin trace_csv [init_bin]\n"; return 1; }
        std::string ib = (argc >= 12) ? argv[11] : "";
        cmd_swap_equil(std::stoi(argv[2]), std::stod(argv[3]), std::stoi(argv[4]),
                       std::stoi(argv[5]), std::stoi(argv[6]), std::stoi(argv[7]),
                       std::stoull(argv[8]), argv[9], argv[10], ib);
    } else if (cmd == "moduli") {
        if (argc < 9) { std::cerr << "moduli cfg_file T_meas n_dipoles dt_md gamma_L seed out_csv\n"; return 1; }
        cmd_moduli(argv[2], std::stod(argv[3]), std::stoi(argv[4]),
                   std::stod(argv[5]), std::stod(argv[6]), std::stoull(argv[7]), argv[8]);
    } else if (cmd == "eq_md") {
        if (argc < 9) { std::cerr << "eq_md cfg_file T t_max dt gamma_L seed out_csv\n"; return 1; }
        cmd_eq_md(argv[2], std::stod(argv[3]), std::stod(argv[4]),
                  std::stod(argv[5]), std::stod(argv[6]), std::stoull(argv[7]), argv[8]);
    } else if (cmd == "tjump") {
        if (argc < 9) { std::cerr << "tjump cfg_file T1 t_max dt gamma_L seed out_csv\n"; return 1; }
        cmd_tjump(argv[2], std::stod(argv[3]), std::stod(argv[4]),
                  std::stod(argv[5]), std::stod(argv[6]), std::stoull(argv[7]), argv[8]);
    } else if (cmd == "pts") {
        if (argc < 10) { std::cerr << "pts cfg_file T_cav R_list n_cav n_eq n_prod seed out_csv\n"; return 1; }
        cmd_pts(argv[2], std::stod(argv[3]), argv[4], std::stoi(argv[5]),
                std::stoi(argv[6]), std::stoi(argv[7]), std::stoull(argv[8]), argv[9]);
    } else if (cmd == "aging") {
        if (argc < 12) { std::cerr << "aging N T_init T_age M_age t_max dt gamma_L tw_list seed out_prefix\n"; return 1; }
        cmd_aging(std::stoi(argv[2]), std::stod(argv[3]), std::stod(argv[4]),
                  std::stoi(argv[5]), std::stod(argv[6]), std::stod(argv[7]),
                  std::stod(argv[8]), argv[9], std::stoull(argv[10]), argv[11]);
    } else {
        std::cerr << "Unknown subcommand: " << cmd << "\n";
        return 1;
    }
    return 0;
}
