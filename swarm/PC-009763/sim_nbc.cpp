// Single-threaded 3D Ninarello-Berthier-Coslovich (2017) swap-equilibrable polydisperse
// soft-sphere MD + swap-MC simulator for PC-009763.
//
// Model: Ninarello, Berthier, Coslovich, PRX 7, 021039 (2017) [arXiv:1704.08864]
//   P(sigma) = A / sigma^3, sigma in [sigma_min, sigma_max], sigma_max/sigma_min = 2.219, <sigma> = 1
//   sigma_ij = 0.5 * (sigma_i + sigma_j) * (1 - eps * |sigma_i - sigma_j|), eps = 0.1 (fully stable)
//   v(r_ij) = (sigma_ij/r)^12 + c0 + c2*(r/sigma_ij)^2 + c4*(r/sigma_ij)^4 for r < 1.25 * sigma_ij
//   with c0 = -28 * xc^-12, c2 = 48 * xc^-14, c4 = -21 * xc^-16 (C^2 smooth at xc = 1.25).
//   rho = 1.0, m = k_B = 1.0. For eps = 0.1, T_MCT = 0.176; for eps = 0.2, T_MCT = 0.104.
//
// Protocol:
//   1. Equilibrate bulk C0 at target T using BAOAB Langevin MD + diameter-swap MC (strictly valid equilibrium!).
//   2. Freeze a random (or template) fraction c of particles at their equilibrium (r_i, sigma_i).
//   3. Randomize mobile particles outside seed region (sphere or slab of radius/half-width Rs)
//      at high T (with optional swap MC in exterior during prep ONLY, and repulsive barrier at Rs).
//   4. Release all mobile particles (only pins stay frozen) and evolve under PURE LOCAL particle dynamics
//      (BAOAB Langevin MD, swap_run=0 by default; swap_run>0 ONLY as explicit mechanistic diagnostic!).
//   5. Track collective positional overlap q_coll (diameter-matched within tol_sig, and diameter-blind),
//      self overlap q_self, normalized Kob-Berthier box overlap q_kb, potential energy, density, and MSD.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;
static constexpr double XC = 1.25;
static constexpr double XC2 = XC * XC;
static constexpr double RATIO_SIG = 2.219;

static const double XC_M12 = std::pow(XC, -12.0);
static const double XC_M14 = std::pow(XC, -14.0);
static const double XC_M16 = std::pow(XC, -16.0);
static const double POT_C0 = -28.0 * XC_M12;
static const double POT_C2 =  48.0 * XC_M14;
static const double POT_C4 = -21.0 * XC_M16;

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
        do { u = 2.0 * uni() - 1.0; v = 2.0 * uni() - 1.0; r2 = u*u + v*v; }
        while (r2 >= 1.0 || r2 < 1e-30);
        double fac = std::sqrt(-2.0 * std::log(r2) / r2);
        spare_g = v * fac; has_g = true; return u * fac;
    }
    inline int randint(int n) { return static_cast<int>(next_u64() % static_cast<uint64_t>(n)); }
    template <class T> void shuffle(std::vector<T>& a) {
        for (int i = static_cast<int>(a.size()) - 1; i > 0; --i)
            std::swap(a[i], a[randint(i + 1)]);
    }
};

struct CellList {
    int nc = 1;
    double cs = 1.0, inv_cs = 1.0;
    std::vector<int> head, next;
    void init(double L, double rcut, int N) {
        nc = std::max(1, static_cast<int>(std::floor(L / rcut)));
        cs = L / nc; inv_cs = 1.0 / cs;
        head.assign(nc * nc * nc, -1); next.assign(N, -1);
    }
    inline int idx(int ix, int iy, int iz) const { return (ix * nc + iy) * nc + iz; }
    void build(const std::vector<double>& x, const std::vector<double>& y, const std::vector<double>& z) {
        std::fill(head.begin(), head.end(), -1);
        for (int i = 0; i < static_cast<int>(x.size()); ++i) {
            int ix = std::min(nc - 1, std::max(0, static_cast<int>(x[i] * inv_cs)));
            int iy = std::min(nc - 1, std::max(0, static_cast<int>(y[i] * inv_cs)));
            int iz = std::min(nc - 1, std::max(0, static_cast<int>(z[i] * inv_cs)));
            int c = idx(ix, iy, iz); next[i] = head[c]; head[c] = i;
        }
    }
};

static constexpr int HALF_OFF[13][3] = {
    {1,0,0},{1,1,0},{1,-1,0},{0,1,0},{0,0,1},{1,0,1},{-1,0,1},
    {0,1,1},{0,-1,1},{1,1,1},{1,-1,1},{-1,1,1},{-1,-1,1}
};

struct System {
    int N = 0;
    double rho = 1.0, L = 1.0, halfL = 0.5, invL = 1.0;
    double eps_na = 0.1;
    double sig_min = 0.7253267, sig_max = 1.6095;
    double r_cut_max = 2.02, r_skin = 0.35, r_list = 2.37, r_list2 = 2.37 * 2.37;
    double r_reb2 = (0.48 * 0.35) * (0.48 * 0.35);
    std::vector<double> sig, x, y, z, vx, vy, vz, fx, fy, fz, rxb, ryb, rzb;
    std::vector<uint8_t> frozen, pinned;
    std::vector<int> nb_i, nb_j;
    CellList cl;
    bool nl_valid = false;
    double pe = 0.0;

    inline double sigma_ij(double si, double sj) const {
        return 0.5 * (si + sj) * (1.0 - eps_na * std::fabs(si - sj));
    }
    inline double wrap(double r) const {
        if (r >= L) { r -= L; if (r >= L) r -= L * std::floor(r * invL); }
        else if (r < 0.0) { r += L; if (r < 0.0) r -= L * std::floor(r * invL); }
        return r;
    }
    inline double min_img(double d) const {
        if (d > halfL) d -= L; else if (d < -halfL) d += L; return d;
    }
    inline double pair_v(double r2, double sij) const {
        double s2 = sij * sij;
        double rc2 = XC2 * s2;
        if (r2 >= rc2) return 0.0;
        double u2 = r2 / s2;
        if (u2 < 0.25) u2 = 0.25; // cap only during extreme initial lattice overlap
        double inv2 = 1.0 / u2;
        double inv6 = inv2 * inv2 * inv2;
        return inv6 * inv6 + POT_C0 + POT_C2 * u2 + POT_C4 * u2 * u2;
    }

    void init_lattice(int N_, double rho_, double eps_, RNG& rng) {
        N = N_; rho = rho_; eps_na = eps_;
        L = std::cbrt(static_cast<double>(N) / rho); halfL = 0.5 * L; invL = 1.0 / L;
        sig_min = 0.5 * (1.0 + 1.0 / RATIO_SIG);
        sig_max = RATIO_SIG * sig_min;
        r_cut_max = XC * sig_max;
        r_skin = 0.35; r_list = r_cut_max + r_skin;
        r_list2 = r_list * r_list; r_reb2 = (0.48 * r_skin) * (0.48 * r_skin);

        sig.resize(N);
        // Stratified sampling of P(sigma) = A / sigma^3 so <sigma> = 1.0 exactly
        double sm2 = 1.0 / (sig_min * sig_min), sx2 = 1.0 / (sig_max * sig_max);
        for (int i = 0; i < N; ++i) {
            double u = (i + 0.5) / N;
            sig[i] = 1.0 / std::sqrt(sm2 + u * (sx2 - sm2));
        }
        double mean_s = std::accumulate(sig.begin(), sig.end(), 0.0) / N;
        for (auto& s : sig) s /= mean_s;
        rng.shuffle(sig);

        frozen.assign(N, 0); pinned.assign(N, 0);
        x.resize(N); y.resize(N); z.resize(N);
        vx.assign(N, 0.0); vy.assign(N, 0.0); vz.assign(N, 0.0);
        fx.assign(N, 0.0); fy.assign(N, 0.0); fz.assign(N, 0.0);
        rxb.assign(N, 0.0); ryb.assign(N, 0.0); rzb.assign(N, 0.0);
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
        cl.init(L, r_list, N);
        nl_valid = false;
    }

    void assign_velocities(double T, RNG& rng) {
        double sd = std::sqrt(T);
        for (int i = 0; i < N; ++i) {
            if (frozen[i]) { vx[i] = vy[i] = vz[i] = 0.0; }
            else { vx[i] = sd * rng.gauss(); vy[i] = sd * rng.gauss(); vz[i] = sd * rng.gauss(); }
        }
    }

    void rebuild_nl() {
        nb_i.clear(); nb_j.clear();
        cl.build(x, y, z);
        int nc = cl.nc;
        if (nc < 3) {
            for (int i = 0; i < N; ++i)
                for (int j = i + 1; j < N; ++j) {
                    if (frozen[i] && frozen[j]) continue;
                    double dx = min_img(x[i] - x[j]), dy = min_img(y[i] - y[j]), dz = min_img(z[i] - z[j]);
                    if (dx*dx + dy*dy + dz*dz < r_list2) { nb_i.push_back(i); nb_j.push_back(j); }
                }
        } else {
            for (int ix = 0; ix < nc; ++ix)
              for (int iy = 0; iy < nc; ++iy)
                for (int iz = 0; iz < nc; ++iz) {
                  int ci = cl.idx(ix, iy, iz);
                  for (int i = cl.head[ci]; i != -1; i = cl.next[i]) {
                    double xi = x[i], yi = y[i], zi = z[i]; uint8_t fi = frozen[i];
                    for (int j = cl.next[i]; j != -1; j = cl.next[j]) {
                        if (fi && frozen[j]) continue;
                        double dx = min_img(xi - x[j]), dy = min_img(yi - y[j]), dz = min_img(zi - z[j]);
                        if (dx*dx + dy*dy + dz*dz < r_list2) { nb_i.push_back(i); nb_j.push_back(j); }
                    }
                    for (int d = 0; d < 13; ++d) {
                        int jx = (ix + HALF_OFF[d][0] + nc) % nc;
                        int jy = (iy + HALF_OFF[d][1] + nc) % nc;
                        int jz = (iz + HALF_OFF[d][2]) % nc;
                        int cj = cl.idx(jx, jy, jz);
                        for (int j = cl.head[cj]; j != -1; j = cl.next[j]) {
                            if (fi && frozen[j]) continue;
                            double dx = min_img(xi - x[j]), dy = min_img(yi - y[j]), dz = min_img(zi - z[j]);
                            if (dx*dx + dy*dy + dz*dz < r_list2) { nb_i.push_back(i); nb_j.push_back(j); }
                        }
                    }
                  }
                }
        }
        rxb = x; ryb = y; rzb = z; nl_valid = true;
    }

    inline bool need_rebuild() const {
        if (!nl_valid) return true;
        for (int i = 0; i < N; ++i) {
            if (frozen[i]) continue;
            double dx = min_img(x[i] - rxb[i]), dy = min_img(y[i] - ryb[i]), dz = min_img(z[i] - rzb[i]);
            if (dx*dx + dy*dy + dz*dz > r_reb2) return true;
        }
        return false;
    }

    void compute_forces() {
        if (need_rebuild()) rebuild_nl();
        std::fill(fx.begin(), fx.end(), 0.0);
        std::fill(fy.begin(), fy.end(), 0.0);
        std::fill(fz.begin(), fz.end(), 0.0);
        double es = 0.0;
        const int np = static_cast<int>(nb_i.size());
        const double hL = halfL, LL = L;
        for (int k = 0; k < np; ++k) {
            int i = nb_i[k], j = nb_j[k];
            double dx = x[i] - x[j]; if (dx > hL) dx -= LL; else if (dx < -hL) dx += LL;
            double dy = y[i] - y[j]; if (dy > hL) dy -= LL; else if (dy < -hL) dy += LL;
            double dz = z[i] - z[j]; if (dz > hL) dz -= LL; else if (dz < -hL) dz += LL;
            double r2 = dx*dx + dy*dy + dz*dz;
            double sij = sigma_ij(sig[i], sig[j]);
            double s2 = sij * sij;
            if (r2 < XC2 * s2) {
                double u2 = r2 / s2;
                if (u2 < 1e-4) u2 = 1e-4;
                double inv2 = 1.0 / u2;
                double inv6 = inv2 * inv2 * inv2;
                double inv12 = inv6 * inv6;
                es += inv12 + POT_C0 + POT_C2 * u2 + POT_C4 * u2 * u2;
                // f(r) = -dv/dr * (r_vec/r) = -(1/s^2) * 2 * dv/d(u2) * r_vec
                double fac = (12.0 * inv12 * inv2 - 2.0 * POT_C2 - 4.0 * POT_C4 * u2) / s2;
                if (fac > 1e5) fac = 1e5;
                double fpx = fac * dx, fpy = fac * dy, fpz = fac * dz;
                if (!frozen[i]) { fx[i] += fpx; fy[i] += fpy; fz[i] += fpz; }
                if (!frozen[j]) { fx[j] -= fpx; fy[j] -= fpy; fz[j] -= fpz; }
            }
        }
        pe = es;
    }

    std::vector<double> particle_pe() {
        if (need_rebuild()) rebuild_nl();
        std::vector<double> pei(N, 0.0);
        for (int k = 0; k < static_cast<int>(nb_i.size()); ++k) {
            int i = nb_i[k], j = nb_j[k];
            double dx = min_img(x[i] - x[j]), dy = min_img(y[i] - y[j]), dz = min_img(z[i] - z[j]);
            double r2 = dx*dx + dy*dy + dz*dz;
            double sij = sigma_ij(sig[i], sig[j]), s2 = sij * sij;
            if (r2 < XC2 * s2) {
                double u2 = std::max(1e-4, r2 / s2);
                double inv2 = 1.0 / u2, inv6 = inv2 * inv2 * inv2;
                double e = 0.5 * (inv6 * inv6 + POT_C0 + POT_C2 * u2 + POT_C4 * u2 * u2);
                pei[i] += e; pei[j] += e;
            }
        }
        return pei;
    }

    double mobile_pe_per_particle() {
        auto pei = particle_pe();
        double s = 0.0; int nm = 0;
        for (int i = 0; i < N; ++i) if (!pinned[i]) { s += pei[i]; ++nm; }
        return nm > 0 ? s / nm : 0.0;
    }

    void step_baoab(double dt, double T, double gamma, RNG& rng,
                    bool use_wall = false, const std::string& geom = "sphere",
                    double cx = 0, double cy = 0, double cz = 0, double Rwall = 0) {
        double hdt = 0.5 * dt, c1 = std::exp(-gamma * dt), c2 = std::sqrt(T * (1.0 - c1 * c1));
        for (int i = 0; i < N; ++i) {
            if (frozen[i]) continue;
            vx[i] += hdt * fx[i]; vy[i] += hdt * fy[i]; vz[i] += hdt * fz[i];
            x[i] = wrap(x[i] + hdt * vx[i]); y[i] = wrap(y[i] + hdt * vy[i]); z[i] = wrap(z[i] + hdt * vz[i]);
            vx[i] = c1 * vx[i] + c2 * rng.gauss();
            vy[i] = c1 * vy[i] + c2 * rng.gauss();
            vz[i] = c1 * vz[i] + c2 * rng.gauss();
            x[i] = wrap(x[i] + hdt * vx[i]); y[i] = wrap(y[i] + hdt * vy[i]); z[i] = wrap(z[i] + hdt * vz[i]);
        }
        compute_forces();
        if (use_wall && Rwall > 0.0) {
            const double kw = 200.0;
            for (int i = 0; i < N; ++i) {
                if (frozen[i]) continue;
                if (geom == "slab") {
                    double dz = min_img(z[i] - cz), adz = std::fabs(dz);
                    if (adz < Rwall) fz[i] += kw * (Rwall - adz) * (dz >= 0 ? 1.0 : -1.0);
                } else {
                    double dx = min_img(x[i] - cx), dy = min_img(y[i] - cy), dz = min_img(z[i] - cz);
                    double r = std::sqrt(dx*dx + dy*dy + dz*dz);
                    if (r < Rwall) {
                        if (r < 1e-8) fz[i] += kw * Rwall;
                        else { double fac = kw * (Rwall - r) / r; fx[i] += fac*dx; fy[i] += fac*dy; fz[i] += fac*dz; }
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
        double hdt = 0.5 * dt, c1 = std::exp(-gamma * dt), c2 = std::sqrt(T * (1.0 - c1 * c1));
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

    // Strict Metropolis diameter-swap MC (detailed balance; only touches non-frozen pairs)
    int attempt_swaps(int n_att, double T, RNG& rng) {
        if (n_att <= 0) return 0;
        cl.build(x, y, z);
        int nc = cl.nc;
        auto local_e = [&](int i, double si) {
            double e = 0.0;
            int ix = std::min(nc - 1, std::max(0, static_cast<int>(x[i] * cl.inv_cs)));
            int iy = std::min(nc - 1, std::max(0, static_cast<int>(y[i] * cl.inv_cs)));
            int iz = std::min(nc - 1, std::max(0, static_cast<int>(z[i] * cl.inv_cs)));
            for (int ox = -1; ox <= 1; ++ox) {
                int jx = (ix + ox + nc) % nc;
                for (int oy = -1; oy <= 1; ++oy) {
                    int jy = (iy + oy + nc) % nc;
                    for (int oz = -1; oz <= 1; ++oz) {
                        int jz = (iz + oz + nc) % nc;
                        for (int j = cl.head[cl.idx(jx, jy, jz)]; j != -1; j = cl.next[j]) {
                            if (j == i) continue;
                            double dx = min_img(x[i] - x[j]), dy = min_img(y[i] - y[j]), dz = min_img(z[i] - z[j]);
                            double r2 = dx*dx + dy*dy + dz*dz;
                            if (r2 < r_cut_max * r_cut_max)
                                e += pair_v(r2, sigma_ij(si, sig[j]));
                        }
                    }
                }
            }
            return e;
        };
        int acc = 0; double invT = 1.0 / T;
        for (int a = 0; a < n_att; ++a) {
            int i = rng.randint(N), j = rng.randint(N);
            if (i == j || frozen[i] || frozen[j]) continue;
            double si = sig[i], sj = sig[j];
            if (std::fabs(si - sj) < 1e-12) continue;
            double dx = min_img(x[i] - x[j]), dy = min_img(y[i] - y[j]), dz = min_img(z[i] - z[j]);
            double r2 = dx*dx + dy*dy + dz*dz;
            double e_ij_old = pair_v(r2, sigma_ij(si, sj));
            double e_old = local_e(i, si) + local_e(j, sj) - e_ij_old;
            sig[i] = sj; sig[j] = si;
            double e_new = local_e(i, sj) + local_e(j, si) - e_ij_old; // sigma_ij is symmetric
            double dE = e_new - e_old;
            if (dE <= 0.0 || rng.uni() < std::exp(-dE * invT)) ++acc;
            else { sig[i] = si; sig[j] = sj; }
        }
        return acc;
    }

    double kinetic_temp() const {
        double ke = 0.0; int nm = 0;
        for (int i = 0; i < N; ++i) if (!frozen[i]) {
            ke += 0.5 * (vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i]); ++nm;
        }
        return nm > 0 ? (2.0 * ke) / (3.0 * nm) : 0.0;
    }

    void select_pins(double c, const std::string& pin_mode, RNG& rng) {
        pinned.assign(N, 0);
        int np = static_cast<int>(std::llround(c * N));
        if (np <= 0) return;
        if (pin_mode == "random") {
            std::vector<int> idx(N); std::iota(idx.begin(), idx.end(), 0); rng.shuffle(idx);
            for (int k = 0; k < np; ++k) pinned[idx[k]] = 1;
        } else if (pin_mode == "dilute_template") {
            // Legacy (unrescaled) template at density c*rho
            System tmpl; tmpl.init_lattice(np, static_cast<double>(np) / (L*L*L), 0.0, rng);
            tmpl.assign_velocities(2.0, rng); tmpl.compute_forces();
            for (int s = 0; s < 1000; ++s) tmpl.step_baoab(0.005, 2.0, 2.0, rng);
            std::vector<uint8_t> used(N, 0);
            for (int k = 0; k < np; ++k) {
                int best = -1; double bd2 = 1e30;
                for (int i = 0; i < N; ++i) {
                    if (used[i]) continue;
                    double dx = min_img(x[i] - tmpl.x[k]), dy = min_img(y[i] - tmpl.y[k]), dz = min_img(z[i] - tmpl.z[k]);
                    double d2 = dx*dx + dy*dy + dz*dz;
                    if (d2 < bd2) { bd2 = d2; best = i; }
                }
                if (best >= 0) { used[best] = 1; pinned[best] = 1; }
            }
        } else {
            // Dense-liquid template equilibrated at rho=1.0 and rescaled to box L
            System tmpl; tmpl.init_lattice(np, rho, 0.0, rng);
            if (tmpl.L < 2.0 * XC * tmpl.sig_max + 0.1) {
                std::fill(tmpl.sig.begin(), tmpl.sig.end(), 1.0);
                tmpl.r_cut_max = XC; tmpl.r_list = XC + tmpl.r_skin; tmpl.r_list2 = tmpl.r_list * tmpl.r_list;
            }
            tmpl.assign_velocities(1.0, rng); tmpl.compute_forces();
            for (int s = 0; s < 2000; ++s) tmpl.step_baoab(0.005, 1.0, 2.0, rng);
            double scale = L / tmpl.L;
            std::vector<uint8_t> used(N, 0);
            for (int k = 0; k < np; ++k) {
                double tx = wrap(tmpl.x[k] * scale), ty = wrap(tmpl.y[k] * scale), tz = wrap(tmpl.z[k] * scale);
                int best = -1; double bd2 = 1e30;
                for (int i = 0; i < N; ++i) {
                    if (used[i]) continue;
                    double dx = min_img(x[i] - tx), dy = min_img(y[i] - ty), dz = min_img(z[i] - tz);
                    double d2 = dx*dx + dy*dy + dz*dz;
                    if (d2 < bd2) { bd2 = d2; best = i; }
                }
                if (best >= 0) { used[best] = 1; pinned[best] = 1; }
            }
        }
    }

    void save(const std::string& path) const {
        std::ofstream out(path); out << std::setprecision(17) << N << " " << rho << " " << L << " " << eps_na << "\n";
        for (int i = 0; i < N; ++i) out << sig[i] << " " << (int)pinned[i] << " " << x[i] << " " << y[i] << " " << z[i] << "\n";
    }
    void load(const std::string& path) {
        std::ifstream in(path); if (!in) { std::cerr << "Failed to load " << path << "\n"; std::exit(1); }
        in >> N >> rho >> L >> eps_na; halfL = 0.5 * L; invL = 1.0 / L;
        sig_min = 0.5 * (1.0 + 1.0 / RATIO_SIG); sig_max = RATIO_SIG * sig_min;
        r_cut_max = XC * sig_max; r_skin = 0.35; r_list = r_cut_max + r_skin;
        r_list2 = r_list * r_list; r_reb2 = (0.48 * r_skin) * (0.48 * r_skin);
        sig.resize(N); pinned.resize(N); frozen.assign(N, 0);
        x.resize(N); y.resize(N); z.resize(N);
        vx.assign(N, 0.0); vy.assign(N, 0.0); vz.assign(N, 0.0);
        fx.assign(N, 0.0); fy.assign(N, 0.0); fz.assign(N, 0.0);
        rxb.assign(N, 0.0); ryb.assign(N, 0.0); rzb.assign(N, 0.0);
        for (int i = 0; i < N; ++i) { int p; in >> sig[i] >> p >> x[i] >> y[i] >> z[i]; pinned[i] = p; }
        cl.init(L, r_list, N); nl_valid = false;
    }
};

struct Reference {
    int N = 0; double L = 1.0, halfL = 0.5;
    std::vector<double> sig, x, y, z;
    std::vector<uint8_t> pinned;
    CellList cl;
    void init_from(const System& s) {
        N = s.N; L = s.L; halfL = s.halfL; sig = s.sig; pinned = s.pinned; x = s.x; y = s.y; z = s.z;
        cl.init(L, 0.5, N); cl.build(x, y, z);
    }
    void overlap(int i, double si, double xi, double yi, double zi, double a, double dsig,
                 int& qc_match, int& qc_blind, int& q_self) const {
        double a2 = a * a;
        double dx0 = xi - x[i]; if (dx0 > halfL) dx0 -= L; else if (dx0 < -halfL) dx0 += L;
        double dy0 = yi - y[i]; if (dy0 > halfL) dy0 -= L; else if (dy0 < -halfL) dy0 += L;
        double dz0 = zi - z[i]; if (dz0 > halfL) dz0 -= L; else if (dz0 < -halfL) dz0 += L;
        q_self = (dx0*dx0 + dy0*dy0 + dz0*dz0 <= a2) ? 1 : 0;
        qc_match = 0; qc_blind = 0;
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
                    for (int j = cl.head[cl.idx(jx, jy, jz)]; j != -1; j = cl.next[j]) {
                        if (pinned[j]) continue;
                        double dx = xi - x[j]; if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
                        double dy = yi - y[j]; if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
                        double dz = zi - z[j]; if (dz > halfL) dz -= L; else if (dz < -halfL) dz += L;
                        if (dx*dx + dy*dy + dz*dz <= a2) {
                            qc_blind = 1;
                            if (std::fabs(sig[j] - si) <= dsig) { qc_match = 1; return; }
                        }
                    }
                }
            }
        }
    }
};

static std::map<std::string, std::string> parse_args(int argc, char** argv) {
    std::map<std::string, std::string> kv;
    for (int i = 2; i < argc; ++i) {
        std::string s(argv[i]); auto p = s.find('=');
        if (p != std::string::npos) kv[s.substr(0, p)] = s.substr(p + 1);
    }
    return kv;
}
static double getd(const std::map<std::string,std::string>& kv, const std::string& k, double d){auto i=kv.find(k);return i==kv.end()?d:std::stod(i->second);}
static int geti(const std::map<std::string,std::string>& kv, const std::string& k, int d){auto i=kv.find(k);return i==kv.end()?d:std::stoi(i->second);}
static std::string gets(const std::map<std::string,std::string>& kv, const std::string& k, const std::string& d){auto i=kv.find(k);return i==kv.end()?d:i->second;}

int main(int argc, char** argv) {
    if (argc < 2) { std::cerr << "Usage: sim_nbc <seed|bulk> [key=val ...]\n"; return 1; }
    std::string mode(argv[1]); auto kv = parse_args(argc, argv);
    int N = geti(kv, "N", 1000);
    double rho = getd(kv, "rho", 1.0);
    double eps_na = getd(kv, "eps", 0.1);
    double T = getd(kv, "T", 0.18); // T_MCT = 0.176 for eps=0.1, 0.104 for eps=0.2
    double c = getd(kv, "c", 0.18);
    double dt = getd(kv, "dt", 0.005);
    double gamma = getd(kv, "gamma", 1.0);
    double t_eq0 = getd(kv, "t_eq0", 50.0);
    double t_run = getd(kv, "t_run", 200.0);
    double a_ov = getd(kv, "a", 0.25);
    double dsig = getd(kv, "dsig", 0.15);
    int swap_eq = geti(kv, "swap_eq", 1); // swap every N steps? Here attempt N swaps every swap_every steps
    int swap_every = geti(kv, "swap_every", 10);
    int swap_run = geti(kv, "swap_run", 0); // STRICTLY 0 for local dynamics! >0 only for diagnostic!
    uint64_t seed = static_cast<uint64_t>(std::stoull(gets(kv, "seed", "1")));
    std::string pin_mode = gets(kv, "pin_mode", "template");
    std::string geom = gets(kv, "geom", "slab");
    double Rs = getd(kv, "Rs", 2.5);
    double dr = getd(kv, "dr", 0.5);
    int n_out = geti(kv, "n_out", 10);
    std::string save_c0 = gets(kv, "save_c0", "");
    std::string load_c0 = gets(kv, "load_c0", "");
    std::string out_path = gets(kv, "out", "");
    RNG rng(seed);

    System sys;
    if (!load_c0.empty()) { sys.load(load_c0); N = sys.N; }
    else {
        sys.init_lattice(N, rho, eps_na, rng);
        // Gentle relax from lattice at T=1.0 then anneal with swap MC to T
        sys.assign_velocities(1.0, rng); sys.compute_forces();
        for (int s = 0; s < 2000; ++s) {
            sys.step_baoab(0.002, 1.0, 5.0, rng);
            if (swap_eq && (s + 1) % 20 == 0) sys.attempt_swaps(N, 1.0, rng);
        }
        int ncool = static_cast<int>(std::llround(20.0 / dt));
        for (int s = 0; s < ncool; ++s) {
            double Tc = 1.0 * std::pow(T / 1.0, (s + 1.0) / ncool);
            sys.step_baoab(dt, Tc, 2.0, rng);
            if (swap_eq && (s + 1) % swap_every == 0) sys.attempt_swaps(N / 2, Tc, rng);
        }
        int neq = static_cast<int>(std::llround(t_eq0 / dt));
        for (int s = 0; s < neq; ++s) {
            sys.step_baoab(dt, T, gamma, rng);
            if (swap_eq && (s + 1) % swap_every == 0) sys.attempt_swaps(N / 2, T, rng);
        }
        sys.select_pins(c, pin_mode, rng);
        if (!save_c0.empty()) sys.save(save_c0);
    }

    Reference ref; ref.init_from(sys);
    double pe_eq = sys.mobile_pe_per_particle();
    double cx = 0.5 * sys.L, cy = 0.5 * sys.L, cz = 0.5 * sys.L;

    std::vector<uint8_t> in_seed(N, 0);
    if (mode == "seed" && Rs > 0.0) {
        for (int i = 0; i < N; ++i) {
            if (sys.pinned[i]) continue;
            double dx = sys.min_img(sys.x[i] - cx), dy = sys.min_img(sys.y[i] - cy), dz = sys.min_img(sys.z[i] - cz);
            double d = (geom == "slab") ? std::fabs(dz) : std::sqrt(dx*dx + dy*dy + dz*dz);
            if (d < Rs) in_seed[i] = 1;
        }
    }
    for (int i = 0; i < N; ++i) sys.frozen[i] = (sys.pinned[i] || in_seed[i]) ? 1 : 0;

    if (swap_eq) { sys.compute_forces(); }
    // Randomize exterior at Thot = 2.0 with wall at Rs (and optional exterior swaps during prep)
    bool use_wall = (mode == "seed" && Rs > 0.0);
    double Thot = getd(kv, "Thot", 2.0);
    int nhot = static_cast<int>(std::llround(getd(kv, "t_hot", 10.0) / dt));
    int ncool = static_cast<int>(std::llround(getd(kv, "t_cool", 20.0) / dt));
    int nleq = static_cast<int>(std::llround(getd(kv, "t_liq_eq", 10.0) / dt));
    sys.nl_valid = false; sys.assign_velocities(Thot, rng); sys.compute_forces();
    for (int s = 0; s < nhot; ++s) {
        sys.step_baoab(dt, Thot, 2.0, rng, use_wall, geom, cx, cy, cz, Rs);
        if (swap_eq && (s + 1) % swap_every == 0) sys.attempt_swaps(N / 2, Thot, rng);
    }
    for (int s = 0; s < ncool; ++s) {
        double Tc = Thot * std::pow(T / Thot, (s + 1.0) / std::max(1, ncool));
        sys.step_baoab(dt, Tc, 2.0, rng, use_wall, geom, cx, cy, cz, Rs);
        if (swap_eq && (s + 1) % swap_every == 0) sys.attempt_swaps(N / 2, Tc, rng);
    }
    for (int s = 0; s < nleq; ++s) {
        sys.step_baoab(dt, T, gamma, rng, use_wall, geom, cx, cy, cz, Rs);
    }

    int n_intruder = 0;
    for (int i = 0; i < N; ++i) {
        if (sys.pinned[i] || in_seed[i]) continue;
        double dx = sys.min_img(sys.x[i] - cx), dy = sys.min_img(sys.y[i] - cy), dz = sys.min_img(sys.z[i] - cz);
        double d = (geom == "slab") ? std::fabs(dz) : std::sqrt(dx*dx + dy*dy + dz*dz);
        if (d < Rs) ++n_intruder;
    }

    std::vector<uint8_t> init_ext(N, 0);
    for (int i = 0; i < N; ++i) init_ext[i] = (!sys.pinned[i] && !in_seed[i]) ? 1 : 0;
    sys.frozen = sys.pinned; sys.nl_valid = false; sys.assign_velocities(T, rng); sys.compute_forces();

    double rmax = (geom == "slab") ? 0.5 * sys.L : std::sqrt(3.0) * 0.5 * sys.L;
    int nbins = std::max(1, static_cast<int>(std::ceil(rmax / dr)));
    std::ofstream fout; std::ostream* os = &std::cout;
    if (!out_path.empty()) { fout.open(out_path); os = &fout; }
    *os << "# model=NBC2017 mode=" << mode << " geom=" << geom << " N=" << N << " L=" << sys.L
        << " eps=" << eps_na << " T=" << T << " c=" << c << " pin_mode=" << pin_mode
        << " Rs=" << Rs << " dt=" << dt << " swap_run=" << swap_run << " n_intruder=" << n_intruder
        << " pe_eq=" << pe_eq << " a=" << a_ov << " dsig=" << dsig << "\n";
    *os << "# G t q_match q_blind q_self msd_s msd_e pe_mob T_kin\n";
    *os << "# P t r_mid n_mob q_match q_blind q_self pe_mob\n";

    std::vector<double> ux(N, 0.0), uy(N, 0.0), uz(N, 0.0);
    int total_steps = static_cast<int>(std::llround(t_run / dt));
    int stride = std::max(1, total_steps / std::max(1, n_out));
    for (int step = 0; step <= total_steps; ++step) {
        if (step % stride == 0 || step == total_steps) {
            auto pei = sys.particle_pe();
            std::vector<int> nm_b(nbins, 0);
            std::vector<double> qm_b(nbins, 0.0), qb_b(nbins, 0.0), qs_b(nbins, 0.0), pe_b(nbins, 0.0);
            double qm = 0, qb = 0, qs = 0, pem = 0, ms = 0, me = 0; int nm = 0, ns = 0, ne = 0;
            for (int i = 0; i < N; ++i) {
                if (sys.pinned[i]) continue;
                int a1, a2, a3;
                ref.overlap(i, sys.sig[i], sys.x[i], sys.y[i], sys.z[i], a_ov, dsig, a1, a2, a3);
                qm += a1; qb += a2; qs += a3; pem += pei[i]; ++nm;
                double r2 = ux[i]*ux[i] + uy[i]*uy[i] + uz[i]*uz[i];
                if (init_ext[i]) { me += r2; ++ne; } else { ms += r2; ++ns; }
                if (mode == "seed") {
                    double dx = sys.min_img(sys.x[i] - cx), dy = sys.min_img(sys.y[i] - cy), dz = sys.min_img(sys.z[i] - cz);
                    double d = (geom == "slab") ? std::fabs(dz) : std::sqrt(dx*dx + dy*dy + dz*dz);
                    int b = static_cast<int>(d / dr);
                    if (b >= 0 && b < nbins) { nm_b[b]++; qm_b[b]+=a1; qb_b[b]+=a2; qs_b[b]+=a3; pe_b[b]+=pei[i]; }
                }
            }
            *os << "G " << std::fixed << std::setprecision(2) << step * dt
                << " " << std::setprecision(5) << qm/std::max(1,nm) << " " << qb/std::max(1,nm)
                << " " << qs/std::max(1,nm) << " " << std::scientific << std::setprecision(4)
                << ms/std::max(1,ns) << " " << me/std::max(1,ne) << " " << pem/std::max(1,nm)
                << " " << std::fixed << std::setprecision(4) << sys.kinetic_temp() << "\n";
            if (mode == "seed") {
                for (int b = 0; b < nbins; ++b) {
                    if (nm_b[b] == 0) continue;
                    double inv = 1.0 / nm_b[b];
                    *os << "P " << std::fixed << std::setprecision(2) << step * dt
                        << " " << std::setprecision(3) << (b + 0.5) * dr << " " << nm_b[b]
                        << " " << std::setprecision(4) << qm_b[b]*inv << " " << qb_b[b]*inv
                        << " " << qs_b[b]*inv << " " << std::scientific << std::setprecision(4) << pe_b[b]*inv << "\n";
                }
            }
            os->flush();
        }
        if (step == total_steps) break;
        sys.step_baoab_track(dt, T, gamma, rng, ux, uy, uz);
        if (swap_run > 0 && (step + 1) % swap_every == 0) {
            sys.attempt_swaps(swap_run, T, rng);
            sys.compute_forces();
        }
    }
    return 0;
}
