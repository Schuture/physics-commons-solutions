// lj_spinodal.cpp
// Reproducible C++17 MD / HMC-US / Coexistence / Committor / FFS code for PC-002218:
// Barrierless spinodal crystal nucleation in 3D one-component short-range Lennard-Jones liquids.
//
// Compile: g++ -O3 -std=c++17 -march=native -o lj_spinodal lj_spinodal.cpp -lm
// No external libraries required.

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <complex>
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

static constexpr double PI = 3.1415926535897932384626433832795;

// ------------------------- RNG (SplitMix64 + xoshiro256**) -------------------------
struct RNG {
    uint64_t s[4];
    explicit RNG(uint64_t seed = 123456789ULL) {
        uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < 4; ++i) {
            z += 0x9e3779b97f4a7c15ULL;
            uint64_t x = z;
            x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
            x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
            s[i] = x ^ (x >> 31);
        }
        has_spare = false;
        spare = 0.0;
    }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next_u64() {
        uint64_t res = rotl(s[1] * 5, 7) * 9;
        uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return res;
    }
    inline double uniform() { return (next_u64() >> 11) * (1.0 / 9007199254740992.0); }
    inline double normal() {
        if (has_spare) { has_spare = false; return spare; }
        double u, v, r2;
        do {
            u = 2.0 * uniform() - 1.0;
            v = 2.0 * uniform() - 1.0;
            r2 = u * u + v * v;
        } while (r2 >= 1.0 || r2 == 0.0);
        double f = std::sqrt(-2.0 * std::log(r2) / r2);
        spare = v * f;
        has_spare = true;
        return u * f;
    }
    // Gamma(shape, 1) via Marsaglia & Tsang for CSVR thermostat
    double gamma_dist(double alpha) {
        if (alpha < 1.0) {
            double u = std::max(uniform(), 1e-300);
            return gamma_dist(alpha + 1.0) * std::pow(u, 1.0 / alpha);
        }
        double d = alpha - 1.0 / 3.0;
        double c = 1.0 / std::sqrt(9.0 * d);
        for (;;) {
            double x = normal();
            double v = 1.0 + c * x;
            if (v <= 0.0) continue;
            v = v * v * v;
            double u = uniform();
            if (u < 1.0 - 0.0331 * (x * x) * (x * x)) return d * v;
            if (std::log(std::max(u, 1e-300)) < 0.5 * x * x + d * (1.0 - v + std::log(v))) return d * v;
        }
    }
    double chi2(int dof) { return 2.0 * gamma_dist(0.5 * dof); }
    bool has_spare;
    double spare;
};

// ------------------------- Spherical Harmonics Y_lm (Cartesian, exact!) -------------------------
// Computes Y_{lm}(x, y, z) for unit vector (x, y, z) and m = 0..l.
// Uses associated Legendre polynomials via recurrence, and cos(m*phi), sin(m*phi) via Chebyshev!
// Avoids all trig calls. Exact to machine precision.
struct Harmonics {
    static constexpr int LMAX = 6;
    double norm4[5];
    double norm6[7];
    Harmonics() {
        auto fact = [](int n) {
            double r = 1.0;
            for (int i = 2; i <= n; ++i) r *= i;
            return r;
        };
        for (int m = 0; m <= 4; ++m)
            norm4[m] = std::sqrt(((2 * 4 + 1) / (4.0 * PI)) * fact(4 - m) / fact(4 + m));
        for (int m = 0; m <= 6; ++m)
            norm6[m] = std::sqrt(((2 * 6 + 1) / (4.0 * PI)) * fact(6 - m) / fact(6 + m));
    }
    // Given unit vector (x, y, z), fills (re[0..6], im[0..6]) for Y_{6,m} (Condon-Shortley phase).
    // Negative m satisfies Y_{l,-m} = (-1)^m Y_{l,m}^*.
    inline void eval_y6(double x, double y, double z, double re[7], double im[7]) const {
        double z2 = z * z;
        // rho^m e^{i m phi} = (x + i y)^m
        double cm[7], sm[7];
        cm[0] = 1.0; sm[0] = 0.0;
        for (int m = 1; m <= 6; ++m) {
            cm[m] = cm[m - 1] * x - sm[m - 1] * y;
            sm[m] = sm[m - 1] * x + cm[m - 1] * y;
        }
        // Associated Legendre polynomials divided by sin^m(theta), i.e., F_{l,m}(z) = P_l^m(z) / rho^m
        // With Condon-Shortley phase (-1)^m:
        // F_{m,m} = (-1)^m (2m-1)!!
        // F_{m+1,m} = z (2m+1) F_{m,m}
        // F_{l,m} = ((2l-1) z F_{l-1,m} - (l+m-1) F_{l-2,m}) / (l-m)
        // Here we only need l=6, m=0..6:
        double P0 = (231.0 * z2 * z2 * z2 - 315.0 * z2 * z2 + 105.0 * z2 - 5.0) * (1.0 / 16.0);
        double P1 = -z * (462.0 * z2 * z2 - 420.0 * z2 + 70.0) * (3.0 / 16.0); // check below!
        // Derive analytically from F_{l,m}:
        // Let's use the exact recurrence directly — zero chance of algebra typo!
        double F[7]; // F[m] = F_{6,m}(z)
        double dfact = 1.0;
        for (int m = 0; m <= 6; ++m) {
            if (m > 0) dfact *= -(2 * m - 1);
            double fmm = dfact;
            if (m == 6) {
                F[6] = fmm;
            } else {
                double f_prev2 = fmm;
                double f_prev1 = (2 * m + 1) * z * fmm;
                if (m == 5) {
                    F[5] = f_prev1;
                } else {
                    double f_cur = 0.0;
                    for (int l = m + 2; l <= 6; ++l) {
                        f_cur = ((2 * l - 1) * z * f_prev1 - (l + m - 1) * f_prev2) / (l - m);
                        f_prev2 = f_prev1;
                        f_prev1 = f_cur;
                    }
                    F[m] = f_prev1;
                }
            }
            double coef = norm6[m] * F[m];
            re[m] = coef * cm[m];
            im[m] = coef * sm[m];
        }
        (void)P0; (void)P1;
    }
    inline void eval_y4(double x, double y, double z, double re[5], double im[5]) const {
        double cm[5], sm[5];
        cm[0] = 1.0; sm[0] = 0.0;
        for (int m = 1; m <= 4; ++m) {
            cm[m] = cm[m - 1] * x - sm[m - 1] * y;
            sm[m] = sm[m - 1] * x + cm[m - 1] * y;
        }
        double dfact = 1.0;
        for (int m = 0; m <= 4; ++m) {
            if (m > 0) dfact *= -(2 * m - 1);
            double fmm = dfact;
            double val;
            if (m == 4) {
                val = fmm;
            } else {
                double f_prev2 = fmm;
                double f_prev1 = (2 * m + 1) * z * fmm;
                if (m == 3) {
                    val = f_prev1;
                } else {
                    for (int l = m + 2; l <= 4; ++l) {
                        double f_cur = ((2 * l - 1) * z * f_prev1 - (l + m - 1) * f_prev2) / (l - m);
                        f_prev2 = f_prev1;
                        f_prev1 = f_cur;
                    }
                    val = f_prev1;
                }
            }
            double coef = norm4[m] * val;
            re[m] = coef * cm[m];
            im[m] = coef * sm[m];
        }
    }
};

static const Harmonics HARM;

// ------------------------- Potential Definition -------------------------
enum class PotType { LJTS, LJFS };

struct Potential {
    PotType type = PotType::LJTS;
    double rc = 2.5;
    double rc2 = 6.25;
    double uc = 0.0;   // u_LJ(rc)
    double fc_r = 0.0; // u'_LJ(rc) (negative for attractive tail)

    void init(PotType t, double rcut) {
        type = t;
        rc = rcut;
        rc2 = rc * rc;
        double invr2 = 1.0 / rc2;
        double invr6 = invr2 * invr2 * invr2;
        uc = 4.0 * invr6 * (invr6 - 1.0);
        // du/dr = -24/r * (2 r^-12 - r^-6)
        fc_r = -(24.0 / rc) * invr6 * (2.0 * invr6 - 1.0);
    }

    inline double pair(double r2, double &f_over_r) const {
        double invr2 = 1.0 / r2;
        double invr6 = invr2 * invr2 * invr2;
        double u = 4.0 * invr6 * (invr6 - 1.0) - uc;
        f_over_r = 24.0 * invr2 * invr6 * (2.0 * invr6 - 1.0);
        if (type == PotType::LJFS) {
            double r = std::sqrt(r2);
            u -= (r - rc) * fc_r;
            f_over_r += fc_r / r; // since f = -du/dr = f_LJ + fc_r
        }
        return u;
    }
};

// ------------------------- Order Parameter Results -------------------------
struct OPResult {
    int nmax = 0;         // largest ten Wolde-Frenkel cluster size
    int nmax_coh = 0;     // largest cluster linked only by coherent bonds
    int nsolid = 0;       // total solid-like particles (tWF)
    int nclusters = 0;    // total number of tWF clusters
    int n_q6bar = 0;      // particles with Lechner-Dellago q6bar > 0.30
    int n_q6bar_hi = 0;   // particles with q6bar > 0.35
    int nmax_q6bar = 0;   // largest cluster of q6bar > 0.30
    int n_fcc = 0;        // in largest cluster: q6bar>0.30 & q4bar>0.12
    int n_hcp = 0;        // in largest cluster: q6bar>0.30 & q4bar<=0.12 & q4bar>0.06
    int n_bcc = 0;        // in largest cluster: q6bar>0.30 & q4bar<=0.06
    double Q6 = 0.0;      // global Steinhardt Q6
    double mean_q6 = 0.0; // mean local q6
    double mean_q6bar = 0.0; // mean Lechner-Dellago q6bar
    double mean_q4bar = 0.0; // mean Lechner-Dellago q4bar
    double rg_max = 0.0;  // radius of gyration of largest cluster
    double aniso_max = 1.0; // sqrt(lambda_max / lambda_min) of inertia tensor
    double rho_core = 0.0; // local density of largest cluster particles
    double f_fcc = 0.0, f_hcp = 0.0, f_bcc = 0.0; // symmetry fractions in largest cluster
    std::vector<int> cluster_sizes; // all tWF cluster sizes
    std::vector<int> nb_coh; // coherent neighbor count per particle (optional)
};

// ------------------------- Simulation System -------------------------
struct System {
    int N = 0;
    double Lx = 1.0, Ly = 1.0, Lz = 1.0; // cubic for NPT; orthorhombic for coexistence
    std::vector<double> x, y, z;
    std::vector<double> vx, vy, vz;
    std::vector<double> fx, fy, fz;
    Potential pot;
    double U = 0.0;
    double W = 0.0; // virial = (1/3) sum r.f (or anisotropic)
    double Wxx = 0.0, Wyy = 0.0, Wzz = 0.0;

    // Verlet neighbor list with cell list build
    double rlist = 2.9;
    double skin = 0.4;
    std::vector<double> x0, y0, z0;
    std::vector<std::vector<int>> nlist; // half list: j > i
    std::vector<int> head, next_atom;
    int nbuilds = 0;
    bool nlist_valid = false;

    // Cached workspaces for order parameter calculation
    std::vector<std::array<double, 7>> q6r, q6i;
    std::vector<std::array<double, 5>> q4r, q4i;
    std::vector<std::array<double, 7>> bq6r, bq6i;
    std::vector<std::array<double, 5>> bq4r, bq4i;
    std::vector<int> nn_count;
    std::vector<std::vector<int>> nn_list; // full list within r_nn
    std::vector<uint8_t> is_solid;
    std::vector<int> uf_parent, uf_sz;

    inline double V() const { return Lx * Ly * Lz; }
    inline double rho() const { return N / V(); }

    void allocate(int n) {
        N = n;
        x.assign(N, 0); y.assign(N, 0); z.assign(N, 0);
        vx.assign(N, 0); vy.assign(N, 0); vz.assign(N, 0);
        fx.assign(N, 0); fy.assign(N, 0); fz.assign(N, 0);
        x0.assign(N, 0); y0.assign(N, 0); z0.assign(N, 0);
        nlist.assign(N, {});
        next_atom.assign(N, -1);
        q6r.assign(N, {}); q6i.assign(N, {});
        q4r.assign(N, {}); q4i.assign(N, {});
        bq6r.assign(N, {}); bq6i.assign(N, {});
        bq4r.assign(N, {}); bq4i.assign(N, {});
        nn_count.assign(N, 0);
        nn_list.assign(N, {});
        is_solid.assign(N, 0);
        uf_parent.assign(N, 0);
        uf_sz.assign(N, 0);
        nlist_valid = false;
    }

    inline void min_img(double &dx, double &dy, double &dz) const {
        if (dx > 0.5 * Lx) dx -= Lx;
        else if (dx < -0.5 * Lx) dx += Lx;
        if (dy > 0.5 * Ly) dy -= Ly;
        else if (dy < -0.5 * Ly) dy += Ly;
        if (dz > 0.5 * Lz) dz -= Lz;
        else if (dz < -0.5 * Lz) dz += Lz;
    }

    void wrap_positions() {
        for (int i = 0; i < N; ++i) {
            x[i] -= Lx * std::floor(x[i] / Lx);
            y[i] -= Ly * std::floor(y[i] / Ly);
            z[i] -= Lz * std::floor(z[i] / Lz);
        }
    }

    void init_fcc(int nx, int ny, int nz, double a) {
        allocate(4 * nx * ny * nz);
        Lx = nx * a; Ly = ny * a; Lz = nz * a;
        const double basis[4][3] = {
            {0.0, 0.0, 0.0}, {0.5, 0.5, 0.0}, {0.5, 0.0, 0.5}, {0.0, 0.5, 0.5}
        };
        int idx = 0;
        for (int ix = 0; ix < nx; ++ix)
            for (int iy = 0; iy < ny; ++iy)
                for (int iz = 0; iz < nz; ++iz)
                    for (int b = 0; b < 4; ++b) {
                        x[idx] = (ix + basis[b][0]) * a;
                        y[idx] = (iy + basis[b][1]) * a;
                        z[idx] = (iz + basis[b][2]) * a;
                        ++idx;
                    }
        nlist_valid = false;
    }

    void init_fcc_N(int ntarget, double target_rho) {
        // Choose smallest cubic FCC cell grid with 4*m^3 >= ntarget (exact for 500, 1372, 2048, 4000, 6912, 8788)
        // Or rectangular (nx, ny, nz) matching ntarget EXACTLY for 500, 1000, 2000, 4000, 8000!
        int nx = 5, ny = 5, nz = 5;
        if (ntarget == 500) { nx = 5; ny = 5; nz = 5; }
        else if (ntarget == 1000) { nx = 5; ny = 5; nz = 10; } // used only before melting!
        else if (ntarget == 2000) { nx = 5; ny = 10; nz = 10; }
        else if (ntarget == 4000) { nx = 10; ny = 10; nz = 10; }
        else if (ntarget == 8000) { nx = 10; ny = 10; nz = 20; }
        else if (ntarget == 1372) { nx = 7; ny = 7; nz = 7; }
        else if (ntarget == 256) { nx = 4; ny = 4; nz = 4; }
        else if (ntarget == 864) { nx = 6; ny = 6; nz = 6; }
        else if (ntarget == 2048) { nx = 8; ny = 8; nz = 8; }
        else if (ntarget == 2916) { nx = 9; ny = 9; nz = 9; }
        else if (ntarget == 6912) { nx = 12; ny = 12; nz = 12; }
        else {
            // Simple cubic placement (melted immediately at T=2.0!)
            allocate(ntarget);
            double L = std::cbrt(ntarget / target_rho);
            Lx = Ly = Lz = L;
            int m = (int)std::ceil(std::cbrt((double)ntarget));
            double d = L / m;
            int idx = 0;
            for (int ix = 0; ix < m && idx < ntarget; ++ix)
                for (int iy = 0; iy < m && idx < ntarget; ++iy)
                    for (int iz = 0; iz < m && idx < ntarget; ++iz) {
                        x[idx] = (ix + 0.5) * d;
                        y[idx] = (iy + 0.5) * d;
                        z[idx] = (iz + 0.5) * d;
                        ++idx;
                    }
            nlist_valid = false;
            return;
        }
        // Build simple cubic box of EXACT cubic shape Lx=Ly=Lz for non-cube FCC counts (like 1000, 2000, 8000)
        // to avoid any box-shape artifact!
        if (nx == ny && ny == nz) {
            double a = std::cbrt(4.0 / target_rho);
            init_fcc(nx, ny, nz, a);
        } else {
            allocate(ntarget);
            double L = std::cbrt(ntarget / target_rho);
            Lx = Ly = Lz = L;
            int m = (int)std::ceil(std::cbrt((double)ntarget));
            double d = L / m;
            int idx = 0;
            for (int ix = 0; ix < m && idx < ntarget; ++ix)
                for (int iy = 0; iy < m && idx < ntarget; ++iy)
                    for (int iz = 0; iz < m && idx < ntarget; ++iz) {
                        x[idx] = (ix + 0.5) * d;
                        y[idx] = (iy + 0.5) * d;
                        z[idx] = (iz + 0.5) * d;
                        ++idx;
                    }
            nlist_valid = false;
        }
    }

    // Remove COM drift then fix K = 3 (N-1) T / 2. This is not a canonical momentum draw.
    void assign_velocities(double T, RNG &rng) {
        double sx = 0, sy = 0, sz = 0;
        for (int i = 0; i < N; ++i) {
            vx[i] = rng.normal(); vy[i] = rng.normal(); vz[i] = rng.normal();
            sx += vx[i]; sy += vy[i]; sz += vz[i];
        }
        sx /= N; sy /= N; sz /= N;
        double ke = 0;
        for (int i = 0; i < N; ++i) {
            vx[i] -= sx; vy[i] -= sy; vz[i] -= sz;
            ke += vx[i] * vx[i] + vy[i] * vy[i] + vz[i] * vz[i];
        }
        double target = 3.0 * (N - 1) * T;
        double s = std::sqrt(target / std::max(ke, 1e-30));
        for (int i = 0; i < N; ++i) { vx[i] *= s; vy[i] *= s; vz[i] *= s; }
    }

    inline double kinetic() const {
        double k = 0;
        for (int i = 0; i < N; ++i) k += vx[i] * vx[i] + vy[i] * vy[i] + vz[i] * vz[i];
        return 0.5 * k;
    }

    inline double T_inst() const { return 2.0 * kinetic() / (3.0 * (N - 1)); }
    inline double P_inst() const { return (2.0 * kinetic() / 3.0 + W) / V(); }
    inline double Pz_inst() const { return (sum_vz2() + Wzz) / V(); }
    inline double sum_vz2() const {
        double s = 0;
        for (int i = 0; i < N; ++i) s += vz[i] * vz[i];
        return s;
    }

    void build_nlist() {
        rlist = pot.rc + skin;
        double rl2 = rlist * rlist;
        int ncx = std::max(3, (int)std::floor(Lx / rlist));
        int ncy = std::max(3, (int)std::floor(Ly / rlist));
        int ncz = std::max(3, (int)std::floor(Lz / rlist));
        double inv_cx = ncx / Lx, inv_cy = ncy / Ly, inv_cz = ncz / Lz;
        int ncells = ncx * ncy * ncz;
        head.assign(ncells, -1);
        for (int i = 0; i < N; ++i) {
            x[i] -= Lx * std::floor(x[i] / Lx);
            y[i] -= Ly * std::floor(y[i] / Ly);
            z[i] -= Lz * std::floor(z[i] / Lz);
            int cx = std::min(ncx - 1, std::max(0, (int)(x[i] * inv_cx)));
            int cy = std::min(ncy - 1, std::max(0, (int)(y[i] * inv_cy)));
            int cz = std::min(ncz - 1, std::max(0, (int)(z[i] * inv_cz)));
            int c = (cx * ncy + cy) * ncz + cz;
            next_atom[i] = head[c];
            head[c] = i;
            nlist[i].clear();
            x0[i] = x[i]; y0[i] = y[i]; z0[i] = z[i];
        }
        // Check if box is large enough for 3x3x3 cell search; otherwise fall back to O(N^2)
        if (ncx < 3 || ncy < 3 || ncz < 3 || Lx < 2.0 * rlist || Ly < 2.0 * rlist || Lz < 2.0 * rlist) {
            for (int i = 0; i < N; ++i) {
                for (int j = i + 1; j < N; ++j) {
                    double dx = x[i] - x[j], dy = y[i] - y[j], dz = z[i] - z[j];
                    min_img(dx, dy, dz);
                    if (dx * dx + dy * dy + dz * dz < rl2) nlist[i].push_back(j);
                }
            }
        } else {
            // Avoid double-counting cells when ncx==3 etc. via deduplicated neighbor cell list
            for (int cx = 0; cx < ncx; ++cx) {
                for (int cy = 0; cy < ncy; ++cy) {
                    for (int cz = 0; cz < ncz; ++cz) {
                        int c1 = (cx * ncy + cy) * ncz + cz;
                        if (head[c1] == -1) continue;
                        int nbrs[27];
                        int nn = 0;
                        for (int ox = -1; ox <= 1; ++ox) {
                            int nx = (cx + ox + ncx) % ncx;
                            for (int oy = -1; oy <= 1; ++oy) {
                                int ny = (cy + oy + ncy) % ncy;
                                for (int oz = -1; oz <= 1; ++oz) {
                                    int nz = (cz + oz + ncz) % ncz;
                                    int c2 = (nx * ncy + ny) * ncz + nz;
                                    if (c2 < c1) continue;
                                    bool dup = false;
                                    for (int k = 0; k < nn; ++k) if (nbrs[k] == c2) { dup = true; break; }
                                    if (!dup) nbrs[nn++] = c2;
                                }
                            }
                        }
                        for (int i = head[c1]; i != -1; i = next_atom[i]) {
                            double xi = x[i], yi = y[i], zi = z[i];
                            for (int k = 0; k < nn; ++k) {
                                int c2 = nbrs[k];
                                for (int j = head[c2]; j != -1; j = next_atom[j]) {
                                    if (c2 == c1 && j <= i) continue;
                                    double dx = xi - x[j], dy = yi - y[j], dz = zi - z[j];
                                    min_img(dx, dy, dz);
                                    if (dx * dx + dy * dy + dz * dz < rl2) {
                                        if (i < j) nlist[i].push_back(j);
                                        else nlist[j].push_back(i);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        ++nbuilds;
        nlist_valid = true;
    }

    inline bool need_rebuild() const {
        if (!nlist_valid) return true;
        double thr2 = 0.25 * skin * skin;
        for (int i = 0; i < N; ++i) {
            double dx = x[i] - x0[i], dy = y[i] - y0[i], dz = z[i] - z0[i];
            min_img(dx, dy, dz);
            if (dx * dx + dy * dy + dz * dz > thr2) return true;
        }
        return false;
    }

    void compute_forces() {
        if (need_rebuild()) build_nlist();
        std::fill(fx.begin(), fx.end(), 0.0);
        std::fill(fy.begin(), fy.end(), 0.0);
        std::fill(fz.begin(), fz.end(), 0.0);
        double u = 0.0, wxx = 0.0, wyy = 0.0, wzz = 0.0;
        const double rc2 = pot.rc2;
        for (int i = 0; i < N; ++i) {
            double xi = x[i], yi = y[i], zi = z[i];
            double fxi = 0.0, fyi = 0.0, fzi = 0.0;
            const auto &nl = nlist[i];
            for (int j : nl) {
                double dx = xi - x[j], dy = yi - y[j], dz = zi - z[j];
                min_img(dx, dy, dz);
                double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 < rc2) {
                    double fr;
                    u += pot.pair(r2, fr);
                    double fxij = fr * dx, fyij = fr * dy, fzij = fr * dz;
                    fxi += fxij; fyi += fyij; fzi += fzij;
                    fx[j] -= fxij; fy[j] -= fyij; fz[j] -= fzij;
                    wxx += dx * fxij;
                    wyy += dy * fyij;
                    wzz += dz * fzij;
                }
            }
            fx[i] += fxi; fy[i] += fyi; fz[i] += fzi;
        }
        U = u;
        Wxx = wxx; Wyy = wyy; Wzz = wzz;
        W = (wxx + wyy + wzz) / 3.0;
    }

    // Energy only (for MC volume moves; uses brute cell list for exactness)
    double compute_energy_direct() {
        double rc2 = pot.rc2;
        double u = 0.0;
        int ncx = std::max(3, (int)std::floor(Lx / pot.rc));
        int ncy = std::max(3, (int)std::floor(Ly / pot.rc));
        int ncz = std::max(3, (int)std::floor(Lz / pot.rc));
        if (ncx < 3 || ncy < 3 || ncz < 3 || Lx < 2.0 * pot.rc || Ly < 2.0 * pot.rc || Lz < 2.0 * pot.rc) {
            for (int i = 0; i < N; ++i)
                for (int j = i + 1; j < N; ++j) {
                    double dx = x[i] - x[j], dy = y[i] - y[j], dz = z[i] - z[j];
                    min_img(dx, dy, dz);
                    double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 < rc2) { double fr; u += pot.pair(r2, fr); }
                }
            return u;
        }
        double inv_cx = ncx / Lx, inv_cy = ncy / Ly, inv_cz = ncz / Lz;
        head.assign(ncx * ncy * ncz, -1);
        for (int i = 0; i < N; ++i) {
            double xi = x[i] - Lx * std::floor(x[i] / Lx);
            double yi = y[i] - Ly * std::floor(y[i] / Ly);
            double zi = z[i] - Lz * std::floor(z[i] / Lz);
            int cx = std::min(ncx - 1, std::max(0, (int)(xi * inv_cx)));
            int cy = std::min(ncy - 1, std::max(0, (int)(yi * inv_cy)));
            int cz = std::min(ncz - 1, std::max(0, (int)(zi * inv_cz)));
            int c = (cx * ncy + cy) * ncz + cz;
            next_atom[i] = head[c]; head[c] = i;
        }
        for (int cx = 0; cx < ncx; ++cx)
            for (int cy = 0; cy < ncy; ++cy)
                for (int cz = 0; cz < ncz; ++cz) {
                    int c1 = (cx * ncy + cy) * ncz + cz;
                    if (head[c1] == -1) continue;
                    int nbrs[27]; int nn = 0;
                    for (int ox = -1; ox <= 1; ++ox) {
                        int nx = (cx + ox + ncx) % ncx;
                        for (int oy = -1; oy <= 1; ++oy) {
                            int ny = (cy + oy + ncy) % ncy;
                            for (int oz = -1; oz <= 1; ++oz) {
                                int nz = (cz + oz + ncz) % ncz;
                                int c2 = (nx * ncy + ny) * ncz + nz;
                                if (c2 < c1) continue;
                                bool dup = false;
                                for (int k = 0; k < nn; ++k) if (nbrs[k] == c2) { dup = true; break; }
                                if (!dup) nbrs[nn++] = c2;
                            }
                        }
                    }
                    for (int i = head[c1]; i != -1; i = next_atom[i])
                        for (int k = 0; k < nn; ++k) {
                            int c2 = nbrs[k];
                            for (int j = head[c2]; j != -1; j = next_atom[j]) {
                                if (c2 == c1 && j <= i) continue;
                                double dx = x[i] - x[j], dy = y[i] - y[j], dz = z[i] - z[j];
                                min_img(dx, dy, dz);
                                double r2 = dx * dx + dy * dy + dz * dz;
                                if (r2 < rc2) { double fr; u += pot.pair(r2, fr); }
                            }
                        }
                }
        return u;
    }

    // Velocity-Verlet single step (NVE)
    void step_vv(double dt) {
        double hdt = 0.5 * dt;
        for (int i = 0; i < N; ++i) {
            vx[i] += hdt * fx[i];
            vy[i] += hdt * fy[i];
            vz[i] += hdt * fz[i];
            x[i] += dt * vx[i];
            y[i] += dt * vy[i];
            z[i] += dt * vz[i];
        }
        compute_forces();
        for (int i = 0; i < N; ++i) {
            vx[i] += hdt * fx[i];
            vy[i] += hdt * fy[i];
            vz[i] += hdt * fz[i];
        }
    }

    // CSVR (Bussi-Donadio-Parrinello 2007) exact canonical thermostat
    void apply_csvr(double T, double dt, double tauT, RNG &rng) {
        if (tauT <= 0.0) return;
        int dof = 3 * (N - 1);
        double K = kinetic();
        double K_bar = 0.5 * dof * T;
        if (K <= 1e-30) { assign_velocities(T, rng); return; }
        double c = std::exp(-dt / tauT);
        double R = rng.normal();
        double sumR2 = rng.chi2(dof - 1);
        double Knew = K * (c + (K_bar / (dof * K)) * (1.0 - c) * (R * R + sumR2)
                           + 2.0 * R * std::sqrt(c * (1.0 - c) * K_bar / (dof * K)));
        double alpha = std::sqrt(std::max(0.0, Knew) / K);
        for (int i = 0; i < N; ++i) { vx[i] *= alpha; vy[i] *= alpha; vz[i] *= alpha; }
    }

    // Berendsen thermostat (for sensitivity comparison only)
    void apply_berendsen_T(double T, double dt, double tauT) {
        if (tauT <= 0.0) return;
        double Ti = T_inst();
        if (Ti <= 1e-30) return;
        double lam = std::sqrt(std::max(0.1, 1.0 + (dt / tauT) * (T / Ti - 1.0)));
        for (int i = 0; i < N; ++i) { vx[i] *= lam; vy[i] *= lam; vz[i] *= lam; }
    }

    // Stochastic cell rescaling barostat (Bernetti & Bussi 2020, JCP 153, 114107) — isotropic cubic
    void apply_crescale(double T, double P0, double dt, double tauP, double betaT, RNG &rng) {
        if (tauP <= 0.0) return;
        double vol = V();
        double Pi = P_inst();
        double d_eps = (betaT * dt / tauP) * (Pi - P0)
                     + std::sqrt(2.0 * T * betaT * dt / (vol * tauP)) * rng.normal();
        d_eps = std::clamp(d_eps, -0.05, 0.05);
        double s = std::exp(d_eps / 3.0);
        Lx *= s; Ly *= s; Lz *= s;
        for (int i = 0; i < N; ++i) { x[i] *= s; y[i] *= s; z[i] *= s; }
        // Rescale neighbor reference positions too to avoid spurious rebuilds
        for (int i = 0; i < N; ++i) { x0[i] *= s; y0[i] *= s; z0[i] *= s; }
        if (Lx * 0.5 < pot.rc || std::fabs(s - 1.0) > 0.005) { nlist_valid = false; }
        // Note: velocities kept unscaled? Wait — Bernetti & Bussi scale v -> v / s; with CSVR active both converge,
        // scaling v -> v / s preserves phase space volume Jacobian!
        double inv_s = 1.0 / s;
        for (int i = 0; i < N; ++i) { vx[i] *= inv_s; vy[i] *= inv_s; vz[i] *= inv_s; }
    }

    // Berendsen barostat (for sensitivity comparison only)
    void apply_berendsen_P(double P0, double dt, double tauP, double betaT) {
        if (tauP <= 0.0) return;
        double Pi = P_inst();
        double mu3 = std::clamp(1.0 + (betaT * dt / tauP) * (Pi - P0), 0.95, 1.05);
        double s = std::cbrt(mu3);
        Lx *= s; Ly *= s; Lz *= s;
        for (int i = 0; i < N; ++i) { x[i] *= s; y[i] *= s; z[i] *= s; x0[i] *= s; y0[i] *= s; z0[i] *= s; }
    }

    // Anisotropic z-only C-rescale barostat (for NPzT direct coexistence!)
    void apply_crescale_z(double T, double P0, double dt, double tauP, double betaT, RNG &rng) {
        if (tauP <= 0.0) return;
        double vol = V();
        double Pz = Pz_inst();
        double d_eps = (betaT * dt / tauP) * (Pz - P0)
                     + std::sqrt(2.0 * T * betaT * dt / (vol * tauP)) * rng.normal();
        d_eps = std::clamp(d_eps, -0.03, 0.03);
        double s = std::exp(d_eps);
        Lz *= s;
        double inv_s = 1.0 / s;
        for (int i = 0; i < N; ++i) { z[i] *= s; z0[i] *= s; vz[i] *= inv_s; }
    }

    // Remove drift (optional safety)
    void zero_com_vel() {
        double sx = 0, sy = 0, sz = 0;
        for (int i = 0; i < N; ++i) { sx += vx[i]; sy += vy[i]; sz += vz[i]; }
        sx /= N; sy /= N; sz /= N;
        for (int i = 0; i < N; ++i) { vx[i] -= sx; vy[i] -= sy; vz[i] -= sz; }
    }

    // Save / load snapshot
    bool save_cfg(const std::string &path) const {
        std::ofstream f(path, std::ios::binary);
        if (!f) return false;
        f.write(reinterpret_cast<const char*>(&N), sizeof(N));
        f.write(reinterpret_cast<const char*>(&Lx), sizeof(Lx));
        f.write(reinterpret_cast<const char*>(&Ly), sizeof(Ly));
        f.write(reinterpret_cast<const char*>(&Lz), sizeof(Lz));
        f.write(reinterpret_cast<const char*>(x.data()), N * sizeof(double));
        f.write(reinterpret_cast<const char*>(y.data()), N * sizeof(double));
        f.write(reinterpret_cast<const char*>(z.data()), N * sizeof(double));
        f.write(reinterpret_cast<const char*>(vx.data()), N * sizeof(double));
        f.write(reinterpret_cast<const char*>(vy.data()), N * sizeof(double));
        f.write(reinterpret_cast<const char*>(vz.data()), N * sizeof(double));
        return true;
    }

    bool load_cfg(const std::string &path) {
        std::ifstream f(path, std::ios::binary);
        if (!f) return false;
        int n;
        f.read(reinterpret_cast<char*>(&n), sizeof(n));
        allocate(n);
        f.read(reinterpret_cast<char*>(&Lx), sizeof(Lx));
        f.read(reinterpret_cast<char*>(&Ly), sizeof(Ly));
        f.read(reinterpret_cast<char*>(&Lz), sizeof(Lz));
        f.read(reinterpret_cast<char*>(x.data()), N * sizeof(double));
        f.read(reinterpret_cast<char*>(y.data()), N * sizeof(double));
        f.read(reinterpret_cast<char*>(z.data()), N * sizeof(double));
        f.read(reinterpret_cast<char*>(vx.data()), N * sizeof(double));
        f.read(reinterpret_cast<char*>(vy.data()), N * sizeof(double));
        f.read(reinterpret_cast<char*>(vz.data()), N * sizeof(double));
        nlist_valid = false;
        return true;
    }

    // ---------------- Union-Find ----------------
    int uf_find(int a) {
        while (uf_parent[a] != a) {
            uf_parent[a] = uf_parent[uf_parent[a]];
            a = uf_parent[a];
        }
        return a;
    }
    void uf_union(int a, int b) {
        a = uf_find(a); b = uf_find(b);
        if (a == b) return;
        if (uf_sz[a] < uf_sz[b]) std::swap(a, b);
        uf_parent[b] = a;
        uf_sz[a] += uf_sz[b];
    }

    // ---------------- Order Parameters (tWF + Q6 + Lechner-Dellago q6bar/q4bar) ----------------
    OPResult compute_ops(double r_nn = 1.4, double c_th = 0.5, int n_b = 7, bool need_morphology = false, bool need_q4 = true) {
        OPResult res;
        double rnn2 = r_nn * r_nn;
        for (int i = 0; i < N; ++i) {
            nn_list[i].clear();
            q6r[i].fill(0.0); q6i[i].fill(0.0);
            if (need_q4) { q4r[i].fill(0.0); q4i[i].fill(0.0); }
        }
        double Q6r[7] = {0}, Q6i[7] = {0};
        long long nbonds = 0;

        // Build neighbor pairs within r_nn using cell list (handles arbitrary r_nn <= pot.rc+skin; always exact!)
        if (!nlist_valid) build_nlist();
        if (r_nn <= rlist) {
            for (int i = 0; i < N; ++i) {
                double xi = x[i], yi = y[i], zi = z[i];
                for (int j : nlist[i]) {
                    double dx = x[j] - xi, dy = y[j] - yi, dz = z[j] - zi;
                    min_img(dx, dy, dz);
                    double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 < rnn2) {
                        double invr = 1.0 / std::sqrt(r2);
                        double ux = dx * invr, uy = dy * invr, uz = dz * invr;
                        double re6[7], im6[7];
                        HARM.eval_y6(ux, uy, uz, re6, im6);
                        // Y_{6,m}(-u) = (+1)^6 Y_{6,m}(u) = Y_{6,m}(u) (even l!)
                        for (int m = 0; m <= 6; ++m) {
                            q6r[i][m] += re6[m]; q6i[i][m] += im6[m];
                            q6r[j][m] += re6[m]; q6i[j][m] += im6[m];
                            Q6r[m] += re6[m];    Q6i[m] += im6[m];
                        }
                        if (need_q4) {
                            double re4[5], im4[5];
                            HARM.eval_y4(ux, uy, uz, re4, im4);
                            for (int m = 0; m <= 4; ++m) {
                                q4r[i][m] += re4[m]; q4i[i][m] += im4[m];
                                q4r[j][m] += re4[m]; q4i[j][m] += im4[m];
                            }
                        }
                        nn_list[i].push_back(j);
                        nn_list[j].push_back(i);
                        ++nbonds;
                    }
                }
            }
        }

        // Global Q6 (note: sum_{m=-6}^6 |Q_{6m}|^2 = |Q_{6,0}|^2 + 2 sum_{m=1}^6 |Q_{6,m}|^2)
        if (nbonds > 0) {
            double invb = 1.0 / nbonds;
            double s = (Q6r[0] * Q6r[0] + Q6i[0] * Q6i[0]) * invb * invb;
            for (int m = 1; m <= 6; ++m)
                s += 2.0 * (Q6r[m] * Q6r[m] + Q6i[m] * Q6i[m]) * invb * invb;
            res.Q6 = std::sqrt((4.0 * PI / 13.0) * s);
        }

        // Normalize q6 and compute local q6(i)
        std::vector<double> norm_inv(N, 0.0);
        double sum_q6 = 0.0;
        for (int i = 0; i < N; ++i) {
            int nn = (int)nn_list[i].size();
            nn_count[i] = nn;
            if (nn > 0) {
                double invn = 1.0 / nn;
                for (int m = 0; m <= 6; ++m) { q6r[i][m] *= invn; q6i[i][m] *= invn; }
                double s = q6r[i][0] * q6r[i][0] + q6i[i][0] * q6i[i][0];
                for (int m = 1; m <= 6; ++m)
                    s += 2.0 * (q6r[i][m] * q6r[i][m] + q6i[i][m] * q6i[i][m]);
                double nrm = std::sqrt(std::max(s, 1e-30));
                norm_inv[i] = 1.0 / nrm;
                sum_q6 += std::sqrt((4.0 * PI / 13.0) * s);
                if (need_q4) {
                    for (int m = 0; m <= 4; ++m) { q4r[i][m] *= invn; q4i[i][m] *= invn; }
                }
            }
        }
        res.mean_q6 = sum_q6 / N;

        // Lechner-Dellago averaged q6bar, q4bar
        double sum_q6b = 0.0, sum_q4b = 0.0;
        std::vector<double> q6bar(N, 0.0), q4bar(N, 0.0);
        for (int i = 0; i < N; ++i) {
            int nn = nn_count[i];
            double invw = 1.0 / (nn + 1);
            double tr6[7], ti6[7];
            for (int m = 0; m <= 6; ++m) { tr6[m] = q6r[i][m]; ti6[m] = q6i[i][m]; }
            for (int j : nn_list[i])
                for (int m = 0; m <= 6; ++m) { tr6[m] += q6r[j][m]; ti6[m] += q6i[j][m]; }
            double s6 = (tr6[0] * tr6[0] + ti6[0] * ti6[0]) * invw * invw;
            for (int m = 1; m <= 6; ++m)
                s6 += 2.0 * (tr6[m] * tr6[m] + ti6[m] * ti6[m]) * invw * invw;
            q6bar[i] = std::sqrt((4.0 * PI / 13.0) * s6);
            sum_q6b += q6bar[i];
            if (q6bar[i] > 0.30) ++res.n_q6bar;
            if (q6bar[i] > 0.35) ++res.n_q6bar_hi;

            if (need_q4) {
                double tr4[5], ti4[5];
                for (int m = 0; m <= 4; ++m) { tr4[m] = q4r[i][m]; ti4[m] = q4i[i][m]; }
                for (int j : nn_list[i])
                    for (int m = 0; m <= 4; ++m) { tr4[m] += q4r[j][m]; ti4[m] += q4i[j][m]; }
                double s4 = (tr4[0] * tr4[0] + ti4[0] * ti4[0]) * invw * invw;
                for (int m = 1; m <= 4; ++m)
                    s4 += 2.0 * (tr4[m] * tr4[m] + ti4[m] * ti4[m]) * invw * invw;
                q4bar[i] = std::sqrt((4.0 * PI / 9.0) * s4);
                sum_q4b += q4bar[i];
            }
        }
        res.mean_q6bar = sum_q6b / N;
        res.mean_q4bar = need_q4 ? (sum_q4b / N) : 0.0;

        // ten Wolde-Frenkel bond coherence dot product c_ij = Re(q6tilde(i) . q6tilde^*(j))
        // Note: q_{6,-m} = (-1)^m q_{6,m}^*, so sum_{m=-6}^6 q_i q_j^* = Re(q_{i0} q_{j0}^*) + 2 sum_{m=1}^6 Re(q_{im} q_{jm}^*)
        std::vector<int> coh_cnt(N, 0);
        for (int i = 0; i < N; ++i) {
            if (nn_count[i] == 0) continue;
            for (int j : nn_list[i]) {
                if (j <= i) continue;
                double dot = q6r[i][0] * q6r[j][0] + q6i[i][0] * q6i[j][0];
                for (int m = 1; m <= 6; ++m)
                    dot += 2.0 * (q6r[i][m] * q6r[j][m] + q6i[i][m] * q6i[j][m]);
                dot *= norm_inv[i] * norm_inv[j];
                if (dot > c_th) {
                    ++coh_cnt[i];
                    ++coh_cnt[j];
                }
            }
        }
        int nsol = 0;
        for (int i = 0; i < N; ++i) {
            is_solid[i] = (coh_cnt[i] >= n_b) ? 1 : 0;
            nsol += is_solid[i];
            uf_parent[i] = i;
            uf_sz[i] = is_solid[i];
        }
        res.nsolid = nsol;

        // Cluster solid-like particles within r_nn
        for (int i = 0; i < N; ++i) {
            if (!is_solid[i]) continue;
            for (int j : nn_list[i]) {
                if (j > i && is_solid[j]) uf_union(i, j);
            }
        }
        int nmax = 0, root_max = -1;
        res.cluster_sizes.clear();
        for (int i = 0; i < N; ++i) {
            if (is_solid[i] && uf_parent[i] == i) {
                int s = uf_sz[i];
                res.cluster_sizes.push_back(s);
                if (s > nmax) { nmax = s; root_max = i; }
            }
        }
        res.nmax = nmax;
        res.nclusters = (int)res.cluster_sizes.size();

        // Also largest cluster of q6bar > 0.30 (alternative classifier on the same coordinates)
        std::vector<int> p2(N), sz2(N);
        auto find2 = [&](int a) {
            while (p2[a] != a) { p2[a] = p2[p2[a]]; a = p2[a]; }
            return a;
        };
        for (int i = 0; i < N; ++i) { p2[i] = i; sz2[i] = (q6bar[i] > 0.30) ? 1 : 0; }
        for (int i = 0; i < N; ++i) {
            if (q6bar[i] <= 0.30) continue;
            for (int j : nn_list[i]) {
                if (j > i && q6bar[j] > 0.30) {
                    int a = find2(i), b = find2(j);
                    if (a != b) { if (sz2[a] < sz2[b]) std::swap(a, b); p2[b] = a; sz2[a] += sz2[b]; }
                }
            }
        }
        int nmax2 = 0;
        for (int i = 0; i < N; ++i) if (q6bar[i] > 0.30 && p2[i] == i && sz2[i] > nmax2) nmax2 = sz2[i];
        res.nmax_q6bar = nmax2;

        // Optional morphology & polymorph fractions of largest tWF cluster
        if (need_morphology && nmax >= 3 && root_max >= 0) {
            std::vector<int> members;
            members.reserve(nmax);
            for (int i = 0; i < N; ++i)
                if (is_solid[i] && uf_find(i) == root_max) members.push_back(i);
            // Unwrap cluster relative to members[0] using BFS
            std::vector<double> ux(nmax, 0), uy(nmax, 0), uz(nmax, 0);
            std::vector<uint8_t> vis(nmax, 0);
            std::vector<int> g2l(N, -1);
            for (int k = 0; k < nmax; ++k) g2l[members[k]] = k;
            std::vector<int> queue;
            queue.push_back(0); vis[0] = 1;
            ux[0] = x[members[0]]; uy[0] = y[members[0]]; uz[0] = z[members[0]];
            for (size_t qi = 0; qi < queue.size(); ++qi) {
                int k = queue[qi];
                int gi = members[k];
                for (int gj : nn_list[gi]) {
                    int kj = g2l[gj];
                    if (kj >= 0 && !vis[kj]) {
                        double dx = x[gj] - x[gi], dy = y[gj] - y[gi], dz = z[gj] - z[gi];
                        min_img(dx, dy, dz);
                        ux[kj] = ux[k] + dx; uy[kj] = uy[k] + dy; uz[kj] = uz[k] + dz;
                        vis[kj] = 1;
                        queue.push_back(kj);
                    }
                }
            }
            double cx = 0, cy = 0, cz = 0;
            for (int k = 0; k < nmax; ++k) { cx += ux[k]; cy += uy[k]; cz += uz[k]; }
            cx /= nmax; cy /= nmax; cz /= nmax;
            double I[3][3] = {{0}};
            double rg2 = 0.0;
            double sum_rho = 0.0;
            int n_fcc = 0, n_hcp = 0, n_bcc = 0;
            for (int k = 0; k < nmax; ++k) {
                double rx = ux[k] - cx, ry = uy[k] - cy, rz = uz[k] - cz;
                double r2 = rx * rx + ry * ry + rz * rz;
                rg2 += r2;
                I[0][0] += r2 - rx * rx; I[0][1] -= rx * ry; I[0][2] -= rx * rz;
                I[1][1] += r2 - ry * ry; I[1][2] -= ry * rz; I[2][2] += r2 - rz * rz;
                int gi = members[k];
                sum_rho += nn_count[gi] / ((4.0 / 3.0) * PI * r_nn * r_nn * r_nn);
                if (q4bar[gi] > 0.14) ++n_fcc;
                else if (q4bar[gi] > 0.06) ++n_hcp;
                else ++n_bcc;
            }
            I[1][0] = I[0][1]; I[2][0] = I[0][2]; I[2][1] = I[1][2];
            res.rg_max = std::sqrt(rg2 / nmax);
            res.rho_core = sum_rho / nmax;
            res.f_fcc = (double)n_fcc / nmax;
            res.f_hcp = (double)n_hcp / nmax;
            res.f_bcc = (double)n_bcc / nmax;
            // Jacobi eigenvalues of symmetric 3x3 I
            double A[3][3];
            for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) A[a][b] = I[a][b];
            for (int it = 0; it < 30; ++it) {
                int p = 0, q = 1;
                double mx = std::fabs(A[0][1]);
                if (std::fabs(A[0][2]) > mx) { mx = std::fabs(A[0][2]); p = 0; q = 2; }
                if (std::fabs(A[1][2]) > mx) { mx = std::fabs(A[1][2]); p = 1; q = 2; }
                if (mx < 1e-12) break;
                double diff = A[q][q] - A[p][p];
                double t = (std::fabs(diff) < 1e-15) ? 1.0 :
                    ((diff >= 0 ? 1.0 : -1.0) / (std::fabs(diff) / (2.0 * A[p][q]) + std::sqrt(1.0 + (diff * diff) / (4.0 * A[p][q] * A[p][q]))));
                double c = 1.0 / std::sqrt(1.0 + t * t), s = t * c;
                double app = A[p][p], aqq = A[q][q], apq = A[p][q];
                A[p][p] = c * c * app - 2 * s * c * apq + s * s * aqq;
                A[q][q] = s * s * app + 2 * s * c * apq + c * c * aqq;
                A[p][q] = A[q][p] = 0.0;
                int r = 3 - p - q;
                double arp = A[r][p], arq = A[r][q];
                A[r][p] = A[p][r] = c * arp - s * arq;
                A[r][q] = A[q][r] = s * arp + c * arq;
            }
            double ev[3] = {A[0][0], A[1][1], A[2][2]};
            std::sort(ev, ev + 3);
            res.aniso_max = (ev[0] > 1e-12) ? std::sqrt(ev[2] / ev[0]) : 1.0;
        }
        return res;
    }

    // Fast static structure factor S(k) shell average + max peak S_max over discrete k-vectors in [kmin, kmax]
    void compute_Sk_shell(double kmin, double kmax, int nmax_vecs, double &S_avg, double &S_max, double &k_max) const {
        double dk = 2.0 * PI / Lx; // cubic box assumed
        int m_hi = (int)std::ceil(kmax / dk);
        int count = 0;
        double s_sum = 0.0, s_mx = 0.0, km = 0.0;
        // Deterministic subsample for large boxes so cost stays O(N * nmax_vecs)
        int step = 1;
        // Count approximate shell vectors: 4*pi*m^2*dm / 2 (half space)
        double m_mid = 0.5 * (kmin + kmax) / dk;
        double est = 2.0 * PI * m_mid * m_mid * ((kmax - kmin) / dk);
        if (est > nmax_vecs * 1.5) step = std::max(1, (int)std::cbrt(est / nmax_vecs));
        for (int mx = 0; mx <= m_hi; mx += step) {
            for (int my = (mx == 0 ? 0 : -m_hi); my <= m_hi; my += step) {
                for (int mz = (mx == 0 && my == 0 ? 1 : -m_hi); mz <= m_hi; mz += step) {
                    if (mx == 0 && my == 0 && mz <= 0) continue;
                    double kx = dk * mx, ky = dk * my, kz = dk * mz;
                    double k = std::sqrt(kx * kx + ky * ky + kz * kz);
                    if (k < kmin || k > kmax) continue;
                    double cr = 0.0, ci = 0.0;
                    for (int i = 0; i < N; ++i) {
                        double ph = kx * x[i] + ky * y[i] + kz * z[i];
                        cr += std::cos(ph);
                        ci += std::sin(ph);
                    }
                    double sk = (cr * cr + ci * ci) / N;
                    s_sum += sk;
                    if (sk > s_mx) { s_mx = sk; km = k; }
                    ++count;
                }
            }
        }
        S_avg = (count > 0) ? (s_sum / count) : 0.0;
        S_max = s_mx;
        k_max = km;
    }

    // Specific k-bins S(k) curve for spinodal mode growth analysis (returns averages across bins)
    std::vector<double> compute_Sk_bins(const std::vector<std::array<double,3>> &kvecs) const {
        std::vector<double> out(kvecs.size(), 0.0);
        for (size_t b = 0; b < kvecs.size(); ++b) {
            double kx = kvecs[b][0], ky = kvecs[b][1], kz = kvecs[b][2];
            double cr = 0.0, ci = 0.0;
            for (int i = 0; i < N; ++i) {
                double ph = kx * x[i] + ky * y[i] + kz * z[i];
                cr += std::cos(ph);
                ci += std::sin(ph);
            }
            out[b] = (cr * cr + ci * ci) / N;
        }
        return out;
    }

    // Compute radial distribution function g(r) (normalized)
    std::vector<double> compute_gr(double rmax, int nbins) const {
        std::vector<double> hist(nbins, 0.0);
        double dr = rmax / nbins;
        for (int i = 0; i < N; ++i)
            for (int j = i + 1; j < N; ++j) {
                double dx = x[i] - x[j], dy = y[i] - y[j], dz = z[i] - z[j];
                min_img(dx, dy, dz);
                double r = std::sqrt(dx * dx + dy * dy + dz * dz);
                if (r < rmax) {
                    int b = (int)(r / dr);
                    if (b < nbins) hist[b] += 2.0;
                }
            }
        double rho_ = rho();
        for (int b = 0; b < nbins; ++b) {
            double r1 = b * dr, r2 = (b + 1) * dr;
            double vshell = (4.0 / 3.0) * PI * (r2 * r2 * r2 - r1 * r1 * r1);
            hist[b] /= (N * rho_ * vshell);
        }
        return hist;
    }

    // Self-intermediate scattering function F_s(k, t) using isotropic sinc average
    static double compute_Fs(const std::vector<double> &xu, const std::vector<double> &yu, const std::vector<double> &zu,
                             const std::vector<double> &xu0, const std::vector<double> &yu0, const std::vector<double> &zu0,
                             double k) {
        int n = (int)xu.size();
        double s = 0.0;
        for (int i = 0; i < n; ++i) {
            double dx = xu[i] - xu0[i], dy = yu[i] - yu0[i], dz = zu[i] - zu0[i];
            double kr = k * std::sqrt(dx * dx + dy * dy + dz * dz);
            s += (kr < 1e-6) ? 1.0 : (std::sin(kr) / kr);
        }
        return s / n;
    }
};

// ------------------------- CLI Helpers -------------------------
struct Args {
    std::string mode = "test";
    std::string pot = "ljts";
    double rc = 2.5;
    int N = 1000;
    double T = 0.65;
    double T_eq = 1.5;
    double P = 5.68;
    double dt = 0.005;
    double tauT = 0.5;
    double tauP = 2.0;
    double betaT = 0.1;
    std::string thermo = "csvr";   // csvr | berendsen | nve
    std::string baro = "crescale"; // crescale | berendsen | none
    double r_nn = 1.40;
    double c_th = 0.50;
    int n_b = 10;
    int eq_steps = 4000;
    int prod_steps = 20000;
    int sample_every = 20;
    int nseeds = 10;
    uint64_t seed = 1001;
    double rho_init = 0.98;
    // Umbrella sampling / HMC
    std::string bias_op = "nmax"; // nmax | Q6 | nq6bar | u | none
    double k_bias = 0.15;
    double op0 = 0.0;
    int hmc_steps = 10;   // NVE MD steps per HMC move
    int vol_every = 2;    // MC volume moves per HMC cycle
    double dv_max = 0.015; // relative ln(V) MC step
    int us_eq = 2000;
    int us_prod = 10000;
    std::string init_cfg = "";
    std::string save_cfg = "";
    std::string out_file = "";
    // Coexistence
    int cx_nx = 6, cx_ny = 6, cx_nz_sol = 6, cx_nz_liq = 8;
    // MFPT / FFS / Committor
    int n_thresh = 60;
    double q6_thresh = 0.20;
    double k_fs = 7.0;
    int n_shots = 30;
    int n_liq_thresh = 10;
    int n_xtal_thresh = 80;
    double ffs_lam0 = 15;
    std::string ffs_lams = "15,25,35,50,70,100";
    int ffs_n0 = 200;
    int ffs_M = 200;
    int save_ts_n = -1;
    std::string save_ts_path = "";
    double quench_steps = 0;
    int quench_t = 0;
    int nmax_kvecs = 200;
    double kmin = 5.0, kmax = 9.0;
    // US only. Set to 1 to reproduce the two historical proposal defects.
    bool archived_us = false;
};

Args parse_args(int argc, char **argv) {
    Args a;
    for (int i = 1; i < argc; ++i) {
        std::string k = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << k << "\n"; std::exit(1); }
            return argv[++i];
        };
        if (k == "--mode") a.mode = next();
        else if (k == "--pot") a.pot = next();
        else if (k == "--rc") a.rc = std::stod(next());
        else if (k == "--N") a.N = std::stoi(next());
        else if (k == "--T") a.T = std::stod(next());
        else if (k == "--T_eq") a.T_eq = std::stod(next());
        else if (k == "--P") a.P = std::stod(next());
        else if (k == "--dt") a.dt = std::stod(next());
        else if (k == "--tauT") a.tauT = std::stod(next());
        else if (k == "--tauP") a.tauP = std::stod(next());
        else if (k == "--betaT") a.betaT = std::stod(next());
        else if (k == "--thermo") a.thermo = next();
        else if (k == "--baro") a.baro = next();
        else if (k == "--r_nn") a.r_nn = std::stod(next());
        else if (k == "--c_th") a.c_th = std::stod(next());
        else if (k == "--n_b") a.n_b = std::stoi(next());
        else if (k == "--eq_steps") a.eq_steps = std::stoi(next());
        else if (k == "--prod_steps") a.prod_steps = std::stoi(next());
        else if (k == "--sample_every") a.sample_every = std::stoi(next());
        else if (k == "--nseeds") a.nseeds = std::stoi(next());
        else if (k == "--seed") a.seed = std::stoull(next());
        else if (k == "--rho_init") a.rho_init = std::stod(next());
        else if (k == "--bias_op") a.bias_op = next();
        else if (k == "--k_bias") a.k_bias = std::stod(next());
        else if (k == "--op0") a.op0 = std::stod(next());
        else if (k == "--hmc_steps") a.hmc_steps = std::stoi(next());
        else if (k == "--vol_every") a.vol_every = std::stoi(next());
        else if (k == "--dv_max") a.dv_max = std::stod(next());
        else if (k == "--archived_us") a.archived_us = (std::stoi(next()) != 0);
        else if (k == "--us_eq") a.us_eq = std::stoi(next());
        else if (k == "--us_prod") a.us_prod = std::stoi(next());
        else if (k == "--init_cfg") a.init_cfg = next();
        else if (k == "--save_cfg") a.save_cfg = next();
        else if (k == "--out") a.out_file = next();
        else if (k == "--cx_nx") a.cx_nx = std::stoi(next());
        else if (k == "--cx_ny") a.cx_ny = std::stoi(next());
        else if (k == "--cx_nz_sol") a.cx_nz_sol = std::stoi(next());
        else if (k == "--cx_nz_liq") a.cx_nz_liq = std::stoi(next());
        else if (k == "--n_thresh") a.n_thresh = std::stoi(next());
        else if (k == "--q6_thresh") a.q6_thresh = std::stod(next());
        else if (k == "--k_fs") a.k_fs = std::stod(next());
        else if (k == "--n_shots") a.n_shots = std::stoi(next());
        else if (k == "--n_liq_thresh") a.n_liq_thresh = std::stoi(next());
        else if (k == "--n_xtal_thresh") a.n_xtal_thresh = std::stoi(next());
        else if (k == "--ffs_lams") a.ffs_lams = next();
        else if (k == "--ffs_n0") a.ffs_n0 = std::stoi(next());
        else if (k == "--ffs_M") a.ffs_M = std::stoi(next());
        else if (k == "--save_ts_n") a.save_ts_n = std::stoi(next());
        else if (k == "--save_ts_path") a.save_ts_path = next();
        else if (k == "--quench_t") a.quench_t = std::stoi(next());
        else if (k == "--kmin") a.kmin = std::stod(next());
        else if (k == "--kmax") a.kmax = std::stod(next());
        else { std::cerr << "Unknown arg: " << k << "\n"; std::exit(1); }
    }
    return a;
}

PotType parse_pot(const std::string &s) {
    if (s == "ljts") return PotType::LJTS;
    if (s == "ljfs") return PotType::LJFS;
    std::cerr << "Unknown pot: " << s << "\n"; std::exit(1);
}

inline void npt_step(System &sys, const Args &a, double T, RNG &rng) {
    sys.step_vv(a.dt);
    if (a.thermo == "csvr") sys.apply_csvr(T, a.dt, a.tauT, rng);
    else if (a.thermo == "berendsen") sys.apply_berendsen_T(T, a.dt, a.tauT);
    if (a.baro == "crescale") sys.apply_crescale(T, a.P, a.dt, a.tauP, a.betaT, rng);
    else if (a.baro == "berendsen") sys.apply_berendsen_P(a.P, a.dt, a.tauP, a.betaT);
}

// Compute bias value from OPResult and U/N
inline double get_bias_cv(const std::string &bias_op, const OPResult &op, const System &sys) {
    if (bias_op == "nmax") return (double)op.nmax;
    if (bias_op == "Q6") return op.Q6;
    if (bias_op == "nq6bar") return (double)op.n_q6bar;
    if (bias_op == "nmax_q6bar") return (double)op.nmax_q6bar;
    if (bias_op == "nsolid") return (double)op.nsolid;
    if (bias_op == "u") return sys.U / sys.N;
    if (bias_op == "mean_q6bar") return op.mean_q6bar;
    return 0.0;
}

inline double bias_pot(const Args &a, double val) {
    if (a.bias_op == "none" || a.k_bias == 0.0) return 0.0;
    double d = val - a.op0;
    return 0.5 * a.k_bias * d * d;
}

// Draw Gaussian momenta projected onto the zero-total-momentum subspace.
// Keep initialization, MFPT, FFS and shooting paths as in the original engine.
void refresh_us_momenta(System &sys, const Args &a, RNG &rng) {
    if (a.archived_us) {
        sys.assign_velocities(a.T, rng);
        return;
    }
    const double scale = std::sqrt(a.T);
    for (int i = 0; i < sys.N; ++i) {
        sys.vx[i] = scale * rng.normal();
        sys.vy[i] = scale * rng.normal();
        sys.vz[i] = scale * rng.normal();
    }
    sys.zero_com_vel();
}

void test_us_momenta() {
    Args a;
    a.T = 0.58;
    System sys;
    sys.allocate(64);
    const double dof = 3.0 * (sys.N-1);
    const int draws = 4096;
    for (bool archived : {true, false}) {
        a.archived_us = archived;
        RNG rng(10347);
        double sum = 0., sum2 = 0., max_drift = 0.;
        for (int i=0; i<draws; ++i) {
            refresh_us_momenta(sys,a,rng);
            for (const auto *v : {&sys.vx,&sys.vy,&sys.vz}) {
                max_drift = std::max(max_drift, std::fabs(std::accumulate(v->begin(),v->end(),0.)));
            }
            const double delta = 2.0*sys.kinetic()/a.T - dof;
            sum += delta;
            sum2 += delta*delta;
        }
        const double ratio = sum2/(2.0*dof*draws);
        std::cout << "US_REFRESH archived=" << archived << " dof=" << dof
                  << " draws=" << draws << " mean_2K_over_T=" << dof+sum/draws
                  << " normalized_second_moment=" << ratio << " max_drift=" << max_drift << "\n";
        // Second moment centred at the theoretical mean, divided by Var(chi^2_dof).
        assert(max_drift < 1.e-10 && std::fabs(sum/draws) < 2.);
        assert(archived ? ratio < 1.e-20 : std::fabs(ratio-1.) < 0.1);
    }
}

// ------------------------- Mode: test -------------------------
void mode_test(const Args &a) {
    test_us_momenta();
    // 1. Dump Y_6m and Y_4m at a test vector for Python verification against scipy
    double vx = 0.3, vy = -0.5, vz = 0.8124038404635961;
    double vn = std::sqrt(vx*vx + vy*vy + vz*vz);
    vx /= vn; vy /= vn; vz /= vn;
    double re6[7], im6[7], re4[5], im4[5];
    HARM.eval_y6(vx, vy, vz, re6, im6);
    HARM.eval_y4(vx, vy, vz, re4, im4);
    std::cout << std::setprecision(15);
    std::cout << "VEC " << vx << " " << vy << " " << vz << "\n";
    for (int m = 0; m <= 6; ++m) std::cout << "Y6 " << m << " " << re6[m] << " " << im6[m] << "\n";
    for (int m = 0; m <= 4; ++m) std::cout << "Y4 " << m << " " << re4[m] << " " << im4[m] << "\n";

    // 2. Perfect FCC lattice OPs
    System sys;
    sys.pot.init(parse_pot(a.pot), a.rc);
    sys.init_fcc(5, 5, 5, std::cbrt(4.0 / 1.0));
    sys.compute_forces();
    auto op_fcc = sys.compute_ops(a.r_nn, a.c_th, a.n_b, true, true);
    std::cout << "FCC N=" << sys.N << " U/N=" << sys.U / sys.N << " P=" << sys.P_inst()
              << " Q6=" << op_fcc.Q6 << " q6=" << op_fcc.mean_q6
              << " q6bar=" << op_fcc.mean_q6bar << " q4bar=" << op_fcc.mean_q4bar
              << " nmax=" << op_fcc.nmax << " nsolid=" << op_fcc.nsolid << "\n";

    // 3. NVE energy conservation check on equilibrated liquid
    RNG rng(a.seed);
    sys.init_fcc(5, 5, 5, std::cbrt(4.0 / 0.95));
    sys.assign_velocities(1.5, rng);
    sys.compute_forces();
    for (int s = 0; s < 500; ++s) { sys.step_vv(0.005); sys.apply_csvr(1.5, 0.005, 0.5, rng); }
    double E0 = sys.U + sys.kinetic();
    double dEmax = 0.0;
    for (int s = 0; s < 2000; ++s) {
        sys.step_vv(0.005);
        double dE = std::fabs((sys.U + sys.kinetic() - E0) / sys.N);
        if (dE > dEmax) dEmax = dE;
    }
    auto op_liq = sys.compute_ops(a.r_nn, a.c_th, a.n_b, false, true);
    std::cout << "NVE_CHECK dt=0.005 steps=2000 max|dE/N|=" << dEmax << " nbuilds=" << sys.nbuilds << "\n";
    std::cout << "LIQ Q6=" << op_liq.Q6 << " q6=" << op_liq.mean_q6
              << " q6bar=" << op_liq.mean_q6bar << " q4bar=" << op_liq.mean_q4bar
              << " nmax=" << op_liq.nmax << " nsolid=" << op_liq.nsolid << "\n";
}

// ------------------------- Mode: fcc_eos (equilibrium FCC density at T, P) -------------------------
void mode_fcc_eos(const Args &a) {
    System sys;
    sys.pot.init(parse_pot(a.pot), a.rc);
    sys.init_fcc_N(a.N, a.rho_init);
    RNG rng(a.seed);
    sys.assign_velocities(a.T, rng);
    sys.compute_forces();
    for (int s = 0; s < a.eq_steps; ++s) npt_step(sys, a, a.T, rng);
    double sum_rho = 0, sum_u = 0, sum_p = 0, sum_t = 0, sum_v = 0, sum_v2 = 0, sum_q6 = 0;
    int cnt = 0;
    for (int s = 0; s < a.prod_steps; ++s) {
        npt_step(sys, a, a.T, rng);
        if ((s + 1) % a.sample_every == 0) {
            double v = sys.V();
            sum_rho += sys.rho(); sum_u += sys.U / sys.N;
            sum_p += sys.P_inst(); sum_t += sys.T_inst();
            sum_v += v; sum_v2 += v * v;
            auto op = sys.compute_ops(a.r_nn, a.c_th, a.n_b, false, false);
            sum_q6 += op.Q6;
            ++cnt;
        }
    }
    double mv = sum_v / cnt;
    double varv = sum_v2 / cnt - mv * mv;
    double betaT_est = varv / (mv * a.T);
    std::cout << std::setprecision(8)
              << "FCC_EOS pot=" << a.pot << " rc=" << a.rc << " N=" << sys.N
              << " T=" << a.T << " P=" << a.P
              << " rho=" << sum_rho / cnt << " a_fcc=" << std::cbrt(4.0 / (sum_rho / cnt))
              << " u=" << sum_u / cnt << " T_avg=" << sum_t / cnt << " P_avg=" << sum_p / cnt
              << " betaT_est=" << betaT_est << " Q6=" << sum_q6 / cnt << "\n";
}

// ------------------------- Mode: liq_eq (liquid diagnostics before a structural stopping rule) -------------------------
void mode_liq_eq(const Args &a) {
    System sys;
    sys.pot.init(parse_pot(a.pot), a.rc);
    if (!a.init_cfg.empty()) {
        if (!sys.load_cfg(a.init_cfg)) { std::cerr << "Failed to load " << a.init_cfg << "\n"; std::exit(1); }
    } else {
        sys.init_fcc_N(a.N, a.rho_init);
    }
    RNG rng(a.seed);
    sys.assign_velocities(a.T_eq, rng);
    sys.compute_forces();
    // Melt at T_eq
    for (int s = 0; s < a.eq_steps; ++s) npt_step(sys, a, a.T_eq, rng);
    // Quench / equilibrate at target T
    for (int s = 0; s < a.quench_t; ++s) npt_step(sys, a, a.T, rng);
    if (!a.save_cfg.empty()) sys.save_cfg(a.save_cfg);

    // Measure EOS, g(r), S(k), Fs(k, t) before crystallization
    int n_orig = 0;
    const int lag_max = 1000; // in units of sample_every
    std::vector<double> xu(sys.N), yu(sys.N), zu(sys.N);
    std::vector<double> px = sys.x, py = sys.y, pz = sys.z;
    for (int i = 0; i < sys.N; ++i) { xu[i] = sys.x[i]; yu[i] = sys.y[i]; zu[i] = sys.z[i]; }
    std::vector<std::vector<double>> ox, oy, oz;
    std::vector<int> ot;
    std::vector<double> fs_sum(lag_max + 1, 0.0), msd_sum(lag_max + 1, 0.0);
    std::vector<int> fs_cnt(lag_max + 1, 0);

    double sum_rho = 0, sum_u = 0, sum_p = 0, sum_t = 0, sum_v = 0, sum_v2 = 0, sum_q6 = 0, sum_q6b = 0;
    double sum_nmax = 0, sum_nsol = 0;
    int cnt = 0, xtal_step = -1;
    std::vector<double> gr_sum(100, 0.0); int gr_cnt = 0;
    double S_avg_sum = 0, S_max_sum = 0, k_max_last = 0; int sk_cnt = 0;

    std::ofstream fout;
    if (!a.out_file.empty()) {
        fout.open(a.out_file);
        fout << "step,t,rho,u,T_inst,P_inst,nmax,nsolid,Q6,mean_q6bar,n_q6bar,nmax_q6bar\n";
    }

    int orig_every = std::max(1, a.sample_every);
    int sample_idx = 0;
    for (int s = 0; s < a.prod_steps; ++s) {
        npt_step(sys, a, a.T, rng);
        // Track unwrapped positions
        for (int i = 0; i < sys.N; ++i) {
            double dx = sys.x[i] - px[i], dy = sys.y[i] - py[i], dz = sys.z[i] - pz[i];
            sys.min_img(dx, dy, dz);
            xu[i] += dx; yu[i] += dy; zu[i] += dz;
            px[i] = sys.x[i]; py[i] = sys.y[i]; pz[i] = sys.z[i];
        }
        if ((s + 1) % a.sample_every == 0) {
            ++sample_idx;
            auto op = sys.compute_ops(a.r_nn, a.c_th, a.n_b, false, true);
            if (fout.is_open()) {
                fout << (s + 1) << "," << (s + 1) * a.dt << "," << sys.rho() << "," << sys.U / sys.N
                     << "," << sys.T_inst() << "," << sys.P_inst() << "," << op.nmax << "," << op.nsolid
                     << "," << op.Q6 << "," << op.mean_q6bar << "," << op.n_q6bar << "," << op.nmax_q6bar << "\n";
            }
            if (op.nmax >= a.n_thresh || op.Q6 >= a.q6_thresh) {
                xtal_step = s + 1;
                break;
            }
            double v = sys.V();
            sum_rho += sys.rho(); sum_u += sys.U / sys.N; sum_p += sys.P_inst(); sum_t += sys.T_inst();
            sum_v += v; sum_v2 += v * v; sum_q6 += op.Q6; sum_q6b += op.mean_q6bar;
            sum_nmax += op.nmax; sum_nsol += op.nsolid;
            ++cnt;
            if (cnt % 10 == 0) {
                auto gr = sys.compute_gr(3.0, 100);
                for (int b = 0; b < 100; ++b) gr_sum[b] += gr[b];
                ++gr_cnt;
                double Sa, Sm, km;
                sys.compute_Sk_shell(a.kmin, a.kmax, 120, Sa, Sm, km);
                S_avg_sum += Sa; S_max_sum += Sm; k_max_last = km; ++sk_cnt;
            }
            // Store trajectory origins for Fs(k,t) & MSD (up to 60 origins spaced appropriately)
            int max_keep = 40;
            if ((int)ox.size() < max_keep || sample_idx % 2 == 0) {
                if ((int)ox.size() < max_keep) {
                    ox.push_back(xu); oy.push_back(yu); oz.push_back(zu); ot.push_back(sample_idx);
                    ++n_orig;
                }
            }
            for (size_t k = 0; k < ox.size(); ++k) {
                int lag = sample_idx - ot[k];
                if (lag >= 0 && lag <= lag_max) {
                    double fs = System::compute_Fs(xu, yu, zu, ox[k], oy[k], oz[k], a.k_fs);
                    double msd = 0.0;
                    for (int i = 0; i < sys.N; ++i) {
                        double dx = xu[i] - ox[k][i], dy = yu[i] - oy[k][i], dz = zu[i] - oz[k][i];
                        msd += dx * dx + dy * dy + dz * dz;
                    }
                    msd /= sys.N;
                    fs_sum[lag] += fs; msd_sum[lag] += msd; ++fs_cnt[lag];
                }
            }
        }
    }
    if (cnt == 0) {
        std::cout << "LIQ_EQ CRYSTALLIZED_IMMEDIATELY T=" << a.T << " P=" << a.P << " xtal_step=" << xtal_step << "\n";
        return;
    }
    double mv = sum_v / cnt;
    double varv = sum_v2 / cnt - mv * mv;
    double betaT_est = varv / (mv * a.T);
    // Estimate tau_alpha by linear interpolation where Fs crosses 1/e
    double tau_alpha = -1.0;
    double prev_fs = 1.0, prev_t = 0.0;
    for (int lag = 1; lag <= lag_max; ++lag) {
        if (fs_cnt[lag] == 0) break;
        double fs = fs_sum[lag] / fs_cnt[lag];
        double tl = lag * orig_every * a.dt;
        if (fs <= 1.0 / std::exp(1.0)) {
            double frac = (prev_fs - 1.0 / std::exp(1.0)) / std::max(prev_fs - fs, 1e-12);
            tau_alpha = prev_t + frac * (tl - prev_t);
            break;
        }
        prev_fs = fs; prev_t = tl;
    }
    double gr_min_r = -1.0, gr_min_v = 1e9, gr_pk_r = -1.0, gr_pk_v = 0.0;
    if (gr_cnt > 0) {
        for (int b = 15; b < 50; ++b) {
            double r = (b + 0.5) * 0.03;
            double g = gr_sum[b] / gr_cnt;
            if (g > gr_pk_v) { gr_pk_v = g; gr_pk_r = r; }
        }
        for (int b = 35; b < 60; ++b) {
            double r = (b + 0.5) * 0.03;
            double g = gr_sum[b] / gr_cnt;
            if (g < gr_min_v) { gr_min_v = g; gr_min_r = r; }
        }
    }
    std::cout << std::setprecision(7)
              << "LIQ_EQ pot=" << a.pot << " rc=" << a.rc << " N=" << sys.N
              << " T=" << a.T << " P=" << a.P
              << " samples=" << cnt << " xtal_step=" << xtal_step
              << " rho=" << sum_rho / cnt << " u=" << sum_u / cnt
              << " T_avg=" << sum_t / cnt << " P_avg=" << sum_p / cnt
              << " betaT_est=" << betaT_est
              << " Q6=" << sum_q6 / cnt << " q6bar=" << sum_q6b / cnt
              << " nmax=" << sum_nmax / cnt << " nsolid=" << sum_nsol / cnt
              << " gr_pk_r=" << gr_pk_r << " gr_min_r=" << gr_min_r
              << " S_avg=" << (sk_cnt ? S_avg_sum / sk_cnt : 0)
              << " S_max=" << (sk_cnt ? S_max_sum / sk_cnt : 0)
              << " k_max=" << k_max_last
              << " tau_alpha=" << tau_alpha
              << " last_fs=" << prev_fs << " last_t=" << prev_t << "\n";
}

// ------------------------- Mode: coexist (Direct FCC-Liquid coexistence in NPH or NPzT) -------------------------
void mode_coexist(const Args &a) {
    // Build FCC crystal of size (cx_nx, cx_ny, cx_nz_sol + cx_nz_liq) at FCC spacing a_fcc
    double a_fcc = std::cbrt(4.0 / a.rho_init);
    int nz_tot = a.cx_nz_sol + a.cx_nz_liq;
    System sys;
    sys.pot.init(parse_pot(a.pot), a.rc);
    sys.init_fcc(a.cx_nx, a.cx_ny, nz_tot, a_fcc);
    RNG rng(a.seed);
    double z_cut = a.cx_nz_sol * a_fcc;

    // Step 1: Melt liquid half at T=2.0 while pinning solid half (fixed positions, zero velocity)
    std::vector<uint8_t> is_sol_half(sys.N, 0);
    for (int i = 0; i < sys.N; ++i)
        if (sys.z[i] < z_cut) is_sol_half[i] = 1;
    std::vector<double> sx0 = sys.x, sy0 = sys.y, sz0 = sys.z;
    sys.assign_velocities(2.0, rng);
    for (int i = 0; i < sys.N; ++i) if (is_sol_half[i]) sys.vx[i] = sys.vy[i] = sys.vz[i] = 0.0;
    sys.compute_forces();
    for (int s = 0; s < 1500; ++s) {
        double hdt = 0.5 * a.dt;
        for (int i = 0; i < sys.N; ++i) {
            if (is_sol_half[i]) continue;
            sys.vx[i] += hdt * sys.fx[i]; sys.vy[i] += hdt * sys.fy[i]; sys.vz[i] += hdt * sys.fz[i];
            sys.x[i] += a.dt * sys.vx[i]; sys.y[i] += a.dt * sys.vy[i]; sys.z[i] += a.dt * sys.vz[i];
        }
        sys.compute_forces();
        for (int i = 0; i < sys.N; ++i) {
            if (is_sol_half[i]) continue;
            sys.vx[i] += hdt * sys.fx[i]; sys.vy[i] += hdt * sys.fy[i]; sys.vz[i] += hdt * sys.fz[i];
        }
        // Simple velocity rescaling on liquid half
        double ke = 0; int nl = 0;
        for (int i = 0; i < sys.N; ++i) if (!is_sol_half[i]) {
            ke += sys.vx[i]*sys.vx[i] + sys.vy[i]*sys.vy[i] + sys.vz[i]*sys.vz[i]; ++nl;
        }
        double lam = std::sqrt(3.0 * nl * 2.0 / std::max(ke, 1e-30));
        for (int i = 0; i < sys.N; ++i) if (!is_sol_half[i]) {
            sys.vx[i] *= lam; sys.vy[i] *= lam; sys.vz[i] *= lam;
        }
        if ((s + 1) % 50 == 0) {
            // Relax Lz to target P0 roughly
            double d_eps = std::clamp(0.02 * (sys.Pz_inst() - a.P), -0.02, 0.02);
            double Lz_old = sys.Lz;
            double Lz_new = std::max(z_cut + 2.0, Lz_old * std::exp(d_eps));
            double ratio = (Lz_new - z_cut) / std::max(Lz_old - z_cut, 1e-6);
            sys.Lz = Lz_new;
            for (int i = 0; i < sys.N; ++i) {
                if (!is_sol_half[i]) sys.z[i] = z_cut + (sys.z[i] - z_cut) * ratio;
            }
            sys.nlist_valid = false;
            sys.compute_forces();
        }
    }
    // Cool liquid half to target T
    for (int s = 0; s < 1000; ++s) {
        double hdt = 0.5 * a.dt;
        for (int i = 0; i < sys.N; ++i) {
            if (is_sol_half[i]) continue;
            sys.vx[i] += hdt * sys.fx[i]; sys.vy[i] += hdt * sys.fy[i]; sys.vz[i] += hdt * sys.fz[i];
            sys.x[i] += a.dt * sys.vx[i]; sys.y[i] += a.dt * sys.vy[i]; sys.z[i] += a.dt * sys.vz[i];
        }
        sys.compute_forces();
        for (int i = 0; i < sys.N; ++i) {
            if (is_sol_half[i]) continue;
            sys.vx[i] += hdt * sys.fx[i]; sys.vy[i] += hdt * sys.fy[i]; sys.vz[i] += hdt * sys.fz[i];
        }
        double ke = 0; int nl = 0;
        for (int i = 0; i < sys.N; ++i) if (!is_sol_half[i]) {
            ke += sys.vx[i]*sys.vx[i] + sys.vy[i]*sys.vy[i] + sys.vz[i]*sys.vz[i]; ++nl;
        }
        double lam = std::sqrt(3.0 * nl * a.T / std::max(ke, 1e-30));
        for (int i = 0; i < sys.N; ++i) if (!is_sol_half[i]) {
            sys.vx[i] *= lam; sys.vy[i] *= lam; sys.vz[i] *= lam;
        }
    }
    // Step 2: Unfreeze all, assign velocities at T, relax z-pressure in NPzT briefly then run NPzT (or NPH if thermo=="nve")
    sys.assign_velocities(a.T, rng);
    sys.compute_forces();
    std::cout << "# COEXIST pot=" << a.pot << " rc=" << a.rc << " N=" << sys.N
              << " T0=" << a.T << " P=" << a.P << " a_fcc=" << a_fcc
              << " mode=" << a.thermo << "\n";
    std::cout << "step,t,T_inst,Pz_inst,rho,u,nsolid,Q6,mean_q6bar\n";
    for (int s = 0; s < a.prod_steps; ++s) {
        sys.step_vv(a.dt);
        if (a.thermo == "csvr") sys.apply_csvr(a.T, a.dt, a.tauT, rng);
        else if (a.thermo == "berendsen") sys.apply_berendsen_T(a.T, a.dt, a.tauT);
        // If thermo == "nve": NPH ensemble! Temperature converges directly to Tm(P)!
        if (a.baro == "crescale") {
            // In NPH, use deterministic Berendsen-like volume drift or C-rescale at instantaneous T
            double Ti = (a.thermo == "nve") ? sys.T_inst() : a.T;
            sys.apply_crescale_z(Ti, a.P, a.dt, a.tauP, a.betaT, rng);
        } else if (a.baro == "berendsen") {
            double d_eps = std::clamp((a.betaT * a.dt / a.tauP) * (sys.Pz_inst() - a.P), -0.02, 0.02);
            double sc = std::exp(d_eps);
            sys.Lz *= sc;
            for (int i = 0; i < sys.N; ++i) { sys.z[i] *= sc; sys.z0[i] *= sc; }
        }
        if ((s + 1) % a.sample_every == 0) {
            auto op = sys.compute_ops(a.r_nn, a.c_th, a.n_b, false, false);
            std::cout << (s + 1) << "," << (s + 1) * a.dt << "," << sys.T_inst() << ","
                      << sys.Pz_inst() << "," << sys.rho() << "," << sys.U / sys.N << ","
                      << op.nsolid << "," << op.Q6 << "," << op.mean_q6bar << "\n";
        }
    }
}

// ------------------------- Mode: mfpt (post-quench threshold crossings + S(k,t) + Fs + cluster stats) -------------------------
void mode_mfpt(const Args &a) {
    // Runs a.nseeds independent trajectories quenched from T_eq -> T at fixed P.
    // Outputs per-seed summary + optional time series for seed 0 / collective S(k,t) / unbiased all-cluster histogram!
    std::ofstream fout;
    if (!a.out_file.empty()) {
        fout.open(a.out_file);
        fout << "seed,t_n15,t_n25,t_n40,t_n60,t_n80,t_n120,t_q6_10,t_q6_20,t_q6b25,t_q6b30,t_q6b35,"
             << "t_fs05,t_fs15,t_fs30,t_qb20,t_qb40,t_qb60,"
             << "t_end,nmax_end,nsol_end,Q6_end,q6bar_end,n_nuc_at_40,n_nuc_at_60,n_nuc_at_80,"
             << "rho_liq,u_liq,tau_alpha_pre,last_fs,last_t\n";
    }
    const int MAX_N_HIST = 200;
    std::vector<double> hist_all(MAX_N_HIST, 0.0), hist_max(MAX_N_HIST, 0.0);
    std::vector<double> hist_q6bar(200, 0.0); // bin width 0.005 in [0, 1]
    std::vector<double> hist_Q6(200, 0.0);    // bin width 0.005 in [0, 1]
    long long tot_pre_samples = 0;

    // Average early-time evolution of nsolid/N, Q6, mean_q6bar, S(k_peak, t) across seeds!
    const int T_BINS = 400;
    std::vector<double> avg_fs(T_BINS, 0.0), avg_Q6(T_BINS, 0.0), avg_q6b(T_BINS, 0.0);
    std::vector<double> avg_nmax(T_BINS, 0.0), avg_Savg(T_BINS, 0.0), avg_Smax(T_BINS, 0.0);
    std::vector<double> avg_u(T_BINS, 0.0), avg_rho(T_BINS, 0.0);
    std::vector<int> avg_cnt(T_BINS, 0);
    // Track Fs(k,t) from t=0 (after quench) averaged over seeds still in liquid!
    std::vector<double> fs_t_sum(T_BINS, 0.0);
    std::vector<int> fs_t_cnt(T_BINS, 0);
    // Also track individual S(k_j, t) across 4 k-values for seed 0..nseeds-1 for early-time diagnostics
    double k_bins[4] = {4.5, 6.0, 7.0, 8.2};
    std::vector<std::array<double, 4>> avg_Sk4(T_BINS, {0,0,0,0});

    // Save up to 10 configs reaching save_ts_n for committor check!
    int saved_ts_cnt = 0;

    // Occupancy and first-passage accumulators up to a.n_thresh. Stationarity is not tested.
    const int wr_nb = std::min(199, std::max(10, a.n_thresh));
    std::vector<double> wr_Pp(wr_nb + 1, 0.0), wr_tau_sum(wr_nb + 1, 0.0);
    std::vector<int> wr_tau_cnt(wr_nb + 1, 0);
    long long wr_tot_frames = 0;

    // Record all-cluster statistics before the stopping threshold, including transient frames.
    // Use nmax < wr_nb as absorbing boundary check for WR!

    for (int iseed = 0; iseed < a.nseeds; ++iseed) {
        uint64_t sd = a.seed + 1000003ULL * iseed;
        RNG rng(sd);
        System sys;
        sys.pot.init(parse_pot(a.pot), a.rc);
        sys.init_fcc_N(a.N, a.rho_init);
        sys.assign_velocities(a.T_eq, rng);
        sys.compute_forces();
        // Equilibrate liquid well above Tm
        for (int s = 0; s < a.eq_steps; ++s) npt_step(sys, a, a.T_eq, rng);
        // Optional short pre-quench thermalization at T (default quench_t=0 -> instantaneous quench!)
        // Rescaling targets the kinetic temperature. Density will still relax.
        {
            double Ti = sys.T_inst();
            if (Ti > 1e-12) {
                double lam = std::sqrt(a.T / Ti);
                for (int i = 0; i < sys.N; ++i) { sys.vx[i] *= lam; sys.vy[i] *= lam; sys.vz[i] *= lam; }
            }
        }
        // Build 3-vector per k_bin for this box
        double dk = 2.0 * PI / sys.Lx;
        std::vector<std::array<double, 3>> kv4[4];
        for (int b = 0; b < 4; ++b) {
            int m = std::max(1, (int)std::round(k_bins[b] / dk));
            // 3 orthogonal axes at the initial box length (legacy column labels are approximate)
            kv4[b].push_back({m * dk, 0, 0});
            kv4[b].push_back({0, m * dk, 0});
            kv4[b].push_back({0, 0, m * dk});
        }
        if (a.quench_t > 0) {
            for (int s = 0; s < a.quench_t; ++s) npt_step(sys, a, a.T, rng);
        }

        // Unwrapped positions from t=0
        std::vector<double> xu = sys.x, yu = sys.y, zu = sys.z;
        std::vector<double> xu0 = xu, yu0 = yu, zu0 = zu;
        std::vector<double> px = sys.x, py = sys.y, pz = sys.z;

        double t_n15=-1, t_n25=-1, t_n40=-1, t_n60=-1, t_n80=-1, t_n120=-1;
        double t_q6_10=-1, t_q6_20=-1;
        double t_q6b25=-1, t_q6b30=-1, t_q6b35=-1;
        double t_fs05=-1, t_fs15=-1, t_fs30=-1;
        double t_qb20=-1, t_qb40=-1, t_qb60=-1;
        int n_nuc_40 = -1, n_nuc_60 = -1, n_nuc_80 = -1;
        double rho_liq_sum = 0, u_liq_sum = 0; int liq_cnt = 0;
        double tau_alpha_pre = -1.0, prev_fs_val = 1.0, prev_fs_t = 0.0;
        bool fs_done = false, fs_still_liq = true;

        // First-passage time also tracks threshold a.n_thresh; stop shortly after full crossing
        int stop_after_step = -1;
        OPResult last_op;
        int s_end = 0;
        std::vector<double> first_hit(wr_nb + 1, -1.0);
        bool wr_absorbed = false;

        for (int s = 0; s < a.prod_steps; ++s) {
            npt_step(sys, a, a.T, rng);
            for (int i = 0; i < sys.N; ++i) {
                double dx = sys.x[i] - px[i], dy = sys.y[i] - py[i], dz = sys.z[i] - pz[i];
                sys.min_img(dx, dy, dz);
                xu[i] += dx; yu[i] += dy; zu[i] += dz;
                px[i] = sys.x[i]; py[i] = sys.y[i]; pz[i] = sys.z[i];
            }
            if ((s + 1) % a.sample_every == 0) {
                int idx = (s + 1) / a.sample_every - 1;
                double tnow = (s + 1) * a.dt;
                s_end = s + 1;
                auto op = sys.compute_ops(a.r_nn, a.c_th, a.n_b, false, false);
                last_op = op;

                if (a.save_ts_n > 0 && saved_ts_cnt < 10 && op.nmax >= a.save_ts_n && op.nmax <= a.save_ts_n + 10) {
                    sys.save_cfg(a.save_ts_path + "_" + std::to_string(saved_ts_cnt) + ".cfg");
                    ++saved_ts_cnt;
                }

                // Finite-time occupation accumulation (absorbing at wr_nb)
                if (!wr_absorbed) {
                    if (op.nmax >= wr_nb) {
                        for (int k = 0; k <= wr_nb; ++k) if (first_hit[k] < 0) first_hit[k] = tnow;
                        wr_absorbed = true;
                    } else {
                        for (int k = 0; k <= std::min(op.nmax, wr_nb); ++k)
                            if (first_hit[k] < 0) first_hit[k] = tnow;
                        wr_Pp[op.nmax] += 1.0;
                        ++wr_tot_frames;
                    }
                }

                // Count clusters of size >= 10 when nmax first reaches 40, 60, and 80
                if (t_n15 < 0 && op.nmax >= 15) t_n15 = tnow;
                if (t_n25 < 0 && op.nmax >= 25) t_n25 = tnow;
                if (t_n40 < 0 && op.nmax >= 40) {
                    t_n40 = tnow;
                    int nn = 0; for (int cs : op.cluster_sizes) if (cs >= 10) ++nn;
                    n_nuc_40 = nn;
                }
                if (t_n60 < 0 && op.nmax >= 60) {
                    t_n60 = tnow;
                    int nn = 0; for (int cs : op.cluster_sizes) if (cs >= 10) ++nn;
                    n_nuc_60 = nn;
                }
                if (t_n80 < 0 && op.nmax >= 80) {
                    t_n80 = tnow;
                    int nn = 0; for (int cs : op.cluster_sizes) if (cs >= 10) ++nn;
                    n_nuc_80 = nn;
                }
                if (t_n120 < 0 && op.nmax >= 120) t_n120 = tnow;
                if (t_q6_10 < 0 && op.Q6 >= 0.10) t_q6_10 = tnow;
                if (t_q6_20 < 0 && op.Q6 >= 0.20) t_q6_20 = tnow;
                if (t_q6b25 < 0 && op.mean_q6bar >= 0.25) t_q6b25 = tnow;
                if (t_q6b30 < 0 && op.mean_q6bar >= 0.30) t_q6b30 = tnow;
                if (t_q6b35 < 0 && op.mean_q6bar >= 0.35) t_q6b35 = tnow;
                double fs_sol = (double)op.nsolid / sys.N;
                if (t_fs05 < 0 && fs_sol >= 0.05) t_fs05 = tnow;
                if (t_fs15 < 0 && fs_sol >= 0.15) t_fs15 = tnow;
                if (t_fs30 < 0 && fs_sol >= 0.30) t_fs30 = tnow;
                if (t_qb20 < 0 && op.nmax_q6bar >= 20) t_qb20 = tnow;
                if (t_qb40 < 0 && op.nmax_q6bar >= 40) t_qb40 = tnow;
                if (t_qb60 < 0 && op.nmax_q6bar >= 60) t_qb60 = tnow;

                // Track frame statistics before the first crossing of wr_nb
                if (!wr_absorbed) {
                    rho_liq_sum += sys.rho(); u_liq_sum += sys.U / sys.N; ++liq_cnt;
                    if (op.nmax < MAX_N_HIST) hist_max[op.nmax] += 1.0;
                    for (int cs : op.cluster_sizes) if (cs < MAX_N_HIST) hist_all[cs] += 1.0;
                    int bq = std::clamp((int)(op.mean_q6bar * 200), 0, 199);
                    hist_q6bar[bq] += 1.0;
                    int bQ = std::clamp((int)(op.Q6 * 200), 0, 199);
                    hist_Q6[bQ] += 1.0;
                    ++tot_pre_samples;
                }

                // Fs(k,t) from t=0 while liquid
                if (op.nmax >= 20 || op.mean_q6bar >= 0.25) fs_still_liq = false;
                if (fs_still_liq) {
                    double fs = System::compute_Fs(xu, yu, zu, xu0, yu0, zu0, a.k_fs);
                    if (idx < T_BINS) { fs_t_sum[idx] += fs; ++fs_t_cnt[idx]; }
                    if (!fs_done && fs <= 1.0 / std::exp(1.0)) {
                        double frac = (prev_fs_val - 1.0 / std::exp(1.0)) / std::max(prev_fs_val - fs, 1e-12);
                        tau_alpha_pre = prev_fs_t + frac * (tnow - prev_fs_t);
                        fs_done = true;
                    }
                    prev_fs_val = fs; prev_fs_t = tnow;
                }

                // Early-time ensemble curves
                if (idx < T_BINS) {
                    avg_fs[idx] += (double)op.nsolid / sys.N;
                    avg_Q6[idx] += op.Q6;
                    avg_q6b[idx] += op.mean_q6bar;
                    avg_nmax[idx] += op.nmax;
                    avg_u[idx] += sys.U / sys.N;
                    avg_rho[idx] += sys.rho();
                    // S(k) shell (first 150 bins to capture full spinodal/induction window cleanly!)
                    if (idx < 150) {
                        double Sa, Sm, km;
                        sys.compute_Sk_shell(5.8, 8.2, 60, Sa, Sm, km);
                        avg_Savg[idx] += Sa; avg_Smax[idx] += Sm;
                        for (int b = 0; b < 4; ++b) {
                            auto skv = sys.compute_Sk_bins(kv4[b]);
                            double m = 0; for (double v : skv) m += v; m /= skv.size();
                            avg_Sk4[idx][b] += m;
                        }
                    }
                    ++avg_cnt[idx];
                }

                // Stop cleanly once nmax >= 120, nmax_q6bar >= 60, AND fs_sol >= 0.15 (or t_n120 && t_qb60 && wr_absorbed)
                if (stop_after_step < 0 && t_n120 >= 0 && t_qb60 >= 0 && t_fs15 >= 0 && wr_absorbed) {
                    stop_after_step = s + 1 + 4 * a.sample_every;
                }
                if (stop_after_step >= 0 && s + 1 >= stop_after_step) break;
            }
        }
        if (wr_absorbed) {
            for (int k = 0; k <= wr_nb; ++k) {
                if (first_hit[k] >= 0) { wr_tau_sum[k] += first_hit[k]; ++wr_tau_cnt[k]; }
            }
        }
        if (fout.is_open()) {
            fout << sd << "," << t_n15 << "," << t_n25 << "," << t_n40 << "," << t_n60 << "," << t_n80 << "," << t_n120
                 << "," << t_q6_10 << "," << t_q6_20 << "," << t_q6b25 << "," << t_q6b30 << "," << t_q6b35
                 << "," << t_fs05 << "," << t_fs15 << "," << t_fs30
                 << "," << t_qb20 << "," << t_qb40 << "," << t_qb60
                 << "," << s_end * a.dt << "," << last_op.nmax << "," << last_op.nsolid << "," << last_op.Q6
                 << "," << last_op.mean_q6bar << "," << n_nuc_40 << "," << n_nuc_60 << "," << n_nuc_80
                 << "," << (liq_cnt ? rho_liq_sum / liq_cnt : -1) << "," << (liq_cnt ? u_liq_sum / liq_cnt : 0)
                 << "," << tau_alpha_pre << "," << prev_fs_val << "," << prev_fs_t << "\n";
            fout.flush();
        }
    }
    // Write compact auxiliary files next to out_file if specified
    if (!a.out_file.empty()) {
        // Early-time ensemble curve
        std::ofstream fe(a.out_file + ".ens.csv");
        fe << "t,cnt,f_solid,nmax,Q6,mean_q6bar,u,rho,S_avg,S_max,Sk_4.5,Sk_6.0,Sk_6.9,Sk_8.0,Fs,Fs_cnt\n";
        for (int i = 0; i < T_BINS; ++i) {
            if (avg_cnt[i] == 0) break;
            double c = avg_cnt[i];
            fe << (i + 1) * a.sample_every * a.dt << "," << avg_cnt[i] << ","
               << avg_fs[i] / c << "," << avg_nmax[i] / c << ","
               << avg_Q6[i] / c << "," << avg_q6b[i] / c << ","
               << avg_u[i] / c << "," << avg_rho[i] / c << ","
               << avg_Savg[i] / c << "," << avg_Smax[i] / c << ","
               << avg_Sk4[i][0] / c << "," << avg_Sk4[i][1] / c << ","
               << avg_Sk4[i][2] / c << "," << avg_Sk4[i][3] / c << ","
               << (fs_t_cnt[i] ? fs_t_sum[i] / fs_t_cnt[i] : -1) << "," << fs_t_cnt[i] << "\n";
        }
        // Post-quench histograms before wr_nb (all-cluster distribution + nmax + Q6 + q6bar)
        std::ofstream fh(a.out_file + ".hist.csv");
        fh << "n,all_count,max_count,tot_samples,N\n";
        for (int n = 0; n < MAX_N_HIST; ++n) {
            if (hist_all[n] > 0 || hist_max[n] > 0)
                fh << n << "," << hist_all[n] << "," << hist_max[n] << "," << tot_pre_samples << "," << a.N << "\n";
        }
        // Pre-threshold occupation plus passage times conditional on eventual absorption
        std::ofstream fw(a.out_file + ".wr.csv");
        fw << "n,P_plus,tau_plus,hit_cnt,tot_seeds\n";
        for (int n = 0; n <= wr_nb; ++n) {
            double pp = (wr_tot_frames > 0) ? wr_Pp[n] / wr_tot_frames : 0.0;
            double tp = (wr_tau_cnt[n] > 0) ? wr_tau_sum[n] / wr_tau_cnt[n] : -1.0;
            fw << n << "," << pp << "," << tp << "," << wr_tau_cnt[n] << "," << a.nseeds << "\n";
        }
        // Also save Q6 and mean_q6bar unbiased histograms!
        std::ofstream fq(a.out_file + ".qhist.csv");
        fq << "val,Q6_count,q6bar_count,tot_samples\n";
        for (int b = 0; b < 200; ++b) {
            if (hist_Q6[b] > 0 || hist_q6bar[b] > 0)
                fq << (b + 0.5) * 0.005 << "," << hist_Q6[b] << "," << hist_q6bar[b] << "," << tot_pre_samples << "\n";
        }
    }
    std::cout << "MFPT_DONE N=" << a.N << " T=" << a.T << " P=" << a.P << " nseeds=" << a.nseeds
              << " pre_samples=" << tot_pre_samples << " out=" << a.out_file << "\n";
}

// ------------------------- Mode: us (hybrid MC umbrella sampler) -------------------------
// --archived_us 1 is only for diagnosing the original fixed-K refresh
// and the use of the previous energy for a volume proposal in the u-bias.
//   - NVE Velocity-Verlet segment of hmc_steps with refreshed momenta,
//     accepted with min(1, exp(-beta * (dH + dVb))) (if rejected, restore positions & box!).
//   - Isotropic MC volume move d(ln V) in [-dv_max, dv_max];
//     accepted with min(1, exp(-beta * (dU + P*dV - (N+1)*T*dlnV + dVb)))!
//     (Note: (N+1)*T*dlnV is exact for dV measure; for d(ln V) measure: V^N * V = V^{N+1} -> yes, exact!)
void mode_us(const Args &a) {
    if (a.archived_us)
        std::cerr << "Warning: archived US settings are for regression checks only.\n";
    RNG rng(a.seed);
    System sys;
    sys.pot.init(parse_pot(a.pot), a.rc);
    if (!a.init_cfg.empty()) {
        if (!sys.load_cfg(a.init_cfg)) { std::cerr << "Failed to load " << a.init_cfg << "\n"; std::exit(1); }
    } else {
        sys.init_fcc_N(a.N, a.rho_init);
        sys.assign_velocities(a.T_eq, rng);
        sys.compute_forces();
        for (int s = 0; s < a.eq_steps; ++s) npt_step(sys, a, a.T_eq, rng);
    }
    sys.compute_forces();
    // Pre-thermalize at target T without bias if no init_cfg
    if (a.init_cfg.empty()) {
        for (int s = 0; s < a.quench_t; ++s) npt_step(sys, a, a.T, rng);
        // A final cell rescaling changes positions after the force calculation.
        // Initialize HMC with forces and energy at the actual starting volume.
        if (a.quench_t > 0 && !a.archived_us) {
            sys.nlist_valid = false;
            sys.compute_forces();
        }
    }
    double beta = 1.0 / a.T;
    auto op_cur = sys.compute_ops(a.r_nn, a.c_th, a.n_b, false, false);
    double cv_cur = get_bias_cv(a.bias_op, op_cur, sys);
    double vb_cur = bias_pot(a, cv_cur);

    // Backup buffers
    std::vector<double> bx = sys.x, by = sys.y, bz = sys.z;
    double bU = sys.U, bW = sys.W;
    std::vector<double> bfx = sys.fx, bfy = sys.fy, bfz = sys.fz;

    long long hmc_acc = 0, hmc_tot = 0, vol_acc = 0, vol_tot = 0;
    std::ofstream fout;
    if (!a.out_file.empty()) {
        fout.open(a.out_file);
        fout << "cyc,bias_cv,nmax,nsolid,nclusters,Q6,mean_q6bar,n_q6bar,nmax_q6bar,u,rho,rg,aniso,f_fcc,f_hcp,f_bcc,csizes\n";
    }

    int total_cyc = a.us_eq + a.us_prod;
    for (int cyc = 0; cyc < total_cyc; ++cyc) {
        // 1. HMC trajectory move (NVE Velocity-Verlet + exact Metropolis on dH + dVb)
        bx = sys.x; by = sys.y; bz = sys.z;
        bfx = sys.fx; bfy = sys.fy; bfz = sys.fz;
        bU = sys.U; bW = sys.W;
        refresh_us_momenta(sys, a, rng);
        double H0 = sys.U + sys.kinetic();
        for (int s = 0; s < a.hmc_steps; ++s) sys.step_vv(a.dt);
        double H1 = sys.U + sys.kinetic();
        auto op_new = sys.compute_ops(a.r_nn, a.c_th, a.n_b, false, false);
        double cv_new = get_bias_cv(a.bias_op, op_new, sys);
        double vb_new = bias_pot(a, cv_new);
        double dE = (H1 - H0) + (vb_new - vb_cur);
        ++hmc_tot;
        if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
            ++hmc_acc;
            op_cur = op_new; cv_cur = cv_new; vb_cur = vb_new;
        } else {
            sys.x = bx; sys.y = by; sys.z = bz;
            sys.fx = bfx; sys.fy = bfy; sys.fz = bfz;
            sys.U = bU; sys.W = bW; sys.nlist_valid = false;
        }

        // 2. Exact NPT MC volume move in ln(V)
        for (int vm = 0; vm < a.vol_every; ++vm) {
            double V0 = sys.V();
            double L0 = sys.Lx;
            double U0 = sys.U;
            double dlnV = (2.0 * rng.uniform() - 1.0) * a.dv_max;
            double V1 = V0 * std::exp(dlnV);
            double s = std::cbrt(V1 / V0);
            bx = sys.x; by = sys.y; bz = sys.z;
            sys.Lx = sys.Ly = sys.Lz = L0 * s;
            for (int i = 0; i < sys.N; ++i) { sys.x[i] *= s; sys.y[i] *= s; sys.z[i] *= s; }
            double U1 = sys.compute_energy_direct();
            sys.nlist_valid = false;
            auto op_v = sys.compute_ops(a.r_nn, a.c_th, a.n_b, false, false);
            // compute_energy_direct() returns U1 without updating sys.U.
            // Bias a proposed volume using its own energy, before acceptance.
            double cv_v = (a.bias_op == "u" && !a.archived_us)
                          ? U1 / sys.N : get_bias_cv(a.bias_op, op_v, sys);
            double vb_v = bias_pot(a, cv_v);
            // d(ln V) proposal is symmetric, target density p(ln V) ~ V^{N+1} exp(-beta(U + PV + Vb))
            double arg = -beta * ((U1 - U0) + a.P * (V1 - V0) + (vb_v - vb_cur)) + (sys.N + 1) * dlnV;
            ++vol_tot;
            if (arg >= 0.0 || rng.uniform() < std::exp(arg)) {
                ++vol_acc;
                sys.U = U1;
                sys.compute_forces();
                op_cur = op_v; cv_cur = cv_v; vb_cur = vb_v;
                if (a.bias_op == "u" && !a.archived_us) {
                    cv_cur = sys.U / sys.N;
                    vb_cur = bias_pot(a, cv_cur);
                }
            } else {
                sys.Lx = sys.Ly = sys.Lz = L0;
                sys.x = bx; sys.y = by; sys.z = bz;
                sys.nlist_valid = false;
                sys.compute_forces();
            }
        }

        // Record production samples
        if (cyc >= a.us_eq && (cyc - a.us_eq) % a.sample_every == 0) {
            bool morph = ((cyc - a.us_eq) % (a.sample_every * 5) == 0);
            auto op_out = morph ? sys.compute_ops(a.r_nn, a.c_th, a.n_b, true, true) : op_cur;
            if (fout.is_open()) {
                fout << (cyc - a.us_eq) << "," << cv_cur << "," << op_out.nmax << "," << op_out.nsolid
                     << "," << op_out.nclusters << "," << op_out.Q6 << "," << op_out.mean_q6bar
                     << "," << op_out.n_q6bar << "," << op_out.nmax_q6bar
                     << "," << sys.U / sys.N << "," << sys.rho()
                     << "," << op_out.rg_max << "," << op_out.aniso_max
                     << "," << op_out.f_fcc << "," << op_out.f_hcp << "," << op_out.f_bcc << ",";
                // Compact cluster-size list (sorted desc, sizes >= 2 separated by ;)
                auto cs = op_out.cluster_sizes;
                std::sort(cs.rbegin(), cs.rend());
                bool first = true;
                for (int c : cs) {
                    if (c < 2) break;
                    if (!first) fout << ";";
                    fout << c;
                    first = false;
                }
                fout << "\n";
            }
        }
    }
    if (!a.save_cfg.empty()) sys.save_cfg(a.save_cfg);
    std::cout << std::setprecision(5)
              << "US_DONE op=" << a.bias_op << " op0=" << a.op0 << " k=" << a.k_bias
              << " T=" << a.T << " P=" << a.P << " N=" << sys.N
              << " hmc_acc=" << (double)hmc_acc / std::max(1LL, hmc_tot)
              << " vol_acc=" << (double)vol_acc / std::max(1LL, vol_tot)
              << " last_cv=" << cv_cur << " last_nmax=" << op_cur.nmax
              << " last_Q6=" << op_cur.Q6 << " out=" << a.out_file << "\n";
}

// ------------------------- Mode: committor (shoot from saved cfg) -------------------------
void mode_committor(const Args &a) {
    System base;
    base.pot.init(parse_pot(a.pot), a.rc);
    if (!base.load_cfg(a.init_cfg)) { std::cerr << "Failed to load " << a.init_cfg << "\n"; std::exit(1); }
    auto op0 = base.compute_ops(a.r_nn, a.c_th, a.n_b, true, true);
    int n_A = 0, n_B = 0, n_un = 0;
    for (int sh = 0; sh < a.n_shots; ++sh) {
        RNG rng(a.seed + 7919ULL * sh);
        System sys = base;
        sys.assign_velocities(a.T, rng);
        sys.compute_forces();
        int outcome = 0;
        for (int s = 0; s < a.prod_steps; ++s) {
            npt_step(sys, a, a.T, rng);
            if ((s + 1) % a.sample_every == 0) {
                auto op = sys.compute_ops(a.r_nn, a.c_th, a.n_b, false, false);
                if (op.nmax <= a.n_liq_thresh) { outcome = -1; break; }
                if (op.nmax >= a.n_xtal_thresh) { outcome = +1; break; }
            }
        }
        if (outcome == -1) ++n_A;
        else if (outcome == +1) ++n_B;
        else ++n_un;
    }
    double pB = (n_A + n_B > 0) ? (double)n_B / (n_A + n_B) : -1.0;
    std::cout << "COMMITTOR cfg=" << a.init_cfg << " n0=" << op0.nmax << " Q6_0=" << op0.Q6
              << " rg0=" << op0.rg_max << " aniso0=" << op0.aniso_max
              << " n_A=" << n_A << " n_B=" << n_B << " n_un=" << n_un
              << " pB=" << pB << "\n";
}

// ------------------------- Mode: ffs (Direct Forward Flux Sampling on nmax!) -------------------------
void mode_ffs(const Args &a) {
    // Parse interfaces
    std::vector<int> lams;
    {
        std::stringstream ss(a.ffs_lams);
        std::string tok;
        while (std::getline(ss, tok, ',')) lams.push_back(std::stoi(tok));
    }
    int nL = (int)lams.size();
    int lamA = a.n_liq_thresh; // basin A upper boundary

    // Save compact snapshots in memory (N<=2000 * 3 doubles * 200 cfgs ~ 10 MB!)
    struct Snap {
        double L;
        std::vector<double> x, y, z;
    };

    RNG rng(a.seed);
    System sys;
    sys.pot.init(parse_pot(a.pot), a.rc);
    sys.init_fcc_N(a.N, a.rho_init);
    sys.assign_velocities(a.T_eq, rng);
    sys.compute_forces();
    for (int s = 0; s < a.eq_steps; ++s) npt_step(sys, a, a.T_eq, rng);
    // Quench to T and briefly relax in basin A
    for (int s = 0; s < a.quench_t; ++s) npt_step(sys, a, a.T, rng);

    // Stage 0: compute flux Phi_0 across lambda_0 from basin A
    std::vector<Snap> pool;
    pool.reserve(a.ffs_n0);
    int prev_n = sys.compute_ops(a.r_nn, a.c_th, a.n_b, false, false).nmax;
    bool in_A = (prev_n <= lamA);
    long long tot_A_steps = 0;
    double sum_V = 0.0; long long cnt_V = 0;
    int max_s0_steps = a.prod_steps;
    for (int s = 0; s < max_s0_steps && (int)pool.size() < a.ffs_n0; ++s) {
        npt_step(sys, a, a.T, rng);
        if ((s + 1) % a.sample_every == 0) {
            auto op = sys.compute_ops(a.r_nn, a.c_th, a.n_b, false, false);
            if (in_A) { tot_A_steps += a.sample_every; sum_V += sys.V(); ++cnt_V; }
            if (op.nmax <= lamA) in_A = true;
            else if (in_A && op.nmax >= lams[0]) {
                pool.push_back({sys.Lx, sys.x, sys.y, sys.z});
                in_A = false;
            }
            // If system accidentally fully crystallized, re-melt and continue
            if (op.nmax >= lams.back()) {
                sys.assign_velocities(a.T_eq, rng);
                for (int r = 0; r < 1000; ++r) npt_step(sys, a, a.T_eq, rng);
                for (int r = 0; r < a.quench_t; ++r) npt_step(sys, a, a.T, rng);
                in_A = (sys.compute_ops(a.r_nn, a.c_th, a.n_b, false, false).nmax <= lamA);
            }
        }
    }
    double t_A = tot_A_steps * a.dt;
    double V_avg = (cnt_V > 0) ? sum_V / cnt_V : sys.V();
    double phi0 = (double)pool.size() / std::max(t_A * V_avg, 1e-30);
    std::cout << std::setprecision(8)
              << "FFS_STAGE 0 lam=" << lams[0] << " n_cross=" << pool.size()
              << " t_A=" << t_A << " V_avg=" << V_avg << " phi0=" << phi0 << "\n";
    if (pool.empty()) { std::cout << "FFS_FAILED_STAGE0\n"; return; }

    // Stages i = 0 .. nL-2: shoot from pool at lam_i toward lam_{i+1} vs lamA
    double J = phi0;
    std::vector<double> probs;
    for (int i = 0; i < nL - 1; ++i) {
        std::vector<Snap> next_pool;
        int n_succ = 0, n_fail = 0, n_un = 0;
        for (int m = 0; m < a.ffs_M; ++m) {
            const Snap &sp = pool[rng.next_u64() % pool.size()];
            sys.Lx = sys.Ly = sys.Lz = sp.L;
            sys.x = sp.x; sys.y = sp.y; sys.z = sp.z;
            sys.nlist_valid = false;
            sys.assign_velocities(a.T, rng);
            sys.compute_forces();
            int outcome = 0;
            for (int s = 0; s < 4000; ++s) {
                npt_step(sys, a, a.T, rng);
                if ((s + 1) % a.sample_every == 0) {
                    auto op = sys.compute_ops(a.r_nn, a.c_th, a.n_b, false, false);
                    if (op.nmax >= lams[i + 1]) {
                        outcome = 1;
                        next_pool.push_back({sys.Lx, sys.x, sys.y, sys.z});
                        break;
                    }
                    if (op.nmax <= lamA) { outcome = -1; break; }
                }
            }
            if (outcome == 1) ++n_succ;
            else if (outcome == -1) ++n_fail;
            else ++n_un;
        }
        double p = (n_succ + n_fail > 0) ? (double)n_succ / (n_succ + n_fail) : 0.0;
        probs.push_back(p);
        J *= p;
        std::cout << "FFS_STAGE " << (i + 1) << " lam_from=" << lams[i] << " lam_to=" << lams[i + 1]
                  << " succ=" << n_succ << " fail=" << n_fail << " un=" << n_un
                  << " P=" << p << " P_err=" << std::sqrt(p * (1 - p) / std::max(1, n_succ + n_fail))
                  << " J_cum=" << J << "\n";
        if (next_pool.empty()) { std::cout << "FFS_FAILED_STAGE " << (i + 1) << "\n"; return; }
        pool = std::move(next_pool);
    }
    double tau_pred = 1.0 / std::max(J * V_avg, 1e-30);
    std::cout << "FFS_DONE N=" << a.N << " T=" << a.T << " P=" << a.P
              << " phi0=" << phi0 << " J=" << J << " tau_JV=" << tau_pred << "\n";
}

#ifndef LJ_SPINODAL_LIBRARY
int main(int argc, char **argv) {
    Args a = parse_args(argc, argv);
    if (a.mode == "test") mode_test(a);
    else if (a.mode == "fcc_eos") mode_fcc_eos(a);
    else if (a.mode == "liq_eq") mode_liq_eq(a);
    else if (a.mode == "coexist") mode_coexist(a);
    else if (a.mode == "mfpt") mode_mfpt(a);
    else if (a.mode == "us") mode_us(a);
    else if (a.mode == "committor") mode_committor(a);
    else if (a.mode == "ffs") mode_ffs(a);
    else { std::cerr << "Unknown mode: " << a.mode << "\n"; return 1; }
    return 0;
}
#endif
