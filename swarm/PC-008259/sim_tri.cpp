// sim_tri.cpp — Fast C++17 + OpenMP engine for the Simon-Barrat-Berthier (PRX 2026)
// triangular WCA+FENE molecular glass former (PC-008259).
// Supports:
//   - test      : unit tests (single-mol virial & <U>, Hessian FD check, MD NVE energy, harmonic FL limit)
//   - eos       : high-T isothermal density sweep for exact S_tot reference
//   - eq        : flip-MC equilibration & thermodynamics + config saving + g(r)/S(q)/MC C2(t)
//   - fl        : exact Frenkel-Ladd TI (CM-subtracted tether, local MC) on saved configs
//   - pel       : FIRE/L-BFGS inherent structure + exact LAPACK dsyevd Hessian + intra/inter projection + anharmonic M2
//   - md        : physical NVT MD (velocity Verlet or rRESPA with CSVR thermostat) for Fs, Fs_cm, C2, MSD
//   - cal       : calorimetric nonequilibrium glass cooling/heating branch for S_exc^cal proxy
//
// Compile: g++ -O3 -march=native -fopenmp -std=c++17 sim_tri.cpp -o sim_tri -lopenblas -llapack -lm

#include <algorithm>
#include <array>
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
#include <omp.h>

extern "C" {
void dsyevd_(const char* jobz, const char* uplo, const int* n, double* a,
             const int* lda, double* w, double* work, const int* lwork,
             int* iwork, const int* liwork, int* info);
}

static constexpr double SIG_TYPE[3] = {0.9, 1.0, 1.1};
static constexpr double A_FENE = 33.75;
static constexpr double R2_16 = 1.12246204830937298143; // 2^(1/6)
static constexpr double PI = 3.14159265358979323846;

// Precomputed pair parameters by type (0=A, 1=B, 2=C)
struct PairParams {
    double sig[3][3];
    double sig2[3][3];
    double rc[3][3];
    double rc2[3][3];
    double r0[3][3];
    double r02[3][3];
    double req[3][3];
    double k_extra;
    double rc_max;

    PairParams(double ke = 0.0) : k_extra(ke) {
        rc_max = 0.0;
        for (int a = 0; a < 3; ++a) {
            for (int b = 0; b < 3; ++b) {
                double s = 0.5 * (SIG_TYPE[a] + SIG_TYPE[b]);
                sig[a][b] = s;
                sig2[a][b] = s * s;
                rc[a][b] = R2_16 * s;
                rc2[a][b] = rc[a][b] * rc[a][b];
                r0[a][b] = 1.5 * s;
                r02[a][b] = r0[a][b] * r0[a][b];
                rc_max = std::max(rc_max, rc[a][b]);
                // Exact equilibrium bond length of WCA + FENE
                double r = 0.96 * s;
                for (int it = 0; it < 30; ++it) {
                    double s2 = (s / r) * (s / r);
                    double s6 = s2 * s2 * s2;
                    double u = (r / r0[a][b]) * (r / r0[a][b]);
                    double du = 4.0 * (-12.0 * s6 * s6 + 6.0 * s6) / r
                              + 2.0 * A_FENE * r / (r02[a][b] * (1.0 - u));
                    double d2u = 4.0 * (156.0 * s6 * s6 - 42.0 * s6) / (r * r)
                               + 2.0 * A_FENE * (1.0 + u) / (r02[a][b] * (1.0 - u) * (1.0 - u));
                    r -= du / d2u;
                }
                req[a][b] = r;
            }
        }
    }
};

// Fast xoshiro256** PRNG
struct RNG {
    uint64_t s[4];
    explicit RNG(uint64_t seed = 123456789ULL) {
        auto splitmix = [](uint64_t& x) {
            uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            return z ^ (z >> 31);
        };
        for (int i = 0; i < 4; ++i) s[i] = splitmix(seed);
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
    inline int randint(int n) { return static_cast<int>(uniform() * n); }
    inline double normal() {
        double u1 = std::max(1e-300, uniform());
        double u2 = uniform();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * PI * u2);
    }
};

struct System {
    int M = 0;         // number of molecules
    int N = 0;         // 3 * M atoms
    double L = 1.0;    // cubic box length
    double halfL = 0.5;
    double invL = 1.0;
    double rc_max2 = 1.6;
    PairParams pp;

    std::vector<double> x, y, z;       // wrapped positions in [0, L)
    std::vector<double> ux, uy, uz;    // unwrapped positions (or displacements)
    std::vector<int> type;             // 0, 1, 2 (swapped by flip MC; atom index stays fixed!)

    // Cell list (doubly linked)
    int nc = 1;
    int ncells = 1;
    double cell_w = 1.0;
    std::vector<int> head, next_a, prev_a, cell_of;
    std::vector<int> cell_nbrs; // 27 neighbors per cell (flat: 27 * c + k)

    System() = default;
    System(int M_, double rho, double k_extra = 0.0) : M(M_), N(3 * M_), pp(k_extra) {
        double V = static_cast<double>(N) / rho;
        L = std::cbrt(V);
        halfL = 0.5 * L;
        invL = 1.0 / L;
        rc_max2 = pp.rc_max * pp.rc_max;
        x.assign(N, 0.0); y.assign(N, 0.0); z.assign(N, 0.0);
        ux.assign(N, 0.0); uy.assign(N, 0.0); uz.assign(N, 0.0);
        type.assign(N, 0);
        for (int m = 0; m < M; ++m) {
            type[3 * m + 0] = 0;
            type[3 * m + 1] = 1;
            type[3 * m + 2] = 2;
        }
        setup_cells();
    }

    inline double min_img(double d) const {
        if (d > halfL) d -= L;
        else if (d < -halfL) d += L;
        return d;
    }
    inline double wrap(double a) const {
        if (a >= L) { a -= L; if (a >= L) a -= L * std::floor(a * invL); }
        else if (a < 0.0) { a += L; if (a < 0.0) a -= L * std::floor(a * invL); }
        return a;
    }

    void setup_cells() {
        nc = static_cast<int>(std::floor(L / pp.rc_max));
        if (nc < 1) nc = 1;
        if (nc > 24) nc = 24;
        if (nc < 3) nc = 1; // use brute-force single cell when box is tiny
        ncells = nc * nc * nc;
        cell_w = L / nc;
        head.assign(ncells, -1);
        next_a.assign(N, -1);
        prev_a.assign(N, -1);
        cell_of.assign(N, 0);
        cell_nbrs.assign(ncells * 27, 0);
        for (int ix = 0; ix < nc; ++ix)
        for (int iy = 0; iy < nc; ++iy)
        for (int iz = 0; iz < nc; ++iz) {
            int c = (ix * nc + iy) * nc + iz;
            int k = 0;
            for (int dx = -1; dx <= 1; ++dx)
            for (int dy = -1; dy <= 1; ++dy)
            for (int dz = -1; dz <= 1; ++dz) {
                int jx = (ix + dx + nc) % nc;
                int jy = (iy + dy + nc) % nc;
                int jz = (iz + dz + nc) % nc;
                cell_nbrs[27 * c + k++] = (jx * nc + jy) * nc + jz;
            }
        }
    }

    inline int get_cell(double px, double py, double pz) const {
        if (nc == 1) return 0;
        int ix = static_cast<int>(px / cell_w); if (ix >= nc) ix = nc - 1; if (ix < 0) ix = 0;
        int iy = static_cast<int>(py / cell_w); if (iy >= nc) iy = nc - 1; if (iy < 0) iy = 0;
        int iz = static_cast<int>(pz / cell_w); if (iz >= nc) iz = nc - 1; if (iz < 0) iz = 0;
        return (ix * nc + iy) * nc + iz;
    }

    void build_cells() {
        std::fill(head.begin(), head.end(), -1);
        for (int i = 0; i < N; ++i) {
            x[i] = wrap(x[i]); y[i] = wrap(y[i]); z[i] = wrap(z[i]);
            int c = get_cell(x[i], y[i], z[i]);
            cell_of[i] = c;
            prev_a[i] = -1;
            next_a[i] = head[c];
            if (head[c] != -1) prev_a[head[c]] = i;
            head[c] = i;
        }
    }

    inline void move_atom_cell(int i, int new_c) {
        int old_c = cell_of[i];
        if (old_c == new_c) return;
        int p = prev_a[i], n = next_a[i];
        if (p != -1) next_a[p] = n; else head[old_c] = n;
        if (n != -1) prev_a[n] = p;
        prev_a[i] = -1;
        next_a[i] = head[new_c];
        if (head[new_c] != -1) prev_a[head[new_c]] = i;
        head[new_c] = i;
        cell_of[i] = new_c;
    }

    inline double u_wca(double r2, int ta, int tb) const {
        if (r2 >= pp.rc2[ta][tb]) return 0.0;
        double s2 = pp.sig2[ta][tb] / r2;
        double s6 = s2 * s2 * s2;
        return 4.0 * (s6 * s6 - s6 + 0.25);
    }

    inline double u_bond(double r2, int ta, int tb, bool& ok) const {
        double r02 = pp.r02[ta][tb];
        if (r2 >= r02) { ok = false; return 1e30; }
        double u = -A_FENE * std::log(1.0 - r2 / r02);
        if (pp.k_extra > 0.0) {
            double dr = std::sqrt(r2) - pp.req[ta][tb];
            u += 0.5 * pp.k_extra * dr * dr;
        }
        return u;
    }

    // Energy of atom i with all other atoms (WCA + 2 FENE bonds)
    inline double atom_energy(int i, double xi, double yi, double zi, int ti, bool& ok) const {
        ok = true;
        double e = 0.0;
        // Intramolecular bonds (FENE + extra)
        int m = i / 3;
        int base = 3 * m;
        for (int k = 0; k < 3; ++k) {
            int j = base + k;
            if (j == i) continue;
            double dx = min_img(xi - x[j]);
            double dy = min_img(yi - y[j]);
            double dz = min_img(zi - z[j]);
            double r2 = dx * dx + dy * dy + dz * dz;
            e += u_bond(r2, ti, type[j], ok);
            if (!ok) return 1e30;
        }
        // All WCA pairs via cell list
        if (nc == 1) {
            for (int j = 0; j < N; ++j) {
                if (j == i) continue;
                double dx = min_img(xi - x[j]);
                double dy = min_img(yi - y[j]);
                double dz = min_img(zi - z[j]);
                double r2 = dx * dx + dy * dy + dz * dz;
                e += u_wca(r2, ti, type[j]);
            }
        } else {
            int c = get_cell(xi, yi, zi);
            const int* nbrs = &cell_nbrs[27 * c];
            for (int kn = 0; kn < 27; ++kn) {
                for (int j = head[nbrs[kn]]; j != -1; j = next_a[j]) {
                    if (j == i) continue;
                    double dx = min_img(xi - x[j]);
                    double dy = min_img(yi - y[j]);
                    double dz = min_img(zi - z[j]);
                    double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 < rc_max2) e += u_wca(r2, ti, type[j]);
                }
            }
        }
        return e;
    }

    struct EnergyVirial {
        double u_tot = 0.0, u_intra = 0.0, u_inter = 0.0, vir = 0.0, vir_mol = 0.0;
    };

    EnergyVirial compute_energy_virial() const {
        EnergyVirial ev;
        // Precompute wrapped molecule CMs for exact low-variance molecular CM virial
        std::vector<double> mcx(M), mcy(M), mcz(M);
        for (int m = 0; m < M; ++m) {
            int b = 3 * m;
            double x0 = x[b], y0 = y[b], z0 = z[b];
            double d1x = min_img(x[b+1] - x0), d1y = min_img(y[b+1] - y0), d1z = min_img(z[b+1] - z0);
            double d2x = min_img(x[b+2] - x0), d2y = min_img(y[b+2] - y0), d2z = min_img(z[b+2] - z0);
            mcx[m] = wrap(x0 + (d1x + d2x) / 3.0);
            mcy[m] = wrap(y0 + (d1y + d2y) / 3.0);
            mcz[m] = wrap(z0 + (d1z + d2z) / 3.0);
        }
        // Bonds (FENE + extra)
        for (int m = 0; m < M; ++m) {
            int b = 3 * m;
            int pairs[3][2] = {{b, b + 1}, {b + 1, b + 2}, {b + 2, b}};
            for (int p = 0; p < 3; ++p) {
                int i = pairs[p][0], j = pairs[p][1];
                int ti = type[i], tj = type[j];
                double dx = min_img(x[i] - x[j]);
                double dy = min_img(y[i] - y[j]);
                double dz = min_img(z[i] - z[j]);
                double r2 = dx * dx + dy * dy + dz * dz;
                double r02 = pp.r02[ti][tj];
                double denom = 1.0 - r2 / r02;
                double ub = -A_FENE * std::log(denom);
                double w = -2.0 * A_FENE * r2 / (r02 * denom);
                if (pp.k_extra > 0.0) {
                    double r = std::sqrt(r2);
                    double dr = r - pp.req[ti][tj];
                    ub += 0.5 * pp.k_extra * dr * dr;
                    w -= pp.k_extra * r * dr;
                }
                ev.u_intra += ub;
                ev.vir += w;
            }
        }
        // All WCA pairs
        auto accum_wca = [&](int i, int j, double dx, double dy, double dz, double r2) {
            int ti = type[i], tj = type[j];
            if (r2 < pp.rc2[ti][tj]) {
                double invr2 = 1.0 / r2;
                double s2 = pp.sig2[ti][tj] * invr2;
                double s6 = s2 * s2 * s2;
                double u = 4.0 * (s6 * s6 - s6 + 0.25);
                double foverr = 48.0 * invr2 * s6 * (s6 - 0.5);
                double w = foverr * r2;
                int mi = i / 3, mj = j / 3;
                if (mi == mj) {
                    ev.u_intra += u;
                } else {
                    ev.u_inter += u;
                    double rx = min_img(mcx[mi] - mcx[mj]);
                    double ry = min_img(mcy[mi] - mcy[mj]);
                    double rz = min_img(mcz[mi] - mcz[mj]);
                    ev.vir_mol += foverr * (rx * dx + ry * dy + rz * dz);
                }
                ev.vir += w;
            }
        };
        if (nc == 1) {
            for (int i = 0; i < N; ++i) {
                for (int j = i + 1; j < N; ++j) {
                    double dx = min_img(x[i] - x[j]);
                    double dy = min_img(y[i] - y[j]);
                    double dz = min_img(z[i] - z[j]);
                    double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 < rc_max2) accum_wca(i, j, dx, dy, dz, r2);
                }
            }
        } else {
            for (int c = 0; c < ncells; ++c) {
                const int* nbrs = &cell_nbrs[27 * c];
                for (int i = head[c]; i != -1; i = next_a[i]) {
                    double xi = x[i], yi = y[i], zi = z[i];
                    for (int kn = 0; kn < 27; ++kn) {
                        for (int j = head[nbrs[kn]]; j != -1; j = next_a[j]) {
                            if (j <= i) continue;
                            double dx = min_img(xi - x[j]);
                            double dy = min_img(yi - y[j]);
                            double dz = min_img(zi - z[j]);
                            double r2 = dx * dx + dy * dy + dz * dz;
                            if (r2 < rc_max2) accum_wca(i, j, dx, dy, dz, r2);
                        }
                    }
                }
            }
        }
        ev.u_tot = ev.u_intra + ev.u_inter;
        return ev;
    }

    // Initialize M molecules on a cubic lattice at low density, then compress smoothly to target rho
    void init_lattice_and_compress(double target_rho, RNG& rng) {
        double rho_init = std::min(target_rho, 0.15);
        double V0 = static_cast<double>(N) / rho_init;
        double L0 = std::cbrt(V0);
        L = L0; halfL = 0.5 * L; invL = 1.0 / L;
        int nside = static_cast<int>(std::ceil(std::cbrt(static_cast<double>(M))));
        double sp = L / nside;
        // Exact equilateral-ish triangle offsets around CM
        double rAB = pp.req[0][1], rAC = pp.req[0][2], rBC = pp.req[1][2];
        // Place A at (0,0,0), B at (rAB,0,0), C in xy plane
        double cx = (rAB * rAB + rAC * rAC - rBC * rBC) / (2.0 * rAB);
        double cy = std::sqrt(std::max(1e-8, rAC * rAC - cx * cx));
        double cmx = (0.0 + rAB + cx) / 3.0;
        double cmy = cy / 3.0;
        double off[3][3] = {
            {-cmx, -cmy, 0.0},
            {rAB - cmx, -cmy, 0.0},
            {cx - cmx, cy - cmy, 0.0}
        };
        int idx = 0;
        for (int ix = 0; ix < nside && idx < M; ++ix)
        for (int iy = 0; iy < nside && idx < M; ++iy)
        for (int iz = 0; iz < nside && idx < M; ++iz) {
            double mx = (ix + 0.5) * sp;
            double my = (iy + 0.5) * sp;
            double mz = (iz + 0.5) * sp;
            // Random 3D rotation
            double u1 = rng.uniform(), u2 = rng.uniform(), u3 = rng.uniform();
            double sq1 = std::sqrt(1.0 - u1), squ = std::sqrt(u1);
            double q0 = sq1 * std::sin(2.0 * PI * u2);
            double q1 = sq1 * std::cos(2.0 * PI * u2);
            double q2 = squ * std::sin(2.0 * PI * u3);
            double q3 = squ * std::cos(2.0 * PI * u3);
            double R[3][3] = {
                {1 - 2*(q2*q2+q3*q3), 2*(q1*q2-q0*q3), 2*(q1*q3+q0*q2)},
                {2*(q1*q2+q0*q3), 1 - 2*(q1*q1+q3*q3), 2*(q2*q3-q0*q1)},
                {2*(q1*q3-q0*q2), 2*(q2*q3+q0*q1), 1 - 2*(q1*q1+q2*q2)}
            };
            for (int a = 0; a < 3; ++a) {
                int id = 3 * idx + a;
                type[id] = a;
                double rx = R[0][0]*off[a][0] + R[0][1]*off[a][1] + R[0][2]*off[a][2];
                double ry = R[1][0]*off[a][0] + R[1][1]*off[a][1] + R[1][2]*off[a][2];
                double rz = R[2][0]*off[a][0] + R[2][1]*off[a][1] + R[2][2]*off[a][2];
                ux[id] = mx + rx; uy[id] = my + ry; uz[id] = mz + rz;
                x[id] = wrap(ux[id]); y[id] = wrap(uy[id]); z[id] = wrap(uz[id]);
            }
            idx++;
        }
        setup_cells();
        build_cells();

        // Compress in steps to target_rho at high T=8.0, rescaling molecular CMs only
        double cur_rho = rho_init;
        double delta = 0.20;
        while (cur_rho < target_rho - 1e-12) {
            double next_rho = std::min(target_rho, cur_rho * 1.12);
            double scale = std::cbrt(cur_rho / next_rho);
            // Rescale molecule CMs while keeping internal vectors intact
            for (int m = 0; m < M; ++m) {
                int b = 3 * m;
                double x0 = x[b], y0 = y[b], z0 = z[b];
                double d1x = min_img(x[b+1] - x0), d1y = min_img(y[b+1] - y0), d1z = min_img(z[b+1] - z0);
                double d2x = min_img(x[b+2] - x0), d2y = min_img(y[b+2] - y0), d2z = min_img(z[b+2] - z0);
                double cmx_m = x0 + (d1x + d2x) / 3.0;
                double cmy_m = y0 + (d1y + d2y) / 3.0;
                double cmz_m = z0 + (d1z + d2z) / 3.0;
                double ncmx = wrap(cmx_m) * scale;
                double ncmy = wrap(cmy_m) * scale;
                double ncmz = wrap(cmz_m) * scale;
                double ox[3] = {-(d1x+d2x)/3.0, d1x-(d1x+d2x)/3.0, d2x-(d1x+d2x)/3.0};
                double oy[3] = {-(d1y+d2y)/3.0, d1y-(d1y+d2y)/3.0, d2y-(d1y+d2y)/3.0};
                double oz[3] = {-(d1z+d2z)/3.0, d1z-(d1z+d2z)/3.0, d2z-(d1z+d2z)/3.0};
                for (int a = 0; a < 3; ++a) {
                    ux[b+a] = ncmx + ox[a]; uy[b+a] = ncmy + oy[a]; uz[b+a] = ncmz + oz[a];
                }
            }
            cur_rho = next_rho;
            L = std::cbrt(static_cast<double>(N) / cur_rho);
            halfL = 0.5 * L;
            invL = 1.0 / L;
            for (int i = 0; i < N; ++i) {
                x[i] = wrap(ux[i]); y[i] = wrap(uy[i]); z[i] = wrap(uz[i]);
            }
            setup_cells();
            build_cells();
            // Relax overlaps with high-T MC
            for (int sw = 0; sw < 200; ++sw) mc_sweep(8.0, 0.2, delta, rng);
        }
        // Reset unwrapped coordinates to wrapped
        ux = x; uy = y; uz = z;
    }

    // One MC sweep = N trial moves (p_flip intramolecular swaps, 1-p_flip single-atom displacements)
    struct MCStats { long t_att = 0, t_acc = 0, f_att = 0, f_acc = 0; };

    MCStats mc_sweep(double T, double p_flip, double delta, RNG& rng) {
        double beta = 1.0 / T;
        MCStats st;
        for (int step = 0; step < N; ++step) {
            if (p_flip > 0.0 && rng.uniform() < p_flip) {
                st.f_att++;
                int m = rng.randint(M);
                int pair_id = rng.randint(3);
                int b = 3 * m;
                int i = b + pair_id;
                int j = b + ((pair_id + 1) % 3);
                int ti = type[i], tj = type[j];
                if (ti == tj) { st.f_acc++; continue; }
                bool ok1, ok2;
                // Compute old energy of i and j (double-counting pair i-j cancels since sig_ij is symmetric!)
                double e_old = atom_energy(i, x[i], y[i], z[i], ti, ok1)
                             + atom_energy(j, x[j], y[j], z[j], tj, ok2);
                // Temporarily swap types
                type[i] = tj; type[j] = ti;
                double e_new = atom_energy(i, x[i], y[i], z[i], tj, ok1);
                if (ok1) e_new += atom_energy(j, x[j], y[j], z[j], ti, ok2);
                else ok2 = false;
                if (ok1 && ok2) {
                    double dE = e_new - e_old;
                    if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
                        st.f_acc++;
                    } else {
                        type[i] = ti; type[j] = tj;
                    }
                } else {
                    type[i] = ti; type[j] = tj;
                }
            } else {
                st.t_att++;
                int i = rng.randint(N);
                int ti = type[i];
                double dx = (rng.uniform() - 0.5) * delta;
                double dy = (rng.uniform() - 0.5) * delta;
                double dz = (rng.uniform() - 0.5) * delta;
                double nx = wrap(x[i] + dx);
                double ny = wrap(y[i] + dy);
                double nz = wrap(z[i] + dz);
                bool ok_old, ok_new;
                double e_new = atom_energy(i, nx, ny, nz, ti, ok_new);
                if (!ok_new) continue;
                double e_old = atom_energy(i, x[i], y[i], z[i], ti, ok_old);
                double dE = e_new - e_old;
                if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
                    x[i] = nx; y[i] = ny; z[i] = nz;
                    ux[i] += dx; uy[i] += dy; uz[i] += dz;
                    move_atom_cell(i, get_cell(nx, ny, nz));
                    st.t_acc++;
                }
            }
        }
        return st;
    }

    // Intermolecular WCA energy of molecule m (all 3 atoms against atoms j with j/3 != m)
    inline double mol_inter_energy(int m, const double nx[3], const double ny[3], const double nz[3]) const {
        double e = 0.0;
        int b = 3 * m;
        for (int a = 0; a < 3; ++a) {
            int i = b + a;
            int ti = type[i];
            double xi = nx[a], yi = ny[a], zi = nz[a];
            if (nc == 1) {
                for (int j = 0; j < N; ++j) {
                    if (j / 3 == m) continue;
                    double dx = min_img(xi - x[j]);
                    double dy = min_img(yi - y[j]);
                    double dz = min_img(zi - z[j]);
                    e += u_wca(dx*dx + dy*dy + dz*dz, ti, type[j]);
                }
            } else {
                int c = get_cell(xi, yi, zi);
                const int* nbrs = &cell_nbrs[27 * c];
                for (int kn = 0; kn < 27; ++kn) {
                    for (int j = head[nbrs[kn]]; j != -1; j = next_a[j]) {
                        if (j / 3 == m) continue;
                        double dx = min_img(xi - x[j]);
                        double dy = min_img(yi - y[j]);
                        double dz = min_img(zi - z[j]);
                        e += u_wca(dx*dx + dy*dy + dz*dz, ti, type[j]);
                    }
                }
            }
        }
        return e;
    }

    // Tethered local MC sweep with EXACT CM-subtracted harmonic spring:
    // U_tether = 0.5 * kappa * sum_i |d_i - S/N|^2
    // Combines single-atom moves + rigid molecular translations + rigid molecular rotations (exact detailed balance!)
    struct TethStats { long a_att = 0, a_acc = 0, m_att = 0, m_acc = 0, r_att = 0, r_acc = 0; };

    TethStats mc_sweep_tethered(double T, double kappa, double del_a, double del_m, double del_r,
                                std::vector<double>& dx_ref, std::vector<double>& dy_ref, std::vector<double>& dz_ref,
                                double& Sx, double& Sy, double& Sz, RNG& rng) {
        double beta = 1.0 / T;
        double invN = 1.0 / N;
        double one_minus_invN = 1.0 - invN;
        TethStats st;
        // 1. N single-atom moves
        for (int step = 0; step < N; ++step) {
            st.a_att++;
            int i = rng.randint(N);
            int ti = type[i];
            double mx = (rng.uniform() - 0.5) * del_a;
            double my = (rng.uniform() - 0.5) * del_a;
            double mz = (rng.uniform() - 0.5) * del_a;
            double dT = 2.0 * ((dx_ref[i] - Sx * invN) * mx
                             + (dy_ref[i] - Sy * invN) * my
                             + (dz_ref[i] - Sz * invN) * mz)
                      + one_minus_invN * (mx * mx + my * my + mz * mz);
            double dE_teth = 0.5 * kappa * dT;
            if (beta * dE_teth > 50.0) continue;

            double nx = wrap(x[i] + mx);
            double ny = wrap(y[i] + my);
            double nz = wrap(z[i] + mz);
            bool ok_old, ok_new;
            double e_new = atom_energy(i, nx, ny, nz, ti, ok_new);
            if (!ok_new) continue;
            double e_old = atom_energy(i, x[i], y[i], z[i], ti, ok_old);
            double dE = (e_new - e_old) + dE_teth;
            if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
                x[i] = nx; y[i] = ny; z[i] = nz;
                dx_ref[i] += mx; dy_ref[i] += my; dz_ref[i] += mz;
                Sx += mx; Sy += my; Sz += mz;
                move_atom_cell(i, get_cell(nx, ny, nz));
                st.a_acc++;
            }
        }
        // 2. M rigid molecular translation moves (relax soft collective modes fast!)
        for (int step = 0; step < M; ++step) {
            st.m_att++;
            int m = rng.randint(M);
            int b = 3 * m;
            double mx = (rng.uniform() - 0.5) * del_m;
            double my = (rng.uniform() - 0.5) * del_m;
            double mz = (rng.uniform() - 0.5) * del_m;
            double Dmx = dx_ref[b] + dx_ref[b+1] + dx_ref[b+2];
            double Dmy = dy_ref[b] + dy_ref[b+1] + dy_ref[b+2];
            double Dmz = dz_ref[b] + dz_ref[b+1] + dz_ref[b+2];
            double dT = 2.0 * ((Dmx - 3.0 * Sx * invN) * mx
                             + (Dmy - 3.0 * Sy * invN) * my
                             + (Dmz - 3.0 * Sz * invN) * mz)
                      + (3.0 - 9.0 * invN) * (mx * mx + my * my + mz * mz);
            double dE_teth = 0.5 * kappa * dT;
            if (beta * dE_teth > 50.0) continue;
            double ox[3] = {x[b], x[b+1], x[b+2]};
            double oy[3] = {y[b], y[b+1], y[b+2]};
            double oz[3] = {z[b], z[b+1], z[b+2]};
            double nx[3] = {wrap(ox[0]+mx), wrap(ox[1]+mx), wrap(ox[2]+mx)};
            double ny[3] = {wrap(oy[0]+my), wrap(oy[1]+my), wrap(oy[2]+my)};
            double nz[3] = {wrap(oz[0]+mz), wrap(oz[1]+mz), wrap(oz[2]+mz)};
            double e_old = mol_inter_energy(m, ox, oy, oz);
            double e_new = mol_inter_energy(m, nx, ny, nz);
            double dE = (e_new - e_old) + dE_teth;
            if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
                for (int a = 0; a < 3; ++a) {
                    int id = b + a;
                    x[id] = nx[a]; y[id] = ny[a]; z[id] = nz[a];
                    dx_ref[id] += mx; dy_ref[id] += my; dz_ref[id] += mz;
                    move_atom_cell(id, get_cell(nx[a], ny[a], nz[a]));
                }
                Sx += 3.0 * mx; Sy += 3.0 * my; Sz += 3.0 * mz;
                st.m_acc++;
            }
        }
        // 3. M rigid molecular rotation moves around CM (dS = 0 identically!)
        for (int step = 0; step < M; ++step) {
            st.r_att++;
            int m = rng.randint(M);
            int b = 3 * m;
            double ox[3] = {x[b], x[b+1], x[b+2]};
            double oy[3] = {y[b], y[b+1], y[b+2]};
            double oz[3] = {z[b], z[b+1], z[b+2]};
            double rrel[3][3];
            rrel[0][0] = 0.0; rrel[0][1] = 0.0; rrel[0][2] = 0.0;
            rrel[1][0] = min_img(ox[1] - ox[0]); rrel[1][1] = min_img(oy[1] - oy[0]); rrel[1][2] = min_img(oz[1] - oz[0]);
            rrel[2][0] = min_img(ox[2] - ox[0]); rrel[2][1] = min_img(oy[2] - oy[0]); rrel[2][2] = min_img(oz[2] - oz[0]);
            double cm[3] = {(rrel[1][0]+rrel[2][0])/3.0, (rrel[1][1]+rrel[2][1])/3.0, (rrel[1][2]+rrel[2][2])/3.0};
            for (int a = 0; a < 3; ++a) for (int d = 0; d < 3; ++d) rrel[a][d] -= cm[d];

            double uz_a = 2.0 * rng.uniform() - 1.0;
            double phi_a = 2.0 * PI * rng.uniform();
            double sr = std::sqrt(std::max(0.0, 1.0 - uz_a * uz_a));
            double ax[3] = {sr * std::cos(phi_a), sr * std::sin(phi_a), uz_a};
            double ang = (2.0 * rng.uniform() - 1.0) * del_r;
            double ca = std::cos(ang), sa = std::sin(ang), omc = 1.0 - ca;

            double del3[3][3];
            double dT = 0.0;
            double nx[3], ny[3], nz[3];
            for (int a = 0; a < 3; ++a) {
                double rx = rrel[a][0], ry = rrel[a][1], rz = rrel[a][2];
                double dot = ax[0]*rx + ax[1]*ry + ax[2]*rz;
                double cx = ax[1]*rz - ax[2]*ry;
                double cy = ax[2]*rx - ax[0]*rz;
                double cz = ax[0]*ry - ax[1]*rx;
                double nrx = rx * ca + cx * sa + ax[0] * dot * omc;
                double nry = ry * ca + cy * sa + ax[1] * dot * omc;
                double nrz = rz * ca + cz * sa + ax[2] * dot * omc;
                double ddx = nrx - rx, ddy = nry - ry, ddz = nrz - rz;
                del3[a][0] = ddx; del3[a][1] = ddy; del3[a][2] = ddz;
                int id = b + a;
                dT += 2.0 * (dx_ref[id]*ddx + dy_ref[id]*ddy + dz_ref[id]*ddz) + (ddx*ddx + ddy*ddy + ddz*ddz);
                nx[a] = wrap(ox[a] + ddx); ny[a] = wrap(oy[a] + ddy); nz[a] = wrap(oz[a] + ddz);
            }
            double dE_teth = 0.5 * kappa * dT;
            if (beta * dE_teth > 50.0) continue;
            double e_old = mol_inter_energy(m, ox, oy, oz);
            double e_new = mol_inter_energy(m, nx, ny, nz);
            double dE = (e_new - e_old) + dE_teth;
            if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
                for (int a = 0; a < 3; ++a) {
                    int id = b + a;
                    x[id] = nx[a]; y[id] = ny[a]; z[id] = nz[a];
                    dx_ref[id] += del3[a][0]; dy_ref[id] += del3[a][1]; dz_ref[id] += del3[a][2];
                    move_atom_cell(id, get_cell(nx[a], ny[a], nz[a]));
                }
                st.r_acc++;
            }
        }
        return st;
    }

    // Molecular orientation unit vector u_m: from CM to atom of index 3*m+1 (type B at t=0)
    void compute_orientations_and_cms(std::vector<double>& cmx, std::vector<double>& cmy, std::vector<double>& cmz,
                                      std::vector<double>& ox, std::vector<double>& oy, std::vector<double>& oz) const {
        cmx.resize(M); cmy.resize(M); cmz.resize(M);
        ox.resize(M); oy.resize(M); oz.resize(M);
        for (int m = 0; m < M; ++m) {
            int b = 3 * m;
            // Use unwrapped coords so CM is continuous
            double cx = (ux[b] + ux[b+1] + ux[b+2]) / 3.0;
            double cy = (uy[b] + uy[b+1] + uy[b+2]) / 3.0;
            double cz = (uz[b] + uz[b+1] + uz[b+2]) / 3.0;
            cmx[m] = cx; cmy[m] = cy; cmz[m] = cz;
            double vx = ux[b+1] - cx;
            double vy = uy[b+1] - cy;
            double vz = uz[b+1] - cz;
            double invn = 1.0 / std::sqrt(vx*vx + vy*vy + vz*vz);
            ox[m] = vx * invn; oy[m] = vy * invn; oz[m] = vz * invn;
        }
    }

    // Save/load config
    void save_config(const std::string& fname) const {
        std::ofstream f(fname);
        f << std::setprecision(17);
        f << M << " " << L << " " << pp.k_extra << "\n";
        for (int i = 0; i < N; ++i) {
            f << type[i] << " " << x[i] << " " << y[i] << " " << z[i] << "\n";
        }
    }

    static System load_config(const std::string& fname) {
        std::ifstream f(fname);
        if (!f) { std::cerr << "Cannot open " << fname << "\n"; std::exit(1); }
        int M_; double L_, ke_;
        f >> M_ >> L_ >> ke_;
        double rho = static_cast<double>(3 * M_) / (L_ * L_ * L_);
        System sys(M_, rho, ke_);
        sys.L = L_; sys.halfL = 0.5 * L_; sys.invL = 1.0 / L_;
        for (int i = 0; i < sys.N; ++i) {
            f >> sys.type[i] >> sys.x[i] >> sys.y[i] >> sys.z[i];
        }
        // Make unwrapped coordinates molecule-continuous (no split molecules across PBC)
        for (int m = 0; m < sys.M; ++m) {
            int b = 3 * m;
            sys.ux[b] = sys.x[b]; sys.uy[b] = sys.y[b]; sys.uz[b] = sys.z[b];
            for (int a = 1; a < 3; ++a) {
                sys.ux[b+a] = sys.x[b] + sys.min_img(sys.x[b+a] - sys.x[b]);
                sys.uy[b+a] = sys.y[b] + sys.min_img(sys.y[b+a] - sys.y[b]);
                sys.uz[b+a] = sys.z[b] + sys.min_img(sys.z[b+a] - sys.z[b]);
            }
        }
        sys.setup_cells();
        sys.build_cells();
        return sys;
    }

    // Forces (returns potential energy) — separated into intra and inter for rRESPA or combined
    double compute_forces_intra(std::vector<double>& fx, std::vector<double>& fy, std::vector<double>& fz,
                                bool zero_first = true) const {
        if (zero_first) {
            std::fill(fx.begin(), fx.end(), 0.0);
            std::fill(fy.begin(), fy.end(), 0.0);
            std::fill(fz.begin(), fz.end(), 0.0);
        }
        double u_intra = 0.0;
        for (int m = 0; m < M; ++m) {
            int b = 3 * m;
            int pairs[3][2] = {{b, b + 1}, {b + 1, b + 2}, {b + 2, b}};
            for (int p = 0; p < 3; ++p) {
                int i = pairs[p][0], j = pairs[p][1];
                int ti = type[i], tj = type[j];
                double dx = min_img(x[i] - x[j]);
                double dy = min_img(y[i] - y[j]);
                double dz = min_img(z[i] - z[j]);
                double r2 = dx * dx + dy * dy + dz * dz;
                double foverr = 0.0;
                // FENE
                double r02 = pp.r02[ti][tj];
                double denom = 1.0 - r2 / r02;
                u_intra += -A_FENE * std::log(denom);
                foverr -= 2.0 * A_FENE / (r02 * denom);
                if (pp.k_extra > 0.0) {
                    double r = std::sqrt(r2);
                    double dr = r - pp.req[ti][tj];
                    u_intra += 0.5 * pp.k_extra * dr * dr;
                    foverr -= pp.k_extra * dr / r;
                }
                // Intramolecular WCA
                if (r2 < pp.rc2[ti][tj]) {
                    double invr2 = 1.0 / r2;
                    double s2 = pp.sig2[ti][tj] * invr2;
                    double s6 = s2 * s2 * s2;
                    u_intra += 4.0 * (s6 * s6 - s6 + 0.25);
                    foverr += 48.0 * invr2 * s6 * (s6 - 0.5);
                }
                double fxij = foverr * dx, fyij = foverr * dy, fzij = foverr * dz;
                fx[i] += fxij; fy[i] += fyij; fz[i] += fzij;
                fx[j] -= fxij; fy[j] -= fyij; fz[j] -= fzij;
            }
        }
        return u_intra;
    }

    // Build Verlet list of intermolecular pairs only
    void build_verlet_inter(double skin, std::vector<int>& pi, std::vector<int>& pj) {
        build_cells();
        pi.clear(); pj.clear();
        double rv = pp.rc_max + skin;
        double rv2 = rv * rv;
        // Rebuild cells with cell width >= rv if needed
        int ncv = static_cast<int>(std::floor(L / rv));
        if (ncv < 3) {
            for (int i = 0; i < N; ++i) {
                for (int j = i + 1; j < N; ++j) {
                    if (i / 3 == j / 3) continue;
                    double dx = min_img(x[i] - x[j]);
                    double dy = min_img(y[i] - y[j]);
                    double dz = min_img(z[i] - z[j]);
                    if (dx*dx + dy*dy + dz*dz < rv2) { pi.push_back(i); pj.push_back(j); }
                }
            }
            return;
        }
        if (ncv > 24) ncv = 24;
        int ncv3 = ncv * ncv * ncv;
        double cw = L / ncv;
        std::vector<int> h(ncv3, -1), nx(N, -1);
        for (int i = 0; i < N; ++i) {
            int ix = std::min(ncv - 1, std::max(0, static_cast<int>(x[i] / cw)));
            int iy = std::min(ncv - 1, std::max(0, static_cast<int>(y[i] / cw)));
            int iz = std::min(ncv - 1, std::max(0, static_cast<int>(z[i] / cw)));
            int c = (ix * ncv + iy) * ncv + iz;
            nx[i] = h[c]; h[c] = i;
        }
        for (int ix = 0; ix < ncv; ++ix)
        for (int iy = 0; iy < ncv; ++iy)
        for (int iz = 0; iz < ncv; ++iz) {
            int c = (ix * ncv + iy) * ncv + iz;
            for (int i = h[c]; i != -1; i = nx[i]) {
                int mi = i / 3;
                double xi = x[i], yi = y[i], zi = z[i];
                for (int ddx = -1; ddx <= 1; ++ddx)
                for (int ddy = -1; ddy <= 1; ++ddy)
                for (int ddz = -1; ddz <= 1; ++ddz) {
                    int jx = (ix + ddx + ncv) % ncv;
                    int jy = (iy + ddy + ncv) % ncv;
                    int jz = (iz + ddz + ncv) % ncv;
                    int c2 = (jx * ncv + jy) * ncv + jz;
                    for (int j = h[c2]; j != -1; j = nx[j]) {
                        if (j <= i || j / 3 == mi) continue;
                        double dx = min_img(xi - x[j]);
                        double dy = min_img(yi - y[j]);
                        double dz = min_img(zi - z[j]);
                        if (dx*dx + dy*dy + dz*dz < rv2) { pi.push_back(i); pj.push_back(j); }
                    }
                }
            }
        }
    }

    double compute_forces_inter(const std::vector<int>& pi, const std::vector<int>& pj,
                                std::vector<double>& fx, std::vector<double>& fy, std::vector<double>& fz,
                                bool zero_first = true) const {
        if (zero_first) {
            std::fill(fx.begin(), fx.end(), 0.0);
            std::fill(fy.begin(), fy.end(), 0.0);
            std::fill(fz.begin(), fz.end(), 0.0);
        }
        double u_inter = 0.0;
        const size_t np = pi.size();
        for (size_t k = 0; k < np; ++k) {
            int i = pi[k], j = pj[k];
            double dx = min_img(x[i] - x[j]);
            double dy = min_img(y[i] - y[j]);
            double dz = min_img(z[i] - z[j]);
            double r2 = dx * dx + dy * dy + dz * dz;
            int ti = type[i], tj = type[j];
            if (r2 < pp.rc2[ti][tj]) {
                double invr2 = 1.0 / r2;
                double s2 = pp.sig2[ti][tj] * invr2;
                double s6 = s2 * s2 * s2;
                u_inter += 4.0 * (s6 * s6 - s6 + 0.25);
                double foverr = 48.0 * invr2 * s6 * (s6 - 0.5);
                double fxij = foverr * dx, fyij = foverr * dy, fzij = foverr * dz;
                fx[i] += fxij; fy[i] += fyij; fz[i] += fzij;
                fx[j] -= fxij; fy[j] -= fyij; fz[j] -= fzij;
            }
        }
        return u_inter;
    }

    // FIRE energy minimization to inherent structure (grad_inf < tol)
    double minimize_fire(double tol = 1e-11, int max_steps = 50000) {
        std::vector<int> pi, pj;
        build_verlet_inter(0.4, pi, pj);
        std::vector<double> rx0 = x, ry0 = y, rz0 = z;
        std::vector<double> vx(N, 0.0), vy(N, 0.0), vz(N, 0.0);
        std::vector<double> fx(N, 0.0), fy(N, 0.0), fz(N, 0.0);
        double dt = 0.002, dt_max = 0.015, dt_min = 1e-5;
        double alpha = 0.1;
        int n_pos = 0;

        double u = compute_forces_intra(fx, fy, fz, true) + compute_forces_inter(pi, pj, fx, fy, fz, false);
        for (int step = 0; step < max_steps; ++step) {
            double fmax = 0.0;
            for (int i = 0; i < N; ++i) {
                fmax = std::max(fmax, std::max(std::abs(fx[i]), std::max(std::abs(fy[i]), std::abs(fz[i]))));
            }
            if (fmax < tol) break;

            // Velocity Verlet half-step + position update (capped max step to keep FENE safe)
            double max_disp2 = 0.0;
            for (int i = 0; i < N; ++i) {
                vx[i] += 0.5 * dt * fx[i];
                vy[i] += 0.5 * dt * fy[i];
                vz[i] += 0.5 * dt * fz[i];
            }
            double vmax = 0.0;
            for (int i = 0; i < N; ++i) {
                vmax = std::max(vmax, std::sqrt(vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i]));
            }
            double dt_eff = (vmax * dt > 0.02) ? (0.02 / vmax) : dt;
            for (int i = 0; i < N; ++i) {
                x[i] = wrap(x[i] + dt_eff * vx[i]);
                y[i] = wrap(y[i] + dt_eff * vy[i]);
                z[i] = wrap(z[i] + dt_eff * vz[i]);
                ux[i] += dt_eff * vx[i];
                uy[i] += dt_eff * vy[i];
                uz[i] += dt_eff * vz[i];
                double ddx = min_img(x[i] - rx0[i]);
                double ddy = min_img(y[i] - ry0[i]);
                double ddz = min_img(z[i] - rz0[i]);
                max_disp2 = std::max(max_disp2, ddx*ddx + ddy*ddy + ddz*ddz);
            }
            if (max_disp2 > 0.18 * 0.18) {
                build_verlet_inter(0.4, pi, pj);
                rx0 = x; ry0 = y; rz0 = z;
            }
            u = compute_forces_intra(fx, fy, fz, true) + compute_forces_inter(pi, pj, fx, fy, fz, false);
            double P = 0.0, v2 = 0.0, f2 = 0.0;
            for (int i = 0; i < N; ++i) {
                vx[i] += 0.5 * dt_eff * fx[i];
                vy[i] += 0.5 * dt_eff * fy[i];
                vz[i] += 0.5 * dt_eff * fz[i];
                P += vx[i]*fx[i] + vy[i]*fy[i] + vz[i]*fz[i];
                v2 += vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i];
                f2 += fx[i]*fx[i] + fy[i]*fy[i] + fz[i]*fz[i];
            }
            if (P > 0.0) {
                double c = alpha * std::sqrt(v2 / std::max(1e-300, f2));
                for (int i = 0; i < N; ++i) {
                    vx[i] = (1.0 - alpha) * vx[i] + c * fx[i];
                    vy[i] = (1.0 - alpha) * vy[i] + c * fy[i];
                    vz[i] = (1.0 - alpha) * vz[i] + c * fz[i];
                }
                n_pos++;
                if (n_pos > 5) {
                    dt = std::min(dt * 1.1, dt_max);
                    alpha *= 0.99;
                }
            } else {
                std::fill(vx.begin(), vx.end(), 0.0);
                std::fill(vy.begin(), vy.end(), 0.0);
                std::fill(vz.begin(), vz.end(), 0.0);
                dt = std::max(dt * 0.5, dt_min);
                alpha = 0.1;
                n_pos = 0;
            }
        }
        build_cells();
        return u;
    }

    // Build exact 3N x 3N Hessian (column-major for LAPACK)
    void build_hessian(std::vector<double>& H) const {
        int dim = 3 * N;
        H.assign(static_cast<size_t>(dim) * dim, 0.0);
        auto add_pair = [&](int i, int j, double dx, double dy, double dz, double r2, double up_over_r, double upp) {
            double r = std::sqrt(r2);
            double invr2 = 1.0 / r2;
            double coef = (upp - up_over_r) * invr2;
            double d[3] = {dx, dy, dz};
            for (int a = 0; a < 3; ++a) {
                for (int b = 0; b < 3; ++b) {
                    double k = coef * d[a] * d[b] + (a == b ? up_over_r : 0.0);
                    int ri = 3 * i + a, ci = 3 * i + b;
                    int rj = 3 * j + a, cj = 3 * j + b;
                    H[ri + static_cast<size_t>(dim) * ci] += k;
                    H[rj + static_cast<size_t>(dim) * cj] += k;
                    H[ri + static_cast<size_t>(dim) * cj] -= k;
                    H[rj + static_cast<size_t>(dim) * ci] -= k;
                }
            }
        };
        // Intramolecular FENE + extra
        for (int m = 0; m < M; ++m) {
            int b = 3 * m;
            int pairs[3][2] = {{b, b + 1}, {b + 1, b + 2}, {b + 2, b}};
            for (int p = 0; p < 3; ++p) {
                int i = pairs[p][0], j = pairs[p][1];
                int ti = type[i], tj = type[j];
                double dx = min_img(x[i] - x[j]);
                double dy = min_img(y[i] - y[j]);
                double dz = min_img(z[i] - z[j]);
                double r2 = dx * dx + dy * dy + dz * dz;
                double r02 = pp.r02[ti][tj];
                double u = r2 / r02;
                double om = 1.0 - u;
                double up_over_r = 2.0 * A_FENE / (r02 * om);
                double upp = 2.0 * A_FENE * (1.0 + u) / (r02 * om * om);
                if (pp.k_extra > 0.0) {
                    double r = std::sqrt(r2);
                    up_over_r += pp.k_extra * (r - pp.req[ti][tj]) / r;
                    upp += pp.k_extra;
                }
                add_pair(i, j, dx, dy, dz, r2, up_over_r, upp);
            }
        }
        // All WCA pairs
        for (int i = 0; i < N; ++i) {
            int ti = type[i];
            for (int j = i + 1; j < N; ++j) {
                double dx = min_img(x[i] - x[j]);
                double dy = min_img(y[i] - y[j]);
                double dz = min_img(z[i] - z[j]);
                double r2 = dx * dx + dy * dy + dz * dz;
                int tj = type[j];
                if (r2 < pp.rc2[ti][tj]) {
                    double invr2 = 1.0 / r2;
                    double s2 = pp.sig2[ti][tj] * invr2;
                    double s6 = s2 * s2 * s2;
                    double up_over_r = -48.0 * invr2 * s6 * (s6 - 0.5);
                    double upp = 4.0 * invr2 * (156.0 * s6 * s6 - 42.0 * s6);
                    add_pair(i, j, dx, dy, dz, r2, up_over_r, upp);
                }
            }
        }
    }

    struct HessianResult {
        double sum_ln_omega = 0.0;       // sum_{k=1}^{3N-3} ln(omega_k)
        double sum_ln_omega_intra = 0.0; // weighted by w_intra(k)
        double sum_ln_omega_inter = 0.0; // weighted by w_rigid(k)
        double sum_w_intra = 0.0;        // sanity check: must equal 3*M
        int n_neg = 0;
        double min_pos_omega = 0.0;
        double max_omega = 0.0;
    };

    HessianResult analyze_hessian() const {
        int dim = 3 * N;
        std::vector<double> H;
        build_hessian(H);
        std::vector<double> w(dim, 0.0);
        char jobz = 'V', uplo = 'U';
        int lwork = -1, liwork = -1, info = 0;
        double wkopt = 0.0; int iwkopt = 0;
        dsyevd_(&jobz, &uplo, &dim, H.data(), &dim, w.data(), &wkopt, &lwork, &iwkopt, &liwork, &info);
        lwork = static_cast<int>(wkopt); liwork = iwkopt;
        std::vector<double> work(lwork);
        std::vector<int> iwork(liwork);
        dsyevd_(&jobz, &uplo, &dim, H.data(), &dim, w.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
        if (info != 0) { std::cerr << "dsyevd failed info=" << info << "\n"; std::exit(1); }

        // Build 6 orthonormal rigid-body basis vectors in R^9 for each molecule m
        std::vector<double> basis(static_cast<size_t>(M) * 6 * 9, 0.0);
        for (int m = 0; m < M; ++m) {
            int b = 3 * m;
            double r0x = x[b], r0y = y[b], r0z = z[b];
            double pos[3][3];
            pos[0][0] = 0.0; pos[0][1] = 0.0; pos[0][2] = 0.0;
            pos[1][0] = min_img(x[b+1] - r0x); pos[1][1] = min_img(y[b+1] - r0y); pos[1][2] = min_img(z[b+1] - r0z);
            pos[2][0] = min_img(x[b+2] - r0x); pos[2][1] = min_img(y[b+2] - r0y); pos[2][2] = min_img(z[b+2] - r0z);
            double cm[3] = {(pos[1][0]+pos[2][0])/3.0, (pos[1][1]+pos[2][1])/3.0, (pos[1][2]+pos[2][2])/3.0};
            for (int a = 0; a < 3; ++a) for (int d = 0; d < 3; ++d) pos[a][d] -= cm[d];

            double vecs[6][9] = {};
            // 3 translations
            for (int d = 0; d < 3; ++d)
                for (int a = 0; a < 3; ++a) vecs[d][3*a + d] = 1.0 / std::sqrt(3.0);
            // 3 infinitesimal rotations e_d x pos[a]
            for (int a = 0; a < 3; ++a) {
                // e_x x r = (0, -rz, ry)
                vecs[3][3*a+0] = 0.0;          vecs[3][3*a+1] = -pos[a][2]; vecs[3][3*a+2] = pos[a][1];
                // e_y x r = (rz, 0, -rx)
                vecs[4][3*a+0] = pos[a][2];    vecs[4][3*a+1] = 0.0;        vecs[4][3*a+2] = -pos[a][0];
                // e_z x r = (-ry, rx, 0)
                vecs[5][3*a+0] = -pos[a][1];   vecs[5][3*a+1] = pos[a][0];  vecs[5][3*a+2] = 0.0;
            }
            // Gram-Schmidt orthonormalize vecs[3..5] (already orthogonal to translations!)
            for (int v = 3; v < 6; ++v) {
                for (int u = 0; u < v; ++u) {
                    double dot = 0.0;
                    for (int c = 0; c < 9; ++c) dot += vecs[v][c] * vecs[u][c];
                    for (int c = 0; c < 9; ++c) vecs[v][c] -= dot * vecs[u][c];
                }
                double nrm = 0.0;
                for (int c = 0; c < 9; ++c) nrm += vecs[v][c] * vecs[v][c];
                double invn = 1.0 / std::sqrt(nrm);
                for (int c = 0; c < 9; ++c) vecs[v][c] *= invn;
            }
            for (int v = 0; v < 6; ++v)
                for (int c = 0; c < 9; ++c)
                    basis[(m * 6 + v) * 9 + c] = vecs[v][c];
        }

        HessianResult res;
        res.min_pos_omega = 1e30;
        // First 3 eigenvalues are global CM translations (w ~ 0)
        for (int k = 0; k < dim; ++k) {
            if (k < 3) {
                if (w[k] < -1e-4) res.n_neg++;
                continue;
            }
            if (w[k] <= 1e-8) { res.n_neg++; continue; }
            double om = std::sqrt(w[k]);
            double lnom = std::log(om);
            res.sum_ln_omega += lnom;
            res.min_pos_omega = std::min(res.min_pos_omega, om);
            res.max_omega = std::max(res.max_omega, om);

            // Project eigenvector k (column k of H) onto rigid-body subspace
            const double* vk = &H[static_cast<size_t>(dim) * k];
            double wrig = 0.0;
            for (int m = 0; m < M; ++m) {
                const double* vm = &vk[9 * m];
                for (int v = 0; v < 6; ++v) {
                    const double* bv = &basis[(m * 6 + v) * 9];
                    double dot = 0.0;
                    for (int c = 0; c < 9; ++c) dot += vm[c] * bv[c];
                    wrig += dot * dot;
                }
            }
            double wintra = std::max(0.0, std::min(1.0, 1.0 - wrig));
            wrig = 1.0 - wintra;
            res.sum_w_intra += wintra;
            res.sum_ln_omega_intra += wintra * lnom;
            res.sum_ln_omega_inter += wrig * lnom;
        }
        return res;
    }
};

// CSVR thermostat (Bussi-Donadio-Parrinello JCP 2007)
static double csvr_scale(double K_cur, double K_target, int ndof, double dt, double tau_T, RNG& rng) {
    if (K_cur <= 1e-30) return 1.0;
    double c = std::exp(-dt / tau_T);
    double R1 = rng.normal();
    // Sum of (ndof - 1) squared standard normals via Gamma((ndof-1)/2, 2)
    double S = 0.0;
    int m = ndof - 1;
    // Exact Wilson-Hilferty / Marsaglia-Tsang gamma sampling
    double a = 0.5 * m;
    double d = a - 1.0 / 3.0;
    double cc = 1.0 / std::sqrt(9.0 * d);
    while (true) {
        double z = rng.normal();
        double v = 1.0 + cc * z;
        if (v <= 0.0) continue;
        v = v * v * v;
        double u = rng.uniform();
        if (u < 1.0 - 0.0331 * (z * z) * (z * z)) { S = 2.0 * d * v; break; }
        if (std::log(u) < 0.5 * z * z + d * (1.0 - v + std::log(v))) { S = 2.0 * d * v; break; }
    }
    double K_new = K_cur * (c + (1.0 - c) * (K_target / (ndof * K_cur)) * (R1 * R1 + S)
                            + 2.0 * R1 * std::sqrt(c * (1.0 - c) * K_target / (ndof * K_cur)));
    return std::sqrt(std::max(1e-30, K_new / K_cur));
}

// Gauss-Legendre nodes & weights on [-1, 1]
static void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w) {
    x.resize(n); w.resize(n);
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 30; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2; p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z;
            z = z1 - p1 / pp;
            if (std::abs(z - z1) < 1e-15) break;
        }
        x[i] = -z; x[n - 1 - i] = z;
        w[i] = w[n - 1 - i] = 2.0 / ((1.0 - z * z) * pp * pp);
    }
}

// ============ UNIT TESTS ============
static void run_unit_tests(double k_extra) {
    std::cout << "=== RUNNING UNIT TESTS (K_extra=" << k_extra << ") ===\n";
    // Test 1: Single isolated molecule MC vs exact 3D quadrature & virial = -6T
    {
        System sys(1, 1e-4, k_extra); // L ~ 31, zero self-image interaction
        RNG rng(42);
        sys.init_lattice_and_compress(1e-4, rng);
        double T = 5.0, delta = 0.25;
        for (int sw = 0; sw < 20000; ++sw) sys.mc_sweep(T, 0.2, delta, rng);
        double sum_u = 0.0, sum_w = 0.0;
        int nsamp = 200000;
        for (int sw = 0; sw < nsamp; ++sw) {
            sys.mc_sweep(T, 0.2, delta, rng);
            auto ev = sys.compute_energy_virial();
            sum_u += ev.u_intra;
            sum_w += ev.vir;
        }
        std::cout << std::fixed << std::setprecision(6)
                  << "[Test 1: Isolated molecule T=5.0] <U_intra>=" << (sum_u / nsamp)
                  << "  <vir>=" << (sum_w / nsamp) << " (exact -6T = " << (-6.0 * T) << ")\n";
    }
    // Test 2: Analytical forces & Hessian vs finite differences on a dense M=16 system
    {
        System sys(16, 1.2, k_extra);
        RNG rng(101);
        sys.init_lattice_and_compress(1.2, rng);
        for (int sw = 0; sw < 500; ++sw) sys.mc_sweep(2.0, 0.2, 0.15, rng);
        std::vector<int> pi, pj;
        sys.build_verlet_inter(0.4, pi, pj);
        std::vector<double> fx(sys.N), fy(sys.N), fz(sys.N);
        double u0 = sys.compute_forces_intra(fx, fy, fz, true) + sys.compute_forces_inter(pi, pj, fx, fy, fz, false);
        auto ev0 = sys.compute_energy_virial();
        double max_ferr = 0.0;
        double eps = 1e-6;
        for (int i = 0; i < 12; ++i) {
            for (int d = 0; d < 3; ++d) {
                double& coord = (d == 0 ? sys.x[i] : (d == 1 ? sys.y[i] : sys.z[i]));
                double orig = coord;
                coord = sys.wrap(orig + eps); sys.build_cells();
                double up = sys.compute_energy_virial().u_tot;
                coord = sys.wrap(orig - eps); sys.build_cells();
                double um = sys.compute_energy_virial().u_tot;
                coord = orig; sys.build_cells();
                double f_fd = -(up - um) / (2.0 * eps);
                double f_an = (d == 0 ? fx[i] : (d == 1 ? fy[i] : fz[i]));
                max_ferr = std::max(max_ferr, std::abs(f_fd - f_an));
            }
        }
        std::vector<double> H;
        sys.build_hessian(H);
        int dim = 3 * sys.N;
        double max_herr = 0.0;
        for (int i = 0; i < 6; ++i) {
            for (int d = 0; d < 3; ++d) {
                double& coord = (d == 0 ? sys.x[i] : (d == 1 ? sys.y[i] : sys.z[i]));
                double orig = coord;
                std::vector<double> fxp(sys.N), fyp(sys.N), fzp(sys.N), fxm(sys.N), fym(sys.N), fzm(sys.N);
                coord = sys.wrap(orig + eps);
                sys.compute_forces_intra(fxp, fyp, fzp, true); sys.compute_forces_inter(pi, pj, fxp, fyp, fzp, false);
                coord = sys.wrap(orig - eps);
                sys.compute_forces_intra(fxm, fym, fzm, true); sys.compute_forces_inter(pi, pj, fxm, fym, fzm, false);
                coord = orig;
                int col = 3 * i + d;
                for (int j = 0; j < sys.N; ++j) {
                    double hfd[3] = {-(fxp[j]-fxm[j])/(2*eps), -(fyp[j]-fym[j])/(2*eps), -(fzp[j]-fzm[j])/(2*eps)};
                    for (int a = 0; a < 3; ++a) {
                        max_herr = std::max(max_herr, std::abs(hfd[a] - H[(3*j+a) + static_cast<size_t>(dim)*col]));
                    }
                }
            }
        }
        std::cout << std::scientific << std::setprecision(3)
                  << "[Test 2: Forces & Hessian FD] |U_f - U_ev|=" << std::abs(u0 - ev0.u_tot)
                  << "  max_F_err=" << max_ferr << "  max_H_err=" << max_herr << "\n";

        // Test 3: FIRE minimization + Hessian eigenvalue + intra/inter projection sum + Low-T harmonic FL check!
        double u_is = sys.minimize_fire(1e-11, 30000);
        auto hr = sys.analyze_hessian();
        std::cout << std::fixed << std::setprecision(6)
                  << "[Test 3: IS & Hessian] u_IS/M=" << (u_is / sys.M)
                  << "  n_neg=" << hr.n_neg << "  sum_w_intra=" << hr.sum_w_intra
                  << " (exact 3M=" << (3 * sys.M) << ")  min_om=" << hr.min_pos_omega
                  << "  max_om=" << hr.max_omega << "\n";

        // Low-T harmonic FL check on this exact IS at T_low = 0.005!
        double T_low = 0.005;
        double beta = 1.0 / T_low;
        double V = sys.L * sys.L * sys.L;
        // Exact analytical harmonic basin entropy per molecule (h=1, kB=1):
        double s_harm = ((3*sys.N - 1.5) + std::log(V) + 1.5*std::log(2.0*PI*sys.N*T_low)
                         + (3*sys.N - 3)*std::log(2.0*PI*T_low) - hr.sum_ln_omega) / sys.M;
        // Now compute Frenkel-Ladd on this IS at T_low = 0.005 using 24 GL nodes in ln(kappa)
        double kmin = 0.1, kmax = 2.0e6;
        int nq = 24;
        std::vector<double> gx, gw;
        gauss_legendre(nq, gx, gw);
        double lnk0 = std::log(kmin), lnk1 = std::log(kmax);
        double integral = 0.0;
        double delta0 = 0.0;
        #pragma omp parallel for reduction(+:integral) schedule(dynamic)
        for (int iq = 0; iq < nq; ++iq) {
            double lnk = 0.5 * (lnk1 - lnk0) * gx[iq] + 0.5 * (lnk1 + lnk0);
            double wq = 0.5 * (lnk1 - lnk0) * gw[iq];
            double kap = std::exp(lnk);
            System s2 = sys;
            RNG r2(1000 + iq);
            std::vector<double> dxr(s2.N, 0.0), dyr(s2.N, 0.0), dzr(s2.N, 0.0);
            double Sx = 0.0, Sy = 0.0, Sz = 0.0;
            double del_a = std::min(0.05, 2.5 * std::sqrt(T_low / (kap + 1200.0)));
            double del_m = std::min(0.05, 2.5 * std::sqrt(T_low / (kap + 50.0)));
            double del_r = std::min(0.20, 3.0 * std::sqrt(T_low / (kap + 50.0)));
            for (int sw = 0; sw < 2000; ++sw) {
                auto st = s2.mc_sweep_tethered(T_low, kap, del_a, del_m, del_r, dxr, dyr, dzr, Sx, Sy, Sz, r2);
                if (sw % 100 == 99) {
                    double aa = static_cast<double>(st.a_acc) / std::max(1L, st.a_att);
                    double am = static_cast<double>(st.m_acc) / std::max(1L, st.m_att);
                    double ar = static_cast<double>(st.r_acc) / std::max(1L, st.r_att);
                    if (aa < 0.35) del_a *= 0.85; else if (aa > 0.55) del_a *= 1.15;
                    if (am < 0.35) del_m *= 0.85; else if (am > 0.55) del_m *= 1.15;
                    if (ar < 0.35) del_r *= 0.85; else if (ar > 0.55) del_r *= 1.15;
                }
            }
            double sum_T = 0.0;
            int ns = 5000;
            for (int sw = 0; sw < ns; ++sw) {
                s2.mc_sweep_tethered(T_low, kap, del_a, del_m, del_r, dxr, dyr, dzr, Sx, Sy, Sz, r2);
                double Q = 0.0;
                for (int i = 0; i < s2.N; ++i) Q += dxr[i]*dxr[i] + dyr[i]*dyr[i] + dzr[i]*dzr[i];
                double Tcm = Q - (Sx*Sx + Sy*Sy + Sz*Sz) / s2.N;
                sum_T += Tcm / s2.N;
            }
            double d_avg = sum_T / ns;
            integral += wq * kap * d_avg;
            if (iq == 0) delta0 = d_avg;
        }
        // Add small-kappa tail integral [0, kmin]: ~ kmin * Delta(kmin)
        double int_tot = integral + kmin * delta0;
        // Exact one-step perturbation at kmax using CM-subtracted Gaussian draws (on IS, grad U = 0!)
        double sum_exp = 0.0;
        int n_pert = 2000;
        RNG rpert(777);
        double sig_g = std::sqrt(T_low / kmax);
        for (int ip = 0; ip < n_pert; ++ip) {
            System sp = sys;
            double sx = 0, sy = 0, sz = 0;
            std::vector<double> gx_(sp.N), gy_(sp.N), gz_(sp.N);
            for (int i = 0; i < sp.N; ++i) {
                gx_[i] = sig_g * rpert.normal(); sx += gx_[i];
                gy_[i] = sig_g * rpert.normal(); sy += gy_[i];
                gz_[i] = sig_g * rpert.normal(); sz += gz_[i];
            }
            sx /= sp.N; sy /= sp.N; sz /= sp.N;
            for (int i = 0; i < sp.N; ++i) {
                sp.x[i] = sp.wrap(sp.x[i] + gx_[i] - sx);
                sp.y[i] = sp.wrap(sp.y[i] + gy_[i] - sy);
                sp.z[i] = sp.wrap(sp.z[i] + gz_[i] - sz);
            }
            sp.build_cells();
            double du = sp.compute_energy_virial().u_tot - u_is;
            sum_exp += std::exp(-beta * du);
        }
        double ln_pert = std::log(sum_exp / n_pert);
        double beta_F_ein = beta * u_is - std::log(V) - 1.5 * std::log(2.0 * PI * sys.N * T_low)
                          - (3*sys.N - 3) * std::log(2.0 * PI * T_low) + 0.5 * (3*sys.N - 3) * std::log(kmax);
        double beta_F_fl = beta_F_ein - ln_pert - 0.5 * beta * sys.N * int_tot;
        // Exact harmonic energy at T_low: E = U_IS + (3N - 1.5) * T_low
        double beta_E = beta * u_is + (3*sys.N - 1.5);
        double s_fl = (beta_E - beta_F_fl) / sys.M;
        std::cout << std::fixed << std::setprecision(6)
                  << "[Test 3b: Low-T Harmonic FL T=0.005] s_harm=" << s_harm
                  << "  s_FL=" << s_fl << "  diff=" << (s_fl - s_harm)
                  << "  (ln_pert/M=" << (ln_pert / sys.M) << ")\n";
    }
    // Test 4: NVE Energy conservation (VV dt=0.001 vs rRESPA dt_out=0.004, n_in=4) & MC vs MD thermodynamics
    {
        System sys(64, 1.2, k_extra);
        RNG rng(2026);
        sys.init_lattice_and_compress(1.2, rng);
        double T = 1.6, del = 0.14;
        for (int sw = 0; sw < 5000; ++sw) {
            auto st = sys.mc_sweep(T, 0.2, del, rng);
            if (sw % 200 == 199) {
                double acc = static_cast<double>(st.t_acc) / std::max(1L, st.t_att);
                if (acc < 0.35) del *= 0.9; else if (acc > 0.55) del *= 1.1;
            }
        }
        double u_fmc = 0.0, p_fmc = 0.0;
        double V = sys.L * sys.L * sys.L;
        for (int sw = 0; sw < 4000; ++sw) {
            sys.mc_sweep(T, 0.2, del, rng);
            if (sw % 10 == 0) {
                auto ev = sys.compute_energy_virial();
                u_fmc += ev.u_tot / sys.M;
                p_fmc += (sys.N * T + ev.vir / 3.0) / V;
            }
        }
        u_fmc /= 400.0; p_fmc /= 400.0;

        // Pure local MC (no flips) check
        System sys_lmc = sys;
        double u_lmc = 0.0, p_lmc = 0.0;
        for (int sw = 0; sw < 4000; ++sw) {
            sys_lmc.mc_sweep(T, 0.0, del, rng);
            if (sw % 10 == 0) {
                auto ev = sys_lmc.compute_energy_virial();
                u_lmc += ev.u_tot / sys_lmc.M;
                p_lmc += (sys_lmc.N * T + ev.vir / 3.0) / V;
            }
        }
        u_lmc /= 400.0; p_lmc /= 400.0;

        // NVE check for VV (dt=0.001, n_in=1) and rRESPA (dt_out=0.004, n_in=4)
        for (int mode = 0; mode < 2; ++mode) {
            System smd = sys;
            double dt_out = (mode == 0 ? 0.001 : 0.004);
            int n_in = (mode == 0 ? 1 : 4);
            double dt_in = dt_out / n_in;
            RNG rmd(999);
            std::vector<double> vx(smd.N), vy(smd.N), vz(smd.N);
            double vmx = 0, vmy = 0, vmz = 0;
            for (int i = 0; i < smd.N; ++i) {
                vx[i] = std::sqrt(T) * rmd.normal(); vmx += vx[i];
                vy[i] = std::sqrt(T) * rmd.normal(); vmy += vy[i];
                vz[i] = std::sqrt(T) * rmd.normal(); vmz += vz[i];
            }
            vmx /= smd.N; vmy /= smd.N; vmz /= smd.N;
            double K0 = 0.0;
            for (int i = 0; i < smd.N; ++i) {
                vx[i] -= vmx; vy[i] -= vmy; vz[i] -= vmz;
                K0 += 0.5 * (vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i]);
            }
            std::vector<int> pi, pj;
            smd.build_verlet_inter(0.35, pi, pj);
            std::vector<double> rx0 = smd.x, ry0 = smd.y, rz0 = smd.z;
            std::vector<double> fxi(smd.N), fyi(smd.N), fzi(smd.N);
            std::vector<double> fxo(smd.N), fyo(smd.N), fzo(smd.N);
            double ui = smd.compute_forces_intra(fxi, fyi, fzi, true);
            double uo = smd.compute_forces_inter(pi, pj, fxo, fyo, fzo, true);
            double E0 = (K0 + ui + uo) / smd.M;
            double max_dE = 0.0, sum_E = 0.0, sum_E2 = 0.0;
            int nsteps = static_cast<int>(10.0 / dt_out);
            for (int st = 0; st < nsteps; ++st) {
                for (int i = 0; i < smd.N; ++i) {
                    vx[i] += 0.5 * dt_out * fxo[i];
                    vy[i] += 0.5 * dt_out * fyo[i];
                    vz[i] += 0.5 * dt_out * fzo[i];
                }
                for (int in = 0; in < n_in; ++in) {
                    for (int i = 0; i < smd.N; ++i) {
                        vx[i] += 0.5 * dt_in * fxi[i];
                        vy[i] += 0.5 * dt_in * fyi[i];
                        vz[i] += 0.5 * dt_in * fzi[i];
                        smd.x[i] = smd.wrap(smd.x[i] + dt_in * vx[i]);
                        smd.y[i] = smd.wrap(smd.y[i] + dt_in * vy[i]);
                        smd.z[i] = smd.wrap(smd.z[i] + dt_in * vz[i]);
                    }
                    ui = smd.compute_forces_intra(fxi, fyi, fzi, true);
                    for (int i = 0; i < smd.N; ++i) {
                        vx[i] += 0.5 * dt_in * fxi[i];
                        vy[i] += 0.5 * dt_in * fyi[i];
                        vz[i] += 0.5 * dt_in * fzi[i];
                    }
                }
                double md2 = 0.0;
                for (int i = 0; i < smd.N; ++i) {
                    double dx = smd.min_img(smd.x[i] - rx0[i]);
                    double dy = smd.min_img(smd.y[i] - ry0[i]);
                    double dz = smd.min_img(smd.z[i] - rz0[i]);
                    md2 = std::max(md2, dx*dx + dy*dy + dz*dz);
                }
                if (md2 > 0.17 * 0.17) {
                    smd.build_verlet_inter(0.35, pi, pj);
                    rx0 = smd.x; ry0 = smd.y; rz0 = smd.z;
                }
                uo = smd.compute_forces_inter(pi, pj, fxo, fyo, fzo, true);
                double K = 0.0;
                for (int i = 0; i < smd.N; ++i) {
                    vx[i] += 0.5 * dt_out * fxo[i];
                    vy[i] += 0.5 * dt_out * fyo[i];
                    vz[i] += 0.5 * dt_out * fzo[i];
                    K += 0.5 * (vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i]);
                }
                double E = (K + ui + uo) / smd.M;
                max_dE = std::max(max_dE, std::abs(E - E0));
                sum_E += E; sum_E2 += E * E;
            }
            double stdE = std::sqrt(std::max(0.0, sum_E2/nsteps - (sum_E/nsteps)*(sum_E/nsteps)));
            std::cout << "[Test 4: NVE " << (mode == 0 ? "VV dt=0.001" : "rRESPA dt=0.004/4")
                      << "] max|dE|/M=" << std::scientific << std::setprecision(3) << max_dE
                      << "  std(E)/M=" << stdE << "\n";
        }
        std::cout << std::fixed << std::setprecision(4)
                  << "[Test 4b: Flip-MC vs Local-MC T=1.6, rho=1.2] u_fmc=" << u_fmc
                  << " u_lmc=" << u_lmc << " | P_fmc=" << p_fmc << " P_lmc=" << p_lmc << "\n";
    }
}

// ============ MODE: EOS (High-T isothermal density sweep for exact S_tot reference) ============
static void run_eos(int M, double T_ref, double rho_max, int n_rho, int eq_sw, int prod_sw,
                    double k_extra, const std::string& out_file) {
    // Include dense low-rho points + uniform grid up to rho_max
    std::vector<double> rhos = {0.005, 0.01, 0.02, 0.04, 0.06, 0.08, 0.10};
    for (int i = 1; i <= n_rho; ++i) {
        double r = 0.10 + (rho_max - 0.10) * static_cast<double>(i) / n_rho;
        rhos.push_back(r);
    }
    int nr = static_cast<int>(rhos.size());
    std::vector<double> out_u(nr), out_uintra(nr), out_uinter(nr), out_P(nr), out_Pse(nr), out_Z(nr);

    #pragma omp parallel for schedule(dynamic)
    for (int ir = 0; ir < nr; ++ir) {
        double rho = rhos[ir];
        RNG rng(100001ULL + 7919ULL * ir);
        System sys(M, rho, k_extra);
        sys.init_lattice_and_compress(rho, rng);
        double del = std::min(0.45, 0.18 / std::cbrt(std::max(0.05, rho)));
        auto mol_cm_sweep = [&](double del_cm) {
            double beta = 1.0 / T_ref;
            for (int step = 0; step < M; ++step) {
                int m = rng.randint(M);
                int b = 3 * m;
                double mx = (rng.uniform() - 0.5) * del_cm;
                double my = (rng.uniform() - 0.5) * del_cm;
                double mz = (rng.uniform() - 0.5) * del_cm;
                double ox[3] = {sys.x[b], sys.x[b+1], sys.x[b+2]};
                double oy[3] = {sys.y[b], sys.y[b+1], sys.y[b+2]};
                double oz[3] = {sys.z[b], sys.z[b+1], sys.z[b+2]};
                double nx[3] = {sys.wrap(ox[0]+mx), sys.wrap(ox[1]+mx), sys.wrap(ox[2]+mx)};
                double ny[3] = {sys.wrap(oy[0]+my), sys.wrap(oy[1]+my), sys.wrap(oy[2]+my)};
                double nz[3] = {sys.wrap(oz[0]+mz), sys.wrap(oz[1]+mz), sys.wrap(oz[2]+mz)};
                double dE = sys.mol_inter_energy(m, nx, ny, nz) - sys.mol_inter_energy(m, ox, oy, oz);
                if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
                    for (int a = 0; a < 3; ++a) {
                        int id = b + a;
                        sys.x[id] = nx[a]; sys.y[id] = ny[a]; sys.z[id] = nz[a];
                        sys.move_atom_cell(id, sys.get_cell(nx[a], ny[a], nz[a]));
                    }
                }
            }
        };
        double del_cm = std::min(0.5 * sys.L, 0.6 / std::cbrt(std::max(0.005, rho)));
        for (int sw = 0; sw < eq_sw; ++sw) {
            auto st = sys.mc_sweep(T_ref, 0.2, del, rng);
            if (rho < 0.6 || sw % 4 == 0) mol_cm_sweep(del_cm);
            if (sw % 200 == 199) {
                double acc = static_cast<double>(st.t_acc) / std::max(1L, st.t_att);
                if (acc < 0.35) del *= 0.88; else if (acc > 0.55) del *= 1.12;
                del = std::min(del, 0.5 * sys.L);
            }
        }
        double V = sys.L * sys.L * sys.L;
        int nblocks = 20;
        int bsw = std::max(1, prod_sw / nblocks);
        std::vector<double> bp(nblocks, 0.0);
        double su = 0, sui = 0, suo = 0, sp = 0;
        int ns = 0;
        for (int b = 0; b < nblocks; ++b) {
            double bsum = 0; int bcnt = 0;
            for (int sw = 0; sw < bsw; ++sw) {
                sys.mc_sweep(T_ref, 0.2, del, rng);
                if (rho < 0.6 || sw % 4 == 0) mol_cm_sweep(del_cm);
                if (sw % 5 == 0) {
                    auto ev = sys.compute_energy_virial();
                    double P = (sys.M * T_ref + ev.vir_mol / 3.0) / V;
                    su += ev.u_tot / M; sui += ev.u_intra / M; suo += ev.u_inter / M;
                    sp += P; bsum += P; bcnt++; ns++;
                }
            }
            bp[b] = bsum / std::max(1, bcnt);
        }
        double pmean = sp / ns;
        double var = 0.0;
        for (double v : bp) var += (v - pmean) * (v - pmean);
        double pse = std::sqrt(var / (nblocks * (nblocks - 1)));
        double rho_mol = rho / 3.0;
        out_u[ir] = su / ns;
        out_uintra[ir] = sui / ns;
        out_uinter[ir] = suo / ns;
        out_P[ir] = pmean;
        out_Pse[ir] = pse;
        out_Z[ir] = pmean / (rho_mol * T_ref) - 1.0;
    }

    std::ofstream f(out_file);
    f << "# M=" << M << " T_ref=" << T_ref << " K_extra=" << k_extra << "\n";
    f << "# rho rho_mol P P_se Z_minus_1 u_tot u_intra u_inter\n";
    f << std::setprecision(10);
    for (int ir = 0; ir < nr; ++ir) {
        f << rhos[ir] << " " << (rhos[ir]/3.0) << " " << out_P[ir] << " " << out_Pse[ir]
          << " " << out_Z[ir] << " " << out_u[ir] << " " << out_uintra[ir] << " " << out_uinter[ir] << "\n";
    }
    std::cout << "EOS done -> " << out_file << " (" << nr << " densities, P_max=" << out_P.back() << ")\n";
}

// ============ MODE: EQ_PATH (Flip-MC equilibration along any (T, rho) schedule) ============
// schedule_file rows: tag T rho eq_sw prod_sw n_save n_rep
static void run_eq_path(int M, double k_extra, const std::string& sched_file,
                        const std::string& out_dir, const std::string& summary_file) {
    struct Row { std::string tag; double T, rho; long eq_sw, prod_sw; int n_save, n_rep; };
    std::vector<Row> rows;
    {
        std::ifstream sf(sched_file);
        std::string line;
        while (std::getline(sf, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line);
            Row r;
            if (iss >> r.tag >> r.T >> r.rho >> r.eq_sw >> r.prod_sw >> r.n_save >> r.n_rep) rows.push_back(r);
        }
    }
    // Flatten tasks: (row_idx, rep_idx) so OpenMP distributes all replicas across 4 threads cleanly!
    struct Task { int ridx, rep; };
    std::vector<Task> tasks;
    for (int i = 0; i < static_cast<int>(rows.size()); ++i)
        for (int r = 0; r < rows[i].n_rep; ++r)
            tasks.push_back({i, r});

    struct RepOut {
        double u_tot = 0, u_intra = 0, u_inter = 0, u2 = 0, P = 0;
        double acc_t = 0, acc_f = 0, c2_end = 0, tau2_mc = -1.0;
    };
    std::vector<RepOut> rep_outs(tasks.size());

    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t it = 0; it < tasks.size(); ++it) {
        int ridx = tasks[it].ridx;
        int rep = tasks[it].rep;
        const Row& row = rows[ridx];
        RNG rng(5000001ULL + 100003ULL * ridx + 9973ULL * rep + 31ULL * M);
        System sys(M, row.rho, k_extra);
        sys.init_lattice_and_compress(row.rho, rng);

        // Gradual annealing from T=3.0 down to row.T for deep supercooling
        double del = 0.14;
        if (row.T < 2.0) {
            std::vector<double> anneal_T = {3.0, 2.0, 1.5, 1.2, 1.0, 0.9, 0.85};
            for (double Ta : anneal_T) {
                if (Ta <= row.T) break;
                long asw = std::min(row.eq_sw / 5, 25000L);
                for (long sw = 0; sw < asw; ++sw) {
                    auto st = sys.mc_sweep(Ta, 0.2, del, rng);
                    if (sw % 200 == 199) {
                        double acc = static_cast<double>(st.t_acc) / std::max(1L, st.t_att);
                        if (acc < 0.35) del *= 0.9; else if (acc > 0.55) del *= 1.1;
                    }
                }
            }
        }
        // Main equilibration at target T
        for (long sw = 0; sw < row.eq_sw; ++sw) {
            auto st = sys.mc_sweep(row.T, 0.2, del, rng);
            if (sw < row.eq_sw / 2 && sw % 500 == 499) {
                double acc = static_cast<double>(st.t_acc) / std::max(1L, st.t_att);
                if (acc < 0.35) del *= 0.92; else if (acc > 0.55) del *= 1.08;
            }
        }

        // Production run: measure thermodynamics, flip-MC C2(t) decay, and save spaced configs
        sys.ux = sys.x; sys.uy = sys.y; sys.uz = sys.z;
        // Unwrap molecules consistently for orientation tracking
        for (int m = 0; m < M; ++m) {
            int b = 3 * m;
            for (int a = 1; a < 3; ++a) {
                sys.ux[b+a] = sys.ux[b] + sys.min_img(sys.x[b+a] - sys.x[b]);
                sys.uy[b+a] = sys.uy[b] + sys.min_img(sys.y[b+a] - sys.y[b]);
                sys.uz[b+a] = sys.uz[b] + sys.min_img(sys.z[b+a] - sys.z[b]);
            }
        }
        std::vector<double> cmx0, cmy0, cmz0, ox0, oy0, oz0;
        sys.compute_orientations_and_cms(cmx0, cmy0, cmz0, ox0, oy0, oz0);

        double V = sys.L * sys.L * sys.L;
        long samp_every = std::max(10L, row.prod_sw / 1000);
        long save_every = (row.n_save > 0) ? std::max(1L, row.prod_sw / row.n_save) : (row.prod_sw + 1);
        int saved = 0;
        double su = 0, sui = 0, suo = 0, su2 = 0, sp = 0;
        long ns = 0, t_att = 0, t_acc = 0, f_att = 0, f_acc = 0;
        double tau2_mc = -1.0, last_c2 = 1.0;

        for (long sw = 1; sw <= row.prod_sw; ++sw) {
            auto st = sys.mc_sweep(row.T, 0.2, del, rng);
            t_att += st.t_att; t_acc += st.t_acc; f_att += st.f_att; f_acc += st.f_acc;
            if (sw % samp_every == 0) {
                auto ev = sys.compute_energy_virial();
                double um = ev.u_tot / M;
                su += um; sui += ev.u_intra / M; suo += ev.u_inter / M;
                su2 += um * um;
                sp += (sys.N * row.T + ev.vir / 3.0) / V;
                ns++;
                // Check flip-MC rotational decorrelation C2(sw)
                std::vector<double> cmx, cmy, cmz, ox, oy, oz;
                sys.compute_orientations_and_cms(cmx, cmy, cmz, ox, oy, oz);
                double c2 = 0.0;
                for (int m = 0; m < M; ++m) {
                    double dot = ox[m]*ox0[m] + oy[m]*oy0[m] + oz[m]*oz0[m];
                    c2 += 0.5 * (3.0 * dot * dot - 1.0);
                }
                c2 /= M;
                last_c2 = c2;
                if (tau2_mc < 0.0 && c2 < std::exp(-1.0)) tau2_mc = static_cast<double>(sw);
            }
            if (saved < row.n_save && sw % save_every == 0) {
                std::ostringstream fn;
                fn << out_dir << "/cfg_" << row.tag << "_r" << rep << "_s" << saved << ".dat";
                sys.save_config(fn.str());
                saved++;
            }
        }
        RepOut ro;
        ro.u_tot = su / ns; ro.u_intra = sui / ns; ro.u_inter = suo / ns;
        ro.u2 = su2 / ns; ro.P = sp / ns;
        ro.acc_t = static_cast<double>(t_acc) / std::max(1L, t_att);
        ro.acc_f = static_cast<double>(f_acc) / std::max(1L, f_att);
        ro.c2_end = last_c2; ro.tau2_mc = tau2_mc;
        rep_outs[it] = ro;
    }

    // Aggregate over replicas per schedule row and write summary + config lists
    std::ofstream sf(summary_file);
    sf << "# M=" << M << " K_extra=" << k_extra << "\n";
    sf << "# tag T rho u_tot u_se u_intra u_inter cV_pot P P_se acc_t acc_f tau2_mc c2_end n_cfgs\n";
    sf << std::setprecision(10);
    size_t offset = 0;
    for (int i = 0; i < static_cast<int>(rows.size()); ++i) {
        const Row& row = rows[i];
        int nr = row.n_rep;
        double mu = 0, mui = 0, muo = 0, mp = 0, mcv = 0, mat = 0, maf = 0, mtau = 0, mc2 = 0;
        int ntau = 0;
        for (int r = 0; r < nr; ++r) {
            const auto& ro = rep_outs[offset + r];
            mu += ro.u_tot; mui += ro.u_intra; muo += ro.u_inter; mp += ro.P;
            mcv += M * (ro.u2 - ro.u_tot * ro.u_tot) / (row.T * row.T);
            mat += ro.acc_t; maf += ro.acc_f; mc2 += ro.c2_end;
            if (ro.tau2_mc > 0) { mtau += ro.tau2_mc; ntau++; }
        }
        mu /= nr; mui /= nr; muo /= nr; mp /= nr; mcv /= nr; mat /= nr; maf /= nr; mc2 /= nr;
        mtau = (ntau > 0 ? mtau / ntau : -1.0);
        double vu = 0, vp = 0;
        for (int r = 0; r < nr; ++r) {
            const auto& ro = rep_outs[offset + r];
            vu += (ro.u_tot - mu) * (ro.u_tot - mu);
            vp += (ro.P - mp) * (ro.P - mp);
        }
        double use = (nr > 1 ? std::sqrt(vu / (nr * (nr - 1))) : 0.0);
        double pse = (nr > 1 ? std::sqrt(vp / (nr * (nr - 1))) : 0.0);
        sf << row.tag << " " << row.T << " " << row.rho << " "
           << mu << " " << use << " " << mui << " " << muo << " " << mcv << " "
           << mp << " " << pse << " " << mat << " " << maf << " " << mtau << " " << mc2
           << " " << (nr * row.n_save) << "\n";
        // Write config list file for this tag
        if (row.n_save > 0) {
            std::ofstream lf(out_dir + "/list_" + row.tag + ".txt");
            for (int r = 0; r < nr; ++r)
                for (int s = 0; s < row.n_save; ++s)
                    lf << out_dir << "/cfg_" << row.tag << "_r" << r << "_s" << s << ".dat\n";
        }
        offset += nr;
    }
    std::cout << "EQ_PATH done -> " << summary_file << " (" << rows.size() << " state points)\n";
}

// ============ MODE: HYB_EQ (Fast Hybrid rRESPA-MD + Flip-MC Equilibration + Pure Flip-MC Polish) ============
// schedule_file rows: tag T rho eq_time prod_time polish_sw n_save n_rep
static void run_hyb_eq(int M, double k_extra, const std::string& sched_file,
                       const std::string& out_dir, const std::string& summary_file) {
    struct Row { std::string tag; double T, rho, eq_t, prod_t; int polish_sw, n_save, n_rep; };
    std::vector<Row> rows;
    {
        std::ifstream sf(sched_file);
        std::string line;
        while (std::getline(sf, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line);
            Row r;
            if (iss >> r.tag >> r.T >> r.rho >> r.eq_t >> r.prod_t >> r.polish_sw >> r.n_save >> r.n_rep) rows.push_back(r);
        }
    }
    struct Task { int ridx, rep; };
    std::vector<Task> tasks;
    for (int i = 0; i < static_cast<int>(rows.size()); ++i)
        for (int r = 0; r < rows[i].n_rep; ++r)
            tasks.push_back({i, r});

    struct RepOut {
        double u_tot = 0, u_intra = 0, u_inter = 0, u2 = 0, P = 0, P_atom = 0;
        double acc_f = 0, c2_end = 0, tau2_hyb = -1.0;
    };
    std::vector<RepOut> rep_outs(tasks.size());

    const double dt_out = 0.003;
    const int n_in = 3;
    const double dt_in = dt_out / n_in;
    const int steps_per_cyc = 40; // dt_cyc = 0.12
    const double dt_cyc = steps_per_cyc * dt_out;

    auto run_hybrid_cycles = [&](System& sys, double T, long n_cyc, RNG& rng,
                                 std::vector<double>& vx, std::vector<double>& vy, std::vector<double>& vz,
                                 long& f_att_tot, long& f_acc_tot,
                                 bool track_c2, const std::vector<double>& ox0, const std::vector<double>& oy0, const std::vector<double>& oz0,
                                 double& tau2_out, double& last_c2_out) {
        int N = sys.N, Mm = sys.M;
        int ndof = 3 * N - 3;
        double K_target = 0.5 * ndof * T;
        double beta = 1.0 / T;
        std::vector<int> pi, pj;
        sys.build_verlet_inter(0.35, pi, pj);
        std::vector<double> rx0 = sys.x, ry0 = sys.y, rz0 = sys.z;
        std::vector<double> fxi(N), fyi(N), fzi(N), fxo(N), fyo(N), fzo(N);
        sys.compute_forces_intra(fxi, fyi, fzi, true);
        sys.compute_forces_inter(pi, pj, fxo, fyo, fzo, true);

        for (long cyc = 1; cyc <= n_cyc; ++cyc) {
            // 1. Short rRESPA-MD burst (20 outer steps)
            for (int st = 1; st <= steps_per_cyc; ++st) {
                for (int i = 0; i < N; ++i) {
                    vx[i] += 0.5 * dt_out * fxo[i];
                    vy[i] += 0.5 * dt_out * fyo[i];
                    vz[i] += 0.5 * dt_out * fzo[i];
                }
                for (int in = 0; in < n_in; ++in) {
                    for (int i = 0; i < N; ++i) {
                        vx[i] += 0.5 * dt_in * fxi[i];
                        vy[i] += 0.5 * dt_in * fyi[i];
                        vz[i] += 0.5 * dt_in * fzi[i];
                        double dx = dt_in * vx[i], dy = dt_in * vy[i], dz = dt_in * vz[i];
                        sys.ux[i] += dx; sys.uy[i] += dy; sys.uz[i] += dz;
                        sys.x[i] = sys.wrap(sys.x[i] + dx);
                        sys.y[i] = sys.wrap(sys.y[i] + dy);
                        sys.z[i] = sys.wrap(sys.z[i] + dz);
                    }
                    sys.compute_forces_intra(fxi, fyi, fzi, true);
                    for (int i = 0; i < N; ++i) {
                        vx[i] += 0.5 * dt_in * fxi[i];
                        vy[i] += 0.5 * dt_in * fyi[i];
                        vz[i] += 0.5 * dt_in * fzi[i];
                    }
                }
                double md2 = 0.0;
                for (int i = 0; i < N; ++i) {
                    double dx = sys.min_img(sys.x[i] - rx0[i]);
                    double dy = sys.min_img(sys.y[i] - ry0[i]);
                    double dz = sys.min_img(sys.z[i] - rz0[i]);
                    md2 = std::max(md2, dx*dx + dy*dy + dz*dz);
                }
                if (md2 > 0.17 * 0.17) {
                    sys.build_verlet_inter(0.35, pi, pj);
                    rx0 = sys.x; ry0 = sys.y; rz0 = sys.z;
                }
                sys.compute_forces_inter(pi, pj, fxo, fyo, fzo, true);
                for (int i = 0; i < N; ++i) {
                    vx[i] += 0.5 * dt_out * fxo[i];
                    vy[i] += 0.5 * dt_out * fyo[i];
                    vz[i] += 0.5 * dt_out * fzo[i];
                }
                if (st % 5 == 0) {
                    double vxm = 0, vym = 0, vzm = 0;
                    for (int i = 0; i < N; ++i) { vxm += vx[i]; vym += vy[i]; vzm += vz[i]; }
                    vxm /= N; vym /= N; vzm /= N;
                    double K = 0.0;
                    for (int i = 0; i < N; ++i) {
                        vx[i] -= vxm; vy[i] -= vym; vz[i] -= vzm;
                        K += 0.5 * (vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i]);
                    }
                    double sc = csvr_scale(K, K_target, ndof, 5.0 * dt_out, 0.25, rng);
                    for (int i = 0; i < N; ++i) { vx[i] *= sc; vy[i] *= sc; vz[i] *= sc; }
                }
            }
            // 2. Intramolecular Metropolis Flip-MC block (2*M attempts; exact detailed balance since m_A=m_B=m_C=1!)
            sys.build_cells();
            int nflips = 2 * Mm;
            bool any_acc = false;
            for (int fl = 0; fl < nflips; ++fl) {
                f_att_tot++;
                int m = rng.randint(Mm);
                int pid = rng.randint(3);
                int b = 3 * m;
                int i = b + pid, j = b + ((pid + 1) % 3);
                int ti = sys.type[i], tj = sys.type[j];
                bool ok1, ok2;
                double e_old = sys.atom_energy(i, sys.x[i], sys.y[i], sys.z[i], ti, ok1)
                             + sys.atom_energy(j, sys.x[j], sys.y[j], sys.z[j], tj, ok2);
                sys.type[i] = tj; sys.type[j] = ti;
                double e_new = sys.atom_energy(i, sys.x[i], sys.y[i], sys.z[i], tj, ok1);
                if (ok1) e_new += sys.atom_energy(j, sys.x[j], sys.y[j], sys.z[j], ti, ok2);
                else ok2 = false;
                if (ok1 && ok2) {
                    double dE = e_new - e_old;
                    if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
                        f_acc_tot++;
                        any_acc = true;
                    } else {
                        sys.type[i] = ti; sys.type[j] = tj;
                    }
                } else {
                    sys.type[i] = ti; sys.type[j] = tj;
                }
            }
            if (any_acc) {
                sys.compute_forces_intra(fxi, fyi, fzi, true);
                sys.compute_forces_inter(pi, pj, fxo, fyo, fzo, true);
            }
            if (track_c2 && (cyc % std::max(1L, n_cyc / 200) == 0 || cyc == n_cyc)) {
                std::vector<double> cmx, cmy, cmz, ox, oy, oz;
                sys.compute_orientations_and_cms(cmx, cmy, cmz, ox, oy, oz);
                double c2 = 0.0;
                for (int m = 0; m < Mm; ++m) {
                    double dot = ox[m]*ox0[m] + oy[m]*oy0[m] + oz[m]*oz0[m];
                    c2 += 0.5 * (3.0 * dot * dot - 1.0);
                }
                c2 /= Mm;
                last_c2_out = c2;
                if (tau2_out < 0.0 && c2 < std::exp(-1.0)) tau2_out = cyc * dt_cyc;
            }
        }
    };

    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t it = 0; it < tasks.size(); ++it) {
        int ridx = tasks[it].ridx;
        int rep = tasks[it].rep;
        const Row& row = rows[ridx];
        RNG rng(7700001ULL + 100003ULL * ridx + 9973ULL * rep + 31ULL * M);
        System sys(M, row.rho, k_extra);
        sys.init_lattice_and_compress(row.rho, rng);

        // Initialize Maxwell velocities
        std::vector<double> vx(sys.N), vy(sys.N), vz(sys.N);
        auto init_vel = [&](double Tinit) {
            double mx = 0, my = 0, mz = 0;
            for (int i = 0; i < sys.N; ++i) {
                vx[i] = std::sqrt(Tinit) * rng.normal(); mx += vx[i];
                vy[i] = std::sqrt(Tinit) * rng.normal(); my += vy[i];
                vz[i] = std::sqrt(Tinit) * rng.normal(); mz += vz[i];
            }
            mx /= sys.N; my /= sys.N; mz /= sys.N;
            for (int i = 0; i < sys.N; ++i) { vx[i] -= mx; vy[i] -= my; vz[i] -= mz; }
        };
        init_vel(std::max(3.0, row.T));

        long fa = 0, fc = 0;
        double dummy_tau = -1, dummy_c2 = 1;
        std::vector<double> empty_v;
        // Gradual fast annealing with hybrid MD+flips
        if (row.T < 2.0) {
            std::vector<double> anneal_T = {3.0, 2.0, 1.5, 1.2, 1.0, 0.9, 0.85};
            for (double Ta : anneal_T) {
                if (Ta <= row.T) break;
                init_vel(Ta);
                long acyc = std::max(50L, static_cast<long>(std::llround(std::min(150.0, row.eq_t * 0.15) / dt_cyc)));
                run_hybrid_cycles(sys, Ta, acyc, rng, vx, vy, vz, fa, fc, false, empty_v, empty_v, empty_v, dummy_tau, dummy_c2);
            }
        }
        // Main hybrid equilibration at target T
        init_vel(row.T);
        long eq_cyc = std::max(50L, static_cast<long>(std::llround(row.eq_t / dt_cyc)));
        run_hybrid_cycles(sys, row.T, eq_cyc, rng, vx, vy, vz, fa, fc, false, empty_v, empty_v, empty_v, dummy_tau, dummy_c2);

        // Production: split into n_save intervals (at least 4 intervals) of hybrid decorrelation + exact pure Flip-MC polish & measurement!
        int n_int = std::max(4, row.n_save);
        long cyc_per_int = std::max(20L, static_cast<long>(std::llround((row.prod_t / n_int) / dt_cyc)));
        // Set unwrapped molecule coordinates for orientation decay tracking across entire production!
        for (int m = 0; m < M; ++m) {
            int b = 3 * m;
            sys.ux[b] = sys.x[b]; sys.uy[b] = sys.y[b]; sys.uz[b] = sys.z[b];
            for (int a = 1; a < 3; ++a) {
                sys.ux[b+a] = sys.ux[b] + sys.min_img(sys.x[b+a] - sys.x[b]);
                sys.uy[b+a] = sys.uy[b] + sys.min_img(sys.y[b+a] - sys.y[b]);
                sys.uz[b+a] = sys.uz[b] + sys.min_img(sys.z[b+a] - sys.z[b]);
            }
        }
        std::vector<double> cmx0, cmy0, cmz0, ox0, oy0, oz0;
        sys.compute_orientations_and_cms(cmx0, cmy0, cmz0, ox0, oy0, oz0);

        double V = sys.L * sys.L * sys.L;
        double su = 0, sui = 0, suo = 0, su2 = 0, sp = 0, spa = 0;
        long ns = 0;
        double del_mc = 0.14 * std::sqrt(std::min(2.0, row.T));
        long f_att = 0, f_acc = 0;
        double tau2_hyb = -1.0, last_c2 = 1.0;

        for (int seg = 0; seg < n_int; ++seg) {
            double seg_tau = -1.0;
            run_hybrid_cycles(sys, row.T, cyc_per_int, rng, vx, vy, vz, f_att, f_acc, true, ox0, oy0, oz0, seg_tau, last_c2);
            if (tau2_hyb < 0.0 && seg_tau > 0.0) tau2_hyb = seg * (cyc_per_int * dt_cyc) + seg_tau;

            // Exact pure Metropolis Flip-MC polish & canonical sampling (eliminates any O(dt^2) bias!)
            sys.build_cells();
            int warm_p = std::max(200, row.polish_sw / 3);
            for (int sw = 0; sw < warm_p; ++sw) {
                auto st = sys.mc_sweep(row.T, 0.2, del_mc, rng);
                if (sw % 100 == 99) {
                    double acc = static_cast<double>(st.t_acc) / std::max(1L, st.t_att);
                    if (acc < 0.35) del_mc *= 0.9; else if (acc > 0.55) del_mc *= 1.1;
                }
            }
            for (int sw = 0; sw < row.polish_sw; ++sw) {
                sys.mc_sweep(row.T, 0.2, del_mc, rng);
                if (sw % 10 == 0) {
                    auto ev = sys.compute_energy_virial();
                    double um = ev.u_tot / M;
                    su += um; sui += ev.u_intra / M; suo += ev.u_inter / M;
                    su2 += um * um;
                    sp += (sys.M * row.T + ev.vir_mol / 3.0) / V;
                    spa += (sys.N * row.T + ev.vir / 3.0) / V;
                    ns++;
                }
            }
            if (seg < row.n_save) {
                std::ostringstream fn;
                fn << out_dir << "/cfg_" << row.tag << "_r" << rep << "_s" << seg << ".dat";
                sys.save_config(fn.str());
            }
            init_vel(row.T); // fresh Maxwell velocities for next hybrid burst
        }
        RepOut ro;
        ro.u_tot = su / ns; ro.u_intra = sui / ns; ro.u_inter = suo / ns;
        ro.u2 = su2 / ns; ro.P = sp / ns; ro.P_atom = spa / ns;
        ro.acc_f = static_cast<double>(f_acc) / std::max(1L, f_att);
        ro.c2_end = last_c2; ro.tau2_hyb = tau2_hyb;
        rep_outs[it] = ro;
    }

    std::ofstream sf(summary_file);
    sf << "# HYB_EQ M=" << M << " K_extra=" << k_extra << "\n";
    sf << "# tag T rho u_tot u_se u_intra u_inter cV_pot P P_se P_atom acc_f tau2_hyb c2_end n_cfgs\n";
    sf << std::setprecision(10);
    size_t offset = 0;
    for (int i = 0; i < static_cast<int>(rows.size()); ++i) {
        const Row& row = rows[i];
        int nr = row.n_rep;
        double mu = 0, mui = 0, muo = 0, mp = 0, mpa = 0, mcv = 0, maf = 0, mtau = 0, mc2 = 0;
        int ntau = 0;
        for (int r = 0; r < nr; ++r) {
            const auto& ro = rep_outs[offset + r];
            mu += ro.u_tot; mui += ro.u_intra; muo += ro.u_inter;
            mp += ro.P; mpa += ro.P_atom;
            mcv += M * (ro.u2 - ro.u_tot * ro.u_tot) / (row.T * row.T);
            maf += ro.acc_f; mc2 += ro.c2_end;
            if (ro.tau2_hyb > 0) { mtau += ro.tau2_hyb; ntau++; }
        }
        mu /= nr; mui /= nr; muo /= nr; mp /= nr; mpa /= nr; mcv /= nr; maf /= nr; mc2 /= nr;
        mtau = (ntau > 0 ? mtau / ntau : -1.0);
        double vu = 0, vp = 0;
        for (int r = 0; r < nr; ++r) {
            const auto& ro = rep_outs[offset + r];
            vu += (ro.u_tot - mu) * (ro.u_tot - mu);
            vp += (ro.P - mp) * (ro.P - mp);
        }
        double use = (nr > 1 ? std::sqrt(vu / (nr * (nr - 1))) : 0.0);
        double pse = (nr > 1 ? std::sqrt(vp / (nr * (nr - 1))) : 0.0);
        sf << row.tag << " " << row.T << " " << row.rho << " "
           << mu << " " << use << " " << mui << " " << muo << " " << mcv << " "
           << mp << " " << pse << " " << mpa << " " << maf << " " << mtau << " " << mc2
           << " " << (nr * row.n_save) << "\n";
        if (row.n_save > 0) {
            std::ofstream lf(out_dir + "/list_" + row.tag + ".txt");
            for (int r = 0; r < nr; ++r)
                for (int s = 0; s < row.n_save; ++s)
                    lf << out_dir << "/cfg_" << row.tag << "_r" << r << "_s" << s << ".dat\n";
        }
        offset += nr;
    }
    std::cout << "HYB_EQ done -> " << summary_file << " (" << rows.size() << " state points)\n";
}

// ============ MODE: FL (Exact CM-subtracted Frenkel-Ladd on saved configs) ============
static void run_fl(const std::string& cfg_list_file, double T, int n_kappa, double kmin, double kmax,
                   int eq_sw, int prod_sw, bool use_is_ref, const std::string& out_file) {
    std::vector<std::string> cfgs;
    {
        std::ifstream f(cfg_list_file);
        std::string line;
        while (std::getline(f, line)) if (!line.empty()) cfgs.push_back(line);
    }
    int nc_tot = static_cast<int>(cfgs.size());
    std::vector<double> gx, gw;
    gauss_legendre(n_kappa, gx, gw);
    double lnk0 = std::log(kmin), lnk1 = std::log(kmax);
    std::vector<double> kappas(n_kappa), wqs(n_kappa);
    for (int iq = 0; iq < n_kappa; ++iq) {
        double lnk = 0.5 * (lnk1 - lnk0) * gx[iq] + 0.5 * (lnk1 + lnk0);
        kappas[iq] = std::exp(lnk);
        wqs[iq] = 0.5 * (lnk1 - lnk0) * gw[iq];
    }

    // Load all reference configs (optionally minimized to IS)
    std::vector<System> refs(nc_tot);
    std::vector<double> u_ref(nc_tot, 0.0);
    std::vector<double> ln_pert(nc_tot, 0.0);
    double beta = 1.0 / T;

    #pragma omp parallel for schedule(dynamic, 1)
    for (int ic = 0; ic < nc_tot; ++ic) {
        refs[ic] = System::load_config(cfgs[ic]);
        if (use_is_ref) refs[ic].minimize_fire(1e-11, 30000);
        u_ref[ic] = refs[ic].compute_energy_virial().u_tot;
        // Exact one-step perturbation at kmax using 1000 CM-subtracted Gaussian draws (log-sum-exp stable!)
        RNG rpert(900001ULL + 31337ULL * ic);
        int np = 1000;
        double sig_g = std::sqrt(T / kmax);
        std::vector<double> vals(np);
        double maxv = -1e300;
        for (int ip = 0; ip < np; ++ip) {
            System sp = refs[ic];
            double sx = 0, sy = 0, sz = 0;
            std::vector<double> g1(sp.N), g2(sp.N), g3(sp.N);
            for (int i = 0; i < sp.N; ++i) {
                g1[i] = sig_g * rpert.normal(); sx += g1[i];
                g2[i] = sig_g * rpert.normal(); sy += g2[i];
                g3[i] = sig_g * rpert.normal(); sz += g3[i];
            }
            sx /= sp.N; sy /= sp.N; sz /= sp.N;
            for (int i = 0; i < sp.N; ++i) {
                sp.x[i] = sp.wrap(sp.x[i] + g1[i] - sx);
                sp.y[i] = sp.wrap(sp.y[i] + g2[i] - sy);
                sp.z[i] = sp.wrap(sp.z[i] + g3[i] - sz);
            }
            sp.build_cells();
            double du = sp.compute_energy_virial().u_tot - u_ref[ic];
            vals[ip] = -beta * du;
            maxv = std::max(maxv, vals[ip]);
        }
        double s = 0.0;
        for (double v : vals) s += std::exp(v - maxv);
        ln_pert[ic] = maxv + std::log(s / np);
    }

    // Flatten (ic, iq) tasks for full 4-core load balance!
    std::vector<double> delta_grid(static_cast<size_t>(nc_tot) * n_kappa, 0.0);
    std::vector<double> c2_grid(static_cast<size_t>(nc_tot) * n_kappa, 1.0);
    std::vector<double> u_lowk(nc_tot, 0.0); // <U> at lowest kappa (sanity check vs <U>_eq!)

    int ntasks = nc_tot * n_kappa;
    #pragma omp parallel for schedule(dynamic, 1)
    for (int t = 0; t < ntasks; ++t) {
        int ic = t / n_kappa;
        int iq = t % n_kappa;
        double kap = kappas[iq];
        System s2 = refs[ic];
        RNG rng(7000001ULL + 10007ULL * ic + 257ULL * iq);
        std::vector<double> dxr(s2.N, 0.0), dyr(s2.N, 0.0), dzr(s2.N, 0.0);
        double Sx = 0.0, Sy = 0.0, Sz = 0.0;
        double del_a = std::min(0.22, 2.8 * std::sqrt(T / (kap + 1200.0)));
        double del_m = std::min(0.35, 2.8 * std::sqrt(T / (kap + 30.0)));
        double del_r = std::min(0.60, 3.2 * std::sqrt(T / (kap + 30.0)));

        // Save initial orientations to check rotational cage-escape at small kappa
        std::vector<double> cmx0, cmy0, cmz0, ox0, oy0, oz0;
        s2.compute_orientations_and_cms(cmx0, cmy0, cmz0, ox0, oy0, oz0);

        for (int sw = 0; sw < eq_sw; ++sw) {
            auto st = s2.mc_sweep_tethered(T, kap, del_a, del_m, del_r, dxr, dyr, dzr, Sx, Sy, Sz, rng);
            if (sw < eq_sw / 2 && sw % 100 == 99) {
                double aa = static_cast<double>(st.a_acc) / std::max(1L, st.a_att);
                double am = static_cast<double>(st.m_acc) / std::max(1L, st.m_att);
                double ar = static_cast<double>(st.r_acc) / std::max(1L, st.r_att);
                if (aa < 0.35) del_a *= 0.86; else if (aa > 0.55) del_a *= 1.14;
                if (am < 0.35) del_m *= 0.86; else if (am > 0.55) del_m *= 1.14;
                if (ar < 0.35) del_r *= 0.86; else if (ar > 0.55) del_r *= 1.14;
            }
        }
        double sum_d = 0.0, sum_u = 0.0;
        int nu = 0;
        for (int sw = 0; sw < prod_sw; ++sw) {
            s2.mc_sweep_tethered(T, kap, del_a, del_m, del_r, dxr, dyr, dzr, Sx, Sy, Sz, rng);
            double Q = 0.0;
            for (int i = 0; i < s2.N; ++i) Q += dxr[i]*dxr[i] + dyr[i]*dyr[i] + dzr[i]*dzr[i];
            double Tcm = Q - (Sx*Sx + Sy*Sy + Sz*Sz) / s2.N;
            sum_d += Tcm / s2.N;
            if (iq == 0 && sw % 25 == 0) { sum_u += s2.compute_energy_virial().u_tot / s2.M; nu++; }
        }
        // Final C2 orientation check
        for (int i = 0; i < s2.N; ++i) {
            s2.ux[i] = refs[ic].ux[i] + dxr[i];
            s2.uy[i] = refs[ic].uy[i] + dyr[i];
            s2.uz[i] = refs[ic].uz[i] + dzr[i];
        }
        std::vector<double> cmx, cmy, cmz, ox, oy, oz;
        s2.compute_orientations_and_cms(cmx, cmy, cmz, ox, oy, oz);
        double c2 = 0.0;
        for (int m = 0; m < s2.M; ++m) {
            double dot = ox[m]*ox0[m] + oy[m]*oy0[m] + oz[m]*oz0[m];
            c2 += 0.5 * (3.0 * dot * dot - 1.0);
        }
        delta_grid[t] = sum_d / prod_sw;
        c2_grid[t] = c2 / s2.M;
        if (iq == 0 && nu > 0) u_lowk[ic] = sum_u / nu;
    }

    // Write detailed output: per-kappa averages + per-config beta_F_glass (and s_glass using u_eq or u_lowk)
    std::ofstream f(out_file);
    int M = refs[0].M, N = refs[0].N;
    double V = refs[0].L * refs[0].L * refs[0].L;
    f << std::setprecision(10);
    f << "# FL T=" << T << " M=" << M << " n_cfgs=" << nc_tot << " n_kappa=" << n_kappa
      << " kmin=" << kmin << " kmax=" << kmax << " is_ref=" << (use_is_ref ? 1 : 0) << "\n";
    f << "# KAPPA_PROFILE: kappa w_lnk Delta_mean Delta_se kappa_Delta C2_mean\n";
    for (int iq = 0; iq < n_kappa; ++iq) {
        double md = 0, mc2 = 0;
        for (int ic = 0; ic < nc_tot; ++ic) {
            md += delta_grid[ic * n_kappa + iq];
            mc2 += c2_grid[ic * n_kappa + iq];
        }
        md /= nc_tot; mc2 /= nc_tot;
        double vd = 0;
        for (int ic = 0; ic < nc_tot; ++ic) {
            double dv = delta_grid[ic * n_kappa + iq] - md;
            vd += dv * dv;
        }
        double dse = (nc_tot > 1 ? std::sqrt(vd / (nc_tot * (nc_tot - 1))) : 0.0);
        f << "KP " << kappas[iq] << " " << wqs[iq] << " " << md << " " << dse
          << " " << (kappas[iq] * md) << " " << mc2 << "\n";
    }
    f << "# PER_CFG: ic u_ref/M u_lowk/M beta_F_glass/M s_glass_lowk tail_kmin/M ln_pert/M c2_kmin\n";
    double sum_bf = 0, sum_s = 0;
    std::vector<double> bf_vec(nc_tot), s_vec(nc_tot);
    for (int ic = 0; ic < nc_tot; ++ic) {
        double integ = 0.0;
        for (int iq = 0; iq < n_kappa; ++iq) integ += wqs[iq] * kappas[iq] * delta_grid[ic * n_kappa + iq];
        double d0 = delta_grid[ic * n_kappa + 0];
        double tail = 0.5 * beta * N * kmin * d0 / M;
        double beta_F_ein = beta * u_ref[ic] - std::log(V) - 1.5 * std::log(2.0 * PI * N * T)
                          - (3*N - 3) * std::log(2.0 * PI * T) + 0.5 * (3*N - 3) * std::log(kmax);
        double beta_F_fl = (beta_F_ein - ln_pert[ic] - 0.5 * beta * N * (integ + kmin * d0)) / M;
        double s_gl = (4.5 + beta * u_lowk[ic]) - beta_F_fl;
        bf_vec[ic] = beta_F_fl; s_vec[ic] = s_gl;
        sum_bf += beta_F_fl; sum_s += s_gl;
        f << "CFG " << ic << " " << (u_ref[ic]/M) << " " << u_lowk[ic] << " "
          << beta_F_fl << " " << s_gl << " " << tail << " " << (ln_pert[ic]/M)
          << " " << c2_grid[ic * n_kappa + 0] << "\n";
    }
    double mbf = sum_bf / nc_tot, ms = sum_s / nc_tot;
    double vbf = 0, vs = 0;
    for (int ic = 0; ic < nc_tot; ++ic) {
        vbf += (bf_vec[ic] - mbf) * (bf_vec[ic] - mbf);
        vs += (s_vec[ic] - ms) * (s_vec[ic] - ms);
    }
    double bfse = (nc_tot > 1 ? std::sqrt(vbf / (nc_tot * (nc_tot - 1))) : 0.0);
    double sse = (nc_tot > 1 ? std::sqrt(vs / (nc_tot * (nc_tot - 1))) : 0.0);
    f << "SUMMARY " << T << " " << mbf << " " << bfse << " " << ms << " " << sse << "\n";
    std::cout << "FL T=" << T << " -> betaF/M=" << mbf << "+/-" << bfse
              << "  s_glass=" << ms << "+/-" << sse << " (" << out_file << ")\n";
}

// ============ MODE: PEL (IS + exact Hessian + intra/inter projection + Anharmonic M2) ============
static void run_pel(const std::string& cfg_list_file, double T_p, int do_m2, int m2_sw, const std::string& out_file) {
    std::vector<std::string> cfgs;
    {
        std::ifstream f(cfg_list_file);
        std::string line;
        while (std::getline(f, line)) if (!line.empty()) cfgs.push_back(line);
    }
    int nc_tot = static_cast<int>(cfgs.size());
    std::vector<double> fracs = {0.05, 0.15, 0.30, 0.45, 0.60, 0.75, 0.90, 1.00};
    int nf = static_cast<int>(fracs.size());

    struct PelRow {
        double u_eq, u_is, sum_ln_om, sum_ln_om_intra, sum_ln_om_inter, sum_w_intra;
        double min_om, max_om, s_harm, s_harm_intra, s_harm_inter;
        int n_neg;
        std::vector<double> u_anh_m2, c2_m2;
    };
    std::vector<PelRow> rows(nc_tot);

    #pragma omp parallel for schedule(dynamic, 1)
    for (int ic = 0; ic < nc_tot; ++ic) {
        System sys = System::load_config(cfgs[ic]);
        double u_eq = sys.compute_energy_virial().u_tot / sys.M;
        double u_is = sys.minimize_fire(1e-11, 40000) / sys.M;
        auto hr = sys.analyze_hessian();
        double V = sys.L * sys.L * sys.L;
        int N = sys.N, M = sys.M;
        // Exact s_harm per molecule (h=1, kB=1)
        double s_harm = ((3*N - 1.5) + std::log(V) + 1.5 * std::log(2.0 * PI * N * T_p)
                         + (3*N - 3) * std::log(2.0 * PI * T_p) - hr.sum_ln_omega) / M;
        // Split vibrational sum into intra (3M modes) and inter (6M - 3 modes + CM)
        double s_harm_intra = (3.0 * M * (1.0 + std::log(2.0 * PI * T_p)) - hr.sum_ln_omega_intra) / M;
        double s_harm_inter = s_harm - s_harm_intra;

        PelRow pr;
        pr.u_eq = u_eq; pr.u_is = u_is;
        pr.sum_ln_om = hr.sum_ln_omega / M;
        pr.sum_ln_om_intra = hr.sum_ln_omega_intra / M;
        pr.sum_ln_om_inter = hr.sum_ln_omega_inter / M;
        pr.sum_w_intra = hr.sum_w_intra / M;
        pr.min_om = hr.min_pos_omega; pr.max_om = hr.max_omega;
        pr.s_harm = s_harm; pr.s_harm_intra = s_harm_intra; pr.s_harm_inter = s_harm_inter;
        pr.n_neg = hr.n_neg;

        if (do_m2) {
            pr.u_anh_m2.assign(nf, 0.0);
            pr.c2_m2.assign(nf, 1.0);
            for (int jf = 0; jf < nf; ++jf) {
                double Tt = T_p * fracs[jf];
                System sb = sys;
                RNG rng(3000001ULL + 7919ULL * ic + 131ULL * jf);
                std::vector<double> cmx0, cmy0, cmz0, ox0, oy0, oz0;
                sb.compute_orientations_and_cms(cmx0, cmy0, cmz0, ox0, oy0, oz0);
                double del = std::min(0.18, 0.14 * std::sqrt(Tt));
                int warm = m2_sw / 3;
                for (int sw = 0; sw < warm; ++sw) {
                    auto st = sb.mc_sweep(Tt, 0.0, del, rng);
                    if (sw % 80 == 79) {
                        double acc = static_cast<double>(st.t_acc) / std::max(1L, st.t_att);
                        if (acc < 0.35) del *= 0.88; else if (acc > 0.55) del *= 1.12;
                    }
                }
                double su = 0.0; int ns = 0;
                for (int sw = 0; sw < m2_sw; ++sw) {
                    sb.mc_sweep(Tt, 0.0, del, rng);
                    if (sw % 5 == 0) { su += sb.compute_energy_virial().u_tot / M; ns++; }
                }
                std::vector<double> cmx, cmy, cmz, ox, oy, oz;
                sb.compute_orientations_and_cms(cmx, cmy, cmz, ox, oy, oz);
                double c2 = 0.0;
                for (int m = 0; m < M; ++m) {
                    double dot = ox[m]*ox0[m] + oy[m]*oy0[m] + oz[m]*oz0[m];
                    c2 += 0.5 * (3.0 * dot * dot - 1.0);
                }
                double u_avg = su / ns;
                double u_har_pot = 0.5 * (3.0 * N - 3.0) * Tt / M;
                pr.u_anh_m2[jf] = (u_avg - u_is) - u_har_pot;
                pr.c2_m2[jf] = c2 / M;
            }
        }
        rows[ic] = pr;
    }

    std::ofstream f(out_file);
    f << std::setprecision(10);
    f << "# PEL T_p=" << T_p << " n_cfgs=" << nc_tot << " do_m2=" << do_m2 << "\n";
    f << "# CFG ic u_eq u_is n_neg sum_ln_om/M sum_ln_om_intra/M sum_ln_om_inter/M w_intra/M s_harm s_harm_intra s_harm_inter min_om max_om\n";
    double m_uis = 0, m_sh = 0, m_shi = 0, m_sho = 0;
    for (int ic = 0; ic < nc_tot; ++ic) {
        const auto& r = rows[ic];
        m_uis += r.u_is; m_sh += r.s_harm; m_shi += r.s_harm_intra; m_sho += r.s_harm_inter;
        f << "CFG " << ic << " " << r.u_eq << " " << r.u_is << " " << r.n_neg << " "
          << r.sum_ln_om << " " << r.sum_ln_om_intra << " " << r.sum_ln_om_inter << " "
          << r.sum_w_intra << " " << r.s_harm << " " << r.s_harm_intra << " " << r.s_harm_inter
          << " " << r.min_om << " " << r.max_om << "\n";
    }
    if (do_m2) {
        f << "# M2: frac T_target u_anh_mean u_anh_se c2_mean\n";
        for (int jf = 0; jf < nf; ++jf) {
            double mu = 0, mc2 = 0;
            for (int ic = 0; ic < nc_tot; ++ic) { mu += rows[ic].u_anh_m2[jf]; mc2 += rows[ic].c2_m2[jf]; }
            mu /= nc_tot; mc2 /= nc_tot;
            double vu = 0;
            for (int ic = 0; ic < nc_tot; ++ic) vu += (rows[ic].u_anh_m2[jf] - mu) * (rows[ic].u_anh_m2[jf] - mu);
            double use = (nc_tot > 1 ? std::sqrt(vu / (nc_tot * (nc_tot - 1))) : 0.0);
            f << "M2 " << fracs[jf] << " " << (T_p * fracs[jf]) << " " << mu << " " << use << " " << mc2 << "\n";
        }
    }
    m_uis /= nc_tot; m_sh /= nc_tot; m_shi /= nc_tot; m_sho /= nc_tot;
    f << "SUMMARY " << T_p << " " << m_uis << " " << m_sh << " " << m_shi << " " << m_sho << "\n";
    std::cout << "PEL T=" << T_p << " -> u_IS=" << m_uis << "  s_harm=" << m_sh
              << " (intra=" << m_shi << ", inter=" << m_sho << ") (" << out_file << ")\n";
}

// ============ MODE: MD (Physical NVT MD with rRESPA/VV + CSVR thermostat) ============
static void run_md(const std::string& cfg_list_file, double T, double dt_out, int n_inner,
                   double tmax, const std::string& out_file) {
    std::vector<std::string> cfgs;
    {
        std::ifstream f(cfg_list_file);
        std::string line;
        while (std::getline(f, line)) if (!line.empty()) cfgs.push_back(line);
    }
    int nc_tot = static_cast<int>(cfgs.size());
    long max_steps = static_cast<long>(std::llround(tmax / dt_out));

    // Build logarithmic sample schedule (steps)
    std::vector<long> sample_steps;
    {
        double s = 1.0;
        long last = 0;
        while (static_cast<long>(std::llround(s)) <= max_steps) {
            long k = static_cast<long>(std::llround(s));
            if (k > last) { sample_steps.push_back(k); last = k; }
            s *= 1.12;
        }
        if (sample_steps.empty() || sample_steps.back() < max_steps) sample_steps.push_back(max_steps);
    }
    int nt = static_cast<int>(sample_steps.size());

    // Build commensurate wavevectors near q=7.4 (atomic) and q=5.1 (CM)
    System s0 = System::load_config(cfgs[0]);
    double dq = 2.0 * PI / s0.L;
    auto build_qvecs = [&](double q_target) {
        std::vector<std::array<double, 3>> qv;
        int nmax = static_cast<int>(std::ceil((q_target + 0.4) / dq));
        for (int ix = -nmax; ix <= nmax; ++ix)
        for (int iy = -nmax; iy <= nmax; ++iy)
        for (int iz = 0; iz <= nmax; ++iz) {
            if (ix == 0 && iy == 0 && iz == 0) continue;
            double qx = ix * dq, qy = iy * dq, qz = iz * dq;
            double q = std::sqrt(qx*qx + qy*qy + qz*qz);
            if (std::abs(q - q_target) < 0.25) qv.push_back({qx, qy, qz});
        }
        // Downsample deterministically to at most 24 vectors
        std::vector<std::array<double, 3>> res;
        if (qv.size() <= 24) return qv;
        for (int k = 0; k < 24; ++k) res.push_back(qv[(k * qv.size()) / 24]);
        return res;
    };
    auto q_atom = build_qvecs(7.4);
    auto q_cm = build_qvecs(5.1);

    // Per-trajectory storage for exact trajectory-level standard errors / bootstrap!
    std::vector<double> fs_all(static_cast<size_t>(nc_tot) * nt, 0.0);
    std::vector<double> fscm_all(static_cast<size_t>(nc_tot) * nt, 0.0);
    std::vector<double> c2_all(static_cast<size_t>(nc_tot) * nt, 0.0);
    std::vector<double> c1_all(static_cast<size_t>(nc_tot) * nt, 0.0);
    std::vector<double> msd_all(static_cast<size_t>(nc_tot) * nt, 0.0);
    std::vector<double> msda_all(static_cast<size_t>(nc_tot) * nt, 0.0);

    double dt_in = dt_out / n_inner;
    double tau_T = 1.0;

    #pragma omp parallel for schedule(dynamic, 1)
    for (int ic = 0; ic < nc_tot; ++ic) {
        System sys = System::load_config(cfgs[ic]);
        int N = sys.N, M = sys.M;
        RNG rng(8880001ULL + 123457ULL * ic);
        std::vector<double> vx(N), vy(N), vz(N);
        double vmx = 0, vmy = 0, vmz = 0;
        for (int i = 0; i < N; ++i) {
            vx[i] = std::sqrt(T) * rng.normal(); vmx += vx[i];
            vy[i] = std::sqrt(T) * rng.normal(); vmy += vy[i];
            vz[i] = std::sqrt(T) * rng.normal(); vmz += vz[i];
        }
        vmx /= N; vmy /= N; vmz /= N;
        for (int i = 0; i < N; ++i) { vx[i] -= vmx; vy[i] -= vmy; vz[i] -= vmz; }

        // Save t=0 unwrapped positions & orientations
        std::vector<double> ux0 = sys.ux, uy0 = sys.uy, uz0 = sys.uz;
        std::vector<double> cmx0, cmy0, cmz0, ox0, oy0, oz0;
        sys.compute_orientations_and_cms(cmx0, cmy0, cmz0, ox0, oy0, oz0);

        std::vector<int> pi, pj;
        sys.build_verlet_inter(0.35, pi, pj);
        std::vector<double> rx0 = sys.x, ry0 = sys.y, rz0 = sys.z;
        std::vector<double> fxi(N), fyi(N), fzi(N), fxo(N), fyo(N), fzo(N);
        sys.compute_forces_intra(fxi, fyi, fzi, true);
        sys.compute_forces_inter(pi, pj, fxo, fyo, fzo, true);

        int ndof = 3 * N - 3;
        double K_target = 0.5 * ndof * T;
        int next_idx = 0;

        for (long step = 1; step <= max_steps; ++step) {
            // Outer half kick
            for (int i = 0; i < N; ++i) {
                vx[i] += 0.5 * dt_out * fxo[i];
                vy[i] += 0.5 * dt_out * fyo[i];
                vz[i] += 0.5 * dt_out * fzo[i];
            }
            // Inner rRESPA loop (intramolecular FENE + intra WCA)
            for (int in = 0; in < n_inner; ++in) {
                for (int i = 0; i < N; ++i) {
                    vx[i] += 0.5 * dt_in * fxi[i];
                    vy[i] += 0.5 * dt_in * fyi[i];
                    vz[i] += 0.5 * dt_in * fzi[i];
                    double dx = dt_in * vx[i], dy = dt_in * vy[i], dz = dt_in * vz[i];
                    sys.ux[i] += dx; sys.uy[i] += dy; sys.uz[i] += dz;
                    sys.x[i] = sys.wrap(sys.x[i] + dx);
                    sys.y[i] = sys.wrap(sys.y[i] + dy);
                    sys.z[i] = sys.wrap(sys.z[i] + dz);
                }
                sys.compute_forces_intra(fxi, fyi, fzi, true);
                for (int i = 0; i < N; ++i) {
                    vx[i] += 0.5 * dt_in * fxi[i];
                    vy[i] += 0.5 * dt_in * fyi[i];
                    vz[i] += 0.5 * dt_in * fzi[i];
                }
            }
            // Check Verlet rebuild
            double md2 = 0.0;
            for (int i = 0; i < N; ++i) {
                double dx = sys.min_img(sys.x[i] - rx0[i]);
                double dy = sys.min_img(sys.y[i] - ry0[i]);
                double dz = sys.min_img(sys.z[i] - rz0[i]);
                md2 = std::max(md2, dx*dx + dy*dy + dz*dz);
            }
            if (md2 > 0.17 * 0.17) {
                sys.build_verlet_inter(0.35, pi, pj);
                rx0 = sys.x; ry0 = sys.y; rz0 = sys.z;
            }
            sys.compute_forces_inter(pi, pj, fxo, fyo, fzo, true);
            // Outer half kick + CSVR thermostat (apply every 5 outer steps for speed)
            for (int i = 0; i < N; ++i) {
                vx[i] += 0.5 * dt_out * fxo[i];
                vy[i] += 0.5 * dt_out * fyo[i];
                vz[i] += 0.5 * dt_out * fzo[i];
            }
            if (step % 5 == 0) {
                double vx_m = 0, vy_m = 0, vz_m = 0;
                for (int i = 0; i < N; ++i) { vx_m += vx[i]; vy_m += vy[i]; vz_m += vz[i]; }
                vx_m /= N; vy_m /= N; vz_m /= N;
                double K = 0.0;
                for (int i = 0; i < N; ++i) {
                    vx[i] -= vx_m; vy[i] -= vy_m; vz[i] -= vz_m;
                    K += 0.5 * (vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i]);
                }
                double sc = csvr_scale(K, K_target, ndof, 5.0 * dt_out, tau_T, rng);
                for (int i = 0; i < N; ++i) { vx[i] *= sc; vy[i] *= sc; vz[i] *= sc; }
            }

            // Sample observables at log-spaced times
            if (next_idx < nt && step == sample_steps[next_idx]) {
                // Atomic Fs and MSD
                double fs = 0.0, msda = 0.0;
                for (int i = 0; i < N; ++i) {
                    double dx = sys.ux[i] - ux0[i];
                    double dy = sys.uy[i] - uy0[i];
                    double dz = sys.uz[i] - uz0[i];
                    msda += dx*dx + dy*dy + dz*dz;
                    for (const auto& qv : q_atom) fs += std::cos(qv[0]*dx + qv[1]*dy + qv[2]*dz);
                }
                fs /= (N * q_atom.size());
                msda /= N;

                // Molecular CM Fs, MSD, C1, C2
                std::vector<double> cmx, cmy, cmz, ox, oy, oz;
                sys.compute_orientations_and_cms(cmx, cmy, cmz, ox, oy, oz);
                double fscm = 0.0, msd = 0.0, c1 = 0.0, c2 = 0.0;
                for (int m = 0; m < M; ++m) {
                    double dx = cmx[m] - cmx0[m];
                    double dy = cmy[m] - cmy0[m];
                    double dz = cmz[m] - cmz0[m];
                    msd += dx*dx + dy*dy + dz*dz;
                    for (const auto& qv : q_cm) fscm += std::cos(qv[0]*dx + qv[1]*dy + qv[2]*dz);
                    double dot = ox[m]*ox0[m] + oy[m]*oy0[m] + oz[m]*oz0[m];
                    c1 += dot;
                    c2 += 0.5 * (3.0 * dot * dot - 1.0);
                }
                fscm /= (M * q_cm.size());
                msd /= M; c1 /= M; c2 /= M;

                size_t idx = static_cast<size_t>(ic) * nt + next_idx;
                fs_all[idx] = fs; fscm_all[idx] = fscm;
                c2_all[idx] = c2; c1_all[idx] = c1;
                msd_all[idx] = msd; msda_all[idx] = msda;
                next_idx++;
            }
        }
    }

    // Write averaged curves + standard errors AND per-trajectory summary
    std::ofstream f(out_file);
    f << std::setprecision(10);
    f << "# MD T=" << T << " M=" << s0.M << " n_traj=" << nc_tot << " dt_out=" << dt_out
      << " n_inner=" << n_inner << " tmax=" << tmax << "\n";
    f << "# t Fs Fs_se Fscm Fscm_se C2 C2_se C1 MSD_cm MSD_se MSD_atom\n";
    auto stats = [&](const std::vector<double>& arr, int it_idx) {
        double m = 0.0;
        for (int ic = 0; ic < nc_tot; ++ic) m += arr[static_cast<size_t>(ic) * nt + it_idx];
        m /= nc_tot;
        double v = 0.0;
        for (int ic = 0; ic < nc_tot; ++ic) {
            double d = arr[static_cast<size_t>(ic) * nt + it_idx] - m;
            v += d * d;
        }
        double se = (nc_tot > 1 ? std::sqrt(v / (nc_tot * (nc_tot - 1))) : 0.0);
        return std::pair<double, double>{m, se};
    };
    for (int it_idx = 0; it_idx < nt; ++it_idx) {
        double t = sample_steps[it_idx] * dt_out;
        auto sfs = stats(fs_all, it_idx);
        auto sfscm = stats(fscm_all, it_idx);
        auto sc2 = stats(c2_all, it_idx);
        auto sc1 = stats(c1_all, it_idx);
        auto smsd = stats(msd_all, it_idx);
        auto smsda = stats(msda_all, it_idx);
        f << t << " " << sfs.first << " " << sfs.second << " "
          << sfscm.first << " " << sfscm.second << " "
          << sc2.first << " " << sc2.second << " "
          << sc1.first << " " << smsd.first << " " << smsd.second << " " << smsda.first << "\n";
    }
    // Also dump raw per-trajectory arrays for exact bootstrap error bars on tau_alpha, tau_2, D_t!
    f << "# RAW_TRAJ_START\n";
    for (int ic = 0; ic < nc_tot; ++ic) {
        f << "TFS " << ic;
        for (int it_idx = 0; it_idx < nt; ++it_idx) f << " " << fs_all[static_cast<size_t>(ic) * nt + it_idx];
        f << "\n";
        f << "TC2 " << ic;
        for (int it_idx = 0; it_idx < nt; ++it_idx) f << " " << c2_all[static_cast<size_t>(ic) * nt + it_idx];
        f << "\n";
        f << "TFSCM " << ic;
        for (int it_idx = 0; it_idx < nt; ++it_idx) f << " " << fscm_all[static_cast<size_t>(ic) * nt + it_idx];
        f << "\n";
        f << "TMSD " << ic;
        for (int it_idx = 0; it_idx < nt; ++it_idx) f << " " << msd_all[static_cast<size_t>(ic) * nt + it_idx];
        f << "\n";
    }
    std::cout << "MD T=" << T << " done (" << nc_tot << " trajs, tmax=" << tmax << ") -> " << out_file << "\n";
}

// ============ MODE: CAL (Calorimetric nonequilibrium glass cooling/heating branch) ============
static void run_cal(const std::string& cfg_list_file, double T_start, double T_end, int n_T,
                    int sw_per_T, const std::string& out_file) {
    std::vector<std::string> cfgs;
    {
        std::ifstream f(cfg_list_file);
        std::string line;
        while (std::getline(f, line)) if (!line.empty()) cfgs.push_back(line);
    }
    int nc_tot = static_cast<int>(cfgs.size());
    std::vector<double> Ts(n_T);
    for (int i = 0; i < n_T; ++i) Ts[i] = T_start + (T_end - T_start) * static_cast<double>(i) / (n_T - 1);

    std::vector<double> u_grid(static_cast<size_t>(nc_tot) * n_T, 0.0);
    std::vector<double> cv_grid(static_cast<size_t>(nc_tot) * n_T, 0.0);
    std::vector<double> c2_grid(static_cast<size_t>(nc_tot) * n_T, 1.0);

    #pragma omp parallel for schedule(dynamic, 1)
    for (int ic = 0; ic < nc_tot; ++ic) {
        System sys = System::load_config(cfgs[ic]);
        RNG rng(6060601ULL + 4219ULL * ic);
        std::vector<double> cmx0, cmy0, cmz0, ox0, oy0, oz0;
        sys.compute_orientations_and_cms(cmx0, cmy0, cmz0, ox0, oy0, oz0);
        double del = 0.10;
        for (int it = 0; it < n_T; ++it) {
            double T = Ts[it];
            int warm = sw_per_T / 3;
            for (int sw = 0; sw < warm; ++sw) {
                auto st = sys.mc_sweep(T, 0.0, del, rng); // NO flips: physical frozen glass branch!
                if (sw % 100 == 99) {
                    double acc = static_cast<double>(st.t_acc) / std::max(1L, st.t_att);
                    if (acc < 0.35) del *= 0.88; else if (acc > 0.55) del *= 1.12;
                }
            }
            double su = 0, su2 = 0; int ns = 0;
            for (int sw = 0; sw < sw_per_T; ++sw) {
                sys.mc_sweep(T, 0.0, del, rng);
                if (sw % 5 == 0) {
                    double um = sys.compute_energy_virial().u_tot / sys.M;
                    su += um; su2 += um * um; ns++;
                }
            }
            std::vector<double> cmx, cmy, cmz, ox, oy, oz;
            sys.compute_orientations_and_cms(cmx, cmy, cmz, ox, oy, oz);
            double c2 = 0.0;
            for (int m = 0; m < sys.M; ++m) {
                double dot = ox[m]*ox0[m] + oy[m]*oy0[m] + oz[m]*oz0[m];
                c2 += 0.5 * (3.0 * dot * dot - 1.0);
            }
            double mu = su / ns;
            u_grid[ic * n_T + it] = mu;
            cv_grid[ic * n_T + it] = sys.M * (su2 / ns - mu * mu) / (T * T);
            c2_grid[ic * n_T + it] = c2 / sys.M;
        }
    }

    std::ofstream f(out_file);
    f << std::setprecision(10);
    f << "# CAL T_start=" << T_start << " T_end=" << T_end << " n_cfgs=" << nc_tot << "\n";
    f << "# T u_glass u_se cV_pot_glass c2_vs_start\n";
    for (int it = 0; it < n_T; ++it) {
        double mu = 0, mcv = 0, mc2 = 0;
        for (int ic = 0; ic < nc_tot; ++ic) {
            mu += u_grid[ic * n_T + it];
            mcv += cv_grid[ic * n_T + it];
            mc2 += c2_grid[ic * n_T + it];
        }
        mu /= nc_tot; mcv /= nc_tot; mc2 /= nc_tot;
        double vu = 0;
        for (int ic = 0; ic < nc_tot; ++ic) vu += (u_grid[ic * n_T + it] - mu) * (u_grid[ic * n_T + it] - mu);
        double use = (nc_tot > 1 ? std::sqrt(vu / (nc_tot * (nc_tot - 1))) : 0.0);
        f << Ts[it] << " " << mu << " " << use << " " << mcv << " " << mc2 << "\n";
    }
    std::cout << "CAL done -> " << out_file << "\n";
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: sim_tri <test|eos|eq_path|fl|pel|md|cal> [args...]\n";
        return 1;
    }
    std::string mode = argv[1];
    if (mode == "test") {
        double ke = (argc > 2 ? std::atof(argv[2]) : 0.0);
        run_unit_tests(ke);
    } else if (mode == "eos") {
        run_eos(std::atoi(argv[2]), std::atof(argv[3]), std::atof(argv[4]), std::atoi(argv[5]),
                std::atoi(argv[6]), std::atoi(argv[7]), std::atof(argv[8]), argv[9]);
    } else if (mode == "eq_path") {
        run_eq_path(std::atoi(argv[2]), std::atof(argv[3]), argv[4], argv[5], argv[6]);
    } else if (mode == "hyb_eq") {
        run_hyb_eq(std::atoi(argv[2]), std::atof(argv[3]), argv[4], argv[5], argv[6]);
    } else if (mode == "fl") {
        bool is_ref = (argc > 10 && std::string(argv[10]) == "--is-ref");
        run_fl(argv[2], std::atof(argv[3]), std::atoi(argv[4]), std::atof(argv[5]),
               std::atof(argv[6]), std::atoi(argv[7]), std::atoi(argv[8]), is_ref, argv[9]);
    } else if (mode == "pel") {
        run_pel(argv[2], std::atof(argv[3]), std::atoi(argv[4]), std::atoi(argv[5]), argv[6]);
    } else if (mode == "md") {
        run_md(argv[2], std::atof(argv[3]), std::atof(argv[4]), std::atoi(argv[5]),
               std::atof(argv[6]), argv[7]);
    } else if (mode == "cal") {
        run_cal(argv[2], std::atof(argv[3]), std::atof(argv[4]), std::atoi(argv[5]),
                std::atoi(argv[6]), argv[7]);
    } else {
        std::cerr << "Unknown mode: " << mode << "\n";
        return 1;
    }
    return 0;
}

