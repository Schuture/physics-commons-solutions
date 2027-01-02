// sim_facil.cpp — Fast, self-contained C++17 + OpenMP engine for PC-005695:
// Same-structure rotational dynamic facilitation & early-mobility decomposition
// in the Simon-Barrat-Berthier (PRX 16, 011035, 2026) triangular molecular glass former.
//
// Compile: g++ -O3 -march=native -fopenmp -std=c++17 sim_facil.cpp -o sim_facil -lm

#include <algorithm>
#include <array>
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
#include <sstream>
#include <string>
#include <vector>
#include <omp.h>

static constexpr double SIG_TYPE[3] = {0.9, 1.0, 1.1};
static constexpr double A_FENE = 33.75;
static constexpr double R2_16 = 1.12246204830937298143;
static constexpr double PI = 3.14159265358979323846;

struct PairParams {
    double sig[3][3], sig2[3][3], rc[3][3], rc2[3][3], r0[3][3], r02[3][3], req[3][3];
    double rc_max;
    PairParams() {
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

static double csvr_scale(double K_cur, double K_target, int ndof, double dt, double tau_T, RNG& rng) {
    if (K_cur <= 1e-30) return 1.0;
    double c = std::exp(-dt / tau_T);
    double R1 = rng.normal();
    double S = 0.0;
    int m = ndof - 1;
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

struct MolFrame {
    double cx, cy, cz;
    double e1x, e1y, e1z;
    double e2x, e2y, e2z;
    double e3x, e3y, e3z;
};

struct InterPair {
    int i, j;
    double sig2, rc2;
};

struct System {
    int M = 0, N = 0;
    double L = 1.0, halfL = 0.5, invL = 1.0, rc_max2 = 1.6;
    PairParams pp;
    std::vector<double> x, y, z, ux, uy, uz;
    std::vector<int> type;

    int nc = 1, ncells = 1;
    double cell_w = 1.0;
    std::vector<int> head, next_a, prev_a, cell_of, cell_nbrs;

    System() = default;
    System(int M_, double rho) : M(M_), N(3 * M_) {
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
        if (nc < 3) nc = 1;
        if (nc > 24) nc = 24;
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
        int ix = std::min(nc - 1, std::max(0, static_cast<int>(px / cell_w)));
        int iy = std::min(nc - 1, std::max(0, static_cast<int>(py / cell_w)));
        int iz = std::min(nc - 1, std::max(0, static_cast<int>(pz / cell_w)));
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
        return -A_FENE * std::log(1.0 - r2 / r02);
    }

    inline double atom_energy(int i, double xi, double yi, double zi, int ti, bool& ok) const {
        ok = true;
        double e = 0.0;
        int m = i / 3;
        int base = 3 * m;
        for (int k = 0; k < 3; ++k) {
            int j = base + k;
            if (j == i) continue;
            double dx = min_img(xi - x[j]), dy = min_img(yi - y[j]), dz = min_img(zi - z[j]);
            double r2 = dx * dx + dy * dy + dz * dz;
            e += u_bond(r2, ti, type[j], ok);
            if (!ok) return 1e30;
        }
        if (nc == 1) {
            for (int j = 0; j < N; ++j) {
                if (j == i) continue;
                double dx = min_img(xi - x[j]), dy = min_img(yi - y[j]), dz = min_img(zi - z[j]);
                double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 < rc_max2) e += u_wca(r2, ti, type[j]);
            }
        } else {
            int c = get_cell(xi, yi, zi);
            const int* nbrs = &cell_nbrs[27 * c];
            for (int kn = 0; kn < 27; ++kn) {
                for (int j = head[nbrs[kn]]; j != -1; j = next_a[j]) {
                    if (j == i) continue;
                    double dx = min_img(xi - x[j]), dy = min_img(yi - y[j]), dz = min_img(zi - z[j]);
                    double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 < rc_max2) e += u_wca(r2, ti, type[j]);
                }
            }
        }
        return e;
    }

    double eval_flip_dE(int m, int pair_id, bool& ok) {
        int b = 3 * m;
        int i = b + pair_id;
        int j = b + ((pair_id + 1) % 3);
        int ti = type[i], tj = type[j];
        bool ok1, ok2;
        double e_old = atom_energy(i, x[i], y[i], z[i], ti, ok1)
                     + atom_energy(j, x[j], y[j], z[j], tj, ok2);
        type[i] = tj; type[j] = ti;
        double e_new = atom_energy(i, x[i], y[i], z[i], tj, ok1);
        if (ok1) e_new += atom_energy(j, x[j], y[j], z[j], ti, ok2);
        else ok2 = false;
        type[i] = ti; type[j] = tj;
        ok = (ok1 && ok2);
        return ok ? (e_new - e_old) : 1e30;
    }

    void apply_flip(int m, int pair_id) {
        int b = 3 * m;
        std::swap(type[b + pair_id], type[b + ((pair_id + 1) % 3)]);
    }

    double total_potential_energy() const {
        double u_tot = 0.0;
        for (int m = 0; m < M; ++m) {
            int b = 3 * m;
            int pairs[3][2] = {{b, b + 1}, {b + 1, b + 2}, {b + 2, b}};
            for (int p = 0; p < 3; ++p) {
                int i = pairs[p][0], j = pairs[p][1];
                int ti = type[i], tj = type[j];
                double dx = min_img(x[i] - x[j]), dy = min_img(y[i] - y[j]), dz = min_img(z[i] - z[j]);
                double r2 = dx*dx + dy*dy + dz*dz;
                u_tot += -A_FENE * std::log(1.0 - r2 / pp.r02[ti][tj]);
            }
        }
        for (int c = 0; c < ncells; ++c) {
            const int* nbrs = &cell_nbrs[27 * c];
            for (int i = head[c]; i != -1; i = next_a[i]) {
                double xi = x[i], yi = y[i], zi = z[i];
                int ti = type[i];
                for (int kn = 0; kn < 27; ++kn) {
                    for (int j = head[nbrs[kn]]; j != -1; j = next_a[j]) {
                        if (j <= i) continue;
                        double dx = min_img(xi - x[j]), dy = min_img(yi - y[j]), dz = min_img(zi - z[j]);
                        double r2 = dx*dx + dy*dy + dz*dz;
                        if (r2 < rc_max2) u_tot += u_wca(r2, ti, type[j]);
                    }
                }
            }
        }
        return u_tot;
    }

    void make_unwrapped_continuous() {
        for (int m = 0; m < M; ++m) {
            int b = 3 * m;
            ux[b] = x[b]; uy[b] = y[b]; uz[b] = z[b];
            for (int a = 1; a < 3; ++a) {
                ux[b + a] = x[b] + min_img(x[b + a] - x[b]);
                uy[b + a] = y[b] + min_img(y[b + a] - y[b]);
                uz[b + a] = z[b] + min_img(z[b + a] - z[b]);
            }
        }
    }

    void get_abc_indices(std::vector<std::array<int, 3>>& abc) const {
        abc.resize(M);
        for (int m = 0; m < M; ++m) {
            int b = 3 * m;
            abc[m] = {b, b + 1, b + 2};
            for (int a = 0; a < 3; ++a) abc[m][type[b + a]] = b + a;
        }
    }

    void compute_frames(const std::vector<std::array<int, 3>>& abc, std::vector<MolFrame>& fr) const {
        fr.resize(M);
        for (int m = 0; m < M; ++m) {
            int ia = abc[m][0], ib = abc[m][1], ic = abc[m][2];
            double cx = (ux[ia] + ux[ib] + ux[ic]) / 3.0;
            double cy = (uy[ia] + uy[ib] + uy[ic]) / 3.0;
            double cz = (uz[ia] + uz[ib] + uz[ic]) / 3.0;
            double v1x = ux[ib] - cx, v1y = uy[ib] - cy, v1z = uz[ib] - cz;
            double n1 = 1.0 / std::sqrt(v1x*v1x + v1y*v1y + v1z*v1z);
            double e1x = v1x * n1, e1y = v1y * n1, e1z = v1z * n1;
            double abx = ux[ib] - ux[ia], aby = uy[ib] - uy[ia], abz = uz[ib] - uz[ia];
            double acx = ux[ic] - ux[ia], acy = uy[ic] - uy[ia], acz = uz[ic] - uz[ia];
            double p3x = aby * acz - abz * acy;
            double p3y = abz * acx - abx * acz;
            double p3z = abx * acy - aby * acx;
            double n3 = 1.0 / std::sqrt(p3x*p3x + p3y*p3y + p3z*p3z);
            double e3x = p3x * n3, e3y = p3y * n3, e3z = p3z * n3;
            double e2x = e3y * e1z - e3z * e1y;
            double e2y = e3z * e1x - e3x * e1z;
            double e2z = e3x * e1y - e3y * e1x;
            fr[m] = {cx, cy, cz, e1x, e1y, e1z, e2x, e2y, e2z, e3x, e3y, e3z};
        }
    }

    // Intramolecular forces computed directly on unwrapped molecule-continuous coordinates (ZERO min_img needed!)
    double compute_forces_intra_unwrapped(std::vector<double>& fx, std::vector<double>& fy, std::vector<double>& fz,
                                          bool zero_first = true, bool need_u = false) const {
        if (zero_first) {
            std::fill(fx.begin(), fx.end(), 0.0);
            std::fill(fy.begin(), fy.end(), 0.0);
            std::fill(fz.begin(), fz.end(), 0.0);
        }
        double u_intra = 0.0;
        const double* __restrict px = ux.data();
        const double* __restrict py = uy.data();
        const double* __restrict pz = uz.data();
        const int* __restrict pt = type.data();
        double* __restrict pfx = fx.data();
        double* __restrict pfy = fy.data();
        double* __restrict pfz = fz.data();
        for (int m = 0; m < M; ++m) {
            int b = 3 * m;
            static constexpr int pa[3] = {0, 1, 2};
            static constexpr int pb[3] = {1, 2, 0};
            for (int p = 0; p < 3; ++p) {
                int i = b + pa[p], j = b + pb[p];
                int ti = pt[i], tj = pt[j];
                double dx = px[i] - px[j], dy = py[i] - py[j], dz = pz[i] - pz[j];
                double r2 = dx*dx + dy*dy + dz*dz;
                double r02 = pp.r02[ti][tj];
                double denom = 1.0 - r2 / r02;
                if (need_u) u_intra += -A_FENE * std::log(denom);
                double foverr = -2.0 * A_FENE / (r02 * denom);
                if (r2 < pp.rc2[ti][tj]) {
                    double invr2 = 1.0 / r2;
                    double s2 = pp.sig2[ti][tj] * invr2;
                    double s6 = s2 * s2 * s2;
                    if (need_u) u_intra += 4.0 * (s6 * s6 - s6 + 0.25);
                    foverr += 48.0 * invr2 * s6 * (s6 - 0.5);
                }
                double fxij = foverr * dx, fyij = foverr * dy, fzij = foverr * dz;
                pfx[i] += fxij; pfy[i] += fyij; pfz[i] += fzij;
                pfx[j] -= fxij; pfy[j] -= fyij; pfz[j] -= fzij;
            }
        }
        return u_intra;
    }

    void build_verlet_inter(double skin, std::vector<InterPair>& vlist) const {
        vlist.clear();
        double rv = pp.rc_max + skin;
        double rv2 = rv * rv;
        int ncv = static_cast<int>(std::floor(L / rv));
        if (ncv < 3) {
            for (int i = 0; i < N; ++i)
                for (int j = i + 1; j < N; ++j) {
                    if (i / 3 == j / 3) continue;
                    double dx = min_img(x[i] - x[j]), dy = min_img(y[i] - y[j]), dz = min_img(z[i] - z[j]);
                    if (dx*dx + dy*dy + dz*dz < rv2) {
                        int ti = type[i], tj = type[j];
                        vlist.push_back({i, j, pp.sig2[ti][tj], pp.rc2[ti][tj]});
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
                int mi = i / 3, ti = type[i];
                double xi = x[i], yi = y[i], zi = z[i];
                for (int ddx = -1; ddx <= 1; ++ddx)
                for (int ddy = -1; ddy <= 1; ++ddy)
                for (int ddz = -1; ddz <= 1; ++ddz) {
                    int c2 = (((ix + ddx + ncv) % ncv) * ncv + ((iy + ddy + ncv) % ncv)) * ncv + ((iz + ddz + ncv) % ncv);
                    for (int j = h[c2]; j != -1; j = nx[j]) {
                        if (j <= i || j / 3 == mi) continue;
                        double dx = min_img(xi - x[j]), dy = min_img(yi - y[j]), dz = min_img(zi - z[j]);
                        double r2 = dx*dx + dy*dy + dz*dz;
                        int tj = type[j];
                        double rcut_s = pp.rc[ti][tj] + skin;
                        if (r2 < rcut_s * rcut_s) {
                            vlist.push_back({i, j, pp.sig2[ti][tj], pp.rc2[ti][tj]});
                        }
                    }
                }
            }
        }
    }

    double compute_forces_inter(const std::vector<InterPair>& vlist,
                                std::vector<double>& fx, std::vector<double>& fy, std::vector<double>& fz,
                                bool zero_first = true, bool need_u = false) const {
        if (zero_first) {
            std::fill(fx.begin(), fx.end(), 0.0);
            std::fill(fy.begin(), fy.end(), 0.0);
            std::fill(fz.begin(), fz.end(), 0.0);
        }
        double u_inter = 0.0;
        const size_t np = vlist.size();
        const InterPair* __restrict vp = vlist.data();
        const double* __restrict px = x.data();
        const double* __restrict py = y.data();
        const double* __restrict pz = z.data();
        double* __restrict pfx = fx.data();
        double* __restrict pfy = fy.data();
        double* __restrict pfz = fz.data();
        const double hL = halfL, Lv = L;
        for (size_t k = 0; k < np; ++k) {
            const InterPair& pr = vp[k];
            int i = pr.i, j = pr.j;
            double dx = px[i] - px[j]; if (dx > hL) dx -= Lv; else if (dx < -hL) dx += Lv;
            double dy = py[i] - py[j]; if (dy > hL) dy -= Lv; else if (dy < -hL) dy += Lv;
            double dz = pz[i] - pz[j]; if (dz > hL) dz -= Lv; else if (dz < -hL) dz += Lv;
            double r2 = dx*dx + dy*dy + dz*dz;
            if (r2 < pr.rc2) {
                double invr2 = 1.0 / r2;
                double s2 = pr.sig2 * invr2;
                double s6 = s2 * s2 * s2;
                if (need_u) u_inter += 4.0 * (s6 * s6 - s6 + 0.25);
                double foverr = 48.0 * invr2 * s6 * (s6 - 0.5);
                double fxij = foverr * dx, fyij = foverr * dy, fzij = foverr * dz;
                pfx[i] += fxij; pfy[i] += fyij; pfz[i] += fzij;
                pfx[j] -= fxij; pfy[j] -= fyij; pfz[j] -= fzij;
            }
        }
        return u_inter;
    }

    struct MCStats { long t_att = 0, t_acc = 0, f_att = 0, f_acc = 0; };
    MCStats mc_sweep(double T, double p_flip, double delta, RNG& rng) {
        double beta = 1.0 / T;
        MCStats st;
        for (int step = 0; step < N; ++step) {
            if (p_flip > 0.0 && rng.uniform() < p_flip) {
                st.f_att++;
                int m = rng.randint(M);
                int pid = rng.randint(3);
                bool ok;
                double dE = eval_flip_dE(m, pid, ok);
                if (ok && (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE))) {
                    apply_flip(m, pid);
                    st.f_acc++;
                }
            } else {
                st.t_att++;
                int i = rng.randint(N);
                int ti = type[i];
                double dx = (rng.uniform() - 0.5) * delta;
                double dy = (rng.uniform() - 0.5) * delta;
                double dz = (rng.uniform() - 0.5) * delta;
                double nx = wrap(x[i] + dx), ny = wrap(y[i] + dy), nz = wrap(z[i] + dz);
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

    void init_lattice_and_compress(double target_rho, RNG& rng) {
        double rho_init = std::min(target_rho, 0.15);
        L = std::cbrt(static_cast<double>(N) / rho_init);
        halfL = 0.5 * L; invL = 1.0 / L;
        int nside = static_cast<int>(std::ceil(std::cbrt(static_cast<double>(M))));
        double sp = L / nside;
        double rAB = pp.req[0][1], rAC = pp.req[0][2], rBC = pp.req[1][2];
        double cx = (rAB*rAB + rAC*rAC - rBC*rBC) / (2.0 * rAB);
        double cy = std::sqrt(std::max(1e-8, rAC*rAC - cx*cx));
        double cmx = (rAB + cx) / 3.0, cmy = cy / 3.0;
        double off[3][3] = {{-cmx, -cmy, 0.0}, {rAB - cmx, -cmy, 0.0}, {cx - cmx, cy - cmy, 0.0}};
        int idx = 0;
        for (int ix = 0; ix < nside && idx < M; ++ix)
        for (int iy = 0; iy < nside && idx < M; ++iy)
        for (int iz = 0; iz < nside && idx < M; ++iz) {
            double mx = (ix + 0.5) * sp, my = (iy + 0.5) * sp, mz = (iz + 0.5) * sp;
            double u1 = rng.uniform(), u2 = rng.uniform(), u3 = rng.uniform();
            double sq1 = std::sqrt(1.0 - u1), squ = std::sqrt(u1);
            double q0 = sq1 * std::sin(2.0 * PI * u2), q1 = sq1 * std::cos(2.0 * PI * u2);
            double q2 = squ * std::sin(2.0 * PI * u3), q3 = squ * std::cos(2.0 * PI * u3);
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
        setup_cells(); build_cells();
        double cur_rho = rho_init;
        while (cur_rho < target_rho - 1e-12) {
            double next_rho = std::min(target_rho, cur_rho * 1.12);
            double scale = std::cbrt(cur_rho / next_rho);
            for (int m = 0; m < M; ++m) {
                int b = 3 * m;
                double x0 = x[b], y0 = y[b], z0 = z[b];
                double d1x = min_img(x[b+1]-x0), d1y = min_img(y[b+1]-y0), d1z = min_img(z[b+1]-z0);
                double d2x = min_img(x[b+2]-x0), d2y = min_img(y[b+2]-y0), d2z = min_img(z[b+2]-z0);
                double ncmx = wrap(x0 + (d1x+d2x)/3.0) * scale;
                double ncmy = wrap(y0 + (d1y+d2y)/3.0) * scale;
                double ncmz = wrap(z0 + (d1z+d2z)/3.0) * scale;
                double ox[3] = {-(d1x+d2x)/3.0, d1x-(d1x+d2x)/3.0, d2x-(d1x+d2x)/3.0};
                double oy[3] = {-(d1y+d2y)/3.0, d1y-(d1y+d2y)/3.0, d2y-(d1y+d2y)/3.0};
                double oz[3] = {-(d1z+d2z)/3.0, d1z-(d1z+d2z)/3.0, d2z-(d1z+d2z)/3.0};
                for (int a = 0; a < 3; ++a) { ux[b+a] = ncmx + ox[a]; uy[b+a] = ncmy + oy[a]; uz[b+a] = ncmz + oz[a]; }
            }
            cur_rho = next_rho;
            L = std::cbrt(static_cast<double>(N) / cur_rho);
            halfL = 0.5 * L; invL = 1.0 / L;
            for (int i = 0; i < N; ++i) { x[i] = wrap(ux[i]); y[i] = wrap(uy[i]); z[i] = wrap(uz[i]); }
            setup_cells(); build_cells();
            for (int sw = 0; sw < 150; ++sw) mc_sweep(8.0, 0.2, 0.20, rng);
        }
        make_unwrapped_continuous();
    }

    void save_config(const std::string& fname) const {
        std::ofstream f(fname);
        f << std::setprecision(17) << M << " " << L << "\n";
        for (int i = 0; i < N; ++i) f << type[i] << " " << x[i] << " " << y[i] << " " << z[i] << "\n";
    }

    static System load_config(const std::string& fname) {
        std::ifstream f(fname);
        if (!f) { std::cerr << "Cannot open " << fname << "\n"; std::exit(1); }
        int M_; double L_;
        f >> M_ >> L_;
        double rho = static_cast<double>(3 * M_) / (L_ * L_ * L_);
        System sys(M_, rho);
        sys.L = L_; sys.halfL = 0.5 * L_; sys.invL = 1.0 / L_;
        for (int i = 0; i < sys.N; ++i) f >> sys.type[i] >> sys.x[i] >> sys.y[i] >> sys.z[i];
        sys.make_unwrapped_continuous();
        sys.setup_cells();
        sys.build_cells();
        return sys;
    }
};

struct MDState {
    System sys;
    std::vector<double> vx, vy, vz, fxi, fyi, fzi, fxo, fyo, fzo, rx0, ry0, rz0;
    std::vector<InterPair> vlist;
    double T = 1.0, dt_out = 0.004, dt_in = 0.001, tau_T = 1.0, K_target = 1.0;
    int n_in = 4, ndof = 1;
    long step_count = 0;

    void init(const System& s0, double T_, double dt_out_, int n_in_, RNG& rng, double tau_T_ = 1.0) {
        sys = s0;
        sys.make_unwrapped_continuous();
        T = T_; dt_out = dt_out_; n_in = n_in_; dt_in = dt_out / n_in; tau_T = tau_T_;
        int N = sys.N;
        ndof = 3 * N - 3;
        K_target = 0.5 * ndof * T;
        vx.resize(N); vy.resize(N); vz.resize(N);
        double vmx = 0, vmy = 0, vmz = 0;
        for (int i = 0; i < N; ++i) {
            vx[i] = std::sqrt(T) * rng.normal(); vmx += vx[i];
            vy[i] = std::sqrt(T) * rng.normal(); vmy += vy[i];
            vz[i] = std::sqrt(T) * rng.normal(); vmz += vz[i];
        }
        vmx /= N; vmy /= N; vmz /= N;
        for (int i = 0; i < N; ++i) { vx[i] -= vmx; vy[i] -= vmy; vz[i] -= vmz; }
        fxi.assign(N, 0.0); fyi.assign(N, 0.0); fzi.assign(N, 0.0);
        fxo.assign(N, 0.0); fyo.assign(N, 0.0); fzo.assign(N, 0.0);
        sys.build_verlet_inter(0.24, vlist);
        rx0 = sys.x; ry0 = sys.y; rz0 = sys.z;
        sys.compute_forces_intra_unwrapped(fxi, fyi, fzi, true, false);
        sys.compute_forces_inter(vlist, fxo, fyo, fzo, true, false);
        step_count = 0;
    }

    inline void step(RNG& rng, bool thermostat = true) {
        const int N = sys.N;
        const double hdt_o = 0.5 * dt_out, hdt_i = 0.5 * dt_in, dti = dt_in;
        double* __restrict pvx = vx.data();
        double* __restrict pvy = vy.data();
        double* __restrict pvz = vz.data();
        double* __restrict pux = sys.ux.data();
        double* __restrict puy = sys.uy.data();
        double* __restrict puz = sys.uz.data();
        const double* __restrict pfxo = fxo.data();
        const double* __restrict pfyo = fyo.data();
        const double* __restrict pfzo = fzo.data();

        for (int i = 0; i < N; ++i) {
            pvx[i] += hdt_o * pfxo[i];
            pvy[i] += hdt_o * pfyo[i];
            pvz[i] += hdt_o * pfzo[i];
        }
        for (int in = 0; in < n_in; ++in) {
            const double* __restrict pfxi = fxi.data();
            const double* __restrict pfyi = fyi.data();
            const double* __restrict pfzi = fzi.data();
            for (int i = 0; i < N; ++i) {
                pvx[i] += hdt_i * pfxi[i];
                pvy[i] += hdt_i * pfyi[i];
                pvz[i] += hdt_i * pfzi[i];
                pux[i] += dti * pvx[i];
                puy[i] += dti * pvy[i];
                puz[i] += dti * pvz[i];
            }
            sys.compute_forces_intra_unwrapped(fxi, fyi, fzi, true, false);
            for (int i = 0; i < N; ++i) {
                pvx[i] += hdt_i * fxi[i];
                pvy[i] += hdt_i * fyi[i];
                pvz[i] += hdt_i * fzi[i];
            }
        }
        // Update wrapped coordinates ONCE per outer step
        for (int i = 0; i < N; ++i) {
            sys.x[i] = sys.wrap(pux[i]);
            sys.y[i] = sys.wrap(puy[i]);
            sys.z[i] = sys.wrap(puz[i]);
        }
        step_count++;
        if ((step_count & 3) == 0) {
            double md2 = 0.0;
            for (int i = 0; i < N; ++i) {
                double dx = sys.min_img(sys.x[i] - rx0[i]);
                double dy = sys.min_img(sys.y[i] - ry0[i]);
                double dz = sys.min_img(sys.z[i] - rz0[i]);
                md2 = std::max(md2, dx*dx + dy*dy + dz*dz);
            }
            if (md2 > 0.11 * 0.11) {
                sys.build_verlet_inter(0.24, vlist);
                rx0 = sys.x; ry0 = sys.y; rz0 = sys.z;
            }
        }
        sys.compute_forces_inter(vlist, fxo, fyo, fzo, true, false);
        for (int i = 0; i < N; ++i) {
            pvx[i] += hdt_o * fxo[i];
            pvy[i] += hdt_o * fyo[i];
            pvz[i] += hdt_o * fzo[i];
        }
        if (thermostat && (step_count % 5 == 0)) {
            double vxm = 0, vym = 0, vzm = 0;
            for (int i = 0; i < N; ++i) { vxm += pvx[i]; vym += pvy[i]; vzm += pvz[i]; }
            vxm /= N; vym /= N; vzm /= N;
            double K = 0.0;
            for (int i = 0; i < N; ++i) {
                pvx[i] -= vxm; pvy[i] -= vym; pvz[i] -= vzm;
                K += 0.5 * (pvx[i]*pvx[i] + pvy[i]*pvy[i] + pvz[i]*pvz[i]);
            }
            double sc = csvr_scale(K, K_target, ndof, 5.0 * dt_out, tau_T, rng);
            for (int i = 0; i < N; ++i) { pvx[i] *= sc; pvy[i] *= sc; pvz[i] *= sc; }
        }
    }

    double kinetic_energy() const {
        double K = 0.0;
        for (int i = 0; i < sys.N; ++i) K += 0.5 * (vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i]);
        return K;
    }
};

static inline double p2_dot(const MolFrame& a, const MolFrame& b) {
    double d = a.e1x*b.e1x + a.e1y*b.e1y + a.e1z*b.e1z;
    return 0.5 * (3.0 * d * d - 1.0);
}
static inline double so3_angle(const MolFrame& a, const MolFrame& b) {
    double tr = (a.e1x*b.e1x + a.e1y*b.e1y + a.e1z*b.e1z)
              + (a.e2x*b.e2x + a.e2y*b.e2y + a.e2z*b.e2z)
              + (a.e3x*b.e3x + a.e3y*b.e3y + a.e3z*b.e3z);
    return std::acos(std::max(-1.0, std::min(1.0, 0.5 * (tr - 1.0))));
}
static inline double cm_dist2(const MolFrame& a, const MolFrame& b) {
    double dx = a.cx - b.cx, dy = a.cy - b.cy, dz = a.cz - b.cz;
    return dx*dx + dy*dy + dz*dz;
}

// ============ MODE: TEST ============
static void run_tests() {
    std::cout << "=== PC-005695 sim_facil Unit Tests & Benchmark ===\n";
    RNG rng(202601ULL);
    System sys(64, 1.2);
    sys.init_lattice_and_compress(1.2, rng);
    for (int sw = 0; sw < 200; ++sw) sys.mc_sweep(1.2, 0.2, 0.14, rng);
    sys.make_unwrapped_continuous();

    std::vector<InterPair> vlist;
    sys.build_verlet_inter(0.24, vlist);
    std::vector<double> fx(sys.N), fy(sys.N), fz(sys.N);
    sys.compute_forces_intra_unwrapped(fx, fy, fz, true, false);
    sys.compute_forces_inter(vlist, fx, fy, fz, false, false);
    double max_err = 0.0, eps = 1e-6;
    for (int i = 0; i < 12; ++i) {
        double ox = sys.x[i];
        sys.x[i] = sys.wrap(ox + eps); sys.build_cells();
        double up = sys.total_potential_energy();
        sys.x[i] = sys.wrap(ox - eps); sys.build_cells();
        double um = sys.total_potential_energy();
        sys.x[i] = ox; sys.build_cells();
        max_err = std::max(max_err, std::abs(-(up - um) / (2.0 * eps) - fx[i]));
    }
    std::cout << "[Test 1] Force FD max error = " << max_err << "\n";

    double max_flip_err = 0.0;
    for (int m = 0; m < 10; ++m) {
        double u0 = sys.total_potential_energy();
        bool ok; double dE = sys.eval_flip_dE(m, m % 3, ok);
        if (ok) {
            sys.apply_flip(m, m % 3);
            max_flip_err = std::max(max_flip_err, std::abs((sys.total_potential_energy() - u0) - dE));
            sys.apply_flip(m, m % 3);
        }
    }
    std::cout << "[Test 2] Flip-MC dE max error = " << max_flip_err << "\n";

    for (auto [dt_o, nin, lbl] : std::vector<std::tuple<double,int,std::string>>{
             {0.001, 1, "VV dt=0.001"}, {0.004, 4, "rRESPA 0.004/4"}, {0.004, 3, "rRESPA 0.004/3"}, {0.005, 4, "rRESPA 0.005/4"}}) {
        MDState md; RNG r2(999ULL);
        md.init(sys, 1.0, dt_o, nin, r2);
        std::vector<double> f1(sys.N), f2(sys.N), f3(sys.N);
        double u0 = md.sys.compute_forces_intra_unwrapped(f1, f2, f3, true, true)
                  + md.sys.compute_forces_inter(md.vlist, f1, f2, f3, false, true);
        double E0 = u0 + md.kinetic_energy(), max_dE = 0.0;
        int nst = static_cast<int>(20.0 / dt_o);
        for (int s = 0; s < nst; ++s) {
            md.step(r2, false);
            if ((s + 1) % std::max(1, nst / 20) == 0) {
                double u = md.sys.compute_forces_intra_unwrapped(f1, f2, f3, true, true)
                         + md.sys.compute_forces_inter(md.vlist, f1, f2, f3, false, true);
                max_dE = std::max(max_dE, std::abs((u + md.kinetic_energy() - E0) / sys.N));
            }
        }
        std::cout << "[Test 3] NVE " << lbl << " over t=20: max|dE/N| = " << max_dE << "\n";
    }

    for (int Mtest : {256, 500}) {
        System sb(Mtest, 1.2); RNG rb(42ULL + Mtest);
        sb.init_lattice_and_compress(1.2, rb);
        int ntr = 4, nsteps = 5000;
        auto t0 = std::chrono::steady_clock::now();
        #pragma omp parallel for schedule(static)
        for (int k = 0; k < ntr; ++k) {
            MDState md; RNG rk(1000ULL + k);
            md.init(sb, 0.95, 0.004, 4, rk);
            for (int s = 0; s < nsteps; ++s) md.step(rk, true);
        }
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        double tot_t = ntr * nsteps * 0.004;
        std::cout << "[Bench] M=" << Mtest << " (" << omp_get_max_threads() << " threads, 0.004/4): "
                  << (tot_t / el) << " MD_time/s (" << (60.0 * tot_t / el) << " MD_time/min)\n";
    }
}

// ============ MODE: EQUIL_CASCADE (Fast High-Flip Hybrid Cascade Equilibration) ============
// Usage: equil_cascade M n_chains out_dir prefix sched_file
// sched_file rows: tag T eq_time sep_time n_snap polish_sw
// Each chain cools sequentially down the temperature ladder, equilibrates for eq_time, then saves
// n_snap decorrelated configs separated by sep_time (each polished by polish_sw pure flip-MC sweeps!).
static void run_equil_cascade(int M, int n_chains, const std::string& out_dir,
                              const std::string& prefix, const std::string& sched_file) {
    struct Row { std::string tag; double T, eq_t, sep_t; int n_snap, polish_sw; };
    std::vector<Row> rows;
    {
        std::ifstream sf(sched_file);
        std::string line;
        while (std::getline(sf, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line);
            Row r;
            if (iss >> r.tag >> r.T >> r.eq_t >> r.sep_t >> r.n_snap >> r.polish_sw) rows.push_back(r);
        }
    }
    const double rho = 1.2;
    const double dt_out = 0.004;
    const int n_in = 4;
    const int steps_per_cyc = 20; // dt_cyc = 0.08, high flip-to-MD ratio (4*M flips per cycle!)
    const double dt_cyc = steps_per_cyc * dt_out;

    auto run_hyb = [&](MDState& md, double T, double duration, RNG& rng, double& tau2_out, double& c2_end_out, double& acc_f) {
        long n_cyc = std::max(10L, static_cast<long>(std::llround(duration / dt_cyc)));
        double beta = 1.0 / T;
        std::vector<std::array<int, 3>> abc;
        md.sys.get_abc_indices(abc);
        std::vector<MolFrame> fr0, fr;
        md.sys.compute_frames(abc, fr0);
        long fa = 0, fc = 0;
        tau2_out = -1.0; c2_end_out = 1.0;
        for (long cyc = 1; cyc <= n_cyc; ++cyc) {
            for (int st = 0; st < steps_per_cyc; ++st) md.step(rng, true);
            md.sys.build_cells();
            int nflips = 4 * md.sys.M;
            bool any_acc = false;
            for (int fl = 0; fl < nflips; ++fl) {
                fa++;
                int m = rng.randint(md.sys.M);
                int pid = rng.randint(3);
                bool ok;
                double dE = md.sys.eval_flip_dE(m, pid, ok);
                if (ok && (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE))) {
                    md.sys.apply_flip(m, pid);
                    fc++;
                    any_acc = true;
                }
            }
            if (any_acc) {
                md.sys.build_verlet_inter(0.24, md.vlist);
                md.rx0 = md.sys.x; md.ry0 = md.sys.y; md.rz0 = md.sys.z;
                md.sys.compute_forces_intra_unwrapped(md.fxi, md.fyi, md.fzi, true, false);
                md.sys.compute_forces_inter(md.vlist, md.fxo, md.fyo, md.fzo, true, false);
            }
            if (cyc % std::max(1L, n_cyc / 80) == 0 || cyc == n_cyc) {
                md.sys.compute_frames(abc, fr);
                double c2 = 0.0;
                for (int m = 0; m < md.sys.M; ++m) c2 += p2_dot(fr0[m], fr[m]);
                c2 /= md.sys.M;
                c2_end_out = c2;
                if (tau2_out < 0.0 && c2 < std::exp(-1.0)) tau2_out = cyc * dt_cyc;
            }
        }
        acc_f = (fa > 0) ? (static_cast<double>(fc) / fa) : 0.0;
    };

    int nR = static_cast<int>(rows.size());
    std::vector<std::vector<double>> u_mol(nR), tau2_r(nR), c2_r(nR), acc_r(nR);
    std::vector<std::vector<std::string>> all_cfgs(nR);
    for (int r = 0; r < nR; ++r) {
        u_mol[r].assign(n_chains * rows[r].n_snap, 0.0);
        tau2_r[r].assign(n_chains, -1.0);
        c2_r[r].assign(n_chains, 1.0);
        acc_r[r].assign(n_chains, 0.0);
        all_cfgs[r].resize(n_chains * rows[r].n_snap);
    }

    #pragma omp parallel for schedule(dynamic, 1)
    for (int ch = 0; ch < n_chains; ++ch) {
        RNG rng(7770001ULL + 100003ULL * ch + 997ULL * M);
        System sys(M, rho);
        sys.init_lattice_and_compress(rho, rng);
        MDState md;
        md.init(sys, 2.0, dt_out, n_in, rng, 0.25);
        double t2, c2, ac;
        run_hyb(md, 2.0, 20.0, rng, t2, c2, ac);

        for (int r = 0; r < nR; ++r) {
            const Row& row = rows[r];
            md.init(md.sys, row.T, dt_out, n_in, rng, 0.25);
            run_hyb(md, row.T, row.eq_t, rng, tau2_r[r][ch], c2_r[r][ch], acc_r[r][ch]);

            for (int sn = 0; sn < row.n_snap; ++sn) {
                if (sn > 0) {
                    double t2s, c2s, acs;
                    run_hyb(md, row.T, row.sep_t, rng, t2s, c2s, acs);
                }
                // Copy for pure flip-MC polish (so main chain stays smooth)
                System sp = md.sys;
                sp.build_cells();
                double delta = std::min(0.18, std::max(0.08, 0.13 * std::sqrt(row.T)));
                for (int sw = 0; sw < row.polish_sw; ++sw) sp.mc_sweep(row.T, 0.2, delta, rng);
                int idx = ch * row.n_snap + sn;
                u_mol[r][idx] = sp.total_potential_energy() / sp.M;
                std::ostringstream oss;
                oss << out_dir << "/" << prefix << "_" << row.tag << "_c" << ch << "_s" << sn << ".cfg";
                all_cfgs[r][idx] = oss.str();
                sp.save_config(all_cfgs[r][idx]);
            }
            #pragma omp critical
            {
                std::cout << std::fixed << std::setprecision(4)
                          << "[CASCADE] M=" << M << " ch=" << ch << " " << row.tag << " T=" << row.T
                          << " tau2_hyb=" << tau2_r[r][ch] << " c2_eq=" << c2_r[r][ch]
                          << " flip_acc=" << acc_r[r][ch] << " U/M=" << u_mol[r][ch * row.n_snap] << "\n" << std::flush;
            }
        }
    }

    for (int r = 0; r < nR; ++r) {
        std::ofstream lf(out_dir + "/" + prefix + "_" + rows[r].tag + "_list.txt");
        double um = 0.0;
        for (size_t i = 0; i < all_cfgs[r].size(); ++i) { lf << all_cfgs[r][i] << "\n"; um += u_mol[r][i]; }
        um /= all_cfgs[r].size();
        std::cout << "[EQUIL_DONE] " << prefix << "_" << rows[r].tag << " n_cfgs=" << all_cfgs[r].size()
                  << " mean_U/M=" << um << "\n" << std::flush;
    }
}

// ============ MODE: MD ============
static void run_md_val(const std::string& cfg_list, double T, double tmax, int n_rep, const std::string& out_file) {
    std::vector<std::string> cfgs;
    { std::ifstream f(cfg_list); std::string s; while (std::getline(f, s)) if (!s.empty()) cfgs.push_back(s); }
    int n_tot = static_cast<int>(cfgs.size()) * n_rep;
    const double dt_out = 0.004;
    const int n_in = 4;
    long max_steps = static_cast<long>(std::llround(tmax / dt_out));

    std::vector<long> sample_steps;
    {
        double s = 1.0; long last = 0;
        while (static_cast<long>(std::llround(s)) <= max_steps) {
            long k = static_cast<long>(std::llround(s));
            if (k > last) { sample_steps.push_back(k); last = k; }
            s *= 1.15;
        }
        if (sample_steps.empty() || sample_steps.back() < max_steps) sample_steps.push_back(max_steps);
    }
    int nt = static_cast<int>(sample_steps.size());
    std::vector<double> c2_all(n_tot * nt, 0.0), c1_all(n_tot * nt, 0.0), fmob_all(n_tot * nt, 0.0), msd_all(n_tot * nt, 0.0);
    int M_val = 0;

    #pragma omp parallel for schedule(dynamic, 1)
    for (int tid = 0; tid < n_tot; ++tid) {
        int ic = tid / n_rep, rep = tid % n_rep;
        System s0 = System::load_config(cfgs[ic]);
        if (tid == 0) M_val = s0.M;
        RNG rng(9100001ULL + 104729ULL * ic + 7919ULL * rep);
        MDState md;
        md.init(s0, T, dt_out, n_in, rng, 1.0);
        std::vector<std::array<int, 3>> abc;
        md.sys.get_abc_indices(abc);
        std::vector<MolFrame> fr0, fr;
        md.sys.compute_frames(abc, fr0);
        int M = md.sys.M, idx = 0;
        for (long step = 1; step <= max_steps; ++step) {
            md.step(rng, true);
            if (idx < nt && step == sample_steps[idx]) {
                md.sys.compute_frames(abc, fr);
                double c2 = 0, c1 = 0, fm = 0, msd = 0;
                for (int m = 0; m < M; ++m) {
                    double dot = fr0[m].e1x*fr[m].e1x + fr0[m].e1y*fr[m].e1y + fr0[m].e1z*fr[m].e1z;
                    double p2 = 0.5 * (3.0 * dot * dot - 1.0);
                    c1 += dot; c2 += p2;
                    if (p2 < 0.5) fm += 1.0;
                    msd += cm_dist2(fr0[m], fr[m]);
                }
                c2_all[tid * nt + idx] = c2 / M;
                c1_all[tid * nt + idx] = c1 / M;
                fmob_all[tid * nt + idx] = fm / M;
                msd_all[tid * nt + idx] = msd / M;
                idx++;
            }
        }
    }

    std::ofstream f(out_file);
    f << std::setprecision(9);
    f << "# MD_VAL T=" << T << " M=" << M_val << " n_traj=" << n_tot << " tmax=" << tmax << "\n";
    f << "# t C2 C2_se C1 fmob fmob_se MSD chi4_C2\n";
    for (int k = 0; k < nt; ++k) {
        double mc2 = 0, mc1 = 0, mfm = 0, mms = 0;
        for (int i = 0; i < n_tot; ++i) {
            mc2 += c2_all[i*nt+k]; mc1 += c1_all[i*nt+k];
            mfm += fmob_all[i*nt+k]; mms += msd_all[i*nt+k];
        }
        mc2 /= n_tot; mc1 /= n_tot; mfm /= n_tot; mms /= n_tot;
        double vc2 = 0, vfm = 0;
        for (int i = 0; i < n_tot; ++i) {
            vc2 += (c2_all[i*nt+k] - mc2) * (c2_all[i*nt+k] - mc2);
            vfm += (fmob_all[i*nt+k] - mfm) * (fmob_all[i*nt+k] - mfm);
        }
        double denom = std::max(1, n_tot - 1);
        f << (sample_steps[k] * dt_out) << " " << mc2 << " " << std::sqrt(vc2 / (denom * n_tot)) << " " << mc1
          << " " << mfm << " " << std::sqrt(vfm / (denom * n_tot)) << " " << mms << " " << (M_val * vc2 / denom) << "\n";
    }
    std::cout << "[MD_VAL] Saved " << out_file << " (T=" << T << ", n_traj=" << n_tot << ", tmax=" << tmax << ")\n" << std::flush;
}

// ============ MODE: ISO ============
// Usage: iso cfg_list T K tmax out_prefix
static void run_iso(const std::string& cfg_list, double T, int K, double tmax, const std::string& out_prefix) {
    std::vector<std::string> cfgs;
    { std::ifstream f(cfg_list); std::string s; while (std::getline(f, s)) if (!s.empty()) cfgs.push_back(s); }
    int n_ic = static_cast<int>(cfgs.size());
    const double dt_out = 0.004;
    const int n_in = 4;

    // Symmetric Chacko windows I0=[0, dt], I1=[dt, 2*dt]
    std::vector<double> dt_all = {3.0, 8.0, 20.0, 40.0, 80.0, 150.0};
    std::vector<double> dt_list;
    for (double d : dt_all) if (2.0 * d <= tmax + 1e-6) dt_list.push_back(d);
    int n_dt = static_cast<int>(dt_list.size());

    // Time-resolved propagation: fixed trigger I0=[0, dt0=8.0], cumulative response I1=[dt0, dt0 + tlag]
    const double dt0_tr = 8.0;
    std::vector<double> tlag_all = {3.0, 8.0, 20.0, 40.0, 80.0};
    std::vector<double> tlag_list;
    for (double tl : tlag_all) if (dt0_tr + tl <= tmax + 1e-6) tlag_list.push_back(tl);
    int n_tl = static_cast<int>(tlag_list.size());

    // Log-spaced times for wing/early-mobility 3-way decomposition
    std::vector<double> log_times;
    {
        double t = 0.5;
        while (t < tmax * 0.999) { log_times.push_back(t); t *= 1.32; }
        log_times.push_back(tmax);
    }
    int n_log = static_cast<int>(log_times.size());

    std::vector<long> ckpt_steps;
    auto add_t = [&](double tv) { long st = static_cast<long>(std::llround(tv / dt_out)); if (st >= 0) ckpt_steps.push_back(st); };
    add_t(0.0);
    for (double d : dt_list) { add_t(d); add_t(2.0 * d); }
    if (n_tl > 0) { add_t(dt0_tr); for (double tl : tlag_list) add_t(dt0_tr + tl); }
    for (double t : log_times) add_t(t);
    std::sort(ckpt_steps.begin(), ckpt_steps.end());
    ckpt_steps.erase(std::unique(ckpt_steps.begin(), ckpt_steps.end()), ckpt_steps.end());
    int n_ck = static_cast<int>(ckpt_steps.size());
    long max_steps = ckpt_steps.back();

    auto find_ck = [&](double tv) -> int {
        long target = static_cast<long>(std::llround(tv / dt_out));
        for (int i = 0; i < n_ck; ++i) if (ckpt_steps[i] == target) return i;
        return -1;
    };
    std::vector<int> ck_dt1(n_dt), ck_dt2(n_dt), ck_tl(n_tl), ck_log(n_log);
    for (int d = 0; d < n_dt; ++d) { ck_dt1[d] = find_ck(dt_list[d]); ck_dt2[d] = find_ck(2.0 * dt_list[d]); }
    int ck_dt0 = (n_tl > 0) ? find_ck(dt0_tr) : -1;
    for (int l = 0; l < n_tl; ++l) ck_tl[l] = find_ck(dt0_tr + tlag_list[l]);
    for (int l = 0; l < n_log; ++l) ck_log[l] = find_ck(log_times[l]);

    const int NR = 7;
    const double r_edges[NR + 1] = {0.6, 1.3, 1.8, 2.3, 2.9, 3.6, 4.5, 6.0};
    const int NCH = 5; // 0:P2<0.50, 1:P2<0.30, 2:P2<0.65, 3:SO3>0.85, 4:trans>0.45

    std::ofstream f_fac(out_prefix + "_facil_by_parent.csv");
    f_fac << std::setprecision(8);
    f_fac << "parent,K_used,dt,ch_src,ch_dst,rbin,r_lo,r_hi,n_pairs,p_src_mean,p_dst_mean,"
             "cov_sum,null_sum,Phi_df,Delta_R,chacko_pair_phi,chacko_npairs,"
             "Pin_num,Pin_den,Pnear_num,Pnear_den,entrain_num,entrain_den\n";

    std::ofstream f_tr(out_prefix + "_timeres_by_parent.csv");
    f_tr << std::setprecision(8);
    f_tr << "parent,dt0,tlag,rbin,r_lo,r_hi,n_pairs,cov_sum,null_sum,Phi_df,Delta_R,P_cond_num,P_cond_den,P_ctrl_num,P_ctrl_den\n";

    std::ofstream f_dir(out_prefix + "_directional_by_parent.csv");
    f_dir << std::setprecision(8);
    f_dir << "parent,dt,axis_type,cos2_bin,n_pairs,cov_sum,null_sum,Phi_df,Delta_R\n";

    std::ofstream f_wing(out_prefix + "_wing_by_parent.csv");
    f_wing << std::setprecision(8);
    f_wing << "parent,t,C2,C1,fmob,fmob_so3,fmob_trans,"
              "f_seq_r18,f_seq_shuf_r18,f_coj_r18,f_coj_shuf_r18,f_any_r18,f_any_shuf_r18,"
              "f_seq_r23,f_seq_shuf_r23,f_coj_r23,f_coj_shuf_r23,f_any_r23,f_any_shuf_r23,"
              "dC2_tot,dC2_seq_r18,dC2_seq_shuf_r18,dC2_coj_r18,dC2_coj_shuf_r18,dC2_any_r18,dC2_any_shuf_r18,"
              "dC2_any_r23,dC2_any_shuf_r23\n";

    std::ofstream f_ow(out_prefix + "_ordered_wing_by_parent.csv");
    f_ow << std::setprecision(8);
    f_ow << "parent,mode,shell,t,f_tot,C2,dC2_tot,"
            "f_ord_real,f_ord_shuf,f_tie_real,f_tie_shuf,dC2_ord_real,dC2_ord_shuf,"
            "df_haz_d0,df_haz_d05,df_haz_d1,df_haz_d2,df_haz_d4,"
            "dC2_haz_d0,dC2_haz_d05,dC2_haz_d1,dC2_haz_d2,dC2_haz_d4\n";

    std::ofstream f_lh(out_prefix + "_lag_hist_by_parent.csv");
    f_lh << std::setprecision(8);
    f_lh << "parent,kind,mode,shell,bin_val,bin_hi,val_a,val_b,val_c,val_d\n";

    std::ofstream f_gr(out_prefix + "_cm_gr.csv");
    f_gr << "r_mid,g_cm\n";
    std::vector<double> gr_hist(60, 0.0);
    double L_ref = 0.0; int M_ref = 0;

    for (int ic = 0; ic < n_ic; ++ic) {
        System s0 = System::load_config(cfgs[ic]);
        int M = s0.M; L_ref = s0.L; M_ref = M;
        std::vector<std::array<int, 3>> abc;
        s0.get_abc_indices(abc);
        std::vector<MolFrame> fr_init;
        s0.compute_frames(abc, fr_init);

        std::vector<int> p_i, p_j, p_rbin;
        std::vector<double> p_cos2_u, p_cos2_n;
        std::vector<std::vector<int>> nbr18(M), nbr23(M);
        for (int i = 0; i < M; ++i) {
            for (int j = 0; j < M; ++j) {
                if (i == j) continue;
                double dx = s0.min_img(fr_init[j].cx - fr_init[i].cx);
                double dy = s0.min_img(fr_init[j].cy - fr_init[i].cy);
                double dz = s0.min_img(fr_init[j].cz - fr_init[i].cz);
                double r = std::sqrt(dx*dx + dy*dy + dz*dz);
                if (i < j && r < 6.0) {
                    int b = static_cast<int>(r / 0.1);
                    if (b >= 0 && b < 60) gr_hist[b] += 2.0;
                }
                int rb = -1;
                for (int b = 0; b < NR; ++b) if (r >= r_edges[b] && r < r_edges[b+1]) { rb = b; break; }
                if (rb >= 0) {
                    p_i.push_back(i); p_j.push_back(j); p_rbin.push_back(rb);
                    if (rb <= 1) nbr18[i].push_back(j);
                    if (rb <= 2) nbr23[i].push_back(j);
                    double invr = 1.0 / r;
                    double rx = dx*invr, ry = dy*invr, rz = dz*invr;
                    double cu = rx*fr_init[i].e1x + ry*fr_init[i].e1y + rz*fr_init[i].e1z;
                    double cn = rx*fr_init[i].e3x + ry*fr_init[i].e3y + rz*fr_init[i].e3z;
                    p_cos2_u.push_back(cu * cu);
                    p_cos2_n.push_back(cn * cn);
                }
            }
        }

        std::vector<MolFrame> all_fr(static_cast<size_t>(K) * n_ck * M);
        auto fr_at = [&](int k, int ck, int m) -> MolFrame& {
            return all_fr[(static_cast<size_t>(k) * n_ck + ck) * M + m];
        };

        const long FINE_STRIDE = 5; // dt_fine = 0.02 MD units
        const int W_AVG = 20;       // tau_avg = 0.40 MD units (~1.5 librational periods)
        const long INF_STEP = max_steps + 1000000L;
        std::vector<long> t_raw_step(static_cast<size_t>(K) * M, INF_STEP);
        std::vector<long> t_pers_step(static_cast<size_t>(K) * M, INF_STEP);
        std::vector<double> p2_avg_log(static_cast<size_t>(K) * n_log * M, 1.0);
        std::vector<int> ck_to_log(n_ck, -1);
        for (int l = 0; l < n_log; ++l) ck_to_log[ck_log[l]] = l;

        #pragma omp parallel for schedule(dynamic, 1)
        for (int k = 0; k < K; ++k) {
            RNG rng(31415926ULL + 1000003ULL * ic + 7919ULL * k + 17ULL * M);
            MDState md;
            md.init(s0, T, dt_out, n_in, rng, 1.0);
            std::vector<MolFrame> cur_fr;
            md.sys.compute_frames(abc, cur_fr);
            for (int m = 0; m < M; ++m) fr_at(k, 0, m) = cur_fr[m];
            std::vector<double> e1x0(M), e1y0(M), e1z0(M);
            for (int m = 0; m < M; ++m) { e1x0[m] = cur_fr[m].e1x; e1y0[m] = cur_fr[m].e1y; e1z0[m] = cur_fr[m].e1z; }
            std::vector<double> ring(static_cast<size_t>(M) * W_AVG, 1.0);
            std::vector<double> rsum(M, static_cast<double>(W_AVG));
            int rpos = 0;
            int next_ck = 1;
            for (long step = 1; step <= max_steps; ++step) {
                md.step(rng, true);
                bool is_ck = (next_ck < n_ck && step == ckpt_steps[next_ck]);
                bool is_fine = ((step % FINE_STRIDE) == 0);
                if (is_fine) {
                    const double* pux = md.sys.ux.data();
                    const double* puy = md.sys.uy.data();
                    const double* puz = md.sys.uz.data();
                    for (int m = 0; m < M; ++m) {
                        int ia = abc[m][0], ib = abc[m][1], ic_a = abc[m][2];
                        double cx = (pux[ia] + pux[ib] + pux[ic_a]) * (1.0 / 3.0);
                        double cy = (puy[ia] + puy[ib] + puy[ic_a]) * (1.0 / 3.0);
                        double cz = (puz[ia] + puz[ib] + puz[ic_a]) * (1.0 / 3.0);
                        double vx = pux[ib] - cx, vy = puy[ib] - cy, vz = puz[ib] - cz;
                        double invn = 1.0 / std::sqrt(vx*vx + vy*vy + vz*vz);
                        double d = (vx*e1x0[m] + vy*e1y0[m] + vz*e1z0[m]) * invn;
                        double p2 = 0.5 * (3.0 * d * d - 1.0);
                        if (p2 < 0.50 && t_raw_step[static_cast<size_t>(k) * M + m] == INF_STEP)
                            t_raw_step[static_cast<size_t>(k) * M + m] = step;
                        double& slot = ring[static_cast<size_t>(m) * W_AVG + rpos];
                        rsum[m] += p2 - slot;
                        slot = p2;
                        if (rsum[m] < 0.50 * W_AVG && t_pers_step[static_cast<size_t>(k) * M + m] == INF_STEP)
                            t_pers_step[static_cast<size_t>(k) * M + m] = step;
                    }
                    rpos++;
                    if (rpos == W_AVG) rpos = 0;
                }
                if (is_ck) {
                    md.sys.compute_frames(abc, cur_fr);
                    int l_idx = ck_to_log[next_ck];
                    for (int m = 0; m < M; ++m) {
                        fr_at(k, next_ck, m) = cur_fr[m];
                        double d = e1x0[m]*cur_fr[m].e1x + e1y0[m]*cur_fr[m].e1y + e1z0[m]*cur_fr[m].e1z;
                        double p2 = 0.5 * (3.0 * d * d - 1.0);
                        if (p2 < 0.50 && t_raw_step[static_cast<size_t>(k) * M + m] == INF_STEP)
                            t_raw_step[static_cast<size_t>(k) * M + m] = step;
                        if (l_idx >= 0) {
                            double p2a = rsum[m] / static_cast<double>(W_AVG);
                            p2_avg_log[(static_cast<size_t>(k) * n_log + l_idx) * M + m] = p2a;
                            if (p2a < 0.50 && t_pers_step[static_cast<size_t>(k) * M + m] == INF_STEP)
                                t_pers_step[static_cast<size_t>(k) * M + m] = step;
                        }
                    }
                    next_ck++;
                }
            }
        }

        // --- PART A: Symmetric Chacko same-structure facilitation (also evaluate K/2 on primary channel for K-convergence!) ---
        std::vector<std::pair<int,int>> ch_pairs = {{0,0},{1,1},{2,2},{3,3},{4,4},{4,0},{0,4}};
        for (int d = 0; d < n_dt; ++d) {
            int c0 = 0, c1 = ck_dt1[d], c2 = ck_dt2[d];
            std::vector<uint8_t> J0(NCH * M * K, 0), J1(NCH * M * K, 0);
            auto j0_at = [&](int ch, int m, int k) -> uint8_t& { return J0[(ch * M + m) * K + k]; };
            auto j1_at = [&](int ch, int m, int k) -> uint8_t& { return J1[(ch * M + m) * K + k]; };
            for (int k = 0; k < K; ++k) {
                for (int m = 0; m < M; ++m) {
                    const MolFrame& f0 = fr_at(k, c0, m);
                    const MolFrame& f1 = fr_at(k, c1, m);
                    const MolFrame& f2 = fr_at(k, c2, m);
                    double p2_0 = p2_dot(f0, f1), p2_1 = p2_dot(f1, f2);
                    double s3_0 = so3_angle(f0, f1), s3_1 = so3_angle(f1, f2);
                    double r2_0 = cm_dist2(f0, f1), r2_1 = cm_dist2(f1, f2);
                    j0_at(0, m, k) = (p2_0 < 0.50); j1_at(0, m, k) = (p2_1 < 0.50);
                    j0_at(1, m, k) = (p2_0 < 0.30); j1_at(1, m, k) = (p2_1 < 0.30);
                    j0_at(2, m, k) = (p2_0 < 0.65); j1_at(2, m, k) = (p2_1 < 0.65);
                    j0_at(3, m, k) = (s3_0 > 0.85); j1_at(3, m, k) = (s3_1 > 0.85);
                    j0_at(4, m, k) = (r2_0 > 0.2025); j1_at(4, m, k) = (r2_1 > 0.2025);
                }
            }

            auto eval_channel = [&](int cs, int cd, int K_use, bool do_dir) {
                struct BinAcc {
                    long np = 0, chacko_n = 0;
                    double psrc = 0, pdst = 0, cov = 0, nullv = 0, dr_num = 0, dr_den = 0, chacko_sum = 0;
                    double pin_num = 0, pin_den = 0, pnear_num = 0, pnear_den = 0, ent_num = 0, ent_den = 0;
                };
                std::vector<BinAcc> acc(NR);
                struct DirAcc { long np = 0; double cov = 0, nullv = 0, dr_num = 0, dr_den = 0; };
                std::vector<DirAcc> dir_u(4), dir_n(4);

                for (size_t q = 0; q < p_i.size(); ++q) {
                    int i = p_i[q], j = p_j[q], rb = p_rbin[q];
                    const uint8_t* i0 = &J0[(cs * M + i) * K];
                    const uint8_t* j0 = &J0[(cd * M + j) * K];
                    const uint8_t* j1 = &J1[(cd * M + j) * K];
                    int n_notj0 = 0, n_i0_notj0 = 0, n_j1_notj0 = 0, n_both_notj0 = 0;
                    int n_i0_j0 = 0, n_i0_j0_j1 = 0, n_i0_tot = 0, n_j0_tot = 0, n_i0j0_tot = 0;
                    for (int k = 0; k < K_use; ++k) {
                        int a = i0[k], b = j0[k], c = j1[k];
                        n_i0_tot += a; n_j0_tot += b; n_i0j0_tot += (a & b);
                        if (!b) {
                            n_notj0++; n_i0_notj0 += a; n_j1_notj0 += c; n_both_notj0 += (a & c);
                        } else if (a) {
                            n_i0_j0++; n_i0_j0_j1 += c;
                        }
                    }
                    auto& B = acc[rb];
                    B.np++;
                    B.psrc += static_cast<double>(n_i0_tot) / K_use;
                    B.pdst += static_cast<double>(n_j1_notj0) / std::max(1, n_notj0);
                    double ent_null = (static_cast<double>(n_i0_tot) * n_j0_tot) / K_use;
                    double ent_cov = (static_cast<double>(K_use) / (K_use - 1)) * (n_i0j0_tot - ent_null);
                    B.ent_num += ent_null + ent_cov; B.ent_den += ent_null;
                    if (n_notj0 >= 2) {
                        double S = static_cast<double>(n_notj0);
                        double p_i = n_i0_notj0 / S, p_j = n_j1_notj0 / S, p_ij = n_both_notj0 / S;
                        double c_unb = (S / (S - 1.0)) * (p_ij - p_i * p_j);
                        double n_val = p_i * p_j;
                        B.cov += c_unb; B.nullv += n_val;
                        if (n_i0_notj0 > 0 && n_i0_notj0 < n_notj0) {
                            double p_cond = static_cast<double>(n_both_notj0) / n_i0_notj0;
                            double p_ctrl = static_cast<double>(n_j1_notj0 - n_both_notj0) / (n_notj0 - n_i0_notj0);
                            double w_dr = p_i * (1.0 - p_i);
                            B.dr_num += w_dr * (p_cond - p_ctrl); B.dr_den += w_dr;
                        }
                        if (n_i0_notj0 > 0 && n_j1_notj0 > 0) {
                            B.chacko_sum += (static_cast<double>(n_both_notj0) / n_i0_notj0) / p_j;
                            B.chacko_n++;
                        }
                        if (n_i0_j0 > 0 && n_i0_notj0 > 0) {
                            B.pin_num += static_cast<double>(n_i0_j0_j1) / n_i0_j0; B.pin_den += 1.0;
                            B.pnear_num += static_cast<double>(n_both_notj0) / n_i0_notj0; B.pnear_den += 1.0;
                        }
                        if (do_dir && rb <= 1) {
                            int bu = std::min(3, static_cast<int>(p_cos2_u[q] * 4.0));
                            int bn = std::min(3, static_cast<int>(p_cos2_n[q] * 4.0));
                            dir_u[bu].np++; dir_u[bu].cov += c_unb; dir_u[bu].nullv += n_val;
                            dir_n[bn].np++; dir_n[bn].cov += c_unb; dir_n[bn].nullv += n_val;
                            if (n_i0_notj0 > 0 && n_i0_notj0 < n_notj0) {
                                double p_cond = static_cast<double>(n_both_notj0) / n_i0_notj0;
                                double p_ctrl = static_cast<double>(n_j1_notj0 - n_both_notj0) / (n_notj0 - n_i0_notj0);
                                double w_dr = p_i * (1.0 - p_i);
                                dir_u[bu].dr_num += w_dr * (p_cond - p_ctrl); dir_u[bu].dr_den += w_dr;
                                dir_n[bn].dr_num += w_dr * (p_cond - p_ctrl); dir_n[bn].dr_den += w_dr;
                            }
                        }
                    }
                }
                for (int rb = 0; rb < NR; ++rb) {
                    const auto& B = acc[rb];
                    double phi = (B.nullv > 1e-12) ? (1.0 + B.cov / B.nullv) : 1.0;
                    double dr = (B.dr_den > 1e-12) ? (B.dr_num / B.dr_den) : 0.0;
                    double cphi = (B.chacko_n > 0) ? (B.chacko_sum / B.chacko_n) : 0.0;
                    f_fac << ic << "," << K_use << "," << dt_list[d] << "," << cs << "," << cd << "," << rb << ","
                          << r_edges[rb] << "," << r_edges[rb+1] << "," << B.np << ","
                          << (B.np > 0 ? B.psrc / B.np : 0.0) << "," << (B.np > 0 ? B.pdst / B.np : 0.0) << ","
                          << B.cov << "," << B.nullv << "," << phi << "," << dr << ","
                          << cphi << "," << B.chacko_n << ","
                          << B.pin_num << "," << B.pin_den << "," << B.pnear_num << "," << B.pnear_den << ","
                          << B.ent_num << "," << B.ent_den << "\n";
                }
                if (do_dir) {
                    for (int b = 0; b < 4; ++b) {
                        double pu = (dir_u[b].nullv > 1e-12) ? (1.0 + dir_u[b].cov / dir_u[b].nullv) : 1.0;
                        double dru = (dir_u[b].dr_den > 1e-12) ? (dir_u[b].dr_num / dir_u[b].dr_den) : 0.0;
                        f_dir << ic << "," << dt_list[d] << ",uB," << b << "," << dir_u[b].np << ","
                              << dir_u[b].cov << "," << dir_u[b].nullv << "," << pu << "," << dru << "\n";
                        double pn = (dir_n[b].nullv > 1e-12) ? (1.0 + dir_n[b].cov / dir_n[b].nullv) : 1.0;
                        double drn = (dir_n[b].dr_den > 1e-12) ? (dir_n[b].dr_num / dir_n[b].dr_den) : 0.0;
                        f_dir << ic << "," << dt_list[d] << ",normal," << b << "," << dir_n[b].np << ","
                              << dir_n[b].cov << "," << dir_n[b].nullv << "," << pn << "," << drn << "\n";
                    }
                }
            };

            for (auto [cs, cd] : ch_pairs) eval_channel(cs, cd, K, (cs == 0 && cd == 0));
            if (K >= 32) eval_channel(0, 0, K / 2, false); // built-in K-convergence check!
        }

        // --- PART A2: Time-resolved propagation (fixed trigger I0=[0, dt0_tr], response I1=[dt0_tr, dt0_tr+tlag]) ---
        if (n_tl > 0) {
            std::vector<uint8_t> T0(M * K, 0);
            for (int k = 0; k < K; ++k)
                for (int m = 0; m < M; ++m)
                    T0[m * K + k] = (p2_dot(fr_at(k, 0, m), fr_at(k, ck_dt0, m)) < 0.50);
            for (int l = 0; l < n_tl; ++l) {
                std::vector<uint8_t> T1(M * K, 0);
                for (int k = 0; k < K; ++k)
                    for (int m = 0; m < M; ++m)
                        T1[m * K + k] = (p2_dot(fr_at(k, ck_dt0, m), fr_at(k, ck_tl[l], m)) < 0.50);
                struct TrAcc { long np = 0; double cov = 0, nullv = 0, drn = 0, drd = 0, pcn = 0, pcd = 0, p0n = 0, p0d = 0; };
                std::vector<TrAcc> ta(NR);
                for (size_t q = 0; q < p_i.size(); ++q) {
                    int i = p_i[q], j = p_j[q], rb = p_rbin[q];
                    const uint8_t* i0 = &T0[i * K];
                    const uint8_t* j0 = &T0[j * K];
                    const uint8_t* j1 = &T1[j * K];
                    int n_notj0 = 0, n_i0 = 0, n_j1 = 0, n_both = 0;
                    for (int k = 0; k < K; ++k) if (!j0[k]) {
                        n_notj0++; n_i0 += i0[k]; n_j1 += j1[k]; n_both += (i0[k] & j1[k]);
                    }
                    auto& B = ta[rb]; B.np++;
                    if (n_notj0 >= 2) {
                        double S = static_cast<double>(n_notj0);
                        double p_i = n_i0 / S, p_j = n_j1 / S, p_ij = n_both / S;
                        B.cov += (S / (S - 1.0)) * (p_ij - p_i * p_j);
                        B.nullv += p_i * p_j;
                        if (n_i0 > 0 && n_i0 < n_notj0) {
                            double pc = static_cast<double>(n_both) / n_i0;
                            double p0 = static_cast<double>(n_j1 - n_both) / (n_notj0 - n_i0);
                            double w = p_i * (1.0 - p_i);
                            B.drn += w * (pc - p0); B.drd += w;
                            B.pcn += w * pc; B.pcd += w;
                            B.p0n += w * p0; B.p0d += w;
                        }
                    }
                }
                for (int rb = 0; rb < NR; ++rb) {
                    const auto& B = ta[rb];
                    double phi = (B.nullv > 1e-12) ? (1.0 + B.cov / B.nullv) : 1.0;
                    double dr = (B.drd > 1e-12) ? (B.drn / B.drd) : 0.0;
                    f_tr << ic << "," << dt0_tr << "," << tlag_list[l] << "," << rb << ","
                         << r_edges[rb] << "," << r_edges[rb+1] << "," << B.np << ","
                         << B.cov << "," << B.nullv << "," << phi << "," << dr << ","
                         << B.pcn << "," << B.pcd << "," << B.p0n << "," << B.p0d << "\n";
                }
            }
        }

        // --- PART B: 3-Way Propensity-Controlled Wing / Early-Mobility Decomposition ---
        std::vector<int> first_l(K * M, n_log + 1);
        std::vector<double> p2_log(K * n_log * M, 1.0);
        std::vector<double> c2_t(n_log, 0.0), c1_t(n_log, 0.0), fm_t(n_log, 0.0), fm_s3(n_log, 0.0), fm_tr(n_log, 0.0);
        for (int k = 0; k < K; ++k) {
            for (int l = 0; l < n_log; ++l) {
                int ck = ck_log[l];
                for (int m = 0; m < M; ++m) {
                    const MolFrame& f0 = fr_at(k, 0, m);
                    const MolFrame& fl = fr_at(k, ck, m);
                    double dot = f0.e1x*fl.e1x + f0.e1y*fl.e1y + f0.e1z*fl.e1z;
                    double p2 = 0.5 * (3.0 * dot * dot - 1.0);
                    p2_log[(k * n_log + l) * M + m] = p2;
                    c2_t[l] += p2; c1_t[l] += dot;
                    if (p2 < 0.50) {
                        fm_t[l] += 1.0;
                        if (first_l[k * M + m] > l) first_l[k * M + m] = l;
                    }
                    if (so3_angle(f0, fl) > 0.85) fm_s3[l] += 1.0;
                    if (cm_dist2(f0, fl) > 0.2025) fm_tr[l] += 1.0;
                }
            }
        }

        const int NSHUF = 100;
        RNG rng_sh(777001ULL + ic);
        std::vector<int> perm(NSHUF * M * K);
        for (int s = 0; s < NSHUF; ++s) {
            for (int m = 0; m < M; ++m) {
                int* pm = &perm[(s * M + m) * K];
                for (int k = 0; k < K; ++k) pm[k] = k;
                for (int k = K - 1; k > 0; --k) std::swap(pm[k], pm[rng_sh.randint(k + 1)]);
            }
        }

        for (int l = 0; l < n_log; ++l) {
            double norm = 1.0 / (K * M);
            double fsq18=0, fsq18s=0, fcj18=0, fcj18s=0, fan18=0, fan18s=0;
            double fsq23=0, fsq23s=0, fcj23=0, fcj23s=0, fan23=0, fan23s=0;
            double dc2t=0, dc2_sq18=0, dc2_sq18s=0, dc2_cj18=0, dc2_cj18s=0, dc2_an18=0, dc2_an18s=0, dc2_an23=0, dc2_an23s=0;

            for (int k = 0; k < K; ++k) {
                for (int m = 0; m < M; ++m) {
                    double p2 = p2_log[(k * n_log + l) * M + m];
                    double contrib = 1.0 - p2;
                    dc2t += contrib;
                    if (p2 >= 0.50) continue;
                    int lm = first_l[k * M + m];
                    bool seq18 = false, coj18 = false, seq23 = false, coj23 = false;
                    for (int nb : nbr18[m]) {
                        int ln = first_l[k * M + nb];
                        if (ln < lm) seq18 = true;
                        else if (ln == lm) coj18 = true;
                    }
                    for (int nb : nbr23[m]) {
                        int ln = first_l[k * M + nb];
                        if (ln < lm) seq23 = true;
                        else if (ln == lm) coj23 = true;
                    }
                    bool cj18_only = (!seq18 && coj18), any18 = (seq18 || coj18);
                    bool cj23_only = (!seq23 && coj23), any23 = (seq23 || coj23);
                    if (seq18)     { fsq18 += 1.0; dc2_sq18 += contrib; }
                    if (cj18_only) { fcj18 += 1.0; dc2_cj18 += contrib; }
                    if (any18)     { fan18 += 1.0; dc2_an18 += contrib; }
                    if (seq23)     { fsq23 += 1.0; }
                    if (cj23_only) { fcj23 += 1.0; }
                    if (any23)     { fan23 += 1.0; dc2_an23 += contrib; }

                    int csq18=0, ccj18=0, can18=0, csq23=0, ccj23=0, can23=0;
                    for (int s = 0; s < NSHUF; ++s) {
                        bool s18=false, j18=false, s23=false, j23=false;
                        for (int nb : nbr18[m]) {
                            int ln = first_l[perm[(s * M + nb) * K + k] * M + nb];
                            if (ln < lm) s18 = true; else if (ln == lm) j18 = true;
                        }
                        for (int nb : nbr23[m]) {
                            int ln = first_l[perm[(s * M + nb) * K + k] * M + nb];
                            if (ln < lm) s23 = true; else if (ln == lm) j23 = true;
                        }
                        if (s18) csq18++; else if (j18) ccj18++;
                        if (s18 || j18) can18++;
                        if (s23) csq23++; else if (j23) ccj23++;
                        if (s23 || j23) can23++;
                    }
                    double qsq18 = csq18 / (double)NSHUF, qcj18 = ccj18 / (double)NSHUF, qan18 = can18 / (double)NSHUF;
                    double qsq23 = csq23 / (double)NSHUF, qcj23 = ccj23 / (double)NSHUF, qan23 = can23 / (double)NSHUF;
                    fsq18s += qsq18; fcj18s += qcj18; fan18s += qan18;
                    fsq23s += qsq23; fcj23s += qcj23; fan23s += qan23;
                    dc2_sq18s += qsq18 * contrib; dc2_cj18s += qcj18 * contrib;
                    dc2_an18s += qan18 * contrib; dc2_an23s += qan23 * contrib;
                }
            }
            f_wing << ic << "," << log_times[l] << "," << (c2_t[l]*norm) << "," << (c1_t[l]*norm) << ","
                   << (fm_t[l]*norm) << "," << (fm_s3[l]*norm) << "," << (fm_tr[l]*norm) << ","
                   << (fsq18*norm) << "," << (fsq18s*norm) << "," << (fcj18*norm) << "," << (fcj18s*norm) << ","
                   << (fan18*norm) << "," << (fan18s*norm) << ","
                   << (fsq23*norm) << "," << (fsq23s*norm) << "," << (fcj23*norm) << "," << (fcj23s*norm) << ","
                   << (fan23*norm) << "," << (fan23s*norm) << ","
                   << (dc2t*norm) << "," << (dc2_sq18*norm) << "," << (dc2_sq18s*norm) << ","
                   << (dc2_cj18*norm) << "," << (dc2_cj18s*norm) << ","
                   << (dc2_an18*norm) << "," << (dc2_an18s*norm) << ","
                   << (dc2_an23*norm) << "," << (dc2_an23s*norm) << "\n";
        }

        // --- PART C: Fine-Resolution Ordered Shuffle & Clean Event-Time Survival-Hazard Decomposition ---
        {
            const double norm = 1.0 / (K * M);
            const double haz_deltas[5] = {0.0, 0.5, 1.0, 2.0, 4.0};
            long haz_dsteps[5];
            for (int d = 0; d < 5; ++d) haz_dsteps[d] = static_cast<long>(std::llround(haz_deltas[d] / dt_out));

            const double hr_deltas[7] = {0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0};
            long hr_dsteps[7];
            for (int d = 0; d < 7; ++d) hr_dsteps[d] = static_cast<long>(std::llround(hr_deltas[d] / dt_out));

            const int NLAG = 7;
            const double lag_edges[NLAG + 1] = {0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 1e9};

            auto run_part_c = [&](const std::string& mode_name, const std::vector<long>& T_arr,
                                  const std::vector<double>& P2_obs, bool inst_mob,
                                  const std::string& sh_name, const std::vector<std::vector<int>>& nbrs) {
                // Clean event-time 3-way survival-hazard partition:
                //   clean_none  : no neighbor jumped strictly before tb (all tn >= tb) -> clean baseline h0
                //   has_short   : at least one neighbor jumped in (tb - ds, tb) -> short-lag entrained
                //   clean_delay : no neighbor jumped in (tb - ds, tb) AND >=1 jumped at tn <= tb - ds -> delayed sequential
                // Notice: df_delay(d) + df_short(d) == df_total(d=0) identically, and co-jumps in (0, d)
                // never contaminate either clean_delay or clean_none!
                std::vector<std::array<double, 5>> df_haz(n_log, {0,0,0,0,0});
                std::vector<std::array<double, 5>> dc2_haz(n_log, {0,0,0,0,0});
                std::array<double, 7> hr_num = {0,0,0,0,0,0,0};
                std::array<double, 7> hr_den = {0,0,0,0,0,0,0};
                std::array<double, 7> hr_df  = {0,0,0,0,0,0,0};
                double f_tot_end = 0.0;

                std::vector<long> log_steps(n_log);
                for (int l = 0; l < n_log; ++l) log_steps[l] = ckpt_steps[ck_log[l]];

                for (int m = 0; m < M; ++m) {
                    if (nbrs[m].empty()) continue;
                    std::vector<long> evs;
                    evs.reserve(K);
                    for (int k = 0; k < K; ++k) {
                        long tm = T_arr[static_cast<size_t>(k) * M + m];
                        if (tm <= max_steps) evs.push_back(tm);
                    }
                    if (evs.empty()) continue;
                    std::sort(evs.begin(), evs.end());
                    evs.erase(std::unique(evs.begin(), evs.end()), evs.end());

                    for (long tb : evs) {
                        int S = 0;
                        int risk_k[256];
                        // For each trajectory in risk set, record the MOST RECENT strictly-earlier neighbor jump step
                        // (max_{nb : tn < tb} tn; -1 if no neighbor jumped strictly before tb).
                        // Note: clean_none <=> latest_prior == -1;
                        //       has_short  <=> latest_prior > tb - ds;
                        //       clean_delay<=> latest_prior != -1 && latest_prior <= tb - ds !
                        long latest_prior_arr[256];
                        int n0 = 0;
                        for (int k = 0; k < K; ++k) {
                            if (T_arr[static_cast<size_t>(k) * M + m] >= tb) {
                                risk_k[S] = k;
                                long lp = -1;
                                for (int nb : nbrs[m]) {
                                    long tn = T_arr[static_cast<size_t>(k) * M + nb];
                                    if (tn < tb && tn > lp) lp = tn;
                                }
                                latest_prior_arr[S] = lp;
                                if (lp == -1) n0++;
                                S++;
                            }
                        }
                        if (S < 2 || n0 == 0 || n0 == S) continue;
                        double inv_n0 = 1.0 / static_cast<double>(n0);

                        // Clean baseline y0 at tmax for hazard ratios
                        double y0_end = 0.0;
                        for (int r = 0; r < S; ++r) {
                            if (latest_prior_arr[r] != -1) continue;
                            int k = risk_k[r];
                            bool ev = (T_arr[static_cast<size_t>(k) * M + m] == tb);
                            if (ev && inst_mob) ev = (P2_obs[(static_cast<size_t>(k) * n_log + (n_log - 1)) * M + m] < 0.50);
                            if (ev) y0_end += 1.0;
                        }
                        double h0_end = y0_end * inv_n0;

                        for (int d = 0; d < 7; ++d) {
                            long ds = hr_dsteps[d];
                            int nd = 0;
                            double yd = 0.0;
                            for (int r = 0; r < S; ++r) {
                                long lp = latest_prior_arr[r];
                                if (lp == -1) continue;
                                if (ds > 0 && lp > tb - ds) continue;
                                nd++;
                                int k = risk_k[r];
                                bool ev = (T_arr[static_cast<size_t>(k) * M + m] == tb);
                                if (ev && inst_mob) ev = (P2_obs[(static_cast<size_t>(k) * n_log + (n_log - 1)) * M + m] < 0.50);
                                if (ev) yd += 1.0;
                            }
                            if (nd > 0) {
                                hr_num[d] += yd;
                                hr_den[d] += nd * h0_end;
                                hr_df[d]  += (yd - nd * h0_end) * norm;
                            }
                        }

                        // Time-resolved survival-hazard across log_times for 5 lag buffers
                        if (!inst_mob) {
                            double y0 = 0.0;
                            for (int r = 0; r < S; ++r) {
                                if (latest_prior_arr[r] == -1 && T_arr[static_cast<size_t>(risk_k[r]) * M + m] == tb) y0 += 1.0;
                            }
                            double h0 = y0 * inv_n0;
                            for (int d = 0; d < 5; ++d) {
                                long ds = haz_dsteps[d];
                                int nd = 0; double yd = 0.0;
                                for (int r = 0; r < S; ++r) {
                                    long lp = latest_prior_arr[r];
                                    if (lp == -1 || (ds > 0 && lp > tb - ds)) continue;
                                    nd++;
                                    if (T_arr[static_cast<size_t>(risk_k[r]) * M + m] == tb) yd += 1.0;
                                }
                                if (nd > 0) {
                                    double dp = (yd - nd * h0) * norm;
                                    for (int l = 0; l < n_log; ++l) if (tb <= log_steps[l]) df_haz[l][d] += dp;
                                }
                            }
                        } else {
                            for (int l = 0; l < n_log; ++l) {
                                if (tb > log_steps[l]) continue;
                                double y0 = 0.0, w0 = 0.0;
                                for (int r = 0; r < S; ++r) {
                                    if (latest_prior_arr[r] != -1) continue;
                                    int k = risk_k[r];
                                    if (T_arr[static_cast<size_t>(k) * M + m] == tb) {
                                        double p2o = P2_obs[(static_cast<size_t>(k) * n_log + l) * M + m];
                                        if (p2o < 0.50) {
                                            y0 += 1.0;
                                            w0 += 1.0 - p2_log[(static_cast<size_t>(k) * n_log + l) * M + m];
                                        }
                                    }
                                }
                                double h0 = y0 * inv_n0, hw0 = w0 * inv_n0;
                                for (int d = 0; d < 5; ++d) {
                                    long ds = haz_dsteps[d];
                                    int nd = 0; double yd = 0.0, wd = 0.0;
                                    for (int r = 0; r < S; ++r) {
                                        long lp = latest_prior_arr[r];
                                        if (lp == -1 || (ds > 0 && lp > tb - ds)) continue;
                                        nd++;
                                        int k = risk_k[r];
                                        if (T_arr[static_cast<size_t>(k) * M + m] == tb) {
                                            double p2o = P2_obs[(static_cast<size_t>(k) * n_log + l) * M + m];
                                            if (p2o < 0.50) {
                                                yd += 1.0;
                                                wd += 1.0 - p2_log[(static_cast<size_t>(k) * n_log + l) * M + m];
                                            }
                                        }
                                    }
                                    if (nd > 0) {
                                        df_haz[l][d]  += (yd - nd * h0) * norm;
                                        dc2_haz[l][d] += (wd - nd * hw0) * norm;
                                    }
                                }
                            }
                        }
                    }
                }

                // Fine ordered shuffle across log_times + lag histogram at tmax
                std::array<double, NLAG> h_min_r = {}, h_min_s = {}, h_ear_r = {}, h_ear_s = {};
                for (int l = 0; l < n_log; ++l) {
                    long sl = log_steps[l];
                    double ftot = 0, dc2t = 0, ford_r = 0, ford_s = 0, ftie_r = 0, ftie_s = 0, dc2o_r = 0, dc2o_s = 0;
                    for (int k = 0; k < K; ++k) {
                        for (int m = 0; m < M; ++m) {
                            double p2 = p2_log[(static_cast<size_t>(k) * n_log + l) * M + m];
                            double p2o = P2_obs[(static_cast<size_t>(k) * n_log + l) * M + m];
                            double contrib = 1.0 - p2;
                            dc2t += contrib;
                            long tm = T_arr[static_cast<size_t>(k) * M + m];
                            bool active = inst_mob ? (p2o < 0.50) : (tm <= sl);
                            if (!active) continue;
                            ftot += 1.0;

                            long earliest = INF_STEP, latest_prior = -1;
                            bool has_tie = false;
                            for (int nb : nbrs[m]) {
                                long tn = T_arr[static_cast<size_t>(k) * M + nb];
                                if (tn < tm) {
                                    if (tn < earliest) earliest = tn;
                                    if (tn > latest_prior) latest_prior = tn;
                                } else if (tn == tm) {
                                    has_tie = true;
                                }
                            }
                            if (earliest < tm) {
                                ford_r += 1.0; dc2o_r += contrib;
                                if (l == n_log - 1) {
                                    double tau_ear = (tm - earliest) * dt_out;
                                    double tau_min = (tm - latest_prior) * dt_out;
                                    for (int b = 0; b < NLAG; ++b) {
                                        if (tau_ear >= lag_edges[b] && tau_ear < lag_edges[b+1]) { h_ear_r[b] += 1.0; break; }
                                    }
                                    for (int b = 0; b < NLAG; ++b) {
                                        if (tau_min >= lag_edges[b] && tau_min < lag_edges[b+1]) { h_min_r[b] += 1.0; break; }
                                    }
                                }
                            } else if (has_tie) {
                                ftie_r += 1.0;
                            }

                            int c_ord = 0, c_tie = 0;
                            for (int s = 0; s < NSHUF; ++s) {
                                long ear_s = INF_STEP, lat_s = -1;
                                bool tie_s = false;
                                for (int nb : nbrs[m]) {
                                    long tn = T_arr[static_cast<size_t>(perm[(s * M + nb) * K + k]) * M + nb];
                                    if (tn < tm) {
                                        if (tn < ear_s) ear_s = tn;
                                        if (tn > lat_s) lat_s = tn;
                                    } else if (tn == tm) {
                                        tie_s = true;
                                    }
                                }
                                if (ear_s < tm) {
                                    c_ord++;
                                    if (l == n_log - 1) {
                                        double tau_ear = (tm - ear_s) * dt_out;
                                        double tau_min = (tm - lat_s) * dt_out;
                                        for (int b = 0; b < NLAG; ++b) {
                                            if (tau_ear >= lag_edges[b] && tau_ear < lag_edges[b+1]) { h_ear_s[b] += 1.0 / NSHUF; break; }
                                        }
                                        for (int b = 0; b < NLAG; ++b) {
                                            if (tau_min >= lag_edges[b] && tau_min < lag_edges[b+1]) { h_min_s[b] += 1.0 / NSHUF; break; }
                                        }
                                    }
                                } else if (tie_s) {
                                    c_tie++;
                                }
                            }
                            double qo = c_ord / static_cast<double>(NSHUF);
                            double qt = c_tie / static_cast<double>(NSHUF);
                            ford_s += qo; ftie_s += qt; dc2o_s += qo * contrib;
                        }
                    }
                    if (l == n_log - 1) f_tot_end = ftot * norm;
                    f_ow << ic << "," << mode_name << "," << sh_name << "," << log_times[l] << ","
                         << (ftot*norm) << "," << (c2_t[l]*norm) << "," << (dc2t*norm) << ","
                         << (ford_r*norm) << "," << (ford_s*norm) << ","
                         << (ftie_r*norm) << "," << (ftie_s*norm) << ","
                         << (dc2o_r*norm) << "," << (dc2o_s*norm) << ","
                         << df_haz[l][0] << "," << df_haz[l][1] << "," << df_haz[l][2] << "," << df_haz[l][3] << "," << df_haz[l][4] << ","
                         << dc2_haz[l][0] << "," << dc2_haz[l][1] << "," << dc2_haz[l][2] << "," << dc2_haz[l][3] << "," << dc2_haz[l][4] << "\n";
                }

                for (int d = 0; d < 7; ++d) {
                    f_lh << ic << ",haz_ratio," << mode_name << "," << sh_name << ","
                         << hr_deltas[d] << "," << hr_deltas[d] << ","
                         << hr_num[d] << "," << hr_den[d] << "," << hr_df[d] << "," << f_tot_end << "\n";
                }
                for (int b = 0; b < NLAG; ++b) {
                    double hi = (b == NLAG - 1) ? tmax : lag_edges[b+1];
                    f_lh << ic << ",lag_hist," << mode_name << "," << sh_name << ","
                         << lag_edges[b] << "," << hi << ","
                         << (h_ear_r[b]*norm) << "," << (h_ear_s[b]*norm) << ","
                         << (h_min_r[b]*norm) << "," << (h_min_s[b]*norm) << "\n";
                }
            };

            run_part_c("raw_mob",  t_raw_step,  p2_log,     true,  "r18", nbr18);
            run_part_c("raw_mob",  t_raw_step,  p2_log,     true,  "r23", nbr23);
            run_part_c("pers_mob", t_pers_step, p2_avg_log, true,  "r18", nbr18);
            run_part_c("pers_mob", t_pers_step, p2_avg_log, true,  "r23", nbr23);
            run_part_c("raw_cum",  t_raw_step,  p2_log,     false, "r18", nbr18);
            run_part_c("pers_cum", t_pers_step, p2_avg_log, false, "r18", nbr18);
            run_part_c("pers_cum", t_pers_step, p2_avg_log, false, "r23", nbr23);
        }
        std::cout << "[ISO] T=" << T << " M=" << M << " parent " << (ic + 1) << "/" << n_ic
                  << " (K=" << K << ", tmax=" << tmax << ") done\n" << std::flush;
    }

    double rho_mol = M_ref / (L_ref * L_ref * L_ref);
    for (int b = 0; b < 60; ++b) {
        double r0 = b * 0.1, r1 = (b + 1) * 0.1;
        double dV = (4.0 / 3.0) * PI * (r1*r1*r1 - r0*r0*r0);
        f_gr << (0.5 * (r0 + r1)) << "," << (gr_hist[b] / (n_ic * M_ref * rho_mol * dV)) << "\n";
    }
}

// ============ MODE: INTERV (Controlled Interventional Rotational Green's Function) ============
// Usage: interv cfg_list T n_trig_per_cfg K tmax out_prefix
static void run_interv(const std::string& cfg_list, double T, int n_trig, int K, double tmax, const std::string& out_prefix) {
    std::vector<std::string> cfgs;
    { std::ifstream f(cfg_list); std::string s; while (std::getline(f, s)) if (!s.empty()) cfgs.push_back(s); }
    int n_ic = static_cast<int>(cfgs.size());
    const double dt_out = 0.004;
    const int n_in = 4;
    const double beta = 1.0 / T;

    std::vector<double> t_eval_all = {3.0, 8.0, 20.0, 40.0, 80.0, 150.0};
    std::vector<double> t_eval;
    for (double tv : t_eval_all) if (tv <= tmax + 1e-6) t_eval.push_back(tv);
    int nt = static_cast<int>(t_eval.size());
    std::vector<long> eval_steps(nt);
    for (int i = 0; i < nt; ++i) eval_steps[i] = static_cast<long>(std::llround(t_eval[i] / dt_out));
    long max_steps = eval_steps.back();

    const int NR = 7;
    const double r_edges[NR + 1] = {0.6, 1.3, 1.8, 2.3, 2.9, 3.6, 4.5, 6.0};

    std::ofstream fout(out_prefix + "_interv_by_trig.csv");
    fout << std::setprecision(8);
    fout << "parent,trig_idx,mol_i,dE_flip,t,rbin,r_lo,r_hi,n_mol,"
            "P_flip_rot,P_ctrl_rot,G_rot,P_flip_tr,P_ctrl_tr,G_tr,dC2_flip,dC2_ctrl\n";

    for (int ic = 0; ic < n_ic; ++ic) {
        System s0 = System::load_config(cfgs[ic]);
        int M = s0.M;
        s0.build_cells();
        RNG rng_sel(6660001ULL + 9973ULL * ic);

        struct Trig { int mol, pid; double dE; };
        std::vector<Trig> trigs;
        std::vector<bool> picked(M, false);
        int guard = 0;
        while (static_cast<int>(trigs.size()) < n_trig && guard < 200000) {
            guard++;
            int m = rng_sel.randint(M);
            if (picked[m]) continue;
            int pid = rng_sel.randint(3);
            bool ok;
            double dE = s0.eval_flip_dE(m, pid, ok);
            if (ok && (dE <= 0.0 || rng_sel.uniform() < std::exp(-beta * dE))) {
                picked[m] = true;
                trigs.push_back({m, pid, dE});
            }
        }

        std::vector<std::array<int, 3>> abc0;
        s0.get_abc_indices(abc0);
        std::vector<MolFrame> fr0_init;
        s0.compute_frames(abc0, fr0_init);

        std::vector<uint8_t> ctrl_rot(K * nt * M, 0), ctrl_tr(K * nt * M, 0);
        std::vector<double> ctrl_dc2(K * nt * M, 0.0);

        #pragma omp parallel for schedule(dynamic, 1)
        for (int k = 0; k < K; ++k) {
            RNG rng(424242ULL + 100003ULL * ic + 3571ULL * k);
            MDState md;
            md.init(s0, T, dt_out, n_in, rng, 1.0);
            std::vector<MolFrame> cur_fr;
            int idx = 0;
            for (long step = 1; step <= max_steps; ++step) {
                md.step(rng, true);
                if (idx < nt && step == eval_steps[idx]) {
                    md.sys.compute_frames(abc0, cur_fr);
                    for (int m = 0; m < M; ++m) {
                        double p2 = p2_dot(fr0_init[m], cur_fr[m]);
                        size_t pos = (static_cast<size_t>(k) * nt + idx) * M + m;
                        ctrl_rot[pos] = (p2 < 0.50);
                        ctrl_tr[pos] = (cm_dist2(fr0_init[m], cur_fr[m]) > 0.2025);
                        ctrl_dc2[pos] = 1.0 - p2;
                    }
                    idx++;
                }
            }
        }

        for (int ti_idx = 0; ti_idx < static_cast<int>(trigs.size()); ++ti_idx) {
            int mol_i = trigs[ti_idx].mol, pid = trigs[ti_idx].pid;
            System sf = s0;
            sf.apply_flip(mol_i, pid);
            std::vector<std::array<int, 3>> abcf;
            sf.get_abc_indices(abcf);
            std::vector<MolFrame> frf_init;
            sf.compute_frames(abcf, frf_init);

            std::vector<int> rbin_of(M, -1);
            for (int j = 0; j < M; ++j) {
                if (j == mol_i) continue;
                double dx = s0.min_img(fr0_init[j].cx - fr0_init[mol_i].cx);
                double dy = s0.min_img(fr0_init[j].cy - fr0_init[mol_i].cy);
                double dz = s0.min_img(fr0_init[j].cz - fr0_init[mol_i].cz);
                double r = std::sqrt(dx*dx + dy*dy + dz*dz);
                for (int b = 0; b < NR; ++b) if (r >= r_edges[b] && r < r_edges[b+1]) { rbin_of[j] = b; break; }
            }

            std::vector<uint8_t> flip_rot(K * nt * M, 0), flip_tr(K * nt * M, 0);
            std::vector<double> flip_dc2(K * nt * M, 0.0);

            #pragma omp parallel for schedule(dynamic, 1)
            for (int k = 0; k < K; ++k) {
                RNG rng(424242ULL + 100003ULL * ic + 3571ULL * k);
                MDState md;
                md.init(sf, T, dt_out, n_in, rng, 1.0);
                std::vector<MolFrame> cur_fr;
                int idx = 0;
                for (long step = 1; step <= max_steps; ++step) {
                    md.step(rng, true);
                    if (idx < nt && step == eval_steps[idx]) {
                        md.sys.compute_frames(abcf, cur_fr);
                        for (int m = 0; m < M; ++m) {
                            double p2 = p2_dot(frf_init[m], cur_fr[m]);
                            size_t pos = (static_cast<size_t>(k) * nt + idx) * M + m;
                            flip_rot[pos] = (p2 < 0.50);
                            flip_tr[pos] = (cm_dist2(frf_init[m], cur_fr[m]) > 0.2025);
                            flip_dc2[pos] = 1.0 - p2;
                        }
                        idx++;
                    }
                }
            }

            for (int idx = 0; idx < nt; ++idx) {
                for (int rb = 0; rb < NR; ++rb) {
                    int nm = 0;
                    double pf_r=0, pc_r=0, pf_t=0, pc_t=0, df_c=0, dc_c=0;
                    for (int j = 0; j < M; ++j) {
                        if (rbin_of[j] != rb) continue;
                        nm++;
                        for (int k = 0; k < K; ++k) {
                            size_t pos = (static_cast<size_t>(k) * nt + idx) * M + j;
                            pf_r += flip_rot[pos]; pc_r += ctrl_rot[pos];
                            pf_t += flip_tr[pos];  pc_t += ctrl_tr[pos];
                            df_c += flip_dc2[pos]; dc_c += ctrl_dc2[pos];
                        }
                    }
                    if (nm > 0) {
                        double inv = 1.0 / (nm * K);
                        pf_r *= inv; pc_r *= inv; pf_t *= inv; pc_t *= inv; df_c *= inv; dc_c *= inv;
                        fout << ic << "," << ti_idx << "," << mol_i << "," << trigs[ti_idx].dE << ","
                             << t_eval[idx] << "," << rb << "," << r_edges[rb] << "," << r_edges[rb+1] << "," << nm << ","
                             << pf_r << "," << pc_r << "," << (pf_r - pc_r) << ","
                             << pf_t << "," << pc_t << "," << (pf_t - pc_t) << ","
                             << df_c << "," << dc_c << "\n";
                    }
                }
            }
        }
        std::cout << "[INTERV] T=" << T << " parent " << (ic + 1) << "/" << n_ic
                  << " (" << trigs.size() << " flips x K=" << K << ") done\n" << std::flush;
    }
}

int main(int argc, char** argv) {
    if (argc < 2) { std::cerr << "Usage: sim_facil <test|equil_cascade|md|iso|interv> ...\n"; return 1; }
    std::string mode = argv[1];
    if (mode == "test") {
        run_tests();
    } else if (mode == "equil_cascade") {
        if (argc < 7) { std::cerr << "equil_cascade M n_chains out_dir prefix sched_file\n"; return 1; }
        run_equil_cascade(std::atoi(argv[2]), std::atoi(argv[3]), argv[4], argv[5], argv[6]);
    } else if (mode == "md") {
        if (argc < 7) { std::cerr << "md cfg_list T tmax n_rep out_file\n"; return 1; }
        run_md_val(argv[2], std::atof(argv[3]), std::atof(argv[4]), std::atoi(argv[5]), argv[6]);
    } else if (mode == "iso") {
        if (argc < 7) { std::cerr << "iso cfg_list T K tmax out_prefix\n"; return 1; }
        run_iso(argv[2], std::atof(argv[3]), std::atoi(argv[4]), std::atof(argv[5]), argv[6]);
    } else if (mode == "interv") {
        if (argc < 8) { std::cerr << "interv cfg_list T n_trig K tmax out_prefix\n"; return 1; }
        run_interv(argv[2], std::atof(argv[3]), std::atoi(argv[4]), std::atoi(argv[5]), std::atof(argv[6]), argv[7]);
    } else {
        std::cerr << "Unknown mode: " << mode << "\n"; return 1;
    }
    return 0;
}
