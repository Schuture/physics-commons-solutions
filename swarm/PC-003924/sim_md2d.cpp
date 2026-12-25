// Upgraded fast 2D Polydisperse Soft-Particle Hybrid Swap-MC + Physical MD
// Exact Scalliet, Guiselin, Berthier (PRX 2022) model with Verlet neighbor list + cell list rebuild.
// Measures: C_B(t), C_Psi6(t) (bond-orientational), chord length <ell>(t) at grid a = 0.5, 1.0, 2.0
// (and threshold 0.5, 0.7), <ell | ell>=2>, P(1), P(ell,t) histogram, and Gavazzoni l_c=<l^3>/<l^2>.
// Single-threaded, deterministic RNG.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <numeric>
#include <string>
#include <vector>

struct RNG {
    uint64_t s[2];
    explicit RNG(uint64_t seed) {
        uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        s[0] = z ^ (z >> 31);
        z = seed + 0x9e3779b97f4a7c15ULL * 2ULL;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        s[1] = z ^ (z >> 31);
    }
    inline uint64_t next() {
        uint64_t s1 = s[0], s0 = s[1];
        s[0] = s0;
        s1 ^= s1 << 23;
        s[1] = s1 ^ s0 ^ (s1 >> 18) ^ (s0 >> 5);
        return s[1] + s0;
    }
    inline double uniform() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    inline double normal() {
        double u1 = std::max(uniform(), 1e-300);
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(6.28318530717958647692 * uniform());
    }
};

static constexpr double ETA = 0.2;
static constexpr double XC = 1.25;
static constexpr double XC2 = XC * XC;
static constexpr double SKIN = 0.35;
static constexpr double SKIN_HALF2 = (0.5 * SKIN) * (0.5 * SKIN);
static double g_c0, g_c2, g_c4;

static inline void init_pot() {
    double xc2 = XC * XC;
    double xc12 = std::pow(XC, 12.0);
    g_c0 = -28.0 / xc12;
    g_c2 = 48.0 / (xc12 * xc2);
    g_c4 = -21.0 / (xc12 * xc2 * xc2);
}

static inline double sigma_ij_fn(double si, double sj) {
    return 0.5 * (si + sj) * (1.0 - ETA * std::fabs(si - sj));
}

struct Sim {
    int N;
    double L, invL, halfL, T, dt;
    int nc;
    double cell_size, inv_cell;
    std::vector<int> head, next_p;
    std::vector<double> x, y, vx, vy, fx, fy, sig;
    // Verlet list (undirected pairs i < j): flat CSR-like array of (j, sij, rc2)
    struct Pair { int j; double inv_s2; double rc2; };
    std::vector<int> v_off;
    std::vector<int> v_j;
    std::vector<double> v_is2, v_rc2;
    std::vector<double> x_ref, y_ref;
    int verlet_rebuilds = 0;
    double nh_xi = 0.0;
    RNG rng;

    Sim(int N_, double T_, double dt_, uint64_t seed)
        : N(N_), T(T_), dt(dt_), rng(seed) {
        init_pot();
        L = std::sqrt((double)N);
        invL = 1.0 / L;
        halfL = 0.5 * L;
        double smin0 = 0.73, smax0 = 1.62;
        double mean0 = 2.0 * smin0 * smax0 / (smin0 + smax0);
        double smin = smin0 / mean0, smax = smax0 / mean0;
        double max_cut = smax * XC + SKIN;
        nc = std::max(3, (int)std::floor(L / max_cut));
        cell_size = L / nc;
        inv_cell = 1.0 / cell_size;
        head.assign(nc * nc, -1);
        next_p.assign(N, -1);
        x.resize(N); y.resize(N);
        vx.assign(N, 0.0); vy.assign(N, 0.0);
        fx.assign(N, 0.0); fy.assign(N, 0.0);
        x_ref.assign(N, 0.0); y_ref.assign(N, 0.0);
        sig.resize(N);

        double inv_a2 = 1.0 / (smin * smin), inv_b2 = 1.0 / (smax * smax);
        for (int i = 0; i < N; ++i) {
            double u = (i + rng.uniform()) / N;
            sig[i] = 1.0 / std::sqrt(inv_a2 + u * (inv_b2 - inv_a2));
        }
        for (int i = N - 1; i > 0; --i) {
            int j = (int)(rng.next() % (uint64_t)(i + 1));
            std::swap(sig[i], sig[j]);
        }
        int side = (int)std::ceil(std::sqrt((double)N));
        double sp = L / side;
        for (int i = 0; i < N; ++i) {
            x[i] = ((i % side) + 0.5 + 0.1 * (rng.uniform() - 0.5)) * sp;
            y[i] = ((i / side) + 0.5 + 0.1 * (rng.uniform() - 0.5)) * sp;
            wrap(x[i]); wrap(y[i]);
        }
        build_cells();
        for (int s = 0; s < 500; ++s) {
            build_verlet();
            compute_forces_verlet();
            double maxf = 0.0;
            for (int i = 0; i < N; ++i) maxf = std::max(maxf, std::hypot(fx[i], fy[i]));
            if (maxf < 50.0 && s > 50) break;
            double sl = (maxf > 0.0) ? std::min(0.05, 0.05 / maxf) : 0.0;
            for (int i = 0; i < N; ++i) {
                x[i] += sl * fx[i]; y[i] += sl * fy[i];
                wrap(x[i]); wrap(y[i]);
            }
        }
        rescale_vel(T);
        build_verlet();
    }

    inline void wrap(double& a) const {
        a -= L * std::floor(a * invL);
        if (a >= L) a -= L;
        if (a < 0.0) a += L;
    }

    void build_cells() {
        std::fill(head.begin(), head.end(), -1);
        for (int i = 0; i < N; ++i) {
            int cx = (int)(x[i] * inv_cell); if (cx >= nc) cx = nc - 1; if (cx < 0) cx = 0;
            int cy = (int)(y[i] * inv_cell); if (cy >= nc) cy = nc - 1; if (cy < 0) cy = 0;
            int c = cy * nc + cx;
            next_p[i] = head[c];
            head[c] = i;
        }
    }

    void build_verlet() {
        build_cells();
        v_off.assign(N + 1, 0);
        v_j.clear(); v_is2.clear(); v_rc2.clear();
        std::vector<std::vector<int>> tmp_j(N);
        static const int dcx[4] = {1, -1, 0, 1};
        static const int dcy[4] = {0, 1, 1, 1};
        for (int cy = 0; cy < nc; ++cy) {
            for (int cx = 0; cx < nc; ++cx) {
                int c1 = cy * nc + cx;
                for (int i = head[c1]; i != -1; i = next_p[i]) {
                    double xi = x[i], yi = y[i], si = sig[i];
                    for (int j = next_p[i]; j != -1; j = next_p[j]) {
                        double dx = xi - x[j], dy = yi - y[j];
                        if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
                        if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
                        double rcut = XC * sigma_ij_fn(si, sig[j]) + SKIN;
                        if (dx * dx + dy * dy < rcut * rcut) {
                            if (i < j) tmp_j[i].push_back(j); else tmp_j[j].push_back(i);
                        }
                    }
                    for (int d = 0; d < 4; ++d) {
                        int ncx = cx + dcx[d]; if (ncx >= nc) ncx -= nc; else if (ncx < 0) ncx += nc;
                        int ncy = cy + dcy[d]; if (ncy >= nc) ncy -= nc;
                        for (int j = head[ncy * nc + ncx]; j != -1; j = next_p[j]) {
                            double dx = xi - x[j], dy = yi - y[j];
                            if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
                            if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
                            double rcut = XC * sigma_ij_fn(si, sig[j]) + SKIN;
                            if (dx * dx + dy * dy < rcut * rcut) {
                                if (i < j) tmp_j[i].push_back(j); else tmp_j[j].push_back(i);
                            }
                        }
                    }
                }
            }
        }
        for (int i = 0; i < N; ++i) {
            v_off[i] = (int)v_j.size();
            double si = sig[i];
            for (int j : tmp_j[i]) {
                double sij = sigma_ij_fn(si, sig[j]);
                v_j.push_back(j);
                v_is2.push_back(1.0 / (sij * sij));
                v_rc2.push_back(XC2 * sij * sij);
            }
        }
        v_off[N] = (int)v_j.size();
        x_ref = x; y_ref = y;
        verlet_rebuilds++;
    }

    inline bool need_rebuild() const {
        for (int i = 0; i < N; ++i) {
            double dx = x[i] - x_ref[i], dy = y[i] - y_ref[i];
            if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
            if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
            if (dx * dx + dy * dy > SKIN_HALF2) return true;
        }
        return false;
    }

    double compute_forces_verlet() {
        double* __restrict__ fxp = fx.data();
        double* __restrict__ fyp = fy.data();
        const double* __restrict__ xp = x.data();
        const double* __restrict__ yp = y.data();
        const int* __restrict__ off = v_off.data();
        const int* __restrict__ jp = v_j.data();
        const double* __restrict__ is2p = v_is2.data();
        const double* __restrict__ rc2p = v_rc2.data();
        std::fill(fxp, fxp + N, 0.0);
        std::fill(fyp, fyp + N, 0.0);
        double pe = 0.0;
        const double L_ = L, hL = halfL, c0 = g_c0, c2 = g_c2, c4 = g_c4;
        for (int i = 0; i < N; ++i) {
            double xi = xp[i], yi = yp[i];
            double fxi_acc = 0.0, fyi_acc = 0.0;
            int a = off[i], b = off[i + 1];
            for (int k = a; k < b; ++k) {
                int j = jp[k];
                double dx = xi - xp[j];
                double dy = yi - yp[j];
                if (dx > hL) dx -= L_; else if (dx < -hL) dx += L_;
                if (dy > hL) dy -= L_; else if (dy < -hL) dy += L_;
                double r2 = dx * dx + dy * dy;
                if (r2 < rc2p[k]) {
                    double inv_s2 = is2p[k];
                    double q2 = r2 * inv_s2;
                    if (q2 < 1e-6) q2 = 1e-6;
                    double inv_q2 = 1.0 / q2;
                    double inv_q6 = inv_q2 * inv_q2 * inv_q2;
                    double inv_q12 = inv_q6 * inv_q6;
                    pe += inv_q12 + c0 + c2 * q2 + c4 * q2 * q2;
                    double fij = (12.0 * inv_q12 * inv_q2 - 2.0 * c2 - 4.0 * c4 * q2) * inv_s2;
                    double dfx = fij * dx, dfy = fij * dy;
                    fxi_acc += dfx; fyi_acc += dfy;
                    fxp[j] -= dfx; fyp[j] -= dfy;
                }
            }
            fxp[i] += fxi_acc; fyp[i] += fyi_acc;
        }
        return pe;
    }

    // Brute-force cell-list energy for swap MC (always up to date after build_cells)
    double local_energy(int i, double si_test, int skip_id) const {
        double xi = x[i], yi = y[i];
        int cx0 = (int)(xi * inv_cell); if (cx0 >= nc) cx0 = nc - 1;
        int cy0 = (int)(yi * inv_cell); if (cy0 >= nc) cy0 = nc - 1;
        double e = 0.0;
        for (int dyc = -1; dyc <= 1; ++dyc) {
            int ncy = cy0 + dyc; if (ncy < 0) ncy += nc; else if (ncy >= nc) ncy -= nc;
            for (int dxc = -1; dxc <= 1; ++dxc) {
                int ncx = cx0 + dxc; if (ncx < 0) ncx += nc; else if (ncx >= nc) ncx -= nc;
                for (int j = head[ncy * nc + ncx]; j != -1; j = next_p[j]) {
                    if (j == i || j == skip_id) continue;
                    double dx = xi - x[j], dy = yi - y[j];
                    if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
                    if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
                    double sij = sigma_ij_fn(si_test, sig[j]);
                    double rc2 = XC2 * sij * sij;
                    double r2 = dx * dx + dy * dy;
                    if (r2 < rc2) {
                        double q2 = std::max(r2 / (sij * sij), 1e-6);
                        double iq2 = 1.0 / q2, iq6 = iq2 * iq2 * iq2;
                        e += iq6 * iq6 + g_c0 + g_c2 * q2 + g_c4 * q2 * q2;
                    }
                }
            }
        }
        return e;
    }

    int do_swaps(int n_attempts, double temp) {
        build_cells();
        int acc = 0;
        double beta = 1.0 / temp;
        for (int k = 0; k < n_attempts; ++k) {
            int i = (int)(rng.next() % (uint64_t)N);
            int j = (int)(rng.next() % (uint64_t)N);
            if (i == j) continue;
            double si = sig[i], sj = sig[j];
            if (std::fabs(si - sj) < 1e-12) continue;
            // Exclude mutual pair (i,j) whose interaction sigma_ij(si,sj) is strictly invariant under swap!
            double dE = (local_energy(i, sj, j) - local_energy(i, si, j))
                      + (local_energy(j, si, i) - local_energy(j, sj, i));
            if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
                sig[i] = sj; sig[j] = si;
                acc++;
            }
        }
        build_verlet();
        return acc;
    }

    void rescale_vel(double temp) {
        double mvx = 0, mvy = 0;
        for (int i = 0; i < N; ++i) { vx[i] = rng.normal(); vy[i] = rng.normal(); mvx += vx[i]; mvy += vy[i]; }
        mvx /= N; mvy /= N;
        double ke = 0;
        for (int i = 0; i < N; ++i) { vx[i] -= mvx; vy[i] -= mvy; ke += 0.5 * (vx[i] * vx[i] + vy[i] * vy[i]); }
        double sc = std::sqrt((N - 1) * temp / std::max(ke, 1e-12));
        for (int i = 0; i < N; ++i) { vx[i] *= sc; vy[i] *= sc; }
    }

    inline void step_nvt(double& pe, double tau_nh = 1.0) {
        const double hdt = 0.5 * dt;
        const double g = 2.0 * N;
        const double Q = g * T * tau_nh * tau_nh;
        double ke = 0.0;
        for (int i = 0; i < N; ++i) ke += vx[i] * vx[i] + vy[i] * vy[i];
        nh_xi += 0.5 * hdt * (ke - g * T) / Q;
        double s1 = std::exp(-hdt * nh_xi);
        for (int i = 0; i < N; ++i) {
            vx[i] = vx[i] * s1 + hdt * fx[i];
            vy[i] = vy[i] * s1 + hdt * fy[i];
            x[i] += dt * vx[i];
            y[i] += dt * vy[i];
            wrap(x[i]); wrap(y[i]);
        }
        if (need_rebuild()) build_verlet();
        pe = compute_forces_verlet();
        double s2 = std::exp(-hdt * nh_xi);
        ke = 0.0;
        for (int i = 0; i < N; ++i) {
            vx[i] = (vx[i] + hdt * fx[i]) * s2;
            vy[i] = (vy[i] + hdt * fy[i]) * s2;
            ke += vx[i] * vx[i] + vy[i] * vy[i];
        }
        nh_xi += 0.5 * hdt * (ke - g * T) / Q;
    }

    // Neighbor list for C_B^i(t) (r_ij / sigma_ij < 1.35)
    void get_neighbors(std::vector<std::vector<int>>& nbrs, double cut_ratio = 1.35) {
        build_cells();
        nbrs.assign(N, {});
        double cr2 = cut_ratio * cut_ratio;
        for (int i = 0; i < N; ++i) {
            double xi = x[i], yi = y[i], si = sig[i];
            int cx0 = (int)(xi * inv_cell); if (cx0 >= nc) cx0 = nc - 1;
            int cy0 = (int)(yi * inv_cell); if (cy0 >= nc) cy0 = nc - 1;
            for (int dyc = -1; dyc <= 1; ++dyc) {
                int ncy = cy0 + dyc; if (ncy < 0) ncy += nc; else if (ncy >= nc) ncy -= nc;
                for (int dxc = -1; dxc <= 1; ++dxc) {
                    int ncx = cx0 + dxc; if (ncx < 0) ncx += nc; else if (ncx >= nc) ncx -= nc;
                    for (int j = head[ncy * nc + ncx]; j != -1; j = next_p[j]) {
                        if (j == i) continue;
                        double dx = xi - x[j], dy = yi - y[j];
                        if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
                        if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
                        double sij = sigma_ij_fn(si, sig[j]);
                        if (dx * dx + dy * dy < cr2 * sij * sij) nbrs[i].push_back(j);
                    }
                }
            }
        }
    }

    double compute_cb(const std::vector<std::vector<int>>& nbr0, std::vector<double>& cbi, double cut_ratio = 1.35) const {
        cbi.assign(N, 1.0);
        double cr2 = cut_ratio * cut_ratio, sum = 0.0;
        for (int i = 0; i < N; ++i) {
            if (nbr0[i].empty()) { sum += 1.0; continue; }
            double xi = x[i], yi = y[i], si = sig[i];
            int kept = 0;
            for (int j : nbr0[i]) {
                double dx = xi - x[j], dy = yi - y[j];
                if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
                if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
                double sij = sigma_ij_fn(si, sig[j]);
                if (dx * dx + dy * dy < cr2 * sij * sij) kept++;
            }
            cbi[i] = (double)kept / (double)nbr0[i].size();
            sum += cbi[i];
        }
        return sum / N;
    }

    // Also compute Psi6(i) for hexatic bond-orientational correlation C_Psi(t)
    void compute_psi6(std::vector<double>& pr, std::vector<double>& pi, double cut_ratio = 1.35) {
        build_cells();
        pr.assign(N, 0.0); pi.assign(N, 0.0);
        double cr2 = cut_ratio * cut_ratio;
        for (int i = 0; i < N; ++i) {
            double xi = x[i], yi = y[i], si = sig[i];
            double sr = 0, sp = 0; int nb = 0;
            int cx0 = (int)(xi * inv_cell); if (cx0 >= nc) cx0 = nc - 1;
            int cy0 = (int)(yi * inv_cell); if (cy0 >= nc) cy0 = nc - 1;
            for (int dyc = -1; dyc <= 1; ++dyc) {
                int ncy = cy0 + dyc; if (ncy < 0) ncy += nc; else if (ncy >= nc) ncy -= nc;
                for (int dxc = -1; dxc <= 1; ++dxc) {
                    int ncx = cx0 + dxc; if (ncx < 0) ncx += nc; else if (ncx >= nc) ncx -= nc;
                    for (int j = head[ncy * nc + ncx]; j != -1; j = next_p[j]) {
                        if (j == i) continue;
                        double dx = x[j] - xi, dy = y[j] - yi;
                        if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
                        if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
                        double sij = sigma_ij_fn(si, sig[j]);
                        if (dx * dx + dy * dy < cr2 * sij * sij) {
                            double ang = 6.0 * std::atan2(dy, dx);
                            sr += std::cos(ang); sp += std::sin(ang); nb++;
                        }
                    }
                }
            }
            if (nb > 0) { pr[i] = sr / nb; pi[i] = sp / nb; }
        }
    }

    struct ChordStats {
        double sum_ell, cnt, sum_ge2, cnt_ge2, p1, phi_grid;
        double sum_ell_exp_num, sum_ell_exp_den; // pooled excess ell-2 for exact geometric MLE
    };
    ChordStats compute_chords(const std::vector<double>& cbi, double a_target, double thresh = 0.5, std::vector<int>* hist = nullptr) const {
        int M = std::max(4, (int)std::round(L / a_target));
        double h = L / M;
        std::vector<double> num(M * M, 0.0), den(M * M, 0.0);
        for (int i = 0; i < N; ++i) {
            double r = 0.5 * sig[i], xi = x[i], yi = y[i], cb = cbi[i];
            int ix0 = (int)std::floor((xi - r) / h), ix1 = (int)std::floor((xi + r) / h);
            int iy0 = (int)std::floor((yi - r) / h), iy1 = (int)std::floor((yi + r) / h);
            double r2 = r * r;
            for (int iy = iy0; iy <= iy1; ++iy) {
                int gy = iy % M; if (gy < 0) gy += M;
                double yc0 = iy * h, yc1 = yc0 + h;
                double ay0 = std::max(yc0, yi - r), ay1 = std::min(yc1, yi + r);
                if (ay1 <= ay0) continue;
                for (int ix = ix0; ix <= ix1; ++ix) {
                    int gx = ix % M; if (gx < 0) gx += M;
                    double xc0 = ix * h, xc1 = xc0 + h;
                    double ax0 = std::max(xc0, xi - r), ax1 = std::min(xc1, xi + r);
                    if (ax1 <= ax0) continue;
                    int hit = 0;
                    double sx = (ax1 - ax0) * 0.25, sy = (ay1 - ay0) * 0.25;
                    for (int a = 0; a < 4; ++a) {
                        double py = ay0 + (a + 0.5) * sy - yi;
                        double py2 = py * py;
                        for (int b = 0; b < 4; ++b) {
                            double px = ax0 + (b + 0.5) * sx - xi;
                            if (px * px + py2 <= r2) hit++;
                        }
                    }
                    if (hit > 0) {
                        double w = hit * sx * sy;
                        num[gy * M + gx] += w * cb;
                        den[gy * M + gx] += w;
                    }
                }
            }
        }
        std::vector<uint8_t> mob(M * M, 0);
        int nmob = 0;
        for (int k = 0; k < M * M; ++k) {
            if (den[k] > 0 && (num[k] / den[k]) < thresh) { mob[k] = 1; nmob++; }
        }
        double sum_ell = 0, cnt = 0, sum_ge2 = 0, cnt_ge2 = 0, cnt1 = 0;
        auto rec = [&](int len) {
            sum_ell += len; cnt += 1;
            if (len == 1) cnt1 += 1; else { sum_ge2 += len; cnt_ge2 += 1; }
            if (hist && len >= 1 && len < (int)hist->size()) (*hist)[len]++;
        };
        for (int y0 = 0; y0 < M; ++y0) {
            int f0 = -1;
            for (int x0 = 0; x0 < M; ++x0) if (!mob[y0 * M + x0]) { f0 = x0; break; }
            if (f0 == -1) { rec(M); continue; }
            int len = 0;
            for (int st = 0; st < M; ++st) {
                if (mob[y0 * M + ((f0 + st) % M)]) len++;
                else if (len > 0) { rec(len); len = 0; }
            }
            if (len > 0) rec(len);
        }
        for (int x0 = 0; x0 < M; ++x0) {
            int f0 = -1;
            for (int y0 = 0; y0 < M; ++y0) if (!mob[y0 * M + x0]) { f0 = y0; break; }
            if (f0 == -1) { rec(M); continue; }
            int len = 0;
            for (int st = 0; st < M; ++st) {
                if (mob[((f0 + st) % M) * M + x0]) len++;
                else if (len > 0) { rec(len); len = 0; }
            }
            if (len > 0) rec(len);
        }
        ChordStats st;
        st.sum_ell = sum_ell * h; st.cnt = cnt;
        st.sum_ge2 = sum_ge2 * h; st.cnt_ge2 = cnt_ge2;
        st.p1 = cnt > 0 ? cnt1 / cnt : 0.0;
        st.phi_grid = (double)nmob / (double)(M * M);
        st.sum_ell_exp_num = sum_ge2 - 2.0 * cnt_ge2; // in cell units
        st.sum_ell_exp_den = cnt_ge2;
        return st;
    }

    double compute_gav_lc(const std::vector<double>& cbi, double cut_ratio = 1.35) {
        build_cells();
        std::vector<int> par(N);
        std::iota(par.begin(), par.end(), 0);
        auto find = [&](int a) { while (par[a] != a) { par[a] = par[par[a]]; a = par[a]; } return a; };
        double cr2 = cut_ratio * cut_ratio;
        for (int i = 0; i < N; ++i) {
            if (cbi[i] > 0.5) continue;
            double xi = x[i], yi = y[i], si = sig[i];
            int cx0 = (int)(xi * inv_cell); if (cx0 >= nc) cx0 = nc - 1;
            int cy0 = (int)(yi * inv_cell); if (cy0 >= nc) cy0 = nc - 1;
            for (int dyc = -1; dyc <= 1; ++dyc) {
                int ncy = cy0 + dyc; if (ncy < 0) ncy += nc; else if (ncy >= nc) ncy -= nc;
                for (int dxc = -1; dxc <= 1; ++dxc) {
                    int ncx = cx0 + dxc; if (ncx < 0) ncx += nc; else if (ncx >= nc) ncx -= nc;
                    for (int j = head[ncy * nc + ncx]; j != -1; j = next_p[j]) {
                        if (j <= i || cbi[j] > 0.5) continue;
                        double dx = xi - x[j], dy = yi - y[j];
                        if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
                        if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
                        double sij = sigma_ij_fn(si, sig[j]);
                        if (dx * dx + dy * dy < cr2 * sij * sij) {
                            int ri = find(i), rj = find(j);
                            if (ri != rj) par[ri] = rj;
                        }
                    }
                }
            }
        }
        std::vector<int> sz(N, 0);
        for (int i = 0; i < N; ++i) if (cbi[i] <= 0.5) sz[find(i)]++;
        double s2 = 0, s3 = 0;
        for (int i = 0; i < N; ++i) if (sz[i] > 0) { double l = std::sqrt((double)sz[i]); s2 += l*l; s3 += l*l*l; }
        return s2 > 0 ? s3 / s2 : 0.0;
    }
};

int main(int argc, char** argv) {
    // Verify exact total energy conservation in swap check on startup? Skip overhead; also allow optional
    // histogram + exact stereology! Add ell_05_ge2 and p1_05, ell_20_ge2 and p1_20 via clean output.
    // Wait: check cell_size >= max_cut!
    if (argc >= 2 && std::string(argv[1]) == "--selftest") {
        Sim s(200, 0.15, 0.01, 7);
        double pe1 = s.compute_forces_verlet();
        std::vector<double> fx1 = s.fx, fy1 = s.fy;
        // Exact O(N^2) force & energy check + swap detailed balance check!
        double pe_exact = 0.0, max_df = 0.0;
        std::vector<double> fx2(200, 0.0), fy2(200, 0.0);
        for (int i = 0; i < 200; ++i) {
            for (int j = i + 1; j < 200; ++j) {
                double dx = s.x[i] - s.x[j], dy = s.y[i] - s.y[j];
                if (dx > s.halfL) dx -= s.L; else if (dx < -s.halfL) dx += s.L;
                if (dy > s.halfL) dy -= s.L; else if (dy < -s.halfL) dy += s.L;
                double sij = sigma_ij_fn(s.sig[i], s.sig[j]);
                double r2 = dx*dx + dy*dy;
                if (r2 < XC2 * sij * sij) {
                    double is2 = 1.0 / (sij*sij), q2 = r2 * is2;
                    double iq2 = 1.0 / q2, iq6 = iq2*iq2*iq2, iq12 = iq6*iq6;
                    pe_exact += iq12 + g_c0 + g_c2*q2 + g_c4*q2*q2;
                    double f = (12.0*iq12*iq2 - 2.0*g_c2 - 4.0*g_c4*q2)*is2;
                    fx2[i] += f*dx; fy2[i] += f*dy; fx2[j] -= f*dx; fy2[j] -= f*dy;
                }
            }
        }
        for (int i = 0; i < 200; ++i) max_df = std::max({max_df, std::fabs(fx1[i]-fx2[i]), std::fabs(fy1[i]-fy2[i])});
        // Check swap dE exactness on a neighboring pair!
        s.build_cells();
        double max_dE_err = 0.0;
        for (int k = 0; k < 100; ++k) {
            int i = k, j = (k + 1) % 200;
            double si = s.sig[i], sj = s.sig[j];
            double dE_loc = (s.local_energy(i, sj, j) - s.local_energy(i, si, j))
                          + (s.local_energy(j, si, i) - s.local_energy(j, sj, i));
            double e_before = s.compute_forces_verlet();
            std::swap(s.sig[i], s.sig[j]); s.build_verlet();
            double e_after = s.compute_forces_verlet();
            std::swap(s.sig[i], s.sig[j]); s.build_verlet();
            max_dE_err = std::max(max_dE_err, std::fabs(dE_loc - (e_after - e_before)));
        }
        std::printf("SELFTEST: |pe_v-pe_exact|=%.3e max|df|=%.3e max|dE_swap_err|=%.3e\n",
                    std::fabs(pe1 - pe_exact), max_df, max_dE_err);
        return (std::fabs(pe1-pe_exact)<1e-10 && max_df<1e-10 && max_dE_err<1e-10) ? 0 : 2;
    }
    if (argc < 3) { std::fprintf(stderr, "Usage: sim_md2d_fast N T eq_t prod_t n_traj seed out.csv [decorr_t]\n"); return 1; }
    int N = std::atoi(argv[1]);
    double T = std::atof(argv[2]);
    double eq_t = (argc > 3) ? std::atof(argv[3]) : 500.0;
    double prod_t = (argc > 4) ? std::atof(argv[4]) : 5000.0;
    int n_traj = (argc > 5) ? std::atoi(argv[5]) : 4;
    uint64_t seed = (argc > 6) ? (uint64_t)std::strtoull(argv[6], nullptr, 10) : 12345ULL;
    std::string out_path = (argc > 7) ? argv[7] : "md_out.csv";
    double decorr_t = (argc > 8) ? std::atof(argv[8]) : std::max(50.0, eq_t * 0.5);
    double dt = 0.01;

    std::vector<int64_t> meas_steps;
    int64_t max_steps = (int64_t)std::llround(prod_t / dt);
    for (int k = 0; ; ++k) {
        double t = std::pow(10.0, k * 0.1);
        int64_t st = (int64_t)std::llround(t / dt);
        if (st > max_steps) break;
        if (meas_steps.empty() || st > meas_steps.back()) meas_steps.push_back(st);
    }
    int nM = (int)meas_steps.size();
    std::vector<double> sum_cb(nM, 0), sum_cb2(nM, 0), sum_cpsi(nM, 0), sum_gav(nM, 0);
    // 4 configs: (0.5, 0.5), (1.0, 0.5), (2.0, 0.5), (1.0, 0.7)
    double grids[4] = {0.5, 1.0, 2.0, 1.0};
    double threshs[4] = {0.5, 0.5, 0.5, 0.7};
    std::vector<std::vector<double>> s_ell(4, std::vector<double>(nM, 0)), s_cnt(4, std::vector<double>(nM, 0));
    std::vector<std::vector<double>> s_ge2(4, std::vector<double>(nM, 0)), s_cge2(4, std::vector<double>(nM, 0));
    std::vector<std::vector<double>> s_p1(4, std::vector<double>(nM, 0)), s_phi(4, std::vector<double>(nM, 0));

    auto tw0 = std::chrono::steady_clock::now();
    Sim sim(N, 0.5, dt, seed);
    double pe = sim.compute_forces_verlet();
    for (int s = 0; s < 1000; ++s) {
        sim.step_nvt(pe, 0.5);
        if ((s + 1) % 25 == 0) sim.do_swaps(N, 0.5);
    }
    // Gradual anneal in 5 steps to T (better equilibrium!)
    double Tstart = std::max(T, 0.25);
    for (int st = 1; st <= 4; ++st) {
        sim.T = Tstart + (T - Tstart) * (st / 4.0);
        sim.nh_xi = 0.0;
        sim.rescale_vel(sim.T);
        for (int s = 0; s < 250; ++s) {
            sim.step_nvt(pe, 1.0);
            if ((s + 1) % 25 == 0) sim.do_swaps(N, sim.T);
        }
    }
    sim.T = T; sim.nh_xi = 0.0; sim.rescale_vel(T);
    int eq_steps = (int)std::llround(eq_t / dt);
    int swap_every = 25;
    int acc_tot = 0, att_tot = 0;
    for (int s = 0; s < eq_steps; ++s) {
        sim.step_nvt(pe, 1.0);
        if ((s + 1) % swap_every == 0) { acc_tot += sim.do_swaps(N, T); att_tot += N; }
    }
    double eq_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - tw0).count();
    std::printf("# N=%d T=%.4f L=%.4f eq_t=%.1f (%.2fs, pe/N=%.5f, swap_acc=%.3f) prod_t=%.1f n_traj=%d\n",
                N, T, sim.L, eq_t, eq_sec, pe / N, att_tot ? (double)acc_tot / att_tot : 0.0, prod_t, n_traj);
    std::fflush(stdout);

    int decorr_steps = (int)std::llround(decorr_t / dt);
    std::vector<std::vector<int>> nbr0;
    std::vector<double> cbi, pr0, pi0, prt, pit;
    double prod_sec = 0.0;

    for (int tr = 0; tr < n_traj; ++tr) {
        if (tr > 0) {
            for (int s = 0; s < decorr_steps; ++s) {
                sim.step_nvt(pe, 1.0);
                if ((s + 1) % swap_every == 0) sim.do_swaps(N, T);
            }
        }
        auto save_x = sim.x, save_y = sim.y, save_vx = sim.vx, save_vy = sim.vy, save_sig = sim.sig;
        double save_xi = sim.nh_xi;
        sim.get_neighbors(nbr0, 1.35);
        sim.compute_psi6(pr0, pi0, 1.35);
        double psi0_norm = 0.0;
        for (int i = 0; i < N; ++i) psi0_norm += pr0[i] * pr0[i] + pi0[i] * pi0[i];
        sim.build_verlet();
        pe = sim.compute_forces_verlet();
        double pe0 = pe / N;

        auto tp0 = std::chrono::steady_clock::now();
        sim.verlet_rebuilds = 0;
        int64_t step = 0;
        for (int mi = 0; mi < nM; ++mi) {
            int64_t target = meas_steps[mi];
            while (step < target) { sim.step_nvt(pe, 1.0); step++; }
            double cb = sim.compute_cb(nbr0, cbi, 1.35);
            sum_cb[mi] += cb; sum_cb2[mi] += cb * cb;
            sim.compute_psi6(prt, pit, 1.35);
            double num_p = 0.0;
            for (int i = 0; i < N; ++i) num_p += pr0[i] * prt[i] + pi0[i] * pit[i];
            sum_cpsi[mi] += (psi0_norm > 0 ? num_p / psi0_norm : 0.0);
            sum_gav[mi] += sim.compute_gav_lc(cbi, 1.35);
            for (int g = 0; g < 4; ++g) {
                auto st = sim.compute_chords(cbi, grids[g], threshs[g]);
                s_ell[g][mi] += st.sum_ell; s_cnt[g][mi] += st.cnt;
                s_ge2[g][mi] += st.sum_ge2; s_cge2[g][mi] += st.cnt_ge2;
                s_p1[g][mi] += st.p1; s_phi[g][mi] += st.phi_grid;
            }
        }
        double dt_tr = std::chrono::duration<double>(std::chrono::steady_clock::now() - tp0).count();
        prod_sec += dt_tr;
        std::printf("# traj %d/%d done in %.2fs (%.1f steps/s, rebuilds=%d, pe0/N=%.5f, pe_end/N=%.5f, cb_end=%.4f)\n",
                    tr + 1, n_traj, dt_tr, max_steps / std::max(dt_tr, 1e-9), sim.verlet_rebuilds, pe0, pe / N,
                    sum_cb[nM - 1] / (tr + 1));
        std::fflush(stdout);

        sim.x = save_x; sim.y = save_y; sim.vx = save_vx; sim.vy = save_vy; sim.sig = save_sig;
        sim.nh_xi = save_xi;
        sim.build_verlet();
        pe = sim.compute_forces_verlet();
    }

    std::ofstream out(out_path);
    out << "t,cb,cb_err,cpsi,gav_lc,ell_05,cnt_05,phi_05,ell_05_ge2,p1_05,ell_10,cnt_10,phi_10,ell_10_ge2,p1_10,ell_20,cnt_20,phi_20,ell_20_ge2,p1_20,ell_10_th07,cnt_10_th07,phi_10_th07\n";
    auto sd = [](double a, double b) { return b > 0 ? a / b : 0.0; };
    for (int mi = 0; mi < nM; ++mi) {
        double t = meas_steps[mi] * dt;
        double cb = sum_cb[mi] / n_traj;
        double err = (n_traj > 1) ? std::sqrt(std::max(0.0, sum_cb2[mi] / n_traj - cb * cb) / (n_traj - 1)) : 0.0;
        out << t << "," << cb << "," << err << "," << (sum_cpsi[mi] / n_traj) << "," << (sum_gav[mi] / n_traj)
            << "," << sd(s_ell[0][mi], s_cnt[0][mi]) << "," << s_cnt[0][mi] << "," << (s_phi[0][mi] / n_traj)
            << "," << sd(s_ge2[0][mi], s_cge2[0][mi]) << "," << (s_p1[0][mi] / n_traj)
            << "," << sd(s_ell[1][mi], s_cnt[1][mi]) << "," << s_cnt[1][mi] << "," << (s_phi[1][mi] / n_traj)
            << "," << sd(s_ge2[1][mi], s_cge2[1][mi]) << "," << (s_p1[1][mi] / n_traj)
            << "," << sd(s_ell[2][mi], s_cnt[2][mi]) << "," << s_cnt[2][mi] << "," << (s_phi[2][mi] / n_traj)
            << "," << sd(s_ge2[2][mi], s_cge2[2][mi]) << "," << (s_p1[2][mi] / n_traj)
            << "," << sd(s_ell[3][mi], s_cnt[3][mi]) << "," << s_cnt[3][mi] << "," << (s_phi[3][mi] / n_traj) << "\n";
    }
    std::printf("# Total prod_sec=%.2f (%.1f steps/s)\n", prod_sec, (double)max_steps * n_traj / std::max(prod_sec, 1e-9));
    return 0;
}
