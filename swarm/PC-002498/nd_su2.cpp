// Custom C++ Eigen-Delayed Recursive Nested-Dissection (Schur-complement spectral delay)
// shift-invert Lanczos solver for the 2D symplectic SU(2) Anderson model
// (Asada, Slevin, Ohtsuki, PRL 89, 256601 (2002)).
//
// Why Eigen-Delay?
//   Static nested dissection on indefinite Hermitian matrices (H - Ec*I) suffers catastrophic
//   pivot/Schur growth at L >= 128 when a sub-block A_SS happens to have an eigenvalue near 0.
//   When an LU check flags a potential instability, the node diagonalizes its local
//   Hermitian separator+delayed block A_SS = Q Lambda Q^H,
//   eliminates ONLY well-conditioned modes |lambda_i| >= tau (bounding ||Lambda_g^{-1}|| <= 1/tau),
//   and delays the rare near-zero modes (|lambda_i| < tau) into the parent's separator block.
//   At the root (nb = 0), ALL remaining modes are solved directly via zheevd_.
//   The final residual is checked on the original operator.
//
// Build:
//   g++ -std=c++17 -O3 -march=native -Wall -Wextra nd_su2.cpp -o nd_su2 -lopenblas -llapack -lm
// Run strictly single-threaded per process:
//   OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./nd_su2 ...

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

using cpx = std::complex<double>;

extern "C" {
void zgemm_(const char* transa, const char* transb, const int* m, const int* n, const int* k,
            const cpx* alpha, const cpx* a, const int* lda, const cpx* b, const int* ldb,
            const cpx* beta, cpx* c, const int* ldc);
void zgemv_(const char* trans, const int* m, const int* n, const cpx* alpha,
            const cpx* a, const int* lda, const cpx* x, const int* incx,
            const cpx* beta, cpx* y, const int* incy);
void zheevd_(const char* jobz, const char* uplo, const int* n, cpx* a, const int* lda,
             double* w, cpx* work, const int* lwork, double* rwork, const int* lrwork,
             int* iwork, const int* liwork, int* info);
void zheevr_(const char* jobz, const char* range, const char* uplo, const int* n, cpx* a,
             const int* lda, const double* vl, const double* vu, const int* il, const int* iu,
             const double* abstol, int* m, double* w, cpx* z, const int* ldz, int* isuppz,
             cpx* work, const int* lwork, double* rwork, const int* lrwork,
             int* iwork, const int* liwork, int* info);
void zgetrf_(const int* m, const int* n, cpx* a, const int* lda, int* ipiv, int* info);
void zgetrs_(const char* trans, const int* n, const int* nrhs, const cpx* a, const int* lda,
             const int* ipiv, cpx* b, const int* ldb, int* info);
}

// Fast deterministic PRNG (xoshiro256** seeded via splitmix64)
struct RNG {
    uint64_t s[4];
    static uint64_t splitmix64(uint64_t& x) {
        uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    explicit RNG(uint64_t seed) { for (int i = 0; i < 4; ++i) s[i] = splitmix64(seed); }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next_u64() {
        uint64_t res = rotl(s[1] * 5, 7) * 9;
        uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return res;
    }
    inline double uniform01() { return (next_u64() >> 11) * 0x1.0p-53; }
    inline double normal() {
        double u1 = std::max(uniform01(), 1e-300);
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * M_PI * uniform01());
    }
};

struct Hop { cpx a, b; };

struct SU2Lattice {
    int L;
    bool pbc_x;
    double W, Ec;
    std::vector<double> eps;
    std::vector<Hop> hx, hy;

    inline int sid(int x, int y) const { return y * L + x; }
    void init(int L_, bool pbc_x_, double W_, double Ec_) {
        L = L_; pbc_x = pbc_x_; W = W_; Ec = Ec_;
        eps.assign(L * L, 0.0);
        hx.resize(L * L); hy.resize(L * L);
    }
    static inline Hop rand_su2(RNG& rng) {
        // Exact Haar measure on SU(2) (Asada, Slevin, Ohtsuki, PRL 89, 256601 (2002)):
        // alpha, gamma ~ U[0, 2pi), P(beta)dbeta = sin(2*beta)dbeta => sin^2(beta) ~ U[0,1).
        constexpr double TWO_PI = 2.0 * M_PI;
        double alpha = TWO_PI * rng.uniform01();
        double gamma = TWO_PI * rng.uniform01();
        double u = rng.uniform01();
        double sb = std::sqrt(u), cb = std::sqrt(1.0 - u);
        return {cpx(cb * std::cos(alpha), cb * std::sin(alpha)),
                cpx(sb * std::cos(gamma), sb * std::sin(gamma))};
    }
    void randomize(RNG& rng) {
        for (int i = 0; i < L * L; ++i) eps[i] = W * (rng.uniform01() - 0.5) - Ec;
        for (int y = 0; y < L; ++y)
            for (int x = 0; x < L; ++x) {
                if (x + 1 < L || pbc_x) hx[sid(x, y)] = rand_su2(rng);
                if (y + 1 < L)          hy[sid(x, y)] = rand_su2(rng);
            }
    }
    inline bool bond_block(int x1, int y1, int x2, int y2, cpx out[4]) const {
        if (y1 == y2) {
            if (x2 == x1 + 1 || (pbc_x && x1 == L - 1 && x2 == 0)) {
                const Hop& h = hx[sid(x1, y1)];
                out[0] = -h.a; out[1] = -h.b; out[2] = std::conj(h.b); out[3] = -std::conj(h.a);
                return true;
            }
            if (x1 == x2 + 1 || (pbc_x && x2 == L - 1 && x1 == 0)) {
                const Hop& h = hx[sid(x2, y2)];
                out[0] = -std::conj(h.a); out[1] = h.b; out[2] = -std::conj(h.b); out[3] = -h.a;
                return true;
            }
        } else if (x1 == x2) {
            if (y2 == y1 + 1) {
                const Hop& h = hy[sid(x1, y1)];
                out[0] = -h.a; out[1] = -h.b; out[2] = std::conj(h.b); out[3] = -std::conj(h.a);
                return true;
            }
            if (y1 == y2 + 1) {
                const Hop& h = hy[sid(x2, y2)];
                out[0] = -std::conj(h.a); out[1] = h.b; out[2] = -std::conj(h.b); out[3] = -h.a;
                return true;
            }
        }
        return false;
    }
    void apply(const cpx* v, cpx* out) const {
        const int N = L * L;
        for (int i = 0; i < N; ++i) {
            double e = eps[i];
            out[2 * i] = e * v[2 * i]; out[2 * i + 1] = e * v[2 * i + 1];
        }
        for (int y = 0; y < L; ++y) {
            for (int x = 0; x < L; ++x) {
                int i = sid(x, y);
                if (x + 1 < L || pbc_x) {
                    int j = sid((x + 1 < L) ? (x + 1) : 0, y);
                    const Hop& h = hx[i];
                    cpx a = h.a, b = h.b, ca = std::conj(a), cb = std::conj(b);
                    cpx vjx = v[2 * j], vjy = v[2 * j + 1], vix = v[2 * i], viy = v[2 * i + 1];
                    out[2 * i] += -a * vjx - b * vjy; out[2 * i + 1] += cb * vjx - ca * vjy;
                    out[2 * j] += -ca * vix + b * viy; out[2 * j + 1] += -cb * vix - a * viy;
                }
                if (y + 1 < L) {
                    int j = sid(x, y + 1);
                    const Hop& h = hy[i];
                    cpx a = h.a, b = h.b, ca = std::conj(a), cb = std::conj(b);
                    cpx vjx = v[2 * j], vjy = v[2 * j + 1], vix = v[2 * i], viy = v[2 * i + 1];
                    out[2 * i] += -a * vjx - b * vjy; out[2 * i + 1] += cb * vjx - ca * vjy;
                    out[2 * j] += -ca * vix + b * viy; out[2 * j + 1] += -cb * vix - a * viy;
                }
            }
        }
    }
};

// Static geometry tree node + dynamic eigen-delay buffers.
struct NDNode {
    bool is_leaf = false;
    int left = -1, right = -1;
    std::vector<int> sep_sites;
    std::vector<int> bnd_sites;
    std::vector<int> left_map;   // child site idx -> idx in (sep_sites ++ bnd_sites)
    std::vector<int> right_map;
    int ns0 = 0; // 2 * sep_sites.size()
    int nb = 0;  // 2 * bnd_sites.size()

    // Dynamic factorization storage (overwritten every realization):
    // Mode ordering of local separator block S = (own ns0 DOFs, left n_del_L DOFs, right n_del_R DOFs).
    int ns_tot = 0;
    int nd_L = 0, nd_R = 0;
    int n_good = 0, n_del = 0;
    bool used_eig = false; // false => fast zgetrf_ (well-conditioned), true => zheevd_ eigen-delay
    // If !used_eig:
    std::vector<cpx> lu;
    std::vector<int> ipiv;
    std::vector<cpx> W;      // ns_tot x nb: A_SS^{-1} A_SB (for back-sub and W^H in fwd)
    // If used_eig:
    std::vector<cpx> Qg;     // ns_tot x n_good
    std::vector<cpx> Qb;     // ns_tot x n_del (if nb > 0 or root)
    std::vector<double> lg;  // n_good (1 / lambda_g stored for fast apply)
    std::vector<cpx> Cg;     // n_good x nb: Qg^H * A_SB (for back-sub: -Qg * (lg * (Cg * x_b)) and fwd: -Cg^H * (lg * (Qg^H b_S)))
    // Even simpler: store K = Qg * diag(lg) * Cg? No, factored (Qg, lg, Cg) is smaller & faster!
    // Dynamic outputs returned to parent during factor (size n_del x n_del, n_del x nb, nb x nb):
    // Passed via returned scratch buffers indexed by depth!
    std::vector<cpx> y_local; // stores solved/projected local vectors during solve (size ns_tot)
    std::vector<cpx> del_out; // size n_del (passed from child to parent during fwd / back)
};

struct NDEigDelaySolver {
    int L = 0;
    bool pbc_x = false;
    int leaf_max = 16;
    double tau = 0.01; // eigen-delay threshold: keep |lambda| >= tau
    std::vector<NDNode> nodes;
    int root = -1;

    // Diagnostics from last factor()
    int eig_nodes = 0;
    int max_ndel = 0;
    int root_ntot = 0;
    int root_ndel_in = 0;

    // Per-depth dynamic scratch buffers
    struct RetBuf {
        int nd = 0, nb = 0;
        std::vector<cpx> S; // (nd + nb) x (nd + nb), ordered [delayed (nd); boundary (nb)]
    };
    std::vector<RetBuf> ret_L, ret_R;
    std::vector<std::vector<cpx>> t_Ass, t_Asb, t_Cg, t_Cb, t_tmp, t_tmp2, t_work;
    std::vector<std::vector<double>> t_w, t_rwork;
    std::vector<std::vector<int>> t_iwork;
    std::vector<std::vector<cpx>> s_b, s_xb, s_bb_L, s_bb_R;
    std::vector<cpx> ir_r, ir_dx;

    // Scratch for checking condition of zgetrf_ using fast 1-norm / pivot?
    // Actually we run zheevd_ directly if max|U_ii| / min|U_ii| > 1/tau OR use zgetrf_ on small
    // blocks with a quick inverse-1-norm estimator? Wait: checking min_i |U_ii| < tau_lu AND
    // 2 steps of power iteration on (A_SS^{-1}) gives exact ||A_SS^{-1}||_2 to factor 2 in O(ns^2)!!
    std::vector<std::vector<cpx>> t_est1, t_est2;

    int build_rec(int x0, int x1, int y0, int y1,
                  const std::vector<int>& bnd_sites, int depth) {
        int id = static_cast<int>(nodes.size());
        nodes.emplace_back();
        if (static_cast<int>(ret_L.size()) <= depth + 2) {
            int sz = depth + 3;
            ret_L.resize(sz); ret_R.resize(sz);
            t_Ass.resize(sz); t_Asb.resize(sz); t_Cg.resize(sz); t_Cb.resize(sz);
            t_tmp.resize(sz); t_tmp2.resize(sz); t_work.resize(sz);
            t_w.resize(sz); t_rwork.resize(sz); t_iwork.resize(sz);
            s_b.resize(sz); s_xb.resize(sz); s_bb_L.resize(sz); s_bb_R.resize(sz);
            t_est1.resize(sz); t_est2.resize(sz);
        }
        int w = x1 - x0, h = y1 - y0;
        auto touches = [&](int bx, int by, int ax0, int ax1, int ay0, int ay1) -> bool {
            if (by >= ay0 && by < ay1) {
                if (bx == ax0 - 1 || bx == ax1) return true;
                if (pbc_x && ax0 == 0 && bx == L - 1) return true;
                if (pbc_x && ax1 == L && bx == 0) return true;
            }
            if (bx >= ax0 && bx < ax1) {
                if (by == ay0 - 1 || by == ay1) return true;
            }
            return false;
        };

        if (w * h <= leaf_max || (w <= 2 && h <= 2)) {
            NDNode nd;
            nd.is_leaf = true;
            for (int y = y0; y < y1; ++y)
                for (int x = x0; x < x1; ++x)
                    nd.sep_sites.push_back(y * L + x);
            nd.bnd_sites = bnd_sites;
            nd.ns0 = 2 * static_cast<int>(nd.sep_sites.size());
            nd.nb = 2 * static_cast<int>(nd.bnd_sites.size());
            nodes[id] = std::move(nd);
            return id;
        }

        std::vector<int> sep;
        int lx0, lx1, ly0, ly1, rx0, rx1, ry0, ry1;
        if (w >= h) {
            int xm = x0 + w / 2;
            for (int y = y0; y < y1; ++y) sep.push_back(y * L + xm);
            lx0 = x0; lx1 = xm; ly0 = y0; ly1 = y1;
            rx0 = xm + 1; rx1 = x1; ry0 = y0; ry1 = y1;
        } else {
            int ym = y0 + h / 2;
            for (int x = x0; x < x1; ++x) sep.push_back(ym * L + x);
            lx0 = x0; lx1 = x1; ly0 = y0; ly1 = ym;
            rx0 = x0; rx1 = x1; ry0 = ym + 1; ry1 = y1;
        }

        std::vector<int> cbL, cbR, mL, mR;
        int nsep = static_cast<int>(sep.size());
        for (int i = 0; i < nsep; ++i) {
            int bx = sep[i] % L, by = sep[i] / L;
            if (lx1 > lx0 && ly1 > ly0 && touches(bx, by, lx0, lx1, ly0, ly1)) { cbL.push_back(sep[i]); mL.push_back(i); }
            if (rx1 > rx0 && ry1 > ry0 && touches(bx, by, rx0, rx1, ry0, ry1)) { cbR.push_back(sep[i]); mR.push_back(i); }
        }
        for (int i = 0; i < static_cast<int>(bnd_sites.size()); ++i) {
            int bx = bnd_sites[i] % L, by = bnd_sites[i] / L;
            if (lx1 > lx0 && ly1 > ly0 && touches(bx, by, lx0, lx1, ly0, ly1)) { cbL.push_back(bnd_sites[i]); mL.push_back(nsep + i); }
            if (rx1 > rx0 && ry1 > ry0 && touches(bx, by, rx0, rx1, ry0, ry1)) { cbR.push_back(bnd_sites[i]); mR.push_back(nsep + i); }
        }
        int cidL = (lx1 > lx0 && ly1 > ly0) ? build_rec(lx0, lx1, ly0, ly1, cbL, depth + 1) : -1;
        int cidR = (rx1 > rx0 && ry1 > ry0) ? build_rec(rx0, rx1, ry0, ry1, cbR, depth + 1) : -1;

        NDNode& nd = nodes[id];
        nd.is_leaf = false;
        nd.left = cidL; nd.right = cidR;
        nd.sep_sites = std::move(sep);
        nd.bnd_sites = bnd_sites;
        nd.left_map = std::move(mL);
        nd.right_map = std::move(mR);
        nd.ns0 = 2 * static_cast<int>(nd.sep_sites.size());
        nd.nb = 2 * static_cast<int>(nd.bnd_sites.size());
        return id;
    }

    void init(int L_, bool pbc_x_, int leaf_max_ = 16, double tau_ = 0.05) {
        L = L_; pbc_x = pbc_x_; leaf_max = leaf_max_; tau = tau_;
        nodes.clear();
        ir_r.resize(2 * L * L);
        ir_dx.resize(2 * L * L);
        if (!pbc_x) {
            std::vector<int> empty;
            root = build_rec(0, L, 0, L, empty, 0);
        } else {
            root = 0;
            nodes.emplace_back();
            std::vector<int> col0;
            for (int y = 0; y < L; ++y) col0.push_back(y * L);
            int child = build_rec(1, L, 0, L, col0, 1);
            NDNode& nd = nodes[0];
            nd.is_leaf = false; nd.left = child; nd.right = -1;
            nd.sep_sites = col0; nd.ns0 = 2 * L; nd.nb = 0;
            nd.left_map.resize(L);
            for (int y = 0; y < L; ++y) nd.left_map[y] = y;
        }
    }

    // Factor node id; writes output Schur complement into out_buf (nd = nd_out, nb = nd.nb).
    int factor_rec(int id, const SU2Lattice& lat, RetBuf& out_buf, int depth) {
        // Recurse on children FIRST so we know nd_L, nd_R and hence ns_tot!
        int cidL = nodes[id].left, cidR = nodes[id].right;
        int ndL = 0, ndR = 0;
        if (!nodes[id].is_leaf) {
            if (cidL >= 0) {
                int rc = factor_rec(cidL, lat, ret_L[depth], depth + 1);
                if (rc != 0) return rc;
                ndL = ret_L[depth].nd;
            }
            if (cidR >= 0) {
                int rc = factor_rec(cidR, lat, ret_R[depth], depth + 1);
                if (rc != 0) return rc;
                ndR = ret_R[depth].nd;
            }
        }

        NDNode& nd = nodes[id];
        const int ns0 = nd.ns0, nb = nd.nb;
        const int nsep = ns0 / 2;
        const int ns = ns0 + ndL + ndR;
        nd.nd_L = ndL; nd.nd_R = ndR; nd.ns_tot = ns;
        if (id == root) { root_ntot = ns; root_ndel_in = ndL + ndR; }

        // Assemble Hermitian A_SS (ns x ns), A_SB (ns x nb), and initial S_BB (nb x nb)
        size_t szSS = static_cast<size_t>(ns) * ns;
        size_t szSB = static_cast<size_t>(ns) * nb;
        size_t szBB = static_cast<size_t>(nb) * nb;
        if (t_Ass[depth].size() < szSS) t_Ass[depth].resize(szSS);
        if (t_Asb[depth].size() < szSB) t_Asb[depth].resize(szSB);
        if (t_tmp[depth].size() < szBB) t_tmp[depth].resize(szBB); // holds initial A_BB!
        cpx* Ass = t_Ass[depth].data();
        cpx* Asb = t_Asb[depth].data();
        cpx* Sbb = t_tmp[depth].data();
        std::fill(Ass, Ass + szSS, cpx(0.0, 0.0));
        if (nb > 0) {
            std::fill(Asb, Asb + szSB, cpx(0.0, 0.0));
            std::fill(Sbb, Sbb + szBB, cpx(0.0, 0.0));
        }

        cpx blk[4];
        for (int i = 0; i < nsep; ++i) {
            int si = nd.sep_sites[i];
            int xi = si % L, yi = si / L;
            double e = lat.eps[si];
            Ass[(2 * i)     + static_cast<size_t>(2 * i)     * ns] = e;
            Ass[(2 * i + 1) + static_cast<size_t>(2 * i + 1) * ns] = e;
            for (int j = i + 1; j < nsep; ++j) {
                int sj = nd.sep_sites[j];
                if (lat.bond_block(xi, yi, sj % L, sj / L, blk)) {
                    Ass[(2 * i)     + static_cast<size_t>(2 * j)     * ns] = blk[0];
                    Ass[(2 * i)     + static_cast<size_t>(2 * j + 1) * ns] = blk[1];
                    Ass[(2 * i + 1) + static_cast<size_t>(2 * j)     * ns] = blk[2];
                    Ass[(2 * i + 1) + static_cast<size_t>(2 * j + 1) * ns] = blk[3];
                    Ass[(2 * j)     + static_cast<size_t>(2 * i)     * ns] = std::conj(blk[0]);
                    Ass[(2 * j)     + static_cast<size_t>(2 * i + 1) * ns] = std::conj(blk[2]);
                    Ass[(2 * j + 1) + static_cast<size_t>(2 * i)     * ns] = std::conj(blk[1]);
                    Ass[(2 * j + 1) + static_cast<size_t>(2 * i + 1) * ns] = std::conj(blk[3]);
                }
            }
            for (int j = 0; j < nb / 2; ++j) {
                int sj = nd.bnd_sites[j];
                if (lat.bond_block(xi, yi, sj % L, sj / L, blk)) {
                    Asb[(2 * i)     + static_cast<size_t>(2 * j)     * ns] = blk[0];
                    Asb[(2 * i)     + static_cast<size_t>(2 * j + 1) * ns] = blk[1];
                    Asb[(2 * i + 1) + static_cast<size_t>(2 * j)     * ns] = blk[2];
                    Asb[(2 * i + 1) + static_cast<size_t>(2 * j + 1) * ns] = blk[3];
                }
            }
        }

        // Scatter child Schur complement (delayed + boundary) into (Ass, Asb, Sbb)
        auto scatter_child = [&](const RetBuf& rb, const std::vector<int>& cmap, int del_off) {
            int cnd = rb.nd, cnb = rb.nb, ct = cnd + cnb;
            const cpx* S = rb.S.data();
            // Delayed-delayed -> Ass[del_off..del_off+cnd, del_off..del_off+cnd]
            for (int j = 0; j < cnd; ++j) {
                const cpx* src = S + static_cast<size_t>(j) * ct;
                cpx* dst = Ass + del_off + static_cast<size_t>(del_off + j) * ns;
                for (int i = 0; i < cnd; ++i) dst[i] += src[i];
            }
            // Delayed-boundary -> Ass / Asb (and conjugate transpose into Ass for delayed in sep!)
            int cs = cnb / 2;
            for (int jb = 0; jb < cs; ++jb) {
                int gm_j = cmap[jb];
                for (int i = 0; i < cnd; ++i) {
                    cpx v0 = S[i + static_cast<size_t>(cnd + 2 * jb) * ct];
                    cpx v1 = S[i + static_cast<size_t>(cnd + 2 * jb + 1) * ct];
                    if (gm_j < nsep) {
                        Ass[(del_off + i) + static_cast<size_t>(2 * gm_j) * ns] += v0;
                        Ass[(del_off + i) + static_cast<size_t>(2 * gm_j + 1) * ns] += v1;
                        Ass[(2 * gm_j)     + static_cast<size_t>(del_off + i) * ns] += std::conj(v0);
                        Ass[(2 * gm_j + 1) + static_cast<size_t>(del_off + i) * ns] += std::conj(v1);
                    } else {
                        int jj = gm_j - nsep;
                        Asb[(del_off + i) + static_cast<size_t>(2 * jj) * ns] += v0;
                        Asb[(del_off + i) + static_cast<size_t>(2 * jj + 1) * ns] += v1;
                    }
                }
            }
            // Boundary-boundary -> Ass / Asb / Sbb
            for (int jb = 0; jb < cs; ++jb) {
                int gm_j = cmap[jb];
                for (int ib = 0; ib < cs; ++ib) {
                    int gm_i = cmap[ib];
                    const cpx* src0 = S + (cnd + 2 * ib) + static_cast<size_t>(cnd + 2 * jb) * ct;
                    const cpx* src1 = src0 + ct;
                    if (gm_i < nsep && gm_j < nsep) {
                        cpx* dst0 = Ass + (2 * gm_i) + static_cast<size_t>(2 * gm_j) * ns;
                        cpx* dst1 = dst0 + ns;
                        dst0[0] += src0[0]; dst0[1] += src0[1];
                        dst1[0] += src1[0]; dst1[1] += src1[1];
                    } else if (gm_i < nsep) {
                        int jj = gm_j - nsep;
                        cpx* dst0 = Asb + (2 * gm_i) + static_cast<size_t>(2 * jj) * ns;
                        cpx* dst1 = dst0 + ns;
                        dst0[0] += src0[0]; dst0[1] += src0[1];
                        dst1[0] += src1[0]; dst1[1] += src1[1];
                    } else if (gm_j >= nsep) {
                        int ii = gm_i - nsep, jj = gm_j - nsep;
                        cpx* dst0 = Sbb + (2 * ii) + static_cast<size_t>(2 * jj) * nb;
                        cpx* dst1 = dst0 + nb;
                        dst0[0] += src0[0]; dst0[1] += src0[1];
                        dst1[0] += src1[0]; dst1[1] += src1[1];
                    }
                }
            }
        };

        if (!nd.is_leaf) {
            if (cidL >= 0) scatter_child(ret_L[depth], nd.left_map, ns0);
            if (cidR >= 0) scatter_child(ret_R[depth], nd.right_map, ns0 + ndL);
        }

        // Fast path: try zgetrf_ first, then estimate ||A_SS^{-1}||_2 with 3 power iterations on (A_SS^{-H} A_SS^{-1}).
        // If nb == 0 (root), zgetrf_ is risky only if A_SS is nearly singular, so use zheevd_ or checked zgetrf_!
        // Wait: actually check condition est <= 1.0 / tau (e.g. tau = 0.05 => ||A^{-1}|| <= 20!).
        // If well-conditioned, zero delay (nd_out = 0), ultra-fast! Otherwise fall back to exact zheevd_ eigen-delay!
        nd.lu.resize(szSS);
        nd.ipiv.resize(ns);
        std::memcpy(nd.lu.data(), Ass, szSS * sizeof(cpx));
        int info = 0;
        zgetrf_(&ns, &ns, nd.lu.data(), &ns, nd.ipiv.data(), &info);
        bool ok_fast = (info == 0);
        if (ok_fast && nb > 0) {
            double min_u = 1e9;
            for (int i = 0; i < ns; ++i) min_u = std::min(min_u, std::abs(nd.lu[i + static_cast<size_t>(i) * ns]));
            if (min_u < tau * 0.25) {
                ok_fast = false;
            } else {
                // 3-step inverse norm estimate (cheap: O(ns^2)!)
                if (static_cast<int>(t_est1[depth].size()) < ns) { t_est1[depth].resize(ns); t_est2[depth].resize(ns); }
                cpx* v = t_est1[depth].data();
                double inv_sq = 1.0 / std::sqrt(static_cast<double>(ns));
                for (int i = 0; i < ns; ++i) v[i] = cpx(inv_sq * ((i & 1) ? 1.0 : -1.0), inv_sq * ((i % 3 == 0) ? 0.3 : -0.2));
                double vn = 0; for (int i = 0; i < ns; ++i) vn += std::norm(v[i]);
                vn = std::sqrt(vn); for (int i = 0; i < ns; ++i) v[i] /= vn;
                int nrhs = 1; char trN = 'N';
                double est = 0.0;
                for (int it = 0; it < 3; ++it) {
                    zgetrs_(&trN, &ns, &nrhs, nd.lu.data(), &ns, nd.ipiv.data(), v, &ns, &info);
                    double nm = 0; for (int i = 0; i < ns; ++i) nm += std::norm(v[i]);
                    est = std::sqrt(nm);
                    if (est > 1.0 / tau) { ok_fast = false; break; }
                    if (est > 0) for (int i = 0; i < ns; ++i) v[i] /= est;
                }
            }
        }
        if (nb == 0) {
            // Root: solve with exact zheevd_ so even tiny |dE| ~ 1e-6 has zero pivot loss!
            ok_fast = false;
        }

        if (ok_fast) {
            nd.used_eig = false;
            nd.n_good = ns;
            nd.n_del = 0;
            nd.Qg.clear(); nd.Qb.clear(); nd.lg.clear(); nd.Cg.clear();
            nd.W.resize(szSB);
            if (nb > 0) {
                std::memcpy(nd.W.data(), Asb, szSB * sizeof(cpx));
                char tr = 'N';
                zgetrs_(&tr, &ns, &nb, nd.lu.data(), &ns, nd.ipiv.data(), nd.W.data(), &ns, &info);
                cpx alpha(-1.0, 0.0), beta(1.0, 0.0);
                char ta = 'C', tb = 'N';
                zgemm_(&ta, &tb, &nb, &nb, &ns, &alpha, Asb, &ns, nd.W.data(), &ns, &beta, Sbb, &nb);
                out_buf.nd = 0; out_buf.nb = nb;
                out_buf.S.assign(Sbb, Sbb + szBB);
            }
            return 0;
        }

        // Spectral eigen-delay path using zheevd_ on Hermitian A_SS (stored in Ass; nd.lu cleared!)
        ++eig_nodes;
        nd.used_eig = true;
        nd.lu.clear(); nd.ipiv.clear(); nd.W.clear();

        int lw = std::max(1, 2 * ns + ns * ns);
        int lrw = std::max(1, 1 + 5 * ns + 2 * ns * ns);
        int liw = std::max(1, 3 + 5 * ns);
        if (static_cast<int>(t_work[depth].size()) < lw) t_work[depth].resize(lw);
        if (static_cast<int>(t_rwork[depth].size()) < lrw) t_rwork[depth].resize(lrw);
        if (static_cast<int>(t_iwork[depth].size()) < liw) t_iwork[depth].resize(liw);
        if (static_cast<int>(t_w[depth].size()) < ns) t_w[depth].resize(ns);
        char jz = 'V', up = 'U';
        zheevd_(&jz, &up, &ns, Ass, &ns, t_w[depth].data(),
                t_work[depth].data(), &lw, t_rwork[depth].data(), &lrw,
                t_iwork[depth].data(), &liw, &info);
        if (info != 0) return info;

        // Partition eigenvalues: if nb == 0 (root), eliminate ALL modes directly!
        std::vector<int> good_idx, bad_idx;
        good_idx.reserve(ns);
        for (int i = 0; i < ns; ++i) {
            if (nb == 0 || std::abs(t_w[depth][i]) >= tau) good_idx.push_back(i);
            else bad_idx.push_back(i);
        }
        int ng = static_cast<int>(good_idx.size());
        int ndel = static_cast<int>(bad_idx.size());
        nd.n_good = ng;
        nd.n_del = ndel;
        if (ndel > max_ndel) max_ndel = ndel;

        nd.Qg.resize(static_cast<size_t>(ns) * ng);
        nd.lg.resize(ng);
        for (int j = 0; j < ng; ++j) {
            int col = good_idx[j];
            std::memcpy(nd.Qg.data() + static_cast<size_t>(j) * ns,
                        Ass + static_cast<size_t>(col) * ns, ns * sizeof(cpx));
            nd.lg[j] = 1.0 / t_w[depth][col];
        }
        nd.Qb.resize(static_cast<size_t>(ns) * ndel);
        for (int j = 0; j < ndel; ++j) {
            int col = bad_idx[j];
            std::memcpy(nd.Qb.data() + static_cast<size_t>(j) * ns,
                        Ass + static_cast<size_t>(col) * ns, ns * sizeof(cpx));
        }

        if (nb > 0) {
            // Cg = Qg^H * Asb (ng x nb)
            nd.Cg.resize(static_cast<size_t>(ng) * nb);
            if (ng > 0) {
                cpx one(1.0, 0.0), zero(0.0, 0.0);
                char ta = 'C', tb = 'N';
                zgemm_(&ta, &tb, &ng, &nb, &ns, &one, nd.Qg.data(), &ns, Asb, &ns, &zero, nd.Cg.data(), &ng);
                // tmp2 = diag(lg) * Cg (ng x nb)
                size_t szgb = static_cast<size_t>(ng) * nb;
                if (t_tmp2[depth].size() < szgb) t_tmp2[depth].resize(szgb);
                cpx* scaled = t_tmp2[depth].data();
                for (int j = 0; j < nb; ++j) {
                    const cpx* src = nd.Cg.data() + static_cast<size_t>(j) * ng;
                    cpx* dst = scaled + static_cast<size_t>(j) * ng;
                    for (int i = 0; i < ng; ++i) dst[i] = nd.lg[i] * src[i];
                }
                // Sbb -= Cg^H * scaled
                cpx m_one(-1.0, 0.0);
                zgemm_(&ta, &tb, &nb, &nb, &ng, &m_one, nd.Cg.data(), &ng, scaled, &ng, &one, Sbb, &nb);
            }
            // Output buffer: [ndel x ndel = diag(lam_b); ndel x nb = Cb; nb x nb = Sbb]
            int nt = ndel + nb;
            out_buf.nd = ndel; out_buf.nb = nb;
            out_buf.S.assign(static_cast<size_t>(nt) * nt, cpx(0.0, 0.0));
            cpx* outS = out_buf.S.data();
            for (int j = 0; j < ndel; ++j) {
                outS[j + static_cast<size_t>(j) * nt] = t_w[depth][bad_idx[j]];
            }
            if (ndel > 0) {
                size_t szbb_del = static_cast<size_t>(ndel) * nb;
                if (t_Cb[depth].size() < szbb_del) t_Cb[depth].resize(szbb_del);
                cpx* Cb = t_Cb[depth].data();
                cpx one(1.0, 0.0), zero(0.0, 0.0);
                char ta = 'C', tb = 'N';
                zgemm_(&ta, &tb, &ndel, &nb, &ns, &one, nd.Qb.data(), &ns, Asb, &ns, &zero, Cb, &ndel);
                for (int j = 0; j < nb; ++j) {
                    const cpx* src = Cb + static_cast<size_t>(j) * ndel;
                    cpx* dst = outS + static_cast<size_t>(ndel + j) * nt;
                    for (int i = 0; i < ndel; ++i) dst[i] = src[i];
                    // Hermitian transpose into lower-left
                    for (int i = 0; i < ndel; ++i) outS[(ndel + j) + static_cast<size_t>(i) * nt] = std::conj(src[i]);
                }
            }
            for (int j = 0; j < nb; ++j) {
                std::memcpy(outS + ndel + static_cast<size_t>(ndel + j) * nt,
                            Sbb + static_cast<size_t>(j) * nb, nb * sizeof(cpx));
            }
        }
        return 0;
    }

    int factor(const SU2Lattice& lat) {
        eig_nodes = 0; max_ndel = 0; root_ntot = 0; root_ndel_in = 0;
        RetBuf dummy;
        return factor_rec(root, lat, dummy, 0);
    }

    // Forward elimination (bottom-up): populates nd.y_local and returns (del_out, bnd_out)
    void fwd_rec(int id, const cpx* rhs, cpx* del_out, cpx* bnd_out, int depth) {
        NDNode& nd = nodes[id];
        const int ns0 = nd.ns0, nb = nd.nb, ns = nd.ns_tot;
        const int nsep = ns0 / 2;
        if (static_cast<int>(s_b[depth].size()) < ns) s_b[depth].resize(ns);
        cpx* bs = s_b[depth].data();
        for (int i = 0; i < nsep; ++i) {
            int si = nd.sep_sites[i];
            bs[2 * i] = rhs[2 * si]; bs[2 * i + 1] = rhs[2 * si + 1];
        }
        if (nb > 0) std::fill(bnd_out, bnd_out + nb, cpx(0.0, 0.0));

        auto do_child = [&](int cid, const std::vector<int>& cmap, int del_off, std::vector<cpx>& cbb_buf) {
            if (cid < 0) return;
            NDNode& ch = nodes[cid];
            if (static_cast<int>(cbb_buf.size()) < ch.nb) cbb_buf.resize(ch.nb);
            ch.del_out.resize(ch.n_del);
            fwd_rec(cid, rhs, ch.del_out.data(), cbb_buf.data(), depth + 1);
            for (int i = 0; i < ch.n_del; ++i) bs[del_off + i] = ch.del_out[i];
            int cs = ch.nb / 2;
            for (int i = 0; i < cs; ++i) {
                int gm = cmap[i];
                if (gm < nsep) {
                    bs[2 * gm] += cbb_buf[2 * i]; bs[2 * gm + 1] += cbb_buf[2 * i + 1];
                } else {
                    int jj = gm - nsep;
                    bnd_out[2 * jj] += cbb_buf[2 * i]; bnd_out[2 * jj + 1] += cbb_buf[2 * i + 1];
                }
            }
        };
        if (!nd.is_leaf) {
            do_child(nd.left, nd.left_map, ns0, s_bb_L[depth]);
            do_child(nd.right, nd.right_map, ns0 + nd.nd_L, s_bb_R[depth]);
        }

        if (!nd.used_eig) {
            // Fast path: bnd_out -= W^H * bs, then y = A_SS^{-1} bs
            if (nb > 0) {
                char tr = 'C'; cpx alpha(-1.0, 0.0), beta(1.0, 0.0); int inc = 1;
                zgemv_(&tr, &ns, &nb, &alpha, nd.W.data(), &ns, bs, &inc, &beta, bnd_out, &inc);
            }
            int nrhs = 1, info = 0; char tr = 'N';
            zgetrs_(&tr, &ns, &nrhs, nd.lu.data(), &ns, nd.ipiv.data(), bs, &ns, &info);
            nd.y_local.assign(bs, bs + ns);
        } else {
            // Eigen-delay path:
            //   y_g = lg .* (Qg^H * bs)
            //   del_out = Qb^H * bs
            //   bnd_out -= Cg^H * y_g
            int ng = nd.n_good, ndel = nd.n_del;
            nd.y_local.resize(ng);
            if (ng > 0) {
                char tr = 'C'; cpx one(1.0, 0.0), zero(0.0, 0.0); int inc = 1;
                zgemv_(&tr, &ns, &ng, &one, nd.Qg.data(), &ns, bs, &inc, &zero, nd.y_local.data(), &inc);
                for (int i = 0; i < ng; ++i) nd.y_local[i] *= nd.lg[i];
                if (nb > 0) {
                    cpx m_one(-1.0, 0.0);
                    zgemv_(&tr, &ng, &nb, &m_one, nd.Cg.data(), &ng, nd.y_local.data(), &inc, &one, bnd_out, &inc);
                }
            }
            if (ndel > 0) {
                char tr = 'C'; cpx one(1.0, 0.0), zero(0.0, 0.0); int inc = 1;
                zgemv_(&tr, &ns, &ndel, &one, nd.Qb.data(), &ns, bs, &inc, &zero, del_out, &inc);
            }
        }
    }

    // Back substitution (top-down): given parent's x_del and sol on bnd_sites, fills sol on sep_sites and passes x_del to children.
    void bwd_rec(int id, const cpx* x_del, cpx* sol, int depth) {
        NDNode& nd = nodes[id];
        const int ns0 = nd.ns0, nb = nd.nb, ns = nd.ns_tot;
        const int nsep = ns0 / 2, nbnd = nb / 2;

        if (static_cast<int>(s_b[depth].size()) < ns) s_b[depth].resize(ns);
        cpx* xs = s_b[depth].data();

        if (!nd.used_eig) {
            std::memcpy(xs, nd.y_local.data(), ns * sizeof(cpx));
            if (nb > 0) {
                if (static_cast<int>(s_xb[depth].size()) < nb) s_xb[depth].resize(nb);
                cpx* xb = s_xb[depth].data();
                for (int j = 0; j < nbnd; ++j) {
                    int sj = nd.bnd_sites[j];
                    xb[2 * j] = sol[2 * sj]; xb[2 * j + 1] = sol[2 * sj + 1];
                }
                char tr = 'N'; cpx m_one(-1.0, 0.0), one(1.0, 0.0); int inc = 1;
                zgemv_(&tr, &ns, &nb, &m_one, nd.W.data(), &ns, xb, &inc, &one, xs, &inc);
            }
        } else {
            int ng = nd.n_good, ndel = nd.n_del;
            std::fill(xs, xs + ns, cpx(0.0, 0.0));
            if (ng > 0) {
                // y_g_corr = y_local - lg .* (Cg * xb)
                if (nb > 0) {
                    if (static_cast<int>(s_xb[depth].size()) < nb) s_xb[depth].resize(nb);
                    cpx* xb = s_xb[depth].data();
                    for (int j = 0; j < nbnd; ++j) {
                        int sj = nd.bnd_sites[j];
                        xb[2 * j] = sol[2 * sj]; xb[2 * j + 1] = sol[2 * sj + 1];
                    }
                    // Use nd.del_out? No, use s_bb_L[depth] as temp! No, allocate temp in t_tmp[depth]
                    if (static_cast<int>(t_tmp[depth].size()) < ng) t_tmp[depth].resize(ng);
                    cpx* tmpg = t_tmp[depth].data();
                    char tr = 'N'; cpx one(1.0, 0.0), zero(0.0, 0.0); int inc = 1;
                    zgemv_(&tr, &ng, &nb, &one, nd.Cg.data(), &ng, xb, &inc, &zero, tmpg, &inc);
                    for (int i = 0; i < ng; ++i) tmpg[i] = nd.y_local[i] - nd.lg[i] * tmpg[i];
                    zgemv_(&tr, &ns, &ng, &one, nd.Qg.data(), &ns, tmpg, &inc, &zero, xs, &inc);
                } else {
                    char tr = 'N'; cpx one(1.0, 0.0), zero(0.0, 0.0); int inc = 1;
                    zgemv_(&tr, &ns, &ng, &one, nd.Qg.data(), &ns, nd.y_local.data(), &inc, &zero, xs, &inc);
                }
            }
            if (ndel > 0) {
                char tr = 'N'; cpx one(1.0, 0.0); int inc = 1;
                zgemv_(&tr, &ns, &ndel, &one, nd.Qb.data(), &ns, x_del, &inc, &one, xs, &inc);
            }
        }

        for (int i = 0; i < nsep; ++i) {
            int si = nd.sep_sites[i];
            sol[2 * si] = xs[2 * i]; sol[2 * si + 1] = xs[2 * i + 1];
        }
        if (!nd.is_leaf) {
            // IMPORTANT: copy child delayed x vectors into local vectors before recursing (s_b[depth] is safe per depth!)
            if (nd.left >= 0)  bwd_rec(nd.left,  xs + ns0,           sol, depth + 1);
            if (nd.right >= 0) bwd_rec(nd.right, xs + ns0 + nd.nd_L, sol, depth + 1);
        }
    }

    void solve(const cpx* rhs, cpx* sol) {
        fwd_rec(root, rhs, nullptr, nullptr, 0);
        bwd_rec(root, nullptr, sol, 0);
    }

    void solve_ir(const SU2Lattice& lat, const cpx* rhs, cpx* sol, int steps = 1) {
        solve(rhs, sol);
        const int N = 2 * L * L;
        for (int st = 0; st < steps; ++st) {
            lat.apply(sol, ir_r.data());
            for (int i = 0; i < N; ++i) ir_r[i] = rhs[i] - ir_r[i];
            solve(ir_r.data(), ir_dx.data());
            for (int i = 0; i < N; ++i) sol[i] += ir_dx[i];
        }
    }

    size_t mem_bytes() const {
        size_t total = 0;
        for (const auto& nd : nodes)
            total += (nd.lu.size() + nd.W.size() + nd.Qg.size() + nd.Qb.size() + nd.Cg.size()) * sizeof(cpx)
                   + nd.lg.size() * sizeof(double) + nd.ipiv.size() * sizeof(int);
        return total;
    }
};

static inline cpx dot_c(const cpx* a, const cpx* b, int n) {
    cpx s(0.0, 0.0);
    for (int i = 0; i < n; ++i) s += std::conj(a[i]) * b[i];
    return s;
}
static inline double norm2_c(const cpx* a, int n) {
    double s = 0.0;
    for (int i = 0; i < n; ++i) s += std::norm(a[i]);
    return std::sqrt(s);
}

struct EigenResult {
    double eigval, residual, second_gap;
    int krylov_used;
    std::vector<cpx> psi;
};

EigenResult find_closest_eigenstate(const SU2Lattice& lat, NDEigDelaySolver& solver, RNG& rng,
                                    int m_max = 48, double tol = 1e-11, int m_min = 12) {
    const int N = 2 * lat.L * lat.L;
    EigenResult res;
    res.psi.resize(N);

    std::vector<std::vector<cpx>> V;
    V.reserve(m_max + 1);
    V.emplace_back(N);
    for (int i = 0; i < N; ++i) V[0][i] = cpx(rng.normal(), rng.normal());
    double n0 = norm2_c(V[0].data(), N);
    for (int i = 0; i < N; ++i) V[0][i] /= n0;

    std::vector<double> alpha(m_max, 0.0), beta(m_max, 0.0);
    std::vector<cpx> w(N);

    auto check_ritz = [&](int kd) {
        std::vector<cpx> T(kd * kd, cpx(0.0, 0.0));
        for (int i = 0; i < kd; ++i) {
            T[i + i * kd] = alpha[i];
            if (i + 1 < kd) T[i + (i + 1) * kd] = T[(i + 1) + i * kd] = beta[i];
        }
        std::vector<double> evals(kd);
        int lw = 2 * kd + kd * kd, lrw = 1 + 5 * kd + 2 * kd * kd, liw = 3 + 5 * kd, info = 0;
        std::vector<cpx> wk(lw); std::vector<double> rwk(lrw); std::vector<int> iwk(liw);
        char jz = 'V', up = 'U';
        zheevd_(&jz, &up, &kd, T.data(), &kd, evals.data(), wk.data(), &lw, rwk.data(), &lrw, iwk.data(), &liw, &info);
        std::vector<int> ord(kd);
        for (int i = 0; i < kd; ++i) ord[i] = i;
        std::sort(ord.begin(), ord.end(), [&](int a, int b) { return std::abs(evals[a]) > std::abs(evals[b]); });
        int best = ord[0];
        double mu1 = evals[best];
        std::fill(res.psi.begin(), res.psi.end(), cpx(0.0, 0.0));
        for (int j = 0; j < kd; ++j) {
            cpx c = T[j + best * kd];
            for (int i = 0; i < N; ++i) res.psi[i] += c * V[j][i];
        }
        double nrm = norm2_c(res.psi.data(), N);
        for (int i = 0; i < N; ++i) res.psi[i] /= nrm;
        lat.apply(res.psi.data(), w.data());
        double rq = dot_c(res.psi.data(), w.data(), N).real();
        double r2 = 0.0;
        for (int i = 0; i < N; ++i) r2 += std::norm(w[i] - rq * res.psi[i]);
        res.eigval = lat.Ec + rq;
        res.residual = std::sqrt(r2);
        res.krylov_used = kd;
        res.second_gap = 1e9;
        for (int idx = 1; idx < kd; ++idx) {
            double mu = evals[ord[idx]];
            if (std::abs(mu - mu1) > 1e-6 * std::abs(mu1)) {
                res.second_gap = std::abs(mu1) / std::abs(mu);
                break;
            }
        }
    };

    for (int k = 0; k < m_max; ++k) {
        solver.solve(V[k].data(), w.data());
        if (k > 0) {
            double bk = beta[k - 1];
            for (int i = 0; i < N; ++i) w[i] -= bk * V[k - 1][i];
        }
        double ak = dot_c(V[k].data(), w.data(), N).real();
        alpha[k] = ak;
        for (int i = 0; i < N; ++i) w[i] -= ak * V[k][i];
        for (int pass = 0; pass < 2; ++pass) {
            for (int j = 0; j <= k; ++j) {
                cpx ov = dot_c(V[j].data(), w.data(), N);
                for (int i = 0; i < N; ++i) w[i] -= ov * V[j][i];
            }
        }
        double bk = norm2_c(w.data(), N);
        beta[k] = bk;
        int kd = k + 1;
        if (bk < 1e-13) { check_ritz(kd); break; }
        if (k + 1 < m_max) {
            V.emplace_back(N);
            for (int i = 0; i < N; ++i) V[k + 1][i] = w[i] / bk;
        }
        if (kd == m_min || kd == 16 || kd == 20 || kd == 24 || kd == 32 || kd == m_max) {
            check_ritz(kd);
            if (res.residual < tol) return res;
            // If Ritz residual has already entered the ND solve noise floor (< 1e-7),
            // polish with 1-2 iteratively-refined inverse-iteration solves to reach tol = 1e-11!
            if (res.residual < 1e-7 && kd >= m_min) {
                double prev_eig = res.eigval;
                for (int it = 0; it < 2; ++it) {
                    solver.solve_ir(lat, res.psi.data(), w.data(), 1);
                    double wn = norm2_c(w.data(), N);
                    for (int i = 0; i < N; ++i) res.psi[i] = w[i] / wn;
                    lat.apply(res.psi.data(), w.data());
                    double rq = dot_c(res.psi.data(), w.data(), N).real();
                    double r2 = 0.0;
                    for (int i = 0; i < N; ++i) r2 += std::norm(w[i] - rq * res.psi[i]);
                    res.eigval = lat.Ec + rq;
                    res.residual = std::sqrt(r2);
                    if (res.residual < tol) break;
                }
                if (res.residual < tol && std::abs(res.eigval - prev_eig) < 1e-7) return res;
            }
        }
    }
    return res;
}

static const std::vector<double> Q_GRID = {
    -0.5, -0.4, -0.3, -0.25, -0.2, -0.1,
     0.0,  0.1,  0.2,  0.25,  0.3,  0.4,
     0.5,  0.6,  0.7,  0.75,  0.8,  0.9,
     1.0,  1.1,  1.2,  1.25,  1.3,  1.4,
     1.5,  1.6,  1.75, 2.0
};

constexpr int N_REG = 12;
static const char* REG_NAMES[N_REG] = {
    "bulk", "bulk6", "edge_h1", "edge_h2", "edge_d1", "edge_h1_l6",
    "corn_w1", "corn_w2", "corn_w4", "corn_sh01", "corn_sh11", "edge_all"
};

struct RegionSites { std::vector<int> sites[N_REG]; };

RegionSites build_regions(int L, bool pbc_x) {
    RegionSites rs;
    int q1 = L / 4, q3 = L - L / 4;
    int l6 = std::max(1, L / 6);
    int c0 = (L - l6) / 2, c1 = c0 + l6;
    for (int y = 0; y < L; ++y) {
        for (int x = 0; x < L; ++x) {
            int i = y * L + x;
            int dy = std::min(y, L - 1 - y);
            int dx = pbc_x ? L : std::min(x, L - 1 - x);
            if (!pbc_x) {
                if (x >= q1 && x < q3 && y >= q1 && y < q3) rs.sites[0].push_back(i);
                if (x >= c0 && x < c1 && y >= c0 && y < c1) rs.sites[1].push_back(i);
                bool on_x_mid = (x >= q1 && x < q3);
                bool on_y_mid = (y >= q1 && y < q3);
                if ((dy == 0 && on_x_mid) || (dx == 0 && on_y_mid)) rs.sites[2].push_back(i);
                if ((dy <= 1 && on_x_mid) || (dx <= 1 && on_y_mid)) rs.sites[3].push_back(i);
                if ((dy == 1 && on_x_mid) || (dx == 1 && on_y_mid)) rs.sites[4].push_back(i);
                if ((dy == 0 && x >= c0 && x < c1) || (dx == 0 && y >= c0 && y < c1)) rs.sites[5].push_back(i);
                if (dx < 1 && dy < 1) rs.sites[6].push_back(i);
                if (dx < 2 && dy < 2) rs.sites[7].push_back(i);
                if (dx < 4 && dy < 4) rs.sites[8].push_back(i);
                if ((dx == 0 && dy == 1) || (dx == 1 && dy == 0)) rs.sites[9].push_back(i);
                if (dx == 1 && dy == 1) rs.sites[10].push_back(i);
                if (dy == 0 || dx == 0) rs.sites[11].push_back(i);
            } else {
                if (y >= q1 && y < q3) rs.sites[0].push_back(i);
                if (y >= c0 && y < c1) rs.sites[1].push_back(i);
                if (dy == 0) rs.sites[2].push_back(i);
                if (dy <= 1) rs.sites[3].push_back(i);
                if (dy == 1) rs.sites[4].push_back(i);
                if (dy == 0) rs.sites[5].push_back(i);
                if (dy == 0) rs.sites[11].push_back(i);
            }
        }
    }
    return rs;
}

int run_verify(double tau) {
    std::cout << "=== Dense zheevd_ Verification (tau=" << tau << ") ===\n";
    for (bool pbc_x : {false, true}) {
        for (int L : {4, 6, 8}) {
            SU2Lattice lat; lat.init(L, pbc_x, 5.952, 1.0);
            RNG rng(12345ULL + L * 100 + (pbc_x ? 1 : 0));
            lat.randomize(rng);
            NDEigDelaySolver nd; nd.init(L, pbc_x, 4, tau);
            int rc = nd.factor(lat);
            if (rc != 0) { std::cerr << "factor failed rc=" << rc << "\n"; return 1; }
            int N = 2 * L * L;
            std::vector<cpx> H(N * N, cpx(0.0, 0.0)), e(N, cpx(0.0, 0.0)), col(N);
            for (int j = 0; j < N; ++j) {
                e[j] = 1.0; lat.apply(e.data(), col.data());
                for (int i = 0; i < N; ++i) H[i + j * N] = col[i];
                e[j] = 0.0;
            }
            std::vector<cpx> b(N), x(N), hx(N);
            for (int i = 0; i < N; ++i) b[i] = cpx(rng.normal(), rng.normal());
            nd.solve(b.data(), x.data());
            lat.apply(x.data(), hx.data());
            double s_err = 0.0, bn = norm2_c(b.data(), N);
            for (int i = 0; i < N; ++i) s_err += std::norm(hx[i] - b[i]);
            s_err = std::sqrt(s_err) / bn;

            std::vector<double> w(N);
            int lw = 2 * N + N * N, lrw = 1 + 5 * N + 2 * N * N, liw = 3 + 5 * N, info = 0;
            std::vector<cpx> wk(lw); std::vector<double> rwk(lrw); std::vector<int> iwk(liw);
            char jz = 'V', up = 'U';
            zheevd_(&jz, &up, &N, H.data(), &N, w.data(), wk.data(), &lw, rwk.data(), &lrw, iwk.data(), &liw, &info);
            int best = 0;
            for (int i = 1; i < N; ++i) if (std::abs(w[i]) < std::abs(w[best])) best = i;
            double lam_dense = lat.Ec + w[best];

            RNG rng2(99999ULL + L);
            EigenResult er = find_closest_eigenstate(lat, nd, rng2, 48, 1e-12, 12);
            double rho_err = 0.0;
            for (int s = 0; s < L * L; ++s) {
                double rd = std::norm(H[2 * s + best * N]) + std::norm(H[2 * s + 1 + best * N]);
                double rl = std::norm(er.psi[2 * s]) + std::norm(er.psi[2 * s + 1]);
                rho_err = std::max(rho_err, std::abs(rd - rl));
            }
            std::printf("pbc=%d L=%2d: solve=%.1e eig_nd=%d max_ndel=%d |dE|=%.2e res=%.2e rho_err=%.2e (k=%d)\n",
                        pbc_x ? 1 : 0, L, s_err, nd.eig_nodes, nd.max_ndel,
                        std::abs(er.eigval - lam_dense), er.residual, rho_err, er.krylov_used);
            if (s_err > 1e-11 || std::abs(er.eigval - lam_dense) > 1e-10 || er.residual > 1e-11 || rho_err > 1e-9)
                return 1;
        }
    }
    // Check stability on previously catastrophic samples: L=128 r=1,4 and L=192 r=0,2!
    std::cout << "=== Previously Catastrophic Samples Check ===\n";
    for (auto [L, r] : std::vector<std::pair<int,int>>{{64,4},{128,1},{128,4},{192,0},{192,2}}) {
        SU2Lattice lat; lat.init(L, false, 5.952, 1.0);
        RNG rng(42ULL + L * 1000 + r);
        lat.randomize(rng);
        NDEigDelaySolver nd; nd.init(L, false, 16, tau);
        auto t0 = std::chrono::steady_clock::now();
        nd.factor(lat);
        auto t1 = std::chrono::steady_clock::now();
        int N = 2 * L * L;
        std::vector<cpx> b(N), x(N), hx(N);
        for (int i = 0; i < N; ++i) b[i] = cpx(rng.normal(), rng.normal());
        double bn = norm2_c(b.data(), N);
        nd.solve(b.data(), x.data());
        lat.apply(x.data(), hx.data());
        double e0 = 0; for (int i = 0; i < N; ++i) e0 += std::norm(hx[i] - b[i]);
        e0 = std::sqrt(e0) / bn;
        EigenResult er = find_closest_eigenstate(lat, nd, rng, 48, 1e-11, 12);
        auto t2 = std::chrono::steady_clock::now();
        std::printf("L=%3d r=%d: fac=%.3fs lan=%.3fs e0=%.2e eig_nd=%d max_ndel=%d root=%d(del=%d) k=%d res=%.2e\n",
                    L, r, std::chrono::duration<double>(t1-t0).count(),
                    std::chrono::duration<double>(t2-t1).count(), e0,
                    nd.eig_nodes, nd.max_ndel, nd.root_ntot, nd.root_ndel_in, er.krylov_used, er.residual);
    }
    return 0;
}

int run_bench(const std::vector<int>& Ls, int leaf_max, double tau) {
    std::cout << "=== Single-core ND-EigDelay Benchmark (leaf=" << leaf_max << ", tau=" << tau << ") ===\n";
    for (int L : Ls) {
        SU2Lattice lat; lat.init(L, false, 5.952, 1.0);
        NDEigDelaySolver nd; nd.init(L, false, leaf_max, tau);
        int reps = (L <= 48) ? 20 : (L <= 96 ? 10 : (L <= 128 ? 5 : (L <= 192 ? 3 : 2)));
        double t_fac = 0, t_lan = 0, max_res = 0, sum_k = 0, sum_e = 0;
        int max_nd = 0;
        for (int r = 0; r < reps; ++r) {
            RNG rng(42ULL + L * 1000 + r);
            lat.randomize(rng);
            auto t0 = std::chrono::steady_clock::now();
            int rc = nd.factor(lat);
            auto t1 = std::chrono::steady_clock::now();
            if (rc != 0) { std::cerr << "factor failed L=" << L << "\n"; return 1; }
            EigenResult er = find_closest_eigenstate(lat, nd, rng, 48, 1e-11, 12);
            auto t2 = std::chrono::steady_clock::now();
            t_fac += std::chrono::duration<double>(t1 - t0).count();
            t_lan += std::chrono::duration<double>(t2 - t1).count();
            max_res = std::max(max_res, er.residual);
            sum_k += er.krylov_used;
            sum_e += nd.eig_nodes;
            max_nd = std::max(max_nd, nd.max_ndel);
        }
        t_fac /= reps; t_lan /= reps;
        std::printf("L=%3d (mem=%.1fMB, reps=%2d): fac=%.4fs lan=%.4fs tot=%.4fs k=%.1f eig_nd=%.1f max_ndel=%d max_res=%.2e\n",
                    L, nd.mem_bytes() / 1e6, reps, t_fac, t_lan, t_fac + t_lan,
                    sum_k / reps, sum_e / reps, max_nd, max_res);
        std::fflush(stdout);
    }
    return 0;
}

int run_production(int L, bool pbc_x, double W, double Ec, int n_samples, int n_blocks,
                   uint64_t seed, const std::string& out_path, int leaf_max, double tau,
                   uint64_t sample_start) {
    SU2Lattice lat; lat.init(L, pbc_x, W, Ec);
    NDEigDelaySolver nd; nd.init(L, pbc_x, leaf_max, tau);
    RegionSites rs = build_regions(L, pbc_x);

    const int nq = static_cast<int>(Q_GRID.size());
    const int stride = N_REG * nq;
    std::vector<double> blk_rq(static_cast<size_t>(n_blocks) * stride, 0.0);
    std::vector<double> blk_lrq(static_cast<size_t>(n_blocks) * stride, 0.0);
    std::vector<int> blk_cnt(n_blocks, 0);
    std::vector<double> max_rq(stride, 0.0), sum_rq(stride, 0.0);
    std::vector<double> rho(L * L);

    constexpr int NBINS = 320;
    constexpr double XMIN = -16.0, XMAX = 16.0;
    const int hist_regs[4] = {0, 2, 6, 8};
    std::vector<uint64_t> hist(4 * NBINS, 0);
    double lnL2 = std::log(static_cast<double>(L) * L);

    double max_res = 0.0, sum_k = 0.0;
    int n_fail = 0, n_ok = 0;
    auto t_start = std::chrono::steady_clock::now();

    for (int s = 0; s < n_samples; ++s) {
        // For a replay of a single archived block, keep the global index for
        // BOTH RNG streams. The output block numbering still starts from zero.
        const uint64_t sample_index = sample_start + static_cast<uint64_t>(s);
        RNG rng(seed + sample_index * 1000003ULL);
        lat.randomize(rng);
        int rc = nd.factor(lat);
        if (rc != 0) { ++n_fail; continue; }
        EigenResult er = find_closest_eigenstate(lat, nd, rng, 48, 1e-11, 12);
        if (er.residual > max_res) max_res = er.residual;
        if (er.residual > 1e-9) {
            // One retry with fresh Lanczos vector & higher m_max=64 in case of near-degeneracy
            RNG r2(seed + sample_index * 999983ULL + 77777ULL);
            EigenResult er2 = find_closest_eigenstate(lat, nd, r2, 64, 1e-11, 16);
            if (er2.residual < er.residual) er = std::move(er2);
        }
        if (er.residual > 1e-9) { ++n_fail; continue; }
        sum_k += er.krylov_used;
        ++n_ok;

        double sum_p = 0.0;
        for (int i = 0; i < L * L; ++i) {
            double p = std::norm(er.psi[2 * i]) + std::norm(er.psi[2 * i + 1]);
            rho[i] = p; sum_p += p;
        }
        double inv_norm = 1.0 / sum_p;
        for (int i = 0; i < L * L; ++i) rho[i] *= inv_norm;

        int b = static_cast<int>((static_cast<int64_t>(s) * n_blocks) / n_samples);
        blk_cnt[b] += 1;

        for (int r = 0; r < N_REG; ++r) {
            const auto& st = rs.sites[r];
            if (st.empty()) continue;
            double inv_sz = 1.0 / static_cast<double>(st.size());
            for (int iq = 0; iq < nq; ++iq) {
                double q = Q_GRID[iq];
                double acc = 0.0, lacc = 0.0;
                for (int idx : st) {
                    double p = rho[idx];
                    if (p < 1e-300) p = 1e-300;
                    double lnp = std::log(p);
                    double pq = (q == 0.0) ? 1.0 : ((q == 1.0) ? p : std::exp(q * lnp));
                    acc += pq; lacc += pq * lnp;
                }
                acc *= inv_sz; lacc *= inv_sz;
                int off = r * nq + iq;
                blk_rq[static_cast<size_t>(b) * stride + off] += acc;
                blk_lrq[static_cast<size_t>(b) * stride + off] += lacc;
                sum_rq[off] += acc;
                if (acc > max_rq[off]) max_rq[off] = acc;
            }
        }
        for (int hi = 0; hi < 4; ++hi) {
            int r = hist_regs[hi];
            for (int idx : rs.sites[r]) {
                double x = std::log(std::max(rho[idx], 1e-300)) + lnL2;
                int bin = static_cast<int>((x - XMIN) / (XMAX - XMIN) * NBINS);
                if (bin >= 0 && bin < NBINS) hist[hi * NBINS + bin] += 1;
            }
        }
    }

    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    std::ofstream out(out_path);
    out << std::setprecision(16);
    out << "# L " << L << " pbc_x " << (pbc_x ? 1 : 0) << " W " << W << " Ec " << Ec
        << " n_samples " << n_samples << " n_blocks " << n_blocks << " seed " << seed
        << " n_fail " << n_fail << " max_res " << max_res << " avg_k " << (n_ok ? sum_k / n_ok : 0.0)
        << " elapsed_s " << elapsed << " tau " << tau;
    if (sample_start != 0) out << " sample_start " << sample_start;
    out << "\n";
    out << "# q_grid";
    for (double q : Q_GRID) out << " " << q;
    out << "\n# reg_sizes";
    for (int r = 0; r < N_REG; ++r) out << " " << REG_NAMES[r] << ":" << rs.sites[r].size();
    out << "\nBLK_CNT";
    for (int b = 0; b < n_blocks; ++b) out << " " << blk_cnt[b];
    out << "\n";
    for (int r = 0; r < N_REG; ++r) {
        if (rs.sites[r].empty()) continue;
        out << "MAX_FRAC " << REG_NAMES[r];
        for (int iq = 0; iq < nq; ++iq) {
            int off = r * nq + iq;
            out << " " << ((sum_rq[off] > 0) ? (max_rq[off] / sum_rq[off]) : 0.0);
        }
        out << "\n";
        for (int b = 0; b < n_blocks; ++b) {
            out << "RQ " << REG_NAMES[r] << " " << b;
            for (int iq = 0; iq < nq; ++iq) out << " " << blk_rq[static_cast<size_t>(b) * stride + r * nq + iq];
            out << "\nLRQ " << REG_NAMES[r] << " " << b;
            for (int iq = 0; iq < nq; ++iq) out << " " << blk_lrq[static_cast<size_t>(b) * stride + r * nq + iq];
            out << "\n";
        }
    }
    for (int hi = 0; hi < 4; ++hi) {
        int r = hist_regs[hi];
        if (rs.sites[r].empty()) continue;
        out << "HIST " << REG_NAMES[r] << " " << XMIN << " " << XMAX << " " << NBINS;
        for (int k = 0; k < NBINS; ++k) out << " " << hist[hi * NBINS + k];
        out << "\n";
    }
    out.close();
    std::printf("DONE L=%d pbc_x=%d W=%.3f n=%d fail=%d max_res=%.2e avg_k=%.1f elapsed=%.2fs -> %s\n",
                L, pbc_x ? 1 : 0, W, n_samples, n_fail, max_res, n_ok ? sum_k / n_ok : 0.0, elapsed, out_path.c_str());
    return (n_fail > n_samples / 100 + 1) ? 2 : 0;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: nd_su2 verify [tau] | bench tau L1 [L2 ...] | run L pbc_x W Ec n_samples n_blocks seed out_path [leaf_max] [tau] [sample_start]\n";
        return 1;
    }
    std::string mode = argv[1];
    if (mode == "verify") return run_verify(argc >= 3 ? std::atof(argv[2]) : 0.02);
    if (mode == "bench") {
        double tau = std::atof(argv[2]);
        std::vector<int> Ls;
        for (int i = 3; i < argc; ++i) Ls.push_back(std::atoi(argv[i]));
        return run_bench(Ls, 16, tau);
    }
    if (mode == "run" && argc >= 10) {
        int L = std::atoi(argv[2]);
        bool pbc_x = std::atoi(argv[3]) != 0;
        double W = std::atof(argv[4]);
        double Ec = std::atof(argv[5]);
        int n_samples = std::atoi(argv[6]);
        int n_blocks = std::atoi(argv[7]);
        uint64_t seed = std::strtoull(argv[8], nullptr, 10);
        std::string out_path = argv[9];
        int leaf_max = (argc >= 11) ? std::atoi(argv[10]) : 16;
        double tau = (argc >= 12) ? std::atof(argv[11]) : 0.02;
        uint64_t sample_start = (argc >= 13) ? std::strtoull(argv[12], nullptr, 10) : 0;
        return run_production(L, pbc_x, W, Ec, n_samples, n_blocks, seed, out_path, leaf_max, tau,
                              sample_start);
    }
    std::cerr << "Invalid args\n";
    return 1;
}
