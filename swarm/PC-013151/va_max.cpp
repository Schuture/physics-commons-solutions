// va_max.cpp — Fast, exact Euclidean steepest ascent of R(x) = (1/2) min_{i<j} |x_i - x_j|
// for N frictionless monodisperse hard spheres in a 3D (or 2D) periodic cubic box [0,1)^d.
// Also supports fixed obstacles (RLG mode) and explicit periodic images for small N.
//
// Mathematics:
//   At configuration x with active minimum-distance edges E = {(i,j): d_ij(x) = 2R(x)},
//   let g_e = grad(d_e/2). The steepest-ascent unit direction maximizes min_{e in E} g_e . v
//   over ||v|| <= 1. By convex duality this equals p* / ||p*|| where
//       p* = argmin_{p in conv{g_e : e in E}} ||p||,   dR/dt = ||p*||.
//   Connected components of E (over moving particles) are orthogonal and decouple exactly:
//       1/||p*||^2 = sum_a 1/||p_a*||^2,   v_{C_a} = (||p*|| / ||p_a*||^2) p_a*.
//
// Build (portable pure C++17):
//   g++ -O3 -std=c++17 -march=native -o va_max va_max.cpp -lm
// Build (accelerated Cholesky via LAPACK; always run with OPENBLAS_NUM_THREADS=1):
//   g++ -O3 -std=c++17 -march=native -DUSE_LAPACK -o va_max va_max.cpp -llapack -lblas -lm

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string>
#include <unordered_set>
#include <vector>

#ifdef USE_LAPACK
extern "C" {
    void dpotrf_(const char* uplo, const int* n, double* a, const int* lda, int* info);
    void dpotrs_(const char* uplo, const int* n, const int* nrhs, const double* a,
                 const int* lda, double* b, const int* ldb, int* info);
}
#endif

struct Vec3 {
    double x, y, z;
    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
    Vec3& operator+=(const Vec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    Vec3& operator-=(const Vec3& o) { x -= o.x; y -= o.y; z -= o.z; return *this; }
};
inline double dot3(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline double norm2(const Vec3& a) { return dot3(a, a); }
inline double norm3(const Vec3& a) { return std::sqrt(norm2(a)); }

inline double wrap1(double x) {
    x -= std::floor(x);
    if (x >= 1.0) x -= 1.0;
    if (x < 0.0) x += 1.0;
    return x;
}
inline Vec3 mic3(const Vec3& d) {
    return {d.x - std::round(d.x), d.y - std::round(d.y), d.z - std::round(d.z)};
}

struct Edge {
    int i, j;
    int8_t mx, my, mz;
    bool operator==(const Edge& o) const {
        return i == o.i && j == o.j && mx == o.mx && my == o.my && mz == o.mz;
    }
};

struct EdgeHash {
    size_t operator()(const Edge& e) const noexcept {
        uint64_t h = (uint64_t(uint32_t(e.i)) << 32) ^ uint64_t(uint32_t(e.j));
        h ^= uint64_t(e.mx + 1) * 0x9e3779b97f4a7c15ULL;
        h ^= uint64_t(e.my + 1) * 0xbf58476d1ce4e5b9ULL;
        h ^= uint64_t(e.mz + 1) * 0x94d049bb133111ebULL;
        return size_t(h);
    }
};

struct Config {
    int N = 32;
    int dim = 3;
    uint64_t seed = 1;
    bool use_images = false;
    int n_fixed = 0;
    double eps_act = 1e-11;
    double eps_jam = 1e-10;
    double h_max = 0.02;
    long long max_events = 2000000;
    bool verbose = false;
    bool trace = false;
    bool prof = false;
    bool ed_finite = false;   // step-size cap mode (caps RK4 step h <= ed_tint * D / (2*dRdt) for step-size convergence testing; NOT an independent Lerner ED solver)
    double ed_tint = 1e-4;
    std::string init_file = "";
    std::string out_config = "";
    std::string out_csv = "";
};

static inline double u01(uint64_t& state) {
    state += 0x9e3779b97f4a7c15ULL;
    uint64_t z = state;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    z = z ^ (z >> 31);
    return (z >> 11) * (1.0 / 9007199254740992.0);
}

inline void edge_geom(const std::vector<Vec3>& pos, const Edge& e, bool use_images,
                      Vec3& n, double& d) {
    Vec3 diff;
    if (use_images) {
        diff = {pos[e.j].x + e.mx - pos[e.i].x,
                pos[e.j].y + e.my - pos[e.i].y,
                pos[e.j].z + e.mz - pos[e.i].z};
    } else {
        diff = mic3(pos[e.j] - pos[e.i]);
    }
    d = norm3(diff);
    double inv = (d > 0.0) ? (1.0 / d) : 0.0;
    n = diff * inv;
}

inline Edge make_edge_mic(const std::vector<Vec3>& pos, int i, int j) {
    if (i > j) std::swap(i, j);
    Vec3 raw = pos[j] - pos[i];
    return {i, j, int8_t(-std::round(raw.x)), int8_t(-std::round(raw.y)), int8_t(-std::round(raw.z))};
}

// Lower-triangular row-major Cholesky storage L (for small k or fallback),
// OR column-major 'L' when USE_LAPACK is enabled. Both wrapped cleanly in CholMat!
struct CholMat {
    int k = 0;
    std::vector<double> L; // row-major if !LAPACK; col-major lower if LAPACK

    bool factor(int n, const std::vector<double>& A, double tol = 1e-13) {
        k = n;
        L.assign(size_t(n) * n, 0.0);
        if (n == 0) return true;
        if (n == 1) {
            if (A[0] <= tol) return false;
            L[0] = std::sqrt(A[0]);
            return true;
        }
#ifdef USE_LAPACK
        if (n >= 64) {
            for (int j = 0; j < n; ++j)
                for (int i = j; i < n; ++i)
                    L[size_t(j) * n + i] = A[size_t(i) * n + j];
            int info = 0;
            char uplo = 'L';
            dpotrf_(&uplo, &n, L.data(), &n, &info);
            if (info != 0) return false;
            double st = std::sqrt(std::max(0.0, tol));
            for (int i = 0; i < n; ++i) {
                if (L[size_t(i) * n + i] <= st) return false;
            }
            return true;
        }
#endif
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j <= i; ++j) {
                double s = A[size_t(i) * n + j];
                const double* li = &L[size_t(i) * n];
                const double* lj = &L[size_t(j) * n];
                for (int m = 0; m < j; ++m) s -= li[m] * lj[m];
                if (i == j) {
                    if (s <= tol) return false;
                    L[size_t(i) * n + j] = std::sqrt(s);
                } else {
                    L[size_t(i) * n + j] = s / lj[j];
                }
            }
        }
        return true;
    }

    void solve(const std::vector<double>& b, std::vector<double>& x) const {
        int n = k;
        x = b;
        if (n == 0) return;
        if (n == 1) { x[0] /= (L[0] * L[0]); return; }
#ifdef USE_LAPACK
        if (n >= 64) {
            int nrhs = 1, info = 0;
            char uplo = 'L';
            dpotrs_(&uplo, &n, &nrhs, L.data(), &n, x.data(), &n, &info);
            return;
        }
#endif
        for (int i = 0; i < n; ++i) {
            double s = x[i];
            const double* li = &L[size_t(i) * n];
            for (int m = 0; m < i; ++m) s -= li[m] * x[m];
            x[i] = s / li[i];
        }
        for (int i = n - 1; i >= 0; --i) {
            double s = x[i];
            for (int m = i + 1; m < n; ++m) s -= L[size_t(m) * n + i] * x[m];
            x[i] = s / L[size_t(i) * n + i];
        }
    }
};

static bool gauss_solve(int n, std::vector<double> A, std::vector<double> b, std::vector<double>& x) {
    for (int col = 0; col < n; ++col) {
        int piv = col;
        double best = std::abs(A[size_t(col) * n + col]);
        for (int r = col + 1; r < n; ++r) {
            double v = std::abs(A[size_t(r) * n + col]);
            if (v > best) { best = v; piv = r; }
        }
        if (best < 1e-15) return false;
        if (piv != col) {
            for (int c = col; c < n; ++c) std::swap(A[size_t(col) * n + c], A[size_t(piv) * n + c]);
            std::swap(b[col], b[piv]);
        }
        double inv = 1.0 / A[size_t(col) * n + col];
        for (int r = col + 1; r < n; ++r) {
            double f = A[size_t(r) * n + col] * inv;
            if (f == 0.0) continue;
            A[size_t(r) * n + col] = 0.0;
            for (int c = col + 1; c < n; ++c) A[size_t(r) * n + c] -= f * A[size_t(col) * n + c];
            b[r] -= f * b[col];
        }
    }
    x.assign(n, 0.0);
    for (int i = n - 1; i >= 0; --i) {
        double s = b[i];
        for (int c = i + 1; c < n; ++c) s -= A[size_t(i) * n + c] * x[c];
        x[i] = s / A[size_t(i) * n + i];
    }
    return true;
}

struct EdgeData {
    Edge e;
    Vec3 n;
    double d;
    bool mi, mj;
};

inline double gram_dot(const EdgeData& a, const EdgeData& b) {
    double s = 0.0;
    if (a.mi) {
        if (b.mi && a.e.i == b.e.i) s += 1.0;
        if (b.mj && a.e.i == b.e.j) s -= 1.0;
    }
    if (a.mj) {
        if (b.mi && a.e.j == b.e.i) s -= 1.0;
        if (b.mj && a.e.j == b.e.j) s += 1.0;
    }
    if (s == 0.0) return 0.0;
    return 0.25 * s * dot3(a.n, b.n);
}

// Sparse Gram matrix build in O(k) using particle incidence lists
static void build_gram_sparse(const std::vector<EdgeData>& ed, const std::vector<int>& B,
                              int N, std::vector<double>& G,
                              std::vector<std::vector<std::pair<int, int8_t>>>& inc,
                              std::vector<int>& touched) {
    int k = int(B.size());
    G.assign(size_t(k) * k, 0.0);
    touched.clear();
    for (int a = 0; a < k; ++a) {
        const auto& ea = ed[B[a]];
        if (ea.mi) {
            if (inc[ea.e.i].empty()) touched.push_back(ea.e.i);
            inc[ea.e.i].push_back({a, -1});
        }
        if (ea.mj) {
            if (inc[ea.e.j].empty()) touched.push_back(ea.e.j);
            inc[ea.e.j].push_back({a, +1});
        }
    }
    for (int v : touched) {
        const auto& lst = inc[v];
        int deg = int(lst.size());
        for (int p = 0; p < deg; ++p) {
            int a = lst[p].first; int sa = lst[p].second;
            const Vec3& na = ed[B[a]].n;
            G[size_t(a) * k + a] += 0.25;
            for (int q = p + 1; q < deg; ++q) {
                int b = lst[q].first; int sb = lst[q].second;
                double val = 0.25 * (sa * sb) * dot3(na, ed[B[b]].n);
                G[size_t(a) * k + b] += val;
                G[size_t(b) * k + a] += val;
            }
        }
        inc[v].clear();
    }
    (void)N;
}

// Sparse matvec z = G y = S (S^T y) in O(k)
static void matvec_G(const std::vector<EdgeData>& ed, const std::vector<double>& y,
                     std::vector<double>& z, std::vector<Vec3>& ubuf,
                     const std::vector<int>& verts) {
    for (int v : verts) ubuf[v] = {0.0, 0.0, 0.0};
    int k = int(ed.size());
    for (int a = 0; a < k; ++a) {
        double w = 0.5 * y[a];
        if (ed[a].mi) ubuf[ed[a].e.i] -= ed[a].n * w;
        if (ed[a].mj) ubuf[ed[a].e.j] += ed[a].n * w;
    }
    z.resize(k);
    for (int a = 0; a < k; ++a) {
        double s = 0.0;
        if (ed[a].mi) s -= dot3(ed[a].n, ubuf[ed[a].e.i]);
        if (ed[a].mj) s += dot3(ed[a].n, ubuf[ed[a].e.j]);
        z[a] = 0.5 * s;
    }
}

struct CompSolver {
    int N, n_fixed;
    bool use_images;
    std::vector<Vec3> pvec;
    std::vector<std::vector<std::pair<int, int8_t>>> inc;
    std::vector<int> touched;
    long long n_chol = 0;

    explicit CompSolver(int N_, int nf_, bool ui_)
        : N(N_), n_fixed(nf_), use_images(ui_), pvec(N_), inc(N_) {}

    // Returns 1 = SPD Cholesky success, 2 = saddle/ridge success, 0 = fail
    int solve_affine(const std::vector<EdgeData>& ed, const std::vector<int>& B,
                     std::vector<double>& mu, CholMat& chol_out, double& pnorm) {
        int k = int(B.size());
        if (k == 1) {
            double g00 = gram_dot(ed[B[0]], ed[B[0]]);
            mu = {1.0};
            chol_out.k = 1; chol_out.L = {std::sqrt(g00)};
            pnorm = chol_out.L[0];
            return 1;
        }
        std::vector<double> G;
        build_gram_sparse(ed, B, N, G, inc, touched);
        std::vector<double> ones(k, 1.0), y;
        ++n_chol;
        if (chol_out.factor(k, G, 1e-13)) {
            chol_out.solve(ones, y);
            double sy = 0.0;
            for (double v : y) sy += v;
            if (sy > 0.0 && std::isfinite(sy)) {
                mu.resize(k);
                for (int a = 0; a < k; ++a) mu[a] = y[a] / sy;
                pnorm = 1.0 / std::sqrt(sy);
                return 1;
            }
        }
        // Fallback 1: saddle point system [G 1; 1^T 0][mu; nu]=[0; 1]
        int kp = k + 1;
        std::vector<double> M(size_t(kp) * kp, 0.0), rhs(kp, 0.0), sol;
        for (int a = 0; a < k; ++a) {
            for (int b = 0; b < k; ++b) M[size_t(a) * kp + b] = G[size_t(a) * k + b];
            M[size_t(a) * kp + k] = 1.0;
            M[size_t(k) * kp + a] = 1.0;
        }
        rhs[k] = 1.0;
        if (gauss_solve(kp, M, rhs, sol)) {
            mu.assign(sol.begin(), sol.begin() + k);
            double s = 0.0;
            for (double v : mu) s += v;
            if (std::isfinite(s) && std::abs(s - 1.0) < 1e-6) {
                for (double& v : mu) v /= s;
                double r2 = 0.0;
                for (int a = 0; a < k; ++a) {
                    double ga = 0.0;
                    for (int b = 0; b < k; ++b) ga += G[size_t(a) * k + b] * mu[b];
                    r2 += mu[a] * ga;
                }
                pnorm = (r2 > 0.0) ? std::sqrt(r2) : 0.0;
                chol_out.k = 0;
                return 2;
            }
        }
        // Fallback 2: regularized Cholesky
        for (double ridge : {1e-13, 1e-11, 1e-9}) {
            std::vector<double> Gr = G;
            for (int a = 0; a < k; ++a) Gr[size_t(a) * k + a] += ridge;
            if (chol_out.factor(k, Gr, 1e-16)) {
                chol_out.solve(ones, y);
                double sy = 0.0;
                for (double v : y) sy += v;
                if (sy > 0.0 && std::isfinite(sy)) {
                    mu.resize(k);
                    for (int a = 0; a < k; ++a) mu[a] = y[a] / sy;
                    double r2 = 0.0;
                    for (int a = 0; a < k; ++a) {
                        double ga = 0.0;
                        for (int b = 0; b < k; ++b) ga += G[size_t(a) * k + b] * mu[b];
                        r2 += mu[a] * ga;
                    }
                    pnorm = (r2 > 0.0) ? std::sqrt(r2) : 0.0;
                    chol_out.k = 0;
                    return 2;
                }
            }
        }
        chol_out.k = 0;
        return 0;
    }

    double eval_p(const std::vector<EdgeData>& ed, const std::vector<int>& B,
                  const std::vector<double>& lam, const std::vector<int>& verts) {
        for (int v : verts) pvec[v] = {0.0, 0.0, 0.0};
        for (size_t a = 0; a < B.size(); ++a) {
            const auto& e = ed[B[a]];
            double w = 0.5 * lam[a];
            if (e.mi) pvec[e.e.i] -= e.n * w;
            if (e.mj) pvec[e.e.j] += e.n * w;
        }
        double r2 = 0.0;
        for (int v : verts) r2 += norm2(pvec[v]);
        return r2;
    }

    inline double dot_g_p(const EdgeData& e) const {
        double s = 0.0;
        if (e.mi) s -= dot3(e.n, pvec[e.e.i]);
        if (e.mj) s += dot3(e.n, pvec[e.e.j]);
        return 0.5 * s;
    }

    struct CompResult {
        std::vector<int> B;
        std::vector<double> lam;
        CholMat chol; // valid if chol.k == B.size()
        double r = 0.0;
        bool jammed = false;
    };

    void caratheodory_reduce(const std::vector<EdgeData>& ed,
                             const std::vector<int>& verts,
                             std::vector<int>& B,
                             std::vector<double>& lam,
                             CholMat& chol_out,
                             double& r_out) {
        if (B.size() <= 1) return;
        std::vector<double> G;
        build_gram_sparse(ed, B, N, G, inc, touched);
        if (chol_out.factor(int(B.size()), G, 1e-18)) return;

        // Snapshot target p* to guarantee Caratheodory reduction preserves p* exactly
        double r2_orig = eval_p(ed, B, lam, verts);
        std::vector<Vec3> p_orig(N, {0.0, 0.0, 0.0});
        for (int v : verts) p_orig[v] = pvec[v];
        double r_orig = std::sqrt(std::max(0.0, r2_orig));

        while (B.size() > 1) {
            int k = int(B.size());
            build_gram_sparse(ed, B, N, G, inc, touched);
            if (chol_out.factor(k, G, 1e-18)) break;

            // Find an affine null vector z of G (G z ~ 0, 1^T z ~ 0) via inverse iteration
            CholMat cr;
            bool fac_ok = false;
            for (double ridge : {1e-13, 1e-11, 1e-9}) {
                std::vector<double> Gr = G;
                for (int a = 0; a < k; ++a) Gr[size_t(a) * k + a] += ridge;
                if (cr.factor(k, Gr, 1e-24)) { fac_ok = true; break; }
            }
            if (!fac_ok) { chol_out.k = 0; break; }

            std::vector<double> z(k), w(k);
            double zn = 0.0;
            for (int a = 0; a < k; ++a) {
                z[a] = ((a & 1) ? 1.0 : -1.0) * (1.0 + 0.013 * (a + 1));
                zn += z[a] * z[a];
            }
            zn = std::sqrt(zn);
            for (double& v : z) v /= zn;
            for (int it = 0; it < 6; ++it) {
                cr.solve(z, w);
                double wn = 0.0;
                for (double v : w) wn += v * v;
                if (wn <= 0.0 || !std::isfinite(wn)) { zn = 0.0; break; }
                wn = std::sqrt(wn);
                for (int a = 0; a < k; ++a) z[a] = w[a] / wn;
            }
            if (zn <= 0.0) { chol_out.k = 0; break; }

            double gzn2 = 0.0, sz = 0.0, az = 0.0;
            for (int a = 0; a < k; ++a) {
                double ga = 0.0;
                for (int b = 0; b < k; ++b) ga += G[size_t(a) * k + b] * z[b];
                gzn2 += ga * ga;
                sz += z[a];
                az += std::abs(z[a]);
            }
            if (std::sqrt(gzn2) > 1e-5 || std::abs(sz) > 1e-4 * std::max(1.0, az)) {
                chol_out.k = 0;
                break;
            }

            // Ensure at least one positive component in z
            double zmax = -1e300;
            for (double v : z) zmax = std::max(zmax, v);
            if (zmax <= 1e-12) for (double& v : z) v = -v;

            double theta = 1e300;
            int drop = -1;
            for (int a = 0; a < k; ++a) {
                if (z[a] > 1e-12) {
                    double t = lam[a] / z[a];
                    if (t < theta) { theta = t; drop = a; }
                }
            }
            if (drop < 0) { chol_out.k = 0; break; }

            std::vector<int> nB;
            std::vector<double> nlam;
            double s = 0.0;
            for (int a = 0; a < k; ++a) {
                double nv = lam[a] - theta * z[a];
                if (a != drop && nv > 1e-14) {
                    nB.push_back(B[a]);
                    nlam.push_back(nv);
                    s += nv;
                }
            }
            if (nB.empty() || s <= 0.0) { chol_out.k = 0; break; }
            for (double& v : nlam) v /= s;

            double r2_new = eval_p(ed, nB, nlam, verts);
            double diff2 = 0.0;
            for (int v : verts) diff2 += norm2(pvec[v] - p_orig[v]);
            if (std::sqrt(diff2) > 1e-7 * std::max(1.0, r_orig)) {
                chol_out.k = 0;
                break;
            }
            B.swap(nB);
            lam.swap(nlam);
            r_out = std::sqrt(std::max(0.0, r2_new));
        }
    }

    CompResult solve_component(const std::vector<EdgeData>& ed,
                               const std::vector<int>& verts,
                               const std::vector<int>& warm_B,
                               double eps_jam) {
        int m = int(ed.size());
        CompResult res;
        if (m == 0) { res.r = 1e9; return res; }
        if (m == 1) {
            res.B = {0}; res.lam = {1.0};
            double g00 = gram_dot(ed[0], ed[0]);
            res.r = std::sqrt(g00);
            res.chol.k = 1; res.chol.L = {res.r};
            if (res.r <= eps_jam) res.jammed = true;
            return res;
        }
        for (int i = 0; i < m; ++i) {
            if (gram_dot(ed[i], ed[i]) <= eps_jam * eps_jam) {
                res.B = {i}; res.lam = {1.0}; res.r = 0.0; res.jammed = true; return res;
            }
        }

        std::vector<int> B;
        std::vector<double> lam;
        CholMat chol_tmp;
        bool warm_ok = false;

        if (!warm_B.empty() && int(warm_B.size()) <= m) {
            std::vector<double> mu; double pn = 0.0;
            int st = solve_affine(ed, warm_B, mu, chol_tmp, pn);
            if (st >= 1) {
                bool allpos = true;
                for (double v : mu) if (v <= 1e-13) { allpos = false; break; }
                if (allpos) {
                    B = warm_B; lam = mu; warm_ok = true;
                    if (st == 1) res.chol = std::move(chol_tmp);
                } else {
                    B = warm_B;
                    lam.assign(B.size(), 1.0 / B.size());
                    double r2_cur = eval_p(ed, B, lam, verts);
                    bool min_ok = true;
                    for (int mit = 0; mit < 4 * int(B.size()) + 20; ++mit) {
                        st = solve_affine(ed, B, mu, chol_tmp, pn);
                        if (st == 0) { min_ok = false; break; }
                        bool ap = true;
                        for (double v : mu) if (v <= 1e-14) { ap = false; break; }
                        if (ap) {
                            double r2_mu = eval_p(ed, B, mu, verts);
                            if (r2_mu <= r2_cur + 1e-15) {
                                lam = mu;
                                if (st == 1) res.chol = std::move(chol_tmp);
                                break;
                            }
                            min_ok = false; break;
                        }
                        double theta = 1.0; int drop = -1;
                        for (size_t a = 0; a < B.size(); ++a) {
                            if (mu[a] <= 1e-14) {
                                double denom = lam[a] - mu[a];
                                double t = (denom > 0.0) ? (lam[a] / denom) : 0.0;
                                if (t < theta || drop < 0) { theta = t; drop = int(a); }
                            }
                        }
                        if (drop < 0) { min_ok = false; break; }
                        std::vector<int> nB; std::vector<double> nlam; double s = 0.0;
                        for (size_t a = 0; a < B.size(); ++a) {
                            double nv = (1.0 - theta) * lam[a] + theta * mu[a];
                            if (int(a) != drop && nv > 1e-14) { nB.push_back(B[a]); nlam.push_back(nv); s += nv; }
                        }
                        if (nB.empty() || s <= 0.0) { min_ok = false; break; }
                        for (double& v : nlam) v /= s;
                        B.swap(nB); lam.swap(nlam);
                        r2_cur = eval_p(ed, B, lam, verts);
                    }
                    if (min_ok && !B.empty()) warm_ok = true;
                }
            }
        }
        if (!warm_ok) { B = {0}; lam = {1.0}; res.chol.k = 0; }

        std::vector<uint8_t> inB(m, 0);
        for (int idx : B) inB[idx] = 1;

        int max_major = std::max(500, 10 * m);
        double best_r2 = eval_p(ed, B, lam, verts);
        std::vector<int> best_B = B;
        std::vector<double> best_lam = lam;
        CholMat best_chol = res.chol;
        bool converged = false;

        for (int maj = 0; maj < max_major; ++maj) {
            double r2 = eval_p(ed, B, lam, verts);
            double r = std::sqrt(std::max(0.0, r2));
            if (r2 <= best_r2) { best_r2 = r2; best_B = B; best_lam = lam; best_chol = res.chol; }
            if (r <= eps_jam) {
                res.B = B; res.lam = lam; res.r = r; res.jammed = true; return res;
            }
            double smin = 1e300; int estar = -1;
            for (int i = 0; i < m; ++i) {
                double s = dot_g_p(ed[i]);
                if (s < smin) { smin = s; estar = i; }
            }
            double gap = (r2 - smin) / r;
            double tol = std::max(1e-14, 1e-13 * r);
            if (gap <= tol || estar < 0 || inB[estar]) {
                converged = (gap <= std::max(1e-12, 1e-10 * r));
                break;
            }

            B.push_back(estar);
            lam.push_back(0.0);
            inB[estar] = 1;

            bool minor_ok = false;
            int max_minor = std::max(100, 4 * int(B.size()));
            double r2_enter = r2;
            for (int mit = 0; mit < max_minor; ++mit) {
                std::vector<double> mu; double pn = 0.0;
                int st = solve_affine(ed, B, mu, chol_tmp, pn);
                if (st == 0) break;

                bool allpos = true;
                for (double v : mu) if (v <= 1e-14) { allpos = false; break; }
                if (allpos) {
                    double r2_mu = eval_p(ed, B, mu, verts);
                    if (r2_mu <= r2_enter + 1e-14 || r2_mu <= eps_jam * eps_jam) {
                        lam = mu;
                        res.chol = (st == 1) ? std::move(chol_tmp) : CholMat{};
                        minor_ok = true;
                    }
                    break;
                }
                double theta = 1.0; int drop = -1;
                for (size_t a = 0; a < B.size(); ++a) {
                    if (mu[a] <= 1e-14) {
                        double denom = lam[a] - mu[a];
                        if (denom > 0.0) {
                            double t = lam[a] / denom;
                            if (t < theta - 1e-16 || drop < 0) { theta = t; drop = int(a); }
                        }
                    }
                }
                if (drop < 0) break;
                theta = std::max(0.0, std::min(1.0, theta));

                eval_p(ed, B, lam, verts);
                double dot_p_q = 0.0;
                for (size_t a = 0; a < B.size(); ++a) dot_p_q += (mu[a] - lam[a]) * dot_g_p(ed[B[a]]);
                if (dot_p_q >= -1e-16 * std::max(1.0, r2_enter)) break;

                std::vector<int> nB; std::vector<double> nlam; double s = 0.0;
                for (size_t a = 0; a < B.size(); ++a) {
                    double nv = (1.0 - theta) * lam[a] + theta * mu[a];
                    if (int(a) != drop && nv > 1e-14) { nB.push_back(B[a]); nlam.push_back(nv); s += nv; }
                    else inB[B[a]] = 0;
                }
                if (nB.empty() || s <= 0.0) break;
                for (double& v : nlam) v /= s;
                B.swap(nB); lam.swap(nlam);
                r2_enter = eval_p(ed, B, lam, verts);
                res.chol.k = 0;
                if (B.size() == 1) { minor_ok = true; break; }
            }
            if (!minor_ok) break;
        }

        double r2 = eval_p(ed, best_B, best_lam, verts);
        double r = std::sqrt(std::max(0.0, r2));
        if (r <= eps_jam) {
            res.B = best_B; res.lam = best_lam; res.r = r; res.jammed = true; return res;
        }
        double smin = 1e300;
        for (int i = 0; i < m; ++i) smin = std::min(smin, dot_g_p(ed[i]));
        double gap = (r2 - smin) / r;
        if (converged && gap <= std::max(1e-13, 1e-11 * r)) {
            res.B = best_B; res.lam = best_lam; res.chol = std::move(best_chol); res.r = r;
            if (res.chol.k != int(res.B.size())) caratheodory_reduce(ed, verts, res.B, res.lam, res.chol, res.r);
            return res;
        }

        // Away-Step Frank-Wolfe exact fallback
        std::vector<double> lf(m, 0.0);
        for (size_t a = 0; a < best_B.size(); ++a) lf[best_B[a]] = best_lam[a];
        for (int v : verts) pvec[v] = {0.0, 0.0, 0.0};
        for (int i = 0; i < m; ++i) if (lf[i] > 0.0) {
            double w = 0.5 * lf[i];
            if (ed[i].mi) pvec[ed[i].e.i] -= ed[i].n * w;
            if (ed[i].mj) pvec[ed[i].e.j] += ed[i].n * w;
        }
        std::vector<Vec3> dvec(N);
        for (int it = 0; it < 200000; ++it) {
            r2 = 0.0;
            for (int v : verts) r2 += norm2(pvec[v]);
            r = std::sqrt(std::max(0.0, r2));
            if (r <= eps_jam) {
                res.B.clear(); res.lam.clear();
                for (int i = 0; i < m; ++i) if (lf[i] > 1e-15) { res.B.push_back(i); res.lam.push_back(lf[i]); }
                res.r = r; res.jammed = true; return res;
            }
            double s_fw = 1e300, s_aw = -1e300;
            int i_fw = -1, i_aw = -1;
            for (int i = 0; i < m; ++i) {
                double s = dot_g_p(ed[i]);
                if (s < s_fw) { s_fw = s; i_fw = i; }
                if (lf[i] > 1e-15 && s > s_aw) { s_aw = s; i_aw = i; }
            }
            gap = (r2 - s_fw) / r;
            if (gap <= std::max(1e-13, 1e-11 * r)) break;
            bool use_fw = (i_aw < 0) || ((r2 - s_fw) >= (s_aw - r2));
            double gamma_max = 1.0;
            if (use_fw) {
                for (int v : verts) dvec[v] = pvec[v] * (-1.0);
                if (ed[i_fw].mi) dvec[ed[i_fw].e.i] -= ed[i_fw].n * 0.5;
                if (ed[i_fw].mj) dvec[ed[i_fw].e.j] += ed[i_fw].n * 0.5;
            } else {
                for (int v : verts) dvec[v] = pvec[v];
                if (ed[i_aw].mi) dvec[ed[i_aw].e.i] += ed[i_aw].n * 0.5;
                if (ed[i_aw].mj) dvec[ed[i_aw].e.j] -= ed[i_aw].n * 0.5;
                gamma_max = lf[i_aw] / (1.0 - lf[i_aw]);
            }
            double pd = 0.0, dd = 0.0;
            for (int v : verts) { pd += dot3(pvec[v], dvec[v]); dd += norm2(dvec[v]); }
            if (dd <= 0.0 || pd >= 0.0) break;
            double gamma = std::min(gamma_max, -pd / dd);
            if (gamma <= 0.0) break;
            for (int v : verts) pvec[v] += dvec[v] * gamma;
            if (use_fw) {
                for (int i = 0; i < m; ++i) lf[i] *= (1.0 - gamma);
                lf[i_fw] += gamma;
            } else {
                for (int i = 0; i < m; ++i) lf[i] *= (1.0 + gamma);
                lf[i_aw] -= gamma;
                if (lf[i_aw] < 1e-15) lf[i_aw] = 0.0;
            }
            if ((it & 255) == 255) {
                double s = 0.0; for (double v : lf) s += v; for (double& v : lf) v /= s;
                for (int v : verts) pvec[v] = {0.0, 0.0, 0.0};
                for (int i = 0; i < m; ++i) if (lf[i] > 0.0) {
                    double w = 0.5 * lf[i];
                    if (ed[i].mi) pvec[ed[i].e.i] -= ed[i].n * w;
                    if (ed[i].mj) pvec[ed[i].e.j] += ed[i].n * w;
                }
            }
        }
        res.B.clear(); res.lam.clear(); double s = 0.0;
        for (int i = 0; i < m; ++i) if (lf[i] > 1e-12) { res.B.push_back(i); res.lam.push_back(lf[i]); s += lf[i]; }
        if (s > 0.0) for (double& v : res.lam) v /= s;
        res.r = std::sqrt(std::max(0.0, eval_p(ed, res.B, res.lam, verts)));
        res.chol.k = 0;
        if (res.r <= eps_jam) { res.jammed = true; return res; }
        caratheodory_reduce(ed, verts, res.B, res.lam, res.chol, res.r);
        if (res.r <= eps_jam) res.jammed = true;
        return res;
    }
};

struct ActiveComp {
    std::vector<Edge> edges;
    std::vector<int> verts;
    mutable CholMat chol;       // cached preconditioner L L^T
    mutable std::vector<double> y_warm; // warm-start y vector
};

struct GlobalState {
    std::vector<ActiveComp> comps;
    std::vector<Edge> all_edges;
    double dRdt = 0.0;
    bool jammed = false;
};

struct VAMaxEngine {
    Config cfg;
    std::vector<Vec3> pos;
    std::vector<Vec3> vel;
    double D = 0.0;

    std::vector<std::pair<int,int>> nlist;
    std::vector<Vec3> nlist_pos;
    double nlist_D = 0.0;
    double nlist_skin = 0.0;

    std::vector<Edge> guard_edges;
    std::vector<std::pair<Edge, double>> sep_edges; // E\B edges with d < D_B and g.v > dRdt (catching up)
    std::unordered_set<Edge, EdgeHash> init_E_set;  // edges already in E at last QP (prevents redundant coactive edges from triggering false just_touched/early-exit)

    int find_sep(const Edge& e) const {
        for (size_t i = 0; i < sep_edges.size(); ++i)
            if (sep_edges[i].first == e) return int(i);
        return -1;
    }

    long long n_events = 0, n_col = 0, n_brk = 0, n_steps = 0, n_qp_calls = 0;
    long long n_pcg_calls = 0, n_pcg_iters = 0, n_refactors = 0;
    double t_qp = 0.0, t_rk = 0.0, t_bis = 0.0;

    mutable std::vector<Vec3> ubuf;
    mutable std::vector<std::vector<std::pair<int,int8_t>>> inc_buf;
    mutable std::vector<int> touch_buf;

    CompSolver csolver;

    explicit VAMaxEngine(const Config& c)
        : cfg(c), pos(c.N), vel(c.N, {0,0,0}), ubuf(c.N), inc_buf(c.N),
          csolver(c.N, c.n_fixed, c.use_images) {}

    void init_random() {
        uint64_t st = cfg.seed * 0xD1B54A32D192ED03ULL + uint64_t(cfg.N) * 0x9E3779B97F4A7C15ULL + 1234567ULL;
        for (int i = 0; i < cfg.N; ++i) {
            pos[i].x = u01(st);
            pos[i].y = u01(st);
            pos[i].z = (cfg.dim == 3) ? u01(st) : 0.0;
        }
    }

    bool load_init(const std::string& path) {
        std::ifstream f(path);
        if (!f) return false;
        int n; f >> n;
        std::string rest; std::getline(f, rest);
        if (n != cfg.N) return false;
        for (int i = 0; i < cfg.N; ++i) {
            f >> pos[i].x >> pos[i].y >> pos[i].z;
            pos[i].x = wrap1(pos[i].x);
            pos[i].y = wrap1(pos[i].y);
            pos[i].z = (cfg.dim == 3) ? wrap1(pos[i].z) : 0.0;
        }
        return true;
    }

    void save_config(const std::string& path) const {
        std::ofstream f(path);
        f << std::setprecision(17);
        f << cfg.N << " " << cfg.dim << " " << (0.5 * D) << " " << cfg.n_fixed << "\n";
        for (int i = 0; i < cfg.N; ++i)
            f << wrap1(pos[i].x) << " " << wrap1(pos[i].y) << " " << (cfg.dim == 3 ? wrap1(pos[i].z) : 0.0) << "\n";
    }

    double compute_min_dist(const std::vector<Vec3>& p) const {
        double dmin2 = 1e300;
        int N = cfg.N, nf = cfg.n_fixed;
        if (cfg.use_images) {
            int mz_lo = (cfg.dim == 3) ? -1 : 0, mz_hi = (cfg.dim == 3) ? 1 : 0;
            for (int i = 0; i < N; ++i)
                for (int j = std::max(i + 1, nf); j < N; ++j)
                    for (int mx = -1; mx <= 1; ++mx)
                    for (int my = -1; my <= 1; ++my)
                    for (int mz = mz_lo; mz <= mz_hi; ++mz) {
                        Vec3 df = {p[j].x + mx - p[i].x, p[j].y + my - p[i].y, p[j].z + mz - p[i].z};
                        double d2 = norm2(df);
                        if (d2 < dmin2) dmin2 = d2;
                    }
        } else {
            for (int i = 0; i < N; ++i)
                for (int j = std::max(i + 1, nf); j < N; ++j) {
                    double d2 = norm2(mic3(p[j] - p[i]));
                    if (d2 < dmin2) dmin2 = d2;
                }
        }
        return std::sqrt(dmin2);
    }

    void rebuild_nlist(const std::vector<Vec3>& p, double curD) {
        nlist.clear();
        int N = cfg.N, nf = cfg.n_fixed;
        double base_skin = std::max(0.03, 0.35 * curD);
        if (N >= 256) base_skin = std::max(0.015, 0.25 * curD);
        double rcut = std::min(0.49, curD + base_skin);
        nlist_skin = rcut - curD;
        double rcut2 = rcut * rcut;
        nlist_D = curD;
        nlist_pos = p;

        if (N <= 128) {
            for (int i = 0; i < N; ++i)
                for (int j = std::max(i + 1, nf); j < N; ++j)
                    if (norm2(mic3(p[j] - p[i])) <= rcut2) nlist.push_back({i, j});
            return;
        }
        int nc = std::max(3, int(std::floor(1.0 / rcut)));
        int ncz = (cfg.dim == 3) ? nc : 1;
        std::vector<int> head(nc * nc * ncz, -1), nxt(N, -1);
        auto cid = [&](int ix, int iy, int iz) { return (ix * nc + iy) * ncz + iz; };
        for (int i = 0; i < N; ++i) {
            int ix = std::min(nc - 1, int(wrap1(p[i].x) * nc));
            int iy = std::min(nc - 1, int(wrap1(p[i].y) * nc));
            int iz = (cfg.dim == 3) ? std::min(ncz - 1, int(wrap1(p[i].z) * ncz)) : 0;
            int c = cid(ix, iy, iz); nxt[i] = head[c]; head[c] = i;
        }
        int dzm = (cfg.dim == 3) ? 1 : 0;
        for (int ix = 0; ix < nc; ++ix)
        for (int iy = 0; iy < nc; ++iy)
        for (int iz = 0; iz < ncz; ++iz) {
            int c1 = cid(ix, iy, iz);
            for (int i = head[c1]; i >= 0; i = nxt[i]) {
                for (int dx = -1; dx <= 1; ++dx)
                for (int dy = -1; dy <= 1; ++dy)
                for (int dz = -dzm; dz <= dzm; ++dz) {
                    int c2 = cid((ix + dx + nc) % nc, (iy + dy + nc) % nc, (cfg.dim == 3) ? (iz + dz + ncz) % ncz : 0);
                    if (c2 < c1) continue;
                    for (int j = head[c2]; j >= 0; j = nxt[j]) {
                        if (c2 == c1 && j <= i) continue;
                        int a = std::min(i, j), b = std::max(i, j);
                        if (b < nf) continue;
                        if (norm2(mic3(p[b] - p[a])) <= rcut2) nlist.push_back({a, b});
                    }
                }
            }
        }
    }

    bool need_nlist_rebuild(const std::vector<Vec3>& p, double curD) const {
        if (cfg.use_images) return false;
        if (nlist_pos.empty()) return true;
        double max_disp = 0.0;
        for (int i = cfg.n_fixed; i < cfg.N; ++i) {
            double d = norm3(mic3(p[i] - nlist_pos[i]));
            if (d > max_disp) max_disp = d;
        }
        double dD = std::max(0.0, curD - nlist_D);
        return (2.0 * max_disp + dD >= 0.9 * nlist_skin);
    }

    std::vector<Edge> collect_active_edges(const std::vector<Vec3>& p, double curD, double eps_tol) {
        std::vector<Edge> out;
        double rthr = curD * (1.0 + eps_tol);
        double rthr2 = rthr * rthr;
        int N = cfg.N, nf = cfg.n_fixed;
        if (cfg.use_images) {
            int mz_lo = (cfg.dim == 3) ? -1 : 0, mz_hi = (cfg.dim == 3) ? 1 : 0;
            for (int i = 0; i < N; ++i)
                for (int j = std::max(i + 1, nf); j < N; ++j)
                    for (int mx = -1; mx <= 1; ++mx)
                    for (int my = -1; my <= 1; ++my)
                    for (int mz = mz_lo; mz <= mz_hi; ++mz) {
                        Vec3 df = {p[j].x + mx - p[i].x, p[j].y + my - p[i].y, p[j].z + mz - p[i].z};
                        if (norm2(df) <= rthr2) out.push_back({i, j, int8_t(mx), int8_t(my), int8_t(mz)});
                    }
        } else {
            if (need_nlist_rebuild(p, curD)) rebuild_nlist(p, curD);
            for (const auto& pr : nlist) {
                if (norm2(mic3(p[pr.second] - p[pr.first])) <= rthr2)
                    out.push_back(make_edge_mic(p, pr.first, pr.second));
            }
        }
        return out;
    }

    GlobalState solve_global_qp(const std::vector<Vec3>& p, const std::vector<Edge>& E,
                                const std::vector<Edge>& warm_B_global, std::vector<Vec3>& v_out) {
        auto t0 = std::chrono::steady_clock::now();
        ++n_qp_calls;
        int N = cfg.N, nf = cfg.n_fixed;
        GlobalState gs;
        v_out.assign(N, {0,0,0});
        if (E.empty()) { gs.jammed = true; gs.dRdt = 0.0; return gs; }

        std::unordered_set<Edge, EdgeHash> warm_set(warm_B_global.begin(), warm_B_global.end());

        std::vector<int> par(N);
        std::iota(par.begin(), par.end(), 0);
        auto find = [&](int x) { while (par[x] != x) { par[x] = par[par[x]]; x = par[x]; } return x; };
        auto unite = [&](int a, int b) { a = find(a); b = find(b); if (a != b) par[b] = a; };
        for (const auto& e : E) if (e.i >= nf && e.j >= nf) unite(e.i, e.j);

        std::vector<int> r2c(N, -1);
        std::vector<std::vector<int>> comp_eidx;
        for (int idx = 0; idx < int(E.size()); ++idx) {
            const auto& e = E[idx];
            int rep = (e.i >= nf) ? find(e.i) : find(e.j);
            if (r2c[rep] < 0) { r2c[rep] = int(comp_eidx.size()); comp_eidx.emplace_back(); }
            comp_eidx[r2c[rep]].push_back(idx);
        }

        double inv_r2_total = 0.0;
        struct SolvedComp { ActiveComp ac; std::vector<double> lam; double r; };
        std::vector<SolvedComp> solved;
        solved.reserve(comp_eidx.size());

        std::vector<int> seen_v(N, -1);
        for (size_t cid = 0; cid < comp_eidx.size(); ++cid) {
            const auto& idxs = comp_eidx[cid];
            std::vector<EdgeData> ed;
            ed.reserve(idxs.size());
            std::vector<int> verts;
            std::vector<int> warm_local;
            for (int idx : idxs) {
                const auto& e = E[idx];
                Vec3 n; double d;
                edge_geom(p, e, cfg.use_images, n, d);
                bool mi = (e.i >= nf), mj = (e.j >= nf);
                int li = int(ed.size());
                ed.push_back({e, n, d, mi, mj});
                if (mi && seen_v[e.i] != int(cid)) { seen_v[e.i] = int(cid); verts.push_back(e.i); }
                if (mj && seen_v[e.j] != int(cid)) { seen_v[e.j] = int(cid); verts.push_back(e.j); }
                if (!warm_set.empty() && warm_set.count(e)) warm_local.push_back(li);
            }
            auto cres = csolver.solve_component(ed, verts, warm_local, cfg.eps_jam);
            if (cres.jammed || cres.r <= cfg.eps_jam) {
                gs.jammed = true; gs.dRdt = cres.r;
                ActiveComp ac;
                for (int li : cres.B) ac.edges.push_back(ed[li].e);
                gs.all_edges = ac.edges;
                gs.comps.push_back(std::move(ac));
                t_qp += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                return gs;
            }
            SolvedComp sc;
            sc.r = cres.r;
            sc.ac.chol = std::move(cres.chol);
            sc.ac.verts.clear();
            std::vector<int> sv2(N, 0);
            sc.ac.y_warm.resize(cres.B.size());
            double inv_r2 = 1.0 / (sc.r * sc.r);
            for (size_t a = 0; a < cres.B.size(); ++a) {
                const auto& e = ed[cres.B[a]].e;
                sc.ac.edges.push_back(e);
                sc.lam.push_back(cres.lam[a]);
                sc.ac.y_warm[a] = cres.lam[a] * inv_r2;
                if (e.i >= nf && !sv2[e.i]) { sv2[e.i] = 1; sc.ac.verts.push_back(e.i); }
                if (e.j >= nf && !sv2[e.j]) { sv2[e.j] = 1; sc.ac.verts.push_back(e.j); }
            }
            inv_r2_total += inv_r2;
            solved.push_back(std::move(sc));
        }

        gs.dRdt = 1.0 / std::sqrt(inv_r2_total);
        for (auto& sc : solved) {
            double scale = gs.dRdt / (sc.r * sc.r);
            for (size_t a = 0; a < sc.ac.edges.size(); ++a) {
                const auto& e = sc.ac.edges[a];
                Vec3 n; double d;
                edge_geom(p, e, cfg.use_images, n, d);
                double w = 0.5 * scale * sc.lam[a];
                if (e.i >= nf) v_out[e.i] -= n * w;
                if (e.j >= nf) v_out[e.j] += n * w;
                gs.all_edges.push_back(e);
            }
            gs.comps.push_back(std::move(sc.ac));
        }
        t_qp += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        return gs;
    }

    // Solve G(ed) * x = b using cached CholMat preconditioner + PCG;
    // refactors chol in-place if PCG does not converge quickly.
    bool solve_comp_spd(const ActiveComp& ac, const std::vector<EdgeData>& ed,
                        const std::vector<double>& b, std::vector<double>& x,
                        bool use_warm, bool update_warm) const {
        int k = int(ed.size());
        if (k == 1) {
            double g00 = gram_dot(ed[0], ed[0]);
            if (g00 <= 1e-14) return false;
            x = {b[0] / g00};
            return true;
        }
        auto refactor_and_solve = [&]() -> bool {
            std::vector<double> G;
            std::vector<int> idx(k);
            std::iota(idx.begin(), idx.end(), 0);
            build_gram_sparse(ed, idx, cfg.N, G, inc_buf, touch_buf);
            const_cast<long long&>(n_refactors)++;
            if (ac.chol.factor(k, G, 1e-22)) {
                ac.chol.solve(b, x);
                if (update_warm) ac.y_warm = x;
                return true;
            }
            // Fallback for near-singular or rank-deficient Gram matrix (e.g. near jamming or crystal facet)
            double bmax = 0.0;
            for (double v : b) bmax = std::max(bmax, std::abs(v));
            for (double ridge : {1e-15, 1e-13, 1e-11, 1e-9}) {
                std::vector<double> Gr = G;
                for (int i = 0; i < k; ++i) Gr[size_t(i) * k + i] += ridge;
                CholMat ctmp;
                if (!ctmp.factor(k, Gr, 1e-24)) continue;
                ctmp.solve(b, x);
                std::vector<double> Gx, res(k), dx;
                matvec_G(ed, x, Gx, ubuf, ac.verts);
                for (int i = 0; i < k; ++i) res[i] = b[i] - Gx[i];
                ctmp.solve(res, dx);
                for (int i = 0; i < k; ++i) x[i] += dx[i];
                matvec_G(ed, x, Gx, ubuf, ac.verts);
                double rmax = 0.0;
                bool ok = true;
                for (int i = 0; i < k; ++i) {
                    if (!std::isfinite(x[i])) { ok = false; break; }
                    rmax = std::max(rmax, std::abs(b[i] - Gx[i]));
                }
                if (ok && rmax <= 1e-5 * std::max(1.0, bmax)) {
                    ac.chol.k = 0;
                    if (update_warm) ac.y_warm = x;
                    return true;
                }
            }
            ac.chol.k = 0;
            return false;
        };

        if (ac.chol.k != k) return refactor_and_solve();

        // Warm-started PCG using cached ac.chol as preconditioner!
        const_cast<long long&>(n_pcg_calls)++;
        if (use_warm && int(ac.y_warm.size()) == k) x = ac.y_warm;
        else ac.chol.solve(b, x);

        std::vector<double> Ax, r(k), z(k), p(k), Ap;
        matvec_G(ed, x, Ax, ubuf, ac.verts);
        double bnorm2 = 0.0, rnorm2 = 0.0;
        for (int i = 0; i < k; ++i) {
            r[i] = b[i] - Ax[i];
            bnorm2 += b[i] * b[i];
            rnorm2 += r[i] * r[i];
        }
        double tol2 = std::max(1e-22, 1e-20 * bnorm2);
        if (rnorm2 <= tol2) {
            if (update_warm) ac.y_warm = x;
            return true;
        }
        ac.chol.solve(r, z);
        double rz = 0.0;
        for (int i = 0; i < k; ++i) { p[i] = z[i]; rz += r[i] * z[i]; }

        int max_pcg = 24;
        for (int it = 0; it < max_pcg; ++it) {
            const_cast<long long&>(n_pcg_iters)++;
            matvec_G(ed, p, Ap, ubuf, ac.verts);
            double pAp = 0.0;
            for (int i = 0; i < k; ++i) pAp += p[i] * Ap[i];
            if (pAp <= 1e-18) break;
            double alpha = rz / pAp;
            rnorm2 = 0.0;
            for (int i = 0; i < k; ++i) {
                x[i] += alpha * p[i];
                r[i] -= alpha * Ap[i];
                rnorm2 += r[i] * r[i];
            }
            if (rnorm2 <= tol2) {
                if (update_warm) ac.y_warm = x;
                return true;
            }
            ac.chol.solve(r, z);
            double rz_new = 0.0;
            for (int i = 0; i < k; ++i) rz_new += r[i] * z[i];
            if (rz <= 0.0) break;
            double beta = rz_new / rz;
            rz = rz_new;
            for (int i = 0; i < k; ++i) p[i] = z[i] + beta * p[i];
        }
        // Check if we can exit on a looser tolerance when matrix is near-singular (jamming!)
        if (rnorm2 <= std::max(1e-16, 1e-14 * bnorm2)) {
            if (update_warm) ac.y_warm = x;
            return true;
        }
        // PCG didn't converge fast enough -> refactor Cholesky cleanly!
        return refactor_and_solve();
    }

    bool eval_active_vel(const std::vector<Vec3>& p, const GlobalState& gs,
                         std::vector<Vec3>& v_out, double& dRdt_out,
                         double& min_y, int& min_y_idx) const {
        int N = cfg.N, nf = cfg.n_fixed;
        v_out.assign(N, {0,0,0});
        min_y = 1e300; min_y_idx = -1;
        double sum_sy = 0.0;
        int offset = 0;

        for (const auto& ac : gs.comps) {
            int k = int(ac.edges.size());
            std::vector<EdgeData> ed(k);
            std::vector<double> ones(k, 1.0), y;
            for (int a = 0; a < k; ++a) {
                Vec3 n; double d;
                edge_geom(p, ac.edges[a], cfg.use_images, n, d);
                ed[a] = {ac.edges[a], n, d, ac.edges[a].i >= nf, ac.edges[a].j >= nf};
            }
            if (!solve_comp_spd(ac, ed, ones, y, true, true)) return false;
            double sy = 0.0;
            for (int a = 0; a < k; ++a) {
                if (!std::isfinite(y[a])) return false;
                sy += y[a];
                if (y[a] < min_y) { min_y = y[a]; min_y_idx = offset + a; }
            }
            if (sy <= 0.0) return false;
            sum_sy += sy;
            for (int a = 0; a < k; ++a) {
                double w = 0.5 * y[a];
                if (ed[a].mi) v_out[ed[a].e.i] -= ed[a].n * w;
                if (ed[a].mj) v_out[ed[a].e.j] += ed[a].n * w;
            }
            offset += k;
        }
        if (sum_sy <= 0.0 || !std::isfinite(sum_sy)) return false;
        dRdt_out = 1.0 / std::sqrt(sum_sy);
        for (int i = nf; i < N; ++i) v_out[i] = v_out[i] * dRdt_out;
        return true;
    }

    bool project_manifold(std::vector<Vec3>& p, const GlobalState& gs,
                          const std::vector<double>& ref_offsets,
                          double& D_out, double& max_rel_err) const {
        int nf = cfg.n_fixed;
        int m = int(gs.all_edges.size());
        if (m == 0) return false;
        double dsum = 0.0;
        for (int idx = 0; idx < m; ++idx) {
            Vec3 n; double d; edge_geom(p, gs.all_edges[idx], cfg.use_images, n, d);
            dsum += (d - ref_offsets[idx]);
        }
        double D_tgt = dsum / m;
        max_rel_err = 0.0;
        for (int idx = 0; idx < m; ++idx) {
            Vec3 n; double d; edge_geom(p, gs.all_edges[idx], cfg.use_images, n, d);
            double tgt = D_tgt + ref_offsets[idx];
            max_rel_err = std::max(max_rel_err, std::abs(d - tgt) / tgt);
        }
        // Modified Newton using cached Cholesky L (with automatic refactor & damping on ill-conditioned steps)
        std::vector<double> prev_cerr(gs.comps.size(), 1e300);
        for (int it = 0; it < 16; ++it) {
            double err = 0.0;
            int offset = 0;
            for (size_t ci = 0; ci < gs.comps.size(); ++ci) {
                const auto& ac = gs.comps[ci];
                int k = int(ac.edges.size());
                std::vector<EdgeData> ed(k);
                std::vector<double> rhs(k);
                double cerr = 0.0;
                for (int a = 0; a < k; ++a) {
                    Vec3 n; double d; edge_geom(p, ac.edges[a], cfg.use_images, n, d);
                    ed[a] = {ac.edges[a], n, d, ac.edges[a].i >= nf, ac.edges[a].j >= nf};
                    double tgt = D_tgt + ref_offsets[offset + a];
                    rhs[a] = 0.5 * (tgt - d);
                    cerr = std::max(cerr, std::abs(d - tgt) / tgt);
                }
                err = std::max(err, cerr);
                if (cerr <= 1e-14) { prev_cerr[ci] = cerr; offset += k; continue; }
                if (it >= 1 && cerr > 0.5 * prev_cerr[ci]) ac.chol.k = 0;
                prev_cerr[ci] = cerr;
                std::vector<double> df;
                if (ac.chol.k == k) {
                    ac.chol.solve(rhs, df);
                } else {
                    if (!solve_comp_spd(ac, ed, rhs, df, false, false)) return false;
                }
                // Apply update with simple backtracking if ill-conditioned step overshoots
                std::vector<Vec3> save_v(ac.verts.size());
                for (size_t vi = 0; vi < ac.verts.size(); ++vi) save_v[vi] = p[ac.verts[vi]];
                double scale = 1.0;
                bool improved = false;
                for (int bt = 0; bt < 5; ++bt) {
                    for (size_t vi = 0; vi < ac.verts.size(); ++vi) p[ac.verts[vi]] = save_v[vi];
                    for (int a = 0; a < k; ++a) {
                        double w = 0.5 * scale * df[a];
                        if (ed[a].mi) p[ed[a].e.i] -= ed[a].n * w;
                        if (ed[a].mj) p[ed[a].e.j] += ed[a].n * w;
                    }
                    double nerr = 0.0;
                    for (int a = 0; a < k; ++a) {
                        Vec3 n; double d; edge_geom(p, ac.edges[a], cfg.use_images, n, d);
                        double tgt = D_tgt + ref_offsets[offset + a];
                        nerr = std::max(nerr, std::abs(d - tgt) / tgt);
                    }
                    if (nerr <= cerr * (1.0 + 1e-6) || nerr <= 1e-14) { improved = true; break; }
                    scale *= 0.5;
                }
                if (!improved) {
                    for (size_t vi = 0; vi < ac.verts.size(); ++vi) p[ac.verts[vi]] = save_v[vi];
                    ac.chol.k = 0;
                }
                offset += k;
            }
            if (err <= 1e-14) break;
        }
        double dmin = 1e300, max_dev = 0.0;
        for (int idx = 0; idx < m; ++idx) {
            Vec3 n; double d; edge_geom(p, gs.all_edges[idx], cfg.use_images, n, d);
            dmin = std::min(dmin, d);
            double tgt = D_tgt + ref_offsets[idx];
            max_dev = std::max(max_dev, std::abs(d - tgt) / tgt);
        }
        D_out = dmin;
        return max_dev <= 1e-10;
    }

    bool rk4_step(const std::vector<Vec3>& p0, const std::vector<Vec3>& k1_in,
                  const GlobalState& gs, double h,
                  std::vector<Vec3>& p_out, double& D_out, double& pre_spread,
                  std::vector<Vec3>& v_end, double& dR_end, double& min_y_end, int& min_y_idx) const {
        int N = cfg.N;
        std::vector<Vec3> k2, k3, k4, pt(N);
        double dR2, dR3, dR4, my; int myi;

        // Compute initial edge distance offsets at p0: d_e(s) - d_e'(s) is an exact ODE invariant!
        int m = int(gs.all_edges.size());
        std::vector<double> ref_offsets(m, 0.0);
        if (m > 0) {
            double dsum0 = 0.0;
            for (int idx = 0; idx < m; ++idx) {
                Vec3 n; double d; edge_geom(p0, gs.all_edges[idx], cfg.use_images, n, d);
                ref_offsets[idx] = d;
                dsum0 += d;
            }
            double D0_mean = dsum0 / m;
            for (int idx = 0; idx < m; ++idx) ref_offsets[idx] -= D0_mean;
        }

        for (int i = 0; i < N; ++i) pt[i] = p0[i] + k1_in[i] * (0.5 * h);
        if (!eval_active_vel(pt, gs, k2, dR2, my, myi)) return false;
        for (int i = 0; i < N; ++i) pt[i] = p0[i] + k2[i] * (0.5 * h);
        if (!eval_active_vel(pt, gs, k3, dR3, my, myi)) return false;
        for (int i = 0; i < N; ++i) pt[i] = p0[i] + k3[i] * h;
        if (!eval_active_vel(pt, gs, k4, dR4, my, myi)) return false;

        p_out.resize(N);
        for (int i = 0; i < N; ++i)
            p_out[i] = p0[i] + (k1_in[i] + k2[i] * 2.0 + k3[i] * 2.0 + k4[i]) * (h / 6.0);

        if (!project_manifold(p_out, gs, ref_offsets, D_out, pre_spread)) return false;
        if (!eval_active_vel(p_out, gs, v_end, dR_end, min_y_end, min_y_idx)) return false;
        return true;
    }

    static bool edge_in_vec(const std::vector<Edge>& lst, const Edge& e) {
        for (const auto& x : lst) if (x == e) return true;
        return false;
    }

    double min_nonactive_gap(const std::vector<Vec3>& p, double curD,
                             const std::unordered_set<Edge, EdgeHash>& act_set,
                             Edge& col_edge, bool ignore_guards,
                             const std::vector<Vec3>* v_ptr = nullptr,
                             double dRdt_val = 0.0) {
        double gmin = 1e300;
        col_edge = {-1, -1, 0, 0, 0};
        int N = cfg.N, nf = cfg.n_fixed;
        auto eval_cand = [&](const Edge& e, const Vec3& df) {
            double d = norm3(df);
            double g = d - curD;
            if (!sep_edges.empty() && g < 0.0) {
                int si = find_sep(e);
                if (si >= 0) {
                    double g0 = sep_edges[si].second; // < 0
                    bool still_opening = (g >= g0 - 1e-13 * curD);
                    if (still_opening && v_ptr != nullptr && d > 0.0) {
                        double gv = 0.5 * dot3(df * (1.0 / d), (*v_ptr)[e.j] - (*v_ptr)[e.i]);
                        if (gv < dRdt_val - 1e-10) still_opening = false;
                    }
                    if (still_opening) return; // catching up from <eps_act offset, not colliding
                    g = g - g0; // turned around below g0: genuine collision
                }
            }
            if (g < gmin) { gmin = g; col_edge = e; }
        };
        if (cfg.use_images) {
            int mz_lo = (cfg.dim == 3) ? -1 : 0, mz_hi = (cfg.dim == 3) ? 1 : 0;
            for (int i = 0; i < N; ++i)
                for (int j = std::max(i + 1, nf); j < N; ++j)
                    for (int mx = -1; mx <= 1; ++mx)
                    for (int my = -1; my <= 1; ++my)
                    for (int mz = mz_lo; mz <= mz_hi; ++mz) {
                        Edge e{i, j, int8_t(mx), int8_t(my), int8_t(mz)};
                        if (act_set.count(e)) continue;
                        if (ignore_guards && edge_in_vec(guard_edges, e)) continue;
                        Vec3 df = {p[j].x + mx - p[i].x, p[j].y + my - p[i].y, p[j].z + mz - p[i].z};
                        eval_cand(e, df);
                    }
        } else {
            if (need_nlist_rebuild(p, curD)) rebuild_nlist(p, curD);
            for (const auto& pr : nlist) {
                Edge e = make_edge_mic(p, pr.first, pr.second);
                if (act_set.count(e)) continue;
                if (ignore_guards && edge_in_vec(guard_edges, e)) continue;
                Vec3 df = mic3(p[pr.second] - p[pr.first]);
                eval_cand(e, df);
            }
        }
        return gmin;
    }

    double linear_col_lookahead(const std::vector<Vec3>& p, const std::vector<Vec3>& v,
                                double curD, double dRdt,
                                const std::unordered_set<Edge, EdgeHash>& act_set) {
        double smin = 1e300;
        int N = cfg.N, nf = cfg.n_fixed;
        if (cfg.use_images) {
            int mz_lo = (cfg.dim == 3) ? -1 : 0, mz_hi = (cfg.dim == 3) ? 1 : 0;
            for (int i = 0; i < N; ++i)
                for (int j = std::max(i + 1, nf); j < N; ++j)
                    for (int mx = -1; mx <= 1; ++mx)
                    for (int my = -1; my <= 1; ++my)
                    for (int mz = mz_lo; mz <= mz_hi; ++mz) {
                        Edge e{i, j, int8_t(mx), int8_t(my), int8_t(mz)};
                        if (act_set.count(e) || edge_in_vec(guard_edges, e)) continue;
                        Vec3 df = {p[j].x + mx - p[i].x, p[j].y + my - p[i].y, p[j].z + mz - p[i].z};
                        double d = norm3(df);
                        double gdot = dot3(df * (1.0 / d), v[j] - v[i]) - 2.0 * dRdt;
                        if (gdot < -std::max(1e-11, 1e-10 * dRdt)) { double s = (d - curD) / (-gdot); if (s > 0.0 && s < smin) smin = s; }
                    }
        } else {
            if (need_nlist_rebuild(p, curD)) rebuild_nlist(p, curD);
            for (const auto& pr : nlist) {
                Edge e = make_edge_mic(p, pr.first, pr.second);
                if (act_set.count(e) || edge_in_vec(guard_edges, e)) continue;
                Vec3 df = mic3(p[pr.second] - p[pr.first]);
                double d = norm3(df);
                double gdot = dot3(df * (1.0 / d), v[pr.second] - v[pr.first]) - 2.0 * dRdt;
                if (gdot < -std::max(1e-11, 1e-10 * dRdt)) { double s = (d - curD) / (-gdot); if (s > 0.0 && s < smin) smin = s; }
            }
        }
        return smin;
    }

    bool try_exact_straight_step(const GlobalState& gs, const std::vector<Vec3>& v, double dRdt,
                                 const std::unordered_set<Edge, EdgeHash>& act_set) {
        for (const auto& ac : gs.comps) if (ac.edges.size() > 1) return false;
        double smin = 1e300;
        int N = cfg.N, nf = cfg.n_fixed;
        auto check_pair = [&](const Edge& e, const Vec3& dr) {
            if (act_set.count(e)) return;
            Vec3 dv = v[e.j] - v[e.i];
            double A = norm2(dv) - 4.0 * dRdt * dRdt;
            double B = dot3(dr, dv) - 2.0 * D * dRdt;
            double C = norm2(dr) - D * D;
            if (C <= 0.0) return;
            double s = 1e300;
            if (std::abs(A) < 1e-14) { if (B < 0.0) s = -C / (2.0 * B); }
            else {
                double disc = B * B - A * C;
                if (disc >= 0.0) {
                    double sq = std::sqrt(disc);
                    double r1 = (-B - sq) / A, r2 = (-B + sq) / A;
                    if (r1 > 1e-15 && r1 < s) s = r1;
                    if (r2 > 1e-15 && r2 < s) s = r2;
                }
            }
            if (s > 0.0 && s < smin) smin = s;
        };
        if (cfg.use_images) {
            int mz_lo = (cfg.dim == 3) ? -1 : 0, mz_hi = (cfg.dim == 3) ? 1 : 0;
            for (int i = 0; i < N; ++i)
                for (int j = std::max(i + 1, nf); j < N; ++j)
                    for (int mx = -1; mx <= 1; ++mx)
                    for (int my = -1; my <= 1; ++my)
                    for (int mz = mz_lo; mz <= mz_hi; ++mz)
                        check_pair({i, j, int8_t(mx), int8_t(my), int8_t(mz)},
                                   {pos[j].x + mx - pos[i].x, pos[j].y + my - pos[i].y, pos[j].z + mz - pos[i].z});
        } else {
            for (int i = 0; i < N; ++i)
                for (int j = std::max(i + 1, nf); j < N; ++j)
                    check_pair(make_edge_mic(pos, i, j), mic3(pos[j] - pos[i]));
        }
        if (smin > 1e100) return false;
        for (int i = nf; i < N; ++i) {
            pos[i] += v[i] * smin;
            if (!cfg.use_images) {
                pos[i].x = wrap1(pos[i].x); pos[i].y = wrap1(pos[i].y);
                if (cfg.dim == 3) pos[i].z = wrap1(pos[i].z);
            }
        }
        D = compute_min_dist(pos);
        guard_edges.clear();
        ++n_events; ++n_col; ++n_steps;
        return true;
    }

    double phi_of(double curD) const {
        double r = 0.5 * curD;
        int nc = cfg.N - cfg.n_fixed;
        return (cfg.dim == 3) ? nc * (4.0 / 3.0) * M_PI * r * r * r : nc * M_PI * r * r;
    }

    void run() {
        auto tw0 = std::chrono::steady_clock::now();
        if (!cfg.init_file.empty()) {
            if (!load_init(cfg.init_file)) { std::cerr << "Failed to load init\n"; std::exit(1); }
        } else init_random();
        D = compute_min_dist(pos);
        if (!cfg.use_images) rebuild_nlist(pos, D);

        std::ofstream trace_f;
        if (cfg.trace && !cfg.out_csv.empty()) {
            trace_f.open(cfg.out_csv);
            trace_f << "step,events,D,phi,dRdt,n_active,n_comp\n";
        }

        GlobalState gs;
        std::unordered_set<Edge, EdgeHash> act_set;
        std::vector<Edge> warm_B;
        bool need_qp = true;
        int n_stuck = 0;
        int n_zeno = 0;
        int zeno_max_nB = 0;
        double zeno_D0 = 0.0;
        std::vector<Edge> force_in_E; // second-order blocking contacts (already in E with g.v=dRdt, g''<0)
        Edge last_col_edge = {-1, -1, 0, 0, 0};

        for (long long iter = 0; iter < cfg.max_events; ++iter) {
            if (need_qp) {
                // Recompute D from ALL pairs after any event (never let 1e-11 slip drop |B|!)
                D = compute_min_dist(pos);
                std::vector<Edge> E = collect_active_edges(pos, D, cfg.eps_act);
                if (!guard_edges.empty()) {
                    std::vector<Edge> Efilt;
                    for (const auto& e : E) if (!edge_in_vec(guard_edges, e)) Efilt.push_back(e);
                    if (!Efilt.empty()) E = std::move(Efilt);
                }
                std::vector<Edge> wb = warm_B;
                if (!force_in_E.empty()) {
                    for (const auto& fe : force_in_E) {
                        if (!edge_in_vec(E, fe)) E.push_back(fe);
                        if (!edge_in_vec(wb, fe)) wb.push_back(fe);
                    }
                }
                gs = solve_global_qp(pos, E, wb, vel);
                // If a second-order blocking contact was forced into E but QP dropped it (lambda=0 at s=0),
                // keep it inside gs directly if the extended corral stays SPD and non-violating!
                if (!force_in_E.empty() && !gs.jammed) {
                    std::vector<Edge> ext = gs.all_edges;
                    bool added = false;
                    for (const auto& fe : force_in_E) {
                        if (!edge_in_vec(ext, fe)) { ext.push_back(fe); added = true; }
                    }
                    if (added) {
                        // Rebuild single-state gs with ext only if all components remain valid in eval_active_vel
                        GlobalState gs_try;
                        std::unordered_set<Edge, EdgeHash> ext_set(ext.begin(), ext.end());
                        std::vector<int> par(cfg.N); std::iota(par.begin(), par.end(), 0);
                        auto findp = [&](int x){ while (par[x]!=x){par[x]=par[par[x]]; x=par[x];} return x; };
                        for (const auto& e : ext) if (e.i>=cfg.n_fixed && e.j>=cfg.n_fixed) {
                            int a=findp(e.i), b=findp(e.j); if (a!=b) par[b]=a;
                        }
                        std::vector<int> r2c(cfg.N, -1);
                        for (const auto& e : ext) {
                            int rep = (e.i>=cfg.n_fixed) ? findp(e.i) : findp(e.j);
                            if (r2c[rep] < 0) { r2c[rep] = int(gs_try.comps.size()); gs_try.comps.emplace_back(); }
                            gs_try.comps[r2c[rep]].edges.push_back(e);
                        }
                        for (auto& ac : gs_try.comps) {
                            std::vector<int> sv(cfg.N, 0);
                            for (const auto& e : ac.edges) {
                                if (e.i>=cfg.n_fixed && !sv[e.i]) { sv[e.i]=1; ac.verts.push_back(e.i); }
                                if (e.j>=cfg.n_fixed && !sv[e.j]) { sv[e.j]=1; ac.verts.push_back(e.j); }
                                gs_try.all_edges.push_back(e);
                            }
                        }
                        std::vector<Vec3> v_try; double dR_try = 0.0, my_try = 0.0; int myi_try = -1;
                        if (eval_active_vel(pos, gs_try, v_try, dR_try, my_try, myi_try) && my_try >= -1e-9) {
                            gs = std::move(gs_try);
                            vel.swap(v_try);
                            gs.dRdt = dR_try;
                        }
                    }
                    force_in_E.clear();
                }
                if (!guard_edges.empty() && !gs.jammed) {
                    bool violated = false;
                    for (const auto& ge : guard_edges) {
                        Vec3 n; double d; edge_geom(pos, ge, cfg.use_images, n, d);
                        if ((d - D) / D <= cfg.eps_act * 2.0) {
                            double gv = 0.5 * dot3(n, vel[ge.j] - vel[ge.i]);
                            if (gv < gs.dRdt - 1e-10) { violated = true; break; }
                        }
                    }
                    if (violated) {
                        guard_edges.clear();
                        E = collect_active_edges(pos, D, cfg.eps_act);
                        gs = solve_global_qp(pos, E, warm_B, vel);
                    }
                }
                warm_B = gs.all_edges;
                act_set.clear();
                act_set.insert(gs.all_edges.begin(), gs.all_edges.end());
                init_E_set.clear();
                init_E_set.insert(E.begin(), E.end());
                sep_edges.clear();
                if (!gs.jammed && !gs.all_edges.empty()) {
                    double dB_sum = 0.0;
                    for (const auto& e : gs.all_edges) { Vec3 n; double d; edge_geom(pos, e, cfg.use_images, n, d); dB_sum += d; }
                    double D_B_mean = dB_sum / gs.all_edges.size();
                    for (const auto& e : E) {
                        if (act_set.count(e)) continue;
                        Vec3 n; double d; edge_geom(pos, e, cfg.use_images, n, d);
                        double gv = 0.5 * dot3(n, vel[e.j] - vel[e.i]);
                        if (d < D_B_mean && gv > gs.dRdt + 1e-11) {
                            sep_edges.push_back({e, d - D_B_mean});
                        }
                    }
                }
                need_qp = false;

                if (gs.jammed) {
                    if (!guard_edges.empty()) { guard_edges.clear(); need_qp = true; continue; }
                    if (cfg.verbose) {
                        std::cerr << "JAMMED ev=" << n_events << " D=" << std::setprecision(15) << D
                                  << " phi=" << phi_of(D) << " dRdt=" << gs.dRdt << " |B|=" << gs.all_edges.size() << "\n";
                    }
                    break;
                }
                if (trace_f.is_open() && (n_events % 50 == 0 || n_events < 20))
                    trace_f << n_steps << "," << n_events << "," << std::setprecision(15) << D << ","
                            << phi_of(D) << "," << gs.dRdt << "," << gs.all_edges.size() << "," << gs.comps.size() << "\n";
                if (cfg.verbose && (n_events % 500 == 0))
                    std::cerr << "ev=" << n_events << " phi=" << std::setprecision(8) << phi_of(D)
                              << " D=" << D << " dRdt=" << gs.dRdt << " |B|=" << gs.all_edges.size()
                              << " comps=" << gs.comps.size() << "\n";
            }

            if (guard_edges.empty() && try_exact_straight_step(gs, vel, gs.dRdt, act_set)) {
                need_qp = true; n_stuck = 0; continue;
            }

            auto trk0 = std::chrono::steady_clock::now();
            double slin = linear_col_lookahead(pos, vel, D, gs.dRdt, act_set);
            double h = cfg.h_max * D;
            if (slin < 1e100) h = std::min(h, 1.05 * slin);
            if (cfg.ed_finite && gs.dRdt > 0.0) h = std::min(h, cfg.ed_tint * D / (2.0 * gs.dRdt));
            if (h < 1e-15 * D) h = 1e-15 * D;

            std::vector<Vec3> p_cand, v_end;
            double D_cand = D, pre_spread = 0.0, dR_end = gs.dRdt, min_y = 1.0;
            int min_y_idx = -1;
            bool step_ok = false;
            for (int cut = 0; cut < 25; ++cut) {
                step_ok = rk4_step(pos, vel, gs, h, p_cand, D_cand, pre_spread, v_end, dR_end, min_y, min_y_idx);
                if (step_ok && pre_spread <= 1e-5 && D_cand >= D * (1.0 - 1e-12)) break;
                h *= 0.5;
                step_ok = false;
            }
            if (!step_ok) {
                guard_edges.clear();
                if (++n_stuck > 20) {
                    std::cerr << "WARNING: stalled at phi=" << phi_of(D) << " dRdt=" << gs.dRdt << "\n";
                    break;
                }
                need_qp = true; continue;
            }
            n_stuck = 0;
            if (need_nlist_rebuild(p_cand, D_cand)) rebuild_nlist(p_cand, D_cand);

            Edge col_e;
            double gmin = min_nonactive_gap(p_cand, D_cand, act_set, col_e, true, &v_end, dR_end);
            bool has_col = (gmin < -1e-13 * D_cand);
            bool has_brk = (min_y < -1e-14);
            bool guard_hit = false;
            if (!guard_edges.empty()) {
                for (const auto& ge : guard_edges) {
                    Vec3 n; double d; edge_geom(p_cand, ge, cfg.use_images, n, d);
                    if (d - D_cand < -1e-13 * D_cand) { guard_hit = true; has_col = true; break; }
                }
            }
            t_rk += std::chrono::duration<double>(std::chrono::steady_clock::now() - trk0).count();

            if (!has_col && !has_brk) {
                bool just_touched = (gmin <= cfg.eps_act * 0.5 * D_cand) && !init_E_set.count(col_e);
                pos.swap(p_cand);
                if (!cfg.use_images) {
                    for (int i = cfg.n_fixed; i < cfg.N; ++i) {
                        pos[i].x = wrap1(pos[i].x); pos[i].y = wrap1(pos[i].y);
                        if (cfg.dim == 3) pos[i].z = wrap1(pos[i].z);
                    }
                }
                D = D_cand; vel.swap(v_end); gs.dRdt = dR_end; ++n_steps;
                if (!sep_edges.empty()) {
                    std::vector<std::pair<Edge, double>> keep_sep;
                    for (const auto& se : sep_edges) {
                        Vec3 n; double d; edge_geom(pos, se.first, cfg.use_images, n, d);
                        if (d < D) keep_sep.push_back({se.first, std::max(se.second, d - D)});
                    }
                    sep_edges.swap(keep_sep);
                }
                if (!guard_edges.empty()) {
                    std::vector<Edge> keep;
                    for (const auto& ge : guard_edges) {
                        Vec3 n; double d; edge_geom(pos, ge, cfg.use_images, n, d);
                        if ((d - D) / D <= 5.0 * cfg.eps_act) keep.push_back(ge);
                    }
                    guard_edges.swap(keep);
                }
                if (just_touched) { ++n_events; ++n_col; need_qp = true; }
                continue;
            }

            auto tb0 = std::chrono::steady_clock::now();
            double lo = 0.0, hi = h;
            if (has_col) {
                Edge dummy_e;
                double D0_ref = D;
                if (!gs.all_edges.empty()) {
                    double ds = 0.0;
                    for (const auto& e : gs.all_edges) { Vec3 n; double d; edge_geom(pos, e, cfg.use_images, n, d); ds += d; }
                    D0_ref = ds / gs.all_edges.size();
                }
                double g0 = min_nonactive_gap(pos, D0_ref, act_set, dummy_e, !guard_hit, &vel, gs.dRdt);
                double glo = g0, ghi = gmin;
                std::vector<Vec3> p_lo, v_lo, p_hi = p_cand, v_hi = v_end;
                double D_lo = D, dR_lo = gs.dRdt, my_lo = 1.0;
                double D_hi = D_cand, dR_hi = dR_end, my_hi = min_y;
                int myi_lo = -1, myi_hi = min_y_idx;
                Edge ce_lo = {-1, -1, 0, 0, 0};
                bool got_lo = false, got_hi = true;
                int side = 0;
                double target_pos = std::min(0.25 * cfg.eps_act, 1e-11);
                for (int bit = 0; bit < 48; ++bit) {
                    double mid = 0.5 * (lo + hi);
                    if (glo > 0.0 && ghi < 0.0) {
                        double alpha = glo / (glo - ghi);
                        if (alpha > 0.01 && alpha < 0.99) mid = lo + alpha * (hi - lo);
                    }
                    std::vector<Vec3> pm, vm; double Dm, ps, dRm, mym; int myim;
                    if (!rk4_step(pos, vel, gs, mid, pm, Dm, ps, vm, dRm, mym, myim)) { hi = mid; got_hi = false; continue; }
                    if (need_nlist_rebuild(pm, Dm)) rebuild_nlist(pm, Dm);
                    Edge ce;
                    double gm = min_nonactive_gap(pm, Dm, act_set, ce, !guard_hit, &vm, dRm);
                    if (gm < -1e-14 * Dm) {
                        hi = mid; ghi = gm;
                        p_hi.swap(pm); v_hi.swap(vm); D_hi = Dm; dR_hi = dRm; my_hi = mym; myi_hi = myim; got_hi = true;
                        col_e = ce;
                        if (side == -1) glo *= 0.5;
                        side = -1;
                    } else {
                        lo = mid; glo = gm; ce_lo = ce;
                        p_lo.swap(pm); v_lo.swap(vm); D_lo = Dm; dR_lo = dRm; my_lo = mym; myi_lo = myim; got_lo = true;
                        if (gm <= target_pos * Dm && (ce == col_e || !init_E_set.count(ce))) break;
                        if (side == +1) ghi *= 0.5;
                        side = +1;
                    }
                    if (hi - lo <= 1e-13 * std::max(h, D)) break;
                }
                if (got_lo && glo <= 0.5 * cfg.eps_act * D_lo && (ce_lo == col_e || !init_E_set.count(ce_lo))) {
                    hi = lo;
                    p_cand.swap(p_lo); v_end.swap(v_lo); D_cand = D_lo; dR_end = dR_lo; min_y = my_lo; min_y_idx = myi_lo;
                } else if (got_hi) {
                    p_cand.swap(p_hi); v_end.swap(v_hi); D_cand = D_hi; dR_end = dR_hi; min_y = my_hi; min_y_idx = myi_hi;
                } else {
                    rk4_step(pos, vel, gs, hi, p_cand, D_cand, pre_spread, v_end, dR_end, min_y, min_y_idx);
                }
                has_brk = (min_y < -1e-14);
            }
            if (has_brk) {
                double blo = 0.0, bhi = hi;
                int brk_idx_final = min_y_idx;
                bool got_bhi = false;
                for (int bit = 0; bit < 28; ++bit) {
                    double mid = 0.5 * (blo + bhi);
                    std::vector<Vec3> pm, vm; double Dm, ps, dRm, mym; int myim;
                    if (!rk4_step(pos, vel, gs, mid, pm, Dm, ps, vm, dRm, mym, myim)) { bhi = mid; continue; }
                    if (mym < 0.0) { bhi = mid; brk_idx_final = myim; p_cand.swap(pm); v_end.swap(vm); D_cand = Dm; dR_end = dRm; min_y = mym; got_bhi = true; }
                    else blo = mid;
                    if (bhi - blo <= 1e-10 * std::max(h, D)) break;
                }
                if (!got_bhi) rk4_step(pos, vel, gs, bhi, p_cand, D_cand, pre_spread, v_end, dR_end, min_y, min_y_idx);
                pos.swap(p_cand);
                if (!cfg.use_images) {
                    for (int i = cfg.n_fixed; i < cfg.N; ++i) {
                        pos[i].x = wrap1(pos[i].x); pos[i].y = wrap1(pos[i].y);
                        if (cfg.dim == 3) pos[i].z = wrap1(pos[i].z);
                    }
                }
                D = D_cand;
                if (brk_idx_final >= 0 && brk_idx_final < int(gs.all_edges.size()))
                    guard_edges.push_back(gs.all_edges[brk_idx_final]);
                ++n_events; ++n_brk; ++n_steps; need_qp = true;
            } else {
                pos.swap(p_cand);
                if (!cfg.use_images) {
                    for (int i = cfg.n_fixed; i < cfg.N; ++i) {
                        pos[i].x = wrap1(pos[i].x); pos[i].y = wrap1(pos[i].y);
                        if (cfg.dim == 3) pos[i].z = wrap1(pos[i].z);
                    }
                }
                D = compute_min_dist(pos);
                if (guard_hit) guard_edges.clear();
                // Detect true tangent / Zeno chatter (tiny steps with negligible dD AND no contact-set growth)
                int cur_nB = int(gs.all_edges.size());
                if (hi < 1e-7 * D) {
                    if (n_zeno == 0) { zeno_D0 = D; zeno_max_nB = cur_nB; }
                    if (cur_nB > zeno_max_nB) {
                        // Healthy contact cascade adding new active contacts: not a Zeno stall!
                        zeno_max_nB = cur_nB;
                        n_zeno = 1;
                        zeno_D0 = D;
                    } else if (++n_zeno >= std::max(120, 2 * cfg.N) && (D - zeno_D0) < 1e-7 * D) {
                        if (cfg.verbose) std::cerr << "ZENO_STALL ev=" << n_events << " phi=" << phi_of(D) << " dRdt=" << gs.dRdt << "\n";
                        gs.jammed = false;
                        n_stuck = 999;
                        break;
                    }
                    if (hi < 1e-10 * D && col_e.i >= 0 && col_e == last_col_edge) {
                        Vec3 nc; double dc; edge_geom(pos, col_e, cfg.use_images, nc, dc);
                        if ((dc - D) / D <= 2.0 * cfg.eps_act) force_in_E.push_back(col_e);
                    }
                } else {
                    n_zeno = 0;
                    zeno_max_nB = 0;
                }
                last_col_edge = col_e;
                ++n_events; ++n_col; ++n_steps; need_qp = true;
            }
            t_bis += std::chrono::duration<double>(std::chrono::steady_clock::now() - tb0).count();
        }

        D = compute_min_dist(pos);
        if (trace_f.is_open())
            trace_f << n_steps << "," << n_events << "," << std::setprecision(15) << D << ","
                    << phi_of(D) << "," << gs.dRdt << "," << gs.all_edges.size() << "," << gs.comps.size() << "\n";
        if (!cfg.out_config.empty()) save_config(cfg.out_config);

        double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - tw0).count();
        std::cout << std::setprecision(15)
                  << "RESULT N=" << cfg.N << " dim=" << cfg.dim << " seed=" << cfg.seed
                  << " D=" << D << " R=" << (0.5 * D) << " phi=" << phi_of(D)
                  << " dRdt=" << gs.dRdt << " jammed=" << (gs.jammed ? 1 : (n_stuck == 999 ? 2 : 0))
                  << " events=" << n_events << " cols=" << n_col << " brks=" << n_brk
                  << " steps=" << n_steps << " qps=" << n_qp_calls
                  << " nB=" << gs.all_edges.size() << " wall=" << wall << "\n";
        if (cfg.prof) {
            std::cerr << std::setprecision(4)
                      << "PROF t_qp=" << t_qp << "s t_rk=" << t_rk << "s t_bis=" << t_bis
                      << "s qp_chols=" << csolver.n_chol << " refactors=" << n_refactors
                      << " pcg_calls=" << n_pcg_calls << " pcg_iters=" << n_pcg_iters << "\n";
        }
    }
};

int main(int argc, char** argv) {
    Config cfg;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--N" && i + 1 < argc) cfg.N = std::stoi(argv[++i]);
        else if (a == "--dim" && i + 1 < argc) cfg.dim = std::stoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) cfg.seed = std::stoull(argv[++i]);
        else if (a == "--images") cfg.use_images = true;
        else if (a == "--nfixed" && i + 1 < argc) cfg.n_fixed = std::stoi(argv[++i]);
        else if (a == "--eps-act" && i + 1 < argc) cfg.eps_act = std::stod(argv[++i]);
        else if (a == "--eps-jam" && i + 1 < argc) cfg.eps_jam = std::stod(argv[++i]);
        else if (a == "--hmax" && i + 1 < argc) cfg.h_max = std::stod(argv[++i]);
        else if (a == "--max-events" && i + 1 < argc) cfg.max_events = std::stoll(argv[++i]);
        else if (a == "--init" && i + 1 < argc) cfg.init_file = argv[++i];
        else if (a == "--out" && i + 1 < argc) cfg.out_config = argv[++i];
        else if (a == "--trace" && i + 1 < argc) { cfg.trace = true; cfg.out_csv = argv[++i]; }
        else if (a == "--ed-tint" && i + 1 < argc) { cfg.ed_finite = true; cfg.ed_tint = std::stod(argv[++i]); }
        else if (a == "--verbose") cfg.verbose = true;
        else if (a == "--prof") cfg.prof = true;
        else { std::cerr << "Unknown arg: " << a << "\n"; return 1; }
    }
    VAMaxEngine eng(cfg);
    eng.run();
    return 0;
}
