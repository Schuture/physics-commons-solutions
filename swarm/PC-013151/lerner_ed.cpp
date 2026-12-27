// lerner_ed.cpp — Independent finite-step overdamped isotropic-growth Lerner event-driven (ED)
// integrator for N frictionless hard spheres in a 3D periodic cubic box [0,1)^3.
//
// Completely independent of va_max.cpp:
//   - No Wolfe convex-hull QP, no RK4, no Newton manifold projection, no force-breaking bisection.
//   - Solves the primal overdamped contact-force Linear Complementarity Problem (LCP):
//         u = M^T f,   f >= 0,   M u >= 1,   f^T (M u - 1) = 0,
//     where (M u)_e = (u_j - u_i) . n_ij for active contacts e = (i,j) and D_dot = 1
//     (fractional growth rate gamma_dot = D_dot / D = 1 / D), using Projected Gauss-Seidel
//     warm-start + active-set principal pivoting with pivoted Gaussian elimination (no LAPACK).
//   - Advances via finite-step straight-line Euler trajectories:
//         x_i(t + dt) = x_i(t) + u_i dt,   D(t + dt) = D(t) + dt,
//     with exact quadratic collision prediction over all non-active pairs and maximum
//     fractional growth interval dt <= tint * D (Charbonneau & Morse 2023 Sec. II.D,
//     Lerner, During & Wyart 2012/2013).
//   - Because (u_j - u_i).n_ij >= 1 on every active contact, |r_ij + (u_j-u_i)dt|^2 - (D+dt)^2
//     = |w_perp|^2 dt^2 >= 0 identically: straight Euler steps are strictly overlap-free without
//     manifold projection, opening curved contacts by O(dt^2) and re-colliding as a polygonal
//     event-driven trajectory that converges to continuous-time VA-max as tint -> 0.
//
// Build: g++ -O3 -std=c++17 -march=native -Wall -Wextra -o lerner_ed lerner_ed.cpp -lm

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

struct V3 {
    double x, y, z;
    V3 operator+(const V3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    V3 operator-(const V3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    V3 operator*(double s) const { return {x * s, y * s, z * s}; }
    V3& operator+=(const V3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    V3& operator-=(const V3& o) { x -= o.x; y -= o.y; z -= o.z; return *this; }
};
static inline double vdot(const V3& a, const V3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static inline double vnorm2(const V3& a) { return vdot(a, a); }
static inline double vnorm(const V3& a) { return std::sqrt(vnorm2(a)); }
static inline double wrap1(double x) {
    x -= std::floor(x);
    if (x >= 1.0) x -= 1.0;
    if (x < 0.0) x += 1.0;
    return x;
}
static inline V3 mic(const V3& d) {
    return {d.x - std::round(d.x), d.y - std::round(d.y), d.z - std::round(d.z)};
}

// Identical splitmix64 Poisson initial condition generator to match seeds across protocols
static inline double u01_sm64(uint64_t& st) {
    st += 0x9e3779b97f4a7c15ULL;
    uint64_t z = st;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    z = z ^ (z >> 31);
    return (z >> 11) * (1.0 / 9007199254740992.0);
}

struct Contact {
    int i, j;
    V3 n; // unit vector from i to j
    double d;
};

// Pivoted Gaussian elimination for dense k x k linear system A x = b
static bool dense_solve(int k, std::vector<double> A, std::vector<double> b, std::vector<double>& x) {
    for (int col = 0; col < k; ++col) {
        int piv = col;
        double best = std::abs(A[size_t(col) * k + col]);
        for (int r = col + 1; r < k; ++r) {
            double v = std::abs(A[size_t(r) * k + col]);
            if (v > best) { best = v; piv = r; }
        }
        if (best < 1e-14) return false;
        if (piv != col) {
            for (int c = col; c < k; ++c) std::swap(A[size_t(col) * k + c], A[size_t(piv) * k + c]);
            std::swap(b[col], b[piv]);
        }
        double inv = 1.0 / A[size_t(col) * k + col];
        for (int r = col + 1; r < k; ++r) {
            double f = A[size_t(r) * k + col] * inv;
            if (f == 0.0) continue;
            A[size_t(r) * k + col] = 0.0;
            for (int c = col + 1; c < k; ++c) A[size_t(r) * k + c] -= f * A[size_t(col) * k + c];
            b[r] -= f * b[col];
        }
    }
    x.assign(k, 0.0);
    for (int i = k - 1; i >= 0; --i) {
        double s = b[i];
        for (int c = i + 1; c < k; ++c) s -= A[size_t(i) * k + c] * x[c];
        x[i] = s / A[size_t(i) * k + i];
        if (!std::isfinite(x[i])) return false;
    }
    return true;
}

// Compute u = M^T f (overdamped velocities from contact forces f)
static void compute_u(int N, const std::vector<Contact>& C, const std::vector<double>& f, std::vector<V3>& u) {
    u.assign(N, {0.0, 0.0, 0.0});
    for (size_t e = 0; e < C.size(); ++e) {
        if (f[e] == 0.0) continue;
        V3 fv = C[e].n * f[e];
        u[C[e].i] -= fv;
        u[C[e].j] += fv;
    }
}

// Solve the overdamped hard-sphere contact-force LCP:
//   f >= 0,  M M^T f >= 1,  f^T (M M^T f - 1) = 0
// Equivalently: minimize 0.5 ||M^T f||^2 - 1^T f  over f >= 0.
// Returns true if finite motion exists (u filled, dRdt_eff = 0.5 / ||u||);
// returns false if jammed (||M^T f|| / sum(f) <= 2*eps_jam, i.e., diverging pressure).
static bool solve_lcp_forces(int N, const std::vector<Contact>& C, double eps_jam,
                             std::vector<double>& f, std::vector<V3>& u, double& dRdt_eff) {
    int m = int(C.size());
    f.assign(m, 0.0);
    u.assign(N, {0.0, 0.0, 0.0});
    if (m == 0) { dRdt_eff = 0.0; return false; }

    // 1. Projected Gauss-Seidel (PGS) warm-up (exact O(m) per sweep via incremental u)
    // Note diagonal A_ee = 2.0 for every pair of moving spheres.
    for (int sweep = 0; sweep < 40; ++sweep) {
        double max_chg = 0.0;
        for (int e = 0; e < m; ++e) {
            double mu_e = vdot(C[e].n, u[C[e].j] - u[C[e].i]);
            double df = (1.0 - mu_e) * 0.5;
            double fnew = std::max(0.0, f[e] + df);
            double d = fnew - f[e];
            if (d != 0.0) {
                f[e] = fnew;
                V3 dv = C[e].n * d;
                u[C[e].i] -= dv;
                u[C[e].j] += dv;
                max_chg = std::max(max_chg, std::abs(d));
            }
        }
        if (max_chg < 1e-13) break;
    }

    // Check if PGS already indicates jamming (huge force sum / tiny ||u||/sum(f))
    auto check_jam_from_f = [&]() -> bool {
        double sf = 0.0;
        for (double v : f) sf += v;
        if (sf <= 0.0) return false;
        double u2 = 0.0;
        for (const auto& ui : u) u2 += vnorm2(ui);
        double un = std::sqrt(u2);
        // Since min ||M^T (f/sf)|| = un/sf = 2 * ||p||, jammed iff un/sf <= 2*eps_jam
        if (un / sf <= 2.0 * eps_jam) {
            dRdt_eff = 0.5 * (un / sf);
            return true;
        }
        return false;
    };

    // 2. Active-set principal pivoting on F = {e : f_e > 0}
    std::vector<int> F;
    std::vector<uint8_t> inF(m, 0);
    for (int e = 0; e < m; ++e) {
        if (f[e] > 1e-13) { F.push_back(e); inF[e] = 1; }
    }
    if (F.empty()) { F.push_back(0); inF[0] = 1; f[0] = 0.5; compute_u(N, C, f, u); }

    auto build_subA = [&](const std::vector<int>& idx, std::vector<double>& A) {
        int k = int(idx.size());
        A.assign(size_t(k) * k, 0.0);
        for (int a = 0; a < k; ++a) {
            const auto& ca = C[idx[a]];
            A[size_t(a) * k + a] = 2.0;
            for (int b = a + 1; b < k; ++b) {
                const auto& cb = C[idx[b]];
                double s = 0.0;
                if (ca.i == cb.i) s += 1.0;
                if (ca.i == cb.j) s -= 1.0;
                if (ca.j == cb.i) s -= 1.0;
                if (ca.j == cb.j) s += 1.0;
                if (s != 0.0) {
                    double val = s * vdot(ca.n, cb.n);
                    A[size_t(a) * k + b] = val;
                    A[size_t(b) * k + a] = val;
                }
            }
        }
    };

    bool solved = false;
    int max_outer = std::max(300, 10 * m);
    for (int outer = 0; outer < max_outer; ++outer) {
        // Inner active-set solve: find f_F > 0 solving A_FF f_F = 1_F
        bool inner_ok = false;
        for (int inner = 0; inner < 4 * m + 20; ++inner) {
            if (F.empty()) break;
            int k = int(F.size());
            std::vector<double> A, rhs(k, 1.0), ft;
            build_subA(F, A);
            bool ok = dense_solve(k, A, rhs, ft);
            if (!ok) {
                // Singular A_FF: could be jammed (0 in conv) or affine dependence.
                // Check via regularized solve (A + ridge*I) ft = 1.
                bool rok = false;
                for (double ridge : {1e-12, 1e-10, 1e-8}) {
                    std::vector<double> Ar = A;
                    for (int a = 0; a < k; ++a) Ar[size_t(a) * k + a] += ridge;
                    if (dense_solve(k, Ar, rhs, ft)) { rok = true; break; }
                }
                if (!rok) break;
                // Check if ft is all positive and sum(ft) huge -> jammed!
                double sft = 0.0, fmin = 1e300;
                for (double v : ft) { sft += v; fmin = std::min(fmin, v); }
                if (fmin > 0.0 && sft > 0.25 / (eps_jam * eps_jam)) {
                    f.assign(m, 0.0);
                    for (int a = 0; a < k; ++a) f[F[a]] = ft[a];
                    compute_u(N, C, f, u);
                    if (check_jam_from_f()) return false;
                }
            }
            bool all_pos = true;
            for (double v : ft) if (v <= 1e-13) { all_pos = false; break; }
            if (all_pos) {
                f.assign(m, 0.0);
                for (int a = 0; a < k; ++a) f[F[a]] = ft[a];
                compute_u(N, C, f, u);
                inner_ok = true;
                break;
            }
            // Move along segment f -> ft to first zero boundary
            double alpha = 1.0;
            int drop = -1;
            for (int a = 0; a < k; ++a) {
                if (ft[a] <= 1e-13) {
                    double cur = f[F[a]];
                    double denom = cur - ft[a];
                    double t = (denom > 0.0) ? (cur / denom) : 0.0;
                    if (t < alpha || drop < 0) { alpha = t; drop = a; }
                }
            }
            if (drop < 0) break;
            alpha = std::max(0.0, std::min(1.0, alpha));
            std::vector<int> nF;
            for (int a = 0; a < k; ++a) {
                double nv = (1.0 - alpha) * f[F[a]] + alpha * ft[a];
                if (a != drop && nv > 1e-13) {
                    f[F[a]] = nv;
                    nF.push_back(F[a]);
                } else {
                    f[F[a]] = 0.0;
                    inF[F[a]] = 0;
                }
            }
            F.swap(nF);
            compute_u(N, C, f, u);
        }

        if (!inner_ok) break;
        if (check_jam_from_f()) return false;

        // Check LCP feasibility M u >= 1 on all contacts
        double gmin = 1e300;
        int best_e = -1;
        for (int e = 0; e < m; ++e) {
            double g = vdot(C[e].n, u[C[e].j] - u[C[e].i]) - 1.0;
            if (g < gmin) { gmin = g; best_e = e; }
        }
        if (gmin >= -1e-10) { solved = true; break; }
        if (best_e < 0 || inF[best_e]) break;
        F.push_back(best_e);
        inF[best_e] = 1;
    }

    // Fallback: extended PGS (converges monotonically on any PSD LCP, detects jamming cleanly)
    if (!solved) {
        for (int sweep = 0; sweep < 200000; ++sweep) {
            double max_viol = 0.0;
            for (int e = 0; e < m; ++e) {
                double mu_e = vdot(C[e].n, u[C[e].j] - u[C[e].i]);
                double df = (1.0 - mu_e) * 0.5;
                double fnew = std::max(0.0, f[e] + df);
                double d = fnew - f[e];
                if (d != 0.0) {
                    f[e] = fnew;
                    V3 dv = C[e].n * d;
                    u[C[e].i] -= dv;
                    u[C[e].j] += dv;
                }
                if (mu_e < 1.0) max_viol = std::max(max_viol, 1.0 - mu_e);
            }
            if ((sweep & 255) == 255) {
                compute_u(N, C, f, u);
                if (check_jam_from_f()) return false;
            }
            if (max_viol < 1e-10) { solved = true; break; }
        }
    }

    compute_u(N, C, f, u);
    if (check_jam_from_f()) return false;
    double u2 = 0.0;
    for (const auto& ui : u) u2 += vnorm2(ui);
    if (u2 <= 1e-30 || !std::isfinite(u2)) { dRdt_eff = 0.0; return false; }
    dRdt_eff = 0.5 / std::sqrt(u2);
    if (dRdt_eff <= eps_jam) return false;
    return true;
}

static double min_pair_dist(const std::vector<V3>& pos) {
    int N = int(pos.size());
    double d2min = 1e300;
    for (int i = 0; i < N; ++i)
        for (int j = i + 1; j < N; ++j) {
            double d2 = vnorm2(mic(pos[j] - pos[i]));
            if (d2 < d2min) d2min = d2;
        }
    return std::sqrt(d2min);
}

static double phi3d(int N, double D) {
    double r = 0.5 * D;
    return N * (4.0 / 3.0) * M_PI * r * r * r;
}

static void save_cfg(const std::string& path, const std::vector<V3>& pos, double D) {
    if (path.empty()) return;
    std::ofstream f(path);
    f << std::setprecision(17);
    f << pos.size() << " 3 " << (0.5 * D) << " 0\n";
    for (const auto& p : pos) f << wrap1(p.x) << " " << wrap1(p.y) << " " << wrap1(p.z) << "\n";
}

int main(int argc, char** argv) {
    int N = 32;
    uint64_t seed = 1;
    double tint = 1e-3;      // max fractional diameter growth per straight-line Euler step (dt <= tint * D)
    double eps_act = 1e-10;  // active contact tolerance
    double eps_jam = 1e-9;   // jamming stopping threshold on dR/dt = 0.5 / ||u||
    long long max_steps = 5000000;
    std::string out_path = "";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--N" && i + 1 < argc) N = std::stoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed = std::stoull(argv[++i]);
        else if (a == "--tint" && i + 1 < argc) tint = std::stod(argv[++i]);
        else if (a == "--eps-act" && i + 1 < argc) eps_act = std::stod(argv[++i]);
        else if (a == "--eps-jam" && i + 1 < argc) eps_jam = std::stod(argv[++i]);
        else if (a == "--max-steps" && i + 1 < argc) max_steps = std::stoll(argv[++i]);
        else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
        else { std::cerr << "Unknown arg: " << a << "\n"; return 1; }
    }

    auto t0 = std::chrono::steady_clock::now();
    // Same splitmix64 Poisson initialization as va_max.cpp
    uint64_t st = seed * 0xD1B54A32D192ED03ULL + uint64_t(N) * 0x9E3779B97F4A7C15ULL + 1234567ULL;
    std::vector<V3> pos(N);
    for (int i = 0; i < N; ++i) {
        pos[i].x = u01_sm64(st);
        pos[i].y = u01_sm64(st);
        pos[i].z = u01_sm64(st);
    }

    double D = min_pair_dist(pos);
    bool jammed = false;
    double last_dRdt = 0.0;
    long long n_steps = 0, n_cols = 0;
    std::vector<uint8_t> is_act(size_t(N) * N, 0);

    for (long long step = 0; step < max_steps; ++step) {
        D = min_pair_dist(pos);
        double rthr = D * (1.0 + eps_act);
        double rthr2 = rthr * rthr;

        std::vector<Contact> C;
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                V3 r = mic(pos[j] - pos[i]);
                double d2 = vnorm2(r);
                if (d2 <= rthr2) {
                    double d = std::sqrt(d2);
                    C.push_back({i, j, r * (1.0 / d), d});
                    is_act[size_t(i) * N + j] = 1;
                } else {
                    is_act[size_t(i) * N + j] = 0;
                }
            }
        }

        std::vector<double> f;
        std::vector<V3> u;
        double dRdt_eff = 0.0;
        if (!solve_lcp_forces(N, C, eps_jam, f, u, dRdt_eff)) {
            jammed = true;
            last_dRdt = dRdt_eff;
            break;
        }
        last_dRdt = dRdt_eff;

        // Exact quadratic collision prediction over all non-active pairs:
        //   |r + w*dt|^2 = (D + dt)^2  <=>  (|w|^2 - 1)*dt^2 + 2*(r.w - D)*dt + (|r|^2 - D^2) = 0
        double dt_cap = tint * D;
        double dt_col = dt_cap;
        bool hit_col = false;
        std::vector<double> unorm(N);
        for (int i = 0; i < N; ++i) unorm[i] = vnorm(u[i]);
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                if (is_act[size_t(i) * N + j]) continue;
                V3 r = mic(pos[j] - pos[i]);
                double r2 = vnorm2(r);
                double max_reach = D + (unorm[i] + unorm[j] + 1.0) * dt_col;
                if (r2 > max_reach * max_reach) continue;
                double C0 = r2 - D * D;
                if (C0 <= 0.0) continue;
                V3 w = u[j] - u[i];
                double B = vdot(r, w) - D;
                double A = vnorm2(w) - 1.0;
                if (B >= 0.0 && A >= 0.0) continue;
                double dt = 1e300;
                if (std::abs(A) < 1e-15) {
                    if (B < 0.0) dt = -C0 / (2.0 * B);
                } else {
                    double disc = B * B - A * C0;
                    if (disc >= 0.0) {
                        double sq = std::sqrt(disc);
                        double r1 = (-B - sq) / A;
                        double r2_root = (-B + sq) / A;
                        if (r1 > 0.0 && r1 < dt) dt = r1;
                        if (r2_root > 0.0 && r2_root < dt) dt = r2_root;
                    }
                }
                if (dt > 0.0 && dt < dt_col) { dt_col = dt; hit_col = true; }
            }
        }

        double dt = dt_col;
        if (dt > 1e100) break;

        // Straight-line Euler update (strictly overlap-free on active contacts without projection!)
        for (int i = 0; i < N; ++i) {
            pos[i].x = wrap1(pos[i].x + u[i].x * dt);
            pos[i].y = wrap1(pos[i].y + u[i].y * dt);
            pos[i].z = wrap1(pos[i].z + u[i].z * dt);
        }
        D += dt;
        n_steps++;
        if (hit_col) n_cols++;
    }

    D = min_pair_dist(pos);
    save_cfg(out_path, pos, D);
    double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << std::setprecision(15)
              << "RESULT mode=lerner_ed N=" << N << " seed=" << seed
              << " tint=" << tint << " D=" << D << " R=" << (0.5 * D)
              << " phi=" << phi3d(N, D) << " dRdt=" << last_dRdt
              << " jammed=" << (jammed ? 1 : 0)
              << " steps=" << n_steps << " cols=" << n_cols
              << " wall=" << wall << "\n";
    return 0;
}
