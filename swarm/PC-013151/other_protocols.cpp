// other_protocols.cpp — Fast C++17 implementations of comparison compression protocols
// started from the EXACT same Poisson initial coordinates (splitmix64) as va_max.cpp:
//   1. mode=ls   : Fast Lubachevsky-Stillinger event-driven compression (zero or Gaussian init vel)
//   2. mode=ep   : Charbonneau-Morse (2021, 2023) effective-potential (log-gap) crunching + FIRE
//   3. mode=harm : Inflation + harmonic overlap-removal crunching (FIRE or steepest descent)
//
// Build: g++ -O3 -std=c++17 -march=native -o other_protocols other_protocols.cpp -lm

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <queue>
#include <random>
#include <string>
#include <vector>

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
inline double wrap1(double x) { x -= std::floor(x); if (x >= 1.0) x -= 1.0; if (x < 0.0) x += 1.0; return x; }
inline Vec3 mic3(const Vec3& d) { return {d.x - std::round(d.x), d.y - std::round(d.y), d.z - std::round(d.z)}; }

static inline double u01(uint64_t& state) {
    state += 0x9e3779b97f4a7c15ULL;
    uint64_t z = state;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    z = z ^ (z >> 31);
    return (z >> 11) * (1.0 / 9007199254740992.0);
}

static std::vector<Vec3> init_poisson(int N, uint64_t seed) {
    uint64_t st = seed * 0xD1B54A32D192ED03ULL + uint64_t(N) * 0x9E3779B97F4A7C15ULL + 1234567ULL;
    std::vector<Vec3> pos(N);
    for (int i = 0; i < N; ++i) {
        pos[i].x = u01(st);
        pos[i].y = u01(st);
        pos[i].z = u01(st);
    }
    return pos;
}

static double min_dist(const std::vector<Vec3>& pos) {
    int N = int(pos.size());
    double d2min = 1e300;
    for (int i = 0; i < N; ++i)
        for (int j = i + 1; j < N; ++j) {
            double d2 = norm2(mic3(pos[j] - pos[i]));
            if (d2 < d2min) d2min = d2;
        }
    return std::sqrt(d2min);
}

static double phi_3d(int N, double D) {
    double r = 0.5 * D;
    return N * (4.0 / 3.0) * M_PI * r * r * r;
}

static void save_cfg(const std::string& path, const std::vector<Vec3>& pos, double D) {
    if (path.empty()) return;
    std::ofstream f(path);
    f << std::setprecision(17);
    f << pos.size() << " 3 " << (0.5 * D) << " 0\n";
    for (const auto& p : pos) f << wrap1(p.x) << " " << wrap1(p.y) << " " << wrap1(p.z) << "\n";
}

// =========================================================================
// 1. Fast Lubachevsky-Stillinger (LS) event-driven compression
// =========================================================================
struct LSEvent {
    double t;
    int i, j;
    int ci, cj;
    bool operator>(const LSEvent& o) const { return t > o.t; }
};

static void run_ls(int N, uint64_t seed, double gamma, const std::string& vmode,
                   bool thermostat, const std::string& out_path) {
    auto pos = init_poisson(N, seed);
    double D0 = min_dist(pos) * 0.999999;
    std::vector<Vec3> vel(N, {0, 0, 0});
    if (vmode == "gauss") {
        std::mt19937_64 rng(seed * 999983ULL + uint64_t(N) * 31ULL + 7ULL);
        std::normal_distribution<double> nd(0.0, 1.0);
        Vec3 vcm{0, 0, 0};
        for (int i = 0; i < N; ++i) {
            vel[i] = {nd(rng), nd(rng), nd(rng)};
            vcm += vel[i];
        }
        vcm = vcm * (1.0 / N);
        double v2 = 0.0;
        for (int i = 0; i < N; ++i) { vel[i] -= vcm; v2 += norm2(vel[i]); }
        double scale = std::sqrt(N / v2); // v_rms = 1
        for (int i = 0; i < N; ++i) vel[i] = vel[i] * scale;
    }

    double t_now = 0.0;
    double D_now = D0;
    std::vector<int> ncol(N, 0);
    std::priority_queue<LSEvent, std::vector<LSEvent>, std::greater<LSEvent>> pq;

    auto predict = [&](int i, int j) -> double {
        Vec3 r = mic3(pos[j] - pos[i]);
        Vec3 w = vel[j] - vel[i];
        double A = norm2(w) - gamma * gamma;
        double B = dot3(r, w) - D_now * gamma;
        double C = norm2(r) - D_now * D_now;
        if (C < -1e-13 * D_now * D_now) return -1.0; // numerical touch
        if (C <= 0.0) {
            if (B < 0.0) return 0.0;
            return 1e300;
        }
        if (B >= 0.0 && A >= 0.0) return 1e300;
        double disc = B * B - A * C;
        if (disc < 0.0) return 1e300;
        double dt = 1e300;
        if (std::abs(A) < 1e-15) {
            if (B < 0.0) dt = -C / (2.0 * B);
        } else {
            double sq = std::sqrt(disc);
            double r1 = (-B - sq) / A;
            double r2 = (-B + sq) / A;
            if (r1 >= 0.0 && r1 < dt) dt = r1;
            if (r2 >= 0.0 && r2 < dt) dt = r2;
        }
        if (dt > 1e100) return 1e300;
        // Sanity: ignore if distance exceeds L/2
        if (D_now + gamma * dt > 0.49) return 1e300;
        return dt;
    };

    auto rebuild_all = [&]() {
        while (!pq.empty()) pq.pop();
        for (int i = 0; i < N; ++i)
            for (int j = i + 1; j < N; ++j) {
                double dt = predict(i, j);
                if (dt < 1e100) pq.push({t_now + dt, i, j, ncol[i], ncol[j]});
            }
    };
    rebuild_all();

    long long total_col = 0;
    long long max_col = 20000LL * N;
    double win_dv = 0.0, win_t0 = 0.0;
    long long win_c = 0;
    double last_P = 0.0;

    while (total_col < max_col) {
        if (pq.empty()) {
            // Advance slightly to keep growing? Wait: if empty, pick smallest gap pair
            rebuild_all();
            if (pq.empty()) break;
        }
        LSEvent ev = pq.top(); pq.pop();
        if (ev.ci != ncol[ev.i] || ev.cj != ncol[ev.j]) continue;
        double dt = ev.t - t_now;
        if (dt < 0.0) dt = 0.0;
        if (dt > 0.0) {
            for (int i = 0; i < N; ++i) {
                pos[i].x = wrap1(pos[i].x + vel[i].x * dt);
                pos[i].y = wrap1(pos[i].y + vel[i].y * dt);
                pos[i].z = wrap1(pos[i].z + vel[i].z * dt);
            }
            D_now += gamma * dt;
            t_now = ev.t;
        }
        // Check actual contact normal
        Vec3 r = mic3(pos[ev.j] - pos[ev.i]);
        double dist = norm3(r);
        Vec3 n = r * (1.0 / dist);
        Vec3 w = vel[ev.j] - vel[ev.i];
        double wn = dot3(w, n);
        double dvn = wn - gamma;
        if (dvn < 0.0) {
            vel[ev.i] += n * dvn;
            vel[ev.j] -= n * dvn;
            win_dv += (-dvn) * dist;
        }
        ncol[ev.i]++; ncol[ev.j]++;
        total_col++; win_c++;

        // Re-predict events for i and j
        for (int k = 0; k < N; ++k) {
            if (k != ev.i && k != ev.j) {
                double d1 = predict(ev.i, k);
                if (d1 < 1e100) pq.push({t_now + d1, ev.i, k, ncol[ev.i], ncol[k]});
                double d2 = predict(ev.j, k);
                if (d2 < 1e100) pq.push({t_now + d2, ev.j, k, ncol[ev.j], ncol[k]});
            }
        }
        // Periodically check reduced pressure & optionally thermostat
        if (win_c >= 5 * N) {
            double v2 = 0.0;
            for (int i = 0; i < N; ++i) v2 += norm2(vel[i]);
            double ke_per = v2 / N;
            double dtw = t_now - win_t0;
            if (dtw > 0.0 && ke_per > 0.0) {
                double P = 1.0 + win_dv / (3.0 * N * ke_per * dtw);
                last_P = P;
                if (P > 1e7) break;
                if (dtw / std::max(1e-30, D_now / gamma) < 1e-10 && total_col > 20 * N) break;
            }
            if (thermostat && ke_per > 0.0) {
                double sc = std::sqrt(1.0 / ke_per);
                for (int i = 0; i < N; ++i) vel[i] = vel[i] * sc;
                rebuild_all();
            }
            win_dv = 0.0; win_t0 = t_now; win_c = 0;
        }
        // Guard against floating-point drift in t_now
        if (total_col % (20 * N) == 0) {
            double dtrue = min_dist(pos);
            if (dtrue < D_now) D_now = dtrue * (1.0 - 1e-13);
            rebuild_all();
        }
    }
    double D_fin = min_dist(pos);
    save_cfg(out_path, pos, D_fin);
    std::cout << std::setprecision(15)
              << "RESULT mode=ls vmode=" << vmode << " therm=" << (thermostat ? 1 : 0)
              << " gamma=" << gamma << " N=" << N << " seed=" << seed
              << " D=" << D_fin << " phi=" << phi_3d(N, D_fin)
              << " cols=" << total_col << " P=" << last_P << "\n";
}

// =========================================================================
// 2. Charbonneau-Morse (2021, 2023) EP crunching: log-gap potential + FIRE
// =========================================================================
static void run_ep(int N, uint64_t seed, double theta, double tau, int max_outer,
                   const std::string& out_path) {
    auto pos = init_poisson(N, seed);
    // Regularize min gap to 1% of D (Sec II.C of arXiv:2304.11100)
    double D = min_dist(pos) / 1.01;
    std::vector<Vec3> F(N), V(N);
    std::vector<double> gaps;
    gaps.reserve(size_t(N) * (N - 1) / 2);

    auto calc_energy_force = [&](const std::vector<Vec3>& p, double curD, double hc,
                                 double& U, double& hmin, bool need_F) -> bool {
        U = 0.0; hmin = 1e300;
        if (need_F) F.assign(N, {0, 0, 0});
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                Vec3 r = mic3(p[j] - p[i]);
                double d = norm3(r);
                double h = d / curD - 1.0;
                if (h <= 0.0) { hmin = h; U = 1e300; return false; }
                if (h < hmin) hmin = h;
                if (h < hc) {
                    U += -std::log(h) + (1.0 + h) / hc;
                    if (need_F) {
                        // F_j = -dU/dr_j = (1/h - 1/hc) * (1/curD) * r/d
                        double fmag = (1.0 / h - 1.0 / hc) / (curD * d);
                        Vec3 fv = r * fmag;
                        F[j] += fv;
                        F[i] -= fv;
                    }
                }
            }
        }
        return true;
    };

    int outer = 0;
    long long total_fire = 0;
    for (; outer < max_outer; ++outer) {
        // Compute adaptive cutoff hc so mean contacts per particle with 0 < h < hc is 2*d = 6
        gaps.clear();
        double hmin = 1e300;
        for (int i = 0; i < N; ++i)
            for (int j = i + 1; j < N; ++j) {
                double d = norm3(mic3(pos[j] - pos[i]));
                double h = d / D - 1.0;
                if (h < hmin) hmin = h;
                gaps.push_back(h);
            }
        if (hmin < 1e-8 || outer >= 5000) break;
        int k_idx = std::min(int(gaps.size()) - 1, 3 * N); // 2d=6 -> 3N pairs
        std::nth_element(gaps.begin(), gaps.begin() + k_idx, gaps.end());
        double hc = std::max(gaps[k_idx], hmin * 1.5);
        // Step (i): instantaneous expansion relative to min gap (theta = 0.9)
        double expand = theta * hmin;
        D *= (1.0 + expand);
        // Remember target gap to reopen (matches Charbonneau-Morse 2021/2023)
        double h_prev = hmin;
        // Recompute hc for new D
        gaps.clear();
        for (int i = 0; i < N; ++i)
            for (int j = i + 1; j < N; ++j) {
                double h = norm3(mic3(pos[j] - pos[i])) / D - 1.0;
                gaps.push_back(h);
            }
        std::nth_element(gaps.begin(), gaps.begin() + k_idx, gaps.end());
        hc = std::max(gaps[k_idx], 1e-7);

        // Step (ii): FIRE minimization of log potential with cap tau*N*d (Charbonneau-Morse 2021, 2023)
        // Standard inertial FIRE (non-monotone in U; only rejects/backtracks on hard-core overlap h<=0!).
        int cap = std::max(50, int(std::round(tau * N * 3.0)));
        double U_cur = 0.0, h_cur = 0.0;
        calc_energy_force(pos, D, hc, U_cur, h_cur, true);
        double fmax0 = 0.0;
        for (int i = 0; i < N; ++i) fmax0 = std::max(fmax0, norm3(F[i]));
        double dt = (fmax0 > 0.0) ? std::sqrt(0.25 * h_cur * D / fmax0) : 1e-4 * D;
        double dt_max = 10.0 * dt;
        double alpha = 0.1;
        int npos = 0;
        V.assign(N, {0, 0, 0});

        bool reopened = false;
        std::vector<Vec3> p_try(N), v_try(N);
        for (int step = 0; step < cap; ++step) {
            total_fire++;
            double P = 0.0, F2 = 0.0, V2 = 0.0;
            for (int i = 0; i < N; ++i) {
                P += dot3(F[i], V[i]);
                F2 += norm2(F[i]);
                V2 += norm2(V[i]);
            }
            if (F2 <= 0.0) break;
            double vnorm = std::sqrt(V2), fnorm = std::sqrt(F2);
            if (step > 0) {
                if (P > 0.0) {
                    for (int i = 0; i < N; ++i) V[i] = V[i] * (1.0 - alpha) + F[i] * (alpha * vnorm / fnorm);
                    npos++;
                    if (npos > 5) { dt = std::min(dt * 1.1, dt_max); alpha *= 0.99; }
                } else {
                    V.assign(N, {0, 0, 0});
                    dt *= 0.5;
                    alpha = 0.1;
                    npos = 0;
                }
            }
            bool accepted = false;
            double dte = dt;
            for (int bt = 0; bt < 20; ++bt) {
                double max_disp = 0.0;
                for (int i = 0; i < N; ++i) {
                    v_try[i] = (bt == 0) ? (V[i] + F[i] * dte) : (F[i] * dte);
                    max_disp = std::max(max_disp, norm3(v_try[i]) * dte);
                }
                if (max_disp > 0.25 * D) {
                    double sc = (0.25 * D) / max_disp;
                    dte *= std::sqrt(sc);
                    continue;
                }
                for (int i = 0; i < N; ++i) {
                    p_try[i].x = wrap1(pos[i].x + v_try[i].x * dte);
                    p_try[i].y = wrap1(pos[i].y + v_try[i].y * dte);
                    p_try[i].z = wrap1(pos[i].z + v_try[i].z * dte);
                }
                double Ut = 0.0, ht = 0.0;
                if (calc_energy_force(p_try, D, hc, Ut, ht, false)) {
                    pos.swap(p_try);
                    V.swap(v_try);
                    U_cur = Ut; h_cur = ht;
                    dt = dte;
                    calc_energy_force(pos, D, hc, U_cur, h_cur, true);
                    accepted = true;
                    break;
                }
                dte *= 0.5;
                V.assign(N, {0, 0, 0});
                alpha = 0.1;
                npos = 0;
            }
            if (!accepted) break;
            if (h_cur >= h_prev * 0.999) { reopened = true; break; }
            if (fnorm * D * h_cur < 1e-10) break;
        }
        (void)reopened;
        if (h_cur < 1e-8) break;
    }
    double D_fin = min_dist(pos);
    save_cfg(out_path, pos, D_fin);
    std::cout << std::setprecision(15)
              << "RESULT mode=ep theta=" << theta << " tau=" << tau
              << " N=" << N << " seed=" << seed
              << " D=" << D_fin << " phi=" << phi_3d(N, D_fin)
              << " outer=" << outer << " fire=" << total_fire << "\n";
}

// =========================================================================
// 3. Harmonic inflation + overlap-removal crunching (FIRE)
// =========================================================================
static void run_harm(int N, uint64_t seed, double delta, const std::string& method,
                     const std::string& out_path) {
    auto pos = init_poisson(N, seed);
    double D = min_dist(pos);
    double D_last_ok = D;
    auto pos_last_ok = pos;
    std::vector<Vec3> F(N), V(N);

    auto calc_harm = [&](const std::vector<Vec3>& p, double curD, double& U, double& fmax2) {
        U = 0.0; fmax2 = 0.0;
        F.assign(N, {0, 0, 0});
        double curD2 = curD * curD;
        for (int i = 0; i < N; ++i)
            for (int j = i + 1; j < N; ++j) {
                Vec3 r = mic3(p[j] - p[i]);
                double d2 = norm2(r);
                if (d2 < curD2) {
                    double d = std::sqrt(d2);
                    double ov = 1.0 - d / curD;
                    U += 0.5 * ov * ov;
                    double fmag = ov / (curD * d);
                    Vec3 fv = r * fmag;
                    F[j] += fv;
                    F[i] -= fv;
                }
            }
        for (int i = 0; i < N; ++i) fmax2 = std::max(fmax2, norm2(F[i]));
    };

    int outer = 0;
    long long total_steps = 0;
    double step_cur = delta;
    while (outer < 8000 && step_cur > 1e-7) {
        outer++;
        double D_try = D_last_ok * (1.0 + step_cur);
        auto p = pos_last_ok;
        double U = 0.0, fmax2 = 0.0;
        calc_harm(p, D_try, U, fmax2);
        if (U > 0.0) {
            V.assign(N, {0, 0, 0});
            double dt = 0.05 * D_try, dt_max = 0.5 * D_try, alpha = 0.1;
            int npos = 0;
            int max_it = (method == "sd") ? 4000 : 2500;
            for (int it = 0; it < max_it; ++it) {
                total_steps++;
                if (U / N < 1e-18 || fmax2 * D_try * D_try < 1e-22) break;
                if (method == "sd") {
                    double s = 0.25 * D_try * D_try;
                    for (int i = 0; i < N; ++i) {
                        p[i].x = wrap1(p[i].x + F[i].x * s);
                        p[i].y = wrap1(p[i].y + F[i].y * s);
                        p[i].z = wrap1(p[i].z + F[i].z * s);
                    }
                    calc_harm(p, D_try, U, fmax2);
                } else {
                    double P = 0.0, F2 = 0.0, V2 = 0.0;
                    for (int i = 0; i < N; ++i) {
                        P += dot3(F[i], V[i]); F2 += norm2(F[i]); V2 += norm2(V[i]);
                    }
                    if (F2 <= 0.0) break;
                    double vn = std::sqrt(V2), fn = std::sqrt(F2);
                    if (P > 0.0) {
                        for (int i = 0; i < N; ++i) V[i] = V[i] * (1.0 - alpha) + F[i] * (alpha * vn / fn);
                        if (++npos > 5) { dt = std::min(dt * 1.1, dt_max); alpha *= 0.99; }
                    } else {
                        V.assign(N, {0, 0, 0}); dt *= 0.5; alpha = 0.1; npos = 0;
                    }
                    for (int i = 0; i < N; ++i) {
                        V[i] += F[i] * dt;
                        // cap velocity displacement
                        double disp = norm3(V[i]) * dt;
                        if (disp > 0.1 * D_try) V[i] = V[i] * (0.1 * D_try / disp);
                        p[i].x = wrap1(p[i].x + V[i].x * dt);
                        p[i].y = wrap1(p[i].y + V[i].y * dt);
                        p[i].z = wrap1(p[i].z + V[i].z * dt);
                    }
                    calc_harm(p, D_try, U, fmax2);
                }
            }
        }
        // Did it relax to zero overlap?
        double dmin_p = min_dist(p);
        if (dmin_p >= D_try * (1.0 - 1e-6)) {
            pos_last_ok = p;
            D_last_ok = dmin_p;
        } else {
            // Bisect down once jammed at current delta!
            if (step_cur > 5e-7) step_cur *= 0.25;
            else break;
        }
    }
    double D_fin = min_dist(pos_last_ok);
    save_cfg(out_path, pos_last_ok, D_fin);
    std::cout << std::setprecision(15)
              << "RESULT mode=harm method=" << method << " delta=" << delta
              << " N=" << N << " seed=" << seed
              << " D=" << D_fin << " phi=" << phi_3d(N, D_fin)
              << " outer=" << outer << " steps=" << total_steps << "\n";
}

int main(int argc, char** argv) {
    std::string mode = "ls", vmode = "gauss", method = "fire", out_path = "";
    int N = 32, max_outer = 50000;
    uint64_t seed = 1;
    double gamma = 1.0, theta = 0.9, tau = 2.0, delta = 1e-3;
    bool therm = false;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--mode" && i + 1 < argc) mode = argv[++i];
        else if (a == "--N" && i + 1 < argc) N = std::stoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed = std::stoull(argv[++i]);
        else if (a == "--gamma" && i + 1 < argc) gamma = std::stod(argv[++i]);
        else if (a == "--vmode" && i + 1 < argc) vmode = argv[++i];
        else if (a == "--therm") therm = true;
        else if (a == "--theta" && i + 1 < argc) theta = std::stod(argv[++i]);
        else if (a == "--tau" && i + 1 < argc) tau = std::stod(argv[++i]);
        else if (a == "--delta" && i + 1 < argc) delta = std::stod(argv[++i]);
        else if (a == "--method" && i + 1 < argc) method = argv[++i];
        else if (a == "--max-outer" && i + 1 < argc) max_outer = std::stoi(argv[++i]);
        else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
        else { std::cerr << "Unknown arg: " << a << "\n"; return 1; }
    }
    if (mode == "ls") run_ls(N, seed, gamma, vmode, therm, out_path);
    else if (mode == "ep") run_ep(N, seed, theta, tau, max_outer, out_path);
    else if (mode == "harm") run_harm(N, seed, delta, method, out_path);
    else { std::cerr << "Bad mode: " << mode << "\n"; return 1; }
    return 0;
}
