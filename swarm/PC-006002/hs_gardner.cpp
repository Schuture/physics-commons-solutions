// hs_gardner.cpp
// 3D 50:50 binary frictionless hard-sphere (diameter ratio 1:1.4) simulation suite
// testing Gardner marginality under rapid compression from dilute equilibrium fluids.
//
// Three physically distinct strict-no-overlap crunching schemes:
//   1. LS    : Event-driven Lubachevsky-Stillinger MD (ballistic Newtonian collisions + uniform growth rate gamma)
//   2. CM    : Charbonneau & Morse (PRL 126, 088001, 2021) inflation (alpha) + FIRE on -ln(h) + (1+h)/c (cap tau*3*N)
//   3. MC    : Stochastic hard-sphere Monte Carlo crunching (iterative inflation + local Metropolis sweeps)
//   4. NPTMC : Constant-pressure NPT hard-sphere Monte Carlo (3D analog of Liao et al., PNAS 2023)
//
// Compile: g++ -O3 -march=native -std=c++17 hs_gardner.cpp -o hs_gardner
// Note: Strictly single-threaded (1 CPU core per process).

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
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr double PI = 3.1415926535897932384626433832795;
static constexpr double RATIO = 1.4; // binary diameter ratio sigma_L / sigma_S

struct Vec3 {
    double x, y, z;
    Vec3(double x_=0, double y_=0, double z_=0) : x(x_), y(y_), z(z_) {}
    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
    Vec3& operator+=(const Vec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    Vec3& operator-=(const Vec3& o) { x -= o.x; y -= o.y; z -= o.z; return *this; }
    Vec3& operator*=(double s) { x *= s; y *= s; z *= s; return *this; }
};

inline double dot(const Vec3& a, const Vec3& b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
inline double norm2(const Vec3& a) { return dot(a, a); }
inline double wrap1(double x) {
    x -= std::floor(x);
    if (x >= 1.0) x -= 1.0;
    if (x < 0.0) x += 1.0;
    return x;
}
inline Vec3 wrap_vec(const Vec3& v) { return {wrap1(v.x), wrap1(v.y), wrap1(v.z)}; }
inline double mic1(double d) {
    if (d > 0.5) d -= 1.0;
    else if (d < -0.5) d += 1.0;
    return d;
}
inline Vec3 mic(const Vec3& a, const Vec3& b) {
    return {mic1(a.x - b.x), mic1(a.y - b.y), mic1(a.z - b.z)};
}

// Compute exact BMCSL reduced pressure Z = P/(rho k_B T) for 50:50 binary 1:1.4 HS
double bmcsl_Z(double phi) {
    double s1 = 1.0, s2 = RATIO;
    double m0 = 1.0;
    double m1 = 0.5 * (s1 + s2);
    double m2 = 0.5 * (s1*s1 + s2*s2);
    double m3 = 0.5 * (s1*s1*s1 + s2*s2*s2);
    // xi_k = phi * m_k / m3
    double xi0 = phi * m0 / m3;
    double xi1 = phi * m1 / m3;
    double xi2 = phi * m2 / m3;
    double xi3 = phi;
    double om = 1.0 - xi3;
    return 1.0 / om + 3.0 * xi1 * xi2 / (xi0 * om * om)
         + (3.0 * xi2*xi2*xi2 - xi3 * xi2*xi2*xi2) / (xi0 * om * om * om);
}

struct Config {
    int N = 0;
    std::vector<Vec3> pos;    // wrapped in [0,1)^3
    std::vector<Vec3> unwr;   // unwrapped coordinates for exact MSD
    std::vector<Vec3> vel;    // velocities (unit mass, k_B T = 1)
    std::vector<double> rad;  // particle radii
    std::vector<int> type;    // 0 = small, 1 = large

    double phi() const {
        double v = 0.0;
        for (int i = 0; i < N; ++i) v += rad[i] * rad[i] * rad[i];
        return (4.0 * PI / 3.0) * v;
    }

    double sigma_bar() const {
        // Mean diameter = 2 * mean(rad)
        double s = 0.0;
        for (int i = 0; i < N; ++i) s += 2.0 * rad[i];
        return s / N;
    }

    double r_max() const {
        double rm = 0.0;
        for (int i = 0; i < N; ++i) if (rad[i] > rm) rm = rad[i];
        return rm;
    }

    void scale_to_phi(double target_phi) {
        double cur = phi();
        double f = std::cbrt(target_phi / cur);
        for (int i = 0; i < N; ++i) rad[i] *= f;
    }

    void init_velocities(std::mt19937_64& rng) {
        std::normal_distribution<double> nd(0.0, 1.0);
        Vec3 cm(0, 0, 0);
        vel.resize(N);
        for (int i = 0; i < N; ++i) {
            vel[i] = {nd(rng), nd(rng), nd(rng)};
            cm += vel[i];
        }
        cm *= (1.0 / N);
        double ke2 = 0.0;
        for (int i = 0; i < N; ++i) {
            vel[i] -= cm;
            ke2 += norm2(vel[i]);
        }
        double scale = std::sqrt(3.0 * N / ke2);
        for (int i = 0; i < N; ++i) vel[i] *= scale;
    }

    void rescale_velocities_T1() {
        Vec3 cm(0, 0, 0);
        for (int i = 0; i < N; ++i) cm += vel[i];
        cm *= (1.0 / N);
        double ke2 = 0.0;
        for (int i = 0; i < N; ++i) {
            vel[i] -= cm;
            ke2 += norm2(vel[i]);
        }
        if (ke2 > 0.0) {
            double scale = std::sqrt(3.0 * N / ke2);
            for (int i = 0; i < N; ++i) vel[i] *= scale;
        }
    }
};

// Simple 3D cell list for fast neighbor queries
struct CellList {
    int M = 3;
    double inv_w = 3.0;
    std::vector<int> head;
    std::vector<int> next;
    std::vector<int> cell_of;

    void build(const std::vector<Vec3>& pos, double min_cell_size) {
        int N = (int)pos.size();
        M = std::max(3, (int)std::floor(1.0 / min_cell_size));
        inv_w = (double)M;
        head.assign(M * M * M, -1);
        next.assign(N, -1);
        cell_of.assign(N, 0);
        for (int i = 0; i < N; ++i) {
            int cx = std::min(M - 1, std::max(0, (int)(pos[i].x * inv_w)));
            int cy = std::min(M - 1, std::max(0, (int)(pos[i].y * inv_w)));
            int cz = std::min(M - 1, std::max(0, (int)(pos[i].z * inv_w)));
            int cid = (cx * M + cy) * M + cz;
            cell_of[i] = cid;
            next[i] = head[cid];
            head[cid] = i;
        }
    }

    inline int cid(int cx, int cy, int cz) const {
        cx = (cx + M) % M;
        cy = (cy + M) % M;
        cz = (cz + M) % M;
        return (cx * M + cy) * M + cz;
    }

    inline void coords(int c, int& cx, int& cy, int& cz) const {
        cz = c % M;
        int t = c / M;
        cy = t % M;
        cx = t / M;
    }
};

// Exact minimum scaled gap h_min = min_{i<j} (d_ij / (r_i + r_j) - 1)
double compute_min_gap(const Config& cfg, int* bi = nullptr, int* bj = nullptr) {
    double rm = cfg.r_max();
    CellList cl;
    // Search range up to 2.5 * (2 * rm) covers closest neighbors easily for dense/moderately dense systems
    double cut = std::min(0.33, 3.0 * 2.0 * rm);
    cl.build(cfg.pos, cut);
    double hmin = 1e30;
    int best_i = -1, best_j = -1;
    for (int i = 0; i < cfg.N; ++i) {
        int cx, cy, cz;
        cl.coords(cl.cell_of[i], cx, cy, cz);
        for (int dx = -1; dx <= 1; ++dx)
        for (int dy = -1; dy <= 1; ++dy)
        for (int dz = -1; dz <= 1; ++dz) {
            int c2 = cl.cid(cx + dx, cy + dy, cz + dz);
            for (int j = cl.head[c2]; j != -1; j = cl.next[j]) {
                if (j <= i) continue;
                Vec3 dr = mic(cfg.pos[i], cfg.pos[j]);
                double d = std::sqrt(norm2(dr));
                double rij = cfg.rad[i] + cfg.rad[j];
                double h = d / rij - 1.0;
                if (h < hmin) { hmin = h; best_i = i; best_j = j; }
            }
        }
    }
    if (hmin > 1e20) {
        // Very dilute fallback: O(N^2)
        for (int i = 0; i < cfg.N; ++i)
        for (int j = i + 1; j < cfg.N; ++j) {
            Vec3 dr = mic(cfg.pos[i], cfg.pos[j]);
            double h = std::sqrt(norm2(dr)) / (cfg.rad[i] + cfg.rad[j]) - 1.0;
            if (h < hmin) { hmin = h; best_i = i; best_j = j; }
        }
    }
    if (bi) *bi = best_i;
    if (bj) *bj = best_j;
    return hmin;
}

// Compute gap statistics: h_min, mean of 3N smallest gaps (Charbonneau-Morse Fig 3a), and optional gap histogram
struct GapStats {
    double h_min = 0.0;
    double h_mean_3N = 0.0;
    double c_cutoff = 0.0;
    double frac_large_01 = 0.0; // fraction of gaps > 0.1 among gaps < 0.5
};

GapStats compute_gap_stats(const Config& cfg, std::vector<double>* hist_out = nullptr,
                           int nbins = 60, double log_hmin = -6.0, double log_hmax = 0.0) {
    double rm = cfg.r_max();
    double search_r = 2.0 * rm * 2.5; // covers h up to 1.5 even for large-large
    std::vector<double> gaps;
    gaps.reserve(cfg.N * 20);
    if (search_r < 0.33 && cfg.N >= 64) {
        CellList cl;
        cl.build(cfg.pos, search_r);
        for (int i = 0; i < cfg.N; ++i) {
            int cx, cy, cz;
            cl.coords(cl.cell_of[i], cx, cy, cz);
            for (int dx = -1; dx <= 1; ++dx)
            for (int dy = -1; dy <= 1; ++dy)
            for (int dz = -1; dz <= 1; ++dz) {
                int c2 = cl.cid(cx + dx, cy + dy, cz + dz);
                for (int j = cl.head[c2]; j != -1; j = cl.next[j]) {
                    if (j <= i) continue;
                    Vec3 dr = mic(cfg.pos[i], cfg.pos[j]);
                    double d2 = norm2(dr);
                    if (d2 < search_r * search_r) {
                        double h = std::sqrt(d2) / (cfg.rad[i] + cfg.rad[j]) - 1.0;
                        gaps.push_back(h);
                    }
                }
            }
        }
    } else {
        for (int i = 0; i < cfg.N; ++i)
        for (int j = i + 1; j < cfg.N; ++j) {
            Vec3 dr = mic(cfg.pos[i], cfg.pos[j]);
            double h = std::sqrt(norm2(dr)) / (cfg.rad[i] + cfg.rad[j]) - 1.0;
            if (h < 1.5) gaps.push_back(h);
        }
    }
    int k3N = std::min((int)gaps.size(), 3 * cfg.N);
    GapStats gs;
    if (k3N > 0) {
        std::nth_element(gaps.begin(), gaps.begin() + (k3N - 1), gaps.end());
        gs.c_cutoff = gaps[k3N - 1];
        double hm = 1e30, sum = 0.0;
        for (int k = 0; k < k3N; ++k) {
            if (gaps[k] < hm) hm = gaps[k];
            sum += gaps[k];
        }
        gs.h_min = hm;
        gs.h_mean_3N = sum / k3N;
    }
    int n_lt05 = 0, n_gt01 = 0;
    if (hist_out) hist_out->assign(nbins, 0.0);
    double dlog = (log_hmax - log_hmin) / nbins;
    for (double h : gaps) {
        if (h < 0.5) {
            n_lt05++;
            if (h > 0.1) n_gt01++;
        }
        if (hist_out && h > 0.0) {
            double lh = std::log10(h);
            int b = (int)std::floor((lh - log_hmin) / dlog);
            if (b >= 0 && b < nbins) (*hist_out)[b] += 1.0;
        }
    }
    gs.frac_large_01 = (n_lt05 > 0) ? (double)n_gt01 / n_lt05 : 0.0;
    return gs;
}

// ============================================================================
// EVENT-DRIVEN MOLECULAR DYNAMICS (EDMD) ENGINE
// Supports both constant-volume (gamma = 0) and Lubachevsky-Stillinger (gamma > 0)
// ============================================================================
struct Event {
    double t;
    int i;
    int j; // j >= 0: collision (i,j); j == -1: cell crossing for i
    uint32_t vi;
    uint32_t vj;
    bool operator>(const Event& o) const { return t > o.t; }
};

struct EDMD {
    Config* cfg = nullptr;
    int N = 0;
    int M = 3;
    double w = 1.0 / 3.0;
    double inv_w = 3.0;
    double t_now = 0.0;
    double t_total = 0.0;
    std::vector<double> t_p;     // last update time of particle i in current epoch
    std::vector<double> r0;      // radius of particle i at start of current epoch
    std::vector<double> g;       // radial growth rate dr_i/dt in current epoch
    std::vector<uint32_t> ver;   // event invalidation counter
    std::vector<int> head, next, prev, cell_of; // doubly-linked cell list for O(1) move
    std::priority_queue<Event, std::vector<Event>, std::greater<Event>> pq;

    // Diagnostics accumulated during run
    long long n_coll = 0;
    double virial_sum = 0.0;
    std::vector<std::vector<int>> partners; // optional distinct collision partner tracker for rattlers
    bool track_partners = false;

    void init(Config& c, double gamma_rate, double max_sigma_bound = -1.0) {
        cfg = &c;
        N = c.N;
        if (max_sigma_bound <= 0.0) max_sigma_bound = 2.0 * c.r_max() * 1.05;
        M = std::max(3, (int)std::floor(1.0 / max_sigma_bound));
        w = 1.0 / M;
        inv_w = (double)M;
        t_now = 0.0;
        t_p.assign(N, 0.0);
        r0 = c.rad;
        g.assign(N, 0.0);
        for (int i = 0; i < N; ++i) g[i] = gamma_rate * r0[i];
        ver.assign(N, 0);
        head.assign(M * M * M, -1);
        next.assign(N, -1);
        prev.assign(N, -1);
        cell_of.assign(N, -1);
        while (!pq.empty()) pq.pop();

        for (int i = 0; i < N; ++i) {
            c.pos[i] = wrap_vec(c.pos[i]);
            int cid = pos_to_cid(c.pos[i]);
            insert_cell(i, cid);
        }
        // Schedule single earliest event per particle
        for (int i = 0; i < N; ++i) schedule_best(i);
    }

    inline int pos_to_cid(const Vec3& p) const {
        int cx = std::min(M - 1, std::max(0, (int)(p.x * inv_w)));
        int cy = std::min(M - 1, std::max(0, (int)(p.y * inv_w)));
        int cz = std::min(M - 1, std::max(0, (int)(p.z * inv_w)));
        return (cx * M + cy) * M + cz;
    }
    inline int coords_to_cid(int cx, int cy, int cz) const {
        cx = (cx + M) % M;
        cy = (cy + M) % M;
        cz = (cz + M) % M;
        return (cx * M + cy) * M + cz;
    }
    inline void cid_to_coords(int c, int& cx, int& cy, int& cz) const {
        cz = c % M;
        int t = c / M;
        cy = t % M;
        cx = t / M;
    }
    inline void insert_cell(int i, int cid) {
        cell_of[i] = cid;
        prev[i] = -1;
        next[i] = head[cid];
        if (head[cid] != -1) prev[head[cid]] = i;
        head[cid] = i;
    }
    inline void remove_cell(int i) {
        int cid = cell_of[i];
        int p = prev[i], n = next[i];
        if (p != -1) next[p] = n; else head[cid] = n;
        if (n != -1) prev[n] = p;
        prev[i] = next[i] = -1;
    }

    inline void sync_particle(int i, double t) {
        double dt = t - t_p[i];
        if (dt != 0.0) {
            Vec3 dp = cfg->vel[i] * dt;
            cfg->pos[i] = wrap_vec(cfg->pos[i] + dp);
            cfg->unwr[i] += dp;
            t_p[i] = t;
        }
    }

    void sync_all_and_reset_epoch(double gamma_rate, bool thermostat) {
        for (int i = 0; i < N; ++i) {
            sync_particle(i, t_now);
            cfg->rad[i] = r0[i] + g[i] * t_now;
        }
        t_total += t_now;
        if (thermostat) cfg->rescale_velocities_T1();
        double max_sig = std::max(2.0 * cfg->r_max() * 1.05, 1.0 / (M + 0.5));
        // Keep current M if valid, else shrink M
        if (2.0 * cfg->r_max() * 1.02 >= w) {
            max_sig = 2.0 * cfg->r_max() * 1.08;
        } else {
            max_sig = w; // keep same M
        }
        init(*cfg, gamma_rate, max_sig);
    }

    // Lubachevsky single-earliest-event-per-particle scheduling (100% exact, O(N) heap size!)
    void schedule_best(int i) {
        double dt_i = t_now - t_p[i];
        Vec3 pi = wrap_vec(cfg->pos[i] + cfg->vel[i] * dt_i);
        const Vec3& vi = cfg->vel[i];

        // 1. Earliest cell crossing for particle i
        int cx, cy, cz;
        cid_to_coords(cell_of[i], cx, cy, cz);
        double best_tau = 1e30;
        int best_j = -1;
        uint32_t best_vj = 0;

        auto check_axis = [&](double x, double vx, int c, int axis) {
            if (vx > 0.0) {
                double wall = ((c + 1) % M) * w;
                double d = mic1(wall - x);
                if (d < 0.0) d = 0.0;
                double t = d / vx;
                if (t < best_tau) { best_tau = t; best_j = -1 - (axis * 2 + 1); } // +dir
            } else if (vx < 0.0) {
                double wall = c * w;
                double d = mic1(x - wall);
                if (d < 0.0) d = 0.0;
                double t = d / (-vx);
                if (t < best_tau) { best_tau = t; best_j = -1 - (axis * 2 + 0); } // -dir
            }
        };
        check_axis(pi.x, vi.x, cx, 0);
        check_axis(pi.y, vi.y, cy, 1);
        check_axis(pi.z, vi.z, cz, 2);

        // 2. Earliest pair collision in 27 neighbor cells (fast inline MIC without floor/wrap)
        double Ri = r0[i] + g[i] * t_now;
        double gi = g[i];
        const auto& pos_arr = cfg->pos;
        const auto& vel_arr = cfg->vel;
        for (int dx = -1; dx <= 1; ++dx) {
            int nx = (cx + dx + M) % M;
            for (int dy = -1; dy <= 1; ++dy) {
                int nxy = (nx * M + ((cy + dy + M) % M)) * M;
                for (int dz = -1; dz <= 1; ++dz) {
                    int c2 = nxy + ((cz + dz + M) % M);
                    for (int j = head[c2]; j != -1; j = next[j]) {
                        if (j == i) continue;
                        double dt_j = t_now - t_p[j];
                        double rx = pi.x - (pos_arr[j].x + vel_arr[j].x * dt_j);
                        double ry = pi.y - (pos_arr[j].y + vel_arr[j].y * dt_j);
                        double rz = pi.z - (pos_arr[j].z + vel_arr[j].z * dt_j);
                        rx -= std::nearbyint(rx);
                        ry -= std::nearbyint(ry);
                        rz -= std::nearbyint(rz);
                        double vx = vi.x - vel_arr[j].x;
                        double vy = vi.y - vel_arr[j].y;
                        double vz = vi.z - vel_arr[j].z;
                        double Rij = Ri + (r0[j] + g[j] * t_now);
                        double Gij = gi + g[j];
                        double B = rx*vx + ry*vy + rz*vz - Rij * Gij;
                        double A = vx*vx + vy*vy + vz*vz - Gij * Gij;
                        if (A > 0.0 && B >= 0.0) continue;
                        double C = rx*rx + ry*ry + rz*rz - Rij * Rij;

                        double tau = -1.0;
                        if (C <= 0.0) {
                            if (B < 0.0) tau = 0.0;
                            else continue;
                        } else if (A > 0.0) {
                            double D = B * B - A * C;
                            if (D >= 0.0) tau = C / (-B + std::sqrt(D));
                        } else if (A < 0.0) {
                            double D = B * B - A * C;
                            double sqD = std::sqrt(std::max(0.0, D));
                            tau = (B < 0.0) ? (C / (-B + sqD)) : ((-B - sqD) / A);
                        } else if (B < 0.0) {
                            tau = -C / (2.0 * B);
                        }
                        if (tau >= 0.0 && tau < best_tau) {
                            best_tau = tau;
                            best_j = j;
                            best_vj = ver[j];
                        }
                    }
                }
            }
        }
        if (best_tau < 1e20) {
            pq.push({t_now + best_tau, i, best_j, ver[i], best_vj});
        }
    }

    // Run until target_coll collisions occur (or max_phi reached if max_phi > 0)
    // Returns actual collisions processed in this call.
    long long run_collisions(long long target_coll, double gamma_rate, bool thermostat,
                             double stop_phi = -1.0, double stop_Z = -1.0) {
        long long done = 0;
        long long epoch_coll = 0;
        long long epoch_limit = (gamma_rate > 0.0) ? std::max(8LL * N, 1024LL) : std::max(50LL * N, 8192LL);
        double epoch_virial = 0.0;
        double epoch_t_start = t_now;

        while (done < target_coll && !pq.empty()) {
            Event ev = pq.top();
            pq.pop();
            if (ev.vi != ver[ev.i]) continue; // i was already updated
            if (ev.j < 0) {
                t_now = ev.t;
                int i = ev.i;
                sync_particle(i, t_now);
                int code = -1 - ev.j;
                int axis = code / 2;
                int dir = (code % 2 == 1) ? 1 : -1;
                int cx, cy, cz;
                cid_to_coords(cell_of[i], cx, cy, cz);
                if (axis == 0) cx = (cx + dir + M) % M;
                else if (axis == 1) cy = (cy + dir + M) % M;
                else cz = (cz + dir + M) % M;
                int new_c = (cx * M + cy) * M + cz;
                remove_cell(i);
                insert_cell(i, new_c);
                ver[i]++;
                schedule_best(i);
            } else {
                int i = ev.i, j = ev.j;
                if (ev.vj != ver[j]) {
                    // Partner j changed earlier: reschedule i at t_now = ev.t WITHOUT incrementing ver[i]
                    // (particle i's trajectory did not change, so no partner's event with i is invalidated!)
                    t_now = ev.t;
                    sync_particle(i, t_now);
                    schedule_best(i);
                    continue;
                }
                t_now = ev.t;
                sync_particle(i, t_now);
                sync_particle(j, t_now);
                Vec3 dr = mic(cfg->pos[i], cfg->pos[j]);
                double d2 = norm2(dr);
                double d = std::sqrt(d2);
                Vec3 nhat = dr * (1.0 / d);
                double Gij = g[i] + g[j];
                double dv_n = dot(cfg->vel[i] - cfg->vel[j], nhat);
                double v_rel = dv_n - Gij;
                if (v_rel < 0.0) {
                    double imp = -v_rel;
                    cfg->vel[i] += nhat * imp;
                    cfg->vel[j] -= nhat * imp;
                    double vir = d * imp;
                    virial_sum += vir;
                    epoch_virial += vir;
                }
                ver[i]++;
                ver[j]++;
                if (track_partners) {
                    auto& pi = partners[i];
                    if (pi.size() < 8 && std::find(pi.begin(), pi.end(), j) == pi.end()) pi.push_back(j);
                    auto& pj = partners[j];
                    if (pj.size() < 8 && std::find(pj.begin(), pj.end(), i) == pj.end()) pj.push_back(i);
                }
                done++;
                n_coll++;
                epoch_coll++;
                schedule_best(i);
                schedule_best(j);

                if (epoch_coll >= epoch_limit || (int)pq.size() > 12 * N) {
                    double dt_ep = t_now - epoch_t_start;
                    double ke2 = 0.0;
                    for (int k = 0; k < N; ++k) ke2 += norm2(cfg->vel[k]);
                    double T_cur = ke2 / (3.0 * N);
                    double Z_ep = (dt_ep > 0.0) ? (1.0 + epoch_virial / (3.0 * N * T_cur * dt_ep)) : 1e9;

                    sync_all_and_reset_epoch(gamma_rate, thermostat);
                    epoch_coll = 0;
                    epoch_virial = 0.0;
                    epoch_t_start = 0.0;

                    if (stop_phi > 0.0 && cfg->phi() >= stop_phi) break;
                    if (stop_Z > 0.0 && Z_ep >= stop_Z) break;
                }
            }
        }
        // Final sync to current t_now; advance slightly off collision contact if gamma==0 and next event exists
        double t_final = t_now;
        if (gamma_rate == 0.0 && !pq.empty()) {
            // Find next valid event time to safely step halfway between collisions (zero overlap!)
            while (!pq.empty()) {
                Event ev = pq.top();
                if (ev.j < 0 ? (ev.vi != ver[ev.i]) : (ev.vi != ver[ev.i] || ev.vj != ver[ev.j])) {
                    pq.pop();
                    continue;
                }
                if (ev.t > t_now) {
                    t_final = t_now + 0.5 * std::min(ev.t - t_now, 1e-6);
                }
                break;
            }
        }
        for (int i = 0; i < N; ++i) {
            sync_particle(i, t_final);
            cfg->rad[i] = r0[i] + g[i] * t_final;
        }
        t_total += t_final;
        t_now = 0.0;
        return done;
    }
};

// Measure exact reduced pressure Z at fixed volume (gamma = 0) via short EDMD burst.
// Does NOT modify the input configuration!
double measure_Z_edmd(const Config& cfg_in, uint64_t seed, int eq_c = 15, int prod_c = 60) {
    Config c = cfg_in;
    std::mt19937_64 rng(seed);
    c.init_velocities(rng);
    EDMD md;
    md.init(c, 0.0);
    md.run_collisions((long long)eq_c * c.N, 0.0, false);
    md.init(c, 0.0);
    md.virial_sum = 0.0;
    md.t_total = 0.0;
    md.run_collisions((long long)prod_c * c.N, 0.0, false);
    if (md.t_total <= 0.0) return 1e12;
    return 1.0 + md.virial_sum / (3.0 * c.N * 1.0 * md.t_total);
}

// Forward declaration for equilibration de-collision step
double run_nvt_mc(Config& c, int n_sweeps, double& step_size, std::mt19937_64& rng);

// ============================================================================
// INITIAL EQUILIBRATED DILUTE FLUID GENERATOR
// ============================================================================
Config make_equilibrated_fluid(int N, double phi_eq, uint64_t seed, int eq_coll_pp = 300) {
    std::mt19937_64 rng(seed);
    Config cfg;
    cfg.N = N;
    cfg.pos.resize(N);
    cfg.unwr.resize(N);
    cfg.vel.resize(N);
    cfg.rad.resize(N);
    cfg.type.resize(N);

    // Assign 50:50 binary types randomly shuffled
    for (int i = 0; i < N; ++i) cfg.type[i] = (i < N / 2) ? 0 : 1;
    std::shuffle(cfg.type.begin(), cfg.type.end(), rng);

    // Place particles on an expanded cubic grid at low initial density phi_init = min(phi_eq, 0.15)
    int nside = (int)std::ceil(std::cbrt((double)N));
    double a = 1.0 / nside;
    int idx = 0;
    std::uniform_real_distribution<double> ud(-0.05 * a, 0.05 * a);
    for (int ix = 0; ix < nside && idx < N; ++ix)
    for (int iy = 0; iy < nside && idx < N; ++iy)
    for (int iz = 0; iz < nside && idx < N; ++iz) {
        cfg.pos[idx] = wrap_vec({(ix + 0.5)*a + ud(rng), (iy + 0.5)*a + ud(rng), (iz + 0.5)*a + ud(rng)});
        cfg.unwr[idx] = cfg.pos[idx];
        cfg.rad[idx] = (cfg.type[idx] == 0) ? 0.5 : 0.5 * RATIO;
        idx++;
    }

    double phi_start = std::min(phi_eq, 0.12);
    cfg.scale_to_phi(phi_start);
    // Ensure zero initial overlap
    while (compute_min_gap(cfg) < 0.02) cfg.scale_to_phi(cfg.phi() * 0.8);
    cfg.init_velocities(rng);

    // Grow rapidly via LS to phi_eq if phi_start < phi_eq
    if (cfg.phi() < phi_eq - 1e-12) {
        EDMD md;
        double gamma_init = 0.05;
        double max_sig = 2.0 * cfg.r_max() * std::cbrt(phi_eq / cfg.phi()) * 1.1;
        md.init(cfg, gamma_init, max_sig);
        while (cfg.phi() < phi_eq) {
            double rem_ratio = std::cbrt(phi_eq / cfg.phi());
            // Approach smoothly without overshooting
            double cur_g = (rem_ratio < 1.01) ? 0.005 : gamma_init;
            md.init(cfg, cur_g, max_sig);
            md.run_collisions(5LL * N, cur_g, true, phi_eq);
            if (cfg.phi() > phi_eq) {
                cfg.scale_to_phi(phi_eq);
                break;
            }
        }
    }
    cfg.scale_to_phi(phi_eq);
    // Verify no overlap
    double hmin = compute_min_gap(cfg);
    if (hmin < 0.0) {
        std::cerr << "ERROR: overlap after init at phi_eq=" << phi_eq << " hmin=" << hmin << "\n";
        std::exit(1);
    }

    // Equilibrate at fixed phi_eq via EDMD, then decorrelate from collision contact via NVT MC
    cfg.init_velocities(rng);
    EDMD md;
    md.init(cfg, 0.0);
    md.run_collisions((long long)eq_coll_pp * N, 0.0, false);
    double mc_step = 0.05 * cfg.sigma_bar();
    run_nvt_mc(cfg, 25, mc_step, rng);
    // Reset unwrapped coords cleanly
    for (int i = 0; i < N; ++i) cfg.unwr[i] = cfg.pos[i];
    return cfg;
}

// ============================================================================
// SCHEME 1: LUBACHEVSKY-STILLINGER (LS) RAPID CRUNCHING
// Returns trajectory snapshots at target Z ladder + final jammed config.
// ============================================================================
struct Snapshot {
    double phi;
    double Z;
    double h_min;
    double h_mean_3N;
    double work_metric; // collisions/part (LS), FIRE steps (CM), or MC sweeps (MC)
    Config cfg;
};

// Advance LS crunch to jamming, capturing snapshots when Z crosses each value in Z_targets
// (and/or phi crosses phi_targets)
struct LSResult {
    Config jammed;
    double phi_J = 0.0;
    double phi_hmin_ratio = 0.0; // phi where h_mean_3N / h_min achieves its minimum
    std::vector<Snapshot> snaps;
};

LSResult run_ls_crunch(const Config& init_cfg, double gamma_ls, uint64_t seed,
                       const std::vector<double>& Z_targets, double Z_jam = 2e4) {
    LSResult res;
    Config c = init_cfg;
    std::mt19937_64 rng(seed);
    c.init_velocities(rng);
    for (int i = 0; i < c.N; ++i) c.unwr[i] = c.pos[i];

    // Upper bound on final diameter for constant cell grid
    double max_sig = 2.0 * c.r_max() * std::cbrt(0.72 / c.phi()) * 1.05;
    EDMD md;

    size_t next_z = 0;
    double best_ratio = 1e30;
    long long total_coll = 0;
    int chunk_pp = 12;
    double prev_phi = c.phi();
    int stall_count = 0;

    for (int step = 0; step < 50000; ++step) {
        md.virial_sum = 0.0;
        md.t_total = 0.0;
        md.init(c, gamma_ls, max_sig);
        long long dc = md.run_collisions((long long)chunk_pp * c.N, gamma_ls, true);
        total_coll += dc;

        double phi_now = c.phi();
        double Z_est = (md.t_total > 0.0) ? (1.0 + md.virial_sum / (3.0 * c.N * md.t_total)) : 1e9;
        // Scale chunk size with Z so compression stays fast across 4 decades of Z
        if (Z_est < 25.0) chunk_pp = 15;
        else if (Z_est < 150.0) chunk_pp = 20;
        else if (Z_est < 1000.0) chunk_pp = 35;
        else chunk_pp = 60;

        // Track gap ratio minimum occasionally
        if (phi_now > 0.56 && (step % 3 == 0)) {
            GapStats gs = compute_gap_stats(c);
            if (gs.h_min > 1e-12) {
                double rat = gs.h_mean_3N / gs.h_min;
                if (rat < best_ratio) {
                    best_ratio = rat;
                    res.phi_hmin_ratio = phi_now;
                }
            }
        }

        // Capture snapshot whenever Z_est crosses Z_targets[next_z]
        while (next_z < Z_targets.size() && Z_est >= Z_targets[next_z]) {
            // Advance 2 collisions/part at gamma=0 so snapshot isn't caught on a collision pair
            Config csnap = c;
            EDMD m0;
            m0.init(csnap, 0.0);
            m0.run_collisions(2LL * c.N, 0.0, false);
            double Z_acc = measure_Z_edmd(csnap, seed + 99991ULL * (next_z + 1), 10, 40);
            GapStats gs = compute_gap_stats(csnap);
            res.snaps.push_back({phi_now, Z_acc, gs.h_min, gs.h_mean_3N, (double)total_coll / c.N, csnap});
            next_z++;
        }

        // Stopping check: jammed when Z >= Z_jam or relative phi growth tiny
        double dphi_rel = (phi_now - prev_phi) / prev_phi;
        if (Z_est >= Z_jam) break;
        if (phi_now > 0.61 && dphi_rel < 1e-7) {
            stall_count++;
            if (stall_count >= 5) break;
        } else {
            stall_count = 0;
        }
        prev_phi = phi_now;
    }
    // Step off contact at end for clean min_gap > 0
    {
        EDMD m0;
        m0.init(c, 0.0);
        m0.run_collisions(2LL * c.N, 0.0, false);
    }
    res.jammed = c;
    res.phi_J = c.phi();
    return res;
}

// ============================================================================
// SCHEME 2: CHARBONNEAU & MORSE (2021) INFLATION + FIRE CRUNCHING (2009.00492)
// U_ij(h) = -ln(h) + (1+h)/c for 0 < h < c, where c is 3N-th smallest gap.
// Inflation: h'_n = alpha * h_n. FIRE cap: tau * 3 * N steps. Strict no-overlap!
// ============================================================================
struct CMResult {
    Config jammed;
    double phi_J = 0.0;
    double phi_G_ratio = 0.0; // phi at min(h_mean / h_min)
    double phi_G_cap = 0.0;   // first phi where n_fire hits cap tau*3*N
    int total_inflations = 0;
    std::vector<Snapshot> snaps;
    // Per-step log for diagnostics
    std::vector<std::array<double, 4>> trace; // phi, h_min, h_mean_3N, n_fire
};

CMResult run_cm_crunch(const Config& init_cfg, double alpha, double tau,
                       const std::vector<double>& Z_targets,
                       uint64_t seed, bool capture_snaps = true,
                       double stop_dphi = 1e-10) {
    CMResult res;
    Config c = init_cfg;
    int N = c.N;
    int max_fire = (int)std::round(tau * 3.0 * N);

    // Pair neighbor list for fast FIRE (pairs with h < h_nl)
    struct Pair { int i, j; double rij; };
    std::vector<Pair> nlist;
    std::vector<Vec3> pos_nl(N);
    std::vector<Vec3> vel(N), force(N), pos_old(N);

    auto build_nlist_and_cutoff = [&](double& h_min_out, double& c_cut_out, double& h_mean_out) {
        double rm = c.r_max();
        double search_h = std::max(0.5, 4.0 * h_min_out + 0.3);
        double search_r = 2.0 * rm * (1.0 + search_h);
        std::vector<std::pair<double, std::pair<int, int>>> cand;
        cand.reserve(N * 20);
        if (search_r < 0.33 && N >= 64) {
            CellList cl;
            cl.build(c.pos, search_r);
            for (int i = 0; i < N; ++i) {
                int cx, cy, cz;
                cl.coords(cl.cell_of[i], cx, cy, cz);
                for (int dx = -1; dx <= 1; ++dx)
                for (int dy = -1; dy <= 1; ++dy)
                for (int dz = -1; dz <= 1; ++dz) {
                    int c2 = cl.cid(cx + dx, cy + dy, cz + dz);
                    for (int j = cl.head[c2]; j != -1; j = cl.next[j]) {
                        if (j <= i) continue;
                        Vec3 dr = mic(c.pos[i], c.pos[j]);
                        double d2 = norm2(dr);
                        if (d2 < search_r * search_r) {
                            double rij = c.rad[i] + c.rad[j];
                            double h = std::sqrt(d2) / rij - 1.0;
                            cand.push_back({h, {i, j}});
                        }
                    }
                }
            }
        } else {
            for (int i = 0; i < N; ++i)
            for (int j = i + 1; j < N; ++j) {
                Vec3 dr = mic(c.pos[i], c.pos[j]);
                double rij = c.rad[i] + c.rad[j];
                double h = std::sqrt(norm2(dr)) / rij - 1.0;
                cand.push_back({h, {i, j}});
            }
        }
        int k3N = std::min((int)cand.size(), 3 * N);
        // If not enough pairs in search_r, do O(N^2)
        if (k3N < 3 * N && N <= 4096) {
            cand.clear();
            for (int i = 0; i < N; ++i)
            for (int j = i + 1; j < N; ++j) {
                Vec3 dr = mic(c.pos[i], c.pos[j]);
                double rij = c.rad[i] + c.rad[j];
                double h = std::sqrt(norm2(dr)) / rij - 1.0;
                cand.push_back({h, {i, j}});
            }
            k3N = std::min((int)cand.size(), 3 * N);
        }
        std::nth_element(cand.begin(), cand.begin() + (k3N - 1), cand.end(),
                         [](const auto& a, const auto& b){ return a.first < b.first; });
        c_cut_out = cand[k3N - 1].first;
        double hm = 1e30, sum = 0.0;
        for (int k = 0; k < k3N; ++k) {
            if (cand[k].first < hm) hm = cand[k].first;
            sum += cand[k].first;
        }
        h_min_out = hm;
        h_mean_out = sum / k3N;

        // Build neighbor list containing all pairs up to max(1.6 * c_cut, c_cut + 0.15)
        double h_skin = std::max(1.6 * c_cut_out, c_cut_out + 0.12);
        nlist.clear();
        for (const auto& kv : cand) {
            if (kv.first < h_skin) {
                int i = kv.second.first, j = kv.second.second;
                nlist.push_back({i, j, c.rad[i] + c.rad[j]});
            }
        }
        pos_nl = c.pos;
    };

    auto eval_forces_and_hmin = [&](double c_cut, double& hmin_out) -> bool {
        for (int i = 0; i < N; ++i) force[i] = {0, 0, 0};
        double hm = 1e30;
        double inv_c = 1.0 / c_cut;
        for (const auto& pr : nlist) {
            Vec3 dr = mic(c.pos[pr.i], c.pos[pr.j]);
            double d2 = norm2(dr);
            double d = std::sqrt(d2);
            double h = d / pr.rij - 1.0;
            if (h <= 0.0) { hmin_out = h; return false; } // overlap!
            if (h < hm) hm = h;
            if (h < c_cut) {
                double fmag = (1.0 / h - inv_c) / (pr.rij * d);
                Vec3 f = dr * fmag;
                force[pr.i] += f;
                force[pr.j] -= f;
            }
        }
        hmin_out = hm;
        return true;
    };

    double best_ratio = 1e30;
    bool hit_cap = false;
    size_t next_z = 0;
    double h_min = compute_min_gap(c);
    double c_cut = 0.2, h_mean = 0.2;
    double h_ref = h_min;
    int last_nl_build = -100;

    for (int infl = 0; infl < 25000; ++infl) {
        double phi_prev = c.phi();
        // Rebuild exact cell-list neighbor list every step so zero overlaps can ever be missed
        build_nlist_and_cutoff(h_min, c_cut, h_mean);
        last_nl_build = infl;
        if (h_min <= 0.0) break;
        // Prevent rare extreme-value initial fluid gaps (h_0 ~ 1e-5) from requiring >25,000 dilute steps
        // (Arceri-Corwin initial gap regularization floor h_0 >= 3e-3 in dilute fluid phi < 0.55)
        if (infl == 0) h_ref = std::max(h_min, 3e-3);
        else h_ref = std::min(h_ref, std::max(h_min, (phi_prev < 0.55) ? 3e-3 : 0.0));

        // Sub-step (i): Inflation so new min gap = alpha * h_min
        double target_h = h_ref;
        double lam = (1.0 + h_min) / (1.0 + alpha * h_min);
        for (int i = 0; i < N; ++i) c.rad[i] *= lam;
        for (auto& pr : nlist) pr.rij *= lam;
        c_cut = (1.0 + c_cut) / lam - 1.0;
        double h_curr = alpha * h_min;
        double phi_now = c.phi();

        double dphi_rel = phi_now / phi_prev - 1.0;

        // Sub-step (ii): FIRE minimization until h_min >= target_h or steps == max_fire
        double sig_b = c.sigma_bar();
        double dt = 0.15 * h_curr * sig_b;
        double dt_max = 3.0 * h_curr * sig_b;
        double dt_min = 1e-9 * h_curr * sig_b;
        double f_inc = 1.1, f_dec = 0.5, a_start = 0.1, f_a = 0.99;
        int N_min = 5;
        double a_fire = a_start;
        int n_pos = 0;
        for (int i = 0; i < N; ++i) vel[i] = {0, 0, 0};

        double h_eval = h_curr;
        eval_forces_and_hmin(c_cut, h_eval);
        double max_disp_nl = 0.0;
        double skin_thresh = 0.25 * std::max(0.6 * c_cut, 0.10) * sig_b;

        int steps = 0;
        for (steps = 1; steps <= max_fire; ++steps) {
            pos_old = c.pos;
            double max_dr = 0.0;
            double disp_cap = 0.45 * std::max(h_eval, 1e-12) * sig_b;
            for (int i = 0; i < N; ++i) {
                vel[i] += force[i] * dt;
            }
            // FIRE velocity mixing
            double P = 0.0, f2 = 0.0, v2 = 0.0;
            for (int i = 0; i < N; ++i) {
                P += dot(force[i], vel[i]);
                f2 += norm2(force[i]);
                v2 += norm2(vel[i]);
            }
            if (f2 > 0.0 && v2 > 0.0) {
                double ratio_vf = std::sqrt(v2 / f2);
                for (int i = 0; i < N; ++i) {
                    vel[i] = vel[i] * (1.0 - a_fire) + force[i] * (a_fire * ratio_vf);
                }
            }
            // Compute step and cap if huge
            double max_step = 0.0;
            for (int i = 0; i < N; ++i) {
                double s = std::sqrt(norm2(vel[i])) * dt;
                if (s > max_step) max_step = s;
            }
            double step_scale = (max_step > disp_cap && max_step > 0.0) ? (disp_cap / max_step) : 1.0;
            for (int i = 0; i < N; ++i) {
                Vec3 dr = vel[i] * (dt * step_scale);
                c.pos[i] = wrap_vec(c.pos[i] + dr);
                double dnorm = std::sqrt(norm2(dr));
                if (dnorm > max_dr) max_dr = dnorm;
            }
            max_disp_nl += max_dr;
            if (max_disp_nl > skin_thresh) {
                // Rebuild neighbor list safely before checking overlap
                double dummy_hm = h_eval, dummy_cc = c_cut, dummy_mean = h_mean;
                build_nlist_and_cutoff(dummy_hm, dummy_cc, dummy_mean);
                // Keep c_cut fixed during current inflation step's FIRE minimization?
                // Updating nlist only; keep c_cut consistent
                max_disp_nl = 0.0;
            }

            double h_new = 0.0;
            bool ok = eval_forces_and_hmin(c_cut, h_new);
            if (!ok) {
                // Reject overlap step, halve dt, zero velocity
                c.pos = pos_old;
                for (int i = 0; i < N; ++i) vel[i] = {0, 0, 0};
                dt = std::max(dt_min, dt * 0.5);
                a_fire = a_start;
                n_pos = 0;
                eval_forces_and_hmin(c_cut, h_eval);
                continue;
            }
            // Update unwrapped coords
            for (int i = 0; i < N; ++i) {
                c.unwr[i] += mic(c.pos[i], pos_old[i]);
            }
            h_eval = h_new;
            if (P > 0.0) {
                n_pos++;
                if (n_pos > N_min) {
                    dt = std::min(dt * f_inc, dt_max);
                    a_fire *= f_a;
                }
            } else {
                for (int i = 0; i < N; ++i) vel[i] = {0, 0, 0};
                dt = std::max(dt_min, dt * f_dec);
                a_fire = a_start;
                n_pos = 0;
            }
            if (h_eval >= target_h) break;
        }
        if (steps > max_fire) steps = max_fire;

        // Verify strict no-overlap occasionally and get exact gap ratio (skip full O(N) scan in dilute steps!)
        GapStats gs;
        if (phi_now >= 0.52 || infl % 10 == 0) {
            gs = compute_gap_stats(c);
            if (gs.h_min < 0.0) {
                double fix = 1.0 + gs.h_min - 1e-12;
                for (int i = 0; i < N; ++i) c.rad[i] *= fix;
                gs = compute_gap_stats(c);
                last_nl_build = -100;
            }
        } else {
            gs.h_min = h_eval;
            gs.h_mean_3N = h_mean;
        }
        double rat = (gs.h_min > 0.0) ? (gs.h_mean_3N / gs.h_min) : 1e30;
        if (phi_now > 0.50 && rat < best_ratio) {
            best_ratio = rat;
            res.phi_G_ratio = phi_now;
        }
        if (!hit_cap && steps >= max_fire) {
            hit_cap = true;
            res.phi_G_cap = phi_now;
        }
        res.trace.push_back({phi_now, gs.h_min, gs.h_mean_3N, (double)steps});

        // Estimate Z ~ 1 / h_min rough proxy to decide when to measure exact EDMD Z for snapshots
        if (capture_snaps && next_z < Z_targets.size() && phi_now > 0.52) {
            // Measure EDMD Z when estimated pressure 3 / h_mean or 0.5 / h_min approaches target
            double Z_proxy = 1.0 / std::max(gs.h_min, 1e-12);
            if (Z_proxy >= 0.35 * Z_targets[next_z] || (infl % 15 == 0 && phi_now > 0.56)) {
                double Z_acc = measure_Z_edmd(c, seed + 77713ULL * (infl + 1), 10, 40);
                while (next_z < Z_targets.size() && Z_acc >= Z_targets[next_z]) {
                    res.snaps.push_back({phi_now, Z_acc, gs.h_min, gs.h_mean_3N, (double)steps, c});
                    next_z++;
                }
            }
        }

        res.total_inflations = infl + 1;
        if (dphi_rel < stop_dphi && phi_now > 0.55) break;
    }

    res.jammed = c;
    res.phi_J = c.phi();
    return res;
}

// ============================================================================
// SCHEME 3: STOCHASTIC HARD-SPHERE MONTE CARLO CRUNCHING
// Iterative inflation (h' = alpha * h) + n_mc sweeps of local Metropolis MC moves
// ============================================================================
struct MCResult {
    Config jammed;
    double phi_J = 0.0;
    double phi_G_ratio = 0.0;
    std::vector<Snapshot> snaps;
};

// Perform n_sweeps of constant-volume hard-sphere Metropolis MC moves with auto-tuned step size
double run_nvt_mc(Config& c, int n_sweeps, double& step_size, std::mt19937_64& rng) {
    int N = c.N;
    double rm = c.r_max();
    CellList cl;
    double cell_min = 2.0 * rm * 1.05;
    cl.build(c.pos, cell_min);
    // Use doubly-linked cell list for fast O(1) updates
    int M = cl.M;
    double inv_w = cl.inv_w;
    std::vector<int> head = cl.head, next = cl.next, cell_of = cl.cell_of;
    std::vector<int> prev(N, -1);
    for (int cid = 0; cid < M*M*M; ++cid) {
        int p = -1;
        for (int i = head[cid]; i != -1; i = next[i]) {
            prev[i] = p;
            p = i;
        }
    }

    std::uniform_real_distribution<double> u01(-1.0, 1.0);
    std::uniform_int_distribution<int> ui(0, N - 1);
    long long acc = 0, tot = 0;
    long long sw_acc = 0;

    for (int sw = 0; sw < n_sweeps; ++sw) {
        sw_acc = 0;
        for (int m = 0; m < N; ++m) {
            int i = ui(rng);
            Vec3 dp(u01(rng) * step_size, u01(rng) * step_size, u01(rng) * step_size);
            Vec3 p_new = wrap_vec(c.pos[i] + dp);
            int cx = std::min(M - 1, std::max(0, (int)(p_new.x * inv_w)));
            int cy = std::min(M - 1, std::max(0, (int)(p_new.y * inv_w)));
            int cz = std::min(M - 1, std::max(0, (int)(p_new.z * inv_w)));
            int new_c = (cx * M + cy) * M + cz;

            bool overlap = false;
            for (int dx = -1; dx <= 1 && !overlap; ++dx)
            for (int dy = -1; dy <= 1 && !overlap; ++dy)
            for (int dz = -1; dz <= 1 && !overlap; ++dz) {
                int c2 = (((cx + dx + M) % M) * M + ((cy + dy + M) % M)) * M + ((cz + dz + M) % M);
                for (int j = head[c2]; j != -1; j = next[j]) {
                    if (j == i) continue;
                    Vec3 dr = mic(p_new, c.pos[j]);
                    double rij = c.rad[i] + c.rad[j];
                    if (norm2(dr) <= rij * rij) { overlap = true; break; }
                }
            }
            if (!overlap) {
                c.pos[i] = p_new;
                c.unwr[i] += dp;
                int old_c = cell_of[i];
                if (new_c != old_c) {
                    int p = prev[i], n = next[i];
                    if (p != -1) next[p] = n; else head[old_c] = n;
                    if (n != -1) prev[n] = p;
                    cell_of[i] = new_c;
                    prev[i] = -1;
                    next[i] = head[new_c];
                    if (head[new_c] != -1) prev[head[new_c]] = i;
                    head[new_c] = i;
                }
                acc++;
                sw_acc++;
            }
            tot++;
        }
        double rate = (double)sw_acc / N;
        if (rate < 0.30) step_size *= 0.85;
        else if (rate > 0.50) step_size = std::min(0.25, step_size * 1.15);
    }
    return (tot > 0) ? (double)acc / tot : 0.0;
}

// Scheme 3: Stochastic Hard-Sphere Monte Carlo Crunching (overdamped local Metropolis + gap inflation)
// Strictly preserves no-overlap (h_ij > 0) at every step; purely stochastic single-particle local MC moves.
// param1 = alpha_mc (gap retention factor, e.g. 0.25 -> saturates 75% of h_min per inflation)
// param2 = n_mc_sweeps per inflation step (e.g. 4)
MCResult run_mc_crunch(const Config& init_cfg, double alpha_mc, int n_mc_sweeps,
                       uint64_t seed, const std::vector<double>& Z_targets,
                       double Z_jam = 8000.0) {
    MCResult res;
    Config c = init_cfg;
    int N = c.N;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> um1(-1.0, 1.0);
    std::uniform_int_distribution<int> ui(0, N - 1);

    double step_r = 0.05 * c.sigma_bar();
    double best_ratio = 1e30;
    size_t next_z = 0;

    double max_sig = 2.0 * c.r_max() * std::cbrt(0.72 / c.phi()) * 1.05;
    int M = std::max(3, (int)std::floor(1.0 / max_sig));
    double inv_w = (double)M;
    std::vector<int> head(M*M*M, -1), next(N, -1), prev(N, -1), cell_of(N, -1);
    for (int i = 0; i < N; ++i) {
        int cx = std::min(M - 1, std::max(0, (int)(c.pos[i].x * inv_w)));
        int cy = std::min(M - 1, std::max(0, (int)(c.pos[i].y * inv_w)));
        int cz = std::min(M - 1, std::max(0, (int)(c.pos[i].z * inv_w)));
        int cid = (cx * M + cy) * M + cz;
        cell_of[i] = cid;
        prev[i] = -1;
        next[i] = head[cid];
        if (head[cid] != -1) prev[head[cid]] = i;
        head[cid] = i;
    }

    auto fast_min_gap = [&]() -> double {
        double hm = 1e30;
        for (int i = 0; i < N; ++i) {
            int cid = cell_of[i];
            int cz = cid % M, t = cid / M, cy = t % M, cx = t / M;
            for (int dx = -1; dx <= 1; ++dx) {
                int nx = (cx + dx + M) % M;
                for (int dy = -1; dy <= 1; ++dy) {
                    int nxy = (nx * M + ((cy + dy + M) % M)) * M;
                    for (int dz = -1; dz <= 1; ++dz) {
                        int c2 = nxy + ((cz + dz + M) % M);
                        for (int j = head[c2]; j != -1; j = next[j]) {
                            if (j <= i) continue;
                            double rx = c.pos[i].x - c.pos[j].x; rx -= std::nearbyint(rx);
                            double ry = c.pos[i].y - c.pos[j].y; ry -= std::nearbyint(ry);
                            double rz = c.pos[i].z - c.pos[j].z; rz -= std::nearbyint(rz);
                            double rij = c.rad[i] + c.rad[j];
                            double h = std::sqrt(rx*rx + ry*ry + rz*rz) / rij - 1.0;
                            if (h < hm) hm = h;
                        }
                    }
                }
            }
        }
        return hm;
    };

    long long tot_sw = 0;
    double prev_phi = c.phi();
    int stall_cnt = 0;
    double last_Z = 0.0;

    for (int infl = 1; infl <= 30000; ++infl) {
        double hm = fast_min_gap();
        // Strict no-overlap uniform inflation (if roundoff put hm <= 1e-12, skip inflation and let MC separate)
        if (hm > 1e-12) {
            double lam = (1.0 + hm) / (1.0 + alpha_mc * hm);
            for (int i = 0; i < N; ++i) c.rad[i] *= lam;
        } else if (hm < 0.0) {
            // Restore strict non-overlap if floating-point roundoff touched
            double fix = 1.0 + hm - 1e-12;
            for (int i = 0; i < N; ++i) c.rad[i] *= fix;
        }

        // Local stochastic hard-sphere Metropolis MC sweeps
        int nsw = std::max(1, n_mc_sweeps);
        for (int sw = 0; sw < nsw; ++sw) {
            tot_sw++;
            int r_acc = 0;
            for (int m = 0; m < N; ++m) {
                int i = ui(rng);
                Vec3 dp(um1(rng) * step_r, um1(rng) * step_r, um1(rng) * step_r);
                Vec3 p_new = wrap_vec(c.pos[i] + dp);
                int cx = std::min(M - 1, std::max(0, (int)(p_new.x * inv_w)));
                int cy = std::min(M - 1, std::max(0, (int)(p_new.y * inv_w)));
                int cz = std::min(M - 1, std::max(0, (int)(p_new.z * inv_w)));
                int new_c = (cx * M + cy) * M + cz;
                bool ov = false;
                for (int dx = -1; dx <= 1 && !ov; ++dx) {
                    int nx = (cx + dx + M) % M;
                    for (int dy = -1; dy <= 1 && !ov; ++dy) {
                        int nxy = (nx * M + ((cy + dy + M) % M)) * M;
                        for (int dz = -1; dz <= 1 && !ov; ++dz) {
                            int c2 = nxy + ((cz + dz + M) % M);
                            for (int j = head[c2]; j != -1; j = next[j]) {
                                if (j == i) continue;
                                double rx = p_new.x - c.pos[j].x; rx -= std::nearbyint(rx);
                                double ry = p_new.y - c.pos[j].y; ry -= std::nearbyint(ry);
                                double rz = p_new.z - c.pos[j].z; rz -= std::nearbyint(rz);
                                double rij = c.rad[i] + c.rad[j];
                                if (rx*rx + ry*ry + rz*rz <= rij * rij) { ov = true; break; }
                            }
                        }
                    }
                }
                if (!ov) {
                    c.pos[i] = p_new;
                    c.unwr[i] += dp;
                    int old_c = cell_of[i];
                    if (new_c != old_c) {
                        int p = prev[i], n = next[i];
                        if (p != -1) next[p] = n; else head[old_c] = n;
                        if (n != -1) prev[n] = p;
                        cell_of[i] = new_c;
                        prev[i] = -1;
                        next[i] = head[new_c];
                        if (head[new_c] != -1) prev[head[new_c]] = i;
                        head[new_c] = i;
                    }
                    r_acc++;
                }
            }
            double r_rate = (double)r_acc / N;
            if (r_rate < 0.30) step_r *= 0.85;
            else if (r_rate > 0.48) step_r = std::min(0.25, step_r * 1.15);
        }

        double phi_now = c.phi();
        // Check Z targets & gap stats once in dense regime
        int check_int = (phi_now < 0.56) ? 200 : (phi_now < 0.61 ? 40 : 25);
        if (infl % check_int == 0 && phi_now >= 0.55) {
            GapStats gs = compute_gap_stats(c);
            if (gs.h_min > 0.0) {
                double rat = gs.h_mean_3N / gs.h_min;
                if (rat < best_ratio) { best_ratio = rat; res.phi_G_ratio = phi_now; }
            }
            // Only call EDMD Z check when needed
            bool check_z = (last_Z >= 20.0) || (phi_now >= 0.57);
            if (check_z) {
                double Z_acc = measure_Z_edmd(c, seed + 55577ULL * infl, 8, 30);
                last_Z = Z_acc;
                while (next_z < Z_targets.size() && Z_acc >= Z_targets[next_z]) {
                    res.snaps.push_back({phi_now, Z_acc, gs.h_min, gs.h_mean_3N, (double)tot_sw, c});
                    next_z++;
                }
                if (Z_acc >= Z_jam) break;
            }
            double dphi_rel = (phi_now - prev_phi) / prev_phi;
            if (phi_now > 0.61 && dphi_rel < 1e-7) {
                stall_cnt++;
                if (stall_cnt >= 6) break;
            } else stall_cnt = 0;
            prev_phi = phi_now;
        }
    }
    res.jammed = c;
    res.phi_J = c.phi();
    return res;
}

// ============================================================================
// CONTACT NETWORK & RATTLER REMOVAL AT JAMMING
// ============================================================================
struct ContactNet {
    std::vector<uint64_t> edges; // sorted packed (i<<32 | j) for non-rattler contacts
    std::vector<int> is_rattler;
    int n_non_rattler = 0;
    double z_eff = 0.0;
};

ContactNet extract_contacts(const Config& c, double h_cut = 1e-4) {
    int N = c.N;
    std::vector<std::vector<int>> adj(N);
    double rm = c.r_max();
    CellList cl;
    cl.build(c.pos, 2.0 * rm * (1.0 + h_cut + 0.02));
    for (int i = 0; i < N; ++i) {
        int cx, cy, cz;
        cl.coords(cl.cell_of[i], cx, cy, cz);
        for (int dx = -1; dx <= 1; ++dx)
        for (int dy = -1; dy <= 1; ++dy)
        for (int dz = -1; dz <= 1; ++dz) {
            int c2 = cl.cid(cx + dx, cy + dy, cz + dz);
            for (int j = cl.head[c2]; j != -1; j = cl.next[j]) {
                if (j <= i) continue;
                Vec3 dr = mic(c.pos[i], c.pos[j]);
                double h = std::sqrt(norm2(dr)) / (c.rad[i] + c.rad[j]) - 1.0;
                if (h <= h_cut) {
                    adj[i].push_back(j);
                    adj[j].push_back(i);
                }
            }
        }
    }
    // Iteratively remove rattlers (< d+1 = 4 contacts in 3D)
    std::vector<int> rattler(N, 0);
    std::vector<int> deg(N, 0);
    for (int i = 0; i < N; ++i) deg[i] = (int)adj[i].size();
    bool changed = true;
    while (changed) {
        changed = false;
        for (int i = 0; i < N; ++i) {
            if (!rattler[i] && deg[i] < 4) {
                rattler[i] = 1;
                changed = true;
                for (int j : adj[i]) deg[j]--;
            }
        }
    }
    ContactNet cn;
    cn.is_rattler = rattler;
    for (int i = 0; i < N; ++i) {
        if (!rattler[i]) {
            cn.n_non_rattler++;
            for (int j : adj[i]) {
                if (!rattler[j] && j > i) {
                    cn.edges.push_back(((uint64_t)i << 32) | (uint32_t)j);
                }
            }
        }
    }
    std::sort(cn.edges.begin(), cn.edges.end());
    cn.z_eff = (cn.n_non_rattler > 0) ? (2.0 * cn.edges.size() / cn.n_non_rattler) : 0.0;
    return cn;
}

double contact_jaccard_dist(const ContactNet& a, const ContactNet& b) {
    size_t i = 0, j = 0, inter = 0;
    while (i < a.edges.size() && j < b.edges.size()) {
        if (a.edges[i] == b.edges[j]) { inter++; i++; j++; }
        else if (a.edges[i] < b.edges[j]) i++;
        else j++;
    }
    size_t uni = a.edges.size() + b.edges.size() - inter;
    return (uni > 0) ? (1.0 - (double)inter / uni) : 1.0;
}

// ============================================================================
// CLONE OBSERVABLES: MSD, Delta_ab, chi_AB, S_AB(k), F(tw), Ultrametricity
// ============================================================================
struct KShell {
    int n2;
    double k_norm; // k * sigma_bar
    std::vector<std::array<int, 3>> vecs;
};

std::vector<KShell> build_kshells(int max_n2 = 16) {
    std::vector<KShell> shells;
    for (int n2 = 1; n2 <= max_n2; ++n2) {
        KShell sh;
        sh.n2 = n2;
        sh.k_norm = 2.0 * PI * std::sqrt((double)n2);
        for (int nx = -4; nx <= 4; ++nx)
        for (int ny = -4; ny <= 4; ++ny)
        for (int nz = -4; nz <= 4; ++nz) {
            if (nx*nx + ny*ny + nz*nz == n2) {
                // Take hemisphere to avoid double counting k and -k
                if (nx > 0 || (nx == 0 && ny > 0) || (nx == 0 && ny == 0 && nz > 0)) {
                    sh.vecs.push_back({nx, ny, nz});
                }
            }
        }
        if (!sh.vecs.empty()) shells.push_back(sh);
    }
    return shells;
}

// Precompute neighbor lists for cage-relative coordinates (r_ij < 1.45*(r_i+r_j))
std::vector<std::vector<int>> build_cr_neighbors(const Config& c) {
    int N = c.N;
    std::vector<std::vector<int>> nb(N);
    double rm = c.r_max();
    double cut = 2.0 * rm * 1.5;
    if (cut < 0.33 && N >= 64) {
        CellList cl;
        cl.build(c.pos, cut);
        for (int i = 0; i < N; ++i) {
            int cx, cy, cz;
            cl.coords(cl.cell_of[i], cx, cy, cz);
            for (int dx = -1; dx <= 1; ++dx)
            for (int dy = -1; dy <= 1; ++dy)
            for (int dz = -1; dz <= 1; ++dz) {
                int c2 = cl.cid(cx + dx, cy + dy, cz + dz);
                for (int j = cl.head[c2]; j != -1; j = cl.next[j]) {
                    if (j <= i) continue;
                    Vec3 dr = mic(c.pos[i], c.pos[j]);
                    double rc = 1.45 * (c.rad[i] + c.rad[j]);
                    if (norm2(dr) < rc * rc) {
                        nb[i].push_back(j);
                        nb[j].push_back(i);
                    }
                }
            }
        }
    } else {
        for (int i = 0; i < N; ++i)
        for (int j = i + 1; j < N; ++j) {
            Vec3 dr = mic(c.pos[i], c.pos[j]);
            double rc = 1.45 * (c.rad[i] + c.rad[j]);
            if (norm2(dr) < rc * rc) {
                nb[i].push_back(j);
                nb[j].push_back(i);
            }
        }
    }
    return nb;
}

// Compute ultrametricity stats from symmetric Nc x Nc distance matrix d_ab = sqrt(Delta_ab)
struct UMStats {
    double K_um = 0.0;       // <(d_max - d_med) / d_min>
    double K_norm = 0.0;     // <(d_max - d_med) / (d_max - d_min)>
    double K_um_null = 0.0;
    double K_norm_null = 0.0;
    double K_norm_null_sd = 0.0;
    double K_norm_star = 0.0; // exact independence-preserving Euclidean star-topology null
};

UMStats compute_ultrametricity(const std::vector<double>& dmat, int Nc, uint64_t seed, int n_shuf = 100) {
    auto eval_mat = [&](const std::vector<double>& M) -> std::pair<double, double> {
        double s1 = 0.0, s2 = 0.0;
        long long cnt = 0, cnt2 = 0;
        for (int a = 0; a < Nc; ++a)
        for (int b = a + 1; b < Nc; ++b)
        for (int c = b + 1; c < Nc; ++c) {
            double x = M[a*Nc + b], y = M[a*Nc + c], z = M[b*Nc + c];
            if (x > y) std::swap(x, y);
            if (y > z) std::swap(y, z);
            if (x > y) std::swap(x, y);
            if (x > 1e-15) { s1 += (z - y) / x; cnt++; }
            if (z - x > 1e-15) { s2 += (z - y) / (z - x); cnt2++; }
        }
        return {cnt ? s1 / cnt : 0.0, cnt2 ? s2 / cnt2 : 0.0};
    };
    UMStats u;
    auto [k1, k2] = eval_mat(dmat);
    u.K_um = k1;
    u.K_norm = k2;

    // Exact finite-Nc Euclidean star-topology null: d_star(a,b) = sqrt(r_a^2 + r_b^2)
    // where r_a^2 = (1/(Nc-2)) * (sum_{b!=a} d_{ab}^2 - (1/(2*(Nc-1))) * sum_{c!=d} d_{cd}^2)
    if (Nc >= 3) {
        double tot_d2 = 0.0;
        std::vector<double> row_d2(Nc, 0.0);
        for (int a = 0; a < Nc; ++a)
        for (int b = 0; b < Nc; ++b) {
            if (a == b) continue;
            double d2 = dmat[a*Nc + b] * dmat[a*Nc + b];
            row_d2[a] += d2;
            tot_d2 += d2;
        }
        double S = tot_d2 / (2.0 * (Nc - 1));
        std::vector<double> r2(Nc, 0.0);
        for (int a = 0; a < Nc; ++a) r2[a] = std::max(0.0, (row_d2[a] - S) / (Nc - 2));
        std::vector<double> star(Nc * Nc, 0.0);
        for (int a = 0; a < Nc; ++a)
        for (int b = a + 1; b < Nc; ++b) {
            star[a*Nc + b] = star[b*Nc + a] = std::sqrt(r2[a] + r2[b]);
        }
        u.K_norm_star = eval_mat(star).second;
    }

    std::vector<double> vals;
    vals.reserve(Nc * (Nc - 1) / 2);
    for (int a = 0; a < Nc; ++a)
    for (int b = a + 1; b < Nc; ++b) vals.push_back(dmat[a*Nc + b]);

    std::mt19937_64 rng(seed);
    std::vector<double> shuf(Nc * Nc, 0.0);
    double sum1 = 0.0, sum2 = 0.0, sum2_sq = 0.0;
    for (int s = 0; s < n_shuf; ++s) {
        std::shuffle(vals.begin(), vals.end(), rng);
        int idx = 0;
        for (int a = 0; a < Nc; ++a)
        for (int b = a + 1; b < Nc; ++b) {
            shuf[a*Nc + b] = shuf[b*Nc + a] = vals[idx++];
        }
        auto [sk1, sk2] = eval_mat(shuf);
        sum1 += sk1;
        sum2 += sk2;
        sum2_sq += sk2 * sk2;
    }
    u.K_um_null = sum1 / n_shuf;
    u.K_norm_null = sum2 / n_shuf;
    double var = std::max(0.0, sum2_sq / n_shuf - u.K_norm_null * u.K_norm_null);
    u.K_norm_null_sd = std::sqrt(var);
    return u;
}

// ============================================================================
// CLI SUBCOMMANDS
// ============================================================================

// Mode 1: bench_eos — verify equilibrium fluid Z(phi) vs exact BMCSL + timing check
void cmd_bench_eos(int N, uint64_t seed) {
    std::cout << "# Bench BMCSL EOS (N=" << N << ")\n";
    std::cout << "phi,Z_edmd,Z_bmcsl,rel_err,min_gap\n";
    for (double phi : {0.20, 0.30, 0.40, 0.48}) {
        Config c = make_equilibrated_fluid(N, phi, seed + (uint64_t)(phi*1000), 400);
        double Z = measure_Z_edmd(c, seed + 12345, 50, 300);
        double Zb = bmcsl_Z(phi);
        double hm = compute_min_gap(c);
        std::cout << std::fixed << std::setprecision(6)
                  << phi << "," << Z << "," << Zb << "," << (Z - Zb)/Zb << "," << hm << "\n";
    }
}

// Mode 2: bench_cm — verify Charbonneau & Morse (2009.00492) onset curve phi_J(phi_eq) and phi_G
void cmd_bench_cm(int N, int Ns, double alpha, double tau, uint64_t seed, const std::string& phi_list_str) {
    std::vector<double> phis;
    std::stringstream ss(phi_list_str);
    std::string tok;
    while (std::getline(ss, tok, ',')) phis.push_back(std::stod(tok));

    std::cout << "N,phi_eq,sample,alpha,tau,phi_J,phi_G_ratio,phi_G_cap,n_infl,z_eff,frac_rattler,min_gap_final\n";
    std::vector<double> no_z;
    for (double phi_eq : phis) {
        int eq_c = (phi_eq > 0.45) ? 1200 : 300;
        for (int s = 0; s < Ns; ++s) {
            uint64_t sseed = seed + 1000003ULL * s + (uint64_t)(phi_eq * 10000) * 97ULL;
            Config init = make_equilibrated_fluid(N, phi_eq, sseed, eq_c);
            CMResult r = run_cm_crunch(init, alpha, tau, no_z, sseed + 7, false, 1e-10);
            ContactNet cn = extract_contacts(r.jammed, 1e-4);
            double hm = compute_min_gap(r.jammed);
            double fr = 1.0 - (double)cn.n_non_rattler / N;
            std::cout << N << "," << std::fixed << std::setprecision(6) << phi_eq << "," << s << ","
                      << alpha << "," << tau << "," << std::setprecision(8)
                      << r.phi_J << "," << r.phi_G_ratio << "," << r.phi_G_cap << ","
                      << r.total_inflations << "," << std::setprecision(4) << cn.z_eff << ","
                      << fr << "," << std::scientific << std::setprecision(3) << hm << "\n";
            std::cout.flush();
        }
    }
}

// Mode 3: probe_thermal — Experiment A:
// Crunch from dilute phi_eq using chosen scheme (LS / CM / MC), save snapshots at Z_targets,
// spawn Nc thermal clones at each snapshot, evolve with zero-growth EDMD (and optional MC),
// measure Delta(tw), Delta_ab(tw), Delta_ab_CR, Delta_ab_bb, q_ab, chi_AB (per-sample moments),
// S_AB(k) for k-shells, F(tw), decompression memory, ultrametricity, and gap histogram!
void cmd_probe_thermal(const std::string& scheme, int N, double phi_eq, int Ns, int Nc,
                       double param1, double param2, int cw_max, int do_decomp, int do_um,
                       uint64_t seed, const std::string& out_prefix) {
    // Z targets spanning fluid/aging (40) -> normal/crossover (100, 250) -> Gardner/pre-jamming (600, 1500, 4000)
    std::vector<double> Z_targets = {40, 100, 250, 600, 1500, 4000};
    // Exact power-of-2 doubling waiting-time checkpoints (so Delta is exactly Delta(cw/2, cw/2)!)
    std::vector<int> cw_grid;
    for (int c : {16, 32, 64, 128, 256, 512, 1024, 2048}) {
        if (c <= cw_max) cw_grid.push_back(c);
    }
    if (cw_grid.empty() || cw_grid.back() < cw_max) cw_grid.push_back(cw_max);

    auto kshells = build_kshells(16);
    int n_sh = (int)kshells.size();

    std::ofstream f_pair(out_prefix + "_pairs.csv");
    f_pair << "scheme,N,phi_eq,p1,p2,sample,z_idx,phi,Z_snap,Z_end,h_min,h_mean3N,frac_large,cw,"
           << "Delta,Delta_CR,Delta_bb,Delta_ab_mean,Delta_ab_var_in,Delta_ab_i_mean,Delta_ab_i_var,"
           << "Delta_ab_CR_mean,Delta_ab_CR_var_in,Delta_ab_CR_i_var,"
           << "Delta_ab_bb_mean,Delta_ab_bb_var_in,Delta_ab_bb_i_var,frac_bb,"
           << "q_ab_mean,q_ab_var_in,q_ab_i_var,F_tw,a_probe,"
           << "disj_Dab_mean,disj_Dab_var_in,disj_Dbb_var_in,disj_q_var_in";
    for (int k = 0; k < std::min(6, n_sh); ++k) f_pair << ",Sk_D_" << kshells[k].n2;
    for (int k = 0; k < std::min(6, n_sh); ++k) f_pair << ",Sk_q_" << kshells[k].n2;
    for (int k = 0; k < std::min(6, n_sh); ++k) f_pair << ",Sk_bb_" << kshells[k].n2;
    f_pair << ",q_ab_CR_mean,q_ab_CR_var_in,q_ab_CR_i_var,disj_qCR_var_in,a_probe_CR";
    for (int k = 0; k < std::min(6, n_sh); ++k) f_pair << ",Sk_qCR_" << kshells[k].n2;
    f_pair << "\n";

    std::ofstream f_decomp;
    if (do_decomp) {
        f_decomp.open(out_prefix + "_decomp.csv");
        f_decomp << "scheme,N,phi_eq,sample,z_idx,phi,Z_snap,phi_ref,Z_ref,"
                 << "D_hi,Dab_hi,D_ref,Dab_ref,D_dec,Dab_dec,Dab_bb_hi,Dab_bb_ref,Dab_bb_dec,"
                 << "q_hi,q_ref,q_dec,F_ref,F_dec\n";
    }

    std::ofstream f_um;
    if (do_um) {
        f_um.open(out_prefix + "_um.csv");
        f_um << "scheme,N,phi_eq,sample,z_idx,phi,Z_snap,cw,Nc,K_um,K_norm,K_um_null,K_norm_null,K_norm_null_sd,"
             << "K_norm_star,K_norm_bb,K_norm_bb_star,K_norm_CR,K_norm_CR_star\n";
    }

    std::ofstream f_gap(out_prefix + "_gaps.csv");
    f_gap << "scheme,N,phi_eq,sample,z_idx,phi,Z_snap,h_min,h_mean3N,frac_large,hist\n";

    std::ofstream f_jam(out_prefix + "_jam.csv");
    f_jam << "scheme,N,phi_eq,p1,p2,sample,phi_J,phi_G_ratio,z_eff,frac_rattler,min_gap_J\n";

    for (int s = 0; s < Ns; ++s) {
        uint64_t sseed = seed + 1000003ULL * s;
        Config init = make_equilibrated_fluid(N, phi_eq, sseed, (phi_eq > 0.45 ? 1200 : 300));

        std::vector<Snapshot> snaps;
        double phi_J = 0.0, phi_G_rat = 0.0;
        Config jammed;

        if (scheme == "LS") {
            auto r = run_ls_crunch(init, param1, sseed + 11, Z_targets, 6000.0);
            snaps = std::move(r.snaps);
            phi_J = r.phi_J;
            phi_G_rat = r.phi_hmin_ratio;
            jammed = std::move(r.jammed);
        } else if (scheme == "CM") {
            auto r = run_cm_crunch(init, param1, param2, Z_targets, sseed + 11, true, 1e-10);
            snaps = std::move(r.snaps);
            phi_J = r.phi_J;
            phi_G_rat = r.phi_G_ratio;
            jammed = std::move(r.jammed);
        } else if (scheme == "MC") {
            auto r = run_mc_crunch(init, param1, (int)param2, sseed + 11, Z_targets, 8000.0);
            snaps = std::move(r.snaps);
            phi_J = r.phi_J;
            phi_G_rat = r.phi_G_ratio;
            jammed = std::move(r.jammed);
        } else {
            std::cerr << "Unknown scheme: " << scheme << "\n";
            std::exit(1);
        }

        double h_contact = (scheme == "CM") ? 1e-4 : 1.5e-3;
        ContactNet cn = extract_contacts(jammed, h_contact);
        f_jam << scheme << "," << N << "," << phi_eq << "," << param1 << "," << param2 << "," << s << ","
              << std::fixed << std::setprecision(8) << phi_J << "," << phi_G_rat << ","
              << std::setprecision(4) << cn.z_eff << "," << (1.0 - (double)cn.n_non_rattler / N) << ","
              << std::scientific << std::setprecision(3) << compute_min_gap(jammed) << "\n";
        f_jam.flush();

        // Probe each captured snapshot
        for (size_t zi = 0; zi < snaps.size(); ++zi) {
            const Snapshot& sn = snaps[zi];
            double sig_b = sn.cfg.sigma_bar();
            double inv_sig2 = 1.0 / (sig_b * sig_b);
            auto cr_nb = build_cr_neighbors(sn.cfg);

            // Gap histogram
            std::vector<double> ghist;
            GapStats gs = compute_gap_stats(sn.cfg, &ghist, 60, -6.0, 0.0);
            f_gap << scheme << "," << N << "," << phi_eq << "," << s << "," << zi << ","
                  << std::fixed << std::setprecision(7) << sn.phi << "," << std::setprecision(2) << sn.Z << ","
                  << std::scientific << std::setprecision(4) << gs.h_min << "," << gs.h_mean_3N << ","
                  << std::fixed << std::setprecision(5) << gs.frac_large_01 << ",\"";
            for (size_t b = 0; b < ghist.size(); ++b) {
                if (b) f_gap << ";";
                f_gap << (int)ghist[b];
            }
            f_gap << "\"\n";

            // Initialize Nc clones from identical snapshot coordinates, independent MB velocities
            std::vector<Config> clones(Nc, sn.cfg);
            std::vector<EDMD> mds(Nc);
            std::vector<Vec3> ref_pos(N);
            for (int i = 0; i < N; ++i) ref_pos[i] = sn.cfg.pos[i];

            for (int a = 0; a < Nc; ++a) {
                std::mt19937_64 crng(sseed + 10007ULL * (zi + 1) + 7919ULL * (a + 1));
                clones[a].init_velocities(crng);
                for (int i = 0; i < N; ++i) clones[a].unwr[i] = clones[a].pos[i];
                mds[a].track_partners = true;
                mds[a].partners.assign(N, {});
                mds[a].init(clones[a], 0.0);
            }

            // Store clone positions at first checkpoint to compute single-clone MSD Delta(tw/2, tw/2)
            std::vector<std::vector<Vec3>> prev_unwr(Nc, std::vector<Vec3>(N));
            for (int a = 0; a < Nc; ++a) prev_unwr[a] = clones[a].unwr;

            int prev_cw = 0;
            double last_Delta = 0.0, last_Dab = 0.0, last_Dbb = 0.0, last_q = 0.0;

            for (int cw : cw_grid) {
                int dcw = cw - prev_cw;
                double Z_sum_end = 0.0;
                for (int a = 0; a < Nc; ++a) {
                    mds[a].virial_sum = 0.0;
                    mds[a].t_total = 0.0;
                    mds[a].init(clones[a], 0.0);
                    mds[a].run_collisions((long long)dcw * N, 0.0, false);
                    double Za = (mds[a].t_total > 0.0) ? (1.0 + mds[a].virial_sum / (3.0 * N * mds[a].t_total)) : sn.Z;
                    Z_sum_end += Za;
                }
                double Z_end = Z_sum_end / Nc;

                // Identify dynamic backbone particles (>= 4 distinct colliding partners in majority of clones)
                std::vector<int> is_bb(N, 0);
                int n_bb = 0;
                for (int i = 0; i < N; ++i) {
                    int ok_c = 0;
                    for (int a = 0; a < Nc; ++a) if ((int)mds[a].partners[i].size() >= 4) ok_c++;
                    if (ok_c * 2 >= Nc) { is_bb[i] = 1; n_bb++; }
                }
                if (n_bb < 10) { std::fill(is_bb.begin(), is_bb.end(), 1); n_bb = N; }

                // Compute single-clone MSD Delta(prev_cw -> cw) with COM subtraction
                double Delta = 0.0, Delta_CR = 0.0, Delta_bb = 0.0;
                for (int a = 0; a < Nc; ++a) {
                    std::vector<Vec3> du(N);
                    Vec3 cm(0, 0, 0);
                    for (int i = 0; i < N; ++i) {
                        du[i] = clones[a].unwr[i] - prev_unwr[a][i];
                        cm += du[i];
                    }
                    cm *= (1.0 / N);
                    for (int i = 0; i < N; ++i) du[i] -= cm;
                    double d_a = 0.0, d_cr = 0.0, d_bb = 0.0;
                    for (int i = 0; i < N; ++i) {
                        double sq = norm2(du[i]) * inv_sig2;
                        d_a += sq;
                        if (is_bb[i]) d_bb += sq;
                        Vec3 nb_avg(0, 0, 0);
                        int kn = (int)cr_nb[i].size();
                        if (kn > 0) {
                            for (int j : cr_nb[i]) nb_avg += du[j];
                            nb_avg *= (1.0 / kn);
                        }
                        d_cr += norm2(du[i] - nb_avg) * inv_sig2;
                    }
                    Delta += d_a / N;
                    Delta_CR += d_cr / N;
                    Delta_bb += d_bb / n_bb;
                }
                Delta /= Nc;
                Delta_CR /= Nc;
                Delta_bb /= Nc;

                // Probe scale for bounded Gaussian overlap q_ab: a_probe = sqrt(Delta) (adaptive cage scale!)
                double a_probe = std::sqrt(std::max(Delta, 1e-12));
                double inv_2a2 = 1.0 / (2.0 * a_probe * a_probe);
                double a_probe_CR = std::sqrt(std::max(Delta_CR, 1e-12));
                double inv_2a2_CR = 1.0 / (2.0 * a_probe_CR * a_probe_CR);

                // Pairwise clone statistics over all Nc*(Nc-1)/2 pairs + disjoint pairs
                int npairs = Nc * (Nc - 1) / 2;
                std::vector<double> Dab_list, Dcr_list, Dbb_list, q_list, qcr_list;
                std::vector<double> disj_Dab, disj_Dbb, disj_q, disj_qcr;
                Dab_list.reserve(npairs); Dcr_list.reserve(npairs);
                Dbb_list.reserve(npairs); q_list.reserve(npairs); qcr_list.reserve(npairs);
                std::vector<double> dmat(Nc * Nc, 0.0), dmat_bb(Nc * Nc, 0.0), dmat_cr(Nc * Nc, 0.0);

                double sum_ui = 0.0, sum_ui2 = 0.0;
                double sum_cri = 0.0, sum_cri2 = 0.0;
                double sum_bbi = 0.0, sum_bbi2 = 0.0;
                double sum_qi = 0.0, sum_qi2 = 0.0;
                double sum_qcri = 0.0, sum_qcri2 = 0.0;
                long long cnt_i = 0, cnt_bb = 0;
                int f_lt = 0;

                int n_sk = std::min(6, n_sh);
                std::vector<double> Sk_D(n_sk, 0.0), Sk_q(n_sk, 0.0), Sk_bb(n_sk, 0.0), Sk_qCR(n_sk, 0.0);
                int sk_pairs = 0;

                std::vector<Vec3> du(N);
                std::vector<double> u_d(N), u_q(N), u_qcr(N);

                for (int a = 0; a < Nc; ++a)
                for (int b = a + 1; b < Nc; ++b) {
                    Vec3 cm(0, 0, 0);
                    for (int i = 0; i < N; ++i) {
                        du[i] = clones[a].unwr[i] - clones[b].unwr[i];
                        cm += du[i];
                    }
                    cm *= (1.0 / N);
                    for (int i = 0; i < N; ++i) du[i] -= cm;

                    double dab = 0.0, dcr = 0.0, dbb = 0.0, qab = 0.0, qcrab = 0.0;
                    for (int i = 0; i < N; ++i) {
                        double sq = norm2(du[i]) * inv_sig2;
                        u_d[i] = sq;
                        dab += sq;
                        sum_ui += sq; sum_ui2 += sq * sq;
                        double qi = std::exp(-sq * inv_2a2);
                        u_q[i] = qi;
                        qab += qi;
                        sum_qi += qi; sum_qi2 += qi * qi;
                        if (is_bb[i]) {
                            dbb += sq;
                            sum_bbi += sq; sum_bbi2 += sq * sq;
                            cnt_bb++;
                        }
                        Vec3 nb_avg(0, 0, 0);
                        int kn = (int)cr_nb[i].size();
                        if (kn > 0) {
                            for (int j : cr_nb[i]) nb_avg += du[j];
                            nb_avg *= (1.0 / kn);
                        }
                        double sqcr = norm2(du[i] - nb_avg) * inv_sig2;
                        dcr += sqcr;
                        sum_cri += sqcr; sum_cri2 += sqcr * sqcr;
                        double qcri = std::exp(-sqcr * inv_2a2_CR);
                        u_qcr[i] = qcri;
                        qcrab += qcri;
                        sum_qcri += qcri; sum_qcri2 += qcri * qcri;
                    }
                    cnt_i += N;
                    dab /= N; dcr /= N; dbb /= n_bb; qab /= N; qcrab /= N;
                    Dab_list.push_back(dab);
                    Dcr_list.push_back(dcr);
                    Dbb_list.push_back(dbb);
                    q_list.push_back(qab);
                    qcr_list.push_back(qcrab);
                    dmat[a*Nc + b] = dmat[b*Nc + a] = std::sqrt(std::max(0.0, dab));
                    dmat_bb[a*Nc + b] = dmat_bb[b*Nc + a] = std::sqrt(std::max(0.0, dbb));
                    dmat_cr[a*Nc + b] = dmat_cr[b*Nc + a] = std::sqrt(std::max(0.0, dcr));
                    if (dab <= Delta) f_lt++;

                    bool is_disjoint = (a % 2 == 0 && b == a + 1);
                    if (is_disjoint) {
                        disj_Dab.push_back(dab);
                        disj_Dbb.push_back(dbb);
                        disj_q.push_back(qab);
                        disj_qcr.push_back(qcrab);
                    }

                    // Compute spatial structure factor S_AB(k) on disjoint pairs (independent & fast!)
                    // or up to 20 pairs when Nc >= 8
                    if (is_disjoint || (Nc <= 12 && sk_pairs < 25)) {
                        // Compute per-pair local variance for normalization
                        double vd = 0.0, vq = 0.0, vbb = 0.0, vqcr = 0.0;
                        for (int i = 0; i < N; ++i) {
                            double dd = u_d[i] - dab; vd += dd * dd;
                            double dq = u_q[i] - qab; vq += dq * dq;
                            double dqcr = u_qcr[i] - qcrab; vqcr += dqcr * dqcr;
                            if (is_bb[i]) { double db = u_d[i] - dbb; vbb += db * db; }
                        }
                        vd /= N; vq /= N; vbb /= n_bb; vqcr /= N;
                        for (int ks = 0; ks < n_sk; ++ks) {
                            double acc_d = 0.0, acc_q = 0.0, acc_b = 0.0, acc_qcr = 0.0;
                            for (const auto& kv : kshells[ks].vecs) {
                                double kx = 2.0 * PI * kv[0];
                                double ky = 2.0 * PI * kv[1];
                                double kz = 2.0 * PI * kv[2];
                                double cr_d = 0, ci_d = 0, cr_q = 0, ci_q = 0, cr_b = 0, ci_b = 0, cr_qcr = 0, ci_qcr = 0;
                                for (int i = 0; i < N; ++i) {
                                    double ph = kx * ref_pos[i].x + ky * ref_pos[i].y + kz * ref_pos[i].z;
                                    double cs = std::cos(ph), snp = std::sin(ph);
                                    double dd = u_d[i] - dab;
                                    cr_d += dd * cs; ci_d += dd * snp;
                                    double dq = u_q[i] - qab;
                                    cr_q += dq * cs; ci_q += dq * snp;
                                    double dqcr = u_qcr[i] - qcrab;
                                    cr_qcr += dqcr * cs; ci_qcr += dqcr * snp;
                                    if (is_bb[i]) {
                                        double db = u_d[i] - dbb;
                                        cr_b += db * cs; ci_b += db * snp;
                                    }
                                }
                                if (vd > 1e-30) acc_d += (cr_d*cr_d + ci_d*ci_d) / (N * vd);
                                if (vq > 1e-30) acc_q += (cr_q*cr_q + ci_q*ci_q) / (N * vq);
                                if (vbb > 1e-30) acc_b += (cr_b*cr_b + ci_b*ci_b) / (n_bb * vbb);
                                if (vqcr > 1e-30) acc_qcr += (cr_qcr*cr_qcr + ci_qcr*ci_qcr) / (N * vqcr);
                            }
                            double inv_nv = 1.0 / kshells[ks].vecs.size();
                            Sk_D[ks] += acc_d * inv_nv;
                            Sk_q[ks] += acc_q * inv_nv;
                            Sk_bb[ks] += acc_b * inv_nv;
                            Sk_qCR[ks] += acc_qcr * inv_nv;
                        }
                        sk_pairs++;
                    }
                }

                auto mean_var = [](const std::vector<double>& v) -> std::pair<double, double> {
                    if (v.empty()) return {0.0, 0.0};
                    double m = 0.0;
                    for (double x : v) m += x;
                    m /= v.size();
                    double var = 0.0;
                    for (double x : v) var += (x - m) * (x - m);
                    var /= (v.size() > 1 ? (v.size() - 1) : 1);
                    return {m, var};
                };

                auto [mDab, vDab] = mean_var(Dab_list);
                auto [mDcr, vDcr] = mean_var(Dcr_list);
                auto [mDbb, vDbb] = mean_var(Dbb_list);
                auto [mq, vq] = mean_var(q_list);
                auto [mqcr, vqcr] = mean_var(qcr_list);
                auto [mdDab, vdDab] = mean_var(disj_Dab);
                auto [mdDbb, vdDbb] = mean_var(disj_Dbb);
                auto [mdq, vdq] = mean_var(disj_q);
                auto [mdqcr, vdqcr] = mean_var(disj_qcr);
                (void)mdDbb; (void)mdq; (void)mdqcr;

                double mui = sum_ui / cnt_i, vui = std::max(0.0, sum_ui2 / cnt_i - mui * mui);
                double mcri = sum_cri / cnt_i, vcri = std::max(0.0, sum_cri2 / cnt_i - mcri * mcri);
                double mbbi = sum_bbi / cnt_bb, vbbi = std::max(0.0, sum_bbi2 / cnt_bb - mbbi * mbbi);
                double mqi = sum_qi / cnt_i, vqi = std::max(0.0, sum_qi2 / cnt_i - mqi * mqi);
                double mqcri = sum_qcri / cnt_i, vqcri = std::max(0.0, sum_qcri2 / cnt_i - mqcri * mqcri);

                f_pair << scheme << "," << N << "," << phi_eq << "," << param1 << "," << param2 << ","
                       << s << "," << zi << ","
                       << std::fixed << std::setprecision(7) << sn.phi << ","
                       << std::setprecision(2) << sn.Z << "," << Z_end << ","
                       << std::scientific << std::setprecision(4)
                       << gs.h_min << "," << gs.h_mean_3N << ","
                       << std::fixed << std::setprecision(5) << gs.frac_large_01 << "," << cw << ","
                       << std::scientific << std::setprecision(5)
                       << Delta << "," << Delta_CR << "," << Delta_bb << ","
                       << mDab << "," << vDab << "," << mui << "," << vui << ","
                       << mDcr << "," << vDcr << "," << vcri << ","
                       << mDbb << "," << vDbb << "," << vbbi << ","
                       << std::fixed << std::setprecision(4) << (double)n_bb / N << ","
                       << std::scientific << std::setprecision(5)
                       << mq << "," << vq << "," << vqi << ","
                       << std::fixed << std::setprecision(5) << (double)f_lt / npairs << ","
                       << std::scientific << std::setprecision(4) << a_probe << ","
                       << mdDab << "," << vdDab << "," << vdDbb << "," << vdq;
                for (int ks = 0; ks < n_sk; ++ks) f_pair << "," << std::fixed << std::setprecision(4) << Sk_D[ks] / sk_pairs;
                for (int ks = 0; ks < n_sk; ++ks) f_pair << "," << std::fixed << std::setprecision(4) << Sk_q[ks] / sk_pairs;
                for (int ks = 0; ks < n_sk; ++ks) f_pair << "," << std::fixed << std::setprecision(4) << Sk_bb[ks] / sk_pairs;
                f_pair << "," << std::scientific << std::setprecision(5)
                       << mqcr << "," << vqcr << "," << vqcri << "," << vdqcr << ","
                       << std::setprecision(4) << a_probe_CR;
                for (int ks = 0; ks < n_sk; ++ks) f_pair << "," << std::fixed << std::setprecision(4) << Sk_qCR[ks] / sk_pairs;
                f_pair << "\n";

                last_Delta = Delta; last_Dab = mDab; last_Dbb = mDbb; last_q = mq;

                if (do_um && Nc >= 16 && cw == cw_grid.back()) {
                    UMStats um = compute_ultrametricity(dmat, Nc, sseed + 31337ULL * (zi + 1), 100);
                    UMStats um_bb = compute_ultrametricity(dmat_bb, Nc, sseed + 31339ULL * (zi + 1), 20);
                    UMStats um_cr = compute_ultrametricity(dmat_cr, Nc, sseed + 31341ULL * (zi + 1), 20);
                    f_um << scheme << "," << N << "," << phi_eq << "," << s << "," << zi << ","
                         << std::fixed << std::setprecision(7) << sn.phi << "," << std::setprecision(2) << sn.Z << ","
                         << cw << "," << Nc << "," << std::setprecision(6)
                         << um.K_um << "," << um.K_norm << "," << um.K_um_null << ","
                         << um.K_norm_null << "," << um.K_norm_null_sd << ","
                         << um.K_norm_star << "," << um_bb.K_norm << "," << um_bb.K_norm_star << ","
                         << um_cr.K_norm << "," << um_cr.K_norm_star << "\n";
                    f_um.flush();
                }

                // Save current positions for next Delta(tw_prev -> tw_curr) window
                for (int a = 0; a < Nc; ++a) prev_unwr[a] = clones[a].unwr;
                prev_cw = cw;
            }
            f_pair.flush();

            // Decompression reversibility test for high-Z snapshots (Z >= 180)
            if (do_decomp && sn.Z >= 180.0) {
                // Decompress uniformly by delta_phi = 0.025 (brings Z ~ 1000-6000 down to Z_ref ~ 40-80, below Z_G!)
                double dphi_dec = 0.020;
                double phi_ref = sn.phi - dphi_dec;
                double shrink = std::cbrt(phi_ref / sn.phi);
                int cw_dec = 200;

                // (1) Reference clones: decompress directly from initial snapshot (t_w = 0)
                std::vector<Config> ref_cl(Nc, sn.cfg);
                std::vector<EDMD> ref_md(Nc);
                for (int a = 0; a < Nc; ++a) {
                    for (int i = 0; i < N; ++i) ref_cl[a].rad[i] *= shrink;
                    std::mt19937_64 crng(sseed + 88801ULL * (zi + 1) + 1999ULL * (a + 1));
                    ref_cl[a].init_velocities(crng);
                    for (int i = 0; i < N; ++i) ref_cl[a].unwr[i] = ref_cl[a].pos[i];
                    ref_md[a].track_partners = true;
                    ref_md[a].partners.assign(N, {});
                    ref_md[a].init(ref_cl[a], 0.0);
                    ref_md[a].run_collisions((long long)(cw_dec / 2) * N, 0.0, false);
                }
                std::vector<std::vector<Vec3>> ref_mid(Nc, std::vector<Vec3>(N));
                for (int a = 0; a < Nc; ++a) ref_mid[a] = ref_cl[a].unwr;
                double Z_ref_sum = 0.0;
                for (int a = 0; a < Nc; ++a) {
                    ref_md[a].virial_sum = 0.0; ref_md[a].t_total = 0.0;
                    ref_md[a].init(ref_cl[a], 0.0);
                    ref_md[a].run_collisions((long long)(cw_dec / 2) * N, 0.0, false);
                    if (ref_md[a].t_total > 0) Z_ref_sum += 1.0 + ref_md[a].virial_sum / (3.0 * N * ref_md[a].t_total);
                }
                double Z_ref = Z_ref_sum / Nc;

                // (2) Decompressed aged clones: shrink radii of the clones that evolved at high Z!
                std::vector<Config> dec_cl = clones;
                std::vector<EDMD> dec_md(Nc);
                for (int a = 0; a < Nc; ++a) {
                    for (int i = 0; i < N; ++i) dec_cl[a].rad[i] *= shrink;
                    dec_cl[a].rescale_velocities_T1();
                    dec_md[a].track_partners = true;
                    dec_md[a].partners.assign(N, {});
                    dec_md[a].init(dec_cl[a], 0.0);
                    dec_md[a].run_collisions((long long)(cw_dec / 2) * N, 0.0, false);
                }
                std::vector<std::vector<Vec3>> dec_mid(Nc, std::vector<Vec3>(N));
                for (int a = 0; a < Nc; ++a) dec_mid[a] = dec_cl[a].unwr;
                for (int a = 0; a < Nc; ++a) {
                    dec_md[a].init(dec_cl[a], 0.0);
                    dec_md[a].run_collisions((long long)(cw_dec / 2) * N, 0.0, false);
                }

                // Backbone mask from high-Z evolution
                std::vector<int> is_bb(N, 0); int n_bb = 0;
                for (int i = 0; i < N; ++i) {
                    int ok = 0;
                    for (int a = 0; a < Nc; ++a) if ((int)mds[a].partners[i].size() >= 4) ok++;
                    if (ok * 2 >= Nc) { is_bb[i] = 1; n_bb++; }
                }
                if (n_bb < 10) { std::fill(is_bb.begin(), is_bb.end(), 1); n_bb = N; }

                double sig_ref = ref_cl[0].sigma_bar();
                double inv_sr2 = 1.0 / (sig_ref * sig_ref);

                auto eval_set = [&](const std::vector<Config>& cl_set,
                                    const std::vector<std::vector<Vec3>>& mid_set) {
                    double D = 0.0;
                    for (int a = 0; a < Nc; ++a) {
                        Vec3 cm(0,0,0);
                        std::vector<Vec3> du(N);
                        for (int i = 0; i < N; ++i) { du[i] = cl_set[a].unwr[i] - mid_set[a][i]; cm += du[i]; }
                        cm *= (1.0 / N);
                        double da = 0.0;
                        for (int i = 0; i < N; ++i) da += norm2(du[i] - cm) * inv_sr2;
                        D += da / N;
                    }
                    D /= Nc;
                    double Dab = 0.0, Dbb = 0.0, q = 0.0;
                    double inv_2a2 = 1.0 / (2.0 * std::max(D, 1e-12));
                    int np = 0, flt = 0;
                    for (int a = 0; a < Nc; ++a)
                    for (int b = a + 1; b < Nc; ++b) {
                        Vec3 cm(0,0,0);
                        std::vector<Vec3> du(N);
                        for (int i = 0; i < N; ++i) { du[i] = cl_set[a].unwr[i] - cl_set[b].unwr[i]; cm += du[i]; }
                        cm *= (1.0 / N);
                        double da = 0.0, db = 0.0, qa = 0.0;
                        for (int i = 0; i < N; ++i) {
                            double sq = norm2(du[i] - cm) * inv_sr2;
                            da += sq;
                            if (is_bb[i]) db += sq;
                            qa += std::exp(-sq * inv_2a2);
                        }
                        da /= N; db /= n_bb; qa /= N;
                        Dab += da; Dbb += db; q += qa;
                        if (da <= D) flt++;
                        np++;
                    }
                    return std::array<double, 5>{D, Dab/np, Dbb/np, q/np, (double)flt/np};
                };

                auto r_st = eval_set(ref_cl, ref_mid);
                auto d_st = eval_set(dec_cl, dec_mid);

                f_decomp << scheme << "," << N << "," << phi_eq << "," << s << "," << zi << ","
                         << std::fixed << std::setprecision(7) << sn.phi << "," << std::setprecision(2) << sn.Z << ","
                         << std::setprecision(7) << phi_ref << "," << std::setprecision(2) << Z_ref << ","
                         << std::scientific << std::setprecision(5)
                         << last_Delta << "," << last_Dab << ","
                         << r_st[0] << "," << r_st[1] << ","
                         << d_st[0] << "," << d_st[1] << ","
                         << last_Dbb << "," << r_st[2] << "," << d_st[2] << ","
                         << last_q << "," << r_st[3] << "," << d_st[3] << ","
                         << std::fixed << std::setprecision(5) << r_st[4] << "," << d_st[4] << "\n";
                f_decomp.flush();
            }
        }
    }
}

// Mode 4: inflight_branch — Experiment B:
// In-flight perturbed compression histories across all 3 schemes (LS / CM / MC)!
// Crunch dilute fluid to a ladder of branching states (phi_split, Z_split),
// fork Nc copies with tiny perturbation epsilon, continue rapid crunch to jamming,
// measure final contact-network Jaccard distance D_c, scaled |Delta phi_J|,
// final jammed clone distance Delta_ab^jam, backbone Delta_ab^bb, chi_AB^jam, and S_AB^jam(k)!
void cmd_inflight_branch(const std::string& scheme, int N, double phi_eq, int Ns, int Nc,
                         double param1, double param2, double eps_pert,
                         uint64_t seed, const std::string& out_csv) {
    std::vector<double> Z_splits = {40, 100, 250, 600, 1500, 4000};
    auto kshells = build_kshells(12);
    int n_sk = std::min(5, (int)kshells.size());

    std::ofstream fout(out_csv);
    fout << "scheme,N,phi_eq,p1,p2,eps,sample,z_idx,phi_split,Z_split,h_min_split,phi_J_mean,phi_J_sd,"
         << "D_contact,Dab_jam_mean,Dab_jam_var_in,Dab_jam_i_var,"
         << "Dbb_jam_mean,Dbb_jam_var_in,Dbb_jam_i_var,z_eff_mean";
    for (int ks = 0; ks < n_sk; ++ks) fout << ",Sk_jam_" << kshells[ks].n2;
    fout << "\n";

    std::vector<double> no_z;

    for (int s = 0; s < Ns; ++s) {
        uint64_t sseed = seed + 2000003ULL * s;
        Config init = make_equilibrated_fluid(N, phi_eq, sseed, (phi_eq > 0.45 ? 1200 : 300));
        std::vector<Snapshot> snaps;

        if (scheme == "LS") {
            auto r = run_ls_crunch(init, param1, sseed + 17, Z_splits, 1.5e4);
            snaps = std::move(r.snaps);
        } else if (scheme == "CM") {
            auto r = run_cm_crunch(init, param1, param2, Z_splits, sseed + 17, true, 1e-10);
            snaps = std::move(r.snaps);
        } else if (scheme == "MC") {
            auto r = run_mc_crunch(init, param1, (int)param2, sseed + 17, Z_splits, 1.5e4);
            snaps = std::move(r.snaps);
        }

        for (size_t zi = 0; zi < snaps.size(); ++zi) {
            const Snapshot& sn = snaps[zi];
            std::vector<Config> jcfgs(Nc);
            std::vector<ContactNet> cnets(Nc);
            std::vector<double> phiJs(Nc);

            for (int a = 0; a < Nc; ++a) {
                uint64_t cseed = sseed + 50021ULL * (zi + 1) + 4099ULL * (a + 1);
                std::mt19937_64 crng(cseed);
                Config branch = sn.cfg;
                for (int i = 0; i < N; ++i) branch.unwr[i] = branch.pos[i];

                if (scheme == "LS") {
                    // Perturb velocities by mixing fraction eps_pert (eps=1: fresh MB; eps=1e-3: tiny nudge)
                    Config tmp = branch;
                    tmp.init_velocities(crng);
                    for (int i = 0; i < N; ++i) {
                        branch.vel[i] = branch.vel[i] * (1.0 - eps_pert) + tmp.vel[i] * eps_pert;
                    }
                    branch.rescale_velocities_T1();
                    auto rr = run_ls_crunch(branch, param1, cseed + 3, no_z, 1.5e4);
                    jcfgs[a] = std::move(rr.jammed);
                    phiJs[a] = rr.phi_J;
                } else if (scheme == "CM") {
                    // Apply 1 MC sweep with amplitude eps_pert * h_min * sigma_bar (strict no-overlap, CM Fig 3c!)
                    double step = eps_pert * std::max(sn.h_min, 1e-9) * branch.sigma_bar();
                    run_nvt_mc(branch, 1, step, crng);
                    auto rr = run_cm_crunch(branch, param1, param2, no_z, cseed + 3, false, 1e-10);
                    jcfgs[a] = std::move(rr.jammed);
                    phiJs[a] = rr.phi_J;
                } else if (scheme == "MC") {
                    // Independent stochastic MC trajectory from identical snapshot (eps=0 pure stochastic fork!)
                    if (eps_pert > 0.0) {
                        double step = eps_pert * std::max(sn.h_min, 1e-9) * branch.sigma_bar();
                        run_nvt_mc(branch, 1, step, crng);
                    }
                    auto rr = run_mc_crunch(branch, param1, (int)param2, cseed + 3, no_z, 1.5e4);
                    jcfgs[a] = std::move(rr.jammed);
                    phiJs[a] = rr.phi_J;
                }
                double h_c = (scheme == "CM") ? 1e-4 : 1.5e-3;
                cnets[a] = extract_contacts(jcfgs[a], h_c);
            }

            // Compute statistics across clone pairs at jamming
            double mphi = 0.0, z_eff_m = 0.0;
            for (int a = 0; a < Nc; ++a) { mphi += phiJs[a]; z_eff_m += cnets[a].z_eff; }
            mphi /= Nc; z_eff_m /= Nc;
            double vphi = 0.0;
            for (int a = 0; a < Nc; ++a) vphi += (phiJs[a] - mphi) * (phiJs[a] - mphi);
            double sd_phi = std::sqrt(vphi / std::max(1, Nc - 1));

            double sig_j = jcfgs[0].sigma_bar();
            double inv_sj2 = 1.0 / (sig_j * sig_j);

            // Common non-rattler mask across clones
            std::vector<int> is_bb(N, 0); int n_bb = 0;
            for (int i = 0; i < N; ++i) {
                int nr = 0;
                for (int a = 0; a < Nc; ++a) if (!cnets[a].is_rattler[i]) nr++;
                if (nr * 2 >= Nc) { is_bb[i] = 1; n_bb++; }
            }
            if (n_bb < 10) { std::fill(is_bb.begin(), is_bb.end(), 1); n_bb = N; }

            double dc_sum = 0.0;
            std::vector<double> dab_list, dbb_list;
            double sui = 0.0, sui2 = 0.0, sbbi = 0.0, sbbi2 = 0.0;
            long long ci = 0, cbb = 0;
            std::vector<double> Sk(n_sk, 0.0);
            int sk_cnt = 0;

            for (int a = 0; a < Nc; ++a)
            for (int b = a + 1; b < Nc; ++b) {
                dc_sum += contact_jaccard_dist(cnets[a], cnets[b]);
                std::vector<Vec3> du(N);
                Vec3 cm(0, 0, 0);
                for (int i = 0; i < N; ++i) {
                    du[i] = jcfgs[a].unwr[i] - jcfgs[b].unwr[i];
                    cm += du[i];
                }
                cm *= (1.0 / N);
                std::vector<double> u_d(N);
                double da = 0.0, db = 0.0;
                for (int i = 0; i < N; ++i) {
                    double sq = norm2(du[i] - cm) * inv_sj2;
                    u_d[i] = sq;
                    da += sq;
                    sui += sq; sui2 += sq * sq;
                    if (is_bb[i]) { db += sq; sbbi += sq; sbbi2 += sq * sq; cbb++; }
                }
                ci += N;
                da /= N; db /= n_bb;
                dab_list.push_back(da);
                dbb_list.push_back(db);

                if (sk_cnt < 15) {
                    double vbb = 0.0;
                    for (int i = 0; i < N; ++i) if (is_bb[i]) { double d = u_d[i] - db; vbb += d * d; }
                    vbb /= n_bb;
                    for (int ks = 0; ks < n_sk; ++ks) {
                        double acc = 0.0;
                        for (const auto& kv : kshells[ks].vecs) {
                            double kx = 2.0 * PI * kv[0], ky = 2.0 * PI * kv[1], kz = 2.0 * PI * kv[2];
                            double cr = 0.0, cim = 0.0;
                            for (int i = 0; i < N; ++i) if (is_bb[i]) {
                                double ph = kx*sn.cfg.pos[i].x + ky*sn.cfg.pos[i].y + kz*sn.cfg.pos[i].z;
                                double d = u_d[i] - db;
                                cr += d * std::cos(ph);
                                cim += d * std::sin(ph);
                            }
                            if (vbb > 1e-30) acc += (cr*cr + cim*cim) / (n_bb * vbb);
                        }
                        Sk[ks] += acc / kshells[ks].vecs.size();
                    }
                    sk_cnt++;
                }
            }

            int np = (int)dab_list.size();
            auto mv = [](const std::vector<double>& v) -> std::pair<double, double> {
                double m = 0; for (double x : v) m += x; m /= v.size();
                double vr = 0; for (double x : v) vr += (x - m)*(x - m);
                vr /= std::max(1, (int)v.size() - 1);
                return {m, vr};
            };
            auto [mda, vda] = mv(dab_list);
            auto [mdb, vdb] = mv(dbb_list);
            double mui = sui / ci, vui = std::max(0.0, sui2 / ci - mui * mui);
            double mbbi = sbbi / cbb, vbbi = std::max(0.0, sbbi2 / cbb - mbbi * mbbi);

            fout << scheme << "," << N << "," << phi_eq << "," << param1 << "," << param2 << ","
                 << eps_pert << "," << s << "," << zi << ","
                 << std::fixed << std::setprecision(7) << sn.phi << ","
                 << std::setprecision(2) << sn.Z << ","
                 << std::scientific << std::setprecision(4) << sn.h_min << ","
                 << std::fixed << std::setprecision(7) << mphi << ","
                 << std::scientific << std::setprecision(4) << sd_phi << ","
                 << std::fixed << std::setprecision(5) << dc_sum / np << ","
                 << std::scientific << std::setprecision(5)
                 << mda << "," << vda << "," << vui << ","
                 << mdb << "," << vdb << "," << vbbi << ","
                 << std::fixed << std::setprecision(3) << z_eff_m;
            for (int ks = 0; ks < n_sk; ++ks) fout << "," << std::fixed << std::setprecision(4) << Sk[ks] / sk_cnt;
            fout << "\n";
            fout.flush();
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage:\n"
                  << "  hs_gardner bench_eos N seed\n"
                  << "  hs_gardner bench_cm N Ns alpha tau seed phi_list\n"
                  << "  hs_gardner probe_thermal scheme N phi_eq Ns Nc p1 p2 cw_max do_decomp do_um seed out_prefix\n"
                  << "  hs_gardner inflight scheme N phi_eq Ns Nc p1 p2 eps_pert seed out_csv\n";
        return 1;
    }
    std::string mode = argv[1];
    if (mode == "bench_eos") {
        cmd_bench_eos(std::stoi(argv[2]), std::stoull(argv[3]));
    } else if (mode == "bench_cm") {
        cmd_bench_cm(std::stoi(argv[2]), std::stoi(argv[3]), std::stod(argv[4]),
                     std::stod(argv[5]), std::stoull(argv[6]), argv[7]);
    } else if (mode == "probe_thermal") {
        cmd_probe_thermal(argv[2], std::stoi(argv[3]), std::stod(argv[4]),
                          std::stoi(argv[5]), std::stoi(argv[6]),
                          std::stod(argv[7]), std::stod(argv[8]),
                          std::stoi(argv[9]), std::stoi(argv[10]), std::stoi(argv[11]),
                          std::stoull(argv[12]), argv[13]);
    } else if (mode == "inflight") {
        cmd_inflight_branch(argv[2], std::stoi(argv[3]), std::stod(argv[4]),
                            std::stoi(argv[5]), std::stoi(argv[6]),
                            std::stod(argv[7]), std::stod(argv[8]),
                            std::stod(argv[9]), std::stoull(argv[10]), argv[11]);
    } else {
        std::cerr << "Unknown mode: " << mode << "\n";
        return 1;
    }
    return 0;
}
