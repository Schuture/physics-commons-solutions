// Self-contained 3D SU(2)-Higgs Lattice Monte Carlo with Exact Detailed-Balance
// Expanded-Ensemble Multicanonical Sampling (raw, gauge-covariant smeared, and low-k modes).
//
// Lattice action (Kajantie, Laine, Rummukainen, Shaposhnikov, hep-lat/9510020):
//   S = beta_G * sum_{x, i<j} (1 - 1/2 Tr P_{ij}(x))
//     - beta_H * sum_{x, i}   1/2 Tr[Phi^dag(x) U_i(x) Phi(x+i)]
//     + sum_x R(x)^2 + beta_R * sum_x (R(x)^2 - 1)^2,
// where R(x)^2 = 1/2 Tr[Phi^dag(x) Phi(x)] = |alpha(x)|^2.
//
// Quaternions q = (q0, q1, q2, q3) <-> q0*I - i*(q1*s1 + q2*s2 + q3*s3),
// giving exact Hamilton multiplication and 1/2 Tr(A^dag B) = dot(A, B).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr double PI = 3.14159265358979323846;

struct Q {
    double a0, a1, a2, a3;
};

inline Q qadd(const Q& x, const Q& y) { return {x.a0 + y.a0, x.a1 + y.a1, x.a2 + y.a2, x.a3 + y.a3}; }
inline Q qsub(const Q& x, const Q& y) { return {x.a0 - y.a0, x.a1 - y.a1, x.a2 - y.a2, x.a3 - y.a3}; }
inline Q qscale(const Q& x, double s) { return {x.a0 * s, x.a1 * s, x.a2 * s, x.a3 * s}; }
inline Q qconj(const Q& x) { return {x.a0, -x.a1, -x.a2, -x.a3}; }
inline double qdot(const Q& x, const Q& y) { return x.a0 * y.a0 + x.a1 * y.a1 + x.a2 * y.a2 + x.a3 * y.a3; }
inline double qnorm2(const Q& x) { return qdot(x, x); }

inline Q qmul(const Q& x, const Q& y) {
    return {
        x.a0 * y.a0 - x.a1 * y.a1 - x.a2 * y.a2 - x.a3 * y.a3,
        x.a0 * y.a1 + x.a1 * y.a0 + x.a2 * y.a3 - x.a3 * y.a2,
        x.a0 * y.a2 - x.a1 * y.a3 + x.a2 * y.a0 + x.a3 * y.a1,
        x.a0 * y.a3 + x.a1 * y.a2 - x.a2 * y.a1 + x.a3 * y.a0
    };
}

// Fast xoshiro256** PRNG
struct RNG {
    uint64_t s[4];
    static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    static inline uint64_t splitmix64(uint64_t& x) {
        uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    explicit RNG(uint64_t seed = 123456789ULL) {
        for (int i = 0; i < 4; ++i) s[i] = splitmix64(seed);
    }
    inline uint64_t next_u64() {
        const uint64_t result = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return result;
    }
    inline double uniform() { // in (0, 1)
        return ((next_u64() >> 11) + 0.5) * (1.0 / 9007199254740992.0);
    }
    inline uint64_t randint(uint64_t n) { return next_u64() % n; }
    bool has_spare = false;
    double spare = 0.0;
    inline double normal() {
        if (has_spare) { has_spare = false; return spare; }
        double u1 = uniform(), u2 = uniform();
        double r = std::sqrt(-2.0 * std::log(u1));
        double th = 2.0 * PI * u2;
        spare = r * std::sin(th);
        has_spare = true;
        return r * std::cos(th);
    }
    inline Q random_su2() {
        Q g{normal(), normal(), normal(), normal()};
        double n = std::sqrt(qnorm2(g));
        return qscale(g, 1.0 / n);
    }
};

// Kennedy-Pendleton SU(2) heatbath: samples U in SU(2) proportional to exp(alpha * u0)
inline Q kp_su2(double alpha, RNG& rng) {
    if (alpha < 1e-6) return rng.random_su2();
    double u0 = 1.0;
    while (true) {
        double r1 = rng.uniform(), r2 = rng.uniform(), r3 = rng.uniform();
        double c = std::cos(2.0 * PI * r2);
        double lam2 = -(std::log(r1) + c * c * std::log(r3)) / (2.0 * alpha);
        double r4 = rng.uniform();
        if (r4 * r4 <= 1.0 - lam2) {
            u0 = 1.0 - 2.0 * lam2;
            break;
        }
    }
    double r = std::sqrt(std::max(0.0, 1.0 - u0 * u0));
    double z = 2.0 * rng.uniform() - 1.0;
    double phi = 2.0 * PI * rng.uniform();
    double s = r * std::sqrt(std::max(0.0, 1.0 - z * z));
    return {u0, s * std::cos(phi), s * std::sin(phi), r * z};
}

// Piecewise-linear weight function W(O) on grid [o_min, o_max] (clamped linear ext)
struct WeightTable {
    double o_min = 0.0, o_max = 1.0;
    int n_bins = 1;
    std::vector<double> vals; // size n_bins + 1 (at grid nodes o_min + k*do)
    double do_inv = 1.0;
    bool zero = true;

    void init_zero(double omin, double omax, int nb = 100) {
        o_min = omin; o_max = omax; n_bins = nb;
        vals.assign(n_bins + 1, 0.0);
        do_inv = n_bins / (o_max - o_min);
        zero = true;
    }
    void set_nodes(double omin, double omax, const std::vector<double>& v) {
        o_min = omin; o_max = omax; n_bins = (int)v.size() - 1;
        vals = v;
        do_inv = n_bins / (o_max - o_min);
        zero = true;
        for (double x : vals) if (std::abs(x) > 0.0) { zero = false; break; }
    }
    inline double eval(double o) const {
        if (zero) return 0.0;
        double u = (o - o_min) * do_inv;
        if (u <= 0.0) {
            double slope = vals[1] - vals[0];
            return vals[0] + slope * u;
        }
        if (u >= n_bins) {
            double slope = vals[n_bins] - vals[n_bins - 1];
            return vals[n_bins] + slope * (u - n_bins);
        }
        int k = (int)u;
        double f = u - k;
        return vals[k] * (1.0 - f) + vals[k + 1] * f;
    }
    // Load histogram-edge or node file: "o_min o_max" then values, or simple two-column (o, W)
    static WeightTable from_file(const std::string& path) {
        std::ifstream ifs(path);
        if (!ifs) throw std::runtime_error("Cannot open weight file: " + path);
        std::vector<double> os, ws;
        std::string line;
        while (std::getline(ifs, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line);
            double o, w;
            if (iss >> o >> w) { os.push_back(o); ws.push_back(w); }
        }
        if (os.size() < 2) throw std::runtime_error("Weight file too short: " + path);
        WeightTable wt;
        wt.set_nodes(os.front(), os.back(), ws);
        return wt;
    }
    void save(const std::string& path) const {
        std::ofstream ofs(path);
        ofs << std::setprecision(12);
        for (int k = 0; k <= n_bins; ++k) {
            double o = o_min + k / do_inv;
            ofs << o << " " << vals[k] << "\n";
        }
    }
};

enum class ObsMode {
    RAW,        // rho(x) = |Phi(x)|^2
    SMEARED1,   // rho(x) = |Phi_s(x)|^2, 1 step of 2205.07238 Eq. (smoothing)
    LOWK        // global Q_k = sqrt(sum_{dir=0..2} |mean_x rho(x) exp(i 2pi x_dir / L)|^2)
};

struct SubEnsemble {
    bool full_volume = false;
    double r_in = 0.0, r_out = 0.0; // smooth cosine window; if r_in == r_out, hard sphere
    double o_lo = -1e30, o_hi = 1e30;
    double rbar_lo = -1e30, rbar_hi = 1e30;
    double v_w = 1.0;              // sum of weights w(d)
    double w_offset = 0.0;         // additive shift to W_i
    WeightTable W;
    std::vector<double> win;       // size V, indexed by relative offset (dx, dy, dz) in [0, L)
    // Optional: histogram accumulator for WL / iterative MUCA tuning
    int hist_n = 100;
    double hist_lo = 0.0, hist_hi = 10.0;
    std::vector<uint64_t> hist;
    void reset_hist() { hist.assign(hist_n, 0); }
    void build_window(int L) {
        int V = L * L * L;
        win.assign(V, 0.0);
        if (full_volume) {
            std::fill(win.begin(), win.end(), 1.0);
            v_w = (double)V;
            return;
        }
        double sum = 0.0;
        for (int z = 0; z < L; ++z) {
            int dz = z <= L / 2 ? z : z - L;
            for (int y = 0; y < L; ++y) {
                int dy = y <= L / 2 ? y : y - L;
                for (int x = 0; x < L; ++x) {
                    int dx = x <= L / 2 ? x : x - L;
                    double d = std::sqrt((double)(dx * dx + dy * dy + dz * dz));
                    double w = 0.0;
                    if (d <= r_in) w = 1.0;
                    else if (r_out > r_in && d < r_out) w = 0.5 * (1.0 + std::cos(PI * (d - r_in) / (r_out - r_in)));
                    win[(z * L + y) * L + x] = w;
                    sum += w;
                }
            }
        }
        v_w = sum;
    }
    inline double weight(double o) const { return W.eval(o) + w_offset; }
    inline bool in_bounds(double o, double rbar) const {
        return o >= o_lo && o <= o_hi && rbar >= rbar_lo && rbar <= rbar_hi;
    }
};

struct Lattice {
    int L, V;
    double beta_G, beta_H, beta_R;
    ObsMode mode = ObsMode::RAW;
    std::vector<Q> U;      // size 3*V, layout idx*3 + dir
    std::vector<Q> Phi;    // size V
    std::vector<Q> PhiS;   // size V (used if mode == SMEARED1)
    std::vector<double> rho; // size V: |Phi|^2 or |PhiS|^2
    double sum_rho = 0.0;
    double sum_R2 = 0.0;
    // Low-k accumulators: cos/sin tables and partial sums (Re, Im) per dir
    std::vector<double> cos_t, sin_t;
    double fk_re[3] = {0, 0, 0}, fk_im[3] = {0, 0, 0};

    // Neighbor tables
    std::vector<int> nbr_p, nbr_m; // size 3*V, layout idx*3 + dir
    std::vector<int> cx, cy, cz;
    std::vector<int> sites_even, sites_odd;

    // Expanded ensemble state
    std::vector<SubEnsemble> ens;
    int cur_ens = 0;
    int x0 = 0, y0 = 0, z0 = 0;
    double cur_o = 0.0; // current O_{cur_ens}(x0)
    // Acceptance counters
    uint64_t h_prop = 0, h_acc = 0, h_or_prop = 0, h_or_acc = 0;
    uint64_t g_prop = 0, g_acc = 0, g_or_prop = 0, g_or_acc = 0;
    uint64_t sw_prop = 0, sw_acc = 0, sh_prop = 0, sh_acc = 0;

    Lattice(int L_, double bG, double bH, double bR, ObsMode m = ObsMode::RAW)
        : L(L_), V(L_ * L_ * L_), beta_G(bG), beta_H(bH), beta_R(bR), mode(m) {
        U.assign(3 * V, {1, 0, 0, 0});
        Phi.assign(V, {1, 0, 0, 0});
        PhiS.assign(V, {0, 0, 0, 0});
        rho.assign(V, 0.0);
        nbr_p.resize(3 * V);
        nbr_m.resize(3 * V);
        cx.resize(V); cy.resize(V); cz.resize(V);
        cos_t.resize(L); sin_t.resize(L);
        for (int k = 0; k < L; ++k) {
            cos_t[k] = std::cos(2.0 * PI * k / L);
            sin_t[k] = std::sin(2.0 * PI * k / L);
        }
        for (int z = 0; z < L; ++z)
            for (int y = 0; y < L; ++y)
                for (int x = 0; x < L; ++x) {
                    int i = idx(x, y, z);
                    cx[i] = x; cy[i] = y; cz[i] = z;
                    nbr_p[i * 3 + 0] = idx((x + 1) % L, y, z);
                    nbr_m[i * 3 + 0] = idx((x + L - 1) % L, y, z);
                    nbr_p[i * 3 + 1] = idx(x, (y + 1) % L, z);
                    nbr_m[i * 3 + 1] = idx(x, (y + L - 1) % L, z);
                    nbr_p[i * 3 + 2] = idx(x, y, (z + 1) % L);
                    nbr_m[i * 3 + 2] = idx(x, y, (z + L - 1) % L);
                    if (((x + y + z) & 1) == 0) sites_even.push_back(i);
                    else sites_odd.push_back(i);
                }
        recompute_observables();
    }

    inline int idx(int x, int y, int z) const { return (z * L + y) * L + x; }
    inline int rel_idx(int s, int ox, int oy, int oz) const {
        int dx = cx[s] - ox; if (dx < 0) dx += L;
        int dy = cy[s] - oy; if (dy < 0) dy += L;
        int dz = cz[s] - oz; if (dz < 0) dz += L;
        return (dz * L + dy) * L + dx;
    }

    void init_hot(RNG& rng, double phi_amp = 1.0) {
        for (int i = 0; i < 3 * V; ++i) U[i] = rng.random_su2();
        for (int s = 0; s < V; ++s) {
            Phi[s] = {phi_amp * rng.normal(), phi_amp * rng.normal(),
                      phi_amp * rng.normal(), phi_amp * rng.normal()};
        }
        recompute_observables();
    }

    void init_cold(double r = 1.0) {
        for (int i = 0; i < 3 * V; ++i) U[i] = {1, 0, 0, 0};
        for (int s = 0; s < V; ++s) Phi[s] = {r, 0, 0, 0};
        recompute_observables();
    }

    void apply_random_gauge(RNG& rng) {
        std::vector<Q> g(V);
        for (int s = 0; s < V; ++s) g[s] = rng.random_su2();
        for (int s = 0; s < V; ++s) {
            Phi[s] = qmul(g[s], Phi[s]);
            for (int d = 0; d < 3; ++d) {
                int sp = nbr_p[s * 3 + d];
                U[s * 3 + d] = qmul(qmul(g[s], U[s * 3 + d]), qconj(g[sp]));
            }
        }
        recompute_observables();
    }

    inline Q compute_phi_s(int s) const {
        Q acc = qscale(Phi[s], 0.25);
        for (int d = 0; d < 3; ++d) {
            int sp = nbr_p[s * 3 + d];
            int sm = nbr_m[s * 3 + d];
            acc = qadd(acc, qscale(qmul(U[s * 3 + d], Phi[sp]), 0.125));
            acc = qadd(acc, qscale(qmul(qconj(U[sm * 3 + d]), Phi[sm]), 0.125));
        }
        return acc;
    }

    inline double cur_lowk() const {
        double s2 = 0.0;
        for (int d = 0; d < 3; ++d) s2 += fk_re[d] * fk_re[d] + fk_im[d] * fk_im[d];
        return std::sqrt(s2) / V;
    }

    double compute_ens_obs(int ei, int ox, int oy, int oz) const {
        if (mode == ObsMode::LOWK) return cur_lowk();
        const auto& E = ens[ei];
        if (E.full_volume) return sum_rho / V;
        double acc = 0.0;
        for (int dz = 0; dz < L; ++dz) {
            int z = oz + dz; if (z >= L) z -= L;
            for (int dy = 0; dy < L; ++dy) {
                int y = oy + dy; if (y >= L) y -= L;
                int base_w = (dz * L + dy) * L;
                int base_s = (z * L + y) * L;
                for (int dx = 0; dx < L; ++dx) {
                    double w = E.win[base_w + dx];
                    if (w == 0.0) continue;
                    int x = ox + dx; if (x >= L) x -= L;
                    acc += w * rho[base_s + x];
                }
            }
        }
        return acc / E.v_w;
    }

    void recompute_observables() {
        sum_R2 = 0.0;
        sum_rho = 0.0;
        for (int d = 0; d < 3; ++d) { fk_re[d] = 0.0; fk_im[d] = 0.0; }
        for (int s = 0; s < V; ++s) {
            double r2 = qnorm2(Phi[s]);
            sum_R2 += r2;
            if (mode == ObsMode::SMEARED1) {
                PhiS[s] = compute_phi_s(s);
                rho[s] = qnorm2(PhiS[s]);
            } else {
                rho[s] = r2;
            }
            sum_rho += rho[s];
            if (mode == ObsMode::LOWK) {
                int cs[3] = {cx[s], cy[s], cz[s]};
                for (int d = 0; d < 3; ++d) {
                    fk_re[d] += rho[s] * cos_t[cs[d]];
                    fk_im[d] += rho[s] * sin_t[cs[d]];
                }
            }
        }
        if (!ens.empty()) cur_o = compute_ens_obs(cur_ens, x0, y0, z0);
    }

    double avg_plaquette() const {
        double psum = 0.0;
        for (int s = 0; s < V; ++s) {
            for (int d1 = 0; d1 < 3; ++d1) {
                int s1 = nbr_p[s * 3 + d1];
                const Q& u1 = U[s * 3 + d1];
                for (int d2 = d1 + 1; d2 < 3; ++d2) {
                    int s2 = nbr_p[s * 3 + d2];
                    Q p = qmul(qmul(u1, U[s1 * 3 + d2]), qconj(qmul(U[s * 3 + d2], U[s2 * 3 + d1])));
                    psum += p.a0;
                }
            }
        }
        return psum / (3.0 * V);
    }

    double avg_hopping() const {
        double hsum = 0.0;
        for (int s = 0; s < V; ++s) {
            for (int d = 0; d < 3; ++d) {
                hsum += qdot(Phi[s], qmul(U[s * 3 + d], Phi[nbr_p[s * 3 + d]]));
            }
        }
        return hsum / (3.0 * V);
    }

    double total_action() const {
        double sg = beta_G * 3.0 * V * (1.0 - avg_plaquette());
        double sh = -beta_H * 3.0 * V * avg_hopping();
        double sp = 0.0;
        for (int s = 0; s < V; ++s) {
            double r2 = qnorm2(Phi[s]);
            sp += r2 + beta_R * (r2 - 1.0) * (r2 - 1.0);
        }
        return sg + sh + sp;
    }

    inline Q gauge_staple(int s, int d) const {
        Q st{0, 0, 0, 0};
        int sp = nbr_p[s * 3 + d];
        for (int d2 = 0; d2 < 3; ++d2) {
            if (d2 == d) continue;
            // Forward staple: U_d2(s) * U_d(s+d2) * U_d2^dag(s+d)
            int s_d2 = nbr_p[s * 3 + d2];
            Q f = qmul(qmul(U[s * 3 + d2], U[s_d2 * 3 + d]), qconj(U[sp * 3 + d2]));
            st = qadd(st, f);
            // Backward staple: U_d2^dag(s-d2) * U_d(s-d2) * U_d2(s+d-d2)
            int sm_d2 = nbr_m[s * 3 + d2];
            int sp_m_d2 = nbr_m[sp * 3 + d2];
            Q b = qmul(qmul(qconj(U[sm_d2 * 3 + d2]), U[sm_d2 * 3 + d]), U[sp_m_d2 * 3 + d2]);
            st = qadd(st, b);
        }
        // Coupling to Higgs: -beta_H * dot(Phi(s), U * Phi(s+d)) = -beta_H * dot(U, Phi(s)*Phi^dag(s+d))
        // Action = -dot(U, beta_G * staple + beta_H * Phi(s) * Phi^dag(s+d))
        Q h = qmul(Phi[s], qconj(Phi[sp]));
        return qadd(qscale(st, beta_G), qscale(h, beta_H));
    }

    inline Q higgs_force(int s) const {
        Q f{0, 0, 0, 0};
        for (int d = 0; d < 3; ++d) {
            int sp = nbr_p[s * 3 + d];
            int sm = nbr_m[s * 3 + d];
            f = qadd(f, qmul(U[s * 3 + d], Phi[sp]));
            f = qadd(f, qmul(qconj(U[sm * 3 + d]), Phi[sm]));
        }
        return qscale(f, beta_H);
    }

    // Optimal R0^2 for Gaussian envelope of Higgs local action (depends ONLY on F!)
    inline double opt_r0_sq(double f2) const {
        double a = 1.0 - 2.0 * beta_R;
        if (beta_R <= 0.0) return 0.0;
        double r2 = f2 / (4.0 * a * a) + 2.0 / a;
        for (int it = 0; it < 4; ++it) {
            double g = a + 2.0 * beta_R * r2;
            r2 = f2 / (4.0 * g * g) + 2.0 / g;
        }
        return r2;
    }

    // Helper: compute delta O and apply Higgs change at site s
    inline double try_higgs_change(int s, const Q& phi_new, double extra_log_ratio, RNG& rng) {
        const auto& E = ens[cur_ens];
        double old_r2 = qnorm2(Phi[s]);
        double new_r2 = qnorm2(phi_new);
        double d_rbar = (new_r2 - old_r2) / V;
        double new_rbar = sum_R2 / V + d_rbar;
        if (mode == ObsMode::RAW) {
            double w_s = E.full_volume ? 1.0 : E.win[rel_idx(s, x0, y0, z0)];
            double new_o = cur_o + w_s * (new_r2 - old_r2) / E.v_w;
            if (!E.in_bounds(new_o, new_rbar)) return 0.0;
            double dW = E.W.zero ? 0.0 : (E.W.eval(new_o) - E.W.eval(cur_o));
            double log_p = extra_log_ratio - dW;
            if (log_p >= 0.0 || std::log(rng.uniform()) < log_p) {
                Phi[s] = phi_new;
                rho[s] = new_r2;
                sum_R2 += (new_r2 - old_r2);
                sum_rho = sum_R2;
                cur_o = new_o;
                return 1.0;
            }
            return 0.0;
        } else if (mode == ObsMode::LOWK) {
            double dr = new_r2 - old_r2;
            int cs[3] = {cx[s], cy[s], cz[s]};
            double nre[3], nim[3], s2 = 0.0;
            for (int d = 0; d < 3; ++d) {
                nre[d] = fk_re[d] + dr * cos_t[cs[d]];
                nim[d] = fk_im[d] + dr * sin_t[cs[d]];
                s2 += nre[d] * nre[d] + nim[d] * nim[d];
            }
            double new_o = std::sqrt(s2) / V;
            if (!E.in_bounds(new_o, new_rbar)) return 0.0;
            double dW = E.W.zero ? 0.0 : (E.W.eval(new_o) - E.W.eval(cur_o));
            double log_p = extra_log_ratio - dW;
            if (log_p >= 0.0 || std::log(rng.uniform()) < log_p) {
                Phi[s] = phi_new;
                rho[s] = new_r2;
                sum_R2 += dr;
                sum_rho = sum_R2;
                for (int d = 0; d < 3; ++d) { fk_re[d] = nre[d]; fk_im[d] = nim[d]; }
                cur_o = new_o;
                return 1.0;
            }
            return 0.0;
        } else {
            // SMEARED1: 7 affected sites (s and 6 neighbors)
            Q dphi = qsub(phi_new, Phi[s]);
            int aff[7];
            Q new_ps[7];
            double new_rh[7];
            aff[0] = s;
            new_ps[0] = qadd(PhiS[s], qscale(dphi, 0.25));
            new_rh[0] = qnorm2(new_ps[0]);
            for (int d = 0; d < 3; ++d) {
                int sp = nbr_p[s * 3 + d];
                int sm = nbr_m[s * 3 + d];
                aff[1 + 2 * d] = sp;
                new_ps[1 + 2 * d] = qadd(PhiS[sp], qscale(qmul(qconj(U[s * 3 + d]), dphi), 0.125));
                new_rh[1 + 2 * d] = qnorm2(new_ps[1 + 2 * d]);
                aff[2 + 2 * d] = sm;
                new_ps[2 + 2 * d] = qadd(PhiS[sm], qscale(qmul(U[sm * 3 + d], dphi), 0.125));
                new_rh[2 + 2 * d] = qnorm2(new_ps[2 + 2 * d]);
            }
            double d_o = 0.0, d_srho = 0.0;
            for (int k = 0; k < 7; ++k) {
                double dr = new_rh[k] - rho[aff[k]];
                d_srho += dr;
                double w_k = E.full_volume ? 1.0 : E.win[rel_idx(aff[k], x0, y0, z0)];
                d_o += w_k * dr;
            }
            double new_o = cur_o + d_o / E.v_w;
            if (!E.in_bounds(new_o, new_rbar)) return 0.0;
            double dW = E.W.zero ? 0.0 : (E.W.eval(new_o) - E.W.eval(cur_o));
            double log_p = extra_log_ratio - dW;
            if (log_p >= 0.0 || std::log(rng.uniform()) < log_p) {
                Phi[s] = phi_new;
                sum_R2 += (new_r2 - old_r2);
                sum_rho += d_srho;
                for (int k = 0; k < 7; ++k) {
                    PhiS[aff[k]] = new_ps[k];
                    rho[aff[k]] = new_rh[k];
                }
                cur_o = new_o;
                return 1.0;
            }
            return 0.0;
        }
    }

    // Helper: try gauge link change at (s, d) — only touches O in SMEARED1 mode
    inline bool try_gauge_change(int s, int d, const Q& u_new, RNG& rng) {
        if (mode != ObsMode::SMEARED1) {
            U[s * 3 + d] = u_new;
            return true;
        }
        const auto& E = ens[cur_ens];
        int sp = nbr_p[s * 3 + d];
        Q du = qsub(u_new, U[s * 3 + d]);
        Q ps0 = qadd(PhiS[s], qscale(qmul(du, Phi[sp]), 0.125));
        Q ps1 = qadd(PhiS[sp], qscale(qmul(qconj(du), Phi[s]), 0.125));
        double rh0 = qnorm2(ps0), rh1 = qnorm2(ps1);
        double dr0 = rh0 - rho[s], dr1 = rh1 - rho[sp];
        double w0 = E.full_volume ? 1.0 : E.win[rel_idx(s, x0, y0, z0)];
        double w1 = E.full_volume ? 1.0 : E.win[rel_idx(sp, x0, y0, z0)];
        double new_o = cur_o + (w0 * dr0 + w1 * dr1) / E.v_w;
        double rbar = sum_R2 / V;
        if (!E.in_bounds(new_o, rbar)) return false;
        double dW = E.W.zero ? 0.0 : (E.W.eval(new_o) - E.W.eval(cur_o));
        if (dW <= 0.0 || std::log(rng.uniform()) < -dW) {
            U[s * 3 + d] = u_new;
            PhiS[s] = ps0; rho[s] = rh0;
            PhiS[sp] = ps1; rho[sp] = rh1;
            sum_rho += (dr0 + dr1);
            cur_o = new_o;
            return true;
        }
        return false;
    }

    // Parallel canonical gauge heatbath + overrelaxation (exact when mode != SMEARED1)
    void sweep_gauge_hb(std::vector<RNG>& rngs, bool overrelax = false) {
        if (mode == ObsMode::SMEARED1) {
            // Exact serial accept/reject against smeared order parameter
            RNG& rng = rngs[0];
            for (int color = 0; color < 2; ++color) {
                const auto& sites = (color == 0) ? sites_even : sites_odd;
                for (int d = 0; d < 3; ++d) {
                    for (int s : sites) {
                        Q Vst = gauge_staple(s, d);
                        double k = std::sqrt(qnorm2(Vst));
                        if (k < 1e-15) continue;
                        Q Vh = qscale(Vst, 1.0 / k);
                        Q unew;
                        if (overrelax) {
                            unew = qmul(Vh, qmul(qconj(U[s * 3 + d]), Vh));
                            ++g_or_prop;
                            if (try_gauge_change(s, d, unew, rng)) ++g_or_acc;
                        } else {
                            unew = qmul(kp_su2(k, rng), Vh);
                            ++g_prop;
                            if (try_gauge_change(s, d, unew, rng)) ++g_acc;
                        }
                    }
                }
            }
            return;
        }
        // RAW and LOWK: gauge links do NOT change rho(x) or O -> 100% exact OpenMP!
        for (int color = 0; color < 2; ++color) {
            const auto& sites = (color == 0) ? sites_even : sites_odd;
            for (int d = 0; d < 3; ++d) {
                int n = (int)sites.size();
                #pragma omp parallel for schedule(static)
                for (int idx_s = 0; idx_s < n; ++idx_s) {
                    int tid = 0;
                    #ifdef _OPENMP
                    tid = omp_get_thread_num();
                    #endif
                    RNG& rng = rngs[tid];
                    int s = sites[idx_s];
                    Q Vst = gauge_staple(s, d);
                    double k = std::sqrt(qnorm2(Vst));
                    if (k < 1e-15) continue;
                    Q Vh = qscale(Vst, 1.0 / k);
                    if (overrelax) {
                        U[s * 3 + d] = qmul(Vh, qmul(qconj(U[s * 3 + d]), Vh));
                    } else {
                        U[s * 3 + d] = qmul(kp_su2(k, rng), Vh);
                    }
                }
            }
        }
        if (overrelax) { g_or_prop += 3 * V; g_or_acc += 3 * V; }
        else { g_prop += 3 * V; g_acc += 3 * V; }
    }

    // Exact Higgs heatbath (via Gaussian proposal + exact MH ratio including beta_R and W_i)
    void sweep_higgs_hb(RNG& rng) {
        double a = 1.0 - 2.0 * beta_R;
        for (int color = 0; color < 2; ++color) {
            const auto& sites = (color == 0) ? sites_even : sites_odd;
            for (int s : sites) {
                Q F = higgs_force(s);
                double f2 = qnorm2(F);
                double r0sq = opt_r0_sq(f2);
                double gamma = a + 2.0 * beta_R * r0sq;
                double sig = 1.0 / std::sqrt(2.0 * gamma);
                Q mean = qscale(F, 1.0 / (2.0 * gamma));
                Q pnew{mean.a0 + sig * rng.normal(), mean.a1 + sig * rng.normal(),
                       mean.a2 + sig * rng.normal(), mean.a3 + sig * rng.normal()};
                double old_r2 = qnorm2(Phi[s]);
                double new_r2 = qnorm2(pnew);
                double log_q = -beta_R * ((new_r2 - r0sq) * (new_r2 - r0sq) - (old_r2 - r0sq) * (old_r2 - r0sq));
                ++h_prop;
                h_acc += (uint64_t)try_higgs_change(s, pnew, log_q, rng);
            }
        }
    }

    // Exact Higgs overrelaxation (Kajantie et al. 9510020): Y reflection + X cubic involution
    void sweep_higgs_or(RNG& rng) {
        double a = 1.0 - 2.0 * beta_R;
        for (int color = 0; color < 2; ++color) {
            const auto& sites = (color == 0) ? sites_even : sites_odd;
            for (int s : sites) {
                Q F = higgs_force(s);
                double fnorm = std::sqrt(qnorm2(F));
                if (fnorm < 1e-14) {
                    // Pure reflection preserves R^2 exactly
                    Q pnew = qscale(Phi[s], -1.0);
                    ++h_or_prop;
                    h_or_acc += (uint64_t)try_higgs_change(s, pnew, 0.0, rng);
                    continue;
                }
                Q fh = qscale(F, 1.0 / fnorm);
                double X = qdot(Phi[s], fh);
                Q Y = qsub(Phi[s], qscale(fh, X));
                double Y2 = qnorm2(Y);
                // 1) Y reflection: Y -> -Y (preserves R^2 exactly, free in RAW/LOWK)
                Q pnew_y = qsub(qscale(fh, X), Y);
                ++h_or_prop;
                double acc_y = try_higgs_change(s, pnew_y, 0.0, rng);
                h_or_acc += (uint64_t)acc_y;
                if (acc_y > 0.5) Y = qscale(Y, -1.0);

                // 2) X overrelaxation: solve V(X') = V(X)
                // V(X) = -fnorm*X + c2*X^2 + beta_R*X^4, where c2 = a + 2*beta_R*Y2
                double c2 = a + 2.0 * beta_R * Y2;
                double Xnew = X;
                double log_jac = 0.0;
                if (beta_R <= 1e-14) {
                    Xnew = fnorm / c2 - X;
                } else {
                    // Factor out (X' - X): beta_R*(X'^3 + X*X'^2 + (X^2 + c2/beta_R)*X' + (X^3 + c2*X/beta_R - fnorm/beta_R)) = 0
                    double p_c = X;
                    double q_c = X * X + c2 / beta_R;
                    double r_c = X * X * X + (c2 * X - fnorm) / beta_R;
                    // Depressed cubic t^3 + A*t + B = 0 with X' = t - p_c/3
                    double p3 = p_c / 3.0;
                    double A = q_c - p_c * p3;
                    double B = (2.0 * p_c * p_c * p_c - 9.0 * p_c * q_c + 27.0 * r_c) / 27.0;
                    double disc = 0.25 * B * B + (A * A * A) / 27.0;
                    if (disc > 0.0) {
                        double sd = std::sqrt(disc);
                        double t = std::cbrt(-0.5 * B + sd) + std::cbrt(-0.5 * B - sd);
                        Xnew = t - p3;
                    } else {
                        // Rare: find opposite-side root using Newton from linear guess
                        double xg = fnorm / (c2 + 2.0 * beta_R * X * X) - X;
                        for (int it = 0; it < 8; ++it) {
                            double fx = ((beta_R * xg + c2) * xg - fnorm) * xg - (((beta_R * X + c2) * X - fnorm) * X);
                            double dfx = (4.0 * beta_R * xg * xg + 2.0 * c2) * xg - fnorm;
                            if (std::abs(dfx) < 1e-15) break;
                            xg -= fx / dfx;
                        }
                        Xnew = xg;
                    }
                    double dV_old = std::abs(-fnorm + 2.0 * c2 * X + 4.0 * beta_R * X * X * X);
                    double dV_new = std::abs(-fnorm + 2.0 * c2 * Xnew + 4.0 * beta_R * Xnew * Xnew * Xnew);
                    if (dV_new < 1e-15) continue;
                    // Note: exact V(X') == V(X), tiny residual handled via exact exp(-dV)
                    double dV = ((beta_R * Xnew * Xnew + c2) * Xnew * Xnew - fnorm * Xnew)
                              - ((beta_R * X * X + c2) * X * X - fnorm * X);
                    log_jac = std::log(dV_old / dV_new) - dV;
                }
                Q pnew_x = qadd(qscale(fh, Xnew), Y);
                ++h_or_prop;
                h_or_acc += (uint64_t)try_higgs_change(s, pnew_x, log_jac, rng);
            }
        }
    }

    // Subensemble swap i <-> j (exact detailed balance!)
    bool try_swap(int j, RNG& rng) {
        if (j < 0 || j >= (int)ens.size() || j == cur_ens) return false;
        ++sw_prop;
        double rbar = sum_R2 / V;
        double oj = compute_ens_obs(j, x0, y0, z0);
        if (!ens[j].in_bounds(oj, rbar)) return false;
        double dW = ens[j].weight(oj) - ens[cur_ens].weight(cur_o);
        if (dW <= 0.0 || std::log(rng.uniform()) < -dW) {
            cur_ens = j;
            cur_o = oj;
            ++sw_acc;
            return true;
        }
        return false;
    }

    // Origin shift x0 -> x0' (local +-1 or global random; exact detailed balance!)
    bool try_shift(bool global, RNG& rng) {
        if (mode == ObsMode::LOWK) return false;
        ++sh_prop;
        int nx = x0, ny = y0, nz = z0;
        if (global) {
            nx = (int)rng.randint(L);
            ny = (int)rng.randint(L);
            nz = (int)rng.randint(L);
        } else {
            int dir = (int)rng.randint(6);
            if (dir == 0) nx = (nx + 1) % L;
            else if (dir == 1) nx = (nx + L - 1) % L;
            else if (dir == 2) ny = (ny + 1) % L;
            else if (dir == 3) ny = (ny + L - 1) % L;
            else if (dir == 4) nz = (nz + 1) % L;
            else nz = (nz + L - 1) % L;
        }
        if (ens[cur_ens].full_volume) {
            x0 = nx; y0 = ny; z0 = nz;
            ++sh_acc;
            return true;
        }
        double no = compute_ens_obs(cur_ens, nx, ny, nz);
        double rbar = sum_R2 / V;
        if (!ens[cur_ens].in_bounds(no, rbar)) return false;
        double dW = ens[cur_ens].W.zero ? 0.0 : (ens[cur_ens].W.eval(no) - ens[cur_ens].W.eval(cur_o));
        if (dW <= 0.0 || std::log(rng.uniform()) < -dW) {
            x0 = nx; y0 = ny; z0 = nz;
            cur_o = no;
            ++sh_acc;
            return true;
        }
        return false;
    }

    // Exact multiplicity m(U, Phi, x0) across all subensembles
    int multiplicity() const {
        double rbar = sum_R2 / V;
        int m = 0;
        for (int j = 0; j < (int)ens.size(); ++j) {
            double oj = (j == cur_ens) ? cur_o : compute_ens_obs(j, x0, y0, z0);
            if (ens[j].in_bounds(oj, rbar)) ++m;
        }
        return m;
    }
};

// --- CLI Driver ---
static ObsMode parse_mode(const std::string& s) {
    if (s == "raw") return ObsMode::RAW;
    if (s == "smeared1") return ObsMode::SMEARED1;
    if (s == "lowk") return ObsMode::LOWK;
    throw std::runtime_error("Unknown mode: " + s);
}

int main(int argc, char** argv) {
    int L = 16;
    double beta_G = 8.0, beta_H = 0.3450806, beta_R = 0.0002721;
    std::string mode_s = "raw";
    std::string task = "canonical"; // canonical | bench | unit | muca_build | muca_run | ee_test
    std::string out_path = "";
    std::string weight_path = "";
    int n_therm = 200, n_sweeps = 1000, n_meas = 1, n_or = 3, n_higgs = 2;
    uint64_t seed = 42;
    int threads = 1;
    double o_min = 0.0, o_max = 25.0;
    int n_bins = 100;
    // Expanded-ensemble config file (optional)
    std::string ee_cfg = "";
    int n_wl_stages = 8;
    double wl_f0 = 1.0;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() { if (i + 1 >= argc) throw std::runtime_error("Missing arg for " + a); return std::string(argv[++i]); };
        if (a == "--L") L = std::stoi(next());
        else if (a == "--betaG") beta_G = std::stod(next());
        else if (a == "--betaH") beta_H = std::stod(next());
        else if (a == "--betaR") beta_R = std::stod(next());
        else if (a == "--mode") mode_s = next();
        else if (a == "--task") task = next();
        else if (a == "--out") out_path = next();
        else if (a == "--weight") weight_path = next();
        else if (a == "--therm") n_therm = std::stoi(next());
        else if (a == "--sweeps") n_sweeps = std::stoi(next());
        else if (a == "--meas") n_meas = std::stoi(next());
        else if (a == "--nor") n_or = std::stoi(next());
        else if (a == "--nhiggs") n_higgs = std::stoi(next());
        else if (a == "--seed") seed = std::stoull(next());
        else if (a == "--threads") threads = std::stoi(next());
        else if (a == "--omin") o_min = std::stod(next());
        else if (a == "--omax") o_max = std::stod(next());
        else if (a == "--nbins") n_bins = std::stoi(next());
        else if (a == "--eecfg") ee_cfg = next();
        else if (a == "--wlstages") n_wl_stages = std::stoi(next());
        else if (a == "--wlf0") wl_f0 = std::stod(next());
        else throw std::runtime_error("Unknown arg: " + a);
    }
    #ifdef _OPENMP
    omp_set_num_threads(threads);
    #endif
    std::vector<RNG> rngs;
    for (int t = 0; t < std::max(1, threads); ++t) rngs.emplace_back(seed + 1000003ULL * (t + 1));

    ObsMode mode = parse_mode(mode_s);
    Lattice lat(L, beta_G, beta_H, beta_R, mode);

    // Default single full-volume canonical ensemble
    SubEnsemble e0;
    e0.full_volume = true;
    e0.build_window(L);
    e0.W.init_zero(o_min, o_max, n_bins);
    if (!weight_path.empty() && task != "muca_build") {
        e0.W = WeightTable::from_file(weight_path);
    }
    lat.ens.push_back(e0);
    lat.cur_ens = 0;
    lat.recompute_observables();

    if (task == "unit") {
        lat.init_hot(rngs[0], 1.2);
        double plaq0 = lat.avg_plaquette();
        double hop0 = lat.avg_hopping();
        double s0 = lat.total_action();
        double rbar0 = lat.sum_R2 / lat.V;
        double rho0 = lat.sum_rho / lat.V;
        double lowk0 = 0.0;
        // Build a subvolume window to test local gauge invariance of weighted O
        SubEnsemble ew;
        ew.full_volume = false; ew.r_in = L * 0.2; ew.r_out = L * 0.3;
        ew.build_window(L);
        double win0 = 0.0;
        lat.ens.push_back(ew);
        win0 = lat.compute_ens_obs(1, L / 3, L / 2, L / 4);
        if (mode == ObsMode::LOWK) lowk0 = lat.cur_lowk();

        lat.apply_random_gauge(rngs[0]);
        double plaq1 = lat.avg_plaquette();
        double hop1 = lat.avg_hopping();
        double s1 = lat.total_action();
        double rbar1 = lat.sum_R2 / lat.V;
        double rho1 = lat.sum_rho / lat.V;
        double win1 = lat.compute_ens_obs(1, L / 3, L / 2, L / 4);
        double lowk1 = (mode == ObsMode::LOWK) ? lat.cur_lowk() : 0.0;

        // Also test incremental recomputation drift after updates
        lat.ens.pop_back();
        lat.cur_ens = 0;
        lat.recompute_observables();
        for (int sw = 0; sw < 10; ++sw) {
            lat.sweep_gauge_hb(rngs, false);
            lat.sweep_gauge_hb(rngs, true);
            lat.sweep_higgs_hb(rngs[0]);
            lat.sweep_higgs_or(rngs[0]);
        }
        double sum_rho_inc = lat.sum_rho, sum_R2_inc = lat.sum_R2, cur_o_inc = lat.cur_o;
        lat.recompute_observables();
        double drift_rho = std::abs(sum_rho_inc - lat.sum_rho) / std::max(1.0, std::abs(lat.sum_rho));
        double drift_R2  = std::abs(sum_R2_inc - lat.sum_R2) / std::max(1.0, std::abs(lat.sum_R2));
        double drift_o   = std::abs(cur_o_inc - lat.cur_o) / std::max(1.0, std::abs(lat.cur_o));

        std::cout << std::scientific << std::setprecision(3)
                  << "MODE=" << mode_s << " L=" << L << "\n"
                  << "d_plaq=" << std::abs(plaq1 - plaq0)
                  << " d_hop=" << std::abs(hop1 - hop0)
                  << " d_S=" << std::abs(s1 - s0) / std::max(1.0, std::abs(s0))
                  << " d_rbar=" << std::abs(rbar1 - rbar0)
                  << " d_rho=" << std::abs(rho1 - rho0)
                  << " d_winO=" << std::abs(win1 - win0)
                  << " d_lowk=" << std::abs(lowk1 - lowk0) << "\n"
                  << "drift_rho=" << drift_rho
                  << " drift_R2=" << drift_R2
                  << " drift_o=" << drift_o << "\n"
                  << "acc_g=" << (double)lat.g_acc / std::max<uint64_t>(1, lat.g_prop)
                  << " acc_gor=" << (double)lat.g_or_acc / std::max<uint64_t>(1, lat.g_or_prop)
                  << " acc_h=" << (double)lat.h_acc / std::max<uint64_t>(1, lat.h_prop)
                  << " acc_hor=" << (double)lat.h_or_acc / std::max<uint64_t>(1, lat.h_or_prop) << "\n";
        return 0;
    }

    auto do_sweep = [&]() {
        lat.sweep_gauge_hb(rngs, false);
        for (int k = 0; k < n_or; ++k) lat.sweep_gauge_hb(rngs, true);
        for (int k = 0; k < n_higgs; ++k) {
            lat.sweep_higgs_hb(rngs[0]);
            lat.sweep_higgs_or(rngs[0]);
        }
    };

    if (task == "bench") {
        lat.init_hot(rngs[0], 1.0);
        for (int sw = 0; sw < n_therm; ++sw) do_sweep();
        double t0 = 0.0;
        #ifdef _OPENMP
        t0 = omp_get_wtime();
        #endif
        for (int sw = 0; sw < n_sweeps; ++sw) do_sweep();
        double t1 = 0.0;
        #ifdef _OPENMP
        t1 = omp_get_wtime();
        #endif
        double ms = 1000.0 * (t1 - t0) / n_sweeps;
        std::cout << std::fixed << std::setprecision(4)
                  << "BENCH mode=" << mode_s << " L=" << L << " threads=" << threads
                  << " ms_per_sweep=" << ms
                  << " ns_per_site=" << (ms * 1e6 / lat.V)
                  << " plaq=" << lat.avg_plaquette()
                  << " rbar=" << lat.sum_R2 / lat.V
                  << " acc_h=" << (double)lat.h_acc / std::max<uint64_t>(1, lat.h_prop)
                  << " acc_hor=" << (double)lat.h_or_acc / std::max<uint64_t>(1, lat.h_or_prop)
                  << "\n";
        return 0;
    }

    if (task == "canonical") {
        lat.init_cold(2.0);
        for (int sw = 0; sw < n_therm; ++sw) do_sweep();
        std::ofstream ofs;
        if (!out_path.empty()) {
            ofs.open(out_path);
            ofs << "sweep,plaq,hop,rbar,rho_bar,obs,W\n" << std::setprecision(10);
        }
        double sp = 0, sh = 0, sr = 0, srho = 0;
        int cnt = 0;
        for (int sw = 1; sw <= n_sweeps; ++sw) {
            do_sweep();
            if (sw % n_meas == 0) {
                double pl = lat.avg_plaquette();
                double ho = lat.avg_hopping();
                double rb = lat.sum_R2 / lat.V;
                double rhb = lat.sum_rho / lat.V;
                sp += pl; sh += ho; sr += rb; srho += rhb; ++cnt;
                if (ofs.is_open()) {
                    ofs << sw << "," << pl << "," << ho << "," << rb << "," << rhb << ","
                        << lat.cur_o << "," << lat.ens[0].weight(lat.cur_o) << "\n";
                }
            }
        }
        std::cout << std::fixed << std::setprecision(6)
                  << "CANON L=" << L << " mode=" << mode_s << " n=" << cnt
                  << " plaq=" << sp / cnt << " hop=" << sh / cnt
                  << " rbar=" << sr / cnt << " rho=" << srho / cnt
                  << " acc_h=" << (double)lat.h_acc / std::max<uint64_t>(1, lat.h_prop)
                  << " acc_hor=" << (double)lat.h_or_acc / std::max<uint64_t>(1, lat.h_or_prop)
                  << " acc_g=" << (double)lat.g_acc / std::max<uint64_t>(1, lat.g_prop) << "\n";
        return 0;
    }

    if (task == "muca_build") {
        // Wang-Landau / iterative multicanonical build on full-volume observable
        lat.ens[0].o_lo = o_min;
        lat.ens[0].o_hi = o_max;
        lat.ens[0].W.init_zero(o_min, o_max, n_bins);
        lat.ens[0].W.zero = false;
        lat.init_cold(std::sqrt(0.5 * (o_min + o_max)));
        for (int sw = 0; sw < n_therm; ++sw) do_sweep();
        // Clamp initial cur_o inside [o_min, o_max] with unconstrained warm start if needed
        if (!lat.ens[0].in_bounds(lat.cur_o, lat.sum_R2 / lat.V)) {
            lat.ens[0].o_lo = -1e30; lat.ens[0].o_hi = 1e30;
            for (int k = 0; k < 200; ++k) {
                do_sweep();
                if (lat.cur_o >= o_min && lat.cur_o <= o_max) break;
            }
            lat.ens[0].o_lo = o_min; lat.ens[0].o_hi = o_max;
        }
        double f = wl_f0;
        std::vector<uint64_t> hist(n_bins, 0);
        double do_b = (o_max - o_min) / n_bins;
        int sw_per_stage = std::max(1, n_sweeps / n_wl_stages);
        for (int st = 0; st < n_wl_stages; ++st) {
            hist.assign(n_bins, 0);
            for (int sw = 0; sw < sw_per_stage; ++sw) {
                do_sweep();
                int b = (int)((lat.cur_o - o_min) / do_b);
                b = std::clamp(b, 0, n_bins - 1);
                hist[b]++;
                // Update nodes bracketing b (smooth piecewise-linear WL)
                double frac = (lat.cur_o - (o_min + b * do_b)) / do_b;
                lat.ens[0].W.vals[b] += f * (1.0 - frac);
                lat.ens[0].W.vals[b + 1] += f * frac;
                if (sw % 500 == 0) lat.recompute_observables();
            }
            // Recenter W so min = 0
            double mn = *std::min_element(lat.ens[0].W.vals.begin(), lat.ens[0].W.vals.end());
            for (double& v : lat.ens[0].W.vals) v -= mn;
            uint64_t hmin = *std::min_element(hist.begin(), hist.end());
            uint64_t hmax = *std::max_element(hist.begin(), hist.end());
            double hmean = (double)sw_per_stage / n_bins;
            std::cout << "WL stage=" << st << " f=" << f << " hmin=" << hmin
                      << " hmax=" << hmax << " flat=" << (hmin / hmean) << "\n";
            f *= 0.5;
        }
        if (!out_path.empty()) lat.ens[0].W.save(out_path);
        return 0;
    }

    if (task == "ee_run") {
        // Read expanded-ensemble spec file:
        // Each non-comment line: full_vol(0/1) r_in r_out o_lo o_hi rbar_lo rbar_hi w_file(or "none") w_offset
        if (ee_cfg.empty()) throw std::runtime_error("--eecfg required for ee_run");
        std::ifstream ifs(ee_cfg);
        if (!ifs) throw std::runtime_error("Cannot open eecfg: " + ee_cfg);
        lat.ens.clear();
        std::string line;
        while (std::getline(ifs, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line);
            SubEnsemble E;
            int fv;
            std::string wf;
            iss >> fv >> E.r_in >> E.r_out >> E.o_lo >> E.o_hi >> E.rbar_lo >> E.rbar_hi >> wf >> E.w_offset;
            E.full_volume = (fv != 0);
            E.build_window(L);
            if (wf != "none") E.W = WeightTable::from_file(wf);
            else E.W.init_zero(0.0, 1.0, 2);
            lat.ens.push_back(std::move(E));
        }
        if (lat.ens.empty()) throw std::runtime_error("Empty eecfg");
        lat.cur_ens = 0;
        lat.init_cold(1.5);
        lat.recompute_observables();
        // Warm into ensemble 0 bounds
        for (int sw = 0; sw < n_therm; ++sw) {
            do_sweep();
            lat.try_shift(true, rngs[0]);
            if (lat.ens[0].in_bounds(lat.cur_o, lat.sum_R2 / lat.V)) break;
        }
        if (!lat.ens[0].in_bounds(lat.cur_o, lat.sum_R2 / lat.V)) {
            std::cerr << "WARNING: initial state not in ensemble 0 bounds! cur_o=" << lat.cur_o
                      << " rbar=" << lat.sum_R2 / lat.V << "\n";
        }
        for (int sw = 0; sw < n_therm; ++sw) {
            do_sweep();
            lat.try_shift(false, rngs[0]);
            lat.try_shift(true, rngs[0]);
            if (lat.ens.size() > 1) {
                int j = lat.cur_ens + (rngs[0].uniform() < 0.5 ? -1 : 1);
                lat.try_swap(j, rngs[0]);
            }
        }
        std::ofstream ofs;
        if (!out_path.empty()) {
            ofs.open(out_path);
            ofs << "sweep,ens,x0,y0,z0,rbar,rho_bar,obs,W,mult\n" << std::setprecision(10);
        }
        std::vector<uint64_t> visits(lat.ens.size(), 0);
        for (int sw = 1; sw <= n_sweeps; ++sw) {
            do_sweep();
            for (int k = 0; k < 4; ++k) lat.try_shift(false, rngs[0]);
            lat.try_shift(true, rngs[0]);
            if (lat.ens.size() > 1) {
                for (int k = 0; k < 2; ++k) {
                    int j = lat.cur_ens + (rngs[0].uniform() < 0.5 ? -1 : 1);
                    lat.try_swap(j, rngs[0]);
                }
            }
            if (sw % 500 == 0) lat.recompute_observables();
            visits[lat.cur_ens]++;
            if (sw % n_meas == 0 && ofs.is_open()) {
                double rb = lat.sum_R2 / lat.V;
                int m = lat.multiplicity();
                ofs << sw << "," << lat.cur_ens << "," << lat.x0 << "," << lat.y0 << "," << lat.z0 << ","
                    << rb << "," << lat.sum_rho / lat.V << "," << lat.cur_o << ","
                    << lat.ens[lat.cur_ens].weight(lat.cur_o) << "," << m << "\n";
            }
        }
        std::cout << "EE_DONE L=" << L << " mode=" << mode_s
                  << " acc_sw=" << (double)lat.sw_acc / std::max<uint64_t>(1, lat.sw_prop)
                  << " acc_sh=" << (double)lat.sh_acc / std::max<uint64_t>(1, lat.sh_prop)
                  << " acc_h=" << (double)lat.h_acc / std::max<uint64_t>(1, lat.h_prop)
                  << " visits=";
        for (size_t i = 0; i < visits.size(); ++i) std::cout << (i ? "," : "") << visits[i];
        std::cout << "\n";
        return 0;
    }

    throw std::runtime_error("Unknown task: " + task);
}
