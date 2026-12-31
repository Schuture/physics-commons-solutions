// su2higgs_v2.cpp — 3D SU(2)-Higgs Lattice MC with Exact Detailed-Balance
// Expanded-Ensemble Multicanonical Sampling (global raw, global smeared1, low-k,
// subvolume expanded-ensemble raw, subvolume expanded-ensemble smeared1).
//
// Action (Kajantie, Laine, Rummukainen, Shaposhnikov, hep-lat/9510020):
//   S = beta_G * sum_{x, i<j} (1 - 1/2 Tr P_{ij}(x))
//     - beta_H * sum_{x, i}   1/2 Tr[Phi^dag(x) U_i(x) Phi(x+i)]
//     + sum_x R(x)^2 + beta_R * sum_x (R(x)^2 - 1)^2,
//   R(x)^2 = 1/2 Tr[Phi^dag(x) Phi(x)] = |Phi(x)|^2.
//
// Joint expanded-ensemble target (exact detailed balance & translation invariance):
//   pi(U, Phi, i, x0) = Z^{-1} exp(-S[U,Phi] - W_i(O_i(U,Phi; x0)) - eta_i)
//                       * 1[O_i in [o_lo_i, o_hi_i], rbar in [rbar_lo_i, rbar_hi_i]]
// Exact Horvitz-Thompson canonical expectation on the covered support {N_cov >= 1}:
//   E_can[f(U,Phi)] = E_pi[ f * exp(W_I(O_I) + eta_I) / (m(U,Phi,x0) * N_cov(U,Phi)) ]
//                   / E_pi[     exp(W_I(O_I) + eta_I) / (m(U,Phi,x0) * N_cov(U,Phi)) ],
// where m(U,Phi,x0) = sum_j 1[O_j(x0) in bounds_j] and
//       N_cov(U,Phi) = sum_{x0} 1[m(U,Phi,x0) >= 1] is the number of covered centres.
// Its exact Rao-Blackwellized (marginalized over I, x0) weight is 1 / G_eff(U,Phi),
// where G_eff(U,Phi) = sum_{x0,j} exp(-W_j(O_j(x0)) - eta_j) * 1_j(U,Phi; x0).

#include <algorithm>
#include <array>
#include <chrono>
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

struct RNG {
    uint64_t s[4];
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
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
        const uint64_t res = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return res;
    }
    inline double uniform() { return ((next_u64() >> 11) + 0.5) * (1.0 / 9007199254740992.0); }
    inline uint64_t randint(uint64_t n) { return next_u64() % n; }
    bool has_spare = false;
    double spare = 0.0;
    inline double normal() { // Marsaglia polar (no sin/cos)
        if (has_spare) { has_spare = false; return spare; }
        while (true) {
            double u = 2.0 * uniform() - 1.0;
            double v = 2.0 * uniform() - 1.0;
            double r2 = u * u + v * v;
            if (r2 > 0.0 && r2 < 1.0) {
                double f = std::sqrt(-2.0 * std::log(r2) / r2);
                spare = v * f;
                has_spare = true;
                return u * f;
            }
        }
    }
    inline Q random_su2() {
        Q g{normal(), normal(), normal(), normal()};
        return qscale(g, 1.0 / std::sqrt(qnorm2(g)));
    }
};

inline Q kp_su2(double alpha, RNG& rng) {
    if (alpha < 1e-6) return rng.random_su2();
    double u0 = 1.0;
    while (true) {
        double r1 = rng.uniform(), r2 = rng.uniform(), r3 = rng.uniform();
        double c = std::cos(2.0 * PI * r2);
        double lam2 = -(std::log(r1) + c * c * std::log(r3)) / (2.0 * alpha);
        double r4 = rng.uniform();
        if (r4 * r4 <= 1.0 - lam2) { u0 = 1.0 - 2.0 * lam2; break; }
    }
    double r = std::sqrt(std::max(0.0, 1.0 - u0 * u0));
    double z = 2.0 * rng.uniform() - 1.0;
    double phi = 2.0 * PI * rng.uniform();
    double s = r * std::sqrt(std::max(0.0, 1.0 - z * z));
    return {u0, s * std::cos(phi), s * std::sin(phi), r * z};
}

struct WeightTable {
    double o_min = 0.0, o_max = 1.0;
    int n_bins = 1;
    std::vector<double> vals; // size n_bins + 1
    double do_inv = 1.0;
    bool zero = true;

    void init_zero(double omin, double omax, int nb = 50) {
        o_min = omin; o_max = omax; n_bins = nb;
        vals.assign(n_bins + 1, 0.0);
        do_inv = n_bins / (o_max - o_min);
        zero = true;
    }
    void set_nodes(double omin, double omax, const std::vector<double>& v) {
        o_min = omin; o_max = omax; n_bins = (int)v.size() - 1;
        vals = v;
        do_inv = n_bins / (o_max - o_min);
        refresh_zero();
    }
    void refresh_zero() {
        zero = true;
        for (double x : vals) if (std::abs(x) > 0.0) { zero = false; break; }
    }
    void smooth(double sigma = 1.0) {
        std::vector<double> out(vals.size(), 0.0);
        int n = (int)vals.size();
        for (int i = 0; i < n; ++i) {
            double num = 0.0, den = 0.0;
            for (int j = 0; j < n; ++j) {
                double d = (j - i) / sigma;
                if (std::abs(d) > 4.0) continue;
                double k = std::exp(-0.5 * d * d);
                num += k * vals[j]; den += k;
            }
            out[i] = num / den;
        }
        vals.swap(out);
        refresh_zero();
    }
    inline double eval(double o) const {
        if (zero) return 0.0;
        double u = (o - o_min) * do_inv;
        if (u <= 0.0) return vals[0] + (vals[1] - vals[0]) * u;
        if (u >= n_bins) return vals[n_bins] + (vals[n_bins] - vals[n_bins - 1]) * (u - n_bins);
        int k = (int)u;
        double f = u - k;
        return vals[k] * (1.0 - f) + vals[k + 1] * f;
    }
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
        for (int k = 0; k <= n_bins; ++k) ofs << (o_min + k / do_inv) << " " << vals[k] << "\n";
    }
};

enum class ObsMode { RAW, SMEARED1, LOWK };

struct SubEnsemble {
    bool full_volume = false;
    double r_in = 0.0, r_out = 0.0;
    double o_lo = -1e30, o_hi = 1e30;
    double rbar_lo = -1e30, rbar_hi = 1e30;
    double v_w = 1.0;
    double eta = 0.0; // additive offset in W_i(O) + eta_i
    int n_bins = 40;
    double w_lo = 0.0, w_hi = 20.0; // domain for WL/MUCA weight table
    WeightTable W;
    std::vector<double> win; // size V
    std::vector<int> nz_rel; // sparse list of relative indices where win > 0 (fast shift/eval!)
    std::vector<double> nz_w;
    std::string save_w_path = "";

    void build_window(int L) {
        int V = L * L * L;
        win.assign(V, 0.0);
        nz_rel.clear(); nz_w.clear();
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
                    else if (r_out > r_in && d < r_out)
                        w = 0.5 * (1.0 + std::cos(PI * (d - r_in) / (r_out - r_in)));
                    int r = (z * L + y) * L + x;
                    win[r] = w;
                    if (w > 0.0) { nz_rel.push_back(r); nz_w.push_back(w); sum += w; }
                }
            }
        }
        v_w = sum;
    }
    inline double weight(double o) const { return W.eval(o) + eta; }
    inline bool in_bounds(double o, double rbar) const {
        return o >= o_lo && o <= o_hi && rbar >= rbar_lo && rbar <= rbar_hi;
    }
};

struct Lattice {
    int L, V;
    double beta_G, beta_H, beta_R;
    ObsMode mode = ObsMode::RAW;
    std::vector<Q> U, Phi, PhiS;
    std::vector<double> rho;
    double sum_rho = 0.0, sum_R2 = 0.0;
    std::vector<double> cos_t, sin_t;
    double fk_re[3] = {0, 0, 0}, fk_im[3] = {0, 0, 0};
    std::vector<int> nbr_p, nbr_m, cx, cy, cz, sites_even, sites_odd;

    std::vector<SubEnsemble> ens;
    int cur_ens = 0;
    int x0 = 0, y0 = 0, z0 = 0;
    double cur_o = 0.0;

    uint64_t h_prop = 0, h_acc = 0, h_or_prop = 0, h_or_acc = 0;
    uint64_t g_prop = 0, g_acc = 0, g_or_prop = 0, g_or_acc = 0;
    uint64_t sw_prop = 0, sw_acc = 0, sh_prop = 0, sh_acc = 0;

    Lattice(int L_, double bG, double bH, double bR, ObsMode m)
        : L(L_), V(L_ * L_ * L_), beta_G(bG), beta_H(bH), beta_R(bR), mode(m) {
        U.assign(3 * V, {1, 0, 0, 0});
        Phi.assign(V, {1, 0, 0, 0});
        PhiS.assign(V, {0, 0, 0, 0});
        rho.assign(V, 0.0);
        nbr_p.resize(3 * V); nbr_m.resize(3 * V);
        cx.resize(V); cy.resize(V); cz.resize(V);
        cos_t.resize(L); sin_t.resize(L);
        for (int k = 0; k < L; ++k) {
            cos_t[k] = std::cos(2.0 * PI * k / L);
            sin_t[k] = std::sin(2.0 * PI * k / L);
        }
        for (int z = 0; z < L; ++z)
            for (int y = 0; y < L; ++y)
                for (int x = 0; x < L; ++x) {
                    int i = (z * L + y) * L + x;
                    cx[i] = x; cy[i] = y; cz[i] = z;
                    nbr_p[i * 3 + 0] = (z * L + y) * L + (x + 1) % L;
                    nbr_m[i * 3 + 0] = (z * L + y) * L + (x + L - 1) % L;
                    nbr_p[i * 3 + 1] = (z * L + (y + 1) % L) * L + x;
                    nbr_m[i * 3 + 1] = (z * L + (y + L - 1) % L) * L + x;
                    nbr_p[i * 3 + 2] = (((z + 1) % L) * L + y) * L + x;
                    nbr_m[i * 3 + 2] = (((z + L - 1) % L) * L + y) * L + x;
                    if (((x + y + z) & 1) == 0) sites_even.push_back(i);
                    else sites_odd.push_back(i);
                }
    }

    inline int rel_idx(int s, int ox, int oy, int oz) const {
        int dx = cx[s] - ox; if (dx < 0) dx += L;
        int dy = cy[s] - oy; if (dy < 0) dy += L;
        int dz = cz[s] - oz; if (dz < 0) dz += L;
        return (dz * L + dy) * L + dx;
    }

    void init_cold(double r = 1.7) {
        for (int i = 0; i < 3 * V; ++i) U[i] = {1, 0, 0, 0};
        for (int s = 0; s < V; ++s) Phi[s] = {r, 0, 0, 0};
        recompute_observables();
    }
    void init_hot(RNG& rng, double amp = 1.0) {
        for (int i = 0; i < 3 * V; ++i) U[i] = rng.random_su2();
        for (int s = 0; s < V; ++s)
            Phi[s] = {amp * rng.normal(), amp * rng.normal(), amp * rng.normal(), amp * rng.normal()};
        recompute_observables();
    }
    void init_seed_bubble(double r_out, double r_bg = 1.7, double r_bub = 4.1, int ox = 0, int oy = 0, int oz = 0) {
        for (int i = 0; i < 3 * V; ++i) U[i] = {1, 0, 0, 0};
        for (int s = 0; s < V; ++s) {
            int dx = cx[s] - ox; if (dx > L / 2) dx -= L; if (dx < -L / 2) dx += L;
            int dy = cy[s] - oy; if (dy > L / 2) dy -= L; if (dy < -L / 2) dy += L;
            int dz = cz[s] - oz; if (dz > L / 2) dz -= L; if (dz < -L / 2) dz += L;
            double d = std::sqrt((double)(dx * dx + dy * dy + dz * dz));
            double f = 0.5 * (1.0 - std::tanh((d - r_out) / 1.5));
            Phi[s] = {r_bg + f * (r_bub - r_bg), 0, 0, 0};
        }
        x0 = ox; y0 = oy; z0 = oz;
        recompute_observables();
    }

    inline Q compute_phi_s(int s) const {
        Q acc = qscale(Phi[s], 0.25);
        for (int d = 0; d < 3; ++d) {
            int sp = nbr_p[s * 3 + d], sm = nbr_m[s * 3 + d];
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

    // Passive diagnostic: compute low-k magnitude of rho(x)
    double passive_lowk() const {
        if (mode == ObsMode::LOWK) return cur_lowk();
        double re[3] = {0, 0, 0}, im[3] = {0, 0, 0};
        for (int s = 0; s < V; ++s) {
            double r = rho[s];
            re[0] += r * cos_t[cx[s]]; im[0] += r * sin_t[cx[s]];
            re[1] += r * cos_t[cy[s]]; im[1] += r * sin_t[cy[s]];
            re[2] += r * cos_t[cz[s]]; im[2] += r * sin_t[cz[s]];
        }
        double s2 = 0.0;
        for (int d = 0; d < 3; ++d) s2 += re[d] * re[d] + im[d] * im[d];
        return std::sqrt(s2) / V;
    }

    // Passive diagnostic: max local average of rho(x) over a fixed radius-4 sphere on stride-2 grid
    // (Clean indicator distinguishing localized droplet vs homogeneous bulk fluctuation!)
    double max_local_rho(int rad = 3) const {
        int stride = (L <= 16) ? 2 : (L <= 32 ? 2 : 4);
        std::vector<int> offs;
        for (int dz = -rad; dz <= rad; ++dz)
            for (int dy = -rad; dy <= rad; ++dy)
                for (int dx = -rad; dx <= rad; ++dx)
                    if (dx * dx + dy * dy + dz * dz <= rad * rad)
                        offs.push_back((((dz + L) % L) * L + (dy + L) % L) * L + (dx + L) % L);
        double best = 0.0;
        int n = (int)offs.size();
        for (int oz = 0; oz < L; oz += stride)
            for (int oy = 0; oy < L; oy += stride)
                for (int ox = 0; ox < L; ox += stride) {
                    int base = (oz * L + oy) * L + ox;
                    double acc = 0.0;
                    for (int k = 0; k < n; ++k) {
                        int off = offs[k];
                        int x = ox + (off % L); if (x >= L) x -= L;
                        int t = off / L;
                        int y = oy + (t % L); if (y >= L) y -= L;
                        int z = oz + (t / L); if (z >= L) z -= L;
                        acc += rho[(z * L + y) * L + x];
                    }
                    (void)base;
                    if (acc > best) best = acc;
                }
        return best / n;
    }

    double compute_ens_obs(int ei, int ox, int oy, int oz) const {
        if (mode == ObsMode::LOWK) return cur_lowk();
        const auto& E = ens[ei];
        if (E.full_volume) return sum_rho / V;
        double acc = 0.0;
        int n = (int)E.nz_rel.size();
        for (int k = 0; k < n; ++k) {
            int r = E.nz_rel[k];
            int dx = r % L;
            int t = r / L;
            int dy = t % L;
            int dz = t / L;
            int x = ox + dx; if (x >= L) x -= L;
            int y = oy + dy; if (y >= L) y -= L;
            int z = oz + dz; if (z >= L) z -= L;
            acc += E.nz_w[k] * rho[(z * L + y) * L + x];
        }
        return acc / E.v_w;
    }

    void recompute_observables() {
        sum_R2 = 0.0; sum_rho = 0.0;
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
                fk_re[0] += rho[s] * cos_t[cx[s]]; fk_im[0] += rho[s] * sin_t[cx[s]];
                fk_re[1] += rho[s] * cos_t[cy[s]]; fk_im[1] += rho[s] * sin_t[cy[s]];
                fk_re[2] += rho[s] * cos_t[cz[s]]; fk_im[2] += rho[s] * sin_t[cz[s]];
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

    inline Q gauge_staple(int s, int d) const {
        Q st{0, 0, 0, 0};
        int sp = nbr_p[s * 3 + d];
        for (int d2 = 0; d2 < 3; ++d2) {
            if (d2 == d) continue;
            int s_d2 = nbr_p[s * 3 + d2];
            Q f = qmul(qmul(U[s * 3 + d2], U[s_d2 * 3 + d]), qconj(U[sp * 3 + d2]));
            st = qadd(st, f);
            int sm_d2 = nbr_m[s * 3 + d2];
            int sp_m_d2 = nbr_m[sp * 3 + d2];
            Q b = qmul(qmul(qconj(U[sm_d2 * 3 + d2]), U[sm_d2 * 3 + d]), U[sp_m_d2 * 3 + d2]);
            st = qadd(st, b);
        }
        return qadd(qscale(st, beta_G), qscale(qmul(Phi[s], qconj(Phi[sp])), beta_H));
    }

    inline Q higgs_force(int s) const {
        Q f{0, 0, 0, 0};
        for (int d = 0; d < 3; ++d) {
            int sp = nbr_p[s * 3 + d], sm = nbr_m[s * 3 + d];
            f = qadd(f, qmul(U[s * 3 + d], Phi[sp]));
            f = qadd(f, qmul(qconj(U[sm * 3 + d]), Phi[sm]));
        }
        return qscale(f, beta_H);
    }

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

    inline double try_higgs_change(int s, const Q& phi_new, double extra_log_ratio, RNG& rng) {
        const auto& E = ens[cur_ens];
        double old_r2 = qnorm2(Phi[s]);
        double new_r2 = qnorm2(phi_new);
        double dr = new_r2 - old_r2;
        double new_rbar = (sum_R2 + dr) / V;
        if (mode == ObsMode::RAW) {
            double w_s = E.full_volume ? 1.0 : E.win[rel_idx(s, x0, y0, z0)];
            double new_o = (w_s == 0.0) ? cur_o : (cur_o + w_s * dr / E.v_w);
            if (!E.in_bounds(new_o, new_rbar)) return 0.0;
            double dW = (w_s == 0.0 || E.W.zero) ? 0.0 : (E.W.eval(new_o) - E.W.eval(cur_o));
            double lp = extra_log_ratio - dW;
            if (lp >= 0.0 || std::log(rng.uniform()) < lp) {
                Phi[s] = phi_new; rho[s] = new_r2;
                sum_R2 += dr; sum_rho = sum_R2; cur_o = new_o;
                return 1.0;
            }
            return 0.0;
        } else if (mode == ObsMode::LOWK) {
            double nre[3], nim[3], s2 = 0.0;
            int cs[3] = {cx[s], cy[s], cz[s]};
            for (int d = 0; d < 3; ++d) {
                nre[d] = fk_re[d] + dr * cos_t[cs[d]];
                nim[d] = fk_im[d] + dr * sin_t[cs[d]];
                s2 += nre[d] * nre[d] + nim[d] * nim[d];
            }
            double new_o = std::sqrt(s2) / V;
            if (!E.in_bounds(new_o, new_rbar)) return 0.0;
            double dW = E.W.zero ? 0.0 : (E.W.eval(new_o) - E.W.eval(cur_o));
            double lp = extra_log_ratio - dW;
            if (lp >= 0.0 || std::log(rng.uniform()) < lp) {
                Phi[s] = phi_new; rho[s] = new_r2;
                sum_R2 += dr; sum_rho = sum_R2;
                for (int d = 0; d < 3; ++d) { fk_re[d] = nre[d]; fk_im[d] = nim[d]; }
                cur_o = new_o;
                return 1.0;
            }
            return 0.0;
        } else {
            Q dphi = qsub(phi_new, Phi[s]);
            int aff[7]; Q new_ps[7]; double new_rh[7];
            aff[0] = s;
            new_ps[0] = qadd(PhiS[s], qscale(dphi, 0.25));
            new_rh[0] = qnorm2(new_ps[0]);
            for (int d = 0; d < 3; ++d) {
                int sp = nbr_p[s * 3 + d], sm = nbr_m[s * 3 + d];
                aff[1 + 2 * d] = sp;
                new_ps[1 + 2 * d] = qadd(PhiS[sp], qscale(qmul(qconj(U[s * 3 + d]), dphi), 0.125));
                new_rh[1 + 2 * d] = qnorm2(new_ps[1 + 2 * d]);
                aff[2 + 2 * d] = sm;
                new_ps[2 + 2 * d] = qadd(PhiS[sm], qscale(qmul(U[sm * 3 + d], dphi), 0.125));
                new_rh[2 + 2 * d] = qnorm2(new_ps[2 + 2 * d]);
            }
            double d_o = 0.0, d_srho = 0.0;
            for (int k = 0; k < 7; ++k) {
                double d_rk = new_rh[k] - rho[aff[k]];
                d_srho += d_rk;
                double w_k = E.full_volume ? 1.0 : E.win[rel_idx(aff[k], x0, y0, z0)];
                if (w_k != 0.0) d_o += w_k * d_rk;
            }
            double new_o = (d_o == 0.0) ? cur_o : (cur_o + d_o / E.v_w);
            if (!E.in_bounds(new_o, new_rbar)) return 0.0;
            double dW = (d_o == 0.0 || E.W.zero) ? 0.0 : (E.W.eval(new_o) - E.W.eval(cur_o));
            double lp = extra_log_ratio - dW;
            if (lp >= 0.0 || std::log(rng.uniform()) < lp) {
                Phi[s] = phi_new;
                sum_R2 += dr; sum_rho += d_srho;
                for (int k = 0; k < 7; ++k) { PhiS[aff[k]] = new_ps[k]; rho[aff[k]] = new_rh[k]; }
                cur_o = new_o;
                return 1.0;
            }
            return 0.0;
        }
    }

    inline bool try_gauge_change(int s, int d, const Q& u_new, RNG& rng) {
        if (mode != ObsMode::SMEARED1) { U[s * 3 + d] = u_new; return true; }
        const auto& E = ens[cur_ens];
        int sp = nbr_p[s * 3 + d];
        double w0 = E.full_volume ? 1.0 : E.win[rel_idx(s, x0, y0, z0)];
        double w1 = E.full_volume ? 1.0 : E.win[rel_idx(sp, x0, y0, z0)];
        Q du = qsub(u_new, U[s * 3 + d]);
        Q ps0 = qadd(PhiS[s], qscale(qmul(du, Phi[sp]), 0.125));
        Q ps1 = qadd(PhiS[sp], qscale(qmul(qconj(du), Phi[s]), 0.125));
        double rh0 = qnorm2(ps0), rh1 = qnorm2(ps1);
        double dr0 = rh0 - rho[s], dr1 = rh1 - rho[sp];
        double d_o = w0 * dr0 + w1 * dr1;
        if (d_o == 0.0) {
            U[s * 3 + d] = u_new;
            PhiS[s] = ps0; rho[s] = rh0;
            PhiS[sp] = ps1; rho[sp] = rh1;
            sum_rho += (dr0 + dr1);
            return true;
        }
        double new_o = cur_o + d_o / E.v_w;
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

    void sweep_gauge(std::vector<RNG>& rngs, bool overrelax) {
        if (mode == ObsMode::SMEARED1) {
            RNG& rng = rngs[0];
            for (int color = 0; color < 2; ++color) {
                const auto& sites = (color == 0) ? sites_even : sites_odd;
                for (int d = 0; d < 3; ++d) {
                    for (int s : sites) {
                        Q Vst = gauge_staple(s, d);
                        double k = std::sqrt(qnorm2(Vst));
                        if (k < 1e-15) continue;
                        Q Vh = qscale(Vst, 1.0 / k);
                        if (overrelax) {
                            ++g_or_prop;
                            if (try_gauge_change(s, d, qmul(Vh, qmul(qconj(U[s * 3 + d]), Vh)), rng)) ++g_or_acc;
                        } else {
                            ++g_prop;
                            if (try_gauge_change(s, d, qmul(kp_su2(k, rng), Vh), rng)) ++g_acc;
                        }
                    }
                }
            }
            return;
        }
        int nthr = (int)rngs.size();
        for (int color = 0; color < 2; ++color) {
            const auto& sites = (color == 0) ? sites_even : sites_odd;
            int n = (int)sites.size();
            for (int d = 0; d < 3; ++d) {
                #pragma omp parallel for schedule(static) if(nthr > 1)
                for (int i = 0; i < n; ++i) {
                    int tid = 0;
                    #ifdef _OPENMP
                    if (nthr > 1) tid = omp_get_thread_num();
                    #endif
                    RNG& rng = rngs[tid];
                    int s = sites[i];
                    Q Vst = gauge_staple(s, d);
                    double k = std::sqrt(qnorm2(Vst));
                    if (k < 1e-15) continue;
                    Q Vh = qscale(Vst, 1.0 / k);
                    U[s * 3 + d] = overrelax ? qmul(Vh, qmul(qconj(U[s * 3 + d]), Vh))
                                             : qmul(kp_su2(k, rng), Vh);
                }
            }
        }
        if (overrelax) { g_or_prop += 3 * V; g_or_acc += 3 * V; }
        else { g_prop += 3 * V; g_acc += 3 * V; }
    }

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
                double old_r2 = qnorm2(Phi[s]), new_r2 = qnorm2(pnew);
                double lq = -beta_R * ((new_r2 - r0sq) * (new_r2 - r0sq) - (old_r2 - r0sq) * (old_r2 - r0sq));
                ++h_prop;
                h_acc += (uint64_t)try_higgs_change(s, pnew, lq, rng);
            }
        }
    }

    void sweep_higgs_or(RNG& rng) {
        double a = 1.0 - 2.0 * beta_R;
        for (int color = 0; color < 2; ++color) {
            const auto& sites = (color == 0) ? sites_even : sites_odd;
            for (int s : sites) {
                Q F = higgs_force(s);
                double fn = std::sqrt(qnorm2(F));
                if (fn < 1e-14) {
                    ++h_or_prop;
                    h_or_acc += (uint64_t)try_higgs_change(s, qscale(Phi[s], -1.0), 0.0, rng);
                    continue;
                }
                Q fh = qscale(F, 1.0 / fn);
                double X = qdot(Phi[s], fh);
                Q Y = qsub(Phi[s], qscale(fh, X));
                double Y2 = qnorm2(Y);
                ++h_or_prop;
                double ay = try_higgs_change(s, qsub(qscale(fh, X), Y), 0.0, rng);
                h_or_acc += (uint64_t)ay;
                if (ay > 0.5) Y = qscale(Y, -1.0);

                double c2 = a + 2.0 * beta_R * Y2;
                double Xnew = X, log_jac = 0.0;
                if (beta_R <= 1e-14) {
                    Xnew = fn / c2 - X;
                } else {
                    double pc = X, qc = X * X + c2 / beta_R, rc = X * X * X + (c2 * X - fn) / beta_R;
                    double p3 = pc / 3.0;
                    double A = qc - pc * p3;
                    double B = (2.0 * pc * pc * pc - 9.0 * pc * qc + 27.0 * rc) / 27.0;
                    double disc = 0.25 * B * B + (A * A * A) / 27.0;
                    if (disc > 0.0) {
                        double sd = std::sqrt(disc);
                        Xnew = std::cbrt(-0.5 * B + sd) + std::cbrt(-0.5 * B - sd) - p3;
                    } else {
                        double xg = fn / (c2 + 2.0 * beta_R * X * X) - X;
                        double v0 = ((beta_R * X * X + c2) * X * X - fn * X);
                        for (int it = 0; it < 8; ++it) {
                            double fx = ((beta_R * xg * xg + c2) * xg * xg - fn * xg) - v0;
                            double dfx = (4.0 * beta_R * xg * xg + 2.0 * c2) * xg - fn;
                            if (std::abs(dfx) < 1e-15) break;
                            xg -= fx / dfx;
                        }
                        Xnew = xg;
                    }
                    double dVo = std::abs(-fn + 2.0 * c2 * X + 4.0 * beta_R * X * X * X);
                    double dVn = std::abs(-fn + 2.0 * c2 * Xnew + 4.0 * beta_R * Xnew * Xnew * Xnew);
                    if (dVn < 1e-15) continue;
                    double dV = ((beta_R * Xnew * Xnew + c2) * Xnew * Xnew - fn * Xnew)
                              - ((beta_R * X * X + c2) * X * X - fn * X);
                    log_jac = std::log(dVo / dVn) - dV;
                }
                ++h_or_prop;
                h_or_acc += (uint64_t)try_higgs_change(s, qadd(qscale(fh, Xnew), Y), log_jac, rng);
            }
        }
    }

    bool try_swap(int j, RNG& rng) {
        if (j < 0 || j >= (int)ens.size() || j == cur_ens) return false;
        ++sw_prop;
        double rbar = sum_R2 / V;
        double oj = compute_ens_obs(j, x0, y0, z0);
        if (!ens[j].in_bounds(oj, rbar)) return false;
        double dW = ens[j].weight(oj) - ens[cur_ens].weight(cur_o);
        if (dW <= 0.0 || std::log(rng.uniform()) < -dW) {
            cur_ens = j; cur_o = oj; ++sw_acc; return true;
        }
        return false;
    }

    bool try_shift(bool global, RNG& rng) {
        if (mode == ObsMode::LOWK) return false;
        ++sh_prop;
        int nx = x0, ny = y0, nz = z0;
        if (global) { nx = (int)rng.randint(L); ny = (int)rng.randint(L); nz = (int)rng.randint(L); }
        else {
            int dir = (int)rng.randint(6);
            if (dir == 0) nx = (nx + 1) % L;
            else if (dir == 1) nx = (nx + L - 1) % L;
            else if (dir == 2) ny = (ny + 1) % L;
            else if (dir == 3) ny = (ny + L - 1) % L;
            else if (dir == 4) nz = (nz + 1) % L;
            else nz = (nz + L - 1) % L;
        }
        if (ens[cur_ens].full_volume) { x0 = nx; y0 = ny; z0 = nz; ++sh_acc; return true; }
        double no = compute_ens_obs(cur_ens, nx, ny, nz);
        double rbar = sum_R2 / V;
        if (!ens[cur_ens].in_bounds(no, rbar)) return false;
        double dW = ens[cur_ens].W.zero ? 0.0 : (ens[cur_ens].W.eval(no) - ens[cur_ens].W.eval(cur_o));
        if (dW <= 0.0 || std::log(rng.uniform()) < -dW) {
            x0 = nx; y0 = ny; z0 = nz; cur_o = no; ++sh_acc; return true;
        }
        return false;
    }

    int multiplicity() const {
        double rbar = sum_R2 / V;
        int m = 0;
        for (int j = 0; j < (int)ens.size(); ++j) {
            double oj = (j == cur_ens) ? cur_o : compute_ens_obs(j, x0, y0, z0);
            if (ens[j].in_bounds(oj, rbar)) ++m;
        }
        return m;
    }

    void save_rho_slice(const std::string& path, int n_smooth = 4) const {
        // Apply gauge-covariant smoothing (2205.07238 Eq. smoothing) on a copy for clean bubble viz
        std::vector<Q> P = Phi;
        std::vector<Q> P2(V);
        for (int it = 0; it < n_smooth; ++it) {
            for (int s = 0; s < V; ++s) {
                Q acc = qscale(P[s], 0.25);
                for (int d = 0; d < 3; ++d) {
                    int sp = nbr_p[s * 3 + d], sm = nbr_m[s * 3 + d];
                    acc = qadd(acc, qscale(qmul(U[s * 3 + d], P[sp]), 0.125));
                    acc = qadd(acc, qscale(qmul(qconj(U[sm * 3 + d]), P[sm]), 0.125));
                }
                P2[s] = acc;
            }
            P.swap(P2);
        }
        // Center on maximum of smoothed |P|^2
        int bmax = 0; double rmax = -1.0;
        std::vector<double> rs(V);
        for (int s = 0; s < V; ++s) { rs[s] = qnorm2(P[s]); if (rs[s] > rmax) { rmax = rs[s]; bmax = s; } }
        int bx = cx[bmax], by = cy[bmax], bz = cz[bmax];
        // Radial profile bins + central z=bz slice
        std::ofstream ofs(path);
        ofs << "# L=" << L << " n_smooth=" << n_smooth << " center=(" << bx << "," << by << "," << bz << ") rmax=" << rmax << "\n";
        ofs << "# SLICE_XY\n" << std::setprecision(6);
        for (int dy = 0; dy < L; ++dy) {
            int y = (by + dy + L / 2) % L;
            for (int dx = 0; dx < L; ++dx) {
                int x = (bx + dx + L / 2) % L;
                ofs << (dx ? " " : "") << rs[(bz * L + y) * L + x];
            }
            ofs << "\n";
        }
        ofs << "# RADIAL_PROFILE r_bin count mean_rho\n";
        int nr = L / 2;
        std::vector<double> rsum(nr, 0.0); std::vector<int> rcnt(nr, 0);
        for (int s = 0; s < V; ++s) {
            int dx = cx[s] - bx; if (dx > L / 2) dx -= L; if (dx < -L / 2) dx += L;
            int dy = cy[s] - by; if (dy > L / 2) dy -= L; if (dy < -L / 2) dy += L;
            int dz = cz[s] - bz; if (dz > L / 2) dz -= L; if (dz < -L / 2) dz += L;
            int rb = (int)std::sqrt((double)(dx * dx + dy * dy + dz * dz));
            if (rb < nr) { rsum[rb] += rs[s]; rcnt[rb]++; }
        }
        for (int k = 0; k < nr; ++k) if (rcnt[k] > 0) ofs << k << " " << rcnt[k] << " " << rsum[k] / rcnt[k] << "\n";
    }
};

static ObsMode parse_mode(const std::string& s) {
    if (s == "raw") return ObsMode::RAW;
    if (s == "smeared1") return ObsMode::SMEARED1;
    if (s == "lowk") return ObsMode::LOWK;
    throw std::runtime_error("Unknown mode: " + s);
}

// Fast exact separable 3D DFT calculator for O_j(U,Phi; x0) across all x0 in Z_L^3,
// yielding exact N_cov(U,Phi) and log G_eff(U,Phi) for unbiased canonical reweighting.
struct CoverageCalc {
    int L = 0, V = 0, Lh = 0;
    std::vector<double> cos_mat, sin_mat; // L x L
    std::vector<std::vector<double>> w_hat_re, w_hat_im; // per local ensemble: size L*L*Lh, scaled by 1/(V*v_w)
    std::vector<bool> is_full;
    // Scratch buffers
    std::vector<double> a_re, a_im, b_re, b_im, r_re, r_im, g_re, g_im;
    std::vector<double> obs_buf;

    void init(int L_, const std::vector<SubEnsemble>& ens) {
        L = L_; V = L * L * L; Lh = L / 2 + 1;
        cos_mat.resize(L * L); sin_mat.resize(L * L);
        for (int k = 0; k < L; ++k) {
            for (int x = 0; x < L; ++x) {
                double ang = 2.0 * PI * k * x / L;
                cos_mat[k * L + x] = std::cos(ang);
                sin_mat[k * L + x] = std::sin(ang);
            }
        }
        int sz = L * L * Lh;
        a_re.assign(sz, 0.0); a_im.assign(sz, 0.0);
        b_re.assign(sz, 0.0); b_im.assign(sz, 0.0);
        r_re.assign(sz, 0.0); r_im.assign(sz, 0.0);
        g_re.assign(sz, 0.0); g_im.assign(sz, 0.0);
        obs_buf.assign(V, 0.0);

        int M = (int)ens.size();
        w_hat_re.assign(M, {});
        w_hat_im.assign(M, {});
        is_full.assign(M, false);
        for (int j = 0; j < M; ++j) {
            is_full[j] = ens[j].full_volume;
            if (!is_full[j]) {
                fwd_r2c(ens[j].win, w_hat_re[j], w_hat_im[j]);
                double inv = 1.0 / ((double)V * ens[j].v_w);
                for (int idx = 0; idx < sz; ++idx) {
                    w_hat_re[j][idx] *= inv;
                    w_hat_im[j][idx] *= -inv; // conjugate for cross-correlation sum_d w(d) rho(x0 + d)
                }
            }
        }
    }

    void fwd_r2c(const std::vector<double>& in, std::vector<double>& out_re, std::vector<double>& out_im) {
        int sz = L * L * Lh;
        out_re.assign(sz, 0.0); out_im.assign(sz, 0.0);
        // Pass 1: x -> kx (0..Lh-1)
        for (int z = 0; z < L; ++z) {
            for (int y = 0; y < L; ++y) {
                const double* src = &in[(z * L + y) * L];
                double* dre = &a_re[(z * L + y) * Lh];
                double* dim = &a_im[(z * L + y) * Lh];
                for (int kx = 0; kx < Lh; ++kx) {
                    const double* cm = &cos_mat[kx * L];
                    const double* sm = &sin_mat[kx * L];
                    double sr = 0.0, si = 0.0;
                    for (int x = 0; x < L; ++x) {
                        sr += src[x] * cm[x];
                        si -= src[x] * sm[x];
                    }
                    dre[kx] = sr; dim[kx] = si;
                }
            }
        }
        // Pass 2: y -> ky (0..L-1)
        for (int z = 0; z < L; ++z) {
            for (int ky = 0; ky < L; ++ky) {
                const double* cm = &cos_mat[ky * L];
                const double* sm = &sin_mat[ky * L];
                double* dre = &b_re[(z * L + ky) * Lh];
                double* dim = &b_im[(z * L + ky) * Lh];
                std::fill(dre, dre + Lh, 0.0);
                std::fill(dim, dim + Lh, 0.0);
                for (int y = 0; y < L; ++y) {
                    double c = cm[y], s = sm[y];
                    const double* sre = &a_re[(z * L + y) * Lh];
                    const double* sim = &a_im[(z * L + y) * Lh];
                    for (int kx = 0; kx < Lh; ++kx) {
                        dre[kx] += sre[kx] * c + sim[kx] * s;
                        dim[kx] += sim[kx] * c - sre[kx] * s;
                    }
                }
            }
        }
        // Pass 3: z -> kz (0..L-1)
        for (int kz = 0; kz < L; ++kz) {
            const double* cm = &cos_mat[kz * L];
            const double* sm = &sin_mat[kz * L];
            for (int ky = 0; ky < L; ++ky) {
                double* dre = &out_re[(kz * L + ky) * Lh];
                double* dim = &out_im[(kz * L + ky) * Lh];
                std::fill(dre, dre + Lh, 0.0);
                std::fill(dim, dim + Lh, 0.0);
                for (int z = 0; z < L; ++z) {
                    double c = cm[z], s = sm[z];
                    const double* sre = &b_re[(z * L + ky) * Lh];
                    const double* sim = &b_im[(z * L + ky) * Lh];
                    for (int kx = 0; kx < Lh; ++kx) {
                        dre[kx] += sre[kx] * c + sim[kx] * s;
                        dim[kx] += sim[kx] * c - sre[kx] * s;
                    }
                }
            }
        }
    }

    void inv_c2r(const std::vector<double>& in_re, const std::vector<double>& in_im, std::vector<double>& out) {
        // Pass 1: kz -> z (+i)
        for (int z = 0; z < L; ++z) {
            const double* cm = &cos_mat[z * L];
            const double* sm = &sin_mat[z * L];
            for (int ky = 0; ky < L; ++ky) {
                double* dre = &b_re[(z * L + ky) * Lh];
                double* dim = &b_im[(z * L + ky) * Lh];
                std::fill(dre, dre + Lh, 0.0);
                std::fill(dim, dim + Lh, 0.0);
                for (int kz = 0; kz < L; ++kz) {
                    double c = cm[kz], s = sm[kz];
                    const double* sre = &in_re[(kz * L + ky) * Lh];
                    const double* sim = &in_im[(kz * L + ky) * Lh];
                    for (int kx = 0; kx < Lh; ++kx) {
                        dre[kx] += sre[kx] * c - sim[kx] * s;
                        dim[kx] += sim[kx] * c + sre[kx] * s;
                    }
                }
            }
        }
        // Pass 2: ky -> y (+i)
        for (int z = 0; z < L; ++z) {
            for (int y = 0; y < L; ++y) {
                const double* cm = &cos_mat[y * L];
                const double* sm = &sin_mat[y * L];
                double* dre = &a_re[(z * L + y) * Lh];
                double* dim = &a_im[(z * L + y) * Lh];
                std::fill(dre, dre + Lh, 0.0);
                std::fill(dim, dim + Lh, 0.0);
                for (int ky = 0; ky < L; ++ky) {
                    double c = cm[ky], s = sm[ky];
                    const double* sre = &b_re[(z * L + ky) * Lh];
                    const double* sim = &b_im[(z * L + ky) * Lh];
                    for (int kx = 0; kx < Lh; ++kx) {
                        dre[kx] += sre[kx] * c - sim[kx] * s;
                        dim[kx] += sim[kx] * c + sre[kx] * s;
                    }
                }
            }
        }
        // Pass 3: kx -> x (Hermitian symmetry)
        int kx_hi = (L % 2 == 0) ? (L / 2 - 1) : (L / 2);
        bool even_L = (L % 2 == 0);
        for (int z = 0; z < L; ++z) {
            for (int y = 0; y < L; ++y) {
                const double* sre = &a_re[(z * L + y) * Lh];
                const double* sim = &a_im[(z * L + y) * Lh];
                double* dst = &out[(z * L + y) * L];
                double dc = sre[0];
                double nyq = even_L ? sre[L / 2] : 0.0;
                for (int x = 0; x < L; ++x) {
                    const double* cm = &cos_mat[x * L];
                    const double* sm = &sin_mat[x * L];
                    double acc = 0.0;
                    for (int kx = 1; kx <= kx_hi; ++kx) {
                        acc += sre[kx] * cm[kx] - sim[kx] * sm[kx];
                    }
                    double v = dc + 2.0 * acc;
                    if (even_L) v += (x & 1) ? -nyq : nyq;
                    dst[x] = v;
                }
            }
        }
    }

    // Compute exact N_cov(U,Phi) and log G_eff(U,Phi) for ensemble list `ens`.
    void compute(const Lattice& lat, const std::vector<SubEnsemble>& ens, int& ncov_out, double& log_geff_out) {
        double rbar = lat.sum_R2 / lat.V;
        int M = (int)ens.size();
        bool need_fft = false;
        for (int j = 0; j < M; ++j) {
            if (!ens[j].full_volume && rbar >= ens[j].rbar_lo && rbar <= ens[j].rbar_hi) {
                need_fft = true; break;
            }
        }
        int sz = L * L * Lh;
        if (need_fft) fwd_r2c(lat.rho, r_re, r_im);

        std::vector<uint8_t> covered(V, 0);
        // Track per-site (or global) log-sum-exp of -W_j(O_j(s)) - eta_j
        // Store two passes cleanly via per-ensemble obs arrays for active local ensembles
        std::vector<std::vector<double>> obs_local(M);
        double max_lw = -std::numeric_limits<double>::infinity();
        for (int j = 0; j < M; ++j) {
            const auto& E = ens[j];
            if (rbar < E.rbar_lo || rbar > E.rbar_hi) continue;
            if (E.full_volume) {
                double oj = (lat.mode == ObsMode::LOWK) ? lat.cur_lowk() : (lat.sum_rho / lat.V);
                if (E.in_bounds(oj, rbar)) {
                    double lw = -E.weight(oj);
                    if (lw > max_lw) max_lw = lw;
                    std::fill(covered.begin(), covered.end(), (uint8_t)1);
                }
            } else {
                const auto& wre = w_hat_re[j];
                const auto& wim = w_hat_im[j];
                for (int idx = 0; idx < sz; ++idx) {
                    g_re[idx] = r_re[idx] * wre[idx] - r_im[idx] * wim[idx];
                    g_im[idx] = r_re[idx] * wim[idx] + r_im[idx] * wre[idx];
                }
                obs_local[j].resize(V);
                inv_c2r(g_re, g_im, obs_local[j]);
                const auto& ob = obs_local[j];
                for (int s = 0; s < V; ++s) {
                    if (ob[s] >= E.o_lo && ob[s] <= E.o_hi) {
                        covered[s] = 1;
                        double lw = -E.weight(ob[s]);
                        if (lw > max_lw) max_lw = lw;
                    }
                }
            }
        }
        int nc = 0;
        for (int s = 0; s < V; ++s) nc += covered[s];
        ncov_out = nc;
        if (nc == 0 || !std::isfinite(max_lw)) {
            log_geff_out = -std::numeric_limits<double>::infinity();
            return;
        }
        double sum_exp = 0.0;
        for (int j = 0; j < M; ++j) {
            const auto& E = ens[j];
            if (rbar < E.rbar_lo || rbar > E.rbar_hi) continue;
            if (E.full_volume) {
                double oj = (lat.mode == ObsMode::LOWK) ? lat.cur_lowk() : (lat.sum_rho / lat.V);
                if (E.in_bounds(oj, rbar)) {
                    sum_exp += (double)V * std::exp(-E.weight(oj) - max_lw);
                }
            } else {
                const auto& ob = obs_local[j];
                for (int s = 0; s < V; ++s) {
                    if (ob[s] >= E.o_lo && ob[s] <= E.o_hi) {
                        sum_exp += std::exp(-E.weight(ob[s]) - max_lw);
                    }
                }
            }
        }
        log_geff_out = max_lw + std::log(sum_exp);
    }
};

// Config line format:
//   full_vol(0/1) r_in r_out o_lo o_hi rbar_lo rbar_hi w_file(or "none") eta n_bins w_lo w_hi
// (last 3 optional, defaults 40 o_lo o_hi)
static void load_eecfg(Lattice& lat, const std::string& path, bool reset_weights) {
    std::ifstream ifs(path);
    if (!ifs) throw std::runtime_error("Cannot open eecfg: " + path);
    lat.ens.clear();
    std::string line;
    while (std::getline(ifs, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        SubEnsemble E;
        int fv; std::string wf;
        if (!(iss >> fv >> E.r_in >> E.r_out >> E.o_lo >> E.o_hi >> E.rbar_lo >> E.rbar_hi >> wf >> E.eta))
            throw std::runtime_error("Bad eecfg line: " + line);
        E.full_volume = (fv != 0);
        if (!(iss >> E.n_bins >> E.w_lo >> E.w_hi)) {
            E.n_bins = 40;
            E.w_lo = (E.o_lo > -1e20) ? E.o_lo : 2.0;
            E.w_hi = (E.o_hi <  1e20) ? E.o_hi : 20.0;
        }
        E.build_window(lat.L);
        if (!reset_weights && wf != "none") {
            E.W = WeightTable::from_file(wf);
        } else {
            E.W.init_zero(E.w_lo, E.w_hi, E.n_bins);
        }
        E.save_w_path = (wf != "none") ? wf : "";
        lat.ens.push_back(std::move(E));
    }
    if (lat.ens.empty()) throw std::runtime_error("Empty eecfg");
}

static void save_eecfg(const Lattice& lat, const std::string& path) {
    std::ofstream ofs(path);
    ofs << std::setprecision(10);
    ofs << "# full_vol r_in r_out o_lo o_hi rbar_lo rbar_hi w_file eta n_bins w_lo w_hi\n";
    for (size_t i = 0; i < lat.ens.size(); ++i) {
        const auto& E = lat.ens[i];
        std::string wf = E.save_w_path.empty() ? "none" : E.save_w_path;
        if (!E.save_w_path.empty()) E.W.save(E.save_w_path);
        ofs << (E.full_volume ? 1 : 0) << " " << E.r_in << " " << E.r_out << " "
            << E.o_lo << " " << E.o_hi << " " << E.rbar_lo << " " << E.rbar_hi << " "
            << wf << " " << E.eta << " " << E.n_bins << " " << E.w_lo << " " << E.w_hi << "\n";
    }
}

int main(int argc, char** argv) {
    int L = 16;
    double beta_G = 8.0, beta_H = 0.3450806, beta_R = 0.0002724;
    std::string mode_s = "raw", task = "ee_run", ee_cfg = "", aux_eecfg = "", out_path = "", out_cfg = "", snap_path = "";
    int n_therm = 400, n_sweeps = 10000, n_meas = 1, n_or = 1, n_higgs = 1, n_shifts = 4, n_swaps = 2;
    int threads = 1, n_wl_stages = 0, n_ref_iters = 4, ref_sweeps = 4000, passive_every = 0, cov_every = 0, init_ens = 0, pg_therm = 0;
    double wl_f0 = 0.2, init_r = 1.72, seed_bub_r = -1.0, ref_damp = 0.7;
    double rt_lo = 3.2, rt_hi = 10.0; // thresholds on rbar (or M = V*(rbar-rho_S)) for quick RT stats
    double rho_S = 2.90, M_lo = 0.0, M_hi = 1e9;
    bool use_M_rt = false, reset_w = false, snap_at_crit = false, joint_only = false, init_r_set = false;
    double crit_lo = 0.0, crit_hi = 0.0;
    uint64_t seed = 42;
    int n_smooth_snap = 5;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto nx = [&]() { if (i + 1 >= argc) throw std::runtime_error("Missing " + a); return std::string(argv[++i]); };
        if (a == "--L") L = std::stoi(nx());
        else if (a == "--betaG") beta_G = std::stod(nx());
        else if (a == "--betaH") beta_H = std::stod(nx());
        else if (a == "--betaR") beta_R = std::stod(nx());
        else if (a == "--mode") mode_s = nx();
        else if (a == "--task") task = nx();
        else if (a == "--eecfg") ee_cfg = nx();
        else if (a == "--auxeecfg") aux_eecfg = nx();
        else if (a == "--covevery") cov_every = std::stoi(nx());
        else if (a == "--outcfg") out_cfg = nx();
        else if (a == "--out") out_path = nx();
        else if (a == "--snap") snap_path = nx();
        else if (a == "--nsmooth") n_smooth_snap = std::stoi(nx());
        else if (a == "--therm") n_therm = std::stoi(nx());
        else if (a == "--sweeps") n_sweeps = std::stoi(nx());
        else if (a == "--meas") n_meas = std::stoi(nx());
        else if (a == "--nor") n_or = std::stoi(nx());
        else if (a == "--nhiggs") n_higgs = std::stoi(nx());
        else if (a == "--nshifts") n_shifts = std::stoi(nx());
        else if (a == "--nswaps") n_swaps = std::stoi(nx());
        else if (a == "--threads") threads = std::stoi(nx());
        else if (a == "--wlstages") n_wl_stages = std::stoi(nx());
        else if (a == "--wlf0") wl_f0 = std::stod(nx());
        else if (a == "--refiters") n_ref_iters = std::stoi(nx());
        else if (a == "--refsw") ref_sweeps = std::stoi(nx());
        else if (a == "--refdamp") ref_damp = std::stod(nx());
        else if (a == "--initr") { init_r = std::stod(nx()); init_r_set = true; }
        else if (a == "--seedbub") seed_bub_r = std::stod(nx());
        else if (a == "--passive") passive_every = std::stoi(nx());
        else if (a == "--rtlo") rt_lo = std::stod(nx());
        else if (a == "--rthi") rt_hi = std::stod(nx());
        else if (a == "--rhoS") rho_S = std::stod(nx());
        else if (a == "--Mlo") { M_lo = std::stod(nx()); use_M_rt = true; }
        else if (a == "--Mhi") { M_hi = std::stod(nx()); use_M_rt = true; }
        else if (a == "--resetw") reset_w = true;
        else if (a == "--jointonly") joint_only = true;
        else if (a == "--critlo") { crit_lo = std::stod(nx()); snap_at_crit = true; }
        else if (a == "--crithi") crit_hi = std::stod(nx());
        else if (a == "--initens") init_ens = std::stoi(nx());
        else if (a == "--pgtherm") pg_therm = std::stoi(nx());
        else if (a == "--seed") seed = std::stoull(nx());
        else throw std::runtime_error("Unknown arg: " + a);
    }

    #ifdef _OPENMP
    omp_set_num_threads(threads);
    #endif
    std::vector<RNG> rngs;
    for (int t = 0; t < std::max(1, threads); ++t) rngs.emplace_back(seed + 1000003ULL * (t + 1));

    ObsMode mode = parse_mode(mode_s);
    Lattice lat(L, beta_G, beta_H, beta_R, mode);
    load_eecfg(lat, ee_cfg, reset_w);

    std::vector<SubEnsemble> cov_ens_aux;
    const std::vector<SubEnsemble>* cov_ens_ptr = &lat.ens;
    if (!aux_eecfg.empty()) {
        Lattice tmp_lat(L, beta_G, beta_H, beta_R, mode);
        load_eecfg(tmp_lat, aux_eecfg, false);
        cov_ens_aux = std::move(tmp_lat.ens);
        cov_ens_ptr = &cov_ens_aux;
    }
    CoverageCalc cov_calc;
    if (cov_every > 0 || task == "cov_unit") cov_calc.init(L, *cov_ens_ptr);

    if (task == "cov_unit") {
        if (seed_bub_r > 0.0) {
            lat.init_seed_bubble(seed_bub_r, init_r, 4.1, L / 2, L / 2, L / 2);
            for (int s = 0; s < lat.V; ++s) {
                lat.Phi[s].a0 += 0.35 * rngs[0].normal();
                lat.Phi[s].a1 += 0.35 * rngs[0].normal();
                lat.Phi[s].a2 += 0.35 * rngs[0].normal();
                lat.Phi[s].a3 += 0.35 * rngs[0].normal();
            }
            lat.recompute_observables();
        } else {
            lat.init_hot(rngs[0], init_r_set ? init_r : 1.2);
        }
        // Verify FFT window observables, N_cov, and log_Geff against brute-force direct evaluation
        int ncov_fft = 0; double lgeff_fft = 0.0;
        auto t0 = std::chrono::steady_clock::now();
        cov_calc.compute(lat, *cov_ens_ptr, ncov_fft, lgeff_fft);
        double dt_ms = 1000.0 * std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

        double rbar = lat.sum_R2 / lat.V;
        int ncov_dir = 0;
        double max_lw = -std::numeric_limits<double>::infinity();
        const auto& Elist = *cov_ens_ptr;
        int M = (int)Elist.size();
        std::vector<double> all_lw;
        for (int oz = 0; oz < L; ++oz)
            for (int oy = 0; oy < L; ++oy)
                for (int ox = 0; ox < L; ++ox) {
                    bool cov = false;
                    for (int j = 0; j < M; ++j) {
                        double oj = Elist[j].full_volume
                            ? ((mode == ObsMode::LOWK) ? lat.cur_lowk() : lat.sum_rho / lat.V)
                            : 0.0;
                        if (!Elist[j].full_volume) {
                            double acc = 0.0;
                            for (size_t k = 0; k < Elist[j].nz_rel.size(); ++k) {
                                int r = Elist[j].nz_rel[k];
                                int dx = r % L, t = r / L, dy = t % L, dz = t / L;
                                int x = ox + dx; if (x >= L) x -= L;
                                int y = oy + dy; if (y >= L) y -= L;
                                int z = oz + dz; if (z >= L) z -= L;
                                acc += Elist[j].nz_w[k] * lat.rho[(z * L + y) * L + x];
                            }
                            oj = acc / Elist[j].v_w;
                        }
                        if (Elist[j].in_bounds(oj, rbar)) {
                            cov = true;
                            double lw = -Elist[j].weight(oj);
                            if (lw > max_lw) max_lw = lw;
                            all_lw.push_back(lw);
                        }
                    }
                    if (cov) ++ncov_dir;
                }
        double sum_e = 0.0;
        for (double lw : all_lw) sum_e += std::exp(lw - max_lw);
        double lgeff_dir = (ncov_dir > 0) ? (max_lw + std::log(sum_e)) : -std::numeric_limits<double>::infinity();
        std::cout << std::setprecision(15)
                  << "COV_UNIT L=" << L << " ncov_fft=" << ncov_fft << " ncov_dir=" << ncov_dir
                  << " lgeff_fft=" << lgeff_fft << " lgeff_dir=" << lgeff_dir
                  << " err_lgeff=" << std::abs(lgeff_fft - lgeff_dir)
                  << " fft_ms=" << std::setprecision(3) << dt_ms << "\n";
        bool ok_lg = (ncov_dir == 0) ? (!std::isfinite(lgeff_fft) && lgeff_fft < 0)
                                     : (std::abs(lgeff_fft - lgeff_dir) < 1e-10);
        return (ncov_fft == ncov_dir && ok_lg) ? 0 : 1;
    }

    auto do_sweep = [&]() {
        lat.sweep_gauge(rngs, false);
        for (int k = 0; k < n_or; ++k) lat.sweep_gauge(rngs, true);
        for (int k = 0; k < n_higgs; ++k) {
            lat.sweep_higgs_hb(rngs[0]);
            lat.sweep_higgs_or(rngs[0]);
        }
    };
    auto do_ee_moves = [&]() {
        for (int k = 0; k < n_shifts; ++k) lat.try_shift(false, rngs[0]);
        lat.try_shift(true, rngs[0]);
        if (lat.ens.size() > 1) {
            for (int k = 0; k < n_swaps; ++k) {
                int j = lat.cur_ens + (rngs[0].uniform() < 0.5 ? -1 : 1);
                lat.try_swap(j, rngs[0]);
            }
        }
    };

    // Initialize inside ensemble 0 bounds (optionally with a seed bubble!)
    auto init_in_bounds = [&](int target_ens) {
        lat.cur_ens = target_ens;
        if (seed_bub_r > 0.0) lat.init_seed_bubble(seed_bub_r, init_r, 4.1, L / 2, L / 2, L / 2);
        else {
            lat.init_cold(pg_therm > 0 ? 0.0 : init_r);
            if (pg_therm > 0) {
                double save_bh = lat.beta_H; lat.beta_H = 0.0;
                for (int k = 0; k < pg_therm; ++k) { lat.sweep_gauge(rngs, false); lat.sweep_gauge(rngs, true); }
                lat.beta_H = save_bh;
                // Re-seed Phi uniformly to init_r keeping thermalized U!
                for (int s = 0; s < lat.V; ++s) lat.Phi[s] = {init_r, 0.0, 0.0, 0.0};
                lat.recompute_observables();
            }
        }
        if (!lat.ens[target_ens].in_bounds(lat.cur_o, lat.sum_R2 / lat.V)) {
            double saved_lo = lat.ens[target_ens].o_lo, saved_hi = lat.ens[target_ens].o_hi;
            double saved_rlo = lat.ens[target_ens].rbar_lo, saved_rhi = lat.ens[target_ens].rbar_hi;
            lat.ens[target_ens].o_lo = -1e30; lat.ens[target_ens].o_hi = 1e30;
            lat.ens[target_ens].rbar_lo = -1e30; lat.ens[target_ens].rbar_hi = 1e30;
            for (int k = 0; k < 400; ++k) {
                do_sweep();
                if (lat.sum_R2 / lat.V >= saved_rlo && lat.sum_R2 / lat.V <= saved_rhi &&
                    lat.cur_o >= saved_lo && lat.cur_o <= saved_hi) break;
            }
            lat.ens[target_ens].o_lo = saved_lo; lat.ens[target_ens].o_hi = saved_hi;
            lat.ens[target_ens].rbar_lo = saved_rlo; lat.ens[target_ens].rbar_hi = saved_rhi;
        }
    };

    if (task == "ee_build") {
        // Sequential bootstrap: tune each subensemble i independently (fast!), then joint eta+MUCA tuning!
        int M = (int)lat.ens.size();
        auto t0 = std::chrono::steady_clock::now();
        // Stage A: per-ensemble WL + MUCA build with smooth nodes (clamped no-cliff!)
        if (!joint_only) for (int i = 0; i < M; ++i) {
            auto& E = lat.ens[i];
            if (E.save_w_path.empty()) continue;
            // Temporarily isolate ensemble i
            double save_eta = E.eta; E.eta = 0.0;
            E.W.zero = false;
            lat.cur_ens = i;
            // Choose reasonable initial amplitude near midpoint of [w_lo, w_hi]
            if (E.full_volume && mode != ObsMode::LOWK) {
                init_r = std::sqrt(std::clamp(0.5 * (E.w_lo + E.w_hi), 2.5, 18.0));
                seed_bub_r = -1.0;
            } else if (!E.full_volume) {
                init_r = 1.72;
                seed_bub_r = std::max(1.5, E.r_in * 0.7);
            }
            init_in_bounds(i);
            for (int sw = 0; sw < n_therm; ++sw) { do_sweep(); lat.try_shift(false, rngs[0]); }
            double do_b = (E.w_hi - E.w_lo) / E.n_bins;
            // Optional quick WL pass (short, gets coarse slope fast without cliffs)
            if (n_wl_stages > 0) {
                double f = wl_f0;
                int sw_wl = std::max(200, ref_sweeps / 2);
                for (int st = 0; st < n_wl_stages; ++st) {
                    for (int sw = 0; sw < sw_wl; ++sw) {
                        do_sweep();
                        for (int k = 0; k < n_shifts; ++k) lat.try_shift(false, rngs[0]);
                        int b = std::clamp((int)((lat.cur_o - E.w_lo) / do_b), 0, E.n_bins - 1);
                        double frac = std::clamp((lat.cur_o - (E.w_lo + b * do_b)) / do_b, 0.0, 1.0);
                        E.W.vals[b] += f * (1.0 - frac);
                        E.W.vals[b + 1] += f * frac;
                        if (sw % 500 == 0) lat.recompute_observables();
                    }
                    double mn = *std::min_element(E.W.vals.begin(), E.W.vals.end());
                    for (double& v : E.W.vals) v -= mn;
                    E.W.smooth(0.8);
                    f *= 0.5;
                }
            }
            // Damped Berg-Neuhaus histogram refinement
            for (int it = 0; it < n_ref_iters; ++it) {
                std::vector<uint64_t> hist(E.n_bins, 0);
                for (int sw = 0; sw < ref_sweeps; ++sw) {
                    do_sweep();
                    for (int k = 0; k < n_shifts; ++k) lat.try_shift(false, rngs[0]);
                    int b = std::clamp((int)((lat.cur_o - E.w_lo) / do_b), 0, E.n_bins - 1);
                    hist[b]++;
                    if (sw % 500 == 0) lat.recompute_observables();
                }
                std::vector<uint64_t> nz;
                for (auto c : hist) if (c > 0) nz.push_back(c);
                double href = 1.0;
                if (!nz.empty()) { std::sort(nz.begin(), nz.end()); href = (double)nz[nz.size() / 2]; }
                std::vector<double> dw_bin(E.n_bins, 0.0);
                for (int b = 0; b < E.n_bins; ++b) {
                    if (hist[b] > 0) dw_bin[b] = std::clamp(std::log((double)hist[b] / href), -1.5, 1.5);
                    else dw_bin[b] = -0.35; // gentle attraction, no cliff!
                }
                for (int k = 0; k <= E.n_bins; ++k) {
                    double dv = (k == 0) ? dw_bin[0] : (k == E.n_bins ? dw_bin[E.n_bins - 1] : 0.5 * (dw_bin[k - 1] + dw_bin[k]));
                    E.W.vals[k] += ref_damp * dv;
                }
                double mn = *std::min_element(E.W.vals.begin(), E.W.vals.end());
                for (double& v : E.W.vals) v -= mn;
                E.W.smooth(1.0);
                std::cout << "  [build ens=" << i << " it=" << it << "] vis=" << nz.size() << "/" << E.n_bins
                          << " hmin=" << *std::min_element(hist.begin(), hist.end())
                          << " hmax=" << *std::max_element(hist.begin(), hist.end())
                          << " Wspan=" << (*std::max_element(E.W.vals.begin(), E.W.vals.end())) << "\n" << std::flush;
            }
            E.eta = save_eta;
            if (!E.save_w_path.empty()) E.W.save(E.save_w_path);
        }
        // Stage B: Joint expanded-ensemble eta + W refinement (only if M > 1)
        if (M > 1) {
            seed_bub_r = -1.0; init_r = 1.72;
            init_in_bounds(0);
            for (int sw = 0; sw < n_therm; ++sw) { do_sweep(); do_ee_moves(); }
            for (int it = 0; it < std::max(2, n_ref_iters); ++it) {
                std::vector<uint64_t> vis(M, 0);
                std::vector<std::vector<uint64_t>> hists(M);
                for (int i = 0; i < M; ++i) hists[i].assign(lat.ens[i].n_bins, 0);
                std::vector<std::vector<double>> dW_fwd(M - 1), dW_bwd(M - 1);
                int jsw = ref_sweeps;
                for (int sw = 0; sw < jsw; ++sw) {
                    do_sweep();
                    do_ee_moves();
                    int ci = lat.cur_ens;
                    vis[ci]++;
                    const auto& E = lat.ens[ci];
                    int b = std::clamp((int)((lat.cur_o - E.w_lo) / ((E.w_hi - E.w_lo) / E.n_bins)), 0, E.n_bins - 1);
                    hists[ci][b]++;
                    double rbar_cur = lat.sum_R2 / lat.V;
                    for (int nb : {ci - 1, ci + 1}) {
                        if (nb < 0 || nb >= M) continue;
                        double oj = lat.compute_ens_obs(nb, lat.x0, lat.y0, lat.z0);
                        if (lat.ens[nb].in_bounds(oj, rbar_cur)) {
                            if (ci < nb) dW_fwd[ci].push_back(E.W.eval(lat.cur_o) - lat.ens[nb].W.eval(oj));
                            else         dW_bwd[nb].push_back(E.W.eval(lat.cur_o) - lat.ens[nb].W.eval(oj));
                        }
                    }
                    if (sw % 500 == 0) lat.recompute_observables();
                }
                auto med_of = [](std::vector<double>& v) {
                    std::sort(v.begin(), v.end());
                    return v[v.size() / 2];
                };
                double vref = 1.0;
                std::vector<uint64_t> vnz;
                for (auto c : vis) if (c > 0) vnz.push_back(c);
                if (!vnz.empty()) { std::sort(vnz.begin(), vnz.end()); vref = (double)vnz[vnz.size() / 2]; }
                // Single-fire per index using median raw (W_i - W_{i+1}) on overlap configs + fraction in overlap
                std::vector<bool> jumped(M, false);
                for (int i = 0; i + 1 < M; ++i) {
                    if (!dW_fwd[i].empty() && vis[i + 1] < 20 && !jumped[i + 1] && vis[i] >= 20) {
                        double med = med_of(dW_fwd[i]);
                        double frac = (double)dW_fwd[i].size() / std::max<uint64_t>(1, vis[i]);
                        double target = lat.ens[i].eta + med + std::clamp(std::log(std::max(frac, 1e-4)), -6.0, 0.0);
                        std::cout << " [jump eta" << (i+1) << "=" << target << " med=" << med << " ov=" << dW_fwd[i].size() << "]";
                        lat.ens[i + 1].eta = target;
                        jumped[i + 1] = true;
                    } else if (!dW_bwd[i].empty() && vis[i] < 20 && !jumped[i] && vis[i + 1] >= 20) {
                        double med = med_of(dW_bwd[i]);
                        double frac = (double)dW_bwd[i].size() / std::max<uint64_t>(1, vis[i + 1]);
                        double target = lat.ens[i + 1].eta + med + std::clamp(std::log(std::max(frac, 1e-4)), -6.0, 0.0);
                        std::cout << " [jump eta" << i << "=" << target << " med=" << med << " ov=" << dW_bwd[i].size() << "]";
                        lat.ens[i].eta = target;
                        jumped[i] = true;
                    }
                }
                for (int i = 0; i < M; ++i) {
                    if (vis[i] >= 20 && !jumped[i]) {
                        double deta = std::clamp(std::log((double)vis[i] / vref), -2.0, 2.0);
                        lat.ens[i].eta += 0.7 * deta;
                    }
                    // Also refine intra-ensemble W_i if well visited
                    if (vis[i] >= (uint64_t)(10 * lat.ens[i].n_bins) && !lat.ens[i].save_w_path.empty()) {
                        auto& E = lat.ens[i];
                        std::vector<uint64_t> nz;
                        for (auto c : hists[i]) if (c > 0) nz.push_back(c);
                        if (!nz.empty()) {
                            std::sort(nz.begin(), nz.end());
                            double href = (double)nz[nz.size() / 2];
                            std::vector<double> dwb(E.n_bins, 0.0);
                            for (int b = 0; b < E.n_bins; ++b)
                                dwb[b] = (hists[i][b] > 0) ? std::clamp(std::log((double)hists[i][b] / href), -1.0, 1.0) : -0.25;
                            for (int k = 0; k <= E.n_bins; ++k) {
                                double dv = (k == 0) ? dwb[0] : (k == E.n_bins ? dwb[E.n_bins - 1] : 0.5 * (dwb[k - 1] + dwb[k]));
                                E.W.vals[k] += 0.5 * dv;
                            }
                            double mn = *std::min_element(E.W.vals.begin(), E.W.vals.end());
                            for (double& v : E.W.vals) v -= mn;
                            E.W.smooth(1.0);
                        }
                    }
                }
                double e0 = lat.ens[0].eta;
                for (int i = 0; i < M; ++i) lat.ens[i].eta -= e0;
                std::cout << "  [joint it=" << it << "] visits=";
                for (int i = 0; i < M; ++i) std::cout << (i ? "," : "") << vis[i];
                std::cout << " eta=";
                for (int i = 0; i < M; ++i) std::cout << (i ? "," : "") << std::fixed << std::setprecision(2) << lat.ens[i].eta;
                std::cout << "\n" << std::flush;
                if (!out_cfg.empty()) save_eecfg(lat, out_cfg);
            }
        }
        double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (!out_cfg.empty()) save_eecfg(lat, out_cfg);
        std::cout << "BUILD_DONE L=" << L << " mode=" << mode_s << " wall_s=" << std::fixed << std::setprecision(2) << wall << "\n";
        return 0;
    }

    if (task == "ee_run") {
        auto t0 = std::chrono::steady_clock::now();
        init_in_bounds(std::clamp(init_ens, 0, (int)lat.ens.size() - 1));
        for (int sw = 0; sw < n_therm; ++sw) { do_sweep(); do_ee_moves(); }
        lat.h_prop = lat.h_acc = lat.h_or_prop = lat.h_or_acc = 0;
        lat.g_prop = lat.g_acc = lat.g_or_prop = lat.g_or_acc = 0;
        lat.sw_prop = lat.sw_acc = lat.sh_prop = lat.sh_acc = 0;

        int M = (int)lat.ens.size();
        std::vector<uint64_t> visits(M, 0);
        // Track exact swap transition matrix & overlap statistics for MBAR
        std::vector<uint64_t> ov_cnt(M * M, 0);
        std::vector<double> ov_acc_sum(M * M, 0.0);
        // Track round trips
        int rt_state = 0; uint64_t rt_up = 0, rt_dn = 0;
        int ens_state = 0; uint64_t ens_up = 0, ens_dn = 0;
        bool snapped = false;

        std::ofstream ofs;
        if (!out_path.empty()) {
            ofs.open(out_path);
            ofs << "sweep,ens,x0,y0,z0,rbar,rho_bar,obs,W_tot,mult";
            if (passive_every > 0) ofs << ",lowk,maxloc";
            if (cov_every > 0) ofs << ",ncov,log_geff";
            ofs << "\n" << std::setprecision(10);
        }

        for (int sw = 1; sw <= n_sweeps; ++sw) {
            do_sweep();
            do_ee_moves();
            if (sw % 500 == 0) lat.recompute_observables();

            int ci = lat.cur_ens;
            visits[ci]++;
            double rb = lat.sum_R2 / lat.V;
            double rt_val = use_M_rt ? (rb - rho_S) * lat.V : lat.cur_o;
            double lo_t = use_M_rt ? M_lo : rt_lo;
            double hi_t = use_M_rt ? M_hi : rt_hi;
            if (rt_val <= lo_t) { if (rt_state == 1) ++rt_dn; rt_state = -1; }
            else if (rt_val >= hi_t) { if (rt_state == -1) ++rt_up; rt_state = 1; }
            if (M > 1) {
                if (ci == 0) { if (ens_state == 1) ++ens_dn; ens_state = -1; }
                else if (ci == M - 1) { if (ens_state == -1) ++ens_up; ens_state = 1; }
            }

            if (snap_at_crit && !snapped && !snap_path.empty() && ci == M - 1 && rb >= crit_lo && rb <= crit_hi) {
                lat.save_rho_slice(snap_path, n_smooth_snap);
                snapped = true;
            }

            if (sw % n_meas == 0) {
                int m = 0;
                double wi = lat.ens[ci].weight(lat.cur_o);
                for (int j = 0; j < M; ++j) {
                    double oj = (j == ci) ? lat.cur_o : lat.compute_ens_obs(j, lat.x0, lat.y0, lat.z0);
                    if (lat.ens[j].in_bounds(oj, rb)) {
                        ++m;
                        if (j != ci) {
                            double dW = lat.ens[j].weight(oj) - wi;
                            ov_cnt[ci * M + j]++;
                            ov_acc_sum[ci * M + j] += std::min(1.0, std::exp(-dW));
                        }
                    }
                }
                if (ofs.is_open()) {
                    ofs << sw << "," << ci << "," << lat.x0 << "," << lat.y0 << "," << lat.z0 << ","
                        << rb << "," << lat.sum_rho / lat.V << "," << lat.cur_o << "," << wi << "," << m;
                    if (passive_every > 0) {
                        if (sw % passive_every == 0) {
                            ofs << "," << lat.passive_lowk() << "," << lat.max_local_rho(3);
                        } else {
                            ofs << ",,";
                        }
                    }
                    if (cov_every > 0) {
                        if (sw % cov_every == 0) {
                            int ncov_v = 0; double lgeff_v = 0.0;
                            cov_calc.compute(lat, *cov_ens_ptr, ncov_v, lgeff_v);
                            ofs << "," << ncov_v << "," << lgeff_v;
                        } else {
                            ofs << ",,";
                        }
                    }
                    ofs << "\n";
                }
            }
        }
        double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        uint64_t rt = std::min(rt_up, rt_dn);
        uint64_t ert = std::min(ens_up, ens_dn);
        std::cout << std::fixed << std::setprecision(4)
                  << "EE_DONE L=" << L << " mode=" << mode_s << " sweeps=" << n_sweeps
                  << " wall_s=" << wall << " ms_per_sw=" << (1000.0 * wall / n_sweeps)
                  << " rt=" << rt << " up=" << rt_up << " dn=" << rt_dn
                  << " ert=" << ert
                  << " acc_sw=" << (double)lat.sw_acc / std::max<uint64_t>(1, lat.sw_prop)
                  << " acc_sh=" << (double)lat.sh_acc / std::max<uint64_t>(1, lat.sh_prop)
                  << " acc_h=" << (double)lat.h_acc / std::max<uint64_t>(1, lat.h_prop)
                  << " acc_g=" << (double)lat.g_acc / std::max<uint64_t>(1, lat.g_prop)
                  << " visits=";
        for (int i = 0; i < M; ++i) std::cout << (i ? "," : "") << visits[i];
        std::cout << " ov=";
        for (int i = 0; i + 1 < M; ++i) {
            double r_f = ov_cnt[i * M + i + 1] ? ov_acc_sum[i * M + i + 1] / ov_cnt[i * M + i + 1] : 0.0;
            double r_b = ov_cnt[(i + 1) * M + i] ? ov_acc_sum[(i + 1) * M + i] / ov_cnt[(i + 1) * M + i] : 0.0;
            std::cout << (i ? ";" : "") << i << "<->" << (i + 1) << ":"
                      << ov_cnt[i * M + i + 1] << "/" << std::setprecision(3) << r_f
                      << "|" << ov_cnt[(i + 1) * M + i] << "/" << r_b;
        }
        std::cout << "\n";
        return 0;
    }

    throw std::runtime_error("Unknown task: " + task);
}
