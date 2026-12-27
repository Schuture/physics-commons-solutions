// Supplementary 2D Thermal Tensorial EPM Diagnostic for PC-003924:
// Exact same Gillespie dynamics & force-balanced Fourier Eshelby propagator as sim_epm2d.cpp,
// adding:
//   1. Simultaneous temporal thermal-avalanche tracking (S_ev, S_area, 4-connected fragments
//      n_comp, largest fragment s_largest, isolated s=1 satellite count n_iso, perim) to test
//      long-range Eshelby fragmentation of thermal avalanches into persistence clusters.
//   2. Truly pooled (zero-averaging-free) chord-tail estimators ell_exp_pool (ell>=2) and
//      ell_exp3_pool (ell>=3) alongside snapshot-averaged ell_exp, ell_pooled, and lc_gav.
//   3. Larger-lattice (L=128) persistence-cluster distributions for finite-size Theorem 2 check.
//
// Usage: sim_epm2d_diag L T n_eq_ev n_orig seed out_ts.csv out_dist.csv out_aval.csv

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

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
    inline double exp1() { return -std::log(std::max(uniform(), 1e-300)); }
};

static void fft1d(std::vector<double>& re, std::vector<double>& im, bool inv) {
    int n = (int)re.size();
    for (int i = 1, j = 0; i < n; ++i) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { std::swap(re[i], re[j]); std::swap(im[i], im[j]); }
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = 2.0 * PI / len * (inv ? 1.0 : -1.0);
        double wlr = std::cos(ang), wli = std::sin(ang);
        for (int i = 0; i < n; i += len) {
            double wr = 1.0, wi = 0.0;
            for (int j = 0; j < len / 2; ++j) {
                double ur = re[i + j], ui = im[i + j];
                double vr = re[i + j + len / 2] * wr - im[i + j + len / 2] * wi;
                double vi = re[i + j + len / 2] * wi + im[i + j + len / 2] * wr;
                re[i + j] = ur + vr; im[i + j] = ui + vi;
                re[i + j + len / 2] = ur - vr; im[i + j + len / 2] = ui - vi;
                double nwr = wr * wlr - wi * wli;
                wi = wr * wli + wi * wlr;
                wr = nwr;
            }
        }
    }
    if (inv) {
        double invn = 1.0 / n;
        for (int i = 0; i < n; ++i) { re[i] *= invn; im[i] *= invn; }
    }
}

static std::vector<double> ifft2d_real(int L, const std::vector<double>& fq) {
    std::vector<double> re(fq), im(L * L, 0.0), rrow(L), irow(L);
    for (int y = 0; y < L; ++y) {
        for (int x = 0; x < L; ++x) { rrow[x] = re[y * L + x]; irow[x] = im[y * L + x]; }
        fft1d(rrow, irow, true);
        for (int x = 0; x < L; ++x) { re[y * L + x] = rrow[x]; im[y * L + x] = irow[x]; }
    }
    for (int x = 0; x < L; ++x) {
        for (int y = 0; y < L; ++y) { rrow[y] = re[y * L + x]; irow[y] = im[y * L + x]; }
        fft1d(rrow, irow, true);
        for (int y = 0; y < L; ++y) { re[y * L + x] = rrow[y]; im[y * L + x] = irow[y]; }
    }
    return re;
}

struct TensorEPM {
    int L, N;
    double T, invT, sigY = 1.0;
    std::vector<double> Gxxxx, Gxyxy, Gxxxy;
    std::vector<double> sxx, sxy, cth, sth, xdist, rate;
    double total_rate = 0.0;
    double x_skip = 1e9;
    int steps_since_xskip = 0;
    int n_unstable = 0;
    RNG rng;

    TensorEPM(int L_, double T_, uint64_t seed)
        : L(L_), N(L_ * L_), T(T_), invT(1.0 / T_), rng(seed) {
        std::vector<double> fq1(N, 0.0), fq2(N, 0.0), fq3(N, 0.0);
        for (int iy = 0; iy < L; ++iy) {
            double qy = (iy <= L / 2) ? (double)iy : (double)(iy - L);
            for (int ix = 0; ix < L; ++ix) {
                double qx = (ix <= L / 2) ? (double)ix : (double)(ix - L);
                double q2 = qx * qx + qy * qy;
                if (q2 == 0.0) continue;
                double q4 = q2 * q2;
                double d = qx * qx - qy * qy;
                fq1[iy * L + ix] = -(d * d) / q4;
                fq2[iy * L + ix] = -(4.0 * qx * qx * qy * qy) / q4;
                fq3[iy * L + ix] = -(2.0 * qx * qy * d) / q4;
            }
        }
        Gxxxx = ifft2d_real(L, fq1);
        Gxyxy = ifft2d_real(L, fq2);
        Gxxxy = ifft2d_real(L, fq3);
        sxx.assign(N, 0.0);
        sxy.assign(N, 0.0);
        cth.resize(N);
        sth.resize(N);
        xdist.resize(N);
        rate.resize(N);
        for (int i = 0; i < N; ++i) {
            double th = rng.uniform() * 2.0 * PI;
            cth[i] = std::cos(th); sth[i] = std::sin(th);
        }
        recompute_all_rates();
    }

    inline double calc_rate(int i) {
        double proj = sxx[i] * cth[i] + sxy[i] * sth[i];
        double x = sigY - std::fabs(proj);
        xdist[i] = x;
        if (x <= 0.0) return 1.0;
        if (x > x_skip) return 0.0;
        double arg = x * std::sqrt(x) * invT;
        return (arg > 700.0) ? 0.0 : std::exp(-arg);
    }

    void update_x_skip() {
        double minE = 1e9;
        for (int i = 0; i < N; ++i) {
            double x = xdist[i];
            if (x <= 0.0) { minE = 0.0; break; }
            double e = x * std::sqrt(x);
            if (e < minE) minE = e;
        }
        x_skip = std::pow(minE + 55.0 * T, 2.0 / 3.0);
        steps_since_xskip = 0;
    }

    void recompute_all_rates() {
        x_skip = 1e9;
        double sum = 0.0;
        int nu = 0;
        for (int i = 0; i < N; ++i) {
            double r = calc_rate(i);
            rate[i] = r;
            sum += r;
            if (xdist[i] <= 0.0) nu++;
        }
        total_rate = sum;
        n_unstable = nu;
        update_x_skip();
    }

    std::pair<int, double> step() {
        if (total_rate <= 1e-300) recompute_all_rates();
        double dt = rng.exp1() / std::max(total_rate, 1e-300);
        double target = rng.uniform() * total_rate;
        double acc = 0.0;
        int i = N - 1;
        for (int k = 0; k < N; ++k) {
            acc += rate[k];
            if (acc >= target) { i = k; break; }
        }
        int ix = i & (L - 1), iy = i / L;
        double proj = sxx[i] * cth[i] + sxy[i] * sth[i];
        double sgn = (proj >= 0.0) ? 1.0 : -1.0;
        double z = rng.exp1();
        double g_self = -(cth[i] * cth[i] * Gxxxx[0] + sth[i] * sth[i] * Gxyxy[0]);
        double ds_mag = ((xdist[i] <= 0.0) ? (z - xdist[i]) : z) / std::max(g_self, 0.25);
        double dxx = ds_mag * sgn * cth[i];
        double dxy = ds_mag * sgn * sth[i];
        double th = rng.uniform() * 2.0 * PI;
        cth[i] = std::cos(th); sth[i] = std::sin(th);

        const double* g1 = Gxxxx.data();
        const double* g2 = Gxyxy.data();
        const double* g3 = Gxxxy.data();
        double* __restrict__ pxx = sxx.data();
        double* __restrict__ pxy = sxy.data();
        const double* __restrict__ pc = cth.data();
        const double* __restrict__ ps = sth.data();
        double* __restrict__ px = xdist.data();
        double* __restrict__ pr = rate.data();
        double new_tot = 0.0;
        int nu = 0;
        for (int jy = 0; jy < L; ++jy) {
            int dy = jy - iy; if (dy < 0) dy += L;
            int grow = dy * L, srow = jy * L;
            for (int jx = 0; jx < L; ++jx) {
                int dx = jx - ix; if (dx < 0) dx += L;
                int gi = grow + dx, j = srow + jx;
                double nxx = pxx[j] + g1[gi] * dxx + g3[gi] * dxy;
                double nxy = pxy[j] + g3[gi] * dxx + g2[gi] * dxy;
                pxx[j] = nxx; pxy[j] = nxy;
                double x = sigY - std::fabs(nxx * pc[j] + nxy * ps[j]);
                px[j] = x;
                double r;
                if (x <= 0.0) { r = 1.0; nu++; }
                else if (x > x_skip) r = 0.0;
                else { double arg = x * std::sqrt(x) * invT; r = (arg > 700.0) ? 0.0 : std::exp(-arg); }
                pr[j] = r; new_tot += r;
            }
        }
        total_rate = new_tot;
        n_unstable = nu;
        steps_since_xskip++;
        if (steps_since_xskip > 500 || total_rate <= 1e-300) {
            if (total_rate <= 1e-300) recompute_all_rates();
            else update_x_skip();
        }
        return {i, dt};
    }

    struct AvalStats {
        int s_ev, s_area, n_comp, s_largest, n_iso, perim;
    };

    AvalStats analyze_avalanche(const std::vector<int>& sites, std::vector<uint8_t>& mark, std::vector<uint8_t>& vis) const {
        AvalStats a{0, 0, 0, 0, 0, 0};
        a.s_ev = (int)sites.size();
        std::vector<int> uniq;
        uniq.reserve(sites.size());
        for (int u : sites) {
            if (!mark[u]) { mark[u] = 1; uniq.push_back(u); }
        }
        a.s_area = (int)uniq.size();
        std::vector<int> q;
        q.reserve(uniq.size());
        for (int u : uniq) {
            if (vis[u]) continue;
            vis[u] = 1; q.clear(); q.push_back(u);
            int pm = 0;
            for (size_t qi = 0; qi < q.size(); ++qi) {
                int c = q[qi];
                int cx = c & (L - 1), cy = c / L;
                int nb[4] = {
                    cy * L + ((cx + 1) & (L - 1)), cy * L + ((cx - 1) & (L - 1)),
                    ((cy + 1) & (L - 1)) * L + cx, ((cy - 1) & (L - 1)) * L + cx
                };
                for (int d = 0; d < 4; ++d) {
                    int v = nb[d];
                    if (!mark[v]) pm++;
                    else if (!vis[v]) { vis[v] = 1; q.push_back(v); }
                }
            }
            int sz = (int)q.size();
            a.n_comp++;
            if (sz > a.s_largest) a.s_largest = sz;
            if (sz == 1) a.n_iso++;
            a.perim += pm;
        }
        for (int u : uniq) { mark[u] = 0; vis[u] = 0; }
        return a;
    }

    struct MeasStats {
        double phi, sum_all, cnt_all, sum2, cnt2, sum3, cnt3, cnt1;
        double ell_exp_snap, lc_gav;
        std::vector<int> csz, cpm;
    };

    MeasStats measure_persistence(const std::vector<uint8_t>& mob, bool need_clusters) const {
        int nmob = 0;
        for (int i = 0; i < N; ++i) nmob += mob[i];
        double sum = 0, cnt = 0, sum2 = 0, cnt2 = 0, sum3 = 0, cnt3 = 0, cnt1 = 0;
        auto rec = [&](int len) {
            sum += len; cnt += 1;
            if (len == 1) cnt1 += 1;
            else {
                sum2 += len; cnt2 += 1;
                if (len >= 3) { sum3 += len; cnt3 += 1; }
            }
        };
        for (int y = 0; y < L; ++y) {
            int f0 = -1;
            for (int x = 0; x < L; ++x) if (!mob[y * L + x]) { f0 = x; break; }
            if (f0 == -1) { rec(L); continue; }
            int len = 0;
            for (int s = 0; s < L; ++s) {
                if (mob[y * L + ((f0 + s) & (L - 1))]) len++;
                else if (len > 0) { rec(len); len = 0; }
            }
            if (len > 0) rec(len);
        }
        for (int x = 0; x < L; ++x) {
            int f0 = -1;
            for (int y = 0; y < L; ++y) if (!mob[y * L + x]) { f0 = y; break; }
            if (f0 == -1) { rec(L); continue; }
            int len = 0;
            for (int s = 0; s < L; ++s) {
                if (mob[((f0 + s) & (L - 1)) * L + x]) len++;
                else if (len > 0) { rec(len); len = 0; }
            }
            if (len > 0) rec(len);
        }
        double mean_ex = (cnt2 > 0) ? (sum2 / cnt2 - 2.0) : 0.0;
        double eexp_snap = (mean_ex > 1e-9) ? (-1.0 / std::log(mean_ex / (1.0 + mean_ex))) : 0.0;

        std::vector<uint8_t> vis(N, 0);
        std::vector<int> q; q.reserve(2048);
        double s2 = 0, s3 = 0;
        std::vector<int> csz, cpm;
        for (int i = 0; i < N; ++i) {
            if (!mob[i] || vis[i]) continue;
            vis[i] = 1; q.clear(); q.push_back(i);
            int perim = 0;
            for (size_t qi = 0; qi < q.size(); ++qi) {
                int u = q[qi];
                int ux = u & (L - 1), uy = u / L;
                int nb[4] = {
                    uy * L + ((ux + 1) & (L - 1)), uy * L + ((ux - 1) & (L - 1)),
                    ((uy + 1) & (L - 1)) * L + ux, ((uy - 1) & (L - 1)) * L + ux
                };
                for (int d = 0; d < 4; ++d) {
                    int v = nb[d];
                    if (!mob[v]) perim++;
                    else if (!vis[v]) { vis[v] = 1; q.push_back(v); }
                }
            }
            int sz = (int)q.size();
            double l = std::sqrt((double)sz);
            s2 += l * l; s3 += l * l * l;
            if (need_clusters) { csz.push_back(sz); cpm.push_back(perim); }
        }
        MeasStats st;
        st.phi = (double)nmob / (double)N;
        st.sum_all = sum; st.cnt_all = cnt;
        st.sum2 = sum2; st.cnt2 = cnt2;
        st.sum3 = sum3; st.cnt3 = cnt3;
        st.cnt1 = cnt1;
        st.ell_exp_snap = eexp_snap;
        st.lc_gav = s2 > 0 ? s3 / s2 : 0.0;
        st.csz = std::move(csz); st.cpm = std::move(cpm);
        return st;
    }
};

int main(int argc, char** argv) {
    if (argc < 9) {
        std::fprintf(stderr, "Usage: sim_epm2d_diag L T n_eq_ev n_orig seed out_ts.csv out_dist.csv out_aval.csv\n");
        return 1;
    }
    int L = std::atoi(argv[1]);
    double T = std::atof(argv[2]);
    int n_eq_ev = std::atoi(argv[3]);
    int n_orig = std::atoi(argv[4]);
    uint64_t seed = (uint64_t)std::strtoull(argv[5], nullptr, 10);
    std::string out_ts = argv[6];
    std::string out_dist = argv[7];
    std::string out_aval = argv[8];

    auto tw0 = std::chrono::steady_clock::now();
    TensorEPM sim(L, T, seed);
    for (int e = 0; e < n_eq_ev; ++e) sim.step();
    // Finish any in-progress avalanche before production
    while (sim.n_unstable > 0) sim.step();
    double eq_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - tw0).count();

    // Pilot run to locate tau_alpha
    std::vector<uint8_t> mob(sim.N, 0);
    int nmob = 0, pilot_ev = 0;
    double t_pilot = 0.0, target_phi = 1.0 - std::exp(-1.0);
    while (nmob < (int)(target_phi * sim.N) && pilot_ev < 60 * sim.N) {
        auto [i, dt] = sim.step();
        t_pilot += dt; pilot_ev++;
        if (!mob[i]) { mob[i] = 1; nmob++; }
    }
    while (sim.n_unstable > 0) sim.step();
    double tau_p = t_pilot;
    std::printf("# DIAG tensor L=%d T=%.4f eq_ev=%d (%.2fs) pilot_tau=%.4e (%.2f ev/site)\n",
                L, T, n_eq_ev, eq_sec, tau_p, (double)pilot_ev / sim.N);
    std::fflush(stdout);

    std::vector<double> t_grid;
    for (double lx = -7.0; lx <= 0.3001; lx += 0.0833333333333333) t_grid.push_back(std::pow(10.0, lx) * tau_p);
    int nG = (int)t_grid.size();
    std::vector<double> s_phi(nG, 0), s_phi2(nG, 0), s_sum(nG, 0), s_cnt(nG, 0);
    std::vector<double> s_sum2(nG, 0), s_cnt2(nG, 0), s_sum3(nG, 0), s_cnt3(nG, 0), s_cnt1(nG, 0);
    std::vector<double> s_eexp_snap(nG, 0), s_lc(nG, 0);
    std::vector<int> n_hit(nG, 0), n_zero_eexp(nG, 0);

    double snap_x[3] = {1e-3, 1e-2, 1e-1};
    int snap_idx[3];
    for (int k = 0; k < 3; ++k) snap_idx[k] = (int)std::round((std::log10(snap_x[k]) + 7.0) / 0.0833333333333333);
    std::vector<int> cs_s[3], cs_p[3];

    // Avalanche tracking across all production steps (up to 80,000 avalanches)
    std::vector<TensorEPM::AvalStats> avals;
    avals.reserve(80000);
    std::vector<int> cur_aval;
    std::vector<uint8_t> mark(sim.N, 0), vis(sim.N, 0);

    auto tp0 = std::chrono::steady_clock::now();
    int tot_ev = 0;
    for (int orig = 0; orig < n_orig; ++orig) {
        std::fill(mob.begin(), mob.end(), 0);
        nmob = 0; double t = 0.0; int gi = 0; double t_end = t_grid.back();
        while (t < t_end && nmob < sim.N) {
            bool was_quiescent = (sim.n_unstable == 0);
            auto [i, dt] = sim.step();
            tot_ev++;
            if (was_quiescent) {
                if (!cur_aval.empty() && avals.size() < 80000) {
                    avals.push_back(sim.analyze_avalanche(cur_aval, mark, vis));
                }
                cur_aval.clear();
            }
            cur_aval.push_back(i);
            if (sim.n_unstable == 0 && !cur_aval.empty()) {
                if (avals.size() < 80000) {
                    avals.push_back(sim.analyze_avalanche(cur_aval, mark, vis));
                }
                cur_aval.clear();
            }
            double tn = t + dt;
            while (gi < nG && tn >= t_grid[gi]) {
                if (nmob > 0) {
                    int hk = -1;
                    for (int k = 0; k < 3; ++k) if (gi == snap_idx[k]) hk = k;
                    auto st = sim.measure_persistence(mob, hk >= 0);
                    s_phi[gi] += st.phi; s_phi2[gi] += st.phi * st.phi;
                    s_sum[gi] += st.sum_all; s_cnt[gi] += st.cnt_all;
                    s_sum2[gi] += st.sum2; s_cnt2[gi] += st.cnt2;
                    s_sum3[gi] += st.sum3; s_cnt3[gi] += st.cnt3;
                    s_cnt1[gi] += st.cnt1;
                    s_eexp_snap[gi] += st.ell_exp_snap;
                    if (st.ell_exp_snap <= 0.0) n_zero_eexp[gi]++;
                    s_lc[gi] += st.lc_gav;
                    n_hit[gi]++;
                    if (hk >= 0 && cs_s[hk].size() < 120000) {
                        cs_s[hk].insert(cs_s[hk].end(), st.csz.begin(), st.csz.end());
                        cs_p[hk].insert(cs_p[hk].end(), st.cpm.begin(), st.cpm.end());
                    }
                }
                gi++;
            }
            t = tn;
            if (!mob[i]) { mob[i] = 1; nmob++; }
        }
        while (gi < nG) {
            auto st = sim.measure_persistence(mob, false);
            s_phi[gi] += st.phi; s_phi2[gi] += st.phi * st.phi;
            s_sum[gi] += st.sum_all; s_cnt[gi] += st.cnt_all;
            s_sum2[gi] += st.sum2; s_cnt2[gi] += st.cnt2;
            s_sum3[gi] += st.sum3; s_cnt3[gi] += st.cnt3;
            s_cnt1[gi] += st.cnt1;
            s_eexp_snap[gi] += st.ell_exp_snap;
            if (st.ell_exp_snap <= 0.0) n_zero_eexp[gi]++;
            s_lc[gi] += st.lc_gav;
            n_hit[gi]++; gi++;
        }
        for (int e = 0; e < 2 * sim.N; ++e) sim.step();
        while (sim.n_unstable > 0) sim.step();
        cur_aval.clear();
    }
    double prod_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - tp0).count();

    double tau_exact = tau_p;
    for (int gi = 1; gi < nG; ++gi) {
        double p0 = s_phi[gi - 1] / n_orig, p1 = s_phi[gi] / n_orig;
        if (p0 < target_phi && p1 >= target_phi) {
            double f = (target_phi - p0) / std::max(p1 - p0, 1e-12);
            tau_exact = std::exp(std::log(t_grid[gi - 1]) + f * (std::log(t_grid[gi]) - std::log(t_grid[gi - 1])));
            break;
        }
    }
    double chi4_max = 0.0;
    for (int gi = 0; gi < nG; ++gi) {
        double m = s_phi[gi] / n_orig;
        double v = std::max(0.0, s_phi2[gi] / n_orig - m * m) * sim.N;
        if (v > chi4_max) chi4_max = v;
    }
    std::printf("# DIAG done: %.2fs (%d ev, %.1f ev/s) | tau_exact=%.4e | chi4*=%.2f | n_avals=%zu\n",
                prod_sec, tot_ev, tot_ev / std::max(prod_sec, 1e-9), tau_exact, chi4_max, avals.size());

    auto geom_len = [](double sum_k, double cnt_k, double kmin) -> double {
        if (cnt_k <= 0.0) return 0.0;
        double ex = sum_k / cnt_k - kmin;
        return (ex > 1e-9) ? (-1.0 / std::log(ex / (1.0 + ex))) : 0.0;
    };

    std::ofstream out(out_ts);
    out << "t,t_over_tau,phi,chi4,ell_pooled,ell_ge2_pool,ell_exp_pool,ell_exp3_pool,ell_exp_snap,lc_gav,p1_pool,n_hit,n_zero_eexp,cnt_all,cnt2\n";
    for (int gi = 0; gi < nG; ++gi) {
        double m = s_phi[gi] / n_orig;
        double chi4 = std::max(0.0, s_phi2[gi] / n_orig - m * m) * sim.N;
        int nh = n_hit[gi];
        out << t_grid[gi] << "," << (t_grid[gi] / tau_exact) << "," << m << "," << chi4
            << "," << (s_cnt[gi] > 0 ? s_sum[gi] / s_cnt[gi] : 0.0)
            << "," << (s_cnt2[gi] > 0 ? s_sum2[gi] / s_cnt2[gi] : 0.0)
            << "," << geom_len(s_sum2[gi], s_cnt2[gi], 2.0)
            << "," << geom_len(s_sum3[gi], s_cnt3[gi], 3.0)
            << "," << (nh > 0 ? s_eexp_snap[gi] / nh : 0.0)
            << "," << (nh > 0 ? s_lc[gi] / nh : 0.0)
            << "," << (s_cnt[gi] > 0 ? s_cnt1[gi] / s_cnt[gi] : 0.0)
            << "," << nh << "," << n_zero_eexp[gi] << "," << s_cnt[gi] << "," << s_cnt2[gi] << "\n";
    }
    std::ofstream dout(out_dist);
    dout << "x_target,size,perim\n";
    for (int k = 0; k < 3; ++k)
        for (size_t j = 0; j < cs_s[k].size(); ++j)
            dout << snap_x[k] << "," << cs_s[k][j] << "," << cs_p[k][j] << "\n";

    std::ofstream aout(out_aval);
    aout << "s_ev,s_area,n_comp,s_largest,n_iso,perim\n";
    for (const auto& a : avals)
        aout << a.s_ev << "," << a.s_area << "," << a.n_comp << "," << a.s_largest << "," << a.n_iso << "," << a.perim << "\n";
    return 0;
}
