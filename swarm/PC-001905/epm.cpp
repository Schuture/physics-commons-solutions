// epm.cpp — Single-threaded C++17 2D periodic lattice elastoplastic model (EPM)
// driven STRICTLY by microscopic local-probe outputs from sim_glass (zero bulk-curve fitting!).
//
// Features / ablations:
//   --mode scalar|tensor         : scalar (s2 = sigma_xy) or 2D deviatoric tensor (s1, s2) multi-slip
//   --kernel eshelby|meanfield   : exact periodic Fourier Eshelby propagator or uniform mean-field
//   --init map|shuffled|pool     : exact cell-by-cell probed initial map, spatially shuffled, or pooled
//   --drop cond|indep|const      : empirical P(m|tau_c), marginal P(m), or constant <m>
//   --renewal seq_mem|seq_stat|fixed_init|none|bulk_oracle :
//        seq_mem     : post-event n->n+1 empirical renewal from local re-probing (zero bulk fit!)
//        seq_stat    : stationary post-event pool (n>=2) from local re-probing (zero bulk fit!)
//        fixed_init  : renewal from initial n=1 distribution (no rejuvenation)
//        none        : never renew threshold (baseline sanity ablation)
//        bulk_oracle : diagnostic upper bound from bulk-sheared steady-state local probe
//   --renew_type total|residual  : renew total threshold tau_c (default, avoids FM drop bias) or x=dt_res
//   --modulus hom|het|evolving   : homogeneous G0, heterogeneous mu_loc(i,j) via iterative FFT,
//                                  or evolving homogeneous G(n) from local re-probing
//   --eps_scale <double>         : diagnostic sensitivity multiplier (MUST be 1.0 for zero-fit runs!)
//   --seed <int> --gmax <double> --dg <double> --M <int> --out <curve.dat> --drops <drops.dat>
//
// Compile: g++ -O3 -std=c++17 -Wall -Wextra -o epm epm.cpp -lm

#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

// ============================================================================
// Minimal 2D FFT (radix-2 Cooley-Tukey for power-of-2 M, exact DFT fallback)
// ============================================================================
static bool is_pow2(int n) { return n > 0 && (n & (n - 1)) == 0; }

static void fft1d(std::vector<std::complex<double>> &a, bool invert) {
    int n = int(a.size());
    if (is_pow2(n)) {
        for (int i = 1, j = 0; i < n; ++i) {
            int bit = n >> 1;
            for (; j & bit; bit >>= 1) j ^= bit;
            j ^= bit;
            if (i < j) std::swap(a[i], a[j]);
        }
        for (int len = 2; len <= n; len <<= 1) {
            double ang = 2.0 * PI / len * (invert ? 1.0 : -1.0);
            std::complex<double> wlen(std::cos(ang), std::sin(ang));
            for (int i = 0; i < n; i += len) {
                std::complex<double> w(1.0, 0.0);
                for (int j = 0; j < len / 2; ++j) {
                    auto u = a[i + j], v = a[i + j + len / 2] * w;
                    a[i + j] = u + v;
                    a[i + j + len / 2] = u - v;
                    w *= wlen;
                }
            }
        }
        if (invert) {
            double invn = 1.0 / n;
            for (auto &x : a) x *= invn;
        }
    } else {
        std::vector<std::complex<double>> b(n, {0.0, 0.0});
        double sign = invert ? 1.0 : -1.0;
        for (int k = 0; k < n; ++k) {
            std::complex<double> sum(0.0, 0.0);
            for (int j = 0; j < n; ++j) {
                double ang = sign * 2.0 * PI * k * j / n;
                sum += a[j] * std::complex<double>(std::cos(ang), std::sin(ang));
            }
            b[k] = invert ? (sum / double(n)) : sum;
        }
        a.swap(b);
    }
}

static void fft2d(std::vector<std::complex<double>> &f, int M, bool invert) {
    std::vector<std::complex<double>> buf(M);
    for (int y = 0; y < M; ++y) {
        for (int x = 0; x < M; ++x) buf[x] = f[y * M + x];
        fft1d(buf, invert);
        for (int x = 0; x < M; ++x) f[y * M + x] = buf[x];
    }
    for (int x = 0; x < M; ++x) {
        for (int y = 0; y < M; ++y) buf[y] = f[y * M + x];
        fft1d(buf, invert);
        for (int y = 0; y < M; ++y) f[y * M + x] = buf[y];
    }
}

// ============================================================================
// Probe Data Loader
// ============================================================================
struct SiteData {
    int gx = 0, gy = 0;
    double s1_0 = 0, s2_0 = 0, p_0 = 0, mu_loc = 0;
    double x_proj = 0, tau_c_proj = 0, drop_c_proj = 0, m1_proj = 0, m2_proj = 0, r_evt_proj = 0;
    std::vector<double> x_ang;
};

struct SeqEvent {
    int ev_n = 1;
    double tau_c_prev = 0, tau_after_prev = 0, tau_c = 0, dt_res = 0;
    double drop_c = 0, drop_all = 0, m1 = 0, m2 = 0, dp = 0, r_evt = 0, gam_evt = 0, mu_after = 0;
    double ep_mag = 0; // |m| / A_cell (for eigenstrain e^p)
    double ep_xy = 0;  // m2 / A_cell
};

struct ProbeSample {
    double G0 = 1.0, K0 = 1.0, L = 40.0, w = 5.0;
    int M = 8, n_phi = 12, n_events = 6;
    double R_in = 5.0, R_buf = 5.0;
    std::string mat = "fm";
    std::vector<SiteData> sites;
    std::vector<SeqEvent> seq;
};

static std::vector<std::string> split_csv(const std::string &s) {
    std::vector<std::string> out;
    std::stringstream ss(s);
    std::string tok;
    while (std::getline(ss, tok, ',')) if (!tok.empty()) out.push_back(tok);
    return out;
}

static double parse_hdr_double(const std::string &hdr, const std::string &key, double def) {
    auto pos = hdr.find(key + "=");
    if (pos == std::string::npos) return def;
    return std::stod(hdr.substr(pos + key.size() + 1));
}

static int parse_hdr_int(const std::string &hdr, const std::string &key, int def) {
    auto pos = hdr.find(key + "=");
    if (pos == std::string::npos) return def;
    return std::stoi(hdr.substr(pos + key.size() + 1));
}

static std::string parse_hdr_str(const std::string &hdr, const std::string &key, const std::string &def) {
    auto pos = hdr.find(key + "=");
    if (pos == std::string::npos) return def;
    size_t st = pos + key.size() + 1;
    size_t en = hdr.find(' ', st);
    return hdr.substr(st, en == std::string::npos ? std::string::npos : en - st);
}

ProbeSample load_probe(const std::string &sites_path, const std::string &seq_path,
                       const std::string &drop_src = "core") {
    ProbeSample ps;
    std::ifstream fs(sites_path);
    if (!fs) { std::cerr << "Cannot open " << sites_path << "\n"; std::exit(1); }
    std::string line, hdr;
    while (std::getline(fs, line)) {
        if (line.empty()) continue;
        if (line[0] == '#') { if (hdr.empty()) hdr = line; continue; }
        std::stringstream ss(line);
        SiteData d;
        ss >> d.gx >> d.gy >> d.s1_0 >> d.s2_0 >> d.p_0 >> d.mu_loc
           >> d.x_proj >> d.tau_c_proj >> d.drop_c_proj >> d.m1_proj >> d.m2_proj >> d.r_evt_proj;
        double v;
        while (ss >> v) d.x_ang.push_back(v);
        ps.sites.push_back(d);
    }
    ps.G0 = parse_hdr_double(hdr, "G0", 1.0);
    ps.K0 = parse_hdr_double(hdr, "K0", 1.0);
    ps.L = parse_hdr_double(hdr, "L", 40.0);
    ps.w = parse_hdr_double(hdr, "w", 5.0);
    ps.M = parse_hdr_int(hdr, "M", 8);
    ps.n_phi = parse_hdr_int(hdr, "n_phi", 12);
    ps.n_events = parse_hdr_int(hdr, "n_events", 6);
    ps.R_in = parse_hdr_double(hdr, "R_in", ps.w / std::sqrt(PI));
    ps.R_buf = parse_hdr_double(hdr, "R_buf", ps.R_in);
    ps.mat = parse_hdr_str(hdr, "mat", "fm");
    double Ac = ps.w * ps.w;
    double A_all = PI * ps.R_buf * ps.R_buf;

    if (!seq_path.empty()) {
        std::ifstream fq(seq_path);
        if (!fq) { std::cerr << "Cannot open " << seq_path << "\n"; std::exit(1); }
        while (std::getline(fq, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::stringstream ss(line);
            int gx, gy;
            SeqEvent e;
            ss >> gx >> gy >> e.ev_n >> e.tau_c_prev >> e.tau_after_prev >> e.tau_c
               >> e.dt_res >> e.drop_c >> e.drop_all >> e.m1 >> e.m2 >> e.dp
               >> e.r_evt >> e.gam_evt >> e.mu_after;
            if (drop_src == "all" && ps.mat != "fm") {
                double m_all = A_all * e.drop_all / (2.0 * std::max(1e-6, ps.G0));
                e.ep_xy = std::max(0.0, m_all / Ac);
                e.ep_mag = e.ep_xy;
            } else {
                e.ep_xy = std::max(0.0, e.m2 / Ac);
                e.ep_mag = std::sqrt(e.m1 * e.m1 + e.m2 * e.m2) / Ac;
            }
            ps.seq.push_back(e);
        }
    }
    return ps;
}

// ============================================================================
// Empirical Conditional Sampler (Zero parametric fitting!)
// ============================================================================
struct Pool {
    double G0 = 1.0, K0 = 1.0, w = 5.0;
    int n_phi = 12, max_n = 1;
    std::vector<SiteData> all_sites;
    std::vector<SeqEvent> all_events;      // all events
    std::vector<SeqEvent> stat_events;     // ev_n >= 2
    std::vector<SeqEvent> init_events;     // ev_n == 1
    std::map<int, std::vector<SeqEvent>> by_n;
    std::map<int, double> mean_mu_by_n;
    double mean_ep_xy = 0.0, mean_ep_mag = 0.0;
    // Sorted by tau_c for conditional sampling P(ep | tau_c)
    std::vector<SeqEvent> sorted_all;
    std::vector<SeqEvent> sorted_stat;

    void finalize() {
        sorted_all = all_events;
        auto cmp = [](const SeqEvent &a, const SeqEvent &b) { return a.tau_c < b.tau_c; };
        std::sort(sorted_all.begin(), sorted_all.end(), cmp);
        sorted_stat = stat_events;
        std::sort(sorted_stat.begin(), sorted_stat.end(), cmp);
        if (sorted_stat.empty()) sorted_stat = sorted_all;
        double sx = 0, sm = 0;
        for (const auto &e : all_events) { sx += e.ep_xy; sm += e.ep_mag; }
        if (!all_events.empty()) { mean_ep_xy = sx / all_events.size(); mean_ep_mag = sm / all_events.size(); }
        for (auto &kv : by_n) {
            double s = 0; int cnt = 0;
            for (const auto &e : kv.second) if (e.mu_after > 0.1 * G0 && e.mu_after < 5.0 * G0) { s += e.mu_after; cnt++; }
            mean_mu_by_n[kv.first] = cnt > 0 ? (s / cnt) : G0;
        }
    }

    const SeqEvent &sample_cond(const std::vector<SeqEvent> &sorted_vec, double tau_c,
                                std::mt19937_64 &rng, int kwin = 0) const {
        if (sorted_vec.empty()) return all_events[0];
        if (kwin <= 0) kwin = std::max(15, int(sorted_vec.size() / 12));
        auto it = std::lower_bound(sorted_vec.begin(), sorted_vec.end(), tau_c,
                                   [](const SeqEvent &a, double t) { return a.tau_c < t; });
        int idx = int(it - sorted_vec.begin());
        int lo = std::max(0, idx - kwin / 2);
        int hi = std::min(int(sorted_vec.size()) - 1, lo + kwin - 1);
        lo = std::max(0, hi - kwin + 1);
        std::uniform_int_distribution<int> UI(lo, hi);
        return sorted_vec[UI(rng)];
    }

    const SeqEvent &sample_for_n(int n, std::mt19937_64 &rng) const {
        int nn = std::min(std::max(1, n), max_n);
        auto it = by_n.find(nn);
        if (it != by_n.end() && it->second.size() >= 10) {
            std::uniform_int_distribution<int> UI(0, int(it->second.size()) - 1);
            return it->second[UI(rng)];
        }
        if (!stat_events.empty()) {
            std::uniform_int_distribution<int> UI(0, int(stat_events.size()) - 1);
            return stat_events[UI(rng)];
        }
        std::uniform_int_distribution<int> UI(0, int(all_events.size()) - 1);
        return all_events[UI(rng)];
    }
};

// ============================================================================
// Periodic Eshelby Propagator (Scalar & 2D Deviatoric Tensor)
// ============================================================================
struct EshelbyProp {
    int M = 8;
    double mu = 1.0, K = 1.0, mu_star = 0.5;
    std::vector<double> G11, G12, G22; // Fourier multipliers: s_hat = -2*mu_star * G * e_p_hat (k!=0)
    std::vector<std::complex<double>> buf1, buf2, out1, out2;

    void init(int M_, double mu_, double K_, const std::string &disc = "fd") {
        M = M_; mu = mu_; K = K_;
        mu_star = mu * K / (mu + K);
        G11.assign(M * M, 0.0);
        G12.assign(M * M, 0.0);
        G22.assign(M * M, 0.0);
        buf1.resize(M * M); buf2.resize(M * M);
        out1.resize(M * M); out2.resize(M * M);
        for (int iy = 0; iy < M; ++iy) {
            int ky_i = (iy <= M / 2) ? iy : iy - M;
            for (int ix = 0; ix < M; ++ix) {
                int kx_i = (ix <= M / 2) ? ix : ix - M;
                int id = iy * M + ix;
                if (ix == 0 && iy == 0) {
                    G11[id] = 0.0; G12[id] = 0.0; G22[id] = 0.0;
                    continue;
                }
                double kx, ky;
                if (disc == "fd") {
                    kx = std::sin(PI * double(kx_i) / M);
                    ky = std::sin(PI * double(ky_i) / M);
                } else {
                    kx = double(kx_i);
                    ky = double(ky_i);
                }
                double k2 = kx * kx + ky * ky;
                double n1 = (kx * kx - ky * ky) / k2;
                double n2 = (2.0 * kx * ky) / k2;
                // Keep Nyquist modes strictly real/symmetric under sign flips
                bool nyq = (M % 2 == 0) && (ix == M / 2 || iy == M / 2);
                if (nyq) {
                    G11[id] = n1 * n1;
                    G12[id] = 0.0;
                    G22[id] = n2 * n2;
                } else {
                    G11[id] = n1 * n1;
                    G12[id] = n1 * n2;
                    G22[id] = n2 * n2;
                }
            }
        }
    }

    // Given deviatoric eigenstrain fields (ep1, ep2), compute internal elastic stress response
    // (ds1, ds2) at fixed external strain (k=0 mode uses -2*mu).
    void apply(const std::vector<double> &ep1, const std::vector<double> &ep2,
               std::vector<double> &ds1, std::vector<double> &ds2, bool scalar_only) {
        int N2 = M * M;
        ds1.assign(N2, 0.0); ds2.assign(N2, 0.0);
        if (scalar_only) {
            for (int i = 0; i < N2; ++i) buf2[i] = {ep2[i], 0.0};
            fft2d(buf2, M, false);
            for (int i = 0; i < N2; ++i) {
                if (i == 0) out2[i] = -2.0 * mu * buf2[i];
                else out2[i] = -2.0 * mu_star * G22[i] * buf2[i];
            }
            fft2d(out2, M, true);
            for (int i = 0; i < N2; ++i) ds2[i] = out2[i].real();
        } else {
            for (int i = 0; i < N2; ++i) { buf1[i] = {ep1[i], 0.0}; buf2[i] = {ep2[i], 0.0}; }
            fft2d(buf1, M, false);
            fft2d(buf2, M, false);
            for (int i = 0; i < N2; ++i) {
                if (i == 0) {
                    out1[i] = -2.0 * mu * buf1[i];
                    out2[i] = -2.0 * mu * buf2[i];
                } else {
                    out1[i] = -2.0 * mu_star * (G11[i] * buf1[i] + G12[i] * buf2[i]);
                    out2[i] = -2.0 * mu_star * (G12[i] * buf1[i] + G22[i] * buf2[i]);
                }
            }
            fft2d(out1, M, true);
            fft2d(out2, M, true);
            for (int i = 0; i < N2; ++i) { ds1[i] = out1[i].real(); ds2[i] = out2[i].real(); }
        }
    }

    // Heterogeneous shear modulus solver via fixed-point polarization (Lippmann-Schwinger):
    // div(2*mu(r)*(e - ep)) = 0  <=>  div(2*mubar*(e - ep_eff)) = 0 where
    // ep_eff = ep - (delta_mu / mubar) * (e - ep) = ep - (delta_mu / (2*mubar*mu)) * s
    // Iterate until stress converges!
    void apply_het(const std::vector<double> &ep1, const std::vector<double> &ep2,
                   const std::vector<double> &mu_field, double gamma_ext,
                   std::vector<double> &s1, std::vector<double> &s2, bool scalar_only) {
        int N2 = M * M;
        s1.assign(N2, 0.0); s2.assign(N2, 0.0);
        std::vector<double> pe1 = ep1, pe2 = ep2;
        std::vector<double> d1, d2;
        // Total applied stress in homogeneous ref is (0, mu*gamma_ext)
        for (int it = 0; it < 20; ++it) {
            apply(pe1, pe2, d1, d2, scalar_only);
            double maxchg = 0.0;
            for (int i = 0; i < N2; ++i) {
                double ns1 = d1[i];
                double ns2 = mu * gamma_ext + d2[i];
                double fac = (mu_field[i] - mu) / (2.0 * mu * std::max(0.2 * mu, mu_field[i]));
                double np1 = ep1[i] - fac * ns1;
                double np2 = ep2[i] - fac * ns2;
                maxchg = std::max(maxchg, std::max(std::abs(np1 - pe1[i]), std::abs(np2 - pe2[i])));
                pe1[i] = np1; pe2[i] = np2;
                s1[i] = ns1; s2[i] = ns2;
            }
            if (maxchg < 1e-8) break;
        }
    }
};

static void run_epm_selftest() {
    std::cout << "=== epm selftest ===\n";
    EshelbyProp prop;
    int M = 32;
    double mu = 15.0, K = 60.0;
    prop.init(M, mu, K, "cont");
    std::vector<double> ep1(M * M, 0.0), ep2(M * M, 0.0), ds1, ds2;
    ep2[0] = 1.0; // unit eigenstrain e_xy^p at origin
    prop.apply(ep1, ep2, ds1, ds2, false);
    double mean_ds2 = 0.0, mean_ds1 = 0.0;
    for (int i = 0; i < M * M; ++i) { mean_ds1 += ds1[i]; mean_ds2 += ds2[i]; }
    mean_ds1 /= (M * M); mean_ds2 /= (M * M);
    double expect_mean = -2.0 * mu / (M * M);
    double expect_self_sq = -2.0 * prop.mu_star * (0.5 * PI - 1.0); // exact square Brillouin-zone avg of 4kx^2ky^2/k^4
    double expect_self_circ = -prop.mu_star; // continuum circular inclusion
    std::cout << "mean_ds2=" << mean_ds2 << " expect=" << expect_mean
              << " err=" << std::abs(mean_ds2 - expect_mean) << "\n";
    std::cout << "ds2(0,0)=" << ds2[0] << " exact_sqBZ=" << expect_self_sq
              << " circ=" << expect_self_circ << " ratio_sq=" << ds2[0] / expect_self_sq << "\n";
    // Far-field quadrupole check (continuum infinite-plane formula: 2*mu_star/(pi*r^2) * cos(4*theta))
    int M2 = 128;
    EshelbyProp p128; p128.init(M2, mu, K, "fd");
    std::vector<double> e1(M2 * M2, 0.0), e2(M2 * M2, 0.0), d1, d2;
    e2[0] = 1.0;
    p128.apply(e1, e2, d1, d2, false);
    double d_x = d2[0 * M2 + 10];
    double d_diag = d2[8 * M2 + 8]; // r = 8*sqrt(2)
    double d_x_theory = 2.0 * p128.mu_star / (PI * 100.0);
    double d_diag_theory = -2.0 * p128.mu_star / (PI * 128.0);
    std::cout << "M=128 (fd) r=10,th=0: ds2=" << d_x << " theory=" << d_x_theory << " ratio=" << d_x / d_x_theory << "\n";
    std::cout << "M=128 (fd) r=11.3,th=pi/4: ds2=" << d_diag << " theory=" << d_diag_theory << " ratio=" << d_diag / d_diag_theory << "\n";
    assert(std::abs(mean_ds2 - expect_mean) < 1e-12);
    assert(std::abs(mean_ds1) < 1e-12);
    assert(std::abs(ds2[0] / expect_self_sq - 1.0) < 0.05);
    assert(std::abs(d_x / d_x_theory - 1.0) < 0.07);
    assert(std::abs(d_diag / d_diag_theory - 1.0) < 0.07);
    std::cout << "EPM SELFTEST PASSED!\n";
}

// ============================================================================
// Main EPM Simulation
// ============================================================================
static std::string get_arg(int argc, char **argv, const std::string &key, const std::string &def = "") {
    for (int i = 1; i + 1 < argc; ++i)
        if (argv[i] == key) return argv[i + 1];
    return def;
}

int main(int argc, char **argv) {
    if (argc >= 2 && std::string(argv[1]) == "selftest") {
        run_epm_selftest();
        return 0;
    }

    auto site_files = split_csv(get_arg(argc, argv, "--sites"));
    auto seq_files = split_csv(get_arg(argc, argv, "--seq"));
    auto oracle_seq_files = split_csv(get_arg(argc, argv, "--oracle_seq"));
    if (site_files.empty()) {
        std::cerr << "Usage: epm --sites s1.dat,s2.dat --seq q1.dat,q2.dat [options]\n";
        return 1;
    }

    std::string mode = get_arg(argc, argv, "--mode", "scalar");
    std::string kernel = get_arg(argc, argv, "--kernel", "eshelby");
    std::string esh_disc = get_arg(argc, argv, "--esh_disc", "fd");
    std::string init_mode = get_arg(argc, argv, "--init", "map");
    std::string drop_mode = get_arg(argc, argv, "--drop", "cond");
    std::string drop_src = get_arg(argc, argv, "--drop_src", "core");
    std::string renewal = get_arg(argc, argv, "--renewal", "seq_mem");
    std::string renew_type = get_arg(argc, argv, "--renew_type", "total");
    bool no_ratchet = (get_arg(argc, argv, "--no_ratchet", "0") == "1");
    std::string mod_mode = get_arg(argc, argv, "--modulus", "hom");
    int sample_idx = std::stoi(get_arg(argc, argv, "--sample_idx", "0"));
    int M_override = std::stoi(get_arg(argc, argv, "--M", "0"));
    double gmax = std::stod(get_arg(argc, argv, "--gmax", "0.4"));
    double dg = std::stod(get_arg(argc, argv, "--dg", "0.0002"));
    double eps_scale = std::stod(get_arg(argc, argv, "--eps_scale", "1.0"));
    int seed = std::stoi(get_arg(argc, argv, "--seed", "1"));
    int n_real = std::stoi(get_arg(argc, argv, "--nreal", "1"));
    std::string out_curve = get_arg(argc, argv, "--out", "epm_curve.dat");
    std::string out_drops = get_arg(argc, argv, "--drops", "");

    bool scalar_only = (mode == "scalar");
    std::vector<ProbeSample> samples;
    for (size_t i = 0; i < site_files.size(); ++i) {
        std::string qf = (i < seq_files.size()) ? seq_files[i] : "";
        samples.push_back(load_probe(site_files[i], qf, drop_src));
    }

    // Build pool
    Pool pool;
    double sumG = 0, sumK = 0;
    pool.n_phi = samples[0].n_phi;
    pool.w = samples[0].w;
    for (const auto &sp : samples) {
        sumG += sp.G0; sumK += sp.K0;
        for (const auto &s : sp.sites) pool.all_sites.push_back(s);
        for (const auto &e : sp.seq) {
            pool.all_events.push_back(e);
            if (e.ev_n == 1) pool.init_events.push_back(e);
            else pool.stat_events.push_back(e);
            pool.by_n[e.ev_n].push_back(e);
            if (e.ev_n > pool.max_n) pool.max_n = e.ev_n;
        }
    }
    pool.G0 = sumG / samples.size();
    pool.K0 = sumK / samples.size();
    pool.finalize();

    // Optional oracle bulk-SS renewal pool (DIAGNOSTIC ONLY!)
    Pool oracle_pool;
    if (!oracle_seq_files.empty()) {
        for (const auto &of : oracle_seq_files) {
            auto sp = load_probe(site_files[0], of, drop_src);
            for (const auto &e : sp.seq) {
                if (e.ev_n == 1) { // First probe of bulk-SS glass = true steady-state yield distribution!
                    oracle_pool.all_events.push_back(e);
                    oracle_pool.stat_events.push_back(e);
                    oracle_pool.by_n[1].push_back(e);
                }
            }
        }
        oracle_pool.G0 = pool.G0; oracle_pool.K0 = pool.K0; oracle_pool.w = pool.w;
        oracle_pool.finalize();
    }

    int M = (M_override > 0) ? M_override : samples[0].M;
    int N2 = M * M;
    int nsteps = int(std::round(gmax / dg));
    std::vector<double> avg_sig(nsteps + 1, 0.0), avg_loc(nsteps + 1, 0.0), avg_G(nsteps + 1, 0.0);
    std::vector<double> avg_tc(nsteps + 1, 0.0);
    std::vector<std::pair<double, double>> all_drops;

    // Precompute angles for tensorial mode
    int n_phi = pool.n_phi;
    std::vector<double> cphi(n_phi), sphi(n_phi);
    for (int a = 0; a < n_phi; ++a) {
        double ph = 2.0 * PI * a / n_phi;
        cphi[a] = std::cos(ph); sphi[a] = std::sin(ph);
    }

    std::mt19937_64 rng(seed);
    std::uniform_int_distribution<int> UI_site(0, int(pool.all_sites.size()) - 1);
    std::uniform_int_distribution<int> UI_all_ev(0, std::max(0, int(pool.all_events.size()) - 1));
    std::uniform_int_distribution<int> UI_stat_ev(0, std::max(0, int(pool.stat_events.size()) - 1));
    std::uniform_int_distribution<int> UI_init_ev(0, std::max(0, int(pool.init_events.size()) - 1));
    std::uniform_int_distribution<int> UI_phi(0, n_phi - 1);

    for (int rl = 0; rl < n_real; ++rl) {
        // Initialize state
        std::vector<double> ep1(N2, 0.0), ep2(N2, 0.0);
        std::vector<double> s1(N2, 0.0), s2(N2, 0.0);
        std::vector<double> mu_field(N2, pool.G0);
        std::vector<double> tau_c(N2, 0.0);
        std::vector<std::vector<double>> tau_c_ang(N2, std::vector<double>(n_phi, 0.0));
        std::vector<int> ev_cnt(N2, 0);
        std::vector<bool> dead(N2, false);

        const auto &sp_ref = samples[(sample_idx + rl) % samples.size()];
        double mu_cur = (mod_mode == "het" || mod_mode == "hom") ? pool.G0 : pool.G0;
        if (init_mode == "map" && M == sp_ref.M) {
            mu_cur = sp_ref.G0;
        }
        std::vector<int> perm(N2);
        for (int i = 0; i < N2; ++i) perm[i] = i;
        if (init_mode == "shuffled") std::shuffle(perm.begin(), perm.end(), rng);

        // Compute mean s2_0 to remove tiny finite-size global quench shear stress
        double mean_s1_0 = 0.0, mean_s2_0 = 0.0;
        for (int i = 0; i < N2; ++i) {
            const SiteData &sd = (init_mode == "pool" || M != sp_ref.M)
                                 ? pool.all_sites[UI_site(rng)]
                                 : sp_ref.sites[perm[i]];
            s1[i] = sd.s1_0; s2[i] = sd.s2_0;
            mean_s1_0 += s1[i]; mean_s2_0 += s2[i];
            mu_field[i] = (sd.mu_loc > 0.2 * pool.G0 && sd.mu_loc < 4.0 * pool.G0) ? sd.mu_loc : pool.G0;
            tau_c[i] = sd.s2_0 + sd.x_proj;
            for (int a = 0; a < n_phi; ++a) {
                double xa = (a < int(sd.x_ang.size())) ? sd.x_ang[a] : sd.x_proj;
                tau_c_ang[i][a] = sd.s1_0 * cphi[a] + sd.s2_0 * sphi[a] + xa;
            }
        }
        mean_s1_0 /= N2; mean_s2_0 /= N2;
        for (int i = 0; i < N2; ++i) {
            if (init_mode != "map") {
                // Keep exact x_proj when shifting global offset to 0
                tau_c[i] -= mean_s2_0;
                for (int a = 0; a < n_phi; ++a)
                    tau_c_ang[i][a] -= (mean_s1_0 * cphi[a] + mean_s2_0 * sphi[a]);
                s1[i] -= mean_s1_0; s2[i] -= mean_s2_0;
            }
        }
        // Save initial stress state so elastic updates simply add propagated Δs on top of s^0!
        std::vector<double> s1_init = s1, s2_init = s2;

        EshelbyProp prop;
        prop.init(M, mu_cur, pool.K0, esh_disc);
        double mu_eff_base = mu_cur;
        double mu_star = mu_cur * pool.K0 / (mu_cur + pool.K0);

        auto update_stress = [&](double gamma_ext) {
            if (kernel == "meanfield") {
                double sum_ep2 = 0.0;
                for (int i = 0; i < N2; ++i) sum_ep2 += ep2[i];
                double mean_ep2 = sum_ep2 / N2;
                double dSig = -2.0 * mu_cur * mean_ep2;
                for (int i = 0; i < N2; ++i) {
                    s1[i] = s1_init[i];
                    // Mean-field self-relaxation -mu_star * ep2[i], compensated uniformly to preserve macroscopic dSig
                    s2[i] = s2_init[i] + mu_cur * gamma_ext - mu_star * (ep2[i] - mean_ep2) + dSig;
                }
            } else if (mod_mode == "het") {
                std::vector<double> d1, d2;
                prop.apply_het(ep1, ep2, mu_field, gamma_ext, d1, d2, scalar_only);
                for (int i = 0; i < N2; ++i) { s1[i] = s1_init[i] + d1[i]; s2[i] = s2_init[i] + d2[i]; }
            } else {
                std::vector<double> d1, d2;
                prop.apply(ep1, ep2, d1, d2, scalar_only);
                for (int i = 0; i < N2; ++i) {
                    s1[i] = s1_init[i] + d1[i];
                    s2[i] = s2_init[i] + mu_cur * gamma_ext + d2[i];
                }
            }
        };

        auto sample_ep = [&](double tc_val, int ev_idx, bool use_mag) -> double {
            double v = 0.0;
            if (drop_mode == "const") {
                v = use_mag ? pool.mean_ep_mag : pool.mean_ep_xy;
            } else if (drop_mode == "indep") {
                const auto &e = (renewal == "seq_stat" && !pool.stat_events.empty())
                                ? pool.stat_events[UI_stat_ev(rng)]
                                : pool.all_events[UI_all_ev(rng)];
                v = use_mag ? e.ep_mag : e.ep_xy;
            } else { // cond
                const auto &svec = (ev_idx >= 1 && renewal == "seq_stat") ? pool.sorted_stat : pool.sorted_all;
                const auto &e = pool.sample_cond(svec, tc_val, rng);
                v = use_mag ? e.ep_mag : e.ep_xy;
            }
            return eps_scale * std::max(0.0, v);
        };

        auto renew_site = [&](int i) {
            if (renewal == "none") { dead[i] = true; return; }
            double s_cur = s2[i];
            int k = ev_cnt[i]; // number of events already occurred at i (>=1 after increment)
            if (scalar_only) {
                if (renewal == "markov") {
                    // Direct empirical Markov transition n -> n+1 from local re-probing (zero fit!):
                    // tau_c_new = tc_old + (tc_n - tc_{n-1}) sampled from ev_n = min(k+1, max_n)
                    const auto &e = pool.sample_for_n(std::min(k + 1, pool.max_n), rng);
                    double dtc = e.tau_c - e.tau_c_prev;
                    double cand = tau_c[i] + dtc;
                    tau_c[i] = std::max(s_cur + 1e-4, cand);
                    return;
                }
                if (no_ratchet) {
                    double new_tc = 0.0, new_dt = 0.0;
                    if (renewal == "bulk_oracle" && !oracle_pool.all_events.empty()) {
                        const auto &e = oracle_pool.all_events[std::uniform_int_distribution<int>(0, int(oracle_pool.all_events.size()) - 1)(rng)];
                        new_tc = e.tau_c; new_dt = e.dt_res;
                    } else if (renewal == "fixed_init") {
                        const auto &sd = pool.all_sites[UI_site(rng)];
                        new_tc = sd.tau_c_proj; new_dt = sd.x_proj;
                    } else if (renewal == "seq_stat") {
                        const auto &e = pool.stat_events[UI_stat_ev(rng)];
                        new_tc = e.tau_c; new_dt = e.dt_res;
                    } else {
                        const auto &e = pool.sample_for_n(k + 1, rng);
                        new_tc = e.tau_c; new_dt = e.dt_res;
                    }
                    double cand = (renew_type == "residual") ? (s_cur + new_dt) : new_tc;
                    tau_c[i] = std::max(s_cur + 1e-4, cand);
                    return;
                }
                for (int tries = 0; tries < 200; ++tries) {
                    double new_tc = 0.0, new_dt = 0.0;
                    if (renewal == "bulk_oracle" && !oracle_pool.all_events.empty()) {
                        const auto &e = oracle_pool.all_events[std::uniform_int_distribution<int>(0, int(oracle_pool.all_events.size()) - 1)(rng)];
                        new_tc = e.tau_c; new_dt = e.dt_res;
                    } else if (renewal == "fixed_init") {
                        const auto &sd = pool.all_sites[UI_site(rng)];
                        new_tc = sd.tau_c_proj; new_dt = sd.x_proj;
                    } else if (renewal == "seq_stat") {
                        const auto &e = pool.stat_events[UI_stat_ev(rng)];
                        new_tc = e.tau_c; new_dt = e.dt_res;
                    } else { // seq_mem: use empirical n = k + 1 from local re-probing!
                        const auto &e = pool.sample_for_n(k + 1, rng);
                        new_tc = e.tau_c; new_dt = e.dt_res;
                    }
                    double cand = (renew_type == "residual") ? (s_cur + new_dt) : new_tc;
                    if (cand > s_cur + 1e-6) { tau_c[i] = cand; return; }
                }
                // Fallback if stress exceeds maximum sampled threshold: use residual strength
                const auto &e = pool.sample_for_n(k + 1, rng);
                tau_c[i] = s_cur + std::max(1e-4, e.dt_res);
            } else {
                // Tensorial multi-slip renewal: sample an isotropic-rotated threshold profile scaled by post-event tau_c
                int rot = UI_phi(rng);
                const auto &sd = pool.all_sites[UI_site(rng)];
                double target_tc = sd.tau_c_proj;
                if (renewal == "bulk_oracle" && !oracle_pool.all_events.empty()) {
                    target_tc = oracle_pool.all_events[std::uniform_int_distribution<int>(0, int(oracle_pool.all_events.size()) - 1)(rng)].tau_c;
                } else if (renewal == "seq_stat" && !pool.stat_events.empty()) {
                    target_tc = pool.stat_events[UI_stat_ev(rng)].tau_c;
                } else if (renewal == "seq_mem") {
                    target_tc = pool.sample_for_n(k + 1, rng).tau_c;
                }
                double ref_tc = std::max(1e-3, sd.x_proj);
                // Shift/scale relative to mean initial anisotropy so every direction is stable around current s
                for (int tries = 0; tries < 200; ++tries) {
                    bool ok = true;
                    double mean_r = 0.0;
                    for (int a = 0; a < n_phi; ++a) mean_r += sd.x_ang[a];
                    mean_r /= n_phi;
                    double sc = (renewal == "fixed_init") ? 1.0 : std::max(0.2, target_tc / std::max(1e-3, mean_r));
                    std::vector<double> cand(n_phi);
                    for (int a = 0; a < n_phi; ++a) {
                        int src = (a + rot) % n_phi;
                        double xa = (src < int(sd.x_ang.size())) ? sd.x_ang[src] : ref_tc;
                        if (renew_type == "residual") cand[a] = s1[i] * cphi[a] + s2[i] * sphi[a] + xa * sc;
                        else cand[a] = xa * sc;
                        if (cand[a] <= s1[i] * cphi[a] + s2[i] * sphi[a] + 1e-6) { ok = false; break; }
                    }
                    if (ok) { tau_c_ang[i].swap(cand); tau_c[i] = tau_c_ang[i][n_phi / 4]; return; }
                    // Retry with fresh site & rotation
                    rot = UI_phi(rng);
                    if (renewal == "seq_stat" && !pool.stat_events.empty()) target_tc = pool.stat_events[UI_stat_ev(rng)].tau_c;
                    else if (renewal == "seq_mem") target_tc = pool.sample_for_n(k + 1, rng).tau_c;
                    if (tries > 100) {
                        for (int a = 0; a < n_phi; ++a) {
                            int src = (a + rot) % n_phi;
                            double xa = (src < int(sd.x_ang.size())) ? sd.x_ang[src] : ref_tc;
                            tau_c_ang[i][a] = s1[i] * cphi[a] + s2[i] * sphi[a] + std::max(1e-3, xa * sc);
                        }
                        tau_c[i] = tau_c_ang[i][n_phi / 4];
                        return;
                    }
                }
            }
        };

        auto mean_sig = [&]() -> double {
            double s = 0.0;
            for (int i = 0; i < N2; ++i) s += s2[i];
            return s / N2;
        };
        auto calc_loc = [&]() -> double {
            double s2p = 0.0, s4p = 0.0;
            for (int i = 0; i < N2; ++i) {
                double e2 = ep1[i] * ep1[i] + ep2[i] * ep2[i];
                s2p += e2; s4p += e2 * e2;
            }
            return (s2p > 1e-18) ? (double(M) * s4p / (s2p * s2p)) : (1.0 / M);
        };
        auto mean_tc = [&]() -> double {
            double s = 0.0;
            for (int i = 0; i < N2; ++i) s += tau_c[i];
            return s / N2;
        };

        // Initial record at gamma = 0
        avg_sig[0] += mean_sig();
        avg_loc[0] += calc_loc();
        avg_G[0] += mu_cur;
        avg_tc[0] += mean_tc();

        double sig_prev = mean_sig();
        for (int step = 1; step <= nsteps; ++step) {
            double gamma_ext = step * dg;
            update_stress(gamma_ext);

            // Synchronous avalanche loop (Tyukodi/Castellanos AQS rule)
            int av_iter = 0;
            std::vector<int> active;
            std::vector<int> active_ang;
            while (av_iter < 200) {
                active.clear();
                active_ang.clear();
                for (int i = 0; i < N2; ++i) {
                    if (dead[i]) continue;
                    if (scalar_only) {
                        if (s2[i] >= tau_c[i]) { active.push_back(i); active_ang.push_back(-1); }
                    } else {
                        double worst = -1.0; int best_a = -1;
                        for (int a = 0; a < n_phi; ++a) {
                            double excess = (s1[i] * cphi[a] + s2[i] * sphi[a]) - tau_c_ang[i][a];
                            if (excess >= 0.0 && excess > worst) { worst = excess; best_a = a; }
                        }
                        if (best_a >= 0) { active.push_back(i); active_ang.push_back(best_a); }
                    }
                }
                if (active.empty()) break;
                for (size_t idx = 0; idx < active.size(); ++idx) {
                    int i = active[idx];
                    ev_cnt[i]++;
                    if (scalar_only) {
                        double ep = sample_ep(tau_c[i], ev_cnt[i], false);
                        // Dissipation safety cap: cannot reverse resolved shear stress completely inside cell
                        double ep_max = (s2[i] > 0.0) ? (2.0 * s2[i] / std::max(1e-6, mu_star)) : ep;
                        ep = std::min(ep, ep_max);
                        ep2[i] += ep;
                    } else {
                        int a = active_ang[idx];
                        double tau_r = s1[i] * cphi[a] + s2[i] * sphi[a];
                        double ep = sample_ep(tau_r, ev_cnt[i], true);
                        double ep_max = (tau_r > 0.0) ? (2.0 * tau_r / std::max(1e-6, mu_star)) : ep;
                        ep = std::min(ep, ep_max);
                        ep1[i] += ep * cphi[a];
                        ep2[i] += ep * sphi[a];
                    }
                }
                if (mod_mode == "evolving") {
                    double smu = 0.0;
                    for (int i = 0; i < N2; ++i) {
                        int nn = std::min(ev_cnt[i], pool.max_n);
                        if (nn == 0) smu += mu_eff_base;
                        else smu += pool.mean_mu_by_n[nn];
                    }
                    mu_cur = smu / N2;
                    prop.init(M, mu_cur, pool.K0, esh_disc);
                    mu_star = prop.mu_star;
                }
                update_stress(gamma_ext);
                for (int i : active) renew_site(i);
                av_iter++;
            }

            double sig_cur = mean_sig();
            if (sig_cur < sig_prev - 1e-5) {
                all_drops.emplace_back(gamma_ext, sig_prev - sig_cur);
            }
            sig_prev = sig_cur;
            avg_sig[step] += sig_cur;
            avg_loc[step] += calc_loc();
            avg_G[step] += mu_cur;
            avg_tc[step] += mean_tc();
        }
    }

    std::ofstream fo(out_curve);
    fo << std::setprecision(10);
    fo << "# mode=" << mode << " kernel=" << kernel << " init=" << init_mode
       << " drop=" << drop_mode << " drop_src=" << drop_src << " renewal=" << renewal
       << " renew_type=" << renew_type << " modulus=" << mod_mode
       << " M=" << M << " nreal=" << n_real << " G0=" << pool.G0 << " K0=" << pool.K0
       << " eps_scale=" << eps_scale << " dg=" << dg << "\n";
    fo << "# gamma sigma_xy LOC G mean_tau_c\n";
    int stride = std::max(1, nsteps / 400);
    for (int step = 0; step <= nsteps; ++step) {
        if (step % stride == 0 || step == nsteps) {
            fo << (step * dg) << " " << avg_sig[step] / n_real << " "
               << avg_loc[step] / n_real << " " << avg_G[step] / n_real << " "
               << avg_tc[step] / n_real << "\n";
        }
    }
    if (!out_drops.empty()) {
        std::ofstream fd(out_drops);
        fd << std::setprecision(10);
        fd << "# gamma dsig\n";
        for (const auto &p : all_drops) fd << p.first << " " << p.second << "\n";
    }
    std::cerr << "[epm] done mode=" << mode << " kernel=" << kernel << " renewal=" << renewal
              << " drop=" << drop_mode << " M=" << M << " drops=" << all_drops.size()
              << " final_sxy=" << avg_sig[nsteps] / n_real << "\n";
    return 0;
}
