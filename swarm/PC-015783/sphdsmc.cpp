// Softening-free kinetic spherical Direct Simulation Monte Carlo (SphDSMC)
// solver for SIDM halos, implementing Section 2.2 (Eqs. 4-13) of
// van den Bosch & Tokayer (2026, arXiv:2610.28890).
//
// Features:
//   - Exact Newton shell-theorem self-gravity (Spitzer & Hart 1971, Eq. 4-5)
//   - Kick-drift-kick leapfrog with 2D orbital-plane adaptive sub-stepped
//     fallback whenever |dE_i / E_i| > delta_crit (no centrifugal singularity,
//     machine-precision angular momentum conservation, handles l=0 cleanly)
//   - Adaptive radial shell refinement (N_shell_max -> N_shell_min) enforcing
//     dr < lambda_mfp = 1 / (rho * sigma_m), tracking r_fail explicitly
//   - Bird (1994) No-Time-Counter (NTC) elastic isotropic scattering with
//     per-particle remainder accumulator (exact mean collision rate)
//   - Optional static Hernquist baryonic potential Phi_b(r) = -G M_b / (r + r_H)
//   - Optional spherical tidal stripping radius r_strip (particles with r > r_strip removed)
//   - Outputs central core diagnostics (rho0, r_c, v_c, r_fail, dE/E0, scatter ratio)
//     and full radial profiles (rho, sigma_r, sigma_t, beta_vel, anisotropic stress)
//
// Code units: G = 1, r_s = 1, rho_s = 1 (M_s = 4*pi, v_s = sqrt(4*pi), sigma_s = 1,
//             t_core = 1/sqrt(4*pi), t_0 = 1 / (a * sigma_tilde * sqrt(4*pi))).
//
// Build: g++ -O3 -std=c++17 -march=native -Wall -Wextra sphdsmc.cpp -o sphdsmc

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

static constexpr double PI = 3.1415926535897932384626433832795;
static constexpr double FOUR_PI = 4.0 * PI;
static constexpr double A_COEFF = 4.0 / 1.772453850905516027298; // 4/sqrt(pi)
static constexpr double V_S = 3.544907701811032054596;         // sqrt(4*pi)

struct Xoshiro256ss {
    uint64_t s[4];
    explicit Xoshiro256ss(uint64_t seed) {
        uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < 4; ++i) {
            z += 0x9e3779b97f4a7c15ULL;
            uint64_t x = z;
            x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
            x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
            s[i] = x ^ (x >> 31);
        }
    }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next_u64() {
        uint64_t result = rotl(s[1] * 5, 7) * 9;
        uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return result;
    }
    inline double uniform() {
        return (next_u64() >> 11) * (1.0 / 9007199254740992.0);
    }
};

struct Particle {
    double r;
    double vr;
    double l;    // specific angular momentum r * vt >= 0
    double rem;  // NTC remainder accumulator
};

struct Config {
    std::string ic_file;
    std::string out_dir = ".";
    std::string tag = "run";
    double sigma_tilde = 0.0;
    double t_end_t0 = 0.0;      // if > 0 and sigma_tilde > 0
    double t_end_tcore = 0.0;   // if > 0 (used for sigma_tilde == 0 or override)
    double target_rhoc = 1e4;
    double eta = 0.01;
    double zeta = 1.0;
    double delta_crit = 0.01;
    int n_shell_max = 4096;
    int n_shell_min = 32;
    int n_core_inner = 250;
    int n_prof_bins = 45;
    double Mb = 0.0;
    double rH = 0.1;
    double r_strip = 0.0;       // 0 = disabled
    double dt_max_tcore = 0.5;
    double snap_dt_frac = 0.02; // output history every fraction of t_end
    int max_steps = 5000000;
    uint64_t seed = 42;
};

static inline double hern_mass(double r, double Mb, double rH) {
    if (Mb <= 0.0) return 0.0;
    double f = r / (r + rH);
    return Mb * f * f;
}

static inline double hern_phi(double r, double Mb, double rH) {
    if (Mb <= 0.0) return 0.0;
    return -Mb / (r + rH);
}

static void insertion_or_std_sort(std::vector<Particle>& p) {
    const size_t n = p.size();
    size_t inversions = 0;
    for (size_t i = 1; i < n; ++i) {
        if (p[i].r < p[i - 1].r) {
            ++inversions;
            if (inversions > n / 8 + 1000) {
                std::sort(p.begin(), p.end(), [](const Particle& a, const Particle& b) { return a.r < b.r; });
                return;
            }
            Particle key = p[i];
            size_t j = i;
            while (j > 0 && p[j - 1].r > key.r) {
                p[j] = p[j - 1];
                --j;
            }
            p[j] = key;
        }
    }
}

// Compute self-potential Phi_dm[i] using Eq. (5) of 2610.28890 (0-indexed: (i+1)/r_i + sum_{j>i} 1/r_j)
// and total system energy E_tot = K + 0.5 * sum(m_p * Phi_dm) + sum(m_p * Phi_b).
static void compute_potentials(const std::vector<Particle>& p, double mp, double Mb, double rH,
                               std::vector<double>& phi_tot, double& E_tot, double& K_tot, double& W_tot) {
    const size_t n = p.size();
    phi_tot.resize(n);
    double suffix = 0.0;
    double K = 0.0, W_self = 0.0, W_ext = 0.0;
    for (size_t k = n; k-- > 0;) {
        double r = p[k].r;
        double inv_r = 1.0 / r;
        double phi_dm = -mp * (static_cast<double>(k + 1) * inv_r + suffix);
        double phi_b = hern_phi(r, Mb, rH);
        phi_tot[k] = phi_dm + phi_b;
        suffix += inv_r;
        double vt = p[k].l * inv_r;
        K += 0.5 * mp * (p[k].vr * p[k].vr + vt * vt);
        W_self += 0.5 * mp * phi_dm;
        W_ext += mp * phi_b;
    }
    K_tot = K;
    W_tot = W_self + W_ext;
    E_tot = K_tot + W_tot;
}

// Interpolate enclosed DM mass M(r) from sorted particle radii snapshot (piecewise linear)
static inline double interp_M_dm(const std::vector<double>& r_snap, double mp, double r) {
    if (r <= 0.0) return 0.0;
    const size_t n = r_snap.size();
    if (r <= r_snap[0]) {
        // Exact Eq. (4) self-gravity of innermost shell (rank 0 -> 0.5 * mp)
        return 0.5 * mp;
    }
    if (r >= r_snap[n - 1]) {
        return static_cast<double>(n) * mp;
    }
    auto it = std::lower_bound(r_snap.begin(), r_snap.end(), r);
    size_t idx = static_cast<size_t>(it - r_snap.begin());
    double r0 = r_snap[idx - 1], r1 = r_snap[idx];
    double frac = (r - r0) / std::max(r1 - r0, 1e-30);
    // Particle idx-1 encloses (idx - 0.5) mp
    return (static_cast<double>(idx) - 0.5 + frac) * mp;
}

// Exact 2D orbital-plane adaptive KDK fallback for stiff pericenter passages (zero centrifugal singularity!)
static void advance_2d_substepped(Particle& pt, double dt, const std::vector<double>& r_snap,
                                  double mp, double Mb, double rH, double eta_sub = 0.01) {
    double r = pt.r;
    double x = r, y = 0.0;
    double vx = pt.vr, vy = pt.l / r;
    double t_rem = dt;
    int max_sub = 131072;
    for (int s = 0; s < max_sub && t_rem > 0.0; ++s) {
        double rr = std::sqrt(x * x + y * y);
        double rr_safe = std::max(rr, 1e-12);
        double M_enc = interp_M_dm(r_snap, mp, rr_safe) + hern_mass(rr_safe, Mb, rH);
        double inv_r3 = 1.0 / (rr_safe * rr_safe * rr_safe);
        double ax = -M_enc * x * inv_r3;
        double ay = -M_enc * y * inv_r3;
        double amag = std::sqrt(ax * ax + ay * ay);
        double vmag = std::sqrt(vx * vx + vy * vy);
        double dt_acc = (amag > 0.0) ? std::sqrt(2.0 * eta_sub * rr_safe / amag) : t_rem;
        double dt_vel = (vmag > 0.0) ? (0.02 * rr_safe / vmag) : t_rem;
        double h = std::min(t_rem, std::min(dt_acc, dt_vel));
        if (h <= 0.0) break;

        // KDK in 2D Cartesian orbital plane
        vx += 0.5 * h * ax;
        vy += 0.5 * h * ay;
        x += h * vx;
        y += h * vy;
        double rr2 = std::sqrt(x * x + y * y);
        double rr2_safe = std::max(rr2, 1e-12);
        double M2 = interp_M_dm(r_snap, mp, rr2_safe) + hern_mass(rr2_safe, Mb, rH);
        double inv_r3_2 = 1.0 / (rr2_safe * rr2_safe * rr2_safe);
        vx += 0.5 * h * (-M2 * x * inv_r3_2);
        vy += 0.5 * h * (-M2 * y * inv_r3_2);
        t_rem -= h;
    }
    double r_new = std::max(std::sqrt(x * x + y * y), 1e-12);
    double vr_new = (x * vx + y * vy) / r_new;
    double l_new = std::fabs(x * vy - y * vx);
    pt.r = r_new;
    pt.vr = vr_new;
    pt.l = l_new;
}

static void write_profile(const std::string& path, const std::vector<Particle>& p, double mp,
                          double t_val, double t0, double rho0, double rc, double vc,
                          double r_fail, double dE_rel, int n_bins) {
    std::ofstream out(path);
    out << std::setprecision(10);
    out << "# t_code=" << t_val << " t_t0=" << (t0 > 0 ? t_val / t0 : 0.0)
        << " t_tcore=" << (t_val / (1.0 / V_S))
        << " rho0=" << rho0 << " r_core=" << rc << " v_core=" << vc
        << " r_fail=" << r_fail << " dE_E0=" << dE_rel
        << " N_p=" << p.size() << " mp=" << mp << "\n";
    out << "# r_lo r_hi r_med M_enc_mid rho sig_r sig_t sig_1d beta_vel aniso_stress n_part\n";
    const size_t n = p.size();
    // Equal-log-mass-hybrid bins: inner bins have >= 128 particles, outer log-spaced
    size_t idx = 0;
    size_t min_per_bin = std::max<size_t>(64, n / 2000);
    double r_min = p[0].r;
    double r_max = p[n - 1].r;
    double dlogr = (std::log(r_max) - std::log(r_min)) / std::max(n_bins, 1);

    while (idx < n) {
        size_t end = idx;
        double r_target = p[idx].r * std::exp(dlogr);
        while (end < n && (end - idx < min_per_bin || p[end].r < r_target)) {
            ++end;
        }
        if (n - end < min_per_bin / 2) end = n;
        size_t cnt = end - idx;
        if (cnt == 0) break;

        double r_lo = (idx == 0) ? 0.0 : 0.5 * (p[idx - 1].r + p[idx].r);
        double r_hi = (end == n) ? p[end - 1].r : 0.5 * (p[end - 1].r + p[end].r);
        double r_med = p[idx + cnt / 2].r;
        double vol = (FOUR_PI / 3.0) * (r_hi * r_hi * r_hi - r_lo * r_lo * r_lo);
        double rho = (static_cast<double>(cnt) * mp) / std::max(vol, 1e-30);
        double sum_vr = 0.0, sum_vr2 = 0.0, sum_vt2 = 0.0;
        for (size_t k = idx; k < end; ++k) {
            double vr = p[k].vr;
            double vt = p[k].l / p[k].r;
            sum_vr += vr;
            sum_vr2 += vr * vr;
            sum_vt2 += vt * vt;
        }
        double mean_vr = sum_vr / cnt;
        double var_r = std::max(sum_vr2 / cnt - mean_vr * mean_vr, 0.0);
        double mean_vt2 = sum_vt2 / cnt;
        double sig_r = std::sqrt(var_r);
        double sig_t = std::sqrt(mean_vt2);
        double sig_1d = std::sqrt((var_r + mean_vt2) / 3.0);
        double beta_vel = (var_r > 0.0) ? (1.0 - mean_vt2 / (2.0 * var_r)) : 0.0;
        double aniso_stress = var_r - 0.5 * mean_vt2;
        double M_mid = (static_cast<double>(idx) + 0.5 * cnt) * mp;
        out << r_lo << " " << r_hi << " " << r_med << " " << M_mid << " " << rho << " "
            << sig_r << " " << sig_t << " " << sig_1d << " " << beta_vel << " "
            << aniso_stress << " " << cnt << "\n";
        idx = end;
    }
}

static void measure_core(const std::vector<Particle>& p, double mp, int n_inner,
                         double& rho0, double& rc, double& vc, int n_avg_bins = 250) {
    const size_t n = p.size();
    size_t ni = std::min<size_t>(static_cast<size_t>(n_inner), n);
    double r_in = p[ni - 1].r;
    rho0 = (static_cast<double>(ni) * mp) / ((FOUR_PI / 3.0) * r_in * r_in * r_in);

    // Find r_c where local shell density drops to 0.5 * rho0 (windowed for low noise)
    size_t win = std::max<size_t>(static_cast<size_t>(n_avg_bins), std::min<size_t>(n / 200, 1024));
    rc = r_in;
    double half = 0.5 * rho0;
    bool found = false;
    double prev_r = r_in, prev_rho = rho0;
    for (size_t i = ni; i + win <= n; i += std::max<size_t>(1, win / 2)) {
        double r0 = p[i].r;
        double r1 = p[i + win - 1].r;
        double vol = (FOUR_PI / 3.0) * (r1 * r1 * r1 - r0 * r0 * r0);
        double rho = (static_cast<double>(win) * mp) / std::max(vol, 1e-30);
        double rm = 0.5 * (r0 + r1);
        if (rho <= half) {
            double frac = (std::log(half) - std::log(std::max(prev_rho, 1e-30))) /
                          std::max(std::log(std::max(rho, 1e-30)) - std::log(std::max(prev_rho, 1e-30)), -1e-30);
            if (prev_rho > rho) {
                frac = (std::log(prev_rho) - std::log(half)) /
                       std::max(std::log(prev_rho) - std::log(std::max(rho, 1e-30)), 1e-30);
                rc = std::exp(std::log(prev_r) + frac * (std::log(rm) - std::log(prev_r)));
            } else {
                rc = rm;
            }
            found = true;
            break;
        }
        prev_r = rm;
        prev_rho = rho;
    }
    if (!found) rc = p[n - 1].r;

    double v2_sum = 0.0;
    size_t cnt = 0;
    for (size_t i = 0; i < n && p[i].r <= rc; ++i) {
        double vt = p[i].l / p[i].r;
        v2_sum += p[i].vr * p[i].vr + vt * vt;
        ++cnt;
    }
    vc = (cnt > 0) ? std::sqrt(v2_sum / (3.0 * cnt)) : 0.0;
}

static bool load_ic(const std::string& path, std::vector<Particle>& p, double& mp) {
    std::ifstream in(path);
    if (!in) return false;
    std::string line;
    mp = 0.0;
    size_t n_expected = 0;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        if (line[0] == '#') {
            auto pm = line.find("mp=");
            if (pm != std::string::npos) mp = std::stod(line.substr(pm + 3));
            auto pn = line.find("N=");
            if (pn != std::string::npos) n_expected = static_cast<size_t>(std::stoull(line.substr(pn + 2)));
            continue;
        }
        std::istringstream iss(line);
        double r, vr, l;
        if (iss >> r >> vr >> l) {
            p.push_back({std::max(r, 1e-12), vr, std::fabs(l), 0.0});
        }
    }
    if (n_expected > 0 && p.size() != n_expected) {
        std::cerr << "Warning: read " << p.size() << " particles, header N=" << n_expected << "\n";
    }
    return !p.empty() && mp > 0.0;
}

static bool parse_args(int argc, char** argv, Config& c) {
    for (int i = 1; i < argc; ++i) {
        std::string k = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << k << "\n"; std::exit(2); }
            return argv[++i];
        };
        if (k == "--ic") c.ic_file = next();
        else if (k == "--out") c.out_dir = next();
        else if (k == "--tag") c.tag = next();
        else if (k == "--sigma") c.sigma_tilde = std::stod(next());
        else if (k == "--t-end-t0") c.t_end_t0 = std::stod(next());
        else if (k == "--t-end-tcore") c.t_end_tcore = std::stod(next());
        else if (k == "--target-rhoc") c.target_rhoc = std::stod(next());
        else if (k == "--eta") c.eta = std::stod(next());
        else if (k == "--zeta") c.zeta = std::stod(next());
        else if (k == "--delta-crit") c.delta_crit = std::stod(next());
        else if (k == "--nshell-max") c.n_shell_max = std::stoi(next());
        else if (k == "--nshell-min") c.n_shell_min = std::stoi(next());
        else if (k == "--n-core") c.n_core_inner = std::stoi(next());
        else if (k == "--Mb") c.Mb = std::stod(next());
        else if (k == "--rH") c.rH = std::stod(next());
        else if (k == "--r-strip") c.r_strip = std::stod(next());
        else if (k == "--dt-max-tcore") c.dt_max_tcore = std::stod(next());
        else if (k == "--max-steps") c.max_steps = std::stoi(next());
        else if (k == "--seed") c.seed = std::stoull(next());
        else { std::cerr << "Unknown arg: " << k << "\n"; return false; }
    }
    return !c.ic_file.empty();
}

int main(int argc, char** argv) {
    Config cfg;
    if (!parse_args(argc, argv, cfg)) {
        std::cerr << "Usage: sphdsmc --ic file.txt --out dir --tag name [options]\n";
        return 1;
    }

    std::vector<Particle> p;
    double mp = 0.0;
    if (!load_ic(cfg.ic_file, p, mp)) {
        std::cerr << "Failed to load IC: " << cfg.ic_file << "\n";
        return 1;
    }
    insertion_or_std_sort(p);

    const double t_core = 1.0 / V_S;
    const double t0 = (cfg.sigma_tilde > 0.0) ? (t_core / (A_COEFF * cfg.sigma_tilde)) : t_core;
    double t_end = (cfg.t_end_tcore > 0.0) ? (cfg.t_end_tcore * t_core)
                 : (cfg.t_end_t0 > 0.0) ? (cfg.t_end_t0 * t0)
                 : (cfg.sigma_tilde > 0.0 ? 800.0 * t0 : 500.0 * t_core);

    std::vector<double> phi_tot, phi_new, r_snap;
    std::vector<Particle> p_old;
    double E0 = 0.0, K0 = 0.0, W0 = 0.0;
    compute_potentials(p, mp, cfg.Mb, cfg.rH, phi_tot, E0, K0, W0);

    Xoshiro256ss rng(cfg.seed);
    std::string hist_path = cfg.out_dir + "/" + cfg.tag + "_history.txt";
    std::ofstream hist(hist_path);
    hist << std::setprecision(10);
    hist << "# step t_code t_tcore t_t0 rho0 r_core v_core r_fail dE_E0 max_abs_dE_E0 n_coll_cum n_coll_exp_cum n_lc_cum N_p dt_code\n";

    // Write initial profile
    double rho0 = 0.0, rc = 0.0, vc = 0.0;
    measure_core(p, mp, cfg.n_core_inner, rho0, rc, vc);
    write_profile(cfg.out_dir + "/" + cfg.tag + "_prof_init.txt", p, mp, 0.0, t0, rho0, rc, vc, 0.0, 0.0, cfg.n_prof_bins);

    double t = 0.0;
    double max_abs_dE = 0.0;
    double rho0_min = rho0;
    double t_max_core = 0.0;
    double t_n3 = -1.0, t_n4 = -1.0;
    bool saved_300 = false, saved_1000 = false, saved_3000 = false, saved_10000 = false;
    bool saved_half_t = false;
    uint64_t n_coll_cum = 0;
    double n_coll_exp_cum = 0.0;
    uint64_t n_lc_cum = 0;
    double r_fail = 0.0;
    double next_hist_t = 0.0;
    double hist_dt = t_end * 0.005;
    double prev_rho0 = rho0;
    double prev_t = 0.0;

    // Pre-allocated step buffers (avoid per-step heap allocations)
    std::vector<double> E_old(p.size());
    std::vector<uint8_t> did_fb(p.size(), 0);
    std::vector<size_t> order(p.size());

    int step = 0;
    while (t < t_end && step < cfg.max_steps) {
        const size_t n = p.size();
        // 1. Compute dt_grav (Eq. 13) using current sorted radii and accelerations.
        // Skip the innermost 16 rank slots (or take the k-th smallest r/|a|) so a single
        // near-radial l~0 particle transiently plunging to r~1e-6 does not freeze the
        // global timestep; any such particle triggers the exact 2D adaptive fallback below.
        const size_t k_skip = std::min<size_t>(4, n / 10000 + 1);
        std::vector<double> small_ra;
        small_ra.reserve(k_skip + 1);
        for (size_t i = 0; i < n; ++i) {
            double r = p[i].r;
            double inv_r2 = 1.0 / (r * r);
            double M_enc = (static_cast<double>(i) + 0.5) * mp + hern_mass(r, cfg.Mb, cfg.rH);
            double ar = -M_enc * inv_r2 + (p[i].l * p[i].l) * (inv_r2 / r);
            double abs_ar = std::fabs(ar);
            if (abs_ar > 0.0) {
                double val = r / abs_ar;
                if (small_ra.size() <= k_skip || val < small_ra.back()) {
                    auto pos = std::lower_bound(small_ra.begin(), small_ra.end(), val);
                    small_ra.insert(pos, val);
                    if (small_ra.size() > k_skip + 1) small_ra.pop_back();
                }
            }
        }
        double min_r_over_a = small_ra.empty() ? 1.0 : small_ra.back();
        double dt_grav = std::sqrt(2.0 * cfg.eta * min_r_over_a);
        double dt_coll = std::numeric_limits<double>::max();
        if (cfg.sigma_tilde > 0.0) {
            size_t idx = 0;
            while (idx < n) {
                size_t ns = std::min<size_t>(static_cast<size_t>(cfg.n_shell_max), n - idx);
                double r_min = p[idx].r, r_max = p[idx + ns - 1].r;
                double vol = (FOUR_PI / 3.0) * (r_max * r_max * r_max - r_min * r_min * r_min);
                double rho_s = (static_cast<double>(ns) * mp) / std::max(vol, 1e-30);
                double vmax = 0.0;
                for (size_t k = idx; k < idx + ns; ++k) {
                    double vt = p[k].l / p[k].r;
                    double vm = std::sqrt(p[k].vr * p[k].vr + vt * vt);
                    if (vm > vmax) vmax = vm;
                }
                double dc = cfg.zeta / std::max(rho_s * cfg.sigma_tilde * vmax, 1e-30);
                if (dc < dt_coll) dt_coll = dc;
                idx += ns;
            }
        }
        double dt = std::min({dt_grav, dt_coll, cfg.dt_max_tcore * t_core, t_end - t});
        if (dt <= 0.0) break;

        // 2. Snapshot pre-step state for energy-jump check & 2D fallback
        p_old = p;
        r_snap.resize(n);
        E_old.resize(n);
        for (size_t i = 0; i < n; ++i) {
            r_snap[i] = p[i].r;
            double vt = p[i].l / p[i].r;
            E_old[i] = 0.5 * (p[i].vr * p[i].vr + vt * vt) + phi_tot[i];
        }

        // 3. Symplectic KDK leapfrog: kick(0.5*dt) -> drift(dt) -> RE-SORT -> kick(0.5*dt)
        // Re-sorting after the drift makes the second kick use the TRUE post-drift
        // enclosed mass rank (exact Hamiltonian gradient of Eq. 5, zero crossing drift!).
        did_fb.assign(n, 0);
        for (size_t i = 0; i < n; ++i) {
            double r = p[i].r;
            double M_enc = (static_cast<double>(i) + 0.5) * mp + hern_mass(r, cfg.Mb, cfg.rH);
            double inv_r2 = 1.0 / (r * r);
            double ar = -M_enc * inv_r2 + (p[i].l * p[i].l) * (inv_r2 / r);
            double v_half = p[i].vr + 0.5 * dt * ar;
            double r_new = r + dt * v_half;
            if (r_new <= 0.0 || !std::isfinite(r_new) || r_new < 0.5 * r || r_new > 2.0 * r) {
                p[i] = p_old[i];
                advance_2d_substepped(p[i], dt, r_snap, mp, cfg.Mb, cfg.rH, 0.005);
                did_fb[i] = 1;
                ++n_lc_cum;
            } else {
                p[i].r = r_new;
                p[i].vr = v_half;
            }
        }

        // Build rank permutation at post-drift positions (O(N) insertion sort with fallback)
        order.resize(n);
        for (size_t i = 0; i < n; ++i) order[i] = i;
        size_t inv = 0;
        for (size_t i = 1; i < n; ++i) {
            if (p[order[i]].r < p[order[i - 1]].r) {
                ++inv;
                if (inv > n / 8 + 1000) {
                    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return p[a].r < p[b].r; });
                    break;
                }
                size_t key = order[i];
                double kr = p[key].r;
                size_t j = i;
                while (j > 0 && p[order[j - 1]].r > kr) {
                    order[j] = order[j - 1];
                    --j;
                }
                order[j] = key;
            }
        }
        for (size_t rank = 0; rank < n; ++rank) {
            size_t i = order[rank];
            if (did_fb[i]) continue;
            double r_new = p[i].r;
            double inv_r2_n = 1.0 / (r_new * r_new);
            double M_enc_n = (static_cast<double>(rank) + 0.5) * mp + hern_mass(r_new, cfg.Mb, cfg.rH);
            double ar_n = -M_enc_n * inv_r2_n + (p[i].l * p[i].l) * (inv_r2_n / r_new);
            p[i].vr += 0.5 * dt * ar_n;
        }

        // Check per-particle energy conservation against TRUE post-drift potential (Eq. 5)
        double suffix_chk = 0.0;
        for (size_t rank = n; rank-- > 0;) {
            size_t i = order[rank];
            double r = p[i].r;
            double inv_r = 1.0 / r;
            double phi_n = -mp * (static_cast<double>(rank + 1) * inv_r + suffix_chk) + hern_phi(r, cfg.Mb, cfg.rH);
            suffix_chk += inv_r;
            if (did_fb[i]) continue;
            double vt = p[i].l * inv_r;
            double E_new_i = 0.5 * (p[i].vr * p[i].vr + vt * vt) + phi_n;
            double dE_i = std::fabs(E_new_i - E_old[i]) / std::max(std::fabs(E_old[i]), 1e-12);
            if (dE_i > cfg.delta_crit) {
                p[i] = p_old[i];
                advance_2d_substepped(p[i], dt, r_snap, mp, cfg.Mb, cfg.rH, 0.005);
                ++n_lc_cum;
            }
        }

        // Optional spherical tidal stripping
        if (cfg.r_strip > 0.0) {
            p.erase(std::remove_if(p.begin(), p.end(), [&](const Particle& pt) { return pt.r > cfg.r_strip; }), p.end());
        }

        // Sort particles by increasing r
        insertion_or_std_sort(p);

        // 4. DSMC NTC scattering (Eqs. 6-10)
        r_fail = 0.0;
        if (cfg.sigma_tilde > 0.0) {
            const size_t np = p.size();
            size_t idx = 0;
            while (idx < np) {
                size_t ns = std::min<size_t>(static_cast<size_t>(cfg.n_shell_max), np - idx);
                double r_min = 0.0, r_max = 0.0, vol = 0.0, rho_s = 0.0, dr = 0.0, lam = 0.0;
                while (true) {
                    r_min = p[idx].r;
                    r_max = p[idx + ns - 1].r;
                    vol = (FOUR_PI / 3.0) * (r_max * r_max * r_max - r_min * r_min * r_min);
                    rho_s = (static_cast<double>(ns) * mp) / std::max(vol, 1e-30);
                    dr = r_max - r_min;
                    lam = 1.0 / std::max(rho_s * cfg.sigma_tilde, 1e-30);
                    if (dr <= lam || ns / 2 < static_cast<size_t>(cfg.n_shell_min)) break;
                    ns /= 2;
                }
                if (dr > lam && r_max > r_fail) r_fail = r_max;

                if (ns >= 2) {
                    double vmax = 0.0, v2_sum = 0.0;
                    for (size_t k = idx; k < idx + ns; ++k) {
                        double vt = p[k].l / p[k].r;
                        double v2 = p[k].vr * p[k].vr + vt * vt;
                        v2_sum += v2;
                        double vm = std::sqrt(v2);
                        if (vm > vmax) vmax = vm;
                    }
                    double sig_1d = std::sqrt(v2_sum / (3.0 * ns));
                    double v_rel_max = 2.05 * vmax;
                    double n_hat = 0.5 * static_cast<double>(ns - 1) * rho_s * cfg.sigma_tilde * v_rel_max * dt;
                    // Expected hard-sphere collision count for Maxwellian with sigma_1d
                    n_coll_exp_cum += 0.5 * static_cast<double>(ns - 1) * rho_s * cfg.sigma_tilde * (A_COEFF * sig_1d) * dt;

                    uint64_t n_coll = static_cast<uint64_t>(std::floor(n_hat));
                    double frac = n_hat - static_cast<double>(n_coll);
                    double a_sum = 0.0;
                    double add_rem = frac / static_cast<double>(ns);
                    for (size_t k = idx; k < idx + ns; ++k) {
                        p[k].rem += add_rem;
                        a_sum += p[k].rem;
                    }
                    if (a_sum >= 1.0) {
                        uint64_t extra = static_cast<uint64_t>(std::floor(a_sum));
                        n_coll += extra;
                        double sub_rem = static_cast<double>(extra) / static_cast<double>(ns);
                        for (size_t k = idx; k < idx + ns; ++k) p[k].rem -= sub_rem;
                    }

                    for (uint64_t c = 0; c < n_coll; ++c) {
                        size_t a = idx + (rng.next_u64() % ns);
                        size_t b_off = 1 + (rng.next_u64() % (ns - 1));
                        size_t b = idx + ((a - idx + b_off) % ns);
                        double vta = p[a].l / p[a].r;
                        double vtb = p[b].l / p[b].r;
                        double phia = 2.0 * PI * rng.uniform();
                        double phib = 2.0 * PI * rng.uniform();
                        double vax = p[a].vr, vay = vta * std::cos(phia), vaz = vta * std::sin(phia);
                        double vbx = p[b].vr, vby = vtb * std::cos(phib), vbz = vtb * std::sin(phib);
                        double dvx = vbx - vax, dvy = vby - vay, dvz = vbz - vaz;
                        double v_rel = std::sqrt(dvx * dvx + dvy * dvy + dvz * dvz);
                        if (rng.uniform() * v_rel_max < v_rel) {
                            double vcmx = 0.5 * (vax + vbx);
                            double vcmy = 0.5 * (vay + vby);
                            double vcmz = 0.5 * (vaz + vbz);
                            double mu = 2.0 * rng.uniform() - 1.0;
                            double sin_t = std::sqrt(std::max(1.0 - mu * mu, 0.0));
                            double phi = 2.0 * PI * rng.uniform();
                            double half_vr = 0.5 * v_rel;
                            double ex = mu, ey = sin_t * std::cos(phi), ez = sin_t * std::sin(phi);
                            double vax_n = vcmx + half_vr * ex;
                            double vay_n = vcmy + half_vr * ey;
                            double vaz_n = vcmz + half_vr * ez;
                            double vbx_n = vcmx - half_vr * ex;
                            double vby_n = vcmy - half_vr * ey;
                            double vbz_n = vcmz - half_vr * ez;
                            p[a].vr = vax_n;
                            p[a].l = p[a].r * std::hypot(vay_n, vaz_n);
                            p[b].vr = vbx_n;
                            p[b].l = p[b].r * std::hypot(vby_n, vbz_n);
                            ++n_coll_cum;
                        }
                    }
                }
                idx += ns;
            }
        }

        // 5. Recompute potentials & energy
        double E_now = 0.0, K_now = 0.0, W_now = 0.0;
        compute_potentials(p, mp, cfg.Mb, cfg.rH, phi_tot, E_now, K_now, W_now);
        double dE_rel = (E_now - E0) / std::fabs(E0);
        if (std::fabs(dE_rel) > max_abs_dE) max_abs_dE = std::fabs(dE_rel);

        prev_t = t;
        t += dt;
        ++step;

        if (step % 20 == 0 || t >= next_hist_t || t >= t_end) {
            measure_core(p, mp, cfg.n_core_inner, rho0, rc, vc);
            if (rho0 < rho0_min) {
                rho0_min = rho0;
                t_max_core = t;
            }
            if (t_n3 < 0.0 && prev_rho0 < 1e3 && rho0 >= 1e3 && t > t_max_core) {
                double f = (std::log10(1e3) - std::log10(prev_rho0)) /
                           std::max(std::log10(rho0) - std::log10(prev_rho0), 1e-30);
                t_n3 = prev_t + f * (t - prev_t);
            }
            if (t_n4 < 0.0 && prev_rho0 < 1e4 && rho0 >= 1e4 && t > t_max_core) {
                double f = (std::log10(1e4) - std::log10(prev_rho0)) /
                           std::max(std::log10(rho0) - std::log10(prev_rho0), 1e-30);
                t_n4 = prev_t + f * (t - prev_t);
            }
            hist << step << " " << t << " " << (t / t_core) << " " << (t / t0) << " "
                 << rho0 << " " << rc << " " << vc << " " << r_fail << " "
                 << dE_rel << " " << max_abs_dE << " " << n_coll_cum << " "
                 << n_coll_exp_cum << " " << n_lc_cum << " " << p.size() << " " << dt << "\n";
            next_hist_t = t + hist_dt;

            if (!saved_half_t && t >= 0.5 * t_end) {
                write_profile(cfg.out_dir + "/" + cfg.tag + "_prof_mid.txt", p, mp, t, t0, rho0, rc, vc, r_fail, dE_rel, cfg.n_prof_bins);
                saved_half_t = true;
            }
            if (!saved_300 && rho0 >= 300.0 && t > t_max_core) {
                write_profile(cfg.out_dir + "/" + cfg.tag + "_prof_rho300.txt", p, mp, t, t0, rho0, rc, vc, r_fail, dE_rel, cfg.n_prof_bins);
                saved_300 = true;
            }
            if (!saved_1000 && rho0 >= 1000.0 && t > t_max_core) {
                write_profile(cfg.out_dir + "/" + cfg.tag + "_prof_rho1000.txt", p, mp, t, t0, rho0, rc, vc, r_fail, dE_rel, cfg.n_prof_bins);
                saved_1000 = true;
            }
            if (!saved_3000 && rho0 >= 3000.0 && t > t_max_core) {
                write_profile(cfg.out_dir + "/" + cfg.tag + "_prof_rho3000.txt", p, mp, t, t0, rho0, rc, vc, r_fail, dE_rel, cfg.n_prof_bins);
                saved_3000 = true;
            }
            if (!saved_10000 && rho0 >= 10000.0 && t > t_max_core) {
                write_profile(cfg.out_dir + "/" + cfg.tag + "_prof_rho10000.txt", p, mp, t, t0, rho0, rc, vc, r_fail, dE_rel, cfg.n_prof_bins);
                saved_10000 = true;
            }
            prev_rho0 = rho0;

            if (cfg.sigma_tilde > 0.0 && rho0 >= cfg.target_rhoc && t > t_max_core) {
                break;
            }
        }
    }

    double E_fin = 0.0, K_fin = 0.0, W_fin = 0.0;
    compute_potentials(p, mp, cfg.Mb, cfg.rH, phi_tot, E_fin, K_fin, W_fin);
    double dE_fin = (E_fin - E0) / std::fabs(E0);
    measure_core(p, mp, cfg.n_core_inner, rho0, rc, vc);
    write_profile(cfg.out_dir + "/" + cfg.tag + "_prof_final.txt", p, mp, t, t0, rho0, rc, vc, r_fail, dE_fin, cfg.n_prof_bins);

    std::ofstream sum(cfg.out_dir + "/" + cfg.tag + "_summary.txt");
    sum << std::setprecision(10);
    sum << "tag " << cfg.tag << "\n"
        << "N_p_init " << (p_old.empty() ? p.size() : p_old.size()) << "\n"
        << "N_p_final " << p.size() << "\n"
        << "sigma_tilde " << cfg.sigma_tilde << "\n"
        << "steps " << step << "\n"
        << "t_end_tcore " << (t / t_core) << "\n"
        << "t_end_t0 " << (t / t0) << "\n"
        << "t_max_core_t0 " << (t_max_core / t0) << "\n"
        << "rho0_min " << rho0_min << "\n"
        << "rho0_final " << rho0 << "\n"
        << "r_core_final " << rc << "\n"
        << "v_core_final " << vc << "\n"
        << "r_fail_final " << r_fail << "\n"
        << "t3_t0 " << (t_n3 > 0 ? t_n3 / t0 : -1.0) << "\n"
        << "t4_t0 " << (t_n4 > 0 ? t_n4 / t0 : -1.0) << "\n"
        << "max_abs_dE_E0 " << max_abs_dE << "\n"
        << "final_dE_E0 " << dE_fin << "\n"
        << "n_coll_cum " << n_coll_cum << "\n"
        << "n_coll_exp_cum " << n_coll_exp_cum << "\n"
        << "scatter_ratio " << (n_coll_exp_cum > 0 ? n_coll_cum / n_coll_exp_cum : 0.0) << "\n"
        << "n_lc_cum " << n_lc_cum << "\n";

    std::cout << "[" << cfg.tag << "] steps=" << step
              << " t/t0=" << (t / t0) << " t/tcore=" << (t / t_core)
              << " rho0=" << rho0 << " t3/t0=" << (t_n3 > 0 ? t_n3 / t0 : -1.0)
              << " max|dE/E0|=" << max_abs_dE
              << " scat_ratio=" << (n_coll_exp_cum > 0 ? n_coll_cum / n_coll_exp_cum : 0.0)
              << " r_fail=" << r_fail << " n_lc=" << n_lc_cum << "\n";
    return 0;
}
