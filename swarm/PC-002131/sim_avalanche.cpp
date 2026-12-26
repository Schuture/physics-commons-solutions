// sim_avalanche.cpp — Exact observation-operator simulator for PC-002131
// Stationary subcritical branching process with immigration -> filter -> additive
// Gaussian noise at fixed sampling cadence -> one event at argmax of each
// contiguous excursion above amplitude cutoff -> consecutive nonempty bins of
// width Delta_t (size = event count, duration = n_bins * Delta_t).
//
// Also implements:
//   - exact single-immigrant lineage statistics (ground truth)
//   - zero-threshold unfiltered excursions of X_t > 0 (Pakes / BESQ limit)
//   - raw spike-count binning (comparison to 2109.10292 / standard spike avalanches)
//   - Pinheiro Neto et al. (1910.09984 Sec. 4.7) above-mean excursion-max variant
//   - Villegas et al. (1902.10465) excursion area above zero & above threshold
//   - binary & geometric offspring distributions (offspring sensitivity)
//   - Gaussian FIR & bandpass filter kernels (filter-kernel check)
//   - exact continuous-time pumped BP (2109.10292) with varying sampling cadence dt_s
//   - pure white Gaussian noise null (SNR = 0)
//
// Single-threaded, deterministic xoshiro256** PRNG.
// Build: g++ -O3 -std=c++17 sim_avalanche.cpp -o sim_avalanche

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <sys/stat.h>
#include <vector>

struct RNG {
    uint64_t s[4];
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    explicit RNG(uint64_t seed) {
        for (int i = 0; i < 4; ++i) {
            seed += 0x9e3779b97f4a7c15ULL;
            uint64_t z = seed;
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
        }
    }
    inline uint64_t next() {
        uint64_t r = rotl(s[1] * 5, 7) * 9;
        uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return r;
    }
    inline double uniform() { return (next() >> 11) * 0x1.0p-53; }
    inline double exp1() {
        double u = uniform();
        while (u <= 0.0) u = uniform();
        return -std::log(u);
    }
    bool hg = false;
    double sg = 0.0;
    inline double normal() {
        if (hg) { hg = false; return sg; }
        double u, v, r2;
        do {
            u = 2.0 * uniform() - 1.0;
            v = 2.0 * uniform() - 1.0;
            r2 = u * u + v * v;
        } while (r2 >= 1.0 || r2 == 0.0);
        double f = std::sqrt(-2.0 * std::log(r2) / r2);
        sg = v * f;
        hg = true;
        return u * f;
    }
    inline uint64_t poisson(double lam) {
        if (lam <= 0.0) return 0;
        if (lam < 16.0) {
            double L = std::exp(-lam), p = 1.0;
            uint64_t k = 0;
            do { ++k; p *= uniform(); } while (p > L);
            return k - 1;
        }
        // Hormann (1993) PTRD transformed rejection
        double slam = std::sqrt(lam), loglam = std::log(lam);
        double b = 0.931 + 2.53 * slam, a = -0.059 + 0.02483 * b;
        double ia = 1.1239 + 1.1328 / (b - 3.4), vr = 0.9277 - 3.6224 / (b - 2.0);
        while (true) {
            double U = uniform() - 0.5, V = uniform(), us = 0.5 - std::fabs(U);
            int64_t k = static_cast<int64_t>(std::floor((2.0 * a / us + b) * U + lam + 0.43));
            if (us >= 0.07 && V <= vr && k >= 0) return static_cast<uint64_t>(k);
            if (k < 0 || (us < 0.013 && V > us)) continue;
            if (std::log(V) + std::log(ia) - std::log(a / (us * us) + b) <=
                -lam + k * loglam - std::lgamma(static_cast<double>(k + 1)))
                return static_cast<uint64_t>(k);
        }
    }
    // Exact Binomial(n, p): direct for small n, geometric waiting for small nr, Hormann BTRD otherwise
    inline uint64_t binomial(uint64_t n, double p) {
        if (n == 0 || p <= 0.0) return 0;
        if (p >= 1.0) return n;
        if (n < 64) {
            uint64_t c = 0;
            for (uint64_t i = 0; i < n; ++i) if (uniform() < p) ++c;
            return c;
        }
        double r = (p <= 0.5) ? p : (1.0 - p);
        double nr = static_cast<double>(n) * r;
        if (nr < 16.0) {
            uint64_t c = 0;
            double g = std::log(1.0 - r);
            double pos = 0.0;
            while (true) {
                pos += std::floor(-exp1() / g) + 1.0;
                if (pos > static_cast<double>(n)) break;
                ++c;
            }
            return (p <= 0.5) ? c : (n - c);
        }
        double spq = std::sqrt(nr * (1.0 - r));
        double b = 1.15 + 2.53 * spq;
        double a = -0.0873 + 0.0248 * b + 0.01 * r;
        double c = nr + 0.5;
        double vr = 0.92 - 4.2 / b;
        double urvr = 0.86 * vr;
        double alpha = (2.83 + 5.1 / b) * spq;
        double lpq = std::log(r / (1.0 - r));
        int64_t m_mode = static_cast<int64_t>(std::floor((n + 1.0) * r));
        double h_mode = std::lgamma(m_mode + 1.0) + std::lgamma(n - m_mode + 1.0);
        while (true) {
            double v = uniform();
            if (v <= urvr) {
                double u = v / vr - 0.43;
                int64_t k = static_cast<int64_t>(std::floor((2.0 * a / (0.5 - std::fabs(u)) + b) * u + c));
                if (k >= 0 && k <= static_cast<int64_t>(n))
                    return (p <= 0.5) ? static_cast<uint64_t>(k) : (n - static_cast<uint64_t>(k));
            }
            double u;
            if (v >= vr) {
                u = uniform() - 0.5;
            } else {
                u = v / vr - 0.93;
                u = (u < 0 ? -0.5 : 0.5) - u;
                v = vr * uniform();
            }
            double us = 0.5 - std::fabs(u);
            int64_t k = static_cast<int64_t>(std::floor((2.0 * a / us + b) * u + c));
            if (k < 0 || k > static_cast<int64_t>(n)) continue;
            v = v * alpha / (a / (us * us) + b);
            double km = std::fabs(static_cast<double>(k - m_mode));
            if (km <= 15.0) {
                double f = 1.0;
                if (m_mode < k) {
                    for (int64_t i = m_mode + 1; i <= k; ++i) f *= ((n + 1.0 - i) / i) * (r / (1.0 - r));
                } else if (m_mode > k) {
                    for (int64_t i = k + 1; i <= m_mode; ++i) f *= (i / (n + 1.0 - i)) * ((1.0 - r) / r);
                }
                if (v <= f) return (p <= 0.5) ? static_cast<uint64_t>(k) : (n - static_cast<uint64_t>(k));
            } else {
                double lhs = std::log(v);
                double rhs = h_mode - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0) + (k - m_mode) * lpq;
                if (lhs <= rhs) return (p <= 0.5) ? static_cast<uint64_t>(k) : (n - static_cast<uint64_t>(k));
            }
        }
    }
    double gamma_shape(double alpha) {
        if (alpha <= 0.0) return 0.0;
        if (alpha < 1.0) return gamma_shape(alpha + 1.0) * std::pow(uniform(), 1.0 / alpha);
        double d = alpha - 1.0 / 3.0;
        double c = 1.0 / std::sqrt(9.0 * d);
        while (true) {
            double x, v;
            do { x = normal(); v = 1.0 + c * x; } while (v <= 0.0);
            v = v * v * v;
            double u = uniform();
            if (u < 1.0 - 0.0331 * x * x * x * x) return d * v;
            if (std::log(u) < 0.5 * x * x + d * (1.0 - v + std::log(v))) return d * v;
        }
    }
};

// Offspring step: returns sum_{j=1}^x xi_j + I_t
// offspring_type: 0=Poisson(m), 1=Binary {0,2} with P(2)=m/2, 2=Geom0(mean=m)
inline int64_t step_bpi(RNG& rng, int64_t x, double m, double h, int offspring_type) {
    if (offspring_type == 0) {
        return static_cast<int64_t>(rng.poisson(m * static_cast<double>(x) + h));
    } else if (offspring_type == 1) {
        uint64_t kids = 2ULL * rng.binomial(static_cast<uint64_t>(x), 0.5 * m);
        return static_cast<int64_t>(kids + rng.poisson(h));
    } else {
        uint64_t kids = 0;
        if (x > 0) {
            double lam = rng.gamma_shape(static_cast<double>(x)) * m;
            kids = rng.poisson(lam);
        }
        return static_cast<int64_t>(kids + rng.poisson(h));
    }
}

inline double offspring_var(double m, int offspring_type) {
    if (offspring_type == 0) return m;
    if (offspring_type == 1) return m * (2.0 - m);
    return m * (1.0 + m);
}

static void write_pmf_csv(const std::string& path, const std::vector<uint64_t>& hS,
                          uint64_t ovS, const std::vector<uint64_t>& hD, uint64_t ovD,
                          const std::vector<double>& sumS_by_D,
                          const std::vector<uint64_t>& hIEI) {
    std::ofstream f(path);
    f << "kind,val,count,sumS\n";
    for (size_t i = 1; i < hS.size(); ++i) if (hS[i]) f << "S," << i << "," << hS[i] << ",0\n";
    if (ovS) f << "S_ov,0," << ovS << ",0\n";
    for (size_t i = 1; i < hD.size(); ++i) if (hD[i]) f << "D," << i << "," << hD[i] << "," << sumS_by_D[i] << "\n";
    if (ovD) f << "D_ov,0," << ovD << ",0\n";
    for (size_t i = 1; i < hIEI.size(); ++i) if (hIEI[i]) f << "IEI," << i << "," << hIEI[i] << ",0\n";
}

struct SummaryRow {
    std::string group, label, offspring, filter, op_mode;
    double m, h, tau_f, tau_hp, noise_frac, z_req, theta, dt_mult, dt_samp;
    int64_t n_steps, dt_bins, phase_shift;
    uint64_t seed;
    double mu_y, std_y, std_z, p_zero, p_above;
    uint64_t n_ev, n_av, max_S, max_D, cap_violations;
    double mean_iei, cv_iei, mean_S, mean_D, max_S_over_D_ratio;
    double tau_1, tau_3, ks_s3, tau_w, ks_sw, alp_1, alp_2, ks_d2, alp_w, ks_dw, gam_2_10, gam_2_30;
};

static double zeta_approx(double alpha, int xmin) {
    const int M = 200;
    double s = 0.0;
    int hi = std::max(xmin, M);
    for (int k = xmin; k < hi; ++k) s += std::pow(static_cast<double>(k), -alpha);
    double xm = hi - 0.5;
    s += std::pow(xm, 1.0 - alpha) / (alpha - 1.0);
    s -= (alpha / 24.0) * std::pow(xm, -alpha - 1.0);
    return s;
}

static double mle_untrunc(const std::vector<uint64_t>& h, int xmin) {
    uint64_t n = 0; double slog = 0.0;
    for (size_t x = xmin; x < h.size(); ++x) if (h[x]) { n += h[x]; slog += h[x] * std::log(static_cast<double>(x)); }
    if (n < 50) return NAN;
    double target = slog / n;
    auto f = [&](double a) {
        double da = 1e-4;
        return -(std::log(zeta_approx(a + da, xmin)) - std::log(zeta_approx(a - da, xmin))) / (2.0 * da) - target;
    };
    double lo = 1.01, hi = 6.5;
    if (f(lo) < 0) return lo;
    if (f(hi) > 0) return hi;
    for (int it = 0; it < 48; ++it) {
        double mid = 0.5 * (lo + hi);
        if (f(mid) > 0) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

static double ks_untrunc(const std::vector<uint64_t>& h, int xmin, double alpha) {
    if (!std::isfinite(alpha)) return NAN;
    uint64_t n = 0;
    for (size_t x = xmin; x < h.size(); ++x) n += h[x];
    if (n < 50) return NAN;
    double Z = zeta_approx(alpha, xmin);
    double ecdf = 0.0, mcdf = 0.0, md = 0.0;
    size_t xmax = h.size();
    while (xmax > static_cast<size_t>(xmin) && h[xmax - 1] == 0) xmax--;
    for (size_t x = xmin; x < xmax; ++x) {
        ecdf += static_cast<double>(h[x]) / n;
        mcdf += std::pow(static_cast<double>(x), -alpha) / Z;
        md = std::max(md, std::fabs(ecdf - mcdf));
    }
    return md;
}

static double mle_trunc(const std::vector<uint64_t>& h, int xmin, int xmax) {
    int hi = std::min(xmax, static_cast<int>(h.size()) - 1);
    uint64_t n = 0; double slog = 0.0;
    for (int x = xmin; x <= hi; ++x) if (h[x]) { n += h[x]; slog += h[x] * std::log(static_cast<double>(x)); }
    if (n < 50) return NAN;
    double target = slog / n;
    auto mlog = [&](double a) {
        double num = 0.0, den = 0.0;
        for (int x = xmin; x <= hi; ++x) {
            double lx = std::log(static_cast<double>(x));
            double w = std::exp(-a * lx);
            num += w * lx; den += w;
        }
        return num / den;
    };
    double lo = -1.0, hi_a = 6.5;
    for (int it = 0; it < 48; ++it) {
        double mid = 0.5 * (lo + hi_a);
        if (mlog(mid) > target) lo = mid; else hi_a = mid;
    }
    return 0.5 * (lo + hi_a);
}

static double ks_trunc(const std::vector<uint64_t>& h, int xmin, int xmax, double alpha) {
    if (!std::isfinite(alpha)) return NAN;
    int hi = std::min(xmax, static_cast<int>(h.size()) - 1);
    uint64_t n = 0; double Z = 0.0;
    for (int x = xmin; x <= hi; ++x) { n += h[x]; Z += std::pow(static_cast<double>(x), -alpha); }
    if (n < 50) return NAN;
    double ecdf = 0.0, mcdf = 0.0, md = 0.0;
    for (int x = xmin; x <= hi; ++x) {
        ecdf += static_cast<double>(h[x]) / n;
        mcdf += std::pow(static_cast<double>(x), -alpha) / Z;
        md = std::max(md, std::fabs(ecdf - mcdf));
    }
    return md;
}

static double fit_gamma(const std::vector<double>& sumS, const std::vector<uint64_t>& cntD, int lo, int hi) {
    double sx = 0, sy = 0, sxx = 0, sxy = 0; int k = 0;
    int top = std::min(hi, static_cast<int>(cntD.size()) - 1);
    for (int d = lo; d <= top; ++d) {
        if (cntD[d] >= 25) {
            double lx = std::log(static_cast<double>(d));
            double ly = std::log(sumS[d] / static_cast<double>(cntD[d]));
            sx += lx; sy += ly; sxx += lx * lx; sxy += lx * ly;
            k++;
        }
    }
    if (k < 3) return NAN;
    return (k * sxy - sx * sy) / (k * sxx - sx * sx);
}

static void write_header(std::ofstream& out) {
    out << "group,label,offspring,filter,op_mode,m,h,tau_f,tau_hp,noise_frac,z_req,theta,dt_mult,dt_samp,"
           "n_steps,dt_bins,phase_shift,seed,mu_y,std_y,std_z,p_zero,p_above,n_ev,n_av,max_S,max_D,"
           "cap_violations,mean_iei,cv_iei,mean_S,mean_D,max_S_over_D_ratio,"
           "tau_1,tau_3,ks_s3,tau_w,ks_sw,alp_1,alp_2,ks_d2,alp_w,ks_dw,gam_2_10,gam_2_30\n";
}

static void write_row(std::ofstream& out, const SummaryRow& r) {
    char buf[1024];
    std::snprintf(buf, sizeof(buf),
        "%s,%s,%s,%s,%s,%.6f,%.6f,%.3f,%.3f,%.4f,%.3f,%.4f,%.4f,%.4f,"
        "%lld,%lld,%lld,%llu,%.5f,%.5f,%.5f,%.6f,%.6f,%llu,%llu,%llu,%llu,"
        "%llu,%.5f,%.5f,%.5f,%.5f,%.5f,"
        "%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n",
        r.group.c_str(), r.label.c_str(), r.offspring.c_str(), r.filter.c_str(), r.op_mode.c_str(),
        r.m, r.h, r.tau_f, r.tau_hp, r.noise_frac, r.z_req, r.theta, r.dt_mult, r.dt_samp,
        (long long)r.n_steps, (long long)r.dt_bins, (long long)r.phase_shift, (unsigned long long)r.seed,
        r.mu_y, r.std_y, r.std_z, r.p_zero, r.p_above,
        (unsigned long long)r.n_ev, (unsigned long long)r.n_av,
        (unsigned long long)r.max_S, (unsigned long long)r.max_D,
        (unsigned long long)r.cap_violations,
        r.mean_iei, r.cv_iei, r.mean_S, r.mean_D, r.max_S_over_D_ratio,
        r.tau_1, r.tau_3, r.ks_s3, r.tau_w, r.ks_sw,
        r.alp_1, r.alp_2, r.ks_d2, r.alp_w, r.ks_dw, r.gam_2_10, r.gam_2_30);
    out << buf;
}

static const char* off_name(int t) { return t == 0 ? "poisson" : (t == 1 ? "binary" : "geom"); }

// Preserve the original summary (including its caps and group-dependent
// fitting ranges) for auditing. Also export lossless control histograms for
// re-fitting all controls on the same supports as the observation runs.
static void write_control(std::ostream& out, const char* label,
                          const std::vector<uint64_t>& hS,
                          const std::vector<uint64_t>& extraS,
                          const std::vector<uint64_t>& hD,
                          const std::vector<double>& sumS) {
    for (size_t i = 1; i < hS.size(); ++i)
        if (hS[i]) out << label << ",S," << i << "," << hS[i] << ",0\n";
    for (auto s : extraS) out << label << ",S," << s << ",1,0\n";
    for (size_t i = 1; i < hD.size(); ++i)
        if (hD[i]) out << label << ",D," << i << "," << hD[i] << ","
                        << static_cast<uint64_t>(sumS[i]) << "\n";
}

static void run_true_lineages(std::ofstream& out, const std::string& pmf_dir,
                              double m, int off_type, int64_t n_lin, uint64_t seed, std::ostream& control) {
    std::vector<uint64_t> extraS;
    RNG rng(seed);
    std::vector<uint64_t> hS(100001, 0), hD(20001, 0), cntD(20001, 0), hIEI(10, 0);
    std::vector<double> sumS(20001, 0.0);
    uint64_t ovS = 0, ovD = 0, maxS = 0, maxD = 0;
    double totS = 0, totD = 0;
    for (int64_t i = 0; i < n_lin; ++i) {
        int64_t x = 1;
        uint64_t s = 1, d = 1;
        while (true) {
            x = step_bpi(rng, x, m, 0.0, off_type);
            if (x == 0) break;
            s += static_cast<uint64_t>(x);
            d++;
        }
        if (s < hS.size()) hS[s]++; else { ovS++; extraS.push_back(s); }
        if (d < hD.size()) { hD[d]++; sumS[d] += s; cntD[d]++; } else ovD++;
        if (s > maxS) maxS = s;
        if (d > maxD) maxD = d;
        totS += s; totD += d;
    }
    char lbl[64];
    std::snprintf(lbl, sizeof(lbl), "true_lin_%s_m%.4f", off_name(off_type), m);
    write_pmf_csv(pmf_dir + "/" + lbl + ".csv", hS, ovS, hD, ovD, sumS, hIEI);
    SummaryRow r{};
    r.group = "true_lineage"; r.label = lbl; r.offspring = off_name(off_type);
    r.filter = "none"; r.op_mode = "true_lineage";
    r.m = m; r.h = 0.0; r.dt_samp = 1.0; r.n_steps = n_lin; r.dt_bins = 1; r.seed = seed;
    r.n_ev = static_cast<uint64_t>(totS); r.n_av = static_cast<uint64_t>(n_lin);
    r.max_S = maxS; r.max_D = maxD;
    r.mean_S = totS / n_lin; r.mean_D = totD / n_lin;
    r.tau_1 = mle_untrunc(hS, 1); r.tau_3 = mle_untrunc(hS, 3); r.ks_s3 = ks_untrunc(hS, 3, r.tau_3);
    r.tau_w = mle_trunc(hS, 10, 5000); r.ks_sw = ks_trunc(hS, 10, 5000, r.tau_w);
    r.alp_1 = mle_untrunc(hD, 1); r.alp_2 = mle_untrunc(hD, 2); r.ks_d2 = ks_untrunc(hD, 2, r.alp_2);
    r.alp_w = mle_trunc(hD, 10, 300); r.ks_dw = ks_trunc(hD, 10, 300, r.alp_w);
    r.gam_2_10 = fit_gamma(sumS, cntD, 2, 10); r.gam_2_30 = fit_gamma(sumS, cntD, 5, 100);
    write_row(out, r);
    if (ovD != 0) std::abort(); // increase hD before extending the grid
    write_control(control, lbl, hS, extraS, hD, sumS);
}

static void run_zero_ex(std::ofstream& out, const std::string& pmf_dir, bool save_pmf,
                        double m, double h, int off_type, int64_t n_steps, uint64_t seed) {
    RNG rng(seed);
    double mu_th = h / (1.0 - m);
    int64_t x = static_cast<int64_t>(std::llround(mu_th));
    int64_t n_burn = std::min<int64_t>(500000, static_cast<int64_t>(25.0 / (1.0 - m)));
    for (int64_t t = 0; t < n_burn; ++t) x = step_bpi(rng, x, m, h, off_type);

    std::vector<uint64_t> hS(100001, 0), hD(50001, 0), cntD(50001, 0), hIEI(10, 0);
    std::vector<double> sumS(50001, 0.0);
    uint64_t ovS = 0, ovD = 0, nav = 0, maxS = 0, maxD = 0, zero_cnt = 0;
    double totS = 0, totD = 0;
    bool in_ex = (x > 0);
    uint64_t curS = in_ex ? static_cast<uint64_t>(x) : 0, curD = in_ex ? 1 : 0;
    for (int64_t t = 0; t < n_steps; ++t) {
        x = step_bpi(rng, x, m, h, off_type);
        if (x == 0) zero_cnt++;
        if (x > 0) {
            if (!in_ex) { in_ex = true; curS = static_cast<uint64_t>(x); curD = 1; }
            else { curS += static_cast<uint64_t>(x); curD++; }
        } else if (in_ex) {
            if (curS < hS.size()) hS[curS]++; else ovS++;
            if (curD < hD.size()) { hD[curD]++; sumS[curD] += curS; cntD[curD]++; } else ovD++;
            if (curS > maxS) maxS = curS;
            if (curD > maxD) maxD = curD;
            totS += curS; totD += curD; nav++;
            in_ex = false;
        }
    }
    char lbl[80];
    std::snprintf(lbl, sizeof(lbl), "zex_%s_m%.4f_h%.3f", off_name(off_type), m, h);
    if (save_pmf) write_pmf_csv(pmf_dir + "/" + lbl + ".csv", hS, ovS, hD, ovD, sumS, hIEI);
    SummaryRow r{};
    r.group = "zero_excursion"; r.label = lbl; r.offspring = off_name(off_type);
    r.filter = "none"; r.op_mode = "zero_ex";
    r.m = m; r.h = h; r.dt_samp = 1.0; r.n_steps = n_steps; r.dt_bins = 1; r.seed = seed;
    r.mu_y = mu_th; r.p_zero = static_cast<double>(zero_cnt) / n_steps;
    r.p_above = 1.0 - r.p_zero;
    r.n_ev = static_cast<uint64_t>(totS); r.n_av = nav;
    r.max_S = maxS; r.max_D = maxD;
    r.mean_S = totS / nav; r.mean_D = totD / nav;
    int s_hi = std::clamp(static_cast<int>(0.1 / ((1.0 - m) * (1.0 - m))), 100, 30000);
    int d_hi = std::clamp(static_cast<int>(0.2 / (1.0 - m)), 30, 500);
    r.tau_1 = mle_untrunc(hS, 1); r.tau_3 = mle_untrunc(hS, 3); r.ks_s3 = ks_untrunc(hS, 3, r.tau_3);
    r.tau_w = mle_trunc(hS, 15, s_hi); r.ks_sw = ks_trunc(hS, 15, s_hi, r.tau_w);
    r.alp_1 = mle_untrunc(hD, 1); r.alp_2 = mle_untrunc(hD, 2); r.ks_d2 = ks_untrunc(hD, 2, r.alp_2);
    r.alp_w = mle_trunc(hD, 20, d_hi); r.ks_dw = ks_trunc(hD, 20, d_hi, r.alp_w);
    r.gam_2_10 = fit_gamma(sumS, cntD, 2, 10); r.gam_2_30 = fit_gamma(sumS, cntD, 10, d_hi);
    write_row(out, r);
}

static void run_raw_bin(std::ofstream& out, const std::string& pmf_dir, bool save_pmf,
                        double m, double h, int64_t dt_bins, int64_t n_steps, uint64_t seed, std::ostream& control) {
    std::vector<uint64_t> extraS;
    RNG rng(seed);
    double mu_th = h / (1.0 - m);
    int64_t x = static_cast<int64_t>(std::llround(mu_th));
    int64_t n_burn = std::min<int64_t>(500000, static_cast<int64_t>(25.0 / (1.0 - m)));
    for (int64_t t = 0; t < n_burn; ++t) x = step_bpi(rng, x, m, h, 0);

    std::vector<uint64_t> hS(100001, 0), hD(50001, 0), cntD(50001, 0), hIEI(10, 0);
    std::vector<double> sumS(50001, 0.0);
    uint64_t ovS = 0, ovD = 0, nav = 0, maxS = 0, maxD = 0, tot_sp = 0;
    double totS = 0, totD = 0;
    uint64_t curS = 0; int64_t prev_b = -10, start_b = 0;
    for (int64_t t = 0; t < n_steps; ++t) {
        x = step_bpi(rng, x, m, h, 0);
        if (x > 0) {
            tot_sp += static_cast<uint64_t>(x);
            int64_t b = t / dt_bins;
            if (curS == 0) { start_b = prev_b = b; curS = static_cast<uint64_t>(x); }
            else if (b == prev_b) { curS += static_cast<uint64_t>(x); }
            else if (b == prev_b + 1) { prev_b = b; curS += static_cast<uint64_t>(x); }
            else {
                uint64_t d = static_cast<uint64_t>(prev_b - start_b + 1);
                if (curS < hS.size()) hS[curS]++; else { ovS++; extraS.push_back(curS); }
                if (d < hD.size()) { hD[d]++; sumS[d] += curS; cntD[d]++; } else ovD++;
                if (curS > maxS) maxS = curS;
                if (d > maxD) maxD = d;
                totS += curS; totD += d; nav++;
                start_b = prev_b = b; curS = static_cast<uint64_t>(x);
            }
        }
    }
    char lbl[80];
    std::snprintf(lbl, sizeof(lbl), "raw_m%.4f_h%.4f_dt%lld", m, h, (long long)dt_bins);
    if (save_pmf) write_pmf_csv(pmf_dir + "/" + lbl + ".csv", hS, ovS, hD, ovD, sumS, hIEI);
    SummaryRow r{};
    r.group = "raw_spike_bin"; r.label = lbl; r.offspring = "poisson";
    r.filter = "none"; r.op_mode = "raw_spike_bin";
    r.m = m; r.h = h; r.dt_samp = 1.0; r.n_steps = n_steps; r.dt_bins = dt_bins; r.seed = seed;
    r.mu_y = mu_th; r.n_ev = tot_sp; r.n_av = nav; r.max_S = maxS; r.max_D = maxD;
    r.mean_iei = static_cast<double>(n_steps) / std::max<uint64_t>(1, tot_sp);
    r.mean_S = totS / nav; r.mean_D = totD / nav;
    r.tau_1 = mle_untrunc(hS, 1); r.tau_3 = mle_untrunc(hS, 3); r.ks_s3 = ks_untrunc(hS, 3, r.tau_3);
    r.tau_w = mle_trunc(hS, 5, 2000); r.ks_sw = ks_trunc(hS, 5, 2000, r.tau_w);
    r.alp_1 = mle_untrunc(hD, 1); r.alp_2 = mle_untrunc(hD, 2); r.ks_d2 = ks_untrunc(hD, 2, r.alp_2);
    r.alp_w = mle_trunc(hD, 5, 200); r.ks_dw = ks_trunc(hD, 5, 200, r.alp_w);
    r.gam_2_10 = fit_gamma(sumS, cntD, 2, 10); r.gam_2_30 = fit_gamma(sumS, cntD, 5, 100);
    write_row(out, r);
    if (ovD != 0) std::abort(); // increase hD before extending the grid
    write_control(control, lbl, hS, extraS, hD, sumS);
}

struct ObsCfg {
    std::string group, label, filter = "none", op_mode = "exact";
    int off_type = 0;
    double m = 0.995, h = 0.1, tau_f = 0.0, tau_hp = 0.0, noise_frac = 0.0;
    bool use_abs = false;
    double z_req = 0.0, abs_theta = 0.0;
    int64_t n_steps = 30000000;
    uint64_t seed = 42;
    std::vector<double> dt_mults = {1.0};
    std::vector<int64_t> dt_abs = {};
    int64_t phase_shift = 0;
    bool save_pmf_at_1x = false;
    bool check_multi_phase = false;
};

static void run_obs(std::ofstream& out, const std::string& pmf_dir, const ObsCfg& cfg) {
    RNG rng(cfg.seed);
    double sig2_xi = offspring_var(cfg.m, cfg.off_type);
    double mu_th = cfg.h / (1.0 - cfg.m);
    double var_x_th = cfg.h * (1.0 - cfg.m + sig2_xi) / ((1.0 - cfg.m) * (1.0 - cfg.m * cfg.m));
    double a_lp = (cfg.filter != "none" && cfg.tau_f > 0.0) ? (1.0 - std::exp(-1.0 / cfg.tau_f)) : 1.0;
    double a_hp = (cfg.filter == "bandpass" && cfg.tau_hp > 0.0) ? (1.0 - std::exp(-1.0 / cfg.tau_hp)) : 0.0;

    std::vector<double> gkern, xring;
    size_t gpos = 0;
    if (cfg.filter == "gauss" && cfg.tau_f > 0.0) {
        int len = std::min(501, std::max(3, static_cast<int>(std::ceil(6.0 * cfg.tau_f))));
        if (len % 2 == 0) len++;
        gkern.resize(len);
        double half = 0.5 * (len - 1), sumk = 0.0;
        for (int i = 0; i < len; ++i) {
            double d = (i - half) / cfg.tau_f;
            gkern[i] = std::exp(-0.5 * d * d);
            sumk += gkern[i];
        }
        for (double& w : gkern) w /= sumk;
        xring.assign(len, mu_th);
    }

    int64_t x = static_cast<int64_t>(std::llround(mu_th));
    double y = mu_th, hp_s = mu_th;
    auto filter_step = [&](int64_t xn) -> double {
        if (cfg.filter == "none") return static_cast<double>(xn);
        if (cfg.filter == "gauss" && !gkern.empty()) {
            xring[gpos] = static_cast<double>(xn);
            double acc = 0.0;
            size_t L = gkern.size();
            for (size_t i = 0; i < L; ++i) {
                size_t idx = (gpos + L - i) % L;
                acc += gkern[i] * xring[idx];
            }
            gpos = (gpos + 1) % L;
            return acc;
        }
        y = (1.0 - a_lp) * y + a_lp * static_cast<double>(xn);
        if (cfg.filter == "bandpass" && a_hp > 0.0) {
            hp_s = (1.0 - a_hp) * hp_s + a_hp * y;
            return y - hp_s;
        }
        return y;
    };

    double mu_y = 0.0, std_y = 1.0, std_z = 1.0, sigma_eta = 0.0, theta = cfg.z_req;
    if (cfg.op_mode != "white_noise") {
        int64_t n_burn = std::min<int64_t>(600000, static_cast<int64_t>(25.0 / (1.0 - cfg.m)));
        if (a_hp > 0.0) n_burn = std::max<int64_t>(n_burn, static_cast<int64_t>(6.0 * cfg.tau_hp));
        for (int64_t t = 0; t < n_burn; ++t) {
            x = step_bpi(rng, x, cfg.m, cfg.h, cfg.off_type);
            filter_step(x);
        }
        if (cfg.filter == "none") {
            mu_y = mu_th;
            std_y = std::sqrt(var_x_th);
        } else if (cfg.filter == "exp" && cfg.tau_f > 0.0) {
            double r_f = 1.0 - a_lp;
            mu_y = mu_th;
            double var_y = var_x_th * a_lp * (1.0 + r_f * cfg.m) / ((2.0 - a_lp) * (1.0 - r_f * cfg.m));
            std_y = std::sqrt(var_y);
        } else {
            int64_t n_cal = std::min<int64_t>(cfg.n_steps, 2000000);
            double sy = 0.0, sy2 = 0.0;
            for (int64_t t = 0; t < n_cal; ++t) {
                x = step_bpi(rng, x, cfg.m, cfg.h, cfg.off_type);
                double sig = filter_step(x);
                sy += sig; sy2 += sig * sig;
            }
            mu_y = sy / n_cal;
            std_y = std::sqrt(std::max(1e-12, sy2 / n_cal - mu_y * mu_y));
        }
        sigma_eta = cfg.noise_frac * std_y;
        std_z = std::sqrt(std_y * std_y + sigma_eta * sigma_eta);
        theta = cfg.use_abs ? cfg.abs_theta : (mu_y + cfg.z_req * std_z);
    }

    std::vector<int64_t> ev;
    ev.reserve(std::min<int64_t>(cfg.n_steps / 4 + 100, 12000000));
    bool in_ex = false;
    double ex_max = -1e300;
    int64_t ex_arg = -1;
    uint64_t zero_cnt = 0, above_cnt = 0;
    for (int64_t t = 0; t < cfg.n_steps; ++t) {
        double zval;
        if (cfg.op_mode == "white_noise") {
            zval = rng.normal();
        } else {
            x = step_bpi(rng, x, cfg.m, cfg.h, cfg.off_type);
            if (x == 0) zero_cnt++;
            double sig = filter_step(x);
            zval = sig + (sigma_eta > 0.0 ? sigma_eta * rng.normal() : 0.0);
        }
        if (zval > theta) above_cnt++;
        if (cfg.op_mode == "spitzner") {
            if (zval > mu_y) {
                if (!in_ex) { in_ex = true; ex_max = zval; ex_arg = t; }
                else if (zval > ex_max) { ex_max = zval; ex_arg = t; }
            } else if (in_ex) {
                if (ex_max > theta) ev.push_back(ex_arg);
                in_ex = false;
            }
        } else {
            if (zval > theta) {
                if (!in_ex) { in_ex = true; ex_max = zval; ex_arg = t; }
                else if (zval > ex_max) { ex_max = zval; ex_arg = t; }
            } else if (in_ex) {
                ev.push_back(ex_arg);
                in_ex = false;
            }
        }
    }
    if (ev.size() < 200) {
        SummaryRow r{};
        r.group = cfg.group; r.label = cfg.label; r.offspring = off_name(cfg.off_type);
        r.filter = cfg.filter; r.op_mode = cfg.op_mode;
        r.m = cfg.m; r.h = cfg.h; r.tau_f = cfg.tau_f; r.tau_hp = cfg.tau_hp;
        r.noise_frac = cfg.noise_frac; r.z_req = cfg.z_req; r.theta = theta;
        r.dt_samp = 1.0; r.n_steps = cfg.n_steps; r.seed = cfg.seed;
        r.mu_y = mu_y; r.std_y = std_y; r.std_z = std_z;
        r.p_zero = static_cast<double>(zero_cnt) / cfg.n_steps;
        r.p_above = static_cast<double>(above_cnt) / cfg.n_steps;
        r.n_ev = ev.size();
        write_row(out, r);
        return;
    }

    double sum_iei = 0.0, sum_iei2 = 0.0;
    std::vector<uint64_t> hIEI(50001, 0);
    for (size_t i = 1; i < ev.size(); ++i) {
        int64_t d = ev[i] - ev[i - 1];
        double dd = static_cast<double>(d);
        sum_iei += dd; sum_iei2 += dd * dd;
        if (d < static_cast<int64_t>(hIEI.size())) hIEI[d]++;
    }
    double mean_iei = sum_iei / (ev.size() - 1);
    double cv_iei = std::sqrt(std::max(0.0, sum_iei2 / (ev.size() - 1) - mean_iei * mean_iei)) / mean_iei;

    std::vector<std::pair<int64_t, double>> dt_list;
    for (double mult : cfg.dt_mults) {
        int64_t dt = std::max<int64_t>(1, static_cast<int64_t>(std::llround(mult * mean_iei)));
        dt_list.push_back({dt, mult});
    }
    for (int64_t dt : cfg.dt_abs) dt_list.push_back({dt, static_cast<double>(dt) / mean_iei});

    for (size_t di = 0; di < dt_list.size(); ++di) {
        int64_t dt = dt_list[di].first;
        double mult_req = dt_list[di].second;
        int n_phases = (cfg.check_multi_phase && std::fabs(mult_req - 1.0) < 1e-9 && dt >= 4) ? 4 : 1;
        for (int ph = 0; ph < n_phases; ++ph) {
            int64_t shift = (n_phases == 1) ? cfg.phase_shift : (ph * (dt / n_phases));
            std::vector<uint64_t> hS(100001, 0), hD(50001, 0), cntD(50001, 0);
            std::vector<double> sumS(50001, 0.0);
            uint64_t ovS = 0, ovD = 0, nav = 0, maxS = 0, maxD = 0, cap_viol = 0;
            double totS = 0.0, totD = 0.0, max_ratio = 0.0;
            uint64_t curS = 0; int64_t prev_b = -1000000000LL, start_b = 0;
            auto emit = [&]() {
                uint64_t d = static_cast<uint64_t>(prev_b - start_b + 1);
                uint64_t cap = (d * static_cast<uint64_t>(dt) + 1ULL) / 2ULL;
                if (curS > cap) cap_viol++;
                double ratio = static_cast<double>(curS) / static_cast<double>(d * dt);
                if (ratio > max_ratio) max_ratio = ratio;
                if (curS < hS.size()) hS[curS]++; else ovS++;
                if (d < hD.size()) { hD[d]++; sumS[d] += curS; cntD[d]++; } else ovD++;
                if (curS > maxS) maxS = curS;
                if (d > maxD) maxD = d;
                totS += curS; totD += d; nav++;
            };
            for (int64_t t : ev) {
                int64_t b = (t + shift) / dt;
                if (curS == 0) { start_b = prev_b = b; curS = 1; }
                else if (b == prev_b) { curS++; }
                else if (b == prev_b + 1) { prev_b = b; curS++; }
                else { emit(); start_b = prev_b = b; curS = 1; }
            }
            if (curS > 0) emit();

            if (cfg.save_pmf_at_1x && std::fabs(mult_req - 1.0) < 1e-9 && ph == 0) {
                write_pmf_csv(pmf_dir + "/" + cfg.label + ".csv", hS, ovS, hD, ovD, sumS, hIEI);
            }

            SummaryRow r{};
            r.group = cfg.group; r.label = cfg.label; r.offspring = off_name(cfg.off_type);
            r.filter = cfg.filter; r.op_mode = cfg.op_mode;
            r.m = cfg.m; r.h = cfg.h; r.tau_f = cfg.tau_f; r.tau_hp = cfg.tau_hp;
            r.noise_frac = cfg.noise_frac; r.z_req = cfg.z_req; r.theta = theta;
            r.dt_mult = static_cast<double>(dt) / mean_iei;
            r.dt_samp = 1.0; r.n_steps = cfg.n_steps; r.dt_bins = dt; r.phase_shift = shift;
            r.seed = cfg.seed;
            r.mu_y = mu_y; r.std_y = std_y; r.std_z = std_z;
            r.p_zero = static_cast<double>(zero_cnt) / cfg.n_steps;
            r.p_above = static_cast<double>(above_cnt) / cfg.n_steps;
            r.n_ev = ev.size(); r.n_av = nav; r.max_S = maxS; r.max_D = maxD;
            r.cap_violations = cap_viol;
            r.mean_iei = mean_iei; r.cv_iei = cv_iei;
            r.mean_S = totS / nav; r.mean_D = totD / nav; r.max_S_over_D_ratio = max_ratio;
            r.tau_1 = mle_untrunc(hS, 1); r.tau_3 = mle_untrunc(hS, 3); r.ks_s3 = ks_untrunc(hS, 3, r.tau_3);
            r.tau_w = mle_trunc(hS, 3, 50); r.ks_sw = ks_trunc(hS, 3, 50, r.tau_w);
            r.alp_1 = mle_untrunc(hD, 1); r.alp_2 = mle_untrunc(hD, 2); r.ks_d2 = ks_untrunc(hD, 2, r.alp_2);
            r.alp_w = mle_trunc(hD, 2, 30); r.ks_dw = ks_trunc(hD, 2, 30, r.alp_w);
            r.gam_2_10 = fit_gamma(sumS, cntD, 2, 10); r.gam_2_30 = fit_gamma(sumS, cntD, 2, 30);
            write_row(out, r);
        }
    }
}

static void run_villegas_area(std::ofstream& out, const std::string& pmf_dir,
                              const std::string& label, double m, double h, double tau_f,
                              double z_req, int64_t n_steps, uint64_t seed) {
    RNG rng(seed);
    double mu_th = h / (1.0 - m);
    double var_x = h / ((1.0 - m) * (1.0 - m * m));
    double a_lp = (tau_f > 0.0) ? (1.0 - std::exp(-1.0 / tau_f)) : 1.0;
    double r_f = 1.0 - a_lp;
    double var_y = (tau_f > 0.0) ? var_x * a_lp * (1.0 + r_f * m) / ((2.0 - a_lp) * (1.0 - r_f * m)) : var_x;
    double std_y = std::sqrt(var_y);
    double theta = mu_th + z_req * std_y;
    int64_t x = static_cast<int64_t>(std::llround(mu_th));
    double y = mu_th;
    for (int64_t t = 0; t < std::min<int64_t>(500000, (int64_t)(25.0 / (1.0 - m))); ++t) {
        x = step_bpi(rng, x, m, h, 0);
        y = (1.0 - a_lp) * y + a_lp * x;
    }
    std::vector<uint64_t> hA0(100001, 0), hAT(100001, 0), hD(50001, 0), cntD(50001, 0);
    std::vector<double> sumA0(50001, 0.0), sumAT(50001, 0.0);
    uint64_t nav = 0, ov0 = 0, ovT = 0, ovD = 0;
    bool in_ex = false; double curA0 = 0.0, curAT = 0.0; uint64_t curD = 0;
    double unit = 0.5 * std_y;
    for (int64_t t = 0; t < n_steps; ++t) {
        x = step_bpi(rng, x, m, h, 0);
        y = (1.0 - a_lp) * y + a_lp * x;
        if (y > theta) {
            if (!in_ex) { in_ex = true; curA0 = y; curAT = y - theta; curD = 1; }
            else { curA0 += y; curAT += y - theta; curD++; }
        } else if (in_ex) {
            uint64_t i0 = static_cast<uint64_t>(curA0 / unit) + 1;
            uint64_t iT = static_cast<uint64_t>(curAT / unit) + 1;
            if (i0 < hA0.size()) hA0[i0]++; else ov0++;
            if (iT < hAT.size()) hAT[iT]++; else ovT++;
            if (curD < hD.size()) { hD[curD]++; sumA0[curD] += i0; sumAT[curD] += iT; cntD[curD]++; } else ovD++;
            nav++;
            in_ex = false;
        }
    }
    auto emit_area = [&](const std::string& mode, const std::vector<uint64_t>& hS,
                         [[maybe_unused]] uint64_t ovS, const std::vector<double>& sumS) {
        SummaryRow r{};
        r.group = "villegas_compare"; r.label = label + "_" + mode;
        r.offspring = "poisson"; r.filter = (tau_f > 0 ? "exp" : "none"); r.op_mode = mode;
        r.m = m; r.h = h; r.tau_f = tau_f; r.z_req = z_req; r.theta = theta;
        r.dt_samp = 1.0; r.n_steps = n_steps; r.dt_bins = 1; r.seed = seed;
        r.mu_y = mu_th; r.std_y = std_y; r.std_z = std_y; r.n_av = nav;
        r.tau_1 = mle_untrunc(hS, 1); r.tau_3 = mle_untrunc(hS, 10); r.ks_s3 = ks_untrunc(hS, 10, r.tau_3);
        r.tau_w = mle_trunc(hS, 20, 5000); r.ks_sw = ks_trunc(hS, 20, 5000, r.tau_w);
        r.alp_1 = mle_untrunc(hD, 1); r.alp_2 = mle_untrunc(hD, 5); r.ks_d2 = ks_untrunc(hD, 5, r.alp_2);
        r.alp_w = mle_trunc(hD, 10, 300); r.ks_dw = ks_trunc(hD, 10, 300, r.alp_w);
        r.gam_2_10 = fit_gamma(sumS, cntD, 10, 100); r.gam_2_30 = fit_gamma(sumS, cntD, 50, 300);
        write_row(out, r);
    };
    emit_area("area_above", hAT, ovT, sumAT);
    emit_area("area_zero", hA0, ov0, sumA0);
    std::vector<uint64_t> dummy_iei(2, 0);
    write_pmf_csv(pmf_dir + "/" + label + "_area_above.csv", hAT, ovT, hD, ovD, sumAT, dummy_iei);
    write_pmf_csv(pmf_dir + "/" + label + "_area_zero.csv", hA0, ov0, hD, ovD, sumA0, dummy_iei);
}

static void run_ct_pumped(std::ofstream& out, double r_over_s, double gamma_over_s,
                          double tau_f, double noise_frac, double z_req,
                          double dt_samp, double T_phys, uint64_t seed) {
    RNG rng(seed);
    double p0 = 0.5 * (1.0 + r_over_s);
    double gam = gamma_over_s;
    double mean_N = gam / r_over_s;
    double var_N = gam * p0 / (r_over_s * r_over_s);
    double tau_c = 1.0 / r_over_s;
    double var_Y = var_N * tau_c / (tau_c + tau_f);
    double std_Y = std::sqrt(var_Y);
    double sigma_eta = noise_frac * std_Y;
    double std_Z = std::sqrt(var_Y + sigma_eta * sigma_eta);
    double theta = mean_N + z_req * std_Z;

    int64_t n = static_cast<int64_t>(std::llround(mean_N));
    double y = mean_N;
    double t = 0.0;
    double t_end_burn = 25.0 * tau_c;
    double next_samp = t_end_burn + dt_samp;
    double t_end = t_end_burn + T_phys;

    std::vector<int64_t> ev;
    ev.reserve(5000000);
    bool in_ex = false; double ex_max = -1e300; int64_t ex_arg = -1;
    int64_t s_idx = 0;

    while (t < t_end) {
        double rate = gam + static_cast<double>(n);
        double dt_ev = rng.exp1() / rate;
        double t_new = t + dt_ev;
        while (t_new >= next_samp && next_samp <= t_end) {
            double ds = next_samp - t;
            if (tau_f > 0.0) y = n + (y - n) * std::exp(-ds / tau_f);
            else y = static_cast<double>(n);
            double zval = y + (sigma_eta > 0.0 ? sigma_eta * rng.normal() : 0.0);
            if (zval > theta) {
                if (!in_ex) { in_ex = true; ex_max = zval; ex_arg = s_idx; }
                else if (zval > ex_max) { ex_max = zval; ex_arg = s_idx; }
            } else if (in_ex) {
                ev.push_back(ex_arg);
                in_ex = false;
            }
            t = next_samp;
            next_samp += dt_samp;
            s_idx++;
        }
        double ds = t_new - t;
        if (tau_f > 0.0) y = n + (y - n) * std::exp(-ds / tau_f);
        else y = static_cast<double>(n);
        t = t_new;
        double u = rng.uniform() * rate;
        if (u < gam) n++;
        else if (u < gam + n * p0) n--;
        else n++;
    }
    if (ev.size() < 200) return;
    double sum_iei = 0.0, sum_iei2 = 0.0;
    for (size_t i = 1; i < ev.size(); ++i) {
        double dd = (ev[i] - ev[i - 1]) * dt_samp;
        sum_iei += dd; sum_iei2 += dd * dd;
    }
    double mean_iei = sum_iei / (ev.size() - 1);
    double cv_iei = std::sqrt(std::max(0.0, sum_iei2 / (ev.size() - 1) - mean_iei * mean_iei)) / mean_iei;
    int64_t dt_bins = std::max<int64_t>(1, static_cast<int64_t>(std::llround(mean_iei / dt_samp)));
    std::vector<uint64_t> hS(100001, 0), hD(50001, 0), cntD(50001, 0);
    std::vector<double> sumS(50001, 0.0);
    uint64_t nav = 0, maxS = 0, maxD = 0, curS = 0, cap_viol = 0;
    double totS = 0, totD = 0, max_ratio = 0;
    int64_t prev_b = -1000000000LL, start_b = 0;
    auto emit = [&]() {
        uint64_t d = static_cast<uint64_t>(prev_b - start_b + 1);
        uint64_t cap = (d * static_cast<uint64_t>(dt_bins) + 1ULL) / 2ULL;
        if (curS > cap) cap_viol++;
        double ratio = static_cast<double>(curS) / static_cast<double>(d * dt_bins);
        if (ratio > max_ratio) max_ratio = ratio;
        if (curS < hS.size()) hS[curS]++;
        if (d < hD.size()) { hD[d]++; sumS[d] += curS; cntD[d]++; }
        if (curS > maxS) maxS = curS;
        if (d > maxD) maxD = d;
        totS += curS; totD += d; nav++;
    };
    for (int64_t ti : ev) {
        int64_t b = ti / dt_bins;
        if (curS == 0) { start_b = prev_b = b; curS = 1; }
        else if (b == prev_b) curS++;
        else if (b == prev_b + 1) { prev_b = b; curS++; }
        else { emit(); start_b = prev_b = b; curS = 1; }
    }
    if (curS > 0) emit();
    char lbl[80];
    std::snprintf(lbl, sizeof(lbl), "ct_dts%.3f_nf%.2f", dt_samp, noise_frac);
    SummaryRow r{};
    r.group = "ct_pumped_cadence"; r.label = lbl; r.offspring = "ct_binary";
    r.filter = "exp"; r.op_mode = "exact";
    r.m = 1.0 - r_over_s; r.h = gamma_over_s; r.tau_f = tau_f;
    r.noise_frac = noise_frac; r.z_req = z_req; r.theta = theta;
    r.dt_mult = (dt_bins * dt_samp) / mean_iei; r.dt_samp = dt_samp;
    r.n_steps = s_idx; r.dt_bins = dt_bins; r.seed = seed;
    r.mu_y = mean_N; r.std_y = std_Y; r.std_z = std_Z;
    r.n_ev = ev.size(); r.n_av = nav; r.max_S = maxS; r.max_D = maxD;
    r.cap_violations = cap_viol;
    r.mean_iei = mean_iei; r.cv_iei = cv_iei;
    r.mean_S = totS / nav; r.mean_D = totD / nav; r.max_S_over_D_ratio = max_ratio;
    r.tau_1 = mle_untrunc(hS, 1); r.tau_3 = mle_untrunc(hS, 3); r.ks_s3 = ks_untrunc(hS, 3, r.tau_3);
    r.tau_w = mle_trunc(hS, 3, 50); r.ks_sw = ks_trunc(hS, 3, 50, r.tau_w);
    r.alp_1 = mle_untrunc(hD, 1); r.alp_2 = mle_untrunc(hD, 2); r.ks_d2 = ks_untrunc(hD, 2, r.alp_2);
    r.alp_w = mle_trunc(hD, 2, 30); r.ks_dw = ks_trunc(hD, 2, 30, r.alp_w);
    r.gam_2_10 = fit_gamma(sumS, cntD, 2, 10); r.gam_2_30 = fit_gamma(sumS, cntD, 2, 30);
    write_row(out, r);
}

int main(int argc, char** argv) {
    std::string out_dir = (argc > 1) ? argv[1] : "data";
    std::string pmf_dir = out_dir + "/pmf";
    mkdir(out_dir.c_str(), 0755);
    mkdir(pmf_dir.c_str(), 0755);
    bool controls_only = (argc > 2 && std::string(argv[2]) == "--controls");
    std::ofstream out(out_dir + (controls_only ? "/control_replay.csv" : "/summary.csv"));
    std::ofstream control(out_dir + "/control_hist.csv");
    if (!out || !control) return 1;
    control << "label,kind,val,count,sumS\n";
    write_header(out);

    fprintf(stderr, "[1/10] True lineages...\n");
    for (double m : {0.95, 0.99, 0.995, 0.999}) {
        run_true_lineages(out, pmf_dir, m, 0, 1000000, 1001 + (uint64_t)(m * 10000), control);
    }
    run_true_lineages(out, pmf_dir, 0.995, 1, 1000000, 1995, control);
    run_true_lineages(out, pmf_dir, 0.995, 2, 1000000, 2995, control);

    auto raw_controls = [&]() {
        fprintf(stderr, "[3/10] Raw spike-count binning...\n");
        run_raw_bin(out, pmf_dir, true, 0.990, 0.005, 1, 30000000, 3001, control);
        run_raw_bin(out, pmf_dir, true, 0.995, 0.005, 1, 30000000, 3002, control);
        run_raw_bin(out, pmf_dir, true, 0.999, 0.005, 1, 40000000, 3003, control);
        run_raw_bin(out, pmf_dir, false, 0.990, 0.005, 2, 30000000, 3004, control);
        run_raw_bin(out, pmf_dir, false, 0.999, 0.050, 1, 40000000, 3005, control);
    };
    if (controls_only) {
        raw_controls();
        return (!control || !out);
    }

    fprintf(stderr, "[2/10] Raw zero-threshold excursions...\n");
    for (double h : {0.005, 0.02, 0.05, 0.10, 0.20, 0.35, 0.50, 0.75}) {
        bool sp = (h == 0.005 || h == 0.10 || h == 0.35);
        run_zero_ex(out, pmf_dir, sp, 0.9995, h, 0, 50000000, 2000 + (uint64_t)(h * 1000));
    }
    run_zero_ex(out, pmf_dir, false, 0.9995, 0.10, 1, 40000000, 2801);
    run_zero_ex(out, pmf_dir, false, 0.9995, 0.10, 2, 40000000, 2802);

    raw_controls();

    fprintf(stderr, "[4/10] White-noise nulls...\n");
    for (double z : {0.0, 1.0, 2.0, 3.0}) {
        ObsCfg c; c.group = "white_noise_null";
        char buf[64]; std::snprintf(buf, 64, "wn_z%.1f", z); c.label = buf;
        c.op_mode = "white_noise"; c.z_req = z; c.n_steps = 15000000; c.seed = 4000 + (uint64_t)(z * 10);
        c.save_pmf_at_1x = (z == 0.0 || z == 2.0);
        run_obs(out, pmf_dir, c);
    }

    fprintf(stderr, "[5/10] Regime I (separated cascades, fixed theta)...\n");
    for (double th : {0.0, 1.5, 4.5, 10.5, 25.5}) {
        for (double m : {0.99, 0.995, 0.999}) {
            ObsCfg c; c.group = "regime1_abs";
            char buf[64]; std::snprintf(buf, 64, "r1_th%.1f_m%.3f", th, m); c.label = buf;
            c.m = m; c.h = 0.005; c.use_abs = true; c.abs_theta = th;
            c.n_steps = 25000000; c.seed = 5000 + (uint64_t)(th * 100 + m * 1000);
            c.save_pmf_at_1x = (m == 0.999 && (th == 0.0 || th == 1.5 || th == 10.5));
            run_obs(out, pmf_dir, c);
        }
    }

    fprintf(stderr, "[6/10] Regime II (unfiltered, fixed z, m->1)...\n");
    for (double h : {0.05, 5.0}) {
        for (double z : {0.0, 1.0, 2.0}) {
            for (double m : {0.90, 0.95, 0.99, 0.995, 0.999, 0.9995, 0.9998}) {
                if (h == 5.0 && m == 0.9998) continue;
                ObsCfg c; c.group = "regime2_m_conv";
                char buf[64]; std::snprintf(buf, 64, "r2_h%.2f_z%.1f_m%.4f", h, z, m); c.label = buf;
                c.m = m; c.h = h; c.z_req = z;
                c.n_steps = (m >= 0.9995) ? 60000000 : 25000000;
                c.seed = 6000 + (uint64_t)(h * 100 + z * 10 + m * 10000);
                c.save_pmf_at_1x = (m == 0.999 && z == 1.0);
                if (m == 0.999 && h == 0.05 && z == 1.0) {
                    c.dt_mults = {0.1, 0.25, 0.5, 1.0, 2.0, 4.0};
                    c.check_multi_phase = true;
                }
                run_obs(out, pmf_dir, c);
            }
        }
    }

    fprintf(stderr, "[7/10] Regimes III & IV (filter, noise, bandpass, Spitzner)...\n");
    for (double nf : {0.0, 0.05, 0.1, 0.2, 0.5, 1.0}) {
        for (double z : {0.0, 1.0, 2.0, 3.0}) {
            ObsCfg c; c.group = "phase_nf_z";
            char buf[64]; std::snprintf(buf, 64, "pz_nf%.2f_z%.1f", nf, z); c.label = buf;
            c.m = 0.999; c.h = 0.1; c.filter = "exp"; c.tau_f = 5.0; c.noise_frac = nf; c.z_req = z;
            c.n_steps = 25000000; c.seed = 7000 + (uint64_t)(nf * 1000 + z * 10);
            c.save_pmf_at_1x = (z == 1.0 && (nf == 0.0 || nf == 0.2 || nf == 0.5)) || (z == 2.0 && nf == 0.5) || (z == 0.0 && nf == 0.2);
            run_obs(out, pmf_dir, c);
        }
    }
    for (double m : {0.99, 0.995, 0.999}) {
        double tc = 1.0 / (1.0 - m);
        ObsCfg c; c.group = "regime3_scaled_tf";
        char buf[64]; std::snprintf(buf, 64, "r3_h5_tf002tc_m%.3f", m); c.label = buf;
        c.m = m; c.h = 5.0; c.filter = "exp"; c.tau_f = 0.02 * tc; c.noise_frac = 0.0; c.z_req = 1.0;
        c.n_steps = 30000000; c.seed = 7500 + (uint64_t)(m * 1000);
        c.save_pmf_at_1x = (m == 0.999);
        run_obs(out, pmf_dir, c);
    }
    for (double tf : {1.0, 5.0, 20.0, 100.0, 500.0}) {
        for (double nf : {0.0, 0.2}) {
            ObsCfg c; c.group = "tauf_sweep";
            char buf[64]; std::snprintf(buf, 64, "tf%.0f_nf%.1f", tf, nf); c.label = buf;
            c.m = 0.999; c.h = 0.1; c.filter = "exp"; c.tau_f = tf; c.noise_frac = nf; c.z_req = 1.0;
            c.n_steps = 25000000; c.seed = 7600 + (uint64_t)(tf + nf * 1000);
            run_obs(out, pmf_dir, c);
        }
    }
    for (double m : {0.50, 0.90, 0.99, 0.999, 0.9995}) {
        ObsCfg c; c.group = "bandpass_chatter";
        char buf[64]; std::snprintf(buf, 64, "bp50_z0_nf02_m%.4f", m); c.label = buf;
        c.m = m; c.h = 0.1; c.filter = "bandpass"; c.tau_f = 5.0; c.tau_hp = 50.0;
        c.noise_frac = 0.2; c.z_req = 0.0;
        c.n_steps = 25000000; c.seed = 7700 + (uint64_t)(m * 10000);
        c.save_pmf_at_1x = (m == 0.99 || m == 0.999);
        if (m == 0.999) c.dt_mults = {0.5, 1.0, 2.0, 4.0};
        run_obs(out, pmf_dir, c);
    }
    for (double z : {0.0, 1.5, 3.0}) {
        for (double nf : {0.0, 0.2}) {
            ObsCfg c; c.group = "bandpass_z";
            char buf[64]; std::snprintf(buf, 64, "bp200_z%.1f_nf%.1f", z, nf); c.label = buf;
            c.m = 0.999; c.h = 0.1; c.filter = "bandpass"; c.tau_f = 5.0; c.tau_hp = 200.0;
            c.noise_frac = nf; c.z_req = z;
            c.n_steps = 25000000; c.seed = 7800 + (uint64_t)(z * 10 + nf * 100);
            run_obs(out, pmf_dir, c);
        }
    }
    for (double nf : {0.0, 0.2}) {
        ObsCfg c; c.group = "kernel_check";
        char buf[64]; std::snprintf(buf, 64, "gauss_tf5_nf%.1f_z1", nf); c.label = buf;
        c.m = 0.999; c.h = 0.1; c.filter = "gauss"; c.tau_f = 5.0; c.noise_frac = nf; c.z_req = 1.0;
        c.n_steps = 25000000; c.seed = 7900 + (uint64_t)(nf * 100);
        run_obs(out, pmf_dir, c);
    }
    for (int ot : {0, 1, 2}) {
        ObsCfg c; c.group = "offspring_check";
        char buf[64]; std::snprintf(buf, 64, "off_%s_z1_nf02", off_name(ot)); c.label = buf;
        c.off_type = ot; c.m = 0.995; c.h = 0.1; c.filter = "exp"; c.tau_f = 5.0;
        c.noise_frac = 0.2; c.z_req = 1.0; c.n_steps = 25000000; c.seed = 7950 + ot;
        run_obs(out, pmf_dir, c);
    }
    for (double z : {0.0, 1.0, 2.0, 3.0}) {
        for (double nf : {0.0, 0.2}) {
            ObsCfg c; c.group = "spitzner_variant";
            char buf[64]; std::snprintf(buf, 64, "sp_z%.1f_nf%.1f", z, nf); c.label = buf;
            c.op_mode = "spitzner"; c.m = 0.999; c.h = 0.1; c.filter = "exp"; c.tau_f = 5.0;
            c.noise_frac = nf; c.z_req = z; c.n_steps = 25000000; c.seed = 7960 + (uint64_t)(z * 10 + nf * 100);
            run_obs(out, pmf_dir, c);
        }
    }
    for (double h : {0.005, 0.02, 0.05, 0.1, 0.5, 2.0, 5.0}) {
        for (double nf : {0.0, 0.2}) {
            ObsCfg c; c.group = "drive_sweep";
            char buf[64]; std::snprintf(buf, 64, "drv_h%.3f_nf%.1f", h, nf); c.label = buf;
            c.m = 0.995; c.h = h; c.filter = "exp"; c.tau_f = 5.0;
            c.noise_frac = nf; c.z_req = 1.0; c.n_steps = 25000000;
            c.seed = 8000 + (uint64_t)(h * 1000 + nf * 100);
            run_obs(out, pmf_dir, c);
        }
    }

    fprintf(stderr, "[8/10] Convergence, multi-seed SE, and Villegas comparison...\n");
    for (int64_t ns : {5000000LL, 20000000LL, 80000000LL}) {
        ObsCfg c; c.group = "len_conv";
        char buf[64]; std::snprintf(buf, 64, "len_r2_n%lldM", (long long)(ns / 1000000)); c.label = buf;
        c.m = 0.999; c.h = 0.05; c.z_req = 1.0; c.n_steps = ns; c.seed = 8500;
        run_obs(out, pmf_dir, c);
        ObsCfg c2; c2.group = "len_conv";
        std::snprintf(buf, 64, "len_bp_n%lldM", (long long)(ns / 1000000)); c2.label = buf;
        c2.m = 0.999; c2.h = 0.1; c2.filter = "bandpass"; c2.tau_f = 5.0; c2.tau_hp = 50.0;
        c2.noise_frac = 0.2; c2.z_req = 0.0; c2.n_steps = ns; c2.seed = 8600;
        run_obs(out, pmf_dir, c2);
    }
    for (uint64_t sd = 0; sd < 5; ++sd) {
        ObsCfg c; c.group = "seed_err";
        char buf[64]; std::snprintf(buf, 64, "se_r2_s%llu", (unsigned long long)sd); c.label = buf;
        c.m = 0.999; c.h = 0.05; c.z_req = 1.0; c.n_steps = 25000000; c.seed = 9000 + sd;
        run_obs(out, pmf_dir, c);
        ObsCfg c2; c2.group = "seed_err";
        std::snprintf(buf, 64, "se_bp_s%llu", (unsigned long long)sd); c2.label = buf;
        c2.m = 0.999; c2.h = 0.1; c2.filter = "bandpass"; c2.tau_f = 5.0; c2.tau_hp = 50.0;
        c2.noise_frac = 0.2; c2.z_req = 0.0; c2.n_steps = 25000000; c2.seed = 9100 + sd;
        run_obs(out, pmf_dir, c2);
        ObsCfg c3; c3.group = "seed_err";
        std::snprintf(buf, 64, "se_r4_s%llu", (unsigned long long)sd); c3.label = buf;
        c3.m = 0.999; c3.h = 0.1; c3.filter = "exp"; c3.tau_f = 5.0;
        c3.noise_frac = 0.2; c3.z_req = 1.0; c3.n_steps = 25000000; c3.seed = 9200 + sd;
        run_obs(out, pmf_dir, c3);
    }
    for (double z : {0.0, 1.0, 2.0}) {
        char buf[64]; std::snprintf(buf, 64, "vil_h5_z%.1f", z);
        run_villegas_area(out, pmf_dir, buf, 0.999, 5.0, 5.0, z, 30000000, 9500 + (uint64_t)(z * 10));
    }

    fprintf(stderr, "[9/10] Continuous-time pumped BP cadence check...\n");
    for (double dts : {1.0, 0.5, 0.25, 0.125}) {
        run_ct_pumped(out, 0.02, 0.1, 2.0, 0.0, 1.0, dts, 1.0e6, 9800 + (uint64_t)(dts * 1000));
        run_ct_pumped(out, 0.02, 0.1, 2.0, 0.2, 1.0, dts, 1.0e6, 9900 + (uint64_t)(dts * 1000));
    }

    fprintf(stderr, "[10/10] High noise and high cutoff sweep...\n");
    // Explores high-noise corner (rho=0.8..3.0, z=2.0..3.0, h=0.1..50, tau_f=0..50)
    struct CoxPt { double m, h, tf, nf, z; bool save_pmf; const char* lbl; };
    std::vector<CoxPt> cox_pts = {
        {0.9900, 5.0,  5.0, 1.0, 2.0, true,  "cox_m0.990_h5_tf5_nf1.0_z2.0"},
        {0.9990, 5.0,  5.0, 1.0, 2.0, true,  "cox_m0.999_h5_tf5_nf1.0_z2.0"},
        {0.9995, 5.0,  5.0, 1.0, 2.0, false, "cox_m0.9995_h5_tf5_nf1.0_z2.0"},
        {0.9990, 5.0,  0.0, 1.0, 2.0, false, "cox_m0.999_h5_tf0_nf1.0_z2.0"},
        {0.9990, 5.0, 50.0, 1.0, 2.0, false, "cox_m0.999_h5_tf50_nf1.0_z2.0"},
        {0.9990, 0.1,  5.0, 1.5, 2.5, true,  "cox_m0.999_h0.1_tf5_nf1.5_z2.5"},
        {0.9990, 0.5,  5.0, 1.3, 2.0, true,  "cox_m0.999_h0.5_tf5_nf1.3_z2.0"},
        {0.9990, 0.1,  5.0, 0.8, 2.0, false, "cox_m0.999_h0.1_tf5_nf0.8_z2.0"},
        {0.9990, 0.1,  5.0, 2.0, 2.5, false, "cox_m0.999_h0.1_tf5_nf2.0_z2.5"},
        {0.9990, 0.1,  5.0, 3.0, 2.5, false, "cox_m0.999_h0.1_tf5_nf3.0_z2.5"},
        {0.9990, 50.0, 5.0, 1.0, 2.0, false, "cox_m0.999_h50_tf5_nf1.0_z2.0"},
        {0.9990, 5.0,  5.0, 1.5, 2.5, false, "cox_m0.999_h5_tf5_nf1.5_z2.5"},
        {0.9990, 5.0,  5.0, 2.0, 3.0, false, "cox_m0.999_h5_tf5_nf2.0_z3.0"},
        {0.9990, 0.5,  5.0, 1.5, 2.5, false, "cox_m0.999_h0.5_tf5_nf1.5_z2.5"},
    };
    for (size_t i = 0; i < cox_pts.size(); ++i) {
        const auto& pt = cox_pts[i];
        ObsCfg c; c.group = "low_snr_cox"; c.label = pt.lbl;
        c.m = pt.m; c.h = pt.h; c.filter = (pt.tf > 0.0 ? "exp" : "none");
        c.tau_f = pt.tf; c.noise_frac = pt.nf; c.z_req = pt.z;
        c.n_steps = (pt.m >= 0.9995) ? 50000000 : 30000000;
        c.seed = 10100 + static_cast<uint64_t>(i);
        c.save_pmf_at_1x = pt.save_pmf;
        run_obs(out, pmf_dir, c);
    }

    fprintf(stderr, "Done.\n");
    return 0;
}
