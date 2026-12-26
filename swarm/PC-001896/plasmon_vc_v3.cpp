// PC-001896. Legacy driver retained for the unmodified angular-grid diagnostic.
// For the revised s-wave sweep run run_suite.sh, which also builds revised.cpp.
// This file supplies grids, tabulated W, and the analytic triangle integral.
// Build the comparison driver with g++ -O3 -std=c++17 plasmon_vc_v3.cpp -o plasmon_vc_v3
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

using cd = std::complex<double>;
static constexpr double PI = 3.1415926535897932384626433832795;
static constexpr double ALPHA = 0.5210617611978481; // (4/(9 pi))^(1/3)
static constexpr double N0 = 1.0 / (4.0 * PI * PI);

static void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w) {
    x.resize(n); w.resize(n);
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 100; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2; p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z; z = z1 - p1 / pp;
            if (std::abs(z - z1) < 1e-15) break;
        }
        x[i] = -z; x[n - 1 - i] = z;
        double wi = 2.0 / ((1.0 - z * z) * pp * pp);
        w[i] = wi; w[n - 1 - i] = wi;
    }
}

static double legendre_P(int ell, double c) {
    if (ell == 0) return 1.0;
    if (ell == 1) return c;
    double p0 = 1.0, p1 = c;
    for (int l = 2; l <= ell; ++l) {
        double p2 = ((2.0 * l - 1.0) * c * p1 - (l - 1.0) * p0) / l;
        p0 = p1; p1 = p2;
    }
    return p1;
}

static void composite_gl(const std::vector<double>& cuts, int n_per_seg,
                         std::vector<double>& pts, std::vector<double>& wts) {
    std::vector<double> gx, gw;
    gauss_legendre(n_per_seg, gx, gw);
    pts.clear(); wts.clear();
    for (size_t s = 0; s + 1 < cuts.size(); ++s) {
        double a = cuts[s], b = cuts[s + 1];
        if (b <= a) continue;
        double mid = 0.5 * (a + b), half = 0.5 * (b - a);
        for (int i = 0; i < n_per_seg; ++i) {
            pts.push_back(mid + half * gx[i]);
            wts.push_back(half * gw[i]);
        }
    }
}

struct Params {
    std::string model = "rpa";    // rpa, rpa_ko, rpa_ko_full, spp, spp_scan, static, holstein, rpa_ph
    std::string ref = "g0";       // g0, gw0, gw0_z
    double rs = 4.0;
    double eta = 1.0;
    double lam_ph = 0.0;
    double c4 = 1.0;
    double T = 0.01;
    int ell = 0;
    double mu = 1.0;
    int n_kseg = 3;
    int k_compact = 1;            // 1 = 4-seg compact grid (0,0.8,1.0,1.3,kmax), 0 = 5-seg, 2 = 7-seg
    double k_max = 4.5;
    int n_wlin = 4;
    double w_cut_lin = 0.15;
    int n_wlog = 8;
    double w_max = 45.0;
    int n_c = 4;
    int n_c1 = 24;
    int n_lseg = 5;
    double l_max = 8.0;
    int n_pseg = 3;
    double p_max = 4.5;
    int n_m = 4;
    double m_grow = 5.0;
    int n_m0 = 2;                 // exact Matsubara half-width (in units of 2*pi*T) around 0 and -nu
    double wm_max = 60.0;
    int do_vc = 1;
    int do_cr = 1;
    int do_tri = 1;
    int do_sig2 = 1;
    int do_nonpert = 1;
    int do_ward = 1;
    int do_fine1 = 1;
    int exact_m = 0;
    int use_g0_in_vertex = 1;
    std::string dump_prefix = "";
};

static double solve_mu_T(double T) {
    if (T < 1e-4) return 1.0 - (PI * PI / 12.0) * T * T;
    auto density = [&](double mu) {
        double kf = std::sqrt(std::max(0.0, mu));
        double kmax = std::sqrt(std::max(4.0, mu + 35.0 * T));
        std::vector<double> cuts = {0.0, std::max(0.05, kf - 6.0 * T), kf + 6.0 * T, kmax};
        std::sort(cuts.begin(), cuts.end());
        std::vector<double> kp, kw;
        composite_gl(cuts, 24, kp, kw);
        double s = 0.0;
        for (size_t i = 0; i < kp.size(); ++i) {
            double x = (kp[i] * kp[i] - mu) / T;
            double f = (x > 60.0) ? 0.0 : (x < -60.0 ? 1.0 : 1.0 / (std::exp(x) + 1.0));
            s += kw[i] * kp[i] * kp[i] * f;
        }
        return s / (PI * PI);
    };
    double target = 1.0 / (3.0 * PI * PI);
    double lo = 0.0, hi = 1.5;
    while (density(hi) < target) hi += 0.5;
    for (int it = 0; it < 60; ++it) {
        double mid = 0.5 * (lo + hi);
        if (density(mid) < target) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

static inline double chi0_T0(double q, double nu) {
    double anu = std::abs(nu);
    if (q < 1e-8) return (anu < 1e-12) ? 1.0 : 0.0;
    double x = 0.5 * q;
    double u = anu / (2.0 * q);
    if (u < 1e-12) {
        if (std::abs(x - 1.0) < 1e-12) return 0.5;
        return 0.5 + (1.0 - x * x) / (4.0 * x) * std::log(std::abs((1.0 + x) / (1.0 - x)));
    }
    if (x < 1e-4) {
        double u2 = u * u;
        return std::max(0.0, 1.0 - u * std::atan(1.0 / u) - x * x / (3.0 * (1.0 + u2) * (1.0 + u2)));
    }
    double t1 = (1.0 - x * x + u * u) / (8.0 * x) *
                std::log(((x + 1.0) * (x + 1.0) + u * u) / ((x - 1.0) * (x - 1.0) + u * u));
    double t2 = 0.5 * u * (std::atan((1.0 + x) / u) + std::atan((1.0 - x) / u));
    return std::max(0.0, 0.5 + t1 - t2);
}

static inline double bare_v(double q, double rs) {
    return 8.0 * PI * ALPHA * rs / std::max(q * q, 1e-24);
}

static inline double G_plus_hs(double q, double rs) {
    double qtf2 = 4.0 * ALPHA * rs / PI;
    return 0.5 * q * q / (q * q + 1.0 + 0.5 * qtf2);
}

static inline double W_interact(double q, double nu, const Params& P) {
    double q2 = std::max(q * q, 1e-24);
    double qtf2 = 4.0 * ALPHA * P.rs / PI;
    double v = 8.0 * PI * ALPHA * P.rs / q2;
    if (P.model == "holstein") {
        return -(P.lam_ph / N0) * (P.eta * P.eta) / (nu * nu + P.eta * P.eta);
    }
    if (P.model == "static") {
        return v / (1.0 + (qtf2 / q2) * chi0_T0(q, 0.0));
    }
    if (P.model == "spp") {
        double wp = 4.0 * std::sqrt(ALPHA * P.rs / (3.0 * PI));
        double wq2 = wp * wp * (1.0 + q2 / qtf2) + P.c4 * q2 * q2;
        return v * (1.0 - wp * wp / (nu * nu + wq2));
    }
    if (P.model == "spp_scan") {
        double w0 = P.eta;
        double wq2 = w0 * w0 * (1.0 + q2 / qtf2) + P.c4 * q2 * q2;
        return v * (1.0 - w0 * w0 / (nu * nu + wq2));
    }
    double chi = chi0_T0(q, nu);
    double w_val;
    if (P.model == "rpa_ko") {
        double Gp = G_plus_hs(q, P.rs);
        double X = (qtf2 / q2) * chi;
        double om = 1.0 - Gp;
        w_val = v * (1.0 - om * om * X / (1.0 + om * X));
    } else if (P.model == "rpa_ko_full") {
        double Gp = G_plus_hs(q, P.rs);
        double Gm = Gp;
        double X = (qtf2 / q2) * chi;
        double om = 1.0 - Gp;
        double spin_den = std::max(0.05, 1.0 - Gm * X);
        w_val = v * (1.0 - om * om * X / (1.0 + om * X) + 3.0 * Gm * Gm * X / spin_den);
    } else {
        w_val = v / (1.0 + (qtf2 / q2) * chi);
    }
    if (P.model == "rpa_ph" && P.lam_ph > 0.0) {
        w_val += -(P.lam_ph / N0) * (P.eta * P.eta) / (nu * nu + P.eta * P.eta);
    }
    return w_val;
}

struct QKey { int iq; double fq; double invq2; };
struct NKey { int inu; double fn; bool fallback; double anu; };

struct WTable {
    bool use_tab = false;
    bool is_holstein = false;
    bool is_spp = false;
    double lq0 = 0, inv_dlq = 0, ln0 = 0, inv_dln = 0;
    int nq = 0, nnu = 0;
    std::vector<double> qg, nug, vals;
    const Params* P = nullptr;

    void build(const Params& params) {
        P = &params;
        is_holstein = (params.model == "holstein");
        is_spp = (params.model == "spp" || params.model == "spp_scan");
        if (is_holstein) { use_tab = false; return; }
        use_tab = true;
        nq = 240; nnu = 160;
        qg.resize(nq);
        double qmin = 1e-4, qmax = 40.0;
        lq0 = std::log(qmin);
        double dlq = (std::log(qmax) - lq0) / (nq - 1);
        inv_dlq = 1.0 / dlq;
        for (int i = 0; i < nq; ++i) qg[i] = std::exp(lq0 + i * dlq);
        nug.resize(nnu); nug[0] = 0.0;
        double nmin = std::min(1e-4, 0.05 * params.T);
        double nmax = std::max(500.0, 5.0 * params.wm_max);
        ln0 = std::log(nmin);
        double dln = (std::log(nmax) - ln0) / (nnu - 2);
        inv_dln = 1.0 / dln;
        for (int i = 1; i < nnu; ++i) nug[i] = std::exp(ln0 + (i - 1) * dln);
        vals.resize(nq * nnu);
        for (int iq = 0; iq < nq; ++iq) {
            double q = qg[iq], q2 = q * q;
            for (int in = 0; in < nnu; ++in) vals[iq * nnu + in] = q2 * W_interact(q, nug[in], params);
        }
    }

    inline QKey make_qkey(double q) const {
        if (q < 1e-12) q = 1e-12;
        if (!use_tab) return {0, 0.0, 1.0 / (q * q)};
        int iq; double fq;
        if (q <= qg[0]) { iq = 0; fq = 0.0; }
        else if (q >= qg[nq - 1]) { iq = nq - 2; fq = 1.0; }
        else {
            double pos = (std::log(q) - lq0) * inv_dlq;
            iq = (int)pos;
            if (iq >= nq - 1) iq = nq - 2;
            fq = pos - iq;
        }
        return {iq, fq, 1.0 / (q * q)};
    }

    inline NKey make_nkey(double nu) const {
        double anu = std::abs(nu);
        if (!use_tab) return {0, 0.0, true, anu};
        if (anu >= nug[nnu - 1]) return {nnu - 2, 1.0, false, anu};
        if (anu <= nug[1]) return {0, anu / nug[1], false, anu};
        double pos = (std::log(anu) - ln0) * inv_dln;
        int idx = (int)pos;
        if (idx >= nnu - 2) idx = nnu - 3;
        return {1 + idx, pos - idx, false, anu};
    }

    inline double eval_fast(const QKey& qk, const NKey& nk) const {
        if (!use_tab) return W_interact(1.0 / std::sqrt(qk.invq2), nk.anu, *P);
        const double* r0 = &vals[qk.iq * nnu + nk.inu];
        const double* r1 = r0 + nnu;
        double v0 = r0[0] + nk.fn * (r0[1] - r0[0]);
        double v1 = r1[0] + nk.fn * (r1[1] - r1[0]);
        return (v0 + qk.fq * (v1 - v0)) * qk.invq2;
    }

    inline double eval(double q, double nu) const {
        if (!use_tab) return W_interact(q, std::abs(nu), *P);
        if (q >= qg[nq - 1] || std::abs(nu) >= nug[nnu - 1]) return W_interact(q, std::abs(nu), *P);
        return eval_fast(make_qkey(q), make_nkey(nu));
    }
};

static inline cd I_Omega_exact(double k, double kp, double c, double l, cd z1, cd z2) {
    cd a = z1 - l * l, b = z2 - l * l;
    double u = 2.0 * l * k, v = 2.0 * l * kp;
    if (u < 1e-12) {
        if (v < 1e-12) return (4.0 * PI) / (a * b);
        return (2.0 * PI / (a * v)) * std::log((b + v) / (b - v));
    }
    if (v < 1e-12) return (2.0 * PI / (b * u)) * std::log((a + u) / (a - u));
    cd d = z1 - z2;
    double kdotkp = k * kp * c;
    double q2 = std::max(0.0, k * k + kp * kp - 2.0 * kdotkp);
    cd qa = d * d - 4.0 * l * l * q2;
    cd qb = 2.0 * d * b - 8.0 * l * l * (kdotkp - kp * kp);
    cd qc = b * b - 4.0 * l * l * kp * kp;
    cd I_f;
    if (std::abs(qa) < 1e-13 * (std::abs(qb) + std::abs(qc) + 1e-30)) {
        if (std::abs(qb) < 1e-13 * (std::abs(qc) + 1e-30)) I_f = (4.0 * PI) / qc;
        else I_f = (4.0 * PI) * std::log((qb + qc) / qc) / qb;
    } else {
        cd disc = std::sqrt(qb * qb - 4.0 * qa * qc);
        cd r1 = (-qb + disc) / (2.0 * qa), r2 = (-qb - disc) / (2.0 * qa);
        if (std::abs(r1 - r2) < 1e-8 * (1.0 + std::abs(r1))) {
            cd rm = 0.5 * (r1 + r2);
            I_f = -(4.0 * PI) / (qa * rm * (1.0 - rm));  // integral of 1/(x-r)^2
        } else {
            I_f = (4.0 * PI) * (std::log((1.0 - r1) / (-r1)) - std::log((1.0 - r2) / (-r2))) /
                  (qa * (r1 - r2));
        }
    }
    if (z1.imag() * z2.imag() < 0.0) {
        double x0 = -z2.imag() / (z1.imag() - z2.imag());
        double Cx0 = x0 * z1.real() + (1.0 - x0) * z2.real() - l * l;
        double arg = x0 * x0 * k * k + (1.0 - x0) * (1.0 - x0) * kp * kp +
                     2.0 * x0 * (1.0 - x0) * kdotkp;
        double Dx0 = 2.0 * l * std::sqrt(std::max(0.0, arg));
        if (std::abs(Cx0) < Dx0) {
            cd negR = (a * a - u * u) * (b * b - v * v) - (a * b - u * v * c) * (a * b - u * v * c);
            I_f += (4.0 * PI * PI) / std::sqrt(negR);
        }
    }
    return I_f;
}

static inline void azim_fast(double Ar, double Ai, double B, double& out_r, double& out_i) {
    double B2 = B * B;
    if (B2 < 1e-26 * (Ar * Ar + Ai * Ai + 1e-60)) {
        double inv = 1.0 / (Ar * Ar + Ai * Ai);
        out_r = Ar * inv; out_i = -Ai * inv; return;
    }
    double dr = Ar * Ar - Ai * Ai - B2;
    double di = 2.0 * Ar * Ai;
    double mod = std::sqrt(dr * dr + di * di);
    double sr = std::sqrt(0.5 * std::max(0.0, mod + dr));
    double si = std::sqrt(0.5 * std::max(0.0, mod - dr));
    if (di < 0.0) si = -si;
    if (Ar * sr + Ai * si < 0.0) { sr = -sr; si = -si; }
    double inv = 1.0 / (sr * sr + si * si);
    out_r = sr * inv; out_i = -si * inv;
}

static void build_internal_m_grid(double T, double wm_max, int n_per_seg, double grow, int n_m0,
                                  int exact_m, double w_pole2, double w_boson,
                                  std::vector<double>& wm, std::vector<double>& wwm,
                                  const std::vector<double>& gx, const std::vector<double>& gw) {
    wm.clear(); wwm.clear();
    if (exact_m) {
        int m_tot = std::max(4, (int)std::ceil((wm_max / (PI * T) + 1.0) / 2.0));
        for (int n = -m_tot; n < m_tot; ++n) { wm.push_back((2 * n + 1) * PI * T); wwm.push_back(T); }
        return;
    }
    auto push_panel = [&](double a, double b) {
        if (b <= a) return;
        double mid = 0.5 * (a + b), half = 0.5 * (b - a);
        for (int i = 0; i < n_per_seg; ++i) {
            wm.push_back(mid + half * gx[i]);
            wwm.push_back(half * gw[i] / (2.0 * PI));
        }
    };
    auto push_geom = [&](double a, double b) {
        if (b <= a) return;
        if (b - a < 1.2) { push_panel(a, b); return; }
        std::vector<double> sub = {a}, right;
        double mid = 0.5 * (a + b);
        double d = std::max(0.2, 6.0 * T);
        for (double x = a + d; x < mid - 0.1 * d; d *= grow, x = a + d) sub.push_back(x);
        d = std::max(0.2, 6.0 * T);
        for (double x = b - d; x > mid + 0.1 * d; d *= grow, x = b - d) right.push_back(x);
        std::reverse(right.begin(), right.end());
        for (double r : right) sub.push_back(r);
        sub.push_back(b);
        for (size_t i = 0; i + 1 < sub.size(); ++i) push_panel(sub[i], sub[i + 1]);
    };

    int N0_m = std::max(1, n_m0);
    double H = 2.0 * N0_m * PI * T;
    double w0 = std::max(wm_max, std::abs(w_pole2) + 20.0);
    double ns = w_pole2 / (2.0 * PI * T);
    bool p2_exact = (std::abs(ns - std::round(ns)) < 0.05) && (std::abs(w_pole2) < w0 - H);

    std::vector<std::pair<double, double>> exact_iv;
    exact_iv.push_back({-H, H});
    if (p2_exact && std::abs(w_pole2) > 1e-12) {
        double a2 = w_pole2 - H, b2 = w_pole2 + H;
        if (w_pole2 > 0) {
            if (a2 <= H) exact_iv[0].second = std::max(H, b2);
            else exact_iv.push_back({a2, b2});
        } else {
            if (b2 >= -H) exact_iv[0].first = std::min(-H, a2);
            else exact_iv.insert(exact_iv.begin(), {a2, b2});
        }
    }
    for (auto& iv : exact_iv) {
        int n_lo = (int)std::ceil((iv.first / (PI * T) - 1.0) / 2.0 - 1e-9);
        int n_hi = (int)std::floor((iv.second / (PI * T) - 1.0) / 2.0 + 1e-9);
        iv.first = 2.0 * n_lo * PI * T;
        iv.second = 2.0 * (n_hi + 1) * PI * T;
        for (int n = n_lo; n <= n_hi; ++n) { wm.push_back((2 * n + 1) * PI * T); wwm.push_back(T); }
    }
    auto fill_cont = [&](double a, double b) {
        if (b <= a + 1e-12) return;
        std::vector<double> bks = {a, b};
        for (double ep : {w_pole2, w_boson}) {
            if (ep > a + 1e-6 && ep < b - 1e-6) {
                bks.push_back(ep);
                double d = std::max(0.12, 4.0 * T);
                if (ep - d > a + 1e-6) bks.push_back(ep - d);
                if (ep + d < b - 1e-6) bks.push_back(ep + d);
            }
        }
        std::sort(bks.begin(), bks.end());
        bks.erase(std::unique(bks.begin(), bks.end(), [](double x, double y){return std::abs(x-y)<1e-7;}), bks.end());
        for (size_t i = 0; i + 1 < bks.size(); ++i) push_geom(bks[i], bks[i + 1]);
    };
    double cur = -w0;
    for (auto& iv : exact_iv) { fill_cont(cur, iv.first); cur = iv.second; }
    fill_cont(cur, w0);
}

static void build_freq_half_grid(double T, double w_cut_lin, int n_wlin_min, int n_wlog, double w_max,
                                 std::vector<double>& ws, std::vector<double>& ww) {
    ws.clear(); ww.clear();
    int m_lin = std::max(n_wlin_min, (int)std::floor((w_cut_lin / (PI * T) - 1.0) / 2.0));
    m_lin = std::max(2, m_lin);
    double w_last_lin = (2 * m_lin - 1) * PI * T;
    if (w_last_lin >= w_max) {
        m_lin = std::max(2, (int)std::ceil((w_max / (PI * T) + 1.0) / 2.0));
        for (int n = 0; n < m_lin; ++n) { ws.push_back((2 * n + 1) * PI * T); ww.push_back(2.0 * T); }
        return;
    }
    for (int n = 0; n < m_lin; ++n) { ws.push_back((2 * n + 1) * PI * T); ww.push_back(2.0 * T); }
    double w_start = 2.0 * m_lin * PI * T;
    if (n_wlog > 0 && w_start < w_max) {
        double t0 = std::log(w_start), t1 = std::log(w_max);
        std::vector<double> gx, gw;
        gauss_legendre(n_wlog, gx, gw);
        double mid = 0.5 * (t0 + t1), half = 0.5 * (t1 - t0);
        for (int i = 0; i < n_wlog; ++i) {
            double wt = std::exp(mid + half * gx[i]);
            ws.push_back(wt);
            ww.push_back(half * gw[i] * wt / PI);
        }
    }
}

struct Grids {
    std::vector<double> k, wk, k_wt, w, ww, l, wl, p, wp, cx, cw, sx, cx1, cw1, gx_m, gw_m;
    std::vector<QKey> l_qk;
};

static void build_grids(const Params& P, Grids& G, const WTable& WT) {
    double kf = std::sqrt(std::max(0.05, P.mu));
    std::vector<double> kcuts;
    if (P.k_compact == 1) kcuts = {0.0, 0.8 * kf, kf, 1.3 * kf, P.k_max};
    else if (P.k_compact == 0) kcuts = {0.0, 0.85 * kf, kf, 1.15 * kf, 1.8 * kf, P.k_max};
    else {
        double d1 = std::max(0.04, 4.0 * P.T);
        kcuts = {0.0, kf - 0.18, kf - d1, kf, kf + d1, kf + 0.18, 1.8 * kf, P.k_max};
    }
    std::sort(kcuts.begin(), kcuts.end());
    kcuts.erase(std::unique(kcuts.begin(), kcuts.end(), [](double a, double b){return std::abs(a-b)<1e-6;}), kcuts.end());
    composite_gl(kcuts, P.n_kseg, G.k, G.wk);
    G.k_wt.resize(G.k.size());
    for (size_t i = 0; i < G.k.size(); ++i) G.k_wt[i] = G.k[i] * G.k[i] * G.wk[i] / (2.0 * PI * PI);

    build_freq_half_grid(P.T, P.w_cut_lin, P.n_wlin, P.n_wlog, P.w_max, G.w, G.ww);

    std::vector<double> lcuts = {0.0, 0.25, 1.0, 2.0, 4.0, P.l_max};
    if (P.l_max > 8.0) lcuts = {0.0, 0.25, 1.0, 2.0, 4.0, 7.0, P.l_max};
    std::sort(lcuts.begin(), lcuts.end());
    lcuts.erase(std::unique(lcuts.begin(), lcuts.end(), [](double a, double b){return std::abs(a-b)<1e-6;}), lcuts.end());
    composite_gl(lcuts, P.n_lseg, G.l, G.wl);
    G.l_qk.resize(G.l.size());
    for (size_t i = 0; i < G.l.size(); ++i) G.l_qk[i] = WT.make_qkey(G.l[i]);

    std::vector<double> pcuts = {0.0, 0.8 * kf, kf, 1.25 * kf, 2.0 * kf, P.p_max};
    if (P.n_pseg <= 3) pcuts = {0.0, 0.8 * kf, kf, 1.3 * kf, P.p_max};
    std::sort(pcuts.begin(), pcuts.end());
    pcuts.erase(std::unique(pcuts.begin(), pcuts.end(), [](double a, double b){return std::abs(a-b)<1e-6;}), pcuts.end());
    composite_gl(pcuts, P.n_pseg, G.p, G.wp);

    gauss_legendre(P.n_c, G.cx, G.cw);
    G.sx.resize(P.n_c);
    for (int i = 0; i < P.n_c; ++i) G.sx[i] = std::sqrt(std::max(0.0, 1.0 - G.cx[i] * G.cx[i]));
    gauss_legendre(P.n_c1, G.cx1, G.cw1);
    gauss_legendre(P.n_m, G.gx_m, G.gw_m);
}

static double sigma_x_T0(double k, double rs) {
    if (k < 1e-8) return -4.0 * ALPHA * rs / PI;
    if (std::abs(k - 1.0) < 1e-8) return -2.0 * ALPHA * rs / PI;
    double F = 1.0 + (1.0 - k * k) / (2.0 * k) * std::log(std::abs((1.0 + k) / (1.0 - k)));
    return -(2.0 * ALPHA * rs / PI) * F;
}

static cd sigma1_dyn_eval(double k, double wn, const Params& P, const WTable& WT,
                          const std::vector<double>& qg, const std::vector<double>& wq,
                          const std::vector<QKey>& qk,
                          const std::vector<double>& wm, const std::vector<double>& wwm) {
    if (P.model == "holstein") {
        cd acc(0.0);
        std::vector<double> kp, kw;
        composite_gl({0.0, 0.9, 1.0, 1.1, P.k_max}, 12, kp, kw);
        for (size_t m = 0; m < wm.size(); ++m) {
            double Wval = W_interact(1.0, wn - wm[m], P);
            cd gs(0.0);
            for (size_t ik = 0; ik < kp.size(); ++ik)
                gs += (kp[ik] * kp[ik] * kw[ik] / (2.0 * PI * PI)) / cd(P.mu - kp[ik] * kp[ik], wm[m]);
            acc -= wwm[m] * Wval * gs;
        }
        return acc;
    }
    if (P.model == "static") return cd(0.0);
    double kk = std::max(k, 1e-6);
    cd acc(0.0);
    for (size_t m = 0; m < wm.size(); ++m) {
        NKey nk = WT.make_nkey(wn - wm[m]);
        cd z(P.mu, wm[m]);
        cd iq_sum(0.0);
        for (size_t iq = 0; iq < qg.size(); ++iq) {
            double q = qg[iq];
            double dW = WT.eval_fast(qk[iq], nk) - bare_v(q, P.rs);
            double kmq = kk - q, kpq = kk + q;
            iq_sum += wq[iq] * q * dW * std::log((z - kmq * kmq) / (z - kpq * kpq));
        }
        acc -= wwm[m] * iq_sum;
    }
    return acc / (8.0 * PI * PI * kk);
}

static void compute_sigma1(const Params& P, const std::vector<double>& ks, const std::vector<double>& ws,
                           const WTable& WT, std::vector<cd>& sig1, double& dmu1, double& Z_kF, double& mstar_m) {
    int nk = (int)ks.size(), nw = (int)ws.size();
    sig1.assign(nk * nw, cd(0.0));
    dmu1 = 0.0; Z_kF = 1.0; mstar_m = 1.0;
    if (P.ref == "g0") return;

    std::vector<double> qg, wq;
    composite_gl({0.0, 0.05, 0.2, 0.6, 1.5, 2.0, 3.0, 6.0, 14.0, 30.0}, 16, qg, wq);
    std::vector<QKey> qk(qg.size());
    for (size_t i = 0; i < qg.size(); ++i) qk[i] = WT.make_qkey(qg[i]);

    std::vector<double> wmh, wwh;
    build_freq_half_grid(P.T, std::max(0.5, 20.0 * P.T), 10, 40, std::max(200.0, 2.5 * P.w_max), wmh, wwh);
    std::vector<double> wm, wwm;
    for (int i = (int)wmh.size() - 1; i >= 0; --i) { wm.push_back(-wmh[i]); wwm.push_back(0.5 * wwh[i]); }
    for (size_t i = 0; i < wmh.size(); ++i) { wm.push_back(wmh[i]); wwm.push_back(0.5 * wwh[i]); }

    std::vector<double> sx(nk, 0.0);
    if (P.model != "holstein") for (int ik = 0; ik < nk; ++ik) sx[ik] = sigma_x_T0(ks[ik], P.rs);
    for (int ik = 0; ik < nk; ++ik)
        for (int iw = 0; iw < nw; ++iw) {
            cd sd = sigma1_dyn_eval(ks[ik], ws[iw], P, WT, qg, wq, qk, wm, wwm);
            sig1[ik * nw + iw] = (P.ref == "gw0_z") ? cd(0.0, sd.imag()) : (sx[ik] + sd);
        }
    double kf = std::sqrt(std::max(0.05, P.mu));
    cd s_kF = (P.model == "holstein" ? 0.0 : sigma_x_T0(kf, P.rs)) +
              sigma1_dyn_eval(kf, ws[0], P, WT, qg, wq, qk, wm, wwm);
    if (P.ref != "gw0_z") { dmu1 = s_kF.real(); for (auto& v : sig1) v -= dmu1; }
    Z_kF = 1.0 - s_kF.imag() / ws[0];
    double dk = 0.01;
    double sxp = (P.model == "holstein" ? 0.0 : sigma_x_T0(kf + dk, P.rs));
    double sxm = (P.model == "holstein" ? 0.0 : sigma_x_T0(kf - dk, P.rs));
    cd sp = sxp + sigma1_dyn_eval(kf + dk, ws[0], P, WT, qg, wq, qk, wm, wwm);
    cd sm = sxm + sigma1_dyn_eval(kf - dk, ws[0], P, WT, qg, wq, qk, wm, wwm);
    mstar_m = Z_kF / (1.0 + (sp.real() - sm.real()) / (4.0 * kf * dk));
}

static inline cd interp_sigma_kF(double wm, const Params& P, const std::vector<double>& ws,
                                 const std::vector<cd>& sig1_kF) {
    if (P.use_g0_in_vertex || P.ref == "g0" || sig1_kF.empty()) return cd(0.0);
    double aw = std::abs(wm), sgn = (wm >= 0.0) ? 1.0 : -1.0;
    int nw = (int)ws.size();
    if (aw <= ws[0]) return cd(sig1_kF[0].real(), sgn * sig1_kF[0].imag() * (aw / ws[0]));
    if (aw >= ws[nw - 1]) return cd(sig1_kF[nw - 1].real(), sgn * sig1_kF[nw - 1].imag() * (ws[nw - 1] / aw));
    int iw = (int)(std::lower_bound(ws.begin(), ws.end(), aw) - ws.begin()) - 1;
    double fw = (aw - ws[iw]) / (ws[iw + 1] - ws[iw]);
    cd v = sig1_kF[iw] + fw * (sig1_kF[iw + 1] - sig1_kF[iw]);
    return cd(v.real(), sgn * v.imag());
}

static void lambda1_batch(double k, double wn, double kp, double wnp,
                          const Params& P, const Grids& G, const WTable& WT,
                          const std::vector<cd>& sig1_kF,
                          std::vector<cd>& out_c, int& nm_out) {
    double nu = wnp - wn;
    int nc = (int)G.cx.size();
    out_c.assign(nc, cd(0.0));
    std::vector<double> wm, wwm;
    build_internal_m_grid(P.T, P.wm_max, P.n_m, P.m_grow, P.n_m0, P.exact_m, -nu, wn, wm, wwm, G.gx_m, G.gw_m);
    int nm = (int)wm.size();
    nm_out = nm;

    if (WT.is_holstein) {
        int np = (int)G.p.size();
        for (int m = 0; m < nm; ++m) {
            double w = wm[m];
            double fac = -wwm[m] * W_interact(1.0, wn - w, P);
            cd z1 = cd(P.mu, w) - interp_sigma_kF(w, P, G.w, sig1_kF);
            cd z2 = cd(P.mu, w + nu) - interp_sigma_kF(w + nu, P, G.w, sig1_kF);
            for (int ic = 0; ic < nc; ++ic) {
                double q = std::sqrt(std::max(0.0, k * k + kp * kp - 2.0 * k * kp * G.cx[ic]));
                cd psum(0.0);
                for (int ip = 0; ip < np; ++ip) {
                    double p = G.p[ip];
                    cd G1 = 1.0 / (z1 - p * p);
                    cd ang = (q < 1e-8) ? (2.0 / (z2 - p * p))
                             : std::log((z2 - (p - q) * (p - q)) / (z2 - (p + q) * (p + q))) / (2.0 * p * q);
                    psum += G.wp[ip] * (p * p / (4.0 * PI * PI)) * G1 * ang;
                }
                out_c[ic] += fac * psum;
            }
        }
        return;
    }
    int nl = (int)G.l.size();
    double pref = -1.0 / (8.0 * PI * PI * PI);
    std::vector<double> l2wW(nl);
    for (int m = 0; m < nm; ++m) {
        double w = wm[m];
        NKey nk = WT.make_nkey(wn - w);
        cd z1 = cd(P.mu - k * k, w) - interp_sigma_kF(w, P, G.w, sig1_kF);
        cd z2 = cd(P.mu - kp * kp, w + nu) - interp_sigma_kF(w + nu, P, G.w, sig1_kF);
        double fac = wwm[m] * pref;
        for (int il = 0; il < nl; ++il) {
            double l = G.l[il];
            l2wW[il] = fac * G.wl[il] * l * l * WT.eval_fast(G.l_qk[il], nk);
        }
        for (int ic = 0; ic < nc; ++ic) {
            double c = G.cx[ic];
            cd s(0.0);
            for (int il = 0; il < nl; ++il) s += l2wW[il] * I_Omega_exact(k, kp, c, G.l[il], z1, z2);
            out_c[ic] += s;
        }
    }
}

static double vcr_ell_fast(double k, double wn, double kp, double wnp,
                           const Params& P, const Grids& G, const WTable& WT,
                           const std::vector<cd>& sig1_kF,
                           const QKey* qk1, const QKey* qk2) {
    double wsum = wn + wnp;
    std::vector<double> wm, wwm;
    build_internal_m_grid(P.T, P.wm_max, P.n_m, P.m_grow, P.n_m0, P.exact_m, wsum, wn, wm, wwm, G.gx_m, G.gw_m);
    int nm = (int)wm.size(), np = (int)G.p.size(), nc = (int)G.cx.size();

    if (WT.is_holstein) {
        double acc = 0.0;
        for (int m = 0; m < nm; ++m) {
            double w = wm[m];
            double fac = -wwm[m] * W_interact(1.0, wn - w, P) * W_interact(1.0, w - wnp, P);
            cd z1 = cd(P.mu, w) - interp_sigma_kF(w, P, G.w, sig1_kF);
            cd z2 = cd(P.mu, w - wsum) - interp_sigma_kF(w - wsum, P, G.w, sig1_kF);
            double ps = 0.0;
            for (int ic = 0; ic < nc; ++ic) {
                double c = G.cx[ic];
                double Q = std::sqrt(std::max(0.0, k * k + kp * kp + 2.0 * k * kp * c));
                double Pl = legendre_P(P.ell, c);
                cd psum(0.0);
                for (int ip = 0; ip < np; ++ip) {
                    double p = G.p[ip];
                    cd Gp = 1.0 / (z1 - p * p);
                    cd ang = (Q < 1e-8) ? (2.0 / (z2 - p * p))
                             : std::log((z2 - (p - Q) * (p - Q)) / (z2 - (p + Q) * (p + Q))) / (2.0 * p * Q);
                    psum += G.wp[ip] * (p * p / (4.0 * PI * PI)) * Gp * ang;
                }
                ps += 0.5 * G.cw[ic] * Pl * psum.real();
            }
            acc += fac * ps;
        }
        return acc;
    }

    std::vector<double> W1(nc), W2(nc);
    double acc = 0.0, k2_kp2 = k * k + kp * kp;
    for (int m = 0; m < nm; ++m) {
        double w = wm[m];
        NKey nk1 = WT.make_nkey(wn - w), nk2 = WT.make_nkey(w - wnp);
        cd zp = cd(P.mu, w) - interp_sigma_kF(w, P, G.w, sig1_kF);
        cd zq = cd(P.mu, w - wsum) - interp_sigma_kF(w - wsum, P, G.w, sig1_kF);
        double zqr = zq.real(), zqi = zq.imag(), wm_wt = -wwm[m];
        for (int ip = 0; ip < np; ++ip) {
            double p = G.p[ip];
            double dr = zp.real() - p * p, di = zp.imag();
            double invd = 1.0 / (dr * dr + di * di);
            double Gpr = dr * invd, Gpi = -di * invd;
            double pwt = wm_wt * G.wp[ip] * (p * p / (2.0 * PI * PI));
            const QKey* k1p = qk1 + ip * nc;
            const QKey* k2p = qk2 + ip * nc;
            for (int i = 0; i < nc; ++i) {
                W1[i] = 0.5 * G.cw[i] * WT.eval_fast(k1p[i], nk1);
                W2[i] = 0.5 * G.cw[i] * WT.eval_fast(k2p[i], nk2);
            }
            double base_p = p * p + k2_kp2, angr = 0.0, angi = 0.0;
            if (P.ell == 0) {
                for (int i = 0; i < nc; ++i) {
                    double c1 = G.cx[i], s1 = G.sx[i], w1v = W1[i];
                    double bi = base_p - 2.0 * p * k * c1;
                    double kkc1 = 2.0 * k * kp * c1, kks1 = -2.0 * k * kp * s1;
                    double rr = 0.0, ri = 0.0;
                    for (int j = 0; j < nc; ++j) {
                        double c2 = G.cx[j];
                        double Q20 = bi - 2.0 * p * kp * c2 + kkc1 * c2;
                        double B = kks1 * G.sx[j], or_, oi_;
                        azim_fast(zqr - Q20, zqi, B, or_, oi_);
                        double w2v = W2[j];
                        rr += w2v * or_; ri += w2v * oi_;
                    }
                    angr += w1v * rr; angi += w1v * ri;
                }
            } else {
                for (int i = 0; i < nc; ++i) {
                    double c1 = G.cx[i], s1 = G.sx[i], w1v = W1[i];
                    double bi = base_p - 2.0 * p * k * c1;
                    double kkc1 = 2.0 * k * kp * c1, kks1 = -2.0 * k * kp * s1;
                    double rr = 0.0, ri = 0.0;
                    for (int j = 0; j < nc; ++j) {
                        double c2 = G.cx[j], s2 = G.sx[j];
                        double Q20 = bi - 2.0 * p * kp * c2 + kkc1 * c2;
                        double B = kks1 * s2, Ar = zqr - Q20, Ai = zqi, or_, oi_;
                        azim_fast(Ar, Ai, B, or_, oi_);
                        cd I0(or_, oi_), A(Ar, Ai);
                        double u0 = c1 * c2, u1 = s1 * s2;
                        cd Ival;
                        if (std::abs(B) < 1e-13 * (std::abs(A) + 1e-30)) {
                            Ival = (P.ell == 1) ? (u0 * I0) : (0.5 * (3.0 * (u0 * u0 + 0.5 * u1 * u1) - 1.0) * I0);
                        } else {
                            cd I1 = (1.0 - A * I0) / B;
                            if (P.ell == 1) Ival = u0 * I0 + u1 * I1;
                            else {
                                cd I2 = (-A * I1) / B;
                                Ival = 0.5 * (3.0 * (u0 * u0 * I0 + 2.0 * u0 * u1 * I1 + u1 * u1 * I2) - I0);
                            }
                        }
                        rr += W2[j] * Ival.real(); ri += W2[j] * Ival.imag();
                    }
                    angr += w1v * rr; angi += w1v * ri;
                }
            }
            acc += pwt * (Gpr * angr - Gpi * angi);
        }
    }
    return acc;
}

static double largest_sym_eig(const std::vector<double>& M, int N, std::vector<double>& vec) {
    double shift = 0.0;
    for (int i = 0; i < N; ++i) {
        double diag = M[i * N + i], rsum = 0.0;
        for (int j = 0; j < N; ++j) if (j != i) rsum += std::abs(M[i * N + j]);
        shift = std::max(shift, rsum - diag);
    }
    shift += 0.5;
    vec.assign(N, 1.0 / std::sqrt((double)N));
    for (int i = N / 2; i < N; ++i) vec[i] *= -0.5;
    double nrm = 0.0; for (double x : vec) nrm += x * x; nrm = std::sqrt(nrm);
    for (double& x : vec) x /= nrm;
    std::vector<double> nxt(N);
    double lam = 0.0;
    for (int it = 0; it < 3000; ++it) {
        double dot = 0.0, norm2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double s = shift * vec[i];
            const double* row = &M[i * N];
            for (int j = 0; j < N; ++j) s += row[j] * vec[j];
            nxt[i] = s; dot += vec[i] * s; norm2 += s * s;
        }
        double new_lam = dot - shift;
        double inv = 1.0 / std::sqrt(std::max(norm2, 1e-300));
        double diff = 0.0;
        for (int i = 0; i < N; ++i) {
            double v = nxt[i] * inv;
            diff = std::max(diff, std::abs(v - vec[i]));
            vec[i] = v;
        }
        if (it > 20 && std::abs(new_lam - lam) < 1e-12 * (1.0 + std::abs(lam)) && diff < 1e-10) return new_lam;
        lam = new_lam;
    }
    return lam;
}

static double solve_1loop_fine(const Params& P, const WTable& WT, double& Z_kF, double& mstar_m) {
    double kf = std::sqrt(std::max(0.05, P.mu));
    double d1 = std::max(0.02, 4.0 * P.T);
    std::vector<double> ks, wks, kwt, ws, ww;
    composite_gl({0.0, 0.6 * kf, kf - 0.15, kf - d1, kf, kf + d1, kf + 0.15, 1.5 * kf, 2.5 * kf, 5.0}, 6, ks, wks);
    kwt.resize(ks.size());
    for (size_t i = 0; i < ks.size(); ++i) kwt[i] = ks[i] * ks[i] * wks[i] / (2.0 * PI * PI);
    build_freq_half_grid(P.T, std::max(0.4, 20.0 * P.T), 10, 26, std::max(80.0, P.w_max), ws, ww);
    int nk = (int)ks.size(), nw = (int)ws.size(), N = nk * nw;
    std::vector<cd> sig1; double dmu1 = 0.0;
    compute_sigma1(P, ks, ws, WT, sig1, dmu1, Z_kF, mstar_m);
    std::vector<double> sw(N);
    for (int iw = 0; iw < nw; ++iw)
        for (int ik = 0; ik < nk; ++ik) {
            cd s = sig1.empty() ? cd(0.0) : sig1[ik * nw + iw];
            cd gr = 1.0 / (cd(0.0, ws[iw]) - (ks[ik] * ks[ik] - P.mu) - s);
            sw[iw * nk + ik] = std::sqrt(kwt[ik] * ww[iw] * std::norm(gr));
        }
    std::vector<double> cx, cw, Pl;
    gauss_legendre(24, cx, cw); Pl.resize(24);
    for (int ic = 0; ic < 24; ++ic) Pl[ic] = legendre_P(P.ell, cx[ic]);
    std::vector<double> M(N * N, 0.0);
    for (int iw = 0; iw < nw; ++iw)
        for (int iwp = iw; iwp < nw; ++iwp) {
            double num = std::abs(ws[iw] - ws[iwp]), nup = ws[iw] + ws[iwp];
            for (int ik = 0; ik < nk; ++ik)
                for (int ikp = ik; ikp < nk; ++ikp) {
                    double k = ks[ik], kp = ks[ikp], s = 0.0;
                    for (int ic = 0; ic < 24; ++ic) {
                        double q = std::sqrt(std::max(1e-18, k * k + kp * kp - 2.0 * k * kp * cx[ic]));
                        s += 0.5 * cw[ic] * Pl[ic] * 0.5 * (WT.eval(q, num) + WT.eval(q, nup));
                    }
                    double v = -s;
                    int a = iw * nk + ik, b = iwp * nk + ikp, c = iw * nk + ikp, d = iwp * nk + ik;
                    M[a * N + b] = v * sw[a] * sw[b]; M[b * N + a] = M[a * N + b];
                    M[c * N + d] = v * sw[c] * sw[d]; M[d * N + c] = M[c * N + d];
                }
        }
    std::vector<double> phi;
    return largest_sym_eig(M, N, phi);
}

#ifndef PLASMON_HELPERS_ONLY
int main(int argc, char** argv) {
    std::cerr << "Legacy diagnostic only: shared angular control and old momentum copy. "
              << "For corrected matrices use revised.cpp via run_suite.sh.\n";
    Params P; bool no_header = false;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string { return (i + 1 < argc) ? argv[++i] : ""; };
        if (a == "--model") P.model = next();
        else if (a == "--ref") P.ref = next();
        else if (a == "--rs") P.rs = std::stod(next());
        else if (a == "--eta") P.eta = std::stod(next());
        else if (a == "--lam_ph") P.lam_ph = std::stod(next());
        else if (a == "--c4") P.c4 = std::stod(next());
        else if (a == "--T") P.T = std::stod(next());
        else if (a == "--ell") P.ell = std::stoi(next());
        else if (a == "--n_kseg") P.n_kseg = std::stoi(next());
        else if (a == "--k_compact") P.k_compact = std::stoi(next());
        else if (a == "--k_max") P.k_max = std::stod(next());
        else if (a == "--n_wlin") P.n_wlin = std::stoi(next());
        else if (a == "--w_cut_lin") P.w_cut_lin = std::stod(next());
        else if (a == "--n_wlog") P.n_wlog = std::stoi(next());
        else if (a == "--w_max") P.w_max = std::stod(next());
        else if (a == "--n_c") P.n_c = std::stoi(next());
        else if (a == "--n_c1") P.n_c1 = std::stoi(next());
        else if (a == "--n_lseg") P.n_lseg = std::stoi(next());
        else if (a == "--l_max") P.l_max = std::stod(next());
        else if (a == "--n_pseg") P.n_pseg = std::stoi(next());
        else if (a == "--p_max") P.p_max = std::stod(next());
        else if (a == "--n_m") P.n_m = std::stoi(next());
        else if (a == "--m_grow") P.m_grow = std::stod(next());
        else if (a == "--n_m0") P.n_m0 = std::stoi(next());
        else if (a == "--wm_max") P.wm_max = std::stod(next());
        else if (a == "--do_vc") P.do_vc = std::stoi(next());
        else if (a == "--do_cr") P.do_cr = std::stoi(next());
        else if (a == "--do_tri") P.do_tri = std::stoi(next());
        else if (a == "--do_sig2") P.do_sig2 = std::stoi(next());
        else if (a == "--do_nonpert") P.do_nonpert = std::stoi(next());
        else if (a == "--do_ward") P.do_ward = std::stoi(next());
        else if (a == "--do_fine1") P.do_fine1 = std::stoi(next());
        else if (a == "--exact_m") P.exact_m = std::stoi(next());
        else if (a == "--use_g0_in_vertex") P.use_g0_in_vertex = std::stoi(next());
        else if (a == "--dump") P.dump_prefix = next();
        else if (a == "--no_header") no_header = true;
    }
    if (!no_header) {
        std::cout << "# model ref rs eta lam_ph ell T wp/EF qTF/kF Z_kF m*/m lam0_fine lam0 "
                  << "dlam_tri dlam_cr dlam_sig2 dlam_sig2_Z dlam_sig2_chi dlam_tot "
                  << "lam_vc_vert lam_vc_full RV RV_vert Z2_kF dmu2 ward_lhs ward_rhs ward_rel overlap "
                  << "nk nw nc nl np nm secs\n";
    }
    auto t0 = std::chrono::steady_clock::now();
    P.mu = solve_mu_T(P.T);
    double wp_EF = 4.0 * std::sqrt(ALPHA * P.rs / (3.0 * PI));
    double qTF_kF = std::sqrt(4.0 * ALPHA * P.rs / PI);
    WTable WT; WT.build(P);
    Grids G; build_grids(P, G, WT);
    int nk = (int)G.k.size(), nw = (int)G.w.size(), N = nk * nw;

    double Z_kF = 1.0, mstar_m = 1.0, lam0_fine = 0.0;
    if (P.do_fine1) lam0_fine = solve_1loop_fine(P, WT, Z_kF, mstar_m);
    std::vector<cd> sig1; double dmu1 = 0.0, Zt = 1.0, mt = 1.0;
    compute_sigma1(P, G.k, G.w, WT, sig1, dmu1, Zt, mt);
    if (!P.do_fine1) { Z_kF = Zt; mstar_m = mt; }

    double kf = std::sqrt(std::max(0.05, P.mu));
    int ikF = 0; double dkf = 1e9;
    for (int ik = 0; ik < nk; ++ik) if (std::abs(G.k[ik] - kf) < dkf) { dkf = std::abs(G.k[ik] - kf); ikF = ik; }
    std::vector<cd> sig1_kF(nw, cd(0.0));
    if (!sig1.empty()) for (int iw = 0; iw < nw; ++iw) sig1_kF[iw] = sig1[ikF * nw + iw];

    double ward_lhs = 0.0, ward_rhs = 0.0, ward_rel = 0.0;
    int nm_avg = 0;
    if (P.do_ward) {
        double w0 = G.w[0];
        std::vector<double> wm, wwm;
        build_internal_m_grid(P.T, P.wm_max, P.n_m, P.m_grow, P.n_m0, P.exact_m, 0.0, w0, wm, wwm, G.gx_m, G.gw_m);
        nm_avg = (int)wm.size();
        // Compare Lambda^(1)(kF, w0; kF, w0; c=1) vs -dSigma^(1)/d(iw)
        cd lam_d(0.0), dsig(0.0);
        if (WT.is_holstein) {
            double dw = 1e-4;
            for (size_t m = 0; m < wm.size(); ++m) {
                double w = wm[m], Wv = W_interact(1.0, w0 - w, P);
                cd z = cd(P.mu, w) - interp_sigma_kF(w, P, G.w, sig1_kF);
                cd zp = z + cd(0.0, dw), zm = z - cd(0.0, dw);
                cd ps(0.0), gp(0.0), gm(0.0);
                for (size_t ip = 0; ip < G.p.size(); ++ip) {
                    double p = G.p[ip], wtp = G.wp[ip] * (p * p / (2.0 * PI * PI));
                    ps += wtp / ((z - p * p) * (z - p * p));
                    gp += wtp / (zp - p * p); gm += wtp / (zm - p * p);
                }
                lam_d -= wwm[m] * Wv * ps;
                dsig -= wwm[m] * (-Wv * (gp - gm)) / cd(0.0, 2.0 * dw);
            }
        } else {
            double pref = 1.0 / (8.0 * PI * PI * kf);
            for (size_t m = 0; m < wm.size(); ++m) {
                double w = wm[m];
                NKey nkey = WT.make_nkey(w0 - w);
                cd z = cd(P.mu, w) - interp_sigma_kF(w, P, G.w, sig1_kF);
                cd z1 = z - kf * kf;
                cd ls(0.0), lsd(0.0);
                for (size_t il = 0; il < G.l.size(); ++il) {
                    double l = G.l[il], Wv = WT.eval_fast(G.l_qk[il], nkey);
                    ls += G.wl[il] * l * l * Wv * I_Omega_exact(kf, kf, 1.0, l, z1, z1);
                    lsd += G.wl[il] * l * Wv * (1.0 / (z - (kf - l) * (kf - l)) - 1.0 / (z - (kf + l) * (kf + l)));
                }
                lam_d -= wwm[m] * ls / (8.0 * PI * PI * PI);
                dsig += wwm[m] * lsd * pref;
            }
        }
        ward_lhs = lam_d.real(); ward_rhs = dsig.real();
        ward_rel = std::abs(lam_d - dsig) / std::max(std::abs(dsig), 1e-12);
    }

    std::vector<cd> Gref(N); std::vector<double> Gabs2(N), wt(N), sw(N);
    for (int iw = 0; iw < nw; ++iw)
        for (int ik = 0; ik < nk; ++ik) {
            int idx = iw * nk + ik;
            cd s = sig1.empty() ? cd(0.0) : sig1[ik * nw + iw];
            cd gr = 1.0 / (cd(0.0, G.w[iw]) - (G.k[ik] * G.k[ik] - P.mu) - s);
            Gref[idx] = gr; Gabs2[idx] = std::norm(gr);
            wt[idx] = G.k_wt[ik] * G.ww[iw] * Gabs2[idx];
            sw[idx] = std::sqrt(wt[idx]);
        }
    std::vector<double> V1(N * N, 0.0), Pl1(P.n_c1), Pl(P.n_c);
    for (int ic = 0; ic < P.n_c1; ++ic) Pl1[ic] = legendre_P(P.ell, G.cx1[ic]);
    for (int ic = 0; ic < P.n_c; ++ic) Pl[ic] = legendre_P(P.ell, G.cx[ic]);
    for (int iw = 0; iw < nw; ++iw)
        for (int iwp = iw; iwp < nw; ++iwp) {
            double num = std::abs(G.w[iw] - G.w[iwp]), nup = G.w[iw] + G.w[iwp];
            for (int ik = 0; ik < nk; ++ik)
                for (int ikp = ik; ikp < nk; ++ikp) {
                    double k = G.k[ik], kp = G.k[ikp], s = 0.0;
                    for (int ic = 0; ic < P.n_c1; ++ic) {
                        double q = std::sqrt(std::max(1e-18, k * k + kp * kp - 2.0 * k * kp * G.cx1[ic]));
                        s += 0.5 * G.cw1[ic] * Pl1[ic] * 0.5 * (WT.eval(q, num) + WT.eval(q, nup));
                    }
                    V1[(iw * nk + ik) * N + (iwp * nk + ikp)] = s;
                    V1[(iw * nk + ikp) * N + (iwp * nk + ik)] = s;
                    V1[(iwp * nk + ik) * N + (iw * nk + ikp)] = s;
                    V1[(iwp * nk + ikp) * N + (iw * nk + ik)] = s;
                }
        }
    std::vector<double> M(N * N);
    for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) M[i * N + j] = -sw[i] * V1[i * N + j] * sw[j];
    std::vector<double> phi0;
    double lam0 = largest_sym_eig(M, N, phi0);
    if (phi0[ikF] < 0.0) for (double& x : phi0) x = -x;
    std::vector<double> F0(N), D0(N);
    for (int i = 0; i < N; ++i) { F0[i] = sw[i] * phi0[i]; D0[i] = phi0[i] / std::max(sw[i], 1e-30); }
    if (!P.do_fine1) lam0_fine = lam0;

    double dlam_tri = 0, dlam_cr = 0, dlam_sig2 = 0, dlam_sig2_Z = 0, dlam_sig2_chi = 0;
    double dlam_tot = 0, lam_vc_vert = lam0, lam_vc_full = lam0, RV = 0, RV_vert = 0;
    double Z2_kF = 0, dmu2 = 0, overlap = 1.0;

    if (P.do_vc) {
        int np = (int)G.p.size(), nc = (int)G.cx.size();
        std::vector<QKey> qk_kpc(nk * np * nc);
        for (int ik = 0; ik < nk; ++ik)
            for (int ip = 0; ip < np; ++ip)
                for (int ic = 0; ic < nc; ++ic) {
                    double d2 = G.k[ik] * G.k[ik] + G.p[ip] * G.p[ip] - 2.0 * G.k[ik] * G.p[ip] * G.cx[ic];
                    qk_kpc[(ik * np + ip) * nc + ic] = WT.make_qkey(std::sqrt(std::max(1e-18, d2)));
                }
        std::vector<double> Vtri(N * N, 0.0), Vcr(N * N, 0.0);
        std::vector<cd> sig2(N, cd(0.0));
        if (P.do_tri || P.do_sig2) {
            std::vector<cd> Lp_c, Lm_c;
            for (int iw = 0; iw < nw; ++iw)
                for (int iwp = iw; iwp < nw; ++iwp) {
                    double wn = G.w[iw], wnp = G.w[iwp];
                    for (int ik = 0; ik < nk; ++ik) {
                        int ikp_s = (iw == iwp) ? ik : 0;
                        for (int ikp = ikp_s; ikp < nk; ++ikp) {
                            double k = G.k[ik], kp = G.k[ikp];
                            int nm1 = 0, nm2 = 0;
                            lambda1_batch(k, wn, kp, wnp, P, G, WT, sig1_kF, Lp_c, nm1);
                            lambda1_batch(k, wn, kp, -wnp, P, G, WT, sig1_kF, Lm_c, nm2);
                            if (nm_avg == 0) nm_avg = nm1;
                            double vt_sum = 0.0; cd s2_a(0.0), s2_b(0.0);
                            for (int ic = 0; ic < nc; ++ic) {
                                double q = std::sqrt(std::max(1e-18, k * k + kp * kp - 2.0 * k * kp * G.cx[ic]));
                                double Wp = WT.eval(q, wn - wnp), Wm = WT.eval(q, wn + wnp);
                                cd Lp = Lp_c[ic], Lm = Lm_c[ic];
                                vt_sum += 0.5 * G.cw[ic] * Pl[ic] * (Wp * Lp.real() + Wm * Lm.real());
                                if (P.do_sig2) {
                                    double wa0 = 0.5 * G.cw[ic];
                                    s2_a += wa0 * (Wp * Gref[iwp * nk + ikp] * Lp + Wm * std::conj(Gref[iwp * nk + ikp]) * Lm);
                                    if (!(iw == iwp && ik == ikp))
                                        s2_b += wa0 * (Wp * Gref[iw * nk + ik] * Lp + Wm * std::conj(Gref[iw * nk + ik]) * std::conj(Lm));
                                }
                            }
                            if (P.do_tri) {
                                int a = iw * nk + ik, b = iwp * nk + ikp;
                                Vtri[a * N + b] = vt_sum; Vtri[b * N + a] = vt_sum;
                            }
                            if (P.do_sig2) {
                                sig2[iw * nk + ik] -= 0.5 * G.ww[iwp] * G.k_wt[ikp] * s2_a;
                                if (!(iw == iwp && ik == ikp)) sig2[iwp * nk + ikp] -= 0.5 * G.ww[iw] * G.k_wt[ik] * s2_b;
                            }
                        }
                    }
                }
        }
        if (P.do_cr) {
            for (int iw = 0; iw < nw; ++iw)
                for (int iwp = iw; iwp < nw; ++iwp) {
                    double wn = G.w[iw], wnp = G.w[iwp];
                    for (int ik = 0; ik < nk; ++ik)
                        for (int ikp = ik; ikp < nk; ++ikp) {
                            const QKey* k1 = &qk_kpc[ik * np * nc];
                            const QKey* k2 = &qk_kpc[ikp * np * nc];
                            double vp = vcr_ell_fast(G.k[ik], wn, G.k[ikp], wnp, P, G, WT, sig1_kF, k1, k2);
                            double vm = vcr_ell_fast(G.k[ik], wn, G.k[ikp], -wnp, P, G, WT, sig1_kF, k1, k2);
                            double val = 0.5 * (vp + vm);
                            int a = iw * nk + ik, b = iwp * nk + ikp, c = iw * nk + ikp, d = iwp * nk + ik;
                            Vcr[a * N + b] = val; Vcr[b * N + a] = val;
                            Vcr[c * N + d] = val; Vcr[d * N + c] = val;
                        }
                }
        }
        for (int i = 0; i < N; ++i) {
            double st = 0.0, sc = 0.0;
            for (int j = 0; j < N; ++j) { st += Vtri[i * N + j] * F0[j]; sc += Vcr[i * N + j] * F0[j]; }
            dlam_tri -= F0[i] * st; dlam_cr -= F0[i] * sc;
        }
        std::vector<cd> sig2_ren(N, cd(0.0));
        if (P.do_sig2) {
            dmu2 = sig2[ikF].real(); Z2_kF = -sig2[ikF].imag() / G.w[0];
            for (int i = 0; i < N; ++i) {
                sig2_ren[i] = sig2[i] - dmu2;
                double p2 = phi0[i] * phi0[i];
                dlam_sig2     += lam0 * p2 * 2.0 * std::real(Gref[i] * sig2_ren[i]);
                dlam_sig2_Z   += lam0 * p2 * 2.0 * std::real(Gref[i] * cd(0.0, sig2_ren[i].imag()));
                dlam_sig2_chi += lam0 * p2 * 2.0 * std::real(Gref[i] * cd(sig2_ren[i].real(), 0.0));
            }
        }
        dlam_tot = dlam_tri + dlam_cr + dlam_sig2;
        RV = std::abs(dlam_tot) / std::max(std::abs(lam0), 1e-12);
        RV_vert = std::abs(dlam_tri + dlam_cr) / std::max(std::abs(lam0), 1e-12);
        if (P.do_nonpert) {
            std::vector<double> Mv(N * N), phiv;
            for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j)
                Mv[i * N + j] = -sw[i] * (V1[i * N + j] + Vtri[i * N + j] + Vcr[i * N + j]) * sw[j];
            lam_vc_vert = largest_sym_eig(Mv, N, phiv);
            std::vector<double> sw_vc(N);
            for (int iw = 0; iw < nw; ++iw) for (int ik = 0; ik < nk; ++ik) {
                int idx = iw * nk + ik;
                cd s1 = sig1.empty() ? cd(0.0) : sig1[ik * nw + iw];
                cd gr_vc = 1.0 / (cd(0.0, G.w[iw]) - (G.k[ik] * G.k[ik] - P.mu) - s1 - sig2_ren[idx]);
                sw_vc[idx] = std::sqrt(G.k_wt[ik] * G.ww[iw] * std::norm(gr_vc));
            }
            for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j)
                Mv[i * N + j] = -sw_vc[i] * (V1[i * N + j] + Vtri[i * N + j] + Vcr[i * N + j]) * sw_vc[j];
            lam_vc_full = largest_sym_eig(Mv, N, phiv);
            double ov = 0.0; for (int i = 0; i < N; ++i) ov += phi0[i] * phiv[i];
            overlap = std::abs(ov);
            if (!P.dump_prefix.empty()) {
                if (ov < 0.0) for (double& x : phiv) x = -x;
                std::ofstream fk(P.dump_prefix + "_vc.dat");
                fk << "# LEGACY diagnostic only, kstar=" << G.k[ikF] << "\n"
                   << "# iw w V1(kstar,w;kstar,w0) Vtri Vcr sig2_re sig2_im Delta0 DeltaVC\n";
                for (int iw = 0; iw < nw; ++iw) {
                    int idx = iw * nk + ikF;
                    double dv = phiv[idx] / std::max(sw_vc[idx], 1e-30);
                    double dv0 = phiv[ikF] / std::max(sw_vc[ikF], 1e-30);
                    fk << iw << " " << G.w[iw] << " "
                       << V1[idx * N + ikF] << " " << Vtri[idx * N + ikF] << " " << Vcr[idx * N + ikF] << " "
                       << sig2_ren[idx].real() << " " << sig2_ren[idx].imag() << " "
                       << D0[idx] / D0[ikF] << " " << dv / dv0 << "\n";
                }
            }
        }
    }
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << std::fixed << std::setprecision(12)
              << P.model << " " << P.ref << " " << P.rs << " " << P.eta << " " << P.lam_ph << " " << P.ell << " "
              << std::scientific << std::setprecision(3) << P.T << " "
              << std::fixed << std::setprecision(12)
              << wp_EF << " " << qTF_kF << " " << Z_kF << " " << mstar_m << " "
              << lam0_fine << " " << lam0 << " "
              << dlam_tri << " " << dlam_cr << " " << dlam_sig2 << " "
              << dlam_sig2_Z << " " << dlam_sig2_chi << " " << dlam_tot << " "
              << lam_vc_vert << " " << lam_vc_full << " "
              << RV << " " << RV_vert << " "
              << Z2_kF << " " << dmu2 << " "
              << ward_lhs << " " << ward_rhs << " "
              << std::scientific << std::setprecision(2) << ward_rel << " "
              << std::fixed << std::setprecision(12) << overlap << " "
              << nk << " " << nw << " " << P.n_c << " " << (int)G.l.size() << " " << (int)G.p.size() << " " << nm_avg << " "
              << std::setprecision(2) << secs << "\n";
    return 0;
}
#endif
