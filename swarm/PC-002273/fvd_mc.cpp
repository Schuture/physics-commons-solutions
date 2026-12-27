#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

// Exact 3D Poisson-Boolean multi-bubble delayed false-vacuum domain (FVD) Monte Carlo
// in expanding FLRW with vacuum-to-radiation energy conversion (arXiv:2305.04924 Eq. 12):
//   rho_v(t) = F(t) = exp(-I(t)),   d(rho_r)/dt + 4 H rho_r = -d(rho_v)/dt,
//   H(t) = sqrt(rho_v + rho_r),     Gamma(t) = Gamma_0 exp(beta * t).
// Units: H_V = sqrt(8 pi G Delta_V / 3) = 1, t_p = 0, a(t_p) = 1, I(t_p) = I_p (default 0.34),
// alpha_p = Delta_V / rho_{r,pre}(t_p) (pre-conversion radiation density at percolation).
// Integrated forward in N = ln(a) from deep RD (a_0 = 1e-6, smooth Big Bang limit with no a floor).
// Supports:
//   mode=box : unconditioned 3D periodic box validation (checks F(t)=exp(-I(t)) and Palm density)
//   mode=is  : stratified exact conditional importance-sampling Palm estimator for dn_FVD/d(R_eq, c/a, ...)
//              accounting for exact bubble overlap, multi-bubble neighbor count N_nbr,
//              gyration-tensor semi-axes (a >= b >= c), and exact logarithmic shrinking-4-volume survival I_int.

struct Cosmo {
    double beta_H = 5.0;     // beta / H_V
    double alpha_p = 1e6;    // Delta_V / rho_{r,pre}(t_p)
    double v_w = 1.0;
    double I_p = 0.34;       // I(t_p) at percolation t_p = 0
    double I_s = 4.6;        // slicing time t_s where I(t_s) = I_s (island extraction epoch)
    int vac_conv = 1;        // 1 = vacuum->radiation conversion (2305.04924 Eq. 12), 0 = constant rho_v
    double a0 = 1e-6;        // initial scale factor in deep RD near Big Bang
    int n_pre = 4000;        // RK4 steps in N = ln(a) from ln(a0) to N=0 (percolation)
    double t_post_pad = 12.0;// integrate at least this far past t_s (in H_V^-1)
    double t_min = 0.0;      // true Big Bang start time t_BB - t_p
    double t_max = 6.0;
    int nt = 0;
    double Gamma0 = 1.0;
    double t_s = 0.0;
    double a_s = 1.0;
    double H_s = 1.0;
    double H_p = 1.0;
    double rho_r_p = 0.0;
    double rho_r_s = 0.0;

    std::vector<double> ts, as, chs, Hs, rates, I_t, rho_v, rho_r;

    void init() {
        // Exact coupled moment-ODE integration in N = ln(a) from deep RD (a = a0):
        //   y = [t, chi, M0, M1, M2, M3, rho_rc]
        //   I(N) = (4pi/3) M3, F(N) = exp(-I), rho_r = C/a^4 + rho_rc (C = 1/alpha_p)
        //   H = sqrt(F + rho_r)  [vac_conv=1]  or  sqrt(1 + C/a^4) [vac_conv=0]
        const double C = 1.0 / alpha_p;
        const double N0 = std::log(a0);

        struct State {
            double t, chi, M0, M1, M2, M3, rc;
        };
        auto rhs = [&](double N, const State& y, double G_trial) -> State {
            double a = std::exp(N);
            double I = (4.0 * M_PI / 3.0) * y.M3;
            double F = (I < 700.0) ? std::exp(-I) : 0.0;
            double rpre = C / (a * a * a * a);
            double rtot = (vac_conv != 0) ? (F + rpre + y.rc) : (1.0 + rpre);
            double H = std::sqrt(std::max(1e-30, rtot));
            double inv_aH = 1.0 / (a * H);
            double ex = std::min(700.0, beta_H * y.t);
            double Gam = G_trial * std::exp(ex);
            double dI_dN = 4.0 * M_PI * v_w * y.M2 * inv_aH;
            double drc_dN = (vac_conv != 0) ? (-4.0 * y.rc + dI_dN * F) : 0.0;
            return {
                1.0 / H,
                v_w * inv_aH,
                Gam * a * a * a / H,
                v_w * y.M0 * inv_aH,
                2.0 * v_w * y.M1 * inv_aH,
                3.0 * v_w * y.M2 * inv_aH,
                drc_dN
            };
        };
        auto add_s = [](const State& a, const State& b, double s) -> State {
            return {a.t + s*b.t, a.chi + s*b.chi, a.M0 + s*b.M0, a.M1 + s*b.M1, a.M2 + s*b.M2, a.M3 + s*b.M3, a.rc + s*b.rc};
        };
        auto rk4_step = [&](double N, double dN, const State& y, double G_trial) -> State {
            State k1 = rhs(N, y, G_trial);
            State k2 = rhs(N + 0.5 * dN, add_s(y, k1, 0.5 * dN), G_trial);
            State k3 = rhs(N + 0.5 * dN, add_s(y, k2, 0.5 * dN), G_trial);
            State k4 = rhs(N + dN, add_s(y, k3, dN), G_trial);
            double c6 = dN / 6.0;
            return {
                y.t   + c6 * (k1.t   + 2*k2.t   + 2*k3.t   + k4.t),
                y.chi + c6 * (k1.chi + 2*k2.chi + 2*k3.chi + k4.chi),
                y.M0  + c6 * (k1.M0  + 2*k2.M0  + 2*k3.M0  + k4.M0),
                y.M1  + c6 * (k1.M1  + 2*k2.M1  + 2*k3.M1  + k4.M1),
                y.M2  + c6 * (k1.M2  + 2*k2.M2  + 2*k3.M2  + k4.M2),
                y.M3  + c6 * (k1.M3  + 2*k2.M3  + 2*k3.M3  + k4.M3),
                std::max(0.0, y.rc + c6 * (k1.rc + 2*k2.rc + 2*k3.rc + k4.rc))
            };
        };
        auto init_state = [&]() -> State {
            // Exact deep-RD Big Bang asymptotics at a = a0: t = a0^2/(2 sqrt(C)), chi = v_w a0 / sqrt(C)
            double sc = std::sqrt(C);
            return {a0 * a0 / (2.0 * sc), v_w * a0 / sc, 0.0, 0.0, 0.0, 0.0, 0.0};
        };

        // Shoot for log(G_trial) so that I(N=0) = I_p (at a=1)
        auto eval_Ip = [&](double logG, int ns) -> double {
            double G_tr = std::exp(logG);
            State y = init_state();
            double dN = (0.0 - N0) / ns;
            for (int i = 0; i < ns; ++i) {
                y = rk4_step(N0 + i * dN, dN, y, G_tr);
                if (!std::isfinite(y.M3) || (4.0 * M_PI / 3.0) * y.M3 > 1e6) return 1e6;
            }
            return (4.0 * M_PI / 3.0) * y.M3;
        };
        double lo = -80.0, hi = 40.0;
        for (int it = 0; it < 65; ++it) {
            double mid = 0.5 * (lo + hi);
            if (eval_Ip(mid, 1200) < I_p) lo = mid;
            else hi = mid;
        }
        double G_trial = std::exp(0.5 * (lo + hi));

        // Full high-resolution forward integration from N0 to N=0, then post-percolation past t_s + t_post_pad
        ts.clear(); as.clear(); chs.clear(); Hs.clear(); rates.clear(); I_t.clear(); rho_v.clear(); rho_r.clear();
        State y = init_state();
        auto record = [&](double N, const State& st) {
            double a = std::exp(N);
            double I = (4.0 * M_PI / 3.0) * st.M3;
            double F = (I < 700.0) ? std::exp(-I) : 0.0;
            double rpre = C / (a * a * a * a);
            double rv = (vac_conv != 0) ? F : 1.0;
            double rr = (vac_conv != 0) ? (rpre + st.rc) : rpre;
            double H = std::sqrt(std::max(1e-30, rv + rr));
            ts.push_back(st.t);
            as.push_back(a);
            chs.push_back(st.chi);
            Hs.push_back(H);
            I_t.push_back(I);
            rho_v.push_back(rv);
            rho_r.push_back(rr);
        };

        double dN_pre = (0.0 - N0) / n_pre;
        record(N0, y);
        for (int i = 0; i < n_pre; ++i) {
            double N = N0 + i * dN_pre;
            y = rk4_step(N, dN_pre, y, G_trial);
            record(N + dN_pre, y);
        }
        double t_p_raw = y.t;
        double chi_p_raw = y.chi;
        H_p = Hs.back();
        rho_r_p = rho_r.back();

        // Continue past N=0 with adaptive dN so dt <= 0.004 everywhere
        double N_cur = 0.0;
        bool found_ts = false;
        double t_s_raw = 0.0;
        for (int step = 0; step < 25000; ++step) {
            double H_cur = Hs.back();
            double dN = std::min(0.002, 0.004 * H_cur);
            if (dN < 1e-6) dN = 1e-6;
            double I_prev = I_t.back();
            double t_prev = ts.back();
            double a_prev = as.back();
            double H_prev = Hs.back();
            double rr_prev = rho_r.back();
            y = rk4_step(N_cur, dN, y, G_trial);
            N_cur += dN;
            record(N_cur, y);
            if (!found_ts && I_prev <= I_s && I_t.back() >= I_s) {
                double f = (I_s - I_prev) / std::max(1e-30, I_t.back() - I_prev);
                t_s_raw = t_prev + f * (ts.back() - t_prev);
                a_s = a_prev + f * (as.back() - a_prev);
                H_s = H_prev + f * (Hs.back() - H_prev);
                rho_r_s = rr_prev + f * (rho_r.back() - rr_prev);
                found_ts = true;
            }
            if (found_ts && (ts.back() - t_s_raw) >= t_post_pad) break;
            if (N_cur > 4.5) break;
        }

        // Shift t -> t - t_p_raw and chi -> chi - chi_p_raw so t_p = 0, a(0) = 1, chi(0) = 0
        Gamma0 = G_trial * std::exp(beta_H * t_p_raw);
        nt = (int)ts.size() - 1;
        rates.resize(nt + 1);
        for (int i = 0; i <= nt; ++i) {
            ts[i] -= t_p_raw;
            chs[i] -= chi_p_raw;
            double ex = std::min(700.0, beta_H * ts[i]);
            rates[i] = Gamma0 * (as[i] * as[i] * as[i]) * std::exp(ex);
        }
        t_min = ts.front();
        t_max = ts.back();
        t_s = t_s_raw - t_p_raw;
    }

    inline int find_idx(double t) const {
        if (t <= ts.front()) return 0;
        if (t >= ts.back()) return nt;
        auto it = std::upper_bound(ts.begin(), ts.end(), t);
        return std::max(0, std::min(nt, (int)(it - ts.begin()) - 1));
    }

    inline double interp(const std::vector<double>& y, double t) const {
        if (t <= ts.front()) return y.front();
        if (t >= ts.back()) return y.back();
        int i = find_idx(t);
        if (i >= nt) i = nt - 1;
        double h = ts[i + 1] - ts[i];
        double f = (h > 1e-30) ? (t - ts[i]) / h : 0.0;
        return y[i] + f * (y[i + 1] - y[i]);
    }

    // Exact analytic check for pure de Sitter (vac_conv=0, alpha_p -> inf, v_w = 1):
    // I(t) = 8 pi Gamma(t) / [beta (beta+1)(beta+2)(beta+3)]
    double I_desitter_exact(double t) const {
        double g = Gamma0 * std::exp(beta_H * t);
        double b = beta_H;
        return 8.0 * M_PI * g / (b * (b + 1.0) * (b + 2.0) * (b + 3.0));
    }

    // Compute exact exclusion integral I_excl(R, t_q) = (4pi/3) int_{t_min}^{t_q} rates(tn) * (R + rb)^3 dtn
    double I_excl(double R, double t_q) const {
        double chi_q = interp(chs, t_q);
        int i_end = find_idx(t_q);
        if (i_end > nt) i_end = nt;
        double sum = 0.0;
        for (int j = 0; j < i_end; ++j) {
            double rb0 = chi_q - chs[j];
            double rb1 = chi_q - chs[j + 1];
            double s0 = R + rb0, s1 = R + rb1;
            double h = ts[j + 1] - ts[j];
            sum += 0.5 * (rates[j] * s0 * s0 * s0 + rates[j + 1] * s1 * s1 * s1) * h;
        }
        // Final partial slab [ts[i_end], t_q]
        if (t_q > ts[i_end]) {
            double h = t_q - ts[i_end];
            double rb0 = chi_q - chs[i_end];
            double s0 = R + rb0, s1 = R;
            double r_q = Gamma0 * std::pow(interp(as, t_q), 3) * std::exp(std::min(700.0, beta_H * t_q));
            sum += 0.5 * (rates[i_end] * s0 * s0 * s0 + r_q * s1 * s1 * s1) * h;
        }
        return (4.0 * M_PI / 3.0) * sum;
    }

    // Physical radius at t_s for comoving radius R: R_phys = a_s * R, and horizon units H_s * R_phys
    double physical_H_R(double R_com) const { return H_s * a_s * R_com; }
};

// 3x3 symmetric Jacobi eigenvalues (descending)
static std::array<double, 3> sym_eigs_desc(double M[3][3]) {
    double A[3][3];
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) A[i][j] = M[i][j];
    for (int it = 0; it < 40; ++it) {
        int p = 0, q = 1;
        double mx = std::abs(A[0][1]);
        if (std::abs(A[0][2]) > mx) { mx = std::abs(A[0][2]); p = 0; q = 2; }
        if (std::abs(A[1][2]) > mx) { mx = std::abs(A[1][2]); p = 1; q = 2; }
        if (mx < 1e-14) break;
        double app = A[p][p], aqq = A[q][q], apq = A[p][q];
        double tau = (aqq - app) / (2.0 * apq);
        double t = (tau >= 0 ? 1.0 : -1.0) / (std::abs(tau) + std::sqrt(1.0 + tau * tau));
        double c = 1.0 / std::sqrt(1.0 + t * t), s = t * c;
        A[p][p] = app - t * apq;
        A[q][q] = aqq + t * apq;
        A[p][q] = A[q][p] = 0.0;
        for (int r = 0; r < 3; ++r) {
            if (r != p && r != q) {
                double arp = A[r][p], arq = A[r][q];
                A[r][p] = A[p][r] = c * arp - s * arq;
                A[r][q] = A[q][r] = s * arp + c * arq;
            }
        }
    }
    std::array<double, 3> ev = {std::max(0.0, A[0][0]), std::max(0.0, A[1][1]), std::max(0.0, A[2][2])};
    std::sort(ev.begin(), ev.end(), std::greater<double>());
    return ev;
}

struct IslandObs {
    double weight;
    double R_eq_pH;   // H_s * a_s * R_eq (physical radius at t_s in Hubble units)
    double R_in_pH;   // H_s * a_s * R_in
    double R_eq_com;
    double R_in_com;
    double ba;        // b/a
    double ca;        // c/a
    double V_core;
    int N_nbr;
    double I_int_1;   // internal nucleation integral from t_s to t_s + dt1 (dt1 = 0.5*R_phys^2?)
    double P_surv_tH; // exact survival probability up to t_H = t_s + 0.5*(H_s R_phys)^2
    double P_surv_2tH;
    double P_surv_fixed; // up to t_s + 1.0
    double I_int_tH;
};

// Compute internal nucleation survival integral inside shrinking island C(0) using distance histogram!
// For each voxel with distance d_i to nearest surrounding bubble wall at t_s, it stays FV for t >= t_s
// while delta_chi(t) = chi(t) - chi(t_s) < d_i.
// Therefore int_{t_s}^{t_end} rates(t) * V_FV(t) dt = dx^3 * sum_{i in C} int_{t_s}^{min(t_end, t_hit_i)} rates(t) dt!
// That is EXACT (even for non-spherical multi-bubble islands)!
static double compute_internal_I(const std::vector<double>& dists, double dx3, const Cosmo& c, double t_s, double t_end) {
    if (t_end <= t_s) return 0.0;
    if (t_end > c.t_max) t_end = c.t_max;
    double chi_s = c.interp(c.chs, t_s);
    int i_s = c.find_idx(t_s);
    int i_e = std::min(c.nt - 1, c.find_idx(t_end) + 1);
    int m = std::max(1, i_e - i_s);
    std::vector<double> d_tab(m + 1, 0.0), cumR(m + 1, 0.0);
    for (int k = 0; k < m; ++k) {
        double t0 = std::max(t_s, c.ts[i_s + k]);
        double t1 = std::min(t_end, c.ts[i_s + k + 1]);
        double h = std::max(0.0, t1 - t0);
        double r0 = c.interp(c.rates, t0), r1 = c.interp(c.rates, t1);
        d_tab[k] = std::max(0.0, c.interp(c.chs, t0) - chi_s);
        cumR[k + 1] = cumR[k] + 0.5 * (r0 + r1) * h;
        d_tab[k + 1] = std::max(0.0, c.interp(c.chs, t1) - chi_s);
    }
    double max_cum = cumR[m];
    double max_d = d_tab[m];
    double sum = 0.0;
    for (double d : dists) {
        if (d >= max_d) sum += max_cum;
        else if (d > 0.0) {
            auto it = std::upper_bound(d_tab.begin(), d_tab.end(), d);
            int idx = (int)(it - d_tab.begin()) - 1;
            if (idx < 0) idx = 0;
            if (idx >= m) sum += max_cum;
            else {
                double f = (d - d_tab[idx]) / std::max(1e-30, d_tab[idx + 1] - d_tab[idx]);
                sum += cumR[idx] + f * (cumR[idx + 1] - cumR[idx]);
            }
        }
    }
    return dx3 * sum;
}

// Run unconditioned 3D periodic box validation
static void run_box_mode(const Cosmo& c, double L, int M, int n_real, uint64_t seed) {
    double t_s = c.t_s;
    double chi_s = c.interp(c.chs, t_s);
    int i_end = c.find_idx(t_s);
    // CDF of nucleation time t_n in [t_min, t_s]
    std::vector<double> cdf(i_end + 1, 0.0);
    for (int i = 0; i < i_end; ++i) cdf[i + 1] = cdf[i] + 0.5 * (c.rates[i] + c.rates[i + 1]) * (c.ts[i + 1] - c.ts[i]);
    double total_rate_int = cdf[i_end];
    if (t_s > c.ts[i_end]) {
        double r_s = c.interp(c.rates, t_s);
        total_rate_int += 0.5 * (c.rates[i_end] + r_s) * (t_s - c.ts[i_end]);
    }
    double mean_Nb = total_rate_int * L * L * L;
    double dx = L / M;
    double dx3 = dx * dx * dx;
    double F_exact = std::exp(-c.I_excl(0.0, t_s));

    double sum_F = 0.0, sum_F2 = 0.0;
    double sum_n_isl = 0.0, sum_n_isl2 = 0.0;
    // Bin by R_in_com (physical H_s R_phys = H_s a_s R_com)
    const int nbin = 12;
    double R_edges[nbin + 1];
    for (int b = 0; b <= nbin; ++b) R_edges[b] = 0.05 + 0.1 * b; // in comoving units of H_V^-1
    double bin_cnt[nbin] = {};
    double bin_cnt2[nbin] = {};
    double bin_ca_sum[nbin] = {};
    double bin_ba_sum[nbin] = {};
    double bin_nbr_sum[nbin] = {};
    double bin_req_sum[nbin] = {};
    double tot_isol = 0.0, tot_perc = 0.0;
    double sum_nb = 0.0;

#pragma omp parallel reduction(+:sum_F,sum_F2,sum_n_isl,sum_n_isl2,tot_isol,tot_perc,sum_nb) \
    reduction(+:bin_cnt[:nbin],bin_cnt2[:nbin],bin_ca_sum[:nbin],bin_ba_sum[:nbin],bin_nbr_sum[:nbin],bin_req_sum[:nbin])
    {
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        std::mt19937_64 rng(seed + 1000003ULL * (tid + 1));
        std::uniform_real_distribution<double> U01(0.0, 1.0);
        std::poisson_distribution<int> pois(mean_Nb);
        std::vector<int32_t> owner((size_t)M * M * M, -1); // -1 = FV, >=0 = bubble index
        std::vector<uint8_t> vis((size_t)M * M * M, 0);
        std::vector<int> q;
        q.reserve((size_t)M * M * M / 4);

#pragma omp for schedule(dynamic, 1)
        for (int ir = 0; ir < n_real; ++ir) {
            std::fill(owner.begin(), owner.end(), -1);
            std::fill(vis.begin(), vis.end(), 0);
            int Nb = pois(rng);
            sum_nb += Nb;
            std::vector<double> bx(Nb), by(Nb), bz(Nb), br(Nb);
            for (int k = 0; k < Nb; ++k) {
                double u = U01(rng) * total_rate_int;
                double tn = t_s;
                if (u < cdf[i_end]) {
                    auto it = std::upper_bound(cdf.begin(), cdf.end(), u);
                    int idx = std::max(0, (int)(it - cdf.begin()) - 1);
                    double f = (u - cdf[idx]) / std::max(1e-30, cdf[idx + 1] - cdf[idx]);
                    tn = c.ts[idx] + f * (c.ts[idx + 1] - c.ts[idx]);
                } else {
                    double f = (u - cdf[i_end]) / std::max(1e-30, total_rate_int - cdf[i_end]);
                    tn = c.ts[i_end] + f * (t_s - c.ts[i_end]);
                }
                double rb = chi_s - c.interp(c.chs, tn);
                bx[k] = U01(rng) * L;
                by[k] = U01(rng) * L;
                bz[k] = U01(rng) * L;
                br[k] = rb;

                // Paint periodic sphere
                int r_cells = (int)std::ceil(rb / dx) + 1;
                if (2 * r_cells >= M) {
                    double rb2 = rb * rb;
                    for (int ix = 0; ix < M; ++ix) {
                        double ddx = (ix + 0.5) * dx - bx[k];
                        if (ddx > 0.5 * L) ddx -= L; if (ddx < -0.5 * L) ddx += L;
                        if (ddx * ddx > rb2) continue;
                        for (int iy = 0; iy < M; ++iy) {
                            double ddy = (iy + 0.5) * dx - by[k];
                            if (ddy > 0.5 * L) ddy -= L; if (ddy < -0.5 * L) ddy += L;
                            if (ddx * ddx + ddy * ddy > rb2) continue;
                            for (int iz = 0; iz < M; ++iz) {
                                double ddz = (iz + 0.5) * dx - bz[k];
                                if (ddz > 0.5 * L) ddz -= L; if (ddz < -0.5 * L) ddz += L;
                                if (ddx * ddx + ddy * ddy + ddz * ddz <= rb2) owner[((size_t)ix * M + iy) * M + iz] = k;
                            }
                        }
                    }
                } else {
                    int cx = (int)std::floor(bx[k] / dx);
                    int cy = (int)std::floor(by[k] / dx);
                    int cz = (int)std::floor(bz[k] / dx);
                    double rb2 = rb * rb;
                    for (int ox = -r_cells; ox <= r_cells; ++ox) {
                        int ix = (cx + ox + M) % M;
                        double ddx = (ix + 0.5) * dx - bx[k];
                        if (ddx > 0.5 * L) ddx -= L; if (ddx < -0.5 * L) ddx += L;
                        if (ddx * ddx > rb2) continue;
                        for (int oy = -r_cells; oy <= r_cells; ++oy) {
                            int iy = (cy + oy + M) % M;
                            double ddy = (iy + 0.5) * dx - by[k];
                            if (ddy > 0.5 * L) ddy -= L; if (ddy < -0.5 * L) ddy += L;
                            if (ddx * ddx + ddy * ddy > rb2) continue;
                            for (int oz = -r_cells; oz <= r_cells; ++oz) {
                                int iz = (cz + oz + M) % M;
                                double ddz = (iz + 0.5) * dx - bz[k];
                                if (ddz > 0.5 * L) ddz -= L; if (ddz < -0.5 * L) ddz += L;
                                if (ddx * ddx + ddy * ddy + ddz * ddz <= rb2) owner[((size_t)ix * M + iy) * M + iz] = k;
                            }
                        }
                    }
                }
            }

            size_t n_fv = 0;
            for (size_t idx = 0; idx < owner.size(); ++idx) if (owner[idx] < 0) n_fv++;
            double F_emp = (double)n_fv / (double)owner.size();
            sum_F += F_emp;
            sum_F2 += F_emp * F_emp;

            // Connected components of FV (6-connected, periodic)
            int n_isl = 0;
            double loc_cnt[nbin] = {};
            const int dxs[6] = {1,-1,0,0,0,0}, dys[6] = {0,0,1,-1,0,0}, dzs[6] = {0,0,0,0,1,-1};
            for (size_t sidx = 0; sidx < owner.size(); ++sidx) {
                if (owner[sidx] >= 0 || vis[sidx]) continue;
                q.clear();
                q.push_back((int)sidx);
                vis[sidx] = 1;
                size_t head = 0;
                double sx = 0, sy = 0, sz = 0;
                int ix0 = (int)(sidx / ((size_t)M * M));
                int iy0 = (int)((sidx / M) % M);
                int iz0 = (int)(sidx % M);
                double x0 = (ix0 + 0.5) * dx, y0 = (iy0 + 0.5) * dx, z0 = (iz0 + 0.5) * dx;
                double minx=0, maxx=0, miny=0, maxy=0, minz=0, maxz=0;
                std::vector<int> nbrs;
                std::vector<std::array<double,3>> pts;
                while (head < q.size()) {
                    int cur = q[head++];
                    int ix = cur / (M * M);
                    int iy = (cur / M) % M;
                    int iz = cur % M;
                    double rx = (ix + 0.5) * dx - x0; if (rx > 0.5*L) rx -= L; if (rx < -0.5*L) rx += L;
                    double ry = (iy + 0.5) * dx - y0; if (ry > 0.5*L) ry -= L; if (ry < -0.5*L) ry += L;
                    double rz = (iz + 0.5) * dx - z0; if (rz > 0.5*L) rz -= L; if (rz < -0.5*L) rz += L;
                    sx += rx; sy += ry; sz += rz;
                    minx = std::min(minx, rx); maxx = std::max(maxx, rx);
                    miny = std::min(miny, ry); maxy = std::max(maxy, ry);
                    minz = std::min(minz, rz); maxz = std::max(maxz, rz);
                    pts.push_back({rx, ry, rz});
                    for (int d = 0; d < 6; ++d) {
                        int nx = (ix + dxs[d] + M) % M;
                        int ny = (iy + dys[d] + M) % M;
                        int nz = (iz + dzs[d] + M) % M;
                        int nidx = (nx * M + ny) * M + nz;
                        if (owner[nidx] >= 0) nbrs.push_back(owner[nidx]);
                        else if (!vis[nidx]) { vis[nidx] = 1; q.push_back(nidx); }
                    }
                }
                double span = std::max({maxx - minx, maxy - miny, maxz - minz});
                if (span > 0.8 * L) { tot_perc += 1.0; continue; }
                tot_isol += 1.0;
                n_isl++;
                double nv = (double)pts.size();
                if (nv < 8) continue; // skip tiny 1-voxel discretization dust
                double V = nv * dx3;
                double R_eq = std::cbrt(3.0 * V / (4.0 * M_PI));
                double mx = sx / nv, my = sy / nv, mz = sz / nv;
                double G[3][3] = {};
                for (auto& pt : pts) {
                    double px = pt[0]-mx, py = pt[1]-my, pz = pt[2]-mz;
                    G[0][0]+=px*px; G[0][1]+=px*py; G[0][2]+=px*pz;
                    G[1][1]+=py*py; G[1][2]+=py*pz; G[2][2]+=pz*pz;
                }
                G[1][0]=G[0][1]; G[2][0]=G[0][2]; G[2][1]=G[1][2];
                for (int i=0;i<3;++i) for (int j=0;j<3;++j) G[i][j] /= nv;
                auto ev = sym_eigs_desc(G);
                double a_ax = std::sqrt(std::max(1e-18, 5.0*ev[0]));
                double b_ax = std::sqrt(std::max(1e-18, 5.0*ev[1]));
                double c_ax = std::sqrt(std::max(1e-18, 5.0*ev[2]));
                std::sort(nbrs.begin(), nbrs.end());
                int N_nbr = (int)(std::unique(nbrs.begin(), nbrs.end()) - nbrs.begin());

                // Exact R_in checking ALL bubbles within island span (fix coarse-grid diagonal miss)
                double R_in = 0.0;
                std::vector<int> cand_b;
                for (int k = 0; k < Nb; ++k) {
                    double ddx = x0 + mx - bx[k]; if (ddx > 0.5*L) ddx -= L; if (ddx < -0.5*L) ddx += L;
                    double ddy = y0 + my - by[k]; if (ddy > 0.5*L) ddy -= L; if (ddy < -0.5*L) ddy += L;
                    double ddz = z0 + mz - bz[k]; if (ddz > 0.5*L) ddz -= L; if (ddz < -0.5*L) ddz += L;
                    if (std::sqrt(ddx*ddx + ddy*ddy + ddz*ddz) - br[k] <= span + 0.2) cand_b.push_back(k);
                }
                for (auto& pt : pts) {
                    double gx = x0 + pt[0], gy = y0 + pt[1], gz = z0 + pt[2];
                    double md = 1e9;
                    for (int bk : cand_b) {
                        double ddx = gx - bx[bk]; if (ddx > 0.5*L) ddx -= L; if (ddx < -0.5*L) ddx += L;
                        double ddy = gy - by[bk]; if (ddy > 0.5*L) ddy -= L; if (ddy < -0.5*L) ddy += L;
                        double ddz = gz - bz[bk]; if (ddz > 0.5*L) ddz -= L; if (ddz < -0.5*L) ddz += L;
                        double dd = std::sqrt(ddx*ddx + ddy*ddy + ddz*ddz) - br[bk];
                        if (dd < md) md = dd;
                    }
                    if (md > R_in) R_in = md;
                }
                for (int b = 0; b < nbin; ++b) {
                    if (R_in >= R_edges[b] && R_in < R_edges[b + 1]) {
                        loc_cnt[b] += 1.0 / (L * L * L);
                        bin_ca_sum[b] += c_ax / a_ax;
                        bin_ba_sum[b] += b_ax / a_ax;
                        bin_nbr_sum[b] += N_nbr;
                        bin_req_sum[b] += R_eq;
                        break;
                    }
                }
            }
            double n_d = n_isl / (L * L * L);
            sum_n_isl += n_d;
            sum_n_isl2 += n_d * n_d;
            for (int b = 0; b < nbin; ++b) {
                bin_cnt[b] += loc_cnt[b];
                bin_cnt2[b] += loc_cnt[b] * loc_cnt[b];
            }
        }
    }

    double F_mean = sum_F / n_real;
    double F_se = std::sqrt(std::max(0.0, sum_F2 / n_real - F_mean * F_mean) / n_real);
    std::cout << "# BOX_VALIDATION beta_H=" << c.beta_H << " alpha_p=" << c.alpha_p
              << " vac_conv=" << c.vac_conv << " I_s=" << c.I_s << " t_BB=" << c.t_min
              << " H_p=" << c.H_p << " t_s=" << t_s << " a_s=" << c.a_s << " H_s=" << c.H_s
              << " rho_r_s=" << c.rho_r_s
              << " L=" << L << " M=" << M << " n_real=" << n_real
              << " mean_Nb=" << (sum_nb / n_real)
              << " F_emp=" << F_mean << " F_se=" << F_se << " F_exact=" << F_exact
              << " F_desitter=" << std::exp(-c.I_desitter_exact(t_s))
              << " n_isol=" << (tot_isol / n_real) << " n_perc=" << (tot_perc / n_real) << "\n";
    std::cout << "mode,beta_H,alpha_p,I_s,R_in_lo,R_in_hi,n_density,n_se,mean_R_eq,mean_ba,mean_ca,mean_Nnbr,cnt_tot\n";
    for (int b = 0; b < nbin; ++b) {
        double mean_n = bin_cnt[b] / n_real;
        double se_n = std::sqrt(std::max(0.0, bin_cnt2[b] / n_real - mean_n * mean_n) / n_real);
        double raw_cnt = mean_n * n_real * L * L * L;
        if (raw_cnt <= 0) continue;
        std::cout << "box," << c.beta_H << "," << c.alpha_p << "," << c.I_s << ","
                  << R_edges[b] << "," << R_edges[b + 1] << ","
                  << std::setprecision(8) << mean_n << "," << se_n << ","
                  << (bin_req_sum[b] / raw_cnt) << "," << (bin_ba_sum[b] / raw_cnt) << ","
                  << (bin_ca_sum[b] / raw_cnt) << "," << (bin_nbr_sum[b] / raw_cnt) << "," << (int)std::round(raw_cnt) << "\n";
    }
}

// Stratified exact conditional importance-sampling Palm estimator
static void run_is_mode(const Cosmo& c, const std::vector<double>& R_edges, int n_samp, int M_loc, double R_pad_fac, uint64_t seed, const std::string& dump_path, int max_dump = 500) {
    double t_s = c.t_s;
    double chi_s = c.interp(c.chs, t_s);
    int i_end = c.find_idx(t_s);
    double ts_frac_rate = c.interp(c.rates, t_s);

    std::ofstream dump;
    bool do_dump = !dump_path.empty();
    if (do_dump) {
        dump.open(dump_path);
        dump << "beta_H,alpha_p,I_s,stratum,R_min,R_max,w_strata,weight,R_in_com,R_eq_com,R_in_pH,R_eq_pH,ba,ca,N_nbr,V_core,I_int_tH,I_int_2tH,P_surv_tH,P_surv_2tH,I_int_02,I_int_05,I_int_10,I_int_15,I_int_25,I_int_40,I_int_60,I_int_inf,perc\n";
    }

    std::cout << "# IS_SUMMARY beta_H=" << c.beta_H << " alpha_p=" << c.alpha_p
              << " vac_conv=" << c.vac_conv << " v_w=" << c.v_w
              << " I_s=" << c.I_s << " t_BB=" << c.t_min << " H_p=" << c.H_p
              << " t_s=" << t_s << " a_s=" << c.a_s << " H_s=" << c.H_s << " rho_r_s=" << c.rho_r_s
              << " M_loc=" << M_loc << " R_pad_fac=" << R_pad_fac << " n_samp=" << n_samp
              << " F_exact=" << std::exp(-c.I_excl(0.0, t_s)) << "\n";
    std::cout << "beta_H,alpha_p,I_s,t_s,a_s,H_s,stratum,R_in_lo,R_in_hi,log10_w_excl,log10_n_density,n_density,n_se,ESS,f_isol,f_perc,f_oob,mean_R_eq_pH,mean_ba,mean_ca,mean_Nnbr,mean_Psurv_tH,mean_Psurv_2tH,n_surv_tH,n_ca05,n_ca07\n";

    int nstrat = (int)R_edges.size() - 1;
    if (M_loc % 2 == 0) M_loc += 1; // ensure origin is an exact voxel center
    for (int st = 0; st < nstrat; ++st) {
        double R_min = R_edges[st];
        double R_max = R_edges[st + 1];
        double I_ex_min = c.I_excl(R_min, t_s);
        // Choose conditioning radius R_0 < R_min with I_excl(R_min) - I_excl(R_0) = 1.5
        // so every island with R_in >= R_min contains a ball B(x*, R_min - R_0) inside C_core(R_0),
        // making V_core(C, R_0) uniformly bounded below by (4pi/3)*(R_min - R_0)^3 (finite variance!).
        double R_0 = R_min;
        if (I_ex_min > 1.5) {
            double lo = 0.0, hi = R_min;
            double target = I_ex_min - 1.5;
            if (c.I_excl(0.0, t_s) >= target) {
                R_0 = 0.0;
            } else {
                for (int it = 0; it < 30; ++it) {
                    double mid = 0.5 * (lo + hi);
                    if (c.I_excl(mid, t_s) < target) lo = mid;
                    else hi = mid;
                }
                R_0 = 0.5 * (lo + hi);
            }
        } else {
            R_0 = 0.0;
        }
        double I_ex = c.I_excl(R_0, t_s);
        double log10_w = -I_ex / std::log(10.0);
        // Box half-size R_box must easily contain the whole island around 0
        double R_typ = 1.0 / std::max(1.0, c.beta_H);
        double R_box = std::max(R_max * 1.8 + 2.0 * R_typ, R_min + R_pad_fac * R_typ);
        double dx = (2.0 * R_box) / (M_loc - 1);
        double dx3 = dx * dx * dx;

        // Build exact time-CDF for the spherical shell r_in(tn) < s <= r_out(tn),
        // conditioned on B(0, R_0) subset FV(t_s).
        double R_out = R_box * std::sqrt(3.0) + 1e-6;
        std::vector<double> cdf(i_end + 1, 0.0);
        auto shell_rate = [&](double r_val, double rb) {
            double ri = R_0 + rb;
            double ro = R_out + rb;
            return (4.0 * M_PI / 3.0) * r_val * (ro * ro * ro - ri * ri * ri);
        };
        for (int i = 0; i < i_end; ++i) {
            double sr0 = shell_rate(c.rates[i], chi_s - c.chs[i]);
            double sr1 = shell_rate(c.rates[i + 1], chi_s - c.chs[i + 1]);
            cdf[i + 1] = cdf[i] + 0.5 * (sr0 + sr1) * (c.ts[i + 1] - c.ts[i]);
        }
        double tot_lam = cdf[i_end];
        if (t_s > c.ts[i_end]) {
            double sr0 = shell_rate(c.rates[i_end], chi_s - c.chs[i_end]);
            double sr1 = shell_rate(ts_frac_rate, 0.0);
            tot_lam += 0.5 * (sr0 + sr1) * (t_s - c.ts[i_end]);
        }

        double sum_w = 0.0, sum_w2 = 0.0;
        double sum_w_surv = 0.0, sum_w_ca05 = 0.0, sum_w_ca07 = 0.0;
        double sum_req = 0.0, sum_ba = 0.0, sum_ca = 0.0, sum_nbr = 0.0;
        double sum_ps1 = 0.0, sum_ps2 = 0.0;
        int cnt_isol = 0, cnt_perc = 0, cnt_oob = 0, cnt_in_strat = 0;

        // Track log_w separately to prevent underflow when I_ex is huge (e.g. > 700)!
        double w_scale = (I_ex < 600.0) ? std::exp(-I_ex) : 0.0;
        std::vector<std::string> dump_lines;

#pragma omp parallel reduction(+:sum_w,sum_w2,sum_w_surv,sum_w_ca05,sum_w_ca07,sum_req,sum_ba,sum_ca,sum_nbr,sum_ps1,sum_ps2,cnt_isol,cnt_perc,cnt_oob,cnt_in_strat)
        {
            int tid = 0;
#ifdef _OPENMP
            tid = omp_get_thread_num();
#endif
            std::mt19937_64 rng(seed + 7919ULL * (st + 1) + 1000003ULL * (tid + 1));
            std::uniform_real_distribution<double> U01(0.0, 1.0);
            std::poisson_distribution<int> pois(tot_lam);

            std::vector<int32_t> owner((size_t)M_loc * M_loc * M_loc, -1);
            std::vector<uint8_t> vis((size_t)M_loc * M_loc * M_loc, 0);
            std::vector<int> q;
            q.reserve(M_loc * M_loc * 8);
            std::vector<double> dists;
            dists.reserve(M_loc * M_loc * 8);
            std::vector<std::array<double, 3>> pts;
            pts.reserve(M_loc * M_loc * 8);
            std::string local_dump;

#pragma omp for schedule(dynamic, 16)
            for (int is = 0; is < n_samp; ++is) {
                std::fill(owner.begin(), owner.end(), -1);
                std::fill(vis.begin(), vis.end(), 0);
                int Nb = pois(rng);
                std::vector<double> bx(Nb), by(Nb), bz(Nb), br(Nb);
                for (int k = 0; k < Nb; ++k) {
                    double u = U01(rng) * tot_lam;
                    double tn = t_s;
                    if (u < cdf[i_end]) {
                        auto it = std::upper_bound(cdf.begin(), cdf.end(), u);
                        int idx = std::max(0, (int)(it - cdf.begin()) - 1);
                        double f = (u - cdf[idx]) / std::max(1e-30, cdf[idx + 1] - cdf[idx]);
                        tn = c.ts[idx] + f * (c.ts[idx + 1] - c.ts[idx]);
                    } else {
                        double f = (u - cdf[i_end]) / std::max(1e-30, tot_lam - cdf[i_end]);
                        tn = c.ts[i_end] + f * (t_s - c.ts[i_end]);
                    }
                    double rb = chi_s - c.interp(c.chs, tn);
                    double ri = R_0 + rb;
                    double ro = R_out + rb;
                    double s = std::cbrt(ri * ri * ri + U01(rng) * (ro * ro * ro - ri * ri * ri));
                    double cz = 2.0 * U01(rng) - 1.0;
                    double sz = std::sqrt(std::max(0.0, 1.0 - cz * cz));
                    double phi = 2.0 * M_PI * U01(rng);
                    bx[k] = s * sz * std::cos(phi);
                    by[k] = s * sz * std::sin(phi);
                    bz[k] = s * cz;
                    br[k] = rb;

                    // Quick AABB cull against [-R_box, R_box]^3
                    if (bx[k] - rb > R_box || bx[k] + rb < -R_box ||
                        by[k] - rb > R_box || by[k] + rb < -R_box ||
                        bz[k] - rb > R_box || bz[k] + rb < -R_box) continue;

                    int ic0 = M_loc / 2;
                    int ix0 = std::max(0, (int)std::floor((bx[k] - rb) / dx + ic0));
                    int ix1 = std::min(M_loc - 1, (int)std::ceil((bx[k] + rb) / dx + ic0));
                    int iy0 = std::max(0, (int)std::floor((by[k] - rb) / dx + ic0));
                    int iy1 = std::min(M_loc - 1, (int)std::ceil((by[k] + rb) / dx + ic0));
                    int iz0 = std::max(0, (int)std::floor((bz[k] - rb) / dx + ic0));
                    int iz1 = std::min(M_loc - 1, (int)std::ceil((bz[k] + rb) / dx + ic0));
                    double rb2 = rb * rb;
                    for (int ix = ix0; ix <= ix1; ++ix) {
                        double x = (ix - ic0) * dx;
                        double ddx = x - bx[k];
                        double dx2 = ddx * ddx;
                        if (dx2 > rb2) continue;
                        for (int iy = iy0; iy <= iy1; ++iy) {
                            double y = (iy - ic0) * dx;
                            double ddy = y - by[k];
                            double xy2 = dx2 + ddy * ddy;
                            if (xy2 > rb2) continue;
                            for (int iz = iz0; iz <= iz1; ++iz) {
                                double z = (iz - ic0) * dx;
                                double ddz = z - bz[k];
                                if (xy2 + ddz * ddz <= rb2) owner[((size_t)ix * M_loc + iy) * M_loc + iz] = k;
                            }
                        }
                    }
                }

                // Flood fill from voxel centered at origin (odd M_loc puts (0,0,0) at exact voxel center)
                int ic0 = M_loc / 2;
                int sidx = (ic0 * M_loc + ic0) * M_loc + ic0;
                if (owner[sidx] >= 0) { cnt_oob++; continue; }

                q.clear(); pts.clear();
                std::vector<int> nbrs;
                q.push_back(sidx);
                vis[sidx] = 1;
                size_t head = 0;
                bool touched_bdry = false;
                const int dxs[6] = {1,-1,0,0,0,0}, dys[6] = {0,0,1,-1,0,0}, dzs[6] = {0,0,0,0,1,-1};
                double sx = 0, sy = 0, sz = 0;
                double minx=0, maxx=0, miny=0, maxy=0, minz=0, maxz=0;
                while (head < q.size()) {
                    int cur = q[head++];
                    int ix = cur / (M_loc * M_loc);
                    int iy = (cur / M_loc) % M_loc;
                    int iz = cur % M_loc;
                    if (ix == 0 || ix == M_loc - 1 || iy == 0 || iy == M_loc - 1 || iz == 0 || iz == M_loc - 1) {
                        touched_bdry = true;
                        break;
                    }
                    double x = (ix - ic0) * dx;
                    double y = (iy - ic0) * dx;
                    double z = (iz - ic0) * dx;
                    pts.push_back({x, y, z});
                    sx += x; sy += y; sz += z;
                    if (x < minx) minx = x; if (x > maxx) maxx = x;
                    if (y < miny) miny = y; if (y > maxy) maxy = y;
                    if (z < minz) minz = z; if (z > maxz) maxz = z;
                    for (int d = 0; d < 6; ++d) {
                        int nidx = ((ix + dxs[d]) * M_loc + (iy + dys[d])) * M_loc + (iz + dzs[d]);
                        if (owner[nidx] >= 0) nbrs.push_back(owner[nidx]);
                        else if (!vis[nidx]) { vis[nidx] = 1; q.push_back(nidx); }
                    }
                }
                if (touched_bdry) { cnt_perc++; continue; }
                cnt_isol++;

                std::sort(nbrs.begin(), nbrs.end());
                nbrs.erase(std::unique(nbrs.begin(), nbrs.end()), nbrs.end());
                int N_nbr = (int)nbrs.size();

                // Include any bubble that intersects the island's AABB (fixes diagonal-grazing misses)
                std::vector<int> near_b = nbrs;
                for (int k = 0; k < Nb; ++k) {
                    if (bx[k] + br[k] >= minx - dx && bx[k] - br[k] <= maxx + dx &&
                        by[k] + br[k] >= miny - dx && by[k] - br[k] <= maxy + dx &&
                        bz[k] + br[k] >= minz - dx && bz[k] - br[k] <= maxz + dx)
                        near_b.push_back(k);
                }
                std::sort(near_b.begin(), near_b.end());
                near_b.erase(std::unique(near_b.begin(), near_b.end()), near_b.end());

                dists.clear();
                dists.reserve(pts.size());
                double R_in = 0.0;
                int n_core = 0;
                for (auto& pt : pts) {
                    double md = 1e9;
                    for (int bk : near_b) {
                        double ddx = pt[0] - bx[bk], ddy = pt[1] - by[bk], ddz = pt[2] - bz[bk];
                        double dd = std::sqrt(ddx*ddx + ddy*ddy + ddz*ddz) - br[bk];
                        if (dd < md) md = dd;
                    }
                    if (md < 0.0) md = 0.0;
                    dists.push_back(md);
                    if (md > R_in) R_in = md;
                    if (md >= R_min) n_core++;
                }
                // Exact continuous non-convex V_core(C, R_0) = vol({x in C : d(x) >= R_0})
                // and exact R_in = max_{x in C} d(x) via 1-Lipschitz adaptive octree branch-and-bound.
                // Since d(x) = min_k(|x - b_k| - r_k) satisfies |d(x)-d(y)| <= |x-y|,
                // a cube of center c and side h (half-diag hd = sqrt(3)/2 * h) is:
                //   - completely inside core if d(c) - hd >= R_0 (add h^3, prune)
                //   - completely outside core if d(c) + hd < R_0 (prune)
                //   - straddling otherwise (subdivide down to h_min <= (R_min - R_0)/4, up to dx/256).
                // Handles arbitrary non-convex cavities AND arbitrarily small dR = R_min - R_0
                // with zero single-voxel quantization floor!
                auto eval_d_list = [&](const std::vector<int>& blist, double px, double py, double pz, double early_stop) -> double {
                    double md = 1e9;
                    for (int bk : blist) {
                        double ddx = px - bx[bk], ddy = py - by[bk], ddz = pz - bz[bk];
                        double dd = std::sqrt(ddx*ddx + ddy*ddy + ddz*ddz) - br[bk];
                        if (dd < md) md = dd;
                        if (md < early_stop) return md;
                    }
                    return md;
                };
                // Exact triangle-inequality shortlist of bubbles that can be nearest anywhere in voxel (cx,cy,cz,dx).
                // For any x in the voxel, |x - c| <= hd0 = sqrt(3)/2 * dx, so min_d(x) <= d_c + hd0,
                // and d_bk(x) >= d_bk(c) - hd0. Thus bk cannot be nearest if d_bk(c) > d_c + 2*hd0.
                const double sqrt3_2 = 0.8660254037844387;
                const double hd0 = sqrt3_2 * dx;
                std::vector<int> vox_b;
                vox_b.reserve(16);
                auto build_vox_b = [&](double cx, double cy, double cz, double d_c) {
                    vox_b.clear();
                    double lim = d_c + 2.0 * hd0 + 1e-12;
                    for (int bk : near_b) {
                        double ddx = cx - bx[bk], ddy = cy - by[bk], ddz = cz - bz[bk];
                        double dd = std::sqrt(ddx*ddx + ddy*ddy + ddz*ddz) - br[bk];
                        if (dd <= lim) vox_b.push_back(bk);
                    }
                };
                // First check exact origin distance (conditioning requires d(0) >= R_0)
                double d_orig = eval_d_list(near_b, 0.0, 0.0, 0.0, R_0 - 1e-15);
                if (d_orig < R_0) { cnt_oob++; continue; }

                const double dR_band = std::max(1e-6, R_min - R_0);
                // Adaptive fine target resolves a ball of radius dR_band with >= ~180 cubes
                const double h_min_fine = std::max(dx / 256.0, std::min(dx / 4.0, dR_band / 3.5));
                const double h_min_coarse = dx / 4.0;
                const double h_min_rin = std::max(dx / 256.0, std::min(dx / 4.0, dR_band / 3.5));

                // 1. Exact branch-and-bound max distance R_in_cont over candidate voxels
                double R_in_cont = std::max(R_in, d_orig);
                struct OctNode { double x, y, z, h, d; };
                std::vector<OctNode> stk;
                stk.reserve(2048);
                std::vector<size_t> rin_idx;
                for (size_t ip = 0; ip < pts.size(); ++ip) {
                    if (dists[ip] + hd0 > R_in_cont) rin_idx.push_back(ip);
                }
                std::sort(rin_idx.begin(), rin_idx.end(), [&](size_t a, size_t b){ return dists[a] > dists[b]; });
                int rin_evals = 0;
                for (size_t ip : rin_idx) {
                    if (dists[ip] + hd0 <= R_in_cont) break;
                    build_vox_b(pts[ip][0], pts[ip][1], pts[ip][2], dists[ip]);
                    stk.clear();
                    stk.push_back({pts[ip][0], pts[ip][1], pts[ip][2], dx, dists[ip]});
                    while (!stk.empty() && rin_evals < 15000) {
                        OctNode nd = stk.back(); stk.pop_back();
                        if (nd.d + sqrt3_2 * nd.h <= R_in_cont) continue;
                        if (nd.h <= h_min_rin) continue;
                        double hh = 0.5 * nd.h, qh = 0.25 * nd.h;
                        double hd_c = sqrt3_2 * hh;
                        double es = R_in_cont - hd_c;
                        for (int ox = -1; ox <= 1; ox += 2) {
                            double nx = nd.x + ox * qh;
                            for (int oy = -1; oy <= 1; oy += 2) {
                                double ny = nd.y + oy * qh;
                                for (int oz = -1; oz <= 1; oz += 2) {
                                    double nz = nd.z + oz * qh;
                                    double dc = eval_d_list(vox_b, nx, ny, nz, es);
                                    rin_evals++;
                                    if (dc > R_in_cont) { R_in_cont = dc; es = R_in_cont - hd_c; }
                                    if (dc + hd_c > R_in_cont && hh > h_min_rin) {
                                        stk.push_back({nx, ny, nz, hh, dc});
                                    }
                                }
                            }
                        }
                    }
                }
                R_in = R_in_cont;
                // Stratum filter: assign exclusively to [R_min, R_max) BEFORE spending time on V_core!
                if (R_in < R_min || R_in >= R_max) { cnt_oob++; continue; }
                cnt_in_strat++;

                // 2. Exact adaptive octree volume V_core(C, R_0)
                // First integrate at h_min_coarse; if core is small relative to coarse cubes,
                // re-integrate straddling cubes down to h_min_fine (zero quantization floor!).
                auto integrate_core = [&](double h_target, int max_evals, double& v_out) -> bool {
                    double v_acc = 0.0;
                    int evals = 0;
                    for (size_t ip = 0; ip < pts.size(); ++ip) {
                        if (dists[ip] + hd0 < R_0) continue;
                        if (dists[ip] - hd0 >= R_0) { v_acc += dx3; continue; }
                        build_vox_b(pts[ip][0], pts[ip][1], pts[ip][2], dists[ip]);
                        stk.clear();
                        stk.push_back({pts[ip][0], pts[ip][1], pts[ip][2], dx, dists[ip]});
                        while (!stk.empty()) {
                            OctNode nd = stk.back(); stk.pop_back();
                            double hd = sqrt3_2 * nd.h;
                            if (nd.d + hd < R_0) continue;
                            if (nd.d - hd >= R_0) { v_acc += nd.h * nd.h * nd.h; continue; }
                            if (nd.h <= h_target || evals >= max_evals) {
                                if (nd.d >= R_0) v_acc += nd.h * nd.h * nd.h;
                                continue;
                            }
                            double hh = 0.5 * nd.h, qh = 0.25 * nd.h;
                            double hd_c = sqrt3_2 * hh;
                            double cvol = hh * hh * hh;
                            double es = R_0 - hd_c;
                            for (int ox = -1; ox <= 1; ox += 2) {
                                double nx = nd.x + ox * qh;
                                for (int oy = -1; oy <= 1; oy += 2) {
                                    double ny = nd.y + oy * qh;
                                    for (int oz = -1; oz <= 1; oz += 2) {
                                        double nz = nd.z + oz * qh;
                                        double dc = eval_d_list(vox_b, nx, ny, nz, es);
                                        evals++;
                                        if (dc + hd_c < R_0) continue;
                                        if (dc - hd_c >= R_0) { v_acc += cvol; continue; }
                                        if (hh <= h_target || evals >= max_evals) {
                                            if (dc >= R_0) v_acc += cvol;
                                        } else {
                                            stk.push_back({nx, ny, nz, hh, dc});
                                        }
                                    }
                                }
                            }
                        }
                    }
                    v_out = v_acc;
                    return (evals < max_evals);
                };

                double V_core_sub = 0.0;
                double V_min_bound = (R_min > R_0) ? (4.0 * M_PI / 3.0) * std::pow(R_min - R_0, 3) : 1e-18;
                integrate_core(h_min_coarse, 50000, V_core_sub);
                // Refine further whenever coarse leaves are comparable to the core volume
                if (V_core_sub < 50.0 * (h_min_coarse * h_min_coarse * h_min_coarse) || V_core_sub < 4.0 * V_min_bound) {
                    double v_fine = 0.0;
                    integrate_core(h_min_fine, 200000, v_fine);
                    V_core_sub = v_fine;
                }
                double V_core = std::max(V_core_sub, std::min(V_min_bound, std::pow(h_min_fine, 3)));
                (void)n_core;
                double w_rel = 1.0 / (V_core * n_samp); // multiply by exp(-I_ex) after!
                double nv = (double)pts.size();
                double V = nv * dx3;
                double R_eq = std::cbrt(3.0 * V / (4.0 * M_PI));
                double R_eq_pH = c.physical_H_R(R_eq);
                double R_in_pH = c.physical_H_R(R_in);

                double mx = sx / nv, my = sy / nv, mz = sz / nv;
                double G[3][3] = {};
                for (auto& pt : pts) {
                    double px = pt[0]-mx, py = pt[1]-my, pz = pt[2]-mz;
                    G[0][0]+=px*px; G[0][1]+=px*py; G[0][2]+=px*pz;
                    G[1][1]+=py*py; G[1][2]+=py*pz; G[2][2]+=pz*pz;
                }
                G[1][0]=G[0][1]; G[2][0]=G[0][2]; G[2][1]=G[1][2];
                for (int i=0;i<3;++i) for (int j=0;j<3;++j) G[i][j] /= nv;
                auto ev = sym_eigs_desc(G);
                double a_ax = std::sqrt(std::max(1e-18, 5.0*ev[0]));
                double b_ax = std::sqrt(std::max(1e-18, 5.0*ev[1]));
                double c_ax = std::sqrt(std::max(1e-18, 5.0*ev[2]));
                double ba = b_ax / a_ax, ca = c_ax / a_ax;

                // Internal bubble-nucleation survival up to t_H = t_s + max(0, (R_eq_pH^2 - 1)/(2*H_s))
                double dt_H = std::max(0.0, 0.5 * (R_eq_pH * R_eq_pH - 1.0) / c.H_s);
                double dt_2H = std::max(0.1, 0.5 * (R_eq_pH * R_eq_pH) / c.H_s);
                double I_int_tH = compute_internal_I(dists, dx3, c, t_s, t_s + dt_H);
                double I_int_2tH = compute_internal_I(dists, dx3, c, t_s, t_s + dt_2H);
                double Ps1 = std::exp(-I_int_tH);
                double Ps2 = std::exp(-I_int_2tH);

                sum_w += w_rel;
                sum_w2 += w_rel * w_rel;
                sum_w_surv += w_rel * Ps1;
                if (ca >= 0.5) sum_w_ca05 += w_rel * Ps1;
                if (ca >= 0.7) sum_w_ca07 += w_rel * Ps1;
                sum_req += w_rel * R_eq_pH;
                sum_ba += w_rel * ba;
                sum_ca += w_rel * ca;
                sum_nbr += w_rel * N_nbr;
                sum_ps1 += w_rel * Ps1;
                sum_ps2 += w_rel * Ps2;

                if (do_dump && is < max_dump) { // compact sample dump with exact logarithmic survival exponents I_int (no underflow!)
                    double I_02 = compute_internal_I(dists, dx3, c, t_s, t_s + 0.2);
                    double I_05 = compute_internal_I(dists, dx3, c, t_s, t_s + 0.5);
                    double I_10 = compute_internal_I(dists, dx3, c, t_s, t_s + 1.0);
                    double I_15 = compute_internal_I(dists, dx3, c, t_s, t_s + 1.5);
                    double I_25 = compute_internal_I(dists, dx3, c, t_s, t_s + 2.5);
                    double I_40 = compute_internal_I(dists, dx3, c, t_s, t_s + 4.0);
                    double I_60 = compute_internal_I(dists, dx3, c, t_s, t_s + 6.0);
                    double I_inf = compute_internal_I(dists, dx3, c, t_s, c.t_max);
                    std::ostringstream oss;
                    oss << std::setprecision(7) << c.beta_H << "," << c.alpha_p << "," << c.I_s << "," << st << ","
                        << R_min << "," << R_max << "," << log10_w << "," << w_rel << ","
                        << R_in << "," << R_eq << "," << R_in_pH << "," << R_eq_pH << ","
                        << ba << "," << ca << "," << N_nbr << "," << V_core << ","
                        << I_int_tH << "," << I_int_2tH << "," << Ps1 << "," << Ps2 << ","
                        << I_02 << "," << I_05 << "," << I_10 << "," << I_15 << ","
                        << I_25 << "," << I_40 << "," << I_60 << "," << I_inf << ",0\n";
                    local_dump += oss.str();
                }
            }
            if (do_dump && !local_dump.empty()) {
#pragma omp critical
                dump << local_dump;
            }
        }
        double ess = (sum_w2 > 0.0) ? (sum_w * sum_w / sum_w2) : 0.0;
        double log10_n = (sum_w > 0.0) ? (log10_w + std::log10(sum_w)) : -9999.0;
        double n_d = sum_w * w_scale;
        double n_se = std::sqrt(sum_w2) * w_scale;
        double inv_w = (sum_w > 0.0) ? (1.0 / sum_w) : 0.0;
        std::cout << std::setprecision(8)
                  << c.beta_H << "," << c.alpha_p << "," << c.I_s << "," << t_s << "," << c.a_s << "," << c.H_s << ","
                  << st << "," << R_min << "," << R_max << "," << log10_w << "," << log10_n << ","
                  << n_d << "," << n_se << "," << ess << ","
                  << ((double)cnt_isol / n_samp) << "," << ((double)cnt_perc / n_samp) << "," << ((double)cnt_oob / n_samp) << ","
                  << (sum_req * inv_w) << "," << (sum_ba * inv_w) << "," << (sum_ca * inv_w) << ","
                  << (sum_nbr * inv_w) << "," << (sum_ps1 * inv_w) << "," << (sum_ps2 * inv_w) << ","
                  << (sum_w_surv * w_scale) << "," << (sum_w_ca05 * w_scale) << "," << (sum_w_ca07 * w_scale) << "\n";
    }
    if (do_dump) dump.close();
}

int main(int argc, char** argv) {
    Cosmo c;
    std::string mode = "is";
    double L = 10.0;
    int M = 100;
    int n_real = 40;
    int n_samp = 2000;
    int max_dump = 500;
    int M_loc = 48;
    double R_pad_fac = 5.0;
    uint64_t seed = 42;
    std::string dump_path = "";
    std::string edges_str = "0.05,0.15,0.25,0.35,0.45,0.55,0.65,0.75,0.85,0.95,1.05,1.15,1.25,1.35,1.50,1.70,2.00";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto eq = a.find('=');
        if (eq == std::string::npos) continue;
        std::string k = a.substr(0, eq), v = a.substr(eq + 1);
        if (k == "mode") mode = v;
        else if (k == "beta_H") c.beta_H = std::stod(v);
        else if (k == "alpha_p") c.alpha_p = std::stod(v);
        else if (k == "v_w") c.v_w = std::stod(v);
        else if (k == "I_p") c.I_p = std::stod(v);
        else if (k == "I_s") c.I_s = std::stod(v);
        else if (k == "vac_conv") c.vac_conv = std::stoi(v);
        else if (k == "a0") c.a0 = std::stod(v);
        else if (k == "n_pre") c.n_pre = std::stoi(v);
        else if (k == "t_post_pad") c.t_post_pad = std::stod(v);
        else if (k == "L") L = std::stod(v);
        else if (k == "M") M = std::stoi(v);
        else if (k == "n_real") n_real = std::stoi(v);
        else if (k == "n_samp") n_samp = std::stoi(v);
        else if (k == "max_dump") max_dump = std::stoi(v);
        else if (k == "M_loc") M_loc = std::stoi(v);
        else if (k == "R_pad_fac") R_pad_fac = std::stod(v);
        else if (k == "seed") seed = std::stoull(v);
        else if (k == "edges") edges_str = v;
        else if (k == "dump") dump_path = v;
    }
    c.init();
    if (mode == "box") {
        run_box_mode(c, L, M, n_real, seed);
    } else {
        std::vector<double> edges;
        std::istringstream ss(edges_str);
        std::string tok;
        while (std::getline(ss, tok, ',')) if (!tok.empty()) edges.push_back(std::stod(tok));
        run_is_mode(c, edges, n_samp, M_loc, R_pad_fac, seed, dump_path, max_dump);
    }
    return 0;
}
