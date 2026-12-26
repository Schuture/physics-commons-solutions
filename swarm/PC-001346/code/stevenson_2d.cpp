// Blazing-fast C++17 2D Stevenson-Walczak-Hall-Wolynes (2008) Replica-DFT Mapper
// + Exact Sub-Box Coarse-Grained Random-Field Variance Delta_h(ell, T) & Structure Factor S_hh(k)
// Uses 32-point Gauss-Legendre quadrature + asymptotic/exact exponentially-scaled I0e(z)
// Zero overflow down to T = 1e-4 (alpha = 1e7).

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

static constexpr double C0 = 0.04049023795;
static constexpr double C2 = -0.00970155098;
static constexpr double C4 = 0.00062012616;
static constexpr double EPS_MAT[3][3] = {
    {1.00, 1.50, 0.75},
    {1.50, 0.50, 1.50},
    {0.75, 1.50, 0.75}
};
static constexpr double SIG_MAT[3][3] = {
    {1.00, 0.80, 0.90},
    {0.80, 0.88, 0.80},
    {0.90, 0.80, 0.94}
};

// Abramowitz & Stegun / Cephes exact polynomial approximation for i0e(x) = exp(-x) * I0(x), x >= 0
static inline double bessel_i0e(double x) {
    double ax = std::fabs(x);
    if (ax < 3.75) {
        double y = (ax / 3.75);
        y *= y;
        double i0 = 1.0 + y * (3.5156229 + y * (3.0899424 + y * (1.2067492
                    + y * (0.2659732 + y * (0.0360768 + y * 0.0045813)))));
        return i0 * std::exp(-ax);
    } else {
        double y = 3.75 / ax;
        double ans = 0.39894228 + y * (0.01328592 + y * (0.00225319 + y * (-0.00157565
                     + y * (0.00916281 + y * (-0.02057706 + y * (0.02635537
                     + y * (-0.01647633 + y * 0.00392377)))))));
        return ans / std::sqrt(ax);
    }
}

// 32-point Gauss-Legendre nodes & weights on [-1, 1]
static void build_gl(int n, std::vector<double> &x, std::vector<double> &w) {
    x.resize(n); w.resize(n);
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(M_PI * (i + 0.75) / (n + 0.5));
        double pp;
        for (int it = 0; it < 30; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 0; j < n; ++j) {
                double p3 = p2; p2 = p1;
                p1 = ((2.0 * j + 1.0) * z * p2 - j * p3) / (j + 1.0);
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z;
            z = z1 - p1 / pp;
            if (std::fabs(z - z1) < 1e-14) break;
        }
        x[i] = -z; x[n - 1 - i] = z;
        w[i] = w[n - 1 - i] = 2.0 / ((1.0 - z * z) * pp * pp);
    }
}

static inline double u_pot(double s, double eps, double sig, bool wca) {
    double u = s / sig;
    if (wca) {
        if (u >= 1.122462048309373) return 0.0;
        double iu2 = 1.0 / (u * u);
        double iu6 = iu2 * iu2 * iu2;
        return 4.0 * eps * (iu6 * iu6 - iu6 + 0.25);
    } else {
        if (u >= 2.5) return 0.0;
        double u2 = u * u;
        double iu2 = 1.0 / u2;
        double iu6 = iu2 * iu2 * iu2;
        return 4.0 * eps * (iu6 * iu6 - iu6 + C0 + u2 * (C2 + C4 * u2));
    }
}

static double eval_veff_2d(double r, double alpha, double beta, double eps, double sig, bool wca,
                           const std::vector<double> &glx, const std::vector<double> &glw) {
    double span = 7.0 / std::sqrt(alpha);
    double smin = std::max(1e-3, r - span);
    double smax = r + span;
    double half = 0.5 * (smax - smin), mid = 0.5 * (smax + smin);
    int n = static_cast<int>(glx.size());
    std::vector<double> li(n);
    double max_li = -1e300;
    for (int k = 0; k < n; ++k) {
        double s = mid + half * glx[k];
        double u = u_pot(s, eps, sig, wca);
        double z = 2.0 * alpha * r * s;
        double i0 = std::max(1e-300, bessel_i0e(z));
        double val = std::log(2.0 * alpha * s) - alpha * (s - r) * (s - r) + std::log(i0) - 0.5 * beta * u;
        li[k] = val;
        if (val > max_li) max_li = val;
    }
    double sum = 0.0;
    for (int k = 0; k < n; ++k) sum += half * glw[k] * std::exp(li[k] - max_li);
    return -(max_li + std::log(std::max(1e-300, sum)));
}

static void eval_veff_and_lap_2d(double r, double alpha, double beta, double eps, double sig, bool wca,
                                 const std::vector<double> &glx, const std::vector<double> &glw,
                                 double &v0, double &lap) {
    v0 = eval_veff_2d(r, alpha, beta, eps, sig, wca, glx, glw);
    double dr = std::min(1e-3, 0.04 / std::sqrt(alpha));
    double vp = eval_veff_2d(r + dr, alpha, beta, eps, sig, wca, glx, glw);
    double vm = eval_veff_2d(std::max(1e-3, r - dr), alpha, beta, eps, sig, wca, glx, glw);
    double d1 = (vp - vm) / (2.0 * dr);
    double d2 = (vp - 2.0 * v0 + vm) / (dr * dr);
    lap = d2 + d1 / r;
}

struct Config {
    int N;
    double L, E_pot, E_inh, slw;
    std::vector<double> x, y;
    std::vector<int> tp;
};

static bool load_cfg(std::ifstream &in, int N, double rho, Config &c) {
    c.N = N; c.L = std::sqrt(static_cast<double>(N) / rho);
    c.x.resize(N); c.y.resize(N); c.tp.resize(N);
    if (!in.read(reinterpret_cast<char*>(&c.E_pot), sizeof(double))) return false;
    in.read(reinterpret_cast<char*>(&c.E_inh), sizeof(double));
    in.read(reinterpret_cast<char*>(&c.slw), sizeof(double));
    in.read(reinterpret_cast<char*>(c.x.data()), N * sizeof(double));
    in.read(reinterpret_cast<char*>(c.y.data()), N * sizeof(double));
    in.read(reinterpret_cast<char*>(c.tp.data()), N * sizeof(int));
    return static_cast<bool>(in);
}

int main(int argc, char **argv) {
    if (argc < 7) {
        std::cerr << "Usage: stevenson_2d N T bin_file beta_f_int_per_N n_cfg mode(stev|subbox)\n";
        return 1;
    }
    int N = std::atoi(argv[1]);
    double T = std::atof(argv[2]);
    std::string bin_f = argv[3];
    double bf_int = std::atof(argv[4]);
    int n_cfg = std::atoi(argv[5]);
    std::string mode = argv[6];
    double beta = 1.0 / T;
    double rho = 1.19;
    double alpha_dn = M_PI * M_E * rho;

    std::vector<double> glx, glw;
    build_gl(48, glx, glw);

    std::ifstream fin(bin_f, std::ios::binary);
    std::vector<Config> cfgs;
    {
        Config c;
        while (load_cfg(fin, N, rho, c)) cfgs.push_back(std::move(c));
    }
    if (cfgs.empty()) { std::cerr << "No configs!\n"; return 1; }
    int stride = std::max(1, static_cast<int>(cfgs.size()) / n_cfg);
    std::vector<Config> sel;
    for (int i = 0; i < static_cast<int>(cfgs.size()) && static_cast<int>(sel.size()) < n_cfg; i += stride)
        sel.push_back(cfgs[i]);

    if (mode == "stev") {
        double s_alpha = 0, s_dL = 0, s_z = 0, s_Jraw = 0, s_Jraw_sd = 0;
        double s_Jsub = 0, s_Jsub_sd = 0, s_Jwca = 0, s_Jwca_sd = 0, s_sigRFOT = 0;
        double s_sh_raw = 0, s_sh_sp = 0, s_sh_ent = 0, s_sh_int = 0;
        double s_sh_cg = 0; // coarse-grained over box (k->0 check via half-box variance)
        double s_cov_hJ = 0;

        for (const auto &c : sel) {
            double L = c.L, halfL = 0.5 * L;
            struct Pair { int i, j; double r, eps, sig; bool nn; };
            std::vector<Pair> pairs;
            std::vector<int> deg(N, 0);
            for (int i = 0; i < N - 1; ++i) {
                for (int j = i + 1; j < N; ++j) {
                    double dx = c.x[i] - c.x[j];
                    double dy = c.y[i] - c.y[j];
                    if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
                    if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
                    double r = std::hypot(dx, dy);
                    double sig = SIG_MAT[c.tp[i]][c.tp[j]];
                    if (r < 2.5 * sig) {
                        bool nn = (r < 1.45 * sig);
                        pairs.push_back({i, j, r, EPS_MAT[c.tp[i]][c.tp[j]], sig, nn});
                        if (nn) { deg[i]++; deg[j]++; }
                    }
                }
            }
            double mean_z = std::accumulate(deg.begin(), deg.end(), 0.0) / N;
            std::vector<double> alpha(N, std::max(20.0, 50.0 / T));
            for (int it = 0; it < 15; ++it) {
                std::vector<double> na(N, 0.0);
                for (const auto &pr : pairs) {
                    double v, lap;
                    eval_veff_and_lap_2d(pr.r, alpha[pr.j], beta, pr.eps, pr.sig, false, glx, glw, v, lap);
                    na[pr.i] += 0.25 * lap;
                    eval_veff_and_lap_2d(pr.r, alpha[pr.i], beta, pr.eps, pr.sig, false, glx, glw, v, lap);
                    na[pr.j] += 0.25 * lap;
                }
                double max_rel = 0.0;
                for (int i = 0; i < N; ++i) {
                    double v = std::max(5.0, std::min(1e7, na[i]));
                    max_rel = std::max(max_rel, std::fabs(v - alpha[i]) / std::max(alpha[i], 1.0));
                    alpha[i] = 0.5 * alpha[i] + 0.5 * v;
                }
                if (max_rel < 1e-3) break;
            }
            std::vector<double> vsum(N, 0.0);
            std::vector<double> Jraw, Jsub, Jwca;
            std::vector<double> Jsite(N, 0.0);
            double e00_bond = 2.0 * bf_int / std::max(mean_z, 1.0);
            for (const auto &pr : pairs) {
                double v11_ij = eval_veff_2d(pr.r, alpha[pr.j], beta, pr.eps, pr.sig, false, glx, glw);
                double v11_ji = eval_veff_2d(pr.r, alpha[pr.i], beta, pr.eps, pr.sig, false, glx, glw);
                vsum[pr.i] += v11_ij;
                vsum[pr.j] += v11_ji;
                if (pr.nn) {
                    double ar_i = alpha[pr.i] * alpha_dn / (alpha[pr.i] + alpha_dn);
                    double ar_j = alpha[pr.j] * alpha_dn / (alpha[pr.j] + alpha_dn);
                    double v10_ij = eval_veff_2d(pr.r, ar_i, beta, pr.eps, pr.sig, false, glx, glw);
                    double v10_ji = eval_veff_2d(pr.r, ar_j, beta, pr.eps, pr.sig, false, glx, glw);
                    double jr = 0.5 * (v10_ij + v10_ji); // Ising convention: J_Ising = 0.5 * J_bin
                    double js = 0.5 * ((v10_ij + v10_ji) - 0.5 * ((v11_ij + v11_ji) + e00_bond));
                    double w11_ij = eval_veff_2d(pr.r, alpha[pr.j], beta, pr.eps, pr.sig, true, glx, glw);
                    double w11_ji = eval_veff_2d(pr.r, alpha[pr.i], beta, pr.eps, pr.sig, true, glx, glw);
                    double w10_ij = eval_veff_2d(pr.r, ar_i, beta, pr.eps, pr.sig, true, glx, glw);
                    double w10_ji = eval_veff_2d(pr.r, ar_j, beta, pr.eps, pr.sig, true, glx, glw);
                    double jw = 0.5 * ((w10_ij + w10_ji) - 0.5 * (w11_ij + w11_ji));
                    Jraw.push_back(jr); Jsub.push_back(js); Jwca.push_back(jw);
                    Jsite[pr.i] += js; Jsite[pr.j] += js;
                }
            }
            auto mean_std = [](const std::vector<double> &v) -> std::pair<double, double> {
                double m = std::accumulate(v.begin(), v.end(), 0.0) / v.size();
                double s2 = 0.0;
                for (double x : v) s2 += (x - m) * (x - m);
                return {m, std::sqrt(s2 / v.size())};
            };
            // Local fields in Ising (sigma = +/-1) convention: h_i^Ising = 0.5 * h_i^bin
            std::vector<double> h_ent(N), h_raw(N), h_sp(N), h_ent_sp(N), h_int_sp(N);
            double ma = 0, mdL = 0, msig = 0;
            for (int i = 0; i < N; ++i) {
                h_ent[i] = 0.5 * std::log(alpha[i] / (M_PI * M_E));
                h_raw[i] = h_ent[i] + 0.5 * vsum[i];
                ma += alpha[i]; mdL += 1.0 / std::sqrt(alpha[i]);
                msig += 0.5 * std::log(alpha[i] / (M_PI * M_E * rho));
            }
            // Species-subtracted fields (Ising convention)
            for (int t = 0; t < 3; ++t) {
                double m_tot = 0, m_e = 0, m_i = 0; int cnt = 0;
                for (int i = 0; i < N; ++i) if (c.tp[i] == t) { m_tot += h_raw[i]; m_e += h_ent[i]; m_i += 0.5 * vsum[i]; cnt++; }
                if (cnt > 0) {
                    m_tot /= cnt; m_e /= cnt; m_i /= cnt;
                    for (int i = 0; i < N; ++i) if (c.tp[i] == t) {
                        h_sp[i] = h_raw[i] - m_tot;
                        h_ent_sp[i] = h_ent[i] - m_e;
                        h_int_sp[i] = 0.5 * vsum[i] - m_i;
                    }
                }
            }
            // Coarse-grained half-box variance: Var(sum_{x < L/2} h_sp[i]) / (N/2)
            double sum_left = 0.0; int n_left = 0;
            for (int i = 0; i < N; ++i) if (c.x[i] < halfL) { sum_left += h_sp[i]; n_left++; }
            // Normalize by 4/(N) since sum_left = -sum_right so Var(sum_left) = (N/4)*Delta_cg
            double var_cg_est = (4.0 * sum_left * sum_left) / N;

            auto [mjr, sjr] = mean_std(Jraw);
            auto [mjs, sjs] = mean_std(Jsub);
            auto [mjw, sjw] = mean_std(Jwca);
            auto [_, shr] = mean_std(h_raw);
            auto [__, shs] = mean_std(h_sp);
            auto [___, she] = mean_std(h_ent_sp);
            auto [____, shi] = mean_std(h_int_sp);
            double mJsite = std::accumulate(Jsite.begin(), Jsite.end(), 0.0) / N;
            double cov_hj = 0.0;
            for (int i = 0; i < N; ++i) cov_hj += h_sp[i] * (Jsite[i] - mJsite);
            cov_hj /= N;

            s_alpha += ma / N; s_dL += mdL / N; s_z += mean_z;
            s_Jraw += mjr; s_Jraw_sd += sjr;
            s_Jsub += mjs; s_Jsub_sd += sjs;
            s_Jwca += mjw; s_Jwca_sd += sjw;
            s_sigRFOT += msig / N;
            s_sh_raw += shr; s_sh_sp += shs; s_sh_ent += she; s_sh_int += shi;
            s_sh_cg += var_cg_est;
            s_cov_hJ += cov_hj;
        }
        int M = static_cast<int>(sel.size());
        std::cout << std::setprecision(6)
                  << "STEV2D N=" << N << " T=" << T << " M=" << M
                  << " alpha=" << s_alpha / M << " d_L=" << s_dL / M << " z=" << s_z / M
                  << " J_raw=" << s_Jraw / M << " dJ_raw=" << s_Jraw_sd / M
                  << " J_sub=" << s_Jsub / M << " dJ_sub=" << s_Jsub_sd / M
                  << " J_wca=" << s_Jwca / M << " dJ_wca=" << s_Jwca_sd / M
                  << " sig_RFOT=" << s_sigRFOT / M
                  << " sig_h_raw=" << s_sh_raw / M << " sig_h_sp=" << s_sh_sp / M
                  << " sig_h_ent=" << s_sh_ent / M << " sig_h_int=" << s_sh_int / M
                  << " Delta_h_cg=" << s_sh_cg / M << " cov_hJ=" << s_cov_hJ / M << "\n";
        return 0;
    }

    if (mode == "subbox") {
        // Compute exact coarse-grained sub-box energy variance Var(E_loc(ell) - sum mu_a N_a(ell)) / n_box
        // as a function of sub-box size ell/L = 1/4, 1/3, 1/2 across equilibrium configs!
        double mu[3] = {0, 0, 0};
        int tot_c[3] = {0, 0, 0};
        std::vector<std::vector<double>> eloc_all(sel.size(), std::vector<double>(N, 0.0));
        for (size_t ic = 0; ic < sel.size(); ++ic) {
            const auto &c = sel[ic];
            double L = c.L, halfL = 0.5 * L;
            for (int i = 0; i < N - 1; ++i) {
                for (int j = i + 1; j < N; ++j) {
                    double dx = c.x[i] - c.x[j];
                    double dy = c.y[i] - c.y[j];
                    if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
                    if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
                    double r = std::hypot(dx, dy);
                    double eij = u_pot(r, EPS_MAT[c.tp[i]][c.tp[j]], SIG_MAT[c.tp[i]][c.tp[j]], false);
                    eloc_all[ic][i] += 0.5 * eij;
                    eloc_all[ic][j] += 0.5 * eij;
                }
            }
            for (int i = 0; i < N; ++i) { mu[c.tp[i]] += eloc_all[ic][i]; tot_c[c.tp[i]]++; }
        }
        for (int t = 0; t < 3; ++t) if (tot_c[t]) mu[t] /= tot_c[t];
        // Measure single-site variance (species-subtracted) and sub-box variance for grid K=4,3,2
        double var1 = 0.0; int n1 = 0;
        for (size_t ic = 0; ic < sel.size(); ++ic)
            for (int i = 0; i < N; ++i) {
                double de = eloc_all[ic][i] - mu[sel[ic].tp[i]];
                var1 += de * de; n1++;
            }
        var1 /= n1;
        std::cout << std::setprecision(6) << "SUBBOX N=" << N << " T=" << T
                  << " beta2_var_site=" << beta * beta * var1;
        for (int K : {4, 3, 2}) {
            double sum_sq = 0.0, sum_n = 0.0;
            int nb = 0;
            double L = sel[0].L;
            double cell = L / K;
            for (size_t ic = 0; ic < sel.size(); ++ic) {
                const auto &c = sel[ic];
                std::vector<double> csum(K * K, 0.0);
                std::vector<int> ccnt(K * K, 0);
                for (int i = 0; i < N; ++i) {
                    int ix = std::min(K - 1, std::max(0, static_cast<int>(c.x[i] / cell)));
                    int iy = std::min(K - 1, std::max(0, static_cast<int>(c.y[i] / cell)));
                    csum[iy * K + ix] += (eloc_all[ic][i] - mu[c.tp[i]]);
                    ccnt[iy * K + ix]++;
                }
                // Note: sum over all K^2 cells = E_tot - <E_tot>, so Var(cell) = (1 - 1/K^2) * n_cell * var_inf + (1/K^4)*Var(E_tot)
                // Report raw Var(cell)/<n_cell> directly!
                for (int b = 0; b < K * K; ++b) {
                    sum_sq += csum[b] * csum[b];
                    sum_n += ccnt[b];
                    nb++;
                }
            }
            double mean_n = sum_n / nb;
            double var_cell = (sum_sq / nb) / mean_n;
            std::cout << " ell=" << cell << ":b2var=" << beta * beta * var_cell;
        }
        std::cout << "\n";
        return 0;
    }
    return 0;
}
