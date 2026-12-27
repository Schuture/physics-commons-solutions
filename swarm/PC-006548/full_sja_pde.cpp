// full_sja_pde.cpp
// Deterministic log-grid master-equation solver for the FULL nonlinear statistical
// Jacobi approximation (SJA) flow equation, Eq. (eqn:FullFlow) of arXiv:2605.05445v2:
//
//   p'(h) = p(h) + (1/M)[delta(h) - delta(h - w_n)]
//                + [2(N-1)/(N(N+1))] * E_eta[ (p_c * p_s + p_c * p_{-s})(h) - 2 p(h) ]
//
// where M = N(N+1)/2, p(h) = rho_H(h)/N (normalized to 1), and p is assumed even p(-h)=p(h).
// Keeps the full nonlinear convolution (no O(1/N) truncation), exact finite-N normalization
// int rho_H = N, exact upper-quantile decimation (allowing w_n increases), and exact mass &
// Frobenius-norm conservation (via variance-conserving two-bin deposition).
//
// Supports:
//   mode=lrp     : initial P(h) = (mu/(2*h^{1+mu})) on [h_min, w0] with h_min = w0 * N^{-1/mu}
//                  (mu = 1 - theta0), normalized so int_0^{w0} P(x) dx = 1 (no delta(0) mass).
//   mode=sparse  : initial P(h) = (1 - m0/N) delta(0) + (c/N) h^{-2+theta0} on [h_min, w0]
//                  with optional fixed h_min or self-consistent m0.
//   mode=rrg     : initial P(h) = (1 - 3/N) delta(0) + (3/N) delta(h - 1), W disorder.
//   mode=lrp_unbounded: true LRP Eq. (eq:distr_Levy) with gamma=1, no upper cutoff w0.
//
// Also supports stationary triangular p_omega(omega) = (1/W)(1 - |omega|/W) or evolving p_E(E).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

struct Config {
    std::string mode = "lrp";
    double N = 4096.0;
    double theta0 = -0.1;   // for lrp: mu = 1 - theta0
    double W = 1.0;         // diagonal uniform in [-W/2, W/2]
    double w0 = 1.0;        // upper cutoff for lrp/sparse
    double c_sparse = 0.2;  // prefactor for sparse mode
    double hmin_sparse = 1e-10;
    double hmin_grid = 1e-14;
    double hmax_grid = 50.0;
    int K = 1200;           // number of positive log bins (plus bin 0 for exact 0)
    int n_eta = 48;         // number of quadrature nodes for omega >= 0
    double alpha_max = 0.015; // max fraction of off-diag elements updated per batch: 2(N-1)*dP
    double w_stop = 1e-8;
    int max_batches = 200000;
    bool evolve_E = false;
    int n_E_bins = 400;
    std::string out_prefix = "pde_out";
    double record_ratio = 1.05; // geometric bin ratio for rho_dec/rho_res output
    bool rec_on_grid = false;   // record directly on exact PDE grid cells (eliminates bin-beating)
};

static inline double tri_cdf_abs(double om, double W) {
    // P(|E_a - E_b| <= om) for E_a, E_b iid Unif[-W/2, W/2]
    if (om <= 0.0) return 0.0;
    if (om >= W) return 1.0;
    double x = om / W;
    return 2.0 * x - x * x;
}

struct Grid {
    int K;
    double hmin, hmax, dl, inv_dl;
    std::vector<double> edges; // size K+1, edges[0]=hmin, edges[K]=hmax
    std::vector<double> xc;    // size K+1, xc[0]=0, xc[i]=geom midpoint of [edges[i-1], edges[i]]
    std::vector<double> x2;    // size K+1, x2[i] = xc[i]*xc[i]

    void init(int K_, double hmin_, double hmax_) {
        K = K_;
        hmin = hmin_;
        hmax = hmax_;
        dl = std::log(hmax / hmin) / K;
        inv_dl = 1.0 / dl;
        edges.resize(K + 1);
        xc.resize(K + 1);
        x2.resize(K + 1);
        xc[0] = 0.0;
        x2[0] = 0.0;
        for (int i = 0; i <= K; ++i) edges[i] = hmin * std::exp(i * dl);
        for (int i = 1; i <= K; ++i) {
            xc[i] = hmin * std::exp((i - 0.5) * dl);
            x2[i] = xc[i] * xc[i];
        }
    }

    // Deposit mass `m` at value `u >= 0` conserving EXACT mass and EXACT u^2.
    inline void deposit(std::vector<double>& out, double u, double m) const {
        if (m <= 0.0) return;
        if (u <= 0.0) {
            out[0] += m;
            return;
        }
        if (u <= xc[1]) {
            double wb = (u * u) / x2[1];
            out[1] += m * wb;
            out[0] += m * (1.0 - wb);
            return;
        }
        if (u >= xc[K]) {
            // Clip guard: track overflow separately if needed; shouldn't happen with hmax=50
            out[K] += m;
            return;
        }
        double pos = std::log(u / hmin) * inv_dl + 0.5; // xc[i] at pos=i
        int ia = static_cast<int>(std::floor(pos));
        if (ia < 1) ia = 1;
        if (ia >= K) ia = K - 1;
        // Adjust if rounding puts u outside [xc[ia], xc[ia+1]]
        while (ia > 1 && u < xc[ia]) --ia;
        while (ia < K - 1 && u > xc[ia + 1]) ++ia;
        double u2 = u * u;
        double wb = (u2 - x2[ia]) / (x2[ia + 1] - x2[ia]);
        if (wb < 0.0) wb = 0.0;
        if (wb > 1.0) wb = 1.0;
        out[ia + 1] += m * wb;
        out[ia] += m * (1.0 - wb);
    }

    inline int bin_of(double u) const {
        if (u < hmin) return 0;
        int i = static_cast<int>(std::floor(std::log(u / hmin) * inv_dl)) + 1;
        if (i < 1) i = 1;
        if (i > K) i = K;
        return i;
    }
};

// Build evolving p_omega(|omega|) CDF lookup from symmetric/arbitrary p_E on [-Emax, Emax]
struct EnergyDist {
    bool evolving = false;
    double W = 1.0;
    int nE = 400;
    double Emax = 1.0;
    double dE = 1.0;
    std::vector<double> pE;    // probability mass in each E bin
    std::vector<double> Ec;    // bin centers
    std::vector<double> omCdf; // CDF of |E_a - E_b| at omega = k * dE, k=0..nE

    void init(double W_, bool evolve_, int nE_) {
        W = W_;
        evolving = evolve_;
        nE = nE_;
        Emax = 0.55 * W; // small padding above W/2 for eigenvalue repulsion
        if (evolving) {
            dE = (2.0 * Emax) / nE;
            pE.assign(nE, 0.0);
            Ec.resize(nE);
            double tot = 0.0;
            for (int i = 0; i < nE; ++i) {
                double a = -Emax + i * dE;
                double b = a + dE;
                Ec[i] = 0.5 * (a + b);
                double lo = std::max(a, -0.5 * W);
                double hi = std::min(b, 0.5 * W);
                if (hi > lo) {
                    pE[i] = (hi - lo) / W;
                    tot += pE[i];
                }
            }
            for (double& v : pE) v /= tot;
            rebuild_cdf();
        }
    }

    void rebuild_cdf() {
        omCdf.assign(nE + 1, 0.0);
        // Bin k holds |i - j| == k (approx omega in [(k-0.5)dE, (k+0.5)dE])
        std::vector<double> hist(nE, 0.0);
        for (int i = 0; i < nE; ++i) {
            if (pE[i] <= 0.0) continue;
            hist[0] += pE[i] * pE[i];
            for (int j = i + 1; j < nE; ++j) {
                hist[j - i] += 2.0 * pE[i] * pE[j];
            }
        }
        double acc = 0.0;
        for (int k = 0; k < nE; ++k) {
            acc += hist[k];
            omCdf[k + 1] = acc;
        }
        if (acc > 0.0) {
            for (double& v : omCdf) v /= acc;
        }
    }

    double cdf_abs(double om) const {
        if (!evolving) return tri_cdf_abs(om, W);
        if (om <= 0.0) return 0.0;
        double pos = om / dE;
        int idx = static_cast<int>(pos);
        if (idx >= nE) return 1.0;
        double f = pos - idx;
        return omCdf[idx] * (1.0 - f) + omCdf[idx + 1] * f;
    }

    double p_omega_zero() const {
        if (!evolving) return 1.0 / W;
        double s = 0.0;
        for (double v : pE) s += v * v;
        return s / dE; // P(|omega| < om) ~ 2 * p_omega(0) * om
    }

    // Update p_E for dn rotations at scale w on an (N+1)-state system
    void update(double w, double N, double dn) {
        if (!evolving) return;
        double frac = std::min(0.5, 2.0 * dn / (N + 1.0));
        if (frac <= 0.0) return;
        // Exact pair update: (Ea, Eb) -> (Ea', Eb') with Ea',b' = m +- sqrt(d^2 + w^2)
        // Only pairs with |Ea - Eb| < 50*w shift appreciably; compute mean-field update over active pairs!
        // To stay fast, only run when w > 0.002 * W (below that, level repulsion shift is O(w^2/W) << dE!).
        if (w < 0.002 * W) return;
        std::vector<double> pNew(nE, 0.0);
        double w2 = w * w;
        for (int i = 0; i < nE; ++i) {
            if (pE[i] <= 1e-18) continue;
            double Ea = Ec[i];
            for (int j = 0; j < nE; ++j) {
                if (pE[j] <= 1e-18) continue;
                double Eb = Ec[j];
                double wt = pE[i] * pE[j];
                double d = 0.5 * (Ea - Eb);
                double m = 0.5 * (Ea + Eb);
                double r = std::sqrt(d * d + w2);
                double Ep = m + r;
                double Em = m - r;
                double half_wt = 0.5 * wt;
                // Deposit BOTH eigenvalues (Ep, Em) symmetrically with weight 0.5*wt each!
                auto dep_E = [&](double Ev) {
                    double pos = (Ev + Emax) / dE - 0.5;
                    int ia = static_cast<int>(std::floor(pos));
                    if (ia < 0) pNew[0] += half_wt;
                    else if (ia >= nE - 1) pNew[nE - 1] += half_wt;
                    else {
                        double f = pos - ia;
                        pNew[ia] += half_wt * (1.0 - f);
                        pNew[ia + 1] += half_wt * f;
                    }
                };
                dep_E(Ep);
                dep_E(Em);
            }
        }
        double tot = 0.0;
        for (int i = 0; i < nE; ++i) {
            pE[i] = (1.0 - frac) * pE[i] + frac * pNew[i];
            tot += pE[i];
        }
        for (double& v : pE) v /= tot;
        rebuild_cdf();
    }
};

// Build quadrature nodes (omega_rep, prob) covering |omega| in [0, om_max]
static void build_angle_quad(double w, const EnergyDist& ed, int n_eta,
                             std::vector<double>& c_vec,
                             std::vector<double>& s_vec,
                             std::vector<double>& pr_vec) {
    c_vec.clear();
    s_vec.clear();
    pr_vec.clear();
    double om_max = ed.evolving ? (2.0 * ed.Emax) : ed.W;
    // Construct break points in omega >= 0: dense near [0, 4w], then log-spaced to om_max
    std::vector<double> brk;
    brk.push_back(0.0);
    int n_lin = std::max(8, n_eta / 3);
    double om_lin_end = std::min(om_max, 4.0 * w);
    for (int i = 1; i <= n_lin; ++i) brk.push_back(om_lin_end * i / n_lin);
    if (om_max > om_lin_end * 1.0001) {
        int n_log = n_eta - n_lin;
        double lr = std::log(om_max / om_lin_end) / n_log;
        for (int i = 1; i <= n_log; ++i) brk.push_back(om_lin_end * std::exp(i * lr));
    }
    double p_sum = 0.0;
    for (size_t i = 0; i + 1 < brk.size(); ++i) {
        double a = brk[i], b = brk[i + 1];
        double pr = ed.cdf_abs(b) - ed.cdf_abs(a);
        if (pr <= 1e-18) continue;
        // Geometric midpoint for log intervals, arithmetic midpoint for linear intervals
        double om = (a <= 0.0 || b / a < 2.0) ? 0.5 * (a + b) : std::sqrt(a * b);
        double eta = std::atan2(2.0 * w, om);
        c_vec.push_back(std::cos(0.5 * eta));
        s_vec.push_back(std::sin(0.5 * eta));
        pr_vec.push_back(pr);
        p_sum += pr;
    }
    if (p_sum > 0.0) {
        for (double& p : pr_vec) p /= p_sum;
    }
}

// Compute out = E_eta[ dist( |c*X1 +- s*X2| ) ] where X1, X2 iid from P.
// Uses exact mass- and second-moment-conserving two-bin deposition!
// Optimization: restrict to active bins with P[i] > tiny, and collapse tiny partner v <= eps_cut * u.
static void apply_kernel(const Grid& g, const std::vector<double>& P,
                         const std::vector<double>& c_vec,
                         const std::vector<double>& s_vec,
                         const std::vector<double>& pr_vec,
                         std::vector<double>& out) {
    const int K = g.K;
    out.assign(K + 1, 0.0);

    // Build list of active bins (usually much fewer than K early on, e.g. RRG!)
    std::vector<int> act;
    act.reserve(K + 1);
    double P_tot_act = 0.0;
    for (int i = 0; i <= K; ++i) {
        if (P[i] > 1e-30) {
            act.push_back(i);
            P_tot_act += P[i];
        }
    }
    std::vector<double> PU(K + 1), PV(K + 1), acc(K + 1);
    std::vector<int> actU, actV;
    actU.reserve(K + 1);
    actV.reserve(K + 1);
    std::vector<double> prefU_m(K + 2), prefU_m2(K + 2);
    std::vector<double> prefV_m(K + 2), prefV_m2(K + 2);

    // Cutoff ratio v/u below which |u+v| and |u-v| are deposited at sqrt(u^2+v^2)
    // Error in variance = 0 (EXACT!), error in shape O((v/u)^2) <= 4e-4 for eps_cut=0.02
    const double eps_cut = 0.02;
    const int k_cut = static_cast<int>(std::ceil(std::log(1.0 / eps_cut) * g.inv_dl)) + 1;

    for (size_t q = 0; q < pr_vec.size(); ++q) {
        double pr = pr_vec[q];
        if (pr < 1e-12) continue;
        double c = c_vec[q];
        double s = s_vec[q];
        std::fill(PU.begin(), PU.end(), 0.0);
        std::fill(PV.begin(), PV.end(), 0.0);
        for (int i : act) {
            double pi = P[i];
            if (i == 0) {
                PU[0] += pi;
                PV[0] += pi;
            } else {
                g.deposit(PU, c * g.xc[i], pi);
                g.deposit(PV, s * g.xc[i], pi);
            }
        }
        actU.clear();
        actV.clear();
        for (int i = 0; i <= K; ++i) {
            if (PU[i] > 1e-22) actU.push_back(i);
            if (PV[i] > 1e-22) actV.push_back(i);
        }

        prefU_m[0] = prefU_m2[0] = prefV_m[0] = prefV_m2[0] = 0.0;
        for (int i = 0; i <= K; ++i) {
            prefU_m[i + 1] = prefU_m[i] + PU[i];
            prefU_m2[i + 1] = prefU_m2[i] + PU[i] * g.x2[i];
            prefV_m[i + 1] = prefV_m[i] + PV[i];
            prefV_m2[i + 1] = prefV_m2[i] + PV[i] * g.x2[i];
        }

        std::fill(acc.begin(), acc.end(), 0.0);

        // 1. i == 0 (u == 0): |0 +- v| = v
        if (PU[0] > 0.0) {
            double u0 = PU[0];
            for (int j : actV) acc[j] += u0 * PV[j];
        }
        // 2. j == 0 (v == 0, i > 0): |u +- 0| = u
        if (PV[0] > 0.0) {
            double v0 = PV[0];
            for (int i : actU) if (i > 0) acc[i] += v0 * PU[i];
        }
        // 3. Collapsed tail v << u (j in [1, i - k_cut - 1]): exact mass + exact x^2!
        for (int i : actU) {
            if (i <= 0) continue;
            int j_hi = i - k_cut; // exclusive end in [1, j_hi)
            if (j_hi > 1) {
                double vm = prefV_m[j_hi] - prefV_m[1];
                if (vm > 0.0) {
                    double vm2 = prefV_m2[j_hi] - prefV_m2[1];
                    double u_eff = std::sqrt(g.x2[i] + vm2 / vm);
                    g.deposit(acc, u_eff, PU[i] * vm);
                }
            }
        }
        // 4. Collapsed tail u << v (i in [1, j - k_cut - 1]): exact mass + exact x^2!
        for (int j : actV) {
            if (j <= 0) continue;
            int i_hi = j - k_cut;
            if (i_hi > 1) {
                double um = prefU_m[i_hi] - prefU_m[1];
                if (um > 0.0) {
                    double um2 = prefU_m2[i_hi] - prefU_m2[1];
                    double v_eff = std::sqrt(g.x2[j] + um2 / um);
                    g.deposit(acc, v_eff, PV[j] * um);
                }
            }
        }
        // 5. Band |i - j| <= k_cut with i >= 1, j >= 1
        //    (Uses binary search on actV to stay O(|actU| * band)!)
        for (int i : actU) {
            if (i <= 0) continue;
            int j_lo = std::max(1, i - k_cut);
            int j_hi = std::min(K, i + k_cut);
            auto it = std::lower_bound(actV.begin(), actV.end(), j_lo);
            double ui = g.xc[i];
            double pui = PU[i];
            for (; it != actV.end() && *it <= j_hi; ++it) {
                int j = *it;
                double vj = g.xc[j];
                double wt = pui * PV[j];
                if (i == j) {
                    // Resolve cancellation inside the same log-bin using 2x2 sub-grid
                    // normalized to preserve exact mean x^2 of (ui, vj)!
                    // Sub-centers at edges[i-1] + (0.25, 0.75)*(edges[i]-edges[i-1]) scaled to match ui^2
                    double a = g.edges[i - 1], b = g.edges[i];
                    double s1 = a + 0.25 * (b - a);
                    double s2 = a + 0.75 * (b - a);
                    double norm = std::sqrt((2.0 * g.x2[i]) / (s1 * s1 + s2 * s2));
                    s1 *= norm; s2 *= norm;
                    double xs[2] = {s1, s2};
                    double sub_wt = 0.125 * wt; // 4 pairs * 2 signs = 8
                    for (int m1 = 0; m1 < 2; ++m1) {
                        for (int m2 = 0; m2 < 2; ++m2) {
                            g.deposit(acc, xs[m1] + xs[m2], sub_wt);
                            g.deposit(acc, std::fabs(xs[m1] - xs[m2]), sub_wt);
                        }
                    }
                } else {
                    g.deposit(acc, ui + vj, 0.5 * wt);
                    g.deposit(acc, std::fabs(ui - vj), 0.5 * wt);
                }
            }
        }

        for (int i = 0; i <= K; ++i) out[i] += pr * acc[i];
    }
}

int main(int argc, char** argv) {
    Config cfg;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << a << "\n"; std::exit(1); }
            return argv[++i];
        };
        if (a == "--mode") cfg.mode = next();
        else if (a == "--N") cfg.N = std::stod(next());
        else if (a == "--theta0") cfg.theta0 = std::stod(next());
        else if (a == "--W") cfg.W = std::stod(next());
        else if (a == "--w0") cfg.w0 = std::stod(next());
        else if (a == "--c") cfg.c_sparse = std::stod(next());
        else if (a == "--hmin_sparse") cfg.hmin_sparse = std::stod(next());
        else if (a == "--hmin_grid") cfg.hmin_grid = std::stod(next());
        else if (a == "--hmax_grid") cfg.hmax_grid = std::stod(next());
        else if (a == "--K") cfg.K = std::stoi(next());
        else if (a == "--n_eta") cfg.n_eta = std::stoi(next());
        else if (a == "--alpha") cfg.alpha_max = std::stod(next());
        else if (a == "--w_stop") cfg.w_stop = std::stod(next());
        else if (a == "--max_batches") cfg.max_batches = std::stoi(next());
        else if (a == "--evolve_E") cfg.evolve_E = (std::stoi(next()) != 0);
        else if (a == "--n_E_bins") cfg.n_E_bins = std::stoi(next());
        else if (a == "--out") cfg.out_prefix = next();
        else if (a == "--rec_ratio") cfg.record_ratio = std::stod(next());
        else if (a == "--rec_on_grid") cfg.rec_on_grid = (std::stoi(next()) != 0);
        else { std::cerr << "Unknown arg: " << a << "\n"; return 1; }
    }

    Grid g;
    g.init(cfg.K, cfg.hmin_grid, cfg.hmax_grid);

    const double N = cfg.N;
    const double M = 0.5 * N * (N + 1.0);
    // Exact update weight per rotation in Eq. (eqn:FullFlow):
    //   delta_p = (1/M)[delta(0)-delta(w)] + [2(N-1)/(N(N+1))] * 2 * (K(p,p) - p)
    // For batch of dn rotations (dP_dec = dn / M):
    //   alpha = 2 * [2(N-1)/(N(N+1))] * dn = [2(N-1)/M] * dn = 2(N-1) * dP_dec.
    const double alpha_per_dP = 2.0 * (N - 1.0);

    std::vector<double> P(g.K + 1, 0.0);
    if (cfg.mode == "lrp") {
        // rho_H(h) = C * |h|^{-2+theta0} on [hmin, w0], normalized so int_{-w0}^{w0} rho_H = N
        // => mu = 1 - theta0 > 0, P(x) dx = mu * hmin^mu / (1 - (hmin/w0)^mu) * x^{-1-mu} dx
        // Wait: match LRP Eq. (eq:distr_Levy) with gamma=1:
        //   P_LRP(|h| > x) = (1/N) * x^{-mu}  => hmin = N^{-1/mu} (or w0 * N^{-1/mu} if scaled by w0)!
        double mu = 1.0 - cfg.theta0;
        if (mu <= 0.0) { std::cerr << "Need theta0 < 1 (mu > 0)\n"; return 1; }
        double hmin_ic = cfg.w0 * std::pow(N, -1.0 / mu);
        double norm = 1.0 - std::pow(hmin_ic / cfg.w0, mu);
        double tot = 0.0;
        for (int i = 1; i <= g.K; ++i) {
            double a = std::max(g.edges[i - 1], hmin_ic);
            double b = std::min(g.edges[i], cfg.w0);
            if (b > a) {
                double m = (std::pow(hmin_ic / a, mu) - std::pow(hmin_ic / b, mu)) / norm;
                P[i] += m;
                tot += m;
            }
        }
        // Any mass below g.hmin goes to bin 0
        if (hmin_ic < g.hmin) {
            double m0 = (1.0 - std::pow(hmin_ic / g.hmin, mu)) / norm;
            P[0] += m0;
            tot += m0;
        }
        for (double& v : P) v /= tot;
    } else if (cfg.mode == "lrp_unbounded") {
        // Exact LRP Eq. (eq:distr_Levy) with gamma=1: P(|h| > x) = (1/N) x^{-mu} on [N^{-1/mu}, inf)
        double mu = 1.0 - cfg.theta0;
        double hmin_ic = std::pow(N, -1.0 / mu);
        double tot = 0.0;
        for (int i = 1; i <= g.K; ++i) {
            double a = std::max(g.edges[i - 1], hmin_ic);
            double b = g.edges[i];
            if (b > a) {
                double m = std::pow(hmin_ic / a, mu) - std::pow(hmin_ic / b, mu);
                P[i] += m;
                tot += m;
            }
        }
        if (hmin_ic < g.hmin) {
            double m0 = 1.0 - std::pow(hmin_ic / g.hmin, mu);
            P[0] += m0;
            tot += m0;
        }
        // Put remaining upper tail into top bin (should be tiny for hmax=50)
        if (tot < 1.0) P[g.K] += (1.0 - tot);
        tot = 0.0;
        for (double v : P) tot += v;
        for (double& v : P) v /= tot;
    } else if (cfg.mode == "sparse") {
        // rho_H(h) = (N - m0) delta(h) + c * |h|^{-2+theta0} * 1_{[hmin_sparse, w0]}
        // Note: integral over both signs of c * |h|^{-2+theta0} is 2*c * int_{hmin}^{w0} x^{-2+theta0} dx.
        // We interpret c as the total density prefactor for |h|: q_abs(x) = c * x^{-2+theta0}.
        double mu = 1.0 - cfg.theta0;
        double hmin_ic = cfg.hmin_sparse;
        double m_tail = 0.0;
        for (int i = 1; i <= g.K; ++i) {
            double a = std::max(g.edges[i - 1], hmin_ic);
            double b = std::min(g.edges[i], cfg.w0);
            if (b > a) {
                double m = (cfg.c_sparse / mu) * (std::pow(a, -mu) - std::pow(b, -mu));
                P[i] = m / N;
                m_tail += m;
            }
        }
        if (m_tail > N) {
            // Normalize if tail exceeds N (dense initial condition!)
            for (int i = 1; i <= g.K; ++i) P[i] *= (N / m_tail);
            P[0] = 0.0;
        } else {
            P[0] = 1.0 - m_tail / N;
        }
    } else if (cfg.mode == "rrg") {
        double m1 = 3.0 / N;
        P[0] = 1.0 - m1;
        g.deposit(P, 1.0, m1);
    } else {
        std::cerr << "Unknown mode: " << cfg.mode << "\n";
        return 1;
    }

    EnergyDist ed;
    ed.init(cfg.W, cfg.evolve_E, cfg.n_E_bins);

    // Output log-bins for rho_dec(w) and rho_res(w) (both |om|<w and |om|<=2w)
    const double r_rec = cfg.rec_on_grid ? std::exp(g.dl) : cfg.record_ratio;
    const double lrec = cfg.rec_on_grid ? g.dl : std::log(r_rec);
    const double w_rec_max = 100.0;
    const double w_rec_min = std::max(1e-13, cfg.w_stop * 0.5);
    const int n_rec = cfg.rec_on_grid ? (g.K + 1) : static_cast<int>(std::ceil(std::log(w_rec_max / w_rec_min) / lrec));
    std::vector<double> bin_dec(n_rec, 0.0);    // number of rotations dn/N in bin
    std::vector<double> bin_res1(n_rec, 0.0);   // dn_res/N with |om| < w
    std::vector<double> bin_res2(n_rec, 0.0);   // dn_res/N with |om| <= 2w
    std::vector<double> bin_frob(n_rec, 0.0);   // sum of w^2 * dn/N
    std::vector<double> bin_p0(n_rec, 0.0);     // weight-averaged p_omega(0)
    std::vector<double> bin_m_gt_w(n_rec, 0.0); // avg active mass per row (m(>w/10))
    std::vector<double> bin_n(n_rec, 0.0);

    auto rec_idx = [&](double w) -> int {
        if (w <= w_rec_min || w >= w_rec_max) return -1;
        int idx = static_cast<int>(std::floor(std::log(w_rec_max / w) / lrec));
        if (idx < 0 || idx >= n_rec) return -1;
        return idx;
    };

    // Track Frobenius norm exactness check!
    auto frob_per_row = [&](const std::vector<double>& Pv) {
        double s = 0.0;
        for (int i = 1; i <= g.K; ++i) s += Pv[i] * g.x2[i];
        return N * s; // sum_{j != i} H_{ij}^2 / N (Wait: (N+1)*s for (N+1)x(N+1))
    };
    double frob_init = (N + 1.0) * [&]() {
        double s = 0.0; for (int i = 1; i <= g.K; ++i) s += P[i] * g.x2[i]; return s;
    }();
    double frob_dec_cum = 0.0; // sum 2 * w^2 * dn / (N+1)

    std::vector<double> Kout(g.K + 1, 0.0);
    std::vector<double> c_vec, s_vec, pr_vec;
    double n_over_N = 0.0;
    double max_mass_err = 0.0;
    double max_frob_err = 0.0;
    double w_cur = 0.0;
    int k_top = g.K;

    // Also save time series of (n/N, w_cur, p_omega(0), frob_cur)
    std::ofstream ftrace(cfg.out_prefix + "_trace.csv");
    ftrace << "batch,n_over_N,w,p_omega_0,frob_ratio,mass_err,frob_err\n";

    int batch = 0;
    for (; batch < cfg.max_batches; ++batch) {
        // Find highest non-empty bin with mass > tiny (avoid stalling on 1e-28 dust!)
        double p_dust = 1e-18 / N;
        while (k_top >= 1 && P[k_top] <= p_dust) --k_top;
        if (k_top < 1) break;
        w_cur = g.xc[k_top];
        if (w_cur < cfg.w_stop) break;

        // Target decimated probability mass dP such that alpha = 2(N-1)*dP <= alpha_max
        // Also cap dP so we don't jump more than 1 bin width in w abruptly if P[k_top] huge,
        // wait: if P[k_top] is a delta spike (like RRG w=1!), we want to peel it in chunks of alpha_max!
        // Minimum dP is 1/M? No, in continuous mean-field Eq. (eqn:FullFlow) we allow fractional dn
        // for huge N (still respecting alpha <= alpha_max and 1-step decimation of top bin).
        double dP_target = cfg.alpha_max / alpha_per_dP;
        // Peel down from k_top until accumulated dP == dP_target (or w crosses 1 record bin width ~ 5%).
        // Avoids wasting a full kernel call on dust bins with mass << dP_target!
        double dP = 0.0;
        double w2_sum = 0.0;
        double w_bulk_start = 0.0;
        int k_peel = k_top;
        std::vector<std::pair<int, double>> peeled_chunks;
        while (k_peel >= 1 && dP < dP_target * (1.0 - 1e-12)) {
            if (w_bulk_start > 0.0 && g.xc[k_peel] < w_bulk_start * 0.95 && dP >= 0.25 * dP_target) break;
            double avail = P[k_peel];
            if (avail > 0.0) {
                double rem = dP_target - dP;
                double take = std::min(avail, rem);
                P[k_peel] -= take;
                P[0] += take;
                dP += take;
                w2_sum += take * g.x2[k_peel];
                if (cfg.rec_on_grid) peeled_chunks.push_back({k_peel, take});
                if (w_bulk_start == 0.0 && dP >= 0.05 * dP_target) w_bulk_start = g.xc[k_peel];
                if (avail >= rem) break;
            }
            if (P[k_peel] <= p_dust) --k_peel;
        }
        if (dP <= 0.0) break;
        w_cur = std::sqrt(w2_sum / dP);
        // Set upper cutoff check for stopping: wait until bulk edge drops below w_stop
        if (w_cur < cfg.w_stop) break;
        double dn = M * dP; // number of Jacobi rotations in this batch
        double dn_over_N = dn / N;

        // Record decimation and resonance counts using pre-rotation w_cur and energy dist
        double p0 = ed.p_omega_zero();
        if (cfg.rec_on_grid) {
            for (const auto& ch : peeled_chunks) {
                int kk = ch.first;
                double dnk_over_N = (M * ch.second) / N;
                double wk = g.xc[kk];
                bin_dec[kk] += dnk_over_N;
                bin_res1[kk] += dnk_over_N * ed.cdf_abs(wk);
                bin_res2[kk] += dnk_over_N * ed.cdf_abs(2.0 * wk);
                bin_frob[kk] += dnk_over_N * g.x2[kk];
                bin_p0[kk] += dnk_over_N * p0;
                bin_n[kk] = n_over_N;
            }
        } else {
            double p_res1 = ed.cdf_abs(w_cur);
            double p_res2 = ed.cdf_abs(2.0 * w_cur);
            int ri = rec_idx(w_cur);
            if (ri >= 0) {
                bin_dec[ri] += dn_over_N;
                bin_res1[ri] += dn_over_N * p_res1;
                bin_res2[ri] += dn_over_N * p_res2;
                bin_frob[ri] += dn_over_N * (w2_sum / dP);
                bin_p0[ri] += dn_over_N * p0;
                bin_n[ri] = n_over_N;
            }
        }
        frob_dec_cum += 2.0 * (w2_sum / dP) * dn / N; // matches frob_init = (N+1)*E[x^2] = V^2/N!
        // Check normalization of frob_init vs frob_dec_cum:
        // Total V^2 = 2M * E[x^2] = N(N+1) * E[x^2].
        // Per-row V^2/(N+1) = N * E[x^2]. Wait: when P[k_top] loses take, E[x^2] drops by take * x2[k_top].
        // So N * E[x^2] drops by N * take * x2[k_top] = N * (dn / M) * x2[k_top] = 2 * dn * x2[k_top] / (N+1)!
        // Matches frob_init = (N+1)*E[x^2]? Let's fix frob_init = N * E[x^2] below via consistent tracking:
        // Actually track total V^2 = N(N+1)*E[x^2], which drops by exactly 2*dn*x2[k_top]!

        // Exact angle quadrature at w_cur
        build_angle_quad(w_cur, ed, cfg.n_eta, c_vec, s_vec, pr_vec);

        // Apply rotation kernel on P_rem (where dP has already moved from k_top to 0).
        // Guarantees: STRICT positivity, EXACT mass = 1, EXACT Frobenius drop = 2 w_cur^2 dn!
        apply_kernel(g, P, c_vec, s_vec, pr_vec, Kout);

        double alpha = std::min(1.0, alpha_per_dP * dP);
        double mass_sum = 0.0;
        double e2_sum = 0.0;
        for (int i = 0; i <= g.K; ++i) {
            P[i] = (1.0 - alpha) * P[i] + alpha * Kout[i];
            mass_sum += P[i];
            e2_sum += P[i] * g.x2[i];
        }
        // Renormalize tiny FP drift (<1e-14)
        if (mass_sum > 0.0) {
            double inv_m = 1.0 / mass_sum;
            for (double& v : P) v *= inv_m;
        }
        double mass_err = std::fabs(mass_sum - 1.0);
        if (mass_err > max_mass_err) max_mass_err = mass_err;

        // Exact check on total Frobenius norm V^2 = 2M * E[x^2]
        double frob_cur = (N + 1.0) * e2_sum;
        double frob_exp = frob_init - frob_dec_cum;
        double frob_err = std::fabs(frob_cur - frob_exp) / std::max(frob_init, 1e-30);
        if (frob_err > max_frob_err) max_frob_err = frob_err;

        // Update evolving diagonal energy distribution if enabled
        if (cfg.evolve_E) {
            ed.update(w_cur, N, dn);
        }

        n_over_N += dn_over_N;

        // Re-scan k_top upward in case rotation created elements > old w_cur!
        k_top = g.K;
        while (k_top >= 1 && P[k_top] <= 1e-30) --k_top;

        if ((batch % 25) == 0) {
            ftrace << batch << "," << std::setprecision(10) << n_over_N << ","
                   << w_cur << "," << p0 << "," << (frob_cur / std::max(frob_init, 1e-30)) << ","
                   << mass_err << "," << frob_err << "\n";
        }
    }
    ftrace.close();

    // Write histogram CSV matching full_sja_dsmc.cpp!
    std::ofstream fout(cfg.out_prefix + "_hist.csv");
    fout << "w_mid,w_lo,w_hi,dn_over_N,rho_dec_logw_over_N,dn_res1_over_N,rho_res1_logw_over_N,"
            "dn_res2_over_N,rho_res2_logw_over_N,frob_bin_over_N,p_omega_0\n";
    fout << std::setprecision(12);
    if (cfg.rec_on_grid) {
        for (int k = g.K; k >= 1; --k) {
            if (bin_dec[k] > 0.0) {
                double w_lo = g.edges[k - 1];
                double w_hi = g.edges[k];
                double w_mid = g.xc[k];
                fout << w_mid << "," << w_lo << "," << w_hi << ","
                     << bin_dec[k] << "," << (2.0 * bin_dec[k] / lrec) << ","
                     << bin_res1[k] << "," << (bin_res1[k] / lrec) << ","
                     << bin_res2[k] << "," << (bin_res2[k] / lrec) << ","
                     << bin_frob[k] << "," << (bin_p0[k] / bin_dec[k]) << "\n";
            }
        }
    } else {
        for (int i = 0; i < n_rec; ++i) {
            if (bin_dec[i] > 0.0) {
                double w_hi = w_rec_max * std::exp(-i * lrec);
                double w_lo = w_hi / r_rec;
                double w_mid = std::sqrt(w_hi * w_lo);
                fout << w_mid << "," << w_lo << "," << w_hi << ","
                     << bin_dec[i] << "," << (2.0 * bin_dec[i] / lrec) << ","
                     << bin_res1[i] << "," << (bin_res1[i] / lrec) << ","
                     << bin_res2[i] << "," << (bin_res2[i] / lrec) << ","
                     << bin_frob[i] << "," << (bin_p0[i] / bin_dec[i]) << "\n";
            }
        }
    }
    fout.close();

    std::ofstream fmeta(cfg.out_prefix + "_meta.txt");
    fmeta << "mode=" << cfg.mode << " N=" << cfg.N << " theta0=" << cfg.theta0
          << " W=" << cfg.W << " w0=" << cfg.w0 << " K=" << cfg.K << " n_eta=" << cfg.n_eta
          << " alpha=" << cfg.alpha_max << " evolve_E=" << cfg.evolve_E
          << " batches=" << batch << " n_over_N_final=" << n_over_N
          << " w_final=" << w_cur << " max_mass_err=" << max_mass_err
          << " max_frob_rel_err=" << max_frob_err << "\n";
    fmeta.close();

    std::cout << "DONE " << cfg.out_prefix << " batches=" << batch
              << " n/N=" << n_over_N << " w_final=" << w_cur
              << " max_mass_err=" << max_mass_err
              << " max_frob_err=" << max_frob_err << "\n";
    return 0;
}
