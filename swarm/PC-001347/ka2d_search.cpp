// Exact 2D ternary Kob-Andersen (KA2D) periodic energy/stress/L-BFGS + basin-hopping crystal search.
// Strictly single-threaded (OMP_NUM_THREADS=1). Sums ALL periodic images within r_cut = 2.5 * sigma_ab.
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
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr double EPS[3][3] = {
    {1.0,  1.5,  0.75},
    {1.5,  0.5,  1.5 },
    {0.75, 1.5,  0.75}
};
static constexpr double SIG[3][3] = {
    {1.0,  0.8,  0.9 },
    {0.8,  0.88, 0.8 },
    {0.9,  0.8,  0.94}
};
static constexpr double C0 =  0.04049023795;
static constexpr double C2 = -0.00970155098;
static constexpr double C4 =  0.00062012616;
static constexpr double RCUT_FAC = 2.5;
static constexpr double MAX_RCUT = 2.5 * 1.0;

struct Config {
    int n = 0;
    std::vector<int> type;       // 0,1,2
    std::vector<double> s;       // 2*n fractional coords in [0,1)
    // Upper-triangular cell matrix H = [[ax, bx], [0, by]], ax > 0, by > 0
    double ax = 1.0, bx = 0.0, by = 1.0;
    double energy = 0.0;
    double enthalpy = 0.0;
    double stress[3] = {0, 0, 0}; // s_xx, s_xy, s_yy (virial / area; pressure P = -(s_xx+s_yy)/2? Wait: s_xx = +1/A sum w dx^2; P_int = -(s_xx+s_yy)/2)
};

// Removed unused legacy gauss_reduce; using gauss_reduce_strict (det=+1) everywhere.

// Actually safer version: keep handedness strictly det(M) = +1 (rotation only, NO mirror!).
static void gauss_reduce_strict(Config &cfg) {
    double ux = cfg.ax, uy = 0.0;
    double vx = cfg.bx, vy = cfg.by;
    if (ux * vy - uy * vx < 0) {
        // Flip v only initially if input was somehow negative
        vx = -vx; vy = -vy;
        for (int i = 0; i < cfg.n; ++i) {
            double ns = -cfg.s[2 * i + 1];
            cfg.s[2 * i + 1] = ns - std::floor(ns);
        }
    }
    long long m00 = 1, m01 = 0, m10 = 0, m11 = 1; // det = +1
    for (int it = 0; it < 60; ++it) {
        double uu = ux * ux + uy * uy;
        double vv = vx * vx + vy * vy;
        if (vv < uu * (1.0 - 1e-12)) {
            // (u, v) -> (v, -u) has det = +1!
            double tx = ux, ty = uy;
            ux = vx; uy = vy;
            vx = -tx; vy = -ty;
            long long t0 = m00, t1 = m10;
            m00 = m01; m10 = m11;
            m01 = -t0; m11 = -t1;
            uu = vv;
        }
        double uv = ux * vx + uy * vy;
        long long q = std::llround(uv / uu);
        if (q == 0) {
            // Canonicalize bx in [-ax/2, ax/2]
            break;
        }
        vx -= (double)q * ux;
        vy -= (double)q * uy;
        m01 -= q * m00;
        m11 -= q * m10;
    }
    // Check det == 1
    if (m00 * m11 - m01 * m10 != 1) return;
    double ax = std::hypot(ux, uy);
    if (ax < 1e-12) return;
    double c = ux / ax, sn = uy / ax;
    double bx = c * vx + sn * vy;
    double by = -sn * vx + c * vy;
    if (by <= 1e-12) return;
    for (int i = 0; i < cfg.n; ++i) {
        double s0 = cfg.s[2 * i], s1 = cfg.s[2 * i + 1];
        double ns0 = (double)m11 * s0 - (double)m01 * s1;
        double ns1 = -(double)m10 * s0 + (double)m00 * s1;
        ns0 -= std::floor(ns0);
        ns1 -= std::floor(ns1);
        if (ns0 >= 1.0) ns0 -= 1.0;
        if (ns1 >= 1.0) ns1 -= 1.0;
        cfg.s[2 * i] = ns0;
        cfg.s[2 * i + 1] = ns1;
    }
    cfg.ax = ax; cfg.bx = bx; cfg.by = by;
}

static inline void wrap_frac(std::vector<double> &s) {
    for (double &v : s) {
        v -= std::floor(v);
        if (v >= 1.0) v -= 1.0;
    }
}

// Compute exact pair energy/grad/cell-grad with ALL periodic images within r_cut.
// Returns false if any pair has r^2 < min_r2_abort (prevents overflow during aggressive steps).
static bool eval_all(const Config &cfg, double P_ext, bool need_grad, bool need_cell,
                     double &E, std::vector<double> *gs, double gH[3],
                     double stress_out[3], double min_r_cap = 0.0) {
    const int n = cfg.n;
    const double ax = cfg.ax, bx = cfg.bx, by = cfg.by;
    const double A = ax * by;
    if (ax <= 1e-6 || by <= 1e-6 || A <= 1e-8) return false;

    // Exact bounds on periodic image indices n1, n2 for |d_wrap + n1*a1 + n2*a2| < MAX_RCUT.
    // Using d_wrap fractional in [-0.5, 0.5]:
    // y-component: (ds1 + n2) * by => |ds1 + n2| < MAX_RCUT / by => |n2| <= floor(MAX_RCUT / by + 0.5) + 1
    int n2max = (int)std::floor(MAX_RCUT / by + 0.5) + 1;
    // Actually we can compute exact n1 range per n2!
    // x-component: (ds0 + n1)*ax + (ds1 + n2)*bx => |n1*ax + ...| < sqrt(MAX_RCUT^2 - y^2)
    // Conservatively: |n1| <= floor((MAX_RCUT + 0.5*|ax| + (0.5 + n2max)*|bx|) / ax) + 1
    double h1 = A / std::hypot(bx, by);
    int n1max_global = (int)std::floor(MAX_RCUT / h1 + 0.5) + 1;
    // Safety cap against degenerate cells during line search
    if (n2max > 25 || n1max_global > 25) return false;

    // Precompute Cartesian positions wrapped to [0,1) fractional
    std::vector<double> sx(n), sy(n);
    for (int i = 0; i < n; ++i) {
        double s0 = cfg.s[2 * i] - std::floor(cfg.s[2 * i]);
        double s1 = cfg.s[2 * i + 1] - std::floor(cfg.s[2 * i + 1]);
        sx[i] = s0; sy[i] = s1;
    }

    // Precompute lattice shifts (n1, n2) where min distance from [-0.5,0.5]^2 can be < MAX_RCUT
    // Quick exact check for upper-triangular H: for each n2, compute y_min and x interval.
    E = 0.0;
    if (need_grad && gs) gs->assign(2 * n, 0.0);
    double g00 = 0.0, g01 = 0.0, g11 = 0.0;
    double sxx = 0.0, sxy = 0.0, syy = 0.0;

    // Precompute pair lookup tables
    double rcut2_tab[3][3], invsig2_tab[3][3], feps_tab[3][3], feps_is2_tab[3][3];
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) {
            double sg = SIG[a][b];
            double rc = RCUT_FAC * sg;
            rcut2_tab[a][b] = rc * rc;
            invsig2_tab[a][b] = 1.0 / (sg * sg);
            feps_tab[a][b] = 4.0 * EPS[a][b];
            feps_is2_tab[a][b] = 4.0 * EPS[a][b] / (sg * sg);
        }

    // Build list of nonzero self-shifts (n2 > 0 or (n2==0 && n1 > 0)) and full shift list for j>i
    struct Shift { int n1, n2; double tx, ty; };
    std::vector<Shift> shifts_half; // for i==j (lex positive)
    shifts_half.reserve((2 * n1max_global + 1) * (n2max + 1));

    // Bound for pair delta ds0,ds1 in [-1, 1] (since s0,s1 in [0,1))
    // Actually we wrap ds0, ds1 into [-0.5, 0.5) for each pair (i,j)!
    // So relative fractional shift ds0, ds1 is in [-0.5, 0.5], making shifts MUCH smaller!
    double rcap2 = min_r_cap * min_r_cap;
    double xbound_base = MAX_RCUT / ax + 0.5;
    int n1_bound = (int)std::ceil((MAX_RCUT + (n2max + 0.5) * std::abs(bx)) / ax + 0.5);
    for (int n2 = -n2max; n2 <= n2max; ++n2) {
        double ymin = std::max(0.0, (std::abs((double)n2) - 0.5) * by);
        if (ymin >= MAX_RCUT) continue;
        for (int n1 = -n1_bound; n1 <= n1_bound; ++n1) {
            // For i == j, ds0 = ds1 = 0, so exact distance is |n1*a1 + n2*a2|
            if (n2 > 0 || (n2 == 0 && n1 > 0)) {
                double tx = n1 * ax + n2 * bx;
                double ty = n2 * by;
                if (tx * tx + ty * ty < MAX_RCUT * MAX_RCUT) {
                    shifts_half.push_back({n1, n2, tx, ty});
                }
            }
        }
    }
    // Also build shifts_pair for ds in [-0.5, 0.5]^2
    std::vector<Shift> shifts_pair;
    for (int n2 = -n2max; n2 <= n2max; ++n2) {
        double ymin = std::max(0.0, (std::abs((double)n2) - 0.5) * by);
        if (ymin >= MAX_RCUT) continue;
        for (int n1 = -n1_bound; n1 <= n1_bound; ++n1) {
            double tx = n1 * ax + n2 * bx;
            double ty = n2 * by;
            // Range of ds1*bx + ds0*ax for ds0,ds1 in [-0.5,0.5] is [-hx, hx]
            double hx = 0.5 * (ax + std::abs(bx));
            double xmin = std::max(0.0, std::abs(tx) - hx);
            if (xmin * xmin + ymin * ymin < MAX_RCUT * MAX_RCUT) {
                shifts_pair.push_back({n1, n2, tx, ty});
            }
        }
    }
    (void)xbound_base;

    // 1. Self-image terms (i == j, n >_lex 0): factor 1 per positive shift (counts both +n and -n with 1/2!)
    for (int i = 0; i < n; ++i) {
        int ti = cfg.type[i];
        double rc2 = rcut2_tab[ti][ti];
        double is2 = invsig2_tab[ti][ti];
        double fe = feps_tab[ti][ti];
        double fe_is2 = feps_is2_tab[ti][ti];
        for (const auto &sh : shifts_half) {
            double r2 = sh.tx * sh.tx + sh.ty * sh.ty;
            if (r2 >= rc2) continue;
            if (r2 < 1e-10) return false;
            double x2 = r2 * is2;
            if (min_r_cap > 0.0 && r2 < rcap2) return false;
            double ix2 = 1.0 / x2;
            double ix6 = ix2 * ix2 * ix2;
            double ix12 = ix6 * ix6;
            E += fe * (ix12 - ix6 + C0 + C2 * x2 + C4 * x2 * x2);
            if (need_cell || stress_out) {
                double w = fe_is2 * (-12.0 * ix12 * ix2 + 6.0 * ix6 * ix2 + 2.0 * C2 + 4.0 * C4 * x2);
                double dn1 = sh.n1, dn2 = sh.n2;
                g00 += w * sh.tx * dn1;
                g01 += w * sh.tx * dn2;
                g11 += w * sh.ty * dn2;
                sxx += w * sh.tx * sh.tx;
                sxy += w * sh.tx * sh.ty;
                syy += w * sh.ty * sh.ty;
            }
        }
    }

    // 2. Distinct-particle terms (j > i, all shifts n): factor 1 (since j<i cancels 1/2 factor!)
    for (int i = 0; i < n; ++i) {
        int ti = cfg.type[i];
        double sxi = sx[i], syi = sy[i];
        for (int j = i + 1; j < n; ++j) {
            int tj = cfg.type[j];
            double rc2 = rcut2_tab[ti][tj];
            double is2 = invsig2_tab[ti][tj];
            double fe = feps_tab[ti][tj];
            double fe_is2 = feps_is2_tab[ti][tj];

            double ds0 = sx[j] - sxi;
            double ds1 = sy[j] - syi;
            ds0 -= std::round(ds0);
            ds1 -= std::round(ds1);
            double d0x = ds0 * ax + ds1 * bx;
            double d0y = ds1 * by;

            for (const auto &sh : shifts_pair) {
                double dx = d0x + sh.tx;
                double dy = d0y + sh.ty;
                double r2 = dx * dx + dy * dy;
                if (r2 >= rc2) continue;
                if (r2 < 1e-10) return false;
                if (min_r_cap > 0.0 && r2 < rcap2) return false;
                double x2 = r2 * is2;
                double ix2 = 1.0 / x2;
                double ix6 = ix2 * ix2 * ix2;
                double ix12 = ix6 * ix6;
                E += fe * (ix12 - ix6 + C0 + C2 * x2 + C4 * x2 * x2);
                if (need_grad || need_cell || stress_out) {
                    double w = fe_is2 * (-12.0 * ix12 * ix2 + 6.0 * ix6 * ix2 + 2.0 * C2 + 4.0 * C4 * x2);
                    double fx = w * dx;
                    double fy = w * dy;
                    if (need_grad && gs) {
                        double gs0 = ax * fx;
                        double gs1 = bx * fx + by * fy;
                        (*gs)[2 * j]     += gs0;
                        (*gs)[2 * j + 1] += gs1;
                        (*gs)[2 * i]     -= gs0;
                        (*gs)[2 * i + 1] -= gs1;
                    }
                    if (need_cell || stress_out) {
                        double ts0 = ds0 + sh.n1;
                        double ts1 = ds1 + sh.n2;
                        g00 += fx * ts0;
                        g01 += fx * ts1;
                        g11 += fy * ts1;
                        sxx += fx * dx;
                        sxy += fx * dy;
                        syy += fy * dy;
                    }
                }
            }
        }
    }

    if (need_cell && gH) {
        gH[0] = g00 + P_ext * by;
        gH[1] = g01;
        gH[2] = g11 + P_ext * ax;
    }
    if (stress_out) {
        stress_out[0] = sxx / A;
        stress_out[1] = sxy / A;
        stress_out[2] = syy / A;
    }
    return std::isfinite(E);
}

// Fast soft-capped LJ relaxation helper (phase 1) so random starts never blow up!
static void soften_positions(Config &cfg, int max_steps = 80) {
    const int n = cfg.n;
    const double ax = cfg.ax, bx = cfg.bx, by = cfg.by;
    const double A = ax * by;
    double h1 = A / std::hypot(bx, by);
    int n2max = std::min(8, (int)std::floor(1.3 / by + 0.5) + 1);
    int n1max = std::min(8, (int)std::floor((1.3 + (n2max + 0.5) * std::abs(bx)) / ax + 0.5));
    for (int st = 0; st < max_steps; ++st) {
        std::vector<double> fx(n, 0.0), fy(n, 0.0);
        bool overlap = false;
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                double dmin = 0.78 * SIG[cfg.type[i]][cfg.type[j]];
                double ds0 = cfg.s[2 * j] - cfg.s[2 * i];
                double ds1 = cfg.s[2 * j + 1] - cfg.s[2 * i + 1];
                ds0 -= std::round(ds0); ds1 -= std::round(ds1);
                for (int n2 = -n2max; n2 <= n2max; ++n2) {
                    double dy = (ds1 + n2) * by;
                    if (std::abs(dy) >= dmin) continue;
                    for (int n1 = -n1max; n1 <= n1max; ++n1) {
                        double dx = (ds0 + n1) * ax + (ds1 + n2) * bx;
                        double r2 = dx * dx + dy * dy;
                        if (r2 >= dmin * dmin) continue;
                        overlap = true;
                        double r = std::sqrt(r2 + 1e-8);
                        double push = 0.25 * (dmin - r);
                        double ux = (r > 1e-5) ? dx / r : 1.0;
                        double uy = (r > 1e-5) ? dy / r : 0.0;
                        fx[j] += push * ux; fy[j] += push * uy;
                        fx[i] -= push * ux; fy[i] -= push * uy;
                    }
                }
            }
        }
        if (!overlap) break;
        for (int i = 0; i < n; ++i) {
            double norm = std::hypot(fx[i], fy[i]);
            if (norm > 0.15) { fx[i] *= 0.15 / norm; fy[i] *= 0.15 / norm; }
            double ds1 = fy[i] / by;
            double ds0 = (fx[i] - ds1 * bx) / ax;
            cfg.s[2 * i] += ds0; cfg.s[2 * i + 1] += ds1;
        }
        wrap_frac(cfg.s);
    }
    (void)h1;
}

// L-BFGS minimizer supporting 3 modes:
// mode 0: variable cell at fixed pressure P_ext (optimizes 2N fractional + 3 cell vars)
// mode 1: fixed area A0, variable cell shape (optimizes 2N fractional + eta, gamma)
// mode 2: fixed cell (optimizes 2N fractional only)
static bool lbfgs_minimize(Config &cfg, int mode, double P_ext, double A0,
                           int max_iter = 400, double gtol = 1e-10) {
    const int n = cfg.n;
    const int dim = (mode == 0) ? (2 * n + 3) : ((mode == 1) ? (2 * n + 2) : (2 * n));
    const int m = 10;

    double sqrtA0 = std::sqrt(std::max(A0, 1e-12));

    auto pack = [&](const Config &c, std::vector<double> &x) {
        x.resize(dim);
        for (int i = 0; i < 2 * n; ++i) x[i] = c.s[i];
        if (mode == 0) {
            x[2 * n] = c.ax; x[2 * n + 1] = c.bx; x[2 * n + 2] = c.by;
        } else if (mode == 1) {
            double eta = std::log(c.ax / sqrtA0);
            double gam = c.bx / c.by;
            x[2 * n] = eta; x[2 * n + 1] = gam;
        }
    };
    auto unpack = [&](const std::vector<double> &x, Config &c) {
        for (int i = 0; i < 2 * n; ++i) c.s[i] = x[i];
        if (mode == 0) {
            c.ax = x[2 * n]; c.bx = x[2 * n + 1]; c.by = x[2 * n + 2];
        } else if (mode == 1) {
            double eta = x[2 * n], gam = x[2 * n + 1];
            double ax = sqrtA0 * std::exp(eta);
            double by = sqrtA0 * std::exp(-eta);
            c.ax = ax; c.by = by; c.bx = gam * by;
        }
    };

    auto eval_vec = [&](const std::vector<double> &x, double &f, std::vector<double> &g, Config &tmp) -> bool {
        unpack(x, tmp);
        if (mode == 0) {
            if (tmp.ax < 0.3 || tmp.by < 0.3 || tmp.ax > 100.0 || tmp.by > 100.0) return false;
            if (std::abs(tmp.bx) > 3.0 * tmp.ax + 5.0) return false;
        } else if (mode == 1) {
            if (std::abs(x[2 * n]) > 2.5 || std::abs(x[2 * n + 1]) > 3.0) return false;
        }
        std::vector<double> gs;
        double gH[3] = {0, 0, 0}, st[3] = {0, 0, 0};
        double E = 0.0;
        if (!eval_all(tmp, P_ext, true, mode != 2, E, &gs, gH, st, 0.35)) return false;
        double A = tmp.ax * tmp.by;
        f = (mode == 0) ? (E + P_ext * A) : E;
        g.resize(dim);
        for (int i = 0; i < 2 * n; ++i) g[i] = gs[i];
        if (mode == 0) {
            g[2 * n] = gH[0]; g[2 * n + 1] = gH[1]; g[2 * n + 2] = gH[2];
        } else if (mode == 1) {
            // dE/d(eta) = g00*ax - g01*gam*by - g11*by; dE/d(gam) = g01*by
            // Note gH had +P_ext term if P_ext != 0, so pass P_ext=0 for mode 1!
            double g00 = gH[0], g01 = gH[1], g11 = gH[2];
            g[2 * n]     = g00 * tmp.ax - g01 * tmp.bx - g11 * tmp.by;
            g[2 * n + 1] = g01 * tmp.by;
        }
        // Check finiteness
        for (int i = 0; i < dim; ++i) if (!std::isfinite(g[i])) return false;
        tmp.energy = E;
        tmp.enthalpy = f;
        tmp.stress[0] = st[0]; tmp.stress[1] = st[1]; tmp.stress[2] = st[2];
        return true;
    };

    double Pe = (mode == 0) ? P_ext : 0.0;
    (void)Pe;
    if (mode != 0) P_ext = 0.0;

    if (mode != 2) gauss_reduce_strict(cfg);
    wrap_frac(cfg.s);

    std::vector<double> x, g, x_new, g_new, d(dim);
    Config tmp = cfg;
    pack(cfg, x);
    double f = 0.0;
    if (!eval_vec(x, f, g, tmp)) {
        soften_positions(cfg, 120);
        pack(cfg, x);
        if (!eval_vec(x, f, g, tmp)) return false;
    }

    // Scale fractional coords vs cell? Use modest initial inverse Hessian
    std::vector<std::vector<double>> S(m), Y(m);
    std::vector<double> rho_vec(m, 0.0), alpha(m, 0.0);
    int head = 0, hist = 0;

    for (int iter = 0; iter < max_iter; ++iter) {
        double gmax = 0.0;
        for (int i = 0; i < dim; ++i) gmax = std::max(gmax, std::abs(g[i]));
        if (gmax < gtol) {
            unpack(x, cfg);
            if (mode != 2) gauss_reduce_strict(cfg);
            else wrap_frac(cfg.s);
            double E, st[3], gH[3];
            eval_all(cfg, P_ext, false, false, E, nullptr, gH, st);
            cfg.energy = E;
            cfg.enthalpy = (mode == 0) ? (E + P_ext * cfg.ax * cfg.by) : E;
            cfg.stress[0] = st[0]; cfg.stress[1] = st[1]; cfg.stress[2] = st[2];
            return true;
        }

        // Periodic Gauss-Lagrange reduction resets L-BFGS history if cell changed
        if (mode != 2 && (iter > 0 && iter % 25 == 0)) {
            Config cur = cfg;
            unpack(x, cur);
            double old_ax = cur.ax, old_bx = cur.bx, old_by = cur.by;
            gauss_reduce_strict(cur);
            if (std::abs(cur.ax - old_ax) > 1e-6 || std::abs(cur.bx - old_bx) > 1e-6 || std::abs(cur.by - old_by) > 1e-6) {
                pack(cur, x);
                eval_vec(x, f, g, tmp);
                hist = 0; head = 0;
            }
        }

        // Two-loop L-BFGS
        std::vector<double> q = g;
        for (int k = 0; k < hist; ++k) {
            int idx = (head - 1 - k + m) % m;
            double dot = 0.0;
            for (int i = 0; i < dim; ++i) dot += S[idx][i] * q[i];
            alpha[idx] = rho_vec[idx] * dot;
            for (int i = 0; i < dim; ++i) q[i] -= alpha[idx] * Y[idx][i];
        }
        double gamma_h = 0.005;
        if (hist > 0) {
            int last = (head - 1 + m) % m;
            double sy = 0.0, yy = 0.0;
            for (int i = 0; i < dim; ++i) { sy += S[last][i] * Y[last][i]; yy += Y[last][i] * Y[last][i]; }
            if (yy > 1e-24 && sy > 0) gamma_h = sy / yy;
        } else {
            double gnorm = 0.0;
            for (int i = 0; i < dim; ++i) gnorm += g[i] * g[i];
            gamma_h = std::min(0.01, 0.05 / (std::sqrt(gnorm) + 1.0));
        }
        for (int i = 0; i < dim; ++i) d[i] = -gamma_h * q[i];
        for (int k = hist - 1; k >= 0; --k) {
            int idx = (head - 1 - k + m) % m;
            double dot = 0.0;
            for (int i = 0; i < dim; ++i) dot += Y[idx][i] * d[i];
            double beta = rho_vec[idx] * dot;
            for (int i = 0; i < dim; ++i) d[i] += S[idx][i] * (alpha[idx] - beta);
        }

        double dg = 0.0;
        for (int i = 0; i < dim; ++i) dg += d[i] * g[i];
        if (dg >= 0.0 || !std::isfinite(dg)) {
            hist = 0; head = 0;
            double gnorm = 0.0;
            for (int i = 0; i < dim; ++i) gnorm += g[i] * g[i];
            double sc = std::min(0.01, 0.05 / (std::sqrt(gnorm) + 1.0));
            for (int i = 0; i < dim; ++i) d[i] = -sc * g[i];
            dg = 0.0;
            for (int i = 0; i < dim; ++i) dg += d[i] * g[i];
        }

        // Cap maximum step size in Cartesian-equivalent units
        double dmax_s = 0.0, dmax_c = 0.0;
        for (int i = 0; i < 2 * n; ++i) dmax_s = std::max(dmax_s, std::abs(d[i]));
        for (int i = 2 * n; i < dim; ++i) dmax_c = std::max(dmax_c, std::abs(d[i]));
        double step = 1.0;
        double max_ds = 0.15 / std::max(1.0, std::min(tmp.ax, tmp.by));
        if (step * dmax_s > max_ds) step = max_ds / dmax_s;
        if (mode != 2 && step * dmax_c > 0.25) step = std::min(step, 0.25 / dmax_c);

        // Armijo backtracking line search
        bool ok = false;
        double f_new = 0.0;
        x_new.resize(dim);
        for (int ls = 0; ls < 30; ++ls) {
            for (int i = 0; i < dim; ++i) x_new[i] = x[i] + step * d[i];
            if (eval_vec(x_new, f_new, g_new, tmp) && f_new <= f + 1e-4 * step * dg) {
                ok = true;
                break;
            }
            step *= 0.5;
        }
        if (!ok) {
            if (hist > 0) { hist = 0; head = 0; continue; }
            break;
        }

        std::vector<double> sk(dim), yk(dim);
        double sy = 0.0;
        for (int i = 0; i < dim; ++i) {
            sk[i] = x_new[i] - x[i];
            yk[i] = g_new[i] - g[i];
            sy += sk[i] * yk[i];
        }
        if (sy > 1e-18) {
            S[head] = std::move(sk);
            Y[head] = std::move(yk);
            rho_vec[head] = 1.0 / sy;
            head = (head + 1) % m;
            if (hist < m) ++hist;
        }
        x.swap(x_new);
        g.swap(g_new);
        f = f_new;
    }

    unpack(x, cfg);
    if (mode != 2) gauss_reduce_strict(cfg);
    else wrap_frac(cfg.s);
    double E, st[3], gH[3];
    if (!eval_all(cfg, P_ext, false, false, E, nullptr, gH, st)) return false;
    cfg.energy = E;
    cfg.enthalpy = (mode == 0) ? (E + P_ext * cfg.ax * cfg.by) : E;
    cfg.stress[0] = st[0]; cfg.stress[1] = st[1]; cfg.stress[2] = st[2];
    return true;
}

// ---------- Self-test: finite-difference check of gradients & stress ----------
static int run_selftest() {
    Config c;
    c.n = 5;
    c.type = {0, 1, 2, 0, 1};
    // Deliberately SMALL oblique cell (ax ~ 1.8 < r_cut=2.5!) to test ALL-image summation!
    c.ax = 1.85; c.bx = 0.65; c.by = 1.92;
    c.s = {0.11, 0.23, 0.62, 0.17, 0.35, 0.78, 0.88, 0.54, 0.41, 0.49};
    double P = 2.5;
    double E0, gH[3], st[3];
    std::vector<double> gs;
    if (!eval_all(c, P, true, true, E0, &gs, gH, st)) {
        std::cerr << "selftest eval failed\n"; return 1;
    }
    double H0 = E0 + P * c.ax * c.by;
    double eps = 1e-6;
    double max_err_s = 0.0, max_err_h = 0.0;
    for (int i = 0; i < 2 * c.n; ++i) {
        Config cp = c, cm = c;
        cp.s[i] += eps; cm.s[i] -= eps;
        double ep, em, gtmp[3], stmp[3];
        eval_all(cp, P, false, false, ep, nullptr, gtmp, stmp);
        eval_all(cm, P, false, false, em, nullptr, gtmp, stmp);
        double fd = (ep - em) / (2 * eps);
        max_err_s = std::max(max_err_s, std::abs(fd - gs[i]));
    }
    for (int k = 0; k < 3; ++k) {
        Config cp = c, cm = c;
        double *vp = (k == 0) ? &cp.ax : ((k == 1) ? &cp.bx : &cp.by);
        double *vm = (k == 0) ? &cm.ax : ((k == 1) ? &cm.bx : &cm.by);
        *vp += eps; *vm -= eps;
        double ep, em, gtmp[3], stmp[3];
        eval_all(cp, P, false, false, ep, nullptr, gtmp, stmp);
        eval_all(cm, P, false, false, em, nullptr, gtmp, stmp);
        double hp = ep + P * cp.ax * cp.by;
        double hm = em + P * cm.ax * cm.by;
        double fd = (hp - hm) / (2 * eps);
        max_err_h = std::max(max_err_h, std::abs(fd - gH[k]));
    }
    // Check Gauss reduction invariance
    Config cr = c;
    cr.ax = c.ax + 2 * c.bx; cr.bx = c.bx + c.by * 0; // apply SL(2,Z) shear
    // Properly apply M = [[1, 1], [0, 1]]: v' = u + v, s1' = s1, s0' = s0 - s1
    cr = c;
    cr.bx = c.bx + c.ax;
    for (int i = 0; i < c.n; ++i) cr.s[2 * i] -= cr.s[2 * i + 1];
    double Er, gtmp[3], str[3];
    eval_all(cr, P, false, false, Er, nullptr, gtmp, str);
    gauss_reduce_strict(cr);
    double Er2;
    eval_all(cr, P, false, false, Er2, nullptr, gtmp, str);

    std::cout << std::setprecision(15)
              << "E0=" << E0 << " H0=" << H0
              << " stress=[" << st[0] << "," << st[1] << "," << st[2] << "]"
              << " P_int=" << -0.5 * (st[0] + st[2]) << "\n"
              << "max_err_s=" << max_err_s << " max_err_h=" << max_err_h
              << " dE_shear=" << std::abs(Er - E0) << " dE_reduce=" << std::abs(Er2 - E0) << "\n";
    return (max_err_s < 1e-6 && max_err_h < 1e-6 && std::abs(Er2 - E0) < 1e-11) ? 0 : 1;
}

// ---------- Initial structure generators ----------
static Config make_initial(int n1, int n2, int n3, int kind, double P_ext, std::mt19937_64 &rng) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::normal_distribution<double> G(0.0, 1.0);
    Config c;
    c.n = n1 + n2 + n3;
    c.type.reserve(c.n);
    for (int i = 0; i < n1; ++i) c.type.push_back(0);
    for (int i = 0; i < n2; ++i) c.type.push_back(1);
    for (int i = 0; i < n3; ++i) c.type.push_back(2);
    c.s.resize(2 * c.n);

    double rho_guess = std::clamp(1.0 + 0.08 * P_ext, 0.85, 1.7);
    double A = c.n / rho_guess;

    int mod = kind % 6;
    if (mod == 0) {
        // Random oblique cell + random coords
        double asp = std::exp(0.6 * (2 * U(rng) - 1));
        double ax = std::sqrt(A * asp);
        double by = A / ax;
        double bx = (U(rng) - 0.5) * ax;
        c.ax = ax; c.bx = bx; c.by = by;
        for (int i = 0; i < c.n; ++i) { c.s[2 * i] = U(rng); c.s[2 * i + 1] = U(rng); }
    } else if (mod == 1) {
        // Grid/square-like supercell (factorize n or ceil)
        int nx = std::max(1, (int)std::round(std::sqrt((double)c.n)));
        int ny = (c.n + nx - 1) / nx;
        // try exact divisor near sqrt(n)
        for (int d = nx; d >= 1; --d) {
            if (c.n % d == 0) { nx = d; ny = c.n / d; break; }
        }
        double a = std::sqrt(A / (nx * ny));
        c.ax = nx * a; c.by = ny * a; c.bx = 0.0;
        std::shuffle(c.type.begin(), c.type.end(), rng);
        for (int i = 0; i < c.n; ++i) {
            int ix = i % nx, iy = i / nx;
            c.s[2 * i] = (ix + 0.5 + 0.08 * G(rng)) / nx;
            c.s[2 * i + 1] = (iy + 0.5 + 0.08 * G(rng)) / ny;
        }
    } else if (mod == 2) {
        // Triangular / hexagonal lattice (possibly with vacancies if non-factor)
        int nx = std::max(1, (int)std::round(std::sqrt((double)c.n)));
        int ny = (c.n + nx - 1) / nx;
        for (int d = nx; d >= 1; --d) {
            if (c.n % d == 0) { nx = d; ny = c.n / d; break; }
        }
        double a = std::sqrt(A / (nx * ny * 0.8660254037844386));
        c.ax = nx * a; c.bx = 0.5 * ny * a; c.by = 0.8660254037844386 * ny * a;
        std::shuffle(c.type.begin(), c.type.end(), rng);
        for (int i = 0; i < c.n; ++i) {
            int ix = i % nx, iy = i / nx;
            c.s[2 * i] = (ix + 0.5 + 0.06 * G(rng)) / nx;
            c.s[2 * i + 1] = (iy + 0.5 + 0.06 * G(rng)) / ny;
        }
    } else if (mod == 3) {
        // Checkerboard / alternating sublattice (great for 1:2, 2:3, 1:3!)
        int nx = std::max(1, (int)std::round(std::sqrt((double)c.n)));
        int ny = (c.n + nx - 1) / nx;
        for (int d = nx; d >= 1; --d) {
            if (c.n % d == 0) { nx = d; ny = c.n / d; break; }
        }
        double a = std::sqrt(A / (nx * ny));
        c.ax = nx * a; c.by = ny * a; c.bx = 0.0;
        // Put minority species (type 1) on (ix+iy)%2 == 0 first, majority on odd
        std::vector<int> even_idx, odd_idx;
        for (int iy = 0; iy < ny; ++iy)
            for (int ix = 0; ix < nx; ++ix) {
                int idx = iy * nx + ix;
                if (idx >= c.n) break;
                if ((ix + iy) % 2 == 0) even_idx.push_back(idx);
                else odd_idx.push_back(idx);
            }
        std::shuffle(even_idx.begin(), even_idx.end(), rng);
        std::shuffle(odd_idx.begin(), odd_idx.end(), rng);
        std::vector<int> order = even_idx;
        order.insert(order.end(), odd_idx.begin(), odd_idx.end());
        // Assign types: 1 first (checkerboard), then 0 and 2 alternating
        std::vector<int> tassign(c.n, 0);
        int p = 0;
        for (int k = 0; k < n2; ++k) tassign[order[p++]] = 1;
        // Put remaining into remaining sites in order
        int r0 = n1, r2 = n3;
        while (p < c.n) {
            if (r0 > 0) { tassign[order[p++]] = 0; --r0; }
            if (p < c.n && r2 > 0) { tassign[order[p++]] = 2; --r2; }
        }
        c.type = tassign;
        for (int i = 0; i < c.n; ++i) {
            int ix = i % nx, iy = i / nx;
            c.s[2 * i] = (ix + 0.5 + 0.06 * G(rng)) / nx;
            c.s[2 * i + 1] = (iy + 0.5 + 0.06 * G(rng)) / ny;
        }
    } else if (mod == 4) {
        // Striped / segregated slab init (for large cells!)
        double asp = std::exp(0.8 * (2 * U(rng) - 1));
        double ax = std::sqrt(A * asp);
        double by = A / ax;
        c.ax = ax; c.by = by; c.bx = (U(rng) - 0.5) * 0.5 * ax;
        // Place species 0, 1, 2 in bands along x (or mixed 0+1 / 1+2 / 0+2)
        double frac0 = (double)n1 / c.n;
        double frac1 = (double)n2 / c.n;
        for (int i = 0; i < c.n; ++i) {
            double x;
            if (c.type[i] == 0) x = frac0 * U(rng);
            else if (c.type[i] == 1) x = frac0 + frac1 * U(rng);
            else x = frac0 + frac1 + (1.0 - frac0 - frac1) * U(rng);
            c.s[2 * i] = x;
            c.s[2 * i + 1] = U(rng);
        }
    } else if (mod == 5) {
        // Triangular lattice with 2-species placed on non-adjacent (sqrt(3)xsqrt(3) sublattice) sites first!
        int nx = std::max(1, (int)std::round(std::sqrt((double)c.n)));
        int ny = (c.n + nx - 1) / nx;
        for (int d = nx; d >= 1; --d) {
            if (c.n % d == 0) { nx = d; ny = c.n / d; break; }
        }
        double a = std::sqrt(A / (nx * ny * 0.8660254037844386));
        c.ax = nx * a; c.bx = 0.5 * ny * a; c.by = 0.8660254037844386 * ny * a;
        std::vector<int> sub[3];
        for (int iy = 0; iy < ny; ++iy)
            for (int ix = 0; ix < nx; ++ix) {
                int idx = iy * nx + ix;
                if (idx >= c.n) break;
                sub[(ix + 2 * iy) % 3].push_back(idx);
            }
        for (int k = 0; k < 3; ++k) std::shuffle(sub[k].begin(), sub[k].end(), rng);
        std::vector<int> order = sub[0];
        order.insert(order.end(), sub[1].begin(), sub[1].end());
        order.insert(order.end(), sub[2].begin(), sub[2].end());
        std::vector<int> tassign(c.n, 0);
        int p = 0;
        for (int k = 0; k < n2; ++k) tassign[order[p++]] = 1;
        // Alternate 0 and 2 on remaining sites!
        int r0 = n1, r2 = n3;
        while (p < c.n) {
            if (r0 > 0) { tassign[order[p++]] = 0; --r0; }
            if (p < c.n && r2 > 0) { tassign[order[p++]] = 2; --r2; }
        }
        c.type = tassign;
        for (int i = 0; i < c.n; ++i) {
            int ix = i % nx, iy = i / nx;
            c.s[2 * i] = (ix + 0.5 + 0.05 * G(rng)) / nx;
            c.s[2 * i + 1] = (iy + 0.5 + 0.05 * G(rng)) / ny;
        }
    }
    wrap_frac(c.s);
    gauss_reduce_strict(c);
    return c;
}

static void save_config_json(std::ostream &os, const Config &c, int n1, int n2, int n3,
                             double P_ext, const std::string &mode_name) {
    double A = c.ax * c.by;
    os << std::setprecision(15)
       << "{\"n\":" << c.n
       << ",\"comp\":[" << n1 << "," << n2 << "," << n3 << "]"
       << ",\"mode\":\"" << mode_name << "\""
       << ",\"P_ext\":" << P_ext
       << ",\"energy\":" << c.energy
       << ",\"e_per_n\":" << c.energy / c.n
       << ",\"enthalpy\":" << c.enthalpy
       << ",\"h_per_n\":" << c.enthalpy / c.n
       << ",\"area\":" << A
       << ",\"a_per_n\":" << A / c.n
       << ",\"rho\":" << c.n / A
       << ",\"cell\":[" << c.ax << "," << c.bx << "," << c.by << "]"
       << ",\"stress\":[" << c.stress[0] << "," << c.stress[1] << "," << c.stress[2] << "]"
       << ",\"P_int\":" << -0.5 * (c.stress[0] + c.stress[2])
       << ",\"types\":[";
    for (int i = 0; i < c.n; ++i) os << (i ? "," : "") << c.type[i];
    os << "],\"s\":[";
    for (int i = 0; i < 2 * c.n; ++i) os << (i ? "," : "") << c.s[i];
    os << "]}\n";
}

// Basin-hopping optimizer for a single (n1, n2, n3, mode, P_ext or A0)
static Config basin_hop(int n1, int n2, int n3, int mode, double P_ext, double A0,
                        int n_starts, int bh_steps, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::normal_distribution<double> G(0.0, 1.0);
    int n = n1 + n2 + n3;
    int n_types = (n1 > 0) + (n2 > 0) + (n3 > 0);

    Config best;
    best.enthalpy = 1e300;
    best.energy = 1e300;

    for (int st = 0; st < n_starts; ++st) {
        Config cur;
        if (mode == 2) {
            double L = std::sqrt(A0);
            cur.n = n;
            cur.ax = L; cur.bx = 0.0; cur.by = L;
            cur.type.clear();
            for (int i = 0; i < n1; ++i) cur.type.push_back(0);
            for (int i = 0; i < n2; ++i) cur.type.push_back(1);
            for (int i = 0; i < n3; ++i) cur.type.push_back(2);
            std::shuffle(cur.type.begin(), cur.type.end(), rng);
            cur.s.resize(2 * n);
            for (int i = 0; i < 2 * n; ++i) cur.s[i] = U(rng);
            soften_positions(cur, 150);
        } else {
            cur = make_initial(n1, n2, n3, st, P_ext, rng);
            if (mode == 1) {
                double sc = std::sqrt(A0 / (cur.ax * cur.by));
                cur.ax *= sc; cur.bx *= sc; cur.by *= sc;
            }
            soften_positions(cur, 80);
        }
        if (!lbfgs_minimize(cur, mode, P_ext, A0, 250, 1e-8)) continue;
        if (cur.enthalpy < best.enthalpy) best = cur;

        double T = 0.25; // in total enthalpy units? Scale with sqrt(n) or fixed per-move energy scale!
        // For local swaps/rattle, enthalpy changes are O(0.1..2.0) independent of n!
        double T_start = 0.35, T_end = 0.02;
        for (int bh = 0; bh < bh_steps; ++bh) {
            double frac = (bh_steps > 1) ? (double)bh / (bh_steps - 1) : 1.0;
            T = T_start * std::pow(T_end / T_start, frac);
            Config trial = cur;
            double mv = U(rng);
            if (n_types >= 2 && mv < 0.45) {
                // Swap 1 to 3 random pairs of different types
                int nsw = (U(rng) < 0.7) ? 1 : ((U(rng) < 0.8) ? 2 : 3);
                for (int k = 0; k < nsw; ++k) {
                    int a = rng() % n, b = rng() % n;
                    int tries = 0;
                    while (trial.type[a] == trial.type[b] && ++tries < 20) b = rng() % n;
                    std::swap(trial.type[a], trial.type[b]);
                }
                // Small rattle around swapped atoms
                for (int i = 0; i < 2 * n; ++i) trial.s[i] += 0.02 * G(rng) / std::sqrt((double)n);
            } else if (mode != 2 && mv < 0.65) {
                // Cell shape perturbation (+ slight rattle)
                double eta = (U(rng) - 0.5) * 0.35;
                double gam = (U(rng) - 0.5) * 0.5;
                double A = trial.ax * trial.by;
                if (mode == 0) A *= std::exp((U(rng) - 0.5) * 0.15);
                double sqA = std::sqrt(A);
                trial.ax = sqA * std::exp(eta);
                trial.by = sqA * std::exp(-eta);
                trial.bx = gam * trial.by + trial.bx * 0.5;
                gauss_reduce_strict(trial);
                for (int i = 0; i < 2 * n; ++i) trial.s[i] += 0.05 * G(rng) / std::max(1.0, trial.ax);
            } else if (mv < 0.85) {
                // Local rattle of a subset or all atoms
                double amp = 0.08 + 0.18 * U(rng);
                bool all = (U(rng) < 0.5) || n <= 6;
                for (int i = 0; i < n; ++i) {
                    if (all || U(rng) < 0.35) {
                        trial.s[2 * i] += amp * G(rng) / std::max(0.8, trial.ax);
                        trial.s[2 * i + 1] += amp * G(rng) / std::max(0.8, trial.by);
                    }
                }
            } else {
                // Big move: displace one particle randomly + optional swap
                int a = rng() % n;
                trial.s[2 * a] = U(rng);
                trial.s[2 * a + 1] = U(rng);
                if (n_types >= 2 && U(rng) < 0.5) {
                    int b = rng() % n;
                    if (trial.type[a] != trial.type[b]) std::swap(trial.type[a], trial.type[b]);
                }
            }
            wrap_frac(trial.s);
            soften_positions(trial, 40);
            if (!lbfgs_minimize(trial, mode, P_ext, A0, 200, 1e-7)) continue;

            double dH = trial.enthalpy - cur.enthalpy;
            if (dH < 0.0 || U(rng) < std::exp(-dH / T)) {
                cur = trial;
            }
            if (trial.enthalpy < best.enthalpy - 1e-12) {
                // Tight polish on new global best
                Config pol = trial;
                if (lbfgs_minimize(pol, mode, P_ext, A0, 1000, 1e-12) && pol.enthalpy < best.enthalpy) {
                    best = pol;
                }
            }
        }
    }
    if (best.n > 0) {
        lbfgs_minimize(best, mode, P_ext, A0, 1500, 1e-13);
    }
    return best;
}

// ---------- Usage ----------
// ./ka2d_search selftest
// ./ka2d_search batch <jobs_file> <out_jsonl>
//   Each line of jobs_file: mode(P|A|SQ) n1 n2 n3 param(P or rho) n_starts bh_steps seed
// ./ka2d_search polish <in_jsonl> <out_jsonl>   (optional)
// ./ka2d_search relax_p <in_jsonl> <out_jsonl> <P1,P2,...>  (re-relax seeds across pressures!)
int main(int argc, char **argv) {
    if (argc < 2) {
        std::cerr << "Usage: ka2d_search selftest | batch <jobs> <out> | eos <in_jsonl> <out_jsonl> <P_list>\n";
        return 1;
    }
    std::string cmd = argv[1];
    if (cmd == "selftest") {
        return run_selftest();
    } else if (cmd == "batch") {
        if (argc < 4) return 1;
        std::ifstream fin(argv[2]);
        std::ofstream fout(argv[3]);
        if (!fin || !fout) { std::cerr << "file open error\n"; return 1; }
        std::string line;
        int done = 0;
        while (std::getline(fin, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line);
            std::string mstr;
            int n1, n2, n3, n_starts, bh_steps;
            double param;
            uint64_t seed;
            if (!(iss >> mstr >> n1 >> n2 >> n3 >> param >> n_starts >> bh_steps >> seed)) continue;
            int mode = (mstr == "P") ? 0 : ((mstr == "A") ? 1 : 2);
            double P_ext = (mode == 0) ? param : 0.0;
            double A0 = (mode != 0) ? ((n1 + n2 + n3) / param) : 0.0;
            Config best = basin_hop(n1, n2, n3, mode, P_ext, A0, n_starts, bh_steps, seed);
            if (best.n > 0) {
                save_config_json(fout, best, n1, n2, n3, P_ext, mstr);
                fout.flush();
            }
            ++done;
        }
        std::cerr << "batch done: " << done << " jobs\n";
        return 0;
    } else if (cmd == "eos") {
        // Parse minimal JSONL produced by save_config_json and relax at each P in comma-separated list
        if (argc < 5) return 1;
        std::vector<double> Ps;
        {
            std::stringstream ss(argv[4]);
            std::string tok;
            while (std::getline(ss, tok, ',')) if (!tok.empty()) Ps.push_back(std::stod(tok));
        }
        std::ifstream fin(argv[2]);
        std::ofstream fout(argv[3]);
        std::string line;
        auto parse_nums = [](const std::string &s, const std::string &key) -> std::vector<double> {
            std::vector<double> out;
            auto pos = s.find("\"" + key + "\":[");
            if (pos == std::string::npos) return out;
            pos += key.size() + 4;
            auto end = s.find(']', pos);
            std::stringstream ss(s.substr(pos, end - pos));
            std::string tok;
            while (std::getline(ss, tok, ',')) if (!tok.empty()) out.push_back(std::stod(tok));
            return out;
        };
        while (std::getline(fin, line)) {
            if (line.empty()) continue;
            auto comp = parse_nums(line, "comp");
            auto cell = parse_nums(line, "cell");
            auto types = parse_nums(line, "types");
            auto coords = parse_nums(line, "s");
            if (comp.size() != 3 || cell.size() != 3 || coords.size() != 2 * types.size()) continue;
            Config base;
            base.n = (int)types.size();
            base.ax = cell[0]; base.bx = cell[1]; base.by = cell[2];
            for (double t : types) base.type.push_back((int)std::llround(t));
            base.s = coords;
            int n1 = (int)std::llround(comp[0]), n2 = (int)std::llround(comp[1]), n3 = (int)std::llround(comp[2]);
            for (double P : Ps) {
                Config c = base;
                if (lbfgs_minimize(c, 0, P, 0.0, 500, 1e-13)) {
                    save_config_json(fout, c, n1, n2, n3, P, "EOS");
                }
            }
        }
        return 0;
    }
    return 1;
}
