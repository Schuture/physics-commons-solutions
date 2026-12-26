// Semigrand-canonical pricing oracle (column generation) for 2D ternary KA (PC-001347).
// Minimizes Omega = E(s, H) + P* * A - sum_i mu_{type[i]} over positions, cell H, AND species assignments!
// Strictly single-threaded (OMP_NUM_THREADS=1).
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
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
static constexpr double MAX_RCUT = 2.5;

struct Config {
    int n = 0;
    std::vector<int> type;
    std::vector<double> s;
    double ax = 1.0, bx = 0.0, by = 1.0;
    double energy = 0.0;
    double enthalpy = 0.0;
    double omega = 0.0;
    double stress[3] = {0, 0, 0};
};

static void wrap_frac(std::vector<double> &s) {
    for (double &v : s) {
        v -= std::floor(v);
        if (v >= 1.0) v -= 1.0;
    }
}

static void gauss_reduce_strict(Config &cfg) {
    double ux = cfg.ax, uy = 0.0, vx = cfg.bx, vy = cfg.by;
    if (ux * vy - uy * vx < 0) {
        vx = -vx; vy = -vy;
        for (int i = 0; i < cfg.n; ++i) {
            double ns = -cfg.s[2 * i + 1];
            cfg.s[2 * i + 1] = ns - std::floor(ns);
        }
    }
    long long m00 = 1, m01 = 0, m10 = 0, m11 = 1;
    for (int it = 0; it < 60; ++it) {
        double uu = ux * ux + uy * uy;
        double vv = vx * vx + vy * vy;
        if (vv < uu * (1.0 - 1e-12)) {
            double tx = ux, ty = uy;
            ux = vx; uy = vy; vx = -tx; vy = -ty;
            long long t0 = m00, t1 = m10;
            m00 = m01; m10 = m11; m01 = -t0; m11 = -t1;
            uu = vv;
        }
        double uv = ux * vx + uy * vy;
        long long q = std::llround(uv / uu);
        if (q == 0) break;
        vx -= (double)q * ux; vy -= (double)q * uy;
        m01 -= q * m00; m11 -= q * m10;
    }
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
        ns0 -= std::floor(ns0); ns1 -= std::floor(ns1);
        if (ns0 >= 1.0) ns0 -= 1.0; if (ns1 >= 1.0) ns1 -= 1.0;
        cfg.s[2 * i] = ns0; cfg.s[2 * i + 1] = ns1;
    }
    cfg.ax = ax; cfg.bx = bx; cfg.by = by;
}

static bool eval_all(const Config &cfg, double P_ext, bool need_grad, bool need_cell,
                     double &E, std::vector<double> *gs, double gH[3],
                     double stress_out[3], double min_r_cap = 0.0) {
    const int n = cfg.n;
    const double ax = cfg.ax, bx = cfg.bx, by = cfg.by;
    const double A = ax * by;
    if (ax <= 1e-6 || by <= 1e-6 || A <= 1e-8) return false;
    int n2max = (int)std::floor(MAX_RCUT / by + 0.5) + 1;
    double h1 = A / std::hypot(bx, by);
    int n1max_global = (int)std::floor(MAX_RCUT / h1 + 0.5) + 1;
    if (n2max > 25 || n1max_global > 25) return false;

    std::vector<double> sx(n), sy(n);
    for (int i = 0; i < n; ++i) {
        sx[i] = cfg.s[2 * i] - std::floor(cfg.s[2 * i]);
        sy[i] = cfg.s[2 * i + 1] - std::floor(cfg.s[2 * i + 1]);
    }
    E = 0.0;
    if (need_grad && gs) gs->assign(2 * n, 0.0);
    double g00 = 0, g01 = 0, g11 = 0, sxx = 0, sxy = 0, syy = 0;

    double rcut2_tab[3][3], invsig2_tab[3][3], feps_tab[3][3], feps_is2_tab[3][3];
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) {
            double sg = SIG[a][b], rc = RCUT_FAC * sg;
            rcut2_tab[a][b] = rc * rc;
            invsig2_tab[a][b] = 1.0 / (sg * sg);
            feps_tab[a][b] = 4.0 * EPS[a][b];
            feps_is2_tab[a][b] = 4.0 * EPS[a][b] / (sg * sg);
        }

    struct Shift { int n1, n2; double tx, ty; };
    std::vector<Shift> shifts_half, shifts_pair;
    int n1_bound = (int)std::ceil((MAX_RCUT + (n2max + 0.5) * std::abs(bx)) / ax + 0.5);
    double hx = 0.5 * (ax + std::abs(bx));
    for (int n2 = -n2max; n2 <= n2max; ++n2) {
        double ymin = std::max(0.0, (std::abs((double)n2) - 0.5) * by);
        if (ymin >= MAX_RCUT) continue;
        for (int n1 = -n1_bound; n1 <= n1_bound; ++n1) {
            double tx = n1 * ax + n2 * bx, ty = n2 * by;
            if ((n2 > 0 || (n2 == 0 && n1 > 0)) && tx * tx + ty * ty < MAX_RCUT * MAX_RCUT)
                shifts_half.push_back({n1, n2, tx, ty});
            double xmin = std::max(0.0, std::abs(tx) - hx);
            if (xmin * xmin + ymin * ymin < MAX_RCUT * MAX_RCUT)
                shifts_pair.push_back({n1, n2, tx, ty});
        }
    }
    double rcap2 = min_r_cap * min_r_cap;

    for (int i = 0; i < n; ++i) {
        int ti = cfg.type[i];
        double rc2 = rcut2_tab[ti][ti], is2 = invsig2_tab[ti][ti], fe = feps_tab[ti][ti], fe_is2 = feps_is2_tab[ti][ti];
        for (const auto &sh : shifts_half) {
            double r2 = sh.tx * sh.tx + sh.ty * sh.ty;
            if (r2 >= rc2) continue;
            if (r2 < 1e-10 || (min_r_cap > 0 && r2 < rcap2)) return false;
            double x2 = r2 * is2, ix2 = 1.0 / x2, ix6 = ix2 * ix2 * ix2, ix12 = ix6 * ix6;
            E += fe * (ix12 - ix6 + C0 + C2 * x2 + C4 * x2 * x2);
            if (need_cell || stress_out) {
                double w = fe_is2 * (-12.0 * ix12 * ix2 + 6.0 * ix6 * ix2 + 2.0 * C2 + 4.0 * C4 * x2);
                g00 += w * sh.tx * sh.n1; g01 += w * sh.tx * sh.n2; g11 += w * sh.ty * sh.n2;
                sxx += w * sh.tx * sh.tx; sxy += w * sh.tx * sh.ty; syy += w * sh.ty * sh.ty;
            }
        }
    }
    for (int i = 0; i < n; ++i) {
        int ti = cfg.type[i];
        double sxi = sx[i], syi = sy[i];
        for (int j = i + 1; j < n; ++j) {
            int tj = cfg.type[j];
            double rc2 = rcut2_tab[ti][tj], is2 = invsig2_tab[ti][tj], fe = feps_tab[ti][tj], fe_is2 = feps_is2_tab[ti][tj];
            double ds0 = sx[j] - sxi; ds0 -= std::round(ds0);
            double ds1 = sy[j] - syi; ds1 -= std::round(ds1);
            double d0x = ds0 * ax + ds1 * bx, d0y = ds1 * by;
            for (const auto &sh : shifts_pair) {
                double dx = d0x + sh.tx, dy = d0y + sh.ty;
                double r2 = dx * dx + dy * dy;
                if (r2 >= rc2) continue;
                if (r2 < 1e-10 || (min_r_cap > 0 && r2 < rcap2)) return false;
                double x2 = r2 * is2, ix2 = 1.0 / x2, ix6 = ix2 * ix2 * ix2, ix12 = ix6 * ix6;
                E += fe * (ix12 - ix6 + C0 + C2 * x2 + C4 * x2 * x2);
                if (need_grad || need_cell || stress_out) {
                    double w = fe_is2 * (-12.0 * ix12 * ix2 + 6.0 * ix6 * ix2 + 2.0 * C2 + 4.0 * C4 * x2);
                    double fx = w * dx, fy = w * dy;
                    if (need_grad && gs) {
                        double gs0 = ax * fx, gs1 = bx * fx + by * fy;
                        (*gs)[2 * j] += gs0; (*gs)[2 * j + 1] += gs1;
                        (*gs)[2 * i] -= gs0; (*gs)[2 * i + 1] -= gs1;
                    }
                    if (need_cell || stress_out) {
                        double ts0 = ds0 + sh.n1, ts1 = ds1 + sh.n2;
                        g00 += fx * ts0; g01 += fx * ts1; g11 += fy * ts1;
                        sxx += fx * dx; sxy += fx * dy; syy += fy * dy;
                    }
                }
            }
        }
    }
    if (need_cell && gH) { gH[0] = g00 + P_ext * by; gH[1] = g01; gH[2] = g11 + P_ext * ax; }
    if (stress_out) { stress_out[0] = sxx / A; stress_out[1] = sxy / A; stress_out[2] = syy / A; }
    return std::isfinite(E);
}

static void soften_positions(Config &cfg, int max_steps = 80) {
    const int n = cfg.n;
    const double ax = cfg.ax, bx = cfg.bx, by = cfg.by;
    int n2max = std::min(8, (int)std::floor(1.3 / by + 0.5) + 1);
    int n1max = std::min(8, (int)std::floor((1.3 + (n2max + 0.5) * std::abs(bx)) / ax + 0.5));
    for (int st = 0; st < max_steps; ++st) {
        std::vector<double> fx(n, 0.0), fy(n, 0.0);
        bool overlap = false;
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                double dmin = 0.78 * SIG[cfg.type[i]][cfg.type[j]];
                double ds0 = cfg.s[2 * j] - cfg.s[2 * i]; ds0 -= std::round(ds0);
                double ds1 = cfg.s[2 * j + 1] - cfg.s[2 * i + 1]; ds1 -= std::round(ds1);
                for (int n2 = -n2max; n2 <= n2max; ++n2) {
                    double dy = (ds1 + n2) * by;
                    if (std::abs(dy) >= dmin) continue;
                    for (int n1 = -n1max; n1 <= n1max; ++n1) {
                        double dx = (ds0 + n1) * ax + (ds1 + n2) * bx;
                        double r2 = dx * dx + dy * dy;
                        if (r2 >= dmin * dmin) continue;
                        overlap = true;
                        double r = std::sqrt(r2 + 1e-8), push = 0.25 * (dmin - r);
                        double ux = (r > 1e-5) ? dx / r : 1.0, uy = (r > 1e-5) ? dy / r : 0.0;
                        fx[j] += push * ux; fy[j] += push * uy; fx[i] -= push * ux; fy[i] -= push * uy;
                    }
                }
            }
        }
        if (!overlap) break;
        for (int i = 0; i < n; ++i) {
            double norm = std::hypot(fx[i], fy[i]);
            if (norm > 0.15) { fx[i] *= 0.15 / norm; fy[i] *= 0.15 / norm; }
            double ds1 = fy[i] / by, ds0 = (fx[i] - ds1 * bx) / ax;
            cfg.s[2 * i] += ds0; cfg.s[2 * i + 1] += ds1;
        }
        wrap_frac(cfg.s);
    }
}

static bool lbfgs_P(Config &cfg, double P_ext, const double mu[3], int max_iter = 400, double gtol = 1e-9) {
    const int n = cfg.n, dim = 2 * n + 3, m = 10;
    auto pack = [&](const Config &c, std::vector<double> &x) {
        x.resize(dim);
        for (int i = 0; i < 2 * n; ++i) x[i] = c.s[i];
        x[2 * n] = c.ax; x[2 * n + 1] = c.bx; x[2 * n + 2] = c.by;
    };
    auto unpack = [&](const std::vector<double> &x, Config &c) {
        for (int i = 0; i < 2 * n; ++i) c.s[i] = x[i];
        c.ax = x[2 * n]; c.bx = x[2 * n + 1]; c.by = x[2 * n + 2];
    };
    auto eval_vec = [&](const std::vector<double> &x, double &f, std::vector<double> &g, Config &tmp) -> bool {
        unpack(x, tmp);
        if (tmp.ax < 0.3 || tmp.by < 0.3 || tmp.ax > 100.0 || tmp.by > 100.0) return false;
        if (std::abs(tmp.bx) > 3.0 * tmp.ax + 5.0) return false;
        std::vector<double> gs; double gH[3], st[3], E;
        if (!eval_all(tmp, P_ext, true, true, E, &gs, gH, st, 0.35)) return false;
        f = E + P_ext * tmp.ax * tmp.by;
        g.resize(dim);
        for (int i = 0; i < 2 * n; ++i) g[i] = gs[i];
        g[2 * n] = gH[0]; g[2 * n + 1] = gH[1]; g[2 * n + 2] = gH[2];
        for (double v : g) if (!std::isfinite(v)) return false;
        tmp.energy = E; tmp.enthalpy = f;
        tmp.stress[0] = st[0]; tmp.stress[1] = st[1]; tmp.stress[2] = st[2];
        return true;
    };
    gauss_reduce_strict(cfg); wrap_frac(cfg.s);
    std::vector<double> x, g, xn, gn, d(dim); Config tmp = cfg;
    pack(cfg, x); double f = 0;
    if (!eval_vec(x, f, g, tmp)) { soften_positions(cfg, 120); pack(cfg, x); if (!eval_vec(x, f, g, tmp)) return false; }
    std::vector<std::vector<double>> S(m), Y(m); std::vector<double> rv(m, 0), al(m, 0);
    int head = 0, hist = 0;
    for (int it = 0; it < max_iter; ++it) {
        double gmax = 0; for (double v : g) gmax = std::max(gmax, std::abs(v));
        if (gmax < gtol) break;
        if (it > 0 && it % 25 == 0) {
            Config cur = cfg; unpack(x, cur);
            double oa = cur.ax, ob = cur.bx, oc = cur.by; gauss_reduce_strict(cur);
            if (std::abs(cur.ax - oa) > 1e-6 || std::abs(cur.bx - ob) > 1e-6 || std::abs(cur.by - oc) > 1e-6) {
                pack(cur, x); eval_vec(x, f, g, tmp); hist = head = 0;
            }
        }
        std::vector<double> q = g;
        for (int k = 0; k < hist; ++k) {
            int idx = (head - 1 - k + m) % m; double dot = 0;
            for (int i = 0; i < dim; ++i) dot += S[idx][i] * q[i];
            al[idx] = rv[idx] * dot; for (int i = 0; i < dim; ++i) q[i] -= al[idx] * Y[idx][i];
        }
        double gh = 0.005;
        if (hist > 0) {
            int last = (head - 1 + m) % m; double sy = 0, yy = 0;
            for (int i = 0; i < dim; ++i) { sy += S[last][i] * Y[last][i]; yy += Y[last][i] * Y[last][i]; }
            if (yy > 1e-24 && sy > 0) gh = sy / yy;
        }
        for (int i = 0; i < dim; ++i) d[i] = -gh * q[i];
        for (int k = hist - 1; k >= 0; --k) {
            int idx = (head - 1 - k + m) % m; double dot = 0;
            for (int i = 0; i < dim; ++i) dot += Y[idx][i] * d[i];
            double bt = rv[idx] * dot; for (int i = 0; i < dim; ++i) d[i] += S[idx][i] * (al[idx] - bt);
        }
        double dg = 0; for (int i = 0; i < dim; ++i) dg += d[i] * g[i];
        if (dg >= 0 || !std::isfinite(dg)) {
            hist = head = 0; double g2 = 0; for (double v : g) g2 += v * v;
            double sc = std::min(0.01, 0.05 / (std::sqrt(g2) + 1.0));
            for (int i = 0; i < dim; ++i) d[i] = -sc * g[i];
            dg = 0; for (int i = 0; i < dim; ++i) dg += d[i] * g[i];
        }
        double ds = 0, dc = 0;
        for (int i = 0; i < 2 * n; ++i) ds = std::max(ds, std::abs(d[i]));
        for (int i = 2 * n; i < dim; ++i) dc = std::max(dc, std::abs(d[i]));
        double step = 1.0, mds = 0.15 / std::max(1.0, std::min(tmp.ax, tmp.by));
        if (step * ds > mds) step = mds / ds;
        if (step * dc > 0.25) step = std::min(step, 0.25 / dc);
        bool ok = false; double fn = 0; xn.resize(dim);
        for (int ls = 0; ls < 30; ++ls) {
            for (int i = 0; i < dim; ++i) xn[i] = x[i] + step * d[i];
            if (eval_vec(xn, fn, gn, tmp) && fn <= f + 1e-4 * step * dg) { ok = true; break; }
            step *= 0.5;
        }
        if (!ok) { if (hist > 0) { hist = head = 0; continue; } break; }
        std::vector<double> sk(dim), yk(dim); double sy = 0;
        for (int i = 0; i < dim; ++i) { sk[i] = xn[i] - x[i]; yk[i] = gn[i] - g[i]; sy += sk[i] * yk[i]; }
        if (sy > 1e-18) { S[head] = std::move(sk); Y[head] = std::move(yk); rv[head] = 1.0 / sy; head = (head + 1) % m; if (hist < m) ++hist; }
        x.swap(xn); g.swap(gn); f = fn;
    }
    unpack(x, cfg); gauss_reduce_strict(cfg);
    double E, st[3], gH[3];
    if (!eval_all(cfg, P_ext, false, false, E, nullptr, gH, st)) return false;
    cfg.energy = E; cfg.enthalpy = E + P_ext * cfg.ax * cfg.by;
    cfg.stress[0] = st[0]; cfg.stress[1] = st[1]; cfg.stress[2] = st[2];
    double musum = 0; for (int t : cfg.type) musum += mu[t];
    cfg.omega = (cfg.enthalpy - musum) / n;
    return true;
}

static void save_rec(std::ostream &os, const Config &c, double P_ext, const std::string &tag) {
    int cnt[3] = {0, 0, 0}; for (int t : c.type) ++cnt[t];
    double A = c.ax * c.by;
    os << std::setprecision(15)
       << "{\"n\":" << c.n << ",\"comp\":[" << cnt[0] << "," << cnt[1] << "," << cnt[2] << "]"
       << ",\"mode\":\"" << tag << "\",\"P_ext\":" << P_ext
       << ",\"energy\":" << c.energy << ",\"e_per_n\":" << c.energy / c.n
       << ",\"enthalpy\":" << c.enthalpy << ",\"h_per_n\":" << c.enthalpy / c.n
       << ",\"omega_per_n\":" << c.omega
       << ",\"area\":" << A << ",\"a_per_n\":" << A / c.n << ",\"rho\":" << c.n / A
       << ",\"cell\":[" << c.ax << "," << c.bx << "," << c.by << "]"
       << ",\"stress\":[" << c.stress[0] << "," << c.stress[1] << "," << c.stress[2] << "]"
       << ",\"P_int\":" << -0.5 * (c.stress[0] + c.stress[2])
       << ",\"types\":[";
    for (int i = 0; i < c.n; ++i) os << (i ? "," : "") << c.type[i];
    os << "],\"s\":[";
    for (int i = 0; i < 2 * c.n; ++i) os << (i ? "," : "") << c.s[i];
    os << "]}\n";
}

// Usage: ./ka2d_pricing <P_star> <mu1> <mu2> <mu3> <N_list_csv> <starts_per_N> <bh_steps> <seed> <out_jsonl>
int main(int argc, char **argv) {
    if (argc < 10) return 1;
    double P_star = std::stod(argv[1]);
    double mu[3] = {std::stod(argv[2]), std::stod(argv[3]), std::stod(argv[4])};
    std::vector<int> Ns;
    { std::stringstream ss(argv[5]); std::string tok; while (std::getline(ss, tok, ',')) if (!tok.empty()) Ns.push_back(std::stoi(tok)); }
    int n_starts = std::stoi(argv[6]);
    int bh_steps = std::stoi(argv[7]);
    uint64_t seed = std::stoull(argv[8]);
    std::ofstream fout(argv[9]);
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::normal_distribution<double> G(0.0, 1.0);

    for (int n : Ns) {
        std::vector<Config> saved;
        double best_om = 1e300;
        for (int st = 0; st < n_starts; ++st) {
            Config cur; cur.n = n; cur.type.resize(n); cur.s.resize(2 * n);
            double A = n / 1.22;
            // Alternate random oblique, square grid, triangular, and pentagonal-like aspect
            int mod = st % 3;
            if (mod == 0) {
                double asp = std::exp(0.6 * (2 * U(rng) - 1));
                cur.ax = std::sqrt(A * asp); cur.by = A / cur.ax; cur.bx = (U(rng) - 0.5) * cur.ax;
                for (int i = 0; i < 2 * n; ++i) cur.s[i] = U(rng);
            } else if (mod == 1) {
                int nx = std::max(1, (int)std::round(std::sqrt((double)n)));
                for (int d = nx; d >= 1; --d) if (n % d == 0) { nx = d; break; }
                int ny = (n + nx - 1) / nx;
                double a = std::sqrt(A / (nx * ny));
                cur.ax = nx * a; cur.by = ny * a; cur.bx = (U(rng) - 0.5) * 0.4 * a;
                for (int i = 0; i < n; ++i) {
                    cur.s[2 * i] = ((i % nx) + 0.5 + 0.08 * G(rng)) / nx;
                    cur.s[2 * i + 1] = ((i / nx) + 0.5 + 0.08 * G(rng)) / ny;
                }
            } else {
                int nx = std::max(1, (int)std::round(std::sqrt((double)n)));
                for (int d = nx; d >= 1; --d) if (n % d == 0) { nx = d; break; }
                int ny = (n + nx - 1) / nx;
                double a = std::sqrt(A / (nx * ny * 0.8660254037844386));
                cur.ax = nx * a; cur.bx = 0.5 * ny * a; cur.by = 0.8660254037844386 * ny * a;
                for (int i = 0; i < n; ++i) {
                    cur.s[2 * i] = ((i % nx) + 0.5 + 0.08 * G(rng)) / nx;
                    cur.s[2 * i + 1] = ((i / nx) + 0.5 + 0.08 * G(rng)) / ny;
                }
            }
            for (int i = 0; i < n; ++i) cur.type[i] = (int)(rng() % 3);
            soften_positions(cur, 100);
            if (!lbfgs_P(cur, P_star, mu, 250, 1e-8)) continue;
            if (cur.omega < best_om - 1e-4) {
                best_om = cur.omega;
                save_rec(fout, cur, P_star, "GC"); fout.flush();
            }

            double T0 = 0.06, T1 = 0.004; // in omega per particle * n => scale T by n!
            for (int bh = 0; bh < bh_steps; ++bh) {
                double frac = (bh_steps > 1) ? (double)bh / (bh_steps - 1) : 1.0;
                double Ttot = n * T0 * std::pow(T1 / T0, frac);
                Config tr = cur;
                double mv = U(rng);
                if (mv < 0.38) {
                    // IDENTITY MUTATION (semigrand canonical!): flip 1 or 2 atoms to another species!
                    int nm = (U(rng) < 0.75) ? 1 : 2;
                    for (int k = 0; k < nm; ++k) {
                        int a = rng() % n;
                        tr.type[a] = (tr.type[a] + 1 + (rng() % 2)) % 3;
                    }
                    for (int i = 0; i < 2 * n; ++i) tr.s[i] += 0.02 * G(rng) / std::sqrt((double)n);
                } else if (mv < 0.62) {
                    // Swap two different species
                    int a = rng() % n, b = rng() % n;
                    std::swap(tr.type[a], tr.type[b]);
                    for (int i = 0; i < 2 * n; ++i) tr.s[i] += 0.02 * G(rng) / std::sqrt((double)n);
                } else if (mv < 0.80) {
                    // Cell shear + aspect + rattle
                    double A2 = tr.ax * tr.by * std::exp((U(rng) - 0.5) * 0.14);
                    double eta = (U(rng) - 0.5) * 0.32;
                    double gam = (U(rng) - 0.5) * 0.45;
                    double sqA = std::sqrt(A2);
                    tr.ax = sqA * std::exp(eta); tr.by = sqA * std::exp(-eta);
                    tr.bx = gam * tr.by + 0.5 * tr.bx;
                    gauss_reduce_strict(tr);
                    for (int i = 0; i < 2 * n; ++i) tr.s[i] += 0.04 * G(rng) / std::max(1.0, tr.ax);
                } else {
                    // Rattle / relocate
                    double amp = 0.08 + 0.16 * U(rng);
                    for (int i = 0; i < n; ++i) {
                        if (U(rng) < 0.45) {
                            tr.s[2 * i] += amp * G(rng) / std::max(0.8, tr.ax);
                            tr.s[2 * i + 1] += amp * G(rng) / std::max(0.8, tr.by);
                        }
                    }
                }
                wrap_frac(tr.s);
                soften_positions(tr, 40);
                if (!lbfgs_P(tr, P_star, mu, 200, 1e-7)) continue;
                double dO = (tr.omega - cur.omega) * n;
                if (dO < 0 || U(rng) < std::exp(-dO / Ttot)) cur = tr;
                // Save ANY negative-reduced-cost (or near-zero < +0.015) distinct crystal!
                if (tr.omega < 0.012) {
                    bool dup = false;
                    int cnt[3] = {0, 0, 0}; for (int t : tr.type) ++cnt[t];
                    for (const auto &sc : saved) {
                        int scnt[3] = {0, 0, 0}; for (int t : sc.type) ++scnt[t];
                        if (scnt[0]==cnt[0] && scnt[1]==cnt[1] && scnt[2]==cnt[2] && std::abs(sc.omega - tr.omega) < 2e-4) {
                            dup = true; break;
                        }
                    }
                    if (!dup) {
                        Config pol = tr;
                        lbfgs_P(pol, P_star, mu, 1000, 1e-12);
                        saved.push_back(pol);
                        save_rec(fout, pol, P_star, "GC"); fout.flush();
                        if (pol.omega < best_om) best_om = pol.omega;
                    }
                }
            }
        }
        std::cerr << "N=" << n << " best_omega=" << best_om << " saved=" << saved.size() << "\n";
    }
    return 0;
}
