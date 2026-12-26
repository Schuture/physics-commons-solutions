// Fast single-threaded 2D ternary KA (5:3:3) Swap-MC + Parallel Tempering + L-BFGS quench
// to independently verify arXiv:2507.03590 amorphous ground-state energies at N=44,55,66,77.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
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

struct Box {
    int n;
    double L;
    std::vector<int> type;
    std::vector<double> x, y;
    double E;

    inline double pair_V(int ti, int tj, double dx, double dy) const {
        dx -= L * std::round(dx / L);
        dy -= L * std::round(dy / L);
        double r2 = dx * dx + dy * dy;
        double sg = SIG[ti][tj];
        double rc = 2.5 * sg;
        if (r2 >= rc * rc) return 0.0;
        double x2 = r2 / (sg * sg);
        double ix2 = 1.0 / x2;
        double ix6 = ix2 * ix2 * ix2;
        double ix12 = ix6 * ix6;
        return 4.0 * EPS[ti][tj] * (ix12 - ix6 + C0 + C2 * x2 + C4 * x2 * x2);
    }

    double full_energy() const {
        double tot = 0.0;
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                tot += pair_V(type[i], type[j], x[j] - x[i], y[j] - y[i]);
        return tot;
    }

    double particle_energy(int i) const {
        double e = 0.0;
        int ti = type[i];
        double xi = x[i], yi = y[i];
        for (int j = 0; j < n; ++j) {
            if (j == i) continue;
            e += pair_V(ti, type[j], x[j] - xi, y[j] - yi);
        }
        return e;
    }

    double swap_dE(int i, int j) const {
        int ti = type[i], tj = type[j];
        if (ti == tj) return 0.0;
        double xi = x[i], yi = y[i], xj = x[j], yj = y[j];
        double dE = 0.0;
        for (int k = 0; k < n; ++k) {
            if (k == i || k == j) continue;
            int tk = type[k];
            double xk = x[k], yk = y[k];
            dE += pair_V(tj, tk, xk - xi, yk - yi) - pair_V(ti, tk, xk - xi, yk - yi);
            dE += pair_V(ti, tk, xk - xj, yk - yj) - pair_V(tj, tk, xk - xj, yk - yj);
        }
        return dE;
    }

    // Fast L-BFGS quench (fixed square box L > 5.0 -> exact minimum image!)
    double quench(std::vector<double> &qx, std::vector<double> &qy, int max_iter = 400, double gtol = 1e-10) const {
        qx = x; qy = y;
        const int dim = 2 * n, m = 10;
        auto fg = [&](const std::vector<double> &px, const std::vector<double> &py, std::vector<double> &g) -> double {
            double tot = 0.0;
            g.assign(dim, 0.0);
            for (int i = 0; i < n; ++i) {
                int ti = type[i];
                for (int j = i + 1; j < n; ++j) {
                    int tj = type[j];
                    double dx = px[j] - px[i]; dx -= L * std::round(dx / L);
                    double dy = py[j] - py[i]; dy -= L * std::round(dy / L);
                    double r2 = dx * dx + dy * dy;
                    double sg = SIG[ti][tj], rc = 2.5 * sg;
                    if (r2 >= rc * rc) continue;
                    double is2 = 1.0 / (sg * sg);
                    double x2 = r2 * is2;
                    double ix2 = 1.0 / x2;
                    double ix6 = ix2 * ix2 * ix2;
                    double ix12 = ix6 * ix6;
                    double fe = 4.0 * EPS[ti][tj];
                    tot += fe * (ix12 - ix6 + C0 + C2 * x2 + C4 * x2 * x2);
                    double w = fe * is2 * (-12.0 * ix12 * ix2 + 6.0 * ix6 * ix2 + 2.0 * C2 + 4.0 * C4 * x2);
                    double fx = w * dx, fy = w * dy;
                    g[2 * j] += fx; g[2 * j + 1] += fy;
                    g[2 * i] -= fx; g[2 * i + 1] -= fy;
                }
            }
            return tot;
        };
        std::vector<double> g, gn, nx(n), ny(n), d(dim);
        double f = fg(qx, qy, g);
        std::vector<std::vector<double>> S(m), Y(m);
        std::vector<double> rv(m, 0.0), al(m, 0.0);
        int head = 0, hist = 0;
        for (int it = 0; it < max_iter; ++it) {
            double gmax = 0.0;
            for (double v : g) gmax = std::max(gmax, std::abs(v));
            if (gmax < gtol) break;
            std::vector<double> q = g;
            for (int k = 0; k < hist; ++k) {
                int idx = (head - 1 - k + m) % m;
                double dot = 0.0;
                for (int i = 0; i < dim; ++i) dot += S[idx][i] * q[i];
                al[idx] = rv[idx] * dot;
                for (int i = 0; i < dim; ++i) q[i] -= al[idx] * Y[idx][i];
            }
            double gh = 0.005;
            if (hist > 0) {
                int last = (head - 1 + m) % m;
                double sy = 0, yy = 0;
                for (int i = 0; i < dim; ++i) { sy += S[last][i] * Y[last][i]; yy += Y[last][i] * Y[last][i]; }
                if (yy > 1e-24 && sy > 0) gh = sy / yy;
            }
            for (int i = 0; i < dim; ++i) d[i] = -gh * q[i];
            for (int k = hist - 1; k >= 0; --k) {
                int idx = (head - 1 - k + m) % m;
                double dot = 0.0;
                for (int i = 0; i < dim; ++i) dot += Y[idx][i] * d[i];
                double bt = rv[idx] * dot;
                for (int i = 0; i < dim; ++i) d[i] += S[idx][i] * (al[idx] - bt);
            }
            double dg = 0.0, dmax = 0.0;
            for (int i = 0; i < dim; ++i) { dg += d[i] * g[i]; dmax = std::max(dmax, std::abs(d[i])); }
            if (dg >= 0 || !std::isfinite(dg)) {
                hist = head = 0;
                double gn2 = 0.0; for (double v : g) gn2 += v * v;
                double sc = std::min(0.01, 0.05 / (std::sqrt(gn2) + 1.0));
                for (int i = 0; i < dim; ++i) d[i] = -sc * g[i];
                dg = 0; dmax = 0;
                for (int i = 0; i < dim; ++i) { dg += d[i] * g[i]; dmax = std::max(dmax, std::abs(d[i])); }
            }
            double st = 1.0;
            if (st * dmax > 0.12) st = 0.12 / dmax;
            bool ok = false; double fn = 0.0;
            for (int ls = 0; ls < 25; ++ls) {
                for (int i = 0; i < n; ++i) { nx[i] = qx[i] + st * d[2 * i]; ny[i] = qy[i] + st * d[2 * i + 1]; }
                fn = fg(nx, ny, gn);
                if (std::isfinite(fn) && fn <= f + 1e-4 * st * dg) { ok = true; break; }
                st *= 0.5;
            }
            if (!ok) { if (hist > 0) { hist = head = 0; continue; } break; }
            std::vector<double> sk(dim), yk(dim); double sy = 0;
            for (int i = 0; i < n; ++i) {
                sk[2 * i] = nx[i] - qx[i]; sk[2 * i + 1] = ny[i] - qy[i];
                yk[2 * i] = gn[2 * i] - g[2 * i]; yk[2 * i + 1] = gn[2 * i + 1] - g[2 * i + 1];
                sy += sk[2 * i] * yk[2 * i] + sk[2 * i + 1] * yk[2 * i + 1];
            }
            if (sy > 1e-18) {
                S[head] = std::move(sk); Y[head] = std::move(yk); rv[head] = 1.0 / sy;
                head = (head + 1) % m; if (hist < m) ++hist;
            }
            qx.swap(nx); qy.swap(ny); g.swap(gn); f = fn;
        }
        for (int i = 0; i < n; ++i) {
            qx[i] -= L * std::floor(qx[i] / L);
            qy[i] -= L * std::floor(qy[i] / L);
        }
        return f;
    }
};

// Usage: ./ka2d_amorphous <k_mult> <L_override_or_0> <n_sweeps> <seed> <out_json>
int main(int argc, char **argv) {
    if (argc < 6) return 1;
    int km = std::stoi(argv[1]);
    double L_ov = std::stod(argv[2]);
    int n_sweeps = std::stoi(argv[3]);
    uint64_t seed = std::stoull(argv[4]);
    std::string out_path = argv[5];

    int n1 = 5 * km, n2 = 3 * km, n3 = 3 * km, n = n1 + n2 + n3;
    double L = (L_ov > 0) ? L_ov : std::sqrt((double)n / 1.19);
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);

    std::vector<double> Ts = {0.06, 0.08, 0.10, 0.12, 0.145, 0.175, 0.21, 0.25, 0.30, 0.37, 0.45, 0.55};
    int R = (int)Ts.size();
    std::vector<Box> reps(R);
    for (int r = 0; r < R; ++r) {
        reps[r].n = n; reps[r].L = L;
        for (int i = 0; i < n1; ++i) reps[r].type.push_back(0);
        for (int i = 0; i < n2; ++i) reps[r].type.push_back(1);
        for (int i = 0; i < n3; ++i) reps[r].type.push_back(2);
        std::shuffle(reps[r].type.begin(), reps[r].type.end(), rng);
        reps[r].x.resize(n); reps[r].y.resize(n);
        for (int i = 0; i < n; ++i) { reps[r].x[i] = L * U(rng); reps[r].y[i] = L * U(rng); }
        // Quick soften via high-T quench
        std::vector<double> qx, qy;
        reps[r].quench(qx, qy, 80, 1e-3);
        reps[r].x = qx; reps[r].y = qy;
        reps[r].E = reps[r].full_energy();
    }

    double best_E = 1e300;
    std::vector<double> best_x, best_y;
    std::vector<int> best_t;
    int pt_acc = 0, pt_att = 0;

    for (int sw = 0; sw < n_sweeps; ++sw) {
        for (int r = 0; r < R; ++r) {
            double beta = 1.0 / Ts[r];
            double step = std::clamp(0.18 * std::sqrt(Ts[r] / 0.2), 0.04, 0.30);
            // n displacement attempts
            for (int m = 0; m < n; ++m) {
                int i = rng() % n;
                double ox = reps[r].x[i], oy = reps[r].y[i];
                double eo = reps[r].particle_energy(i);
                double nx = ox + step * (2 * U(rng) - 1);
                double ny = oy + step * (2 * U(rng) - 1);
                nx -= L * std::floor(nx / L);
                ny -= L * std::floor(ny / L);
                reps[r].x[i] = nx; reps[r].y[i] = ny;
                double en = reps[r].particle_energy(i);
                double dE = en - eo;
                if (dE <= 0.0 || U(rng) < std::exp(-beta * dE)) {
                    reps[r].E += dE;
                } else {
                    reps[r].x[i] = ox; reps[r].y[i] = oy;
                }
            }
            // n swap attempts
            for (int m = 0; m < n; ++m) {
                int i = rng() % n, j = rng() % n;
                if (reps[r].type[i] == reps[r].type[j]) continue;
                double dE = reps[r].swap_dE(i, j);
                if (dE <= 0.0 || U(rng) < std::exp(-beta * dE)) {
                    std::swap(reps[r].type[i], reps[r].type[j]);
                    reps[r].E += dE;
                }
            }
        }
        // Replica exchange every 2 sweeps
        if (sw % 2 == 0) {
            int offset = (sw / 2) % 2;
            for (int r = offset; r + 1 < R; r += 2) {
                double d = (1.0 / Ts[r] - 1.0 / Ts[r + 1]) * (reps[r + 1].E - reps[r].E);
                ++pt_att;
                if (d >= 0.0 || U(rng) < std::exp(d)) {
                    std::swap(reps[r].type, reps[r + 1].type);
                    std::swap(reps[r].x, reps[r + 1].x);
                    std::swap(reps[r].y, reps[r + 1].y);
                    std::swap(reps[r].E, reps[r + 1].E);
                    ++pt_acc;
                }
            }
        }
        // Periodically quench lowest 4 replicas and refresh energy drift
        if (sw % 500 == 499) {
            for (int r = 0; r < R; ++r) reps[r].E = reps[r].full_energy();
            for (int r = 0; r < std::min(4, R); ++r) {
                std::vector<double> qx, qy;
                double eq = reps[r].quench(qx, qy, 500, 1e-11);
                if (eq < best_E) {
                    best_E = eq; best_x = qx; best_y = qy; best_t = reps[r].type;
                }
            }
        }
    }

    // Save JSON
    std::ofstream fout(out_path);
    fout << std::setprecision(15)
         << "{\"n\":" << n << ",\"comp\":[" << n1 << "," << n2 << "," << n3 << "]"
         << ",\"L\":" << L << ",\"rho\":" << n / (L * L)
         << ",\"sweeps\":" << n_sweeps << ",\"seed\":" << seed
         << ",\"pt_acc_rate\":" << (double)pt_acc / std::max(1, pt_att)
         << ",\"energy\":" << best_E << ",\"e_per_n\":" << best_E / n
         << ",\"cell\":[" << L << ",0," << L << "]"
         << ",\"types\":[";
    for (int i = 0; i < n; ++i) fout << (i ? "," : "") << best_t[i];
    fout << "],\"s\":[";
    for (int i = 0; i < n; ++i) fout << (i ? "," : "") << best_x[i] / L << "," << best_y[i] / L;
    fout << "]}\n";
    std::cout << "N=" << n << " L=" << L << " rho=" << n/(L*L) << " best_E=" << best_E
              << " e/N=" << best_E/n << " pt_acc=" << (double)pt_acc/std::max(1,pt_att) << "\n";
    return 0;
}
