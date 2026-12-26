// Clean cell-list fixed-box minimizer: optional soft-core overlap push + L-BFGS to gmax < gtol.
// Also supports optional variable-cell isotropic/shape relaxation? Fixed Lx, Ly for exact rho=1.19!
// Strictly single-threaded (OMP_NUM_THREADS=1).
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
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
static constexpr double RC_MAX = 2.5;

int main(int argc, char **argv) {
    if (argc < 3) return 1;
    int max_iter = (argc > 3) ? std::stoi(argv[3]) : 8000;
    double gtol = (argc > 4) ? std::stod(argv[4]) : 1e-10;
    int soft_steps = (argc > 5) ? std::stoi(argv[5]) : 200;

    std::ifstream fin(argv[1]);
    int n; double Lx, Ly;
    fin >> n >> Lx >> Ly;
    std::vector<int> type(n);
    std::vector<double> pos(2 * n);
    for (int i = 0; i < n; ++i) {
        fin >> type[i] >> pos[2 * i] >> pos[2 * i + 1];
        pos[2 * i] -= Lx * std::floor(pos[2 * i] / Lx);
        pos[2 * i + 1] -= Ly * std::floor(pos[2 * i + 1] / Ly);
    }

    int nx_cell = std::max(1, (int)std::floor(Lx / RC_MAX));
    int ny_cell = std::max(1, (int)std::floor(Ly / RC_MAX));
    bool use_cells = (nx_cell >= 3 && ny_cell >= 3);
    int ncells = nx_cell * ny_cell;
    double cx_sz = Lx / nx_cell, cy_sz = Ly / ny_cell;
    std::vector<int> head(ncells), next(n);

    // Phase 0: gentle soft-core push-apart for any close boundary pairs (r < 0.80 * sigma)
    for (int st = 0; st < soft_steps; ++st) {
        std::vector<double> disp(2 * n, 0.0);
        bool hit = false;
        std::fill(head.begin(), head.end(), -1);
        for (int i = 0; i < n; ++i) {
            double x = pos[2 * i] - Lx * std::floor(pos[2 * i] / Lx);
            double y = pos[2 * i + 1] - Ly * std::floor(pos[2 * i + 1] / Ly);
            pos[2 * i] = x; pos[2 * i + 1] = y;
            int c = std::min(ny_cell - 1, (int)(y / cy_sz)) * nx_cell + std::min(nx_cell - 1, (int)(x / cx_sz));
            next[i] = head[c]; head[c] = i;
        }
        auto pair_soft = [&](int i, int j) {
            double dmin = 0.82 * SIG[type[i]][type[j]];
            double dx = pos[2 * j] - pos[2 * i]; dx -= Lx * std::round(dx / Lx);
            double dy = pos[2 * j + 1] - pos[2 * i + 1]; dy -= Ly * std::round(dy / Ly);
            double r2 = dx * dx + dy * dy;
            if (r2 >= dmin * dmin) return;
            hit = true;
            double r = std::sqrt(r2 + 1e-10);
            double push = 0.25 * (dmin - r);
            double ux = (r > 1e-5) ? dx / r : 1.0, uy = (r > 1e-5) ? dy / r : 0.0;
            disp[2 * j] += push * ux; disp[2 * j + 1] += push * uy;
            disp[2 * i] -= push * ux; disp[2 * i + 1] -= push * uy;
        };
        if (use_cells) {
            for (int cy = 0; cy < ny_cell; ++cy)
                for (int cx = 0; cx < nx_cell; ++cx) {
                    int c1 = cy * nx_cell + cx;
                    for (int dyc = -1; dyc <= 1; ++dyc) {
                        int ny = (cy + dyc + ny_cell) % ny_cell;
                        for (int dxc = -1; dxc <= 1; ++dxc) {
                            int nx = (cx + dxc + nx_cell) % nx_cell;
                            int c2 = ny * nx_cell + nx;
                            if (c2 < c1) continue;
                            for (int i = head[c1]; i != -1; i = next[i]) {
                                int j0 = (c1 == c2) ? next[i] : head[c2];
                                for (int j = j0; j != -1; j = next[j]) pair_soft(i, j);
                            }
                        }
                    }
                }
        } else {
            for (int i = 0; i < n; ++i)
                for (int j = i + 1; j < n; ++j) pair_soft(i, j);
        }
        if (!hit) break;
        for (int i = 0; i < n; ++i) {
            double nm = std::hypot(disp[2 * i], disp[2 * i + 1]);
            if (nm > 0.12) { disp[2 * i] *= 0.12 / nm; disp[2 * i + 1] *= 0.12 / nm; }
            pos[2 * i] += disp[2 * i]; pos[2 * i + 1] += disp[2 * i + 1];
        }
    }

    double rcut2[3][3], is2[3][3], fe[3][3], fe_is2[3][3];
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) {
            double sg = SIG[a][b], rc = 2.5 * sg;
            rcut2[a][b] = rc * rc; is2[a][b] = 1.0 / (sg * sg);
            fe[a][b] = 4.0 * EPS[a][b]; fe_is2[a][b] = 4.0 * EPS[a][b] / (sg * sg);
        }

    auto fg = [&](const std::vector<double> &p, std::vector<double> &g, double &sxx, double &sxy, double &syy) -> double {
        double E = 0.0; sxx = sxy = syy = 0.0;
        g.assign(2 * n, 0.0);
        if (use_cells) {
            std::fill(head.begin(), head.end(), -1);
            for (int i = 0; i < n; ++i) {
                double x = p[2 * i] - Lx * std::floor(p[2 * i] / Lx);
                double y = p[2 * i + 1] - Ly * std::floor(p[2 * i + 1] / Ly);
                int c = std::min(ny_cell - 1, (int)(y / cy_sz)) * nx_cell + std::min(nx_cell - 1, (int)(x / cx_sz));
                next[i] = head[c]; head[c] = i;
            }
            for (int cy = 0; cy < ny_cell; ++cy)
                for (int cx = 0; cx < nx_cell; ++cx) {
                    int c1 = cy * nx_cell + cx;
                    for (int dyc = -1; dyc <= 1; ++dyc) {
                        int ny = (cy + dyc + ny_cell) % ny_cell;
                        for (int dxc = -1; dxc <= 1; ++dxc) {
                            int nx = (cx + dxc + nx_cell) % nx_cell;
                            int c2 = ny * nx_cell + nx;
                            if (c2 < c1) continue;
                            for (int i = head[c1]; i != -1; i = next[i]) {
                                int ti = type[i];
                                double xi = p[2 * i], yi = p[2 * i + 1];
                                int j0 = (c1 == c2) ? next[i] : head[c2];
                                for (int j = j0; j != -1; j = next[j]) {
                                    int tj = type[j];
                                    double dx = p[2 * j] - xi; dx -= Lx * std::round(dx / Lx);
                                    double dy = p[2 * j + 1] - yi; dy -= Ly * std::round(dy / Ly);
                                    double r2 = dx * dx + dy * dy;
                                    if (r2 >= rcut2[ti][tj]) continue;
                                    if (r2 < 1e-8) return 1e30;
                                    double x2 = r2 * is2[ti][tj], ix2 = 1.0 / x2, ix6 = ix2 * ix2 * ix2, ix12 = ix6 * ix6;
                                    E += fe[ti][tj] * (ix12 - ix6 + C0 + C2 * x2 + C4 * x2 * x2);
                                    double w = fe_is2[ti][tj] * (-12.0 * ix12 * ix2 + 6.0 * ix6 * ix2 + 2.0 * C2 + 4.0 * C4 * x2);
                                    double fx = w * dx, fy = w * dy;
                                    g[2 * j] += fx; g[2 * j + 1] += fy;
                                    g[2 * i] -= fx; g[2 * i + 1] -= fy;
                                    sxx += fx * dx; sxy += fx * dy; syy += fy * dy;
                                }
                            }
                        }
                    }
                }
        } else {
            for (int i = 0; i < n; ++i) {
                int ti = type[i];
                for (int j = i + 1; j < n; ++j) {
                    int tj = type[j];
                    double dx = p[2 * j] - p[2 * i]; dx -= Lx * std::round(dx / Lx);
                    double dy = p[2 * j + 1] - p[2 * i + 1]; dy -= Ly * std::round(dy / Ly);
                    double r2 = dx * dx + dy * dy;
                    if (r2 >= rcut2[ti][tj]) continue;
                    if (r2 < 1e-8) return 1e30;
                    double x2 = r2 * is2[ti][tj], ix2 = 1.0 / x2, ix6 = ix2 * ix2 * ix2, ix12 = ix6 * ix6;
                    E += fe[ti][tj] * (ix12 - ix6 + C0 + C2 * x2 + C4 * x2 * x2);
                    double w = fe_is2[ti][tj] * (-12.0 * ix12 * ix2 + 6.0 * ix6 * ix2 + 2.0 * C2 + 4.0 * C4 * x2);
                    double fx = w * dx, fy = w * dy;
                    g[2 * j] += fx; g[2 * j + 1] += fy;
                    g[2 * i] -= fx; g[2 * i + 1] -= fy;
                    sxx += fx * dx; sxy += fx * dy; syy += fy * dy;
                }
            }
        }
        return E;
    };

    const int dim = 2 * n, m = 15;
    std::vector<double> g, gn, pn(dim), d(dim);
    double sxx, sxy, syy;
    double f = fg(pos, g, sxx, sxy, syy);
    std::vector<std::vector<double>> S(m), Y(m);
    std::vector<double> rv(m, 0), al(m, 0);
    int head_h = 0, hist = 0, iters = 0;
    double gmax = 0;
    for (int it = 0; it < max_iter; ++it) {
        iters = it;
        gmax = 0; for (double v : g) gmax = std::max(gmax, std::abs(v));
        if (gmax < gtol) break;
        std::vector<double> q = g;
        for (int k = 0; k < hist; ++k) {
            int idx = (head_h - 1 - k + m) % m; double dot = 0;
            for (int i = 0; i < dim; ++i) dot += S[idx][i] * q[i];
            al[idx] = rv[idx] * dot; for (int i = 0; i < dim; ++i) q[i] -= al[idx] * Y[idx][i];
        }
        double gh = 0.005;
        if (hist > 0) {
            int last = (head_h - 1 + m) % m; double sy = 0, yy = 0;
            for (int i = 0; i < dim; ++i) { sy += S[last][i] * Y[last][i]; yy += Y[last][i] * Y[last][i]; }
            if (yy > 1e-24 && sy > 0) gh = sy / yy;
        }
        for (int i = 0; i < dim; ++i) d[i] = -gh * q[i];
        for (int k = hist - 1; k >= 0; --k) {
            int idx = (head_h - 1 - k + m) % m; double dot = 0;
            for (int i = 0; i < dim; ++i) dot += Y[idx][i] * d[i];
            double bt = rv[idx] * dot; for (int i = 0; i < dim; ++i) d[i] += S[idx][i] * (al[idx] - bt);
        }
        double dg = 0, dmax = 0;
        for (int i = 0; i < dim; ++i) { dg += d[i] * g[i]; dmax = std::max(dmax, std::abs(d[i])); }
        if (dg >= 0 || !std::isfinite(dg)) {
            hist = head_h = 0; double g2 = 0; for (double v : g) g2 += v * v;
            double sc = std::min(0.01, 0.05 / (std::sqrt(g2) + 1.0));
            for (int i = 0; i < dim; ++i) d[i] = -sc * g[i];
            dg = 0; dmax = 0;
            for (int i = 0; i < dim; ++i) { dg += d[i] * g[i]; dmax = std::max(dmax, std::abs(d[i])); }
        }
        double st = 1.0; if (st * dmax > 0.12) st = 0.12 / dmax;
        bool ok = false; double fn = 0;
        for (int ls = 0; ls < 30; ++ls) {
            for (int i = 0; i < dim; ++i) pn[i] = pos[i] + st * d[i];
            double t1, t2, t3;
            fn = fg(pn, gn, t1, t2, t3);
            if (std::isfinite(fn) && fn < 1e20 && fn <= f + 1e-4 * st * dg) { ok = true; sxx = t1; sxy = t2; syy = t3; break; }
            st *= 0.5;
        }
        if (!ok) { if (hist > 0) { hist = head_h = 0; continue; } break; }
        std::vector<double> sk(dim), yk(dim); double sy = 0;
        for (int i = 0; i < dim; ++i) { sk[i] = pn[i] - pos[i]; yk[i] = gn[i] - g[i]; sy += sk[i] * yk[i]; }
        if (sy > 1e-18) { S[head_h] = std::move(sk); Y[head_h] = std::move(yk); rv[head_h] = 1.0 / sy; head_h = (head_h + 1) % m; if (hist < m) ++hist; }
        pos.swap(pn); g.swap(gn); f = fn;
    }

    double A = Lx * Ly;
    std::ofstream fout(argv[2]);
    fout << std::setprecision(15) << n << " " << Lx << " " << Ly << " " << f << " " << f / n
         << " " << gmax << " " << -0.5 * (sxx + syy) / A << " " << iters << "\n";
    for (int i = 0; i < n; ++i) {
        double x = pos[2 * i] - Lx * std::floor(pos[2 * i] / Lx);
        double y = pos[2 * i + 1] - Ly * std::floor(pos[2 * i + 1] / Ly);
        fout << type[i] << " " << x << " " << y << "\n";
    }
    std::cout << std::setprecision(12) << "n=" << n << " E=" << f << " e/N=" << f / n
              << " gmax=" << gmax << " P_int=" << -0.5 * (sxx + syy) / A << " iters=" << iters << "\n";
    return 0;
}
