#pragma once
// PC-003908. Replacement zero-strain 2D engine for the supplied generator.
// Unit masses, square box, double precision, interleaved x,y DOFs.
// File layouts match analyze_modes.py on little-endian hosts.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace g2d {
using std::vector;
static_assert(sizeof(double) == 8 && sizeof(int) == 4, "expected binary64 and int32");

struct Model {
    bool ka;
    double rho, cut, c0 = 0, c2 = 0, c4 = 0;
};

inline Model make_model(const std::string &name, double rho = -1.0) {
    if (name != "KA2D" && name != "PIPL2D")
        throw std::invalid_argument("use KA2D or PIPL2D");
    const bool ka = name == "KA2D";
    Model m{ka, (rho > 0 ? rho : (ka ? 1.2 : 1.0)), ka ? 2.5 : 1.25};
    // For each amplitude * x^-p add a polynomial in t=x^2 to cancel
    // the value and the first two derivatives at x=cut.
    auto shift = [&](int p, double amplitude) {
        const double h = amplitude * std::pow(m.cut, -p) / 8, s = 1 / (m.cut * m.cut);
        m.c0 -= h * (p + 2) * (p + 4);
        m.c2 += 2 * h * p * (p + 4) * s;
        m.c4 -= h * p * (p + 2) * s * s;
    };
    shift(12, ka ? 4 : 1);
    if (ka)
        shift(6, -4);
    return m;
}

struct Pair {
    double s2, eps;
}; // squared diameter and well depth
struct Bond {
    int i, j;
    Pair p;
};
struct MatEntry {
    int row, col;
    double v;
};

template <typename T> inline void write_array(std::ostream &o, const vector<T> &v) {
    o.write(reinterpret_cast<const char *>(v.data()), sizeof(T) * v.size());
}
template <typename T> inline void read_array(std::istream &o, vector<T> &v) {
    o.read(reinterpret_cast<char *>(v.data()), sizeof(T) * v.size());
}

struct System {
    int N = 0;
    double L = 0, energy = 0, sxx = 0, syy = 0, sxy = 0, G_aff = 0, K_aff = 0;
    Model mp{};
    vector<double> x, y, sigma, fx, fy, Xi, XiP;
    vector<int> type;
    vector<MatEntry> hessian;

    // Each particle appears once in its cell's linked list. A cell is at
    // least one maximum cutoff plus a skin wide unless all cells are visited.
    int nc = 0;
    vector<int> head, next, prev;
    vector<std::array<int, 9>> near;
    vector<Bond> bonds;
    vector<double> refx, refy;
    static constexpr double skin = 0.32;

    static double uniform(std::mt19937_64 &rng) { return (rng() >> 11) * 0x1.0p-53; }
    double wrap(double a) const { return a >= L ? a - L : (a < 0 ? a + L : a); }
    double image(double a) const { return a > 0.5 * L ? a - L : (a < -0.5 * L ? a + L : a); }
    int cell(double a, double b) const {
        return std::min(nc - 1, int(nc * a / L)) + nc * std::min(nc - 1, int(nc * b / L));
    }
    void insert(int i, int c) {
        prev[i] = -1;
        next[i] = head[c];
        if (head[c] >= 0)
            prev[head[c]] = i;
        head[c] = i;
    }
    void remove(int i, int c) {
        if (prev[i] < 0)
            head[c] = next[i];
        else
            next[prev[i]] = next[i];
        if (next[i] >= 0)
            prev[next[i]] = prev[i];
    }
    void init_cells() {
        const double rc = mp.cut * (mp.ka ? 1.0 : *std::max_element(sigma.begin(), sigma.end()));
        if (2 * rc >= L)
            throw std::invalid_argument("box too small for minimum image");
        nc = std::max(3, int(L / (rc + skin)));
        head.resize(nc * nc);
        next.resize(N);
        prev.resize(N);
        near.resize(nc * nc);
        for (int k = 0; k < nc * nc; ++k) {
            int a = 0;
            for (int i = -1; i <= 1; ++i)
                for (int j = -1; j <= 1; ++j)
                    near[k][a++] = (k % nc + i + nc) % nc + nc * ((k / nc + j + nc) % nc);
        }
        refx.clear();
        fx.resize(N);
        fy.resize(N);
    }
    void fill_cells() {
        std::fill(head.begin(), head.end(), -1);
        for (int i = 0; i < N; ++i)
            insert(i, cell(x[i], y[i]));
    }
    void init_random(int n, Model m, std::mt19937_64 &rng) {
        N = n;
        mp = m;
        L = std::sqrt(n / mp.rho);
        x.resize(n);
        y.resize(n);
        sigma.resize(n);
        type.assign(n, 0);
        // Mid-quantiles of p(sigma) proportional to sigma^-3, end point
        // ratio 0.45. Normalize the discrete mean diameter to one.
        double mean = 0;
        for (int i = 0; i < n; ++i) {
            x[i] = L * uniform(rng);
            y[i] = L * uniform(rng);
            if (mp.ka) {
                type[i] = (i >= std::lround(.65 * n));
                sigma[i] = type[i] ? .88 : 1.;
            } else {
                sigma[i] = 1 / std::sqrt(1. - (1. - .45 * .45) * (i + .5) / n);
                mean += sigma[i] / n;
            }
        }
        if (!mp.ka)
            for (auto &s : sigma)
                s /= mean;
        init_cells();
    }
    Pair pair(int i, int j) const {
        if (mp.ka) {
            constexpr Pair table[] = {{1., 1.}, {.8 * .8, 1.5}, {.88 * .88, .5}};
            return table[type[i] + type[j]];
        }
        double s = .5 * (sigma[i] + sigma[j]) * (1. - .2 * std::abs(sigma[i] - sigma[j]));
        return {s * s, 1.};
    }
    double potential(double r2, Pair p) const {
        if (r2 >= mp.cut * mp.cut * p.s2)
            return 0;
        if (r2 < 1.e-14)
            return std::numeric_limits<double>::infinity();
        const double t = r2 / p.s2, u = 1 / t, v = u * u * u;
        return p.eps * ((mp.ka ? 4. * v * (v - 1.) : v * v) + mp.c0 + t * (mp.c2 + t * mp.c4));
    }
    // For displacement d from j to i, grad_i V=A d, Hessian=A I+B d d^T.
    void derivatives(double r2, Pair p, double &A, double &B) const {
        const double t = r2 / p.s2, u = 1. / t, v = u * u * u;
        const double v12 = (mp.ka ? 4. : 1.) * v * v, v6 = mp.ka ? -4. * v : 0.;
        A = p.eps * ((-12. * v12 - 6. * v6) / r2 + (2. * mp.c2 + 4. * mp.c4 * t) / p.s2);
        B = p.eps * ((168. * v12 + 48. * v6) / (r2 * r2) + 8. * mp.c4 / (p.s2 * p.s2));
    }
    void update_bonds() {
        if (!refx.empty()) {
            int i = 0;
            for (; i < N; ++i) {
                double dx = image(x[i] - refx[i]), dy = image(y[i] - refy[i]);
                if (dx * dx + dy * dy > .25 * skin * skin)
                    break;
            }
            if (i == N)
                return;
        }
        fill_cells();
        bonds.clear();
        for (int i = 0; i < N; ++i)
            for (int c : near[cell(x[i], y[i])])
                for (int j = head[c]; j >= 0; j = next[j])
                    if (j > i) {
                        const double dx = image(x[i] - x[j]), dy = image(y[i] - y[j]);
                        const Pair p = pair(i, j);
                        const double rc = mp.cut * std::sqrt(p.s2) + skin;
                        if (dx * dx + dy * dy < rc * rc)
                            bonds.push_back({i, j, p});
                    }
        refx = x;
        refy = y;
    }
    void soft_relax(int steps) {
        // Bounded forces first resolve overlaps of the initial random points.
        for (int k = 0; k < steps; ++k) {
            update_bonds();
            std::fill(fx.begin(), fx.end(), 0.);
            std::fill(fy.begin(), fy.end(), 0.);
            for (const auto &b : bonds) {
                int i = b.i, j = b.j;
                double dx = image(x[i] - x[j]), dy = image(y[i] - y[j]), r2 = dx * dx + dy * dy;
                if (r2 >= b.p.s2)
                    continue;
                double a = std::sqrt(b.p.s2 / std::max(1.e-30, r2)) - 1.;
                fx[i] += a * dx;
                fy[i] += a * dy;
                fx[j] -= a * dx;
                fy[j] -= a * dy;
            }
            for (int i = 0; i < N; ++i) {
                x[i] = wrap(x[i] + .12 * fx[i]);
                y[i] = wrap(y[i] + .12 * fy[i]);
            }
        }
    }
    // Only the bonds touching a moved site change. For an exchange, the
    // interaction within the exchanged pair is invariant and omitted twice.
    double delta_swap(int i, int h) const {
        double d = 0;
        for (int c : near[cell(x[i], y[i])])
            for (int j = head[c]; j >= 0; j = next[j]) {
                if (j == i || j == h)
                    continue;
                double dx = image(x[i] - x[j]), dy = image(y[i] - y[j]), r2 = dx * dx + dy * dy;
                d += potential(r2, pair(h, j)) - potential(r2, pair(i, j));
            }
        return d;
    }
    double delta_move(int i, double ax, double ay) const {
        double d = 0;
        for (int c : near[cell(x[i], y[i])])
            for (int j = head[c]; j >= 0; j = next[j]) {
                if (j == i)
                    continue;
                const Pair p = pair(i, j);
                double dx = image(x[i] - x[j]), dy = image(y[i] - y[j]);
                double tx = image(ax - x[j]), ty = image(ay - y[j]);
                d += potential(tx * tx + ty * ty, p) - potential(dx * dx + dy * dy, p);
            }
        return d;
    }
    void equilibrate_mc(double T, int sweeps, double swap_prob, double step, std::mt19937_64 &rng) {
        if (step > skin || T <= 0 || swap_prob < 0 || swap_prob > 1)
            throw std::invalid_argument("MC parameters");
        fill_cells();
        refx.clear();
        for (long long q = 0; q < static_cast<long long>(N) * sweeps; ++q) {
            int i = int(N * uniform(rng));
            if (uniform(rng) < swap_prob) {
                int j = int(N * uniform(rng));
                if (i == j || (mp.ka && type[i] == type[j]))
                    continue;
                double du = delta_swap(i, j) + delta_swap(j, i);
                if (du <= 0 || uniform(rng) < std::exp(-du / T)) {
                    std::swap(sigma[i], sigma[j]);
                    std::swap(type[i], type[j]);
                }
            } else {
                double ax = wrap(x[i] + step * (2. * uniform(rng) - 1.));
                double ay = wrap(y[i] + step * (2. * uniform(rng) - 1.));
                double du = delta_move(i, ax, ay);
                if (du <= 0 || uniform(rng) < std::exp(-du / T)) {
                    int c = cell(x[i], y[i]), t = cell(ax, ay);
                    if (t != c) {
                        remove(i, c);
                        insert(i, t);
                    }
                    x[i] = ax;
                    y[i] = ay;
                }
            }
        }
    }
    // Simple shear d -> (dx+gamma*dy,dy). For area strain a the
    // affine mapping is d -> sqrt(1+a)*d. Xi and XiP are gradients of
    // the corresponding first energy derivatives at force balance.
    void compute_forces(bool full) {
        update_bonds();
        std::fill(fx.begin(), fx.end(), 0.);
        std::fill(fy.begin(), fy.end(), 0.);
        if (full) {
            energy = sxx = syy = sxy = G_aff = K_aff = 0;
            Xi.assign(2 * N, 0.);
            XiP.assign(2 * N, 0.);
            hessian.clear();
        }
        for (const auto &b : bonds) {
            int i = b.i, j = b.j;
            double dx = image(x[i] - x[j]), dy = image(y[i] - y[j]), r2 = dx * dx + dy * dy;
            if (r2 >= mp.cut * mp.cut * b.p.s2)
                continue;
            double A, B;
            derivatives(r2, b.p, A, B);
            fx[i] -= A * dx;
            fy[i] -= A * dy;
            fx[j] += A * dx;
            fy[j] += A * dy;
            if (!full)
                continue;
            energy += potential(r2, b.p);
            sxx += A * dx * dx;
            sxy += A * dx * dy;
            syy += A * dy * dy;
            double hxx = A + B * dx * dx, hxy = B * dx * dy, hyy = A + B * dy * dy;
            G_aff += hxx * dy * dy;
            K_aff += .25 * B * r2 * r2;
            double p = .5 * (A + B * r2);
            Xi[2 * i] += hxx * dy;
            Xi[2 * i + 1] += hxy * dy;
            Xi[2 * j] -= hxx * dy;
            Xi[2 * j + 1] -= hxy * dy;
            XiP[2 * i] += p * dx;
            XiP[2 * i + 1] += p * dy;
            XiP[2 * j] -= p * dx;
            XiP[2 * j + 1] -= p * dy;
            auto block = [&](int r, int c, double s) {
                hessian.push_back({2 * r, 2 * c, s * hxx});
                hessian.push_back({2 * r, 2 * c + 1, s * hxy});
                hessian.push_back({2 * r + 1, 2 * c, s * hxy});
                hessian.push_back({2 * r + 1, 2 * c + 1, s * hyy});
            };
            block(i, i, 1);
            block(j, j, 1);
            block(i, j, -1);
            block(j, i, -1);
        }
        if (full) {
            sxx /= L * L;
            sxy /= L * L;
            syy /= L * L;
            G_aff /= L * L;
            K_aff /= L * L;
        }
    }
    int minimize_fire(double tol, int max_steps, double dt) {
        // FIRE with semi-implicit Euler, adaptive step and velocity reset.
        vector<double> vx(N), vy(N), cx(N), cy(N);
        const double dt_max = mp.ka ? .020 : .066;
        double alpha = .1;
        int up = 0;
        for (int iter = 0; iter <= max_steps; ++iter) {
            compute_forces(false);
            double power = 0, v2 = 0, f2 = 0, fmax = 0;
            for (int i = 0; i < N; ++i) {
                fmax = std::max(fmax, std::max(std::abs(fx[i]), std::abs(fy[i])));
                f2 += fx[i] * fx[i] + fy[i] * fy[i];
                power += vx[i] * fx[i] + vy[i] * fy[i];
                v2 += vx[i] * vx[i] + vy[i] * vy[i];
            }
            if (!std::isfinite(f2))
                throw std::runtime_error("nonfinite force");
            if (fmax <= tol)
                return iter;
            if (power > 0) {
                if (++up > 5) {
                    dt = std::min(dt * 1.1, dt_max);
                    alpha *= .99;
                }
            } else {
                if (iter > 0)
                    dt = std::max(dt * .5, 1.e-6);
                up = 0;
                alpha = .1;
                v2 = 0;
            }
            double a = v2 == 0 ? 0. : 1. - alpha, b = alpha * std::sqrt(v2 / f2) + dt;
            double vmax = 0;
            for (int i = 0; i < N; ++i) {
                vx[i] = a * vx[i] + b * fx[i];
                vy[i] = a * vy[i] + b * fy[i];
                vmax = std::max(vmax, std::max(std::abs(vx[i]), std::abs(vy[i])));
            }
            double d = std::min(dt, .1 / vmax);
            for (int i = 0; i < N; ++i) {
                // Compensated coordinate updates close to the minimum.
                double dx = d * vx[i] - cx[i], dy = d * vy[i] - cy[i];
                double ax = x[i] + dx, ay = y[i] + dy;
                cx[i] = (ax - x[i]) - dx;
                cy[i] = (ay - y[i]) - dy;
                x[i] = wrap(ax);
                y[i] = wrap(ay);
            }
        }
        throw std::runtime_error("FIRE did not converge");
    }
    void compute_bulk_affine(vector<double> &v, double &k) const {
        v = XiP;
        k = K_aff;
    }
    void save_config(const std::string &file) const {
        std::ofstream f(file, std::ios::binary);
        int model = mp.ka ? 1 : 0;
        double gamma = 0;
        f.write((const char *)&N, 4);
        f.write((const char *)&model, 4);
        f.write((const char *)&L, 8);
        f.write((const char *)&gamma, 8);
        write_array(f, x);
        write_array(f, y);
        write_array(f, sigma);
        write_array(f, type);
        if (!f)
            throw std::runtime_error("write " + file);
    }
    void load_config(const std::string &file, int n, Model m) {
        std::ifstream f(file, std::ios::binary);
        int model = 0;
        double gamma = 0;
        f.read((char *)&N, 4);
        f.read((char *)&model, 4);
        f.read((char *)&L, 8);
        f.read((char *)&gamma, 8);
        if (!f || gamma != 0 || model != int(m.ka) || N != n ||
            std::abs(L - std::sqrt(n / m.rho)) > 1.e-10)
            throw std::runtime_error("inconsistent configuration " + file);
        mp = m;
        x.resize(N);
        y.resize(N);
        sigma.resize(N);
        type.resize(N);
        read_array(f, x);
        read_array(f, y);
        read_array(f, sigma);
        read_array(f, type);
        if (!f)
            throw std::runtime_error("read " + file);
        init_cells();
    }
    void save_hessian(const std::string &file) const {
        std::ofstream f(file, std::ios::binary);
        int nz = int(hessian.size());
        f.write((const char *)&N, 4);
        f.write((const char *)&nz, 4);
        f.write((const char *)&G_aff, 8);
        write_array(f, Xi);
        vector<int> r, c;
        vector<double> v;
        r.reserve(nz);
        c.reserve(nz);
        v.reserve(nz);
        for (auto &e : hessian) {
            r.push_back(e.row);
            c.push_back(e.col);
            v.push_back(e.v);
        }
        write_array(f, r);
        write_array(f, c);
        write_array(f, v);
        if (!f)
            throw std::runtime_error("write " + file);
    }
};
} // namespace g2d
