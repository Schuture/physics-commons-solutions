// Optional numerical construction of the Fourier trial fields. Only the
// serialized, rounded fields are used by poly.cpp. No step here is trusted.
#include "conv.hpp"
#include "../form.hpp"
#include <cmath>
#include <iostream>
#include <fstream>
#include <omp.h>
using std::array;
using std::string;
using std::vector;
extern "C" {
using plan = void*;
using complexFF = double[2];
plan fftw_plan_dft_r2c_3d(int, int, int, double*, complexFF*, unsigned);
plan fftw_plan_dft_c2r_3d(int, int, int, complexFF*, double*, unsigned);
void fftw_execute_dft_r2c(plan, double*, complexFF*);
void fftw_execute_dft_c2r(plan, complexFF*, double*);
void fftw_destroy_plan(plan);
}
using W = array<double, 3>;
using Field = vector<W>;
W cross(W a, W b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
double dotp(W a, W b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
W operator*(double s, W a) {
    return {s * a[0], s * a[1], s * a[2]};
}
W operator+(W a, W b) {
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}
struct Grid {
    int n, C, R, M, h, vol, nout;
    double mu, lambda;
    plan fw, bw;
    vector<double> mult, t;
    vector<W> q;
    vector<int> indices, lows;
    vector<V3> modes;
    Grid(int cut, int M0, V3 center, double la, double mid, const vector<I>& eps, int n0)
        : C(cut), M(M0), mu(mid), lambda(la) {
        R = std::min(2 * C, M);
        n = 2 * C + R + 1;
        auto smooth = [](int s) {
            for (int p : {2, 3, 5, 7})
                while (s % p == 0)
                    s /= p;
            return s == 1;
        };
        while (n % 4 || !smooth(n))
            n++;
        if (n0 > 0)
            n = n0;
        h = n / 2;
        vol = n * h * h;
        nout = n * h * (h / 2 + 1);
        std::cerr << "cut=" << C << " fft=" << n << " " << h << " " << h << std::endl;
        vector<double> a(vol), b(2 * nout);
        fw = fftw_plan_dft_r2c_3d(n, h, h, a.data(), reinterpret_cast<complexFF*>(b.data()), 66);
        bw = fftw_plan_dft_c2r_3d(n, h, h, reinterpret_cast<complexFF*>(b.data()), a.data(), 66);
        assert(fw && bw);
        for (int x = -R; x <= R; x++)
            for (int y = -R; y <= R; y++)
                for (int z = -R; z <= R; z++) {
                    V3 g{x, y, z};
                    if (!bcc(g))
                        continue;
                    int u = ((x + M) * (2 * M + 1) + y + M) * (2 * M + 1) + z + M;
                    a[idx(g)] += double(eps[u]) / (I(1) << 31);
                }
        fftw_execute_dft_r2c(fw, a.data(), reinterpret_cast<complexFF*>(b.data()));
        mult.resize(nout);
        for (int j = 0; j < nout; j++)
            mult[j] = (b[2 * j] - mu) / vol;
        lows.resize(L, -1);
        for (int x = -C; x <= C; x++)
            for (int y = -C; y <= C; y++)
                for (int z = -C; z <= C; z++) {
                    V3 g{x, y, z};
                    if (!bcc(g))
                        continue;
                    W r{x + center[0] / 8., y + center[1] / 8., z + center[2] / 8.};
                    double inv = 1 / (dotp(r, r) / lambda - mu);
                    for (int j = 0; j < L; j++)
                        if (g == low[j]) {
                            lows[j] = int(indices.size());
                            inv = 0;
                        }
                    modes.push_back(g);
                    indices.push_back(idx(g));
                    q.push_back(r);
                    t.push_back(inv);
                }
        for (auto j : lows)
            assert(j >= 0);
    }
    ~Grid() {
        fftw_destroy_plan(fw);
        fftw_destroy_plan(bw);
    }
    int idx(V3 g) const {
        return (((g[0] % n + n) % n) * h + ((g[1] - g[0]) / 2 % h + h) % h) * h +
               ((g[2] - g[0]) / 2 % h + h) % h;
    }
    W inv(int j, W v) const { return t[j] * (v + (-dotp(q[j], v) / (lambda * mu)) * q[j]); }
    void offdiag(const Field& v, Field& z, vector<double>& a, vector<double>& b) const {
        auto p = reinterpret_cast<complexFF*>(b.data());
        int K = int(indices.size());
        for (int c = 0; c < 3; c++) {
            std::fill(a.begin(), a.end(), 0.);
            for (int j = 0; j < K; j++)
                a[indices[j]] = v[j][c];
            fftw_execute_dft_r2c(fw, a.data(), p);
            for (int j = 0; j < nout; j++) {
                b[2 * j] *= mult[j];
                b[2 * j + 1] *= mult[j];
            }
            fftw_execute_dft_c2r(bw, p, a.data());
            for (int j = 0; j < K; j++)
                z[j][c] = a[indices[j]];
        }
    }
    Field solve(const Field& source, int it) const {
        int K = int(indices.size());
        Field v = source, z(K);
        vector<double> a(vol), b(2 * nout);
        for (int i = 0; i < it; i++) {
            offdiag(v, z, a, b);
            for (int j = 0; j < K; j++)
                v[j] = source[j] + inv(j, z[j]);
        }
        return v;
    }
};
vector<int32_t> record(const Field& a, const Field& b) {
    vector<int32_t> v;
    v.reserve(6 * a.size());
    for (auto f : {&a, &b})
        for (int c = 0; c < 3; c++)
            for (auto& x : *f) {
                assert(std::abs(x[c]) < 8);
                v.push_back(int32_t(std::llround(x[c] * (1 << 25))));
            }
    return v;
}
#ifndef MAGNETIC
int main(int argc, char** argv) {
    assert(argc == 3);
    int M, H, D, steps, fft;
    V3 center;
    double lam, mu;
    std::cin >> M >> H >> D >> center[0] >> center[1] >> center[2] >> lam >> mu >> steps >> fft;
    assert(std::cin);
    vector<I> eps((2 * M + 1) * (2 * M + 1) * (2 * M + 1));
    std::ifstream f(argv[1], std::ios::binary);
    f.read(reinterpret_cast<char*>(eps.data()), 8 * eps.size());
    assert(f);
    Grid a(H, M, center, lam, mu, eps, fft), b(D, M, center, lam, mu, eps, 0);
    int s = int(a.q.size()), t = int(b.q.size());
    vector<int> in;
    for (int i = 0; i < s; i++)
        if (radius(a.modes[i]) <= D)
            in.push_back(i);
    assert(int(in.size()) == t);
    vector<vector<int32_t>> saved(4 * m);
#pragma omp parallel for schedule(dynamic)
    for (int l = 0; l < m; l++) {
        Field u(s), h(s);
        u[a.lows[l / 3]][l % 3] = 1;
        Field e = a.solve(u, steps);
        e[a.lows[l / 3]][l % 3] = 0;
        for (int i = 0; i < s; i++)
            h[i] = (1 / lam) * cross(a.q[i], e[i]);
        saved[l] = record(e, h);
        for (int d = 0; d < 3; d++) {
            W unit = {};
            unit[d] = 1;
            Field rhs(t), y(t);
            for (int i = 0; i < t; i++) {
                W w = cross(unit, e[in[i]]);
                rhs[i] = b.inv(i, cross(unit, h[in[i]])) + (b.t[i] / lam) * cross(b.q[i], w);
            }
            Field x = b.solve(rhs, steps);
            for (int i = 0; i < t; i++) {
                y[i] = (1 / lam) * (cross(b.q[i], x[i]) + cross(unit, e[in[i]]));
            }
            saved[(1 + d) * m + l] = record(x, y);
        }
    }
    std::ofstream out(argv[2], std::ios::binary);
    for (auto& v : saved)
        out.write(reinterpret_cast<char*>(v.data()), 4 * v.size());
    out.close();
    assert(out);
}

#endif
