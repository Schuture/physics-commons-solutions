#define MAGNETIC
#include "field.cpp"
struct Solver {
    const Grid& g;
    double y, la, s;
    int size;
    vector<double> a, b, ih;
    Solver(const Grid& g0)
        : g(g0), y(2 * g0.mu - 1), la(g0.lambda), s(g0.mu / y), size(g0.q.size()), a(g.vol),
          b(g.nout * 2), ih(size) {
        for (int i = 0; i < size; i++)
            if (g.t[i])
                ih[i] = 1 / dotp(g.q[i], g.q[i]);
    }
    W project(int i, W v) const { return v + (-ih[i] * dotp(g.q[i], v)) * g.q[i]; }
    Field recip(const Field& x) {
        Field z(size);
        g.offdiag(x, z, a, b);
        for (int i = 0; i < size; i++)
            z[i] = s * x[i] + (-1 / y) * z[i];
        return z;
    }
    Field solve(const Field& rhs, int it) {
        Field v(size), r = rhs, p = rhs;
        double s0 = 0;
        for (int i = 0; i < size; i++)
            s0 += dotp(r[i], r[i]);
        for (int j = 0; j < it && s0 > 1e-21; j++) {
            Field z = recip(p);
            double sz = 0;
            for (int i = 0; i < size; i++) {
                z[i] = project(i, z[i]) + (-la * ih[i]) * p[i];
                sz += dotp(p[i], z[i]);
            }
            double h = s0 / sz, s1 = 0;
            for (int i = 0; i < size; i++) {
                v[i] = v[i] + h * p[i];
                r[i] = r[i] + (-h) * z[i];
                s1 += dotp(r[i], r[i]);
            }
            for (int i = 0; i < size; i++)
                p[i] = r[i] + (s1 / s0) * p[i];
            s0 = s1;
        }
        return v;
    }
    Field magnetic(const Field& x) const {
        Field z(size);
        for (int i = 0; i < size; i++)
            z[i] = ih[i] * cross(g.q[i], x[i]);
        return z;
    }
    vector<int32_t> save(const Field& x, const Field& j) const {
        vector<int32_t> r;
        for (int i : g.lows)
            for (double e : x[i])
                r.push_back(int32_t(std::llround(e * (1 << 25))));
        for (int c = 0; c < 3; c++)
            for (auto& z : j)
                r.push_back(int32_t(std::llround(z[c] * (1 << 22))));
        return r;
    }
};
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
        Solver A(a), B(b);
        Field u(s);
        u[a.lows[l / 3]][l % 3] = 1;
        auto v = A.solve(u, steps);
        auto h = A.magnetic(v);
        auto e = A.recip(v);
        saved[l] = A.save(v, h);
        for (int d = 0; d < 3; d++) {
            W unit = {};
            unit[d] = 1;
            Field z(t);
            for (int i = 0; i < t; i++)
                z[i] = cross(h[in[i]], unit);
            auto rhs = B.recip(z);
            for (int i = 0; i < t; i++)
                rhs[i] = (-1) * B.project(i, rhs[i]) + B.ih[i] * cross(b.q[i], cross(unit, e[in[i]]));
            auto x = B.solve(rhs, steps);
            auto j = B.magnetic(x);
            for (int i = 0; i < t; i++)
                j[i] = j[i] + (-B.ih[i] * h[in[i]][d]) * b.q[i];
            saved[(1 + d) * m + l] = B.save(x, j);
        }
    }
    std::ofstream out(argv[2], std::ios::binary);
    for (auto& v : saved)
        out.write(reinterpret_cast<char*>(v.data()), 4 * v.size());
    out.close();
    assert(out);
}
