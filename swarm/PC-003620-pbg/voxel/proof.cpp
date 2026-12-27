// Certify the two Schur form bounds in NOTES.md by exact arithmetic.
// Vectors here are columns. Missing modes at the end are zero. Multiplication
// by permittivity is an exact convolution with the table from moments.py,
// with the moment uncertainty accounted for separately in the forms.
#include "conv.hpp"
#include "../form.hpp"
#include <fstream>
#include <iostream>
#include <string>
using std::string;
using Rat = boost::multiprecision::cpp_rational;
using Col = vector<I>;
using Mat = vector<Col>;
constexpr I P = I(1) << 31;     // moment denominator
constexpr I T = I(1) << 25;     // field denominator, except T/8 for J_a
constexpr I Eunit = I(1) << 24; // lambda denominator

// Keep all scalar products in range, including intermediate sums.
void checkNorm(const Col& v, Z limit = (Z(1) << 124)) {
    assert(limit <= Z(1) << 124);
    Z s = 0;
    for (I x : v) {
        s += Z(x) * x;
        assert(s <= limit);
    }
}
void checkNorm(const Mat& v, Z limit = (Z(1) << 124)) {
    for (const auto& x : v)
        checkNorm(x, limit);
}
void increment(I& x, Z value) {
    value += x;
    assert(INT64_MIN <= value && value <= INT64_MAX);
    x = I(value);
}
Z dot(const Col& v, const Col& w) {
    Z t = 0;
    for (size_t i = 0; i < std::min(v.size(), w.size()); i++)
        t += Z(v[i]) * w[i];
    return t;
}

struct Gram {
    // For storage efficiency, a symmetric product may have only the
    // upper triangle computed, even if the factors are different (D, W D).
    int rows, cols;
    vector<Z> z;
    Gram(const Mat& a, const Mat& b, bool symmetric = false)
        : rows(int(a.size())), cols(int(b.size())), z(rows * cols) {
        assert(!symmetric || rows == cols);
#pragma omp parallel for schedule(dynamic)
        for (int i = 0; i < rows; i++) {
            for (int j = (symmetric ? i : 0); j < cols; j++) {
                Z v = dot(a[i], b[j]);
                z[i * cols + j] = v;
                if (symmetric && i != j)
                    z[j * cols + i] = v;
            }
        }
    }
    explicit Gram(const Mat& a) : Gram(a, a, true) {}
};

struct Form : Polynomial {
    // All coefficients share denominator 2^136 * scale.
    explicit Form(Big denominator) { scale = denominator; }
    Big factor(Rat r) const {
        Big v = numerator(r) * (scale << 136), d = denominator(r);
        assert(v % d == 0);
        return v / d;
    }
    void insert(const Gram& g, Rat w, bool addTranspose = false) {
        const Big a = factor(w);
        for (int i = 0; i < g.rows; i++)
            for (int j = 0; j < g.cols; j++) {
                int s = xp.add(i / m, j / m);
                Big v = a * g.z[i * g.cols + j];
                at(s, i % m, j % m) += v;
                if (addTranspose)
                    at(s, j % m, i % m) += v;
            }
    }
    void write(std::ostream& o) {
        for (int s = 0; s < np; s++)
            for (int i = 0; i < m; i++)
                for (int j = 0; j < m; j++)
                    assert(at(s, i, j) == at(s, j, i));
        o << scale << '\n';
        for (const Big& z : a)
            o << z << '\n';
        assert(o);
    }
};

struct Medium {
    int H, D; // constant and linear trial cutoffs
    Lattice lat;
    Col w;
    Convolution conv;
    int ilow[L];
    Rat y, delta;
    Col moments(const string& name) {
        int M = 2 * H;
        Col v(lat.ends[M]);
        std::ifstream f(name, std::ios::binary);
        assert(f.good());
        for (int x = -M; x <= M; x++)
            for (int j = -M; j <= M; j++)
                for (int z = -M; z <= M; z++) {
                    V3 g{x, j, z};
                    I a;
                    f.read(reinterpret_cast<char*>(&a), 8);
                    assert(f.good());
                    if (bcc(g))
                        v[lat.number(g)] = a;
                    else
                        assert(a == 0);
                }
        assert(f.peek() == EOF);
        checkNorm(v, Z(16) * P * P);
        for (int i = 0; i < int(v.size()); i++) {
            auto t = lat.points[i];
            assert(v[i] == v[lat.number({-t[0], -t[1], -t[2]})]);
        }
        return v;
    }
    Medium(int h, int d, Rat Y, const string& eps)
        : H(h), D(d), lat(2 * h), w(moments(eps)), conv(lat, w), y(Y), delta(Rat(lat.ends[H]) / P) {
        for (int j = 0; j < L; j++)
            ilow[j] = lat.number(low[j]);
        assert(Z(2) * 16 * P * T < Z(conv.p) * conv.q);
    }
    int lowIndex(int i) const { return 3 * ilow[i / 3] + i % 3; }
    vector<int> order(int h) const {
        vector<int> ids;
        for (int x = -h; x <= h; x++)
            for (int j = -h; j <= h; j++)
                for (int z = -h; z <= h; z++) {
                    V3 g{x, j, z};
                    if (bcc(g))
                        ids.push_back(lat.number(g));
                }
        assert(int(ids.size()) == lat.ends[h]);
        return ids;
    }
    void readHigh(std::ifstream& f, const vector<int>& ids, Col& v) const {
        vector<int32_t> block(ids.size());
        v.resize(3 * ids.size());
        for (int c = 0; c < 3; c++) {
            f.read(reinterpret_cast<char*>(block.data()), 4 * ids.size());
            assert(f.good());
            for (size_t j = 0; j < ids.size(); j++)
                v[3 * ids[j] + c] = block[j];
        }
        for (int i = 0; i < m; i++)
            assert(v[lowIndex(i)] == 0);
    }
    void apply(const Mat& input, Mat& output) const {
        // A coefficient of a convolution is a scalar product with a translate.
        // The norms of w and of any input column give uniqueness modulo pq.
        checkNorm(input, Z(16) * T * T);
        assert(output.size() >= input.size());
        for (size_t i = 0; i < input.size(); i++)
            output[i].resize(3 * lat.ends[H]);
#pragma omp parallel for schedule(dynamic)
        for (int i = 0; i < 3 * int(input.size()); i++)
            conv.apply(input[i / 3], output[i / 3], i % 3);
        checkNorm(output);
    }
    Gram weighted(const Mat& d) const {
        // For quadratics supported on the smaller D cube, only their
        // mutual inner products require a second, smaller convolution.
        // Products with a constant or linear column use W acting on the latter.
        assert(int(d.size()) == nr * m);
        checkNorm(d, Z(16) * T * T);
        Lattice small(2 * D);
        Col ws(w.begin(), w.begin() + small.ends[2 * D]);
        Convolution convs(small, ws);
        Mat wd(nr * m);
        for (int i = 0; i < nr * m; i++) {
            int length = 3 * lat.ends[i < na * m ? H : D];
            assert(int(d[i].size()) == length);
            wd[i].resize(length);
        }
#pragma omp parallel for schedule(dynamic)
        for (int i = 0; i < 3 * nr * m; i++) {
            const auto& transform = (i / 3 < na * m ? conv : convs);
            transform.apply(d[i / 3], wd[i / 3], i % 3);
        }
        checkNorm(wd);
        // i<=j, so the column in wd has at least as large a cutoff as that in d.
        return Gram(wd, d, true);
    }
};

struct Basis {
    const Medium& med;
    V3 k8;
    // Four monomials, constant first, then the three shifts from k8/8.
    V3 wave(int d, V3 g) const {
        if (d == 0)
            return {8 * g[0] + k8[0], 8 * g[1] + k8[1], 8 * g[2] + k8[2]};
        auto v = xp.e[d];
        return {8 * v[0], 8 * v[1], 8 * v[2]};
    }
    void lowCurl(Form& y, int sign) const {
        Big scale = y.factor(Rat(sign) / 64);
        for (int d = 0; d < na; d++)
            for (int r = 0; r < na; r++) {
                int s = xp.add(d, r);
                for (int l = 0; l < L; l++) {
                    auto v = wave(d, low[l]), w = wave(r, low[l]);
                    int vdotw = v[0] * w[0] + v[1] * w[1] + v[2] * w[2];
                    for (int i = 0; i < 3; i++)
                        for (int j = 0; j < 3; j++)
                            y.at(s, 3 * l + i, 3 * l + j) +=
                                scale * ((i == j ? vdotw : 0) - v[j] * w[i]);
                }
            }
    }
    void quadraticSize(Mat& v, int components) const {
        v.resize(nr * m);
        for (int i = 0; i < nr * m; i++)
            v[i].resize(components * med.lat.ends[i < na * m ? med.H : med.D]);
    }
    // Add mult * (8q cross x) and optionally 8q dot x to the respective outputs.
    void curl(const Mat& x, Mat& out, I mult, Mat* div = nullptr) const {
        for (int d = 0; d < na; d++)
            for (int r = 0; r < na; r++)
                for (int a = 0; a < m; a++) {
                    const Col& v = x[d * m + a];
                    int b = xp.add(d, r) * m + a;
                    assert(out[b].size() >= v.size());
                    for (int g = 0; g < int(v.size()) / 3; g++) {
                        V3 q = wave(r, med.lat.points[g]);
                        for (int c = 0; c < 3; c++) {
                            int i = (c + 1) % 3, j = (c + 2) % 3;
                            Z z = Z(q[i]) * v[3 * g + j] - Z(q[j]) * v[3 * g + i];
                            increment(out[b][3 * g + c], mult * z);
                            if (div)
                                increment((*div)[b][g], Z(q[c]) * v[3 * g + c]);
                        }
                    }
                }
    }

    // Positive directions of -a times an upper bound for the electric Schur form.
    Form first(Rat a, const string& name) const {
        Form p(numerator(med.y));
        lowCurl(p, -1);
        Mat J(na * m), disp, div;
        quadraticSize(disp, 3);
        quadraticSize(div, 1);
        std::ifstream f(name, std::ios::binary);
        assert(f.good());
        const Big linear = p.factor(a / T);
        for (int d = 0; d < na; d++) {
            auto ids = med.order(d ? med.D : med.H);
            for (int j = 0; j < m; j++) {
                int32_t v[m];
                f.read(reinterpret_cast<char*>(v), 4 * m);
                assert(f.good());
                for (int i = 0; i < m; i++) {
                    p.at(d, i, j) += linear * v[i];
                    p.at(d, j, i) += linear * v[i];
                    disp[d * m + j][med.lowIndex(i)] = v[i];
                }
                med.readHigh(f, ids, J[d * m + j]);
            }
        }
        assert(f.peek() == EOF);
        curl(J, disp, -1, &div);
        checkNorm(J);
        checkNorm(div);
        checkNorm(disp);
        Rat u = a / (Rat(T) * T);
        p.insert(Gram(J), 64 * a * u);
        p.insert(Gram(div), -3 * a * u / 8);
        p.insert(Gram(disp), -u * (med.y + 1 + med.delta) / med.y);
        p.insert(med.weighted(disp), u / (med.y * P));
        return p;
    }

    // Positive directions of b times a lower bound for the electric Schur form.
    Form second(int numeratorB, int c, const string& name) const {
        Rat b = Rat(numeratorB) / Eunit;
        Form p(Big(256) * denominator(med.y) * P * P);
        lowCurl(p, +1);
        Mat F(na * m), J(na * m), re, rj;
        std::ifstream f(name, std::ios::binary);
        assert(f.good());
        for (int d = 0; d < na; d++) {
            auto ids = med.order(d ? med.D : med.H);
            for (int i = 0; i < m; i++) {
                med.readHigh(f, ids, F[d * m + i]);
                med.readHigh(f, ids, J[d * m + i]);
                if (d == 0)
                    F[i][med.lowIndex(i)] = T;
            }
        }
        assert(f.peek() == EOF);
        checkNorm(J);
        quadraticSize(re, 3);
        med.apply(F, re); // re = W F, temporarily
        const Rat tail = Rat(1) / 256;
        Rat loss =
            med.delta + 33 * c * med.delta * med.delta + tail * med.delta * (med.y - 1 + med.delta);
        Rat u = b / (Rat(T) * T);
        // The first three terms include the tail estimate. W F has
        // denominator P*T; F and J have denominator T.
        p.insert(Gram(F), u * (tail * med.y - loss));
        p.insert(Gram(F, re), -u * (1 + tail * (1 + med.y)) / P);
        p.insert(Gram(re), u * tail / P / P);
        for (int i = 0; i < m; i++)
            F[i][med.lowIndex(i)] = 0; // now just high E
        for (Col& x : re) {
            for (I& v : x) {
                assert(v != INT64_MIN);
                v = -v;
            }
            for (int i = 0; i < m; i++)
                x[med.lowIndex(i)] = 0;
        }
        curl(J, re, -P / 8);
        checkNorm(re);
        p.insert(Gram(re), -u * c * 33 / 32 / P / P);
        re.clear();
        quadraticSize(rj, 3);
        curl(F, rj, P / 8); // rj = C E, temporarily
        checkNorm(rj);
        p.insert(Gram(J, rj), u / P, true);
        p.insert(Gram(J), -u * b);
        for (int i = 0; i < na * m; i++)
            for (size_t j = 0; j < J[i].size(); j++)
                increment(rj[i][j], -Z(numeratorB) * (P / Eunit) * J[i][j]);
        checkNorm(rj);
        p.insert(Gram(rj), -Rat(c) / T / T / P / P);
        return p;
    }
};

int main(int argc, char** argv) {
    assert(argc == 5);
    int H, D, a, b, c, yn, yd;
    V3 va, vb;
    std::cin >> H >> D >> a >> b >> c >> yn >> yd;
    for (int& x : va)
        std::cin >> x;
    for (int& x : vb)
        std::cin >> x;
    assert(std::cin && 16 <= H && H <= 63 && 2 <= D && D <= H);
    assert(0 < a && a < b && b < Eunit && c >= 1 && c <= 100);
    assert(yn > yd && yd > 0 && I(yn) <= I(4) * yd && radius(va) <= 8 && radius(vb) <= 8);
    Rat y = Rat(yn) / yd, beta = Rat(b) / Eunit;
    assert(beta * (y + Rat(1) / c) * (1 + Rat(1) / c) < Rat(8) / 3);
    assert(beta * (y + 256) < H * H);
    Medium med(H, D, y, argv[1]);
    std::ofstream f(argv[4]);
    assert(f);
    Basis{med, va}.first(Rat(a) / Eunit, argv[2]).write(f);
    std::cout << "  magnetic upper trial and exact Gram matrices OK" << std::endl;
    Basis{med, vb}.second(b, c, argv[3]).write(f);
    f.close();
    assert(f);
    std::cout << "  electric lower trial, residuals and tail bound OK" << std::endl;
}
