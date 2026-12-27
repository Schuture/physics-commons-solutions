// Exact Bernstein cover of three tetrahedra. Compile with -DSEARCH to
// generate candidate trees using LAPACK. The verifier has no float step.
#include "form.hpp"
#include <cassert>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#ifdef SEARCH
#include <cmath>
extern "C" void dsyev_(const char*, const char*, const int*, double*, const int*, double*, double*,
                       const int*, int*);
#endif
constexpr int prec = 38, zp = 24, rmax = 12;
constexpr I bound = I(1) << 46;
using Point = V3;
using Tet = std::array<Point, 4>;
using Multi = std::array<int, 4>;
struct Matrix {
    I a[m][m];
};
using Net = std::array<Matrix, np>;
Multi multi(int u) {
    auto v = xp.e[u];
    return {4 - v[0] - v[1] - v[2], v[0], v[1], v[2]};
}
int number(Multi d) {
    return xp.id[d[1]][d[2]][d[3]];
}

// Exact homogenization via expansion of four linear factors.
// Each Bernstein matrix is rounded to a Loewner lower bound.
std::unique_ptr<Net> initial(Polynomial& p, const Tet& v, V3 k8) {
    int weight[np][np] = {}, count[np] = {};
    for (int d = 0; d < np; d++) {
        int type[4] = {3, 3, 3, 3}, n = 0;
        for (int j = 0; j < 3; j++)
            for (int i = 0; i < xp.e[d][j]; i++)
                type[n++] = j;
        for (int s = 0; s < 256; s++) {
            Multi t = {};
            int w = 1;
            for (int i = 0; i < 4; i++) {
                int b = (s >> (2 * i)) & 3;
                t[b]++;
                int c = type[i];
                w *= c == 3 ? 8 : v[b][c] - k8[c];
            }
            int u = number(t);
            if (!d)
                count[u]++;
            weight[u][d] += w;
        }
    }
    auto a = std::make_unique<Net>();
    for (int u = 0; u < np; u++) {
        assert(count[u] > 0);
        Big den = (p.scale * count[u]) << (136 + 12 - prec);
        for (int i = 0; i < m; i++)
            for (int j = 0; j <= i; j++) {
                Big z = 0;
                for (int d = 0; d < np; d++)
                    z += p.at(d, i, j) * weight[u][d];
                z /= den; // toward zero
                if (i == j)
                    z -= m;
                assert(z > -bound && z < bound);
                (*a)[u].a[i][j] = (*a)[u].a[j][i] = z.convert_to<I>();
            }
    }
    return a;
}
// Replace vertex a by the midpoint of a,b using the symmetric multi-affine
// representation of the Bernstein net.
std::unique_ptr<Net> child(const Net& v, int a, int b) {
    auto w = std::make_unique<Net>();
    constexpr int bin[5][5] = {{1}, {1, 1}, {1, 2, 1}, {1, 3, 3, 1}, {1, 4, 6, 4, 1}};
    for (int u = 0; u < np; u++) {
        Multi d = multi(u);
        int n = d[a];
        if (n == 0) {
            (*w)[u] = v[u];
            continue;
        }
        int idx[5];
        for (int h = 0; h <= n; h++) {
            Multi t = d;
            t[a] -= h;
            t[b] += h;
            idx[h] = number(t);
        }
        for (int i = 0; i < m; i++)
            for (int j = 0; j <= i; j++) {
                I s = 0;
                for (int h = 0; h <= n; h++)
                    s += v[idx[h]].a[i][j] * bin[n][h];
                I z = s / (1 << n) - (i == j ? m : 0);
                assert(-bound < z && z < bound);
                (*w)[u].a[i][j] = (*w)[u].a[j][i] = z;
            }
    }
    return w;
}
using Witness = std::array<int32_t, m * rmax>;
// Check a common r-dimensional restriction of all 35 coefficients.
// Rounding error per entry is below one at each of the two divisions.
// A downward diagonal shift by the dimension encloses it in Loewner order.
bool check(const Net& v, int r, const Witness& x) {
    for (int t = 0; t < m * r; t++)
        if (x[t] < -(1 << zp) || x[t] > (1 << zp))
            return false;
    for (const Matrix& a : v) {
        Z y[m][rmax];
        for (int i = 0; i < m; i++)
            for (int j = 0; j < r; j++) {
                Z z = 0;
                for (int t = 0; t < m; t++)
                    z += Z(a.a[i][t]) * x[t * r + j];
                y[i][j] = z;
            }
        I b[rmax][rmax];
        for (int i = 0; i < r; i++)
            for (int j = 0; j <= i; j++) {
                Z z = 0;
                for (int t = 0; t < m; t++)
                    z += Z(x[t * r + i]) * y[t][j];
                b[i][j] = I(z / (Z(1) << (2 * zp))) - (i == j ? r : 0);
            }
        for (int t = 0; t < r; t++) {
            I pivot = b[t][t];
            if (pivot <= 0)
                return false;
            for (int i = t + 1; i < r; i++)
                for (int j = t + 1; j <= i; j++) {
                    Z z = Z(b[i][j]) - Z(b[i][t]) * b[j][t] / pivot - (i == j ? r : 0);
                    if (z <= -(Z(1) << 59) || z >= (Z(1) << 59))
                        return false;
                    b[i][j] = I(z);
                }
        }
    }
    return true;
}
#ifdef SEARCH
std::ofstream output;
Witness candidate(const Net& v, int r) {
    double a[m * m] = {}, ev[m], w[4096];
    for (const auto& z : v)
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++)
                a[i * m + j] += double(z.a[i][j]);
    int info, nw = 4096;
    dsyev_("V", "U", &m, a, &m, ev, w, &nw, &info);
    assert(info == 0);
    Witness x = {};
    for (int i = 0; i < m; i++)
        for (int j = 0; j < r; j++)
            x[i * r + j] = int32_t(std::llround(a[(m - r + j) * m + i] * (1 << zp)));
    return x;
}
using Box = std::array<std::array<double, 3>, 4>;
#else
std::ifstream input;
struct Box {};
#endif
#ifndef PAIR_SEARCH
int leaves = 0, deep = 0;
void walk(const Net& v, int r, int depth, const Box& b) {
    assert(depth < 64);
    int lo, hi;
#ifdef SEARCH
    auto x = candidate(v, r);
    if (check(v, r, x)) {
        output.put(0);
        output.write(reinterpret_cast<const char*>(x.data()), 4 * m * r);
        leaves++;
        deep = std::max(deep, depth);
        return;
    }
    lo = 0;
    hi = 1;
    double longest = -1;
    for (int i = 0; i < 4; i++)
        for (int j = i + 1; j < 4; j++) {
            double s = 0;
            for (int z = 0; z < 3; z++)
                s += (b[i][z] - b[j][z]) * (b[i][z] - b[j][z]);
            if (s > longest) {
                longest = s;
                lo = i;
                hi = j;
            }
        }
    if (depth >= 55) {
        std::cerr << "unresolved near ";
        for (double u : b[0])
            std::cerr << u << " ";
        std::cerr << std::endl;
        std::exit(1);
    }
    output.put(char(4 * lo + hi));
#else
    int h = input.get();
    assert(0 <= h && h < 16);
    if (h == 0) {
        Witness x = {};
        input.read(reinterpret_cast<char*>(x.data()), 4 * m * r);
        assert(input.good() && check(v, r, x));
        leaves++;
        deep = std::max(deep, depth);
        return;
    }
    lo = h / 4;
    hi = h % 4;
    assert(lo < hi);
#endif
    for (int turn = 0; turn < 2; turn++) {
        int a = turn ? hi : lo, c = turn ? lo : hi;
        Box u = b;
#ifdef SEARCH
        for (int i = 0; i < 3; i++)
            u[a][i] = (b[a][i] + b[c][i]) / 2;
#endif
        auto w = child(v, a, c);
        walk(*w, r, depth + 1, u);
    }
}
int main(int argc, char** argv) {
    assert(argc == 6 || argc == 9);
    std::ifstream f(argv[1]);
    V3 k8;
    for (int j = 0; j < 3; j++)
        k8[j] = std::stoi(argv[j + 3]);
    assert(radius(k8) <= 8);
#ifdef SEARCH
    output.open(argv[2], std::ios::binary);
    assert(output);
#else
    input.open(argv[2], std::ios::binary);
    assert(input);
#endif
    // Coordinates here are multiplied by eight.
    constexpr Point O = {0, 0, 0}, X = {8, 0, 0}, W = {8, 4, 0}, U = {8, 2, 2}, A = {4, 4, 4},
                    K = {6, 6, 0};
    constexpr Tet cells[] = {{O, X, W, U}, {O, W, U, A}, {O, W, A, K}};
    for (int side = 0; side < 2; side++) {
        if (argc == 9 && side) {
            for (int j = 0; j < 3; j++)
                k8[j] = std::stoi(argv[j + 6]);
            assert(radius(k8) <= 8);
        }
        Polynomial p;
        f >> p.scale;
        assert(f && p.scale >= 1);
        for (auto& a : p.a) {
            f >> a;
            assert(f);
        }
        int r = side ? 2 * L - 2 : L + 2;
        assert(r <= rmax);
        leaves = deep = 0;
        for (const Tet& t : cells) {
            auto w = initial(p, t, k8);
            Box b = {};
#ifdef SEARCH
            for (int i = 0; i < 4; i++)
                for (int j = 0; j < 3; j++)
                    b[i][j] = t[i][j] / 8.0;
#endif
            walk(*w, r, 0, b);
        }
        std::cout << "Bernstein cover  rank=" << r << "  leaves=" << leaves << "  max depth=" << deep
                  << " OK" << std::endl;
    }
#ifdef SEARCH
    output.close();
    assert(output);
#else
    assert(input.peek() == EOF);
#endif
}
#endif
