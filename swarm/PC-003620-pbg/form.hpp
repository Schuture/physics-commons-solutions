#pragma once
#include "arith.hpp"
#include <boost/multiprecision/cpp_int.hpp>
using Big = boost::multiprecision::cpp_int;
using std::vector;
constexpr int L = 7, m = 3 * L, na = 4, nr = 10, np = 35;
constexpr V3 low[L] = {{0, 0, 0},   {-2, 0, 0},  {0, -2, 0}, {-1, -1, -1},
                       {-1, -1, 1}, {-1, 1, -1}, {-1, 1, 1}};
inline V3 plus3(V3 a, V3 b) {
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}
struct Exponents {
    V3 e[np];
    int id[5][5][5];
    Exponents() {
        int n = 0;
        for (int d = 0; d <= 4; d++)
            for (int i = d; i >= 0; i--)
                for (int j = d - i; j >= 0; j--) {
                    int k = d - i - j;
                    id[i][j][k] = n;
                    e[n++] = {i, j, k};
                }
        assert(n == np);
    }
    int add(int i, int j) const {
        V3 z = plus3(e[i], e[j]);
        return id[z[0]][z[1]][z[2]];
    }
};
inline const Exponents xp;
struct Polynomial {
    // Matrix coefficients with common denominator scale * 2^136.
    Big scale = 1;
    vector<Big> a;
    Polynomial() : a(np * m * m) {}
    Big& at(int d, int i, int j) { return a[(d * m + i) * m + j]; }
};
