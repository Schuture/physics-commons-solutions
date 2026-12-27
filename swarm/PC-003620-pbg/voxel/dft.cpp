// Normalized, forward radix-2 transform. Integers represent multiples of 2^-46.
// Uses a cosine table (including arguments for the sine) supplied by moments.py.
#include <cassert>
#include <cstdio>
#include <vector>
#include <cstdint>
using namespace std;
using I = int64_t;
using Z = __int128;
const I unit = I(1) << 46;
struct Pair {
    I a, b;
};
int main() {
    int n;
    assert(fread(&n, 4, 1, stdin) == 1 && n >= 4 && n <= 256 && (n & (n - 1)) == 0);
    vector<I> cs(n);
    assert(fread(cs.data(), 8, n, stdin) == size_t(n));
    int L = n * n * n;
    vector<unsigned char> m(L);
    assert(fread(m.data(), 1, L, stdin) == size_t(L));
    vector<Pair> a(L);
    for (int i = 0; i < L; i++) {
        assert(m[i] <= 1);
        a[i] = {unit * m[i], 0};
    }
    vector<int> rev(n);
    for (int i = 1; i < n; i++)
        rev[i] = (rev[i / 2] >> 1) + (i % 2) * (n / 2);
    for (int s = 1; s < L; s *= n)
        for (int b = 0; b < L; b += s * n)
            for (int u = 0; u < s; u++) {
                Pair v[256];
                for (int i = 0; i < n; i++)
                    v[i] = a[b + u + s * rev[i]];
                for (int d = 1; d < n; d *= 2)
                    for (int j = 0; j < d; j++) {
                        int k = j * (n / (2 * d));
                        I re = cs[k], im = cs[(k + n / 4) % n];
                        for (int i = j; i < n; i += 2 * d) {
                            auto [x, y] = v[i];
                            auto [z, w] = v[i + d];
                            Z r = Z(re) * z - Z(im) * w, t = Z(re) * w + Z(im) * z;
                            v[i] = {I((Z(x) * unit + r) / (2 * unit)),
                                    I((Z(y) * unit + t) / (2 * unit))};
                            v[i + d] = {I((Z(x) * unit - r) / (2 * unit)),
                                        I((Z(y) * unit - t) / (2 * unit))};
                        }
                    }
                for (int i = 0; i < n; i++)
                    a[b + u + s * i] = v[i];
            }
    vector<I> out(L);
    for (int i = 0; i < L; i++)
        out[i] = a[i].a;
    assert(fwrite(out.data(), 8, L, stdout) == size_t(L));
}
