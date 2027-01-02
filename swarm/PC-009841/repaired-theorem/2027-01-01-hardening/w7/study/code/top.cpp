// Lower enclosures of K^steps from every initial mask. The caller supplies
// floor(2^62 H[t,s]) for the posterior on each flip fiber. See eq:w7top.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <vector>

using word = std::uint64_t;
using product = unsigned __int128;
constexpr word unit = word(1) << 62;

extern "C" void top(int m, int steps, const word* H, word* output) {
    assert(m>=1 && m<=10 && steps>=0 && steps<=m*m);
    const int n = 1<<m;
    std::vector<word> p(n), q(n);
    for (int t=0; t<n; ++t) {
        word den = 0;
        for (int j=0; j<=m; ++j) {
            word x = H[(m+1)*t+j];
            assert(x<=unit);
            den += x;
            assert(den<=unit);
        }
    }
    for (int start=0; start<n; ++start) {
        std::fill(p.begin(), p.end(), 0);
        p[start] = unit;
        for (int k=0; k<steps; ++k) {
            std::fill(q.begin(), q.end(), 0);
            for (int t=0; t<n; ++t) {
                word other = 0;
                for (int i=0; i<m; ++i) other += p[t^(1<<i)];
                word z = p[t]/2 + other/(2*m);
                const word* row = H+t*(m+1);
                q[t] += (product(z)*row[0])>>62;
                for (int i=0; i<m; ++i) q[t^(1<<i)] += (product(z)*row[i+1])>>62;
            }
            p.swap(q);
        }
        std::copy(p.begin(), p.end(), output+start*n);
    }
}
