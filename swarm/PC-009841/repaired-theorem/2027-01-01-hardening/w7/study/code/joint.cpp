// Fixed-point replay of *all* retained joint probabilities. No floating
// arithmetic, LAPACK, BLAS, or assumptions on singular values from LAPACK.
// See eq:w7jointcheck. g++ supports signed 128-bit integers on x86-64.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>

namespace {
using word = std::int64_t;
using wide = __int128;
constexpr int max_m = 18;
constexpr int max_n = 140;
constexpr int limb_bits = 56;
constexpr wide M = wide(1) << limb_bits;
constexpr wide S = M*M;
constexpr int dim = max_m*max_m;

// A fixed scalar (a M + b) / S. Split uses truncation toward zero, so
// |b| < M for either sign. Guard the limbs even in the debug replay.
struct Real {
    word a, b;
    wide units() const { return a*M + b; }
};
Real split(wide z) {
    assert(-64*S < z && z < 64*S);
    return {word(z/M), word(z%M)};
}
wide product(Real x, Real y) {
    // Discard b*b'/S, truncate the cross term. Error < 2 in units 1/S.
    return wide(x.a)*y.a + (wide(x.a)*y.b + wide(x.b)*y.a)/M;
}
struct Complex { Real x, y; };

// Return one dot product, with an optional complex conjugation on the left.
template<bool adjoint>
Complex dot(const Complex* a, const Complex* b, int h) {
    wide x = 0, y = 0;
    for (int l=0; l<h; ++l) {
        const auto& p = a[l];
        const auto& q = b[l];
        x += product(p.x, q.x) + (adjoint ? 1 : -1)*product(p.y, q.y);
        y += product(p.x, q.y) + (adjoint ? -1 : 1)*product(p.y, q.x);
    }
    return {split(x), split(y)};
}

Real inner(const Complex* a, const Complex* b, int h) {
    wide z = 0;
    for (int i=0; i<h*h; ++i)
        z += product(a[i].x, b[i].x) + product(a[i].y, b[i].y);
    return split(z);
}
void series(int m, int mask, int n, const Complex* D, Real u, Real c, wide* row) {
    row[0] = c.units();
    if (!mask || !n) return;
    int ix[max_m], h = 0;
    for (int i=0; i<m; ++i) if (mask & (1<<i)) ix[h++] = i;
    Complex cols[dim], gram_t[dim], a[dim], b[dim];
    Complex *prev = a, *curr = b;
    for (int i=0; i<h; ++i)
        for (int j=0; j<h; ++j)
            cols[i*h+j] = D[ix[j]*m+ix[i]];
    // Compute the compressed Gram and store a transposed copy for dot().
    for (int i=0; i<h; ++i) for (int j=0; j<h; ++j) {
        const Complex t = dot<true>(cols+i*h, cols+j*h, h);
        gram_t[j*h+i] = curr[i*h+j] = {split(product(t.x,u)), split(product(t.y,u))};
        prev[i*h+j] = {split((i==j)*S), split(0)};
    }
    Real p[max_n+1], v[max_n+1];
    for (int r=1; 2*r-1<=n; ++r) {
        // Compute G^r once for two traces. Rounding need not preserve Hermiticity.
        if (r>1) for (int i=0; i<h; ++i) for (int j=0; j<h; ++j)
            curr[i*h+j] = dot<false>(prev+i*h, gram_t+j*h, h);
        p[2*r-1] = inner(prev, curr, h);
        if (2*r<=n) p[2*r] = inner(curr, curr, h);
        std::swap(prev, curr);
    }
    v[0] = c;
    for (int j=1; j<=n; ++j) {
        wide z = 0;
        for (int l=1; l<=j; ++l)
            z += product(p[l], v[j-l]);
        row[j] = z/(2*j);
        v[j] = split(row[j]);
    }
}

// Exact floor of S times a nonnegative binary64 number bounded by 2.
wide binary_floor(const double* d) {
    static_assert(sizeof(double)==8 && std::numeric_limits<double>::is_iec559);
    std::uint64_t bits;
    std::memcpy(&bits, d, 8);
    if (!(bits<<1)) return 0; // includes negative zero
    assert(bits <= (std::uint64_t(1024)<<52));
    const int power = int(bits>>52) - 1023 - 52 + 2*limb_bits;
    if (power < -52) return 0; // includes every subnormal
    const wide hidden = wide(1)<<52;
    const wide mantissa = hidden + (bits & (hidden-1));
    return power<0 ? (mantissa>>(-power)) : (mantissa<<power);
}
} // namespace

// Input words store u, c, then real and imaginary components in row-major
// order. Optional full output for small exact regression tests.
extern "C" void joint(int m, int n, const word* inputs, const double* target,
                      word* difference, word* replay) {
    assert(m>=1 && m<=max_m && n>=0 && n<=max_n);
    auto take = [&]() {
        wide value = inputs[0]*M + inputs[1];
        inputs += 2;
        assert(-2*S <= value && value <= 2*S);
        return split(value);
    };
    Real u=take(), c=take();
    Complex D[dim];
    for (int i=0; i<m*m; ++i) D[i] = {take(), take()};
    const int length = (1<<m)*(n+1);
    std::vector<wide> values(length);
    for (int mask=0; mask<(1<<m); ++mask)
        series(m, mask, n, D, u, c, values.data()+mask*(n+1));
    for (int i=0; i<m; ++i) {
        const int step = (1<<i)*(n+1);
        for (int base=0; base<length; base+=2*step) for (int j=0; j<step; ++j) {
            wide& z = values[base+step+j];
            if (__builtin_sub_overflow(z, values[base+j], &z)) std::abort();
        }
    }
    wide delta = 0;
    for (int i=0; i<length; ++i) {
        const wide z = values[i];
        Real r = split(z);
        if (replay) { replay[2*i] = r.a; replay[2*i+1] = r.b; }
        const wide x = z - binary_floor(target+i);
        if (__builtin_add_overflow(delta, x<0 ? -x : x, &delta)) std::abort();
    }
    Real e = split(delta);
    difference[0] = e.a;
    difference[1] = e.b;
}
