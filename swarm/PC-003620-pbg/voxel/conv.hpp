// Exact convolution on the lattice of triples of like parity, in a cube.
// All primality / root conditions used by the transforms are checked here.
#pragma once
#include "../arith.hpp"
struct Lattice {
    int N, count;
    std::vector<V3> points; // order by max norm, then lexicographic
    std::vector<int> ends;  // number of points of radius <= i
    std::vector<int> pos;   // points index -> convolution index
    std::vector<int> rank;  // convolution index -> points index
    int index(V3 g) const {
        assert(bcc(g));
        int h = N / 2;
        int x = (g[0] % N + N) % N, y = ((g[1] - g[0]) / 2 % h + h) % h,
            z = ((g[2] - g[0]) / 2 % h + h) % h;
        return (x * h + y) * h + z;
    }
    explicit Lattice(int R) {
        assert(R > 0 && R <= 255);
        N = 4;
        while (N <= 2 * R)
            N *= 2;
        count = N * (N / 2) * (N / 2);
        rank.assign(count, -1);
        for (int a = 0; a <= R; a++) {
            for (int x = -a; x <= a; x++)
                for (int y = -a; y <= a; y++)
                    for (int z = -a; z <= a; z++) {
                        V3 g{x, y, z};
                        if (radius(g) != a || !bcc(g))
                            continue;
                        int i = index(g);
                        assert(rank[i] == -1);
                        rank[i] = int(points.size());
                        pos.push_back(i);
                        points.push_back(g);
                    }
            ends.push_back(int(points.size()));
        }
    }
    int number(V3 g) const {
        int r = rank[index(g)];
        assert(r >= 0 && points[r] == g);
        return r;
    }
};

template <u32 p, u32 generator> struct Transform {
    static_assert(p < (u32(1) << 31));
    // Multiply by a known residue 0<=b<p. The approximate quotient
    // floor(a floor(2^32 b/p)/2^32) is exact or one too small.
    struct Twiddle {
        u32 b, f;
        explicit Twiddle(u32 b0 = 0) : b(b0), f(u32((u64(b0) << 32) / p)) {}
        u32 apply(u32 a) const {
            u32 q = u32((u64(a) * f) >> 32);
            u32 x = a * b - q * p; // unsigned wraparound is intentional
            return (x >= p) ? x - p : x;
        }
    };
    static u32 sum(u32 a, u32 b) {
        u32 x = a + b;
        return x >= p ? x - p : x;
    }
    static u32 sub(u32 a, u32 b) { return a >= b ? a - b : a + (p - b); }
    static u32 residue(I x) {
        I y = x % I(p);
        return u32(y < 0 ? y + p : y);
    }
    static u32 power(u32 x, u32 n) {
        u32 y = 1;
        for (; n; n >>= 1) {
            if (n & 1)
                y = u32(u64(y) * x % p);
            x = u32(u64(x) * x % p);
        }
        return y;
    }
    const Lattice& lat;
    std::vector<Twiddle> root, invroot, eps;
    Twiddle scale;
    Transform(const Lattice& l, const std::vector<I>& a) : lat(l) {
        for (u32 i = 2; u64(i) * i <= p; i++)
            assert(p % i != 0);
        int n = lat.N;
        assert((p - 1) % n == 0);
        u32 w = power(generator, (p - 1) / n);
        assert(power(w, n / 2) == p - 1);
        for (int j = 0; j < n; j++) {
            root.emplace_back(power(w, j));
            invroot.emplace_back(power(w, n - j));
        }
        scale = Twiddle(power(lat.count, p - 2));
        assert(scale.apply(lat.count) == 1);
        std::vector<u32> b(lat.count);
        for (int i = 0; i < int(a.size()); i++)
            b[lat.pos[i]] = residue(a[i]);
        transform<false>(b);
        eps.reserve(lat.count);
        for (u32 t : b)
            eps.emplace_back(t);
    }
    // Forward is decimation in frequency, inverse is decimation in time.
    // The order of the Fourier bins is bit reversed on each axis.
    template <bool inverse> void transform(std::vector<u32>& a) const {
        int n = lat.N;
        for (int stride = 1; stride < lat.count;) {
            int length = (stride == n * n / 4 ? n : n / 2);
            for (int d = (inverse ? 1 : length / 2); d >= 1 && d < length;
                 d = (inverse ? d * 2 : d / 2)) {
                for (int off = 0; off < lat.count; off += 2 * d * stride)
                    for (int j = 0; j < d; j++) {
                        Twiddle w = (inverse ? invroot : root)[j * (n / (2 * d))];
                        u32* x = a.data() + off + stride * j;
                        u32* y = x + stride * d;
                        for (int h = 0; h < stride; h++) {
                            u32 r = x[h], s = y[h];
                            if constexpr (inverse)
                                s = w.apply(s);
                            x[h] = sum(r, s);
                            y[h] = (inverse ? sub(r, s) : w.apply(sub(r, s)));
                        }
                    }
            }
            stride *= length;
        }
    }
    // Input is one component of one column of the electric trial.
    std::vector<u32> product(const std::vector<I>& v, int c) const {
        std::vector<u32> b(lat.count);
        for (int i = 0; i < int(v.size()) / 3; i++)
            b[lat.pos[i]] = residue(v[3 * i + c]);
        transform<false>(b);
        for (int i = 0; i < lat.count; i++)
            b[i] = eps[i].apply(b[i]);
        transform<true>(b);
        for (u32& x : b)
            x = scale.apply(x);
        return b;
    }
};
struct Convolution {
    static constexpr u32 p = 2013265921, q = 1811939329;
    const Lattice& lat;
    Transform<p, 31> t;
    Transform<q, 13> u;
    u32 ip;
    Convolution(const Lattice& l, const std::vector<I>& w)
        : lat(l), t(l, w), u(l, w), ip(u.power(p % q, q - 2)) {
        assert(u64(ip) * p % q == 1);
    }
    // The caller checks the l2 norm bounds for uniqueness in (-pq/2,pq/2).
    void apply(const std::vector<I>& input, std::vector<I>& output, int c) const {
        auto a = t.product(input, c), b = u.product(input, c);
        constexpr I pq = I(p) * q;
        for (int j = 0; j < int(output.size()) / 3; j++) {
            int i = lat.pos[j];
            u32 k = u32((u64(b[i]) + 2 * q - a[i]) * ip % q);
            I x = I(a[i]) + I(p) * k;
            output[3 * j + c] = x > pq / 2 ? x - pq : x;
        }
    }
};
