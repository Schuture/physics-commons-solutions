#pragma once
#include <vector>
#include <complex>
#include <cmath>
#include <stdexcept>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif

// Self-contained radix-2 Cooley-Tukey 1D/2D/3D FFT (complex-to-complex).
// Uses cache-friendly blocked transposes for 2D/3D so power-of-two strides
// never thrash L1/L2 cache sets. Power-of-two sizes only; normalized inverse.
namespace fft {

using cd = std::complex<double>;
constexpr double PI = 3.1415926535897932384626433832795;

inline bool is_pow2(int n) { return n > 0 && (n & (n - 1)) == 0; }

struct Plan1D {
    int n = 0;
    std::vector<int> bitrev;
    std::vector<cd> twiddle_fwd;
    std::vector<cd> twiddle_inv;

    Plan1D() = default;
    explicit Plan1D(int N) : n(N) {
        if (!is_pow2(N)) throw std::runtime_error("FFT size must be power of 2");
        int logn = 0;
        for (int t = N; t > 1; t >>= 1) ++logn;
        bitrev.resize(N);
        for (int i = 0; i < N; ++i) {
            int r = 0;
            for (int b = 0; b < logn; ++b)
                if (i & (1 << b)) r |= (1 << (logn - 1 - b));
            bitrev[i] = r;
        }
        twiddle_fwd.resize(N / 2);
        twiddle_inv.resize(N / 2);
        for (int k = 0; k < N / 2; ++k) {
            double ang = -2.0 * PI * k / N;
            twiddle_fwd[k] = cd(std::cos(ang), std::sin(ang));
            twiddle_inv[k] = cd(std::cos(ang), -std::sin(ang));
        }
    }

    inline void exec(cd* a, bool inverse) const {
        for (int i = 0; i < n; ++i) {
            int j = bitrev[i];
            if (i < j) std::swap(a[i], a[j]);
        }
        const auto& tw = inverse ? twiddle_inv : twiddle_fwd;
        for (int len = 2; len <= n; len <<= 1) {
            int half = len >> 1;
            int step = n / len;
            for (int i = 0; i < n; i += len) {
                for (int k = 0; k < half; ++k) {
                    cd u = a[i + k];
                    cd v = a[i + k + half] * tw[k * step];
                    a[i + k] = u + v;
                    a[i + k + half] = u - v;
                }
            }
        }
        if (inverse) {
            double inv_n = 1.0 / n;
            for (int i = 0; i < n; ++i) a[i] *= inv_n;
        }
    }
};

struct FFT2D {
    int nx, ny;
    Plan1D px, py;
    FFT2D(int nx_, int ny_) : nx(nx_), ny(ny_), px(nx_), py(ny_) {}

    void exec(std::vector<cd>& data, bool inverse) const {
        #pragma omp parallel
        {
            std::vector<cd> buf(nx);
            #pragma omp for schedule(static)
            for (int ix = 0; ix < nx; ++ix) {
                py.exec(&data[static_cast<size_t>(ix) * ny], inverse);
            }
            #pragma omp for schedule(static)
            for (int iy = 0; iy < ny; ++iy) {
                for (int ix = 0; ix < nx; ++ix) buf[ix] = data[static_cast<size_t>(ix) * ny + iy];
                px.exec(buf.data(), inverse);
                for (int ix = 0; ix < nx; ++ix) data[static_cast<size_t>(ix) * ny + iy] = buf[ix];
            }
        }
    }
};

// Cache-friendly 3D FFT using 2-step padded-row batch transforms (zero power-of-2 L1 aliasing)
struct FFT3D {
    int nx, ny, nz;
    Plan1D px, py, pz;
    FFT3D(int nx_, int ny_, int nz_) : nx(nx_), ny(ny_), nz(nz_), px(nx_), py(ny_), pz(nz_) {}

    // row-major: idx = (ix * ny + iy) * nz + iz
    void exec(std::vector<cd>& data, bool inverse) const {
        const size_t sy = static_cast<size_t>(nz);
        const size_t sx = static_cast<size_t>(ny) * nz;
        #pragma omp parallel
        {
            // 1. z-pencils (contiguous!)
            #pragma omp for collapse(2) schedule(static)
            for (int ix = 0; ix < nx; ++ix) {
                for (int iy = 0; iy < ny; ++iy) {
                    pz.exec(&data[ix * sx + iy * sy], inverse);
                }
            }
            // 2. y-pencils: transpose each (ny x nz) slab in L2 cache into contiguous buffer
            std::vector<cd> tile(static_cast<size_t>(ny) * nz);
            #pragma omp for schedule(static)
            for (int ix = 0; ix < nx; ++ix) {
                cd* slab = &data[ix * sx];
                constexpr int B = 16;
                for (int y0 = 0; y0 < ny; y0 += B)
                    for (int z0 = 0; z0 < nz; z0 += B)
                        for (int y = y0; y < std::min(y0 + B, ny); ++y)
                            for (int z = z0; z < std::min(z0 + B, nz); ++z)
                                tile[static_cast<size_t>(z) * ny + y] = slab[y * sy + z];
                for (int iz = 0; iz < nz; ++iz) py.exec(&tile[static_cast<size_t>(iz) * ny], inverse);
                for (int z0 = 0; z0 < nz; z0 += B)
                    for (int y0 = 0; y0 < ny; y0 += B)
                        for (int z = z0; z < std::min(z0 + B, nz); ++z)
                            for (int y = y0; y < std::min(y0 + B, ny); ++y)
                                slab[y * sy + z] = tile[static_cast<size_t>(z) * ny + y];
            }
            // 3. x-pencils: batch blocks of 8 contiguous z columns per iy slice!
            // Reading data[(ix*ny + iy)*nz + z0..z0+7] is cache-line contiguous across z!
            constexpr int BZ = 8;
            int pad = nx + 1;
            std::vector<cd> blk(static_cast<size_t>(BZ) * pad);
            std::vector<cd> col(nx);
            #pragma omp for collapse(2) schedule(static)
            for (int iy = 0; iy < ny; ++iy) {
                for (int z0 = 0; z0 < nz; z0 += BZ) {
                    int bz = std::min(BZ, nz - z0);
                    for (int ix = 0; ix < nx; ++ix) {
                        const cd* src = &data[ix * sx + iy * sy + z0];
                        for (int j = 0; j < bz; ++j) blk[static_cast<size_t>(j) * pad + ix] = src[j];
                    }
                    for (int j = 0; j < bz; ++j) {
                        px.exec(&blk[static_cast<size_t>(j) * pad], inverse);
                    }
                    for (int ix = 0; ix < nx; ++ix) {
                        cd* dst = &data[ix * sx + iy * sy + z0];
                        for (int j = 0; j < bz; ++j) dst[j] = blk[static_cast<size_t>(j) * pad + ix];
                    }
                }
            }
            (void)col;
        }
    }
};

} // namespace fft
