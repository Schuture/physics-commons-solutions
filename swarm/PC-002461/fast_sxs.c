#include <stdint.h>
#include <stddef.h>

void unshuffle_u64(const uint64_t *b, uint64_t *a, size_t n,
                   const uint8_t *widths, size_t n_widths) {
    for (size_t k = 0; k < n; k++) a[k] = 0ULL;
    uint64_t b_bit = 0ULL;
    uint32_t mask_shift = 0;
    for (size_t wi = 0; wi < n_widths; wi++) {
        uint32_t w = widths[n_widths - 1 - wi];
        uint64_t mask = (w == 64) ? ~0ULL : ((1ULL << w) - 1ULL);
        for (size_t k = 0; k < n; k++) {
            uint64_t b_idx = b_bit >> 6;
            uint32_t b_rem = (uint32_t)(b_bit & 63ULL);
            uint64_t val = (b[b_idx] >> b_rem) & mask;
            if (b_rem + w > 64) {
                val |= ((b[b_idx + 1] << (64 - b_rem)) & mask);
            }
            a[k] |= (val << mask_shift);
            b_bit += w;
        }
        mask_shift += w;
    }
}

void xor_reverse_2d(uint64_t *u, size_t n_rows, size_t n_cols) {
    // u is row-major (n_rows, n_cols); XOR along axis 0
    for (size_t i = 1; i < n_rows; i++) {
        uint64_t *prev = u + (i - 1) * n_cols;
        uint64_t *curr = u + i * n_cols;
        for (size_t j = 0; j < n_cols; j++) {
            curr[j] ^= prev[j];
        }
    }
}

void diff_reverse_2d(double *u, size_t n_rows, size_t n_cols) {
    // u is row-major (n_rows, n_cols); a_out[i] = a_out[i-1] - a_in[i]
    for (size_t i = 1; i < n_rows; i++) {
        double *prev = u + (i - 1) * n_cols;
        double *curr = u + i * n_cols;
        for (size_t j = 0; j < n_cols; j++) {
            curr[j] = prev[j] - curr[j];
        }
    }
}
