/*
 * Optional single-thread, contiguous radial sweeps for maxwell_sbe_bor.c.
 * Same finite differences, pole order, state layout, grid and output format.
 * Compile with -DROW_KERNEL -fopenmp-simd (no OpenMP parallel regions).
 * See compare_kernels.py for an A/B test using the original scalar loops.
 */
typedef struct {
    int nr, nz, nzp;
    double *ef, *gain;
} Sponge;

static inline int sponge_depth(int j, int nz, int nzp) {
    if (j < nzp) return nzp - j;
    if (j >= nz - nzp) return j - (nz - 1 - nzp);
    return 0;
}

static inline size_t sponge_offset(Sponge s, int j, int medium, int half) {
    return ((size_t)(2 * medium + half) * (s.nzp + 1) +
            sponge_depth(j, s.nz, s.nzp)) * s.nr;
}

static Sponge make_sponge(int nr, int nz, int nrp, int nzp, double sr, double sz, double n) {
    size_t count = 4u * (nzp + 1) * nr;
    Sponge s = {nr, nz, nzp, malloc(count * sizeof(double)), malloc(count * sizeof(double))};
    if (!s.ef || !s.gain || 2 * nzp >= nz) {
        fprintf(stderr, "Sponge allocation or length error\n");
        exit(1);
    }
    for (int med = 0; med < 2; ++med)
        for (int half = 0; half < 2; ++half)
            for (int j = 0; j <= nzp; ++j) {
                const size_t offset = sponge_offset(s, j, med, half);
                const double nloc = med ? n : 1.0;
                const double z = get_z_damp(j, nz, nzp, sz) / nloc;
                for (int i = 0; i < nr; ++i) {
                    const double d = z + get_r_damp(i + 0.5 * half, nr, nrp, sr) / nloc;
                    const double f = exp(-d);
                    s.ef[offset+i] = f;
                    s.gain[offset+i] = d > 0.0 ? (1.0 - f) / d : 1.0;
                }
            }
    return s;
}

/* The coupled implicit update first needs the sum of pole histories.
 * Transpose loop order within each radial row, keeping the sum in pole
 * order. The tangential origin constraints are imposed by the caller. */
static inline void advance_e_row(int n, int lo, size_t pitch, int poles,
        const PoleCoeff *restrict pc, double *restrict p, double *restrict current,
        double *restrict field, const double *restrict curl, const double *restrict jnl,
        const double *restrict df, const double *restrict gain, double alpha, double cprev,
        double coeff, double *restrict scratch) {
    if (!poles) {
        #pragma omp simd
        for (int i = lo; i < n; ++i)
            field[i] = field[i] * df[i] + coeff * (curl[i] - (jnl ? jnl[i] : 0.0)) * gain[i];
        return;
    }
    for (int i = lo; i < n; ++i) scratch[i] = 0.0;
    for (int m = 0; m < poles; ++m) {
        const size_t offset = m * pitch;
        #pragma omp simd
        for (int i = lo; i < n; ++i)
            scratch[i] += pc[m].d_J * current[offset+i] - pc[m].d_P * p[offset+i];
    }
    #pragma omp simd
    for (int i = lo; i < n; ++i) {
        double old = field[i];
        field[i] = (cprev * old + curl[i] - alpha * scratch[i] -
                    (jnl ? jnl[i] : 0.0)) * coeff * df[i];
        scratch[i] = field[i] + old;
    }
    for (int m = 0; m < poles; ++m) {
        const size_t offset = m * pitch;
        #pragma omp simd
        for (int i = lo; i < n; ++i) {
            double old = current[offset+i];
            double next = pc[m].a * old - pc[m].b * p[offset+i] + pc[m].c * scratch[i];
            p[offset+i] = (p[offset+i] + pc[m].dt_half * (next + old)) * df[i];
            current[offset+i] = next * df[i];
        }
    }
}
