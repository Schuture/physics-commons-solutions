/*
 * spchol_z.c: Single-threaded sparse complex Hermitian LDL^H factorization,
 * triangular solve, Takahashi selected inversion, and IEEE-754 directed-rounding
 * certified Gershgorin residual bound for positive definiteness verification.
 *
 * Compile:
 *   gcc -O2 -frounding-math -ffp-contract=off -shared -fPIC -o libspchol_z.so spchol_z.c -lm
 *
 * Convention:
 *   Symmetric/Hermitian matrix A (after permutation P*M*P^T) is stored as
 *   lower-triangular CSC (rowind[p] >= col j, sorted ascending within each col),
 *   so Li[Lp[j]] == j is always the diagonal entry.
 *   Factors satisfy A = L * diag(D) * L^H with L unit lower triangular and D real.
 */

#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <fenv.h>
#include <stdint.h>

#pragma STDC FENV_ACCESS ON

typedef struct {
    int n;
    int nnzL;
    int *perm;      /* perm[new_i] = old_i */
    int *iperm;     /* iperm[old_i] = new_i */
    int *parent;    /* etree */
    int *Lp;        /* size n+1 */
    int *Li;        /* size nnzL */
    double *Lx_re;  /* size nnzL */
    double *Lx_im;  /* size nnzL */
    double *D;      /* size n */
    double *Zx_re;  /* size nnzL (selected inverse lower triangle) */
    double *Zx_im;  /* size nnzL */
    /* Workspace */
    double *w_re;   /* size n */
    double *w_im;   /* size n */
    int *head;      /* size n */
    int *next;      /* size n */
    int *pos;       /* size n */
    int *idx_buf;   /* size n */
    /* Fast map from original lower-tri CSC entry p_orig -> slot in L (size nnz_orig) */
    int nnz_orig;
    int *orig_to_L; /* size nnz_orig */
} SpCholZ;

static int cmp_int(const void *a, const void *b) {
    int ia = *(const int *)a;
    int ib = *(const int *)b;
    return (ia > ib) - (ia < ib);
}

/* Compute elimination tree and exact lower-triangle column pattern of L
 * from permuted upper-triangular CSC (rows < col). */
SpCholZ *spchol_create(
    int n,
    int nnz_orig,
    const int *orig_colptr,
    const int *orig_rowind,
    const int *perm
) {
    SpCholZ *ctx = (SpCholZ *)calloc(1, sizeof(SpCholZ));
    if (!ctx) return NULL;
    ctx->n = n;
    ctx->nnz_orig = nnz_orig;
    ctx->perm = (int *)malloc((size_t)n * sizeof(int));
    ctx->iperm = (int *)malloc((size_t)n * sizeof(int));
    ctx->parent = (int *)malloc((size_t)n * sizeof(int));
    ctx->Lp = (int *)malloc((size_t)(n + 1) * sizeof(int));
    ctx->D = (double *)malloc((size_t)n * sizeof(double));
    ctx->w_re = (double *)calloc((size_t)n, sizeof(double));
    ctx->w_im = (double *)calloc((size_t)n, sizeof(double));
    ctx->head = (int *)malloc((size_t)n * sizeof(int));
    ctx->next = (int *)malloc((size_t)n * sizeof(int));
    ctx->pos = (int *)malloc((size_t)n * sizeof(int));
    ctx->idx_buf = (int *)malloc((size_t)n * sizeof(int));
    ctx->orig_to_L = (int *)malloc((size_t)(nnz_orig > 0 ? nnz_orig : 1) * sizeof(int));

    for (int i = 0; i < n; i++) {
        ctx->perm[i] = perm[i];
        ctx->iperm[perm[i]] = i;
    }

    /* Build permuted strictly-upper CSC (Ap, Ai): for each new col j, all new rows i < j */
    int *up_cnt = (int *)calloc((size_t)n, sizeof(int));
    for (int old_j = 0; old_j < n; old_j++) {
        int nj = ctx->iperm[old_j];
        for (int p = orig_colptr[old_j]; p < orig_colptr[old_j + 1]; p++) {
            int old_i = orig_rowind[p];
            int ni = ctx->iperm[old_i];
            if (ni == nj) continue;
            int hi = (ni > nj) ? ni : nj;
            up_cnt[hi]++;
        }
    }
    int *Up = (int *)malloc((size_t)(n + 1) * sizeof(int));
    Up[0] = 0;
    for (int j = 0; j < n; j++) Up[j + 1] = Up[j] + up_cnt[j];
    int nnz_up = Up[n];
    int *Ui = (int *)malloc((size_t)(nnz_up > 0 ? nnz_up : 1) * sizeof(int));
    int *cur = (int *)malloc((size_t)n * sizeof(int));
    memcpy(cur, Up, (size_t)n * sizeof(int));
    for (int old_j = 0; old_j < n; old_j++) {
        int nj = ctx->iperm[old_j];
        for (int p = orig_colptr[old_j]; p < orig_colptr[old_j + 1]; p++) {
            int old_i = orig_rowind[p];
            int ni = ctx->iperm[old_i];
            if (ni == nj) continue;
            int lo = (ni < nj) ? ni : nj;
            int hi = (ni > nj) ? ni : nj;
            Ui[cur[hi]++] = lo;
        }
    }

    /* Elimination tree (Davis cs_etree on upper triangle) */
    int *anc = (int *)malloc((size_t)n * sizeof(int));
    for (int j = 0; j < n; j++) {
        ctx->parent[j] = -1;
        anc[j] = -1;
        for (int p = Up[j]; p < Up[j + 1]; p++) {
            int i = Ui[p];
            while (i != -1 && i < j) {
                int inext = anc[i];
                anc[i] = j;
                if (inext == -1) ctx->parent[i] = j;
                i = inext;
            }
        }
    }

    /* Symbolic row counts -> column counts of L via exact ereach (row-by-row) */
    /* First compute row pattern of L (strictly lower cols < i) for each row i,
     * and simultaneously count column sizes col_cnt[k] (including diagonal). */
    int *col_cnt = (int *)malloc((size_t)n * sizeof(int));
    for (int k = 0; k < n; k++) col_cnt[k] = 1; /* diagonal */
    int *flag = (int *)malloc((size_t)n * sizeof(int));
    for (int k = 0; k < n; k++) flag[k] = -1;
    int *stk = (int *)malloc((size_t)n * sizeof(int));

    for (int i = 0; i < n; i++) {
        int top = 0;
        flag[i] = i;
        for (int p = Up[i]; p < Up[i + 1]; p++) {
            int k = Ui[p];
            while (k != -1 && flag[k] != i) {
                stk[top++] = k;
                flag[k] = i;
                k = ctx->parent[k];
            }
        }
        for (int t = 0; t < top; t++) {
            col_cnt[stk[t]]++;
        }
    }

    /* Allocate Lp and Li */
    ctx->Lp[0] = 0;
    for (int k = 0; k < n; k++) ctx->Lp[k + 1] = ctx->Lp[k] + col_cnt[k];
    ctx->nnzL = ctx->Lp[n];
    ctx->Li = (int *)malloc((size_t)ctx->nnzL * sizeof(int));
    ctx->Lx_re = (double *)calloc((size_t)ctx->nnzL, sizeof(double));
    ctx->Lx_im = (double *)calloc((size_t)ctx->nnzL, sizeof(double));
    ctx->Zx_re = (double *)calloc((size_t)ctx->nnzL, sizeof(double));
    ctx->Zx_im = (double *)calloc((size_t)ctx->nnzL, sizeof(double));

    /* Fill Li: since we sweep i = 0..n-1 in increasing order, each column k receives
     * row indices i in strictly increasing order! Diagonal k is placed at Lp[k] first. */
    for (int k = 0; k < n; k++) {
        ctx->Li[ctx->Lp[k]] = k;
        cur[k] = ctx->Lp[k] + 1;
        flag[k] = -1;
    }
    for (int i = 0; i < n; i++) {
        int top = 0;
        flag[i] = i;
        for (int p = Up[i]; p < Up[i + 1]; p++) {
            int k = Ui[p];
            while (k != -1 && flag[k] != i) {
                stk[top++] = k;
                flag[k] = i;
                k = ctx->parent[k];
            }
        }
        for (int t = 0; t < top; t++) {
            int k = stk[t];
            ctx->Li[cur[k]++] = i;
        }
    }

    /* Precompute mapping from each original lower-tri CSC entry to its slot in L */
    for (int old_j = 0; old_j < n; old_j++) {
        int nj = ctx->iperm[old_j];
        for (int p = orig_colptr[old_j]; p < orig_colptr[old_j + 1]; p++) {
            int old_i = orig_rowind[p];
            int ni = ctx->iperm[old_i];
            int lo = (ni < nj) ? ni : nj;
            int hi = (ni > nj) ? ni : nj;
            /* binary search hi in Li[Lp[lo] .. Lp[lo+1]-1] */
            int a = ctx->Lp[lo], b = ctx->Lp[lo + 1] - 1, found = -1;
            while (a <= b) {
                int mid = (a + b) >> 1;
                int v = ctx->Li[mid];
                if (v == hi) { found = mid; break; }
                if (v < hi) a = mid + 1; else b = mid - 1;
            }
            /* encode sign of conjugation: if ni < nj (swapped), store ~found (negative) */
            ctx->orig_to_L[p] = (ni >= nj) ? found : -(found + 1);
        }
    }

    free(up_cnt);
    free(Up);
    free(Ui);
    free(cur);
    free(anc);
    free(col_cnt);
    free(flag);
    free(stk);
    return ctx;
}

void spchol_free(SpCholZ *ctx) {
    if (!ctx) return;
    free(ctx->perm);
    free(ctx->iperm);
    free(ctx->parent);
    free(ctx->Lp);
    free(ctx->Li);
    free(ctx->Lx_re);
    free(ctx->Lx_im);
    free(ctx->D);
    free(ctx->Zx_re);
    free(ctx->Zx_im);
    free(ctx->w_re);
    free(ctx->w_im);
    free(ctx->head);
    free(ctx->next);
    free(ctx->pos);
    free(ctx->idx_buf);
    free(ctx->orig_to_L);
    free(ctx);
}

int spchol_nnzL(const SpCholZ *ctx) {
    return ctx->nnzL;
}

int spchol_max_col(const SpCholZ *ctx) {
    int mx = 0;
    for (int j = 0; j < ctx->n; j++) {
        int c = ctx->Lp[j + 1] - ctx->Lp[j];
        if (c > mx) mx = c;
    }
    return mx;
}

/* Scatter original lower-triangle CSC matrix (with optional real diagonal shift: M - shift*I)
 * into a flat lower-triangle array aligned with L's pattern (a_re, a_im of size nnzL). */
static void scatter_orig_to_L(
    const SpCholZ *ctx,
    const double *val_re,
    const double *val_im,
    double shift,
    double *a_re,
    double *a_im
) {
    int n = ctx->n;
    memset(a_re, 0, (size_t)ctx->nnzL * sizeof(double));
    memset(a_im, 0, (size_t)ctx->nnzL * sizeof(double));
    for (int p = 0; p < ctx->nnz_orig; p++) {
        int code = ctx->orig_to_L[p];
        if (code >= 0) {
            a_re[code] += val_re[p];
            a_im[code] += val_im[p];
        } else {
            int slot = -(code + 1);
            a_re[slot] += val_re[p];
            a_im[slot] -= val_im[p]; /* conjugate when swapped across diagonal */
        }
    }
    if (shift != 0.0) {
        for (int j = 0; j < n; j++) {
            a_re[ctx->Lp[j]] -= shift;
        }
    }
}

/* Left-looking sparse Hermitian LDL^H factorization of (M - shift*I).
 * Returns -1 on success, or the first column j where D[j] <= piv_tol (or non-finite).
 * On success, *logdet_out receives sum_j log(D[j]). */
int spchol_factor(
    SpCholZ *ctx,
    const double *val_re,
    const double *val_im,
    double shift,
    double piv_tol,
    double *logdet_out,
    double *min_diag_out
) {
    int n = ctx->n;
    const int *Lp = ctx->Lp;
    const int *Li = ctx->Li;
    double *Lx_re = ctx->Lx_re;
    double *Lx_im = ctx->Lx_im;
    double *D = ctx->D;
    double *w_re = ctx->w_re;
    double *w_im = ctx->w_im;
    int *head = ctx->head;
    int *next = ctx->next;
    int *pos = ctx->pos;

    /* Put permuted matrix entries directly into Lx_re/Lx_im? Use Zx as temp buffer! */
    double *a_re = ctx->Zx_re;
    double *a_im = ctx->Zx_im;
    scatter_orig_to_L(ctx, val_re, val_im, shift, a_re, a_im);

    for (int j = 0; j < n; j++) head[j] = -1;
    double logdet = 0.0;
    double min_d = INFINITY;

    for (int j = 0; j < n; j++) {
        int s = Lp[j], e = Lp[j + 1];
        /* Load column j of A into workspace */
        for (int p = s; p < e; p++) {
            int r = Li[p];
            w_re[r] = a_re[p];
            w_im[r] = a_im[p];
        }
        /* Apply updates from all columns k < j with L[j, k] != 0 */
        int k = head[j];
        while (k != -1) {
            int knext = next[k];
            int pk = pos[k];
            double dk = D[k];
            /* ljk = L[j, k], s_c = dk * conj(ljk) */
            double ljk_re = Lx_re[pk];
            double ljk_im = Lx_im[pk];
            double sc_re = dk * ljk_re;
            double sc_im = -dk * ljk_im;
            int ke = Lp[k + 1];
            for (int q = pk; q < ke; q++) {
                int r = Li[q];
                double lr_re = Lx_re[q];
                double lr_im = Lx_im[q];
                w_re[r] -= (lr_re * sc_re - lr_im * sc_im);
                w_im[r] -= (lr_re * sc_im + lr_im * sc_re);
            }
            pk++;
            if (pk < ke) {
                pos[k] = pk;
                int rn = Li[pk];
                next[k] = head[rn];
                head[rn] = k;
            }
            k = knext;
        }

        double dj = w_re[j];
        if (!isfinite(dj) || dj <= piv_tol) {
            if (min_diag_out) *min_diag_out = dj;
            return j;
        }
        if (dj < min_d) min_d = dj;
        D[j] = dj;
        logdet += log(dj);
        double inv_d = 1.0 / dj;

        Lx_re[s] = 1.0;
        Lx_im[s] = 0.0;
        for (int p = s + 1; p < e; p++) {
            int r = Li[p];
            Lx_re[p] = w_re[r] * inv_d;
            Lx_im[p] = w_im[r] * inv_d;
        }
        if (s + 1 < e) {
            pos[j] = s + 1;
            int rn = Li[s + 1];
            next[j] = head[rn];
            head[rn] = j;
        }
    }
    if (logdet_out) *logdet_out = logdet;
    if (min_diag_out) *min_diag_out = min_d;
    return -1;
}

/* Solve M * x = b using the factored L * D * L^H (handles permutation automatically). */
void spchol_solve(
    SpCholZ *ctx,
    const double *b_re,
    const double *b_im,
    double *x_re,
    double *x_im
) {
    int n = ctx->n;
    const int *Lp = ctx->Lp;
    const int *Li = ctx->Li;
    const double *Lx_re = ctx->Lx_re;
    const double *Lx_im = ctx->Lx_im;
    const double *D = ctx->D;
    const int *perm = ctx->perm;
    double *w_re = ctx->w_re;
    double *w_im = ctx->w_im;

    /* Permute RHS: w = P b */
    for (int i = 0; i < n; i++) {
        int oi = perm[i];
        w_re[i] = b_re[oi];
        w_im[i] = b_im[oi];
    }
    /* Forward solve L y = w */
    for (int j = 0; j < n; j++) {
        double yj_re = w_re[j];
        double yj_im = w_im[j];
        for (int p = Lp[j] + 1; p < Lp[j + 1]; p++) {
            int r = Li[p];
            double lr_re = Lx_re[p];
            double lr_im = Lx_im[p];
            w_re[r] -= (lr_re * yj_re - lr_im * yj_im);
            w_im[r] -= (lr_re * yj_im + lr_im * yj_re);
        }
    }
    /* Diagonal solve D z = y */
    for (int j = 0; j < n; j++) {
        double inv_d = 1.0 / D[j];
        w_re[j] *= inv_d;
        w_im[j] *= inv_d;
    }
    /* Backward solve L^H u = z */
    for (int j = n - 1; j >= 0; j--) {
        double uj_re = w_re[j];
        double uj_im = w_im[j];
        for (int p = Lp[j] + 1; p < Lp[j + 1]; p++) {
            int r = Li[p];
            /* conj(L[r, j]) * w[r] */
            double lr_re = Lx_re[p];
            double lr_im = -Lx_im[p];
            double wr_re = w_re[r];
            double wr_im = w_im[r];
            uj_re -= (lr_re * wr_re - lr_im * wr_im);
            uj_im -= (lr_re * wr_im + lr_im * wr_re);
        }
        w_re[j] = uj_re;
        w_im[j] = uj_im;
    }
    /* Unpermute: x[perm[i]] = w[i] */
    for (int i = 0; i < n; i++) {
        int oi = perm[i];
        x_re[oi] = w_re[i];
        x_im[oi] = w_im[i];
    }
}

/* Exact Hermitian Takahashi selected inversion on the sparsity pattern of L.
 * Computes Z[r, j] = (A^{-1})[r, j] for all (r, j) in pattern(L) (r >= j). */
void spchol_selinv(SpCholZ *ctx) {
    int n = ctx->n;
    const int *Lp = ctx->Lp;
    const int *Li = ctx->Li;
    const double *Lx_re = ctx->Lx_re;
    const double *Lx_im = ctx->Lx_im;
    const double *D = ctx->D;
    double *Zx_re = ctx->Zx_re;
    double *Zx_im = ctx->Zx_im;
    double *w_re = ctx->w_re;
    double *w_im = ctx->w_im;
    int *idx_buf = ctx->idx_buf;

    for (int i = 0; i < n; i++) idx_buf[i] = -1;

    for (int j = n - 1; j >= 0; j--) {
        int s = Lp[j], e = Lp[j + 1];
        int m = e - s - 1;
        /* Mark S = Li[s+1..e-1] in idx_buf with local index 0..m-1, and zero w_re/w_im on S */
        for (int a = 0; a < m; a++) {
            int r = Li[s + 1 + a];
            idx_buf[r] = a;
            w_re[r] = 0.0; /* will hold Z[j, r] = -sum_k conj(L[k,j]) Z[k,r] */
            w_im[r] = 0.0;
        }
        /* For each a, walk col r = Li[s+1+a] of Z (entries Z[k, r] for k >= r).
         * Only k in S contribute (i.e. idx_buf[k] >= a).
         * Update Z[j, r] -= conj(L[k, j]) * Z[k, r], and if k > r,
         * update Z[j, k] -= conj(L[r, j]) * conj(Z[k, r]). */
        for (int a = 0; a < m; a++) {
            int r = Li[s + 1 + a];
            double lr_re = Lx_re[s + 1 + a];
            double lr_im = -Lx_im[s + 1 + a]; /* conj(L[r, j]) */
            double sum_r_re = w_re[r];
            double sum_r_im = w_im[r];
            int rs = Lp[r], re = Lp[r + 1];
            for (int q = rs; q < re; q++) {
                int k = Li[q];
                int b = idx_buf[k];
                if (b >= 0) {
                    double zkr_re = Zx_re[q];
                    double zkr_im = Zx_im[q];
                    double lk_re = Lx_re[s + 1 + b];
                    double lk_im = -Lx_im[s + 1 + b]; /* conj(L[k, j]) */
                    sum_r_re -= (lk_re * zkr_re - lk_im * zkr_im);
                    sum_r_im -= (lk_re * zkr_im + lk_im * zkr_re);
                    if (b > a) {
                        /* Z[r, k] = conj(Z[k, r]) */
                        double zrk_re = zkr_re;
                        double zrk_im = -zkr_im;
                        w_re[k] -= (lr_re * zrk_re - lr_im * zrk_im);
                        w_im[k] -= (lr_re * zrk_im + lr_im * zrk_re);
                    }
                }
            }
            w_re[r] = sum_r_re;
            w_im[r] = sum_r_im;
        }
        /* Store Z[r, j] = conj(Z[j, r]) and compute Z[j, j] = 1/D[j] - sum Re(conj(L[r,j])*Z[r,j]) */
        double zjj = 1.0 / D[j];
        for (int a = 0; a < m; a++) {
            int r = Li[s + 1 + a];
            double zrj_re = w_re[r];
            double zrj_im = -w_im[r]; /* conj(Z[j, r]) */
            Zx_re[s + 1 + a] = zrj_re;
            Zx_im[s + 1 + a] = zrj_im;
            double lr_re = Lx_re[s + 1 + a];
            double lr_im = -Lx_im[s + 1 + a]; /* conj(L[r, j]) */
            zjj -= (lr_re * zrj_re - lr_im * zrj_im);
            idx_buf[r] = -1;
        }
        Zx_re[s] = zjj;
        Zx_im[s] = 0.0;
    }
}

/* Compute exact Tr(B * M^{-1}) for a list of Hermitian sparse matrices?
 * Simpler and even faster: export Z entries mapped back to original lower-tri CSC!
 * (Or query specific entries of M^{-1} directly using orig_to_L!) */
void spchol_extract_orig_inv(
    const SpCholZ *ctx,
    double *inv_re,
    double *inv_im
) {
    for (int p = 0; p < ctx->nnz_orig; p++) {
        int code = ctx->orig_to_L[p];
        if (code >= 0) {
            inv_re[p] = ctx->Zx_re[code];
            inv_im[p] = ctx->Zx_im[code];
        } else {
            int slot = -(code + 1);
            inv_re[p] = ctx->Zx_re[slot];
            inv_im[p] = -ctx->Zx_im[slot];
        }
    }
}

/* Compute Tr(B * M^{-1}) for batch of constraint matrices stored as row-inner products:
 *   B_k = Herm(scale_k * r0_k^H * r1_k)
 * Specifically for each k in [0..K-1]:
 *   r0_k is sparse vector (p0[k]..p0[k+1]), r1_k is sparse vector (p1[k]..p1[k+1]).
 *   Tr(B_k * M^{-1}) = Re(scale_k * r1_k * M^{-1} * r0_k^H)
 *                    = Re(scale_k * sum_{a in r0, b in r1} conj(r0_a) * M^{-1}[b, a] * r1_b) !
 * Because every (a, b) lies inside the sparsity pattern of L (since r0_k^H r1_k is in M's pattern),
 * we can look up Z[perm^{-1}(a), perm^{-1}(b)] in O(1) using a row-scatter on L!
 * Even simpler: export the sparse matrix Z_orig in CSR? No, just compute using
 * a lookup of the nnz_orig pattern! Since L0^H diag L1 gives at most 25 entries per node,
 * we pass precomputed (slot_code_ab) from Python or compute directly with binary search in L!
 * Here we provide direct batch query using binary search in Li (only ~6 comparisons, blazing fast!). */
void spchol_batch_quad_inv(
    const SpCholZ *ctx,
    int K,
    const int *p0, const int *idx0, const double *r0_re, const double *r0_im,
    const int *p1, const int *idx1, const double *r1_re, const double *r1_im,
    const double *sc_re, const double *sc_im,
    double *out_val
) {
    const int *iperm = ctx->iperm;
    const int *Lp = ctx->Lp;
    const int *Li = ctx->Li;
    const double *Zx_re = ctx->Zx_re;
    const double *Zx_im = ctx->Zx_im;

    for (int k = 0; k < K; k++) {
        double acc_re = 0.0, acc_im = 0.0;
        for (int i0 = p0[k]; i0 < p0[k + 1]; i0++) {
            int na = iperm[idx0[i0]];
            double a_re = r0_re[i0];
            double a_im = -r0_im[i0]; /* conj(r0_a) */
            for (int i1 = p1[k]; i1 < p1[k + 1]; i1++) {
                int nb = iperm[idx1[i1]];
                int lo = (na < nb) ? na : nb;
                int hi = (na > nb) ? na : nb;
                int a = Lp[lo], b = Lp[lo + 1] - 1, slot = -1;
                while (a <= b) {
                    int mid = (a + b) >> 1;
                    int v = Li[mid];
                    if (v == hi) { slot = mid; break; }
                    if (v < hi) a = mid + 1; else b = mid - 1;
                }
                double z_re = Zx_re[slot];
                double z_im = (nb >= na) ? Zx_im[slot] : -Zx_im[slot]; /* Z[nb, na] */
                /* t = conj(r0_a) * Z[nb, na] * r1_b */
                double b_re = r1_re[i1];
                double b_im = r1_im[i1];
                double az_re = a_re * z_re - a_im * z_im;
                double az_im = a_re * z_im + a_im * z_re;
                acc_re += (az_re * b_re - az_im * b_im);
                acc_im += (az_re * b_im + az_im * b_re);
            }
        }
        out_val[k] = sc_re[k] * acc_re - sc_im[k] * acc_im; /* Re(scale * acc) */
    }
}

/* Rigorous IEEE-754 interval Gershgorin bound on E = (M - shift*I) - L * D * L^H
 * using directed rounding (FE_DOWNWARD / FE_UPWARD).
 * Returns rigorous upper bound on ||E||_inf >= rho(E) >= -lambda_min(E).
 * If spchol_factor(..., shift, 0.0, ...) succeeded (all D[j] > 0) AND
 * shift >= return_value + eps_assembly, then M > 0 is rigorously certified!
 * In fact, setting shift = lambda_lb + delta certifies lambda_min(M) >= lambda_lb! */
static inline void imul_c(
    double a_re, double a_im, double b_re, double b_im,
    double *lo_re, double *hi_re, double *lo_im, double *hi_im
) {
    /* Assumes FE_UPWARD is active; uses negate trick for lower bound! */
    /*Wait: easier to switch or use -((-a)*b) under FE_UPWARD!
     * For exact scalar double operands a, b:
     *   fl_down(a*b) = -fl_up((-a)*b).
     *   fl_down(x - y) = -fl_up(y - x). */
    double p1_hi = a_re * b_re;
    double p1_lo = -((-a_re) * b_re);
    double p2_hi = a_im * b_im;
    double p2_lo = -((-a_im) * b_im);
    *hi_re = p1_hi - p2_lo;
    *lo_re = -((p2_hi) - (p1_lo));

    double p3_hi = a_re * b_im;
    double p3_lo = -((-a_re) * b_im);
    double p4_hi = a_im * b_re;
    double p4_lo = -((-a_im) * b_re);
    *hi_im = p3_hi + p4_hi;
    *lo_im = -((-p3_lo) + (-p4_lo));
}

double spchol_certify_residual(
    SpCholZ *ctx,
    const double *val_re,
    const double *val_im,
    double shift
) {
    int n = ctx->n;
    int nnzL = ctx->nnzL;
    const int *Lp = ctx->Lp;
    const int *Li = ctx->Li;
    const double *Lx_re = ctx->Lx_re;
    const double *Lx_im = ctx->Lx_im;
    const double *D = ctx->D;
    int *idx_buf = ctx->idx_buf;

    /* Allocate interval residual arrays [lo_re, hi_re, lo_im, hi_im] of size nnzL */
    double *lo_re = (double *)calloc((size_t)nnzL, sizeof(double));
    double *hi_re = (double *)calloc((size_t)nnzL, sizeof(double));
    double *lo_im = (double *)calloc((size_t)nnzL, sizeof(double));
    double *hi_im = (double *)calloc((size_t)nnzL, sizeof(double));
    double *row_sum = (double *)calloc((size_t)n, sizeof(double));

    int old_mode = fegetround();
    fesetround(FE_UPWARD);

    /* Initialize E = -(M - shift*I) with exact rounding enclosure, then add L*D*L^H.
     * Note: |-E| == |E|, so summing bounds on L*D*L^H - (M - shift*I) gives exact bound on ||E||_inf! */
    for (int p = 0; p < ctx->nnz_orig; p++) {
        int code = ctx->orig_to_L[p];
        int slot = (code >= 0) ? code : -(code + 1);
        double vr = val_re[p];
        double vi = (code >= 0) ? val_im[p] : -val_im[p];
        hi_re[slot] = hi_re[slot] + (-vr);
        lo_re[slot] = -((-lo_re[slot]) + vr);
        hi_im[slot] = hi_im[slot] + (-vi);
        lo_im[slot] = -((-lo_im[slot]) + vi);
    }
    for (int j = 0; j < n; j++) {
        int slot = Lp[j];
        hi_re[slot] = hi_re[slot] + shift;
        lo_re[slot] = -((-lo_re[slot]) + (-shift));
    }

    /* Accumulate L * D * L^H column by column: for k = 0..n-1,
     * for each j in col_L(k) (s_k..e_k-1) and each r in col_L(k) with r >= j:
     *   E[r, j] += L[r, k] * D[k] * conj(L[j, k]). */
    for (int i = 0; i < n; i++) idx_buf[i] = -1;

    for (int k = 0; k < n; k++) {
        double dk = D[k];
        int ks = Lp[k], ke = Lp[k + 1];
        for (int pj = ks; pj < ke; pj++) {
            int j = Li[pj];
            /* Map col j of L into idx_buf */
            int js = Lp[j], je = Lp[j + 1];
            for (int q = js; q < je; q++) idx_buf[Li[q]] = q;

            /* Exact enclosure of t = D[k] * conj(L[j, k]) */
            double lj_re = Lx_re[pj];
            double lj_im = -Lx_im[pj];
            double t_hi_re = dk * lj_re;
            double t_lo_re = -((-dk) * lj_re);
            double t_hi_im = dk * lj_im;
            double t_lo_im = -((-dk) * lj_im);

            /* Bound interval of t as center + radius? Even simpler: 4-corner interval mult! */
            double t_abs_re = fmax(fabs(t_lo_re), fabs(t_hi_re));
            double t_abs_im = fmax(fabs(t_lo_im), fabs(t_hi_im));
            double t_mid_re = 0.5 * (t_lo_re + t_hi_re); /* Wait: FE_UPWARD is on! */
            /* Safe exact interval arithmetic using pure lo/hi bounds (no midpoint needed):
             * For [a,b]*[c,d] with FE_UPWARD:
             *   hi = max(a*c, a*d, b*c, b*d)
             *   lo = -max((-a)*c, (-a)*d, (-b)*c, (-b)*d). */
            (void)t_abs_re; (void)t_abs_im; (void)t_mid_re;

            for (int pr = pj; pr < ke; pr++) {
                int r = Li[pr];
                int slot = idx_buf[r];
                double lr_re = Lx_re[pr];
                double lr_im = Lx_im[pr];

                /* prod_re = lr_re * t_re - lr_im * t_im */
                double p1h = fmax(lr_re * t_lo_re, lr_re * t_hi_re);
                double p1l = -fmax((-lr_re) * t_lo_re, (-lr_re) * t_hi_re);
                double p2h = fmax(lr_im * t_lo_im, lr_im * t_hi_im);
                double p2l = -fmax((-lr_im) * t_lo_im, (-lr_im) * t_hi_im);
                double prh = p1h + (-p2l);
                double prl = -((-p1l) + p2h);

                /* prod_im = lr_re * t_im + lr_im * t_re */
                double p3h = fmax(lr_re * t_lo_im, lr_re * t_hi_im);
                double p3l = -fmax((-lr_re) * t_lo_im, (-lr_re) * t_hi_im);
                double p4h = fmax(lr_im * t_lo_re, lr_im * t_hi_re);
                double p4l = -fmax((-lr_im) * t_lo_re, (-lr_im) * t_hi_re);
                double pih = p3h + p4h;
                double pil = -((-p3l) + (-p4l));

                hi_re[slot] = hi_re[slot] + prh;
                lo_re[slot] = -((-lo_re[slot]) + (-prl));
                hi_im[slot] = hi_im[slot] + pih;
                lo_im[slot] = -((-lo_im[slot]) + (-pil));
            }
            for (int q = js; q < je; q++) idx_buf[Li[q]] = -1;
        }
    }

    /* Gershgorin row sums using upward-rounded |E_{r,j}| <= |re| + |im| (or sqrt(re^2+im^2) upward) */
    for (int j = 0; j < n; j++) {
        for (int p = Lp[j]; p < Lp[j + 1]; p++) {
            int r = Li[p];
            double ar = fmax(fabs(lo_re[p]), fabs(hi_re[p]));
            double ai = fmax(fabs(lo_im[p]), fabs(hi_im[p]));
            /* sqrt(ar^2 + ai^2) rounded up: since FE_UPWARD is active, ar*ar + ai*ai rounds up, sqrt rounds up! */
            double mag = sqrt(ar * ar + ai * ai);
            row_sum[r] = row_sum[r] + mag;
            if (r != j) {
                row_sum[j] = row_sum[j] + mag;
            }
        }
    }
    double max_rs = 0.0;
    for (int i = 0; i < n; i++) {
        if (row_sum[i] > max_rs || !isfinite(row_sum[i])) max_rs = row_sum[i];
    }

    fesetround(old_mode);
    free(lo_re);
    free(hi_re);
    free(lo_im);
    free(hi_im);
    free(row_sum);
    return max_rs;
}

/*
 * Reduced design-field problem. A is complex symmetric in sorted CSR,
 * B = A - sI. H = Herm(A^H diag(d) B). Use a column scatter rather
 * than storing the dense list of derivative entries on the outer ring.
 * If adjoint=1, read the selected inverse Z in place of H and write
 * diag(B Z A^H) to tr. The pattern contains every pair in each row.
 */
#include <complex.h>
int reduced_product(int n, const int *ap, const int *ai,
                    const double complex *ax, const double complex *bx,
                    const int *hp, const int *hi, int *map,
                    const double complex *d, double *hr, double *hm,
                    double complex *tr, int adjoint) {
    if (adjoint) {
        memset(tr, 0, (size_t)n * sizeof(*tr));
    } else {
        memset(hr, 0, (size_t)hp[n] * sizeof(*hr));
        memset(hm, 0, (size_t)hp[n] * sizeof(*hm));
    }
    for (int k=0;k<n;k++) map[k]=-1;
    for (int k=0;k<n;k++) {
        for (int p=hp[k];p<hp[k+1];p++) map[hi[p]]=p;
        for (int t=ap[k];t<ap[k+1];t++) {
            const int i=ai[t];
            const double complex aik=ax[t], bik=bx[t];
            for (int a=ap[i];a<ap[i+1];a++) {
                const int j=ai[a];
                if (j<k) continue;
                const int h=map[j];
                if (h<0) return -1;
                const double complex u=conj(ax[a])*bik;
                const double complex v=conj(aik)*bx[a];
                if (adjoint) {
                    const double complex z=hr[h]+I*hm[h];
                    tr[i]+=u*conj(z)+(j==k ? 0 : v*z);
                } else {
                    const double complex w=0.5*(d[i]*u+conj(d[i]*v));
                    hr[h]+=creal(w);
                    hm[h]+=cimag(w);
                }
            }
        }
        for (int p=hp[k];p<hp[k+1];p++) map[hi[p]]=-1;
    }
    return 0;
}

/* Standard limited-memory BFGS two-loop recursion on a circular buffer. */
void reduced_direction(int n, int keep, int used, int next,
                       const double *S, const double *Y, const double *invsy,
                       double scale, double *a, double *q) {
    for (int l=0;l<used;l++) {
        int t=(next+keep-1-l)%keep;
        const double *x=S+t*n, *y=Y+t*n;
        double z=0;
        for (int j=0;j<n;j++) z+=x[j]*q[j];
        a[t]=z*invsy[t];
        for (int j=0;j<n;j++) q[j]-=a[t]*y[j];
    }
    for (int j=0;j<n;j++) q[j]*=scale;
    for (int l=used-1;l>=0;l--) {
        int t=(next+keep-1-l)%keep;
        const double *x=S+t*n, *y=Y+t*n;
        double z=0;
        for (int j=0;j<n;j++) z+=y[j]*q[j];
        const double b=a[t]-z*invsy[t];
        for (int j=0;j<n;j++) q[j]+=b*x[j];
    }
}
