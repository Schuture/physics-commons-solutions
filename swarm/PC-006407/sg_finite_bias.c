/*
 * sg_finite_bias.c
 *
 * Exact infinite-volume self-consistent solver for the finite-bias bipartitioned
 * XXZ soliton gas (arXiv:2611.33274 + finite-h TBA densities + domain wall).
 *
 * Setup:
 *   Anisotropy Delta >= 1, eta = acosh(Delta).
 *   Chemical potential h >= 0, mean magnetization m = tanh(h) (+m/2 for x<0, -m/2 for x>0).
 *   Species s = 1..S_max, chiralities sigma = +-1, bare velocity v_s = exp(-eta*(s-1))/s^2.
 *   Equilibrium auxiliary density: r_s(h) = sinh^2(h) / sinh^2((s+1)*h), r_{+-s} = r_s/2.
 *   Scattering shift: a_{ss'} = -(2*min(s,s') - delta_{ss'}), a_{D,s} = a_{s,D} = -2s, a_{D,D} = 0.
 *
 * Exact self-consistent domain-wall equations (upper triangular in s!):
 *   X_DW(t) = -2 * sum_{s'=1}^{S_max} s' * N_{s'}^DW(t)
 *   c_s^DW(t) = -sum_{s'=s}^{S_max} (2*s' + a_{ss'}) * N_{s'}^DW(t)
 *             = -N_s^DW(c_s^DW) - 2 * sum_{s'=s+1}^{S_max} (s'-s) * N_{s'}^DW(t)
 * where N_s^DW(c) = -I_{+s}(c - v_s t) - I_{-s}(c + v_s t), and
 *   I_{sigma, s}(u) = int_0^u r_{sigma, s}(y, 0) dy.
 *
 * Exact self-consistent cut equations (x = 0, same initial realization!):
 *   c_s^cut(t) = -sum_{s'=1}^{S_max} a_{ss'} * N_{s'}^cut(t) + s * sgn(X_DW(t))
 *   Q_t^cut    = -sgn(X_DW(t)) * sum_{s=1}^{S_max} s * N_s^cut(t)
 *              = |X_DW(t)|/2 - sum_{s=1}^{S_max} s * |N_s^cut(t) - N_s^DW(t)|
 *
 * Supports two initial-measure modes:
 *   mode=poisson : homogeneous Poisson process on R with intensity r_{sigma,s}(h)
 *                  (exact match to arXiv:2611.33274).
 *   mode=fermi   : independent Bernoulli occupations on Z with probability r_{sigma,s}(h)
 *                  (matches exact XXZ TBA variance r_s(1-r_s) and chi = 1 - m^2).
 *
 * Compile:
 *   gcc -O3 -Wall -Wextra -o .tmp/PC-006407/sg_finite_bias submission/PC-006407/sg_finite_bias.c -lm
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

/* ---- Fast deterministic PRNG (xoshiro256**) ---- */
typedef struct {
    uint64_t s[4];
} rng_t;

static inline uint64_t rotl(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void rng_seed(rng_t *r, uint64_t seed) {
    uint64_t x = seed;
    for (int i = 0; i < 4; i++) r->s[i] = splitmix64(&x);
}

static inline uint64_t rng_u64(rng_t *r) {
    const uint64_t result = rotl(r->s[1] * 5, 7) * 9;
    const uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0];
    r->s[3] ^= r->s[1];
    r->s[1] ^= r->s[2];
    r->s[0] ^= r->s[3];
    r->s[2] ^= t;
    r->s[3] = rotl(r->s[3], 45);
    return result;
}

static inline double rng_uniform(rng_t *r) {
    return (rng_u64(r) >> 11) * (1.0 / 9007199254740992.0);
}

static inline double rng_uniform_pos(rng_t *r) {
    double u;
    do { u = rng_uniform(r); } while (u == 0.0);
    return u;
}

static inline double rng_normal(rng_t *r) {
    double u1 = rng_uniform_pos(r);
    double u2 = rng_uniform(r);
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

/* Exact Poisson sampler (Knuth for lambda < 30, PTRS transformed rejection for lambda >= 30) */
static int64_t rng_poisson(rng_t *r, double lam) {
    if (lam <= 0.0) return 0;
    if (lam < 30.0) {
        double L = exp(-lam);
        int64_t k = 0;
        double p = 1.0;
        do {
            k++;
            p *= rng_uniform(r);
        } while (p > L);
        return k - 1;
    }
    /* Hormann PTRS algorithm */
    double slam = sqrt(lam);
    double b = 0.931 + 2.53 * slam;
    double a = -0.059 + 0.02483 * b;
    double inv_alpha = 1.1239 + 1.1328 / (b - 3.4);
    double vr = 0.9277 - 3.6224 / (b - 2.0);
    double loglam = log(lam);
    for (;;) {
        double u = rng_uniform(r) - 0.5;
        double v = rng_uniform_pos(r);
        double us = 0.5 - fabs(u);
        int64_t k = (int64_t)floor((2.0 * a / us + b) * u + lam + 0.43);
        if (us >= 0.07 && v <= vr) return k;
        if (k < 0) continue;
        if (us < 0.013 && v > us) continue;
        double lhs = log(v * inv_alpha / (a / (us * us) + b));
        double rhs = -lam + k * loglam - lgamma((double)k + 1.0);
        if (lhs <= rhs) return k;
    }
}

/* Exact Binomial sampler for fermi mode */
static int64_t rng_binomial(rng_t *r, int64_t n, double p) {
    if (n <= 0 || p <= 0.0) return 0;
    if (p >= 1.0) return n;
    if (p > 0.5) return n - rng_binomial(r, n, 1.0 - p);
    if (n * p < 30.0) {
        /* Geometric waiting-time algorithm for small np */
        double logq = log1p(-p);
        int64_t x = 0, pos = -1;
        for (;;) {
            double g = floor(log(rng_uniform_pos(r)) / logq);
            pos += 1 + (int64_t)g;
            if (pos >= n) return x;
            x++;
        }
    }
    /* Normal approximation? No, keep exact via Poisson-free BTRD or exact recursion.
       For our parameters p = r_s/2 <= 0.125; use Hormann BTRD exact binomial! */
    double q = 1.0 - p;
    double np = n * p;
    double spq = sqrt(np * q);
    double b = 1.15 + 2.53 * spq;
    double a = -0.0873 + 0.0248 * b + 0.01 * p;
    double c = np + 0.5;
    double vr = 0.92 - 4.2 / b;
    double urvr = 0.86 * vr;
    double alpha = (2.83 + 5.1 / b) * spq;
    double lpq = log(p / q);
    int64_t m = (int64_t)floor((n + 1) * p);
    double h = lgamma(m + 1.0) + lgamma(n - m + 1.0);
    for (;;) {
        double v = rng_uniform_pos(r);
        if (v <= urvr) {
            double u = v / vr - 0.43;
            return (int64_t)floor((2.0 * a / (0.5 - fabs(u)) + b) * u + c);
        }
        double u;
        if (v >= vr) {
            u = rng_uniform(r) - 0.5;
        } else {
            u = v / vr - 0.93;
            u = ((u >= 0.0) ? 0.5 : -0.5) - u;
            v = rng_uniform_pos(r) * vr;
        }
        double us = 0.5 - fabs(u);
        int64_t k = (int64_t)floor((2.0 * a / us + b) * u + c);
        if (k < 0 || k > n) continue;
        double vv = v * alpha / (a / (us * us) + b);
        double km = fabs((double)(k - m));
        if (km <= 15.0) {
            double f = 1.0;
            double pq = p / q;
            if (m < k) {
                for (int64_t i = m + 1; i <= k; i++) f *= ((n - i + 1) * pq) / i;
            } else if (m > k) {
                for (int64_t i = k + 1; i <= m; i++) f /= ((n - i + 1) * pq) / i;
            }
            if (vv <= f) return k;
            continue;
        }
        vv = log(vv);
        if (vv <= h - lgamma(k + 1.0) - lgamma(n - k + 1.0) + (k - m) * lpq) return k;
    }
}

/* ---- Exact dynamic point-process window for a single (sigma, s) ---- */
/* Stores sorted points in [lo, hi] and exact signed count base = I(lo^-) = int_0^lo r(y) dy.
   For Poisson: r is on R, I(u) = base + #{p in [lo, u]}.
   For Fermi:   r is on Z, points are integers in [ilo, ihi], I(u) = base + #{p in [ilo, floor(u)]}.
*/
typedef struct {
    int fermi;
    double rate;      /* r_{sigma, s} */
    double lo, hi;    /* covered interval (for fermi, integers ilo..ihi stored as double) */
    int64_t ilo, ihi; /* inclusive integer bounds for fermi */
    int64_t base;     /* exact signed count strictly below lo (for fermi: sum_{y=0}^{ilo-1} if ilo>=0, else -sum_{y=ilo}^{-1}) */
    double *pts;
    int cap;
    int n;
    /* scratch buffer for extensions */
    double *tmp;
    int tmp_cap;
} window_t;

static int cmp_double(const void *a, const void *b) {
    double da = *(const double *)a, db = *(const double *)b;
    return (da > db) - (da < db);
}

static void win_ensure_cap(window_t *w, int need) {
    if (need > w->cap) {
        int nc = w->cap ? w->cap : 64;
        while (nc < need) nc *= 2;
        w->pts = (double *)realloc(w->pts, (size_t)nc * sizeof(double));
        w->cap = nc;
    }
}

static void win_ensure_tmp(window_t *w, int need) {
    if (need > w->tmp_cap) {
        int nc = w->tmp_cap ? w->tmp_cap : 64;
        while (nc < need) nc *= 2;
        w->tmp = (double *)realloc(w->tmp, (size_t)nc * sizeof(double));
        w->tmp_cap = nc;
    }
}

static void win_free(window_t *w) {
    free(w->pts);
    free(w->tmp);
    memset(w, 0, sizeof(*w));
}

/* Sample sorted points on [a, b] (Poisson) or integers [ia, ib] inclusive (Fermi) */
static int sample_segment(rng_t *rng, window_t *w, double a, double b, int64_t ia, int64_t ib) {
    if (!w->fermi) {
        double len = b - a;
        if (len <= 0.0) return 0;
        int64_t k = rng_poisson(rng, w->rate * len);
        win_ensure_tmp(w, (int)k);
        for (int64_t i = 0; i < k; i++) w->tmp[i] = a + len * rng_uniform(rng);
        if (k > 1) qsort(w->tmp, (size_t)k, sizeof(double), cmp_double);
        return (int)k;
    }
    (void)ia; (void)ib;
    return 0;
}

/* Sample sorted Fermi lattice sites in [ia, ib] inclusive (spacing 2 -> physical pos = 2*k + offset).
   Each chirality has probability p = r_s on a lattice of spacing 2, so:
     mean density per unit length = r_s / 2,
     variance per unit length     = r_s * (1 - r_s) / 2,
   matching the exact XXZ TBA Fermi variance theta_s*(1 - theta_s)! */
static int sample_fermi_direct(rng_t *rng, window_t *w, int64_t ia, int64_t ib) {
    if (ib < ia || w->rate <= 0.0) return 0;
    double logq = log1p(-w->rate);
    int cnt = 0;
    int64_t pos = ia - 1;
    for (;;) {
        int64_t g = (int64_t)floor(log(rng_uniform_pos(rng)) / logq);
        pos += 1 + g;
        if (pos > ib) break;
        if (cnt >= w->tmp_cap) win_ensure_tmp(w, cnt + 64);
        w->tmp[cnt++] = (double)pos;
    }
    return cnt;
}

/* Initialize window centered at u0 with half-width W, keeping exact I(0) = 0.
   For Poisson: w->rate is r_s/2 on R.
   For Fermi:   w->rate is r_s on lattice 2*Z + 1 (positions 2*k + 1), so mean density = r_s/2,
                variance density = r_s*(1-r_s)/2, and I(0) = 0. */
static void win_init(rng_t *rng, window_t *w, int fermi, double rate, double u0, double W) {
    w->fermi = fermi;
    w->rate = fermi ? (2.0 * rate) : rate; /* caller passes r_s/2; Fermi uses p = r_s on spacing-2 lattice */
    w->n = 0;
    if (!fermi) {
        double a = u0 - W;
        double b = u0 + W;
        w->lo = a;
        w->hi = b;
        int k = sample_segment(rng, w, a, b, 0, 0);
        win_ensure_cap(w, k);
        if (k > 0) memcpy(w->pts, w->tmp, (size_t)k * sizeof(double));
        w->n = k;
        if (a > 0.0) {
            w->base = rng_poisson(rng, w->rate * a);
        } else if (b < 0.0) {
            int64_t gap = rng_poisson(rng, w->rate * (-b));
            w->base = -gap - k;
        } else {
            int c0 = 0;
            while (c0 < k && w->pts[c0] <= 0.0) c0++;
            w->base = -c0;
        }
    } else {
        /* sites at 2*k + 1 (so k >= 0 -> pos > 0, k < 0 -> pos < 0); cover integer indices [ilo, ihi] */
        int64_t ilo = (int64_t)floor(0.5 * (u0 - W));
        int64_t ihi = (int64_t)ceil(0.5 * (u0 + W));
        if (ihi < ilo) ihi = ilo;
        w->ilo = ilo;
        w->ihi = ihi;
        w->lo = (double)(2 * ilo);
        w->hi = (double)(2 * ihi + 2);
        int k = sample_fermi_direct(rng, w, ilo, ihi);
        win_ensure_cap(w, k);
        for (int i = 0; i < k; i++) w->pts[i] = 2.0 * w->tmp[i] + 1.0;
        w->n = k;
        if (ilo > 0) {
            w->base = rng_binomial(rng, ilo, w->rate);
        } else if (ihi < -1) {
            int64_t gap = rng_binomial(rng, -1 - ihi, w->rate);
            w->base = -gap - k;
        } else {
            int c0 = 0;
            while (c0 < k && w->pts[c0] < 0.0) c0++;
            w->base = -c0;
        }
    }
}

/* Extend window to include [need_lo, need_hi] */
static void win_extend(rng_t *rng, window_t *w, double need_lo, double need_hi) {
    if (need_lo < w->lo) {
        if (!w->fermi) {
            double ext = w->lo - need_lo;
            double new_lo = w->lo - fmax(ext, 0.5 * (w->hi - w->lo) + 16.0);
            int k = sample_segment(rng, w, new_lo, w->lo, 0, 0);
            if (k > 0) {
                win_ensure_cap(w, w->n + k);
                memmove(w->pts + k, w->pts, (size_t)w->n * sizeof(double));
                memcpy(w->pts, w->tmp, (size_t)k * sizeof(double));
                w->n += k;
                w->base -= k;
            }
            w->lo = new_lo;
        } else {
            int64_t ext = w->ilo - (int64_t)floor(0.5 * need_lo);
            int64_t span = (w->ihi - w->ilo + 1) / 2 + 16;
            int64_t new_ilo = w->ilo - (ext > span ? ext : span);
            int k = sample_fermi_direct(rng, w, new_ilo, w->ilo - 1);
            if (k > 0) {
                win_ensure_cap(w, w->n + k);
                memmove(w->pts + k, w->pts, (size_t)w->n * sizeof(double));
                for (int i = 0; i < k; i++) w->pts[i] = 2.0 * w->tmp[i] + 1.0;
                w->n += k;
                w->base -= k;
            }
            w->ilo = new_ilo;
            w->lo = (double)(2 * new_ilo);
        }
    }
    if (need_hi > w->hi) {
        if (!w->fermi) {
            double ext = need_hi - w->hi;
            double new_hi = w->hi + fmax(ext, 0.5 * (w->hi - w->lo) + 16.0);
            int k = sample_segment(rng, w, w->hi, new_hi, 0, 0);
            if (k > 0) {
                win_ensure_cap(w, w->n + k);
                memcpy(w->pts + w->n, w->tmp, (size_t)k * sizeof(double));
                w->n += k;
            }
            w->hi = new_hi;
        } else {
            int64_t ext = (int64_t)ceil(0.5 * need_hi) - w->ihi;
            int64_t span = (w->ihi - w->ilo + 1) / 2 + 16;
            int64_t new_ihi = w->ihi + (ext > span ? ext : span);
            int k = sample_fermi_direct(rng, w, w->ihi + 1, new_ihi);
            if (k > 0) {
                win_ensure_cap(w, w->n + k);
                for (int i = 0; i < k; i++) w->pts[w->n + i] = 2.0 * w->tmp[i] + 1.0;
                w->n += k;
            }
            w->ihi = new_ihi;
            w->hi = (double)(2 * new_ihi + 2);
        }
    }
}

/* Exact signed count I(u) = base + #{p <= u}, auto-extending if needed */
static int64_t win_count(rng_t *rng, window_t *w, double u) {
    if (u < w->lo || u > w->hi) win_extend(rng, w, u, u);
    /* binary search for first index with pts[idx] > u */
    int lo = 0, hi = w->n;
    while (lo < hi) {
        int mid = (lo + hi) >> 1;
        if (w->pts[mid] <= u) lo = mid + 1;
        else hi = mid;
    }
    return w->base + lo;
}

/* ---- Solve 1D equation: c + alpha * (I_+(c - v*t) + I_-(c + v*t)) = rhs ----
   Here alpha = +(2s - 1) > 0 for the cut equation (strictly increasing, UNIQUE solution!).
   For the DW equation: alpha = -1 (mean slope 1 - r_s >= 3/4 > 0!).
   If multiple crossings exist (possible for alpha = -1 when two Poisson points are within dist < 1),
   we bracket and find both the smallest and largest crossing (and record ambiguity flag/width).
*/
static double solve_1d_pos_alpha(rng_t *rng, window_t *wp, window_t *wm, double vt, double alpha, double rhs, int64_t *out_I, double *out_frac) {
    /* F(c) = c + alpha * (I_+(c - vt) + I_-(c + vt)) is strictly increasing with slope 1 and jumps +alpha. */
    double r = wp->fermi ? wp->rate : (wp->rate + wm->rate);
    double c_est = rhs / (1.0 + alpha * r);
    double step = 16.0 / (1.0 + alpha * r) + 4.0 * alpha + 8.0;
    double clo = c_est - step, chi = c_est + step;
    while (1) {
        double flo = clo + alpha * (double)(win_count(rng, wp, clo - vt) + win_count(rng, wm, clo + vt));
        if (flo <= rhs) break;
        clo -= step;
        step *= 2.0;
    }
    step = 16.0 / (1.0 + alpha * r) + 4.0 * alpha + 8.0;
    while (1) {
        double fhi = chi + alpha * (double)(win_count(rng, wp, chi - vt) + win_count(rng, wm, chi + vt));
        if (fhi >= rhs) break;
        chi += step;
        step *= 2.0;
    }
    for (int it = 0; it < 64; it++) {
        double cm = 0.5 * (clo + chi);
        if (chi - clo <= 1e-11 * (1.0 + fabs(cm))) break;
        double fm = cm + alpha * (double)(win_count(rng, wp, cm - vt) + win_count(rng, wm, cm + vt));
        if (fm < rhs) clo = cm;
        else chi = cm;
    }
    double c = 0.5 * (clo + chi);
    int64_t il = win_count(rng, wp, clo - vt) + win_count(rng, wm, clo + vt);
    int64_t ir = win_count(rng, wp, chi - vt) + win_count(rng, wm, chi + vt);
    if (ir == il) {
        *out_I = il;
        *out_frac = 0.0;
    } else {
        /* Jump at c: F jumps from c + alpha*il to c + alpha*ir; fraction f = (rhs - (c + alpha*il)) / (alpha*(ir - il)) */
        double f = (rhs - (c + alpha * (double)il)) / (alpha * (double)(ir - il));
        if (f < 0.0) f = 0.0;
        if (f > 1.0) f = 1.0;
        *out_I = il;
        *out_frac = f * (double)(ir - il);
    }
    return c;
}

/* Solve DW 1D equation: c - (I_+(c - vt) + I_-(c + vt)) = rhs.
   Since mean slope is 1 - r_s >= 3/4 > 0, G(c) -> +-inf as c -> +-inf.
   We start from c_est = rhs / (1 - r_s), bracket a sign change, and bisect.
   Also if root_mode == 1 ("high") vs 0 ("low"), we scan outward around c_est to report ambiguity.
*/
static double solve_1d_dw(rng_t *rng, window_t *wp, window_t *wm, double vt, double rhs, int64_t *out_I, double *out_frac, int root_mode, double *out_amb) {
    double r = wp->fermi ? wp->rate : (wp->rate + wm->rate);
    double c_est = rhs / (1.0 - r);
    double step = 8.0 + 4.0 * sqrt(1.0 + fabs(vt) * r);
    double clo = c_est - step, chi = c_est + step;
    while (clo - (double)(win_count(rng, wp, clo - vt) + win_count(rng, wm, clo + vt)) > rhs) {
        clo -= step;
        step *= 2.0;
    }
    step = 8.0 + 4.0 * sqrt(1.0 + fabs(vt) * r);
    while (chi - (double)(win_count(rng, wp, chi - vt) + win_count(rng, wm, chi + vt)) < rhs) {
        chi += step;
        step *= 2.0;
    }
    /* Find tightest bracket by scanning events [clo, chi] if small, or bisection */
    int64_t il, ir;
    if (root_mode == 0) {
        /* Standard bisection */
        double a = clo, b = chi;
        for (int it = 0; it < 64; it++) {
            double m = 0.5 * (a + b);
            if (b - a <= 1e-11 * (1.0 + fabs(m))) break;
            double fm = m - (double)(win_count(rng, wp, m - vt) + win_count(rng, wm, m + vt));
            if (fm < rhs) a = m;
            else b = m;
        }
        double c = 0.5 * (a + b);
        il = win_count(rng, wp, a - vt) + win_count(rng, wm, a + vt);
        ir = win_count(rng, wp, b - vt) + win_count(rng, wm, b + vt);
        *out_I = il;
        *out_frac = (ir == il) ? 0.0 : ((c - rhs) - (double)il);
        if (out_amb) *out_amb = 0.0;
        return c;
    } else {
        /* Scan upward from clo to find the FIRST root and downward from chi to find the LAST root.
           Since G(c) has slope +1 between events and jumps DOWN by -1 at each event:
           a root occurs either continuously on an interval (G_prev < rhs <= G_here) or at a jump.
           We check by binary-search refinement on a coarse grid around c_est. */
        double span = fmin(chi - clo, 40.0);
        double sa = c_est - span * 0.5, sb = c_est + span * 0.5;
        if (sa - (double)(win_count(rng, wp, sa - vt) + win_count(rng, wm, sa + vt)) > rhs) sa = clo;
        if (sb - (double)(win_count(rng, wp, sb - vt) + win_count(rng, wm, sb + vt)) < rhs) sb = chi;
        /* Ensure sa, sb cover the exact bracket via step=0.25 around the bisection root */
        double a = clo, b = chi;
        for (int it = 0; it < 64; it++) {
            double m = 0.5 * (a + b);
            if (b - a <= 1e-11 * (1.0 + fabs(m))) break;
            double fm = m - (double)(win_count(rng, wp, m - vt) + win_count(rng, wm, m + vt));
            if (fm < rhs) a = m;
            else b = m;
        }
        double c_mid = 0.5 * (a + b);
        /* Scan [c_mid - 15, c_mid + 15] in steps of 0.5 to detect multiple crossings */
        double c_min = c_mid, c_max = c_mid;
        int nscan = 60;
        double dx = 0.5;
        double prev_c = c_mid - 0.5 * nscan * dx;
        double prev_g = prev_c - (double)(win_count(rng, wp, prev_c - vt) + win_count(rng, wm, prev_c + vt));
        int found = 0;
        for (int k = 1; k <= nscan; k++) {
            double cc = prev_c + dx;
            double gg = cc - (double)(win_count(rng, wp, cc - vt) + win_count(rng, wm, cc + vt));
            if (prev_g <= rhs && gg >= rhs) {
                /* refine crossing */
                double xa = prev_c, xb = cc;
                for (int it = 0; it < 40; it++) {
                    double xm = 0.5 * (xa + xb);
                    double fxg = xm - (double)(win_count(rng, wp, xm - vt) + win_count(rng, wm, xm + vt));
                    if (fxg < rhs) xa = xm; else xb = xm;
                }
                double cr = 0.5 * (xa + xb);
                if (!found) { c_min = cr; c_max = cr; found = 1; }
                else { if (cr < c_min) c_min = cr; if (cr > c_max) c_max = cr; }
            }
            prev_c = cc; prev_g = gg;
        }
        if (out_amb) *out_amb = c_max - c_min;
        double c = (root_mode == 1) ? c_min : c_max;
        il = win_count(rng, wp, c - 1e-10 - vt) + win_count(rng, wm, c - 1e-10 + vt);
        *out_I = il;
        *out_frac = (c - rhs) - (double)il;
        return c;
    }
}

/* ---- Exact finite-S dressing computation ---- */
static void compute_dressing(int S, const double *r, double *one_dr, double *h_dr, double *one_inf_dr, double *chi_P, double *chi_F, double *Gamma_P, double *Gamma_F, const double *v) {
    /* Solve (I - a*r) x = b using Gaussian elimination with partial pivoting */
    double *A = (double *)malloc((size_t)S * S * sizeof(double));
    double *rhs1 = (double *)malloc((size_t)S * sizeof(double));
    double *rhsh = (double *)malloc((size_t)S * sizeof(double));
    for (int i = 0; i < S; i++) {
        rhs1[i] = 1.0;
        rhsh[i] = (double)(i + 1);
        for (int j = 0; j < S; j++) {
            int si = i + 1, sj = j + 1;
            double aij = -(double)(2 * (si < sj ? si : sj) - (si == sj ? 1 : 0));
            A[i * S + j] = (i == j ? 1.0 : 0.0) - aij * r[j];
        }
    }
    /* Forward elimination with partial pivoting */
    for (int k = 0; k < S; k++) {
        int piv = k;
        double maxv = fabs(A[k * S + k]);
        for (int i = k + 1; i < S; i++) {
            double av = fabs(A[i * S + k]);
            if (av > maxv) { maxv = av; piv = i; }
        }
        if (piv != k) {
            for (int j = k; j < S; j++) {
                double tmp = A[k * S + j]; A[k * S + j] = A[piv * S + j]; A[piv * S + j] = tmp;
            }
            double t1 = rhs1[k]; rhs1[k] = rhs1[piv]; rhs1[piv] = t1;
            double th = rhsh[k]; rhsh[k] = rhsh[piv]; rhsh[piv] = th;
        }
        double inv = 1.0 / A[k * S + k];
        for (int i = k + 1; i < S; i++) {
            double f = A[i * S + k] * inv;
            if (f == 0.0) continue;
            for (int j = k + 1; j < S; j++) A[i * S + j] -= f * A[k * S + j];
            rhs1[i] -= f * rhs1[k];
            rhsh[i] -= f * rhsh[k];
        }
    }
    for (int i = S - 1; i >= 0; i--) {
        double s1 = rhs1[i], sh = rhsh[i];
        for (int j = i + 1; j < S; j++) {
            s1 -= A[i * S + j] * one_dr[j];
            sh -= A[i * S + j] * h_dr[j];
        }
        one_dr[i] = s1 / A[i * S + i];
        h_dr[i] = sh / A[i * S + i];
    }
    free(A); free(rhs1); free(rhsh);

    double oi = 1.0, cp = 0.0, cf = 0.0, gp = 0.0, gf = 0.0;
    for (int i = 0; i < S; i++) {
        double si = (double)(i + 1);
        oi -= 2.0 * si * r[i] * one_dr[i];
        cp += 4.0 * r[i] * one_dr[i] * h_dr[i] * h_dr[i];
        cf += 4.0 * r[i] * (1.0 - r[i]) * one_dr[i] * h_dr[i] * h_dr[i];
        gp += 4.0 * r[i] * v[i] * h_dr[i] * h_dr[i];
        gf += 4.0 * r[i] * (1.0 - r[i]) * v[i] * h_dr[i] * h_dr[i];
    }
    *one_inf_dr = oi;
    *chi_P = cp;
    *chi_F = cf;
    *Gamma_P = gp;
    *Gamma_F = gf;
}

/* Compute exact r_s(h) = sinh^2(h) / sinh^2((s+1)h) stably */
static double density_rs(int s, double h) {
    if (h == 0.0) return 1.0 / ((double)(s + 1) * (double)(s + 1));
    double num = -expm1(-2.0 * h);
    double den = -expm1(-2.0 * (s + 1) * h);
    double ratio = num / den;
    return exp(-2.0 * s * h) * ratio * ratio;
}

int main(int argc, char **argv) {
    /* Defaults */
    double delta = 1.0;
    double h = 0.2;
    double t = 1000.0;
    int S = 100;
    int n_samples = 10000;
    int fermi = 0;        /* 0 = poisson, 1 = fermi */
    int root_mode = 0;    /* 0 = bisect, 1 = min root, 2 = max root */
    int include_dw_cut = 1; /* include +s*sgn(X_DW) in cut equation */
    int n_batches = 40;
    int dump_samples = 0; /* if > 0, dump up to dump_samples (X_DW, Q_cut, Q_bare) to dump_path */
    int profile_bins = 0; /* if > 0, compute mean spin profile <S^z(x,t)> on bins */
    double profile_xmax = 0.0;
    const char *dump_path = NULL;
    uint64_t seed = 20261225ULL;
    int do_cut = 1;       /* 1 = also solve cut eq for Q_cut; 0 = only DW eq (faster) */
    int cut_iters = 16;
    int cut_bisect_sweeps = 40;
    double v1_scale = 1.0;

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--delta") && i + 1 < argc) delta = atof(argv[++i]);
        else if (!strcmp(argv[i], "--h") && i + 1 < argc) h = atof(argv[++i]);
        else if (!strcmp(argv[i], "--t") && i + 1 < argc) t = atof(argv[++i]);
        else if (!strcmp(argv[i], "--S") && i + 1 < argc) S = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--N") && i + 1 < argc) n_samples = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--mode") && i + 1 < argc) {
            const char *md = argv[++i];
            if (!strcmp(md, "fermi")) fermi = 1;
            else fermi = 0;
        }
        else if (!strcmp(argv[i], "--root") && i + 1 < argc) root_mode = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--dwcut") && i + 1 < argc) include_dw_cut = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--seed") && i + 1 < argc) seed = strtoull(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "--dump") && i + 1 < argc) dump_path = argv[++i];
        else if (!strcmp(argv[i], "--ndump") && i + 1 < argc) dump_samples = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--docut") && i + 1 < argc) do_cut = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--v1") && i + 1 < argc) v1_scale = atof(argv[++i]);
        else if (!strcmp(argv[i], "--profbins") && i + 1 < argc) profile_bins = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--profxmax") && i + 1 < argc) profile_xmax = atof(argv[++i]);
        else {
            fprintf(stderr, "Unknown arg: %s\n", argv[i]);
            return 1;
        }
    }

    double eta = (delta > 1.0) ? acosh(delta) : 0.0;
    double m = tanh(h);

    double *r = (double *)malloc((size_t)S * sizeof(double));
    double *v = (double *)malloc((size_t)S * sizeof(double));
    double *one_dr = (double *)malloc((size_t)S * sizeof(double));
    double *h_dr = (double *)malloc((size_t)S * sizeof(double));
    for (int i = 0; i < S; i++) {
        int s = i + 1;
        r[i] = density_rs(s, h);
        v[i] = v1_scale * exp(-eta * (double)(s - 1)) / ((double)s * (double)s);
    }

    double one_inf_dr, chi_P, chi_F, Gamma_P, Gamma_F;
    compute_dressing(S, r, one_dr, h_dr, &one_inf_dr, &chi_P, &chi_F, &Gamma_P, &Gamma_F, v);
    double Gamma = fermi ? Gamma_F : Gamma_P;
    double chi = fermi ? chi_F : chi_P;
    double D_DW = (one_inf_dr > 0.0) ? (0.5 * Gamma / (one_inf_dr * one_inf_dr)) : 0.0;
    double sigma_X_pred = sqrt(2.0 * D_DW * t);

    /* Allocate per-species windows and arrays */
    window_t *wp = (window_t *)calloc((size_t)S, sizeof(window_t));
    window_t *wm = (window_t *)calloc((size_t)S, sizeof(window_t));
    double *N_dw = (double *)malloc((size_t)S * sizeof(double));
    double *N_cut = (double *)malloc((size_t)S * sizeof(double));
    double *c_dw = (double *)malloc((size_t)S * sizeof(double));
    double *c_cut = (double *)malloc((size_t)S * sizeof(double));
    double *c_cut_new = (double *)malloc((size_t)S * sizeof(double));
    double *N_tmp = (double *)malloc((size_t)S * sizeof(double));
    double *W0 = (double *)malloc((size_t)S * sizeof(double));

    for (int i = 0; i < S; i++) {
        /* Initial half-width covers typical |c_dw| + |c_cut| with generous margin; auto-extends if exceeded */
        double csig = sigma_X_pred * one_dr[i] + sqrt(Gamma * t) * 0.2 + 2.0 * (i + 1) + 20.0;
        if (csig > 5000.0) csig = 5000.0;
        W0[i] = fmax(30.0, 8.0 * csig);
        /* Cap initial W0 so we don't allocate huge unnecessary segments for ultra-low density species */
        if (r[i] * t < 1e-4) W0[i] = 20.0;
        else if (r[i] * W0[i] > 2000.0) W0[i] = 2000.0 / r[i];
    }

    /* Statistics accumulators (batch-level for exact SE) */
    if (n_batches > n_samples) n_batches = n_samples;
    if (n_batches < 1) n_batches = 1;
    int batch_sz = n_samples / n_batches;

    double sum_X = 0, sum_X2 = 0, sum_X3 = 0, sum_X4 = 0, sum_absX = 0;
    double sum_Q = 0, sum_Q2 = 0, sum_Q3 = 0, sum_Q4 = 0;
    double sum_Qbare = 0, sum_Qbare2 = 0, sum_Qbare4 = 0;
    double sum_dQ = 0, sum_dQ2 = 0; /* dQ = Q_cut - m*|X_DW|/2 */
    double sum_dQ_X2 = 0; /* sum dQ * X_DW^2 for correlation shift check */
    double sum_amb = 0;
    double sum_cut_res = 0, max_cut_res = 0;
    int64_t n_amb_events = 0;
    int64_t n_cut_nonconv = 0;
    int64_t n_neg_Q = 0;
    double sum_smax_hit = 0;
    int64_t n_active_s_sum = 0;
    /* Exact mean spin profile via E[sgn(X_DW - x)] and optional direct cell density */
    double *prof_dw = NULL;
    if (profile_bins > 0) {
        if (profile_xmax <= 0.0) profile_xmax = 4.0 * sigma_X_pred;
        prof_dw = (double *)calloc((size_t)profile_bins, sizeof(double));
    }

    /* Batch arrays for standard errors */
    double *b_X2 = (double *)calloc((size_t)n_batches, sizeof(double));
    double *b_X4 = (double *)calloc((size_t)n_batches, sizeof(double));
    double *b_Q1 = (double *)calloc((size_t)n_batches, sizeof(double));
    double *b_Q2 = (double *)calloc((size_t)n_batches, sizeof(double));
    double *b_Q3 = (double *)calloc((size_t)n_batches, sizeof(double));
    double *b_Q4 = (double *)calloc((size_t)n_batches, sizeof(double));
    double *b_dQ = (double *)calloc((size_t)n_batches, sizeof(double));
    double *b_dQX2 = (double *)calloc((size_t)n_batches, sizeof(double));
    double *b_Qb2 = (double *)calloc((size_t)n_batches, sizeof(double));
    double *b_Qb4 = (double *)calloc((size_t)n_batches, sizeof(double));
    int *b_cnt = (int *)calloc((size_t)n_batches, sizeof(int));

    FILE *fdump = NULL;
    if (dump_path && dump_samples > 0) {
        fdump = fopen(dump_path, "w");
        if (fdump) fprintf(fdump, "X_DW,Q_cut,Q_bare\n");
    }

    rng_t rng;
    rng_seed(&rng, seed);

    for (int sample = 0; sample < n_samples; sample++) {
        int b = sample / batch_sz;
        if (b >= n_batches) b = n_batches - 1;

        /* Step 1: Solve exact upper-triangular DW system from s = S down to 1 */
        /* Note: for species with r[i] * (v[i]*t + W_max) tiny, check quickly whether any particle exists! */
        double X_dw = 0.0;
        double tail_rhs[2]; (void)tail_rhs;
        double max_amb = 0.0;
        int smax_hit = 0;
        int n_act = 0;

        /* Running sums: S1 = sum_{s'>s} s' * N_{s'}^DW, S0 = sum_{s'>s} N_{s'}^DW
           Then 2 * sum_{s'>s} (s' - s) * N_{s'}^DW = 2 * (S1 - s * S0) ! O(S) total! */
        double S1 = 0.0, S0 = 0.0;
        for (int i = S - 1; i >= 0; i--) {
            int s = i + 1;
            double vt = v[i] * t;
            double rhs = -2.0 * (S1 - (double)s * S0);
            double c_est = rhs / (1.0 - r[i]);
            /* Fast exact check: if window isn't even touched by any particle (common for large s),
               win_init still runs EXACTLY with W0[i] = 20.0 -> 0 points in O(1) time! */
            double rs = 0.5 * r[i];
            double w_init = W0[i];
            if (fabs(c_est) > 0.5 * w_init) {
                /* center around c_est with moderate width */
                w_init = fmax(20.0, fmin(w_init, 8.0 * sqrt(1.0 + rs * (fabs(c_est) + vt))));
            }
            win_init(&rng, &wp[i], fermi, rs, c_est - vt, w_init);
            win_init(&rng, &wm[i], fermi, rs, c_est + vt, w_init);

            int64_t I_int = 0;
            double I_frac = 0.0, amb = 0.0;
            double c = solve_1d_dw(&rng, &wp[i], &wm[i], vt, rhs, &I_int, &I_frac, root_mode, &amb);
            if (amb > max_amb) max_amb = amb;
            double N_s = -((double)I_int + I_frac);
            c_dw[i] = c;
            N_dw[i] = N_s;
            if (N_s != 0.0) {
                n_act++;
                if (s > smax_hit) smax_hit = s;
            }
            S1 += (double)s * N_s;
            S0 += N_s;
        }
        X_dw = -2.0 * S1;
        sum_amb += max_amb;
        if (max_amb > 1e-6) n_amb_events++;
        sum_smax_hit += smax_hit;
        n_active_s_sum += n_act;

        double sgnX = (X_dw > 0.0) ? 1.0 : ((X_dw < 0.0) ? -1.0 : 0.0);

        /* Step 2: Solve cut equations c_s^cut = -sum_{s'} a_{ss'} N_{s'}^cut + s * sgn(X_DW)
           using the EXACT same windows wp[i], wm[i]! */
        double Q_bare = 0.0, Q_cut = 0.0;
        if (do_cut) {
            /* Initialize c_cut from c_dw - 1_s^{dr} * X_dw (excellent initial guess!) */
            for (int i = 0; i < S; i++) {
                c_cut[i] = c_dw[i] - one_dr[i] * X_dw;
                double vt = v[i] * t;
                N_cut[i] = -(double)(win_count(&rng, &wp[i], c_cut[i] - vt) + win_count(&rng, &wm[i], c_cut[i] + vt));
            }
            /* Compute prefix/suffix sums for O(S) application of -a_{ss'} = 2*min(s,s') - delta_{ss'} */
            double *pref = N_tmp; /* reuse scratch? need two arrays, do inline */
            /* 1) Endpoint fixed-point iterations with damping */
            for (int it = 0; it < cut_iters; it++) {
                double tot_sN = 0.0, tot_N = 0.0, pref_sN = 0.0;
                for (int j = 0; j < S; j++) {
                    tot_sN += (double)(j + 1) * N_cut[j];
                    tot_N += N_cut[j];
                }
                double rem_N = tot_N;
                for (int i = 0; i < S; i++) {
                    int s = i + 1;
                    rem_N -= N_cut[i];
                    pref_sN += (double)s * N_cut[i];
                    /* sum_{j} (2*min(s, s_j) - delta_{ij}) * N_j = 2*(pref_sN + s * rem_N) - N_i */
                    double sum_aN = 2.0 * (pref_sN + (double)s * rem_N) - N_cut[i];
                    double c_targ = sum_aN + (include_dw_cut ? (double)s * sgnX : 0.0);
                    c_cut_new[i] = 0.5 * c_cut[i] + 0.5 * c_targ;
                    pref[i] = c_targ; /* not used */
                }
                for (int i = 0; i < S; i++) {
                    c_cut[i] = c_cut_new[i];
                    double vt = v[i] * t;
                    N_cut[i] = -(double)(win_count(&rng, &wp[i], c_cut[i] - vt) + win_count(&rng, &wm[i], c_cut[i] + vt));
                }
            }
            /* 2) Coordinate-wise exact 1D bisection sweeps (exact alpha = +(2s - 1)!), O(S) via prefix/suffix sums */
            int conv = 0;
            double sample_res = 0.0;
            for (int sw = 0; sw < cut_bisect_sweeps; sw++) {
                int changed = 0;
                double tot_N = 0.0;
                for (int j = 0; j < S; j++) tot_N += N_cut[j];
                double pref_sN = 0.0, suf_N = tot_N;
                for (int i = 0; i < S; i++) {
                    int s = i + 1;
                    suf_N -= N_cut[i];
                    double rhs_other = (include_dw_cut ? (double)s * sgnX : 0.0) + 2.0 * (pref_sN + (double)s * suf_N);
                    double vt = v[i] * t;
                    double alpha = (double)(2 * s - 1);
                    int64_t I_int = 0;
                    double I_frac = 0.0;
                    double c_new = solve_1d_pos_alpha(&rng, &wp[i], &wm[i], vt, alpha, rhs_other, &I_int, &I_frac);
                    double N_new = -((double)I_int + I_frac);
                    double diff = fabs(N_new - N_cut[i]);
                    if (diff > 1e-6) changed = 1;
                    c_cut[i] = c_new;
                    N_cut[i] = N_new;
                    pref_sN += (double)s * N_new;
                }
                if (!changed) { conv = 1; break; }
            }
            if (!conv) {
                n_cut_nonconv++;
                double tot_N = 0.0;
                for (int j = 0; j < S; j++) tot_N += N_cut[j];
                double pref_sN = 0.0, suf_N = tot_N;
                for (int i = 0; i < S; i++) {
                    int s = i + 1;
                    suf_N -= N_cut[i];
                    double rhs_all = (include_dw_cut ? (double)s * sgnX : 0.0) + 2.0 * (pref_sN + (double)s * suf_N) + (double)(2 * s - 1) * N_cut[i];
                    double rr = fabs(c_cut[i] - rhs_all);
                    if (rr > sample_res) sample_res = rr;
                    pref_sN += (double)s * N_cut[i];
                }
                sum_cut_res += sample_res;
                if (sample_res > max_cut_res) max_cut_res = sample_res;
            }
            for (int i = 0; i < S; i++) Q_bare += (double)(i + 1) * N_cut[i];
            if (sgnX != 0.0) Q_cut = -sgnX * Q_bare;
            else {
                /* X_DW == 0: DW sits at origin; Q_cut = -sum s * |N_cut - N_dw| */
                double q0 = 0.0;
                for (int i = 0; i < S; i++) q0 -= (double)(i + 1) * fabs(N_cut[i] - N_dw[i]);
                Q_cut = q0;
            }
            if (Q_cut < 0.0) n_neg_Q++;
        }

        double dQ = Q_cut - 0.5 * one_inf_dr * fabs(X_dw);

        /* Accumulate */
        double X2 = X_dw * X_dw, X3 = X2 * X_dw, X4 = X2 * X2;
        double Q2 = Q_cut * Q_cut, Q3 = Q2 * Q_cut, Q4 = Q2 * Q2;
        double Qb2 = Q_bare * Q_bare, Qb4 = Qb2 * Qb2;
        sum_X += X_dw; sum_X2 += X2; sum_X3 += X3; sum_X4 += X4; sum_absX += fabs(X_dw);
        sum_Q += Q_cut; sum_Q2 += Q2; sum_Q3 += Q3; sum_Q4 += Q4;
        sum_Qbare += Q_bare; sum_Qbare2 += Qb2; sum_Qbare4 += Qb4;
        sum_dQ += dQ; sum_dQ2 += dQ * dQ; sum_dQ_X2 += dQ * X2;

        b_X2[b] += X2; b_X4[b] += X4;
        b_Q1[b] += Q_cut; b_Q2[b] += Q2; b_Q3[b] += Q3; b_Q4[b] += Q4;
        b_dQ[b] += dQ; b_dQX2[b] += dQ * X2;
        b_Qb2[b] += Qb2; b_Qb4[b] += Qb4;
        b_cnt[b]++;

        if (prof_dw) {
            double dx = 2.0 * profile_xmax / profile_bins;
            for (int k = 0; k < profile_bins; k++) {
                double xk = -profile_xmax + (k + 0.5) * dx;
                prof_dw[k] += (X_dw > xk) ? 0.5 * m : ((X_dw < xk) ? -0.5 * m : 0.0);
            }
        }
        if (fdump && sample < dump_samples) {
            fprintf(fdump, "%.8g,%.8g,%.8g\n", X_dw, Q_cut, Q_bare);
        }
    }
    if (fdump) fclose(fdump);

    /* Summary statistics + batch standard errors */
    double invN = 1.0 / (double)n_samples;
    double mX = sum_X * invN, vX = sum_X2 * invN - mX * mX;
    double kX = (sum_X4 * invN) / (vX * vX) - 3.0;
    double mQ = sum_Q * invN, vQ = sum_Q2 * invN - mQ * mQ;
    double mu3Q = sum_Q3 * invN - 3.0 * mQ * sum_Q2 * invN + 2.0 * mQ * mQ * mQ;
    double mu4Q = sum_Q4 * invN - 4.0 * mQ * sum_Q3 * invN + 6.0 * mQ * mQ * sum_Q2 * invN - 3.0 * mQ * mQ * mQ * mQ;
    double skQ = (vQ > 0) ? mu3Q / pow(vQ, 1.5) : 0.0;
    double exkQ = (vQ > 0) ? mu4Q / (vQ * vQ) - 3.0 : 0.0;
    double vQb = sum_Qbare2 * invN - (sum_Qbare * invN) * (sum_Qbare * invN);
    double exkQb = (vQb > 0) ? (sum_Qbare4 * invN) / (vQb * vQb) - 3.0 : 0.0;
    double mdQ = sum_dQ * invN;
    double vdQ = sum_dQ2 * invN - mdQ * mdQ;
    double cov_dQ_X2 = sum_dQ_X2 * invN - mdQ * (sum_X2 * invN);
    double vX2 = sum_X4 * invN - (sum_X2 * invN) * (sum_X2 * invN);
    double kappa_emp = (vX2 > 0) ? (cov_dQ_X2 / vX2) * t : 0.0;
    double kappa_pred = (m > 0 && D_DW > 0) ? chi / (8.0 * m * D_DW) : 0.0;

    /* Batch SE for vX, kX, mQ, vQ, skQ, mdQ */
    double se_vX = 0, se_kX = 0, se_mQ = 0, se_vQ = 0, se_skQ = 0, se_exkQ = 0, se_mdQ = 0, se_vQb = 0, se_exkQb = 0;
    if (n_batches > 1) {
        double bvX_m = 0, bkX_m = 0, bmQ_m = 0, bvQ_m = 0, bskQ_m = 0, bexkQ_m = 0, bmdQ_m = 0, bvQb_m = 0, bexkQb_m = 0;
        double *arr_vX = (double *)malloc((size_t)n_batches * sizeof(double));
        double *arr_kX = (double *)malloc((size_t)n_batches * sizeof(double));
        double *arr_mQ = (double *)malloc((size_t)n_batches * sizeof(double));
        double *arr_vQ = (double *)malloc((size_t)n_batches * sizeof(double));
        double *arr_skQ = (double *)malloc((size_t)n_batches * sizeof(double));
        double *arr_exkQ = (double *)malloc((size_t)n_batches * sizeof(double));
        double *arr_mdQ = (double *)malloc((size_t)n_batches * sizeof(double));
        double *arr_vQb = (double *)malloc((size_t)n_batches * sizeof(double));
        double *arr_exkQb = (double *)malloc((size_t)n_batches * sizeof(double));
        for (int b = 0; b < n_batches; b++) {
            double in = 1.0 / (double)b_cnt[b];
            arr_vX[b] = b_X2[b] * in;
            arr_kX[b] = (b_X4[b] * in) / (arr_vX[b] * arr_vX[b]) - 3.0;
            arr_mQ[b] = b_Q1[b] * in;
            double mq = arr_mQ[b];
            arr_vQ[b] = b_Q2[b] * in - mq * mq;
            double m3 = b_Q3[b] * in - 3.0 * mq * b_Q2[b] * in + 2.0 * mq * mq * mq;
            double m4 = b_Q4[b] * in - 4.0 * mq * b_Q3[b] * in + 6.0 * mq * mq * b_Q2[b] * in - 3.0 * mq * mq * mq * mq;
            arr_skQ[b] = (arr_vQ[b] > 0) ? m3 / pow(arr_vQ[b], 1.5) : 0.0;
            arr_exkQ[b] = (arr_vQ[b] > 0) ? m4 / (arr_vQ[b] * arr_vQ[b]) - 3.0 : 0.0;
            arr_mdQ[b] = b_dQ[b] * in;
            arr_vQb[b] = b_Qb2[b] * in;
            arr_exkQb[b] = (arr_vQb[b] > 0) ? (b_Qb4[b] * in) / (arr_vQb[b] * arr_vQb[b]) - 3.0 : 0.0;
            bvX_m += arr_vX[b]; bkX_m += arr_kX[b]; bmQ_m += arr_mQ[b]; bvQ_m += arr_vQ[b];
            bskQ_m += arr_skQ[b]; bexkQ_m += arr_exkQ[b]; bmdQ_m += arr_mdQ[b];
            bvQb_m += arr_vQb[b]; bexkQb_m += arr_exkQb[b];
        }
        double invB = 1.0 / n_batches;
        bvX_m *= invB; bkX_m *= invB; bmQ_m *= invB; bvQ_m *= invB;
        bskQ_m *= invB; bexkQ_m *= invB; bmdQ_m *= invB; bvQb_m *= invB; bexkQb_m *= invB;
        for (int b = 0; b < n_batches; b++) {
            se_vX += (arr_vX[b] - bvX_m) * (arr_vX[b] - bvX_m);
            se_kX += (arr_kX[b] - bkX_m) * (arr_kX[b] - bkX_m);
            se_mQ += (arr_mQ[b] - bmQ_m) * (arr_mQ[b] - bmQ_m);
            se_vQ += (arr_vQ[b] - bvQ_m) * (arr_vQ[b] - bvQ_m);
            se_skQ += (arr_skQ[b] - bskQ_m) * (arr_skQ[b] - bskQ_m);
            se_exkQ += (arr_exkQ[b] - bexkQ_m) * (arr_exkQ[b] - bexkQ_m);
            se_mdQ += (arr_mdQ[b] - bmdQ_m) * (arr_mdQ[b] - bmdQ_m);
            se_vQb += (arr_vQb[b] - bvQb_m) * (arr_vQb[b] - bvQb_m);
            se_exkQb += (arr_exkQb[b] - bexkQb_m) * (arr_exkQb[b] - bexkQb_m);
        }
        double fac = 1.0 / (double)(n_batches * (n_batches - 1));
        se_vX = sqrt(se_vX * fac); se_kX = sqrt(se_kX * fac);
        se_mQ = sqrt(se_mQ * fac); se_vQ = sqrt(se_vQ * fac);
        se_skQ = sqrt(se_skQ * fac); se_exkQ = sqrt(se_exkQ * fac);
        se_mdQ = sqrt(se_mdQ * fac); se_vQb = sqrt(se_vQb * fac); se_exkQb = sqrt(se_exkQb * fac);
        free(arr_vX); free(arr_kX); free(arr_mQ); free(arr_vQ); free(arr_skQ);
        free(arr_exkQ); free(arr_mdQ); free(arr_vQb); free(arr_exkQb);
    }

    /* Analytic predictions (half-Gaussian + Eq. 11 finite-time broadening + correlation shift) */
    double mQ_pred = one_inf_dr * sqrt(D_DW * t / M_PI);
    double vQ_pred_lead = 0.5 * one_inf_dr * one_inf_dr * D_DW * t * (1.0 - 2.0 / M_PI);
    double vQ_pred_sub = 0.5 * chi * sqrt(D_DW * t / M_PI);
    double dQ_shift_pred = 0.25 * chi / one_inf_dr; /* E[chi/(8*m*D*t) * X^2] = chi/(4*m) */

    printf("{\"delta\":%.6g,\"h\":%.6g,\"m\":%.10g,\"t\":%.6g,\"tau_h3t\":%.6g,\"tau_m3t\":%.6g,"
           "\"S\":%d,\"N\":%d,\"mode\":\"%s\",\"root\":%d,\"dwcut\":%d,"
           "\"one_inf_dr\":%.10g,\"chi\":%.10g,\"Gamma\":%.10g,\"D_DW\":%.10g,"
           "\"mX\":%.6g,\"vX\":%.8g,\"se_vX\":%.6g,\"vX_over_2Dt\":%.8g,\"kX\":%.6g,\"se_kX\":%.6g,"
           "\"mQ\":%.8g,\"se_mQ\":%.6g,\"mQ_pred\":%.8g,"
           "\"vQ\":%.8g,\"se_vQ\":%.6g,\"vQ_pred_lead\":%.8g,\"vQ_pred_full\":%.8g,"
           "\"skQ\":%.6g,\"se_skQ\":%.6g,\"exkQ\":%.6g,\"se_exkQ\":%.6g,"
           "\"vQb\":%.8g,\"se_vQb\":%.6g,\"exkQb\":%.6g,\"se_exkQb\":%.6g,"
           "\"mdQ\":%.6g,\"se_mdQ\":%.6g,\"sdQ\":%.6g,\"dQ_shift_pred\":%.6g,"
           "\"kappa_emp\":%.6g,\"kappa_pred\":%.6g,"
           "\"neg_Q_frac\":%.6g,\"amb_frac\":%.6g,\"amb_mean\":%.6g,\"cut_nonconv\":%lld,\"cut_res_max\":%.4g,"
           "\"smax_hit_mean\":%.3f,\"n_active_mean\":%.3f}\n",
           delta, h, m, t, h*h*h*t, m*m*m*t,
           S, n_samples, fermi ? "fermi" : "poisson", root_mode, include_dw_cut,
           one_inf_dr, chi, Gamma, D_DW,
           mX, vX, se_vX, (D_DW > 0 ? vX / (2.0 * D_DW * t) : 0.0), kX, se_kX,
           mQ, se_mQ, mQ_pred,
           vQ, se_vQ, vQ_pred_lead, vQ_pred_lead + vQ_pred_sub,
           skQ, se_skQ, exkQ, se_exkQ,
           vQb, se_vQb, exkQb, se_exkQb,
           mdQ, se_mdQ, sqrt(fmax(0.0, vdQ)), dQ_shift_pred,
           kappa_emp, kappa_pred,
           (double)n_neg_Q * invN, (double)n_amb_events * invN, sum_amb * invN, (long long)n_cut_nonconv, max_cut_res,
           sum_smax_hit * invN, (double)n_active_s_sum * invN);

    if (prof_dw) {
        double dx = 2.0 * profile_xmax / profile_bins;
        fprintf(stderr, "#PROFILE x,sz_dw,sz_erf\n");
        for (int k = 0; k < profile_bins; k++) {
            double xk = -profile_xmax + (k + 0.5) * dx;
            double sz_erf = -0.5 * m * erf(xk / (2.0 * sqrt(D_DW * t)));
            fprintf(stderr, "%.6g,%.8g,%.8g\n", xk, prof_dw[k] * invN, sz_erf);
        }
        free(prof_dw);
    }

    for (int i = 0; i < S; i++) { win_free(&wp[i]); win_free(&wm[i]); }
    free(wp); free(wm); free(r); free(v); free(one_dr); free(h_dr);
    free(N_dw); free(N_cut); free(c_dw); free(c_cut); free(c_cut_new); free(N_tmp); free(W0);
    free(b_X2); free(b_X4); free(b_Q1); free(b_Q2); free(b_Q3); free(b_Q4);
    free(b_dQ); free(b_dQX2); free(b_Qb2); free(b_Qb4); free(b_cnt);
    return 0;
}
