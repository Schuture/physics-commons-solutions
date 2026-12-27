/*
 * epm_sim.c — 2D periodic athermal quasistatic elastoplastic model (EPM)
 * for shear-band tip propagation, arrest-length statistics, and annealing
 * crossover (PC-009531).
 *
 * Single-threaded, deterministic PRNG (splitmix64 + xoshiro256**).
 * Uses exact 2D periodic Eshelby propagator (picard or continuum Fourier),
 * with compressibility factor beta = (lambda+mu)/(lambda+2mu) in [0.5, 1].
 *
 * Normalization:
 *   G_raw has Ghat(q) = -beta * 4*qx^2*qy^2 / q^4 (q != 0), Ghat(0) = 0.
 *   Long-range: G_raw(r) ~ (beta/pi) cos(4 phi) / r^2.
 *   G_raw(0,0) = -self_factor (2/pi ~ 0.63662 for picard, pi/2 - 1 ~ 0.57080 for continuum).
 *   Internal kernel G = G_raw / self_factor has G(0,0) = -1, so an event with
 *   actual self-stress drop ds changes stress at r by G(r) * ds.
 *   Under stress control Ghat(0) = 0, so the macro stress is held fixed.
 *   Under strain control we subtract ds / (self_factor * L^2) globally.
 *
 * Modes (argv[1]):
 *   expA  <L> <mode> <beta> <rule> <w> <x_or_m> <mb> <sr> <lb_list> <out.csv>
 *         rule: cohesive | finite_drop | single_pass
 *         Deterministic homogeneous matrix threshold (sigmaY = m, or x = m - Sigma).
 *         Finds critical stress Sigma_c(lb, w) by bisection (and outputs tip profile).
 *
 *   expB  <L> <mode> <beta> <dist> <p1> <p2> <dSigma_list> <w> <l0> <nsamp> <ctrl> <geom> <seed> <out.csv> [row_trace.csv]
 *         dist: uniform(mean, halfw) | gaussian(mean, std) | weibull(mean, k) | lomax(x0, alpha)
 *         geom: 1d_straight | 1d_skip | tip_cohesive | row_cohesive | 2d_cohesive | 2d_epm
 *         tip_cohesive and row_cohesive use 2d_cohesive's complete disorder draw
 *         and relaxation. Restrict yielding to the broken interval and its two
 *         neighbours, or to the entire seed row, respectively (w=1, stress).
 *         Optional row_trace.csv for a mask records the original central-row x values.
 *         ctrl: stress | strain
 *         Here x_i = sigma_i^Y - Sigma is drawn from dist (so matrix sigma_i^Y = Sigma + x_i
 *         in cohesive/fixed-Sigma tests, or fixed sigma_i^Y with Sigma swept).
 *         For 2d_cohesive/1d_*: centered scar of length l0 and width w has traction Sigma_b = 0 (so Sigma IS DeltaSigma!).
 *         For 2d_epm: scar has sigma_b^Y = 1, reset sigma->0, matrix rejuvenates to 1 after 1st yield.
 *
 *   expC  <L> <mode> <beta> <dist> <param> <seed_len> <seed_w> <nsamp> <dgamma_min> <seed> <out_events.csv> <out_curves.csv>
 *         Full unconstrained strain-controlled AQS (no forced band path).
 *         dist: gauss_pf (Pollard-Fielding, sigmaY=1, init l~N(0, param) balanced, optional soft seed)
 *               weibull_pf (Weibull sigmaY mean=1, std param, post-yield Weibull mean=1 std=0.5)
 *               rejuv_seed (Ozawa/Popovic: matrix sigmaY~N(param, 0.05), rejuv sigmaY=1.0, init l~N(0,0.25) bal)
 */

#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---------- Deterministic PRNG: xoshiro256** ---------- */
static uint64_t rng_s[4];

static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void rng_seed(uint64_t seed) {
    uint64_t x = seed + 0x123456789abcdefULL;
    for (int i = 0; i < 4; i++) rng_s[i] = splitmix64(&x);
}

static inline uint64_t rotl(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static inline uint64_t rng_u64(void) {
    const uint64_t res = rotl(rng_s[1] * 5, 7) * 9;
    const uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0];
    rng_s[3] ^= rng_s[1];
    rng_s[1] ^= rng_s[2];
    rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t;
    rng_s[3] = rotl(rng_s[3], 45);
    return res;
}

static inline double rng_u01(void) {
    return (rng_u64() >> 11) * (1.0 / 9007199254740992.0);
}

static int rng_has_spare = 0;
static double rng_spare = 0.0;
static double rng_normal(void) {
    if (rng_has_spare) {
        rng_has_spare = 0;
        return rng_spare;
    }
    double u1 = rng_u01();
    if (u1 < 1e-300) u1 = 1e-300;
    double u2 = rng_u01();
    double r = sqrt(-2.0 * log(u1));
    double th = 2.0 * M_PI * u2;
    rng_spare = r * sin(th);
    rng_has_spare = 1;
    return r * cos(th);
}

static double sample_weibull(double mean, double k) {
    double u = rng_u01();
    if (u < 1e-300) u = 1e-300;
    double lam = mean / tgamma(1.0 + 1.0 / k);
    return lam * pow(-log(u), 1.0 / k);
}

static double sample_lomax(double x0, double alpha) {
    double u = rng_u01();
    if (u < 1e-300) u = 1e-300;
    return x0 * (pow(u, -1.0 / alpha) - 1.0);
}

static double sample_dist(const char *dist, double p1, double p2) {
    if (strcmp(dist, "uniform") == 0) {
        double lo = p1 - p2;
        if (lo < 0.0) lo = 0.0;
        return lo + (p1 + p2 - lo) * rng_u01();
    } else if (strcmp(dist, "gaussian") == 0) {
        double v;
        do { v = p1 + p2 * rng_normal(); } while (v <= 0.0);
        return v;
    } else if (strcmp(dist, "weibull") == 0) {
        return sample_weibull(p1, p2);
    } else if (strcmp(dist, "lomax") == 0) {
        return sample_lomax(p1, p2);
    }
    fprintf(stderr, "Unknown dist: %s\n", dist);
    exit(1);
}

/* ---------- Radix-2 1D & 2D FFT for exact kernel build ---------- */
static void fft1d(double *re, double *im, int n, int inv) {
    int j = 0;
    for (int i = 1; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) {
            double tr = re[i]; re[i] = re[j]; re[j] = tr;
            double ti = im[i]; im[i] = im[j]; im[j] = ti;
        }
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = (inv ? 2.0 : -2.0) * M_PI / len;
        double wlen_r = cos(ang), wlen_i = sin(ang);
        for (int i = 0; i < n; i += len) {
            double wr = 1.0, wi = 0.0;
            for (int k = 0; k < len / 2; k++) {
                double ur = re[i + k], ui = im[i + k];
                double vr = re[i + k + len / 2] * wr - im[i + k + len / 2] * wi;
                double vi = re[i + k + len / 2] * wi + im[i + k + len / 2] * wr;
                re[i + k] = ur + vr;
                im[i + k] = ui + vi;
                re[i + k + len / 2] = ur - vr;
                im[i + k + len / 2] = ui - vi;
                double nwr = wr * wlen_r - wi * wlen_i;
                wi = wr * wlen_i + wi * wlen_r;
                wr = nwr;
            }
        }
    }
    if (inv) {
        double invn = 1.0 / n;
        for (int i = 0; i < n; i++) { re[i] *= invn; im[i] *= invn; }
    }
}

static double *build_eshelby(int L, const char *mode, double beta, double *out_self) {
    int N = L * L;
    double *re = (double *)calloc(N, sizeof(double));
    double *im = (double *)calloc(N, sizeof(double));
    int is_picard = (strcmp(mode, "picard") == 0);
    int is_cont = (strcmp(mode, "continuum") == 0);
    if (!is_picard && !is_cont) {
        fprintf(stderr, "Unknown mode: %s (use picard|continuum)\n", mode);
        exit(1);
    }
    for (int ix = 0; ix < L; ix++) {
        int mx = (ix <= L / 2) ? ix : ix - L;
        double qx = is_picard ? 2.0 * sin(M_PI * mx / L) : 2.0 * M_PI * mx / L;
        for (int iy = 0; iy < L; iy++) {
            int my = (iy <= L / 2) ? iy : iy - L;
            double qy = is_picard ? 2.0 * sin(M_PI * my / L) : 2.0 * M_PI * my / L;
            double q2 = qx * qx + qy * qy;
            if (q2 > 0.0) {
                re[iy * L + ix] = -beta * 4.0 * qx * qx * qy * qy / (q2 * q2);
            }
        }
    }
    /* Row-wise inverse FFT */
    double *buf_r = (double *)malloc(L * sizeof(double));
    double *buf_i = (double *)malloc(L * sizeof(double));
    for (int iy = 0; iy < L; iy++) {
        fft1d(re + iy * L, im + iy * L, L, 1);
    }
    /* Col-wise inverse FFT */
    for (int ix = 0; ix < L; ix++) {
        for (int iy = 0; iy < L; iy++) {
            buf_r[iy] = re[iy * L + ix];
            buf_i[iy] = im[iy * L + ix];
        }
        fft1d(buf_r, buf_i, L, 1);
        for (int iy = 0; iy < L; iy++) {
            re[iy * L + ix] = buf_r[iy];
            im[iy * L + ix] = buf_i[iy];
        }
    }
    free(buf_r); free(buf_i); free(im);
    double self = -re[0];
    *out_self = self;
    double invs = 1.0 / self;
    for (int i = 0; i < N; i++) re[i] *= invs;
    return re;
}

/* ---------- Vectorizable 2D periodic stress update: sig[y*L+x] += ds * G[(y-y0)%L, (x-x0)%L] ---------- */
static inline void add_eshelby_2d(double * restrict sig, const double * restrict G,
                                  int L, int x0, int y0, double ds, int stress_ctrl, double self_factor) {
    int n0 = L - x0;
    for (int y = 0; y < L; y++) {
        int dy = y - y0;
        if (dy < 0) dy += L;
        const double * restrict gr = G + (size_t)dy * L;
        double * restrict sr = sig + (size_t)y * L;
        for (int x = 0; x < x0; x++) {
            sr[x] += ds * gr[x + n0];
        }
        for (int x = x0; x < L; x++) {
            sr[x] += ds * gr[x - x0];
        }
    }
    if (!stress_ctrl) {
        double shift = -ds / (self_factor * (double)L * (double)L);
        int N = L * L;
        for (int i = 0; i < N; i++) sig[i] += shift;
    }
}

/* ---------- Balanced random initial stress field (Popovic et al. 2018 exact row/col-conserving) ---------- */
static void init_balanced_stress(double *sig, int L, double s0) {
    int N = L * L;
    memset(sig, 0, (size_t)N * sizeof(double));
    if (s0 <= 0.0) return;
    /* Exact FFT projection: draw N(0, s0^2), apply Ghat_proj = I? No:
       project onto divergence-free field via exact Picard stress-balance kernel:
       sig_bal = G_raw * z (normalized to std s0), OR Popovic rectangle method!
       Let's use exact FFT force balance of random eigenstress (matches Pollard & Fielding 2022!):
       Wait: Popovic rectangle method preserves row/col sums and gives exact std s0.
       Here we use Popovic rectangle method (fast O(L^2), exact row/col sum = 0!). */
    for (int y = 0; y < L; y++) {
        for (int x = 0; x < L; x++) {
            double ds = 0.5 * s0 * rng_normal();
            int dx = 1 + (int)(rng_u64() % (uint64_t)(L - 1));
            int dy = 1 + (int)(rng_u64() % (uint64_t)(L - 1));
            int x2 = (x + L - dx) % L;
            int y2 = (y + L - dy) % L;
            sig[y * L + x] += ds;
            sig[y2 * L + x2] += ds;
            sig[y * L + x2] -= ds;
            sig[y2 * L + x] -= ds;
        }
    }
}

/* ---------- Exact linear solver (Gauss-Seidel/CG) for constant-traction band ---------- */
/* Solves sum_{j in band} G(r_i - r_j) gp_j = -dSigma (gp_j >= 0) */
static double solve_band_cg(const double *G, int L, int lb, int w, double dSigma,
                            double *gp_out, double *tip_r1_out) {
    int n = lb * w;
    double *r = (double *)malloc((size_t)n * sizeof(double));
    double *p = (double *)malloc((size_t)n * sizeof(double));
    double *Ap = (double *)malloc((size_t)n * sizeof(double));
    /* Solve A * gp = dSigma, where A = -G_band is symmetric positive definite */
    for (int i = 0; i < n; i++) {
        gp_out[i] = 0.0;
        r[i] = dSigma;
        p[i] = dSigma;
    }
    double rr = 0.0;
    for (int i = 0; i < n; i++) rr += r[i] * r[i];
    for (int iter = 0; iter < 500; iter++) {
        if (sqrt(rr / n) < 1e-12) break;
        double pAp = 0.0;
        for (int iy = 0; iy < w; iy++) {
            for (int ix = 0; ix < lb; ix++) {
                int idx = iy * lb + ix;
                double s = 0.0;
                for (int jy = 0; jy < w; jy++) {
                    int dy = iy - jy; if (dy < 0) dy += L;
                    const double *gr = G + (size_t)dy * L;
                    for (int jx = 0; jx < lb; jx++) {
                        int dx = ix - jx; if (dx < 0) dx += L;
                        s -= gr[dx] * p[jy * lb + jx];
                    }
                }
                Ap[idx] = s;
                pAp += p[idx] * s;
            }
        }
        double alpha = rr / pAp;
        double rr_new = 0.0;
        for (int i = 0; i < n; i++) {
            gp_out[i] += alpha * p[i];
            r[i] -= alpha * Ap[i];
            rr_new += r[i] * r[i];
        }
        double beta_cg = rr_new / rr;
        for (int i = 0; i < n; i++) p[i] = r[i] + beta_cg * p[i];
        rr = rr_new;
    }
    /* Compute max tip stress ahead of right tip (x = lb..lb+w+3, y = w/2) */
    int y0 = w / 2;
    double tip_max = -1e30;
    double tip_r1 = 0.0;
    int rlim = (w + 6 < L / 2 - lb / 2) ? (w + 6) : (L / 2 - lb / 2);
    for (int rr_x = 1; rr_x <= rlim; rr_x++) {
        int tx = lb - 1 + rr_x;
        double s = 0.0;
        for (int jy = 0; jy < w; jy++) {
            int dy = y0 - jy; if (dy < 0) dy += L;
            const double *gr = G + (size_t)dy * L;
            for (int jx = 0; jx < lb; jx++) {
                int dx = tx - jx; if (dx < 0) dx += L;
                s += gr[dx] * gp_out[jy * lb + jx];
            }
        }
        if (rr_x == 1) tip_r1 = s;
        if (s > tip_max) tip_max = s;
    }
    double sum_gp = 0.0;
    for (int i = 0; i < n; i++) sum_gp += gp_out[i];
    free(r); free(p); free(Ap);
    if (tip_r1_out) *tip_r1_out = tip_r1;
    (void)sum_gp;
    return tip_max;
}

/* ---------- Experiment A: Critical propagation stress Sigma_c(lb, w) ---------- */
static void run_expA(int argc, char **argv) {
    (void)argc;
    int L = atoi(argv[2]);
    const char *mode = argv[3];
    double beta = atof(argv[4]);
    const char *rule = argv[5]; /* cohesive | finite_drop | single_pass */
    int w = atoi(argv[6]);
    double m_mat = atof(argv[7]);  /* matrix sigma^Y */
    double mb = atof(argv[8]);     /* band sigma_b^Y (or Sigma_b for cohesive) */
    double sr = atof(argv[9]);     /* reset stress std (or fixed drop for single_pass) */
    const char *lb_str = argv[10];
    const char *out_path = argv[11];

    double self_factor = 0.0;
    double *G = build_eshelby(L, mode, beta, &self_factor);
    FILE *fp = fopen(out_path, "w");
    if (!fp) { perror(out_path); exit(1); }
    fprintf(fp, "L,mode,beta,rule,w,m_mat,mb,sr,self_factor,lb,Sigma_c,dSigma_c,tip_r1,tip_max,n_pass_max,n_events_at_crit\n");

    /* Parse comma-separated lb list */
    char buf[1024];
    strncpy(buf, lb_str, sizeof(buf) - 1);
    buf[sizeof(buf) - 1] = '\0';
    int N = L * L;
    double *sig = (double *)malloc((size_t)N * sizeof(double));
    double *sigY = (double *)malloc((size_t)N * sizeof(double));
    uint8_t *in_band = (uint8_t *)malloc((size_t)N);
    int *passes = (int *)malloc((size_t)N * sizeof(int));

    for (char *tok = strtok(buf, ","); tok; tok = strtok(NULL, ",")) {
        int lb = atoi(tok);
        if (lb >= L - 4) continue;
        if (strcmp(rule, "cohesive") == 0) {
            /* Exact: tip_max(dSigma=1) * (Sigma_c - mb) = m_mat - Sigma_c
               => Sigma_c = (m_mat + mb * tip_max) / (1 + tip_max)  -- wait!
               If m_mat is fixed sigma^Y, matrix breaks when Sigma + dSigma * tip_max = m_mat
               i.e. dSigma_c = (m_mat - mb) / (1 + tip_max), Sigma_c = mb + dSigma_c! */
            double *gp = (double *)malloc((size_t)lb * w * sizeof(double));
            double tip_r1 = 0.0;
            double tip_max = solve_band_cg(G, L, lb, w, 1.0, gp, &tip_r1);
            double dSigma_c = (m_mat - mb) / (1.0 + tip_max);
            double Sigma_c = mb + dSigma_c;
            double n_pass_max = 0.0;
            for (int i = 0; i < lb * w; i++) if (gp[i] * dSigma_c > n_pass_max) n_pass_max = gp[i] * dSigma_c;
            fprintf(fp, "%d,%s,%.4f,%s,%d,%.6f,%.6f,%.6f,%.8f,%d,%.8f,%.8f,%.8f,%.8f,%.4f,0\n",
                    L, mode, beta, rule, w, m_mat, mb, sr, self_factor, lb, Sigma_c, dSigma_c,
                    tip_r1 * dSigma_c, tip_max * dSigma_c, n_pass_max);
            printf("expA cohesive L=%d %s w=%d lb=%3d: Sigma_c=%.5f dSigma_c=%.5f tip1/dS=%.5f tipmax/dS=%.5f\n",
                   L, mode, w, lb, Sigma_c, dSigma_c, tip_r1, tip_max);
            free(gp);
        } else if (strcmp(rule, "single_pass") == 0) {
            /* Each site in [0,lb)x[0,w) drops once by sr; tip max forward stress */
            int y0 = w / 2;
            double tip_r1 = 0.0, tip_max = -1e30;
            for (int rr = 1; rr <= w + 6 && rr < L / 2 - lb / 2; rr++) {
                int tx = lb - 1 + rr;
                double s = 0.0;
                for (int jy = 0; jy < w; jy++) {
                    int dy = y0 - jy; if (dy < 0) dy += L;
                    for (int jx = 0; jx < lb; jx++) {
                        int dx = tx - jx; if (dx < 0) dx += L;
                        s += G[(size_t)dy * L + dx] * sr;
                    }
                }
                if (rr == 1) tip_r1 = s;
                if (s > tip_max) tip_max = s;
            }
            double Sigma_c = m_mat - tip_max;
            fprintf(fp, "%d,%s,%.4f,%s,%d,%.6f,%.6f,%.6f,%.8f,%d,%.8f,%.8f,%.8f,%.8f,1.0,0\n",
                    L, mode, beta, rule, w, m_mat, mb, sr, self_factor, lb, Sigma_c, Sigma_c - mb,
                    tip_r1, tip_max);
            printf("expA single_pass L=%d %s w=%d lb=%3d: Sigma_c=%.5f tip1=%.5f tipmax=%.5f\n",
                   L, mode, w, lb, Sigma_c, tip_r1, tip_max);
        } else if (strcmp(rule, "finite_drop") == 0) {
            /* Bisect Sigma in [0.05*mb, m_mat] to find exact stress where a site outside the initial scar yields.
               Scar: x in [0, lb), y in [0, w), has sigmaY = mb; reset stress -> 0 (or fixed sr as reset value!).
               Actually sr is the fixed reset stress sigma_reset (e.g. 0.0), matching Popovic et al. 2018! */
            double lo = 0.0, hi = m_mat;
            int last_ev = 0, last_pmax = 0;
            double last_tip1 = 0.0, last_tipmax = 0.0;
            for (int bis = 0; bis < 22; bis++) {
                double mid = 0.5 * (lo + hi);
                for (int i = 0; i < N; i++) {
                    sig[i] = mid;
                    sigY[i] = m_mat;
                    in_band[i] = 0;
                    passes[i] = 0;
                }
                for (int jy = 0; jy < w; jy++) {
                    for (int jx = 0; jx < lb; jx++) {
                        int idx = jy * L + jx;
                        sigY[idx] = mb;
                        in_band[idx] = 1;
                    }
                }
                int broke_out = 0;
                int nev = 0;
                int max_ev = 40000;
                /* Relax ONLY inside the scar (checking whether any outside site exceeds m_mat) */
                while (nev < max_ev) {
                    int best = -1;
                    double best_ex = 0.0;
                    for (int jy = 0; jy < w; jy++) {
                        for (int jx = 0; jx < lb; jx++) {
                            int idx = jy * L + jx;
                            double ex = sig[idx] - sigY[idx];
                            if (ex > best_ex) { best_ex = ex; best = idx; }
                        }
                    }
                    if (best < 0) {
                        /* Check if any outside site exceeded m_mat */
                        for (int i = 0; i < N; i++) {
                            if (!in_band[i] && sig[i] >= m_mat) { broke_out = 1; break; }
                        }
                        break;
                    }
                    int bx = best % L, by = best / L;
                    double ds = sig[best] - sr;
                    if (ds <= 0.0) break;
                    add_eshelby_2d(sig, G, L, bx, by, ds, 1, self_factor);
                    passes[best]++;
                    nev++;
                    /* Check immediately outside at tip during avalanche too */
                    for (int i = 0; i < N; i++) {
                        if (!in_band[i] && sig[i] >= m_mat) { broke_out = 1; break; }
                    }
                    if (broke_out) break;
                }
                if (nev >= max_ev) broke_out = 1;
                if (broke_out) {
                    hi = mid;
                } else {
                    lo = mid;
                    last_ev = nev;
                    last_pmax = 0;
                    for (int i = 0; i < N; i++) if (passes[i] > last_pmax) last_pmax = passes[i];
                    int y0 = w / 2;
                    last_tip1 = sig[y0 * L + lb] - mid;
                    last_tipmax = -1e30;
                    for (int rr = 1; rr <= w + 6 && rr < L / 2 - lb / 2; rr++) {
                        double v = sig[y0 * L + lb - 1 + rr] - mid;
                        if (v > last_tipmax) last_tipmax = v;
                    }
                }
            }
            double Sigma_c = 0.5 * (lo + hi);
            fprintf(fp, "%d,%s,%.4f,%s,%d,%.6f,%.6f,%.6f,%.8f,%d,%.8f,%.8f,%.8f,%.8f,%d,%d\n",
                    L, mode, beta, rule, w, m_mat, mb, sr, self_factor, lb, Sigma_c, Sigma_c - 0.5 * (mb + sr),
                    last_tip1, last_tipmax, last_pmax, last_ev);
            printf("expA finite_drop L=%d %s w=%d lb=%3d: Sigma_c=%.5f tip1=%.5f tipmax=%.5f pmax=%d nev=%d\n",
                   L, mode, w, lb, Sigma_c, last_tip1, last_tipmax, last_pmax, last_ev);
        }
    }
    fclose(fp);
    free(G); free(sig); free(sigY); free(in_band); free(passes);
}

/* ---------- Experiment B: Arrest-length distribution & runaway probability ---------- */
#ifdef COHESIVE_TILES
#include "cohesive_tiles.h"
#endif

static void run_expB(int argc, char **argv) {
    if (argc != 16 && argc != 17) {
        fprintf(stderr, "expB requires L kernel beta dist p1 p2 dSigma_list w l0 nsamp ctrl geom seed out.csv [row_trace.csv]\n");
        exit(1);
    }
    int L = atoi(argv[2]);
    const char *mode = argv[3];
    double beta = atof(argv[4]);
    const char *dist = argv[5];
    double p1 = atof(argv[6]);
    double p2 = atof(argv[7]);
    const char *dS_str = argv[8];   /* comma-separated DeltaSigma values */
    int w = atoi(argv[9]);
    int l0 = atoi(argv[10]);
    int nsamp = atoi(argv[11]);
    const char *ctrl = argv[12];    /* stress | strain */
    const char *geom = argv[13];
    uint64_t seed = strtoull(argv[14], NULL, 10);
    const char *out_path = argv[15];

    int stress_ctrl = (strcmp(ctrl, "stress") == 0);
    int tips_only = (strcmp(geom, "tip_cohesive") == 0);
    int row_only = tips_only || (strcmp(geom, "row_cohesive") == 0);
    int is_coh = row_only || (strcmp(geom, "2d_cohesive") == 0);
    int is_2d = is_coh || (strcmp(geom, "2d_epm") == 0);
    if (row_only && (w != 1 || !stress_ctrl || l0 < 1 || l0 >= L / 2)) {
        fprintf(stderr, "Use w=1, stress and 1 <= l0 < L/2 for the masked controls.\n");
        exit(1);
    }
    if (!is_2d && strcmp(geom, "1d_straight") && strcmp(geom, "1d_skip")) {
        fprintf(stderr, "Unknown geometry: %s\n", geom);
        exit(1);
    }
    FILE *trace = NULL;
    if (argc == 17) {
        if (!row_only) {
            fprintf(stderr, "The optional disorder trace is for masked controls.\n");
            exit(1);
        }
        trace = fopen(argv[16], "w");
        if (!trace) { perror(argv[16]); exit(1); }
    }
    double self_factor = 0.0;
    double *G = build_eshelby(L, mode, beta, &self_factor);
    rng_seed(seed);

    FILE *fp = fopen(out_path, "w");
    if (!fp) { perror(out_path); exit(1); }
    fprintf(fp, "L,mode,beta,dist,p1,p2,w,l0,ctrl,geom,dSigma,sample,lb_final,advance,runaway,x_tip_R,x_tip_L,x_bulk_mean,n_offband,n_total_ev,band_width_eff,n_pass_max,dSigma_final\n");

    int max_lb = L / 2; /* runaway span, for every geometry */
    int max_r = (strcmp(geom, "1d_skip") == 0) ? 16 : 1;

    double *tau_tbl = NULL;
    double *slip_sum_tbl = NULL;
    if (strcmp(geom, "1d_straight") == 0 || strcmp(geom, "1d_skip") == 0) {
        tau_tbl = (double *)calloc((size_t)(max_lb + 2) * max_r, sizeof(double));
        slip_sum_tbl = (double *)calloc((size_t)(max_lb + 2), sizeof(double));
        double *gp = (double *)malloc((size_t)max_lb * w * sizeof(double));
        int y0 = w / 2;
        for (int lb = 1; lb <= max_lb; lb++) {
            solve_band_cg(G, L, lb, w, 1.0, gp, NULL);
            double sg = 0.0;
            for (int i = 0; i < lb * w; i++) sg += gp[i];
            slip_sum_tbl[lb] = sg;
            for (int rr = 1; rr <= max_r; rr++) {
                int tx = lb - 1 + rr;
                double s = 0.0;
                for (int jy = 0; jy < w; jy++) {
                    int dy = y0 - jy; if (dy < 0) dy += L;
                    const double *gr = G + (size_t)dy * L;
                    for (int jx = 0; jx < lb; jx++) {
                        int dx = tx - jx; if (dx < 0) dx += L;
                        s += gr[dx] * gp[jy * lb + jx];
                    }
                }
                tau_tbl[(size_t)lb * max_r + (rr - 1)] = s;
            }
        }
        free(gp);
    }

    char buf[1024];
    strncpy(buf, dS_str, sizeof(buf) - 1);
    buf[sizeof(buf) - 1] = '\0';

    int N = L * L;
#ifdef COHESIVE_TILES
    struct tile_search search = {0};
    int use_tiles = is_coh && !row_only && stress_ctrl && L >= TILE;
    if (use_tiles) init_tiles(&search, L, G);
#else
    int use_tiles = 0;
#endif
    double *x_line = (double *)malloc((size_t)L * sizeof(double));
    uint8_t *y_line = (uint8_t *)malloc((size_t)L);
    double *sig = NULL, *sigY = NULL;
    uint8_t *broken = NULL;
    int *passes = NULL;
    if (is_2d) {
        sig = (double *)malloc((size_t)N * sizeof(double));
        sigY = (double *)malloc((size_t)N * sizeof(double));
        broken = (uint8_t *)malloc((size_t)N);
        passes = (int *)malloc((size_t)N * sizeof(int));
    }

    for (char *tok = strtok(buf, ","); tok; tok = strtok(NULL, ",")) {
        double dS0 = atof(tok);
        int n_run = 0;
        double sum_adv = 0.0, sum_xtip = 0.0;
        int n_arr = 0;
        for (int s = 0; s < nsamp; s++) {
            if (!is_2d) {
                /* 1D line of thresholds x_i = sigma_i^Y - Sigma_0 */
                double xb = 0.0;
                for (int i = 0; i < L; i++) {
                    x_line[i] = sample_dist(dist, p1, p2);
                    y_line[i] = 0;
                    xb += x_line[i];
                }
                xb /= L;
                int xl = L / 2 - l0 / 2;
                int xr = xl + l0 - 1;
                for (int i = xl; i <= xr; i++) y_line[i] = 1;
                int runaway = 0;
                double dS_cur = dS0;
                while (1) {
                    int lb = xr - xl + 1;
                    if (lb >= max_lb) { runaway = 1; break; }
                    if (!stress_ctrl) {
                        dS_cur = dS0 / (1.0 + slip_sum_tbl[lb] / (self_factor * (double)L * (double)L));
                    }
                    int moved = 0;
                    if (strcmp(geom, "1d_straight") == 0) {
                        double tau = dS_cur * tau_tbl[(size_t)lb * max_r];
                        if (xr + 1 < L && !y_line[xr + 1] && x_line[xr + 1] <= tau) {
                            y_line[++xr] = 1; moved = 1;
                        }
                        if (!moved && xl - 1 >= 0 && !y_line[xl - 1] && x_line[xl - 1] <= tau) {
                            y_line[--xl] = 1; moved = 1;
                        }
                    } else { /* 1d_skip: check up to max_r sites ahead of both tips */
                        int best_pos = -1, side = 0;
                        for (int rr = 1; rr <= max_r; rr++) {
                            double tau = dS_cur * tau_tbl[(size_t)lb * max_r + (rr - 1)];
                            if (xr + rr < L && !y_line[xr + rr] && x_line[xr + rr] <= tau) {
                                best_pos = xr + rr; side = 1; break;
                            }
                            if (xl - rr >= 0 && !y_line[xl - rr] && x_line[xl - rr] <= tau) {
                                best_pos = xl - rr; side = -1; break;
                            }
                        }
                        if (best_pos >= 0) {
                            if (side == 1) {
                                for (int i = xr + 1; i <= best_pos; i++) y_line[i] = 1;
                                xr = best_pos;
                            } else {
                                for (int i = best_pos; i < xl; i++) y_line[i] = 1;
                                xl = best_pos;
                            }
                            moved = 1;
                        }
                    }
                    if (!moved) break;
                }
                int lb_f = xr - xl + 1;
                double xtipR = (xr + 1 < L) ? x_line[xr + 1] : -1.0;
                double xtipL = (xl - 1 >= 0) ? x_line[xl - 1] : -1.0;
                fprintf(fp, "%d,%s,%.4f,%s,%.5f,%.5f,%d,%d,%s,%s,%.6f,%d,%d,%d,%d,%.6f,%.6f,%.6f,0,%d,%.3f,0,%.6f\n",
                        L, mode, beta, dist, p1, p2, w, l0, ctrl, geom, dS0, s,
                        lb_f, lb_f - l0, runaway, xtipR, xtipL, xb, lb_f - l0, (double)w, dS_cur);
                if (runaway) n_run++;
                else { sum_adv += (lb_f - l0); sum_xtip += 0.5 * (xtipR + xtipL); n_arr++; }
            } else {
                /* Cohesive dynamics, including the two masks, or finite-drop EPM */
                double xb = 0.0;
                /* For cohesive: Sigma_0 = dS0, band traction Sigma_b = 0, matrix sigY = dS0 + x_i.
                   For 2d_epm:   band sigma_b^Y = 1.0, reset -> 0.0, effective Sigma_b ~ 0.5,
                                 matrix sigY = (dS0 + 0.5) + x_i, initial sig = dS0 + 0.5. */
                double sig0 = is_coh ? dS0 : (dS0 + 0.5);
                double sig_b_reset = 0.0;
                double sigY_band = is_coh ? 0.0 : 1.0;
                int y0 = L / 2;
                int xl0 = L / 2 - l0 / 2;
                int xr0 = xl0 + l0 - 1;
                /* Always take L^2 draws, including the seed and any masked sites.
                   No further random numbers are used during the avalanche. */
                for (int i = 0; i < N; i++) {
                    double xi = sample_dist(dist, p1, p2);
                    if (trace && i >= y0*L && i < (y0+1)*L)
                        fprintf(trace, "%.17g%c", xi, i+1 == (y0+1)*L ? '\n' : ',');
                    sig[i] = sig0;
                    sigY[i] = sig0 + xi;
                    broken[i] = 0;
                    passes[i] = 0;
                    xb += xi;
                }
                xb /= N;
                for (int dy = -(w / 2); dy <= (w - 1) / 2; dy++) {
                    int y = (y0 + dy + L) % L;
                    for (int x = xl0; x <= xr0; x++) {
                        int idx = y * L + x;
                        broken[idx] = 1;
                        sigY[idx] = sigY_band;
                    }
                }
                /* Iterative exact relaxation / avalanche */
                int nev = 0, n_off = 0, pmax = 0;
                int min_x = xl0, max_x = xr0;
                int runaway = 0;
                int max_ev = is_coh ? (L * 80) : (L * 200);
                while (nev < max_ev) {
                    /* First yield the site with the largest excess (broken or intact) */
                    int best = -1;
                    double best_ex = 1e-9;
                    /* The only change in eligibility. Re-yielding is allowed
                       throughout the scar in all three cohesive geometries.
                       A jump does not automatically break intervening sites. */
                    int first = 0, end = N;
                    if (row_only) {
                        first = y0 * L;
                        end = first + L;
                        if (tips_only) {
                            first += min_x - 1;
                            end = y0 * L + max_x + 2;
                        }
                    }
#ifdef COHESIVE_TILES
                    if (use_tiles) {
                        best = tile_argmax(&search, L, G, sig, sigY, nev, sig0);
                    } else
#endif
                    for (int i = first; i < end; i++) {
                        double ex = sig[i] - sigY[i];
                        if (ex > best_ex) { best_ex = ex; best = i; }
                    }
                    if (best < 0) break;
                    int bx = best % L, by = best / L;
                    if (!broken[best]) {
                        broken[best] = 1;
                        sigY[best] = sigY_band;
                        int dy = by - y0;
                        if (dy > L / 2) dy -= L;
                        if (dy < -L / 2) dy += L;
                        if (abs(dy) > (w / 2 + 1)) n_off++;
                        /* Track the x extent inside the measuring strip. */
                        int dx_c = bx - L / 2;
                        if (dx_c > L / 2) dx_c -= L;
                        if (dx_c < -L / 2) dx_c += L;
                        int x_unw = L / 2 + dx_c;
                        if (abs(dy) <= (w / 2 + 2)) {
                            if (x_unw < min_x) min_x = x_unw;
                            if (x_unw > max_x) max_x = x_unw;
                        }
                        if (max_x - min_x + 1 >= L / 2) {
                            runaway = 1;
                            /* Break once runaway threshold reached (consistent with 1D max_lb = L/2) */
                            break;
                        }
                    }
                    double ds = sig[best] - sig_b_reset;
                    if (ds < 1e-10) break;
                    /* Masked-out rows cannot feed back under stress control.
                       Update the y=y0 slice of exactly the same 2D kernel.
                       -DMASK_FULL_UPDATE retains even the passive stresses. */
#ifdef COHESIVE_TILES
                    if (use_tiles) {
                        search.source[nev] = best;
                        search.drop[nev] = ds;
                    } else
#endif
#ifndef MASK_FULL_UPDATE
                    if (row_only) {
                        double *sr = sig + y0 * L;
                        for (int x = 0; x < bx; x++) sr[x] += ds * G[x + (L - bx)];
                        for (int x = bx; x < L; x++) sr[x] += ds * G[x - bx];
                    } else
#endif
                    add_eshelby_2d(sig, G, L, bx, by, ds, stress_ctrl, self_factor);
                    passes[best]++;
                    if (passes[best] > pmax) pmax = passes[best];
                    nev++;
                }
                if (nev >= max_ev) runaway = 1;
                int lb_f = max_x - min_x + 1;
                int n_broken_total = 0;
                for (int i = 0; i < N; i++) if (broken[i]) n_broken_total++;
                double weff = (double)n_broken_total / (double)lb_f;
                int txR = (max_x + 1) % L, txL = (min_x - 1 + L) % L;
                double xtipR = sigY[y0 * L + txR] - sig0;
                double xtipL = sigY[y0 * L + txL] - sig0;
                double dS_cur = 0.0;
                if (row_only || use_tiles) {
                    dS_cur = sig0; /* fixed applied stress, passive rows omitted */
                } else {
                    for (int i = 0; i < N; i++) dS_cur += sig[i];
                    dS_cur /= N;
                }
                if (!is_coh) dS_cur -= 0.5;
                fprintf(fp, "%d,%s,%.4f,%s,%.5f,%.5f,%d,%d,%s,%s,%.6f,%d,%d,%d,%d,%.6f,%.6f,%.6f,%d,%d,%.3f,%d,%.6f\n",
                        L, mode, beta, dist, p1, p2, w, l0, ctrl, geom, dS0, s,
                        lb_f, lb_f - l0, runaway, xtipR, xtipL, xb, n_off, nev, weff, pmax, dS_cur);
                if (runaway) n_run++;
                else { sum_adv += (lb_f - l0); sum_xtip += 0.5 * (xtipR + xtipL); n_arr++; }
            }
        }
        printf("expB %s L=%d %s(%.3f,%.3f) w=%d l0=%d dS=%.4f: P_run=%.4f (%d/%d) mean_adv_arr=%.2f x_tip_arr=%.4f\n",
               geom, L, dist, p1, p2, w, l0, dS0, (double)n_run / nsamp, n_run, nsamp,
               n_arr ? sum_adv / n_arr : -1.0, n_arr ? sum_xtip / n_arr : -1.0);
        fflush(stdout);
    }

    fclose(fp);
    if (trace) fclose(trace);
    free(G); free(x_line); free(y_line);
#ifdef COHESIVE_TILES
    if (use_tiles) free_tiles(&search);
#endif
    if (tau_tbl) free(tau_tbl);
    if (slip_sum_tbl) free(slip_sum_tbl);
    if (is_2d) { free(sig); free(sigY); free(broken); free(passes); }
}

/* ---------- Experiment C: Full unconstrained strain-controlled AQS ---------- */
static void run_expC(int argc, char **argv) {
    (void)argc;
    int L = atoi(argv[2]);
    const char *mode = argv[3];
    double beta = atof(argv[4]);
    const char *kind = argv[5]; /* gauss_pf | weibull_pf | rejuv_seed */
    double param = atof(argv[6]); /* l0 for gauss_pf/weibull_pf; m_mat for rejuv_seed */
    int seed_len = atoi(argv[7]);
    int seed_w = atoi(argv[8]);
    int nsamp = atoi(argv[9]);
    double dgamma_min = atof(argv[10]); /* 0 for exact event-driven */
    uint64_t seed = strtoull(argv[11], NULL, 10);
    const char *out_ev = argv[12];
    const char *out_cv = argv[13];

    double self_factor = 0.0;
    double *G = build_eshelby(L, mode, beta, &self_factor);
    int N = L * L;
    rng_seed(seed);

    FILE *fe = fopen(out_ev, "w");
    FILE *fc = fopen(out_cv, "w");
    if (!fe || !fc) { perror("open expC out"); exit(1); }
    fprintf(fe, "L,mode,kind,param,seed_len,sample,av_id,gamma,Sigma_pre,Sigma_post,dSigma_drop,S,n_unique,span_x,span_y,l_band,w_eff,orient,pmax,x_tip_mean,x_bulk_mean,n_offband_frac,is_spanning,tip_stress_excess,is_seed_trig\n");
    fprintf(fc, "L,mode,kind,param,seed_len,sample,gamma_peak,Sigma_peak,Sigma_ss,dSigma_tot,dSigma_max_av,l_band_max_av,w_eff_max_av,n_av_ge5,n_arrested,n_spanning,x_tip_max_av,x_bulk_max_av\n");

    double *sig = (double *)malloc((size_t)N * sizeof(double));
    double *sig_pre = (double *)malloc((size_t)N * sizeof(double));
    double *sigY = (double *)malloc((size_t)N * sizeof(double));
    double *sigY_pre = (double *)malloc((size_t)N * sizeof(double));
    uint8_t *active = (uint8_t *)malloc((size_t)N);
    int *ev_list = (int *)malloc((size_t)N * sizeof(int));
    int *cnt = (int *)calloc((size_t)N, sizeof(int));

    /* Compute Weibull k from std = param if weibull_pf */
    double wb_k = 2.0;
    if (strcmp(kind, "weibull_pf") == 0) {
        /* Bisect k so Gamma(1+2/k)/Gamma(1+1/k)^2 - 1 = param^2 */
        double target = param * param;
        double klo = 0.5, khi = 60.0;
        for (int it = 0; it < 60; it++) {
            double km = 0.5 * (klo + khi);
            double g1 = tgamma(1.0 + 1.0 / km);
            double g2 = tgamma(1.0 + 2.0 / km);
            double v = g2 / (g1 * g1) - 1.0;
            if (v > target) klo = km; else khi = km;
        }
        wb_k = 0.5 * (klo + khi);
    }
    double wb_k_w = 2.101349; /* std = 0.5 for unit mean Weibull */

    double gmax_limit = (strcmp(kind, "rejuv_seed") == 0) ? (param + 0.3) : 1.35;
    int *hist_rc = (int *)malloc((size_t)L * sizeof(int));

    for (int s = 0; s < nsamp; s++) {
        double gamma = 0.0;
        if (strcmp(kind, "gauss_pf") == 0) {
            init_balanced_stress(sig, L, param);
            for (int i = 0; i < N; i++) sigY[i] = 1.0;
        } else if (strcmp(kind, "weibull_pf") == 0) {
            memset(sig, 0, (size_t)N * sizeof(double));
            for (int i = 0; i < N; i++) sigY[i] = sample_weibull(1.0, wb_k);
        } else if (strcmp(kind, "rejuv_seed") == 0) {
            init_balanced_stress(sig, L, 0.25);
            for (int i = 0; i < N; i++) sigY[i] = param + 0.05 * rng_normal();
        } else {
            fprintf(stderr, "Unknown kind: %s\n", kind);
            exit(1);
        }
        /* Optional soft seed centered at (L/2, L/2) */
        int y_seed = L / 2;
        int xl_seed = L / 2 - seed_len / 2;
        int xr_seed = xl_seed + seed_len - 1;
        if (seed_len > 0) {
            for (int dy = -(seed_w / 2); dy <= (seed_w - 1) / 2; dy++) {
                int y = (y_seed + dy + L) % L;
                for (int x = xl_seed; x <= xr_seed; x++) {
                    sigY[y * L + x] = (strcmp(kind, "rejuv_seed") == 0) ? 1.0 : 0.45;
                }
            }
        }

        double Sigma_peak = -1e30, gamma_peak = 0.0;
        double dSigma_max_av = 0.0, l_band_max_av = 0.0, w_eff_max_av = 0.0;
        double x_tip_max_av = 0.0, x_bulk_max_av = 0.0;
        double ss_sum = 0.0; int ss_cnt = 0;
        int n_av_ge5 = 0, n_arr = 0, n_span = 0;
        int av_id = 0;

        while (gamma < gmax_limit) {
            /* Find minimum dgamma to trigger next site */
            double dgam = 1e30;
            int trig_i = 0;
            for (int i = 0; i < N; i++) {
                double g = sigY[i] - sig[i];
                if (g < dgam) { dgam = g; trig_i = i; }
            }
            if (dgam < dgamma_min) dgam = dgamma_min;
            if (dgam < 0.0) dgam = 0.0;
            gamma += dgam;
            for (int i = 0; i < N; i++) sig[i] += dgam;
            /* Guarantee at least the weakest site crosses threshold (avoid 1-ULP stall) */
            if (sig[trig_i] <= sigY[trig_i]) sig[trig_i] = sigY[trig_i] + 1e-12;

            double Sig_pre = 0.0;
            for (int i = 0; i < N; i++) Sig_pre += sig[i];
            Sig_pre /= N;
            if (Sig_pre > Sigma_peak) { Sigma_peak = Sig_pre; gamma_peak = gamma; }
            if (gamma > gmax_limit - 0.2) { ss_sum += Sig_pre; ss_cnt++; }

            /* Snapshot pre-avalanche thresholds for tip measurement */
            memcpy(sig_pre, sig, (size_t)N * sizeof(double));
            memcpy(sigY_pre, sigY, (size_t)N * sizeof(double));

            /* Run avalanche */
            int S = 0, n_uniq = 0, pmax = 0;
            int first_x = -1, first_y = -1;
            int is_seed_trig = 0;
            int max_S = 10 * N;
            if (max_S > 160000) max_S = 160000;
            while (S < max_S) {
                int best = -1;
                double best_ex = 0.0;
                for (int i = 0; i < N; i++) {
                    double ex = sig[i] - sigY[i];
                    if (ex > best_ex) { best_ex = ex; best = i; }
                }
                if (best < 0) break;
                int bx = best % L, by = best / L;
                if (S == 0) {
                    first_x = bx; first_y = by;
                    if (seed_len > 0 && abs(by - y_seed) <= seed_w && bx >= xl_seed - 1 && bx <= xr_seed + 1)
                        is_seed_trig = 1;
                }
                double s_new = 0.0;
                if (strcmp(kind, "gauss_pf") == 0) {
                    s_new = 0.02 * rng_normal();
                    sigY[best] = 1.0;
                } else if (strcmp(kind, "weibull_pf") == 0) {
                    s_new = 0.02 * rng_normal();
                    sigY[best] = sample_weibull(1.0, wb_k_w);
                } else { /* rejuv_seed */
                    s_new = 0.1 * rng_normal();
                    sigY[best] = 1.0 + 0.1 * rng_normal();
                    if (sigY[best] < 0.5) sigY[best] = 0.5;
                }
                double ds = sig[best] - s_new;
                if (ds <= 0.0) ds = 1e-6;
                add_eshelby_2d(sig, G, L, bx, by, ds, 0, self_factor);
                if (cnt[best] == 0) {
                    ev_list[n_uniq++] = best;
                }
                cnt[best]++;
                if (cnt[best] > pmax) pmax = cnt[best];
                S++;
            }
            if (S == 0) continue;

            double Sig_post = 0.0;
            for (int i = 0; i < N; i++) Sig_post += sig[i];
            Sig_post /= N;
            double ddrop = Sig_pre - Sig_post;

            if (S >= 5) {
                n_av_ge5++;
                /* Compute unwrapped bounding span in x and y relative to first event */
                int minx = 0, maxx = 0, miny = 0, maxy = 0;
                double sum_dx2 = 0.0, sum_dy2 = 0.0;
                for (int k = 0; k < n_uniq; k++) {
                    int idx = ev_list[k];
                    int x = idx % L, y = idx / L;
                    int dx = x - first_x; if (dx > L / 2) dx -= L; if (dx < -L / 2) dx += L;
                    int dy = y - first_y; if (dy > L / 2) dy -= L; if (dy < -L / 2) dy += L;
                    if (dx < minx) minx = dx;
                    if (dx > maxx) maxx = dx;
                    if (dy < miny) miny = dy;
                    if (dy > maxy) maxy = dy;
                    sum_dx2 += (double)dx * dx;
                    sum_dy2 += (double)dy * dy;
                }
                int span_x = maxx - minx + 1;
                int span_y = maxy - miny + 1;
                int orient = (sum_dx2 >= sum_dy2) ? 0 : 1; /* 0 = horizontal (along x), 1 = vertical */
                int l_band = (orient == 0) ? span_x : span_y;
                double w_eff = (double)n_uniq / (double)l_band;
                int is_spanning = (l_band >= L - 2) ? 1 : 0;
                if (is_spanning) n_span++; else n_arr++;

                /* Off-band fraction: sites > 1 lattice unit from modal band row/col */
                memset(hist_rc, 0, (size_t)L * sizeof(int));
                int modal_coord = (orient == 0) ? first_y : first_x;
                int best_c = 0;
                for (int k = 0; k < n_uniq; k++) {
                    int coord = (orient == 0) ? (ev_list[k] / L) : (ev_list[k] % L);
                    hist_rc[coord]++;
                    if (hist_rc[coord] > best_c) { best_c = hist_rc[coord]; modal_coord = coord; }
                }
                int n_off = 0;
                int b_lo = 100000, b_hi = -100000;
                for (int k = 0; k < n_uniq; k++) {
                    int idx = ev_list[k];
                    int x = idx % L, y = idx / L;
                    int perp = (orient == 0) ? (y - modal_coord) : (x - modal_coord);
                    if (perp > L / 2) perp -= L;
                    if (perp < -L / 2) perp += L;
                    int par = (orient == 0) ? (x - first_x) : (y - first_y);
                    if (par > L / 2) par -= L;
                    if (par < -L / 2) par += L;
                    if (abs(perp) > 1) n_off++;
                    else {
                        if (par < b_lo) b_lo = par;
                        if (par > b_hi) b_hi = par;
                    }
                }
                double off_frac = (double)n_off / (double)n_uniq;
                /* Pre-avalanche threshold x_tip at the two arrested ends (one site ahead along modal_coord) */
                double x_tip = -1.0, tip_ex = -1.0;
                if (!is_spanning && b_lo <= b_hi) {
                    int n_t = 0; double xt = 0.0, te = 0.0;
                    for (int side = -1; side <= 1; side += 2) {
                        int par_t = (side == 1) ? (b_hi + 1) : (b_lo - 1);
                        int tx = (orient == 0) ? ((first_x + par_t + 2 * L) % L) : modal_coord;
                        int ty = (orient == 0) ? modal_coord : ((first_y + par_t + 2 * L) % L);
                        int tidx = ty * L + tx;
                        xt += sigY_pre[tidx] - sig_pre[tidx];
                        te += sig[tidx] - sig_pre[tidx];
                        n_t++;
                    }
                    x_tip = xt / n_t;
                    tip_ex = te / n_t;
                }
                /* Sample pre-avalanche margins at a fixed stride (exclude active sites) */
                double xb = 0.0;
                int nb = 0;
                int step = (N > 4096) ? (N / 1024) : 1;
                for (int i = 0; i < N; i += step) {
                    if (cnt[i] == 0) { xb += sigY_pre[i] - sig_pre[i]; nb++; }
                }
                xb = nb ? (xb / nb) : 0.0;

                if (ddrop > dSigma_max_av) {
                    dSigma_max_av = ddrop;
                    l_band_max_av = l_band;
                    w_eff_max_av = w_eff;
                    x_tip_max_av = x_tip;
                    x_bulk_max_av = xb;
                }
                /* Only write notable events (S >= 16 or spanning or large drops) to keep CSV small */
                if (S >= 16 || is_spanning || ddrop > 0.005) {
                    fprintf(fe, "%d,%s,%s,%.4f,%d,%d,%d,%.6f,%.6f,%.6f,%.6f,%d,%d,%d,%d,%d,%.3f,%d,%d,%.6f,%.6f,%.4f,%d,%.6f,%d\n",
                            L, mode, kind, param, seed_len, s, av_id, gamma, Sig_pre, Sig_post, ddrop,
                            S, n_uniq, span_x, span_y, l_band, w_eff, orient, pmax, x_tip, xb, off_frac, is_spanning, tip_ex, is_seed_trig);
                }
                av_id++;
            }
            for (int k = 0; k < n_uniq; k++) cnt[ev_list[k]] = 0;
        }
        double Sig_ss = ss_cnt ? (ss_sum / ss_cnt) : 0.0;
        double dS_tot = Sigma_peak - Sig_ss;
        fprintf(fc, "%d,%s,%s,%.4f,%d,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.1f,%.3f,%d,%d,%d,%.6f,%.6f\n",
                L, mode, kind, param, seed_len, s, gamma_peak, Sigma_peak, Sig_ss, dS_tot,
                dSigma_max_av, l_band_max_av, w_eff_max_av, n_av_ge5, n_arr, n_span, x_tip_max_av, x_bulk_max_av);
        if ((s + 1) % ((nsamp >= 10) ? (nsamp / 5) : 1) == 0 || s == nsamp - 1) {
            printf("expC %s L=%d p=%.3f sl=%d s=%d/%d: gp=%.3f Sp=%.4f Sss=%.4f dSmax=%.4f lmax=%.0f w=%.2f arr=%d span=%d\n",
                   kind, L, param, seed_len, s + 1, nsamp, gamma_peak, Sigma_peak, Sig_ss,
                   dSigma_max_av, l_band_max_av, w_eff_max_av, n_arr, n_span);
            fflush(stdout);
        }
    }
    fclose(fe); fclose(fc);
    free(G); free(sig); free(sig_pre); free(sigY); free(sigY_pre);
    free(active); free(ev_list); free(cnt); free(hist_rc);
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "Usage: %s expA|expB|expC ...\n", argv[0]);
        return 1;
    }
    if (strcmp(argv[1], "expA") == 0) run_expA(argc, argv);
    else if (strcmp(argv[1], "expB") == 0) run_expB(argc, argv);
    else if (strcmp(argv[1], "expC") == 0) run_expC(argc, argv);
    else { fprintf(stderr, "Unknown subcommand: %s\n", argv[1]); return 1; }
    return 0;
}
