/*
 * nrch1d.c — Fast 1D stochastic Brauns-Marchetti NRCH solver (periodic domain [0, L]).
 *
 * Equations:
 *   dt phi = dx^2 (D11*phi + D12*psi + phi^3 - kappa*dx^2 phi) + sqrt(2*D_phi) * dx xi_phi
 *   dt psi = dx^2 (D21*phi + D22*psi)                          + sqrt(2*D_psi) * dx xi_psi
 *
 * Schemes:
 *   fv   : Conservative staggered finite-volume discretization (k2_eff = 4/dx^2 sin^2(pi m / N)),
 *          exact discrete face-flux white noise => exact discrete conservation & exact discrete FDT
 *          when D12=D21 and D_phi=D_psi.
 *   spec : Pseudo-spectral discretization (k2_eff = (2 pi m / L)^2), 2/3-rule dealiasing on phi^3,
 *          Fourier-space conserved noise truncated at |m| <= N/3 (independent discretization).
 *
 * Time stepping (stabilized semi-implicit):
 *   cn : Crank-Nicolson on linear operator L_k (with shift S*phi moved into L_k and -S*phi into N(phi)),
 *        Euler-Maruyama on nonlinear term & noise. (Exact linear stationary S(k) for any dt!)
 *   be : Backward-Euler on stabilized linear operator L_k, Euler-Maruyama on nonlinear term & noise.
 *
 * Build: gcc -O3 -Wall -Wextra nrch1d.c -o nrch1d -lm
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---- xoshiro256** RNG ---- */
static uint64_t rng_s[4];

static inline uint64_t rotl(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void rng_seed(uint64_t seed) {
    uint64_t s = seed;
    for (int i = 0; i < 4; i++) rng_s[i] = splitmix64(&s);
}

static inline uint64_t rng_u64(void) {
    const uint64_t result = rotl(rng_s[1] * 5, 7) * 9;
    const uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0];
    rng_s[3] ^= rng_s[1];
    rng_s[1] ^= rng_s[2];
    rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t;
    rng_s[3] = rotl(rng_s[3], 45);
    return result;
}

static inline double rng_uniform(void) {
    return ((rng_u64() >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}

static int rng_has_spare = 0;
static double rng_spare = 0.0;

static inline double rng_normal(void) {
    if (rng_has_spare) {
        rng_has_spare = 0;
        return rng_spare;
    }
    double u, v, s;
    do {
        u = 2.0 * rng_uniform() - 1.0;
        v = 2.0 * rng_uniform() - 1.0;
        s = u * u + v * v;
    } while (s >= 1.0 || s == 0.0);
    double mul = sqrt(-2.0 * log(s) / s);
    rng_spare = v * mul;
    rng_has_spare = 1;
    return u * mul;
}

/* ---- In-place iterative radix-2 complex FFT ---- */
static void fft(double *re, double *im, int n, int inverse) {
    /* Bit-reversal permutation */
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) {
            double tr = re[i]; re[i] = re[j]; re[j] = tr;
            double ti = im[i]; im[i] = im[j]; im[j] = ti;
        }
    }
    double sign = inverse ? 1.0 : -1.0;
    for (int len = 2; len <= n; len <<= 1) {
        double ang = sign * 2.0 * M_PI / len;
        double wlen_r = cos(ang);
        double wlen_i = sin(ang);
        int half = len >> 1;
        for (int i = 0; i < n; i += len) {
            double wr = 1.0, wi = 0.0;
            for (int j = 0; j < half; j++) {
                int idx1 = i + j;
                int idx2 = idx1 + half;
                double ur = re[idx1], ui = im[idx1];
                double vr = re[idx2] * wr - im[idx2] * wi;
                double vi = re[idx2] * wi + im[idx2] * wr;
                re[idx1] = ur + vr; im[idx1] = ui + vi;
                re[idx2] = ur - vr; im[idx2] = ui - vi;
                double nwr = wr * wlen_r - wi * wlen_i;
                wi = wr * wlen_i + wi * wlen_r;
                wr = nwr;
            }
        }
    }
    if (inverse) {
        double inv_n = 1.0 / n;
        for (int i = 0; i < n; i++) {
            re[i] *= inv_n;
            im[i] *= inv_n;
        }
    }
}

typedef struct {
    int N;
    double L, dt, T, sample_dt, burn_in;
    double D11, D12, D21, D22, kappa;
    double D_phi, D_psi;
    double phi_bar, psi_bar;
    double stab_S;
    double smooth_sig; /* Gaussian filter width for droplet counting */
    double min_drop_width; /* min domain width above 0 to count as droplet */
    double amp_thresh; /* hysteresis threshold on smoothed phi */
    double t_confirm; /* dwell time for stop_on_change */
    int scheme; /* 0 = fv, 1 = spec */
    int stepper; /* 0 = cn, 1 = be */
    int ic_type; /* 0=rand, 1=wave, 2=wave_alt, 3=slab */
    int ic_n;
    double ic_amp;
    double ic_phase_shift;
    double ic_noise;
    int dealias;
    int stop_on_change;
    int linear_only;
    int collect_sq;
    int print_hist;
    uint64_t seed;
    const char *ts_file;
    const char *snap_file;
    const char *spac_file;
    const char *load_ic_file;
    double snap_dt;
} Config;

static void default_cfg(Config *c) {
    memset(c, 0, sizeof(*c));
    c->N = 256;
    c->L = 200.0;
    c->dt = 0.05;
    c->T = 10000.0;
    c->sample_dt = 50.0;
    c->burn_in = 0.0;
    c->D11 = -1.0;
    c->D12 = -0.2;
    c->D21 = 0.2;
    c->D22 = 0.1;
    c->kappa = 1.0;
    c->D_phi = 0.0;
    c->D_psi = 0.0;
    c->phi_bar = 0.0;
    c->psi_bar = 0.0;
    c->stab_S = 2.0;
    c->smooth_sig = 1.5;
    c->min_drop_width = 1.0;
    c->amp_thresh = 0.25;
    c->t_confirm = 200.0;
    c->scheme = 0; /* fv */
    c->stepper = 0; /* cn */
    c->ic_type = 1; /* wave */
    c->ic_n = 4;
    c->ic_amp = -1.0; /* auto */
    c->ic_phase_shift = 1.0;
    c->ic_noise = 0.01;
    c->dealias = -1; /* auto: 0 for fv, 1 for spec */
    c->stop_on_change = 0;
    c->linear_only = 0;
    c->collect_sq = 0;
    c->print_hist = 0;
    c->seed = 12345ULL;
    c->ts_file = NULL;
    c->snap_file = NULL;
    c->spac_file = NULL;
    c->load_ic_file = NULL;
    c->snap_dt = 0.0;
}

/* Measure droplets (up-crossings -> down-crossings of hysteresis-smoothed phi)
 * and peak spacings (between periodic droplet centers). */
static int measure_droplets(
    int N, double L, const double *phi_re, const double *phi_im_unused,
    const double *k2_smooth_filt, double *work_re, double *work_im,
    double amp_thresh, double min_width,
    double *centers, int max_centers, double *spacings, int *n_spac_out,
    double *widths_out, double *k_mean_out, double *max_abs_out
) {
    (void)phi_im_unused;
    double dx = L / N;
    memcpy(work_re, phi_re, N * sizeof(double));
    memset(work_im, 0, N * sizeof(double));
    fft(work_re, work_im, N, 0);

    double power_sum = 0.0, k_power_sum = 0.0;
    for (int m = 0; m < N; m++) {
        int ms = (m <= N/2) ? m : m - N;
        double kabs = fabs(2.0 * M_PI * ms / L);
        double p = work_re[m]*work_re[m] + work_im[m]*work_im[m];
        if (m != 0) {
            power_sum += p;
            k_power_sum += kabs * p;
        }
        work_re[m] *= k2_smooth_filt[m];
        work_im[m] *= k2_smooth_filt[m];
    }
    *k_mean_out = (power_sum > 0) ? (k_power_sum / power_sum) : 0.0;
    fft(work_re, work_im, N, 1); /* work_re is smoothed phi */

    double mx = 0.0;
    for (int i = 0; i < N; i++) {
        double a = fabs(work_re[i]);
        if (a > mx) mx = a;
    }
    *max_abs_out = mx;

    /* Find connected positive excursions that exceed +amp_thresh (Schmitt-trigger on periodic ring) */
    int start_idx = -1;
    for (int i = 0; i < N; i++) {
        if (work_re[i] < -amp_thresh) { start_idx = i; break; }
    }
    if (start_idx < 0) {
        *n_spac_out = 0;
        return 0;
    }

    int n_drops = 0;
    int in_pos = 0;
    double mass_pos = 0.0;
    double weighted_x = 0.0;
    double peak_val = -1e30;
    int start_pos = 0;
    double w_sum = 0.0;

    /* Scan using hysteresis: enter positive state when phi > +amp_thresh, exit when phi < -amp_thresh.
     * Track center-of-mass of (phi > 0) within each positive domain. */
    for (int step = 0; step < N; step++) {
        int i = (start_idx + step) % N;
        double val = work_re[i];
        if (!in_pos) {
            if (val > amp_thresh) {
                in_pos = 1;
                start_pos = step;
                mass_pos = val;
                weighted_x = step * val;
                peak_val = val;
                /* Expand backward to zero crossing */
                int b = step - 1;
                while (b >= 0) {
                    int bi = (start_idx + b) % N;
                    if (work_re[bi] > 0.0) {
                        mass_pos += work_re[bi];
                        weighted_x += b * work_re[bi];
                        b--;
                    } else break;
                }
                start_pos = b + 1;
            }
        } else {
            if (val > 0.0) {
                mass_pos += val;
                weighted_x += step * val;
                if (val > peak_val) peak_val = val;
            }
            if (val < -amp_thresh) {
                int end_pos = step - 1;
                while (end_pos > start_pos) {
                    int ei = (start_idx + end_pos) % N;
                    if (work_re[ei] > 0.0) break;
                    end_pos--;
                }
                double width = (end_pos - start_pos + 1) * dx;
                if (width >= min_width && n_drops < max_centers) {
                    double xc = (mass_pos > 0) ? (weighted_x / mass_pos) : 0.5 * (start_pos + end_pos);
                    double x_phys = fmod((start_idx + xc) * dx, L);
                    if (x_phys < 0) x_phys += L;
                    centers[n_drops] = x_phys;
                    widths_out[n_drops] = width;
                    w_sum += width;
                    n_drops++;
                }
                in_pos = 0;
            }
        }
    }
    if (in_pos && n_drops < max_centers) {
        double width = (N - start_pos) * dx;
        if (width >= min_width) {
            double xc = (mass_pos > 0) ? (weighted_x / mass_pos) : 0.5 * (start_pos + N);
            double x_phys = fmod((start_idx + xc) * dx, L);
            if (x_phys < 0) x_phys += L;
            centers[n_drops] = x_phys;
            widths_out[n_drops] = width;
            n_drops++;
        }
    }

    /* Sort centers modulo L (already nearly sorted) */
    for (int i = 1; i < n_drops; i++) {
        double key = centers[i], wk = widths_out[i];
        int j = i - 1;
        while (j >= 0 && centers[j] > key) {
            centers[j+1] = centers[j];
            widths_out[j+1] = widths_out[j];
            j--;
        }
        centers[j+1] = key;
        widths_out[j+1] = wk;
    }

    if (n_drops == 1) {
        spacings[0] = L;
        *n_spac_out = 1;
    } else if (n_drops > 1) {
        for (int i = 0; i < n_drops; i++) {
            double d = centers[(i+1) % n_drops] - centers[i];
            if (i == n_drops - 1) d += L;
            spacings[i] = d;
        }
        *n_spac_out = n_drops;
    } else {
        *n_spac_out = 0;
    }
    (void)w_sum;
    return n_drops;
}

static void parse_args(int argc, char **argv, Config *c) {
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--N") && i+1 < argc) c->N = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--L") && i+1 < argc) c->L = atof(argv[++i]);
        else if (!strcmp(argv[i], "--dt") && i+1 < argc) c->dt = atof(argv[++i]);
        else if (!strcmp(argv[i], "--T") && i+1 < argc) c->T = atof(argv[++i]);
        else if (!strcmp(argv[i], "--sample-dt") && i+1 < argc) c->sample_dt = atof(argv[++i]);
        else if (!strcmp(argv[i], "--burn-in") && i+1 < argc) c->burn_in = atof(argv[++i]);
        else if (!strcmp(argv[i], "--D11") && i+1 < argc) c->D11 = atof(argv[++i]);
        else if (!strcmp(argv[i], "--D12") && i+1 < argc) c->D12 = atof(argv[++i]);
        else if (!strcmp(argv[i], "--D21") && i+1 < argc) c->D21 = atof(argv[++i]);
        else if (!strcmp(argv[i], "--D22") && i+1 < argc) c->D22 = atof(argv[++i]);
        else if (!strcmp(argv[i], "--kappa") && i+1 < argc) c->kappa = atof(argv[++i]);
        else if (!strcmp(argv[i], "--D") && i+1 < argc) { double d = atof(argv[++i]); c->D_phi = d; c->D_psi = d; }
        else if (!strcmp(argv[i], "--D-phi") && i+1 < argc) c->D_phi = atof(argv[++i]);
        else if (!strcmp(argv[i], "--D-psi") && i+1 < argc) c->D_psi = atof(argv[++i]);
        else if (!strcmp(argv[i], "--phi-bar") && i+1 < argc) c->phi_bar = atof(argv[++i]);
        else if (!strcmp(argv[i], "--psi-bar") && i+1 < argc) c->psi_bar = atof(argv[++i]);
        else if (!strcmp(argv[i], "--stab-S") && i+1 < argc) c->stab_S = atof(argv[++i]);
        else if (!strcmp(argv[i], "--smooth-sig") && i+1 < argc) c->smooth_sig = atof(argv[++i]);
        else if (!strcmp(argv[i], "--min-width") && i+1 < argc) c->min_drop_width = atof(argv[++i]);
        else if (!strcmp(argv[i], "--amp-thresh") && i+1 < argc) c->amp_thresh = atof(argv[++i]);
        else if (!strcmp(argv[i], "--t-confirm") && i+1 < argc) c->t_confirm = atof(argv[++i]);
        else if (!strcmp(argv[i], "--scheme") && i+1 < argc) {
            i++;
            if (!strcmp(argv[i], "fv")) c->scheme = 0;
            else if (!strcmp(argv[i], "spec")) c->scheme = 1;
            else { fprintf(stderr, "Unknown scheme: %s\n", argv[i]); exit(1); }
        }
        else if (!strcmp(argv[i], "--stepper") && i+1 < argc) {
            i++;
            if (!strcmp(argv[i], "cn")) c->stepper = 0;
            else if (!strcmp(argv[i], "be")) c->stepper = 1;
            else { fprintf(stderr, "Unknown stepper: %s\n", argv[i]); exit(1); }
        }
        else if (!strcmp(argv[i], "--ic") && i+1 < argc) {
            i++;
            if (!strcmp(argv[i], "rand")) c->ic_type = 0;
            else if (!strcmp(argv[i], "wave")) c->ic_type = 1;
            else if (!strcmp(argv[i], "wave_alt")) c->ic_type = 2;
            else if (!strcmp(argv[i], "slab")) c->ic_type = 3;
            else { fprintf(stderr, "Unknown ic: %s\n", argv[i]); exit(1); }
        }
        else if (!strcmp(argv[i], "--ic-n") && i+1 < argc) c->ic_n = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--ic-amp") && i+1 < argc) c->ic_amp = atof(argv[++i]);
        else if (!strcmp(argv[i], "--ic-shift") && i+1 < argc) c->ic_phase_shift = atof(argv[++i]);
        else if (!strcmp(argv[i], "--ic-noise") && i+1 < argc) c->ic_noise = atof(argv[++i]);
        else if (!strcmp(argv[i], "--dealias") && i+1 < argc) c->dealias = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--seed") && i+1 < argc) c->seed = strtoull(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "--stop-on-change")) c->stop_on_change = 1;
        else if (!strcmp(argv[i], "--linear-only")) c->linear_only = 1;
        else if (!strcmp(argv[i], "--collect-sq")) c->collect_sq = 1;
        else if (!strcmp(argv[i], "--print-hist")) c->print_hist = 1;
        else if (!strcmp(argv[i], "--ts-file") && i+1 < argc) c->ts_file = argv[++i];
        else if (!strcmp(argv[i], "--snap-file") && i+1 < argc) c->snap_file = argv[++i];
        else if (!strcmp(argv[i], "--spac-file") && i+1 < argc) c->spac_file = argv[++i];
        else if (!strcmp(argv[i], "--load-ic") && i+1 < argc) c->load_ic_file = argv[++i];
        else if (!strcmp(argv[i], "--snap-dt") && i+1 < argc) c->snap_dt = atof(argv[++i]);
        else { fprintf(stderr, "Unknown arg: %s\n", argv[i]); exit(1); }
    }
    if (c->dealias < 0) c->dealias = (c->scheme == 1) ? 1 : 0;
}

int main(int argc, char **argv) {
    Config c;
    default_cfg(&c);
    parse_args(argc, argv, &c);

    int N = c.N;
    if (N < 8 || (N & (N - 1)) != 0) {
        fprintf(stderr, "N must be a power of 2 >= 8\n");
        return 1;
    }
    double L = c.L, dx = L / N, dt = c.dt;
    double S = c.linear_only ? 0.0 : c.stab_S;
    int dealias = c.dealias;
    int kcut = N / 3; /* 2/3 rule cutoff */

    rng_seed(c.seed);

    double *phi_re = calloc(N, sizeof(double));
    double *phi_im = calloc(N, sizeof(double));
    double *psi_re = calloc(N, sizeof(double));
    double *psi_im = calloc(N, sizeof(double));
    double *nlin_re = calloc(N, sizeof(double));
    double *nlin_im = calloc(N, sizeof(double));
    double *tmp_re = calloc(N, sizeof(double));
    double *tmp_im = calloc(N, sizeof(double));
    double *face_phi = calloc(N, sizeof(double));
    double *face_psi = calloc(N, sizeof(double));
    double *work_re = calloc(N, sizeof(double));
    double *work_im = calloc(N, sizeof(double));
    double *sq_phi = calloc(N, sizeof(double));
    double *sq_psi = calloc(N, sizeof(double));

    double *k_lin = calloc(N, sizeof(double));
    double *k2_eff = calloc(N, sizeof(double));
    double *k_smooth = calloc(N, sizeof(double));

    /* Precompute 2x2 implicit matrix inverse (M_inv = (I - theta*dt*A_k)^-1)
     * and RHS matrix (R_mat = I + (1-theta)*dt*A_k).
     * theta = 0.5 (cn), theta = 1.0 (be). */
    double theta = (c.stepper == 0) ? 0.5 : 1.0;
    double *inv00 = calloc(N, sizeof(double));
    double *inv01 = calloc(N, sizeof(double));
    double *inv10 = calloc(N, sizeof(double));
    double *inv11 = calloc(N, sizeof(double));
    double *rhs00 = calloc(N, sizeof(double));
    double *rhs01 = calloc(N, sizeof(double));
    double *rhs10 = calloc(N, sizeof(double));
    double *rhs11 = calloc(N, sizeof(double));

    for (int m = 0; m < N; m++) {
        int ms = (m <= N/2) ? m : m - N;
        double km = 2.0 * M_PI * ms / L;
        k_lin[m] = km;
        double k2;
        if (c.scheme == 0) {
            double s = sin(M_PI * ms / N);
            k2 = (4.0 / (dx * dx)) * s * s;
        } else {
            k2 = km * km;
        }
        k2_eff[m] = k2;
        k_smooth[m] = exp(-0.5 * c.smooth_sig * c.smooth_sig * km * km);

        double a00 = -k2 * (c.D11 + S + c.kappa * k2);
        double a01 = -k2 * c.D12;
        double a10 = -k2 * c.D21;
        double a11 = -k2 * c.D22;

        double m00 = 1.0 - theta * dt * a00;
        double m01 = -theta * dt * a01;
        double m10 = -theta * dt * a10;
        double m11 = 1.0 - theta * dt * a11;
        double det = m00 * m11 - m01 * m10;
        inv00[m] = m11 / det;
        inv01[m] = -m01 / det;
        inv10[m] = -m10 / det;
        inv11[m] = m00 / det;

        rhs00[m] = 1.0 + (1.0 - theta) * dt * a00;
        rhs01[m] = (1.0 - theta) * dt * a01;
        rhs10[m] = (1.0 - theta) * dt * a10;
        rhs11[m] = 1.0 + (1.0 - theta) * dt * a11;
    }

    /* Initial condition */
    double amp_auto = 1.0;
    if (c.D11 < 0.0) {
        double reff = c.D11 + (c.D12 * c.D21 < 0 ? (-c.D12 * c.D21 / c.D22) : (c.D12 * c.D21 / c.D22));
        /* Actually bulk value for anti-reciprocal: D12*psi + D11*phi + phi^3 = 0, D21*phi + D22*psi = 0 => reff = D11 - D12*D21/D22 */
        reff = c.D11 - (c.D12 * c.D21) / c.D22;
        amp_auto = (reff < 0.0) ? sqrt(-reff) : 0.3;
    }
    double amp = (c.ic_amp > 0.0) ? c.ic_amp : amp_auto;
    double psi_ratio = (c.D22 > 0.0) ? (-c.D21 / c.D22) : 0.0;

    if (c.load_ic_file) {
        FILE *fl = fopen(c.load_ic_file, "r");
        if (!fl) { fprintf(stderr, "Cannot open load-ic: %s\n", c.load_ic_file); return 1; }
        int cnt = 0;
        double xv, pv, qv;
        char line[256];
        while (fgets(line, sizeof(line), fl) && cnt < N) {
            if (line[0] == '#' || line[0] == '\n') continue;
            if (sscanf(line, "%lf %lf %lf", &xv, &pv, &qv) == 3) {
                phi_re[cnt] = pv + c.ic_noise * rng_normal();
                psi_re[cnt] = qv + c.ic_noise * rng_normal();
                cnt++;
            }
        }
        fclose(fl);
        if (cnt != N) { fprintf(stderr, "load-ic expected %d lines, got %d\n", N, cnt); return 1; }
    } else if (c.ic_type == 0) {
        for (int i = 0; i < N; i++) {
            phi_re[i] = c.phi_bar + c.ic_noise * rng_normal();
            psi_re[i] = c.psi_bar + c.ic_noise * rng_normal();
        }
    } else if (c.ic_type == 1) {
        int n = c.ic_n;
        double lam = L / n;
        double ell = sqrt(c.kappa / (fabs(c.D11) > 1e-6 ? fabs(c.D11) : 1.0));
        double w_half = 0.25 * lam * (1.0 + c.phi_bar / (amp > 1e-6 ? amp : 1.0));
        for (int i = 0; i < N; i++) {
            double x = (i + 0.5) * dx;
            double xr = fmod(x, lam) - 0.5 * lam;
            double base = (lam > 6.0 * ell)
                ? amp * tanh((w_half - fabs(xr)) / ell)
                : amp * cos(2.0 * M_PI * n * x / L);
            double base_s = (lam > 6.0 * ell)
                ? amp * tanh((w_half - fabs(fmod(x + c.ic_phase_shift + lam, lam) - 0.5 * lam)) / ell)
                : amp * cos(2.0 * M_PI * n * (x + c.ic_phase_shift) / L);
            phi_re[i] = base + c.ic_noise * rng_normal();
            psi_re[i] = psi_ratio * base_s + c.ic_noise * rng_normal();
        }
    } else if (c.ic_type == 2) {
        int n = c.ic_n;
        double lam = L / n;
        double ell = sqrt(c.kappa / (fabs(c.D11) > 1e-6 ? fabs(c.D11) : 1.0));
        double w_half = 0.25 * lam;
        for (int i = 0; i < N; i++) {
            double x = (i + 0.5) * dx;
            int id = (int)floor(x / lam);
            double sgn = (id % 2 == 0) ? 1.0 : -1.0;
            double xr = fmod(x, lam) - 0.5 * lam;
            double base = amp * tanh((w_half - fabs(xr)) / ell);
            double base_s = amp * tanh((w_half - fabs(fmod(x + sgn * c.ic_phase_shift + lam, lam) - 0.5 * lam)) / ell);
            phi_re[i] = base + c.ic_noise * rng_normal();
            psi_re[i] = psi_ratio * base_s + c.ic_noise * rng_normal();
        }
    } else if (c.ic_type == 3) {
        double ell = sqrt(c.kappa / (fabs(c.D11) > 1e-6 ? fabs(c.D11) : 1.0));
        double w_half = 0.25 * L * (1.0 + c.phi_bar / (amp > 1e-6 ? amp : 1.0));
        for (int i = 0; i < N; i++) {
            double x = (i + 0.5) * dx;
            double base = amp * tanh((w_half - fabs(x - 0.5 * L)) / ell);
            double base_s = amp * tanh((w_half - fabs(fmod(x + c.ic_phase_shift, L) - 0.5 * L)) / ell);
            phi_re[i] = base + c.ic_noise * rng_normal();
            psi_re[i] = psi_ratio * base_s + c.ic_noise * rng_normal();
        }
    }

    /* Enforce exact initial means phi_bar, psi_bar */
    double mp0 = 0.0, ms0 = 0.0;
    for (int i = 0; i < N; i++) { mp0 += phi_re[i]; ms0 += psi_re[i]; }
    mp0 /= N; ms0 /= N;
    for (int i = 0; i < N; i++) { phi_re[i] += c.phi_bar - mp0; psi_re[i] += c.psi_bar - ms0; }

    /* Transform to Fourier space for time-stepping state */
    double *phi_h_re = calloc(N, sizeof(double));
    double *phi_h_im = calloc(N, sizeof(double));
    double *psi_h_re = calloc(N, sizeof(double));
    double *psi_h_im = calloc(N, sizeof(double));
    memcpy(phi_h_re, phi_re, N * sizeof(double));
    memcpy(psi_h_re, psi_re, N * sizeof(double));
    fft(phi_h_re, phi_h_im, N, 0);
    fft(psi_h_re, psi_h_im, N, 0);

    FILE *f_ts = c.ts_file ? fopen(c.ts_file, "w") : NULL;
    if (f_ts) fprintf(f_ts, "t,n_drops,v_tw,polar,k_mean,max_abs,mean_phi,mean_psi,energy_phi\n");
    FILE *f_snap = c.snap_file ? fopen(c.snap_file, "w") : NULL;
    FILE *f_spac = c.spac_file ? fopen(c.spac_file, "w") : NULL;

    int max_centers = N;
    double *centers = calloc(max_centers, sizeof(double));
    double *spacings = calloc(max_centers, sizeof(double));
    double *widths = calloc(max_centers, sizeof(double));

    long long total_steps = llround(c.T / dt);
    long long sample_every = llround(c.sample_dt / dt);
    if (sample_every < 1) sample_every = 1;
    long long snap_every = (c.snap_dt > 0) ? llround(c.snap_dt / dt) : 0;

    /* Noise prefactors */
    double noise_fv_phi = sqrt(2.0 * c.D_phi * dt / dx) / dx;
    double noise_fv_psi = sqrt(2.0 * c.D_psi * dt / dx) / dx;
    /* For spectral Fourier modes (unnormalized DFT: sum_i f_i e^{-ikx_i}):
     * Cov(f_hat_m) = N^2 / L * (2 D dt k_m^2) for 0 < m < N/2 (split half-half in Re/Im),
     * Wait: check! In DFT, f_hat_m = sum_j f_j e^{-i 2pi m j / N}.
     * Physical continuum: f_c(k_m) = dx * f_hat_m = (L/N) f_hat_m.
     * In continuum, d f_c(k) = ... + sqrt(2 D dt L) * (i k) * Z_k where E|Z_k|^2 = 1
     * (so E|f_c(k)|^2 / L = D / (r + kappa k^2)).
     * Thus E|f_hat_m|^2 = (N/L)^2 * 2 D dt L * k_m^2 = (N^2 / L) * 2 D dt k_m^2.
     * For real/imag components of mode m (0 < m < N/2), each gets variance half => std = N * sqrt(D * dt / L) * |k_m|.
     * For Nyquist m = N/2 (pure real), std = N * sqrt(2 D dt / L) * |k_{N/2}| (zeroed if dealiased). */
    double noise_sp_phi = N * sqrt(c.D_phi * dt / L);
    double noise_sp_psi = N * sqrt(c.D_psi * dt / L);

    /* Stats */
    int n_hist_max = 128;
    long long *n_hist = calloc(n_hist_max, sizeof(long long));
    long long n_samples_stat = 0, n_sq_samples = 0;
    double sum_n = 0.0, sum_n2 = 0.0, sum_polar = 0.0, sum_abspolar = 0.0, sum_vtw = 0.0, sum_absvtw = 0.0;
    double sum_spac = 0.0, sum_spac2 = 0.0;
    long long n_spac_tot = 0;
    int max_n_seen = 0, min_n_seen = 1000000;
    int n_last = -1, n_init_meas = -1;
    int n_transitions = 0;
    double t_candidate = -1.0;
    int n_candidate = -1;
    int stopped_early = 0;
    double t_event = -1.0;
    int n_after_event = -1;

    /* For computing deterministic v_TW = -<d_x phi * d_t phi> / <(d_x phi)^2> at sample times */
    double max_mean_drift_phi = 0.0, max_mean_drift_psi = 0.0;

    for (long long step = 0; step <= total_steps; step++) {
        double t = step * dt;

        /* Sample / diagnostics */
        if (step % sample_every == 0) {
            memcpy(phi_re, phi_h_re, N * sizeof(double));
            memcpy(phi_im, phi_h_im, N * sizeof(double));
            memcpy(psi_re, psi_h_re, N * sizeof(double));
            memcpy(psi_im, psi_h_im, N * sizeof(double));
            fft(phi_re, phi_im, N, 1);
            fft(psi_re, psi_im, N, 1);

            double mp = 0.0, ms = 0.0, e_phi = 0.0;
            for (int i = 0; i < N; i++) {
                mp += phi_re[i];
                ms += psi_re[i];
                double dphi = (phi_re[(i+1)%N] - phi_re[i]) / dx;
                e_phi += dx * (0.5 * c.D11 * phi_re[i]*phi_re[i] + 0.25 * phi_re[i]*phi_re[i]*phi_re[i]*phi_re[i]
                             + 0.5 * c.kappa * dphi * dphi);
            }
            mp /= N; ms /= N;
            if (!isfinite(mp) || !isfinite(ms) || !isfinite(e_phi) || e_phi > 1e8) {
                fprintf(stderr, "NUMERICAL_BLOWUP at t=%.4f\n", t);
                return 2;
            }
            if (fabs(mp - c.phi_bar) > max_mean_drift_phi) max_mean_drift_phi = fabs(mp - c.phi_bar);
            if (fabs(ms - c.psi_bar) > max_mean_drift_psi) max_mean_drift_psi = fabs(ms - c.psi_bar);

            /* Compute polar order = (1/L) int psi * d_x phi dx, and deterministic v_TW */
            double polar = 0.0, dphi2 = 0.0, dphi_dt = 0.0;
            if (!c.linear_only) {
                for (int i = 0; i < N; i++) {
                    double p = phi_re[i];
                    nlin_re[i] = p * p * p;
                    nlin_im[i] = 0.0;
                }
                fft(nlin_re, nlin_im, N, 0);
                /* Build deterministic dt_phi_hat, dx_phi_hat */
                for (int m = 0; m < N; m++) {
                    double km = k_lin[m];
                    double k2 = k2_eff[m];
                    double mu_r = (c.D11 + c.kappa * k2) * phi_h_re[m] + c.D12 * psi_h_re[m] + nlin_re[m];
                    double mu_i = (c.D11 + c.kappa * k2) * phi_h_im[m] + c.D12 * psi_h_im[m] + nlin_im[m];
                    double dtp_r = -k2 * mu_r;
                    double dtp_i = -k2 * mu_i;
                    double dxp_r = -km * phi_h_im[m];
                    double dxp_i =  km * phi_h_re[m];
                    double wt = (m == 0) ? 1.0 : 1.0;
                    /* Parseval: sum_j a_j b_j = (1/N) sum_m (a_hat_m conj(b_hat_m)) */
                    dphi2 += wt * (dxp_r * dxp_r + dxp_i * dxp_i);
                    dphi_dt += wt * (dxp_r * dtp_r + dxp_i * dtp_i);
                    polar += wt * (psi_h_re[m] * dxp_r + psi_h_im[m] * dxp_i);
                }
                polar /= (double)N * (double)N;
            }
            double v_tw = (dphi2 > 1e-12) ? (-dphi_dt / dphi2) : 0.0;

            double k_mean = 0.0, max_abs = 0.0;
            int n_spac = 0;
            int n_drops = measure_droplets(N, L, phi_re, NULL, k_smooth, work_re, work_im,
                                           c.amp_thresh, c.min_drop_width,
                                           centers, max_centers, spacings, &n_spac,
                                           widths, &k_mean, &max_abs);
            if (n_init_meas < 0) {
                n_init_meas = n_drops;
                n_last = n_drops;
            } else if (n_drops != n_last) {
                if (!c.stop_on_change) {
                    if (t >= c.burn_in) n_transitions++;
                    n_last = n_drops;
                }
            }

            if (c.stop_on_change && step > 0) {
                if (n_drops != n_init_meas) {
                    if (n_candidate < 0) {
                        n_candidate = n_drops;
                        t_candidate = t;
                    } else if (t - t_candidate >= c.t_confirm) {
                        stopped_early = 1;
                        t_event = t_candidate;
                        n_after_event = n_drops;
                    }
                } else {
                    n_candidate = -1;
                    t_candidate = -1.0;
                }
            }

            if (f_ts) {
                fprintf(f_ts, "%.4f,%d,%.8g,%.8g,%.8g,%.8g,%.12g,%.12g,%.8g\n",
                        t, n_drops, v_tw, polar, k_mean, max_abs, mp, ms, e_phi);
            }
            if (t >= c.burn_in) {
                n_samples_stat++;
                sum_n += n_drops;
                sum_n2 += (double)n_drops * n_drops;
                sum_polar += polar;
                sum_abspolar += fabs(polar);
                sum_vtw += v_tw;
                sum_absvtw += fabs(v_tw);
                if (n_drops >= 0 && n_drops < n_hist_max) n_hist[n_drops]++;
                if (n_drops > max_n_seen) max_n_seen = n_drops;
                if (n_drops < min_n_seen) min_n_seen = n_drops;
                for (int j = 0; j < n_spac; j++) {
                    sum_spac += spacings[j];
                    sum_spac2 += spacings[j] * spacings[j];
                    n_spac_tot++;
                    if (f_spac) fprintf(f_spac, "%.4f,%d,%.6f,%.6f\n", t, n_drops, spacings[j], widths[j]);
                }
                if (c.collect_sq) {
                    double norm = (dx * dx) / L; /* L^-1 |dx * phi_hat|^2 = (L / N^2) |phi_hat|^2 */
                    for (int m = 0; m < N; m++) {
                        sq_phi[m] += norm * (phi_h_re[m]*phi_h_re[m] + phi_h_im[m]*phi_h_im[m]);
                        sq_psi[m] += norm * (psi_h_re[m]*psi_h_re[m] + psi_h_im[m]*psi_h_im[m]);
                    }
                    n_sq_samples++;
                }
            }
            if (stopped_early) break;
        }

        if (f_snap && snap_every > 0 && step % snap_every == 0) {
            memcpy(phi_re, phi_h_re, N * sizeof(double));
            memcpy(phi_im, phi_h_im, N * sizeof(double));
            memcpy(psi_re, psi_h_re, N * sizeof(double));
            memcpy(psi_im, psi_h_im, N * sizeof(double));
            fft(phi_re, phi_im, N, 1);
            fft(psi_re, psi_im, N, 1);
            fprintf(f_snap, "# t=%.4f\n", t);
            for (int i = 0; i < N; i++) {
                fprintf(f_snap, "%.6f %.8g %.8g\n", (i+0.5)*dx, phi_re[i], psi_re[i]);
            }
        }

        if (step == total_steps) break;

        /* ---- Time step ---- */
        if (!c.linear_only) {
            /* Real-space phi */
            memcpy(phi_re, phi_h_re, N * sizeof(double));
            memcpy(phi_im, phi_h_im, N * sizeof(double));
            fft(phi_re, phi_im, N, 1);
            for (int i = 0; i < N; i++) {
                double p = phi_re[i];
                nlin_re[i] = p * p * p - S * p;
                nlin_im[i] = 0.0;
            }
            fft(nlin_re, nlin_im, N, 0);
            if (dealias) {
                for (int m = 0; m < N; m++) {
                    int ms = (m <= N/2) ? m : m - N;
                    if (abs(ms) > kcut) { nlin_re[m] = 0.0; nlin_im[m] = 0.0; }
                }
            }
        }

        /* Conserved noise in Fourier space */
        if (c.scheme == 0 && (c.D_phi > 0.0 || c.D_psi > 0.0)) {
            if (c.D_phi > 0.0) {
                for (int i = 0; i < N; i++) face_phi[i] = noise_fv_phi * rng_normal();
                for (int i = 0; i < N; i++) {
                    int im1 = (i == 0) ? N - 1 : i - 1;
                    tmp_re[i] = face_phi[i] - face_phi[im1];
                    tmp_im[i] = 0.0;
                }
                fft(tmp_re, tmp_im, N, 0);
            } else {
                memset(tmp_re, 0, N * sizeof(double));
                memset(tmp_im, 0, N * sizeof(double));
            }
            if (c.D_psi > 0.0) {
                for (int i = 0; i < N; i++) face_psi[i] = noise_fv_psi * rng_normal();
                for (int i = 0; i < N; i++) {
                    int im1 = (i == 0) ? N - 1 : i - 1;
                    work_re[i] = face_psi[i] - face_psi[im1];
                    work_im[i] = 0.0;
                }
                fft(work_re, work_im, N, 0);
            } else {
                memset(work_re, 0, N * sizeof(double));
                memset(work_im, 0, N * sizeof(double));
            }
        } else if (c.scheme == 1 && (c.D_phi > 0.0 || c.D_psi > 0.0)) {
            memset(tmp_re, 0, N * sizeof(double));
            memset(tmp_im, 0, N * sizeof(double));
            memset(work_re, 0, N * sizeof(double));
            memset(work_im, 0, N * sizeof(double));
            int mmax = dealias ? kcut : (N/2 - 1);
            for (int m = 1; m <= mmax; m++) {
                double ka = fabs(k_lin[m]);
                int mc = N - m;
                if (c.D_phi > 0.0) {
                    double sig = noise_sp_phi * ka;
                    double nr = sig * rng_normal();
                    double ni = sig * rng_normal();
                    tmp_re[m] = nr; tmp_im[m] = ni;
                    tmp_re[mc] = nr; tmp_im[mc] = -ni;
                }
                if (c.D_psi > 0.0) {
                    double sig = noise_sp_psi * ka;
                    double nr = sig * rng_normal();
                    double ni = sig * rng_normal();
                    work_re[m] = nr; work_im[m] = ni;
                    work_re[mc] = nr; work_im[mc] = -ni;
                }
            }
            if (!dealias) {
                int m = N / 2;
                double ka = fabs(k_lin[m]);
                if (c.D_phi > 0.0) tmp_re[m] = sqrt(2.0) * noise_sp_phi * ka * rng_normal();
                if (c.D_psi > 0.0) work_re[m] = sqrt(2.0) * noise_sp_psi * ka * rng_normal();
            }
        }

        /* Linear implicit solve mode by mode */
        int has_noise = (c.D_phi > 0.0 || c.D_psi > 0.0);
        for (int m = 0; m < N; m++) {
            double pr = phi_h_re[m], pi = phi_h_im[m];
            double qr = psi_h_re[m], qi = psi_h_im[m];
            double k2 = k2_eff[m];
            double r0r = rhs00[m]*pr + rhs01[m]*qr;
            double r0i = rhs00[m]*pi + rhs01[m]*qi;
            double r1r = rhs10[m]*pr + rhs11[m]*qr;
            double r1i = rhs10[m]*pi + rhs11[m]*qi;
            if (!c.linear_only) {
                r0r -= dt * k2 * nlin_re[m];
                r0i -= dt * k2 * nlin_im[m];
            }
            if (has_noise) {
                r0r += tmp_re[m]; r0i += tmp_im[m];
                r1r += work_re[m]; r1i += work_im[m];
            }
            phi_h_re[m] = inv00[m]*r0r + inv01[m]*r1r;
            phi_h_im[m] = inv00[m]*r0i + inv01[m]*r1i;
            psi_h_re[m] = inv10[m]*r0r + inv11[m]*r1r;
            psi_h_im[m] = inv10[m]*r0i + inv11[m]*r1i;
        }
        /* Zero imaginary part of m=0 and m=N/2 for roundoff hygiene; keep exact mean */
        phi_h_im[0] = 0.0; psi_h_im[0] = 0.0;
        phi_h_im[N/2] = 0.0; psi_h_im[N/2] = 0.0;
        if (c.scheme == 1 && dealias) {
            for (int m = 0; m < N; m++) {
                int ms = (m <= N/2) ? m : m - N;
                if (abs(ms) > kcut) {
                    phi_h_re[m] = 0.0; phi_h_im[m] = 0.0;
                    psi_h_re[m] = 0.0; psi_h_im[m] = 0.0;
                }
            }
        }
    }

    if (f_ts) fclose(f_ts);
    if (f_snap) fclose(f_snap);
    if (f_spac) fclose(f_spac);

    /* Final snapshot if no snap_dt and snap_file specified */
    if (c.snap_file && snap_every == 0) {
        FILE *fs = fopen(c.snap_file, "w");
        if (fs) {
            memcpy(phi_re, phi_h_re, N * sizeof(double));
            memcpy(phi_im, phi_h_im, N * sizeof(double));
            memcpy(psi_re, psi_h_re, N * sizeof(double));
            memcpy(psi_im, psi_h_im, N * sizeof(double));
            fft(phi_re, phi_im, N, 1);
            fft(psi_re, psi_im, N, 1);
            for (int i = 0; i < N; i++) {
                fprintf(fs, "%.6f %.8g %.8g\n", (i+0.5)*dx, phi_re[i], psi_re[i]);
            }
            fclose(fs);
        }
    }

    double mean_n = (n_samples_stat > 0) ? sum_n / n_samples_stat : 0.0;
    double var_n = (n_samples_stat > 0) ? (sum_n2 / n_samples_stat - mean_n * mean_n) : 0.0;
    double mean_lam = (n_spac_tot > 0) ? sum_spac / n_spac_tot : 0.0;
    double var_lam = (n_spac_tot > 0) ? (sum_spac2 / n_spac_tot - mean_lam * mean_lam) : 0.0;
    double mean_pol = (n_samples_stat > 0) ? sum_polar / n_samples_stat : 0.0;
    double mean_abspol = (n_samples_stat > 0) ? sum_abspolar / n_samples_stat : 0.0;
    double mean_vtw = (n_samples_stat > 0) ? sum_vtw / n_samples_stat : 0.0;
    double mean_absvtw = (n_samples_stat > 0) ? sum_absvtw / n_samples_stat : 0.0;

    printf("SUMMARY L=%.1f N=%d dx=%.4f dt=%.4f T=%.1f scheme=%s stepper=%s D_phi=%.4g D_psi=%.4g D22=%.4g D12=%.4g D21=%.4g ic=%d n0=%d seed=%llu "
           "n_samples=%lld n_init=%d mean_n=%.5f std_n=%.5f min_n=%d max_n=%d mean_lam=%.5f std_lam=%.5f "
           "mean_vtw=%.6g mean_absvtw=%.6g mean_pol=%.6g mean_abspol=%.6g n_trans=%d "
           "stopped=%d t_event=%.4f n_after=%d max_drift_phi=%.3e max_drift_psi=%.3e\n",
           L, N, dx, dt, c.T, c.scheme == 0 ? "fv" : "spec", c.stepper == 0 ? "cn" : "be",
           c.D_phi, c.D_psi, c.D22, c.D12, c.D21, c.ic_type, c.ic_n, (unsigned long long)c.seed,
           n_samples_stat, n_init_meas, mean_n, sqrt(var_n > 0 ? var_n : 0),
           min_n_seen, max_n_seen, mean_lam, sqrt(var_lam > 0 ? var_lam : 0),
           mean_vtw, mean_absvtw, mean_pol, mean_abspol, n_transitions,
           stopped_early, t_event, n_after_event, max_mean_drift_phi, max_mean_drift_psi);

    if (c.print_hist) {
        printf("HIST");
        for (int k = 0; k < n_hist_max; k++) {
            if (n_hist[k] > 0) printf(" %d:%lld", k, n_hist[k]);
        }
        printf("\n");
    }
    if (c.collect_sq && n_sq_samples > 0) {
        printf("SQ_HEADER m k_lin k2_eff S_phi S_psi\n");
        for (int m = 1; m <= N/2; m++) {
            printf("SQ %d %.8g %.8g %.8g %.8g\n", m, k_lin[m], k2_eff[m],
                   sq_phi[m] / n_sq_samples, sq_psi[m] / n_sq_samples);
        }
    }

    free(phi_re); free(phi_im); free(psi_re); free(psi_im);
    free(nlin_re); free(nlin_im); free(tmp_re); free(tmp_im);
    free(face_phi); free(face_psi); free(work_re); free(work_im);
    free(sq_phi); free(sq_psi); free(k_lin); free(k2_eff); free(k_smooth);
    free(inv00); free(inv01); free(inv10); free(inv11);
    free(rhs00); free(rhs01); free(rhs10); free(rhs11);
    free(phi_h_re); free(phi_h_im); free(psi_h_re); free(psi_h_im);
    free(centers); free(spacings); free(widths); free(n_hist);
    return 0;
}
