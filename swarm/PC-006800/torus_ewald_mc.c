#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* xoshiro256** RNG */
static uint64_t rng_s[4];
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_u64(void) {
    const uint64_t result = rotl(rng_s[1] * 5, 7) * 9;
    const uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0]; rng_s[3] ^= rng_s[1];
    rng_s[1] ^= rng_s[2]; rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t; rng_s[3] = rotl(rng_s[3], 45);
    return result;
}
static inline double rng_uniform(void) { return (rng_u64() >> 11) * (1.0 / 9007199254740992.0); }
static void rng_seed(uint64_t seed) {
    for (int i = 0; i < 4; i++) {
        seed += 0x9e3779b97f4a7c15ULL;
        uint64_t z = seed;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        rng_s[i] = z ^ (z >> 31);
    }
}

/* Accurate exponential integral E1(x) for x > 0 (Abramowitz & Stegun / continued fraction) */
static double expint_E1(double x) {
    if (x <= 0.0) return 1e300;
    if (x < 1.0) {
        /* Series: -gamma - ln(x) - sum_{k>=1} (-x)^k / (k * k!) */
        double sum = -0.5772156649015328606 - log(x);
        double term = 1.0;
        for (int k = 1; k <= 40; k++) {
            term *= -x / k;
            double add = -term / k;
            sum += add;
            if (fabs(add) < 1e-16 * (1.0 + fabs(sum))) break;
        }
        return sum;
    } else {
        /* Continued fraction (Lentz's method) for E1(x) = e^{-x} / (x + 1/(1 + 1/(x + 2/(1 + 2/(x + ...))))) */
        double b = x + 1.0;
        double c = 1.0 / 1e-30;
        double d = 1.0 / b;
        double h = d;
        for (int i = 1; i <= 100; i++) {
            double a = -(double)i * (double)i;
            b += 2.0;
            d = 1.0 / (a * d + b);
            c = b + a / c;
            double del = c * d;
            h *= del;
            if (fabs(del - 1.0) < 1e-15) break;
        }
        return exp(-x) * h;
    }
}

/* Square torus [0, 1)^2 (set L=1, so a = sqrt(na2 / N_tot)), periodic tin-foil Ewald summation.
 * Pair potential: -q_i q_j log(r/r_0) with -nabla^2 G = 2*pi*(delta - 1).
 * Ewald splitting with alpha (default 6.5):
 *   G_real(r) = 0.5 * sum_{|n_x|,|n_y| <= 1} E1(alpha^2 |r + n|^2)
 *   Wait: using minimum image + 3x3 neighbor cells gives E1(6.5^2 * 1.0) = E1(42.25) ~ 1e-20!
 *   Actually with alpha = 7.0, even r_cut = 0.71 (minimum image only!) has E1(49 * 0.25) = E1(12.25) = 3.6e-7;
 *   with alpha = 8.0 and minimum image only (r >= 0.5 in corners), wait at |dx|=0.5, |dy|=0.5, nearest image outside
 *   [-0.5,0.5]^2 is at distance >= 0.5 (Wait: if x=0.5, next image is -0.5, same distance! For 1x1 cell corner,
 *   the image at (-1,0) is distance 0.5 from (0.5, 0)! So 3x3 check or alpha=9.0 with r_cut=0.5 -> E1(81*0.25)=E1(20.25)=6e-11!).
 *   Even simpler and cleaner: sum real-space ONLY over images within r_cut = 0.5 (wait: smooth? No, cutoff discontinuity!),
 *   so sum over ALL 3x3 images? Wait: at alpha = 7.0, sum over images with |dx+n_x| < 1 && |dy+n_y| < 1 -> exact to 1e-12!
 *   Even faster: since alpha = 7.5, E1(56.25 * 0.25) = E1(14.06) = 5e-8, so minimum image gives continuous potential
 *   except tiny 1e-8 jump at x=0.5; using 3x3 images (only when |dx|>0.2 or |dy|>0.2) or simply summing n in {-1,0,1}^2
 *   is exact to < 1e-12! Let's just use a tiny lookup/inline sum with r2 < 1.0 (for alpha=7.0, E1(49)=1e-23!).
 *   For k-space: n_k in [-K, K]^2 \ {0}, only half-plane (nx>0 || (nx==0 && ny>0)), factor of 2!
 *   With alpha = 6.0, K = 10: exp(-pi^2 * 100 / 36) = exp(-27.4) = 1.2e-12!
 *   Wait: k-space term for half-plane:
 *     E_k = 2 * pi * sum_{half} (exp(-k^2 / (4 alpha^2)) / k^2) * |rho_k|^2
 *   where k = 2*pi*(nx, ny), |rho_k|^2 = (sum c_i cos(k.r_i))^2 + (sum c_i sin(k.r_i))^2.
 *   Check factor of 2: full sum has (pi / L^2) sum_{k != 0} (e^{-k^2/(4a^2)}/k^2) |rho_k|^2;
 *   since k and -k give identical terms, half-plane sum multiplies by 2 -> 2*pi!
 */

typedef struct {
    int N_tot, N1, N2;
    int min_sp, maj_sp, n_min, n_maj;
    double c1, c2;
    double na2, a, a2;
    double alpha, alpha2;
    int K;
    int nk;
    double *kx, *ky, *kw; /* kw = 2*pi * exp(-k^2/(4 alpha^2)) / k^2 */
    double *rho_re, *rho_im;
    double *tmp_re, *tmp_im;
    double *x, *y, *c;
    int *sp;
    double p_rebind;
    double step_loc, step_pair;
    long acc_loc, att_loc, acc_glob, att_glob, acc_reb, att_reb, acc_pair, att_pair;
} TSim;

static inline double wrap1(double v) {
    v -= floor(v);
    if (v >= 1.0) v -= 1.0;
    return v;
}
static inline double mindist1(double d) {
    d -= round(d);
    return d;
}

static double pair_G_real(const TSim *s, double dx, double dy) {
    /* dx, dy already minimum-image in [-0.5, 0.5] */
    double g = 0.0;
    double a2 = s->alpha2;
    /* Include all periodic images with |dx+ix|<=0.99 and |dy+iy|<=0.99 (at alpha=6.0, E1(36*0.81)=E1(29)=1e-14!) */
    int ix_lo = (dx > 0.05) ? -1 : 0;
    int ix_hi = (dx < -0.05) ? 1 : 0;
    int iy_lo = (dy > 0.05) ? -1 : 0;
    int iy_hi = (dy < -0.05) ? 1 : 0;
    for (int ix = ix_lo; ix <= ix_hi; ix++) {
        double rx = dx + ix;
        for (int iy = iy_lo; iy <= iy_hi; iy++) {
            double ry = dy + iy;
            double r2 = rx*rx + ry*ry;
            if (r2 < 0.85) g += 0.5 * expint_E1(a2 * r2);
        }
    }
    return g;
}

static void init_kspace(TSim *s, double alpha, int K) {
    s->alpha = alpha;
    s->alpha2 = alpha * alpha;
    s->K = K;
    int max_nk = (2*K+1)*(2*K+1);
    s->kx = malloc(max_nk * sizeof(double));
    s->ky = malloc(max_nk * sizeof(double));
    s->kw = malloc(max_nk * sizeof(double));
    int cnt = 0;
    for (int nx = 0; nx <= K; nx++) {
        int ny_start = (nx == 0) ? 1 : -K;
        for (int ny = ny_start; ny <= K; ny++) {
            if (nx*nx + ny*ny > K*K) continue;
            double kx = 2.0 * M_PI * nx;
            double ky = 2.0 * M_PI * ny;
            double k2 = kx*kx + ky*ky;
            double w = 2.0 * M_PI * exp(-k2 / (4.0 * s->alpha2)) / k2;
            if (w < 1e-15) continue;
            s->kx[cnt] = kx;
            s->ky[cnt] = ky;
            s->kw[cnt] = w;
            cnt++;
        }
    }
    s->nk = cnt;
    s->rho_re = malloc(cnt * sizeof(double));
    s->rho_im = malloc(cnt * sizeof(double));
    s->tmp_re = malloc(cnt * sizeof(double));
    s->tmp_im = malloc(cnt * sizeof(double));
}

static void recompute_rho(TSim *s) {
    for (int m = 0; m < s->nk; m++) {
        double re = 0.0, im = 0.0;
        double kx = s->kx[m], ky = s->ky[m];
        for (int i = 0; i < s->N_tot; i++) {
            double ang = kx * s->x[i] + ky * s->y[i];
            re += s->c[i] * cos(ang);
            im += s->c[i] * sin(ang);
        }
        s->rho_re[m] = re;
        s->rho_im[m] = im;
    }
}

static double total_E(const TSim *s) {
    double Er = 0.0;
    for (int i = 0; i < s->N_tot; i++) {
        for (int j = i + 1; j < s->N_tot; j++) {
            double dx = mindist1(s->x[i] - s->x[j]);
            double dy = mindist1(s->y[i] - s->y[j]);
            Er += s->c[i] * s->c[j] * pair_G_real(s, dx, dy);
        }
    }
    double Ek = 0.0;
    for (int m = 0; m < s->nk; m++) {
        double re = 0.0, im = 0.0;
        double kx = s->kx[m], ky = s->ky[m];
        for (int i = 0; i < s->N_tot; i++) {
            double ang = kx * s->x[i] + ky * s->y[i];
            re += s->c[i] * cos(ang);
            im += s->c[i] * sin(ang);
        }
        Ek += s->kw[m] * (re*re + im*im);
    }
    return Er + Ek;
}

static void init_config(TSim *s) {
    for (int i = 0; i < s->N_tot; i++) {
        if (i < s->N1) { s->sp[i] = 0; s->c[i] = s->c1; }
        else           { s->sp[i] = 1; s->c[i] = s->c2; }
    }
    for (int i = 0; i < s->N_tot; i++) {
        for (int tr = 0; tr < 1000000; tr++) {
            double x = rng_uniform(), y = rng_uniform();
            int ok = 1;
            for (int j = 0; j < i; j++) {
                double dx = mindist1(x - s->x[j]), dy = mindist1(y - s->y[j]);
                if (dx*dx + dy*dy < s->a2) { ok = 0; break; }
            }
            if (ok) { s->x[i] = x; s->y[i] = y; break; }
            if (tr == 999999) { fprintf(stderr, "init failed\n"); exit(2); }
        }
    }
    recompute_rho(s);
}

static void try_single_move(TSim *s, int i, double nx, double ny, double log_prop_ratio, long *acc_ptr) {
    double ox = s->x[i], oy = s->y[i], ci = s->c[i];
    double dEr = 0.0;
    for (int j = 0; j < s->N_tot; j++) {
        if (j == i) continue;
        double dxn = mindist1(nx - s->x[j]), dyn = mindist1(ny - s->y[j]);
        if (dxn*dxn + dyn*dyn < s->a2) return;
        double dxo = mindist1(ox - s->x[j]), dyo = mindist1(oy - s->y[j]);
        dEr += s->c[j] * (pair_G_real(s, dxn, dyn) - pair_G_real(s, dxo, dyo));
    }
    dEr *= ci;
    double dEk = 0.0;
    for (int m = 0; m < s->nk; m++) {
        double kx = s->kx[m], ky = s->ky[m];
        double an = kx*nx + ky*ny, ao = kx*ox + ky*oy;
        double nre = s->rho_re[m] + ci * (cos(an) - cos(ao));
        double nim = s->rho_im[m] + ci * (sin(an) - sin(ao));
        s->tmp_re[m] = nre; s->tmp_im[m] = nim;
        double old2 = s->rho_re[m]*s->rho_re[m] + s->rho_im[m]*s->rho_im[m];
        double new2 = nre*nre + nim*nim;
        dEk += s->kw[m] * (new2 - old2);
    }
    double log_acc = -(dEr + dEk) + log_prop_ratio;
    if (log_acc >= 0.0 || rng_uniform() < exp(log_acc)) {
        s->x[i] = nx; s->y[i] = ny;
        memcpy(s->rho_re, s->tmp_re, s->nk * sizeof(double));
        memcpy(s->rho_im, s->tmp_im, s->nk * sizeof(double));
        (*acc_ptr)++;
    }
}

static void move_local(TSim *s) {
    int i = (int)(rng_uniform() * s->N_tot);
    double r = s->step_loc * sqrt(rng_uniform());
    double th = 2.0 * M_PI * rng_uniform();
    double nx = wrap1(s->x[i] + r * cos(th));
    double ny = wrap1(s->y[i] + r * sin(th));
    s->att_loc++;
    try_single_move(s, i, nx, ny, 0.0, &s->acc_loc);
}

static void move_global(TSim *s) {
    int i = (int)(rng_uniform() * s->N_tot);
    double nx = rng_uniform(), ny = rng_uniform();
    s->att_glob++;
    try_single_move(s, i, nx, ny, 0.0, &s->acc_glob);
}

/* Mixture rebinding around opposite species with radial density r^{1-2p} on [a, 0.5] (i.e. 2D density ~ r^{-2p}) */
static void move_rebind(TSim *s, int move_maj) {
    int start = move_maj ? ((s->maj_sp == 0) ? 0 : s->N1) : ((s->min_sp == 0) ? 0 : s->N1);
    int count = move_maj ? s->n_maj : s->n_min;
    int opp_start = move_maj ? ((s->min_sp == 0) ? 0 : s->N1) : ((s->maj_sp == 0) ? 0 : s->N1);
    int opp_count = move_maj ? s->n_min : s->n_maj;
    int i = start + (int)(rng_uniform() * count);
    int tgt = opp_start + (int)(rng_uniform() * opp_count);
    double p = s->p_rebind; /* density ~ r^{-2p} => r dr r^{-2p} = r^{1-2p} dr */
    double rmax = 0.5;
    double u = rng_uniform();
    double r;
    if (fabs(p - 1.0) < 1e-9) r = s->a * pow(rmax / s->a, u);
    else {
        double e = 2.0 - 2.0 * p;
        r = pow(pow(s->a, e) + u * (pow(rmax, e) - pow(s->a, e)), 1.0 / e);
    }
    double th = 2.0 * M_PI * rng_uniform();
    double nx = wrap1(s->x[tgt] + r * cos(th));
    double ny = wrap1(s->y[tgt] + r * sin(th));
    s->att_reb++;

    /* Compute q_old and q_new using truncated disk r in [a, 0.5] around each opp particle */
    double q_old = 0.0, q_new = 0.0;
    double ox = s->x[i], oy = s->y[i];
    for (int j = opp_start; j < opp_start + opp_count; j++) {
        double dxn = mindist1(nx - s->x[j]), dyn = mindist1(ny - s->y[j]);
        double rn2 = dxn*dxn + dyn*dyn;
        if (rn2 < s->a2) return;
        if (rn2 <= 0.25) q_new += pow(rn2, -p);
        double dxo = mindist1(ox - s->x[j]), dyo = mindist1(oy - s->y[j]);
        double ro2 = dxo*dxo + dyo*dyo;
        if (ro2 >= s->a2 && ro2 <= 0.25) q_old += pow(ro2, -p);
    }
    /* Note: q_new > 0 guaranteed since target is within 0.5. If q_old == 0, reverse move impossible -> reject! */
    if (q_old <= 0.0) return;
    try_single_move(s, i, nx, ny, log(q_old / q_new), &s->acc_reb);
}

static int nearest_opp(const TSim *s, int i) {
    int sp = s->sp[i];
    double xi = s->x[i], yi = s->y[i], best = 1e9;
    int bj = -1;
    for (int j = 0; j < s->N_tot; j++) {
        if (s->sp[j] == sp) continue;
        double dx = mindist1(xi - s->x[j]), dy = mindist1(yi - s->y[j]);
        double r2 = dx*dx + dy*dy;
        if (r2 < best) { best = r2; bj = j; }
    }
    return bj;
}

static void move_pair(TSim *s, int global) {
    int min_start = (s->min_sp == 0) ? 0 : s->N1;
    int i = min_start + (int)(rng_uniform() * s->n_min);
    s->att_pair++;
    int j = nearest_opp(s, i);
    if (nearest_opp(s, j) != i) return;
    double oxi = s->x[i], oyi = s->y[i], oxj = s->x[j], oyj = s->y[j];
    double dx_ij = mindist1(oxj - oxi), dy_ij = mindist1(oyj - oyi);
    double d2_ij = dx_ij*dx_ij + dy_ij*dy_ij;
    double nxi, nyi;
    if (global) { nxi = rng_uniform(); nyi = rng_uniform(); }
    else {
        double r = s->step_pair * sqrt(rng_uniform());
        double th = 2.0 * M_PI * rng_uniform();
        nxi = wrap1(oxi + r*cos(th)); nyi = wrap1(oyi + r*sin(th));
    }
    double rot = 2.0 * M_PI * rng_uniform();
    double cr = cos(rot), sr = sin(rot);
    double nxj = wrap1(nxi + cr*dx_ij - sr*dy_ij);
    double nyj = wrap1(nyi + sr*dx_ij + cr*dy_ij);
    /* Energy change: note G_real(dx_ij, dy_ij) is NOT strictly rotationally invariant on torus (tiny ~1e-8 for small pairs, exact if included!) */
    double ci = s->c[i], cj = s->c[j];
    double dEr = ci * cj * (pair_G_real(s, mindist1(nxj-nxi), mindist1(nyj-nyi)) - pair_G_real(s, dx_ij, dy_ij));
    for (int k = 0; k < s->N_tot; k++) {
        if (k == i || k == j) continue;
        double d_ikx = mindist1(nxi - s->x[k]), d_iky = mindist1(nyi - s->y[k]);
        double r2_ik = d_ikx*d_ikx + d_iky*d_iky;
        if (r2_ik < s->a2) return;
        double d_jkx = mindist1(nxj - s->x[k]), d_jky = mindist1(nyj - s->y[k]);
        double r2_jk = d_jkx*d_jkx + d_jky*d_jky;
        if (r2_jk < s->a2) return;
        if (s->sp[k] != s->sp[i] && r2_ik < d2_ij) return;
        if (s->sp[k] != s->sp[j] && r2_jk < d2_ij) return;
        double o_ikx = mindist1(oxi - s->x[k]), o_iky = mindist1(oyi - s->y[k]);
        double o_jkx = mindist1(oxj - s->x[k]), o_jky = mindist1(oyj - s->y[k]);
        dEr += s->c[k] * (ci * (pair_G_real(s, d_ikx, d_iky) - pair_G_real(s, o_ikx, o_iky))
                        + cj * (pair_G_real(s, d_jkx, d_jky) - pair_G_real(s, o_jkx, o_jky)));
    }
    double dEk = 0.0;
    for (int m = 0; m < s->nk; m++) {
        double kx = s->kx[m], ky = s->ky[m];
        double nre = s->rho_re[m] + ci*(cos(kx*nxi+ky*nyi)-cos(kx*oxi+ky*oyi)) + cj*(cos(kx*nxj+ky*nyj)-cos(kx*oxj+ky*oyj));
        double nim = s->rho_im[m] + ci*(sin(kx*nxi+ky*nyi)-sin(kx*oxi+ky*oyi)) + cj*(sin(kx*nxj+ky*nyj)-sin(kx*oxj+ky*oyj));
        s->tmp_re[m] = nre; s->tmp_im[m] = nim;
        double old2 = s->rho_re[m]*s->rho_re[m] + s->rho_im[m]*s->rho_im[m];
        double new2 = nre*nre + nim*nim;
        dEk += s->kw[m] * (new2 - old2);
    }
    double dE = dEr + dEk;
    if (dE <= 0.0 || rng_uniform() < exp(-dE)) {
        s->x[i] = nxi; s->y[i] = nyi; s->x[j] = nxj; s->y[j] = nyj;
        memcpy(s->rho_re, s->tmp_re, s->nk * sizeof(double));
        memcpy(s->rho_im, s->tmp_im, s->nk * sizeof(double));
        s->acc_pair++;
    }
}

static void do_sweep(TSim *s) {
    int N = s->N_tot;
    for (int m = 0; m < N; m++) move_local(s);
    int ng = (N / 4 > 1) ? N / 4 : 1;
    for (int m = 0; m < ng; m++) move_global(s);
    int nr = (N / 2 > 1) ? N / 2 : 1;
    for (int m = 0; m < nr; m++) move_rebind(s, (m % 3 != 0));
    int np = (s->n_min > 1) ? s->n_min : 1;
    for (int m = 0; m < np; m++) move_pair(s, (m % 3 == 0));
}

static double eps_inv_at(const TSim *s, int nx, int ny) {
    double kx = 2.0 * M_PI * nx, ky = 2.0 * M_PI * ny;
    double k2 = kx*kx + ky*ky;
    double re = 0.0, im = 0.0;
    for (int i = 0; i < s->N_tot; i++) {
        double ang = kx * s->x[i] + ky * s->y[i];
        re += s->c[i] * cos(ang);
        im += s->c[i] * sin(ang);
    }
    return 1.0 - (2.0 * M_PI / k2) * (re*re + im*im);
}

static void jk(const double *b, int nb, double *mean, double *err) {
    double s = 0.0;
    for (int i = 0; i < nb; i++) s += b[i];
    *mean = s / nb;
    double v = 0.0;
    for (int i = 0; i < nb; i++) { double d = b[i] - *mean; v += d*d; }
    *err = (nb > 1) ? sqrt(v / (nb * (nb - 1))) : 0.0;
}

int main(int argc, char **argv) {
    if (argc < 10) {
        fprintf(stderr, "Usage: %s gas(1|2|sym|asym|check) N1 N2 na2 n_therm n_meas stride n_blocks seed [c1 c2]\n", argv[0]);
        return 1;
    }
    TSim s; memset(&s, 0, sizeof(s));
    const char *gas = argv[1];
    s.N1 = atoi(argv[2]); s.N2 = atoi(argv[3]); s.N_tot = s.N1 + s.N2;
    s.na2 = atof(argv[4]);
    int n_therm = atoi(argv[5]), n_meas = atoi(argv[6]), stride = atoi(argv[7]), n_blocks = atoi(argv[8]);
    uint64_t seed = (uint64_t)strtoull(argv[9], NULL, 10);

    if (strcmp(gas, "check") == 0) {
        /* Verify Ewald alpha-invariance and exact single-particle dE */
        s.N1 = 4; s.N2 = 6; s.N_tot = 10; s.na2 = 0.01;
        s.c1 = sqrt(27.0/5.0); s.c2 = -2.0/3.0*sqrt(27.0/5.0);
        s.a = sqrt(s.na2 / s.N_tot); s.a2 = s.a * s.a;
        s.x = malloc(10*sizeof(double)); s.y = malloc(10*sizeof(double));
        s.c = malloc(10*sizeof(double)); s.sp = malloc(10*sizeof(int));
        rng_seed(123);
        init_kspace(&s, 5.5, 10); init_config(&s);
        double E1 = total_E(&s);
        /* Note self-energy shift cancels only for same alpha; test E(alpha1) - E(alpha2) = 0.5*sum(c^2)*(G_self(a2)-G_self(a1)) -> independent of config! */
        double E1b, E2a, E2b;
        double x0 = s.x[0], y0 = s.y[0];
        s.x[0] = wrap1(x0 + 0.13); s.y[0] = wrap1(y0 + 0.27);
        E1b = total_E(&s);
        double dE_a1 = E1b - E1;
        free(s.kx); free(s.ky); free(s.kw); free(s.rho_re); free(s.rho_im); free(s.tmp_re); free(s.tmp_im);
        init_kspace(&s, 7.0, 12);
        E2b = total_E(&s);
        s.x[0] = x0; s.y[0] = y0;
        E2a = total_E(&s);
        double dE_a2 = E2b - E2a;
        /* Also check incremental dE against total_E diff */
        recompute_rho(&s);
        double dEr = 0.0;
        double nx = wrap1(x0 + 0.13), ny = wrap1(y0 + 0.27);
        for (int j = 1; j < 10; j++)
            dEr += s.c[j]*(pair_G_real(&s, mindist1(nx-s.x[j]), mindist1(ny-s.y[j])) - pair_G_real(&s, mindist1(x0-s.x[j]), mindist1(y0-s.y[j])));
        dEr *= s.c[0];
        double dEk = 0.0;
        for (int m = 0; m < s.nk; m++) {
            double kx = s.kx[m], ky = s.ky[m];
            double nre = s.rho_re[m] + s.c[0]*(cos(kx*nx+ky*ny)-cos(kx*x0+ky*y0));
            double nim = s.rho_im[m] + s.c[0]*(sin(kx*nx+ky*ny)-sin(kx*x0+ky*y0));
            dEk += s.kw[m]*(nre*nre+nim*nim - (s.rho_re[m]*s.rho_re[m]+s.rho_im[m]*s.rho_im[m]));
        }
        printf("Ewald check: dE(a=5.5)=%.12f dE(a=7.0)=%.12f dE_inc=%.12f diff_a=%.2e diff_inc=%.2e\n",
               dE_a1, dE_a2, dEr+dEk, fabs(dE_a1-dE_a2), fabs(dE_a2-(dEr+dEk)));
        /* Check isotropic G(r) ~ -ln(r) + const at small r */
        double g1 = pair_G_real(&s, 0.01, 0.0), g2 = pair_G_real(&s, 0.02, 0.0);
        printf("Short-r slope check: (G(0.01)-G(0.02))/ln(2) = %.12f (expect 1.0)\n", (g1-g2)/log(2.0));
        return 0;
    }

    if (strcmp(gas, "1") == 0) { s.c1 = sqrt(27.0/5.0); s.c2 = -2.0/3.0*sqrt(27.0/5.0); }
    else if (strcmp(gas, "2") == 0) { s.c1 = -sqrt(5.0/3.0); s.c2 = 2.0*sqrt(5.0/3.0); }
    else { s.c1 = atof(argv[10]); s.c2 = atof(argv[11]); }

    if (s.N1 <= s.N2) { s.min_sp = 0; s.n_min = s.N1; s.maj_sp = 1; s.n_maj = s.N2; }
    else              { s.min_sp = 1; s.n_min = s.N2; s.maj_sp = 0; s.n_maj = s.N1; }

    s.a = sqrt(s.na2 / s.N_tot); s.a2 = s.a * s.a;
    s.p_rebind = fmax(0.0, -0.5 * s.c1 * s.c2);
    s.step_loc = fmin(0.25, fmax(3.0 * s.a, 0.5 / sqrt((double)s.N_tot)));
    s.step_pair = fmin(0.25, 0.5 / sqrt((double)s.N_tot));

    s.x = malloc(s.N_tot*sizeof(double)); s.y = malloc(s.N_tot*sizeof(double));
    s.c = malloc(s.N_tot*sizeof(double)); s.sp = malloc(s.N_tot*sizeof(int));
    rng_seed(seed);
    init_kspace(&s, 6.0, 9);
    init_config(&s);

    int tune_end = n_therm / 2;
    int tune_win = (tune_end / 10 > 5) ? tune_end / 10 : 5;
    for (int sw = 0; sw < n_therm; sw++) {
        do_sweep(&s);
        if (sw > 0 && sw < tune_end && (sw % tune_win == 0)) {
            if (s.att_loc > 0) {
                double ar = (double)s.acc_loc / s.att_loc;
                if (ar > 0.55) s.step_loc = fmin(0.5, s.step_loc * 1.4);
                else if (ar < 0.30) s.step_loc = fmax(0.2 * s.a, s.step_loc * 0.65);
            }
            if (s.att_pair > 0) {
                double ar = (double)s.acc_pair / s.att_pair;
                if (ar > 0.55) s.step_pair = fmin(0.5, s.step_pair * 1.4);
                else if (ar < 0.25) s.step_pair = fmax(0.2 * s.a, s.step_pair * 0.65);
            }
            s.acc_loc = s.att_loc = s.acc_glob = s.att_glob = s.acc_reb = s.att_reb = s.acc_pair = s.att_pair = 0;
        }
        if (sw % 100 == 0) recompute_rho(&s);
    }
    s.acc_loc = s.att_loc = s.acc_glob = s.att_glob = s.acc_reb = s.att_reb = s.acc_pair = s.att_pair = 0;

    int per_b = n_meas / n_blocks;
    double *b10 = calloc(n_blocks, sizeof(double));
    double *b11 = calloc(n_blocks, sizeof(double));
    double *b20 = calloc(n_blocks, sizeof(double));
    double *bf2 = calloc(n_blocks, sizeof(double));
    for (int b = 0; b < n_blocks; b++) {
        for (int k = 0; k < per_b; k++) {
            for (int st = 0; st < stride; st++) do_sweep(&s);
            b10[b] += 0.5 * (eps_inv_at(&s, 1, 0) + eps_inv_at(&s, 0, 1));
            b11[b] += 0.5 * (eps_inv_at(&s, 1, 1) + eps_inv_at(&s, 1, -1));
            b20[b] += 0.5 * (eps_inv_at(&s, 2, 0) + eps_inv_at(&s, 0, 2));
            /* Check fraction of minority with opp NN < 4a */
            int min_start = (s.min_sp == 0) ? 0 : s.N1;
            int cnt4 = 0;
            for (int q = 0; q < s.n_min; q++) {
                int i = min_start + q;
                int j = nearest_opp(&s, i);
                double dx = mindist1(s.x[i]-s.x[j]), dy = mindist1(s.y[i]-s.y[j]);
                if (dx*dx + dy*dy < 16.0 * s.a2) cnt4++;
            }
            bf2[b] += (double)cnt4 / s.n_min;
        }
        b10[b] /= per_b; b11[b] /= per_b; b20[b] /= per_b; bf2[b] /= per_b;
        recompute_rho(&s);
    }
    double m10, e10, m11, e11, m20, e20, mf4, ef4;
    jk(b10, n_blocks, &m10, &e10);
    jk(b11, n_blocks, &m11, &e11);
    jk(b20, n_blocks, &m20, &e20);
    jk(bf2, n_blocks, &mf4, &ef4);
    printf("{\"geom\":\"torus_ewald\",\"gas\":\"%s\",\"N1\":%d,\"N2\":%d,\"N\":%d,\"na2\":%.6g,\"nk\":%d,"
           "\"eps_10\":%.6f,\"eps_10_err\":%.6f,\"eps_11\":%.6f,\"eps_11_err\":%.6f,"
           "\"eps_20\":%.6f,\"eps_20_err\":%.6f,\"f_lt4a\":%.5f,"
           "\"ar_loc\":%.4f,\"ar_glob\":%.4f,\"ar_reb\":%.4f,\"ar_pair\":%.4f}\n",
           gas, s.N1, s.N2, s.N_tot, s.na2, s.nk,
           m10, e10, m11, e11, m20, e20, mf4,
           s.att_loc ? (double)s.acc_loc/s.att_loc : 0.0,
           s.att_glob ? (double)s.acc_glob/s.att_glob : 0.0,
           s.att_reb ? (double)s.acc_reb/s.att_reb : 0.0,
           s.att_pair ? (double)s.acc_pair/s.att_pair : 0.0);
    return 0;
}
