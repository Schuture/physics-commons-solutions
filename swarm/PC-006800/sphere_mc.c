#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define LMAX 6

/* xoshiro256** PRNG */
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

/* Unit sphere S^2, physical radius R, area A = 4*pi*R^2 = N_tot / n.
 * Chord hard-core exclusion distance a: |r_i - r_j| >= a <=> u = 1 - dot_ij >= u_min = a^2 / (2 R^2) = 2*pi*(n a^2) / N_tot.
 * Dimensionless charges c_i = q_i / sqrt(g) at T = g (beta = 1/g).
 * Pair energy (up to additive neutrality-cancelling constant):
 *   beta * V_ij = -c_i c_j log(|r_i - r_j| / r_0) = -0.5 * c_i c_j * log(1 - dot_ij) + const.
 * Inverse dielectric function at spherical harmonic degree l (wavevector k_l = sqrt(l(l+1)) / R):
 *   eps_inv(l) = 1 - 1 / (2 l (l+1)) * < sum_{i,j} c_i c_j P_l(r_i . r_j) >.
 */

typedef struct {
    int N_tot, N1, N2;
    int n_min, n_maj, maj_sp, min_sp;
    double c1, c2, na2, u_min, dot_max;
    double *x, *y, *z, *c;
    int *sp;
    double p_rebind;
    int use_rebind, use_pair_move, use_trimer_move;
    double step_local, step_pair, step_trimer;
    int init_mode;
    long acc_loc, att_loc, acc_glob, att_glob, acc_rebind, att_rebind;
    long acc_pair, att_pair, acc_trimer, att_trimer;
} Sim;

static double fact_table[2 * LMAX + 2];
static void init_fact(void) {
    fact_table[0] = 1.0;
    for (int i = 1; i <= 2 * LMAX + 1; i++) fact_table[i] = fact_table[i - 1] * i;
}

static inline void rand_unit_vec(double *ux, double *uy, double *uz) {
    double cz = 2.0 * rng_uniform() - 1.0;
    double phi = 2.0 * M_PI * rng_uniform();
    double sz = sqrt(fmax(0.0, 1.0 - cz * cz));
    *ux = sz * cos(phi); *uy = sz * sin(phi); *uz = cz;
}

static inline void sample_around(double ax, double ay, double az, double u, double *ox, double *oy, double *oz) {
    double ct = 1.0 - u;
    double st = sqrt(fmax(0.0, 1.0 - ct * ct));
    double phi = 2.0 * M_PI * rng_uniform();
    double e1x, e1y, e1z;
    if (fabs(az) < 0.9) {
        double inv = 1.0 / sqrt(ax * ax + ay * ay);
        e1x = -ay * inv; e1y = ax * inv; e1z = 0.0;
    } else {
        double inv = 1.0 / sqrt(ay * ay + az * az);
        e1x = 0.0; e1y = -az * inv; e1z = ay * inv;
    }
    double e2x = ay * e1z - az * e1y;
    double e2y = az * e1x - ax * e1z;
    double e2z = ax * e1y - ay * e1x;
    double cp = cos(phi), sp = sin(phi);
    *ox = ct * ax + st * (cp * e1x + sp * e2x);
    *oy = ct * ay + st * (cp * e1y + sp * e2y);
    *oz = ct * az + st * (cp * e1z + sp * e2z);
    double nrm = 1.0 / sqrt((*ox)*(*ox) + (*oy)*(*oy) + (*oz)*(*oz));
    *ox *= nrm; *oy *= nrm; *oz *= nrm;
}

static inline void sample_cap(double ax, double ay, double az, double u_step, double *ox, double *oy, double *oz) {
    sample_around(ax, ay, az, u_step * rng_uniform(), ox, oy, oz);
}

static inline void transport_vec(double ax, double ay, double az,
                                 double bx, double by, double bz,
                                 double vx, double vy, double vz,
                                 double twist,
                                 double *ox, double *oy, double *oz) {
    double dot = vx*ax + vy*ay + vz*az;
    double px = vx - dot*ax, py = vy - dot*ay, pz = vz - dot*az;
    double plen = sqrt(px*px + py*py + pz*pz);
    if (plen < 1e-15) {
        *ox = (dot >= 0 ? bx : -bx); *oy = (dot >= 0 ? by : -by); *oz = (dot >= 0 ? bz : -bz);
        return;
    }
    double e1x, e1y, e1z;
    if (fabs(bz) < 0.9) {
        double inv = 1.0 / sqrt(bx*bx + by*by);
        e1x = -by*inv; e1y = bx*inv; e1z = 0.0;
    } else {
        double inv = 1.0 / sqrt(by*by + bz*bz);
        e1x = 0.0; e1y = -bz*inv; e1z = by*inv;
    }
    double e2x = by*e1z - bz*e1y, e2y = bz*e1x - bx*e1z, e2z = bx*e1y - by*e1x;
    double cp = cos(twist), sp = sin(twist);
    *ox = dot*bx + plen*(cp*e1x + sp*e2x);
    *oy = dot*by + plen*(cp*e1y + sp*e2y);
    *oz = dot*bz + plen*(cp*e1z + sp*e2z);
    double nrm = 1.0 / sqrt((*ox)*(*ox) + (*oy)*(*oy) + (*oz)*(*oz));
    *ox *= nrm; *oy *= nrm; *oz *= nrm;
}

static double sample_u_power(double u_min, double p) {
    double r = rng_uniform();
    if (fabs(p - 1.0) < 1e-9) return u_min * pow(2.0 / u_min, r);
    double e = 1.0 - p;
    double a = pow(u_min, e), b = pow(2.0, e);
    return pow(a + r * (b - a), 1.0 / e);
}

static double delta_E_single(const Sim *s, int i, double nx, double ny, double nz) {
    double dm = s->dot_max, ci = s->c[i];
    double ox = s->x[i], oy = s->y[i], oz = s->z[i];
    double dE = 0.0;
    for (int j = 0; j < s->N_tot; j++) {
        if (j == i) continue;
        double dnew = nx*s->x[j] + ny*s->y[j] + nz*s->z[j];
        if (dnew > dm) return 1e300;
        double dold = ox*s->x[j] + oy*s->y[j] + oz*s->z[j];
        dE += s->c[j] * log((1.0 - dold) / (1.0 - dnew));
    }
    return 0.5 * ci * dE;
}

static double total_E(const Sim *s) {
    double E = 0.0;
    for (int i = 0; i < s->N_tot; i++) {
        for (int j = i + 1; j < s->N_tot; j++) {
            double u = 1.0 - (s->x[i]*s->x[j] + s->y[i]*s->y[j] + s->z[i]*s->z[j]);
            if (u < s->u_min * (1.0 - 1e-12)) return 1e300;
            E += -0.5 * s->c[i] * s->c[j] * log(u);
        }
    }
    return E;
}

static void init_config(Sim *s) {
    int N = s->N_tot;
    for (int i = 0; i < N; i++) {
        if (i < s->N1) { s->sp[i] = 0; s->c[i] = s->c1; }
        else           { s->sp[i] = 1; s->c[i] = s->c2; }
    }
    if (s->init_mode == 0) {
        for (int i = 0; i < N; i++) {
            for (int tries = 0; tries < 2000000; tries++) {
                double ux, uy, uz; rand_unit_vec(&ux, &uy, &uz);
                int ok = 1;
                for (int j = 0; j < i; j++)
                    if (ux*s->x[j] + uy*s->y[j] + uz*s->z[j] > s->dot_max) { ok = 0; break; }
                if (ok) { s->x[i] = ux; s->y[i] = uy; s->z[i] = uz; break; }
                if (tries == 1999999) { fprintf(stderr, "init random failed at %d\n", i); exit(2); }
            }
        }
    } else if (s->init_mode == 1) {
        int maj_start = (s->maj_sp == 0) ? 0 : s->N1;
        int min_start = (s->min_sp == 0) ? 0 : s->N1;
        for (int k = 0; k < s->n_min; k++) {
            int imin = min_start + k, imaj = maj_start + k;
            for (int tries = 0; tries < 2000000; tries++) {
                double ux, uy, uz, vx, vy, vz;
                rand_unit_vec(&ux, &uy, &uz);
                sample_around(ux, uy, uz, fmin(1.9, 1.08 * s->u_min), &vx, &vy, &vz);
                int ok = 1;
                for (int j = 0; j < k; j++) {
                    int pj = min_start + j, qj = maj_start + j;
                    if (ux*s->x[pj]+uy*s->y[pj]+uz*s->z[pj] > s->dot_max ||
                        ux*s->x[qj]+uy*s->y[qj]+uz*s->z[qj] > s->dot_max ||
                        vx*s->x[pj]+vy*s->y[pj]+vz*s->z[pj] > s->dot_max ||
                        vx*s->x[qj]+vy*s->y[qj]+vz*s->z[qj] > s->dot_max) { ok = 0; break; }
                }
                if (ok) { s->x[imin]=ux; s->y[imin]=uy; s->z[imin]=uz; s->x[imaj]=vx; s->y[imaj]=vy; s->z[imaj]=vz; break; }
                if (tries == 1999999) { fprintf(stderr, "init paired failed at %d\n", k); exit(2); }
            }
        }
        for (int k = s->n_min; k < s->n_maj; k++) {
            int idx = maj_start + k;
            for (int tries = 0; tries < 2000000; tries++) {
                double ux, uy, uz; rand_unit_vec(&ux, &uy, &uz);
                int ok = 1;
                for (int j = 0; j < N; j++) {
                    if (s->sp[j] == s->maj_sp && j >= maj_start + k) continue;
                    if (ux*s->x[j]+uy*s->y[j]+uz*s->z[j] > s->dot_max) { ok = 0; break; }
                }
                if (ok) { s->x[idx]=ux; s->y[idx]=uy; s->z[idx]=uz; break; }
                if (tries == 1999999) { fprintf(stderr, "init paired rem failed at %d\n", k); exit(2); }
            }
        }
    } else {
        int maj_start = (s->maj_sp == 0) ? 0 : s->N1;
        int min_start = (s->min_sp == 0) ? 0 : s->N1;
        int placed_maj = 0;
        for (int k = 0; k < s->n_min; k++) {
            int need = (s->n_maj == 2 * s->n_min) ? 2 : ((s->n_maj * 2 == s->n_min * 3) ? ((k % 2 == 0) ? 2 : 1) : 1);
            if (placed_maj + need > s->n_maj) need = s->n_maj - placed_maj;
            int imin = min_start + k;
            for (int tries = 0; tries < 2000000; tries++) {
                double ux, uy, uz, vx[2], vy[2], vz[2];
                rand_unit_vec(&ux, &uy, &uz);
                for (int m = 0; m < need; m++)
                    sample_around(ux, uy, uz, fmin(1.9, (1.05 + 0.05*m)*s->u_min), &vx[m], &vy[m], &vz[m]);
                int ok = 1;
                if (need == 2 && vx[0]*vx[1]+vy[0]*vy[1]+vz[0]*vz[1] > s->dot_max) ok = 0;
                for (int j = 0; ok && j < k; j++) {
                    int pj = min_start + j;
                    if (ux*s->x[pj]+uy*s->y[pj]+uz*s->z[pj] > s->dot_max) { ok = 0; break; }
                    for (int m = 0; m < need; m++)
                        if (vx[m]*s->x[pj]+vy[m]*s->y[pj]+vz[m]*s->z[pj] > s->dot_max) { ok = 0; break; }
                }
                for (int j = 0; ok && j < placed_maj; j++) {
                    int qj = maj_start + j;
                    if (ux*s->x[qj]+uy*s->y[qj]+uz*s->z[qj] > s->dot_max) { ok = 0; break; }
                    for (int m = 0; m < need; m++)
                        if (vx[m]*s->x[qj]+vy[m]*s->y[qj]+vz[m]*s->z[qj] > s->dot_max) { ok = 0; break; }
                }
                if (ok) {
                    s->x[imin]=ux; s->y[imin]=uy; s->z[imin]=uz;
                    for (int m = 0; m < need; m++) {
                        int imaj = maj_start + placed_maj + m;
                        s->x[imaj]=vx[m]; s->y[imaj]=vy[m]; s->z[imaj]=vz[m];
                    }
                    placed_maj += need;
                    break;
                }
                if (tries == 1999999) { fprintf(stderr, "init cluster failed at %d\n", k); exit(2); }
            }
        }
    }
}

static int nearest_opp(const Sim *s, int i) {
    int sp_i = s->sp[i];
    double xi = s->x[i], yi = s->y[i], zi = s->z[i], best = -2.0;
    int bj = -1;
    for (int j = 0; j < s->N_tot; j++) {
        if (s->sp[j] == sp_i) continue;
        double d = xi*s->x[j] + yi*s->y[j] + zi*s->z[j];
        if (d > best) { best = d; bj = j; }
    }
    return bj;
}

static void two_nearest_opp(const Sim *s, int i, int *j1, int *j2) {
    int sp_i = s->sp[i];
    double xi = s->x[i], yi = s->y[i], zi = s->z[i], b1 = -2.0, b2 = -2.0;
    int k1 = -1, k2 = -1;
    for (int j = 0; j < s->N_tot; j++) {
        if (s->sp[j] == sp_i) continue;
        double d = xi*s->x[j] + yi*s->y[j] + zi*s->z[j];
        if (d > b1) { b2 = b1; k2 = k1; b1 = d; k1 = j; }
        else if (d > b2) { b2 = d; k2 = j; }
    }
    *j1 = k1; *j2 = k2;
}

static void move_local(Sim *s) {
    int i = (int)(rng_uniform() * s->N_tot);
    double nx, ny, nz; sample_cap(s->x[i], s->y[i], s->z[i], s->step_local, &nx, &ny, &nz);
    s->att_loc++;
    double dE = delta_E_single(s, i, nx, ny, nz);
    if (dE < 1e200 && (dE <= 0.0 || rng_uniform() < exp(-dE))) {
        s->x[i] = nx; s->y[i] = ny; s->z[i] = nz; s->acc_loc++;
    }
}

static void move_global(Sim *s) {
    int i = (int)(rng_uniform() * s->N_tot);
    double nx, ny, nz; rand_unit_vec(&nx, &ny, &nz);
    s->att_glob++;
    double dE = delta_E_single(s, i, nx, ny, nz);
    if (dE < 1e200 && (dE <= 0.0 || rng_uniform() < exp(-dE))) {
        s->x[i] = nx; s->y[i] = ny; s->z[i] = nz; s->acc_glob++;
    }
}

static void move_rebind(Sim *s, int move_maj) {
    int start = move_maj ? ((s->maj_sp == 0) ? 0 : s->N1) : ((s->min_sp == 0) ? 0 : s->N1);
    int count = move_maj ? s->n_maj : s->n_min;
    int opp_start = move_maj ? ((s->min_sp == 0) ? 0 : s->N1) : ((s->maj_sp == 0) ? 0 : s->N1);
    int opp_count = move_maj ? s->n_min : s->n_maj;
    int i = start + (int)(rng_uniform() * count);
    int target = opp_start + (int)(rng_uniform() * opp_count);
    double p = s->p_rebind;
    double u = sample_u_power(s->u_min, p);
    double nx, ny, nz; sample_around(s->x[target], s->y[target], s->z[target], u, &nx, &ny, &nz);
    s->att_rebind++;

    double dm = s->dot_max, ci = s->c[i];
    double ox = s->x[i], oy = s->y[i], oz = s->z[i];
    double dE = 0.0, q_old = 0.0, q_new = 0.0;
    for (int j = 0; j < s->N_tot; j++) {
        if (j == i) continue;
        double dnew = nx*s->x[j] + ny*s->y[j] + nz*s->z[j];
        if (dnew > dm) return;
        double dold = ox*s->x[j] + oy*s->y[j] + oz*s->z[j];
        double unew = 1.0 - dnew, uold = 1.0 - dold;
        dE += s->c[j] * log(uold / unew);
        if (j >= opp_start && j < opp_start + opp_count) {
            q_new += pow(unew, -p);
            q_old += pow(uold, -p);
        }
    }
    dE *= 0.5 * ci;
    double log_acc = -dE + log(q_old / q_new);
    if (log_acc >= 0.0 || rng_uniform() < exp(log_acc)) {
        s->x[i] = nx; s->y[i] = ny; s->z[i] = nz; s->acc_rebind++;
    }
}

static void move_pair(Sim *s, int global) {
    int min_start = (s->min_sp == 0) ? 0 : s->N1;
    int i = min_start + (int)(rng_uniform() * s->n_min);
    s->att_pair++;
    int j = nearest_opp(s, i);
    if (nearest_opp(s, j) != i) return;
    double oxi = s->x[i], oyi = s->y[i], ozi = s->z[i];
    double oxj = s->x[j], oyj = s->y[j], ozj = s->z[j];
    double nxi, nyi, nzi, nxj, nyj, nzj;
    if (global) rand_unit_vec(&nxi, &nyi, &nzi);
    else sample_cap(oxi, oyi, ozi, s->step_pair, &nxi, &nyi, &nzi);
    transport_vec(oxi, oyi, ozi, nxi, nyi, nzi, oxj, oyj, ozj, 2.0*M_PI*rng_uniform(), &nxj, &nyj, &nzj);
    double dm = s->dot_max, best_i = nxi*nxj + nyi*nyj + nzi*nzj;
    double ci = s->c[i], cj = s->c[j], dE = 0.0;
    for (int k = 0; k < s->N_tot; k++) {
        if (k == i || k == j) continue;
        double d_ik = nxi*s->x[k] + nyi*s->y[k] + nzi*s->z[k];
        if (d_ik > dm) return;
        double d_jk = nxj*s->x[k] + nyj*s->y[k] + nzj*s->z[k];
        if (d_jk > dm) return;
        if (s->sp[k] != s->sp[i] && d_ik > best_i) return;
        if (s->sp[k] != s->sp[j] && d_jk > best_i) return;
        double o_ik = oxi*s->x[k] + oyi*s->y[k] + ozi*s->z[k];
        double o_jk = oxj*s->x[k] + oyj*s->y[k] + ozj*s->z[k];
        dE += s->c[k] * (ci*log((1.0-o_ik)/(1.0-d_ik)) + cj*log((1.0-o_jk)/(1.0-d_jk)));
    }
    dE *= 0.5;
    if (dE <= 0.0 || rng_uniform() < exp(-dE)) {
        s->x[i]=nxi; s->y[i]=nyi; s->z[i]=nzi; s->x[j]=nxj; s->y[j]=nyj; s->z[j]=nzj;
        s->acc_pair++;
    }
}

static void move_trimer(Sim *s) {
    if (s->n_maj < 2) return;
    int min_start = (s->min_sp == 0) ? 0 : s->N1;
    int i = min_start + (int)(rng_uniform() * s->n_min);
    s->att_trimer++;
    int j1, j2; two_nearest_opp(s, i, &j1, &j2);
    if (j1 < 0 || j2 < 0 || nearest_opp(s, j1) != i || nearest_opp(s, j2) != i) return;
    double oxi=s->x[i], oyi=s->y[i], ozi=s->z[i];
    double ox1=s->x[j1], oy1=s->y[j1], oz1=s->z[j1];
    double ox2=s->x[j2], oy2=s->y[j2], oz2=s->z[j2];
    double nxi, nyi, nzi; sample_cap(oxi, oyi, ozi, s->step_trimer, &nxi, &nyi, &nzi);
    double twist = 2.0 * M_PI * rng_uniform();
    double dot1 = ox1*oxi + oy1*oyi + oz1*ozi;
    double p1x = ox1-dot1*oxi, p1y = oy1-dot1*oyi, p1z = oz1-dot1*ozi;
    double l1 = sqrt(p1x*p1x + p1y*p1y + p1z*p1z);
    if (l1 < 1e-14) return;
    p1x /= l1; p1y /= l1; p1z /= l1;
    double p2x = oyi*p1z-ozi*p1y, p2y = ozi*p1x-oxi*p1z, p2z = oxi*p1y-oyi*p1x;
    double d2a = ox2*oxi+oy2*oyi+oz2*ozi, d2p1 = ox2*p1x+oy2*p1y+oz2*p1z, d2p2 = ox2*p2x+oy2*p2y+oz2*p2z;
    double e1x, e1y, e1z;
    if (fabs(nzi) < 0.9) { double inv=1.0/sqrt(nxi*nxi+nyi*nyi); e1x=-nyi*inv; e1y=nxi*inv; e1z=0.0; }
    else                 { double inv=1.0/sqrt(nyi*nyi+nzi*nzi); e1x=0.0; e1y=-nzi*inv; e1z=nyi*inv; }
    double e2x=nyi*e1z-nzi*e1y, e2y=nzi*e1x-nxi*e1z, e2z=nxi*e1y-nyi*e1x;
    double cp=cos(twist), sp=sin(twist);
    double q1x=cp*e1x+sp*e2x, q1y=cp*e1y+sp*e2y, q1z=cp*e1z+sp*e2z;
    double q2x=-sp*e1x+cp*e2x, q2y=-sp*e1y+cp*e2y, q2z=-sp*e1z+cp*e2z;
    double nx1=dot1*nxi+l1*q1x, ny1=dot1*nyi+l1*q1y, nz1=dot1*nzi+l1*q1z;
    double nx2=d2a*nxi+d2p1*q1x+d2p2*q2x, ny2=d2a*nyi+d2p1*q1y+d2p2*q2y, nz2=d2a*nzi+d2p1*q1z+d2p2*q2z;
    double dm=s->dot_max, d_i1=nxi*nx1+nyi*ny1+nzi*nz1, b2=nxi*nx2+nyi*ny2+nzi*nz2;
    double ci=s->c[i], c1=s->c[j1], c2=s->c[j2], dE=0.0;
    for (int k = 0; k < s->N_tot; k++) {
        if (k == i || k == j1 || k == j2) continue;
        double d_ik=nxi*s->x[k]+nyi*s->y[k]+nzi*s->z[k]; if (d_ik > dm) return;
        double d_1k=nx1*s->x[k]+ny1*s->y[k]+nz1*s->z[k]; if (d_1k > dm) return;
        double d_2k=nx2*s->x[k]+ny2*s->y[k]+nz2*s->z[k]; if (d_2k > dm) return;
        if (s->sp[k] != s->sp[i]) { if (d_ik > b2) return; }
        else { if (d_1k > d_i1 || d_2k > b2) return; }
        double o_ik=oxi*s->x[k]+oyi*s->y[k]+ozi*s->z[k];
        double o_1k=ox1*s->x[k]+oy1*s->y[k]+oz1*s->z[k];
        double o_2k=ox2*s->x[k]+oy2*s->y[k]+oz2*s->z[k];
        dE += s->c[k]*(ci*log((1.0-o_ik)/(1.0-d_ik)) + c1*log((1.0-o_1k)/(1.0-d_1k)) + c2*log((1.0-o_2k)/(1.0-d_2k)));
    }
    dE *= 0.5;
    if (dE <= 0.0 || rng_uniform() < exp(-dE)) {
        s->x[i]=nxi; s->y[i]=nyi; s->z[i]=nzi;
        s->x[j1]=nx1; s->y[j1]=ny1; s->z[j1]=nz1;
        s->x[j2]=nx2; s->y[j2]=ny2; s->z[j2]=nz2;
        s->acc_trimer++;
    }
}

static void do_sweep(Sim *s) {
    int N = s->N_tot;
    for (int m = 0; m < N; m++) move_local(s);
    int ng = (N / 4 > 1) ? N / 4 : 1;
    for (int m = 0; m < ng; m++) move_global(s);
    if (s->use_rebind) {
        int nr = (N / 2 > 1) ? N / 2 : 1;
        for (int m = 0; m < nr; m++) move_rebind(s, (m % 3 != 0));
    }
    if (s->use_pair_move) {
        int np = (s->n_min > 1) ? s->n_min : 1;
        for (int m = 0; m < np; m++) move_pair(s, (m % 4 == 0));
    }
    if (s->use_trimer_move) {
        int nt = (s->n_min / 4 > 1) ? s->n_min / 4 : 1;
        for (int m = 0; m < nt; m++) move_trimer(s);
    }
}

/* Compute eps_inv[l] = 1 - S_qq(l) / (2 l (l+1)) for l=1..LMAX in O(N LMAX^2) using pole-free harmonic recurrence.
 * Also compute S_nn(l=1) = (1/N) * |sum_i r_hat_i|^2 (equals 1 for uncorrelated gas, O(N) if phase separated).
 */
static void measure(const Sim *s, double eps[LMAX + 1], double *snn1,
                    double *m2_out, double *mz4_out,
                    double *f_lt2a, double *f_lt4a, double *f_lt10a,
                    double *f_tri_4a, double *f_tri_10a,
                    double *f_free_min_02ell, double *mean_nn_a,
                    double *e_per_n) {
    double re[LMAX + 1][LMAX + 1];
    double im[LMAX + 1][LMAX + 1];
    memset(re, 0, sizeof(re));
    memset(im, 0, sizeof(im));
    double sx = 0.0, sy = 0.0, sz = 0.0;
    double mx = 0.0, my = 0.0, mz = 0.0;

    for (int i = 0; i < s->N_tot; i++) {
        double c = s->c[i], x = s->x[i], y = s->y[i], z = s->z[i];
        sx += x; sy += y; sz += z;
        mx += c*x; my += c*y; mz += c*z;
        /* Q_m = P_m^m(z) * e^{i m phi} (ignoring (-1)^m) satisfies Q_0 = 1, Q_m = (2m-1)*(x+i y)*Q_{m-1} */
        double qr = 1.0, qi = 0.0;
        for (int m = 0; m <= LMAX; m++) {
            if (m > 0) {
                double f = (double)(2*m - 1);
                double nqr = f * (x*qr - y*qi);
                double nqi = f * (x*qi + y*qr);
                qr = nqr; qi = nqi;
            }
            /* P_l^m(z) * e^{i m phi} = p_l * (qr + i qi) with p_m = 1, p_{m+1} = (2m+1)*z */
            double p_prev2 = 0.0, p_prev1 = 1.0;
            re[m][m] += c * qr;
            im[m][m] += c * qi;
            for (int l = m + 1; l <= LMAX; l++) {
                double pl;
                if (l == m + 1) pl = (double)(2*m + 1) * z * p_prev1;
                else pl = ((double)(2*l - 1) * z * p_prev1 - (double)(l + m - 1) * p_prev2) / (double)(l - m);
                re[l][m] += c * pl * qr;
                im[l][m] += c * pl * qi;
                p_prev2 = p_prev1;
                p_prev1 = pl;
            }
        }
    }
    *snn1 = (sx*sx + sy*sy + sz*sz) / s->N_tot;
    *m2_out = mx*mx + my*my + mz*mz;
    *mz4_out = (mx*mx*mx*mx + my*my*my*my + mz*mz*mz*mz) / 3.0;
    for (int l = 1; l <= LMAX; l++) {
        double Sl = re[l][0]*re[l][0] + im[l][0]*im[l][0];
        for (int m = 1; m <= l; m++) {
            double wt = 2.0 * fact_table[l - m] / fact_table[l + m];
            Sl += wt * (re[l][m]*re[l][m] + im[l][m]*im[l][m]);
        }
        eps[l] = 1.0 - Sl / (2.0 * l * (l + 1));
    }

    double u_2a = 4.0 * s->u_min, u_4a = 16.0 * s->u_min, u_10a = 100.0 * s->u_min;
    double u_02ell = 0.5 * (0.04 * 4.0 * M_PI / s->N_tot);
    int c2a=0, c4a=0, c10a=0, ct4a=0, ct10a=0, cf=0;
    double sum_nn = 0.0;
    int min_start = (s->min_sp == 0) ? 0 : s->N1;
    for (int k = 0; k < s->n_min; k++) {
        int i = min_start + k;
        double b1 = -2.0, b2 = -2.0;
        for (int j = 0; j < s->N_tot; j++) {
            if (s->sp[j] == s->sp[i]) continue;
            double d = s->x[i]*s->x[j] + s->y[i]*s->y[j] + s->z[i]*s->z[j];
            if (d > b1) { b2 = b1; b1 = d; }
            else if (d > b2) { b2 = d; }
        }
        double u1 = fmax(0.0, 1.0 - b1), u2 = fmax(0.0, 1.0 - b2);
        sum_nn += sqrt(u1 / s->u_min);
        if (u1 < u_2a) c2a++;
        if (u1 < u_4a) c4a++;
        if (u1 < u_10a) c10a++;
        if (u2 < u_4a) ct4a++;
        if (u2 < u_10a) ct10a++;
        if (u1 >= u_02ell) cf++;
    }
    *f_lt2a = (double)c2a / s->n_min;
    *f_lt4a = (double)c4a / s->n_min;
    *f_lt10a = (double)c10a / s->n_min;
    *f_tri_4a = (double)ct4a / s->n_min;
    *f_tri_10a = (double)ct10a / s->n_min;
    *f_free_min_02ell = (double)cf / s->n_min;
    *mean_nn_a = sum_nn / s->n_min;

    /* Energy per particle with reference length r_0 = ell = n^{-1/2}:
     *   -0.5 * sum_{i<j} c_i c_j log(r_ij^2 / ell^2) = -0.5 * sum_{i<j} c_i c_j log(2 R^2 u_ij / ell^2)
     *   since sum_{i<j} c_i c_j = -0.5 * sum_i c_i^2, adding 0.25 * sum_i c_i^2 * log(2 R^2 / ell^2) = 0.25 * sum_i c_i^2 * log(N/(2*pi))?
     *   Wait: log(2 R^2 / ell^2) = log(N / (2*pi)), and -0.5 * (-0.5 * sum c^2) = +0.25 * sum c^2, so:
     *   E(r_0=ell) = E_raw + 0.25 * sum_i c_i^2 * log(N / (2*pi))!
     *   (Note: in the earlier prototype we had a minus sign on this additive constant; fixing it here makes E(r_0=ell) exact!)
     */
    double sum_c2 = s->N1*s->c1*s->c1 + s->N2*s->c2*s->c2;
    *e_per_n = (total_E(s) + 0.25 * sum_c2 * log((double)s->N_tot / (2.0 * M_PI))) / s->N_tot;
}

static void jk(const double *b, int nb, double *mean, double *err) {
    double sum = 0.0; for (int i = 0; i < nb; i++) sum += b[i];
    *mean = sum / nb;
    double var = 0.0; for (int i = 0; i < nb; i++) { double d = b[i] - *mean; var += d*d; }
    *err = (nb > 1) ? sqrt(var / (nb * (nb - 1))) : 0.0;
}

int main(int argc, char **argv) {
    if (argc < 11) {
        fprintf(stderr, "Usage: %s gas(1|2|sym|asym) N1 N2 na2 n_therm n_meas stride n_blocks seed init(0|1|2) [c1 c2 p_rebind use_rebind use_pair use_trimer]\n", argv[0]);
        return 1;
    }
    init_fact();
    Sim s; memset(&s, 0, sizeof(s));
    const char *gas = argv[1];
    s.N1 = atoi(argv[2]); s.N2 = atoi(argv[3]); s.N_tot = s.N1 + s.N2;
    s.na2 = atof(argv[4]);
    int n_therm = atoi(argv[5]), n_meas = atoi(argv[6]), stride = atoi(argv[7]), n_blocks = atoi(argv[8]);
    uint64_t seed = (uint64_t)strtoull(argv[9], NULL, 10);
    s.init_mode = atoi(argv[10]);

    if (strcmp(gas, "1") == 0) { s.c1 = sqrt(27.0/5.0); s.c2 = -2.0/3.0*sqrt(27.0/5.0); }
    else if (strcmp(gas, "2") == 0) { s.c1 = -sqrt(5.0/3.0); s.c2 = 2.0*sqrt(5.0/3.0); }
    else if (strcmp(gas, "sym") == 0 || strcmp(gas, "asym") == 0) { s.c1 = atof(argv[11]); s.c2 = atof(argv[12]); }
    else { fprintf(stderr, "Unknown gas: %s\n", gas); return 1; }

    if (fabs(s.N1*s.c1 + s.N2*s.c2) > 1e-8) fprintf(stderr, "Warning: net charge = %.6e\n", s.N1*s.c1 + s.N2*s.c2);
    if (s.N1 <= s.N2) { s.min_sp = 0; s.n_min = s.N1; s.maj_sp = 1; s.n_maj = s.N2; }
    else              { s.min_sp = 1; s.n_min = s.N2; s.maj_sp = 0; s.n_maj = s.N1; }

    s.u_min = 2.0 * M_PI * s.na2 / s.N_tot;
    if (s.u_min >= 1.99) { fprintf(stderr, "na2 too large for N_tot\n"); return 1; }
    s.dot_max = 1.0 - s.u_min;
    s.p_rebind = (argc > 13) ? atof(argv[13]) : fmax(0.0, -0.5 * s.c1 * s.c2);
    s.use_rebind = (argc > 14) ? atoi(argv[14]) : 1;
    s.use_pair_move = (argc > 15) ? atoi(argv[15]) : 1;
    s.use_trimer_move = (argc > 16) ? atoi(argv[16]) : 1;
    s.step_local = fmin(0.5, fmax(10.0 * s.u_min, 2.0 / s.N_tot));
    s.step_pair = fmin(0.5, 4.0 / s.N_tot);
    s.step_trimer = fmin(0.5, 4.0 / s.N_tot);

    s.x = malloc(s.N_tot*sizeof(double)); s.y = malloc(s.N_tot*sizeof(double));
    s.z = malloc(s.N_tot*sizeof(double)); s.c = malloc(s.N_tot*sizeof(double));
    s.sp = malloc(s.N_tot*sizeof(int));

    rng_seed(seed);
    init_config(&s);

    int tune_end = n_therm / 2;
    int tune_win = (tune_end / 10 > 5) ? tune_end / 10 : 5;
    for (int sw = 0; sw < n_therm; sw++) {
        do_sweep(&s);
        if (sw > 0 && sw < tune_end && (sw % tune_win == 0)) {
            if (s.att_loc > 0) {
                double ar = (double)s.acc_loc / s.att_loc;
                if (ar > 0.55) s.step_local = fmin(2.0, s.step_local * 1.5);
                else if (ar < 0.30) s.step_local = fmax(0.05 * s.u_min, s.step_local * 0.6);
            }
            if (s.att_pair > 0) {
                double ar = (double)s.acc_pair / s.att_pair;
                if (ar > 0.55) s.step_pair = fmin(2.0, s.step_pair * 1.5);
                else if (ar < 0.25) s.step_pair = fmax(0.1 * s.u_min, s.step_pair * 0.6);
            }
            if (s.att_trimer > 0) {
                double ar = (double)s.acc_trimer / s.att_trimer;
                if (ar > 0.50) s.step_trimer = fmin(2.0, s.step_trimer * 1.5);
                else if (ar < 0.15) s.step_trimer = fmax(0.1 * s.u_min, s.step_trimer * 0.6);
            }
            s.acc_loc = s.att_loc = s.acc_glob = s.att_glob = 0;
            s.acc_rebind = s.att_rebind = s.acc_pair = s.att_pair = s.acc_trimer = s.att_trimer = 0;
        }
    }
    s.acc_loc = s.att_loc = s.acc_glob = s.att_glob = 0;
    s.acc_rebind = s.att_rebind = s.acc_pair = s.att_pair = s.acc_trimer = s.att_trimer = 0;

    int per_b = n_meas / n_blocks;
    if (per_b < 1) { fprintf(stderr, "n_meas < n_blocks\n"); return 1; }
    n_meas = per_b * n_blocks;

    double *b_eps[LMAX + 1];
    for (int l = 1; l <= LMAX; l++) b_eps[l] = calloc(n_blocks, sizeof(double));
    double *b_snn1 = calloc(n_blocks, sizeof(double));
    double *b_m2 = calloc(n_blocks, sizeof(double)), *b_mz4 = calloc(n_blocks, sizeof(double));
    double *b_gam = calloc(n_blocks, sizeof(double));
    double *b_l2a = calloc(n_blocks, sizeof(double)), *b_l4a = calloc(n_blocks, sizeof(double)), *b_l10a = calloc(n_blocks, sizeof(double));
    double *b_t4a = calloc(n_blocks, sizeof(double)), *b_t10a = calloc(n_blocks, sizeof(double));
    double *b_fm = calloc(n_blocks, sizeof(double)), *b_nna = calloc(n_blocks, sizeof(double)), *b_epn = calloc(n_blocks, sizeof(double));

    for (int b = 0; b < n_blocks; b++) {
        for (int k = 0; k < per_b; k++) {
            for (int st = 0; st < stride; st++) do_sweep(&s);
            double eps[LMAX + 1], snn1, m2, mz4, l2a, l4a, l10a, t4a, t10a, fm, nna, epn;
            measure(&s, eps, &snn1, &m2, &mz4, &l2a, &l4a, &l10a, &t4a, &t10a, &fm, &nna, &epn);
            for (int l = 1; l <= LMAX; l++) b_eps[l][b] += eps[l];
            b_snn1[b] += snn1; b_m2[b] += m2; b_mz4[b] += mz4;
            b_l2a[b] += l2a; b_l4a[b] += l4a; b_l10a[b] += l10a;
            b_t4a[b] += t4a; b_t10a[b] += t10a; b_fm[b] += fm;
            b_nna[b] += nna; b_epn[b] += epn;
        }
        for (int l = 1; l <= LMAX; l++) b_eps[l][b] /= per_b;
        b_snn1[b] /= per_b; b_m2[b] /= per_b; b_mz4[b] /= per_b;
        b_gam[b] = 0.0625 * (b_m2[b]*b_m2[b] - 3.0*b_mz4[b]);
        b_l2a[b] /= per_b; b_l4a[b] /= per_b; b_l10a[b] /= per_b;
        b_t4a[b] /= per_b; b_t10a[b] /= per_b; b_fm[b] /= per_b;
        b_nna[b] /= per_b; b_epn[b] /= per_b;
    }

    double me[LMAX + 1], se[LMAX + 1];
    for (int l = 1; l <= LMAX; l++) jk(b_eps[l], n_blocks, &me[l], &se[l]);
    double m_snn, s_snn, m_gam, s_gam, m_l2, m_l4, m_l10, m_t4, s_t4, m_t10, s_t10, m_fm, m_nna, m_epn, s_epn, tmp;
    jk(b_snn1, n_blocks, &m_snn, &s_snn);
    jk(b_gam, n_blocks, &m_gam, &s_gam);
    jk(b_l2a, n_blocks, &m_l2, &tmp); jk(b_l4a, n_blocks, &m_l4, &tmp); jk(b_l10a, n_blocks, &m_l10, &tmp);
    jk(b_t4a, n_blocks, &m_t4, &s_t4); jk(b_t10a, n_blocks, &m_t10, &s_t10);
    jk(b_fm, n_blocks, &m_fm, &tmp); jk(b_nna, n_blocks, &m_nna, &tmp);
    jk(b_epn, n_blocks, &m_epn, &s_epn);

    double ac1 = 0.0, var1 = 0.0;
    for (int b = 0; b < n_blocks; b++) var1 += (b_eps[1][b]-me[1])*(b_eps[1][b]-me[1]);
    if (var1 > 0 && n_blocks > 2) {
        double num = 0.0;
        for (int b = 0; b < n_blocks - 1; b++) num += (b_eps[1][b]-me[1])*(b_eps[1][b+1]-me[1]);
        ac1 = (num / (n_blocks - 1)) / (var1 / n_blocks);
    }

    printf("{\"gas\":\"%s\",\"N1\":%d,\"N2\":%d,\"N\":%d,\"na2\":%.6g,\"eta\":%.6g,"
           "\"init\":%d,\"rebind\":%d,\"seed\":%llu,\"n_therm\":%d,\"n_meas\":%d,\"stride\":%d,"
           "\"eps1\":%.6f,\"eps1_err\":%.6f,\"eps2\":%.6f,\"eps2_err\":%.6f,"
           "\"eps3\":%.6f,\"eps3_err\":%.6f,\"eps4\":%.6f,\"eps4_err\":%.6f,"
           "\"eps5\":%.6f,\"eps5_err\":%.6f,\"eps6\":%.6f,\"eps6_err\":%.6f,"
           "\"snn1\":%.5f,\"snn1_err\":%.5f,\"gamma\":%.6f,\"gamma_err\":%.6f,"
           "\"f_lt2a\":%.5f,\"f_lt4a\":%.5f,\"f_lt10a\":%.5f,"
           "\"f_tri_4a\":%.5f,\"f_tri_4a_err\":%.5f,\"f_tri_10a\":%.5f,\"f_tri_10a_err\":%.5f,"
           "\"f_free_min_02ell\":%.5f,\"mean_nn_a\":%.4f,"
           "\"e_per_n\":%.6f,\"e_per_n_err\":%.6f,\"ac1_block\":%.4f,"
           "\"ar_loc\":%.4f,\"ar_glob\":%.4f,\"ar_reb\":%.4f,\"ar_pair\":%.4f,\"ar_tri\":%.4f}\n",
           gas, s.N1, s.N2, s.N_tot, s.na2, 0.25*M_PI*s.na2,
           s.init_mode, s.use_rebind, (unsigned long long)seed, n_therm, n_meas, stride,
           me[1], se[1], me[2], se[2], me[3], se[3], me[4], se[4], me[5], se[5], me[6], se[6],
           m_snn, s_snn, m_gam, s_gam,
           m_l2, m_l4, m_l10, m_t4, s_t4, m_t10, s_t10,
           m_fm, m_nna, m_epn, s_epn, ac1,
           s.att_loc ? (double)s.acc_loc/s.att_loc : 0.0,
           s.att_glob ? (double)s.acc_glob/s.att_glob : 0.0,
           s.att_rebind ? (double)s.acc_rebind/s.att_rebind : 0.0,
           s.att_pair ? (double)s.acc_pair/s.att_pair : 0.0,
           s.att_trimer ? (double)s.acc_trimer/s.att_trimer : 0.0);
    return 0;
}
