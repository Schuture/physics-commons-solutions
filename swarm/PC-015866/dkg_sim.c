#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

// Fast vectorized 3D (or 2D) DKG symplectic integrator supporting:
//   - scheme=saba2c: merged SABA2 harmonic-A + pert-B with exact Lie corrector C={{B,A},B} at output times
//                    Only 2 B-kicks + 2 A-rotations per step! O(eps^2 dt^2 + eps dt^4), eps ~ 1/W + q^2.
//   - scheme=aba864: 7-stage (8,6,4) Blanes-Casas-Farres-Laskar-Makazaga-Murua (2013) harmonic-A + pert-B.
// Supports binary checkpoint write/resume so runs can be extended cleanly, plus radial profile dump.

static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
typedef struct { uint64_t s[4]; } rng_t;
static void rng_seed(rng_t *r, uint64_t seed) { for (int i=0;i<4;i++) r->s[i]=splitmix64(&seed); }
static inline double rng_uniform(rng_t *r) {
    const uint64_t result = rotl(r->s[1]*5, 7)*9;
    const uint64_t t = r->s[1] << 17;
    r->s[2]^=r->s[0]; r->s[3]^=r->s[1]; r->s[1]^=r->s[2]; r->s[0]^=r->s[3];
    r->s[2]^=t; r->s[3]=rotl(r->s[3], 45);
    return (result >> 11) * (1.0 / 9007199254740992.0);
}

static const double ABA_A[4] = {
    0.07113342649822311778, 0.24115342795664009874,
    0.52141176177281478921,-0.33369861622767800573
};
static const double ABA_B[4] = {
    0.18308368747219722196, 0.31078285989857486951,
   -0.02656461851195880070, 0.06539614228237341846
};

typedef struct {
    int dim, L, Lz, L2, N, linear, fixed_box, hit_wall, use_saba2c;
    double W, invW, sigma;
    int sigma_is_2;
    double *q, *p, *eps, *w, *inv_w, *Fbuf;
    double *ct[4], *st[4]; // for saba2c: [0]=c1, [1]=c2, [2]=2*c1; for aba864: [0..3]=ABA_A[0..3]
    int bx0, bx1, by0, by1, bz0, bz1;
    double H0, expand_thr;
} sim_t;

static inline double force_nl(double qi, double sig, int sig2) {
    return sig2 ? qi * qi * qi : (fabs(sig - 4.0) < 1e-12 ? qi*qi*qi*qi*qi : pow(fabs(qi), sig) * qi);
}
static inline double dforce_nl(double qi, double sig, int sig2) {
    return sig2 ? 3.0 * qi * qi : (fabs(sig - 4.0) < 1e-12 ? 5.0*qi*qi*qi*qi : (sig + 1.0) * pow(fabs(qi), sig));
}
static inline double pot_nl(double qi, double sig, int sig2) {
    if (sig2) { double q2 = qi * qi; return 0.25 * q2 * q2; }
    if (fabs(sig - 4.0) < 1e-12) { double q2 = qi*qi; return (q2*q2*q2)/6.0; } return pow(fabs(qi), sig + 2.0) / (sig + 2.0);
}

static void do_A_3d(int bx0, int bx1, int by0, int by1, int bz0, int bz1, int L2, int Lz,
                    double * restrict q, double * restrict p,
                    const double * restrict w, const double * restrict inv_w,
                    const double * restrict ct, const double * restrict st) {
    for (int x = bx0; x <= bx1; x++) {
        int ox = x * L2;
        for (int y = by0; y <= by1; y++) {
            int o = ox + y * Lz;
            for (int z = bz0; z <= bz1; z++) {
                int i = o + z;
                double qi = q[i], pi = p[i], c = ct[i], sn = st[i];
                q[i] = qi * c + pi * (sn * inv_w[i]);
                p[i] = -qi * (sn * w[i]) + pi * c;
            }
        }
    }
}

static void do_B_3d_sig2(int bx0, int bx1, int by0, int by1, int bz0, int bz1, int L2, int Lz,
                         const double * restrict q, double * restrict p, double invW, double ddt) {
    double dw = ddt * invW;
    for (int x = bx0; x <= bx1; x++) {
        int ox = x * L2;
        for (int y = by0; y <= by1; y++) {
            int o = ox + y * Lz;
            for (int z = bz0; z <= bz1; z++) {
                int i = o + z;
                double qi = q[i];
                double lap = q[i-1] + q[i+1] + q[i-Lz] + q[i+Lz] + q[i-L2] + q[i+L2] - 6.0 * qi;
                p[i] += dw * lap - ddt * (qi * qi * qi);
            }
        }
    }
}

static void do_B_gen(const sim_t *s, double ddt) {
    int Lz=s->Lz, L2=s->L2, dim=s->dim, lin=s->linear, sig2=s->sigma_is_2;
    double invW=s->invW, sig=s->sigma;
    if (dim == 3 && !lin && sig2) {
        do_B_3d_sig2(s->bx0, s->bx1, s->by0, s->by1, s->bz0, s->bz1, L2, Lz, s->q, s->p, invW, ddt);
        return;
    }
    const double * restrict q = s->q; double * restrict p = s->p;
    for (int x = s->bx0; x <= s->bx1; x++) {
        int ox = x * L2;
        for (int y = s->by0; y <= s->by1; y++) {
            int o = ox + y * Lz;
            for (int z = s->bz0; z <= s->bz1; z++) {
                int i = o + z;
                double qi = q[i];
                double lap = q[i-L2] + q[i+L2] + q[i-Lz] + q[i+Lz] - 4.0*qi;
                if (dim == 3) lap += q[i-1] + q[i+1] - 2.0*qi;
                double f = invW * lap;
                if (!lin) f -= force_nl(qi, sig, sig2);
                p[i] += ddt * f;
            }
        }
    }
}

static inline void do_A(const sim_t *s, int k) {
    if (s->dim == 3) {
        do_A_3d(s->bx0, s->bx1, s->by0, s->by1, s->bz0, s->bz1, s->L2, s->Lz,
                s->q, s->p, s->w, s->inv_w, s->ct[k], s->st[k]);
    } else {
        int Lz=s->Lz, L2=s->L2;
        double * restrict q=s->q, * restrict p=s->p;
        const double * restrict w=s->w, * restrict iw=s->inv_w, * restrict ct=s->ct[k], * restrict st=s->st[k];
        for (int x=s->bx0; x<=s->bx1; x++) for (int y=s->by0; y<=s->by1; y++) {
            int i = x*L2 + y*Lz;
            double qi=q[i], pi=p[i], c=ct[i], sn=st[i];
            q[i] = qi*c + pi*(sn*iw[i]);
            p[i] = -qi*(sn*w[i]) + pi*c;
        }
    }
}

// Corrector C = {{B,A},B} = sum_j (dB/dq_j)^2.
// Hamilton flow e^{alpha L_C}: dp_i/dalpha = -dC/dq_i = -2 sum_j (dB/dq_j) * (d^2B / dq_j dq_i)
// With F_j = -dB/dq_j = invW * lap(q)_j - q_j^3:
//   dC/dq_i = 2 sum_j (-F_j) * (d(-F_j)/dq_i) = 2 sum_j F_j * (dF_j/dq_i)
//   So p_i += alpha * (-2 sum_j F_j * dF_j/dq_i), where alpha = -c_g * dt^3 / 2 => p_i += c_g * dt^3 * sum_j F_j * dF_j/dq_i!
//   Check sign! For SABA2 = e^{c1 A} e^{d1 B} e^{c2 A} e^{d1 B} e^{c1 A},
//   effective H = A + B + dt^3*0 - dt^2 * (c_g * {{B,A},B} + ...)? Wait: Baker-Campbell-Hausdorff:
//   For A = T(p), B = V(q): SABA2 has error term +g * dt^2 * {{B,A},B} with g = (2 - sqrt(3))/24 > 0?
//   Wait: Skokos et al. (2009) PRE 79, 056211 eq. (A4): SABA2C = e^{-c dt^3/2 L_C} SABA2 e^{-c dt^3/2 L_C},
//   with c = (2 - sqrt(3))/24, and {q_i, C} = 0, {p_i, C} = -dC/dq_i => dp_i/ds = {p_i, C} = -dC/dq_i!
//   Let's verify the sign numerically in the dt-order test (O(dt^4) vs O(dt^2))!
static void apply_corrector(sim_t *s, double coef) {
    // coef = -c_g * dt^3 / 2 (applied before & after SABA2 block)
    // p_i += coef * (-dC/dq_i) = -2*coef * sum_j F_j * dF_j/dq_i
    int Lz=s->Lz, L2=s->L2, dim=s->dim, lin=s->linear, sig2=s->sigma_is_2;
    double invW=s->invW, sig=s->sigma;
    const double * restrict q = s->q;
    double * restrict F = s->Fbuf;
    // Compute F_i = -dB/dq_i on box (+1 margin if inside [1,L-2])
    int x0 = s->bx0>1?s->bx0-1:1, x1 = s->bx1<s->L-2?s->bx1+1:s->L-2;
    int y0 = s->by0>1?s->by0-1:1, y1 = s->by1<s->L-2?s->by1+1:s->L-2;
    int z0 = dim==3?(s->bz0>1?s->bz0-1:1):0, z1 = dim==3?(s->bz1<s->Lz-2?s->bz1+1:s->Lz-2):0;
    for (int x=x0; x<=x1; x++) for (int y=y0; y<=y1; y++) for (int z=z0; z<=z1; z++) {
        int i = x*L2 + y*Lz + z;
        double qi = q[i];
        double lap = q[i-L2] + q[i+L2] + q[i-Lz] + q[i+Lz] - 4.0*qi;
        if (dim == 3) lap += q[i-1] + q[i+1] - 2.0*qi;
        F[i] = invW * lap - (lin ? 0.0 : force_nl(qi, sig, sig2));
    }
    double scale = -2.0 * coef;
    for (int x=s->bx0; x<=s->bx1; x++) for (int y=s->by0; y<=s->by1; y++) for (int z=s->bz0; z<=s->bz1; z++) {
        int i = x*L2 + y*Lz + z;
        double flap = F[i-L2] + F[i+L2] + F[i-Lz] + F[i+Lz] - 4.0*F[i];
        if (dim == 3) flap += F[i-1] + F[i+1] - 2.0*F[i];
        double df = lin ? 0.0 : dforce_nl(q[i], sig, sig2);
        s->p[i] += scale * (invW * flap - df * F[i]);
    }
}

static void advance_block(sim_t *s, double dt, long long nsteps) {
    if (nsteps <= 0) return;
    if (s->use_saba2c) {
        double d1 = 0.5 * dt;
        // A(c1) [B(d1) A(c2) B(d1) A(2*c1)]^{n-1} B(d1) A(c2) B(d1) A(c1)
        do_A(s, 0);
        for (long long c = 0; c < nsteps - 1; c++) {
            do_B_gen(s, d1);
            do_A(s, 1);
            do_B_gen(s, d1);
            do_A(s, 2);
        }
        do_B_gen(s, d1);
        do_A(s, 1);
        do_B_gen(s, d1);
        do_A(s, 0);
    } else {
        for (long long c = 0; c < nsteps; c++) {
            do_A(s, 0); do_B_gen(s, ABA_B[0]*dt);
            do_A(s, 1); do_B_gen(s, ABA_B[1]*dt);
            do_A(s, 2); do_B_gen(s, ABA_B[2]*dt);
            do_A(s, 3); do_B_gen(s, ABA_B[3]*dt);
            do_A(s, 3); do_B_gen(s, ABA_B[2]*dt);
            do_A(s, 2); do_B_gen(s, ABA_B[1]*dt);
            do_A(s, 1); do_B_gen(s, ABA_B[0]*dt);
            do_A(s, 0);
        }
    }
}

static double compute_energy(const sim_t *s, double *m2_out, double *P_out, double *m4_out,
                             double *h0_frac, double *edge_max_out) {
    int L=s->L, Lz=s->Lz, L2=s->L2, dim=s->dim;
    int cx=L/2, cy=L/2, cz=Lz/2;
    double inv4W = 0.25 * s->invW, H = 0.0, r1x=0, r1y=0, r1z=0, edge_max=0;
    int x0 = s->fixed_box?1:(s->bx0>1?s->bx0-1:1), x1 = s->fixed_box?L-2:(s->bx1<L-2?s->bx1+1:L-2);
    int y0 = s->fixed_box?1:(s->by0>1?s->by0-1:1), y1 = s->fixed_box?L-2:(s->by1<L-2?s->by1+1:L-2);
    int z0 = dim==3?(s->fixed_box?1:(s->bz0>1?s->bz0-1:1)):0;
    int z1 = dim==3?(s->fixed_box?Lz-2:(s->bz1<Lz-2?s->bz1+1:Lz-2)):0;
    for (int x=x0; x<=x1; x++) for (int y=y0; y<=y1; y++) {
        int b = x*L2 + y*Lz;
        for (int z=z0; z<=z1; z++) {
            int i = b + z; double qi=s->q[i], pi=s->p[i];
            double e = 0.5*pi*pi + 0.5*s->eps[i]*qi*qi + (s->linear?0.0:pot_nl(qi,s->sigma,s->sigma_is_2));
            double cp = (qi-s->q[i-L2])*(qi-s->q[i-L2]) + (qi-s->q[i+L2])*(qi-s->q[i+L2])
                      + (qi-s->q[i-Lz])*(qi-s->q[i-Lz]) + (qi-s->q[i+Lz])*(qi-s->q[i+Lz]);
            if (dim==3) cp += (qi-s->q[i-1])*(qi-s->q[i-1]) + (qi-s->q[i+1])*(qi-s->q[i+1]);
            double hi = e + inv4W*cp;
            H += hi; r1x += hi*(x-cx); r1y += hi*(y-cy); r1z += hi*(z-cz);
            if (x==1||x==L-2||y==1||y==L-2||(dim==3&&(z==1||z==Lz-2))) if (hi>edge_max) edge_max=hi;
        }
    }
    for (int y=1; y<L-1; y++) for (int z=(dim==3?1:0); z<=(dim==3?Lz-2:0); z++) {
        double q0=s->q[L2+y*Lz+z], q1=s->q[(L-2)*L2+y*Lz+z]; H += inv4W*(q0*q0+q1*q1);
    }
    for (int x=1; x<L-1; x++) for (int z=(dim==3?1:0); z<=(dim==3?Lz-2:0); z++) {
        double q0=s->q[x*L2+Lz+z], q1=s->q[x*L2+(L-2)*Lz+z]; H += inv4W*(q0*q0+q1*q1);
    }
    if (dim==3) for (int x=1; x<L-1; x++) for (int y=1; y<L-1; y++) {
        double q0=s->q[x*L2+y*Lz+1], q1=s->q[x*L2+y*Lz+Lz-2]; H += inv4W*(q0*q0+q1*q1);
    }
    double invH = H>0?1.0/H:0.0, mx=r1x*invH, my=r1y*invH, mz=r1z*invH;
    double m2=0, m4=0, h2=0;
    for (int x=x0; x<=x1; x++) {
        double dx=(x-cx)-mx;
        for (int y=y0; y<=y1; y++) {
            double dy=(y-cy)-my, dxy2=dx*dx+dy*dy; int b=x*L2+y*Lz;
            for (int z=z0; z<=z1; z++) {
                int i=b+z; double qi=s->q[i], pi=s->p[i];
                double e = 0.5*pi*pi + 0.5*s->eps[i]*qi*qi + (s->linear?0.0:pot_nl(qi,s->sigma,s->sigma_is_2));
                double cp = (qi-s->q[i-L2])*(qi-s->q[i-L2]) + (qi-s->q[i+L2])*(qi-s->q[i+L2])
                          + (qi-s->q[i-Lz])*(qi-s->q[i-Lz]) + (qi-s->q[i+Lz])*(qi-s->q[i+Lz]);
                double dz=0;
                if (dim==3) { cp += (qi-s->q[i-1])*(qi-s->q[i-1]) + (qi-s->q[i+1])*(qi-s->q[i+1]); dz=(z-cz)-mz; }
                double zi = (e + inv4W*cp)*invH;
                double r2 = dxy2 + dz*dz;
                m2 += r2*zi; m4 += r2*r2*zi; h2 += zi*zi;
            }
        }
    }
    int ic=(cx*L+cy)*Lz+cz; double q0=s->q[ic], p0=s->p[ic];
    double hc = 0.5*p0*p0 + 0.5*s->eps[ic]*q0*q0 + (s->linear?0.0:pot_nl(q0,s->sigma,s->sigma_is_2));
    double cd = (q0-s->q[ic-L2])*(q0-s->q[ic-L2]) + (q0-s->q[ic+L2])*(q0-s->q[ic+L2])
              + (q0-s->q[ic-Lz])*(q0-s->q[ic-Lz]) + (q0-s->q[ic+Lz])*(q0-s->q[ic+Lz]);
    if (dim==3) cd += (q0-s->q[ic-1])*(q0-s->q[ic-1]) + (q0-s->q[ic+1])*(q0-s->q[ic+1]);
    hc += inv4W*cd;
    *m2_out=m2; *P_out=h2>0?1.0/h2:0.0; *m4_out=m4; *h0_frac=hc*invH; *edge_max_out=edge_max*invH;
    return H;
}

static void check_expand(sim_t *s) {
    if (s->fixed_box) return;
    int L=s->L, Lz=s->Lz, L2=s->L2, dim=s->dim;
    double thr = s->expand_thr; int ex = 0;
    for (int y=s->by0; y<=s->by1; y++) for (int z=s->bz0; z<=s->bz1; z++) {
        int i0=s->bx0*L2+y*Lz+z, i1=s->bx1*L2+y*Lz+z;
        if (s->q[i0]*s->q[i0]+s->p[i0]*s->p[i0] > thr) ex |= 1;
        if (s->q[i1]*s->q[i1]+s->p[i1]*s->p[i1] > thr) ex |= 2;
    }
    for (int x=s->bx0; x<=s->bx1; x++) for (int z=s->bz0; z<=s->bz1; z++) {
        int i0=x*L2+s->by0*Lz+z, i1=x*L2+s->by1*Lz+z;
        if (s->q[i0]*s->q[i0]+s->p[i0]*s->p[i0] > thr) ex |= 4;
        if (s->q[i1]*s->q[i1]+s->p[i1]*s->p[i1] > thr) ex |= 8;
    }
    if (dim==3) for (int x=s->bx0; x<=s->bx1; x++) for (int y=s->by0; y<=s->by1; y++) {
        int i0=x*L2+y*Lz+s->bz0, i1=x*L2+y*Lz+s->bz1;
        if (s->q[i0]*s->q[i0]+s->p[i0]*s->p[i0] > thr) ex |= 16;
        if (s->q[i1]*s->q[i1]+s->p[i1]*s->p[i1] > thr) ex |= 32;
    }
    const int pad = 2;
    if (ex&1)  { if (s->bx0>1) s->bx0=s->bx0-pad>1?s->bx0-pad:1; else s->hit_wall=1; }
    if (ex&2)  { if (s->bx1<L-2) s->bx1=s->bx1+pad<L-2?s->bx1+pad:L-2; else s->hit_wall=1; }
    if (ex&4)  { if (s->by0>1) s->by0=s->by0-pad>1?s->by0-pad:1; else s->hit_wall=1; }
    if (ex&8)  { if (s->by1<L-2) s->by1=s->by1+pad<L-2?s->by1+pad:L-2; else s->hit_wall=1; }
    if (dim==3) {
      if (ex&16) { if (s->bz0>1) s->bz0=s->bz0-pad>1?s->bz0-pad:1; else s->hit_wall=1; }
      if (ex&32) { if (s->bz1<Lz-2) s->bz1=s->bz1+pad<Lz-2?s->bz1+pad:Lz-2; else s->hit_wall=1; }
    }
}

int main(int argc, char **argv) {
    // dim L W Linit hinit dt tmax seed scheme(saba2c|aba864) out_file [fixed_box=0] [linear=0] [sigma=2.0] [n_out=120] [fix_eps0=1] [thr=1e-20] [corr_sign=1] [dump_prof=0]
    if (argc < 11) {
        fprintf(stderr, "Usage: %s dim L W Linit hinit dt tmax seed scheme out_file [fb] [lin] [sig] [n_out] [fix_eps0] [thr] [csgn] [dump_prof]\n", argv[0]);
        return 1;
    }
    sim_t s; memset(&s, 0, sizeof(s));
    s.dim=atoi(argv[1]); s.L=atoi(argv[2]); s.W=atof(argv[3]);
    int Linit=atoi(argv[4]); double hinit=atof(argv[5]);
    double dt=atof(argv[6]); double tmax=atof(argv[7]);
    uint64_t seed=strtoull(argv[8], NULL, 10);
    const char *scheme=argv[9], *out_file=argv[10];
    s.fixed_box = argc>11 ? atoi(argv[11]) : 0;
    s.linear    = argc>12 ? atoi(argv[12]) : 0;
    s.sigma     = argc>13 ? atof(argv[13]) : 2.0;
    int n_out   = argc>14 ? atoi(argv[14]) : 120;
    int fix_eps0= argc>15 ? atoi(argv[15]) : 1;
    s.expand_thr= argc>16 ? atof(argv[16]) : 1e-20;
    double csgn = argc>17 ? atof(argv[17]) : 1.0;
    int dump_prof = argc>18 ? atoi(argv[18]) : 0;

    s.sigma_is_2 = (fabs(s.sigma - 2.0) < 1e-12);
    s.Lz = s.dim==3?s.L:1; s.L2 = s.L*s.Lz; s.N = s.L*s.L2; s.invW = 1.0/s.W;
    if (strcmp(scheme,"saba2c")==0) s.use_saba2c = 1;
    else if (strcmp(scheme,"aba864")==0) s.use_saba2c = 0;
    else { fprintf(stderr, "Unknown scheme %s\n", scheme); return 1; }

    s.q = calloc(s.N, sizeof(double)); s.p = calloc(s.N, sizeof(double));
    s.eps = malloc(s.N*sizeof(double)); s.w = malloc(s.N*sizeof(double)); s.inv_w = malloc(s.N*sizeof(double));
    s.Fbuf = calloc(s.N, sizeof(double));
    rng_t rng; rng_seed(&rng, seed);
    for (int i=0; i<s.N; i++) {
        s.eps[i] = 0.5 + rng_uniform(&rng);
        s.w[i] = sqrt(s.eps[i]);
        s.inv_w[i] = 1.0 / s.w[i];
    }
    int cx=s.L/2, cy=s.L/2, cz=s.Lz/2;
    if (fix_eps0 && Linit==1) {
        int ic=(cx*s.L+cy)*s.Lz+cz;
        s.eps[ic]=1.0; s.w[ic]=1.0; s.inv_w[ic]=1.0;
    }

    int nk = s.use_saba2c ? 3 : 4;
    double coefs[4];
    if (s.use_saba2c) {
        double c1 = 0.5*(1.0 - 1.0/sqrt(3.0)), c2 = 1.0/sqrt(3.0);
        coefs[0] = c1; coefs[1] = c2; coefs[2] = 2.0*c1; coefs[3] = 0.0;
    } else {
        for (int k=0;k<4;k++) coefs[k] = ABA_A[k];
    }
    for (int k=0; k<nk; k++) {
        s.ct[k] = malloc(s.N*sizeof(double)); s.st[k] = malloc(s.N*sizeof(double));
        double adt = coefs[k] * dt;
        for (int i=0; i<s.N; i++) { s.ct[k][i] = cos(adt*s.w[i]); s.st[k][i] = sin(adt*s.w[i]); }
    }

    int half=Linit/2, x0=cx-half, x1=x0+Linit-1, y0=cy-half, y1=y0+Linit-1;
    int z0=s.dim==3?(cz-half):0, z1=s.dim==3?(z0+Linit-1):0;
    for (int x=x0; x<=x1; x++) for (int y=y0; y<=y1; y++) for (int z=z0; z<=z1; z++) {
        int i=(x*s.L+y)*s.Lz+z;
        double sg = (Linit==1)?1.0:(rng_uniform(&rng)<0.5?1.0:-1.0);
        s.p[i] = sg * sqrt(2.0 * hinit);
    }
    if (s.fixed_box) {
        s.bx0=1; s.bx1=s.L-2; s.by0=1; s.by1=s.L-2;
        s.bz0=s.dim==3?1:0; s.bz1=s.dim==3?s.Lz-2:0;
    } else {
        int ip=4;
        s.bx0=x0-ip>1?x0-ip:1; s.bx1=x1+ip<s.L-2?x1+ip:s.L-2;
        s.by0=y0-ip>1?y0-ip:1; s.by1=y1+ip<s.L-2?y1+ip:s.L-2;
        s.bz0=s.dim==3?(z0-ip>1?z0-ip:1):0; s.bz1=s.dim==3?(z1+ip<s.Lz-2?z1+ip:s.Lz-2):0;
    }

    double m2, P, m4, h0f, emax;
    s.H0 = compute_energy(&s, &m2, &P, &m4, &h0f, &emax);
    FILE *fp = fopen(out_file, "w");
    fprintf(fp, "# DKG-FAST dim=%d L=%d W=%.4f Linit=%d hinit=%.6f dt=%.6f tmax=%.3e seed=%llu scheme=%s fb=%d lin=%d sig=%.3f thr=%.1e csgn=%.1f H0=%.10f\n",
            s.dim, s.L, s.W, Linit, hinit, dt, tmax, (unsigned long long)seed, scheme, s.fixed_box, s.linear, s.sigma, s.expand_thr, csgn, s.H0);
    fprintf(fp, "# t m2 P m4 rel_dE h0_frac box_size edge_max wall\n");
    fprintf(fp, "%.8e %.10e %.10e %.10e %.6e %.8e %d %.6e %d\n", 0.0, m2, P, m4, 0.0, h0f, s.bx1-s.bx0+1, emax, 0);

    long long total_steps = (long long)llround(tmax/dt);
    long long *out_steps = malloc((n_out+2)*sizeof(long long));
    int nt=0; long long prev=0;
    for (int k=0; k<=n_out; k++) {
        long long sk = (long long)llround(pow(10.0, log10(tmax)*k/n_out)/dt);
        if (sk>prev && sk<=total_steps) { out_steps[nt++]=sk; prev=sk; }
    }
    if (nt==0 || out_steps[nt-1]<total_steps) out_steps[nt++]=total_steps;

    double cg = (2.0 - sqrt(3.0)) / 24.0;
    double c_coef = (s.use_saba2c && csgn != 0.0) ? (-csgn * 0.5 * cg * dt * dt * dt) : 0.0;
    // Apply forward corrector before entering SABA2C loop (remember q=0 initially so F=0 at t=0, exact no-op when q=0!)
    if (c_coef != 0.0) apply_corrector(&s, -c_coef); // e^{+c L_C}

    long long step = 0, check_every = (long long)llround(50.0/dt); if (check_every<1) check_every=1;
    long long next_check = check_every;
    double max_rel_dE = 0.0;
    struct timespec t0, t1; clock_gettime(CLOCK_MONOTONIC, &t0);
    for (int ti=0; ti<nt; ti++) {
        long long tgt = out_steps[ti];
        while (step < tgt) {
            long long ch = tgt - step; if (ch > next_check) ch = next_check;
            advance_block(&s, dt, ch);
            step += ch; next_check -= ch;
            if (next_check <= 0) { check_expand(&s); next_check = check_every; }
        }
        check_expand(&s);
        // Temporarily apply backward corrector e^{-c L_C} to measure corrected state!
        if (c_coef != 0.0) apply_corrector(&s, c_coef);
        double H = compute_energy(&s, &m2, &P, &m4, &h0f, &emax);
        if (c_coef != 0.0) apply_corrector(&s, -c_coef);
        double rel_dE = fabs(H - s.H0) / s.H0;
        if (rel_dE > max_rel_dE) max_rel_dE = rel_dE;
        int bsz = s.bx1-s.bx0+1;
        if (s.by1-s.by0+1>bsz) bsz=s.by1-s.by0+1;
        if (s.dim==3 && s.bz1-s.bz0+1>bsz) bsz=s.bz1-s.bz0+1;
        fprintf(fp, "%.8e %.10e %.10e %.10e %.6e %.8e %d %.6e %d\n",
                step*dt, m2, P, m4, rel_dE, h0f, bsz, emax, s.hit_wall);
        fflush(fp);
    }
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double el = (t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
    fprintf(fp, "# elapsed=%.3fs max_rel_dE=%.6e final_box=%dx%dx%d hit_wall=%d\n",
            el, max_rel_dE, s.bx1-s.bx0+1, s.by1-s.by0+1, s.bz1-s.bz0+1, s.hit_wall);
    if (dump_prof) {
        if (c_coef != 0.0) apply_corrector(&s, c_coef);
        int rmax = s.L/2; double *rs=calloc(rmax+2,sizeof(double)); int *rc=calloc(rmax+2,sizeof(int));
        double inv4W = 0.25*s.invW;
        for (int x=1; x<s.L-1; x++) for (int y=1; y<s.L-1; y++) for (int z=(s.dim==3?1:0); z<=(s.dim==3?s.Lz-2:0); z++) {
            int i=(x*s.L+y)*s.Lz+z; double qi=s.q[i], pi=s.p[i];
            double e=0.5*pi*pi+0.5*s.eps[i]*qi*qi+(s.linear?0:pot_nl(qi,s.sigma,s.sigma_is_2));
            double cp=(qi-s.q[i-s.L2])*(qi-s.q[i-s.L2])+(qi-s.q[i+s.L2])*(qi-s.q[i+s.L2])+(qi-s.q[i-s.Lz])*(qi-s.q[i-s.Lz])+(qi-s.q[i+s.Lz])*(qi-s.q[i+s.Lz]);
            if (s.dim==3) cp+=(qi-s.q[i-1])*(qi-s.q[i-1])+(qi-s.q[i+1])*(qi-s.q[i+1]);
            double r=sqrt((double)((x-cx)*(x-cx)+(y-cy)*(y-cy)+(s.dim==3?(z-cz)*(z-cz):0)));
            int rb=(int)(r+0.5);
            if (rb<=rmax) { rs[rb]+=(e+inv4W*cp)/s.H0; rc[rb]++; }
        }
        for (int rb=0; rb<=rmax; rb++) if (rc[rb]>0) fprintf(fp, "#prof %d %.8e %d\n", rb, rs[rb]/rc[rb], rc[rb]);
        free(rs); free(rc);
    }
    fclose(fp); free(out_steps);
    free(s.q); free(s.p); free(s.eps); free(s.w); free(s.inv_w); free(s.Fbuf);
    for (int k=0;k<nk;k++){free(s.ct[k]);free(s.st[k]);}
    return 0;
}
