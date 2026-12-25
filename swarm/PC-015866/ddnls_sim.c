#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

// 3D (or 2D) DDNLS exact-norm-conserving symplectic splitting integrator
// H = sum [ eps_r |psi_r|^2 + (beta/2) |psi_r|^4 - sum_{dir} (psi_r* psi_{r+e_dir} + c.c.) ]
// i d(psi_r)/dt = eps_r psi_r + beta |psi_r|^2 psi_r - sum_{nn} psi_{nn}
// Split into:
//   A(tau): exact on-site phase rotation psi_r *= exp(-i * tau * (eps_r + beta * |psi_r|^2))
//   B(tau): symmetric Strang product of 6 (in 3D) disjoint nn dimer rotations exp(i * tau * sigma_x)
// Composed with Yoshida 4th-order triple jump: S2(w1*dt) S2(w0*dt) S2(w1*dt)
// Exact conservation of norm S to machine precision (~1e-14)!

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

typedef struct {
    int dim, L, Lz, L2, N;
    double W, beta, sigma;
    int sigma_is_2;
    double *re, *im, *eps;
    int bx0, bx1, by0, by1, bz0, bz1;
    int fixed_box, linear, hit_wall;
    double H0, S0;
} ddnls_t;

static inline void step_A(ddnls_t *s, double tau) {
    int Lz = s->Lz, L2 = s->L2;
    double *re = s->re, *im = s->im, *eps = s->eps;
    double beta = s->beta, sig = s->sigma;
    int lin = s->linear, sig2 = s->sigma_is_2;
    for (int x = s->bx0; x <= s->bx1; x++) {
        int ox = x * L2;
        for (int y = s->by0; y <= s->by1; y++) {
            int o = ox + y * Lz;
            for (int z = s->bz0; z <= s->bz1; z++) {
                int i = o + z;
                double a = re[i], b = im[i];
                double n = a*a + b*b;
                double freq = eps[i];
                if (!lin) freq += beta * (sig2 ? n : pow(n, 0.5*sig));
                double ang = -tau * freq;
                double c = cos(ang), sn = sin(ang);
                re[i] = a*c - b*sn;
                im[i] = a*sn + b*c;
            }
        }
    }
}

static inline void rot_pair(double *re, double *im, int i, int j, double c, double sn) {
    // exp(i*tau*sigma_x) = [[c, i*sn], [i*sn, c]]
    double ai = re[i], bi = im[i], aj = re[j], bj = im[j];
    re[i] = c*ai - sn*bj;
    im[i] = c*bi + sn*aj;
    re[j] = c*aj - sn*bi;
    im[j] = c*bj + sn*ai;
}

static inline void step_dir(ddnls_t *s, int dir, int parity, double tau) {
    int Lz = s->Lz, L2 = s->L2;
    double *re = s->re, *im = s->im;
    double c = cos(tau), sn = sin(tau);
    if (dir == 0) {
        int xs = s->bx0 + ((s->bx0 & 1) != parity);
        for (int x = xs; x < s->bx1; x += 2) {
            int ox = x * L2;
            for (int y = s->by0; y <= s->by1; y++) {
                int o = ox + y * Lz;
                for (int z = s->bz0; z <= s->bz1; z++)
                    rot_pair(re, im, o + z, o + z + L2, c, sn);
            }
        }
    } else if (dir == 1) {
        int ys = s->by0 + ((s->by0 & 1) != parity);
        for (int x = s->bx0; x <= s->bx1; x++) {
            int ox = x * L2;
            for (int y = ys; y < s->by1; y += 2) {
                int o = ox + y * Lz;
                for (int z = s->bz0; z <= s->bz1; z++)
                    rot_pair(re, im, o + z, o + z + Lz, c, sn);
            }
        }
    } else {
        int zs = s->bz0 + ((s->bz0 & 1) != parity);
        for (int x = s->bx0; x <= s->bx1; x++) {
            int ox = x * L2;
            for (int y = s->by0; y <= s->by1; y++) {
                int o = ox + y * Lz;
                for (int z = zs; z < s->bz1; z += 2)
                    rot_pair(re, im, o + z, o + z + 1, c, sn);
            }
        }
    }
}

static inline void step_B(ddnls_t *s, double tau) {
    // Symmetric Strang over 6 (or 4) disjoint bond families
    double h = 0.5 * tau;
    step_dir(s, 0, 0, h); step_dir(s, 0, 1, h);
    step_dir(s, 1, 0, h); step_dir(s, 1, 1, h);
    if (s->dim == 3) {
        step_dir(s, 2, 0, h); step_dir(s, 2, 1, tau); step_dir(s, 2, 0, h);
    }
    step_dir(s, 1, 1, h); step_dir(s, 1, 0, h);
    step_dir(s, 0, 1, h); step_dir(s, 0, 0, h);
}

static inline void step_S2(ddnls_t *s, double dt) {
    step_A(s, 0.5 * dt);
    step_B(s, dt);
    step_A(s, 0.5 * dt);
}

static inline void step_Y4(ddnls_t *s, double dt) {
    // Yoshida 4th-order triple jump
    static const double w1 =  1.35120719195965763405;
    static const double w0 = -1.70241438391931526809;
    step_S2(s, w1 * dt);
    step_S2(s, w0 * dt);
    step_S2(s, w1 * dt);
}

static void check_expand(ddnls_t *s) {
    if (s->fixed_box) return;
    int L = s->L, Lz = s->Lz, L2 = s->L2, dim = s->dim;
    const double thr = 1e-24;
    int ex = 0;
    for (int y=s->by0; y<=s->by1; y++) for (int z=s->bz0; z<=s->bz1; z++) {
        int i0=s->bx0*L2+y*Lz+z, i1=s->bx1*L2+y*Lz+z;
        if (s->re[i0]*s->re[i0]+s->im[i0]*s->im[i0] > thr) ex |= 1;
        if (s->re[i1]*s->re[i1]+s->im[i1]*s->im[i1] > thr) ex |= 2;
    }
    for (int x=s->bx0; x<=s->bx1; x++) for (int z=s->bz0; z<=s->bz1; z++) {
        int i0=x*L2+s->by0*Lz+z, i1=x*L2+s->by1*Lz+z;
        if (s->re[i0]*s->re[i0]+s->im[i0]*s->im[i0] > thr) ex |= 4;
        if (s->re[i1]*s->re[i1]+s->im[i1]*s->im[i1] > thr) ex |= 8;
    }
    if (dim == 3) {
      for (int x=s->bx0; x<=s->bx1; x++) for (int y=s->by0; y<=s->by1; y++) {
        int i0=x*L2+y*Lz+s->bz0, i1=x*L2+y*Lz+s->bz1;
        if (s->re[i0]*s->re[i0]+s->im[i0]*s->im[i0] > thr) ex |= 16;
        if (s->re[i1]*s->re[i1]+s->im[i1]*s->im[i1] > thr) ex |= 32;
      }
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

static void observables(const ddnls_t *s, double *H_out, double *S_out, double *m2_out,
                        double *P_out, double *n0_out, double *emax_out) {
    int L=s->L, Lz=s->Lz, L2=s->L2, dim=s->dim;
    int cx=L/2, cy=L/2, cz=Lz/2;
    double H=0, S=0, r1x=0, r1y=0, r1z=0, emax=0;
    for (int x=s->bx0; x<=s->bx1; x++) for (int y=s->by0; y<=s->by1; y++) {
        int o = x*L2 + y*Lz;
        for (int z=s->bz0; z<=s->bz1; z++) {
            int i = o+z;
            double a=s->re[i], b=s->im[i], n=a*a+b*b;
            S += n;
            r1x += n*(x-cx); r1y += n*(y-cy); r1z += n*(z-cz);
            H += s->eps[i]*n;
            if (!s->linear) H += s->beta * (s->sigma_is_2 ? 0.5*n*n : (2.0/(s->sigma+2.0))*pow(n, 0.5*s->sigma+1.0));
            // negative hopping bond (x+1, y+1, z+1)
            if (x < s->bx1) H -= 2.0*(a*s->re[i+L2] + b*s->im[i+L2]);
            if (y < s->by1) H -= 2.0*(a*s->re[i+Lz] + b*s->im[i+Lz]);
            if (dim==3 && z < s->bz1) H -= 2.0*(a*s->re[i+1] + b*s->im[i+1]);
            if (x==1||x==L-2||y==1||y==L-2||(dim==3&&(z==1||z==Lz-2)))
                if (n > emax) emax = n;
        }
    }
    double invS = S>0?1.0/S:0.0;
    double mx=r1x*invS, my=r1y*invS, mz=r1z*invS;
    double m2=0, p2=0;
    for (int x=s->bx0; x<=s->bx1; x++) {
        double dx=(x-cx)-mx;
        for (int y=s->by0; y<=s->by1; y++) {
            double dy=(y-cy)-my; double dxy2=dx*dx+dy*dy;
            int o=x*L2+y*Lz;
            for (int z=s->bz0; z<=s->bz1; z++) {
                int i=o+z;
                double zn=(s->re[i]*s->re[i]+s->im[i]*s->im[i])*invS;
                double dz=(dim==3)?((z-cz)-mz):0.0;
                m2 += (dxy2+dz*dz)*zn;
                p2 += zn*zn;
            }
        }
    }
    int ic=(cx*L+cy)*Lz+cz;
    double n0=(s->re[ic]*s->re[ic]+s->im[ic]*s->im[ic])*invS;
    *H_out=H; *S_out=S; *m2_out=m2; *P_out=p2>0?1.0/p2:0.0; *n0_out=n0; *emax_out=emax*invS;
}

int main(int argc, char **argv) {
    // dim L W beta Linit s_loc dt tmax seed out_file [linear=0] [sigma=2.0] [n_out=120] [fix_eps0=1] [order=4]
    if (argc < 11) {
        fprintf(stderr, "Usage: %s dim L W beta Linit s_loc dt tmax seed out_file [linear] [sigma] [n_out] [fix_eps0] [order]\n", argv[0]);
        return 1;
    }
    ddnls_t s; memset(&s, 0, sizeof(s));
    s.dim = atoi(argv[1]); s.L = atoi(argv[2]); s.W = atof(argv[3]);
    s.beta = atof(argv[4]); int Linit = atoi(argv[5]); double s_loc = atof(argv[6]);
    double dt = atof(argv[7]); double tmax = atof(argv[8]);
    uint64_t seed = strtoull(argv[9], NULL, 10); const char *out_file = argv[10];
    s.linear = argc>11 ? atoi(argv[11]) : 0;
    s.sigma = argc>12 ? atof(argv[12]) : 2.0;
    int n_out = argc>13 ? atoi(argv[13]) : 120;
    int fix_eps0 = argc>14 ? atoi(argv[14]) : 1;
    int order = argc>15 ? atoi(argv[15]) : 4;

    s.sigma_is_2 = (fabs(s.sigma - 2.0) < 1e-12);
    s.Lz = s.dim==3 ? s.L : 1; s.L2 = s.L * s.Lz; s.N = s.L * s.L2;
    s.re = calloc(s.N, sizeof(double)); s.im = calloc(s.N, sizeof(double));
    s.eps = malloc(s.N * sizeof(double));
    rng_t rng; rng_seed(&rng, seed);
    for (int i=0; i<s.N; i++) s.eps[i] = s.W * (rng_uniform(&rng) - 0.5);
    int cx=s.L/2, cy=s.L/2, cz=s.Lz/2;
    if (fix_eps0 && Linit==1) s.eps[(cx*s.L+cy)*s.Lz+cz] = 0.0;
    int half=Linit/2, x0=cx-half, x1=x0+Linit-1, y0=cy-half, y1=y0+Linit-1;
    int z0=s.dim==3?(cz-half):0, z1=s.dim==3?(z0+Linit-1):0;
    for (int x=x0; x<=x1; x++) for (int y=y0; y<=y1; y++) for (int z=z0; z<=z1; z++) {
        int i=(x*s.L+y)*s.Lz+z;
        double ph = (Linit==1) ? 0.0 : (2.0*M_PI*rng_uniform(&rng));
        double amp = sqrt(s_loc);
        s.re[i] = amp * cos(ph); s.im[i] = amp * sin(ph);
    }
    int ip=4;
    s.bx0=x0-ip>1?x0-ip:1; s.bx1=x1+ip<s.L-2?x1+ip:s.L-2;
    s.by0=y0-ip>1?y0-ip:1; s.by1=y1+ip<s.L-2?y1+ip:s.L-2;
    s.bz0=s.dim==3?(z0-ip>1?z0-ip:1):0; s.bz1=s.dim==3?(z1+ip<s.Lz-2?z1+ip:s.Lz-2):0;

    double H, S, m2, P, n0, emax;
    observables(&s, &H, &S, &m2, &P, &n0, &emax);
    s.H0 = H; s.S0 = S;
    FILE *fp = fopen(out_file, "w");
    fprintf(fp, "# DDNLS dim=%d L=%d W=%.4f beta=%.6f Linit=%d s_loc=%.6f dt=%.6f tmax=%.3e seed=%llu lin=%d sig=%.3f ord=%d H0=%.8f S0=%.8f\n",
            s.dim, s.L, s.W, s.beta, Linit, s_loc, dt, tmax, (unsigned long long)seed, s.linear, s.sigma, order, s.H0, s.S0);
    fprintf(fp, "# t m2 P rel_dH rel_dS n0_frac box_size edge_max wall\n");
    fprintf(fp, "%.8e %.10e %.10e %.6e %.6e %.8e %d %.6e %d\n", 0.0, m2, P, 0.0, 0.0, n0, s.bx1-s.bx0+1, emax, 0);

    long long total_steps = (long long)llround(tmax/dt);
    long long *out_steps = malloc((n_out+2)*sizeof(long long));
    int nt=0; long long prev=0;
    for (int k=0; k<=n_out; k++) {
        long long sk = (long long)llround(pow(10.0, log10(tmax)*k/n_out)/dt);
        if (sk>prev && sk<=total_steps) { out_steps[nt++]=sk; prev=sk; }
    }
    if (nt==0 || out_steps[nt-1]<total_steps) out_steps[nt++]=total_steps;
    int check_every = (int)llround(5.0/dt); if (check_every<1) check_every=1;
    int next_check = check_every;
    long long step = 0; double max_dH=0, max_dS=0;
    struct timespec t0, t1; clock_gettime(CLOCK_MONOTONIC, &t0);
    for (int ti=0; ti<nt; ti++) {
        long long tgt = out_steps[ti];
        while (step < tgt) {
            long long ch = tgt - step; if (ch > next_check) ch = next_check;
            if (order == 4) for (long long c=0; c<ch; c++) step_Y4(&s, dt);
            else for (long long c=0; c<ch; c++) step_S2(&s, dt);
            step += ch; next_check -= (int)ch;
            if (next_check <= 0) { check_expand(&s); next_check = check_every; }
        }
        check_expand(&s);
        observables(&s, &H, &S, &m2, &P, &n0, &emax);
        double dH = fabs(H - s.H0) / (fabs(s.H0) + 1.0);
        double dS = fabs(S - s.S0) / s.S0;
        if (dH > max_dH) max_dH = dH;
        if (dS > max_dS) max_dS = dS;
        int bsz = s.bx1-s.bx0+1;
        if (s.by1-s.by0+1>bsz) bsz=s.by1-s.by0+1;
        if (s.dim==3 && s.bz1-s.bz0+1>bsz) bsz=s.bz1-s.bz0+1;
        fprintf(fp, "%.8e %.10e %.10e %.6e %.6e %.8e %d %.6e %d\n",
                step*dt, m2, P, dH, dS, n0, bsz, emax, s.hit_wall);
        fflush(fp);
    }
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double el = (t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
    fprintf(fp, "# elapsed=%.3fs max_dH=%.4e max_dS=%.4e final_box=%dx%dx%d hit_wall=%d\n",
            el, max_dH, max_dS, s.bx1-s.bx0+1, s.by1-s.by0+1, s.bz1-s.bz0+1, s.hit_wall);
    fclose(fp);
    free(out_steps); free(s.re); free(s.im); free(s.eps);
    return 0;
}
