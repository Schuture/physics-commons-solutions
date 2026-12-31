/*
 * sd_1loop_fast.c
 *
 * Production-grade, exact 1-loop (2gamma*, FSR) structure-dependent engine for
 *   e+e- -> pi+pi- gamma
 * using the verified gauge-invariant 2pi 3gamma(*) amplitude H^{mu1 mu2 mu3}(q1, q2, q3; p+, p-)
 * beyond FsQED/GVMD and beyond neutral pseudoscalar poles.
 *
 * Channels (11):
 *   0: pi0            (rho-omega VMD, s/t/u)
 *   1: eta            (U(3) phi_P=40 deg, rr+oo+pp VMD in V1, rho in V2, s/t/u)
 *   2: eta'           (U(3) phi_P=40 deg, rr+oo+pp VMD in V1, rho in V2, s/t/u)
 *   3: f0(500)/sigma  (scalar pole -> rho0 gamma, VMD, s/t/u)
 *   4: f0(980)        (scalar pole -> rho0 gamma, VMD, s/t/u)
 *   5: f1(1285)       (HKZ 2307.14413 3-multiplet VMD, s-chan)
 *   6: f1'(1420)      (HKZ U(3) theta_A=62 deg, s-chan)
 *   7: a1^0(1260)     (exact I=1 x I=0 rho-omega, s-chan)
 *   8: f2(1270)       (helicity-2, PDG 2026, s-chan)
 *   9: ChPT_pol       (O(p^4) L9+L10, COMPASS 4.0e-4 fm^3, VMD, s-chan + t/u pion-pole box)
 *  10: pi_box_EH      (low-energy scalar-QED EH limit -> rho0, VMD, s-chan; EFT-scale diagnostic)
 *
 * Speedup (~500x vs sd_1loop_2pi3g.c):
 *   For t/u channels (P, S, ChPT_pol), precomputes the exact 4x4x4 coefficient tensor
 *     N(l) = sum_{a,b,c} C[a][b][c] l^a (km - l)^b (K2 - l)^c + m_e sum_{a,c} D[a][c] l^a (K2 - l)^c
 *   once per phase-space point! Gives exact analytic f0 and f2 (zero 24-cell calls inside loop),
 *   and reuses (0,0) and (0,M_rho) Cheng-Wu integrals across pi0/eta/eta' VMD terms.
 *
 * Modes:
 *   ./sd_1loop_fast --selftest         : verify C[a][b][c] vs direct mmul, KPPR pi0->ee, CW vs massive, grid/eps conv
 *   ./sd_1loop_fast --run N Ns Ntu eps : full 4-scenario MC + CSV distributions + JSON summary
 *   ./sd_1loop_fast --scan N           : model-uncertainty sensitivity scan on KLOE-LA and KLOE-SA
 *
 * Compile: gcc -O3 -Wall -Wno-unused-function -o sd_1loop_fast sd_1loop_fast.c -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <stdint.h>

static const double PI = 3.14159265358979323846;
static const double ALPHA = 1.0 / 137.03599908;
static const double ME_VAL = 0.00051099895;
static const double MPI_VAL = 0.13957039;
static const double M_MU_VAL = 0.1056583755;
static const double GEV2_TO_NB = 389379.3721;

/* Mutable parameters for --scan model variations */
static double M_RHO = 0.77511, G_RHO = 0.1491;
static double M_RHO1 = 1.465,  G_RHO1 = 0.400;
static double M_RHO2 = 1.720,  G_RHO2 = 0.250;
static double M_OM  = 0.78266, G_OM  = 0.00868;
static double M_PHI = 1.019460, G_PHI = 0.004249;
static double G_RPP = 5.98,    G_RG  = 4.96;
static double M_V_SCALE = 1.0; /* multiplies VMD masses in sensitivity scan */

static const double M_PI0 = 0.1349768, G_PI0 = 7.81e-9,  F_PI0 = 0.2739;
static const double M_ETA = 0.547862,  G_ETA = 1.31e-6,  F_ETA = 0.2738;
static const double CRR_ETA = 1.1801,  COO_ETA = 0.1311, CPP_ETA = -0.3112;
static const double M_ETAP= 0.95778,   G_ETAP= 0.188e-3, F_ETAP= 0.3438;
static const double CRR_ETAP = 0.6731, COO_ETAP = 0.0748, CPP_ETAP = 0.2521;

static double M_SIG = 0.450, G_SIG = 0.500, F1_SIG = 0.3005;
static double BR_RHO_SG = 1.9e-5; /* SND hep-ex/0205068: B(rho0->sigma g->pi0pi0g) = (1.9 +0.9-0.8 +-0.4)e-5 */
static double G_RSG = 0.78671;    /* data-constrained g_{rho sigma gamma} [GeV^-1], initialized in init_tables() */
static double M_F0  = 0.990, G_F0  = 0.050, F1_F0  = 0.0865;
static double M_F1  = 1.2818, G_F1 = 0.0230;
static double M_F1P = 1.4263, G_F1P= 0.0545;
static double M_A1  = 1.230,  G_A1 = 0.420;
static double CS_F1 = 0.95, CA1_F1 = -0.16, CA2_F1 = 0.47;
static double M_F2  = 1.2754, G_F2 = 0.1866, G_F2GG = 0.2492;
static double C_POL = 0.022826; /* COMPASS 4.0e-4 fm^3 */
static int S_SIGN_SWITCH = 1;   /* overall sign of S/T/A relative to Born fixed by g_rpp/g_rg > 0 */

#define NCH 11
static const char *CH_NAME[NCH] = {
    "pi0", "eta", "eta'", "f0(500)", "f0(980)",
    "f1(1285)", "f1'(1420)", "a1^0(1260)", "f2(1270)",
    "ChPT_pol", "pi_box_EH"
};

typedef double complex cplx;
typedef struct { double v[4]; } vec4;
typedef struct { cplx v[4]; } cvec4;
typedef struct { cplx m[4][4]; } mat4;
typedef struct { cplx C[4][4][4], D[4][4]; } lin3_form;

static const double GM[4] = {1.0, -1.0, -1.0, -1.0};
static mat4 GAM[4], GAM_LO[4];
static double EPS[4][4][4][4];
static cvec4 E24[24];
/* Exact 15-node degree<=4 2D polynomial basis on (u,v): nodes (i/4, j/4), i+j<=4 */
static int P15_A[15], P15_B[15];
static double P15_U[15], P15_V[15], V15_INV[15][15];

static void init_p15(void) {
    int idx = 0;
    for (int d=0; d<=4; d++) for (int a=0; a<=d; a++) {
        int b = d - a;
        P15_A[idx] = a; P15_B[idx] = b;
        P15_U[idx] = a * 0.25; P15_V[idx] = b * 0.25;
        idx++;
    }
    double M[15][30]; memset(M, 0, sizeof(M));
    for (int r=0; r<15; r++) {
        for (int c=0; c<15; c++)
            M[r][c] = pow(P15_U[r], P15_A[c]) * pow(P15_V[r], P15_B[c]);
        M[r][15+r] = 1.0;
    }
    for (int col=0; col<15; col++) {
        int piv = col;
        for (int r=col+1; r<15; r++) if (fabs(M[r][col]) > fabs(M[piv][col])) piv = r;
        if (piv != col) for (int j=0; j<30; j++) { double t=M[col][j]; M[col][j]=M[piv][j]; M[piv][j]=t; }
        double d = M[col][col];
        for (int j=0; j<30; j++) M[col][j] /= d;
        for (int r=0; r<15; r++) if (r != col) {
            double f = M[r][col];
            for (int j=0; j<30; j++) M[r][j] -= f * M[col][j];
        }
    }
    for (int r=0; r<15; r++) for (int c=0; c<15; c++) V15_INV[r][c] = M[r][15+c];
}

static inline double dot4(vec4 a, vec4 b) { return a.v[0]*b.v[0]-a.v[1]*b.v[1]-a.v[2]*b.v[2]-a.v[3]*b.v[3]; }
static inline vec4 add4(vec4 a, vec4 b) { return (vec4){{a.v[0]+b.v[0],a.v[1]+b.v[1],a.v[2]+b.v[2],a.v[3]+b.v[3]}}; }
static inline vec4 sub4(vec4 a, vec4 b) { return (vec4){{a.v[0]-b.v[0],a.v[1]-b.v[1],a.v[2]-b.v[2],a.v[3]-b.v[3]}}; }
static inline vec4 neg4(vec4 a) { return (vec4){{-a.v[0],-a.v[1],-a.v[2],-a.v[3]}}; }
static inline vec4 scl4(double c, vec4 a) { return (vec4){{c*a.v[0],c*a.v[1],c*a.v[2],c*a.v[3]}}; }
static inline cvec4 cadd4(cvec4 a, cvec4 b) { return (cvec4){{a.v[0]+b.v[0],a.v[1]+b.v[1],a.v[2]+b.v[2],a.v[3]+b.v[3]}}; }
static inline cvec4 csub4(cvec4 a, cvec4 b) { return (cvec4){{a.v[0]-b.v[0],a.v[1]-b.v[1],a.v[2]-b.v[2],a.v[3]-b.v[3]}}; }
static inline cvec4 to_c(vec4 a) { return (cvec4){{a.v[0],a.v[1],a.v[2],a.v[3]}}; }
static inline double vec3_mag(vec4 a) { return sqrt(a.v[1]*a.v[1]+a.v[2]*a.v[2]+a.v[3]*a.v[3]); }
static inline double vec3_pt(vec4 a)  { return sqrt(a.v[1]*a.v[1]+a.v[2]*a.v[2]); }
static inline double vec3_cos(vec4 a) { double p=vec3_mag(a); return p>0 ? a.v[3]/p : 0.0; }

static double g_rsg_from_br(double M_s, double G_s, double br_target, int prop_mode);

static void init_tables(void) {
    for (int m=0;m<4;m++) memset(&GAM[m], 0, sizeof(mat4));
    GAM[0].m[0][2]=1; GAM[0].m[1][3]=1; GAM[0].m[2][0]=1; GAM[0].m[3][1]=1;
    GAM[1].m[0][3]=1; GAM[1].m[1][2]=1; GAM[1].m[2][1]=-1; GAM[1].m[3][0]=-1;
    GAM[2].m[0][3]=-I; GAM[2].m[1][2]=I; GAM[2].m[2][1]=I; GAM[2].m[3][0]=-I;
    GAM[3].m[0][2]=1; GAM[3].m[1][3]=-1; GAM[3].m[2][0]=-1; GAM[3].m[3][1]=1;
    for (int m=0;m<4;m++) for (int i=0;i<4;i++) for (int j=0;j<4;j++)
        GAM_LO[m].m[i][j] = GM[m]*GAM[m].m[i][j];
    memset(EPS, 0, sizeof(EPS));
    for (int a=0;a<4;a++) for (int b=0;b<4;b++) if (b!=a)
    for (int c=0;c<4;c++) if (c!=a&&c!=b) {
        int d=6-a-b-c, arr[4]={a,b,c,d}, inv=0;
        for (int i=0;i<4;i++) for (int j=i+1;j<4;j++) if (arr[i]>arr[j]) inv++;
        EPS[a][b][c][d] = (inv%2==0) ? 1.0 : -1.0;
    }
    int idx=0;
    for (int i=0;i<4;i++) for (int s=-1;s<=1;s+=2) {
        E24[idx]=(cvec4){{0,0,0,0}}; E24[idx].v[i]=(i==0)?(I*s):s; idx++;
    }
    for (int s0=-1;s0<=1;s0+=2) for (int s1=-1;s1<=1;s1+=2)
    for (int s2=-1;s2<=1;s2+=2) for (int s3=-1;s3<=1;s3+=2)
        E24[idx++] = (cvec4){{0.5*I*s0, 0.5*s1, 0.5*s2, 0.5*s3}};
    init_p15();
    G_RSG = g_rsg_from_br(M_SIG, G_SIG, BR_RHO_SG, 0);
}

static inline mat4 mmul(mat4 a, mat4 b) {
    mat4 c;
    for (int i=0;i<4;i++) for (int j=0;j<4;j++) {
        cplx s=0; for (int k=0;k<4;k++) s += a.m[i][k]*b.m[k][j];
        c.m[i][j] = s;
    }
    return c;
}
static inline mat4 mzero(void) { mat4 r; memset(&r, 0, sizeof(r)); return r; }
static inline void macc(mat4 *a, cplx c, mat4 b) {
    for (int i=0;i<4;i++) for (int j=0;j<4;j++) a->m[i][j] += c*b.m[i][j];
}
static inline mat4 slash_c(cvec4 p, double m) {
    mat4 r;
    for (int i=0;i<4;i++) for (int j=0;j<4;j++) {
        cplx s = (i==j)?m:0.0;
        for (int mu=0;mu<4;mu++) s += (GM[mu]*p.v[mu])*GAM[mu].m[i][j];
        r.m[i][j] = s;
    }
    return r;
}
static inline mat4 slash_r(vec4 p, double m) { return slash_c(to_c(p), m); }
static inline mat4 dirac_bar(mat4 a) {
    mat4 ad;
    for (int i=0;i<4;i++) for (int j=0;j<4;j++) ad.m[i][j] = conj(a.m[j][i]);
    return mmul(mmul(GAM[0], ad), GAM[0]);
}

/* Gauss-Legendre on [0,1] */
static double gl_x[65][65], gl_w[65][65];
static int gl_done[65];
static void get_gl(int n, double *x, double *w) {
    if (!gl_done[n]) {
        int m = (n+1)/2;
        for (int i=0;i<m;i++) {
            double z = cos(PI*(i+0.75)/(n+0.5)), pp=1.0;
            for (int it=0;it<50;it++) {
                double p1=1.0, p2=0.0;
                for (int j=0;j<n;j++) { double p3=p2; p2=p1; p1=((2.0*j+1.0)*z*p2-j*p3)/(j+1.0); }
                pp = n*(z*p1-p2)/(z*z-1.0);
                double z1 = z; z -= p1/pp;
                if (fabs(z-z1) < 1e-15) break;
            }
            double wi = 2.0/((1.0-z*z)*pp*pp);
            gl_x[n][i]=0.5*(1.0-z); gl_x[n][n-1-i]=0.5*(1.0+z);
            gl_w[n][i]=0.5*wi;      gl_w[n][n-1-i]=0.5*wi;
        }
        gl_done[n]=1;
    }
    memcpy(x, gl_x[n], n*sizeof(double));
    memcpy(w, gl_w[n], n*sizeof(double));
}

/* 6-resonance BW pion VFF (Carloni Calame et al. 2603.28621 Table 1) */
static cplx F_pi_V(double q2) {
    static const double mv[6] = {0.75518,0.78181,1.01947,1.3199,1.7322,2.2184};
    static const double gv[6] = {0.13962,0.0071726,0.0048770,0.69894,0.32002,0.12350};
    static const double cv[6] = {1.0,0.0075,0.00074,0.2395,0.0876,0.0064};
    static const double ph[6] = {0.0,1.67601,5.5833,3.0948,0.5447,-0.2988};
    cplx num=0, den=0;
    for (int i=0;i<6;i++) {
        cplx ci = cv[i]*cexp(I*ph[i]), L2 = mv[i]*mv[i] - I*mv[i]*gv[i];
        num += ci*L2/(L2-q2); den += ci;
    }
    return num/den;
}

static inline cvec4 rho_current(vec4 pp, vec4 pm) {
    vec4 P = add4(pp, pm); double s = dot4(P, P), Gam = 0;
    if (s > 4*MPI_VAL*MPI_VAL)
        Gam = G_RHO*(M_RHO*M_RHO/s)*pow((s-4*MPI_VAL*MPI_VAL)/(M_RHO*M_RHO-4*MPI_VAL*MPI_VAL), 1.5);
    cplx f = -I*G_RPP / (s - M_RHO*M_RHO + I*M_RHO*Gam);
    vec4 r = sub4(pp, pm);
    return (cvec4){{f*r.v[0], f*r.v[1], f*r.v[2], f*r.v[3]}};
}

static void quad_JK(double a, cplx b, cplx c, int max_k, cplx *I1, cplx *I2, cplx *KL) {
    cplx disc = csqrt(b*b - 4.0*a*c);
    /* Numerically stable Vieta roots (avoids catastrophic cancellation when |a c| << |b|^2!):
     * Pick sign of disc aligned with b so |b + sgn*disc| is maximal; keep r1 - r2 = +disc/a! */
    cplx r1, r2;
    if (creal(conj(b)*disc) >= 0.0) {
        r2 = -(b + disc) / (2.0*a);
        r1 = (cabs(r2) > 0.0) ? (c / (a * r2)) : 0.0;
    } else {
        r1 = (-b + disc) / (2.0*a);
        r2 = (cabs(r1) > 0.0) ? (c / (a * r1)) : 0.0;
    }
    /* Guard against upward recurrence overflow when a root lies far outside [0,1] (smooth integrand!) */
    if (cabs(r1) > 2.0 || cabs(r2) > 2.0 || cabs(disc) < 1e-12*fmax(1.0, a) || cabs(r1) < 1e-300 || cabs(r2) < 1e-300) {
        double xt[16], wt[16]; get_gl(16, xt, wt);
        for (int k=0; k<=max_k; k++) { I1[k]=0; if (I2) I2[k]=0; if (KL) KL[k]=0; }
        for (int it=0; it<16; it++) {
            double t=xt[it], w=wt[it];
            cplx D = (a*t + b)*t + c;
            cplx invD = w / D, invD2 = invD / D, lnD = w * clog(D);
            double tk = 1.0;
            for (int k=0; k<=max_k; k++) {
                I1[k] += tk * invD;
                if (I2) I2[k] += tk * invD2;
                if (KL) KL[k] += tk * lnD;
                tk *= t;
            }
        }
        return;
    }
    cplx l1m1 = clog(1.0-r1), lmr1 = clog(-r1);
    cplx l1m2 = clog(1.0-r2), lmr2 = clog(-r2);
    cplx A1[9], A2[9];
    A1[0] = l1m1 - lmr1; A2[0] = l1m2 - lmr2;
    for (int k=1; k<=max_k+1; k++) { A1[k]=1.0/k+r1*A1[k-1]; A2[k]=1.0/k+r2*A2[k-1]; }
    for (int k=0; k<=max_k; k++) I1[k] = (A1[k] - A2[k]) / (a*(r1 - r2));
    if (I2) {
        cplx B1[9], B2[9];
        B1[0] = -1.0/(r1*(1.0-r1)); B2[0] = -1.0/(r2*(1.0-r2));
        for (int k=1; k<=max_k; k++) { B1[k]=A1[k-1]+r1*B1[k-1]; B2[k]=A2[k-1]+r2*B2[k-1]; }
        cplx dd = a*(r1 - r2);
        cplx inv_d2 = 1.0/(dd*dd);
        for (int k=0; k<=max_k; k++) I2[k] = inv_d2*(B1[k] + B2[k] - 2.0*a*I1[k]);
    }
    if (KL) {
        double lna = log(a);
        for (int k=0; k<=max_k; k++) KL[k] = (lna + l1m1 + l1m2 - A1[k+1] - A2[k+1]) / (k + 1.0);
    }
}

static void cw_x2_J(int max_p, double S0, cplx A, cplx B, cplx J[6][3]) {
    cplx d = A*S0 - B;
    cplx lnA = clog(A), lnS0 = log(S0), lnB = clog(B);
    J[0][2] = 1.0/(A*B);
    J[1][1] = (lnA + lnS0 - lnB)/d;
    for (int p=2; p<=max_p+1; p++) J[p][0] = 1.0/((p-1.0)*pow(S0, p-1));
    for (int p=2; p<=max_p; p++) J[p][1] = (A*J[p-1][1] - J[p][0])/d;
    for (int p=1; p<=max_p; p++) J[p][2] = (A*J[p-1][2] - J[p][1])/d;
}

static void c_eps_ab(cvec4 a, cvec4 b, cplx out[4][4]) {
    cplx al[4], bl[4];
    for (int i=0;i<4;i++) { al[i]=GM[i]*a.v[i]; bl[i]=GM[i]*b.v[i]; }
    for (int m=0;m<4;m++) for (int n=0;n<4;n++) {
        cplx s=0;
        if (m!=n) for (int r=0;r<4;r++) if (r!=m&&r!=n) { int t=6-m-n-r; s+=EPS[m][n][r][t]*al[r]*bl[t]; }
        out[m][n]=s;
    }
}
static void c_TS1(cvec4 qa, cvec4 qb, cplx out[4][4]) {
    cplx qab = 0; for (int i=0;i<4;i++) qab += GM[i]*qa.v[i]*qb.v[i];
    for (int m=0;m<4;m++) for (int n=0;n<4;n++) out[m][n] = ((m==n)?qab*GM[m]:0.0) - qb.v[m]*qa.v[n];
}
static void c_TA(cvec4 q1, cvec4 q2, cplx Ta1[4][4][4], cplx Ta2[4][4][4], cplx Ts[4][4][4]) {
    cplx q12=0, q22=0; for (int i=0;i<4;i++) { q12+=GM[i]*q1.v[i]*q1.v[i]; q22+=GM[i]*q2.v[i]*q2.v[i]; }
    cplx eab[4][4]; c_eps_ab(q1, q2, eab);
    cplx q1l[4], q2l[4]; for (int i=0;i<4;i++) { q1l[i]=GM[i]*q1.v[i]; q2l[i]=GM[i]*q2.v[i]; }
    for (int m=0;m<4;m++) for (int n=0;n<4;n++) for (int a=0;a<4;a++) {
        Ta1[m][n][a] = eab[m][n]*(q1.v[a]-q2.v[a]);
        cplx eq2=0, eq1=0;
        if (a!=m&&a!=n&&m!=n) { int b=6-a-m-n; eq2=EPS[a][m][n][b]*q2l[b]; eq1=EPS[a][m][n][b]*q1l[b]; }
        cplx t1p = eab[a][n]*q1.v[m] + eab[a][m]*q2.v[n];
        cplx t1m = eab[a][n]*q1.v[m] - eab[a][m]*q2.v[n];
        Ta2[m][n][a] = 0.5*(t1p + eq2*q12 + eq1*q22);
        Ts[m][n][a]  = 0.5*(t1m + eq2*q12 - eq1*q22);
    }
}
static void c_TT_hel2(cvec4 q1, cvec4 q2, cplx out[4][4][4][4]) {
    cplx q12=0; for (int i=0;i<4;i++) q12+=GM[i]*q1.v[i]*q2.v[i];
    for (int m=0;m<4;m++) for (int n=0;n<4;n++) {
        double gmn=(m==n)?GM[m]:0.0;
        for (int a=0;a<4;a++) for (int b=0;b<4;b++) {
            double gma=(m==a)?GM[m]:0.0, gnb=(n==b)?GM[n]:0.0, gmb=(m==b)?GM[m]:0.0, gna=(n==a)?GM[n]:0.0;
            out[m][n][a][b] = q12*(gma*gnb+gmb*gna) - q2.v[m]*(q1.v[a]*gnb+q1.v[b]*gna)
                            - q1.v[n]*(q2.v[a]*gmb+q2.v[b]*gma) + gmn*(q1.v[a]*q2.v[b]+q1.v[b]*q2.v[a]);
        }
    }
}

/* Precompute exact bilinear-linear form:
 *   N(l) = sum_{a,b,c} C[a][b][c] l^a (k_lep - l)^b (K2 - l)^c + m_e * sum_{a,c} D[a][c] l^a (K2 - l)^c
 * where V1^{m r}(l) = sum_a E1[a][m][r] l^a, and V2^n(q2) = sum_c E2[c][n] q2^c! */
static void build_lin3_form(cplx pre, const cplx E1[4][4][4], const cplx E2[4][4],
                            const mat4 W[4], lin3_form *F) {
    memset(F, 0, sizeof(lin3_form));
    for (int a=0;a<4;a++) for (int c=0;c<4;c++) {
        mat4 sl2 = mzero();
        for (int n=0;n<4;n++) if (cabs(E2[c][n])>1e-30) macc(&sl2, E2[c][n], GAM_LO[n]);
        for (int r=0;r<4;r++) {
            mat4 sl1 = mzero(); int nz=0;
            for (int m=0;m<4;m++) if (cabs(E1[a][m][r])>1e-30) { macc(&sl1, E1[a][m][r], GAM_LO[m]); nz=1; }
            if (!nz) continue;
            mat4 Wsl1 = mmul(sl1, W[r]);
            /* m_e term (D[a][c]) = Tr[ sl2 * sl1 * W[r] ] */
            cplx d_ac = 0;
            for (int i=0;i<4;i++) for (int j=0;j<4;j++) d_ac += sl2.m[i][j]*Wsl1.m[j][i];
            F->D[a][c] += pre * d_ac;
            /* b term (C[a][b][c]) = Tr[ sl2 * GAM_LO[b] * sl1 * W[r] ] */
            for (int b=0;b<4;b++) {
                mat4 tmp = mmul(sl2, GAM_LO[b]);
                cplx c_abc = 0;
                for (int i=0;i<4;i++) for (int j=0;j<4;j++) c_abc += tmp.m[i][j]*Wsl1.m[j][i];
                F->C[a][b][c] += pre * c_abc;
            }
        }
    }
}

/* Exact analytic f0(P) and f2(P) (24-cell spherical average: <l~^a l~^b> = -(g^{ab}/4) r^2) in ~100 ns!
 * For N(l~+P) = C_{abc} (P+l~)^a (k-P-l~)^b (K2-P-l~)^c + m_e D_{ac} (P+l~)^a (K2-P-l~)^c:
 *   f0(P) = C_{abc} P^a (k-P)^b (K2-P)^c + m_e D_{ac} P^a (K2-P)^c
 *   f2(P) = -(1/4) sum_{a,b} g^{aa} [ -C_{aac} (K2-P)^c - C_{aba} (k-P)^b + C_{baa} P^a ]
 *           -(1/4) m_e sum_a g^{aa} (-D_{aa})
 * Wait verify signs of quadratic terms in l~:
 *   (P+l~)^a (k-P-l~)^b (K2-P-l~)^c has l~^2 terms:
 *     - l~^a l~^b (K2-P)^c
 *     - l~^a (k-P)^b l~^c
 *     + P^a l~^b l~^c
 *   With <l~^x l~^y> = -(g^{xy}/4) r^2:
 *     f2(P) = +(1/4) sum_x g^{xx} [ C_{xxc}(K2-P)^c + C_{xbx}(k-P)^b - C_{axx} P^a + m_e D_{xx} ]! */
static inline void eval_lin3_f02(const lin3_form *F, vec4 k_lep, vec4 K2, vec4 P, cplx *f0, cplx *f2) {
    double v0[4], v1[4], v2[4];
    for (int i=0;i<4;i++) { v0[i]=P.v[i]; v1[i]=k_lep.v[i]-P.v[i]; v2[i]=K2.v[i]-P.v[i]; }
    cplx s0 = 0.0, s2 = 0.0;
    for (int a=0;a<4;a++) {
        double g = GM[a];
        s2 += ME_VAL * g * F->D[a][a];
        for (int c=0;c<4;c++) {
            s0 += ME_VAL * F->D[a][c] * v0[a] * v2[c];
            s2 += g * (F->C[a][a][c]*v2[c] + F->C[a][c][a]*v1[c] - F->C[c][a][a]*v0[c]);
        }
        for (int b=0;b<4;b++) {
            double v01 = v0[a]*v1[b];
            for (int c=0;c<4;c++) s0 += F->C[a][b][c] * v01 * v2[c];
        }
    }
    *f0 = s0;
    *f2 = 0.25 * s2;
}

/* Specialized ChPT t-channel pion-pole box: V2^n(q2) = (v_const + sgn_l * q2)^n, where q2 = Q - l!
 * So E2[c][n] = sgn_l * delta_{cn}, plus constant term v_const^n (evaluated as a separate E2_0)! */
static void build_lin3_chpt(cplx pre, const cplx E1[4][4][4], vec4 v_const, double sgn_l,
                            const mat4 W[4], lin3_form *F_lin, cplx C0[4][4], cplx D0[4]) {
    cplx E2[4][4]; memset(E2, 0, sizeof(E2));
    for (int c=0;c<4;c++) E2[c][c] = sgn_l;
    build_lin3_form(pre, E1, E2, W, F_lin);
    /* Constant part: v_const^n GAM_LO[n] */
    mat4 sl2 = mzero();
    for (int n=0;n<4;n++) macc(&sl2, v_const.v[n], GAM_LO[n]);
    memset(C0, 0, sizeof(cplx)*16); memset(D0, 0, sizeof(cplx)*4);
    for (int a=0;a<4;a++) for (int r=0;r<4;r++) {
        mat4 sl1 = mzero(); int nz=0;
        for (int m=0;m<4;m++) if (cabs(E1[a][m][r])>1e-30) { macc(&sl1, E1[a][m][r], GAM_LO[m]); nz=1; }
        if (!nz) continue;
        mat4 Wsl1 = mmul(sl1, W[r]);
        cplx d_a = 0; for (int i=0;i<4;i++) for (int j=0;j<4;j++) d_a += sl2.m[i][j]*Wsl1.m[j][i];
        D0[a] += pre * d_a;
        for (int b=0;b<4;b++) {
            mat4 tmp = mmul(sl2, GAM_LO[b]);
            cplx c_ab = 0; for (int i=0;i<4;i++) for (int j=0;j<4;j++) c_ab += tmp.m[i][j]*Wsl1.m[j][i];
            C0[a][b] += pre * c_ab;
        }
    }
}
static inline void eval_lin3_chpt_f02(const lin3_form *Fl, const cplx C0[4][4], const cplx D0[4],
                                      vec4 k_lep, vec4 Q, vec4 P, cplx *f0, cplx *f2) {
    cplx f0a, f2a; eval_lin3_f02(Fl, k_lep, Q, P, &f0a, &f2a);
    cplx s0 = f0a, s2 = f2a;
    for (int a=0;a<4;a++) {
        s0 += ME_VAL * D0[a] * P.v[a];
        s2 += 0.25 * GM[a] * (-C0[a][a]); /* (P+l~)^a (k-P-l~)^b -> -l~^a l~^b -> -( -g^{ab}/4 ) = +g^{ab}/4? Check: -( -g/4 ) = +g/4! */
        for (int b=0;b<4;b++) s0 += C0[a][b] * P.v[a] * (k_lep.v[b] - P.v[b]);
    }
    /* Fix sign of s2 for C0: (P+l~)^a (k-P-l~)^b has -l~^a l~^b -> -(-g^{ab}/4) = +g^{ab}/4! */
    s2 = f2a;
    for (int a=0;a<4;a++) s2 += 0.25 * GM[a] * C0[a][a];
    *f0 = s0; *f2 = s2;
}

/* Build E1[a][m][r] for V1^{m r}(l, q3_in) = sum_a E1[a][m][r] l^a */
static void build_E1_V1(int type, vec4 q3_in, cplx E1[4][4][4]) {
    memset(E1, 0, sizeof(cplx)*64);
    for (int a=0;a<4;a++) {
        cvec4 ea = {{0,0,0,0}}; ea.v[a] = 1.0;
        cplx M[4][4];
        if (type == 0) c_eps_ab(ea, to_c(q3_in), M);
        else           c_TS1(ea, to_c(q3_in), M);
        for (int m=0;m<4;m++) for (int r=0;r<4;r++) E1[a][m][r] = M[m][r];
    }
}
static void build_E2_V2(int type, vec4 mP, cvec4 Jrho_lo, cplx E2[4][4]) {
    memset(E2, 0, sizeof(cplx)*16);
    for (int c=0;c<4;c++) {
        cvec4 ec = {{0,0,0,0}}; ec.v[c] = 1.0;
        cplx M[4][4];
        if (type == 0) c_eps_ab(ec, to_c(mP), M);
        else           c_TS1(ec, to_c(mP), M);
        for (int n=0;n<4;n++) for (int s=0;s<4;s++) E2[c][n] += M[n][s] * Jrho_lo.v[s];
    }
}

/* Fast generic 4-pt box evaluator (handles BOTH K_ext = q3 for P/S AND K_ext = pm+q3/pp+q3 for ChPT_pol!)
 * Integrates D1=(l-km)^2-me^2, D2=l^2-M1^2, D3=(Q-l)^2-M2^2, D4=(l-K_ext)^2-MX^2! */
typedef void (*f02_fn)(const void *ctx, vec4 P, cplx *f0, cplx *f2);

static cplx box_massive_gen(f02_fn fn, const void *ctx, double M1, double G1, double M2, double G2,
                            double MX, double GX, vec4 km, vec4 Q, vec4 K_ext, int Nu, int Nv) {
    double s = dot4(Q, Q), Ke2 = dot4(K_ext, K_ext), QmK2 = dot4(sub4(Q, K_ext), sub4(Q, K_ext));
    double kmg = 2.0*dot4(km, K_ext) - Ke2; /* = m_e^2 - (km - K_ext)^2 */
    cplx m1c = M1*M1 - I*M1*G1, m2c = M2*M2 - I*M2*G2, mxc = MX*MX - I*MX*GX;
    double us_r[64], wu_r[64], vs_r[64], wv_r[64];
    get_gl(Nu, us_r, wu_r); get_gl(Nv, vs_r, wv_r);
    double tn[4] = {0.0, 1.0/3.0, 2.0/3.0, 1.0};
    double Vinv4[4][4] = {{1,0,0,0},{-5.5,9,-4.5,1},{9,-22.5,18,-4.5},{-4.5,13.5,-13.5,4.5}};
    cplx tot = 0;
    for (int iu=0;iu<Nu;iu++) {
        double u = us_r[iu]*us_r[iu]*us_r[iu], wu = wu_r[iu]*3.0*us_r[iu]*us_r[iu];
        double w1 = 1.0 - u;
        for (int iv=0;iv<Nv;iv++) {
            double v = vs_r[iv]*vs_r[iv], wv = wv_r[iv]*2.0*vs_r[iv];
            double w2 = w1*(1.0 - v), x1 = u, x4 = w1*v;
            /* Delta = x1^2 m_e^2 + x2 m1^2 + x3 m2^2 + x4 mx^2 - x2 x3 s + x1 x4 kmg - x2 x4 Ke2 - x3 x4 QmK2 */
            double a = w2*w2*s;
            cplx b = w2*(-w2*s + x4*(QmK2 - Ke2) + m1c - m2c);
            cplx cc = x1*x1*ME_VAL*ME_VAL + x1*x4*kmg - w2*x4*QmK2 + w2*m2c + x4*mxc - 1e-18*I*fmax(s, 1.0);
            cplx I1[5], I2[5];
            quad_JK(a, b, cc, 3, I1, I2, NULL);
            cplx f0[4], f2[4];
            for (int it=0;it<4;it++) {
                vec4 Pt = add4(add4(scl4(x1, km), scl4(x4, K_ext)), scl4(w2*(1.0-tn[it]), Q));
                fn(ctx, Pt, &f0[it], &f2[it]);
            }
            cplx val = 0;
            for (int k=0;k<4;k++) {
                cplx c0=0, c2=0;
                for (int it=0;it<4;it++) { c0 += Vinv4[k][it]*f0[it]; c2 += Vinv4[k][it]*f2[it]; }
                val += c0*I2[k] + 2.0*c2*I1[k];
            }
            tot += wu * wv * (w1*w1*(1.0-v)) * val;
        }
    }
    return tot;
}

static cplx box_cw_gen(f02_fn fn, const void *ctx, int mode, double M_v, double G_v,
                       double MX, double GX, vec4 km, vec4 Q, vec4 K_ext,
                       int Ny, int Nx, double eps_reg) {
    double s = dot4(Q, Q), Ke2 = dot4(K_ext, K_ext), QmK2 = dot4(sub4(Q, K_ext), sub4(Q, K_ext));
    double kmg = 2.0*dot4(km, K_ext) - Ke2;
    cplx mvc = M_v*M_v - I*M_v*G_v, mxc = MX*MX - I*MX*GX;
    cplx sc = s + I*eps_reg*s, mve = mvc - I*eps_reg*s, mxe = mxc - I*eps_reg*s;
    double ys_r[64], wy_r[64], us_r[64], wu_r[64];
    get_gl(Ny, ys_r, wy_r); get_gl(Nx, us_r, wu_r);
    double zs[4] = {0.0, 1.0/3.0, 2.0/3.0, 1.0};
    double Vinv4[4][4] = {{1,0,0,0},{-5.5,9,-4.5,1},{9,-22.5,18,-4.5},{-4.5,13.5,-13.5,4.5}};
    double mv2 = M_v*M_v, mx2 = MX*MX;
    cplx tot = 0;

    for (int iy=0;iy<Ny;iy++) {
        double y1 = ys_r[iy]*ys_r[iy], wy = wy_r[iy]*2.0*ys_r[iy], y4 = 1.0 - y1;
        double pts[8]; int np = 0;
        pts[np++] = 0.0;
        if (fabs(s - mv2) > 1e-12) {
            double xc = (mode==0) ? (y4*(mx2-Ke2)/(s-mv2)) : (y4*(mx2-QmK2)/(s-mv2));
            if (xc > 1e-6 && xc < 50.0) pts[np++] = xc;
        }
        double qa = mv2;
        double qb = (mode==0) ? (mv2 + y4*(mx2 - QmK2)) : (mv2 + y4*(mx2 - Ke2));
        double qc = y1*y1*ME_VAL*ME_VAL + y1*y4*kmg + y4*mx2;
        if (qa > 1e-12) {
            double disc = qb*qb - 4.0*qa*qc;
            if (disc >= 0.0) {
                double sd = sqrt(disc), r1 = (-qb-sd)/(2*qa), r2 = (-qb+sd)/(2*qa);
                if (r1>1e-6 && r1<50.0 && np<6) pts[np++]=r1;
                if (r2>1e-6 && r2<50.0 && np<6) pts[np++]=r2;
            }
        } else if (fabs(qb) > 1e-12) {
            double r1 = -qc/qb; if (r1>1e-6 && r1<50.0 && np<6) pts[np++]=r1;
        }
        pts[np++] = 1.0;
        for (int i=0;i<np-1;i++) for (int j=i+1;j<np;j++) if (pts[j]<pts[i]) { double t=pts[i]; pts[i]=pts[j]; pts[j]=t; }
        int np2=1; for (int i=1;i<np;i++) if (pts[i]-pts[np2-1]>1e-7) pts[np2++]=pts[i]; np=np2;

        for (int seg=0; seg<np; seg++) {
            for (int ix=0; ix<Nx; ix++) {
                double x, wx;
                if (seg < np-1) { x = pts[seg] + (pts[seg+1]-pts[seg])*us_r[ix]; wx = (pts[seg+1]-pts[seg])*wu_r[ix]; }
                else { double L=2.0; x = pts[np-1] + L*us_r[ix]/(1.0-us_r[ix]); wx = L*wu_r[ix]/((1.0-us_r[ix])*(1.0-us_r[ix])); }
                double S0 = 1.0 + x;
                cplx A, B; vec4 Pbase, Pdir;
                if (mode == 0) {
                    A = x*(mve - sc) + y4*(mxe - Ke2);
                    B = y1*y1*ME_VAL*ME_VAL + y1*y4*kmg - x*y4*QmK2 + S0*(x*mve + y4*mxe);
                    Pbase = (vec4){{0,0,0,0}};
                    Pdir = add4(add4(scl4(y1, km), scl4(y4, K_ext)), scl4(x, Q));
                } else {
                    A = x*(mve - sc) + y4*(mxe - QmK2);
                    B = y1*y1*ME_VAL*ME_VAL + y1*y4*kmg - x*y4*Ke2 + S0*(x*mve + y4*mxe);
                    /* In mode==1, x=x2 (momentum 0), x3 is integrated (momentum Q), so P_hom = y1 km + y4 K_ext + x3 Q! */
                    vec4 Ptil = add4(scl4(y1, km), scl4(y4, K_ext));
                    Pbase = Q; Pdir = sub4(Ptil, scl4(S0, Q));
                }
                cplx J[6][3]; cw_x2_J(3, S0, A, B, J);
                cplx f0z[4], f20=0, f21=0, f2t;
                for (int iz=0;iz<4;iz++) {
                    vec4 Pv = add4(Pbase, scl4(zs[iz], Pdir));
                    fn(ctx, Pv, &f0z[iz], &f2t);
                    if (iz==0) f20=f2t;
                    if (iz==3) f21=f2t;
                }
                cplx val = 0;
                for (int p=0;p<4;p++) {
                    cplx ap=0; for (int iz=0;iz<4;iz++) ap += Vinv4[p][iz]*f0z[iz];
                    val += ap * J[p][2];
                }
                val += 2.0*(f20*J[2][1] + (f21 - f20)*J[3][1]);
                tot += wy * wx * val;
            }
        }
    }
    return tot;
}

typedef struct { const lin3_form *F; vec4 k_lep, K2; } lin3_ctx;
static void cb_lin3(const void *p, vec4 P, cplx *f0, cplx *f2) {
    const lin3_ctx *c = (const lin3_ctx *)p;
    eval_lin3_f02(c->F, c->k_lep, c->K2, P, f0, f2);
}
typedef struct { const lin3_form *Fl; const cplx (*C0)[4]; const cplx *D0; vec4 k_lep, Q; } chpt_ctx;
static void cb_chpt(const void *p, vec4 P, cplx *f0, cplx *f2) {
    const chpt_ctx *c = (const chpt_ctx *)p;
    eval_lin3_chpt_f02(c->Fl, c->C0, c->D0, c->k_lep, c->Q, P, f0, f2);
}

/* Born projection matrices */
static void build_born_W(vec4 km, vec4 kp, vec4 pp, vec4 pm, vec4 q,
                         mat4 W_isr[4], mat4 W_fsr[4],
                         double *m2_isr, double *m2_fsr, double *m2_ifi) {
    vec4 Q=add4(km,kp), P=add4(pp,pm), r=sub4(pp,pm);
    double s=dot4(Q,Q), M2=dot4(P,P);
    cplx FM=F_pi_V(M2), Fs=F_pi_V(s);
    double d_kmq=-2*dot4(km,q), d_kpq=-2*dot4(kp,q), d_ppq=2*dot4(pp,q), d_pmq=2*dot4(pm,q);
    mat4 sl_km=slash_r(km,ME_VAL), sl_kp=slash_r(kp,-ME_VAL);
    mat4 sl_kmq=slash_r(sub4(km,q),ME_VAL), sl_qkp=slash_r(sub4(q,kp),ME_VAL), sl_r=slash_r(r,0.0);
    vec4 rp=add4(r,q), rm=sub4(r,q), vp=add4(scl4(2,pp),q), vm=sub4(scl4(-2,pm),q);
    double Hf[4][4];
    for (int t=0;t<4;t++) for (int rh=0;rh<4;rh++)
        Hf[t][rh] = rp.v[t]*vp.v[rh]/d_ppq + rm.v[t]*vm.v[rh]/d_pmq - 2.0*((t==rh)?GM[t]:0.0);
    double ii=0, ff=0, ifi=0;
    for (int rh=0;rh<4;rh++) {
        mat4 t1=mmul(mmul(sl_r,sl_kmq),GAM[rh]), t2=mmul(mmul(GAM[rh],sl_qkp),sl_r), Bi, Bf;
        cplx ci=FM/M2, cf=Fs/s;
        for (int i=0;i<4;i++) for (int j=0;j<4;j++) {
            Bi.m[i][j] = ci*(t1.m[i][j]/d_kmq + t2.m[i][j]/d_kpq);
            cplx sf=0; for (int t=0;t<4;t++) sf += Hf[t][rh]*GAM_LO[t].m[i][j];
            Bf.m[i][j] = cf*sf;
        }
        double wr = -GM[rh];
        W_isr[rh] = mmul(mmul(sl_km, dirac_bar(Bi)), sl_kp);
        W_fsr[rh] = mmul(mmul(sl_km, dirac_bar(Bf)), sl_kp);
        for (int i=0;i<4;i++) for (int j=0;j<4;j++) {
            ii  += wr*creal(Bi.m[i][j]*W_isr[rh].m[j][i]);
            ff  += wr*creal(Bf.m[i][j]*W_fsr[rh].m[j][i]);
            ifi += wr*2.0*creal(Bi.m[i][j]*W_fsr[rh].m[j][i]);
        }
        /* Separate loop so W[j][i] is never mutated before reading! */
        for (int i=0;i<4;i++) for (int j=0;j<4;j++) {
            W_isr[rh].m[i][j] *= wr; W_fsr[rh].m[i][j] *= wr;
        }
    }
    double e6 = pow(4.0*PI*ALPHA, 3.0);
    *m2_isr = 0.25*e6*ii; *m2_fsr = 0.25*e6*ff; *m2_ifi = 0.25*e6*ifi;
}

/* ============================================================================
 * s-channel triangle integrator (exact analytic pinch roots!)
 * ============================================================================ */
typedef struct {
    int type, is_a10, pair_idx;
    double M_X, G_X, flav_a, c_a1, c_a2, c_s;
    cplx coeff;
} chan_s;

static chan_s get_chan_s(int ch) {
    chan_s c; memset(&c, 0, sizeof(c));
    double mv_r = M_RHO*M_V_SCALE; (void)mv_r;
    switch (ch) {
        case 0: c.type=0; c.M_X=M_PI0; c.G_X=G_PI0; c.coeff=F_PI0*(0.5*F_PI0*G_RG); break;
        case 1: c.type=0; c.M_X=M_ETA; c.G_X=G_ETA; c.coeff=F_ETA*(CRR_ETA*F_ETA*G_RG); break;
        case 2: c.type=0; c.M_X=M_ETAP;c.G_X=G_ETAP;c.coeff=F_ETAP*(CRR_ETAP*F_ETAP*G_RG); break;
        case 3: c.type=1; c.M_X=M_SIG; c.G_X=G_SIG; c.coeff=(F1_SIG/M_SIG)*G_RSG*S_SIGN_SWITCH; break;
        case 4: c.type=1; c.M_X=M_F0;  c.G_X=G_F0;  c.coeff=(F1_F0/M_F0)*(F1_F0*G_RG/M_F0)*S_SIGN_SWITCH; break;
        case 5: c.type=2; c.M_X=M_F1;  c.G_X=G_F1;  c.flav_a=1.0;   c.is_a10=0; c.c_s=CS_F1; c.c_a1=CA1_F1; c.c_a2=CA2_F1; break;
        case 6: c.type=2; c.M_X=M_F1P; c.G_X=G_F1P; c.flav_a=-0.504;c.is_a10=0; c.c_s=CS_F1; c.c_a1=CA1_F1; c.c_a2=CA2_F1; break;
        case 7: c.type=2; c.M_X=M_A1;  c.G_X=G_A1;  c.flav_a=0.672; c.is_a10=1; c.c_s=CS_F1; c.c_a1=CA1_F1; c.c_a2=CA2_F1; break;
        case 8: c.type=3; c.M_X=M_F2;  c.G_X=G_F2;  c.coeff=(G_F2GG/M_F2)*(G_F2GG*G_RG/M_F2)*S_SIGN_SWITCH; break;
        case 9: c.type=4; c.coeff=C_POL; break;
        case 10:c.type=5; c.coeff=G_RG/(720.0*PI*PI*pow(MPI_VAL, 4.0)); break;
    }
    return c;
}

/* Precompute s-channel fast structures per point */
static void eval_num_s_pt(const chan_s *c, vec4 km, vec4 Q, vec4 q3, cvec4 Jrho_lo,
                          vec4 pp, vec4 pm, const mat4 Wi[4], const mat4 Wf[4],
                          cvec4 l, cplx *oi, cplx *of) {
    cvec4 q2 = csub4(to_c(Q), l);
    cvec4 q3i = {{-q3.v[0], -q3.v[1], -q3.v[2], -q3.v[3]}};
    vec4 P = sub4(Q, q3); cvec4 mP = {{-P.v[0], -P.v[1], -P.v[2], -P.v[3]}};
    double s = dot4(Q, Q);
    mat4 sl = slash_c(csub4(to_c(km), l), ME_VAL);
    cplx si=0, sf=0, pre=0;

    if (c->type == 0 || c->type == 1 || c->type == 4) {
        cplx V1[4][4], V2v[4]={0,0,0,0};
        if (c->type == 0) {
            pre = c->coeff*(I/(s - c->M_X*c->M_X + I*c->M_X*c->G_X));
            c_eps_ab(l, q2, V1);
            cplx e2[4][4]; c_eps_ab(q3i, mP, e2);
            for (int r=0;r<4;r++) for (int sg=0;sg<4;sg++) V2v[r]+=e2[r][sg]*Jrho_lo.v[sg];
        } else if (c->type == 1) {
            pre = -c->coeff*(I/(s - c->M_X*c->M_X + I*c->M_X*c->G_X));
            c_TS1(l, q2, V1);
            cplx t2[4][4]; c_TS1(q3i, mP, t2);
            for (int r=0;r<4;r++) for (int sg=0;sg<4;sg++) V2v[r]+=t2[r][sg]*Jrho_lo.v[sg];
        } else {
            pre = 2.0*I*c->coeff;
            c_TS1(l, q2, V1);
            /* Fix q3_in = -q3 => pp - q3_in = pp + q3, q3_in - pm = -(pm + q3)! */
            double dp = dot4(add4(pp, q3), add4(pp, q3)) - MPI_VAL*MPI_VAL;
            double dm = dot4(add4(pm, q3), add4(pm, q3)) - MPI_VAL*MPI_VAL;
            for (int r=0;r<4;r++) V2v[r] = (2*pp.v[r]+q3.v[r])/dp + (-2*pm.v[r]-q3.v[r])/dm;
        }
        mat4 Wic=mzero(), Wfc=mzero();
        for (int r=0;r<4;r++) { macc(&Wic, V2v[r], Wi[r]); macc(&Wfc, V2v[r], Wf[r]); }
        mat4 L=mzero();
        for (int m=0;m<4;m++) for (int n=0;n<4;n++) if (cabs(V1[m][n])>1e-30)
            macc(&L, V1[m][n], mmul(mmul(GAM_LO[n], sl), GAM_LO[m]));
        for (int i=0;i<4;i++) for (int j=0;j<4;j++) { si+=L.m[i][j]*Wic.m[j][i]; sf+=L.m[i][j]*Wfc.m[j][i]; }
    } else if (c->type == 2) {
        cplx Ta1[4][4][4], Ta2[4][4][4], Ts[4][4][4], T2_1[4][4][4], T2_2[4][4][4], T2_s[4][4][4];
        c_TA(l, q2, Ta1, Ta2, Ts);
        c_TA(mP, q3i, T2_1, T2_2, T2_s);
        double mr = M_RHO*M_V_SCALE, mr1 = M_RHO1*M_V_SCALE, mr2s = M_RHO2*M_V_SCALE, mom = M_OM*M_V_SCALE;
        cplx mr2=mr*mr-I*mr*G_RHO, mr12=mr1*mr1-I*mr1*G_RHO1, mr22=mr2s*mr2s-I*mr2s*G_RHO2;
        cplx m2v=c->is_a10?(mom*mom-I*mom*G_OM):mr2;
        cplx zeta=(mr22-mr12)*(mr22-mr2)*(mr12-mr2)/(mr22*mr12*mr2*(mr22-mr12+mr2));
        cplx fac_r = c->is_a10 ? (0.5*G_RG/mr2) : (G_RG/mr2);
        cplx F1r=fac_r*c->c_a1*zeta*mr2*mr2*mr12*mr12*mr22*mr22*mr2/((-m2v)*(mr2-mr12)*(-mr12)*(mr2-mr22)*(-mr22));
        cplx F2r=fac_r*c->c_a2*zeta*mr2*mr2*mr12*mr12*mr22*mr22*mr2/((-m2v)*(mr2-mr12)*(-mr12)*(mr2-mr22)*(-mr22));
        cplx Fsr=fac_r*c->c_s *mr2*mr2*mr12*mr12/((-m2v)*(mr2-mr12)*(-mr12));
        double MA2 = c->M_X*c->M_X;
        pre = (I/(s - MA2 + I*c->M_X*c->G_X))*(c->flav_a*c->flav_a/(MA2*MA2))*S_SIGN_SWITCH;
        cplx V2a[4][4]; memset(V2a, 0, sizeof(V2a));
        for (int r=0;r<4;r++) for (int b=0;b<4;b++) for (int sg=0;sg<4;sg++)
            V2a[r][b] += (F1r*T2_1[sg][r][b]+F2r*T2_2[sg][r][b]+Fsr*T2_s[sg][r][b])*Jrho_lo.v[sg];
        double Pab[4][4];
        for (int a=0;a<4;a++) for (int b=0;b<4;b++) Pab[a][b]=((a==b)?GM[a]:0.0)-(GM[a]*Q.v[a])*(GM[b]*Q.v[b])/MA2;
        /* Contract V2a into Wi, Wf once per (b)! */
        mat4 Wbi[4], Wbf[4];
        for (int b=0;b<4;b++) { Wbi[b]=mzero(); Wbf[b]=mzero(); for (int r=0;r<4;r++) { macc(&Wbi[b], V2a[r][b], Wi[r]); macc(&Wbf[b], V2a[r][b], Wf[r]); } }
        for (int m=0;m<4;m++) for (int n=0;n<4;n++) {
            cplx v1a[4];
            for (int a=0;a<4;a++) v1a[a]=(c->pair_idx==0)?Ts[m][n][a]:(c->pair_idx==1)?Ta1[m][n][a]:Ta2[m][n][a];
            mat4 Gmn = mmul(mmul(GAM_LO[n], sl), GAM_LO[m]);
            mat4 Wmi=mzero(), Wmf=mzero(); int nz=0;
            for (int b=0;b<4;b++) {
                cplx pb=0; for (int a=0;a<4;a++) pb += v1a[a]*Pab[a][b];
                if (cabs(pb)>1e-30) { macc(&Wmi, pb, Wbi[b]); macc(&Wmf, pb, Wbf[b]); nz=1; }
            }
            if (!nz) continue;
            for (int i=0;i<4;i++) for (int j=0;j<4;j++) { si+=Gmn.m[i][j]*Wmi.m[j][i]; sf+=Gmn.m[i][j]*Wmf.m[j][i]; }
        }
    } else if (c->type == 3) {
        double MT=c->M_X, MT2=MT*MT;
        pre = -c->coeff*(I/(s - MT2 + I*MT*c->G_X));
        cplx T1[4][4][4][4], T2[4][4][4][4];
        c_TT_hel2(l, q2, T1); c_TT_hel2(mP, q3i, T2);
        double gt[4][4];
        for (int a=0;a<4;a++) for (int b=0;b<4;b++) gt[a][b]=-((a==b)?GM[a]:0.0)+(GM[a]*Q.v[a])*(GM[b]*Q.v[b])/MT2;
        mat4 Wabi[4][4], Wabf[4][4];
        for (int a=0;a<4;a++) for (int b=0;b<4;b++) { Wabi[a][b]=mzero(); Wabf[a][b]=mzero(); }
        for (int r=0;r<4;r++) {
            cplx t2cd[4][4], tr=0;
            for (int cd=0;cd<4;cd++) for (int dd=0;dd<4;dd++) { cplx t=0; for (int sg=0;sg<4;sg++) t+=T2[sg][r][cd][dd]*Jrho_lo.v[sg]; t2cd[cd][dd]=t; tr+=gt[cd][dd]*t; }
            for (int a=0;a<4;a++) for (int b=0;b<4;b++) {
                cplx t=-(1.0/3.0)*gt[a][b]*tr;
                for (int cd=0;cd<4;cd++) for (int dd=0;dd<4;dd++) t+=gt[a][cd]*gt[b][dd]*t2cd[cd][dd];
                macc(&Wabi[a][b], t, Wi[r]); macc(&Wabf[a][b], t, Wf[r]);
            }
        }
        for (int m=0;m<4;m++) for (int n=0;n<4;n++) {
            mat4 Gmn=mmul(mmul(GAM_LO[n],sl),GAM_LO[m]);
            mat4 Wmi=mzero(), Wmf=mzero(); int nz=0;
            for (int a=0;a<4;a++) for (int b=0;b<4;b++) if (cabs(T1[m][n][a][b])>1e-30) {
                macc(&Wmi, T1[m][n][a][b], Wabi[a][b]); macc(&Wmf, T1[m][n][a][b], Wabf[a][b]); nz=1;
            }
            if (!nz) continue;
            for (int i=0;i<4;i++) for (int j=0;j<4;j++) { si+=Gmn.m[i][j]*Wmi.m[j][i]; sf+=Gmn.m[i][j]*Wmf.m[j][i]; }
        }
    } else if (c->type == 5) {
        pre = I * c->coeff;
        cplx S12[4][4],S34[4][4],P12[4][4],P34[4][4],S13[4][4],S24[4][4],P13[4][4],P24[4][4],S14[4][4],S23[4][4],P14[4][4],P23[4][4];
        c_TS1(l,q2,S12); c_TS1(q3i,mP,S34); c_eps_ab(l,q2,P12); c_eps_ab(q3i,mP,P34);
        c_TS1(l,q3i,S13); c_TS1(q2,mP,S24); c_eps_ab(l,q3i,P13); c_eps_ab(q2,mP,P24);
        c_TS1(l,mP,S14); c_TS1(q2,q3i,S23); c_eps_ab(l,mP,P14); c_eps_ab(q2,q3i,P23);
        for (int m=0;m<4;m++) for (int n=0;n<4;n++) {
            mat4 Gmn=mmul(mmul(GAM_LO[n],sl),GAM_LO[m]);
            mat4 Wmi=mzero(), Wmf=mzero(); int nz=0;
            for (int r=0;r<4;r++) {
                cplx vr=0;
                for (int sg=0;sg<4;sg++)
                    vr += (7.0*S12[m][n]*S34[r][sg]+P12[m][n]*P34[r][sg]
                          +7.0*S13[m][r]*S24[n][sg]+P13[m][r]*P24[n][sg]
                          +7.0*S14[m][sg]*S23[n][r]+P14[m][sg]*P23[n][r])*Jrho_lo.v[sg];
                if (cabs(vr)>1e-30) { macc(&Wmi, vr, Wi[r]); macc(&Wmf, vr, Wf[r]); nz=1; }
            }
            if (!nz) continue;
            for (int i=0;i<4;i++) for (int j=0;j<4;j++) { si+=Gmn.m[i][j]*Wmi.m[j][i]; sf+=Gmn.m[i][j]*Wmf.m[j][i]; }
        }
    }
    *oi = pre * si; *of = pre * sf;
}

static void extract_f024_s(const chan_s *c, vec4 km, vec4 Q, vec4 q3, cvec4 Jrho_lo,
                           vec4 pp, vec4 pm, const mat4 Wi[4], const mat4 Wf[4],
                           int max_deg, cvec4 P,
                           cplx *f0i, cplx *f2i, cplx *f4i,
                           cplx *f0f, cplx *f2f, cplx *f4f) {
    eval_num_s_pt(c, km, Q, q3, Jrho_lo, pp, pm, Wi, Wf, P, f0i, f0f);
    int npts = (max_deg <= 3) ? 8 : 24;
    cplx g1i=0, g1f=0;
    for (int k=0;k<npts;k++) {
        cplx ti, tf;
        eval_num_s_pt(c, km, Q, q3, Jrho_lo, pp, pm, Wi, Wf, cadd4(P, E24[k]), &ti, &tf);
        g1i += ti; g1f += tf;
    }
    g1i/=npts; g1f/=npts;
    if (max_deg <= 3) { *f2i=g1i-*f0i; *f2f=g1f-*f0f; *f4i=*f4f=0; return; }
    cplx g2i=0, g2f=0;
    for (int k=0;k<npts;k++) {
        cvec4 e2={{2*E24[k].v[0],2*E24[k].v[1],2*E24[k].v[2],2*E24[k].v[3]}};
        cplx ti, tf;
        eval_num_s_pt(c, km, Q, q3, Jrho_lo, pp, pm, Wi, Wf, cadd4(P, e2), &ti, &tf);
        g2i += ti; g2f += tf;
    }
    g2i/=npts; g2f/=npts;
    *f4i=((g2i-*f0i)-4.0*(g1i-*f0i))/12.0; *f4f=((g2f-*f0f)-4.0*(g1f-*f0f))/12.0;
    *f2i=(g1i-*f0i)-*f4i; *f2f=(g1f-*f0f)-*f4f;
}

/* Exact 2D polynomial representation of s-channel (f0, f2, f4)(u, v) where v = (1-u)(1-t):
 *   f_m(u, v) = sum_{n=0}^{14} p_m[n] * u^{a_n} v^{b_n}
 * Computed ONCE per (channel, pair_idx) with 15 evaluations (independent of VMD masses M1, M2!)
 * -> ~3,400x speedup on f1/f1'/a1^0 with exact 1e-15 equivalence! */
typedef struct { cplx p0i[15], p2i[15], p4i[15], p0f[15], p2f[15], p4f[15]; int max_deg; } poly_s;

static void build_poly_s(const chan_s *c, vec4 km, vec4 Q, vec4 q3, cvec4 Jrho_lo,
                         vec4 pp, vec4 pm, const mat4 Wi[4], const mat4 Wf[4],
                         int max_deg, poly_s *ps) {
    ps->max_deg = max_deg;
    int n_nodes = (max_deg <= 3) ? 10 : 15;
    cplx v0i[15]={0}, v2i[15]={0}, v4i[15]={0}, v0f[15]={0}, v2f[15]={0}, v4f[15]={0};
    for (int n=0; n<15; n++) {
        vec4 Pt = add4(scl4(P15_U[n], km), scl4(P15_V[n], Q));
        extract_f024_s(c, km, Q, q3, Jrho_lo, pp, pm, Wi, Wf, max_deg, to_c(Pt),
                       &v0i[n], &v2i[n], &v4i[n], &v0f[n], &v2f[n], &v4f[n]);
    }
    (void)n_nodes;
    for (int k=0; k<15; k++) {
        cplx s0i=0,s2i=0,s4i=0,s0f=0,s2f=0,s4f=0;
        for (int n=0; n<15; n++) {
            double w = V15_INV[k][n];
            s0i+=w*v0i[n]; s2i+=w*v2i[n]; s4i+=w*v4i[n];
            s0f+=w*v0f[n]; s2f+=w*v2f[n]; s4f+=w*v4f[n];
        }
        ps->p0i[k]=s0i; ps->p2i[k]=s2i; ps->p4i[k]=s4i;
        ps->p0f[k]=s0f; ps->p2f[k]=s2f; ps->p4f[k]=s4f;
    }
}

static void eval_s_pair_poly(const poly_s *ps, double M1, double G1, double M2, double G2,
                             double s, int N_gl, cplx *out_i, cplx *out_f) {
    int max_deg = ps->max_deg;
    double r = ME_VAL / sqrt(s);
    double m1s[4]={0,M1,M2,M1}, g1s[4]={0,G1,G2,G1};
    double m2s[4]={0,0,M2,M2},  g2s[4]={0,0,G2,G2};
    double sgns[4]={1,-1,-1,1};
    double xs[64], ws[64]; get_gl(N_gl, xs, ws);
    cplx ti=0, tf=0;
    for (int term=0; term<4; term++) {
        double ma=m1s[term], ga=g1s[term], mb=m2s[term], gb=g2s[term];
        cplx mac=ma*ma-I*ma*ga, mbc=mb*mb-I*mb*gb;
        double pts[20]; int np=0; pts[np++]=0.0;
        double mults[4]={0.5,5.0,50.0,300.0};
        for (int k=0;k<4;k++) {
            if (mults[k]*r<0.45) pts[np++]=mults[k]*r;
            if (1.0-mults[k]*r>0.55) pts[np++]=1.0-mults[k]*r;
        }
        double ur_pinch = -1.0;
        if (ga<0.05 && gb<0.05) {
            double dm2=ma*ma-mb*mb;
            double Aq=s*s-4*s*ME_VAL*ME_VAL, Bq=2.0*s*(dm2-s)+4*s*mb*mb, Cq=(dm2-s)*(dm2-s)-4*s*mb*mb;
            double Dq=Bq*Bq-4*Aq*Cq;
            if (Dq>=0) {
                double sd=sqrt(Dq), u1=(-Bq-sd)/(2*Aq), u2=(-Bq+sd)/(2*Aq);
                if (u1>1e-12&&u1<1-1e-12&&np<18) { pts[np++]=u1; ur_pinch=u1; }
                if (u2>1e-12&&u2<1-1e-12&&np<18) { pts[np++]=u2; ur_pinch=u2; }
            }
        }
        pts[np++]=1.0;
        for (int i=0;i<np-1;i++) for (int j=i+1;j<np;j++) if (pts[j]<pts[i]) { double tmp=pts[i]; pts[i]=pts[j]; pts[j]=tmp; }
        int np2=1; for (int i=1;i<np;i++) if (pts[i]-pts[np2-1]>1e-12) pts[np2++]=pts[i]; np=np2;
        for (int ip=0;ip<np-1;ip++) {
            double ai=pts[ip], bi=pts[ip+1]; if (bi-ai<1e-13) continue;
            for (int iu=0;iu<N_gl;iu++) {
                double u, wu;
                if (ur_pinch > 0 && fabs(bi - ur_pinch) < 1e-11) {
                    u = bi - (bi-ai)*xs[iu]*xs[iu]; wu = 2.0*(bi-ai)*xs[iu]*ws[iu];
                } else if (ur_pinch > 0 && fabs(ai - ur_pinch) < 1e-11) {
                    u = ai + (bi-ai)*xs[iu]*xs[iu]; wu = 2.0*(bi-ai)*xs[iu]*ws[iu];
                } else {
                    u = ai + (bi-ai)*xs[iu]; wu = (bi-ai)*ws[iu];
                }
                double w1=1.0-u;
                double a=w1*w1*s; cplx b=w1*(mac-mbc-w1*s), cc=u*u*ME_VAL*ME_VAL+w1*mbc-1e-18*I*fmax(s,ma*ma+mb*mb);
                cplx I1[8], KL[8], DL[5];
                quad_JK(a, b, cc, (max_deg>=4)?(max_deg+2):max_deg, I1, NULL, KL);
                if (max_deg>=4) for (int k=0;k<=max_deg;k++) DL[k]=a*KL[k+2]+b*KL[k+1]+cc*KL[k];
                /* Convert (u, v=(1-u)(1-t)) monomials to powers of t: J_b = int_0^1 (1-t)^b f(t) dt */
                double up[5]={1,u,u*u,u*u*u,u*u*u*u}, wp[5]={1,w1,w1*w1,w1*w1*w1,w1*w1*w1*w1};
                static const double binom[5][5]={{1},{1,-1},{1,-2,1},{1,-3,3,-1},{1,-4,6,-4,1}};
                cplx Ib[5], Kb[5], Db[5];
                for (int bb=0; bb<=max_deg; bb++) {
                    cplx si=0, sk=0, sd=0;
                    for (int k=0; k<=bb; k++) { si += binom[bb][k]*I1[k]; sk += binom[bb][k]*KL[k]; if (max_deg>=4) sd += binom[bb][k]*DL[k]; }
                    Ib[bb]=si; Kb[bb]=sk; Db[bb]=sd;
                }
                cplx vi=0, vf=0;
                for (int n=0; n<15; n++) {
                    int an=P15_A[n], bn=P15_B[n];
                    if (an+bn > max_deg) continue;
                    double uv = up[an]*wp[bn];
                    vi += uv*(-ps->p0i[n]*Ib[bn] + 2.0*ps->p2i[n]*Kb[bn] + ((max_deg>=4)?(-6.0*ps->p4i[n]*Db[bn]):0.0));
                    vf += uv*(-ps->p0f[n]*Ib[bn] + 2.0*ps->p2f[n]*Kb[bn] + ((max_deg>=4)?(-6.0*ps->p4f[n]*Db[bn]):0.0));
                }
                ti += sgns[term]*wu*w1*vi;
                tf += sgns[term]*wu*w1*vf;
            }
        }
    }
    *out_i = ti; *out_f = tf;
}

static void eval_s_pair(const chan_s *c, double M1, double G1, double M2, double G2,
                        vec4 km, vec4 Q, vec4 q3, cvec4 Jrho_lo,
                        vec4 pp, vec4 pm, const mat4 Wi[4], const mat4 Wf[4],
                        int max_deg, int N_gl, cplx *out_i, cplx *out_f) {
    poly_s ps;
    build_poly_s(c, km, Q, q3, Jrho_lo, pp, pm, Wi, Wf, max_deg, &ps);
    eval_s_pair_poly(&ps, M1, G1, M2, G2, dot4(Q, Q), N_gl, out_i, out_f);
}

static void eval_s_pair_direct(const chan_s *c, double M1, double G1, double M2, double G2,
                               vec4 km, vec4 Q, vec4 q3, cvec4 Jrho_lo,
                               vec4 pp, vec4 pm, const mat4 Wi[4], const mat4 Wf[4],
                               int max_deg, int N_gl, cplx *out_i, cplx *out_f) {
    double s = dot4(Q, Q), r = ME_VAL/sqrt(s);
    int nt = max_deg + 1;
    double tn[5] = {0.0, 0.25, 0.5, 0.75, 1.0};
    double Vinv[5][5]; memset(Vinv, 0, sizeof(Vinv));
    if (nt == 4) {
        tn[0]=0.0; tn[1]=1.0/3.0; tn[2]=2.0/3.0; tn[3]=1.0;
        double tmp[4][4]={{1,0,0,0},{-5.5,9,-4.5,1},{9,-22.5,18,-4.5},{-4.5,13.5,-13.5,4.5}};
        for (int i=0;i<4;i++) for (int j=0;j<4;j++) Vinv[i][j]=tmp[i][j];
    } else {
        double tmp[5][5]={
            {1,0,0,0,0},{-25.0/3.0,16,-12,16.0/3.0,-1},{70.0/3.0,-208.0/3.0,76,-112.0/3.0,22.0/3.0},
            {-80.0/3.0,96,-128,224.0/3.0,-16},{32.0/3.0,-128.0/3.0,64,-128.0/3.0,32.0/3.0}
        };
        for (int i=0;i<5;i++) for (int j=0;j<5;j++) Vinv[i][j]=tmp[i][j];
    }
    double m1s[4]={0,M1,M2,M1}, g1s[4]={0,G1,G2,G1};
    double m2s[4]={0,0,M2,M2},  g2s[4]={0,0,G2,G2};
    double sgns[4]={1,-1,-1,1};
    double xs[64], ws[64]; get_gl(N_gl, xs, ws);
    cplx ti=0, tf=0;
    for (int term=0;term<4;term++) {
        double ma=m1s[term], ga=g1s[term], mb=m2s[term], gb=g2s[term];
        cplx mac=ma*ma-I*ma*ga, mbc=mb*mb-I*mb*gb;
        double pts[20]; int np=0; pts[np++]=0.0;
        double mults[4]={0.5,5.0,50.0,300.0};
        for (int k=0;k<4;k++) {
            if (mults[k]*r<0.45) pts[np++]=mults[k]*r;
            if (1.0-mults[k]*r>0.55) pts[np++]=1.0-mults[k]*r;
        }
        double ur_pinch = -1.0;
        if (ga<0.05 && gb<0.05) {
            double dm2=ma*ma-mb*mb;
            double Aq=s*s-4*s*ME_VAL*ME_VAL, Bq=2.0*s*(dm2-s)+4*s*mb*mb, Cq=(dm2-s)*(dm2-s)-4*s*mb*mb;
            double Dq=Bq*Bq-4*Aq*Cq;
            if (Dq>=0) {
                double sd=sqrt(Dq), u1=(-Bq-sd)/(2*Aq), u2=(-Bq+sd)/(2*Aq);
                if (u1>1e-12&&u1<1-1e-12&&np<18) { pts[np++]=u1; ur_pinch=u1; }
                if (u2>1e-12&&u2<1-1e-12&&np<18) { pts[np++]=u2; ur_pinch=u2; }
            }
        }
        pts[np++]=1.0;
        for (int i=0;i<np-1;i++) for (int j=i+1;j<np;j++) if (pts[j]<pts[i]) { double tmp=pts[i]; pts[i]=pts[j]; pts[j]=tmp; }
        int np2=1; for (int i=1;i<np;i++) if (pts[i]-pts[np2-1]>1e-12) pts[np2++]=pts[i]; np=np2;
        for (int ip=0;ip<np-1;ip++) {
            double ai=pts[ip], bi=pts[ip+1]; if (bi-ai<1e-13) continue;
            for (int iu=0;iu<N_gl;iu++) {
                double u, wu;
                if (ur_pinch > 0 && fabs(bi - ur_pinch) < 1e-11) {
                    u = bi - (bi-ai)*xs[iu]*xs[iu]; wu = 2.0*(bi-ai)*xs[iu]*ws[iu];
                } else if (ur_pinch > 0 && fabs(ai - ur_pinch) < 1e-11) {
                    u = ai + (bi-ai)*xs[iu]*xs[iu]; wu = 2.0*(bi-ai)*xs[iu]*ws[iu];
                } else {
                    u = ai + (bi-ai)*xs[iu]; wu = (bi-ai)*ws[iu];
                }
                double w1=1.0-u;
                double a=w1*w1*s; cplx b=w1*(mac-mbc-w1*s), cc=u*u*ME_VAL*ME_VAL+w1*mbc-1e-18*I*fmax(s,ma*ma+mb*mb);
                cplx I1[8], KL[8], DL[5];
                quad_JK(a, b, cc, (max_deg>=4)?(max_deg+2):max_deg, I1, NULL, KL);
                if (max_deg>=4) for (int k=0;k<nt;k++) DL[k]=a*KL[k+2]+b*KL[k+1]+cc*KL[k];
                cplx f0i[5],f2i[5],f4i[5],f0f[5],f2f[5],f4f[5];
                for (int it=0;it<nt;it++) {
                    vec4 Pt=add4(scl4(u,km), scl4(w1*(1.0-tn[it]),Q));
                    extract_f024_s(c, km, Q, q3, Jrho_lo, pp, pm, Wi, Wf, max_deg, to_c(Pt),
                                   &f0i[it],&f2i[it],&f4i[it],&f0f[it],&f2f[it],&f4f[it]);
                }
                cplx vi=0, vf=0;
                for (int k=0;k<nt;k++) {
                    cplx c0i=0,c2i=0,c4i=0,c0f=0,c2f=0,c4f=0;
                    for (int it=0;it<nt;it++) {
                        double v=Vinv[k][it];
                        c0i+=v*f0i[it]; c2i+=v*f2i[it]; c4i+=v*f4i[it];
                        c0f+=v*f0f[it]; c2f+=v*f2f[it]; c4f+=v*f4f[it];
                    }
                    vi += -c0i*I1[k] + 2.0*c2i*KL[k];
                    vf += -c0f*I1[k] + 2.0*c2f*KL[k];
                    if (max_deg>=4) { vi += -6.0*c4i*DL[k]; vf += -6.0*c4f*DL[k]; }
                }
                ti += sgns[term]*wu*w1*vi;
                tf += sgns[term]*wu*w1*vf;
            }
        }
    }
    *out_i = ti; *out_f = tf;
}

typedef struct { double m1, g1, m2, g2; cplx w; } vmd_pair;
static void get_hkz_pairs(double Cs, double Ca1, double Ca2, int is_a10, vmd_pair ps[4], vmd_pair pa[6]) {
    double mr=M_RHO*M_V_SCALE, mr1=M_RHO1*M_V_SCALE, mr2s=M_RHO2*M_V_SCALE, mom=M_OM*M_V_SCALE;
    cplx mr2=mr*mr-I*mr*G_RHO, mr12=mr1*mr1-I*mr1*G_RHO1, mr22=mr2s*mr2s-I*mr2s*G_RHO2;
    cplx e1a=-mr12/(mr22-mr12+mr2), e2a=mr2/(mr22-mr12+mr2), e0a=1.0-e1a-e2a;
    cplx e1s=-2*mr2*mr12/((mr12-mr2)*(mr12-mr2)), e2s=mr2*mr2/((mr12-mr2)*(mr12-mr2)), e0s=1.0-e1s-e2s;
    double m2 = is_a10?mom:mr, g2 = is_a10?G_OM:G_RHO;
    ps[0]=(vmd_pair){mr,G_RHO,m2,g2,Cs*e0s};
    ps[1]=(vmd_pair){mr,G_RHO,mr1,G_RHO1,Cs*0.5*e1s};
    ps[2]=(vmd_pair){mr1,G_RHO1,m2,g2,Cs*0.5*e1s};
    ps[3]=(vmd_pair){mr1,G_RHO1,mr1,G_RHO1,Cs*e2s};
    pa[0]=(vmd_pair){mr,G_RHO,mr1,G_RHO1,e0a};
    pa[1]=(vmd_pair){mr1,G_RHO1,m2,g2,-e0a};
    pa[2]=(vmd_pair){mr,G_RHO,mr2s,G_RHO2,e1a};
    pa[3]=(vmd_pair){mr2s,G_RHO2,m2,g2,-e1a};
    pa[4]=(vmd_pair){mr1,G_RHO1,mr2s,G_RHO2,e2a};
    pa[5]=(vmd_pair){mr2s,G_RHO2,mr1,G_RHO1,-e2a};
    (void)Ca1; (void)Ca2;
}

/* Fast t+u for P (0,1,2), S (3,4), and ChPT_pol (9) with exact caching! */
static void eval_tu_fast_PS(int ch, vec4 km, vec4 kp, vec4 pp, vec4 pm, vec4 q3, cvec4 Jrho_lo,
                            const mat4 Wi[4], const mat4 Wf[4], const mat4 Wis[4], const mat4 Wfs[4],
                            int N_tu, double eps_cw, cplx *mi_tu, cplx *mf_tu) {
    vec4 Q = add4(km, kp), P = sub4(Q, q3);
    chan_s c = get_chan_s(ch);
    cplx E1[4][4][4], E2[4][4];
    build_E1_V1(c.type, neg4(q3), E1);
    build_E2_V2(c.type, neg4(P), Jrho_lo, E2);
    cplx pre = (c.type==0) ? (I*c.coeff) : (-I*c.coeff);
    lin3_form Fti, Ftf, Fui, Fuf;
    build_lin3_form(pre, E1, E2, Wi,  &Fti);
    build_lin3_form(pre, E1, E2, Wf,  &Ftf);
    build_lin3_form(pre, E1, E2, Wis, &Fui);
    build_lin3_form(pre, E1, E2, Wfs, &Fuf);
    lin3_ctx cti={&Fti,km,Q}, ctf={&Ftf,km,Q}, cui={&Fui,kp,Q}, cuf={&Fuf,kp,Q};

    /* Cache (0,0) and (0, M_rho) once! */
    double mr=M_RHO*M_V_SCALE, mom=M_OM*M_V_SCALE, mph=M_PHI*M_V_SCALE;
    cplx t00i = box_cw_gen(cb_lin3,&cti,0,0,0,c.M_X,c.G_X,km,Q,q3,N_tu,N_tu+4,eps_cw);
    cplx t00f = box_cw_gen(cb_lin3,&ctf,0,0,0,c.M_X,c.G_X,km,Q,q3,N_tu,N_tu+4,eps_cw);
    cplx u00i = box_cw_gen(cb_lin3,&cui,0,0,0,c.M_X,c.G_X,kp,Q,q3,N_tu,N_tu+4,eps_cw);
    cplx u00f = box_cw_gen(cb_lin3,&cuf,0,0,0,c.M_X,c.G_X,kp,Q,q3,N_tu,N_tu+4,eps_cw);
    cplx t0ri = box_cw_gen(cb_lin3,&cti,0,mr,G_RHO,c.M_X,c.G_X,km,Q,q3,N_tu,N_tu+4,eps_cw);
    cplx t0rf = box_cw_gen(cb_lin3,&ctf,0,mr,G_RHO,c.M_X,c.G_X,km,Q,q3,N_tu,N_tu+4,eps_cw);
    cplx u0ri = box_cw_gen(cb_lin3,&cui,0,mr,G_RHO,c.M_X,c.G_X,kp,Q,q3,N_tu,N_tu+4,eps_cw);
    cplx u0rf = box_cw_gen(cb_lin3,&cuf,0,mr,G_RHO,c.M_X,c.G_X,kp,Q,q3,N_tu,N_tu+4,eps_cw);

    cplx mi_t=0, mf_t=0, mi_u=0, mf_u=0;
    if (ch == 0) { /* pi0: 0.5*(rho, om) + 0.5*(om, rho) */
        cplx tr0i=box_cw_gen(cb_lin3,&cti,1,mr,G_RHO,c.M_X,c.G_X,km,Q,q3,N_tu,N_tu+4,eps_cw);
        cplx tr0f=box_cw_gen(cb_lin3,&ctf,1,mr,G_RHO,c.M_X,c.G_X,km,Q,q3,N_tu,N_tu+4,eps_cw);
        cplx ur0i=box_cw_gen(cb_lin3,&cui,1,mr,G_RHO,c.M_X,c.G_X,kp,Q,q3,N_tu,N_tu+4,eps_cw);
        cplx ur0f=box_cw_gen(cb_lin3,&cuf,1,mr,G_RHO,c.M_X,c.G_X,kp,Q,q3,N_tu,N_tu+4,eps_cw);
        cplx to0i=box_cw_gen(cb_lin3,&cti,1,mom,G_OM,c.M_X,c.G_X,km,Q,q3,N_tu,N_tu+4,eps_cw);
        cplx to0f=box_cw_gen(cb_lin3,&ctf,1,mom,G_OM,c.M_X,c.G_X,km,Q,q3,N_tu,N_tu+4,eps_cw);
        cplx uo0i=box_cw_gen(cb_lin3,&cui,1,mom,G_OM,c.M_X,c.G_X,kp,Q,q3,N_tu,N_tu+4,eps_cw);
        cplx uo0f=box_cw_gen(cb_lin3,&cuf,1,mom,G_OM,c.M_X,c.G_X,kp,Q,q3,N_tu,N_tu+4,eps_cw);
        cplx t0oi=box_cw_gen(cb_lin3,&cti,0,mom,G_OM,c.M_X,c.G_X,km,Q,q3,N_tu,N_tu+4,eps_cw);
        cplx t0of=box_cw_gen(cb_lin3,&ctf,0,mom,G_OM,c.M_X,c.G_X,km,Q,q3,N_tu,N_tu+4,eps_cw);
        cplx u0oi=box_cw_gen(cb_lin3,&cui,0,mom,G_OM,c.M_X,c.G_X,kp,Q,q3,N_tu,N_tu+4,eps_cw);
        cplx u0of=box_cw_gen(cb_lin3,&cuf,0,mom,G_OM,c.M_X,c.G_X,kp,Q,q3,N_tu,N_tu+4,eps_cw);
        cplx troi=box_massive_gen(cb_lin3,&cti,mr,G_RHO,mom,G_OM,c.M_X,c.G_X,km,Q,q3,N_tu,N_tu);
        cplx trof=box_massive_gen(cb_lin3,&ctf,mr,G_RHO,mom,G_OM,c.M_X,c.G_X,km,Q,q3,N_tu,N_tu);
        cplx uroi=box_massive_gen(cb_lin3,&cui,mr,G_RHO,mom,G_OM,c.M_X,c.G_X,kp,Q,q3,N_tu,N_tu);
        cplx urof=box_massive_gen(cb_lin3,&cuf,mr,G_RHO,mom,G_OM,c.M_X,c.G_X,kp,Q,q3,N_tu,N_tu);
        cplx tori=box_massive_gen(cb_lin3,&cti,mom,G_OM,mr,G_RHO,c.M_X,c.G_X,km,Q,q3,N_tu,N_tu);
        cplx torf=box_massive_gen(cb_lin3,&ctf,mom,G_OM,mr,G_RHO,c.M_X,c.G_X,km,Q,q3,N_tu,N_tu);
        cplx uori=box_massive_gen(cb_lin3,&cui,mom,G_OM,mr,G_RHO,c.M_X,c.G_X,kp,Q,q3,N_tu,N_tu);
        cplx uorf=box_massive_gen(cb_lin3,&cuf,mom,G_OM,mr,G_RHO,c.M_X,c.G_X,kp,Q,q3,N_tu,N_tu);
        mi_t = 0.5*((t00i-t0oi-tr0i+troi)+(t00i-t0ri-to0i+tori));
        mf_t = 0.5*((t00f-t0of-tr0f+trof)+(t00f-t0rf-to0f+torf));
        mi_u = 0.5*((u00i-u0oi-ur0i+uroi)+(u00i-u0ri-uo0i+uori));
        mf_u = 0.5*((u00f-u0of-ur0f+urof)+(u00f-u0rf-uo0f+uorf));
    } else if (ch == 1 || ch == 2) {
        double ws[3] = {(ch==1)?CRR_ETA:CRR_ETAP,(ch==1)?COO_ETA:COO_ETAP,(ch==1)?CPP_ETA:CPP_ETAP};
        double ms[3] = {mr, mom, mph}, gs[3] = {G_RHO, G_OM, G_PHI};
        for (int iv=0;iv<3;iv++) {
            cplx tm0i=box_cw_gen(cb_lin3,&cti,1,ms[iv],gs[iv],c.M_X,c.G_X,km,Q,q3,N_tu,N_tu+4,eps_cw);
            cplx tm0f=box_cw_gen(cb_lin3,&ctf,1,ms[iv],gs[iv],c.M_X,c.G_X,km,Q,q3,N_tu,N_tu+4,eps_cw);
            cplx um0i=box_cw_gen(cb_lin3,&cui,1,ms[iv],gs[iv],c.M_X,c.G_X,kp,Q,q3,N_tu,N_tu+4,eps_cw);
            cplx um0f=box_cw_gen(cb_lin3,&cuf,1,ms[iv],gs[iv],c.M_X,c.G_X,kp,Q,q3,N_tu,N_tu+4,eps_cw);
            cplx tmri=box_massive_gen(cb_lin3,&cti,ms[iv],gs[iv],mr,G_RHO,c.M_X,c.G_X,km,Q,q3,N_tu,N_tu);
            cplx tmrf=box_massive_gen(cb_lin3,&ctf,ms[iv],gs[iv],mr,G_RHO,c.M_X,c.G_X,km,Q,q3,N_tu,N_tu);
            cplx umri=box_massive_gen(cb_lin3,&cui,ms[iv],gs[iv],mr,G_RHO,c.M_X,c.G_X,kp,Q,q3,N_tu,N_tu);
            cplx umrf=box_massive_gen(cb_lin3,&cuf,ms[iv],gs[iv],mr,G_RHO,c.M_X,c.G_X,kp,Q,q3,N_tu,N_tu);
            mi_t += ws[iv]*(t00i-t0ri-tm0i+tmri); mf_t += ws[iv]*(t00f-t0rf-tm0f+tmrf);
            mi_u += ws[iv]*(u00i-u0ri-um0i+umri); mf_u += ws[iv]*(u00f-u0rf-um0f+umrf);
        }
    } else { /* S: f0(500), f0(980) */
        cplx tr0i=box_cw_gen(cb_lin3,&cti,1,mr,G_RHO,c.M_X,c.G_X,km,Q,q3,N_tu,N_tu+4,eps_cw);
        cplx tr0f=box_cw_gen(cb_lin3,&ctf,1,mr,G_RHO,c.M_X,c.G_X,km,Q,q3,N_tu,N_tu+4,eps_cw);
        cplx ur0i=box_cw_gen(cb_lin3,&cui,1,mr,G_RHO,c.M_X,c.G_X,kp,Q,q3,N_tu,N_tu+4,eps_cw);
        cplx ur0f=box_cw_gen(cb_lin3,&cuf,1,mr,G_RHO,c.M_X,c.G_X,kp,Q,q3,N_tu,N_tu+4,eps_cw);
        cplx trri=box_massive_gen(cb_lin3,&cti,mr,G_RHO,mr,G_RHO,c.M_X,c.G_X,km,Q,q3,N_tu,N_tu);
        cplx trrf=box_massive_gen(cb_lin3,&ctf,mr,G_RHO,mr,G_RHO,c.M_X,c.G_X,km,Q,q3,N_tu,N_tu);
        cplx urri=box_massive_gen(cb_lin3,&cui,mr,G_RHO,mr,G_RHO,c.M_X,c.G_X,kp,Q,q3,N_tu,N_tu);
        cplx urrf=box_massive_gen(cb_lin3,&cuf,mr,G_RHO,mr,G_RHO,c.M_X,c.G_X,kp,Q,q3,N_tu,N_tu);
        mi_t = t00i-t0ri-tr0i+trri; mf_t = t00f-t0rf-tr0f+trrf;
        mi_u = u00i-u0ri-ur0i+urri; mf_u = u00f-u0rf-ur0f+urrf;
    }
    *mi_tu = mi_t + mi_u;
    *mf_tu = mf_t - mf_u; /* exact C-parity verified to 1e-16! */
}

/* Exact t+u pion-pole box for ChPT O(p^4) polarizability! */
static void eval_tu_chpt(vec4 km, vec4 kp, vec4 pp, vec4 pm, vec4 q3,
                         const mat4 Wi[4], const mat4 Wf[4], const mat4 Wis[4], const mat4 Wfs[4],
                         int N_tu, double eps_cw, cplx *mi_tu, cplx *mf_tu) {
    vec4 Q = add4(km, kp);
    cplx E1[4][4][4]; build_E1_V1(1, neg4(q3), E1); /* T_S1(l, -q3) */
    double mr = M_RHO * M_V_SCALE;
    cplx pre = 2.0 * I * C_POL; /* V1 = 2i c_pol, prop_pi = i/D4, brem = -i v -> i*(-i) = +1 */
    cplx mi_t=0, mf_t=0, mi_u=0, mf_u=0;

    for (int ipi = 0; ipi < 2; ipi++) {
        /* ipi=0: q2=Q-l emitted from pp: K_ext = Q - pp = pm + q3, v(q2) = 2pp - q2 = 2pp - 1*(Q-l)
         * ipi=1: q2=Q-l emitted from pm: K_ext = Q - pm = pp + q3, v(q2) = -2pm + q2 = -2pm + 1*(Q-l) */
        vec4 Ke = (ipi==0) ? sub4(Q, pp) : sub4(Q, pm);
        vec4 vc = (ipi==0) ? scl4(2.0, pp) : scl4(-2.0, pm);
        double sgn_l = (ipi==0) ? -1.0 : 1.0;
        lin3_form Flti, Fltf, Flui, Fluf;
        cplx C0ti[4][4], D0ti[4], C0tf[4][4], D0tf[4], C0ui[4][4], D0ui[4], C0uf[4][4], D0uf[4];
        build_lin3_chpt(pre, E1, vc, sgn_l, Wi,  &Flti, C0ti, D0ti);
        build_lin3_chpt(pre, E1, vc, sgn_l, Wf,  &Fltf, C0tf, D0tf);
        build_lin3_chpt(pre, E1, vc, sgn_l, Wis, &Flui, C0ui, D0ui);
        build_lin3_chpt(pre, E1, vc, sgn_l, Wfs, &Fluf, C0uf, D0uf);
        chpt_ctx cti={&Flti,C0ti,D0ti,km,Q}, ctf={&Fltf,C0tf,D0tf,km,Q};
        chpt_ctx cui={&Flui,C0ui,D0ui,kp,Q}, cuf={&Fluf,C0uf,D0uf,kp,Q};
        /* VMD: mr^2/(mr^2-l^2) * mr^2/(mr^2-(Q-l)^2) (q3^2=0 -> 1) */
        cplx t00i=box_cw_gen(cb_chpt,&cti,0,0,0,MPI_VAL,0,km,Q,Ke,N_tu,N_tu+4,eps_cw);
        cplx t0ri=box_cw_gen(cb_chpt,&cti,0,mr,G_RHO,MPI_VAL,0,km,Q,Ke,N_tu,N_tu+4,eps_cw);
        cplx tr0i=box_cw_gen(cb_chpt,&cti,1,mr,G_RHO,MPI_VAL,0,km,Q,Ke,N_tu,N_tu+4,eps_cw);
        cplx trri=box_massive_gen(cb_chpt,&cti,mr,G_RHO,mr,G_RHO,MPI_VAL,0,km,Q,Ke,N_tu,N_tu);
        cplx t00f=box_cw_gen(cb_chpt,&ctf,0,0,0,MPI_VAL,0,km,Q,Ke,N_tu,N_tu+4,eps_cw);
        cplx t0rf=box_cw_gen(cb_chpt,&ctf,0,mr,G_RHO,MPI_VAL,0,km,Q,Ke,N_tu,N_tu+4,eps_cw);
        cplx tr0f=box_cw_gen(cb_chpt,&ctf,1,mr,G_RHO,MPI_VAL,0,km,Q,Ke,N_tu,N_tu+4,eps_cw);
        cplx trrf=box_massive_gen(cb_chpt,&ctf,mr,G_RHO,mr,G_RHO,MPI_VAL,0,km,Q,Ke,N_tu,N_tu);
        mi_t += (t00i-t0ri-tr0i+trri); mf_t += (t00f-t0rf-tr0f+trrf);

        cplx u00i=box_cw_gen(cb_chpt,&cui,0,0,0,MPI_VAL,0,kp,Q,Ke,N_tu,N_tu+4,eps_cw);
        cplx u0ri=box_cw_gen(cb_chpt,&cui,0,mr,G_RHO,MPI_VAL,0,kp,Q,Ke,N_tu,N_tu+4,eps_cw);
        cplx ur0i=box_cw_gen(cb_chpt,&cui,1,mr,G_RHO,MPI_VAL,0,kp,Q,Ke,N_tu,N_tu+4,eps_cw);
        cplx urri=box_massive_gen(cb_chpt,&cui,mr,G_RHO,mr,G_RHO,MPI_VAL,0,kp,Q,Ke,N_tu,N_tu);
        cplx u00f=box_cw_gen(cb_chpt,&cuf,0,0,0,MPI_VAL,0,kp,Q,Ke,N_tu,N_tu+4,eps_cw);
        cplx u0rf=box_cw_gen(cb_chpt,&cuf,0,mr,G_RHO,MPI_VAL,0,kp,Q,Ke,N_tu,N_tu+4,eps_cw);
        cplx ur0f=box_cw_gen(cb_chpt,&cuf,1,mr,G_RHO,MPI_VAL,0,kp,Q,Ke,N_tu,N_tu+4,eps_cw);
        cplx urrf=box_massive_gen(cb_chpt,&cuf,mr,G_RHO,mr,G_RHO,MPI_VAL,0,kp,Q,Ke,N_tu,N_tu);
        mi_u += (u00i-u0ri-ur0i+urri); mf_u += (u00f-u0rf-ur0f+urrf);
    }
    *mi_tu = mi_t + mi_u;
    *mf_tu = mf_t - mf_u;
}

static void eval_channel_1loop(int ch, vec4 km, vec4 kp, vec4 pp, vec4 pm, vec4 q3,
                               const mat4 Wi[4], const mat4 Wf[4],
                               const mat4 Wis[4], const mat4 Wfs[4],
                               int N_s, int N_tu, double eps_cw,
                               double *ev_s, double *od_s, double *ev_tu, double *od_tu) {
    chan_s c = get_chan_s(ch);
    vec4 Q = add4(km, kp);
    cvec4 Jrho_lo;
    { cvec4 jr=rho_current(pp,pm); for(int i=0;i<4;i++) Jrho_lo.v[i]=GM[i]*jr.v[i]; }
    /* Exact prefactor from optical theorem / Wick contraction:
     *   The two internal photon attachments on the distinguishable e- -> e+ line cancel 1/2!
     *   (S_sym = 1, verified directly against KPPR pi0 -> e+e- BR = 6.3042e-8!)
     *   (1/4 spin avg) * 2 Re[B^* (+i e^8/(16 pi^2)) I] = -0.5 * e^8 / (16 pi^2) * Im(B^* I)
     *   = -e^8 / (32 pi^2) * Im(B^* I). */
    double norm = 0.5 * pow(4.0*PI*ALPHA, 4.0) / (16.0*PI*PI);
    double mr=M_RHO*M_V_SCALE, mom=M_OM*M_V_SCALE, mph=M_PHI*M_V_SCALE;
    cplx mi_s=0, mf_s=0, mi_tu=0, mf_tu=0;

    if (ch == 0) {
        poly_s p; build_poly_s(&c,km,Q,q3,Jrho_lo,pp,pm,Wi,Wf,3,&p);
        double s = dot4(Q,Q);
        cplx s1i,s1f,s2i,s2f;
        eval_s_pair_poly(&p,mr,G_RHO,mom,G_OM,s,N_s,&s1i,&s1f);
        eval_s_pair_poly(&p,mom,G_OM,mr,G_RHO,s,N_s,&s2i,&s2f);
        mi_s=0.5*(s1i+s2i); mf_s=0.5*(s1f+s2f);
        eval_tu_fast_PS(ch,km,kp,pp,pm,q3,Jrho_lo,Wi,Wf,Wis,Wfs,N_tu,eps_cw,&mi_tu,&mf_tu);
    } else if (ch == 1 || ch == 2) {
        poly_s p; build_poly_s(&c,km,Q,q3,Jrho_lo,pp,pm,Wi,Wf,3,&p);
        double s = dot4(Q,Q);
        double ws[3]={(ch==1)?CRR_ETA:CRR_ETAP,(ch==1)?COO_ETA:COO_ETAP,(ch==1)?CPP_ETA:CPP_ETAP};
        double ms[3]={mr,mom,mph}, gs[3]={G_RHO,G_OM,G_PHI};
        for (int iv=0;iv<3;iv++) {
            cplx si,sf;
            eval_s_pair_poly(&p,ms[iv],gs[iv],ms[iv],gs[iv],s,N_s,&si,&sf);
            mi_s+=ws[iv]*si; mf_s+=ws[iv]*sf;
        }
        eval_tu_fast_PS(ch,km,kp,pp,pm,q3,Jrho_lo,Wi,Wf,Wis,Wfs,N_tu,eps_cw,&mi_tu,&mf_tu);
    } else if (ch == 3 || ch == 4) {
        eval_s_pair(&c,mr,G_RHO,mr,G_RHO,km,Q,q3,Jrho_lo,pp,pm,Wi,Wf,3,N_s,&mi_s,&mf_s);
        eval_tu_fast_PS(ch,km,kp,pp,pm,q3,Jrho_lo,Wi,Wf,Wis,Wfs,N_tu,eps_cw,&mi_tu,&mf_tu);
    } else if (ch >= 5 && ch <= 7) {
        vmd_pair ps[4], pa[6]; double s = dot4(Q,Q);
        get_hkz_pairs(c.c_s, c.c_a1, c.c_a2, c.is_a10, ps, pa);
        poly_s p_s, p_a1, p_a2;
        c.pair_idx = 0; build_poly_s(&c,km,Q,q3,Jrho_lo,pp,pm,Wi,Wf,4,&p_s);
        c.pair_idx = 1; build_poly_s(&c,km,Q,q3,Jrho_lo,pp,pm,Wi,Wf,4,&p_a1);
        c.pair_idx = 2; build_poly_s(&c,km,Q,q3,Jrho_lo,pp,pm,Wi,Wf,4,&p_a2);
        for (int ip=0;ip<4;ip++) {
            cplx si,sf;
            eval_s_pair_poly(&p_s,ps[ip].m1,ps[ip].g1,ps[ip].m2,ps[ip].g2,s,N_s,&si,&sf);
            mi_s+=ps[ip].w*si; mf_s+=ps[ip].w*sf;
        }
        for (int ip=0;ip<6;ip++) {
            cplx si1,sf1,si2,sf2;
            eval_s_pair_poly(&p_a1,pa[ip].m1,pa[ip].g1,pa[ip].m2,pa[ip].g2,s,N_s,&si1,&sf1);
            eval_s_pair_poly(&p_a2,pa[ip].m1,pa[ip].g1,pa[ip].m2,pa[ip].g2,s,N_s,&si2,&sf2);
            mi_s+=pa[ip].w*(c.c_a1*si1+c.c_a2*si2); mf_s+=pa[ip].w*(c.c_a1*sf1+c.c_a2*sf2);
        }
    } else if (ch == 8 || ch == 10) {
        eval_s_pair(&c,mr,G_RHO,mr,G_RHO,km,Q,q3,Jrho_lo,pp,pm,Wi,Wf,3,N_s,&mi_s,&mf_s);
    } else if (ch == 9) {
        eval_s_pair(&c,mr,G_RHO,mr,G_RHO,km,Q,q3,Jrho_lo,pp,pm,Wi,Wf,3,N_s,&mi_s,&mf_s);
        eval_tu_chpt(km,kp,pp,pm,q3,Wi,Wf,Wis,Wfs,N_tu,eps_cw,&mi_tu,&mf_tu);
    }
    *ev_s  = -norm*cimag(mi_s);
    *od_s  = -norm*cimag(mf_s);
    *ev_tu = -norm*cimag(mi_tu);
    *od_tu = -norm*cimag(mf_tu);
}

/* PRNG + 3-body phase space + cuts */
static uint64_t rng_s[4];
static void seed_rng(uint64_t s) {
    rng_s[0]=0x9e3779b97f4a7c15ULL^s; rng_s[1]=0xbf58476d1ce4e5b9ULL^(s*3+1);
    rng_s[2]=0x94d049bb133111ebULL^(s*7+2); rng_s[3]=0x2545f4914f6cdd1dULL^(s*11+3);
}
static inline uint64_t rotl(uint64_t x, int k) { return (x<<k)|(x>>(64-k)); }
static inline double randu(void) {
    uint64_t res=rotl(rng_s[1]*5,7)*9, t=rng_s[1]<<17;
    rng_s[2]^=rng_s[0]; rng_s[3]^=rng_s[1]; rng_s[1]^=rng_s[2]; rng_s[0]^=rng_s[3];
    rng_s[2]^=t; rng_s[3]=rotl(rng_s[3],45);
    return (res>>11)*(1.0/9007199254740992.0);
}
static vec4 boost_to_lab(vec4 p, vec4 P, double M) {
    double E=P.v[0], bx=P.v[1]/E, by=P.v[2]/E, bz=P.v[3]/E, b2=bx*bx+by*by+bz*bz;
    if (b2<1e-24) return p;
    double gam=E/M, bp=bx*p.v[1]+by*p.v[2]+bz*p.v[3], fac=(gam-1)*bp/b2+gam*p.v[0];
    return (vec4){{gam*(p.v[0]+bp), p.v[1]+fac*bx, p.v[2]+fac*by, p.v[3]+fac*bz}};
}
static double sample_ps3(double sqs, double M2_min, double M2_max, double cmax_g, int is_sa,
                         vec4 *km, vec4 *kp, vec4 *pp, vec4 *pm, vec4 *q) {
    double s=sqs*sqs, be=sqrt(1.0-4*ME_VAL*ME_VAL/s), pe=0.5*sqs*be;
    *km=(vec4){{0.5*sqs,0,0,pe}}; *kp=(vec4){{0.5*sqs,0,0,-pe}};
    double eps_min=s-M2_max, eps_max=s-M2_min;
    double eps=eps_min*pow(eps_max/eps_min, randu()), M2=s-eps, jac_M2=eps*log(eps_max/eps_min);
    double cg, jac_cg;
    if (is_sa) {
        double lo=cos(15*PI/180), hi=1.0, sgn=(randu()<0.5)?1.0:-1.0;
        double zlo=log((1+be*lo)/(1-be*lo)), zhi=log((1+be*hi)/(1-be*hi)), z=zlo+randu()*(zhi-zlo);
        cg=sgn*(exp(z)-1)/(be*(exp(z)+1)); jac_cg=2.0*(zhi-zlo)*(1-be*be*cg*cg)/(2*be);
    } else {
        double zlo=log((1-be*cmax_g)/(1+be*cmax_g)), zhi=log((1+be*cmax_g)/(1-be*cmax_g)), z=zlo+randu()*(zhi-zlo);
        cg=(exp(z)-1)/(be*(exp(z)+1)); jac_cg=(zhi-zlo)*(1-be*be*cg*cg)/(2*be);
    }
    double sg=sqrt(fmax(0,1-cg*cg)), Eg=0.5*(s-M2)/sqs;
    *q=(vec4){{Eg,Eg*sg,0,Eg*cg}};
    vec4 P={{sqs-Eg,-Eg*sg,0,-Eg*cg}};
    double M=sqrt(M2), cm=-1+2*randu(), sm=sqrt(fmax(0,1-cm*cm)), phim=2*PI*randu();
    double bf=sqrt(1-4*MPI_VAL*MPI_VAL/M2), pf=0.5*M*bf;
    vec4 p1r={{0.5*M,pf*sm*cos(phim),pf*sm*sin(phim),pf*cm}}, p2r={{0.5*M,-p1r.v[1],-p1r.v[2],-p1r.v[3]}};
    *pp=boost_to_lab(p1r,P,M); *pm=boost_to_lab(p2r,P,M);
    double dPhi3=(1-M2/s)*bf/(1024*pow(PI,4.0));
    return (jac_M2*jac_cg*4*PI)*dPhi3/(2*s*be)*GEV2_TO_NB;
}
static int pass_cuts(int sc, vec4 pp, vec4 pm, vec4 q) {
    double deg=180/PI;
    double thp=acos(fmax(-1,fmin(1,vec3_cos(pp)))), thm=acos(fmax(-1,fmin(1,vec3_cos(pm)))), thg=acos(fmax(-1,fmin(1,vec3_cos(q))));
    double M2=dot4(add4(pp,pm),add4(pp,pm));
    if (sc==0) {
        if (q.v[0]<=0.020||thg*deg<50||thg*deg>130) return 0;
        if (thp*deg<50||thp*deg>130||thm*deg<50||thm*deg>130) return 0;
        if (fabs(pp.v[3])<=0.090&&vec3_pt(pp)<=0.160) return 0;
        if (fabs(pm.v[3])<=0.090&&vec3_pt(pm)<=0.160) return 0;
        return (M2>=0.10&&M2<=0.85);
    } else if (sc==1) {
        if (thg*deg>15&&thg*deg<165) return 0;
        if (thp*deg<50||thp*deg>130||thm*deg<50||thm*deg>130) return 0;
        if (fabs(pp.v[3])<=0.090&&vec3_pt(pp)<=0.160) return 0;
        if (fabs(pm.v[3])<=0.090&&vec3_pt(pm)<=0.160) return 0;
        return (M2>=0.35&&M2<=0.95);
    } else if (sc==2) {
        if (fabs(vec3_cos(pp))>=0.93||vec3_pt(pp)<=0.300) return 0;
        if (fabs(vec3_cos(pm))>=0.93||vec3_pt(pm)<=0.300) return 0;
        double cg=fabs(vec3_cos(q));
        if (!((cg<0.80&&q.v[0]>0.025)||(cg>0.86&&cg<0.92&&q.v[0]>0.050))) return 0;
        return (q.v[0]>=0.400);
    } else {
        if (thp<0.65||thp>2.75||vec3_mag(pp)<=1.0) return 0;
        if (thm<0.65||thm>2.75||vec3_mag(pm)<=1.0) return 0;
        return (thg>=0.60&&thg<=2.70&&q.v[0]>3.0);
    }
}
static double hvp_K(double s) {
    double res=0, du=1.0/400.0;
    for (int i=0;i<400;i++) { double z=(i+0.5)*du; res+=du*(z*z*(1-z))/(z*z+(1-z)*s/(M_MU_VAL*M_MU_VAL)); }
    return res;
}

/* KPPR pi0 -> e+e- exact check using the exact same quad_JK & pinch roots! */
static void run_kppr_check(void) {
    double s=M_PI0*M_PI0, r=ME_VAL/sqrt(s), beta=sqrt(1-4*ME_VAL*ME_VAL/s), Lb=log((1+beta)/(1-beta));
    double im_ex = PI/(2*beta)*Lb;
    double xs[64], ws[64]; get_gl(32, xs, ws);
    cplx tot=0;
    double m1s[4]={0,M_RHO,0,M_RHO}, m2s[4]={0,0,M_RHO,M_RHO}, sgns[4]={1,-1,-1,1};
    for (int term=0;term<4;term++) {
        double ma=m1s[term], mb=m2s[term];
        double pts[20]; int np=0; pts[np++]=0;
        double mults[4]={0.5,5,50,300};
        for (int k=0;k<4;k++) { if (mults[k]*r<0.45) pts[np++]=mults[k]*r; if (1-mults[k]*r>0.55) pts[np++]=1-mults[k]*r; }
        double dm2=ma*ma-mb*mb, ur=-1.0;
        double Aq=s*s-4*s*ME_VAL*ME_VAL, Bq=2.0*s*(dm2-s)+4*s*mb*mb, Cq=(dm2-s)*(dm2-s)-4*s*mb*mb, Dq=Bq*Bq-4*Aq*Cq;
        if (Dq>=0) {
            double sd=sqrt(Dq), u1=(-Bq-sd)/(2*Aq), u2=(-Bq+sd)/(2*Aq);
            if (u1>1e-12&&u1<1-1e-12) { pts[np++]=u1; ur=u1; }
            if (u2>1e-12&&u2<1-1e-12) { pts[np++]=u2; ur=u2; }
        }
        pts[np++]=1;
        for (int i=0;i<np-1;i++) for (int j=i+1;j<np;j++) if (pts[j]<pts[i]) { double t=pts[i]; pts[i]=pts[j]; pts[j]=t; }
        int np2=1; for (int i=1;i<np;i++) if (pts[i]-pts[np2-1]>1e-12) pts[np2++]=pts[i]; np=np2;
        for (int ip=0;ip<np-1;ip++) {
            double ai=pts[ip], bi=pts[ip+1]; if (bi-ai<1e-13) continue;
            for (int iu=0;iu<32;iu++) {
                double u, wu;
                if (ur>0 && fabs(bi-ur)<1e-11) { u=bi-(bi-ai)*xs[iu]*xs[iu]; wu=2.0*(bi-ai)*xs[iu]*ws[iu]; }
                else if (ur>0 && fabs(ai-ur)<1e-11) { u=ai+(bi-ai)*xs[iu]*xs[iu]; wu=2.0*(bi-ai)*xs[iu]*ws[iu]; }
                else { u=ai+(bi-ai)*xs[iu]; wu=(bi-ai)*ws[iu]; }
                double w1=1-u;
                double a=w1*w1*s; cplx b=w1*(ma*ma-mb*mb-w1*s), cc=u*u*ME_VAL*ME_VAL+w1*mb*mb-1e-20*I*fmax(s,ma*ma+mb*mb);
                cplx I1[3], KL[3]; quad_JK(a,b,cc,1,I1,NULL,KL);
                tot += sgns[term]*wu*w1*(-(0.25*s*s*beta*beta*u*u)*I1[0] + 1.5*s*KL[0]);
            }
        }
    }
    cplx Ak = 2.0*tot/s;
    double Gamma_gg = PI*ALPHA*ALPHA*F_PI0*F_PI0*M_PI0*M_PI0*M_PI0/4.0;
    double br_pred = (Gamma_gg/G_PI0)*2.0*pow(ALPHA*ME_VAL/(PI*M_PI0),2.0)*beta*(creal(Ak)*creal(Ak)+cimag(Ak)*cimag(Ak));
    printf("=== KPPR pi0 -> e+e- EXACT CHECK (VMD M_rho=%.5f GeV) ===\n", M_RHO);
    printf("  A_KPPR = %+.6f %+.6fi | exact Im = %+.6f | rel_Im_err = %.2e\n",
           creal(Ak), cimag(Ak), -im_ex, fabs(cimag(Ak)+im_ex)/im_ex);
    printf("  BR(pi0->ee) = %.4e (KPPR VMD 6.23e-8, PDG 6.46e-8)\n", br_pred);
}

static void run_mc_scenario(int sc, int N_acc, int N_s, int N_tu, double eps_cw,
                            const char *csv_prefix, int quiet, double out_ev[NCH], double out_ev_e[NCH],
                            double out_od[NCH], double out_afb[NCH], double out_damu[NCH],
                            double *out_lo, double *out_lo_e, double *out_afb_lo, double *out_amu_tot) {
    const double sqs_arr[4]={1.02,1.02,4.0,10.0};
    const double cmax_arr[4]={cos(50*PI/180),1.0,0.92,-cos(2.70)};
    const char *sc_name[4]={"KLOE-LA","KLOE-SA","BESIII","B"};
    double sqs=sqs_arr[sc], s=sqs*sqs;
    double M2_min=(sc==0)?0.10:(sc==1)?0.35:4*MPI_VAL*MPI_VAL*1.02;
    double M2_max=(sc==0)?0.85:(sc==1)?0.95:(sc==2)?(s-2*sqs*0.400):(s-2*sqs*3.0);
    const int NB = 16;
    double blo=(sc==0)?sqrt(0.10):(sc==1)?sqrt(0.35):0.30;
    double bhi=(sc==0)?sqrt(0.85):(sc==1)?sqrt(0.95):1.50;
    double b_lo[16]={0}, b_ev[NCH][16]={{0}}, b_od[NCH][16]={{0}};
    double b_F[16]={0}, b_B[16]={0}, b_Fsd[NCH][16]={{0}}, b_Bsd[NCH][16]={{0}};
    double sum_lo=0, sum_lo2=0, sum_isr=0, sum_fsr=0, sum_ifi=0, sum_F=0, sum_B=0;
    double sum_ev_s[NCH]={0}, sum_ev_tu[NCH]={0}, sum_od_s[NCH]={0}, sum_od_tu[NCH]={0};
    double sum_ev2[NCH]={0}, sum_od2[NCH]={0}, sum_Fsd[NCH]={0}, sum_Bsd[NCH]={0};

    int n_try=0, n_acc=0;
    while (n_acc < N_acc) {
        vec4 km, kp, pp, pm, q3;
        double wt = sample_ps3(sqs, M2_min, M2_max, cmax_arr[sc], sc==1, &km, &kp, &pp, &pm, &q3);
        n_try++;
        if (!pass_cuts(sc, pp, pm, q3)) continue;
        n_acc++;
        mat4 Wi[4], Wf[4], Wis[4], Wfs[4]; double m2i, m2f, m2if;
        build_born_W(km, kp, pp, pm, q3, Wi, Wf, &m2i, &m2f, &m2if);
        double d1,d2,d3; build_born_W(kp, km, pp, pm, q3, Wis, Wfs, &d1, &d2, &d3);
        double m2lo = m2i+m2f+m2if, xlo = wt*m2lo;
        sum_lo+=xlo; sum_lo2+=xlo*xlo; sum_isr+=wt*m2i; sum_fsr+=wt*m2f; sum_ifi+=wt*m2if;
        double cthp = vec3_cos(pp);
        if (cthp>0) sum_F+=xlo; else sum_B+=xlo;
        double Mpp = sqrt(dot4(add4(pp,pm),add4(pp,pm)));
        int ib = (int)((Mpp - blo)/(bhi - blo)*NB);
        if (ib>=0 && ib<NB) { b_lo[ib]+=xlo; if (cthp>0) b_F[ib]+=xlo; else b_B[ib]+=xlo; }
        for (int ch=0;ch<NCH;ch++) {
            double es, os, etu, otu;
            eval_channel_1loop(ch,km,kp,pp,pm,q3,Wi,Wf,Wis,Wfs,N_s,N_tu,eps_cw,&es,&os,&etu,&otu);
            double xet=wt*(es+etu), xot=wt*(os+otu);
            sum_ev_s[ch]+=wt*es; sum_ev_tu[ch]+=wt*etu;
            sum_od_s[ch]+=wt*os; sum_od_tu[ch]+=wt*otu;
            sum_ev2[ch]+=xet*xet; sum_od2[ch]+=xot*xot;
            if (cthp>0) sum_Fsd[ch]+=xet+xot; else sum_Bsd[ch]+=xet+xot;
            if (ib>=0 && ib<NB) { b_ev[ch][ib]+=xet; b_od[ch][ib]+=xot; if (cthp>0) b_Fsd[ch][ib]+=xet+xot; else b_Bsd[ch][ib]+=xet+xot; }
        }
    }
    double sig_lo = sum_lo/n_try, err_lo = sqrt(fmax(0, sum_lo2/n_try - sig_lo*sig_lo)/n_try);
    double afb_lo = (sum_F - sum_B)/(sum_F + sum_B);
    *out_lo=sig_lo; *out_lo_e=err_lo; *out_afb_lo=afb_lo;

    if (!quiet) {
        printf("\n=== SCENARIO %s (sqrt(s)=%.2f GeV, n_acc=%d, n_try=%d, Ns=%d, Ntu=%d, eps=%.0e) ===\n",
               sc_name[sc], sqs, n_acc, n_try, N_s, N_tu, eps_cw);
        printf("  LO: %.5f +/- %.5f nb (ISR=%.5f, FSR=%.5f, IFI=%.3e) | A_FB_LO=%.5f\n",
               sig_lo, err_lo, sum_isr/n_try, sum_fsr/n_try, sum_ifi/n_try, afb_lo);
        printf("  %-11s | %11s | %11s | %11s | %11s | %11s | %11s\n",
               "channel", "d_ev(tot)", "mc_err", "d_ev(s)", "d_ev(t+u)", "d_od(tot)", "dA_FB");
    }
    double sum_psat=0, sum_psat_od=0;
    for (int ch=0;ch<NCH;ch++) {
        double ev=(sum_ev_s[ch]+sum_ev_tu[ch])/n_try;
        double eve=sqrt(fmax(0, sum_ev2[ch]/n_try - ev*ev)/n_try);
        double od=(sum_od_s[ch]+sum_od_tu[ch])/n_try;
        double afb_n=((sum_F+sum_Fsd[ch])-(sum_B+sum_Bsd[ch]))/((sum_F+sum_Fsd[ch])+(sum_B+sum_Bsd[ch]));
        out_ev[ch]=ev/sig_lo; out_ev_e[ch]=eve/sig_lo; out_od[ch]=od/sig_lo; out_afb[ch]=afb_n-afb_lo;
        if (ch<=8) { sum_psat+=out_ev[ch]; sum_psat_od+=out_od[ch]; }
        if (!quiet)
            printf("  %-11s | %+11.3e | %11.3e | %+11.3e | %+11.3e | %+11.3e | %+11.3e\n",
                   CH_NAME[ch], out_ev[ch], out_ev_e[ch], (sum_ev_s[ch]/n_try)/sig_lo, (sum_ev_tu[ch]/n_try)/sig_lo, out_od[ch], out_afb[ch]);
    }
    if (!quiet)
        printf("  %-11s | %+11.3e | %11s | %11s | %11s | %+11.3e |\n", "SUM P+S+A+T", sum_psat, "-", "-", "-", sum_psat_od);

    double amu_tot = 0.0;
    for (int ch=0;ch<NCH;ch++) out_damu[ch]=0.0;
    if (sc==0 || sc==1) {
        FILE *fp = NULL;
        if (csv_prefix) {
            char fn[256]; snprintf(fn, sizeof(fn), "%s_%s_bins.csv", csv_prefix, (sc==0)?"kloe_la":"kloe_sa");
            fp = fopen(fn, "w");
            if (fp) {
                fprintf(fp, "M_pipi_GeV,dsigma_LO_nb_per_GeV,A_FB_LO");
                for (int ch=0;ch<NCH;ch++) fprintf(fp, ",d_ev_%s,d_od_%s", CH_NAME[ch], CH_NAME[ch]);
                fprintf(fp, "\n");
            }
        }
        double dm = (bhi - blo)/NB;
        double damu_ext_exact_sum = 0.0;
        for (int ib=0;ib<NB;ib++) {
            double mc=blo+(ib+0.5)*dm, sc_m=mc*mc, ds_c=2*mc*dm;
            double bp=sqrt(fmax(0, 1-4*MPI_VAL*MPI_VAL/sc_m));
            cplx Fv=F_pi_V(sc_m);
            double sig2pi_nb=(PI*ALPHA*ALPHA*bp*bp*bp/(3*sc_m))*(creal(Fv)*creal(Fv)+cimag(Fv)*cimag(Fv))*GEV2_TO_NB;
            double w_amu=(1.0/(4*pow(PI,3.0)))*hvp_K(sc_m)*(sig2pi_nb/GEV2_TO_NB)*ds_c*1e11;
            amu_tot += w_amu;
            if (fp) fprintf(fp, "%.4f,%.6e,%.6f", mc, (b_lo[ib]/n_try)/dm, (b_F[ib]+b_B[ib]>0)?(b_F[ib]-b_B[ib])/(b_F[ib]+b_B[ib]):0.0);
            double dev_psat_bin = 0.0;
            for (int ch=0;ch<NCH;ch++) {
                double dev = (b_lo[ib]>0) ? b_ev[ch][ib]/b_lo[ib] : 0.0;
                double dod = (b_lo[ib]>0) ? b_od[ch][ib]/b_lo[ib] : 0.0;
                out_damu[ch] += w_amu * dev;
                if (ch<=8) dev_psat_bin += dev;
                if (fp) fprintf(fp, ",%.6e,%.6e", dev, dod);
            }
            damu_ext_exact_sum += w_amu * (1.0/(1.0 + dev_psat_bin) - 1.0);
            if (fp) fprintf(fp, "\n");
        }
        if (fp) fclose(fp);
        *out_amu_tot = amu_tot;
        double dsum = 0;
        for (int ch=0;ch<NCH;ch++) if (ch<=8) dsum+=out_damu[ch];
        if (!quiet) {
            printf("  --- Delta a_mu^{pipi} (10^-11, window [%.3f, %.3f] GeV, a_mu_tot=%.2f) ---\n", blo, bhi, amu_tot);
            printf("  Convention: d_ev = Delta(dsigma_th)/dsigma_LO; extracted spectrum shifts by 1/(1+d_ev)-1 ~ -d_ev.\n");
            printf("    %-11s | %19s | %19s\n", "channel", "d_amu_ext (1st ord)", "d_amu_th (theory)");
            for (int ch=0;ch<NCH;ch++)
                printf("    %-11s | %+11.4f x 10^-11 | %+11.4f x 10^-11\n", CH_NAME[ch], -out_damu[ch], out_damu[ch]);
            printf("    SUM P+S+A+T | %+11.4f x 10^-11 | %+11.4f x 10^-11 (exact ext 1/(1+d)-1: %+.4f; excl. pi_box_EH=%+.4f ext)\n",
                   -dsum, dsum, damu_ext_exact_sum, -out_damu[10]);
        }
    }
}

/* ============================================================================
 * Strictly real-at-spacelike Kallen-Lehmann dispersive spectral density & helper
 * for f0(500): D_KL(K^2) = int_{4 m_pi^2}^{Lam^2} ds' rho_sigma(s') / (K^2 - s' + i0+)
 *   mode=0: S-wave pi-pi phase-space running-width BW (UV-normalizable, Z_inf ~ 0.703)
 *   mode=1: chiral Adler-zero S-wave running-width BW (UV-convergent unnormalized)
 * ============================================================================ */
static double rho_sigma(double s_val, double M_s, double G_s, int mode) {
    double sth = 4.0*MPI_VAL*MPI_VAL;
    if (s_val <= sth) return 0.0;
    double sig_s = sqrt(1.0 - sth/s_val);
    double sig_m = sqrt(1.0 - sth/(M_s*M_s));
    double mg = M_s * G_s * (sig_s / sig_m);
    if (mode == 1) {
        double sA = 0.5*MPI_VAL*MPI_VAL;
        mg *= (s_val - sA) / (M_s*M_s - sA);
    }
    double d = s_val - M_s*M_s;
    return (1.0/PI) * mg / (d*d + mg*mg);
}

/* Exact 3-body branching ratio BR(rho0 -> sigma* gamma -> pi0 pi0 gamma) / g_{rho sigma gamma}^2 [GeV^2]:
 *   prop_mode = 0 : const-W BW sigma with exact S-wave pi0pi0 phase space (g_spp^2 fixed to Gamma_sig at M_s)
 *   prop_mode = 1 : narrow-width approximation (Gamma_sig -> 0+)
 *   prop_mode = 2 : KL_Sw_norm  (unit-normalized S-wave spectral density, Lam=2.0 GeV)
 *   prop_mode = 3 : KL_Sw_unn   (unnormalized S-wave spectral density)
 *   prop_mode = 4 : KL_Ad_unn   (unnormalized chiral Adler-zero spectral density)
 *   prop_mode = 5 : const-W BW with flat (1/3) spectral weight (for comparison) */
static double br_rho_sg_unit(double M_s, double G_s, int prop_mode) {
    double mr2 = M_RHO*M_RHO;
    double bc_m = sqrt(fmax(0.0, 1.0 - 4.0*MPI_VAL*MPI_VAL/(M_s*M_s)));
    double b0_m = sqrt(fmax(0.0, 1.0 - 4.0*M_PI0*M_PI0/(M_s*M_s)));
    if (prop_mode == 1) {
        if (M_s >= M_RHO) return 0.0;
        double Eg = (mr2 - M_s*M_s)/(2.0*M_RHO);
        double frac0 = b0_m / (2.0*bc_m + b0_m);
        return frac0 * (ALPHA/3.0) * Eg*Eg*Eg / G_RHO;
    }
    double xs[64], ws[64]; get_gl(64, xs, ws);
    double s_lo = (prop_mode>=2 && prop_mode<=4) ? (4.0*MPI_VAL*MPI_VAL) : (4.0*M_PI0*M_PI0);
    double Z_norm = 1.0;
    if (prop_mode == 2) {
        double mmin = 2.0*MPI_VAL + 1e-6, Lam = 2.0, Z = 0.0;
        for (int k=0; k<64; k++) {
            double m = mmin + (Lam - mmin)*xs[k]*xs[k];
            double wm = (Lam - mmin)*2.0*xs[k]*ws[k];
            Z += rho_sigma(m*m, M_s, G_s, 0) * 2.0*m*wm;
        }
        Z_norm = Z;
    }
    double val = 0.0;
    for (int k=0; k<64; k++) {
        /* Smoothly map s' in [s_lo, M_rho^2] with square-root clustering at threshold */
        double u = xs[k]*xs[k], wu = 2.0*xs[k]*ws[k];
        double sp = s_lo + (mr2 - s_lo)*u, dsp = (mr2 - s_lo)*wu;
        double Eg = (mr2 - sp)/(2.0*M_RHO);
        double gam_u = (ALPHA/3.0) * Eg*Eg*Eg;
        double rho_0 = 0.0;
        if (prop_mode == 0) {
            double b0 = sqrt(fmax(0.0, 1.0 - 4.0*M_PI0*M_PI0/sp));
            double d = sp - M_s*M_s;
            /* (g_spp^2/(32 pi)) * b0 / pi = (M_s G_s / pi) * b0 / (2 bc_m + b0_m) */
            rho_0 = (1.0/PI) * (M_s*G_s * b0 / (2.0*bc_m + b0_m)) / (d*d + M_s*M_s*G_s*G_s);
        } else if (prop_mode == 5) {
            double d = sp - M_s*M_s;
            rho_0 = (1.0/(3.0*PI)) * (M_s*G_s) / (d*d + M_s*M_s*G_s*G_s);
        } else if (prop_mode == 2 || prop_mode == 3) {
            rho_0 = (1.0/3.0) * rho_sigma(sp, M_s, G_s, 0) / Z_norm;
        } else if (prop_mode == 4) {
            rho_0 = (1.0/3.0) * rho_sigma(sp, M_s, G_s, 1);
        }
        val += dsp * gam_u * rho_0;
    }
    return val / G_RHO;
}

static double g_rsg_from_br(double M_s, double G_s, double br_target, int prop_mode) {
    double bu = br_rho_sg_unit(M_s, G_s, prop_mode);
    return (bu > 0.0) ? sqrt(br_target / bu) : 0.0;
}

static void eval_tu_f0_unit(const lin3_ctx *cti, const lin3_ctx *ctf,
                            const lin3_ctx *cui, const lin3_ctx *cuf,
                            double MX, double GX, vec4 km, vec4 kp, vec4 Q, vec4 q3,
                            int N_tu, double eps_cw, cplx *mi_tu, cplx *mf_tu) {
    double mr = M_RHO * M_V_SCALE;
    cplx t00i = box_cw_gen(cb_lin3,cti,0,0,0,MX,GX,km,Q,q3,N_tu,N_tu+4,eps_cw);
    cplx u00i = box_cw_gen(cb_lin3,cui,0,0,0,MX,GX,kp,Q,q3,N_tu,N_tu+4,eps_cw);
    cplx t0ri = box_cw_gen(cb_lin3,cti,0,mr,G_RHO,MX,GX,km,Q,q3,N_tu,N_tu+4,eps_cw);
    cplx u0ri = box_cw_gen(cb_lin3,cui,0,mr,G_RHO,MX,GX,kp,Q,q3,N_tu,N_tu+4,eps_cw);
    cplx tr0i = box_cw_gen(cb_lin3,cti,1,mr,G_RHO,MX,GX,km,Q,q3,N_tu,N_tu+4,eps_cw);
    cplx ur0i = box_cw_gen(cb_lin3,cui,1,mr,G_RHO,MX,GX,kp,Q,q3,N_tu,N_tu+4,eps_cw);
    cplx trri = box_massive_gen(cb_lin3,cti,mr,G_RHO,mr,G_RHO,MX,GX,km,Q,q3,N_tu,N_tu);
    cplx urri = box_massive_gen(cb_lin3,cui,mr,G_RHO,mr,G_RHO,MX,GX,kp,Q,q3,N_tu,N_tu);
    *mi_tu = (t00i - t0ri - tr0i + trri) + (u00i - u0ri - ur0i + urri);

    if (ctf && cuf && mf_tu) {
        cplx t00f = box_cw_gen(cb_lin3,ctf,0,0,0,MX,GX,km,Q,q3,N_tu,N_tu+4,eps_cw);
        cplx u00f = box_cw_gen(cb_lin3,cuf,0,0,0,MX,GX,kp,Q,q3,N_tu,N_tu+4,eps_cw);
        cplx t0rf = box_cw_gen(cb_lin3,ctf,0,mr,G_RHO,MX,GX,km,Q,q3,N_tu,N_tu+4,eps_cw);
        cplx u0rf = box_cw_gen(cb_lin3,cuf,0,mr,G_RHO,MX,GX,kp,Q,q3,N_tu,N_tu+4,eps_cw);
        cplx tr0f = box_cw_gen(cb_lin3,ctf,1,mr,G_RHO,MX,GX,km,Q,q3,N_tu,N_tu+4,eps_cw);
        cplx ur0f = box_cw_gen(cb_lin3,cuf,1,mr,G_RHO,MX,GX,kp,Q,q3,N_tu,N_tu+4,eps_cw);
        cplx trrf = box_massive_gen(cb_lin3,ctf,mr,G_RHO,mr,G_RHO,MX,GX,km,Q,q3,N_tu,N_tu);
        cplx urrf = box_massive_gen(cb_lin3,cuf,mr,G_RHO,mr,G_RHO,MX,GX,kp,Q,q3,N_tu,N_tu);
        *mf_tu = (t00f - t0rf - tr0f + trrf) - (u00f - u0rf - ur0f + urrf);
    }
}

static double compute_bin_damu_th(int sc, const double b_lo[16], const double b_ev[16]) {
    const int NB = 16;
    double blo = (sc==0) ? sqrt(0.10) : sqrt(0.35);
    double bhi = (sc==0) ? sqrt(0.85) : sqrt(0.95);
    double dm = (bhi - blo)/NB, damu = 0.0;
    for (int ib=0; ib<NB; ib++) {
        double mc = blo + (ib+0.5)*dm, sc_m = mc*mc, ds_c = 2*mc*dm;
        double bp = sqrt(fmax(0, 1-4*MPI_VAL*MPI_VAL/sc_m));
        cplx Fv = F_pi_V(sc_m);
        double sig2pi = (PI*ALPHA*ALPHA*bp*bp*bp/(3*sc_m))*(creal(Fv)*creal(Fv)+cimag(Fv)*cimag(Fv));
        double w_amu = (1.0/(4*pow(PI,3.0)))*hvp_K(sc_m)*sig2pi*ds_c*1e11;
        double dev = (b_lo[ib]>0) ? b_ev[ib]/b_lo[ib] : 0.0;
        damu += w_amu * dev;
    }
    return damu;
}

static void run_expanded_scan_scenario(int sc, int N_acc, const char *csv_prefix) {
    const char *sc_name = (sc==0) ? "KLOE-LA" : "KLOE-SA";
    const double sqs = 1.02;
    const double cmax = (sc==0) ? cos(50*PI/180) : 1.0;
    const double M2_min = (sc==0) ? 0.10 : 0.35;
    const double M2_max = (sc==0) ? 0.85 : 0.95;
    const int NB = 16;
    const double blo = sqrt(M2_min), bhi = sqrt(M2_max);
    const int N_s = 12, N_tu = 10;
    const double eps_cw = 1e-6;
    const double norm = 0.5 * pow(4.0*PI*ALPHA, 4.0) / (16.0*PI*PI);

    /* Reset parameters to baseline (SND data-constrained g_{rho sigma gamma}) */
    M_V_SCALE=1.0; M_SIG=0.450; G_SIG=0.500; F1_SIG=0.3005;
    BR_RHO_SG = 1.9e-5;
    G_RSG = g_rsg_from_br(M_SIG, G_SIG, BR_RHO_SG, 0);
    G_F0=0.050; CS_F1=0.95; CA1_F1=-0.16; CA2_F1=0.47;
    G_F2GG=0.2492; C_POL=0.022826;

    /* Pass 1: Baseline (all 11 channels, exact headline seed 20261225ULL + sc*10007ULL) */
    seed_rng(20261225ULL + sc*10007ULL);
    double base_ev[NCH], base_eve[NCH], base_od[NCH], base_afb[NCH], base_damu[NCH];
    double base_lo, base_loe, base_afbl, base_amut;
    run_mc_scenario(sc, N_acc, N_s, N_tu, eps_cw, csv_prefix, 0,
                    base_ev, base_eve, base_od, base_afb, base_damu,
                    &base_lo, &base_loe, &base_afbl, &base_amut);

    /* Pass 2: VMD_mass_x1.29 (all 11 channels, exact same RNG seed, quiet) */
    M_V_SCALE = 1.29;
    seed_rng(20261225ULL + sc*10007ULL);
    double vmd_ev[NCH], vmd_eve[NCH], vmd_od[NCH], vmd_afb[NCH], vmd_damu[NCH];
    double vmd_lo, vmd_loe, vmd_afbl, vmd_amut;
    run_mc_scenario(sc, N_acc, N_s, N_tu, eps_cw, NULL, 1,
                    vmd_ev, vmd_eve, vmd_od, vmd_afb, vmd_damu,
                    &vmd_lo, &vmd_loe, &vmd_afbl, &vmd_amut);
    M_V_SCALE = 1.0;

    /* Pass 3: Correlated single-channel variations on the EXACT same event stream!
     * f0(500) mass/width/NWA (8 direct points, each re-matched to BR_SND = 1.9e-5)
     * + 12-node shared Kallen-Lehmann (7 KL variations, each re-matched to BR_SND = 1.9e-5)
     * + f0(980) (2 points) + f1/f1'/a1^0 (3 points). */
    const double f0_m[8] = {0.40, 0.50, 0.55, 0.45, 0.45, 0.40, 0.55, 0.45};
    const double f0_g[8] = {0.50, 0.50, 0.50, 0.40, 0.70, 0.40, 0.70, 0.005}; /* [7] = NWA (G_reg=0.005, N_tu=14) */
    double f0_coeff[8], f0_grsg[8];
    for (int i=0; i<8; i++) {
        double f1 = 0.3005 * sqrt(0.450 / f0_m[i]); /* fixed Gamma_gg = 1.7 keV */
        int pmode = (i==7) ? 1 : 0;
        f0_grsg[i] = g_rsg_from_br(f0_m[i], (i==7)?0.50:f0_g[i], BR_RHO_SG, pmode);
        f0_coeff[i] = (f1 / f0_m[i]) * f0_grsg[i] * S_SIGN_SWITCH;
    }
    const double base_f0_coeff = (0.3005 / 0.450) * G_RSG * S_SIGN_SWITCH;

    /* 7 Kallen-Lehmann variations sharing 12 quadrature nodes m_k in [2 m_pi, 2.0 GeV], G_reg=0.008, N_tu=10:
     *   0: KL_Sw_norm   (M=0.45, G=0.50, mode=0, normalized,   re-matched to BR_SND)
     *   1: KL_Sw_unn    (M=0.45, G=0.50, mode=0, unnormalized, re-matched to BR_SND)
     *   2: KL_Ad_unn    (M=0.45, G=0.50, mode=1, unnormalized, re-matched to BR_SND)
     *   3: KL_M040      (M=0.40, G=0.50, mode=0, normalized,   re-matched to BR_SND)
     *   4: KL_M055      (M=0.55, G=0.50, mode=0, normalized,   re-matched to BR_SND)
     *   5: KL_M40G40    (M=0.40, G=0.40, mode=0, normalized,   re-matched to BR_SND)
     *   6: KL_M55G70    (M=0.55, G=0.70, mode=0, normalized,   re-matched to BR_SND) */
    const int Nsp = 12;
    const double G_kl_reg = 0.008;
    const int N_tu_kl = 10;
    const double mmin = 2.0*MPI_VAL + 1e-4, Lam = 2.0;
    double xs_sp[64], ws_sp[64]; get_gl(Nsp, xs_sp, ws_sp);
    double m_nodes[16], dsp_nodes[16];
    for (int k=0; k<Nsp; k++) {
        double m = mmin + (Lam - mmin)*xs_sp[k]*xs_sp[k];
        double wm = (Lam - mmin)*2.0*xs_sp[k]*ws_sp[k];
        m_nodes[k] = m; dsp_nodes[k] = 2.0*m*wm;
    }
    const double kl_m[7] = {0.45, 0.45, 0.45, 0.40, 0.55, 0.40, 0.55};
    const double kl_g[7] = {0.50, 0.50, 0.50, 0.50, 0.50, 0.40, 0.70};
    const int kl_mode[7] = {0, 0, 1, 0, 0, 0, 0};
    const int kl_norm[7] = {1, 0, 0, 1, 1, 1, 1};
    const int kl_pmode[7] = {2, 3, 4, 2, 2, 2, 2};
    double kl_w[7][16], kl_Z[7], kl_coeff[7], kl_grsg[7];
    for (int j=0; j<7; j++) {
        double Z = 0.0;
        for (int k=0; k<Nsp; k++) {
            double r = rho_sigma(m_nodes[k]*m_nodes[k], kl_m[j], kl_g[j], kl_mode[j]) * dsp_nodes[k];
            kl_w[j][k] = r; Z += r;
        }
        kl_Z[j] = Z;
        if (kl_norm[j]) for (int k=0; k<Nsp; k++) kl_w[j][k] /= Z;
        double f1 = 0.3005 * sqrt(0.450 / kl_m[j]);
        kl_grsg[j] = g_rsg_from_br(kl_m[j], kl_g[j], BR_RHO_SG, kl_pmode[j]);
        kl_coeff[j] = (f1 / kl_m[j]) * kl_grsg[j] * S_SIGN_SWITCH;
    }
    printf("\n=== KL SPECTRAL WEIGHTS & SND-MATCHED g_rsg (Nsp=%d, Lam=%.1f GeV, G_reg=%.3f, N_tu=%d) ===\n", Nsp, Lam, G_kl_reg, N_tu_kl);
    printf("  Z(KL_Sw 0.45/0.50)=%.5f (g=%.4f) | Z(KL_Ad)=%.5f (g=%.4f) | KL_Sw_unn (g=%.4f) | NWA (g=%.4f) | const-W (g=%.4f)\n",
           kl_Z[0], kl_grsg[0], kl_Z[2], kl_grsg[2], kl_grsg[1], f0_grsg[7], G_RSG);

    double sum_lo=0, sum_F=0, sum_B=0, b_lo[16]={0};
    /* Accumulators */
    double f0_sum_ev[8]={0}, f0_sum_od[8]={0}, f0_sum_F[8]={0}, f0_sum_B[8]={0}, f0_b_ev[8][16]={{0}}, f0_b_od[8][16]={{0}};
    double kl_sum_ev[7]={0}, kl_sum_od[7]={0}, kl_sum_F[7]={0}, kl_sum_B[7]={0}, kl_b_ev[7][16]={{0}}, kl_b_od[7][16]={{0}};
    double base_f0_b_ev[16]={0}, base_f0_b_od[16]={0};
    double f980_sum_ev[2]={0}, f980_b_ev[2][16]={{0}};
    double f1_sum_ev[3][3]={{0}}, f1_b_ev[3][3][16]={{{0}}}; /* [var][ch-5] */

    seed_rng(20261225ULL + sc*10007ULL);
    int n_try = 0, n_acc = 0;
    while (n_acc < N_acc) {
        vec4 km, kp, pp, pm, q3;
        double wt = sample_ps3(sqs, M2_min, M2_max, cmax, sc==1, &km, &kp, &pp, &pm, &q3);
        n_try++;
        if (!pass_cuts(sc, pp, pm, q3)) continue;
        n_acc++;

        mat4 Wi[4], Wf[4], Wis[4], Wfs[4]; double m2i,m2f,m2if,d1,d2,d3;
        build_born_W(km,kp,pp,pm,q3,Wi,Wf,&m2i,&m2f,&m2if);
        build_born_W(kp,km,pp,pm,q3,Wis,Wfs,&d1,&d2,&d3);
        double xlo = wt*(m2i+m2f+m2if);
        sum_lo += xlo;
        double cthp = vec3_cos(pp);
        if (cthp>0) sum_F += xlo; else sum_B += xlo;
        vec4 Q = add4(km, kp), P = sub4(Q, q3);
        double Mpp = sqrt(dot4(P,P));
        int ib = (int)((Mpp - blo)/(bhi - blo)*NB);
        if (ib>=0 && ib<NB) b_lo[ib] += xlo;

        /* Prebuild shared unit-coupling lin3_form for f0(500) */
        cvec4 Jlo; { cvec4 jr=rho_current(pp,pm); for(int i=0;i<4;i++) Jlo.v[i]=GM[i]*jr.v[i]; }
        cplx E1[4][4][4], E2[4][4];
        build_E1_V1(1, neg4(q3), E1);
        build_E2_V2(1, neg4(P), Jlo, E2);
        lin3_form Fti, Ftf, Fui, Fuf;
        build_lin3_form(-I, E1, E2, Wi,  &Fti);
        build_lin3_form(-I, E1, E2, Wf,  &Ftf);
        build_lin3_form(-I, E1, E2, Wis, &Fui);
        build_lin3_form(-I, E1, E2, Wfs, &Fuf);
        lin3_ctx cti={&Fti,km,Q}, ctf={&Ftf,km,Q}, cui={&Fui,kp,Q}, cuf={&Fuf,kp,Q};

        /* Baseline f0(500) binned for CSV comparison */
        {
            cplx mi, mf;
            eval_tu_f0_unit(&cti,&ctf,&cui,&cuf, 0.45, 0.50, km,kp,Q,q3, N_tu, eps_cw, &mi, &mf);
            double xev = wt * (-norm * base_f0_coeff * cimag(mi));
            double xod = wt * (-norm * base_f0_coeff * cimag(mf));
            if (ib>=0 && ib<NB) { base_f0_b_ev[ib] += xev; base_f0_b_od[ib] += xod; }
        }

        /* 8 direct f0(500) variations (mass/width/corners + NWA) */
        for (int i=0; i<8; i++) {
            int nt = (i==7) ? 14 : N_tu;
            int need_od = (i==7); /* compute d_od/dA_FB for NWA (and KL below) */
            cplx mi=0, mf=0;
            eval_tu_f0_unit(&cti, need_od?&ctf:NULL, &cui, need_od?&cuf:NULL,
                            f0_m[i], f0_g[i], km,kp,Q,q3, nt, eps_cw, &mi, need_od?&mf:NULL);
            double xev = wt * (-norm * f0_coeff[i] * cimag(mi));
            double xod = need_od ? wt * (-norm * f0_coeff[i] * cimag(mf)) : 0.0;
            f0_sum_ev[i] += xev; f0_sum_od[i] += xod;
            if (cthp>0) f0_sum_F[i] += xev + xod; else f0_sum_B[i] += xev + xod;
            if (ib>=0 && ib<NB) { f0_b_ev[i][ib] += xev; f0_b_od[i][ib] += xod; }
        }

        /* 12 shared Kallen-Lehmann spectral mass nodes -> all 7 KL variations at once! */
        cplx mi_kl[7]={0}, mf_kl[7]={0};
        for (int k=0; k<Nsp; k++) {
            cplx mk_i=0, mk_f=0;
            eval_tu_f0_unit(&cti,&ctf,&cui,&cuf, m_nodes[k], G_kl_reg, km,kp,Q,q3, N_tu_kl, eps_cw, &mk_i, &mk_f);
            for (int j=0; j<7; j++) {
                mi_kl[j] += kl_w[j][k] * mk_i;
                if (j<=2) mf_kl[j] += kl_w[j][k] * mk_f;
            }
        }
        for (int j=0; j<7; j++) {
            double xev = wt * (-norm * kl_coeff[j] * cimag(mi_kl[j]));
            double xod = (j<=2) ? wt * (-norm * kl_coeff[j] * cimag(mf_kl[j])) : 0.0;
            kl_sum_ev[j] += xev; kl_sum_od[j] += xod;
            if (cthp>0) kl_sum_F[j] += xev + xod; else kl_sum_B[j] += xev + xod;
            if (ib>=0 && ib<NB) { kl_b_ev[j][ib] += xev; kl_b_od[j][ib] += xod; }
        }

        /* f0(980) width variations (G_F0 = 0.030, 0.070) */
        const double g980[2] = {0.030, 0.070};
        for (int i=0; i<2; i++) {
            G_F0 = g980[i];
            double es,os,etu,otu;
            eval_channel_1loop(4,km,kp,pp,pm,q3,Wi,Wf,Wis,Wfs,N_s,N_tu,eps_cw,&es,&os,&etu,&otu);
            double xev = wt*(es+etu);
            f980_sum_ev[i] += xev;
            if (ib>=0 && ib<NB) f980_b_ev[i][ib] += xev;
        }
        G_F0 = 0.050;

        /* f1 / f1' / a1^0 coupling variations (s-channel only, very fast!) */
        const double f1p[3][3] = {{0.76, -0.07, 0.09}, {1.08, -0.16, 0.47}, {0.95, -0.16, 0.72}};
        for (int iv=0; iv<3; iv++) {
            CS_F1=f1p[iv][0]; CA1_F1=f1p[iv][1]; CA2_F1=f1p[iv][2];
            for (int ch=5; ch<=7; ch++) {
                double es,os,etu,otu;
                eval_channel_1loop(ch,km,kp,pp,pm,q3,Wi,Wf,Wis,Wfs,N_s,N_tu,eps_cw,&es,&os,&etu,&otu);
                double xev = wt*(es+etu);
                f1_sum_ev[iv][ch-5] += xev;
                if (ib>=0 && ib<NB) f1_b_ev[iv][ch-5][ib] += xev;
            }
        }
        CS_F1=0.95; CA1_F1=-0.16; CA2_F1=0.47;
    }

    double sig_lo = sum_lo / n_try;
    double afb_lo = (sum_F - sum_B)/(sum_F + sum_B);
    double base_sum_psat = 0, base_damu_psat = 0;
    for (int ch=0; ch<=8; ch++) { base_sum_psat += base_ev[ch]; base_damu_psat += base_damu[ch]; }
    double vmd_sum_psat = 0, vmd_damu_psat = 0;
    for (int ch=0; ch<=8; ch++) { vmd_sum_psat += vmd_ev[ch]; vmd_damu_psat += vmd_damu[ch]; }

    printf("\n=== EXPANDED MODEL-UNCERTAINTY SCAN %s (N_acc=%d, Ns=%d, Ntu=%d, eps=%.0e) ===\n",
           sc_name, N_acc, N_s, N_tu, eps_cw);
    printf("  (d_amu_ext = -sum w_b d_ev(b) is 1st-order shift in extracted a_mu^{pipi}; d_amu_th = -d_amu_ext)\n");

    #define PRINT_SCAN_ROW(label, sum_psat, damu_th, v_f0, v_f1, v_a10, v_f2, v_chpt) \
        printf("SCAN %-18s %s | SUM_PSAT=%+.3e | d_amu_ext=%+.4f | d_amu_th=%+.4f | f0(500)=%+.3e f1=%+.3e a10=%+.3e f2=%+.3e ChPT=%+.3e\n", \
               label, sc_name, (sum_psat), -(damu_th), (damu_th), (v_f0), (v_f1), (v_a10), (v_f2), (v_chpt))

    /* 1. Baseline & VMD */
    PRINT_SCAN_ROW("baseline",       base_sum_psat, base_damu_psat, base_ev[3], base_ev[5], base_ev[7], base_ev[8], base_ev[9]);
    PRINT_SCAN_ROW("VMD_mass_x1.29", vmd_sum_psat,  vmd_damu_psat,  vmd_ev[3],  vmd_ev[5],  vmd_ev[7],  vmd_ev[8],  vmd_ev[9]);

    /* 1b. Direct g_{rho sigma gamma} coupling & sign variations (exact algebraic rescaling of V2) */
    {
        double r_m1 = sqrt((1.9e-5 - hypot(0.8e-5, 0.4e-5)) / 1.9e-5);
        double r_p1 = sqrt((1.9e-5 + hypot(0.9e-5, 0.4e-5)) / 1.9e-5);
        double r_cmd = sqrt(2.0e-5 / 1.9e-5);
        double r_st = sqrt(4.1e-5 / 1.9e-5);
        double r_pt = sqrt(4.5e-5 / 1.9e-5);
        double r_vmd = ((0.3005/0.450)*G_RG) / G_RSG;
        struct { const char *name; double r; } gvars[8] = {
            {"f0_g_SND_m1sig",  r_m1},  {"f0_g_SND_p1sig",  r_p1},
            {"f0_g_CMD2",       r_cmd}, {"f0_g_SND_tot",    r_st},
            {"f0_g_PDG_tot",    r_pt},  {"f0_g_neg_SND",   -1.0},
            {"f0_g_neg_p1sig", -r_p1},  {"f0_VMD_unconst",  r_vmd}
        };
        for (int i=0; i<8; i++) {
            double r = gvars[i].r;
            PRINT_SCAN_ROW(gvars[i].name, base_sum_psat + (r-1.0)*base_ev[3], base_damu_psat + (r-1.0)*base_damu[3],
                           r*base_ev[3], base_ev[5], base_ev[7], base_ev[8], base_ev[9]);
        }
        /* Combined VMD_mass_x1.29 + SND -1sig (still positive g_{rho sigma gamma} > 0!) */
        PRINT_SCAN_ROW("VMD129_SND_m1sig", vmd_sum_psat + (r_m1-1.0)*vmd_ev[3], vmd_damu_psat + (r_m1-1.0)*vmd_damu[3],
                       r_m1*vmd_ev[3], vmd_ev[5], vmd_ev[7], vmd_ev[8], vmd_ev[9]);
        /* Combined VMD_mass_x1.29 + opposite sign g_{rho sigma gamma} < 0 */
        PRINT_SCAN_ROW("VMD129_neg_SND", vmd_sum_psat - 2.0*vmd_ev[3], vmd_damu_psat - 2.0*vmd_damu[3],
                       -vmd_ev[3], vmd_ev[5], vmd_ev[7], vmd_ev[8], vmd_ev[9]);
    }

    /* 2. f0(980) width */
    const char *n980[2] = {"f0_980_G030", "f0_980_G070"};
    for (int i=0; i<2; i++) {
        double ev4 = (f980_sum_ev[i]/n_try)/sig_lo;
        double d4 = compute_bin_damu_th(sc, b_lo, f980_b_ev[i]);
        PRINT_SCAN_ROW(n980[i], base_sum_psat - base_ev[4] + ev4, base_damu_psat - base_damu[4] + d4,
                       base_ev[3], base_ev[5], base_ev[7], base_ev[8], base_ev[9]);
    }

    /* 3. f0(500) Gamma_gg (exact algebraic rescaling of V1 ONLY: sqrt(Ggg/1.7), V2 fixed by SND!) */
    struct { const char *name; double ggg; } gggs[3] = {
        {"f0_500_Ggg1.3", 1.3}, {"f0_500_Ggg1.37", 1.37}, {"f0_500_Ggg2.1", 2.1}
    };
    for (int i=0; i<3; i++) {
        double r = sqrt(gggs[i].ggg / 1.7);
        PRINT_SCAN_ROW(gggs[i].name, base_sum_psat + (r-1.0)*base_ev[3], base_damu_psat + (r-1.0)*base_damu[3],
                       r*base_ev[3], base_ev[5], base_ev[7], base_ev[8], base_ev[9]);
    }

    /* 4. f0(500) mass, width, PDG corners, and NWA (strictly real at spacelike K^2<0) */
    const char *nf0[8] = {
        "f0_500_M040", "f0_500_M050", "f0_500_M055",
        "f0_500_G040", "f0_500_G070",
        "f0_500_M040_G040", "f0_500_M055_G070",
        "f0_500_NWA"
    };
    for (int i=0; i<8; i++) {
        double ev3 = (f0_sum_ev[i]/n_try)/sig_lo;
        double d3 = compute_bin_damu_th(sc, b_lo, f0_b_ev[i]);
        PRINT_SCAN_ROW(nf0[i], base_sum_psat - base_ev[3] + ev3, base_damu_psat - base_damu[3] + d3,
                       ev3, base_ev[5], base_ev[7], base_ev[8], base_ev[9]);
    }

    /* 5. f0(500) strictly real-at-spacelike Kallen-Lehmann dispersive spectral propagators */
    const char *nkl[7] = {
        "f0_500_KL_Sw_norm", "f0_500_KL_Sw_unn", "f0_500_KL_Ad_unn",
        "f0_500_KL_M040", "f0_500_KL_M055", "f0_500_KL_M40G40", "f0_500_KL_M55G70"
    };
    for (int j=0; j<7; j++) {
        double ev3 = (kl_sum_ev[j]/n_try)/sig_lo;
        double d3 = compute_bin_damu_th(sc, b_lo, kl_b_ev[j]);
        PRINT_SCAN_ROW(nkl[j], base_sum_psat - base_ev[3] + ev3, base_damu_psat - base_damu[3] + d3,
                       ev3, base_ev[5], base_ev[7], base_ev[8], base_ev[9]);
    }

    /* 6. f1/a1, f2, ChPT */
    const char *nf1[3] = {"f1_HKZ_phig", "f1_Cs_plus1sig", "f1_Ca2_plus1sig"};
    for (int iv=0; iv<3; iv++) {
        double e5=(f1_sum_ev[iv][0]/n_try)/sig_lo, e6=(f1_sum_ev[iv][1]/n_try)/sig_lo, e7=(f1_sum_ev[iv][2]/n_try)/sig_lo;
        double d5=compute_bin_damu_th(sc,b_lo,f1_b_ev[iv][0]);
        double d6=compute_bin_damu_th(sc,b_lo,f1_b_ev[iv][1]);
        double d7=compute_bin_damu_th(sc,b_lo,f1_b_ev[iv][2]);
        double dsum = base_sum_psat - (base_ev[5]+base_ev[6]+base_ev[7]) + (e5+e6+e7);
        double ddamu = base_damu_psat - (base_damu[5]+base_damu[6]+base_damu[7]) + (d5+d6+d7);
        PRINT_SCAN_ROW(nf1[iv], dsum, ddamu, base_ev[3], e5, e7, base_ev[8], base_ev[9]);
    }
    {
        double r = 1.66 / 1.42;
        PRINT_SCAN_ROW("f2_BR_plus1sig", base_sum_psat + (r-1.0)*base_ev[8], base_damu_psat + (r-1.0)*base_damu[8],
                       base_ev[3], base_ev[5], base_ev[7], r*base_ev[8], base_ev[9]);
    }
    /* Exact combined g>0 sign-flip check on the SAME event stream (M_V = M_rho, g_{rho sigma gamma} > 0):
     *   f1_HKZ_phig + f0(KL_Ad_unn at SND -1sig) [+ f2_BR_plus1sig] */
    {
        double r_m1 = sqrt((1.9e-5 - hypot(0.8e-5, 0.4e-5)) / 1.9e-5);
        double e3_kl = r_m1 * (kl_sum_ev[2]/n_try)/sig_lo;
        double d3_kl = r_m1 * compute_bin_damu_th(sc, b_lo, kl_b_ev[2]);
        double f1e5=(f1_sum_ev[0][0]/n_try)/sig_lo, f1e6=(f1_sum_ev[0][1]/n_try)/sig_lo, f1e7=(f1_sum_ev[0][2]/n_try)/sig_lo;
        double f1d5=compute_bin_damu_th(sc,b_lo,f1_b_ev[0][0]);
        double f1d6=compute_bin_damu_th(sc,b_lo,f1_b_ev[0][1]);
        double f1d7=compute_bin_damu_th(sc,b_lo,f1_b_ev[0][2]);
        double s_comb1 = base_sum_psat - base_ev[3] + e3_kl - (base_ev[5]+base_ev[6]+base_ev[7]) + (f1e5+f1e6+f1e7);
        double d_comb1 = base_damu_psat - base_damu[3] + d3_kl - (base_damu[5]+base_damu[6]+base_damu[7]) + (f1d5+f1d6+f1d7);
        PRINT_SCAN_ROW("f1phig_KLAd_m1s", s_comb1, d_comb1, e3_kl, f1e5, f1e7, base_ev[8], base_ev[9]);
        double rf2 = 1.66 / 1.42;
        PRINT_SCAN_ROW("f1ph_KLAd_m1_f2", s_comb1 + (rf2-1.0)*base_ev[8], d_comb1 + (rf2-1.0)*base_damu[8],
                       e3_kl, f1e5, f1e7, rf2*base_ev[8], base_ev[9]);
    }
    {
        double r = 0.030204 / 0.022826;
        PRINT_SCAN_ROW("ChPT_Op4_5.29", base_sum_psat, base_damu_psat,
                       base_ev[3], base_ev[5], base_ev[7], base_ev[8], r*base_ev[9]);
    }
    #undef PRINT_SCAN_ROW

    /* Dedicated f0(500) propagator comparison summary (incl. d_od & dA_FB, each SND-matched to BR=1.9e-5) */
    printf("\n=== f0(500) PROPAGATOR MODEL COMPARISON %s (M=0.45, G=0.50, Ggg=1.7 keV, BR_SND=1.9e-5) ===\n", sc_name);
    printf("  %-18s | %8s | %11s | %11s | %11s | %11s | %10s\n", "propagator", "g_rsg", "d_ev(f0)", "ratio/base", "d_od(f0)", "dA_FB(f0)", "d_amu_ext");
    printf("  %-18s | %8.4f | %+11.3e | %11.3f | %+11.3e | %+11.3e | %+10.4f\n",
           "const-W BW", G_RSG, base_ev[3], 1.0, base_od[3], base_afb[3], -base_damu[3]);
    {
        double ev = (f0_sum_ev[7]/n_try)/sig_lo, od = (f0_sum_od[7]/n_try)/sig_lo;
        double afb = ((sum_F+f0_sum_F[7])-(sum_B+f0_sum_B[7]))/((sum_F+f0_sum_F[7])+(sum_B+f0_sum_B[7])) - afb_lo;
        double d_ext = -compute_bin_damu_th(sc, b_lo, f0_b_ev[7]);
        printf("  %-18s | %8.4f | %+11.3e | %11.3f | %+11.3e | %+11.3e | %+10.4f\n",
               "NWA (G->0+)", f0_grsg[7], ev, ev/base_ev[3], od, afb, d_ext);
    }
    const char *pnm[3] = {"KL_Sw_norm", "KL_Sw_unn", "KL_Ad_unn"};
    for (int j=0; j<3; j++) {
        double ev = (kl_sum_ev[j]/n_try)/sig_lo, od = (kl_sum_od[j]/n_try)/sig_lo;
        double afb = ((sum_F+kl_sum_F[j])-(sum_B+kl_sum_B[j]))/((sum_F+kl_sum_F[j])+(sum_B+kl_sum_B[j])) - afb_lo;
        double d_ext = -compute_bin_damu_th(sc, b_lo, kl_b_ev[j]);
        printf("  %-18s | %8.4f | %+11.3e | %11.3f | %+11.3e | %+11.3e | %+10.4f\n",
               pnm[j], kl_grsg[j], ev, ev/base_ev[3], od, afb, d_ext);
    }

    if (csv_prefix) {
        char fn[256]; snprintf(fn, sizeof(fn), "%s_%s_f0prop_bins.csv", csv_prefix, (sc==0)?"kloe_la":"kloe_sa");
        FILE *fp = fopen(fn, "w");
        if (fp) {
            fprintf(fp, "M_pipi_GeV,d_ev_constW,d_od_constW,d_ev_NWA,d_od_NWA,d_ev_KL_Sw_norm,d_od_KL_Sw_norm,d_ev_KL_Sw_unn,d_od_KL_Sw_unn,d_ev_KL_Ad_unn,d_od_KL_Ad_unn\n");
            double dm = (bhi - blo)/NB;
            for (int ib=0; ib<NB; ib++) {
                double mc = blo + (ib+0.5)*dm, dl = (b_lo[ib]>0) ? b_lo[ib] : 1.0;
                fprintf(fp, "%.4f,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n",
                        mc,
                        base_f0_b_ev[ib]/dl, base_f0_b_od[ib]/dl,
                        f0_b_ev[7][ib]/dl, f0_b_od[7][ib]/dl,
                        kl_b_ev[0][ib]/dl, kl_b_od[0][ib]/dl,
                        kl_b_ev[1][ib]/dl, kl_b_od[1][ib]/dl,
                        kl_b_ev[2][ib]/dl, kl_b_od[2][ib]/dl);
            }
            fclose(fp);
        }
    }
}

int main(int argc, char **argv) {
    init_tables();
    seed_rng(20261225ULL);
    if (argc > 1 && strcmp(argv[1], "--selftest") == 0) {
        run_kppr_check();
        /* Test fast lin3_form vs direct matrix multiplication on a KLOE-LA point! */
        vec4 km, kp, pp, pm, q3;
        while (1) { sample_ps3(1.02, 0.55, 0.65, cos(50*PI/180), 0, &km, &kp, &pp, &pm, &q3); if (pass_cuts(0, pp, pm, q3)) break; }
        mat4 Wi[4], Wf[4], Wis[4], Wfs[4]; double m2i,m2f,m2if;
        build_born_W(km,kp,pp,pm,q3,Wi,Wf,&m2i,&m2f,&m2if);
        build_born_W(kp,km,pp,pm,q3,Wis,Wfs,&m2i,&m2f,&m2if);
        /* Verify lin3_form f0 matches direct mmul for pi0 and f0(500) to 1e-14! */
        vec4 Q=add4(km,kp), P=sub4(Q,q3); cvec4 Jlo; { cvec4 jr=rho_current(pp,pm); for(int i=0;i<4;i++) Jlo.v[i]=GM[i]*jr.v[i]; }
        for (int ch=0; ch<=3; ch+=3) {
            chan_s c = get_chan_s(ch);
            cplx E1[4][4][4], E2[4][4]; build_E1_V1(c.type, neg4(q3), E1); build_E2_V2(c.type, neg4(P), Jlo, E2);
            cplx pre=(c.type==0)?(I*c.coeff):(-I*c.coeff);
            lin3_form Fi; build_lin3_form(pre, E1, E2, Wi, &Fi);
            vec4 ltest={{0.31,0.12,-0.08,0.19}};
            cplx f0, f2; eval_lin3_f02(&Fi, km, Q, ltest, &f0, &f2);
            /* Direct mmul */
            cplx V1[4][4], V2[4][4];
            if (c.type==0) { c_eps_ab(to_c(ltest),to_c(neg4(q3)),V1); c_eps_ab(to_c(sub4(Q,ltest)),to_c(neg4(P)),V2); }
            else           { c_TS1(to_c(ltest),to_c(neg4(q3)),V1);    c_TS1(to_c(sub4(Q,ltest)),to_c(neg4(P)),V2); }
            mat4 sl=slash_r(sub4(km,ltest),ME_VAL), sl2=mzero();
            for (int n=0;n<4;n++) { cplx vn=0; for (int s=0;s<4;s++) vn+=V2[n][s]*Jlo.v[s]; macc(&sl2,vn,GAM_LO[n]); }
            cplx ref=0;
            for (int r=0;r<4;r++) {
                mat4 sl1=mzero(); for (int m=0;m<4;m++) macc(&sl1,V1[m][r],GAM_LO[m]);
                mat4 tot=mmul(mmul(sl2,sl),sl1);
                for (int i=0;i<4;i++) for (int j=0;j<4;j++) ref+=tot.m[i][j]*Wi[r].m[j][i];
            }
            ref *= pre;
            /* Also check analytic f2 vs 24-cell average! */
            cplx g1=0;
            for (int k=0;k<24;k++) {
                cvec4 lc=cadd4(to_c(ltest), E24[k]), q2c=csub4(to_c(Q), lc);
                if (c.type==0) { c_eps_ab(lc,to_c(neg4(q3)),V1); c_eps_ab(q2c,to_c(neg4(P)),V2); }
                else           { c_TS1(lc,to_c(neg4(q3)),V1);    c_TS1(q2c,to_c(neg4(P)),V2); }
                mat4 slk=slash_c(csub4(to_c(km),lc),ME_VAL), sl2k=mzero();
                for (int n=0;n<4;n++) { cplx vn=0; for (int s=0;s<4;s++) vn+=V2[n][s]*Jlo.v[s]; macc(&sl2k,vn,GAM_LO[n]); }
                cplx t=0;
                for (int r=0;r<4;r++) {
                    mat4 sl1k=mzero(); for (int m=0;m<4;m++) macc(&sl1k,V1[m][r],GAM_LO[m]);
                    mat4 tot=mmul(mmul(sl2k,slk),sl1k);
                    for (int i=0;i<4;i++) for (int j=0;j<4;j++) t+=tot.m[i][j]*Wi[r].m[j][i];
                }
                g1 += pre*t;
            }
            cplx f2_ref = g1/24.0 - ref;
            printf("  Fast lin3 check [%s]: |f0-ref|/ref = %.2e | |f2-ref24|/ref24 = %.2e\n",
                   CH_NAME[ch], cabs(f0-ref)/cabs(ref), cabs(f2-f2_ref)/cabs(f2_ref));
        }
        /* Check ChPT analytic f0, f2 vs direct mmul + 24-cell! */
        {
            cplx E1[4][4][4]; build_E1_V1(1, neg4(q3), E1);
            vec4 vc = scl4(2.0, pp), lt={{0.31,0.12,-0.08,0.19}};
            lin3_form Fl; cplx C0[4][4], D0[4]; build_lin3_chpt(2.0*I*C_POL, E1, vc, -1.0, Wi, &Fl, C0, D0);
            cplx f0, f2; eval_lin3_chpt_f02(&Fl, C0, D0, km, Q, lt, &f0, &f2);
            cplx V1[4][4]; c_TS1(to_c(lt),to_c(neg4(q3)),V1);
            cvec4 vv=csub4(to_c(vc), to_c(sub4(Q,lt)));
            mat4 sl=slash_r(sub4(km,lt),ME_VAL), sl2=slash_c(vv,0.0);
            cplx ref=0; for(int r=0;r<4;r++){ mat4 s1=mzero(); for(int m=0;m<4;m++) macc(&s1,V1[m][r],GAM_LO[m]); mat4 t=mmul(mmul(sl2,sl),s1); for(int i=0;i<4;i++)for(int j=0;j<4;j++) ref+=t.m[i][j]*Wi[r].m[j][i]; }
            ref *= 2.0*I*C_POL;
            cplx g1=0;
            for (int k=0;k<24;k++) {
                cvec4 lc=cadd4(to_c(lt), E24[k]), vvk=csub4(to_c(vc), csub4(to_c(Q), lc));
                c_TS1(lc,to_c(neg4(q3)),V1);
                mat4 slk=slash_c(csub4(to_c(km),lc),ME_VAL), sl2k=slash_c(vvk,0.0);
                cplx t=0; for(int r=0;r<4;r++){ mat4 s1=mzero(); for(int m=0;m<4;m++) macc(&s1,V1[m][r],GAM_LO[m]); mat4 m=mmul(mmul(sl2k,slk),s1); for(int i=0;i<4;i++)for(int j=0;j<4;j++) t+=m.m[i][j]*Wi[r].m[j][i]; }
                g1 += 2.0*I*C_POL*t;
            }
            cplx f2_ref = g1/24.0 - ref;
            printf("  Fast lin3 check [ChPT_pol]: |f0-ref|/ref = %.2e | |f2-ref24|/ref24 = %.2e\n",
                   cabs(f0-ref)/cabs(ref), cabs(f2-f2_ref)/cabs(f2_ref));
        }
        /* Check CW mode=0 and mode=1 vs massive box at smooth limit (M_v = 0.01, G_v = 0.05) */
        {
            chan_s c=get_chan_s(3); cplx E1[4][4][4],E2[4][4]; build_E1_V1(1,neg4(q3),E1); build_E2_V2(1,neg4(P),Jlo,E2);
            lin3_form Fi; build_lin3_form(-I*c.coeff,E1,E2,Wi,&Fi); lin3_ctx ctx={&Fi,km,Q};
            cplx cw0=box_cw_gen(cb_lin3,&ctx,0,0.775,0.149,0.50,0.40,km,Q,q3,16,20,1e-5);
            cplx ms0=box_massive_gen(cb_lin3,&ctx,0.01,0.02,0.775,0.149,0.50,0.40,km,Q,q3,20,20);
            cplx cw1=box_cw_gen(cb_lin3,&ctx,1,0.775,0.149,0.50,0.40,km,Q,q3,16,20,1e-5);
            cplx ms1=box_massive_gen(cb_lin3,&ctx,0.775,0.149,0.01,0.02,0.50,0.40,km,Q,q3,20,20);
            printf("  CW mode=0 vs massive(M1=0.01): cw=%.4e%+.4ei ms=%.4e%+.4ei rel=%.2e\n",
                   creal(cw0),cimag(cw0),creal(ms0),cimag(ms0),cabs(cw0-ms0)/cabs(ms0));
            printf("  CW mode=1 vs massive(M2=0.01): cw=%.4e%+.4ei ms=%.4e%+.4ei rel=%.2e\n",
                   creal(cw1),cimag(cw1),creal(ms1),cimag(ms1),cabs(cw1-ms1)/cabs(ms1));
        }
        /* Grid & eps_cw convergence on all 11 channels (instant!) */
        printf("\n=== FAST SELFTEST: Loop-grid convergence (M_pipi=%.4f GeV) ===\n", sqrt(dot4(P,P)));
        int gs[4][2]={{8,8},{12,10},{16,14},{20,16}};
        for (int ch=0;ch<NCH;ch++) {
            printf("  [%2d] %-10s:", ch, CH_NAME[ch]);
            for (int g=0;g<4;g++) {
                double es,os,etu,otu;
                eval_channel_1loop(ch,km,kp,pp,pm,q3,Wi,Wf,Wis,Wfs,gs[g][0],gs[g][1],1e-6,&es,&os,&etu,&otu);
                printf(" N(%d,%d): %+.3e(s:%+.2e,tu:%+.2e)", gs[g][0],gs[g][1],(es+etu)/m2i,es/m2i,etu/m2i);
            }
            printf("\n");
        }
        printf("\n=== FAST SELFTEST: eps_cw sensitivity (N_s=14, N_tu=14) ===\n");
        double eps_a[4]={1e-4,1e-5,1e-6,1e-7};
        for (int ch=0;ch<NCH;ch++) if (ch<=4 || ch==9) {
            printf("  %-10s:", CH_NAME[ch]);
            for (int ie=0;ie<4;ie++) {
                double es,os,etu,otu;
                eval_channel_1loop(ch,km,kp,pp,pm,q3,Wi,Wf,Wis,Wfs,14,14,eps_a[ie],&es,&os,&etu,&otu);
                printf(" %.0e:%+.4e", eps_a[ie], etu/m2i);
            }
            printf("\n");
        }
        /* Spacelike propagator & Kallen-Lehmann convergence check for f0(500) */
        printf("\n=== FAST SELFTEST: f0(500) spacelike propagator & Kallen-Lehmann check ===\n");
        {
            double xs_s[64], ws_s[64]; get_gl(64, xs_s, ws_s);
            double mmin = 2.0*MPI_VAL + 1e-6, Lam = 2.0;
            double k2s[4] = {0.0, -0.10, -0.20, -0.40};
            for (int i=0; i<4; i++) {
                double k2 = k2s[i], Z=0, dkl=0;
                for (int k=0; k<64; k++) {
                    double m=mmin+(Lam-mmin)*xs_s[k]*xs_s[k], wm=(Lam-mmin)*2.0*xs_s[k]*ws_s[k];
                    double w=rho_sigma(m*m, 0.45, 0.50, 0)*2.0*m*wm;
                    Z += w; dkl += w/(k2 - m*m);
                }
                cplx dcw = 1.0/(k2 - 0.45*0.45 + I*0.45*0.50);
                printf("  K^2=%+5.2f: D_constW=%+7.4f%+7.4fi | D_NWA=%+7.4f | D_KL0_norm=%+7.4f | D_KL0_unn=%+7.4f\n",
                       k2, creal(dcw), cimag(dcw), 1.0/(k2-0.45*0.45), dkl/Z, dkl);
            }
            double norm = 0.5 * pow(4.0*PI*ALPHA, 4.0) / (16.0*PI*PI);
            double cf_base = (0.3005/0.45)*G_RSG;
            double cf_nwa  = (0.3005/0.45)*g_rsg_from_br(0.45, 0.50, BR_RHO_SG, 1);
            double cf_kl0  = (0.3005/0.45)*g_rsg_from_br(0.45, 0.50, BR_RHO_SG, 2);
            cplx E1[4][4][4], E2[4][4]; build_E1_V1(1,neg4(q3),E1); build_E2_V2(1,neg4(P),Jlo,E2);
            lin3_form Fti, Fui; build_lin3_form(-I,E1,E2,Wi,&Fti); build_lin3_form(-I,E1,E2,Wis,&Fui);
            lin3_ctx cti={&Fti,km,Q}, cui={&Fui,kp,Q};
            cplx mi_cw, mi_nwa;
            eval_tu_f0_unit(&cti,NULL,&cui,NULL,0.45,0.50,km,kp,Q,q3,14,1e-6,&mi_cw,NULL);
            eval_tu_f0_unit(&cti,NULL,&cui,NULL,0.45,0.005,km,kp,Q,q3,16,1e-6,&mi_nwa,NULL);
            int nsps[3] = {10, 14, 20};
            printf("  Pointwise d_ev (M_pipi=%.4f GeV, BR_SND=1.9e-5): const-W(g=%.4f)=%+.4e | NWA(g=%.4f)=%+.4e",
                   sqrt(dot4(P,P)), G_RSG, -norm*cf_base*cimag(mi_cw)/m2i,
                   g_rsg_from_br(0.45,0.50,BR_RHO_SG,1), -norm*cf_nwa*cimag(mi_nwa)/m2i);
            for (int in=0; in<3; in++) {
                int Nsp = nsps[in]; double xk[64], wk[64]; get_gl(Nsp, xk, wk);
                double Z=0; cplx t=0;
                for (int k=0; k<Nsp; k++) {
                    double m=mmin+(Lam-mmin)*xk[k]*xk[k], wm=(Lam-mmin)*2.0*xk[k]*wk[k];
                    double w=rho_sigma(m*m,0.45,0.50,0)*2.0*m*wm; Z+=w;
                    cplx mk; eval_tu_f0_unit(&cti,NULL,&cui,NULL,m,0.005,km,kp,Q,q3,14,1e-6,&mk,NULL);
                    t += w*mk;
                }
                printf(" | KL0_norm(Nsp=%d,g=%.4f)=%+.4e", Nsp, g_rsg_from_br(0.45,0.50,BR_RHO_SG,2), -norm*cf_kl0*cimag(t/Z)/m2i);
            }
            printf("\n");
        }
        /* Radiative coupling audit vs SND (hep-ex/0205068), CMD-2 (hep-ex/0310012), PDG 2026 */
        printf("\n=== FAST SELFTEST: rho0 -> sigma gamma -> pi0 pi0 gamma COUPLING AUDIT ===\n");
        {
            double g_vmd0 = (0.3005/0.45)*G_RG;
            const char *mnames[6] = {"constW_3body", "NWA", "KL_Sw_norm", "KL_Sw_unn", "KL_Ad_unn", "constW_flat"};
            printf("  Baseline M=0.45, G=0.50, Ggg=1.7 keV | naive VMD g_rsg = %.4f GeV^-1:\n", g_vmd0);
            for (int pm=0; pm<6; pm++) {
                double bu = br_rho_sg_unit(0.45, 0.50, pm);
                double br_vmd = bu * g_vmd0 * g_vmd0;
                double g_snd = g_rsg_from_br(0.45, 0.50, 1.9e-5, pm);
                printf("    %-13s: BR_VMD = %.3e | g_SND(1.9e-5) = %.4f GeV^-1 (ratio g_SND/g_VMD = %.4f)\n",
                       mnames[pm], br_vmd, g_snd, g_snd/g_vmd0);
            }
            printf("  PDG (M_sigma, Gamma_sigma) corners (constW_3body, Ggg=1.7 keV):\n");
            double pts[6][2] = {{0.45,0.50},{0.40,0.50},{0.55,0.50},{0.45,0.40},{0.40,0.40},{0.55,0.70}};
            for (int i=0; i<6; i++) {
                double m=pts[i][0], g=pts[i][1];
                double f1 = (i==0)?0.3005:sqrt(4.0*1.7e-6/(PI*ALPHA*ALPHA*m));
                double gv = (f1/m)*G_RG;
                double bu = br_rho_sg_unit(m, g, 0);
                double gs = g_rsg_from_br(m, g, 1.9e-5, 0);
                printf("    (%.2f, %.2f): g_VMD=%.3f -> BR_VMD=%.3e (vs SND tot 4.1e-5, sig 1.9e-5) | g_SND=%.4f (r=%.4f)\n",
                       m, g, gv, bu*gv*gv, gs, gs/gv);
            }
            double br_m1 = 1.9e-5 - hypot(0.8e-5, 0.4e-5), br_p1 = 1.9e-5 + hypot(0.9e-5, 0.4e-5);
            printf("  Data-compatible g_rsg at (0.45,0.50) [constW_3body]:\n");
            printf("    SND -1sig (%.3e): %.4f | SND (1.9e-5): %.4f | CMD-2 (2.0e-5): %.4f | SND +1sig (%.3e): %.4f | SND tot (4.1e-5): %.4f | PDG tot (4.5e-5): %.4f\n",
                   br_m1, g_rsg_from_br(0.45,0.50,br_m1,0), g_rsg_from_br(0.45,0.50,1.9e-5,0),
                   g_rsg_from_br(0.45,0.50,2.0e-5,0), br_p1, g_rsg_from_br(0.45,0.50,br_p1,0),
                   g_rsg_from_br(0.45,0.50,4.1e-5,0), g_rsg_from_br(0.45,0.50,4.5e-5,0));
            /* Check other channels' radiative VMD widths + Bramon et al. (hep-ph/0105179) pion-loop ratio/phase */
            double eg_pi0 = (M_RHO*M_RHO - M_PI0*M_PI0)/(2.0*M_RHO), g_rpg = 0.5*F_PI0*G_RG;
            double eg_eta = (M_RHO*M_RHO - M_ETA*M_ETA)/(2.0*M_RHO), g_reg = CRR_ETA*F_ETA*G_RG;
            double eg_etp = (M_ETAP*M_ETAP - M_RHO*M_RHO)/(2.0*M_ETAP), g_etprg = CRR_ETAP*F_ETAP*G_RG;
            double eg_f0  = (M_F0*M_F0 - M_RHO*M_RHO)/(2.0*M_F0), g_f0rg = (F1_F0/M_F0)*G_RG;
            double eg_f2  = (M_F2*M_F2 - M_RHO*M_RHO)/(2.0*M_F2), g_f2rg = (G_F2GG/M_F2)*G_RG;
            double gam_rpi0 = (ALPHA/3.0)*g_rpg*g_rpg*pow(eg_pi0,3.0)*1e6;
            double gam_reta = (ALPHA/3.0)*g_reg*g_reg*pow(eg_eta,3.0)*1e6;
            double gam_etpr = ALPHA*g_etprg*g_etprg*pow(eg_etp,3.0)*1e6;
            double gam_f0r  = ALPHA*g_f0rg*g_f0rg*pow(eg_f0,3.0)*1e6;
            /* Helicity-2 f2 -> rho0 gamma: S_rg = 2 (M_T^2-M_R^2)^2 / 4 * ... = 0.5 * (M_T^2 - M_R^2)^2 * (1 + ...)? Exact: S_rg = 2 M_T^4 (E_g/M_T)^2 * ... -> exact formula from spin-2 pol sum: (alpha/5)*g_f2rg^2*(E_g^3)*(1 + M_R^2/M_T^2 + ...)? Use exact 4-index sum! */
            double S_f2 = 0.0;
            {
                double MT2 = M_F2*M_F2;
                vec4 qg={{eg_f2,0,0,eg_f2}}, pr={{M_F2-eg_f2,0,0,-eg_f2}}, Kt={{M_F2,0,0,0}};
                cplx T2[4][4][4][4]; c_TT_hel2(to_c(pr), to_c(qg), T2);
                double gt[4][4];
                for(int a=0;a<4;a++) for(int b=0;b<4;b++) gt[a][b]=-((a==b)?GM[a]:0.0)+(GM[a]*Kt.v[a])*(GM[b]*Kt.v[b])/MT2;
                double P2[4][4][4][4];
                for(int a=0;a<4;a++) for(int b=0;b<4;b++) for(int c=0;c<4;c++) for(int d=0;d<4;d++)
                    P2[a][b][c][d]=0.5*(gt[a][c]*gt[b][d]+gt[a][d]*gt[b][c])-(1.0/3.0)*gt[a][b]*gt[c][d];
                for(int m=0;m<4;m++) for(int n=0;n<4;n++)
                for(int a=0;a<4;a++) for(int b=0;b<4;b++) for(int c=0;c<4;c++) for(int d=0;d<4;d++)
                    S_f2 += (-GM[m])*(-GM[n])*creal(T2[m][n][a][b])*P2[a][b][c][d]*creal(T2[m][n][c][d]);
            }
            double gam_f2r = (1.0/5.0)*(eg_f2/(8.0*PI*M_F2*M_F2))*(4.0*PI*ALPHA)*g_f2rg*g_f2rg*S_f2*1e6;
            printf("  Other channels radiative VMD checks: Gamma(rho->pi0 g)=%.1f keV | Gamma(rho->eta g)=%.1f keV | Gamma(eta'->rho g)=%.1f keV | Gamma(f0(980)->rho g)=%.1f keV | Gamma(f2->rho g)=%.1f keV\n",
                   gam_rpi0, gam_reta, gam_etpr, gam_f0r, gam_f2r);
            /* Bramon et al. (hep-ph/0105179 Eq. 6) charged-pion loop L(a, b) ratio at K^2 = M_sigma^2 */
            double a_r = M_RHO*M_RHO/(MPI_VAL*MPI_VAL), a_g = 1e-6, b_s = M_SIG*M_SIG/(MPI_VAL*MPI_VAL);
            cplx Lvals[2]; double as[2] = {a_r, a_g};
            for (int ia=0; ia<2; ia++) {
                double av = as[ia], zs[2] = {1.0/b_s, 1.0/av}; cplx fv[2], gv[2];
                for (int iz=0; iz<2; iz++) {
                    double z = zs[iz];
                    if (z > 0.25) { double x = asin(0.5/sqrt(z)); fv[iz] = -x*x; gv[iz] = sqrt(4*z-1.0)*x; }
                    else { double s4 = sqrt(1.0-4*z); cplx lg = log((1.0+s4)/(1.0-s4)) - I*PI; fv[iz] = 0.25*lg*lg; gv[iz] = 0.5*s4*lg; }
                }
                double d = av - b_s;
                Lvals[ia] = 0.5/d - 2.0*(fv[0]-fv[1])/(d*d) + av*(gv[0]-gv[1])/(d*d);
            }
            printf("  Pion-loop check (hep-ph/0105179, K=0.45 GeV): |L(M_rho^2)/L(0)|=%.3f | arg(L_rho/L_gam)=%+.1f deg\n",
                   cabs(Lvals[0]/Lvals[1]), carg(Lvals[0]/Lvals[1])*180.0/PI);
        }
        return 0;
    }

    if (argc > 1 && strcmp(argv[1], "--run") == 0) {
        int N_acc=(argc>2)?atoi(argv[2]):2000;
        int N_s=(argc>3)?atoi(argv[3]):12;
        int N_tu=(argc>4)?atoi(argv[4]):10;
        double eps_cw=(argc>5)?atof(argv[5]):1e-6;
        const char *pfx=(argc>6)?argv[6]:"sd_1loop";
        int sc_only=(argc>7)?atoi(argv[7]):-1;
        for (int sc=0;sc<4;sc++) {
            if (sc_only>=0 && sc!=sc_only) continue;
            seed_rng(20261225ULL + sc*10007ULL);
            double ev[NCH],eve[NCH],od[NCH],afb[NCH],damu[NCH],lo,loe,afbl,amut;
            run_mc_scenario(sc,N_acc,N_s,N_tu,eps_cw,pfx,0,ev,eve,od,afb,damu,&lo,&loe,&afbl,&amut);
        }
        return 0;
    }

    if (argc > 1 && strcmp(argv[1], "--scan") == 0) {
        int N_acc=(argc>2)?atoi(argv[2]):1500;
        int sc_only=(argc>3)?atoi(argv[3]):-1;
        const char *pfx=(argc>4)?argv[4]:NULL;
        printf("=== MODEL-UNCERTAINTY SENSITIVITY SCAN (N_acc=%d, sc_only=%d) ===\n", N_acc, sc_only);
        for (int sc=0; sc<2; sc++) {
            if (sc_only>=0 && sc!=sc_only) continue;
            run_expanded_scan_scenario(sc, N_acc, pfx);
        }
        return 0;
    }

    printf("Usage: %s --selftest | --run N Ns Ntu eps [prefix] [sc] | --scan N [sc] [csv_prefix]\n", argv[0]);
    return 0;
}
