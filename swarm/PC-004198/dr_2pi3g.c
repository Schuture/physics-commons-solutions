/*
 * dr_2pi3g.c
 *
 * Exact tree-level double-real emission e+e- -> pi+pi- gamma(q2) gamma(q3)
 * (1-gamma* s-channel with q1 = Q = km+kp, q2^2 = q3^2 = 0):
 *   Interferes exact LO (ISR-ISR + FSR-FSR; ISR-FSR is C-even in pi+pi- so exact 0 by C-parity!)
 *   with the full gauge-invariant 2pi 3gamma(*) amplitude H^{mu1 mu2 mu3}(Q, -q2, -q3; p+, p-)
 *   including ALL 13 structure-dependent channels (zero loop integrals!):
 *     0: pi0            (rho-omega VMD, s/t/u)
 *     1: eta            (U(3) phi_P=40 deg, rr+oo+pp VMD, s/t/u)
 *     2: eta'           (U(3) phi_P=40 deg, rr+oo+pp VMD, s/t/u)
 *     3: f0(500)->rho g (Schuler F1+F2 VMD)
 *     4: f0(980)->rho g (Schuler F1+F2 VMD)
 *     5: f0(500) brem   (scalar-pole + pi+- brem, Low's theorem)
 *     6: f1(1285)       (HKZ 2307.14413 3-multiplet VMD)
 *     7: f1'(1420)      (HKZ U(3) theta_A=62 deg)
 *     8: a1^0(1260)     (exact I=1 x I=0 rho-omega)
 *     9: f2(1270)->rho g(helicity-2 + PDG 2026)
 *    10: ChPT_pol       (O(p^4) L9+L10, COMPASS 4.0e-4 fm^3, VMD-dressed)
 *    11: a1+- RChT      (charged a1+- exchange, Gamma(a1+->pi+g)=640 keV, VMD-dressed)
 *    12: rho+- RChT     (charged rho+- anomalous exchange, Gamma(rho+->pi+g)=68 keV, omega-VMD)
 *    13: pi_box_EH      (low-energy scalar-QED EH pion box -> rho0, VMD-dressed)
 *
 * Also checks:
 *   - Exact Ward identities on q2 and q3 for BOTH LO (ISR-ISR, FSR-FSR) and ALL 14 SD channels
 *   - Exact C-parity vanishing of Re(A_ISRFSR^* A_SD) == 0
 *   - Exact Bose symmetry q2 <-> q3
 *   - Exact comparison to LO e+e- -> pi+pi- gamma gamma (under 2-tagged-photon cuts)
 *     AND relative to LO e+e- -> pi+pi- gamma (1-photon benchmark)!
 *
 * Compile: gcc -O3 -Wall -Wno-unused-function -o dr_2pi3g dr_2pi3g.c -lm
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
static const double GEV2_TO_NB = 389379.3721;

/* Hadronic constants (PDG 2026 API, HKZ 2307.14413, DHS 2105.01666) */
static const double M_RHO = 0.77511, G_RHO = 0.1491;
static const double M_RHO1 = 1.465,  G_RHO1 = 0.400;
static const double M_RHO2 = 1.720,  G_RHO2 = 0.250;
static const double M_OM  = 0.78266, G_OM  = 0.00868;
static const double M_PHI = 1.019460, G_PHI = 0.004249;
static const double G_RPP = 5.98,    G_RG  = 4.96;

static const double M_PI0 = 0.1349768, G_PI0 = 7.81e-9,  F_PI0 = 0.2739;
static const double M_ETA = 0.547862,  G_ETA = 1.31e-6,  F_ETA = 0.2738;
static const double CRR_ETA = 1.1801,  COO_ETA = 0.1311, CPP_ETA = -0.3112;
static const double M_ETAP= 0.95778,   G_ETAP= 0.188e-3, F_ETAP= 0.3438;
static const double CRR_ETAP = 0.6731, COO_ETAP = 0.0748, CPP_ETAP = 0.2521;

static const double M_SIG = 0.450, G_SIG = 0.500, F1_SIG = 0.3005, G_SIGPP = 3.10;
static const double G_RSG = 0.78671; /* SND hep-ex/0205068 B(rho0->sigma g->pi0pi0g)=1.9e-5 (replaces naive VMD 3.312) */
static const double M_F0  = 0.990, G_F0  = 0.050, F1_F0  = 0.0865;
static const double M_F1  = 1.2818, G_F1 = 0.0230;
static const double M_F1P = 1.4263, G_F1P= 0.0545;
static const double M_A1  = 1.230,  G_A1 = 0.420;
static const double CS_F1 = 0.95, CA1_F1 = -0.16, CA2_F1 = 0.47;
static const double M_F2  = 1.2754, G_F2 = 0.1866, G_F2GG = 0.2492;
static const double C_POL = 0.022826; /* COMPASS 4.0e-4 fm^3 */
static const double G_A1PG = 0.5422;  /* Gamma(a1+->pi+g) = 640 keV */
static const double G_RPG  = 0.7281;  /* Gamma(rho+->pi+g) = 68 keV */

#define NCH 14
static const char *CH_NAME[NCH] = {
    "pi0", "eta", "eta'", "f0(500)rho", "f0(980)rho", "f0(500)brem",
    "f1(1285)", "f1'(1420)", "a1^0(1260)", "f2(1270)rho",
    "ChPT_pol", "a1+-_RChT", "rho+-_RChT", "pi_box_EH"
};

typedef double complex cplx;
typedef struct { double v[4]; } vec4;
typedef struct { cplx v[4]; } cvec4;
typedef struct { cplx m[4][4][4]; } ten3;
typedef struct { cplx m[4][4]; } mat4;

static const double GM[4] = {1.0, -1.0, -1.0, -1.0};
static mat4 GAM[4], GAM_LO[4];
static double EPS[4][4][4][4];

static inline double dot4(vec4 a, vec4 b) {
    return a.v[0]*b.v[0] - a.v[1]*b.v[1] - a.v[2]*b.v[2] - a.v[3]*b.v[3];
}
static inline vec4 add4(vec4 a, vec4 b) { return (vec4){{a.v[0]+b.v[0],a.v[1]+b.v[1],a.v[2]+b.v[2],a.v[3]+b.v[3]}}; }
static inline vec4 sub4(vec4 a, vec4 b) { return (vec4){{a.v[0]-b.v[0],a.v[1]-b.v[1],a.v[2]-b.v[2],a.v[3]-b.v[3]}}; }
static inline vec4 neg4(vec4 a) { return (vec4){{-a.v[0],-a.v[1],-a.v[2],-a.v[3]}}; }
static inline vec4 scl4(double c, vec4 a) { return (vec4){{c*a.v[0],c*a.v[1],c*a.v[2],c*a.v[3]}}; }
static inline cvec4 lo_c(cvec4 a) { return (cvec4){{GM[0]*a.v[0],GM[1]*a.v[1],GM[2]*a.v[2],GM[3]*a.v[3]}}; }
static inline double vec3_mag(vec4 a) { return sqrt(a.v[1]*a.v[1]+a.v[2]*a.v[2]+a.v[3]*a.v[3]); }
static inline double vec3_pt(vec4 a)  { return sqrt(a.v[1]*a.v[1]+a.v[2]*a.v[2]); }
static inline double vec3_cos(vec4 a) { double p = vec3_mag(a); return p>0 ? a.v[3]/p : 0.0; }

static void init_tables(void) {
    for (int mu=0;mu<4;mu++) memset(&GAM[mu], 0, sizeof(mat4));
    GAM[0].m[0][2]=1; GAM[0].m[1][3]=1; GAM[0].m[2][0]=1; GAM[0].m[3][1]=1;
    GAM[1].m[0][3]=1; GAM[1].m[1][2]=1; GAM[1].m[2][1]=-1; GAM[1].m[3][0]=-1;
    GAM[2].m[0][3]=-I; GAM[2].m[1][2]=I; GAM[2].m[2][1]=I; GAM[2].m[3][0]=-I;
    GAM[3].m[0][2]=1; GAM[3].m[1][3]=-1; GAM[3].m[2][0]=-1; GAM[3].m[3][1]=1;
    for (int mu=0;mu<4;mu++) for (int i=0;i<4;i++) for (int j=0;j<4;j++)
        GAM_LO[mu].m[i][j] = GM[mu]*GAM[mu].m[i][j];
    memset(EPS, 0, sizeof(EPS));
    for (int a=0;a<4;a++) for (int b=0;b<4;b++) if (b!=a)
    for (int c=0;c<4;c++) if (c!=a&&c!=b) {
        int d = 6-a-b-c, arr[4]={a,b,c,d}, inv=0;
        for (int i=0;i<4;i++) for (int j=i+1;j<4;j++) if (arr[i]>arr[j]) inv++;
        EPS[a][b][c][d] = (inv%2==0) ? 1.0 : -1.0;
    }
}

static inline mat4 mmul(mat4 a, mat4 b) {
    mat4 c;
    for (int i=0;i<4;i++) for (int j=0;j<4;j++) {
        cplx s = 0;
        for (int k=0;k<4;k++) s += a.m[i][k]*b.m[k][j];
        c.m[i][j] = s;
    }
    return c;
}
static inline mat4 slash_r(vec4 p, double m) {
    mat4 r;
    for (int i=0;i<4;i++) for (int j=0;j<4;j++) {
        cplx s = (i==j) ? m : 0.0;
        for (int mu=0;mu<4;mu++) s += (GM[mu]*p.v[mu])*GAM[mu].m[i][j];
        r.m[i][j] = s;
    }
    return r;
}
static inline mat4 dirac_bar(mat4 a) {
    mat4 ad;
    for (int i=0;i<4;i++) for (int j=0;j<4;j++) ad.m[i][j] = conj(a.m[j][i]);
    return mmul(mmul(GAM[0], ad), GAM[0]);
}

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
static inline cplx vmd_p(double q2, double M, double G) { cplx m2 = M*M - I*M*G; return m2/(m2 - q2); }
static inline cvec4 rho_curr(vec4 pp, vec4 pm) {
    vec4 P = add4(pp, pm); double s = dot4(P, P), Gam = 0;
    if (s > 4*MPI_VAL*MPI_VAL)
        Gam = G_RHO*(M_RHO*M_RHO/s)*pow((s-4*MPI_VAL*MPI_VAL)/(M_RHO*M_RHO-4*MPI_VAL*MPI_VAL), 1.5);
    cplx f = -I*G_RPP / (s - M_RHO*M_RHO + I*M_RHO*Gam);
    vec4 r = sub4(pp, pm);
    return (cvec4){{f*r.v[0], f*r.v[1], f*r.v[2], f*r.v[3]}};
}

static void r_eps_ab(vec4 a, vec4 b, double out[4][4]) {
    double al[4], bl[4];
    for (int i=0;i<4;i++) { al[i]=GM[i]*a.v[i]; bl[i]=GM[i]*b.v[i]; }
    for (int m=0;m<4;m++) for (int n=0;n<4;n++) {
        double s = 0;
        if (m!=n) for (int r=0;r<4;r++) if (r!=m&&r!=n) { int t=6-m-n-r; s+=EPS[m][n][r][t]*al[r]*bl[t]; }
        out[m][n] = s;
    }
}
static void r_TS1(vec4 a, vec4 b, double out[4][4]) {
    double ab = dot4(a, b);
    for (int m=0;m<4;m++) for (int n=0;n<4;n++) out[m][n] = ((m==n)?ab*GM[m]:0.0) - b.v[m]*a.v[n];
}
static void r_TS2(vec4 a, vec4 b, double out[4][4]) {
    double a2=dot4(a,a), b2=dot4(b,b), ab=dot4(a,b);
    for (int m=0;m<4;m++) for (int n=0;n<4;n++)
        out[m][n] = ((m==n)?a2*b2*GM[m]:0.0) + ab*a.v[m]*b.v[n] - a2*b.v[m]*b.v[n] - b2*a.v[m]*a.v[n];
}
static void r_TA(vec4 q1, vec4 q2, double Ta1[4][4][4], double Ta2[4][4][4], double Ts[4][4][4]) {
    double q12=dot4(q1,q1), q22=dot4(q2,q2), eab[4][4];
    r_eps_ab(q1, q2, eab);
    double q1l[4], q2l[4];
    for (int i=0;i<4;i++) { q1l[i]=GM[i]*q1.v[i]; q2l[i]=GM[i]*q2.v[i]; }
    for (int m=0;m<4;m++) for (int n=0;n<4;n++) for (int a=0;a<4;a++) {
        Ta1[m][n][a] = eab[m][n]*(q1.v[a] - q2.v[a]);
        double eq2=0, eq1=0;
        if (a!=m && a!=n && m!=n) { int b=6-a-m-n; eq2=EPS[a][m][n][b]*q2l[b]; eq1=EPS[a][m][n][b]*q1l[b]; }
        double t1p = eab[a][n]*q1.v[m] + eab[a][m]*q2.v[n];
        double t1m = eab[a][n]*q1.v[m] - eab[a][m]*q2.v[n];
        Ta2[m][n][a] = 0.5*(t1p + eq2*q12 + eq1*q22);
        Ts[m][n][a]  = 0.5*(t1m + eq2*q12 - eq1*q22);
    }
}
static void r_TT(vec4 q1, vec4 q2, double out[4][4][4][4]) {
    double q12 = dot4(q1, q2);
    for (int m=0;m<4;m++) for (int n=0;n<4;n++) {
        double gmn = (m==n)?GM[m]:0.0;
        for (int a=0;a<4;a++) for (int b=0;b<4;b++) {
            double gma=(m==a)?GM[m]:0.0, gnb=(n==b)?GM[n]:0.0, gmb=(m==b)?GM[m]:0.0, gna=(n==a)?GM[n]:0.0;
            out[m][n][a][b] = q12*(gma*gnb+gmb*gna) - q2.v[m]*(q1.v[a]*gnb+q1.v[b]*gna)
                            - q1.v[n]*(q2.v[a]*gmb+q2.v[b]*gma) + gmn*(q1.v[a]*q2.v[b]+q1.v[b]*q2.v[a]);
        }
    }
}

static void add_perm3(ten3 *H, const ten3 *C, int i, int j, int k) {
    int p[3] = {i, j, k};
    for (int a=0;a<4;a++) for (int b=0;b<4;b++) for (int c=0;c<4;c++) {
        int idx[3] = {a, b, c};
        int out[3];
        out[p[0]] = idx[0]; out[p[1]] = idx[1]; out[p[2]] = idx[2];
        H->m[out[0]][out[1]][out[2]] += C->m[a][b][c];
    }
}

/* Build full 2pi 3gamma(*) tensor H^{mu1 mu2 mu3}(q1, q2, q3; pp, pm) stripped of e^3! */
static ten3 build_H_sd(int ch, vec4 q1, vec4 q2, vec4 q3, vec4 pp, vec4 pm) {
    ten3 H; memset(&H, 0, sizeof(H));
    vec4 qs[3] = {q1, q2, q3};
    vec4 P = add4(pp, pm);
    cvec4 Jlo = lo_c(rho_curr(pp, pm));
    static const int P3[3][3] = {{0,1,2},{0,2,1},{1,2,0}};
    static const int P6[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};

    if (ch <= 2) { /* pi0, eta, eta' */
        double MP = (ch==0)?M_PI0:(ch==1)?M_ETA:M_ETAP;
        double GP = (ch==0)?G_PI0:(ch==1)?G_ETA:G_ETAP;
        double FP = (ch==0)?F_PI0:(ch==1)?F_ETA:F_ETAP;
        for (int ip=0;ip<3;ip++) {
            int i=P3[ip][0], j=P3[ip][1], k=P3[ip][2];
            vec4 qi=qs[i], qj=qs[j], qk=qs[k], K=add4(qi, qj);
            double qi2=dot4(qi,qi), qj2=dot4(qj,qj), qk2=dot4(qk,qk);
            cplx Fij, Fk;
            if (ch==0) {
                Fij = 0.5*FP*(vmd_p(qi2,M_RHO,G_RHO)*vmd_p(qj2,M_OM,G_OM) + vmd_p(qi2,M_OM,G_OM)*vmd_p(qj2,M_RHO,G_RHO));
                Fk  = 0.5*FP*G_RG*vmd_p(qk2,M_OM,G_OM);
            } else {
                double crr=(ch==1)?CRR_ETA:CRR_ETAP, coo=(ch==1)?COO_ETA:COO_ETAP, cpp=(ch==1)?CPP_ETA:CPP_ETAP;
                Fij = FP*(crr*vmd_p(qi2,M_RHO,G_RHO)*vmd_p(qj2,M_RHO,G_RHO)
                        + coo*vmd_p(qi2,M_OM,G_OM)*vmd_p(qj2,M_OM,G_OM)
                        + cpp*vmd_p(qi2,M_PHI,G_PHI)*vmd_p(qj2,M_PHI,G_PHI));
                Fk  = crr*FP*G_RG*vmd_p(qk2,M_RHO,G_RHO);
            }
            double e1[4][4], e2[4][4]; r_eps_ab(qi, qj, e1); r_eps_ab(qk, P, e2);
            cplx prop = I/(dot4(K,K) - MP*MP + I*MP*GP);
            cplx v2[4]={0,0,0,0};
            for (int r=0;r<4;r++) for (int s=0;s<4;s++) v2[r] += I*Fk*e2[r][s]*Jlo.v[s];
            ten3 C;
            for (int a=0;a<4;a++) for (int b=0;b<4;b++) for (int c=0;c<4;c++)
                C.m[a][b][c] = prop * (-I*Fij*e1[a][b]) * v2[c];
            add_perm3(&H, &C, i, j, k);
        }
    } else if (ch==3 || ch==4 || ch==5) { /* S: f0(500)->rho g, f0(980)->rho g, f0(500) brem */
        double MS = (ch==4)?M_F0:M_SIG, GS = (ch==4)?G_F0:G_SIG, F10 = (ch==4)?F1_F0:F1_SIG;
        cplx mv2 = M_RHO*M_RHO - I*M_RHO*G_RHO;
        for (int ip=0;ip<3;ip++) {
            int i=P3[ip][0], j=P3[ip][1], k=P3[ip][2];
            vec4 qi=qs[i], qj=qs[j], qk=qs[k], K=add4(qi, qj);
            double qi2=dot4(qi,qi), qj2=dot4(qj,qj), qk2=dot4(qk,qk);
            cplx dens = mv2 - qi2 - qj2;
            cplx F1ij = F10*mv2*(3*mv2 - qi2 - qj2)/(3*dens*dens);
            cplx F2ij = -F10*2*mv2*mv2/(3*dens*dens);
            double t1[4][4], t2[4][4]; r_TS1(qi, qj, t1); r_TS2(qi, qj, t2);
            cplx V1[4][4];
            for (int a=0;a<4;a++) for (int b=0;b<4;b++)
                V1[a][b] = I*((F1ij/MS)*t1[a][b] + (F2ij/(MS*MS*MS))*t2[a][b]);
            cplx prop = I/(dot4(K,K) - MS*MS + I*MS*GS);
            cplx v2[4]={0,0,0,0};
            if (ch==5) {
                double dp = dot4(sub4(pp,qk), sub4(pp,qk)) - MPI_VAL*MPI_VAL;
                double dm = dot4(sub4(qk,pm), sub4(qk,pm)) - MPI_VAL*MPI_VAL;
                cplx f = G_SIGPP * vmd_p(qk2, M_RHO, G_RHO);
                for (int r=0;r<4;r++) v2[r] = f*((2*pp.v[r]-qk.v[r])/dp + (-2*pm.v[r]+qk.v[r])/dm);
            } else {
                /* ch==3 (f0(500)rho): use SND-constrained g_{rho sigma gamma} = G_RSG; ch==4 (f0(980)rho): VMD */
                cplx g_Srg_k = (ch==3) ? (G_RSG * vmd_p(qk2, M_RHO, G_RHO)) : ((F10*G_RG/MS) * vmd_p(qk2, M_RHO, G_RHO));
                double t2s[4][4]; r_TS1(qk, neg4(P), t2s);
                for (int r=0;r<4;r++) for (int s=0;s<4;s++) v2[r] += I*g_Srg_k*t2s[r][s]*Jlo.v[s];
            }
            ten3 C;
            for (int a=0;a<4;a++) for (int b=0;b<4;b++) for (int c=0;c<4;c++)
                C.m[a][b][c] = prop * V1[a][b] * v2[c];
            add_perm3(&H, &C, i, j, k);
        }
    } else if (ch>=6 && ch<=8) { /* A: f1(1285), f1'(1420), a1^0(1260) */
        double MA = (ch==6)?M_F1:(ch==7)?M_F1P:M_A1;
        double GA = (ch==6)?G_F1:(ch==7)?G_F1P:G_A1;
        double flav = (ch==6)?1.0:(ch==7)?-0.504:0.672;
        int is_a10 = (ch==8);
        cplx mr2=M_RHO*M_RHO-I*M_RHO*G_RHO, mr12=M_RHO1*M_RHO1-I*M_RHO1*G_RHO1, mr22=M_RHO2*M_RHO2-I*M_RHO2*G_RHO2;
        cplx m2v = is_a10 ? (M_OM*M_OM-I*M_OM*G_OM) : mr2;
        cplx zeta = (mr22-mr12)*(mr22-mr2)*(mr12-mr2)/(mr22*mr12*mr2*(mr22-mr12+mr2));
        for (int ip=0;ip<3;ip++) {
            int i=P3[ip][0], j=P3[ip][1], k=P3[ip][2];
            vec4 qi=qs[i], qj=qs[j], qk=qs[k], K=add4(qi, qj);
            double qi2=dot4(qi,qi), qj2=dot4(qj,qj), qk2=dot4(qk,qk);
            cplx Fa1, Fa2, Fs;
            if (!is_a10) {
                cplx da=(qi2-mr2)*(qj2-mr2)*(qi2-mr12)*(qj2-mr12)*(qi2-mr22)*(qj2-mr22);
                cplx ds=(qi2-mr2)*(qj2-mr2)*(qi2-mr12)*(qj2-mr12);
                Fa1 = CA1_F1*zeta*mr2*mr2*mr12*mr12*mr22*mr22*(qi2-qj2)/da;
                Fa2 = CA2_F1*zeta*mr2*mr2*mr12*mr12*mr22*mr22*(qi2-qj2)/da;
                Fs  = CS_F1 *mr2*mr2*mr12*mr12/ds;
            } else {
                /* Exact I=1 x I=0 symmetrization: 0.5*(rho(1)omega(2) + omega(1)rho(2)) */
                cplx da1=(qi2-mr2)*(qj2-m2v)*(qi2-mr12)*(qj2-mr12)*(qi2-mr22)*(qj2-mr22);
                cplx da2=(qi2-m2v)*(qj2-mr2)*(qi2-mr12)*(qj2-mr12)*(qi2-mr22)*(qj2-mr22);
                cplx ds1=(qi2-mr2)*(qj2-m2v)*(qi2-mr12)*(qj2-mr12);
                cplx ds2=(qi2-m2v)*(qj2-mr2)*(qi2-mr12)*(qj2-mr12);
                cplx ka = 0.5*zeta*mr2*mr2*mr12*mr12*mr22*mr22*(qi2-qj2)*(1.0/da1 + 1.0/da2);
                Fa1 = CA1_F1*ka; Fa2 = CA2_F1*ka;
                Fs  = CS_F1*0.5*mr2*mr2*mr12*mr12*(1.0/ds1 + 1.0/ds2);
            }
            double Ta1[4][4][4], Ta2[4][4][4], Ts[4][4][4], T2_1[4][4][4], T2_2[4][4][4], T2_s[4][4][4];
            r_TA(qi, qj, Ta1, Ta2, Ts);
            r_TA(neg4(P), qk, T2_1, T2_2, T2_s);
            cplx fac_r = is_a10 ? (0.5*G_RG/mr2) : (G_RG/mr2);
            cplx da_r = (qk2-m2v)*(mr2-mr12)*(qk2-mr12)*(mr2-mr22)*(qk2-mr22);
            cplx ds_r = (qk2-m2v)*(mr2-mr12)*(qk2-mr12);
            cplx F1r = fac_r*CA1_F1*zeta*mr2*mr2*mr12*mr12*mr22*mr22*(mr2-qk2)/da_r;
            cplx F2r = fac_r*CA2_F1*zeta*mr2*mr2*mr12*mr12*mr22*mr22*(mr2-qk2)/da_r;
            cplx Fsr = fac_r*CS_F1 *mr2*mr2*mr12*mr12/ds_r;
            cplx V2[4][4]; memset(V2, 0, sizeof(V2));
            cplx c2 = (I/(MA*MA))*flav;
            for (int r=0;r<4;r++) for (int b=0;b<4;b++) for (int s=0;s<4;s++)
                V2[r][b] += c2*(F1r*T2_1[s][r][b]+F2r*T2_2[s][r][b]+Fsr*T2_s[s][r][b])*Jlo.v[s];
            cplx prop_s = -I/(dot4(K,K) - MA*MA + I*MA*GA);
            double Pab[4][4];
            for (int a=0;a<4;a++) for (int b=0;b<4;b++)
                Pab[a][b] = ((a==b)?GM[a]:0.0) - (GM[a]*K.v[a])*(GM[b]*K.v[b])/(MA*MA);
            ten3 C;
            for (int m=0;m<4;m++) for (int n=0;n<4;n++) {
                cplx pv[4]={0,0,0,0};
                for (int b=0;b<4;b++) for (int a=0;a<4;a++)
                    pv[b] += c2*(Fa1*Ta1[m][n][a]+Fa2*Ta2[m][n][a]+Fs*Ts[m][n][a])*Pab[a][b];
                for (int r=0;r<4;r++) {
                    cplx v=0; for (int b=0;b<4;b++) v += pv[b]*V2[r][b];
                    C.m[m][n][r] = prop_s * v;
                }
            }
            add_perm3(&H, &C, i, j, k);
        }
    } else if (ch==9) { /* f2(1270) -> rho0 gamma */
        double MT2 = M_F2*M_F2;
        for (int ip=0;ip<3;ip++) {
            int i=P3[ip][0], j=P3[ip][1], k=P3[ip][2];
            vec4 qi=qs[i], qj=qs[j], qk=qs[k], K=add4(qi, qj);
            cplx Fij = G_F2GG*vmd_p(dot4(qi,qi),M_RHO,G_RHO)*vmd_p(dot4(qj,qj),M_RHO,G_RHO);
            cplx Fk  = G_F2GG*G_RG*vmd_p(dot4(qk,qk),M_RHO,G_RHO);
            double T1[4][4][4][4], T2[4][4][4][4];
            r_TT(qi, qj, T1); r_TT(neg4(P), qk, T2);
            double gt[4][4];
            for (int a=0;a<4;a++) for (int b=0;b<4;b++)
                gt[a][b] = -((a==b)?GM[a]:0.0) + (GM[a]*K.v[a])*(GM[b]*K.v[b])/MT2;
            cplx V2ab[4][4][4]; memset(V2ab, 0, sizeof(V2ab));
            for (int r=0;r<4;r++) {
                cplx t2cd[4][4];
                for (int c=0;c<4;c++) for (int d=0;d<4;d++) {
                    cplx t=0; for (int s=0;s<4;s++) t += T2[s][r][c][d]*Jlo.v[s];
                    t2cd[c][d] = t;
                }
                cplx tr=0; for (int c=0;c<4;c++) for (int d=0;d<4;d++) tr += gt[c][d]*t2cd[c][d];
                for (int a=0;a<4;a++) for (int b=0;b<4;b++) {
                    cplx t = -(1.0/3.0)*gt[a][b]*tr;
                    for (int c=0;c<4;c++) for (int d=0;d<4;d++) t += gt[a][c]*gt[b][d]*t2cd[c][d];
                    V2ab[r][a][b] = (I/M_F2)*Fk*t;
                }
            }
            cplx prop = (I/(dot4(K,K)-MT2+I*M_F2*G_F2)) * (I/M_F2) * Fij;
            ten3 C;
            for (int m=0;m<4;m++) for (int n=0;n<4;n++) for (int r=0;r<4;r++) {
                cplx v=0; for (int a=0;a<4;a++) for (int b=0;b<4;b++) v += T1[m][n][a][b]*V2ab[r][a][b];
                C.m[m][n][r] = prop * v;
            }
            add_perm3(&H, &C, i, j, k);
        }
    } else if (ch==10) { /* ChPT O(p^4) polarizability (VMD-dressed) */
        for (int ip=0;ip<3;ip++) {
            int i=P3[ip][0], j=P3[ip][1], k=P3[ip][2];
            vec4 qi=qs[i], qj=qs[j], qk=qs[k];
            double t1[4][4]; r_TS1(qi, qj, t1);
            double dp = dot4(sub4(pp,qk),sub4(pp,qk)) - MPI_VAL*MPI_VAL;
            double dm = dot4(sub4(qk,pm),sub4(qk,pm)) - MPI_VAL*MPI_VAL;
            double br[4]; for (int r=0;r<4;r++) br[r] = (2*pp.v[r]-qk.v[r])/dp + (-2*pm.v[r]+qk.v[r])/dm;
            ten3 C;
            for (int a=0;a<4;a++) for (int b=0;b<4;b++) for (int c=0;c<4;c++)
                C.m[a][b][c] = 2.0*I*C_POL*t1[a][b]*br[c];
            add_perm3(&H, &C, i, j, k);
        }
        cplx dr = vmd_p(dot4(q1,q1),M_RHO,G_RHO)*vmd_p(dot4(q2,q2),M_RHO,G_RHO)*vmd_p(dot4(q3,q3),M_RHO,G_RHO);
        for (int a=0;a<4;a++) for (int b=0;b<4;b++) for (int c=0;c<4;c++) H.m[a][b][c] *= dr;
    } else if (ch==11 || ch==12) { /* Charged a1+- or rho+- RChT exact U(1)_em */
        int is_rho = (ch==12);
        double MV = is_rho ? M_RHO : M_A1, GV = is_rho ? G_RHO : G_A1, gC = is_rho ? G_RPG : G_A1PG;
        cplx m2 = MV*MV - I*MV*GV;
        cplx dr = is_rho
            ? vmd_p(dot4(q1,q1),M_OM,G_OM)*vmd_p(dot4(q2,q2),M_OM,G_OM)*vmd_p(dot4(q3,q3),M_OM,G_OM)
            : vmd_p(dot4(q1,q1),M_RHO,G_RHO)*vmd_p(dot4(q2,q2),M_RHO,G_RHO)*vmd_p(dot4(q3,q3),M_RHO,G_RHO);
        /* Helper lambdas expanded inline */
        for (int ip=0;ip<6;ip++) {
            int ia=P6[ip][0], ib=P6[ip][1], ic=P6[ip][2];
            vec4 qa=qs[ia], qb=qs[ib], qc=qs[ic];
            vec4 ka=sub4(qa, pm), pm1=sub4(pp, qc), pm2=sub4(qc, pm), ka2=sub4(pp, qb);
            cplx V1a[4][4], V1b[4][4], V1a2[4][4], V1b2[4][4], V1c[4][4], Pa[4][4], Pa2[4][4], P1[4][4], P2[4][4];
            double tmp[4][4];
            if (!is_rho) {
                r_TS1(qa, neg4(ka), tmp); for(int m=0;m<4;m++)for(int n=0;n<4;n++) V1a[m][n]=-2*I*gC*tmp[m][n];
                r_TS1(qb, ka, tmp);       for(int m=0;m<4;m++)for(int n=0;n<4;n++) V1b[m][n]=-2*I*gC*tmp[m][n];
                r_TS1(qa, neg4(ka2), tmp);for(int m=0;m<4;m++)for(int n=0;n<4;n++) V1a2[m][n]=-2*I*gC*tmp[m][n];
                r_TS1(qb, ka2, tmp);      for(int m=0;m<4;m++)for(int n=0;n<4;n++) V1b2[m][n]=-2*I*gC*tmp[m][n];
                r_TS1(qc, pm1, tmp);      for(int m=0;m<4;m++)for(int n=0;n<4;n++) V1c[m][n]=-2*I*gC*tmp[m][n];
            } else {
                r_eps_ab(qa, neg4(ka), tmp); for(int m=0;m<4;m++)for(int n=0;n<4;n++) V1a[m][n]=-I*gC*tmp[m][n];
                r_eps_ab(qb, ka, tmp);       for(int m=0;m<4;m++)for(int n=0;n<4;n++) V1b[m][n]=-I*gC*tmp[m][n];
                r_eps_ab(qa, neg4(ka2), tmp);for(int m=0;m<4;m++)for(int n=0;n<4;n++) V1a2[m][n]=-I*gC*tmp[m][n];
                r_eps_ab(qb, ka2, tmp);      for(int m=0;m<4;m++)for(int n=0;n<4;n++) V1b2[m][n]=-I*gC*tmp[m][n];
                r_eps_ab(qc, pm1, tmp);      for(int m=0;m<4;m++)for(int n=0;n<4;n++) V1c[m][n]=-I*gC*tmp[m][n];
            }
            cplx fa=(-I/(dot4(ka,ka)-m2)), fa2=(-I/(dot4(ka2,ka2)-m2)), f2p=(-I/(dot4(pm1,pm1)-m2));
            for (int a=0;a<4;a++) for (int b=0;b<4;b++) {
                double g_ab = (a==b)?GM[a]:0.0;
                Pa[a][b]  = fa *(g_ab - (GM[a]*ka.v[a])*(GM[b]*ka.v[b])/m2);
                Pa2[a][b] = fa2*(g_ab - (GM[a]*ka2.v[a])*(GM[b]*ka2.v[b])/m2);
                P1[a][b]  = Pa[a][b];
                P2[a][b]  = f2p*(g_ab - (GM[a]*pm1.v[a])*(GM[b]*pm1.v[b])/m2);
            }
            cplx d1 = I/(dot4(pm1,pm1)-MPI_VAL*MPI_VAL), d2 = I/(dot4(pm2,pm2)-MPI_VAL*MPI_VAL);
            ten3 C1, C2, C3;
            double Vaag[4][4][4];
            vec4 ks = add4(ka, pm1);
            for (int r=0;r<4;r++) for (int a=0;a<4;a++) for (int b=0;b<4;b++)
                Vaag[r][a][b] = ((a==b)?GM[a]:0.0)*ks.v[r] - ka.v[b]*((a==r)?GM[a]:0.0) - pm1.v[a]*((b==r)?GM[b]:0.0);
            for (int m=0;m<4;m++) for (int n=0;n<4;n++) {
                cplx t1=0, t2=0;
                for (int a=0;a<4;a++) for (int b=0;b<4;b++) {
                    t1 += V1a[m][a]*Pa[a][b]*V1b[n][b];
                    t2 += V1a2[m][a]*Pa2[a][b]*V1b2[n][b];
                }
                for (int r=0;r<4;r++) {
                    C1.m[m][n][r] = t1 * (-I*(2*pp.v[r]-qc.v[r])) * d1;
                    C2.m[r][m][n] = (-I*(-2*pm.v[r]+qc.v[r])) * t2 * d2;
                    cplx t3=0;
                    for (int a=0;a<4;a++) for (int b=0;b<4;b++) for (int c=0;c<4;c++) for (int d=0;d<4;d++)
                        t3 += V1a[m][a]*P1[a][c]*(-I*Vaag[n][c][d])*P2[d][b]*V1c[r][b];
                    C3.m[m][n][r] = -t3;
                }
            }
            add_perm3(&H, &C1, ia, ib, ic);
            add_perm3(&H, &C2, ic, ia, ib);
            add_perm3(&H, &C3, ia, ib, ic);
        }
        for (int ip=0;ip<3;ip++) {
            int ia=P3[ip][0], ib=P3[ip][1], ic=P3[ip][2];
            vec4 qa=qs[ia], qb=qs[ib], qc=qs[ic];
            vec4 k1=sub4(pp, qc), k2=sub4(qc, pm);
            cplx Vc[4][4][4], V1k1[4][4], V1k2[4][4], P1[4][4], P2[4][4];
            double tmp[4][4];
            if (!is_rho) {
                for (int m=0;m<4;m++) for (int n=0;n<4;n++) for (int a=0;a<4;a++) {
                    double t1 = qa.v[n]*((m==a)?GM[m]:0.0) - qa.v[a]*((m==n)?GM[m]:0.0);
                    double t2 = qb.v[m]*((n==a)?GM[n]:0.0) - qb.v[a]*((m==n)?GM[m]:0.0);
                    Vc[m][n][a] = -2*I*gC*(t1 + t2);
                }
                r_TS1(qc, k1, tmp);      for(int m=0;m<4;m++)for(int n=0;n<4;n++) V1k1[m][n]=-2*I*gC*tmp[m][n];
                r_TS1(qc, neg4(k2), tmp);for(int m=0;m<4;m++)for(int n=0;n<4;n++) V1k2[m][n]=-2*I*gC*tmp[m][n];
            } else {
                double qal[4], qbl[4];
                for (int x=0;x<4;x++) { qal[x]=GM[x]*qa.v[x]; qbl[x]=GM[x]*qb.v[x]; }
                for (int m=0;m<4;m++) for (int n=0;n<4;n++) for (int a=0;a<4;a++) {
                    double e1=0, e2=0;
                    if (m!=a && m!=n && a!=n) { int x=6-m-a-n; e1=EPS[m][a][n][x]*qal[x]; e2=EPS[n][a][m][x]*qbl[x]; }
                    Vc[m][n][a] = -I*gC*(-e1 - e2);
                }
                r_eps_ab(qc, k1, tmp);      for(int m=0;m<4;m++)for(int n=0;n<4;n++) V1k1[m][n]=-I*gC*tmp[m][n];
                r_eps_ab(qc, neg4(k2), tmp);for(int m=0;m<4;m++)for(int n=0;n<4;n++) V1k2[m][n]=-I*gC*tmp[m][n];
            }
            cplx f1=-I/(dot4(k1,k1)-m2), f2=-I/(dot4(k2,k2)-m2);
            for (int a=0;a<4;a++) for (int b=0;b<4;b++) {
                double g_ab=(a==b)?GM[a]:0.0;
                P1[a][b] = f1*(g_ab - (GM[a]*k1.v[a])*(GM[b]*k1.v[b])/m2);
                P2[a][b] = f2*(g_ab - (GM[a]*k2.v[a])*(GM[b]*k2.v[b])/m2);
            }
            ten3 C4, C5;
            for (int m=0;m<4;m++) for (int n=0;n<4;n++) for (int r=0;r<4;r++) {
                cplx t4=0, t5=0;
                for (int a=0;a<4;a++) for (int b=0;b<4;b++) {
                    t4 += Vc[m][n][a]*P1[a][b]*V1k1[r][b];
                    t5 += V1k2[r][a]*P2[a][b]*Vc[m][n][b];
                }
                C4.m[m][n][r] =  t4;
                C5.m[r][m][n] = -t5;
            }
            add_perm3(&H, &C4, ia, ib, ic);
            add_perm3(&H, &C5, ic, ia, ib);
        }
        for (int a=0;a<4;a++) for (int b=0;b<4;b++) for (int c=0;c<4;c++) H.m[a][b][c] *= dr;
    } else if (ch==13) { /* pi_box_EH -> rho0 */
        double c_eh = G_RG / (720.0*PI*PI*pow(MPI_VAL, 4.0));
        vec4 q4 = neg4(P);
        vec4 qt[4] = {q1, q2, q3, q4};
        double T4[4][4][4][4]; memset(T4, 0, sizeof(T4));
        static const int PRT[3][4] = {{0,1,2,3},{0,2,1,3},{0,3,1,2}};
        for (int ip=0;ip<3;ip++) {
            int i=PRT[ip][0], j=PRT[ip][1], k=PRT[ip][2], l=PRT[ip][3];
            double S1[4][4], S2[4][4], P1[4][4], P2[4][4];
            r_TS1(qt[i],qt[j],S1); r_TS1(qt[k],qt[l],S2);
            r_eps_ab(qt[i],qt[j],P1); r_eps_ab(qt[k],qt[l],P2);
            int p[4]={i,j,k,l};
            for (int a=0;a<4;a++) for (int b=0;b<4;b++) for (int c=0;c<4;c++) for (int d=0;d<4;d++) {
                int idx[4]={a,b,c,d}, out[4];
                out[p[0]]=idx[0]; out[p[1]]=idx[1]; out[p[2]]=idx[2]; out[p[3]]=idx[3];
                T4[out[0]][out[1]][out[2]][out[3]] += 7.0*S1[a][b]*S2[c][d] + P1[a][b]*P2[c][d];
            }
        }
        cplx dr = vmd_p(dot4(q1,q1),M_RHO,G_RHO)*vmd_p(dot4(q2,q2),M_RHO,G_RHO)*vmd_p(dot4(q3,q3),M_RHO,G_RHO);
        for (int a=0;a<4;a++) for (int b=0;b<4;b++) for (int c=0;c<4;c++) {
            cplx s=0; for (int d=0;d<4;d++) s += T4[a][b][c][d]*Jlo.v[d];
            H.m[a][b][c] = I * c_eh * dr * s;
        }
    }
    return H;
}

/* Exact sQED hadronic tensor for 2 real photons: gamma*(Q) -> pi+(pp) pi-(pm) gamma(q2) gamma(q3)
 * Used for BOTH FSR-FSR (dressed with F_pi^V(s)) AND checking Ward identities! */
static ten3 build_H_fsqed(vec4 q1, vec4 q2, vec4 q3, vec4 pp, vec4 pm, int dress) {
    ten3 H; memset(&H, 0, sizeof(H));
    vec4 qs[3] = {q1, q2, q3};
    static const int P6[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    static const int P3[3][3] = {{0,1,2},{0,2,1},{1,2,0}};
    for (int ip=0;ip<6;ip++) {
        int a=P6[ip][0], b=P6[ip][1], c=P6[ip][2];
        vec4 qa=qs[a], qc=qs[c];
        vec4 k1=sub4(qa, pm), k2=sub4(pp, qc);
        double d1=dot4(k1,k1)-MPI_VAL*MPI_VAL, d2=dot4(k2,k2)-MPI_VAL*MPI_VAL;
        vec4 v1=add4(scl4(-2.0,pm),qa), v2=add4(k1,k2), v3=sub4(scl4(2.0,pp),qc);
        ten3 C;
        for (int i=0;i<4;i++) for (int j=0;j<4;j++) for (int k=0;k<4;k++)
            C.m[i][j][k] = I * v1.v[i]*v2.v[j]*v3.v[k] / (d1*d2);
        add_perm3(&H, &C, a, b, c);
    }
    for (int ip=0;ip<3;ip++) {
        int a=P3[ip][0], b=P3[ip][1], c=P3[ip][2];
        vec4 qc=qs[c];
        double dp=dot4(sub4(pp,qc),sub4(pp,qc))-MPI_VAL*MPI_VAL;
        double dm=dot4(sub4(qc,pm),sub4(qc,pm))-MPI_VAL*MPI_VAL;
        vec4 br = add4(scl4(1.0/dp, sub4(scl4(2.0,pp),qc)), scl4(1.0/dm, add4(scl4(-2.0,pm),qc)));
        ten3 C;
        for (int i=0;i<4;i++) for (int j=0;j<4;j++) for (int k=0;k<4;k++)
            C.m[i][j][k] = -2.0*I * ((i==j)?GM[i]:0.0) * br.v[k];
        add_perm3(&H, &C, a, b, c);
    }
    if (dress) {
        cplx F1 = F_pi_V(dot4(q1, q1));
        for (int i=0;i<4;i++) for (int j=0;j<4;j++) for (int k=0;k<4;k++) H.m[i][j][k] *= F1;
    }
    return H;
}

/* Exact sQED hadronic tensor for 1 real photon (used for ISR-FSR) */
static void build_H1_fsqed(vec4 q1, vec4 q2, vec4 pp, vec4 pm, cplx out[4][4]) {
    vec4 r = sub4(pp, pm), rp = add4(r, q2), rm = sub4(r, q2);
    vec4 vp = add4(scl4(2.0,pp), q2), vm = sub4(scl4(-2.0,pm), q2);
    double dp = dot4(add4(pp,q2),add4(pp,q2)) - MPI_VAL*MPI_VAL;
    double dm = dot4(add4(pm,q2),add4(pm,q2)) - MPI_VAL*MPI_VAL;
    cplx F1 = F_pi_V(dot4(q1, q1));
    for (int m=0;m<4;m++) for (int n=0;n<4;n++)
        out[m][n] = F1 * (rp.v[m]*vp.v[n]/dp + rm.v[m]*vm.v[n]/dm - 2.0*((m==n)?GM[m]:0.0));
}

/* Exact lepton current L_{mu nu}(km, kp; k1, k2) = sum of 2 perms of emitting real photons k1(mu), k2(nu)
 * with final virtual photon q_V = Q - k1 - k2 (index rho) -> returns mat4 L[mu][nu][rho]!
 * Wait: for speed, compute matrix element M_ii[n][r] directly for fixed (q2=n, q3=r)! */
static void compute_dr_event(vec4 km, vec4 kp, vec4 pp, vec4 pm, vec4 q2, vec4 q3,
                             double *m2_ii, double *m2_ff, double *m2_if, double *m2_tot,
                             double *int_ii, double *int_ff, double *int_if) {
    vec4 Q = add4(km, kp), P = add4(pp, pm), r = sub4(pp, pm);
    double s = dot4(Q, Q), M2 = dot4(P, P);
    cplx FM = F_pi_V(M2);
    mat4 sl_km = slash_r(km, ME_VAL), sl_kp = slash_r(kp, -ME_VAL);
    mat4 sl_r  = slash_r(r, 0.0);

    /* 6 ISR-ISR permutations of (q2[n], q3[r], P[m]) along lepton line km -> kp */
    mat4 Bi[4][4]; /* [n=q2][r=q3] already contracted with (F_M/M^2) (p+-p-)_m! */
    for (int n=0;n<4;n++) for (int k=0;k<4;k++) Bi[n][k] = slash_r((vec4){{0,0,0,0}}, 0.0);

    vec4 pms[3] = {q2, q3, P};
    mat4 oms[3][4];
    for (int n=0;n<4;n++) { oms[0][n] = GAM_LO[n]; oms[1][n] = GAM_LO[n]; oms[2][n] = sl_r; }
    static const int P6[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    cplx c_ii = FM / M2;
    /* Wait: phase check!
     * Born ISR-ISR: (-ie)^3 * (i)^2 * (-i/M^2) * (-ie FM (pp-pm)) = +e^4 (FM/M^2) * [...]!
     * Wait: check signs against SD!
     *   SD: (-ie gamma_mu) * (-i/s) * (i e^3 H^{mu nu rho}) = -i e^4 / s * H!
     *   Check Born FSR-FSR: (-ie gamma_mu) * (-i/s) * (i e^3 H_fsqed^{mu nu rho}) = -i e^4 / s * H_fsqed!
     *   Check Born ISR-ISR relative to FSR-FSR:
     *     ISR-ISR: (-ie)^3 (i)^2 (-i/M^2) (-ie FM r) = (-i)^5 i^2 e^4 = (-i)(-1) e^4 = +i e^4 (Wait: (-i)^4 = +1, times -i = -i! YES: -i e^4 (FM/M^2)!)
     *     Check with 1-photon Born: (-ie)^2 (i) (-i/M^2) (-ie FM r) = (-i)^4 i = +i e^3 (FM/M^2)!
     *     AND H_fsqed = +i e^3 T => (-ie)(-i/s)(+i e^3 T) = -i e^4/s * T!
     *     Both ISR-ISR and FSR-FSR match (-i) * e^4? Check exact Ward & sign with 1-photon!
     *     In 1-photon, M_ISR = (-ie)^2 (i) (-i/M^2) (-ie FM r) = +i e^3, while H_fsr(q1, q2) = -2i g + ... -> (-ie)(-i/s)(-2i) = +2i e^3 / s!
     *     Let's check ISR-ISR vs FSR-FSR:
     *       e-(km) -> g(q2) -> g(q3) -> g*(P) -> e+(kp): (-i)^3 i^2 = +i; photon (-i/M^2); pi vertex (-i FM r) => +i * (-i) * (-i) = -i!
     *       e-(km) -> g*(Q) -> e+(kp) -> H_fsqed(Q, -q2, -q3): (-i) * (-i/s) * (+i T) = -i!
     *     IDENTICAL PHASE (-i e^4)!! */
    for (int ip=0;ip<6;ip++) {
        int a=P6[ip][0], b=P6[ip][1], c=P6[ip][2];
        vec4 pa = sub4(km, pms[a]), pb = sub4(pa, pms[b]);
        double da = dot4(pa, pa) - ME_VAL*ME_VAL, db = dot4(pb, pb) - ME_VAL*ME_VAL;
        mat4 sla = slash_r(pa, ME_VAL), slb = slash_r(pb, ME_VAL);
        double fac = 1.0 / (da * db);
        /* Remember matrix order from kp (left) to km (right): c, b, a! */
        for (int n=0;n<4;n++) for (int k=0;k<4;k++) {
            int idx[3] = {(a==0)?n:(a==1)?k:0, (b==0)?n:(b==1)?k:0, (c==0)?n:(c==1)?k:0};
            mat4 m = mmul(mmul(mmul(oms[c][idx[2]], slb), oms[b][idx[1]]), mmul(sla, oms[a][idx[0]]));
            for (int i=0;i<4;i++) for (int j=0;j<4;j++) Bi[n][k].m[i][j] += c_ii * fac * m.m[i][j];
        }
    }

    /* FSR-FSR: -i e^4 / s * H_fsqed(Q, -q2, -q3) (use -q2, -q3 incoming!) */
    ten3 Hff = build_H_fsqed(Q, neg4(q2), neg4(q3), pp, pm, 1);
    mat4 Bf[4][4];
    for (int n=0;n<4;n++) for (int k=0;k<4;k++) {
        mat4 sm = slash_r((vec4){{0,0,0,0}}, 0.0);
        for (int m=0;m<4;m++) {
            cplx c = (GM[n] * GM[k]) * Hff.m[m][n][k] / (I * s); /* lower (n,k) to match Bi_{nk}, contract upper m with GAM_LO[m]! */
            for (int i=0;i<4;i++) for (int j=0;j<4;j++) sm.m[i][j] += c * GAM_LO[m].m[i][j];
        }
        Bf[n][k] = sm;
    }

    /* ISR-FSR (C-even in pi+pi-, exact 0 when interfered with C-odd SD!) */
    mat4 Bif[4][4];
    cplx h1_2[4][4], h1_3[4][4];
    vec4 Q2 = sub4(Q, q2), Q3 = sub4(Q, q3);
    build_H1_fsqed(Q2, neg4(q3), pp, pm, h1_3);
    build_H1_fsqed(Q3, neg4(q2), pp, pm, h1_2);
    double d_km2 = -2*dot4(km,q2), d_kp2 = -2*dot4(kp,q2);
    double d_km3 = -2*dot4(km,q3), d_kp3 = -2*dot4(kp,q3);
    mat4 sl_km2 = slash_r(sub4(km,q2), ME_VAL), sl_q2kp = slash_r(sub4(q2,kp), ME_VAL);
    mat4 sl_km3 = slash_r(sub4(km,q3), ME_VAL), sl_q3kp = slash_r(sub4(q3,kp), ME_VAL);
    double s2 = dot4(Q2, Q2), s3 = dot4(Q3, Q3);
    for (int n=0;n<4;n++) for (int k=0;k<4;k++) {
        mat4 sm = slash_r((vec4){{0,0,0,0}}, 0.0);
        for (int m=0;m<4;m++) {
            /* q2 from ISR (lower n), q3 from FSR (upper k -> lower via GM[k]); contract upper m with GAM_LO[m]! */
            cplx cA = GM[k] * h1_3[m][k] / s2;
            mat4 LA = mmul(mmul(GAM_LO[m], sl_km2), GAM_LO[n]);
            mat4 LB = mmul(mmul(GAM_LO[n], sl_q2kp), GAM_LO[m]);
            /* q3 from ISR (lower k), q2 from FSR (upper n -> lower via GM[n]); contract upper m with GAM_LO[m]! */
            cplx cB = GM[n] * h1_2[m][n] / s3;
            mat4 LC = mmul(mmul(GAM_LO[m], sl_km3), GAM_LO[k]);
            mat4 LD = mmul(mmul(GAM_LO[k], sl_q3kp), GAM_LO[m]);
            for (int i=0;i<4;i++) for (int j=0;j<4;j++)
                sm.m[i][j] += cA*(LA.m[i][j]/d_km2 + LB.m[i][j]/d_kp2)
                            + cB*(LC.m[i][j]/d_km3 + LD.m[i][j]/d_kp3);
        }
        Bif[n][k] = sm;
    }

    /* Precompute trace kernels W_ii, W_ff, W_if for (n, k) */
    double ii=0, ff=0, ifsum=0;
    mat4 Wi[4][4], Wf[4][4], Wif[4][4];
    for (int n=0;n<4;n++) for (int k=0;k<4;k++) {
        double w = GM[n] * GM[k]; /* (-g^{nn})(-g^{kk}) = +g^{nn} g^{kk}! */
        Wi[n][k]  = mmul(mmul(sl_km, dirac_bar(Bi[n][k])),  sl_kp);
        Wf[n][k]  = mmul(mmul(sl_km, dirac_bar(Bf[n][k])),  sl_kp);
        Wif[n][k] = mmul(mmul(sl_km, dirac_bar(Bif[n][k])), sl_kp);
        for (int i=0;i<4;i++) for (int j=0;j<4;j++) {
            ii    += w * creal(Bi[n][k].m[i][j] * Wi[n][k].m[j][i]);
            ff    += w * creal(Bf[n][k].m[i][j] * Wf[n][k].m[j][i]);
            ifsum += w * creal(Bif[n][k].m[i][j] * Wif[n][k].m[j][i]);
        }
        /* Multiply by w in a SEPARATE loop so W[j][i] is not mutated before reading! */
        for (int i=0;i<4;i++) for (int j=0;j<4;j++) {
            Wi[n][k].m[i][j] *= w; Wf[n][k].m[i][j] *= w; Wif[n][k].m[i][j] *= w;
        }
    }
    double e8 = pow(4.0*PI*ALPHA, 4.0);
    *m2_ii = 0.25 * e8 * ii;
    *m2_ff = 0.25 * e8 * ff;
    *m2_if = 0.25 * e8 * ifsum;
    /* Total LO incl. (ISR-ISR + FSR-FSR) interference */
    double tot = 0;
    for (int n=0;n<4;n++) for (int k=0;k<4;k++) {
        for (int i=0;i<4;i++) for (int j=0;j<4;j++) {
            cplx b = Bi[n][k].m[i][j] + Bf[n][k].m[i][j] + Bif[n][k].m[i][j];
            tot += creal(b * (Wi[n][k].m[j][i] + Wf[n][k].m[j][i] + Wif[n][k].m[j][i]));
        }
    }
    *m2_tot = 0.25 * e8 * tot;

    /* Now interfere ALL 14 SD channels (exact 2 Re[B^* M_SD])! */
    for (int ch=0; ch<NCH; ch++) {
        ten3 Hs = build_H_sd(ch, Q, neg4(q2), neg4(q3), pp, pm);
        double s_ii=0, s_ff=0, s_if=0;
        for (int n=0;n<4;n++) for (int k=0;k<4;k++) {
            mat4 sm = slash_r((vec4){{0,0,0,0}}, 0.0);
            for (int m=0;m<4;m++) {
                cplx c = (GM[n] * GM[k]) * Hs.m[m][n][k] / (I * s);
                for (int i=0;i<4;i++) for (int j=0;j<4;j++) sm.m[i][j] += c * GAM_LO[m].m[i][j];
            }
            for (int i=0;i<4;i++) for (int j=0;j<4;j++) {
                s_ii += 2.0 * creal(sm.m[i][j] * Wi[n][k].m[j][i]);
                s_ff += 2.0 * creal(sm.m[i][j] * Wf[n][k].m[j][i]);
                s_if += 2.0 * creal(sm.m[i][j] * Wif[n][k].m[j][i]);
            }
        }
        int_ii[ch] = 0.25 * e8 * s_ii;
        int_ff[ch] = 0.25 * e8 * s_ff;
        int_if[ch] = 0.25 * e8 * s_if;
    }
}

/* PRNG */
static uint64_t rs[4] = {0x123456789abcdef0ULL, 0xfedcba9876543210ULL, 0x0f1e2d3c4b5a6978ULL, 0x8796a5b4c3d2e1f0ULL};
static inline uint64_t rotl(uint64_t x, int k) { return (x<<k)|(x>>(64-k)); }
static inline double randu(void) {
    uint64_t res = rotl(rs[1]*5, 7)*9, t = rs[1]<<17;
    rs[2]^=rs[0]; rs[3]^=rs[1]; rs[1]^=rs[2]; rs[0]^=rs[3];
    rs[2]^=t; rs[3]=rotl(rs[3], 45);
    return (res>>11)*(1.0/9007199254740992.0);
}

static vec4 boost_to_lab(vec4 p, vec4 P, double M) {
    double E=P.v[0], bx=P.v[1]/E, by=P.v[2]/E, bz=P.v[3]/E, b2=bx*bx+by*by+bz*bz;
    if (b2 < 1e-24) return p;
    double gam=E/M, bp=bx*p.v[1]+by*p.v[2]+bz*p.v[3], fac=(gam-1.0)*bp/b2+gam*p.v[0];
    return (vec4){{gam*(p.v[0]+bp), p.v[1]+fac*bx, p.v[2]+fac*by, p.v[3]+fac*bz}};
}

/* Exact 4-body phase space e+e- -> gamma(q2) + gamma(q3) + [pi+(pp) pi-(pm)] (incl. 1/2! for identical photons!) */
static double sample_ps4(double sqs, double Eg_min, double M2_min, double M2_max,
                         vec4 *km, vec4 *kp, vec4 *pp, vec4 *pm, vec4 *q2, vec4 *q3) {
    double s = sqs*sqs, be = sqrt(1.0 - 4*ME_VAL*ME_VAL/s), pe = 0.5*sqs*be;
    *km = (vec4){{0.5*sqs, 0, 0,  pe}};
    *kp = (vec4){{0.5*sqs, 0, 0, -pe}};
    /* Sample photon q2 energy (log-flat) and angles */
    double E2_max = 0.5*(s - M2_min)/sqs;
    double E2 = Eg_min * pow(E2_max/Eg_min, randu());
    double jE2 = E2 * log(E2_max/Eg_min);
    /* Sample photon q2 angle with collinear importance sampling 1/(1 - beta_e^2 c2^2) */
    double zlo = log((1.0-be)/(1.0+be)), zhi = log((1.0+be)/(1.0-be));
    double z = zlo + randu()*(zhi - zlo);
    double c2 = (exp(z)-1.0)/(exp(z)+1.0)/be;
    if (c2 > 1.0) c2 = 1.0;
    if (c2 < -1.0) c2 = -1.0;
    double jc2 = (zhi - zlo)*(1.0 - be*be*c2*c2)/(2.0*be);
    double s2 = sqrt(fmax(0.0, 1.0 - c2*c2));
    *q2 = (vec4){{E2, E2*s2, 0.0, E2*c2}}; /* phi2 = 0 (2pi integrated!) */
    vec4 Q2 = sub4(add4(*km, *kp), *q2);
    double sq2_2 = dot4(Q2, Q2);
    if (sq2_2 <= M2_min) return 0.0;
    double sq2 = sqrt(sq2_2);
    /* Sample M_pipi^2 in [M2_min, min(M2_max, sq2_2 - 2*sq2*Eg_min*0.5)] */
    double m2hi = fmin(M2_max, sq2_2 - 0.5*sq2*Eg_min);
    if (m2hi <= M2_min) return 0.0;
    double eps_min = sq2_2 - m2hi, eps_max = sq2_2 - M2_min;
    double eps = eps_min * pow(eps_max/eps_min, randu());
    double M2 = sq2_2 - eps, jM2 = eps * log(eps_max/eps_min);
    /* Sample q3 in Q2 rest frame, boost to lab */
    double E3r = 0.5*(sq2_2 - M2)/sq2;
    double c3 = -1.0 + 2.0*randu(), s3 = sqrt(fmax(0.0, 1.0 - c3*c3)), phi3 = 2.0*PI*randu();
    vec4 q3r = {{E3r, E3r*s3*cos(phi3), E3r*s3*sin(phi3), E3r*c3}};
    vec4 Pr  = {{sq2 - E3r, -q3r.v[1], -q3r.v[2], -q3r.v[3]}};
    *q3 = boost_to_lab(q3r, Q2, sq2);
    vec4 P = boost_to_lab(Pr, Q2, sq2);
    if (q3->v[0] < Eg_min) return 0.0;
    /* Sample pi+ pi- in P rest frame */
    double M = sqrt(M2), bf = sqrt(1.0 - 4*MPI_VAL*MPI_VAL/M2), pf = 0.5*M*bf;
    double cm = -1.0 + 2.0*randu(), sm = sqrt(fmax(0.0, 1.0 - cm*cm)), phim = 2.0*PI*randu();
    vec4 p1r = {{0.5*M, pf*sm*cos(phim), pf*sm*sin(phim), pf*cm}};
    vec4 p2r = {{0.5*M, -p1r.v[1], -p1r.v[2], -p1r.v[3]}};
    *pp = boost_to_lab(p1r, P, M);
    *pm = boost_to_lab(p2r, P, M);
    /* dPhi_4 = [1/(2pi) dsq2^2] * [E2/(16 pi^2 sqs) dOmega2] * [1/(2pi) dM2] * [E3r/(16 pi^2 sq2) dOmega3] * [bf/(32 pi^2) dOmegam]
     * Note dsq2^2 = 2 sqs dE2!  And dOmega2 = 2 * 2pi = 4pi, dOmega3 = 4pi, dOmegam = 4pi!
     * And 1/2! for 2 identical photons! */
    double dPhi2_g2 = (2.0*sqs*jE2) / (2.0*PI) * (E2 / (16.0*PI*PI*sqs)) * (2.0*PI * jc2);
    double dPhi2_g3 = jM2 / (2.0*PI) * (E3r / (16.0*PI*PI*sq2)) * (4.0*PI);
    double dPhi2_pi = (bf / (32.0*PI*PI)) * (4.0*PI);
    return 0.5 * dPhi2_g2 * dPhi2_g3 * dPhi2_pi / (2.0*s*be) * GEV2_TO_NB;
}

static int pass_kloe_dr(int sc, vec4 pp, vec4 pm, vec4 q2, vec4 q3) {
    double deg = 180.0/PI;
    double thp=acos(fmax(-1,fmin(1,vec3_cos(pp))))*deg;
    double thm=acos(fmax(-1,fmin(1,vec3_cos(pm))))*deg;
    double th2=acos(fmax(-1,fmin(1,vec3_cos(q2))))*deg;
    double th3=acos(fmax(-1,fmin(1,vec3_cos(q3))))*deg;
    double M2 = dot4(add4(pp, pm), add4(pp, pm));
    if (sc == 0) { /* KLOE-LA tagged + 2nd photon > 20 MeV anywhere outside beam pipe (>15 deg) */
        if (thp<50||thp>130||thm<50||thm>130) return 0;
        if (fabs(pp.v[3])<=0.090 && vec3_pt(pp)<=0.160) return 0;
        if (fabs(pm.v[3])<=0.090 && vec3_pt(pm)<=0.160) return 0;
        if (M2<0.10 || M2>0.85) return 0;
        int ok2 = (q2.v[0]>0.020 && th2>=50 && th2<=130);
        int ok3 = (q3.v[0]>0.020 && th3>=50 && th3<=130);
        if (!(ok2 || ok3)) return 0;
        /* Both photons hard > 20 MeV, angle > 15 deg from beam */
        return (q2.v[0]>0.020 && q3.v[0]>0.020 && th2>=15 && th2<=165 && th3>=15 && th3<=165);
    } else if (sc == 1) { /* KLOE-SA tagged + 2nd hard photon > 20 MeV */
        if (thp<50||thp>130||thm<50||thm>130) return 0;
        if (fabs(pp.v[3])<=0.090 && vec3_pt(pp)<=0.160) return 0;
        if (fabs(pm.v[3])<=0.090 && vec3_pt(pm)<=0.160) return 0;
        if (M2<0.35 || M2>0.95) return 0;
        int ok2 = (q2.v[0]>0.020 && (th2<=15 || th2>=165));
        int ok3 = (q3.v[0]>0.020 && (th3<=15 || th3>=165));
        if (!(ok2 || ok3)) return 0;
        return (q2.v[0]>0.020 && q3.v[0]>0.020 && th2>=5 && th2<=175 && th3>=5 && th3<=175);
    } else { /* BESIII-like double-photon (sqrt(s)=4 GeV, Eg2,3 > 0.1 GeV, |cos|<0.92) */
        if (fabs(vec3_cos(pp))>=0.93 || vec3_pt(pp)<=0.300) return 0;
        if (fabs(vec3_cos(pm))>=0.93 || vec3_pt(pm)<=0.300) return 0;
        if (fabs(vec3_cos(q2))>=0.92 || fabs(vec3_cos(q3))>=0.92) return 0;
        if (q2.v[0]<0.10 || q3.v[0]<0.10) return 0;
        return (q2.v[0]>=0.40 || q3.v[0]>=0.40);
    }
}

int main(int argc, char **argv) {
    init_tables();
    int N_acc = (argc > 1) ? atoi(argv[1]) : 30000;

    /* 1. Exact Ward identity & C-parity & Bose symmetry test on q2, q3 */
    vec4 km, kp, pp, pm, q2, q3;
    while (sample_ps4(1.02, 0.05, 0.30, 0.70, &km, &kp, &pp, &pm, &q2, &q3) == 0.0) {}
    vec4 Q = add4(km, kp);
    printf("=== WARD, BOSE & C-PARITY CHECKS (double-real, q1^2=s, q2^2=q3^2=0) ===\n");
    double m2ii, m2ff, m2if, m2t, iii[NCH], iff[NCH], iif[NCH];
    compute_dr_event(km, kp, pp, pm, q2, q3, &m2ii, &m2ff, &m2if, &m2t, iii, iff, iif);
    ten3 Hff = build_H_fsqed(Q, neg4(q2), neg4(q3), pp, pm, 1);
    double nff=0, w2=0, w3=0;
    for (int a=0;a<4;a++) for (int b=0;b<4;b++) for (int c=0;c<4;c++) nff = fmax(nff, cabs(Hff.m[a][b][c]));
    for (int a=0;a<4;a++) for (int c=0;c<4;c++) {
        cplx s=0; for (int b=0;b<4;b++) s += GM[b]*(-q2.v[b])*Hff.m[a][b][c];
        w2 = fmax(w2, cabs(s)/nff);
    }
    for (int a=0;a<4;a++) for (int b=0;b<4;b++) {
        cplx s=0; for (int c=0;c<4;c++) s += GM[c]*(-q3.v[c])*Hff.m[a][b][c];
        w3 = fmax(w3, cabs(s)/nff);
    }
    printf("  FsQED (FSR-FSR) : W2=%.1e W3=%.1e\n", w2, w3);
    for (int ch=0; ch<NCH; ch++) {
        ten3 H = build_H_sd(ch, Q, neg4(q2), neg4(q3), pp, pm);
        ten3 Hs = build_H_sd(ch, Q, neg4(q3), neg4(q2), pp, pm);
        double nm=0, wd1=0, wd2=0, wd3=0, bs=0;
        for (int a=0;a<4;a++) for (int b=0;b<4;b++) for (int c=0;c<4;c++) {
            nm = fmax(nm, cabs(H.m[a][b][c]));
            bs = fmax(bs, cabs(H.m[a][b][c] - Hs.m[a][c][b]));
        }
        for (int b=0;b<4;b++) for (int c=0;c<4;c++) {
            cplx s=0; for (int a=0;a<4;a++) s += GM[a]*Q.v[a]*H.m[a][b][c];
            wd1 = fmax(wd1, cabs(s)/nm);
        }
        for (int a=0;a<4;a++) for (int c=0;c<4;c++) {
            cplx s=0; for (int b=0;b<4;b++) s += GM[b]*(-q2.v[b])*H.m[a][b][c];
            wd2 = fmax(wd2, cabs(s)/nm);
        }
        for (int a=0;a<4;a++) for (int b=0;b<4;b++) {
            cplx s=0; for (int c=0;c<4;c++) s += GM[c]*(-q3.v[c])*H.m[a][b][c];
            wd3 = fmax(wd3, cabs(s)/nm);
        }
        printf("  %-12s: W1=%.1e W2=%.1e W3=%.1e B23=%.1e | C-odd_check(IF/II)=%.1e\n",
               CH_NAME[ch], wd1, wd2, wd3, bs/nm, fabs(iif[ch])/fmax(1e-30,fabs(iii[ch])));
    }

    /* 2. Full MC across KLOE-LA, KLOE-SA, BESIII (double-real 2-photon) */
    const char *sn[3] = {"KLOE-LA-2g", "KLOE-SA-2g", "BESIII-2g"};
    const double sqs_a[3] = {1.02, 1.02, 4.0};
    const double egmin[3] = {0.020, 0.020, 0.100};
    const double m2min[3] = {0.10, 0.35, 4.0*MPI_VAL*MPI_VAL*1.05};
    const double m2max[3] = {0.85, 0.95, 12.0};
    const double lo1g_nb[3] = {2.68, 16.70, 0.08}; /* benchmark LO 1-photon cross sections */

    for (int sc=0; sc<3; sc++) {
        double s_tot=0, s_tot2=0, s_ii=0, s_ff=0, s_if=0;
        double sii[NCH]={0}, sff[NCH]={0}, sd2[NCH]={0};
        int n_try=0, n_acc=0;
        while (n_acc < N_acc) {
            double wt = sample_ps4(sqs_a[sc], egmin[sc], m2min[sc], m2max[sc], &km, &kp, &pp, &pm, &q2, &q3);
            n_try++;
            if (wt == 0.0 || !pass_kloe_dr(sc, pp, pm, q2, q3)) continue;
            n_acc++;
            compute_dr_event(km, kp, pp, pm, q2, q3, &m2ii, &m2ff, &m2if, &m2t, iii, iff, iif);
            double x = wt*m2t;
            s_tot += x; s_tot2 += x*x;
            s_ii += wt*m2ii; s_ff += wt*m2ff; s_if += wt*m2if;
            for (int ch=0;ch<NCH;ch++) {
                double xd = wt*(iii[ch] + iff[ch]);
                sii[ch] += wt*iii[ch]; sff[ch] += wt*iff[ch]; sd2[ch] += xd*xd;
            }
        }
        double sig = s_tot/n_try, err = sqrt(fmax(0.0, s_tot2/n_try - sig*sig)/n_try);
        printf("\n=== DOUBLE-REAL %s (sqrt(s)=%.2f GeV, n_acc=%d, n_try=%d) ===\n", sn[sc], sqs_a[sc], n_acc, n_try);
        printf("  LO(2g): %.5f +/- %.5f nb (II=%.5f, FF=%.5f, IF=%.5f) [LO(2g)/LO(1g)=%.4f]\n",
               sig, err, s_ii/n_try, s_ff/n_try, s_if/n_try, sig/lo1g_nb[sc]);
        printf("  %-12s | %11s | %11s | %11s | %11s | %11s\n",
               "channel", "d/LO(2g)", "mc_err", "II/LO(2g)", "FF/LO(2g)", "d/LO(1g)");
        for (int ch=0;ch<NCH;ch++) {
            double d = (sii[ch]+sff[ch])/n_try;
            double de = sqrt(fmax(0.0, sd2[ch]/n_try - d*d)/n_try);
            printf("  %-12s | %+11.3e | %11.3e | %+11.3e | %+11.3e | %+11.3e\n",
                   CH_NAME[ch], d/sig, de/sig, (sii[ch]/n_try)/sig, (sff[ch]/n_try)/sig, d/lo1g_nb[sc]);
        }
    }
    return 0;
}
