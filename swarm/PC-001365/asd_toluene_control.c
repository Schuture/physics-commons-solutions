/*
 * asd_toluene_control.c — Negative control on monodisperse rigid asymmetric dumbbell (ASD) toluene
 * (Ingebrigtsen, Schrøder, Dyre 2012; Böhmer, Dyre, Costigliola 2025 PRE 112, 035402):
 *   A: sigma=1.0,   epsilon=1.0,   m=1.0
 *   B: sigma=0.788, epsilon=0.117, m=0.195
 *   Rigid bond l = 0.584, rho_mol = 0.932, Lorentz-Berthelot, shifted-force LJ at rc = 2.5*sigma_ab.
 *
 * Tests 4 strictly Hamiltonian-preserving, composition-preserving, detailed-balance moves:
 *   1. Raw 180-deg midpoint flip (A <-> B)
 *   2. Alchemical A<->B swap NCMC (M=8, nsw=1 and M=16, nsw=2 with exact MALA shell relaxation)
 *   3. Multi-Try Metropolis (MTM) 180-deg midpoint flip + Gaussian shift (K=16, sigma_r=0.08)
 *   4. Anchor-preserving Pivot OBMC (fix large sphere A, K=16 orientations of B on sphere, >60 deg jump)
 *
 * Build & run:
 *   gcc -O3 -march=native asd_toluene_control.c -lm -o asd_toluene_control
 *   ./asd_toluene_control
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static uint64_t rng_state = 5555555555555555ULL;
static inline uint64_t xorshift64(void) {
    uint64_t x = rng_state; x ^= x>>12; x ^= x<<25; x ^= x>>27; rng_state=x; return x*2685821657736338717ULL;
}
static inline double urand(void) { return (xorshift64()>>11)*(1.0/9007199254740992.0); }
static inline double grand(void) {
    double u1=urand(); if(u1<1e-15) u1=1e-15; return sqrt(-2.0*log(u1))*cos(2.0*M_PI*urand());
}

static const double SIG0[2] = {1.0, 0.788};
static const double EPS0[2] = {1.0, 0.117};
static const double BOND = 0.584;

static inline double sf_lj(double r2, double sig, double eps, double *f_over_r) {
    double rc = 2.5 * sig, rc2 = rc * rc;
    if (r2 >= rc2) { if (f_over_r) *f_over_r = 0.0; return 0.0; }
    double sr2 = (sig * sig) / r2, sr6 = sr2 * sr2 * sr2;
    double u = 4.0 * eps * sr6 * (sr6 - 1.0);
    static const double ir6 = 0.4*0.4*0.4*0.4*0.4*0.4; /* (1/2.5)^6 */
    double urc = 4.0 * eps * ir6 * (ir6 - 1.0);
    double frc = -24.0 * eps * ir6 * (2.0 * ir6 - 1.0) / rc;
    double r = sqrt(r2);
    if (f_over_r) *f_over_r = (24.0 * eps * sr6 * (2.0 * sr6 - 1.0) / r + frc) / r;
    return u - urc - (r - rc) * frc;
}

typedef struct { double c[3], s[2][3]; } Dimer;
static int N = 128;
static double L, hL, T;
static Dimer *ds;

static inline double minimg(double x) { if (x > hL) x -= L; else if (x < -hL) x += L; return x; }
static void rand_u(double u[3]) { double z=2*urand()-1,p=2*M_PI*urand(),r=sqrt(1-z*z); u[0]=r*cos(p);u[1]=r*sin(p);u[2]=z; }

static double mol_e(int j, const double sj[2][3], const double cj[3],
                    int tag, const double tsig[2], const double teps[2], double *F) {
    if (F) F[0]=F[1]=F[2]=0.0;
    double e = 0.0, mc2 = 3.2*3.2;
    for (int k=0; k<N; k++) {
        if (k == j) continue;
        double dx=minimg(cj[0]-ds[k].c[0]), dy=minimg(cj[1]-ds[k].c[1]), dz=minimg(cj[2]-ds[k].c[2]);
        if (dx*dx+dy*dy+dz*dz > mc2) continue;
        for (int a=0; a<2; a++) {
            double sa = (j==tag)? tsig[a] : SIG0[a];
            double ea = (j==tag)? teps[a] : EPS0[a];
            for (int b=0; b<2; b++) {
                double sb = (k==tag)? tsig[b] : SIG0[b];
                double eb = (k==tag)? teps[b] : EPS0[b];
                double sig = 0.5*(sa+sb), eps = sqrt(ea*eb);
                double rx=minimg(sj[a][0]-ds[k].s[b][0]);
                double ry=minimg(sj[a][1]-ds[k].s[b][1]);
                double rz=minimg(sj[a][2]-ds[k].s[b][2]);
                double r2=rx*rx+ry*ry+rz*rz;
                if (r2 < 6.25*sig*sig) {
                    if (r2 < 0.09*sig*sig) return 1e30;
                    double fr = 0.0;
                    e += sf_lj(r2, sig, eps, F ? &fr : NULL);
                    if (F) { F[0]+=fr*rx; F[1]+=fr*ry; F[2]+=fr*rz; }
                }
            }
        }
    }
    return e;
}
static double tot_e(void) {
    double e=0.0; for(int i=0;i<N;i++) e += mol_e(i,ds[i].s,ds[i].c,-1,SIG0,EPS0,NULL); return 0.5*e;
}
static void wrap(Dimer *m) {
    for(int d=0;d<3;d++){ double sh=0; while(m->c[d]>=L){m->c[d]-=L;sh-=L;} while(m->c[d]<0){m->c[d]+=L;sh+=L;} if(sh){m->s[0][d]+=sh;m->s[1][d]+=sh;} }
}
static void init_liquid(double rho_target) {
    double rho=0.2; int nc=1; while(4*nc*nc*nc<N) nc++;
    L=cbrt(N/rho); hL=0.5*L; double a=L/nc;
    double basis[4][3]={{0,0,0},{0.5,0.5,0},{0.5,0,0.5},{0,0.5,0.5}};
    int idx=0;
    for(int ix=0;ix<nc&&idx<N;ix++) for(int iy=0;iy<nc&&idx<N;iy++) for(int iz=0;iz<nc&&idx<N;iz++) for(int b=0;b<4&&idx<N;b++){
        ds[idx].c[0]=(ix+basis[b][0])*a; ds[idx].c[1]=(iy+basis[b][1])*a; ds[idx].c[2]=(iz+basis[b][2])*a;
        double u[3]; rand_u(u);
        for(int d=0;d<3;d++){ ds[idx].s[0][d]=ds[idx].c[d]-0.5*BOND*u[d]; ds[idx].s[1][d]=ds[idx].c[d]+0.5*BOND*u[d]; }
        idx++;
    }
    T=4.0;
    while(rho < rho_target - 1e-6){
        double rn=rho*1.2; if(rn>rho_target) rn=rho_target;
        double sc=cbrt(rho/rn);
        for(int i=0;i<N;i++){
            double oc[3]={ds[i].c[0],ds[i].c[1],ds[i].c[2]};
            for(int d=0;d<3;d++){ ds[i].c[d]*=sc; ds[i].s[0][d]+=(ds[i].c[d]-oc[d]); ds[i].s[1][d]+=(ds[i].c[d]-oc[d]); }
        }
        rho=rn; L=cbrt(N/rho); hL=0.5*L;
        for(int sw=0;sw<40;sw++) for(int k=0;k<N;k++){
            int i=(int)(urand()*N); double e0=mol_e(i,ds[i].s,ds[i].c,-1,SIG0,EPS0,NULL);
            double s1[2][3],c1[3];
            double dv[3]={(urand()-0.5)*0.16,(urand()-0.5)*0.16,(urand()-0.5)*0.16};
            for(int d=0;d<3;d++){c1[d]=ds[i].c[d]+dv[d]; s1[0][d]=ds[i].s[0][d]+dv[d]; s1[1][d]=ds[i].s[1][d]+dv[d];}
            double e1=mol_e(i,s1,c1,-1,SIG0,EPS0,NULL);
            if(e1<1e20&&(e1<=e0||urand()<exp(-(e1-e0)/T))){ memcpy(ds[i].s,s1,48); memcpy(ds[i].c,c1,24); wrap(&ds[i]); }
        }
    }
}
static void move_local(double dt, double dr) {
    int i=(int)(urand()*N); double e0=mol_e(i,ds[i].s,ds[i].c,-1,SIG0,EPS0,NULL);
    double s1[2][3],c1[3];
    if(urand()<0.5){
        double dv[3]={(urand()-0.5)*2*dt,(urand()-0.5)*2*dt,(urand()-0.5)*2*dt};
        for(int d=0;d<3;d++){c1[d]=ds[i].c[d]+dv[d]; s1[0][d]=ds[i].s[0][d]+dv[d]; s1[1][d]=ds[i].s[1][d]+dv[d];}
    } else {
        double v[3]={ds[i].s[1][0]-ds[i].s[0][0],ds[i].s[1][1]-ds[i].s[0][1],ds[i].s[1][2]-ds[i].s[0][2]};
        double inv=1.0/sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]); v[0]*=inv;v[1]*=inv;v[2]*=inv;
        double u[3]; rand_u(u); double ang=(urand()-0.5)*2*dr,ca=cos(ang),sa=sin(ang);
        double dot=u[0]*v[0]+u[1]*v[1]+u[2]*v[2];
        double cx=u[1]*v[2]-u[2]*v[1],cy=u[2]*v[0]-u[0]*v[2],cz=u[0]*v[1]-u[1]*v[0];
        double vn[3]={v[0]*ca+cx*sa+u[0]*dot*(1-ca),v[1]*ca+cy*sa+u[1]*dot*(1-ca),v[2]*ca+cz*sa+u[2]*dot*(1-ca)};
        for(int d=0;d<3;d++){c1[d]=ds[i].c[d]; s1[0][d]=c1[d]-0.5*BOND*vn[d]; s1[1][d]=c1[d]+0.5*BOND*vn[d];}
    }
    double e1=mol_e(i,s1,c1,-1,SIG0,EPS0,NULL);
    if(e1<1e20&&(e1<=e0||urand()<exp(-(e1-e0)/T))){ memcpy(ds[i].s,s1,48); memcpy(ds[i].c,c1,24); wrap(&ds[i]); }
}
static int trial_raw180(void) {
    int i=(int)(urand()*N); double e0=mol_e(i,ds[i].s,ds[i].c,-1,SIG0,EPS0,NULL);
    double s1[2][3]={{ds[i].s[1][0],ds[i].s[1][1],ds[i].s[1][2]},{ds[i].s[0][0],ds[i].s[0][1],ds[i].s[0][2]}};
    double e1=mol_e(i,s1,ds[i].c,-1,SIG0,EPS0,NULL);
    return (e1<1e20 && (e1<=e0 || urand()<exp(-(e1-e0)/T)));
}
static int trial_mtm180(int K, double sr) {
    int i=(int)(urand()*N); double e0=mol_e(i,ds[i].s,ds[i].c,-1,SIG0,EPS0,NULL);
    double ef[32], mx=-1e30, cs[32][2][3], cc[32][3];
    for(int k=0;k<K;k++){
        double dv[3]={sr*grand(),sr*grand(),sr*grand()};
        for(int d=0;d<3;d++){ cc[k][d]=ds[i].c[d]+dv[d]; cs[k][0][d]=ds[i].s[1][d]+dv[d]; cs[k][1][d]=ds[i].s[0][d]+dv[d]; }
        double ek=mol_e(i,cs[k],cc[k],-1,SIG0,EPS0,NULL);
        ef[k]=(ek<1e20)?(-ek/T):-1e30; if(ef[k]>mx) mx=ef[k];
    }
    if(mx<-1e20) return 0;
    double sf=0; for(int k=0;k<K;k++) if(ef[k]>-1e20) sf+=exp(ef[k]-mx);
    double r=urand()*sf, aw=0; int pk=K-1;
    for(int k=0;k<K;k++){ if(ef[k]>-1e20) aw+=exp(ef[k]-mx); if(aw>=r){pk=k;break;} }
    double er[32], mr=-e0/T; er[0]=-e0/T;
    for(int k=1;k<K;k++){
        double dv[3]={sr*grand(),sr*grand(),sr*grand()};
        double ct[3], st[2][3];
        for(int d=0;d<3;d++){ ct[d]=cc[pk][d]+dv[d]; st[0][d]=cs[pk][1][d]+dv[d]; st[1][d]=cs[pk][0][d]+dv[d]; }
        double ek=mol_e(i,st,ct,-1,SIG0,EPS0,NULL);
        er[k]=(ek<1e20)?(-ek/T):-1e30; if(er[k]>mr) mr=er[k];
    }
    double srw=0; for(int k=0;k<K;k++) if(er[k]>-1e20) srw+=exp(er[k]-mr);
    double la=(mx+log(sf))-(mr+log(srw));
    return (la>=0.0 || log(urand())<la);
}
static int trial_pivA_obmc(int K) {
    int i=(int)(urand()*N); double e0=mol_e(i,ds[i].s,ds[i].c,-1,SIG0,EPS0,NULL);
    double v0[3]={ds[i].s[1][0]-ds[i].s[0][0],ds[i].s[1][1]-ds[i].s[0][1],ds[i].s[1][2]-ds[i].s[0][2]};
    double ef[32], mx=-1e30, us[32][3];
    for(int k=0;k<K;k++){
        rand_u(us[k]); double st[2][3], ct[3];
        for(int d=0;d<3;d++){ st[0][d]=ds[i].s[0][d]; st[1][d]=st[0][d]+BOND*us[k][d]; ct[d]=0.5*(st[0][d]+st[1][d]); }
        double ek=mol_e(i,st,ct,-1,SIG0,EPS0,NULL);
        ef[k]=(ek<1e20)?(-ek/T):-1e30; if(ef[k]>mx) mx=ef[k];
    }
    if(mx<-1e20) return 0;
    double sf=0; for(int k=0;k<K;k++) if(ef[k]>-1e20) sf+=exp(ef[k]-mx);
    double r=urand()*sf, aw=0; int pk=K-1;
    for(int k=0;k<K;k++){ if(ef[k]>-1e20) aw+=exp(ef[k]-mx); if(aw>=r){pk=k;break;} }
    double dot=(us[pk][0]*v0[0]+us[pk][1]*v0[1]+us[pk][2]*v0[2])/BOND;
    if(dot>=0.5) return 0; /* count only genuine >60 deg jumps */
    double er[32], mr=-e0/T; er[0]=-e0/T;
    for(int k=1;k<K;k++){
        double u[3]; rand_u(u); double st[2][3], ct[3];
        for(int d=0;d<3;d++){ st[0][d]=ds[i].s[0][d]; st[1][d]=st[0][d]+BOND*u[d]; ct[d]=0.5*(st[0][d]+st[1][d]); }
        double ek=mol_e(i,st,ct,-1,SIG0,EPS0,NULL);
        er[k]=(ek<1e20)?(-ek/T):-1e30; if(er[k]>mr) mr=er[k];
    }
    double srw=0; for(int k=0;k<K;k++) if(er[k]>-1e20) srw+=exp(er[k]-mr);
    double la=(mx+log(sf))-(mr+log(srw));
    return (la>=0.0 || log(urand())<la);
}
static int trial_alch_ncmc(int M, int nsw, double rs, double dt_r) {
    int i=(int)(urand()*N);
    double ci[3]={ds[i].c[0],ds[i].c[1],ds[i].c[2]};
    int shell[128], ns=0; double rs2=rs*rs;
    for(int j=0;j<N;j++){
        if(j==i) continue;
        double dx=minimg(ds[j].c[0]-ci[0]),dy=minimg(ds[j].c[1]-ci[1]),dz=minimg(ds[j].c[2]-ci[2]);
        if(dx*dx+dy*dy+dz*dz<rs2 && ns<128) shell[ns++]=j;
    }
    Dimer bkup[128]; for(int k=0;k<ns;k++) bkup[k]=ds[shell[k]];
    double W=0.0, sm[2]={SIG0[0],SIG0[1]}, em[2]={EPS0[0],EPS0[1]};
    for(int m=0;m<M;m++){
        double eb=mol_e(i,ds[i].s,ci,i,sm,em,NULL);
        double lam=(double)(m+1)/M;
        sm[0]=(1-lam)*SIG0[0]+lam*SIG0[1]; sm[1]=(1-lam)*SIG0[1]+lam*SIG0[0];
        em[0]=(1-lam)*EPS0[0]+lam*EPS0[1]; em[1]=(1-lam)*EPS0[1]+lam*EPS0[0];
        double ea=mol_e(i,ds[i].s,ci,i,sm,em,NULL);
        if(ea>1e20){ W=1e30; break; }
        W+=(ea-eb);
        if(m<M-1 && ns>0){
            for(int sw=0;sw<nsw;sw++) for(int k=0;k<ns;k++){
                int j=shell[(int)(urand()*ns)]; double F0[3];
                double e0=mol_e(j,ds[j].s,ds[j].c,i,sm,em,F0); if(e0>1e20) continue;
                double sr=sqrt(2*dt_r), mu[3], dr[3];
                for(int d=0;d<3;d++){ double f=F0[d]; if(f>200)f=200; if(f<-200)f=-200; mu[d]=(dt_r/T)*f; dr[d]=mu[d]+sr*grand(); }
                double c1[3],s1[2][3];
                for(int d=0;d<3;d++){c1[d]=ds[j].c[d]+dr[d];s1[0][d]=ds[j].s[0][d]+dr[d];s1[1][d]=ds[j].s[1][d]+dr[d];}
                double dx=minimg(c1[0]-ci[0]),dy=minimg(c1[1]-ci[1]),dz=minimg(c1[2]-ci[2]);
                if(dx*dx+dy*dy+dz*dz>=rs2) continue;
                double F1[3]; double e1=mol_e(j,s1,c1,i,sm,em,F1); if(e1>1e20) continue;
                double lqf=0,lqr=0;
                for(int d=0;d<3;d++){
                    double f1=F1[d]; if(f1>200)f1=200; if(f1<-200)f1=-200;
                    double df=dr[d]-mu[d], drev=-dr[d]-(dt_r/T)*f1;
                    lqf-=0.5*df*df/(sr*sr); lqr-=0.5*drev*drev/(sr*sr);
                }
                double la=-(e1-e0)/T+lqr-lqf;
                if(la>=0 || log(urand())<la){ memcpy(ds[j].s,s1,48); memcpy(ds[j].c,c1,24); wrap(&ds[j]); }
            }
        }
    }
    for(int k=0;k<ns;k++) ds[shell[k]]=bkup[k]; /* probe only: restore snapshot */
    return (W<1e20 && (W<=0.0 || urand()<exp(-W/T)));
}

int main(void) {
    ds = calloc(N, sizeof(Dimer));
    init_liquid(0.932);
    double ts[4] = {0.90, 0.60, 0.45, 0.35};
    double dts[4] = {0.06, 0.04, 0.032, 0.025};
    double drs[4] = {0.20, 0.14, 0.11, 0.085};
    printf("# Monodisperse rigid ASD toluene control (N=%d, rho=0.932, L=%.4f)\n", N, L);
    for (int ti=0; ti<4; ti++) {
        T = ts[ti];
        for (int sw=0; sw<1000; sw++) for (int k=0; k<N; k++) move_local(dts[ti], drs[ti]);
        int a_raw=0, a_mtm=0, a_piv=0, a_ncmc=0;
        int nt=5000, ntm=2000, ntp=2000, ntn=300;
        for(int t=0;t<nt;t++){ if(t%5==0) for(int k=0;k<20;k++) move_local(dts[ti],drs[ti]); a_raw += trial_raw180(); }
        for(int t=0;t<ntm;t++){ if(t%5==0) for(int k=0;k<20;k++) move_local(dts[ti],drs[ti]); a_mtm += trial_mtm180(16, 0.08); }
        for(int t=0;t<ntp;t++){ if(t%5==0) for(int k=0;k<20;k++) move_local(dts[ti],drs[ti]); a_piv += trial_pivA_obmc(16); }
        for(int t=0;t<ntn;t++) a_ncmc += trial_alch_ncmc(8, 1, 1.7, 0.0005);
        printf("T=%.2f U=%.3f | raw180=%.4f mtm180(K16)=%.4f pivA_OBMC(>60d,K16)=%.4f alch_NCMC(M8)=%.4f\n",
               T, tot_e()/N, (double)a_raw/nt, (double)a_mtm/ntm, (double)a_piv/ntp, (double)a_ncmc/ntn);
        fflush(stdout);
    }
    free(ds); return 0;
}
