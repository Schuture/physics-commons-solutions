/*
 * slncmc_compare.c — Reproducible comparison of raw KNSF-MC (M=1) vs
 * straight-line-morph fixed-shell MALA NCMC (SL-NCMC, M=4,8,16) for the
 * +-121.000299 deg apex-cycling flip on canonical rigid LW-OTP (N=108, rho=0.3212).
 *
 * Build & run:
 *   gcc -O3 -march=native slncmc_compare.c -lm -o slncmc_compare
 *   ./slncmc_compare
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

static uint64_t rng_state = 1123581321345589ULL;
static inline uint64_t xorshift64(void) {
    uint64_t x = rng_state; x ^= x>>12; x ^= x<<25; x ^= x>>27; rng_state=x; return x*2685821657736338717ULL;
}
static inline double urand(void) { return (xorshift64()>>11)*(1.0/9007199254740992.0); }
static inline double grand(void) {
    double u1=urand(); if(u1<1e-15) u1=1e-15; return sqrt(-2.0*log(u1))*cos(2.0*M_PI*urand());
}

#define RC 2.5
#define RC2 6.25
#define RS 2.3
#define RS2 5.29
#define MCUT 3.85
#define MCUT2 (MCUT*MCUT)
static double S_ALPHA, S_BETA, S_GAMMA;

static inline double pair_u(double r2) {
    double ir2=1.0/r2, ir6=ir2*ir2*ir2, raw=ir6*(ir6-1.0);
    if(r2<=RS2) return 4.0*(raw-S_GAMMA);
    double x=sqrt(r2)-RS, x3=x*x*x;
    return 4.0*(raw-(x3*(S_ALPHA+S_BETA*x)+S_GAMMA));
}
static inline double pair_uf(double r2, double *f_over_r) {
    double ir2=1.0/r2, ir6=ir2*ir2*ir2, raw=ir6*(ir6-1.0);
    if(r2<=RS2){ *f_over_r=24.0*ir2*ir6*(2.0*ir6-1.0); return 4.0*(raw-S_GAMMA); }
    double r=sqrt(r2), x=r-RS, x2=x*x, x3=x2*x;
    double S=x3*(S_ALPHA+S_BETA*x)+S_GAMMA, Sp=x2*(3.0*S_ALPHA+4.0*S_BETA*x);
    *f_over_r = -4.0*(-6.0*ir6*(2.0*ir6-1.0)/r - Sp)/r;
    return 4.0*(raw-S);
}

static inline void qnorm(double q[4]){ double inv=1.0/sqrt(q[0]*q[0]+q[1]*q[1]+q[2]*q[2]+q[3]*q[3]); q[0]*=inv;q[1]*=inv;q[2]*=inv;q[3]*=inv; }
static inline void qmul(const double a[4],const double b[4],double o[4]){
    o[0]=a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3]; o[1]=a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2];
    o[2]=a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1]; o[3]=a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0];
}
static inline void q_from_aa(const double u[3],double ang,double q[4]){ double h=0.5*ang,s=sin(h); q[0]=cos(h);q[1]=u[0]*s;q[2]=u[1]*s;q[3]=u[2]*s; }
static inline void q_to_R(const double q[4],double R[3][3]){
    double w=q[0],x=q[1],y=q[2],z=q[3];
    R[0][0]=1-2*(y*y+z*z); R[0][1]=2*(x*y-w*z); R[0][2]=2*(x*z+w*y);
    R[1][0]=2*(x*y+w*z); R[1][1]=1-2*(x*x+z*z); R[1][2]=2*(y*z-w*x);
    R[2][0]=2*(x*z-w*y); R[2][1]=2*(y*z+w*x); R[2][2]=1-2*(x*x+y*y);
}
static double body0[3][3], Q_121[2][4];
static inline void compute_sites(const double c[3],const double q[4],double s[3][3]){
    double R[3][3]; q_to_R(q,R);
    for(int a=0;a<3;a++){ double bx=body0[a][0],by=body0[a][1]; s[a][0]=c[0]+R[0][0]*bx+R[0][1]*by; s[a][1]=c[1]+R[1][0]*bx+R[1][1]*by; s[a][2]=c[2]+R[2][0]*bx+R[2][1]*by; }
}
typedef struct { double c[3], q[4], s[3][3]; } Mol;
static int N = 108;
static double L, hL, T;
static Mol *mols;
static inline double minimg(double x){ if(x>hL) x-=L; else if(x<-hL) x+=L; return x; }
static inline void wrap(Mol *m){ for(int d=0;d<3;d++){ double sh=0; while(m->c[d]>=L){m->c[d]-=L;sh-=L;} while(m->c[d]<0){m->c[d]+=L;sh+=L;} if(sh){m->s[0][d]+=sh;m->s[1][d]+=sh;m->s[2][d]+=sh;} } }
static inline void rand_u(double u[3]){ double z=2*urand()-1,p=2*M_PI*urand(),r=sqrt(1-z*z); u[0]=r*cos(p);u[1]=r*sin(p);u[2]=z; }
static inline void rand_quat(double q[4]){ double u1=urand(),u2=2*M_PI*urand(),u3=2*M_PI*urand(); q[0]=sqrt(u1)*cos(u3);q[1]=sqrt(1-u1)*sin(u2);q[2]=sqrt(1-u1)*cos(u2);q[3]=sqrt(u1)*sin(u3);qnorm(q); }

static double mol_ef(int j, const double sj[3][3], const double cj[3], double *F) {
    if(F) F[0]=F[1]=F[2]=0.0;
    double e=0.0;
    for(int k=0;k<N;k++){
        if(k==j) continue;
        double dx=minimg(cj[0]-mols[k].c[0]); if(dx>MCUT||dx<-MCUT) continue;
        double dy=minimg(cj[1]-mols[k].c[1]); if(dy>MCUT||dy<-MCUT) continue;
        double dz=minimg(cj[2]-mols[k].c[2]); if(dx*dx+dy*dy+dz*dz>MCUT2) continue;
        for(int a=0;a<3;a++){
            double ax=sj[a][0],ay=sj[a][1],az=sj[a][2];
            for(int b=0;b<3;b++){
                double rx=minimg(ax-mols[k].s[b][0]); if(rx>=RC||rx<=-RC) continue;
                double ry=minimg(ay-mols[k].s[b][1]); if(ry>=RC||ry<=-RC) continue;
                double rz=minimg(az-mols[k].s[b][2]); double r2=rx*rx+ry*ry+rz*rz;
                if(r2<RC2){ if(r2<0.04) return 1e30; double fr=0; e+=F?pair_uf(r2,&fr):pair_u(r2); if(F){F[0]+=fr*rx;F[1]+=fr*ry;F[2]+=fr*rz;} }
            }
        }
    }
    return e;
}
static void move_local(double dt, double dr){
    int i=(int)(urand()*N); double e0=mol_ef(i,mols[i].s,mols[i].c,NULL);
    double c1[3],q1[4],s1[3][3];
    if(urand()<0.5){ double dv[3]={(urand()-0.5)*2*dt,(urand()-0.5)*2*dt,(urand()-0.5)*2*dt}; for(int d=0;d<3;d++) c1[d]=mols[i].c[d]+dv[d]; memcpy(q1,mols[i].q,32); for(int a=0;a<3;a++) for(int d=0;d<3;d++) s1[a][d]=mols[i].s[a][d]+dv[d]; }
    else { double u[3]; rand_u(u); double dq[4]; q_from_aa(u,(urand()-0.5)*2*dr,dq); qmul(dq,mols[i].q,q1); qnorm(q1); memcpy(c1,mols[i].c,24); compute_sites(c1,q1,s1); }
    double e1=mol_ef(i,s1,c1,NULL);
    if(e1<1e20&&(e1<=e0||urand()<exp(-(e1-e0)/T))){ memcpy(mols[i].c,c1,24);memcpy(mols[i].q,q1,32);memcpy(mols[i].s,s1,72);wrap(&mols[i]); }
}
static int trial_slncmc(int M, int nsw, double rs, double dt_r) {
    int i=(int)(urand()*N);
    double ci[3]={mols[i].c[0],mols[i].c[1],mols[i].c[2]};
    double sA[3][3]; memcpy(sA,mols[i].s,72);
    int w=(urand()<0.5)?0:1;
    double qB[4], sB_raw[3][3]; qmul(mols[i].q, Q_121[w], qB); qnorm(qB); compute_sites(ci, qB, sB_raw);
    if (M == 1) {
        double e0=mol_ef(i,sA,ci,NULL), e1=mol_ef(i,sB_raw,ci,NULL);
        return (e1<1e20 && (e1<=e0 || urand()<exp(-(e1-e0)/T)));
    }
    /* Nearest-site pairing for straight-line morph */
    double sB[3][3]; int used[3]={0,0,0};
    for(int a=0;a<3;a++){ int best=0; double bd=1e30; for(int k=0;k<3;k++) if(!used[k]){ double d2=pow(sB_raw[k][0]-sA[a][0],2)+pow(sB_raw[k][1]-sA[a][1],2)+pow(sB_raw[k][2]-sA[a][2],2); if(d2<bd){bd=d2;best=k;} } used[best]=1; memcpy(sB[a],sB_raw[best],24); }
    int shell[128], ns=0; double rs2=rs*rs;
    for(int j=0;j<N;j++){ if(j==i) continue; double dx=minimg(mols[j].c[0]-ci[0]),dy=minimg(mols[j].c[1]-ci[1]),dz=minimg(mols[j].c[2]-ci[2]); if(dx*dx+dy*dy+dz*dz<rs2&&ns<128) shell[ns++]=j; }
    Mol bkup[128]; for(int k=0;k<ns;k++) bkup[k]=mols[shell[k]];
    double W=0.0;
    for(int m=0;m<M;m++){
        double eb=mol_ef(i,mols[i].s,ci,NULL);
        double lam=(double)(m+1)/M; double sn[3][3];
        for(int a=0;a<3;a++) for(int d=0;d<3;d++) sn[a][d]=(1-lam)*sA[a][d]+lam*sB[a][d];
        double ea=mol_ef(i,sn,ci,NULL);
        if(ea>1e20){ W=1e30; break; }
        W+=(ea-eb); memcpy(mols[i].s,sn,72);
        if(m<M-1 && ns>0){
            for(int sw=0;sw<nsw;sw++) for(int k=0;k<ns;k++){
                int j=shell[(int)(urand()*ns)]; double F0[3];
                double e0=mol_ef(j,mols[j].s,mols[j].c,F0); if(e0>1e20) continue;
                double sr=sqrt(2*dt_r), mu[3], dr[3];
                for(int d=0;d<3;d++){ double f=F0[d]; if(f>200)f=200; if(f<-200)f=-200; mu[d]=(dt_r/T)*f; dr[d]=mu[d]+sr*grand(); }
                double c1[3],s1[3][3];
                for(int d=0;d<3;d++) c1[d]=mols[j].c[d]+dr[d];
                double dx=minimg(c1[0]-ci[0]),dy=minimg(c1[1]-ci[1]),dz=minimg(c1[2]-ci[2]);
                if(dx*dx+dy*dy+dz*dz>=rs2) continue;
                for(int a=0;a<3;a++) for(int d=0;d<3;d++) s1[a][d]=mols[j].s[a][d]+dr[d];
                double F1[3]; double e1=mol_ef(j,s1,c1,F1); if(e1>1e20) continue;
                double lqf=0,lqr=0;
                for(int d=0;d<3;d++){ double f1=F1[d]; if(f1>200)f1=200; if(f1<-200)f1=-200; double df=dr[d]-mu[d], drev=-dr[d]-(dt_r/T)*f1; lqf-=0.5*df*df/(sr*sr); lqr-=0.5*drev*drev/(sr*sr); }
                double la=-(e1-e0)/T+lqr-lqf;
                if(la>=0||log(urand())<la){ memcpy(mols[j].c,c1,24); memcpy(mols[j].s,s1,72); wrap(&mols[j]); }
            }
        }
    }
    memcpy(mols[i].s, sA, 72);
    for(int k=0;k<ns;k++) mols[shell[k]]=bkup[k];
    return (W<1e20 && (W<=0.0 || urand()<exp(-W/T)));
}
int main(void){
    double rc=RC,rs=RS,h=rc-rs;
    double f=pow(rc,-12)-pow(rc,-6), fp=-12*pow(rc,-13)+6*pow(rc,-7), fpp=156*pow(rc,-14)-42*pow(rc,-8);
    S_BETA=(fpp-2*fp/h)/(4*h*h); S_ALPHA=(fp/(h*h)-4*S_BETA*h)/3; S_GAMMA=f-S_ALPHA*h*h*h-S_BETA*h*h*h*h;
    double th=37.5*M_PI/180.0;
    double raw[3][3]={{cos(th),0,0},{0,sin(th),0},{0,-sin(th),0}};
    double cx=(raw[0][0]+raw[1][0]+raw[2][0])/3.0;
    for(int a=0;a<3;a++){ body0[a][0]=raw[a][0]-cx; body0[a][1]=raw[a][1]; body0[a][2]=0; }
    int perm[3]={2,0,1}; double num=0,den=0;
    for(int a=0;a<3;a++){ num+=body0[a][0]*body0[perm[a]][1]-body0[a][1]*body0[perm[a]][0]; den+=body0[a][0]*body0[perm[a]][0]+body0[a][1]*body0[perm[a]][1]; }
    double alpha=atan2(num,den), ez[3]={0,0,1};
    q_from_aa(ez, alpha, Q_121[0]); q_from_aa(ez, -alpha, Q_121[1]);

    mols=calloc(N,sizeof(Mol));
    double rho=0.08; int nc=1; while(4*nc*nc*nc<N) nc++; L=cbrt(N/rho); hL=0.5*L; double a=L/nc;
    double basis[4][3]={{0,0,0},{0.5,0.5,0},{0.5,0,0.5},{0,0.5,0.5}}; int idx=0;
    for(int ix=0;ix<nc&&idx<N;ix++) for(int iy=0;iy<nc&&idx<N;iy++) for(int iz=0;iz<nc&&idx<N;iz++) for(int b=0;b<4&&idx<N;b++){
        mols[idx].c[0]=(ix+basis[b][0])*a; mols[idx].c[1]=(iy+basis[b][1])*a; mols[idx].c[2]=(iz+basis[b][2])*a;
        rand_quat(mols[idx].q); compute_sites(mols[idx].c,mols[idx].q,mols[idx].s); idx++;
    }
    T=5.0;
    while(rho<0.3212-1e-6){ double rn=rho*1.18; if(rn>0.3212)rn=0.3212; double sc=cbrt(rho/rn); for(int i=0;i<N;i++){for(int d=0;d<3;d++)mols[i].c[d]*=sc; compute_sites(mols[i].c,mols[i].q,mols[i].s);} rho=rn; L=cbrt(N/rho); hL=0.5*L; for(int sw=0;sw<40;sw++) for(int k=0;k<N;k++) move_local(0.12,0.40); }
    double ts[3]={0.70, 0.50, 0.42};
    for(int ti=0;ti<3;ti++){
        T=ts[ti];
        for(int sw=0;sw<2000;sw++) for(int k=0;k<N;k++) move_local(0.05,0.16);
        printf("=== T=%.2f ===\n", T);
        int Ms[4]={1,4,8,16}, nsws[4]={0,1,1,1}, nts[4]={4000,400,250,150};
        double rss[4]={1.9,1.9,1.9,2.0}, dts[4]={0.0005,0.0008,0.0008,0.0006};
        for(int ci=0;ci<4;ci++){
            int acc=0; clock_t t0=clock();
            for(int t=0;t<nts[ci];t++){ if(ci==0 && t%5==0) for(int k=0;k<10;k++) move_local(0.05,0.16); acc+=trial_slncmc(Ms[ci],nsws[ci],rss[ci],dts[ci]); }
            double sec=(double)(clock()-t0)/CLOCKS_PER_SEC;
            printf("  M=%2d nsw=%d rs=%.1f | acc=%.4f cost=%.3f ms/trial eff=%.2f acc/s\n",
                   Ms[ci], nsws[ci], rss[ci], (double)acc/nts[ci], 1000.0*sec/nts[ci], acc/sec);
        }
    }
    free(mols); return 0;
}
