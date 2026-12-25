#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
static uint64_t s[4] = {98765, 43210, 11111, 22222};
static inline uint64_t rotl(uint64_t x, int k){return (x<<k)|(x>>(64-k));}
static inline uint64_t ru64(void){
    uint64_t r = rotl(s[1]*5,7)*9, t = s[1]<<17;
    s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=rotl(s[3],45); return r;
}
static inline double runi(void){return (ru64()>>11)*(1.0/9007199254740992.0);}
int main(int argc, char **argv){
    double m = atof(argv[1]); int T = atoi(argv[2]); int L = atoi(argv[3]); int N = atoi(argv[4]);
    double f = 0.5*(1.0 - m);
    uint8_t *a = (uint8_t*)malloc(L);
    double sQ=0, sQ2=0, sQ3=0, sQ4=0, sX2=0;
    double bQ[40]={0}, bQ2[40]={0}; int bc[40]={0};
    int B=40, bsz=N/B;
    for(int tr=0; tr<N; tr++){
        int b=tr/bsz; if(b>=B) b=B-1;
        int r0 = 0;
        for(int i=0;i<L/2;i++) a[i] = (runi() >= f);
        for(int i=L/2;i<L;i++){ a[i] = (runi() < f); r0 += a[i]; }
        for(int step=0; step<T; step++){
            for(int o=0;o<4;o++){
                for(int i=o; i<L-3; i+=4){
                    if(a[i]==a[i+3] && a[i+1]!=a[i+2]){ uint8_t tmp=a[i+1]; a[i+1]=a[i+2]; a[i+2]=tmp; }
                }
            }
        }
        int r1 = 0; for(int i=L/2;i<L;i++) r1 += a[i];
        double Q = r1 - r0;
        double cs=0, best=-1e9; int bpos=0;
        for(int i=0;i<L;i++){ cs += a[i]-0.5; if(cs>best){best=cs; bpos=i+1;} }
        double X = bpos - L/2;
        sQ+=Q; sQ2+=Q*Q; sQ3+=Q*Q*Q; sQ4+=Q*Q*Q*Q; sX2+=X*X;
        bQ[b]+=Q; bQ2[b]+=Q*Q; bc[b]++;
    }
    double mQ=sQ/N, vQ=sQ2/N-mQ*mQ, D_X=sX2/N/(2.0*T), chi=1.0-m*m;
    double lead_mQ = (M_PI/2.0 - 1.0)*mQ*mQ;
    double D_mQ = M_PI*mQ*mQ/(m*m*T);
    double sub_mQ = 0.5*chi*sqrt(D_mQ*T/M_PI);
    double mu3 = sQ3/N - 3*mQ*sQ2/N + 2*mQ*mQ*mQ;
    double skQ = mu3/pow(vQ,1.5);
    double sv=0, mv=0;
    for(int b=0;b<B;b++){ double bm=bQ[b]/bc[b]; mv+=bQ2[b]/bc[b]-bm*bm; } mv/=B;
    for(int b=0;b<B;b++){ double bm=bQ[b]/bc[b], bv=bQ2[b]/bc[b]-bm*bm; sv+=(bv-mv)*(bv-mv); }
    sv = sqrt(sv/(B*(B-1)));
    /* Analytic GHD D_DW at Delta=inf for v1=1 (automaton has v_1 = 2 sites/step? check D_mQ vs 2/(1+2cosh(2h))!) */
    double h = atanh(m);
    double D_ghd_v1 = 2.0/(1.0 + 2.0*cosh(2.0*h));
    printf("m=%.2f T=%4d L=%4d N=%d | D_X=%.4f D_mQ=%.4f D_ghd=%.4f | mQ=%.3f vQ=%.3f+/-%.3f | lead=%.3f sub=%.3f lead+sub=%.3f | (vQ-lead)/sub=%.3f | skQ=%.4f\n",
           m, T, L, N, D_X, D_mQ, D_ghd_v1, mQ, vQ, sv, lead_mQ, sub_mQ, lead_mQ+sub_mQ, (vQ-lead_mQ)/sub_mQ, skQ);
    free(a);
    return 0;
}
