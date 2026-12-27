// Host single-defect lower test. Only the *proposal* solve calls LAPACK.
// Source, action on every returned vector, and one-sided bounds checked here.
#include <cmath>
#include <algorithm>
#include <vector>
#include <cassert>
#include <cfloat>
#include <limits>
#include <cstdint>
#include <cstdio>
#include <cfenv>
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && DBL_MANT_DIG==53 && FLT_EVAL_METHOD==0);
#if defined(__FAST_MATH__) || defined(NDEBUG)
#error unsafe compilation options
#endif
extern "C" void dsysv_(const char*, const int*,const int*,double*,const int*,
                       int*,double*,const int*,double*,const int*,int*);
constexpr double tau=6.283185307179586476925286766559;
constexpr int M=24;
const int perm[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
constexpr double rad[3]={.32,.28,.24};
constexpr double vol=.021504;
constexpr double f2=23409./62500.;
static void source(const int *m,const double *q,const double *table,const int *powers,
                   const double *coeff,double *D){
    // q = m+k. For each permutation compute the even total-degree polynomial
    // once in each of the four componentwise parity classes.
    int ch[3];
    for(int i=0;i<3;++i){
        int e=m[(i+1)%3]+m[(i+2)%3];
        assert(e%2==0);
        ch[i]=(e%4!=0?-1:1);
    }
    for(int r=0;r<6;++r){
        double Z[3][5],s0=0;
        for(int i=0;i<3;++i){
            double z=tau*rad[i]*q[perm[r][i]];
            Z[i][0]=1.; Z[i][1]=z; Z[i][2]=z*z;
            Z[i][3]=Z[i][2]*z; Z[i][4]=Z[i][2]*Z[i][2];
            s0+=z*z;
        }
        assert(s0>=0. && s0<160.);
        int cent=(int)s0;
        double x=s0-cent,J[5];
        for(int i=0;i<5;++i){
            const double *c=table+50*cent+10*i;
            double a=c[9];
            for(int k=8;k>=0;--k)a=a*x+c[k];
            J[i]=a;
        }
        double W[4][3]={};
        for(int t=0;t<30;++t){
            int a=powers[3*t],b=powers[3*t+1],c=powers[3*t+2];
            double w= Z[0][a]*Z[1][b]*Z[2][c];
            double J0=t==0?J[0]:t==1?J[1]:t<8?-J[2]:t==8?J[2]:t<15?J[3]:J[4];
            int group=(a%2)+2*(b%2); // 0=000,1=101,2=011,3=110
            for(int i=0;i<3;++i) W[group][i]+=(w*J0)*coeff[t*3+i];
        }
        for(int fl=-1;fl<3;++fl){
            // signs for: no reflection, reflection of first, second or third axis
            double b[3];
            int chi=(fl<0?1:ch[perm[r][fl]]);
            for(int i=0;i<3;++i){
                double h=W[0][i]+((fl==0||fl==2)?-W[1][i]:W[1][i]);
                h+=((fl==1||fl==2)?-W[2][i]:W[2][i]);
                h+=((fl==0||fl==1)?-W[3][i]:W[3][i]);
                b[perm[r][i]]=chi*(fl==i?-1.:1.)*h*vol;
            }
            for(int i=0;i<3;++i){
                int a=(i+1)%3,c=(i+2)%3;
                D[i*M+4*r+fl+1]=q[a]*b[c]-q[c]*b[a];
            }
        }
    }
}
// Trial generation only
static void propose(int n,const double *G,const double *q,const double *d,double *Z,
                    double *A,double *work,int lw,int *pivot) {
    const int L=3*n;
    for(int i=0;i<n;++i){
        const double *p=q+3*i;
        for(int j=0;j<=i;++j){
            const double *r=q+3*j;
            double s=p[0]*r[0]+p[1]*r[1]+p[2]*r[2];
            double b=G[i*n+j];
            for(int a=0;a<3;++a)for(int h=0;h<3;++h){
                double t=b*((a==h?s:0.)-p[h]*r[a]);
                if(i==j){
                    if(i)t+=p[a]*p[h];
                    if(a==h)t-=f2;
                }
                A[3*i+a+(3*j+h)*L]=t;
            }
        }
    }
    for(int r=0;r<M;++r)for(int i=0;i<L;++i)Z[r*L+i]=d[i*M+r];
    int info=-1;
    dsysv_("L",&L,&M,A,&L,pivot,Z,&L,work,&lw,&info);
    assert(info==0);
}
// Actual test, no BLAS
static void action(int n,const double *G,const double *q,const double *Z,
                   double *tmp,double *result){
    const int L=3*n;
    for(int i=0;i<L;++i){
        int j=(i/3)*3+(i+1)%3;
        int k=(i/3)*3+(i+2)%3;
        for(int a=0;a<M;++a)
            tmp[i*M+a]=q[j]*Z[a*L+k]-q[k]*Z[a*L+j];
    }
    for(int i=0;i<n;++i){
        double t[3*M]={};
        for(int j=0;j<n;++j){
            double b=G[i*n+j];
            const double *v=tmp+3*j*M;
            for(int l=0;l<3*M;++l)t[l]+=b*v[l];
        }
        const double *p=q+3*i;
        for(int a=0;a<M;++a){
            const double *z=Z+a*L+3*i;
            double dot=(i?p[0]*z[0]+p[1]*z[1]+p[2]*z[2]:0.);
            for(int l=0;l<3;++l){
                int j=(l+1)%3,k=(l+2)%3;
                double val=p[k]*t[j*M+a]-p[j]*t[k*M+a];
                result[(3*i+l)*M+a]=val+p[l]*dot-f2*z[l];
            }
        }
    }
}
extern "C" int validate(int n,const int *m,const double *G,const double *table,
                    const int *powers,const double *coeff,int P,int rows,const int *abc,
                    double *stats){
    assert(fegetround()==FE_TONEAREST);
    assert(n>=100 && n<=160 && P>=2 && P<=512);
    const int L=3*n,lw=256*L;
    vector<double> A(L*L),Z(L*M),tmp(L*M),R(L*M),data(L*M),work(lw),q(L);
    vector<int> pivot(L);
    __int128 sum=0;
    for(int h=0;h<rows;++h){
        const int *k=abc+4*h;
        for(int i=0;i<L;++i)q[i]=double(m[i]*(2*P)+k[i%3])/(2*P);
        for(int i=0;i<n;++i)
            source(m+3*i,q.data()+3*i,table,powers,coeff,data.data()+3*i*M);
        propose(n,G,q.data(),data.data(),Z.data(),A.data(),work.data(),lw,pivot.data());
        assert(fegetround()==FE_TONEAREST);
        action(n,G,q.data(),Z.data(),tmp.data(),R.data());
        for(int a=0;a<M;++a){
            double z2=0,d2=0,e2=0,b=0;
            for(int i=0;i<L;++i){
                double x=data[i*M+a],y=Z[a*L+i],e=R[i*M+a]-x;
                z2+=y*y;d2+=x*x;e2+=e*e;b+=x*y;
            }
            if(!(z2<400. && d2<400. && e2<1e-14 && abs(b)<400.)) {
                fprintf(stderr,"check failed %d %d %.15g %.15g %.15g %.15g\n",h,a,z2,d2,e2,b);
                return 0;
            }
            stats[1]=max(stats[1],z2);
            stats[2]=max(stats[2],d2);
            stats[3]=max(stats[3],e2);
            stats[4]=max(stats[4],abs(b));
            long long units=(long long)floor(ldexp(b,24))-512; // 2^-15 outward
            sum+=units*k[3];
        }
        if(h%20000==19999){
            fprintf(stdout,"phase rows %d of %d\n",h+1,rows);fflush(stdout);
        }
    }
    assert(sum>-(__int128(1)<<53) && sum<(__int128(1)<<53));
    stats[0]=(double)(long long)sum;
    return 1;
}
