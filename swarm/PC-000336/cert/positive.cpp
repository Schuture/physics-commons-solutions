// Small trusted part of the continuum gap calculation. C++17, IEEE binary64.
// See certificate.md for the bounds on roundoff. No BLAS in the tests.
#include <cmath>
#include <cfenv>
#include <cfloat>
#include <algorithm>
#include <vector>
#include <limits>
#include <cstdint>
#include <cassert>
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && DBL_MANT_DIG==53 && FLT_EVAL_METHOD==0);
#ifdef __FAST_MATH__
#error fast math invalid
#endif
#ifdef NDEBUG
#error keep assertions on
#endif
static constexpr double margin = 0x1p-15;
static inline double dot(const double *a, const double *b) {
    return (a[0]*b[0]+a[1]*b[1])+a[2]*b[2];
}
// Right-looking Cholesky, upper triangle only.
// If successful the computed A is >= -2^-16 I.
static bool positive(int d,double *A){
    for(int k=0;k<d;++k) {
        double *a=A+k*d;
        if(!(a[k]>0x1p-50 && a[k]<1024.0))return false;
        a[k]=sqrt(a[k]);
        for(int j=k+1;j<d;++j) a[j]/=a[k];
        for(int i=k+1;i<d;++i) {
            double v=a[i],*b=A+i*d;
            for(int j=i;j<d;++j) b[j]-=v*a[j];
        }
    }
    for(int j=0;j<d;++j) {
        double ss=0;
        for(int i=0;i<=j;++i) ss+=A[i*d+j]*A[i*d+j];
        if(!(ss<900.0))return false;
    }
    return true;
}
// (q x)^T(p x)=(q.p)I-p q^T
static void build(int n, const double *m,const double *g,const double *k,
                  double *A,const double *V,double threshold,bool lower){
    const int d=3*n;
    vector<double> q(d);
    for(int i=0;i<d;++i) {
        q[i]=m[i]+k[i%3];
        assert(abs(q[i])<=12);
    }
    for(int i=0;i<n;++i) {
        const double *p=&q[3*i];
        bool div=(dot(m+3*i,m+3*i)>0);
        for(int j=0;j<n;++j) {
            const double *r=&q[3*j];
            double s=dot(p,r),gij=g[i*n+j];
            for(int a=0;a<3;++a)for(int b=0;b<3;++b){
                const int row=3*i+a,col=3*j+b;
                double z=gij*((a==b?s:0.)-r[a]*p[b]);
                if(i==j && div) z+=p[a]*p[b];
                if(lower) z+=dot(V+row*3,V+col*3);
                if(row==col) z-=threshold;
                A[row*d+col]=z;
            }
        }
    }
}
// Lower: K + VV' - (w^2 + variance allowance + margin)I.
// Upper: V' ((w^2 - margin)I - K) V.
extern "C" int prove(int n, const double *m, const double *g,
                      const double *vertices,const double *V,
                      double target,int lower){
    assert(fegetround()==FE_TONEAREST);
    int d=3*n;
    assert(n>0 && d<=2048 && target>0 && target<=2);
    for(int i=0;i<n*n;++i) assert(abs(g[i])<=2.);
    for(int t=0;t<3;++t){
        double ss=0;
        for(int i=0;i<d;++i) ss+=V[3*i+t]*V[3*i+t];
        if(!(ss<1.5))return 0;
    }
    vector<double> A(d*d);
    double threshold=target+(lower?margin:-margin);
    for(int j=0;j<4;++j){
        build(n,m,g,vertices+3*j,A.data(),V,threshold,lower);
        if(lower) {
            if(!positive(d,A.data()))return 0;
        } else {
            double T[9]={};
            for(int i=0;i<d;++i){
                double z[3]={};
                for(int k=0;k<d;++k) {
                    double a=A[i*d+k];
                    for(int t=0;t<3;++t) z[t]-=a*V[k*3+t];
                }
                for(int s=0;s<3;++s)for(int t=s;t<3;++t)
                    T[3*s+t]+=V[3*i+s]*z[t];
            }
            // Require V'V >= 1/2 I via row diagonal dominance.
            // Error is < 2^-30 per entry.
            for(int s=0;s<3;++s){
                double u=0;
                for(int t=0;t<3;++t){
                    double z=0;
                    for(int i=0;i<d;++i) z+=V[3*i+s]*V[3*i+t];
                    u+=(s==t?z:-abs(z));
                }
                if(!(u>.75))return 0;
            }
            if(!positive(3,T))return 0;
        }
    }
    return 1;
}
extern "C" void build_guess(int n, const double *m,const double *g,
                            const double *k, double *A){
    build(n,m,g,k,A,nullptr,0,false);
}
