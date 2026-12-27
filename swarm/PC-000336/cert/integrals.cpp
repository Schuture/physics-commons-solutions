#include <cmath>
#include <cassert>
#include <cfloat>
#include <limits>
#include <cfenv>
#include <algorithm>
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && DBL_MANT_DIG==53 && FLT_EVAL_METHOD==0);
#if defined(__FAST_MATH__) || defined(NDEBUG)
#error unsafe compilation
#endif
constexpr double tau=6.283185307179586476925286766559;
static inline double co(double x,const double *c){
    double z=x*x;
    assert(abs(x)<3.2);
    double t=c[18];
    for(int j=17;j>=0;--j)t=c[j]+t*z;
    return t;
}
static inline double dielectric(double x,double y,double z,const double *c,const double *b){
    const double v=181./512.*(co(x+y+z,c)-co(x+y-z,c)-co(x-y+z,c)-co(-x+y+z,c));
    const double u=(1+v)*.5;
    assert(0<=u && u<=1);
    double pw[12];pw[0]=1;
    for(int i=1;i<=11;++i)pw[i]=pw[i-1]*(1-u);
    double uu=u;
    for(int i=2;i<=21;++i)uu*=u;
    double sum=0;
    for(int i=0;i<12;++i){
        sum+=b[i]*uu*pw[11-i];uu*=u;
    }
    return 1+5*sum;
}
static inline double poly2(double x,double y,double z,const int *p,const double *coeff){
    double X[5]={1,x,x*x,x*x*x,(x*x)*(x*x)};
    double Y[5]={1,y,y*y,y*y*y,(y*y)*(y*y)};
    double Z[5]={1,z,z*z,z*z*z,(z*z)*(z*z)};
    double a=0,b=0,c=0;
    for(int j=0;j<22;++j){
        double t=X[p[3*j]]*Y[p[3*j+1]]*Z[p[3*j+2]];
        a+=coeff[3*j]*t;b+=coeff[3*j+1]*t;c+=coeff[3*j+2]*t;
    }
    return a*a+b*b+c*c;
}
extern "C" void integrate(int nr,int n,const double *R,const double *a,const double *b,
                          const int *p,const double *coeff,const double *cosine,
                          const double *binom,double *out){
    assert(fegetround()==FE_TONEAREST);
    double low=10,high=0;
    double S0=0,S1=0;
    for(int h=0;h<2;++h)for(int j=0;j<nr;++j){
        const double t=(1-R[3*j])/2;
        const double r=h?1-.35*t:.65*t;
        const double w=R[3*j+2]*(h?.35:.65)*.5*r*r;
        const double z1=(1-r)*(1+r),z2=z1*z1;
        const double P=z2*z2;
        double s=1+r;
        const double Q=h?(.35*.35*.35)*(1-r)*(s*s)*(s*s)/(10+t*(-15+6*t)):P;
        double m0=0,m1=0;
        for(int i=0;i<n;++i){
            const double u=r*a[3*i],v=r*a[3*i+1];
            double f0=0,f1=0;
            for(int k=0;k<n;++k){
                const double x=v*b[2*k],y=v*b[2*k+1];
                const double ep=dielectric(tau*.32*x,tau*.28*y,tau*.24*u,cosine,binom);
                low=min(low,ep);high=max(high,ep);
                double r0=ep*poly2(x,y,u,p,coeff);
                f0+=r0;f1+=ep*r0;
            }
            m0+=a[3*i+2]*f0;
            m1+=a[3*i+2]*f1;
        }
        S0+=w*P*m0;S1+=w*Q*m1;
    }
    out[0]=S0*.021504*tau/n;out[1]=S1*.021504*tau/n;
    out[2]=low;out[3]=high;
}
