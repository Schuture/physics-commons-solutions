// Complex source S(K, l+i h) of the signed Gaussian integral in subsets.cpp.
#include <quadmath.h>
using R=__float128;
constexpr int N=44;
struct Mat{ R a[N][N],u[N],v[N]; };
struct C{ R x,y; };

C tree(int n,const Mat& in){
    if(!n) return {1,0};
    int j=n-1,i=n-2;
    const auto &A=in.a;
    R det=A[i][i]*A[j][j]-A[j][i]*A[j][i];
    R aa=A[j][j]/det, ab=-A[j][i]/det, bb=A[i][i]/det;
    R e=aa*in.u[i]+ab*in.u[j], f=ab*in.u[i]+bb*in.u[j];
    R g=aa*in.v[i]+ab*in.v[j], h=ab*in.v[i]+bb*in.v[j];
    R mag=expq((in.u[i]*e+in.u[j]*f-in.v[i]*g-in.v[j]*h)/2)/sqrtq(det);
    R angle=in.v[i]*e+in.v[j]*f;
    Mat nt;
    for(int a=0;a<i;a++){
        R p=-aa*A[i][a]-ab*A[j][a], q=-ab*A[i][a]-bb*A[j][a];
        nt.u[a]=in.u[a]+p*in.u[i]+q*in.u[j];
        nt.v[a]=in.v[a]+p*in.v[i]+q*in.v[j];
        for(int b=0;b<=a;b++) nt.a[a][b]=A[a][b]+p*A[i][b]+q*A[j][b];
    }
    C s=tree(i,nt),t=tree(i,in);
    R r=mag*cosq(angle),w=mag*sinq(angle);
    return {r*s.x-w*s.y-t.x,w*s.x+r*s.y-t.y};
}

extern "C" int characteristic(int n, const double*K,const double*u,const double*v,double*out){
    if(n%2 || n<0 || n>N) return -1;
    Mat in;
    for(int i=0;i<n;i++){
        in.u[i]=u[i]; in.v[i]=v[i];
        for(int j=0;j<=i;j++) in.a[i][j]=K[i*n+j];
    }
    C c=tree(n,in);
    out[0]=double(c.x); out[1]=double(c.y);
    return 0;
}
