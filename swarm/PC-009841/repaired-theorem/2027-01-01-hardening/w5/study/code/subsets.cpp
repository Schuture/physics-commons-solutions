// Alternating Gaussian integrals in 2h real variables.  No optical library.
// S(K,l)=sum_{J subset of sites} (-1)^(h-|J|) det(K_J)^(-1/2)
//                                    exp(l_J^T K_J^{-1} l_J /2).
// Differentiate w.r.t. the linear source to recover first and second moments.
// Work in binary128 AFTER reading the small real precision matrix from Python.
#include <quadmath.h>
#include <cstddef>
using R=__float128;
constexpr int N=44;
struct Mat { R a[N][N]; R v[N]; };
struct Mom { R sum,abs_sum; Mat m; };

template<bool moments, bool zero>
void tree(int n,const Mat& in, Mom& x) {
    if(!n){ x.sum=x.abs_sum=1; return; }
    int k=n-2, j=k+1;
    const auto& A=in.a;
    R det=A[k][k]*A[j][j]-A[j][k]*A[j][k];
    R aa=A[j][j]/det, ab=-A[j][k]/det, bb=A[k][k]/det;
    R e0=aa*in.v[k]+ab*in.v[j], e1=ab*in.v[k]+bb*in.v[j];
    R gain=1/sqrtq(det);
    if(!zero) gain*=expq((in.v[k]*e0+in.v[j]*e1)/2);
    // Marginalizing the last mode. Its conditional mean is e+B times
    // the earlier coordinates, with the affine convention e+B*x.
    Mat nxt;
    R b0[N], b1[N];
    for(int r=0;r<k;r++){
        b0[r]=-aa*A[k][r]-ab*A[j][r];
        b1[r]=-ab*A[k][r]-bb*A[j][r];
        nxt.v[r]=in.v[r]+b0[r]*in.v[k]+b1[r]*in.v[j];
        for(int l=0;l<=r;l++) nxt.a[r][l]=A[r][l]+b0[r]*A[k][l]+b1[r]*A[j][l];
    }
    Mom y;
    tree<moments,zero>(k,nxt,y);  // continuous term
    tree<moments,zero>(k,in,x);   // zero atom
    x.sum=gain*y.sum-x.sum;
    x.abs_sum=gain*y.abs_sum+x.abs_sum;
    if(moments){
        R v0=e0*y.sum,v1=e1*y.sum;
        for(int r=0;r<k;r++){
            v0+=b0[r]*y.m.v[r];
            v1+=b1[r]*y.m.v[r];
            R t0=e0*y.m.v[r],t1=e1*y.m.v[r];
            for(int l=0;l<k;l++){
                R u=r>=l?y.m.a[r][l]:y.m.a[l][r];
                t0+=b0[l]*u; t1+=b1[l]*u;
            }
            x.m.a[k][r]=gain*t0; x.m.a[j][r]=gain*t1;
        }
        x.m.v[k]=gain*v0; x.m.v[j]=gain*v1;
        R s00=gain*(aa*y.sum+e0*v0),s01=gain*(ab*y.sum+e0*v1),s11=gain*(bb*y.sum+e1*v1);
        for(int r=0;r<k;r++){
            s00+=b0[r]*x.m.a[k][r];
            s01+=b0[r]*x.m.a[j][r];
            s11+=b1[r]*x.m.a[j][r];
            x.m.v[r]=gain*y.m.v[r]-x.m.v[r];
            for(int l=0;l<=r;l++) x.m.a[r][l]=gain*y.m.a[r][l]-x.m.a[r][l];
        }
        x.m.a[k][k]=s00; x.m.a[j][k]=s01; x.m.a[j][j]=s11;
    }
}
extern "C" int eval_subsets(int n, const double *K, const double *src, int moments, double *out){
    if(n%2 || n<0 || n>N) return -1;
    Mat in;
    Mom m;
    bool zero=true;
    for(int r=0;r<n;r++){
        in.v[r]=src[r]; if(src[r]) zero=false;
        for(int l=0;l<=r;l++) in.a[r][l]=K[n*r+l];
    }
    if(moments) tree<true,false>(n,in,m);
    else if(zero) tree<false,true>(n,in,m);
    else tree<false,false>(n,in,m);
    out[0]=double(m.sum); out[1]=double(m.abs_sum);
    if(moments)for(int r=0;r<n;r++){
        out[2+r]=double(m.m.v[r]/m.sum);
        for(int l=0;l<=r;l++) out[2+n+n*r+l]=out[2+n+n*l+r]=double(m.m.a[r][l]/m.sum);
    }
    return 0;
}
