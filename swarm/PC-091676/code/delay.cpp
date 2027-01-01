// Real spectral parameter only. Propagate the first unit input together
// with its derivative in u. No adaptive channel choices or scattering data.
#include <algorithm>
#include <complex>
#include <cmath>
#include <vector>
using cd = std::complex<double>;
struct Kick{
    double a,b,c;
    Kick(cd p){
        double r=std::abs(p);
        double s=r>0 ? std::sin(r)/r : 1.;
        a=std::cos(r);b=s*p.real();c=s*p.imag();
    }
    inline void apply(double& x,double& y,double& z,double& w) const {
        double r=a*x+b*z-c*w,i=a*y+b*w+c*z;
        z=a*z-b*x-c*y;w=a*w-b*y+c*x;
        x=r;y=i;
    }
};
inline void rot(double a,double b,double& x,double& y,double& z,double& w){
    double r=a*x+b*y,s=a*z-b*w;
    y=a*y-b*x;w=a*w+b*z;x=r;z=s;
}
inline void free_step(double a,double b,double h,double& x,double& y,double& z,double& w,
                      double& X,double& Y,double& Z,double& W) {
    X+=h*y;Y-=h*x;Z-=h*w;W+=h*z;
    rot(a,b,x,y,z,w);rot(a,b,X,Y,Z,W);
}
extern "C" void delay(int m,const cd* q,double dx,int n,const double* freq,double* out,double *amp_err){
    constexpr double w1=1.351207191959657634;
    constexpr double w0=1-2*w1;
    const double half=w1*dx,jump=(w1+w0)*dx;
    // Kicks are independent of the real probe.
    std::vector<Kick> kicks;
    kicks.reserve(3*(m-1)/2);
    for(int j=0;j+2<m;j+=2){
        cd mid=q[j+1],offset=(q[j+2]-q[j])*(.5*(w1-1));
        cd avg=mid+(.5*(w1-1)*(w1-1))*(q[j]+q[j+2]-2.*mid);
        kicks.emplace_back((2*dx*w1)*(avg+offset));
        kicks.emplace_back((2*dx*w0)*mid);
        kicks.emplace_back((2*dx*w1)*(avg-offset));
    }
    constexpr int size=128;
    for(int l=0;l<n;l+=size){
        int k=std::min(n-l,size);
        alignas(64) double x[size],y[size],z[size],w[size],X[size],Y[size],Z[size],W[size];
        alignas(64) double a[size],b[size],c[size],d[size],e[size],f[size];
        for(int j=0;j<k;j++){
            double u=freq[l+j];
            a[j]=std::cos(u*jump);b[j]=std::sin(u*jump);
            c[j]=std::cos(2*u*half);d[j]=std::sin(2*u*half);
            e[j]=std::cos(u*half);f[j]=std::sin(u*half);
            x[j]=1.;y[j]=z[j]=w[j]=X[j]=Y[j]=Z[j]=W[j]=0.;
            free_step(e[j],f[j],half,x[j],y[j],z[j],w[j],X[j],Y[j],Z[j],W[j]);
        }
        for(int i=0;i<(m-1)/2;i++){
            const Kick &K=kicks[3*i],&J=kicks[3*i+1],&H=kicks[3*i+2];
            bool last=(i==(m-1)/2-1);
            double h=last ? half : 2*half;
            const double *aa=last ? e : c,*bb=last ? f : d;
            #pragma omp simd
            for(int j=0;j<k;j++){
                double p=x[j],r=y[j],s=z[j],t=w[j],P=X[j],R=Y[j],S=Z[j],T=W[j];
                K.apply(p,r,s,t);K.apply(P,R,S,T);
                free_step(a[j],b[j],jump,p,r,s,t,P,R,S,T);
                J.apply(p,r,s,t);J.apply(P,R,S,T);
                free_step(a[j],b[j],jump,p,r,s,t,P,R,S,T);
                H.apply(p,r,s,t);H.apply(P,R,S,T);
                free_step(aa[j],bb[j],h,p,r,s,t,P,R,S,T);
                x[j]=p;y[j]=r;z[j]=s;w[j]=t;X[j]=P;Y[j]=R;Z[j]=S;W[j]=T;
            }
        }
        for(int j=0;j<k;j++){
            double a0=x[j]*x[j]+y[j]*y[j]+z[j]*z[j]+w[j]*w[j];
            double b0=X[j]*X[j]+Y[j]*Y[j]+Z[j]*Z[j]+W[j]*W[j];
            out[l+j]=dx*(m-1)-std::sqrt(b0/a0);
            amp_err[l+j]=a0-1;
        }
    }
}

