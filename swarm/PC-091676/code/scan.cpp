// Reads -log|a| at each successive right end in one pass.
// The same fourth-order spatial transfer as scatter() in field.cpp.
#include "field.cpp"
extern "C" void scan(int m,const cd *q,double dx,int n,const cd *z,int stride,double *out){
    constexpr double w1=1.351207191959657634;
    constexpr double w0=1-2*w1;
    const double step=2*dx,jump=(w1+w0)*step*.5;
    vector<double> buf(13*n);
    double *a=buf.data(),*b=a+n,*c=b+n,*d=c+n,*e=d+n,*f=e+n,*g=f+n,*h=g+n;
    double *ar=h+n,*ai=ar+n,*br=ai+n,*bi=br+n,*l=bi+n;
    for(int j=0;j<n;j++){
        cd p=std::exp(cd(0,-jump)*z[j]),r=std::exp(cd(0,-step*w1)*z[j]);
        a[j]=p.real();b[j]=p.imag();c[j]=(1./p).real();d[j]=(1./p).imag();
        e[j]=r.real();f[j]=r.imag();g[j]=(1./r).real();h[j]=(1./r).imag();
        ar[j]=1.;
    }
    for(int i=0;i+2<m;i+=2){
        cd mid=q[i+1],offset=(q[i+2]-q[i])*(.5*(w1-1));
        cd avg=mid+(.5*square(w1-1))*(q[i]+q[i+2]-2.*mid);
        Kick K1((step*w1)*(avg+offset)),K2((step*w0)*mid),K3((step*w1)*(avg-offset));
        #pragma omp simd
        for(int j=0;j<n;j++){
            double u=ar[j],v=ai[j],w=br[j],t=bi[j];
            K1(u,v,w,t);
            diag(a[j],b[j],c[j],d[j],u,v,w,t);
            K2(u,v,w,t);
            diag(a[j],b[j],c[j],d[j],u,v,w,t);
            K3(u,v,w,t);
            diag(e[j],f[j],g[j],h[j],u,v,w,t);
            ar[j]=u;ai[j]=v;br[j]=w;bi[j]=t;
        }
        if((i&255)==254){
            for(int j=0;j<n;j++){
                double nn=std::sqrt(ar[j]*ar[j]+ai[j]*ai[j]+br[j]*br[j]+bi[j]*bi[j]);
                l[j]+=std::log(nn);
                double scale=1./nn;
                ar[j]*=scale;ai[j]*=scale;br[j]*=scale;bi[j]*=scale;
            }
        }

        if((i+2)%stride==0){
            double *dst=out+((i+2)/stride-1)*n;
            for(int j=0;j<n;j++)
                dst[j]=(i+2)*dx*z[j].imag()-l[j]-.5*std::log(ar[j]*ar[j]+ai[j]*ai[j]);
        }
    }
}
