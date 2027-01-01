// Independent periodic Fourier time stepper. No spectral or soliton input.
#include <cmath>
#include <complex>
#include <vector>
#include <algorithm>
using cd=std::complex<double>;
// Only the small FFTW3 C interface needed here. Link to installed libfftw3.so.3.
extern "C" {
    struct fftw_plan_s;
    using fftw_plan=fftw_plan_s*;
    fftw_plan fftw_plan_dft_1d(int,cd*,cd*,int,unsigned);
    void fftw_destroy_plan(fftw_plan);
    void fftw_execute(const fftw_plan);
}
static void kick(int n,cd *q,double dt){
    double *a=reinterpret_cast<double*>(q);
    for(int j=0;j<2*n;j+=2){
        double u=a[j],v=a[j+1];
        double t=2*dt*(u*u+v*v),s,c;
        if(std::abs(t)<.07){
            double h=t*t;
            c=1+h*(-.5+h*(1./24+h*(-1./720+h*(1./40320-h/3628800))));
            s=t+t*h*(-1./6+h*(1./120+h*(-1./5040+h*(1./362880-h/39916800))));
        }else {s=std::sin(t);c=std::cos(t);}
        a[j]=u*c-v*s;a[j+1]=u*s+v*c;
    }
}
// Yoshida triple-jump for order 4, or Strang for order 2.
extern "C" int evolve(int n,cd *q,double dx,double time,int steps,int order){
    auto fwd=fftw_plan_dft_1d(n,q,q,-1,64);
    auto inv=fftw_plan_dft_1d(n,q,q,1,64);
    if(!(fwd&&inv))return 1;
    double dt=time/steps, w1=order==2?1:1.351207191959657634,w0=1-2*w1;
    std::vector<cd> e(n),h(n);
    for(int j=0;j<n;j++){
        double k=2*M_PI*std::min(j,n-j)/(n*dx);
        e[j]=std::exp(cd(0.,-w1*k*k*dt))/double(n);
        h[j]=std::exp(cd(0.,-w0*k*k*dt))/double(n);
    }
    auto drift=[&](const cd*r){
        fftw_execute(fwd);
        for(int j=0;j<n;j++)q[j]*=r[j];
        fftw_execute(inv);
    };
    kick(n,q,.5*w1*dt);
    for(int i=0;i<steps;i++){
        drift(e.data());
        if(order==4){
            kick(n,q,.5*(w1+w0)*dt);
            drift(h.data());
            kick(n,q,.5*(w1+w0)*dt);
            drift(e.data());
        }
        kick(n,q,i==steps-1?.5*w1*dt:w1*dt);
    }
    fftw_destroy_plan(fwd);
    fftw_destroy_plan(inv);
    return 0;
}
