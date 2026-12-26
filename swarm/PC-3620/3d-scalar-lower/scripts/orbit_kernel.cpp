// Accelerated application of the inverse of the nodal derivative to
// a batch of vectors, or of its transpose to potential gradients.
// Optional, only for the floating point phase search. See fast_orbit.py.
#include <vector>
#include <cmath>
#include <algorithm>

extern "C" void inverse_product(int batch, int n, int trans,
                               const double* m, const double* g,
                               const double* in, const double* x,
                               double* out) {
  std::vector<double> h(n),w(n),l(n),c(n),a(n);
  for(int j=0;j<n;++j) h[j]=0.25*g[j]*g[j];
  for(int b=0;b<batch;++b,in+=n,x+=n,out+=n) {
    for(int i=0;i<n;++i) {
      // i=k diagonal factors are 1. The two products stay of order one.
      const double t=x[i], u=m[i];
      double F=1., P=1.;
      for(int j=0;j<n;++j) {
        if(j==i) continue;
        const double d=t-m[j], v=t-x[j];
        F*=(d*d-h[j])/(v*v);
        P*=(u-x[j])/(u-m[j]);
      }
      c[i]=std::sqrt(t*F);
      l[i]=P;
    }
    if(!trans) {
      for(int i=0;i<n;++i) w[i]=l[i]*in[i]*(x[i]-m[i]);
      for(int i=0;i<n;++i) {
        double sum=l[i]*in[i];
        const double t=x[i];
        for(int j=0;j<n;++j) {
          if(j!=i) sum+=w[j]/(t-m[j]);
        }
        out[i]=sum*c[i];
      }
    } else {
      for(int i=0;i<n;++i) w[i]=c[i]*in[i];
      for(int i=0;i<n;++i) {
        double sum=0.;
        const double t=m[i];
        for(int j=0;j<n;++j) {
          if(j!=i) sum+=w[j]/(x[j]-t);
        }
        out[i]=l[i]*(w[i]+(x[i]-m[i])*sum);
      }
    }
  }
}
