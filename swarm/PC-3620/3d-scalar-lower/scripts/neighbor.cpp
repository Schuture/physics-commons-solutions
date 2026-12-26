// Local factors and sums for an approximate Newton step, used only to search
// for designs. The final verification uses rational error bounds elsewhere.
#include <cmath>
#include <algorithm>
extern "C" void factors(int b,int n,int r,const double *mid,const double *h,
                        const double *x,double *C,double *P) {
  for(int a=0;a<b;a++,x+=n,C+=n,P+=n) {
    for(int i=0;i<n;i++) {
      const double u=mid[i], t=x[i];
      double p=1., c=1.;
      for(int j=std::max(0,i-r);j<std::min(n,i+r+1);j++) {
        if (j!=i) {
          double y=t-mid[j],w=t-x[j];
          p*=(u-x[j])/(u-mid[j]);
          c*=(y*y-h[j])/(w*w);
        }
      }
      P[i]=p;
      C[i]=std::sqrt(t*c);
    }
  }
}
extern "C" void localsum(int b,int n,int r,int trans,const double *mid,
                         const double *x,const double *w,double *y) {
  for(int a=0;a<b;a++,x+=n,w+=n,y+=n) {
    for(int i=0;i<n;i++) {
      double s=0.;
      if(trans) {
        for(int j=std::max(0,i-r);j<std::min(n,i+r+1);j++){
          if(j!=i)s+=w[j]/(x[j]-mid[i]);
        }
      } else {
        for(int j=std::max(0,i-r);j<std::min(n,i+r+1);j++){
          if(j!=i)s+=w[j]/(x[i]-mid[j]);
        }
      }
      y[i]+=s;
    }
  }
}
