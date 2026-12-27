// Extra precision in the final change of basis for the untrusted search.
// Compile with same flags and libquadmath as tables.cpp, using this file only.
#include "tables.cpp"

extern "C" void update(int n,int k,int stride,const double*h,const double*l,
    const double*wh,const double*wl,int mode,double*output,long double *z){
    vector<D> accum((k+3)/4);
    for(int j=0;j<n;j++){
        fill(accum.begin(),accum.end(),D());
        for(int i=0;i<k;i++){
            D a(_mm256_set1_pd(h[j*k+i]),_mm256_set1_pd(l[j*k+i]));
            for(int p=0;p<k;p+=4) {
                D w(_mm256_loadu_pd(wh+i*stride+p),_mm256_loadu_pd(wl+i*stride+p));
                accum[p/4]=accum[p/4]+a*w;
            }
        }
        for(int p=0;p<k;p++){
            if(mode){
                output[j*k+p]=accum[p/4].h[p%4];
                output[(j+n)*k+p]=accum[p/4].l[p%4];
            }
            else z[j*k+p]=(long double)accum[p/4].h[p%4]+accum[p/4].l[p%4];
        }
    }
}
