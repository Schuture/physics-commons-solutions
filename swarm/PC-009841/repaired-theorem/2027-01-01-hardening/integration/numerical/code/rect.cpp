// Deterministic small-size rectangular-harmonic contraction. All matrices
// are real in quadrature order (Re_1:Re_h, Im_1:Im_h). See rect.py for the
// generating determinant. The exponential operation is the subset loop.
#include <cmath>
#include <algorithm>
#include <vector>
#include <cstdint>

namespace {
using std::vector;
template<class T> T choose(int n, int k) {
    if (!k) return 1;
    if (n < k || k < 0) return 0;
    T y=1;
    for(int i=0;i<k;++i) y *= T(n-i)/(i+1);
    return y;
}

template<class T>
void matadd(int n,int cols,int inner,const T * __restrict__ a,const T * __restrict__ b,T * __restrict__ dest) {
    for(int i=0; i<n; ++i)
        for(int j=0; j<inner; ++j){
            const T y=a[i*inner+j];
            for(int k=0;k<cols;++k) dest[i*cols+k] += y*b[j*cols+k];
        }
}

// l is the number contracted independently on either side. b is half
// the sum of the two residual numbers. Dimensions of E are denoted B.
template<class T>
struct Contract {
    int h,B,N,d,p,L; // max photon total N, half degree d, real residual rank p
    vector<T> Q, a1,a2, F, logF, X, R, Y, Z, A, U, Ut, work, total;
    vector<int> index;
    Contract(int h_, int B_, int N_, int d_, int p_, const double *e)
        : h(h_),B(B_),N(N_),d(d_),p(p_),L(N+1),Q(L),a1(L*p),a2(L*p*p),
          F(L*L),logF(L*L),X(L*L*4*h*h),R(L*L*p*p),Y(L*L*p*p),
          Z(4*h*h),A(4*h*h),U(2*h*p),Ut(2*h*p),work(2*h*p),
          total((d+1)*L*L),index(2*h) {
        // Q=det(I-z Z_res)^(-1/2). Nonzero eigenvalues occur in +/- pairs.
        // a1 and a2 are Q times one or two retained covariance eigenvalues.
        vector<T> trace(L,0);
        for(int i=0;i<p;++i) {
            T x=1;
            for(int l=1;l<L;++l) { x*=e[i]; trace[l]+=x; }
        }
        Q[0]=1;
        for(int l=0;l<L;++l){
            if(l && l%2==0)
                for(int j=2;j<=l;j+=2) Q[l]+=trace[j]*Q[l-j]/(2*l);
            for(int i=0;i<p;++i)
                a1[l*p+i]=e[i]*(Q[l]+(l?a1[(l-1)*p+i]:0));
            for(int i=0;i<p;++i)for(int j=0;j<p;++j)
                a2[(l*p+i)*p+j]=e[i]*(a1[l*p+j]+(l?a2[((l-1)*p+i)*p+j]:0));
        }
    }

    void subset(std::uint64_t mask,const double *C,const double *M,const double *V) {
        int t=0;
        for(int i=0;i<h;++i) if(mask>>i & 1) index[t++]=i;
        for(int i=0;i<t;++i) index[i+t]=index[i]+h;
        const int s=2*t, stride=s*s, pp=p*p;
        for(int i=0;i<s;++i) {
            for(int j=0;j<s;++j) {
                A[i*s+j]=C[index[i]*2*h+index[j]];
                Z[i*s+j]=M[index[i]*2*h+index[j]];
            }
            for(int j=0;j<p;++j)
                Ut[j*s+i]=U[i*p+j]=V[index[i]*p+j];
        }
        const T sign=(h-t)%2?-1:1;
        // X=(I-w C-t Z)^(-1), R=U^T X U, log F and F=det(X)^(1/2).
        // The second index v counts t, the first u counts w.
        for(int u=0;u<=N;++u) for(int v=0;v<=N-u;++v) {
            const int j=u*L+v;
            T *x=X.data()+stride*j;
            std::fill_n(x,stride,0);
            if(!j) for(int i=0;i<s;++i)x[i*s+i]=1;
            if(u) matadd(s,s,s,A.data(),x-stride*L,x);
            if(v) matadd(s,s,s,Z.data(),x-stride,x);
            if(v%2==0) {
                T tr=0;
                for(int i=0;i<s;++i) tr+=x[i*s+i];
                logF[j]=tr/2; // (u+v)*coefficient in log F, unused at 0
                T f=0;
                for(int i=0;i<=u;++i)
                    for(int k=(i?0:2);k<=v;k+=2)
                        f+=logF[i*L+k]*F[j-i*L-k];
                F[j]=j?f/(u+v):1;
            } else F[j]=0;
            if(!p || !d || u+v>=N) continue;
            T *r=R.data()+j*pp;
            std::fill_n(work.data(),s*p,0);
            matadd(s,p,s,x,U.data(),work.data());
            std::fill_n(r,pp,0);
            matadd(p,p,s,Ut.data(),work.data(),r);
            // Y=F R. The f convolution only uses even t orders.
            T *y=Y.data()+j*pp;
            std::fill_n(y,pp,0);
            for(int i=0;i<=u;++i) for(int k=0;k<=v;k+=2) {
                const T f=F[i*L+k];
                const T *r0=r-pp*(i*L+k);
                for(int z=0;z<pp;++z)y[z]+=f*r0[z];
            }
        }
        for(int n=h+(h&1);n<=N;n+=2) for(int l=0;l<=n;++l){
            // n-l = number of exterior lines in the measurement generating
            // function. C_{l,a} is stored at [a,n,l].
            const int j=l*L+n-l;
            total[n*L+l]+=sign*Q[l]*F[j];
            if(!d || !p || n==l)continue;
            const T *y=Y.data()+(j-1)*pp;
            T t1=0;
            for(int i=0;i<p;++i)t1+=a1[l*p+i]*y[i*p+i];
            total[(L+n)*L+l]+=sign*t1/2;
            if(d<2 || n-l<2)continue;
            const T *z2=a2.data()+l*pp;
            T t2=0;
            for(int u=0;u<=l;++u) for(int v=0;v<=n-l-2;++v) {
                const T* left=Y.data()+pp*(u*L+v);
                const T* right=R.data()+pp*(j-2-u*L-v);
                // The trace-squared term and the single 2-cycle term.
                for(int i=0;i<p;++i) {
                    T x=0;
                    for(int k=0;k<p;++k)
                        x+=z2[i*p+k]*(left[i*p+i]*right[k*p+k]+2*left[i*p+k]*right[k*p+i]);
                    t2+=x;
                }
            }
            total[(2*L+n)*L+l]+=sign*t2/8;
        }
    }

    void finish(double *out) {
        std::fill_n(out,L*(d+1),0.);
        for(int n=h+(h&1);n<=N;n+=2) {
            T sums[3]={0,0,0};
            for(int b=0;b<=n;++b){
                T H[3]={0,0,0};
                for(int j=0;j<=std::min(b,d);++j){
                    const int l=b-j;
                    T c=total[(j*L+n)*L+l];
                    for(int i=0;i<j;++i)
                        c-=H[i]*choose<T>(b-i,l)*choose<T>(B+b+i-1,l);
                    // B=0 has no positive residual numbers.
                    H[j]=b && !B ? 0 : c/choose<T>(B+b+j-1,l);
                    sums[j]+=H[j];
                }
            }
            T cumul=0;
            for(int j=0;j<=d;++j) {
                cumul+=sums[j];
                out[L*j+n]=double(cumul);
            }
        }
    }
};

template<class T> void run(int h,int B,int N,int d,int p,const double* e,
                           const double *C,const double *M,const double *V,double *out) {
    Contract<T> x(h,B,N,d,p,e);
    for(std::uint64_t mask=1;mask<(std::uint64_t(1)<<h);++mask)
        x.subset(mask,C,M,V);
    x.finish(out);
}
} // anonymous namespace

extern "C" int rectangle(int h,int B,int N,int d,int p,int extended,
                          const double* e,const double *C,const double *M,
                          const double *V,double *out) {
    try {
        if(extended)run<long double>(h,B,N,d,p,e,C,M,V,out);
        else run<double>(h,B,N,d,p,e,C,M,V,out);
        return 0;
    } catch(...) { return 1; }
}

