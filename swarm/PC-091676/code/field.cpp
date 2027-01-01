// Pointwise direct NLS synthesis. Compile with the accompanying Makefile.
// The signs choose a numerically convenient exact rational representation,
// never a DOS estimate. The direct scattering routine accepts only field samples.
#include <algorithm>
#include <cmath>
#include <complex>
#include <numeric>
#include <vector>
#include <cstdint>
#include <limits>
#include <quadmath.h>
using std::vector;
using cd=std::complex<double>;
using LD=long double;

struct Entry {
    double d;
    int i;
    bool operator<(const Entry &x) const {return d>x.d;}
};
template <typename T> struct Pair {T a,b;};
template <typename T> struct Vec {T a,b,c,d;};
template <typename T> inline T square(T a){return a*a;}
template <typename T> Pair<T> beta(T x,T y,T X,T Y) {
    // (z - Z)/(z - conj Z)
    T dx=x-X, sy=y+Y, d=dx*dx+sy*sy;
    return {T(1)-2*Y*sy/d,-2*Y*dx/d};
}
template <typename T> inline T myexp(T x){return std::exp(x);}
template <> inline __float128 myexp(__float128 x){return expq(x);}
template <typename T> inline T mysin(T x){return std::sin(x);}
template <> inline __float128 mysin(__float128 x){return sinq(x);}
template <typename T> inline T mycos(T x){return std::cos(x);}
template <> inline __float128 mycos(__float128 x){return cosq(x);}

struct Sweep {
    int n;
    LD t;
    const cd *z,*zet;
    vector<int> s;
    vector<double> logG,argB,eta,intercept,mm;
    vector<LD> constphase,loga,phase;
    vector<Entry> active;
    vector<Pair<double>> bmat;
    vector<Vec<double>> vv;
    vector<LD> llogG,largB;
    int maxk=0;
    long long sumk=0,flips=0;
    Sweep(int n, const cd *z, const cd *zet, const double *y, double t, int prec)
      : n(n), t(t), z(z), zet(zet), s(n,-1), logG(n*n),argB(n*n),eta(n),intercept(n),mm(n),
        constphase(n),loga(n),phase(n),bmat(n*n),vv(n) {
        active.reserve(n);
        if(prec>0){llogG.resize(n*n);largB.resize(n*n);}
        for(int i=0;i<n;i++){
            LD X=z[i].real(),Y=z[i].imag();
            LD c=-2*Y*((LD)y[i]-4*X*t)-std::log((LD)std::abs(zet[i]));
            LD p=-std::arg(zet[i])-4*(X*X-Y*Y)*t;
            eta[i]=2*Y;
            for(int j=0;j<n;j++)if(i!=j){
                auto b=beta(X,Y,(LD)z[j].real(),(LD)z[j].imag());
                int ij=i*n+j;
                bmat[ij]={(double)b.a-1,(double)b.b};
                LD g=-.5L*std::log(b.a*b.a+b.b*b.b),a=std::atan2(b.b,b.a);
                logG[ij]=g; argB[ij]=a;
                if(prec>0){llogG[ij]=g;largB[ij]=a;}
                c+=g;p-=a;
            }
            loga[i]=c;intercept[i]=c;constphase[i]=p;
        }
    }
    bool select(double x, double cutoff) {
        // Perform strictly improving single-label moves for the weight (14).
        // A local optimum suffices, and a sweep reuses the last point's signs.
        int iter=0;
        while(true){
            double worst=-1.e-10;
            int j=-1;
            for(int i=0;i<n;i++){
                double r=eta[i]*x+intercept[i];
                mm[i]=r;
                if(s[i]*r<worst) {worst=s[i]*r;j=i;}
            }
            if(j<0)break;
            if(++iter>10*n+100)return false;
            flips++;
            s[j]=-s[j];
            for(int i=0;i<n;i++) if(i!=j){
                loga[i]-=2*s[j]*(llogG.empty()?(LD)logG[i*n+j]:llogG[i*n+j]);
                intercept[i]=loga[i];
                constphase[i]+=2*s[j]*(largB.empty()?(LD)argB[i*n+j]:largB[i*n+j]);
            }
        }
        active.clear();
        for(int i=0;i<n;i++)if(std::abs(mm[i])<=cutoff)active.push_back({std::abs(mm[i]),i});
        std::sort(active.begin(),active.end());
        sumk+=active.size();maxk=std::max(maxk,(int)active.size());
        return true;
    }
    vector<cd> cc, rhs, B, A, uv;
    cd residues(double x){
        // E = D diag(1/B_plus,1/B_minus). First column has poles alpha_i.
        // If its residues are (a_i,b_i), Schwarz symmetry gives
        // a = -B conj(b), b = c+B conj(a), B_ij = c_i/(alpha_i-conj(alpha_j)).
        int k=active.size();
        if(!k)return 0.;
        cc.resize(k);uv.resize(k);rhs.resize(k);B.resize(k*k);A.resize(k*k);
        for(int a=0;a<k;a++){
            int i=active[a].i;
            double l=-s[i]*mm[i],p=constphase[i]-2*(LD)z[i].real()*x;
            cc[a]=rhs[a]=cd(-std::sin(p),-std::cos(p))*(eta[i]*std::exp(l));
            uv[a]=cd(z[i].real(),s[i]*z[i].imag());
        }
        for(int a=0;a<k;a++){
            for(int b=0;b<k;b++){
                cd w=uv[a]-std::conj(uv[b]);
                B[a*k+b]=cc[a]*std::conj(w)/std::norm(w);
            }
        }
        // Schur complement: (I + B conj(B)) b = c, with entrywise conjugation
        for(int a=0;a<k;a++){
            cd *ar=&A[a*k];
            std::fill(ar,ar+k,cd(0.));
            ar[a]=1.;
            for(int j=0;j<k;j++){
                cd v=B[a*k+j];
                for(int b=0;b<k;b++)ar[b]+=v*std::conj(B[j*k+b]);
            }
        }
        for(int a=0;a<k;a++){
            int p=a;double mx=std::norm(A[a*k+a]);
            for(int b=a+1;b<k;b++){
                double v=std::norm(A[b*k+a]);
                if(v>mx){mx=v;p=b;}
            }
            if(a!=p){
                for(int j=a;j<k;j++)std::swap(A[a*k+j],A[p*k+j]);
                std::swap(rhs[a],rhs[p]);
            }
            cd inv=std::conj(A[a*k+a])/mx;
            A[a*k+a]=inv;
            for(int b=a+1;b<k;b++){
                cd v=inv*A[b*k+a];
                for(int j=a+1;j<k;j++)A[b*k+j]-=v*A[a*k+j];
                rhs[b]-=v*rhs[a];
            }
        }
        cd sum=0;
        for(int a=k-1;a>=0;a--){
            cd v=rhs[a];
            for(int j=a+1;j<k;j++)v-=A[a*k+j]*rhs[j];
            sum+=(rhs[a]=v*A[a*k+a]);
        }
        return -cd(0,2)*std::conj(sum);
    }
    template <typename T> cd dress(double x){
        int k=active.size();
        vector<Vec<T>> vec;
        Vec<T>* V;
        if constexpr(std::is_same_v<T,double>)V=vv.data();
        else {vec.resize(k);V=vec.data();}
        for(int a=0;a<k;a++){
            int i=active[a].i;
            LD l=loga[i]+eta[i]*(LD)x,p=constphase[i]-2*(LD)z[i].real()*x;
            // Undo the active shift, leaving diagonal dressing by the other poles.
            if constexpr(std::is_same_v<T,double>){
                double dl=0,dp=0;
                for(int b=0;b<k;b++){
                    int j=active[b].i;
                    dl+=s[j]*logG[i*n+j];dp-=s[j]*argB[i*n+j];
                }
                l+=dl;p+=dp;
            }else{
                for(int b=0;b<k;b++){
                    int j=active[b].i;
                    l+=s[j]*llogG[i*n+j];p-=s[j]*largB[i*n+j];
                }
            }
            T r=myexp(T(-std::abs(l))),co=mycos(T(p)),si=mysin(T(p));
            if(l>0) V[a]={1,0,co*r,-si*r};
            else V[a]={co*r,si*r,1,0};
        }
        T re=0,im=0;
        for(int a=0;a<k;a++){
            int i=active[a].i;
            auto [u,v,w,h]=V[a];
            T A=u*u+v*v,B=w*w+h*h;
            T d=T(1)/(A+B);
            A*=d;B*=d;
            T C=(u*w+v*h)*d,F=(v*w-u*h)*d;
            re+=T(2*eta[i])*C;im+=T(2*eta[i])*F;
            for(int b=a+1;b<k;b++){
                int j=active[b].i;
                T br,bi;
                if constexpr(std::is_same_v<T,double>) {
                    auto p=bmat[j*n+i];br=p.a;bi=p.b;
                }else{
                    auto p=beta((T)z[j].real(),(T)z[j].imag(),(T)z[i].real(),(T)z[i].imag());
                    br=p.a-1;bi=p.b;
                }
                auto [u1,v1,w1,h1]=V[b];
                T p=A*u1+C*w1-F*h1,q=A*v1+C*h1+F*w1;
                T r=B*w1+C*u1+F*v1,ss=B*h1+C*v1-F*u1;
                V[b]={(u1+br*p)-bi*q,(v1+br*q)+bi*p,(w1+br*r)-bi*ss,(h1+br*ss)+bi*r};
            }
        }
        return cd((double)re,(double)im);
    }
};
extern "C" int field(int n,const cd *z,const cd *zet,const double *y,double t,int m,
                     const double *x,double cutoff,int prec,cd *out,double *stats) {
    Sweep sw(n,z,zet,y,t,prec);
    for(int l=0;l<m;l++){
        if(!sw.select(x[l],cutoff))return l+1;
        out[l]=prec<0?sw.residues(x[l]):prec==0?sw.dress<double>(x[l]):(prec==1?sw.dress<LD>(x[l]):sw.dress<__float128>(x[l]));
        if(!std::isfinite(out[l].real())||!std::isfinite(out[l].imag()))return -l-1;
    }
    stats[0]=double(sw.sumk)/m;stats[1]=sw.maxk;stats[2]=sw.flips;
    return 0;
}

// Independent ZS scattering routine. The input consists of samples on the
// closed window and the probe locations, with no soliton or position data.
// Fourth order symmetric composition in the extended (x,vector) system.
struct Kick {
    double a,b,c;
    Kick(cd q){
        double r=std::abs(q);
        a=std::cos(r);
        double m=r>0?std::sin(r)/r:1;
        b=q.real()*m;c=q.imag()*m;
    }
    inline void operator()(double &u,double &v,double &w,double &h) const {
        double t=a*u+b*w-c*h, s=a*v+b*h+c*w;
        w=a*w-b*u-c*v;
        h=a*h-b*v+c*u;
        u=t;v=s;
    }
};
static inline void diag(double a,double b,double c,double d,double &u,double &v,double &w,double &h){
    double t=a*u-b*v,s=c*w-d*h;
    v=b*u+a*v; h=d*w+c*h;
    u=t;w=s;
}
extern "C" void scatter(int m,const cd *q,double dx,int n,const cd *z,cd *out){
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
    }
    for(int j=0;j<n;j++){
        auto r=std::log(cd(ar[j],ai[j]))+l[j]+cd(0,dx*(m-1))*z[j];
        out[j]={r.real(),std::remainder(r.imag(),2*M_PI)};
    }
}
