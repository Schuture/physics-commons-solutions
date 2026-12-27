/* Streaming dimer samples for long_line.py. No artificial repeat of the
   input. Compile with a C++17 compiler linking double FFTW3. The ABI is
   declared here so only the runtime library is needed. */
#include <cmath>
#include <cstdio>
#include <algorithm>
#include <random>
#include <vector>
#include <cstdint>
using namespace std;
extern "C" {
  typedef double fftw_complex[2];
  typedef struct fftw_plan_s *fftw_plan;
  fftw_plan fftw_plan_dft_r2c_1d(int,double*,fftw_complex*,unsigned);
  fftw_plan fftw_plan_dft_c2r_1d(int,fftw_complex*,double*,unsigned);
  void fftw_execute(const fftw_plan);
  void fftw_destroy_plan(fftw_plan);
}
struct Matrix {
    double a=1.,b=0.,c=0.,d=1.;
    Matrix operator*(const Matrix& v) const {
        return {a*v.a+b*v.c,a*v.b+b*v.d,c*v.a+d*v.c,c*v.b+d*v.d};
    }
    double norm() const {return sqrt(a*d-b*c);}
    Matrix unit() const {
        double n=norm();return {a/n,b/n,c/n,d/n};
    }
    double loss(double y) const {
        double u=a-d,v=b*y+c/y;return .5*log1p(.25*(u*u+v*v));
    }
};
inline Matrix host(double k,double x) {
    double a=cos(k*x), b=sin(k*x)/k;
    return {a,b,-k*k*b,a};
}
struct Case {
    double k,w,b,mu;
    Matrix inc,m,acc;
    double renorm=0.;
    Case(double k_,double w_, double b_):k(k_),w(w_),b(b_) {
        inc=b==0.? Matrix{1.,0.,w,1.}:host(sqrt(k*k-w/b),b);
        auto v=cell(.015,0.);
        mu=sqrt(-v.c/v.b);
    }
    inline Matrix cell(double x,double z) const {
        double l=.5-b/2.-x;
        return host(k,l-z)*(inc*(host(k,2.*x-b)*(inc*host(k,l+z))));
    }
    void run(int n,const double* x,const double* z){
        m={};
        for(int i=0;i<n;++i) m=cell(x[i],z[i])*m;
        renorm+=log(m.norm());
        acc=m.unit()*acc;
    }
    void save(int seed,int h,uint64_t n,double peak){
        double lm=acc.loss(mu),lh=acc.loss(k);
        double arg=atan2(k*acc.b-acc.c/k,acc.a+acc.d);
        double raw=log(.5*hypot(acc.a+acc.d,acc.c/k-k*acc.b));
        printf("%d,%d,%llu,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
           seed,h,(unsigned long long)n,k,w,b,mu,lm,lh,exp(-lh)*cos(arg),exp(-lh)*sin(arg),
           renorm,raw-lh,peak);
        fflush(stdout);
    }
};
struct Projector{
    const int n,m;
    vector<double> x,amp,acc,y,A,c,d;
    vector<vector<double>> basis;
    fftw_plan fwd,rev;
    Projector(int n_,const char* cutoff):n(n_),m(n_/2+1),x(n),amp(2*m),acc(2*m),
        y(n),A(n),c(n),d(n),basis(10,vector<double>(m)){
        FILE *f=fopen(cutoff,"rb");
        if(!f||fread(y.data(),sizeof(double),m,f)!=static_cast<size_t>(m))exit(2);
        fclose(f);
        // coeff of m_s is -chi*(-i q)^(s-1)/s! in (1.2), pre-divide
        // by n to normalize the inverse transform
        for(int i=0;i<m;++i){
            double t=2*acos(-1.)*i/n, b=-y[i]/n;
            for(int s=2;s<=9;++s) {
                b*=t/s;
                basis[s][i]=((s-1)%4==1 || (s-1)%4==2) ? -b:b;
            }
        }
        fwd=fftw_plan_dft_r2c_1d(n,x.data(),reinterpret_cast<fftw_complex*>(amp.data()),64U);
        rev=fftw_plan_dft_c2r_1d(n,reinterpret_cast<fftw_complex*>(acc.data()),c.data(),64U);
        if(!fwd || !rev) exit(3);
    }
    ~Projector(){fftw_destroy_plan(fwd);fftw_destroy_plan(rev);}
    void add(int s){
        fftw_execute(fwd);
        auto p=basis[s].data();
        if(s%2==1){
            for(int i=0;i<m;++i){
                acc[2*i]+=p[i]*amp[2*i];
                acc[2*i+1]+=p[i]*amp[2*i+1];
            }
        }else{
            for(int i=0;i<m;++i){
                acc[2*i]-=p[i]*amp[2*i+1];
                acc[2*i+1]+=p[i]*amp[2*i];
            }
        }
    }
    void solve(int mode){
        for(int i=0;i<n;++i)d[i]=A[i]*A[i];
        fill(acc.begin(),acc.end(),0.);
        copy(d.begin(),d.end(),x.begin());add(2);
        for(int i=0;i<n;++i)x[i]=d[i]*d[i];
        add(4);
        for(int i=0;i<n;++i)x[i]=d[i]*d[i]*d[i];
        add(6);
        if(mode>0){
            for(int i=0;i<n;++i)x[i]=d[i]*d[i]*d[i]*d[i];
            add(8);
        }
        vector<double> base=acc;
        fftw_execute(rev);
        int iterations=mode==0 ? 3:5;
        for(int j=1;j<=iterations;++j){
            acc=base;
            for(int i=0;i<n;++i)x[i]=c[i]*c[i];
            add(2);
            for(int i=0;i<n;++i)x[i]=c[i]*(3.*d[i]+c[i]*c[i]);
            add(3);
            for(int i=0;i<n;++i)x[i]=c[i]*c[i]*(6.*d[i]+c[i]*c[i]);
            add(4);
            for(int i=0;i<n;++i){
                double a=c[i]*c[i];
                x[i]=c[i]*(5.*d[i]*d[i]+a*(10.*d[i]+a));
            }
            add(5);
            if(mode>0){
                for(int i=0;i<n;++i){
                    double a=c[i]*c[i];
                    x[i]=a*(15.*d[i]*d[i]+a*(15.*d[i]+a));
                }
                add(6);
                for(int i=0;i<n;++i){
                    double a=c[i]*c[i];
                    x[i]=c[i]*(7.*d[i]*d[i]*d[i]+a*(35.*d[i]*d[i]+a*(21.*d[i]+a)));
                }
                add(7);
                for(int i=0;i<n;++i){
                    double a=c[i]*c[i];
                    x[i]=a*(28.*d[i]*d[i]*d[i]+a*(70.*d[i]*d[i]+a*(28.*d[i]+a)));
                }
                add(8);
            }
            fftw_execute(rev);
        }
    }
};
int main(int argc,char **argv) {
    if(argc!=8) return 4;
    int seed=atoi(argv[1]),l=atoi(argv[2]),pw=atoi(argv[3]);
    const int block=1<<l,pad=atoi(argv[4]),n=block+2*pad, mode=atoi(argv[5]);
    FILE* test=argv[7][0]=='-'? nullptr:fopen(argv[7],"wb");
    if(l<9||l>19||pw<l||pw>36||pad<64||2*pad>block||mode<0||mode>1) return 5;
    Projector pr(n,argv[6]);
    mt19937_64 rng(seed);
    auto next=[&](){return .01+.01*static_cast<double>(rng()>>11)*0x1p-53;};
    vector<Case> cases={{.10,-.115,.01},{.10,-.115,0.},{.28,-.0784,.01}};
    double peak=0.;
    for(int i=0;i<2*pad;++i)pr.A[i]=next();
    uint64_t total=1ULL<<pw;
    for(uint64_t offset=0;offset<total;offset+=block){
        for(int i=2*pad;i<n;++i)pr.A[i]=next();
        pr.solve(mode);
        if(test){
            if(!offset)fwrite(pr.A.data(),sizeof(double),pad,test);
            fwrite(pr.A.data()+pad,sizeof(double),block,test);
            fwrite(pr.c.data()+pad,sizeof(double),block,test);
            if(offset+block==total)fwrite(pr.A.data()+pad+block,sizeof(double),pad,test);
        }
        for(int i=pad;i<pad+block;++i)peak=max(peak,abs(pr.c[i]));
        for(auto &cs:cases)cs.run(block,pr.A.data()+pad,pr.c.data()+pad);
        if(((offset+block)&(offset+block-1))==0){
            for(int h=0;h<(int)cases.size();++h)cases[h].save(seed,h,offset+block,peak);
        }
        copy(pr.A.begin()+block,pr.A.end(),pr.A.begin());
    }
    if(test) fclose(test);
}
