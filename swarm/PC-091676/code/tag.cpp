// A prescribed tracer at z=i. Left and right shooting use the new field only.
// No tag data other than its fixed pole are supplied to the measurement routine.
#include "field.cpp"

struct Probe: Sweep {
    vector<LD> start,angle;
    vector<double> loss,turn;
    Probe(int n,const cd *z,const cd *zet,const double *y):Sweep(n,z,zet,y,0.,-1),
            start(loga),angle(constphase),loss(n),turn(n){
        for(int i=0;i<n;i++){
            auto v=beta(0.L,1.L,(LD)z[i].real(),(LD)z[i].imag());
            loss[i]=.5L*std::log(v.a*v.a+v.b*v.b);
            turn[i]=std::atan2(v.b,v.a);
        }
    }
    void reset(double t_){
        t=t_; std::fill(s.begin(),s.end(),-1);
        for(int i=0;i<n;i++){
            LD X=z[i].real(),Y=z[i].imag();
            intercept[i]=loga[i]=start[i]+8*Y*X*t;
            constphase[i]=angle[i]-4*(X*X-Y*Y)*t;
        }
    }
    cd a,b,c,d;
    double hz,ph;
    cd compute(double x){
        cd q=residues(x);
        int k=active.size();
        a=1.;b=0.;c=0.;d=1.;
        cd zt=cd(0.,1.);
        for(int i=0;i<k;i++){
            cd f=0.;
            for(int j=0;j<k;j++)f-=B[i*k+j]*std::conj(rhs[j]);
            cd g=rhs[i],v=1./(zt-uv[i]),w=1./(zt-std::conj(uv[i]));
            a+=v*f; c+=v*g;
            b-=std::conj(g)*w; d+=std::conj(f)*w;
        }
        double h=0.,p=0.;
        for(int i=0;i<n;i++){h+=s[i]*loss[i];p+=s[i]*turn[i];}
        hz=h+2*x;
        ph=p+4*t;
        return q;
    }
};
extern "C" int tagged(int n,const cd *z,const cd *zet,const double *y,double angle,
                      int stages,const double *times,int m,const double *x,double cutoff,
                      cd *out,double *logdensity,double *info){
    Probe sw(n,z,zet,y);
    if(!sw.select(0.,cutoff))return 1;
    sw.compute(0.);
    auto norm=[](cd a,cd b){return std::norm(a)+std::norm(b);};
    double ell=sw.hz+.5*std::log(norm(sw.a,sw.c)/norm(sw.b,sw.d));
    info[0]=ell;
    double err=0.;
    int idx=0;
    for(int l=0;l<stages;l++){
        sw.reset(times[l]);
        for(int j=0;j<m;j++,idx++){
            if(!sw.select(x[j],cutoff))return 2;
            cd q=sw.compute(x[j]);
            err=std::max(err,std::abs(sw.a*sw.d-sw.b*sw.c-1.));
            double delta=.5*(sw.hz-ell),u=std::abs(delta);
            cd e=std::polar(std::exp(delta-u),sw.ph-angle);
            double f=std::exp(-delta-u);
            cd s=sw.a*e+sw.b*f, t=sw.c*e+sw.d*f;
            double r=norm(s,t);
            logdensity[idx]=-2*u-std::log(r);
            out[idx]=q+(4./r)*s*std::conj(t);
        }
    }
    info[1]=err;info[2]=sw.maxk;info[3]=sw.flips;
    return 0;
}

// One fourth-order step from endpoints and midpoint, same composition as
// scatter(), also allowing negative spatial step for the right solution.
static inline void shoot(cd &a,cd &b,const cd &q0,const cd &q1,const cd &q2,double h){
    constexpr double r=1.351207191959657634;
    constexpr double s=1.-2*r;
    double half=std::exp((r*.5)*h),d=std::exp((r+s)*.5*h);
    cd mid=q1+(.5*square(r-1.))*(q0+q2-2.*q1);
    cd del=(.5*(r-1.))*(q2-q0);
    Kick p((r*h)*(mid+del)),q((s*h)*q1),t((r*h)*(mid-del));
    double x=a.real()*half,y=a.imag()*half,w=b.real()/half,v=b.imag()/half;
    p(x,y,w,v);x*=d;y*=d;w/=d;v/=d;
    q(x,y,w,v);x*=d;y*=d;w/=d;v/=d;
    t(x,y,w,v);a=cd(x,y)*half;b=cd(w,v)/half;
}
extern "C" int jost(int n,const cd *q,double dx,double *ld,double *info){
    if(n<3||!(n%2))return 1;
    int m=(n+1)/2;
    vector<double> l(m),r(m);
    vector<cd>a(m),b(m);
    a[0]=1.;b[0]=0.;
    cd c=0.,d=1.;
    auto length=[](cd a,cd b){return std::sqrt(std::norm(a)+std::norm(b));};
    for(int i=1;i<m;i++){
        a[i]=a[i-1];b[i]=b[i-1];
        int j=2*i;
        shoot(a[i],b[i],q[j-2],q[j-1],q[j],2*dx);
        double g=length(a[i],b[i]);
        a[i]/=g;b[i]/=g;
        l[i]=l[i-1]+std::log(g);
    }
    int best=m-1;
    double low=1.e10;
    for(int i=m-1;i>=0;i--){
        double delta=std::abs(a[i]*d-b[i]*c);
        if(delta<low){low=delta;best=i;}
        if(i==0)break;
        int j=2*i;
        shoot(c,d,q[j],q[j-1],q[j-2],-2*dx);
        double g=length(c,d);
        c/=g;d/=g;
        r[i-1]=r[i]+std::log(g);
    }
    for(int i=0;i<m;i++)ld[i]=2*(i<best?l[i]-l[best]:r[i]-r[best]);
    info[0]=low;info[1]=best;
    return 0;
}


// Local Taylor solver from 16 equispaced measured values, 22 series terms.
struct Taylor {
    static constexpr int M=16;
    double stencil[M-1][M][M];
    Taylor(){
        for(int p=0;p<M-1;p++)for(int j=0;j<M;j++){
            long double a[M]={1};int l=0;
            for(int k=0;k<M;k++)if(k!=j){
                for(int i=l+1;i>=0;i--)
                    a[i]=(a[i]*(p-k)+(i?a[i-1]:0))/(j-k);
                l++;
            }
            for(int i=0;i<M;i++)stencil[p][i][j]=double(a[i]);
        }
    }
    void step(cd &a,cd &b,const cd* q,int i,int n,int sign,double dx)const{
        double h=sign*dx;
        int p=sign==1?i:n-1-i;
        p=std::min(p,M/2-1);
        p=std::max(p,M-1-(sign==1?n-1-i:i));
        cd u[23],v[23],r[M];
        u[0]=a;v[0]=b;
        for(int j=0;j<M;j++){
            cd w=0.;
            for(int l=0;l<M;l++)w+=stencil[p][j][l]*q[i+sign*(l-p)];
            r[j]=w;
        }
        for(int j=0;j<22;j++){
            cd f=u[j],g=-v[j];
            for(int l=0;l<=j&&l<M;l++){
                f+=r[l]*v[j-l]; g-=std::conj(r[l])*u[j-l];
            }
            a+=(u[j+1]=(h/(j+1))*f);
            b+=(v[j+1]=(h/(j+1))*g);
        }
    }
};
extern "C" int jost_high(int n,const cd *q,double dx,double *ld,double *info){
    if(n<16)return 1;
    static Taylor t;
    vector<double> l(n),r(n);
    vector<cd>a(n),b(n);
    a[0]=1.;b[0]=0.;
    cd c=0.,d=1.;
    auto length=[](cd a,cd b){return std::sqrt(std::norm(a)+std::norm(b));};
    for(int i=1;i<n;i++){
        a[i]=a[i-1];b[i]=b[i-1];
        t.step(a[i],b[i],q,i-1,n,1,dx);
        double g=length(a[i],b[i]);
        a[i]/=g;b[i]/=g;
        l[i]=l[i-1]+std::log(g);
    }
    int best=n-1;
    double low=1.e10;
    for(int i=n-1;i>=0;i--){
        double delta=std::abs(a[i]*d-b[i]*c);
        if(delta<low){low=delta;best=i;}
        if(i==0)break;
        t.step(c,d,q,i,n,-1,dx);
        double g=length(c,d);
        c/=g;d/=g;
        r[i-1]=r[i]+std::log(g);
    }
    for(int i=0;i<n;i++)ld[i]=2*(i<best?l[i]-l[best]:r[i]-r[best]);
    info[0]=low;info[1]=best;
    return 0;
}

