// Rigid methane path integral, C++17. Replacement implementation for PC-004108.
// Lengths in angstroms, energies divided by k_B in kelvin. No external headers.
#ifndef CH4_PIMC_HPP
#define CH4_PIMC_HPP
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>
#if defined(__AVX__) && !defined(CH4_SCALAR)
#include <immintrin.h>
#endif

namespace ch4 {
constexpr double PI=3.14159265358979323846;
constexpr double HBAR2_2K_U_A2=24.253350089, M_H=1.007825032, M_CH4=12+4*M_H;
constexpr double HBAR2_OVER_M_K=2*HBAR2_2K_U_A2/M_CH4, R_CH=1.09;
constexpr double B_CH4=HBAR2_2K_U_A2/((8./3)*M_H*R_CH*R_CH);
constexpr double GPA_TO_K_A3=1e-21/1.380649e-23;
constexpr double KCAL_TO_K=4184./8.31446261815324, KE_COUL_K=167100.9558738398;
using RNG=std::mt19937_64;
inline double uniform(RNG& rng) { return std::generate_canonical<double,53>(rng); }
inline double signed_u(RNG& rng) { return 2*uniform(rng)-1; }
inline bool accept(RNG& rng, double log_ratio) {
    return log_ratio>=0 || uniform(rng)<std::exp(log_ratio);
}
struct Vec3 {
    double x=0,y=0,z=0;
    Vec3 operator+(Vec3 b) const { return {x+b.x,y+b.y,z+b.z}; }
    Vec3 operator-(Vec3 b) const { return {x-b.x,y-b.y,z-b.z}; }
    Vec3 operator*(double f) const { return {x*f,y*f,z*f}; }
    Vec3& operator+=(Vec3 b) { return *this=*this+b; }
    Vec3& operator-=(Vec3 b) { return *this=*this-b; }
    double dot(Vec3 b) const { return x*b.x+y*b.y+z*b.z; }
    Vec3 cross(Vec3 b) const { return {y*b.z-z*b.y,z*b.x-x*b.z,x*b.y-y*b.x}; }
    double norm2() const { return dot(*this); }
    double norm() const { return std::sqrt(norm2()); }
};
inline Vec3 cube(RNG& rng, double d) { return Vec3{signed_u(rng),signed_u(rng),signed_u(rng)}*d; }

struct Cell {
    // Direct vectors, dual vectors (without 2 pi) and volume.
    Vec3 a,b,c,ia,ib,ic;
    double V=0;
    void update() {
        V=a.dot(b.cross(c));
        if (!(V>0)) throw std::runtime_error("nonpositive volume");
        ia=b.cross(c)*(1/V); ib=c.cross(a)*(1/V); ic=a.cross(b)*(1/V);
    }
    Vec3 frac_to_cart(Vec3 f) const { return a*f.x+b*f.y+c*f.z; }
    Vec3 cart_to_frac(Vec3 r) const { return {r.dot(ia),r.dot(ib),r.dot(ic)}; }
    Vec3 wrap(Vec3 r) const {
        auto s=cart_to_frac(r);
        return frac_to_cart({s.x-std::floor(s.x),s.y-std::floor(s.y),s.z-std::floor(s.z)});
    }
    // Rounding centers the enumeration. In a skew cell this alone is not a
    // nearest-image algorithm. All additional shifts in image_bounds are used.
    Vec3 center_shift(Vec3 d) const {
        auto s=cart_to_frac(d);
        return frac_to_cart({-std::round(s.x),-std::round(s.y),-std::round(s.z)});
    }
    Vec3 min_image(Vec3 d) const { return d+center_shift(d); }
    void heights(double& x,double& y,double& z) const {
        x=1/ia.norm(); y=1/ib.norm(); z=1/ic.norm();
    }
    double min_height() const { return 1/std::max({ia.norm(),ib.norm(),ic.norm()}); }
    void image_bounds(double rc, int& x,int& y,int& z) const {
        auto bound=[&](Vec3 v){ return int(std::floor(rc*v.norm()+0.5+1e-10)); };
        x=bound(ia); y=bound(ib); z=bound(ic);
    }
    std::vector<Vec3> shifts(double rc) const {
        int x,y,z; image_bounds(rc,x,y,z);
        std::vector<Vec3> ret;
        for (int i=-x;i<=x;++i) for (int j=-y;j<=y;++j) for (int k=-z;k<=z;++k)
            ret.push_back(a*i+b*j+c*k);
        return ret;
    }
};

struct Quat {
    double w=1,x=0,y=0,z=0;
    void normalize() {
        double s=1/std::sqrt(w*w+x*x+y*y+z*z);
        w*=s; x*=s; y*=s; z*=s;
    }
    Vec3 apply(Vec3 v) const {
        Vec3 a{x,y,z}, t=a.cross(v)*2;
        return v+t*w+a.cross(t);
    }
};
inline Quat qmul(Quat a,Quat b) {
    return {a.w*b.w-a.x*b.x-a.y*b.y-a.z*b.z, a.w*b.x+a.x*b.w+a.y*b.z-a.z*b.y,
            a.w*b.y-a.x*b.z+a.y*b.w+a.z*b.x, a.w*b.z+a.x*b.y-a.y*b.x+a.z*b.w};
}
inline double q_angle(Quat a,Quat b) {
    return 2*std::acos(std::min(1.,std::abs(a.w*b.w+a.x*b.x+a.y*b.y+a.z*b.z)));
}
inline Quat rand_quat(RNG& rng) {
    double u=uniform(rng), a=2*PI*uniform(rng), b=2*PI*uniform(rng);
    return {std::sqrt(1-u)*std::sin(a),std::sqrt(1-u)*std::cos(a),
            std::sqrt(u)*std::sin(b),std::sqrt(u)*std::cos(b)};
}
inline Quat rand_small_rot(RNG& rng,double angle) {
    double z=signed_u(rng), a=2*PI*uniform(rng), h=0.5*angle*signed_u(rng), s=std::sin(h);
    double r=s*std::sqrt(1-z*z);
    return {std::cos(h),r*std::cos(a),r*std::sin(a),s*z};
}
using Sites=std::array<Vec3,5>;
inline void make_sites(Quat q,Sites& s) {
    constexpr double d=R_CH/1.7320508075688772935;
    s[0]={}; s[1]=q.apply({d,d,d}); s[2]=q.apply({d,-d,-d});
    s[3]=q.apply({-d,d,-d}); s[4]=q.apply({-d,-d,d});
}
using Oct=std::array<double,10>;
inline Oct octupole_components(Quat q) {
    Sites s; make_sites(q,s);
    Oct a{};
    for(int j=1;j<=4;++j) {
        auto [x,y,z]=s[j]*(1/R_CH);
        a[0]+=x*x*x; a[1]+=x*x*y; a[2]+=x*x*z; a[3]+=x*y*y; a[4]+=x*y*z;
        a[5]+=x*z*z; a[6]+=y*y*y; a[7]+=y*y*z; a[8]+=y*z*z; a[9]+=z*z*z;
    }
    return a;
}
inline double octupole_dot(const Oct& a,const Oct& b) {
    constexpr int mult[]={1,3,3,3,6,3,1,3,3,1};
    double c=0;
    for(int k=0;k<10;++k) c+=mult[k]*a[k]*b[k];
    return c*(9./32);
}
inline double octupole_L(const Oct& a) { return octupole_dot(a,a); }

struct Model {
    double rc=0, sig[2][2]{}, eps[2][2]{}, charge[2]{};
    double a12[2][2]{},a6[2][2]{},coul[2][2]{},tail_pref=0;
    static Model opls_aa(double h, double cutoff) {
        Model m; m.rc=cutoff;
        m.charge[0]=-4*h; m.charge[1]=h;
        double s[]={3.50,2.50}, e[]={0.066,0.030};
        for(int i=0;i<2;++i) for(int j=0;j<2;++j) {
            m.sig[i][j]=std::sqrt(s[i]*s[j]);
            m.eps[i][j]=std::sqrt(e[i]*e[j])*KCAL_TO_K;
        }
        m.init(); return m;
    }
    void init() {
        tail_pref=0;
        for(int i=0;i<2;++i) for(int j=0;j<2;++j) {
            double s6=std::pow(sig[i][j],6);
            a6[i][j]=4*eps[i][j]*s6; a12[i][j]=a6[i][j]*s6;
            coul[i][j]=KE_COUL_K*charge[i]*charge[j];
            tail_pref+=2*PI*(i?4:1)*(j?4:1)*
                (a12[i][j]/(9*std::pow(rc,9))-a6[i][j]/(3*std::pow(rc,3)));
        }
    }
    double tail_total(int N,double V) const { return N*double(N)*tail_pref/V; }
    // Caller applies the molecular cutoff. The four hydrogen terms can be
    // evaluated in parallel without approximating the Coulomb interaction.
    double pair_energy(Vec3 d,const Sites& s,const Sites& t) const {
        double z=1/d.norm2(), z3=z*z*z;
        double sum=(a12[0][0]*z3-a6[0][0])*z3+coul[0][0]*std::sqrt(z);
#if defined(__AVX__) && !defined(CH4_SCALAR)
        // Same arithmetic and summation order as the portable branch.
        using V=__m256d;
        auto fill=[](double x){ return _mm256_set1_pd(x); };
        auto block=[&](V x,V y,V z,int i){
            V d2=(x*x+y*y)+z*z, r2=fill(1)/d2, r6=r2*r2*r2;
            V u=(fill(a12[i][1])*r6-fill(a6[i][1]))*r6+fill(coul[i][1])*_mm256_sqrt_pd(r2);
            return (u[0]+u[1])+(u[2]+u[3]);
        };
        auto pack=[](const Sites& a, double Vec3::*m){
            return _mm256_set_pd(a[4].*m,a[3].*m,a[2].*m,a[1].*m);
        };
        sum+=block(fill(d.x)-pack(s,&Vec3::x),fill(d.y)-pack(s,&Vec3::y),fill(d.z)-pack(s,&Vec3::z),0);
        V tx=pack(t,&Vec3::x),ty=pack(t,&Vec3::y),tz=pack(t,&Vec3::z);
        for(int a=0;a<5;++a) {
            Vec3 v=d-s[a];
            sum+=block(fill(v.x)+tx,fill(v.y)+ty,fill(v.z)+tz,a!=0);
        }
#else
        for (int a=-1;a<5;++a) {
            int i=(a>0);
            const double A=a12[i][1], B=a6[i][1], C=coul[i][1];
            double u[4];
            for (int b=0;b<4;++b) {
                Vec3 e=a<0?d-s[b+1]:d-s[a]+t[b+1];
                double x=1/e.norm2(), y=x*x*x;
                u[b]=(A*y-B)*y+C*std::sqrt(x);
            }
            sum+=(u[0]+u[1])+(u[2]+u[3]);
        }
#endif
        return sum;
    }
    double pair_energy_force(Vec3 d,const Sites& s,const Sites& t,Vec3& f,Vec3& torque) const {
        f={}; torque={}; double sum=0;
        for(int a=0;a<5;++a) for(int b=0;b<5;++b) {
            int i=(a!=0),j=(b!=0); Vec3 v=d+t[b]-s[a];
            double x=1/v.norm2(), y=x*x*x;
            double rep=a12[i][j]*y*y, att=a6[i][j]*y, c=coul[i][j]*std::sqrt(x);
            sum+=rep-att+c;
            Vec3 ff=v*((-12*rep+6*att-c)*x);
            f+=ff; torque+=s[a].cross(ff);
        }
        return sum;
    }
};

inline void gauss_legendre_01(int n,std::vector<double>& x,std::vector<double>& w) {
    x.resize(n); w.resize(n);
    for(int i=0;i<(n+1)/2;++i) {
        double z=std::cos(PI*(i+.75)/(n+.5)), dp=0;
        for(int it=0;it<50;++it) {
            double p=1,p0=0;
            for(int j=1;j<=n;++j) {
                double pn=((2*j-1)*z*p-(j-1)*p0)/j; p0=p; p=pn;
            }
            dp=n*(z*p-p0)/(z*z-1);
            double dz=p/dp; z-=dz;
            if(std::abs(dz)<1e-15) break;
        }
        x[i]=.5*(1-z); x[n-1-i]=.5*(1+z);
        w[i]=w[n-1-i]=1/((1-z*z)*dp*dp);
    }
}
inline void einstein_ho_exact_1d(double T,double k,double mass,int P,double& F,double& E) {
    double a=2*HBAR2_2K_U_A2*k/(mass*P*P*T*T);
    F=E=0;
    for(int m=0;m<P;++m) {
        double s=2*std::sin(PI*m/P), b=a+s*s;
        F+=0.5*T*std::log(b); E+=T*a/b;
    }
}

struct RotPropagator {
    double tb=1,B=B_CH4;
    int spin=0;
    void init(double tau,double b,int smode) { tb=tau*b; B=b; spin=smode; }
    static double character(int j,double w) {
        return (w==0) ? 2*j+1 : std::sin((j+.5)*w)/std::sin(.5*w);
    }
    static void eval_dist_J(double w,double t,double& lr,double& dn) {
        long double sum=0, deriv=0;
        for(int j=0;;++j) {
            double jj=j*double(j+1);
            if(t*jj>60) break;
            long double e=(2*j+1)*character(j,w)*std::exp(-t*jj);
            sum+=e; deriv+=jj*e;
        }
        lr=std::log(sum); dn=deriv/sum;
    }
    // Log heat kernel with normalized Haar measure, and -d log rho / d(tau B).
    // Factor out the nearest Gaussian to avoid exponential underflow at small t.
    static void eval_dist(double w,double t,double& lr,double& dn) {
        if(t>.35) { eval_dist_J(w,t,lr,dn); return; }
        double y=w*w/(4*t), ratio=1, moment=y;
        if(w>1e-10) {
            for(int n : {-1,1,-2,2}) {
                double s=w+2*PI*n, a=s*s/(4*t);
                if(a-y>45) continue;
                double val=(n%2?-1:1)*(s/w)*std::exp(y-a);
                ratio+=val; moment+=val*a;
            }
            ratio*=w/(2*std::sin(.5*w)); moment*=w/(2*std::sin(.5*w));
        } else {
            // l'Hopital at w=0, including the paired nonzero windings.
            for (int n=1;n<=2;++n) {
                double a=PI*PI*n*n/t;
                if(a>45) break;
                double z=(n%2?-2:2)*std::exp(-a);
                ratio+=z*(1-2*a); moment+=z*a*(3-2*a);
            }
        }
        lr=.25*t+.5*std::log(PI/(t*t*t))-y+std::log(ratio);
        dn=(1.5-moment/ratio)/t-.25;
    }
    static const std::array<Quat,12>& rotations() {
        static const std::array<Quat,12> g=[](){
            std::array<Quat,12> a{{{1,0,0,0},{0,1,0,0},{0,0,1,0},{0,0,0,1}}};
            int i=4;
            for(double x:{-.5,.5}) for(double y:{-.5,.5}) for(double z:{-.5,.5}) a[i++]={.5,x,y,z};
            return a;
        }();
        return g;
    }
    double link(Quat a,Quat b,bool closing,double& dn) const {
        double lr;
        if(!spin || !closing) { eval_dist(q_angle(a,b),tb,lr,dn); return lr; }
        double sum=0,deriv=0,m=-std::numeric_limits<double>::infinity();
        for (int g=0;g<12;++g) {
            double d;
            eval_dist(q_angle(a,qmul(b,rotations()[g])),tb,lr,d);
            if(lr>m) { double sc=std::exp(m-lr); sum*=sc; deriv*=sc; m=lr; }
            double wt=(spin==1?(g==0?16.:4.):1.)*std::exp(lr-m);
            sum+=wt; deriv+=wt*d;
        }
        dn=deriv/sum;
        return m+std::log(sum/12.);
    }
    double e_rot_exact(Quat a,Quat b,bool closing=false) const {
        double dn; link(a,b,closing,dn); return B*dn;
    }
    static void free_rotor_exact(double T,double B,int spin,double& F,double& E,double& Cv,double& Z) {
        E=Cv=Z=0;
        for(int j=0;;++j) {
            double e=B*j*(j+1.);
            if(e/T>60) break;
            double n=2*j+1;
            double other=3*(j%2?-1.:1.)+8*(j%3==0?1.:j%3==1?0.:-1.);
            double mult=spin==0?n:(spin==1?(16*n+4*other)/12:(n+other)/12);
            double z=n*mult*std::exp(-e/T);
            Z+=z; E+=e*z; Cv+=e*e*z;
        }
        F=-T*std::log(Z); E/=Z; Cv=(Cv/Z-E*E)/(T*T);
    }
};

// Each undirected edge belongs to one imaginary-time slice and one image.
// Both endpoints point at it. For i=j retain only one of +/- shift.
struct Edge {
    int a,b;
    Vec3 shift;
    double u;
};
struct PIMCSys {
    Model model;
    Cell cell;
    int N=0,P=0;
    double T=0,beta=0,tau=0,k_tr_spring=0;
    RotPropagator rprop;
    std::vector<Vec3> r,img_shifts;
    std::vector<Quat> q;
    std::vector<Sites> sites;
    bool ti_mode=false, cm_pin=false, use_min_image=false, use_nlist=false;
    double lambda=1,ke=0,krot=0;
    std::vector<Vec3> ref;
    std::vector<Oct> rot_ref;
    std::vector<int> tether;
    static constexpr double skin=1.6;
    std::vector<std::vector<int>> nlist;
    std::vector<Edge> edges;
    std::vector<Vec3> nlist_ref_r;
    long n_tr_acc=0,n_tr_att=0,n_cm_acc=0,n_cm_att=0,n_stg_acc=0,n_stg_att=0,
         n_rot_acc=0,n_rot_att=0,n_rcm_acc=0,n_rcm_att=0,n_grot_acc=0,n_grot_att=0,
         n_rstg_acc=0,n_rstg_att=0,n_vol_acc=0,n_vol_att=0,n_strain_acc=0,n_strain_att=0;
    std::array<long,5> shape_att{},shape_acc{};

    void init(const Model& m,const Cell& h,int n,int p,double temp,int spin) {
        model=m; cell=h; N=n; P=p; T=temp; beta=1/T; tau=beta/P;
        k_tr_spring=P*T/(2*HBAR2_OVER_M_K); rprop.init(tau,B_CH4,spin);
        r.assign(N*P,{}); q.assign(N*P,{}); sites.resize(N*P);
        update_images(); rebuild_sites();
    }
    void update_images() {
        cell.update(); img_shifts=cell.shifts(model.rc);
        use_min_image=(img_shifts.size()==1); use_nlist=false;
    }
    void rebuild_sites() {
        for(int a=0;a<N*P;++a) make_sites(q[a],sites[a]);
        use_nlist=false;
    }
    Vec3 centroid(int i) const {
        Vec3 c{};
        for(int k=0;k<P;++k) c+=r[k*N+i];
        return c*(1./P);
    }
    void set_reference(const std::vector<Vec3>& pos,const std::vector<Quat>& quat,
                       double k,double kr,const std::vector<int>& t,bool pinned) {
        ref=pos; tether=t; ke=k; krot=kr; cm_pin=pinned;
        rot_ref.clear();
        for(Quat a:quat) rot_ref.push_back(octupole_components(a));
    }
    double ref_u(int a) const {
        int i=a%N;
        double u=.5*ke*(r[a]-ref[i]).norm2();
        if (krot && tether[i]) u+=krot*(1-octupole_dot(octupole_components(q[a]),rot_ref[i]));
        return u;
    }
    double total_U_ref() const {
        double sum=0;
        for(int a=0;a<N*P;++a) sum+=ref_u(a);
        return sum/P;
    }
    static bool positive(Vec3 d) {
        return d.x>0 || (d.x==0 && (d.y>0 || (d.y==0 && d.z>0)));
    }
    template<class F> void pairs(const std::vector<Vec3>& shifts,double rc,F f) const {
        for(int k=0;k<P;++k) for(int a=k*N;a<(k+1)*N;++a) for(int b=a;b<(k+1)*N;++b) {
            Vec3 d=r[b]-r[a], sh=cell.center_shift(d);
            for(Vec3 v:shifts) {
                if(a==b && !positive(v)) continue;
                Vec3 s=sh+v;
                if((d+s).norm2()<rc*rc) f(a,b,s);
            }
        }
    }
    double pair_u(int a,int b,Vec3 shift) const {
        Vec3 d=(r[b]-r[a])+shift;
        return d.norm2()<model.rc*model.rc?model.pair_energy(d,sites[a],sites[b]):0;
    }
    void build_nlist() {
        edges.clear(); nlist.resize(N*P);
        for(auto& l:nlist) l.clear();
        nlist_ref_r=r;
        double bound=model.rc+skin;
        pairs(cell.shifts(bound),bound,[&](int a,int b,Vec3 s){
            int e=int(edges.size());
            nlist[a].push_back(e);
            if(a!=b) nlist[b].push_back(e);
            edges.push_back({a,b,s,pair_u(a,b,s)});
        });
        use_nlist=true;
    }
    double pair_slice_energy(int i,int j,int k) const {
        int a=k*N+std::min(i,j), b=k*N+std::max(i,j);
        double u=0;
        if(use_nlist) {
            for(int idx:nlist[a]) {
                const Edge& e=edges[idx];
                if(e.a==a && e.b==b) u+=e.u;
            }
        } else {
            Vec3 sh=cell.center_shift(r[b]-r[a]);
            for(Vec3 v:img_shifts) if(a!=b || positive(v)) u+=pair_u(a,b,sh+v);
        }
        return u;
    }
    double mol_slice_energy(int i,int k) const {
        double u=0;
        if(use_nlist) { for(int idx:nlist[k*N+i]) u+=edges[idx].u; }
        else { for(int j=0;j<N;++j) u+=pair_slice_energy(i,j,k); }
        return u;
    }
    double total_U_ch4() const {
        double u=0;
        if(use_nlist) { for(const Edge& e:edges) u+=e.u; }
        else pairs(img_shifts,model.rc,[&](int a,int b,Vec3 s){u+=pair_u(a,b,s);});
        return u/P+model.tail_total(N,cell.V);
    }

    // Unconstrained NPT diagnostics. The pressure derivative omits distributional
    // terms at the abrupt cutoff. Cell acceptance uses finite energy changes.
    void energies(double& u,double& kp,double& kv,double& kr,double& pres) const {
        double w=ti_mode?lambda:1;
        double sp=0,et=0,vir=0,vir_c=0,pot=0,rot=0;
        std::vector<Vec3> cm(N);
        for(int i=0;i<N;++i) cm[i]=centroid(i);
        for(int k=0;k<P;++k) for(int i=0;i<N;++i) {
            int a=k*N+i,b=((k+1)%P)*N+i;
            sp+=(r[a]-r[b]).norm2();
            rot+=rprop.e_rot_exact(q[a],q[b],k==P-1);
            if(ti_mode) {
                et+=ref_u(a);
                vir-=(1-w)*ke*(r[a]-cm[i]).dot(r[a]-ref[i]);
            }
        }
        if(w!=0) pairs(img_shifts,model.rc,[&](int a,int b,Vec3 s){
            Vec3 d=r[b]-r[a]+s,f,t;
            pot+=model.pair_energy_force(d,sites[a],sites[b],f,t);
            Vec3 dc=cm[b%N]-cm[a%N]+s;
            vir+=w*f.dot(dc-d); vir_c-=w*f.dot(dc);
        });
        double tail=model.tail_total(N,cell.V);
        u=(w*(pot/P+tail)+(1-w)*et/P)/N;
        kp=1.5*P*T-T*k_tr_spring*sp/N;
        kv=1.5*T-.5*vir/(P*N);
        kr=rot/(P*N);
        pres=(N*T+vir_c/(3*P)+w*tail)/cell.V;
    }

    // Changes are transactional. Only affected links are recalculated. For an
    // unusually long proposal the brute-force local energy is used instead.
    struct Change { int a; Vec3 r; Quat q; };
    std::vector<Change> trial;
    std::vector<std::pair<int,double>> refresh;
    void swap_trial() {
        for(auto& v:trial) {
            std::swap(r[v.a],v.r); std::swap(q[v.a],v.q);
            make_sites(q[v.a],sites[v.a]);
        }
    }
    // Trial is ordered as one bead or a pair of molecules per affected slice.
    bool attempt(RNG& rng,bool paired,double kinetic_log_ratio) {
        bool fallback=false;
        double du0=0,du=0;
        for(auto& v:trial) {
            if(ti_mode) du0-=ref_u(v.a);
            if((v.r-nlist_ref_r[v.a]).norm2()>.25*skin*skin) fallback=true;
        }
        if(fallback) {
            bool large=false;
            for(auto& v:trial) if((v.r-r[v.a]).norm2()>.25*skin*skin) large=true;
            if(!large) { build_nlist(); fallback=false; }
        }
        double w=ti_mode?lambda:1;
        if(fallback) du=-total_U_ch4()*P;
        swap_trial();
        for(auto& v:trial) if(ti_mode) du0+=ref_u(v.a);
        refresh.clear();
        if(fallback) {
            use_nlist=false;
            du+=total_U_ch4()*P;
        } else {
            for(size_t p=0;p<trial.size();p++) {
                const int a=trial[p].a;
                const int skip=(paired && p%2)?trial[p-1].a:-1;
                for(int idx:nlist[a]) {
                    const Edge& e=edges[idx];
                    if(e.a==skip || e.b==skip) continue;  // common edge already counted
                    double val=pair_u(e.a,e.b,e.shift);
                    if(val!=0 || e.u!=0) {
                        du+=val-e.u; refresh.emplace_back(idx,val);
                    }
                }
            }
        }
        bool ok=accept(rng,kinetic_log_ratio-tau*(w*du+(1-w)*du0));
        if(!ok) swap_trial();
        else for(auto [id,v]:refresh) edges[id].u=v;
        if(fallback) build_nlist();
        return ok;
    }
    int partner(RNG& rng,int i) const {
        if(!cm_pin) return -1;
        int j=int(uniform(rng)*(N-1)); return j+(j>=i);
    }
    // An independent draw of the internal free-ring fluctuations at fixed
    // centroid. With a pinned CM, redraw half the difference of two rings.
    std::vector<Vec3> bridge;
    bool internal_move(RNG& rng,int i) {
        int j=partner(rng,i);
        double scale=std::sqrt(HBAR2_OVER_M_K/(P*T)*(j<0?1.:.5));
        std::normal_distribution<double> normal(0,scale);
        bridge.resize(P); Vec3 mean{};
        for(int k=0;k<P;++k) {
            bridge[k]={normal(rng),normal(rng),normal(rng)}; mean+=bridge[k];
        }
        mean=mean*(1./P); Vec3 pos{},avg{};
        for(Vec3& v:bridge) { pos+=v-mean; v=pos; avg+=pos; }
        avg=avg*(1./P);
        Vec3 c=centroid(i);
        if(j>=0) c=(c-centroid(j))*.5;
        trial.clear();
        for(int k=0;k<P;++k) {
            int a=k*N+i,b=k*N+j;
            Vec3 old=(j<0?r[a]:(r[a]-r[b])*.5);
            Vec3 dr=bridge[k]-avg+c-old;
            trial.push_back({a,r[a]+dr,q[a]});
            if(j>=0) trial.push_back({b,r[b]-dr,q[b]});
        }
        return attempt(rng,j>=0,0); // proposal cancels the spring action
    }
    bool translate(RNG& rng,int i,int k,double width) {
        int j=partner(rng,i);
        Vec3 dr=cube(rng,width*(j>=0?.7071067811865475:1.));
        double logratio=0;
        trial.clear();
        auto add=[&](int m,int l,Vec3 shift){
            int a=l*N+m;
            if(k>=0) {
                Vec3 lap=r[a]*2-r[((k+P-1)%P)*N+m]-r[((k+1)%P)*N+m];
                logratio-=2*k_tr_spring*(shift.dot(lap)+shift.norm2());
            }
            trial.push_back({a,r[a]+shift,q[a]});
        };
        for(int l=(k<0?0:k);l<(k<0?P:k+1);++l) {
            add(i,l,dr); if(j>=0) add(j,l,dr*(-1));
        }
        return attempt(rng,j>=0,logratio);
    }
    bool rotate(RNG& rng,int i,int start,int length,Quat shift) {
        trial.clear();
        for(int j=0;j<length;++j) {
            int a=((start+j)%P)*N+i;
            Quat qq=qmul(shift,q[a]); qq.normalize();
            trial.push_back({a,r[a],qq});
        }
        double logratio=0;
        if(length<P) {
            int l=(start+P-1)%P, e=(start+length-1)%P;
            auto link=[&](Quat x,Quat y,int k){
                double dn; return rprop.link(x,y,k==P-1,dn);
            };
            Quat left=q[l*N+i], right=q[((e+1)%P)*N+i];
            logratio=link(left,trial.front().q,l)-link(left,q[start*N+i],l)
                    +link(trial.back().q,right,e)-link(q[e*N+i],right,e);
        }
        return attempt(rng,false,logratio);
    }

    // Upper-triangular H (direct vectors in columns) = U diag(ax,by,cz).
    // Flat measure in dV, two log aspect ratios and the three entries of U
    // above the diagonal. Each shape proposal has its own exact inverse at -d.
    static Cell deformed(Cell h,int mode,double d) {
        if(mode<0) {
            double sc=std::exp(d/3);
            h.a=h.a*sc; h.b=h.b*sc; h.c=h.c*sc;
        } else if(mode==0) {
            h.a=h.a*std::exp(d); h.c=h.c*std::exp(-d);
        } else if(mode==1) {
            h.b=h.b*std::exp(d); h.c=h.c*std::exp(-d);
        } else if(mode==2) h.b.x+=d*h.b.y;
        else if(mode==3) h.c.x+=d*h.c.z;
        else h.c.y+=d*h.c.z;
        h.update(); return h;
    }
    bool cell_move(RNG& rng,double pressure,int mode,double d) {
        Cell next=deformed(cell,mode,d);
        // Work in a condensed domain. At zero external pressure unrestricted
        // finite-N sampling would also explore arbitrarily large gas volumes.
        if(next.V<20*N || next.V>90*N || next.min_height()<1.6) return false;
        double before=total_U_ch4();
        Cell old=cell;
        std::vector<Vec3> r_old=r;
        for(int i=0;i<N;++i) {
            Vec3 v=centroid(i);
            Vec3 dr=next.frac_to_cart(old.cart_to_frac(v))-v;
            for(int k=0;k<P;++k) r[k*N+i]+=dr;
        }
        cell=next; update_images();
        double du=total_U_ch4()-before;
        double logratio=-beta*(du+pressure*(next.V-old.V))+(mode<0?(N+1)*d:0);
        if(accept(rng,logratio)) { build_nlist(); return true; }
        r.swap(r_old); cell=old; update_images(); use_nlist=true;
        return false;
    }

    void sweep(RNG& rng,double tr,double cm,double rb,double rw,
               bool volume=false,double pressure=0,double dlnv=0,
               bool strain=false,double dstr=0,double pglobal=.25) {
        if(!use_nlist) build_nlist();
        // Independent site choices with replacement, with the pinned
        // translations acting on pairs. P=1 has no internal coordinates.
        for(int s=0;s<N;++s) {
            int i=int(uniform(rng)*N);
            if(cm>0 && !(cm_pin && N==1)) {
                ++n_cm_att; n_cm_acc+=translate(rng,i,-1,cm);
            }
            if(P>1 && tr>0 && !(cm_pin && N==1)) {
                if(uniform(rng)<.6) {
                    ++n_stg_att; n_stg_acc+=internal_move(rng,i);
                } else {
                    for(int k=0;k<P;++k) {
                        ++n_tr_att; n_tr_acc+=translate(rng,i,k,tr);
                    }
                }
            }
            if(rw>0) {
                if(uniform(rng)<pglobal) {
                    ++n_grot_att; n_grot_acc+=rotate(rng,i,0,P,rand_quat(rng));
                } else {
                    ++n_rcm_att; n_rcm_acc+=rotate(rng,i,0,P,rand_small_rot(rng,rw));
                }
            }
            if(P>1 && rb>0) {
                for(int k=0;k<P;++k) {
                    ++n_rot_att; n_rot_acc+=rotate(rng,i,k,1,rand_small_rot(rng,rb));
                }
                if(P>2) {
                    int k=int(uniform(rng)*P), n=2+int(uniform(rng)*(P-2));
                    ++n_rstg_att; n_rstg_acc+=rotate(rng,i,k,n,rand_small_rot(rng,rb));
                }
            }
        }
        if(volume) {
            ++n_vol_att; n_vol_acc+=cell_move(rng,pressure,-1,dlnv*signed_u(rng));
        }
        if(strain) {
            int mode=int(uniform(rng)*5);
            ++n_strain_att; ++shape_att[mode];
            bool ok=cell_move(rng,pressure,mode,dstr*signed_u(rng));
            n_strain_acc+=ok; shape_acc[mode]+=ok;
        }
    }
};
} // namespace ch4
#endif
