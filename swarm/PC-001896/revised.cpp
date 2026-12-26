// PC-001896. Batched RPA evaluation with independent quadratures for each diagram.
// The frequency/radial grids, triangle integral and comparison W tables are shared
// with the original driver. Each expensive free propagator is used at all densities.
#define PLASMON_HELPERS_ONLY
#include "plasmon_vc_v3.cpp"
#include <array>
#include <cassert>
#include <stdexcept>
#include <ctime>
#include <numeric>

using std::vector;
using std::string;
using std::abs;
using std::sqrt;
using std::size_t;
using Vec = vector<double>;
constexpr int D=8;
using Batch = std::array<double,D>;
constexpr Batch radii{.03,.10,.25,.50,1.,2.,4.,6.};
constexpr double BARE = 8*PI*ALPHA;
constexpr double TF = 4*ALPHA/PI;

static void writev(std::ostream &f, const Vec& v) {
    f.write(reinterpret_cast<const char*>(v.data()), v.size()*sizeof(double));
    if (!f) throw std::runtime_error("write failed");
}
static double singular(double rs,double nu) {
    return BARE*rs*(nu*nu)/(nu*nu+4*TF*rs/3);
}
static double logmoment(double k,double p) {
    return std::log((k+p)/abs(k-p))/(2*k*p);
}
// L = average of 1/q^2. Off the diagonal this is just an ordinary logarithm.
// Determine the diagonal by integrating a constant in k'^2 dk', through kmax.
static Vec diagonal(const Grids& g, double K) {
    Vec ll(g.k.size());
    for(size_t i=0;i<g.k.size();i++) {
        double k=g.k[i];
        double v=K/2+(K*K-k*k)*std::log((K+k)/(K-k))/(4*k);
        for(size_t j=0;j<g.k.size();j++) if(i!=j)
            v-=g.wk[j]*g.k[j]*g.k[j]*logmoment(k,g.k[j]);
        ll[i]=v/(g.wk[i]*k*k);
    }
    return ll;
}
struct Setup {
    Params p;
    Grids g;
    std::array<WTable,D> table;
    std::array<Params,D> pr;
    int nk,nw,N;
    bool tail=false;
    Setup(int nt,double T,int kgrid,int freq,int loop) {
        p.model="rpa"; p.ref="g0"; p.T=T; p.mu=solve_mu_T(T);
        p.k_compact=kgrid; p.n_kseg=3; p.n_c=nt; p.n_c1=24;
        p.n_wlin=4; p.n_wlog=freq?11:8; p.w_cut_lin=.15; p.w_max=freq?60:30;
        p.n_lseg=loop?5:4; p.n_m=loop?4:3; p.m_grow=loop?3.5:5.5;
        p.n_m0=loop?3:1; p.wm_max=freq?90:60;
        for(int d=0;d<D;d++) {
            pr[d]=p; pr[d].rs=radii[d]; table[d].build(pr[d]);
        }
        build_grids(p,g,table[0]);
        nk=g.k.size(); nw=g.w.size(); N=nk*nw;
    }
    void internal(double shift,double w,Vec& m,Vec& wm) const {
        if(!tail){
            build_internal_m_grid(p.T,p.wm_max,p.n_m,p.m_grow,p.n_m0,0,shift,w,m,wm,g.gx_m,g.gw_m);
            return;
        }
        // Only the extra two intervals, leaving every original node unchanged.
        // The Python assembly adds these contributions to the base matrices.
        const double lo=std::max(p.wm_max,abs(shift)+20.);
        const double half=.5*std::log(240./lo);
        Vec x,v;gauss_legendre(12,x,v);
        m.clear();wm.clear();
        for(int sign:{-1,1})for(size_t h=0;h<x.size();h++){
            const double y=lo*std::exp(half*(1+x[h]));
            m.push_back(sign*y);wm.push_back(half*y*v[h]/(2*PI));
        }
    }
    void header(std::ostream& f) const {
        writev(f,{double(nk),double(nw),double(D),p.mu,p.T});
        writev(f,Vec(radii.begin(),radii.end())); writev(f,g.k); writev(f,g.k_wt);
        writev(f,g.w); writev(f,g.ww);
    }
    void progress(int i,int n) const {
        std::cerr<<i<<"/"<<n<<"   CPU "<<double(std::clock())/CLOCKS_PER_SEC<<" s\n";
    }
};
// Same two-propagator S^2 integral as I_Omega_exact, evaluated for many c.
// Choose Im(r_a) with the sign of Im(a), r_a^2=a^2-u^2, and likewise for b.
// A Feynman parameter, rescaled by the ratio of these roots, gives
//    4*pi/(r_a*r_b) * acosh(z)/sqrt(z^2-1), z=(ab-uvc)/(r_a*r_b).
// The ratio is continued from z=1. Reversing a leg (a,u)->(-a,-u)
// changes r_a's sign, as required for propagators of opposite frequency.
struct Omega {
    cd inv,ab;
    double uv;
    static cd root(cd a,double u){
        cd r=std::sqrt(a*a-u*u);
        return r.imag()*a.imag()<0 ? -r : r;
    }
    Omega(double k,double kp,double l,cd z1,cd z2) {
        cd a=z1-l*l,b=z2-l*l;
        double u=2*k*l,v=2*kp*l;
        inv=1./(root(a,u)*root(b,v));
        ab=a*b; uv=u*v;
    }
    inline cd operator()(double c) const {
        cd z=(ab-uv*c)*inv;
        cd h=z-1.,s;
        if(std::norm(h)<1.e-8){
            s=1.+h*(-1./3.+h*(2./15.-(2./35.)*h));
        } else {
            cd r=std::sqrt(z*z-1.);
            if(z.real()<0)r=-r;
            s=std::log(z+r)/r;
        }
        return (4*PI)*inv*s;
    }
};
// At the subtraction point both propagators are linear in the same
// direction cosine. Direct partial fractions avoid a branch choice in the
// Feynman parameter representation at the collinear endpoint.
static cd forward(double k,double kp,double l,cd z1,cd z2) {
    cd a=z1-l*l,b=z2-l*l;
    double u=2*k*l,v=2*kp*l;
    if(k==kp && z1==z2) return 4*PI/(a*a-u*u);
    cd den=u*b-v*a;
    if(abs(den)<1.e-10*(abs(u*b)+abs(v*a)))
        return I_Omega_exact(k,kp,1.,l,z1,z2);
    return (2*PI)*(std::log((a+u)/(a-u))-std::log((b+v)/(b-v)))/den;
}
struct Dressed {
    vector<cd> prop;
    Vec sr,si;
    double Z;
    void init(const Setup& S,int d){
        Params p=S.pr[d]; p.ref="gw0";
        vector<cd> sig;
        double pin,ratio;
        compute_sigma1(p,S.g.k,S.g.w,S.table[d],sig,pin,Z,ratio);
        prop.resize(S.N);sr.resize(S.N);si.resize(S.N);
        for(int i=0;i<S.N;i++){
            double k=S.g.k[i%S.nk];
            prop[i]=1./(cd(p.mu-k*k,S.g.w[i/S.nk])-sig[(i%S.nk)*S.nw+i/S.nk]);
        }
    }
    void save(std::ostream& f) const{
        Vec rv,iv;
        for(cd a:prop){rv.push_back(a.real());iv.push_back(a.imag());}
        writev(f,{Z});writev(f,rv);writev(f,iv);writev(f,sr);writev(f,si);
    }
};
// Layout for each variant and density: V1, Vtri, Re Sigma2 and Im Sigma2.
// The 'raw' variant retains the historical angular cutoffs for comparison.
// The second variant restores the 1/q^2 angular moment, including in Sigma2.
struct Outer {
    Vec v,t,sr,si;
    void init(int n) {v.resize(n*n); t.resize(n*n); sr.resize(n); si.resize(n);}
    void save(std::ostream& f) const {writev(f,v);writev(f,t);writev(f,sr);writev(f,si);}
};
static void outer(const Setup& S, std::ostream& out, int stop=0) {
    const Params& p=S.p; const Grids &g=S.g;
    const int nk=S.nk,nw=S.nw,N=S.N,nt=g.cx.size(),nl=g.l.size();
    std::array<Outer,D> raw,reg;
    for(int d=0;d<D;d++) {raw[d].init(N);reg[d].init(N);}
    Vec diag=diagonal(g,p.k_max);
    vector<cd> gr(N);
    for(int i=0;i<N;i++) gr[i]=1./cd(p.mu-g.k[i%nk]*g.k[i%nk],g.w[i/nk]);
    std::array<Dressed,2> gw;
    for(int d=5;d<=6;d++)gw[d-5].init(S,d);
    double omega_err=0.;
    size_t checked=0;
    Vec wm,wwm;
    vector<Batch> ar(nt+1),ai(nt+1);
    for(int iw=0;iw<nw;iw++) {
        for(int jw=iw;jw<nw;jw++) for(int sign: {1,-1}) {
            double w=g.w[iw],wp=sign*g.w[jw],nu=wp-w;
            S.internal(-nu,w,wm,wwm);
            vector<Batch> wl(wm.size()*nl);
            for(size_t m=0;m<wm.size();m++) {
                auto key=S.table[0].make_nkey(w-wm[m]);
                for(int l=0;l<nl;l++) {
                    double a=-wwm[m]*g.wl[l]*g.l[l]*g.l[l]/(8*PI*PI*PI);
                    for(int d=0;d<D;d++) wl[m*nl+l][d]=a*S.table[d].eval_fast(g.l_qk[l],key);
                }
            }
            for(int i=0;i<nk;i++) for(int j=(iw==jw?i:0);j<nk;j++) {
                int a=iw*nk+i,b=jw*nk+j;
                double k=g.k[i],kp=g.k[j],L=(i==j?diag[i]:logmoment(k,kp));
                std::fill(ar.begin(),ar.end(),Batch{}); std::fill(ai.begin(),ai.end(),Batch{});
                // Lambda for each c, including c=1 for the subtraction.
                for(size_t m=0;m<wm.size();m++){
                    cd z1(p.mu-k*k,wm[m]),z2(p.mu-kp*kp,wm[m]+nu);
                    for(int l=0;l<nl;l++){
                        const Batch& val=wl[m*nl+l];
                        const Omega io_batch(k,kp,g.l[l],z1,z2);
                        for(int h=0;h<=nt;h++){
                            double c=h==nt?1.:g.cx[h];
                            cd io=h==nt?forward(k,kp,g.l[l],z1,z2):io_batch(c);
                            // Compare both analytic formulas at a deterministic
                            // subset spanning all external pairs and both signs.
                            if (m==0 && h==(i+j+iw+jw+l)%(nt+1)){
                                cd ref=I_Omega_exact(k,kp,c,g.l[l],z1,z2);
                                omega_err=std::max(omega_err,abs(io-ref)/(1.+abs(ref)));
                                checked++;
                            }
                            for(int d=0;d<D;d++){
                                ar[h][d]+=val[d]*io.real(); ai[h][d]+=val[d]*io.imag();
                            }
                        }
                    }
                }
                const auto ns=S.table[0].make_nkey(nu);
                Batch v{},tr{},ti{};
                double l1=L,lt=L;
                for(int h=0;h<p.n_c1;h++) {
                    double q2=(k-kp)*(k-kp)+2*k*kp*(1-g.cx1[h]);
                    auto key=S.table[0].make_qkey(sqrt(q2)); double wh=.5*g.cw1[h];
                    l1-=wh/q2;
                    for(int d=0;d<D;d++) v[d]+=.5*wh*S.table[d].eval_fast(key,ns);
                }
                for(int h=0;h<nt;h++){
                    double q2=(k-kp)*(k-kp)+2*k*kp*(1-g.cx[h]);
                    auto key=S.table[0].make_qkey(sqrt(q2)); double wh=.5*g.cw[h];
                    lt-=wh/q2;
                    for(int d=0;d<D;d++){
                        double whw=wh*S.table[d].eval_fast(key,ns);
                        tr[d]+=whw*ar[h][d]; ti[d]+=whw*ai[h][d];
                    }
                }
                for(int d=0;d<D;d++) for(int r=0;r<2;r++) {
                    Outer &o=r?reg[d]:raw[d];
                    double A=r?singular(radii[d],nu):0.;
                    cd wt(tr[d]+A*lt*ar[nt][d],ti[d]+A*lt*ai[nt][d]);
                    o.v[a*N+b]+=v[d]+.5*A*l1;
                    o.t[a*N+b]+=wt.real();
                    o.v[b*N+a]=o.v[a*N+b];o.t[b*N+a]=o.t[a*N+b];
                    cd ds=-.5*g.ww[jw]*g.k_wt[j]*wt*(sign==1?gr[b]:conj(gr[b]));
                    o.sr[a]+=ds.real();o.si[a]+=ds.imag();
                    if(a!=b){
                        ds=-.5*g.ww[iw]*g.k_wt[i]*(sign==1?wt*gr[a]:conj(wt*gr[a]));
                        o.sr[b]+=ds.real();o.si[b]+=ds.imag();
                    }
                    if (r && (d==5 || d==6)){
                        Dressed& h=gw[d-5];
                        ds=-.5*g.ww[jw]*g.k_wt[j]*wt*(sign==1?h.prop[b]:conj(h.prop[b]));
                        h.sr[a]+=ds.real();h.si[a]+=ds.imag();
                        if(a!=b){
                            ds=-.5*g.ww[iw]*g.k_wt[i]*(sign==1?wt*h.prop[a]:conj(wt*h.prop[a]));
                            h.sr[b]+=ds.real();h.si[b]+=ds.imag();
                        }
                    }
                }
            }
        }
        S.progress(iw+1,nw);
        if(stop>0 && iw+1>=stop) return;
    }
    std::cerr<<"two-propagator cross-check "<<checked<<" samples, max |diff|/(1+|ref|) "<<omega_err<<"\n";
    if(omega_err>1.e-7)throw std::runtime_error("triangle integral disagreement");
    for(const Outer& o:raw)o.save(out);
    for(const Outer& o:reg)o.save(out);
    for(const Dressed& h:gw)h.save(out);
}
#include "crossed.hpp"

#ifndef PLASMON_TEST_DRIVER
int main(int argc,char** argv){
    if(argc<5) {
        std::cerr<<"Usage: revised outer|cross|outer-tail|cross-tail file order radial [T=0.01 kcompact=1 freq=0 loop=0 stop=0]\n";
        return 2;
    }
    string mode=argv[1];
    int n=std::stoi(argv[3]),np=std::stoi(argv[4]);
    double temp=argc>5?std::stod(argv[5]):.01;
    int compact=argc>6?std::stoi(argv[6]):1;
    int freq=argc>7?std::stoi(argv[7]):0;
    int loop=argc>8?std::stoi(argv[8]):0;
    int stop=argc>9?std::stoi(argv[9]):0;
    Setup S(n,temp,compact,freq,loop);
    if(mode=="outer-tail" || mode=="cross-tail"){
        S.tail=true;
        mode=mode.substr(0,5);
    }
    std::ofstream f(argv[2],std::ios::binary);
    S.header(f);
    if(mode=="outer") outer(S,f,stop);
    else if(mode=="cross") crossed(S,f,n,np,stop);
    else return 2;
    return 0;
}

#endif
