#pragma once
// PC-011568. Replacement implementation of the preparation protocol.
// All lengths are in units of mean diameter (IPL) or sigma_AA (KA).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
namespace g2d {
using std::vector;
using Vec=vector<double>;
using Random=std::mt19937_64;
inline double uniform(Random& r){ return (r() >> 11)*0x1.0p-53; }
struct Point {double x,y,s;}; // s is diameter for IPL or species 0,1 for KA
struct Pair {double invsig2, eps;};
struct Param {
    int n; // 0 = 65:35 Kob-Andersen
    double rho,cut2,c0,c1,c2;
    explicit Param(std::string model,double density=0){
        if(model=="KALJ") n=0;
        else if(model=="IPL12") n=12;
        else if(model=="IPL8") n=8;
        else if(model=="IPL6") n=6;
        else throw std::invalid_argument("model");
        rho=density>0?density:(n?1.:1.2);
        cut2=n?1.5625:6.25;
        // Write V/eps as f(t)+c0+c1*t+c2*t^2, t=r^2/sigma^2.
        // Match through the second derivative at the cutoff.
        c0=c1=c2=0;
        auto shift=[&](int m,double a){
            double h=a*std::pow(cut2,-m);
            c0-=0.5*(m+1)*(m+2)*h;
            c1+=m*(m+2)*h/cut2;
            c2-=0.5*m*(m+1)*h/(cut2*cut2);
        };
        if(n) shift(n/2,1.);
        else {shift(6,4.); shift(3,-4.);}
    }
    Pair pair(double a,double b) const {
        if(n) {
            double s=0.5*(a+b)*(1.-0.2*std::abs(a-b));
            return {1./(s*s),1.};
        }
        if(a!=b) return {1./(.8*.8),1.5};
        return a==0?Pair{1.,1.}:Pair{1./(.88*.88),.5};
    }
    template<int powN> double reduced(double t) const {
        if(t>=cut2) return 0;
        double u=1./t, u3=u*u*u;
        double raw=powN==12?u3*u3:(powN==8?u3*u:(powN==6?u3:4.*u3*(u3-1.)));
        return raw+c0+t*(c1+t*c2);
    }
    // Return V, (1/r)dV/dr, d^2V/dr^2 - (1/r)dV/dr.
    std::array<double,3> deriv(double r2,Pair p) const {
        double t=r2*p.invsig2;
        if(t>=cut2) return {};
        double u=1./t, u3=u*u*u;
        double f=n==12?u3*u3:(n==8?u3*u:(n==6?u3:4.*u3*(u3-1.)));
        double m=n*0.5;
        double t1=n?-m*f:4.*u3*(3.-6.*u3);
        double t2=n?m*(m+1.)*f:4.*u3*(42.*u3-12.);
        return {p.eps*(f+c0+t*(c1+t*c2)),2.*p.eps*(t1+t*(c1+2.*t*c2))/r2,
                4.*p.eps*(t2+2.*t*t*c2)/r2};
    }
};
struct Sample {
    int N;
    Param mp;
    double L,invL;
    vector<Point> pos;
    double acc=0,swacc=0,mc_err=0,mc_energy=0;
    Sample(int n,Param param):N(n),mp(param),L(std::sqrt(n/mp.rho)),invL(1./L),pos(n){}
    double mic(double d) const { return d-L*std::nearbyint(d*invL); }
    double wrap(double v) const { return v-L*std::floor(v*invL); }
    double r2(const Point& a,const Point& b) const {
        double x=mic(a.x-b.x),y=mic(a.y-b.y);
        return x*x+y*y;
    }
    double energy() const {
        double e=0;
        for(int i=0;i<N;++i) for(int j=0;j<i;++j){
            double r=r2(pos[i],pos[j]);
            if(r<6.25) e+=mp.deriv(r,mp.pair(pos[i].s,pos[j].s))[0];
        }
        return e;
    }
    void save(const std::string& file) const {
        std::ofstream f(file);
        f<<std::setprecision(17)<<N<<" "<<mp.n<<" "<<mp.rho<<" "<<acc<<" "<<swacc<<" "<<mc_err<<" "<<mc_energy<<"\n";
        for(auto a:pos) f<<a.x<<" "<<a.y<<" "<<a.s<<"\n";
        if(!f) throw std::runtime_error("cannot save "+file);
    }
    void load(const std::string& file) {
        std::ifstream f(file); int count=-1,n=-1; double rho=0;
        f>>count>>n>>rho>>acc>>swacc>>mc_err>>mc_energy;
        if(count!=N||n!=mp.n||rho!=mp.rho) throw std::runtime_error("sample mismatch "+file);
        for(auto& a:pos)f>>a.x>>a.y>>a.s;
        if(!f)throw std::runtime_error("bad sample "+file);
    }
};
// Local Verlet lists on reference positions. All actual particles are within
// pad of their references. Include another two pads and the largest trial
// displacement, so rejected moves and diameter exchanges are covered too.
struct MC {
    Sample &g;
    Random rng;
    vector<Point> ref;
    vector<vector<int>> nb,cells;
    double rad,step=0.15,ediff=0;
    int nc;
    static constexpr double pad=.22, dmax=.20;
    int cell(Point p) const {
        return std::min(nc-1,int(p.x*g.invL*nc))+nc*std::min(nc-1,int(p.y*g.invL*nc));
    }
    static void erase(vector<int>& q,int a){
        auto it=std::find(q.begin(),q.end(),a);
        if(it==q.end()) throw std::logic_error("bad list");
        *it=q.back();q.pop_back();
    }
    void insert(int i){
        int c=cell(ref[i]);
        for(int y=-1;y<=1;++y)for(int x=-1;x<=1;++x){
            int jcell=(c%nc+x+nc)%nc+nc*((c/nc+y+nc)%nc);
            for(int j:cells[jcell])if(g.r2(ref[i],ref[j])<rad*rad){
                nb[i].push_back(j);nb[j].push_back(i);
            }
        }
        cells[c].push_back(i);
    }
    MC(Sample& s,int seed):g(s),rng(uint64_t(seed)*2654435761ULL+1234567ULL),nb(g.N){
        int m=int(std::round(std::sqrt(g.N)));
        if(m*m!=g.N)throw std::invalid_argument("square particle count required");
        Vec sizes(g.N);
        for(int i=0;i<g.N;++i) {
            // Midpoint quantiles of p(s) proportional to s^{-3}, then mean one.
            sizes[i]=g.mp.n?1./std::sqrt(1.-(1.-.45*.45)*(i+.5)/g.N):double(i>=std::lround(.65*g.N));
        }
        if(g.mp.n){
            double avg=std::accumulate(sizes.begin(),sizes.end(),0.)/g.N;
            for(auto& d:sizes)d/=avg;
        }
        rad=(g.mp.n?1.25*sizes.back():2.5)+2*pad+1.415*dmax;
        nc=int(g.L/rad);
        if(nc<3)throw std::invalid_argument("box too small");
        cells.resize(nc*nc);
        for(int i=g.N-1;i>0;--i) std::swap(sizes[i],sizes[int((i+1)*uniform(rng))]);
        for(int i=0;i<g.N;++i) {
            g.pos[i]={(i%m+.46+.08*uniform(rng))*g.L/m,(i/m+.46+.08*uniform(rng))*g.L/m,sizes[i]};
        }
        ref=g.pos;
        for(int i=0;i<g.N;++i)insert(i);
    }
    template<int n> double translation(int i,double dx,double dy) const {
        auto a=g.pos[i];double de=0;
        for(int j:nb[i]) {
            auto b=g.pos[j];
            double x=g.mic(a.x-b.x),y=g.mic(a.y-b.y);
            double t0=x*x+y*y, t1=(x+dx)*(x+dx)+(y+dy)*(y+dy);
            if(n && t0>4.1 && t1>4.1)continue;
            auto p=g.mp.pair(a.s,b.s);
            de+=p.eps*(g.mp.reduced<n>(t1*p.invsig2)-g.mp.reduced<n>(t0*p.invsig2));
        }
        return de;
    }
    template<int n> double resize(int i,int skip) const {
        auto a=g.pos[i];double de=0;
        for(int j:nb[i]) {
            if(j==skip)continue;
            auto b=g.pos[j];
            double d=g.r2(a,b);
            if(d>4.1)continue;
            auto p=g.mp.pair(a.s,b.s),p2=g.mp.pair(g.pos[skip].s,b.s);
            de+=g.mp.reduced<n>(d*p2.invsig2)-g.mp.reduced<n>(d*p.invsig2);
        }
        return de;
    }
    template<int n> void run(double T,int sweeps){
        int nt=0,mt=0,ns=0,ms=0,nlast=0,mlast=0;
        double beta=1./T;
        for(int sw=0;sw<sweeps;++sw){
            for(int k=0;k<g.N;++k){
                int i=int(g.N*uniform(rng));
                if(n && uniform(rng)<.25){
                    int j=int((g.N-1)*uniform(rng)); j+=j>=i;
                    ++ns;
                    double d=resize<n>(i,j)+resize<n>(j,i);
                    if(d<=0 || uniform(rng)<std::exp(-beta*d)){
                        std::swap(g.pos[i].s,g.pos[j].s); ++ms; ediff+=d;
                    }
                }else{
                    double dx=step*(2*uniform(rng)-1),dy=step*(2*uniform(rng)-1);
                    double d=translation<n>(i,dx,dy);++nt;
                    if(d<=0 || uniform(rng)<std::exp(-beta*d)){
                        Point& a=g.pos[i];
                        a.x=g.wrap(a.x+dx); a.y=g.wrap(a.y+dy); ++mt; ediff+=d;
                        if(g.r2(a,ref[i])>pad*pad){
                            for(int j:nb[i])erase(nb[j],i);
                            nb[i].clear(); erase(cells[cell(ref[i])],i); ref[i]=a; insert(i);
                        }
                    }
                }
            }
            if(sw%25==24 && 2*sw<sweeps){
                step=std::clamp(step*std::exp((mt-mlast)/double(nt-nlast)-.4),.005,dmax);
                nlast=nt;mlast=mt;
            }
        }
        g.acc=double(mt)/nt;g.swacc=ns?double(ms)/ns:0.;
    }
    template<int n> void anneal(double T,int sweeps){
        // Temperatures and sweep counts from the deposited driver.
        run<n>(n?2.5:3.5,500);
        double ini=g.energy(); ediff=0;
        if(n){
            if(T<.80)run<n>(.80,200);
            if(T<.30)run<n>(.30,300);
            if(T<.16)run<n>(.16,400);
            if(T<.105)run<n>(.105,600);
            if(T<.065)run<n>(.065,800);
            if(T<.042)run<n>(.042,1000);
        }else{
            if(T<2.)run<n>(2.,300);
            if(T<1.2)run<n>(1.2,400);
            if(T<.8)run<n>(.8,600);
        }
        run<n>(T,sweeps);
        double fin=g.energy();
        g.mc_energy=fin/g.N;
        g.mc_err=std::abs(fin-ini-ediff)/g.N;
        if(!(g.mc_err<1e-8))throw std::runtime_error("MC energy mismatch");
    }
    void prepare(double Tp,int eq) {
        switch(g.mp.n){
            case 12: anneal<12>(Tp,eq); break;
            case 8: anneal<8>(Tp,eq); break;
            case 6: anneal<6>(Tp,eq); break;
            case 0: anneal<0>(Tp,eq); break;
            default: throw std::logic_error("bad exponent");
        }
    }
};
}
