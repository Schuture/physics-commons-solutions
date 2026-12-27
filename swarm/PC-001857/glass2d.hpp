#pragma once
// PC-001857. Self-contained replacement for the unavailable simulation header.
// Unit masses, k_B=1. x,y are Cartesian, with cell vectors (L,0),(gamma L,L).
// Coordinates may be unwrapped during AQS. Only the unloaded snapshot is saved.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace g2d {
using std::vector;
enum class ModelType : int { KA2D, KAWCA2D, PIPL2D, HARM2D };
struct Model {
    ModelType type;
    double rho, cutoff, max_diam;
    // Below cutoff add c0+c2*t+c4*t^2, t=(r/d_ij)^2, inside epsilon.
    double c0=0, c2=0, c4=0;
};
inline Model make_model(const std::string& name, double rho=-1) {
    Model m;
    if (name=="KA2D") m={ModelType::KA2D,1.2,2.5,1};
    else if (name=="KAWCA2D") m={ModelType::KAWCA2D,1.2,std::pow(2.,1./6),1};
    else if (name=="HARM2D") m={ModelType::HARM2D,.88,1,1.4};
    else if (name=="PIPL2D") m={ModelType::PIPL2D,1.,1.25,1.62};
    else throw std::invalid_argument("unknown model "+name);
    if (rho>0) m.rho=rho;
    if (m.type==ModelType::KAWCA2D) m.c0=1;
    // Subtract quadratic Taylor expansion in t at cutoff for C2 truncation.
    if (m.type==ModelType::KA2D || m.type==ModelType::PIPL2D) {
        double t=m.cutoff*m.cutoff, a=(m.type==ModelType::KA2D)?4.:1.;
        double v=a/std::pow(t,6), w=(a==4.?4./std::pow(t,3):0.);
        double f=v-w, fp=(-6*v+3*w)/t, fpp=(42*v-12*w)/(t*t);
        m.c4=-.5*fpp; m.c2=-fp+fpp*t; m.c0=-f+fp*t-.5*fpp*t*t;
    }
    return m;
}
inline double wrap(double x, double L) {return x-L*std::floor(x/L);}
inline void image(double& dx, double& dy, double L, double gamma) {
    double sy=L*std::nearbyint(dy/L);
    dy-=sy; dx-=gamma*sy;
    dx-=L*std::nearbyint(dx/L);
}
struct Param {double invd2, eps, rc2;};
struct Pair {int i,j; double shiftx,shifty; Param par;};
struct System {
    Model mp{};
    int N=0;
    double L=0, gamma=0, energy=0, sxy=0, sxx=0, syy=0, fmax=0;
    vector<double> x,y,sigma,fx,fy;
    vector<int> type;
    using RNG=std::mt19937_64;
    static double u01(RNG& r) {return (r()>>11)*0x1.0p-53;}
    void init_random(int n, Model m, RNG& r) {
        mp=m; N=n; L=std::sqrt(n/mp.rho); gamma=0;
        int l=std::lround(std::sqrt(n));
        if(l*l!=n || 2*(m.cutoff*m.max_diam+.4)>=L)
            throw std::invalid_argument("use a sufficiently large square particle count");
        x.resize(n); y.resize(n); fx.resize(n); fy.resize(n);
        sigma.resize(n); type.resize(n);
        for(int i=0;i<n;++i) {
            // Jittered square grid with a random assignment of diameters.
            x[i]=(i%l+.3+.4*u01(r))*L/l;
            y[i]=(i/l+.3+.4*u01(r))*L/l;
            if(m.type==ModelType::PIPL2D) {
                // Mid-quantiles of p(d) proportional to d^-3, mean one in continuum.
                constexpr double q=.449;
                sigma[i]=(.5*(1+q))/std::sqrt(1.-(1.-q*q)*(i+.5)/n);
            } else if(m.type==ModelType::HARM2D) sigma[i]=(i<n/2)?1.:1.4;
            else sigma[i]=(i<std::lround(.65*n))?1.:.88;
        }
        for(int i=n-1;i>0;--i) std::swap(sigma[i],sigma[int((i+1)*u01(r))]);
        for(int i=0;i<n;++i) type[i]=(m.type!=ModelType::PIPL2D && sigma[i]!=1.);
    }
    Param params(double a,double b) const {
        double d,e=1;
        if(mp.type==ModelType::PIPL2D) d=.5*(a+b)*(1-.2*std::abs(a-b));
        else if(mp.type==ModelType::HARM2D) d=.5*(a+b);
        else if(a!=b) {d=.8; e=1.5;}
        else {d=a; if(a!=1.) e=.5;}
        return {1./(d*d),e,(mp.cutoff*d)*(mp.cutoff*d)};
    }
    // Return pair energy. Force on i is k*(r_i-r_j) using the selected image.
    template<ModelType kind, bool want_energy=true>
    inline double kernel(double r2, const Param& p, double& k) const {
        double t=r2*p.invd2;
        if constexpr (kind==ModelType::HARM2D) {
            double z=std::sqrt(t);
            k=(1./z-1.)*p.invd2;
            if constexpr (want_energy) return .5*(1.-z)*(1.-z);
        } else {
            double it=1./t, inv6=it*it*it;
            if constexpr (kind==ModelType::PIPL2D) {
                double inv12=inv6*inv6;
                k=(12*inv12*it-2*mp.c2-4*mp.c4*t)*p.invd2;
                if constexpr (want_energy) return inv12+mp.c0+t*(mp.c2+t*mp.c4);
            } else {
                k=p.eps*p.invd2*(24*inv6*(2*inv6-1)*it-2*mp.c2-4*mp.c4*t);
                if constexpr (want_energy) return p.eps*(4*inv6*(inv6-1)+mp.c0+t*(mp.c2+t*mp.c4));
            }
        }
        return 0.;
    }
    double pair_energy(double r2,const Param& p) const {
        if (r2>=p.rc2) return 0.;
        if (r2<1.e-12) return 1.e100;
        double k;
        if(mp.type==ModelType::HARM2D) return kernel<ModelType::HARM2D>(r2,p,k);
        if(mp.type==ModelType::PIPL2D) return kernel<ModelType::PIPL2D>(r2,p,k);
        return kernel<ModelType::KA2D>(r2,p,k);
    }

    // For a fixed box, Verlet pairs retain the same periodic images until a rebuild.
    // A shear step or new minimization always starts from a fresh list.
    vector<Pair> pairs;
    vector<double> xr,yr;
    static constexpr double skin=.18;
    void build_list() {
        xr=x; yr=y;
        pairs.clear();
        double cut=mp.cutoff*mp.max_diam+skin, max2=cut*cut;
        for(int i=0;i<N;++i) for(int j=0;j<i;++j) {
            double dy=y[i]-y[j], sy=L*std::nearbyint(dy/L);
            dy-=sy;
            if (std::abs(dy)>=cut) continue;
            double dx=x[i]-x[j], sx=gamma*sy;
            sx+=L*std::nearbyint((dx-sx)/L); dx-=sx;
            double r2=dx*dx+dy*dy;
            if(r2>=max2) continue;
            auto p=params(sigma[i],sigma[j]);
            double rlist=std::sqrt(p.rc2)+skin;
            if(r2<rlist*rlist) pairs.push_back({i,j,sx,sy,p});
        }
    }
    template<ModelType kind, bool full> inline void force_list() {
        std::fill(fx.begin(),fx.end(),0.); std::fill(fy.begin(),fy.end(),0.);
        energy=sxy=sxx=syy=0.;
        for(const Pair& a:pairs) {
            int i=a.i,j=a.j;
            double dx=x[i]-x[j]-a.shiftx, dy=y[i]-y[j]-a.shifty, r2=dx*dx+dy*dy;
            if(r2>=a.par.rc2) continue;
            double k, u=kernel<kind,full>(r2,a.par,k);
            double f1=k*dx, f2=k*dy;
            fx[i]+=f1; fx[j]-=f1; fy[i]+=f2; fy[j]-=f2;
            if constexpr (full) {
                energy+=u; sxy-=f1*dy; sxx-=f1*dx; syy-=f2*dy;
            }
        }
        if constexpr (full) {
            sxx/=L*L; syy/=L*L; sxy/=L*L;
            double max2=0;
            for(int i=0;i<N;++i) max2=std::max(max2,fx[i]*fx[i]+fy[i]*fy[i]);
            fmax=std::sqrt(max2);
        }
    }
    template<bool full> void eval() {
        if(mp.type==ModelType::HARM2D) force_list<ModelType::HARM2D,full>();
        else if(mp.type==ModelType::PIPL2D) force_list<ModelType::PIPL2D,full>();
        else force_list<ModelType::KA2D,full>();
    }
    void compute_forces() {build_list(); eval<true>();}

    // Metropolis translations with a cell list at zero shear. For a diameter swap
    // the i,j pair is invariant, so omit it in both local energy differences.
    void equilibrate_mc(double T,int sweeps,double pswap,double step,RNG& r) {
        if (gamma!=0 || T<=0 || (pswap>0 && mp.type!=ModelType::PIPL2D))
            throw std::invalid_argument("invalid MC stage");
        int nc=int(L/(mp.cutoff*mp.max_diam+step));
        if(nc<3) throw std::invalid_argument("small box in MC");
        vector<int> head(nc*nc,-1), next(N,-1), prev(N,-1);
        auto cell=[&](double xx,double yy){return int(xx*nc/L)+nc*int(yy*nc/L);};
        auto insert=[&](int i,int c){
            prev[i]=-1; next[i]=head[c]; if(head[c]!=-1) prev[head[c]]=i; head[c]=i;
        };
        for(int i=0;i<N;++i) insert(i,cell(x[i],y[i]));
        vector<std::array<int,9>> around(nc*nc);
        for(int c=0;c<nc*nc;++c) {
            int n=0;
            for(int dy=-1;dy<=1;++dy) for(int dx=-1;dx<=1;++dx)
                around[c][n++]=(c%nc+dx+nc)%nc + nc*((c/nc+dy+nc)%nc);
        }
        auto delta=[&](int i,int skip,double dx,double dy,double d){
            double du=0.;
            for(int c:around[cell(x[i],y[i])]) for(int j=head[c]; j>=0; j=next[j]) {
                if(i==j || j==skip) continue;
                double a=x[i]-x[j], b=y[i]-y[j];
                a-=L*std::nearbyint(a/L); b-=L*std::nearbyint(b/L);
                auto p=params(sigma[i],sigma[j]);
                du-=pair_energy(a*a+b*b,p);
                a+=dx; b+=dy;
                if(skip>=0) p=params(d,sigma[j]);
                du+=pair_energy(a*a+b*b,p);
            }
            return du;
        };
        auto accept=[&](double du){return du<=0 || u01(r)<std::exp(-du/T);};
        for(int a=0;a<sweeps*N;++a) {
            int i=int(N*u01(r));
            if(pswap>0 && u01(r)<pswap) {
                int j=int(N*u01(r)); if(j==i) continue;
                double du=delta(i,j,0,0,sigma[j])+delta(j,i,0,0,sigma[i]);
                if(accept(du)) std::swap(sigma[i],sigma[j]);
            } else {
                double dx=step*(2*u01(r)-1),dy=step*(2*u01(r)-1);
                if(accept(delta(i,-1,dx,dy,sigma[i]))) {
                    int c=cell(x[i],y[i]);
                    x[i]=wrap(x[i]+dx,L); y[i]=wrap(y[i]+dy,L);
                    int c2=cell(x[i],y[i]);
                    if(c2!=c) {
                        if(prev[i]!=-1) next[prev[i]]=next[i]; else head[c]=next[i];
                        if(next[i]!=-1) prev[next[i]]=prev[i];
                        insert(i,c2);
                    }
                }
            }
        }
    }
    // Remove very close overlaps with a short auxiliary soft repulsion before MC.
    void soft_relax(int n) {
        Model saved=mp;
        mp=make_model("HARM2D"); mp.max_diam=saved.max_diam;
        for(int s=0;s<n;++s) {
            if(s%5==0) build_list();
            eval<false>();
            for(int i=0;i<N;++i) {
                double c=.015/std::sqrt(std::max(.01,fx[i]*fx[i]+fy[i]*fy[i]));
                x[i]+=c*fx[i]; y[i]+=c*fy[i];
            }
        }
        for(int i=0;i<N;++i) {x[i]=wrap(x[i],L); y[i]=wrap(y[i],L);}
        mp=saved;
    }
    void apply_affine_shear(double dg) {
        for(int i=0;i<N;++i) x[i]+=dg*y[i];
        gamma+=dg;
    }
    // FIRE, velocity Verlet with unit masses. Restart on nonpositive power.
    // All endpoints must converge, including every strain-reversal branch.
    int minimize_fire(double tol,int maxit=120000) {
        double dtmax=(mp.type==ModelType::HARM2D)? .52 :
                     (mp.type==ModelType::PIPL2D)? .043 : .018;
        double dt=dtmax*.25, alpha=.1;
        vector<double> vx(N),vy(N);
        int npos=0;
        build_list(); eval<false>();
        for(int it=1;it<=maxit;++it) {
            double maxmove=0;
            for(int i=0;i<N;++i) {
                vx[i]+=.5*dt*fx[i]; vy[i]+=.5*dt*fy[i];
                double dx=dt*vx[i],dy=dt*vy[i],d2=dx*dx+dy*dy;
                if(d2>.0025) {
                    double h=.05/std::sqrt(d2);
                    dx*=h; dy*=h; vx[i]*=h; vy[i]*=h;
                }
                x[i]+=dx; y[i]+=dy;
                double a=x[i]-xr[i],b=y[i]-yr[i];
                maxmove=std::max(maxmove,a*a+b*b);
            }
            if(maxmove>=skin*skin*.25) build_list();
            eval<false>();
            double f2=0,v2=0,power=0,mx=0;
            for(int i=0;i<N;++i) {
                double a=fx[i]*fx[i]+fy[i]*fy[i]; f2+=a; mx=std::max(a,mx);
                vx[i]+=.5*dt*fx[i]; vy[i]+=.5*dt*fy[i];
                v2+=vx[i]*vx[i]+vy[i]*vy[i]; power+=vx[i]*fx[i]+vy[i]*fy[i];
            }
            if(!std::isfinite(f2+v2)) throw std::runtime_error("nonfinite FIRE state");
            if(mx<=tol*tol) {eval<true>(); return it;}
            if(power>0) {
                double c=alpha*std::sqrt(v2/f2);
                for(int i=0;i<N;++i) {
                    vx[i]=(1.-alpha)*vx[i]+c*fx[i];
                    vy[i]=(1.-alpha)*vy[i]+c*fy[i];
                }
                if(++npos>5) {dt=std::min(dtmax,dt*1.1); alpha*=.99;}
            } else {
                npos=0; dt*=.5; alpha=.1;
                std::fill(vx.begin(),vx.end(),0.); std::fill(vy.begin(),vy.end(),0.);
            }
            if(it%20000==0) dtmax*=.8;
        }
        eval<true>();
        std::cerr<<"FIRE residual "<<fmax<<" at strain "<<gamma<<std::endl;
        throw std::runtime_error("FIRE iteration limit");
    }
    void save_config(const std::string& path) const {
        static_assert(sizeof(int)==4 && sizeof(double)==8);
        std::ofstream f(path,std::ios::binary);
        f.exceptions(std::ios::failbit|std::ios::badbit);
        int kind=int(mp.type);
        f.write((const char*)&N,4); f.write((const char*)&kind,4);
        f.write((const char*)&L,8); f.write((const char*)&gamma,8);
        for(auto a:{&x,&y,&sigma}) f.write((const char*)a->data(),N*8);
        f.write((const char*)type.data(),N*4);
    }
};
} // namespace g2d
