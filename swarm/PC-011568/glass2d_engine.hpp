#pragma once
// Independent replacement for the unavailable engine. Fixed-cell Hessian solves
// use a sparse Cholesky factor. LAPACK is used for small dense subproblems.
#include "preparation.hpp"
#include <cassert>
#include <complex>
#include <tuple>
#include <limits>
extern "C" {
void dpotrf_(const char*, const int*, double*, const int*, int*);
void dpotrs_(const char*, const int*, const int*, const double*, const int*, double*, const int*, int*);
void dsyev_(const char*, const char*, const int*, double*, const int*, double*, double*, const int*, int*);
void dgemv_(const char*, const int*, const int*, const double*,const double*,const int*,const double*,const int*,const double*,double*,const int*);
}
namespace g2d {
constexpr double pi=3.14159265358979323846;
inline double dot(const Vec& a,const Vec& b){
    double s=0;
    for(size_t j=0;j<a.size();++j)s+=a[j]*b[j];
    return s;
}
inline double norm(const Vec& a){return std::sqrt(dot(a,a));}
inline double maximum(const Vec& v){
    double s=0;
    for(double a:v)s=std::max(s,std::abs(a));
    return s;
}
inline void scale(Vec& v,double q){for(double& a:v)a*=q;}
inline void center(Vec& v){
    double x=0,y=0;
    for(size_t i=0;i<v.size();i+=2){x+=v[i];y+=v[i+1];}
    x*=2./v.size();y*=2./v.size();
    for(size_t i=0;i<v.size();i+=2){v[i]-=x;v[i+1]-=y;}
}
inline Vec symmetric_eig(Vec& a,int n){
    int lwork=64*n,info=0;
    Vec w(n),work(lwork);
    dsyev_("V","L",&n,a.data(),&n,w.data(),work.data(),&lwork,&info);
    if(info)throw std::runtime_error("eigensolve failed");
    return w;
}
// Particle indices are zero-based. The pair Hessian is [[a,b],[b,c]].
struct Bond {
    int i,j;
    double x,y,ux,uy,a,b,c,d; // x,y are R_i - R_j, d=V'/r.
};
inline void scatter(Vec& v,int i,int j,double x,double y){
    v[2*i]+=x; v[2*i+1]+=y; v[2*j]-=x; v[2*j+1]-=y;
}
inline void apply(const vector<Bond>& bonds,const Vec& z,Vec& out){
    out.assign(z.size(),0.);
    for(const auto& q:bonds){
        double x=z[2*q.i]-z[2*q.j],y=z[2*q.i+1]-z[2*q.j+1];
        scatter(out,q.i,q.j,q.a*x+q.b*y,q.b*x+q.c*y);
    }
}
// Particles are ordered by greedy minimum degree on the 2x2 block graph.
// Remove only the final particle (translation gauge). On centered RHSs,
// recentering the solution gives the unpinned H^+ action. No diagonal shift.
struct Factor {
    struct Column {vector<int> row; Vec v; double inv;};
    vector<Column> cols;
    vector<int> perm;
    double minpivot=0;
    bool factor(int N,const vector<Bond>& bonds) {
        const int n=N-1,m=2*n,blocks=(n+63)/64;
        using Word=uint64_t;
        vector<Word> adj(size_t(n)*blocks);
        vector<int> deg(n);
        auto mark=[&](int i,int j){ adj[size_t(i)*blocks+j/64]|=Word(1)<<(j%64); ++deg[i]; };
        for(const Bond& q:bonds)if(q.i<n && q.j<n){mark(q.i,q.j);mark(q.j,q.i);}
        vector<vector<int>> fill(n);
        perm.assign(N,2*n);
        for(int k=0;k<n;++k){
            int j=int(std::min_element(deg.begin(),deg.end())-deg.begin());
            perm[j]=2*k;deg[j]=N+1;
            Word* r=&adj[size_t(j)*blocks];
            auto& list=fill[k];
            for(int b=0;b<blocks;++b)for(Word a=r[b];a;a&=a-1)
                list.push_back(b*64+__builtin_ctzll(a));
            for(int l:list){
                Word* t=&adj[size_t(l)*blocks];
                t[j/64]&=~(Word(1)<<(j%64));
                int ct=0;
                for(int b=0;b<blocks;++b){t[b]|=r[b];ct+=__builtin_popcountll(t[b]);}
                t[l/64]&=~(Word(1)<<(l%64));
                deg[l]=ct-1;
            }
        }
        cols.clear();cols.resize(m);
        vector<vector<std::pair<int,int>>> back(m);
        for(int k=0;k<n;++k){
            auto& list=fill[k];
            for(int& i:list)i=perm[i];
            std::sort(list.begin(),list.end());
            for(int j=2*k;j<=2*k+1;++j){
                auto& col=cols[j];
                col.row.reserve(2*list.size()+1);
                if(j%2==0)col.row.push_back(j+1);
                for(int i:list){col.row.push_back(i);col.row.push_back(i+1);}
                for(int t=0;t<int(col.row.size());++t)back[col.row[t]].emplace_back(j,t);
                col.v.assign(col.row.size(),0.);
            }
        }
        Vec diag(m),work(m);
        auto add=[&](int j,int i,double a){
            auto& col=cols[j];
            size_t t=std::lower_bound(col.row.begin(),col.row.end(),i)-col.row.begin();
            assert(t<col.row.size() && col.row[t]==i);
            col.v[t]+=a;
        };
        for(auto& q:bonds){
            int i=perm[q.i],j=perm[q.j]; if(i>j)std::swap(i,j);
            for(int h:{i,j})if(h<m){diag[h]+=q.a;diag[h+1]+=q.c;add(h,h+1,q.b);}
            if(j<m){add(i,j,-q.a);add(i,j+1,-q.b);add(i+1,j,-q.b);add(i+1,j+1,-q.c);}
        }
        minpivot=std::numeric_limits<double>::infinity();
        for(int i=0;i<m;++i){
            auto& col=cols[i];
            for(size_t k=0;k<col.row.size();++k)work[col.row[k]]=col.v[k];
            double d=diag[i];
            for(auto [j,t]:back[i]){
                const auto& p=cols[j];
                double a=p.v[t];
                d-=a*a;
                for(size_t k=t+1;k<p.row.size();++k)work[p.row[k]]-=a*p.v[k];
            }
            if(!(d>0))return false;
            minpivot=std::min(minpivot,d);
            col.inv=1./std::sqrt(d);
            for(size_t k=0;k<col.row.size();++k)col.v[k]=work[col.row[k]]*col.inv;
        }
        return true;
    }
    void solve(const Vec& f,Vec& z) const {
        int m=int(cols.size());
        Vec w(m);
        for(int i=0;i<m/2;++i){w[perm[i]]=f[2*i];w[perm[i]+1]=f[2*i+1];}
        for(int j=0;j<m;++j){
            auto& c=cols[j];
            double v=w[j]*=c.inv;
            for(size_t k=0;k<c.row.size();++k)w[c.row[k]]-=v*c.v[k];
        }
        for(int j=m-1;j>=0;--j){
            auto& c=cols[j];
            double a=w[j];
            for(size_t k=0;k<c.row.size();++k)a-=c.v[k]*w[c.row[k]];
            w[j]=a*c.inv;
        }
        z.assign(m+2,0.);
        for(int i=0;i<m/2;++i){z[2*i]=w[perm[i]];z[2*i+1]=w[perm[i]+1];}
        center(z);
    }
};
struct Candidate {int i,j; Pair param;};
// Short Verlet list rebuilt after motion > skin/2, never relying on MC lists.
struct Glass2D: Sample {
    using Sample::Sample;
    vector<Bond> bonds;
    vector<Candidate> pairs;
    vector<Point> ref;
    Factor factor;
    Vec force;
    double eis=0,fmax=0;
    int nfire=0,nnewton=0;
    static constexpr double skin=.30;
    void neighbors(){
        pairs.clear(); ref=pos;
        int nc=int(L/(std::sqrt(mp.cut2)*(mp.n?1.62:1.)+skin));
        if(nc<3)throw std::invalid_argument("too small for cells");
        vector<vector<int>> cell(nc*nc);
        for(int i=0;i<N;++i){
            int cx=std::min(nc-1,int(pos[i].x*invL*nc)),cy=std::min(nc-1,int(pos[i].y*invL*nc));
            for(int u=-1;u<=1;++u)for(int v=-1;v<=1;++v) {
                int c=(cx+u+nc)%nc+nc*((cy+v+nc)%nc);
                for(int j:cell[c]){
                    Pair p=mp.pair(pos[i].s,pos[j].s);
                    double rr=std::sqrt(mp.cut2/p.invsig2)+skin;
                    if(r2(pos[i],pos[j])<rr*rr)pairs.push_back({i,j,p});
                }
            }
            cell[cx+nc*cy].push_back(i);
        }
    }
    double evaluate(bool with_h){
        if(ref.empty()) neighbors();
        else for(int i=0;i<N;++i) if(r2(pos[i],ref[i])>.25*skin*skin){neighbors();break;}
        force.assign(2*N,0.); if(with_h)bonds.clear();
        double e=0;
        for(auto& p:pairs){
            auto& a=pos[p.i];auto& b=pos[p.j];
            double x=mic(a.x-b.x),y=mic(a.y-b.y),r=x*x+y*y;
            if(r*p.param.invsig2>=mp.cut2)continue;
            auto [u,d,h]=mp.deriv(r,p.param);
            e+=u;scatter(force,p.i,p.j,-d*x,-d*y);
            if(with_h){
                double ir=1./std::sqrt(r),ux=x*ir,uy=y*ir;
                bonds.push_back({p.i,p.j,x,y,ux,uy,d+h*ux*ux,h*ux*uy,d+h*uy*uy,d});
            }
        }
        fmax=maximum(force);
        return e;
    }
    void move(const Vec& z,double dt){
        for(int i=0;i<N;++i){pos[i].x=wrap(pos[i].x+dt*z[2*i]);pos[i].y=wrap(pos[i].y+dt*z[2*i+1]);}
    }
    bool minimize(double tol=1e-10,bool late=false){
        double dtmax=mp.n?.032:.012,dt=.15*dtmax,alpha=.1;
        int positive=0,last_try=-1;
        Vec v(2*N),z;
        evaluate(false);
        for(nfire=0;nfire<30000;++nfire){
            if(fmax<(late?1e-5:.002) && nfire>last_try){
                // Use Newton steps only with positive curvature and a small displacement.
                for(int it=0;it<6;++it){
                    eis=evaluate(true)/N;
                    if(!factor.factor(N,bonds))break;
                    if(fmax<=tol)return true;
                    factor.solve(force,z);
                    if(maximum(z)>.05)break;
                    move(z,1.);++nnewton;
                }
                last_try=nfire+(late?800:80);
                evaluate(false);
                std::fill(v.begin(),v.end(),0.);
            }
            // Velocity Verlet, checking power *after* both half kicks.
            for(int i=0;i<2*N;++i)v[i]+=.5*dt*force[i];
            move(v,std::min(dt,.05/maximum(v)));
            evaluate(false);
            double vv=0,ff=0,p=0;
            for(int i=0;i<2*N;++i){
                v[i]+=.5*dt*force[i];p+=v[i]*force[i];vv+=v[i]*v[i];ff+=force[i]*force[i];
            }
            if(p>0){
                double t=alpha*std::sqrt(vv/ff);
                for(int i=0;i<2*N;++i)v[i]=(1.-alpha)*v[i]+t*force[i];
                if(++positive>5){dt=std::min(dtmax,dt*1.1);alpha*=.99;}

            }else{
                dt*=.5;alpha=.1;positive=0;std::fill(v.begin(),v.end(),0.);
            }
        }
        return false;
    }
};
struct Elastic {
    Vec xy,pu,vol; // simple shear, area-preserving pure shear, dilation
    double Gxy=0,Gpu=0,Gbh=0,Grel=0,K=0,Gcross=0,minEH=0,P=0,vT=0,vL=0,res=0;
    explicit Elastic(const Glass2D& g){
        xy.resize(2*g.N);pu.resize(2*g.N);vol.resize(2*g.N);
        double A=g.L*g.L;
        auto quadratic=[](const Bond& b,double x,double y,double u,double v){
            return x*(b.a*u+b.b*v)+y*(b.b*u+b.c*v);
        };
        for(const auto& b:g.bonds){
            double x=b.x,y=b.y;
            P-=.5*b.d*(x*x+y*y);
            Gbh+=quadratic(b,y,0,y,0);
            Gpu+=.25*(quadratic(b,x,-y,x,-y)+b.d*(x*x+y*y));
            // Cross term of exp(e/2 diag(1,-1)) applied after simple shear.
            Gcross+=.5*(quadratic(b,y,0,x,-y)+b.d*x*y);
            K+=.25*(quadratic(b,x,y,x,y)-b.d*(x*x+y*y));
            auto add=[&](Vec& v,double u,double w){
                scatter(v,b.i,b.j,-b.a*u-b.b*w,-b.b*u-b.c*w);
            };
            add(xy,y,0);add(pu,x*.5,-y*.5);add(vol,x*.5,y*.5);
        }
        center(xy);center(pu);center(vol);
        Vec z,h;
        auto solve=[&](const Vec& f){
            g.factor.solve(f,z);apply(g.bonds,z,h);
            for(size_t i=0;i<f.size();++i) h[i]-=f[i];
            res=std::max(res,norm(h)/norm(f));
            return dot(f,z);
        };
        P/=A;Gbh/=A;
        Grel=solve(xy)/A;Gxy=Gbh-Grel;
        Gcross=(Gcross-dot(pu,z))/A;
        Gpu=(Gpu-solve(pu))/A;
        K=(K-solve(vol))/A;
        minEH=.5*(Gxy+Gpu-std::hypot(Gxy-Gpu,2*Gcross));
        vT=std::sqrt(std::max(0.,Gxy/g.mp.rho));
        vL=std::sqrt(std::max(0.,(K+Gxy)/g.mp.rho));
    }
    bool good() const {return minEH>0. && K>0. && res<1e-7;}
};
}

namespace g2d {
// The cubic bond map w=D^T(Dz)^3 for radial relative displacements.
inline double phm_map(const vector<Bond>& bonds,const Vec& z,Vec& w){
    w.assign(z.size(),0.);
    double s=0.;
    for(auto& b:bonds){
        double a=b.ux*(z[2*b.i]-z[2*b.j])+b.uy*(z[2*b.i+1]-z[2*b.j+1]);
        double c=a*a*a;
        s+=a*c;scatter(w,b.i,b.j,b.ux*c,b.uy*c);
    }
    return s;
}
inline double effective_N(const Vec& z){
    double q=0;
    for(size_t i=0;i<z.size();i+=2){double p=z[i]*z[i]+z[i+1]*z[i+1];q+=p*p;}
    return 1./q;
}
struct Mode {
    Vec z;
    double omega,neff,cost,gn;
    int seed,it;
};
struct Search {
    vector<Mode> modes;
    int nfail=0,nsolve=0,nearly=0,nconv=0,nunique=0;
    // One local initializer per grid point. In this phase only, particles
    // outside R are clamped. They are represented by a zero ghost vector.
    static Vec cavity(const Glass2D& g,double cx,double cy,double R){
        vector<int> ix(g.N,-1),which;
        Point p{cx,cy,0.};
        for(int i=0;i<g.N;++i) if(g.r2(g.pos[i],p)<R*R){
            ix[i]=int(which.size());which.push_back(i);
        }
        int n=int(which.size()),m=2*n,info=0,one=1;
        if(n<2)throw std::runtime_error("empty cavity");
        Vec h(m*m),z(m+2),w;
        vector<Bond> local;
        double near=1e100;
        Bond start{};
        auto block=[&](int i,int j,double s,const Bond& b){
            int off=2*i+m*2*j;
            h[off]+=s*b.a;h[off+1]+=s*b.b;h[off+m]+=s*b.b;h[off+m+1]+=s*b.c;
        };
        for(auto& q:g.bonds){
            int i=ix[q.i],j=ix[q.j]; if(i<0 && j<0)continue;
            if(i>=0)block(i,i,1.,q);
            if(j>=0)block(j,j,1.,q);
            if(i>=0 && j>=0){
                block(i,j,-1.,q);block(j,i,-1.,q);
                Point mid{g.pos[q.i].x-.5*q.x,g.pos[q.i].y-.5*q.y,0.};
                double d=g.r2(mid,p);
                if(d<near){near=d;start=q;start.i=i;start.j=j;}
            }
            local.push_back(q);local.back().i=i<0?n:i;local.back().j=j<0?n:j;
        }
        if(!(near<1e99))throw std::runtime_error("no interior bond");
        dpotrf_("L",&m,h.data(),&m,&info);
        if(info)throw std::runtime_error("cavity Cholesky failed");
        scatter(z,start.i,start.j,start.ux,start.uy);
        for(int it=0;it<8;++it){
            dpotrs_("L",&m,&one,h.data(),&m,z.data(),&m,&info);
            if(info)throw std::runtime_error("cavity solve failed");
            scale(z,1./norm(z));
            if(it<7){phm_map(local,z,w);z.swap(w);z[m]=z[m+1]=0.;}
        }
        Vec a(2*g.N);
        for(int i=0;i<n;++i){a[2*which[i]]=z[2*i];a[2*which[i]+1]=z[2*i+1];}
        center(a);scale(a,1./norm(a));return a;
    }
    Search(const Glass2D& g,int grid,double radius,double dedup,double tol,double omega_max){
        vector<Mode> raw;
        for(int iy=0;iy<grid;++iy)for(int ix=0;ix<grid;++ix){
            Vec z=cavity(g,(ix+.5)*g.L/grid,(iy+.5)*g.L/grid,radius);
            Vec w,hz;
            phm_map(g.bonds,z,w);
            bool done=false;
            for(int it=1;it<=100;++it){
                ++nsolve;g.factor.solve(w,z);
                double fac=1./norm(z);
                scale(z,fac);
                if(it==1 || it%3==0){
                    // Only skip an effectively identical iterate. The final
                    // 0.5 overlap rule is applied separately, in frequency order.
                    for(auto& r:raw)if(std::abs(dot(r.z,z))>0.99999){
                        done=true;++nearly;break;
                    }
                    if(done)break;
                }
                // H z = fac * w_previous. Recompute the true residual before saving.
                hz=w;scale(hz,fac);
                double q=phm_map(g.bonds,z,w),lambda=dot(hz,z);
                auto residual=[&](){
                    double r=0,h=0;
                    for(size_t k=0;k<z.size();++k){
                        double a=hz[k]-w[k]*(lambda/q);r+=a*a;h+=hz[k]*hz[k];
                    }
                    return std::sqrt(r/h);
                };
                if(residual()<=tol){
                    apply(g.bonds,z,hz);
                    lambda=dot(hz,z);double err=residual();
                    if(err>tol)continue;
                    double ne=effective_N(z);
                    if(!(lambda>0 && q>0 && err<=tol))throw std::runtime_error("invalid mode");
                    raw.push_back({std::move(z),std::sqrt(lambda),ne,lambda*lambda/q,err,iy*grid+ix,it});
                    ++nconv;done=true;break;
                }
            }
            if(!done)++nfail;
        }
        std::stable_sort(raw.begin(),raw.end(),[](const Mode& a,const Mode& b){return a.omega<b.omega;});
        for(auto& r:raw){
            bool repeat=false;
            for(auto& z:modes)if(std::abs(dot(r.z,z.z))>dedup){repeat=true;break;}
            if(!repeat)modes.push_back(std::move(r));
        }
        nunique=int(modes.size());
        // The frequency limit affects only the final, sorted output list.
        while(!modes.empty() && modes.back().omega>omega_max)modes.pop_back();
    }
};
}
namespace g2d {
// Low spectrum of H via the inverse on the zero-mean subspace. Double
// reorthogonalization, then direct residual checks on the returned Ritz pairs.
struct Harmonic {double omega,xy,pu,neff,residual;};
inline vector<Harmonic> spectrum(const Glass2D& g,const Elastic& e,int keep,int m){
    int dim=2*g.N,inc=1;
    if(m>=dim-2 || keep>=m)throw std::invalid_argument("subspace dimension");
    Vec q(size_t(dim)*m),z(dim),w(dim),work(m),t(m*m);
    Random rng(360641);
    for(double& a:z)a=uniform(rng)-.5;
    center(z);scale(z,1./norm(z));
    double one=1.,neg=-1.,zero=0.;
    for(int j=0;j<m;++j){
        std::copy(z.begin(),z.end(),q.begin()+size_t(j)*dim);
        g.factor.solve(z,w);
        int k=j+1;
        for(int r=0;r<2;++r){
            dgemv_("T",&dim,&k,&one,q.data(),&dim,w.data(),&inc,&zero,work.data(),&inc);
            for(int l=0;l<k;++l)t[j+l*m]+=work[l];
            dgemv_("N",&dim,&k,&neg,q.data(),&dim,work.data(),&inc,&one,w.data(),&inc);
        }
        center(w);scale(w,1./norm(w));w.swap(z);
    }
    auto mu=symmetric_eig(t,m);
    vector<Harmonic> out;
    for(int k=0;k<keep;++k){
        int p=m-1-k;
        double lam=1./mu[p];
        dgemv_("N",&dim,&m,&one,q.data(),&dim,t.data()+p*m,&inc,&zero,z.data(),&inc);
        apply(g.bonds,z,w);
        for(int i=0;i<dim;++i)w[i]-=lam*z[i];
        out.push_back({std::sqrt(lam),dot(e.xy,z),dot(e.pu,z),effective_N(z),norm(w)/lam});
    }
    return out;
}
inline vector<Harmonic> low_modes(const Glass2D& g,const Elastic& e,int k){
    for(int m=2*k+32;m<=6*k+150;m+=k+24){
        auto r=spectrum(g,e,k,m);
        bool good=true;
        for(auto& b:r)if(!(b.residual<1e-7))good=false;
        if(good)return r;
    }
    throw std::runtime_error("Ritz residual too large");
}
// The deposited broadening convention. Only the scalar resolvent is required.
// No individual poles are identified from this three-term recursion.
struct Response {
    Vec a,b2;
    double weight;
    Response(const Glass2D& g,Vec z,int m){
        weight=dot(z,z)/g.N;
        scale(z,1./norm(z));
        Vec prev(z.size()),w;
        double b=0;
        for(int j=0;j<m;++j){
            apply(g.bonds,z,w);
            double d=dot(z,w);
            a.push_back(d);b2.push_back(b*b);
            for(size_t k=0;k<w.size();++k)w[k]-=d*z[k]+b*prev[k];
            center(w); b=norm(w);
            if(b<1e-15)throw std::runtime_error("Lanczos breakdown");
            scale(w,1./b);prev.swap(z);z.swap(w);
        }
    }
    double im(double omega,double eta,int m) const {
        using C=std::complex<double>;
        C z=C(omega,eta)*C(omega,eta),r=0.;
        for(int j=m-1;j>=0;--j)r=1./(a[j]-z-(j==m-1?0.:b2[j+1])*r);
        return weight*r.imag();
    }
};
} // namespace g2d
