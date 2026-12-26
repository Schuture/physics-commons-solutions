// Positive controls for the finite-cluster sensitivity of the original labels.
// Use the same SimBox, classifiers, site masks and enrichment code as the FFS runs.
#define ICE0_LIBRARY
#include "../water_ice0.cpp"

using Point = std::array<double,3>;
using Cloud = std::vector<Point>;
using Edge = std::pair<int,int>;
using Edges = std::vector<Edge>;
using namespace std;
namespace fs = std::filesystem;

static constexpr double cutoff = 3.5;
static constexpr double dt = .005;
static constexpr int sizes[] = {12,20,30,40,80};
static const string phases[] = {"I0","Ic","Ih","I0_on_Ic"};
static constexpr int anchor = 64;
static constexpr int N = 1000;
static constexpr int reps = 3;

static void require(bool test, const char *message) {
    if (!test) throw runtime_error(message);
}
static double d2(Point a, Point b = {0,0,0}) {
    double q = 0;
    for (int k=0;k<3;++k) q += (a[k]-b[k])*(a[k]-b[k]);
    return q;
}

static double r2(const SimBox &b, int i, int j) {
    double x=b.x[i]-b.x[j], y=b.y[i]-b.y[j], z=b.z[i]-b.z[j];
    b.min_img(x,y,z);
    return x*x+y*y+z*z;
}

// The one-cell ice-0 data are from GenIce2 lattices/ice0.py (see README).
static SimBox cell(const string &phase, const string &filename) {
    SimBox c;
    if (phase=="Ic") c.build_Ic(1,1,1);
    else if (phase=="Ih") c.build_Ih(1,1,1);
    else c.load_xyz_box(filename);
    return c;
}

static SimBox tiled(const SimBox &c, int nx, int ny, int nz) {
    SimBox b;
    b.resize(nx*ny*nz*c.N);
    b.Lx=nx*c.Lx; b.Ly=ny*c.Ly; b.Lz=nz*c.Lz;
    int i=0;
    for (int x=0;x<nx;++x) for (int y=0;y<ny;++y) for (int z=0;z<nz;++z)
        for (int j=0;j<c.N;++j) {
            b.x[i]=c.x[j]+x*c.Lx; b.y[i]=c.y[j]+y*c.Ly; b.z[i]=c.z[j]+z*c.Lz;
            ++i;
        }
    return b;
}

// side = 0 (a ball), +1 (upper half-ball), -1 (lower half-ball).
// The small offsets change terminations between baths without straining bonds.
static Cloud cut(const SimBox &c, int n, Point origin, int side) {
    Cloud all;
    for (int x=-4;x<=4;++x) for (int y=-4;y<=4;++y) for (int z=-4;z<=4;++z)
        for (int j=0;j<c.N;++j) {
            Point p={c.x[j]+x*c.Lx-origin[0], c.y[j]+y*c.Ly-origin[1], c.z[j]+z*c.Lz-origin[2]};
            if (side*p[2]>=0) all.push_back(p);
        }
    sort(all.begin(),all.end(), [](Point a, Point b){
        return d2(a)==d2(b) ? a<b : d2(a)<d2(b);
    });
    all.resize(n);
    return all;
}

static bool connected(const Cloud &a) {
    vector<bool> seen(a.size(),false);
    vector<int> q={0};
    seen[0]=true;
    for (size_t k=0;k<q.size();++k)
        for (size_t j=0;j<a.size();++j)
            if (!seen[j] && d2(a[q[k]],a[j]) < cutoff*cutoff) {
                seen[j]=true;
                q.push_back(j);
            }
    return q.size()==a.size();
}

// Keep the first connected cut, testing only the known lattice geometry.
// Neither the liquid configuration nor any measured label enters the choice.
static Cloud seed_geometry(int rep, int mode, int n, const string &filename) {
    auto c=cell(phases[mode],filename);
    auto ic=cell("Ic",filename);
    XorShift64 rng(701979331ULL + 15485863ULL*rep + 104729ULL*mode);
    for (int k=0;k<1000;++k) {
        if (mode!=3) {
            Point o={c.Lx*rng.uniform(),c.Ly*rng.uniform(),c.Lz*rng.uniform()};
            auto a=cut(c,n,o,0);
            if (connected(a)) return a;
        } else {
            // (001) planes facing one another at a 2.75 A gap. This is
            // a geometrical cap, with no assumption of a stable boundary.
            Point o={2*rng.uniform()-1,2*rng.uniform()-1,0};
            auto a=cut(c,n,o,1);
            auto b=cut(ic,anchor,o,-1);
            if (!connected(a) || !connected(b)) continue;
            for (auto &p : a) p[2]+=1.375;
            for (auto &p : b) p[2]-=1.375;
            int contacts=0;
            for (auto &p:a) for (auto &v:b) contacts+=(d2(p,v)<cutoff*cutoff);
            if (contacts<3) continue;
            a.insert(a.end(),b.begin(),b.end());
            return a;
        }
    }
    throw runtime_error("check prescribed seed cut");
}

// Keep N and the box of the parent liquid. Replace as many solvent particles
// as inserted sites, removing those nearest to the insert. Indices 0..n-1
// always track the target and n..n+m-1 the optional cubic support.
static SimBox insert_seed(const SimBox &bath, const Cloud &a) {
    vector<pair<double,int>> near;
    for (int i=0;i<bath.N;++i) {
        Point p={bath.x[i]-bath.Lx*.5,bath.y[i]-bath.Ly*.5,bath.z[i]-bath.Lz*.5};
        double best=1e10;
        for (auto v:a) {
            double x=p[0]-v[0],y=p[1]-v[1],z=p[2]-v[2];
            bath.min_img(x,y,z);
            best=min(best,x*x+y*y+z*z);
        }
        near.emplace_back(best,i);
    }
    sort(near.begin(),near.end());
    SimBox b=bath;
    for (size_t j=0;j<a.size();++j) {
        b.x[j]=a[j][0]+.5*b.Lx; b.y[j]=a[j][1]+.5*b.Ly; b.z[j]=a[j][2]+.5*b.Lz;
    }
    for (int i=int(a.size());i<b.N;++i) {
        int j=near[i].second;
        b.x[i]=bath.x[j]; b.y[i]=bath.y[j]; b.z[i]=bath.z[j];
    }
    b.wrap_all();
    b.v_valid=false;
    return b;
}

// Short preparation, with a rigid insert. First relax bad contacts by
// capped steepest descent on solvent only. Then perform velocity Verlet,
// resetting the solvent's kinetic temperature every 10 steps. Fixed box.
static void prepare(SimBox &b, int m, double T, XorShift64 &rng) {
    for (int k=0;k<50;++k) {
        b.compute_forces(true);
        for (int i=m;i<b.N;++i) {
            double f=sqrt(b.fx[i]*b.fx[i]+b.fy[i]*b.fy[i]+b.fz[i]*b.fz[i]);
            double h=min(.08,.04/max(1e-15,f));
            b.x[i]+=h*b.fx[i]; b.y[i]+=h*b.fy[i]; b.z[i]+=h*b.fz[i];
        }
        b.wrap_all();
    }
    b.init_velocities(T,rng);
    for (int i=0;i<m;++i) b.vx[i]=b.vy[i]=b.vz[i]=0;
    b.compute_forces(true);
    double h=.5*dt*F_TO_ACC/MASS_H2O;
    for (int k=1;k<=200;++k) {
        double mx=0;
        for (int i=m;i<b.N;++i) {
            b.vx[i]+=h*b.fx[i]; b.vy[i]+=h*b.fy[i]; b.vz[i]+=h*b.fz[i];
            b.x[i]+=dt*b.vx[i]; b.y[i]+=dt*b.vy[i]; b.z[i]+=dt*b.vz[i];
            mx=max(mx,b.vx[i]*b.vx[i]+b.vy[i]*b.vy[i]+b.vz[i]*b.vz[i]);
        }
        b.v_disp_cum+=dt*sqrt(mx);
        b.wrap_all();
        b.compute_forces();
        for (int i=m;i<b.N;++i) {
            b.vx[i]+=h*b.fx[i]; b.vy[i]+=h*b.fy[i]; b.vz[i]+=h*b.fz[i];
        }
        if (k%10==0) {
            double a=sqrt(1.5*(b.N-m)*kB*T/b.kinetic_energy());
            for (int i=m;i<b.N;++i) {
                b.vx[i]*=a; b.vy[i]*=a; b.vz[i]*=a;
            }
        }
    }
}

static Edges bonds(const SimBox &b, int n, int m, bool cross) {
    Edges e;
    for (int i=0;i<n;++i)
        for (int j=(cross?n:i+1);j<(cross?n+m:n);++j)
            if (r2(b,i,j)<cutoff*cutoff) e.emplace_back(i,j);
    return e;
}
static int retained(const SimBox &b, const Edges &e) {
    int c=0;
    for (auto ij:e) c+=(r2(b,ij.first,ij.second)<cutoff*cutoff);
    return c;
}
static int cc(const SimBox &b, int n, const vector<int> &flag) {
    vector<bool> seen(n,false);
    int best=0;
    for (int i=0;i<n;++i) {
        if (seen[i] || !flag[i]) continue;
        vector<int> q={i}; seen[i]=true;
        for (size_t k=0;k<q.size();++k)
            for (int j=0;j<n;++j)
                if (flag[j] && !seen[j] && r2(b,q[k],j)<cutoff*cutoff) {
                    seen[j]=true;
                    q.push_back(j);
                }
        best=max(best,int(q.size()));
    }
    return best;
}

// Save double-precision configurations, suitable for reanalysis without MD.
static void save(const SimBox &b, const fs::path &fn) {
    ofstream o(fn);
    require(bool(o),"cannot open output configuration");
    o << setprecision(17) << b.N << " " << b.Lx << " " << b.Ly << " " << b.Lz << "\n";
    for (int i=0;i<b.N;++i) o << b.x[i] << " " << b.y[i] << " " << b.z[i] << "\n";
}

static void observe(ostream &o, SimBox &b, int rep, const string &phase, int n, int m,
                    const string &state, const Edges &e, const Edges &x, const string &key) {
    require(isfinite(b.pe),"invalid potential energy");
    auto st=analyze_ice_structures(b);
    SurfaceFrame f(st,b.N);
    auto sum=[](const vector<int> &v,int start,int end) {
        return accumulate(v.begin()+start,v.begin()+end,0);
    };
    int anchorQ=sum(st.q12_flag,n,n+m);
    int anchorI=sum(st.ice1_flag,n,n+m);
    o << key << "," << b.model << "," << rep << "," << phase << "," << n << "," << m
      << "," << state << "," << b.density_g_cm3()
      << "," << e.size() << "," << retained(b,e) << "," << x.size() << "," << retained(b,x)
      << "," << bonds(b,n,m,true).size()
      << "," << sum(st.q12_flag,0,n) << "," << sum(st.in_max_Q12,0,n)
      << "," << sum(st.ic_flag,0,n) << "," << sum(st.ih_flag,0,n)
      << "," << sum(st.in_max_I1,0,n)
      << "," << sum(st.i0_ring_flag,0,n) << "," << sum(st.i0_q12_flag,0,n)
      << "," << cc(b,n,st.i0_q12_flag) << "," << cc(b,n,st.q12_flag)
      << "," << cc(b,n,st.ice1_flag) << "," << anchorQ << "," << anchorI
      << "," << sum(st.in_max_I1,n,n+m);
    f.write(o);
    // For seed controls only, include all core sizes >=5 with room outside.
    // Trial-specific upper limits are applied separately in the FFS engine.
    o << "," << (f.eligible(b.N)?f.iso5.enrichment(f.sites):numeric_limits<double>::quiet_NaN())
      << "," << (f.eligible(b.N)?f.ring.enrichment(f.sites):numeric_limits<double>::quiet_NaN()) << "\n";
}
static void header(ostream &o) {
    o << "key,model,rep,phase,n,m,state,density,bonds,kept,cross,kept_cross,contacts"
         ",hit_Q,hit_Qmax,hit_Ic,hit_Ih,hit_Imax,hit_ring,hit_I0Q,cc_I0Q,cc_Q,cc_I,anchor_Q,anchor_I,anchor_Imax";
    SurfaceFrame::header(o);
    o << ",esurf_iso5,esurf_ring\n" << setprecision(15);
}

int main(int argc,char **argv) {
    if (argc!=4) {
        cerr << "Usage: seeds ice0.cell OUTPUT_DIR geometry|run|read\n";
        return 1;
    }
    string filename=argv[1], action=argv[3];
    fs::path out=argv[2];
    bool read=action=="read";
    require(read || action=="run" || action=="geometry","unknown action");
    fs::create_directories(out/"xyz");
    if (action=="geometry") {
        save(tiled(cell("I0",filename),3,3,2),out/"ice0_ideal.xyz");
        for (int rep=0;rep<reps;++rep) for (int mode=0;mode<4;++mode) for (int n:sizes) {
            auto a=seed_geometry(rep,mode,n,filename);
            double closest=1e30;
            for (size_t i=0;i<a.size();++i) for (size_t j=0;j<i;++j) closest=min(closest,d2(a[i],a[j]));
            require(sqrt(closest)>2.4 && connected(a),"invalid insert");
        }
        cout << "Seed geometry OK\n";
        return 0;
    }
    ofstream f(out/(read?"recount.csv":"seed_frames.csv"));
    require(bool(f),"cannot write control data");
    header(f);
    for (int rep=0;rep<reps;++rep) for (int im=0;im<2;++im) {
        string model=im?"ML-mW":"mW";
        string id=model+"_"+to_string(rep);
        double T=im?206:200;
        SimBox bath;
        bath.model=model;
        if (!read) {
            XorShift64 r(196613ULL+104729ULL*rep+7919ULL*im);
            bath.init_liquid_grid(N,r);
            bath.init_velocities(360,r); bath.compute_forces(true);
            for (int k=0;k<1500;++k) bath.step_md(dt,360,1,true,r,.15,2.);
            bath.init_velocities(T,r); bath.compute_forces(true);
            for (int k=0;k<4000;++k) bath.step_md(dt,T,1,true,r,.15,2.);
            save(bath,out/"xyz"/(id+".xyz"));
        } else bath.load_xyz_box((out/"xyz"/(id+".xyz")).string());
        observe(f,bath,rep,"liquid",0,0,"bath",{}, {},id);
        for (int mode=0;mode<4;++mode) for (int n:sizes) {
            int m=mode==3?anchor:0;
            string code=id+"_"+phases[mode]+"_"+to_string(n);
            string first=code+"_held", last=code+"_free";
            auto a=seed_geometry(rep,mode,n,filename);
            SimBox b=insert_seed(bath,a);
            XorShift64 r(982451653ULL+15485863ULL*rep+104729ULL*im+7919ULL*mode+97ULL*n);
            if (!read) {
                prepare(b,n+m,T,r);
                save(b,out/"xyz"/(first+".xyz"));
            } else b.load_xyz_box((out/"xyz"/(first+".xyz")).string());
            for (int i=0;i<n+m;++i) {
                Point p={b.x[i]-b.Lx*.5,b.y[i]-b.Ly*.5,b.z[i]-b.Lz*.5};
                require(d2(p,a[i])<1e-18,"fixed seed has moved");
            }
            auto e=bonds(b,n,m,false), x=bonds(b,n,m,true);
            require(int(e.size())>=n-1 && (!m || x.size()>=3),"missing seed contacts");
            observe(f,b,rep,phases[mode],n,m,"held",e,x,first);
            if (!read) {
                b.init_velocities(T,r); b.compute_forces(true);
                for (int k=0;k<100;++k) b.step_md(dt,T,1,true,r,.15,2.);
                save(b,out/"xyz"/(last+".xyz"));
            } else b.load_xyz_box((out/"xyz"/(last+".xyz")).string());
            observe(f,b,rep,phases[mode],n,m,"free",e,x,last);
            f.flush();
        }
        cout << "Finished " << id << endl;
    }
}
