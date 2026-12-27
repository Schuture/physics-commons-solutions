// PC-011568, replacement driver. Reuses the submitted wavevector sums and
// broadening convention. The accompanying replacement engine is self-contained.
#include "glass2d_engine.hpp"
#include <chrono>
#include <map>
using namespace g2d;
using std::string;
struct Args {
    string model="IPL12",out="trial",parent,minimum,dump;
    int N=1024,nconf=1,seed0=1000,eq=900,grid=0,phm=1,m=0,k=32,late=0;
    double Tp=.20,rho=0,omax=3.2,radius=4.,dedup=.5,gtol=1e-5,ftol=1e-10;
    Args(int argc,char** argv){
        if(argc%2==0)throw std::invalid_argument("Expected --key value pairs");
        for(int i=1;i<argc;i+=2){
            string a=argv[i],v=argv[i+1];
            if(a=="--model")model=v;
            else if(a=="--N")N=std::stoi(v);
            else if(a=="--nconf")nconf=std::stoi(v);
            else if(a=="--Tp")Tp=std::stod(v);
            else if(a=="--rho")rho=std::stod(v);
            else if(a=="--eq_sweeps")eq=std::stoi(v);
            else if(a=="--seed0")seed0=std::stoi(v);
            else if(a=="--grid_m")grid=std::stoi(v);
            else if(a=="--do_phm")phm=std::stoi(v);
            else if(a=="--late_newton")late=std::stoi(v);
            else if(a=="--lanczos_steps")m=std::stoi(v);
            else if(a=="--nharm")k=std::stoi(v);
            else if(a=="--omega_max")omax=std::stod(v);
            else if(a=="--core_radius")radius=std::stod(v);
            else if(a=="--dedup")dedup=std::stod(v);
            else if(a=="--phm_gtol")gtol=std::stod(v);
            else if(a=="--ftol")ftol=std::stod(v);
            else if(a=="--parent")parent=v;
            else if(a=="--minimum")minimum=v;
            else if(a=="--dump")dump=v;
            else if(a=="--out")out=v;
            else throw std::invalid_argument("Bad option "+a);
        }
        if((!parent.empty()||!minimum.empty()||!dump.empty())&&nconf!=1)
            throw std::invalid_argument("Use one sample per file for snapshot I/O");
        if(!m)m=model=="KALJ"?2400:1200;
        if(m<4||omax<=0||k<0||nconf<1||grid<0)throw std::invalid_argument("Invalid argument");
    }
};
struct Table:std::ofstream{
    Table(const string& file,const string& head):std::ofstream(file){
        exceptions(std::ios_base::failbit|std::ios_base::badbit);
        *this<<std::setprecision(16)<<head<<'\n';
    }
    template<class T,class... Ts>void row(T first, Ts... cells){
        *this<<first;((*this<<'\t'<<cells),...);*this<<'\n';
    }
};
struct PWResult{double xy,pu;};
static PWResult plane_waves(const Glass2D& g,const Elastic& e,int seed,Table& out){
    // Each half-plane representative stands for a sine and cosine pair.
    double xy=0,pu=0; int count=0;
    for(int nx=0;nx<=7;++nx)for(int ny=-7;ny<=7;++ny){
        int n2=nx*nx+ny*ny;
        if((nx==0&&ny<=0)||n2>49)continue;
        double kx=2*pi*nx*g.invL,ky=2*pi*ny*g.invL,k2=kx*kx+ky*ky;
        double k=std::sqrt(k2),ex=kx/k,ey=ky/k;
        double c[4]={},s[4]={};
        for(int j=0;j<g.N;++j){
            double phase=kx*g.pos[j].x+ky*g.pos[j].y;
            double cs=std::cos(phase),sn=std::sin(phase);
            double x=e.xy[2*j],y=e.xy[2*j+1],a=e.pu[2*j],b=e.pu[2*j+1];
            double t[]={-ey*x+ex*y,ex*x+ey*y,-ey*a+ex*b,ex*a+ey*b};
            for(int h=0;h<4;++h){ c[h]+=t[h]*cs; s[h]+=t[h]*sn; }
        }
        double v[4];
        for(int h=0;h<4;++h)v[h]=(c[h]*c[h]+s[h]*s[h])/(g.N*k2);
        out.row(seed,nx,ny,k,v[0],v[1],v[2],v[3]);
        if(n2<=16){
            xy+=v[0]/std::pow(e.vT,4)+v[1]/std::pow(e.vL,4);
            pu+=v[2]/std::pow(e.vT,4)+v[3]/std::pow(e.vL,4);
            ++count;
        }
    }
    double c=1./(4*g.mp.rho*e.vT*e.vT*count);
    return {xy*c,pu*c};
}
// Localization in the same bond variable as the PHM functional.
static double bond_fraction(const vector<Bond>& bonds,const Vec& z){
    double s=0,q=0;
    for(auto& b:bonds){
        double d=b.ux*(z[2*b.i]-z[2*b.j])+b.uy*(z[2*b.i+1]-z[2*b.j+1]);
        s+=d*d;q+=d*d*d*d;
    }
    return s*s/(bonds.size()*q);
}
static void run(Args a){
    Table configs(a.out+"_configs.tsv","seed\tmodel\tTp\tN\trho\teMC\tMC_err\tacc\tswap\teIS\tfmax\tmin_ok\tEH2_ok\tminEH2\tminpivot\tnbond\tP\tG_xy\tG_pure\tG_cross\tK\tG_bh\tG_rel\tsolve_res\tvT\tvL\tw0\tcos4\tpsi6\tB3_pw_xy\tB3_pw_pu\tB3_pw_avg\tm\tnharm\tgrid\tradius\tdedup\tgtol\tomega_max\tnsolve\tnearly\tnconv\tnfail\tnunique\tn_phm");
    Table modes(a.out+"_modes.tsv","seed\tmethod\tstart\titer\tomega\tN_eff\te_bpr\tcost\tgamma_xy\tgamma_pu\tgn");
    Table harm(a.out+"_harm.tsv","seed\trank\tomega\tgamma_xy\tgamma_pu\tN_eff\tres");
    Table pw(a.out+"_pw.tsv","seed\tnx\tny\tk\tsT_xy\tsL_xy\tsT_pu\tsL_pu");
    Table gamma(a.out+"_gamma.tsv","seed\tomega\teta02\teta04\teta06\teta04_xy\teta04_pu\teta04_half\teta04_quarter\teta02_half");
    for(int cid=0;cid<a.nconf;++cid){
        auto start=std::clock();
        int seed=a.seed0+cid;
        Glass2D g(a.N,Param(a.model,a.rho));
        if(!a.minimum.empty()){
            g.load(a.minimum);g.eis=g.evaluate(true)/g.N;
            if(g.fmax>a.ftol||!g.factor.factor(g.N,g.bonds))throw std::runtime_error("invalid minimum");
        }else{
            if(a.parent.empty())MC(g,seed).prepare(a.Tp,a.eq);
            else g.load(a.parent);
            if(!g.minimize(a.ftol,a.late))throw std::runtime_error("quench failed at seed "+std::to_string(seed));
            // Canonical order independent of the last Verlet-list update.
            g.ref.clear();g.eis=g.evaluate(true)/g.N;
            if(g.fmax>a.ftol||!g.factor.factor(g.N,g.bonds))throw std::runtime_error("failed canonical check");
        }
        if(!a.dump.empty())g.save(a.dump);
        Elastic e(g);
        bool ok=e.good();
        int grid=a.phm?(a.grid?a.grid:std::lround(g.L/2.5)):0;
        double r4=0,c6=0,s6=0;
        for(auto& b:g.bonds){
            double t=std::atan2(b.y,b.x);
            r4+=std::cos(4*t);c6+=std::cos(6*t);s6+=std::sin(6*t);
        }
        PWResult pr{};
        int nsolve=0,nearly=0,nconv=0,nfail=0,nunique=0,nphm=0;
        if(ok){
            pr=plane_waves(g,e,seed,pw);
            if(grid){
                Search f(g,grid,a.radius,a.dedup,a.gtol,a.omax);
                nsolve=f.nsolve;nearly=f.nearly;nconv=f.nconv;nfail=f.nfail;nunique=f.nunique;nphm=f.modes.size();
                for(auto& q:f.modes)modes.row(seed,"phm",q.seed,q.it,q.omega,q.neff,bond_fraction(g.bonds,q.z),
                                             q.cost,dot(e.xy,q.z),dot(e.pu,q.z),q.gn);
            }
            if(a.k){
                auto r=low_modes(g,e,a.k);
                int rank=0;
                for(auto& h:r)harm.row(seed,++rank,h.omega,h.xy,h.pu,h.neff,h.residual);
            }
            Response xy(g,e.xy,a.m),pu(g,e.pu,a.m);
            int nw=g.mp.n?100:80;
            for(int j=1;j<=nw;++j){
                double w=j*(g.mp.n?.02:.04);
                auto avg=[&](double eta,int m){
                    return .5*w*g.mp.rho*(xy.im(w,eta,m)/e.Gxy+pu.im(w,eta,m)/e.Gpu);
                };
                gamma.row(seed,w,avg(.02,a.m),avg(.04,a.m),avg(.06,a.m),
                          w*g.mp.rho*xy.im(w,.04,a.m)/e.Gxy,w*g.mp.rho*pu.im(w,.04,a.m)/e.Gpu,
                          avg(.04,a.m/2),avg(.04,a.m/4),avg(.02,a.m/2));
            }
        }
        configs.row(seed,a.model,a.Tp,g.N,g.mp.rho,g.mc_energy,g.mc_err,g.acc,g.swacc,g.eis,g.fmax,
                    1,int(ok),e.minEH,g.factor.minpivot,g.bonds.size(),e.P,e.Gxy,e.Gpu,e.Gcross,e.K,e.Gbh,e.Grel,e.res,
                    e.vT,e.vL,e.vT*std::sqrt(g.mp.rho),r4/g.bonds.size(),std::hypot(c6,s6)/g.bonds.size(),
                    pr.xy,pr.pu,.5*(pr.xy+pr.pu),a.m,a.k,grid,a.radius,a.dedup,a.gtol,a.omax,
                    nsolve,nearly,nconv,nfail,nunique,nphm);
        std::cout<<seed<<" "<<g.N<<" "<<a.model<<" "<<a.Tp<<" f="<<g.fmax<<" EH="<<e.minEH
                 <<" G="<<e.Gxy<<" PW="<<.5*(pr.xy+pr.pu)<<" phm="<<nphm<<" failed="<<nfail
                 <<" sec="<<(std::clock()-start)/double(CLOCKS_PER_SEC)<<std::endl;
    }
}
int main(int argc,char** argv){
    try{run(Args(argc,argv));}
    catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 1;}
    return 0;
}
