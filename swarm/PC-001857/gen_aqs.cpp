#include "glass2d.hpp"
#include <chrono>
#include <cstdlib>
#include <filesystem>

namespace fs = std::filesystem;

// Compute Falk-Langer D^2_min(i) comparing configuration (xa, ya, gamma_a) -> (xb, yb, gamma_b)
// using neighbors of i in (xa, ya, gamma_a) within radius R_cut.
static std::vector<double> compute_d2min(
    const g2d::System& sys,
    const std::vector<double>& xa, const std::vector<double>& ya, double ga,
    const std::vector<double>& xb, const std::vector<double>& yb, double gb,
    double R_cut) {
    int N = sys.N;
    double L = sys.L;
    auto min_img = [L](double xi, double yi, double xj, double yj, double gam, double& dx, double& dy) {
        dy = yj - yi;
        double ny = std::round(dy / L);
        dy -= ny * L;
        dx = xj - xi - gam * ny * L;
        dx -= std::round(dx / L) * L;
    };

    std::vector<double> d2(N, 0.0);
    double R2 = R_cut * R_cut;

    for (int i = 0; i < N; ++i) {
        double Y00 = 0, Y01 = 0, Y11 = 0;
        double X00 = 0, X01 = 0, X10 = 0, X11 = 0;
        std::vector<std::array<double, 4>> pairs;
        pairs.reserve(24);
        auto check_j = [&](int j) {
            if (j == i) return;
            double dxa, dya;
            min_img(xa[i], ya[i], xa[j], ya[j], ga, dxa, dya);
            double r2 = dxa * dxa + dya * dya;
            if (r2 >= R2) return;
            double dxb, dyb;
            min_img(xb[i], yb[i], xb[j], yb[j], gb, dxb, dyb);
            pairs.push_back({dxa, dya, dxb, dyb});
            Y00 += dxa * dxa; Y01 += dxa * dya; Y11 += dya * dya;
            X00 += dxb * dxa; X01 += dxb * dya;
            X10 += dyb * dxa; X11 += dyb * dya;
        };
        // All pairs: coordinates may have crossed either periodic boundary.
        for (int j=0; j<N; ++j) check_j(j);
        double det = Y00 * Y11 - Y01 * Y01;
        if (pairs.size() < 3 || std::abs(det) < 1e-12) { d2[i] = 0.0; continue; }
        double iY00 = Y11 / det, iY01 = -Y01 / det, iY11 = Y00 / det;
        // Best-fit affine matrix F = X * Y^{-1}
        double F00 = X00 * iY00 + X01 * iY01;
        double F01 = X00 * iY01 + X01 * iY11;
        double F10 = X10 * iY00 + X11 * iY01;
        double F11 = X10 * iY01 + X11 * iY11;
        double s = 0.0;
        for (auto& p : pairs) {
            double ex = p[2] - (F00 * p[0] + F01 * p[1]);
            double ey = p[3] - (F10 * p[0] + F11 * p[1]);
            s += ex * ex + ey * ey;
        }
        d2[i] = s / double(pairs.size());
    }
    return d2;
}

using std::vector;
using g2d::System;
struct AQSResult {
    double gamma_drop1=-1, dsigma_drop1=0, du_drop1=0, G_init=0;
    int n_drops=0;
    vector<double> d2_drop1, d2_tot1, d2_cum3, d2_fixed, d2_cycle1;
};
struct Options {
    std::string model="KA2D", outdir="data/KA2D", from_cfg="";
    int N=400, seed_start=0, n_cfg=1, sweeps=500;
    uint64_t stream=1;
    double Tp=.45, swap=0, dgamma=.001, gamma_max=.05, gamma_fixed=.03;
    double d2_rcut=2.5, dsig_th=.004, return_th=1.e-5, ftol=1.e-7, rho=-1;
};

static void write_field(std::ostream& os,const vector<double>& v) {
    os.write(reinterpret_cast<const char*>(v.data()),v.size()*sizeof(double));
}
static bool stress_candidate(double signed_change, double threshold) {
    return signed_change < -threshold;
}
static bool confirmed(double signed_change,double max_return,const Options& o) {
    return stress_candidate(signed_change,o.dsig_th) && max_return > o.return_th;
}

static AQSResult run_aqs(const System& initial,int sign,const Options& o,
                         std::ostream& trace,std::ostream& snapshots) {
    System sys=initial;
    int N=sys.N;
    AQSResult r;
    // No end-of-window substitution in first-event fields. Missing in that
    // direction is represented by nd=0, gd1=-1 and N NaNs.
    r.d2_drop1.assign(N,std::numeric_limits<double>::quiet_NaN());
    r.d2_tot1=r.d2_cycle1=r.d2_drop1;
    auto from_zero=[&]() {
        return compute_d2min(sys,initial.x,initial.y,0.,sys.x,sys.y,sys.gamma,o.d2_rcut);
    };
    int n_steps=std::lround(o.gamma_max/o.dgamma), kfix=std::lround(o.gamma_fixed/o.dgamma);
    if (kfix<1 || kfix>n_steps || std::abs(n_steps*o.dgamma-o.gamma_max)>1.e-12 ||
        std::abs(kfix*o.dgamma-o.gamma_fixed)>1.e-12)
        throw std::invalid_argument("strain endpoints must lie on grid");
    double G_sum=0;
    int G_cnt=0;
    for(int st=1;st<=n_steps;++st) {
        double prev_sxy=sys.sxy, prev_u=sys.energy/N, prev_g=sys.gamma;
        auto prev_x=sys.x,prev_y=sys.y;
        sys.apply_affine_shear(sign*o.dgamma);
        int it=sys.minimize_fire(o.ftol);
        double dsig=sign*(sys.sxy-prev_sxy);
        double du=sys.energy/N-prev_u; // logged only, never a trigger
        if(st<=5 && dsig>0) {G_sum+=dsig/o.dgamma; ++G_cnt;}
        // Test every candidate AND both first increments, independently of du.
        // The reverse branch never changes the production trajectory.
        bool candidate=stress_candidate(dsig,o.dsig_th);
        bool tested=candidate || st==1;
        double max_return=0, back_error=0, back_sig=0;
        bool event=false;
        if(tested) {
            System back=sys;
            back.apply_affine_shear(-sign*o.dgamma);
            back.minimize_fire(o.ftol);
            back_error=back.fmax; back_sig=back.sxy;
            auto residual=compute_d2min(back,prev_x,prev_y,prev_g,back.x,back.y,back.gamma,o.d2_rcut);
            max_return=*std::max_element(residual.begin(),residual.end());
            event=confirmed(dsig,max_return,o);
            if(event) {
                ++r.n_drops;
                if(r.n_drops==1) {
                    r.gamma_drop1=st*o.dgamma; r.dsigma_drop1=dsig; r.du_drop1=du;
                    r.d2_drop1=compute_d2min(sys,prev_x,prev_y,prev_g,sys.x,sys.y,sys.gamma,o.d2_rcut);
                    r.d2_tot1=from_zero();
                    r.d2_cycle1=residual;
                    // For independent verification, one record per sign with a first event.
                    snapshots.write(reinterpret_cast<const char*>(&sign),sizeof(sign));
                    for(auto a:{&prev_x,&prev_y,&sys.x,&sys.y,&back.x,&back.y}) write_field(snapshots,*a);
                }
                if(r.n_drops==3) r.d2_cum3=from_zero();
            }
        }
        if(st==kfix) r.d2_fixed=from_zero();
        trace<<sign<<','<<st<<','<<sys.gamma<<','<<sys.sxy<<','<<sys.energy/N<<','
             <<dsig<<','<<du<<','<<sys.fmax<<','<<it<<','<<candidate<<','<<tested<<',';
        if(tested) trace<<max_return<<','<<back_error<<','<<back_sig;
        else trace<<",,";
        trace<<','<<event<<'\n';
        // Do not stop after the third drop. Count confirmed steps over a common window.
    }
    if(r.n_drops<3) r.d2_cum3=from_zero(); // original, intentionally mixed comparator
    r.G_init=G_cnt ? G_sum/G_cnt : 0.;
    return r;
}

static System prepare(const Options& o,int id,uint64_t seed) {
    System sys;
    auto mp=g2d::make_model(o.model,o.rho);
    std::mt19937_64 rng(seed);
    sys.init_random(o.N,mp,rng);
    if(!o.from_cfg.empty()) {
        std::ifstream f(o.from_cfg+"/c"+std::to_string(id)+".cfg",std::ios::binary);
        f.exceptions(std::ios::failbit|std::ios::badbit);
        int n,kind; double L,g;
        f.read((char*)&n,4); f.read((char*)&kind,4); f.read((char*)&L,8); f.read((char*)&g,8);
        if(n!=o.N || kind!=int(mp.type) || std::abs(L-sys.L)>1.e-12 || g!=0.)
            throw std::runtime_error("configuration/manifest mismatch");
        for(auto a:{&sys.x,&sys.y,&sys.sigma}) f.read((char*)a->data(),n*8);
        f.read((char*)sys.type.data(),n*4);
        sys.compute_forces();
    } else {
        sys.soft_relax(400);
        if(o.model=="PIPL2D" && o.Tp<.2) {
            sys.equilibrate_mc(.40,std::max(100,o.sweeps/5),o.swap,.20,rng);
            sys.equilibrate_mc(.5*(.40+o.Tp),std::max(100,o.sweeps/4),o.swap,.15,rng);
        } else if(o.model=="KA2D" || o.model=="KAWCA2D") {
            sys.equilibrate_mc(2.,std::max(80,o.sweeps/5),0.,.20,rng);
        }
        sys.equilibrate_mc(o.Tp,o.sweeps,o.swap,o.model=="HARM2D"?.20:.12,rng);
        sys.minimize_fire(1.e-11);
    }
    if(!(sys.fmax<=1.01e-11)) throw std::runtime_error("unrelaxed initial state");
    return sys;
}

#ifndef GLASS_TEST
int main(int argc,char** argv) try {
    Options o;
    for(int i=1;i<argc;i+=2) {
        std::string key=argv[i];
        if(i+1>=argc) throw std::invalid_argument("missing value "+key);
        std::string v=argv[i+1];
        if(key=="--model") o.model=v;
        else if(key=="--outdir") o.outdir=v;
        else if(key=="--from_cfg") o.from_cfg=v;
        else if(key=="--N") o.N=std::stoi(v);
        else if(key=="--seed_start") o.seed_start=std::stoi(v);
        else if(key=="--n_cfg") o.n_cfg=std::stoi(v);
        else if(key=="--stream") o.stream=std::stoull(v);
        else if(key=="--Tp") o.Tp=std::stod(v);
        else if(key=="--sweeps") o.sweeps=std::stoi(v);
        else if(key=="--swap") o.swap=std::stod(v);
        else if(key=="--dgamma") o.dgamma=std::stod(v);
        else if(key=="--gamma_max") o.gamma_max=std::stod(v);
        else if(key=="--gamma_fixed") o.gamma_fixed=std::stod(v);
        else if(key=="--d2_rcut") o.d2_rcut=std::stod(v);
        else if(key=="--dsig_th") o.dsig_th=std::stod(v);
        else if(key=="--return_th") o.return_th=std::stod(v);
        else if(key=="--ftol") o.ftol=std::stod(v);
        else if(key=="--rho") o.rho=std::stod(v);
        else throw std::invalid_argument("unknown option "+key);
    }
    if(!(o.dgamma>0 && o.ftol>0 && o.dsig_th>0 && o.return_th>0 && o.n_cfg>0 &&
         o.seed_start>=0 && o.sweeps>0 && o.swap>=0 && o.swap<=1))
        throw std::invalid_argument("invalid parameters");
    fs::create_directories(o.outdir);
    for(int id=o.seed_start;id<o.seed_start+o.n_cfg;++id) {
        auto t0=std::chrono::steady_clock::now();
        // Disjoint streams even for models at the same T and N.
        uint64_t seed=o.stream*1000000007ULL+2000003ULL*(id+1)+4999ULL*o.N+std::llround(o.Tp*1.e5);
        auto sys=prepare(o,id,seed);
        std::string base=o.outdir+"/c"+std::to_string(id);
        sys.save_config(base+".cfg");
        std::ofstream log(base+".csv"),snap(base+".evt",std::ios::binary);
        log.exceptions(std::ios::failbit|std::ios::badbit);
        snap.exceptions(std::ios::failbit|std::ios::badbit);
        log<<std::setprecision(17)<<"sign,step,gamma,sxy,u,dsig,du,fmax,it,candidate,tested,max_return,back_fmax,back_sxy,event\n";
        AQSResult p=run_aqs(sys,1,o,log,snap),m=run_aqs(sys,-1,o,log,snap);
        log.close(); snap.close();
        std::ofstream lf(base+".lbl",std::ios::binary);
        lf.exceptions(std::ios::failbit|std::ios::badbit);
        int N=sys.N;
        lf.write((char*)&N,4);
        double hdr[9]={sys.energy/N,-.5*(sys.sxx+sys.syy),p.G_init,p.gamma_drop1,p.dsigma_drop1,p.du_drop1,
                       m.gamma_drop1,m.dsigma_drop1,m.du_drop1};
        int nd[2]={p.n_drops,m.n_drops};
        lf.write((char*)hdr,sizeof(hdr)); lf.write((char*)nd,sizeof(nd));
        for(auto a:{&p.d2_drop1,&m.d2_drop1,&p.d2_tot1,&m.d2_tot1,&p.d2_cum3,&m.d2_cum3,
                    &p.d2_fixed,&m.d2_fixed,&p.d2_cycle1,&m.d2_cycle1}) write_field(lf,*a);
        double ext[2]={sys.sxy,sys.fmax};
        lf.write((char*)ext,sizeof(ext)); lf.close();
        double dt=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
        std::cout<<o.model<<" "<<N<<" #"<<id<<" seed="<<seed<<" u="<<hdr[0]<<" P="<<hdr[1]
                 <<" drops="<<p.n_drops<<"/"<<m.n_drops<<" time="<<dt<<std::endl;
    }
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<std::endl;
    return 1;
}
#endif
