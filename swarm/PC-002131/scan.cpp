// Paired cutoff/width scan for PC-002131. Compile with -O3 -std=c++17.
// Reuse the original random stream, process step and fit routines.  This
// streaming detector handles several thresholds on one trajectory.  Its
// results are checked against run_obs by revision.py.
#define main original_grid_main
#include "sim_avalanche.cpp"
#undef main
#include <cassert>
#include <iomanip>
#include <stdexcept>

namespace scan {
using std::vector;
using std::string;
constexpr int N = 60000000;
constexpr double tf = 5.0;
const vector<double> widths{.5,.75,.8,.9,.95,1.,1.05,1.1,1.2,1.25,1.5,2.};

struct Job {
    double m, h;
    // Bit 0: rho=1.3. Bit 1: rho=1.5. For 3, both use the same X and Gaussian draws.
    int mask;
    bool anchor;
};

// First four rows are the fresh replications of A, B, C, D.  Run a full
// local m x h grid around A and m x {0.1,0.5,5} at rho=1.5, with one-axis
// extensions for smaller/larger drives at both noise levels.
const vector<Job> jobs{
    {.9998,.5,3,true}, {.999,.1,2,true}, {.999,.5,3,true}, {.999,5.,2,true},
    {.9997,.5,1,false}, {.9999,.5,1,false}, {.9998,.4,1,false}, {.9998,.6,1,false},
    {.998,.1,2,false}, {.9995,.1,2,false}, {.998,.5,2,false}, {.9995,.5,3,false},
    {.998,5.,2,false}, {.9995,5.,2,false},
    {.999,.05,2,false}, {.999,.2,2,false}, {.999,.25,2,false}, {.999,1.,2,false},
    {.999,2.5,2,false}, {.999,10.,2,false},
    {.9998,.25,1,false}, {.9998,1.,1,false},
    {.9998,.1,2,false}, {.9998,5.,2,false},
    {.9997,.4,1,false}, {.9997,.6,1,false}, {.9999,.4,1,false}, {.9999,.6,1,false}
};

struct Detector {
    double rho, sigma, central;
    vector<double> z, theta, peak;
    vector<int> arg;
    vector<vector<int>> ev;
    int active = 0;
    Detector(double r, double mu, double sy) :
        rho(r), sigma(r*sy), central(r == 1.3 ? 2.85 : 2.5) {
        z = (rho==1.3) ? vector<double>{2.55,2.70,2.75,2.80,2.85,2.90,2.95,3.00,3.15}
                       : vector<double>{2.20,2.35,2.40,2.45,2.50,2.55,2.60,2.65,2.80};
        for (double v : z) theta.push_back(mu + v * std::sqrt(sy*sy + sigma*sigma));
        peak.resize(z.size()); arg.resize(z.size()); ev.resize(z.size());
    }
    inline void sample(double y, double noise, int t) {
        double v = y + sigma*noise;
        if (!active && v <= theta[0]) return;
        int i = 0;
        // The set of cutoffs exceeded at a given time is always a prefix.
        while (i < int(z.size()) && v > theta[i]) {
            if (i >= active || v > peak[i]) { peak[i]=v; arg[i]=t; }
            ++i;
        }
        for (int j=i; j<active; ++j) ev[j].push_back(arg[j]);
        active=i;
    }
};

struct Output {
    std::ofstream runs, hist;
    int id=0;
    explicit Output(const string &prefix): runs(prefix+".csv"), hist(prefix+"_hist.csv") {
        if (!runs || !hist) throw std::runtime_error("cannot open scan output");
        runs << std::setprecision(12)
             << "id,cohort,seed,m,h,tau_f,rho,z,theta,n_steps,n_ev,mean_iei,mult,dt_bins,phase,n_av,"
                "mean_S,mean_D,max_S,max_D,n_s3,n_d2,n_sw,n_dw,gamma_n,gamma_top,"
                "tau_3,ks_s3,alp_2,ks_d2,gam_2_30,tau_w,ks_sw,alp_w,ks_dw,gam_2_10,gam_5_100\n";
        hist << "id,S,D,sumS\n";
    }
    // Counts for 1,2,...,max. sumS[d-1] is the total size at duration d.
    template <class T> void sequence(const vector<T>& h) {
        hist << ',';
        for (size_t i=1; i<h.size(); ++i) {
            if (i>1) hist << ' ';
            hist << static_cast<uint64_t>(h[i]);
        }
    }
    void bin(const Job& job, const string& cohort, uint64_t seed,
             const Detector& det, size_t j, double mult, int ph) {
        const auto &ev = det.ev[j];
        assert(ev.size()>=200);
        double iei=double(ev.back()-ev.front())/(ev.size()-1);
        int w=std::max(1,int(std::llround(mult*iei))), shift=ph*(w/4);
        vector<uint64_t> hs(51,0), hd(31,0);
        vector<double> sum(31,0.);
        int start=(ev[0]+shift)/w, last=start, s=0, nav=0, tot_d=0;
        int max_s=0, max_d=0;
        auto emit=[&](){
            int d=last-start+1;
            assert(d<=s && s<=(int64_t(d)*w+1)/2);
            max_s=std::max(max_s,s); max_d=std::max(max_d,d);
            if (s>=int(hs.size())) hs.resize(s+1);
            if (d>=int(hd.size())) {hd.resize(d+1); sum.resize(d+1);}
            hs[s]++; hd[d]++; sum[d]+=s; ++nav; tot_d+=d;
        };
        for (int t: ev) {
            int b=(t+shift)/w;
            if (b>last+1) {emit(); s=0; start=b;}
            last=b; ++s;
        }
        emit();
        int ng=0, top=0, ns=0, nd=0;
        for (int d=2; d<=30; ++d) {
            nd+=hd[d];
            if (hd[d]>=25) {++ng; top=d;}
        }
        for (int x=3; x<=50; ++x) ns+=hs[x];
        double a=mle_untrunc(hs,3), b=mle_untrunc(hd,2);
        double aw=mle_trunc(hs,3,50), bw=mle_trunc(hd,2,30);
        runs << ++id << ',' << cohort << ',' << seed << ',' << job.m << ',' << job.h << ','
             << tf << ',' << det.rho << ',' << det.z[j] << ',' << det.theta[j] << ','
             << N << ',' << ev.size() << ',' << iei << ',' << mult << ',' << w << ',' << shift << ','
             << nav << ',' << double(ev.size())/nav << ',' << double(tot_d)/nav << ','
             << max_s << ',' << max_d << ',' << nav-hs[1]-hs[2] << ',' << nav-hd[1] << ','
             << ns << ',' << nd << ',' << ng << ',' << top << ','
             << a << ',' << ks_untrunc(hs,3,a) << ',' << b << ',' << ks_untrunc(hd,2,b) << ','
             << fit_gamma(sum,hd,2,30) << ',' << aw << ',' << ks_trunc(hs,3,50,aw) << ','
             << bw << ',' << ks_trunc(hd,2,30,bw) << ',' << fit_gamma(sum,hd,2,10) << ','
             << fit_gamma(sum,hd,5,100) << '\n';
        hist << id;
        hs.resize(max_s+1); hd.resize(max_d+1); sum.resize(max_d+1);
        sequence(hs); sequence(hd); sequence(sum); hist << '\n';
    }
    void path(const Job& job, const string& cohort, uint64_t seed) {
        RNG rng(seed);
        double m=job.m, h=job.h, mu=h/(1.-m);
        double vx=h*(1.-m+m)/((1.-m)*(1.-m*m));
        double a=1.-std::exp(-1./tf), r=1.-a;
        double sy=std::sqrt(vx*a*(1.+r*m)/((2.-a)*(1.-r*m)));
        vector<Detector> ds;
        if (job.mask&1) ds.emplace_back(1.3,mu,sy);
        if (job.mask&2) ds.emplace_back(1.5,mu,sy);
        int64_t x=std::llround(mu);
        double y=mu;
        int burn=std::min(600000,int(25./(1.-m)));
        for (int t=-burn; t<N; ++t) {
            x=step_bpi(rng,x,m,h,0);
            y=r*y+a*x;
            if (t>=0) {
                double u=rng.normal();
                for (auto& d:ds) d.sample(y,u,t);
            }
        }
        // Same boundary convention as run_obs: omit the terminal excursion
        // if still open. Include the last run of occupied bins.
        for (auto& d:ds) {
            for (size_t j=0; j<d.z.size(); ++j) {
                for (double mult:widths) bin(job,cohort,seed,d,j,mult,0);
                if (d.z[j]==d.central)
                    for (int ph=1; ph<4; ++ph) bin(job,cohort,seed,d,j,1.,ph);
            }
        }
        runs.flush(); hist.flush();
        if (!runs || !hist) throw std::runtime_error("error writing scan");
        std::cerr << seed << "  m=" << m << "  h=" << h << "  " << id << " rows\n";
    }
};
} // namespace scan

#ifndef SCAN_LIBRARY
int main(int argc,char **argv) {
    using namespace scan;
    if (argc!=2) {std::cerr << "usage: scan OUTPUT_PREFIX\n"; return 1;}
    Output output(argv[1]);
    for (int s=0;s<5;++s) output.path({.9998,.5,1,true},"review",777000+s);
    for (size_t i=0; i<jobs.size(); ++i) {
        const auto& job=jobs[i];
        for (int s=0; s<(job.anchor?5:3); ++s)
            output.path(job,"fresh",810000+100*i+s);
    }
}
#endif
