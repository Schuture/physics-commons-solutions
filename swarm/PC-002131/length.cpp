// Same seed, nested record lengths, literal mean IEI vs integer rounding.
// No resampling of the waveform or interpolation of peak times. Rational
// bin edges are implemented by integer division, including exact ties.
#define main original_grid_main
#include "sim_avalanche.cpp"
#undef main
#include <cassert>
#include <iomanip>

namespace length_check {
struct Point {
    char name;
    double m,h,rho,z;
    uint64_t first_seed;
};
const Point points[] = {{'A',.9998,.5,1.3,2.85,810000},
                        {'B',.999,.1,1.5,2.50,810100},
                        {'C',.999,.5,1.5,2.50,810200},
                        {'D',.999,5.,1.5,2.50,810300}};

void measure(std::ostream& out, const std::vector<int>& peaks, int n,
             char tag, uint64_t seed, int tenths, bool rounded) {
    int64_t span=peaks.back()-peaks.front(), count=peaks.size()-1;
    double iei=double(span)/count;
    int64_t num=tenths*span, den=10*count;
    if (rounded) {num=(2*num+den)/(2*den); den=1;}
    assert(num>den);
    std::vector<uint64_t> hs(51),hd(31);
    std::vector<double> totals(31);
    int64_t prev=-2,first=-2,cur=0,nav=0,sum_d=0;
    auto close_run = [&]() {
        int64_t d=prev-first+1, samples=(d*num+den-1)/den;
        assert(d<=cur && cur<=(samples+1)/2);
        if (cur >= int64_t(hs.size())) hs.resize(cur+1);
        if (d >= int64_t(hd.size())) { hd.resize(d+1); totals.resize(d+1); }
        hs[cur]++; hd[d]++; totals[d]+=cur; nav++; sum_d+=d;
    };
    for (int t : peaks) {
        int64_t idx=(int64_t(t)*den)/num;
        if (idx>prev+1) {
            if (cur) close_run();
            first=idx; cur=0;
        }
        prev=idx; cur++;
    }
    close_run();
    int ng=0,top=0;
    for (int d=2;d<=30;++d) if (hd[d]>=25) {++ng;top=d;}
    double a=mle_untrunc(hs,3),b=mle_untrunc(hd,2);
    double aw=mle_trunc(hs,3,50),bw=mle_trunc(hd,2,30);
    out << tag << ',' << (seed<800000 ? "review":"fresh") << ',' << seed << ',' << n << ','
        << (rounded ? "rounded":"exact") << ',' << tenths/10. << ',' << double(num)/den
        << ',' << iei << ',' << peaks.size() << ',' << nav << ',' << double(peaks.size())/nav
        << ',' << double(sum_d)/nav << ',' << ng << ',' << top << ','
        << a << ',' << ks_untrunc(hs,3,a) << ',' << b << ',' << ks_untrunc(hd,2,b) << ','
        << fit_gamma(totals,hd,2,30) << ',' << aw << ',' << ks_trunc(hs,3,50,aw)
        << ',' << bw << ',' << ks_trunc(hd,2,30,bw) << '\n';
}

void path(std::ostream& out, Point p, uint64_t seed, std::vector<int> millions) {
    RNG gen(seed);
    double m=p.m, h=p.h, mu=h/(1-m), a=1.-std::exp(-1./5.), r=1.-a;
    double var=h*(1-m+m)/((1.-m)*(1.-m*m));
    double sd=std::sqrt(var*a*(1.+r*m)/((2.-a)*(1.-r*m)));
    double sigma=p.rho*sd, cutoff=mu+p.z*std::sqrt(sd*sd+sigma*sigma);
    int64_t x=std::llround(mu);
    double y=mu,peak=-1.;
    int arg=-1;
    std::vector<int> peaks;
    for (int t=-int(25./(1.-m)); t<0; ++t) {
        x=step_bpi(gen,x,m,h,0);
        y=r*y+a*x;
    }
    int t=0;
    for (int n_million : millions) {
        const int n=n_million*1000000;
        for (;t<n;++t) {
            x=step_bpi(gen,x,m,h,0);
            y=r*y+a*x;
            double z=y+sigma*gen.normal();
            if (z>cutoff) {
                if (arg<0 || z>peak) {peak=z; arg=t;}
            } else if (arg>=0) {
                peaks.push_back(arg); arg=-1;
            }
        }
        // At a prefix edge, leave an open excursion unreported but continue
        // tracking it when the trajectory resumes.
        for (int mult : {9,10,11})
            for (bool round : {true,false})
                measure(out,peaks,n,p.name,seed,mult,round);
        out.flush();
        std::cerr << p.name << ' ' << seed << ' ' << n_million << "M\n";
    }
}
}

int main(int argc,char** argv) {
    using namespace length_check;
    if (argc!=2) {std::cerr << "usage: length OUTPUT.csv\n"; return 1;}
    std::ofstream out(argv[1]);
    if (!out) return 1;
    out << std::setprecision(12)
        << "point,cohort,seed,n_steps,mode,mult,width,mean_iei,n_ev,n_av,mean_S,mean_D,"
           "gamma_n,gamma_top,tau_3,ks_s3,alp_2,ks_d2,gam_2_30,tau_w,ks_sw,alp_w,ks_dw\n";
    for (int j=0;j<5;++j)
        path(out,points[0],777000+j,{60});
    for (const auto& p:points) {
        std::vector<int> lengths{15,30,60,120};
        if (p.name=='A') lengths.push_back(240);
        for (int j=0;j<5;++j) path(out,p,p.first_seed+j,lengths);
    }
    return !out;
}
