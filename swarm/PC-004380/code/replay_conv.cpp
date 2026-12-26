// Recover paired-event covariance missing from the original convergence file.
// g++ -O3 -std=c++17 replay_conv.cpp -o replay
#define PC_IFI_BATCHES
#include "qed_mc.cpp"

int main(int argc, char** argv) {
    if (argc!=2) { std::cerr << "Usage: replay out.json\n"; return 2; }
    run_self_tests();
    std::ofstream os(argv[1]);
    os.exceptions(std::ios::failbit | std::ios::badbit);
    os << std::setprecision(17)
       << "{\"flavor\":\"mu\",\"axes\":[\"stratum (0,1,multi)\",\"selection (S4,V_0.99)\","
          "\"hemisphere (B,F)\",\"sums (on,off,on2,off2,on*off)\"],\"runs\":[\n";
    const double eps[4]={1e-3,1e-4,1e-5,1e-6};
    const int sizes[3]={80000,400000,800000};
    // conv indices 0,2,4,6 (cutoff) and 8,9,10 (size). Then replay the
    // independent eight production batches, kept separate from both scans.
    for (int i=0;i<15;++i) {
        RunConfig c;
        c.eps=i<4 ? eps[i] : 1.e-4;
        c.n_events=i>=4 && i<7 ? sizes[i-4] : 400000;
        c.seed=i<4 ? 3001+2*i : (i<7 ? 4001 : 10041+i-7);
        auto r=simulate_channel<true,RNG,true>(c);
        os << "{\"source\":\"" << (i<7 ? "mc_conv" : "mc_main_batches")
           << "\",\"index\":" << (i<4 ? 2*i : (i<7 ? i+4 : 40+i-7))
           << ",\"eps\":" << c.eps << ",\"seed\":" << c.seed
           << ",\"N\":[" << c.n_events/5 << "," << c.n_events/2
           << "," << 3*c.n_events/10 << "],\"moments\":[";
        for(int h=0;h<3;++h) {
            os << (h ? ",[" : "[");
            for(int j=0;j<2;++j) {
                os << (j ? ",[" : "[");
                for (int sign=0;sign<2;++sign) {
                    auto& a=r.pairs[h][j][sign];
                    os << (sign ? ",[" : "[") << a.on << "," << a.off << ","
                       << a.on2 << "," << a.off2 << "," << a.cross << "]";
                }
                os << "]";
            }
            os << "]";
        }
        os << "]}" << (i==14 ? "\n]}\n" : ",\n") << std::flush;
        std::cerr << "[replay " << i+1 << "/15] seed=" << c.seed << " N=" << c.n_events << "\n";
    }
}
