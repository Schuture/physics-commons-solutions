// Independent randomized integrations for the PC-004380 review.
// g++ -O3 -std=c++17 -fno-math-errno -fcx-limited-range ifi_batches.cpp -o ifi
// Uses the header-only Sobol engine from Boost.Random.
#define PC_IFI_BATCHES
#include "qed_mc.cpp"
#include <boost/random/sobol.hpp>
#include <stdexcept>

// A fresh, independently randomized digital net for each stratum and each
// populated (nI,nF) cell. Each point has uniform marginals jointly over its
// coordinates under random digital shifts. Never treat points in a net as iid.
struct Net {
    static constexpr bool is_net = true;
    static constexpr int D=50, K=32; // two f angles, 4 variables per photon
    using V = std::array<uint64_t,D>;
    using Matrix = std::array<V,K>;
    RNG prng;
    int dim=0, j=0;
    V state{};
    Matrix dir{};
    explicit Net(uint64_t seed) : prng(seed) {}

    // Consecutive Sobol points on the two sides of 2^k differ by one
    // direction column (Gray order). Boost skips point zero.
    static Matrix directions() {
        boost::random::sobol gen(D);
        Matrix m{};
        for (int k=0;k<K;++k) {
            const uint64_t n = 1ULL << k;
            if (k) {
                gen.seed(n-2);
                for (auto& x : m[k]) x = gen();
            }
            gen.seed(n-1);
            for (auto& x : m[k]) x ^= gen();
        }
        return m;
    }
    void start(int dimension) {
        static const Matrix src=directions();
        if (dimension>D) throw std::runtime_error("dimension");
        dim=dimension;
        for (int d=0;d<dim;++d) {
            // Multiply direction columns by an independent binary lower
            // triangular matrix (MSB first), diagonal 1; shift each dimension.
            uint64_t cols[K];
            for (int b=0;b<K;++b) {
                uint64_t one = 1ULL << (63-b);
                cols[b]=one | (prng.next_u64() & (one-1));
            }
            for (int k=0;k<K;++k) {
                uint64_t z=src[k][d], w=0;
                while (z) {
                    int a=__builtin_clzll(z);
                    if (a>=K) throw std::runtime_error("unexpected Sobol column");
                    w ^= cols[a]; z ^= 1ULL << (63-a);
                }
                dir[k][d]=w;
            }
            state[d]=prng.next_u64();
        }
    }
    void point(uint64_t i) {
        if (i) {
            auto& col = dir[__builtin_ctzll(i)];
            for (int d=0;d<dim;++d) state[d]^=col[d];
        }
        j=0;
    }
    inline double uniform() {
        if (j>=dim) throw std::runtime_error("net point overrun");
        return (state[j++] >> 11) * 0x1.0p-53;
    }

    // Exact conditional product-Poisson probabilities up to n=12. Use
    // systematic randomized rounding: E[N_if] = N2 * p_if. Each populated
    // cell receives a separate scrambled net of length N_if (a prefix).
    struct Cell { long long end; int ni,nf; };
    std::vector<Cell> cells;
    size_t cell=0;
    long long offset=0;
    void start_multi(double mi,double mf,long long N2) {
        cells.clear(); cell=0; offset=0;
        long double wi[13]={1}, wf[13]={1}, total=0, cum=0;
        for(int n=1;n<=12;++n) {
            wi[n]=wi[n-1]*mi/n; wf[n]=wf[n-1]*mf/n;
            if(n>=2) for(int a=0;a<=n;++a) total+=wi[a]*wf[n-a];
        }
        const double shift=prng.uniform();
        long long end=0;
        for(int n=2;n<=12;++n) for(int a=0;a<=n;++a) {
            cum+=wi[a]*wf[n-a];
            auto next=(long long)std::floor(N2*(cum/total)+shift);
            if (next>end) cells.push_back({next,a,n-a});
            end=next;
        }
        if (end!=N2) throw std::runtime_error("cell counts");
    }
    void multiplicities(long long i, int& ni, int& nf) {
        if (i==cells[cell].end) { ++cell; offset=i; }
        ni=cells[cell].ni; nf=cells[cell].nf;
        if (i==offset) start(2+4*(ni+nf));
        point(i-offset);
    }
};

// Checks of the integration rule, separate from the physics self-tests.
// Use local generators to leave the production random streams untouched.
void check_net() {
    constexpr unsigned N=1024;
    boost::random::sobol ref(Net::D);
    const auto dir=Net::directions();
    Net plain(8128), scrambled(8129);
    plain.dim=Net::D; plain.dir=dir;
    scrambled.start(Net::D);
    bool hit[Net::D][N]={};
    for (unsigned i=0;i<N;++i) {
        plain.point(i); scrambled.point(i);
        for (int d=0;d<Net::D;++d) {
            if (plain.state[d]!=(i ? ref() : 0))
                throw std::runtime_error("Sobol sequence differs from Boost");
            unsigned bin=unsigned(N*scrambled.uniform());
            if (bin>=N || hit[d][bin])
                throw std::runtime_error("scrambled Sobol marginal imbalance");
            hit[d][bin]=true;
        }
    }
    // Check every column, including columns above the 1024-point test.
    for (int j=10;j<Net::K;++j) {
        uint64_t index=(1ULL<<j)+37, gray=index^(index>>1);
        ref.seed(index-1);
        for (int d=0;d<Net::D;++d) {
            uint64_t x=0;
            for (int b=0;b<=j;++b) if ((gray>>b)&1) x^=dir[b][d];
            if (x!=ref()) throw std::runtime_error("Sobol column mismatch");
        }
    }
    auto intensity=[](const Flavor& f) {
        return 2*f.Q*f.Q*(ALPHA_0/PI)*(std::log(MZ*MZ/(f.m*f.m))-1)*std::log(1.e4);
    };
    const double a=intensity(make_flavor("e"));
    for (auto label : {"mu","c","b"}) {
        double b=intensity(make_flavor(label)), norm=0;
        for (int n=2;n<=12;++n) norm+=std::pow(a+b,n)/std::tgamma(n+1.);
        constexpr int points=1<<21;
        scrambled.start_multi(a,b,points);
        int counts[13][13]={}, end=0;
        for (auto cell : scrambled.cells) {
            counts[cell.ni][cell.nf]+=int(cell.end)-end;
            end=int(cell.end);
        }
        if (end!=points) throw std::runtime_error("stratum count mismatch");
        for (int n=2;n<=12;++n) for (int i=0;i<=n;++i) {
            double p=std::pow(a,i)*std::pow(b,n-i)/
                (std::tgamma(i+1.)*std::tgamma(n-i+1.)*norm);
            if (std::abs(counts[i][n-i]-points*p)>1.00000001)
                throw std::runtime_error("conditional multiplicity count mismatch");
        }
    }
    std::cerr<<"[NET] Boost directions, 50 scrambled marginals and multiplicity counts OK\n";
}

constexpr int cuts[]={0,1,2,3,4,5,6,14};
void write_batch(std::ostream& out,const RunConfig& c, const RunResult& r) {
    out << std::setprecision(17) << "{\"seed\":" << c.seed << ",\"sums\":{";
    for (int l: cuts) {
        if (l!=0) out << ",";
        out << "\"" << SEL_NAMES[l] << "\":[";
        for (int j=0;j<3;++j) {
            const auto& a=r.acc[6+2*j][l];
            if (j!=0) out << ",";
            out << "[" << a.sw << "," << a.sfb << "]";
        }
        out << "]";
    }
    out << "},\"cumulative_S4\":[";
    for (int i=0;i<2;++i) for(int j=0;j<3;++j) {
        const auto& a=r.partial[i][j][5];
        if (i || j) out << ",";
        out << "[" << a.sw << "," << a.sfb << "]";
    }
    out << "]}";
}

int main(int argc, char** argv) {
    if (argc==2 && std::string(argv[1])=="selftest") {
        run_self_tests();
        check_net();
        return 0;
    }
    if (argc != 10 && argc != 11) {
        std::cerr << "Usage: ifi net|iid|compare out.json mu|b|c eps batches firstseed N0 N1 N2 [mass_GeV]\n";
        return 2;
    }
    run_self_tests();
    const std::string mode=argv[1];
    const int batches=std::stoi(argv[5]);
    RunConfig c;
    c.flavor=argv[3]; c.eps=std::stod(argv[4]); c.seed=std::stoull(argv[6]);
    c.count0=std::stoll(argv[7]); c.count1=std::stoll(argv[8]);
    const auto n2=std::stoll(argv[9]);
    c.n_events=c.count0+c.count1+n2;
    if (argc == 11) {
        double m_ov = std::stod(argv[10]);
        if (!(m_ov > 0.0 && m_ov < 0.49 * MZ)) return 2;
        if (c.flavor == "b") c.m_b = m_ov;
        else if (c.flavor == "c") c.m_c = m_ov;
        else return 2;
    }
    if ((mode!="net" && mode!="iid" && mode!="compare") ||
        (c.flavor!="mu" && c.flavor!="b" && c.flavor!="c") ||
        !(c.eps>0 && c.eps<1) || batches<=0 ||
        std::min({c.count0,c.count1,n2})<=0 || c.n_events>=(1LL<<32)) return 2;
    const double m_eff = make_flavor(c.flavor, c.m_b, c.m_c, c.m_q).m;
    std::ofstream out(argv[2]); out.exceptions(std::ios::failbit | std::ios::badbit);
    out << "{\"mode\":\"" << mode << "\",\"flavor\":\"" << c.flavor
        << "\",\"eps\":" << c.eps << ",\"rts\":" << MZ << ",\"m_f\":" << std::setprecision(12) << m_eff
        << ",\"counts\":[" << c.count0 << "," << c.count1 << "," << n2
        << "],\"schemes\":[\"CEEX2\",\"CEEX2_noIFI\",\"CEEX2_noFSR\"],"
           "\"columns\":[\"sum_w_nb\",\"sum_signed_w_nb\"],\"batches\":[\n";
    for(int b=0;b<batches;++b,++c.seed) {
        const auto r=(mode=="net") ? simulate_channel<true,Net>(c) : simulate_channel<true>(c);
        if (mode=="compare") {
            auto full=simulate_channel(c);
            double largest=0.;
            for(int j : {6,8,10}) for (int l: cuts) {
                const auto& a=r.acc[j][l]; const auto& t=full.acc[j][l];
                const double diff=std::max(std::abs(a.sw-t.sw), std::abs(a.sfb-t.sfb))/std::abs(t.sw);
                if (!(diff<=1e-11))
                    throw std::runtime_error("mismatch between full and focused runs");
                largest=std::max(largest,diff);
            }
            std::cerr<<"[COMPARE] "<<c.flavor<<" max difference relative to total weight "<<largest<<"\n";
        }
        write_batch(out,c,r);
        out << (b+1==batches ? "\n]}\n" : ",\n") << std::flush;
        auto asym=[&](int l,int j){auto& a=r.acc[j][l];return a.sfb/a.sw;};
        std::cerr << "[batch " << b+1 << "/" << batches << "] " << c.flavor
                  << " seed=" << c.seed << " S4=" << asym(5,6)-asym(5,8)
                  << " V99=" << asym(14,6)-asym(14,8) << "\n";
    }
}
