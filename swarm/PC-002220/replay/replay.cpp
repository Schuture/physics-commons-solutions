// Deterministic single-thread replay of selected archived FFS segments.
// Never change a parent pool by rerunning fewer shots. Use the archived
// successful-shot indices and cross-check each RNG choice and stopping time.
#define ICE0_LIBRARY
#include "../water_ice0.cpp"
#include <map>
#include <type_traits>

using namespace std;
namespace fs = std::filesystem;
using Key = pair<int,int>;

static void require(bool good, string what) {
    if (!good) throw runtime_error(what);
}

static string stem(Key k) {
    return "s"+to_string(k.first)+"_"+to_string(k.second);
}

struct Task {
    Key key, previous;
    int root, parent, pool, succ, n_obs;
    double t;
};

static constexpr double dt=.005, P=1, tauT=.15, tauP=2;
static constexpr int N=1000, stride=100, limit=85;

// Reloading full-precision coordinates is sufficient at a branching point.
// The historical code assigns fresh velocities and rebuilds all force lists.
static void save(const SimBox &b, const fs::path &name) {
    ofstream f(name);
    f << setprecision(17) << b.N << " " << b.Lx << " " << b.Ly << " " << b.Lz << "\n";
    for (int i=0;i<b.N;++i) f << b.x[i] << " " << b.y[i] << " " << b.z[i] << "\n";
    f.close();
    require(bool(f),"failed to save coordinates");
}

// Keep raw counts and C++ results separate so the latter can be checked
// independently. Renaming the summary last marks a finished segment.
static void record(const fs::path &base, const Task &t, const SegStats &g, const SimBox &end) {
    string key=(base/stem(t.key)).string();
    require(g.n_obs==t.n_obs, key+" differs in length from the archive");
    if (t.succ) save(end,key+".xyz");
    ofstream a(key+".frames");
    a << "stage,trial,root,obs"; SurfaceFrame::header(a); a << "\n";
    for (size_t i=0;i<g.frames.size();++i) {
        a << t.key.first << "," << t.key.second << "," << t.root << "," << i;
        g.frames[i].write(a);
        a << "\n";
    }
    a.close();
    require(bool(a),"failed to save frames");
    ofstream f(key+".tmp");
    f << setprecision(17);
    f << "stage,trial,succ,parent,root,t_ps,n_obs,max_c0_ring,max_c0_ring_nonI1,max_c0_qt08,max_c0_4a,max_c0_q12,"
         "max_c0_ring_pre,max_c0_qt08_pre,max_c0_4a_pre,max_c0_q12_pre,max_c0_q12_i1eq0,"
         "max_i0_ring_int,max_i0_qt08_int,max_i0_4a_int,max_i0_q12_int,max_i0_q12_in_maxq,n_esurf_obs,"
         "esurf_iso5,n_esurf_iso5,esurf_ring,n_esurf_ring,esurf_qt08,n_esurf_qt08,esurf_q12,n_esurf_q12\n";
    f << t.key.first << "," << t.key.second << "," << t.succ << "," << t.parent << "," << t.root << ","
      << t.t << "," << g.n_obs << "," << g.max_c0_ring << "," << g.max_c0_ring_nonI1 << ","
      << g.max_c0_qt08 << "," << g.max_c0_4a << "," << g.max_c0_q12 << ","
      << g.max_c0_ring_pre << "," << g.max_c0_qt08_pre << "," << g.max_c0_4a_pre << ","
      << g.max_c0_q12_pre << "," << g.max_c0_q12_i1eq0 << "," << g.max_i0_ring_int << ","
      << g.max_i0_qt08_int << "," << g.max_i0_4a_int << "," << g.max_i0_q12_int << ","
      << g.max_i0_q12_in_maxq << "," << g.n_esurf_obs;
    for (const Mean &m : {g.esurf.iso5,g.esurf.ring,g.esurf.qt08,g.esurf.q12})
        f << "," << m.value() << "," << m.n;
    f << "\n";
    f.close();
    require(bool(f),"failed to save summary");
    fs::rename(key+".tmp",key+".csv");
}

// The optional local restart file is only for an interrupted source in the
// same executable and work directory. Save at a segment boundary or while
// waiting to re-arm, so there is never an unfinished SegStats to serialize.
struct Restart {
    int step=0, root=0, nbg=0;
    bool armed=false;
    double start=0.;
    uint64_t written=0;
    template<class IO>
    void transfer(IO &f, SimBox &b, XorShift64 &rng) {
        auto field=[&](auto &v){
            if constexpr (is_same_v<IO,ifstream>) f.read((char*)&v,sizeof(v));
            else f.write((char*)&v,sizeof(v));
        };
        auto vec=[&](auto &v){
            uint64_t n=v.size();
            field(n); require(n<=1000000,"invalid checkpoint");
            if constexpr (is_same_v<IO,ifstream>) {
                v.resize(n); f.read((char*)v.data(),n*sizeof(v[0]));
            } else f.write((char*)v.data(),n*sizeof(v[0]));
        };
        field(step); field(root); field(nbg); field(armed); field(start); field(written);
        field(rng.s); field(rng.has_spare); field(rng.spare);
        field(b.Lx); field(b.Ly); field(b.Lz); field(b.pe); field(b.vir);
        vec(b.x); vec(b.y); vec(b.z); vec(b.vx); vec(b.vy); vec(b.vz);
        vec(b.fx); vec(b.fy); vec(b.fz); vec(b.v_off); vec(b.v_idx);
        field(b.v_valid); field(b.v_skin); field(b.v_rc_built); field(b.v_disp_cum);
        require(bool(f),"source checkpoint I/O failure");
    }
};

struct Context {
    string model;
    fs::path base;
    uint64_t seed;
    double T;
    vector<int> lambda;
    int max_steps, segment_steps;
    // Save a full-precision example at the first eligible frame of a segment.
    void example(const Task &t, const SimBox &b, const SegStats &g) const {
        if (g.esurf.iso5.n==1 && g.frames.back().eligible(limit) &&
            g.frames.back().iso5.outside()>0)
            save(b,base/(stem(t.key)+".example"));
    }

    void source(const vector<Task> &plan) const {
        map<int, Task> roots;
        for (const auto &t:plan) if (t.key.first==1) roots.emplace(t.root,t);
        require(!roots.empty(),"no roots");
        // The engine trims the pool only after collecting all crossings.
        // Root IDs retain chronological order before the shuffle.
        int last=roots.rbegin()->first;
        bool ready=true;
        for (const auto &[r,t]:roots)
            if (!fs::exists(base/(stem(t.key)+".csv"))) ready=false;
        if (ready && fs::exists(base/"background.csv")) return;
        SimBox b;
        XorShift64 rng(seed+1000003ULL);
        b.model=model;
        Restart restart;
        auto checkpoint=base/"source.chk";
        auto log=base/"background.tmp";
        ofstream bg;
        if (fs::exists(checkpoint) && fs::exists(log)) {
            b.resize(N);
            ifstream f(checkpoint,ios::binary);
            restart.transfer(f,b,rng);
            require(fs::file_size(log)>=restart.written,"truncated background");
            fs::resize_file(log,restart.written);
            bg.open(log,ios::app);
            cout << model << " restarting at step " << restart.step << endl;
        } else {
            b.init_liquid_grid(N,rng);
            b.init_velocities(360,rng); b.compute_forces(true);
            for (int k=0;k<1500;++k) b.step_md(dt,360,P,true,rng,tauT,tauP);
            b.init_velocities(T,rng); b.compute_forces(true);
            for (int k=0;k<4000;++k) b.step_md(dt,T,P,true,rng,tauT,tauP);
            bg.open(log);
            bg << "segment,obs"; SurfaceFrame::header(bg); bg << "\n";
        }
        bool armed=restart.armed;
        int nroot=restart.root, nbg=restart.nbg;
        double start=restart.start;
        SegStats g;
        // Counts include the arming sample, except after a background flush.
        for (int s=restart.step+1;s<=max_steps;++s) {
            if ((s-1)%stride==0 && (!armed || !g.n_obs) &&
                ((s-1)%1000==0 || nroot!=restart.root || nbg!=restart.nbg)) {
                bg.flush();
                restart={s-1,nroot,nbg,armed,start,uint64_t(bg.tellp())};
                ofstream f(base/"source.part",ios::binary);
                restart.transfer(f,b,rng);
                f.close(); require(bool(f),"checkpoint save failure");
                fs::rename(base/"source.part",checkpoint);
            }
            b.step_md(dt,T,P,true,rng,tauT,tauP);
            if (s%stride) continue;
            if (s%10000==0) cout << model << " source " << s << " steps, "
                << nroot << " roots, " << nbg << " background intervals" << endl;
            auto st=analyze_ice_structures(b);
            int q=st.n_Q12_max;
            double t=s*dt;
            if (!armed) {
                if (q<=lambda[0]) {
                    armed=true; start=t; g=SegStats{};
                    g.update(st,N,0.,limit,true);
                    if (roots.count(nroot)) example(roots.at(nroot),b,g);
                }
                continue;
            }
            g.update(st,N,t-start,limit,true);
            if (roots.count(nroot)) example(roots.at(nroot),b,g);
            if (q>=lambda[1]) {
                if (roots.count(nroot)) {
                    auto a=roots.at(nroot);
                    require(a.t==t-start,model+" crossing duration mismatch root "+to_string(nroot));
                    a.t=t-start;
                    record(base,a,g,b);
                }
                armed=false;
                if (nroot++==last) {
                    bg.close();
                    require(bool(bg),"failed to save background");
                    fs::rename(base/"background.tmp",base/"background.csv");
                    cout << model << " recovered source through root " << last
                         << " at step " << s << endl;
                    return;
                }
            } else if (q<=lambda[0] && t-start>=10.) {
                for (size_t i=0;i<g.frames.size();++i) {
                    bg << nbg << "," << i;
                    g.frames[i].write(bg); bg << "\n";
                }
                // This interval is a background, not the eventual crossing.
                if (roots.count(nroot)) fs::remove(base/(stem(roots.at(nroot).key)+".example"));
                ++nbg;
                g=SegStats{}; start=t;
            }
        }
        throw runtime_error("source has not reached last archived root");
    }

    void branch(Task t) const {
        if (t.key.first==1 || fs::exists(base/(stem(t.key)+".csv"))) return;
        int k=t.key.first-1;
        XorShift64 rng(seed+100000007ULL*k+7919ULL*(t.key.second+1));
        int parent=int(rng.next()%t.pool);
        require(parent==t.parent,"pool index mismatch");
        SimBox b; b.model=model;
        b.load_xyz_box((base/(stem(t.previous)+".xyz")).string());
        b.init_velocities(T,rng); b.compute_forces(true);
        SegStats g;
        for (int u=1;u<=t.n_obs;++u) {
            for (int s=0;s<stride;++s) b.step_md(dt,T,P,true,rng,tauT,tauP);
            auto st=analyze_ice_structures(b);
            g.update(st,N,u*stride*dt,limit,true);
            example(t,b,g);
            bool up=st.n_Q12_max>=lambda.at(k+1);
            bool down=st.n_Q12_max<=lambda.front();
            require(!(up || down) || u==t.n_obs,"earlier stop "+stem(t.key));
            if (u==t.n_obs) {
                require(up==bool(t.succ) && (up || down || u*stride==segment_steps),
                        "outcome mismatch "+stem(t.key));
                require(t.t==u*stride*dt,"time mismatch");
                t.succ=up; t.t=u*stride*dt; t.parent=parent;
            }
        }
        record(base,t,g,b);
    }
};

int main(int argc,char **argv) {
    if (argc!=4) {
        cerr << "Usage: replay MODEL PLAN WORK_DIRECTORY\n";
        return 1;
    }
    string model=argv[1];
    require(model=="mW" || model=="ML-mW","unknown model");
    bool mw=model=="mW";
    Context c{model,argv[3],mw?501ULL:1001ULL,mw?200.:206.,
         mw?vector<int>{1,4,7,11,16,22,30}:vector<int>{1,3,5,7,10,13,16,20,25},
         mw?120000:60000,mw?30000:24000};
    fs::create_directories(c.base);
    vector<Task> plan;
    ifstream f(argv[2]);
    Task t;
    while (f >> t.key.first >> t.key.second >> t.previous.first >> t.previous.second
             >> t.root >> t.parent >> t.pool >> t.succ >> t.n_obs >> t.t) plan.push_back(t);
    require(f.eof() && !plan.empty(),"missing or invalid plan");
    c.source(plan);
    int old=1;
    for (auto a:plan) {
        if (old!=a.key.first) {
            old=a.key.first;
            cout << model << " stage " << old << endl;
        }
        c.branch(a);
    }
    cout << model << " replay done, " << plan.size() << " rows" << endl;
}
