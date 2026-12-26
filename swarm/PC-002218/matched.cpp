// Short size controls for PC-002218. Reuse the posted LJTS integrator, local order
// parameter and NPT couplings. All boxes start from the same type of grid.
// CSV output is sufficient to find crossings and check their geometry directly.
#define LJ_SPINODAL_LIBRARY
#include "lj_spinodal.cpp"

static void run_control(int hundredths, int side, int rep,
                        std::ostream &history, std::ostream &hits) {
    Args a;
    a.T = hundredths / 100.0;
    a.N = side*side*side;
    a.T_eq = 3.0;
    a.tauT = 0.2;
    a.tauP = 0.5;
    a.betaT = 0.02;
    a.P = 5.68;
    a.dt = 0.005;
    a.thermo = "csvr";
    a.baro = "crescale";
    a.sample_every = 20;
    a.eq_steps = 1000;
    a.prod_steps = 8000;
    // Temperature, side length and replicate get disjoint sets of seeds.
    a.seed = 523400000ULL + hundredths*1000000ULL + side*1000ULL + rep;
    RNG rng(a.seed);
    System sys;
    sys.pot.init(parse_pot("ljts"), 2.5);
    sys.allocate(a.N);
    sys.Lx = sys.Ly = sys.Lz = side;
    for (int i = 0; i < a.N; ++i) {
        sys.x[i] = i/(side*side) + 0.5;
        sys.y[i] = (i/side)%side + 0.5;
        sys.z[i] = i%side + 0.5;
    }
    sys.assign_velocities(a.T_eq, rng);
    sys.compute_forces();
    for (int i = 0; i < a.eq_steps; ++i) npt_step(sys, a, a.T_eq, rng);
    const double scale = std::sqrt(a.T / sys.T_inst());
    for (int i = 0; i < a.N; ++i) {
        sys.vx[i] *= scale; sys.vy[i] *= scale; sys.vz[i] *= scale;
    }
    // Include t=0 as an initial structure check and retain every sampled frame
    // through the first nmax >= 40, or through t=40 when no crossing occurs.
    for (int step = 0; step <= a.prod_steps; ++step) {
        if (step > 0) npt_step(sys, a, a.T, rng);
        if (step % a.sample_every) continue;
        const auto op = sys.compute_ops(1.4, 0.5, 10, false, false);
        const int c10 = std::count_if(op.cluster_sizes.begin(), op.cluster_sizes.end(),
                                      [](int n){ return n >= 10; });
        history << a.T << ',' << a.N << ',' << a.seed << ',' << step << ','
                << sys.Lx << ',' << op.nmax << ',' << op.nsolid << ',' << c10
                << ',' << op.nmax_q6bar << ',' << op.Q6 << '\n';
        if (op.nmax >= 40) {
            // Periodic coordinates in LJ length units. Save all particles to
            // allow an independent check of solid labels at the crossing.
            for (int i = 0; i < a.N; ++i)
                hits << a.seed << ',' << sys.x[i] << ',' << sys.y[i] << ','
                     << sys.z[i] << ',' << int(sys.is_solid[i]) << '\n';
            break;
        }
    }
    history.flush();
    hits.flush();
    if (!history || !hits) throw std::runtime_error("failed to write control data");
}

int main(int argc, char **argv) {
    if (argc != 4 && argc != 5) {
        std::cerr << "usage: matched OUTPUT_PREFIX FIRST_REPLICATE LAST_REPLICATE"
                     " [SKIP_FINISHED_IN_FIRST]\n";
        return 1;
    }
    const int first = std::stoi(argv[2]), last = std::stoi(argv[3]);
    int skip = (argc == 5 ? std::stoi(argv[4]) : 0);
    if (first < 1 || last < first || last > 999 || skip < 0 || skip > 8) return 2;
    std::ofstream history(std::string(argv[1]) + "_history.csv");
    std::ofstream hits(std::string(argv[1]) + "_hits.csv");
    if (!history || !hits) return 3;
    history << std::setprecision(15) << "T,N,seed,step,L,nmax,nsolid,c10,nmax_q6bar,Q6\n";
    hits << std::setprecision(15) << "seed,x,y,z,solid\n";
    for (int r = first; r <= last; ++r) {
        for (int h : {58,65,46}) {
            for (int side : {8,10,13}) {
                if (skip > 0) { --skip; continue; }
                run_control(h, side, r, history, hits);
                std::cerr << "finished replicate " << r << " T=" << h/100.0
                          << " N=" << side*side*side << '\n';
            }
        }
    }
}
