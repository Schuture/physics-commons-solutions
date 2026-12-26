#include "glass2d.hpp"
#include <chrono>
#include <cstdlib>
#include <filesystem>

namespace fs = std::filesystem;

int main(int argc, char **argv) {
    std::string model = "PIPL2D";
    int N = 1024;
    int seed_start = 0;
    int n_cfg = 10;
    double Tp = 0.08;
    int sweeps = 2000;
    double swap_prob = 0.25;
    double f_tol = 1e-11;
    std::string outdir = "data/test", from;
    double rho_override = -1.0;

    for (int a = 1; a < argc; ++a) {
        std::string k = argv[a];
        if (k == "--model" && a + 1 < argc)
            model = argv[++a];
        else if (k == "--N" && a + 1 < argc)
            N = std::atoi(argv[++a]);
        else if (k == "--seed_start" && a + 1 < argc)
            seed_start = std::atoi(argv[++a]);
        else if (k == "--n_cfg" && a + 1 < argc)
            n_cfg = std::atoi(argv[++a]);
        else if (k == "--Tp" && a + 1 < argc)
            Tp = std::atof(argv[++a]);
        else if (k == "--sweeps" && a + 1 < argc)
            sweeps = std::atoi(argv[++a]);
        else if (k == "--swap" && a + 1 < argc)
            swap_prob = std::atof(argv[++a]);
        else if (k == "--ftol" && a + 1 < argc)
            f_tol = std::atof(argv[++a]);
        else if (k == "--rho" && a + 1 < argc)
            rho_override = std::atof(argv[++a]);
        else if (k == "--from" && a + 1 < argc)
            from = argv[++a];
        else if (k == "--outdir" && a + 1 < argc)
            outdir = argv[++a];
        else
            throw std::invalid_argument("unrecognized or incomplete option " + k);
    }

    if (N < 4 || n_cfg < 1 || seed_start < 0 || sweeps < 0 || f_tol <= 0)
        throw std::invalid_argument("generator parameters");
    fs::create_directories(outdir);
    auto mp = g2d::make_model(model, rho_override);

    std::ofstream meta(outdir + "/meta_" + std::to_string(seed_start) + ".csv");
    meta << "id,N,L,Tp,u_per_N,P,sxy,G_aff,K_aff,fire_steps,fmax,time_s\n";

    for (int idx = seed_start; idx < seed_start + n_cfg; ++idx) {
        auto t0 = std::chrono::steady_clock::now();
        std::mt19937_64 rng(1000003ULL * (uint64_t)(idx + 1) + 7919ULL * (uint64_t)N +
                            (uint64_t)(Tp * 10000));
        g2d::System sys;
        int fsteps = -1;
        if (!from.empty()) {
            sys.load_config(from + "/c" + std::to_string(idx) + ".cfg", N, mp);
        } else {
            sys.init_random(N, mp, rng);
            sys.soft_relax(400);
            // Finite MC protocol. No equilibrium assumption.
            if (Tp < 0.25) {
                double Th = (model == "PIPL2D") ? 0.40 : 1.2;
                sys.equilibrate_mc(Th, std::max(100, sweeps / 5), swap_prob, 0.20, rng);
                // Smooth anneal in 2 intermediate steps
                sys.equilibrate_mc(0.5 * (Th + Tp), std::max(100, sweeps / 4), swap_prob, 0.15, rng);
            }
            sys.equilibrate_mc(Tp, sweeps, swap_prob, 0.12, rng);
            fsteps = sys.minimize_fire(f_tol, 120000, 0.008);
        }
        sys.refx.clear(); // rebuild bonds in a fixed order, also on reload
        sys.compute_forces(true);
        double fmax = 0.0;
        for (int i = 0; i < N; ++i)
            fmax = std::max(fmax, std::max(std::abs(sys.fx[i]), std::abs(sys.fy[i])));
        double P = -0.5 * (sys.sxx + sys.syy);

        std::string base = outdir + "/c" + std::to_string(idx);
        if (!std::isfinite(sys.energy) || fmax > f_tol)
            throw std::runtime_error("force tolerance");
        sys.save_config(base + ".cfg");
        sys.save_hessian(base + ".hess");

        std::vector<double> XiP;
        double K_aff = 0.0;
        sys.compute_bulk_affine(XiP, K_aff);
        {
            std::ofstream bf(base + ".bulk", std::ios::binary);
            bf.write((char *)&K_aff, sizeof(double));
            bf.write((char *)XiP.data(), 2 * N * sizeof(double));
            if (!bf)
                throw std::runtime_error("bulk write");
        }

        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        meta << idx << "," << N << "," << std::setprecision(17) << sys.L << "," << Tp << ","
             << sys.energy / N << "," << P << "," << sys.sxy << "," << sys.G_aff << "," << K_aff << ","
             << fsteps << "," << fmax << "," << dt << "\n";
        meta.flush();
        std::cout << "[" << model << " N=" << N << " Tp=" << Tp << " #" << idx << "] "
                  << "u/N=" << std::setprecision(5) << sys.energy / N << " P=" << P
                  << " fsteps=" << fsteps << " fmax=" << std::scientific << std::setprecision(1) << fmax
                  << std::fixed << std::setprecision(2) << " t=" << dt << "s\n";
    }
    return 0;
}
