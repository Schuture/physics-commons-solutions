// Replay the reviewer seeds and the original neighbouring rows with run_obs.
// The wider scan has a separate implementation of detection and binning.
// Using the old driver here provides an end-to-end check on the new one.
#define main original_grid_main
#include "sim_avalanche.cpp"
#undef main

int main(int argc, char** argv) {
    std::string path = (argc > 1) ? argv[1] : "data";
    std::ofstream out(path + "/replay.csv");
    if (!out) return 1;
    write_header(out);
    auto replay = [&](const std::string& tag, double m, double h, double rho,
                      double z, int64_t n, uint64_t seed) {
        ObsCfg c;
        c.group = "replay";
        c.label = tag + "_" + std::to_string(seed);
        c.m = m; c.h = h; c.filter = "exp"; c.tau_f = 5;
        c.noise_frac = rho; c.z_req = z; c.n_steps = n; c.seed = seed;
        c.dt_mults = {0.5,0.75,0.8,0.9,0.95,1.0,1.05,1.1,1.2,1.25,1.5,2.0};
        c.check_multi_phase = true;
        run_obs(out, path, c);
        out.flush();
        std::cerr << c.label << " replayed\n";
    };
    for (uint64_t i = 0; i < 5; i++)
        replay("A", 0.9998, 0.5, 1.3, 2.85, 60000000, 777000+i);
    replay("B", 0.999, 0.1, 1.5, 2.5, 30000000, 10105);
    replay("C", 0.999, 0.5, 1.5, 2.5, 30000000, 10113);
    replay("D", 0.999, 5.0, 1.5, 2.5, 30000000, 10111);
    return !out;
}
