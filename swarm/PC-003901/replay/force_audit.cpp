// Inspect the two cache operations discussed in Section 4 of solution.md.
// Compile with -I. from the directory containing rfot_ups.cpp.
#define main archived_simulator_main
#include "rfot_ups.cpp"
#undef main

static double max_force_difference(const System& a, const System& b) {
    double maximum = 0.0;
    for (int i = 0; i < a.N; ++i) {
        maximum = std::max(maximum, std::hypot(a.fx[i] - b.fx[i], a.fy[i] - b.fy[i]));
    }
    return maximum;
}

int main() {
    Rng rng(12345);
    System prepared(144, 12.);
    prepared.init_diameters(rng);
    prepared.init_positions_random(rng);
    equilibrate_system(prepared, 0.2, 40, rng);

    // Compare the cache left by the final swap batch with a fresh evaluation.
    System test = prepared;
    test.compute_pair_forces();
    const double after_swap = max_force_difference(prepared, test);

    // Displace a copy slightly from its reference to give high Q with
    // nonzero bias forces. Apply the operator used to sample pair energies.
    RefOverlap reference(test);
    for (int i = 0; i < test.N; ++i) {
        test.x[i] += 0.08;
        test.y[i] += 0.01;
        test.wrap(test.x[i], test.y[i]);
    }
    test.compute_pair_forces();
    const double R = 4, K = PI * R * R * 0.22;
    const double q = reference.add_bias_force(test, 6., 6., R, K, false);
    const System biased = test;
    std::vector<double> particle_energies;
    test.compute_pair_forces(&particle_energies);
    const double after_profile = max_force_difference(biased, test);
    reference.add_bias_force(test, 6., 6., R, K, false);
    const double restored = max_force_difference(biased, test);
    std::cout << std::setprecision(10)
              << "cached vs recomputed after preparation swaps " << after_swap << "\n"
              << "Q " << q << "\n"
              << "biased vs cached after sampling pair energies " << after_profile << "\n"
              << "biased vs restored " << restored << "\n";
    return (q >= 0.55 && after_swap > 1e-8 && after_profile > 1e-8 && restored < 1e-12) ? 0 : 1;
}
