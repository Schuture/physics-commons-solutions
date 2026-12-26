// Standalone checks of periodic cell lists and the Metropolis energy changes.
// Compile in the same way as gen_configs.cpp. Failure is a nonzero exit.
#include "glass2d.hpp"

static double brute_energy(const g2d::System &s) {
    double u = 0;
    for (int i = 0; i < s.N; ++i)
        for (int j = 0; j < i; ++j) {
            double dx = std::remainder(s.x[i] - s.x[j], s.L);
            double dy = std::remainder(s.y[i] - s.y[j], s.L);
            u += s.potential(dx * dx + dy * dy, s.pair(i, j));
        }
    return u;
}

static void verify_model(const std::string &name) {
    std::mt19937_64 rng(9142);
    g2d::System s;
    s.init_random(128, g2d::make_model(name), rng);
    s.soft_relax(400);
    s.equilibrate_mc(s.mp.ka ? .45 : .50, 50, s.mp.ka ? 0. : .25, .12, rng);
    // Shift the origin so that the first move explicitly crosses the box.
    const double shift = .05 - s.x[0];
    for (double &x : s.x)
        x = s.wrap(x + shift);
    s.refx.clear();
    s.compute_forces(true);
    double base = brute_energy(s);
    double list_error = std::abs(s.energy - base);
    double dx_error = 0, swap_error = 0;
    int boundary = 0;
    for (int idx = 0; idx < 256; ++idx) {
        int i = idx % s.N;
        double ox = s.x[i], oy = s.y[i];
        double nx = s.wrap(ox + .2 * (2. * s.uniform(rng) - 1.));
        double ny = s.wrap(oy + .2 * (2. * s.uniform(rng) - 1.));
        if (idx == 0)
            nx = s.wrap(ox - .12);
        boundary += (std::abs(nx - ox) > s.L * .5 || std::abs(ny - oy) > s.L * .5);
        const double predicted = s.delta_move(i, nx, ny);
        s.x[i] = nx;
        s.y[i] = ny;
        const double actual = brute_energy(s) - base;
        s.x[i] = ox;
        s.y[i] = oy;
        dx_error = std::max(dx_error, std::abs(actual - predicted) / (1 + std::abs(actual)));
        int j = (i + 1 + int((s.N - 1) * s.uniform(rng))) % s.N;
        double exchange = s.delta_swap(i, j) + s.delta_swap(j, i);
        std::swap(s.sigma[i], s.sigma[j]);
        std::swap(s.type[i], s.type[j]);
        double measured = brute_energy(s) - base;
        std::swap(s.sigma[i], s.sigma[j]);
        std::swap(s.type[i], s.type[j]);
        swap_error = std::max(swap_error, std::abs(measured - exchange) / (1 + std::abs(measured)));
    }
    if (!boundary || !(std::max({list_error, dx_error, swap_error}) < 1.e-9))
        throw std::runtime_error("cell-list or MC mismatch");
    std::cout << name << ",256," << boundary << "," << list_error << "," << dx_error << "," << swap_error
              << "\n";
}

int main() {
    std::cout << std::setprecision(12);
    std::cout << "model,trials_each,wrapped_moves,energy_error,move_scaled_error,swap_scaled_error\n";
    verify_model("PIPL2D");
    verify_model("KA2D");
}
