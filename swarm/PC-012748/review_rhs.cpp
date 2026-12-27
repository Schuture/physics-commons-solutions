// Isothermal, constant-source segment of the submitted network for SciPy.
// LSODA restarts at each ON/OFF boundary. No cycle extrapolation or
// state clipping here. All tails and counters evolve as ODE variables.
#define CD_SIM_LIBRARY
#include "cd_sim.cpp"

struct RHS {
    Network net;
    Network::TempRates rates;
    std::vector<double> scratch;
    explicit RHS(const Params& p) {
        net.build(p);
        net.eval_rates(p.T0, rates);
        scratch.resize(net.n_tot);
    }
};

extern "C" {
RHS* make_model(const char* options) {
    Params p;
    std::istringstream input(options);
    std::string kv;
    while (input >> kv) apply_kv(p, kv);
    return new RHS(p);
}

int model_size(const RHS* m) { return m->net.n_tot; }
void free_model(RHS* m) { delete m; }

void rhs(const RHS* m, double K, const double* y, double* dy) {
    m->net.eval_rhs_jac(y, m->rates, K, K, dy, nullptr, dy + m->net.n_sp);
}

void jac(RHS* m, double K, const double* y, double* J) {
    m->net.eval_rhs_jac(y, m->rates, K, K, m->scratch.data(), J, nullptr, true);
}
}
