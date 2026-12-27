// Independent pressure response on four individual inherent structures.
// Build as a single translation unit. No eigenvalue package is required.
#define main glass_driver_main
#include "glass3d.cpp"
#undef main

void pressure_test(const char *name, const char *pot, double kappa, double rho,
                   uint64_t seed, int sweeps) {
    Params p;
    p.N = 256;
    p.kappa = kappa;
    p.pot = parse_pot(pot, p.pot_m);
    p.rho = rho;
    p.precompute();
    std::mt19937_64 rng(seed + 1000003ULL);
    System sys;
    sys.init_random(p, rng);
    sys.soft_melt(rng);
    double dr = 0.2;
    sys.equilibrate_swap(p.Tp, sweeps, dr, rng);
    auto x = sys.pos;
    auto result = sys.minimize_hybrid(x, 1e-12);
    if (result.fnorm >= 1e-9 || sys.use_cells) std::exit(2);
    auto H = sys.build_hessian(x);
    double response = sys.solve_nonaffine_dot(H, H.xi_bulk, 1e-9)/p.vol;
    double K = H.K_born - response/9.;
    for (double h : {1e-4, 5e-5, 2.5e-5}) {
        double pressure[2], residual[2];
        for (int i : {0,1}) {
            // Both directions start from the same zero-strain minimum.
            System test = sys;
            test.p.rho = rho/(1. + (2*i-1)*h);
            test.p.precompute();
            auto y = x;
            for (auto &coord : y) coord *= test.p.L/p.L;
            auto relaxed = test.minimize_hybrid(y, 1e-11);
            residual[i] = relaxed.fnorm;
            pressure[i] = test.build_hessian(y).pressure;
        }
        double Kfd = (pressure[0] - pressure[1])/(2*h);
        std::cout << name << ",0,0," << h << "," << H.pressure << ","
                  << H.K_born << "," << H.K_born-response << "," << K << ","
                  << pressure[0] << "," << pressure[1] << ","
                  << residual[0] << "," << residual[1] << "," << Kfd << ","
                  << std::abs((Kfd-K)/K) << "\n" << std::flush;
    }
}

int main() {
    std::cout << std::setprecision(16);
    std::cout << "prefix,pid,qid,h,p0,K_born,K_old,K,p_minus,p_plus,"
                 "fnorm_minus,fnorm_plus,K_fd,relative_error\n";
    pressure_test("N256_m2_T01", "m2", 6, 1., 201, 4500);
    pressure_test("N256_m3_T01", "m3", 20, 1., 202, 4500);
    pressure_test("N256_minf_T01", "minf", 6, 1., 203, 4500);
    pressure_test("N256_minf_rho13", "minf", 6, 1.3, 403, 3500);
}
