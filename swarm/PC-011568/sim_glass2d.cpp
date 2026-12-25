#include "glass2d_engine.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

using namespace g2d;

struct Args {
    std::string model = "IPL12";
    int N = 1024;
    double Tp = 0.20;
    double rho = -1.0; // auto default
    int nconf = 10;
    int seed0 = 1000;
    int eq_sweeps = 1600;
    double swap_prob = -1.0; // auto
    std::string out_prefix = "work/out";
    int do_phm = 1;
    int do_cqlm = 0;
    int do_dense = 0;
    int do_lanczos = 1;
    int lanczos_steps = 500;
    int do_dos_trace = 0;
    int dos_traces = 8;
    int do_pw = 1;
    int do_wave = 0;
    double wave_tmax = 120.0;
    double wave_dt = 0.02;
    double omega_max = 1.6;
    double harm_max = 2.0;
    int grid_m = 0; // auto
    double core_radius = 4.0;
    double dedup = 0.5;
    double phm_gtol = 1e-5;
    double cg_tol = 1e-7;
    int cg_max = 4000;
    int save_gam_grid = 1;
    double gam_wmax = 2.0;
    double gam_dw = 0.02;
    int anneal = 1;
    double ftol = 1e-12;
};

static Args parse_args(int argc, char** argv) {
    Args a;
    for (int i = 1; i + 1 < argc; i += 2) {
        std::string k = argv[i], v = argv[i + 1];
        if (k == "--model") a.model = v;
        else if (k == "--N") a.N = std::atoi(v.c_str());
        else if (k == "--Tp") a.Tp = std::atof(v.c_str());
        else if (k == "--rho") a.rho = std::atof(v.c_str());
        else if (k == "--nconf") a.nconf = std::atoi(v.c_str());
        else if (k == "--seed0") a.seed0 = std::atoi(v.c_str());
        else if (k == "--eq_sweeps") a.eq_sweeps = std::atoi(v.c_str());
        else if (k == "--swap_prob") a.swap_prob = std::atof(v.c_str());
        else if (k == "--out") a.out_prefix = v;
        else if (k == "--do_phm") a.do_phm = std::atoi(v.c_str());
        else if (k == "--do_cqlm") a.do_cqlm = std::atoi(v.c_str());
        else if (k == "--do_dense") a.do_dense = std::atoi(v.c_str());
        else if (k == "--do_lanczos") a.do_lanczos = std::atoi(v.c_str());
        else if (k == "--lanczos_steps") a.lanczos_steps = std::atoi(v.c_str());
        else if (k == "--do_dos_trace") a.do_dos_trace = std::atoi(v.c_str());
        else if (k == "--dos_traces") a.dos_traces = std::atoi(v.c_str());
        else if (k == "--do_pw") a.do_pw = std::atoi(v.c_str());
        else if (k == "--do_wave") a.do_wave = std::atoi(v.c_str());
        else if (k == "--wave_tmax") a.wave_tmax = std::atof(v.c_str());
        else if (k == "--wave_dt") a.wave_dt = std::atof(v.c_str());
        else if (k == "--omega_max") a.omega_max = std::atof(v.c_str());
        else if (k == "--harm_max") a.harm_max = std::atof(v.c_str());
        else if (k == "--grid_m") a.grid_m = std::atoi(v.c_str());
        else if (k == "--core_radius") a.core_radius = std::atof(v.c_str());
        else if (k == "--dedup") a.dedup = std::atof(v.c_str());
        else if (k == "--phm_gtol") a.phm_gtol = std::atof(v.c_str());
        else if (k == "--cg_tol") a.cg_tol = std::atof(v.c_str());
        else if (k == "--cg_max") a.cg_max = std::atoi(v.c_str());
        else if (k == "--gam_wmax") a.gam_wmax = std::atof(v.c_str());
        else if (k == "--gam_dw") a.gam_dw = std::atof(v.c_str());
        else if (k == "--anneal") a.anneal = std::atoi(v.c_str());
        else if (k == "--ftol") a.ftol = std::atof(v.c_str());
        else {
            std::fprintf(stderr, "Unknown arg: %s\n", k.c_str());
            std::exit(2);
        }
    }
    return a;
}

static ModelParams make_model(const Args& a) {
    ModelParams mp;
    if (a.model == "IPL12") { mp.type = ModelType::IPL; mp.ipl_n = 12.0; mp.rho = (a.rho > 0 ? a.rho : 1.0); }
    else if (a.model == "IPL10") { mp.type = ModelType::IPL; mp.ipl_n = 10.0; mp.rho = (a.rho > 0 ? a.rho : 1.0); }
    else if (a.model == "IPL8") { mp.type = ModelType::IPL; mp.ipl_n = 8.0; mp.rho = (a.rho > 0 ? a.rho : 1.0); }
    else if (a.model == "IPL6") { mp.type = ModelType::IPL; mp.ipl_n = 6.0; mp.rho = (a.rho > 0 ? a.rho : 1.0); }
    else if (a.model == "KALJ") { mp.type = ModelType::KALJ; mp.rho = (a.rho > 0 ? a.rho : 1.2); }
    else if (a.model == "HERTZ") { mp.type = ModelType::HERTZ; mp.rho = (a.rho > 0 ? a.rho : 0.90); }
    else { std::fprintf(stderr, "Bad model: %s\n", a.model.c_str()); std::exit(2); }
    return mp;
}

static double vdot(const std::vector<double>& a, const std::vector<double>& b) {
    double s = 0.0;
    for (size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
    return s;
}

// Plane-wave nonaffine coupling B_3^pw (exact zero-parameter defect-free benchmark!)
// Evaluates s_T, s_L = <|Xi . |k,lam>|^2 / k^2> over discrete PBC wavevectors (nx, ny)
// for both simple shear Xi_xy and engineering pure shear Xi_pure = 0.5*(Xi_0 - Xi_1).
// Returns (sT, sL, B3_pw_xy, B3_pw_pure, B3_pw_avg, eps_bar_pw)
struct PWResult {
    double sT_xy = 0, sL_xy = 0, B3_xy = 0;
    double sT_pu = 0, sL_pu = 0, B3_pu = 0;
    double B3_avg = 0;
    double sT_k1 = 0, sT_k2 = 0, sT_k3 = 0; // convergence vs wavevector shell!
};

static PWResult compute_pw_damping(const Glass2D& g, const std::vector<double> Xi[3],
                                   const Glass2D::ElasticInfo& el, int kmax_sq = 16) {
    PWResult pr;
    int dim = 2 * g.N;
    std::vector<double> Xi_pu(dim);
    for (int i = 0; i < dim; ++i) Xi_pu[i] = 0.5 * (Xi[0][i] - Xi[1][i]);
    double invN = 1.0 / g.N;

    double sumT_xy = 0, sumL_xy = 0, sumT_pu = 0, sumL_pu = 0;
    int cnt = 0;
    double s_sh[3] = {0, 0, 0};
    int c_sh[3] = {0, 0, 0};

    for (int nx = -4; nx <= 4; ++nx) {
        for (int ny = -4; ny <= 4; ++ny) {
            int n2 = nx * nx + ny * ny;
            if (n2 == 0 || n2 > kmax_sq) continue;
            // Only half-plane to avoid double counting k and -k
            if (nx < 0 || (nx == 0 && ny < 0)) continue;
            double kx = 2.0 * M_PI * nx * g.invL;
            double ky = 2.0 * M_PI * ny * g.invL;
            double k2 = kx * kx + ky * ky;
            double k = std::sqrt(k2);
            double exL = kx / k, eyL = ky / k;
            double exT = -eyL, eyT = exL;

            // Complex inner product sum_j (Xi_j . e) * exp(i k . R_j)
            double cT_xy = 0, sT_xy_i = 0, cL_xy = 0, sL_xy_i = 0;
            double cT_pu = 0, sT_pu_i = 0, cL_pu = 0, sL_pu_i = 0;
            for (int j = 0; j < g.N; ++j) {
                double ph = kx * g.x[j] + ky * g.y[j];
                double cs = std::cos(ph), sn = std::sin(ph);
                double xx = Xi[2][2 * j], xy = Xi[2][2 * j + 1];
                double px = Xi_pu[2 * j], py = Xi_pu[2 * j + 1];
                double t1 = xx * exT + xy * eyT, l1 = xx * exL + xy * eyL;
                double t2 = px * exT + py * eyT, l2 = px * exL + py * eyL;
                cT_xy += t1 * cs; sT_xy_i += t1 * sn;
                cL_xy += l1 * cs; sL_xy_i += l1 * sn;
                cT_pu += t2 * cs; sT_pu_i += t2 * sn;
                cL_pu += l2 * cs; sL_pu_i += l2 * sn;
            }
            // |Xi . |k,lam>|^2 = (1/N) * (Re^2 + Im^2)
            double vT_xy = invN * (cT_xy * cT_xy + sT_xy_i * sT_xy_i) / k2;
            double vL_xy = invN * (cL_xy * cL_xy + sL_xy_i * sL_xy_i) / k2;
            double vT_pu = invN * (cT_pu * cT_pu + sT_pu_i * sT_pu_i) / k2;
            double vL_pu = invN * (cL_pu * cL_pu + sL_pu_i * sL_pu_i) / k2;
            sumT_xy += vT_xy; sumL_xy += vL_xy;
            sumT_pu += vT_pu; sumL_pu += vL_pu;
            cnt++;
            int sh = (n2 <= 2) ? 0 : (n2 <= 8 ? 1 : 2);
            s_sh[sh] += 0.5 * (vT_xy + vT_pu);
            c_sh[sh]++;
        }
    }
    if (cnt > 0) {
        pr.sT_xy = sumT_xy / cnt; pr.sL_xy = sumL_xy / cnt;
        pr.sT_pu = sumT_pu / cnt; pr.sL_pu = sumL_pu / cnt;
    }
    pr.sT_k1 = c_sh[0] ? s_sh[0] / c_sh[0] : 0.0;
    pr.sT_k2 = c_sh[1] ? s_sh[1] / c_sh[1] : 0.0;
    pr.sT_k3 = c_sh[2] ? s_sh[2] / c_sh[2] : 0.0;

    if (el.vT > 0.0 && el.vL > 0.0) {
        double vT2 = el.vT * el.vT, vT4 = vT2 * vT2, vL4 = el.vL * el.vL * el.vL * el.vL;
        double pref = 1.0 / (4.0 * g.mp.rho * vT2);
        pr.B3_xy = pref * (pr.sT_xy / vT4 + pr.sL_xy / vL4);
        pr.B3_pu = pref * (pr.sT_pu / vT4 + pr.sL_pu / vL4);
        pr.B3_avg = 0.5 * (pr.B3_xy + pr.B3_pu);
    }
    return pr;
}

// Compute lowest non-zero eigenvalue quickly via Lanczos with translation projection
static double smallest_nonzero_eval_lanczos(const Glass2D& g, uint64_t seed, int steps = 120) {
    int dim = 2 * g.N;
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> nd(0.0, 1.0);
    std::vector<double> v0(dim);
    for (int i = 0; i < dim; ++i) v0[i] = nd(rng);
    auto td = g.lanczos_from_vector(v0, std::min(dim - 4, steps), true);
    int m = (int)td.alpha.size();
    if (m == 0) return 0.0;
    // Build dense tridiagonal matrix and call dsyev
    std::vector<double> T((size_t)m * m, 0.0), w(m);
    for (int i = 0; i < m; ++i) {
        T[(size_t)i * m + i] = td.alpha[i];
        if (i + 1 < m) {
            T[(size_t)i * m + (i + 1)] = td.beta[i];
            T[(size_t)(i + 1) * m + i] = td.beta[i];
        }
    }
    int lwork = std::max(1, 4 * m), info = 0;
    std::vector<double> work(lwork);
    dsyev_("N", "U", &m, T.data(), &m, w.data(), work.data(), &lwork, &info);
    return w[0];
}

int main(int argc, char** argv) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    Args a = parse_args(argc, argv);
    ModelParams mp = make_model(a);
    double swp = (a.swap_prob >= 0.0) ? a.swap_prob : ((mp.type == ModelType::IPL) ? 0.25 : 0.0);

    std::string f_cfg = a.out_prefix + "_configs.tsv";
    std::string f_modes = a.out_prefix + "_modes.tsv";
    std::string f_gam = a.out_prefix + "_gamma.tsv";
    std::string f_dos = a.out_prefix + "_dos.tsv";
    std::string f_wave = a.out_prefix + "_wave.tsv";

    std::FILE* fc = std::fopen(f_cfg.c_str(), "w");
    std::FILE* fm = std::fopen(f_modes.c_str(), "w");
    std::FILE* fg = a.do_lanczos ? std::fopen(f_gam.c_str(), "w") : nullptr;
    std::FILE* fd = (a.do_dos_trace || a.do_dense) ? std::fopen(f_dos.c_str(), "w") : nullptr;
    std::FILE* fw = a.do_wave ? std::fopen(f_wave.c_str(), "w") : nullptr;
    if (!fc || !fm) { std::fprintf(stderr, "Cannot open output files %s_*\n", a.out_prefix.c_str()); return 1; }

    std::fprintf(fc, "cid\tseed\tmodel\tN\tL\tTp\teIS\tfmax\tmin_ok\tnbonds\tP\tsxy\tG_xy\tG_pure\tK\tG_xy_rel\tG_pure_rel\tG_bh\tvT\tvL\tw0\tAD\twT1\tminEH2\tminEH3\tEH2_ok\tEH3_ok\tlam_min\tcg_res\ttr_acc\tsw_acc\tmsd\tcos4\tpsi6\tsT_xy\tsL_xy\tB3_pw_xy\tB3_pw_pu\tB3_pw_avg\tsT_k1\tsT_k2\tsT_k3\tn_phm\tn_cqlm\tw_phm0\tw_cqlm0\tt_sec\n");
    std::fprintf(fm, "cid\tmethod\tomega\te_pr\te_bpr\tN_eff\tcost\ttau\tgamma_xy\tgamma_pu\tgn\n");
    if (fg) {
        std::fprintf(fg, "cid\tomega\teta02\teta04\teta06\teta10\teta04_xy\teta04_pu\n");
    }
    if (fd) {
        std::fprintf(fd, "cid\tsource\tomega\tdos_eta04\tdos_eta08\n");
    }
    if (fw) {
        std::fprintf(fw, "cid\tnkx\tnky\tk\tt\tC\n");
    }

    auto t_start_all = std::chrono::steady_clock::now();
    for (int cid = 0; cid < a.nconf; ++cid) {
        auto t0 = std::chrono::steady_clock::now();
        int seed = a.seed0 + cid;
        std::mt19937_64 rng((uint64_t)seed * 2654435761ULL + 1234567ULL);
        Glass2D g;
        g.init_particles(a.N, mp, rng);

        double step = 0.25;
        // Thorough high-T liquid melt first so ZERO initial-lattice memory remains!
        double T_melt = (mp.type == ModelType::KALJ) ? 3.5 : (mp.type == ModelType::IPL ? 2.5 : 0.2);
        auto st_melt = g.run_mc(T_melt, 500, swp, step, rng, true);
        (void)st_melt;
        if (a.anneal && mp.type == ModelType::IPL) {
            if (a.Tp < 0.80) g.run_mc(0.80, 200, swp, step, rng, true);
            if (a.Tp < 0.30) g.run_mc(0.30, 300, swp, step, rng, true);
            if (a.Tp < 0.16) g.run_mc(0.16, 400, swp, step, rng, true);
            if (a.Tp < 0.105) g.run_mc(0.105, 600, swp, step, rng, true);
            if (a.Tp < 0.065) g.run_mc(0.065, 800, swp, step, rng, true);
            if (a.Tp < 0.042) g.run_mc(0.042, 1000, swp, step, rng, true);
        } else if (a.anneal && mp.type == ModelType::KALJ) {
            if (a.Tp < 2.0) g.run_mc(2.0, 300, 0.0, step, rng, true);
            if (a.Tp < 1.2) g.run_mc(1.2, 400, 0.0, step, rng, true);
            if (a.Tp < 0.8) g.run_mc(0.8, 600, 0.0, step, rng, true);
        }
        auto st = g.run_mc(a.Tp, a.eq_sweeps, swp, step, rng, true);
        auto mr = g.minimize_fire(a.ftol, 40000, true);
        if (!mr.converged) {
            // One retry with extra FIRE relaxation
            mr = g.minimize_fire(a.ftol, 60000, true);
        }
        g.build_bonds_and_hessian();

        std::vector<double> Xi[3];
        auto el = g.compute_elastic(Xi);
        int dim = 2 * g.N;
        std::vector<double> Xi_pu(dim);
        for (int i = 0; i < dim; ++i) Xi_pu[i] = 0.5 * (Xi[0][i] - Xi[1][i]);

        double G_iso = 0.5 * (el.G_xy + el.G_pure);
        double w0 = el.vT * std::sqrt(mp.rho);
        double AD = (el.vT > 0 && el.vL > 0) ? (1.0 / (4.0 * M_PI * mp.rho)) * (1.0 / (el.vT * el.vT) + 1.0 / (el.vL * el.vL)) : 0.0;
        double wT1 = el.vT * 2.0 * M_PI * g.invL;
        // Bond-orientational isotropy & crystallinity checks (signed cos4 and |psi6| over bonds)
        double cos4_s = 0.0, c6_s = 0.0, s6_s = 0.0;
        for (const auto& b : g.bonds) {
            double th = std::atan2(b.dy, b.dx);
            cos4_s += std::cos(4.0 * th);
            c6_s += std::cos(6.0 * th);
            s6_s += std::sin(6.0 * th);
        }
        double nb_d = std::max(1.0, (double)g.bonds.size());
        double cos4 = cos4_s / nb_d;
        double psi6 = std::hypot(c6_s, s6_s) / nb_d;
        (void)G_iso;

        double lam_min = 0.0;
        PWResult pwr;
        if (a.do_pw) pwr = compute_pw_damping(g, Xi, el, 16);

        // Exact dense diagonalization for small N <= 1024
        if (a.do_dense && a.N <= 1024) {
            auto eig = g.dense_eig(true);
            lam_min = eig.evals[2];
            for (int p = 2; p < dim; ++p) {
                double w = (eig.evals[p] > 0.0) ? std::sqrt(eig.evals[p]) : -std::sqrt(-eig.evals[p]);
                if (w > a.harm_max) break;
                const double* ep = eig.evecs.data() + (size_t)p * dim;
                double epr = g.participation_ratio(ep);
                double ebpr = g.bond_pr(ep);
                double gxy = 0.0, gpu = 0.0;
                for (int i = 0; i < dim; ++i) { gxy += Xi[2][i] * ep[i]; gpu += Xi_pu[i] * ep[i]; }
                std::fprintf(fm, "%d\tharm\t%.8f\t%.6f\t%.6f\t%.3f\t0\t0\t%.6f\t%.6f\t0\n",
                             cid, w, epr, ebpr, g.N * epr, gxy, gpu);
            }
            if (fd) {
                for (double wv = a.gam_dw; wv <= a.gam_wmax + 1e-9; wv += a.gam_dw) {
                    // Exact Gaussian-broadened normalized DOS D(w) = (1/2N) sum_p G(w - wp; s)
                    double s1 = 0.04, s2 = 0.08, d1 = 0.0, d2 = 0.0;
                    double n1 = 1.0 / (std::sqrt(2.0 * M_PI) * s1 * dim);
                    double n2 = 1.0 / (std::sqrt(2.0 * M_PI) * s2 * dim);
                    for (int p = 2; p < dim; ++p) {
                        if (eig.evals[p] <= 0) continue;
                        double wp = std::sqrt(eig.evals[p]);
                        double dw = wv - wp;
                        if (std::abs(dw) > 0.5) continue;
                        d1 += std::exp(-0.5 * (dw / s1) * (dw / s1));
                        d2 += std::exp(-0.5 * (dw / s2) * (dw / s2));
                    }
                    std::fprintf(fd, "%d\tdense\t%.4f\t%.8e\t%.8e\n", cid, wv, d1 * n1, d2 * n2);
                }
            }
        } else {
            lam_min = smallest_nonzero_eval_lanczos(g, (uint64_t)seed * 99991ULL + 7, 150);
        }

        // Mode demixing: PHM and/or cQLM
        int n_phm = 0, n_cqlm = 0;
        double w_phm0 = -1.0, w_cqlm0 = -1.0;
        int grid = (a.grid_m > 0) ? a.grid_m : std::max(4, (int)std::round(g.L / 2.5));
        if (a.do_phm && el.shear_stable_2 && lam_min > 0.0) {
            auto phms = find_all_qlms(g, false, a.omega_max, grid, a.dedup, a.core_radius, a.phm_gtol, a.cg_tol, a.cg_max);
            n_phm = (int)phms.size();
            if (n_phm > 0) w_phm0 = phms[0].omega;
            for (const auto& q : phms) {
                double gxy = vdot(Xi[2], q.z);
                double gpu = vdot(Xi_pu, q.z);
                std::fprintf(fm, "%d\tphm\t%.8f\t%.6f\t%.6f\t%.3f\t%.6e\t0\t%.6f\t%.6f\t%.2e\n",
                             cid, q.omega, q.e_pr, q.e_bpr, g.N * q.e_pr, q.cost, gxy, gpu, q.grad_norm);
            }
        }
        if (a.do_cqlm && el.shear_stable_2 && lam_min > 0.0) {
            auto cqlms = find_all_qlms(g, true, a.omega_max, grid, a.dedup, a.core_radius, a.phm_gtol, a.cg_tol, a.cg_max);
            n_cqlm = (int)cqlms.size();
            if (n_cqlm > 0) w_cqlm0 = cqlms[0].omega;
            for (const auto& q : cqlms) {
                double gxy = vdot(Xi[2], q.z);
                double gpu = vdot(Xi_pu, q.z);
                std::fprintf(fm, "%d\tcqlm\t%.8f\t%.6f\t%.6f\t%.3f\t%.6e\t%.6e\t%.6f\t%.6f\t%.2e\n",
                             cid, q.omega, q.e_pr, q.e_bpr, g.N * q.e_pr, q.cost, q.tau, gxy, gpu, q.grad_norm);
            }
        }

        // Exact harmonic sound damping Gamma_T(w) via Lanczos resolvent (simple + pure shear averaged!)
        if (fg && el.vT > 0.0) {
            double invsN = 1.0 / std::sqrt((double)g.N);
            std::vector<double> v_xy(dim), v_pu(dim);
            for (int i = 0; i < dim; ++i) { v_xy[i] = Xi[2][i] * invsN; v_pu[i] = Xi_pu[i] * invsN; }
            int mstep = std::min(dim - 4, a.lanczos_steps);
            auto td_xy = g.lanczos_from_vector(v_xy, mstep, true);
            auto td_pu = g.lanczos_from_vector(v_pu, mstep, true);
            double vT2 = el.vT * el.vT;
            double vTp2 = (el.G_pure > 0.0) ? (el.G_pure / mp.rho) : vT2;
            for (double wv = a.gam_dw; wv <= a.gam_wmax + 1e-9; wv += a.gam_dw) {
                double g02 = 0.5 * ((wv / vT2) * Glass2D::eval_resolvent_imag(td_xy, wv, 0.02) +
                                    (wv / vTp2) * Glass2D::eval_resolvent_imag(td_pu, wv, 0.02));
                double g04_xy = (wv / vT2) * Glass2D::eval_resolvent_imag(td_xy, wv, 0.04);
                double g04_pu = (wv / vTp2) * Glass2D::eval_resolvent_imag(td_pu, wv, 0.04);
                double g04 = 0.5 * (g04_xy + g04_pu);
                double g06 = 0.5 * ((wv / vT2) * Glass2D::eval_resolvent_imag(td_xy, wv, 0.06) +
                                    (wv / vTp2) * Glass2D::eval_resolvent_imag(td_pu, wv, 0.06));
                double g10 = 0.5 * ((wv / vT2) * Glass2D::eval_resolvent_imag(td_xy, wv, 0.10) +
                                    (wv / vTp2) * Glass2D::eval_resolvent_imag(td_pu, wv, 0.10));
                std::fprintf(fg, "%d\t%.4f\t%.8e\t%.8e\t%.8e\t%.8e\t%.8e\t%.8e\n",
                             cid, wv, g02, g04, g06, g10, g04_xy, g04_pu);
            }
        }

        // Hutchinson random-trace Lanczos total DOS D(w) (for large N!)
        if (a.do_dos_trace && fd) {
            std::vector<double> d04, d08;
            int nw = (int)std::floor(a.gam_wmax / a.gam_dw + 1e-9);
            d04.assign(nw, 0.0); d08.assign(nw, 0.0);
            std::mt19937_64 trng((uint64_t)seed * 31337ULL + 17);
            std::uniform_int_distribution<int> bit(0, 1);
            int mstep = std::min(dim - 4, std::min(a.lanczos_steps, 400));
            for (int t = 0; t < a.dos_traces; ++t) {
                std::vector<double> rv(dim);
                for (int i = 0; i < dim; ++i) rv[i] = bit(trng) ? 1.0 : -1.0;
                auto td = g.lanczos_from_vector(rv, mstep, true);
                for (int iw = 0; iw < nw; ++iw) {
                    double wv = (iw + 1) * a.gam_dw;
                    // Normalized per DOF: D(w) = (2*w / (pi * dim)) * Im[ r^T (H - (w+i*eta)^2)^-1 r ]
                    double pref = (2.0 * wv) / (M_PI * dim);
                    d04[iw] += pref * Glass2D::eval_resolvent_imag(td, wv, 0.04);
                    d08[iw] += pref * Glass2D::eval_resolvent_imag(td, wv, 0.08);
                }
            }
            for (int iw = 0; iw < nw; ++iw) {
                double wv = (iw + 1) * a.gam_dw;
                std::fprintf(fd, "%d\ttrace\t%.4f\t%.8e\t%.8e\n", cid, wv, d04[iw] / a.dos_traces, d08[iw] / a.dos_traces);
            }
        }

        // Optional harmonic wave-packet time-domain decay validation!
        if (fw) {
            std::vector<std::pair<int,int>> nks = {{1,0},{0,1},{1,1},{2,0},{0,2},{2,1},{3,0},{0,3}};
            for (auto [nkx, nky] : nks) {
                auto wc = g.harmonic_wave_decay(nkx, nky, true, a.wave_tmax, a.wave_dt, 10);
                for (size_t j = 0; j < wc.t.size(); ++j) {
                    std::fprintf(fw, "%d\t%d\t%d\t%.6f\t%.4f\t%.6f\n", cid, nkx, nky, wc.k, wc.t[j], wc.c[j]);
                }
            }
        }

        double t_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::fprintf(fc, "%d\t%d\t%s\t%d\t%.6f\t%.4f\t%.8f\t%.2e\t%d\t%zu\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6e\t%.6f\t%.6f\t%.6f\t%d\t%d\t%.6e\t%.2e\t%.3f\t%.3f\t%.4f\t%+.5f\t%.5f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%d\t%d\t%.6f\t%.6f\t%.2f\n",
                     cid, seed, a.model.c_str(), a.N, g.L, a.Tp, mr.energy / a.N, mr.f_max, (int)mr.converged, g.bonds.size(),
                     el.pressure, el.sxy, el.G_xy, el.G_pure, el.K, el.G_xy_rel, el.G_pure_rel, el.Cbh[2][2],
                     el.vT, el.vL, w0, AD, wT1, el.min_eig_Ceff2_shear, el.min_eig_Ceff3,
                     (int)el.shear_stable_2, (int)el.shear_stable_3, lam_min, el.cg_res_max,
                     st.trans_acc, st.swap_acc, st.msd, cos4, psi6,
                     pwr.sT_xy, pwr.sL_xy, pwr.B3_xy, pwr.B3_pu, pwr.B3_avg, pwr.sT_k1, pwr.sT_k2, pwr.sT_k3,
                     n_phm, n_cqlm, w_phm0, w_cqlm0, t_sec);
        std::fflush(fc); std::fflush(fm);
        if (fg) std::fflush(fg);
        if (fd) std::fflush(fd);
        if (fw) std::fflush(fw);
        if ((cid + 1) % std::max(1, a.nconf / 5) == 0 || cid == 0) {
            double elap = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start_all).count();
            std::printf("[%s N=%d Tp=%.3f] %d/%d (%.1fs/cfg, tot %.1fs) fmax=%.1e EH2=%d G=%.3f B3pw=%.4f nPHM=%d nCQLM=%d\n",
                        a.model.c_str(), a.N, a.Tp, cid + 1, a.nconf, t_sec, elap, mr.f_max, (int)el.shear_stable_2, el.G_xy, pwr.B3_avg, n_phm, n_cqlm);
        }
    }

    std::fclose(fc); std::fclose(fm);
    if (fg) std::fclose(fg);
    if (fd) std::fclose(fd);
    if (fw) std::fclose(fw);
    return 0;
}
