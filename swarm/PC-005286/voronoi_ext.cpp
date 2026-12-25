// Extended diagnostics for 2D periodic Voronoi model at K_A -> 0+:
//   1. Exact two-step protocol (Zhang, Bouchbinder & Lerner, arXiv:2504.03200):
//      strain kappa_A=0 to gamma_c, turn on kappa_A > 0, measure u*, E_stiff, E_soft,
//      sigma(gamma_c, kappa_A), K(gamma_c, kappa_A), dGamma(gamma_c, kappa_A), then
//      back-strain to gamma_c - dg to measure lambda and Widom collapse.
//   2. Static structure factor S(k) of cell centers at gamma=0 (relaxed) and gamma_c
//      to test hyperuniformity (Chen, Markovich & MacKintosh, PRL 133, 028201, arXiv:2310.12383).
//   3. Non-affine displacement spatial correlation C_na(r) at gamma_c + 1e-3 and IPR.
//   4. Hysteresis / reversibility check across gamma_c.

#define main voronoi_orig_main
#include "voronoi.cpp"
#undef main

static void compute_Sk(const VoronoiSystem& sys, const char* tag, int N, uint64_t seed, FILE* fp) {
    // Reciprocal lattice vectors for basis a1=(L,0), a2=(gmod*L, L):
    // b1 = (2pi/L, -2pi*gmod/L), b2 = (0, 2pi/L)
    double two_pi_L = 2.0 * M_PI / sys.L;
    int m_max = 8;
    std::vector<double> ks, sks;
    for (int m2 = 0; m2 <= m_max; ++m2) {
        for (int m1 = (m2 == 0 ? 1 : -m_max); m1 <= m_max; ++m1) {
            if (m1 * m1 + m2 * m2 > m_max * m_max) continue;
            double kx = two_pi_L * m1;
            double ky = two_pi_L * (-sys.gmod * m1 + m2);
            double kmag = std::sqrt(kx * kx + ky * ky);
            double cr = 0.0, ci = 0.0;
            for (int i = 0; i < sys.N; ++i) {
                double ph = kx * sys.r[i].x + ky * sys.r[i].y;
                cr += std::cos(ph);
                ci += std::sin(ph);
            }
            double sk = (cr * cr + ci * ci) / sys.N;
            std::fprintf(fp, "SK,%s,%d,%llu,%.8f,%.8f\n", tag, N, (unsigned long long)seed, kmag, sk);
        }
    }
}

static void compute_Cna(VoronoiSystem& sys, double dg_p, double ftol, int max_iter,
                        const char* tag, int N, uint64_t seed, FILE* fp) {
    auto s0 = sys.save_state();
    std::vector<Vec2> r0 = sys.r;
    sys.apply_affine_shear(dg_p);
    sys.minimize_fire(ftol, max_iter, true);
    std::vector<Vec2> na(N);
    double mx = 0.0, my = 0.0;
    for (int i = 0; i < N; ++i) {
        double dx = sys.r[i].x - (r0[i].x + dg_p * r0[i].y);
        double dy = sys.r[i].y - r0[i].y;
        double c2 = std::round(dy / sys.L); dy -= c2 * sys.L; dx -= c2 * sys.gmod * sys.L;
        double c1 = std::round(dx / sys.L); dx -= c1 * sys.L;
        na[i] = {dx, dy}; mx += dx; my += dy;
    }
    mx /= N; my /= N;
    double norm2_sum = 0.0, norm4_sum = 0.0;
    for (int i = 0; i < N; ++i) {
        na[i].x -= mx; na[i].y -= my;
        double n2 = na[i].norm2();
        norm2_sum += n2;
        norm4_sum += n2 * n2;
    }
    double dG = norm2_sum / (N * dg_p * dg_p);
    double ipr = (norm2_sum > 0) ? (norm4_sum / (norm2_sum * norm2_sum)) : 0.0; // 1/N if extended, 1 if localized
    double u2_mean = norm2_sum / N;
    std::fprintf(fp, "NA_STAT,%s,%d,%llu,%.8e,%.8e,%.8e\n", tag, N, (unsigned long long)seed, dG, ipr, ipr * N);

    // Radial bins dr = 0.5 up to L/2
    double rmax = 0.5 * sys.L;
    int nbins = std::min(40, (int)std::floor(rmax / 0.5));
    std::vector<double> csum(nbins, 0.0);
    std::vector<double> ccnt(nbins, 0.0);
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            double dx = r0[j].x - r0[i].x, dy = r0[j].y - r0[i].y;
            double c2 = std::round(dy / sys.L); dy -= c2 * sys.L; dx -= c2 * sys.gmod * sys.L;
            double c1 = std::round(dx / sys.L); dx -= c1 * sys.L;
            double dist = std::sqrt(dx * dx + dy * dy);
            int b = (int)(dist / 0.5);
            if (b >= 0 && b < nbins) {
                csum[b] += na[i].dot(na[j]);
                ccnt[b] += 1.0;
            }
        }
    }
    for (int b = 0; b < nbins; ++b) {
        if (ccnt[b] > 0 && u2_mean > 0) {
            std::fprintf(fp, "CNA,%s,%d,%llu,%.3f,%.8e,%.0f\n",
                         tag, N, (unsigned long long)seed, (b + 0.5) * 0.5,
                         (csum[b] / ccnt[b]) / u2_mean, ccnt[b]);
        }
    }
    sys.load_state(s0);
    sys.compute_energy_grad_stress(false, true);
}

int main(int argc, char** argv) {
    int N = 400, nseeds = 6, bisect = 22, maxiter = 80000;
    uint64_t seed0 = 1;
    double p0 = 3.84, dg = 5e-3, gmax = 0.6, ftol = 1e-12, thresh = 1e-9;
    std::string init_type = "poisson", mode = "twostep", out_path = "";
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--N") N = std::stoi(argv[++i]);
        else if (a == "--p0") p0 = std::stod(argv[++i]);
        else if (a == "--init") init_type = argv[++i];
        else if (a == "--nseeds") nseeds = std::stoi(argv[++i]);
        else if (a == "--seed0") seed0 = std::stoull(argv[++i]);
        else if (a == "--dg") dg = std::stod(argv[++i]);
        else if (a == "--ftol") ftol = std::stod(argv[++i]);
        else if (a == "--bisect") bisect = std::stoi(argv[++i]);
        else if (a == "--mode") mode = argv[++i];
        else if (a == "--out") out_path = argv[++i];
    }
    FILE* fp = out_path.empty() ? stdout : std::fopen(out_path.c_str(), "w");
    std::vector<double> kas = {1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2};
    std::vector<double> back_dgs = {1e-3, 3e-3, 1e-2, 2e-2, 4e-2, 8e-2, 1.4e-1};

    std::fprintf(fp, "# voronoi_ext mode=%s N=%d p0=%.6f init=%s nseeds=%d dg=%.3e ftol=%.3e\n",
                 mode.c_str(), N, p0, init_type.c_str(), nseeds, dg, ftol);

    for (int sidx = 0; sidx < nseeds; ++sidx) {
        uint64_t seed = seed0 + sidx;
        VoronoiSystem sys;
        sys.init(N, p0, 0.0);
        if (init_type == "poisson") sys.init_poisson(seed * 1000003ULL + (uint64_t)N * 7919ULL);
        else sys.init_hyperuniform(seed * 1000003ULL + (uint64_t)N * 7919ULL, 0.28);

        auto r0 = sys.minimize_fire(ftol, maxiter);
        if (r0.energy / N > 1e-16) continue;
        if (mode == "sk" || mode == "twostep") compute_Sk(sys, "g0", N, seed, fp);

        // Find gamma_c
        VoronoiSystem::State fl_s = sys.save_state(), rg_s;
        double gf = 0.0, gr = 0.0; bool found = false;
        while (sys.gamma < gmax) {
            auto prev = sys.save_state(); double gp = sys.gamma;
            sys.apply_affine_shear(dg);
            auto res = sys.minimize_fire(ftol, maxiter);
            if (res.stress > thresh || res.energy / N > 1e-16) {
                fl_s = prev; gf = gp; gr = sys.gamma; rg_s = sys.save_state(); found = true; break;
            }
        }
        if (!found) continue;
        for (int b = 0; b < bisect; ++b) {
            double gm = 0.5 * (gf + gr);
            sys.load_state(fl_s);
            sys.apply_affine_shear(gm - sys.gamma);
            double bt = (b < bisect - 4) ? std::max(ftol, 1e-11) : ftol;
            auto res = sys.minimize_fire(bt, maxiter);
            if (res.stress > thresh || res.energy / N > 1e-16) { gr = sys.gamma; rg_s = sys.save_state(); }
            else { gf = sys.gamma; fl_s = sys.save_state(); }
        }
        sys.load_state(rg_s);
        sys.minimize_fire(ftol, maxiter);
        rg_s = sys.save_state();
        std::vector<Vec2> r_gc0 = sys.r;
        double g_c = sys.gamma;

        // Compute K_0 at gc + 1e-4 and gc + 2e-4 (unbiased Kc0)
        auto s_tmp = sys.save_state();
        sys.apply_affine_shear(1e-4); sys.minimize_fire(ftol, maxiter);
        double K0_1, dG0_1, sg1; int pf1; bool pc1;
        sys.probe_modulus_and_nonaffinity(1e-5, ftol, maxiter, K0_1, dG0_1, sg1, pf1, pc1);
        sys.apply_affine_shear(1e-4); sys.minimize_fire(ftol, maxiter);
        double K0_2, dG0_2, sg2; int pf2; bool pc2;
        sys.probe_modulus_and_nonaffinity(1e-5, ftol, maxiter, K0_2, dG0_2, sg2, pf2, pc2);
        double Kc0 = K0_1 - (K0_2 - K0_1);
        std::fprintf(fp, "BASE,%d,%.6f,%llu,%.12f,%.12e,%.12e,%.12e\n",
                     N, p0, (unsigned long long)seed, g_c, Kc0, K0_1, dG0_1);

        // S(k) and C_na(r) at gc (after stepping +1e-3 into rigid phase to stay off cusp)
        sys.load_state(rg_s);
        sys.apply_affine_shear(1e-3);
        sys.minimize_fire(ftol, maxiter);
        compute_Sk(sys, "gc", N, seed, fp);
        compute_Cna(sys, 1e-5, ftol, maxiter, "rig", N, seed, fp);

        // Also C_na(r) on the floppy side at gc - 2e-3 (with tiny kappa_A = 1e-6 so response is unique!)
        if (mode == "sk") {
            sys.load_state(fl_s);
            sys.kappa_A = 1e-6;
            sys.apply_affine_shear(-2e-3);
            sys.minimize_fire(ftol, maxiter);
            compute_Cna(sys, 1e-5, ftol, maxiter, "flop_ka1e-6", N, seed, fp);
            std::fflush(fp);
            continue;
        }

        // Hysteresis test: step back from gc + 0.01 to gc - 0.01
        if (mode == "hyst") {
            sys.load_state(rg_s);
            sys.kappa_A = 0.0;
            sys.apply_affine_shear(0.01);
            sys.minimize_fire(ftol, maxiter);
            double sig_up = sys.last_stress;
            for (double target : {0.005, 0.002, 0.0005, 0.0, -0.0005, -0.002, -0.005}) {
                double step = (g_c + target) - sys.gamma;
                sys.apply_affine_shear(step);
                auto res = sys.minimize_fire(ftol, maxiter);
                std::fprintf(fp, "HYST,%d,%.6f,%llu,%.6f,%.12e,%.12e,%d,%d\n",
                             N, p0, (unsigned long long)seed, target, res.stress, res.energy / N, res.flips, (int)res.converged);
            }
            (void)sig_up;
            std::fflush(fp);
            continue;
        }

        // Two-step protocol: turn on kappa_A at gamma_c
        for (double ka : kas) {
            sys.load_state(rg_s);
            sys.kappa_A = ka;
            double pr_ka = std::min(1e-5, std::max(1e-7, 1e-3 * std::pow(ka, 2.0/3.0)));
            auto rk = sys.minimize_fire(ftol, maxiter);
            // Compute E_stiff (perimeter) and E_soft (area) separately
            double E_stiff = 0.0, E_soft = 0.0;
            for (int i = 0; i < N; ++i) {
                double dp = sys.perim[i] - sys.p0; E_stiff += dp * dp;
                double da = sys.area[i] - 1.0; E_soft += ka * da * da;
            }
            E_stiff /= N; E_soft /= N;
            // Displacements u* relative to r_gc0
            std::vector<double> us(N);
            double u2 = 0.0;
            for (int i = 0; i < N; ++i) {
                double dx = sys.r[i].x - r_gc0[i].x, dy = sys.r[i].y - r_gc0[i].y;
                double c2 = std::round(dy / sys.L); dy -= c2 * sys.L; dx -= c2 * sys.gmod * sys.L;
                double c1 = std::round(dx / sys.L); dx -= c1 * sys.L;
                double d = std::sqrt(dx * dx + dy * dy);
                us[i] = d; u2 += d * d;
            }
            std::sort(us.begin(), us.end());
            double u_med = us[N / 2], u_rms = std::sqrt(u2 / N);
            double K_c, dG_c, sig1; int pfl; bool pcv;
            sys.probe_modulus_and_nonaffinity(pr_ka, ftol, maxiter, K_c, dG_c, sig1, pfl, pcv);
            std::fprintf(fp, "TWOSTEP,%d,%.6f,%llu,%.3e,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%d,%d\n",
                         N, p0, (unsigned long long)seed, ka, u_med, u_rms, E_stiff, E_soft,
                         rk.stress, K_c, dG_c, K_c / std::max(1e-12, Kc0), (int)rk.converged, (int)pcv);

            // Back-strain to gamma_c - bd for subcritical scaling K ~ ka * bd^(-lambda)
            double cur_bd = 0.0;
            for (double bd : back_dgs) {
                if (g_c - bd < 0.0) break;
                while (cur_bd + 1e-12 < bd) {
                    double rem = bd - cur_bd;
                    double st = std::min(rem, (bd <= 0.02) ? 2e-3 : 1e-2);
                    sys.apply_affine_shear(-st);
                    double st_tol = (cur_bd + st + 1e-12 >= bd) ? ftol : std::max(ftol, 1e-11);
                    sys.minimize_fire(st_tol, maxiter);
                    cur_bd += st;
                }
                double pr = std::min(1e-5, std::max(1e-7, 0.05 * bd));
                double Kb, dGb, sgb; int pflb; bool pcvb;
                sys.probe_modulus_and_nonaffinity(pr, ftol, maxiter, Kb, dGb, sgb, pflb, pcvb);
                std::fprintf(fp, "BACK,%d,%.6f,%llu,%.3e,%.10e,%.12e,%.12e,%.12e,%d\n",
                             N, p0, (unsigned long long)seed, ka, bd, sys.last_stress, Kb, dGb, (int)pcvb);
            }
            std::fflush(fp);
        }
        std::fprintf(stderr, "twostep seed=%llu N=%d gc=%.5f Kc0=%.5f done\n",
                     (unsigned long long)seed, N, g_c, Kc0);
    }
    if (!out_path.empty()) std::fclose(fp);
    return 0;
}
