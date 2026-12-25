#include "../common/glass2d.hpp"
#include <chrono>
#include <cstdlib>
#include <filesystem>

namespace fs = std::filesystem;

// Compute Falk-Langer D^2_min(i) comparing configuration (xa, ya, gamma_a) -> (xb, yb, gamma_b)
// using neighbors of i in (xa, ya, gamma_a) within radius R_cut.
static std::vector<double> compute_d2min(
    const g2d::System& sys,
    const std::vector<double>& xa, const std::vector<double>& ya, double ga,
    const std::vector<double>& xb, const std::vector<double>& yb, double gb,
    double R_cut) {
    int N = sys.N;
    double L = sys.L;
    auto min_img = [L](double xi, double yi, double xj, double yj, double gam, double& dx, double& dy) {
        dy = yj - yi;
        double ny = std::round(dy / L);
        dy -= ny * L;
        dx = xj - xi - gam * ny * L;
        dx -= std::round(dx / L) * L;
    };

    // Build cell list for (xa, ya)
    int nc = std::max(1, (int)std::floor(L / R_cut));
    std::vector<int> head(nc * nc, -1), nxt(N, -1);
    double cs = L / nc;
    for (int i = 0; i < N; ++i) {
        int cx = std::min(nc - 1, std::max(0, (int)std::floor(xa[i] / cs)));
        int cy = std::min(nc - 1, std::max(0, (int)std::floor(ya[i] / cs)));
        int c = cy * nc + cx;
        nxt[i] = head[c]; head[c] = i;
    }

    std::vector<double> d2(N, 0.0);
    double R2 = R_cut * R_cut;

    for (int i = 0; i < N; ++i) {
        double Y00 = 0, Y01 = 0, Y11 = 0;
        double X00 = 0, X01 = 0, X10 = 0, X11 = 0;
        std::vector<std::array<double, 4>> pairs;
        pairs.reserve(24);
        int cx = std::min(nc - 1, std::max(0, (int)std::floor(xa[i] / cs)));
        int cy = std::min(nc - 1, std::max(0, (int)std::floor(ya[i] / cs)));
        auto check_j = [&](int j) {
            if (j == i) return;
            double dxa, dya;
            min_img(xa[i], ya[i], xa[j], ya[j], ga, dxa, dya);
            double r2 = dxa * dxa + dya * dya;
            if (r2 >= R2) return;
            double dxb, dyb;
            min_img(xb[i], yb[i], xb[j], yb[j], gb, dxb, dyb);
            pairs.push_back({dxa, dya, dxb, dyb});
            Y00 += dxa * dxa; Y01 += dxa * dya; Y11 += dya * dya;
            X00 += dxb * dxa; X01 += dxb * dya;
            X10 += dyb * dxa; X11 += dyb * dya;
        };
        if (nc < 5) {
            for (int j = 0; j < N; ++j) check_j(j);
        } else {
            for (int dcy = -1; dcy <= 1; ++dcy) {
                int cy2 = cy + dcy;
                double shift = 0.0;
                if (cy2 < 0) { cy2 += nc; shift = -ga * L; }
                else if (cy2 >= nc) { cy2 -= nc; shift = ga * L; }
                int lo = cx - 1, hi = cx + 1;
                if (shift != 0.0) {
                    lo = (int)std::floor((cx * cs - shift - cs) / cs);
                    hi = (int)std::floor(((cx + 1) * cs - shift + cs) / cs);
                    if (hi - lo + 1 >= nc) { lo = 0; hi = nc - 1; }
                }
                for (int raw = lo; raw <= hi; ++raw) {
                    int cx2 = ((raw % nc) + nc) % nc;
                    for (int j = head[cy2 * nc + cx2]; j != -1; j = nxt[j]) check_j(j);
                }
            }
        }
        double det = Y00 * Y11 - Y01 * Y01;
        if (pairs.size() < 3 || std::abs(det) < 1e-12) { d2[i] = 0.0; continue; }
        double iY00 = Y11 / det, iY01 = -Y01 / det, iY11 = Y00 / det;
        // Best-fit affine matrix F = X * Y^{-1}
        double F00 = X00 * iY00 + X01 * iY01;
        double F01 = X00 * iY01 + X01 * iY11;
        double F10 = X10 * iY00 + X11 * iY01;
        double F11 = X10 * iY01 + X11 * iY11;
        double s = 0.0;
        for (auto& p : pairs) {
            double ex = p[2] - (F00 * p[0] + F01 * p[1]);
            double ey = p[3] - (F10 * p[0] + F11 * p[1]);
            s += ex * ex + ey * ey;
        }
        d2[i] = s / double(pairs.size());
    }
    return d2;
}

struct AQSResult {
    double gamma_drop1 = -1.0, dsigma_drop1 = 0.0, du_drop1 = 0.0;
    int n_drops = 0;
    double G_init = 0.0;
    double gamma_end = 0.0;
    std::vector<double> d2_drop1;   // across first plastic drop
    std::vector<double> d2_cum3;    // across 0 -> just after 3rd drop (or end)
    std::vector<double> d2_tot1;    // across 0 -> just after 1st drop
    std::vector<double> d2_fixed;   // across 0 -> min(gamma_end, gamma_fixed)
};

static AQSResult run_aqs(g2d::System sys0, double sign, double dgamma, double gamma_max,
                         double d2_rcut, double dsig_thresh, double du_thresh,
                         double gamma_fixed, double f_tol) {
    AQSResult res;
    int N = sys0.N;
    auto x0 = sys0.x, y0 = sys0.y;
    double g0 = sys0.gamma;
    sys0.compute_forces(true);
    double prev_sxy = sys0.sxy;
    double prev_u = sys0.energy / N;
    auto prev_x = sys0.x, prev_y = sys0.y;
    double prev_g = sys0.gamma;
    res.d2_drop1.assign(N, 0.0);
    res.d2_cum3.assign(N, 0.0);
    res.d2_tot1.assign(N, 0.0);
    res.d2_fixed.assign(N, 0.0);
    bool got_fixed = false;
    double dt0 = (sys0.mp.type == g2d::ModelType::HARM2D) ? 0.06 : 0.02;

    int n_steps = (int)std::round(gamma_max / dgamma);
    double G_sum = 0; int G_cnt = 0;
    for (int st = 1; st <= n_steps; ++st) {
        sys0.apply_affine_shear(sign * dgamma);
        sys0.minimize_fire(f_tol, 3000, dt0);
        sys0.compute_forces(true);
        double cur_sxy = sys0.sxy;
        double cur_u = sys0.energy / N;
        double dsig = sign * (cur_sxy - prev_sxy); // positive when stress rises in shear direction
        double du = cur_u - prev_u;

        // Initial elastic modulus estimate from first 5 non-drop steps
        if (st <= 5 && dsig > 0) { G_sum += dsig / dgamma; G_cnt++; }

        // Detect irreversible plastic drop: stress drop AND energy drop (or large stress drop)
        if (dsig < -dsig_thresh || du < -du_thresh) {
            res.n_drops++;
            if (res.n_drops == 1) {
                res.gamma_drop1 = st * dgamma;
                res.dsigma_drop1 = dsig;
                res.du_drop1 = du;
                res.d2_drop1 = compute_d2min(sys0, prev_x, prev_y, prev_g, sys0.x, sys0.y, sys0.gamma, d2_rcut);
                res.d2_tot1 = compute_d2min(sys0, x0, y0, g0, sys0.x, sys0.y, sys0.gamma, d2_rcut);
            }
            if (res.n_drops == 3) {
                res.d2_cum3 = compute_d2min(sys0, x0, y0, g0, sys0.x, sys0.y, sys0.gamma, d2_rcut);
            }
        }
        if (!got_fixed && st * dgamma >= gamma_fixed - 1e-12) {
            res.d2_fixed = compute_d2min(sys0, x0, y0, g0, sys0.x, sys0.y, sys0.gamma, d2_rcut);
            got_fixed = true;
        }
        prev_sxy = cur_sxy;
        prev_u = cur_u;
        prev_x = sys0.x;
        prev_y = sys0.y;
        prev_g = sys0.gamma;
        res.gamma_end = st * dgamma;
        if (res.n_drops >= 3 && got_fixed) break;
    }
    if (res.n_drops == 0) {
        res.d2_drop1 = compute_d2min(sys0, x0, y0, g0, sys0.x, sys0.y, sys0.gamma, d2_rcut);
        res.d2_tot1 = res.d2_drop1;
    }
    if (res.n_drops < 3) {
        res.d2_cum3 = compute_d2min(sys0, x0, y0, g0, sys0.x, sys0.y, sys0.gamma, d2_rcut);
    }
    if (!got_fixed) {
        res.d2_fixed = compute_d2min(sys0, x0, y0, g0, sys0.x, sys0.y, sys0.gamma, d2_rcut);
    }
    res.G_init = (G_cnt > 0) ? (G_sum / G_cnt) : 0.0;
    return res;
}

int main(int argc, char** argv) {
    std::string model = "KA2D";
    int N = 400;
    int seed_start = 0;
    int n_cfg = 20;
    double Tp = 0.5;
    int sweeps = 1200;
    double swap_prob = 0.0;
    double dgamma = 2e-4;
    double gamma_max = 0.10;
    double gamma_fixed = 0.03;
    double d2_rcut = 2.5;
    double dsig_thresh = 1e-3;
    double du_thresh = 1e-5;
    double f_tol = 1e-9;
    std::string outdir = "work/PC-001857/data/test";
    double rho_override = -1.0;

    for (int a = 1; a < argc; ++a) {
        std::string k = argv[a];
        if (k == "--model" && a + 1 < argc) model = argv[++a];
        else if (k == "--N" && a + 1 < argc) N = std::atoi(argv[++a]);
        else if (k == "--seed_start" && a + 1 < argc) seed_start = std::atoi(argv[++a]);
        else if (k == "--n_cfg" && a + 1 < argc) n_cfg = std::atoi(argv[++a]);
        else if (k == "--Tp" && a + 1 < argc) Tp = std::atof(argv[++a]);
        else if (k == "--sweeps" && a + 1 < argc) sweeps = std::atoi(argv[++a]);
        else if (k == "--swap" && a + 1 < argc) swap_prob = std::atof(argv[++a]);
        else if (k == "--dgamma" && a + 1 < argc) dgamma = std::atof(argv[++a]);
        else if (k == "--gamma_max" && a + 1 < argc) gamma_max = std::atof(argv[++a]);
        else if (k == "--gamma_fixed" && a + 1 < argc) gamma_fixed = std::atof(argv[++a]);
        else if (k == "--d2_rcut" && a + 1 < argc) d2_rcut = std::atof(argv[++a]);
        else if (k == "--dsig_th" && a + 1 < argc) dsig_thresh = std::atof(argv[++a]);
        else if (k == "--du_th" && a + 1 < argc) du_thresh = std::atof(argv[++a]);
        else if (k == "--ftol" && a + 1 < argc) f_tol = std::atof(argv[++a]);
        else if (k == "--rho" && a + 1 < argc) rho_override = std::atof(argv[++a]);
        else if (k == "--outdir" && a + 1 < argc) outdir = argv[++a];
    }

    fs::create_directories(outdir);
    auto mp = g2d::make_model(model, rho_override);

    std::ofstream meta(outdir + "/meta_" + std::to_string(seed_start) + ".csv");
    meta << "id,N,L,Tp,u0,P0,G_init,gd1_p,ds1_p,du1_p,nd_p,gd1_m,ds1_m,du1_m,nd_m,time_s\n";

    for (int idx = seed_start; idx < seed_start + n_cfg; ++idx) {
        auto t0 = std::chrono::steady_clock::now();
        std::mt19937_64 rng(2000003ULL * (uint64_t)(idx + 1) + 4999ULL * (uint64_t)N + (uint64_t)(Tp * 100000));
        g2d::System sys;
        sys.init_random(N, mp, rng);
        sys.soft_relax(400);
        if (model == "PIPL2D" && Tp < 0.20) {
            sys.equilibrate_mc(0.40, std::max(100, sweeps / 5), swap_prob, 0.20, rng);
            sys.equilibrate_mc(0.5 * (0.40 + Tp), std::max(100, sweeps / 4), swap_prob, 0.15, rng);
        } else if (model == "KA2D" || model == "KAWCA2D") {
            sys.equilibrate_mc(2.0, std::max(80, sweeps / 5), 0.0, 0.20, rng);
        }
        sys.equilibrate_mc(Tp, sweeps, swap_prob, (model == "HARM2D") ? 0.20 : 0.12, rng);
        double dt0 = (model == "HARM2D") ? 0.05 : 0.008;
        sys.minimize_fire(1e-11, 80000, dt0);
        sys.compute_forces(true);
        double u0 = sys.energy / N;
        double P0 = -0.5 * (sys.sxx + sys.syy);

        // Save strictly unloaded t=0 geometry (NO forces/stress/Hessian!)
        std::string base = outdir + "/c" + std::to_string(idx);
        sys.save_config(base + ".cfg");

        // Run AQS in +gamma_xy and -gamma_xy directions
        AQSResult rp = run_aqs(sys, +1.0, dgamma, gamma_max, d2_rcut, dsig_thresh, du_thresh, gamma_fixed, f_tol);
        AQSResult rm = run_aqs(sys, -1.0, dgamma, gamma_max, d2_rcut, dsig_thresh, du_thresh, gamma_fixed, f_tol);

        {
            std::ofstream lf(base + ".lbl", std::ios::binary);
            lf.write((char*)&N, sizeof(int));
            double hdr[9] = {u0, P0, rp.G_init, rp.gamma_drop1, rp.dsigma_drop1, rp.du_drop1,
                             rm.gamma_drop1, rm.dsigma_drop1, rm.du_drop1};
            int nd[2] = {rp.n_drops, rm.n_drops};
            lf.write((char*)hdr, sizeof(hdr));
            lf.write((char*)nd, sizeof(nd));
            lf.write((char*)rp.d2_drop1.data(), N * sizeof(double));
            lf.write((char*)rm.d2_drop1.data(), N * sizeof(double));
            lf.write((char*)rp.d2_tot1.data(), N * sizeof(double));
            lf.write((char*)rm.d2_tot1.data(), N * sizeof(double));
            lf.write((char*)rp.d2_cum3.data(), N * sizeof(double));
            lf.write((char*)rm.d2_cum3.data(), N * sizeof(double));
            lf.write((char*)rp.d2_fixed.data(), N * sizeof(double));
            lf.write((char*)rm.d2_fixed.data(), N * sizeof(double));
        }

        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        meta << idx << "," << N << "," << std::setprecision(8) << sys.L << "," << Tp
             << "," << u0 << "," << P0 << "," << rp.G_init
             << "," << rp.gamma_drop1 << "," << rp.dsigma_drop1 << "," << rp.du_drop1 << "," << rp.n_drops
             << "," << rm.gamma_drop1 << "," << rm.dsigma_drop1 << "," << rm.du_drop1 << "," << rm.n_drops
             << "," << dt << "\n";
        meta.flush();
        if (idx == seed_start || (idx - seed_start + 1) % 10 == 0 || idx == seed_start + n_cfg - 1) {
            std::cout << "[" << model << " N=" << N << " #" << idx << "] "
                      << "G=" << std::setprecision(3) << rp.G_init
                      << " gd1+=" << rp.gamma_drop1 << "(" << rp.n_drops << ")"
                      << " gd1-=" << rm.gamma_drop1 << "(" << rm.n_drops << ")"
                      << " t=" << std::setprecision(2) << dt << "s\n" << std::flush;
        }
    }
    return 0;
}
