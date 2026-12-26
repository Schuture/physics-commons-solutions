// chromatin_bd.cpp
// Fast 3D confined bead-spring (harmonic bonds + C1-smooth soft-repulsive core
// + Hermite-cubic attraction) active-passive block copolymer Brownian Dynamics
// simulator with:
//   - Colored Ornstein-Uhlenbeck (AOUP) scalar active forcing (Ta, tau_a) on A beads
//   - Optional kinetic (distance-independent k_off) reversible or permanent B-B cross-links
//   - Optional active cohesin loop extrusion (n_lefs, v_ext, lambda_lef)
//   - Mixed vs. pre-segregated initial states (hysteresis / equilibration check)
//   - O(N) spatial cell-list + Verlet neighbor list; exact on-the-fly Hi-C O/E,
//     S_AA, S_BB, S_comp, P(s), P'(s), radial offset, and A/B MSD measurement.
//
// Compile: g++ -O3 -std=c++17 -march=native -o .tmp/PC-006073/chromatin_bd submission/PC-006073/chromatin_bd.cpp -lm

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

struct Vec3 {
    double x, y, z;
};

struct Config {
    int N = 580;
    std::string seq_file = ""; // text file with 0 (B) or 1 (A) per line; if empty, alternating blocks
    int block_len = 50;        // used only if seq_file is empty
    double phi = 0.18;         // monomer packing fraction N*(pi/6) / (4/3 pi R^3)
    double eps_AA = 0.0;
    double eps_BB = 0.0;
    double eps_AB = 0.0;
    double Ta = 0.0;           // active temperature on A beads (in units of kB*T = 1)
    double tau_a = 0.0;        // AOUP persistence time (0 = white noise)
    double dt = 0.002;
    int eq_steps = 150000;
    int prod_steps = 300000;
    int sample_every = 500;
    double r_contact = 2.0;    // Hi-C contact cutoff
    double r_cut = 1.8;        // attraction cutoff
    // Reversible/permanent B-B cross-links
    double xl_kon = 0.0;       // rate per step-unit time when r < r_xl
    double xl_koff = 0.0;      // unbinding rate (0 = permanent)
    double xl_k = 15.0;        // cross-link spring constant
    double xl_r = 1.5;         // capture radius
    // Active cohesin loop extrusion
    int n_lefs = 0;
    double lef_v = 0.02;       // stepping rate per leg per unit time
    double lef_lambda = 30.0;  // mean processivity in beads
    double lef_k = 10.0;       // loop-anchor spring constant
    // Init mode & RNG
    std::string init_mode = "mixed"; // "mixed" or "segregated"
    unsigned long long seed = 42;
    std::string out_json = "";
    int min_sep_bins = 10;     // min separation for compartment saddle (10*100kb = 1Mb)
};

static void parse_args(int argc, char** argv, Config& c) {
    for (int i = 1; i < argc; ++i) {
        std::string k = argv[i];
        auto next_d = [&]() { return std::atof(argv[++i]); };
        auto next_i = [&]() { return std::atoi(argv[++i]); };
        auto next_s = [&]() { return std::string(argv[++i]); };
        if (k == "--N") c.N = next_i();
        else if (k == "--seq") c.seq_file = next_s();
        else if (k == "--block_len") c.block_len = next_i();
        else if (k == "--phi") c.phi = next_d();
        else if (k == "--eps_AA") c.eps_AA = next_d();
        else if (k == "--eps_BB") c.eps_BB = next_d();
        else if (k == "--eps_AB") c.eps_AB = next_d();
        else if (k == "--Ta") c.Ta = next_d();
        else if (k == "--tau_a") c.tau_a = next_d();
        else if (k == "--dt") c.dt = next_d();
        else if (k == "--eq_steps") c.eq_steps = next_i();
        else if (k == "--prod_steps") c.prod_steps = next_i();
        else if (k == "--sample_every") c.sample_every = next_i();
        else if (k == "--r_contact") c.r_contact = next_d();
        else if (k == "--r_cut") c.r_cut = next_d();
        else if (k == "--xl_kon") c.xl_kon = next_d();
        else if (k == "--xl_koff") c.xl_koff = next_d();
        else if (k == "--xl_k") c.xl_k = next_d();
        else if (k == "--n_lefs") c.n_lefs = next_i();
        else if (k == "--lef_v") c.lef_v = next_d();
        else if (k == "--lef_lambda") c.lef_lambda = next_d();
        else if (k == "--init") c.init_mode = next_s();
        else if (k == "--seed") c.seed = std::strtoull(argv[++i], nullptr, 10);
        else if (k == "--out") c.out_json = next_s();
        else if (k == "--min_sep") c.min_sep_bins = next_i();
        else {
            std::cerr << "Unknown arg: " << k << "\n";
            std::exit(1);
        }
    }
}

struct LEF {
    int left;
    int right;
    bool active;
};

int main(int argc, char** argv) {
    Config cfg;
    parse_args(argc, argv, cfg);

    std::vector<int> type;
    if (!cfg.seq_file.empty()) {
        std::ifstream fin(cfg.seq_file);
        if (!fin) {
            std::cerr << "Cannot open seq file: " << cfg.seq_file << "\n";
            return 1;
        }
        int v;
        while (fin >> v) type.push_back(v ? 1 : 0);
        cfg.N = (int)type.size();
    } else {
        type.resize(cfg.N);
        for (int i = 0; i < cfg.N; ++i) {
            type[i] = ((i / cfg.block_len) % 2 == 0) ? 1 : 0;
        }
    }
    const int N = cfg.N;
    const double R_eff = 0.5 * std::cbrt((double)N / cfg.phi);
    const double sigma = 1.0;
    const double sigma2 = sigma * sigma;
    const double r_cut = cfg.r_cut;
    const double r_cut2 = r_cut * r_cut;
    const double A_rep = 80.0;   // U_rep(r) = 0.5*A_rep*(1 - r/sigma)^2 for r < sigma (40 kBT barrier at r=0)
    const double K_bond = 60.0;  // Harmonic backbone spring U_bond = 0.5*K_bond*(r - sigma)^2
    const double K_wall = 50.0;
    const double PI = 3.14159265358979323846;

    double eps_mat[2][2] = {
        {cfg.eps_BB, cfg.eps_AB},
        {cfg.eps_AB, cfg.eps_AA}
    };

    std::mt19937_64 rng(cfg.seed);
    std::uniform_real_distribution<double> unif(0.0, 1.0);
    // Fast exact Box-Muller normal generator (~2.5x faster than libstdc++ std::normal_distribution)
    bool has_spare = false;
    double spare_val = 0.0;
    auto normal = [&](std::mt19937_64& g) -> double {
        if (has_spare) { has_spare = false; return spare_val; }
        double u1, u2;
        do { u1 = (double)(g() >> 11) * (1.0 / 9007199254740992.0); } while (u1 <= 1e-15);
        u2 = (double)(g() >> 11) * (1.0 / 9007199254740992.0);
        double mag = std::sqrt(-2.0 * std::log(u1));
        double ang = 6.2831853071795864769 * u2;
        spare_val = mag * std::sin(ang);
        has_spare = true;
        return mag * std::cos(ang);
    };

    // Initialize chain safely inside sphere with bond lengths ~0.95
    std::vector<Vec3> r(N), f(N), fa(N, {0.0, 0.0, 0.0});
    {
        double R_init = std::max(1.5, R_eff - 0.8);
        if (cfg.init_mode == "mixed") {
            r[0] = {0.0, 0.0, 0.0};
            for (int i = 1; i < N; ++i) {
                for (int tries = 0; tries < 200; ++tries) {
                    double ux = normal(rng), uy = normal(rng), uz = normal(rng);
                    double norm = std::sqrt(ux * ux + uy * uy + uz * uz) + 1e-12;
                    double step = 0.96;
                    Vec3 cand{r[i - 1].x + step * ux / norm,
                              r[i - 1].y + step * uy / norm,
                              r[i - 1].z + step * uz / norm};
                    double rad = std::sqrt(cand.x * cand.x + cand.y * cand.y + cand.z * cand.z);
                    if (rad < R_init) {
                        r[i] = cand;
                        break;
                    }
                    if (tries == 199) {
                        // Pull toward center along bond length
                        double cx = -r[i - 1].x, cy = -r[i - 1].y, cz = -r[i - 1].z;
                        double cn = std::sqrt(cx * cx + cy * cy + cz * cz) + 1e-12;
                        r[i] = {r[i - 1].x + step * cx / cn,
                                r[i - 1].y + step * cy / cn,
                                r[i - 1].z + step * cz / cn};
                    }
                }
            }
        } else {
            // Pre-segregated initialization: bias A toward x > +0.3*R_init, B toward x < -0.3*R_init
            // while keeping valid bond lengths <= 1.05
            r[0] = {(type[0] ? 0.45 : -0.45) * R_init, 0.0, 0.0};
            for (int i = 1; i < N; ++i) {
                double target_x = (type[i] ? 0.55 : -0.55) * R_init;
                Vec3 best = r[i - 1];
                double best_score = 1e18;
                for (int tries = 0; tries < 80; ++tries) {
                    double ux = normal(rng), uy = normal(rng), uz = normal(rng);
                    double norm = std::sqrt(ux * ux + uy * uy + uz * uz) + 1e-12;
                    Vec3 cand{r[i - 1].x + 0.96 * ux / norm,
                              r[i - 1].y + 0.96 * uy / norm,
                              r[i - 1].z + 0.96 * uz / norm};
                    double rad = std::sqrt(cand.x * cand.x + cand.y * cand.y + cand.z * cand.z);
                    if (rad >= R_init) continue;
                    double sc = (cand.x - target_x) * (cand.x - target_x)
                                + 0.15 * (cand.y * cand.y + cand.z * cand.z);
                    if (sc < best_score) {
                        best_score = sc;
                        best = cand;
                    }
                }
                if (best_score > 1e17) {
                    double cx = -r[i - 1].x, cy = -r[i - 1].y, cz = -r[i - 1].z;
                    double cn = std::sqrt(cx * cx + cy * cy + cz * cz) + 1e-12;
                    best = {r[i - 1].x + 0.96 * cx / cn,
                            r[i - 1].y + 0.96 * cy / cn,
                            r[i - 1].z + 0.96 * cz / cn};
                }
                r[i] = best;
            }
        }
    }

    // Brief initial overlap relaxation (1000 steps with exact repulsive core + harmonic bonds)
    for (int step = 0; step < 1000; ++step) {
        std::fill(f.begin(), f.end(), Vec3{0, 0, 0});
        for (int i = 0; i < N - 1; ++i) {
            double dx = r[i + 1].x - r[i].x;
            double dy = r[i + 1].y - r[i].y;
            double dz = r[i + 1].z - r[i].z;
            double d = std::sqrt(dx * dx + dy * dy + dz * dz) + 1e-12;
            double fac = K_bond * (d - sigma) / d;
            f[i].x += fac * dx; f[i].y += fac * dy; f[i].z += fac * dz;
            f[i + 1].x -= fac * dx; f[i + 1].y -= fac * dy; f[i + 1].z -= fac * dz;
        }
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                double dx = r[i].x - r[j].x;
                double dy = r[i].y - r[j].y;
                double dz = r[i].z - r[j].z;
                double d2 = dx * dx + dy * dy + dz * dz;
                if (d2 < sigma2) {
                    double d = std::sqrt(d2 + 1e-12);
                    double fac = A_rep * (1.0 - d / sigma) / (sigma * d);
                    f[i].x += fac * dx; f[i].y += fac * dy; f[i].z += fac * dz;
                    f[j].x -= fac * dx; f[j].y -= fac * dy; f[j].z -= fac * dz;
                }
            }
            double rad = std::sqrt(r[i].x * r[i].x + r[i].y * r[i].y + r[i].z * r[i].z);
            if (rad > R_eff) {
                double fac = -K_wall * (rad - R_eff) / rad;
                f[i].x += fac * r[i].x; f[i].y += fac * r[i].y; f[i].z += fac * r[i].z;
            }
        }
        double dt_rel = 0.001;
        for (int i = 0; i < N; ++i) {
            r[i].x += dt_rel * f[i].x + std::sqrt(2.0 * dt_rel) * normal(rng);
            r[i].y += dt_rel * f[i].y + std::sqrt(2.0 * dt_rel) * normal(rng);
            r[i].z += dt_rel * f[i].z + std::sqrt(2.0 * dt_rel) * normal(rng);
        }
    }

    // Initialize AOUP active force from exact stationary distribution
    if (cfg.Ta > 0.0 && cfg.tau_a > 0.0) {
        double sd = std::sqrt(cfg.Ta / cfg.tau_a);
        for (int i = 0; i < N; ++i) {
            if (type[i] == 1) {
                fa[i] = {sd * normal(rng), sd * normal(rng), sd * normal(rng)};
            }
        }
    }

    // Cross-link state: xl_partner[i] = -1 if unbound, else index j
    std::vector<int> xl_partner(N, -1);
    const bool use_xl = (cfg.xl_kon > 0.0);
    const double xl_r2 = cfg.xl_r * cfg.xl_r;
    // Update cross-links every xl_stride steps to save RNG overhead while staying exact
    const int xl_stride = 10;
    const double p_xl_on = 1.0 - std::exp(-cfg.xl_kon * cfg.dt * xl_stride);
    const double p_xl_off = (cfg.xl_koff > 0.0) ? (1.0 - std::exp(-cfg.xl_koff * cfg.dt * xl_stride)) : 0.0;

    // Cohesin LEFs
    std::vector<LEF> lefs(cfg.n_lefs);
    const int lef_stride = 10;
    const double p_lef_step = 1.0 - std::exp(-cfg.lef_v * cfg.dt * lef_stride);
    const double k_lef_unload = (cfg.lef_lambda > 0.0) ? (2.0 * cfg.lef_v / cfg.lef_lambda) : 0.0;
    const double p_lef_unload = 1.0 - std::exp(-k_lef_unload * cfg.dt * lef_stride);
    std::vector<int> occupied(N, 0);
    auto place_lef = [&](LEF& lf) {
        for (int tries = 0; tries < 50; ++tries) {
            int pos = (int)(unif(rng) * (N - 2)) + 1;
            if (!occupied[pos] && !occupied[pos + 1]) {
                lf.left = pos;
                lf.right = pos + 1;
                lf.active = true;
                occupied[pos] = 1;
                occupied[pos + 1] = 1;
                return;
            }
        }
        lf.active = false;
    };
    for (int m = 0; m < cfg.n_lefs; ++m) place_lef(lefs[m]);

    // Cell list geometry + Verlet force neighbor list (r_verlet = r_cut + 0.45)
    const double skin = 0.45;
    const double r_verlet = r_cut + skin;
    const double r_verlet2 = r_verlet * r_verlet;
    const double max_disp2_lim = (0.48 * skin) * (0.48 * skin);
    const double cell_size = std::max(r_verlet, cfg.r_contact);
    const double Lhalf = R_eff + 3.0;
    const int ncell = std::max(3, (int)std::ceil(2.0 * Lhalf / cell_size));
    const double inv_cell = (double)ncell / (2.0 * Lhalf);
    const int ncell3 = ncell * ncell * ncell;
    std::vector<int> head(ncell3, -1), next_p(N, -1);
    std::vector<Vec3> r_ref(N);
    std::vector<int> nl_i, nl_j;
    nl_i.reserve((size_t)N * 24);
    nl_j.reserve((size_t)N * 24);

    // 13 forward half-shell neighbor offsets + self cell (0,0,0)
    int off[13][3] = {
        {1,0,0}, {-1,1,0}, {0,1,0}, {1,1,0},
        {-1,-1,1}, {0,-1,1}, {1,-1,1}, {-1,0,1}, {0,0,1}, {1,0,1}, {-1,1,1}, {0,1,1}, {1,1,1}
    };

    auto rebuild_verlet = [&]() {
        std::fill(head.begin(), head.end(), -1);
        for (int i = 0; i < N; ++i) {
            r_ref[i] = r[i];
            int cx = std::clamp((int)((r[i].x + Lhalf) * inv_cell), 0, ncell - 1);
            int cy = std::clamp((int)((r[i].y + Lhalf) * inv_cell), 0, ncell - 1);
            int cz = std::clamp((int)((r[i].z + Lhalf) * inv_cell), 0, ncell - 1);
            int cid = (cx * ncell + cy) * ncell + cz;
            next_p[i] = head[cid];
            head[cid] = i;
        }
        nl_i.clear(); nl_j.clear();
        for (int cx = 0; cx < ncell; ++cx) {
            for (int cy = 0; cy < ncell; ++cy) {
                for (int cz = 0; cz < ncell; ++cz) {
                    int c1 = (cx * ncell + cy) * ncell + cz;
                    int i = head[c1];
                    if (i == -1) continue;
                    for (int a = i; a != -1; a = next_p[a]) {
                        for (int b = next_p[a]; b != -1; b = next_p[b]) {
                            double dx = r[a].x - r[b].x, dy = r[a].y - r[b].y, dz = r[a].z - r[b].z;
                            if (dx * dx + dy * dy + dz * dz < r_verlet2) { nl_i.push_back(a); nl_j.push_back(b); }
                        }
                    }
                    for (int o = 0; o < 13; ++o) {
                        int nx = cx + off[o][0], ny = cy + off[o][1], nz = cz + off[o][2];
                        if (nx < 0 || nx >= ncell || ny < 0 || ny >= ncell || nz < 0 || nz >= ncell) continue;
                        int c2 = (nx * ncell + ny) * ncell + nz;
                        int j0 = head[c2];
                        if (j0 == -1) continue;
                        for (int a = i; a != -1; a = next_p[a]) {
                            for (int b = j0; b != -1; b = next_p[b]) {
                                double dx = r[a].x - r[b].x, dy = r[a].y - r[b].y, dz = r[a].z - r[b].z;
                                if (dx * dx + dy * dy + dz * dz < r_verlet2) { nl_i.push_back(a); nl_j.push_back(b); }
                            }
                        }
                    }
                }
            }
        }
    };
    rebuild_verlet();

    // AOUP update coefficients
    const double ou_decay = (cfg.tau_a > 0.0) ? std::exp(-cfg.dt / cfg.tau_a) : 0.0;
    const double ou_noise = (cfg.Ta > 0.0 && cfg.tau_a > 0.0)
        ? std::sqrt((cfg.Ta / cfg.tau_a) * (1.0 - ou_decay * ou_decay)) : 0.0;
    const double sd_B = std::sqrt(2.0 * cfg.dt);
    const double sd_A = (cfg.tau_a <= 0.0) ? std::sqrt(2.0 * (1.0 + cfg.Ta) * cfg.dt) : sd_B;

    // Production accumulators
    std::vector<double> contact_mat((size_t)N * N, 0.0);
    int n_samples = 0;
    double sum_rA = 0.0, sum_rB = 0.0, sum_rA2 = 0.0, sum_rB2 = 0.0;
    double sum_xl_count = 0.0;
    // Save trajectory snapshots for MSD computation (every 50 steps -> delta_t = 0.1..20)
    const int msd_stride = 50;
    const int max_msd_frames = 400;
    std::vector<std::vector<Vec3>> msd_traj;
    msd_traj.reserve(max_msd_frames);

    const int total_steps = cfg.eq_steps + cfg.prod_steps;
    const double rc_con2 = cfg.r_contact * cfg.r_contact;

    const double inv_dr = 1.0 / (r_cut - sigma);
    const double att_pref = -6.0 * inv_dr;
    auto pair_force = [&](int i, int j, bool do_xl_try) {
        double dx = r[i].x - r[j].x;
        double dy = r[i].y - r[j].y;
        double dz = r[i].z - r[j].z;
        double d2 = dx * dx + dy * dy + dz * dz;
        if (d2 >= r_cut2) return;

        double fac = 0.0;
        if (d2 < sigma2) {
            double d = std::sqrt(d2 + 1e-12);
            fac = A_rep * (1.0 - d) / d;
        } else {
            double eps = eps_mat[type[i]][type[j]];
            if (eps != 0.0) {
                double d = std::sqrt(d2);
                double u = (d - sigma) * inv_dr;
                fac = att_pref * eps * u * (1.0 - u) / d;
            }
        }
        if (fac != 0.0) {
            f[i].x += fac * dx; f[i].y += fac * dy; f[i].z += fac * dz;
            f[j].x -= fac * dx; f[j].y -= fac * dy; f[j].z -= fac * dz;
        }
        // Stochastic B-B cross-link binding
        if (do_xl_try && d2 < xl_r2 && type[i] == 0 && type[j] == 0
            && std::abs(i - j) >= 3 && xl_partner[i] == -1 && xl_partner[j] == -1) {
            if (unif(rng) < p_xl_on) {
                xl_partner[i] = j;
                xl_partner[j] = i;
            }
        }
    };

    for (int step = 0; step < total_steps; ++step) {
        std::fill(f.begin(), f.end(), Vec3{0.0, 0.0, 0.0});

        bool do_xl_try = use_xl && (step % xl_stride == 0);
        if (do_xl_try && p_xl_off > 0.0) {
            for (int i = 0; i < N; ++i) {
                int j = xl_partner[i];
                if (j > i && unif(rng) < p_xl_off) {
                    xl_partner[i] = -1;
                    xl_partner[j] = -1;
                }
            }
        }

        // Non-bonded Verlet neighbor list loop
        const size_t n_pairs = nl_i.size();
        for (size_t p = 0; p < n_pairs; ++p) {
            pair_force(nl_i[p], nl_j[p], do_xl_try);
        }

        // Harmonic backbone bonds
        for (int i = 0; i < N - 1; ++i) {
            double dx = r[i + 1].x - r[i].x;
            double dy = r[i + 1].y - r[i].y;
            double dz = r[i + 1].z - r[i].z;
            double d = std::sqrt(dx * dx + dy * dy + dz * dz) + 1e-12;
            if (!std::isfinite(d) || d > 5.0) {
                std::cerr << "Bond blowup at step " << step << " bond " << i << " d=" << d << "\n";
                return 2;
            }
            double fac = K_bond * (d - sigma) / d;
            f[i].x += fac * dx; f[i].y += fac * dy; f[i].z += fac * dz;
            f[i + 1].x -= fac * dx; f[i + 1].y -= fac * dy; f[i + 1].z -= fac * dz;
        }

        // Active cross-link springs
        if (use_xl) {
            for (int i = 0; i < N; ++i) {
                int j = xl_partner[i];
                if (j > i) {
                    double dx = r[j].x - r[i].x;
                    double dy = r[j].y - r[i].y;
                    double dz = r[j].z - r[i].z;
                    double d = std::sqrt(dx * dx + dy * dy + dz * dz) + 1e-12;
                    double fac = cfg.xl_k * (d - 1.0) / d;
                    f[i].x += fac * dx; f[i].y += fac * dy; f[i].z += fac * dz;
                    f[j].x -= fac * dx; f[j].y -= fac * dy; f[j].z -= fac * dz;
                }
            }
        }

        // Cohesin LEF stepping & loop-anchor harmonic bonds
        if (cfg.n_lefs > 0) {
            if (step % lef_stride == 0) {
                for (int m = 0; m < cfg.n_lefs; ++m) {
                    LEF& lf = lefs[m];
                    if (!lf.active) { place_lef(lf); continue; }
                    if (unif(rng) < p_lef_unload) {
                        occupied[lf.left] = 0;
                        occupied[lf.right] = 0;
                        lf.active = false;
                        place_lef(lf);
                        continue;
                    }
                    if (lf.left > 0 && !occupied[lf.left - 1] && unif(rng) < p_lef_step) {
                        occupied[lf.left] = 0;
                        lf.left--;
                        occupied[lf.left] = 1;
                    }
                    if (lf.right < N - 1 && !occupied[lf.right + 1] && unif(rng) < p_lef_step) {
                        occupied[lf.right] = 0;
                        lf.right++;
                        occupied[lf.right] = 1;
                    }
                }
            }
            for (int m = 0; m < cfg.n_lefs; ++m) {
                if (!lefs[m].active) continue;
                int i = lefs[m].left, j = lefs[m].right;
                double dx = r[j].x - r[i].x;
                double dy = r[j].y - r[i].y;
                double dz = r[j].z - r[i].z;
                double d = std::sqrt(dx * dx + dy * dy + dz * dz) + 1e-12;
                double fac = cfg.lef_k * (d - 1.0) / d;
                f[i].x += fac * dx; f[i].y += fac * dy; f[i].z += fac * dz;
                f[j].x -= fac * dx; f[j].y -= fac * dy; f[j].z -= fac * dz;
            }
        }

        // Spherical confinement + Brownian + AOUP position integration
        for (int i = 0; i < N; ++i) {
            double rad = std::sqrt(r[i].x * r[i].x + r[i].y * r[i].y + r[i].z * r[i].z);
            if (rad > R_eff) {
                double fac = -K_wall * (rad - R_eff) / rad;
                f[i].x += fac * r[i].x;
                f[i].y += fac * r[i].y;
                f[i].z += fac * r[i].z;
            }
            double fx = f[i].x, fy = f[i].y, fz = f[i].z;
            if (type[i] == 1 && cfg.Ta > 0.0 && cfg.tau_a > 0.0) {
                fx += fa[i].x; fy += fa[i].y; fz += fa[i].z;
                fa[i].x = ou_decay * fa[i].x + ou_noise * normal(rng);
                fa[i].y = ou_decay * fa[i].y + ou_noise * normal(rng);
                fa[i].z = ou_decay * fa[i].z + ou_noise * normal(rng);
            }
            double sd = (type[i] == 1) ? sd_A : sd_B;
            r[i].x += cfg.dt * fx + sd * normal(rng);
            r[i].y += cfg.dt * fy + sd * normal(rng);
            r[i].z += cfg.dt * fz + sd * normal(rng);
        }

        // Check Verlet skin condition
        double max_d2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double dx = r[i].x - r_ref[i].x, dy = r[i].y - r_ref[i].y, dz = r[i].z - r_ref[i].z;
            double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 > max_d2) max_d2 = d2;
        }
        if (max_d2 > max_disp2_lim) rebuild_verlet();

        // Sampling during production
        if (step >= cfg.eq_steps) {
            int pstep = step - cfg.eq_steps;
            if ((int)msd_traj.size() < max_msd_frames && (pstep % msd_stride == 0)) {
                msd_traj.push_back(r);
            }
            if (pstep % cfg.sample_every == 0) {
                n_samples++;
                // Exact contact counting over all pairs within r_contact via cell list
                std::fill(head.begin(), head.end(), -1);
                for (int i = 0; i < N; ++i) {
                    int cx = std::clamp((int)((r[i].x + Lhalf) * inv_cell), 0, ncell - 1);
                    int cy = std::clamp((int)((r[i].y + Lhalf) * inv_cell), 0, ncell - 1);
                    int cz = std::clamp((int)((r[i].z + Lhalf) * inv_cell), 0, ncell - 1);
                    int cid = (cx * ncell + cy) * ncell + cz;
                    next_p[i] = head[cid];
                    head[cid] = i;
                }
                auto add_con = [&](int i, int j) {
                    double dx = r[i].x - r[j].x, dy = r[i].y - r[j].y, dz = r[i].z - r[j].z;
                    if (dx * dx + dy * dy + dz * dz < rc_con2) {
                        contact_mat[(size_t)i * N + j] += 1.0;
                        contact_mat[(size_t)j * N + i] += 1.0;
                    }
                };
                for (int cx = 0; cx < ncell; ++cx) {
                    for (int cy = 0; cy < ncell; ++cy) {
                        for (int cz = 0; cz < ncell; ++cz) {
                            int c1 = (cx * ncell + cy) * ncell + cz;
                            int i = head[c1];
                            if (i == -1) continue;
                            for (int a = i; a != -1; a = next_p[a])
                                for (int b = next_p[a]; b != -1; b = next_p[b]) add_con(a, b);
                            for (int o = 0; o < 13; ++o) {
                                int nx = cx + off[o][0], ny = cy + off[o][1], nz = cz + off[o][2];
                                if (nx < 0 || nx >= ncell || ny < 0 || ny >= ncell || nz < 0 || nz >= ncell) continue;
                                int c2 = (nx * ncell + ny) * ncell + nz;
                                int j0 = head[c2];
                                if (j0 == -1) continue;
                                for (int a = i; a != -1; a = next_p[a])
                                    for (int b = j0; b != -1; b = next_p[b]) add_con(a, b);
                            }
                        }
                    }
                }
                int nA = 0, nB = 0;
                double rA = 0, rB = 0, rA2 = 0, rB2 = 0;
                int xlc = 0;
                for (int i = 0; i < N; ++i) {
                    double d2 = r[i].x * r[i].x + r[i].y * r[i].y + r[i].z * r[i].z;
                    double d = std::sqrt(d2);
                    if (type[i] == 1) { rA += d; rA2 += d2; nA++; }
                    else { rB += d; rB2 += d2; nB++; }
                    if (use_xl && xl_partner[i] > i) xlc++;
                }
                sum_rA += rA / std::max(1, nA);
                sum_rB += rB / std::max(1, nB);
                sum_rA2 += rA2 / std::max(1, nA);
                sum_rB2 += rB2 / std::max(1, nB);
                sum_xl_count += xlc;
            }
        }
    }

    // Normalize contact matrix by n_samples
    for (double& v : contact_mat) v /= (double)n_samples;

    // Expected P(s) overall and by AA/BB/AB
    std::vector<double> P_all(N, 0.0), P_AA(N, 0.0), P_BB(N, 0.0), P_AB(N, 0.0);
    std::vector<long long> cnt_all(N, 0), cnt_AA(N, 0), cnt_BB(N, 0), cnt_AB(N, 0);
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            int s = j - i;
            double v = contact_mat[(size_t)i * N + j];
            P_all[s] += v; cnt_all[s]++;
            if (type[i] == 1 && type[j] == 1) { P_AA[s] += v; cnt_AA[s]++; }
            else if (type[i] == 0 && type[j] == 0) { P_BB[s] += v; cnt_BB[s]++; }
            else { P_AB[s] += v; cnt_AB[s]++; }
        }
    }
    for (int s = 1; s < N; ++s) {
        if (cnt_all[s] > 0) P_all[s] /= cnt_all[s];
        if (cnt_AA[s] > 0) P_AA[s] /= cnt_AA[s];
        if (cnt_BB[s] > 0) P_BB[s] /= cnt_BB[s];
        if (cnt_AB[s] > 0) P_AB[s] /= cnt_AB[s];
    }

    // O/E compartment strength (for s >= cfg.min_sep_bins)
    double oe_AA = 0, oe_BB = 0, oe_AB = 0;
    long long n_AA = 0, n_BB = 0, n_AB = 0;
    double oe_AA_sh = 0, oe_BB_sh = 0, oe_AB_sh = 0;
    long long n_AA_sh = 0, n_BB_sh = 0, n_AB_sh = 0;
    double oe_AA_lg = 0, oe_BB_lg = 0, oe_AB_lg = 0;
    long long n_AA_lg = 0, n_BB_lg = 0, n_AB_lg = 0;
    int split_sep = std::min(N / 3, std::max(cfg.min_sep_bins * 4, 100));

    for (int i = 0; i < N; ++i) {
        for (int j = i + cfg.min_sep_bins; j < N; ++j) {
            int s = j - i;
            if (P_all[s] <= 1e-12) continue;
            double oe = contact_mat[(size_t)i * N + j] / P_all[s];
            if (type[i] == 1 && type[j] == 1) {
                oe_AA += oe; n_AA++;
                if (s < split_sep) { oe_AA_sh += oe; n_AA_sh++; } else { oe_AA_lg += oe; n_AA_lg++; }
            } else if (type[i] == 0 && type[j] == 0) {
                oe_BB += oe; n_BB++;
                if (s < split_sep) { oe_BB_sh += oe; n_BB_sh++; } else { oe_BB_lg += oe; n_BB_lg++; }
            } else {
                oe_AB += oe; n_AB++;
                if (s < split_sep) { oe_AB_sh += oe; n_AB_sh++; } else { oe_AB_lg += oe; n_AB_lg++; }
            }
        }
    }
    oe_AA /= std::max(1LL, n_AA);
    oe_BB /= std::max(1LL, n_BB);
    oe_AB /= std::max(1LL, n_AB);
    double S_AA = oe_AA / std::max(1e-12, oe_AB);
    double S_BB = oe_BB / std::max(1e-12, oe_AB);
    double S_comp = 0.5 * (S_AA + S_BB);
    double S_geom = std::sqrt(std::max(0.0, S_AA * S_BB));
    double comp2 = (oe_AA + oe_BB - 2.0 * oe_AB) / std::max(1e-12, oe_AA + oe_BB + 2.0 * oe_AB);

    double S_AA_sh = (oe_AA_sh / std::max(1LL, n_AA_sh)) / std::max(1e-12, oe_AB_sh / std::max(1LL, n_AB_sh));
    double S_BB_sh = (oe_BB_sh / std::max(1LL, n_BB_sh)) / std::max(1e-12, oe_AB_sh / std::max(1LL, n_AB_sh));
    double S_AA_lg = (oe_AA_lg / std::max(1LL, n_AA_lg)) / std::max(1e-12, oe_AB_lg / std::max(1LL, n_AB_lg));
    double S_BB_lg = (oe_BB_lg / std::max(1LL, n_BB_lg)) / std::max(1e-12, oe_AB_lg / std::max(1LL, n_AB_lg));

    // MSD at lags = {1, 2, 5, 10, 20, 50, 100} frames (dt_frame = msd_stride * dt)
    std::vector<int> lags = {1, 2, 5, 10, 20, 50, 100};
    std::vector<double> lag_t, msdA, msdB;
    int nf = (int)msd_traj.size();
    for (int lg : lags) {
        if (lg >= nf) continue;
        double sA = 0, sB = 0;
        long long cA = 0, cB = 0;
        for (int t0 = 0; t0 + lg < nf; ++t0) {
            const auto& f0 = msd_traj[t0];
            const auto& f1 = msd_traj[t0 + lg];
            for (int i = 0; i < N; ++i) {
                double dx = f1[i].x - f0[i].x;
                double dy = f1[i].y - f0[i].y;
                double dz = f1[i].z - f0[i].z;
                double d2 = dx * dx + dy * dy + dz * dz;
                if (type[i] == 1) { sA += d2; cA++; } else { sB += d2; cB++; }
            }
        }
        lag_t.push_back(lg * msd_stride * cfg.dt);
        msdA.push_back(sA / std::max(1LL, cA));
        msdB.push_back(sB / std::max(1LL, cB));
    }

    // Contact scaling log-slope gamma over intermediate-to-long separations (s in [5, 80])
    // and short extrusion shoulder metric: mean P'(s) in [3, 12] minus [15, 45]
    std::vector<double> ps_s, ps_p;
    for (int s = 2; s < std::min(N - 1, 250); ++s) {
        if (P_all[s] > 0) { ps_s.push_back((double)s); ps_p.push_back(P_all[s]); }
    }
    auto fit_slope = [&](int s_lo, int s_hi) {
        double sx = 0, sy = 0, sxx = 0, sxy = 0; int cnt = 0;
        for (int s = s_lo; s <= std::min(s_hi, N - 1); ++s) {
            if (P_all[s] > 1e-12) {
                double lx = std::log((double)s), ly = std::log(P_all[s]);
                sx += lx; sy += ly; sxx += lx * lx; sxy += lx * ly; cnt++;
            }
        }
        if (cnt < 2) return 0.0;
        return (cnt * sxy - sx * sy) / std::max(1e-12, cnt * sxx - sx * sx);
    };
    double slope_short = fit_slope(3, 12);
    double slope_mid = fit_slope(15, 60);
    double slope_long = fit_slope(60, std::min(200, N / 2));
    double extr_shoulder = slope_short - slope_mid;

    double mean_rA = (sum_rA / n_samples) / R_eff;
    double mean_rB = (sum_rB / n_samples) / R_eff;
    double dr_BA = mean_rB - mean_rA;
    double nB_tot = 0;
    for (int t : type) if (t == 0) nB_tot += 1.0;
    double xl_frac = (nB_tot > 0) ? (2.0 * (sum_xl_count / n_samples) / nB_tot) : 0.0;

    // Emit JSON summary
    std::ostringstream os;
    os.precision(6);
    os << "{\n";
    os << "  \"N\": " << N << ", \"phi\": " << cfg.phi << ", \"R_eff\": " << R_eff << ",\n";
    os << "  \"eps_AA\": " << cfg.eps_AA << ", \"eps_BB\": " << cfg.eps_BB << ", \"eps_AB\": " << cfg.eps_AB << ",\n";
    os << "  \"Ta\": " << cfg.Ta << ", \"tau_a\": " << cfg.tau_a << ", \"dt\": " << cfg.dt << ",\n";
    os << "  \"xl_kon\": " << cfg.xl_kon << ", \"xl_koff\": " << cfg.xl_koff << ", \"xl_frac\": " << xl_frac << ",\n";
    os << "  \"n_lefs\": " << cfg.n_lefs << ", \"lef_v\": " << cfg.lef_v << ", \"lef_lambda\": " << cfg.lef_lambda << ",\n";
    os << "  \"init\": \"" << cfg.init_mode << "\", \"seed\": " << cfg.seed << ", \"n_samples\": " << n_samples << ",\n";
    os << "  \"oe_AA\": " << oe_AA << ", \"oe_BB\": " << oe_BB << ", \"oe_AB\": " << oe_AB << ",\n";
    os << "  \"S_AA\": " << S_AA << ", \"S_BB\": " << S_BB << ", \"S_comp\": " << S_comp
       << ", \"S_geom\": " << S_geom << ", \"comp2\": " << comp2 << ",\n";
    os << "  \"S_AA_short\": " << S_AA_sh << ", \"S_BB_short\": " << S_BB_sh
       << ", \"S_AA_long\": " << S_AA_lg << ", \"S_BB_long\": " << S_BB_lg << ",\n";
    os << "  \"mean_rA\": " << mean_rA << ", \"mean_rB\": " << mean_rB << ", \"dr_BA\": " << dr_BA << ",\n";
    os << "  \"slope_short\": " << slope_short << ", \"slope_mid\": " << slope_mid
       << ", \"slope_long\": " << slope_long << ", \"extr_shoulder\": " << extr_shoulder << ",\n";
    os << "  \"msd_lag_t\": [";
    for (size_t k = 0; k < lag_t.size(); ++k) os << (k ? ", " : "") << lag_t[k];
    os << "],\n  \"msd_A\": [";
    for (size_t k = 0; k < msdA.size(); ++k) os << (k ? ", " : "") << msdA[k];
    os << "],\n  \"msd_B\": [";
    for (size_t k = 0; k < msdB.size(); ++k) os << (k ? ", " : "") << msdB[k];
    os << "],\n  \"msd_ratio_last\": " << (msdB.empty() ? 1.0 : msdA.back() / std::max(1e-12, msdB.back())) << "\n";
    os << "}\n";

    if (!cfg.out_json.empty()) {
        std::ofstream fout(cfg.out_json);
        fout << os.str();
    } else {
        std::cout << os.str();
    }
    return 0;
}
