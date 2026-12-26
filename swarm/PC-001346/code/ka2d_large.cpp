// Fast O(N) Cell-List KA2D Simulator for large system sizes (N = 176, 352, 704)
// Supports:
//  - "pt": Swap MC + Parallel Tempering down to T ~ 0.111, saving equilibrated configs
//  - "slab": Direct T->0 pinned-wall amorphous-amorphous interface energy gamma_E(L)
//  - "shh": Exact k-dependent local inherent-energy & density-projected structure factor S_ee(k)
//           to test whether local quenched energy fluctuations in 2D KA are hyperuniform or finite at k->0!

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

static constexpr double C0 = 0.04049023795;
static constexpr double C2 = -0.00970155098;
static constexpr double C4 = 0.00062012616;
static constexpr double RCUT_MAX = 2.5; // max sigma = 1.0 -> rcut_max = 2.5
static constexpr double RCUT2_FACTOR = 6.25;

static constexpr double EPS_MAT[3][3] = {
    {1.00, 1.50, 0.75},
    {1.50, 0.50, 1.50},
    {0.75, 1.50, 0.75}
};
static constexpr double SIG_MAT[3][3] = {
    {1.00, 0.80, 0.90},
    {0.80, 0.88, 0.80},
    {0.90, 0.80, 0.94}
};

struct RNG {
    uint64_t s;
    explicit RNG(uint64_t seed = 42ULL) : s(seed ? seed : 88172645463325252ULL) {}
    inline uint64_t next_u64() {
        uint64_t x = s;
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        return s = x;
    }
    inline double uniform() { return (next_u64() >> 11) * (1.0 / 9007199254740992.0); }
    inline int randint(int n) { return static_cast<int>(next_u64() % static_cast<uint64_t>(n)); }
};

struct KA2DCell {
    int N, nc;
    double L, invL, halfL, cell_w;
    std::vector<double> x, y;
    std::vector<int> type;
    std::vector<int> head, next, cell_of;
    double eps4[3][3], inv_sig2[3][3], rcut2[3][3];

    KA2DCell(int N_, double rho = 1.19) : N(N_) {
        int k = N / 11;
        L = std::sqrt(static_cast<double>(N) / rho);
        invL = 1.0 / L;
        halfL = 0.5 * L;
        nc = std::max(3, static_cast<int>(std::floor(L / RCUT_MAX)));
        cell_w = L / nc;
        x.resize(N); y.resize(N); type.resize(N);
        int idx = 0;
        for (int c = 0; c < 5 * k; ++c) type[idx++] = 0;
        for (int c = 0; c < 3 * k; ++c) type[idx++] = 1;
        for (int c = 0; c < 3 * k; ++c) type[idx++] = 2;
        head.assign(nc * nc, -1);
        next.assign(N, -1);
        cell_of.assign(N, 0);
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) {
                eps4[a][b] = 4.0 * EPS_MAT[a][b];
                double s2 = SIG_MAT[a][b] * SIG_MAT[a][b];
                inv_sig2[a][b] = 1.0 / s2;
                rcut2[a][b] = RCUT2_FACTOR * s2;
            }
    }

    inline double wrap(double dx) const {
        if (dx > halfL) dx -= L;
        else if (dx < -halfL) dx += L;
        return dx;
    }
    inline double wrap_pos(double px) const {
        if (px >= L) px -= L;
        else if (px < 0.0) px += L;
        if (px >= L || px < 0.0) {
            px -= L * std::floor(px * invL);
            if (px >= L) px -= L;
        }
        return px;
    }
    inline int get_cell(double px, double py) const {
        int cx = std::min(nc - 1, std::max(0, static_cast<int>(px / cell_w)));
        int cy = std::min(nc - 1, std::max(0, static_cast<int>(py / cell_w)));
        return cy * nc + cx;
    }

    void build_cells() {
        std::fill(head.begin(), head.end(), -1);
        for (int i = 0; i < N; ++i) {
            int c = get_cell(x[i], y[i]);
            cell_of[i] = c;
            next[i] = head[c];
            head[c] = i;
        }
    }

    void remove_from_cell(int i, int c) {
        if (head[c] == i) { head[c] = next[i]; return; }
        int cur = head[c];
        while (cur != -1 && next[cur] != i) cur = next[cur];
        if (cur != -1) next[cur] = next[i];
    }

    void move_cell(int i, int new_c) {
        int old_c = cell_of[i];
        if (old_c == new_c) return;
        remove_from_cell(i, old_c);
        cell_of[i] = new_c;
        next[i] = head[new_c];
        head[new_c] = i;
    }

    inline double pair_e(double r2, int ta, int tb) const {
        if (r2 >= rcut2[ta][tb]) return 0.0;
        double u2 = r2 * inv_sig2[ta][tb];
        double iu2 = 1.0 / u2;
        double iu6 = iu2 * iu2 * iu2;
        return eps4[ta][tb] * (iu6 * iu6 - iu6 + C0 + u2 * (C2 + C4 * u2));
    }

    inline double pair_ef(double r2, int ta, int tb, double &fr) const {
        if (r2 >= rcut2[ta][tb]) { fr = 0.0; return 0.0; }
        double is2 = inv_sig2[ta][tb];
        double u2 = r2 * is2;
        double iu2 = 1.0 / u2;
        double iu6 = iu2 * iu2 * iu2;
        double iu12 = iu6 * iu6;
        double e4 = eps4[ta][tb];
        fr = e4 * is2 * ((12.0 * iu12 - 6.0 * iu6) * iu2 - 2.0 * C2 - 4.0 * C4 * u2);
        return e4 * (iu12 - iu6 + C0 + u2 * (C2 + C4 * u2));
    }

    double particle_e(int i, double xi, double yi, int ti, int skip = -1) const {
        int cx = std::min(nc - 1, std::max(0, static_cast<int>(xi / cell_w)));
        int cy = std::min(nc - 1, std::max(0, static_cast<int>(yi / cell_w)));
        double E = 0.0;
        for (int dy = -1; dy <= 1; ++dy) {
            int ny = cy + dy;
            if (ny < 0) ny += nc; else if (ny >= nc) ny -= nc;
            int row = ny * nc;
            for (int dx = -1; dx <= 1; ++dx) {
                int nx = cx + dx;
                if (nx < 0) nx += nc; else if (nx >= nc) nx -= nc;
                for (int j = head[row + nx]; j != -1; j = next[j]) {
                    if (j == i || j == skip) continue;
                    double ddx = wrap(xi - x[j]);
                    double ddy = wrap(yi - y[j]);
                    E += pair_e(ddx * ddx + ddy * ddy, ti, type[j]);
                }
            }
        }
        return E;
    }

    double total_energy() const {
        double E = 0.0;
        for (int i = 0; i < N; ++i) E += particle_e(i, x[i], y[i], type[i]);
        return 0.5 * E;
    }

    void init_lattice(RNG &rng) {
        int side = static_cast<int>(std::ceil(std::sqrt(static_cast<double>(N))));
        double sp = L / side;
        std::vector<int> perm(N);
        std::iota(perm.begin(), perm.end(), 0);
        for (int i = N - 1; i > 0; --i) std::swap(perm[i], perm[rng.randint(i + 1)]);
        for (int k = 0; k < N; ++k) {
            int p = perm[k];
            x[p] = wrap_pos((k % side + 0.5 + 0.1 * (rng.uniform() - 0.5)) * sp);
            y[p] = wrap_pos((k / side + 0.5 + 0.1 * (rng.uniform() - 0.5)) * sp);
        }
        build_cells();
    }

    void mc_sweep(double beta, double step, int n_sw, RNG &rng, double &E_cur, int &disp_acc,
                  const std::vector<uint8_t> *pinned = nullptr, double wall_w = 0.0) {
        for (int m = 0; m < N; ++m) {
            int i = rng.randint(N);
            if (pinned && (*pinned)[i]) continue;
            double xi = x[i], yi = y[i];
            int ti = type[i];
            double nx = wrap_pos(xi + step * (2.0 * rng.uniform() - 1.0));
            double ny = wrap_pos(yi + step * (2.0 * rng.uniform() - 1.0));
            if (pinned && nx < wall_w - 0.1) continue;
            double e0 = particle_e(i, xi, yi, ti);
            double e1 = particle_e(i, nx, ny, ti);
            double dE = e1 - e0;
            if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
                x[i] = nx; y[i] = ny;
                move_cell(i, get_cell(nx, ny));
                E_cur += dE;
                disp_acc++;
            }
        }
        for (int m = 0; m < n_sw; ++m) {
            int i = rng.randint(N);
            int j = rng.randint(N - 1);
            if (j >= i) j++;
            if (pinned && ((*pinned)[i] || (*pinned)[j])) continue;
            int ti = type[i], tj = type[j];
            if (ti == tj) continue;
            double dE = (particle_e(i, x[i], y[i], tj, j) - particle_e(i, x[i], y[i], ti, j))
                      + (particle_e(j, x[j], y[j], ti, i) - particle_e(j, x[j], y[j], tj, i));
            if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
                std::swap(type[i], type[j]);
                E_cur += dE;
            }
        }
    }

    double minimize_fire(const std::vector<uint8_t> *pinned = nullptr, int max_steps = 4000, double f_tol = 1e-9) {
        std::vector<double> vx(N, 0.0), vy(N, 0.0), fx(N, 0.0), fy(N, 0.0);
        double dt = 0.005, dt_max = 0.04, alpha = 0.1;
        int n_pos = 0;
        auto eval_ef = [&]() {
            build_cells();
            std::fill(fx.begin(), fx.end(), 0.0);
            std::fill(fy.begin(), fy.end(), 0.0);
            double E = 0.0;
            for (int i = 0; i < N; ++i) {
                int cx = cell_of[i] % nc, cy = cell_of[i] / nc;
                double xi = x[i], yi = y[i];
                int ti = type[i];
                for (int dy = -1; dy <= 1; ++dy) {
                    int ny = cy + dy; if (ny < 0) ny += nc; else if (ny >= nc) ny -= nc;
                    int row = ny * nc;
                    for (int dx = -1; dx <= 1; ++dx) {
                        int nx = cx + dx; if (nx < 0) nx += nc; else if (nx >= nc) nx -= nc;
                        for (int j = head[row + nx]; j != -1; j = next[j]) {
                            if (j <= i) continue;
                            double ddx = wrap(xi - x[j]);
                            double ddy = wrap(yi - y[j]);
                            double fr = 0.0;
                            E += pair_ef(ddx * ddx + ddy * ddy, ti, type[j], fr);
                            if (fr != 0.0) {
                                fx[i] += fr * ddx; fy[i] += fr * ddy;
                                fx[j] -= fr * ddx; fy[j] -= fr * ddy;
                            }
                        }
                    }
                }
            }
            if (pinned) for (int i = 0; i < N; ++i) if ((*pinned)[i]) fx[i] = fy[i] = 0.0;
            return E;
        };
        double E = eval_ef();
        for (int step = 0; step < max_steps; ++step) {
            double fmax2 = 0.0;
            for (int i = 0; i < N; ++i) fmax2 = std::max(fmax2, fx[i] * fx[i] + fy[i] * fy[i]);
            if (fmax2 < f_tol * f_tol) break;
            for (int i = 0; i < N; ++i) {
                if (pinned && (*pinned)[i]) continue;
                vx[i] += 0.5 * dt * fx[i]; vy[i] += 0.5 * dt * fy[i];
                double dx = dt * vx[i], dy = dt * vy[i];
                double dr = std::hypot(dx, dy);
                if (dr > 0.04) { double sc = 0.04 / dr; dx *= sc; dy *= sc; vx[i] *= sc; vy[i] *= sc; }
                x[i] = wrap_pos(x[i] + dx); y[i] = wrap_pos(y[i] + dy);
            }
            E = eval_ef();
            double P = 0.0, vn2 = 0.0, fn2 = 0.0;
            for (int i = 0; i < N; ++i) {
                if (pinned && (*pinned)[i]) continue;
                vx[i] += 0.5 * dt * fx[i]; vy[i] += 0.5 * dt * fy[i];
                P += vx[i] * fx[i] + vy[i] * fy[i];
                vn2 += vx[i] * vx[i] + vy[i] * vy[i];
                fn2 += fx[i] * fx[i] + fy[i] * fy[i];
            }
            if (P > 0.0) {
                double cf = (fn2 > 0.0) ? alpha * std::sqrt(vn2 / fn2) : 0.0;
                for (int i = 0; i < N; ++i) {
                    if (pinned && (*pinned)[i]) continue;
                    vx[i] = (1.0 - alpha) * vx[i] + cf * fx[i];
                    vy[i] = (1.0 - alpha) * vy[i] + cf * fy[i];
                }
                if (++n_pos > 5) { dt = std::min(dt * 1.1, dt_max); alpha *= 0.99; }
            } else {
                n_pos = 0;
                std::fill(vx.begin(), vx.end(), 0.0); std::fill(vy.begin(), vy.end(), 0.0);
                dt *= 0.5; alpha = 0.1;
            }
        }
        return E;
    }

    void save_bin(std::ofstream &out, double ep, double ei) const {
        double z = 0.0;
        out.write(reinterpret_cast<const char*>(&ep), sizeof(double));
        out.write(reinterpret_cast<const char*>(&ei), sizeof(double));
        out.write(reinterpret_cast<const char*>(&z), sizeof(double));
        out.write(reinterpret_cast<const char*>(x.data()), N * sizeof(double));
        out.write(reinterpret_cast<const char*>(y.data()), N * sizeof(double));
        out.write(reinterpret_cast<const char*>(type.data()), N * sizeof(int));
    }

    bool load_bin(std::ifstream &in, double &ep, double &ei) {
        double z = 0.0;
        if (!in.read(reinterpret_cast<char*>(&ep), sizeof(double))) return false;
        in.read(reinterpret_cast<char*>(&ei), sizeof(double));
        in.read(reinterpret_cast<char*>(&z), sizeof(double));
        in.read(reinterpret_cast<char*>(x.data()), N * sizeof(double));
        in.read(reinterpret_cast<char*>(y.data()), N * sizeof(double));
        in.read(reinterpret_cast<char*>(type.data()), N * sizeof(int));
        build_cells();
        return static_cast<bool>(in);
    }
};

int main(int argc, char **argv) {
    if (argc < 2) {
        std::cerr << "Usage:\n"
                  << "  ka2d_large pt N seed n_eq n_prod sample_every prefix [T_csv]\n"
                  << "  ka2d_large slab N bin_file n_pairs T_ann wall_w seed\n"
                  << "  ka2d_large shh N T bin_file n_cfg\n";
        return 1;
    }
    std::string mode = argv[1];

    if (mode == "pt") {
        int N = std::atoi(argv[2]);
        uint64_t seed = std::strtoull(argv[3], nullptr, 10);
        int n_eq = std::atoi(argv[4]);
        int n_prod = std::atoi(argv[5]);
        int sample_every = std::atoi(argv[6]);
        std::string prefix = argv[7];
        std::vector<double> Ts = {0.35, 0.28, 0.23, 0.195, 0.168, 0.148, 0.132, 0.120};
        if (argc >= 9) {
            Ts.clear();
            std::stringstream ss(argv[8]);
            std::string tok;
            while (std::getline(ss, tok, ',')) Ts.push_back(std::stod(tok));
        }
        int R = static_cast<int>(Ts.size());
        RNG rng(seed);
        std::vector<KA2DCell> reps;
        std::vector<double> betas(R), Es(R), steps(R);
        for (int r = 0; r < R; ++r) {
            betas[r] = 1.0 / Ts[r];
            reps.emplace_back(N, 1.19);
            reps[r].init_lattice(rng);
            Es[r] = reps[r].total_energy();
            steps[r] = std::max(0.03, std::min(0.30, 0.10 * std::sqrt(Ts[r] / 0.15)));
        }
        int n_sw = std::max(1, N / 4);
        std::vector<int> da(R, 0), pt_acc(R - 1, 0), pt_att(R - 1, 0);
        for (int s = 0; s < n_eq; ++s) {
            for (int r = 0; r < R; ++r) reps[r].mc_sweep(betas[r], steps[r], n_sw, rng, Es[r], da[r]);
            if ((s + 1) % 20 == 0) {
                int p = ((s + 1) / 20) & 1;
                for (int r = p; r < R - 1; r += 2) {
                    double delta = (betas[r] - betas[r + 1]) * (Es[r] - Es[r + 1]);
                    if (delta >= 0.0 || rng.uniform() < std::exp(delta)) {
                        std::swap(reps[r], reps[r + 1]);
                        std::swap(Es[r], Es[r + 1]);
                    }
                }
            }
            if ((s + 1) % 500 == 0 && s < n_eq / 2) {
                for (int r = 0; r < R; ++r) {
                    double acc = static_cast<double>(da[r]) / (500.0 * N);
                    if (acc > 0.48) steps[r] *= 1.12;
                    else if (acc < 0.30) steps[r] = std::max(0.01, steps[r] * 0.88);
                    da[r] = 0;
                }
            }
        }
        for (int r = 0; r < R; ++r) Es[r] = reps[r].total_energy();
        std::vector<std::ofstream> bouts(R);
        for (int r = 0; r < R; ++r) {
            std::ostringstream fn;
            fn << prefix << "_T" << std::fixed << std::setprecision(4) << Ts[r] << ".bin";
            bouts[r].open(fn.str(), std::ios::binary);
        }
        std::vector<double> sE(R, 0), sE2(R, 0), sEi(R, 0), sEi2(R, 0);
        std::vector<int> cnt(R, 0), cnti(R, 0);
        int is_every = std::max(sample_every, (n_prod / (40 * sample_every)) * sample_every);
        if (is_every < sample_every) is_every = sample_every;
        for (int s = 0; s < n_prod; ++s) {
            for (int r = 0; r < R; ++r) reps[r].mc_sweep(betas[r], steps[r], n_sw, rng, Es[r], da[r]);
            if ((s + 1) % 20 == 0) {
                int p = ((s + 1) / 20) & 1;
                for (int r = p; r < R - 1; r += 2) {
                    pt_att[r]++;
                    double delta = (betas[r] - betas[r + 1]) * (Es[r] - Es[r + 1]);
                    if (delta >= 0.0 || rng.uniform() < std::exp(delta)) {
                        std::swap(reps[r], reps[r + 1]);
                        std::swap(Es[r], Es[r + 1]);
                        pt_acc[r]++;
                    }
                }
            }
            if ((s + 1) % 10 == 0) {
                for (int r = 0; r < R; ++r) { sE[r] += Es[r]; sE2[r] += Es[r] * Es[r]; cnt[r]++; }
            }
            if ((s + 1) % sample_every == 0) {
                bool do_is = (((s + 1) % is_every) == 0);
                for (int r = 0; r < R; ++r) {
                    double ei = 0.0;
                    if (do_is) {
                        KA2DCell tmp = reps[r];
                        ei = tmp.minimize_fire(nullptr, 2500, 1e-8);
                        sEi[r] += ei; sEi2[r] += ei * ei; cnti[r]++;
                    }
                    reps[r].save_bin(bouts[r], Es[r], ei);
                }
            }
        }
        std::ofstream sout(prefix + "_summary.dat");
        sout << std::setprecision(8) << "# N=" << N << " L=" << reps[0].L << "\n";
        sout << "# T beta e_pot c_v e_inh var_e_inh pt_acc\n";
        for (int r = 0; r < R; ++r) {
            double mE = sE[r] / cnt[r];
            double vE = std::max(0.0, sE2[r] / cnt[r] - mE * mE);
            double mEi = cnti[r] ? sEi[r] / cnti[r] : 0.0;
            double vEi = cnti[r] ? std::max(0.0, sEi2[r] / cnti[r] - mEi * mEi) : 0.0;
            double pta = (r < R - 1 && pt_att[r]) ? static_cast<double>(pt_acc[r]) / pt_att[r] : 0.0;
            sout << Ts[r] << " " << betas[r] << " " << mE / N << " " << vE / (N * Ts[r] * Ts[r])
                 << " " << mEi / N << " " << vEi / N << " " << pta << "\n";
        }
        return 0;
    }

    if (mode == "slab") {
        // Direct T->0 pinned-wall amorphous-amorphous interface energy gamma_E(L) for large N!
        int N = std::atoi(argv[2]);
        std::string bin_f = argv[3];
        int n_pairs = std::atoi(argv[4]);
        double T_ann = std::atof(argv[5]);
        double wall_w = std::atof(argv[6]);
        uint64_t seed = std::strtoull(argv[7], nullptr, 10);
        std::ifstream fin(bin_f, std::ios::binary);
        std::vector<KA2DCell> cfgs;
        while (true) {
            KA2DCell c(N, 1.19);
            double ep, ei;
            if (!c.load_bin(fin, ep, ei)) break;
            cfgs.push_back(std::move(c));
        }
        if (cfgs.empty()) { std::cerr << "No configs!\n"; return 1; }
        int stride = std::max(1, static_cast<int>(cfgs.size()) / n_pairs);
        RNG rng(seed);
        double sg_raw = 0, sg_raw2 = 0, sg_int = 0, sg_int2 = 0, sg_ctrl = 0, sg_ctrl2 = 0;
        double sstr = 0, sstr2 = 0, sq = 0;
        int nv = 0;
        for (int p = 0; p < static_cast<int>(cfgs.size()) && nv < n_pairs; p += stride) {
            KA2DCell A = cfgs[p];
            double E_AA = A.minimize_fire(nullptr, 3500, 1e-9);
            std::vector<uint8_t> pin(N, 0);
            int n_mob = 0;
            for (int i = 0; i < N; ++i) { if (A.x[i] < wall_w) pin[i] = 1; else n_mob++; }
            KA2DCell B = A;
            double E_cur = E_AA;
            int da = 0;
            // Heat mobile bulk to T=3.0 (completely destroys state A!), then anneal down to T_ann!
            std::vector<std::pair<double, int>> sched = {
                {3.0, 200}, {1.2, 200}, {0.55, 300}, {0.32, 400}, {0.22, 600}, {0.16, 800}, {T_ann, 1200}
            };
            for (auto [Ta, sw] : sched) {
                double beta = 1.0 / Ta;
                double st = std::min(0.25, 0.12 * std::sqrt(Ta / 0.15));
                for (int s = 0; s < sw; ++s)
                    B.mc_sweep(beta, st, std::max(1, n_mob / 4), rng, E_cur, da, &pin, wall_w);
            }
            double E_AB_pin = B.minimize_fire(&pin, 3500, 1e-9);
            KA2DCell B_free = B;
            double E_B_free = B_free.minimize_fire(nullptr, 3500, 1e-9);

            // Bulk-matched control C: run the IDENTICAL annealing schedule on the UNPINNED box!
            KA2DCell C = A;
            double Ec_cur = E_AA;
            int dac = 0;
            for (auto [Ta, sw] : sched) {
                double beta = 1.0 / Ta;
                double st = std::min(0.25, 0.12 * std::sqrt(Ta / 0.15));
                for (int s = 0; s < sw; ++s)
                    C.mc_sweep(beta, st, std::max(1, N / 4), rng, Ec_cur, dac, nullptr, 0.0);
            }
            double E_ctrl = C.minimize_fire(nullptr, 3500, 1e-9);

            // Spatial interior energy decomposition: interior bulk strip x in [wall_w + 2.5, L - 2.5]
            // strictly beyond r_cut = 2.5 from BOTH interfaces!
            double x_lo = wall_w + 2.5, x_hi = A.L - 2.5;
            double eA_int = 0.0, eB_int = 0.0;
            int nA_int = 0, nB_int = 0;
            if (x_hi > x_lo) {
                for (int i = 0; i < N; ++i) {
                    if (A.x[i] >= x_lo && A.x[i] <= x_hi) {
                        eA_int += 0.5 * A.particle_e(i, A.x[i], A.y[i], A.type[i]);
                        nA_int++;
                    }
                    if (B.x[i] >= x_lo && B.x[i] <= x_hi) {
                        eB_int += 0.5 * B.particle_e(i, B.x[i], B.y[i], B.type[i]);
                        nB_int++;
                    }
                }
            }
            double mean_eA_int = nA_int ? (eA_int / nA_int) : (E_AA / N);
            double mean_eB_int = nB_int ? (eB_int / nB_int) : (E_B_free / N);

            // Measure overlap of mobile region with A
            double qm = 0.0, a2 = 0.22 * 0.22;
            for (int i = 0; i < N; ++i) {
                if (pin[i]) continue;
                double best_d2 = 1e9;
                for (int j = 0; j < N; ++j) {
                    if (A.type[j] != B.type[i]) continue;
                    double dx = A.wrap(B.x[i] - A.x[j]), dy = A.wrap(B.y[i] - A.y[j]);
                    double d2 = dx * dx + dy * dy;
                    if (d2 < best_d2) best_d2 = d2;
                }
                qm += std::exp(-best_d2 / a2);
            }
            qm /= std::max(1, n_mob);
            if (qm < 0.40) {
                double g_raw = (E_AB_pin - E_AA) / (2.0 * A.L);
                // 1) Spatial interior-subtracted interface energy (cancels bulk equilibration depth!)
                double g_int = ((E_AB_pin - E_AA) - n_mob * (mean_eB_int - mean_eA_int)) / (2.0 * A.L);
                // 2) Bulk-matched control excess energy: E_AB_pin - (n_pin/N * E_AA + n_mob/N * E_ctrl)
                double frac_mob = static_cast<double>(n_mob) / N;
                double E_ref_ctrl = (1.0 - frac_mob) * E_AA + frac_mob * E_ctrl;
                double g_ctrl = (E_AB_pin - E_ref_ctrl) / (2.0 * A.L);
                // 3) Strict pinning-strain lower bound: E_AB_pin - E_B_free
                double g_st = (E_AB_pin - E_B_free) / (2.0 * A.L);

                sg_raw += g_raw; sg_raw2 += g_raw * g_raw;
                sg_int += g_int; sg_int2 += g_int * g_int;
                sg_ctrl += g_ctrl; sg_ctrl2 += g_ctrl * g_ctrl;
                sstr += g_st; sstr2 += g_st * g_st;
                sq += qm;
                nv++;
            }
        }
        auto m_err = [&](double s, double s2) -> std::pair<double, double> {
            if (!nv) return {0.0, 0.0};
            double m = s / nv;
            return {m, std::sqrt(std::max(0.0, s2 / nv - m * m) / nv)};
        };
        auto [mr, er] = m_err(sg_raw, sg_raw2);
        auto [mi, ei] = m_err(sg_int, sg_int2);
        auto [mc, ec] = m_err(sg_ctrl, sg_ctrl2);
        auto [ms, es] = m_err(sstr, sstr2);
        std::cout << std::setprecision(6)
                  << "SLAB_MATCHED N=" << N << " L=" << cfgs[0].L << " wall_w=" << wall_w
                  << " T_ann=" << T_ann << " n_valid=" << nv
                  << " gamma_int=" << mi << " err_int=" << ei
                  << " gamma_ctrl=" << mc << " err_ctrl=" << ec
                  << " gamma_strain=" << ms << " err_strain=" << es
                  << " gamma_raw=" << mr << " q_mob=" << (nv ? sq / nv : 0.0) << "\n";
        return 0;
    }

    if (mode == "shh") {
        // Compute k-dependent structure factor S_ee(k) of inherent-state local energy density
        // (both raw species-subtracted AND projected orthogonal to local density fluctuations rho_a(k)!)
        // THIS TESTS DIRECTLY WHETHER LOCAL INHERENT-ENERGY RANDOM FIELDS AT k->0 ARE FINITE OR VANISH!
        int N = std::atoi(argv[2]);
        double T = std::atof(argv[3]);
        std::string bin_f = argv[4];
        int n_cfg = std::atoi(argv[5]);
        double beta = 1.0 / T;
        std::ifstream fin(bin_f, std::ios::binary);
        std::vector<KA2DCell> cfgs;
        while (true) {
            KA2DCell c(N, 1.19);
            double ep, ei;
            if (!c.load_bin(fin, ep, ei)) break;
            cfgs.push_back(std::move(c));
        }
        int stride = std::max(1, static_cast<int>(cfgs.size()) / n_cfg);
        std::vector<KA2DCell> sel;
        for (int i = 0; i < static_cast<int>(cfgs.size()) && static_cast<int>(sel.size()) < n_cfg; i += stride) {
            KA2DCell tmp = cfgs[i];
            tmp.minimize_fire(nullptr, 2500, 1e-8);
            sel.push_back(std::move(tmp));
        }
        int M = static_cast<int>(sel.size());
        double L = sel[0].L;
        // Mean local inherent energy per species
        double mu[3] = {0, 0, 0};
        int tc[3] = {0, 0, 0};
        std::vector<std::vector<double>> eloc(M, std::vector<double>(N, 0.0));
        for (int m = 0; m < M; ++m) {
            for (int i = 0; i < N; ++i) {
                eloc[m][i] = 0.5 * sel[m].particle_e(i, sel[m].x[i], sel[m].y[i], sel[m].type[i]);
                mu[sel[m].type[i]] += eloc[m][i];
                tc[sel[m].type[i]]++;
            }
        }
        for (int t = 0; t < 3; ++t) mu[t] /= tc[t];
        // Also measure total inherent energy variance Var(E_inh)/(N*T^2)
        double mEt = 0, mEt2 = 0;
        for (int m = 0; m < M; ++m) {
            double et = std::accumulate(eloc[m].begin(), eloc[m].end(), 0.0);
            mEt += et; mEt2 += et * et;
        }
        mEt /= M;
        double var_global = std::max(0.0, mEt2 / M - mEt * mEt) / N;

        // Compute S_ee(k) = (1/N) <|sum_i (e_i - mu_{t_i}) exp(i k.r_i)|^2>
        // AND density-projected S_ee^perp(k) removing linear coupling to sum_i exp(i k.r_i) for each species!
        std::cout << std::setprecision(6) << "# SHH N=" << N << " L=" << L << " T=" << T
                  << " M=" << M << " beta2_var_Einh_global=" << beta * beta * var_global << "\n";
        std::cout << "# k_mag S_ee_raw beta2_S_ee_raw S_ee_proj beta2_S_ee_proj S_rho_tot\n";
        double dk = 2.0 * M_PI / L;
        std::vector<std::pair<int, int>> kvecs = {{1,0},{0,1},{1,1},{2,0},{0,2},{2,1},{1,2},{3,0},{0,3},{2,2},{4,0},{0,4},{5,0},{0,5},{6,0},{0,6}};
        // Group by |k| shells
        std::vector<double> shell_k = {1.0, 1.42, 2.0, 2.24, 3.0, 4.0, 5.0, 6.0};
        for (double sk : shell_k) {
            double s_raw = 0, s_rho = 0;
            // Collect complex Fourier modes across configs & k-vectors in shell to do exact linear regression projection!
            std::vector<double> Re_e, Im_e;
            std::vector<std::array<double, 6>> X_rho; // Re/Im of rho_0, rho_1, rho_2
            int cnt = 0;
            double kmag_avg = 0.0;
            for (auto [nx, ny] : kvecs) {
                double kn = std::hypot(nx, ny);
                if (std::fabs(kn - sk) > 0.15) continue;
                double kx = nx * dk, ky = ny * dk;
                kmag_avg += kn * dk;
                for (int m = 0; m < M; ++m) {
                    double re_e = 0, im_e = 0;
                    double re_r[3] = {0,0,0}, im_r[3] = {0,0,0};
                    for (int i = 0; i < N; ++i) {
                        double ph = kx * sel[m].x[i] + ky * sel[m].y[i];
                        double cs = std::cos(ph), sn = std::sin(ph);
                        double de = eloc[m][i] - mu[sel[m].type[i]];
                        re_e += de * cs; im_e += de * sn;
                        re_r[sel[m].type[i]] += cs; im_r[sel[m].type[i]] += sn;
                    }
                    double invsN = 1.0 / std::sqrt(static_cast<double>(N));
                    re_e *= invsN; im_e *= invsN;
                    s_raw += re_e * re_e + im_e * im_e;
                    double rt_re = (re_r[0] + re_r[1] + re_r[2]) * invsN;
                    double rt_im = (im_r[0] + im_r[1] + im_r[2]) * invsN;
                    s_rho += rt_re * rt_re + rt_im * rt_im;
                    Re_e.push_back(re_e); Im_e.push_back(im_e);
                    X_rho.push_back({re_r[0]*invsN, re_r[1]*invsN, re_r[2]*invsN,
                                     im_r[0]*invsN, im_r[1]*invsN, im_r[2]*invsN});
                    cnt++;
                }
            }
            if (cnt == 0) continue;
            // Exact projection of e_k orthogonal to (rho_0(k), rho_1(k), rho_2(k)) via 3x3 normal equations!
            // By rotational/translational symmetry, real and imaginary parts share the same real 3x3 Gram matrix!
            double G[3][3] = {{0}}, rhs[3] = {0};
            for (int c = 0; c < cnt; ++c) {
                for (int a = 0; a < 3; ++a) {
                    rhs[a] += X_rho[c][a] * Re_e[c] + X_rho[c][a + 3] * Im_e[c];
                    for (int b = 0; b < 3; ++b)
                        G[a][b] += X_rho[c][a] * X_rho[c][b] + X_rho[c][a + 3] * X_rho[c][b + 3];
                }
            }
            // Solve 3x3 linear system G * beta_coef = rhs via Gaussian elimination
            double A[3][4];
            for (int a = 0; a < 3; ++a) {
                for (int b = 0; b < 3; ++b) A[a][b] = G[a][b] + (a == b ? 1e-12 : 0.0);
                A[a][3] = rhs[a];
            }
            for (int col = 0; col < 3; ++col) {
                double piv = A[col][col];
                for (int j = col; j < 4; ++j) A[col][j] /= piv;
                for (int r = 0; r < 3; ++r) if (r != col) {
                    double f = A[r][col];
                    for (int j = col; j < 4; ++j) A[r][j] -= f * A[col][j];
                }
            }
            double coef[3] = {A[0][3], A[1][3], A[2][3]};
            double s_proj = 0.0;
            for (int c = 0; c < cnt; ++c) {
                double er = Re_e[c] - (coef[0]*X_rho[c][0] + coef[1]*X_rho[c][1] + coef[2]*X_rho[c][2]);
                double ei = Im_e[c] - (coef[0]*X_rho[c][3] + coef[1]*X_rho[c][4] + coef[2]*X_rho[c][5]);
                s_proj += er * er + ei * ei;
            }
            double n_kv = static_cast<double>(cnt) / M;
            std::cout << (kmag_avg / n_kv) << " " << (s_raw / cnt) << " " << (beta * beta * s_raw / cnt)
                      << " " << (s_proj / cnt) << " " << (beta * beta * s_proj / cnt)
                      << " " << (s_rho / cnt) << "\n";
        }
        return 0;
    }

    return 0;
}
