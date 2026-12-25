// Production 3D Coulomb-frustrated Ising (q=2) & clock (q>=3) Monte Carlo
// Exact M=0 global pair swap (dyn=swap) or single-spin Metropolis (dyn=single).
// Potential: pot=lap (inverse lattice Laplacian 4*pi/khat^2) or pot=ewald (3D Ewald Coulomb).
//
// Compile: g++ -O3 -march=native -std=c++17 coulomb_mc.cpp -o coulomb_mc
// Usage:   ./coulomb_mc q L Q T eq_sw prod_sw nblocks seed pot dyn out.json
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

struct RNG {
    uint64_t s;
    explicit RNG(uint64_t seed) : s(seed ? seed : 0x9e3779b97f4a7c15ULL) {}
    inline uint64_t next() {
        uint64_t x = s;
        x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
        s = x;
        return x * 2685821657736338717ULL;
    }
    inline double uniform() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    inline int randint(int n) { return (int)((next() >> 16) % (uint64_t)n); }
};

static std::vector<double> build_W_lap(int L, double J, double Q) {
    int N = L * L * L;
    std::vector<double> W(N, 0.0);
    if (Q > 0.0) {
        const double twopiL = 2.0 * M_PI / L;
        std::vector<double> cs(L);
        for (int i = 0; i < L; ++i) cs[i] = std::cos(twopiL * i);
        std::vector<double> vk(N, 0.0);
        for (int x = 0; x < L; ++x)
            for (int y = 0; y < L; ++y)
                for (int z = 0; z < L; ++z) {
                    if (x == 0 && y == 0 && z == 0) continue;
                    double k2 = 2.0 * ((1.0 - cs[x]) + (1.0 - cs[y]) + (1.0 - cs[z]));
                    vk[(x * L + y) * L + z] = 4.0 * M_PI / k2;
                }
        std::vector<double> ctab(L * L);
        for (int d = 0; d < L; ++d)
            for (int k = 0; k < L; ++k)
                ctab[d * L + k] = std::cos(twopiL * d * k);
        std::vector<double> t1(N, 0.0), t2(N, 0.0);
        for (int x = 0; x < L; ++x)
            for (int y = 0; y < L; ++y)
                for (int dz = 0; dz < L; ++dz) {
                    double sum = 0.0;
                    const double* cr = &ctab[dz * L];
                    const double* vr = &vk[(x * L + y) * L];
                    for (int kz = 0; kz < L; ++kz) sum += vr[kz] * cr[kz];
                    t1[(x * L + y) * L + dz] = sum;
                }
        for (int x = 0; x < L; ++x)
            for (int dy = 0; dy < L; ++dy)
                for (int dz = 0; dz < L; ++dz) {
                    double sum = 0.0;
                    const double* cr = &ctab[dy * L];
                    for (int ky = 0; ky < L; ++ky) sum += t1[(x * L + ky) * L + dz] * cr[ky];
                    t2[(x * L + dy) * L + dz] = sum;
                }
        double invN = Q / (double)N;
        for (int dx = 0; dx < L; ++dx)
            for (int dy = 0; dy < L; ++dy)
                for (int dz = 0; dz < L; ++dz) {
                    double sum = 0.0;
                    const double* cr = &ctab[dx * L];
                    for (int kx = 0; kx < L; ++kx) sum += t2[(kx * L + dy) * L + dz] * cr[kx];
                    W[(dx * L + dy) * L + dz] = sum * invN;
                }
    }
    double v0 = W[0];
    for (int i = 0; i < N; ++i) W[i] -= v0;
    W[0] = 0.0;
    auto idx = [L](int x, int y, int z) { return (x * L + y) * L + z; };
    W[idx(1, 0, 0)] -= J; W[idx(L - 1, 0, 0)] -= J;
    W[idx(0, 1, 0)] -= J; W[idx(0, L - 1, 0)] -= J;
    W[idx(0, 0, 1)] -= J; W[idx(0, 0, L - 1)] -= J;
    return W;
}

static std::vector<double> build_W_ewald(int L, double J, double Q) {
    int N = L * L * L;
    std::vector<double> W(N, 0.0);
    if (Q > 0.0) {
        double alpha = 5.6 / (double)L;
        double inv4a2 = 1.0 / (4.0 * alpha * alpha);
        double invV = 1.0 / (double)N;
        int kmax = 7;
        struct KMode { int mx, my, mz; double w; };
        std::vector<KMode> kmodes;
        double twopiL = 2.0 * M_PI / L;
        for (int mx = -kmax; mx <= kmax; ++mx)
            for (int my = -kmax; my <= kmax; ++my)
                for (int mz = -kmax; mz <= kmax; ++mz) {
                    if (mx == 0 && my == 0 && mz == 0) continue;
                    int m2 = mx * mx + my * my + mz * mz;
                    if (m2 > kmax * kmax) continue;
                    double k2 = twopiL * twopiL * m2;
                    double w = 4.0 * M_PI * invV * std::exp(-k2 * inv4a2) / k2;
                    if (w > 1e-14) kmodes.push_back({mx, my, mz, w});
                }
        std::vector<double> ctab(L * (2 * kmax + 1));
        for (int d = 0; d < L; ++d)
            for (int m = -kmax; m <= kmax; ++m)
                ctab[d * (2 * kmax + 1) + (m + kmax)] = std::cos(twopiL * m * d);
        auto getcos = [&](int d, int m) { return ctab[d * (2 * kmax + 1) + (m + kmax)]; };
        int H = L / 2;
        for (int dx = 0; dx <= H; ++dx)
            for (int dy = dx; dy <= H; ++dy)
                for (int dz = dy; dz <= H; ++dz) {
                    double vreal = 0.0;
                    for (int nx = -2; nx <= 2; ++nx)
                        for (int ny = -2; ny <= 2; ++ny)
                            for (int nz = -2; nz <= 2; ++nz) {
                                double rx = dx + nx * L, ry = dy + ny * L, rz = dz + nz * L;
                                double r = std::sqrt(rx * rx + ry * ry + rz * rz);
                                if (r > 1e-12) vreal += std::erfc(alpha * r) / r;
                            }
                    double vrec = 0.0;
                    for (const auto& km : kmodes)
                        vrec += km.w * getcos(dx, km.mx) * getcos(dy, km.my) * getcos(dz, km.mz);
                    double v = Q * (vreal + vrec);
                    int perms[6][3] = {{dx,dy,dz},{dx,dz,dy},{dy,dx,dz},{dy,dz,dx},{dz,dx,dy},{dz,dy,dx}};
                    for (int p = 0; p < 6; ++p) {
                        int a = perms[p][0], b = perms[p][1], c = perms[p][2];
                        int ax[2] = {a, (L - a) % L};
                        int by[2] = {b, (L - b) % L};
                        int cz[2] = {c, (L - c) % L};
                        for (int i = 0; i < 2; ++i)
                            for (int j = 0; j < 2; ++j)
                                for (int k = 0; k < 2; ++k)
                                    W[(ax[i] * L + by[j]) * L + cz[k]] = v;
                    }
                }
    }
    double v0 = W[0];
    for (int i = 0; i < N; ++i) W[i] -= v0;
    W[0] = 0.0;
    auto idx = [L](int x, int y, int z) { return (x * L + y) * L + z; };
    W[idx(1, 0, 0)] -= J; W[idx(L - 1, 0, 0)] -= J;
    W[idx(0, 1, 0)] -= J; W[idx(0, L - 1, 0)] -= J;
    W[idx(0, 0, 1)] -= J; W[idx(0, 0, L - 1)] -= J;
    return W;
}

static void compute_Fk_3d(int L, const std::vector<double>& F,
                          const std::vector<double>& ctab, const std::vector<double>& stab,
                          std::vector<double>& Re, std::vector<double>& Im) {
    int N = L * L * L;
    Re.assign(N, 0.0); Im.assign(N, 0.0);
    std::vector<double> r1(N, 0), i1(N, 0), r2(N, 0), i2(N, 0);
    for (int x = 0; x < L; ++x)
        for (int y = 0; y < L; ++y) {
            const double* fp = &F[(x * L + y) * L];
            for (int kz = 0; kz < L; ++kz) {
                const double* cr = &ctab[kz * L]; const double* sr = &stab[kz * L];
                double re = 0, im = 0;
                for (int z = 0; z < L; ++z) { re += fp[z] * cr[z]; im -= fp[z] * sr[z]; }
                r1[(x * L + y) * L + kz] = re; i1[(x * L + y) * L + kz] = im;
            }
        }
    for (int x = 0; x < L; ++x)
        for (int ky = 0; ky < L; ++ky) {
            const double* cr = &ctab[ky * L]; const double* sr = &stab[ky * L];
            for (int kz = 0; kz < L; ++kz) {
                double re = 0, im = 0;
                for (int y = 0; y < L; ++y) {
                    double a = r1[(x * L + y) * L + kz], b = i1[(x * L + y) * L + kz];
                    re += a * cr[y] + b * sr[y]; im += b * cr[y] - a * sr[y];
                }
                r2[(x * L + ky) * L + kz] = re; i2[(x * L + ky) * L + kz] = im;
            }
        }
    for (int kx = 0; kx < L; ++kx) {
        const double* cr = &ctab[kx * L]; const double* sr = &stab[kx * L];
        for (int ky = 0; ky < L; ++ky)
            for (int kz = 0; kz < L; ++kz) {
                double re = 0, im = 0;
                for (int x = 0; x < L; ++x) {
                    double a = r2[(x * L + ky) * L + kz], b = i2[(x * L + ky) * L + kz];
                    re += a * cr[x] + b * sr[x]; im += b * cr[x] - a * sr[x];
                }
                Re[(kx * L + ky) * L + kz] = re;
                Im[(kx * L + ky) * L + kz] = im;
            }
    }
}

int main(int argc, char** argv) {
    if (argc < 12) {
        fprintf(stderr, "Usage: %s q L Q T eq_sw prod_sw nblocks seed pot(lap|ewald) dyn(swap|single) out.json\n", argv[0]);
        return 1;
    }
    int q = atoi(argv[1]);
    int L = atoi(argv[2]);
    double Q = atof(argv[3]);
    double T = atof(argv[4]);
    int eq_sw = atoi(argv[5]);
    int prod_sw = atoi(argv[6]);
    int nblocks = atoi(argv[7]);
    uint64_t seed = strtoull(argv[8], nullptr, 10);
    std::string pot = argv[9];
    std::string dyn = argv[10];
    std::string outpath = argv[11];

    bool is_vec = (q > 2);
    bool use_swap = (dyn == "swap");
    int N = L * L * L;
    if (use_swap && (N % q != 0)) {
        fprintf(stderr, "ERROR: for swap with q=%d, N=L^3=%d must be divisible by q\n", q, N);
        return 1;
    }
    double J = 1.0, beta = 1.0 / T;
    std::vector<double> W = (pot == "ewald") ? build_W_ewald(L, J, Q) : build_W_lap(L, J, Q);

    std::vector<int> sx(N), sy(N), sz(N);
    for (int x = 0; x < L; ++x)
        for (int y = 0; y < L; ++y)
            for (int z = 0; z < L; ++z) {
                int i = (x * L + y) * L + z;
                sx[i] = x; sy[i] = y; sz[i] = z;
            }

    std::vector<double> ux(q), uy(q);
    if (q == 2) { ux[0] = -1.0; uy[0] = 0.0; ux[1] = 1.0; uy[1] = 0.0; }
    else { for (int a = 0; a < q; ++a) { ux[a] = std::cos(2.0 * M_PI * a / q); uy[a] = std::sin(2.0 * M_PI * a / q); } }

    std::vector<double> ctab(L * L), stab(L * L);
    double twopiL = 2.0 * M_PI / L;
    for (int k = 0; k < L; ++k)
        for (int r = 0; r < L; ++r) { ctab[k * L + r] = std::cos(twopiL * k * r); stab[k * L + r] = std::sin(twopiL * k * r); }

    // Find theoretical minimum wavevector of W(k)
    int kxm = 1, kym = 0, kzm = 0;
    if (Q > 0.0) {
        double emin = 1e9;
        for (int kx = 0; kx < L; ++kx)
            for (int ky = 0; ky < L; ++ky)
                for (int kz = 0; kz < L; ++kz) {
                    if (kx == 0 && ky == 0 && kz == 0) continue;
                    double k2 = 2.0 * ((1.0 - std::cos(twopiL * kx)) + (1.0 - std::cos(twopiL * ky)) + (1.0 - std::cos(twopiL * kz)));
                    double eps = J * k2 + 4.0 * M_PI * Q / k2;
                    if (eps < emin) { emin = eps; kxm = kx; kym = ky; kzm = kz; }
                }
    }
    struct TrackK { int kx, ky, kz; };
    auto sym_modes = [&](int ax, int ay, int az) {
        std::vector<TrackK> ms;
        int p[6][3] = {{ax,ay,az},{ax,az,ay},{ay,ax,az},{ay,az,ax},{az,ax,ay},{az,ay,ax}};
        for (int i = 0; i < 6; ++i) {
            int a = p[i][0], b = p[i][1], c = p[i][2];
            int sa[2] = {a, (L - a) % L}, sb[2] = {b, (L - b) % L}, sc[2] = {c, (L - c) % L};
            for (int u = 0; u < 2; ++u)
                for (int v = 0; v < 2; ++v)
                    for (int w = 0; w < 2; ++w) {
                        TrackK tk{sa[u], sb[v], sc[w]};
                        bool dup = false;
                        for (auto& e : ms) if (e.kx == tk.kx && e.ky == tk.ky && e.kz == tk.kz) dup = true;
                        if (!dup) ms.push_back(tk);
                    }
        }
        return ms;
    };
    std::vector<std::vector<TrackK>> track_shells;
    track_shells.push_back(sym_modes(1, 0, 0));
    track_shells.push_back(sym_modes(kxm, kym, kzm));
    track_shells.push_back(sym_modes(L / 4, L / 4, 0));
    track_shells.push_back(sym_modes(L / 2, 0, 0));
    std::vector<TrackK> all_tk;
    std::vector<int> tk_shell;
    for (int sh = 0; sh < (int)track_shells.size(); ++sh) {
        int lim = std::min((int)track_shells[sh].size(), 12);
        for (int m = 0; m < lim; ++m) { all_tk.push_back(track_shells[sh][m]); tk_shell.push_back(sh); }
    }
    int n_tk = (int)all_tk.size(), n_sh = (int)track_shells.size();

    // Radial |k| binning for S(k) spectrum (24 bins from 0 to pi*sqrt(3))
    const int nkbins = 24;
    const double k_max_bz = M_PI * std::sqrt(3.0);
    auto dk = [L](int k) { return (k <= L / 2) ? k : (L - k); };

    // Lags: logarithmic spacing from 1 up to prod_sw / 2
    int max_lag = std::max(1, prod_sw / 2);
    std::vector<int> lags;
    for (int l = 1; l <= max_lag; ) {
        lags.push_back(l);
        int nl = (int)std::ceil(l * 1.25);
        l = (nl > l) ? nl : l + 1;
    }
    int nlag = (int)lags.size();
    int nrb = L / 2 + 1;

    RNG rng(seed);
    std::vector<int8_t> S(N);
    std::vector<double> hx(N), hy(N);
    std::vector<std::vector<int>> state_list(q);
    std::vector<int> where(N);

    auto getW = [&](int i, int j) -> double {
        int dx = sx[j] - sx[i]; if (dx < 0) dx += L;
        int dy = sy[j] - sy[i]; if (dy < 0) dy += L;
        int dz = sz[j] - sz[i]; if (dz < 0) dz += L;
        return W[(dx * L + dy) * L + dz];
    };

    auto init_state = [&]() {
        if (use_swap) {
            int per = N / q;
            for (int i = 0; i < N; ++i) S[i] = (int8_t)(i / per);
        } else {
            for (int i = 0; i < N; ++i) S[i] = (int8_t)rng.randint(q);
        }
        for (int i = N - 1; i > 0; --i) std::swap(S[i], S[rng.randint(i + 1)]);
        for (int a = 0; a < q; ++a) state_list[a].clear();
        for (int i = 0; i < N; ++i) { where[i] = (int)state_list[S[i]].size(); state_list[S[i]].push_back(i); }
    };

    auto add_field = [&](int site, double dx_s, double dy_s) {
        int xa = sx[site], ya = sy[site], za = sz[site];
        if (Q == 0.0) {
            int xp = (xa + 1 == L ? 0 : xa + 1), xm = (xa == 0 ? L - 1 : xa - 1);
            int yp = (ya + 1 == L ? 0 : ya + 1), ym = (ya == 0 ? L - 1 : ya - 1);
            int zp = (za + 1 == L ? 0 : za + 1), zm = (za == 0 ? L - 1 : za - 1);
            int nbs[6] = {(xp*L+ya)*L+za, (xm*L+ya)*L+za, (xa*L+yp)*L+za, (xa*L+ym)*L+za, (xa*L+ya)*L+zp, (xa*L+ya)*L+zm};
            for (int m = 0; m < 6; ++m) { hx[nbs[m]] -= J * dx_s; if (is_vec) hy[nbs[m]] -= J * dy_s; }
            return;
        }
        for (int x = 0; x < L; ++x) {
            int ddx = x - xa; if (ddx < 0) ddx += L;
            int wx = ddx * L * L;
            for (int y = 0; y < L; ++y) {
                int ddy = y - ya; if (ddy < 0) ddy += L;
                const double* wrow = &W[wx + ddy * L];
                int base = (x * L + y) * L;
                double* hxp = &hx[base];
                const double* wr1 = wrow + (L - za);
                const double* wr2 = wrow - za;
                if (!is_vec) {
                    for (int z = 0; z < za; ++z) hxp[z] += wr1[z] * dx_s;
                    for (int z = za; z < L; ++z) hxp[z] += wr2[z] * dx_s;
                } else {
                    double* hyp = &hy[base];
                    for (int z = 0; z < za; ++z) { double wv = wr1[z]; hxp[z] += wv * dx_s; hyp[z] += wv * dy_s; }
                    for (int z = za; z < L; ++z) { double wv = wr2[z]; hxp[z] += wv * dx_s; hyp[z] += wv * dy_s; }
                }
            }
        }
    };

    auto add_field_pair = [&](int a, double dxa, double dya, int b, double dxb, double dyb) {
        if (Q == 0.0) { add_field(a, dxa, dya); add_field(b, dxb, dyb); return; }
        int xa = sx[a], ya = sy[a], za = sz[a], xb = sx[b], yb = sy[b], zb = sz[b];
        for (int x = 0; x < L; ++x) {
            int dxa_ = x - xa; if (dxa_ < 0) dxa_ += L;
            int dxb_ = x - xb; if (dxb_ < 0) dxb_ += L;
            int wxa = dxa_ * L * L, wxb = dxb_ * L * L;
            for (int y = 0; y < L; ++y) {
                int dya_ = y - ya; if (dya_ < 0) dya_ += L;
                int dyb_ = y - yb; if (dyb_ < 0) dyb_ += L;
                const double* wra = &W[wxa + dya_ * L];
                const double* wrb = &W[wxb + dyb_ * L];
                int base = (x * L + y) * L;
                double* hxp = &hx[base];
                int z1 = std::min(za, zb), z2 = std::max(za, zb);
                const double* wa1 = wra + (L - za); const double* wb1 = wrb + (L - zb);
                const double* wa2 = (za <= zb) ? (wra - za) : wa1;
                const double* wb2 = (zb <= za) ? (wrb - zb) : wb1;
                const double* wa3 = wra - za; const double* wb3 = wrb - zb;
                if (!is_vec) {
                    for (int z = 0; z < z1; ++z) hxp[z] += wa1[z] * dxa + wb1[z] * dxb;
                    for (int z = z1; z < z2; ++z) hxp[z] += wa2[z] * dxa + wb2[z] * dxb;
                    for (int z = z2; z < L; ++z) hxp[z] += wa3[z] * dxa + wb3[z] * dxb;
                } else {
                    double* hyp = &hy[base];
                    for (int z = 0; z < z1; ++z) { double va = wa1[z], vb = wb1[z]; hxp[z] += va * dxa + vb * dxb; hyp[z] += va * dya + vb * dyb; }
                    for (int z = z1; z < z2; ++z) { double va = wa2[z], vb = wb2[z]; hxp[z] += va * dxa + vb * dxb; hyp[z] += va * dya + vb * dyb; }
                    for (int z = z2; z < L; ++z) { double va = wa3[z], vb = wb3[z]; hxp[z] += va * dxa + vb * dxb; hyp[z] += va * dya + vb * dyb; }
                }
            }
        }
    };

    auto recompute_h = [&]() -> double {
        hx.assign(N, 0.0); hy.assign(N, 0.0);
        double E = 0.0;
        if (Q == 0.0) {
            for (int x = 0; x < L; ++x)
                for (int y = 0; y < L; ++y)
                    for (int z = 0; z < L; ++z) {
                        int i = (x * L + y) * L + z;
                        int nbs[6] = {
                            (((x+1)%L)*L+y)*L+z, (((x+L-1)%L)*L+y)*L+z,
                            (x*L+((y+1)%L))*L+z, (x*L+((y+L-1)%L))*L+z,
                            (x*L+y)*L+((z+1)%L), (x*L+y)*L+((z+L-1)%L)
                        };
                        double a = 0, b = 0;
                        for (int m = 0; m < 6; ++m) { a -= J * ux[S[nbs[m]]]; if (is_vec) b -= J * uy[S[nbs[m]]]; }
                        hx[i] = a; hy[i] = b;
                        E += ux[S[i]] * a + (is_vec ? uy[S[i]] * b : 0.0);
                    }
            return 0.5 * E;
        }
        for (int i = 0; i < N; ++i) {
            int xa = sx[i], ya = sy[i], za = sz[i];
            double a = 0, b = 0;
            for (int x = 0; x < L; ++x) {
                int ddx = x - xa; if (ddx < 0) ddx += L;
                int wx = ddx * L * L;
                for (int y = 0; y < L; ++y) {
                    int ddy = y - ya; if (ddy < 0) ddy += L;
                    const double* wrow = &W[wx + ddy * L];
                    int base = (x * L + y) * L;
                    const double* wr1 = wrow + (L - za);
                    for (int z = 0; z < za; ++z) { int sj = S[base + z]; a += wr1[z] * ux[sj]; if (is_vec) b += wr1[z] * uy[sj]; }
                    const double* wr2 = wrow - za;
                    for (int z = za; z < L; ++z) { int sj = S[base + z]; a += wr2[z] * ux[sj]; if (is_vec) b += wr2[z] * uy[sj]; }
                }
            }
            hx[i] = a; hy[i] = b;
            E += ux[S[i]] * a + (is_vec ? uy[S[i]] * b : 0.0);
        }
        return 0.5 * E;
    };

    auto sweep = [&](double& E, int& nacc, int& natt, std::vector<uint8_t>* fl) {
        if (use_swap) {
            int attempts = N / 2;
            for (int step = 0; step < attempts; ++step) {
                natt++;
                int a, b, sa, sb, pa, pb;
                if (q == 2) {
                    pa = rng.randint(N / 2); pb = rng.randint(N / 2);
                    a = state_list[1][pa]; b = state_list[0][pb];
                    sa = 1; sb = 0;
                } else {
                    sa = rng.randint(q); sb = (sa + 1 + rng.randint(q - 1)) % q;
                    pa = rng.randint((int)state_list[sa].size()); pb = rng.randint((int)state_list[sb].size());
                    a = state_list[sa][pa]; b = state_list[sb][pb];
                }
                double dxa = ux[sb] - ux[sa], dya = uy[sb] - uy[sa];
                double dxb = -dxa, dyb = -dya;
                double Wab = getW(a, b);
                double dE = dxa * hx[a] + dxb * hx[b] + Wab * (dxa * dxb);
                if (is_vec) dE += dya * hy[a] + dyb * hy[b] + Wab * (dya * dyb);
                if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
                    S[a] = (int8_t)sb; S[b] = (int8_t)sa;
                    state_list[sa][pa] = b; state_list[sb][pb] = a;
                    where[b] = pa; where[a] = pb;
                    E += dE; nacc++;
                    if (fl) { (*fl)[a] = 1; (*fl)[b] = 1; }
                    add_field_pair(a, dxa, dya, b, dxb, dyb);
                }
            }
        } else {
            for (int step = 0; step < N; ++step) {
                natt++;
                int a = rng.randint(N); int sa = S[a];
                int sb = (q == 2) ? (1 - sa) : ((sa + 1 + rng.randint(q - 1)) % q);
                double dxa = ux[sb] - ux[sa], dya = uy[sb] - uy[sa];
                double dE = dxa * hx[a] + (is_vec ? dya * hy[a] : 0.0);
                if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
                    S[a] = (int8_t)sb; E += dE; nacc++;
                    if (fl) (*fl)[a] = 1;
                    add_field(a, dxa, dya);
                }
            }
        }
    };

    init_state();
    double E = recompute_h();
    {
        int na = 0, nt = 0;
        for (int k = 0; k < 3; ++k) sweep(E, na, nt, nullptr);
        double Ec = recompute_h();
        if (std::fabs(E - Ec) > 1e-7 * (1.0 + std::fabs(Ec))) {
            fprintf(stderr, "ENERGY BUG: E=%.12f Ec=%.12f diff=%.3e\n", E, Ec, E - Ec);
            return 2;
        }
    }

    init_state(); E = recompute_h();
    int na_eq = 0, nt_eq = 0;
    for (int t = 0; t < eq_sw; ++t) {
        sweep(E, na_eq, nt_eq, nullptr);
        if ((t + 1) % 500 == 0) E = recompute_h();
    }
    E = recompute_h();

    int buf_cap = max_lag + 1;
    std::vector<std::vector<int8_t>> Sbuf(buf_cap, std::vector<int8_t>(N));
    std::vector<double> Ebuf(buf_cap, 0.0);
    std::vector<int> last_flip(N, -1);

    struct BlockAcc {
        double sum_e = 0, sum_e2 = 0, ne = 0;
        int nacc = 0, natt = 0;
        std::vector<double> sumQ, sumQ2, sumEQ, sumCE, sumE0, sumE02, sumEt, sumEt2;
        std::vector<double> sumP, sumP2, sumEP, sumCk_re, cnt;
        std::vector<double> sumSk, sumReSx, sumImSx, sumReSy, sumImSy;
        double nSk = 0;
        std::vector<double> sumG4Q, sumG4P, g4cnt, sumG2;
        double nG2 = 0;
        void init(int nlag, int n_sh, int N, int nrb) {
            sumQ.assign(nlag, 0); sumQ2.assign(nlag, 0); sumEQ.assign(nlag, 0);
            sumCE.assign(nlag, 0); sumE0.assign(nlag, 0); sumE02.assign(nlag, 0);
            sumEt.assign(nlag, 0); sumEt2.assign(nlag, 0);
            sumP.assign(nlag, 0); sumP2.assign(nlag, 0); sumEP.assign(nlag, 0);
            sumCk_re.assign(nlag * n_sh, 0); cnt.assign(nlag, 0);
            sumSk.assign(N, 0); sumReSx.assign(N, 0); sumImSx.assign(N, 0);
            sumReSy.assign(N, 0); sumImSy.assign(N, 0);
            sumG4Q.assign(nlag * nrb, 0); sumG4P.assign(nlag * nrb, 0);
            g4cnt.assign(nlag, 0); sumG2.assign(nrb, 0);
        }
    };
    std::vector<BlockAcc> blocks(nblocks);
    for (int b = 0; b < nblocks; ++b) blocks[b].init(nlag, n_sh, N, nrb);

    int ncomp = is_vec ? 2 : 1;
    std::vector<double> mk_re(buf_cap * n_tk * ncomp, 0.0), mk_im(buf_cap * n_tk * ncomp, 0.0);
    std::vector<double> Sx_cur(N), Sy_cur(N), Rex(N), Imx(N), Rey(N), Imy(N);
    std::vector<uint8_t> flipped(N, 0);
    std::vector<double> dq_buf(N), dp_buf(N);

    for (int b = 0; b < nblocks; ++b) {
        BlockAcc& B = blocks[b];
        std::fill(last_flip.begin(), last_flip.end(), -1);
        for (int t = 0; t < prod_sw; ++t) {
            std::fill(flipped.begin(), flipped.end(), 0);
            sweep(E, B.nacc, B.natt, &flipped);
            for (int i = 0; i < N; ++i) if (flipped[i]) last_flip[i] = t;
            if ((t + 1) % 500 == 0) E = recompute_h();

            double e = E / N;
            B.sum_e += e; B.sum_e2 += e * e; B.ne += 1.0;

            int slot = t % buf_cap;
            std::memcpy(Sbuf[slot].data(), S.data(), N);
            Ebuf[slot] = E;

            for (int i = 0; i < N; ++i) { Sx_cur[i] = ux[S[i]]; if (is_vec) Sy_cur[i] = uy[S[i]]; }
            double* mre = &mk_re[slot * n_tk * ncomp];
            double* mim = &mk_im[slot * n_tk * ncomp];
            for (int m = 0; m < n_tk; ++m) {
                int kx = all_tk[m].kx, ky = all_tk[m].ky, kz = all_tk[m].kz;
                const double* cx = &ctab[kx * L]; const double* sx_ = &stab[kx * L];
                const double* cy = &ctab[ky * L]; const double* sy_ = &stab[ky * L];
                const double* cz = &ctab[kz * L]; const double* sz_ = &stab[kz * L];
                double rxa = 0, ixa = 0, rya = 0, iya = 0;
                for (int x = 0; x < L; ++x) {
                    double ecx = cx[x], esx = -sx_[x];
                    for (int y = 0; y < L; ++y) {
                        double cxy = ecx * cy[y] + esx * sy_[y];
                        double sxy = esx * cy[y] - ecx * sy_[y];
                        int base = (x * L + y) * L;
                        double rz = 0, iz = 0, rzy = 0, izy = 0;
                        for (int z = 0; z < L; ++z) {
                            double vx = Sx_cur[base + z];
                            rz += vx * cz[z]; iz -= vx * sz_[z];
                            if (is_vec) { double vy = Sy_cur[base + z]; rzy += vy * cz[z]; izy -= vy * sz_[z]; }
                        }
                        rxa += rz * cxy - iz * sxy; ixa += rz * sxy + iz * cxy;
                        if (is_vec) { rya += rzy * cxy - izy * sxy; iya += rzy * sxy + izy * cxy; }
                    }
                }
                mre[m * ncomp] = rxa; mim[m * ncomp] = ixa;
                if (is_vec) { mre[m * ncomp + 1] = rya; mim[m * ncomp + 1] = iya; }
            }

            int sk_step = std::max(10, prod_sw / 50);
            if (t % sk_step == 0) {
                compute_Fk_3d(L, Sx_cur, ctab, stab, Rex, Imx);
                if (is_vec) compute_Fk_3d(L, Sy_cur, ctab, stab, Rey, Imy);
                double invN = 1.0 / N;
                for (int i = 0; i < N; ++i) {
                    double sk = (Rex[i] * Rex[i] + Imx[i] * Imx[i]) * invN;
                    B.sumReSx[i] += Rex[i]; B.sumImSx[i] += Imx[i];
                    if (is_vec) {
                        sk += (Rey[i] * Rey[i] + Imy[i] * Imy[i]) * invN;
                        B.sumReSy[i] += Rey[i]; B.sumImSy[i] += Imy[i];
                    }
                    B.sumSk[i] += sk;
                }
                B.nSk += 1.0;
                for (int d = 0; d < nrb; ++d) {
                    double acc = 0.0;
                    for (int x = 0; x < L; ++x)
                        for (int y = 0; y < L; ++y)
                            for (int z = 0; z < L; ++z) {
                                int i = (x * L + y) * L + z;
                                int ix = (((x + d) % L) * L + y) * L + z;
                                int iy = (x * L + ((y + d) % L)) * L + z;
                                int iz = (x * L + y) * L + ((z + d) % L);
                                double v = Sx_cur[i] * (Sx_cur[ix] + Sx_cur[iy] + Sx_cur[iz]);
                                if (is_vec) v += Sy_cur[i] * (Sy_cur[ix] + Sy_cur[iy] + Sy_cur[iz]);
                                acc += v;
                            }
                    B.sumG2[d] += acc / (3.0 * N);
                }
                B.nG2 += 1.0;
            }

            for (int il = 0; il < nlag; ++il) {
                int lag = lags[il];
                if (t < lag) continue;
                int stride = std::max(1, std::min(lag / 4, prod_sw / 120));
                if ((t - lag) % stride != 0) continue;
                int t0 = t - lag;
                int s0 = t0 % buf_cap;
                const int8_t* a = Sbuf[s0].data();
                const int8_t* c = Sbuf[slot].data();
                double sq = 0.0, sp = 0.0;
                for (int i = 0; i < N; ++i) {
                    double qi = is_vec ? (ux[a[i]] * ux[c[i]] + uy[a[i]] * uy[c[i]]) : (ux[a[i]] * ux[c[i]]);
                    double pi = (last_flip[i] <= t0) ? 1.0 : 0.0;
                    dq_buf[i] = qi; dp_buf[i] = pi; sq += qi; sp += pi;
                }
                double qv = sq / N, pv = sp / N;
                double e0 = Ebuf[s0], et = Ebuf[slot];
                B.sumQ[il] += qv; B.sumQ2[il] += qv * qv; B.sumEQ[il] += e0 * qv;
                B.sumP[il] += pv; B.sumP2[il] += pv * pv; B.sumEP[il] += e0 * pv;
                B.sumE0[il] += e0; B.sumE02[il] += e0 * e0;
                B.sumEt[il] += et; B.sumEt2[il] += et * et;
                B.sumCE[il] += e0 * et;
                const double* m0re = &mk_re[s0 * n_tk * ncomp];
                const double* m0im = &mk_im[s0 * n_tk * ncomp];
                for (int m = 0; m < n_tk; ++m) {
                    double cor = m0re[m * ncomp] * mre[m * ncomp] + m0im[m * ncomp] * mim[m * ncomp];
                    if (is_vec) cor += m0re[m * ncomp + 1] * mre[m * ncomp + 1] + m0im[m * ncomp + 1] * mim[m * ncomp + 1];
                    B.sumCk_re[il * n_sh + tk_shell[m]] += cor / N;
                }
                int g4_stride = std::max(stride, prod_sw / 40);
                if ((t - lag) % g4_stride == 0) {
                    for (int d = 0; d < nrb; ++d) {
                        double aq = 0.0, ap = 0.0;
                        for (int x = 0; x < L; ++x)
                            for (int y = 0; y < L; ++y)
                                for (int z = 0; z < L; ++z) {
                                    int i = (x * L + y) * L + z;
                                    int ix = (((x + d) % L) * L + y) * L + z;
                                    int iy = (x * L + ((y + d) % L)) * L + z;
                                    int iz = (x * L + y) * L + ((z + d) % L);
                                    aq += dq_buf[i] * (dq_buf[ix] + dq_buf[iy] + dq_buf[iz]);
                                    ap += dp_buf[i] * (dp_buf[ix] + dp_buf[iy] + dp_buf[iz]);
                                }
                        B.sumG4Q[il * nrb + d] += aq / (3.0 * N);
                        B.sumG4P[il * nrb + d] += ap / (3.0 * N);
                    }
                    B.g4cnt[il] += 1.0;
                }
                B.cnt[il] += 1.0;
            }
        }
    }

    auto mean_se = [&](const std::vector<double>& v) -> std::pair<double, double> {
        int m = (int)v.size();
        double s = 0; for (double x : v) s += x; s /= m;
        if (m < 2) return {s, 0.0};
        double ss = 0; for (double x : v) ss += (x - s) * (x - s);
        return {s, std::sqrt(ss / (m * (m - 1)))};
    };

    std::vector<double> bv_e(nblocks), bv_cv(nblocks), bv_acc(nblocks);
    std::vector<double> Sk_mean(N, 0.0), rSx(N, 0.0), iSx(N, 0.0), rSy(N, 0.0), iSy(N, 0.0);
    std::vector<double> G2_mean(nrb, 0.0);
    double total_nSk = 0.0, total_nG2 = 0.0;
    for (int b = 0; b < nblocks; ++b) {
        const auto& B = blocks[b];
        double em = B.sum_e / B.ne;
        bv_e[b] = em; bv_cv[b] = (B.sum_e2 / B.ne - em * em) * N / (T * T);
        bv_acc[b] = (double)B.nacc / B.natt;
        for (int i = 0; i < N; ++i) {
            Sk_mean[i] += B.sumSk[i];
            rSx[i] += B.sumReSx[i]; iSx[i] += B.sumImSx[i];
            rSy[i] += B.sumReSy[i]; iSy[i] += B.sumImSy[i];
        }
        total_nSk += B.nSk;
        for (int d = 0; d < nrb; ++d) G2_mean[d] += B.sumG2[d];
        total_nG2 += B.nG2;
    }
    for (int i = 0; i < N; ++i) {
        Sk_mean[i] /= total_nSk;
        rSx[i] /= total_nSk; iSx[i] /= total_nSk;
        rSy[i] /= total_nSk; iSy[i] /= total_nSk;
    }
    for (int d = 0; d < nrb; ++d) G2_mean[d] /= total_nG2;

    double chi4Q_inf = 0.0, Sk_max = 0.0, Mord2_max = 0.0;
    int kx_pk = 0, ky_pk = 0, kz_pk = 0;
    std::vector<double> kbin_sum(nkbins, 0.0), kbin_cnt(nkbins, 0.0), kbin_k(nkbins, 0.0);
    for (int x = 0; x < L; ++x)
        for (int y = 0; y < L; ++y)
            for (int z = 0; z < L; ++z) {
                if (x == 0 && y == 0 && z == 0) continue;
                int i = (x * L + y) * L + z;
                double sk = Sk_mean[i];
                chi4Q_inf += (is_vec ? 0.5 : 1.0) * sk * sk;
                if (sk > Sk_max) { Sk_max = sk; kx_pk = x; ky_pk = y; kz_pk = z; }
                double m2 = (rSx[i]*rSx[i] + iSx[i]*iSx[i] + rSy[i]*rSy[i] + iSy[i]*iSy[i]) / N;
                if (m2 > Mord2_max) Mord2_max = m2;
                double km = twopiL * std::sqrt((double)(dk(x)*dk(x) + dk(y)*dk(y) + dk(z)*dk(z)));
                int bi = std::min(nkbins - 1, (int)(km / k_max_bz * nkbins));
                kbin_sum[bi] += sk; kbin_k[bi] += km; kbin_cnt[bi] += 1.0;
            }
    chi4Q_inf /= (double)N;
    double k_peak = twopiL * std::sqrt((double)(dk(kx_pk)*dk(kx_pk) + dk(ky_pk)*dk(ky_pk) + dk(kz_pk)*dk(kz_pk)));

    // Compute per-block Sk_max and chi4Q_inf for error bars
    std::vector<double> bv_Skmax(nblocks), bv_c4inf(nblocks);
    for (int b = 0; b < nblocks; ++b) {
        double sm = 0, ci = 0;
        for (int i = 1; i < N; ++i) {
            double sk = blocks[b].sumSk[i] / blocks[b].nSk;
            if (sk > sm) sm = sk;
            ci += (is_vec ? 0.5 : 1.0) * sk * sk;
        }
        bv_Skmax[b] = sm; bv_c4inf[b] = ci / N;
    }
    auto [c4inf_m, c4inf_se] = mean_se(bv_c4inf);
    auto [Skm_m, Skm_se] = mean_se(bv_Skmax);

    std::vector<double> sh_cnt(n_sh, 0.0), sh_Sk(n_sh, 0.0);
    for (int m = 0; m < n_tk; ++m) {
        int i = (all_tk[m].kx * L + all_tk[m].ky) * L + all_tk[m].kz;
        sh_cnt[tk_shell[m]] += 1.0; sh_Sk[tk_shell[m]] += Sk_mean[i];
    }
    for (int sh = 0; sh < n_sh; ++sh) sh_Sk[sh] /= std::max(1.0, sh_cnt[sh]);

    auto [e_m, e_se] = mean_se(bv_e);
    auto [cv_m, cv_se] = mean_se(bv_cv);
    auto [acc_m, acc_se] = mean_se(bv_acc);

    std::vector<int> valid_lags;
    for (int il = 0; il < nlag; ++il) {
        bool ok = true; for (int b = 0; b < nblocks; ++b) if (blocks[b].cnt[il] < 1) ok = false;
        if (ok) valid_lags.push_back(il);
    }

    FILE* f = fopen(outpath.c_str(), "w");
    if (!f) { fprintf(stderr, "Cannot open %s\n", outpath.c_str()); return 3; }
    fprintf(f, "{\n");
    fprintf(f, "  \"q\": %d, \"L\": %d, \"N\": %d, \"Q\": %.8f, \"T\": %.6f, \"pot\": \"%s\", \"dyn\": \"%s\",\n",
            q, L, N, Q, T, pot.c_str(), dyn.c_str());
    fprintf(f, "  \"eq_sw\": %d, \"prod_sw\": %d, \"nblocks\": %d, \"seed\": %llu,\n",
            eq_sw, prod_sw, nblocks, (unsigned long long)seed);
    fprintf(f, "  \"e\": %.8f, \"e_se\": %.8f, \"cv\": %.8f, \"cv_se\": %.8f, \"acc\": %.6f,\n",
            e_m, e_se, cv_m, cv_se, acc_m);
    fprintf(f, "  \"Sk0\": %.6f, \"Sk_max\": %.6f, \"Sk_max_se\": %.6f, \"k_peak\": %.6f, \"k_pk_vec\": [%d,%d,%d],\n",
            Sk_mean[0], Sk_max, Skm_se, k_peak, dk(kx_pk), dk(ky_pk), dk(kz_pk));
    fprintf(f, "  \"Mord2_max\": %.6f, \"chi4Q_inf\": %.6f, \"chi4Q_inf_se\": %.6f,\n",
            Mord2_max, chi4Q_inf, c4inf_se);

    auto print_arr = [&](const char* name, const std::vector<double>& a) {
        fprintf(f, "  \"%s\": [", name);
        for (size_t i = 0; i < a.size(); ++i) fprintf(f, "%s%.7g", i?",":"", a[i]);
        fprintf(f, "]");
    };
    std::vector<double> kb_k, kb_s;
    for (int bi = 0; bi < nkbins; ++bi) if (kbin_cnt[bi] > 0) { kb_k.push_back(kbin_k[bi]/kbin_cnt[bi]); kb_s.push_back(kbin_sum[bi]/kbin_cnt[bi]); }
    print_arr("k_bins", kb_k); fprintf(f, ",\n");
    print_arr("Sk_bins", kb_s); fprintf(f, ",\n");

    fprintf(f, "  \"shell_k\": [");
    for (int sh = 0; sh < n_sh; ++sh) {
        int m0 = 0; while (m0 < n_tk && tk_shell[m0] != sh) m0++;
        double kk = twopiL * std::sqrt((double)(dk(all_tk[m0].kx)*dk(all_tk[m0].kx)+dk(all_tk[m0].ky)*dk(all_tk[m0].ky)+dk(all_tk[m0].kz)*dk(all_tk[m0].kz)));
        fprintf(f, "%s%.6f", sh?",":"", kk);
    }
    fprintf(f, "],\n");
    print_arr("shell_Sk", sh_Sk); fprintf(f, ",\n");
    print_arr("G2_axis", G2_mean); fprintf(f, ",\n");
    fprintf(f, "  \"lags\": [");
    for (size_t k = 0; k < valid_lags.size(); ++k) fprintf(f, "%s%d", k?",":"", lags[valid_lags[k]]);
    fprintf(f, "],\n");

    std::vector<double> o_C, o_Cse, o_c4Q, o_c4Qse, o_cTsQ, o_cTsQse, o_BBQ, o_BB2Q, o_CE;
    std::vector<double> o_P, o_Pse, o_c4P, o_c4Pse, o_cTsP, o_cTsPse, o_BBP, o_BB2P;
    std::vector<std::vector<double>> o_Ck(n_sh), o_Ck_se(n_sh);
    for (int il : valid_lags) {
        std::vector<double> bC(nblocks), bc4Q(nblocks), bcTQ(nblocks), bCE(nblocks);
        std::vector<double> bP(nblocks), bc4P(nblocks), bcTP(nblocks);
        std::vector<std::vector<double>> bCk(n_sh, std::vector<double>(nblocks, 0.0));
        // Compute pooled CE cleanly from exact lag-pair moments
        double p_e0 = 0, p_e02 = 0, p_et = 0, p_et2 = 0, p_e0et = 0, p_cnt = 0;
        for (int b = 0; b < nblocks; ++b) {
            const auto& B = blocks[b];
            double cnt = B.cnt[il];
            double qm = B.sumQ[il] / cnt, q2 = B.sumQ2[il] / cnt;
            double pm = B.sumP[il] / cnt, p2 = B.sumP2[il] / cnt;
            double e0m = B.sumE0[il] / cnt, etm = B.sumEt[il] / cnt;
            double v0 = std::max(0.0, B.sumE02[il] / cnt - e0m * e0m);
            double vt = std::max(0.0, B.sumEt2[il] / cnt - etm * etm);
            bC[b] = qm; bc4Q[b] = N * (q2 - qm * qm);
            bcTQ[b] = (B.sumEQ[il] / cnt - e0m * qm) / (T * T);
            bP[b] = pm; bc4P[b] = N * (p2 - pm * pm);
            bcTP[b] = (B.sumEP[il] / cnt - e0m * pm) / (T * T);
            bCE[b] = (v0 > 1e-12 && vt > 1e-12) ? ((B.sumCE[il] / cnt - e0m * etm) / std::sqrt(v0 * vt)) : 0.0;
            p_e0 += B.sumE0[il]; p_e02 += B.sumE02[il]; p_et += B.sumEt[il]; p_et2 += B.sumEt2[il]; p_e0et += B.sumCE[il]; p_cnt += cnt;
            for (int sh = 0; sh < n_sh; ++sh) {
                double norm = std::max(1e-12, sh_cnt[sh] * sh_Sk[sh]);
                bCk[sh][b] = B.sumCk_re[il * n_sh + sh] / (cnt * norm);
            }
        }
        auto [Cm, Cse] = mean_se(bC);
        auto [c4Qm, c4Qse] = mean_se(bc4Q);
        auto [cTQm, cTQse] = mean_se(bcTQ);
        auto [Pm, Pse] = mean_se(bP);
        auto [c4Pm, c4Pse] = mean_se(bc4P);
        auto [cTPm, cTPse] = mean_se(bcTP);
        // Pooled Pearson CE (bounded strictly in [-1, 1]!)
        double e0m = p_e0 / p_cnt, etm = p_et / p_cnt;
        double v0 = std::max(0.0, p_e02 / p_cnt - e0m * e0m), vt = std::max(0.0, p_et2 / p_cnt - etm * etm);
        double CEm = (v0 > 1e-12 && vt > 1e-12) ? ((p_e0et / p_cnt - e0m * etm) / std::sqrt(v0 * vt)) : 0.0;
        double bbQ = (cv_m > 1e-12) ? (T * T * cTQm * cTQm / cv_m) : 0.0;
        double bb2Q = (1.0 + CEm > 0.05) ? (2.0 * bbQ / (1.0 + CEm)) : bbQ;
        double bbP = (cv_m > 1e-12) ? (T * T * cTPm * cTPm / cv_m) : 0.0;
        double bb2P = (1.0 + CEm > 0.05) ? (2.0 * bbP / (1.0 + CEm)) : bbP;
        o_C.push_back(Cm); o_Cse.push_back(Cse);
        o_c4Q.push_back(c4Qm); o_c4Qse.push_back(c4Qse);
        o_cTsQ.push_back(cTQm); o_cTsQse.push_back(cTQse);
        o_BBQ.push_back(bbQ); o_BB2Q.push_back(bb2Q); o_CE.push_back(CEm);
        o_P.push_back(Pm); o_Pse.push_back(Pse);
        o_c4P.push_back(c4Pm); o_c4Pse.push_back(c4Pse);
        o_cTsP.push_back(cTPm); o_cTsPse.push_back(cTPse);
        o_BBP.push_back(bbP); o_BB2P.push_back(bb2P);
        for (int sh = 0; sh < n_sh; ++sh) {
            auto [ckm, ckse] = mean_se(bCk[sh]);
            o_Ck[sh].push_back(ckm); o_Ck_se[sh].push_back(ckse);
        }
    }
    print_arr("C", o_C); fprintf(f, ",\n");
    print_arr("C_se", o_Cse); fprintf(f, ",\n");
    print_arr("chi4Q", o_c4Q); fprintf(f, ",\n");
    print_arr("chi4Q_se", o_c4Qse); fprintf(f, ",\n");
    print_arr("chiTsQ", o_cTsQ); fprintf(f, ",\n");
    print_arr("chiTsQ_se", o_cTsQse); fprintf(f, ",\n");
    print_arr("BBQ", o_BBQ); fprintf(f, ",\n");
    print_arr("BB2Q", o_BB2Q); fprintf(f, ",\n");
    print_arr("CE", o_CE); fprintf(f, ",\n");
    print_arr("P", o_P); fprintf(f, ",\n");
    print_arr("P_se", o_Pse); fprintf(f, ",\n");
    print_arr("chi4P", o_c4P); fprintf(f, ",\n");
    print_arr("chi4P_se", o_c4Pse); fprintf(f, ",\n");
    print_arr("chiTsP", o_cTsP); fprintf(f, ",\n");
    print_arr("chiTsP_se", o_cTsPse); fprintf(f, ",\n");
    print_arr("BBP", o_BBP); fprintf(f, ",\n");
    print_arr("BB2P", o_BB2P); fprintf(f, ",\n");
    fprintf(f, "  \"Ck\": [\n");
    for (int sh = 0; sh < n_sh; ++sh) {
        fprintf(f, "    [");
        for (size_t i = 0; i < o_Ck[sh].size(); ++i) fprintf(f, "%s%.6g", i?",":"", o_Ck[sh][i]);
        fprintf(f, "]%s\n", sh + 1 < n_sh ? "," : "");
    }
    fprintf(f, "  ],\n");

    int i_pkP = 0, i_pkQ = 0;
    for (size_t k = 1; k < o_c4P.size(); ++k) if (o_c4P[k] > o_c4P[i_pkP]) i_pkP = (int)k;
    for (size_t k = 1; k < o_c4Q.size(); ++k) if (o_c4Q[k] > o_c4Q[i_pkQ]) i_pkQ = (int)k;
    auto write_g4 = [&](const char* name, int idx_v, bool isP) {
        int il = valid_lags[idx_v];
        double qm = isP ? o_P[idx_v] : o_C[idx_v];
        fprintf(f, "  \"%s_lag\": %d, \"%s\": [", name, lags[il], name);
        for (int d = 0; d < nrb; ++d) {
            double s = 0, cnt = 0;
            for (int b = 0; b < nblocks; ++b) { s += isP ? blocks[b].sumG4P[il * nrb + d] : blocks[b].sumG4Q[il * nrb + d]; cnt += blocks[b].g4cnt[il]; }
            double val = (cnt > 0 ? s / cnt : 0.0) - qm * qm;
            fprintf(f, "%s%.6g", d?",":"", val);
        }
        fprintf(f, "]");
    };
    write_g4("G4P_pk", i_pkP, true); fprintf(f, ",\n");
    write_g4("G4Q_pk", i_pkQ, false); fprintf(f, "\n}\n");
    fclose(f);

    printf("DONE q=%d L=%d Q=%.5f T=%.3f pot=%s dyn=%s e=%.4f(%.4f) cv=%.4f(%.4f) Skm=%.1f(k=%.2f) M2=%.4f c4inf=%.2f(%.2f) c4P=%.2f@%d c4Q=%.2f@%d BBP=%.2f BBQ=%.2f\n",
           q, L, Q, T, pot.c_str(), dyn.c_str(), e_m, e_se, cv_m, cv_se, Sk_max, k_peak, Mord2_max,
           chi4Q_inf, c4inf_se, o_c4P[i_pkP], lags[valid_lags[i_pkP]], o_c4Q[i_pkQ], lags[valid_lags[i_pkQ]],
           o_BBP[i_pkP], o_BBQ[i_pkQ]);
    return 0;
}
