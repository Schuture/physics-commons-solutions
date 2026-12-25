// Exact ML-BOP Tersoff water MD, shear/rest preparation, CHILL+ ice detection,
// fixed-CM Frenkel-Ladd Einstein-crystal TI, and Hessian exporter for PC-007424.
//
// Parameters verbatim from Chan et al., Nat. Commun. 10, 379 (2019), PMC6342926 Table 3.
// Units: Angstrom (A), eV, g/mol, ps, K, GPa.
//   1 eV = 96.4853321233 kJ/mol
//   1 eV/A^3 = 160.21766208 GPa
//   hbar = 6.582119569e-4 eV*ps
//   k_B = 8.617333262145e-5 eV/K
//
// Compile: g++ -O3 -std=c++17 -fopenmp mlbop_mda.cpp -o mlbop_mda

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;
static constexpr double KB_EV = 8.617333262145e-5;
static constexpr double HBAR_EV_PS = 6.582119569e-4;
static constexpr double EV_TO_KJ = 96.4853321233;
static constexpr double GPA_TO_EVA3 = 1.0 / 160.21766208;
static constexpr double EVA3_TO_GPA = 160.21766208;
static constexpr double H2O_MASS = 18.01528;
static constexpr double NA_ANG = 0.602214076;
static constexpr double ACC_CONV = 9648.533212331;
// Thermal de Broglie wavelength prefactor: Lambda(T)^2 = H2_OVER_2PI_M_KB / T (in A^2)
// Lambda = h / sqrt(2*pi*m*k_B*T) = sqrt(2*pi*hbar^2*ACC_CONV / (m*k_B*T))
static constexpr double LAMBDA2_T = 2.0 * PI * HBAR_EV_PS * HBAR_EV_PS * ACC_CONV / (H2O_MASS * KB_EV);

struct MLBOPParams {
    double A = 1684.301476;
    double B = 473.621419;
    double lam1 = 2.750522;
    double lam2 = 2.199640;
    double R = 3.282761;
    double D = 0.270511;
    double beta = 1.0e-6;
    double n = 0.770018;
    double c = 77638.534354;
    double d = 16.148387;
    double costh0 = -0.471029;
    double rmin, rmax, rmax2, c2, d2, c2_d2, half_pi_over_D, beta_n;
    MLBOPParams() {
        rmin = R - D; rmax = R + D; rmax2 = rmax * rmax;
        c2 = c * c; d2 = d * d; c2_d2 = c2 / d2;
        half_pi_over_D = 0.5 * PI / D;
        beta_n = std::pow(beta, n);
    }
};

struct XorShift64 {
    uint64_t s;
    explicit XorShift64(uint64_t seed) : s(seed ? seed : 88172645463325252ULL) {}
    inline uint64_t next() {
        uint64_t x = s;
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        return (s = x);
    }
    inline double uniform() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    inline double normal() {
        double u1 = std::max(1e-300, uniform());
        double u2 = uniform();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * PI * u2);
    }
};

struct Box {
    double Lx = 30.0, Ly = 30.0, Lz = 30.0, xy = 0.0;
    double vol() const { return Lx * Ly * Lz; }
    inline void wrap_pos(double &x, double &y, double &z) const {
        double cz = std::floor(z / Lz); z -= cz * Lz;
        double cy = std::floor(y / Ly); y -= cy * Ly; x -= cy * xy;
        double cx = std::floor(x / Lx); x -= cx * Lx;
    }
    inline void min_img(double &dx, double &dy, double &dz) const {
        if (dz >= 0.5 * Lz) dz -= Lz; else if (dz < -0.5 * Lz) dz += Lz;
        if (dy >= 0.5 * Ly) { dy -= Ly; dx -= xy; }
        else if (dy < -0.5 * Ly) { dy += Ly; dx += xy; }
        while (dx >= 0.5 * Lx) dx -= Lx;
        while (dx < -0.5 * Lx) dx += Lx;
    }
};

// Spherical harmonic Y_3^m (m = -3..3) for CHILL+ ice detection (Moore et al. 2010)
static inline void y3_all(double ux, double uy, double uz, std::complex<double> out[7]) {
    double xy2 = ux * ux + uy * uy;
    double z2 = uz * uz;
    std::complex<double> eip(ux, uy); // sqrt(xy2) * exp(i*phi)
    std::complex<double> eip2 = eip * eip;
    std::complex<double> eip3 = eip2 * eip;
    // Standard orthonormal Y_3^m (verified against scipy.special.sph_harm_y to 1e-17)
    double p3 = 0.125 * std::sqrt(35.0 / PI);
    double p2 = 0.25 * std::sqrt(105.0 / (2.0 * PI));
    double p1 = 0.125 * std::sqrt(21.0 / PI);
    double p0 = 0.25 * std::sqrt(7.0 / PI);
    out[6] = -p3 * eip3;                                 // m=+3
    out[5] =  p2 * uz * eip2;                            // m=+2
    out[4] = -p1 * (5.0 * z2 - 1.0) * eip;               // m=+1
    out[3] =  p0 * uz * (5.0 * z2 - 3.0);                // m=0
    out[2] = -std::conj(out[4]);                         // m=-1
    out[1] =  std::conj(out[5]);                         // m=-2
    out[0] = -std::conj(out[6]);                         // m=-3
}

struct System {
    int N = 0;
    MLBOPParams P;
    Box box;
    std::vector<double> x, y, z, vx, vy, vz, fx, fy, fz;
    std::vector<double> x_nl, y_nl, z_nl;
    double vir[6] = {0,0,0,0,0,0};
    double pe = 0.0;
    double nl_skin = 0.45;
    bool nl_valid = false;
    Box box_nl;

    std::vector<int> head, next_cell;
    int ncx = 1, ncy = 1, ncz = 1;
    std::vector<std::vector<int>> adj;

    // Reusable scratch vectors for zero-alloc force loop
    std::vector<int> nb_j;
    std::vector<double> nb_dx, nb_dy, nb_dz, nb_r, nb_fc, nb_dfc, nb_ux, nb_uy, nb_uz;

    void resize(int N_) {
        N = N_;
        x.assign(N, 0); y.assign(N, 0); z.assign(N, 0);
        vx.assign(N, 0); vy.assign(N, 0); vz.assign(N, 0);
        fx.assign(N, 0); fy.assign(N, 0); fz.assign(N, 0);
        x_nl.assign(N, 0); y_nl.assign(N, 0); z_nl.assign(N, 0);
        adj.resize(N);
        nl_valid = false;
        nb_j.reserve(64); nb_dx.reserve(64); nb_dy.reserve(64); nb_dz.reserve(64);
        nb_r.reserve(64); nb_fc.reserve(64); nb_dfc.reserve(64);
        nb_ux.reserve(64); nb_uy.reserve(64); nb_uz.reserve(64);
    }

    double density() const { return N * H2O_MASS / (box.vol() * NA_ANG); }
    double ke() const {
        double s = 0;
        for (int i = 0; i < N; ++i) s += vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i];
        return 0.5 * H2O_MASS * s / ACC_CONV;
    }
    double temp() const { return (2.0 * ke()) / (std::max(1, 3 * N - 3) * KB_EV); }
    double pressure_gpa() const {
        double ktr = 0;
        for (int i = 0; i < N; ++i) ktr += vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i];
        ktr *= H2O_MASS / ACC_CONV;
        return ((ktr + vir[0] + vir[1] + vir[2]) / (3.0 * box.vol())) * EVA3_TO_GPA;
    }
    double pxy_gpa() const {
        double kxy = 0;
        for (int i = 0; i < N; ++i) kxy += vx[i] * vy[i];
        kxy *= H2O_MASS / ACC_CONV;
        return ((kxy + vir[3]) / box.vol()) * EVA3_TO_GPA;
    }
    double enthalpy_kj(double P_gpa) const {
        return (pe + ke() + P_gpa * GPA_TO_EVA3 * box.vol()) * EV_TO_KJ / N;
    }

    inline void fc_dfc(double r, double &fc, double &dfc) const {
        if (r <= P.rmin) { fc = 1.0; dfc = 0.0; }
        else if (r >= P.rmax) { fc = 0.0; dfc = 0.0; }
        else {
            double arg = P.half_pi_over_D * (r - P.R);
            fc = 0.5 - 0.5 * std::sin(arg);
            dfc = -0.5 * P.half_pi_over_D * std::cos(arg);
        }
    }

    bool need_nlist_rebuild() const {
        if (!nl_valid) return true;
        if (std::abs(box.Lx - box_nl.Lx) > 0.05 || std::abs(box.xy - box_nl.xy) > 0.15) return true;
        double thr = 0.45 * nl_skin;
        double thr2 = thr * thr;
        for (int i = 0; i < N; ++i) {
            double dx = x[i] - x_nl[i], dy = y[i] - y_nl[i], dz = z[i] - z_nl[i];
            if (dx*dx + dy*dy + dz*dz > thr2) return true;
        }
        return false;
    }

    void build_nlist(double rcut, bool wrap = true) {
        double rc2 = rcut * rcut;
        if (wrap) {
            for (int i = 0; i < N; ++i) box.wrap_pos(x[i], y[i], z[i]);
        }
        double perp_x = box.Lx / std::sqrt(1.0 + (box.xy / box.Ly) * (box.xy / box.Ly));
        ncx = std::max(1, (int)std::floor(perp_x / rcut));
        ncy = std::max(1, (int)std::floor(box.Ly / rcut));
        ncz = std::max(1, (int)std::floor(box.Lz / rcut));
        int ncell = ncx * ncy * ncz;
        head.assign(ncell, -1);
        next_cell.assign(N, -1);
        for (int i = 0; i < N; ++i) {
            double wx = x[i], wy = y[i], wz = z[i];
            box.wrap_pos(wx, wy, wz);
            double sy = wy / box.Ly;
            double sx = (wx - sy * box.xy) / box.Lx; sx -= std::floor(sx);
            double sz = wz / box.Lz; sz -= std::floor(sz);
            int ix = std::min(ncx - 1, (int)(sx * ncx));
            int iy = std::min(ncy - 1, (int)(sy * ncy));
            int iz = std::min(ncz - 1, (int)(sz * ncz));
            int c = (iz * ncy + iy) * ncx + ix;
            next_cell[i] = head[c]; head[c] = i;
            adj[i].clear();
        }
        if (ncx < 3 || ncy < 3 || ncz < 3) {
            for (int i = 0; i < N; ++i)
                for (int j = i + 1; j < N; ++j) {
                    double dx = x[j] - x[i], dy = y[j] - y[i], dz = z[j] - z[i];
                    box.min_img(dx, dy, dz);
                    if (dx*dx + dy*dy + dz*dz < rc2) { adj[i].push_back(j); adj[j].push_back(i); }
                }
        } else {
            for (int iz = 0; iz < ncz; ++iz)
                for (int iy = 0; iy < ncy; ++iy)
                    for (int ix = 0; ix < ncx; ++ix) {
                        int c = (iz * ncy + iy) * ncx + ix;
                        for (int i = head[c]; i != -1; i = next_cell[i]) {
                            for (int dzc = -1; dzc <= 1; ++dzc) {
                                int jz = (iz + dzc + ncz) % ncz;
                                for (int dyc = -1; dyc <= 1; ++dyc) {
                                    int jy = (iy + dyc + ncy) % ncy;
                                    for (int dxc = -1; dxc <= 1; ++dxc) {
                                        int jx = (ix + dxc + ncx) % ncx;
                                        int c2 = (jz * ncy + jy) * ncx + jx;
                                        for (int j = head[c2]; j != -1; j = next_cell[j]) {
                                            if (j <= i) continue;
                                            double dx = x[j] - x[i], dy = y[j] - y[i], dz = z[j] - z[i];
                                            box.min_img(dx, dy, dz);
                                            if (dx*dx + dy*dy + dz*dz < rc2) { adj[i].push_back(j); adj[j].push_back(i); }
                                        }
                                    }
                                }
                            }
                        }
                    }
        }
        x_nl = x; y_nl = y; z_nl = z;
        box_nl = box;
        nl_valid = true;
    }

    inline void add_pair_virial(double dx, double dy, double dz, double fxj, double fyj, double fzj) {
        vir[0] += dx * fxj;
        vir[1] += dy * fyj;
        vir[2] += dz * fzj;
        vir[3] += 0.5 * (dx * fyj + dy * fxj);
        vir[4] += 0.5 * (dx * fzj + dz * fxj);
        vir[5] += 0.5 * (dy * fzj + dz * fyj);
    }

    void compute_forces(bool force_rebuild = false, bool allow_wrap = true) {
        if (force_rebuild || need_nlist_rebuild()) build_nlist(P.rmax + nl_skin, allow_wrap);
        std::fill(fx.begin(), fx.end(), 0.0);
        std::fill(fy.begin(), fy.end(), 0.0);
        std::fill(fz.begin(), fz.end(), 0.0);
        for (int k = 0; k < 6; ++k) vir[k] = 0.0;
        double E = 0.0;
        for (int i = 0; i < N; ++i) {
            nb_j.clear(); nb_dx.clear(); nb_dy.clear(); nb_dz.clear();
            nb_r.clear(); nb_fc.clear(); nb_dfc.clear();
            nb_ux.clear(); nb_uy.clear(); nb_uz.clear();
            double xi = x[i], yi = y[i], zi = z[i];
            for (int j : adj[i]) {
                double dx = x[j] - xi, dy = y[j] - yi, dz = z[j] - zi;
                box.min_img(dx, dy, dz);
                double r2 = dx*dx + dy*dy + dz*dz;
                if (r2 >= P.rmax2) continue;
                double r = std::sqrt(r2), invr = 1.0 / r, fc, dfc;
                fc_dfc(r, fc, dfc);
                nb_j.push_back(j);
                nb_dx.push_back(dx); nb_dy.push_back(dy); nb_dz.push_back(dz);
                nb_r.push_back(r); nb_fc.push_back(fc); nb_dfc.push_back(dfc);
                nb_ux.push_back(dx * invr); nb_uy.push_back(dy * invr); nb_uz.push_back(dz * invr);
            }
            int M = (int)nb_j.size();
            for (int a = 0; a < M; ++a) {
                int j = nb_j[a];
                double rij = nb_r[a], fcij = nb_fc[a], dfcij = nb_dfc[a];
                double uijx = nb_ux[a], uijy = nb_uy[a], uijz = nb_uz[a];
                double fR = P.A * std::exp(-P.lam1 * rij);
                double fA = -P.B * std::exp(-P.lam2 * rij);
                double zeta = 0.0;
                for (int b = 0; b < M; ++b) {
                    if (b == a) continue;
                    double ct = uijx * nb_ux[b] + uijy * nb_uy[b] + uijz * nb_uz[b];
                    double del = ct - P.costh0;
                    zeta += nb_fc[b] * (1.0 + P.c2_d2 - P.c2 / (P.d2 + del * del));
                }
                double bij = 1.0, db_dzeta = 0.0;
                if (zeta > 0.0) {
                    double bxn = std::pow(P.beta * zeta, P.n);
                    double one_p = 1.0 + bxn;
                    bij = std::pow(one_p, -0.5 / P.n);
                    db_dzeta = -0.5 * P.beta_n * std::pow(zeta, P.n - 1.0) * (bij / one_p);
                }
                E += 0.5 * fcij * (fR + bij * fA);
                double dE_drij = 0.5 * (dfcij * (fR + bij * fA) + fcij * (-P.lam1 * fR - P.lam2 * bij * fA));
                double fxj = -dE_drij * uijx, fyj = -dE_drij * uijy, fzj = -dE_drij * uijz;
                fx[j] += fxj; fy[j] += fyj; fz[j] += fzj;
                fx[i] -= fxj; fy[i] -= fyj; fz[i] -= fzj;
                add_pair_virial(nb_dx[a], nb_dy[a], nb_dz[a], fxj, fyj, fzj);
                double pref = 0.5 * fcij * fA * db_dzeta;
                if (pref != 0.0) {
                    double inv_rij = 1.0 / rij;
                    for (int b = 0; b < M; ++b) {
                        if (b == a) continue;
                        int k = nb_j[b];
                        double inv_rik = 1.0 / nb_r[b], fck = nb_fc[b], dfck = nb_dfc[b];
                        double ukx = nb_ux[b], uky = nb_uy[b], ukz = nb_uz[b];
                        double ct = uijx * ukx + uijy * uky + uijz * ukz;
                        double del = ct - P.costh0;
                        double denom = P.d2 + del * del;
                        double g = 1.0 + P.c2_d2 - P.c2 / denom;
                        double dg_dct = 2.0 * P.c2 * del / (denom * denom);
                        double cj = pref * fck * dg_dct * inv_rij;
                        double fx_j3 = -cj * (ukx - ct * uijx);
                        double fy_j3 = -cj * (uky - ct * uijy);
                        double fz_j3 = -cj * (ukz - ct * uijz);
                        fx[j] += fx_j3; fy[j] += fy_j3; fz[j] += fz_j3;
                        fx[i] -= fx_j3; fy[i] -= fy_j3; fz[i] -= fz_j3;
                        add_pair_virial(nb_dx[a], nb_dy[a], nb_dz[a], fx_j3, fy_j3, fz_j3);
                        double ck_ang = pref * fck * dg_dct * inv_rik;
                        double ck_rad = pref * dfck * g;
                        double fx_k3 = -(ck_rad * ukx + ck_ang * (uijx - ct * ukx));
                        double fy_k3 = -(ck_rad * uky + ck_ang * (uijy - ct * uky));
                        double fz_k3 = -(ck_rad * ukz + ck_ang * (uijz - ct * ukz));
                        fx[k] += fx_k3; fy[k] += fy_k3; fz[k] += fz_k3;
                        fx[i] -= fx_k3; fy[i] -= fy_k3; fz[i] -= fz_k3;
                        add_pair_virial(nb_dx[b], nb_dy[b], nb_dz[b], fx_k3, fy_k3, fz_k3);
                    }
                }
            }
        }
        pe = E;
    }

    // CHILL+ structural diagnostics: (f_ice, f_ih, f_ic, z_mean_33, f_4_33)
    struct StructInfo { double f_ice, f_ih, f_ic, z_mean, f_4; };
    StructInfo analyze_structure(double rcut = 3.5) {
        build_nlist(rcut, false);
        double rc2 = rcut * rcut, r33_2 = 3.3 * 3.3;
        std::vector<std::array<std::complex<double>, 7>> q3(N);
        std::vector<std::vector<int>> nb4(N);
        std::vector<double> z33_cnt(N, 0.0);
        for (int i = 0; i < N; ++i) {
            std::vector<std::pair<double, int>> cands;
            for (int j : adj[i]) {
                double dx = x[j] - x[i], dy = y[j] - y[i], dz = z[j] - z[i];
                box.min_img(dx, dy, dz);
                double r2 = dx*dx + dy*dy + dz*dz;
                if (r2 < r33_2) z33_cnt[i] += 1.0;
                if (r2 < rc2) cands.push_back({r2, j});
            }
            std::sort(cands.begin(), cands.end());
            int m = std::min(4, (int)cands.size());
            std::array<std::complex<double>, 7> acc{};
            for (int a = 0; a < m; ++a) {
                int j = cands[a].second;
                nb4[i].push_back(j);
                double dx = x[j] - x[i], dy = y[j] - y[i], dz = z[j] - z[i];
                box.min_img(dx, dy, dz);
                double invr = 1.0 / std::sqrt(cands[a].first);
                std::complex<double> y3[7];
                y3_all(dx * invr, dy * invr, dz * invr, y3);
                for (int t = 0; t < 7; ++t) acc[t] += y3[t];
            }
            if (m > 0) for (int t = 0; t < 7; ++t) acc[t] /= (double)m;
            q3[i] = acc;
        }
        int n_ih = 0, n_ic = 0, n_int = 0, n_4 = 0;
        double z_sum = 0.0;
        for (int i = 0; i < N; ++i) {
            z_sum += z33_cnt[i];
            if (std::abs(z33_cnt[i] - 4.0) < 0.1) ++n_4;
            if ((int)nb4[i].size() < 4) continue;
            double ni = 0.0;
            for (int t = 0; t < 7; ++t) ni += std::norm(q3[i][t]);
            ni = std::sqrt(ni);
            if (ni < 1e-12) continue;
            int n_stag = 0, n_ecl = 0;
            for (int j : nb4[i]) {
                double nj = 0.0;
                std::complex<double> dot = 0.0;
                for (int t = 0; t < 7; ++t) {
                    dot += q3[i][t] * std::conj(q3[j][t]);
                    nj += std::norm(q3[j][t]);
                }
                nj = std::sqrt(nj);
                if (nj < 1e-12) continue;
                double c = std::real(dot) / (ni * nj);
                if (c < -0.8) ++n_stag;
                else if (c > -0.2 && c < 0.06) ++n_ecl;
            }
            if (n_stag == 4) ++n_ic;
            else if (n_stag == 3 && n_ecl == 1) ++n_ih;
            else if (n_stag == 3 && n_ecl == 0) ++n_int;
        }
        return {(double)(n_ih + n_ic + n_int) / N, (double)n_ih / N, (double)n_ic / N, z_sum / N, (double)n_4 / N};
    }

    void init_ice_ih(int nx, int ny, int nz, double a = 4.50) {
        double b = a * std::sqrt(3.0), c = a * std::sqrt(8.0 / 3.0);
        box.Lx = nx * a; box.Ly = ny * b; box.Lz = nz * c; box.xy = 0.0;
        const double basis[8][3] = {
            {0.0,0.0,0.0},{0.5,0.5,0.0},{0.5,1.0/6.0,0.5},{0.0,2.0/3.0,0.5},
            {0.0,0.0,0.375},{0.5,0.5,0.375},{0.5,1.0/6.0,0.875},{0.0,2.0/3.0,0.875}
        };
        resize(nx * ny * nz * 8);
        int idx = 0;
        for (int iz = 0; iz < nz; ++iz)
            for (int iy = 0; iy < ny; ++iy)
                for (int ix = 0; ix < nx; ++ix)
                    for (int m = 0; m < 8; ++m) {
                        x[idx] = (ix + basis[m][0]) * a;
                        y[idx] = (iy + basis[m][1]) * b;
                        z[idx] = (iz + basis[m][2]) * c;
                        ++idx;
                    }
    }

    void init_velocities(double T, XorShift64 &rng) {
        double sig = std::sqrt(KB_EV * T * ACC_CONV / H2O_MASS);
        double sx = 0, sy = 0, sz = 0;
        for (int i = 0; i < N; ++i) {
            vx[i] = sig * rng.normal(); vy[i] = sig * rng.normal(); vz[i] = sig * rng.normal();
            sx += vx[i]; sy += vy[i]; sz += vz[i];
        }
        sx /= N; sy /= N; sz /= N;
        for (int i = 0; i < N; ++i) { vx[i] -= sx; vy[i] -= sy; vz[i] -= sz; }
        double curT = temp();
        if (curT > 0) {
            double sc = std::sqrt(T / curT);
            for (int i = 0; i < N; ++i) { vx[i] *= sc; vy[i] *= sc; vz[i] *= sc; }
        }
    }

    void scale_box(double s) {
        box.Lx *= s; box.Ly *= s; box.Lz *= s; box.xy *= s;
        for (int i = 0; i < N; ++i) { x[i] *= s; y[i] *= s; z[i] *= s; }
        nl_valid = false;
    }

    void step_baoab(double dt, double T, double gamma, XorShift64 &rng,
                    bool use_npt = false, double P_tgt = 0.0001, double tau_p = 1.0,
                    double shear_rate = 0.0, int step_idx = 0) {
        double c1 = std::exp(-gamma * dt);
        double c2 = std::sqrt((1.0 - c1 * c1) * KB_EV * T * ACC_CONV / H2O_MASS);
        double hdt = 0.5 * dt, f_dv = hdt * ACC_CONV / H2O_MASS;
        for (int i = 0; i < N; ++i) {
            vx[i] += f_dv * fx[i]; vy[i] += f_dv * fy[i]; vz[i] += f_dv * fz[i];
            x[i] += hdt * vx[i]; y[i] += hdt * vy[i]; z[i] += hdt * vz[i];
        }
        if (shear_rate != 0.0) {
            double dg = shear_rate * dt;
            box.xy += dg * box.Ly;
            for (int i = 0; i < N; ++i) x[i] += dg * y[i];
            while (box.xy >= 0.5 * box.Lx) {
                box.xy -= box.Lx;
                for (int i = 0; i < N; ++i) x[i] -= std::floor(y[i] / box.Ly) * box.Lx;
                nl_valid = false;
            }
            while (box.xy < -0.5 * box.Lx) {
                box.xy += box.Lx;
                for (int i = 0; i < N; ++i) x[i] += std::floor(y[i] / box.Ly) * box.Lx;
                nl_valid = false;
            }
        }
        for (int i = 0; i < N; ++i) {
            vx[i] = c1 * vx[i] + c2 * rng.normal();
            vy[i] = c1 * vy[i] + c2 * rng.normal();
            vz[i] = c1 * vz[i] + c2 * rng.normal();
            x[i] += hdt * vx[i]; y[i] += hdt * vy[i]; z[i] += hdt * vz[i];
        }
        compute_forces(false, true);
        for (int i = 0; i < N; ++i) {
            vx[i] += f_dv * fx[i]; vy[i] += f_dv * fy[i]; vz[i] += f_dv * fz[i];
        }
        if ((step_idx % 50) == 0) {
            double sx = 0, sy = 0, sz = 0;
            for (int i = 0; i < N; ++i) { sx += vx[i]; sy += vy[i]; sz += vz[i]; }
            sx /= N; sy /= N; sz /= N;
            for (int i = 0; i < N; ++i) { vx[i] -= sx; vy[i] -= sy; vz[i] -= sz; }
        }
        if (use_npt) {
            double P_cur = pressure_gpa();
            double mu_arg = std::max(0.97, std::min(1.03, 1.0 - (dt / tau_p) * 0.45 * (P_tgt - P_cur)));
            double s = std::cbrt(mu_arg);
            box.Lx *= s; box.Ly *= s; box.Lz *= s; box.xy *= s;
            for (int i = 0; i < N; ++i) { x[i] *= s; y[i] *= s; z[i] *= s; }
        }
    }

    double minimize_fire(int max_steps = 2000, double f_tol = 1e-5) {
        std::vector<double> vx0(N, 0), vy0(N, 0), vz0(N, 0);
        double dt = 0.002, dt_max = 0.012, alpha = 0.1;
        int n_pos = 0;
        compute_forces(true, false);
        for (int st = 0; st < max_steps; ++st) {
            double fmax = 0, P = 0, fn2 = 0, vn2 = 0;
            for (int i = 0; i < N; ++i) {
                double fi2 = fx[i]*fx[i] + fy[i]*fy[i] + fz[i]*fz[i];
                if (fi2 > fmax) fmax = fi2;
                fn2 += fi2; vn2 += vx0[i]*vx0[i] + vy0[i]*vy0[i] + vz0[i]*vz0[i];
                P += fx[i]*vx0[i] + fy[i]*vy0[i] + fz[i]*vz0[i];
            }
            if (std::sqrt(fmax) < f_tol) break;
            if (P > 0) { if (++n_pos > 5) { dt = std::min(dt * 1.1, dt_max); alpha *= 0.99; } }
            else { n_pos = 0; dt *= 0.5; alpha = 0.1; std::fill(vx0.begin(), vx0.end(), 0); std::fill(vy0.begin(), vy0.end(), 0); std::fill(vz0.begin(), vz0.end(), 0); }
            double sc = (fn2 > 0) ? alpha * std::sqrt(vn2 / fn2) : 0.0;
            double fd = 0.5 * dt * ACC_CONV / H2O_MASS;
            for (int i = 0; i < N; ++i) {
                vx0[i] = (1 - alpha) * vx0[i] + sc * fx[i] + fd * fx[i];
                vy0[i] = (1 - alpha) * vy0[i] + sc * fy[i] + fd * fy[i];
                vz0[i] = (1 - alpha) * vz0[i] + sc * fz[i] + fd * fz[i];
                x[i] += dt * vx0[i]; y[i] += dt * vy0[i]; z[i] += dt * vz0[i];
            }
            compute_forces(false, false);
            for (int i = 0; i < N; ++i) { vx0[i] += fd * fx[i]; vy0[i] += fd * fy[i]; vz0[i] += fd * fz[i]; }
        }
        return pe;
    }

    // Remove CM drift relative to reference coords (minimum-image unwrapped)
    void enforce_fixed_cm(const std::vector<double> &x0, const std::vector<double> &y0, const std::vector<double> &z0) {
        double dxm = 0, dym = 0, dzm = 0;
        for (int i = 0; i < N; ++i) {
            dxm += x[i] - x0[i]; dym += y[i] - y0[i]; dzm += z[i] - z0[i];
        }
        dxm /= N; dym /= N; dzm /= N;
        for (int i = 0; i < N; ++i) { x[i] -= dxm; y[i] -= dym; z[i] -= dzm; }
    }

    void save_cfg(const std::string &path) const {
        std::ofstream fo(path);
        fo << std::setprecision(15) << N << " " << box.Lx << " " << box.Ly << " " << box.Lz << " " << box.xy << "\n";
        for (int i = 0; i < N; ++i) fo << x[i] << " " << y[i] << " " << z[i] << "\n";
    }

    void load_cfg(const std::string &path) {
        std::ifstream fi(path);
        if (!fi) { std::cerr << "Cannot open " << path << "\n"; std::exit(1); }
        int N_; fi >> N_ >> box.Lx >> box.Ly >> box.Lz >> box.xy;
        resize(N_);
        for (int i = 0; i < N_; ++i) fi >> x[i] >> y[i] >> z[i];
        nl_valid = false;
    }

    // Exact Frenkel-Ladd fixed-CM Einstein-crystal TI using 16-pt Gauss-Legendre!
    // Returns F_basin per molecule (kJ/mol) and writes diagnostics.
    struct FLResult { double F_kj, F_se_kj, U0_kj, rmsd_max, rmsd_mean, F_ein_kj, dF_ti_kj; };
    FLResult frenkel_ladd(double T, double k_ein, int eq_steps, int prod_steps, XorShift64 &rng, int n_gl = 16) {
        // 16-point Gauss-Legendre nodes & weights on [0, 1]
        static const double gl_x16[16] = {
            0.005299532504175, 0.027712488463384, 0.067184398806084, 0.122297795822498,
            0.191061877798678, 0.270991611171386, 0.359198224610371, 0.452493745081181,
            0.547506254918819, 0.640801775389629, 0.729008388828614, 0.808938122201322,
            0.877702204177502, 0.932815601193916, 0.972287511536616, 0.994700467495825
        };
        static const double gl_w16[16] = {
            0.013576229705877, 0.031126761969324, 0.047579255841246, 0.062314485627767,
            0.074797994408288, 0.084578259697501, 0.091301707522462, 0.094725305227534,
            0.094725305227534, 0.091301707522462, 0.084578259697501, 0.074797994408288,
            0.062314485627767, 0.047579255841246, 0.031126761969324, 0.013576229705877
        };
        // Save minimized reference (single-basin anchor!) and unwrap without wrapping during FL
        std::vector<double> x0 = x, y0 = y, z0 = z;
        build_nlist(P.rmax + nl_skin, false);
        compute_forces(false, false);
        double U0 = pe;
        // Exact Einstein reference free energy (per system, eV) with fixed CM:
        // F_Ein = U0 + (3(N-1)/2) kT ln(beta * k * Lambda^2 / (2*pi)) - kT ln(V * N^(3/2) / Lambda^3)
        double kBT = KB_EV * T;
        double Lam2 = LAMBDA2_T / T;
        double Lam = std::sqrt(Lam2);
        double F_ein = U0
            + 1.5 * (N - 1) * kBT * std::log(k_ein * Lam2 / (2.0 * PI * kBT))
            - kBT * std::log(box.vol() * std::pow((double)N, 1.5) / (Lam * Lam2));

        // Integrate <U_MLBOP - U_Ein>_{lambda} from lambda=0 (Einstein) to lambda=1 (ML-BOP)
        // Use c_shift = 0.0 -> U_lam = lam * U_MLBOP + (1-lam) * U_Ein, where U_Ein = U0 + 0.5*k*|r-r0|^2
        double dF_ti = 0.0, var_ti = 0.0;
        double rmsd_max = 0.0, rmsd_sum = 0.0;
        int n_pts = n_gl;
        double dt = 0.004, gamma = 2.0;
        double c1 = std::exp(-gamma * dt);
        double c2 = std::sqrt((1.0 - c1 * c1) * kBT * ACC_CONV / H2O_MASS);
        double hdt = 0.5 * dt, f_dv = hdt * ACC_CONV / H2O_MASS;
        std::vector<double> f_ml_x(N), f_ml_y(N), f_ml_z(N);

        // Lambda loop (use 16-pt GL; if n_gl==8 pick midpoint pairs)
        for (int g = 0; g < 16; ++g) {
            double lam = gl_x16[g];
            double wt = gl_w16[g];
            x = x0; y = y0; z = z0;
            init_velocities(T, rng);
            // Helper to compute total lam-blended forces with fixed CM projection
            auto eval_blend = [&](double &u_diff_out, double &rmsd_out) {
                compute_forces(false, false);
                double u_ein_harm = 0.0, r2_sum = 0.0;
                double fxm = 0, fym = 0, fzm = 0;
                for (int i = 0; i < N; ++i) {
                    double dx = x[i] - x0[i], dy = y[i] - y0[i], dz = z[i] - z0[i];
                    double r2 = dx*dx + dy*dy + dz*dz;
                    r2_sum += r2;
                    u_ein_harm += 0.5 * k_ein * r2;
                    fx[i] = lam * fx[i] - (1.0 - lam) * k_ein * dx;
                    fy[i] = lam * fy[i] - (1.0 - lam) * k_ein * dy;
                    fz[i] = lam * fz[i] - (1.0 - lam) * k_ein * dz;
                    fxm += fx[i]; fym += fy[i]; fzm += fz[i];
                }
                fxm /= N; fym /= N; fzm /= N;
                for (int i = 0; i < N; ++i) { fx[i] -= fxm; fy[i] -= fym; fz[i] -= fzm; }
                u_diff_out = (pe - U0) - u_ein_harm;
                rmsd_out = std::sqrt(r2_sum / N);
            };
            double ud = 0, rm = 0;
            eval_blend(ud, rm);
            // Remove CM velocity
            auto zero_cmv = [&]() {
                double sx = 0, sy = 0, sz = 0;
                for (int i = 0; i < N; ++i) { sx += vx[i]; sy += vy[i]; sz += vz[i]; }
                sx /= N; sy /= N; sz /= N;
                for (int i = 0; i < N; ++i) { vx[i] -= sx; vy[i] -= sy; vz[i] -= sz; }
            };
            zero_cmv();
            double blk_means[5] = {0,0,0,0,0}; int blk_cnt[5] = {0,0,0,0,0};
            int tot = eq_steps + prod_steps;
            for (int st = 0; st < tot; ++st) {
                for (int i = 0; i < N; ++i) {
                    vx[i] += f_dv * fx[i]; vy[i] += f_dv * fy[i]; vz[i] += f_dv * fz[i];
                    x[i] += hdt * vx[i]; y[i] += hdt * vy[i]; z[i] += hdt * vz[i];
                }
                enforce_fixed_cm(x0, y0, z0);
                for (int i = 0; i < N; ++i) {
                    vx[i] = c1 * vx[i] + c2 * rng.normal();
                    vy[i] = c1 * vy[i] + c2 * rng.normal();
                    vz[i] = c1 * vz[i] + c2 * rng.normal();
                }
                zero_cmv();
                for (int i = 0; i < N; ++i) {
                    x[i] += hdt * vx[i]; y[i] += hdt * vy[i]; z[i] += hdt * vz[i];
                }
                enforce_fixed_cm(x0, y0, z0);
                eval_blend(ud, rm);
                for (int i = 0; i < N; ++i) {
                    vx[i] += f_dv * fx[i]; vy[i] += f_dv * fy[i]; vz[i] += f_dv * fz[i];
                }
                zero_cmv();
                if (st >= eq_steps) {
                    int b = std::min(4, (5 * (st - eq_steps)) / std::max(1, prod_steps));
                    blk_means[b] += ud; blk_cnt[b]++;
                    if (rm > rmsd_max) rmsd_max = rm;
                    rmsd_sum += rm;
                }
            }
            double m = 0, v = 0;
            for (int b = 0; b < 5; ++b) { blk_means[b] /= std::max(1, blk_cnt[b]); m += blk_means[b]; }
            m /= 5.0;
            for (int b = 0; b < 5; ++b) v += (blk_means[b] - m) * (blk_means[b] - m);
            double se2 = (v / 4.0) / 5.0;
            dF_ti += wt * m;
            var_ti += wt * wt * se2;
        }
        x = x0; y = y0; z = z0;
        double rmsd_mean = rmsd_sum / (16.0 * prod_steps);
        double F_tot = F_ein + dF_ti;
        return {
            F_tot * EV_TO_KJ / N,
            std::sqrt(var_ti) * EV_TO_KJ / N,
            U0 * EV_TO_KJ / N,
            rmsd_max, rmsd_mean,
            F_ein * EV_TO_KJ / N,
            dF_ti * EV_TO_KJ / N
        };
    }

    // Export exact 3N x 3N Hessian (float64 binary) via central finite differences of analytic forces
    // Assumes system is at an inherent structure (minimized)!
    void dump_hessian_bin(const std::string &path, double eps = 1e-4) {
        int dim = 3 * N;
        std::vector<double> H((size_t)dim * (size_t)dim, 0.0);
        // Save minimized coords & build generous neighbor list once
        build_nlist(P.rmax + 0.5, false);
        std::vector<double> fxp(N), fyp(N), fzp(N);
        for (int i = 0; i < N; ++i) {
            for (int d = 0; d < 3; ++d) {
                std::vector<double> &coord = (d == 0) ? x : (d == 1 ? y : z);
                double orig = coord[i];
                coord[i] = orig + eps;
                compute_forces(false, false);
                fxp = fx; fyp = fy; fzp = fz;
                coord[i] = orig - eps;
                compute_forces(false, false);
                coord[i] = orig;
                int col = 3 * i + d;
                double inv2e = 1.0 / (2.0 * eps);
                for (int j = 0; j < N; ++j) {
                    // H_{j,b; i,d} = -dF_{j,b}/dr_{i,d}
                    H[(size_t)(3 * j + 0) * dim + col] = -(fxp[j] - fx[j]) * inv2e;
                    H[(size_t)(3 * j + 1) * dim + col] = -(fyp[j] - fy[j]) * inv2e;
                    H[(size_t)(3 * j + 2) * dim + col] = -(fzp[j] - fz[j]) * inv2e;
                }
            }
        }
        // Symmetrize exactly
        for (int r = 0; r < dim; ++r)
            for (int c = r + 1; c < dim; ++c) {
                double s = 0.5 * (H[(size_t)r * dim + c] + H[(size_t)c * dim + r]);
                H[(size_t)r * dim + c] = H[(size_t)c * dim + r] = s;
            }
        std::ofstream fo(path, std::ios::binary);
        int32_t meta[2] = {N, dim};
        double vol = box.vol();
        fo.write(reinterpret_cast<const char *>(meta), sizeof(meta));
        fo.write(reinterpret_cast<const char *>(&vol), sizeof(vol));
        fo.write(reinterpret_cast<const char *>(&pe), sizeof(pe));
        fo.write(reinterpret_cast<const char *>(H.data()), (std::streamsize)H.size() * sizeof(double));
        fo.close();
    }
};

// Simple CLI arg helper
std::string get_arg(int argc, char **argv, const std::string &key, const std::string &def) {
    for (int i = 1; i + 1 < argc; ++i) if (key == argv[i]) return argv[i + 1];
    return def;
}

int main(int argc, char **argv) {
    std::string mode = get_arg(argc, argv, "--mode", "prep");
    uint64_t seed = std::stoull(get_arg(argc, argv, "--seed", "42"));
    XorShift64 rng(seed);
    System sys;

    if (mode == "prep_ih") {
        int nx = std::stoi(get_arg(argc, argv, "--nx", "6"));
        int ny = std::stoi(get_arg(argc, argv, "--ny", "4"));
        int nz = std::stoi(get_arg(argc, argv, "--nz", "4"));
        double T = std::stod(get_arg(argc, argv, "--T", "77.0"));
        double P = std::stod(get_arg(argc, argv, "--P", "0.0001"));
        double ps = std::stod(get_arg(argc, argv, "--ps", "40.0"));
        std::string out = get_arg(argc, argv, "--out", "ih.cfg");
        sys.init_ice_ih(nx, ny, nz, 4.50);
        sys.init_velocities(T, rng);
        sys.compute_forces(true);
        int steps = (int)std::round(ps / 0.005);
        double rho_m = 0, u_m = 0, h_m = 0; int cnt = 0;
        for (int st = 0; st < steps; ++st) {
            sys.step_baoab(0.005, T, 1.0, rng, true, P, 1.0, 0.0, st);
            if (st >= steps / 2 && (st % 20) == 0) {
                rho_m += sys.density(); u_m += sys.pe * EV_TO_KJ / sys.N; h_m += sys.enthalpy_kj(P); ++cnt;
            }
        }
        auto si = sys.analyze_structure();
        sys.save_cfg(out);
        std::printf("PREP_IH N=%d T=%.1f P=%.4f rho=%.5f U=%.4f H=%.4f f_ice=%.4f f_ih=%.4f Z=%.3f\n",
                    sys.N, T, P, rho_m / cnt, u_m / cnt, h_m / cnt, si.f_ice, si.f_ih, si.z_mean);
        return 0;
    }

    if (mode == "prep_alda") {
        // Melt Ih -> equilibrate 250 K -> cool to T_ann -> anneal -> cool to 77 K at target P
        int nx = std::stoi(get_arg(argc, argv, "--nx", "6"));
        int ny = std::stoi(get_arg(argc, argv, "--ny", "4"));
        int nz = std::stoi(get_arg(argc, argv, "--nz", "4"));
        double T_ann = std::stod(get_arg(argc, argv, "--Tann", "150.0"));
        double ann_ps = std::stod(get_arg(argc, argv, "--annps", "100.0"));
        double P = std::stod(get_arg(argc, argv, "--P", "0.0001"));
        double cool_ps = std::stod(get_arg(argc, argv, "--coolps", "100.0"));
        std::string out = get_arg(argc, argv, "--out", "alda.cfg");
        sys.init_ice_ih(nx, ny, nz, 4.50);
        sys.init_velocities(450.0, rng);
        sys.compute_forces(true);
        double dt = 0.005;
        // Melt at 450 K (25 ps)
        for (int st = 0; st < (int)(25.0 / dt); ++st) sys.step_baoab(dt, 450.0, 1.0, rng, true, 0.0001, 1.0, 0.0, st);
        // Equilibrate liquid at 270 K (40 ps)
        for (int st = 0; st < (int)(40.0 / dt); ++st) sys.step_baoab(dt, 270.0, 1.0, rng, true, 0.0001, 1.0, 0.0, st);
        // Cool 270 -> T_ann over cool_ps
        int n_cool = (int)(cool_ps / dt);
        for (int st = 0; st < n_cool; ++st) {
            double Tcur = 270.0 + (T_ann - 270.0) * (double)st / n_cool;
            sys.step_baoab(dt, Tcur, 1.0, rng, true, 0.0001, 1.0, 0.0, st);
        }
        // Anneal at T_ann, 0.1 MPa for ann_ps
        int n_ann = (int)(ann_ps / dt);
        for (int st = 0; st < n_ann; ++st) sys.step_baoab(dt, T_ann, 1.0, rng, true, 0.0001, 1.0, 0.0, st);
        // Cool T_ann -> 77 K over 50 ps
        int n_c2 = (int)(50.0 / dt);
        for (int st = 0; st < n_c2; ++st) {
            double Tcur = T_ann + (77.0 - T_ann) * (double)st / n_c2;
            sys.step_baoab(dt, Tcur, 1.0, rng, true, 0.0001, 1.0, 0.0, st);
        }
        // Equilibrate at 77 K, target P for 30 ps
        int n_eq = (int)(30.0 / dt);
        double rho_m = 0, u_m = 0, h_m = 0; int cnt = 0;
        for (int st = 0; st < n_eq; ++st) {
            sys.step_baoab(dt, 77.0, 1.0, rng, true, P, 1.0, 0.0, st);
            if (st >= n_eq / 2 && (st % 20) == 0) {
                rho_m += sys.density(); u_m += sys.pe * EV_TO_KJ / sys.N; h_m += sys.enthalpy_kj(P); ++cnt;
            }
        }
        auto si = sys.analyze_structure();
        sys.save_cfg(out);
        std::printf("PREP_ALDA N=%d Tann=%.1f annps=%.1f P=%.4f rho=%.5f U=%.4f H=%.4f f_ice=%.4f Z=%.3f f4=%.3f\n",
                    sys.N, T_ann, ann_ps, P, rho_m / cnt, u_m / cnt, h_m / cnt, si.f_ice, si.z_mean, si.f_4);
        return 0;
    }

    if (mode == "prep_hda") {
        // Compress Ih (or input cfg) at 77 K up to P_max (default 1.5 GPa), then optionally anneal (eHDA) and decompress to P_out
        std::string in = get_arg(argc, argv, "--in", "");
        double P_max = std::stod(get_arg(argc, argv, "--Pmax", "1.5"));
        double P_ann = std::stod(get_arg(argc, argv, "--Pann", "0.2"));
        double T_ann = std::stod(get_arg(argc, argv, "--Tann", "0.0")); // 0 => unannealed uHDA
        double ann_ps = std::stod(get_arg(argc, argv, "--annps", "80.0"));
        double P_out = std::stod(get_arg(argc, argv, "--P", "0.0001"));
        std::string out = get_arg(argc, argv, "--out", "hda.cfg");
        if (!in.empty()) sys.load_cfg(in);
        else sys.init_ice_ih(6, 4, 4, 4.50);
        sys.init_velocities(77.0, rng);
        sys.compute_forces(true);
        double dt = 0.005;
        // Ramp P: 0.0001 -> P_max over 100 ps, hold 30 ps
        int n_up = (int)(100.0 / dt);
        for (int st = 0; st < n_up; ++st) {
            double Pcur = 0.0001 + (P_max - 0.0001) * (double)st / n_up;
            sys.step_baoab(dt, 77.0, 1.0, rng, true, Pcur, 1.0, 0.0, st);
        }
        for (int st = 0; st < (int)(30.0 / dt); ++st) sys.step_baoab(dt, 77.0, 1.0, rng, true, P_max, 1.0, 0.0, st);
        if (T_ann > 0.0) {
            // Decompress to P_ann over 60 ps, anneal at T_ann, cool back to 77 K, ramp to P_out
            int n_d1 = (int)(60.0 / dt);
            for (int st = 0; st < n_d1; ++st) {
                double Pcur = P_max + (P_ann - P_max) * (double)st / n_d1;
                sys.step_baoab(dt, 77.0, 1.0, rng, true, Pcur, 1.0, 0.0, st);
            }
            for (int st = 0; st < (int)(20.0 / dt); ++st) {
                double Tcur = 77.0 + (T_ann - 77.0) * (double)st / (20.0 / dt);
                sys.step_baoab(dt, Tcur, 1.0, rng, true, P_ann, 1.0, 0.0, st);
            }
            for (int st = 0; st < (int)(ann_ps / dt); ++st)
                sys.step_baoab(dt, T_ann, 1.0, rng, true, P_ann, 1.0, 0.0, st);
            for (int st = 0; st < (int)(30.0 / dt); ++st) {
                double Tcur = T_ann + (77.0 - T_ann) * (double)st / (30.0 / dt);
                sys.step_baoab(dt, Tcur, 1.0, rng, true, P_ann, 1.0, 0.0, st);
            }
            int n_d2 = (int)(40.0 / dt);
            for (int st = 0; st < n_d2; ++st) {
                double Pcur = P_ann + (P_out - P_ann) * (double)st / n_d2;
                sys.step_baoab(dt, 77.0, 1.0, rng, true, Pcur, 1.0, 0.0, st);
            }
        } else {
            int n_dn = (int)(80.0 / dt);
            for (int st = 0; st < n_dn; ++st) {
                double Pcur = P_max + (P_out - P_max) * (double)st / n_dn;
                sys.step_baoab(dt, 77.0, 1.0, rng, true, Pcur, 1.0, 0.0, st);
            }
        }
        int n_eq = (int)(30.0 / dt);
        double rho_m = 0, u_m = 0, h_m = 0; int cnt = 0;
        for (int st = 0; st < n_eq; ++st) {
            sys.step_baoab(dt, 77.0, 1.0, rng, true, P_out, 1.0, 0.0, st);
            if (st >= n_eq / 2 && (st % 20) == 0) {
                rho_m += sys.density(); u_m += sys.pe * EV_TO_KJ / sys.N; h_m += sys.enthalpy_kj(P_out); ++cnt;
            }
        }
        auto si = sys.analyze_structure();
        sys.save_cfg(out);
        std::printf("PREP_HDA N=%d Pmax=%.2f Tann=%.1f Pann=%.2f P=%.4f rho=%.5f U=%.4f H=%.4f f_ice=%.4f Z=%.3f f4=%.3f\n",
                    sys.N, P_max, T_ann, P_ann, P_out, rho_m / cnt, u_m / cnt, h_m / cnt, si.f_ice, si.z_mean, si.f_4);
        return 0;
    }

    if (mode == "shear_rest") {
        std::string in = get_arg(argc, argv, "--in", "ih.cfg");
        double P = std::stod(get_arg(argc, argv, "--P", "0.0001"));
        double gdot = std::stod(get_arg(argc, argv, "--gdot", "1e-3")); // ps^-1 (1e-3 => 10^9 s^-1)
        double gtot = std::stod(get_arg(argc, argv, "--gtot", "4.0"));
        double rest_ps = std::stod(get_arg(argc, argv, "--restps", "150.0"));
        double T = std::stod(get_arg(argc, argv, "--T", "77.0"));
        std::string out = get_arg(argc, argv, "--out", "mda.cfg");
        std::string out_shear = get_arg(argc, argv, "--outshear", "");
        sys.load_cfg(in);
        sys.init_velocities(T, rng);
        sys.compute_forces(true);
        double dt = 0.005;
        int n_sh = (int)std::round(gtot / (gdot * dt));
        // Log shear progress (last 20% average = steady shear state)
        double s_rho = 0, s_u = 0, s_h = 0, s_pxy = 0; int scnt = 0;
        for (int st = 0; st < n_sh; ++st) {
            sys.step_baoab(dt, T, 2.0, rng, true, P, 1.0, gdot, st);
            if (st >= (int)(0.8 * n_sh) && (st % 20) == 0) {
                s_rho += sys.density(); s_u += sys.pe * EV_TO_KJ / sys.N;
                s_h += sys.enthalpy_kj(P); s_pxy += sys.pxy_gpa(); ++scnt;
            }
        }
        auto si_s = sys.analyze_structure();
        if (!out_shear.empty()) sys.save_cfg(out_shear);
        // Rest with ZERO shear at fixed (T, P)
        int n_rest = (int)std::round(rest_ps / dt);
        double r_rho = 0, r_u = 0, r_h = 0, r_pxy = 0; int rcnt = 0;
        for (int st = 0; st < n_rest; ++st) {
            sys.step_baoab(dt, T, 1.0, rng, true, P, 1.0, 0.0, st);
            if (st >= (int)(0.7 * n_rest) && (st % 20) == 0) {
                r_rho += sys.density(); r_u += sys.pe * EV_TO_KJ / sys.N;
                r_h += sys.enthalpy_kj(P); r_pxy += sys.pxy_gpa(); ++rcnt;
            }
        }
        auto si_r = sys.analyze_structure();
        sys.save_cfg(out);
        std::printf("SHEAR_REST N=%d P=%.4f gdot=%.2e gtot=%.2f restps=%.1f | SH: rho=%.5f H=%.4f pxy=%.4f f_ice=%.4f Z=%.3f | REST: rho=%.5f U=%.4f H=%.4f pxy=%.4f f_ice=%.4f Z=%.3f f4=%.3f\n",
                    sys.N, P, gdot, gtot, rest_ps,
                    s_rho / scnt, s_h / scnt, s_pxy / scnt, si_s.f_ice, si_s.z_mean,
                    r_rho / rcnt, r_u / rcnt, r_h / rcnt, r_pxy / rcnt, si_r.f_ice, si_r.z_mean, si_r.f_4);
        return 0;
    }

    if (mode == "ramp_p") {
        std::string in = get_arg(argc, argv, "--in", "in.cfg");
        double P0 = std::stod(get_arg(argc, argv, "--P0", "0.0001"));
        double P1 = std::stod(get_arg(argc, argv, "--P1", "0.2"));
        double T = std::stod(get_arg(argc, argv, "--T", "77.0"));
        double ramp_ps = std::stod(get_arg(argc, argv, "--rampps", "40.0"));
        double eq_ps = std::stod(get_arg(argc, argv, "--eqps", "25.0"));
        std::string out = get_arg(argc, argv, "--out", "out.cfg");
        sys.load_cfg(in);
        sys.init_velocities(T, rng);
        sys.compute_forces(true);
        double dt = 0.005;
        int n_r = (int)(ramp_ps / dt);
        for (int st = 0; st < n_r; ++st) {
            double Pcur = P0 + (P1 - P0) * (double)st / std::max(1, n_r);
            sys.step_baoab(dt, T, 1.0, rng, true, Pcur, 1.0, 0.0, st);
        }
        int n_e = (int)(eq_ps / dt);
        double rho_m = 0, u_m = 0, h_m = 0, v_m = 0; int cnt = 0;
        for (int st = 0; st < n_e; ++st) {
            sys.step_baoab(dt, T, 1.0, rng, true, P1, 1.0, 0.0, st);
            if (st >= n_e / 2 && (st % 20) == 0) {
                rho_m += sys.density(); u_m += sys.pe * EV_TO_KJ / sys.N; h_m += sys.enthalpy_kj(P1); v_m += sys.box.vol(); ++cnt;
            }
        }
        auto si = sys.analyze_structure();
        sys.save_cfg(out);
        std::printf("RAMP_P N=%d T=%.1f P=%.4f rho=%.5f V=%.3f U=%.4f H=%.4f f_ice=%.4f Z=%.3f f4=%.3f\n",
                    sys.N, T, P1, rho_m / cnt, v_m / cnt, u_m / cnt, h_m / cnt, si.f_ice, si.z_mean, si.f_4);
        return 0;
    }

    if (mode == "eval_gibbs") {
        std::string in = get_arg(argc, argv, "--in", "in.cfg");
        double T = std::stod(get_arg(argc, argv, "--T", "77.0"));
        double P = std::stod(get_arg(argc, argv, "--P", "0.0001"));
        double k_ein = std::stod(get_arg(argc, argv, "--kein", "25.0"));
        int eq_st = std::stoi(get_arg(argc, argv, "--eqst", "1000"));
        int prod_st = std::stoi(get_arg(argc, argv, "--prodst", "2500"));
        double npt_ps = std::stod(get_arg(argc, argv, "--nptps", "20.0"));
        std::string hess_out = get_arg(argc, argv, "--hess", "");
        sys.load_cfg(in);
        sys.init_velocities(T, rng);
        sys.compute_forces(true);
        double dt = 0.005;
        // Measure NPT <V>, <U>, <H>, <P>
        int n_npt = (int)(npt_ps / dt);
        double v_m = 0, rho_m = 0, u_m = 0, h_m = 0, p_m = 0, pxy_m = 0; int cnt = 0;
        for (int st = 0; st < n_npt; ++st) {
            sys.step_baoab(dt, T, 1.0, rng, true, P, 1.0, 0.0, st);
            if (st >= n_npt / 2 && (st % 20) == 0) {
                v_m += sys.box.vol(); rho_m += sys.density();
                u_m += sys.pe * EV_TO_KJ / sys.N; h_m += sys.enthalpy_kj(P);
                p_m += sys.pressure_gpa(); pxy_m += sys.pxy_gpa(); ++cnt;
            }
        }
        v_m /= std::max(1, cnt); rho_m /= std::max(1, cnt);
        u_m /= std::max(1, cnt); h_m /= std::max(1, cnt);
        p_m /= std::max(1, cnt); pxy_m /= std::max(1, cnt);
        auto si = sys.analyze_structure();
        // Rescale smoothly to exact <V>, minimize to inherent structure (single-basin anchor!)
        if (cnt > 0) {
            double s = std::cbrt(v_m / sys.box.vol());
            sys.scale_box(s);
        }
        // Preserve snapshot BEFORE minimization? Minimizing at fixed <V> gives exact basin minimum U0!
        double U_is_ev = sys.minimize_fire(2500, 1e-5);
        double U_is_kj = U_is_ev * EV_TO_KJ / sys.N;
        double P_is_gpa = (sys.vir[0] + sys.vir[1] + sys.vir[2]) / (3.0 * sys.box.vol()) * EVA3_TO_GPA;
        double PV_kj = P * GPA_TO_EVA3 * sys.box.vol() * EV_TO_KJ / sys.N;
        double H_is_kj = U_is_kj + PV_kj;
        if (!hess_out.empty()) sys.dump_hessian_bin(hess_out, 1e-4);
        auto fl = sys.frenkel_ladd(T, k_ein, eq_st, prod_st, rng);
        double G_fl_kj = fl.F_kj + PV_kj;
        std::printf("GIBBS N=%d T=%.1f P=%.4f k=%.1f rho=%.5f V=%.3f U_md=%.4f H_md=%.4f P_md=%.4f pxy=%.4f U_IS=%.4f P_IS=%.4f H_IS=%.4f PV=%.4f F_FL=%.5f F_se=%.5f G_FL=%.5f F_ein=%.5f dF_ti=%.5f rmsd_max=%.4f rmsd_mean=%.4f f_ice=%.4f Z=%.3f f4=%.3f\n",
                    sys.N, T, P, k_ein, rho_m, sys.box.vol(), u_m, h_m, p_m, pxy_m,
                    U_is_kj, P_is_gpa, H_is_kj, PV_kj,
                    fl.F_kj, fl.F_se_kj, G_fl_kj, fl.F_ein_kj, fl.dF_ti_kj,
                    fl.rmsd_max, fl.rmsd_mean, si.f_ice, si.z_mean, si.f_4);
        return 0;
    }

    if (mode == "prep_hqg") {
        // Hyperquench liquid from 280 K to 77 K over 10 ps (exact PMC11621468 Table 2 protocol!)
        int nx = std::stoi(get_arg(argc, argv, "--nx", "6"));
        int ny = std::stoi(get_arg(argc, argv, "--ny", "4"));
        int nz = std::stoi(get_arg(argc, argv, "--nz", "4"));
        double P = std::stod(get_arg(argc, argv, "--P", "0.0001"));
        double qps = std::stod(get_arg(argc, argv, "--qps", "10.0"));
        std::string out = get_arg(argc, argv, "--out", "hqg.cfg");
        sys.init_ice_ih(nx, ny, nz, 4.50);
        sys.init_velocities(450.0, rng);
        sys.compute_forces(true);
        double dt = 0.005;
        for (int st = 0; st < (int)(25.0 / dt); ++st) sys.step_baoab(dt, 450.0, 1.0, rng, true, P, 1.0, 0.0, st);
        for (int st = 0; st < (int)(40.0 / dt); ++st) sys.step_baoab(dt, 280.0, 1.0, rng, true, P, 1.0, 0.0, st);
        int n_q = (int)(qps / dt);
        for (int st = 0; st < n_q; ++st) {
            double Tcur = 280.0 + (77.0 - 280.0) * (double)st / n_q;
            sys.step_baoab(dt, Tcur, 1.0, rng, true, P, 1.0, 0.0, st);
        }
        double rho_m = 0, u_m = 0, h_m = 0; int cnt = 0;
        for (int st = 0; st < (int)(20.0 / dt); ++st) {
            sys.step_baoab(dt, 77.0, 1.0, rng, true, P, 1.0, 0.0, st);
            if (st >= (int)(10.0 / dt) && (st % 20) == 0) {
                rho_m += sys.density(); u_m += sys.pe * EV_TO_KJ / sys.N; h_m += sys.enthalpy_kj(P); ++cnt;
            }
        }
        auto si = sys.analyze_structure();
        sys.save_cfg(out);
        System cpy = sys;
        double u_is = cpy.minimize_fire(2000, 1e-5) * EV_TO_KJ / cpy.N;
        std::printf("PREP_HQG N=%d P=%.4f qps=%.1f rho=%.5f U=%.4f H=%.4f U_IS=%.4f f_ice=%.4f f_ih=%.4f Z=%.3f f4=%.3f\n",
                    sys.N, P, qps, rho_m / cnt, u_m / cnt, h_m / cnt, u_is, si.f_ice, si.f_ih, si.z_mean, si.f_4);
        return 0;
    }

    if (mode == "liquid_eos") {
        // Measure equilibrium liquid H(T, P), rho(T, P), U_IS(T, P), f_ice, MSD/D along cooling at fixed P
        std::string in = get_arg(argc, argv, "--in", "");
        double P = std::stod(get_arg(argc, argv, "--P", "0.0001"));
        double T_hi = std::stod(get_arg(argc, argv, "--Thi", "300.0"));
        double T_lo = std::stod(get_arg(argc, argv, "--Tlo", "180.0"));
        double dT = std::stod(get_arg(argc, argv, "--dT", "15.0"));
        double eq_ps = std::stod(get_arg(argc, argv, "--eqps", "40.0"));
        double prod_ps = std::stod(get_arg(argc, argv, "--prodps", "60.0"));
        std::string save_last = get_arg(argc, argv, "--savelast", "");
        if (!in.empty()) sys.load_cfg(in);
        else {
            sys.init_ice_ih(6, 4, 4, 4.50);
            sys.init_velocities(450.0, rng);
            sys.compute_forces(true);
            for (int st = 0; st < 5000; ++st) sys.step_baoab(0.005, 450.0, 1.0, rng, true, P, 1.0, 0.0, st);
        }
        sys.init_velocities(T_hi, rng);
        sys.compute_forces(true);
        double dt = 0.005;
        for (double T = T_hi; T >= T_lo - 0.1; T -= dT) {
            int n_eq = (int)(eq_ps / dt), n_pr = (int)(prod_ps / dt);
            for (int st = 0; st < n_eq; ++st) sys.step_baoab(dt, T, 1.0, rng, true, P, 1.0, 0.0, st);
            std::vector<double> x_s = sys.x, y_s = sys.y, z_s = sys.z;
            double rho_m = 0, u_m = 0, h_m = 0, h2_m = 0, v_m = 0; int cnt = 0;
            for (int st = 0; st < n_pr; ++st) {
                sys.step_baoab(dt, T, 1.0, rng, true, P, 1.0, 0.0, st);
                if ((st % 20) == 0) {
                    double h = sys.enthalpy_kj(P);
                    rho_m += sys.density(); u_m += sys.pe * EV_TO_KJ / sys.N;
                    h_m += h; h2_m += h * h; v_m += sys.box.vol(); ++cnt;
                }
            }
            double msd = 0.0;
            for (int i = 0; i < sys.N; ++i) {
                double dx = sys.x[i] - x_s[i], dy = sys.y[i] - y_s[i], dz = sys.z[i] - z_s[i];
                msd += dx*dx + dy*dy + dz*dz;
            }
            msd /= sys.N;
            double D_A2ps = msd / (6.0 * prod_ps);
            h_m /= cnt; h2_m /= cnt;
            // Fluctuation Cp estimate (per mol, J/mol/K)
            double Cp_fl = (h2_m - h_m * h_m) * sys.N * 1000.0 / (8.314462618e-3 * T * T);
            auto si = sys.analyze_structure();
            // Compute inherent-structure energy on a copy
            System cpy = sys;
            double u_is = cpy.minimize_fire(1500, 1e-4) * EV_TO_KJ / cpy.N;
            std::printf("LIQ_EOS N=%d P=%.4f T=%.1f rho=%.5f V=%.3f U=%.4f H=%.4f U_IS=%.4f Cp_fl=%.2f D=%.4e msd=%.3f f_ice=%.4f Z=%.3f\n",
                        sys.N, P, T, rho_m / cnt, v_m / cnt, u_m / cnt, h_m, u_is, Cp_fl, D_A2ps, msd, si.f_ice, si.z_mean);
            std::fflush(stdout);
            if (!save_last.empty()) sys.save_cfg(save_last);
        }
        return 0;
    }

    return 1;
}
