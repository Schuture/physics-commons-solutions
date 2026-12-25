// Fast 3D continuously polydisperse r^-10 (poly-IPL10) simulation library
// Matches Lerner (2019), Pica Ciamarra-Ji-Wyart (PNAS 2024), Ji-Pica Ciamarra-Wyart (PNAS 2025):
//   p(sigma) ~ sigma^-3 on [sigma_min, sigma_max], sigma_min = 1.0, sigma_max = 2.2
//   rho = N / V = 0.58, non-additivity n_a = 0.1
//   sigma_ij = 0.5 * (sigma_i + sigma_j) * (1 - n_a * |sigma_i - sigma_j|)
//   U(r) = (sij/r)^10 + c0 + c2*(r/sij)^2 + c4*(r/sij)^4 + c6*(r/sij)^6  for r/sij < xc = 1.4
//   m = 1, epsilon = 1, k_B = 1.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <random>
#include <vector>

namespace {

static constexpr double XC = 1.4;
static constexpr double XC2 = XC * XC;
static constexpr double NA = 0.1;
static constexpr double SIGMA_MIN = 1.0;
static constexpr double SIGMA_MAX = 2.2;
// Exact C^3-continuous smoothing coefficients for beta=10, q=3, xc=1.4
static constexpr double C0 = -1.9360103298820364;
static constexpr double C2 =  2.4694009309719855;
static constexpr double C4 = -1.0799129435737550;
static constexpr double C6 =  0.1607013308889516;
static constexpr double RC_MAX = XC * SIGMA_MAX;  // 3.08

inline double pair_sigma(double si, double sj) {
    return 0.5 * (si + sj) * (1.0 - NA * std::fabs(si - sj));
}

inline void pair_potential(double r2, double sij, double &u, double &g, double &a_hess) {
    // Returns u = U(r), g = -(1/r) dU/dr so F_i = g * (r_i - r_j),
    // and a_hess = (1/r^2)*(U''(r) + g) so H_ij = -a_hess * r_ij r_ij^T + g * I.
    double inv_sij2 = 1.0 / (sij * sij);
    double x2 = r2 * inv_sij2;
    if (x2 >= XC2) {
        u = 0.0; g = 0.0; a_hess = 0.0;
        return;
    }
    double inv_x2 = 1.0 / x2;
    double inv_x4 = inv_x2 * inv_x2;
    double inv_x10 = inv_x4 * inv_x4 * inv_x2;
    double inv_x12 = inv_x10 * inv_x2;
    u = inv_x10 + C0 + x2 * (C2 + x2 * (C4 + x2 * C6));
    g = (10.0 * inv_x12 - 2.0 * C2 - x2 * (4.0 * C4 + 6.0 * C6 * x2)) * inv_sij2;
    a_hess = (120.0 * inv_x12 + 8.0 * C4 * x2 + 24.0 * C6 * x2 * x2) * inv_sij2 * inv_sij2 * inv_x2;
}

inline void pair_ug(double r2, double sij, double &u, double &g) {
    double inv_sij2 = 1.0 / (sij * sij);
    double x2 = r2 * inv_sij2;
    if (x2 >= XC2) {
        u = 0.0; g = 0.0;
        return;
    }
    double inv_x2 = 1.0 / x2;
    double inv_x4 = inv_x2 * inv_x2;
    double inv_x10 = inv_x4 * inv_x4 * inv_x2;
    double inv_x12 = inv_x10 * inv_x2;
    u = inv_x10 + C0 + x2 * (C2 + x2 * (C4 + x2 * C6));
    g = (10.0 * inv_x12 - 2.0 * C2 - x2 * (4.0 * C4 + 6.0 * C6 * x2)) * inv_sij2;
}

inline double pair_u(double r2, double sij) {
    double inv_sij2 = 1.0 / (sij * sij);
    double x2 = r2 * inv_sij2;
    if (x2 >= XC2) return 0.0;
    double inv_x2 = 1.0 / x2;
    double inv_x4 = inv_x2 * inv_x2;
    double inv_x10 = inv_x4 * inv_x4 * inv_x2;
    return inv_x10 + C0 + x2 * (C2 + x2 * (C4 + x2 * C6));
}

struct PolyIPLSystem {
    int N;
    double rho;
    double L;
    double invL;
    double halfL;

    std::vector<double> sigma;
    std::vector<double> pos;     // wrapped in [0, L)
    std::vector<int> img;        // periodic image counters
    std::vector<double> vel;
    std::vector<double> force;
    std::vector<double> force_prev;
    double energy;
    double virial;

    // Cell list
    int nc;
    double cell_size;
    std::vector<int> cell_head;
    std::vector<int> cell_next;
    std::vector<int> part_cell;

    // Verlet neighbor list (cached sij^2 for fast inner loop)
    double skin;
    double rlist_max;
    double rlist_max2;
    std::vector<double> nl_ref_pos;
    std::vector<int> nl_i;
    std::vector<int> nl_j;
    std::vector<double> nl_inv_sij2;
    std::vector<double> px, py, pz, fx_s, fy_s, fz_s;
    bool nl_valid;
    int verlet_age;

    // Swap MC delta_r
    double mc_dr;

    std::mt19937_64 rng;
    std::normal_distribution<double> gauss{0.0, 1.0};
    std::uniform_real_distribution<double> unif{0.0, 1.0};

    PolyIPLSystem(int n, double density, uint64_t seed)
        : N(n), rho(density), energy(0.0), virial(0.0),
          skin(0.5), nl_valid(false), verlet_age(0), mc_dr(0.15), rng(seed) {
        L = std::cbrt(double(N) / rho);
        invL = 1.0 / L;
        halfL = 0.5 * L;
        sigma.resize(N);
        pos.assign(3 * N, 0.0);
        img.assign(3 * N, 0);
        vel.assign(3 * N, 0.0);
        force.assign(3 * N, 0.0);
        px.assign(N, 0.0); py.assign(N, 0.0); pz.assign(N, 0.0);
        fx_s.assign(N, 0.0); fy_s.assign(N, 0.0); fz_s.assign(N, 0.0);
        nl_ref_pos.assign(3 * N, 0.0);
        part_cell.assign(N, 0);
        cell_next.assign(N, -1);

        rlist_max = RC_MAX + skin;
        rlist_max2 = rlist_max * rlist_max;
        // Adjust cell list for small boxes if needed
        nc = std::max(1, int(std::floor(L / RC_MAX)));
        if (L / nc < rlist_max && nc > 1) {
            if (L / (nc - 1) >= rlist_max) nc--;
        }
        cell_size = L / nc;
        cell_head.assign(nc * nc * nc, -1);

        init_sigmas();
        init_positions();
    }

    inline double wrap(double x) const {
        if (!std::isfinite(x)) return 0.0;
        x -= std::floor(x * invL) * L;
        if (x >= L) x -= L;
        if (x < 0.0) x += L;
        return x;
    }

    inline double mic(double d) const {
        return d - L * std::round(d * invL);
    }

    inline int cell_index(double x, double y, double z) const {
        int ix = int(std::floor(wrap(x) / cell_size));
        int iy = int(std::floor(wrap(y) / cell_size));
        int iz = int(std::floor(wrap(z) / cell_size));
        if (ix >= nc) ix = nc - 1; else if (ix < 0) ix = 0;
        if (iy >= nc) iy = nc - 1; else if (iy < 0) iy = 0;
        if (iz >= nc) iz = nc - 1; else if (iz < 0) iz = 0;
        return (ix * nc + iy) * nc + iz;
    }

    void init_sigmas() {
        double a = 1.0 / (SIGMA_MIN * SIGMA_MIN);
        double b = 1.0 / (SIGMA_MAX * SIGMA_MAX);
        // Stratified sampling for low variance, then shuffle
        for (int i = 0; i < N; ++i) {
            double u = (i + unif(rng)) / double(N);
            sigma[i] = 1.0 / std::sqrt(a - u * (a - b));
        }
        std::shuffle(sigma.begin(), sigma.end(), rng);
    }

    void init_positions() {
        int m = int(std::ceil(std::cbrt(double(N))));
        double sp = L / m;
        int idx = 0;
        for (int ix = 0; ix < m && idx < N; ++ix)
            for (int iy = 0; iy < m && idx < N; ++iy)
                for (int iz = 0; iz < m && idx < N; ++iz) {
                    pos[3 * idx]     = wrap((ix + 0.5) * sp + 0.05 * sp * (unif(rng) - 0.5));
                    pos[3 * idx + 1] = wrap((iy + 0.5) * sp + 0.05 * sp * (unif(rng) - 0.5));
                    pos[3 * idx + 2] = wrap((iz + 0.5) * sp + 0.05 * sp * (unif(rng) - 0.5));
                    img[3 * idx] = img[3 * idx + 1] = img[3 * idx + 2] = 0;
                    idx++;
                }
        nl_valid = false;
        build_cells();
    }

    void build_cells() {
        std::fill(cell_head.begin(), cell_head.end(), -1);
        for (int i = 0; i < N; ++i) {
            int c = cell_index(pos[3 * i], pos[3 * i + 1], pos[3 * i + 2]);
            part_cell[i] = c;
            cell_next[i] = cell_head[c];
            cell_head[c] = i;
        }
    }

    void move_particle_cell(int i, double x, double y, double z) {
        int oldc = part_cell[i];
        int newc = cell_index(x, y, z);
        pos[3 * i] = x; pos[3 * i + 1] = y; pos[3 * i + 2] = z;
        if (oldc == newc) return;
        // Remove from oldc
        int prev = -1;
        int cur = cell_head[oldc];
        while (cur != -1 && cur != i) {
            prev = cur;
            cur = cell_next[cur];
        }
        if (cur == i) {
            if (prev == -1) cell_head[oldc] = cell_next[i];
            else cell_next[prev] = cell_next[i];
        }
        cell_next[i] = cell_head[newc];
        cell_head[newc] = i;
        part_cell[i] = newc;
    }

    void build_verlet() {
        build_cells();
        nl_i.clear();
        nl_j.clear();
        nl_inv_sij2.clear();
        auto add_pair = [&](int i, int j, double dx, double dy, double dz) {
            double r2 = dx * dx + dy * dy + dz * dz;
            double sij = pair_sigma(sigma[i], sigma[j]);
            double rc = XC * sij + skin;
            if (r2 < rc * rc) {
                nl_i.push_back(i);
                nl_j.push_back(j);
                nl_inv_sij2.push_back(1.0 / (sij * sij));
            }
        };
        // If nc < 3, brute force avoids duplicate neighbor-cell checks
        if (nc < 3) {
            for (int i = 0; i < N; ++i) {
                double xi = pos[3 * i], yi = pos[3 * i + 1], zi = pos[3 * i + 2];
                for (int j = i + 1; j < N; ++j) {
                    add_pair(i, j, mic(xi - pos[3 * j]), mic(yi - pos[3 * j + 1]), mic(zi - pos[3 * j + 2]));
                }
            }
        } else {
            // Half-shell cell iteration: 14 offsets (no duplicates, no misses for nc >= 3)
            for (int ix = 0; ix < nc; ++ix)
            for (int iy = 0; iy < nc; ++iy)
            for (int iz = 0; iz < nc; ++iz) {
                int c1 = (ix * nc + iy) * nc + iz;
                for (int dx_c = 0; dx_c <= 1; ++dx_c)
                for (int dy_c = -1; dy_c <= 1; ++dy_c)
                for (int dz_c = -1; dz_c <= 1; ++dz_c) {
                    if (dx_c == 0 && dy_c < 0) continue;
                    if (dx_c == 0 && dy_c == 0 && dz_c < 0) continue;
                    int jx = (ix + dx_c + nc) % nc;
                    int jy = (iy + dy_c + nc) % nc;
                    int jz = (iz + dz_c + nc) % nc;
                    int c2 = (jx * nc + jy) * nc + jz;
                    bool same = (dx_c == 0 && dy_c == 0 && dz_c == 0);
                    for (int i = cell_head[c1]; i != -1; i = cell_next[i]) {
                        double xi = pos[3 * i], yi = pos[3 * i + 1], zi = pos[3 * i + 2];
                        int jstart = same ? cell_next[i] : cell_head[c2];
                        for (int j = jstart; j != -1; j = cell_next[j]) {
                            add_pair(i, j, mic(xi - pos[3 * j]), mic(yi - pos[3 * j + 1]), mic(zi - pos[3 * j + 2]));
                        }
                    }
                }
            }
        }
        std::copy(pos.begin(), pos.end(), nl_ref_pos.begin());
        nl_valid = true;
        verlet_age = 0;
    }

    inline void check_verlet() {
        if (!nl_valid) {
            build_verlet();
            return;
        }
        double maxd2 = 0.0;
        double thresh = 0.48 * skin;
        double thresh2 = thresh * thresh;
        for (int i = 0; i < N; ++i) {
            double dx = pos[3 * i] - nl_ref_pos[3 * i];
            double dy = pos[3 * i + 1] - nl_ref_pos[3 * i + 1];
            double dz = pos[3 * i + 2] - nl_ref_pos[3 * i + 2];
            if (dx > halfL) dx -= L; else if (dx < -halfL) dx += L;
            if (dy > halfL) dy -= L; else if (dy < -halfL) dy += L;
            if (dz > halfL) dz -= L; else if (dz < -halfL) dz += L;
            double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 > maxd2) maxd2 = d2;
        }
        if (maxd2 > thresh2) build_verlet();
    }

    void compute_ef(bool need_ew = true) {
        check_verlet();
        for (int i = 0; i < N; ++i) {
            px[i] = pos[3 * i]; py[i] = pos[3 * i + 1]; pz[i] = pos[3 * i + 2];
            fx_s[i] = 0.0; fy_s[i] = 0.0; fz_s[i] = 0.0;
        }
        double etot = 0.0;
        double wtot = 0.0;
        const int np = int(nl_i.size());
        const int * __restrict__ pi = nl_i.data();
        const int * __restrict__ pj = nl_j.data();
        const double * __restrict__ pinv = nl_inv_sij2.data();
        const double * __restrict__ x = px.data();
        const double * __restrict__ y = py.data();
        const double * __restrict__ z = pz.data();
        double * __restrict__ fx = fx_s.data();
        double * __restrict__ fy = fy_s.data();
        double * __restrict__ fz = fz_s.data();
        const double L_ = L, hL_ = halfL;
        if (need_ew) {
            for (int k = 0; k < np; ++k) {
                int i = pi[k], j = pj[k];
                double dx = x[i] - x[j]; if (dx > hL_) dx -= L_; else if (dx < -hL_) dx += L_;
                double dy = y[i] - y[j]; if (dy > hL_) dy -= L_; else if (dy < -hL_) dy += L_;
                double dz = z[i] - z[j]; if (dz > hL_) dz -= L_; else if (dz < -hL_) dz += L_;
                double inv_s2 = pinv[k];
                double x2 = (dx * dx + dy * dy + dz * dz) * inv_s2;
                if (x2 >= XC2) continue;
                double ix2 = 1.0 / x2;
                double ix4 = ix2 * ix2;
                double ix10 = ix4 * ix4 * ix2;
                double ix12 = ix10 * ix2;
                etot += ix10 + C0 + x2 * (C2 + x2 * (C4 + x2 * C6));
                double g = (10.0 * ix12 - 2.0 * C2 - x2 * (4.0 * C4 + 6.0 * C6 * x2)) * inv_s2;
                wtot += g * (dx * dx + dy * dy + dz * dz);
                double dfx = g * dx, dfy = g * dy, dfz = g * dz;
                fx[i] += dfx; fy[i] += dfy; fz[i] += dfz;
                fx[j] -= dfx; fy[j] -= dfy; fz[j] -= dfz;
            }
            energy = etot;
            virial = wtot;
        } else {
            for (int k = 0; k < np; ++k) {
                int i = pi[k], j = pj[k];
                double dx = x[i] - x[j]; if (dx > hL_) dx -= L_; else if (dx < -hL_) dx += L_;
                double dy = y[i] - y[j]; if (dy > hL_) dy -= L_; else if (dy < -hL_) dy += L_;
                double dz = z[i] - z[j]; if (dz > hL_) dz -= L_; else if (dz < -hL_) dz += L_;
                double inv_s2 = pinv[k];
                double x2 = (dx * dx + dy * dy + dz * dz) * inv_s2;
                if (x2 >= XC2) continue;
                double ix2 = 1.0 / x2;
                double ix4 = ix2 * ix2;
                double ix12 = ix4 * ix4 * ix4;
                double g = (10.0 * ix12 - 2.0 * C2 - x2 * (4.0 * C4 + 6.0 * C6 * x2)) * inv_s2;
                double dfx = g * dx, dfy = g * dy, dfz = g * dz;
                fx[i] += dfx; fy[i] += dfy; fz[i] += dfz;
                fx[j] -= dfx; fy[j] -= dfy; fz[j] -= dfz;
            }
        }
        for (int i = 0; i < N; ++i) {
            force[3 * i] = fx[i]; force[3 * i + 1] = fy[i]; force[3 * i + 2] = fz[i];
        }
    }

    double single_energy(int i, double xi, double yi, double zi, double si, int skip_j = -1) const {
        double e = 0.0;
        const double L_ = L, hL_ = halfL;
        if (nc < 3) {
            for (int j = 0; j < N; ++j) {
                if (j == i || j == skip_j) continue;
                double dx = xi - pos[3 * j];     if (dx > hL_) dx -= L_; else if (dx < -hL_) dx += L_;
                double dy = yi - pos[3 * j + 1]; if (dy > hL_) dy -= L_; else if (dy < -hL_) dy += L_;
                double dz = zi - pos[3 * j + 2]; if (dz > hL_) dz -= L_; else if (dz < -hL_) dz += L_;
                double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 >= RC_MAX * RC_MAX) continue;
                double sij = pair_sigma(si, sigma[j]);
                if (r2 < XC2 * sij * sij) e += pair_u(r2, sij);
            }
            return e;
        }
        int ix = int(std::floor(wrap(xi) / cell_size)); if (ix >= nc) ix = nc - 1; else if (ix < 0) ix = 0;
        int iy = int(std::floor(wrap(yi) / cell_size)); if (iy >= nc) iy = nc - 1; else if (iy < 0) iy = 0;
        int iz = int(std::floor(wrap(zi) / cell_size)); if (iz >= nc) iz = nc - 1; else if (iz < 0) iz = 0;
        for (int dx_c = -1; dx_c <= 1; ++dx_c)
        for (int dy_c = -1; dy_c <= 1; ++dy_c)
        for (int dz_c = -1; dz_c <= 1; ++dz_c) {
            int jx = (ix + dx_c + nc) % nc;
            int jy = (iy + dy_c + nc) % nc;
            int jz = (iz + dz_c + nc) % nc;
            int c = (jx * nc + jy) * nc + jz;
            for (int j = cell_head[c]; j != -1; j = cell_next[j]) {
                if (j == i || j == skip_j) continue;
                double dx = xi - pos[3 * j];     if (dx > hL_) dx -= L_; else if (dx < -hL_) dx += L_;
                double dy = yi - pos[3 * j + 1]; if (dy > hL_) dy -= L_; else if (dy < -hL_) dy += L_;
                double dz = zi - pos[3 * j + 2]; if (dz > hL_) dz -= L_; else if (dz < -hL_) dz += L_;
                double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 >= RC_MAX * RC_MAX) continue;
                double sij = pair_sigma(si, sigma[j]);
                if (r2 < XC2 * sij * sij) e += pair_u(r2, sij);
            }
        }
        return e;
    }

    void draw_velocities(double T) {
        double sd = std::sqrt(T);
        double vx = 0, vy = 0, vz = 0;
        for (int i = 0; i < N; ++i) {
            vel[3 * i]     = sd * gauss(rng);
            vel[3 * i + 1] = sd * gauss(rng);
            vel[3 * i + 2] = sd * gauss(rng);
            vx += vel[3 * i]; vy += vel[3 * i + 1]; vz += vel[3 * i + 2];
        }
        vx /= N; vy /= N; vz /= N;
        for (int i = 0; i < N; ++i) {
            vel[3 * i] -= vx; vel[3 * i + 1] -= vy; vel[3 * i + 2] -= vz;
        }
    }

    void remove_com_vel() {
        double vx = 0, vy = 0, vz = 0;
        for (int i = 0; i < N; ++i) {
            vx += vel[3 * i]; vy += vel[3 * i + 1]; vz += vel[3 * i + 2];
        }
        vx /= N; vy /= N; vz /= N;
        for (int i = 0; i < N; ++i) {
            vel[3 * i] -= vx; vel[3 * i + 1] -= vy; vel[3 * i + 2] -= vz;
        }
    }

    double kinetic_energy() const {
        double ke = 0.0;
        for (double v : vel) ke += v * v;
        return 0.5 * ke;
    }

    void bussi_thermostat(double T, double dt, double tau_T) {
        // Exact Bussi-Donadio-Parrinello (2007) CSVR thermostat (Nf = 3N - 3)
        int nf = 3 * N - 3;
        double ke = kinetic_energy();
        if (ke <= 1e-30) {
            draw_velocities(T);
            return;
        }
        double ke_t = 0.5 * nf * T;
        double c1 = std::exp(-dt / tau_T);
        double c2 = (1.0 - c1) * ke_t / (double(nf) * ke);
        double r1 = gauss(rng);
        // Sum of (nf - 1) squared standard normals via gamma distribution
        std::gamma_distribution<double> gam(0.5 * (nf - 1), 2.0);
        double r2_sum = gam(rng);
        double alpha2 = c1 + c2 * (r1 * r1 + r2_sum) + 2.0 * r1 * std::sqrt(c1 * c2);
        double alpha = (alpha2 > 0.0) ? std::sqrt(alpha2) : 0.0;
        if (r1 + std::sqrt(c1 / c2) < 0.0) alpha = -alpha; // exact sign (irrelevant for ke, keeps continuity)
        double scale = std::fabs(alpha);
        for (double &v : vel) v *= scale;
    }

    inline void update_pos_and_img(int i, double dx, double dy, double dz) {
        if (!std::isfinite(dx) || !std::isfinite(dy) || !std::isfinite(dz)) return;
        double x = pos[3 * i] + dx;
        double y = pos[3 * i + 1] + dy;
        double z = pos[3 * i + 2] + dz;
        double sx = std::floor(x * invL); x -= sx * L; img[3 * i]     += int(sx);
        double sy = std::floor(y * invL); y -= sy * L; img[3 * i + 1] += int(sy);
        double sz = std::floor(z * invL); z -= sz * L; img[3 * i + 2] += int(sz);
        if (x >= L) { x -= L; img[3 * i]++; } else if (x < 0.0) { x += L; img[3 * i]--; }
        if (y >= L) { y -= L; img[3 * i + 1]++; } else if (y < 0.0) { y += L; img[3 * i + 1]--; }
        if (z >= L) { z -= L; img[3 * i + 2]++; } else if (z < 0.0) { z += L; img[3 * i + 2]--; }
        pos[3 * i] = x; pos[3 * i + 1] = y; pos[3 * i + 2] = z;
    }

    void swap_mc(int n_sweeps, double T, double p_swap, int adapt_sweeps,
                 double *out_acc_tr, double *out_acc_sw) {
        double beta = 1.0 / T;
        build_cells();
        nl_valid = false;
        long tr_att = 0, tr_acc = 0, sw_att = 0, sw_acc = 0;
        long win_tr_att = 0, win_tr_acc = 0;
        for (int s = 0; s < n_sweeps; ++s) {
            for (int k = 0; k < N; ++k) {
                if (unif(rng) < p_swap) {
                    int i = int(unif(rng) * N);
                    int j = int(unif(rng) * N);
                    if (i == j) continue;
                    sw_att++;
                    double si = sigma[i], sj = sigma[j];
                    double e_old = single_energy(i, pos[3 * i], pos[3 * i + 1], pos[3 * i + 2], si, j)
                                 + single_energy(j, pos[3 * j], pos[3 * j + 1], pos[3 * j + 2], sj, i);
                    double e_new = single_energy(i, pos[3 * i], pos[3 * i + 1], pos[3 * i + 2], sj, j)
                                 + single_energy(j, pos[3 * j], pos[3 * j + 1], pos[3 * j + 2], si, i);
                    double dE = e_new - e_old;
                    if (dE <= 0.0 || unif(rng) < std::exp(-beta * dE)) {
                        sigma[i] = sj;
                        sigma[j] = si;
                        sw_acc++;
                    }
                } else {
                    int i = int(unif(rng) * N);
                    tr_att++; win_tr_att++;
                    double ox = pos[3 * i], oy = pos[3 * i + 1], oz = pos[3 * i + 2];
                    double dx = (2.0 * unif(rng) - 1.0) * mc_dr;
                    double dy = (2.0 * unif(rng) - 1.0) * mc_dr;
                    double dz = (2.0 * unif(rng) - 1.0) * mc_dr;
                    double nx = wrap(ox + dx), ny = wrap(oy + dy), nz = wrap(oz + dz);
                    double e_old = single_energy(i, ox, oy, oz, sigma[i]);
                    double e_new = single_energy(i, nx, ny, nz, sigma[i]);
                    double dE = e_new - e_old;
                    if (dE <= 0.0 || unif(rng) < std::exp(-beta * dE)) {
                        if (ox + dx >= L) img[3 * i]++; else if (ox + dx < 0.0) img[3 * i]--;
                        if (oy + dy >= L) img[3 * i + 1]++; else if (oy + dy < 0.0) img[3 * i + 1]--;
                        if (oz + dz >= L) img[3 * i + 2]++; else if (oz + dz < 0.0) img[3 * i + 2]--;
                        move_particle_cell(i, nx, ny, nz);
                        tr_acc++; win_tr_acc++;
                    }
                }
            }
            if (s < adapt_sweeps && (s + 1) % 20 == 0 && win_tr_att > 0) {
                double rate = double(win_tr_acc) / win_tr_att;
                if (rate > 0.45) mc_dr = std::min(mc_dr * 1.15, 0.5 * L);
                else if (rate < 0.30) mc_dr = std::max(mc_dr * 0.85, 1e-4);
                win_tr_att = win_tr_acc = 0;
            }
        }
        nl_valid = false;
        compute_ef();
        if (out_acc_tr) *out_acc_tr = tr_att ? double(tr_acc) / tr_att : 0.0;
        if (out_acc_sw) *out_acc_sw = sw_att ? double(sw_acc) / sw_att : 0.0;
    }

    // Fast FIRE minimization (with optional dipole spring between pair (sa, sb))
    int fire_minimize(double ftol, int max_steps,
                      int sa = -1, int sb = -1, double k_spr = 0.0, double r0_spr = 0.0) {
        double dt = 0.02;
        double dt_max = 0.08;
        double dt_min = 1e-4;
        double alpha = 0.1;
        double alpha0 = 0.1;
        int n_pos = 0;
        const int n_min = 5;
        const double f_inc = 1.1, f_dec = 0.5, f_alpha = 0.99;

        std::vector<double> v(3 * N, 0.0);
        auto eval = [&]() {
            compute_ef();
            if (sa >= 0 && sb >= 0 && k_spr > 0.0) {
                double dx = mic(pos[3 * sa] - pos[3 * sb]);
                double dy = mic(pos[3 * sa + 1] - pos[3 * sb + 1]);
                double dz = mic(pos[3 * sa + 2] - pos[3 * sb + 2]);
                double r = std::sqrt(dx * dx + dy * dy + dz * dz);
                if (r > 1e-12) {
                    double diff = r - r0_spr;
                    energy += k_spr * diff * diff;
                    double fs = -2.0 * k_spr * diff / r;
                    force[3 * sa] += fs * dx; force[3 * sa + 1] += fs * dy; force[3 * sa + 2] += fs * dz;
                    force[3 * sb] -= fs * dx; force[3 * sb + 1] -= fs * dy; force[3 * sb + 2] -= fs * dz;
                }
            }
        };

        eval();
        for (int step = 0; step < max_steps; ++step) {
            double f2 = 0.0, v2 = 0.0, p = 0.0;
            for (int k = 0; k < 3 * N; ++k) {
                f2 += force[k] * force[k];
                v2 += v[k] * v[k];
                p += force[k] * v[k];
            }
            if (std::sqrt(f2) < ftol) return step;
            if (p > 0.0) {
                n_pos++;
                if (n_pos > n_min) {
                    dt = std::min(dt * f_inc, dt_max);
                    alpha *= f_alpha;
                }
            } else {
                n_pos = 0;
                dt = std::max(dt * f_dec, dt_min);
                alpha = alpha0;
                std::fill(v.begin(), v.end(), 0.0);
            }
            double fn = std::sqrt(f2);
            double vn = std::sqrt(v2);
            if (fn > 0.0) {
                double c1 = 1.0 - alpha;
                double c2 = alpha * (vn / fn);
                for (int k = 0; k < 3 * N; ++k)
                    v[k] = c1 * v[k] + c2 * force[k];
            }
            // Semi-implicit Euler step with max displacement cap
            double maxstep = 0.0;
            for (int k = 0; k < 3 * N; ++k) {
                v[k] += dt * force[k];
                double d = dt * v[k];
                if (std::fabs(d) > maxstep) maxstep = std::fabs(d);
            }
            double scale = (maxstep > 0.05) ? (0.05 / maxstep) : 1.0;
            for (int i = 0; i < N; ++i) {
                update_pos_and_img(i, scale * dt * v[3 * i], scale * dt * v[3 * i + 1], scale * dt * v[3 * i + 2]);
            }
            eval();
        }
        return -max_steps;
    }

    // Exact analytic Hessian-vector product H * vec (in O(N) using Verlet list!)
    void hessian_vec(const double *vec, double *out) {
        check_verlet();
        std::fill(out, out + 3 * N, 0.0);
        size_t np = nl_i.size();
        for (size_t k = 0; k < np; ++k) {
            int i = nl_i[k], j = nl_j[k];
            double dx = mic(pos[3 * i] - pos[3 * j]);
            double dy = mic(pos[3 * i + 1] - pos[3 * j + 1]);
            double dz = mic(pos[3 * i + 2] - pos[3 * j + 2]);
            double r2 = dx * dx + dy * dy + dz * dz;
            double sij = pair_sigma(sigma[i], sigma[j]);
            if (r2 >= XC2 * sij * sij) continue;
            double u, g, a;
            pair_potential(r2, sij, u, g, a);
            double dvx = vec[3 * i] - vec[3 * j];
            double dvy = vec[3 * i + 1] - vec[3 * j + 1];
            double dvz = vec[3 * i + 2] - vec[3 * j + 2];
            double dot = dx * dvx + dy * dvy + dz * dvz;
            double ox = a * dot * dx - g * dvx;
            double oy = a * dot * dy - g * dvy;
            double oz = a * dot * dz - g * dvz;
            // H_ii contribution = + (a r r^T - g I) (v_i - v_j)
            out[3 * i] += ox; out[3 * i + 1] += oy; out[3 * i + 2] += oz;
            out[3 * j] -= ox; out[3 * j + 1] -= oy; out[3 * j + 2] -= oz;
        }
    }

    void compute_hessian_dense(double *H) {
        check_verlet();
        int dim = 3 * N;
        std::memset(H, 0, sizeof(double) * size_t(dim) * size_t(dim));
        size_t np = nl_i.size();
        for (size_t k = 0; k < np; ++k) {
            int i = nl_i[k], j = nl_j[k];
            double dx = mic(pos[3 * i] - pos[3 * j]);
            double dy = mic(pos[3 * i + 1] - pos[3 * j + 1]);
            double dz = mic(pos[3 * i + 2] - pos[3 * j + 2]);
            double r2 = dx * dx + dy * dy + dz * dz;
            double sij = pair_sigma(sigma[i], sigma[j]);
            if (r2 >= XC2 * sij * sij) continue;
            double u, g, a;
            pair_potential(r2, sij, u, g, a);
            double r[3] = {dx, dy, dz};
            double blk[3][3];
            for (int p = 0; p < 3; ++p)
                for (int q = 0; q < 3; ++q)
                    blk[p][q] = a * r[p] * r[q] - (p == q ? g : 0.0);
            int bi = 3 * i, bj = 3 * j;
            for (int p = 0; p < 3; ++p)
                for (int q = 0; q < 3; ++q) {
                    double val = blk[p][q];
                    H[size_t(bi + p) * dim + (bi + q)] += val;
                    H[size_t(bj + p) * dim + (bj + q)] += val;
                    H[size_t(bi + p) * dim + (bj + q)] -= val;
                    H[size_t(bj + p) * dim + (bi + q)] -= val;
                }
        }
    }

    int compute_hessian_coo(int *rows, int *cols, double *vals, int max_nnz) {
        check_verlet();
        int nnz = 0;
        // Accumulate diagonal 3x3 blocks
        std::vector<double> diag(9 * N, 0.0);
        size_t np = nl_i.size();
        for (size_t k = 0; k < np; ++k) {
            int i = nl_i[k], j = nl_j[k];
            double dx = mic(pos[3 * i] - pos[3 * j]);
            double dy = mic(pos[3 * i + 1] - pos[3 * j + 1]);
            double dz = mic(pos[3 * i + 2] - pos[3 * j + 2]);
            double r2 = dx * dx + dy * dy + dz * dz;
            double sij = pair_sigma(sigma[i], sigma[j]);
            if (r2 >= XC2 * sij * sij) continue;
            double u, g, a;
            pair_potential(r2, sij, u, g, a);
            double r[3] = {dx, dy, dz};
            for (int p = 0; p < 3; ++p)
                for (int q = 0; q < 3; ++q) {
                    double val = a * r[p] * r[q] - (p == q ? g : 0.0);
                    diag[9 * i + 3 * p + q] += val;
                    diag[9 * j + 3 * p + q] += val;
                    if (nnz + 2 > max_nnz) return -1;
                    rows[nnz] = 3 * i + p; cols[nnz] = 3 * j + q; vals[nnz] = -val; nnz++;
                    rows[nnz] = 3 * j + p; cols[nnz] = 3 * i + q; vals[nnz] = -val; nnz++;
                }
        }
        for (int i = 0; i < N; ++i)
            for (int p = 0; p < 3; ++p)
                for (int q = 0; q < 3; ++q) {
                    if (nnz + 1 > max_nnz) return -1;
                    rows[nnz] = 3 * i + p; cols[nnz] = 3 * i + q; vals[nnz] = diag[9 * i + 3 * p + q]; nnz++;
                }
        return nnz;
    }

    // Dimer saddle refinement using EXACT analytic Hessian-vector product
    // Returns 0 on convergence, negative on non-convergence.
    int dimer_polish(double *axis, double ftol, int max_steps,
                     double *out_curv, double *out_fnorm) {
        int dim = 3 * N;
        std::vector<double> n(axis, axis + dim);
        std::vector<double> hn(dim), g_rot(dim), theta(dim), f_eff(dim), v(dim, 0.0);

        auto normalize = [&](std::vector<double> &a) {
            double s = 0.0;
            for (double x : a) s += x * x;
            s = std::sqrt(s);
            if (s > 0.0) for (double &x : a) x /= s;
        };
        auto zero_com = [&](std::vector<double> &a) {
            double mx = 0, my = 0, mz = 0;
            for (int i = 0; i < N; ++i) { mx += a[3*i]; my += a[3*i+1]; mz += a[3*i+2]; }
            mx /= N; my /= N; mz /= N;
            for (int i = 0; i < N; ++i) { a[3*i] -= mx; a[3*i+1] -= my; a[3*i+2] -= mz; }
        };
        // Find lowest eigenvector using Lanczos/CG-like Rayleigh quotient minimization
        auto min_mode = [&](int n_rot) -> double {
            zero_com(n);
            normalize(n);
            double curv = 0.0;
            std::vector<double> pdir(dim, 0.0);
            double prev_gn2 = 0.0;
            for (int r = 0; r < n_rot; ++r) {
                hessian_vec(n.data(), hn.data());
                curv = 0.0;
                for (int k = 0; k < dim; ++k) curv += n[k] * hn[k];
                double gn2 = 0.0;
                for (int k = 0; k < dim; ++k) {
                    g_rot[k] = hn[k] - curv * n[k]; // gradient of Rayleigh quotient / 2
                    gn2 += g_rot[k] * g_rot[k];
                }
                if (gn2 < 1e-10) break;
                double beta_cg = (r == 0 || prev_gn2 < 1e-30) ? 0.0 : (gn2 / prev_gn2);
                double pdotn = 0.0;
                for (int k = 0; k < dim; ++k) {
                    pdir[k] = -g_rot[k] + beta_cg * pdir[k];
                    pdotn += pdir[k] * n[k];
                }
                double pnorm2 = 0.0;
                for (int k = 0; k < dim; ++k) {
                    pdir[k] -= pdotn * n[k];
                    pnorm2 += pdir[k] * pdir[k];
                }
                if (pnorm2 < 1e-30) break;
                double pn = std::sqrt(pnorm2);
                for (int k = 0; k < dim; ++k) theta[k] = pdir[k] / pn;
                // Exact 2D Rayleigh quotient minimization in span{n, theta}!
                std::vector<double> ht(dim);
                hessian_vec(theta.data(), ht.data());
                double c_tt = 0.0, c_nt = 0.0;
                for (int k = 0; k < dim; ++k) {
                    c_tt += theta[k] * ht[k];
                    c_nt += n[k] * ht[k];
                }
                double phi = 0.5 * std::atan2(2.0 * c_nt, curv - c_tt);
                // Pick the angle that minimizes curvature
                double cp = std::cos(phi), sp = std::sin(phi);
                double cand1 = curv * cp * cp + 2.0 * c_nt * cp * sp + c_tt * sp * sp;
                double phi2 = phi + 0.5 * M_PI;
                double cp2 = std::cos(phi2), sp2 = std::sin(phi2);
                double cand2 = curv * cp2 * cp2 + 2.0 * c_nt * cp2 * sp2 + c_tt * sp2 * sp2;
                if (cand2 < cand1) { cp = cp2; sp = sp2; curv = cand2; }
                else curv = cand1;
                for (int k = 0; k < dim; ++k) n[k] = cp * n[k] + sp * theta[k];
                zero_com(n);
                normalize(n);
                prev_gn2 = gn2;
            }
            return curv;
        };

        double dt = 0.015, dt_max = 0.05, dt_min = 1e-4;
        double alpha = 0.1, alpha0 = 0.1;
        int n_pos = 0;
        double curv = 0.0, fnorm = 0.0;

        for (int step = 0; step < max_steps; ++step) {
            compute_ef();
            double fn2 = 0.0;
            for (int k = 0; k < dim; ++k) fn2 += force[k] * force[k];
            fnorm = std::sqrt(fn2);
            int n_rot = (step == 0 || step % 20 == 0) ? 25 : 6;
            curv = min_mode(n_rot);
            if (fnorm < ftol && curv < -1e-6) {
                std::copy(n.begin(), n.end(), axis);
                if (out_curv) *out_curv = curv;
                if (out_fnorm) *out_fnorm = fnorm;
                return step;
            }
            double fdotn = 0.0;
            for (int k = 0; k < dim; ++k) fdotn += force[k] * n[k];
            if (curv >= 0.0) {
                // Outside negative-curvature region: move purely uphill along n
                for (int k = 0; k < dim; ++k) f_eff[k] = -fdotn * n[k];
            } else {
                for (int k = 0; k < dim; ++k) f_eff[k] = force[k] - 2.0 * fdotn * n[k];
            }
            double p = 0.0, v2 = 0.0, fe2 = 0.0;
            for (int k = 0; k < dim; ++k) {
                p += f_eff[k] * v[k];
                v2 += v[k] * v[k];
                fe2 += f_eff[k] * f_eff[k];
            }
            if (p > 0.0) {
                n_pos++;
                if (n_pos > 5) { dt = std::min(dt * 1.1, dt_max); alpha *= 0.99; }
            } else {
                n_pos = 0; dt = std::max(dt * 0.5, dt_min); alpha = alpha0;
                std::fill(v.begin(), v.end(), 0.0);
            }
            double fen = std::sqrt(fe2), vn = std::sqrt(v2);
            if (fen > 0.0) {
                for (int k = 0; k < dim; ++k)
                    v[k] = (1.0 - alpha) * v[k] + alpha * (vn / fen) * f_eff[k];
            }
            double maxd = 0.0;
            for (int k = 0; k < dim; ++k) {
                v[k] += dt * f_eff[k];
                double d = std::fabs(dt * v[k]);
                if (d > maxd) maxd = d;
            }
            double scale = (maxd > 0.03) ? (0.03 / maxd) : 1.0;
            for (int i = 0; i < N; ++i)
                update_pos_and_img(i, scale * dt * v[3 * i], scale * dt * v[3 * i + 1], scale * dt * v[3 * i + 2]);
        }
        std::copy(n.begin(), n.end(), axis);
        if (out_curv) *out_curv = curv;
        if (out_fnorm) *out_fnorm = fnorm;
        return -max_steps;
    }

    // Run CI-NEB between r_start and r_end (unwrapped-aligned to r_start).
    // images is M * 3N output array. energies is M output array.
    // Returns index of highest image (or -1 if not converged; -2-m if intermediate minimum found).
    int run_cineb(const double *r_start, const double *r_end, int M,
                  double k_spring, double ftol, int max_steps, int climb_start,
                  double *images, double *energies, double *max_f_out) {
        int dim = 3 * N;
        // Build MIC-aligned end relative to start, remove COM shift
        std::vector<double> dvec(dim);
        double mx = 0, my = 0, mz = 0;
        for (int i = 0; i < N; ++i) {
            double dx = mic(r_end[3 * i] - r_start[3 * i]);
            double dy = mic(r_end[3 * i + 1] - r_start[3 * i + 1]);
            double dz = mic(r_end[3 * i + 2] - r_start[3 * i + 2]);
            dvec[3 * i] = dx; dvec[3 * i + 1] = dy; dvec[3 * i + 2] = dz;
            mx += dx; my += dy; mz += dz;
        }
        mx /= N; my /= N; mz /= N;
        for (int i = 0; i < N; ++i) {
            dvec[3 * i] -= mx; dvec[3 * i + 1] -= my; dvec[3 * i + 2] -= mz;
        }
        for (int m = 0; m < M; ++m) {
            double frac = double(m) / (M - 1);
            for (int k = 0; k < dim; ++k)
                images[size_t(m) * dim + k] = r_start[k] + frac * dvec[k];
        }

        std::vector<double> saved_pos = pos;
        std::vector<int> saved_img = img;
        std::vector<double> forces(size_t(M) * dim, 0.0);
        std::vector<double> neb_f(size_t(M) * dim, 0.0);
        std::vector<double> v(size_t(M) * dim, 0.0);
        std::vector<double> tang(dim), dm(dim), dp(dim);

        // Exact per-image Verlet lists (rebuilt only when image m drifts > 0.48*skin)
        struct ImgNL {
            std::vector<int> ni, nj;
            std::vector<double> inv_s2;
            std::vector<double> ref;
            bool valid = false;
        };
        std::vector<ImgNL> inls(M);
        const double thresh2 = (0.48 * skin) * (0.48 * skin);
        auto eval_all = [&]() {
            const double L_ = L, hL_ = halfL;
            for (int m = 0; m < M; ++m) {
                const double *rm = &images[size_t(m) * dim];
                for (int k = 0; k < dim; ++k) pos[k] = wrap(rm[k]);
                bool need_rebuild = !inls[m].valid;
                if (!need_rebuild) {
                    const double *rf = inls[m].ref.data();
                    for (int i = 0; i < N; ++i) {
                        double dx = pos[3*i] - rf[3*i]; if (dx > hL_) dx -= L_; else if (dx < -hL_) dx += L_;
                        double dy = pos[3*i+1] - rf[3*i+1]; if (dy > hL_) dy -= L_; else if (dy < -hL_) dy += L_;
                        double dz = pos[3*i+2] - rf[3*i+2]; if (dz > hL_) dz -= L_; else if (dz < -hL_) dz += L_;
                        if (dx*dx + dy*dy + dz*dz > thresh2) { need_rebuild = true; break; }
                    }
                }
                if (need_rebuild) {
                    build_verlet();
                    inls[m].ni = nl_i;
                    inls[m].nj = nl_j;
                    inls[m].inv_s2 = nl_inv_sij2;
                    inls[m].ref = pos;
                    inls[m].valid = true;
                }
                for (int i = 0; i < N; ++i) {
                    px[i] = pos[3*i]; py[i] = pos[3*i+1]; pz[i] = pos[3*i+2];
                    fx_s[i] = 0.0; fy_s[i] = 0.0; fz_s[i] = 0.0;
                }
                const int np = int(inls[m].ni.size());
                const int * __restrict__ pi = inls[m].ni.data();
                const int * __restrict__ pj = inls[m].nj.data();
                const double * __restrict__ pinv = inls[m].inv_s2.data();
                double etot = 0.0;
                for (int k = 0; k < np; ++k) {
                    int i = pi[k], j = pj[k];
                    double dx = px[i] - px[j]; if (dx > hL_) dx -= L_; else if (dx < -hL_) dx += L_;
                    double dy = py[i] - py[j]; if (dy > hL_) dy -= L_; else if (dy < -hL_) dy += L_;
                    double dz = pz[i] - pz[j]; if (dz > hL_) dz -= L_; else if (dz < -hL_) dz += L_;
                    double inv_s2 = pinv[k];
                    double x2 = (dx*dx + dy*dy + dz*dz) * inv_s2;
                    if (x2 >= XC2) continue;
                    double ix2 = 1.0 / x2;
                    double ix4 = ix2 * ix2;
                    double ix10 = ix4 * ix4 * ix2;
                    double ix12 = ix10 * ix2;
                    etot += ix10 + C0 + x2 * (C2 + x2 * (C4 + x2 * C6));
                    double g = (10.0 * ix12 - 2.0 * C2 - x2 * (4.0 * C4 + 6.0 * C6 * x2)) * inv_s2;
                    double dfx = g*dx, dfy = g*dy, dfz = g*dz;
                    fx_s[i] += dfx; fy_s[i] += dfy; fz_s[i] += dfz;
                    fx_s[j] -= dfx; fy_s[j] -= dfy; fz_s[j] -= dfz;
                }
                energies[m] = etot;
                double *fm = &forces[size_t(m) * dim];
                for (int i = 0; i < N; ++i) {
                    fm[3*i] = fx_s[i]; fm[3*i+1] = fy_s[i]; fm[3*i+2] = fz_s[i];
                }
            }
        };

        eval_all();
        double dt = 0.02, dt_max = 0.06, dt_min = 1e-4;
        double alpha = 0.1, alpha0 = 0.1;
        int n_pos = 0;
        int i_max = 1;
        double max_f = 0.0;
        bool converged = false;

        for (int step = 0; step < max_steps; ++step) {
            i_max = 1;
            for (int m = 2; m < M - 1; ++m)
                if (energies[m] > energies[i_max]) i_max = m;
            bool do_climb = (step >= climb_start);
            double fn2_tot = 0.0, v2_tot = 0.0, p_tot = 0.0;
            max_f = 0.0;

            for (int m = 1; m < M - 1; ++m) {
                double *rm = &images[size_t(m) * dim];
                double *rm_prev = &images[size_t(m - 1) * dim];
                double *rm_next = &images[size_t(m + 1) * dim];
                double dp2 = 0.0, dm2 = 0.0;
                for (int k = 0; k < dim; ++k) {
                    dp[k] = rm_next[k] - rm[k];
                    dm[k] = rm[k] - rm_prev[k];
                    dp2 += dp[k] * dp[k];
                    dm2 += dm[k] * dm[k];
                }
                double em = energies[m], eprev = energies[m - 1], enext = energies[m + 1];
                if (enext > em && em > eprev) {
                    std::copy(dp.begin(), dp.end(), tang.begin());
                } else if (enext < em && em < eprev) {
                    std::copy(dm.begin(), dm.end(), tang.begin());
                } else {
                    double dEmax = std::max(std::fabs(enext - em), std::fabs(eprev - em));
                    double dEmin = std::min(std::fabs(enext - em), std::fabs(eprev - em));
                    if (enext > eprev) {
                        for (int k = 0; k < dim; ++k) tang[k] = dp[k] * dEmax + dm[k] * dEmin;
                    } else {
                        for (int k = 0; k < dim; ++k) tang[k] = dp[k] * dEmin + dm[k] * dEmax;
                    }
                }
                double tn = 0.0;
                for (int k = 0; k < dim; ++k) tn += tang[k] * tang[k];
                tn = std::sqrt(tn);
                if (tn > 1e-14) for (int k = 0; k < dim; ++k) tang[k] /= tn;

                double *fm = &forces[size_t(m) * dim];
                double *nf = &neb_f[size_t(m) * dim];
                double fpar = 0.0;
                for (int k = 0; k < dim; ++k) fpar += fm[k] * tang[k];
                double f_img2 = 0.0;
                if (do_climb && m == i_max) {
                    for (int k = 0; k < dim; ++k) {
                        nf[k] = fm[k] - 2.0 * fpar * tang[k];
                        f_img2 += nf[k] * nf[k];
                    }
                } else {
                    double fspr = k_spring * (std::sqrt(dp2) - std::sqrt(dm2));
                    for (int k = 0; k < dim; ++k) {
                        double fperp = fm[k] - fpar * tang[k];
                        nf[k] = fperp + fspr * tang[k];
                        f_img2 += fperp * fperp;
                    }
                }
                if (std::sqrt(f_img2) > max_f) max_f = std::sqrt(f_img2);
                double *vm = &v[size_t(m) * dim];
                for (int k = 0; k < dim; ++k) {
                    fn2_tot += nf[k] * nf[k];
                    v2_tot += vm[k] * vm[k];
                    p_tot += nf[k] * vm[k];
                }
            }

            if (do_climb && max_f < ftol) {
                converged = true;
                break;
            }
            if (p_tot > 0.0) {
                n_pos++;
                if (n_pos > 5) { dt = std::min(dt * 1.1, dt_max); alpha *= 0.99; }
            } else {
                n_pos = 0; dt = std::max(dt * 0.5, dt_min); alpha = alpha0;
                std::fill(v.begin(), v.end(), 0.0);
            }
            double fn = std::sqrt(fn2_tot), vn = std::sqrt(v2_tot);
            double maxd = 0.0;
            for (int m = 1; m < M - 1; ++m) {
                double *vm = &v[size_t(m) * dim];
                double *nf = &neb_f[size_t(m) * dim];
                if (fn > 0.0) {
                    for (int k = 0; k < dim; ++k)
                        vm[k] = (1.0 - alpha) * vm[k] + alpha * (vn / fn) * nf[k];
                }
                for (int k = 0; k < dim; ++k) {
                    vm[k] += dt * nf[k];
                    double d = std::fabs(dt * vm[k]);
                    if (d > maxd) maxd = d;
                }
            }
            double scale = (maxd > 0.04) ? (0.04 / maxd) : 1.0;
            for (int m = 1; m < M - 1; ++m) {
                double *rm = &images[size_t(m) * dim];
                double *vm = &v[size_t(m) * dim];
                for (int k = 0; k < dim; ++k) rm[k] += scale * dt * vm[k];
            }
            eval_all();
        }

        // In aseer_scan, save/restore nl_i/nl_j? No, keep nl_valid=false on exit
        pos = saved_pos;
        img = saved_img;
        nl_valid = false;
        compute_ef();
        if (max_f_out) *max_f_out = max_f;
        return converged ? i_max : -1;
    }

    // Run physical NVT MD for n_steps, sampling Q(t), MSD(t), and unwrapped trajectory at requested step indices
    void run_nvt_md(int n_steps, double dt, double T, double tau_T,
                    const int *sample_steps, int n_samples,
                    double *out_Q, double *out_msd, double *out_e, double *out_T,
                    double w_overlap, int reset_vel, int com_every) {
        if (reset_vel) draw_velocities(T);
        std::vector<double> r0(3 * N);
        for (int i = 0; i < N; ++i) {
            r0[3 * i]     = pos[3 * i]     + img[3 * i] * L;
            r0[3 * i + 1] = pos[3 * i + 1] + img[3 * i + 1] * L;
            r0[3 * i + 2] = pos[3 * i + 2] + img[3 * i + 2] * L;
        }
        double inv_w2 = 1.0 / (w_overlap * w_overlap);
        compute_ef();
        int si = 0;
        auto record = [&](int idx) {
            double qsum = 0.0, msd = 0.0;
            for (int i = 0; i < N; ++i) {
                double dx = (pos[3 * i]     + img[3 * i] * L)     - r0[3 * i];
                double dy = (pos[3 * i + 1] + img[3 * i + 1] * L) - r0[3 * i + 1];
                double dz = (pos[3 * i + 2] + img[3 * i + 2] * L) - r0[3 * i + 2];
                double d2 = dx * dx + dy * dy + dz * dz;
                qsum += std::exp(-d2 * inv_w2);
                msd += d2;
            }
            out_Q[idx] = qsum / N;
            out_msd[idx] = msd / N;
            out_e[idx] = energy / N;
            out_T[idx] = 2.0 * kinetic_energy() / (3.0 * N - 3.0);
        };
        while (si < n_samples && sample_steps[si] == 0) { record(si); si++; }
        double half_dt = 0.5 * dt;
        for (int step = 1; step <= n_steps; ++step) {
            for (int k = 0; k < 3 * N; ++k) vel[k] += half_dt * force[k];
            for (int i = 0; i < N; ++i)
                update_pos_and_img(i, dt * vel[3 * i], dt * vel[3 * i + 1], dt * vel[3 * i + 2]);
            bool want_samp = (si < n_samples && sample_steps[si] == step);
            compute_ef(want_samp);
            for (int k = 0; k < 3 * N; ++k) vel[k] += half_dt * force[k];
            bussi_thermostat(T, dt, tau_T);
            if (com_every > 0 && step % com_every == 0) remove_com_vel();
            while (si < n_samples && sample_steps[si] == step) { record(si); si++; }
        }
    }

    // Fast reheating MD until Q(t) < q_target (returns step index, or -1 if not reached)
    int run_md_until_q(int max_steps, double dt, double T, double tau_T,
                       double w_overlap, double q_target, int check_every, double *out_q_final) {
        draw_velocities(T);
        std::vector<double> r0(3 * N);
        for (int i = 0; i < N; ++i) {
            r0[3 * i]     = pos[3 * i]     + img[3 * i] * L;
            r0[3 * i + 1] = pos[3 * i + 1] + img[3 * i + 1] * L;
            r0[3 * i + 2] = pos[3 * i + 2] + img[3 * i + 2] * L;
        }
        double inv_w2 = 1.0 / (w_overlap * w_overlap);
        compute_ef();
        double half_dt = 0.5 * dt;
        double qval = 1.0;
        for (int step = 1; step <= max_steps; ++step) {
            for (int k = 0; k < 3 * N; ++k) vel[k] += half_dt * force[k];
            for (int i = 0; i < N; ++i)
                update_pos_and_img(i, dt * vel[3 * i], dt * vel[3 * i + 1], dt * vel[3 * i + 2]);
            compute_ef(false);
            for (int k = 0; k < 3 * N; ++k) vel[k] += half_dt * force[k];
            bussi_thermostat(T, dt, tau_T);
            if (step % 1000 == 0) remove_com_vel();
            if (step % check_every == 0) {
                double qsum = 0.0;
                for (int i = 0; i < N; ++i) {
                    double dx = (pos[3 * i]     + img[3 * i] * L)     - r0[3 * i];
                    double dy = (pos[3 * i + 1] + img[3 * i + 1] * L) - r0[3 * i + 1];
                    double dz = (pos[3 * i + 2] + img[3 * i + 2] * L) - r0[3 * i + 2];
                    qsum += std::exp(-(dx * dx + dy * dy + dz * dz) * inv_w2);
                }
                qval = qsum / N;
                if (qval <= q_target) {
                    if (out_q_final) *out_q_final = qval;
                    return step;
                }
            }
        }
        if (out_q_final) *out_q_final = qval;
        return -1;
    }

    // Umbrella Sampling NVT MD along either:
    //   mode=0: linear projection s = (r - r_ref) . t_hat   (COM-invariant since sum t_hat_i = 0)
    //   mode=1: smooth MEP path CV s(r), z(r) with particle weights w_i
    // Optional flat-bottom cage wall on particles with spec_mask[i] == 1:
    //   U_cage = 0.5 * k_cage * max(0, |r_i - r_ref_i| - r_cage)^2
    // Optional tube wall on z (mode=1 only): 0.5 * k_z * max(0, z - z_max)^2
    void run_umbrella_md(int n_eq, int n_prod, int sample_every,
                         double dt, double T, double tau_T,
                         int mode, const double *r_ref, const double *t_hat,
                         const double *path_imgs, const double *path_xi, int M_path,
                         const double *p_weights, double alpha_path,
                         double s0, double k_s,
                         double z_max, double k_z,
                         const int *spec_mask, double r_cage, double k_cage,
                         int reset_vel,
                         double *out_s, double *out_z, double *out_u,
                         double *out_r_avg, double *out_cage_hits) {
        int dim = 3 * N;
        if (reset_vel) draw_velocities(T);
        std::vector<double> disp(dim), w_exp(M_path), bf(dim, 0.0);
        double cur_s = 0.0, cur_z = 0.0, cur_gsn = 1.0;
        double cage_hits = 0.0;
        int n_avg = 0;
        if (out_r_avg) std::fill(out_r_avg, out_r_avg + dim, 0.0);

        auto eval_total = [&](bool need_e = false) {
            compute_ef(need_e);
            // Compute MIC displacements from r_ref (keeping unwrapped coherence via MIC relative to r_ref)
            for (int i = 0; i < N; ++i) {
                disp[3 * i]     = mic(pos[3 * i]     - r_ref[3 * i]);
                disp[3 * i + 1] = mic(pos[3 * i + 1] - r_ref[3 * i + 1]);
                disp[3 * i + 2] = mic(pos[3 * i + 2] - r_ref[3 * i + 2]);
            }
            // Subtract COM shift for path CV translation invariance
            if (mode == 1) {
                double mx = 0, my = 0, mz = 0;
                for (int i = 0; i < N; ++i) {
                    mx += disp[3 * i]; my += disp[3 * i + 1]; mz += disp[3 * i + 2];
                }
                mx /= N; my /= N; mz /= N;
                for (int i = 0; i < N; ++i) {
                    disp[3 * i] -= mx; disp[3 * i + 1] -= my; disp[3 * i + 2] -= mz;
                }
            }
            if (mode == 0) {
                double s = 0.0;
                for (int k = 0; k < dim; ++k) s += disp[k] * t_hat[k];
                cur_s = s; cur_z = 0.0;
                if (k_s > 0.0) {
                    double fs = -k_s * (s - s0);
                    for (int k = 0; k < dim; ++k) force[k] += fs * t_hat[k];
                }
            } else {
                // Path CV in displaced frame: path_imgs are stored as (r_m - r_ref) COM-removed!
                double dmin2 = 1e30;
                for (int m = 0; m < M_path; ++m) {
                    const double *pm = path_imgs + size_t(m) * dim;
                    double d2 = 0.0;
                    for (int i = 0; i < N; ++i) {
                        double wi = p_weights[i];
                        if (wi == 0.0) continue;
                        double dx = disp[3 * i]     - pm[3 * i];
                        double dy = disp[3 * i + 1] - pm[3 * i + 1];
                        double dz = disp[3 * i + 2] - pm[3 * i + 2];
                        d2 += wi * (dx * dx + dy * dy + dz * dz);
                    }
                    w_exp[m] = d2;
                    if (d2 < dmin2) dmin2 = d2;
                }
                double S = 0.0, num = 0.0;
                for (int m = 0; m < M_path; ++m) {
                    double e = std::exp(-alpha_path * (w_exp[m] - dmin2));
                    w_exp[m] = e;
                    S += e;
                    num += path_xi[m] * e;
                }
                double s = num / S;
                double z = dmin2 - std::log(S) / alpha_path;
                cur_s = s; cur_z = z;
                double c_s = (k_s > 0.0) ? (-k_s * (s - s0)) : 0.0;
                double c_z = (k_z > 0.0 && z > z_max) ? (-k_z * (z - z_max)) : 0.0;
                double invS = 1.0 / S;
                // Compute exact grad_s (for Fixman metric factor ||grad_s||!) and bias force
                double gsn2 = 0.0;
                double gmx = 0, gmy = 0, gmz = 0;
                double fmx = 0, fmy = 0, fmz = 0;
                if (c_s != 0.0 || c_z != 0.0 || out_u != nullptr) {
                    std::fill(bf.begin(), bf.end(), 0.0);
                    for (int i = 0; i < N; ++i) {
                        double wi = p_weights[i];
                        if (wi == 0.0) continue;
                        double gsx = 0, gsy = 0, gsz = 0;
                        double gzx = 0, gzy = 0, gzz = 0;
                        for (int m = 0; m < M_path; ++m) {
                            const double *pm = path_imgs + size_t(m) * dim;
                            double em = w_exp[m];
                            double rx = disp[3 * i]     - pm[3 * i];
                            double ry = disp[3 * i + 1] - pm[3 * i + 1];
                            double rz = disp[3 * i + 2] - pm[3 * i + 2];
                            double cs_m = em * (s - path_xi[m]);
                            gsx += cs_m * rx; gsy += cs_m * ry; gsz += cs_m * rz;
                            gzx += em * rx;   gzy += em * ry;   gzz += em * rz;
                        }
                        double gs_sc = 2.0 * alpha_path * wi * invS;
                        double gz_sc = 2.0 * wi * invS;
                        double gx = gs_sc * gsx, gy = gs_sc * gsy, gz = gs_sc * gsz;
                        gsn2 += gx * gx + gy * gy + gz * gz;
                        gmx += gx; gmy += gy; gmz += gz;
                        if (c_s != 0.0 || c_z != 0.0) {
                            bf[3 * i]     = c_s * gx + c_z * gz_sc * gzx;
                            bf[3 * i + 1] = c_s * gy + c_z * gz_sc * gzy;
                            bf[3 * i + 2] = c_s * gz + c_z * gz_sc * gzz;
                            fmx += bf[3 * i]; fmy += bf[3 * i + 1]; fmz += bf[3 * i + 2];
                        }
                    }
                    gsn2 -= (gmx * gmx + gmy * gmy + gmz * gmz) / N;
                    cur_gsn = std::sqrt(std::max(0.0, gsn2));
                    if (c_s != 0.0 || c_z != 0.0) {
                        fmx /= N; fmy /= N; fmz /= N;
                        for (int i = 0; i < N; ++i) {
                            force[3 * i]     += bf[3 * i]     - fmx;
                            force[3 * i + 1] += bf[3 * i + 1] - fmy;
                            force[3 * i + 2] += bf[3 * i + 2] - fmz;
                        }
                    }
                }
            }
            if (spec_mask && k_cage > 0.0) {
                // Use raw MIC displacement relative to r_ref (or COM-removed for mode=1)
                double r_c2 = r_cage * r_cage;
                for (int i = 0; i < N; ++i) {
                    if (!spec_mask[i]) continue;
                    double dx = mic(pos[3 * i]     - r_ref[3 * i]);
                    double dy = mic(pos[3 * i + 1] - r_ref[3 * i + 1]);
                    double dz = mic(pos[3 * i + 2] - r_ref[3 * i + 2]);
                    double d2 = dx * dx + dy * dy + dz * dz;
                    if (d2 > r_c2) {
                        double d = std::sqrt(d2);
                        double fc = -k_cage * (d - r_cage) / d;
                        force[3 * i]     += fc * dx;
                        force[3 * i + 1] += fc * dy;
                        force[3 * i + 2] += fc * dz;
                    }
                }
            }
        };

        eval_total();
        double half_dt = 0.5 * dt;
        int n_tot = n_eq + n_prod;
        int out_idx = 0;
        for (int step = 1; step <= n_tot; ++step) {
            for (int k = 0; k < dim; ++k) vel[k] += half_dt * force[k];
            for (int i = 0; i < N; ++i)
                update_pos_and_img(i, dt * vel[3 * i], dt * vel[3 * i + 1], dt * vel[3 * i + 2]);
            bool want_samp = (step > n_eq && (step - n_eq) % sample_every == 0);
            eval_total(want_samp && (out_u != nullptr));
            for (int k = 0; k < dim; ++k) vel[k] += half_dt * force[k];
            bussi_thermostat(T, dt, tau_T);
            if (step % 500 == 0 && !(spec_mask && k_cage > 0.0)) remove_com_vel();
            if (want_samp) {
                if (out_s) out_s[out_idx] = cur_s;
                if (out_z) out_z[out_idx] = cur_z;
                if (out_u) out_u[out_idx] = (mode == 1) ? cur_gsn : energy;
                out_idx++;
                if (out_r_avg) {
                    for (int i = 0; i < N; ++i) {
                        out_r_avg[3 * i]     += mic(pos[3 * i]     - r_ref[3 * i]);
                        out_r_avg[3 * i + 1] += mic(pos[3 * i + 1] - r_ref[3 * i + 1]);
                        out_r_avg[3 * i + 2] += mic(pos[3 * i + 2] - r_ref[3 * i + 2]);
                    }
                    n_avg++;
                }
                if (spec_mask && k_cage > 0.0) {
                    int hits = 0;
                    for (int i = 0; i < N; ++i) {
                        if (!spec_mask[i]) continue;
                        double dx = mic(pos[3 * i]     - r_ref[3 * i]);
                        double dy = mic(pos[3 * i + 1] - r_ref[3 * i + 1]);
                        double dz = mic(pos[3 * i + 2] - r_ref[3 * i + 2]);
                        if (dx * dx + dy * dy + dz * dz > r_cage * r_cage) hits++;
                    }
                    cage_hits += hits;
                }
            }
        }
        if (out_r_avg && n_avg > 0) {
            double inv_n = 1.0 / n_avg;
            for (int k = 0; k < dim; ++k) out_r_avg[k] *= inv_n;
        }
        if (out_cage_hits) *out_cage_hits = (out_idx > 0) ? (cage_hits / out_idx) : 0.0;
    }

    // Bennett-Chandler reactive flux trajectory from current pos:
    // Draws MB velocities at T, computes s(0) and sdot(0) = v . t_hat, runs n_steps unbiased NVT (or NVE),
    // records s(t) at every sample_every steps.
    void run_bc_traj(int n_steps, int sample_every, double dt, double T, double tau_T,
                     const double *r_ref, const double *t_hat,
                     double *out_s0_dot, double *out_s_t) {
        int dim = 3 * N;
        draw_velocities(T);
        double sdot0 = 0.0;
        for (int k = 0; k < dim; ++k) sdot0 += vel[k] * t_hat[k];
        *out_s0_dot = sdot0;
        compute_ef();
        double half_dt = 0.5 * dt;
        int oi = 0;
        for (int step = 1; step <= n_steps; ++step) {
            for (int k = 0; k < dim; ++k) vel[k] += half_dt * force[k];
            for (int i = 0; i < N; ++i)
                update_pos_and_img(i, dt * vel[3 * i], dt * vel[3 * i + 1], dt * vel[3 * i + 2]);
            compute_ef();
            for (int k = 0; k < dim; ++k) vel[k] += half_dt * force[k];
            if (tau_T > 0.0) bussi_thermostat(T, dt, tau_T);
            if (step % sample_every == 0) {
                double s = 0.0;
                for (int i = 0; i < N; ++i) {
                    s += mic(pos[3 * i]     - r_ref[3 * i]) * t_hat[3 * i]
                       + mic(pos[3 * i + 1] - r_ref[3 * i + 1]) * t_hat[3 * i + 1]
                       + mic(pos[3 * i + 2] - r_ref[3 * i + 2]) * t_hat[3 * i + 2];
                }
                out_s_t[oi++] = s;
            }
        }
    }

    // ASEER single-pair scan starting from reference IS r0 (already stored in pos!).
    // Returns number of unique newly discovered ISs (up to max_out).
    // out_pos: max_out * 3N, out_pair_idx: max_out
    int aseer_scan(const int *pairs_a, const int *pairs_b, int n_pairs,
                   double k_spr, double d_dr, double dr_max,
                   double ftol, double disp_thresh, int max_out,
                   double *out_pos, int *out_pair_idx) {
        int dim = 3 * N;
        std::vector<double> r0 = pos;
        std::vector<int> img0 = img;
        int n_found = 0;
        std::vector<double> prev_is; // flattened found ISs (aligned relative to r0)
        std::vector<double> cand(dim);

        for (int p = 0; p < n_pairs && n_found < max_out; ++p) {
            int a = pairs_a[p], b = pairs_b[p];
            pos = r0; img = img0; nl_valid = false;
            double dx0 = mic(r0[3 * a] - r0[3 * b]);
            double dy0 = mic(r0[3 * a + 1] - r0[3 * b + 1]);
            double dz0 = mic(r0[3 * a + 2] - r0[3 * b + 2]);
            double rab0 = std::sqrt(dx0 * dx0 + dy0 * dy0 + dz0 * dz0);

            double f_prev = 0.0;
            bool triggered = false;
            int n_steps = int(dr_max / d_dr);
            for (int st = 1; st <= n_steps; ++st) {
                double dr = st * d_dr;
                fire_minimize(ftol * 100.0, 220, a, b, k_spr, rab0 + dr);
                double dx = mic(pos[3 * a] - pos[3 * b]);
                double dy = mic(pos[3 * a + 1] - pos[3 * b + 1]);
                double dz = mic(pos[3 * a + 2] - pos[3 * b + 2]);
                double r = std::sqrt(dx * dx + dy * dy + dz * dz);
                double f_spr = 2.0 * k_spr * ((rab0 + dr) - r);
                // Detect plastic drop or check periodically
                if (st > 1 && (f_spr < f_prev - 0.15 || st % 8 == 0)) {
                    std::vector<double> snap_pos = pos;
                    std::vector<int> snap_img = img;
                    fire_minimize(ftol, 1200);
                    // Compute COM-removed MIC distance from r0
                    double mx = 0, my = 0, mz = 0;
                    for (int i = 0; i < N; ++i) {
                        cand[3 * i]     = mic(pos[3 * i]     - r0[3 * i]);
                        cand[3 * i + 1] = mic(pos[3 * i + 1] - r0[3 * i + 1]);
                        cand[3 * i + 2] = mic(pos[3 * i + 2] - r0[3 * i + 2]);
                        mx += cand[3 * i]; my += cand[3 * i + 1]; mz += cand[3 * i + 2];
                    }
                    mx /= N; my /= N; mz /= N;
                    double d2 = 0.0;
                    for (int i = 0; i < N; ++i) {
                        cand[3 * i] -= mx; cand[3 * i + 1] -= my; cand[3 * i + 2] -= mz;
                        d2 += cand[3 * i] * cand[3 * i] + cand[3 * i + 1] * cand[3 * i + 1] + cand[3 * i + 2] * cand[3 * i + 2];
                    }
                    if (std::sqrt(d2) > disp_thresh) {
                        // Check uniqueness against already discovered ISs
                        bool dup = false;
                        for (int q = 0; q < n_found; ++q) {
                            const double *prev = &prev_is[size_t(q) * dim];
                            double dd2 = 0.0;
                            for (int k = 0; k < dim; ++k) {
                                double d = cand[k] - prev[k];
                                dd2 += d * d;
                            }
                            if (dd2 < 0.01) { dup = true; break; }
                        }
                        if (!dup) {
                            for (int k = 0; k < dim; ++k)
                                out_pos[size_t(n_found) * dim + k] = r0[k] + cand[k];
                            out_pair_idx[n_found] = p;
                            prev_is.insert(prev_is.end(), cand.begin(), cand.end());
                            n_found++;
                        }
                        triggered = true;
                        break;
                    }
                    pos = snap_pos; img = snap_img; nl_valid = false;
                }
                f_prev = f_spr;
            }
            (void)triggered;
        }
        pos = r0; img = img0; nl_valid = false;
        compute_ef();
        return n_found;
    }
};

} // namespace

extern "C" {

void *sys_create(int N, double rho, uint64_t seed) {
    return new PolyIPLSystem(N, rho, seed);
}

void sys_destroy(void *ptr) {
    delete static_cast<PolyIPLSystem *>(ptr);
}

double sys_get_L(void *ptr) {
    return static_cast<PolyIPLSystem *>(ptr)->L;
}

void sys_get_sigma(void *ptr, double *out) {
    auto *s = static_cast<PolyIPLSystem *>(ptr);
    std::copy(s->sigma.begin(), s->sigma.end(), out);
}

void sys_set_sigma(void *ptr, const double *in) {
    auto *s = static_cast<PolyIPLSystem *>(ptr);
    std::copy(in, in + s->N, s->sigma.begin());
    s->nl_valid = false;
}

void sys_get_pos(void *ptr, double *out) {
    auto *s = static_cast<PolyIPLSystem *>(ptr);
    std::copy(s->pos.begin(), s->pos.end(), out);
}

void sys_set_pos(void *ptr, const double *in) {
    auto *s = static_cast<PolyIPLSystem *>(ptr);
    for (int i = 0; i < 3 * s->N; ++i) {
        s->pos[i] = s->wrap(in[i]);
        s->img[i] = 0;
    }
    s->nl_valid = false;
}

void sys_get_force(void *ptr, double *out) {
    auto *s = static_cast<PolyIPLSystem *>(ptr);
    s->compute_ef();
    std::copy(s->force.begin(), s->force.end(), out);
}

double sys_get_energy(void *ptr) {
    auto *s = static_cast<PolyIPLSystem *>(ptr);
    s->compute_ef();
    return s->energy;
}

double sys_get_virial(void *ptr) {
    auto *s = static_cast<PolyIPLSystem *>(ptr);
    s->compute_ef();
    return s->virial;
}

void sys_swap_mc(void *ptr, int n_sweeps, double T, double p_swap, int adapt_sweeps,
                 double *out_acc_tr, double *out_acc_sw) {
    static_cast<PolyIPLSystem *>(ptr)->swap_mc(n_sweeps, T, p_swap, adapt_sweeps, out_acc_tr, out_acc_sw);
}

int sys_fire_min(void *ptr, double ftol, int max_steps) {
    return static_cast<PolyIPLSystem *>(ptr)->fire_minimize(ftol, max_steps);
}

void sys_hessian_dense(void *ptr, double *H) {
    static_cast<PolyIPLSystem *>(ptr)->compute_hessian_dense(H);
}

int sys_hessian_coo(void *ptr, int *rows, int *cols, double *vals, int max_nnz) {
    return static_cast<PolyIPLSystem *>(ptr)->compute_hessian_coo(rows, cols, vals, max_nnz);
}

void sys_hessian_vec(void *ptr, const double *vec, double *out) {
    static_cast<PolyIPLSystem *>(ptr)->hessian_vec(vec, out);
}

int sys_dimer_polish(void *ptr, double *axis, double ftol, int max_steps,
                     double *out_curv, double *out_fnorm) {
    return static_cast<PolyIPLSystem *>(ptr)->dimer_polish(axis, ftol, max_steps, out_curv, out_fnorm);
}

int sys_run_cineb(void *ptr, const double *r_start, const double *r_end, int M,
                  double k_spring, double ftol, int max_steps, int climb_start,
                  double *images, double *energies, double *max_f_out) {
    return static_cast<PolyIPLSystem *>(ptr)->run_cineb(
        r_start, r_end, M, k_spring, ftol, max_steps, climb_start, images, energies, max_f_out);
}

void sys_run_nvt_md(void *ptr, int n_steps, double dt, double T, double tau_T,
                    const int *sample_steps, int n_samples,
                    double *out_Q, double *out_msd, double *out_e, double *out_T,
                    double w_overlap, int reset_vel, int com_every) {
    static_cast<PolyIPLSystem *>(ptr)->run_nvt_md(
        n_steps, dt, T, tau_T, sample_steps, n_samples, out_Q, out_msd, out_e, out_T,
        w_overlap, reset_vel, com_every);
}

int sys_run_md_until_q(void *ptr, int max_steps, double dt, double T, double tau_T,
                       double w_overlap, double q_target, int check_every, double *out_q_final) {
    return static_cast<PolyIPLSystem *>(ptr)->run_md_until_q(
        max_steps, dt, T, tau_T, w_overlap, q_target, check_every, out_q_final);
}

void sys_run_umbrella_md(void *ptr, int n_eq, int n_prod, int sample_every,
                         double dt, double T, double tau_T,
                         int mode, const double *r_ref, const double *t_hat,
                         const double *path_imgs, const double *path_xi, int M_path,
                         const double *p_weights, double alpha_path,
                         double s0, double k_s,
                         double z_max, double k_z,
                         const int *spec_mask, double r_cage, double k_cage,
                         int reset_vel,
                         double *out_s, double *out_z, double *out_u,
                         double *out_r_avg, double *out_cage_hits) {
    static_cast<PolyIPLSystem *>(ptr)->run_umbrella_md(
        n_eq, n_prod, sample_every, dt, T, tau_T, mode, r_ref, t_hat,
        path_imgs, path_xi, M_path, p_weights, alpha_path, s0, k_s,
        z_max, k_z, spec_mask, r_cage, k_cage, reset_vel,
        out_s, out_z, out_u, out_r_avg, out_cage_hits);
}

void sys_run_bc_traj(void *ptr, int n_steps, int sample_every, double dt, double T, double tau_T,
                     const double *r_ref, const double *t_hat,
                     double *out_s0_dot, double *out_s_t) {
    static_cast<PolyIPLSystem *>(ptr)->run_bc_traj(
        n_steps, sample_every, dt, T, tau_T, r_ref, t_hat, out_s0_dot, out_s_t);
}

int sys_aseer_scan(void *ptr, const int *pairs_a, const int *pairs_b, int n_pairs,
                   double k_spr, double d_dr, double dr_max,
                   double ftol, double disp_thresh, int max_out,
                   double *out_pos, int *out_pair_idx) {
    return static_cast<PolyIPLSystem *>(ptr)->aseer_scan(
        pairs_a, pairs_b, n_pairs, k_spr, d_dr, dr_max, ftol, disp_thresh, max_out,
        out_pos, out_pair_idx);
}

} // extern "C"
