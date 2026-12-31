// Fast C++17 3D Ewald-Summed Metropolis Monte Carlo for Restricted Primitive Model (RPM)
// Supports:
//   Mode 1: Bulk 3D cubic periodic Ewald MC -> g_++(r), g_--(r), g_+-(r), g_qq(r), S_qq(k)
//   Mode 2: Slit-pore 3D EW3DC (Yeh-Berkowitz 1999 slab-corrected Ewald) between two
//           uniformly charged hard walls at z = 0 and z = D (Canonical OR Grand-Canonical!)
//           -> density profiles rho_+(z), rho_-(z), exact contact-theorem disjoining pressure.
//
// Compile: g++ -O3 -march=native -std=c++17 mc_rpm_ewald.cpp -o mc_rpm_ewald -lm
// Single-threaded per process; run independent replicas/state points across allocated cores.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <algorithm>
#include <random>

static constexpr double PI = 3.1415926535897932384626433832795;

struct KVec {
    double kx, ky, kz;
    double coeff; // (4*pi / V) * exp(-k^2 / (4*alpha^2)) / k^2
    int nx, ny, nz;
    int k2_int;
};

// Fast separable complex exponentials for Ewald k-space: only 3 sin/cos calls per particle!
struct TrigTable {
    int mx, my, mz;
    std::vector<double> cx, sx, cy, sy, cz, sz; // indexed by n + m (for n in [-m, m])
    void init(int mx_, int my_, int mz_) {
        mx = mx_; my = my_; mz = mz_;
        cx.resize(2 * mx + 1); sx.resize(2 * mx + 1);
        cy.resize(2 * my + 1); sy.resize(2 * my + 1);
        cz.resize(2 * mz + 1); sz.resize(2 * mz + 1);
    }
    static inline void fill1d(int m, double theta, std::vector<double>& c, std::vector<double>& s) {
        c[m] = 1.0; s[m] = 0.0;
        double c1 = std::cos(theta), s1 = std::sin(theta);
        for (int n = 1; n <= m; ++n) {
            double cn = c[m + n - 1] * c1 - s[m + n - 1] * s1;
            double sn = s[m + n - 1] * c1 + c[m + n - 1] * s1;
            c[m + n] = cn;  s[m + n] = sn;
            c[m - n] = cn;  s[m - n] = -sn;
        }
    }
    inline void compute(double tx, double ty, double tz) {
        fill1d(mx, tx, cx, sx);
        fill1d(my, ty, cy, sy);
        fill1d(mz, tz, cz, sz);
    }
    inline void eval(int nx, int ny, int nz, double& c_out, double& s_out) const {
        double c1 = cx[mx + nx], s1 = sx[mx + nx];
        double c2 = cy[my + ny], s2 = sy[my + ny];
        double c3 = cz[mz + nz], s3 = sz[mz + nz];
        double c12 = c1 * c2 - s1 * s2;
        double s12 = s1 * c2 + c1 * s2;
        c_out = c12 * c3 - s12 * s3;
        s_out = s12 * c3 + c12 * s3;
    }
};

struct BulkMC {
    int N;
    double L, invL, halfL, V;
    double gamma_B;
    double alpha, rcut, rcut2;
    int kmax;
    std::vector<double> x, y, z;
    std::vector<int> q; // +1 or -1
    std::vector<KVec> kvecs;
    std::vector<double> sk_re, sk_im; // sum_j q_j cos(k.r_j), sin(k.r_j)
    TrigTable trig_o, trig_n;
    std::mt19937_64 rng;

    BulkMC(int N_, double rho_star, double gamma_B_, uint64_t seed)
        : N(N_), gamma_B(gamma_B_), x(N_), y(N_), z(N_), q(N_), rng(seed) {
        V = N / rho_star;
        L = std::cbrt(V);
        invL = 1.0 / L;
        halfL = 0.5 * L;
        rcut = std::min(halfL - 1e-6, std::max(3.5, std::min(4.8, 0.45 * L)));
        rcut2 = rcut * rcut;
        // Standard Ewald splitting: erfc(3.0) = 2.2e-5, exp(-3.2^2) = 3.5e-5
        alpha = 3.0 / rcut;
        double kcut = 2.0 * alpha * 3.2;
        kmax = std::max(5, (int)std::ceil(kcut * L / (2.0 * PI)));
        if (kmax > 10) kmax = 10;
        double kcut2 = kcut * kcut;

        for (int i = 0; i < N; ++i) q[i] = (i < N / 2) ? 1 : -1;

        // Build half-space k-vectors (first nonzero index > 0)
        double twopiL = 2.0 * PI / L;
        double inv4a2 = 1.0 / (4.0 * alpha * alpha);
        for (int nx = 0; nx <= kmax; ++nx) {
            for (int ny = (nx == 0 ? 0 : -kmax); ny <= kmax; ++ny) {
                for (int nz = (nx == 0 && ny == 0 ? 1 : -kmax); nz <= kmax; ++nz) {
                    int n2 = nx * nx + ny * ny + nz * nz;
                    double kx = nx * twopiL, ky = ny * twopiL, kz = nz * twopiL;
                    double k2 = kx * kx + ky * ky + kz * kz;
                    if (k2 > kcut2) continue;
                    // Factor 2 for half-space symmetry (+k and -k), times 1/2 in Ewald energy = 1
                    double c = (4.0 * PI / V) * std::exp(-k2 * inv4a2) / k2;
                    kvecs.push_back({kx, ky, kz, c, nx, ny, nz, n2});
                }
            }
        }
        sk_re.assign(kvecs.size(), 0.0);
        sk_im.assign(kvecs.size(), 0.0);
        trig_o.init(kmax, kmax, kmax);
        trig_n.init(kmax, kmax, kmax);

        init_lattice();
        compute_sk();
    }

    inline double min_img(double d) const {
        if (d > halfL) d -= L;
        else if (d < -halfL) d += L;
        return d;
    }

    void init_lattice() {
        int m = (int)std::ceil(std::cbrt((double)N));
        double sp = L / m;
        // Ensure non-overlapping lattice (if sp < 1.0, perturb/check)
        if (sp < 1.001) {
            // FCC lattice has 4 particles per cell, min dist = a_cell / sqrt(2)
            int mf = (int)std::ceil(std::cbrt(N / 4.0));
            double ac = L / mf;
            double basis[4][3] = {{0,0,0},{0.5,0.5,0},{0.5,0,0.5},{0,0.5,0.5}};
            int idx = 0;
            for (int ix = 0; ix < mf && idx < N; ++ix)
                for (int iy = 0; iy < mf && idx < N; ++iy)
                    for (int iz = 0; iz < mf && idx < N; ++iz)
                        for (int b = 0; b < 4 && idx < N; ++b) {
                            x[idx] = (ix + basis[b][0]) * ac;
                            y[idx] = (iy + basis[b][1]) * ac;
                            z[idx] = (iz + basis[b][2]) * ac;
                            q[idx] = ((ix + iy + iz + b) % 2 == 0) ? 1 : -1;
                            idx++;
                        }
            // Fix exact electroneutrality
            int sumq = 0;
            for (int i = 0; i < N; ++i) sumq += q[i];
            for (int i = 0; i < N && sumq != 0; ++i) {
                if (sumq > 0 && q[i] == 1) { q[i] = -1; sumq -= 2; }
                else if (sumq < 0 && q[i] == -1) { q[i] = 1; sumq += 2; }
            }
            return;
        }
        int idx = 0;
        for (int ix = 0; ix < m && idx < N; ++ix)
            for (int iy = 0; iy < m && idx < N; ++iy)
                for (int iz = 0; iz < m && idx < N; ++iz) {
                    x[idx] = (ix + 0.5) * sp;
                    y[idx] = (iy + 0.5) * sp;
                    z[idx] = (iz + 0.5) * sp;
                    q[idx] = ((ix + iy + iz) % 2 == 0) ? 1 : -1;
                    idx++;
                }
        int sumq = 0;
        for (int i = 0; i < N; ++i) sumq += q[i];
        for (int i = 0; i < N && sumq != 0; ++i) {
            if (sumq > 0 && q[i] == 1) { q[i] = -1; sumq -= 2; }
            else if (sumq < 0 && q[i] == -1) { q[i] = 1; sumq += 2; }
        }
    }

    void compute_sk() {
        int nk = (int)kvecs.size();
        for (int m = 0; m < nk; ++m) {
            double re = 0.0, im = 0.0;
            const auto& kv = kvecs[m];
            for (int i = 0; i < N; ++i) {
                double ph = kv.kx * x[i] + kv.ky * y[i] + kv.kz * z[i];
                re += q[i] * std::cos(ph);
                im += q[i] * std::sin(ph);
            }
            sk_re[m] = re;
            sk_im[m] = im;
        }
    }

    // Attempt one single-particle displacement move; returns true if accepted
    bool trial_move(double disp, std::vector<double>& d_re, std::vector<double>& d_im) {
        std::uniform_int_distribution<int> idist(0, N - 1);
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        int i = idist(rng);
        double xo = x[i], yo = y[i], zo = z[i];
        double xn = xo + disp * (2.0 * u01(rng) - 1.0);
        double yn = yo + disp * (2.0 * u01(rng) - 1.0);
        double zn = zo + disp * (2.0 * u01(rng) - 1.0);
        if (xn >= L) xn -= L; else if (xn < 0.0) xn += L;
        if (yn >= L) yn -= L; else if (yn < 0.0) yn += L;
        if (zn >= L) zn -= L; else if (zn < 0.0) zn += L;

        int qi = q[i];
        double dU_real = 0.0;
        for (int j = 0; j < N; ++j) {
            if (j == i) continue;
            double dxn = min_img(xn - x[j]);
            double dyn = min_img(yn - y[j]);
            double dzn = min_img(zn - z[j]);
            double rn2 = dxn * dxn + dyn * dyn + dzn * dzn;
            if (rn2 < 1.0) return false; // hard-core overlap -> immediate reject!
            double dxo = min_img(xo - x[j]);
            double dyo = min_img(yo - y[j]);
            double dzo = min_img(zo - z[j]);
            double ro2 = dxo * dxo + dyo * dyo + dzo * dzo;
            int qij = qi * q[j];
            if (rn2 < rcut2) {
                double rn = std::sqrt(rn2);
                dU_real += qij * std::erfc(alpha * rn) / rn;
            }
            if (ro2 < rcut2) {
                double ro = std::sqrt(ro2);
                dU_real -= qij * std::erfc(alpha * ro) / ro;
            }
        }

        // Reciprocal-space delta U (fast separable TrigTable: 6 trig calls total!)
        double twopiL = 2.0 * PI * invL;
        trig_o.compute(twopiL * xo, twopiL * yo, twopiL * zo);
        trig_n.compute(twopiL * xn, twopiL * yn, twopiL * zn);
        int nk = (int)kvecs.size();
        double dU_rec = 0.0;
        for (int m = 0; m < nk; ++m) {
            const auto& kv = kvecs[m];
            double co, so, cn, sn;
            trig_o.eval(kv.nx, kv.ny, kv.nz, co, so);
            trig_n.eval(kv.nx, kv.ny, kv.nz, cn, sn);
            double dre = qi * (cn - co);
            double dim = qi * (sn - so);
            d_re[m] = dre;
            d_im[m] = dim;
            // New |S+dS|^2 - |S|^2 = 2*(S.dS) + |dS|^2
            dU_rec += kv.coeff * (2.0 * (sk_re[m] * dre + sk_im[m] * dim) + dre * dre + dim * dim);
        }

        double dU = gamma_B * (dU_real + dU_rec);
        if (dU <= 0.0 || u01(rng) < std::exp(-dU)) {
            x[i] = xn; y[i] = yn; z[i] = zn;
            for (int m = 0; m < nk; ++m) {
                sk_re[m] += d_re[m];
                sk_im[m] += d_im[m];
            }
            return true;
        }
        return false;
    }

    // Also include cluster/swap move (swap a + and - ion) to speed up charge equilibration at high Gamma!
    bool swap_move(std::vector<double>& d_re, std::vector<double>& d_im) {
        std::uniform_int_distribution<int> idist(0, N - 1);
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        int i = idist(rng), j = idist(rng);
        if (q[i] == q[j]) return false;
        double dU_real = 0.0;
        int qi = q[i], qj = q[j];
        for (int p = 0; p < N; ++p) {
            if (p == i || p == j) continue;
            double dxi = min_img(x[i] - x[p]), dyi = min_img(y[i] - y[p]), dzi = min_img(z[i] - z[p]);
            double ri2 = dxi * dxi + dyi * dyi + dzi * dzi;
            double dxj = min_img(x[j] - x[p]), dyj = min_img(y[j] - y[p]), dzj = min_img(z[j] - z[p]);
            double rj2 = dxj * dxj + dyj * dyj + dzj * dzj;
            if (ri2 < rcut2) {
                double ri = std::sqrt(ri2);
                dU_real += (qj - qi) * q[p] * std::erfc(alpha * ri) / ri;
            }
            if (rj2 < rcut2) {
                double rj = std::sqrt(rj2);
                dU_real += (qi - qj) * q[p] * std::erfc(alpha * rj) / rj;
            }
        }
        double twopiL = 2.0 * PI * invL;
        trig_o.compute(twopiL * x[i], twopiL * y[i], twopiL * z[i]);
        trig_n.compute(twopiL * x[j], twopiL * y[j], twopiL * z[j]);
        int nk = (int)kvecs.size();
        double dU_rec = 0.0;
        for (int m = 0; m < nk; ++m) {
            const auto& kv = kvecs[m];
            double ci, si, cj, sj;
            trig_o.eval(kv.nx, kv.ny, kv.nz, ci, si);
            trig_n.eval(kv.nx, kv.ny, kv.nz, cj, sj);
            double dre = (qj - qi) * (ci - cj);
            double dim = (qj - qi) * (si - sj);
            d_re[m] = dre;
            d_im[m] = dim;
            dU_rec += kv.coeff * (2.0 * (sk_re[m] * dre + sk_im[m] * dim) + dre * dre + dim * dim);
        }
        double dU = gamma_B * (dU_real + dU_rec);
        if (dU <= 0.0 || u01(rng) < std::exp(-dU)) {
            std::swap(q[i], q[j]);
            for (int m = 0; m < nk; ++m) {
                sk_re[m] += d_re[m];
                sk_im[m] += d_im[m];
            }
            return true;
        }
        return false;
    }

    double total_energy() const {
        double U_real = 0.0;
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                double dx = min_img(x[i] - x[j]);
                double dy = min_img(y[i] - y[j]);
                double dz = min_img(z[i] - z[j]);
                double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 < rcut2) {
                    double r = std::sqrt(r2);
                    U_real += q[i] * q[j] * std::erfc(alpha * r) / r;
                }
            }
        }
        double U_rec = 0.0;
        for (size_t m = 0; m < kvecs.size(); ++m) {
            U_rec += kvecs[m].coeff * (sk_re[m] * sk_re[m] + sk_im[m] * sk_im[m]);
        }
        double U_self = -(alpha / std::sqrt(PI)) * N;
        return gamma_B * (U_real + U_rec + U_self);
    }
};

// =============================================================================
// Slit-Pore 3D EW3DC (Yeh-Berkowitz 1999) MC
// Two uniformly charged hard walls at z = 0 and z = D (ion centers in [0.5, D-0.5]),
// surface charge density sigma (in units of e/a^2) on EACH wall.
// Neutrality: sum_i q_i + 2 * sigma * Lx * Ly = 0.
// Vacuum slab factor: Lz_ewald = max(3.0 * D, 2.5 * Lxy) so 3D Ewald + dipole correction
//   U_dip = (2*pi / V_ewald) * M_z^2  (with M_z = sum_i q_i z_i + sigma*Lxy^2*(0 + D))
// Wait: because the two walls have equal charge sigma at z=0 and z=D, the wall electric field
// inside the slit [0, D] cancels IDENTICALLY (E_wall = 0), and the wall dipole moment around
// z_mid = D/2 is ZERO! Only the ion dipole moment M_z = sum_i q_i (z_i - D/2) contributes
// to the Yeh-Berkowitz dipole correction:
//   beta * U_dip = (2*pi*gamma_B / V_ewald) * (sum_i q_i (z_i - D/2))^2,
// PLUS the uniform-background + wall-ion interaction for net ion charge Q_ions = -2*sigma*A:
// Exact potential of a 2D neutral slab (ions + uniform walls at z=0, D):
//   In 3D Ewald with neutralizing background, the wall sheets at z=0 and z=D replace the
//   uniform background of charge -Q_ions = +2*sigma*A. The difference between placing that
//   charge in two sheets at z=0, D versus uniformly over [-Lz/2, Lz/2] is purely quadratic in z:
//   wait — let's derive it EXACTLY and check against 2D Poisson equation!
//   Consider a single ion q_i at z_i (relative to z_mid = D/2, let u_i = z_i - D/2):
//   1. Exact 1D planar potential of the two walls at u = +-D/2 (each charge sigma):
//      phi_walls(u) = -2*pi*sigma*(|u - D/2| + |u + D/2|) = -2*pi*sigma*D = CONST inside [-D/2, D/2]!
//   2. In 3D periodic Ewald of box Lx * Ly * Lz with net ion charge Q = sum q_i = -2*sigma*A:
//      The 3D Ewald sum with k=0 omitted automatically includes a uniform neutralizing background
//      of density rho_bg = -Q / (A * Lz) = 2*sigma / Lz over all z in [-Lz/2, Lz/2].
//      What is the 1D potential of that uniform background?
//      d^2 phi_bg / du^2 = -4*pi*rho_bg => phi_bg(u) = -2*pi*(2*sigma / Lz)*u^2 + const!
//      (Check: in EW3DC with net charge Q, Yeh & Berkowitz 1999 + Ballenegger et al. 2009 JCP 131,
//      094107 Eq. (27): U_slab = (2*pi / V_ewald) * (M_z^2 - Q * sum_i q_i u_i^2 - Q^2 * Lz^2 / 12)
//      Wait: let's verify! With M_z = sum q_i u_i:
//      If we place image charges in z, the 1D electrostatic energy of charges q_i at u_i plus two
//      sheets of charge sigma = -Q/(2A) at u = +-D/2 is:
//      U_1D = -2*pi/A * sum_{i<j} q_i q_j |u_i - u_j| + const(D).
//      Compare with 3D Ewald k_xy = 0 mode:
//      The 3D periodic Green's function for k_xy = 0 (with uniform background) is:
//      G_0^{3D}(u) = -(2*pi/A) * (|u| - u^2 / Lz - Lz/6).
//      Look at the extra term in 1/2 sum_{i,j} q_i q_j G_0^{3D}(u_i - u_j):
//      + (pi / (A*Lz)) * sum_{i,j} q_i q_j (u_i - u_j)^2
//      = (pi / V_ewald) * [2*Q * sum_i q_i u_i^2 - 2 * (sum_i q_i u_i)^2]
//      = (2*pi / V_ewald) * (Q * sum_i q_i u_i^2 - M_z^2) !!
//      THEREFORE, to CANCEL the spurious quadratic term in G_0^{3D} and recover the EXACT 2D
//      slab electrostatics (including the exact walls at u = +-D/2 whose field inside is 0!),
//      we ADD:
//        beta * U_EW3DC = (2*pi*gamma_B / V_ewald) * (M_z^2 - Q * sum_i q_i u_i^2) !!
//      WAIT A SECOND! CHECK THAT DERIVATION!!
//      Differentiate U_total(u_i) w.r.t. u_i for a single test charge q_i in the field of all q_j:
//      G_0^{3D}(u_i - u_j) has extra +(2*pi/V_ewald)*(u_i - u_j)^2/2 -> force -d/du_i = -(2*pi/V_ewald)*q_i*sum_j q_j(u_i - u_j)
//      = -(2*pi/V_ewald)*q_i*(Q*u_i - M_z).
//      Now compute -d/du_i of U_EW3DC = (2*pi/V_ewald)*(M_z^2 - Q*sum_j q_j u_j^2):
//      d/du_i [M_z^2 - Q*sum q_j u_j^2] = 2*M_z*q_i - 2*Q*q_i*u_i = -2*q_i*(Q*u_i - M_z)!
//      Wait: factor of 2?! Let's check carefully!
//      In U_ewald, the k_xy=0 pair sum is (1/2) sum_{i,j} q_i q_j * (2*pi / V_ewald) * (u_i - u_j)^2 / 2?
//      NO! G_0^{3D}(u) = (2*pi/A) * (-|u| + u^2 / Lz + Lz/6).
//      Check: d^2/du^2 G_0^{3D}(u) = (2*pi/A) * (-2*delta(u) + 2/Lz) = -(4*pi/A)*delta(u) + 4*pi/(A*Lz).
//      YES! Poisson eq for a sheet of density 1/A + uniform background -1/(A*Lz) is:
//      -d^2 phi / du^2 = 4*pi*(delta(u)/A - 1/(A*Lz)) => phi(u) = (2*pi/A)*(-|u| + u^2/Lz + const)!
//      Now total energy U_ewald (k_xy=0 part) = (1/2) sum_{i,j} q_i q_j G_0^{3D}(u_i - u_j)
//      Extra term in U_ewald = (1/2) * (2*pi / (A*Lz)) * sum_{i,j} q_i q_j (u_i - u_j)^2
//      = (pi / V_ewald) * [ 2*Q * sum_i q_i u_i^2 - 2 * M_z^2 ]
//      = (2*pi / V_ewald) * (Q * sum_i q_i u_i^2 - M_z^2) !!
//      WAIT: check the derivative of THAT!
//      d/du_k [ (1/2) sum_{i,j} q_i q_j (u_i - u_j)^2 ] = 2 * sum_j q_k q_j (u_k - u_j) = 2*q_k*(Q*u_k - M_z)!
//      And d/du_k [ Q * sum_i q_i u_i^2 - M_z^2 ] = 2*Q*q_k*u_k - 2*M_z*q_k = 2*q_k*(Q*u_k - M_z)!
//      THEY CANCEL IDENTICALLY TO ZERO!!
//      And for Q = 0 (neutral ion system), it reduces identically to Yeh-Berkowitz (2*pi/V_ewald)*M_z^2!
//      AND when Q = -2*sigma*A != 0, it cancels the uniform background EXACTLY and gives the exact
//      potential of ions + two charged walls at u = +-D/2!!
//      (Bonus check: we will ALSO verify this numerically against direct 2D Lekner/Ewald test in Python!)

struct SlitMC {
    int N_plus, N_minus, N;
    double Lxy, Lz, D, V_ewald, area;
    double sigma_wall; // surface charge density on EACH wall (e / a^2)
    double Q_ions;     // sum q_i = -2 * sigma_wall * area
    double gamma_B;
    double alpha, rcut, rcut2;
    std::vector<double> x, y, z;
    std::vector<int> q;
    std::vector<KVec> kvecs;
    std::vector<double> sk_re, sk_im;
    TrigTable trig_o, trig_n;
    double Mz, Qz2; // sum q_i u_i, sum q_i u_i^2 where u_i = z_i - D/2
    std::mt19937_64 rng;

    SlitMC(int Np, int Nm, double Lxy_, double D_, double gamma_B_, uint64_t seed)
        : N_plus(Np), N_minus(Nm), N(Np + Nm), Lxy(Lxy_), D(D_), gamma_B(gamma_B_),
          x(N), y(N), z(N), q(N), rng(seed) {
        area = Lxy * Lxy;
        Q_ions = (double)(N_plus - N_minus);
        sigma_wall = -Q_ions / (2.0 * area);
        Lz = std::max(3.0 * D, 2.5 * Lxy);
        V_ewald = area * Lz;
        rcut = std::min(0.48 * Lxy, 4.5);
        rcut2 = rcut * rcut;
        alpha = 3.0 / rcut;

        double kcut = 2.0 * alpha * 3.2;
        int kmax_xy = std::min(8, std::max(4, (int)std::ceil(kcut * Lxy / (2.0 * PI))));
        int kmax_z = std::min(18, std::max(8, (int)std::ceil(kcut * Lz / (2.0 * PI))));
        double kcut2 = kcut * kcut;
        double twopiLxy = 2.0 * PI / Lxy;
        double twopiLz = 2.0 * PI / Lz;
        double inv4a2 = 1.0 / (4.0 * alpha * alpha);

        for (int nx = 0; nx <= kmax_xy; ++nx) {
            for (int ny = (nx == 0 ? 0 : -kmax_xy); ny <= kmax_xy; ++ny) {
                for (int nz = (nx == 0 && ny == 0 ? 1 : -kmax_z); nz <= kmax_z; ++nz) {
                    double kx = nx * twopiLxy, ky = ny * twopiLxy, kz = nz * twopiLz;
                    double k2 = kx * kx + ky * ky + kz * kz;
                    if (k2 > kcut2) continue;
                    double c = (4.0 * PI / V_ewald) * std::exp(-k2 * inv4a2) / k2;
                    kvecs.push_back({kx, ky, kz, c, nx, ny, nz, nx*nx + ny*ny + nz*nz});
                }
            }
        }
        sk_re.assign(kvecs.size(), 0.0);
        sk_im.assign(kvecs.size(), 0.0);
        trig_o.init(kmax_xy, kmax_xy, kmax_z);
        trig_n.init(kmax_xy, kmax_xy, kmax_z);

        init_slit();
        compute_sk_and_moments();
    }

    inline double min_img_xy(double d) const {
        if (d > 0.5 * Lxy) d -= Lxy;
        else if (d < -0.5 * Lxy) d += Lxy;
        return d;
    }

    void init_slit() {
        // Place ions on a non-overlapping 3D grid inside [0, Lxy)^2 x [0.55, D - 0.55]
        double zmin = 0.55, zmax = D - 0.55;
        int nz = std::max(1, (int)std::floor((zmax - zmin) / 1.05) + 1);
        int nxy = (int)std::ceil(std::sqrt((double)N / nz));
        while (nxy * nxy * nz < N) nxy++;
        double dxy = Lxy / nxy;
        double dz = (nz > 1) ? (zmax - zmin) / (nz - 1) : 0.0;
        std::vector<int> qs(N);
        for (int i = 0; i < N_plus; ++i) qs[i] = 1;
        for (int i = N_plus; i < N; ++i) qs[i] = -1;
        std::shuffle(qs.begin(), qs.end(), rng);
        int idx = 0;
        for (int iz = 0; iz < nz && idx < N; ++iz)
            for (int ix = 0; ix < nxy && idx < N; ++ix)
                for (int iy = 0; iy < nxy && idx < N; ++iy) {
                    x[idx] = (ix + 0.5) * dxy;
                    y[idx] = (iy + 0.5) * dxy;
                    z[idx] = (nz > 1) ? (zmin + iz * dz) : 0.5 * D;
                    q[idx] = qs[idx];
                    idx++;
                }
        // Check overlap just in case
        for (int i = 0; i < N; ++i)
            for (int j = i + 1; j < N; ++j) {
                double dx = min_img_xy(x[i] - x[j]), dy = min_img_xy(y[i] - y[j]), dz_ = z[i] - z[j];
                if (dx*dx + dy*dy + dz_*dz_ < 0.999) {
                    std::cerr << "WARNING: initial overlap in slit!" << std::endl;
                    return;
                }
            }
    }

    void compute_sk_and_moments() {
        int nk = (int)kvecs.size();
        for (int m = 0; m < nk; ++m) {
            double re = 0.0, im = 0.0;
            const auto& kv = kvecs[m];
            for (int i = 0; i < N; ++i) {
                double ph = kv.kx * x[i] + kv.ky * y[i] + kv.kz * z[i];
                re += q[i] * std::cos(ph);
                im += q[i] * std::sin(ph);
            }
            sk_re[m] = re;
            sk_im[m] = im;
        }
        Mz = 0.0; Qz2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double u = z[i] - 0.5 * D;
            Mz += q[i] * u;
            Qz2 += q[i] * u * u;
        }
    }

    bool trial_move(double disp, std::vector<double>& d_re, std::vector<double>& d_im) {
        std::uniform_int_distribution<int> idist(0, N - 1);
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        int i = idist(rng);
        double xo = x[i], yo = y[i], zo = z[i];
        double zn = zo + disp * (2.0 * u01(rng) - 1.0);
        if (zn < 0.5 || zn > D - 0.5) return false; // hard wall
        double xn = xo + disp * (2.0 * u01(rng) - 1.0);
        double yn = yo + disp * (2.0 * u01(rng) - 1.0);
        if (xn >= Lxy) xn -= Lxy; else if (xn < 0.0) xn += Lxy;
        if (yn >= Lxy) yn -= Lxy; else if (yn < 0.0) yn += Lxy;

        int qi = q[i];
        double dU_real = 0.0;
        for (int j = 0; j < N; ++j) {
            if (j == i) continue;
            double dxn = min_img_xy(xn - x[j]);
            double dyn = min_img_xy(yn - y[j]);
            double dzn = zn - z[j];
            double rn2 = dxn * dxn + dyn * dyn + dzn * dzn;
            if (rn2 < 1.0) return false;
            double dxo = min_img_xy(xo - x[j]);
            double dyo = min_img_xy(yo - y[j]);
            double dzo = zo - z[j];
            double ro2 = dxo * dxo + dyo * dyo + dzo * dzo;
            int qij = qi * q[j];
            if (rn2 < rcut2) {
                double rn = std::sqrt(rn2);
                dU_real += qij * std::erfc(alpha * rn) / rn;
            }
            if (ro2 < rcut2) {
                double ro = std::sqrt(ro2);
                dU_real -= qij * std::erfc(alpha * ro) / ro;
            }
        }

        double twopiLxy = 2.0 * PI / Lxy, twopiLz = 2.0 * PI / Lz;
        trig_o.compute(twopiLxy * xo, twopiLxy * yo, twopiLz * zo);
        trig_n.compute(twopiLxy * xn, twopiLxy * yn, twopiLz * zn);
        int nk = (int)kvecs.size();
        double dU_rec = 0.0;
        for (int m = 0; m < nk; ++m) {
            const auto& kv = kvecs[m];
            double co, so, cn, sn;
            trig_o.eval(kv.nx, kv.ny, kv.nz, co, so);
            trig_n.eval(kv.nx, kv.ny, kv.nz, cn, sn);
            double dre = qi * (cn - co);
            double dim = qi * (sn - so);
            d_re[m] = dre;
            d_im[m] = dim;
            dU_rec += kv.coeff * (2.0 * (sk_re[m] * dre + sk_im[m] * dim) + dre * dre + dim * dim);
        }

        // Exact EW3DC slab correction: (2*pi / V_ewald) * (Mz^2 - Q_ions * Qz2)
        double uo = zo - 0.5 * D, un = zn - 0.5 * D;
        double dMz = qi * (un - uo);
        double dQz2 = qi * (un * un - uo * uo);
        double dU_slab = (2.0 * PI / V_ewald) * (2.0 * Mz * dMz + dMz * dMz - Q_ions * dQz2);

        double dU = gamma_B * (dU_real + dU_rec + dU_slab);
        if (dU <= 0.0 || u01(rng) < std::exp(-dU)) {
            x[i] = xn; y[i] = yn; z[i] = zn;
            for (int m = 0; m < nk; ++m) {
                sk_re[m] += d_re[m];
                sk_im[m] += d_im[m];
            }
            Mz += dMz;
            Qz2 += dQz2;
            return true;
        }
        return false;
    }

    // Grand-canonical neutral ion-pair insertion/deletion (beta * mu_pair = log(z_pair))
    // Convention: mu_pair = mu_+ + mu_- = 2*log(rho_bulk/2) + beta*mu_ex_pair
    // Acceptance for insert (+ at r1, - at r2 in V_acc = area * (D - 1)):
    //   P_acc = min(1, [V_acc^2 / ((Np+1)*(Nm+1))] * exp(beta*mu_pair - dU))
    // Acceptance for delete (random +, random -):
    //   P_acc = min(1, [(Np*Nm) / V_acc^2] * exp(-beta*mu_pair - dU))
    bool gcmc_pair_move(double beta_mu_pair, std::vector<double>& d_re, std::vector<double>& d_im) {
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        double V_acc = area * (D - 1.0);
        bool do_insert = (u01(rng) < 0.5);
        int nk = (int)kvecs.size();

        if (do_insert) {
            double x1 = u01(rng) * Lxy, y1 = u01(rng) * Lxy, z1 = 0.5 + u01(rng) * (D - 1.0);
            double x2 = u01(rng) * Lxy, y2 = u01(rng) * Lxy, z2 = 0.5 + u01(rng) * (D - 1.0);
            // Check pair-pair overlap
            double dx12 = min_img_xy(x1 - x2), dy12 = min_img_xy(y1 - y2), dz12 = z1 - z2;
            double r12_2 = dx12 * dx12 + dy12 * dy12 + dz12 * dz12;
            if (r12_2 < 1.0) return false;
            double dU_real = 0.0;
            if (r12_2 < rcut2) {
                double r12 = std::sqrt(r12_2);
                dU_real += (-1.0) * std::erfc(alpha * r12) / r12;
            }
            for (int j = 0; j < N; ++j) {
                double dx1 = min_img_xy(x1 - x[j]), dy1 = min_img_xy(y1 - y[j]), dz1 = z1 - z[j];
                double r1_2 = dx1 * dx1 + dy1 * dy1 + dz1 * dz1;
                if (r1_2 < 1.0) return false;
                double dx2 = min_img_xy(x2 - x[j]), dy2 = min_img_xy(y2 - y[j]), dz2 = z2 - z[j];
                double r2_2 = dx2 * dx2 + dy2 * dy2 + dz2 * dz2;
                if (r2_2 < 1.0) return false;
                if (r1_2 < rcut2) {
                    double r1 = std::sqrt(r1_2);
                    dU_real += q[j] * std::erfc(alpha * r1) / r1;
                }
                if (r2_2 < rcut2) {
                    double r2 = std::sqrt(r2_2);
                    dU_real -= q[j] * std::erfc(alpha * r2) / r2;
                }
            }
            double dU_rec = 0.0;
            for (int m = 0; m < nk; ++m) {
                const auto& kv = kvecs[m];
                double ph1 = kv.kx * x1 + kv.ky * y1 + kv.kz * z1;
                double ph2 = kv.kx * x2 + kv.ky * y2 + kv.kz * z2;
                double dre = std::cos(ph1) - std::cos(ph2);
                double dim = std::sin(ph1) - std::sin(ph2);
                d_re[m] = dre; d_im[m] = dim;
                dU_rec += kv.coeff * (2.0 * (sk_re[m] * dre + sk_im[m] * dim) + dre * dre + dim * dim);
            }
            double u1 = z1 - 0.5 * D, u2 = z2 - 0.5 * D;
            double dMz = u1 - u2;
            double dQz2 = u1 * u1 - u2 * u2;
            double dU_slab = (2.0 * PI / V_ewald) * (2.0 * Mz * dMz + dMz * dMz - Q_ions * dQz2);
            double dU_self = -2.0 * (alpha / std::sqrt(PI));
            double dU = gamma_B * (dU_real + dU_rec + dU_slab + dU_self);
            double log_acc = 2.0 * std::log(V_acc) - std::log((double)(N_plus + 1) * (N_minus + 1)) + beta_mu_pair - dU;
            if (log_acc >= 0.0 || std::log(u01(rng)) < log_acc) {
                x.push_back(x1); y.push_back(y1); z.push_back(z1); q.push_back(1);
                x.push_back(x2); y.push_back(y2); z.push_back(z2); q.push_back(-1);
                N_plus++; N_minus++; N += 2;
                for (int m = 0; m < nk; ++m) { sk_re[m] += d_re[m]; sk_im[m] += d_im[m]; }
                Mz += dMz; Qz2 += dQz2;
                return true;
            }
            return false;
        } else {
            // Delete random + and random -
            if (N_plus == 0 || N_minus == 0) return false;
            // Pick i1 with q=+1, i2 with q=-1
            int k1 = (int)(u01(rng) * N_plus);
            int k2 = (int)(u01(rng) * N_minus);
            int i1 = -1, i2 = -1, c1 = 0, c2 = 0;
            for (int j = 0; j < N; ++j) {
                if (q[j] == 1) { if (c1 == k1) i1 = j; c1++; }
                else { if (c2 == k2) i2 = j; c2++; }
            }
            double x1 = x[i1], y1 = y[i1], z1 = z[i1];
            double x2 = x[i2], y2 = y[i2], z2 = z[i2];
            double dU_real = 0.0;
            double dx12 = min_img_xy(x1 - x2), dy12 = min_img_xy(y1 - y2), dz12 = z1 - z2;
            double r12_2 = dx12 * dx12 + dy12 * dy12 + dz12 * dz12;
            if (r12_2 < rcut2) {
                double r12 = std::sqrt(r12_2);
                dU_real -= (-1.0) * std::erfc(alpha * r12) / r12;
            }
            for (int j = 0; j < N; ++j) {
                if (j == i1 || j == i2) continue;
                double dx1 = min_img_xy(x1 - x[j]), dy1 = min_img_xy(y1 - y[j]), dz1 = z1 - z[j];
                double r1_2 = dx1 * dx1 + dy1 * dy1 + dz1 * dz1;
                if (r1_2 < rcut2) {
                    double r1 = std::sqrt(r1_2);
                    dU_real -= q[j] * std::erfc(alpha * r1) / r1;
                }
                double dx2 = min_img_xy(x2 - x[j]), dy2 = min_img_xy(y2 - y[j]), dz2 = z2 - z[j];
                double r2_2 = dx2 * dx2 + dy2 * dy2 + dz2 * dz2;
                if (r2_2 < rcut2) {
                    double r2 = std::sqrt(r2_2);
                    dU_real += q[j] * std::erfc(alpha * r2) / r2;
                }
            }
            double dU_rec = 0.0;
            for (int m = 0; m < nk; ++m) {
                const auto& kv = kvecs[m];
                double ph1 = kv.kx * x1 + kv.ky * y1 + kv.kz * z1;
                double ph2 = kv.kx * x2 + kv.ky * y2 + kv.kz * z2;
                double dre = -(std::cos(ph1) - std::cos(ph2));
                double dim = -(std::sin(ph1) - std::sin(ph2));
                d_re[m] = dre; d_im[m] = dim;
                dU_rec += kv.coeff * (2.0 * (sk_re[m] * dre + sk_im[m] * dim) + dre * dre + dim * dim);
            }
            double u1 = z1 - 0.5 * D, u2 = z2 - 0.5 * D;
            double dMz = -(u1 - u2);
            double dQz2 = -(u1 * u1 - u2 * u2);
            double dU_slab = (2.0 * PI / V_ewald) * (2.0 * Mz * dMz + dMz * dMz - Q_ions * dQz2);
            double dU_self = +2.0 * (alpha / std::sqrt(PI));
            double dU = gamma_B * (dU_real + dU_rec + dU_slab + dU_self);
            double log_acc = std::log((double)N_plus * N_minus) - 2.0 * std::log(V_acc) - beta_mu_pair - dU;
            if (log_acc >= 0.0 || std::log(u01(rng)) < log_acc) {
                // Remove higher index first
                int hi = std::max(i1, i2), lo = std::min(i1, i2);
                auto erase_idx = [&](int idx) {
                    x[idx] = x.back(); x.pop_back();
                    y[idx] = y.back(); y.pop_back();
                    z[idx] = z.back(); z.pop_back();
                    q[idx] = q.back(); q.pop_back();
                };
                erase_idx(hi);
                erase_idx(lo);
                N_plus--; N_minus--; N -= 2;
                for (int m = 0; m < nk; ++m) { sk_re[m] += d_re[m]; sk_im[m] += d_im[m]; }
                Mz += dMz; Qz2 += dQz2;
                return true;
            }
            return false;
        }
    }
};

static void run_bulk(int argc, char** argv) {
    (void)argc;
    // Args: bulk N rho_star gamma_B eq_sweeps prod_sweeps sample_every seed out_prefix
    int N = std::atoi(argv[2]);
    double rho_star = std::atof(argv[3]);
    double gamma_B = std::atof(argv[4]);
    int eq_sweeps = std::atoi(argv[5]);
    int prod_sweeps = std::atoi(argv[6]);
    int sample_every = std::atoi(argv[7]);
    uint64_t seed = std::strtoull(argv[8], nullptr, 10);
    std::string out_prefix = argv[9];

    BulkMC sim(N, rho_star, gamma_B, seed);
    double disp = 0.25;
    std::vector<double> d_re(sim.kvecs.size()), d_im(sim.kvecs.size());

    // Equilibration with adaptive displacement
    long long acc = 0, att = 0;
    for (int sw = 0; sw < eq_sweeps; ++sw) {
        for (int s = 0; s < N; ++s) {
            if (sim.trial_move(disp, d_re, d_im)) acc++;
            att++;
        }
        for (int s = 0; s < N / 8; ++s) sim.swap_move(d_re, d_im);
        if ((sw + 1) % 200 == 0 && sw < eq_sweeps / 2) {
            double rate = (double)acc / att;
            if (rate > 0.45) disp = std::min(sim.halfL, disp * 1.15);
            else if (rate < 0.25) disp = std::max(0.02, disp * 0.85);
            acc = 0; att = 0;
        }
    }
    sim.compute_sk(); // refresh floating point drift

    // Histograms for g_same(r), g_opp(r) up to halfL with dr = 0.025
    double dr = 0.025;
    int nbins = (int)std::floor(sim.halfL / dr);
    int nblocks = 10;
    int nsamples_total = prod_sweeps / sample_every;
    int block_samples = std::max(1, nsamples_total / nblocks);

    std::vector<std::vector<double>> h_same_blk(nblocks, std::vector<double>(nbins, 0.0));
    std::vector<std::vector<double>> h_opp_blk(nblocks, std::vector<double>(nbins, 0.0));

    // S_qq(k) grouped by integer n2 = nx^2 + ny^2 + nz^2 up to n2_max = 64
    int n2_max = 64;
    std::vector<double> sqq_sum(n2_max + 1, 0.0);
    std::vector<int> sqq_cnt(n2_max + 1, 0);
    for (const auto& kv : sim.kvecs) {
        if (kv.k2_int <= n2_max) sqq_cnt[kv.k2_int]++;
    }

    double U_sum = 0.0, U2_sum = 0.0;
    long long prod_acc = 0, prod_att = 0;
    int sample_idx = 0;

    for (int sw = 0; sw < prod_sweeps; ++sw) {
        for (int s = 0; s < N; ++s) {
            if (sim.trial_move(disp, d_re, d_im)) prod_acc++;
            prod_att++;
        }
        for (int s = 0; s < N / 8; ++s) sim.swap_move(d_re, d_im);

        if ((sw + 1) % sample_every == 0) {
            int blk = std::min(nblocks - 1, sample_idx / block_samples);
            for (int i = 0; i < N; ++i) {
                for (int j = i + 1; j < N; ++j) {
                    double dx = sim.min_img(sim.x[i] - sim.x[j]);
                    double dy = sim.min_img(sim.y[i] - sim.y[j]);
                    double dz = sim.min_img(sim.z[i] - sim.z[j]);
                    double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 < sim.halfL * sim.halfL) {
                        int b = (int)(std::sqrt(r2) / dr);
                        if (b < nbins) {
                            if (sim.q[i] == sim.q[j]) h_same_blk[blk][b] += 2.0;
                            else h_opp_blk[blk][b] += 2.0;
                        }
                    }
                }
            }
            for (size_t m = 0; m < sim.kvecs.size(); ++m) {
                int n2 = sim.kvecs[m].k2_int;
                if (n2 <= n2_max) {
                    sqq_sum[n2] += (sim.sk_re[m] * sim.sk_re[m] + sim.sk_im[m] * sim.sk_im[m]) / N;
                }
            }
            if (sample_idx % 20 == 0) {
                double u = sim.total_energy() / N;
                U_sum += u; U2_sum += u * u;
            }
            sample_idx++;
            if (sample_idx % 500 == 0) sim.compute_sk();
        }
    }

    // Normalize RDFs per block and compute mean & stderr
    std::ofstream fg(out_prefix + "_rdf.csv");
    fg << "r,g_same,g_opp,g_qq,g_qq_se,g_nn\n";
    int s_per_blk[10];
    for (int b = 0; b < nblocks; ++b) s_per_blk[b] = 0;
    for (int s = 0; s < sample_idx; ++s) s_per_blk[std::min(nblocks - 1, s / block_samples)]++;

    double rho_half = 0.5 * rho_star;
    for (int ib = 0; ib < nbins; ++ib) {
        double r1 = ib * dr, r2 = (ib + 1) * dr;
        double rmid = 0.5 * (r1 + r2);
        double dV = (4.0 * PI / 3.0) * (r2 * r2 * r2 - r1 * r1 * r1);
        double gs_vals[10], go_vals[10], gqq_vals[10];
        double gs_m = 0, go_m = 0, gqq_m = 0;
        int valid_blk = 0;
        for (int b = 0; b < nblocks; ++b) {
            if (s_per_blk[b] == 0) continue;
            // Average pairs of same type per ion = (h_same / (N * s_per_blk))
            // Expected in ideal gas: rho_half * dV (note N_same = N/2 - 1 ~ N/2)
            double norm = N * s_per_blk[b] * rho_half * dV;
            gs_vals[valid_blk] = h_same_blk[b][ib] / norm;
            go_vals[valid_blk] = h_opp_blk[b][ib] / norm;
            // Baker et al. convention: g_qq = g++ + g-- - 2*g+- = 2*(g_same - g_opp)
            gqq_vals[valid_blk] = 2.0 * (gs_vals[valid_blk] - go_vals[valid_blk]);
            gs_m += gs_vals[valid_blk];
            go_m += go_vals[valid_blk];
            gqq_m += gqq_vals[valid_blk];
            valid_blk++;
        }
        gs_m /= valid_blk; go_m /= valid_blk; gqq_m /= valid_blk;
        double var = 0.0;
        for (int b = 0; b < valid_blk; ++b) {
            double d = gqq_vals[b] - gqq_m;
            var += d * d;
        }
        double se = (valid_blk > 1) ? std::sqrt(var / (valid_blk * (valid_blk - 1))) : 0.0;
        fg << std::setprecision(10) << rmid << "," << gs_m << "," << go_m << ","
           << gqq_m << "," << se << "," << 0.5 * (gs_m + go_m) << "\n";
    }
    fg.close();

    // Save S_qq(k)
    std::ofstream fs(out_prefix + "_sqq.csv");
    fs << "k,S_qq,SL2_ratio\n";
    double kappa_D = std::sqrt(4.0 * PI * gamma_B * rho_star);
    double twopiL = 2.0 * PI / sim.L;
    for (int n2 = 1; n2 <= n2_max; ++n2) {
        if (sqq_cnt[n2] == 0) continue;
        double kval = twopiL * std::sqrt((double)n2);
        double sqq = sqq_sum[n2] / (sample_idx * sqq_cnt[n2]);
        double sl2 = sqq / ((kval / kappa_D) * (kval / kappa_D));
        fs << std::setprecision(10) << kval << "," << sqq << "," << sl2 << "\n";
    }
    fs.close();

    // Summary metadata
    int n_u = (sample_idx + 19) / 20;
    double u_mean = U_sum / std::max(1, n_u);
    std::ofstream fm(out_prefix + "_meta.json");
    fm << std::setprecision(10)
       << "{\n"
       << "  \"N\": " << N << ", \"rho_star\": " << rho_star << ", \"gamma_B\": " << gamma_B
       << ", \"L\": " << sim.L << ", \"a_over_lD\": " << kappa_D
       << ", \"eq_sweeps\": " << eq_sweeps << ", \"prod_sweeps\": " << prod_sweeps
       << ", \"nsamples\": " << sample_idx << ", \"acc_rate\": " << ((double)prod_acc / prod_att)
       << ", \"beta_U_per_ion\": " << u_mean << ", \"n_kvecs\": " << sim.kvecs.size() << "\n}\n";
    fm.close();
    std::cout << "BULK DONE N=" << N << " L=" << sim.L << " a/lD=" << kappa_D
              << " acc=" << ((double)prod_acc / prod_att) << " U/N=" << u_mean << "\n";
}

static void run_slit(int argc, char** argv) {
    (void)argc;
    // Args: slit mode(canon|gc) Np Nm Lxy D gamma_B beta_mu_pair eq_sweeps prod_sweeps seed out_prefix
    std::string mode = argv[2];
    int Np = std::atoi(argv[3]);
    int Nm = std::atoi(argv[4]);
    double Lxy = std::atof(argv[5]);
    double D = std::atof(argv[6]);
    double gamma_B = std::atof(argv[7]);
    double beta_mu_pair = std::atof(argv[8]);
    int eq_sweeps = std::atoi(argv[9]);
    int prod_sweeps = std::atoi(argv[10]);
    uint64_t seed = std::strtoull(argv[11], nullptr, 10);
    std::string out_prefix = argv[12];

    SlitMC sim(Np, Nm, Lxy, D, gamma_B, seed);
    bool is_gc = (mode == "gc");
    double disp = 0.25;
    std::vector<double> d_re(sim.kvecs.size()), d_im(sim.kvecs.size());

    long long acc = 0, att = 0, gc_acc = 0, gc_att = 0;
    for (int sw = 0; sw < eq_sweeps; ++sw) {
        int ncur = std::max(1, sim.N);
        for (int s = 0; s < ncur; ++s) {
            if (sim.trial_move(disp, d_re, d_im)) acc++;
            att++;
        }
        if (is_gc) {
            for (int s = 0; s < std::max(20, ncur / 2); ++s) {
                if (sim.gcmc_pair_move(beta_mu_pair, d_re, d_im)) gc_acc++;
                gc_att++;
            }
        }
        if ((sw + 1) % 200 == 0 && sw < eq_sweeps / 2) {
            double rate = (double)acc / std::max(1LL, att);
            if (rate > 0.45) disp = std::min(1.5, disp * 1.15);
            else if (rate < 0.25) disp = std::max(0.02, disp * 0.85);
            acc = 0; att = 0;
        }
    }
    sim.compute_sk_and_moments();

    // Density histogram in z in [0.5, D-0.5] with dz = 0.02 (symmetrized around D/2)
    double dz = 0.02;
    int nbins = (int)std::ceil((D - 1.0) / dz);
    dz = (D - 1.0) / nbins;
    int nblocks = 10;
    int sample_every = 2;
    int nsamples_total = prod_sweeps / sample_every;
    int block_samples = std::max(1, nsamples_total / nblocks);

    std::vector<std::vector<double>> hp_blk(nblocks, std::vector<double>(nbins, 0.0));
    std::vector<std::vector<double>> hm_blk(nblocks, std::vector<double>(nbins, 0.0));
    std::vector<double> N_blk(nblocks, 0.0);
    std::vector<int> cnt_blk(nblocks, 0);

    long long prod_acc = 0, prod_att = 0;
    gc_acc = 0; gc_att = 0;
    int sample_idx = 0;
    for (int sw = 0; sw < prod_sweeps; ++sw) {
        int ncur = std::max(1, sim.N);
        for (int s = 0; s < ncur; ++s) {
            if (sim.trial_move(disp, d_re, d_im)) prod_acc++;
            prod_att++;
        }
        if (is_gc) {
            for (int s = 0; s < std::max(20, ncur / 2); ++s) {
                if (sim.gcmc_pair_move(beta_mu_pair, d_re, d_im)) gc_acc++;
                gc_att++;
            }
        }
        if ((sw + 1) % sample_every == 0) {
            int blk = std::min(nblocks - 1, sample_idx / block_samples);
            for (int i = 0; i < sim.N; ++i) {
                int b = (int)((sim.z[i] - 0.5) / dz);
                if (b < 0) b = 0;
                if (b >= nbins) b = nbins - 1;
                if (sim.q[i] == 1) hp_blk[blk][b] += 1.0;
                else hm_blk[blk][b] += 1.0;
            }
            N_blk[blk] += sim.N;
            cnt_blk[blk]++;
            sample_idx++;
            if (sample_idx % 500 == 0) sim.compute_sk_and_moments();
        }
    }

    // Symmetrize profiles and extrapolate contact density rho_tot(0.5+) using linear + quadratic fit
    // on first 4 bins (0.01, 0.03, 0.05, 0.07 from wall) for each block
    double vol_bin = sim.area * dz;
    std::vector<double> rp_mean(nbins, 0.0), rm_mean(nbins, 0.0);
    std::vector<double> contact_blk, p_blk, n_mean_blk;
    for (int b = 0; b < nblocks; ++b) {
        if (cnt_blk[b] == 0) continue;
        double inv = 1.0 / (cnt_blk[b] * vol_bin);
        // Symmetrized first 3 bins from wall (both z=0.5 and z=D-0.5)
        double r0 = 0.5 * ((hp_blk[b][0] + hm_blk[b][0]) + (hp_blk[b][nbins-1] + hm_blk[b][nbins-1])) * inv;
        double r1 = 0.5 * ((hp_blk[b][1] + hm_blk[b][1]) + (hp_blk[b][nbins-2] + hm_blk[b][nbins-2])) * inv;
        double r2 = 0.5 * ((hp_blk[b][2] + hm_blk[b][2]) + (hp_blk[b][nbins-3] + hm_blk[b][nbins-3])) * inv;
        // Quadratic extrapolation to x=0 from x = 0.5*dz, 1.5*dz, 2.5*dz:
        // Lagrange weights at 0 for (0.5, 1.5, 2.5): w0 = 15/8, w1 = -10/8, w2 = 3/8
        double rho_c = (15.0 * r0 - 10.0 * r1 + 3.0 * r2) / 8.0;
        double P_contact = rho_c - 2.0 * PI * gamma_B * sim.sigma_wall * sim.sigma_wall;
        contact_blk.push_back(rho_c);
        p_blk.push_back(P_contact);
        n_mean_blk.push_back(N_blk[b] / cnt_blk[b]);
        for (int ib = 0; ib < nbins; ++ib) {
            rp_mean[ib] += hp_blk[b][ib] * inv;
            rm_mean[ib] += hm_blk[b][ib] * inv;
        }
    }
    int nb = (int)p_blk.size();
    for (int ib = 0; ib < nbins; ++ib) { rp_mean[ib] /= nb; rm_mean[ib] /= nb; }

    auto mean_se = [](const std::vector<double>& v) -> std::pair<double,double> {
        double m = 0.0;
        for (double x : v) m += x;
        m /= v.size();
        double var = 0.0;
        for (double x : v) var += (x - m) * (x - m);
        double se = (v.size() > 1) ? std::sqrt(var / (v.size() * (v.size() - 1))) : 0.0;
        return {m, se};
    };
    auto [rc_m, rc_se] = mean_se(contact_blk);
    auto [P_m, P_se] = mean_se(p_blk);
    auto [N_m, N_se] = mean_se(n_mean_blk);

    std::ofstream fp(out_prefix + "_profile.csv");
    fp << "z,rho_plus,rho_minus,rho_tot,rho_q\n";
    for (int ib = 0; ib < nbins; ++ib) {
        double zm = 0.5 + (ib + 0.5) * dz;
        fp << std::setprecision(10) << zm << "," << rp_mean[ib] << "," << rm_mean[ib]
           << "," << (rp_mean[ib] + rm_mean[ib]) << "," << (rp_mean[ib] - rm_mean[ib]) << "\n";
    }
    fp.close();

    std::ofstream fm(out_prefix + "_meta.json");
    fm << std::setprecision(10)
       << "{\n"
       << "  \"mode\": \"" << mode << "\", \"Lxy\": " << Lxy << ", \"D\": " << D
       << ", \"Lz_ewald\": " << sim.Lz << ", \"gamma_B\": " << gamma_B
       << ", \"sigma_wall\": " << sim.sigma_wall << ", \"beta_mu_pair\": " << beta_mu_pair
       << ", \"N_mean\": " << N_m << ", \"N_se\": " << N_se
       << ", \"rho_contact\": " << rc_m << ", \"rho_contact_se\": " << rc_se
       << ", \"beta_P_slit\": " << P_m << ", \"beta_P_slit_se\": " << P_se
       << ", \"acc_disp\": " << ((double)prod_acc / std::max(1LL, prod_att))
       << ", \"acc_gc\": " << (is_gc ? ((double)gc_acc / std::max(1LL, gc_att)) : 0.0)
       << "\n}\n";
    fm.close();
    std::cout << "SLIT " << mode << " D=" << D << " Lxy=" << Lxy << " sig=" << sim.sigma_wall
              << " N=" << N_m << "+/-" << N_se << " P=" << P_m << "+/-" << P_se
              << " acc_gc=" << (is_gc ? ((double)gc_acc / std::max(1LL, gc_att)) : 0.0) << "\n";
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: mc_rpm_ewald bulk|slit ...\n";
        return 1;
    }
    std::string mode = argv[1];
    if (mode == "bulk") run_bulk(argc, argv);
    else if (mode == "slit") run_slit(argc, argv);
    else {
        std::cerr << "Unknown mode: " << mode << "\n";
        return 1;
    }
    return 0;
}
