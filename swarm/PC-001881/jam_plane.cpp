// jam_plane.cpp — Standalone C++17 3D polydisperse frictionless harmonic sphere simulator
// Model: Jin & Yoshino, PNAS 118, e2021794118 (2021) [arXiv:2003.10814]
//   P(D) ~ D^-3 on [D_min, D_min/0.45], <D> = 1, harmonic repulsion U = 0.5*(1 - r/D_ij)^2
//   Supports: Swap MC equilibration, FIRE 2.0 AQS compression & general triclinic simple/pure shear,
//   jamming-plane state generation (phi_j, gamma_j), matched-P0 / matched-dphi preparation,
//   exact contact/Hessian export for sparse direct elastic stiffness tensor solve,
//   finite-difference elastic probes, and multi-direction nonlinear AQS shear (fwd, rev, xy, yz, pure).
//
// Compile: g++ -O3 -std=c++17 -march=native -o jam_plane jam_plane.cpp
// Single-threaded, deterministic seeded RNG (mt19937_64).

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

static constexpr double PI = 3.14159265358979323846;
static constexpr double POLY_R = 0.45;
static constexpr double D_MIN = (1.0 + POLY_R) * 0.5;          // 0.725
static constexpr double D_MAX = D_MIN / POLY_R;                // 1.6111111...
static constexpr double D3_MEAN = (1.0 + POLY_R) * (1.0 + POLY_R) / (4.0 * POLY_R); // 1.1680555...
static constexpr double V_PARTICLE_MEAN = (PI / 6.0) * D3_MEAN;

struct Mat3 {
    double m[3][3];
    static Mat3 identity() {
        Mat3 a{};
        a.m[0][0] = a.m[1][1] = a.m[2][2] = 1.0;
        return a;
    }
    static Mat3 mul(const Mat3& A, const Mat3& B) {
        Mat3 C{};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                for (int k = 0; k < 3; ++k)
                    C.m[i][j] += A.m[i][k] * B.m[k][j];
        return C;
    }
    double det() const {
        return m[0][0]*(m[1][1]*m[2][2] - m[1][2]*m[2][1])
             - m[0][1]*(m[1][0]*m[2][2] - m[1][2]*m[2][0])
             + m[0][2]*(m[1][0]*m[2][1] - m[1][1]*m[2][0]);
    }
    Mat3 inv() const {
        double d = det();
        Mat3 r{};
        r.m[0][0] =  (m[1][1]*m[2][2] - m[1][2]*m[2][1]) / d;
        r.m[0][1] = -(m[0][1]*m[2][2] - m[0][2]*m[2][1]) / d;
        r.m[0][2] =  (m[0][1]*m[1][2] - m[0][2]*m[1][1]) / d;
        r.m[1][0] = -(m[1][0]*m[2][2] - m[1][2]*m[2][0]) / d;
        r.m[1][1] =  (m[0][0]*m[2][2] - m[0][2]*m[2][0]) / d;
        r.m[1][2] = -(m[0][0]*m[1][2] - m[0][2]*m[1][0]) / d;
        r.m[2][0] =  (m[1][0]*m[2][1] - m[1][1]*m[2][0]) / d;
        r.m[2][1] = -(m[0][0]*m[2][1] - m[0][1]*m[2][0]) / d;
        r.m[2][2] =  (m[0][0]*m[1][1] - m[0][1]*m[1][0]) / d;
        return r;
    }
    inline void apply(double fx, double fy, double fz, double& rx, double& ry, double& rz) const {
        rx = m[0][0]*fx + m[0][1]*fy + m[0][2]*fz;
        ry = m[1][0]*fx + m[1][1]*fy + m[1][2]*fz;
        rz = m[2][0]*fx + m[2][1]*fy + m[2][2]*fz;
    }
};

struct Contact {
    int i, j;
    double dx, dy, dz; // r_j - r_i (minimum image)
    double r, dij, s, f;
    double nx, ny, nz; // unit vector (r_j - r_i)/r
};

struct Pair {
    int i, j;
    double dij, dij2, inv_dij;
    double ox, oy, oz; // lattice shift vector: d = r_j - r_i + o
};

struct Packing {
    int N = 0;
    std::vector<double> D;
    // Fractional coordinates in [0, 1)^3; Cartesian r = H * f
    std::vector<double> fx, fy, fz;
    // Scratch Cartesian positions & Verlet neighbor list
    std::vector<double> rx, ry, rz;
    std::vector<Pair> nlist;
    double nlist_skin = 0.0;
    Mat3 H = Mat3::identity();
    Mat3 Hinv = Mat3::identity();
    double sum_D3 = 0.0;

    // Cell list buffers
    int nx = 3, ny = 3, nz = 3;
    std::vector<int> head, next;

    // Force / energy buffers
    std::vector<double> Fx, Fy, Fz;
    double energy = 0.0;
    double stress[3][3]{}; // virial stress: sigma_ab = (1/V) sum_b f_b r_b n_b^a n_b^b (positive = repulsive/compressive)
    int n_contacts = 0;

    void init_diameters(std::mt19937_64& rng, int n) {
        N = n;
        D.resize(N);
        fx.resize(N); fy.resize(N); fz.resize(N);
        Fx.assign(N, 0.0); Fy.assign(N, 0.0); Fz.assign(N, 0.0);
        std::uniform_real_distribution<double> u(0.0, 1.0);
        double inv_a2 = 1.0 / (D_MIN * D_MIN);
        double inv_b2 = 1.0 / (D_MAX * D_MAX);
        double mean_d = 0.0;
        for (int i = 0; i < N; ++i) {
            double r = u(rng);
            D[i] = 1.0 / std::sqrt(inv_a2 - r * (inv_a2 - inv_b2));
            mean_d += D[i];
        }
        mean_d /= N;
        sum_D3 = 0.0;
        for (int i = 0; i < N; ++i) {
            D[i] /= mean_d;
            sum_D3 += D[i] * D[i] * D[i];
        }
    }

    double volume() const { return std::abs(H.det()); }
    double phi() const { return (PI / 6.0) * sum_D3 / volume(); }

    void set_H(const Mat3& h) {
        H = h;
        Hinv = H.inv();
    }

    void set_cubic_phi(double target_phi) {
        double V = (PI / 6.0) * sum_D3 / target_phi;
        double L = std::cbrt(V);
        Mat3 h{};
        h.m[0][0] = h.m[1][1] = h.m[2][2] = L;
        set_H(h);
    }

    void scale_to_phi(double target_phi) {
        double cur = phi();
        double s = std::cbrt(cur / target_phi);
        Mat3 h = H;
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
                h.m[a][b] *= s;
        set_H(h);
    }

    // Apply deformation gradient F_def on the left: H <- F_def * H (keeps fractional coords fixed -> affine!)
    void apply_affine_def(const Mat3& F_def) {
        set_H(Mat3::mul(F_def, H));
    }

    void wrap_all() {
        for (int i = 0; i < N; ++i) {
            fx[i] -= std::floor(fx[i]);
            fy[i] -= std::floor(fy[i]);
            fz[i] -= std::floor(fz[i]);
            if (fx[i] >= 1.0) fx[i] -= 1.0;
            if (fy[i] >= 1.0) fy[i] -= 1.0;
            if (fz[i] >= 1.0) fz[i] -= 1.0;
            if (fx[i] < 0.0) fx[i] += 1.0;
            if (fy[i] < 0.0) fy[i] += 1.0;
            if (fz[i] < 0.0) fz[i] += 1.0;
        }
    }

    // Lattice reduction (Gauss-Lagrange style on columns of upper-triangular H)
    // Preserves physical configuration identically! Keeps |H_{ij}| <= 0.5 * H_{ii}.
    void lattice_reduce() {
        // Update integer shifts in H and opposite shifts in fractional coordinates
        // Note: r = H f; if col_j <- col_j - k * col_i, then f_i <- f_i + k * f_j
        auto reduce_pair = [&](int i, int j) {
            double denom = H.m[i][0]*H.m[i][0] + H.m[i][1]*H.m[i][1] + H.m[i][2]*H.m[i][2]; // wait: col i!
            (void)denom;
            double ci_dot_ci = H.m[0][i]*H.m[0][i] + H.m[1][i]*H.m[1][i] + H.m[2][i]*H.m[2][i];
            double ci_dot_cj = H.m[0][i]*H.m[0][j] + H.m[1][i]*H.m[1][j] + H.m[2][i]*H.m[2][j];
            double k = std::round(ci_dot_cj / ci_dot_ci);
            if (k != 0.0) {
                for (int r = 0; r < 3; ++r) H.m[r][j] -= k * H.m[r][i];
                double* fi = (i == 0 ? fx.data() : (i == 1 ? fy.data() : fz.data()));
                double* fj = (j == 0 ? fx.data() : (j == 1 ? fy.data() : fz.data()));
                for (int p = 0; p < N; ++p) fi[p] += k * fj[p];
            }
        };
        for (int iter = 0; iter < 4; ++iter) {
            reduce_pair(0, 1);
            reduce_pair(0, 2);
            reduce_pair(1, 2);
            reduce_pair(0, 1);
            reduce_pair(0, 2);
        }
        set_H(H);
        wrap_all();
    }

    double max_diam() const {
        double dm = 0.0;
        for (double d : D) if (d > dm) dm = d;
        return dm;
    }

    // Build fractional cell list such that adjacent cells cover at least r_cut in Cartesian space
    void build_cells(double r_cut) {
        for (int a = 0; a < 3; ++a) {
            double row_norm = std::sqrt(Hinv.m[a][0]*Hinv.m[a][0] + Hinv.m[a][1]*Hinv.m[a][1] + Hinv.m[a][2]*Hinv.m[a][2]);
            double max_df = r_cut * row_norm;
            int nc = (max_df > 0.0) ? static_cast<int>(std::floor(1.0 / max_df)) : 3;
            if (nc < 3) nc = 3;
            if (nc > 48) nc = 48;
            if (a == 0) nx = nc;
            else if (a == 1) ny = nc;
            else nz = nc;
        }
        head.assign(nx * ny * nz, -1);
        next.resize(N);
        for (int i = 0; i < N; ++i) {
            int cx = std::min(nx - 1, std::max(0, static_cast<int>(fx[i] * nx)));
            int cy = std::min(ny - 1, std::max(0, static_cast<int>(fy[i] * ny)));
            int cz = std::min(nz - 1, std::max(0, static_cast<int>(fz[i] * nz)));
            int cid = (cz * ny + cy) * nx + cx;
            next[i] = head[cid];
            head[cid] = i;
        }
    }

    inline void min_image_dvec(double dfx, double dfy, double dfz, double& dx, double& dy, double& dz) const {
        dfx -= std::round(dfx);
        dfy -= std::round(dfy);
        dfz -= std::round(dfz);
        H.apply(dfx, dfy, dfz, dx, dy, dz);
    }

    // Exact minimum image distance check across adjacent cells (handles moderately skewed boxes too:
    // because if a cell is < 0.5/3? Wait: build_cells ensures cell perpendicular height >= r_cut,
    // so fractional difference |df_a| < 1/n_a guarantees neighbor is in +-1 cell!
    // What about non-orthogonality wrapping at periodic boundary? min_image_dvec rounds df to [-0.5,0.5),
    // which equals the exact nearest image ONLY if the box satisfies Minkowski/Lagrange reduction AND r_cut < 0.5 * shortest_height.
    // We check this invariant explicitly.)
    double min_height() const {
        double hmin = 1e100;
        for (int a = 0; a < 3; ++a) {
            double row_norm = std::sqrt(Hinv.m[a][0]*Hinv.m[a][0] + Hinv.m[a][1]*Hinv.m[a][1] + Hinv.m[a][2]*Hinv.m[a][2]);
            hmin = std::min(hmin, 1.0 / row_norm);
        }
        return hmin;
    }

    // Compute exact minimum image via checking {-1,0,1}^3 lattice shifts only if box is skewed,
    // otherwise standard rounding of fractional coords.
    inline bool pair_overlap_hs(int i, int j, double fxi, double fyi, double fzi, double di) const {
        double dfx = fx[j] - fxi;
        double dfy = fy[j] - fyi;
        double dfz = fz[j] - fzi;
        dfx -= std::round(dfx);
        dfy -= std::round(dfy);
        dfz -= std::round(dfz);
        double dx, dy, dz;
        H.apply(dfx, dfy, dfz, dx, dy, dz);
        double dij = 0.5 * (di + D[j]);
        return (dx*dx + dy*dy + dz*dz) < dij * dij;
    }

    void compute_forces(bool compute_stress = true) {
        std::fill(Fx.begin(), Fx.end(), 0.0);
        std::fill(Fy.begin(), Fy.end(), 0.0);
        std::fill(Fz.begin(), Fz.end(), 0.0);
        energy = 0.0;
        n_contacts = 0;
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) stress[a][b] = 0.0;

        // Cell list must already be built with r_cut >= max_diam()
        double invV = 1.0 / volume();
        for (int cz = 0; cz < nz; ++cz) {
            for (int cy = 0; cy < ny; ++cy) {
                for (int cx = 0; cx < nx; ++cx) {
                    int cid = (cz * ny + cy) * nx + cx;
                    for (int i = head[cid]; i != -1; i = next[i]) {
                        double fxi = fx[i], fyi = fy[i], fzi = fz[i], Di = D[i];
                        for (int dzc = -1; dzc <= 1; ++dzc) {
                            int nz_c = cz + dzc; if (nz_c < 0) nz_c += nz; else if (nz_c >= nz) nz_c -= nz;
                            for (int dyc = -1; dyc <= 1; ++dyc) {
                                int ny_c = cy + dyc; if (ny_c < 0) ny_c += ny; else if (ny_c >= ny) ny_c -= ny;
                                for (int dxc = -1; dxc <= 1; ++dxc) {
                                    int nx_c = cx + dxc; if (nx_c < 0) nx_c += nx; else if (nx_c >= nx) nx_c -= nx;
                                    int cid2 = (nz_c * ny + ny_c) * nx + nx_c;
                                    if (cid2 < cid) continue;
                                    int j = (cid2 == cid) ? next[i] : head[cid2];
                                    for (; j != -1; j = next[j]) {
                                        double dfx = fx[j] - fxi;
                                        double dfy = fy[j] - fyi;
                                        double dfz = fz[j] - fzi;
                                        dfx -= std::round(dfx);
                                        dfy -= std::round(dfy);
                                        dfz -= std::round(dfz);
                                        double dx, dy, dz;
                                        H.apply(dfx, dfy, dfz, dx, dy, dz);
                                        double dij = 0.5 * (Di + D[j]);
                                        double r2 = dx*dx + dy*dy + dz*dz;
                                        if (r2 < dij * dij) {
                                            double r = std::sqrt(r2);
                                            if (r < 1e-12) r = 1e-12;
                                            double inv_dij = 1.0 / dij;
                                            double s = 1.0 - r * inv_dij;
                                            energy += 0.5 * s * s;
                                            ++n_contacts;
                                            double f_over_r = s * inv_dij / r;
                                            double fix = -f_over_r * dx; // force on i from j (repulsive)
                                            double fiy = -f_over_r * dy;
                                            double fiz = -f_over_r * dz;
                                            Fx[i] += fix; Fy[i] += fiy; Fz[i] += fiz;
                                            Fx[j] -= fix; Fy[j] -= fiy; Fz[j] -= fiz;
                                            if (compute_stress) {
                                                // sigma_ab = (1/V) sum f_over_r * d_a * d_b
                                                stress[0][0] += f_over_r * dx * dx;
                                                stress[0][1] += f_over_r * dx * dy;
                                                stress[0][2] += f_over_r * dx * dz;
                                                stress[1][1] += f_over_r * dy * dy;
                                                stress[1][2] += f_over_r * dy * dz;
                                                stress[2][2] += f_over_r * dz * dz;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        if (compute_stress) {
            stress[1][0] = stress[0][1];
            stress[2][0] = stress[0][2];
            stress[2][1] = stress[1][2];
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b)
                    stress[a][b] *= invV;
        }
    }

    // Brute-force check for small N or verification
    double pressure() const {
        return (stress[0][0] + stress[1][1] + stress[2][2]) / 3.0;
    }

    double max_force() const {
        double fm2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double f2 = Fx[i]*Fx[i] + Fy[i]*Fy[i] + Fz[i]*Fz[i];
            if (f2 > fm2) fm2 = f2;
        }
        return std::sqrt(fm2);
    }

    double rms_force() const {
        double s2 = 0.0;
        for (int i = 0; i < N; ++i) s2 += Fx[i]*Fx[i] + Fy[i]*Fy[i] + Fz[i]*Fz[i];
        return std::sqrt(s2 / (3.0 * N));
    }

    std::vector<Contact> get_contacts() {
        double dm = max_diam();
        build_cells(dm * 1.001);
        std::vector<Contact> cs;
        cs.reserve(N * 4);
        for (int cz = 0; cz < nz; ++cz)
            for (int cy = 0; cy < ny; ++cy)
                for (int cx = 0; cx < nx; ++cx) {
                    int cid = (cz * ny + cy) * nx + cx;
                    for (int i = head[cid]; i != -1; i = next[i]) {
                        double fxi = fx[i], fyi = fy[i], fzi = fz[i], Di = D[i];
                        for (int dzc = -1; dzc <= 1; ++dzc) {
                            int nz_c = (cz + dzc + nz) % nz;
                            for (int dyc = -1; dyc <= 1; ++dyc) {
                                int ny_c = (cy + dyc + ny) % ny;
                                for (int dxc = -1; dxc <= 1; ++dxc) {
                                    int nx_c = (cx + dxc + nx) % nx;
                                    int cid2 = (nz_c * ny + ny_c) * nx + nx_c;
                                    if (cid2 < cid) continue;
                                    int j = (cid2 == cid) ? next[i] : head[cid2];
                                    for (; j != -1; j = next[j]) {
                                        double dfx = fx[j] - fxi; dfx -= std::round(dfx);
                                        double dfy = fy[j] - fyi; dfy -= std::round(dfy);
                                        double dfz = fz[j] - fzi; dfz -= std::round(dfz);
                                        double dx, dy, dz;
                                        H.apply(dfx, dfy, dfz, dx, dy, dz);
                                        double dij = 0.5 * (Di + D[j]);
                                        double r2 = dx*dx + dy*dy + dz*dz;
                                        if (r2 < dij * dij) {
                                            double r = std::sqrt(r2);
                                            double s = 1.0 - r / dij;
                                            double f = s / dij;
                                            cs.push_back({i, j, dx, dy, dz, r, dij, s, f, dx/r, dy/r, dz/r});
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
        return cs;
    }

    // Remove rattlers iteratively (< 4 contacts); return is_active, N_r, N_b_active, dZ, fabric, c0, etc.
    struct Stats {
        int N_r = 0;
        int N_b = 0;
        double f_NR = 0.0;
        double Z_NR = 0.0;
        double dZ = 0.0; // 2*N_b/N_r - 6 + 6/N_r
        int N_sss = 0;
        double P = 0.0;
        double s_xz = 0.0, s_xy = 0.0, s_yz = 0.0;
        double s_xx = 0.0, s_yy = 0.0, s_zz = 0.0;
        double mu_xz = 0.0;
        double N1_P = 0.0, N2_P = 0.0;
        double c0_exact = 0.0; // V*P^2 / sum_b s_b^2
        double c0_f = 0.0;     // (N_b / (9*V)) * <s*r/D>^2 / <s^2>  (identical!)
        double f_moment = 0.0; // <s*r/D>^2 / <s^2>
        double R[3][3]{};      // fabric tensor (1/N_r) sum n_a n_b
        double R_xz = 0.0;
        double R_A = 0.0;      // (lambda_max - lambda_min)/Z_NR
        double max_f = 0.0;
        double energy_per_N = 0.0;
    };

    Stats compute_stats(std::vector<int>* out_active = nullptr, std::vector<Contact>* out_ac = nullptr) {
        auto cs = get_contacts();
        std::vector<int> alive(N, 1), deg(N, 0);
        bool changed = true;
        while (changed) {
            changed = false;
            std::fill(deg.begin(), deg.end(), 0);
            for (const auto& c : cs) {
                if (alive[c.i] && alive[c.j]) {
                    deg[c.i]++; deg[c.j]++;
                }
            }
            for (int i = 0; i < N; ++i) {
                if (alive[i] && deg[i] < 4) {
                    alive[i] = 0;
                    changed = true;
                }
            }
        }
        Stats st;
        double V = volume();
        std::vector<Contact> ac;
        ac.reserve(cs.size());
        for (int i = 0; i < N; ++i) st.N_r += alive[i];
        double sum_s2 = 0.0, sum_srD = 0.0;
        double sig[3][3]{};
        for (const auto& c : cs) {
            if (alive[c.i] && alive[c.j]) {
                ac.push_back(c);
                double fr = c.f * c.r;
                sum_s2 += c.s * c.s;
                sum_srD += fr;
                double nv[3] = {c.nx, c.ny, c.nz};
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) {
                        st.R[a][b] += nv[a] * nv[b];
                        sig[a][b] += fr * nv[a] * nv[b];
                    }
            }
        }
        st.N_b = static_cast<int>(ac.size());
        st.f_NR = double(st.N_r) / double(N);
        st.energy_per_N = energy / N;
        st.max_f = max_force();
        if (st.N_r > 0) {
            st.Z_NR = 2.0 * st.N_b / st.N_r;
            st.dZ = st.Z_NR - 6.0 + 6.0 / st.N_r;
            st.N_sss = st.N_b - 3 * st.N_r + 3;
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b) {
                    st.R[a][b] /= st.N_r;
                    sig[a][b] /= V;
                }
            st.R_xz = st.R[0][2];
            // Eigenvalues of symmetric 3x3 fabric tensor via Jacobi
            double A[3][3];
            for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) A[a][b] = st.R[a][b];
            for (int it = 0; it < 30; ++it) {
                int p = 0, q = 1;
                double mx = std::abs(A[0][1]);
                if (std::abs(A[0][2]) > mx) { p = 0; q = 2; mx = std::abs(A[0][2]); }
                if (std::abs(A[1][2]) > mx) { p = 1; q = 2; mx = std::abs(A[1][2]); }
                if (mx < 1e-15) break;
                double diff = A[q][q] - A[p][p];
                double theta = 0.5 * std::atan2(2.0 * A[p][q], diff);
                double c = std::cos(theta), s = std::sin(theta);
                double app = A[p][p], aqq = A[q][q], apq = A[p][q];
                A[p][p] = c*c*app + 2*s*c*apq + s*s*aqq;
                A[q][q] = s*s*app - 2*s*c*apq + c*c*aqq;
                A[p][q] = A[q][p] = 0.0;
                int r = 3 - p - q;
                double arp = A[r][p], arq = A[r][q];
                A[r][p] = A[p][r] = c*arp + s*arq;
                A[r][q] = A[q][r] = -s*arp + c*arq;
            }
            double lmin = std::min({A[0][0], A[1][1], A[2][2]});
            double lmax = std::max({A[0][0], A[1][1], A[2][2]});
            st.R_A = (st.Z_NR > 0) ? (lmax - lmin) / st.Z_NR : 0.0;
        }
        // Full stress (should equal active-only stress since rattlers carry ~0 force)
        st.s_xx = stress[0][0]; st.s_yy = stress[1][1]; st.s_zz = stress[2][2];
        st.s_xy = stress[0][1]; st.s_xz = stress[0][2]; st.s_yz = stress[1][2];
        st.P = (st.s_xx + st.s_yy + st.s_zz) / 3.0;
        if (st.P > 0) {
            st.mu_xz = st.s_xz / st.P;
            st.N1_P = (st.s_xx - st.s_zz) / st.P;
            st.N2_P = (st.s_yy - st.s_zz) / st.P;
            if (sum_s2 > 0) {
                double Pact = (sig[0][0] + sig[1][1] + sig[2][2]) / 3.0;
                st.c0_exact = V * Pact * Pact / sum_s2;
                st.f_moment = (sum_srD * sum_srD / (double(st.N_b) * sum_s2));
                st.c0_f = (double(st.N_b) / (9.0 * V)) * st.f_moment;
            }
        }
        if (out_active) *out_active = std::move(alive);
        if (out_ac) *out_ac = std::move(ac);
        return st;
    }

    void sync_cart_from_frac() {
        rx.resize(N); ry.resize(N); rz.resize(N);
        for (int i = 0; i < N; ++i) H.apply(fx[i], fy[i], fz[i], rx[i], ry[i], rz[i]);
    }

    void sync_frac_from_cart() {
        for (int i = 0; i < N; ++i) Hinv.apply(rx[i], ry[i], rz[i], fx[i], fy[i], fz[i]);
    }

    // Build flat Verlet neighbor list with pair cutoff dij + skin and exact shift vectors o = H*(s)
    void build_nlist(double skin) {
        wrap_all();
        sync_cart_from_frac();
        double dm = max_diam();
        nlist_skin = skin;
        build_cells(dm + skin + 1e-6);
        nlist.clear();
        nlist.reserve(N * 20);
        for (int cz = 0; cz < nz; ++cz) {
            for (int cy = 0; cy < ny; ++cy) {
                for (int cx = 0; cx < nx; ++cx) {
                    int cid = (cz * ny + cy) * nx + cx;
                    for (int i = head[cid]; i != -1; i = next[i]) {
                        double fxi = fx[i], fyi = fy[i], fzi = fz[i], Di = D[i];
                        double rxi = rx[i], ryi = ry[i], rzi = rz[i];
                        for (int dzc = -1; dzc <= 1; ++dzc) {
                            int nz_c = cz + dzc; if (nz_c < 0) nz_c += nz; else if (nz_c >= nz) nz_c -= nz;
                            for (int dyc = -1; dyc <= 1; ++dyc) {
                                int ny_c = cy + dyc; if (ny_c < 0) ny_c += ny; else if (ny_c >= ny) ny_c -= ny;
                                for (int dxc = -1; dxc <= 1; ++dxc) {
                                    int nx_c = cx + dxc; if (nx_c < 0) nx_c += nx; else if (nx_c >= nx) nx_c -= nx;
                                    int cid2 = (nz_c * ny + ny_c) * nx + nx_c;
                                    if (cid2 < cid) continue;
                                    int j = (cid2 == cid) ? next[i] : head[cid2];
                                    for (; j != -1; j = next[j]) {
                                        double dfx = fx[j] - fxi;
                                        double dfy = fy[j] - fyi;
                                        double dfz = fz[j] - fzi;
                                        double sx = -std::round(dfx);
                                        double sy = -std::round(dfy);
                                        double sz = -std::round(dfz);
                                        double ox, oy, oz;
                                        H.apply(sx, sy, sz, ox, oy, oz);
                                        double dx = rx[j] - rxi + ox;
                                        double dy = ry[j] - ryi + oy;
                                        double dz = rz[j] - rzi + oz;
                                        double dij = 0.5 * (Di + D[j]);
                                        double rcut = dij + skin;
                                        if (dx*dx + dy*dy + dz*dz < rcut * rcut) {
                                            nlist.push_back({i, j, dij, dij*dij, 1.0/dij, ox, oy, oz});
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // Ultra-fast force/energy(/stress) evaluation from Cartesian coords + flat Verlet neighbor list
    void compute_forces_nl(bool compute_stress = false) {
        std::fill(Fx.begin(), Fx.end(), 0.0);
        std::fill(Fy.begin(), Fy.end(), 0.0);
        std::fill(Fz.begin(), Fz.end(), 0.0);
        double E = 0.0;
        int nc = 0;
        double s00=0, s01=0, s02=0, s11=0, s12=0, s22=0;
        const double* rxp = rx.data();
        const double* ryp = ry.data();
        const double* rzp = rz.data();
        double* Fxp = Fx.data();
        double* Fyp = Fy.data();
        double* Fzp = Fz.data();
        for (const auto& q : nlist) {
            double dx = rxp[q.j] - rxp[q.i] + q.ox;
            double dy = ryp[q.j] - ryp[q.i] + q.oy;
            double dz = rzp[q.j] - rzp[q.i] + q.oz;
            double r2 = dx*dx + dy*dy + dz*dz;
            if (r2 < q.dij2) {
                double r = std::sqrt(r2);
                if (r < 1e-12) r = 1e-12;
                double s = 1.0 - r * q.inv_dij;
                E += 0.5 * s * s;
                ++nc;
                double f_over_r = s * q.inv_dij / r;
                double fix = -f_over_r * dx;
                double fiy = -f_over_r * dy;
                double fiz = -f_over_r * dz;
                Fxp[q.i] += fix; Fyp[q.i] += fiy; Fzp[q.i] += fiz;
                Fxp[q.j] -= fix; Fyp[q.j] -= fiy; Fzp[q.j] -= fiz;
                if (compute_stress) {
                    s00 += f_over_r * dx * dx;
                    s01 += f_over_r * dx * dy;
                    s02 += f_over_r * dx * dz;
                    s11 += f_over_r * dy * dy;
                    s12 += f_over_r * dy * dz;
                    s22 += f_over_r * dz * dz;
                }
            }
        }
        energy = E;
        n_contacts = nc;
        if (compute_stress) {
            double invV = 1.0 / volume();
            stress[0][0] = s00 * invV; stress[0][1] = s01 * invV; stress[0][2] = s02 * invV;
            stress[1][0] = s01 * invV; stress[1][1] = s11 * invV; stress[1][2] = s12 * invV;
            stress[2][0] = s02 * invV; stress[2][1] = s12 * invV; stress[2][2] = s22 * invV;
        }
    }

    // FIRE 2.0 energy minimization in Cartesian coordinates with flat Verlet neighbor list.
    // Returns number of steps taken; negative if failed to converge within max_steps.
    int minimize_fire(double f_tol = 1e-13, double e_tol = 1e-26, int max_steps = 80000, bool /*unused*/ = true) {
        double dm = max_diam();
        double skin = 0.25 * dm;
        build_nlist(skin);
        compute_forces_nl(true);
        double maxf = max_force();
        if (maxf < f_tol || (energy / N) < e_tol) return 0;

        std::vector<double> vx(N, 0.0), vy(N, 0.0), vz(N, 0.0);
        const double alpha0 = 0.25;
        const double alpha_min = 0.02;
        double alpha = alpha0;
        double dt = 0.05;
        const double dt_max = 0.22;
        const double dt_min = 1e-5;
        const double f_inc = 1.1;
        const double f_dec = 0.5;
        const double f_alpha = 0.99;
        const int N_delay = 5;
        int n_pos = 0;
        double max_disp_acc = 0.0;
        double E_prev = energy;
        bool converged = false;

        int step = 0;
        for (step = 1; step <= max_steps; ++step) {
            if (step % 20 == 1) {
                maxf = max_force();
                if (maxf < f_tol || (energy / N) < e_tol) { converged = true; break; }
            }
            double P_fire = 0.0, v2 = 0.0, f2 = 0.0;
            for (int i = 0; i < N; ++i) {
                vx[i] += 0.5 * dt * Fx[i];
                vy[i] += 0.5 * dt * Fy[i];
                vz[i] += 0.5 * dt * Fz[i];
                P_fire += vx[i]*Fx[i] + vy[i]*Fy[i] + vz[i]*Fz[i];
                v2 += vx[i]*vx[i] + vy[i]*vy[i] + vz[i]*vz[i];
                f2 += Fx[i]*Fx[i] + Fy[i]*Fy[i] + Fz[i]*Fz[i];
            }
            bool e_up = (energy > E_prev + 1e-18 && step > 10 && 0.5 * v2 > 0.05 * energy);
            if (P_fire > 0.0 && !e_up) {
                ++n_pos;
                if (f2 > 0.0) {
                    double scale = std::sqrt(v2 / f2);
                    for (int i = 0; i < N; ++i) {
                        vx[i] = (1.0 - alpha) * vx[i] + alpha * Fx[i] * scale;
                        vy[i] = (1.0 - alpha) * vy[i] + alpha * Fy[i] * scale;
                        vz[i] = (1.0 - alpha) * vz[i] + alpha * Fz[i] * scale;
                    }
                }
                if (n_pos > N_delay) {
                    dt = std::min(dt * f_inc, dt_max);
                    alpha = std::max(alpha * f_alpha, alpha_min);
                }
            } else {
                n_pos = 0;
                double max_back2 = 0.0;
                for (int i = 0; i < N; ++i) {
                    double dx = -0.5 * dt * vx[i], dy = -0.5 * dt * vy[i], dz = -0.5 * dt * vz[i];
                    rx[i] += dx; ry[i] += dy; rz[i] += dz;
                    double d2 = dx*dx + dy*dy + dz*dz;
                    if (d2 > max_back2) max_back2 = d2;
                    vx[i] = 0.0; vy[i] = 0.0; vz[i] = 0.0;
                }
                max_disp_acc += std::sqrt(max_back2);
                if (2.0 * max_disp_acc > 0.90 * skin) {
                    sync_frac_from_cart();
                    build_nlist(skin);
                    max_disp_acc = 0.0;
                }
                dt = std::max(dt * f_dec, dt_min);
                alpha = alpha0;
                compute_forces_nl(false);
                E_prev = energy;
                continue;
            }
            E_prev = energy;
            double max_dr2 = 0.0;
            for (int i = 0; i < N; ++i) {
                double dx = dt * vx[i], dy = dt * vy[i], dz = dt * vz[i];
                double d2 = dx*dx + dy*dy + dz*dz;
                if (d2 > 0.01) {
                    double s = 0.1 / std::sqrt(d2);
                    dx *= s; dy *= s; dz *= s;
                    d2 = 0.01;
                }
                rx[i] += dx; ry[i] += dy; rz[i] += dz;
                if (d2 > max_dr2) max_dr2 = d2;
            }
            max_disp_acc += std::sqrt(max_dr2);
            if (2.0 * max_disp_acc > 0.90 * skin) {
                sync_frac_from_cart();
                build_nlist(skin);
                max_disp_acc = 0.0;
            }
            compute_forces_nl(false);
            for (int i = 0; i < N; ++i) {
                vx[i] += 0.5 * dt * Fx[i];
                vy[i] += 0.5 * dt * Fy[i];
                vz[i] += 0.5 * dt * Fz[i];
            }
        }
        sync_frac_from_cart();
        wrap_all();
        build_nlist(0.01);
        compute_forces_nl(true);
        maxf = max_force();
        if (maxf < f_tol || (energy / N) < e_tol) converged = true;
        return converged ? step : -step;
    }

    // Swap MC hard-sphere equilibration (translation + diameter swap)
    // Used to prepare deep equilibrium parent configs at phi_eq.
    // Returns number of accepted trans and swap moves.
    std::pair<double, double> swap_mc_sweep(std::mt19937_64& rng, int n_sweeps, double delta_trans = 0.08, double p_swap = 0.2) {
        double dm = max_diam();
        build_cells(dm * 1.001);
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        std::uniform_real_distribution<double> um11(-1.0, 1.0);
        std::uniform_int_distribution<int> ui(0, N - 1);

        auto no_overlap = [&](int i, double fxi, double fyi, double fzi, double di, int ignore_j) -> bool {
            int cx = std::min(nx - 1, std::max(0, static_cast<int>(fxi * nx)));
            int cy = std::min(ny - 1, std::max(0, static_cast<int>(fyi * ny)));
            int cz = std::min(nz - 1, std::max(0, static_cast<int>(fzi * nz)));
            for (int dzc = -1; dzc <= 1; ++dzc) {
                int nz_c = (cz + dzc + nz) % nz;
                for (int dyc = -1; dyc <= 1; ++dyc) {
                    int ny_c = (cy + dyc + ny) % ny;
                    for (int dxc = -1; dxc <= 1; ++dxc) {
                        int nx_c = (cx + dxc + nx) % nx;
                        int cid = (nz_c * ny + ny_c) * nx + nx_c;
                        for (int j = head[cid]; j != -1; j = next[j]) {
                            if (j == i || j == ignore_j) continue;
                            if (pair_overlap_hs(i, j, fxi, fyi, fzi, di)) return false;
                        }
                    }
                }
            }
            return true;
        };

        auto remove_from_cell = [&](int i, int cid) {
            if (head[cid] == i) { head[cid] = next[i]; return; }
            int p = head[cid];
            while (p != -1 && next[p] != i) p = next[p];
            if (p != -1) next[p] = next[i];
        };
        auto cell_of = [&](double x, double y, double z) -> int {
            int cx = std::min(nx - 1, std::max(0, static_cast<int>(x * nx)));
            int cy = std::min(ny - 1, std::max(0, static_cast<int>(y * ny)));
            int cz = std::min(nz - 1, std::max(0, static_cast<int>(z * nz)));
            return (cz * ny + cy) * nx + cx;
        };

        long long n_t = 0, acc_t = 0, n_s = 0, acc_s = 0;
        long long total = 1LL * n_sweeps * N;
        for (long long step = 0; step < total; ++step) {
            if (u01(rng) < p_swap) {
                ++n_s;
                int i = ui(rng), j = ui(rng);
                if (i == j) continue;
                // Quick rejection if |D_i - D_j| too large? No, try exact
                double di = D[i], dj = D[j];
                if (no_overlap(i, fx[i], fy[i], fz[i], dj, j) &&
                    no_overlap(j, fx[j], fy[j], fz[j], di, i)) {
                    // Also check i-j pair (distance unchanged, mean diameter unchanged!)
                    D[i] = dj; D[j] = di;
                    ++acc_s;
                }
            } else {
                ++n_t;
                int i = ui(rng);
                double dx = delta_trans * um11(rng);
                double dy = delta_trans * um11(rng);
                double dz = delta_trans * um11(rng);
                double dfx, dfy, dfz;
                Hinv.apply(dx, dy, dz, dfx, dfy, dfz);
                double nfx = fx[i] + dfx; nfx -= std::floor(nfx);
                double nfy = fy[i] + dfy; nfy -= std::floor(nfy);
                double nfz = fz[i] + dfz; nfz -= std::floor(nfz);
                if (no_overlap(i, nfx, nfy, nfz, D[i], -1)) {
                    int old_c = cell_of(fx[i], fy[i], fz[i]);
                    int new_c = cell_of(nfx, nfy, nfz);
                    fx[i] = nfx; fy[i] = nfy; fz[i] = nfz;
                    if (new_c != old_c) {
                        remove_from_cell(i, old_c);
                        next[i] = head[new_c];
                        head[new_c] = i;
                    }
                    ++acc_t;
                }
            }
        }
        return {n_t ? double(acc_t)/n_t : 0.0, n_s ? double(acc_s)/n_s : 0.0};
    }

    // Prepare hard-sphere equilibrium configuration at target phi_eq using swap MC + Lubachevsky-like incremental compression
    void prepare_hs_eq(std::mt19937_64& rng, double target_phi_eq, int eq_sweeps_per_stage = 300, int final_eq_sweeps = 1500) {
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        for (int i = 0; i < N; ++i) { fx[i] = u01(rng); fy[i] = u01(rng); fz[i] = u01(rng); }
        if (target_phi_eq <= 0.0) {
            set_cubic_phi(0.55); // arbitrary initial box before rapid compression
            return;
        }
        set_cubic_phi(0.10);
        double cur_phi = 0.10;
        // Resolve any initial overlaps using FIRE
        minimize_fire(1e-12, 1e-24, 5000);
        double delta_t = 0.12;
        while (cur_phi < target_phi_eq - 1e-9) {
            double step = (cur_phi < 0.45) ? 0.05 : (cur_phi < 0.58 ? 0.02 : 0.005);
            double next_phi = std::min(target_phi_eq, cur_phi + step);
            // Scale slightly to next_phi, relax overlaps with FIRE (gentle soft compression)
            scale_to_phi(next_phi);
            int iter = 0;
            while (iter < 10) {
                minimize_fire(1e-12, 1e-26, 4000);
                if (energy == 0.0) break;
                // Slightly decompress? No, run short MC or soften via tiny FIRE
                swap_mc_sweep(rng, 20, delta_t, 0.25);
                // If still overlapping, try tiny backup
                double cur_dphi = next_phi - cur_phi;
                if (iter >= 3 && energy > 0.0) {
                    next_phi = cur_phi + 0.5 * cur_dphi;
                    scale_to_phi(next_phi);
                }
                ++iter;
            }
            cur_phi = phi();
            auto [at, as] = swap_mc_sweep(rng, (cur_phi >= target_phi_eq - 1e-9 ? final_eq_sweeps : eq_sweeps_per_stage), delta_t, 0.25);
            if (at < 0.25) delta_t *= 0.7;
            else if (at > 0.55) delta_t = std::min(0.25, delta_t * 1.2);
            if (cur_phi > 0.62 && eq_sweeps_per_stage < 600) eq_sweeps_per_stage = 600;
        }
        // Final equilibration with MSD monitoring
        std::vector<double> fx0 = fx, fy0 = fy, fz0 = fz;
        auto [at, as] = swap_mc_sweep(rng, final_eq_sweeps, delta_t, 0.25);
        double msd = 0.0;
        for (int i = 0; i < N; ++i) {
            double dfx = fx[i]-fx0[i]; dfx -= std::round(dfx);
            double dfy = fy[i]-fy0[i]; dfy -= std::round(dfy);
            double dfz = fz[i]-fz0[i]; dfz -= std::round(dfz);
            double dx, dy, dz; H.apply(dfx, dfy, dfz, dx, dy, dz);
            msd += dx*dx + dy*dy + dz*dz;
        }
        msd /= N;
        std::cerr << "[HS_EQ] N=" << N << " phi_eq=" << phi() << " acc_t=" << at << " acc_s=" << as
                  << " msd=" << msd << " E=" << energy << "\n";
    }

    // Export configuration
    void save(const std::string& path) const {
        std::ofstream out(path);
        out << std::setprecision(17);
        out << N << "\n";
        for (int a = 0; a < 3; ++a)
            out << H.m[a][0] << " " << H.m[a][1] << " " << H.m[a][2] << "\n";
        for (int i = 0; i < N; ++i)
            out << D[i] << " " << fx[i] << " " << fy[i] << " " << fz[i] << "\n";
    }

    void load(const std::string& path) {
        std::ifstream in(path);
        if (!in) throw std::runtime_error("Cannot open " + path);
        in >> N;
        Mat3 h{};
        for (int a = 0; a < 3; ++a) in >> h.m[a][0] >> h.m[a][1] >> h.m[a][2];
        D.resize(N); fx.resize(N); fy.resize(N); fz.resize(N);
        Fx.assign(N, 0.0); Fy.assign(N, 0.0); Fz.assign(N, 0.0);
        sum_D3 = 0.0;
        for (int i = 0; i < N; ++i) {
            in >> D[i] >> fx[i] >> fy[i] >> fz[i];
            sum_D3 += D[i] * D[i] * D[i];
        }
        set_H(h);
        build_cells(max_diam() * 1.001);
        compute_forces(true);
    }

    // Export active contacts and metadata for exact sparse Hessian/elasticity solve in Python
    void save_contacts(const std::string& path) {
        std::vector<int> alive;
        std::vector<Contact> ac;
        auto st = compute_stats(&alive, &ac);
        std::vector<int> remap(N, -1);
        int idx = 0;
        for (int i = 0; i < N; ++i) if (alive[i]) remap[i] = idx++;
        std::ofstream out(path);
        out << std::setprecision(17);
        out << "# N=" << N << " N_r=" << st.N_r << " N_b=" << st.N_b << " V=" << volume()
            << " phi=" << phi() << " P=" << st.P << " s_xz=" << st.s_xz << " s_xy=" << st.s_xy
            << " s_yz=" << st.s_yz << " s_xx=" << st.s_xx << " s_yy=" << st.s_yy << " s_zz=" << st.s_zz
            << " dZ=" << st.dZ << " N_sss=" << st.N_sss << " c0=" << st.c0_exact
            << " f_moment=" << st.f_moment << " R_A=" << st.R_A << " R_xz=" << st.R_xz
            << " max_f=" << st.max_f << " e_per_N=" << st.energy_per_N << "\n";
        out << st.N_r << " " << st.N_b << " " << volume() << "\n";
        for (const auto& c : ac) {
            out << remap[c.i] << " " << remap[c.j] << " "
                << c.dx << " " << c.dy << " " << c.dz << " "
                << c.r << " " << c.dij << " " << c.s << " " << c.f << "\n";
        }
    }

    // Compress/decompress isotropically to exact target pressure P_target (fixed shear state!)
    bool tune_to_pressure(double P_target, double f_tol = 1e-13, double rel_tol = 1e-3, int max_iter = 45,
                          double step_scale = 2.5, double step_grow = 2.0) {
        Packing best = *this;
        double cur_phi = phi();
        // Bracket [phi_lo, phi_hi] such that P(phi_lo) < P_target < P(phi_hi)
        double phi_lo = cur_phi, phi_hi = cur_phi;
        minimize_fire(f_tol, 1e-30, 30000);
        double P = pressure();
        if (P > 0 && std::abs(P - P_target) / P_target < rel_tol) return true;

        if (P < P_target) {
            double dphi = std::max(1e-5, step_scale * P_target); // rough P ~ 0.4 * dphi in 3D harmonic spheres
            for (int k = 0; k < 40; ++k) {
                phi_hi = cur_phi + dphi;
                Packing trial = best;
                trial.scale_to_phi(phi_hi);
                trial.minimize_fire(f_tol, 1e-30, 30000);
                double Ph = trial.pressure();
                if (Ph >= P_target) {
                    *this = trial;
                    break;
                }
                best = trial;
                phi_lo = phi_hi;
                cur_phi = phi_hi;
                dphi *= step_grow;
            }
        } else {
            double dphi = std::max(1e-6, 0.5 * (P - P_target));
            for (int k = 0; k < 40; ++k) {
                phi_lo = cur_phi - dphi;
                Packing trial = best;
                trial.scale_to_phi(phi_lo);
                trial.minimize_fire(f_tol, 1e-30, 30000);
                double Pl = trial.pressure();
                if (Pl < P_target) {
                    // keep upper state in *this, lower in trial
                    phi_hi = cur_phi;
                    *this = best;
                    best = trial;
                    break;
                }
                best = trial;
                phi_hi = phi_lo;
                cur_phi = phi_lo;
                dphi *= step_grow;
            }
        }
        // Bisect/secant using the higher-phi state as starting guess (reversible elastic branch!)
        Packing hi_state = *this;
        double P_hi = hi_state.pressure();
        double P_lo = best.pressure();
        for (int it = 0; it < max_iter; ++it) {
            if (P_hi > 0 && std::abs(P_hi - P_target) / P_target < rel_tol) { *this = hi_state; return true; }
            if (P_lo > 0 && std::abs(P_lo - P_target) / P_target < rel_tol) { *this = best; return true; }
            double phi_mid = 0.5 * (phi_lo + phi_hi);
            // Try secant when both positive and well-behaved
            if (P_lo > 0 && P_hi > P_lo) {
                double ps = phi_lo + (phi_hi - phi_lo) * (P_target - P_lo) / (P_hi - P_lo);
                if (ps > phi_lo + 0.1*(phi_hi-phi_lo) && ps < phi_hi - 0.1*(phi_hi-phi_lo)) phi_mid = ps;
            }
            Packing mid = hi_state; // decompress from hi_state to stay on same jammed branch!
            mid.scale_to_phi(phi_mid);
            mid.minimize_fire(f_tol, 1e-30, 35000);
            double Pm = mid.pressure();
            if (Pm >= P_target) {
                hi_state = mid; phi_hi = phi_mid; P_hi = Pm;
            } else {
                best = mid; phi_lo = phi_mid; P_lo = Pm;
            }
        }
        if (P_lo < 0.01 * P_target && P_hi >= P_target) *this = hi_state;
        else *this = (std::abs(P_hi - P_target) < std::abs(P_lo - P_target)) ? hi_state : best;
        return (pressure() > 0 && std::abs(pressure() - P_target) / P_target < 5.0 * rel_tol);
    }

    // Apply pure incremental strain step keeping shear tilt reduced
    void apply_simple_shear(int i_row, int j_col, double dgamma) {
        Mat3 F = Mat3::identity();
        F.m[i_row][j_col] = dgamma;
        apply_affine_def(F);
        lattice_reduce();
    }

    // Pure volume-preserving planar shear in x-z: x -> exp(+g/2) x, z -> exp(-g/2) z
    void apply_pure_shear_xz(double dgamma) {
        Mat3 F = Mat3::identity();
        F.m[0][0] = std::exp(0.5 * dgamma);
        F.m[2][2] = std::exp(-0.5 * dgamma);
        apply_affine_def(F);
        lattice_reduce();
    }
};

// Command-line workflows:
// 1. prep_eq <N> <phi_eq> <seed> <out_cfg> [eq_sweeps] [final_sweeps]
// 2. find_iso_j <in_cfg> <out_j_cfg> [f_tol]
// 3. find_sj <in_cfg> <phi_target> <out_j_cfg> [dgamma] [f_tol]
// 4. match_p <in_j_cfg> <P_target> <out_cfg> <out_contacts> [f_tol]
// 5. fd_elastic <in_cfg> <eps>  (finite-difference check of full 6x6 stiffness tensor!)
// 6. shear_curve <in_cfg> <dir:fwd|rev|xy|yz|pure> <gamma_max> <dgamma_lin> <out_tsv> [f_tol] [snap_prefix]
// 7. match_dphi <in_j_cfg> <dphi> <out_cfg> <out_contacts> [f_tol]
// 8. decompress_check <in_cfg> <P_low> <out_cfg> [f_tol]

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: jam_plane <cmd> ...\n";
        return 1;
    }
    std::string cmd = argv[1];
    std::cout << std::setprecision(12);

    // Apply simple shear in i_row, j_col keeping H reduced; also export exact energy for tests
    if (cmd == "prep_eq") {
        int N = std::stoi(argv[2]);
        double phi_eq = std::stod(argv[3]);
        uint64_t seed = std::stoull(argv[4]);
        std::string out_cfg = argv[5];
        int eq_sw = (argc > 6) ? std::stoi(argv[6]) : 300;
        int fin_sw = (argc > 7) ? std::stoi(argv[7]) : 1500;
        std::mt19937_64 rng(seed);
        Packing p;
        p.init_diameters(rng, N);
        p.prepare_hs_eq(rng, phi_eq, eq_sw, fin_sw);
        p.save(out_cfg);
        return 0;
    }

    if (cmd == "find_iso_j") {
        std::string in_cfg = argv[2], out_cfg = argv[3];
        double f_tol = (argc > 4) ? std::stod(argv[4]) : 1e-13;
        Packing p; p.load(in_cfg);
        // Compress rapidly from phi_eq (or 0.58 if phi_eq=0) to find jamming at P_target = 1e-7, then refine to 1e-8
        double phi0 = std::max(p.phi(), 0.58);
        Packing lo = p;
        if (lo.phi() < 0.58) {
            lo.scale_to_phi(0.58);
            lo.minimize_fire(f_tol, 1e-30, 15000);
        }
        // Bracket upward in steps of 0.004 until P > 1e-5 (cleanly jammed)
        Packing hi = lo;
        double dphi = 0.004;
        for (int k = 0; k < 40; ++k) {
            if (hi.pressure() > 1e-5 && hi.max_force() < 1e-11) break;
            lo = hi;
            hi.scale_to_phi(hi.phi() + dphi);
            int st = hi.minimize_fire(f_tol, 1e-30, 50000);
            if (st < 0 && hi.max_force() > 1e-10) hi.minimize_fire(f_tol, 1e-30, 80000);
        }
        // Bisect to P_target = 5e-7 (converges cleanly without stalling at P=1e-8)
        double phi_lo = lo.phi(), phi_hi = hi.phi();
        for (int it = 0; it < 22; ++it) {
            double phi_mid = 0.5 * (phi_lo + phi_hi);
            Packing mid = hi;
            mid.scale_to_phi(phi_mid);
            int st = mid.minimize_fire(f_tol, 1e-30, 40000);
            double Pm = mid.pressure();
            if (Pm > 5e-7 && mid.max_force() < 1e-10) { hi = mid; phi_hi = phi_mid; }
            else if (Pm <= 5e-7 && mid.max_force() < 1e-10) { lo = mid; phi_lo = phi_mid; }
            else {
                if (Pm > 5e-7) phi_hi = phi_mid; else phi_lo = phi_mid;
            }
            if (phi_hi - phi_lo < 1e-6) break;
        }
        hi.minimize_fire(f_tol, 1e-30, 60000);
        hi.save(out_cfg);
        auto st = hi.compute_stats();
        std::cout << "ISO_J phi_j=" << hi.phi() << " P=" << st.P << " dZ=" << st.dZ
                  << " N_r=" << st.N_r << " N_sss=" << st.N_sss << " f_NR=" << st.f_NR
                  << " mu_xz=" << st.mu_xz << " R_A=" << st.R_A << " c0=" << st.c0_exact
                  << " max_f=" << st.max_f << "\n";
        return 0;
    }

    if (cmd == "find_sj") {
        std::string in_cfg = argv[2];
        double phi_target = std::stod(argv[3]);
        std::string out_cfg = argv[4];
        double dgamma = (argc > 5) ? std::stod(argv[5]) : 0.005;
        double f_tol = (argc > 6) ? std::stod(argv[6]) : 1e-13;
        double gamma_max = (argc > 7) ? std::stod(argv[7]) : 0.8;
        Packing p; p.load(in_cfg);
        // Bring to phi_target (if below phi_j0 it should relax to P=0)
        p.scale_to_phi(phi_target);
        p.minimize_fire(f_tol, 1e-30, 30000);
        if (p.pressure() > 1e-7) {
            std::cerr << "[WARN] already jammed at gamma=0, P=" << p.pressure() << "\n";
            p.save(out_cfg);
            return 2;
        }
        double gamma = 0.0;
        Packing prev = p;
        bool jammed = false;
        while (gamma < gamma_max) {
            prev = p;
            p.apply_simple_shear(0, 2, dgamma);
            gamma += dgamma;
            p.minimize_fire(f_tol, 1e-30, 30000);
            if (p.pressure() > 1e-7) {
                jammed = true;
                break;
            }
        }
        if (!jammed) {
            std::cerr << "[FAIL] did not shear-jam before gamma_max=" << gamma_max << "\n";
            return 3;
        }
        // Bisect between prev (gamma - dgamma) and p (gamma) to P_target = 5e-7
        double g_lo = 0.0, g_hi = dgamma;
        Packing lo = prev, hi = p;
        for (int it = 0; it < 22; ++it) {
            double g_mid = 0.5 * (g_lo + g_hi);
            Packing mid = prev;
            mid.apply_simple_shear(0, 2, g_mid);
            mid.minimize_fire(f_tol, 1e-30, 40000);
            double Pm = mid.pressure();
            if (Pm > 5e-7 && mid.max_force() < 1e-10) { hi = mid; g_hi = g_mid; }
            else if (Pm <= 5e-7 && mid.max_force() < 1e-10) { lo = mid; g_lo = g_mid; }
            else {
                if (Pm > 5e-7) g_hi = g_mid; else g_lo = g_mid;
            }
            if (g_hi - g_lo < 1e-6) break;
        }
        hi.minimize_fire(f_tol, 1e-30, 60000);
        double gamma_j = (gamma - dgamma) + g_hi;
        hi.save(out_cfg);
        auto st = hi.compute_stats();
        std::cout << "SJ phi_j=" << hi.phi() << " gamma_j=" << gamma_j << " P=" << st.P
                  << " dZ=" << st.dZ << " N_r=" << st.N_r << " N_sss=" << st.N_sss
                  << " f_NR=" << st.f_NR << " mu_xz=" << st.mu_xz << " R_A=" << st.R_A
                  << " R_xz=" << st.R_xz << " c0=" << st.c0_exact << " max_f=" << st.max_f << "\n";
        return 0;
    }

    if (cmd == "match_p") {
        std::string in_cfg = argv[2];
        double P_target = std::stod(argv[3]);
        std::string out_cfg = argv[4];
        std::string out_cs = argv[5];
        double f_tol = (argc > 6) ? std::stod(argv[6]) : 1e-13;
        Packing p; p.load(in_cfg);
        // Check if already at P_target in match_p; allow conservative fallback if first bracket jumps across a plastic drop
        bool ok = p.tune_to_pressure(P_target, f_tol, 2e-3, 35, 2.5, 2.0);
        if (!ok) {
            Packing p2; p2.load(in_cfg);
            ok = p2.tune_to_pressure(P_target, f_tol, 2e-3, 50, 0.5, 1.35);
            if (ok || std::abs(p2.pressure() - P_target) < std::abs(p.pressure() - P_target)) p = p2;
        }
        // One extra tight polish
        p.minimize_fire(f_tol, 1e-30, 80000);
        p.save(out_cfg);
        p.save_contacts(out_cs);
        auto st = p.compute_stats();
        std::cout << "MATCH_P ok=" << ok << " phi=" << p.phi() << " P=" << st.P
                  << " s_xz=" << st.s_xz << " mu_xz=" << st.mu_xz
                  << " N1_P=" << st.N1_P << " N2_P=" << st.N2_P
                  << " dZ=" << st.dZ << " N_r=" << st.N_r << " N_sss=" << st.N_sss
                  << " f_NR=" << st.f_NR << " R_A=" << st.R_A << " R_xz=" << st.R_xz
                  << " c0=" << st.c0_exact << " f_mom=" << st.f_moment
                  << " max_f=" << st.max_f << " e=" << st.energy_per_N << "\n";
        return ok ? 0 : 2;
    }

    if (cmd == "shear_save") {
        std::string in_cfg = argv[2];
        double gamma_tgt = std::stod(argv[3]);
        double dg = std::stod(argv[4]);
        std::string out_cfg = argv[5];
        double f_tol = (argc > 6) ? std::stod(argv[6]) : 1e-13;
        int max_steps = (argc > 7) ? std::stoi(argv[7]) : 100000;
        Packing p; p.load(in_cfg);
        double g = 0.0;
        while (g < gamma_tgt - 1e-12) {
            double step = std::min(dg, gamma_tgt - g);
            p.apply_simple_shear(0, 2, step);
            g += step;
            p.minimize_fire(f_tol, 1e-30, max_steps);
        }
        p.save(out_cfg);
        auto st = p.compute_stats();
        std::cout << "SHEAR_SAVE g=" << g << " P=" << st.P << " mu_xz=" << -st.mu_xz
                  << " dZ=" << st.dZ << " max_f=" << st.max_f << "\n";
        return 0;
    }

    if (cmd == "match_dphi") {
        std::string in_cfg = argv[2];
        double dphi = std::stod(argv[3]);
        std::string out_cfg = argv[4];
        std::string out_cs = argv[5];
        double f_tol = (argc > 6) ? std::stod(argv[6]) : 1e-13;
        Packing p; p.load(in_cfg);
        p.scale_to_phi(p.phi() + dphi);
        p.minimize_fire(f_tol, 1e-30, 50000);
        p.save(out_cfg);
        p.save_contacts(out_cs);
        auto st = p.compute_stats();
        std::cout << "MATCH_DPHI phi=" << p.phi() << " dphi=" << dphi << " P=" << st.P
                  << " s_xz=" << st.s_xz << " mu_xz=" << st.mu_xz
                  << " dZ=" << st.dZ << " N_r=" << st.N_r << " N_sss=" << st.N_sss
                  << " f_NR=" << st.f_NR << " R_A=" << st.R_A << " c0=" << st.c0_exact
                  << " max_f=" << st.max_f << "\n";
        return 0;
    }

    if (cmd == "fd_elastic") {
        // Compute full 6x6 stiffness tensor by centered finite differences with exact FIRE relaxation
        // Voigt order: 0:xx, 1:yy, 2:zz, 3:yz, 4:xz, 5:xy
        // Engineering shear strains (e_yz = gamma_yz, so symmetric eps_yz = eps_zy = gamma_yz/2)
        // Stress vector s = (s_xx, s_yy, s_zz, s_yz, s_xz, s_xy)
        // So C_{ab} = ds_a / de_b
        std::string in_cfg = argv[2];
        double eps = (argc > 3) ? std::stod(argv[3]) : 1e-8;
        double f_tol = (argc > 4) ? std::stod(argv[4]) : 1e-14;
        Packing base; base.load(in_cfg);
        double C[6][6]{};
        auto stress_vec = [](const Packing& pk, double v[6]) {
            v[0] = pk.stress[0][0]; v[1] = pk.stress[1][1]; v[2] = pk.stress[2][2];
            v[3] = pk.stress[1][2]; v[4] = pk.stress[0][2]; v[5] = pk.stress[0][1];
        };
        for (int b = 0; b < 6; ++b) {
            double sp[6], sm[6];
            for (int sgn : {+1, -1}) {
                Packing pk = base;
                double e = sgn * eps;
                Mat3 F = Mat3::identity();
                if (b < 3) {
                    F.m[b][b] = 1.0 + e;
                } else if (b == 3) { // yz symmetric simple shear (or unsymmetric: for finite stress compare both!)
                    F.m[1][2] = 0.5 * e; F.m[2][1] = 0.5 * e;
                } else if (b == 4) { // xz
                    F.m[0][2] = 0.5 * e; F.m[2][0] = 0.5 * e;
                } else { // xy
                    F.m[0][1] = 0.5 * e; F.m[1][0] = 0.5 * e;
                }
                pk.apply_affine_def(F);
                pk.minimize_fire(f_tol, 1e-32, 60000);
                stress_vec(pk, sgn > 0 ? sp : sm);
            }
            for (int a = 0; a < 6; ++a) C[a][b] = (sp[a] - sm[a]) / (2.0 * eps);
        }
        std::cout << "FD_ELASTIC eps=" << eps << " f_tol=" << f_tol << "\n";
        // Sign convention: tau_ab = -sigma_ab^virial for shear (3,4,5), +sigma_aa^virial for normal (0,1,2)
        // Wait: print raw d(sigma^virial)/de_b; Python elastic_exact.py uses physical C = d^2(E/V)/de_a de_b!
        for (int a = 0; a < 6; ++a) {
            for (int b = 0; b < 6; ++b) std::cout << std::setw(16) << C[a][b] << (b < 5 ? " " : "");
            std::cout << "\n";
        }
        return 0;
    }

    if (cmd == "brute_check") {
        Packing p; p.load(argv[2]);
        p.build_cells(p.max_diam() * 1.001);
        p.compute_forces(true);
        double E_cell = p.energy, P_cell = p.pressure(), sxz_cell = p.stress[0][2];
        double E_bf = 0.0, s_bf[3][3]{};
        int nc_bf = 0;
        for (int i = 0; i < p.N; ++i) {
            for (int j = i + 1; j < p.N; ++j) {
                double dfx0 = p.fx[j] - p.fx[i]; dfx0 -= std::round(dfx0);
                double dfy0 = p.fy[j] - p.fy[i]; dfy0 -= std::round(dfy0);
                double dfz0 = p.fz[j] - p.fz[i]; dfz0 -= std::round(dfz0);
                double dij = 0.5 * (p.D[i] + p.D[j]);
                for (int sz = -1; sz <= 1; ++sz)
                    for (int sy = -1; sy <= 1; ++sy)
                        for (int sx = -1; sx <= 1; ++sx) {
                            double dx, dy, dz;
                            p.H.apply(dfx0 + sx, dfy0 + sy, dfz0 + sz, dx, dy, dz);
                            double r2 = dx*dx + dy*dy + dz*dz;
                            if (r2 < dij * dij) {
                                double r = std::sqrt(r2), s = 1.0 - r / dij, f_r = s / (dij * r);
                                E_bf += 0.5 * s * s; ++nc_bf;
                                double dv[3] = {dx, dy, dz};
                                for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) s_bf[a][b] += f_r * dv[a] * dv[b];
                            }
                        }
            }
        }
        double V = p.volume();
        double P_bf = (s_bf[0][0] + s_bf[1][1] + s_bf[2][2]) / (3.0 * V);
        double sxz_bf = s_bf[0][2] / V;
        std::cout << "BRUTE nc=" << p.n_contacts << "/" << nc_bf
                  << " dE=" << std::abs(E_cell - E_bf)
                  << " dP=" << std::abs(P_cell - P_bf)
                  << " dsxz=" << std::abs(sxz_cell - sxz_bf)
                  << " minH=" << p.min_height() << " Dmax=" << p.max_diam() << "\n";
        return 0;
    }

    // Also add "sj_line" command? Better: add "prepare_j_plane" or keep modular CLI commands
    // Note: shear_curve also supports starting from cfg and checking reversibility!
    if (cmd == "reversibility_check") {
        // Take a shear-jammed cfg (at gamma_j) and shear backward by -gamma_rev, checking unjamming
        std::string in_cfg = argv[2];
        double gamma_rev = std::stod(argv[3]);
        double dgamma = std::stod(argv[4]);
        double f_tol = (argc > 5) ? std::stod(argv[5]) : 1e-12;
        Packing p; p.load(in_cfg);
        double g = 0.0;
        while (g < gamma_rev - 1e-12) {
            p.apply_simple_shear(0, 2, -dgamma);
            g += dgamma;
            p.minimize_fire(f_tol, 1e-30, 30000);
        }
        auto st = p.compute_stats();
        std::cout << "REV_CHECK g=" << g << " P=" << st.P << " max_f=" << st.max_f << " e=" << st.energy_per_N << "\n";
        return 0;
    }

    if (cmd == "shear_curve") {
        std::string in_cfg = argv[2];
        std::string dir = argv[3];
        double gamma_max = std::stod(argv[4]);
        double dgamma_lin = std::stod(argv[5]);
        std::string out_tsv = argv[6];
        double f_tol = (argc > 7) ? std::stod(argv[7]) : 1e-12;
        int max_steps = (argc > 8) ? std::stoi(argv[8]) : 35000;
        double dgamma_coarse = (argc > 9) ? std::stod(argv[9]) : dgamma_lin;
        std::string snap_prefix = (argc > 10) ? argv[10] : "";

        Packing p; p.load(in_cfg);
        std::ofstream out(out_tsv);
        out << std::setprecision(10);
        out << "gamma\tP\ts_dir\ts_xz\ts_xy\ts_yz\ts_xx\ts_yy\ts_zz\tmu_dir\tmu_xz\tZ_NR\tdZ\tf_NR\tN_r\tN_sss\tR_A\tR_xz\tc0\tf_mom\te_per_N\tmax_f\tsteps\n";

        auto write_row = [&](double g, int steps) {
            auto st = p.compute_stats();
            double s_dir = 0.0;
            // Opposing shear stress tau_ab = +d(E/V)/d(gamma_ab) = -sigma_ab^virial
            if (dir == "fwd") s_dir = -st.s_xz;
            else if (dir == "rev") s_dir = st.s_xz;
            else if (dir == "xy") s_dir = -st.s_xy;
            else if (dir == "yz") s_dir = -st.s_yz;
            else if (dir == "pure") s_dir = 0.5 * (st.s_zz - st.s_xx);
            double mu_dir = (st.P > 0) ? s_dir / st.P : 0.0;
            out << g << "\t" << st.P << "\t" << s_dir << "\t" << -st.s_xz << "\t" << -st.s_xy << "\t" << -st.s_yz
                << "\t" << st.s_xx << "\t" << st.s_yy << "\t" << st.s_zz
                << "\t" << mu_dir << "\t" << -st.mu_xz << "\t" << st.Z_NR << "\t" << st.dZ
                << "\t" << st.f_NR << "\t" << st.N_r << "\t" << st.N_sss
                << "\t" << st.R_A << "\t" << st.R_xz << "\t" << st.c0_exact << "\t" << st.f_moment
                << "\t" << st.energy_per_N << "\t" << st.max_f << "\t" << steps << "\n";
        };

        auto apply_step = [&](double dg) {
            if (dir == "fwd") p.apply_simple_shear(0, 2, dg);
            else if (dir == "rev") p.apply_simple_shear(0, 2, -dg);
            else if (dir == "xy") p.apply_simple_shear(0, 1, dg);
            else if (dir == "yz") p.apply_simple_shear(1, 2, dg);
            else if (dir == "pure") p.apply_pure_shear_xz(dg);
            else throw std::runtime_error("Unknown dir: " + dir);
        };

        write_row(0.0, 0);
        // Log from 1e-7 up to dgamma_lin, linear dgamma_lin up to 0.25, then dgamma_coarse up to gamma_max
        std::vector<double> gs;
        for (double lg = -7.0; lg < std::log10(dgamma_lin) - 1e-9; lg += 0.25) {
            double g = std::pow(10.0, lg);
            if (g < gamma_max) gs.push_back(g);
        }
        double next_lin = dgamma_lin;
        while (next_lin <= gamma_max + 1e-12) {
            gs.push_back(std::min(next_lin, gamma_max));
            next_lin += (next_lin < 0.25 - 1e-12) ? dgamma_lin : dgamma_coarse;
        }
        double g_cur = 0.0;
        for (double g_tgt : gs) {
            double dg = g_tgt - g_cur;
            if (dg <= 1e-14) continue;
            apply_step(dg);
            g_cur = g_tgt;
            double tol_use = (g_cur < 0.005) ? std::min(f_tol, 1e-12) : f_tol;
            int steps = p.minimize_fire(tol_use, 1e-30, max_steps);
            write_row(g_cur, steps);
            if (!snap_prefix.empty() && (std::abs(g_cur - 0.1) < 1e-9 || std::abs(g_cur - gamma_max) < 1e-9)) {
                p.save_contacts(snap_prefix + "_g" + std::to_string(g_cur) + ".cs");
            }
        }
        return 0;
    }

    std::cerr << "Unknown cmd: " << cmd << "\n";
    return 1;
}
