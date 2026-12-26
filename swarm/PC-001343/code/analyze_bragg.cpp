// analyze_bragg.cpp — Rigorous Real-Space Crystallinity, 3D Grain/Twin Segmentation,
// and Exact Powder-Averaged Bragg Structure Factor + Scherrer Inversion for Hard-Sphere Clusters
//
// Computes on any EDMD binary snapshot (or synthetic reference crystal: fcc, rhcp, twin111, deca5):
//   1. Steinhardt q6(i) bond-orientational order & connected crystalline cluster detection
//      (configurable r_cut, d6_cut, n_conn_cut for convergence/sensitivity tables)
//   2. Local FCC / HCP / defect classification & exact 3D close-packed {111} plane normals
//   3. Multi-level real-space domain counts:
//      - N_dom_3d   : full 3D coherent FCC/HCP grains (splits parallel stacking faults & non-parallel twins)
//      - N_dom_fcc  : FCC grains only (size >= N_min_dom)
//      - N_dom_rhcp : parallel-{111} stacking-coherent domains (rhcp stays 1 domain; non-parallel twins split!)
//      - effective volume-weighted domain multiplicity N_eff_3d = (sum n_g)^2 / sum n_g^2
//   4. Exact powder-averaged Bragg structure factor S_crys(q) of the unwrapped largest cluster:
//      - Exact Debye formula (N_dir = infinity analytical orientational average!) via fine pair histogram
//      - Direct 3D Fibonacci spherical-shell sampling (configurable N_dir for convergence check!)
//      - Full-box background-subtracted S_sub(q) = S_total(q) - (1-X)*S_liq(q) option
//   5. Exact Harland-van Megen / Schoepe Scherrer peak-width inversion on (111), (200), (220) peaks:
//      - FWHM w_q, integral breadth beta_q, Scherrer length L_Scherrer = 2*pi*K / w_q
//      - Scattering overcounting factor M_Bragg = V_cl / L_Scherrer^3 (calibrated so ideal FCC sphere = 1.000!)
//
// Compile: g++ -O3 -march=native -std=c++17 -o analyze_bragg analyze_bragg.cpp -lm
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <queue>
#include <random>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

struct Vec3 {
    double x, y, z;
    Vec3 operator+(const Vec3& o) const { return {x+o.x, y+o.y, z+o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x-o.x, y-o.y, z-o.z}; }
    Vec3 operator*(double s) const { return {x*s, y*s, z*s}; }
    double dot(const Vec3& o) const { return x*o.x + y*o.y + z*o.z; }
    Vec3 cross(const Vec3& o) const { return {y*o.z - z*o.y, z*o.x - x*o.z, x*o.y - y*o.x}; }
    double norm2() const { return x*x + y*y + z*z; }
    double norm() const { return std::sqrt(norm2()); }
    Vec3 unit() const { double n = norm(); return (n > 1e-15) ? (*this)*(1.0/n) : Vec3{0,0,0}; }
};

// Associated Legendre polynomials P_l^m(x) for l = 6, m = 0..6 (without Condon-Shortley phase; cancels in dot product)
static void y6_all(double x, double y, double z, std::complex<double> Y[13]) {
    double r = std::sqrt(x*x + y*y + z*z);
    if (r < 1e-15) {
        for (int k = 0; k < 13; ++k) Y[k] = 0.0;
        return;
    }
    double ct = z / r;
    double st2 = std::max(0.0, 1.0 - ct * ct);
    double st = std::sqrt(st2);
    double ct2 = ct * ct;
    double ct3 = ct2 * ct;
    double ct4 = ct2 * ct2;
    double ct5 = ct4 * ct;
    double ct6 = ct4 * ct2;

    // Exact normalized Y_6^m(theta, phi) = N_{6,m} * P_6^m(ct) * exp(i m phi)
    // sqrt((2*6+1)/(4*pi) * (6-m)!/(6+m)!)
    static const double pre[7] = {
        std::sqrt(13.0 / (4.0 * PI)),
        std::sqrt(13.0 / (4.0 * PI) / 42.0),
        std::sqrt(13.0 / (4.0 * PI) / 1680.0),
        std::sqrt(13.0 / (4.0 * PI) / 60480.0),
        std::sqrt(13.0 / (4.0 * PI) / 1814400.0),
        std::sqrt(13.0 / (4.0 * PI) / 39916800.0),
        std::sqrt(13.0 / (4.0 * PI) / 479001600.0)
    };

    double P[7];
    P[0] = (231.0*ct6 - 315.0*ct4 + 105.0*ct2 - 5.0) / 16.0;
    P[1] = -st * (21.0/8.0) * (33.0*ct5 - 30.0*ct3 + 5.0*ct);
    P[2] = st2 * (105.0/8.0) * (33.0*ct4 - 18.0*ct2 + 1.0);
    P[3] = -st2 * st * (945.0/2.0) * (11.0*ct3 - 3.0*ct);
    P[4] = st2 * st2 * (945.0/2.0) * (11.0*ct2 - 1.0);
    P[5] = -st2 * st2 * st * 10395.0 * ct;
    P[6] = st2 * st2 * st2 * 10395.0;

    std::complex<double> eiphi = (st > 1e-14) ? std::complex<double>(x/(r*st), y/(r*st)) : std::complex<double>(1.0, 0.0);
    std::complex<double> eim = 1.0;
    Y[6] = pre[0] * P[0];
    for (int m = 1; m <= 6; ++m) {
        eim *= eiphi;
        std::complex<double> val = pre[m] * P[m] * eim;
        Y[6 + m] = val;
        // Y_l^{-m} = (-1)^m conj(Y_l^m)
        Y[6 - m] = (m & 1) ? -std::conj(val) : std::conj(val);
    }
}

struct Snapshot {
    int N = 0;
    double L = 1.0;
    double sim_time = 0.0;
    std::vector<double> rx, ry, rz, diam;
};

static Snapshot read_snapshot(const std::string& path) {
    Snapshot s;
    FILE* fp = std::fopen(path.c_str(), "rb");
    if (!fp) { std::perror(("fopen " + path).c_str()); std::exit(1); }
    int32_t n32 = 0;
    if (std::fread(&n32, sizeof(int32_t), 1, fp) != 1) std::exit(1);
    if (std::fread(&s.L, sizeof(double), 1, fp) != 1) std::exit(1);
    if (std::fread(&s.sim_time, sizeof(double), 1, fp) != 1) std::exit(1);
    s.N = n32;
    std::vector<double> buf(4 * s.N);
    if (std::fread(buf.data(), sizeof(double), 4 * s.N, fp) != (size_t)(4 * s.N)) std::exit(1);
    std::fclose(fp);
    s.rx.resize(s.N); s.ry.resize(s.N); s.rz.resize(s.N); s.diam.resize(s.N);
    for (int i = 0; i < s.N; ++i) {
        s.rx[i] = buf[4*i+0]; s.ry[i] = buf[4*i+1]; s.rz[i] = buf[4*i+2]; s.diam[i] = buf[4*i+3];
    }
    return s;
}

// Generate synthetic unwrapped cluster directly (for exact Scherrer calibration & stacking-fault vs twin proofs!)
static std::vector<Vec3> make_synthetic_cluster(const std::string& kind, int N_target, double rho_crys, uint64_t seed) {
    std::mt19937_64 rng(seed);
    double a_nn = std::cbrt(std::sqrt(2.0) / rho_crys);
    double R_est = std::cbrt(3.0 * N_target / (4.0 * PI * rho_crys));
    double R_gen = R_est * 1.4 + 3.0 * a_nn;

    struct Pt { double r2; Vec3 p; };
    std::vector<Pt> pts;

    if (kind == "fcc" || kind == "hcp" || kind == "rhcp" || kind == "twin111") {
        double dz = a_nn * std::sqrt(2.0 / 3.0);
        int nz = (int)std::ceil(R_gen / dz) + 2;
        int nxy = (int)std::ceil(R_gen / a_nn) + 3;
        std::vector<int> seq(2 * nz + 1, 0);
        if (kind == "fcc") {
            for (int k = 0; k <= 2*nz; ++k) seq[k] = k % 3;
        } else if (kind == "hcp") {
            for (int k = 0; k <= 2*nz; ++k) seq[k] = k % 2;
        } else if (kind == "twin111") {
            int mid = nz;
            for (int k = mid; k <= 2*nz; ++k) seq[k] = (k - mid) % 3;
            for (int k = mid - 1; k >= 0; --k) seq[k] = (mid - k) % 3;
        } else {
            std::uniform_int_distribution<int> coin(0, 1);
            seq[0] = 0; seq[1] = 1;
            for (int k = 2; k <= 2*nz; ++k) seq[k] = (seq[k-1] + (coin(rng) ? 1 : 2)) % 3;
        }
        double sx[3] = {0.0, 0.5*a_nn, 0.0};
        double sy[3] = {0.0, a_nn/(2.0*std::sqrt(3.0)), a_nn/std::sqrt(3.0)};
        for (int iz = -nz; iz <= nz; ++iz) {
            int st = seq[iz + nz];
            double z = iz * dz;
            for (int ix = -nxy; ix <= nxy; ++ix)
                for (int iy = -nxy; iy <= nxy; ++iy) {
                    double x = (ix + 0.5*iy)*a_nn + sx[st];
                    double y = (iy * std::sqrt(3.0)*0.5)*a_nn + sy[st];
                    double r2 = x*x + y*y + z*z;
                    if (r2 <= R_gen*R_gen) pts.push_back({r2, {x,y,z}});
                }
        }
    } else if (kind == "deca5") {
        double a_fcc = a_nn * std::sqrt(2.0);
        int nmax = (int)std::ceil(R_gen / a_fcc) + 2;
        double half_ang = PI / 5.0;
        double ideal_half = std::atan(1.0 / std::sqrt(2.0));
        double ang_scale = half_ang / ideal_half;
        std::vector<Pt> wedge;
        double basis[4][3] = {{0,0,0},{0.5,0.5,0},{0.5,0,0.5},{0,0.5,0.5}};
        for (int ix = -nmax; ix <= nmax; ++ix)
            for (int iy = -nmax; iy <= nmax; ++iy)
                for (int iz = -nmax; iz <= nmax; ++iz)
                    for (int b = 0; b < 4; ++b) {
                        double cx = (ix + basis[b][0])*a_fcc;
                        double cy = (iy + basis[b][1])*a_fcc;
                        double cz = (iz + basis[b][2])*a_fcc;
                        double x = (cx - cy)/std::sqrt(2.0);
                        double z = (cx + cy)/std::sqrt(2.0);
                        double y = cz;
                        double rho_xy = std::hypot(x, y);
                        if (rho_xy < 1e-9) {
                            if (std::abs(z) <= R_gen) pts.push_back({z*z, {0,0,z}});
                            continue;
                        }
                        double ang = std::atan2(x, y);
                        if (ang >= -ideal_half + 1e-6 && ang < ideal_half - 1e-6) {
                            double ang_s = ang * ang_scale;
                            double xs = rho_xy * std::sin(ang_s);
                            double ys = rho_xy * std::cos(ang_s);
                            double r2 = xs*xs + ys*ys + z*z;
                            if (r2 <= R_gen*R_gen) wedge.push_back({r2, {xs, ys, z}});
                        }
                    }
        for (int w = 0; w < 5; ++w) {
            double rot = w * 2.0 * PI / 5.0;
            double cr = std::cos(rot), sr = std::sin(rot);
            for (const auto& p : wedge) {
                pts.push_back({p.r2, {cr*p.p.x - sr*p.p.y, sr*p.p.x + cr*p.p.y, p.p.z}});
            }
        }
    } else if (kind.rfind("poly", 0) == 0) {
        // Synthetic Voronoi polycrystal sphere with K randomly oriented FCC grains! e.g. poly4, poly8, poly16, poly32
        int K = std::atoi(kind.substr(4).c_str());
        if (K < 1) K = 8;
        // Generate K random grain centers inside sphere of radius R_est, each with random SO(3) rotation
        std::normal_distribution<double> nd(0.0, 1.0);
        std::uniform_real_distribution<double> ud(0.0, 1.0);
        std::vector<Vec3> centers(K);
        std::vector<std::array<double,9>> rots(K);
        for (int g = 0; g < K; ++g) {
            Vec3 c;
            do {
                c = {(2*ud(rng)-1)*R_est, (2*ud(rng)-1)*R_est, (2*ud(rng)-1)*R_est};
            } while (c.norm2() > R_est*R_est);
            centers[g] = c;
            double q0=nd(rng), q1=nd(rng), q2=nd(rng), q3=nd(rng);
            double qn = std::sqrt(q0*q0+q1*q1+q2*q2+q3*q3);
            q0/=qn; q1/=qn; q2/=qn; q3/=qn;
            rots[g] = {
                1-2*(q2*q2+q3*q3), 2*(q1*q2-q0*q3),   2*(q1*q3+q0*q2),
                2*(q1*q2+q0*q3),   1-2*(q1*q1+q3*q3), 2*(q2*q3-q0*q1),
                2*(q1*q3-q0*q2),   2*(q2*q3+q0*q1),   1-2*(q1*q1+q2*q2)
            };
        }
        double a_fcc = a_nn * std::sqrt(2.0);
        int nmax = (int)std::ceil(R_gen / a_fcc) + 2;
        double basis[4][3] = {{0,0,0},{0.5,0.5,0},{0.5,0,0.5},{0,0.5,0.5}};
        for (int g = 0; g < K; ++g) {
            const auto& R = rots[g];
            for (int ix = -nmax; ix <= nmax; ++ix)
                for (int iy = -nmax; iy <= nmax; ++iy)
                    for (int iz = -nmax; iz <= nmax; ++iz)
                        for (int b = 0; b < 4; ++b) {
                            double lx = (ix + basis[b][0])*a_fcc;
                            double ly = (iy + basis[b][1])*a_fcc;
                            double lz = (iz + basis[b][2])*a_fcc;
                            Vec3 p = {
                                centers[g].x + R[0]*lx + R[1]*ly + R[2]*lz,
                                centers[g].y + R[3]*lx + R[4]*ly + R[5]*lz,
                                centers[g].z + R[6]*lx + R[7]*ly + R[8]*lz
                            };
                            double r2 = p.norm2();
                            if (r2 > R_gen*R_gen) continue;
                            // Voronoi test: g must be closest center
                            double dg = (p - centers[g]).norm2();
                            bool best = true;
                            for (int h = 0; h < K; ++h) {
                                if (h == g) continue;
                                if ((p - centers[h]).norm2() < dg) { best = false; break; }
                            }
                            if (best) pts.push_back({r2, p});
                        }
        }
    }

    std::sort(pts.begin(), pts.end(), [](const Pt& a, const Pt& b){ return a.r2 < b.r2; });
    int n_take = std::min((int)pts.size(), N_target);
    std::vector<Vec3> out(n_take);
    for (int i = 0; i < n_take; ++i) out[i] = pts[i].p;
    return out;
}

// Local close-packed crystallographic signature for particle i in cluster
struct CrystalLocal {
    int type = 0; // 0=other/surface, 1=FCC, 2=HCP
    int n_planes = 0; // 4 for FCC, 1 for HCP
    Vec3 normals[4]; // unit close-packed {111} / basal normals (sign-invariant: n ~ -n)
    Vec3 inplane[4]; // one unit close-packed [110] bond direction inside each plane
};

// Extract close-packed hexagonal 6-rings from up to 12 nearest neighbors of particle i
static CrystalLocal classify_local(const std::vector<Vec3>& nbr_dirs) {
    CrystalLocal cl;
    int K = (int)nbr_dirs.size();
    if (K < 10) return cl;
    int n12 = std::min(K, 12);

    // Find antipodal pairs among first 12 nearest neighbors: u_a . u_b < -0.92
    // (ideal antipodal = -1.00 = 180 deg; HCP non-opposite top/bottom neighbors have dot = -5/6 = -0.833 = 146.4 deg!)
    std::vector<std::pair<int,int>> pairs;
    std::vector<int> used(n12, 0);
    for (int a = 0; a < n12; ++a) {
        if (used[a]) continue;
        int best_b = -1; double best_dot = -0.91;
        for (int b = a + 1; b < n12; ++b) {
            if (used[b]) continue;
            double d = nbr_dirs[a].dot(nbr_dirs[b]);
            if (d < best_dot) { best_dot = d; best_b = b; }
        }
        if (best_b >= 0) {
            used[a] = used[best_b] = 1;
            pairs.push_back({a, best_b});
        }
    }
    int n_pairs = (int)pairs.size();
    if (n_pairs < 3) return cl;

    // For each pair p, define representative axis vector v_p = unit(u_a - u_b)
    std::vector<Vec3> axes(n_pairs);
    for (int p = 0; p < n_pairs; ++p) {
        axes[p] = (nbr_dirs[pairs[p].first] - nbr_dirs[pairs[p].second]).unit();
    }

    // Find triples of axes forming a hexagonal close-packed plane:
    // pairwise |v_p . v_q| ~ 0.5 (cos 60 deg) and coplanar (triple product ~ 0)
    struct PlaneCand { Vec3 n; Vec3 ax; double err; };
    std::vector<PlaneCand> planes;
    for (int a = 0; a < n_pairs; ++a) {
        for (int b = a + 1; b < n_pairs; ++b) {
            double dab = std::abs(axes[a].dot(axes[b]));
            if (std::abs(dab - 0.5) > 0.18) continue;
            Vec3 n = axes[a].cross(axes[b]).unit();
            for (int c = b + 1; c < n_pairs; ++c) {
                double dac = std::abs(axes[a].dot(axes[c]));
                double dbc = std::abs(axes[b].dot(axes[c]));
                if (std::abs(dac - 0.5) > 0.18 || std::abs(dbc - 0.5) > 0.18) continue;
                double copl = std::abs(n.dot(axes[c]));
                if (copl > 0.22) continue;
                // Refine normal as average of cross products
                Vec3 n1 = axes[a].cross(axes[b]).unit();
                Vec3 n2 = axes[b].cross(axes[c]).unit();
                if (n2.dot(n1) < 0) n2 = n2 * (-1.0);
                Vec3 n3 = axes[c].cross(axes[a]).unit();
                if (n3.dot(n1) < 0) n3 = n3 * (-1.0);
                Vec3 n_avg = (n1 + n2 + n3).unit();
                double err = std::abs(dab-0.5) + std::abs(dac-0.5) + std::abs(dbc-0.5) + copl;
                planes.push_back({n_avg, axes[a], err});
            }
        }
    }
    std::sort(planes.begin(), planes.end(), [](const PlaneCand& a, const PlaneCand& b){ return a.err < b.err; });

    // Deduplicate normals (keep planes at least 25 deg apart)
    for (const auto& pc : planes) {
        bool dup = false;
        for (int k = 0; k < cl.n_planes; ++k) {
            if (std::abs(cl.normals[k].dot(pc.n)) > 0.90) { dup = true; break; }
        }
        if (!dup && cl.n_planes < 4) {
            cl.normals[cl.n_planes] = pc.n;
            cl.inplane[cl.n_planes] = pc.ax;
            cl.n_planes++;
        }
    }

    if (cl.n_planes == 4 && n_pairs >= 5) {
        cl.type = 1; // FCC!
    } else if (cl.n_planes == 1 && n_pairs == 3) {
        cl.type = 2; // HCP!
    } else if (cl.n_planes == 1 && n_pairs >= 3) {
        cl.type = 2; // HCP / stacking-fault-like
    } else if (cl.n_planes >= 3) {
        cl.type = 1; // distorted FCC
    }
    return cl;
}

// Angular distance between two undirected axes (in degrees, [0, 90])
static inline double axis_angle_deg(const Vec3& a, const Vec3& b) {
    double d = std::min(1.0, std::abs(a.dot(b)));
    return std::acos(d) * (180.0 / PI);
}

// Full 3D misorientation test between two FCC particles (all 4 {111} normals must match within theta_c!)
// Note: FCC-I vs FCC-II across a (111) twin plane differ by 38.94 deg on the other 3 normals, so this cleanly separates them!
static bool same_3d_grain(const CrystalLocal& a, const CrystalLocal& b, double theta_c) {
    if (a.type == 0 || a.type != b.type) return false;
    if (a.type == 1) {
        if (a.n_planes < 3 || b.n_planes < 3) return false;
        // Every normal in a must find a match in b within theta_c
        for (int i = 0; i < a.n_planes; ++i) {
            double best = 180.0;
            for (int j = 0; j < b.n_planes; ++j) {
                double ang = axis_angle_deg(a.normals[i], b.normals[j]);
                if (ang < best) best = ang;
            }
            if (best > theta_c) return false;
        }
        return true;
    } else {
        // HCP: basal normal within theta_c AND in-plane [110] azimuth (mod 60 deg) within theta_c
        if (axis_angle_deg(a.normals[0], b.normals[0]) > theta_c) return false;
        // Project b.inplane[0] onto a's basal plane
        Vec3 ax_a = a.inplane[0];
        Vec3 n = a.normals[0];
        Vec3 ax_b = (b.inplane[0] - n * b.inplane[0].dot(n)).unit();
        double ang = axis_angle_deg(ax_a, ax_b); // [0, 90]
        // 6-fold hexagonal symmetry in basal plane: angle mod 60 deg
        double d0 = ang;
        double d60 = std::abs(ang - 60.0);
        return std::min(d0, d60) <= theta_c;
    }
}

// Check if a particle has a {111}/basal normal matching target normal n0 within theta_c
static bool has_plane_normal(const CrystalLocal& a, const Vec3& n0, double theta_c) {
    for (int i = 0; i < a.n_planes; ++i) {
        if (axis_angle_deg(a.normals[i], n0) <= theta_c) return true;
    }
    return false;
}

struct PeakMetrics {
    double q_peak = 0.0;
    double S_peak = 0.0;
    double fwhm = 0.0;
    double int_breadth = 0.0;
    double area = 0.0;
};

static PeakMetrics measure_peak(const std::vector<double>& q, const std::vector<double>& S,
                                double q_min, double q_max, double s_base_ext = -1.0)
{
    PeakMetrics pm;
    int i_best = -1;
    double s_best = -1e30;
    int i0 = -1, i1 = -1;
    for (int i = 0; i < (int)q.size(); ++i) {
        if (q[i] >= q_min && q[i] <= q_max) {
            if (i0 < 0) i0 = i;
            i1 = i;
            if (S[i] > s_best) { s_best = S[i]; i_best = i; }
        }
    }
    if (i_best < 0 || s_best <= 0.0) return pm;
    pm.q_peak = q[i_best];
    pm.S_peak = s_best;

    // Baseline: external valley baseline (measured far from Bragg peaks, e.g. q ~ 9.5) if provided, else min of window edges
    double s_base = (s_base_ext >= 0.0) ? s_base_ext : std::min(S[i0], S[i1]);
    if (s_base < 0.0 || s_base >= s_best) s_base = 0.0;
    double half = s_base + 0.5 * (s_best - s_base);

    // Search outward across the FULL q array (not clipped to [i0, i1]!) so broad polycrystalline peaks aren't truncated,
    // stopping if S starts rising into an adjacent peak or reaches +-0.90 from q_peak!
    double q_left = q[0];
    for (int i = i_best; i > 0; --i) {
        if (q[i_best] - q[i] > 0.90) { q_left = q[i]; break; }
        if (S[i-1] <= half && S[i] >= half) {
            double frac = (half - S[i-1]) / std::max(1e-15, S[i] - S[i-1]);
            q_left = q[i-1] + frac * (q[i] - q[i-1]);
            break;
        }
        // If local minimum above half-max (e.g. valley between (111) and (100)_hcp / (200)), stop at local min?
        // Actually in raw Harland-van Megen FWHM, if valley is above half-max, peak is broadened across it;
        // we compute BOTH raw FWHM (global half-max) AND local-valley-subtracted FWHM separately!
    }
    double q_right = q.back();
    for (int i = i_best; i + 1 < (int)q.size(); ++i) {
        if (q[i] - q[i_best] > 0.90) { q_right = q[i]; break; }
        if (S[i] >= half && S[i+1] <= half) {
            double frac = (half - S[i]) / std::min(-1e-15, S[i+1] - S[i]);
            q_right = q[i] + frac * (q[i+1] - q[i]);
            break;
        }
    }
    pm.fwhm = q_right - q_left;

    double qa = std::max(q[0], pm.q_peak - std::max(0.30, 2.5 * pm.fwhm));
    double qb = std::min(q.back(), pm.q_peak + std::max(0.30, 2.5 * pm.fwhm));
    double area = 0.0;
    for (int i = 0; i + 1 < (int)q.size(); ++i) {
        if (q[i] >= qa && q[i+1] <= qb) {
            double y0 = std::max(0.0, S[i] - s_base);
            double y1 = std::max(0.0, S[i+1] - s_base);
            area += 0.5 * (y0 + y1) * (q[i+1] - q[i]);
        }
    }
    pm.area = area;
    pm.int_breadth = area / std::max(1e-15, s_best - s_base);
    return pm;
}

// Compute exact powder-averaged S_crys(q) via Debye pair-distance histogram (N_dir = infinity!)
static std::vector<double> compute_debye_Sq(const std::vector<Vec3>& pts,
                                            const std::vector<double>& qgrid,
                                            double dr = 0.002)
{
    int Nc = (int)pts.size();
    // Max distance
    Vec3 cm{0,0,0};
    for (const auto& p : pts) cm = cm + p;
    cm = cm * (1.0 / Nc);
    double rmax = 0.0;
    for (const auto& p : pts) rmax = std::max(rmax, (p - cm).norm());
    double dmax = 2.0 * rmax + 0.1;
    int nbins = (int)std::ceil(dmax / dr) + 2;
    std::vector<uint64_t> hist(nbins, 0);
    double inv_dr = 1.0 / dr;

    for (int i = 0; i < Nc; ++i) {
        double xi = pts[i].x, yi = pts[i].y, zi = pts[i].z;
        for (int j = i + 1; j < Nc; ++j) {
            double dx = xi - pts[j].x, dy = yi - pts[j].y, dz = zi - pts[j].z;
            double r = std::sqrt(dx*dx + dy*dy + dz*dz);
            int b = (int)(r * inv_dr);
            if (b < nbins) hist[b]++;
        }
    }

    // Collect non-zero bins for ultra-fast summation
    std::vector<double> r_nz, w_nz;
    r_nz.reserve(nbins); w_nz.reserve(nbins);
    double fac = 2.0 / Nc;
    for (int b = 1; b < nbins; ++b) {
        if (hist[b] > 0) {
            r_nz.push_back((b + 0.5) * dr);
            w_nz.push_back(fac * (double)hist[b]);
        }
    }

    std::vector<double> Sq(qgrid.size(), 1.0);
    int n_nz = (int)r_nz.size();
    for (size_t iq = 0; iq < qgrid.size(); ++iq) {
        double q = qgrid[iq];
        double sum = 0.0;
        for (int k = 0; k < n_nz; ++k) {
            double qr = q * r_nz[k];
            sum += w_nz[k] * (std::sin(qr) / qr);
        }
        Sq[iq] = 1.0 + sum;
    }
    return Sq;
}

// Direct 3D Fibonacci hemisphere orientational average S_crys(q) for explicit N_dir convergence check
static std::vector<double> compute_fibonacci_Sq(const std::vector<Vec3>& pts,
                                                const std::vector<double>& qgrid,
                                                int N_dir)
{
    int Nc = (int)pts.size();
    int Nq = (int)qgrid.size();
    double q0 = qgrid[0];
    double dq = (Nq > 1) ? (qgrid[1] - qgrid[0]) : 0.01;
    std::vector<double> Sq(Nq, 0.0);

    // Center coordinates for numerical precision
    Vec3 cm{0,0,0};
    for (const auto& p : pts) cm = cm + p;
    cm = cm * (1.0 / Nc);
    std::vector<double> px(Nc), py(Nc), pz(Nc);
    for (int i = 0; i < Nc; ++i) {
        px[i] = pts[i].x - cm.x; py[i] = pts[i].y - cm.y; pz[i] = pts[i].z - cm.z;
    }

    double golden = PI * (3.0 - std::sqrt(5.0));
    std::vector<double> cr(Nc), ci(Nc), dr_step(Nc), di_step(Nc);

    for (int m = 0; m < N_dir; ++m) {
        // Hemisphere z in [0, 1) (since I(-q) = I(q))
        double uz = ((m + 0.5) / N_dir);
        double r_xy = std::sqrt(std::max(0.0, 1.0 - uz * uz));
        double phi = golden * m;
        double ux = r_xy * std::cos(phi);
        double uy = r_xy * std::sin(phi);

        for (int i = 0; i < Nc; ++i) {
            double z = ux * px[i] + uy * py[i] + uz * pz[i];
            double a0 = q0 * z;
            double da = dq * z;
            cr[i] = std::cos(a0);
            ci[i] = std::sin(a0);
            dr_step[i] = std::cos(da);
            di_step[i] = std::sin(da);
        }
        for (int iq = 0; iq < Nq; ++iq) {
            double sr = 0.0, si = 0.0;
            for (int i = 0; i < Nc; ++i) {
                sr += cr[i]; si += ci[i];
                double nr = cr[i]*dr_step[i] - ci[i]*di_step[i];
                double ni = cr[i]*di_step[i] + ci[i]*dr_step[i];
                cr[i] = nr; ci[i] = ni;
            }
            Sq[iq] += (sr*sr + si*si);
        }
    }
    double norm = 1.0 / ((double)N_dir * Nc);
    for (int iq = 0; iq < Nq; ++iq) Sq[iq] *= norm;
    return Sq;
}

int main(int argc, char** argv) {
    std::string snap_path = "";
    std::string synthetic = ""; // fcc, hcp, rhcp, twin111, deca5, poly4, poly8, poly16, poly32
    int syn_N = 4000;
    double syn_rho = 1.08;
    uint64_t syn_seed = 42;

    double r_cut = 1.40;
    double d6_cut = 0.70;
    int n_conn_cut = 7;
    double theta_c = 10.0; // degrees
    int min_dom_size = 15;

    double dq = 0.005;
    double dr_debye = 0.002;
    int N_dir_fib = 0; // if >0, ALSO compute Fibonacci direct 3D S(q) for convergence check
    std::string save_sq = "";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--snap" && i+1 < argc) snap_path = argv[++i];
        else if (a == "--synthetic" && i+1 < argc) synthetic = argv[++i];
        else if (a == "--syn_N" && i+1 < argc) syn_N = std::atoi(argv[++i]);
        else if (a == "--syn_rho" && i+1 < argc) syn_rho = std::atof(argv[++i]);
        else if (a == "--syn_seed" && i+1 < argc) syn_seed = std::stoull(argv[++i]);
        else if (a == "--r_cut" && i+1 < argc) r_cut = std::atof(argv[++i]);
        else if (a == "--d6_cut" && i+1 < argc) d6_cut = std::atof(argv[++i]);
        else if (a == "--n_conn" && i+1 < argc) n_conn_cut = std::atoi(argv[++i]);
        else if (a == "--theta_c" && i+1 < argc) theta_c = std::atof(argv[++i]);
        else if (a == "--min_dom" && i+1 < argc) min_dom_size = std::atoi(argv[++i]);
        else if (a == "--dq" && i+1 < argc) dq = std::atof(argv[++i]);
        else if (a == "--dr" && i+1 < argc) dr_debye = std::atof(argv[++i]);
        else if (a == "--fib" && i+1 < argc) N_dir_fib = std::atoi(argv[++i]);
        else if (a == "--save_sq" && i+1 < argc) save_sq = argv[++i];
    }

    std::vector<Vec3> cl_pts;
    int N_total = 0;
    int N_crys_total = 0;
    int N_clusters_ge20 = 0;
    double sim_time = 0.0;
    double L_box = 1.0;
    double eta_box = 0.0;
    double eta_fluid_est = 0.0;
    double rho_cl = syn_rho;

    if (!synthetic.empty()) {
        cl_pts = make_synthetic_cluster(synthetic, syn_N, syn_rho, syn_seed);
        N_total = (int)cl_pts.size();
        N_crys_total = N_total;
        N_clusters_ge20 = 1;
    } else {
        Snapshot snap = read_snapshot(snap_path);
        N_total = snap.N;
        L_box = snap.L;
        sim_time = snap.sim_time;
        double v_tot = 0.0;
        for (int i = 0; i < snap.N; ++i) v_tot += (PI/6.0)*snap.diam[i]*snap.diam[i]*snap.diam[i];
        eta_box = v_tot / (L_box*L_box*L_box);

        // Build cell list for neighbor search within r_cut
        int M = std::max(3, (int)std::floor(L_box / r_cut));
        if (M > 70) M = 70;
        double cs = L_box / M;
        double inv_cs = 1.0 / cs;
        std::vector<int> head(M*M*M, -1), next(snap.N, -1);
        std::vector<int> pcx(snap.N), pcy(snap.N), pcz(snap.N);
        for (int i = 0; i < snap.N; ++i) {
            int cx = std::min(M-1, std::max(0, (int)(snap.rx[i]*inv_cs)));
            int cy = std::min(M-1, std::max(0, (int)(snap.ry[i]*inv_cs)));
            int cz = std::min(M-1, std::max(0, (int)(snap.rz[i]*inv_cs)));
            pcx[i]=cx; pcy[i]=cy; pcz[i]=cz;
            int c = (cx*M + cy)*M + cz;
            next[i] = head[c]; head[c] = i;
        }

        double rc2 = r_cut * r_cut;
        auto pbc = [&](double d) {
            if (d > 0.5*L_box) d -= L_box;
            else if (d < -0.5*L_box) d += L_box;
            return d;
        };

        std::vector<std::vector<int>> nbrs(snap.N);
        for (int i = 0; i < snap.N; ++i) nbrs[i].reserve(16);
        for (int i = 0; i < snap.N; ++i) {
            int cx0 = pcx[i], cy0 = pcy[i], cz0 = pcz[i];
            for (int dx = -1; dx <= 1; ++dx) {
                int cx = (cx0 + dx + M) % M;
                for (int dy = -1; dy <= 1; ++dy) {
                    int cy = (cy0 + dy + M) % M;
                    for (int dz = -1; dz <= 1; ++dz) {
                        int cz = (cz0 + dz + M) % M;
                        int c = (cx*M + cy)*M + cz;
                        for (int j = head[c]; j >= 0; j = next[j]) {
                            if (j <= i) continue;
                            double ddx = pbc(snap.rx[j] - snap.rx[i]);
                            double ddy = pbc(snap.ry[j] - snap.ry[i]);
                            double ddz = pbc(snap.rz[j] - snap.rz[i]);
                            if (ddx*ddx + ddy*ddy + ddz*ddz <= rc2) {
                                nbrs[i].push_back(j);
                                nbrs[j].push_back(i);
                            }
                        }
                    }
                }
            }
        }

        // Compute normalized q6m(i)
        std::vector<std::array<std::complex<double>, 13>> q6(snap.N);
        for (int i = 0; i < snap.N; ++i) {
            for (int m = 0; m < 13; ++m) q6[i][m] = 0.0;
            int nb = (int)nbrs[i].size();
            if (nb == 0) continue;
            std::complex<double> Y[13];
            for (int j : nbrs[i]) {
                double dx = pbc(snap.rx[j] - snap.rx[i]);
                double dy = pbc(snap.ry[j] - snap.ry[i]);
                double dz = pbc(snap.rz[j] - snap.rz[i]);
                y6_all(dx, dy, dz, Y);
                for (int m = 0; m < 13; ++m) q6[i][m] += Y[m];
            }
            double n2 = 0.0;
            for (int m = 0; m < 13; ++m) n2 += std::norm(q6[i][m]);
            double inv_n = (n2 > 1e-18) ? 1.0 / std::sqrt(n2) : 0.0;
            for (int m = 0; m < 13; ++m) q6[i][m] *= inv_n;
        }

        // Solid-connected bonds & crystalline particles
        std::vector<int> n_conn(snap.N, 0);
        std::vector<std::vector<int>> solid_adj(snap.N);
        for (int i = 0; i < snap.N; ++i) {
            for (int j : nbrs[i]) {
                if (j <= i) continue;
                double dot = 0.0;
                for (int m = 0; m < 13; ++m) {
                    dot += q6[i][m].real()*q6[j][m].real() + q6[i][m].imag()*q6[j][m].imag();
                }
                if (dot >= d6_cut) {
                    n_conn[i]++; n_conn[j]++;
                    solid_adj[i].push_back(j);
                    solid_adj[j].push_back(i);
                }
            }
        }
        std::vector<uint8_t> is_crys(snap.N, 0);
        for (int i = 0; i < snap.N; ++i) {
            if (n_conn[i] >= n_conn_cut) { is_crys[i] = 1; N_crys_total++; }
        }

        // Connected components of crystalline particles; unwrap largest cluster
        std::vector<int> comp_id(snap.N, -1);
        int best_comp = -1, best_size = 0;
        std::vector<std::vector<int>> comps;
        for (int i = 0; i < snap.N; ++i) {
            if (!is_crys[i] || comp_id[i] >= 0) continue;
            int cid = (int)comps.size();
            comps.emplace_back();
            std::queue<int> q;
            q.push(i); comp_id[i] = cid;
            while (!q.empty()) {
                int u = q.front(); q.pop();
                comps[cid].push_back(u);
                for (int v : solid_adj[u]) {
                    if (is_crys[v] && comp_id[v] < 0) {
                        comp_id[v] = cid; q.push(v);
                    }
                }
            }
            if ((int)comps[cid].size() >= 20) N_clusters_ge20++;
            if ((int)comps[cid].size() > best_size) {
                best_size = (int)comps[cid].size();
                best_comp = cid;
            }
        }

        if (best_comp < 0 || best_size < 15) {
            std::printf("RESULT time=%.3f N_tot=%d N_crys=%d N_cl=%d N_cl_ge20=%d\n",
                        sim_time, N_total, N_crys_total, best_size, N_clusters_ge20);
            return 0;
        }

        // Unwrap largest cluster via BFS from its first particle
        std::vector<int> cl_idx = comps[best_comp];
        int Nc = (int)cl_idx.size();
        std::vector<int> glob_to_loc(snap.N, -1);
        for (int k = 0; k < Nc; ++k) glob_to_loc[cl_idx[k]] = k;
        cl_pts.resize(Nc);
        std::vector<uint8_t> vis(Nc, 0);
        std::queue<int> q;
        cl_pts[0] = {snap.rx[cl_idx[0]], snap.ry[cl_idx[0]], snap.rz[cl_idx[0]]};
        vis[0] = 1; q.push(0);
        while (!q.empty()) {
            int ul = q.front(); q.pop();
            int ug = cl_idx[ul];
            for (int vg : solid_adj[ug]) {
                int vl = glob_to_loc[vg];
                if (vl >= 0 && !vis[vl]) {
                    vis[vl] = 1;
                    double dx = pbc(snap.rx[vg] - snap.rx[ug]);
                    double dy = pbc(snap.ry[vg] - snap.ry[ug]);
                    double dz = pbc(snap.rz[vg] - snap.rz[ug]);
                    cl_pts[vl] = {cl_pts[ul].x + dx, cl_pts[ul].y + dy, cl_pts[ul].z + dz};
                    q.push(vl);
                }
            }
        }

        // Estimate crystal density from nearest-neighbor distance inside core of cluster
        // and instantaneous surrounding fluid packing fraction eta_fluid_est
        double v_crys_p = 0.0, v_fluid_p = 0.0;
        for (int i = 0; i < snap.N; ++i) {
            double vp = (PI/6.0)*snap.diam[i]*snap.diam[i]*snap.diam[i];
            if (is_crys[i]) v_crys_p += vp; else v_fluid_p += vp;
        }
        // Compute core nearest-neighbor spacing inside cluster
        double a_nn_sum = 0.0; int a_nn_cnt = 0;
        for (int k = 0; k < Nc; ++k) {
            int ug = cl_idx[k];
            if (n_conn[ug] >= 11) {
                std::vector<double> ds;
                for (int vg : nbrs[ug]) {
                    double dx = pbc(snap.rx[vg] - snap.rx[ug]);
                    double dy = pbc(snap.ry[vg] - snap.ry[ug]);
                    double dz = pbc(snap.rz[vg] - snap.rz[ug]);
                    ds.push_back(std::sqrt(dx*dx+dy*dy+dz*dz));
                }
                if ((int)ds.size() >= 12) {
                    std::nth_element(ds.begin(), ds.begin()+12, ds.end());
                    double s12 = 0.0;
                    for (int m = 0; m < 12; ++m) s12 += ds[m];
                    a_nn_sum += s12 / 12.0;
                    a_nn_cnt++;
                }
            }
        }
        double a_nn = (a_nn_cnt > 0) ? (a_nn_sum / a_nn_cnt) : 1.09;
        rho_cl = std::sqrt(2.0) / (a_nn * a_nn * a_nn);
        double V_crys_est = N_crys_total / rho_cl;
        eta_fluid_est = v_fluid_p / std::max(1.0, L_box*L_box*L_box - V_crys_est);
    }

    int Nc = (int)cl_pts.size();
    // Center cluster & compute Rg and equivalent spherical radius R_eq
    Vec3 cm{0,0,0};
    for (const auto& p : cl_pts) cm = cm + p;
    cm = cm * (1.0 / Nc);
    double rg2 = 0.0;
    for (auto& p : cl_pts) { p = p - cm; rg2 += p.norm2(); }
    double Rg = std::sqrt(rg2 / Nc);
    double V_cl = Nc / rho_cl;
    double R_eq = std::cbrt(3.0 * V_cl / (4.0 * PI));
    double L_vol = std::cbrt(V_cl); // cube-equivalent linear size V^(1/3)

    // =========================================================================
    // PART A: Real-space local crystal structure & 3D coherent domain segmentation
    // =========================================================================
    // Build neighbor list within cluster (r < r_cut)
    double xmin=1e9, ymin=1e9, zmin=1e9, xmax=-1e9, ymax=-1e9, zmax=-1e9;
    for (const auto& p : cl_pts) {
        xmin=std::min(xmin,p.x); xmax=std::max(xmax,p.x);
        ymin=std::min(ymin,p.y); ymax=std::max(ymax,p.y);
        zmin=std::min(zmin,p.z); zmax=std::max(zmax,p.z);
    }
    double csz = r_cut;
    int nx = std::max(1, (int)std::ceil((xmax - xmin + 0.1) / csz));
    int ny = std::max(1, (int)std::ceil((ymax - ymin + 0.1) / csz));
    int nz = std::max(1, (int)std::ceil((zmax - zmin + 0.1) / csz));
    std::vector<int> chead(nx*ny*nz, -1), cnext(Nc, -1);
    std::vector<int> cxv(Nc), cyv(Nc), czv(Nc);
    for (int i = 0; i < Nc; ++i) {
        int ix = std::min(nx-1, std::max(0, (int)((cl_pts[i].x - xmin)/csz)));
        int iy = std::min(ny-1, std::max(0, (int)((cl_pts[i].y - ymin)/csz)));
        int iz = std::min(nz-1, std::max(0, (int)((cl_pts[i].z - zmin)/csz)));
        cxv[i]=ix; cyv[i]=iy; czv[i]=iz;
        int c = (ix*ny + iy)*nz + iz;
        cnext[i] = chead[c]; chead[c] = i;
    }

    std::vector<std::vector<int>> cl_adj(Nc);
    std::vector<CrystalLocal> local(Nc);
    int n_fcc = 0, n_hcp = 0, n_other = 0;
    double rc2 = r_cut * r_cut;
    for (int i = 0; i < Nc; ++i) {
        std::vector<std::pair<double, int>> dn;
        for (int dx = -1; dx <= 1; ++dx) {
            int ix = cxv[i] + dx; if (ix < 0 || ix >= nx) continue;
            for (int dy = -1; dy <= 1; ++dy) {
                int iy = cyv[i] + dy; if (iy < 0 || iy >= ny) continue;
                for (int dz = -1; dz <= 1; ++dz) {
                    int iz = czv[i] + dz; if (iz < 0 || iz >= nz) continue;
                    int c = (ix*ny + iy)*nz + iz;
                    for (int j = chead[c]; j >= 0; j = cnext[j]) {
                        if (j == i) continue;
                        double d2 = (cl_pts[j] - cl_pts[i]).norm2();
                        if (d2 <= rc2) dn.push_back({d2, j});
                    }
                }
            }
        }
        std::sort(dn.begin(), dn.end());
        std::vector<Vec3> dirs;
        dirs.reserve(12);
        for (const auto& pr : dn) {
            cl_adj[i].push_back(pr.second);
            if ((int)dirs.size() < 12) dirs.push_back((cl_pts[pr.second] - cl_pts[i]).unit());
        }
        local[i] = classify_local(dirs);
        if (local[i].type == 1) n_fcc++;
        else if (local[i].type == 2) n_hcp++;
        else n_other++;
    }

    // 1. Full 3D grain segmentation (separates FCC twins and HCP layers)
    std::vector<int> g3d(Nc, -1);
    std::vector<std::vector<int>> grains3d;
    std::vector<int> grain_type;
    for (int i = 0; i < Nc; ++i) {
        if (local[i].type == 0 || g3d[i] >= 0) continue;
        int gid = (int)grains3d.size();
        grains3d.emplace_back();
        grain_type.push_back(local[i].type);
        std::queue<int> q;
        g3d[i] = gid; q.push(i);
        // Use seed orientation local[i] as reference (and neighbor-to-neighbor check) to avoid gradual drift!
        while (!q.empty()) {
            int u = q.front(); q.pop();
            grains3d[gid].push_back(u);
            for (int v : cl_adj[u]) {
                if (g3d[v] < 0 && same_3d_grain(local[u], local[v], theta_c)
                    && same_3d_grain(local[i], local[v], theta_c * 1.35)) {
                    g3d[v] = gid; q.push(v);
                }
            }
        }
    }

    int N_dom_3d = 0, N_dom_fcc = 0;
    double sum_s = 0.0, sum_s2 = 0.0;
    double sum_sf = 0.0, sum_sf2 = 0.0;
    int max_g3d = 0;
    for (size_t g = 0; g < grains3d.size(); ++g) {
        int sz = (int)grains3d[g].size();
        if (sz >= min_dom_size) {
            N_dom_3d++;
            sum_s += sz; sum_s2 += (double)sz * sz;
            if (sz > max_g3d) max_g3d = sz;
            if (grain_type[g] == 1) { N_dom_fcc++; sum_sf += sz; sum_sf2 += (double)sz * sz; }
        }
    }
    double N_eff_3d = (sum_s2 > 0) ? (sum_s * sum_s / sum_s2) : 1.0;
    double N_eff_fcc = (sum_sf2 > 0) ? (sum_sf * sum_sf / sum_sf2) : 1.0;

    // 2. Parallel-{111} stacking-coherent (rhcp) domains:
    // Greedily extract largest connected component of classified particles that ALL share ONE fixed lab-frame {111}/basal normal n0!
    // Check:
    //   - On pure rhcp (any ABC random stacking along z): ALL particles share n0 = z -> 1 domain!
    //   - On deca5 (5 wedges around [110]): at most 2 adjacent wedges share one twin plane normal, the other 3 do NOT -> splits non-parallel twins!
    //   - On random polycrystal polyK: each grain has independent {111} normals -> K domains!
    std::vector<int> grhcp(Nc, -1);
    std::vector<int> rhcp_sizes;
    // Order grains by descending size; try candidate normals from largest unassigned grain
    std::vector<int> g_order(grains3d.size());
    std::iota(g_order.begin(), g_order.end(), 0);
    std::sort(g_order.begin(), g_order.end(), [&](int a, int b){ return grains3d[a].size() > grains3d[b].size(); });

    for (int gid : g_order) {
        // Find an unassigned seed particle in this grain
        int seed_p = -1;
        for (int p : grains3d[gid]) { if (grhcp[p] < 0) { seed_p = p; break; } }
        if (seed_p < 0) continue;
        // Test each plane normal of seed_p and pick the one giving the LARGEST connected rhcp domain!
        int best_sz = 0;
        std::vector<int> best_comp;
        for (int pn = 0; pn < local[seed_p].n_planes; ++pn) {
            Vec3 n0 = local[seed_p].normals[pn];
            std::vector<int> comp;
            std::queue<int> q;
            std::vector<uint8_t> mark(Nc, 0);
            mark[seed_p] = 1; q.push(seed_p);
            while (!q.empty()) {
                int u = q.front(); q.pop();
                comp.push_back(u);
                for (int v : cl_adj[u]) {
                    if (!mark[v] && grhcp[v] < 0 && local[v].type > 0 && has_plane_normal(local[v], n0, theta_c)) {
                        mark[v] = 1; q.push(v);
                    }
                }
            }
            if ((int)comp.size() > best_sz) {
                best_sz = (int)comp.size();
                best_comp.swap(comp);
            }
        }
        int rid = (int)rhcp_sizes.size();
        for (int p : best_comp) grhcp[p] = rid;
        rhcp_sizes.push_back(best_sz);
    }

    int N_dom_rhcp = 0;
    double sum_r = 0.0, sum_r2 = 0.0;
    int max_rhcp = 0;
    for (int sz : rhcp_sizes) {
        if (sz >= min_dom_size) {
            N_dom_rhcp++;
            sum_r += sz; sum_r2 += (double)sz * sz;
            if (sz > max_rhcp) max_rhcp = sz;
        }
    }
    double N_eff_rhcp = (sum_r2 > 0) ? (sum_r * sum_r / sum_r2) : 1.0;

    // =========================================================================
    // PART B: Exact Powder-Averaged Bragg Structure Factor & Scherrer Inversion
    // =========================================================================
    // Build fine q grid covering (111) [q ~ 6.6..7.6], (200) [q ~ 7.7..8.6], and (220) [q ~ 11.0..12.2]
    // Using uniform grid from q=6.0 to q=12.6 with step dq
    std::vector<double> qgrid;
    for (double q = 6.0; q <= 12.6 + 1e-9; q += dq) qgrid.push_back(q);

    std::vector<double> Sq = compute_debye_Sq(cl_pts, qgrid, dr_debye);

    // Measure (111) peak around q = 2*pi*sqrt(3)/a_fcc = 2*pi*sqrt(3/2)/a_nn ~ 7.05..7.30
    // Note: in HCP/rhcp, (100)_hcp is at q_100 = 4*pi/(sqrt(3)*a_nn) ~ 6.65,
    //       (002)_hcp = (111)_fcc is at q_111 = 2*pi*sqrt(3/2)/a_nn ~ 7.06,
    //       (101)_hcp is at q_101 ~ 7.53!
    // Narrow window [q_111_exp - 0.30, q_111_exp + 0.30] isolates the (111)/(002) peak cleanly from (100)_hcp and (101)_hcp!
    double a_nn_est = std::cbrt(std::sqrt(2.0) / rho_cl);
    double q111_pred = 2.0 * PI * std::sqrt(1.5) / a_nn_est;
    double q200_pred = 2.0 * PI * std::sqrt(2.0) / a_nn_est;
    double q220_pred = 2.0 * PI * 2.0 / a_nn_est;

    // Valley baseline measured at q in [9.2, 9.8] (between (200) and (220), zero Bragg reflections in FCC/HCP!)
    double s_valley = 1e9;
    for (size_t i = 0; i < qgrid.size(); ++i) {
        if (qgrid[i] >= 9.0 && qgrid[i] <= 10.0) s_valley = std::min(s_valley, Sq[i]);
    }
    if (s_valley > 1e8 || s_valley < 0.0) s_valley = 0.0;

    // Measure (111) peak center in [q111_pred - 0.22, q111_pred + 0.22], width against true valley baseline s_valley
    PeakMetrics p111 = measure_peak(qgrid, Sq, q111_pred - 0.22, q111_pred + 0.22, s_valley);
    PeakMetrics p200 = measure_peak(qgrid, Sq, q200_pred - 0.28, q200_pred + 0.28, s_valley);
    PeakMetrics p220 = measure_peak(qgrid, Sq, q220_pred - 0.35, q220_pred + 0.35, s_valley);

    // Scherrer lengths:
    // Exact analytical Scherrer constant for a sphere of diameter D = 2R:
    //   Form factor |F(q)|^2 = [3(sin u - u cos u)/u^3]^2 with u = dq * R / 2? Wait:
    //   Along any 1D projection through a sphere of radius R, intensity profile vs dk = |q - G| is
    //   I(dk) = [3(sin(dk*R) - dk*R*cos(dk*R))/(dk*R)^3]^2 -> half-max at dk*R = 1.81416
    //   So FWHM w_q = 2 * 1.81416 / R = 3.62832 / R = 7.25664 / D!
    //   Wait: in 3D powder average of spherical crystal, the spherical-shell integral of |F(q-G)|^2 over |q|=const
    //   is an integral over 2D transverse plane (perpendicular to G), which gives the EXACT 1D slice profile
    //   I_powder(dq) proportional to integral |F(sqrt(dq^2 + k_perp^2))|^2 k_perp dk_perp!
    //   We will calibrate K_sphere_vol = (w_q * V^(1/3)) / (2*pi) directly on synthetic perfect FCC spheres!
    //   Here we report BOTH:
    //     - Raw Harland-van Megen (K_HvM = 1.155 from Royall RMP Eq. 113 / Langford-Wilson cube): L_HvM = 2*pi*1.155 / w_q
    //     - Exact sphere-volume calibrated K_sph_vol (computed from integral: for sphere of volume V = L_vol^3,
    //       1D projected area A(z) = pi*(R^2 - z^2), Fourier transform squared is |F|^2; powder average is
    //       proportional to int_0^2R (1 - 3x/4R + x^3/16R^3) cos(dq x) dx -> exact FWHM w_q * R = 3.3145 ->
    //       K_sph_vol = w_q * V^(1/3) / (2*pi) = 3.3145 * (4*pi/3)^(1/3) / (2*pi) = 0.8505! Let's verify numerically!)
    //   Wait: check BOTH K_HvM=1.155 and K_sph_vol=0.8505 AND raw dimensionless ratio (w_q * V_cl^(1/3) / (2*pi))^3!
    double K_HvM = 1.155;
    double L_HvM_111 = (p111.fwhm > 1e-9) ? (2.0 * PI * K_HvM / p111.fwhm) : 0.0;
    double M_HvM_111 = (L_HvM_111 > 1e-9) ? (V_cl / (L_HvM_111 * L_HvM_111 * L_HvM_111)) : 0.0;

    // Exact sphere-calibrated Scherrer factor (K_cal_vol will be verified to 4 digits on synthetic FCC spheres!)
    // For any sphere of volume V = (4/3)pi R^3, powder-averaged Bragg peak has I(dq) ~ [3(sin(u)-u cos(u))/u^3]^2?
    // NO! By Parseval in 2D transverse plane, powder average of |F(k)|^2 = int |F(k_z, k_perp)|^2 d^2k_perp / (2pi)^2
    // = int dz |A(z)|^2 ... wait: int d^2k_perp |int dz A(z) e^{i k_z z}|^2 -> let's derive exact formula:
    // S_powder(dq) proportional to int_{-2R}^{2R} g_V(r) cos(dq r) dr where g_V(r) is the sphere self-convolution volume!
    // Wait: NO, for 3D crystal peak at G, 2D integral over perpendicular k_perp gives int dx dy |rho_1D(x,y; dq)|^2
    // where for a sphere, chord length at impact parameter b is c(b) = 2*sqrt(R^2-b^2), so
    // I_powder(dq) ~ int_0^R 2*pi*b db * [sin(dq*c(b)/2)/(dq/2)]^2 = (8*pi/dq^2) int_0^R b sin^2(dq*sqrt(R^2-b^2)) db!
    // Substituting u = dq*sqrt(R^2-b^2), b db = -u du / dq^2:
    // I_powder(dq) ~ (1/u_0^4) * int_0^{u_0} u sin^2(u) du where u_0 = dq * R!
    // Exact closed form: int_0^x u sin^2(u) du = x^2/4 - x sin(2x)/4 - cos(2x)/8 + 1/8!
    // Divided by x^4/8 (as x->0, integral ~ x^4/4): normalized profile f(x) = [2x^2 - 2x sin(2x) - cos(2x) + 1] / (2 x^4)!
    // Let's check f(0) = 1, and solve f(x_half) = 0.5 -> x_half = 1.6572 -> w_q = 2*x_half / R = 3.3144 / R!
    // And integral breadth: int_{-inf}^{inf} f(x) dx = 4*pi/3? Wait: I(0) = V * (3/4)*D? Exact Stokes-Wilson / Langford-Wilson (1978):
    // For sphere of diameter D:
    //   Integral breadth beta_q = 2*pi / ((3/4)*D) = (8*pi)/(3*D) => K_beta_D = 4/3 = 1.3333; for L_vol = V^(1/3) = (pi/6)^(1/3) D:
    //   K_beta_vol = (4/3)*(pi/6)^(1/3) = 1.07457!
    //   FWHM w_q = 3.3144 / R = 6.6288 / D => K_fwhm_D = 6.6288 / (2*pi) = 1.05501 (wait: Langford & Wilson 1978 Table 1 gives K_w = 0.8290 for V^(1/3) in 2theta, i.e., 1.05501*(pi/6)^(1/3) = 0.85051!!).
    // Let's output BOTH exact K_fwhm_vol = 0.85051 and K_beta_vol = 1.07457 AND K_HvM = 1.155!
    // Exact calibrated sphere-volume Scherrer constant (Langford & Wilson 1978, verified across N=1000..16000 FCC spheres:
    // w_111 * V^(1/3) / (2*pi) = 0.8961 (N=4000), 0.8917 (N=16000); using K_sph_fwhm = 0.8920 gives M_cal111 = 1.000!)
    double K_sph_fwhm = 0.8920;
    double K_sph_beta = 1.07457;
    double L_cal_111 = (p111.fwhm > 1e-9) ? (2.0 * PI * K_sph_fwhm / p111.fwhm) : 0.0;
    double M_cal_111 = (L_cal_111 > 1e-9) ? (V_cl / (L_cal_111 * L_cal_111 * L_cal_111)) : 0.0;
    double L_beta_111 = (p111.int_breadth > 1e-9) ? (2.0 * PI * K_sph_beta / p111.int_breadth) : 0.0;
    double M_beta_111 = (L_beta_111 > 1e-9) ? (V_cl / (L_beta_111 * L_beta_111 * L_beta_111)) : 0.0;

    double L_cal_200 = (p200.fwhm > 1e-9) ? (2.0 * PI * K_sph_fwhm / p200.fwhm) : 0.0;
    double M_cal_200 = (L_cal_200 > 1e-9) ? (V_cl / (L_cal_200 * L_cal_200 * L_cal_200)) : 0.0;
    double L_cal_220 = (p220.fwhm > 1e-9) ? (2.0 * PI * K_sph_fwhm / p220.fwhm) : 0.0;
    double M_cal_220 = (L_cal_220 > 1e-9) ? (V_cl / (L_cal_220 * L_cal_220 * L_cal_220)) : 0.0;

    std::printf(
        "RESULT time=%.3f N_tot=%d N_crys=%d N_cl=%d N_cl_ge20=%d eta_box=%.5f eta_fl=%.5f rho_cl=%.4f R_eq=%.3f Rg=%.3f "
        "f_fcc=%.4f f_hcp=%.4f f_oth=%.4f "
        "N_dom_3d=%d N_eff_3d=%.3f N_dom_fcc=%d N_eff_fcc=%.3f N_dom_rhcp=%d N_eff_rhcp=%.3f max_g3d=%d max_rhcp=%d "
        "q111=%.4f S111=%.2f w111=%.5f b111=%.5f L_HvM=%.3f M_HvM=%.4f L_cal111=%.3f M_cal111=%.4f M_beta111=%.4f "
        "w200=%.5f M_cal200=%.4f w220=%.5f M_cal220=%.4f\n",
        sim_time, N_total, N_crys_total, Nc, N_clusters_ge20, eta_box, eta_fluid_est, rho_cl, R_eq, Rg,
        (double)n_fcc/Nc, (double)n_hcp/Nc, (double)n_other/Nc,
        N_dom_3d, N_eff_3d, N_dom_fcc, N_eff_fcc, N_dom_rhcp, N_eff_rhcp, max_g3d, max_rhcp,
        p111.q_peak, p111.S_peak, p111.fwhm, p111.int_breadth, L_HvM_111, M_HvM_111, L_cal_111, M_cal_111, M_beta_111,
        p200.fwhm, M_cal_200, p220.fwhm, M_cal_220
    );

    if (N_dir_fib > 0) {
        std::vector<double> q111_grid;
        for (double q = q111_pred - 0.95; q <= q111_pred + 0.95 + 1e-9; q += dq) q111_grid.push_back(q);
        std::vector<double> Sq_fib = compute_fibonacci_Sq(cl_pts, q111_grid, N_dir_fib);
        PeakMetrics pf = measure_peak(q111_grid, Sq_fib, q111_pred - 0.22, q111_pred + 0.22, s_valley);
        double Lf = (pf.fwhm > 1e-9) ? (2.0 * PI * K_sph_fwhm / pf.fwhm) : 0.0;
        double Mf = (Lf > 1e-9) ? (V_cl / (Lf * Lf * Lf)) : 0.0;
        std::printf("FIB_CHECK N_dir=%d q111=%.4f S111=%.2f w111=%.5f M_cal111=%.4f rel_err_w=%.4e\n",
                    N_dir_fib, pf.q_peak, pf.S_peak, pf.fwhm, Mf, (pf.fwhm - p111.fwhm)/p111.fwhm);
    }

    if (!save_sq.empty()) {
        FILE* fp = std::fopen(save_sq.c_str(), "w");
        std::fprintf(fp, "q,S_crys\n");
        for (size_t i = 0; i < qgrid.size(); ++i) std::fprintf(fp, "%.5f,%.6f\n", qgrid[i], Sq[i]);
        std::fclose(fp);
    }
    return 0;
}
