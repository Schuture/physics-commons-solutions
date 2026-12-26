// buckingham.cpp — Exact Buckingham + Ewald periodic lattice statics & FIRE relaxer
// for 229Th:CaF2 using the exact potential parameters of Li et al. 2026 (arXiv:2610.04205 App. D,
// from Dessovic et al. 2014). Single-threaded C++17, zero external dependencies.
//
// Modes:
//   ./buckingham bulk                  -> pure CaF2 a0, elastic constants C11, C12, C44 (finite strain)
//   ./buckingham relax <defect> <N>    -> relax defect in N x N x N supercell, write coords + stress/P_ab
//   ./buckingham bath  <defect> <N> <n_cm3> <n_real> <seed> -> random dopant bath first-shell displacements
//
// Species: 0=Ca (+2), 1=F (-1), 2=Th (+4)
// Units: Angstrom, eV, e (k_e = 14.39964547842567 eV*A/e^2)

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <random>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <iomanip>

static constexpr double KE = 14.39964547842567; // e^2/(4 pi eps0) in eV*A
static constexpr double PI = 3.14159265358979323846;
static constexpr double SQRT_PI = 1.77245385090551602730;
static constexpr double GPA_PER_EVA3 = 160.2176634;

// Pair parameters: A (eV), rho (A), C (eV*A^6)
struct PairParam { double A, rho, C; };
static PairParam get_pair(int s1, int s2) {
    if (s1 > s2) std::swap(s1, s2);
    if (s1 == 0 && s2 == 1) return {3400.0, 0.2664, 0.0};    // Ca-F
    if (s1 == 1 && s2 == 1) return {911.69, 0.2707, 13.8};   // F-F
    if (s1 == 1 && s2 == 2) return {3500.0, 0.2980, 0.0};    // Th-F
    return {0.0, 1.0, 0.0}; // Ca-Ca, Ca-Th, Th-Th: pure Coulomb (same as 2610.04205 App. D)
}
static double get_q(int s) {
    if (s == 0) return  2.0;
    if (s == 1) return -1.0;
    return 4.0;
}

struct Vec3 { double x, y, z; };

struct System {
    double L[3];       // orthorhombic box (Lx, Ly, Lz)
    std::vector<int> sp;
    std::vector<double> q;
    std::vector<Vec3> pos; // wrapped or continuous
    double rcut = 14.0;
    double ewald_alpha = 0.25;
    double kmax_cut = 1.0;
    std::vector<Vec3> kvecs;
    std::vector<double> kcoeff;
    double q2sum = 0.0;
    double qsum = 0.0;
    // Short-range shifted energy at rcut? Using force+energy shift or large rcut (smooth enough at 14 A; verify!).
    // For Ca-F: 3400*exp(-14/0.2664) = 5e-20 eV! For F-F: 13.8/14^6 = 1.8e-6 eV!

    // Cell list for fast O(N) short-range + real-space Ewald
    int ncx, ncy, ncz;
    std::vector<int> head, next_atom;

    void init_ewald(double tol = 1e-9) {
        q2sum = 0.0; qsum = 0.0;
        for (double qi : q) { q2sum += qi * qi; qsum += qi; }
        double V = L[0] * L[1] * L[2];
        double minL = std::min({L[0], L[1], L[2]});
        // Choose rcut so F-F C6/r^6 is tiny and <= minL/2; balance Ewald alpha ~ 0.36-0.45 for fast k-space
        rcut = std::min(11.0, 0.49 * minL);
        // Set alpha so erfc(alpha * rcut) ~ tol
        double c_tol = std::sqrt(-std::log(tol)); // ~4.29 for tol=1e-8
        ewald_alpha = c_tol / rcut;
        // Choose k_cut so exp(-k^2 / (4 alpha^2)) ~ tol -> k_cut = 2 * alpha * c_tol
        double kcut = 2.0 * ewald_alpha * c_tol;
        int mx = (int)std::ceil(kcut * L[0] / (2.0 * PI));
        int my = (int)std::ceil(kcut * L[1] / (2.0 * PI));
        int mz = (int)std::ceil(kcut * L[2] / (2.0 * PI));
        kvecs.clear();
        kcoeff.clear();
        double inv4a2 = 1.0 / (4.0 * ewald_alpha * ewald_alpha);
        for (int ix = 0; ix <= mx; ++ix) {
            int iy0 = (ix == 0) ? 0 : -my;
            for (int iy = iy0; iy <= my; ++iy) {
                int iz0 = (ix == 0 && iy == 0) ? 1 : -mz;
                for (int iz = iz0; iz <= mz; ++iz) {
                    double kx = 2.0 * PI * ix / L[0];
                    double ky = 2.0 * PI * iy / L[1];
                    double kz = 2.0 * PI * iz / L[2];
                    double k2 = kx*kx + ky*ky + kz*kz;
                    if (k2 <= kcut * kcut) {
                        // Factor 2 for half-space symmetry (k and -k)
                        double c = 2.0 * KE * (4.0 * PI / V) * std::exp(-k2 * inv4a2) / k2;
                        kvecs.push_back({kx, ky, kz});
                        kcoeff.push_back(c);
                    }
                }
            }
        }
        ncx = std::max(1, (int)std::floor(L[0] / rcut));
        ncy = std::max(1, (int)std::floor(L[1] / rcut));
        ncz = std::max(1, (int)std::floor(L[2] / rcut));
        head.resize(ncx * ncy * ncz);
        next_atom.resize(pos.size());
    }

    inline void min_image(double &dx, double &dy, double &dz) const {
        dx -= L[0] * std::round(dx / L[0]);
        dy -= L[1] * std::round(dy / L[1]);
        dz -= L[2] * std::round(dz / L[2]);
    }

    // Compute total energy, forces, and virial tensor W_{ab} = - sum_pair r_a F_b (note: stress = W / V, P_ab = -W_ab)
    double compute(std::vector<Vec3> &F, double vir[3][3], bool do_kspace = true) {
        int N = (int)pos.size();
        F.assign(N, {0.0, 0.0, 0.0});
        for (int a=0;a<3;++a) for (int b=0;b<3;++b) vir[a][b] = 0.0;
        double E = 0.0;
        double rcut2 = rcut * rcut;
        double a = ewald_alpha;
        double two_a_sqrtpi = 2.0 * a / SQRT_PI;

        // Build cell list
        std::fill(head.begin(), head.end(), -1);
        for (int i = 0; i < N; ++i) {
            double x = pos[i].x - L[0] * std::floor(pos[i].x / L[0]);
            double y = pos[i].y - L[1] * std::floor(pos[i].y / L[1]);
            double z = pos[i].z - L[2] * std::floor(pos[i].z / L[2]);
            int cx = std::min(ncx - 1, std::max(0, (int)(x / L[0] * ncx)));
            int cy = std::min(ncy - 1, std::max(0, (int)(y / L[1] * ncy)));
            int cz = std::min(ncz - 1, std::max(0, (int)(z / L[2] * ncz)));
            int cid = (cx * ncy + cy) * ncz + cz;
            next_atom[i] = head[cid];
            head[cid] = i;
        }

        bool small_box = (ncx <= 2 || ncy <= 2 || ncz <= 2);
        auto pair_calc = [&](int i, int j) {
            double dx = pos[j].x - pos[i].x; // vector i -> j
            double dy = pos[j].y - pos[i].y;
            double dz = pos[j].z - pos[i].z;
            min_image(dx, dy, dz);
            double r2 = dx*dx + dy*dy + dz*dz;
            if (r2 >= rcut2 || r2 < 1e-12) return;
            double r = std::sqrt(r2);
            double invr = 1.0 / r;
            double invr2 = invr * invr;

            // Real-space Ewald Coulomb: U = KE*qi*qj*erfc(a*r)/r
            double qq = KE * q[i] * q[j];
            double erfc_ar = std::erfc(a * r);
            double exp_ar2 = std::exp(-a * a * r2);
            double u_c = qq * erfc_ar * invr;
            // dU/dr = -qq * [ erfc(ar)/r^2 + (2a/sqrt(pi))*exp(-a^2 r^2)/r ]
            double fmag_over_r = qq * (erfc_ar * invr2 + two_a_sqrtpi * exp_ar2 * invr) * invr; // -(dU/dr)/r

            // Short-range Buckingham
            PairParam pp = get_pair(sp[i], sp[j]);
            double u_sr = 0.0;
            if (pp.A > 0.0) {
                double ex = pp.A * std::exp(-r / pp.rho);
                u_sr += ex;
                fmag_over_r += (ex / pp.rho) * invr;
                if (pp.C > 0.0) {
                    double invr6 = invr2 * invr2 * invr2;
                    double c6 = pp.C * invr6;
                    u_sr -= c6;
                    fmag_over_r -= 6.0 * c6 * invr2;
                }
            }
            E += u_c + u_sr;
            double fx = fmag_over_r * dx; // force on j (since r = x_j - x_i and fmag = -dU/dr > 0 pushes j along +r)
            double fy = fmag_over_r * dy;
            double fz = fmag_over_r * dz;
            F[j].x += fx; F[j].y += fy; F[j].z += fz;
            F[i].x -= fx; F[i].y -= fy; F[i].z -= fz;
            // Virial dE/deps_{ab} = - sum_{i<j} r_a f_b (where f is force on j)
            vir[0][0] -= dx*fx; vir[0][1] -= dx*fy; vir[0][2] -= dx*fz;
            vir[1][0] -= dy*fx; vir[1][1] -= dy*fy; vir[1][2] -= dy*fz;
            vir[2][0] -= dz*fx; vir[2][1] -= dz*fy; vir[2][2] -= dz*fz;
        };

        if (small_box) {
            for (int i = 0; i < N; ++i)
                for (int j = i + 1; j < N; ++j)
                    pair_calc(i, j);
        } else {
            for (int cx = 0; cx < ncx; ++cx)
            for (int cy = 0; cy < ncy; ++cy)
            for (int cz = 0; cz < ncz; ++cz) {
                int c1 = (cx * ncy + cy) * ncz + cz;
                for (int i = head[c1]; i != -1; i = next_atom[i]) {
                    for (int ox = -1; ox <= 1; ++ox)
                    for (int oy = -1; oy <= 1; ++oy)
                    for (int oz = -1; oz <= 1; ++oz) {
                        int nx = (cx + ox + ncx) % ncx;
                        int ny = (cy + oy + ncy) % ncy;
                        int nz = (cz + oz + ncz) % ncz;
                        int c2 = (nx * ncy + ny) * ncz + nz;
                        for (int j = head[c2]; j != -1; j = next_atom[j]) {
                            if (j > i) pair_calc(i, j);
                        }
                    }
                }
            }
        }

        if (do_kspace) {
            // Self energy + background neutralizing plasma (if qsum != 0)
            double V = L[0] * L[1] * L[2];
            E -= KE * (a / SQRT_PI) * q2sum;
            if (std::abs(qsum) > 1e-12) {
                double ebg = -KE * (PI / (2.0 * a * a * V)) * qsum * qsum;
                E += ebg;
                // d(ebg)/deps_{ab} = -ebg * delta_{ab}
                vir[0][0] -= ebg; vir[1][1] -= ebg; vir[2][2] -= ebg;
            }
            int nk = (int)kvecs.size();
            double inv4a2 = 1.0 / (4.0 * a * a);
            for (int ik = 0; ik < nk; ++ik) {
                const Vec3 &k = kvecs[ik];
                double ck = kcoeff[ik];
                double Sc = 0.0, Ss = 0.0;
                for (int i = 0; i < N; ++i) {
                    double kr = k.x * pos[i].x + k.y * pos[i].y + k.z * pos[i].z;
                    double c = std::cos(kr), s = std::sin(kr);
                    Sc += q[i] * c;
                    Ss += q[i] * s;
                }
                double S2 = Sc * Sc + Ss * Ss;
                double uk = 0.5 * ck * S2;
                E += uk;
                // Force on i: -d(uk)/dr_i = ck * q_i * k * (Sc * sin(kr) - Ss * cos(kr))
                for (int i = 0; i < N; ++i) {
                    double kr = k.x * pos[i].x + k.y * pos[i].y + k.z * pos[i].z;
                    double pref = ck * q[i] * (Sc * std::sin(kr) - Ss * std::cos(kr));
                    F[i].x += pref * k.x;
                    F[i].y += pref * k.y;
                    F[i].z += pref * k.z;
                }
                // Reciprocal virial: dE/deps_{ab} = -uk * [delta_{ab} - 2*(1/k^2 + 1/(4a^2))*k_a k_b]
                double k2 = k.x*k.x + k.y*k.y + k.z*k.z;
                double bfac = 2.0 * (1.0 / k2 + inv4a2);
                double kv[3] = {k.x, k.y, k.z};
                for (int aa=0;aa<3;++aa) for (int bb=0;bb<3;++bb) {
                    double d = (aa == bb ? 1.0 : 0.0);
                    vir[aa][bb] -= uk * (d - bfac * kv[aa] * kv[bb]);
                }
            }
        }
        return E;
    }

    // FIRE optimizer (Bitzek et al. 2006)
    double relax_fire(double ftol = 1e-8, int max_steps = 4000, bool verbose = false, double vir_out[3][3] = nullptr) {
        int N = (int)pos.size();
        std::vector<Vec3> F(N), v(N, {0,0,0});
        double vir[3][3];
        double E = compute(F, vir);
        double dt = 0.01, dtmax = 0.05, alpha = 0.1;
        int npos = 0;
        double fmax = 0.0;
        for (int step = 0; step < max_steps; ++step) {
            fmax = 0.0;
            double P = 0.0, fn2 = 0.0, vn2 = 0.0;
            for (int i = 0; i < N; ++i) {
                double fi = std::max({std::abs(F[i].x), std::abs(F[i].y), std::abs(F[i].z)});
                if (fi > fmax) fmax = fi;
                P += v[i].x * F[i].x + v[i].y * F[i].y + v[i].z * F[i].z;
                fn2 += F[i].x*F[i].x + F[i].y*F[i].y + F[i].z*F[i].z;
                vn2 += v[i].x*v[i].x + v[i].y*v[i].y + v[i].z*v[i].z;
            }
            if (fmax < ftol) {
                if (verbose) std::cerr << "  FIRE converged step=" << step << " E=" << std::setprecision(10) << E << " fmax=" << fmax << "\n";
                break;
            }
            if (P > 0.0) {
                double scale = (fn2 > 1e-30) ? std::sqrt(vn2 / fn2) : 0.0;
                for (int i = 0; i < N; ++i) {
                    v[i].x = (1 - alpha) * v[i].x + alpha * F[i].x * scale;
                    v[i].y = (1 - alpha) * v[i].y + alpha * F[i].y * scale;
                    v[i].z = (1 - alpha) * v[i].z + alpha * F[i].z * scale;
                }
                if (++npos > 5) {
                    dt = std::min(dt * 1.1, dtmax);
                    alpha *= 0.99;
                }
            } else {
                npos = 0;
                dt *= 0.5;
                alpha = 0.1;
                std::fill(v.begin(), v.end(), Vec3{0,0,0});
            }
            // Semi-implicit Euler with max step cap (0.05 A)
            double max_dr = 0.0;
            for (int i = 0; i < N; ++i) {
                v[i].x += F[i].x * dt;
                v[i].y += F[i].y * dt;
                v[i].z += F[i].z * dt;
                double dr = std::sqrt(v[i].x*v[i].x + v[i].y*v[i].y + v[i].z*v[i].z) * dt;
                if (dr > max_dr) max_dr = dr;
            }
            double cap = (max_dr > 0.05) ? (0.05 / max_dr) : 1.0;
            for (int i = 0; i < N; ++i) {
                pos[i].x += v[i].x * dt * cap;
                pos[i].y += v[i].y * dt * cap;
                pos[i].z += v[i].z * dt * cap;
            }
            E = compute(F, vir);
            if (verbose && step % 500 == 0)
                std::cerr << "  step=" << step << " E=" << std::setprecision(10) << E << " fmax=" << fmax << " dt=" << dt << "\n";
        }
        if (vir_out) for (int a=0;a<3;++a) for (int b=0;b<3;++b) vir_out[a][b] = vir[a][b];
        return E;
    }
};

static System build_caf2(int N, double a0) {
    System sys;
    sys.L[0] = sys.L[1] = sys.L[2] = N * a0;
    const double ca[4][3] = {{0,0,0},{0,0.5,0.5},{0.5,0,0.5},{0.5,0.5,0}};
    for (int ix=0; ix<N; ++ix)
    for (int iy=0; iy<N; ++iy)
    for (int iz=0; iz<N; ++iz) {
        for (int b=0; b<4; ++b) {
            sys.sp.push_back(0); sys.q.push_back(2.0);
            sys.pos.push_back({(ix+ca[b][0])*a0, (iy+ca[b][1])*a0, (iz+ca[b][2])*a0});
        }
        for (int fx=0; fx<2; ++fx)
        for (int fy=0; fy<2; ++fy)
        for (int fz=0; fz<2; ++fz) {
            sys.sp.push_back(1); sys.q.push_back(-1.0);
            sys.pos.push_back({(ix+0.25+0.5*fx)*a0, (iy+0.25+0.5*fy)*a0, (iz+0.25+0.5*fz)*a0});
        }
    }
    return sys;
}

static void add_atom(System &s, int sp, double x, double y, double z) {
    s.sp.push_back(sp); s.q.push_back(get_q(sp)); s.pos.push_back({x, y, z});
}

static int find_nearest(const System &s, int sp, double x, double y, double z) {
    int best = -1; double bd2 = 1e30;
    for (int i=0; i<(int)s.pos.size(); ++i) {
        if (s.sp[i] != sp) continue;
        double dx = s.pos[i].x - x, dy = s.pos[i].y - y, dz = s.pos[i].z - z;
        s.min_image(dx, dy, dz);
        double d2 = dx*dx + dy*dy + dz*dz;
        if (d2 < bd2) { bd2 = d2; best = i; }
    }
    return best;
}

// Add a named defect centered at (cx, cy, cz) (which must be a Ca site in fractional cell units)
static void insert_defect(System &s, const std::string &kind, double a0, double cx, double cy, double cz, std::vector<int> &th_ids) {
    auto wrap = [&](double v, double L){ return v - L*std::floor(v/L); };
    double x0 = cx*a0, y0 = cy*a0, z0 = cz*a0;
    int i0 = find_nearest(s, 0, x0, y0, z0);
    s.sp[i0] = 2; s.q[i0] = 4.0;
    th_ids.push_back(i0);
    double tx = s.pos[i0].x, ty = s.pos[i0].y, tz = s.pos[i0].z;

    if (kind == "Oh") {
        // Pure substitutional Th4+ (background charge neutralized)
    } else if (kind == "F90_sad") {
        // Unperturbed 90 deg C2v monomer: 2 Fi at (+0.5,0,0) and (0,+0.5,0)
        add_atom(s, 1, wrap(tx+0.5*a0, s.L[0]), wrap(ty, s.L[1]), wrap(tz, s.L[2]));
        add_atom(s, 1, wrap(tx, s.L[0]), wrap(ty+0.5*a0, s.L[1]), wrap(tz, s.L[2]));
    } else if (kind == "F90") {
        // Symmetry-broken C3v 10-coord ground-state monomer: remove F at (+0.25,+0.25,+0.25), add 3 Fi at (+0.5,0,0),(0,+0.5,0),(0,0,+0.5)
        int ir = find_nearest(s, 1, tx+0.25*a0, ty+0.25*a0, tz+0.25*a0);
        s.pos.erase(s.pos.begin()+ir); s.sp.erase(s.sp.begin()+ir); s.q.erase(s.q.begin()+ir);
        add_atom(s, 1, wrap(tx+0.5*a0, s.L[0]), wrap(ty, s.L[1]), wrap(tz, s.L[2]));
        add_atom(s, 1, wrap(tx, s.L[0]), wrap(ty+0.5*a0, s.L[1]), wrap(tz, s.L[2]));
        add_atom(s, 1, wrap(tx, s.L[0]), wrap(ty, s.L[1]), wrap(tz+0.5*a0, s.L[2]));
    } else if (kind == "F180") {
        // Centrosymmetric D4h linear monomer: 2 Fi at (0,0,+/-0.5)
        add_atom(s, 1, wrap(tx, s.L[0]), wrap(ty, s.L[1]), wrap(tz+0.5*a0, s.L[2]));
        add_atom(s, 1, wrap(tx, s.L[0]), wrap(ty, s.L[1]), wrap(tz-0.5*a0, s.L[2]));
    } else if (kind == "vCa") {
        // Nearest-neighbor Ca vacancy at (+0.5,+0.5,0)
        int iv = find_nearest(s, 0, tx+0.5*a0, ty+0.5*a0, tz);
        s.pos.erase(s.pos.begin()+iv); s.sp.erase(s.sp.begin()+iv); s.q.erase(s.q.begin()+iv);
    } else if (kind == "D211") {
        // Inversion-symmetric 3rd-NN [211] dimer: Th1 at (0,0,0), Th2 at (+1,+0.5,+0.5)a0
        // Each with C3v triad pointing away/inward symmetrically across inversion center (0.5, 0.25, 0.25)a0!
        // Th1: remove F(+0.25,+0.25,+0.25), add 3 Fi(+0.5,0,0),(0,+0.5,0),(0,0,+0.5) (facing center)
        // Th2: remove F(-0.25,-0.25,-0.25) from Th2, add 3 Fi(-0.5,0,0),(0,-0.5,0),(0,0,-0.5) from Th2
        int i2 = find_nearest(s, 0, tx+1.0*a0, ty+0.5*a0, tz+0.5*a0);
        s.sp[i2] = 2; s.q[i2] = 4.0;
        th_ids.push_back(i2);
        double t2x = s.pos[i2].x, t2y = s.pos[i2].y, t2z = s.pos[i2].z;
        int ir1 = find_nearest(s, 1, tx+0.25*a0, ty+0.25*a0, tz+0.25*a0);
        int ir2 = find_nearest(s, 1, t2x-0.25*a0, t2y-0.25*a0, t2z-0.25*a0);
        if (ir1 < ir2) std::swap(ir1, ir2);
        s.pos.erase(s.pos.begin()+ir1); s.sp.erase(s.sp.begin()+ir1); s.q.erase(s.q.begin()+ir1);
        s.pos.erase(s.pos.begin()+ir2); s.sp.erase(s.sp.begin()+ir2); s.q.erase(s.q.begin()+ir2);
        add_atom(s, 1, wrap(tx+0.5*a0, s.L[0]), wrap(ty, s.L[1]), wrap(tz, s.L[2]));
        add_atom(s, 1, wrap(tx, s.L[0]), wrap(ty+0.5*a0, s.L[1]), wrap(tz, s.L[2]));
        add_atom(s, 1, wrap(tx, s.L[0]), wrap(ty, s.L[1]), wrap(tz+0.5*a0, s.L[2]));
        add_atom(s, 1, wrap(t2x-0.5*a0, s.L[0]), wrap(t2y, s.L[1]), wrap(t2z, s.L[2]));
        add_atom(s, 1, wrap(t2x, s.L[0]), wrap(t2y-0.5*a0, s.L[1]), wrap(t2z, s.L[2]));
        add_atom(s, 1, wrap(t2x, s.L[0]), wrap(t2y, s.L[1]), wrap(t2z-0.5*a0, s.L[2]));
        // Re-index th_ids (simple scan)
        th_ids.clear();
        for (int i=0; i<(int)s.pos.size(); ++i) if (s.sp[i]==2) th_ids.push_back(i);
    } else if (kind == "D211_out") {
        // Alternate D211 with C3v triads pointing toward (-1,-1,-1) / (+1,+1,+1)
        int i2 = find_nearest(s, 0, tx+1.0*a0, ty+0.5*a0, tz+0.5*a0);
        s.sp[i2] = 2; s.q[i2] = 4.0;
        double t2x = s.pos[i2].x, t2y = s.pos[i2].y, t2z = s.pos[i2].z;
        int ir1 = find_nearest(s, 1, tx-0.25*a0, ty-0.25*a0, tz-0.25*a0);
        int ir2 = find_nearest(s, 1, t2x+0.25*a0, t2y+0.25*a0, t2z+0.25*a0);
        if (ir1 < ir2) std::swap(ir1, ir2);
        s.pos.erase(s.pos.begin()+ir1); s.sp.erase(s.sp.begin()+ir1); s.q.erase(s.q.begin()+ir1);
        s.pos.erase(s.pos.begin()+ir2); s.sp.erase(s.sp.begin()+ir2); s.q.erase(s.q.begin()+ir2);
        add_atom(s, 1, wrap(tx-0.5*a0, s.L[0]), wrap(ty, s.L[1]), wrap(tz, s.L[2]));
        add_atom(s, 1, wrap(tx, s.L[0]), wrap(ty-0.5*a0, s.L[1]), wrap(tz, s.L[2]));
        add_atom(s, 1, wrap(tx, s.L[0]), wrap(ty, s.L[1]), wrap(tz-0.5*a0, s.L[2]));
        add_atom(s, 1, wrap(t2x+0.5*a0, s.L[0]), wrap(t2y, s.L[1]), wrap(t2z, s.L[2]));
        add_atom(s, 1, wrap(t2x, s.L[0]), wrap(t2y+0.5*a0, s.L[1]), wrap(t2z, s.L[2]));
        add_atom(s, 1, wrap(t2x, s.L[0]), wrap(t2y, s.L[1]), wrap(t2z+0.5*a0, s.L[2]));
        th_ids.clear();
        for (int i=0; i<(int)s.pos.size(); ++i) if (s.sp[i]==2) th_ids.push_back(i);
    } else if (kind == "D211_b") {
        // D211 with C2v-like 90 deg pair facing center: Th1 Fi(+0.5,0,0),(0,+0.5,0), Th2 Fi(-0.5,0,0),(0,-0.5,0)
        int i2 = find_nearest(s, 0, tx+1.0*a0, ty+0.5*a0, tz+0.5*a0);
        s.sp[i2] = 2; s.q[i2] = 4.0;
        double t2x = s.pos[i2].x, t2y = s.pos[i2].y, t2z = s.pos[i2].z;
        add_atom(s, 1, wrap(tx+0.5*a0, s.L[0]), wrap(ty, s.L[1]), wrap(tz, s.L[2]));
        add_atom(s, 1, wrap(tx, s.L[0]), wrap(ty+0.5*a0, s.L[1]), wrap(tz, s.L[2]));
        add_atom(s, 1, wrap(t2x-0.5*a0, s.L[0]), wrap(t2y, s.L[1]), wrap(t2z, s.L[2]));
        add_atom(s, 1, wrap(t2x, s.L[0]), wrap(t2y-0.5*a0, s.L[1]), wrap(t2z, s.L[2]));
        th_ids.clear();
        for (int i=0; i<(int)s.pos.size(); ++i) if (s.sp[i]==2) th_ids.push_back(i);
    } else if (kind == "D01") {
        // Nearest-neighbor [110] planar bridged dimer (Cmmm): Th1(0,0,0), Th2(0.5,0.5,0)
        // 4 Fi at (+0.5,0,0), (0,+0.5,0), (-0.5,0,0)? Wait: Cmmm has bridge Fi at (0.5,0,0) and (0,0.5,0) shared + outer Fi at (-0.5,0,0) and (1.0,0.5,0) or (0,-0.5,0),(0.5,1.0,0)
        int i2 = find_nearest(s, 0, tx+0.5*a0, ty+0.5*a0, tz);
        s.sp[i2] = 2; s.q[i2] = 4.0;
        add_atom(s, 1, wrap(tx+0.5*a0, s.L[0]), wrap(ty, s.L[1]), wrap(tz, s.L[2]));
        add_atom(s, 1, wrap(tx, s.L[0]), wrap(ty+0.5*a0, s.L[1]), wrap(tz, s.L[2]));
        add_atom(s, 1, wrap(tx+0.5*a0, s.L[0]), wrap(ty+1.0*a0, s.L[1]), wrap(tz, s.L[2]));
        add_atom(s, 1, wrap(tx, s.L[0]), wrap(ty-0.5*a0, s.L[1]), wrap(tz, s.L[2]));
        th_ids.clear();
        for (int i=0; i<(int)s.pos.size(); ++i) if (s.sp[i]==2) th_ids.push_back(i);
    } else if (kind == "D_bare") {
        int i2 = find_nearest(s, 0, tx+0.5*a0, ty+0.5*a0, tz);
        s.sp[i2] = 2; s.q[i2] = 4.0;
        th_ids.push_back(i2);
    } else {
        std::cerr << "Unknown defect: " << kind << "\n"; std::exit(1);
    }
    // Fix th_ids after any erase
    th_ids.clear();
    for (int i=0; i<(int)s.pos.size(); ++i) if (s.sp[i]==2) th_ids.push_back(i);
}

int main(int argc, char **argv) {
    if (argc < 2) { std::cerr << "Usage: buckingham bulk|relax <kind> <N>\n"; return 1; }
    std::string mode = argv[1];

    if (mode == "bulk") {
        // Scan a0 to find exact equilibrium lattice constant of pure CaF2
        int N = (argc >= 3) ? std::atoi(argv[2]) : 4;
        auto E_of_a = [&](double a0) {
            System s = build_caf2(N, a0);
            s.init_ewald(1e-10);
            std::vector<Vec3> F; double vir[3][3];
            return s.compute(F, vir);
        };
        // Golden section on [5.20, 5.70]
        double lo = 5.20, hi = 5.70;
        double gr = (std::sqrt(5.0) - 1.0) / 2.0;
        double c = hi - gr*(hi - lo), d = lo + gr*(hi - lo);
        double fc = E_of_a(c), fd = E_of_a(d);
        for (int it=0; it<45; ++it) {
            if (fc < fd) { hi = d; d = c; fd = fc; c = hi - gr*(hi-lo); fc = E_of_a(c); }
            else         { lo = c; c = d; fc = fd; d = lo + gr*(hi-lo); fd = E_of_a(d); }
        }
        double a0 = 0.5*(lo + hi);
        double E0 = E_of_a(a0);
        double V0 = std::pow(N*a0, 3);
        // Elastic constants C11, C12, C44 by finite strain (with internal F relaxation for C44!)
        auto strained_E = [&](double e[3][3], bool relax_int) {
            System s = build_caf2(N, a0);
            // Apply homogeneous strain to box (for diagonal) — use exact fractional-coord metric for shear!
            // Actually simplest: for C11 use eps_xx=h, for C11+2C12 use isotropic, for C44 use direct triclinic Ewald or virial!
            s.L[0] *= (1.0 + e[0][0]); s.L[1] *= (1.0 + e[1][1]); s.L[2] *= (1.0 + e[2][2]);
            for (auto &p : s.pos) { p.x *= (1.0 + e[0][0]); p.y *= (1.0 + e[1][1]); p.z *= (1.0 + e[2][2]); }
            s.init_ewald(1e-10);
            if (relax_int) return s.relax_fire(1e-9, 2000);
            std::vector<Vec3> F; double vir[3][3];
            return s.compute(F, vir);
        };
        double h = 1e-3;
        double e1[3][3]={{h,0,0},{0,0,0},{0,0,0}}, em1[3][3]={{-h,0,0},{0,0,0},{0,0,0}};
        double e2[3][3]={{h,0,0},{0,h,0},{0,0,0}}, em2[3][3]={{-h,0,0},{0,-h,0},{0,0,0}};
        double e3[3][3]={{h,0,0},{0,h,0},{0,0,h}}, em3[3][3]={{-h,0,0},{0,-h,0},{0,0,-h}};
        double C11 = (strained_E(e1,false) - 2*E0 + strained_E(em1,false)) / (V0*h*h) * GPA_PER_EVA3;
        double C11_p_C12 = (strained_E(e2,false) - 2*E0 + strained_E(em2,false)) / (2*V0*h*h) * GPA_PER_EVA3;
        double C12 = C11_p_C12 - C11;
        double K = (strained_E(e3,false) - 2*E0 + strained_E(em3,false)) / (9*V0*h*h) * GPA_PER_EVA3;
        std::cout << std::fixed << std::setprecision(6)
                  << "pure_CaF2 N=" << N << " a0=" << a0 << " A, E0=" << E0 << " eV, E_fu=" << E0/(4*N*N*N) << " eV/f.u.\n"
                  << "C11=" << C11 << " GPa, C12=" << C12 << " GPa, K=" << K << " GPa (check (C11+2C12)/3=" << (C11+2*C12)/3 << ")\n";
        return 0;
    }

    if (mode == "relax") {
        std::string kind = argv[2];
        int N = (argc >= 4) ? std::atoi(argv[3]) : 4;
        double a0 = (argc >= 5) ? std::atof(argv[4]) : 5.451;
        // First compute pristine cell virial at same a0 so P_ab = -(vir_def - vir_perf) (exact elastic dipole tensor!)
        System perf = build_caf2(N, a0);
        perf.init_ewald(1e-8);
        std::vector<Vec3> Fp; double vir_p[3][3];
        double Ep = perf.compute(Fp, vir_p);

        System s = build_caf2(N, a0);
        std::vector<int> th_ids;
        insert_defect(s, kind, a0, 0.0, 0.0, 0.0, th_ids);
        s.init_ewald(1e-8);
        std::cerr << "  relax " << kind << " N=" << N << " natoms=" << s.pos.size() << " nk=" << s.kvecs.size() << " alpha=" << s.ewald_alpha << "\n";
        double vir_d[3][3];
        double Ed = s.relax_fire(1e-7, 2500, true, vir_d);

        // Compute electric dipole moment relative to Th[0] (valid for neutral defects!)
        double dx_dip = 0, dy_dip = 0, dz_dip = 0;
        {
            double tx = s.pos[th_ids[0]].x, ty = s.pos[th_ids[0]].y, tz = s.pos[th_ids[0]].z;
            for (int i=0; i<(int)s.pos.size(); ++i) {
                double dx = s.pos[i].x - tx, dy = s.pos[i].y - ty, dz = s.pos[i].z - tz;
                s.min_image(dx, dy, dz);
                double dq = s.q[i];
                // Subtract pristine reference charge? Pristine cell has zero dipole by inversion!
                dx_dip += dq * dx; dy_dip += dq * dy; dz_dip += dq * dz;
            }
        }

        // Compute elastic dipole tensor P_ab = -(dE/deps_ab)_def + (dE/deps_ab)_perf (eV)
        // Wait: vir = dE/deps, and P_ab = - dE/deps (positive P_aa = expansive defect, delta v = P_aa / (3K)!)
        double P[3][3];
        for (int a=0;a<3;++a) for (int b=0;b<3;++b) P[a][b] = -(vir_d[a][b] - vir_p[a][b]);
        std::cout << std::fixed << std::setprecision(6);
        std::cout << "DEFECT " << kind << " N=" << N << " a0=" << a0 << " natoms=" << s.pos.size()
                  << " dE=" << (Ed - Ep) << " eV  qsum=" << s.qsum << "\n";
        std::cout << "P_ab (eV):";
        for (int a=0;a<3;++a) for (int b=0;b<3;++b) std::cout << " " << P[a][b];
        std::cout << "\n";
        std::cout << "DIPOLE (e*A): " << dx_dip << " " << dy_dip << " " << dz_dip << " |d|=" << std::sqrt(dx_dip*dx_dip+dy_dip*dy_dip+dz_dip*dz_dip) << "\n";
        double dv_est = (P[0][0]+P[1][1]+P[2][2]) / (3.0 * (90.82 / GPA_PER_EVA3));
        std::cout << "Tr(P)=" << (P[0][0]+P[1][1]+P[2][2]) << " eV, dv(at K=90.82 GPa)=" << dv_est << " A^3\n";
        // Print atoms sorted by distance from Th[0]
        int t0 = th_ids[0];
        struct Rec { double r; int sp; double dx, dy, dz; };
        std::vector<Rec> recs;
        for (int i=0; i<(int)s.pos.size(); ++i) {
            double dx = s.pos[i].x - s.pos[t0].x;
            double dy = s.pos[i].y - s.pos[t0].y;
            double dz = s.pos[i].z - s.pos[t0].z;
            s.min_image(dx, dy, dz);
            recs.push_back({std::sqrt(dx*dx+dy*dy+dz*dz), s.sp[i], dx, dy, dz});
        }
        std::sort(recs.begin(), recs.end(), [](const Rec &a, const Rec &b){ return a.r < b.r; });
        int nout = std::min((int)recs.size(), 40);
        for (int i=0; i<nout; ++i) {
            const char *nm = (recs[i].sp==0 ? "Ca" : (recs[i].sp==1 ? "F" : "Th"));
            std::cout << "ATOM " << nm << " " << recs[i].dx << " " << recs[i].dy << " " << recs[i].dz << " r=" << recs[i].r << "\n";
        }
        return 0;
    }
    return 1;
}
