// Self-contained 3D glass simulation, minimization, shear-relaxation, AQS
// True/Fictitious branch classification, and Extended-Hessian assembly engine.
// Supports:
//   model 0: poly  - 3D polydisperse IPL-12, polynomial C^2 cutoff (xc=1.25)
//   model 1: m2    - 3D polydisperse IPL-12, tanh-tapered m=2, kappa=6
//   model 2: minf  - 3D polydisperse IPL-12, tanh-tapered m=inf, kappa=6
//   model 3: kalj  - 3D Kob-Andersen 80:20 LJ, polynomial C^2 cutoff (rc=2.5*sig)
//   model 4: m4    - 3D polydisperse IPL-12, tanh-tapered m=4, kappa=6
//
// Compile shared library:
//   g++ -O3 -march=native -std=c++17 -fopenmp -shared -fPIC qlm_engine.cpp -o libqlm.so

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <random>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr double PI = 3.14159265358979323846;

// Fast deterministic PRNG (xoshiro256**)
struct RNG {
    uint64_t s[4];
    explicit RNG(uint64_t seed) {
        uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < 4; ++i) {
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
        }
    }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next_u64() {
        const uint64_t res = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return res;
    }
    inline double uniform() { return (next_u64() >> 11) * (1.0 / 9007199254740992.0); }
    inline uint64_t randint(uint64_t n) { return next_u64() % n; }
    bool has_spare = false;
    double spare = 0.0;
    inline double normal() {
        if (has_spare) { has_spare = false; return spare; }
        double u, v, r2;
        do {
            u = 2.0 * uniform() - 1.0;
            v = 2.0 * uniform() - 1.0;
            r2 = u * u + v * v;
        } while (r2 >= 1.0 || r2 == 0.0);
        double fac = std::sqrt(-2.0 * std::log(r2) / r2);
        spare = v * fac;
        has_spare = true;
        return u * fac;
    }
    // Gamma(shape, 1) via Marsaglia & Tsang
    inline double gamma(double a) {
        if (a < 1.0) {
            double u = std::max(uniform(), 1e-300);
            return gamma(a + 1.0) * std::pow(u, 1.0 / a);
        }
        double d = a - 1.0 / 3.0;
        double c = 1.0 / std::sqrt(9.0 * d);
        for (;;) {
            double x = normal();
            double v = 1.0 + c * x;
            if (v <= 0.0) continue;
            v = v * v * v;
            double u = uniform();
            if (u < 1.0 - 0.0331 * x * x * x * x) return d * v;
            if (std::log(std::max(u, 1e-300)) < 0.5 * x * x + d * (1.0 - v + std::log(v))) return d * v;
        }
    }
};

// Pair potential evaluation: returns V, sets V1 = dV/dr and V2 = d^2V/dr^2
// For IPL models (0,1,2,4): sigma = sigma_ij, eps = 1.0, rc = 1.25 * sigma
// For KALJ (model 3): type pair encodes eps and sigma, rc = 2.5 * sigma
struct PairParams {
    double sigma;
    double eps;
    double rc;
};

static constexpr double IPL_XC = 1.25;
static constexpr double IPL_KAPPA = 6.0;
static constexpr double IPL_C0 = -28.0 / (1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25);
static constexpr double IPL_C2 = 48.0 / (1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25);
static constexpr double IPL_C4 = -21.0 / (1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25 * 1.25);

// KA-LJ C^2 polynomial coefficients at r_c/sigma = 2.5
// V(r) = 4*eps * [u^-12 - u^-6 + c0 + c2*u^2 + c4*u^4]
static constexpr double KALJ_XC = 2.5;
static constexpr double KALJ_C0 = 0.040490237952000005;
static constexpr double KALJ_C2 = -0.009701550981120001;
static constexpr double KALJ_C4 = 0.0006201261686784001;

// Evaluates tapered IPL potential: V(r) = (sigma/rc)^12 * (x^-12 - 1) * tanh(kappa * T_m(x))
// where x = r / rc.
static inline double eval_tapered(double r, double sigma, double rc, double kappa, int m_mode,
                                  double& dVdr, double& d2Vdr2, bool need_hess) {
    if (r >= rc) { dVdr = 0.0; d2Vdr2 = 0.0; return 0.0; }
    double inv_rc = 1.0 / rc;
    double x = r * inv_rc;
    if (x >= 1.0) { dVdr = 0.0; d2Vdr2 = 0.0; return 0.0; }

    double pref = std::pow(sigma * inv_rc, 12);
    double inv_x = 1.0 / x;
    double inv_x2 = inv_x * inv_x;
    double inv_x6 = inv_x2 * inv_x2 * inv_x2;
    double inv_x12 = inv_x6 * inv_x6;
    double f = inv_x12 - 1.0;
    double fp = -12.0 * inv_x12 * inv_x;
    double fpp = 156.0 * inv_x12 * inv_x2;

    double T, Tp, Tpp;
    if (m_mode == 2) {
        double u = 1.0 - x * x;
        T = u * u;
        Tp = -4.0 * x * u;
        Tpp = -4.0 * (1.0 - 3.0 * x * x);
    } else if (m_mode == 4) {
        double u = 1.0 - x * x;
        double u2 = u * u;
        T = u2 * u2;
        Tp = -8.0 * x * u2 * u;
        Tpp = -8.0 * u2 * (1.0 - 7.0 * x * x);
    } else { // m = infinity: T(x) = exp(x / (2*(x-1)))
        double omx = 1.0 - x;
        if (omx <= 8.0e-4) {
            dVdr = 0.0; d2Vdr2 = 0.0; return 0.0;
        }
        double q = 1.0 / omx;
        double arg = -0.5 * x * q;
        if (arg < -55.0) { // (110)^4 * exp(-55) ~ 2e-16, strictly below float64 precision
            dVdr = 0.0; d2Vdr2 = 0.0; return 0.0;
        }
        T = std::exp(arg);
        // g(x) = x / (2(x-1)) = -1/2 - 1/(2(1-x))
        // g'(x) = -1 / (2*(1-x)^2), g''(x) = -1 / (1-x)^3
        double gp = -0.5 * q * q;
        double gpp = -q * q * q;
        Tp = T * gp;
        Tpp = T * (gp * gp + gpp);
    }

    double z = kappa * T;
    double th = (z > 20.0) ? 1.0 : std::tanh(z);
    double sech2 = 1.0 - th * th;
    double gp1 = kappa * Tp * sech2; // d/dx tanh(kappa*T)
    double g = th;

    double V = pref * f * g;
    double dVdx = pref * (fp * g + f * gp1);
    dVdr = dVdx * inv_rc;
    if (need_hess) {
        double gp2 = kappa * sech2 * (Tpp - 2.0 * kappa * th * Tp * Tp);
        double d2Vdx2 = pref * (fpp * g + 2.0 * fp * gp1 + f * gp2);
        d2Vdr2 = d2Vdx2 * inv_rc * inv_rc;
    } else {
        d2Vdr2 = 0.0;
    }
    return V;
}

static inline double eval_pair(int model, double r, double r2, double sigma, double eps,
                               double& psi1, double& psi2, bool need_hess) {
    // Returns V; psi1 = V'(r)/r; psi2 = (V''(r) - V'(r)/r)/r^2
    if (model == 0) { // poly IPL-12
        double rc = IPL_XC * sigma;
        if (r >= rc) { psi1 = 0.0; psi2 = 0.0; return 0.0; }
        double is2 = 1.0 / (sigma * sigma);
        double u2 = r2 * is2;
        double iu2 = 1.0 / u2;
        double iu6 = iu2 * iu2 * iu2;
        double iu12 = iu6 * iu6;
        double V = iu12 + IPL_C0 + IPL_C2 * u2 + IPL_C4 * u2 * u2;
        // dV/dr = (1/sigma) * (-12 iu12/u + 2 c2 u + 4 c4 u^3)
        // psi1 = (dV/dr)/r = is2 * (-12 iu12 * iu2 + 2 c2 + 4 c4 u2)
        psi1 = is2 * (-12.0 * iu12 * iu2 + 2.0 * IPL_C2 + 4.0 * IPL_C4 * u2);
        if (need_hess) {
            // d^2V/dr^2 = is2 * (156 iu12 * iu2 + 2 c2 + 12 c4 u2)
            double d2 = is2 * (156.0 * iu12 * iu2 + 2.0 * IPL_C2 + 12.0 * IPL_C4 * u2);
            psi2 = (d2 - psi1) / r2;
        } else {
            psi2 = 0.0;
        }
        return V;
    } else if (model == 3) { // KA-LJ C^2
        double rc = KALJ_XC * sigma;
        if (r >= rc) { psi1 = 0.0; psi2 = 0.0; return 0.0; }
        double is2 = 1.0 / (sigma * sigma);
        double u2 = r2 * is2;
        double iu2 = 1.0 / u2;
        double iu6 = iu2 * iu2 * iu2;
        double iu12 = iu6 * iu6;
        double f4e = 4.0 * eps;
        double V = f4e * (iu12 - iu6 + KALJ_C0 + KALJ_C2 * u2 + KALJ_C4 * u2 * u2);
        psi1 = f4e * is2 * (-12.0 * iu12 * iu2 + 6.0 * iu6 * iu2 + 2.0 * KALJ_C2 + 4.0 * KALJ_C4 * u2);
        if (need_hess) {
            double d2 = f4e * is2 * (156.0 * iu12 * iu2 - 42.0 * iu6 * iu2 + 2.0 * KALJ_C2 + 12.0 * KALJ_C4 * u2);
            psi2 = (d2 - psi1) / r2;
        } else {
            psi2 = 0.0;
        }
        return V;
    } else {
        int m_mode = (model == 1) ? 2 : ((model == 4) ? 4 : 0);
        double rc = IPL_XC * sigma;
        double dVdr, d2Vdr2;
        double V = eval_tapered(r, sigma, rc, IPL_KAPPA, m_mode, dVdr, d2Vdr2, need_hess);
        double ir = 1.0 / r;
        psi1 = dVdr * ir;
        if (need_hess) {
            psi2 = (d2Vdr2 - psi1) / r2;
        } else {
            psi2 = 0.0;
        }
        return V;
    }
}

// Orthonormal symmetric 3x3 strain basis E_a (a=0..5), Tr(E_a E_b) = delta_ab
// 0: isotropic (1/sqrt3) diag(1,1,1)
// 1: pure 1    (1/sqrt2) diag(1,-1,0)
// 2: pure 2    (1/sqrt6) diag(1,1,-2)
// 3: simple yz (1/sqrt2) (e2 e3^T + e3 e2^T)
// 4: simple zx (1/sqrt2) (e3 e1^T + e1 e3^T)
// 5: simple xy (1/sqrt2) (e1 e2^T + e2 e1^T)
static inline void strain_action(int a, double rx, double ry, double rz,
                                 double& wx, double& wy, double& wz, double& q) {
    static const double S2 = 1.0 / std::sqrt(2.0);
    static const double S3 = 1.0 / std::sqrt(3.0);
    static const double S6 = 1.0 / std::sqrt(6.0);
    switch (a) {
        case 0: wx = S3 * rx; wy = S3 * ry; wz = S3 * rz; q = S3 * (rx*rx + ry*ry + rz*rz); break;
        case 1: wx = S2 * rx; wy = -S2 * ry; wz = 0.0;    q = S2 * (rx*rx - ry*ry); break;
        case 2: wx = S6 * rx; wy = S6 * ry; wz = -2.0*S6*rz; q = S6 * (rx*rx + ry*ry - 2.0*rz*rz); break;
        case 3: wx = 0.0;     wy = S2 * rz; wz = S2 * ry; q = 2.0 * S2 * ry * rz; break;
        case 4: wx = S2 * rz; wy = 0.0;     wz = S2 * rx; q = 2.0 * S2 * rz * rx; break;
        case 5: wx = S2 * ry; wy = S2 * rx; wz = 0.0;     q = 2.0 * S2 * rx * ry; break;
        default: wx = wy = wz = q = 0.0; break;
    }
}

struct Box {
    // Upper triangular: H = [[Lx, xy, xz], [0, Ly, yz], [0, 0, Lz]]
    double Lx, Ly, Lz, xy, xz, yz;
    // Precomputed inverses for fast inner loops
    double inv_Lx = 1.0, inv_Ly = 1.0, inv_Lz = 1.0, hLx = 0.5, hLy = 0.5, hLz = 0.5;
    bool cubic_flag = true;
    inline void update_cache() {
        inv_Lx = 1.0 / Lx; inv_Ly = 1.0 / Ly; inv_Lz = 1.0 / Lz;
        hLx = 0.5 * Lx; hLy = 0.5 * Ly; hLz = 0.5 * Lz;
        cubic_flag = (xy == 0.0 && xz == 0.0 && yz == 0.0);
    }
    void set_cubic(double L) { Lx = Ly = Lz = L; xy = xz = yz = 0.0; update_cache(); }
    double vol() const { return Lx * Ly * Lz; }
    bool is_cubic() const { return cubic_flag; }
    // Fast orthorhombic minimum image (zero divisions!)
    inline void min_image_ortho(double& rx, double& ry, double& rz) const {
        if (rx > hLx) rx -= Lx; else if (rx < -hLx) rx += Lx;
        if (ry > hLy) ry -= Ly; else if (ry < -hLy) ry += Ly;
        if (rz > hLz) rz -= Lz; else if (rz < -hLz) rz += Lz;
    }
    // Cartesian r = H * s
    inline void s_to_r(double sx, double sy, double sz, double& rx, double& ry, double& rz) const {
        rz = Lz * sz;
        ry = Ly * sy + yz * sz;
        rx = Lx * sx + xy * sy + xz * sz;
    }
    inline void r_to_s(double rx, double ry, double rz, double& sx, double& sy, double& sz) const {
        sz = rz * inv_Lz;
        sy = (ry - yz * sz) * inv_Ly;
        sx = (rx - xy * sy - xz * sz) * inv_Lx;
    }
    inline void wrap_s(double& sx, double& sy, double& sz) const {
        sz -= std::floor(sz);
        sy -= std::floor(sy);
        sx -= std::floor(sx);
    }
    inline void min_image_ds(double& dsx, double& dsy, double& dsz,
                             double& rx, double& ry, double& rz) const {
        dsz -= std::round(dsz);
        dsy -= std::round(dsy);
        dsx -= std::round(dsx);
        rz = Lz * dsz;
        ry = Ly * dsy + yz * dsz;
        rx = Lx * dsx + xy * dsy + xz * dsz;
    }
    inline void min_image_r(double& rx, double& ry, double& rz) const {
        if (cubic_flag) { min_image_ortho(rx, ry, rz); return; }
        double sz_sh = std::round(rz * inv_Lz);
        rz -= sz_sh * Lz; ry -= sz_sh * yz; rx -= sz_sh * xz;
        double sy_sh = std::round(ry * inv_Ly);
        ry -= sy_sh * Ly; rx -= sy_sh * xy;
        double sx_sh = std::round(rx * inv_Lx);
        rx -= sx_sh * Lx;
    }
    // Flip triclinic tilts to stay in [-L/2, L/2] (for safety during large shear)
    void reduce_tilt(std::vector<double>& sx, std::vector<double>& sy, std::vector<double>& sz) {
        int N = (int)sx.size();
        auto flip_yz = [&](double k) {
            yz -= k * Ly; xz -= k * xy;
            for (int i = 0; i < N; ++i) { sy[i] += k * sz[i]; wrap_s(sx[i], sy[i], sz[i]); }
        };
        auto flip_xz = [&](double k) {
            xz -= k * Lx;
            for (int i = 0; i < N; ++i) { sx[i] += k * sz[i]; wrap_s(sx[i], sy[i], sz[i]); }
        };
        auto flip_xy = [&](double k) {
            xy -= k * Lx;
            for (int i = 0; i < N; ++i) { sx[i] += k * sy[i]; wrap_s(sx[i], sy[i], sz[i]); }
        };
        for (int it = 0; it < 4; ++it) {
            double ky = std::round(yz / Ly); if (ky != 0.0) flip_yz(ky);
            double kz = std::round(xz / Lx); if (kz != 0.0) flip_xz(kz);
            double kx = std::round(xy / Lx); if (kx != 0.0) flip_xy(kx);
        }
    }
    // Minimum perpendicular thickness of box faces (to verify 2*rc < d_min)
    double min_perp_thickness() const {
        // Normals to faces:
        // face z (a x b): normal (0,0,1), d_z = Lz
        // face y (c x a): a=(Lx,0,0), c=(xz,yz,Lz) -> c x a = (0, Lx*Lz, -Lx*yz)
        double dy = Ly * Lz / std::sqrt(Lz * Lz + yz * yz);
        // face x (b x c): b=(xy,Ly,0), c=(xz,yz,Lz) -> b x c = (Ly*Lz, -xy*Lz, xy*yz - Ly*xz)
        double nx = Ly * Lz, ny = -xy * Lz, nz = xy * yz - Ly * xz;
        double dx = Lx * Ly * Lz / std::sqrt(nx * nx + ny * ny + nz * nz);
        return std::min({dx, dy, Lz});
    }
};

struct System {
    int N;
    int model;
    Box box;
    std::vector<double> sigma;  // diameters (IPL) or 0 (KALJ uses type)
    std::vector<int> type;      // 0 or 1 for KALJ
    std::vector<double> r;      // 3*N Cartesian positions
    std::vector<double> v;      // 3*N velocities
    std::vector<double> f;      // 3*N forces
    double rc_max;
    double skin = 0.25;
    // Neighbor list (stored in half-list pairs i < j)
    std::vector<int> nb_i, nb_j;
    std::vector<double> nb_sig, nb_eps, nb_rc, nb_rc2;
    // Flat CSR adjacency for fast swap MC
    std::vector<int> adj_off, adj_idx;
    std::vector<double> ref_s;  // 3*N scaled coords at last rebuild
    double ref_box[6];
    int rebuild_count = 0;
    // Cell list buffers
    std::vector<int> head, next_p;
    int nc[3] = {0, 0, 0};

    // Cached thermodynamic quantities
    double U = 0.0;
    double stress[6] = {0}; // xx, yy, zz, yz, zx, xy (Cauchy: (1/V) sum (V'/r) r_a r_b; p = -(xx+yy+zz)/3)
    double dUdH[6] = {0};   // dU/dLx, dU/dLy, dU/dLz, dU/dyz, dU/dxz, dU/dxy (at fixed s)

    void init_particles(int N_, int model_, double rho, uint64_t seed) {
        N = N_;
        model = model_;
        double V = N / rho;
        box.set_cubic(std::cbrt(V));
        sigma.assign(N, 1.0);
        type.assign(N, 0);
        r.assign(3 * N, 0.0);
        v.assign(3 * N, 0.0);
        f.assign(3 * N, 0.0);
        ref_s.assign(3 * N, 0.0);

        if (model == 3) { // KA-LJ 80:20
            int nA = (4 * N) / 5;
            for (int i = 0; i < N; ++i) type[i] = (i < nA) ? 0 : 1;
            rc_max = 2.5;
        } else {
            // Exact Mocanu et al. 2026 quantile diameters with N_d = 1500
            int Nd = std::min(N, 1500);
            if (N >= 1500 && N % 1500 == 0) Nd = 1500;
            else Nd = N;
            double smin = 0.73, smax = 1.62;
            double a2 = 1.0 / (smin * smin);
            double b2 = 1.0 / (smax * smax);
            for (int i = 0; i < N; ++i) {
                int idx = i % Nd;
                double u = (Nd > 1) ? (double(idx) / double(Nd - 1)) : 0.5;
                sigma[i] = 1.0 / std::sqrt(a2 - u * (a2 - b2));
            }
            rc_max = IPL_XC * smax;
        }

        // Random initial positions in [0, L)^3
        RNG rng(seed);
        for (int i = 0; i < 3 * N; ++i) r[i] = rng.uniform() * box.Lx;
        // Shuffle diameters/types slightly
        for (int i = N - 1; i > 0; --i) {
            int j = (int)rng.randint(i + 1);
            std::swap(sigma[i], sigma[j]);
            std::swap(type[i], type[j]);
        }
        rebuild_nlist();
    }

    inline void pair_params(int i, int j, double& sig, double& eps, double& rc) const {
        if (model == 3) {
            int ti = type[i], tj = type[j];
            if (ti == 0 && tj == 0) { sig = 1.0; eps = 1.0; }
            else if (ti != tj)      { sig = 0.8; eps = 1.5; }
            else                    { sig = 0.88; eps = 0.5; }
            rc = KALJ_XC * sig;
        } else {
            double si = sigma[i], sj = sigma[j];
            sig = 0.5 * (si + sj) * (1.0 - 0.2 * std::abs(si - sj));
            eps = 1.0;
            rc = IPL_XC * sig;
        }
    }

    void update_pair_params_after_swap() {
        int M = (int)nb_i.size();
        for (int k = 0; k < M; ++k) {
            pair_params(nb_i[k], nb_j[k], nb_sig[k], nb_eps[k], nb_rc[k]);
            nb_rc2[k] = nb_rc[k] * nb_rc[k];
        }
    }

    bool swap_mode_nlist = false;
    void rebuild_nlist() {
        box.update_cache();
        // Build cell list in scaled coordinates [0, 1)^3 using minimum perpendicular thickness
        // During swap MD we need global rc_max + skin; during normal MD/minimization we keep only rc_ij + skin (~3.5x fewer pairs!)
        double r_list = rc_max + skin;
        double dperp_z = box.Lz;
        double dperp_y = box.Ly * box.Lz / std::sqrt(box.Lz * box.Lz + box.yz * box.yz);
        double nx = box.Ly * box.Lz, ny = -box.xy * box.Lz, nz = box.xy * box.yz - box.Ly * box.xz;
        double dperp_x = box.Lx * box.Ly * box.Lz / std::sqrt(nx * nx + ny * ny + nz * nz);
        int nx_c = std::max(3, (int)std::floor(dperp_x / r_list));
        int ny_c = std::max(3, (int)std::floor(dperp_y / r_list));
        int nz_c = std::max(3, (int)std::floor(dperp_z / r_list));
        nc[0] = nx_c; nc[1] = ny_c; nc[2] = nz_c;
        int ntot = nx_c * ny_c * nz_c;
        head.assign(ntot, -1);
        next_p.assign(N, -1);

        std::vector<double> sx(N), sy(N), sz(N);
        for (int i = 0; i < N; ++i) {
            double a, b, c;
            box.r_to_s(r[3*i], r[3*i+1], r[3*i+2], a, b, c);
            box.wrap_s(a, b, c);
            sx[i] = a; sy[i] = b; sz[i] = c;
            ref_s[3*i] = a; ref_s[3*i+1] = b; ref_s[3*i+2] = c;
            int ix = std::min(nx_c - 1, (int)(a * nx_c));
            int iy = std::min(ny_c - 1, (int)(b * ny_c));
            int iz = std::min(nz_c - 1, (int)(c * nz_c));
            int cid = (iz * ny_c + iy) * nx_c + ix;
            next_p[i] = head[cid];
            head[cid] = i;
        }
        ref_box[0] = box.Lx; ref_box[1] = box.Ly; ref_box[2] = box.Lz;
        ref_box[3] = box.yz; ref_box[4] = box.xz; ref_box[5] = box.xy;

        nb_i.clear(); nb_j.clear(); nb_sig.clear(); nb_eps.clear(); nb_rc.clear(); nb_rc2.clear();
        double rl2 = r_list * r_list;
        for (int iz = 0; iz < nz_c; ++iz)
        for (int iy = 0; iy < ny_c; ++iy)
        for (int ix = 0; ix < nx_c; ++ix) {
            int c1 = (iz * ny_c + iy) * nx_c + ix;
            for (int dz = -1; dz <= 1; ++dz) {
                int jz = (iz + dz + nz_c) % nz_c;
                for (int dy = -1; dy <= 1; ++dy) {
                    int jy = (iy + dy + ny_c) % ny_c;
                    for (int dx = -1; dx <= 1; ++dx) {
                        int jx = (ix + dx + nx_c) % nx_c;
                        int c2 = (jz * ny_c + jy) * nx_c + jx;
                        if (c2 < c1) continue;
                        if (c2 == c1 && (dx != 0 || dy != 0 || dz != 0)) continue;
                        for (int i = head[c1]; i != -1; i = next_p[i]) {
                            int jstart = (c2 == c1) ? next_p[i] : head[c2];
                            for (int j = jstart; j != -1; j = next_p[j]) {
                                double dsx = sx[i] - sx[j];
                                double dsy = sy[i] - sy[j];
                                double dsz = sz[i] - sz[j];
                                double rx, ry, rz;
                                box.min_image_ds(dsx, dsy, dsz, rx, ry, rz);
                                double d2 = rx*rx + ry*ry + rz*rz;
                                if (d2 < rl2) {
                                    int a = (i < j) ? i : j;
                                    int b = (i < j) ? j : i;
                                    double sig, eps, rc;
                                    pair_params(a, b, sig, eps, rc);
                                    if (!swap_mode_nlist) {
                                        double rlp = rc + skin;
                                        if (d2 >= rlp * rlp) continue;
                                    }
                                    nb_i.push_back(a);
                                    nb_j.push_back(b);
                                    nb_sig.push_back(sig);
                                    nb_eps.push_back(eps);
                                    nb_rc.push_back(rc);
                                    nb_rc2.push_back(rc * rc);
                                }
                            }
                        }
                    }
                }
            }
        }
        rebuild_count++;
    }

    bool need_rebuild() const {
        double max_disp = 0.0;
        double dbox = std::max({std::abs(box.Lx - ref_box[0]), std::abs(box.Ly - ref_box[1]),
                                std::abs(box.Lz - ref_box[2]), std::abs(box.yz - ref_box[3]),
                                std::abs(box.xz - ref_box[4]), std::abs(box.xy - ref_box[5])});
        if (dbox > 0.25 * skin) return true;
        double thresh2 = (0.42 * skin) * (0.42 * skin);
        for (int i = 0; i < N; ++i) {
            double sx, sy, sz;
            box.r_to_s(r[3*i], r[3*i+1], r[3*i+2], sx, sy, sz);
            double dsx = sx - ref_s[3*i];
            double dsy = sy - ref_s[3*i+1];
            double dsz = sz - ref_s[3*i+2];
            double dx, dy, dz;
            box.min_image_ds(dsx, dsy, dsz, dx, dy, dz);
            double d2 = dx*dx + dy*dy + dz*dz;
            if (d2 > thresh2) return true;
            if (d2 > max_disp) max_disp = d2;
        }
        return false;
    }

    double compute_forces(bool need_stress = false, bool check_nlist = true) {
        box.update_cache();
        if (check_nlist && need_rebuild()) rebuild_nlist();
        std::fill(f.begin(), f.end(), 0.0);
        double Etot = 0.0;
        double s_xx = 0, s_yy = 0, s_zz = 0, s_yz = 0, s_zx = 0, s_xy = 0;
        double gLx = 0, gLy = 0, gLz = 0, gyz = 0, gxz = 0, gxy = 0;
        const int M = (int)nb_i.size();
        const int* ni = nb_i.data();
        const int* nj = nb_j.data();
        const double* ns = nb_sig.data();
        const double* ne = nb_eps.data();
        const double* nr2 = nb_rc2.data();
        const double* rp = r.data();
        double* fp = f.data();
        const bool is_cub = box.cubic_flag;
        const bool need_sqrt = (model != 0 && model != 3);
        const double Lx = box.Lx, Ly = box.Ly, Lz = box.Lz;
        const double iLx = box.inv_Lx, iLy = box.inv_Ly, iLz = box.inv_Lz;
        const double hLx = box.hLx, hLy = box.hLy, hLz = box.hLz;
        const double xy = box.xy, xz = box.xz, yz = box.yz;

        for (int k = 0; k < M; ++k) {
            int i = ni[k], j = nj[k];
            double rx = rp[3*i] - rp[3*j];
            double ry = rp[3*i+1] - rp[3*j+1];
            double rz = rp[3*i+2] - rp[3*j+2];
            if (is_cub) {
                if (rx > hLx) rx -= Lx; else if (rx < -hLx) rx += Lx;
                if (ry > hLy) ry -= Ly; else if (ry < -hLy) ry += Ly;
                if (rz > hLz) rz -= Lz; else if (rz < -hLz) rz += Lz;
            } else {
                double sz_sh = std::round(rz * iLz);
                rz -= sz_sh * Lz; ry -= sz_sh * yz; rx -= sz_sh * xz;
                double sy_sh = std::round(ry * iLy);
                ry -= sy_sh * Ly; rx -= sy_sh * xy;
                double sx_sh = std::round(rx * iLx);
                rx -= sx_sh * Lx;
            }
            double r2 = rx*rx + ry*ry + rz*rz;
            if (r2 >= nr2[k]) continue;
            double dist = need_sqrt ? std::sqrt(r2) : 0.0;
            double psi1, psi2;
            double V = eval_pair(model, dist, r2, ns[k], ne[k], psi1, psi2, false);
            Etot += V;
            double fx = -psi1 * rx, fy = -psi1 * ry, fz = -psi1 * rz;
            fp[3*i] += fx; fp[3*i+1] += fy; fp[3*i+2] += fz;
            fp[3*j] -= fx; fp[3*j+1] -= fy; fp[3*j+2] -= fz;
            if (need_stress) {
                s_xx += psi1 * rx * rx; s_yy += psi1 * ry * ry; s_zz += psi1 * rz * rz;
                s_yz += psi1 * ry * rz; s_zx += psi1 * rz * rx; s_xy += psi1 * rx * ry;
                double dsz = rz * iLz;
                double dsy = (ry - yz * dsz) * iLy;
                double dsx = (rx - xy * dsy - xz * dsz) * iLx;
                gLx += psi1 * rx * dsx;
                gLy += psi1 * ry * dsy;
                gLz += psi1 * rz * dsz;
                gyz += psi1 * ry * dsz;
                gxz += psi1 * rx * dsz;
                gxy += psi1 * rx * dsy;
            }
        }
        U = Etot;
        if (need_stress) {
            double iV = 1.0 / box.vol();
            stress[0] = s_xx * iV; stress[1] = s_yy * iV; stress[2] = s_zz * iV;
            stress[3] = s_yz * iV; stress[4] = s_zx * iV; stress[5] = s_xy * iV;
            dUdH[0] = gLx; dUdH[1] = gLy; dUdH[2] = gLz;
            dUdH[3] = gyz; dUdH[4] = gxz; dUdH[5] = gxy;
        }
        return Etot;
    }

    // Flat CSR adjacency for fast swap MC
    void build_adj_csr() {
        std::vector<int> deg(N, 0);
        int M = (int)nb_i.size();
        for (int k = 0; k < M; ++k) { deg[nb_i[k]]++; deg[nb_j[k]]++; }
        adj_off.assign(N + 1, 0);
        for (int i = 0; i < N; ++i) adj_off[i + 1] = adj_off[i] + deg[i];
        adj_idx.assign(adj_off[N], 0);
        std::vector<int> cur = adj_off;
        for (int k = 0; k < M; ++k) {
            int i = nb_i[k], j = nb_j[k];
            adj_idx[cur[i]++] = j;
            adj_idx[cur[j]++] = i;
        }
    }

    inline double particle_energy_with_sigma(int i, double sig_i) const {
        double E = 0.0;
        const double xi = r[3*i], yi = r[3*i+1], zi = r[3*i+2];
        const bool is_cub = box.cubic_flag;
        const bool need_sqrt = (model != 0);
        const double Lx = box.Lx, Ly = box.Ly, Lz = box.Lz;
        const double hLx = box.hLx, hLy = box.hLy, hLz = box.hLz;
        const int beg = adj_off[i], end = adj_off[i + 1];
        for (int t = beg; t < end; ++t) {
            int j = adj_idx[t];
            double rx = xi - r[3*j], ry = yi - r[3*j+1], rz = zi - r[3*j+2];
            if (is_cub) {
                if (rx > hLx) rx -= Lx; else if (rx < -hLx) rx += Lx;
                if (ry > hLy) ry -= Ly; else if (ry < -hLy) ry += Ly;
                if (rz > hLz) rz -= Lz; else if (rz < -hLz) rz += Lz;
            } else {
                box.min_image_r(rx, ry, rz);
            }
            double r2 = rx*rx + ry*ry + rz*rz;
            double sj = sigma[j];
            double sig = 0.5 * (sig_i + sj) * (1.0 - 0.2 * std::abs(sig_i - sj));
            double rc = IPL_XC * sig;
            if (r2 >= rc * rc) continue;
            double dist = need_sqrt ? std::sqrt(r2) : 0.0;
            double psi1, psi2;
            E += eval_pair(model, dist, r2, sig, 1.0, psi1, psi2, false);
        }
        return E;
    }

    int swap_mc_sweep(int n_attempts, double T, RNG& rng) {
        if (model == 3) return 0; // no swaps for KA-LJ
        double beta = 1.0 / T;
        int accepted = 0;
        for (int a = 0; a < n_attempts; ++a) {
            int i = (int)rng.randint(N);
            int j = (int)rng.randint(N);
            if (i == j) continue;
            double si = sigma[i], sj = sigma[j];
            if (std::abs(si - sj) < 1e-14) continue;
            double Eold = particle_energy_with_sigma(i, si) + particle_energy_with_sigma(j, sj);
            // Swap in place so pair (i,j) is evaluated with (sj,si) == (si,sj) in both Eold and Enew!
            sigma[i] = sj;
            sigma[j] = si;
            double Enew = particle_energy_with_sigma(i, sj) + particle_energy_with_sigma(j, si);
            double dE = Enew - Eold;
            if (dE <= 0.0 || rng.uniform() < std::exp(-beta * dE)) {
                accepted++;
            } else {
                sigma[i] = si;
                sigma[j] = sj;
            }
        }
        if (accepted > 0) update_pair_params_after_swap();
        return accepted;
    }

    void init_velocities(double T, RNG& rng) {
        double vx = 0, vy = 0, vz = 0;
        double s = std::sqrt(T);
        for (int i = 0; i < N; ++i) {
            v[3*i] = s * rng.normal(); vx += v[3*i];
            v[3*i+1] = s * rng.normal(); vy += v[3*i+1];
            v[3*i+2] = s * rng.normal(); vz += v[3*i+2];
        }
        vx /= N; vy /= N; vz /= N;
        double K = 0.0;
        for (int i = 0; i < N; ++i) {
            v[3*i] -= vx; v[3*i+1] -= vy; v[3*i+2] -= vz;
            K += v[3*i]*v[3*i] + v[3*i+1]*v[3*i+1] + v[3*i+2]*v[3*i+2];
        }
        K *= 0.5;
        double Kbar = 0.5 * 3 * (N - 1) * T;
        if (K > 0) {
            double sc = std::sqrt(Kbar / K);
            for (int i = 0; i < 3 * N; ++i) v[i] *= sc;
        }
    }

    void csvr_thermostat(double T, double dt, double tau_T, RNG& rng) {
        int Kf = 3 * (N - 1);
        double K = 0.0;
        for (int i = 0; i < 3 * N; ++i) K += v[i] * v[i];
        K *= 0.5;
        if (K < 1e-30) { init_velocities(T, rng); return; }
        double Kbar = 0.5 * Kf * T;
        double c = std::exp(-dt / tau_T);
        double R1 = rng.normal();
        double S = 2.0 * rng.gamma(0.5 * (Kf - 1));
        double fac = (Kbar / (Kf * K)) * (1.0 - c);
        double alpha2 = c + fac * (R1 * R1 + S) + 2.0 * std::sqrt(c * fac) * R1;
        double alpha = (alpha2 > 0.0) ? std::sqrt(alpha2) : 0.0;
        // Sign rule from Bussi et al. (2007)
        if (R1 + std::sqrt(c / std::max(fac, 1e-300)) < 0.0) alpha = -alpha;
        for (int i = 0; i < 3 * N; ++i) v[i] *= alpha;
    }

    void wrap_positions() {
        for (int i = 0; i < N; ++i) {
            double sx, sy, sz;
            box.r_to_s(r[3*i], r[3*i+1], r[3*i+2], sx, sy, sz);
            box.wrap_s(sx, sy, sz);
            box.s_to_r(sx, sy, sz, r[3*i], r[3*i+1], r[3*i+2]);
        }
    }

    void zero_com_velocity() {
        double vx = 0, vy = 0, vz = 0;
        for (int i = 0; i < N; ++i) { vx += v[3*i]; vy += v[3*i+1]; vz += v[3*i+2]; }
        vx /= N; vy /= N; vz /= N;
        for (int i = 0; i < N; ++i) { v[3*i] -= vx; v[3*i+1] -= vy; v[3*i+2] -= vz; }
    }

    // Run MD (optionally hybrid swap MC) for n_steps steps.
    // Note: during hybrid swap MC, we rebuild neighbor list before swap sweeps if needed.
    void run_md(int n_steps, double T, double dt, double tau_T, bool do_swap, RNG& rng,
                std::vector<double>* r_unwrapped = nullptr, std::vector<double>* r_prev = nullptr) {
        bool need_sw = (do_swap && model != 3);
        if (swap_mode_nlist != need_sw) { swap_mode_nlist = need_sw; rebuild_nlist(); }
        compute_forces(false, true);
        if (need_sw) build_adj_csr();
        int adj_reb = rebuild_count;
        int swap_every = 10;
        int n_swap = (3 * N) / 2;
        double hdt = 0.5 * dt;
        for (int step = 0; step < n_steps; ++step) {
            for (int i = 0; i < 3 * N; ++i) v[i] += hdt * f[i];
            for (int i = 0; i < 3 * N; ++i) r[i] += dt * v[i];
            if (r_unwrapped && r_prev) {
                for (int i = 0; i < 3 * N; ++i) (*r_unwrapped)[i] += dt * v[i];
            }
            if (need_rebuild()) rebuild_nlist();
            compute_forces(false, false);
            for (int i = 0; i < 3 * N; ++i) v[i] += hdt * f[i];
            csvr_thermostat(T, dt, tau_T, rng);
            if (do_swap && model != 3 && ((step + 1) % swap_every == 0)) {
                if (adj_reb != rebuild_count) { build_adj_csr(); adj_reb = rebuild_count; }
                int acc = swap_mc_sweep(n_swap, T, rng);
                if (acc > 0) compute_forces(false, false);
            }
            if ((step + 1) % 200 == 0) zero_com_velocity();
        }
        wrap_positions();
        rebuild_nlist();
    }

    // Soften random initial overlap before MD melt
    void push_apart(int n_steps = 80) {
        double max_step = 0.05;
        for (int it = 0; it < n_steps; ++it) {
            compute_forces(false, true);
            double maxf = 0.0;
            for (int i = 0; i < N; ++i) {
                double fi2 = f[3*i]*f[3*i] + f[3*i+1]*f[3*i+1] + f[3*i+2]*f[3*i+2];
                if (fi2 > maxf) maxf = fi2;
            }
            maxf = std::sqrt(maxf);
            if (maxf < 50.0) break;
            double sc = std::min(max_step / maxf, 1e-3);
            for (int i = 0; i < 3 * N; ++i) {
                double dr = f[i] * sc;
                if (dr > max_step) dr = max_step;
                if (dr < -max_step) dr = -max_step;
                r[i] += dr;
            }
        }
        wrap_positions();
        rebuild_nlist();
    }

    // Measure self-intermediate scattering function Fs(q, t) from unwrapped trajectory
    double run_fs_measurement(int n_blocks, int steps_per_block, double T, double dt, double tau_T,
                              bool do_swap, double q, RNG& rng, double* fs_out) {
        std::vector<double> r_unw = r;
        std::vector<double> r_dummy = r;
        std::vector<double> r0 = r;
        // 12 isotropic wavevector directions on sphere of radius q
        static const double dirs[12][3] = {
            {1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1},
            {0.577350269,0.577350269,0.577350269},{0.577350269,0.577350269,-0.577350269},
            {0.577350269,-0.577350269,0.577350269},{-0.577350269,0.577350269,0.577350269},
            {0.707106781,0.707106781,0},{0.707106781,0,0.707106781}
        };
        double t_alpha = -1.0;
        double prev_fs = 1.0, prev_t = 0.0;
        for (int b = 0; b < n_blocks; ++b) {
            run_md(steps_per_block, T, dt, tau_T, do_swap, rng, &r_unw, &r_dummy);
            double sum = 0.0;
            for (int i = 0; i < N; ++i) {
                double dx = r_unw[3*i] - r0[3*i];
                double dy = r_unw[3*i+1] - r0[3*i+1];
                double dz = r_unw[3*i+2] - r0[3*i+2];
                for (int d = 0; d < 12; ++d) {
                    sum += std::cos(q * (dirs[d][0]*dx + dirs[d][1]*dy + dirs[d][2]*dz));
                }
            }
            double fs = sum / (12.0 * N);
            fs_out[b] = fs;
            double cur_t = (b + 1) * steps_per_block * dt;
            double target = std::exp(-1.0);
            if (t_alpha < 0.0 && fs <= target && prev_fs > target) {
                double frac = (prev_fs - target) / (prev_fs - fs);
                t_alpha = prev_t + frac * (cur_t - prev_t);
            }
            prev_fs = fs; prev_t = cur_t;
        }
        return t_alpha;
    }

    // L-BFGS minimizer for fixed-box (minimize_box = false) or joint shear/all-stress relaxation.
    // relax_mode:
    //   0 = fixed box
    //   1 = fixed volume V, relax all 5 traceless shear stresses
    //   2 = free volume & shape, relax all 6 stress components to p = target_p (e.g. 0 for KA-LJ)
    //   3 = simple shear only (relax xy, xz, yz at fixed cubic lengths)
    //   4 = pure shear only (relax Lx, Ly at fixed V and zero tilts)
    // Returns number of iterations; fnorm_out = ||F||_2, sdev_out = max traceless stress component (or max |stress - (-target_p I)|).
    int minimize_lbfgs(double f_tol, double s_tol, int max_iter, int relax_mode, double target_p,
                       double& fnorm_out, double& sdev_out, int m_hist = 12) {
        int ndof_r = 3 * N;
        int ndof_b = (relax_mode == 0) ? 0 : (relax_mode == 1 ? 5 : (relax_mode == 2 ? 6 : (relax_mode == 3 ? 3 : 2)));
        int ndof = ndof_r + ndof_b;
        if (swap_mode_nlist) { swap_mode_nlist = false; rebuild_nlist(); }
        double V0 = box.vol();
        double box_scale = std::sqrt(std::max(1.0, V0 * 3.0)); // balances box Hessian ~ V*G to ~1

        // Box parameterization around current state:
        // mode 1 (fixed V, 5 DOFs): [u=log(Lx/Lx0), v=log(Ly/Ly0), yz, xz, xy], Lz = V0/(Lx*Ly)
        // mode 2 (free V, 6 DOFs):  [u=log(Lx/Lx0), v=log(Ly/Ly0), w=log(Lz/Lz0), yz, xz, xy]
        // mode 3 (simple, 3 DOFs):  [yz, xz, xy]
        // mode 4 (pure, 2 DOFs):    [u=log(Lx/Lx0), v=log(Ly/Ly0)], Lz = V0/(Lx*Ly)
        double Lx0 = box.Lx, Ly0 = box.Ly, Lz0 = box.Lz;
        std::vector<double> s_coords(3 * N);
        for (int i = 0; i < N; ++i) {
            box.r_to_s(r[3*i], r[3*i+1], r[3*i+2], s_coords[3*i], s_coords[3*i+1], s_coords[3*i+2]);
        }

        auto pack_and_eval = [&](const std::vector<double>& x, std::vector<double>& g,
                                 double& fnorm, double& sdev) -> double {
            // Update box & Cartesian positions if box DOFs present
            if (relax_mode != 0) {
                double u = 0, v = 0, w = 0, nyz = box.yz, nxz = box.xz, nxy = box.xy;
                if (relax_mode == 1) {
                    u = x[ndof_r + 0] / box_scale; v = x[ndof_r + 1] / box_scale;
                    nyz = x[ndof_r + 2] / box_scale * Lz0;
                    nxz = x[ndof_r + 3] / box_scale * Lz0;
                    nxy = x[ndof_r + 4] / box_scale * Ly0;
                    box.Lx = Lx0 * std::exp(u); box.Ly = Ly0 * std::exp(v);
                    box.Lz = V0 / (box.Lx * box.Ly);
                } else if (relax_mode == 2) {
                    u = x[ndof_r + 0] / box_scale; v = x[ndof_r + 1] / box_scale; w = x[ndof_r + 2] / box_scale;
                    nyz = x[ndof_r + 3] / box_scale * Lz0;
                    nxz = x[ndof_r + 4] / box_scale * Lz0;
                    nxy = x[ndof_r + 5] / box_scale * Ly0;
                    box.Lx = Lx0 * std::exp(u); box.Ly = Ly0 * std::exp(v); box.Lz = Lz0 * std::exp(w);
                } else if (relax_mode == 3) {
                    nyz = x[ndof_r + 0] / box_scale * Lz0;
                    nxz = x[ndof_r + 1] / box_scale * Lz0;
                    nxy = x[ndof_r + 2] / box_scale * Ly0;
                } else if (relax_mode == 4) {
                    u = x[ndof_r + 0] / box_scale; v = x[ndof_r + 1] / box_scale;
                    box.Lx = Lx0 * std::exp(u); box.Ly = Ly0 * std::exp(v);
                    box.Lz = V0 / (box.Lx * box.Ly);
                }
                box.yz = nyz; box.xz = nxz; box.xy = nxy;
                for (int i = 0; i < N; ++i) {
                    double si = x[3*i] / Lx0, sj = x[3*i+1] / Ly0, sk = x[3*i+2] / Lz0;
                    box.s_to_r(si, sj, sk, r[3*i], r[3*i+1], r[3*i+2]);
                }
            } else {
                for (int i = 0; i < ndof_r; ++i) r[i] = x[i];
            }

            double E = compute_forces(relax_mode != 0, true);
            if (relax_mode == 2) E += target_p * box.vol();

            double fn2 = 0.0;
            if (relax_mode == 0) {
                for (int i = 0; i < ndof_r; ++i) { g[i] = -f[i]; fn2 += f[i] * f[i]; }
            } else {
                // dU / ds_i = H^T (-f_i), scaled by (1/L0) since x = L0 * s
                for (int i = 0; i < N; ++i) {
                    double fx = -f[3*i], fy = -f[3*i+1], fz = -f[3*i+2];
                    fn2 += fx*fx + fy*fy + fz*fz;
                    g[3*i]   = (box.Lx * fx) / Lx0;
                    g[3*i+1] = (box.xy * fx + box.Ly * fy) / Ly0;
                    g[3*i+2] = (box.xz * fx + box.yz * fy + box.Lz * fz) / Lz0;
                }
            }
            fnorm = std::sqrt(fn2);

            sdev = 0.0;
            if (relax_mode != 0) {
                double p = -(stress[0] + stress[1] + stress[2]) / 3.0;
                if (relax_mode == 1) {
                    // Fixed V: dLz/du = -Lz, dLz/dv = -Lz
                    g[ndof_r + 0] = (dUdH[0] * box.Lx - dUdH[2] * box.Lz) / box_scale;
                    g[ndof_r + 1] = (dUdH[1] * box.Ly - dUdH[2] * box.Lz) / box_scale;
                    g[ndof_r + 2] = dUdH[3] * Lz0 / box_scale;
                    g[ndof_r + 3] = dUdH[4] * Lz0 / box_scale;
                    g[ndof_r + 4] = dUdH[5] * Ly0 / box_scale;
                    sdev = std::max({std::abs(stress[0] + p), std::abs(stress[1] + p), std::abs(stress[2] + p),
                                     std::abs(stress[3]), std::abs(stress[4]), std::abs(stress[5])});
                } else if (relax_mode == 2) {
                    double pV = target_p * box.vol();
                    g[ndof_r + 0] = (dUdH[0] * box.Lx + pV) / box_scale;
                    g[ndof_r + 1] = (dUdH[1] * box.Ly + pV) / box_scale;
                    g[ndof_r + 2] = (dUdH[2] * box.Lz + pV) / box_scale;
                    g[ndof_r + 3] = dUdH[3] * Lz0 / box_scale;
                    g[ndof_r + 4] = dUdH[4] * Lz0 / box_scale;
                    g[ndof_r + 5] = dUdH[5] * Ly0 / box_scale;
                    sdev = std::max({std::abs(stress[0] + target_p), std::abs(stress[1] + target_p),
                                     std::abs(stress[2] + target_p), std::abs(stress[3]),
                                     std::abs(stress[4]), std::abs(stress[5])});
                } else if (relax_mode == 3) {
                    g[ndof_r + 0] = dUdH[3] * Lz0 / box_scale;
                    g[ndof_r + 1] = dUdH[4] * Lz0 / box_scale;
                    g[ndof_r + 2] = dUdH[5] * Ly0 / box_scale;
                    sdev = std::max({std::abs(stress[3]), std::abs(stress[4]), std::abs(stress[5])});
                } else if (relax_mode == 4) {
                    g[ndof_r + 0] = (dUdH[0] * box.Lx - dUdH[2] * box.Lz) / box_scale;
                    g[ndof_r + 1] = (dUdH[1] * box.Ly - dUdH[2] * box.Lz) / box_scale;
                    sdev = std::max({std::abs(stress[0] + p), std::abs(stress[1] + p), std::abs(stress[2] + p)});
                }
            }
            return E;
        };

        std::vector<double> x(ndof, 0.0), g(ndof, 0.0), x_new(ndof, 0.0), g_new(ndof, 0.0), d(ndof, 0.0);
        auto init_x_from_state = [&]() {
            if (relax_mode == 0) {
                for (int i = 0; i < ndof_r; ++i) x[i] = r[i];
            } else {
                Lx0 = box.Lx; Ly0 = box.Ly; Lz0 = box.Lz;
                for (int i = 0; i < N; ++i) {
                    double a, b, c;
                    box.r_to_s(r[3*i], r[3*i+1], r[3*i+2], a, b, c);
                    x[3*i] = a * Lx0; x[3*i+1] = b * Ly0; x[3*i+2] = c * Lz0;
                }
                if (relax_mode == 1) {
                    x[ndof_r+0] = 0; x[ndof_r+1] = 0;
                    x[ndof_r+2] = box.yz * box_scale / Lz0;
                    x[ndof_r+3] = box.xz * box_scale / Lz0;
                    x[ndof_r+4] = box.xy * box_scale / Ly0;
                } else if (relax_mode == 2) {
                    x[ndof_r+0] = 0; x[ndof_r+1] = 0; x[ndof_r+2] = 0;
                    x[ndof_r+3] = box.yz * box_scale / Lz0;
                    x[ndof_r+4] = box.xz * box_scale / Lz0;
                    x[ndof_r+5] = box.xy * box_scale / Ly0;
                } else if (relax_mode == 3) {
                    x[ndof_r+0] = box.yz * box_scale / Lz0;
                    x[ndof_r+1] = box.xz * box_scale / Lz0;
                    x[ndof_r+2] = box.xy * box_scale / Ly0;
                } else if (relax_mode == 4) {
                    x[ndof_r+0] = 0; x[ndof_r+1] = 0;
                }
            }
        };

        init_x_from_state();
        double fnorm = 0.0, sdev = 0.0;
        double E = pack_and_eval(x, g, fnorm, sdev);

        std::vector<std::vector<double>> s_hist(m_hist, std::vector<double>(ndof, 0.0));
        std::vector<std::vector<double>> y_hist(m_hist, std::vector<double>(ndof, 0.0));
        std::vector<double> rho_hist(m_hist, 0.0), alpha_h(m_hist, 0.0), q_vec(ndof, 0.0);
        int h_start = 0, h_count = 0;
        int iter = 0;
        int n_restart = 0;
        int flat_iters = 0;
        double min_fn_seen = fnorm;

        for (iter = 0; iter < max_iter; ++iter) {
            if (fnorm < f_tol && (relax_mode == 0 || sdev < s_tol)) break;
            // Re-reference box if tilts grew large (mode 1/2/3)
            if (relax_mode != 0 && iter % 200 == 0 && iter > 0) {
                double max_tilt = std::max({std::abs(box.xy / box.Lx), std::abs(box.xz / box.Lx), std::abs(box.yz / box.Ly)});
                if (max_tilt > 0.45) {
                    std::vector<double> sx(N), sy(N), sz(N);
                    for (int i = 0; i < N; ++i) {
                        box.r_to_s(r[3*i], r[3*i+1], r[3*i+2], sx[i], sy[i], sz[i]);
                        box.wrap_s(sx[i], sy[i], sz[i]);
                    }
                    box.reduce_tilt(sx, sy, sz);
                    for (int i = 0; i < N; ++i) box.s_to_r(sx[i], sy[i], sz[i], r[3*i], r[3*i+1], r[3*i+2]);
                    rebuild_nlist();
                    init_x_from_state();
                    E = pack_and_eval(x, g, fnorm, sdev);
                    h_count = 0; h_start = 0;
                }
            }

            // Two-loop L-BFGS recursion
            for (int i = 0; i < ndof; ++i) q_vec[i] = g[i];
            for (int k = h_count - 1; k >= 0; --k) {
                int idx = (h_start + k) % m_hist;
                double dot = 0.0;
                for (int i = 0; i < ndof; ++i) dot += s_hist[idx][i] * q_vec[i];
                double ak = rho_hist[idx] * dot;
                alpha_h[k] = ak;
                for (int i = 0; i < ndof; ++i) q_vec[i] -= ak * y_hist[idx][i];
            }
            double gamma = 0.01;
            if (h_count > 0) {
                int last = (h_start + h_count - 1) % m_hist;
                double sy = 0.0, yy = 0.0;
                for (int i = 0; i < ndof; ++i) {
                    sy += s_hist[last][i] * y_hist[last][i];
                    yy += y_hist[last][i] * y_hist[last][i];
                }
                if (yy > 1e-30 && sy > 0.0) gamma = sy / yy;
            }
            for (int i = 0; i < ndof; ++i) d[i] = gamma * q_vec[i];
            for (int k = 0; k < h_count; ++k) {
                int idx = (h_start + k) % m_hist;
                double dot = 0.0;
                for (int i = 0; i < ndof; ++i) dot += y_hist[idx][i] * d[i];
                double bk = rho_hist[idx] * dot;
                double diff = alpha_h[k] - bk;
                for (int i = 0; i < ndof; ++i) d[i] += s_hist[idx][i] * diff;
            }
            // Descent direction is -d
            double dg = 0.0, dmax = 0.0;
            for (int i = 0; i < ndof; ++i) {
                d[i] = -d[i];
                dg += d[i] * g[i];
                double ad = std::abs(d[i]);
                if (ad > dmax) dmax = ad;
            }
            if (dg >= 0.0 || !std::isfinite(dg)) {
                // Restart with steepest descent
                h_count = 0; h_start = 0; n_restart++;
                double gmax = 0.0;
                dg = 0.0;
                for (int i = 0; i < ndof; ++i) {
                    d[i] = -g[i]; dg -= g[i] * g[i];
                    double ag = std::abs(g[i]); if (ag > gmax) gmax = ag;
                }
                double sc = (gmax > 1.0) ? (0.05 / gmax) : 0.05;
                for (int i = 0; i < ndof; ++i) d[i] *= sc;
                dg *= sc;
                dmax = 0.05;
            }
            // Clamp huge steps
            if (dmax > 0.15) {
                double sc = 0.15 / dmax;
                for (int i = 0; i < ndof; ++i) d[i] *= sc;
                dg *= sc;
            }

            double best_fn = fnorm;
            int stall_cnt = 0;
            // Backtracking line search: Armijo + float-precision-aware gradient descent check
            double step = 1.0;
            double E_new = E, fnorm_new = fnorm, sdev_new = sdev;
            bool ok = false;
            double E_tol_fp = 1e-12 * (1.0 + std::abs(E));
            for (int ls = 0; ls < 18; ++ls) {
                for (int i = 0; i < ndof; ++i) x_new[i] = x[i] + step * d[i];
                E_new = pack_and_eval(x_new, g_new, fnorm_new, sdev_new);
                if (std::isfinite(E_new) && E_new <= E + 1e-4 * step * dg) { ok = true; break; }
                if (std::isfinite(E_new) && E_new <= E + E_tol_fp &&
                    (fnorm_new < 0.99 * fnorm || (relax_mode != 0 && sdev_new < 0.98 * sdev))) { ok = true; break; }
                step *= 0.5;
            }
            if (fnorm_new > 0.999 * best_fn && fnorm < 1e-10) { stall_cnt++; }
            else { stall_cnt = 0; }
            (void)stall_cnt;
            if (!ok) {
                // Restore x and restart; if already at float floor (< 1e-10), exit cleanly
                E = pack_and_eval(x, g, fnorm, sdev);
                if (h_count == 0) {
                    n_restart++;
                    if (n_restart > 3 || (fnorm < 5e-11 && (relax_mode == 0 || sdev < 1e-9))) break;
                }
                h_count = 0; h_start = 0;
                continue;
            }
            n_restart = 0;
            // Store (s, y) pair
            double sy = 0.0;
            int idx = (h_start + h_count) % m_hist;
            if (h_count == m_hist) { idx = h_start; h_start = (h_start + 1) % m_hist; }
            else h_count++;
            for (int i = 0; i < ndof; ++i) {
                double si = x_new[i] - x[i];
                double yi = g_new[i] - g[i];
                s_hist[idx][i] = si; y_hist[idx][i] = yi;
                sy += si * yi;
            }
            if (sy > 1e-30) rho_hist[idx] = 1.0 / sy;
            else {
                if (h_count > 0) h_count--;
            }
            x.swap(x_new); g.swap(g_new);
            E = E_new; fnorm = fnorm_new; sdev = sdev_new;
            if (fnorm < 0.95 * min_fn_seen) { min_fn_seen = fnorm; flat_iters = 0; }
            else if (fnorm < 5e-11 && (relax_mode == 0 || sdev < 1e-9)) {
                flat_iters++;
                if (flat_iters > 25) break;
            }
        }
        // Final wrap & exact evaluation
        wrap_positions();
        rebuild_nlist();
        compute_forces(true, false);
        double fn2 = 0.0;
        for (int i = 0; i < 3 * N; ++i) fn2 += f[i] * f[i];
        fnorm_out = std::sqrt(fn2);
        double p = -(stress[0] + stress[1] + stress[2]) / 3.0;
        if (relax_mode == 1) {
            sdev_out = std::max({std::abs(stress[0]+p), std::abs(stress[1]+p), std::abs(stress[2]+p),
                                 std::abs(stress[3]), std::abs(stress[4]), std::abs(stress[5])});
        } else if (relax_mode == 2) {
            sdev_out = std::max({std::abs(stress[0]+target_p), std::abs(stress[1]+target_p),
                                 std::abs(stress[2]+target_p), std::abs(stress[3]),
                                 std::abs(stress[4]), std::abs(stress[5])});
        } else {
            sdev_out = std::max({std::abs(stress[0]+p), std::abs(stress[1]+p), std::abs(stress[2]+p),
                                 std::abs(stress[3]), std::abs(stress[4]), std::abs(stress[5])});
        }
        return iter;
    }

    // Build sparse upper-triangular (or full) Hessian H_rr in COO format, plus H_rs (3N x 6) and H_ss (6 x 6).
    // H_ss_lin: linear deformation gradient R_ij = (I + sum_a s_a E_a) r_ij + u_ij
    //           d^2 V / (ds_a ds_b) = psi2 q_a q_b + psi1 (w_a . w_b)   [Dagois-Bohy/Chakraborty Extended Hessian]
    // H_ss_bor: Born/finite-strain part ONLY: sum psi2 q_a q_b  (with volume-preserving correction = H_ss_lin - p*V*delta for shears!)
    // Returns number of COO entries in H_rr (full symmetric, or upper triangle if upper_only).
    void assemble_extended_hessian(std::vector<int>& rows, std::vector<int>& cols, std::vector<double>& vals,
                                   double* H_rs, double* H_ss_lin, double* H_ss_born, double* stress_out) {
        compute_forces(true, true);
        for (int a = 0; a < 6; ++a) stress_out[a] = stress[a];
        std::fill(H_rs, H_rs + 18 * N, 0.0);
        std::fill(H_ss_lin, H_ss_lin + 36, 0.0);
        std::fill(H_ss_born, H_ss_born + 36, 0.0);

        // Accumulate diagonal 3x3 blocks per particle
        std::vector<double> diag(9 * N, 0.0);
        rows.clear(); cols.clear(); vals.clear();
        int M = (int)nb_i.size();
        rows.reserve(M * 18 + N * 9);
        cols.reserve(M * 18 + N * 9);
        vals.reserve(M * 18 + N * 9);

        for (int k = 0; k < M; ++k) {
            int i = nb_i[k], j = nb_j[k];
            double rx = r[3*i] - r[3*j];
            double ry = r[3*i+1] - r[3*j+1];
            double rz = r[3*i+2] - r[3*j+2];
            box.min_image_r(rx, ry, rz);
            double r2 = rx*rx + ry*ry + rz*rz;
            double rc = nb_rc[k];
            if (r2 >= rc * rc) continue;
            double dist = std::sqrt(r2);
            double psi1, psi2;
            eval_pair(model, dist, r2, nb_sig[k], nb_eps[k], psi1, psi2, true);
            if (psi1 == 0.0 && psi2 == 0.0) continue;

            double rv[3] = {rx, ry, rz};
            double K[3][3];
            for (int m = 0; m < 3; ++m)
                for (int n = 0; n < 3; ++n)
                    K[m][n] = psi2 * rv[m] * rv[n] + (m == n ? psi1 : 0.0);

            for (int m = 0; m < 3; ++m) {
                for (int n = 0; n < 3; ++n) {
                    diag[9*i + 3*m + n] += K[m][n];
                    diag[9*j + 3*m + n] += K[m][n];
                    // Off-diagonal block (i, j) = -K, (j, i) = -K^T (symmetric)
                    rows.push_back(3*i + m); cols.push_back(3*j + n); vals.push_back(-K[m][n]);
                    rows.push_back(3*j + n); cols.push_back(3*i + m); vals.push_back(-K[m][n]);
                }
            }

            // Strain cross-terms & Born terms
            double w[6][3], q[6];
            for (int a = 0; a < 6; ++a) {
                strain_action(a, rx, ry, rz, w[a][0], w[a][1], w[a][2], q[a]);
                for (int m = 0; m < 3; ++m) {
                    double h = psi2 * q[a] * rv[m] + psi1 * w[a][m];
                    H_rs[(3*i + m) * 6 + a] += h;
                    H_rs[(3*j + m) * 6 + a] -= h;
                }
            }
            for (int a = 0; a < 6; ++a) {
                for (int b = 0; b < 6; ++b) {
                    double hb = psi2 * q[a] * q[b];
                    double ww = w[a][0]*w[b][0] + w[a][1]*w[b][1] + w[a][2]*w[b][2];
                    H_ss_born[6*a + b] += hb;
                    H_ss_lin[6*a + b] += hb + psi1 * ww;
                }
            }
        }
        for (int i = 0; i < N; ++i) {
            for (int m = 0; m < 3; ++m) {
                for (int n = 0; n < 3; ++n) {
                    rows.push_back(3*i + m);
                    cols.push_back(3*i + n);
                    vals.push_back(diag[9*i + 3*m + n]);
                }
            }
        }
    }

    // AQS True/Fictitious branch test for simple (mode 3), pure (mode 4), or all-5 (mode 1) shear.
    // Returns MSD between initial fixed-box minimum and state returned by forward-to-zero-stress + reverse AQS.
    // Also records forward energy drop flag (max |drop|) and number of forward/reverse steps.
    double classify_branch_aqs(int shear_mode, double d_gamma, double f_tol, double s_tol,
                               double& max_step_drop, int& n_fwd, int& n_rev, double& msd_no_rev_check) {
        std::vector<double> r0 = r;
        Box H0 = box;
        auto box_to_arr = [](const Box& b, double a[6]) {
            a[0]=b.Lx; a[1]=b.Ly; a[2]=b.Lz; a[3]=b.yz; a[4]=b.xz; a[5]=b.xy;
        };
        auto apply_affine = [&](const Box& Hold, const Box& Hnew) {
            for (int i = 0; i < N; ++i) {
                double sx, sy, sz;
                Hold.r_to_s(r[3*i], r[3*i+1], r[3*i+2], sx, sy, sz);
                Hnew.s_to_r(sx, sy, sz, r[3*i], r[3*i+1], r[3*i+2]);
            }
            box = Hnew;
        };
        auto stress_vec = [&](double sv[5]) {
            double p = -(stress[0] + stress[1] + stress[2]) / 3.0;
            // Orthonormal basis components Tr(sigma E_a) for a=1..5
            sv[0] = (stress[0] - stress[1]) / std::sqrt(2.0);
            sv[1] = (stress[0] + stress[1] - 2.0 * stress[2]) / std::sqrt(6.0);
            sv[2] = std::sqrt(2.0) * stress[3];
            sv[3] = std::sqrt(2.0) * stress[4];
            sv[4] = std::sqrt(2.0) * stress[5];
            (void)p;
        };
        double V0 = H0.vol();
        compute_forces(true, true);
        double fn_dum = 0.0, sd_dum = 0.0;
        max_step_drop = 0.0;
        n_fwd = 0; n_rev = 0;

        // Forward AQS: take small steps proportional to negative shear stress residual
        // Use conservative over-estimate G_est so step never overshoots and oscillates!
        double G_est = (model == 3) ? 30.0 : 8.0;
        double prev_U = U;
        for (int step = 0; step < 250; ++step) {
            double sv[5]; stress_vec(sv);
            double norm = 0.0;
            if (shear_mode == 3) norm = std::sqrt(sv[2]*sv[2] + sv[3]*sv[3] + sv[4]*sv[4]);
            else if (shear_mode == 4) norm = std::sqrt(sv[0]*sv[0] + sv[1]*sv[1]);
            else norm = std::sqrt(sv[0]*sv[0] + sv[1]*sv[1] + sv[2]*sv[2] + sv[3]*sv[3] + sv[4]*sv[4]);
            if (norm < s_tol) break;
            double sn = std::min(d_gamma, 0.85 * norm / G_est);
            if (sn < 1e-11) break;
            double ds[5] = {0,0,0,0,0};
            if (shear_mode == 3 || shear_mode == 1) {
                ds[2] = -sv[2] / norm * sn; ds[3] = -sv[3] / norm * sn; ds[4] = -sv[4] / norm * sn;
            }
            if (shear_mode == 4 || shear_mode == 1) {
                ds[0] = -sv[0] / norm * sn; ds[1] = -sv[1] / norm * sn;
            }
            // Apply incremental symmetric strain (I + sum ds_a E_a) to upper-tri box via exact param update
            Box Hold = box, Hnew = box;
            double e_xx = ds[0]/std::sqrt(2.0) + ds[1]/std::sqrt(6.0);
            double e_yy = -ds[0]/std::sqrt(2.0) + ds[1]/std::sqrt(6.0);
            double g_yz = std::sqrt(2.0) * ds[2];
            double g_xz = std::sqrt(2.0) * ds[3];
            double g_xy = std::sqrt(2.0) * ds[4];
            if (shear_mode == 4 || shear_mode == 1) {
                Hnew.Lx = Hold.Lx * std::exp(e_xx);
                Hnew.Ly = Hold.Ly * std::exp(e_yy);
                Hnew.Lz = V0 / (Hnew.Lx * Hnew.Ly);
            }
            if (shear_mode == 3 || shear_mode == 1) {
                Hnew.yz = Hold.yz + g_yz * Hold.Lz;
                Hnew.xz = Hold.xz + g_xz * Hold.Lz;
                Hnew.xy = Hold.xy + g_xy * Hold.Ly;
            }
            apply_affine(Hold, Hnew);
            minimize_lbfgs(f_tol, s_tol, 400, 0, 0.0, fn_dum, sd_dum);
            compute_forces(true, true);
            // Expected elastic energy change ~ V * sum(sv_a * ds_a)
            double dE_exp = V0 * (sv[0]*ds[0] + sv[1]*ds[1] + sv[2]*ds[2] + sv[3]*ds[3] + sv[4]*ds[4]);
            double drop = (prev_U + dE_exp) - U;
            if (drop > max_step_drop) max_step_drop = drop;
            prev_U = U;
            n_fwd++;
        }
        // Check forward convergence stress
        double sv_end[5]; stress_vec(sv_end);
        msd_no_rev_check = 0.0;
        if (shear_mode == 3) msd_no_rev_check = std::sqrt(sv_end[2]*sv_end[2]+sv_end[3]*sv_end[3]+sv_end[4]*sv_end[4]);
        else if (shear_mode == 4) msd_no_rev_check = std::sqrt(sv_end[0]*sv_end[0]+sv_end[1]*sv_end[1]);
        else msd_no_rev_check = std::sqrt(sv_end[0]*sv_end[0]+sv_end[1]*sv_end[1]+sv_end[2]*sv_end[2]+sv_end[3]*sv_end[3]+sv_end[4]*sv_end[4]);

        // Reverse AQS linearly from current box back to H0
        double a_cur[6], a_0[6];
        box_to_arr(box, a_cur); box_to_arr(H0, a_0);
        double max_rel = 0.0;
        for (int k = 0; k < 6; ++k) {
            double refL = (k < 3) ? a_0[k] : a_0[2];
            max_rel = std::max(max_rel, std::abs(a_cur[k] - a_0[k]) / refL);
        }
        n_rev = std::max(1, (int)std::ceil(max_rel / d_gamma));
        for (int s = 1; s <= n_rev; ++s) {
            double t = double(s) / double(n_rev);
            Box Hold = box, Hnew = H0;
            Hnew.Lx = a_cur[0] * (1.0 - t) + a_0[0] * t;
            Hnew.Ly = a_cur[1] * (1.0 - t) + a_0[1] * t;
            Hnew.Lz = V0 / (Hnew.Lx * Hnew.Ly);
            if (shear_mode == 3) { Hnew.Lx = H0.Lx; Hnew.Ly = H0.Ly; Hnew.Lz = H0.Lz; }
            Hnew.yz = a_cur[3] * (1.0 - t) + a_0[3] * t;
            Hnew.xz = a_cur[4] * (1.0 - t) + a_0[4] * t;
            Hnew.xy = a_cur[5] * (1.0 - t) + a_0[5] * t;
            apply_affine(Hold, Hnew);
            minimize_lbfgs(f_tol, s_tol, 400, 0, 0.0, fn_dum, sd_dum);
        }
        // Compute COM-removed minimum-image MSD between r and r0
        double mx = 0, my = 0, mz = 0;
        std::vector<double> dx(N), dy(N), dz(N);
        for (int i = 0; i < N; ++i) {
            dx[i] = r[3*i] - r0[3*i]; dy[i] = r[3*i+1] - r0[3*i+1]; dz[i] = r[3*i+2] - r0[3*i+2];
            H0.min_image_r(dx[i], dy[i], dz[i]);
            mx += dx[i]; my += dy[i]; mz += dz[i];
        }
        mx /= N; my /= N; mz /= N;
        double msd = 0.0;
        for (int i = 0; i < N; ++i) {
            double ex = dx[i] - mx, ey = dy[i] - my, ez = dz[i] - mz;
            msd += ex*ex + ey*ey + ez*ez;
        }
        return msd / N;
    }

    // Measure g(x) where x = r_ij / r_c_ij in n_bins bins on [0, 2.0]
    void accumulate_gr(std::vector<double>& hist, int n_bins, double xmax) const {
        double dx = xmax / n_bins;
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                double rx = r[3*i] - r[3*j], ry = r[3*i+1] - r[3*j+1], rz = r[3*i+2] - r[3*j+2];
                box.min_image_r(rx, ry, rz);
                double d = std::sqrt(rx*rx + ry*ry + rz*rz);
                double sig, eps, rc;
                pair_params(i, j, sig, eps, rc);
                double x = d / rc;
                if (x < xmax) {
                    int b = (int)(x / dx);
                    if (b >= 0 && b < n_bins) {
                        double shell_vol = (4.0 / 3.0) * PI * (std::pow((b+1)*dx*rc, 3) - std::pow(b*dx*rc, 3));
                        hist[b] += 2.0 / (N * (N / box.vol()) * shell_vol);
                    }
                }
            }
        }
    }
};

// ------------------ C ABI for Python ctypes ------------------
extern "C" {

void* qlm_create(int N, int model, double rho, uint64_t seed) {
    System* s = new System();
    s->init_particles(N, model, rho, seed);
    s->push_apart(120);
    return (void*)s;
}

void qlm_destroy(void* ptr) {
    delete (System*)ptr;
}

void* qlm_clone(void* ptr) {
    System* s = (System*)ptr;
    return (void*)(new System(*s));
}

void qlm_set_state(void* ptr, const double* r_in, const double* box6, const double* sigma_in, const int* type_in) {
    System* s = (System*)ptr;
    int N = s->N;
    std::memcpy(s->r.data(), r_in, 3 * N * sizeof(double));
    s->box.Lx = box6[0]; s->box.Ly = box6[1]; s->box.Lz = box6[2];
    s->box.yz = box6[3]; s->box.xz = box6[4]; s->box.xy = box6[5];
    if (sigma_in) std::memcpy(s->sigma.data(), sigma_in, N * sizeof(double));
    if (type_in) std::memcpy(s->type.data(), type_in, N * sizeof(int));
    s->rebuild_nlist();
    s->compute_forces(true, false);
}

void qlm_get_state(void* ptr, double* r_out, double* box6, double* sigma_out, int* type_out) {
    System* s = (System*)ptr;
    int N = s->N;
    if (r_out) std::memcpy(r_out, s->r.data(), 3 * N * sizeof(double));
    if (box6) {
        box6[0] = s->box.Lx; box6[1] = s->box.Ly; box6[2] = s->box.Lz;
        box6[3] = s->box.yz; box6[4] = s->box.xz; box6[5] = s->box.xy;
    }
    if (sigma_out) std::memcpy(sigma_out, s->sigma.data(), N * sizeof(double));
    if (type_out) std::memcpy(type_out, s->type.data(), N * sizeof(int));
}

void qlm_init_velocities(void* ptr, double T, uint64_t seed) {
    RNG rng(seed);
    ((System*)ptr)->init_velocities(T, rng);
}

void qlm_run_md(void* ptr, int n_steps, double T, double dt, double tau_T, int do_swap, uint64_t seed) {
    RNG rng(seed);
    ((System*)ptr)->run_md(n_steps, T, dt, tau_T, do_swap != 0, rng);
}

double qlm_measure_fs(void* ptr, int n_blocks, int steps_per_block, double T, double dt,
                      double tau_T, int do_swap, double q, uint64_t seed, double* fs_out) {
    RNG rng(seed);
    return ((System*)ptr)->run_fs_measurement(n_blocks, steps_per_block, T, dt, tau_T, do_swap != 0, q, rng, fs_out);
}

double qlm_eval_forces(void* ptr, double* f_out, double* stress_out) {
    System* s = (System*)ptr;
    double E = s->compute_forces(stress_out != nullptr, true);
    if (f_out) std::memcpy(f_out, s->f.data(), 3 * s->N * sizeof(double));
    if (stress_out) std::memcpy(stress_out, s->stress, 6 * sizeof(double));
    return E;
}

int qlm_minimize(void* ptr, double f_tol, double s_tol, int max_iter, int relax_mode, double target_p,
                 double* E_out, double* fnorm_out, double* sdev_out, double* stress_out) {
    System* s = (System*)ptr;
    int it = s->minimize_lbfgs(f_tol, s_tol, max_iter, relax_mode, target_p, *fnorm_out, *sdev_out);
    if (E_out) *E_out = s->U;
    if (stress_out) std::memcpy(stress_out, s->stress, 6 * sizeof(double));
    return it;
}

double qlm_volume(void* ptr) {
    return ((System*)ptr)->box.vol();
}

int qlm_hessian_nnz(void* ptr, int* out_nnz) {
    // Assemble into temporary cache and return nnz; caller uses qlm_get_hessian_data or direct wrapper
    System* s = (System*)ptr;
    s->compute_forces(true, true);
    int M = (int)s->nb_i.size();
    int active = 0;
    for (int k = 0; k < M; ++k) {
        int i = s->nb_i[k], j = s->nb_j[k];
        double rx = s->r[3*i] - s->r[3*j], ry = s->r[3*i+1] - s->r[3*j+1], rz = s->r[3*i+2] - s->r[3*j+2];
        s->box.min_image_r(rx, ry, rz);
        double rc = s->nb_rc[k];
        if (rx*rx + ry*ry + rz*rz < rc * rc) active++;
    }
    *out_nnz = active * 18 + s->N * 9;
    return *out_nnz;
}

int qlm_assemble_eh(void* ptr, int cap, int* rows_out, int* cols_out, double* vals_out,
                    double* H_rs_out, double* H_ss_lin_out, double* H_ss_born_out, double* stress_out) {
    System* s = (System*)ptr;
    std::vector<int> rows, cols;
    std::vector<double> vals;
    s->assemble_extended_hessian(rows, cols, vals, H_rs_out, H_ss_lin_out, H_ss_born_out, stress_out);
    int nnz = (int)vals.size();
    if (nnz <= cap) {
        std::memcpy(rows_out, rows.data(), nnz * sizeof(int));
        std::memcpy(cols_out, cols.data(), nnz * sizeof(int));
        std::memcpy(vals_out, vals.data(), nnz * sizeof(double));
    }
    return nnz;
}

double qlm_aqs_branch(void* ptr, int shear_mode, double d_gamma, double f_tol, double s_tol,
                      double* max_drop_out, int* n_fwd_out, int* n_rev_out, double* rem_stress_out) {
    System* s = (System*)ptr;
    return s->classify_branch_aqs(shear_mode, d_gamma, f_tol, s_tol, *max_drop_out, *n_fwd_out, *n_rev_out, *rem_stress_out);
}

void qlm_accumulate_gr(void* ptr, double* hist_out, int n_bins, double xmax) {
    std::vector<double> h(n_bins, 0.0);
    ((System*)ptr)->accumulate_gr(h, n_bins, xmax);
    for (int i = 0; i < n_bins; ++i) hist_out[i] += h[i];
}

// Compute pair-wise stress sigma_ij = (1/a0^3) * (V'/r) * r_x * r_y distribution moments / raw list
int qlm_pair_stresses(void* ptr, int cap, double* s_out, double* x_out) {
    System* s = (System*)ptr;
    double a03 = s->box.vol() / s->N;
    double ia03 = 1.0 / a03;
    int cnt = 0;
    int M = (int)s->nb_i.size();
    for (int k = 0; k < M; ++k) {
        int i = s->nb_i[k], j = s->nb_j[k];
        double rx = s->r[3*i] - s->r[3*j], ry = s->r[3*i+1] - s->r[3*j+1], rz = s->r[3*i+2] - s->r[3*j+2];
        s->box.min_image_r(rx, ry, rz);
        double r2 = rx*rx + ry*ry + rz*rz;
        double rc = s->nb_rc[k];
        if (r2 >= rc * rc) continue;
        if (cnt < cap) {
            double dist = std::sqrt(r2);
            double psi1, psi2;
            eval_pair(s->model, dist, r2, s->nb_sig[k], s->nb_eps[k], psi1, psi2, false);
            s_out[cnt] = ia03 * psi1 * rx * ry;
            if (x_out) x_out[cnt] = dist / rc;
        }
        cnt++;
    }
    return cnt;
}

// Fast pair-potential check for unit tests
double qlm_eval_pair_test(int model, double r, double sigma, double eps, double* dVdr_out, double* d2Vdr2_out) {
    double psi1, psi2;
    double V = eval_pair(model, r, r*r, sigma, eps, psi1, psi2, true);
    *dVdr_out = psi1 * r;
    *d2Vdr2_out = psi2 * r * r + psi1;
    return V;
}

// Parallel preparation of n_configs independent equilibrated parent states from scratch.
// Returns packed positions (n_configs * 3 * N), box6 (n_configs * 6), sigmas (n_configs * N), types (n_configs * N).
// Also writes parent_U (n_configs). Uses OpenMP up to n_threads.
void qlm_prepare_parents_batch(int n_configs, int N, int model, double rho, double T_p,
                               int melt_steps, int eq_steps, double dt, double tau_T_melt, double tau_T_eq,
                               int do_swap, uint64_t base_seed, int n_threads,
                               double* r_all, double* box_all, double* sig_all, int* type_all, double* U_all) {
#ifdef _OPENMP
    omp_set_num_threads(n_threads);
#endif
    #pragma omp parallel for schedule(dynamic, 1)
    for (int c = 0; c < n_configs; ++c) {
        uint64_t seed = base_seed + (uint64_t)c * 1000003ULL;
        RNG rng(seed);
        System sys;
        sys.init_particles(N, model, rho, seed);
        sys.push_apart(150);
        double T_melt = (model == 3) ? 1.5 : 1.0;
        sys.init_velocities(T_melt, rng);
        sys.run_md(melt_steps, T_melt, dt, tau_T_melt, false, rng);
        sys.init_velocities(T_p, rng);
        sys.run_md(eq_steps, T_p, dt, tau_T_eq, do_swap != 0, rng);
        double E = sys.compute_forces(false, true);
        std::memcpy(r_all + (size_t)c * 3 * N, sys.r.data(), 3 * N * sizeof(double));
        double b6[6] = {sys.box.Lx, sys.box.Ly, sys.box.Lz, sys.box.yz, sys.box.xz, sys.box.xy};
        std::memcpy(box_all + (size_t)c * 6, b6, 6 * sizeof(double));
        std::memcpy(sig_all + (size_t)c * N, sys.sigma.data(), N * sizeof(double));
        std::memcpy(type_all + (size_t)c * N, sys.type.data(), N * sizeof(int));
        U_all[c] = E;
    }
}

} // extern "C"
