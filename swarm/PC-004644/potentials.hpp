#pragma once
#include <vector>
#include <cmath>
#include <string>
#include <algorithm>
#include <stdexcept>
#include <cstdint>

struct Vec3 {
    double x, y, z;
    Vec3() : x(0), y(0), z(0) {}
    Vec3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}
    Vec3 operator+(const Vec3& o) const { return {x+o.x, y+o.y, z+o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x-o.x, y-o.y, z-o.z}; }
    Vec3 operator*(double s) const { return {x*s, y*s, z*s}; }
    Vec3& operator+=(const Vec3& o) { x+=o.x; y+=o.y; z+=o.z; return *this; }
    Vec3& operator-=(const Vec3& o) { x-=o.x; y-=o.y; z-=o.z; return *this; }
    double dot(const Vec3& o) const { return x*o.x + y*o.y + z*o.z; }
    double norm2() const { return x*x + y*y + z*z; }
    double norm() const { return std::sqrt(norm2()); }
    Vec3 cross(const Vec3& o) const {
        return {y*o.z - z*o.y, z*o.x - x*o.z, x*o.y - y*o.x};
    }
};

enum class ModelType {
    IPL12_M2,
    IPL12_MINF,
    KA_12_6,
    KA_8_5,
    KA_12_11,
    WAHN_12_6,
    POLY_SS3
};

inline ModelType parse_model(const std::string& name) {
    if (name == "ipl12_m2")   return ModelType::IPL12_M2;
    if (name == "ipl12_minf") return ModelType::IPL12_MINF;
    if (name == "ka_12_6")    return ModelType::KA_12_6;
    if (name == "ka_8_5")     return ModelType::KA_8_5;
    if (name == "ka_12_11")   return ModelType::KA_12_11;
    if (name == "wahn_12_6")  return ModelType::WAHN_12_6;
    if (name == "poly_ss3")   return ModelType::POLY_SS3;
    throw std::runtime_error("Unknown model: " + name);
}

struct System {
    ModelType model;
    std::string model_name;
    int N = 0;
    double rho = 1.0;
    double L = 1.0;
    double halfL = 0.5;
    double invL = 1.0;
    double kappa = 6.0; // Mocanu tapering parameter
    std::vector<int> type;     // 0 or 1 for binary, 0 for polydisperse
    std::vector<double> sigma; // particle diameters
    std::vector<double> mass;
    std::vector<double> pos;   // length 3*N

    // Binary Mie/LJ parameters (types 0,1)
    double sig_mat[2][2];
    double eps_mat[2][2];
    double rc_mat[2][2];
    double rmin_mat[2][2];
    double v_shift[2][2];
    double vp_shift[2][2];
    double vpp_shift[2][2];
    double mie_q = 12.0, mie_p = 6.0;
    double max_rc = 2.5;
    bool is_polydisperse = false;

    // Verlet neighbor list
    double skin = 0.30;
    std::vector<double> nlist_pos;
    std::vector<int> nlist_head;
    std::vector<int> nlist_idx;
    bool nlist_valid = false;

    struct NListSnap {
        std::vector<double> pos;
        std::vector<int> head;
        std::vector<int> idx;
        bool valid = false;
    };
    void save_nlist(NListSnap& s) const { s.pos = nlist_pos; s.head = nlist_head; s.idx = nlist_idx; s.valid = nlist_valid; }
    void load_nlist(const NListSnap& s) { nlist_pos = s.pos; nlist_head = s.head; nlist_idx = s.idx; nlist_valid = s.valid; }

    void init(const std::string& mname, int N_, double rho_override = -1.0) {
        model_name = mname;
        model = parse_model(mname);
        N = N_;
        type.assign(N, 0);
        sigma.assign(N, 1.0);
        mass.assign(N, 1.0);
        pos.assign(3 * N, 0.0);
        is_polydisperse = false;

        if (model == ModelType::IPL12_M2 || model == ModelType::IPL12_MINF) {
            is_polydisperse = true;
            rho = (rho_override > 0) ? rho_override : 1.0;
            // Mocanu et al. (2609.12665) Eq. in Sec II.1: P(sigma) ~ sigma^-3 on [0.73, 1.62]
            double smin = 0.73, smax = 1.62;
            double a = 1.0 / (smin * smin);
            double b = 1.0 / (smax * smax);
            for (int i = 0; i < N; ++i) {
                double u = (N > 1) ? (double(i) / double(N - 1)) : 0.5;
                sigma[i] = 1.0 / std::sqrt(a - u * (a - b));
                mass[i] = 1.0;
            }
            max_rc = 1.25 * smax;
        } else if (model == ModelType::POLY_SS3) {
            is_polydisperse = true;
            rho = (rho_override > 0) ? rho_override : 1.50;
            double smin = 0.73, smax = 1.62;
            double a = 1.0 / (smin * smin);
            double b = 1.0 / (smax * smax);
            for (int i = 0; i < N; ++i) {
                double u = (N > 1) ? (double(i) / double(N - 1)) : 0.5;
                sigma[i] = 1.0 / std::sqrt(a - u * (a - b));
                mass[i] = 1.0;
            }
            max_rc = smax;
        } else if (model == ModelType::KA_12_6 || model == ModelType::KA_8_5 || model == ModelType::KA_12_11) {
            rho = (rho_override > 0) ? rho_override : 1.20;
            int nA = (4 * N) / 5;
            for (int i = 0; i < N; ++i) {
                type[i] = (i < nA) ? 0 : 1;
                sigma[i] = (i < nA) ? 1.0 : 0.88;
                mass[i] = 1.0;
            }
            sig_mat[0][0] = 1.0;  sig_mat[0][1] = sig_mat[1][0] = 0.8; sig_mat[1][1] = 0.88;
            eps_mat[0][0] = 1.0;  eps_mat[0][1] = eps_mat[1][0] = 1.5; eps_mat[1][1] = 0.5;
            if (model == ModelType::KA_12_6)  { mie_q = 12.0; mie_p = 6.0; }
            if (model == ModelType::KA_8_5)   { mie_q = 8.0;  mie_p = 5.0; }
            if (model == ModelType::KA_12_11) { mie_q = 12.0; mie_p = 11.0; }
            setup_mie_tables(2.5);
        } else if (model == ModelType::WAHN_12_6) {
            rho = (rho_override > 0) ? rho_override : 0.75;
            int nA = N / 2;
            for (int i = 0; i < N; ++i) {
                type[i] = (i < nA) ? 0 : 1;
                sigma[i] = (i < nA) ? 1.0 : 1.2;
                mass[i] = (i < nA) ? 1.0 : 2.0;
            }
            sig_mat[0][0] = 1.0; sig_mat[0][1] = sig_mat[1][0] = 1.1; sig_mat[1][1] = 1.2;
            eps_mat[0][0] = 1.0; eps_mat[0][1] = eps_mat[1][0] = 1.0; eps_mat[1][1] = 1.0;
            mie_q = 12.0; mie_p = 6.0;
            setup_mie_tables(2.5);
        }

        L = std::cbrt(double(N) / rho);
        halfL = 0.5 * L;
        invL = 1.0 / L;
        nlist_valid = false;
        init_lattice_positions();
    }

    void setup_mie_tables(double rc_factor) {
        double two16 = std::pow(2.0, 1.0 / 6.0);
        max_rc = 0.0;
        for (int a = 0; a < 2; ++a) {
            for (int b = 0; b < 2; ++b) {
                double s = sig_mat[a][b];
                double e = eps_mat[a][b];
                double rm = two16 * s;
                double rc = rc_factor * s;
                rmin_mat[a][b] = rm;
                rc_mat[a][b] = rc;
                if (rc > max_rc) max_rc = rc;
                double u = rm / rc;
                double uq = std::pow(u, mie_q);
                double up = std::pow(u, mie_p);
                double pref = e / (mie_q - mie_p);
                v_shift[a][b]   = pref * (mie_p * uq - mie_q * up);
                vp_shift[a][b]  = pref * (-mie_p * mie_q * uq + mie_q * mie_p * up) / rc;
                vpp_shift[a][b] = pref * (mie_p * mie_q * (mie_q + 1.0) * uq - mie_q * mie_p * (mie_p + 1.0) * up) / (rc * rc);
            }
        }
    }

    void init_lattice_positions() {
        int m = int(std::ceil(std::cbrt(double(N))));
        double sp = L / double(m);
        int idx = 0;
        for (int ix = 0; ix < m && idx < N; ++ix)
            for (int iy = 0; iy < m && idx < N; ++iy)
                for (int iz = 0; iz < m && idx < N; ++iz) {
                    pos[3*idx+0] = (ix + 0.5) * sp;
                    pos[3*idx+1] = (iy + 0.5) * sp;
                    pos[3*idx+2] = (iz + 0.5) * sp;
                    idx++;
                }
    }

    inline double wrap(double x) const {
        x -= L * std::floor(x * invL);
        return x;
    }

    inline double min_img(double dx) const {
        if (dx > halfL) dx -= L;
        else if (dx < -halfL) dx += L;
        if (dx > halfL || dx < -halfL) dx -= L * std::round(dx * invL);
        return dx;
    }

    inline void pair_params(int i, int j, double& sij, double& rc) const {
        if (is_polydisperse) {
            double si = sigma[i], sj = sigma[j];
            sij = 0.5 * (si + sj) * (1.0 - 0.2 * std::abs(si - sj));
            rc = (model == ModelType::POLY_SS3) ? sij : (1.25 * sij);
        } else {
            int ti = type[i], tj = type[j];
            sij = sig_mat[ti][tj];
            rc = rc_mat[ti][tj];
        }
    }

    // Fast pair energy + force factor (fac = -V'(r)/r) WITHOUT Vpp (for MD/FIRE/NEB)
    inline void pair_ef(int i, int j, double r, double& V, double& fac) const {
        if (model == ModelType::IPL12_M2 || model == ModelType::IPL12_MINF) {
            double si = sigma[i], sj = sigma[j];
            double sij = 0.5 * (si + sj) * (1.0 - 0.2 * std::abs(si - sj));
            double rc = 1.25 * sij;
            if (r >= rc) { V = fac = 0.0; return; }
            double inv_rc = 1.0 / rc;
            double x = r * inv_rc;
            static constexpr double C12 = 0.068719476736;
            double invx = 1.0 / x;
            double invx2 = invx * invx;
            double invx4 = invx2 * invx2;
            double invx12 = invx4 * invx4 * invx4;
            double f = invx12 - 1.0;
            double fp = -12.0 * invx12 * invx;
            double T = 0.0, Tp = 0.0;
            if (model == ModelType::IPL12_M2) {
                double omx2 = 1.0 - x * x;
                T = omx2 * omx2;
                Tp = -4.0 * x * omx2;
            } else {
                double xm1 = x - 1.0;
                if (xm1 > -1e-3) { V = fac = 0.0; return; }
                double u = 0.5 * x / xm1;
                if (u < -700.0) { V = fac = 0.0; return; }
                T = std::exp(u);
                Tp = T * (-0.5 / (xm1 * xm1));
            }
            double g = std::tanh(kappa * T);
            double gp = kappa * (1.0 - g * g) * Tp;
            V = C12 * f * g;
            double Vp = C12 * inv_rc * (fp * g + f * gp);
            fac = -Vp / r;
            return;
        }
        if (model == ModelType::POLY_SS3) {
            double si = sigma[i], sj = sigma[j];
            double sij = 0.5 * (si + sj) * (1.0 - 0.2 * std::abs(si - sj));
            if (r >= sij) { V = fac = 0.0; return; }
            double invs = 1.0 / sij;
            double w = 1.0 - r * invs;
            V = (1.0 / 3.0) * w * w * w;
            fac = (invs * w * w) / r;
            return;
        }
        int ti = type[i], tj = type[j];
        double rc = rc_mat[ti][tj];
        if (r >= rc) { V = fac = 0.0; return; }
        double rm = rmin_mat[ti][tj];
        double e = eps_mat[ti][tj];
        double invr = 1.0 / r;
        double u = rm * invr;
        double u2 = u * u;
        double uq, up;
        if (model == ModelType::KA_12_6 || model == ModelType::WAHN_12_6) {
            double u6 = u2 * u2 * u2;
            up = u6; uq = u6 * u6;
        } else if (model == ModelType::KA_8_5) {
            double u4 = u2 * u2;
            up = u4 * u; uq = u4 * u4;
        } else {
            double u4 = u2 * u2, u8 = u4 * u4;
            uq = u8 * u4; up = u8 * u2 * u;
        }
        double pref = e / (mie_q - mie_p);
        double vb  = pref * (mie_p * uq - mie_q * up);
        double vbp = pref * (-mie_p * mie_q * uq + mie_q * mie_p * up) * invr;
        double dr = r - rc;
        V = vb - v_shift[ti][tj] - dr * vp_shift[ti][tj] - 0.5 * dr * dr * vpp_shift[ti][tj];
        double Vp = vbp - vp_shift[ti][tj] - dr * vpp_shift[ti][tj];
        fac = -Vp * invr;
    }

    // Evaluate pair potential V(r), V'(r), V''(r)
    inline void pair_eval(int i, int j, double r, double& V, double& Vp, double& Vpp) const {
        if (model == ModelType::IPL12_M2 || model == ModelType::IPL12_MINF) {
            double si = sigma[i], sj = sigma[j];
            double sij = 0.5 * (si + sj) * (1.0 - 0.2 * std::abs(si - sj));
            double rc = 1.25 * sij;
            if (r >= rc) { V = Vp = Vpp = 0.0; return; }
            double inv_rc = 1.0 / rc;
            double x = r * inv_rc;
            // C = (sij/rc)^12 = (1/1.25)^12 = 0.8^12
            static constexpr double C12 = 0.068719476736; // 0.8^12 exact
            double invx = 1.0 / x;
            double invx2 = invx * invx;
            double invx4 = invx2 * invx2;
            double invx12 = invx4 * invx4 * invx4;
            double f = invx12 - 1.0;
            double fp = -12.0 * invx12 * invx;
            double fpp = 156.0 * invx12 * invx2;

            double T = 0.0, Tp = 0.0, Tpp = 0.0;
            if (model == ModelType::IPL12_M2) {
                double omx2 = 1.0 - x * x;
                T = omx2 * omx2;
                Tp = -4.0 * x * omx2;
                Tpp = 4.0 * (3.0 * x * x - 1.0);
            } else {
                double xm1 = x - 1.0;
                if (xm1 > -1e-3) { V = Vp = Vpp = 0.0; return; }
                double u = 0.5 * x / xm1;
                if (u < -700.0) { V = Vp = Vpp = 0.0; return; }
                double up = -0.5 / (xm1 * xm1);
                double upp = 1.0 / (xm1 * xm1 * xm1);
                T = std::exp(u);
                Tp = T * up;
                Tpp = T * (upp + up * up);
            }
            double kT = kappa * T;
            double g = std::tanh(kT);
            double s = 1.0 - g * g; // sech^2(kT)
            double gp = kappa * s * Tp;
            double gpp = kappa * s * (Tpp - 2.0 * kappa * g * Tp * Tp);

            V   = C12 * f * g;
            Vp  = C12 * inv_rc * (fp * g + f * gp);
            Vpp = C12 * inv_rc * inv_rc * (fpp * g + 2.0 * fp * gp + f * gpp);
            return;
        }
        if (model == ModelType::POLY_SS3) {
            double si = sigma[i], sj = sigma[j];
            double sij = 0.5 * (si + sj) * (1.0 - 0.2 * std::abs(si - sj));
            if (r >= sij) { V = Vp = Vpp = 0.0; return; }
            double invs = 1.0 / sij;
            double w = 1.0 - r * invs;
            V   = (1.0 / 3.0) * w * w * w;
            Vp  = -invs * w * w;
            Vpp = 2.0 * invs * invs * w;
            return;
        }
        // Binary C^2-shifted Mie/LJ
        int ti = type[i], tj = type[j];
        double rc = rc_mat[ti][tj];
        if (r >= rc) { V = Vp = Vpp = 0.0; return; }
        double rm = rmin_mat[ti][tj];
        double e  = eps_mat[ti][tj];
        double u = rm / r;
        double invr = 1.0 / r;
        double uq, up;
        double u2 = u * u;
        if (model == ModelType::KA_12_6 || model == ModelType::WAHN_12_6) {
            double u6 = u2 * u2 * u2;
            up = u6;
            uq = u6 * u6;
        } else if (model == ModelType::KA_8_5) {
            double u4 = u2 * u2;
            up = u4 * u;
            uq = u4 * u4;
        } else if (model == ModelType::KA_12_11) {
            double u4 = u2 * u2;
            double u8 = u4 * u4;
            uq = u8 * u4;
            up = u8 * u2 * u;
        } else {
            uq = std::pow(u, mie_q);
            up = std::pow(u, mie_p);
        }
        double pref = e / (mie_q - mie_p);
        double vb   = pref * (mie_p * uq - mie_q * up);
        double vbp  = pref * (-mie_p * mie_q * uq + mie_q * mie_p * up) * invr;
        double vbpp = pref * (mie_p * mie_q * (mie_q + 1.0) * uq - mie_q * mie_p * (mie_p + 1.0) * up) * invr * invr;

        double dr = r - rc;
        V   = vb   - v_shift[ti][tj] - dr * vp_shift[ti][tj] - 0.5 * dr * dr * vpp_shift[ti][tj];
        Vp  = vbp  - vp_shift[ti][tj] - dr * vpp_shift[ti][tj];
        Vpp = vbpp - vpp_shift[ti][tj];
    }

    void build_nlist() {
        double rcut_list = max_rc + skin;
        double rcut_list2 = rcut_list * rcut_list;
        nlist_pos = pos;
        nlist_head.assign(N + 1, 0);
        nlist_idx.clear();
        nlist_idx.reserve(N * 60);

        int ncell = int(std::floor(L / rcut_list));
        if (ncell >= 3) {
            int ntot = ncell * ncell * ncell;
            std::vector<int> head(ntot, -1);
            std::vector<int> next(N, -1);
            double cell_inv = double(ncell) * invL;
            for (int i = 0; i < N; ++i) {
                int cx = int(std::floor(wrap(pos[3*i+0]) * cell_inv)) % ncell;
                int cy = int(std::floor(wrap(pos[3*i+1]) * cell_inv)) % ncell;
                int cz = int(std::floor(wrap(pos[3*i+2]) * cell_inv)) % ncell;
                if (cx < 0) cx += ncell;
                if (cy < 0) cy += ncell;
                if (cz < 0) cz += ncell;
                int cid = (cx * ncell + cy) * ncell + cz;
                next[i] = head[cid];
                head[cid] = i;
            }
            for (int i = 0; i < N; ++i) {
                nlist_head[i] = int(nlist_idx.size());
                double xi = pos[3*i+0], yi = pos[3*i+1], zi = pos[3*i+2];
                int cx = int(std::floor(wrap(xi) * cell_inv)) % ncell;
                int cy = int(std::floor(wrap(yi) * cell_inv)) % ncell;
                int cz = int(std::floor(wrap(zi) * cell_inv)) % ncell;
                if (cx < 0) cx += ncell;
                if (cy < 0) cy += ncell;
                if (cz < 0) cz += ncell;
                for (int dx = -1; dx <= 1; ++dx) {
                    int nx = (cx + dx + ncell) % ncell;
                    for (int dy = -1; dy <= 1; ++dy) {
                        int ny = (cy + dy + ncell) % ncell;
                        for (int dz = -1; dz <= 1; ++dz) {
                            int nz = (cz + dz + ncell) % ncell;
                            int cid = (nx * ncell + ny) * ncell + nz;
                            for (int j = head[cid]; j != -1; j = next[j]) {
                                if (j <= i) continue;
                                double rx = min_img(xi - pos[3*j+0]);
                                double ry = min_img(yi - pos[3*j+1]);
                                double rz = min_img(zi - pos[3*j+2]);
                                double sij_p, rc_p; pair_params(i, j, sij_p, rc_p);
                                double rlp = rc_p + skin;
                                if (rx*rx + ry*ry + rz*rz < rlp * rlp) {
                                    nlist_idx.push_back(j);
                                }
                            }
                        }
                    }
                }
            }
            nlist_head[N] = int(nlist_idx.size());
        } else {
            for (int i = 0; i < N; ++i) {
                nlist_head[i] = int(nlist_idx.size());
                double xi = pos[3*i+0], yi = pos[3*i+1], zi = pos[3*i+2];
                for (int j = i + 1; j < N; ++j) {
                    double rx = min_img(xi - pos[3*j+0]);
                    double ry = min_img(yi - pos[3*j+1]);
                    double rz = min_img(zi - pos[3*j+2]);
                    double sij_p, rc_p; pair_params(i, j, sij_p, rc_p);
                    double rlp = rc_p + skin;
                    if (rx*rx + ry*ry + rz*rz < rlp * rlp) {
                        nlist_idx.push_back(j);
                    }
                }
            }
            nlist_head[N] = int(nlist_idx.size());
        }
        nlist_valid = true;
    }

    inline void check_nlist() {
        if (!nlist_valid) { build_nlist(); return; }
        double half_skin2 = 0.25 * skin * skin;
        for (int i = 0; i < N; ++i) {
            double dx = min_img(pos[3*i+0] - nlist_pos[3*i+0]);
            double dy = min_img(pos[3*i+1] - nlist_pos[3*i+1]);
            double dz = min_img(pos[3*i+2] - nlist_pos[3*i+2]);
            if (dx*dx + dy*dy + dz*dz > half_skin2) {
                build_nlist();
                return;
            }
        }
    }

    double energy_and_forces(std::vector<double>& force) {
        check_nlist();
        force.assign(3 * N, 0.0);
        double Etot = 0.0;
        for (int i = 0; i < N; ++i) {
            double xi = pos[3*i+0], yi = pos[3*i+1], zi = pos[3*i+2];
            double fxi = 0.0, fyi = 0.0, fzi = 0.0;
            int beg = nlist_head[i], end = nlist_head[i+1];
            for (int k = beg; k < end; ++k) {
                int j = nlist_idx[k];
                double dx = min_img(xi - pos[3*j+0]);
                double dy = min_img(yi - pos[3*j+1]);
                double dz = min_img(zi - pos[3*j+2]);
                double r2 = dx*dx + dy*dy + dz*dz;
                double sij_p, rc_p; pair_params(i, j, sij_p, rc_p);
                if (r2 >= rc_p * rc_p) continue;
                double r = std::sqrt(r2);
                double V, fac;
                pair_ef(i, j, r, V, fac);
                if (V == 0.0 && fac == 0.0) continue;
                Etot += V;
                double fx = fac * dx, fy = fac * dy, fz = fac * dz;
                fxi += fx; fyi += fy; fzi += fz;
                force[3*j+0] -= fx;
                force[3*j+1] -= fy;
                force[3*j+2] -= fz;
            }
            force[3*i+0] += fxi;
            force[3*i+1] += fyi;
            force[3*i+2] += fzi;
        }
        return Etot;
    }

    double energy_only() {
        check_nlist();
        double Etot = 0.0;
        for (int i = 0; i < N; ++i) {
            double xi = pos[3*i+0], yi = pos[3*i+1], zi = pos[3*i+2];
            int beg = nlist_head[i], end = nlist_head[i+1];
            for (int k = beg; k < end; ++k) {
                int j = nlist_idx[k];
                double dx = min_img(xi - pos[3*j+0]);
                double dy = min_img(yi - pos[3*j+1]);
                double dz = min_img(zi - pos[3*j+2]);
                double r2 = dx*dx + dy*dy + dz*dz;
                double sij_p, rc_p; pair_params(i, j, sij_p, rc_p);
                if (r2 >= rc_p * rc_p) continue;
                double V, fac;
                pair_ef(i, j, std::sqrt(r2), V, fac);
                Etot += V;
            }
        }
        return Etot;
    }

    // Per-particle local potential energy (half of each pair interaction)
    std::vector<double> particle_energies() {
        check_nlist();
        std::vector<double> pe(N, 0.0);
        for (int i = 0; i < N; ++i) {
            double xi = pos[3*i+0], yi = pos[3*i+1], zi = pos[3*i+2];
            for (int k = nlist_head[i]; k < nlist_head[i+1]; ++k) {
                int j = nlist_idx[k];
                double dx = min_img(xi - pos[3*j+0]);
                double dy = min_img(yi - pos[3*j+1]);
                double dz = min_img(zi - pos[3*j+2]);
                double r = std::sqrt(dx*dx + dy*dy + dz*dz);
                double V, Vp, Vpp;
                pair_eval(i, j, r, V, Vp, Vpp);
                pe[i] += 0.5 * V;
                pe[j] += 0.5 * V;
            }
        }
        return pe;
    }

    // Single-particle energy for fast Swap MC / MC trials (uses O(N) or cell list)
    double single_particle_energy(int i) const {
        double xi = pos[3*i+0], yi = pos[3*i+1], zi = pos[3*i+2];
        double E = 0.0;
        for (int j = 0; j < N; ++j) {
            if (j == i) continue;
            double dx = min_img(xi - pos[3*j+0]);
            double dy = min_img(yi - pos[3*j+1]);
            double dz = min_img(zi - pos[3*j+2]);
            double r2 = dx*dx + dy*dy + dz*dz;
            if (r2 >= max_rc * max_rc) continue;
            double r = std::sqrt(r2);
            double V, Vp, Vpp;
            pair_eval(i, j, r, V, Vp, Vpp);
            E += V;
        }
        return E;
    }

    // Exact Hessian-vector product Hv (mass_weighted=false gives geometric H*v, true gives D*v)
    void hessian_vec(const std::vector<double>& v, std::vector<double>& Hv, bool mass_weighted = false) {
        check_nlist();
        Hv.assign(3 * N, 0.0);
        for (int i = 0; i < N; ++i) {
            double xi = pos[3*i+0], yi = pos[3*i+1], zi = pos[3*i+2];
            double inv_smi = mass_weighted ? (1.0 / std::sqrt(mass[i])) : 1.0;
            double vxi = v[3*i+0] * inv_smi, vyi = v[3*i+1] * inv_smi, vzi = v[3*i+2] * inv_smi;
            for (int k = nlist_head[i]; k < nlist_head[i+1]; ++k) {
                int j = nlist_idx[k];
                double dx = min_img(xi - pos[3*j+0]);
                double dy = min_img(yi - pos[3*j+1]);
                double dz = min_img(zi - pos[3*j+2]);
                double r2 = dx*dx + dy*dy + dz*dz;
                double sij_p, rc_p; pair_params(i, j, sij_p, rc_p);
                if (r2 >= rc_p * rc_p) continue;
                double r = std::sqrt(r2);
                double V, Vp, Vpp;
                pair_eval(i, j, r, V, Vp, Vpp);
                if (Vp == 0.0 && Vpp == 0.0) continue;
                double inv_smj = mass_weighted ? (1.0 / std::sqrt(mass[j])) : 1.0;
                double dvx = vxi - v[3*j+0] * inv_smj;
                double dvy = vyi - v[3*j+1] * inv_smj;
                double dvz = vzi - v[3*j+2] * inv_smj;
                double v1 = Vp / r;
                double v2 = (Vpp - v1) / r2;
                double dr_dv = dx*dvx + dy*dvy + dz*dvz;
                double hx = v1 * dvx + v2 * dr_dv * dx;
                double hy = v1 * dvy + v2 * dr_dv * dy;
                double hz = v1 * dvz + v2 * dr_dv * dz;
                Hv[3*i+0] += hx * inv_smi;
                Hv[3*i+1] += hy * inv_smi;
                Hv[3*i+2] += hz * inv_smi;
                Hv[3*j+0] -= hx * inv_smj;
                Hv[3*j+1] -= hy * inv_smj;
                Hv[3*j+2] -= hz * inv_smj;
            }
        }
    }

    // Build exact dense symmetric 3N x 3N matrix (column-major for LAPACK)
    void build_hessian(std::vector<double>& H, bool mass_weighted = true) {
        check_nlist();
        int D = 3 * N;
        H.assign(size_t(D) * size_t(D), 0.0);
        for (int i = 0; i < N; ++i) {
            double xi = pos[3*i+0], yi = pos[3*i+1], zi = pos[3*i+2];
            double inv_mi = mass_weighted ? (1.0 / mass[i]) : 1.0;
            double inv_smi = mass_weighted ? (1.0 / std::sqrt(mass[i])) : 1.0;
            for (int k = nlist_head[i]; k < nlist_head[i+1]; ++k) {
                int j = nlist_idx[k];
                double dx = min_img(xi - pos[3*j+0]);
                double dy = min_img(yi - pos[3*j+1]);
                double dz = min_img(zi - pos[3*j+2]);
                double r2 = dx*dx + dy*dy + dz*dz;
                double sij_p, rc_p; pair_params(i, j, sij_p, rc_p);
                if (r2 >= rc_p * rc_p) continue;
                double r = std::sqrt(r2);
                double V, Vp, Vpp;
                pair_eval(i, j, r, V, Vp, Vpp);
                if (Vp == 0.0 && Vpp == 0.0) continue;
                double v1 = Vp / r;
                double v2 = (Vpp - v1) / r2;
                double d[3] = {dx, dy, dz};
                double inv_mj = mass_weighted ? (1.0 / mass[j]) : 1.0;
                double inv_smj = mass_weighted ? (1.0 / std::sqrt(mass[j])) : 1.0;
                double inv_smij = inv_smi * inv_smj;
                for (int a = 0; a < 3; ++a) {
                    for (int b = 0; b < 3; ++b) {
                        double kab = (a == b ? v1 : 0.0) + v2 * d[a] * d[b];
                        H[size_t(3*i+a) + size_t(D) * size_t(3*i+b)] += kab * inv_mi;
                        H[size_t(3*j+a) + size_t(D) * size_t(3*j+b)] += kab * inv_mj;
                        H[size_t(3*i+a) + size_t(D) * size_t(3*j+b)] -= kab * inv_smij;
                        H[size_t(3*j+a) + size_t(D) * size_t(3*i+b)] -= kab * inv_smij;
                    }
                }
            }
        }
    }
};
