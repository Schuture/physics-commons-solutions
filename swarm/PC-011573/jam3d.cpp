// Double-precision 3D 50:50 bidisperse (1:1.4) harmonic repulsive spheres engine (PC-011573)
// Relaxes packings to a relative pressure tolerance and tests stability,
// iteratively removes rattlers (z_i < 4), computes stressed (and unstressed) Hessians,
// elastic moduli K, G (Born + nonaffine), lowest k eigenmodes via LAPACK dsyevr or
// thick-restart Lanczos, and optionally the exact bond-space operator A = S M^{-1} S^T
// of Giannini, Richard, Manning & Lerner, Phys. Rev. E 104, 044905 (2021).

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

extern "C" {
void dsyevr_(const char* jobz, const char* range, const char* uplo,
             const int* n, double* a, const int* lda,
             const double* vl, const double* vu,
             const int* il, const int* iu, const double* abstol,
             int* m, double* w, double* z, const int* ldz,
             int* isuppz, double* work, const int* lwork,
             int* iwork, const int* liwork, int* info);
void dsyevd_(const char* jobz, const char* uplo, const int* n, double* a, const int* lda,
             double* w, double* work, const int* lwork, int* iwork, const int* liwork, int* info);
}

static inline double pbc_d(double d, double L, double halfL) {
    if (d > halfL) d -= L;
    else if (d < -halfL) d += L;
    return d;
}

struct CellList {
    int nc = 1;
    double inv_cell = 1.0;
    std::vector<int> head, next;
    void build(const std::vector<double>& x, int N, double L, double rc_max) {
        nc = std::max(1, int(std::floor(L / rc_max)));
        inv_cell = double(nc) / L;
        head.assign(nc * nc * nc, -1);
        next.assign(N, -1);
        for (int i = 0; i < N; ++i) {
            int ix = int(std::floor(x[3*i] * inv_cell)) % nc; if (ix < 0) ix += nc;
            int iy = int(std::floor(x[3*i+1] * inv_cell)) % nc; if (iy < 0) iy += nc;
            int iz = int(std::floor(x[3*i+2] * inv_cell)) % nc; if (iz < 0) iz += nc;
            int c = (ix * nc + iy) * nc + iz;
            next[i] = head[c]; head[c] = i;
        }
    }
};

struct JamSystem {
    int N = 256;
    double ratio = 1.4;
    double L = 1.0, vol = 1.0;
    std::vector<double> sig; // N
    std::vector<double> pos; // 3N

    void init_phi(int N_, double phi, std::mt19937_64& rng) {
        N = N_;
        sig.resize(N);
        int nh = N / 2;
        for (int i = 0; i < N; ++i) sig[i] = (i < nh) ? 1.0 : ratio;
        std::shuffle(sig.begin(), sig.end(), rng);
        double vpart = 0.0;
        for (double s : sig) vpart += (M_PI / 6.0) * s * s * s;
        vol = vpart / phi;
        L = std::cbrt(vol);
        pos.resize(3 * N);
        std::uniform_real_distribution<double> u(0.0, L);
        for (int i = 0; i < 3 * N; ++i) pos[i] = u(rng);
    }

    double current_phi() const {
        double vpart = 0.0;
        for (double s : sig) vpart += (M_PI / 6.0) * s * s * s;
        return vpart / vol;
    }

    void rescale_to_phi(double phi_new) {
        double phi_old = current_phi();
        double scale = std::cbrt(phi_old / phi_new);
        L *= scale;
        vol = L * L * L;
        for (double& a : pos) a *= scale;
    }

    void wrap(std::vector<double>& x) const {
        for (double& a : x) {
            a = std::fmod(a, L);
            if (a < 0.0) a += L;
        }
    }

    // Build Verlet pair list (skin added to max cutoff = ratio)
    void build_pairs(const std::vector<double>& x, double skin, std::vector<std::pair<int,int>>& pairs) const {
        pairs.clear();
        const double halfL = 0.5 * L;
        double rc_max = ratio + skin;
        if (L >= 4.0 * rc_max) {
            CellList cl;
            cl.build(x, N, L, rc_max);
            const int nc = cl.nc;
            for (int c1 = 0; c1 < nc * nc * nc; ++c1) {
                int ix = c1 / (nc * nc), iy = (c1 / nc) % nc, iz = c1 % nc;
                for (int i = cl.head[c1]; i != -1; i = cl.next[i]) {
                    double xi = x[3*i], yi = x[3*i+1], zi = x[3*i+2];
                    for (int dx_c = -1; dx_c <= 1; ++dx_c) {
                        int jx = (ix + dx_c + nc) % nc;
                        for (int dy_c = -1; dy_c <= 1; ++dy_c) {
                            int jy = (iy + dy_c + nc) % nc;
                            for (int dz_c = -1; dz_c <= 1; ++dz_c) {
                                int jz = (iz + dz_c + nc) % nc;
                                int c2 = (jx * nc + jy) * nc + jz;
                                if (c2 < c1) continue;
                                for (int j = cl.head[c2]; j != -1; j = cl.next[j]) {
                                    if (c2 == c1 && j <= i) continue;
                                    double dx = pbc_d(xi - x[3*j], L, halfL);
                                    double dy = pbc_d(yi - x[3*j+1], L, halfL);
                                    double dz = pbc_d(zi - x[3*j+2], L, halfL);
                                    double rc = 0.5 * (sig[i] + sig[j]) + skin;
                                    if (dx*dx + dy*dy + dz*dz < rc*rc) {
                                        pairs.push_back(i < j ? std::make_pair(i, j) : std::make_pair(j, i));
                                    }
                                }
                            }
                        }
                    }
                }
            }
        } else {
            for (int i = 0; i < N; ++i) {
                double xi = x[3*i], yi = x[3*i+1], zi = x[3*i+2];
                for (int j = i + 1; j < N; ++j) {
                    double dx = pbc_d(xi - x[3*j], L, halfL);
                    double dy = pbc_d(yi - x[3*j+1], L, halfL);
                    double dz = pbc_d(zi - x[3*j+2], L, halfL);
                    double rc = 0.5 * (sig[i] + sig[j]) + skin;
                    if (dx*dx + dy*dy + dz*dz < rc*rc) pairs.push_back({i, j});
                }
            }
        }
    }

    double energy_forces_pairs(const std::vector<double>& x, std::vector<double>& f,
                               const std::vector<std::pair<int,int>>& pairs, double* p_out = nullptr) const {
        double E = 0.0, sum_rvp = 0.0;
        const double halfL = 0.5 * L;
        std::fill(f.begin(), f.end(), 0.0);
        for (const auto& pr : pairs) {
            int i = pr.first, j = pr.second;
            double dx = pbc_d(x[3*i] - x[3*j], L, halfL);
            double dy = pbc_d(x[3*i+1] - x[3*j+1], L, halfL);
            double dz = pbc_d(x[3*i+2] - x[3*j+2], L, halfL);
            double sij = 0.5 * (sig[i] + sig[j]);
            double r2 = dx*dx + dy*dy + dz*dz;
            if (r2 >= sij * sij) continue;
            double r = std::sqrt(r2);
            double ov = 1.0 - r / sij;
            E += 0.5 * ov * ov;
            // F_i = -(dV/dr) * (r_i - r_j)/r = (ov / (sij * r)) * r_ij
            double fac = ov / (sij * r);
            double fx = fac * dx, fy = fac * dy, fz = fac * dz;
            f[3*i] += fx; f[3*i+1] += fy; f[3*i+2] += fz;
            f[3*j] -= fx; f[3*j+1] -= fy; f[3*j+2] -= fz;
            sum_rvp -= r * ov / sij;
        }
        if (p_out) *p_out = -sum_rvp / (3.0 * vol);
        return E;
    }

    // Fast FIRE minimizer for harmonic spheres (handles contact breaking cleanly!)
    double minimize_fire(std::vector<double>& x, double ftol = 1e-13, int max_steps = 50000, double* fnorm_out = nullptr) const {
        const int D = 3 * N;
        const double skin = 0.25;
        const double trig2 = (0.45 * skin) * (0.45 * skin);
        std::vector<std::pair<int,int>> pairs;
        std::vector<double> xref = x;
        build_pairs(x, skin, pairs);

        auto need_rebuild = [&]() {
            for (int i = 0; i < N; ++i) {
                double dx = pbc_d(x[3*i] - xref[3*i], L, 0.5 * L);
                double dy = pbc_d(x[3*i+1] - xref[3*i+1], L, 0.5 * L);
                double dz = pbc_d(x[3*i+2] - xref[3*i+2], L, 0.5 * L);
                if (dx*dx + dy*dy + dz*dz > trig2) return true;
            }
            return false;
        };

        std::vector<double> f(D, 0.0), v(D, 0.0);
        double E = energy_forces_pairs(x, f, pairs);
        double dt = 0.05, dt_max = 0.5, dt_min = 1e-4;
        double alpha = 0.1, alpha0 = 0.1, f_inc = 1.1, f_dec = 0.5, f_alpha = 0.99;
        int n_pos = 0, n_min = 5;

        for (int st = 0; st < max_steps; ++st) {
            double fn2 = 0.0, v2 = 0.0, P = 0.0;
            for (int i = 0; i < D; ++i) { fn2 += f[i]*f[i]; v2 += v[i]*v[i]; P += f[i]*v[i]; }
            double fn = std::sqrt(fn2);
            if (fn < ftol || E == 0.0) {
                // Verify with fresh pairs
                build_pairs(x, 0.05, pairs);
                E = energy_forces_pairs(x, f, pairs);
                fn2 = 0.0; for (double a : f) fn2 += a*a;
                fn = std::sqrt(fn2);
                if (fn < ftol || E == 0.0) {
                    if (fnorm_out) *fnorm_out = fn;
                    return E;
                }
                xref = x; build_pairs(x, skin, pairs);
            }
            if (P > 0.0) {
                n_pos++;
                if (n_pos > n_min) { dt = std::min(dt * f_inc, dt_max); alpha *= f_alpha; }
            } else {
                n_pos = 0; dt = std::max(dt * f_dec, dt_min); alpha = alpha0;
                std::fill(v.begin(), v.end(), 0.0);
            }
            // FIRE 2.0 half-step velocity mix + symplectic Euler
            for (int i = 0; i < D; ++i) v[i] += 0.5 * dt * f[i];
            v2 = 0.0; for (double a : v) v2 += a*a;
            double vnorm = std::sqrt(v2);
            double scale = (fn > 0.0) ? alpha * vnorm / fn : 0.0;
            double om = 1.0 - alpha;
            for (int i = 0; i < D; ++i) v[i] = om * v[i] + scale * f[i];
            double vmax = 0.0; for (double a : v) vmax = std::max(vmax, std::abs(a));
            double dt_eff = (vmax * dt > 0.1) ? (0.1 / vmax) : dt;
            for (int i = 0; i < D; ++i) x[i] += dt_eff * v[i];
            if (need_rebuild()) {
                wrap(x); xref = x; build_pairs(x, skin, pairs);
            }
            E = energy_forces_pairs(x, f, pairs);
            for (int i = 0; i < D; ++i) v[i] += 0.5 * dt * f[i];
        }
        build_pairs(x, 0.05, pairs);
        E = energy_forces_pairs(x, f, pairs);
        double fn2 = 0.0; for (double a : f) fn2 += a*a;
        if (fnorm_out) *fnorm_out = std::sqrt(fn2);
        return E;
    }

    // Build reduced Hessian on non-rattler particles (iteratively removing z_i < 4)
    struct ReducedState {
        int N_nr = 0;
        int N_b = 0;
        double Z_nr = 0.0;
        double dZ = 0.0;       // Z_nr - 6(1 - 1/N_nr)
        double dZ_raw = 0.0;   // Z_nr - 6
        double p = 0.0;
        double K_born = 0.0, G_born = 0.0;
        double K = 0.0, G = 0.0;
        double E_per_N = 0.0;
        double fnorm = 0.0;
        std::vector<int> active; // original indices of non-rattlers
        std::vector<int> rowptr, colind;
        std::vector<double> val;       // stressed Hessian
        std::vector<double> val_unst;  // unstressed Hessian (drop prestress term)
        std::vector<double> xi_shear, xi_bulk;
        // Bond-space compatibility matrix S: bond -> (nr_i, nr_j, rhat_x, rhat_y, rhat_z)
        struct Bond { int i, j; double rx, ry, rz; double sij, r, k; };
        std::vector<Bond> bonds;
    };

    ReducedState analyze_config(const std::vector<double>& x, bool need_unst = false) const {
        ReducedState st;
        const double halfL = 0.5 * L;
        std::vector<std::pair<int,int>> pairs;
        build_pairs(x, 0.01, pairs);

        std::vector<int> f_i, f_j;
        std::vector<double> f_dx, f_dy, f_dz, f_r, f_sij;
        double sum_rvp = 0.0, E = 0.0;
        std::vector<double> fvec(3 * N, 0.0);
        for (const auto& pr : pairs) {
            int i = pr.first, j = pr.second;
            double dx = pbc_d(x[3*i] - x[3*j], L, halfL);
            double dy = pbc_d(x[3*i+1] - x[3*j+1], L, halfL);
            double dz = pbc_d(x[3*i+2] - x[3*j+2], L, halfL);
            double sij = 0.5 * (sig[i] + sig[j]);
            double r2 = dx*dx + dy*dy + dz*dz;
            if (r2 >= sij * sij) continue;
            double r = std::sqrt(r2);
            double ov = 1.0 - r / sij;
            if (ov <= 0.0) continue;
            E += 0.5 * ov * ov;
            double fac = ov / (sij * r);
            fvec[3*i] += fac*dx; fvec[3*i+1] += fac*dy; fvec[3*i+2] += fac*dz;
            fvec[3*j] -= fac*dx; fvec[3*j+1] -= fac*dy; fvec[3*j+2] -= fac*dz;
            sum_rvp -= r * ov / sij;
            f_i.push_back(i); f_j.push_back(j);
            f_dx.push_back(dx); f_dy.push_back(dy); f_dz.push_back(dz);
            f_r.push_back(r); f_sij.push_back(sij);
        }
        st.p = -sum_rvp / (3.0 * vol);
        st.E_per_N = E / N;
        double fn2 = 0.0; for (double a : fvec) fn2 += a*a;
        st.fnorm = std::sqrt(fn2);

        // Iterative rattler removal (z_i < d + 1 = 4)
        std::vector<char> alive(N, 1);
        std::vector<int> z(N, 0);
        bool changed = true;
        while (changed) {
            changed = false;
            std::fill(z.begin(), z.end(), 0);
            for (size_t b = 0; b < f_i.size(); ++b) {
                int i = f_i[b], j = f_j[b];
                if (alive[i] && alive[j]) { z[i]++; z[j]++; }
            }
            for (int i = 0; i < N; ++i) {
                if (alive[i] && z[i] < 4) { alive[i] = 0; changed = true; }
            }
        }
        std::vector<int> map_id(N, -1);
        for (int i = 0; i < N; ++i) {
            if (alive[i]) { map_id[i] = int(st.active.size()); st.active.push_back(i); }
        }
        st.N_nr = int(st.active.size());
        if (st.N_nr < 8) return st;

        const int nr = st.N_nr;
        const int D = 3 * nr;
        st.xi_shear.assign(D, 0.0);
        st.xi_bulk.assign(D, 0.0);

        struct Blk { int j; std::array<double,9> Ks, Ku; };
        std::vector<std::vector<Blk>> off(nr);
        std::vector<std::array<double,9>> diag_s(nr), diag_u(nr);
        for (int i = 0; i < nr; ++i) { diag_s[i].fill(0.0); diag_u[i].fill(0.0); }

        double sum_r2vpp = 0.0, sum_rvp_nr = 0.0, sum_G = 0.0;
        for (size_t b = 0; b < f_i.size(); ++b) {
            int oi = f_i[b], oj = f_j[b];
            if (!alive[oi] || !alive[oj]) continue;
            int i = map_id[oi], j = map_id[oj];
            double dx = f_dx[b], dy = f_dy[b], dz = f_dz[b];
            double r = f_r[b], sij = f_sij[b];
            double r2 = r * r;
            double vpp = 1.0 / (sij * sij);
            double vpr = -(1.0 - r / sij) / (sij * r); // V'/r < 0
            double phi1_s = (vpp - vpr) / r2;
            double phi1_u = vpp / r2;
            double rvec[3] = {dx, dy, dz};
            std::array<double,9> Ks, Ku;
            for (int a = 0; a < 3; ++a) for (int c = 0; c < 3; ++c) {
                Ks[3*a+c] = phi1_s * rvec[a]*rvec[c] + ((a==c) ? vpr : 0.0);
                Ku[3*a+c] = phi1_u * rvec[a]*rvec[c];
                diag_s[i][3*a+c] += Ks[3*a+c]; diag_s[j][3*a+c] += Ks[3*a+c];
                diag_u[i][3*a+c] += Ku[3*a+c]; diag_u[j][3*a+c] += Ku[3*a+c];
            }
            off[i].push_back({j, Ks, Ku});
            off[j].push_back({i, Ks, Ku});
            st.bonds.push_back({i, j, dx/r, dy/r, dz/r, sij, r, vpp});

            sum_rvp_nr += r2 * vpr;
            sum_r2vpp += r2 * vpp;
            sum_G += phi1_s * (dx*dy)*(dx*dy) + vpr * dy*dy;
            for (int a = 0; a < 3; ++a) {
                double xs = phi1_s * dx * dy * rvec[a] + ((a == 0) ? vpr * dy : 0.0);
                st.xi_shear[3*i+a] += xs; st.xi_shear[3*j+a] -= xs;
                double xb = vpp * rvec[a];
                st.xi_bulk[3*i+a] += xb; st.xi_bulk[3*j+a] -= xb;
            }
        }
        st.N_b = int(st.bonds.size());
        st.Z_nr = 2.0 * double(st.N_b) / double(nr);
        st.dZ_raw = st.Z_nr - 6.0;
        st.dZ = st.Z_nr - 6.0 * (1.0 - 1.0 / double(nr));
        st.K_born = (sum_r2vpp - 2.0 * sum_rvp_nr) / (9.0 * vol);
        st.G_born = sum_G / vol;

        st.rowptr.assign(D + 1, 0);
        for (int i = 0; i < nr; ++i) {
            std::sort(off[i].begin(), off[i].end(), [](const Blk& a, const Blk& b){ return a.j < b.j; });
            for (int a = 0; a < 3; ++a) {
                st.rowptr[3*i+a] = int(st.val.size());
                bool pd = false;
                for (const auto& blk : off[i]) {
                    if (!pd && blk.j > i) {
                        for (int c = 0; c < 3; ++c) {
                            st.colind.push_back(3*i+c);
                            st.val.push_back(diag_s[i][3*a+c]);
                            if (need_unst) st.val_unst.push_back(diag_u[i][3*a+c]);
                        }
                        pd = true;
                    }
                    for (int c = 0; c < 3; ++c) {
                        st.colind.push_back(3*blk.j+c);
                        st.val.push_back(-blk.Ks[3*a+c]);
                        if (need_unst) st.val_unst.push_back(-blk.Ku[3*a+c]);
                    }
                }
                if (!pd) {
                    for (int c = 0; c < 3; ++c) {
                        st.colind.push_back(3*i+c);
                        st.val.push_back(diag_s[i][3*a+c]);
                        if (need_unst) st.val_unst.push_back(diag_u[i][3*a+c]);
                    }
                }
            }
        }
        st.rowptr[D] = int(st.val.size());
        return st;
    }

    static void matvec(int D, const std::vector<int>& rp, const std::vector<int>& ci,
                       const std::vector<double>& val, const double* x, double* y) {
        for (int r = 0; r < D; ++r) {
            double s = 0.0;
            for (int idx = rp[r]; idx < rp[r+1]; ++idx) s += val[idx] * x[ci[idx]];
            y[r] = s;
        }
    }

    static double nonaffine_dot(const ReducedState& st, const std::vector<double>& b, double tol = 1e-10) {
        const int nr = st.N_nr, D = 3 * nr;
        auto proj = [&](std::vector<double>& v) {
            double sx=0,sy=0,sz=0;
            for (int i=0;i<nr;++i){sx+=v[3*i];sy+=v[3*i+1];sz+=v[3*i+2];}
            sx/=nr;sy/=nr;sz/=nr;
            for (int i=0;i<nr;++i){v[3*i]-=sx;v[3*i+1]-=sy;v[3*i+2]-=sz;}
        };
        std::vector<double> invd(D, 1.0);
        for (int r = 0; r < D; ++r)
            for (int idx = st.rowptr[r]; idx < st.rowptr[r+1]; ++idx)
                if (st.colind[idx] == r && st.val[idx] > 1e-12) invd[r] = 1.0 / st.val[idx];
        std::vector<double> x(D, 0.0), r = b, z(D), pv(D), Ap(D);
        proj(r);
        double b2 = 0.0; for (double a : r) b2 += a*a;
        if (b2 == 0.0 || !std::isfinite(b2)) return 0.0;
        const double bnorm = std::sqrt(b2), invb = 1.0 / bnorm;
        for (int i = 0; i < D; ++i) r[i] *= invb;
        for (int i = 0; i < D; ++i) z[i] = invd[i] * r[i];
        proj(z); pv = z;
        double rz = 0.0; for (int i = 0; i < D; ++i) rz += r[i] * z[i];
        if (rz <= 0.0 || !std::isfinite(rz)) return std::numeric_limits<double>::quiet_NaN();
        for (int it = 0; it < 6000; ++it) {
            matvec(D, st.rowptr, st.colind, st.val, pv.data(), Ap.data());
            proj(Ap);
            double pAp = 0.0; for (int i = 0; i < D; ++i) pAp += pv[i] * Ap[i];
            if (pAp <= 0.0 || !std::isfinite(pAp)) return std::numeric_limits<double>::quiet_NaN();
            double alpha = rz / pAp, r2 = 0.0;
            for (int i = 0; i < D; ++i) { x[i] += alpha * pv[i]; r[i] -= alpha * Ap[i]; r2 += r[i]*r[i]; }
            if (std::sqrt(r2) < tol) break;
            for (int i = 0; i < D; ++i) z[i] = invd[i] * r[i];
            proj(z);
            double rz2 = 0.0; for (int i = 0; i < D; ++i) rz2 += r[i] * z[i];
            if (rz2 <= 0.0 || !std::isfinite(rz2)) break;
            double beta = rz2 / rz;
            for (int i = 0; i < D; ++i) pv[i] = z[i] + beta * pv[i];
            rz = rz2;
        }
        double ans = 0.0; for (int i = 0; i < D; ++i) ans += b[i] * (bnorm * x[i]);
        return ans;
    }

    // Solve dense lowest k eigenvalues of H (and optionally full spectrum for bond-space operator A = S M^{-1} S^T)
    static void eigs_dense(int D, const std::vector<int>& rp, const std::vector<int>& ci,
                           const std::vector<double>& val, int k_want,
                           std::vector<double>& evals, std::vector<std::vector<double>>& evecs) {
        std::vector<double> A(size_t(D) * D, 0.0);
        for (int r = 0; r < D; ++r)
            for (int idx = rp[r]; idx < rp[r+1]; ++idx)
                if (ci[idx] >= r) A[size_t(ci[idx]) * D + r] = val[idx];
        int il = 1, iu = std::min(k_want, D), m = 0, info = 0;
        double vl = 0, vu = 0, abstol = 0.0;
        std::vector<double> w(D), z(size_t(D) * iu);
        std::vector<int> isuppz(2 * std::max(1, iu));
        int lw = -1, liw = -1; double wq = 0; int iwq = 0;
        dsyevr_("V", "I", "U", &D, A.data(), &D, &vl, &vu, &il, &iu, &abstol,
                &m, w.data(), z.data(), &D, isuppz.data(), &wq, &lw, &iwq, &liw, &info);
        lw = int(wq) + 1; liw = iwq + 1;
        std::vector<double> work(lw); std::vector<int> iwork(liw);
        dsyevr_("V", "I", "U", &D, A.data(), &D, &vl, &vu, &il, &iu, &abstol,
                &m, w.data(), z.data(), &D, isuppz.data(), work.data(), &lw, iwork.data(), &liw, &info);
        if (info != 0) { std::cerr << "dsyevr info=" << info << "\n"; std::exit(1); }
        evals.assign(w.begin(), w.begin() + m);
        evecs.resize(m);
        for (int k = 0; k < m; ++k) evecs[k].assign(z.begin() + size_t(k)*D, z.begin() + size_t(k+1)*D);
    }

    // Thick-restart Lanczos on the subspace orthogonal to translations
    static void eigs_lanczos(int D, const std::vector<int>& rp, const std::vector<int>& ci,
                             const std::vector<double>& val, int k_want,
                             std::vector<double>& evals, std::vector<std::vector<double>>& evecs,
                             double tol = 1e-8, int max_restarts = 140) {
        const int nr = D / 3;
        const int m_sub = std::min(D - 3, std::max(k_want + 50, 2 * k_want));
        const int k_keep = std::min(m_sub - 15, k_want + 25);
        auto proj = [&](std::vector<double>& v) {
            double sx=0,sy=0,sz=0;
            for (int i=0;i<nr;++i){sx+=v[3*i];sy+=v[3*i+1];sz+=v[3*i+2];}
            sx/=nr;sy/=nr;sz/=nr;
            for (int i=0;i<nr;++i){v[3*i]-=sx;v[3*i+1]-=sy;v[3*i+2]-=sz;}
        };
        auto norm_v = [&](const std::vector<double>& v) { double s=0; for(double a:v) s+=a*a; return std::sqrt(s); };
        auto dot_v = [&](const std::vector<double>& a, const std::vector<double>& b) {
            double s=0; for(int i=0;i<D;++i) s+=a[i]*b[i]; return s;
        };
        std::mt19937_64 rng(9876543ULL);
        std::normal_distribution<double> nd(0.0, 1.0);
        std::vector<std::vector<double>> V(m_sub + 1, std::vector<double>(D, 0.0));
        std::vector<double> w(D, 0.0), T(size_t(m_sub) * m_sub, 0.0);
        for (int i = 0; i < D; ++i) V[0][i] = nd(rng);
        proj(V[0]); double n0 = norm_v(V[0]); for (int i = 0; i < D; ++i) V[0][i] /= n0;
        int start = 0;
        std::vector<double> rval(m_sub), rvec(size_t(m_sub) * m_sub);
        std::vector<int> isuppz(2 * m_sub);
        auto diag_T = [&]() {
            int sz = m_sub;
            std::vector<double> A(size_t(sz) * sz, 0.0);
            for (int c = 0; c < sz; ++c)
                for (int r = 0; r <= c; ++r) A[size_t(c)*sz + r] = T[size_t(c)*m_sub + r];
            int il=1, iu=sz, m=0, info=0, lw=-1, liw=-1; double vl=0, vu=0, ab=0, wq=0; int iwq=0;
            dsyevr_("V","A","U",&sz,A.data(),&sz,&vl,&vu,&il,&iu,&ab,&m,rval.data(),rvec.data(),&sz,isuppz.data(),&wq,&lw,&iwq,&liw,&info);
            lw=int(wq)+1; liw=iwq+1;
            std::vector<double> work(lw); std::vector<int> iwork(liw);
            dsyevr_("V","A","U",&sz,A.data(),&sz,&vl,&vu,&il,&iu,&ab,&m,rval.data(),rvec.data(),&sz,isuppz.data(),work.data(),&lw,iwork.data(),&liw,&info);
        };
        std::vector<std::vector<double>> V_new(k_keep, std::vector<double>(D));
        for (int rst = 0; rst < max_restarts; ++rst) {
            for (int j = start; j < m_sub; ++j) {
                matvec(D, rp, ci, val, V[j].data(), w.data());
                proj(w);
                if (rst > 0 && j == start) {
                    for (int pass = 0; pass < 2; ++pass)
                        for (int pi = 0; pi <= j; ++pi) {
                            double h = dot_v(V[pi], w);
                            if (pass == 0) {
                                if (pi < j) { T[size_t(j)*m_sub+pi] = h; T[size_t(pi)*m_sub+j] = h; }
                                else T[size_t(j)*m_sub+j] = h;
                            } else if (pi == j) T[size_t(j)*m_sub+j] += h;
                            for (int i = 0; i < D; ++i) w[i] -= h * V[pi][i];
                        }
                } else {
                    double alpha = dot_v(V[j], w);
                    T[size_t(j)*m_sub+j] = alpha;
                    for (int i = 0; i < D; ++i) w[i] -= alpha * V[j][i];
                    if (j > start) {
                        double bt = T[size_t(j)*m_sub+(j-1)];
                        for (int i = 0; i < D; ++i) w[i] -= bt * V[j-1][i];
                    }
                    for (int pass = 0; pass < 2; ++pass)
                        for (int pi = 0; pi <= j; ++pi) {
                            double h = dot_v(V[pi], w);
                            for (int i = 0; i < D; ++i) w[i] -= h * V[pi][i];
                            if (pass == 0 && pi == j) T[size_t(j)*m_sub+j] += h;
                        }
                }
                double bt = norm_v(w);
                if (bt < 1e-13) {
                    for (int i = 0; i < D; ++i) w[i] = nd(rng);
                    proj(w);
                    for (int pass = 0; pass < 2; ++pass)
                        for (int pi = 0; pi <= j; ++pi) {
                            double h = dot_v(V[pi], w);
                            for (int i = 0; i < D; ++i) w[i] -= h * V[pi][i];
                        }
                    bt = norm_v(w);
                    if (j + 1 < m_sub) {
                        for (int i = 0; i < D; ++i) V[j+1][i] = w[i]/bt;
                        T[size_t(j+1)*m_sub+j] = T[size_t(j)*m_sub+(j+1)] = 0.0;
                    } else w[0] = 0.0;
                    continue;
                }
                if (j + 1 < m_sub) {
                    for (int i = 0; i < D; ++i) V[j+1][i] = w[i]/bt;
                    T[size_t(j+1)*m_sub+j] = T[size_t(j)*m_sub+(j+1)] = bt;
                } else {
                    for (int i = 0; i < D; ++i) V[m_sub][i] = w[i]/bt;
                    w[0] = bt;
                }
            }
            double b_last = w[0];
            diag_T();
            int n_conv = 0;
            for (int k = 0; k < k_want; ++k) {
                double res = b_last * std::abs(rvec[size_t(k)*m_sub + (m_sub-1)]);
                if (res <= tol * std::max(1.0, std::abs(rval[k]))) n_conv++;
            }
            // The last restart returns the available Ritz pairs even if the tolerance was missed.
            if (n_conv >= k_want || rst == max_restarts - 1) {
                evals.resize(k_want); evecs.assign(k_want, std::vector<double>(D, 0.0));
                for (int k = 0; k < k_want; ++k) {
                    evals[k] = rval[k];
                    for (int c = 0; c < m_sub; ++c) {
                        double cf = rvec[size_t(k)*m_sub + c];
                        for (int i = 0; i < D; ++i) evecs[k][i] += cf * V[c][i];
                    }
                }
                return;
            }
            for (int k = 0; k < k_keep; ++k) {
                std::fill(V_new[k].begin(), V_new[k].end(), 0.0);
                for (int c = 0; c < m_sub; ++c) {
                    double cf = rvec[size_t(k)*m_sub + c];
                    for (int i = 0; i < D; ++i) V_new[k][i] += cf * V[c][i];
                }
                proj(V_new[k]); double nk = norm_v(V_new[k]);
                for (int i = 0; i < D; ++i) V_new[k][i] /= nk;
            }
            for (int k = 0; k < k_keep; ++k) V[k].swap(V_new[k]);
            proj(V[m_sub]);
            for (int pass = 0; pass < 2; ++pass)
                for (int k = 0; k < k_keep; ++k) {
                    double h = dot_v(V[k], V[m_sub]);
                    for (int i = 0; i < D; ++i) V[m_sub][i] -= h * V[k][i];
                }
            double nl = norm_v(V[m_sub]);
            for (int i = 0; i < D; ++i) V[m_sub][i] /= nl;
            V[k_keep] = V[m_sub];
            std::fill(T.begin(), T.end(), 0.0);
            for (int k = 0; k < k_keep; ++k) {
                T[size_t(k)*m_sub+k] = rval[k];
                double rk = b_last * rvec[size_t(k)*m_sub + (m_sub-1)];
                T[size_t(k_keep)*m_sub+k] = T[size_t(k)*m_sub+k_keep] = rk;
            }
            start = k_keep;
        }
    }

    // Exact bond-space operator A = S M^{-1} S^T top eigenvalues (for small N_nr <= 300)
    // Uses dual trick: nonzero eigenvalues of S M^{-1} S^T equal nonzero eigenvalues of
    // M^{-1/2} (S^T S) M^{-1/2} — even faster, full dsyevd of M (D x D) gives M^{-1},
    // then form B = S M^{-1} S^T (Nb x Nb) or dual C = M^{-1/2} S^T S M^{-1/2} (D x D, smaller!)
    static void bond_operator_top(const ReducedState& st, int k_top, std::vector<double>& top_evals,
                                  std::vector<double>& top_pr) {
        const int nr = st.N_nr, D = 3 * nr, Nb = st.N_b;
        std::vector<double> M(size_t(D) * D, 0.0);
        for (int r = 0; r < D; ++r)
            for (int idx = st.rowptr[r]; idx < st.rowptr[r+1]; ++idx)
                if (st.colind[idx] >= r) M[size_t(st.colind[idx]) * D + r] = st.val[idx];
        std::vector<double> w(D);
        int lw = -1, liw = -1, info = 0; double wq = 0; int iwq = 0;
        dsyevd_("V", "U", &D, M.data(), &D, w.data(), &wq, &lw, &iwq, &liw, &info);
        lw = int(wq) + 1; liw = iwq + 1;
        std::vector<double> work(lw); std::vector<int> iwork(liw);
        dsyevd_("V", "U", &D, M.data(), &D, w.data(), work.data(), &lw, iwork.data(), &liw, &info);
        if (info != 0 || w[3] <= 1e-12) return;

        // Form M^{-1/2} (D x D) in non-zero modes l=3..D-1, project S^T S:
        // Wait: (S M^{-1} S^T) share nonzero eigenvalues with U_nz^T (Lambda^{-1/2} U_nz^T (S^T S) U_nz Lambda^{-1/2})
        // Even simpler: compute K = S^T S (sparse!), apply to U_l/sqrt(w_l), form dense C (D-3 x D-3)
        // Build sparse CSR of S^T S directly from bonds (rhat * rhat^T on pairs!)
        int Dz = D - 3;
        std::vector<double> invsw(Dz);
        for (int l = 0; l < Dz; ++l) invsw[l] = 1.0 / std::sqrt(w[l + 3]);

        // Compute Y = (S * M^{-1/2})^T? Actually S is Nb x D with 6 nonzeros per row!
        // Compute (S * u_l) for each l=0..Dz-1? Wait: better, K = S^T S is same sparsity as H!
        // Build K blocks directly:
        struct Blk { int j; std::array<double,9> B; };
        std::vector<std::vector<Blk>> off(nr);
        std::vector<std::array<double,9>> diag(nr);
        for (int i = 0; i < nr; ++i) diag[i].fill(0.0);
        for (const auto& b : st.bonds) {
            double rv[3] = {b.rx, b.ry, b.rz};
            std::array<double,9> B;
            for (int a = 0; a < 3; ++a) for (int c = 0; c < 3; ++c) {
                B[3*a+c] = rv[a] * rv[c];
                diag[b.i][3*a+c] += B[3*a+c];
                diag[b.j][3*a+c] += B[3*a+c];
            }
            off[b.i].push_back({b.j, B});
            off[b.j].push_back({b.i, B});
        }
        // Compute W_col = K * U_nz (D x Dz), then C = Lambda^{-1/2} (U_nz^T W_col) Lambda^{-1/2}
        std::vector<double> KU(size_t(D) * Dz, 0.0);
        for (int l = 0; l < Dz; ++l) {
            const double* u = &M[size_t(l + 3) * D];
            double* ku = &KU[size_t(l) * D];
            for (int i = 0; i < nr; ++i) {
                for (int a = 0; a < 3; ++a) {
                    double s = 0.0;
                    for (int c = 0; c < 3; ++c) s += diag[i][3*a+c] * u[3*i+c];
                    for (const auto& blk : off[i])
                        for (int c = 0; c < 3; ++c) s -= blk.B[3*a+c] * u[3*blk.j+c];
                    ku[3*i+a] = s * invsw[l];
                }
            }
        }
        // Note C_{m,l} = invsw[m] * dot(U_{m+3}, KU_l) — actually for bond PR we only need top k_top eigenvectors!
        std::vector<double> C(size_t(Dz) * Dz, 0.0);
        for (int l = 0; l < Dz; ++l) {
            const double* ku = &KU[size_t(l) * D];
            for (int m = 0; m <= l; ++m) {
                const double* um = &M[size_t(m + 3) * D];
                double s = 0.0;
                for (int i = 0; i < D; ++i) s += um[i] * ku[i];
                C[size_t(l) * Dz + m] = invsw[m] * s;
            }
        }
        // Find top k_top eigenvalues of C (indices Dz - k_top + 1 .. Dz)
        int il = std::max(1, Dz - k_top + 1), iu = Dz, m_out = 0;
        double vl = 0, vu = 0, ab = 0;
        std::vector<double> cw(Dz), cz(size_t(Dz) * (iu - il + 1));
        std::vector<int> isuppz(2 * Dz);
        lw = -1; liw = -1;
        dsyevr_("V","I","U",&Dz,C.data(),&Dz,&vl,&vu,&il,&iu,&ab,&m_out,cw.data(),cz.data(),&Dz,isuppz.data(),&wq,&lw,&iwq,&liw,&info);
        lw = int(wq)+1; liw = iwq+1;
        work.resize(lw); iwork.resize(liw);
        dsyevr_("V","I","U",&Dz,C.data(),&Dz,&vl,&vu,&il,&iu,&ab,&m_out,cw.data(),cz.data(),&Dz,isuppz.data(),work.data(),&lw,iwork.data(),&liw,&info);

        top_evals.resize(m_out);
        top_pr.resize(m_out);
        std::vector<double> u_disp(D);
        for (int k = 0; k < m_out; ++k) {
            // Descending order
            int idx = m_out - 1 - k;
            double lam = cw[idx];
            top_evals[k] = lam;
            // Bond eigenvector: eta = S * M^{-1/2} * U_nz * c / sqrt(lam)
            std::fill(u_disp.begin(), u_disp.end(), 0.0);
            for (int l = 0; l < Dz; ++l) {
                double cf = cz[size_t(idx) * Dz + l] * invsw[l];
                const double* ul = &M[size_t(l + 3) * D];
                for (int i = 0; i < D; ++i) u_disp[i] += cf * ul[i];
            }
            double s2 = 0.0, s4 = 0.0;
            for (const auto& b : st.bonds) {
                double du = (u_disp[3*b.i] - u_disp[3*b.j]) * b.rx
                          + (u_disp[3*b.i+1] - u_disp[3*b.j+1]) * b.ry
                          + (u_disp[3*b.i+2] - u_disp[3*b.j+2]) * b.rz;
                double d2 = du * du;
                s2 += d2; s4 += d2 * d2;
            }
            top_pr[k] = (s4 > 0.0) ? (s2 * s2) / (double(Nb) * s4) : 0.0;
        }
    }

    // Generate packing at target pressure p_target (within rel_tol) via iterative phi scaling + FIRE
    bool make_packing_at_p(int N_, double p_target, uint64_t seed, std::vector<double>& x_out, double rel_tol = 2e-3) {
        std::mt19937_64 rng(seed);
        // Heuristic starting volume fraction. The pressure is subsequently measured and adjusted.
        double dphi_est = std::max(1e-4, std::min(0.45, 2.0 * std::sqrt(p_target)));
        double phi_J_guess = 0.648;
        double phi = phi_J_guess + dphi_est;
        init_phi(N_, phi, rng);
        double fn = 0.0;
        minimize_fire(pos, 1e-12, 40000, &fn);

        // Adaptive bisection / secant in (phi, sqrt(p))
        double phi_lo = -1.0, p_lo = -1.0, phi_hi = -1.0, p_hi = -1.0;
        for (int it = 0; it < 30; ++it) {
            std::vector<std::pair<int,int>> pairs;
            build_pairs(pos, 0.02, pairs);
            std::vector<double> f(3 * N);
            double p_cur = 0.0;
            energy_forces_pairs(pos, f, pairs, &p_cur);
            if (p_cur > 0.0 && std::abs(p_cur - p_target) / p_target < rel_tol && fn < 1e-10) {
                x_out = pos;
                return true;
            }
            if (p_cur < p_target) { phi_lo = current_phi(); p_lo = p_cur; }
            else { phi_hi = current_phi(); p_hi = p_cur; }

            double phi_next;
            if (phi_lo > 0 && phi_hi > 0 && p_lo > 0 && p_hi > p_lo) {
                // Damped interpolation in sqrt(p) vs phi for pressure targeting
                double s_lo = std::sqrt(p_lo), s_hi = std::sqrt(p_hi), s_t = std::sqrt(p_target);
                double frac = std::clamp((s_t - s_lo) / (s_hi - s_lo), 0.15, 0.85);
                phi_next = phi_lo + frac * (phi_hi - phi_lo);
            } else if (phi_lo > 0 && phi_hi > 0) {
                phi_next = 0.5 * (phi_lo + phi_hi);
            } else if (p_cur <= 1e-12) {
                phi_next = current_phi() + std::max(0.01, dphi_est);
            } else {
                // Initial search step before a usable bracket is available
                double r_s = std::sqrt(p_target / p_cur);
                double step = std::clamp((r_s - 1.0) * dphi_est, -0.05, 0.05);
                if (std::abs(step) < 1e-5) step = (p_cur < p_target ? 1e-4 : -1e-4);
                phi_next = current_phi() + step;
                if (phi_next < 0.55) phi_next = 0.55;
            }
            rescale_to_phi(phi_next);
            minimize_fire(pos, 1e-12, 40000, &fn);
            // Update dphi_est if bracketed
            if (phi_lo > 0 && phi_hi > 0) dphi_est = std::max(1e-5, phi_hi - phi_lo);
        }
        x_out = pos;
        return false;
    }
};

static double calc_pr(const std::vector<double>& v) {
    int n = int(v.size()) / 3;
    double s2 = 0.0, s4 = 0.0;
    for (int i = 0; i < n; ++i) {
        double d2 = v[3*i]*v[3*i] + v[3*i+1]*v[3*i+1] + v[3*i+2]*v[3*i+2];
        s2 += d2; s4 += d2 * d2;
    }
    return (s2 * s2) / (double(n) * s4);
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: jam3d run N p_target n_cfg k_modes do_bond seed out_prefix\n";
        return 1;
    }
    std::string mode = argv[1];
    if (mode == "run") {
        int N = std::stoi(argv[2]);
        double p_target = std::stod(argv[3]);
        int n_cfg = std::stoi(argv[4]);
        int k_modes = std::stoi(argv[5]);
        int do_bond = std::stoi(argv[6]);
        uint64_t seed = std::stoull(argv[7]);
        std::string out_prefix = argv[8];

        auto t0 = std::chrono::steady_clock::now();
        struct Out {
            std::string cfg_line;
            std::vector<std::string> mode_lines;
            std::vector<std::string> bond_lines;
            int kept = 0, fail_p = 0, unstable = 0;
        };
        std::vector<Out> outs(n_cfg);

        #pragma omp parallel for schedule(dynamic, 1)
        for (int cid = 0; cid < n_cfg; ++cid) {
            JamSystem sys;
            std::vector<double> x;
            bool ok = sys.make_packing_at_p(N, p_target, seed + 1000003ULL * uint64_t(cid + 1), x, 5e-3);
            if (!ok) { outs[cid].fail_p = 1; continue; }
            auto st = sys.analyze_config(x, false);
            if (st.N_nr < k_modes / 3 + 12 || st.fnorm > 1e-8) { outs[cid].fail_p = 1; continue; }

            double G_na = JamSystem::nonaffine_dot(st, st.xi_shear, 1e-10) / sys.vol;
            double K_na = JamSystem::nonaffine_dot(st, st.xi_bulk, 1e-10) / (9.0 * sys.vol);
            double G = st.G_born - G_na;
            double K = st.K_born - K_na;

            int D = 3 * st.N_nr;
            std::vector<double> evals;
            std::vector<std::vector<double>> evecs;
            int off = 0;
            if (st.N_nr <= 520) {
                JamSystem::eigs_dense(D, st.rowptr, st.colind, st.val, std::min(D, k_modes + 3), evals, evecs);
                off = 3;
            } else {
                JamSystem::eigs_lanczos(D, st.rowptr, st.colind, st.val, k_modes, evals, evecs, 1e-8, 160);
                off = 0;
            }
            double lam_min = evals[off];
            bool stable = (lam_min > 1e-10 && G > 1e-10 && K > 1e-10 && std::isfinite(G));
            if (!stable) { outs[cid].unstable = 1; }
            else outs[cid].kept = 1;

            std::ostringstream cs;
            cs << cid << "," << (stable ? 1 : 0) << "," << st.N_nr << "," << st.N_b
               << "," << std::setprecision(10) << sys.current_phi() << "," << st.p
               << "," << st.Z_nr << "," << st.dZ << "," << st.dZ_raw
               << "," << K << "," << G << "," << st.K_born << "," << st.G_born
               << "," << st.E_per_N << "," << st.fnorm << "," << lam_min << "\n";
            outs[cid].cfg_line = cs.str();

            if (stable) {
                int nk = std::min(k_modes, int(evals.size()) - off);
                for (int k = 0; k < nk; ++k) {
                    double omg = std::sqrt(evals[off + k]);
                    double pr = calc_pr(evecs[off + k]);
                    std::ostringstream ms;
                    ms << cid << "," << k << "," << std::setprecision(10) << omg
                       << "," << std::setprecision(7) << pr << "\n";
                    outs[cid].mode_lines.push_back(ms.str());
                }
                if (do_bond && st.N_nr <= 300) {
                    std::vector<double> bev, bpr;
                    JamSystem::bond_operator_top(st, 30, bev, bpr);
                    for (size_t k = 0; k < bev.size(); ++k) {
                        std::ostringstream bs;
                        bs << cid << "," << k << "," << std::setprecision(10) << bev[k]
                           << "," << std::setprecision(7) << bpr[k] << "\n";
                        outs[cid].bond_lines.push_back(bs.str());
                    }
                }
            }
        }

        std::ofstream fc(out_prefix + "_cfg.csv");
        fc << "cid,stable,N_nr,N_b,phi,p,Z_nr,dZ,dZ_raw,K,G,K_born,G_born,e_per_n,fnorm,lam_min\n";
        std::ofstream fm(out_prefix + "_modes.csv");
        fm << "cid,k,omega,pr\n";
        std::ofstream fb;
        if (do_bond) { fb.open(out_prefix + "_bond.csv"); fb << "cid,k,lam_A,pr_bond\n"; }
        int tk = 0, tf = 0, tu = 0;
        for (const auto& o : outs) {
            if (!o.cfg_line.empty()) fc << o.cfg_line;
            for (const auto& s : o.mode_lines) fm << s;
            if (do_bond) for (const auto& s : o.bond_lines) fb << s;
            tk += o.kept; tf += o.fail_p; tu += o.unstable;
        }
        auto t1 = std::chrono::steady_clock::now();
        std::cout << "JAM DONE N=" << N << " p=" << p_target << " kept=" << tk
                  << " unstable=" << tu << " fail_p=" << tf
                  << " wall_s=" << std::chrono::duration<double>(t1 - t0).count() << "\n";
    }
    return 0;
}
