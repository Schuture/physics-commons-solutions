// Fast Matrix-Free Lanczos ED for 3-orbital Cu-O Hubbard model (Cu4O8, Cu8O16).
// Exact match to Kung et al., arXiv:1408.6231 Eq. (1) in the hole representation:
//   H = -t_pd sum(d^dag c + hc) - s*t' sum_{(-1,1,0)}(c^dag c + hc)
//       - s*t_110 sum_{(1,1,0)}(c^dag c + hc) + Delta sum n_p
//       + U_dd sum n_du n_dd + U_pp sum n_pu n_pd + V_pd sum_<dp> n_d n_p
//   s = +1: Kung direct (-t_pp, 0-flux triangle for holes).
//   s = -1: Weber reversed (+t_pp, pi-flux triangle for holes).
// Current operator (matching +dH'/dphi_pd at phi=0, hbar=1):
//   j_{a<-b} = i * (h_{ab} a^dag b - h_{ab}^* b^dag a).
//
// Compile: g++ -O3 -march=native -fopenmp submission/PC-008263/ed_kagome.cpp -o ed_kagome
// Run:     OMP_NUM_THREADS=2 ./ed_kagome cluster(4|8) t_pd t_prime t_110 s_oo dphi Delta U_dd U_pp V_pd [mode] [k_idx] [verbose] [max_it] [tol]
// Modes:   gs | corr (q=0 S_ThetaII + chi_dphi) | full (adds real-space <j_kd(r) j_4(0)> + chi_dphi) | kscan (prints all distinct k)

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
#include <omp.h>

using cd = std::complex<double>;

struct Cluster {
    int Nc, Norb, T1x, T1y, T2x, T2y;
    std::vector<int> rx, ry, trans_cell, inv_t;
    std::vector<double> kx_list, ky_list;

    int find_cell(int x, int y) const {
        int det = T1x * T2y - T1y * T2x;
        for (int c = 0; c < Nc; ++c) {
            int dx = x - rx[c], dy = y - ry[c];
            if ((dx * T2y - dy * T2x) % det == 0 && (T1x * dy - T1y * dx) % det == 0) return c;
        }
        std::cerr << "Cell not found: (" << x << "," << y << ")\n";
        std::exit(1);
    }

    void init(int t1x, int t1y, int t2x, int t2y) {
        T1x = t1x; T1y = t1y; T2x = t2x; T2y = t2y;
        int d = T1x * T2y - T1y * T2x;
        Nc = std::abs(d);
        Norb = 3 * Nc;
        int bound = std::max({std::abs(T1x), std::abs(T1y), std::abs(T2x), std::abs(T2y)}) + 2;
        for (int x = -bound; x <= bound; ++x)
            for (int y = -bound; y <= bound; ++y) {
                bool dup = false;
                for (size_t c = 0; c < rx.size(); ++c) {
                    int dx = x - rx[c], dy = y - ry[c];
                    if ((dx * T2y - dy * T2x) % d == 0 && (T1x * dy - T1y * dx) % d == 0) { dup = true; break; }
                }
                if (!dup) { rx.push_back(x); ry.push_back(y); }
            }
        for (int c = 0; c < Nc; ++c) {
            int bx = rx[c], by = ry[c], bd = bx * bx + by * by;
            for (int a = -2; a <= 2; ++a)
                for (int b = -2; b <= 2; ++b) {
                    int nx = rx[c] + a * T1x + b * T2x, ny = ry[c] + a * T1y + b * T2y;
                    int nd = nx * nx + ny * ny;
                    if (nd < bd || (nd == bd && (nx > bx || (nx == bx && ny > by)))) { bx = nx; by = ny; bd = nd; }
                }
            rx[c] = bx; ry[c] = by;
        }
        for (int c = 0; c < Nc; ++c) if (rx[c] == 0 && ry[c] == 0) { std::swap(rx[0], rx[c]); std::swap(ry[0], ry[c]); break; }

        trans_cell.assign(Nc * Nc, 0);
        inv_t.assign(Nc, 0);
        for (int t = 0; t < Nc; ++t) {
            for (int c = 0; c < Nc; ++c) trans_cell[t * Nc + c] = find_cell(rx[c] + rx[t], ry[c] + ry[t]);
            inv_t[t] = find_cell(-rx[t], -ry[t]);
        }

        const double PI = std::acos(-1.0);
        double b1x = 2.0 * PI * T2y / d, b1y = -2.0 * PI * T2x / d;
        double b2x = -2.0 * PI * T1y / d, b2y = 2.0 * PI * T1x / d;
        auto wrap = [&](double k) {
            while (k > PI + 1e-9) k -= 2.0 * PI;
            while (k <= -PI + 1e-9) k += 2.0 * PI;
            return k;
        };
        for (int m1 = 0; m1 < Nc; ++m1)
            for (int m2 = 0; m2 < Nc; ++m2) {
                double kx = wrap(m1 * b1x + m2 * b2x), ky = wrap(m1 * b1y + m2 * b2y);
                bool dup = false;
                for (size_t i = 0; i < kx_list.size(); ++i)
                    if (std::abs(wrap(kx - kx_list[i])) < 1e-8 && std::abs(wrap(ky - ky_list[i])) < 1e-8) { dup = true; break; }
                if (!dup) { kx_list.push_back(kx); ky_list.push_back(ky); }
            }
    }
    bool is_tri_k(int ki) const {
        const double PI = std::acos(-1.0);
        auto ok = [&](double k) { return std::abs(k) < 1e-8 || std::abs(std::abs(k) - PI) < 1e-8; };
        return ok(kx_list[ki]) && ok(ky_list[ki]);
    }
    int find_neg_k(int ki) const {
        const double PI = std::acos(-1.0);
        auto wrap = [&](double k) {
            while (k > PI + 1e-9) k -= 2.0 * PI;
            while (k <= -PI + 1e-9) k += 2.0 * PI;
            return k;
        };
        for (int j = 0; j < Nc; ++j)
            if (std::abs(wrap(kx_list[j] + kx_list[ki])) < 1e-7 && std::abs(wrap(ky_list[j] + ky_list[ki])) < 1e-7) return j;
        return ki;
    }
};

struct Bond { int a, b; cd h; int kind, cell; };

std::vector<Bond> build_bonds(const Cluster& cl, double t_pd, double t_prime, double t_110, int s_oo, double dphi) {
    std::vector<Bond> bonds;
    cd e_pd = std::exp(cd(0.0, dphi / 3.0));
    cd e_pp = std::exp(cd(0.0, dphi / 3.0));
    for (int c = 0; c < cl.Nc; ++c) {
        int d = 3 * c, px = 3 * c + 1, py = 3 * c + 2;
        int cxm = cl.find_cell(cl.rx[c] - 1, cl.ry[c]);
        int cym = cl.find_cell(cl.rx[c], cl.ry[c] - 1);
        bonds.push_back({px, d, -t_pd * e_pd, 0, c});
        bonds.push_back({3 * cxm + 1, d, -t_pd * e_pd, 1, c});
        bonds.push_back({d, py, -t_pd * e_pd, 2, c});
        bonds.push_back({d, 3 * cym + 2, -t_pd * e_pd, 3, c});
        if (std::abs(t_prime) > 0.0) {
            bonds.push_back({py, px, -s_oo * t_prime * e_pp, 4, c});
            bonds.push_back({3 * cym + 2, 3 * cxm + 1, -s_oo * t_prime * e_pp, 5, c});
        }
        if (std::abs(t_110) > 0.0) {
            bonds.push_back({3 * cym + 2, px, -s_oo * t_110, 6, c});
            bonds.push_back({py, 3 * cxm + 1, -s_oo * t_110, 7, c});
        }
    }
    return bonds;
}

inline int hop_sign(uint32_t mask, int from, int to) {
    int lo = std::min(from, to), hi = std::max(from, to);
    return (__builtin_popcount(mask & (((1u << hi) - 1u) & ~((1u << (lo + 1)) - 1u))) & 1) ? -1 : 1;
}

inline uint32_t translate_mask(const Cluster& cl, int t, uint32_t mask, int& sgn) {
    int pos[16], n = 0;
    uint32_t m = mask, out = 0;
    while (m) {
        int bit = __builtin_ctz(m); m &= m - 1;
        int nb = 3 * cl.trans_cell[t * cl.Nc + (bit / 3)] + (bit % 3);
        pos[n++] = nb; out |= (1u << nb);
    }
    int inv = 0;
    for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) if (pos[i] > pos[j]) ++inv;
    sgn = (inv & 1) ? -1 : 1;
    return out;
}

std::vector<uint32_t> gen_masks(int M, int N) {
    std::vector<uint32_t> res;
    uint32_t x = (1u << N) - 1u, limit = 1u << M;
    while (x < limit) {
        res.push_back(x);
        uint32_t c = x & -x, r = x + c;
        x = (((r ^ x) >> 2) / c) | r;
    }
    return res;
}

inline cd my_conj(cd z) { return std::conj(z); }
inline double my_conj(double z) { return z; }
template <typename S> S from_cd(cd z);
template <> cd from_cd<cd>(cd z) { return z; }
template <> double from_cd<double>(cd z) { return std::real(z); }

template <typename Scalar>
struct EDSystem {
    const Cluster& cl;
    int Nup, Ndn, ki, Nup_orb, Ndn_all;
    double kx, ky, Delta, U_dd, U_pp, V_pd;
    uint64_t dim;
    uint32_t all_d_mask, all_p_mask;
    std::vector<uint32_t> up_masks, dn_masks, up_orb_rep, d_mask_orb, p_mask_orb, nbr_of_d;
    std::vector<int> up_to_orb, up_to_shift, up_to_eta, dn_trans_dst;
    std::vector<int8_t> dn_trans_sgn;
    std::vector<double> e_up, e_dn;
    std::vector<int> dn_hop_off, dn_hop_dst, up_hop_off, up_hop_dst, up_hop_t;
    std::vector<Scalar> dn_hop_amp, up_hop_amp;
    std::vector<Bond> bonds;

    int find_dn(uint32_t m) const { return (int)(std::lower_bound(dn_masks.begin(), dn_masks.end(), m) - dn_masks.begin()); }
    int find_up(uint32_t m) const { return (int)(std::lower_bound(up_masks.begin(), up_masks.end(), m) - up_masks.begin()); }

    EDSystem(const Cluster& c, int nup, int ndn, int kidx,
             double t_pd, double t_prime, double t_110, int s_oo, double dphi,
             double delta, double udd, double upp, double vpd)
        : cl(c), Nup(nup), Ndn(ndn), ki(kidx), kx(c.kx_list[kidx]), ky(c.ky_list[kidx]),
          Delta(delta), U_dd(udd), U_pp(upp), V_pd(vpd) {
        up_masks = gen_masks(cl.Norb, Nup);
        dn_masks = gen_masks(cl.Norb, Ndn);
        Ndn_all = (int)dn_masks.size();
        all_d_mask = all_p_mask = 0;
        nbr_of_d.assign(cl.Nc, 0);
        for (int i = 0; i < cl.Nc; ++i) {
            all_d_mask |= (1u << (3 * i));
            all_p_mask |= (1u << (3 * i + 1)) | (1u << (3 * i + 2));
            int cxm = cl.find_cell(cl.rx[i] - 1, cl.ry[i]);
            int cym = cl.find_cell(cl.rx[i], cl.ry[i] - 1);
            nbr_of_d[i] = (1u << (3 * i + 1)) | (1u << (3 * cxm + 1)) | (1u << (3 * i + 2)) | (1u << (3 * cym + 2));
        }
        int Nup_all = (int)up_masks.size();
        up_to_orb.assign(Nup_all, -1); up_to_shift.assign(Nup_all, 0); up_to_eta.assign(Nup_all, 1);
        for (int u = 0; u < Nup_all; ++u) {
            if (up_to_orb[u] != -1) continue;
            int orb = (int)up_orb_rep.size();
            uint32_t u0 = up_masks[u]; up_orb_rep.push_back(u0);
            int sz = 0;
            for (int t = 0; t < cl.Nc; ++t) {
                int eta; uint32_t ut = translate_mask(cl, t, u0, eta);
                int idx = find_up(ut);
                if (up_to_orb[idx] == -1) { up_to_orb[idx] = orb; up_to_shift[idx] = t; up_to_eta[idx] = eta; ++sz; }
            }
            if (sz != cl.Nc) { std::cerr << "ERROR: nontrivial stabilizer\n"; std::exit(1); }
        }
        Nup_orb = (int)up_orb_rep.size();
        dim = (uint64_t)Nup_orb * (uint64_t)Ndn_all;
        dn_trans_dst.assign((size_t)cl.Nc * Ndn_all, 0);
        dn_trans_sgn.assign((size_t)cl.Nc * Ndn_all, 1);
        for (int t = 0; t < cl.Nc; ++t)
            for (int d = 0; d < Ndn_all; ++d) {
                int eta; uint32_t dt = translate_mask(cl, t, dn_masks[d], eta);
                dn_trans_dst[(size_t)t * Ndn_all + d] = find_dn(dt);
                dn_trans_sgn[(size_t)t * Ndn_all + d] = (int8_t)eta;
            }
        e_up.assign(Nup_orb, 0.0); d_mask_orb.assign(Nup_orb, 0); p_mask_orb.assign(Nup_orb, 0);
        for (int o = 0; o < Nup_orb; ++o) {
            uint32_t u = up_orb_rep[o];
            d_mask_orb[o] = u & all_d_mask; p_mask_orb[o] = u & all_p_mask;
            double e = Delta * __builtin_popcount(p_mask_orb[o]);
            for (int i = 0; i < cl.Nc; ++i) if ((u >> (3 * i)) & 1u) e += V_pd * __builtin_popcount(u & nbr_of_d[i]);
            e_up[o] = e;
        }
        e_dn.assign(Ndn_all, 0.0);
        for (int d = 0; d < Ndn_all; ++d) {
            uint32_t m = dn_masks[d];
            double e = Delta * __builtin_popcount(m & all_p_mask);
            for (int i = 0; i < cl.Nc; ++i) if ((m >> (3 * i)) & 1u) e += V_pd * __builtin_popcount(m & nbr_of_d[i]);
            e_dn[d] = e;
        }
        bonds = build_bonds(cl, t_pd, t_prime, t_110, s_oo, dphi);
        dn_hop_off.assign(Ndn_all + 1, 0);
        for (int d = 0; d < Ndn_all; ++d) {
            uint32_t m = dn_masks[d];
            for (const auto& bd : bonds) {
                if (((m >> bd.b) & 1u) && !((m >> bd.a) & 1u)) {
                    dn_hop_dst.push_back(find_dn(m ^ (1u << bd.b) ^ (1u << bd.a)));
                    dn_hop_amp.push_back(my_conj(from_cd<Scalar>(bd.h * (double)hop_sign(m, bd.b, bd.a))));
                }
                if (((m >> bd.a) & 1u) && !((m >> bd.b) & 1u)) {
                    dn_hop_dst.push_back(find_dn(m ^ (1u << bd.a) ^ (1u << bd.b)));
                    dn_hop_amp.push_back(my_conj(from_cd<Scalar>(std::conj(bd.h) * (double)hop_sign(m, bd.a, bd.b))));
                }
            }
            dn_hop_off[d + 1] = (int)dn_hop_dst.size();
        }
        up_hop_off.assign(Nup_orb + 1, 0);
        for (int o = 0; o < Nup_orb; ++o) {
            uint32_t m = up_orb_rep[o];
            for (const auto& bd : bonds) {
                auto add_h = [&](int from, int to, cd hamp) {
                    if (((m >> from) & 1u) && !((m >> to) & 1u)) {
                        uint32_t m2 = m ^ (1u << from) ^ (1u << to);
                        int sgn = hop_sign(m, from, to);
                        int idx = find_up(m2), dst_o = up_to_orb[idx], tsh = up_to_shift[idx], eta_u = up_to_eta[idx];
                        cd ph = std::exp(cd(0.0, kx * cl.rx[tsh] + ky * cl.ry[tsh]));
                        up_hop_dst.push_back(dst_o);
                        up_hop_t.push_back(cl.inv_t[tsh]);
                        up_hop_amp.push_back(my_conj(from_cd<Scalar>(hamp * (double)(sgn * eta_u) * ph)));
                    }
                };
                add_h(bd.b, bd.a, bd.h);
                add_h(bd.a, bd.b, std::conj(bd.h));
            }
            up_hop_off[o + 1] = (int)up_hop_dst.size();
        }
    }

    void fill_biased_init(Scalar* v) const {
        const double udd = U_dd, upp = U_pp, vpd = V_pd;
        const int Ndn_a = Ndn_all;
        #pragma omp parallel for schedule(static)
        for (int o = 0; o < Nup_orb; ++o) {
            uint64_t rng = 987654321ULL + 1000003ULL * (uint64_t)(o + 1) + 10007ULL * (uint64_t)(ki + 1);
            uint64_t base = (uint64_t)o * Ndn_a;
            uint32_t ud = d_mask_orb[o], up = p_mask_orb[o];
            double eu = e_up[o];
            uint32_t u_d_nbr[8]; int n_ud = 0;
            uint32_t tmp = ud;
            while (tmp) { int bit = __builtin_ctz(tmp); tmp &= tmp - 1; u_d_nbr[n_ud++] = nbr_of_d[bit / 3]; }
            for (int d = 0; d < Ndn_a; ++d) {
                rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
                double r = (double)(rng & 0xFFFFFFULL) / 8388608.0 - 1.0;
                uint32_t dm = dn_masks[d];
                double ed = eu + e_dn[d];
                uint32_t bd = ud & dm, bp = up & dm;
                if (bd) ed += udd * __builtin_popcount(bd);
                if (bp) ed += upp * __builtin_popcount(bp);
                int vc = 0;
                for (int j = 0; j < n_ud; ++j) vc += __builtin_popcount(dm & u_d_nbr[j]);
                uint32_t dmd = dm & all_d_mask;
                while (dmd) { int bit = __builtin_ctz(dmd); dmd &= dmd - 1; vc += __builtin_popcount(up & nbr_of_d[bit / 3]); }
                double wt = std::exp(-0.12 * (ed + vpd * vc));
                v[base + d] = Scalar(r * wt);
            }
        }
    }

    void matvec(const Scalar* v, Scalar* w) const {
        const double udd = U_dd, upp = U_pp, vpd = V_pd;
        const int Ndn_a = Ndn_all;
        #pragma omp parallel for schedule(static)
        for (int o = 0; o < Nup_orb; ++o) {
            uint64_t base = (uint64_t)o * Ndn_a;
            Scalar* wo = w + base;
            const Scalar* vo = v + base;
            uint32_t ud = d_mask_orb[o], up = p_mask_orb[o];
            double eu = e_up[o];
            uint32_t u_d_nbr[8]; int n_ud = 0;
            uint32_t tmp = ud;
            while (tmp) { int bit = __builtin_ctz(tmp); tmp &= tmp - 1; u_d_nbr[n_ud++] = nbr_of_d[bit / 3]; }
            for (int d = 0; d < Ndn_a; ++d) {
                uint32_t dm = dn_masks[d];
                double ed = eu + e_dn[d];
                uint32_t bd = ud & dm, bp = up & dm;
                if (bd) ed += udd * __builtin_popcount(bd);
                if (bp) ed += upp * __builtin_popcount(bp);
                int vc = 0;
                for (int j = 0; j < n_ud; ++j) vc += __builtin_popcount(dm & u_d_nbr[j]);
                uint32_t dmd = dm & all_d_mask;
                while (dmd) { int bit = __builtin_ctz(dmd); dmd &= dmd - 1; vc += __builtin_popcount(up & nbr_of_d[bit / 3]); }
                Scalar acc = (ed + vpd * vc) * vo[d];
                for (int j = dn_hop_off[d]; j < dn_hop_off[d + 1]; ++j) acc += dn_hop_amp[j] * vo[dn_hop_dst[j]];
                wo[d] = acc;
            }
            for (int j = up_hop_off[o]; j < up_hop_off[o + 1]; ++j) {
                Scalar cj = up_hop_amp[j];
                const Scalar* vd = v + (uint64_t)up_hop_dst[j] * Ndn_a;
                const int* tdst = dn_trans_dst.data() + (size_t)up_hop_t[j] * Ndn_a;
                const int8_t* tsgn = dn_trans_sgn.data() + (size_t)up_hop_t[j] * Ndn_a;
                for (int d = 0; d < Ndn_a; ++d) wo[d] += (cj * (double)tsgn[d]) * vd[tdst[d]];
            }
        }
    }

    double solve_gs(std::vector<Scalar>& gs, int max_it = 110, double tol = 1e-6, bool need_vec = true,
                    const Scalar* init_vec = nullptr, bool verbose = false, double* out_res = nullptr) const {
        auto t0 = std::chrono::steady_clock::now();
        std::vector<Scalar> v0(dim), v1(dim), w(dim);
        if (init_vec) {
            #pragma omp parallel for schedule(static)
            for (uint64_t i = 0; i < dim; ++i) v1[i] = init_vec[i];
        } else {
            fill_biased_init(v1.data());
        }
        double nrm = 0.0;
        #pragma omp parallel for reduction(+:nrm) schedule(static)
        for (uint64_t i = 0; i < dim; ++i) nrm += std::norm(v1[i]);
        double inv = 1.0 / std::sqrt(nrm);
        #pragma omp parallel for schedule(static)
        for (uint64_t i = 0; i < dim; ++i) v1[i] *= inv;

        std::vector<double> alpha, beta, ritz_vec;
        double e_prev = 1e9, e_cur = 1e9, last_res = 1e9;
        int n_it = 0;
        for (int it = 0; it < max_it; ++it) {
            matvec(v1.data(), w.data());
            double a = 0.0;
            #pragma omp parallel for reduction(+:a) schedule(static)
            for (uint64_t i = 0; i < dim; ++i) a += std::real(my_conj(v1[i]) * w[i]);
            alpha.push_back(a);
            double bprev = (it > 0) ? beta.back() : 0.0;
            double b2 = 0.0;
            #pragma omp parallel for reduction(+:b2) schedule(static)
            for (uint64_t i = 0; i < dim; ++i) {
                Scalar wi = w[i] - a * v1[i] - (it > 0 ? bprev * v0[i] : Scalar(0));
                w[i] = wi; b2 += std::norm(wi);
            }
            double b = std::sqrt(b2);
            n_it = it + 1;
            if (it >= 5 && (it % 4 == 0 || b < 1e-12 || it == max_it - 1)) {
                int m = n_it;
                std::vector<double> d = alpha, e(beta.begin(), beta.end()); e.push_back(0.0);
                std::vector<double> z((size_t)m * m, 0.0);
                for (int i = 0; i < m; ++i) z[i * m + i] = 1.0;
                for (int l = 0; l < m; ++l) {
                    int iter = 0;
                    while (true) {
                        int mm = l;
                        for (; mm < m - 1; ++mm) { double dd = std::abs(d[mm]) + std::abs(d[mm + 1]); if (std::abs(e[mm]) + dd == dd) break; }
                        if (mm == l || ++iter > 100) break;
                        double g = (d[l + 1] - d[l]) / (2.0 * e[l]), r = std::hypot(g, 1.0);
                        g = d[mm] - d[l] + e[l] / (g + std::copysign(r, g));
                        double s = 1.0, c = 1.0, p = 0.0; int i;
                        for (i = mm - 1; i >= l; --i) {
                            double f = s * e[i], bb = c * e[i]; r = std::hypot(f, g); e[i + 1] = r;
                            if (r == 0.0) { d[i + 1] -= p; e[mm] = 0.0; break; }
                            s = f / r; c = g / r; g = d[i + 1] - p; r = (d[i] - g) * s + 2.0 * c * bb; p = s * r;
                            d[i + 1] = g + p; g = c * r - bb;
                            for (int k = 0; k < m; ++k) { double zk = z[k * m + i + 1]; z[k * m + i + 1] = s * z[k * m + i] + c * zk; z[k * m + i] = c * z[k * m + i] - s * zk; }
                        }
                        if (r == 0.0 && i >= l) continue;
                        d[l] -= p; e[l] = g; e[mm] = 0.0;
                    }
                }
                int best = 0; for (int i = 1; i < m; ++i) if (d[i] < d[best]) best = i;
                e_cur = d[best]; ritz_vec.assign(m, 0.0);
                for (int i = 0; i < m; ++i) ritz_vec[i] = z[i * m + best];
                double res = std::abs(b * ritz_vec[m - 1]);
                last_res = res;
                if (verbose) {
                    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                    std::printf("    [it=%3d t=%5.1fs] E=%.9f res=%.2e\n", m, dt, e_cur, res); std::fflush(stdout);
                }
                if (res < tol && std::abs(e_cur - e_prev) < tol) break;
                e_prev = e_cur;
            }
            if (b < 1e-12) { last_res = 0.0; break; }
            beta.push_back(b);
            double invb = 1.0 / b;
            #pragma omp parallel for schedule(static)
            for (uint64_t i = 0; i < dim; ++i) { v0[i] = v1[i]; v1[i] = w[i] * invb; }
        }
        if (out_res) *out_res = last_res;
        if (!need_vec) return e_cur;

        gs.assign(dim, Scalar(0));
        if (init_vec) {
            #pragma omp parallel for schedule(static)
            for (uint64_t i = 0; i < dim; ++i) v1[i] = init_vec[i];
        } else {
            fill_biased_init(v1.data());
        }
        nrm = 0.0;
        #pragma omp parallel for reduction(+:nrm) schedule(static)
        for (uint64_t i = 0; i < dim; ++i) nrm += std::norm(v1[i]);
        inv = 1.0 / std::sqrt(nrm);
        #pragma omp parallel for schedule(static)
        for (uint64_t i = 0; i < dim; ++i) { v1[i] *= inv; v0[i] = Scalar(0); }
        for (int it = 0; it < n_it; ++it) {
            double c = ritz_vec[it];
            #pragma omp parallel for schedule(static)
            for (uint64_t i = 0; i < dim; ++i) gs[i] += c * v1[i];
            if (it == n_it - 1) break;
            matvec(v1.data(), w.data());
            double a = alpha[it], bprev = (it > 0) ? beta[it - 1] : 0.0, invb = 1.0 / beta[it];
            #pragma omp parallel for schedule(static)
            for (uint64_t i = 0; i < dim; ++i) {
                Scalar wi = (w[i] - a * v1[i] - (it > 0 ? bprev * v0[i] : Scalar(0))) * invb;
                v0[i] = v1[i]; v1[i] = wi;
            }
        }
        nrm = 0.0;
        #pragma omp parallel for reduction(+:nrm) schedule(static)
        for (uint64_t i = 0; i < dim; ++i) nrm += std::norm(gs[i]);
        inv = 1.0 / std::sqrt(nrm);
        #pragma omp parallel for schedule(static)
        for (uint64_t i = 0; i < dim; ++i) gs[i] *= inv;
        return e_cur;
    }

    double solve_gs_restarted(std::vector<Scalar>& gs, int max_it = 70, double tol = 1e-5,
                              int max_restarts = 3, bool verbose = false, double* out_res = nullptr) const {
        double e = solve_gs(gs, max_it, tol, true, nullptr, verbose, out_res);
        for (int r = 0; r < max_restarts && out_res && *out_res > tol; ++r) {
            if (verbose) {
                std::printf("  [restart %d: prev res=%.2e > tol=%.2e]\n", r + 1, *out_res, tol);
                std::fflush(stdout);
            }
            std::vector<Scalar> prev = std::move(gs);
            e = solve_gs(gs, max_it, tol, true, prev.data(), verbose, out_res);
        }
        return e;
    }

    void measure_densities(const Scalar* v, double& nd, double& np_, double& dd, double& pp) const {
        double sd = 0, sp = 0, sdd = 0, spp = 0;
        #pragma omp parallel for reduction(+:sd,sp,sdd,spp) schedule(static)
        for (int o = 0; o < Nup_orb; ++o) {
            uint64_t base = (uint64_t)o * Ndn_all;
            uint32_t ud = d_mask_orb[o], up = p_mask_orb[o];
            int nud = __builtin_popcount(ud), nup = __builtin_popcount(up);
            for (int d = 0; d < Ndn_all; ++d) {
                double p = std::norm(v[base + d]); uint32_t dm = dn_masks[d];
                sd += p * (nud + __builtin_popcount(dm & all_d_mask));
                sp += p * (nup + __builtin_popcount(dm & all_p_mask));
                sdd += p * __builtin_popcount(ud & dm);
                spp += p * __builtin_popcount(up & dm);
            }
        }
        nd = sd / cl.Nc; np_ = sp / cl.Nc; dd = sdd / cl.Nc; pp = spp / cl.Nc;
    }

    void apply_bond_q(const Scalar* v, cd* w, int kind, double qx, double qy, double extra_scale = 1.0) const {
        const int Ndn_a = Ndn_all;
        std::vector<Bond> kb;
        for (const auto& bd : bonds) if (bd.kind == kind) kb.push_back(bd);
        std::vector<int> d_off(Ndn_a + 1, 0), d_dst; std::vector<cd> d_amp;
        for (int d = 0; d < Ndn_a; ++d) {
            uint32_t m = dn_masks[d];
            for (const auto& bd : kb) {
                cd eqp = std::exp(cd(0.0, +(qx * cl.rx[bd.cell] + qy * cl.ry[bd.cell]))) * extra_scale;
                cd g_ab = cd(0.0, +1.0) * bd.h * eqp, g_ba = cd(0.0, -1.0) * std::conj(bd.h) * eqp;
                if (((m >> bd.b) & 1u) && !((m >> bd.a) & 1u)) {
                    d_dst.push_back(find_dn(m ^ (1u << bd.b) ^ (1u << bd.a))); d_amp.push_back(std::conj(g_ab * (double)hop_sign(m, bd.b, bd.a)));
                }
                if (((m >> bd.a) & 1u) && !((m >> bd.b) & 1u)) {
                    d_dst.push_back(find_dn(m ^ (1u << bd.a) ^ (1u << bd.b))); d_amp.push_back(std::conj(g_ba * (double)hop_sign(m, bd.a, bd.b)));
                }
            }
            d_off[d + 1] = (int)d_dst.size();
        }
        std::vector<int> u_off(Nup_orb + 1, 0), u_dst, u_t; std::vector<cd> u_amp;
        for (int o = 0; o < Nup_orb; ++o) {
            uint32_t m = up_orb_rep[o];
            for (const auto& bd : kb) {
                cd eqp = std::exp(cd(0.0, +(qx * cl.rx[bd.cell] + qy * cl.ry[bd.cell]))) * extra_scale;
                cd g_ab = cd(0.0, +1.0) * bd.h * eqp, g_ba = cd(0.0, -1.0) * std::conj(bd.h) * eqp;
                auto add_u = [&](int from, int to, cd g) {
                    if (((m >> from) & 1u) && !((m >> to) & 1u)) {
                        uint32_t m2 = m ^ (1u << from) ^ (1u << to);
                        int sgn = hop_sign(m, from, to);
                        int idx = find_up(m2), dst_o = up_to_orb[idx], tsh = up_to_shift[idx], eta_u = up_to_eta[idx];
                        cd ph = std::exp(cd(0.0, kx * cl.rx[tsh] + ky * cl.ry[tsh]));
                        u_dst.push_back(dst_o); u_t.push_back(cl.inv_t[tsh]);
                        u_amp.push_back(std::conj(g * (double)(sgn * eta_u) * ph));
                    }
                };
                add_u(bd.b, bd.a, g_ab); add_u(bd.a, bd.b, g_ba);
            }
            u_off[o + 1] = (int)u_dst.size();
        }
        #pragma omp parallel for schedule(static)
        for (int o = 0; o < Nup_orb; ++o) {
            uint64_t base = (uint64_t)o * Ndn_a;
            cd* wo = w + base; const Scalar* vo = v + base;
            for (int d = 0; d < Ndn_a; ++d) {
                cd acc(0); for (int j = d_off[d]; j < d_off[d + 1]; ++j) acc += d_amp[j] * cd(vo[d_dst[j]]);
                wo[d] = acc;
            }
            for (int j = u_off[o]; j < u_off[o + 1]; ++j) {
                cd cj = u_amp[j]; const Scalar* vd = v + (uint64_t)u_dst[j] * Ndn_a;
                const int* tdst = dn_trans_dst.data() + (size_t)u_t[j] * Ndn_a;
                const int8_t* tsgn = dn_trans_sgn.data() + (size_t)u_t[j] * Ndn_a;
                for (int d = 0; d < Ndn_a; ++d) wo[d] += (cj * (double)tsgn[d]) * cd(vd[tdst[d]]);
            }
        }
    }

    double dot_cd_real(const cd* a, const cd* b) const {
        double s = 0;
        #pragma omp parallel for reduction(+:s) schedule(static)
        for (uint64_t i = 0; i < dim; ++i) s += std::real(std::conj(a[i]) * b[i]);
        return s;
    }
    cd dot_cd(const cd* a, const cd* b) const {
        double sr = 0, si = 0;
        #pragma omp parallel for reduction(+:sr,si) schedule(static)
        for (uint64_t i = 0; i < dim; ++i) { cd z = std::conj(a[i]) * b[i]; sr += std::real(z); si += std::imag(z); }
        return cd(sr, si);
    }
    double dot_sc_cd_real(const Scalar* a, const cd* b) const {
        double s = 0;
        #pragma omp parallel for reduction(+:s) schedule(static)
        for (uint64_t i = 0; i < dim; ++i) s += std::real(std::conj(cd(a[i])) * b[i]);
        return s;
    }
};

int main(int argc, char** argv) {
    if (argc < 11) {
        std::cerr << "Usage: " << argv[0] << " cluster(4|8) t_pd t_prime t_110 s_oo dphi Delta U_dd U_pp V_pd [mode=full] [k_idx=-1] [verbose=0] [max_it=110] [tol=1e-6]\n";
        return 1;
    }
    int ctype = std::atoi(argv[1]);
    double t_pd = std::atof(argv[2]), t_prime = std::atof(argv[3]), t_110 = std::atof(argv[4]);
    int s_oo = std::atoi(argv[5]); double dphi = std::atof(argv[6]);
    double Delta = std::atof(argv[7]), U_dd = std::atof(argv[8]), U_pp = std::atof(argv[9]), V_pd = std::atof(argv[10]);
    std::string mode = (argc > 11) ? argv[11] : "full";
    int k_ov = (argc > 12) ? std::atoi(argv[12]) : -1;
    bool verb = (argc > 13) ? (std::atoi(argv[13]) != 0) : false;
    int max_it = (argc > 14) ? std::atoi(argv[14]) : 110;
    double tol = (argc > 15) ? std::atof(argv[15]) : 1e-6;

    Cluster cl; int nup, ndn;
    if (ctype == 4) { cl.init(2, 0, 0, 2); nup = 3; ndn = 2; }
    else if (ctype == 8) { cl.init(2, 2, -2, 2); nup = 5; ndn = 4; }
    else { std::cerr << "cluster must be 4 or 8\n"; return 1; }

    auto t_start = std::chrono::steady_clock::now();
    int k_best = k_ov;
    if (mode == "kscan" || k_best < 0) {
        double e_best = 1e9;
        for (int k = 0; k < cl.Nc; ++k) {
            if (std::abs(dphi) < 1e-12 && cl.find_neg_k(k) < k) {
                std::printf("  k=%d (%.4f,%.4f): deg with k=%d\n", k, cl.kx_list[k], cl.ky_list[k], cl.find_neg_k(k));
                continue;
            }
            double e;
            if (std::abs(dphi) < 1e-12 && cl.is_tri_k(k)) {
                EDSystem<double> sys(cl, nup, ndn, k, t_pd, t_prime, t_110, s_oo, dphi, Delta, U_dd, U_pp, V_pd);
                std::vector<double> dummy; e = sys.solve_gs(dummy, (mode == "kscan" ? max_it : 70), (mode == "kscan" ? tol : 1e-4), false, nullptr, verb);
            } else {
                EDSystem<cd> sys(cl, nup, ndn, k, t_pd, t_prime, t_110, s_oo, dphi, Delta, U_dd, U_pp, V_pd);
                std::vector<cd> dummy; e = sys.solve_gs(dummy, (mode == "kscan" ? max_it : 70), (mode == "kscan" ? tol : 1e-4), false, nullptr, verb);
            }
            if (e < e_best) { e_best = e; k_best = k; }
            std::printf("  k=%d (%.4f,%.4f): E=%.8f\n", k, cl.kx_list[k], cl.ky_list[k], e); std::fflush(stdout);
        }
        if (mode == "kscan") return 0;
    }

    auto run_obs = [&](auto& sys, auto& gs, double e0, double gs_res) {
        double nd, np_, dd, pp;
        sys.measure_densities(gs.data(), nd, np_, dd, pp);
        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        std::printf("GS Cu%dO%d t'=%.4f t110=%.4f s=%d dphi=%.6f k=%d (%.4f,%.4f) E0=%.9f E0/Nc=%.9f res=%.2e nd=%.5f np=%.5f dd=%.5f pp=%.5f (%.1fs)\n",
                    cl.Nc, 2 * cl.Nc, t_prime, t_110, s_oo, dphi, k_best, cl.kx_list[k_best], cl.ky_list[k_best],
                    e0, e0 / cl.Nc, gs_res, nd, np_, dd, pp, dt);
        std::fflush(stdout);

        if (mode == "full" || mode == "corr") {
            int nkinds = (std::abs(t_prime) > 0.0) ? 6 : 4;
            double inv_sN = 1.0 / std::sqrt((double)cl.Nc);
            std::vector<cd> vk(sys.dim), vsum(sys.dim, cd(0)), vdp(sys.dim, cd(0)), vpp(sys.dim, cd(0));
            std::printf("  <j_kind>:");
            for (int kd = 0; kd < nkinds; ++kd) {
                sys.apply_bond_q(gs.data(), vk.data(), kd, 0.0, 0.0, inv_sN);
                double jm = sys.dot_sc_cd_real(gs.data(), vk.data()) * inv_sN;
                std::printf(" %+.6f", jm);
                double wsum = 1.0 / nkinds;
                #pragma omp parallel for schedule(static)
                for (uint64_t i = 0; i < sys.dim; ++i) {
                    vsum[i] += wsum * vk[i];
                    if (kd < 4) vdp[i] += 0.25 * vk[i]; else vpp[i] += 0.5 * vk[i];
                }
            }
            std::printf("\n");
            double S_th = sys.dot_cd_real(vsum.data(), vsum.data());
            double S_dp = sys.dot_cd_real(vdp.data(), vdp.data());
            double S_pp = sys.dot_cd_real(vpp.data(), vpp.data());
            double S_cr = sys.dot_cd_real(vdp.data(), vpp.data());
            std::printf("  S_ThetaII(q=0)=%.7f S_dp=%.7f S_pp=%.7f S_dp_pp=%.7f\n", S_th, S_dp, S_pp, S_cr);
            std::fflush(stdout);
            // Release vsum, vdp, vpp before real-space or flux
            { std::vector<cd>().swap(vsum); std::vector<cd>().swap(vdp); std::vector<cd>().swap(vpp); }

            if (mode == "full" && nkinds >= 5) {
                std::vector<cd> v4(sys.dim);
                std::vector<std::vector<cd>> Cq(nkinds, std::vector<cd>(cl.Nc, cd(0)));
                for (int qi = 0; qi < cl.Nc; ++qi) {
                    double qx = cl.kx_list[qi], qy = cl.ky_list[qi];
                    sys.apply_bond_q(gs.data(), v4.data(), 4, qx, qy, inv_sN);
                    for (int kd = 0; kd < nkinds; ++kd) {
                        if (kd == 4) Cq[kd][qi] = cd(sys.dot_cd_real(v4.data(), v4.data()), 0.0);
                        else { sys.apply_bond_q(gs.data(), vk.data(), kd, qx, qy, inv_sN); Cq[kd][qi] = sys.dot_cd(vk.data(), v4.data()); }
                    }
                }
                double far_pp = 0, far_dp = 0, j4sq = 0, max_far = 0; int far_d2 = -1;
                std::printf("  Real-space <j_kd(r) j_4(0)>:\n");
                for (int r = 0; r < cl.Nc; ++r) {
                    std::printf("    r=(%2d,%2d):", cl.rx[r], cl.ry[r]);
                    double vals[6];
                    for (int kd = 0; kd < nkinds; ++kd) {
                        cd val(0);
                        for (int qi = 0; qi < cl.Nc; ++qi)
                            val += std::exp(cd(0.0, -(cl.kx_list[qi] * cl.rx[r] + cl.ky_list[qi] * cl.ry[r]))) * Cq[kd][qi];
                        vals[kd] = std::real(val) / cl.Nc;
                        std::printf(" %+.5f", vals[kd]);
                    }
                    std::printf("\n");
                    if (r == 0) j4sq = vals[4];
                    else {
                        int d2 = cl.rx[r] * cl.rx[r] + cl.ry[r] * cl.ry[r];
                        if (d2 >= far_d2) { far_d2 = d2; far_pp = vals[4]; far_dp = vals[0]; }
                        for (int kd = 0; kd < nkinds; ++kd) max_far = std::max(max_far, std::abs(vals[kd]));
                    }
                }
                std::printf("  Ref <j_4(0)^2>=%.6f  far(d2=%d) j4=%+.6f j0=%+.6f  max|r!=0|=%.6f\n",
                            j4sq, far_d2, far_pp, far_dp, max_far);
                std::fflush(stdout);
            }
        }
        if ((mode == "full" || mode == "chi" || mode == "corr") && std::abs(dphi) < 1e-12) {
            std::vector<cd> init_c(sys.dim);
            #pragma omp parallel for schedule(static)
            for (uint64_t i = 0; i < sys.dim; ++i) init_c[i] = cd(gs[i]);
            for (double dp : {0.04}) {
                EDSystem<cd> sysp(cl, nup, ndn, k_best, t_pd, t_prime, t_110, s_oo, dp, Delta, U_dd, U_pp, V_pd);
                std::vector<cd> dummy;
                double ep_res = 1e9;
                double ep = sysp.solve_gs(dummy, 70, 5e-4, false, init_c.data(), verb, &ep_res);
                double chi = -2.0 * (ep - e0) / (dp * dp * cl.Nc);
                std::printf("  Flux dphi=%.4f: E=%.9f res=%.2e dE=%+.3e chi_dphi/Nc=%+.7f\n", dp, ep, ep_res, ep - e0, chi);
                std::fflush(stdout);
            }
        }
    };

    double gs_res = 1e9;
    int max_restarts = (cl.Nc == 8) ? 2 : 1;
    if (std::abs(dphi) < 1e-12 && cl.is_tri_k(k_best)) {
        EDSystem<double> sys(cl, nup, ndn, k_best, t_pd, t_prime, t_110, s_oo, dphi, Delta, U_dd, U_pp, V_pd);
        std::vector<double> gs;
        double e0 = sys.solve_gs_restarted(gs, max_it, tol, max_restarts, verb, &gs_res);
        run_obs(sys, gs, e0, gs_res);
    } else {
        EDSystem<cd> sys(cl, nup, ndn, k_best, t_pd, t_prime, t_110, s_oo, dphi, Delta, U_dd, U_pp, V_pd);
        std::vector<cd> gs;
        double e0 = sys.solve_gs_restarted(gs, max_it, tol, max_restarts, verb, &gs_res);
        run_obs(sys, gs, e0, gs_res);
    }
    return 0;
}
