// Exact 2D diluted triangular central-force fiber network (Lees-Edwards PBCs)
// for apples-to-apples FSS comparison with 2D Voronoi tissue (Arzash, Shivers, MacKintosh,
// Soft Matter 16, 6784 (2020), arXiv:2004.09582: at z=3.3, f ~ 0.79, nu ~ 1.4, finite K_c > 0).
//
// Energy: E = 0.5 * sum_e (l_e - l_e0)^2 / l_e0  (mu = 1, l_e0 = 1).
// Solver: Fast FIRE 2.0 + folded-torus banded LDL^T tangent predictor + strict SPD
//         Levenberg-Marquardt Newton polish, ensuring strict convergence (fmax < ftol)
//         across both near-onset and large-strain regimes.
// Modes:
//   --arzash 0 (default): legacy simple bond dilution (reproduces fib_z33_W*.csv)
//   --arzash 1: Arzash et al. 2020 protocol: cuts 1 random bond from every system-spanning
//               straight fiber (even W), dilutes to target z, iteratively prunes dangling
//               bonds (deg < 2), and runs up to --dgmax (e.g. 0.42).

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <random>
#include <string>
#include <vector>

struct Vec2 {
    double x = 0.0, y = 0.0;
    Vec2 operator+(const Vec2& o) const { return {x + o.x, y + o.y}; }
    Vec2 operator-(const Vec2& o) const { return {x - o.x, y - o.y}; }
    Vec2 operator*(double s) const { return {x * s, y * s}; }
    double dot(const Vec2& o) const { return x * o.x + y * o.y; }
    double norm2() const { return x * x + y * y; }
    double norm() const { return std::sqrt(x * x + y * y); }
};

struct Fiber2D {
    int W = 0, N = 0, NE = 0, N_active = 0;
    double Lx = 0.0, Ly = 0.0, gamma = 0.0, gmod = 0.0;
    double l0 = 1.0;
    std::vector<Vec2> r;
    std::vector<int> active;
    std::vector<int> node_perm, perm_inv;
    int half_bw = 0;
    std::vector<std::array<int, 2>> edges;
    std::vector<std::array<int, 2>> esh; // sx, sy of w rel to u
    std::vector<Vec2> grad, e_vec, e_u;
    std::vector<double> e_len;
    double last_E = 0.0, last_sig = 0.0, last_born = 0.0;

    void init(int W_, double z_target, uint64_t seed, bool arzash_mode = false) {
        W = W_; N = W * W;
        Lx = W; Ly = W * (std::sqrt(3.0) * 0.5);
        gamma = 0.0; gmod = 0.0;
        r.resize(N);
        for (int iy = 0; iy < W; ++iy) {
            for (int ix = 0; ix < W; ++ix) {
                int i = iy * W + ix;
                double x = ix + 0.5 * (iy & 1);
                double y = iy * (std::sqrt(3.0) * 0.5);
                if (x >= Lx) x -= Lx;
                r[i] = {x, y};
            }
        }
        auto id = [&](int x, int y) {
            int sy = 0;
            if (y < 0) { y += W; sy = -1; }
            else if (y >= W) { y -= W; sy = +1; }
            int sx = 0;
            if (x < 0) { x += W; sx = -1; }
            else if (x >= W) { x -= W; sx = +1; }
            return std::array<int, 3>{y * W + x, sx, sy};
        };

        std::mt19937_64 rng(seed);
        std::vector<std::array<int, 2>> kept;

        if (!arzash_mode) {
            std::vector<std::array<int, 4>> all;
            all.reserve(3 * N);
            for (int iy = 0; iy < W; ++iy) {
                for (int ix = 0; ix < W; ++ix) {
                    int u = iy * W + ix;
                    auto n1 = id(ix + 1, iy);
                    all.push_back({u, n1[0], n1[1], n1[2]});
                    if ((iy & 1) == 0) {
                        auto n2 = id(ix, iy + 1);
                        auto n3 = id(ix - 1, iy + 1);
                        all.push_back({u, n2[0], n2[1], n2[2]});
                        all.push_back({u, n3[0], n3[1], n3[2]});
                    } else {
                        auto n2 = id(ix + 1, iy + 1);
                        auto n3 = id(ix, iy + 1);
                        all.push_back({u, n2[0], n2[1], n2[2]});
                        all.push_back({u, n3[0], n3[1], n3[2]});
                    }
                }
            }
            std::shuffle(all.begin(), all.end(), rng);
            int keep = std::min((int)all.size(), (int)std::llround(0.5 * z_target * N));
            kept.reserve(keep);
            for (int i = 0; i < keep; ++i) kept.push_back({all[i][0], all[i][1]});
            active.assign(N, 1);
            N_active = N;
        } else {
            // Arzash et al. (Soft Matter 2020): cut 1 random bond from every spanning fiber,
            // randomly dilute to target z, then iteratively prune dangling bonds (deg < 2).
            std::vector<std::array<int, 2>> all_edges;
            all_edges.reserve(3 * N);
            for (int iy = 0; iy < W; ++iy) {
                int cut_k = (int)(rng() % W);
                for (int ix = 0; ix < W; ++ix) {
                    if (ix == cut_k) continue;
                    int u = iy * W + ix;
                    auto n1 = id(ix + 1, iy);
                    all_edges.push_back({u, n1[0]});
                }
            }
            for (int s0 = 0; s0 < W; ++s0) {
                int cut_k = (int)(rng() % W);
                int cx = s0, cy = 0;
                for (int k = 0; k < W; ++k) {
                    int u = cy * W + cx;
                    auto nb = id(cx + (cy & 1), cy + 1);
                    if (k != cut_k) all_edges.push_back({u, nb[0]});
                    cx = nb[0] % W; cy = nb[0] / W;
                }
            }
            for (int s0 = 0; s0 < W; ++s0) {
                int cut_k = (int)(rng() % W);
                int cx = s0, cy = 0;
                for (int k = 0; k < W; ++k) {
                    int u = cy * W + cx;
                    auto nb = id(cx - (1 - (cy & 1)), cy + 1);
                    if (k != cut_k) all_edges.push_back({u, nb[0]});
                    cx = nb[0] % W; cy = nb[0] / W;
                }
            }
            std::shuffle(all_edges.begin(), all_edges.end(), rng);
            int keep = std::min((int)all_edges.size(), (int)std::llround(0.5 * z_target * N));
            all_edges.resize(keep);

            std::vector<int> deg(N, 0);
            std::vector<uint8_t> alive(all_edges.size(), 1);
            for (size_t i = 0; i < all_edges.size(); ++i) {
                deg[all_edges[i][0]]++; deg[all_edges[i][1]]++;
            }
            bool changed = true;
            while (changed) {
                changed = false;
                for (size_t i = 0; i < all_edges.size(); ++i) {
                    if (!alive[i]) continue;
                    int u = all_edges[i][0], w = all_edges[i][1];
                    if (deg[u] < 2 || deg[w] < 2) {
                        alive[i] = 0; deg[u]--; deg[w]--; changed = true;
                    }
                }
            }
            for (size_t i = 0; i < all_edges.size(); ++i) {
                if (alive[i]) kept.push_back(all_edges[i]);
            }
            active.assign(N, 0);
            N_active = 0;
            for (int i = 0; i < N; ++i) if (deg[i] >= 2) { active[i] = 1; N_active++; }
        }

        edges.clear(); esh.clear();
        edges.reserve(kept.size()); esh.reserve(kept.size());
        for (const auto& e : kept) {
            int u = e[0], w = e[1];
            double dx = r[w].x - r[u].x, dy = r[w].y - r[u].y;
            int sy = (int)std::llround(-dy / Ly);
            dy += sy * Ly;
            int sx = (int)std::llround(-dx / Lx);
            edges.push_back({u, w});
            esh.push_back({sx, sy});
        }
        NE = (int)edges.size();
        grad.assign(N, {0, 0}); e_vec.assign(NE, {0, 0}); e_u.assign(NE, {0, 0}); e_len.assign(NE, 0.0);

        // Folded-torus active-node ordering for O(W) banded Hessian bandwidth
        auto fold = [&](int k) { return (k < W / 2) ? (2 * k) : (2 * (W - 1 - k) + 1); };
        std::vector<std::pair<int, int>> order;
        order.reserve(N_active);
        for (int i = 0; i < N; ++i) {
            if (!active[i]) continue;
            int ix = i % W, iy = i / W;
            order.push_back({fold(iy) * W + fold(ix), i});
        }
        std::sort(order.begin(), order.end());
        node_perm.assign(N, -1);
        perm_inv.resize(N_active);
        for (int p = 0; p < N_active; ++p) {
            node_perm[order[p].second] = p;
            perm_inv[p] = order[p].second;
        }
        int max_ndiff = 0;
        for (int e = 0; e < NE; ++e) {
            int pu = node_perm[edges[e][0]], pw = node_perm[edges[e][1]];
            if (pu >= 0 && pw >= 0) max_ndiff = std::max(max_ndiff, std::abs(pu - pw));
        }
        half_bw = 2 * max_ndiff + 1;
    }

    inline Vec2 edge_vec(int e) const {
        int u = edges[e][0], w = edges[e][1];
        return {r[w].x - r[u].x + esh[e][0] * Lx + esh[e][1] * gmod * Ly,
                r[w].y - r[u].y + esh[e][1] * Ly};
    }

    double compute(bool need_grad = true, bool need_stress = true, bool need_born = false) {
        if (need_grad) std::fill(grad.begin(), grad.end(), Vec2{0, 0});
        double E = 0.0, sig = 0.0, born = 0.0;
        double V = Lx * Ly;
        for (int e = 0; e < NE; ++e) {
            Vec2 lv = edge_vec(e);
            double ell = lv.norm();
            e_vec[e] = lv; e_len[e] = ell;
            double inv_ell = (ell > 1e-30) ? (1.0 / ell) : 0.0;
            Vec2 uv = {lv.x * inv_ell, lv.y * inv_ell};
            e_u[e] = uv;
            double dl = ell - l0;
            E += 0.5 * dl * dl / l0;
            double T = dl / l0;
            if (need_grad) {
                double fx = uv.x * T, fy = uv.y * T;
                int u = edges[e][0], w = edges[e][1];
                grad[w].x += fx; grad[w].y += fy;
                grad[u].x -= fx; grad[u].y -= fy;
            }
            if (need_stress) sig += T * uv.x * lv.y;
            if (need_born && ell > 1e-30) {
                double dldg = uv.x * lv.y;
                double d2ldg2 = (lv.y * lv.y * inv_ell) * (1.0 - uv.x * uv.x);
                born += (1.0 / l0) * dldg * dldg + T * d2ldg2;
            }
        }
        last_E = E;
        if (need_stress) last_sig = sig / V;
        if (need_born) last_born = born / V;
        return E;
    }

    double grad_inf_norm() const {
        double mx = 0.0;
        for (int p = 0; p < N_active; ++p) mx = std::max(mx, grad[perm_inv[p]].norm2());
        return std::sqrt(mx);
    }

    void build_banded_hessian(std::vector<double>& band, double mu) const {
        int ndof = 2 * N_active;
        int bw = half_bw;
        int stride = bw + 1;
        band.assign((size_t)ndof * stride, 0.0);
        auto add_entry = [&](int row, int col, double val) {
            if (row < col) std::swap(row, col);
            band[(size_t)row * stride + (col - row + bw)] += val;
        };
        for (int i = 0; i < ndof; ++i) band[(size_t)i * stride + bw] = mu;
        for (int e = 0; e < NE; ++e) {
            int pu = node_perm[edges[e][0]], pw = node_perm[edges[e][1]];
            if (pu < 0 || pw < 0) continue;
            Vec2 lv = edge_vec(e);
            double ell = lv.norm();
            if (ell < 1e-30) continue;
            double inv_ell = 1.0 / ell;
            double ux = lv.x * inv_ell, uy = lv.y * inv_ell;
            double T = (ell - l0) / l0;
            double c_long = 1.0 / l0;
            double c_perp = T * inv_ell;
            double hxx = c_long * ux * ux + c_perp * (1.0 - ux * ux);
            double hxy = (c_long - c_perp) * ux * uy;
            double hyy = c_long * uy * uy + c_perp * (1.0 - uy * uy);

            int ux0 = 2 * pu, uy0 = 2 * pu + 1;
            int wx0 = 2 * pw, wy0 = 2 * pw + 1;
            band[(size_t)ux0 * stride + bw] += hxx;
            band[(size_t)uy0 * stride + bw - 1] += hxy;
            band[(size_t)uy0 * stride + bw] += hyy;
            band[(size_t)wx0 * stride + bw] += hxx;
            band[(size_t)wy0 * stride + bw - 1] += hxy;
            band[(size_t)wy0 * stride + bw] += hyy;
            add_entry(ux0, wx0, -hxx);
            add_entry(ux0, wy0, -hxy);
            add_entry(uy0, wx0, -hxy);
            add_entry(uy0, wy0, -hyy);
        }
    }

    bool ldlt_band_factor(std::vector<double>& A, std::vector<double>& D, double delta_piv) const {
        int ndof = 2 * N_active;
        int bw = half_bw;
        int stride = bw + 1;
        D.resize(ndof);
        std::vector<double> v(bw + 1);
        for (int i = 0; i < ndof; ++i) {
            int j0 = std::max(0, i - bw);
            double* Ai = &A[(size_t)i * stride];
            int off_i = bw - i;
            for (int j = j0; j < i; ++j) {
                const double* ljp = &A[(size_t)j * stride + (bw - j + j0)];
                const double* vp = v.data();
                int len = j - j0;
                double dot = 0.0;
                for (int t = 0; t < len; ++t) dot += vp[t] * ljp[t];
                double sum = Ai[j + off_i] - dot;
                v[j - j0] = sum;
                Ai[j + off_i] = sum / D[j];
            }
            const double* vp = v.data();
            const double* lip = Ai + (j0 + off_i);
            int len = i - j0;
            double dot = 0.0;
            for (int t = 0; t < len; ++t) dot += vp[t] * lip[t];
            double diag = Ai[bw] - dot;
            if (!(diag > delta_piv)) return false;
            D[i] = diag;
        }
        return true;
    }

    void ldlt_band_solve(const std::vector<double>& L, const std::vector<double>& D,
                         const std::vector<double>& b, std::vector<double>& x) const {
        int ndof = 2 * N_active;
        int bw = half_bw;
        int stride = bw + 1;
        x = b;
        for (int i = 0; i < ndof; ++i) {
            int j0 = std::max(0, i - bw);
            const double* lip = &L[(size_t)i * stride + (j0 - i + bw)];
            const double* xp = &x[j0];
            int len = i - j0;
            double dot = 0.0;
            for (int t = 0; t < len; ++t) dot += lip[t] * xp[t];
            x[i] -= dot;
        }
        for (int i = 0; i < ndof; ++i) x[i] /= D[i];
        for (int i = ndof - 1; i >= 0; --i) {
            double xi = x[i];
            int j0 = std::max(0, i - bw);
            const double* lip = &L[(size_t)i * stride + (j0 - i + bw)];
            double* xp = &x[j0];
            int len = i - j0;
            for (int t = 0; t < len; ++t) xp[t] -= lip[t] * xi;
        }
    }

    bool minimize_fire(double ftol, int max_iter, double& fmax_out) {
        double dt = 0.1, dt_max = 0.6, dt_min = 1e-6, alpha = 0.25, alpha0 = 0.25;
        int n_pos = 0;
        std::vector<Vec2> vel(N, {0, 0});
        compute(true, false);
        fmax_out = grad_inf_norm();
        if (fmax_out < ftol) { compute(true, true); return true; }
        for (int it = 1; it <= max_iter; ++it) {
            double P = 0, vn2 = 0, fn2 = 0;
            for (int p = 0; p < N_active; ++p) {
                int i = perm_inv[p];
                double fx = -grad[i].x, fy = -grad[i].y;
                vel[i].x += 0.5 * dt * fx; vel[i].y += 0.5 * dt * fy;
                P += vel[i].x * fx + vel[i].y * fy;
                vn2 += vel[i].norm2(); fn2 += fx * fx + fy * fy;
            }
            if (P > 0) {
                if (++n_pos > 5) { dt = std::min(dt * 1.1, dt_max); alpha *= 0.99; }
            } else {
                for (int p = 0; p < N_active; ++p) {
                    int i = perm_inv[p];
                    r[i].x -= 0.5 * dt * vel[i].x; r[i].y -= 0.5 * dt * vel[i].y; vel[i] = {0, 0};
                }
                n_pos = 0; dt = std::max(dt * 0.5, dt_min); alpha = alpha0;
                compute(true, false); fmax_out = grad_inf_norm();
                if (fmax_out < ftol) { compute(true, true); return true; }
                continue;
            }
            double c1 = 1.0 - alpha, c2 = (fn2 > 0) ? alpha * std::sqrt(vn2 / fn2) : 0.0;
            for (int p = 0; p < N_active; ++p) {
                int i = perm_inv[p];
                vel[i].x = c1 * vel[i].x + c2 * (-grad[i].x);
                vel[i].y = c1 * vel[i].y + c2 * (-grad[i].y);
                r[i].x += dt * vel[i].x; r[i].y += dt * vel[i].y;
            }
            compute(true, false);
            for (int p = 0; p < N_active; ++p) {
                int i = perm_inv[p];
                vel[i].x += 0.5 * dt * (-grad[i].x); vel[i].y += 0.5 * dt * (-grad[i].y);
            }
            fmax_out = grad_inf_norm();
            if (fmax_out < ftol) { compute(true, true); return true; }
        }
        compute(true, true); return false;
    }

    bool minimize_lm(double ftol, int max_iter, double& fmax_out) {
        int ndof = 2 * N_active;
        compute(true, false);
        fmax_out = grad_inf_norm();
        if (fmax_out < ftol) { compute(true, true); return true; }
        double mu = 1e-13;
        std::vector<double> L, D, rhs(ndof), pstep(ndof);
        std::vector<Vec2> r_save(N);
        for (int it = 0; it < max_iter; ++it) {
            double E0 = last_E;
            for (int p = 0; p < N_active; ++p) {
                int i = perm_inv[p];
                rhs[2*p] = -grad[i].x; rhs[2*p+1] = -grad[i].y;
            }
            bool ok = false;
            double mu_try = mu;
            for (int tries = 0; tries < 20; ++tries) {
                build_banded_hessian(L, mu_try);
                if (ldlt_band_factor(L, D, 1e-15)) { ok = true; mu = mu_try; break; }
                mu_try = std::max(mu_try * 8.0, 1e-12);
                if (mu_try > 1e3) break;
            }
            if (!ok) break;
            ldlt_band_solve(L, D, rhs, pstep);
            double max_d = 0.0, gdotp = 0.0;
            for (int p = 0; p < N_active; ++p) {
                double dx = pstep[2*p], dy = pstep[2*p+1];
                max_d = std::max(max_d, std::hypot(dx, dy));
                gdotp -= rhs[2*p]*dx + rhs[2*p+1]*dy;
            }
            double alpha = (max_d > 0.25) ? (0.25 / max_d) : 1.0;
            r_save = r;
            bool acc = false;
            double ftry = fmax_out;
            for (int ls = 0; ls < 20; ++ls) {
                for (int p = 0; p < N_active; ++p) {
                    int i = perm_inv[p];
                    r[i].x = r_save[i].x + alpha * pstep[2*p];
                    r[i].y = r_save[i].y + alpha * pstep[2*p+1];
                }
                double E_try = compute(true, false);
                ftry = grad_inf_norm();
                if (E_try <= E0 + 1e-4 * alpha * gdotp || (E_try <= E0 && ftry < fmax_out)) {
                    acc = true; break;
                }
                alpha *= 0.5;
            }
            if (!acc) {
                r = r_save; compute(true, false);
                mu = std::max(mu * 10.0, 1e-10);
                if (mu > 1e3) break;
                continue;
            }
            fmax_out = ftry;
            if (fmax_out < ftol) { compute(true, true); return true; }
            if (alpha > 0.99) mu = std::max(1e-14, mu * 0.2);
            else mu = std::min(1e2, mu * 2.0);
        }
        compute(true, true);
        return (fmax_out < ftol);
    }

    bool minimize_strict(double ftol, int max_fire_total, double& fmax_out, bool fast_probe = false) {
        if (fast_probe) {
            if (minimize_lm(ftol, 15, fmax_out)) return true;
            if (minimize_fire(ftol, 20000, fmax_out)) return true;
            if (minimize_lm(ftol, 30, fmax_out)) return true;
            if (minimize_fire(ftol, std::min(max_fire_total, 200000), fmax_out)) return true;
            return minimize_lm(ftol, 50, fmax_out);
        }
        compute(true, false);
        fmax_out = grad_inf_norm();
        if (fmax_out < ftol) { compute(true, true); return true; }
        if (fmax_out < 1e-4) {
            if (minimize_lm(ftol, 15, fmax_out)) return true;
        }
        int used = 0;
        int chunk = 20000;
        while (used < max_fire_total) {
            int run_it = std::min(chunk, max_fire_total - used);
            if (minimize_fire(ftol, run_it, fmax_out)) return true;
            used += run_it;
            if (minimize_lm(ftol, 25, fmax_out)) return true;
            chunk = std::min(150000, chunk * 2);
        }
        return (fmax_out < ftol);
    }

    bool exact_linear_response(double& K_out, double& dG_out, std::vector<double>& una_out) {
        compute(true, true, true);
        int ndof = 2 * N_active;
        std::vector<double> Xi(ndof, 0.0);
        for (int e = 0; e < NE; ++e) {
            int pu = node_perm[edges[e][0]], pw = node_perm[edges[e][1]];
            if (pu < 0 || pw < 0) continue;
            Vec2 lv = e_vec[e];
            double ell = e_len[e];
            if (ell < 1e-30) continue;
            double inv_ell = 1.0 / ell;
            double ux = lv.x * inv_ell, uy = lv.y * inv_ell;
            double T = (ell - l0) / l0;
            double c_long = 1.0 / l0;
            double c_perp = T * inv_ell;
            double hxx = c_long * ux * ux + c_perp * (1.0 - ux * ux);
            double hxy = (c_long - c_perp) * ux * uy;
            double gx = hxx * lv.y, gy = hxy * lv.y;
            Xi[2*pw] += gx; Xi[2*pw + 1] += gy;
            Xi[2*pu] -= gx; Xi[2*pu + 1] -= gy;
        }
        std::vector<double> rhs(ndof);
        for (int j = 0; j < ndof; ++j) rhs[j] = -Xi[j];
        std::vector<double> L, D;
        double mu = 1e-13;
        bool ok = false;
        for (int tries = 0; tries < 8; ++tries) {
            build_banded_hessian(L, mu);
            if (ldlt_band_factor(L, D, 1e-15)) { ok = true; break; }
            mu *= 10.0;
        }
        if (!ok) return false;
        ldlt_band_solve(L, D, rhs, una_out);
        double dot = 0.0;
        for (int j = 0; j < ndof; ++j) dot += Xi[j] * una_out[j];
        K_out = last_born + dot / (Lx * Ly);
        double mx = 0.0, my = 0.0;
        for (int p = 0; p < N_active; ++p) { mx += una_out[2*p]; my += una_out[2*p+1]; }
        if (N_active > 0) { mx /= N_active; my /= N_active; }
        double s2 = 0.0;
        for (int p = 0; p < N_active; ++p) {
            double dx = una_out[2*p] - mx, dy = una_out[2*p+1] - my;
            s2 += dx * dx + dy * dy;
        }
        dG_out = (N_active > 0) ? (s2 / N_active) : 0.0;
        return true;
    }

    struct State { double gamma, gmod; std::vector<Vec2> r; };
    State save() const { return {gamma, gmod, r}; }
    void load(const State& s) { gamma = s.gamma; gmod = s.gmod; r = s.r; }
};

int main(int argc, char** argv) {
    int W = 30, nseeds = 10; uint64_t seed0 = 1;
    double z = 3.3, dg = 5e-3, gmax = 1.2, ftol = 1e-12, thresh = 1e-9, probe = 1e-5;
    double dgmax = 0.1601;
    int bisect = 26, maxiter = 600000, arzash = 0;
    std::string out_path = "";
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--W") W = std::stoi(argv[++i]);
        else if (a == "--z") z = std::stod(argv[++i]);
        else if (a == "--nseeds") nseeds = std::stoi(argv[++i]);
        else if (a == "--seed0") seed0 = std::stoull(argv[++i]);
        else if (a == "--dg") dg = std::stod(argv[++i]);
        else if (a == "--ftol") ftol = std::stod(argv[++i]);
        else if (a == "--thresh") thresh = std::stod(argv[++i]);
        else if (a == "--bisect") bisect = std::stoi(argv[++i]);
        else if (a == "--maxiter") maxiter = std::stoi(argv[++i]);
        else if (a == "--dgmax") dgmax = std::stod(argv[++i]);
        else if (a == "--arzash") arzash = std::stoi(argv[++i]);
        else if (a == "--out") out_path = argv[++i];
    }
    FILE* fp = out_path.empty() ? stdout : std::fopen(out_path.c_str(), "w");
    std::vector<double> dgs;
    for (double x = 1e-4; x <= dgmax; x *= 1.4142135623730951) dgs.push_back(x);
    std::fprintf(fp, "# fiber2d W=%d N=%d z=%.3f nseeds=%d seed0=%llu arzash=%d dgmax=%.4f\n",
                 W, W*W, z, nseeds, (unsigned long long)seed0, arzash, dgmax);

    for (int s = 0; s < nseeds; ++s) {
        auto t0 = std::chrono::steady_clock::now();
        uint64_t seed = seed0 + s;
        Fiber2D f; f.init(W, z, seed * 1000003ULL + W * 7919ULL, arzash != 0);
        double fm; f.minimize_fire(ftol, 10000, fm);
        auto fl_s = f.save(); double gf = 0, gr = 0; bool found = false;
        double e_thresh = arzash ? 1e-14 : 1e-16;
        while (f.gamma < gmax) {
            auto prev = f.save(); double gp = f.gamma;
            f.gamma += dg; f.gmod = f.gamma;
            for (int i = 0; i < f.N; ++i) f.r[i].x += dg * f.r[i].y;
            f.minimize_fire(std::max(ftol, 1e-10), 40000, fm);
            bool rig = arzash ? (f.last_sig > thresh && f.last_E / f.N > e_thresh)
                              : (f.last_sig > thresh || f.last_E / f.N > e_thresh);
            if (rig) {
                f.minimize_strict(ftol, maxiter, fm);
                rig = arzash ? (f.last_sig > thresh && f.last_E / f.N > e_thresh)
                             : (f.last_sig > thresh || f.last_E / f.N > e_thresh);
            }
            if (rig) {
                fl_s = prev; gf = gp; gr = f.gamma; found = true; break;
            }
        }
        if (!found) continue;
        auto rg_s = f.save();
        for (int b = 0; b < bisect; ++b) {
            double gm = 0.5 * (gf + gr);
            f.load(fl_s);
            double step = gm - f.gamma;
            f.gamma = gm; f.gmod = gm;
            for (int i = 0; i < f.N; ++i) f.r[i].x += step * f.r[i].y;
            double btol = (arzash && b < bisect - 3) ? std::max(ftol, 1e-10) : ftol;
            f.minimize_fire(btol, 40000, fm);
            bool rig = arzash ? (f.last_sig > thresh && f.last_E / f.N > e_thresh)
                              : (f.last_sig > thresh || f.last_E / f.N > e_thresh);
            if (rig) {
                f.minimize_strict(btol, (b < bisect - 3) ? std::min(maxiter, 120000) : maxiter, fm);
                rig = arzash ? (f.last_sig > thresh && f.last_E / f.N > e_thresh)
                             : (f.last_sig > thresh || f.last_E / f.N > e_thresh);
            }
            if (rig) { gr = gm; rg_s = f.save(); }
            else { gf = gm; fl_s = f.save(); }
        }
        f.load(rg_s);
        f.minimize_strict(ftol, maxiter, fm);
        rg_s = f.save();

        std::vector<double> una_prev;
        bool has_una = false;
        auto pr_fn = [&](double dp, double& Ko, double& dGo, bool& pcv_o) {
            double Kh = 0.0, dGh = 0.0;
            has_una = f.exact_linear_response(Kh, dGh, una_prev);
            auto s0 = f.save(); double sig0 = f.last_sig; std::vector<Vec2> r0 = f.r;
            f.gamma += dp; f.gmod = f.gamma;
            for (int i = 0; i < f.N; ++i) f.r[i].x += dp * f.r[i].y;
            if (has_una) {
                double max_u = 0.0;
                for (int p = 0; p < f.N_active; ++p)
                    max_u = std::max(max_u, dp * std::hypot(una_prev[2*p], una_prev[2*p+1]));
                if (max_u < 0.2) {
                    auto r_aff = f.r;
                    double E_aff = f.compute(false, false);
                    for (int p = 0; p < f.N_active; ++p) {
                        int i = f.perm_inv[p];
                        f.r[i].x += dp * una_prev[2*p];
                        f.r[i].y += dp * una_prev[2*p+1];
                    }
                    if (!(f.compute(false, false) < E_aff)) f.r = r_aff;
                }
            }
            double fm2; pcv_o = f.minimize_strict(ftol, maxiter, fm2, true);
            Ko = (f.last_sig - sig0) / dp;
            double mx = 0, my = 0; int cnt = 0;
            for (int i = 0; i < f.N; ++i) if (f.active[i]) { mx += f.r[i].x - (r0[i].x + dp*r0[i].y); my += f.r[i].y - r0[i].y; cnt++; }
            if (cnt > 0) { mx /= cnt; my /= cnt; }
            double s2 = 0;
            for (int i = 0; i < f.N; ++i) if (f.active[i]) {
                double dx = f.r[i].x - (r0[i].x + dp*r0[i].y) - mx, dy = f.r[i].y - r0[i].y - my;
                s2 += dx*dx + dy*dy;
            }
            dGo = (cnt > 0) ? (s2 / (cnt * dp * dp)) : 0.0;
            f.load(s0); f.compute(true, true);
        };
        double Kc, dGc; bool pc0;
        pr_fn(probe, Kc, dGc, pc0);
        double rho = f.NE / (f.Lx * f.Ly);
        double z_eff = (f.N_active > 0) ? (2.0 * f.NE / f.N_active) : 0.0;
        std::fprintf(fp, "SAMPLE,%d,%.3f,%llu,%.12f,%.12e,%.12e,%.6f,%.4f\n",
                     W, z, (unsigned long long)seed, gr, Kc, dGc, rho, z_eff);
        double cur = 0;
        int n_unconv_s = 0, n_unconv_p = 0;
        for (double tdg : dgs) {
            bool scv = true;
            while (cur + 1e-12 < tdg) {
                double rem = tdg - cur;
                double st_cap = (arzash && tdg > 0.02) ? 1e-2 : 5e-3;
                double st = std::min(rem, st_cap);
                f.gamma += st; f.gmod = f.gamma;
                for (int i = 0; i < f.N; ++i) f.r[i].x += st * f.r[i].y;
                if (has_una && st <= 5e-3) {
                    double max_u = 0.0;
                    for (int p = 0; p < f.N_active; ++p)
                        max_u = std::max(max_u, st * std::hypot(una_prev[2*p], una_prev[2*p+1]));
                    if (max_u < 0.25) {
                        auto r_aff = f.r;
                        double E_aff = f.compute(false, false);
                        for (int p = 0; p < f.N_active; ++p) {
                            int i = f.perm_inv[p];
                            f.r[i].x += st * una_prev[2*p];
                            f.r[i].y += st * una_prev[2*p+1];
                        }
                        if (!(f.compute(false, false) < E_aff)) f.r = r_aff;
                    }
                }
                bool is_fin = (cur + st + 1e-12 >= tdg);
                int cap = (tdg <= 4e-4) ? std::max(maxiter, 800000) : maxiter;
                bool ok = is_fin ? f.minimize_strict(ftol, cap, fm)
                                 : f.minimize_strict(std::max(ftol, 1e-9), std::min(maxiter, 100000), fm);
                if (is_fin) scv = ok;
                has_una = false;
                cur += st;
            }
            double K, dG; bool pcv;
            double pr = std::min(probe, std::max(1e-6, 0.05 * tdg));
            pr_fn(pr, K, dG, pcv);
            if (!scv) n_unconv_s++;
            if (!pcv) n_unconv_p++;
            std::fprintf(fp, "CURVE,%d,%.3f,%llu,%.10e,%.12e,%.12e,%.12e,%d,%d\n",
                         W, z, (unsigned long long)seed, tdg, f.last_sig, K, dG, (int)scv, (int)pcv);
        }
        std::fflush(fp);
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::fprintf(stderr, "fiber2d W=%d seed=%llu gc=%.5f Kc/rho=%.5f z_eff=%.3f bad=(%d,%d) t=%.2fs\n",
                     W, (unsigned long long)seed, gr, Kc/rho, z_eff, n_unconv_s, n_unconv_p, el);
    }
    if (!out_path.empty()) std::fclose(fp);
    return 0;
}
