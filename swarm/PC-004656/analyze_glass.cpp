// analyze_glass.cpp
// Comprehensive simultaneous analysis of:
//  (1) Standard glassy dynamics: F_s(k,t), tau_alpha, MSD, alpha_2(t), t*, G_s(r,t*), stationarity
//  (2) Exact Malins (2013) TCC 11A bicapped square antiprism LFS (modified Voronoi rc=2.0, fc=1.0),
//      LFS abundance, continuous & autocorrelation survival S_LFS(dt), lifetime tau_LFS
//  (3) Continuous sliding-window Keys/Ortlieb/Lang persistent excitations (tanh fit + persistence check)
//  (4) Long-time CRRs via 3 definitions: (a) top-5% fastest + 1.3sig clustering,
//      (b) fixed-displacement threshold (|dr| >= r_th) + 1.3sig clustering, (c) string-like CRRs (delta=0.6)
//  (5) Spatiotemporal excitation->CRR clustering (g_ex(dr,dt) vs time-shuffled null, excitation avalanches
//      vs CRR Jaccard/precision/recall, excitation multiplicity, non-excitation CRR mass)
//  (6) Exact zero-free-parameter survival-and-erosion decomposition of R_LFS,EX vs R_LFS,CRR,
//      causal excitation-triggered LFS dissolution hazard Lambda_erode(d, dt),
//      and time-resolved spatial invasion P_ex(d0; t_bin) / P_rand(d0).
//
// Compile: g++ -O3 -march=native -std=c++17 analyze_glass.cpp -o analyze_glass -lm

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

struct Traj {
    int N = 0;
    int F = 0;
    int has_is = 0;
    double L = 0.0, invL = 0.0, halfL = 0.0;
    double T = 0.0;
    double dt_samp = 0.0;
    std::vector<int> type;
    std::vector<float> th; // [F * 3 * N]
    std::vector<float> is; // [F * 3 * N] if has_is

    bool load(const std::string& path) {
        std::ifstream fin(path, std::ios::binary);
        if (!fin) return false;
        int32_t magic = 0, n32 = 0, nf32 = 0, dis32 = 0;
        fin.read((char*)&magic, 4);
        if (magic != 0x474C4153) return false;
        fin.read((char*)&n32, 4);
        fin.read((char*)&nf32, 4);
        fin.read((char*)&dis32, 4);
        fin.read((char*)&L, 8);
        fin.read((char*)&T, 8);
        fin.read((char*)&dt_samp, 8);
        N = n32; F = nf32; has_is = dis32;
        invL = 1.0 / L; halfL = 0.5 * L;
        std::vector<int32_t> t32(N);
        fin.read((char*)t32.data(), N * 4);
        type.assign(t32.begin(), t32.end());
        th.resize((size_t)F * 3 * N);
        if (has_is) is.resize((size_t)F * 3 * N);
        for (int f = 0; f < F; ++f) {
            fin.read((char*)&th[(size_t)f * 3 * N], 3 * N * sizeof(float));
            if (has_is) fin.read((char*)&is[(size_t)f * 3 * N], 3 * N * sizeof(float));
        }
        return (bool)fin;
    }

    inline double wrap(double v) const {
        v -= L * std::floor(v * invL);
        if (v >= L) v -= L;
        if (v < 0.0) v += L;
        return v;
    }
    inline double min_img(double d) const {
        if (d > halfL) d -= L;
        else if (d < -halfL) d += L;
        return d;
    }
};

struct FrameLFS {
    std::vector<uint8_t> in_lfs;     // N
    std::vector<uint8_t> is_center;  // N
    std::vector<int> centers;        // unique center particle IDs
    int n_clusters = 0;
    int one_way_extra = 0;
};

// Exact Malins (2013) TCC 11A detector (modified Voronoi rc=2.0, fc=1.0)
FrameLFS detect_tcc_11A(const float* coords, int N, double L, double rc = 2.0, double fc = 1.0) {
    const double invL = 1.0 / L, halfL = 0.5 * L;
    const double rc2 = rc * rc;
    auto wrap = [&](double v) {
        v -= L * std::floor(v * invL);
        if (v >= L) v -= L;
        if (v < 0.0) v += L;
        return v;
    };
    auto min_img = [&](double d) {
        if (d > halfL) d -= L;
        else if (d < -halfL) d += L;
        return d;
    };

    std::vector<double> wx(N), wy(N), wz(N);
    for (int i = 0; i < N; ++i) {
        wx[i] = wrap((double)coords[3 * i + 0]);
        wy[i] = wrap((double)coords[3 * i + 1]);
        wz[i] = wrap((double)coords[3 * i + 2]);
    }

    // Cell list
    int nc = std::max(3, (int)std::floor(L / rc));
    double invcs = (double)nc / L;
    std::vector<int> head(nc * nc * nc, -1), next(N, -1);
    for (int i = 0; i < N; ++i) {
        int cx = std::min(nc - 1, std::max(0, (int)(wx[i] * invcs)));
        int cy = std::min(nc - 1, std::max(0, (int)(wy[i] * invcs)));
        int cz = std::min(nc - 1, std::max(0, (int)(wz[i] * invcs)));
        int cid = (cx * nc + cy) * nc + cz;
        next[i] = head[cid];
        head[cid] = i;
    }

    std::vector<std::vector<int>> adj(N);
    std::vector<std::pair<double, int>> cands;
    cands.reserve(80);
    std::vector<uint8_t> keep;

    for (int i = 0; i < N; ++i) {
        cands.clear();
        double xi = wx[i], yi = wy[i], zi = wz[i];
        int cx = std::min(nc - 1, std::max(0, (int)(xi * invcs)));
        int cy = std::min(nc - 1, std::max(0, (int)(yi * invcs)));
        int cz = std::min(nc - 1, std::max(0, (int)(zi * invcs)));
        if (nc <= 3) {
            for (int j = 0; j < N; ++j) {
                if (j == i) continue;
                double dx = min_img(xi - wx[j]);
                double dy = min_img(yi - wy[j]);
                double dz = min_img(zi - wz[j]);
                double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 < rc2) cands.push_back({r2, j});
            }
        } else {
            for (int ox = -1; ox <= 1; ++ox) {
                int nx = cx + ox; if (nx < 0) nx += nc; else if (nx >= nc) nx -= nc;
                for (int oy = -1; oy <= 1; ++oy) {
                    int ny = cy + oy; if (ny < 0) ny += nc; else if (ny >= nc) ny -= nc;
                    for (int oz = -1; oz <= 1; ++oz) {
                        int nz = cz + oz; if (nz < 0) nz += nc; else if (nz >= nc) nz -= nc;
                        int cid = (nx * nc + ny) * nc + nz;
                        for (int j = head[cid]; j != -1; j = next[j]) {
                            if (j == i) continue;
                            double dx = min_img(xi - wx[j]);
                            double dy = min_img(yi - wy[j]);
                            double dz = min_img(zi - wz[j]);
                            double r2 = dx * dx + dy * dy + dz * dz;
                            if (r2 < rc2) cands.push_back({r2, j});
                        }
                    }
                }
            }
        }
        std::sort(cands.begin(), cands.end());
        int M = (int)cands.size();
        keep.assign(M, 1);
        // Precompute displacements from i to each cand
        std::vector<double> dxv(M), dyv(M), dzv(M);
        for (int a = 0; a < M; ++a) {
            int j = cands[a].second;
            dxv[a] = min_img(xi - wx[j]);
            dyv[a] = min_img(yi - wy[j]);
            dzv[a] = min_img(zi - wz[j]);
        }
        // Exact Malins voronoi_bonds.c Remove_Unbonded_Neighbours
        for (int k = 0; k < M - 1; ++k) {
            double rikx = dxv[k], riky = dyv[k], rikz = dzv[k];
            double rik2 = cands[k].first;
            for (int j = k + 1; j < M; ++j) {
                if (!keep[j]) continue;
                double rijx = dxv[j], rijy = dyv[j], rijz = dzv[j];
                double rjkx = min_img(wx[cands[j].second] - wx[cands[k].second]);
                double rjky = min_img(wy[cands[j].second] - wy[cands[k].second]);
                double rjkz = min_img(wz[cands[j].second] - wz[cands[k].second]);
                double x1 = (rijx * rikx + rijy * riky + rijz * rikz)
                          - (rijx * rjkx + rijy * rjky + rijz * rjkz);
                double x2 = rik2 + (rjkx * rjkx + rjky * rjky + rjkz * rjkz);
                if (x1 / x2 - fc > 1e-10) keep[j] = 0;
            }
        }
        adj[i].reserve(20);
        for (int a = 0; a < M; ++a) {
            if (keep[a]) adj[i].push_back(cands[a].second);
        }
    }

    // Symmetrize & sort bond lists
    for (int i = 0; i < N; ++i) std::sort(adj[i].begin(), adj[i].end());
    for (int i = 0; i < N; ++i) {
        for (int j : adj[i]) {
            if (!std::binary_search(adj[j].begin(), adj[j].end(), i)) {
                adj[j].push_back(i);
                std::sort(adj[j].begin(), adj[j].end());
            }
        }
    }

    auto bonded = [&](int a, int b) -> bool {
        return std::binary_search(adj[a].begin(), adj[a].end(), b);
    };

    // Find all sp4c (6A) clusters: 4-ring + 2 common spindles
    std::vector<std::array<int, 6>> sp4c;
    sp4c.reserve(N * 2);
    std::vector<std::vector<int>> sp_to_c(N);

    for (int n0 = 0; n0 < N; ++n0) {
        const auto& a0 = adj[n0];
        int d0 = (int)a0.size();
        for (int ia = 0; ia < d0; ++ia) {
            int n1 = a0[ia];
            if (n1 <= n0) continue;
            for (int ib = ia + 1; ib < d0; ++ib) {
                int n2 = a0[ib]; // n2 > n1 > n0
                if (bonded(n1, n2)) continue; // would be sp3
                for (int n3 : adj[n1]) {
                    if (n3 <= n0 || n3 == n2) continue;
                    if (bonded(n0, n3)) continue;
                    if (!bonded(n2, n3)) continue;
                    // Induced 4-ring (n0, n1, n3, n2). Find common spindles.
                    int nsp = 0;
                    int sp[2] = {-1, -1};
                    for (int s : a0) {
                        if (s == n1 || s == n2) continue;
                        if (bonded(n1, s) && bonded(n2, s) && bonded(n3, s)) {
                            if (nsp < 2) sp[nsp] = s;
                            nsp++;
                            if (nsp > 2) break;
                        }
                    }
                    if (nsp == 2) {
                        int cid = (int)sp4c.size();
                        int s0 = std::min(sp[0], sp[1]);
                        int s1 = std::max(sp[0], sp[1]);
                        sp4c.push_back({n0, n1, n3, n2, s0, s1});
                        sp_to_c[s0].push_back(cid);
                        sp_to_c[s1].push_back(cid);
                    }
                }
            }
        }
    }

    // Find all 11A clusters (exact 11A.c logic)
    FrameLFS res;
    res.in_lfs.assign(N, 0);
    res.is_center.assign(N, 0);

    for (int scom = 0; scom < N; ++scom) {
        const auto& clist = sp_to_c[scom];
        int nc_s = (int)clist.size();
        for (int a = 0; a < nc_s; ++a) {
            int id1 = clist[a];
            const auto& c1 = sp4c[id1];
            int u1 = (c1[4] == scom) ? c1[5] : c1[4];
            for (int b = a + 1; b < nc_s; ++b) {
                int id2 = clist[b];
                const auto& c2 = sp4c[id2];
                int u2 = (c2[4] == scom) ? c2[5] : c2[4];
                if (u1 == u2) continue; // 2 common spindles

                // Disjoint rings + uncommon spindles distinct from rings
                bool overlap = false;
                for (int r1 = 0; r1 < 4 && !overlap; ++r1) {
                    if (c1[r1] == u2) overlap = true;
                    for (int r2 = 0; r2 < 4; ++r2) {
                        if (c1[r1] == c2[r2]) { overlap = true; break; }
                    }
                }
                for (int r2 = 0; r2 < 4 && !overlap; ++r2) {
                    if (c2[r2] == u1) overlap = true;
                }
                if (overlap) continue;

                // Each particle in ring 1 has exactly 2 bonds to ring 2
                bool ok1 = true;
                for (int r1 = 0; r1 < 4; ++r1) {
                    int nb = 0;
                    for (int r2 = 0; r2 < 4; ++r2) if (bonded(c1[r1], c2[r2])) nb++;
                    if (nb != 2) { ok1 = false; break; }
                }
                if (!ok1) continue;

                // Also verify ring 2 -> ring 1 symmetry
                bool ok2 = true;
                for (int r2 = 0; r2 < 4; ++r2) {
                    int nb = 0;
                    for (int r1 = 0; r1 < 4; ++r1) if (bonded(c2[r2], c1[r1])) nb++;
                    if (nb != 2) { ok2 = false; break; }
                }
                if (!ok2) { res.one_way_extra++; continue; }

                res.n_clusters++;
                for (int r = 0; r < 4; ++r) {
                    res.in_lfs[c1[r]] = 1;
                    res.in_lfs[c2[r]] = 1;
                }
                res.in_lfs[u1] = 1;
                res.in_lfs[u2] = 1;
                res.in_lfs[scom] = 1;
                res.is_center[scom] = 1;
            }
        }
    }
    for (int i = 0; i < N; ++i) if (res.is_center[i]) res.centers.push_back(i);
    return res;
}

struct Excitation {
    int pid;
    int f0;       // integer frame closest to t_c
    double t0;    // continuous excitation time (LJ units)
    double dt;    // tanh duration parameter (2*w)
    double dx;    // fitted jump amplitude
    double x, y, z; // wrapped position at f0
};

// Continuous sliding-window persistent excitation detector (Keys 2011 / Ortlieb 2023 / Lang 2025)
std::vector<Excitation> detect_excitations(const float* coords, int N, int F, double L, double dt_samp,
                                           double a_thresh, double t_a, double t_pers,
                                           double dt_frac_max = 0.75) {
    const double invL = 1.0 / L;
    auto wrap = [&](double v) {
        v -= L * std::floor(v * invL);
        if (v >= L) v -= L;
        if (v < 0.0) v += L;
        return v;
    };

    int W = std::max(2, (int)std::llround(t_a / dt_samp));
    int P = std::max(W, (int)std::llround(t_pers / dt_samp));
    std::vector<Excitation> exs;
    if (F <= W + P + 2) return exs;

    std::vector<double> px(F + 1), py(F + 1), pz(F + 1);
    std::vector<double> h(F, 0.0);

    for (int i = 0; i < N; ++i) {
        px[0] = py[0] = pz[0] = 0.0;
        for (int f = 0; f < F; ++f) {
            size_t off = ((size_t)f * N + i) * 3;
            px[f + 1] = px[f] + (double)coords[off + 0];
            py[f + 1] = py[f] + (double)coords[off + 1];
            pz[f + 1] = pz[f] + (double)coords[off + 2];
        }
        // Quick global check: skip particles whose total bounding box is < a_thresh
        double minx = 1e30, maxx = -1e30, miny = 1e30, maxy = -1e30, minz = 1e30, maxz = -1e30;
        for (int f = 0; f < F; ++f) {
            size_t off = ((size_t)f * N + i) * 3;
            double x = coords[off], y = coords[off + 1], z = coords[off + 2];
            if (x < minx) minx = x; if (x > maxx) maxx = x;
            if (y < miny) miny = y; if (y > maxy) maxy = y;
            if (z < minz) minz = z; if (z > maxz) maxz = z;
        }
        double diag2 = (maxx - minx) * (maxx - minx) + (maxy - miny) * (maxy - miny) + (maxz - minz) * (maxz - minz);
        if (diag2 < a_thresh * a_thresh) continue;

        double invW = 1.0 / W;
        std::fill(h.begin(), h.end(), 0.0);
        int f_start = W;
        int f_end = F - P;
        for (int f = f_start; f <= f_end; ++f) {
            double bx = (px[f] - px[f - W]) * invW;
            double by = (py[f] - py[f - W]) * invW;
            double bz = (pz[f] - pz[f - W]) * invW;
            double ax = (px[f + W] - px[f]) * invW;
            double ay = (py[f + W] - py[f]) * invW;
            double az = (pz[f + W] - pz[f]) * invW;
            double dx = ax - bx, dy = ay - by, dz = az - bz;
            h[f] = std::sqrt(dx * dx + dy * dy + dz * dz);
        }

        // Greedy selection of well-separated local maxima of h[f] >= a_thresh (separation >= W)
        std::vector<int> peaks;
        for (int f = f_start; f <= f_end; ++f) {
            if (h[f] < a_thresh) continue;
            // Check local max within +-W/2
            int lo = std::max(f_start, f - W / 2);
            int hi = std::min(f_end, f + W / 2);
            bool is_max = true;
            for (int g = lo; g <= hi; ++g) {
                if (h[g] > h[f] || (h[g] == h[f] && g < f)) { is_max = false; break; }
            }
            if (is_max) {
                if (!peaks.empty() && f - peaks.back() < W) {
                    if (h[f] > h[peaks.back()]) peaks.back() = f;
                } else {
                    peaks.push_back(f);
                }
            }
        }

        for (int fp : peaks) {
            // Persistence check: average position in [fp + P - W, fp + P] must stay >= a_thresh from pre-jump
            double bx = (px[fp] - px[fp - W]) * invW;
            double by = (py[fp] - py[fp - W]) * invW;
            double bz = (pz[fp] - pz[fp - W]) * invW;
            double ax = (px[fp + W] - px[fp]) * invW;
            double ay = (py[fp + W] - py[fp]) * invW;
            double az = (pz[fp + W] - pz[fp]) * invW;
            double ux = ax - bx, uy = ay - by, uz = az - bz;
            double unorm = std::sqrt(ux * ux + uy * uy + uz * uz);
            if (unorm < a_thresh) continue;

            double px_post = (px[fp + P] - px[fp + P - W]) * invW;
            double py_post = (py[fp + P] - py[fp + P - W]) * invW;
            double pz_post = (pz[fp + P] - pz[fp + P - W]) * invW;
            double pdx = px_post - bx, pdy = py_post - by, pdz = pz_post - bz;
            if (pdx * pdx + pdy * pdy + pdz * pdz < a_thresh * a_thresh) continue;

            ux /= unorm; uy /= unorm; uz /= unorm;

            // Project 1D coordinate q(k) over [fp - W, fp + W]
            int npts = 2 * W + 1;
            std::vector<double> ts(npts), qs(npts);
            for (int k = 0; k < npts; ++k) {
                int f = fp - W + k;
                ts[k] = (f - fp) * dt_samp;
                size_t off = ((size_t)f * N + i) * 3;
                qs[k] = ((double)coords[off] - bx) * ux
                      + ((double)coords[off + 1] - by) * uy
                      + ((double)coords[off + 2] - bz) * uz;
            }

            // Fit q(t) = q0 + 0.5*A*(1 + tanh((t - tc)/w)) via grid search + coordinate refinement
            // (fast, globally optimal, never diverges!)
            double best_sse = 1e30;
            double best_tc = 0.0, best_w = 0.1 * t_a, best_A = unorm, best_q0 = 0.0;

            auto eval_fit = [&](double tc, double w, double& q0_out, double& A_out) -> double {
                double s1 = 0, sg = 0, sgg = 0, sy = 0, sgy = 0;
                double invw = 1.0 / w;
                for (int k = 0; k < npts; ++k) {
                    double g = 0.5 * (1.0 + std::tanh((ts[k] - tc) * invw));
                    s1 += 1.0; sg += g; sgg += g * g;
                    sy += qs[k]; sgy += g * qs[k];
                }
                double det = s1 * sgg - sg * sg;
                if (det < 1e-12) return 1e30;
                double q0 = (sgg * sy - sg * sgy) / det;
                double A = (s1 * sgy - sg * sy) / det;
                double sse = 0.0;
                for (int k = 0; k < npts; ++k) {
                    double g = 0.5 * (1.0 + std::tanh((ts[k] - tc) * invw));
                    double r = qs[k] - (q0 + A * g);
                    sse += r * r;
                }
                q0_out = q0; A_out = A;
                return sse;
            };

            // Coarse grid over tc in [-0.4*t_a, 0.4*t_a] and w in [0.25*dt_samp, 0.6*t_a]
            double w_grid[10] = {
                0.25 * dt_samp, 0.5 * dt_samp, 1.0 * dt_samp, 2.0 * dt_samp,
                0.05 * t_a, 0.10 * t_a, 0.18 * t_a, 0.30 * t_a, 0.45 * t_a, 0.60 * t_a
            };
            for (int itc = -4; itc <= 4; ++itc) {
                double tc = itc * 0.1 * t_a;
                for (int iw = 0; iw < 10; ++iw) {
                    double q0, A;
                    double sse = eval_fit(tc, w_grid[iw], q0, A);
                    if (sse < best_sse) {
                        best_sse = sse; best_tc = tc; best_w = w_grid[iw]; best_A = A; best_q0 = q0;
                    }
                }
            }
            // Local refinement (Nelder-Mead / pattern search)
            double step_tc = 0.05 * t_a, step_w = 0.3 * best_w;
            for (int iter = 0; iter < 8; ++iter) {
                bool improved = false;
                for (int dtc = -1; dtc <= 1; ++dtc) {
                    for (int dw = -1; dw <= 1; ++dw) {
                        if (dtc == 0 && dw == 0) continue;
                        double tc = best_tc + dtc * step_tc;
                        double w = best_w + dw * step_w;
                        if (w < 0.15 * dt_samp || w > 0.9 * t_a) continue;
                        if (std::abs(tc) > 0.5 * t_a) continue;
                        double q0, A;
                        double sse = eval_fit(tc, w, q0, A);
                        if (sse < best_sse) {
                            best_sse = sse; best_tc = tc; best_w = w; best_A = A; best_q0 = q0;
                            improved = true;
                        }
                    }
                }
                if (!improved) { step_tc *= 0.5; step_w *= 0.5; }
            }

            double dur = 2.0 * best_w; // width over which tanh goes from -0.76 to +0.76
            if (dur > dt_frac_max * t_a) continue; // exclude slow steady drift
            if (best_A < a_thresh) continue;

            double t_exact = fp * dt_samp + best_tc;
            int f_exact = std::min(F - 1, std::max(0, (int)std::llround(t_exact / dt_samp)));
            size_t off = ((size_t)f_exact * N + i) * 3;
            exs.push_back({i, f_exact, t_exact, dur, best_A,
                           wrap(coords[off]), wrap(coords[off + 1]), wrap(coords[off + 2])});
        }
    }
    return exs;
}

// Connected components of a subset of particles with cutoff r_cl using wrapped positions at frame f
struct ClusterRes {
    std::vector<int> cid;        // -1 if not in subset, else cluster ID 0..n_cl-1
    std::vector<int> csize;      // size of each cluster
    int n_clusters = 0;          // clusters of size >= 1
    int n_clusters_ge2 = 0;      // clusters of size >= 2
    std::vector<uint8_t> in_crr_ge2; // size N: belongs to cluster of size >= 2
};

ClusterRes cluster_particles(const std::vector<uint8_t>& active, const float* coords,
                             int N, double L, double r_cl) {
    const double invL = 1.0 / L, halfL = 0.5 * L, rc2 = r_cl * r_cl;
    auto min_img = [&](double d) {
        if (d > halfL) d -= L;
        else if (d < -halfL) d += L;
        return d;
    };
    std::vector<int> ids;
    for (int i = 0; i < N; ++i) if (active[i]) ids.push_back(i);
    int M = (int)ids.size();
    std::vector<int> par(M);
    std::iota(par.begin(), par.end(), 0);
    auto find = [&](int x) {
        while (par[x] != x) { par[x] = par[par[x]]; x = par[x]; }
        return x;
    };
    auto unite = [&](int a, int b) {
        a = find(a); b = find(b);
        if (a != b) par[a] = b;
    };
    for (int a = 0; a < M; ++a) {
        int i = ids[a];
        double xi = coords[3 * i], yi = coords[3 * i + 1], zi = coords[3 * i + 2];
        for (int b = a + 1; b < M; ++b) {
            int j = ids[b];
            double dx = min_img(xi - coords[3 * j]);
            double dy = min_img(yi - coords[3 * j + 1]);
            double dz = min_img(zi - coords[3 * j + 2]);
            if (dx * dx + dy * dy + dz * dz < rc2) unite(a, b);
        }
    }
    ClusterRes res;
    res.cid.assign(N, -1);
    res.in_crr_ge2.assign(N, 0);
    std::vector<int> root_to_cid(M, -1);
    for (int a = 0; a < M; ++a) {
        int r = find(a);
        if (root_to_cid[r] == -1) {
            root_to_cid[r] = res.n_clusters++;
            res.csize.push_back(0);
        }
        int c = root_to_cid[r];
        res.cid[ids[a]] = c;
        res.csize[c]++;
    }
    for (int c = 0; c < res.n_clusters; ++c) if (res.csize[c] >= 2) res.n_clusters_ge2++;
    for (int i = 0; i < N; ++i) {
        if (res.cid[i] >= 0 && res.csize[res.cid[i]] >= 2) res.in_crr_ge2[i] = 1;
    }
    return res;
}

// String-like CRR detector (Donati 1998 / Ortlieb 2023): min(|r_i(t)-r_j(0)|, |r_j(t)-r_i(0)|) < delta
ClusterRes cluster_strings(const std::vector<uint8_t>& active, const float* c0, const float* ct,
                           int N, double L, double delta = 0.6) {
    const double halfL = 0.5 * L, d2 = delta * delta;
    auto min_img = [&](double d) {
        if (d > halfL) d -= L;
        else if (d < -halfL) d += L;
        return d;
    };
    std::vector<int> ids;
    for (int i = 0; i < N; ++i) if (active[i]) ids.push_back(i);
    int M = (int)ids.size();
    std::vector<int> par(M);
    std::iota(par.begin(), par.end(), 0);
    auto find = [&](int x) {
        while (par[x] != x) { par[x] = par[par[x]]; x = par[x]; }
        return x;
    };
    auto unite = [&](int a, int b) { a = find(a); b = find(b); if (a != b) par[a] = b; };

    for (int a = 0; a < M; ++a) {
        int i = ids[a];
        double xi0 = c0[3 * i], yi0 = c0[3 * i + 1], zi0 = c0[3 * i + 2];
        double xit = ct[3 * i], yit = ct[3 * i + 1], zit = ct[3 * i + 2];
        for (int b = a + 1; b < M; ++b) {
            int j = ids[b];
            double dx1 = min_img(xit - c0[3 * j]);
            double dy1 = min_img(yit - c0[3 * j + 1]);
            double dz1 = min_img(zit - c0[3 * j + 2]);
            double r1 = dx1 * dx1 + dy1 * dy1 + dz1 * dz1;
            double dx2 = min_img(ct[3 * j] - xi0);
            double dy2 = min_img(ct[3 * j + 1] - yi0);
            double dz2 = min_img(ct[3 * j + 2] - zi0);
            double r2 = dx2 * dx2 + dy2 * dy2 + dz2 * dz2;
            if (std::min(r1, r2) < d2) unite(a, b);
        }
    }
    ClusterRes res;
    res.cid.assign(N, -1);
    res.in_crr_ge2.assign(N, 0);
    std::vector<int> root_to_cid(M, -1);
    for (int a = 0; a < M; ++a) {
        int r = find(a);
        if (root_to_cid[r] == -1) {
            root_to_cid[r] = res.n_clusters++;
            res.csize.push_back(0);
        }
        int c = root_to_cid[r];
        res.cid[ids[a]] = c;
        res.csize[c]++;
    }
    for (int c = 0; c < res.n_clusters; ++c) if (res.csize[c] >= 2) res.n_clusters_ge2++;
    for (int i = 0; i < N; ++i) {
        if (res.cid[i] >= 0 && res.csize[res.cid[i]] >= 2) res.in_crr_ge2[i] = 1;
    }
    return res;
}

// Synthetic unit test for TCC 11A on an ideal bicapped square antiprism
void run_tcc_unit_test() {
    // Ideal 11A bicapped square antiprism (center at origin, two rotated squares at z=+-h, two caps at z=+-zcap)
    const double L = 20.0;
    const double R = 0.85, h = 0.52, zcap = 1.15;
    std::vector<float> c(11 * 3);
    // Center = 0
    c[0] = 10.0f; c[1] = 10.0f; c[2] = 10.0f;
    // Bottom square (1..4)
    for (int k = 0; k < 4; ++k) {
        double ang = k * M_PI / 2.0;
        c[3 * (1 + k) + 0] = (float)(10.0 + R * std::cos(ang));
        c[3 * (1 + k) + 1] = (float)(10.0 + R * std::sin(ang));
        c[3 * (1 + k) + 2] = (float)(10.0 - h);
    }
    // Top square rotated by pi/4 (5..8)
    for (int k = 0; k < 4; ++k) {
        double ang = k * M_PI / 2.0 + M_PI / 4.0;
        c[3 * (5 + k) + 0] = (float)(10.0 + R * std::cos(ang));
        c[3 * (5 + k) + 1] = (float)(10.0 + R * std::sin(ang));
        c[3 * (5 + k) + 2] = (float)(10.0 + h);
    }
    // Bottom & top caps (9, 10)
    c[3 * 9 + 0] = 10.0f; c[3 * 9 + 1] = 10.0f; c[3 * 9 + 2] = (float)(10.0 - zcap);
    c[3 * 10 + 0] = 10.0f; c[3 * 10 + 1] = 10.0f; c[3 * 10 + 2] = (float)(10.0 + zcap);

    FrameLFS fl = detect_tcc_11A(c.data(), 11, L, 2.0, 1.0);
    int n_in = 0;
    for (auto v : fl.in_lfs) n_in += v;
    std::printf("TCC_UNIT_TEST ideal_11A: n_clusters=%d n_in_lfs=%d/11 center0=%d one_way_extra=%d\n",
                fl.n_clusters, n_in, (int)fl.is_center[0], fl.one_way_extra);
}

int main(int argc, char** argv) {
    std::string traj_path = "";
    std::string out_json = "";
    int use_is = 1;
    double a_thresh = 0.5;
    double t_a = 40.0;
    double t_pers = 120.0;
    double r_cl = 1.3;
    double crr_frac = 0.05;
    double r_fixed = 0.5;
    double r_erode = 2.0;
    double dt_causal_frac = 0.25; // causal window before dissolution = min(tau_W * frac, max(t_a, 100))
    double tau_override = -1.0;
    double k_val = -1.0;
    bool unit_test = false;

    for (int i = 1; i < argc; ++i) {
        std::string k = argv[i];
        auto next = [&]() { return std::string(argv[++i]); };
        if (k == "--traj") traj_path = next();
        else if (k == "--out") out_json = next();
        else if (k == "--use_is") use_is = std::stoi(next());
        else if (k == "--a") a_thresh = std::stod(next());
        else if (k == "--t_a") t_a = std::stod(next());
        else if (k == "--t_pers") t_pers = std::stod(next());
        else if (k == "--r_cl") r_cl = std::stod(next());
        else if (k == "--crr_frac") crr_frac = std::stod(next());
        else if (k == "--r_fixed") r_fixed = std::stod(next());
        else if (k == "--r_erode") r_erode = std::stod(next());
        else if (k == "--tau_crr") tau_override = std::stod(next());
        else if (k == "--k") k_val = std::stod(next());
        else if (k == "--unit_test") unit_test = true;
    }

    if (unit_test) { run_tcc_unit_test(); if (traj_path.empty()) return 0; }

    Traj tr;
    if (!tr.load(traj_path)) {
        std::cerr << "Failed to load trajectory " << traj_path << "\n";
        return 1;
    }
    const int N = tr.N, F = tr.F;
    const double L = tr.L, dt_samp = tr.dt_samp;
    const double rho = N / (L * L * L);
    if (k_val < 0.0) k_val = 7.25 * std::cbrt(rho / 1.20);

    const float* coords = (use_is && tr.has_is) ? tr.is.data() : tr.th.data();
    const float* th_coords = tr.th.data();

    // ------------------------------------------------------------------
    // 1. Dynamics: F_s(k,t) (full, h1, h2), MSD, alpha_2(t), t*
    // ------------------------------------------------------------------
    // Build log-spaced lag grid
    std::vector<int> lags;
    for (int df = 1; df < F - 1; ) {
        lags.push_back(df);
        int next_df = std::max(df + 1, (int)std::llround(df * 1.15));
        df = next_df;
    }
    // 6 isotropic wavevectors of length k_val along axes + diagonals
    const double kdirs[9][3] = {
        {1,0,0}, {0,1,0}, {0,0,1},
        {0.70710678, 0.70710678, 0}, {0.70710678, -0.70710678, 0},
        {0.70710678, 0, 0.70710678}, {0.70710678, 0, -0.70710678},
        {0, 0.70710678, 0.70710678}, {0, 0.70710678, -0.70710678}
    };

    auto compute_dyn_range = [&](int f_beg, int f_end, std::vector<double>& fs_out,
                                 std::vector<double>& msd_out, std::vector<double>& a2_out) {
        int span = f_end - f_beg;
        fs_out.assign(lags.size(), 0.0);
        msd_out.assign(lags.size(), 0.0);
        a2_out.assign(lags.size(), 0.0);
        for (size_t li = 0; li < lags.size(); ++li) {
            int df = lags[li];
            if (df >= span) { fs_out[li] = -1.0; continue; }
            int max_orig = 60;
            int step_o = std::max(1, (span - df) / max_orig);
            double s_fs = 0.0, s_r2 = 0.0, s_r4 = 0.0;
            long long cnt_A = 0, cnt_all = 0;
            for (int f0 = f_beg; f0 + df < f_end; f0 += step_o) {
                const float* c0 = &th_coords[(size_t)f0 * 3 * N];
                const float* c1 = &th_coords[(size_t)(f0 + df) * 3 * N];
                for (int i = 0; i < N; ++i) {
                    double dx = c1[3 * i] - c0[3 * i];
                    double dy = c1[3 * i + 1] - c0[3 * i + 1];
                    double dz = c1[3 * i + 2] - c0[3 * i + 2];
                    double r2 = dx * dx + dy * dy + dz * dz;
                    s_r2 += r2;
                    s_r4 += r2 * r2;
                    cnt_all++;
                    if (tr.type[i] == 0) {
                        double csum = 0.0;
                        for (int d = 0; d < 9; ++d) {
                            csum += std::cos(k_val * (kdirs[d][0] * dx + kdirs[d][1] * dy + kdirs[d][2] * dz));
                        }
                        s_fs += csum / 9.0;
                        cnt_A++;
                    }
                }
            }
            fs_out[li] = s_fs / cnt_A;
            double m2 = s_r2 / cnt_all;
            double m4 = s_r4 / cnt_all;
            msd_out[li] = m2;
            a2_out[li] = (m2 > 1e-12) ? (3.0 * m4 / (5.0 * m2 * m2) - 1.0) : 0.0;
        }
    };

    std::vector<double> fs_all, msd_all, a2_all, fs_h1, msd_h1, a2_h1, fs_h2, msd_h2, a2_h2;
    compute_dyn_range(0, F, fs_all, msd_all, a2_all);
    compute_dyn_range(0, F / 2, fs_h1, msd_h1, a2_h1);
    compute_dyn_range(F / 2, F, fs_h2, msd_h2, a2_h2);

    auto find_tau_alpha = [&](const std::vector<double>& fs) -> double {
        const double target = std::exp(-1.0);
        for (size_t li = 1; li < lags.size(); ++li) {
            if (fs[li] < 0.0) break;
            if (fs[li] <= target && fs[li - 1] > target) {
                double t0 = lags[li - 1] * dt_samp, t1 = lags[li] * dt_samp;
                double frac = (std::log(fs[li - 1]) - (-1.0)) / (std::log(fs[li - 1]) - std::log(std::max(1e-6, fs[li])));
                return t0 * std::pow(t1 / t0, std::max(0.0, std::min(1.0, frac)));
            }
        }
        return -1.0;
    };
    double tau_alpha = find_tau_alpha(fs_all);
    double tau_alpha_h1 = find_tau_alpha(fs_h1);
    double tau_alpha_h2 = find_tau_alpha(fs_h2);

    // Find t* (peak of alpha_2)
    double a2_max = -1.0, t_star = -1.0;
    int df_star = 1;
    for (size_t li = 0; li < lags.size(); ++li) {
        if (fs_all[li] < 0.0) break;
        if (a2_all[li] > a2_max) {
            a2_max = a2_all[li];
            df_star = lags[li];
            t_star = df_star * dt_samp;
        }
    }

    // Also find tau_crr where top-5% cluster count is minimized (Ortlieb Fig. 5b)
    double tau_crr_mincl = t_star;
    int min_ncl = N + 1;
    for (size_t li = 0; li < lags.size(); ++li) {
        int df = lags[li];
        if (df * dt_samp < 5.0 || df >= F / 2) continue;
        // Average cluster count over up to 8 origins
        int n_orig = 0;
        double avg_cl = 0.0;
        int step = std::max(1, (F - df) / 8);
        for (int f0 = 0; f0 + df < F && n_orig < 8; f0 += step) {
            const float* c0 = &coords[(size_t)f0 * 3 * N];
            const float* c1 = &coords[(size_t)(f0 + df) * 3 * N];
            std::vector<std::pair<double, int>> dr2(N);
            for (int i = 0; i < N; ++i) {
                double dx = c1[3 * i] - c0[3 * i], dy = c1[3 * i + 1] - c0[3 * i + 1], dz = c1[3 * i + 2] - c0[3 * i + 2];
                dr2[i] = {dx * dx + dy * dy + dz * dz, i};
            }
            int k_top = std::max(2, (int)std::llround(crr_frac * N));
            std::nth_element(dr2.begin(), dr2.begin() + (N - k_top), dr2.end());
            std::vector<uint8_t> act(N, 0);
            for (int m = N - k_top; m < N; ++m) act[dr2[m].second] = 1;
            auto cl = cluster_particles(act, c0, N, L, r_cl);
            avg_cl += cl.n_clusters;
            n_orig++;
        }
        avg_cl /= std::max(1, n_orig);
        if (avg_cl < min_ncl) {
            min_ncl = (int)std::llround(avg_cl);
            tau_crr_mincl = df * dt_samp;
        }
    }

    double tau_W = (tau_override > 0.0) ? tau_override : t_star;
    if (tau_W < 2.0 * t_a) tau_W = std::max(t_star, 2.0 * t_a);
    int df_W = std::max(4, (int)std::llround(tau_W / dt_samp));
    if (df_W >= F - 2) { df_W = std::max(4, F / 2); tau_W = df_W * dt_samp; }

    // ------------------------------------------------------------------
    // 2. Exact TCC 11A LFS at every frame + survival S_LFS(dt)
    // ------------------------------------------------------------------
    std::vector<FrameLFS> lfs_frames(F);
    double f_lfs_sum = 0.0, f_lfs_h1 = 0.0, f_lfs_h2 = 0.0;
    double n_11a_sum = 0.0;
    int one_way_tot = 0;
    for (int f = 0; f < F; ++f) {
        lfs_frames[f] = detect_tcc_11A(&coords[(size_t)f * 3 * N], N, L, 2.0, 1.0);
        int cnt = 0;
        for (int i = 0; i < N; ++i) cnt += lfs_frames[f].in_lfs[i];
        double frac = (double)cnt / N;
        f_lfs_sum += frac;
        if (f < F / 2) f_lfs_h1 += frac; else f_lfs_h2 += frac;
        n_11a_sum += lfs_frames[f].n_clusters;
        one_way_tot += lfs_frames[f].one_way_extra;
    }
    double f_lfs_inst = f_lfs_sum / F;
    f_lfs_h1 /= (F / 2);
    f_lfs_h2 /= (F - F / 2);

    // Continuous survival S_LFS^cont(dt) and autocorrelation C_LFS(dt)
    std::vector<double> S_cont(lags.size(), -1.0), C_lfs(lags.size(), -1.0);
    // Compute first-exit run lengths from every origin (strided)
    int orig_step = std::max(1, F / 80);
    std::vector<int> origins;
    for (int f0 = 0; f0 < F - 1; f0 += orig_step) origins.push_back(f0);
    std::vector<double> surv_num(lags.size(), 0.0), surv_den(lags.size(), 0.0);
    std::vector<double> corr_num(lags.size(), 0.0), corr_den(lags.size(), 0.0);

    double mean_life_sum = 0.0; long long mean_life_cnt = 0;
    for (int f0 : origins) {
        for (int i = 0; i < N; ++i) {
            if (!lfs_frames[f0].in_lfs[i]) continue;
            // Find first exit time (continuous survival)
            int f_exit = f0 + 1;
            while (f_exit < F && lfs_frames[f_exit].in_lfs[i]) f_exit++;
            int life = f_exit - f0;
            if (f_exit < F) { mean_life_sum += life * dt_samp; mean_life_cnt++; }
            for (size_t li = 0; li < lags.size(); ++li) {
                int df = lags[li];
                if (f0 + df >= F) break;
                surv_den[li] += 1.0;
                if (life > df) surv_num[li] += 1.0;
                corr_den[li] += 1.0;
                if (lfs_frames[f0 + df].in_lfs[i]) corr_num[li] += 1.0;
            }
        }
    }
    double tau_lfs_cont = 0.0;
    double tau_lfs_corr = -1.0;
    for (size_t li = 0; li < lags.size(); ++li) {
        if (surv_den[li] > 0) {
            S_cont[li] = surv_num[li] / surv_den[li];
            C_lfs[li] = corr_num[li] / corr_den[li];
            double dt_prev = (li == 0) ? 0.0 : lags[li - 1] * dt_samp;
            double dt_cur = lags[li] * dt_samp;
            double s_prev = (li == 0) ? 1.0 : S_cont[li - 1];
            tau_lfs_cont += 0.5 * (s_prev + S_cont[li]) * (dt_cur - dt_prev);
            double c_norm = (C_lfs[li] - f_lfs_inst) / std::max(1e-9, 1.0 - f_lfs_inst);
            if (tau_lfs_corr < 0.0 && c_norm <= std::exp(-1.0)) {
                double c_prev = (li == 0) ? 1.0 : (C_lfs[li - 1] - f_lfs_inst) / std::max(1e-9, 1.0 - f_lfs_inst);
                double frac = (c_prev - std::exp(-1.0)) / std::max(1e-9, c_prev - c_norm);
                tau_lfs_corr = dt_prev + std::max(0.0, std::min(1.0, frac)) * (dt_cur - dt_prev);
            }
        }
    }

    // ------------------------------------------------------------------
    // 3. Continuous Persistent Excitations
    // ------------------------------------------------------------------
    auto exs = detect_excitations(coords, N, F, L, dt_samp, a_thresh, t_a, t_pers);
    int W_a = std::max(2, (int)std::llround(t_a / dt_samp));
    int P_a = std::max(W_a, (int)std::llround(t_pers / dt_samp));
    double valid_ex_time = std::max(dt_samp, (F - W_a - P_a) * dt_samp);
    double c_a_rate = (double)exs.size() / (N * valid_ex_time); // excitations per particle per LJ unit
    double c_a_per1000 = c_a_rate * 1000.0;

    // ------------------------------------------------------------------
    // 4. Short-window Lang (2025) benchmark on 5*t_a windows
    // ------------------------------------------------------------------
    // For direct verification against Lang et al. (2025):
    // short window length = 5*t_a, long-lived LFS = >=80% occupancy in that window,
    // EX = particle has excitation inside that window.
    int df_short = std::min(F - P_a - W_a - 1, std::max(4, (int)std::llround(5.0 * t_a / dt_samp)));
    double lang_ex_in_lfs = 0, lang_ex_tot = 0, lang_lfs_tot = 0, lang_n_tot = 0;
    double lang_ex_in_inst = 0, lang_inst_tot = 0;
    const int ND_BINS = 30;
    const double D_MAX = 3.0;
    std::vector<double> hist_ex_d(ND_BINS, 0.0), hist_rand_d(ND_BINS, 0.0);

    if (df_short >= 4) {
        int step_sw = std::max(1, df_short / 2);
        for (int fs = W_a; fs + df_short <= F - P_a; fs += step_sw) {
            int fe = fs + df_short;
            std::vector<int> occ(N, 0);
            for (int f = fs; f < fe; ++f) {
                for (int i = 0; i < N; ++i) occ[i] += lfs_frames[f].in_lfs[i];
            }
            int thr80 = (int)std::ceil(0.80 * df_short);
            std::vector<uint8_t> ll_lfs(N, 0), ll_cen(N, 0);
            std::vector<int> cen_ids;
            for (int i = 0; i < N; ++i) {
                if (occ[i] >= thr80) ll_lfs[i] = 1;
            }
            // Centers of long-lived LFS (center occupancy >= 50% or in ll_lfs & center at midframe)
            int fmid = (fs + fe) / 2;
            for (int i = 0; i < N; ++i) {
                if (ll_lfs[i] && lfs_frames[fmid].is_center[i]) { ll_cen[i] = 1; cen_ids.push_back(i); }
            }
            std::vector<uint8_t> has_ex(N, 0);
            for (const auto& e : exs) {
                if (e.f0 >= fs && e.f0 < fe) has_ex[e.pid] = 1;
            }
            for (int i = 0; i < N; ++i) {
                lang_n_tot += 1.0;
                if (ll_lfs[i]) lang_lfs_tot += 1.0;
                if (lfs_frames[fmid].in_lfs[i]) lang_inst_tot += 1.0;
                if (has_ex[i]) {
                    lang_ex_tot += 1.0;
                    if (ll_lfs[i]) lang_ex_in_lfs += 1.0;
                    if (lfs_frames[fmid].in_lfs[i]) lang_ex_in_inst += 1.0;
                }
            }
            // Distance to closest long-lived LFS center at fmid (reproducing Lang Fig. 5c)
            if (!cen_ids.empty()) {
                const float* cm = &coords[(size_t)fmid * 3 * N];
                for (int i = 0; i < N; ++i) {
                    double dmin2 = 1e30;
                    double xi = cm[3 * i], yi = cm[3 * i + 1], zi = cm[3 * i + 2];
                    for (int c : cen_ids) {
                        double dx = tr.min_img(xi - cm[3 * c]);
                        double dy = tr.min_img(yi - cm[3 * c + 1]);
                        double dz = tr.min_img(zi - cm[3 * c + 2]);
                        double r2 = dx * dx + dy * dy + dz * dz;
                        if (r2 < dmin2) dmin2 = r2;
                    }
                    double d = std::sqrt(dmin2);
                    int b = (int)(d / D_MAX * ND_BINS);
                    if (b >= 0 && b < ND_BINS) {
                        hist_rand_d[b] += 1.0;
                        if (has_ex[i]) hist_ex_d[b] += 1.0;
                    }
                }
            }
        }
    }
    double P_ex_sw = (lang_n_tot > 0) ? lang_ex_tot / lang_n_tot : 0.0;
    double P_lfs_ll_sw = (lang_n_tot > 0) ? lang_lfs_tot / lang_n_tot : 0.0;
    double R_lfs_ex_ll = (lang_lfs_tot > 0 && P_ex_sw > 0) ? (lang_ex_in_lfs / lang_lfs_tot) / P_ex_sw : -1.0;
    double R_lfs_ex_inst = (lang_inst_tot > 0 && P_ex_sw > 0) ? (lang_ex_in_inst / lang_inst_tot) / P_ex_sw : -1.0;

    // ------------------------------------------------------------------
    // 5. Space-Time Excitation Pair Correlation g_ex(dr, dt) vs Time-Shuffled Null
    // ------------------------------------------------------------------
    const int NR_EX = 8;
    const double R_EX_MAX = 4.0; // bins of 0.5 sigma
    const int NT_EX = 8;
    double T_EX_MAX = std::min(tau_W, 0.5 * valid_ex_time);
    std::vector<double> gex_obs(NR_EX * NT_EX, 0.0), gex_null(NR_EX * NT_EX, 0.0);

    // Restrict to distinct particles i != j to isolate inter-particle dynamic facilitation!
    int Nex = (int)exs.size();
    for (int a = 0; a < Nex; ++a) {
        for (int b = 0; b < Nex; ++b) {
            if (exs[a].pid == exs[b].pid) continue;
            double dt = exs[b].t0 - exs[a].t0;
            if (dt <= 0.0 || dt >= T_EX_MAX) continue;
            double dx = tr.min_img(exs[b].x - exs[a].x);
            double dy = tr.min_img(exs[b].y - exs[a].y);
            double dz = tr.min_img(exs[b].z - exs[a].z);
            double dr = std::sqrt(dx * dx + dy * dy + dz * dz);
            if (dr >= R_EX_MAX) continue;
            int ir = (int)(dr / R_EX_MAX * NR_EX);
            int it = (int)(dt / T_EX_MAX * NT_EX);
            gex_obs[ir * NT_EX + it] += 1.0;
        }
    }
    // Time-shuffled null (5 independent permutations of times across excitations)
    std::mt19937_64 rng(12345);
    std::vector<double> shuf_t(Nex);
    for (int a = 0; a < Nex; ++a) shuf_t[a] = exs[a].t0;
    const int N_SHUF = 5;
    for (int s = 0; s < N_SHUF; ++s) {
        std::shuffle(shuf_t.begin(), shuf_t.end(), rng);
        for (int a = 0; a < Nex; ++a) {
            for (int b = 0; b < Nex; ++b) {
                if (exs[a].pid == exs[b].pid) continue;
                double dt = shuf_t[b] - shuf_t[a];
                if (dt <= 0.0 || dt >= T_EX_MAX) continue;
                double dx = tr.min_img(exs[b].x - exs[a].x);
                double dy = tr.min_img(exs[b].y - exs[a].y);
                double dz = tr.min_img(exs[b].z - exs[a].z);
                double dr = std::sqrt(dx * dx + dy * dy + dz * dz);
                if (dr >= R_EX_MAX) continue;
                int ir = (int)(dr / R_EX_MAX * NR_EX);
                int it = (int)(dt / T_EX_MAX * NT_EX);
                gex_null[ir * NT_EX + it] += 1.0 / N_SHUF;
            }
        }
    }

    // ------------------------------------------------------------------
    // 6. Symmetric Short-Range Excitation-LFS Turnover Coupling Lambda_rate(d, dt)
    //    Computes: (a) POST dissolution in (f0, f0+df_haz], (b) PRE dissolution in [f0-df_haz, f0),
    //    (c) exact time-reversed FORM (LFS at f0 absent in [f0-df_haz, f0)), and
    //    (d) surface-vs-core non-LFS neighbor control (conditioned on non-LFS particle at dist d),
    //    across 7 radial shells d in [0, 3.5) sigma (bin 6 = far-field [3.0, 3.5)).
    // ------------------------------------------------------------------
    double dt_haz_target = std::max(2.0 * dt_samp, std::min(20.0, std::max(6.0, 0.8 * tau_lfs_cont)));
    int df_haz = std::max(1, (int)std::llround(dt_haz_target / dt_samp));
    const int NH_BINS = 7; // [0,0.5), [0.5,1.0), [1.0,1.5), [1.5,2.0), [2.0,2.5), [2.5,3.0), [3.0,3.5)
    const double H_MAX = 3.5;
    std::vector<double> haz_post_d(NH_BINS, 0.0), haz_post_t(NH_BINS, 0.0);
    std::vector<double> haz_pre_d(NH_BINS, 0.0),  haz_pre_t(NH_BINS, 0.0);
    std::vector<double> haz_form_d(NH_BINS, 0.0), haz_form_t(NH_BINS, 0.0);
    std::vector<double> haz_nlfs_d(NH_BINS, 0.0), haz_nlfs_t(NH_BINS, 0.0);
    double base_diss = 0.0, base_tot = 0.0;
    double base_form = 0.0, base_form_tot = 0.0;

    auto dissolves_within = [&](int i, int f0, int df) -> bool {
        int fend = std::min(F - 1, f0 + df);
        for (int f = f0 + 1; f <= fend; ++f) {
            if (!lfs_frames[f].in_lfs[i]) return true;
        }
        return false;
    };
    auto formed_within = [&](int i, int f0, int df) -> bool {
        int fbeg = std::max(0, f0 - df);
        for (int f = f0 - 1; f >= fbeg; --f) {
            if (!lfs_frames[f].in_lfs[i]) return true;
        }
        return false;
    };

    int f_step_b = std::max(1, (F - 2 * df_haz) / 60);
    for (int f0 = std::max(W_a, df_haz); f0 + df_haz < F - P_a; f0 += f_step_b) {
        const float* c0 = &coords[(size_t)f0 * 3 * N];
        // Baseline dissolution & formation
        std::vector<int> nlfs_ids;
        for (int i = 0; i < N; ++i) {
            if (lfs_frames[f0].in_lfs[i]) {
                base_tot += 1.0;
                if (dissolves_within(i, f0, df_haz)) base_diss += 1.0;
                base_form_tot += 1.0;
                if (formed_within(i, f0, df_haz)) base_form += 1.0;
            } else {
                nlfs_ids.push_back(i);
            }
        }
        // Surface-vs-core control: subsample up to 25 non-LFS particles per baseline frame
        int nstep = std::max(1, (int)nlfs_ids.size() / 25);
        for (size_t ui = 0; ui < nlfs_ids.size(); ui += nstep) {
            int u = nlfs_ids[ui];
            double xu = c0[3 * u], yu = c0[3 * u + 1], zu = c0[3 * u + 2];
            for (int j = 0; j < N; ++j) {
                if (!lfs_frames[f0].in_lfs[j]) continue;
                double dx = tr.min_img(c0[3 * j] - xu);
                double dy = tr.min_img(c0[3 * j + 1] - yu);
                double dz = tr.min_img(c0[3 * j + 2] - zu);
                double d = std::sqrt(dx * dx + dy * dy + dz * dz);
                int b = (int)(d / H_MAX * NH_BINS);
                if (b >= 0 && b < NH_BINS) {
                    haz_nlfs_t[b] += 1.0;
                    if (dissolves_within(j, f0, df_haz)) haz_nlfs_d[b] += 1.0;
                }
            }
        }
    }
    double p_diss_base = (base_tot > 0) ? base_diss / base_tot : 0.0;
    double p_form_base = (base_form_tot > 0) ? base_form / base_form_tot : 0.0;

    int ex_step = std::max(1, Nex / 3000);
    for (int k = 0; k < Nex; k += ex_step) {
        const auto& e = exs[k];
        if (e.f0 + df_haz >= F || e.f0 - df_haz < 0) continue;
        const float* c0 = &coords[(size_t)e.f0 * 3 * N];
        const float* cpre = &coords[(size_t)(e.f0 - df_haz) * 3 * N];
        for (int j = 0; j < N; ++j) {
            if (j == e.pid) continue;
            if (lfs_frames[e.f0].in_lfs[j]) {
                double dx = tr.min_img(c0[3 * j] - e.x);
                double dy = tr.min_img(c0[3 * j + 1] - e.y);
                double dz = tr.min_img(c0[3 * j + 2] - e.z);
                double d = std::sqrt(dx * dx + dy * dy + dz * dz);
                int b = (int)(d / H_MAX * NH_BINS);
                if (b >= 0 && b < NH_BINS) {
                    haz_post_t[b] += 1.0;
                    if (dissolves_within(j, e.f0, df_haz)) haz_post_d[b] += 1.0;
                    haz_form_t[b] += 1.0;
                    if (formed_within(j, e.f0, df_haz)) haz_form_d[b] += 1.0;
                }
            }
            if (lfs_frames[e.f0 - df_haz].in_lfs[j]) {
                double dx = tr.min_img(cpre[3 * j] - e.x);
                double dy = tr.min_img(cpre[3 * j + 1] - e.y);
                double dz = tr.min_img(cpre[3 * j + 2] - e.z);
                double d = std::sqrt(dx * dx + dy * dy + dz * dz);
                int b = (int)(d / H_MAX * NH_BINS);
                if (b >= 0 && b < NH_BINS) {
                    haz_pre_t[b] += 1.0;
                    if (dissolves_within(j, e.f0 - df_haz, df_haz)) haz_pre_d[b] += 1.0;
                }
            }
        }
    }

    // ------------------------------------------------------------------
    // 7. Simultaneous Window Analysis over [fs, fs + df_W]:
    //    EX -> CRR clustering (same-window + strictly PRIOR windows + mobility-matched nulls)
    //    + Exact Survival-and-Zone Decomposition (in-window + strictly PRE-WINDOW + non-LFS controls)
    //    + Time-resolved spatial invasion P_ex(d0; phase) / P_rand(d0)
    // ------------------------------------------------------------------
    // Helper: build fine mobility strata respecting exact CRR threshold
    auto build_mobility_strata = [&](const std::vector<double>& disp, int k_top_val,
                                     double r_fix_val, bool split_at_fixed) {
        std::vector<std::vector<int>> strata;
        if (!split_at_fixed) {
            std::vector<std::pair<double, int>> ord(N);
            for (int i = 0; i < N; ++i) ord[i] = {disp[i], i};
            std::sort(ord.begin(), ord.end());
            int n_bot = std::max(0, N - k_top_val);
            int n_bot_bins = 19;
            for (int b = 0; b < n_bot_bins; ++b) {
                int lo = (int)((long long)b * n_bot / n_bot_bins);
                int hi = (int)((long long)(b + 1) * n_bot / n_bot_bins);
                if (hi > lo) {
                    std::vector<int> v; v.reserve(hi - lo);
                    for (int k = lo; k < hi; ++k) v.push_back(ord[k].second);
                    strata.push_back(std::move(v));
                }
            }
            int n_top_bins = std::min(3, std::max(1, k_top_val / 10));
            for (int b = 0; b < n_top_bins; ++b) {
                int lo = n_bot + (int)((long long)b * k_top_val / n_top_bins);
                int hi = n_bot + (int)((long long)(b + 1) * k_top_val / n_top_bins);
                if (hi > lo) {
                    std::vector<int> v; v.reserve(hi - lo);
                    for (int k = lo; k < hi; ++k) v.push_back(ord[k].second);
                    strata.push_back(std::move(v));
                }
            }
        } else {
            std::vector<std::pair<double, int>> bot, top;
            for (int i = 0; i < N; ++i) {
                if (disp[i] >= r_fix_val) top.push_back({disp[i], i});
                else bot.push_back({disp[i], i});
            }
            std::sort(bot.begin(), bot.end());
            std::sort(top.begin(), top.end());
            int nb = (int)bot.size(), nt = (int)top.size();
            int n_bot_bins = std::min(15, std::max(1, nb / 10));
            for (int b = 0; b < n_bot_bins; ++b) {
                int lo = (int)((long long)b * nb / n_bot_bins);
                int hi = (int)((long long)(b + 1) * nb / n_bot_bins);
                if (hi > lo) {
                    std::vector<int> v; v.reserve(hi - lo);
                    for (int k = lo; k < hi; ++k) v.push_back(bot[k].second);
                    strata.push_back(std::move(v));
                }
            }
            if (nt > 0) {
                int n_top_bins = std::min(5, std::max(1, nt / 10));
                for (int b = 0; b < n_top_bins; ++b) {
                    int lo = (int)((long long)b * nt / n_top_bins);
                    int hi = (int)((long long)(b + 1) * nt / n_top_bins);
                    if (hi > lo) {
                        std::vector<int> v; v.reserve(hi - lo);
                        for (int k = lo; k < hi; ++k) v.push_back(top[k].second);
                        strata.push_back(std::move(v));
                    }
                }
            }
        }
        return strata;
    };

    struct MobNullRes {
        double jacc = 0.0;
        double F_crr = 0.0;
        double R_crr = 0.0;
        double jacc_cl = 0.0;
        double R_nb13 = 0.0;
        double R_nb20 = 0.0;
        double mean_n13 = 0.0;
        double mean_n13_c = 0.0;
        double mean_n20 = 0.0;
        double mean_n20_c = 0.0;
    };

    // Exact analytical (zero-MC-variance) hypergeometric expectation E[|S_mob cap target|]
    auto eval_exact_strata_E = [&](const std::vector<std::vector<int>>& strata,
                                   const std::vector<uint8_t>& S_mask,
                                   const std::vector<uint8_t>& target) -> double {
        double E = 0.0;
        for (const auto& st : strata) {
            int m = (int)st.size();
            if (m == 0) continue;
            int kb = 0, cb = 0;
            for (int idx : st) {
                if (S_mask[idx]) kb++;
                if (target[idx]) cb++;
            }
            if (kb > 0) E += (double)kb * ((double)cb / m);
        }
        return E;
    };

    auto build_fine_strata = [&](const std::vector<double>& disp, int nbins) {
        std::vector<std::pair<double, int>> ord(N);
        for (int i = 0; i < N; ++i) ord[i] = {disp[i], i};
        std::sort(ord.begin(), ord.end());
        std::vector<std::vector<int>> strata;
        int nb = std::min(nbins, std::max(1, N / 5));
        for (int b = 0; b < nb; ++b) {
            int lo = (int)((long long)b * N / nb);
            int hi = (int)((long long)(b + 1) * N / nb);
            if (hi > lo) {
                std::vector<int> v; v.reserve(hi - lo);
                for (int k = lo; k < hi; ++k) v.push_back(ord[k].second);
                strata.push_back(std::move(v));
            }
        }
        return strata;
    };

    auto build_species_strata = [&](const std::vector<double>& disp, int target_bin_size) {
        std::vector<std::vector<int>> strata;
        for (int sp = 0; sp < 2; ++sp) {
            std::vector<std::pair<double, int>> ord;
            ord.reserve(N);
            for (int i = 0; i < N; ++i) if (tr.type[i] == sp) ord.push_back({disp[i], i});
            std::sort(ord.begin(), ord.end());
            int M = (int)ord.size();
            if (M == 0) continue;
            int nb = std::max(1, M / std::max(5, target_bin_size));
            for (int b = 0; b < nb; ++b) {
                int lo = (int)((long long)b * M / nb);
                int hi = (int)((long long)(b + 1) * M / nb);
                if (hi > lo) {
                    std::vector<int> v; v.reserve(hi - lo);
                    for (int k = lo; k < hi; ++k) v.push_back(ord[k].second);
                    strata.push_back(std::move(v));
                }
            }
        }
        return strata;
    };

    auto eval_mob_null = [&](const std::vector<std::vector<int>>& strata,
                             const std::vector<uint8_t>& S_mask,
                             const std::vector<uint8_t>& crr,
                             const float* c0_ref,
                             bool do_cl, bool do_nb,
                             int n_mc) -> MobNullRes {
        MobNullRes out;
        int n_crr = 0;
        for (int i = 0; i < N; ++i) n_crr += crr[i];
        int nS = 0;
        for (int i = 0; i < N; ++i) nS += S_mask[i];
        if (n_crr == 0 || nS == 0) return out;
        double fc = (double)n_crr / N;

        int n_st = (int)strata.size();
        std::vector<int> cnt_b(n_st, 0);
        for (int b = 0; b < n_st; ++b) {
            for (int idx : strata[b]) if (S_mask[idx]) cnt_b[b]++;
        }

        std::vector<uint8_t> drawn(N, 0);
        std::vector<int> drawn_ids; drawn_ids.reserve(nS);
        std::vector<int> buf;
        const double r13_2 = r_cl * r_cl;
        const double r20_2 = r_erode * r_erode;
        int nb13_valid = 0, nb20_valid = 0;

        for (int mc = 0; mc < n_mc; ++mc) {
            std::fill(drawn.begin(), drawn.end(), 0);
            drawn_ids.clear();
            for (int b = 0; b < n_st; ++b) {
                int k = cnt_b[b];
                if (k == 0) continue;
                buf = strata[b];
                int m = (int)buf.size();
                for (int t = 0; t < k; ++t) {
                    std::uniform_int_distribution<int> ud(t, m - 1);
                    int sw = ud(rng);
                    std::swap(buf[t], buf[sw]);
                    drawn[buf[t]] = 1;
                    drawn_ids.push_back(buf[t]);
                }
            }
            int inter = 0;
            for (int id : drawn_ids) if (crr[id]) inter++;
            int uni = nS + n_crr - inter;
            out.jacc += (uni > 0) ? (double)inter / uni : 0.0;
            out.F_crr += (double)inter / n_crr;
            out.R_crr += ((double)inter / nS) / fc;

            if (do_cl) {
                auto cl_m = cluster_particles(drawn, c0_ref, N, L, r_cl);
                int n_cl_p = 0, inter_cl = 0;
                for (int i = 0; i < N; ++i) {
                    if (cl_m.in_crr_ge2[i]) {
                        n_cl_p++;
                        if (crr[i]) inter_cl++;
                    }
                }
                int uni_cl = n_cl_p + n_crr - inter_cl;
                out.jacc_cl += (uni_cl > 0) ? (double)inter_cl / uni_cl : 0.0;
            }
            if (do_nb) {
                int n13 = 0, n13_c = 0, n20 = 0, n20_c = 0;
                for (int j = 0; j < N; ++j) {
                    if (drawn[j]) continue;
                    double xj = c0_ref[3 * j], yj = c0_ref[3 * j + 1], zj = c0_ref[3 * j + 2];
                    bool hit13 = false, hit20 = false;
                    for (int id : drawn_ids) {
                        double dx = tr.min_img(xj - c0_ref[3 * id]);
                        double dy = tr.min_img(yj - c0_ref[3 * id + 1]);
                        double dz = tr.min_img(zj - c0_ref[3 * id + 2]);
                        double r2 = dx * dx + dy * dy + dz * dz;
                        if (r2 <= r20_2) {
                            hit20 = true;
                            if (r2 <= r13_2) { hit13 = true; break; }
                        }
                    }
                    if (hit13) { n13++; if (crr[j]) n13_c++; }
                    if (hit20) { n20++; if (crr[j]) n20_c++; }
                }
                if (n13 > 0) { out.R_nb13 += ((double)n13_c / n13) / fc; nb13_valid++; }
                if (n20 > 0) { out.R_nb20 += ((double)n20_c / n20) / fc; nb20_valid++; }
                out.mean_n13 += n13; out.mean_n13_c += n13_c;
                out.mean_n20 += n20; out.mean_n20_c += n20_c;
            }
        }
        out.jacc /= n_mc;
        out.F_crr /= n_mc;
        out.R_crr /= n_mc;
        if (do_cl) out.jacc_cl /= n_mc;
        if (do_nb) {
            out.R_nb13 = (nb13_valid > 0) ? out.R_nb13 / nb13_valid : -1.0;
            out.R_nb20 = (nb20_valid > 0) ? out.R_nb20 / nb20_valid : -1.0;
            out.mean_n13 /= n_mc; out.mean_n13_c /= n_mc;
            out.mean_n20 /= n_mc; out.mean_n20_c /= n_mc;
        }
        return out;
    };

    // Helper: build space-time excitation avalanches from a list of excitation indices
    auto build_ex_avalanches = [&](const std::vector<int>& ex_idxs, double tau_lnk,
                                   std::vector<uint8_t>& has_ex_out,
                                   std::vector<uint8_t>& in_av_out,
                                   std::vector<uint8_t>& in_iso_out) {
        has_ex_out.assign(N, 0);
        in_av_out.assign(N, 0);
        in_iso_out.assign(N, 0);
        int M_ex = (int)ex_idxs.size();
        for (int k : ex_idxs) has_ex_out[exs[k].pid] = 1;
        if (M_ex == 0) return;
        std::vector<int> epar(M_ex);
        std::iota(epar.begin(), epar.end(), 0);
        auto efind = [&](int x) { while (epar[x] != x) { epar[x] = epar[epar[x]]; x = epar[x]; } return x; };
        auto eunite = [&](int a, int b) { a = efind(a); b = efind(b); if (a != b) epar[a] = b; };
        for (int a = 0; a < M_ex; ++a) {
            const auto& ea = exs[ex_idxs[a]];
            for (int b = a + 1; b < M_ex; ++b) {
                const auto& eb = exs[ex_idxs[b]];
                if (std::abs(ea.t0 - eb.t0) > tau_lnk) continue;
                double dx = tr.min_img(ea.x - eb.x);
                double dy = tr.min_img(ea.y - eb.y);
                double dz = tr.min_img(ea.z - eb.z);
                if (dx * dx + dy * dy + dz * dz <= r_cl * r_cl) eunite(a, b);
            }
        }
        std::vector<std::vector<int>> av_parts(M_ex);
        for (int a = 0; a < M_ex; ++a) av_parts[efind(a)].push_back(exs[ex_idxs[a]].pid);
        for (int a = 0; a < M_ex; ++a) {
            auto& v = av_parts[a];
            if (v.empty()) continue;
            std::sort(v.begin(), v.end());
            v.erase(std::unique(v.begin(), v.end()), v.end());
            if (v.size() >= 2) {
                for (int p : v) in_av_out[p] = 1;
            }
        }
        for (int i = 0; i < N; ++i) {
            if (has_ex_out[i] && !in_av_out[i]) in_iso_out[i] = 1;
        }
    };

    // Use well-separated windows covering [W_a, F - P_a] with stride = max(1, df_W / 2)
    // Also store per-window metrics for block standard errors!
    struct PriorWinMetrics {
        bool valid = false;
        double F_crr_has_ex[3] = {-1,-1,-1};
        double R_crr_ex[3] = {-1,-1,-1};
        double R_crr_ex_mob[3] = {-1,-1,-1};
        double R_crr_ex_mob_exact[3] = {-1,-1,-1};
        double R_crr_ex_fine_mob[3] = {-1,-1,-1};
        double R_crr_ex_sp_mob[3] = {-1,-1,-1};
        double R_crr_ex_box_mob[3] = {-1,-1,-1};
        double R_crr_ex_sp_box_mob[3] = {-1,-1,-1};
        double R_crr_av[3] = {-1,-1,-1};
        double R_crr_av_mob[3] = {-1,-1,-1};
        double R_crr_av_sp_mob[3] = {-1,-1,-1};
        double R_crr_iso[3] = {-1,-1,-1};
        double R_crr_iso_mob[3] = {-1,-1,-1};
        double R_crr_iso_sp_mob[3] = {-1,-1,-1};
        double ex_jacc[3] = {-1,-1,-1};
        double ex_rand_jacc[3] = {-1,-1,-1};
        double ex_mob_jacc[3] = {-1,-1,-1};
        double ex_sp_mob_jacc[3] = {-1,-1,-1};
        double av_jacc[3] = {-1,-1,-1};
        double av_rand_jacc[3] = {-1,-1,-1};
        double av_mob_jacc[3] = {-1,-1,-1};
        double av_sp_mob_jacc[3] = {-1,-1,-1};
        double av_mob_cl_jacc[3] = {-1,-1,-1};
        double R_nb13[3] = {-1,-1,-1};
        double R_nb13_ef0[3] = {-1,-1,-1};
        double R_nb13_mob[3] = {-1,-1,-1};
        double R_nb20[3] = {-1,-1,-1};
        double R_nb20_mob[3] = {-1,-1,-1};
        double R_nb13_av[3] = {-1,-1,-1};
        double R_nb13_iso[3] = {-1,-1,-1};
    };

    struct WinMetrics {
        // For each of 3 CRR defs: 0=top5%, 1=fixed_dr, 2=strings
        double f_crr[3] = {0,0,0};
        double f_crr_has_ex[3] = {0,0,0};
        double f_ex_in_crr[3] = {0,0,0};
        double mean_nex_crr[3] = {0,0,0};
        double mean_nex_non[3] = {0,0,0};
        double av_jaccard[3] = {0,0,0};
        double av_prec[3] = {0,0,0};
        double av_rec[3] = {0,0,0};
        double av_null_jacc[3] = {0,0,0};
        // NEW Point 1A: Same-window mobility-matched nulls
        double av_mob_null_jacc[3] = {0,0,0};
        double av_mob_cl_null_jacc[3] = {0,0,0};
        double ex_jaccard[3] = {0,0,0};
        double ex_rand_jacc[3] = {0,0,0};
        double ex_mob_null_jacc[3] = {0,0,0};
        double ex_mob_null_F_crr[3] = {0,0,0};
        double p_crr_given_mob_ex[3] = {-1,-1,-1};
        double p_crr_given_mob_noex[3] = {-1,-1,-1};
        // NEW Point 1B: 4 strictly PRIOR excitation windows: 0=adj, 1=gapa, 2=gapp, 3=short
        PriorWinMetrics prior[4];
        // LFS-CRR anticorrelation across persistence levels:
        //  0: inst LFS at fs
        //  1: long-lived LFS in short initial window [fs, fs+df_short] (>=80%)
        //  2: persistent LFS across full window [fs, fe] (>=80%)
        //  3: strictly continuous LFS across full window [fs, fe] (100%)
        double R_crr_lfs[3][4];
        double R_crr_occ[3][6];
        double f_lfs_occ[6] = {0,0,0,0,0,0};
        // NEW Point 2A: Strictly PRE-WINDOW motif persistence [fs - df_W, fs]
        bool pre_lfs_valid = false;
        double pre_R_crr_occ[3][6];
        double pre_f_lfs_occ[6] = {-1,-1,-1,-1,-1,-1};
        double pre_R_crr_llshort[3] = {-1,-1,-1};
        double pre_f_llshort = -1.0;
        // Non-circular external erosion decomposition + CAUSAL-BEFORE vs ANTI-CAUSAL-AFTER + time-shuffled control
        double f_P = 0, f_Dex = 0, f_Dsp = 0;
        double R_P[3] = {0,0,0}, R_Dex[3] = {0,0,0}, R_Dsp[3] = {0,0,0};
        double f_Dex_after = 0, R_Dex_after[3] = {0,0,0}, R_Dsp_after[3] = {0,0,0};
        double shuf_f_Dex = 0, shuf_R_Dex[3] = {0,0,0}, shuf_R_Dsp[3] = {0,0,0};
        // Non-excitation CRR displacement diagnostics: mean |dr| of EX-CRR vs non-EX-CRR
        double mean_dr_crr_ex[3] = {0,0,0}, mean_dr_crr_noex[3] = {0,0,0};
        // Same exact decomposition for long-lived initial LFS (Lang's LFS_short)
        double ll_f_P = 0, ll_f_Dex = 0, ll_f_Dsp = 0;
        double ll_R_P[3] = {0,0,0}, ll_R_Dex[3] = {0,0,0}, ll_R_Dsp[3] = {0,0,0};
        // Full-window EX-LFS ratio for exact same window
        double R_ex_lfs_inst = 0, R_ex_lfs_ll = 0, R_ex_lfs_full = 0;
        double crr_dr_thresh_top5 = 0;
    };

    std::vector<WinMetrics> wins;
    // Pooled counts across all windows for EXACT zero-free-parameter identity closure!
    long long pool_N = 0, pool_crr[3] = {0,0,0};
    long long pool_lfs0 = 0, pool_lfs0_crr[3] = {0,0,0};
    long long pool_P = 0, pool_Dex = 0, pool_Dsp = 0;
    long long pool_P_c[3] = {0,0,0}, pool_Dex_c[3] = {0,0,0}, pool_Dsp_c[3] = {0,0,0};
    long long pool_aft_Dex = 0, pool_aft_Dsp = 0;
    long long pool_aft_Dex_c[3] = {0,0,0}, pool_aft_Dsp_c[3] = {0,0,0};
    long long pool_shuf_Dex = 0, pool_shuf_Dsp = 0;
    long long pool_shuf_Dex_c[3] = {0,0,0}, pool_shuf_Dsp_c[3] = {0,0,0};
    // Active-zone vs quiescent-zone decomposition (any external excitation in [fs, fe] within r_erode)
    // plus strictly interior dissolutions (fd in [fs+df_causal, fe-df_causal]) without boundary spill!
    long long pool_act_D = 0, pool_qui_D = 0;
    long long pool_act_Dc[3] = {0,0,0}, pool_qui_Dc[3] = {0,0,0};
    long long pool_diss_tot = 0, pool_diss_spill = 0;
    long long pool_int_tot = 0, pool_int_bef = 0, pool_int_aft = 0;
    long long pool_int_bef_c[3] = {0,0,0}, pool_int_aft_c[3] = {0,0,0};
    // NEW Point 2: Apples-to-apples IN-WINDOW active/quiescent split for ALL, non-LFS0, LFS0, D_LFS0, P_LFS0
    // Evaluated symmetrically at external excitation time e.f0 (act_ef0) AND at window start fs (act_fs).
    struct ZoneCounters {
        long long n_tot = 0, n_act = 0, n_qui = 0;
        long long c_tot[3] = {0,0,0}, c_act[3] = {0,0,0}, c_qui[3] = {0,0,0};
    };
    ZoneCounters z_in_all_ef0, z_in_nlfs_ef0, z_in_lfs_ef0, z_in_dlfs_ef0, z_in_plfs_ef0;
    ZoneCounters z_in_all_fs,  z_in_nlfs_fs,  z_in_lfs_fs,  z_in_dlfs_fs,  z_in_plfs_fs;

    // NEW Point 2: Strictly PRE-WINDOW (prospective, ZERO look-ahead!) motif persistence & active/quiescent split
    int n_pre_lfs_wins = 0;
    long long pre_pool_N = 0, pre_pool_crr[3] = {0,0,0};
    long long pre_pool_occ_n[6] = {0,0,0,0,0,0}, pre_pool_occ_c[6][3] = {{0}};
    long long pre_pool_llshort_n = 0, pre_pool_llshort_c[3] = {0,0,0};
    long long pre_pool_llshort_in0_n = 0, pre_pool_llshort_in0_c[3] = {0,0,0};
    long long pre_pool_P_stays_P = 0, pre_pool_P_diss = 0;
    long long pre_pool_P_stays_c[3] = {0,0,0}, pre_pool_P_diss_c[3] = {0,0,0};
    // Prospective 3-way decomposition of LFS0 using [fs - df_W, fs]: P_pre, T_pre_act, T_pre_qui
    long long pre_pool_lfs0 = 0, pre_pool_lfs0_c[3] = {0,0,0};
    long long pre_pool_P = 0, pre_pool_Tact = 0, pre_pool_Tqui = 0;
    long long pre_pool_P_c[3] = {0,0,0}, pre_pool_Tact_c[3] = {0,0,0}, pre_pool_Tqui_c[3] = {0,0,0};
    // Pre-window active/quiescent split for non-LFS0 and LFS0 (adjacent [fs-df_W, fs) AND gapped [fs-df_W-P_a, fs-P_a))
    ZoneCounters z_pre_nlfs, z_pre_lfs, z_pre_Plfs, z_pre_Tlfs;
    int n_pre_gap_wins = 0;
    long long pregap_pool_N = 0, pregap_pool_crr[3] = {0,0,0};
    ZoneCounters z_pregap_nlfs, z_pregap_lfs;

    // NEW Point 1B: Pooled prior->later radial spatial correlation g_priorEX_laterCRR(r) for 4 prior windows
    const int NR_PRIOR = 7; // [0,0.5)..[3.0,3.5)
    const double R_PRIOR_MAX = 3.5;
    double prior_gr_obs[4][3][NR_PRIOR] = {{{0}}}, prior_gr_tot[4][NR_PRIOR] = {{0}};
    double prior_gr_mob[4][3][NR_PRIOR] = {{{0}}}, prior_gr_mob_tot[4][NR_PRIOR] = {{0}};
    long long prior_pool_N[4] = {0}, prior_pool_crr[4][3] = {{0}};
    long long prior_pool_ex[4] = {0}, prior_pool_ex_c[4][3] = {{0}};
    long long prior_pool_av[4] = {0}, prior_pool_av_c[4][3] = {{0}};
    long long prior_pool_iso[4] = {0}, prior_pool_iso_c[4][3] = {{0}};
    long long prior_pool_nb13[4] = {0}, prior_pool_nb13_c[4][3] = {{0}};
    long long prior_pool_nb13_ef0[4] = {0}, prior_pool_nb13_ef0_c[4][3] = {{0}};
    long long prior_pool_nb20[4] = {0}, prior_pool_nb20_c[4][3] = {{0}};
    long long prior_pool_nb13_av[4] = {0}, prior_pool_nb13_av_c[4][3] = {{0}};
    long long prior_pool_nb13_iso[4] = {0}, prior_pool_nb13_iso_c[4][3] = {{0}};
    // NEW Round-2 identically weighted pooled nulls, species-stratified nulls, fine-bin & box-avg controls
    double prior_pool_ex_mob[4][3] = {{0}}, prior_pool_ex_fine[4][3] = {{0}}, prior_pool_ex_sp[4][3] = {{0}};
    double prior_pool_ex_box[4][3] = {{0}}, prior_pool_ex_sp_box[4][3] = {{0}};
    double prior_pool_av_mob[4][3] = {{0}}, prior_pool_av_sp[4][3] = {{0}};
    double prior_pool_iso_mob[4][3] = {{0}}, prior_pool_iso_sp[4][3] = {{0}};
    double prior_pool_nb13_mob_n[4][3] = {{0}}, prior_pool_nb13_mob_c[4][3] = {{0}};
    double prior_pool_nb20_mob_n[4][3] = {{0}}, prior_pool_nb20_mob_c[4][3] = {{0}};
    long long prior_pool_exA[4] = {0}, prior_pool_exB[4] = {0};
    double prior_pool_exA_c[4][3] = {{0}}, prior_pool_exA_sp[4][3] = {{0}};
    double prior_pool_exB_c[4][3] = {{0}}, prior_pool_exB_sp[4][3] = {{0}};
    long long prior_pool_in_ex[4] = {0};
    double prior_pool_in_c[4][3] = {{0}}, prior_pool_in_mob22[4][3] = {{0}}, prior_pool_in_sp[4][3] = {{0}};
    double prior_fB_crr[4][3] = {{0}}, prior_fB_ex[4] = {0}, prior_fB_mob22[4] = {0}, prior_fB_av[4] = {0}, prior_fB_iso[4] = {0};
    int prior_nwins[4] = {0,0,0,0};

    std::mt19937_64 rng_null(54321);
    std::mt19937_64 rng_sp(98765);

    // Prefix sums of coords for fast box-averaged prior displacements
    std::vector<double> c_px((size_t)(F + 1) * N, 0.0), c_py((size_t)(F + 1) * N, 0.0), c_pz((size_t)(F + 1) * N, 0.0);
    for (int f = 0; f < F; ++f) {
        const float* cf = &coords[(size_t)f * 3 * N];
        size_t cur = (size_t)f * N, nxt = (size_t)(f + 1) * N;
        for (int i = 0; i < N; ++i) {
            c_px[nxt + i] = c_px[cur + i] + (double)cf[3 * i];
            c_py[nxt + i] = c_py[cur + i] + (double)cf[3 * i + 1];
            c_pz[nxt + i] = c_pz[cur + i] + (double)cf[3 * i + 2];
        }
    }
    std::vector<uint8_t> is_typeB(N, 0);
    for (int i = 0; i < N; ++i) is_typeB[i] = (tr.type[i] == 1) ? 1 : 0;

    // Time-resolved spatial invasion histograms (3 temporal thirds of [fs, fe] + CRR particles)
    std::vector<double> inv_rand(ND_BINS, 0.0);
    std::vector<double> inv_ex_early(ND_BINS, 0.0), inv_ex_mid(ND_BINS, 0.0), inv_ex_late(ND_BINS, 0.0);
    std::vector<double> inv_crr_top5(ND_BINS, 0.0), inv_crr_fix(ND_BINS, 0.0);

    int df_causal = std::max(2, (int)std::llround(std::min(tau_W * dt_causal_frac, std::max(1.5 * t_a, 80.0)) / dt_samp));
    int w_stride = std::max(1, df_W / 2);
    int f_w_start = std::max(W_a, df_causal);
    int f_w_end = F - std::max(P_a, df_causal) - df_W;
    if (f_w_end < f_w_start) { f_w_start = W_a; f_w_end = std::max(W_a, F - P_a - df_W); }
    if (f_w_end < f_w_start) { f_w_start = 0; f_w_end = std::max(0, F - df_W - 1); }

    for (int fs = f_w_start; fs <= f_w_end; fs += w_stride) {
        int fe = fs + df_W;
        if (fe >= F) break;
        WinMetrics wm;
        for (int c = 0; c < 3; ++c) {
            for (int l = 0; l < 4; ++l) wm.R_crr_lfs[c][l] = -1.0;
            for (int o = 0; o < 6; ++o) {
                wm.R_crr_occ[c][o] = -1.0;
                wm.pre_R_crr_occ[c][o] = -1.0;
            }
        }

        const float* c0 = &coords[(size_t)fs * 3 * N];
        const float* c1 = &coords[(size_t)fe * 3 * N];

        // Displacements over [fs, fe]
        std::vector<double> dr(N);
        std::vector<std::pair<double, int>> dr_idx(N);
        for (int i = 0; i < N; ++i) {
            double dx = c1[3 * i] - c0[3 * i];
            double dy = c1[3 * i + 1] - c0[3 * i + 1];
            double dz = c1[3 * i + 2] - c0[3 * i + 2];
            dr[i] = std::sqrt(dx * dx + dy * dy + dz * dz);
            dr_idx[i] = {dr[i], i};
        }

        // CRR-0: Top 5% fastest + 1.3sig clustering
        int k_top = std::max(2, (int)std::llround(crr_frac * N));
        std::nth_element(dr_idx.begin(), dr_idx.begin() + (N - k_top), dr_idx.end());
        wm.crr_dr_thresh_top5 = dr_idx[N - k_top].first;
        std::vector<uint8_t> act_top5(N, 0), act_fix(N, 0);
        for (int m = N - k_top; m < N; ++m) act_top5[dr_idx[m].second] = 1;
        for (int i = 0; i < N; ++i) if (dr[i] >= r_fixed) act_fix[i] = 1;

        auto cl_top5 = cluster_particles(act_top5, c0, N, L, r_cl);
        auto cl_fix = cluster_particles(act_fix, c0, N, L, r_cl);
        auto cl_str = cluster_strings(act_top5, c0, c1, N, L, 0.6);

        const std::vector<uint8_t>* crr_sets[3] = {
            &cl_top5.in_crr_ge2, &cl_fix.in_crr_ge2, &cl_str.in_crr_ge2
        };

        // Excitations inside [fs, fe]
        std::vector<int> win_ex_idx;
        std::vector<int> ex_cnt(N, 0);
        for (int k = 0; k < Nex; ++k) {
            if (exs[k].f0 >= fs && exs[k].f0 <= fe) {
                win_ex_idx.push_back(k);
                ex_cnt[exs[k].pid]++;
            }
        }
        int n_ex_part = 0;
        for (int i = 0; i < N; ++i) if (ex_cnt[i] > 0) n_ex_part++;

        // Excitation space-time avalanches inside [fs, fe]:
        // Link two excitations if dr <= r_cl (1.3) and |dt| <= max(t_a, 0.25*tau_W)
        double tau_link = std::max(t_a, 0.25 * tau_W);
        int M_ex = (int)win_ex_idx.size();
        std::vector<int> epar(M_ex);
        std::iota(epar.begin(), epar.end(), 0);
        auto efind = [&](int x) { while (epar[x] != x) { epar[x] = epar[epar[x]]; x = epar[x]; } return x; };
        auto eunite = [&](int a, int b) { a = efind(a); b = efind(b); if (a != b) epar[a] = b; };
        for (int a = 0; a < M_ex; ++a) {
            const auto& ea = exs[win_ex_idx[a]];
            for (int b = a + 1; b < M_ex; ++b) {
                const auto& eb = exs[win_ex_idx[b]];
                if (std::abs(ea.t0 - eb.t0) > tau_link) continue;
                double dx = tr.min_img(ea.x - eb.x);
                double dy = tr.min_img(ea.y - eb.y);
                double dz = tr.min_img(ea.z - eb.z);
                if (dx * dx + dy * dy + dz * dz <= r_cl * r_cl) eunite(a, b);
            }
        }
        // Count distinct particles per avalanche component
        std::vector<std::vector<int>> av_parts(M_ex);
        for (int a = 0; a < M_ex; ++a) av_parts[efind(a)].push_back(exs[win_ex_idx[a]].pid);
        std::vector<uint8_t> in_av_ge2(N, 0);
        int n_av_part = 0;
        for (int a = 0; a < M_ex; ++a) {
            auto& v = av_parts[a];
            if (v.empty()) continue;
            std::sort(v.begin(), v.end());
            v.erase(std::unique(v.begin(), v.end()), v.end());
            if (v.size() >= 2) {
                for (int p : v) in_av_ge2[p] = 1;
            }
        }
        for (int i = 0; i < N; ++i) n_av_part += in_av_ge2[i];

        // Compute EX <-> CRR and Avalanche <-> CRR metrics for all 3 CRR defs
        for (int c = 0; c < 3; ++c) {
            const auto& crr = *crr_sets[c];
            int n_crr = 0, n_crr_ex = 0, n_crr_noex = 0, n_av_crr = 0;
            double sum_nex_crr = 0, sum_nex_non = 0, sum_dr_ex = 0, sum_dr_noex = 0;
            for (int i = 0; i < N; ++i) {
                if (crr[i]) {
                    n_crr++;
                    sum_nex_crr += ex_cnt[i];
                    if (ex_cnt[i] > 0) { n_crr_ex++; sum_dr_ex += dr[i]; }
                    else { n_crr_noex++; sum_dr_noex += dr[i]; }
                    if (in_av_ge2[i]) n_av_crr++;
                } else {
                    sum_nex_non += ex_cnt[i];
                }
            }
            wm.f_crr[c] = (double)n_crr / N;
            wm.f_crr_has_ex[c] = (n_crr > 0) ? (double)n_crr_ex / n_crr : 0.0;
            wm.f_ex_in_crr[c] = (n_ex_part > 0) ? (double)n_crr_ex / n_ex_part : 0.0;
            wm.mean_nex_crr[c] = (n_crr > 0) ? sum_nex_crr / n_crr : 0.0;
            wm.mean_nex_non[c] = (N - n_crr > 0) ? sum_nex_non / (N - n_crr) : 0.0;
            wm.mean_dr_crr_ex[c] = (n_crr_ex > 0) ? sum_dr_ex / n_crr_ex : -1.0;
            wm.mean_dr_crr_noex[c] = (n_crr_noex > 0) ? sum_dr_noex / n_crr_noex : -1.0;
            int uni = n_crr + n_av_part - n_av_crr;
            wm.av_jaccard[c] = (uni > 0) ? (double)n_av_crr / uni : 0.0;
            wm.av_prec[c] = (n_av_part > 0) ? (double)n_av_crr / n_av_part : 0.0;
            wm.av_rec[c] = (n_crr > 0) ? (double)n_av_crr / n_crr : 0.0;
            double p_av = (double)n_av_part / N, p_cr = (double)n_crr / N;
            double p_int = p_av * p_cr, p_uni = p_av + p_cr - p_int;
            wm.av_null_jacc[c] = (p_uni > 0) ? p_int / p_uni : 0.0;
            int uni_ex = n_crr + n_ex_part - n_crr_ex;
            wm.ex_jaccard[c] = (uni_ex > 0) ? (double)n_crr_ex / uni_ex : 0.0;
            double p_ex = (double)n_ex_part / N;
            double p_iex = p_ex * p_cr, p_uex = p_ex + p_cr - p_iex;
            wm.ex_rand_jacc[c] = (p_uex > 0) ? p_iex / p_uex : 0.0;
        }

        // NEW Point 1A: Same-window mobility-matched nulls (preserving exact |dr_i| strata!)
        std::vector<uint8_t> has_ex_same(N, 0);
        for (int i = 0; i < N; ++i) if (ex_cnt[i] > 0) has_ex_same[i] = 1;
        auto strata_top5 = build_mobility_strata(dr, k_top, r_fixed, false);
        auto strata_fix  = build_mobility_strata(dr, k_top, r_fixed, true);
        // Save/restore rng so original rng state is completely untouched
        std::swap(rng, rng_null);
        for (int c = 0; c < 3; ++c) {
            const auto& crr = *crr_sets[c];
            const auto& st = (c == 1) ? strata_fix : strata_top5;
            auto mn_av = eval_mob_null(st, in_av_ge2, crr, c0, false, false, 30);
            auto mn_ex = eval_mob_null(st, has_ex_same, crr, c0, true, false, 30);
            wm.av_mob_null_jacc[c] = mn_av.jacc;
            wm.av_mob_cl_null_jacc[c] = mn_ex.jacc_cl;
            wm.ex_mob_null_jacc[c] = mn_ex.jacc;
            wm.ex_mob_null_F_crr[c] = mn_ex.F_crr;
            // Within the mobile set (act_top5 for c=0,2; act_fix for c=1): P(CRR | EX, mobile) vs P(CRR | no EX, mobile)
            const auto& mob_set = (c == 1) ? act_fix : act_top5;
            int nm_ex = 0, nm_ex_c = 0, nm_no = 0, nm_no_c = 0;
            for (int i = 0; i < N; ++i) {
                if (!mob_set[i]) continue;
                if (has_ex_same[i]) { nm_ex++; if (crr[i]) nm_ex_c++; }
                else { nm_no++; if (crr[i]) nm_no_c++; }
            }
            wm.p_crr_given_mob_ex[c] = (nm_ex > 0) ? (double)nm_ex_c / nm_ex : -1.0;
            wm.p_crr_given_mob_noex[c] = (nm_no > 0) ? (double)nm_no_c / nm_no : -1.0;
        }

        // NEW Point 1B: Strictly PRIOR excitations -> LATER CRRs on [fs, fe]
        // 4 prior intervals:
        //   0 (adj):   [fs - df_W, fs)
        //   1 (gapa):  [fs - df_W - W_a, fs - W_a)        [jump window [t0-t_a,t0+t_a] strictly before fs]
        //   2 (gapp):  [fs - df_W - P_a, fs - P_a)        [full commitment+persistence window strictly before fs]
        //   3 (short): [fs - max(W_a, df_W/4), fs)        [immediately preceding short window]
        int df_pre_short = std::max(W_a, df_W / 4);
        int p_beg[4] = {fs - df_W, fs - df_W - W_a, fs - df_W - P_a, fs - df_pre_short};
        int p_end[4] = {fs,        fs - W_a,        fs - P_a,        fs};
        for (int p = 0; p < 4; ++p) {
            if (p_beg[p] < W_a || p_end[p] <= p_beg[p]) continue;
            auto& pm = wm.prior[p];
            pm.valid = true;
            prior_nwins[p]++;

            std::vector<int> pre_ex_idx;
            for (int k = 0; k < Nex; ++k) {
                if (exs[k].f0 >= p_beg[p] && exs[k].f0 < p_end[p]) pre_ex_idx.push_back(k);
            }
            std::vector<uint8_t> has_ex_pre, in_av_pre, in_iso_pre;
            build_ex_avalanches(pre_ex_idx, tau_link, has_ex_pre, in_av_pre, in_iso_pre);
            int n_ex_p = 0, n_av_p = 0, n_iso_p = 0;
            for (int i = 0; i < N; ++i) {
                n_ex_p += has_ex_pre[i];
                n_av_p += in_av_pre[i];
                n_iso_p += in_iso_pre[i];
            }

            // Prior displacement strictly BEFORE fs: |r_i(p_end) - r_i(p_beg)|
            const float* cp0 = &coords[(size_t)p_beg[p] * 3 * N];
            const float* cp1 = &coords[(size_t)p_end[p] * 3 * N];
            std::vector<double> dr_pre(N);
            for (int i = 0; i < N; ++i) {
                double dx = cp1[3 * i] - cp0[3 * i];
                double dy = cp1[3 * i + 1] - cp0[3 * i + 1];
                double dz = cp1[3 * i + 2] - cp0[3 * i + 2];
                dr_pre[i] = std::sqrt(dx * dx + dy * dy + dz * dz);
            }
            auto strata_pre = build_mobility_strata(dr_pre, k_top, r_fixed, false);
            auto strata_fine = build_fine_strata(dr_pre, 100);
            auto strata_sp = build_species_strata(dr_pre, 10);

            // Boundary-safe box-averaged prior displacement over [p_beg - W_a, p_end + W_a] (strictly <= fs when p_end + W_a <= fs)
            bool has_box = (p_beg[p] >= W_a && p_end[p] + W_a <= fs);
            std::vector<std::vector<int>> strata_box, strata_sp_box;
            if (has_box) {
                std::vector<double> dr_box(N);
                double invW = 1.0 / W_a;
                size_t a0 = (size_t)(p_beg[p] - W_a) * N, a1 = (size_t)p_beg[p] * N;
                size_t b0 = (size_t)p_end[p] * N, b1 = (size_t)(p_end[p] + W_a) * N;
                for (int i = 0; i < N; ++i) {
                    double ax = (c_px[a1 + i] - c_px[a0 + i]) * invW;
                    double ay = (c_py[a1 + i] - c_py[a0 + i]) * invW;
                    double az = (c_pz[a1 + i] - c_pz[a0 + i]) * invW;
                    double bx = (c_px[b1 + i] - c_px[b0 + i]) * invW;
                    double by = (c_py[b1 + i] - c_py[b0 + i]) * invW;
                    double bz = (c_pz[b1 + i] - c_pz[b0 + i]) * invW;
                    dr_box[i] = std::sqrt((bx - ax) * (bx - ax) + (by - ay) * (by - ay) + (bz - az) * (bz - az));
                }
                strata_box = build_fine_strata(dr_box, 100);
                strata_sp_box = build_species_strata(dr_box, 10);
            }

            // Species A/B masks and strict interior [p_beg + W_a, p_end - W_a) mask
            std::vector<uint8_t> has_ex_A(N, 0), has_ex_B(N, 0), has_ex_in(N, 0);
            int n_exA_p = 0, n_exB_p = 0, n_in_p = 0;
            for (int i = 0; i < N; ++i) {
                if (has_ex_pre[i]) {
                    if (tr.type[i] == 1) { has_ex_B[i] = 1; n_exB_p++; }
                    else { has_ex_A[i] = 1; n_exA_p++; }
                }
            }
            for (int k : pre_ex_idx) {
                if (exs[k].f0 >= p_beg[p] + W_a && exs[k].f0 < p_end[p] - W_a) has_ex_in[exs[k].pid] = 1;
            }
            for (int i = 0; i < N; ++i) if (has_ex_in[i]) n_in_p++;
            prior_pool_exA[p] += n_exA_p;
            prior_pool_exB[p] += n_exB_p;
            prior_pool_in_ex[p] += n_in_p;
            prior_fB_ex[p] += n_exB_p;
            prior_fB_mob22[p] += eval_exact_strata_E(strata_pre, has_ex_pre, is_typeB);
            for (int i = 0; i < N; ++i) {
                if (in_av_pre[i] && tr.type[i] == 1) prior_fB_av[p] += 1.0;
                if (in_iso_pre[i] && tr.type[i] == 1) prior_fB_iso[p] += 1.0;
            }

            // Self-excluded spatial neighbor masks at frame fs (and also at e.f0)
            std::vector<uint8_t> nb13(N, 0), nb13_ef0(N, 0), nb20(N, 0), nb13_av(N, 0), nb13_iso(N, 0);
            const double r13_2 = r_cl * r_cl, r20_2 = r_erode * r_erode;
            std::vector<int> pre_ex_pids, pre_av_pids, pre_iso_pids;
            for (int i = 0; i < N; ++i) {
                if (has_ex_pre[i]) pre_ex_pids.push_back(i);
                if (in_av_pre[i])  pre_av_pids.push_back(i);
                if (in_iso_pre[i]) pre_iso_pids.push_back(i);
            }
            for (int j = 0; j < N; ++j) {
                if (has_ex_pre[j]) continue; // STRICTLY self-excluded!
                double xj = c0[3 * j], yj = c0[3 * j + 1], zj = c0[3 * j + 2];
                for (int pid : pre_ex_pids) {
                    double dx = tr.min_img(xj - c0[3 * pid]);
                    double dy = tr.min_img(yj - c0[3 * pid + 1]);
                    double dz = tr.min_img(zj - c0[3 * pid + 2]);
                    double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 <= r20_2) {
                        nb20[j] = 1;
                        if (r2 <= r13_2) { nb13[j] = 1; break; }
                    }
                }
                for (int k : pre_ex_idx) {
                    const auto& e = exs[k];
                    double dx = tr.min_img(xj - e.x);
                    double dy = tr.min_img(yj - e.y);
                    double dz = tr.min_img(zj - e.z);
                    if (dx * dx + dy * dy + dz * dz <= r13_2) { nb13_ef0[j] = 1; break; }
                }
                for (int pid : pre_av_pids) {
                    double dx = tr.min_img(xj - c0[3 * pid]);
                    double dy = tr.min_img(yj - c0[3 * pid + 1]);
                    double dz = tr.min_img(zj - c0[3 * pid + 2]);
                    if (dx * dx + dy * dy + dz * dz <= r13_2) { nb13_av[j] = 1; break; }
                }
                if (!nb13_av[j]) {
                    for (int pid : pre_iso_pids) {
                        double dx = tr.min_img(xj - c0[3 * pid]);
                        double dy = tr.min_img(yj - c0[3 * pid + 1]);
                        double dz = tr.min_img(zj - c0[3 * pid + 2]);
                        if (dx * dx + dy * dy + dz * dz <= r13_2) { nb13_iso[j] = 1; break; }
                    }
                }
            }

            // Radial correlation g_priorEX_laterCRR(r) at frame fs (distinct particles j != pid)
            for (int pid : pre_ex_pids) {
                double xp = c0[3 * pid], yp = c0[3 * pid + 1], zp = c0[3 * pid + 2];
                for (int j = 0; j < N; ++j) {
                    if (j == pid) continue;
                    double dx = tr.min_img(c0[3 * j] - xp);
                    double dy = tr.min_img(c0[3 * j + 1] - yp);
                    double dz = tr.min_img(c0[3 * j + 2] - zp);
                    double d = std::sqrt(dx * dx + dy * dy + dz * dz);
                    int b = (int)(d / R_PRIOR_MAX * NR_PRIOR);
                    if (b >= 0 && b < NR_PRIOR) {
                        prior_gr_tot[p][b] += 1.0;
                        for (int c = 0; c < 3; ++c) if ((*crr_sets[c])[j]) prior_gr_obs[p][c][b] += 1.0;
                    }
                }
            }
            // One prior-mobility-matched draw per window for radial correlation baseline
            {
                std::vector<int> mob_pids;
                int n_st = (int)strata_pre.size();
                for (int b = 0; b < n_st; ++b) {
                    int kcnt = 0;
                    for (int idx : strata_pre[b]) if (has_ex_pre[idx]) kcnt++;
                    if (kcnt == 0) continue;
                    auto buf = strata_pre[b];
                    int m = (int)buf.size();
                    for (int t = 0; t < kcnt; ++t) {
                        std::uniform_int_distribution<int> ud(t, m - 1);
                        std::swap(buf[t], buf[ud(rng)]);
                        mob_pids.push_back(buf[t]);
                    }
                }
                for (int pid : mob_pids) {
                    double xp = c0[3 * pid], yp = c0[3 * pid + 1], zp = c0[3 * pid + 2];
                    for (int j = 0; j < N; ++j) {
                        if (j == pid) continue;
                        double dx = tr.min_img(c0[3 * j] - xp);
                        double dy = tr.min_img(c0[3 * j + 1] - yp);
                        double dz = tr.min_img(c0[3 * j + 2] - zp);
                        double d = std::sqrt(dx * dx + dy * dy + dz * dz);
                        int b = (int)(d / R_PRIOR_MAX * NR_PRIOR);
                        if (b >= 0 && b < NR_PRIOR) {
                            prior_gr_mob_tot[p][b] += 1.0;
                            for (int c = 0; c < 3; ++c) if ((*crr_sets[c])[j]) prior_gr_mob[p][c][b] += 1.0;
                        }
                    }
                }
            }

            // Pool counts & per-window metrics
            prior_pool_N[p] += N;
            prior_pool_ex[p] += n_ex_p;
            prior_pool_av[p] += n_av_p;
            prior_pool_iso[p] += n_iso_p;
            int n_nb13 = 0, n_nb13e = 0, n_nb20 = 0, n_nb13av = 0, n_nb13iso = 0;
            for (int i = 0; i < N; ++i) {
                n_nb13 += nb13[i]; n_nb13e += nb13_ef0[i]; n_nb20 += nb20[i];
                n_nb13av += nb13_av[i]; n_nb13iso += nb13_iso[i];
            }
            prior_pool_nb13[p] += n_nb13; prior_pool_nb13_ef0[p] += n_nb13e;
            prior_pool_nb20[p] += n_nb20; prior_pool_nb13_av[p] += n_nb13av;
            prior_pool_nb13_iso[p] += n_nb13iso;

            for (int c = 0; c < 3; ++c) {
                const auto& crr = *crr_sets[c];
                int nc = 0, nex_c = 0, nav_c = 0, niso_c = 0;
                int n13_c = 0, n13e_c = 0, n20_c = 0, n13av_c = 0, n13iso_c = 0;
                for (int i = 0; i < N; ++i) {
                    if (!crr[i]) continue;
                    nc++;
                    if (has_ex_pre[i]) nex_c++;
                    if (in_av_pre[i])  nav_c++;
                    if (in_iso_pre[i]) niso_c++;
                    if (nb13[i])       n13_c++;
                    if (nb13_ef0[i])   n13e_c++;
                    if (nb20[i])       n20_c++;
                    if (nb13_av[i])    n13av_c++;
                    if (nb13_iso[i])   n13iso_c++;
                }
                prior_pool_crr[p][c] += nc;
                prior_pool_ex_c[p][c] += nex_c;
                prior_pool_av_c[p][c] += nav_c;
                prior_pool_iso_c[p][c] += niso_c;
                prior_pool_nb13_c[p][c] += n13_c;
                prior_pool_nb13_ef0_c[p][c] += n13e_c;
                prior_pool_nb20_c[p][c] += n20_c;
                prior_pool_nb13_av_c[p][c] += n13av_c;
                prior_pool_nb13_iso_c[p][c] += n13iso_c;

                double fc = (double)nc / N;
                pm.F_crr_has_ex[c] = (nc > 0) ? (double)nex_c / nc : 0.0;
                pm.R_crr_ex[c] = (n_ex_p > 0 && fc > 0) ? ((double)nex_c / n_ex_p) / fc : -1.0;
                pm.R_crr_av[c] = (n_av_p > 0 && fc > 0) ? ((double)nav_c / n_av_p) / fc : -1.0;
                pm.R_crr_iso[c] = (n_iso_p > 0 && fc > 0) ? ((double)niso_c / n_iso_p) / fc : -1.0;

                int uex = nc + n_ex_p - nex_c;
                pm.ex_jacc[c] = (uex > 0) ? (double)nex_c / uex : 0.0;
                double pe = (double)n_ex_p / N, pie = pe * fc, pue = pe + fc - pie;
                pm.ex_rand_jacc[c] = (pue > 0) ? pie / pue : 0.0;

                int uav = nc + n_av_p - nav_c;
                pm.av_jacc[c] = (uav > 0) ? (double)nav_c / uav : 0.0;
                double pa = (double)n_av_p / N, pia = pa * fc, pua = pa + fc - pia;
                pm.av_rand_jacc[c] = (pua > 0) ? pia / pua : 0.0;

                pm.R_nb13[c] = (n_nb13 > 0 && fc > 0) ? ((double)n13_c / n_nb13) / fc : -1.0;
                pm.R_nb13_ef0[c] = (n_nb13e > 0 && fc > 0) ? ((double)n13e_c / n_nb13e) / fc : -1.0;
                pm.R_nb20[c] = (n_nb20 > 0 && fc > 0) ? ((double)n20_c / n_nb20) / fc : -1.0;
                pm.R_nb13_av[c] = (n_nb13av > 0 && fc > 0) ? ((double)n13av_c / n_nb13av) / fc : -1.0;
                pm.R_nb13_iso[c] = (n_nb13iso > 0 && fc > 0) ? ((double)n13iso_c / n_nb13iso) / fc : -1.0;

                // Prior-mobility-matched nulls (20 MC draws)
                auto mn_pex = eval_mob_null(strata_pre, has_ex_pre, crr, c0, true, true, 20);
                auto mn_pav = eval_mob_null(strata_pre, in_av_pre, crr, c0, false, false, 20);
                pm.R_crr_ex_mob[c] = (n_ex_p > 0 && fc > 0) ? mn_pex.R_crr : -1.0;
                pm.ex_mob_jacc[c] = mn_pex.jacc;
                pm.av_mob_jacc[c] = mn_pav.jacc;
                pm.av_mob_cl_jacc[c] = mn_pex.jacc_cl;
                pm.R_nb13_mob[c] = mn_pex.R_nb13;
                pm.R_nb20_mob[c] = mn_pex.R_nb20;
                prior_pool_nb13_mob_n[p][c] += mn_pex.mean_n13;
                prior_pool_nb13_mob_c[p][c] += mn_pex.mean_n13_c;
                prior_pool_nb20_mob_n[p][c] += mn_pex.mean_n20;
                prior_pool_nb20_mob_c[p][c] += mn_pex.mean_n20_c;

                // Exact analytical (zero-MC-variance) identically-weighted pooled & equal-window nulls + species controls
                for (int i = 0; i < N; ++i) if (crr[i] && tr.type[i] == 1) prior_fB_crr[p][c] += 1.0;
                if (n_ex_p > 0 && fc > 0) {
                    double e22 = eval_exact_strata_E(strata_pre, has_ex_pre, crr);
                    double ef100 = eval_exact_strata_E(strata_fine, has_ex_pre, crr);
                    double esp = eval_exact_strata_E(strata_sp, has_ex_pre, crr);
                    pm.R_crr_ex_mob_exact[c] = (e22 / n_ex_p) / fc;
                    pm.R_crr_ex_fine_mob[c] = (ef100 / n_ex_p) / fc;
                    pm.R_crr_ex_sp_mob[c] = (esp / n_ex_p) / fc;
                    prior_pool_ex_mob[p][c] += e22;
                    prior_pool_ex_fine[p][c] += ef100;
                    prior_pool_ex_sp[p][c] += esp;
                    if (has_box) {
                        double ebox = eval_exact_strata_E(strata_box, has_ex_pre, crr);
                        double espbox = eval_exact_strata_E(strata_sp_box, has_ex_pre, crr);
                        pm.R_crr_ex_box_mob[c] = (ebox / n_ex_p) / fc;
                        pm.R_crr_ex_sp_box_mob[c] = (espbox / n_ex_p) / fc;
                        prior_pool_ex_box[p][c] += ebox;
                        prior_pool_ex_sp_box[p][c] += espbox;
                    }
                    int nAc = 0, nBc = 0;
                    for (int i = 0; i < N; ++i) {
                        if (has_ex_A[i] && crr[i]) nAc++;
                        if (has_ex_B[i] && crr[i]) nBc++;
                    }
                    prior_pool_exA_c[p][c] += nAc;
                    prior_pool_exB_c[p][c] += nBc;
                    prior_pool_exA_sp[p][c] += eval_exact_strata_E(strata_sp, has_ex_A, crr);
                    prior_pool_exB_sp[p][c] += eval_exact_strata_E(strata_sp, has_ex_B, crr);
                }
                if (n_av_p > 0 && fc > 0) {
                    double eav22 = eval_exact_strata_E(strata_pre, in_av_pre, crr);
                    double eavsp = eval_exact_strata_E(strata_sp, in_av_pre, crr);
                    pm.R_crr_av_mob[c] = (eav22 / n_av_p) / fc;
                    pm.R_crr_av_sp_mob[c] = (eavsp / n_av_p) / fc;
                    prior_pool_av_mob[p][c] += eav22;
                    prior_pool_av_sp[p][c] += eavsp;
                }
                if (n_iso_p > 0 && fc > 0) {
                    double eiso22 = eval_exact_strata_E(strata_pre, in_iso_pre, crr);
                    double eisosp = eval_exact_strata_E(strata_sp, in_iso_pre, crr);
                    pm.R_crr_iso_mob[c] = (eiso22 / n_iso_p) / fc;
                    pm.R_crr_iso_sp_mob[c] = (eisosp / n_iso_p) / fc;
                    prior_pool_iso_mob[p][c] += eiso22;
                    prior_pool_iso_sp[p][c] += eisosp;
                }
                if (n_in_p > 0 && fc > 0) {
                    int ninc = 0;
                    for (int i = 0; i < N; ++i) if (has_ex_in[i] && crr[i]) ninc++;
                    prior_pool_in_c[p][c] += ninc;
                    prior_pool_in_mob22[p][c] += eval_exact_strata_E(strata_pre, has_ex_in, crr);
                    prior_pool_in_sp[p][c] += eval_exact_strata_E(strata_sp, has_ex_in, crr);
                }
                // Species-stratified Jaccard nulls using independent rng_sp so rng_null stays untouched
                std::swap(rng, rng_sp);
                auto mn_sp_ex = eval_mob_null(strata_sp, has_ex_pre, crr, c0, false, false, 20);
                auto mn_sp_av = eval_mob_null(strata_sp, in_av_pre, crr, c0, false, false, 20);
                pm.ex_sp_mob_jacc[c] = mn_sp_ex.jacc;
                pm.av_sp_mob_jacc[c] = mn_sp_av.jacc;
                std::swap(rng, rng_sp);
            }
        }
        std::swap(rng, rng_null);

        // LFS persistence levels over [fs, fe]
        int df_s_loc = std::min(df_W, std::max(2, df_short));
        std::vector<int> occ_short(N, 0), occ_full(N, 0), first_exit(N, -1);
        for (int f = fs; f <= fe; ++f) {
            for (int i = 0; i < N; ++i) {
                if (lfs_frames[f].in_lfs[i]) {
                    occ_full[i]++;
                    if (f < fs + df_s_loc) occ_short[i]++;
                } else {
                    if (first_exit[i] == -1 && f > fs) first_exit[i] = f;
                }
            }
        }
        int n_full_f = df_W + 1;
        int thr80_full = (int)std::ceil(0.80 * n_full_f);
        int thr80_short = (int)std::ceil(0.80 * df_s_loc);

        std::vector<uint8_t> lfs_lvl[4];
        for (int l = 0; l < 4; ++l) lfs_lvl[l].assign(N, 0);
        for (int i = 0; i < N; ++i) {
            if (lfs_frames[fs].in_lfs[i]) lfs_lvl[0][i] = 1;
            if (occ_short[i] >= thr80_short) lfs_lvl[1][i] = 1;
            if (occ_full[i] >= thr80_full) lfs_lvl[2][i] = 1;
            if (occ_full[i] == n_full_f) lfs_lvl[3][i] = 1;
        }

        // Compute R_crr_lfs[c][l] and R_ex_lfs_*
        double p_ex_w = (double)n_ex_part / N;
        for (int l = 0; l < 4; ++l) {
            int n_l = 0, n_l_ex = 0;
            for (int i = 0; i < N; ++i) if (lfs_lvl[l][i]) { n_l++; if (ex_cnt[i] > 0) n_l_ex++; }
            if (l == 0) wm.R_ex_lfs_inst = (n_l > 0 && p_ex_w > 0) ? ((double)n_l_ex / n_l) / p_ex_w : -1.0;
            if (l == 1) wm.R_ex_lfs_ll   = (n_l > 0 && p_ex_w > 0) ? ((double)n_l_ex / n_l) / p_ex_w : -1.0;
            if (l == 2) wm.R_ex_lfs_full = (n_l > 0 && p_ex_w > 0) ? ((double)n_l_ex / n_l) / p_ex_w : -1.0;
            for (int c = 0; c < 3; ++c) {
                const auto& crr = *crr_sets[c];
                int n_l_c = 0;
                for (int i = 0; i < N; ++i) if (lfs_lvl[l][i] && crr[i]) n_l_c++;
                wm.R_crr_lfs[c][l] = (n_l > 0 && wm.f_crr[c] > 0) ? ((double)n_l_c / n_l) / wm.f_crr[c] : -1.0;
            }
        }

        // Persistence sweep conditioned on in_lfs at fs: occupancy >= 0, 20%, 40%, 60%, 80%, 100% of [fs, fe]
        const double occ_fracs[6] = {0.0, 0.20, 0.40, 0.60, 0.80, 1.00};
        for (int oi = 0; oi < 6; ++oi) {
            int thr_o = (oi == 0) ? 1 : (int)std::ceil(occ_fracs[oi] * n_full_f);
            int n_o = 0, n_o_c[3] = {0,0,0};
            for (int i = 0; i < N; ++i) {
                if (!lfs_frames[fs].in_lfs[i]) continue;
                if (occ_full[i] >= thr_o) {
                    n_o++;
                    for (int c = 0; c < 3; ++c) if ((*crr_sets[c])[i]) n_o_c[c]++;
                }
            }
            wm.f_lfs_occ[oi] = (double)n_o / N;
            for (int c = 0; c < 3; ++c) {
                wm.R_crr_occ[c][oi] = (n_o > 0 && wm.f_crr[c] > 0) ? ((double)n_o_c[c] / n_o) / wm.f_crr[c] : -1.0;
            }
        }

        // Exact Survival-and-Erosion Decomposition (NON-CIRCULAR & SYMMETRIC):
        // Uses ALL trajectory excitations in [fs - df_causal, fe + df_causal] so that
        // BEFORE [fd - df_causal, fd) and AFTER (fd, fd + df_causal] have IDENTICAL width!
        std::vector<int> ext_ex_idx;
        for (int k = 0; k < Nex; ++k) {
            if (exs[k].f0 >= fs - df_causal && exs[k].f0 <= fe + df_causal) ext_ex_idx.push_back(k);
        }
        std::vector<int> ext_ex_f0_shuf(ext_ex_idx.size());
        for (size_t m = 0; m < ext_ex_idx.size(); ++m) ext_ex_f0_shuf[m] = exs[ext_ex_idx[m]].f0;
        std::shuffle(ext_ex_f0_shuf.begin(), ext_ex_f0_shuf.end(), rng);

        auto run_decomp = [&](const std::vector<uint8_t>& init_lfs, bool do_pool,
                              double& fP, double& fDex, double& fDsp,
                              double RP[3], double RDex[3], double RDsp[3],
                              bool do_shuf) {
            int n_tot = 0, nP = 0, nDex = 0, nDsp = 0;
            int nP_c[3] = {0,0,0}, nDex_c[3] = {0,0,0}, nDsp_c[3] = {0,0,0};
            int aDex = 0, aDsp = 0, aDex_c[3] = {0,0,0}, aDsp_c[3] = {0,0,0};
            int sDex = 0, sDsp = 0, sDex_c[3] = {0,0,0}, sDsp_c[3] = {0,0,0};
            if (do_pool) {
                pool_N += N;
                for (int c = 0; c < 3; ++c) for (int i = 0; i < N; ++i) pool_crr[c] += (*crr_sets[c])[i];
            }
            for (int i = 0; i < N; ++i) {
                if (!init_lfs[i]) continue;
                n_tot++;
                if (do_pool) {
                    pool_lfs0++;
                    for (int c = 0; c < 3; ++c) pool_lfs0_crr[c] += (*crr_sets[c])[i];
                }
                if (occ_full[i] >= thr80_full) {
                    nP++;
                    for (int c = 0; c < 3; ++c) if ((*crr_sets[c])[i]) nP_c[c]++;
                } else {
                    int fd = (first_exit[i] > 0) ? first_exit[i] : fs + 1;
                    const float* cd = &coords[(size_t)fd * 3 * N];
                    double xi = cd[3 * i], yi = cd[3 * i + 1], zi = cd[3 * i + 2];
                    bool eroded = false, eroded_aft = false, eroded_shuf = false, in_act_zone = false;
                    for (size_t m = 0; m < ext_ex_idx.size(); ++m) {
                        const auto& e = exs[ext_ex_idx[m]];
                        if (e.pid == i) continue; // STRICTLY EXTERNAL neighboring excitation!
                        double dx = tr.min_img(xi - e.x);
                        double dy = tr.min_img(yi - e.y);
                        double dz = tr.min_img(zi - e.z);
                        if (dx * dx + dy * dy + dz * dz > r_erode * r_erode) continue;
                        if (e.f0 >= fs && e.f0 <= fe) in_act_zone = true;
                        if (e.f0 < fd && e.f0 >= fd - df_causal) eroded = true;
                        if (do_shuf && e.f0 > fd && e.f0 <= fd + df_causal) eroded_aft = true;
                        if (do_shuf && ext_ex_f0_shuf[m] < fd && ext_ex_f0_shuf[m] >= fd - df_causal) eroded_shuf = true;
                    }
                    if (do_pool) {
                        pool_diss_tot++;
                        if (fd < fs + df_causal) pool_diss_spill++;
                        if (in_act_zone) {
                            pool_act_D++;
                            for (int c = 0; c < 3; ++c) pool_act_Dc[c] += (*crr_sets[c])[i];
                        } else {
                            pool_qui_D++;
                            for (int c = 0; c < 3; ++c) pool_qui_Dc[c] += (*crr_sets[c])[i];
                        }
                        if (fd >= fs + df_causal && fd <= fe - df_causal) {
                            pool_int_tot++;
                            if (eroded) {
                                pool_int_bef++;
                                for (int c = 0; c < 3; ++c) pool_int_bef_c[c] += (*crr_sets[c])[i];
                            }
                            if (eroded_aft) {
                                pool_int_aft++;
                                for (int c = 0; c < 3; ++c) pool_int_aft_c[c] += (*crr_sets[c])[i];
                            }
                        }
                    }
                    if (eroded) {
                        nDex++;
                        for (int c = 0; c < 3; ++c) if ((*crr_sets[c])[i]) nDex_c[c]++;
                    } else {
                        nDsp++;
                        for (int c = 0; c < 3; ++c) if ((*crr_sets[c])[i]) nDsp_c[c]++;
                    }
                    if (do_shuf) {
                        if (eroded_aft) {
                            aDex++;
                            for (int c = 0; c < 3; ++c) if ((*crr_sets[c])[i]) aDex_c[c]++;
                        } else {
                            aDsp++;
                            for (int c = 0; c < 3; ++c) if ((*crr_sets[c])[i]) aDsp_c[c]++;
                        }
                        if (eroded_shuf) {
                            sDex++;
                            for (int c = 0; c < 3; ++c) if ((*crr_sets[c])[i]) sDex_c[c]++;
                        } else {
                            sDsp++;
                            for (int c = 0; c < 3; ++c) if ((*crr_sets[c])[i]) sDsp_c[c]++;
                        }
                    }
                }
            }
            if (do_pool) {
                pool_P += nP; pool_Dex += nDex; pool_Dsp += nDsp;
                pool_aft_Dex += aDex; pool_aft_Dsp += aDsp;
                pool_shuf_Dex += sDex; pool_shuf_Dsp += sDsp;
                for (int c = 0; c < 3; ++c) {
                    pool_P_c[c] += nP_c[c]; pool_Dex_c[c] += nDex_c[c]; pool_Dsp_c[c] += nDsp_c[c];
                    pool_aft_Dex_c[c] += aDex_c[c]; pool_aft_Dsp_c[c] += aDsp_c[c];
                    pool_shuf_Dex_c[c] += sDex_c[c]; pool_shuf_Dsp_c[c] += sDsp_c[c];
                }
            }
            if (n_tot > 0) {
                fP = (double)nP / n_tot;
                fDex = (double)nDex / n_tot;
                fDsp = (double)nDsp / n_tot;
                for (int c = 0; c < 3; ++c) {
                    double fc = wm.f_crr[c];
                    RP[c]   = (nP   > 0 && fc > 0) ? ((double)nP_c[c]   / nP)   / fc : 0.0;
                    RDex[c] = (nDex > 0 && fc > 0) ? ((double)nDex_c[c] / nDex) / fc : 0.0;
                    RDsp[c] = (nDsp > 0 && fc > 0) ? ((double)nDsp_c[c] / nDsp) / fc : 0.0;
                }
                if (do_shuf) {
                    wm.f_Dex_after = (double)aDex / n_tot;
                    wm.shuf_f_Dex = (double)sDex / n_tot;
                    for (int c = 0; c < 3; ++c) {
                        double fc = wm.f_crr[c];
                        wm.R_Dex_after[c] = (aDex > 0 && fc > 0) ? ((double)aDex_c[c] / aDex) / fc : 0.0;
                        wm.R_Dsp_after[c] = (aDsp > 0 && fc > 0) ? ((double)aDsp_c[c] / aDsp) / fc : 0.0;
                        wm.shuf_R_Dex[c]  = (sDex > 0 && fc > 0) ? ((double)sDex_c[c] / sDex) / fc : 0.0;
                        wm.shuf_R_Dsp[c]  = (sDsp > 0 && fc > 0) ? ((double)sDsp_c[c] / sDsp) / fc : 0.0;
                    }
                }
            }
        };

        run_decomp(lfs_lvl[0], true, wm.f_P, wm.f_Dex, wm.f_Dsp, wm.R_P, wm.R_Dex, wm.R_Dsp, true);
        run_decomp(lfs_lvl[1], false, wm.ll_f_P, wm.ll_f_Dex, wm.ll_f_Dsp, wm.ll_R_P, wm.ll_R_Dex, wm.ll_R_Dsp, false);

        // NEW Point 2: Apples-to-apples IN-WINDOW active/quiescent split for ALL, non-LFS0, LFS0, D_LFS0, P_LFS0
        {
            const double re2 = r_erode * r_erode;
            std::vector<uint8_t> act_ef0(N, 0), act_fs(N, 0);
            for (int k : win_ex_idx) {
                const auto& e = exs[k];
                const float* ce = &coords[(size_t)e.f0 * 3 * N];
                for (int i = 0; i < N; ++i) {
                    if (i == e.pid) continue; // strictly external!
                    if (!act_ef0[i]) {
                        double dx = tr.min_img(ce[3 * i] - e.x);
                        double dy = tr.min_img(ce[3 * i + 1] - e.y);
                        double dz = tr.min_img(ce[3 * i + 2] - e.z);
                        if (dx * dx + dy * dy + dz * dz <= re2) act_ef0[i] = 1;
                    }
                    if (!act_fs[i]) {
                        double dx = tr.min_img(c0[3 * i] - e.x);
                        double dy = tr.min_img(c0[3 * i + 1] - e.y);
                        double dz = tr.min_img(c0[3 * i + 2] - e.z);
                        if (dx * dx + dy * dy + dz * dz <= re2) act_fs[i] = 1;
                    }
                }
            }
            auto add_z = [&](ZoneCounters& z, int i, uint8_t is_act) {
                z.n_tot++;
                if (is_act) z.n_act++; else z.n_qui++;
                for (int c = 0; c < 3; ++c) {
                    if ((*crr_sets[c])[i]) {
                        z.c_tot[c]++;
                        if (is_act) z.c_act[c]++; else z.c_qui[c]++;
                    }
                }
            };
            for (int i = 0; i < N; ++i) {
                add_z(z_in_all_ef0, i, act_ef0[i]);
                add_z(z_in_all_fs,  i, act_fs[i]);
                if (lfs_frames[fs].in_lfs[i]) {
                    add_z(z_in_lfs_ef0, i, act_ef0[i]);
                    add_z(z_in_lfs_fs,  i, act_fs[i]);
                    if (occ_full[i] >= thr80_full) {
                        add_z(z_in_plfs_ef0, i, act_ef0[i]);
                        add_z(z_in_plfs_fs,  i, act_fs[i]);
                    } else {
                        add_z(z_in_dlfs_ef0, i, act_ef0[i]);
                        add_z(z_in_dlfs_fs,  i, act_fs[i]);
                    }
                } else {
                    add_z(z_in_nlfs_ef0, i, act_ef0[i]);
                    add_z(z_in_nlfs_fs,  i, act_fs[i]);
                }
            }
        }

        // NEW Point 2: Strictly PRE-WINDOW (prospective, ZERO look-ahead!) motif persistence & active/quiescent split
        if (fs >= W_a + df_W) {
            wm.pre_lfs_valid = true;
            n_pre_lfs_wins++;
            pre_pool_N += N;
            for (int c = 0; c < 3; ++c) {
                for (int i = 0; i < N; ++i) pre_pool_crr[c] += (*crr_sets[c])[i];
            }
            // Pre-window LFS occupancy over [fs - df_W, fs] (exact same n_full_f = df_W + 1 frames!)
            std::vector<int> occ_pre_full(N, 0), occ_pre_short(N, 0);
            int f_pre_beg = fs - df_W;
            int f_pre_s_beg = fs - df_s_loc + 1;
            for (int f = f_pre_beg; f <= fs; ++f) {
                for (int i = 0; i < N; ++i) {
                    if (lfs_frames[f].in_lfs[i]) {
                        occ_pre_full[i]++;
                        if (f >= f_pre_s_beg) occ_pre_short[i]++;
                    }
                }
            }
            // Pre-window occupancy sweep conditioned on in_lfs at fs
            for (int oi = 0; oi < 6; ++oi) {
                int thr_o = (oi == 0) ? 1 : (int)std::ceil(occ_fracs[oi] * n_full_f);
                int n_o = 0, n_o_c[3] = {0,0,0};
                for (int i = 0; i < N; ++i) {
                    if (!lfs_frames[fs].in_lfs[i]) continue;
                    if (occ_pre_full[i] >= thr_o) {
                        n_o++;
                        for (int c = 0; c < 3; ++c) if ((*crr_sets[c])[i]) n_o_c[c]++;
                    }
                }
                pre_pool_occ_n[oi] += n_o;
                for (int c = 0; c < 3; ++c) pre_pool_occ_c[oi][c] += n_o_c[c];
                wm.pre_f_lfs_occ[oi] = (double)n_o / N;
                for (int c = 0; c < 3; ++c) {
                    wm.pre_R_crr_occ[c][oi] = (n_o > 0 && wm.f_crr[c] > 0) ? ((double)n_o_c[c] / n_o) / wm.f_crr[c] : -1.0;
                }
            }
            // Pre-window short (5*t_a) long-lived LFS (Lang-style defined strictly BEFORE fs!)
            {
                int n_ll = 0, n_ll_c[3] = {0,0,0};
                for (int i = 0; i < N; ++i) {
                    if (occ_pre_short[i] >= thr80_short) {
                        n_ll++;
                        pre_pool_llshort_n++;
                        for (int c = 0; c < 3; ++c) if ((*crr_sets[c])[i]) { n_ll_c[c]++; pre_pool_llshort_c[c]++; }
                        if (lfs_frames[fs].in_lfs[i]) {
                            pre_pool_llshort_in0_n++;
                            for (int c = 0; c < 3; ++c) if ((*crr_sets[c])[i]) pre_pool_llshort_in0_c[c]++;
                        }
                    }
                }
                wm.pre_f_llshort = (double)n_ll / N;
                for (int c = 0; c < 3; ++c) {
                    wm.pre_R_crr_llshort[c] = (n_ll > 0 && wm.f_crr[c] > 0) ? ((double)n_ll_c[c] / n_ll) / wm.f_crr[c] : -1.0;
                }
            }
            // Pre-window active zone: strictly external excitation in [fs - df_W, fs) within r_erode at e.f0
            const double re2 = r_erode * r_erode;
            std::vector<uint8_t> pre_act(N, 0);
            for (int k = 0; k < Nex; ++k) {
                const auto& e = exs[k];
                if (e.f0 < f_pre_beg || e.f0 >= fs) continue;
                const float* ce = &coords[(size_t)e.f0 * 3 * N];
                for (int i = 0; i < N; ++i) {
                    if (i == e.pid || pre_act[i]) continue;
                    double dx = tr.min_img(ce[3 * i] - e.x);
                    double dy = tr.min_img(ce[3 * i + 1] - e.y);
                    double dz = tr.min_img(ce[3 * i + 2] - e.z);
                    if (dx * dx + dy * dy + dz * dz <= re2) pre_act[i] = 1;
                }
            }
            auto add_z = [&](ZoneCounters& z, int i, uint8_t is_act) {
                z.n_tot++;
                if (is_act) z.n_act++; else z.n_qui++;
                for (int c = 0; c < 3; ++c) {
                    if ((*crr_sets[c])[i]) {
                        z.c_tot[c]++;
                        if (is_act) z.c_act[c]++; else z.c_qui[c]++;
                    }
                }
            };
            for (int i = 0; i < N; ++i) {
                if (!lfs_frames[fs].in_lfs[i]) {
                    add_z(z_pre_nlfs, i, pre_act[i]);
                } else {
                    add_z(z_pre_lfs, i, pre_act[i]);
                    pre_pool_lfs0++;
                    for (int c = 0; c < 3; ++c) if ((*crr_sets[c])[i]) pre_pool_lfs0_c[c]++;
                    if (occ_pre_full[i] >= thr80_full) {
                        add_z(z_pre_Plfs, i, pre_act[i]);
                        pre_pool_P++;
                        for (int c = 0; c < 3; ++c) if ((*crr_sets[c])[i]) pre_pool_P_c[c]++;
                        if (occ_full[i] >= thr80_full) {
                            pre_pool_P_stays_P++;
                            for (int c = 0; c < 3; ++c) if ((*crr_sets[c])[i]) pre_pool_P_stays_c[c]++;
                        } else {
                            pre_pool_P_diss++;
                            for (int c = 0; c < 3; ++c) if ((*crr_sets[c])[i]) pre_pool_P_diss_c[c]++;
                        }
                    } else {
                        add_z(z_pre_Tlfs, i, pre_act[i]);
                        if (pre_act[i]) {
                            pre_pool_Tact++;
                            for (int c = 0; c < 3; ++c) if ((*crr_sets[c])[i]) pre_pool_Tact_c[c]++;
                        } else {
                            pre_pool_Tqui++;
                            for (int c = 0; c < 3; ++c) if ((*crr_sets[c])[i]) pre_pool_Tqui_c[c]++;
                        }
                    }
                }
            }
            // Gapped pre-window active/quiescent split: [fs - df_W - P_a, fs - P_a)
            if (fs >= W_a + P_a + df_W) {
                n_pre_gap_wins++;
                pregap_pool_N += N;
                for (int c = 0; c < 3; ++c) {
                    for (int i = 0; i < N; ++i) pregap_pool_crr[c] += (*crr_sets[c])[i];
                }
                std::vector<uint8_t> pg_act(N, 0);
                int g_beg = fs - df_W - P_a, g_end = fs - P_a;
                for (int k = 0; k < Nex; ++k) {
                    const auto& e = exs[k];
                    if (e.f0 < g_beg || e.f0 >= g_end) continue;
                    const float* ce = &coords[(size_t)e.f0 * 3 * N];
                    for (int i = 0; i < N; ++i) {
                        if (i == e.pid || pg_act[i]) continue;
                        double dx = tr.min_img(ce[3 * i] - e.x);
                        double dy = tr.min_img(ce[3 * i + 1] - e.y);
                        double dz = tr.min_img(ce[3 * i + 2] - e.z);
                        if (dx * dx + dy * dy + dz * dz <= re2) pg_act[i] = 1;
                    }
                }
                for (int i = 0; i < N; ++i) {
                    if (!lfs_frames[fs].in_lfs[i]) add_z(z_pregap_nlfs, i, pg_act[i]);
                    else add_z(z_pregap_lfs, i, pg_act[i]);
                }
            }
        }

        // Time-resolved spatial invasion: distance d0 to closest LFS center at fs
        const auto& cen0 = lfs_frames[fs].centers;
        if (!cen0.empty()) {
            std::vector<double> d0_all(N);
            for (int i = 0; i < N; ++i) {
                double dmin2 = 1e30;
                double xi = c0[3 * i], yi = c0[3 * i + 1], zi = c0[3 * i + 2];
                for (int c : cen0) {
                    double dx = tr.min_img(xi - c0[3 * c]);
                    double dy = tr.min_img(yi - c0[3 * c + 1]);
                    double dz = tr.min_img(zi - c0[3 * c + 2]);
                    double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 < dmin2) dmin2 = r2;
                }
                d0_all[i] = std::sqrt(dmin2);
                int b = (int)(d0_all[i] / D_MAX * ND_BINS);
                if (b >= 0 && b < ND_BINS) {
                    inv_rand[b] += 1.0;
                    if (cl_top5.in_crr_ge2[i]) inv_crr_top5[b] += 1.0;
                    if (cl_fix.in_crr_ge2[i]) inv_crr_fix[b] += 1.0;
                }
            }
            for (int k : win_ex_idx) {
                const auto& e = exs[k];
                double phase = (double)(e.f0 - fs) / std::max(1, df_W);
                int b = (int)(d0_all[e.pid] / D_MAX * ND_BINS);
                if (b >= 0 && b < ND_BINS) {
                    if (phase < 0.25) inv_ex_early[b] += 1.0;
                    else if (phase < 0.60) inv_ex_mid[b] += 1.0;
                    else inv_ex_late[b] += 1.0;
                }
            }
        }
        wins.push_back(wm);
    }

    // Helper: mean & SE across windows
    auto mean_se = [&](auto getter) -> std::pair<double, double> {
        std::vector<double> vals;
        for (const auto& w : wins) {
            double v = getter(w);
            if (std::isfinite(v) && v >= -0.5) vals.push_back(v);
        }
        if (vals.empty()) return {-1.0, 0.0};
        double m = std::accumulate(vals.begin(), vals.end(), 0.0) / vals.size();
        double s2 = 0.0;
        for (double v : vals) s2 += (v - m) * (v - m);
        double se = (vals.size() > 1) ? std::sqrt(s2 / (vals.size() * (vals.size() - 1))) : 0.0;
        return {m, se};
    };

    // Write comprehensive JSON summary
    std::ofstream jf(out_json.empty() ? (traj_path + ".json") : out_json);
    auto jval = [&](double v) {
        if (!std::isfinite(v)) return std::string("null");
        char b[64]; std::snprintf(b, sizeof(b), "%.6g", v); return std::string(b);
    };
    auto jms = [&](const std::string& name, std::pair<double, double> p, bool comma = true) {
        jf << "  \"" << name << "\": [" << jval(p.first) << ", " << jval(p.second) << "]" << (comma ? ",\n" : "\n");
    };

    jf << "{\n";
    jf << "  \"traj\": \"" << traj_path << "\",\n";
    jf << "  \"N\": " << N << ", \"F\": " << F << ", \"L\": " << jval(L)
       << ", \"rho\": " << jval(rho) << ", \"T\": " << jval(tr.T)
       << ", \"dt_samp\": " << jval(dt_samp) << ", \"use_is\": " << use_is << ",\n";
    jf << "  \"params\": {\"a\": " << jval(a_thresh) << ", \"t_a\": " << jval(t_a)
       << ", \"t_pers\": " << jval(t_pers) << ", \"r_cl\": " << jval(r_cl)
       << ", \"crr_frac\": " << jval(crr_frac) << ", \"r_fixed\": " << jval(r_fixed)
       << ", \"r_erode\": " << jval(r_erode) << ", \"k\": " << jval(k_val) << "},\n";
    jf << "  \"dynamics\": {\n"
       << "    \"tau_alpha\": " << jval(tau_alpha) << ", \"tau_alpha_h1\": " << jval(tau_alpha_h1)
       << ", \"tau_alpha_h2\": " << jval(tau_alpha_h2) << ",\n"
       << "    \"t_star\": " << jval(t_star) << ", \"alpha2_max\": " << jval(a2_max)
       << ", \"tau_crr_mincl\": " << jval(tau_crr_mincl) << ", \"tau_W\": " << jval(tau_W) << "\n  },\n";
    jf << "  \"lfs\": {\n"
       << "    \"f_lfs_inst\": " << jval(f_lfs_inst) << ", \"f_lfs_h1\": " << jval(f_lfs_h1)
       << ", \"f_lfs_h2\": " << jval(f_lfs_h2) << ", \"n_11a_avg\": " << jval(n_11a_sum / F)
       << ", \"one_way_extra\": " << one_way_tot << ",\n"
       << "    \"tau_lfs_cont\": " << jval(tau_lfs_cont) << ", \"tau_lfs_corr\": " << jval(tau_lfs_corr)
       << ", \"mean_exit_life\": " << jval(mean_life_cnt ? mean_life_sum / mean_life_cnt : -1.0) << ",\n"
       << "    \"f_lfs_ll_short\": " << jval(P_lfs_ll_sw) << "\n  },\n";
    jf << "  \"excitations\": {\n"
       << "    \"n_total\": " << Nex << ", \"c_a_per1000\": " << jval(c_a_per1000)
       << ", \"c_a_rate\": " << jval(c_a_rate) << ",\n"
       << "    \"R_lfs_ex_ll_short\": " << jval(R_lfs_ex_ll)
       << ", \"R_lfs_ex_inst_short\": " << jval(R_lfs_ex_inst) << "\n  },\n";

    // Short-window Lang spatial profile P_ex(d)/P_rand(d)
    double sum_ex_d = std::accumulate(hist_ex_d.begin(), hist_ex_d.end(), 0.0);
    double sum_rn_d = std::accumulate(hist_rand_d.begin(), hist_rand_d.end(), 0.0);
    jf << "  \"lang_spatial_ratio\": [";
    for (int b = 0; b < ND_BINS; ++b) {
        double r = (hist_rand_d[b] > 0 && sum_ex_d > 0) ? (hist_ex_d[b] / sum_ex_d) / (hist_rand_d[b] / sum_rn_d) : 0.0;
        jf << jval(r) << (b + 1 < ND_BINS ? "," : "");
    }
    jf << "],\n";

    // g_ex(dr, dt) matrix
    jf << "  \"g_ex_Tmax\": " << jval(T_EX_MAX) << ",\n";
    jf << "  \"g_ex_matrix\": [";
    for (int ir = 0; ir < NR_EX; ++ir) {
        jf << "[";
        for (int it = 0; it < NT_EX; ++it) {
            double obs = gex_obs[ir * NT_EX + it], nul = gex_null[ir * NT_EX + it];
            double ratio = (nul > 0.5) ? obs / nul : -1.0;
            jf << jval(ratio) << (it + 1 < NT_EX ? "," : "");
        }
        jf << "]" << (ir + 1 < NR_EX ? "," : "");
    }
    jf << "],\n";

    // Symmetric short-range excitation-LFS turnover coupling Lambda_rate(d) + controls
    jf << "  \"hazard_df\": " << jval(df_haz * dt_samp) << ", \"p_diss_base\": " << jval(p_diss_base)
       << ", \"p_form_base\": " << jval(p_form_base) << ",\n";
    auto write_lam = [&](const std::string& nm, const std::vector<double>& hd,
                         const std::vector<double>& ht, double pb, bool rate_mode) {
        double br = (pb > 0 && pb < 0.9999) ? -std::log(1.0 - pb) : -1.0;
        jf << "  \"" << nm << "\": [";
        for (int b = 0; b < NH_BINS; ++b) {
            double p = (ht[b] > 10) ? hd[b] / ht[b] : -1.0;
            double v = -1.0;
            if (p > 0) {
                if (!rate_mode && pb > 0) v = p / pb;
                else if (rate_mode && p < 0.9999 && br > 0) v = -std::log(1.0 - p) / br;
            }
            jf << jval(v) << (b + 1 < NH_BINS ? "," : "");
        }
        jf << "],\n";
    };
    write_lam("Lambda_erode", haz_post_d, haz_post_t, p_diss_base, false);
    write_lam("Lambda_rate_erode", haz_post_d, haz_post_t, p_diss_base, true);
    write_lam("Lambda_rate_pre", haz_pre_d, haz_pre_t, p_diss_base, true);
    write_lam("Lambda_rate_form", haz_form_d, haz_form_t, p_form_base, true);
    write_lam("Lambda_rate_nLFS", haz_nlfs_d, haz_nlfs_t, p_diss_base, true);

    // Pooled EXACT zero-free-parameter identity closure (both time-ordered & active-zone/quiescent-zone)
    jf << "  \"pooled_identity\": {\n";
    double pf_P = (pool_lfs0 > 0) ? (double)pool_P / pool_lfs0 : 0.0;
    double pf_Dex = (pool_lfs0 > 0) ? (double)pool_Dex / pool_lfs0 : 0.0;
    double pf_Dsp = (pool_lfs0 > 0) ? (double)pool_Dsp / pool_lfs0 : 0.0;
    double pf_aDex = (pool_lfs0 > 0) ? (double)pool_aft_Dex / pool_lfs0 : 0.0;
    double pf_sDex = (pool_lfs0 > 0) ? (double)pool_shuf_Dex / pool_lfs0 : 0.0;
    double pf_act = (pool_lfs0 > 0) ? (double)pool_act_D / pool_lfs0 : 0.0;
    double pf_qui = (pool_lfs0 > 0) ? (double)pool_qui_D / pool_lfs0 : 0.0;
    double spill_fr = (pool_diss_tot > 0) ? (double)pool_diss_spill / pool_diss_tot : 0.0;
    jf << "    \"f_P\": " << jval(pf_P) << ", \"f_Dex\": " << jval(pf_Dex)
       << ", \"f_Dsp\": " << jval(pf_Dsp) << ", \"aft_f_Dex\": " << jval(pf_aDex)
       << ", \"shuf_f_Dex\": " << jval(pf_sDex) << ", \"f_Dact\": " << jval(pf_act)
       << ", \"f_Dqui\": " << jval(pf_qui) << ", \"spill_frac\": " << jval(spill_fr)
       << ", \"n_int_diss\": " << pool_int_tot << ",\n";
    const char* pcn[3] = {"top5", "fix", "str"};
    for (int c = 0; c < 3; ++c) {
        double fc = (pool_N > 0) ? (double)pool_crr[c] / pool_N : 0.0;
        double Rtot = (pool_lfs0 > 0 && fc > 0) ? ((double)pool_lfs0_crr[c] / pool_lfs0) / fc : 0.0;
        double RP = (pool_P > 0 && fc > 0) ? ((double)pool_P_c[c] / pool_P) / fc : 0.0;
        double RDex = (pool_Dex > 0 && fc > 0) ? ((double)pool_Dex_c[c] / pool_Dex) / fc : 0.0;
        double RDsp = (pool_Dsp > 0 && fc > 0) ? ((double)pool_Dsp_c[c] / pool_Dsp) / fc : 0.0;
        double aRDex = (pool_aft_Dex > 0 && fc > 0) ? ((double)pool_aft_Dex_c[c] / pool_aft_Dex) / fc : 0.0;
        double aRDsp = (pool_aft_Dsp > 0 && fc > 0) ? ((double)pool_aft_Dsp_c[c] / pool_aft_Dsp) / fc : 0.0;
        double sRDex = (pool_shuf_Dex > 0 && fc > 0) ? ((double)pool_shuf_Dex_c[c] / pool_shuf_Dex) / fc : 0.0;
        double sRDsp = (pool_shuf_Dsp > 0 && fc > 0) ? ((double)pool_shuf_Dsp_c[c] / pool_shuf_Dsp) / fc : 0.0;
        double Ract = (pool_act_D > 0 && fc > 0) ? ((double)pool_act_Dc[c] / pool_act_D) / fc : 0.0;
        double Rqui = (pool_qui_D > 0 && fc > 0) ? ((double)pool_qui_Dc[c] / pool_qui_D) / fc : 0.0;
        double iRbef = (pool_int_bef > 0 && fc > 0) ? ((double)pool_int_bef_c[c] / pool_int_bef) / fc : -1.0;
        double iRaft = (pool_int_aft > 0 && fc > 0) ? ((double)pool_int_aft_c[c] / pool_int_aft) / fc : -1.0;
        double closure = pf_P * RP + pf_Dex * RDex + pf_Dsp * RDsp;
        double closure_act = pf_P * RP + pf_act * Ract + pf_qui * Rqui;
        jf << "    \"" << pcn[c] << "\": {\"R_tot\": " << jval(Rtot) << ", \"closure\": " << jval(closure)
           << ", \"closure_act\": " << jval(closure_act)
           << ", \"R_P\": " << jval(RP) << ", \"R_Dex\": " << jval(RDex) << ", \"R_Dsp\": " << jval(RDsp)
           << ", \"R_Dact\": " << jval(Ract) << ", \"R_Dqui\": " << jval(Rqui)
           << ", \"int_R_bef\": " << jval(iRbef) << ", \"int_R_aft\": " << jval(iRaft)
           << ", \"aft_R_Dex\": " << jval(aRDex) << ", \"aft_R_Dsp\": " << jval(aRDsp)
           << ", \"shuf_R_Dex\": " << jval(sRDex) << ", \"shuf_R_Dsp\": " << jval(sRDsp) << "}"
           << (c < 2 ? ",\n" : "\n");
    }
    jf << "  },\n";

    // NEW Point 2 JSON: Apples-to-apples active/quiescent split for non-LFS vs LFS (in-window & pre-window)
    auto write_zone = [&](const std::string& nm, const ZoneCounters& z, long long totN, const long long totCrr[3], bool comma) {
        double fa = (z.n_tot > 0) ? (double)z.n_act / z.n_tot : 0.0;
        double fq = (z.n_tot > 0) ? (double)z.n_qui / z.n_tot : 0.0;
        jf << "    \"" << nm << "\": {\"n_tot\": " << z.n_tot << ", \"f_act\": " << jval(fa) << ", \"f_qui\": " << jval(fq);
        for (int c = 0; c < 3; ++c) {
            double fc = (totN > 0) ? (double)totCrr[c] / totN : 0.0;
            double Rt = (z.n_tot > 0 && fc > 0) ? ((double)z.c_tot[c] / z.n_tot) / fc : -1.0;
            double Ra = (z.n_act > 0 && fc > 0) ? ((double)z.c_act[c] / z.n_act) / fc : -1.0;
            double Rq = (z.n_qui > 0 && fc > 0) ? ((double)z.c_qui[c] / z.n_qui) / fc : -1.0;
            double cl = (Ra >= 0 ? fa * Ra : 0.0) + (Rq >= 0 ? fq * Rq : 0.0);
            jf << ", \"" << pcn[c] << "\": {\"R_tot\": " << jval(Rt) << ", \"R_act\": " << jval(Ra)
               << ", \"R_qui\": " << jval(Rq) << ", \"closure\": " << jval(cl) << "}";
        }
        jf << "}" << (comma ? ",\n" : "\n");
    };
    jf << "  \"zone_controls_inwin\": {\n";
    write_zone("all_ef0",  z_in_all_ef0,  pool_N, pool_crr, true);
    write_zone("nlfs_ef0", z_in_nlfs_ef0, pool_N, pool_crr, true);
    write_zone("lfs_ef0",  z_in_lfs_ef0,  pool_N, pool_crr, true);
    write_zone("dlfs_ef0", z_in_dlfs_ef0, pool_N, pool_crr, true);
    write_zone("plfs_ef0", z_in_plfs_ef0, pool_N, pool_crr, true);
    write_zone("all_fs",   z_in_all_fs,   pool_N, pool_crr, true);
    write_zone("nlfs_fs",  z_in_nlfs_fs,  pool_N, pool_crr, true);
    write_zone("lfs_fs",   z_in_lfs_fs,   pool_N, pool_crr, true);
    write_zone("dlfs_fs",  z_in_dlfs_fs,  pool_N, pool_crr, true);
    write_zone("plfs_fs",  z_in_plfs_fs,  pool_N, pool_crr, false);
    jf << "  },\n";

    // NEW Point 2 JSON: Strictly PRE-WINDOW motif persistence & prospective decomposition
    jf << "  \"prewindow_lfs\": {\n";
    jf << "    \"n_windows\": " << n_pre_lfs_wins << ", \"n_windows_gap\": " << n_pre_gap_wins << ",\n";
    double pre_fP = (pre_pool_lfs0 > 0) ? (double)pre_pool_P / pre_pool_lfs0 : 0.0;
    double pre_fTa = (pre_pool_lfs0 > 0) ? (double)pre_pool_Tact / pre_pool_lfs0 : 0.0;
    double pre_fTq = (pre_pool_lfs0 > 0) ? (double)pre_pool_Tqui / pre_pool_lfs0 : 0.0;
    double pre_P_stay = (pre_pool_P > 0) ? (double)pre_pool_P_stays_P / pre_pool_P : -1.0;
    jf << "    \"f_P_pre\": " << jval(pre_fP) << ", \"f_Tact_pre\": " << jval(pre_fTa)
       << ", \"f_Tqui_pre\": " << jval(pre_fTq) << ", \"pre_P_stays_P_frac\": " << jval(pre_P_stay) << ",\n";
    jf << "    \"f_occ_pre\": [";
    for (int oi = 0; oi < 6; ++oi) {
        double fo = (pre_pool_N > 0) ? (double)pre_pool_occ_n[oi] / pre_pool_N : 0.0;
        jf << jval(fo) << (oi < 5 ? "," : "");
    }
    jf << "],\n";
    jf << "    \"f_llshort_pre\": " << jval(pre_pool_N > 0 ? (double)pre_pool_llshort_n / pre_pool_N : 0.0)
       << ", \"f_llshort_in0_pre\": " << jval(pre_pool_N > 0 ? (double)pre_pool_llshort_in0_n / pre_pool_N : 0.0) << ",\n";
    for (int c = 0; c < 3; ++c) {
        double fc = (pre_pool_N > 0) ? (double)pre_pool_crr[c] / pre_pool_N : 0.0;
        double Rtot = (pre_pool_lfs0 > 0 && fc > 0) ? ((double)pre_pool_lfs0_c[c] / pre_pool_lfs0) / fc : -1.0;
        double RP = (pre_pool_P > 0 && fc > 0) ? ((double)pre_pool_P_c[c] / pre_pool_P) / fc : -1.0;
        double RTa = (pre_pool_Tact > 0 && fc > 0) ? ((double)pre_pool_Tact_c[c] / pre_pool_Tact) / fc : -1.0;
        double RTq = (pre_pool_Tqui > 0 && fc > 0) ? ((double)pre_pool_Tqui_c[c] / pre_pool_Tqui) / fc : -1.0;
        double cl = (RP >= 0 ? pre_fP * RP : 0.0) + (RTa >= 0 ? pre_fTa * RTa : 0.0) + (RTq >= 0 ? pre_fTq * RTq : 0.0);
        double RPstay = (pre_pool_P_stays_P > 0 && fc > 0) ? ((double)pre_pool_P_stays_c[c] / pre_pool_P_stays_P) / fc : -1.0;
        double RPdiss = (pre_pool_P_diss > 0 && fc > 0) ? ((double)pre_pool_P_diss_c[c] / pre_pool_P_diss) / fc : -1.0;
        double Rll = (pre_pool_llshort_n > 0 && fc > 0) ? ((double)pre_pool_llshort_c[c] / pre_pool_llshort_n) / fc : -1.0;
        double Rll0 = (pre_pool_llshort_in0_n > 0 && fc > 0) ? ((double)pre_pool_llshort_in0_c[c] / pre_pool_llshort_in0_n) / fc : -1.0;
        jf << "    \"" << pcn[c] << "\": {\"R_tot\": " << jval(Rtot) << ", \"closure\": " << jval(cl)
           << ", \"R_P_pre\": " << jval(RP) << ", \"R_Tact_pre\": " << jval(RTa) << ", \"R_Tqui_pre\": " << jval(RTq)
           << ", \"R_P_pre_stays\": " << jval(RPstay) << ", \"R_P_pre_diss\": " << jval(RPdiss)
           << ", \"R_llshort_pre\": " << jval(Rll) << ", \"R_llshort_in0_pre\": " << jval(Rll0)
           << ", \"R_occ_pre\": [";
        for (int oi = 0; oi < 6; ++oi) {
            double Ro = (pre_pool_occ_n[oi] > 0 && fc > 0) ? ((double)pre_pool_occ_c[oi][c] / pre_pool_occ_n[oi]) / fc : -1.0;
            jf << jval(Ro) << (oi < 5 ? "," : "");
        }
        jf << "]},\n";
    }
    write_zone("zone_nlfs", z_pre_nlfs, pre_pool_N, pre_pool_crr, true);
    write_zone("zone_lfs",  z_pre_lfs,  pre_pool_N, pre_pool_crr, true);
    write_zone("zone_Plfs", z_pre_Plfs, pre_pool_N, pre_pool_crr, true);
    write_zone("zone_Tlfs", z_pre_Tlfs, pre_pool_N, pre_pool_crr, true);
    write_zone("zone_gap_nlfs", z_pregap_nlfs, pregap_pool_N, pregap_pool_crr, true);
    write_zone("zone_gap_lfs",  z_pregap_lfs,  pregap_pool_N, pregap_pool_crr, false);
    jf << "  },\n";

    // NEW Point 1B JSON: Strictly PRIOR excitations -> LATER CRRs
    const char* pnames[4] = {"adj", "gapa", "gapp", "short"};
    jf << "  \"prior_ex_to_crr\": {\n";
    for (int p = 0; p < 4; ++p) {
        jf << "    \"" << pnames[p] << "\": {\n";
        jf << "      \"n_windows\": " << prior_nwins[p] << ",\n";
        for (int c = 0; c < 3; ++c) {
            double fc = (prior_pool_N[p] > 0) ? (double)prior_pool_crr[p][c] / prior_pool_N[p] : 0.0;
            double pF = (prior_pool_crr[p][c] > 0) ? (double)prior_pool_ex_c[p][c] / prior_pool_crr[p][c] : -1.0;
            double pRex = (prior_pool_ex[p] > 0 && fc > 0) ? ((double)prior_pool_ex_c[p][c] / prior_pool_ex[p]) / fc : -1.0;
            double pRav = (prior_pool_av[p] > 0 && fc > 0) ? ((double)prior_pool_av_c[p][c] / prior_pool_av[p]) / fc : -1.0;
            double pRiso = (prior_pool_iso[p] > 0 && fc > 0) ? ((double)prior_pool_iso_c[p][c] / prior_pool_iso[p]) / fc : -1.0;
            double pRnb13 = (prior_pool_nb13[p] > 0 && fc > 0) ? ((double)prior_pool_nb13_c[p][c] / prior_pool_nb13[p]) / fc : -1.0;
            double pRnb13e = (prior_pool_nb13_ef0[p] > 0 && fc > 0) ? ((double)prior_pool_nb13_ef0_c[p][c] / prior_pool_nb13_ef0[p]) / fc : -1.0;
            double pRnb20 = (prior_pool_nb20[p] > 0 && fc > 0) ? ((double)prior_pool_nb20_c[p][c] / prior_pool_nb20[p]) / fc : -1.0;
            double pRnb13av = (prior_pool_nb13_av[p] > 0 && fc > 0) ? ((double)prior_pool_nb13_av_c[p][c] / prior_pool_nb13_av[p]) / fc : -1.0;
            double pRnb13iso = (prior_pool_nb13_iso[p] > 0 && fc > 0) ? ((double)prior_pool_nb13_iso_c[p][c] / prior_pool_nb13_iso[p]) / fc : -1.0;
            double pRex_mob = (prior_pool_ex[p] > 0 && fc > 0) ? (prior_pool_ex_mob[p][c] / prior_pool_ex[p]) / fc : -1.0;
            double pRex_fine = (prior_pool_ex[p] > 0 && fc > 0) ? (prior_pool_ex_fine[p][c] / prior_pool_ex[p]) / fc : -1.0;
            double pRex_sp = (prior_pool_ex[p] > 0 && fc > 0) ? (prior_pool_ex_sp[p][c] / prior_pool_ex[p]) / fc : -1.0;
            double pRex_box = (prior_pool_ex[p] > 0 && fc > 0 && prior_pool_ex_box[p][c] > 0) ? (prior_pool_ex_box[p][c] / prior_pool_ex[p]) / fc : -1.0;
            double pRex_sp_box = (prior_pool_ex[p] > 0 && fc > 0 && prior_pool_ex_sp_box[p][c] > 0) ? (prior_pool_ex_sp_box[p][c] / prior_pool_ex[p]) / fc : -1.0;
            double pRav_mob = (prior_pool_av[p] > 0 && fc > 0) ? (prior_pool_av_mob[p][c] / prior_pool_av[p]) / fc : -1.0;
            double pRav_sp = (prior_pool_av[p] > 0 && fc > 0) ? (prior_pool_av_sp[p][c] / prior_pool_av[p]) / fc : -1.0;
            double pRiso_mob = (prior_pool_iso[p] > 0 && fc > 0) ? (prior_pool_iso_mob[p][c] / prior_pool_iso[p]) / fc : -1.0;
            double pRiso_sp = (prior_pool_iso[p] > 0 && fc > 0) ? (prior_pool_iso_sp[p][c] / prior_pool_iso[p]) / fc : -1.0;
            double pRnb13_mob = (prior_pool_nb13_mob_n[p][c] > 0 && fc > 0) ? (prior_pool_nb13_mob_c[p][c] / prior_pool_nb13_mob_n[p][c]) / fc : -1.0;
            double pRnb20_mob = (prior_pool_nb20_mob_n[p][c] > 0 && fc > 0) ? (prior_pool_nb20_mob_c[p][c] / prior_pool_nb20_mob_n[p][c]) / fc : -1.0;
            double pRexA = (prior_pool_exA[p] > 0 && fc > 0) ? (prior_pool_exA_c[p][c] / prior_pool_exA[p]) / fc : -1.0;
            double pRexA_sp = (prior_pool_exA[p] > 0 && fc > 0) ? (prior_pool_exA_sp[p][c] / prior_pool_exA[p]) / fc : -1.0;
            double pRexB = (prior_pool_exB[p] > 0 && fc > 0) ? (prior_pool_exB_c[p][c] / prior_pool_exB[p]) / fc : -1.0;
            double pRexB_sp = (prior_pool_exB[p] > 0 && fc > 0) ? (prior_pool_exB_sp[p][c] / prior_pool_exB[p]) / fc : -1.0;
            double pRin = (prior_pool_in_ex[p] > 0 && fc > 0) ? (prior_pool_in_c[p][c] / prior_pool_in_ex[p]) / fc : -1.0;
            double pRin_m22 = (prior_pool_in_ex[p] > 0 && fc > 0) ? (prior_pool_in_mob22[p][c] / prior_pool_in_ex[p]) / fc : -1.0;
            double pRin_sp = (prior_pool_in_ex[p] > 0 && fc > 0) ? (prior_pool_in_sp[p][c] / prior_pool_in_ex[p]) / fc : -1.0;
            double fB_crr_v = (prior_pool_crr[p][c] > 0) ? prior_fB_crr[p][c] / prior_pool_crr[p][c] : -1.0;
            double fB_ex_v = (prior_pool_ex[p] > 0) ? prior_fB_ex[p] / prior_pool_ex[p] : -1.0;
            double fB_m22_v = (prior_pool_ex[p] > 0) ? prior_fB_mob22[p] / prior_pool_ex[p] : -1.0;
            double fB_av_v = (prior_pool_av[p] > 0) ? prior_fB_av[p] / prior_pool_av[p] : -1.0;
            double fB_iso_v = (prior_pool_iso[p] > 0) ? prior_fB_iso[p] / prior_pool_iso[p] : -1.0;
            auto m_F = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].F_crr_has_ex[c] : -1.0; });
            auto m_Rex = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].R_crr_ex[c] : -1.0; });
            auto m_Rex_mob = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].R_crr_ex_mob[c] : -1.0; });
            auto m_Rex_mobe = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].R_crr_ex_mob_exact[c] : -1.0; });
            auto m_Rex_fine = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].R_crr_ex_fine_mob[c] : -1.0; });
            auto m_Rex_sp = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].R_crr_ex_sp_mob[c] : -1.0; });
            auto m_Rex_box = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].R_crr_ex_box_mob[c] : -1.0; });
            auto m_Rex_sp_box = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].R_crr_ex_sp_box_mob[c] : -1.0; });
            auto m_Rav = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].R_crr_av[c] : -1.0; });
            auto m_Rav_mob = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].R_crr_av_mob[c] : -1.0; });
            auto m_Rav_sp = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].R_crr_av_sp_mob[c] : -1.0; });
            auto m_Riso = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].R_crr_iso[c] : -1.0; });
            auto m_Riso_mob = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].R_crr_iso_mob[c] : -1.0; });
            auto m_Riso_sp = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].R_crr_iso_sp_mob[c] : -1.0; });
            auto m_exj = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].ex_jacc[c] : -1.0; });
            auto m_exrj = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].ex_rand_jacc[c] : -1.0; });
            auto m_exmj = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].ex_mob_jacc[c] : -1.0; });
            auto m_exspj = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].ex_sp_mob_jacc[c] : -1.0; });
            auto m_avj = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].av_jacc[c] : -1.0; });
            auto m_avrj = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].av_rand_jacc[c] : -1.0; });
            auto m_avmj = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].av_mob_jacc[c] : -1.0; });
            auto m_avspj = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].av_sp_mob_jacc[c] : -1.0; });
            auto m_avmcj = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].av_mob_cl_jacc[c] : -1.0; });
            auto m_nb13 = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].R_nb13[c] : -1.0; });
            auto m_nb13m = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].R_nb13_mob[c] : -1.0; });
            auto m_nb20 = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].R_nb20[c] : -1.0; });
            auto m_nb20m = mean_se([&](const WinMetrics& w){ return w.prior[p].valid ? w.prior[p].R_nb20_mob[c] : -1.0; });
            jf << "      \"" << pcn[c] << "\": {"
               << "\"pool_F\": " << jval(pF) << ", \"pool_R_ex\": " << jval(pRex)
               << ", \"pool_R_ex_mobnull\": " << jval(pRex_mob)
               << ", \"pool_R_ex_fine_mobnull\": " << jval(pRex_fine)
               << ", \"pool_R_ex_sp_mobnull\": " << jval(pRex_sp)
               << ", \"pool_R_ex_box_mobnull\": " << jval(pRex_box)
               << ", \"pool_R_ex_sp_box_mobnull\": " << jval(pRex_sp_box)
               << ", \"pool_R_av\": " << jval(pRav) << ", \"pool_R_av_mobnull\": " << jval(pRav_mob) << ", \"pool_R_av_sp_mobnull\": " << jval(pRav_sp)
               << ", \"pool_R_iso\": " << jval(pRiso) << ", \"pool_R_iso_mobnull\": " << jval(pRiso_mob) << ", \"pool_R_iso_sp_mobnull\": " << jval(pRiso_sp)
               << ", \"pool_R_nb13\": " << jval(pRnb13) << ", \"pool_R_nb13_mobnull\": " << jval(pRnb13_mob)
               << ", \"pool_R_nb13_ef0\": " << jval(pRnb13e)
               << ", \"pool_R_nb20\": " << jval(pRnb20) << ", \"pool_R_nb20_mobnull\": " << jval(pRnb20_mob)
               << ", \"pool_R_nb13_av\": " << jval(pRnb13av) << ", \"pool_R_nb13_iso\": " << jval(pRnb13iso)
               << ", \"pool_R_ex_A\": " << jval(pRexA) << ", \"pool_R_ex_A_sp_mobnull\": " << jval(pRexA_sp)
               << ", \"pool_R_ex_B\": " << jval(pRexB) << ", \"pool_R_ex_B_sp_mobnull\": " << jval(pRexB_sp)
               << ", \"pool_R_in_ex\": " << jval(pRin) << ", \"pool_R_in_mob22\": " << jval(pRin_m22) << ", \"pool_R_in_sp\": " << jval(pRin_sp)
               << ", \"fB_crr\": " << jval(fB_crr_v) << ", \"fB_ex\": " << jval(fB_ex_v) << ", \"fB_mob22\": " << jval(fB_m22_v)
               << ", \"fB_av\": " << jval(fB_av_v) << ", \"fB_iso\": " << jval(fB_iso_v)
               << ", \"F_crr_has_ex\": [" << jval(m_F.first) << "," << jval(m_F.second) << "]"
               << ", \"R_ex\": [" << jval(m_Rex.first) << "," << jval(m_Rex.second) << "]"
               << ", \"R_ex_mobnull\": [" << jval(m_Rex_mob.first) << "," << jval(m_Rex_mob.second) << "]"
               << ", \"R_ex_mobnull_exact\": [" << jval(m_Rex_mobe.first) << "," << jval(m_Rex_mobe.second) << "]"
               << ", \"R_ex_fine_mobnull\": [" << jval(m_Rex_fine.first) << "," << jval(m_Rex_fine.second) << "]"
               << ", \"R_ex_sp_mobnull\": [" << jval(m_Rex_sp.first) << "," << jval(m_Rex_sp.second) << "]"
               << ", \"R_ex_box_mobnull\": [" << jval(m_Rex_box.first) << "," << jval(m_Rex_box.second) << "]"
               << ", \"R_ex_sp_box_mobnull\": [" << jval(m_Rex_sp_box.first) << "," << jval(m_Rex_sp_box.second) << "]"
               << ", \"R_av\": [" << jval(m_Rav.first) << "," << jval(m_Rav.second) << "]"
               << ", \"R_av_mobnull\": [" << jval(m_Rav_mob.first) << "," << jval(m_Rav_mob.second) << "]"
               << ", \"R_av_sp_mobnull\": [" << jval(m_Rav_sp.first) << "," << jval(m_Rav_sp.second) << "]"
               << ", \"R_iso\": [" << jval(m_Riso.first) << "," << jval(m_Riso.second) << "]"
               << ", \"R_iso_mobnull\": [" << jval(m_Riso_mob.first) << "," << jval(m_Riso_mob.second) << "]"
               << ", \"R_iso_sp_mobnull\": [" << jval(m_Riso_sp.first) << "," << jval(m_Riso_sp.second) << "]"
               << ", \"ex_jacc\": [" << jval(m_exj.first) << "," << jval(m_exj.second) << "]"
               << ", \"ex_rand_jacc\": [" << jval(m_exrj.first) << "," << jval(m_exrj.second) << "]"
               << ", \"ex_mob_jacc\": [" << jval(m_exmj.first) << "," << jval(m_exmj.second) << "]"
               << ", \"ex_sp_mob_jacc\": [" << jval(m_exspj.first) << "," << jval(m_exspj.second) << "]"
               << ", \"av_jacc\": [" << jval(m_avj.first) << "," << jval(m_avj.second) << "]"
               << ", \"av_rand_jacc\": [" << jval(m_avrj.first) << "," << jval(m_avrj.second) << "]"
               << ", \"av_mob_jacc\": [" << jval(m_avmj.first) << "," << jval(m_avmj.second) << "]"
               << ", \"av_sp_mob_jacc\": [" << jval(m_avspj.first) << "," << jval(m_avspj.second) << "]"
               << ", \"av_mob_cl_jacc\": [" << jval(m_avmcj.first) << "," << jval(m_avmcj.second) << "]"
               << ", \"R_nb13\": [" << jval(m_nb13.first) << "," << jval(m_nb13.second) << "]"
               << ", \"R_nb13_mobnull\": [" << jval(m_nb13m.first) << "," << jval(m_nb13m.second) << "]"
               << ", \"R_nb20\": [" << jval(m_nb20.first) << "," << jval(m_nb20.second) << "]"
               << ", \"R_nb20_mobnull\": [" << jval(m_nb20m.first) << "," << jval(m_nb20m.second) << "]"
               << ", \"g_r_obs\": [";
            for (int b = 0; b < NR_PRIOR; ++b) {
                double r = (prior_gr_tot[p][b] > 10 && fc > 0) ? (prior_gr_obs[p][c][b] / prior_gr_tot[p][b]) / fc : -1.0;
                jf << jval(r) << (b + 1 < NR_PRIOR ? "," : "");
            }
            jf << "], \"g_r_mob\": [";
            for (int b = 0; b < NR_PRIOR; ++b) {
                double r = (prior_gr_mob_tot[p][b] > 10 && fc > 0) ? (prior_gr_mob[p][c][b] / prior_gr_mob_tot[p][b]) / fc : -1.0;
                jf << jval(r) << (b + 1 < NR_PRIOR ? "," : "");
            }
            jf << "]}" << (c < 2 ? ",\n" : "\n");
        }
        jf << "    }" << (p < 3 ? ",\n" : "\n");
    }
    jf << "  },\n";

    // Time-resolved spatial invasion ratios
    auto write_inv = [&](const std::string& nm, const std::vector<double>& h) {
        double sh = std::accumulate(h.begin(), h.end(), 0.0);
        double sr = std::accumulate(inv_rand.begin(), inv_rand.end(), 0.0);
        jf << "  \"" << nm << "\": [";
        for (int b = 0; b < ND_BINS; ++b) {
            double r = (inv_rand[b] > 0 && sh > 0) ? (h[b] / sh) / (inv_rand[b] / sr) : 0.0;
            jf << jval(r) << (b + 1 < ND_BINS ? "," : "");
        }
        jf << "],\n";
    };
    write_inv("inv_ex_early", inv_ex_early);
    write_inv("inv_ex_mid", inv_ex_mid);
    write_inv("inv_ex_late", inv_ex_late);
    write_inv("inv_crr_top5", inv_crr_top5);
    write_inv("inv_crr_fix", inv_crr_fix);

    // Window-averaged simultaneous metrics (mean, SE)
    jf << "  \"n_windows\": " << wins.size() << ",\n";
    const char* cnames[3] = {"top5", "fix", "str"};
    for (int c = 0; c < 3; ++c) {
        std::string cn = cnames[c];
        jms("f_crr_" + cn, mean_se([&](const WinMetrics& w){ return w.f_crr[c]; }));
        jms("f_crr_has_ex_" + cn, mean_se([&](const WinMetrics& w){ return w.f_crr_has_ex[c]; }));
        jms("f_ex_in_crr_" + cn, mean_se([&](const WinMetrics& w){ return w.f_ex_in_crr[c]; }));
        jms("mean_nex_crr_" + cn, mean_se([&](const WinMetrics& w){ return w.mean_nex_crr[c]; }));
        jms("mean_nex_non_" + cn, mean_se([&](const WinMetrics& w){ return w.mean_nex_non[c]; }));
        jms("mean_dr_crr_ex_" + cn, mean_se([&](const WinMetrics& w){ return w.mean_dr_crr_ex[c]; }));
        jms("mean_dr_crr_noex_" + cn, mean_se([&](const WinMetrics& w){ return w.mean_dr_crr_noex[c]; }));
        jms("av_jaccard_" + cn, mean_se([&](const WinMetrics& w){ return w.av_jaccard[c]; }));
        jms("av_null_jacc_" + cn, mean_se([&](const WinMetrics& w){ return w.av_null_jacc[c]; }));
        jms("av_mob_null_jacc_" + cn, mean_se([&](const WinMetrics& w){ return w.av_mob_null_jacc[c]; }));
        jms("av_mob_cl_null_jacc_" + cn, mean_se([&](const WinMetrics& w){ return w.av_mob_cl_null_jacc[c]; }));
        jms("ex_jaccard_" + cn, mean_se([&](const WinMetrics& w){ return w.ex_jaccard[c]; }));
        jms("ex_rand_jacc_" + cn, mean_se([&](const WinMetrics& w){ return w.ex_rand_jacc[c]; }));
        jms("ex_mob_null_jacc_" + cn, mean_se([&](const WinMetrics& w){ return w.ex_mob_null_jacc[c]; }));
        jms("ex_mob_null_F_crr_" + cn, mean_se([&](const WinMetrics& w){ return w.ex_mob_null_F_crr[c]; }));
        jms("p_crr_given_mob_ex_" + cn, mean_se([&](const WinMetrics& w){ return w.p_crr_given_mob_ex[c]; }));
        jms("p_crr_given_mob_noex_" + cn, mean_se([&](const WinMetrics& w){ return w.p_crr_given_mob_noex[c]; }));
        jms("av_prec_" + cn, mean_se([&](const WinMetrics& w){ return w.av_prec[c]; }));
        jms("av_rec_" + cn, mean_se([&](const WinMetrics& w){ return w.av_rec[c]; }));
        const char* lnames[4] = {"inst", "llshort", "full80", "full100"};
        for (int l = 0; l < 4; ++l) {
            jms("R_crr_" + cn + "_lfs_" + lnames[l], mean_se([&](const WinMetrics& w){ return w.R_crr_lfs[c][l]; }));
        }
        jms("decomp_R_P_" + cn, mean_se([&](const WinMetrics& w){ return w.R_P[c]; }));
        jms("decomp_R_Dex_" + cn, mean_se([&](const WinMetrics& w){ return w.R_Dex[c]; }));
        jms("decomp_R_Dsp_" + cn, mean_se([&](const WinMetrics& w){ return w.R_Dsp[c]; }));
        jms("shuf_R_Dex_" + cn, mean_se([&](const WinMetrics& w){ return w.shuf_R_Dex[c]; }));
        jms("shuf_R_Dsp_" + cn, mean_se([&](const WinMetrics& w){ return w.shuf_R_Dsp[c]; }));
        for (int oi = 0; oi < 6; ++oi) {
            jms("R_crr_" + cn + "_occ_" + std::to_string(oi * 20), mean_se([&, oi](const WinMetrics& w){ return w.R_crr_occ[c][oi]; }));
        }
        for (int oi = 0; oi < 6; ++oi) {
            jms("pre_R_crr_" + cn + "_occ_" + std::to_string(oi * 20), mean_se([&, oi](const WinMetrics& w){ return w.pre_lfs_valid ? w.pre_R_crr_occ[c][oi] : -1.0; }));
        }
        jms("pre_R_crr_" + cn + "_llshort", mean_se([&](const WinMetrics& w){ return w.pre_lfs_valid ? w.pre_R_crr_llshort[c] : -1.0; }));
        jms("ll_decomp_R_P_" + cn, mean_se([&](const WinMetrics& w){ return w.ll_R_P[c]; }));
        jms("ll_decomp_R_Dex_" + cn, mean_se([&](const WinMetrics& w){ return w.ll_R_Dex[c]; }));
        jms("ll_decomp_R_Dsp_" + cn, mean_se([&](const WinMetrics& w){ return w.ll_R_Dsp[c]; }));
    }
    for (int oi = 0; oi < 6; ++oi) {
        jms("f_lfs_occ_" + std::to_string(oi * 20), mean_se([oi](const WinMetrics& w){ return w.f_lfs_occ[oi]; }));
    }
    jms("shuf_f_Dex", mean_se([](const WinMetrics& w){ return w.shuf_f_Dex; }));
    jms("decomp_f_P", mean_se([](const WinMetrics& w){ return w.f_P; }));
    jms("decomp_f_Dex", mean_se([](const WinMetrics& w){ return w.f_Dex; }));
    jms("decomp_f_Dsp", mean_se([](const WinMetrics& w){ return w.f_Dsp; }));
    jms("ll_decomp_f_P", mean_se([](const WinMetrics& w){ return w.ll_f_P; }));
    jms("ll_decomp_f_Dex", mean_se([](const WinMetrics& w){ return w.ll_f_Dex; }));
    jms("ll_decomp_f_Dsp", mean_se([](const WinMetrics& w){ return w.ll_f_Dsp; }));
    jms("R_ex_lfs_inst_W", mean_se([](const WinMetrics& w){ return w.R_ex_lfs_inst; }));
    jms("R_ex_lfs_ll_W", mean_se([](const WinMetrics& w){ return w.R_ex_lfs_ll; }));
    jms("R_ex_lfs_full_W", mean_se([](const WinMetrics& w){ return w.R_ex_lfs_full; }));
    jms("crr_dr_thresh_top5", mean_se([](const WinMetrics& w){ return w.crr_dr_thresh_top5; }), false);
    jf << "}\n";
    jf.close();

    // Concise stdout summary
    auto p_jacc = mean_se([](const WinMetrics& w){ return w.av_jaccard[0]; });
    auto p_jnull = mean_se([](const WinMetrics& w){ return w.av_null_jacc[0]; });
    auto p_has = mean_se([](const WinMetrics& w){ return w.f_crr_has_ex[0]; });
    auto p_rcrr = mean_se([](const WinMetrics& w){ return w.R_crr_lfs[0][0]; });
    auto p_rcrr_f = mean_se([](const WinMetrics& w){ return w.R_crr_lfs[0][2]; });
    std::printf("ANALYZED %s: tau_a=%.1f (h1=%.1f h2=%.1f) t*=%.1f tau_W=%.1f f_LFS=%.3f (h1=%.3f h2=%.3f) "
                "tau_LFS=%.1f Nex=%d R_EX_LL=%.3f R_CRR_inst=%.3f R_CRR_full80=%.3f "
                "F_CRR<-EX=%.3f Jacc=%.3f(null=%.3f)\n",
                traj_path.c_str(), tau_alpha, tau_alpha_h1, tau_alpha_h2, t_star, tau_W,
                f_lfs_inst, f_lfs_h1, f_lfs_h2, tau_lfs_cont, Nex, R_lfs_ex_ll,
                p_rcrr.first, p_rcrr_f.first, p_has.first, p_jacc.first, p_jnull.first);
    return 0;
}
