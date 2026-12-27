// Fast exact 2D periodic Voronoi model with Lees-Edwards boundary conditions,
// maintained periodic Delaunay triangulation (Lawson flips with exact integer shifts),
// exact analytic gradients, exact virial shear stress, and FIRE energy minimization.
//
// Energy: E = sum_{i=0}^{N-1} [ kappa_A * (A_i - 1)^2 + (P_i - p0)^2 ]
// Box: L = sqrt(N) so mean cell area = 1.
// Basis vectors: a1 = (L, 0), a2 = (gmod * L, L), gmod in [-0.5, 0.5].

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

struct Vec2 {
    double x = 0.0, y = 0.0;
    Vec2 operator+(const Vec2& o) const { return {x + o.x, y + o.y}; }
    Vec2 operator-(const Vec2& o) const { return {x - o.x, y - o.y}; }
    Vec2 operator*(double s) const { return {x * s, y * s}; }
    double dot(const Vec2& o) const { return x * o.x + y * o.y; }
    double cross(const Vec2& o) const { return x * o.y - y * o.x; }
    double norm2() const { return x * x + y * y; }
    double norm() const { return std::sqrt(x * x + y * y); }
};

struct Tri {
    int v[3];
    int sx[3];
    int sy[3];
    int nb[3]; // neighbor across edge opposite v[k], i.e. edge (v[(k+1)%3], v[(k+2)%3])
    int nc[3]; // opposite corner index in neighbor nb[k]
};

static inline double orient2d(const Vec2& a, const Vec2& b, const Vec2& c) {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

// Long-double incircle test: > 0 means d is strictly inside circumcircle(a, b, c) for CCW (a,b,c)
static inline long double incircle_ld(const Vec2& a, const Vec2& b, const Vec2& c, const Vec2& d) {
    long double adx = (long double)a.x - (long double)d.x;
    long double ady = (long double)a.y - (long double)d.y;
    long double bdx = (long double)b.x - (long double)d.x;
    long double bdy = (long double)b.y - (long double)d.y;
    long double cdx = (long double)c.x - (long double)d.x;
    long double cdy = (long double)c.y - (long double)d.y;
    long double ab = adx * bdy - bdx * ady;
    long double bc = bdx * cdy - cdx * bdy;
    long double ca = cdx * ady - adx * cdy;
    long double al = adx * adx + ady * ady;
    long double bl = bdx * bdx + bdy * bdy;
    long double cl = cdx * cdx + cdy * cdy;
    return al * bc + bl * ca + cl * ab;
}

static inline double incircle_fast(const Vec2& a, const Vec2& b, const Vec2& c, const Vec2& d, double tol_rel) {
    double adx = a.x - d.x, ady = a.y - d.y;
    double bdx = b.x - d.x, bdy = b.y - d.y;
    double cdx = c.x - d.x, cdy = c.y - d.y;
    double ab = adx * bdy - bdx * ady;
    double bc = bdx * cdy - cdx * bdy;
    double ca = cdx * ady - adx * cdy;
    double al = adx * adx + ady * ady;
    double bl = bdx * bdx + bdy * bdy;
    double cl = cdx * cdx + cdy * cdy;
    double ic = al * bc + bl * ca + cl * ab;
    double mag = al * std::abs(bc) + bl * std::abs(ca) + cl * std::abs(ab);
    if (std::abs(ic) > 1e-10 * mag) {
        double scale = std::max(1.0, al + bl + cl);
        return (ic > tol_rel * scale * scale) ? 1.0 : -1.0;
    }
    long double icl = incircle_ld(a, b, c, d);
    double scale = std::max(1.0, al + bl + cl);
    return (icl > (long double)tol_rel * (long double)scale * (long double)scale) ? 1.0 : -1.0;
}
struct BWPoint {
    double x, y;
    int orig, sx, sy;
};
struct BWTri {
    int p[3];
    bool bad;
    double cx, cy, r2;
};

struct VoronoiSystem {
    int N = 0;
    double L = 0.0;
    double gamma = 0.0;
    double gmod = 0.0;
    double p0 = 3.84;
    double kappa_A = 0.0;

    std::vector<Vec2> r;
    std::vector<Tri> tris;

    // Work arrays
    std::vector<double> area, perim;
    std::vector<Vec2> grad;
    std::vector<Vec2> cc_rel; // circumcenter relative to pos(t, 0)
    std::vector<Vec2> gv_buf;
    std::vector<int> tri_touched;
    std::vector<uint8_t> in_queue;
    std::vector<int> flip_queue;

    double last_energy = 0.0;
    double last_stress = 0.0;
    double last_born_K = 0.0;
    int last_flips = 0;
    int total_flips = 0;
    int last_edge_changes = 0;
    int max_flip_tol_warn = 0;

    void init(int n, double p0_, double kappa_A_) {
        N = n;
        L = std::sqrt((double)N);
        gamma = 0.0;
        gmod = 0.0;
        p0 = p0_;
        kappa_A = kappa_A_;
        r.assign(N, {0.0, 0.0});
        area.assign(N, 0.0);
        perim.assign(N, 0.0);
        grad.assign(N, {0.0, 0.0});
    }

    inline Vec2 pos(const Tri& t, int k) const {
        const Vec2& p = r[t.v[k]];
        return {p.x + (t.sx[k] + t.sy[k] * gmod) * L, p.y + t.sy[k] * L};
    }

    inline Vec2 shift_vec(int sx, int sy) const {
        return {(sx + sy * gmod) * L, sy * L};
    }

    void wrap_points_and_gamma() {
        double new_gmod = gamma - std::round(gamma);
        int dg = (int)std::llround(gamma - new_gmod) - (int)std::llround(gamma - gmod);
        if (dg != 0) {
            // a2_old = (gamma - round_old, 1) * L = a2_new + dg * a1
            // so s1*a1 + s2*a2_old = (s1 + dg*s2)*a1 + s2*a2_new
            for (auto& t : tris) {
                for (int k = 0; k < 3; ++k) {
                    t.sx[k] += dg * t.sy[k];
                }
            }
            gmod = new_gmod;
        } else {
            gmod = new_gmod;
        }
        std::vector<int> k1(N, 0), k2(N, 0);
        for (int i = 0; i < N; ++i) {
            int c2 = (int)std::floor(r[i].y / L);
            if (c2 != 0) {
                r[i].y -= c2 * L;
                r[i].x -= c2 * gmod * L;
                k2[i] = c2;
            }
            int c1 = (int)std::floor(r[i].x / L);
            if (c1 != 0) {
                r[i].x -= c1 * L;
                k1[i] = c1;
            }
        }
        for (auto& t : tris) {
            for (int k = 0; k < 3; ++k) {
                int vi = t.v[k];
                t.sx[k] += k1[vi];
                t.sy[k] += k2[vi];
            }
            // normalize shifts so sx[0] == 0, sy[0] == 0
            int bx = t.sx[0], by = t.sy[0];
            if (bx != 0 || by != 0) {
                for (int k = 0; k < 3; ++k) {
                    t.sx[k] -= bx;
                    t.sy[k] -= by;
                }
            }
        }
    }

    // Build exact periodic Delaunay triangulation from scratch using buffered Bowyer-Watson
    void build_periodic_delaunay() {
        gmod = gamma - std::round(gamma);
        // wrap points first
        for (int i = 0; i < N; ++i) {
            int c2 = (int)std::floor(r[i].y / L);
            r[i].y -= c2 * L;
            r[i].x -= c2 * gmod * L;
            int c1 = (int)std::floor(r[i].x / L);
            r[i].x -= c1 * L;
        }

        // Try margin; if any central triangle touches the margin boundary, expand to full 3x3
        std::vector<BWPoint> pts;
        std::vector<BWTri> bwt;
        auto make_circum = [&](int a, int b, int c, double& cx, double& cy, double& r2) -> bool {
            double ax = pts[a].x, ay = pts[a].y;
            double bx = pts[b].x - ax, by = pts[b].y - ay;
            double cx0 = pts[c].x - ax, cy0 = pts[c].y - ay;
            double d = 2.0 * (bx * cy0 - by * cx0);
            if (std::abs(d) < 1e-24) return false;
            double b2 = bx * bx + by * by;
            double c2 = cx0 * cx0 + cy0 * cy0;
            double ux = (cy0 * b2 - by * c2) / d;
            double uy = (bx * c2 - cx0 * b2) / d;
            cx = ax + ux;
            cy = ay + uy;
            r2 = ux * ux + uy * uy;
            return true;
        };

        double margin = std::min(L, std::max(4.5, 0.35 * L));
        if (N <= 100) margin = L + 1e-9; // full 3x3 for small N

        for (int attempt = 0; attempt < 3; ++attempt) {
            if (attempt == 1) margin = std::min(L + 1e-9, margin * 2.0);
            if (attempt == 2) margin = 2.0 * L + 1e-9;
            pts.clear();
            pts.reserve(N * 2);
            int srange = (margin > L) ? 2 : 1;
            // Bounding box in sheared coords: we check distance to central parallelogram via shifts
            for (int sy = -srange; sy <= srange; ++sy) {
                for (int sx = -srange; sx <= srange; ++sx) {
                    if (sx == 0 && sy == 0) {
                        for (int i = 0; i < N; ++i)
                            pts.push_back({r[i].x, r[i].y, i, 0, 0});
                        continue;
                    }
                    double shx = (sx + sy * gmod) * L;
                    double shy = sy * L;
                    for (int i = 0; i < N; ++i) {
                        double px = r[i].x + shx;
                        double py = r[i].y + shy;
                        // check if within margin of central parallelogram (fast conservative box check)
                        double minx = std::min(0.0, gmod * L) - margin;
                        double maxx = std::max(L, L + gmod * L) + margin;
                        double miny = -margin;
                        double maxy = L + margin;
                        if (px >= minx && px <= maxx && py >= miny && py <= maxy) {
                            pts.push_back({px, py, i, sx, sy});
                        }
                    }
                }
            }
            int np = (int)pts.size();
            // Super triangle
            double M = 10.0 * (L + margin + 10.0);
            pts.push_back({-3.0 * M, -M, -1, 0, 0});
            pts.push_back({+3.0 * M, -M, -1, 0, 0});
            pts.push_back({0.0, +3.0 * M, -1, 0, 0});

            bwt.clear();
            bwt.reserve(np * 3);
            {
                BWTri st;
                st.p[0] = np; st.p[1] = np + 1; st.p[2] = np + 2; st.bad = false;
                make_circum(st.p[0], st.p[1], st.p[2], st.cx, st.cy, st.r2);
                bwt.push_back(st);
            }

            // Spatial-sorted insertion is not needed if we use shuffled order + fast polygon;
            // actually for N=2500 without point-location walk, Bowyer-Watson O(np^2) would be slow!
            // Instead we use incremental triangle walk!
            // Build adjacency in bwt too!
            struct BWT {
                int p[3];
                int nb[3]; // across edge opposite p[k]: (p[(k+1)%3], p[(k+2)%3])
                double cx, cy, r2;
                bool valid;
            };
            std::vector<BWT> T;
            T.reserve(np * 3 + 16);
            T.push_back({{np, np+1, np+2}, {-1,-1,-1}, 0, 0, 0, true});
            make_circum(np, np+1, np+2, T[0].cx, T[0].cy, T[0].r2);
            int last_t = 0;

            // Random permutation of points? Actually spatial sort (Hilbert/grid) makes walk O(1) steps!
            std::vector<int> order(np);
            std::iota(order.begin(), order.end(), 0);
            double min_px = 1e30, max_px = -1e30, min_py = 1e30, max_py = -1e30;
            for (int i = 0; i < np; ++i) {
                min_px = std::min(min_px, pts[i].x);
                max_px = std::max(max_px, pts[i].x);
                min_py = std::min(min_py, pts[i].y);
                max_py = std::max(max_py, pts[i].y);
            }
            int gbins = std::max(1, (int)std::sqrt((double)np));
            double bxw = (max_px - min_px + 1e-9) / gbins;
            double byw = (max_py - min_py + 1e-9) / gbins;
            std::sort(order.begin(), order.end(), [&](int a, int b) {
                int ya = (int)((pts[a].y - min_py) / byw);
                int yb = (int)((pts[b].y - min_py) / byw);
                if (ya != yb) return ya < yb;
                int xa = (int)((pts[a].x - min_px) / bxw);
                int xb = (int)((pts[b].x - min_px) / bxw);
                return (ya & 1) ? (xa > xb) : (xa < xb);
            });

            std::vector<int> cavity;
            std::vector<uint8_t> in_cav(np * 3 + 16, 0);
            std::vector<int> stack;
            struct EdgeInfo { int a, b, nb, nc; };
            std::vector<EdgeInfo> boundary;

            auto find_tri = [&](int pi) -> int {
                Vec2 q{pts[pi].x, pts[pi].y};
                int cur = last_t;
                for (int iter = 0; iter < (int)T.size() + 100; ++iter) {
                    if (!T[cur].valid) break;
                    bool moved = false;
                    for (int k = 0; k < 3; ++k) {
                        int u = T[cur].p[(k + 1) % 3];
                        int w = T[cur].p[(k + 2) % 3];
                        Vec2 pu{pts[u].x, pts[u].y}, pw{pts[w].x, pts[w].y};
                        if (orient2d(pu, pw, q) < -1e-13 * (L * L)) {
                            int nxt = T[cur].nb[k];
                            if (nxt >= 0) {
                                cur = nxt;
                                moved = true;
                                break;
                            }
                        }
                    }
                    if (!moved) return cur;
                }
                // Fallback linear scan
                for (int ti = 0; ti < (int)T.size(); ++ti) {
                    if (!T[ti].valid) continue;
                    bool inside = true;
                    for (int k = 0; k < 3; ++k) {
                        int u = T[ti].p[(k + 1) % 3];
                        int w = T[ti].p[(k + 2) % 3];
                        if (orient2d({pts[u].x, pts[u].y}, {pts[w].x, pts[w].y}, q) < -1e-12 * (L * L)) {
                            inside = false; break;
                        }
                    }
                    if (inside) return ti;
                }
                return -1;
            };

            auto inside_circ = [&](int ti, int pi) -> bool {
                const BWT& tr = T[ti];
                Vec2 a{pts[tr.p[0]].x, pts[tr.p[0]].y};
                Vec2 b{pts[tr.p[1]].x, pts[tr.p[1]].y};
                Vec2 c{pts[tr.p[2]].x, pts[tr.p[2]].y};
                Vec2 d{pts[pi].x, pts[pi].y};
                return incircle_ld(a, b, c, d) > 0.0L;
            };

            auto get_nc = [&](int nb, int ti) -> int {
                for (int k = 0; k < 3; ++k) if (T[nb].nb[k] == ti) return k;
                return -1;
            };

            for (int pi : order) {
                int start = find_tri(pi);
                if (start < 0) {
                    std::cerr << "BW find_tri failed\n";
                    std::exit(2);
                }
                cavity.clear();
                boundary.clear();
                stack.clear();
                stack.push_back(start);
                if ((int)in_cav.size() <= (int)T.size() + 10) in_cav.resize(T.size() * 2 + 16, 0);
                in_cav[start] = 1;
                while (!stack.empty()) {
                    int ti = stack.back(); stack.pop_back();
                    cavity.push_back(ti);
                    for (int k = 0; k < 3; ++k) {
                        int nb = T[ti].nb[k];
                        if (nb >= 0 && !in_cav[nb] && inside_circ(nb, pi)) {
                            in_cav[nb] = 1;
                            stack.push_back(nb);
                        }
                    }
                }
                // Extract ordered boundary edges (CCW around cavity)
                for (int ti : cavity) {
                    for (int k = 0; k < 3; ++k) {
                        int nb = T[ti].nb[k];
                        if (nb < 0 || !in_cav[nb]) {
                            int a = T[ti].p[(k + 1) % 3];
                            int b = T[ti].p[(k + 2) % 3];
                            int nc = (nb >= 0) ? get_nc(nb, ti) : -1;
                            boundary.push_back({a, b, nb, nc});
                        }
                    }
                }
                for (int ti : cavity) {
                    T[ti].valid = false;
                    in_cav[ti] = 0;
                }
                // Order boundary into a loop: map a -> index
                int nb_e = (int)boundary.size();
                std::vector<int> loop;
                loop.reserve(nb_e);
                std::vector<uint8_t> used(nb_e, 0);
                loop.push_back(0);
                used[0] = 1;
                for (int step = 1; step < nb_e; ++step) {
                    int cur_b = boundary[loop.back()].b;
                    int nxt = -1;
                    for (int j = 0; j < nb_e; ++j) {
                        if (!used[j] && boundary[j].a == cur_b) { nxt = j; break; }
                    }
                    if (nxt < 0) {
                        std::cerr << "BW boundary loop broken\n";
                        std::exit(2);
                    }
                    loop.push_back(nxt);
                    used[nxt] = 1;
                }
                // Create new triangles in fan order, reusing cavity slots first
                std::vector<int> new_t(nb_e);
                for (int j = 0; j < nb_e; ++j) {
                    if (j < (int)cavity.size()) new_t[j] = cavity[j];
                    else { new_t[j] = (int)T.size(); T.push_back({}); }
                }
                if ((int)in_cav.size() <= (int)T.size() + 10) in_cav.resize(T.size() * 2 + 16, 0);
                for (int j = 0; j < nb_e; ++j) {
                    const EdgeInfo& ei = boundary[loop[j]];
                    int tid = new_t[j];
                    int prev_tid = new_t[(j + nb_e - 1) % nb_e];
                    int next_tid = new_t[(j + 1) % nb_e];
                    BWT& tr = T[tid];
                    tr.p[0] = pi; tr.p[1] = ei.a; tr.p[2] = ei.b;
                    tr.nb[0] = ei.nb;
                    tr.nb[1] = next_tid; // opposite a: (b, pi)
                    tr.nb[2] = prev_tid; // opposite b: (pi, a)
                    if (ei.nb >= 0) T[ei.nb].nb[ei.nc] = tid;
                    make_circum(pi, ei.a, ei.b, tr.cx, tr.cy, tr.r2);
                    tr.valid = true;
                }
                last_t = new_t[0];
            }

            // Extract canonical periodic triangles
            bool boundary_risk = false;
            using Key = std::tuple<int,int,int,int,int,int,int>;
            std::map<Key, int> key_to_idx;
            tris.clear();
            tris.reserve(2 * N);

            auto make_canonical = [&](int p0i, int p1i, int p2i, int& kout,
                                      int out_v[3], int out_sx[3], int out_sy[3]) {
                int ids[3] = {pts[p0i].orig, pts[p1i].orig, pts[p2i].orig};
                int sxs[3] = {pts[p0i].sx, pts[p1i].sx, pts[p2i].sx};
                int sys[3] = {pts[p0i].sy, pts[p1i].sy, pts[p2i].sy};
                // Choose cyclic rotation with smallest vertex id
                int rot = 0;
                if (ids[1] < ids[rot]) rot = 1;
                if (ids[2] < ids[rot]) rot = 2;
                kout = rot;
                int bx = sxs[rot], by = sys[rot];
                for (int k = 0; k < 3; ++k) {
                    int m = (rot + k) % 3;
                    out_v[k] = ids[m];
                    out_sx[k] = sxs[m] - bx;
                    out_sy[k] = sys[m] - by;
                }
            };

            // Keep only triangles with at least one vertex in (0,0) and no super-triangle vertex
            for (int ti = 0; ti < (int)T.size(); ++ti) {
                if (!T[ti].valid) continue;
                int a = T[ti].p[0], b = T[ti].p[1], c = T[ti].p[2];
                if (a >= np || b >= np || c >= np) continue;
                bool has_zero = (pts[a].sx == 0 && pts[a].sy == 0) ||
                                (pts[b].sx == 0 && pts[b].sy == 0) ||
                                (pts[c].sx == 0 && pts[c].sy == 0);
                if (!has_zero) continue;
                // Check circumcircle doesn't approach margin
                double rad = std::sqrt(T[ti].r2);
                if (attempt < 2 && rad > 0.85 * margin) {
                    boundary_risk = true; break;
                }
                int rot;
                Tri tr{};
                make_canonical(a, b, c, rot, tr.v, tr.sx, tr.sy);
                Key key{tr.v[0], tr.v[1], tr.v[2], tr.sx[1], tr.sy[1], tr.sx[2], tr.sy[2]};
                if (key_to_idx.count(key)) continue;
                int idx = (int)tris.size();
                key_to_idx[key] = idx;
                tr.nb[0] = tr.nb[1] = tr.nb[2] = -1;
                tr.nc[0] = tr.nc[1] = tr.nc[2] = -1;
                tris.push_back(tr);
            }
            if (boundary_risk || (int)tris.size() != 2 * N) {
                if (attempt == 2) {
                    std::cerr << "Periodic Delaunay build failed: got " << tris.size()
                              << " tris, expected " << 2 * N << "\n";
                    std::exit(2);
                }
                continue;
            }
            // Hook up periodic neighbor links using directed edge map (u, v, dsx, dsy) -> (tri, opp_corner)
            using EKey = std::tuple<int,int,int,int>;
            std::map<EKey, std::pair<int,int>> emap;
            bool ok = true;
            for (int ti = 0; ti < (int)tris.size(); ++ti) {
                const Tri& tr = tris[ti];
                for (int k = 0; k < 3; ++k) {
                    int k1 = (k + 1) % 3, k2 = (k + 2) % 3;
                    EKey ek{tr.v[k1], tr.v[k2], tr.sx[k2] - tr.sx[k1], tr.sy[k2] - tr.sy[k1]};
                    if (!emap.emplace(ek, std::make_pair(ti, k)).second) {
                        ok = false; break;
                    }
                }
                if (!ok) break;
            }
            if (!ok) {
                if (attempt == 2) {
                    std::cerr << "Duplicate directed edge in periodic Delaunay\n";
                    std::exit(2);
                }
                continue;
            }
            for (int ti = 0; ti < (int)tris.size(); ++ti) {
                Tri& tr = tris[ti];
                for (int k = 0; k < 3; ++k) {
                    int k1 = (k + 1) % 3, k2 = (k + 2) % 3;
                    EKey opp{tr.v[k2], tr.v[k1], tr.sx[k1] - tr.sx[k2], tr.sy[k1] - tr.sy[k2]};
                    auto it = emap.find(opp);
                    if (it == emap.end()) { ok = false; break; }
                    tr.nb[k] = it->second.first;
                    tr.nc[k] = it->second.second;
                }
                if (!ok) break;
            }
            if (ok) break;
        }
        in_queue.assign(tris.size(), 0);
        cc_rel.assign(tris.size(), {0.0, 0.0});
    }

    // Check if edge opposite corner k in triangle t violates Delaunay incircle criterion.
    // Returns true if flipped.
    bool flip_if_needed(int t, int k, double tol_rel) {
        Tri& A = tris[t];
        int t2 = A.nb[k];
        if (t2 == t) return false;
        int c = A.nc[k];
        Tri& B = tris[t2];

        int k1 = (k + 1) % 3, k2 = (k + 2) % 3;
        int c1 = (c + 1) % 3, c2 = (c + 2) % 3;

        // Shared edge is (u=A.v[k1], w=A.v[k2]) in A, (w=B.v[c1], u=B.v[c2]) in B
        int ox = A.sx[k1] - B.sx[c2];
        int oy = A.sy[k1] - B.sy[c2];

        int va = A.v[k], vb = A.v[k1], vc = A.v[k2], vd = B.v[c];
        // Disallow degenerate duplicate vertex inside a triangle
        if (va == vd || vb == vc) return false;
        // Also disallow if resulting edge (va, vd) already exists as a side of A or B in same shift
        Vec2 pa = pos(A, k);
        Vec2 pb = pos(A, k1);
        Vec2 pc = pos(A, k2);
        Vec2 pd = {r[vd].x + ((B.sx[c] + ox) + (B.sy[c] + oy) * gmod) * L,
                   r[vd].y + (B.sy[c] + oy) * L};

        if (incircle_fast(pa, pb, pc, pd, tol_rel) <= 0.0) return false;

        // Also ensure both new triangles (va, vb, vd) and (va, vd, vc) are strictly CCW
        if (orient2d(pa, pb, pd) <= 0.0 || orient2d(pa, pd, pc) <= 0.0) return false;

        // Perform flip!
        // Save neighbors:
        // In A: across (vc, va) is nb[k1] (opp vb); across (va, vb) is nb[k2] (opp vc)
        // In B: across (u=vb, vd) is B.nb[c1] (opp w=vc); across (vd, w=vc) is B.nb[c2] (opp u=vb)
        int n_ca = A.nb[k1], nc_ca = A.nc[k1];
        int n_ab = A.nb[k2], nc_ab = A.nc[k2];
        int n_bd = B.nb[c1], nc_bd = B.nc[c1];
        int n_dc = B.nb[c2], nc_dc = B.nc[c2];

        // Avoid flipping if n_ca == t2 or n_ab == t2 (would create self-loop on t/t2)
        if (n_ca == t2 || n_ab == t2 || n_bd == t || n_dc == t) return false;

        int sa_x = A.sx[k], sa_y = A.sy[k];
        int sb_x = A.sx[k1], sb_y = A.sy[k1];
        int sc_x = A.sx[k2], sc_y = A.sy[k2];
        int sd_x = B.sx[c] + ox, sd_y = B.sy[c] + oy;

        // New triangle t (in A slot): (va, vb, vd) normalized to va shift = (0,0)
        // edges:
        //   opp 0 (va): (vb, vd) -> neighbor n_bd
        //   opp 1 (vb): (vd, va) -> neighbor t2, corner 2 (opp vc)
        //   opp 2 (vd): (va, vb) -> neighbor n_ab
        A.v[0] = va; A.sx[0] = 0;            A.sy[0] = 0;
        A.v[1] = vb; A.sx[1] = sb_x - sa_x;  A.sy[1] = sb_y - sa_y;
        A.v[2] = vd; A.sx[2] = sd_x - sa_x;  A.sy[2] = sd_y - sa_y;
        A.nb[0] = n_bd; A.nc[0] = nc_bd;
        A.nb[1] = t2;   A.nc[1] = 2;
        A.nb[2] = n_ab; A.nc[2] = nc_ab;

        // New triangle t2 (in B slot): (va, vd, vc) normalized to va shift = (0,0)
        // edges:
        //   opp 0 (va): (vd, vc) -> neighbor n_dc
        //   opp 1 (vd): (vc, va) -> neighbor n_ca
        //   opp 2 (vc): (va, vd) -> neighbor t, corner 1 (opp vb)
        B.v[0] = va; B.sx[0] = 0;            B.sy[0] = 0;
        B.v[1] = vd; B.sx[1] = sd_x - sa_x;  B.sy[1] = sd_y - sa_y;
        B.v[2] = vc; B.sx[2] = sc_x - sa_x;  B.sy[2] = sc_y - sa_y;
        B.nb[0] = n_dc; B.nc[0] = nc_dc;
        B.nb[1] = n_ca; B.nc[1] = nc_ca;
        B.nb[2] = t;    B.nc[2] = 1;

        // Fix back pointers
        tris[n_bd].nb[nc_bd] = t;  tris[n_bd].nc[nc_bd] = 0;
        tris[n_ab].nb[nc_ab] = t;  tris[n_ab].nc[nc_ab] = 2;
        tris[n_dc].nb[nc_dc] = t2; tris[n_dc].nc[nc_dc] = 0;
        tris[n_ca].nb[nc_ca] = t2; tris[n_ca].nc[nc_ca] = 1;

        return true;
    }

    int enforce_delaunay(double tol_rel = 1e-12, int max_flips = 200000) {
        // First check if any triangle inverted; if so, rebuild from scratch
        for (int ti = 0; ti < (int)tris.size(); ++ti) {
            const Tri& tr = tris[ti];
            Vec2 a = pos(tr, 0), b = pos(tr, 1), c = pos(tr, 2);
            if (orient2d(a, b, c) <= 1e-18) {
                build_periodic_delaunay();
                last_flips = 1;
                total_flips += 1;
                return 1;
            }
        }
        flip_queue.clear();
        if (in_queue.size() != tris.size()) in_queue.assign(tris.size(), 0);
        // Fast scan: only push triangles that have a violating edge
        for (int ti = 0; ti < (int)tris.size(); ++ti) {
            const Tri& A = tris[ti];
            for (int k = 0; k < 3; ++k) {
                int t2 = A.nb[k];
                if (t2 < ti) continue;
                int c = A.nc[k];
                const Tri& B = tris[t2];
                int k1 = (k + 1) % 3, c2 = (c + 2) % 3;
                int ox = A.sx[k1] - B.sx[c2];
                int oy = A.sy[k1] - B.sy[c2];
                int vd = B.v[c];
                Vec2 pa = pos(A, k), pb = pos(A, k1), pc = pos(A, (k + 2) % 3);
                Vec2 pd = {r[vd].x + ((B.sx[c] + ox) + (B.sy[c] + oy) * gmod) * L,
                           r[vd].y + (B.sy[c] + oy) * L};
                if (incircle_fast(pa, pb, pc, pd, tol_rel) > 0.0) {
                    if (!in_queue[ti]) { in_queue[ti] = 1; flip_queue.push_back(ti); }
                    if (!in_queue[t2]) { in_queue[t2] = 1; flip_queue.push_back(t2); }
                }
            }
        }

        int nflips = 0;
        size_t head = 0;
        while (head < flip_queue.size() && nflips < max_flips) {
            int ti = flip_queue[head++];
            in_queue[ti] = 0;
            bool flipped = false;
            for (int k = 0; k < 3; ++k) {
                int t2 = tris[ti].nb[k];
                if (flip_if_needed(ti, k, tol_rel)) {
                    ++nflips;
                    flipped = true;
                    // Enqueue ti, t2, and their 4 outer neighbors
                    auto push_t = [&](int x) {
                        if (!in_queue[x]) { in_queue[x] = 1; flip_queue.push_back(x); }
                    };
                    push_t(ti);
                    push_t(t2);
                    for (int m = 0; m < 3; ++m) {
                        push_t(tris[ti].nb[m]);
                        push_t(tris[t2].nb[m]);
                    }
                    break;
                }
            }
            (void)flipped;
        }
        // Clear any leftover queue flags
        while (head < flip_queue.size()) in_queue[flip_queue[head++]] = 0;
        if (nflips >= max_flips) {
            // Rebuild cleanly as safety net
            build_periodic_delaunay();
            max_flip_tol_warn++;
        }
        last_flips = nflips;
        total_flips += nflips;
        return nflips;
    }

    // Verify all periodic Delaunay invariants
    bool verify_delaunay(double tol_rel = 1e-10) const {
        if ((int)tris.size() != 2 * N) {
            std::cerr << "FAIL tri count " << tris.size() << " != " << 2 * N << "\n";
            return false;
        }
        double tot_area = 0.0;
        std::vector<int> deg(N, 0);
        for (int ti = 0; ti < (int)tris.size(); ++ti) {
            const Tri& A = tris[ti];
            Vec2 pa = pos(A, 0), pb = pos(A, 1), pc = pos(A, 2);
            double a2 = orient2d(pa, pb, pc);
            if (a2 <= 0.0) {
                std::cerr << "FAIL negative area at tri " << ti << ": " << a2 << "\n";
                return false;
            }
            tot_area += 0.5 * a2;
            for (int k = 0; k < 3; ++k) {
                deg[A.v[k]]++;
                int t2 = A.nb[k], c = A.nc[k];
                if (t2 < 0 || t2 >= (int)tris.size() || c < 0 || c >= 3) {
                    std::cerr << "FAIL bad nb/nc at tri " << ti << "\n"; return false;
                }
                const Tri& B = tris[t2];
                if (B.nb[c] != ti || B.nc[c] != k) {
                    std::cerr << "FAIL non-reciprocal link " << ti << "," << k << "\n"; return false;
                }
                int k1 = (k + 1) % 3, k2 = (k + 2) % 3;
                int c1 = (c + 1) % 3, c2 = (c + 2) % 3;
                if (A.v[k1] != B.v[c2] || A.v[k2] != B.v[c1]) {
                    std::cerr << "FAIL vertex mismatch across edge\n"; return false;
                }
                int ox = A.sx[k1] - B.sx[c2], oy = A.sy[k1] - B.sy[c2];
                if (B.sx[c1] + ox != A.sx[k2] || B.sy[c1] + oy != A.sy[k2]) {
                    std::cerr << "FAIL shift mismatch across edge\n"; return false;
                }
                Vec2 pd = {r[B.v[c]].x + ((B.sx[c] + ox) + (B.sy[c] + oy) * gmod) * L,
                           r[B.v[c]].y + (B.sy[c] + oy) * L};
                long double ic = incircle_ld(pa, pb, pc, pd);
                double scale = std::max(1.0, (pb - pa).norm2() + (pc - pa).norm2() + (pd - pa).norm2());
                if (ic > (long double)tol_rel * (long double)scale * (long double)scale) {
                    std::cerr << "FAIL incircle violation " << (double)ic << " scale2 " << scale * scale << "\n";
                    return false;
                }
            }
        }
        if (std::abs(tot_area - L * L) > 1e-8 * L * L) {
            std::cerr << "FAIL total area " << tot_area << " != " << L * L << "\n";
            return false;
        }
        for (int i = 0; i < N; ++i) {
            if (deg[i] < 3) { std::cerr << "FAIL deg[" << i << "]=" << deg[i] << "\n"; return false; }
        }
        return true;
    }

    // Compute exact energy, analytic gradient, and exact shear stress sigma = (1/V) dE/dgamma|_{aff}
    double compute_energy_grad_stress(bool need_grad = true, bool need_stress = true, bool need_born = false) {
        int NT = (int)tris.size();
        if ((int)cc_rel.size() != NT) cc_rel.resize(NT);
        std::fill(perim.begin(), perim.end(), 0.0);
        if (kappa_A > 0.0) std::fill(area.begin(), area.end(), 0.0);
        if (need_grad) std::fill(grad.begin(), grad.end(), Vec2{0.0, 0.0});

        // 1. Compute circumcenters relative to pos(t, 0)
        for (int ti = 0; ti < NT; ++ti) {
            const Tri& t = tris[ti];
            Vec2 p0v = pos(t, 0);
            Vec2 p1 = pos(t, 1) - p0v;
            Vec2 p2 = pos(t, 2) - p0v;
            double D = 2.0 * (p1.x * p2.y - p1.y * p2.x);
            double invD = 1.0 / D;
            double s1 = p1.norm2();
            double s2 = p2.norm2();
            cc_rel[ti] = {(p2.y * s1 - p1.y * s2) * invD,
                          (p1.x * s2 - p2.x * s1) * invD};
        }

        // 2. Accumulate cell perimeters (and areas if kappa_A > 0) over all undirected edges
        for (int ti = 0; ti < NT; ++ti) {
            const Tri& A = tris[ti];
            Vec2 pA0 = pos(A, 0);
            Vec2 v1 = pA0 + cc_rel[ti];
            for (int k = 0; k < 3; ++k) {
                int t2 = A.nb[k];
                if (t2 < ti) continue;
                int c = A.nc[k];
                const Tri& B = tris[t2];
                int k1 = (k + 1) % 3, k2 = (k + 2) % 3;
                int c2 = (c + 2) % 3;
                int ox = A.sx[k1] - B.sx[c2];
                int oy = A.sy[k1] - B.sy[c2];
                Vec2 sh = shift_vec(ox, oy);
                Vec2 v2 = pos(B, 0) + sh + cc_rel[t2];
                Vec2 lv = v2 - v1;
                double ell = lv.norm();
                int u = A.v[k1], w = A.v[k2];
                perim[u] += ell;
                perim[w] += ell;
                if (kappa_A > 0.0) {
                    // For cell u = A.v[k1], edge goes v2 -> v1 CCW around u
                    Vec2 pu = pos(A, k1);
                    double du_a = 0.5 * (v2 - pu).cross(v1 - pu);
                    area[u] += du_a;
                    // For cell w = A.v[k2], edge goes v1 -> v2 CCW around w
                    Vec2 pw = pos(A, k2);
                    double dw_a = 0.5 * (v1 - pw).cross(v2 - pw);
                    area[w] += dw_a;
                }
            }
        }

        // 3. Energy
        double E = 0.0;
        for (int i = 0; i < N; ++i) {
            double dp = perim[i] - p0;
            E += dp * dp;
            if (kappa_A > 0.0) {
                double da = area[i] - 1.0;
                E += kappa_A * da * da;
            }
        }
        last_energy = E;
        if (!need_grad && !need_stress && !need_born) return E;

        // 4. Accumulate dE / dv_t (circumcenter gradient) for each triangle,
        //    and stress sigma = (1/V) dE/dgamma|_{aff} = (1/V) sum_e [T_e (l_x l_y / ell) + area term]
        //    Wait: using d(pos)/dgamma|_{aff} = (y, 0), we can push dE/dv_t directly through
        //    dv_t/dr_a dotted with (y_a, 0) to get EXACT stress including kappa_A > 0!
        if ((int)gv_buf.size() != NT) gv_buf.resize(NT);
        std::fill(gv_buf.begin(), gv_buf.end(), Vec2{0.0, 0.0});
        std::vector<Vec2>& gv = gv_buf;
        double stress_sum = 0.0;
        double born_sum = 0.0;

        for (int ti = 0; ti < NT; ++ti) {
            const Tri& A = tris[ti];
            Vec2 pA0 = pos(A, 0);
            Vec2 v1 = pA0 + cc_rel[ti];
            for (int k = 0; k < 3; ++k) {
                int t2 = A.nb[k];
                if (t2 < ti) continue;
                int c = A.nc[k];
                const Tri& B = tris[t2];
                int k1 = (k + 1) % 3, k2 = (k + 2) % 3;
                int c2 = (c + 2) % 3;
                int ox = A.sx[k1] - B.sx[c2];
                int oy = A.sy[k1] - B.sy[c2];
                Vec2 sh = shift_vec(ox, oy);
                Vec2 v2 = pos(B, 0) + sh + cc_rel[t2];
                Vec2 lv = v2 - v1;
                double ell2 = lv.norm2();
                double ell = std::sqrt(ell2);

                int u = A.v[k1], w = A.v[k2];
                double Te = 2.0 * ((perim[u] - p0) + (perim[w] - p0));
                Vec2 f_v2{0.0, 0.0};
                if (ell > 1e-30) {
                    Vec2 uvec = lv * (1.0 / ell);
                    f_v2 = uvec * Te;
                }
                Vec2 f_v1 = f_v2 * (-1.0);

                if (kappa_A > 0.0) {
                    double pu_x = pos(A, k1).x, pu_y = pos(A, k1).y;
                    double pw_x = pos(A, k2).x, pw_y = pos(A, k2).y;
                    double Au_coeff = kappa_A * (area[u] - 1.0); // dE/dA_u * 0.5
                    double Aw_coeff = kappa_A * (area[w] - 1.0);
                    // d[(v1-p) x (v2-p)]/dv1 = ((v2-p).y, -(v2-p).x)
                    // d[(v1-p) x (v2-p)]/dv2 = (-(v1-p).y, (v1-p).x)
                    // Wait: for cell w, sign is flipped, so combine:
                    double v1u_x = v1.x - pu_x, v1u_y = v1.y - pu_y;
                    double v2u_x = v2.x - pu_x, v2u_y = v2.y - pu_y;
                    double v1w_x = v1.x - pw_x, v1w_y = v1.y - pw_y;
                    double v2w_x = v2.x - pw_x, v2w_y = v2.y - pw_y;
                    f_v1.x += -Au_coeff * v2u_y + Aw_coeff * v2w_y;
                    f_v1.y += Au_coeff * v2u_x - Aw_coeff * v2w_x;
                    f_v2.x += Au_coeff * v1u_y - Aw_coeff * v1w_y;
                    f_v2.y += -Au_coeff * v1u_x + Aw_coeff * v1w_x;
                    if (need_stress) {
                        stress_sum += Au_coeff * lv.y * pu_y - Aw_coeff * lv.y * pw_y;
                    }
                }
                gv[ti] = gv[ti] + f_v1;
                gv[t2] = gv[t2] + f_v2;
                if (need_stress) {
                    // Account for periodic shift offset sh = (ox + oy*gmod, oy)*L between frames of ti and t2:
                    // d(sh)/dgamma|_{aff} = (oy * L, 0) = (sh.y, 0)
                    stress_sum += f_v2.x * sh.y;
                }
                (void)born_sum;
            }
        }

        // 5. Push gv[ti] back through circumcenter Jacobian dv_t / dr_a for each triangle
        //    v = p0 + c, with p1 = r1 - r0, p2 = r2 - r0, D = 2*(p1 x p2),
        //    c = (p2y*s1 - p1y*s2, p1x*s2 - p2x*s1) / D.
        //    Differentiating D*c = (p2y*s1 - p1y*s2, p1x*s2 - p2x*s1):
        //      D * dc + c * dD = d(RHS)
        //      g . dc = (1/D) [ g . d(RHS) - (g . c) dD ]
        //    Let alpha = g . c, invD = 1/D.
        //    d(RHS_x) = 2 p2y (p1 . dp1) - 2 p1y (p2 . dp2) + s1 dp2y - s2 dp1y
        //    d(RHS_y) = 2 p1x (p2 . dp2) - 2 p2x (p1 . dp1) + s2 dp1x - s1 dp2x
        //    dD = 2 (p2y dp1x - p2x dp1y - p1y dp2x + p1x dp2y)
        //    Collecting coefficients of dp1 and dp2:
        //      g1 = invD * [ 2(gx p2y - gy p2x) p1 + (-2 alpha p2y + gy s2,  2 alpha p2x - gx s2) ]
        //      g2 = invD * [ 2(gy p1x - gx p1y) p2 + ( 2 alpha p1y - gy s1, -2 alpha p1x + gx s1) ]
        //      g0 = g - g1 - g2
        for (int ti = 0; ti < NT; ++ti) {
            const Tri& t = tris[ti];
            Vec2 g = gv[ti];
            Vec2 p0v = pos(t, 0);
            Vec2 p1v = pos(t, 1);
            Vec2 p2v = pos(t, 2);
            Vec2 p1 = p1v - p0v;
            Vec2 p2 = p2v - p0v;
            Vec2 c = cc_rel[ti];
            double D = 2.0 * (p1.x * p2.y - p1.y * p2.x);
            double invD = 1.0 / D;
            double s1 = p1.norm2(), s2 = p2.norm2();
            double alpha = g.dot(c);

            double c1 = 2.0 * (g.x * p2.y - g.y * p2.x);
            double c2 = 2.0 * (g.y * p1.x - g.x * p1.y);
            Vec2 g1 = {(c1 * p1.x - 2.0 * alpha * p2.y + g.y * s2) * invD,
                       (c1 * p1.y + 2.0 * alpha * p2.x - g.x * s2) * invD};
            Vec2 g2 = {(c2 * p2.x + 2.0 * alpha * p1.y - g.y * s1) * invD,
                       (c2 * p2.y - 2.0 * alpha * p1.x + g.x * s1) * invD};
            Vec2 g0 = g - g1 - g2;

            if (need_grad) {
                grad[t.v[0]] = grad[t.v[0]] + g0;
                grad[t.v[1]] = grad[t.v[1]] + g1;
                grad[t.v[2]] = grad[t.v[2]] + g2;
            }
            if (need_stress) {
                // Affine derivative: d(p_a)/dgamma = (p_a.y, 0)
                stress_sum += g0.x * p0v.y + g1.x * p1v.y + g2.x * p2v.y;
            }
        }

        if (need_stress) {
            last_stress = stress_sum / (L * L);
        }
        return E;
    }

    // Apply affine simple shear increment dgamma
    void apply_affine_shear(double dgamma) {
        gamma += dgamma;
        for (int i = 0; i < N; ++i) {
            r[i].x += dgamma * r[i].y;
        }
        wrap_points_and_gamma();
        enforce_delaunay();
    }

    // Improved FIRE minimization (Guénolé et al. 2020, FIRE 2.0)
    struct FireResult {
        bool converged;
        int iters;
        double fmax;
        double frms;
        double energy;
        double stress;
        int flips;
    };

    FireResult minimize_fire(double ftol = 1e-13, int max_iter = 200000, bool track_flips = true) {
        double dt = 0.05;
        double dt_max = 0.25;
        double dt_min = 1e-6;
        double f_inc = 1.1;
        double f_dec = 0.5;
        double alpha_start = 0.25;
        double f_alpha = 0.99;
        int N_min = 20;

        double alpha = alpha_start;
        int n_pos = 0;
        int flips_acc = 0;
        std::vector<Vec2> vel(N, {0.0, 0.0});

        int fl0 = enforce_delaunay();
        if (track_flips) flips_acc += fl0;
        double E = compute_energy_grad_stress(true, false);

        double fmax = 0.0, frms = 0.0;
        auto calc_fnorm = [&]() {
            double mx = 0.0, s2 = 0.0;
            for (int i = 0; i < N; ++i) {
                double f2 = grad[i].norm2();
                if (f2 > mx) mx = f2;
                s2 += f2;
            }
            fmax = std::sqrt(mx);
            frms = std::sqrt(s2 / (2.0 * N));
        };
        calc_fnorm();
        if (fmax < ftol) {
            E = compute_energy_grad_stress(true, true);
            return {true, 0, fmax, frms, E, last_stress, flips_acc};
        }

        // Save best positions for occasional backtracking if Delaunay flips cause instability
        for (int iter = 1; iter <= max_iter; ++iter) {
            // Semi-implicit Euler (FIRE 2.0)
            double P = 0.0;
            double vnorm2 = 0.0, fnorm2 = 0.0;
            for (int i = 0; i < N; ++i) {
                double fx = -grad[i].x, fy = -grad[i].y;
                vel[i].x += 0.5 * dt * fx;
                vel[i].y += 0.5 * dt * fy;
                P += vel[i].x * fx + vel[i].y * fy;
                vnorm2 += vel[i].norm2();
                fnorm2 += fx * fx + fy * fy;
            }
            if (P > 0.0) {
                n_pos++;
                if (n_pos > N_min) {
                    dt = std::min(dt * f_inc, dt_max);
                    alpha *= f_alpha;
                }
            } else {
                // Reverse half-step / stop
                for (int i = 0; i < N; ++i) {
                    r[i].x -= 0.5 * dt * vel[i].x;
                    r[i].y -= 0.5 * dt * vel[i].y;
                    vel[i].x = 0.0;
                    vel[i].y = 0.0;
                }
                n_pos = 0;
                dt = std::max(dt * f_dec, dt_min);
                alpha = alpha_start;
                int fl = enforce_delaunay();
                if (track_flips) flips_acc += fl;
                E = compute_energy_grad_stress(true, false);
                calc_fnorm();
                if (fmax < ftol) {
                    E = compute_energy_grad_stress(true, true);
                    return {true, iter, fmax, frms, E, last_stress, flips_acc};
                }
                continue;
            }

            double c1 = 1.0 - alpha;
            double c2 = (fnorm2 > 0.0) ? (alpha * std::sqrt(vnorm2 / fnorm2)) : 0.0;
            for (int i = 0; i < N; ++i) {
                double fx = -grad[i].x, fy = -grad[i].y;
                vel[i].x = c1 * vel[i].x + c2 * fx;
                vel[i].y = c1 * vel[i].y + c2 * fy;
                // Cap step size for safety in Voronoi (prevent skipping over neighbors)
                double dx = dt * vel[i].x, dy = dt * vel[i].y;
                double d2 = dx * dx + dy * dy;
                if (d2 > 0.01) {
                    double s = 0.1 / std::sqrt(d2);
                    dx *= s; dy *= s;
                }
                r[i].x += dx;
                r[i].y += dy;
            }

            // Periodic wrap (only needed occasionally, or every step is super cheap)
            if ((iter & 7) == 0) wrap_points_and_gamma();
            int fl = enforce_delaunay();
            if (track_flips) flips_acc += fl;
            // Small damping reset if a Delaunay flip occurred during high precision
            if (fl > 0 && fmax < 1e-4) {
                // Keep velocity gentle across cusp
                for (int i = 0; i < N; ++i) { vel[i].x *= 0.2; vel[i].y *= 0.2; }
                n_pos = 0;
            }
            E = compute_energy_grad_stress(true, false);
            for (int i = 0; i < N; ++i) {
                vel[i].x += 0.5 * dt * (-grad[i].x);
                vel[i].y += 0.5 * dt * (-grad[i].y);
            }
            calc_fnorm();
            if (fmax < ftol) {
                wrap_points_and_gamma();
                enforce_delaunay();
                E = compute_energy_grad_stress(true, true);
                calc_fnorm();
                if (fmax < ftol) {
                    return {true, iter, fmax, frms, E, last_stress, flips_acc};
                }
            }
            // Extra check: if energy is essentially zero in floppy regime, stop
            if (kappa_A == 0.0 && E < 1e-28 && fmax < std::max(ftol, 1e-13)) {
                wrap_points_and_gamma();
                enforce_delaunay();
                E = compute_energy_grad_stress(true, true);
                return {true, iter, fmax, frms, E, last_stress, flips_acc};
            }
        }
        wrap_points_and_gamma();
        enforce_delaunay();
        E = compute_energy_grad_stress(true, true);
        calc_fnorm();
        return {false, max_iter, fmax, frms, E, last_stress, flips_acc};
    }

    // Snapshot / restore state for bisection & finite-difference modulus
    struct State {
        double gamma, gmod;
        std::vector<Vec2> r;
        std::vector<Tri> tris;
    };
    State save_state() const { return {gamma, gmod, r, tris}; }
    void load_state(const State& s) {
        gamma = s.gamma; gmod = s.gmod; r = s.r; tris = s.tris;
    }

    // Random Poisson initialization
    void init_poisson(uint64_t seed) {
        std::mt19937_64 rng(seed);
        std::uniform_real_distribution<double> u(0.0, L);
        for (int i = 0; i < N; ++i) {
            r[i] = {u(rng), u(rng)};
        }
        gamma = 0.0; gmod = 0.0;
        build_periodic_delaunay();
    }

    // Jittered triangular/square grid initialization (more hyperuniform / ordered control)
    void init_hyperuniform(uint64_t seed, double jitter = 0.25) {
        std::mt19937_64 rng(seed);
        std::uniform_real_distribution<double> u(-jitter, jitter);
        int m = (int)std::round(std::sqrt((double)N));
        double sp = L / m;
        int idx = 0;
        for (int iy = 0; iy < m; ++iy) {
            for (int ix = 0; ix < m; ++ix) {
                double x = (ix + 0.5 * (iy & 1) + u(rng)) * sp;
                double y = (iy + 0.5 + u(rng)) * sp;
                x -= std::floor(x / L) * L;
                y -= std::floor(y / L) * L;
                if (idx < N) r[idx++] = {x, y};
            }
        }
        gamma = 0.0; gmod = 0.0;
        build_periodic_delaunay();
    }

    // Mean observed cell shape index q = <p_i / sqrt(a_i)>
    double compute_q() {
        double e_save = last_energy;
        double ksave = kappa_A;
        kappa_A = 1.0; // trick to fill area array
        compute_energy_grad_stress(false, false);
        kappa_A = ksave;
        last_energy = e_save;
        double qs = 0.0;
        for (int i = 0; i < N; ++i) {
            qs += perim[i] / std::sqrt(std::max(1e-30, area[i]));
        }
        return qs / N;
    }

    double compute_psi(double p_tol = 1e-11) const {
        int cnt = 0;
        for (int i = 0; i < N; ++i) if (perim[i] - p0 > p_tol) ++cnt;
        return (double)cnt / N;
    }

    // Min Voronoi edge length (excluding 0-length cocircular)
    double min_edge_length() const {
        double mn = 1e30;
        int NT = (int)tris.size();
        for (int ti = 0; ti < NT; ++ti) {
            const Tri& A = tris[ti];
            Vec2 v1 = pos(A, 0) + cc_rel[ti];
            for (int k = 0; k < 3; ++k) {
                int t2 = A.nb[k];
                if (t2 < ti) continue;
                int c = A.nc[k];
                const Tri& B = tris[t2];
                int k1 = (k + 1) % 3, c2 = (c + 2) % 3;
                Vec2 sh = shift_vec(A.sx[k1] - B.sx[c2], A.sy[k1] - B.sy[c2]);
                Vec2 v2 = pos(B, 0) + sh + cc_rel[t2];
                mn = std::min(mn, (v2 - v1).norm());
            }
        }
        return mn;
    }

    // Compute exact differential modulus K = dsigma/dgamma and non-affinity deltaGamma
    // via a small forward shear probe dg_probe from a saved relaxed state (does not mutate state)
    void probe_modulus_and_nonaffinity(double dg_probe, double ftol, int max_iter,
                                       double& K_out, double& dGamma_out, double& sig1_out,
                                       int& probe_flips_out, bool& probe_conv_out) {
        State s0 = save_state();
        double sig0 = last_stress;
        std::vector<Vec2> r0 = r;
        // Also remember shifts relative to initial frame: track displacement including affine + wrap
        // Easier: apply affine shear to a copy, compute displacement from r0 + affine using minimum image!
        apply_affine_shear(dg_probe);
        auto res = minimize_fire(ftol, max_iter, true);
        sig1_out = res.stress;
        K_out = (sig1_out - sig0) / dg_probe;
        probe_flips_out = res.flips;
        probe_conv_out = res.converged;

        // Compute non-affine displacement delta_r - delta_r^aff using periodic minimum image in sheared box
        double sum_na2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double dx = r[i].x - (r0[i].x + dg_probe * r0[i].y);
            double dy = r[i].y - r0[i].y;
            double c2 = std::round(dy / L);
            dy -= c2 * L;
            dx -= c2 * gmod * L;
            double c1 = std::round(dx / L);
            dx -= c1 * L;
            sum_na2 += dx * dx + dy * dy;
        }
        // Remove center-of-mass non-affine drift
        double mx = 0.0, my = 0.0;
        for (int i = 0; i < N; ++i) {
            double dx = r[i].x - (r0[i].x + dg_probe * r0[i].y);
            double dy = r[i].y - r0[i].y;
            double c2 = std::round(dy / L);
            dy -= c2 * L;
            dx -= c2 * gmod * L;
            double c1 = std::round(dx / L);
            dx -= c1 * L;
            mx += dx; my += dy;
        }
        mx /= N; my /= N;
        sum_na2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double dx = r[i].x - (r0[i].x + dg_probe * r0[i].y);
            double dy = r[i].y - r0[i].y;
            double c2 = std::round(dy / L);
            dy -= c2 * L;
            dx -= c2 * gmod * L;
            double c1 = std::round(dx / L);
            dx -= c1 * L;
            dx -= mx; dy -= my;
            sum_na2 += dx * dx + dy * dy;
        }
        dGamma_out = sum_na2 / (N * dg_probe * dg_probe);
        load_state(s0);
        // restore last_stress
        compute_energy_grad_stress(false, true);
    }
};

// Self-test: verify Delaunay invariants, analytic gradient vs FD, analytic stress vs FD, and timing
static int run_selftest() {
    std::cout << "=== Running Voronoi Self-Test ===\n";
    for (double ka : {0.0, 0.05}) {
        VoronoiSystem sys;
        sys.init(100, 3.84, ka);
        sys.init_poisson(12345);
        sys.gamma = 0.17; sys.gmod = 0.17;
        for (int i = 0; i < sys.N; ++i) sys.r[i].x += 0.17 * sys.r[i].y;
        sys.build_periodic_delaunay();
        bool ok = sys.verify_delaunay();
        std::cout << "kappa_A=" << ka << " Delaunay ok=" << ok << " tris=" << sys.tris.size() << "\n";
        if (!ok) return 1;

        sys.compute_energy_grad_stress(true, true);
        double max_gerr = 0.0, max_rel = 0.0;
        double eps = 1e-6;
        auto s0 = sys.save_state();
        for (int i = 0; i < 20; ++i) {
            for (int d = 0; d < 2; ++d) {
                double ga = (d == 0) ? sys.grad[i].x : sys.grad[i].y;
                if (d == 0) sys.r[i].x += eps; else sys.r[i].y += eps;
                double ep = sys.compute_energy_grad_stress(false, false);
                sys.load_state(s0);
                if (d == 0) sys.r[i].x -= eps; else sys.r[i].y -= eps;
                double em = sys.compute_energy_grad_stress(false, false);
                sys.load_state(s0);
                double gfd = (ep - em) / (2.0 * eps);
                double err = std::abs(ga - gfd);
                max_gerr = std::max(max_gerr, err);
                max_rel = std::max(max_rel, err / std::max(1.0, std::abs(ga)));
            }
        }
        // Check affine stress sigma = (1/V) dE/dgamma
        double sig_a = sys.last_stress;
        double eg = 1e-6;
        sys.gamma += eg; sys.gmod += eg;
        for (int i = 0; i < sys.N; ++i) sys.r[i].x += eg * sys.r[i].y;
        double ep = sys.compute_energy_grad_stress(false, false);
        sys.load_state(s0);
        sys.gamma -= eg; sys.gmod -= eg;
        for (int i = 0; i < sys.N; ++i) sys.r[i].x -= eg * sys.r[i].y;
        double em = sys.compute_energy_grad_stress(false, false);
        sys.load_state(s0);
        double sig_fd = (ep - em) / (2.0 * eg * sys.L * sys.L);
        double serr = std::abs(sig_a - sig_fd);
        std::cout << "  grad max_abs_err=" << max_gerr << " max_rel_err=" << max_rel
                  << " | stress_a=" << sig_a << " stress_fd=" << sig_fd << " err=" << serr << "\n";
        if (max_rel > 1e-7 || serr > 1e-7) return 1;
        if (ka > 0.0) {
            double asum = 0.0, amin = 1e30;
            for (int i = 0; i < sys.N; ++i) { asum += sys.area[i]; amin = std::min(amin, sys.area[i]); }
            std::cout << "  area_sum=" << asum << " expected=" << sys.L * sys.L << " min_area=" << amin << "\n";
            if (std::abs(asum - sys.L * sys.L) > 1e-8 || amin <= 0.0) return 1;
        }
    }

    // Test large strain wrap (gamma crossing 0.5 -> 1.3)
    {
        VoronoiSystem sys;
        sys.init(64, 3.84, 0.0);
        sys.init_poisson(42);
        for (int step = 0; step < 65; ++step) {
            sys.apply_affine_shear(0.02);
        }
        bool ok = sys.verify_delaunay();
        std::cout << "Large shear gamma=" << sys.gamma << " gmod=" << sys.gmod
                  << " Delaunay ok=" << ok << "\n";
        if (!ok) return 1;
        // Also print dE/dg vs stress check at N=64, p0=3.70 (rigid)
        VoronoiSystem sr;
        sr.init(64, 3.70, 0.0);
        sr.init_poisson(777);
        sr.minimize_fire(1e-13, 50000);
        double e1 = sr.last_energy / 64.0, s1 = sr.last_stress;
        sr.apply_affine_shear(1e-5);
        sr.minimize_fire(1e-13, 50000);
        double e2 = sr.last_energy / 64.0, s2 = sr.last_stress;
        double dEdg = (e2 - e1) / 1e-5, savg = 0.5 * (s1 + s2);
        std::cout << "Relaxed thermo check d(E/N)/dg=" << dEdg << " sig_avg=" << savg
                  << " rel_err=" << std::abs(dEdg - savg) / std::max(1e-12, std::abs(savg)) << "\n";
        if (std::abs(dEdg - savg) / std::max(1e-12, std::abs(savg)) > 1e-4) return 1;
    }

    // Benchmark N=400, 1024, 1600
    for (int n : {400, 1024, 1600}) {
        auto t0 = std::chrono::steady_clock::now();
        VoronoiSystem sys;
        sys.init(n, 3.84, 0.0);
        sys.init_poisson(999 + n);
        auto t1 = std::chrono::steady_clock::now();
        auto res = sys.minimize_fire(1e-13, 20000);
        auto t2 = std::chrono::steady_clock::now();
        double dt_build = std::chrono::duration<double, std::milli>(t1 - t0).count();
        double dt_min = std::chrono::duration<double, std::milli>(t2 - t1).count();
        std::cout << "N=" << n << " build=" << dt_build << "ms min=" << dt_min
                  << "ms iters=" << res.iters << " conv=" << res.converged
                  << " E/N=" << res.energy / n << " fmax=" << res.fmax
                  << " flips=" << res.flips << " ok=" << sys.verify_delaunay() << "\n";
    }
    std::cout << "=== Self-Test PASSED ===\n";
    return 0;
}

// Run a single sample: relax at gamma=0, coarse scan to bracket gamma_c, bisect to pinpoint gamma_c,
// then scan logarithmic delta_gamma grid above gamma_c!
// Output CSV lines:
//   SAMPLE,N,p0,kappa_A,init,seed,gamma_c,Kc,E0_per_N,q0,flips_to_gc,bisect_conv
//   CURVE,N,p0,kappa_A,init,seed,dgamma,gamma,sigma,K,dGamma,E_per_N,q,flips_step,flips_probe,conv,probe_conv
int main(int argc, char** argv) {
    if (argc >= 2 && std::string(argv[1]) == "selftest") {
        return run_selftest();
    }

    // Defaults
    int N = 400;
    double p0 = 3.84;
    double kappa_A = 0.0;
    std::string init_type = "poisson";
    int n_seeds = 1;
    uint64_t seed_start = 1;
    double dgamma_coarse = 2e-3;
    double gamma_max = 0.6;
    double ftol = 1e-13;
    double sig_thresh = 1e-9;
    double dg_probe = 1e-5;
    int bisect_steps = 28;
    int max_iter = 200000;
    double dgamma_post = 2e-3; // step size for post-critical linear scan, or 0 for log grid
    double dgamma_max = 0.1601; // max delta_gamma on post-critical log grid
    int strict_step = 0;       // 1: keep post-critical step <= dgamma_post (0.004 above 0.15) with 1e-9 intermediate tol
    std::string mode = "fss";  // "fss" (bisect + log grid) or "scan" (uniform scan like Huang et al.)
    std::string out_path = "";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next_d = [&]() { return std::stod(argv[++i]); };
        auto next_i = [&]() { return std::stoi(argv[++i]); };
        if (a == "--N") N = next_i();
        else if (a == "--p0") p0 = next_d();
        else if (a == "--kappaA") kappa_A = next_d();
        else if (a == "--init") init_type = argv[++i];
        else if (a == "--nseeds") n_seeds = next_i();
        else if (a == "--seed0") seed_start = std::stoull(argv[++i]);
        else if (a == "--dg") dgamma_coarse = next_d();
        else if (a == "--gmax") gamma_max = next_d();
        else if (a == "--ftol") ftol = next_d();
        else if (a == "--thresh") sig_thresh = next_d();
        else if (a == "--probe") dg_probe = next_d();
        else if (a == "--bisect") bisect_steps = next_i();
        else if (a == "--maxiter") max_iter = next_i();
        else if (a == "--dgpost") dgamma_post = next_d();
        else if (a == "--dgmax") dgamma_max = next_d();
        else if (a == "--strictstep") strict_step = next_i();
        else if (a == "--mode") mode = argv[++i];
        else if (a == "--out") out_path = argv[++i];
    }

    FILE* fp = stdout;
    if (!out_path.empty()) {
        fp = std::fopen(out_path.c_str(), "w");
        if (!fp) { std::cerr << "Cannot open " << out_path << "\n"; return 1; }
    }

    // Logarithmic delta_gamma grid above gamma_c (2 pts per factor of 2, ~7 per decade)
    std::vector<double> dgs;
    for (double x = 1e-4; x <= dgamma_max; x *= 1.4142135623730951) {
        dgs.push_back(x);
    }

    std::fprintf(fp, "# voronoi N=%d p0=%.6f kappaA=%.3e init=%s nseeds=%d seed0=%llu dg=%.3e ftol=%.3e thresh=%.3e probe=%.3e bisect=%d mode=%s\n",
                 N, p0, kappa_A, init_type.c_str(), n_seeds, (unsigned long long)seed_start,
                 dgamma_coarse, ftol, sig_thresh, dg_probe, bisect_steps, mode.c_str());
    std::fflush(fp);

    for (int sidx = 0; sidx < n_seeds; ++sidx) {
        uint64_t seed = seed_start + (uint64_t)sidx;
        VoronoiSystem sys;
        sys.init(N, p0, kappa_A);
        if (init_type == "poisson") sys.init_poisson(seed * 1000003ULL + (uint64_t)N * 7919ULL);
        else if (init_type == "hyper") sys.init_hyperuniform(seed * 1000003ULL + (uint64_t)N * 7919ULL, 0.28);
        else { std::cerr << "Unknown init type\n"; return 1; }

        auto t_seed0 = std::chrono::steady_clock::now();
        auto r0 = sys.minimize_fire(ftol, max_iter);
        auto t_r0 = std::chrono::steady_clock::now();
        double E0N = r0.energy / N;
        double q0 = sys.compute_q();

        if (mode == "scan") {
            // Uniform quasistatic scan (for direct Huang et al. comparison + subcritical kappa_A > 0)
            double g = 0.0;
            while (g <= gamma_max + 1e-12) {
                double K, dG, sig1; int pfl; bool pcv;
                sys.probe_modulus_and_nonaffinity(dg_probe, ftol, max_iter, K, dG, sig1, pfl, pcv);
                double q = sys.compute_q();
                std::fprintf(fp, "SCAN,%d,%.6f,%.3e,%s,%llu,%.8f,%.12e,%.12e,%.12e,%.12e,%.8f,%d,%d,%d,%d\n",
                             N, p0, kappa_A, init_type.c_str(), (unsigned long long)seed,
                             sys.gamma, sys.last_stress, K, dG, sys.last_energy / N, q,
                             r0.flips, pfl, (int)r0.converged, (int)pcv);
                std::fflush(fp);
                sys.apply_affine_shear(dgamma_coarse);
                r0 = sys.minimize_fire(ftol, max_iter);
                g += dgamma_coarse;
            }
            continue;
        }

        // FSS mode: find gamma_c by coarse scan + bisection
        bool found = false;
        VoronoiSystem::State floppy_state = sys.save_state();
        double g_floppy = 0.0, g_rigid = 0.0;
        int flips_to_gc = 0;

        // Check if already rigid at gamma=0
        if (std::abs(r0.stress) > sig_thresh || r0.energy / N > 1e-16) {
            std::fprintf(fp, "SAMPLE,%d,%.6f,%.3e,%s,%llu,%.12e,%.12e,%.12e,%.8f,%d,0,ALREADY_RIGID\n",
                         N, p0, kappa_A, init_type.c_str(), (unsigned long long)seed,
                         0.0, 0.0, E0N, q0, 0);
            std::fflush(fp);
            continue;
        }

        double g_cur = 0.0;
        while (g_cur < gamma_max) {
            VoronoiSystem::State prev = sys.save_state();
            double g_prev = sys.gamma;
            sys.apply_affine_shear(dgamma_coarse);
            auto res = sys.minimize_fire(ftol, max_iter);
            flips_to_gc += res.flips;
            g_cur = sys.gamma;
            if (res.stress > sig_thresh || res.energy / N > 1e-16) {
                floppy_state = prev;
                g_floppy = g_prev;
                g_rigid = g_cur;
                found = true;
                break;
            }
        }
        if (!found) {
            std::fprintf(fp, "SAMPLE,%d,%.6f,%.3e,%s,%llu,-1,0,%.12e,%.8f,%d,0,NOT_FOUND\n",
                         N, p0, kappa_A, init_type.c_str(), (unsigned long long)seed,
                         E0N, q0, flips_to_gc);
            std::fflush(fp);
            continue;
        }

        // Bisect [g_floppy, g_rigid] (use relaxed tolerance 1e-11 for early steps, strict ftol for final steps)
        auto t_coarse = std::chrono::steady_clock::now();
        VoronoiSystem::State rigid_state = sys.save_state();
        bool bisect_ok = true;
        for (int b = 0; b < bisect_steps; ++b) {
            double g_mid = 0.5 * (g_floppy + g_rigid);
            sys.load_state(floppy_state);
            double dg = g_mid - sys.gamma;
            sys.apply_affine_shear(dg);
            double btol = (b < bisect_steps - 4) ? std::max(ftol, 1e-11) : ftol;
            auto res = sys.minimize_fire(btol, max_iter);
            if (!res.converged) bisect_ok = false;
            if (res.stress > sig_thresh || res.energy / N > 1e-16) {
                g_rigid = sys.gamma;
                rigid_state = sys.save_state();
            } else {
                g_floppy = sys.gamma;
                floppy_state = sys.save_state();
            }
        }
        auto t_bisect = std::chrono::steady_clock::now();
        // Ensure rigid_state is strictly converged at ftol
        sys.load_state(rigid_state);
        sys.minimize_fire(ftol, max_iter);
        rigid_state = sys.save_state();

        // Also check the rigid side right at g_rigid to get Kc via probe
        sys.load_state(rigid_state);
        sys.compute_energy_grad_stress(false, true);
        double sig_c = sys.last_stress;
        double E_c = sys.last_energy / N;
        double g_c = g_rigid;
        double Kc, dG_c, sig1_c; int pfl_c; bool pcv_c;
        // Probe at g_c + dg_probe
        sys.probe_modulus_and_nonaffinity(dg_probe, ftol, max_iter, Kc, dG_c, sig1_c, pfl_c, pcv_c);

        // Also compute a second probe at 5e-5 to verify K_c independence of probe step
        double Kc2, dG_c2, sig1_c2; int pfl_c2; bool pcv_c2;
        sys.probe_modulus_and_nonaffinity(std::max(5e-5, dg_probe * 5.0), ftol, max_iter, Kc2, dG_c2, sig1_c2, pfl_c2, pcv_c2);
        double psi_c = sys.compute_psi(1e-11);

        std::fprintf(fp, "SAMPLE,%d,%.6f,%.3e,%s,%llu,%.12f,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%.8f,%d,%d,%d,%d,%.6f\n",
                     N, p0, kappa_A, init_type.c_str(), (unsigned long long)seed,
                     g_c, Kc, Kc2, sig_c, E_c, dG_c, E0N, q0, flips_to_gc, (int)bisect_ok, (int)pcv_c, pfl_c, psi_c);
        std::fflush(fp);

        // Now step quasistatically from rigid_state through the log delta_gamma grid!
        // Keep step size <= dgamma_post so we follow the quasistatic branch cleanly.
        double cur_dg = 0.0;
        for (double target_dg : dgs) {
            if (target_dg <= cur_dg) continue;
            int step_flips = 0;
            bool step_conv = true;
            while (cur_dg + 1e-12 < target_dg) {
                double rem = target_dg - cur_dg;
                double step_cap = strict_step
                    ? ((target_dg <= 0.15) ? dgamma_post : std::min(0.004, std::max(dgamma_post, 0.004)))
                    : ((target_dg <= 0.02) ? dgamma_post : std::max(dgamma_post, 0.01));
                double st = (dgamma_post > 0.0) ? std::min(rem, step_cap) : rem;
                sys.apply_affine_shear(st);
                bool is_final = (cur_dg + st + 1e-12 >= target_dg);
                double inter_tol = strict_step ? 1e-9 : 1e-11;
                double stol = is_final ? ftol : std::max(ftol, inter_tol);
                auto res = sys.minimize_fire(stol, max_iter);
                step_flips += res.flips;
                if (!res.converged) step_conv = false;
                cur_dg += st;
            }
            double K, dG, sig1; int pfl; bool pcv;
            // Adaptive probe size: min(dg_probe, 0.05 * target_dg) so K is local
            double pr = std::min(dg_probe, std::max(1e-6, 0.05 * target_dg));
            sys.probe_modulus_and_nonaffinity(pr, ftol, max_iter, K, dG, sig1, pfl, pcv);
            double q = sys.compute_q();
            double psi = sys.compute_psi(1e-11);
            double min_l = sys.min_edge_length();
            std::fprintf(fp, "CURVE,%d,%.6f,%.3e,%s,%llu,%.10e,%.12f,%.12e,%.12e,%.12e,%.12e,%.8f,%.6e,%d,%d,%d,%d,%.6f\n",
                         N, p0, kappa_A, init_type.c_str(), (unsigned long long)seed,
                         target_dg, sys.gamma, sys.last_stress, K, dG, sys.last_energy / N, q, min_l,
                         step_flips, pfl, (int)step_conv, (int)pcv, psi);
        }
        std::fflush(fp);
        auto t_end = std::chrono::steady_clock::now();
        auto ms = [](auto a, auto b) { return std::chrono::duration<double>(b - a).count(); };
        std::fprintf(stderr, "seed=%llu N=%d gc=%.5f Kc=%.5f psi_c=%.3f flips=%d | t_r0=%.2fs t_coarse=%.2fs t_bisect=%.2fs t_curve=%.2fs\n",
                     (unsigned long long)seed, N, g_c, Kc, psi_c, flips_to_gc,
                     ms(t_seed0, t_r0), ms(t_r0, t_coarse), ms(t_coarse, t_bisect), ms(t_bisect, t_end));
    }

    if (fp != stdout) std::fclose(fp);
    return 0;
}
