#pragma once
#include "potentials.hpp"
#include <vector>
#include <cmath>
#include <algorithm>
#include <array>

// Exact 3D convex-polyhedron half-space clipper for Voronoi tessellation
// Computes Voronoi neighbors, face polygon counts <n3,n4,n5,n6>, f5, volume, and Steinhardt q6.

struct VorFace {
    int nbr_id;          // neighbor particle id (-1 for initial bounding box)
    Vec3 normal;         // outward unit normal
    double dist;         // distance from origin to plane: x . normal <= dist
    std::vector<Vec3> verts; // CCW ordered vertices
};

struct VorCellResult {
    int n3 = 0, n4 = 0, n5 = 0, n6 = 0, n_other = 0;
    int n_faces = 0;
    double volume = 0.0;
    double f5 = 0.0;
    double q6 = 0.0;
    bool is_bsa = false; // <0,2,8,0> bicapped square antiprism (KA canonical LFS)
    bool is_ico = false; // <0,0,12,0> full icosahedron (WAHN canonical LFS)
    bool is_kasper = false; // <0,2,8,0>, <0,0,12,0>, <0,2,8,1>, <0,2,8,2>, <0,1,10,2>, <0,3,6,0>
    std::vector<int> neighbors;
};

namespace vor_detail {

inline double polygon_area(const std::vector<Vec3>& pts, const Vec3& normal) {
    if (pts.size() < 3) return 0.0;
    Vec3 acc(0, 0, 0);
    for (size_t i = 1; i + 1 < pts.size(); ++i) {
        acc += (pts[i] - pts[0]).cross(pts[i+1] - pts[0]);
    }
    return 0.5 * std::abs(acc.dot(normal));
}

inline void order_ccw(std::vector<Vec3>& pts, const Vec3& normal) {
    if (pts.size() < 3) return;
    Vec3 c(0, 0, 0);
    for (const auto& p : pts) c += p;
    c = c * (1.0 / double(pts.size()));
    Vec3 ref = (std::abs(normal.x) < 0.9) ? Vec3(1, 0, 0) : Vec3(0, 1, 0);
    Vec3 e1 = normal.cross(ref);
    double n1 = e1.norm();
    if (n1 < 1e-12) return;
    e1 = e1 * (1.0 / n1);
    Vec3 e2 = normal.cross(e1);
    std::sort(pts.begin(), pts.end(), [&](const Vec3& a, const Vec3& b) {
        Vec3 da = a - c, db = b - c;
        return std::atan2(da.dot(e2), da.dot(e1)) < std::atan2(db.dot(e2), db.dot(e1));
    });
}

inline void clip_polyhedron(std::vector<VorFace>& faces, const Vec3& n, double d, int nbr_id) {
    const double eps = 1e-10;
    std::vector<Vec3> new_face_pts;
    std::vector<VorFace> next_faces;
    next_faces.reserve(faces.size() + 1);

    for (auto& f : faces) {
        const auto& v = f.verts;
        size_t m = v.size();
        if (m < 3) continue;
        std::vector<double> sd(m);
        bool all_in = true, all_out = true;
        for (size_t i = 0; i < m; ++i) {
            sd[i] = v[i].dot(n) - d;
            if (sd[i] > eps) all_in = false;
            if (sd[i] < -eps) all_out = false;
        }
        if (all_out) continue;
        if (all_in) {
            // Check if any vertices lie right on the plane
            for (size_t i = 0; i < m; ++i) {
                if (std::abs(sd[i]) <= eps) new_face_pts.push_back(v[i]);
            }
            next_faces.push_back(std::move(f));
            continue;
        }
        std::vector<Vec3> clipped;
        clipped.reserve(m + 1);
        for (size_t i = 0; i < m; ++i) {
            size_t j = (i + 1) % m;
            bool in_i = (sd[i] <= eps);
            bool in_j = (sd[j] <= eps);
            if (in_i) {
                clipped.push_back(v[i]);
                if (std::abs(sd[i]) <= eps) new_face_pts.push_back(v[i]);
            }
            if ((sd[i] < -eps && sd[j] > eps) || (sd[i] > eps && sd[j] < -eps)) {
                double t = sd[i] / (sd[i] - sd[j]);
                Vec3 inter = v[i] + (v[j] - v[i]) * t;
                clipped.push_back(inter);
                new_face_pts.push_back(inter);
            }
        }
        // Deduplicate near-identical adjacent vertices
        std::vector<Vec3> dedup;
        for (const auto& p : clipped) {
            if (dedup.empty() || (p - dedup.back()).norm2() > 1e-16) dedup.push_back(p);
        }
        if (dedup.size() >= 2 && (dedup.front() - dedup.back()).norm2() <= 1e-16) dedup.pop_back();
        if (dedup.size() >= 3 && polygon_area(dedup, f.normal) > 1e-10) {
            f.verts = std::move(dedup);
            next_faces.push_back(std::move(f));
        }
    }

    // Deduplicate new_face_pts and add cap face if valid
    std::vector<Vec3> cap;
    for (const auto& p : new_face_pts) {
        bool dup = false;
        for (const auto& q : cap) {
            if ((p - q).norm2() < 1e-14) { dup = true; break; }
        }
        if (!dup) cap.push_back(p);
    }
    if (cap.size() >= 3) {
        order_ccw(cap, n);
        if (polygon_area(cap, n) > 1e-10) {
            VorFace nf;
            nf.nbr_id = nbr_id;
            nf.normal = n;
            nf.dist = d;
            nf.verts = std::move(cap);
            next_faces.push_back(std::move(nf));
        }
    }
    faces = std::move(next_faces);
}

inline std::vector<VorFace> make_cube(double half_side) {
    double h = half_side;
    std::vector<VorFace> f(6);
    f[0] = {-1, { 1, 0, 0}, h, {{ h,-h,-h},{ h, h,-h},{ h, h, h},{ h,-h, h}}};
    f[1] = {-1, {-1, 0, 0}, h, {{-h,-h,-h},{-h,-h, h},{-h, h, h},{-h, h,-h}}};
    f[2] = {-1, { 0, 1, 0}, h, {{-h, h,-h},{-h, h, h},{ h, h, h},{ h, h,-h}}};
    f[3] = {-1, { 0,-1, 0}, h, {{-h,-h,-h},{ h,-h,-h},{ h,-h, h},{-h,-h, h}}};
    f[4] = {-1, { 0, 0, 1}, h, {{-h,-h, h},{ h,-h, h},{ h, h, h},{-h, h, h}}};
    f[5] = {-1, { 0, 0,-1}, h, {{-h,-h,-h},{-h, h,-h},{ h, h,-h},{ h,-h,-h}}};
    return f;
}

// Compute Steinhardt q6 for a particle given unit neighbor vectors
inline double compute_q6(const std::vector<Vec3>& unit_vecs) {
    if (unit_vecs.empty()) return 0.0;
    // Associated Legendre P_6^m(x) for m=0..6
    double re[7] = {0}, im[7] = {0};
    // Normalization factors sqrt((2l+1)/(4pi) * (l-m)!/(l+m)!) with l=6 -> we compute |Y_6m|^2 sum * 4pi/13
    // So q6^2 = (1/N_b^2) sum_{m=-6}^6 (6-m)!/(6+m)! |sum_j P_6^{|m|}(cos t_j) e^{i m phi_j}|^2
    // Wait: sum_{m=-6}^6 = m=0 term + 2 * sum_{m=1}^6 term!
    static const double fact_ratio[7] = {
        1.0,
        1.0 / 42.0,
        1.0 / (42.0 * 40.0),          // 4!/8! = 24/40320 = 1/1680
        1.0 / (42.0 * 40.0 * 36.0),   // 3!/9! = 6/362880 = 1/60480
        1.0 / (42.0 * 40.0 * 36.0 * 30.0), // 2!/10!
        1.0 / (42.0 * 40.0 * 36.0 * 30.0 * 22.0), // 1!/11!
        1.0 / (42.0 * 40.0 * 36.0 * 30.0 * 22.0 * 12.0) // 0!/12!
    };
    for (const auto& u : unit_vecs) {
        double x = u.z;
        double x2 = x * x;
        double s = std::sqrt(std::max(0.0, 1.0 - x2));
        double s2 = s * s;
        double s3 = s2 * s;
        double s4 = s2 * s2;
        double s5 = s4 * s;
        double s6 = s3 * s3;
        // Exact unnormalized associated Legendre P_6^m(x) (ignoring (-1)^m phase since cancels in |sum|^2)
        double P[7];
        P[0] = (231.0*x2*x2*x2 - 315.0*x2*x2 + 105.0*x2 - 5.0) / 16.0;
        P[1] = (21.0/8.0) * x * (33.0*x2*x2 - 30.0*x2 + 5.0) * s;
        P[2] = (105.0/8.0) * (33.0*x2*x2 - 18.0*x2 + 1.0) * s2;
        P[3] = (315.0/2.0) * x * (11.0*x2 - 3.0) * s3;
        P[4] = (945.0/2.0) * (11.0*x2 - 1.0) * s4;
        P[5] = 10395.0 * x * s5;
        P[6] = 10395.0 * s6;

        double phi = std::atan2(u.y, u.x);
        for (int m = 0; m <= 6; ++m) {
            double c = std::cos(m * phi);
            double sn = std::sin(m * phi);
            re[m] += P[m] * c;
            im[m] += P[m] * sn;
        }
    }
    double nb = double(unit_vecs.size());
    double sum = fact_ratio[0] * (re[0]*re[0] + im[0]*im[0]);
    for (int m = 1; m <= 6; ++m) {
        sum += 2.0 * fact_ratio[m] * (re[m]*re[m] + im[m]*im[m]);
    }
    return std::sqrt(sum) / nb;
}

} // namespace vor_detail

inline std::vector<VorCellResult> compute_voronoi_all(const System& sys) {
    int N = sys.N;
    std::vector<VorCellResult> res(N);
    double rsearch = std::min(0.49 * sys.L, 2.8 * std::cbrt(1.0 / sys.rho));
    double rsearch2 = rsearch * rsearch;

    struct Nbr { int j; double d2; Vec3 dr; };
    std::vector<Nbr> nbrs;
    nbrs.reserve(100);

    for (int i = 0; i < N; ++i) {
        nbrs.clear();
        double xi = sys.pos[3*i+0], yi = sys.pos[3*i+1], zi = sys.pos[3*i+2];
        for (int j = 0; j < N; ++j) {
            if (j == i) continue;
            double dx = sys.min_img(sys.pos[3*j+0] - xi);
            double dy = sys.min_img(sys.pos[3*j+1] - yi);
            double dz = sys.min_img(sys.pos[3*j+2] - zi);
            double d2 = dx*dx + dy*dy + dz*dz;
            if (d2 < rsearch2) nbrs.push_back({j, d2, {dx, dy, dz}});
        }
        std::sort(nbrs.begin(), nbrs.end(), [](const Nbr& a, const Nbr& b){ return a.d2 < b.d2; });

        auto faces = vor_detail::make_cube(rsearch);
        for (const auto& nb : nbrs) {
            double r = std::sqrt(nb.d2);
            double half_r = 0.5 * r;
            // Max vertex norm of current polyhedron
            double max_v2 = 0.0;
            for (const auto& f : faces)
                for (const auto& v : f.verts)
                    max_v2 = std::max(max_v2, v.norm2());
            if (half_r * half_r > max_v2 + 1e-8) break;
            Vec3 n = nb.dr * (1.0 / r);
            vor_detail::clip_polyhedron(faces, n, half_r, nb.j);
        }

        VorCellResult& vc = res[i];
        std::vector<Vec3> uvecs;
        double total_area = 0.0;
        for (const auto& f : faces) {
            double area = vor_detail::polygon_area(f.verts, f.normal);
            if (area < 1e-6 || f.nbr_id < 0) continue;
            total_area += area;
            vc.volume += (1.0 / 3.0) * area * f.dist;
            vc.neighbors.push_back(f.nbr_id);
            uvecs.push_back(f.normal);
            int ne = int(f.verts.size());
            if (ne == 3) vc.n3++;
            else if (ne == 4) vc.n4++;
            else if (ne == 5) vc.n5++;
            else if (ne == 6) vc.n6++;
            else vc.n_other++;
            vc.n_faces++;
        }
        vc.f5 = (vc.n_faces > 0) ? (double(vc.n5) / double(vc.n_faces)) : 0.0;
        vc.q6 = vor_detail::compute_q6(uvecs);
        vc.is_bsa = (vc.n3 == 0 && vc.n4 == 2 && vc.n5 == 8 && vc.n6 == 0 && vc.n_other == 0);
        vc.is_ico = (vc.n3 == 0 && vc.n4 == 0 && vc.n5 == 12 && vc.n6 == 0 && vc.n_other == 0);
        vc.is_kasper = vc.is_bsa || vc.is_ico ||
                       (vc.n3 == 0 && vc.n4 == 2 && vc.n5 == 8 && vc.n6 == 1 && vc.n_other == 0) ||
                       (vc.n3 == 0 && vc.n4 == 2 && vc.n5 == 8 && vc.n6 == 2 && vc.n_other == 0) ||
                       (vc.n3 == 0 && vc.n4 == 1 && vc.n5 == 10 && vc.n6 == 2 && vc.n_other == 0) ||
                       (vc.n3 == 0 && vc.n4 == 3 && vc.n5 == 6 && vc.n6 == 0 && vc.n_other == 0);
    }
    return res;
}
