#!/usr/bin/env python3
"""Classify topological defect motifs (arms, angles, lengths, orientations, symmetry)
across all 53 Cambridge Riesz Energy Database s=1 configurations (N=512..9913).
"""
import glob
import math
import os
import numpy as np
from scipy.spatial import ConvexHull, cKDTree
from collections import Counter, deque


def load_points(path):
    pts = np.loadtxt(path, dtype=np.float64)
    pts /= np.linalg.norm(pts, axis=1, keepdims=True)
    return pts


def sphere_delaunay_adj(pts):
    """Exact spherical Delaunay triangulation = ConvexHull of unit-sphere points."""
    hull = ConvexHull(pts)
    n = len(pts)
    adj = [set() for _ in range(n)]
    for tri in hull.simplices:
        a, b, c = int(tri[0]), int(tri[1]), int(tri[2])
        adj[a].add(b); adj[a].add(c)
        adj[b].add(a); adj[b].add(c)
        adj[c].add(a); adj[c].add(b)
    deg = np.array([len(s) for s in adj], dtype=np.int32)
    return adj, deg, hull.simplices


def ideal_icosahedron():
    """Return 12 unit vectors of regular icosahedron."""
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    verts = []
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            verts.append([0.0, s1 * 1.0, s2 * phi])
            verts.append([s1 * 1.0, s2 * phi, 0.0])
            verts.append([s1 * phi, 0.0, s2 * 1.0])
    v = np.array(verts, dtype=np.float64)
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    return v


def icosahedron_faces(verts):
    """Return 20 unit vectors pointing to triangular face centers (dodecahedron vertices)."""
    dists = np.linalg.norm(verts[:, None, :] - verts[None, :, :], axis=2)
    edge_len = np.min(dists[dists > 0.1])
    faces = []
    for i in range(12):
        for j in range(i + 1, 12):
            if abs(dists[i, j] - edge_len) > 0.05:
                continue
            for k in range(j + 1, 12):
                if abs(dists[i, k] - edge_len) < 0.05 and abs(dists[j, k] - edge_len) < 0.05:
                    c = verts[i] + verts[j] + verts[k]
                    c /= np.linalg.norm(c)
                    faces.append(c)
    return np.array(faces, dtype=np.float64)


def connected_defect_clusters(adj, deg):
    """Find connected components of non-6-fold sites in the Delaunay graph."""
    defects = set(int(i) for i in np.where(deg != 6)[0])
    visited = set()
    clusters = []
    for s in sorted(defects):
        if s in visited:
            continue
        comp = []
        q = deque([s])
        visited.add(s)
        while q:
            u = q.popleft()
            comp.append(u)
            for v in adj[u]:
                if v in defects and v not in visited:
                    visited.add(v)
                    q.append(v)
        clusters.append(comp)
    return clusters


def cluster_topology(comp, adj, deg, pts):
    """Analyze a single defect cluster: net charge, subgraph degree stats, arm count,
    arm lengths, inter-arm angles, and whether it's a rosette (closed ring) or tree."""
    cs = set(comp)
    q_net = int(sum(6 - deg[i] for i in comp))
    n5 = sum(1 for i in comp if deg[i] == 5)
    n7 = sum(1 for i in comp if deg[i] == 7)
    n_other = len(comp) - n5 - n7

    # Induced subgraph among defects in comp
    sub_adj = {u: [v for v in adj[u] if v in cs] for u in comp}
    # Check alternating 5-7 edges vs same-sign edges
    sub_deg = {u: len(sub_adj[u]) for u in comp}
    n_edges = sum(sub_deg.values()) // 2
    n_leaves = sum(1 for d in sub_deg.values() if d == 1)
    n_deg3p = sum(1 for d in sub_deg.values() if d >= 3)
    cyc_rank = n_edges - len(comp) + 1  # number of independent cycles in induced subgraph

    # Centroid on sphere (weighted toward core; also charge-weighted!)
    p_comp = pts[comp]
    center = p_comp.mean(axis=0)
    center /= np.linalg.norm(center)

    # Check if rosette: Wales et al. (2009) rosette = central 5-fold surrounded by ring of 5x(7-5)
    # In Delaunay graph, the central 5-fold has 5 neighbors, all 7-fold? Or separated by 1 shell of 6-folds?
    # Let's check exact cluster sizes and cycles:
    # A 1-ring of 5 pentagons + 5 heptagons around 1 pentagon has 11 sites (6 fives, 5 sevens)!
    # Check whether any 5-fold in comp is NOT connected to any other defect, with 5 defects in its 1- or 2-ring!
    # Also compute arm directions from centroid/branch point to each leaf!
    leaves = [u for u in comp if sub_deg[u] == 1]
    branch_nodes = [u for u in comp if sub_deg[u] >= 3]

    # Tangent plane basis at center
    if len(branch_nodes) == 1:
        origin = pts[branch_nodes[0]]
    else:
        # Use charge-weighted or unweighted mean of core
        origin = center

    # Project leaf vectors into tangent plane at origin
    def tangent_vec(p, o):
        v = p - np.dot(p, o) * o
        nrm = np.linalg.norm(v)
        if nrm < 1e-12:
            return None
        return v / nrm

    leaf_dirs = []
    leaf_angles_geo = []
    for u in leaves:
        tv = tangent_vec(pts[u], origin)
        if tv is not None:
            leaf_dirs.append(tv)
            leaf_angles_geo.append(math.acos(max(-1.0, min(1.0, float(np.dot(pts[u], origin))))))

    # Sort inter-arm angles if >= 2 leaves
    inter_arm_deg = []
    if len(leaf_dirs) >= 2:
        e1 = leaf_dirs[0]
        e2 = np.cross(origin, e1)
        e2 /= np.linalg.norm(e2)
        phis = sorted(math.atan2(float(np.dot(tv, e2)), float(np.dot(tv, e1))) % (2 * math.pi) for tv in leaf_dirs)
        for i in range(len(phis)):
            d = (phis[(i + 1) % len(phis)] - phis[i]) % (2 * math.pi)
            inter_arm_deg.append(math.degrees(d))
        inter_arm_deg.sort()

    # Classify motif
    if len(comp) == 1 and q_net == 1:
        kind = "iso5"
    elif len(comp) == 2 and q_net == 0:
        kind = "disl"
    elif q_net == 1 and cyc_rank == 0 and n_deg3p == 0 and len(comp) >= 3:
        kind = f"chain_len{len(comp)}"  # m=1 or m=2 linear scar
    elif q_net == 1 and cyc_rank == 0 and n_deg3p == 1:
        kind = f"Y_arm{n_leaves}"  # branched tree scar with n_leaves arms
    elif q_net == 1 and cyc_rank > 0:
        kind = f"cyclic_q1_n{len(comp)}_c{cyc_rank}"
    else:
        kind = f"other_q{q_net}_n{len(comp)}_L{n_leaves}_c{cyc_rank}"

    return {
        "indices": comp,
        "size": len(comp),
        "n5": n5, "n7": n7, "n_other": n_other,
        "q": q_net,
        "n_leaves": n_leaves,
        "n_deg3p": n_deg3p,
        "cyc_rank": cyc_rank,
        "center": center,
        "origin": origin,
        "leaf_dirs": leaf_dirs,
        "leaf_geo": leaf_angles_geo,
        "inter_arm_deg": inter_arm_deg,
        "kind": kind,
        "sub_deg": sub_deg,
    }


def detect_dressed_disclinations(clusters, pts, N):
    """Group all defects into 12 Voronoi basins around the 12 q=+1 centers (using geodesic Voronoi
    or k-means initialized from an ideal icosahedron / charge=+1 cluster centers).
    Also detect 'rosettes' (e.g. N=9912 has a central iso5 surrounded by 5 isolated 5-7 dislocations
    forming a 5-fold ring around it!)"""
    # Collect q=+1 cluster centers (plus any isolated 5-folds)
    q1 = [c for c in clusters if c["q"] == 1]
    if len(q1) != 12:
        # Fallback: compute total excess charge distribution using angular density
        return None
    centers = np.array([c["center"] for c in q1], dtype=np.float64)
    # Assign every defect cluster to its nearest q=+1 center
    basins = [[] for _ in range(12)]
    for c in clusters:
        dots = centers @ c["center"]
        bi = int(np.argmax(dots))
        basins[bi].append(c)

    # Check how icosahedral the 12 centers are: pairwise angular distances
    dots = np.clip(centers @ centers.T, -1.0, 1.0)
    angs = np.degrees(np.arccos(dots))
    nn_angs = []
    for i in range(12):
        row = sorted(angs[i])
        nn_angs.extend(row[1:6])
    ico_ideal = math.degrees(math.acos(1.0 / math.sqrt(5.0)))  # 63.4349 deg
    nn_std = float(np.std(nn_angs))
    nn_maxdev = float(np.max(np.abs(np.array(nn_angs) - ico_ideal)))

    # For each basin, compute:
    # - number of free dislocations near the core (within 35 deg)
    # - orientation of main scar arms relative to the 5 NN icosahedral vertex directions (0 deg = vertex, 36 deg = face)!
    # - total defect radius (max angle of defects from center)
    Ra = math.sqrt(math.sqrt(3.0) * N / (8.0 * math.pi))
    basin_stats = []
    for bi in range(12):
        ci = centers[bi]
        # 5 NN centers
        d_order = np.argsort(-(centers @ ci))[1:6]
        nn_dirs = []
        for j in d_order:
            v = centers[j] - np.dot(centers[j], ci) * ci
            nn_dirs.append(v / np.linalg.norm(v))
        # Also 5 face directions (midpoints of consecutive NN dirs)
        e1 = nn_dirs[0]
        e2 = np.cross(ci, e1)
        nn_phis = sorted(math.atan2(float(np.dot(v, e2)), float(np.dot(v, e1))) % (2 * math.pi) for v in nn_dirs)

        def angle_to_nearest_nn_vertex(tv):
            phi = math.atan2(float(np.dot(tv, e2)), float(np.dot(tv, e1))) % (2 * math.pi)
            diffs = [min(abs(phi - p), 2 * math.pi - abs(phi - p)) for p in nn_phis]
            return math.degrees(min(diffs))  # 0 = toward NN vertex, ~36 = toward face center!

        core_c = q1[bi]
        sat_disls = [c for c in basins[bi] if c is not core_c]
        sat_dists_deg = [math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(c["center"], ci)))))) for c in sat_disls]
        sat_vangles = [angle_to_nearest_nn_vertex((c["center"] - np.dot(c["center"], ci)*ci) /
                       max(1e-12, np.linalg.norm(c["center"] - np.dot(c["center"], ci)*ci)))
                       for c in sat_disls if np.linalg.norm(c["center"] - np.dot(c["center"], ci)*ci) > 1e-9]
        # For linear chain (m=2), compute angle of two endpoints relative to ci
        # and end-to-end opening angle (180 deg = straight great circle, 144 deg = bent)
        arm_vangles = [angle_to_nearest_nn_vertex(tv) for tv in core_c["leaf_dirs"]]
        # Also compute 2-end chain opening angle using chord direction from core centroid vs core 5-fold!
        basin_stats.append({
            "core_kind": core_c["kind"],
            "core_size": core_c["size"],
            "core_n7": core_c["n7"],
            "core_leaves": core_c["n_leaves"],
            "core_inter_arm_deg": core_c["inter_arm_deg"],
            "core_leaf_geo_deg": [math.degrees(x) for x in core_c["leaf_geo"]],
            "arm_vangles_deg": arm_vangles,
            "n_sat": len(sat_disls),
            "n_sat_disl": sum(1 for c in sat_disls if c["kind"] == "disl"),
            "sat_dists_deg": sat_dists_deg,
            "sat_vangles_deg": sat_vangles,
            "total_n7": sum(c["n7"] for c in basins[bi]),
        })
    return {
        "ico_nn_std_deg": nn_std,
        "ico_nn_maxdev_deg": nn_maxdev,
        "basins": basin_stats,
        "centers": centers,
        "Ra": Ra,
    }


def main():
    files = sorted(glob.glob(".tmp/PC-015712/ccd_s1/points_*_1.dat"),
                   key=lambda p: int(os.path.basename(p).split("_")[1]))
    print(f"Found {len(files)} CCD s=1 files.")
    print(f"{'N':>5} {'R/a':>6} {'N5':>4} {'N7':>4} {'other':>5} {'N7/12':>6} {'Nd/Ra':>6} {'#q1':>3} {'icoDev':>6} {'motifs (q=+1 cores)':<42} {'#freeDisl':>9} {'arm_v_deg (0=vtx,36=face)':<28} {'sat_v_deg'}")
    summary_rows = []
    for fp in files:
        N = int(os.path.basename(fp).split("_")[1])
        pts = load_points(fp)
        assert len(pts) == N
        adj, deg, _ = sphere_delaunay_adj(pts)
        n5 = int(np.sum(deg == 5))
        n7 = int(np.sum(deg == 7))
        n_other = int(np.sum((deg != 5) & (deg != 6) & (deg != 7)))
        assert n5 - n7 == 12 or n_other > 0, (N, n5, n7, n_other)

        raw_clusters = connected_defect_clusters(adj, deg)
        clusters = [cluster_topology(comp, adj, deg, pts) for comp in raw_clusters]
        q1 = [c for c in clusters if c["q"] == 1]
        free_disl = [c for c in clusters if c["kind"] == "disl"]
        Ra = math.sqrt(math.sqrt(3.0) * N / (8.0 * math.pi))
        core_counts = Counter(c["kind"] for c in q1)
        core_str = ",".join(f"{k}:{v}" for k, v in sorted(core_counts.items()))

        det = detect_dressed_disclinations(clusters, pts, N)
        ico_dev = det["ico_nn_maxdev_deg"] if det else float("nan")
        arm_vs = []
        sat_vs = []
        if det:
            for b in det["basins"]:
                arm_vs.extend(b["arm_vangles_deg"])
                sat_vs.extend(b["sat_vangles_deg"])
        arm_str = f"med={np.median(arm_vs):.1f} [{min(arm_vs):.0f},{max(arm_vs):.0f}]" if arm_vs else "-"
        sat_str = f"med={np.median(sat_vs):.1f} (n={len(sat_vs)})" if sat_vs else "-"
        print(f"{N:5d} {Ra:6.2f} {n5:4d} {n7:4d} {n_other:5d} {n7/12:6.2f} {(n7/12)/Ra:6.3f} {len(q1):3d} {ico_dev:6.2f} {core_str:<42} {len(free_disl):9d} {arm_str:<28} {sat_str}")

        # Detailed dump for selected large N
        if N in (512, 642, 912, 1382, 2000, 2502, 3182, 3942, 4352, 5792, 5872, 9911, 9912, 9913) and det:
            summary_rows.append((N, det, clusters))

    print("\n=== DETAILED DEFECT BASIN ANALYSIS FOR SELECTED N ===")
    for N, det, clusters in summary_rows:
        print(f"\n--- N={N} (R/a={det['Ra']:.3f}, ico_maxdev={det['ico_nn_maxdev_deg']:.2f} deg) ---")
        for i, b in enumerate(det["basins"]):
            iarm = [round(x, 1) for x in b["core_inter_arm_deg"]]
            lgeo = [round(x, 1) for x in b["core_leaf_geo_deg"]]
            av = [round(x, 1) for x in b["arm_vangles_deg"]]
            sd = [round(x, 1) for x in b["sat_dists_deg"]]
            sv = [round(x, 1) for x in b["sat_vangles_deg"]]
            print(f"  basin {i:2d}: {b['core_kind']:<20} sz={b['core_size']:2d} n7_tot={b['total_n7']:2d} leaves={b['core_leaves']} inter={iarm} geo={lgeo} armV={av} | satDisl={b['n_sat_disl']} satR={sd} satV={sv}")

if __name__ == "__main__":
    main()
