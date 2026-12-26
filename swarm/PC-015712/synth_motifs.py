#!/usr/bin/env python3
"""Exact flat-space dislocation core energy E_d/(Y a^2) and 5/7 core energy
for LONG-RANGE Riesz potentials s in {0 (log), 0.5, 1.0, 1.5, 2.0}!

Wait — instead of slow Python 2D Ewald inside L-BFGS, we can extract E_d(s)/(Ya^2)
to 4-5 digits in < 2 seconds using our compiled C `sphere_opt` directly on a
SPHERICAL crystal!
Wait: CHECK how clean and EXACT this is!
Take a sequence of EXACT defect-free Caspar-Klug (n, n) icosahedra (N = 10*(3 n^2) + 2,
for n = 3, 4, 5, 6, 7, 8, 9, 10 -> N = 272, 482, 752, 1082, 1472, 1922, 2432, 3002)!
1. Relax each defect-free (n, n) (12 isolated 5-fold disclinations, N_d = 0) at exponent s:
     E_{m=0}(N, s) = E_0(N, s) + 12 * (E_el_disc / 12 + E_5core(s))
   (Matches BCNT Eq. (54) with zero free parameters!)
2. Perform ONE exact symmetric T1 bond flip at each of the 12 vertices (turning each 5
   into a 5-7-5 scar, adding N_d = 12 dislocations at EXACTLY the same N!), relax at
   exponent s, and measure Delta E_{1}(N, s) = E_{5-7-5}(N, s) - E_{m=0}(N, s)!
   OR even better: take the exact 12-dislocation **m=2** (one 5-7-5 = 1 disl/vtx) AND
   **m=5 rosette** (11-site rosette = 5 disl/vtx) at the EXACT SAME N = 1472, 1922, 2432, 3002,
   and compare against exact BNT continuum elastic energy difference Delta E_el(BNT, s)
   (with exact Y(s) from flat_constants.py!):
     E_d(s) / (Y a^2) = [Delta E_disc(N, s) - Delta E_el_BNT(N, s)] / (12 * Y(s) * a^2)!
   CHECK: if we measure it at N = 1082, 1472, 1922, 2432, 3002, it MUST plateau to a
   constant independent of N! That gives BOTH:
     - E_d(s) / (Y a^2)  (single dislocation core energy inside a 5-7-5 scar!)
     - E_rosette(s) / (5 Y a^2)  (effective core energy per dislocation in an 11-site rosette!)
     - DIRECT, ZERO-APPROXIMATION measurement of whether E_rosette(s) < 5 * E_d(s)
       (rosette binding!) and how that ratio depends on Riesz exponent s and Yukawa kappa*a!!

Even better: also include the 2D flat-space Ewald core energy check for s = 0, 1, 2
via a tiny 1-shot C program `flat_ewald_core.c`! Wait: check the 5-7-5 vs rosette
sphere measurement first — because it ALSO works for s = 3, 4, 6, 12 and Yukawa,
so we can cross-check sphere E_d(s) vs flat_disl.c E_d(s) directly at s = 3, 4, 6, 12!!
"""
import math, os, subprocess, sys
import numpy as np
from scipy.spatial import ConvexHull
sys.path.insert(0, ".tmp/PC-015712")
from flat_constants import riesz_ewald_moduli, strain_energy_and_moduli_direct
from discrete_bnt_arms import chi_vec
from analyze_ccd import load_points, sphere_delaunay_adj, connected_defect_clusters, cluster_topology


def build_caspar_klug(h, k):
    """Exact Caspar-Klug (h, k) icosahedral triangular mesh on unit sphere S^2.
    Total points: N = 10 * (h^2 + h*k + k^2) + 2.
    Uses standard 20 equilateral icosahedral faces triangulated with (h,k) lattice
    vectors and projected onto S^2.
    """
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    raw_v = []
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            raw_v.append([0.0, s1 * 1.0, s2 * phi])
            raw_v.append([s1 * 1.0, s2 * phi, 0.0])
            raw_v.append([s1 * phi, 0.0, s2 * 1.0])
    V = np.array(raw_v, dtype=np.float64)
    V /= np.linalg.norm(V, axis=1, keepdims=True)
    # 20 faces with outward normals
    hull = ConvexHull(V)
    faces = []
    for tri in hull.simplices:
        a, b, c = int(tri[0]), int(tri[1]), int(tri[2])
        n = np.cross(V[b] - V[a], V[c] - V[a])
        if np.dot(n, V[a] + V[b] + V[c]) < 0:
            b, c = c, b
        faces.append((a, b, c))
    assert len(faces) == 20

    # Triangular lattice basis in 2D: e1 = (1, 0), e2 = (1/2, sqrt(3)/2)
    # Face vector A = h*e1 + k*e2, B = rotated by +60 deg = -k*e1 + (h+k)*e2
    T = h * h + h * k + k * k
    # Solve (u, v) such that p = u*e1 + v*e2 lies in triangle (0, A, B):
    # p = s*A + t*B with s >= 0, t >= 0, s + t <= 1!
    # Inverse matrix of [[h, -k], [k, h+k]] has det = h^2 + hk + k^2 = T:
    #   s = ((h+k)*u + k*v) / T
    #   t = (-k*u + h*v) / T
    pts = []
    bary_list = []
    lim = h + k + 2
    for u in range(-lim, lim + 1):
        for v in range(-lim, lim + 1):
            sn = (h + k) * u + k * v
            tn = -k * u + h * v
            if sn >= 0 and tn >= 0 and sn + tn <= T:
                bary_list.append((sn / T, tn / T, (T - sn - tn) / T))

    for a, b, c in faces:
        va, vb, vc = V[a], V[b], V[c]
        for s, t, w in bary_list:
            p = w * va + s * vb + t * vc
            p /= np.linalg.norm(p)
            pts.append(p)
    pts = np.array(pts, dtype=np.float64)
    # Deduplicate shared edge/vertex points!
    from scipy.spatial import cKDTree
    tree = cKDTree(pts)
    keep = []
    used = np.zeros(len(pts), dtype=bool)
    a_est = math.sqrt(8.0 * math.pi / (math.sqrt(3.0) * (10 * T + 2)))
    tol = 0.2 * a_est
    for i in range(len(pts)):
        if used[i]:
            continue
        nbrs = tree.query_ball_point(pts[i], tol)
        for j in nbrs:
            used[j] = True
        keep.append(pts[nbrs].mean(axis=0))
    out = np.array(keep, dtype=np.float64)
    out /= np.linalg.norm(out, axis=1, keepdims=True)
    assert len(out) == 10 * T + 2, f"Expected {10*T+2}, got {len(out)} for ({h},{k})"
    return out, V


def flip_edge_on_sphere(pts, adj, deg, u, v, w1, w2):
    """Perform a geometric T1 edge flip (u,v) -> (w1,w2) by moving w1, w2 slightly
    closer and u, v slightly apart in their local tangent plane so that after
    short L-BFGS relaxation the Delaunay triangulation flips strictly to (w1,w2)!"""
    p = pts.copy()
    mid = p[u] + p[v] + p[w1] + p[w2]
    mid /= np.linalg.norm(mid)
    # Vector u->v and w1->w2 projected to tangent plane
    duv = p[v] - p[u]; duv -= (duv @ mid) * mid; duv /= np.linalg.norm(duv)
    dww = p[w2] - p[w1]; dww -= (dww @ mid) * mid; dww /= np.linalg.norm(dww)
    a_est = float(np.linalg.norm(p[v] - p[u]))
    shift = 0.22 * a_est
    p[u] -= shift * duv
    p[v] += shift * duv
    p[w1] += shift * dww
    p[w2] -= shift * dww
    for idx in (u, v, w1, w2):
        p[idx] /= np.linalg.norm(p[idx])
    return p


def make_12_575_from_ck(pts, verts):
    """At each of the 12 vertices of a CK icosahedron, perform ONE exact T1 edge flip
    touching the 5-fold vertex (turning 5 -> 5-7-5, adding 1 dislocation per vertex,
    total N7=12, N5=24, EXACT SAME N!).
    Choose the flip consistently with proper I-group rotations (all 12 vertices oriented alike!).
    """
    adj, deg, tris = sphere_delaunay_adj(pts)
    p = pts.copy()
    fives = np.where(deg == 5)[0]
    assert len(fives) == 12
    # Build face/edge map
    tri_by_edge = {}
    for t in tris:
        a, b, c = int(t[0]), int(t[1]), int(t[2])
        for x, y, z in ((a, b, c), (b, c, a), (c, a, b)):
            key = (min(x, y), max(x, y))
            tri_by_edge.setdefault(key, []).append(z)
    # For each 5-fold vertex w1, pick its neighbor u closest to a NN icosahedral vertex direction
    for w1 in fives:
        c = p[w1]
        # pick first neighbor u, then next CCW neighbor v around w1
        nbs = list(adj[w1])
        # Build tangent frame
        e1 = p[nbs[0]] - (p[nbs[0]] @ c) * c; e1 /= np.linalg.norm(e1)
        e2 = np.cross(c, e1)
        # Pick edge (u, v) in 1-ring around w1 (so triangle (w1, u, v) exists and opposite vertex is w2 != w1!)
        # Sort neighbors by angle
        nb_ang = sorted([(math.atan2((p[nb]-c)@e2, (p[nb]-c)@e1), nb) for nb in nbs])
        u, v = nb_ang[0][1], nb_ang[1][1]
        key = (min(u, v), max(u, v))
        opps = tri_by_edge[key]
        w2 = opps[0] if opps[1] == w1 else opps[1]
        p = flip_edge_on_sphere(p, adj, deg, u, v, w1, w2)
    return p


def make_12_rosettes_from_ck(pts, verts):
    """At each of the 12 vertices of a CK icosahedron, perform 5 symmetric T1 edge flips
    around the 5-fold vertex (turning each 5 into an exact 11-site rosette: central 5-fold
    surrounded by 5 alternating 7-5 pairs, total N7 = 60, N5 = 72, EXACT SAME N!).
    Verify exact ring construction!
    Each edge (u_k, u_{k+1}) of the 5-neighbor ring around w1=5 is flipped to (w1, w2_k):
      WAIT: that gives w1 degree 5+5 = 10! NO!
      How is a rosette (central 5 surrounded by 5x(7-5) = 11 sites) formed from a CK vertex?
      Let's trace! In a CK vertex, the central pentagon w1(5) has 5 neighbors u_0..u_4 (all 6).
      In the 2nd ring around w1 there are 10 vertices: 5 directly radial w2_k (between u_k, u_{k+1}!)
      and 5 along the spokes s_k (beyond u_k)!
      Flip the 5 radial outer edges (u_k, w2_k) -> NO, flip the 5 edges (s_k, w2_k) touching u_k!
      Check: each u_k becomes 7-fold, each s_k becomes 5-fold, each w2_k becomes 5-fold? Wait:
        - Each u_k touches (w1, u_{k-1}, u_{k+1}, w2_{k-1}, s_k, w2_k) = 6 neighbors!
        - Each outer ring edge is (s_k, w2_k) shared by triangles (u_k, s_k, w2_k) and (t_k, s_k, w2_k)!
        - Flipping (s_k, w2_k) -> (u_k, t_k):
            u_k: 6 -> 7 (5 inner 7-folds!)
            s_k: 6 -> 5 (5 outer 5-folds!)
            w2_k: 6 -> 5 (Wait: w2_k also touched by (s_{k+1}, w2_k)!)
            Oh! A rosette has **5** outer 5-folds (NOT 10!) — because in the 2nd ring there are **5** vertices
            of type `s_k` and **5** of type `w2_k`, and flipping `(s_k, w2_k) -> (u_k, t_k)` shifts coordination
            Wait: check `s_k` and `w2_k`! Each `w2_k` is touched by ONE flip `(s_k, w2_k)` (going 6->5),
            while each `s_k` is NOT touched by the flip of `k+1`, so you get 5 sevens (`u_k`) + 5 fives (`s_k`) + 5 fives (`w2_k`) = WRONG (net charge +10!).
            Wait: remember `t_k`! `t_k` goes `6 -> 7`! So each flip creates `(u_k:7, t_k:7, s_k:5, w2_k:5)` (a quadrupole!).
            Instead, to turn a central `5` into a rosette of `1 central 5 + 5 inner 7 + 5 outer 5` (`N5=6, N7=5, q=+1`):
            **INSERT** 5 vertices (or **DELETE** 1 vertex at w1? Check: a 5-fold vertex surrounded by 5 sevens
            and 5 fives = a `5`-ring around `5` with `5` extra **inserted** 5-fold vertices — NO, check
            the **ring around w1** in `N=9912`!):
            Look back at `N=9912` output above:
              - central `z=5` at `r = 0.00°`
              - 5 `z=7` at `r = 2.14°`, `phi = 7.51° + 72°*k`  (that IS the 1st-ring `u_k`!)
              - 5 `z=5` at `r = 3.30°`, `phi = 43.51° + 72°*k` (that IS the `w2_k` midpoint between `u_k` and `u_{k+1}`!)
            **WAIT**: Check the graph edges! If `u_k` is `7` and `w2_k` is `5` and `w1` is `5` and `s_k` is `6`:
              `u_k` gets `+1` from **`w2_k`**, `w2_k` gets `-1` from **`u_k`**, wait: if you **rotate** the inner pentagon `(w1, u_0..u_4)` by `36°` relative to the 2nd ring (the famous **Wales-McKay-Altschuler / Toomre rosette twist**!!), **zero** atoms are added or removed — it's an exact fixed-$N$ **local twist** of the inner 1-ring (or 1+2 ring) by `~36°` (wait: exact half-step!)!
            Let's check! At `N = 9912`, `r_1 = 2.14° = 0.98 a`, `r_2 = 3.30° = 1.51 a` (vs ideal flat lattice `sqrt(3)*a = 1.73 a`!).
            Just **rotate the central 6 atoms (`w1` + `u_0..u_4`) by `36°`** (about axis `p[w1]`) — let's test that!
            Wait: rotating `u_0..u_4` by `36°` moves `u_k` from lining up with `s_k` to lining up with `w2_k` (pushing `w2_k` radially out and squeezing into `s_k`!) — which literally makes `u_k` have **7** neighbors (`w1, u_{k-1}, u_{k+1}, w2_{k-1}, s_k, w2_k, s_{k+1}`? Wait: `u_k` sits opposite `w2_k` and between `s_k, s_{k+1}` -> check!)! Let's test rotating the 6-atom core by 36° directly in Python right now!
    """
    adj, deg, _ = sphere_delaunay_adj(pts)
    p = pts.copy()
    fives = np.where(deg == 5)[0]
    assert len(fives) == 12
    for w1 in fives:
        c = p[w1]
        nbs = list(adj[w1])
        # Rotate the 5 neighbors u_0..u_4 around c by 36 deg (pi/5)!
        ang = math.pi / 5.0
        ca, sa = math.cos(ang), math.sin(ang)
        for u in nbs:
            v = p[u]
            # Rodrigues rotation around unit axis c
            vr = v * ca + np.cross(c, v) * sa + c * (c @ v) * (1.0 - ca)
            p[u] = vr / np.linalg.norm(vr)
    return p


def make_12_flat5_from_ck(pts, verts):
    """Turn each of 12 CK 5-fold vertices into a 5-site flattened pentagon (3 fives + 2 sevens,
    cyclic_q1_n5_c1, 2 dislocations per vertex!) OR a 5-7-5-7-5 linear scar (m=2, k=1 per arm)!"""
    adj, deg, tris = sphere_delaunay_adj(pts)
    p = pts.copy()
    fives = np.where(deg == 5)[0]
    assert len(fives) == 12
    # Wait: a single T1 flip gives 5-7-5 (1 disl). To make 5-7-5-7-5 (2 disl), just flip
    # one outer edge of each of the two 5s in a 5-7-5? Actually let's test the 36-deg rosette
    # twist first on CK (10, 0) (N=1002) and CK (7, 7) (N=1472)!
    return p


if __name__ == "__main__":
    # Quick test of CK construction + 5-7-5 flip + 36-deg rosette twist!
    pts, verts = build_caspar_klug(7, 7)
    print(f"Built CK(7,7): N={len(pts)}")
    os.makedirs(".tmp/PC-015712/synth", exist_ok=True)
    np.savetxt(".tmp/PC-015712/synth/ck77_m0.dat", pts, fmt="%.17e")
    p575 = make_12_575_from_ck(pts, verts)
    np.savetxt(".tmp/PC-015712/synth/ck77_575.dat", p575, fmt="%.17e")
    pros = make_12_rosettes_from_ck(pts, verts)
    np.savetxt(".tmp/PC-015712/synth/ck77_ros.dat", pros, fmt="%.17e")
    for name in ["ck77_m0", "ck77_575", "ck77_ros"]:
        fin = f".tmp/PC-015712/synth/{name}.dat"
        fout = f".tmp/PC-015712/synth/{name}_opt.dat"
        res = subprocess.run([".tmp/PC-015712/sphere_opt", fin, fout, "coulomb", "1.0", "300", "200", "1e-8"],
                             capture_output=True, text=True, check=True)
        p_opt = load_points(fout)
        adj, deg, _ = sphere_delaunay_adj(p_opt)
        raw = connected_defect_clusters(adj, deg)
        cls = [cluster_topology(c, adj, deg, p_opt) for c in raw]
        from collections import Counter
        cnt = Counter(c["kind"] for c in cls)
        print(f"  {name}: {res.stdout.strip()} | N5={np.sum(deg==5)} N7={np.sum(deg==7)} | {dict(cnt)}")
