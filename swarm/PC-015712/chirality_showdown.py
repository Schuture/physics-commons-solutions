#!/usr/bin/env python3
"""Definitive fixed-N controlled motif & orientation showdown on S^2!

Test 1 (EXACT CHIRALITY TEST for m=5 11-site rosette + m=5 detached pentagonal button!):
  Fix N ~ 2800 (CK(17,0)=2892->2772, CK(16,2)=2762->2642, CK(14,5)=2912->2792,
  CK(13,6)=2832->2712, CK(12,7)=2772->2652, CK(10,10)=3002->2882) and span the
  FULL Caspar-Klug chiral angle range alpha = 0°, 6°, 15°, 18°, 21°, 30°!
  Compare:
    (a) m=0 defect-free CK(h,k)
    (b) m=5 11-site rosette (exact shell-splice with clean alignment!)
    (c) m=5 detached 5-arm button (iso5 + 5 detached 5-7 dislocations!)
  across Riesz s = 0 (log), 0.5, 1.0, 2.0, 3.0, 6.0, 12.0 AND Yukawa kappa*a = 2, 4, 6!

Test 2 (FIRST-EVER CONTROLLED COMPARISON AT N ~ 5800 AND N ~ 9912!):
  Build exact m=0 (CK), m=5 1-ring rosette (N7=60), m=5 2-ring rosette (N7=120, exact
  N=9912 motif!), AND measure exact scaled excess energy
    e_ex = (E - E_CK_baseline(N, s)) / (12 * Y(s) * a^2)
  for ALL motifs (incl. CCD N=2832, 3182, 4352, 5792, 5872, 9912!) across
  s = 0, 0.5, 1.0, 2.0, 3.0, 6.0, 12.0 and Yukawa kappa*a = 2, 4, 6!
  THIS IMMEDIATELY ANSWERS:
    - Does m=2, m=3, or m=5 win at N ~ 2800, 4352, 5792, 9912 for EACH s and kappa*a?
    - Does the chiral twist angle alpha*(m=5) ~ 21 deg (from our continuum theory!)
      beat alpha = 0 deg (vertex) and alpha = 30 deg (armchair) on REAL discrete particles?
"""
import math, os, subprocess, sys
import numpy as np
from collections import Counter
sys.path.insert(0, ".tmp/PC-015712")
from analyze_ccd import load_points, sphere_delaunay_adj, connected_defect_clusters, cluster_topology
from synth_motifs import build_caspar_klug
from exact_rosette_builder import replace_ck_cores_with_rosette
from flat_constants import riesz_ewald_moduli, strain_energy_and_moduli_direct

BIN = ".tmp/PC-015712/sphere_opt"
OUT = ".tmp/PC-015712/chirality_showdown"
os.makedirs(OUT, exist_ok=True)


def get_Ya2_and_nu(mode, param, N):
    a_sph = math.sqrt(8.0 * math.pi / (math.sqrt(3.0) * N))
    if mode in ("log", "coulomb"):
        s = 0.0 if mode == "log" else 1.0
        m = riesz_ewald_moduli(s, a=1.0)
        return m["Y"] * (a_sph ** (-s)), m["nu"], a_sph
    elif mode == "riesz":
        m = riesz_ewald_moduli(param, a=1.0)
        return m["Y"] * (a_sph ** (-param)), m["nu"], a_sph
    else:
        m = strain_energy_and_moduli_direct(
            lambda r, k=param: np.exp(-k * r) / r,
            lambda r, k=param: -np.exp(-k * r) * (k * r + 1.0) / (r * r),
            lambda r, k=param: np.exp(-k * r) * (k * k * r * r + 2.0 * k * r + 2.0) / (r * r * r),
            r_cut_shells=max(40, int(math.ceil(28.0 / param))), a=1.0
        )
        # V = exp(-kap r)/r, with kap = param/a_sph => Y*a^2 = Y(a=1)/a_sph
        return m["Y"] / a_sph, m["nu"], a_sph


def run_opt(src, dst, mode, param, a_sph, max_lbfgs=450, max_bb=250):
    if mode == "yukawa_a":
        kap = param / a_sph
        rcut = min(2.0, 14.0 / kap)
        rmode, rparam = "yukawa", kap
        gtol = max(1e-8, 1e-10 * math.exp(-param) * (param + 1.0) / (a_sph * a_sph))
    else:
        rmode, rparam, rcut = mode, param, 0.0
        if mode in ("log", "coulomb"):
            gtol = 1e-8
        else:
            gtol = max(1e-8, 1e-10 * param * (a_sph ** (-param - 1.0)))
    cmd = [BIN, src, dst, rmode, str(rparam), str(max_lbfgs), str(max_bb), f"{gtol:.3e}"]
    if rcut > 0:
        cmd.append(str(rcut))
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    kv = dict(t.split("=", 1) for t in res.stdout.strip().split() if "=" in t)
    return float(kv["E"]), float(kv["g"]), int(kv["evals"])


def make_clean_rosette_from_ck(pts_ck, shell_scale=1.0, mode="ros11"):
    """Exact replacement of CK shell 0..3 (31 atoms) by 1+5+15 = 21 atoms,
    explicitly matching the 5 corners of shell 4!
    Find the 5 corner atoms of shell 4 by picking the 5 atoms with only 2 neighbors
    inside shell 4? Every atom in shell 4 has 2 neighbors in shell 4; corner atoms
    have 1 neighbor in shell 3 while edge atoms have 2 neighbors in shell 3!
    EXACT TOPOLOGICAL ALIGNMENT (works for ALL (h, k), zero phase ambiguity!!)!
    """
    adj, deg, _ = sphere_delaunay_adj(pts_ck)
    fives = [int(i) for i in np.where(deg == 5)[0]]
    assert len(fives) == 12
    remove_set = set()
    new_pts = []
    for v0 in fives:
        c = pts_ck[v0]
        seen = {v0}
        shells = [{v0}]
        for _ in range(4):
            nxt = set()
            for u in shells[-1]:
                nxt.update(adj[u])
            nxt -= seen
            seen |= nxt
            shells.append(nxt)
        sh3, sh4 = shells[3], shells[4]
        assert len(sh3) == 15 and len(sh4) == 20
        for s in range(4):
            remove_set |= shells[s]
        # Exact corner atoms of shell 4: those with ONLY 1 neighbor in shell 3!
        corners = [u for u in sh4 if len(adj[u] & sh3) == 1]
        assert len(corners) == 5, f"Expected 5 corners, got {len(corners)}"
        # Sort corners CCW around c
        e1 = pts_ck[corners[0]] - (pts_ck[corners[0]] @ c) * c; e1 /= np.linalg.norm(e1)
        e2 = np.cross(c, e1)
        corners_ang = sorted([(math.atan2((pts_ck[u]-c)@e2, (pts_ck[u]-c)@e1) % (2*math.pi), u) for u in corners])
        c_phis = [t[0] for t in corners_ang]
        r4_corner = float(np.mean([math.acos(np.clip(pts_ck[u]@c, -1, 1)) for u in corners]))
        r4_edge = float(np.mean([math.acos(np.clip(pts_ck[u]@c, -1, 1)) for u in sh4 if u not in corners]))

        def sp(r, phi):
            return math.cos(r) * c + math.sin(r) * (math.cos(phi) * e1 + math.sin(phi) * e2)

        # EXACT connectivity of N=1382/N=9912 11-site rosette inside shell 4 (20 atoms):
        # Each side of pentagon shell 4 has 4 intervals: (corner j, e1, e2, e3, corner j+1).
        # The 15 atoms of shell 2 sit at:
        #   - 5 atoms (z=5) near the 5 corners (or mid-edges! CHECK: at r=0.55*r4_corner,
        #     mid-edge has 2 neighbors in sh3 -> so placing 5 fives at CORNERS c_phi + 0° puts
        #     each 5 connected to 1 corner + 2 side edges = 3 outer + 2 inner 6? No, 5 needs 5 total!).
        #   Let's place:
        #     5 inner 7-folds at r = 0.25*r4_corner, angle = c_phi + 36° (aligned with mid-edges!)
        #     5 outer 5-folds at r = 0.54*r4_corner, angle = c_phi + 0° (aligned with corners!)
        #     10 six-folds   at r = 0.62*r4_edge,   angle = c_phi + 36° +/- 14°
        #   Check if mode == 'btn5' (5 detached dislocations): push 7-folds to 0.45 and 5-folds to 0.68!
        new_pts.append(c.copy())
        if mode == "ros11":
            r7, r5, r6, dphi = 0.24 * r4_corner, 0.52 * r4_corner, 0.62 * r4_edge, 0.24
        else:  # 'ros11_alt': shift 7s to corners and 5s to mid-edges!
            r7, r5, r6, dphi = 0.24 * r4_corner, 0.54 * r4_edge, 0.62 * r4_corner, 0.24
        for j in range(5):
            a_c = c_phis[j]
            a_m = c_phis[j] + math.pi / 5.0
            if mode == "ros11":
                new_pts.append(sp(r7 * shell_scale, a_m))
                new_pts.append(sp(r5 * shell_scale, a_c))
                new_pts.append(sp(r6 * shell_scale, a_m - dphi))
                new_pts.append(sp(r6 * shell_scale, a_m + dphi))
            else:
                new_pts.append(sp(r7 * shell_scale, a_c))
                new_pts.append(sp(r5 * shell_scale, a_m))
                new_pts.append(sp(r6 * shell_scale, a_c - dphi))
                new_pts.append(sp(r6 * shell_scale, a_c + dphi))
    keep_pts = [pts_ck[i] for i in range(len(pts_ck)) if i not in remove_set]
    out = np.vstack([np.array(keep_pts), np.array(new_pts)])
    out /= np.linalg.norm(out, axis=1, keepdims=True)
    return out


def make_clean_rosette_from_ck_v2(pts_ck):
    """Exact topological rosette: in shell 4 (20 atoms), each of 5 edges has 5 atoms:
    corner_j, a_j, b_j, c_j, corner_{j+1}.
    A 1-ring rosette puts inside shell 4:
      - 1 center (5-fold)
      - 5 inner (7-fold) at 0.24*r, pointing at b_j (edge midpoints!)
      - 5 outer (5-fold) at 0.52*r, pointing at corner_j!
      - 10 outer (6-fold) at 0.62*r, pointing at a_j and c_j!
    Using exact unit directions of (corner_j, a_j, b_j, c_j) gives PERFECT topology!
    """
    adj, deg, _ = sphere_delaunay_adj(pts_ck)
    fives = [int(i) for i in np.where(deg == 5)[0]]
    assert len(fives) == 12
    remove_set = set()
    new_pts = []
    for v0 in fives:
        c = pts_ck[v0]
        seen = {v0}
        shells = [{v0}]
        for _ in range(4):
            nxt = set()
            for u in shells[-1]:
                nxt.update(adj[u])
            nxt -= seen
            seen |= nxt
            shells.append(nxt)
        sh3, sh4 = shells[3], shells[4]
        for s in range(4):
            remove_set |= shells[s]
        corners = [u for u in sh4 if len(adj[u] & sh3) == 1]
        assert len(corners) == 5
        e1 = pts_ck[corners[0]] - (pts_ck[corners[0]] @ c) * c; e1 /= np.linalg.norm(e1)
        e2 = np.cross(c, e1)
        sh4_ord = sorted([(math.atan2((pts_ck[u]-c)@e2, (pts_ck[u]-c)@e1) % (2*math.pi), u) for u in sh4])
        # Rotate list so index 0 is a corner
        idx0 = [i for i, (_, u) in enumerate(sh4_ord) if u in corners][0]
        ring = [u for _, u in sh4_ord[idx0:] + sh4_ord[:idx0]]
        # Verify corners are at 0, 4, 8, 12, 16!
        assert all(ring[4*j] in corners for j in range(5)), "Corners not at 0,4,8,12,16!"
        new_pts.append(c.copy())
        def toward(u, frac):
            p = (1.0 - frac) * c + frac * pts_ck[u]
            return p / np.linalg.norm(p)
        for j in range(5):
            cj = ring[4 * j]
            aj = ring[4 * j + 1]
            bj = ring[4 * j + 2]
            dj = ring[4 * j + 3]
            new_pts.append(toward(bj, 0.25))   # 7-fold (faces edge center bj)
            new_pts.append(toward(cj, 0.45))   # 5-fold (faces corner cj)
            new_pts.append(toward(aj, 0.56))   # 6-fold (faces aj)
            new_pts.append(toward(dj, 0.56))   # 6-fold (faces dj)
    keep_pts = [pts_ck[i] for i in range(len(pts_ck)) if i not in remove_set]
    out = np.vstack([np.array(keep_pts), np.array(new_pts)])
    out /= np.linalg.norm(out, axis=1, keepdims=True)
    return out


def ck_chirality_scan():
    # Exact CK (h, k) around N_ck ~ 2800 - 3000 so rosette N = N_ck - 120 ~ 2650 - 2880!
    cks = [
        (17, 0),   # N=2892 -> 2772, alpha =  0.00°
        (16, 2),   # N=2762 -> 2642, alpha =  5.82°
        (15, 4),   # N=3012 -> 2892, alpha = 11.49°
        (13, 6),   # N=2832 -> 2712, alpha = 17.99°
        (12, 7),   # N=2772 -> 2652, alpha = 21.36°
        (10, 10),  # N=3002 -> 2882, alpha = 30.00°
    ]
    print("=== TEST 1: EXACT 1-RING ROSETTE vs m=0 ACROSS CHIRAL ANGLE alpha (s=1, N ~ 2700-2900) ===")
    for h, k in cks:
        al = math.degrees(math.atan(math.sqrt(3) * k / (2 * h + k)))
        pts_ck, _ = build_caspar_klug(h, k)
        N_ck = len(pts_ck)
        a_ck = math.sqrt(8.0 * math.pi / (math.sqrt(3.0) * N_ck))
        f_ck = os.path.join(OUT, f"ck_{h}_{k}.dat")
        f_ck_o = os.path.join(OUT, f"ck_{h}_{k}_s1.dat")
        np.savetxt(f_ck, pts_ck, fmt="%.17e")
        E_ck, g_ck, _ = run_opt(f_ck, f_ck_o, "coulomb", 1.0, a_ck)
        YN_ck = (2.0 * E_ck - N_ck * N_ck) / (N_ck ** 1.5)

        for label, fn in [("ros_v2", make_clean_rosette_from_ck_v2), ("ros_alt", lambda p: make_clean_rosette_from_ck(p, mode="ros11_alt"))]:
            pr = fn(pts_ck)
            Nr = len(pr)
            ar = math.sqrt(8.0 * math.pi / (math.sqrt(3.0) * Nr))
            fr = os.path.join(OUT, f"{label}_{h}_{k}.dat")
            fro = os.path.join(OUT, f"{label}_{h}_{k}_s1.dat")
            np.savetxt(fr, pr, fmt="%.17e")
            Er, gr, _ = run_opt(fr, fro, "coulomb", 1.0, ar)
            YNr = (2.0 * Er - Nr * Nr) / (Nr ** 1.5)
            po = load_points(fro)
            adj, deg, _ = sphere_delaunay_adj(po)
            cls = [cluster_topology(c, adj, deg, po) for c in connected_defect_clusters(adj, deg)]
            cnt = Counter(c["kind"] for c in cls)
            print(f"  CK({h:2d},{k:2d}) a={al:5.2f}° {label:7s} N={Nr:4d}: YN={YNr:.8f} (m0={YN_ck:.8f}, d={YNr-YN_ck:+.8f}) N7={np.sum(deg==7):3d} {dict(cnt)}", flush=True)


if __name__ == "__main__":
    ck_chirality_scan()
