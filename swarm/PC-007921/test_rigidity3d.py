#!/usr/bin/env python3
"""Analytical unit tests for rigidity3d.py."""
import numpy as np
from rigidity3d import analyze_rigidity, check_unilateral_shear_lp

def run_tests():
    L = 20.0
    print("=== TEST 1: Single sticking dimer (2 spheres, 1 sticking contact) ===")
    pos = np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]])
    rad = np.array([1.0, 1.0])
    contacts = np.array([[0, 1, 0, 0, 0, 2]])
    res = analyze_rigidity(pos, rad, L, 0.0, contacts, mode="frictional_true")
    print(f"  D={res['D']} M={res['M']} r={res['rank']} N0={res['N0']} Nss={res['Nss']} s_max={res['s_max']}")
    # 2 spheres with 1 sticking contact: 12 DOFs, 3 constraints -> 9 zero modes (6 RB + 3 ball-joint rotations)
    assert res["rank"] == 3 and res["N0"] == 9 and res["s_max"] == 0, res

    print("=== TEST 2: Triangle of 3 spheres, all sticking ===")
    pos = np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [1.0, np.sqrt(3.0), 0.0]])
    rad = np.array([1.0, 1.0, 1.0])
    contacts = np.array([[0, 1, 0, 0, 0, 2], [1, 2, 0, 0, 0, 2], [0, 2, 0, 0, 0, 2]])
    res = analyze_rigidity(pos, rad, L, 0.0, contacts, mode="frictional_true")
    print(f"  D={res['D']} M={res['M']} r={res['rank']} N0={res['N0']} Nss={res['Nss']} s_max={res['s_max']}")
    # Surprise check: 3 sticking spheres in 3D have D=18, M=9 -> N0=9 (6 RB + 3 internal!)
    # Wait: are any 2 mutually rigid? No, because each sphere can spin along out-of-plane? Wait: let's check!
    assert res["N0"] == 9 and res["Nss"] == 0 and res["s_max"] == 0, res

    print("=== TEST 3: Regular tetrahedron K4, all sticking ===")
    pos = np.array([
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [1.0, np.sqrt(3.0), 0.0],
        [1.0, np.sqrt(3.0)/3.0, 2.0*np.sqrt(2.0/3.0)],
    ])
    rad = np.ones(4)
    contacts = np.array([[i, j, 0, 0, 0, 2] for i in range(4) for j in range(i+1, 4)])
    res = analyze_rigidity(pos, rad, L, 0.0, contacts, mode="frictional_true")
    print(f"  D={res['D']} M={res['M']} r={res['rank']} N0={res['N0']} Nss={res['Nss']} s_max={res['s_max']} f_rig={res['f_rig']}")
    # 4*6=24 DOFs, 6*3=18 constraints -> 6 RB modes EXACTLY!
    assert res["rank"] == 18 and res["N0"] == 6 and res["Nss"] == 0 and res["s_max"] == 4, res

    print("=== TEST 4: Tetrahedron K4 with finite OVERLAP (ell_i+ell_j = d_ij check) ===")
    pos_ov = pos * 0.98  # 2% overlap!
    res_ov = analyze_rigidity(pos_ov, rad, L, 0.0, contacts, mode="frictional_true")
    print(f"  D={res_ov['D']} M={res_ov['M']} r={res_ov['rank']} N0={res_ov['N0']} sv_gap={res_ov['min_sv_gap_at_tau']:.2e} s_max={res_ov['s_max']}")
    assert res_ov["rank"] == 18 and res_ov["N0"] == 6 and res_ov["s_max"] == 4, res_ov

    print("=== TEST 5: Tetrahedron K4 with 1 SLIDING contact (1 normal, not 3) ===")
    contacts_sl = contacts.copy()
    contacts_sl[0, 5] = 3  # sliding
    res_sl = analyze_rigidity(pos, rad, L, 0.0, contacts_sl, mode="frictional_true")
    res_as = analyze_rigidity(pos, rad, L, 0.0, contacts_sl, mode="frictional_all_stick")
    print(f"  true: M={res_sl['M']} r={res_sl['rank']} N0={res_sl['N0']} s_max={res_sl['s_max']}")
    print(f"  all_stick: M={res_as['M']} r={res_as['rank']} N0={res_as['N0']} s_max={res_as['s_max']}")
    assert res_sl["N0"] == 8 and res_sl["s_max"] == 0 and res_as["N0"] == 6 and res_as["s_max"] == 4

    print("=== TEST 6: Bidisperse tetrahedron (unequal radii a_i != a_j) ===")
    rad_bi = np.array([1.0, 1.4, 1.0, 1.4])
    # Exact touching positions for unequal radii
    d01 = rad_bi[0] + rad_bi[1]
    d02 = rad_bi[0] + rad_bi[2]
    d12 = rad_bi[1] + rad_bi[2]
    x2 = (d02**2 + d01**2 - d12**2) / (2 * d01)
    y2 = np.sqrt(d02**2 - x2**2)
    p0, p1, p2 = np.array([0.,0.,0.]), np.array([d01,0.,0.]), np.array([x2,y2,0.])
    d03, d13, d23 = rad_bi[0]+rad_bi[3], rad_bi[1]+rad_bi[3], rad_bi[2]+rad_bi[3]
    x3 = (d03**2 + d01**2 - d13**2) / (2 * d01)
    y3 = (d03**2 + x2**2 + y2**2 - d23**2 - 2*x2*x3) / (2 * y2)
    z3 = np.sqrt(d03**2 - x3**2 - y3**2)
    pos_bi = np.array([p0, p1, p2, [x3, y3, z3]])
    res_bi = analyze_rigidity(pos_bi, rad_bi, L, 0.0, contacts, mode="frictional_true")
    print(f"  r={res_bi['rank']} N0={res_bi['N0']} s_max={res_bi['s_max']} max_rig={res_bi['max_edge_rig']:.2e}")
    assert res_bi["rank"] == 18 and res_bi["N0"] == 6 and res_bi["s_max"] == 4

    print("=== TEST 7: Octahedron (6 spheres, 12 sticking contacts, 1D-overconstrained) ===")
    s2 = np.sqrt(2.0)
    pos_oct = np.array([[s2,0,0],[-s2,0,0],[0,s2,0],[0,-s2,0],[0,0,s2],[0,0,-s2]])
    c_oct = []
    for i in range(6):
        for j in range(i+1, 6):
            if abs(np.linalg.norm(pos_oct[i] - pos_oct[j]) - 2.0) < 1e-9:
                c_oct.append([i, j, 0, 0, 0, 2])
    c_oct = np.array(c_oct)
    res_oct = analyze_rigidity(pos_oct, np.ones(6), L, 0.0, c_oct, mode="frictional_true")
    # D=36, M=36 -> 6 RB modes => Nss = 6!
    print(f"  D={res_oct['D']} M={res_oct['M']} r={res_oct['rank']} N0={res_oct['N0']} Nss={res_oct['Nss']} s_max={res_oct['s_max']}")
    assert res_oct["rank"] == 30 and res_oct["N0"] == 6 and res_oct["Nss"] == 6 and res_oct["s_max"] == 6

    print("=== TEST 8: Periodic rigid y-pillar (wraps y ONLY) — MUST NOT block simple shear! ===")
    # 2x2x1-style stack wrapping along y with a stiffened triangulated column
    Lp = 4.0
    pos_p = np.array([
        [0.0, 0.0, 0.0],
        [1.5, 0.0, 0.0],
        [0.75, 2.0, 0.0],
        [0.75, 2.0, 1.3],
    ])
    # Contacts forming a rigid tetrahedron wrapping across y (+1 image)
    c_p = np.array([
        [0, 1, 0, 0, 0, 2],
        [0, 2, 0, 0, 0, 2],
        [1, 2, 0, 0, 0, 2],
        [0, 3, 0, 0, 0, 2],
        [1, 3, 0, 0, 0, 2],
        [2, 3, 0, 0, 0, 2],
        [2, 0, 0, 1, 0, 2],
        [2, 1, 0, 1, 0, 2],
        [3, 0, 0, 1, 0, 2],
        [3, 1, 0, 1, 0, 2],
    ])
    res_p = analyze_rigidity(pos_p, np.ones(4), Lp, 0.0, c_p, mode="frictional_true")
    print(f"  N0={res_p['N0']} s_max={res_p['s_max']} wy={res_p['spans_y']} wx={res_p['spans_x']} shear_blocked={res_p['shear_blocked']} rel_perp={res_p['shear_rel_perp']:.2e}")
    # Wait: a 3D y-pillar can spin around y (4 modes: 3 trans + 1 spin around y) AND tilt around z under shear!
    assert res_p["spans_y"] and not res_p["spans_x"] and not res_p["shear_blocked"]

    print("=== TEST 9: Periodic 2D xy-sheet (wraps x AND y) — MUST block simple shear! ===")
    Lxy = 4.0
    pos_xy = np.array([
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [0.0, 2.0, 0.0],
        [2.0, 2.0, 0.0],
        [1.0, 1.0, 1.2],
    ])
    c_xy = np.array([
        [0, 1, 0, 0, 0, 2], [1, 0, 1, 0, 0, 2],
        [2, 3, 0, 0, 0, 2], [3, 2, 1, 0, 0, 2],
        [0, 2, 0, 0, 0, 2], [2, 0, 0, 1, 0, 2],
        [1, 3, 0, 0, 0, 2], [3, 1, 0, 1, 0, 2],
        [0, 3, 0, 0, 0, 2],  # diagonal
        [4, 0, 0, 0, 0, 2], [4, 1, 0, 0, 0, 2], [4, 2, 0, 0, 0, 2], [4, 3, 0, 0, 0, 2],
        # Also tie diagonally across x,y wraps
        [1, 2, 1, 0, 0, 2], [2, 1, 0, 1, 0, 2],
    ])
    res_xy = analyze_rigidity(pos_xy, np.ones(5), Lxy, 0.0, c_xy, mode="frictional_true")
    print(f"  N0={res_xy['N0']} s_max={res_xy['s_max']} wxy={res_xy['spans_xy']} shear_blocked={res_xy['shear_blocked']} rel_perp={res_xy['shear_rel_perp']:.2e}")
    assert res_xy["N0"] == 3 and res_xy["s_max"] == 5 and res_xy["spans_xy"] and res_xy["shear_blocked"]

    print("=== TEST 10: Periodic yz-sheet (wraps y AND z, NOT x) — MUST NOT block simple shear! ===")
    pos_yz = pos_xy[:, [2, 1, 0]].copy()
    c_yz = np.array([[i, j, mz, my, mx, st] for i, j, mx, my, mz, st in c_xy])
    res_yz = analyze_rigidity(pos_yz, np.ones(5), Lxy, 0.0, c_yz, mode="frictional_true")
    print(f"  N0={res_yz['N0']} s_max={res_yz['s_max']} wy={res_yz['spans_y']} wz={res_yz['spans_z']} wx={res_yz['spans_x']} shear_blocked={res_yz['shear_blocked']} rel_perp={res_yz['shear_rel_perp']:.2e}")
    assert res_yz["spans_y"] and res_yz["spans_z"] and not res_yz["spans_x"] and not res_yz["shear_blocked"]

    print("=== TEST 11: Unilateral Coulomb LP sign check on 2D-like diagonal compressive crystal ===")
    # Simple 2-particle periodic lattice with diagonal compressive bond along (-1, +1, 0) carrying positive sigma_xy!
    # r_ij = pos[1]-pos[0] + shift. For m_y=1, m_x=-1: shift=(-2,2,0).
    Lp2 = 2.0
    pos_l = np.array([[0.0, 0.0, 0.0]])
    c_l = np.array([
        [0, 0, -1, 1, 0, 2],  # diagonal compressive along (-1, 1, 0) -> resists positive shear!
        [0, 0,  1, 1, 0, 2],  # diagonal along (+1, 1, 0)
    ])
    # Wait: single particle with 2 periodic bonds is balanced in force and torque!
    # Positive sigma_xy = -(1/V) f^T c_gamma > 0 => target_shear = -1.0 (if using unflipped c_gamma)
    lp_pos = check_unilateral_shear_lp(pos_l, np.array([1.0]), Lp2, 0.0, c_l, mu=1.0, target_shear=-1.0)
    lp_neg = check_unilateral_shear_lp(pos_l, np.array([1.0]), Lp2, 0.0, c_l, mu=1.0, target_shear=+1.0)
    print(f"  lp(sigma_xy>0)={lp_pos['feasible']} sum_fn={lp_pos.get('sum_fn')} | lp(sigma_xy<0)={lp_neg['feasible']} sum_fn={lp_neg.get('sum_fn')}")
    # Drop the (+1,1,0) bond: only (-1,1,0) left -> can ONLY support sigma_xy > 0 (compressive), NOT sigma_xy < 0!
    c_l1 = np.array([[0, 0, -1, 1, 0, 2]])
    lp1_pos = check_unilateral_shear_lp(pos_l, np.array([1.0]), Lp2, 0.0, c_l1, mu=0.5, target_shear=-1.0)
    lp1_neg = check_unilateral_shear_lp(pos_l, np.array([1.0]), Lp2, 0.0, c_l1, mu=0.5, target_shear=+1.0)
    print(f"  single (-1,1) bond: lp(sigma_xy>0)={lp1_pos['feasible']} | lp(sigma_xy<0)={lp1_neg['feasible']}")
    assert lp1_pos["feasible"] and not lp1_neg["feasible"], (lp1_pos, lp1_neg)

    print("=== TEST 12: Periodic rigid y-pillar WITH non-rigid base & non-adjacent rigid pair check ===")
    # Two rigid K4 tetrahedra linked by a single sticking hinge -> NOT mutually rigid!
    p_hinge = np.vstack([pos, pos[1:] + np.array([4.0, 0.0, 0.0])])
    # Connect node 1 of first K4 to nodes 4,5,6? Better: share node 1 as a ball joint.
    pos_2k4 = np.vstack([pos, pos[1:] + np.array([4.0, 0.0, 0.0])])
    # Shift second K4 so its apex touches node 1 (at (2,0,0))
    pos_2 = pos.copy()
    pos_2[0] = pos[1]  # shared vertex 1
    pos_2k4 = np.vstack([pos, pos[1:] - pos[0] + pos[1]])  # oops node 1 stays at (2,0,0), make second K4 extend +x
    pos_b = np.array([
        [4.0, 0.0, 0.0],
        [3.0, np.sqrt(3.0), 0.0],
        [3.0, np.sqrt(3.0)/3.0, 2.0*np.sqrt(2.0/3.0)],
    ])
    pos_2k4 = np.vstack([pos, pos_b])
    c_2k4 = list(contacts)
    b_idx = [1, 4, 5, 6]
    for a in range(4):
        for b in range(a+1, 4):
            c_2k4.append([b_idx[a], b_idx[b], 0, 0, 0, 2])
    res_2k4 = analyze_rigidity(pos_2k4, np.ones(7), 30.0, 0.0, np.array(c_2k4), mode="frictional_true", open_bc="all")
    print(f"  2 K4 sharing vertex 1: N0={res_2k4['N0']} n_clusters={res_2k4['n_clusters']} sizes={[c['size'] for c in res_2k4['clusters']]}")
    # Node 1 belongs to BOTH K4s in reality, so edge-UF might merge them unless we partition EDGES (not vertices!)
    # Check!! If 2 K4 share vertex 1, node 1 has 0 relative rotation with K4_A? NO! Wait: node 1 CANNOT have the same
    # rotation as BOTH K4_A and K4_B if K4_B rotates relative to K4_A! Because contacts are STICKING, node 1 IS rigidly
    # attached to K4_A AND to K4_B, so K4_A and K4_B MUST rotate together -> ALL 7 spheres form ONE rigid body!
    assert res_2k4["N0"] == 6 and res_2k4["s_max"] == 7, res_2k4

    print("ALL 12 ANALYTICAL TESTS PASSED!")

if __name__ == "__main__":
    run_tests()
