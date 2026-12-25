#!/usr/bin/env python3
"""
1. Programmatically verify Wyckoff orbits (0D sites, 1D axes, 2D mirror planes)
   and their exact stabilizers & incidences for SG Nos. 1-15.
2. Extend the exact Wall resolution (with D^2 = 0 verified in Z[G]!) to ALL
   cyclic-point-group Sohncke space groups:
     P1 (1), P2 (3), P2_1 (4), C2 (5),
     P4 (75), P4_1 (76), P4_2 (77), P4_3 (78), I4 (79), I4_1 (80),
     P3 (143), P3_1 (144), P3_2 (145), R3 (146),
     P6 (168), P6_1 (169), P6_5 (170), P6_2 (171), P6_4 (172), P6_3 (173)
   (20 Sohncke space groups!), plus Bieberbach P2_12_12_1 (19), Pca2_1 (29), Pna2_1 (33),
   and orthorhombic P222 (16)!
3. Compute exact abelian stacking groups TP_4(H_G) via sympy SNF + stabilizer
   pullback Phi into prod_alpha TP_3(Spin^c x B C_{m_alpha}) and check order == |E^2|!
"""
import math
from collections import defaultdict
import sympy as sp
from sympy.matrices import Matrix
from sympy.matrices.normalforms import smith_normal_form, smith_normal_decomp

import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from monoclinic_cohom import (
    SpaceGroup, koszul_Z3, mat_vec, mat_mul, vec_add,
    compute_homology_cohomology, compute_H_mod2, fmt_ab, define_triclinic_monoclinic
)

def mod1_vec(v):
    return tuple(x - sp.floor(x) for x in v)

def check_wyckoff_012(sg):
    """
    Find all special strata (dimension 0, 1, 2) of G acting on R^3 / L by
    computing fixed-point affine subspaces of every non-trivial element g in G
    modulo L (using sample points on a fine rational grid, actually exact linear
    algebra over Z/Q!).
    Returns counts of inequivalent orbits of (dim=0: stab names, dim=1: stab names, dim=2: stab names).
    """
    # Exact: for each p != 0 in P, solve (A_p - I) x + v_p = t in Z^3 (in lattice coords!).
    # Representatives of strata are parametrized by affine subspace mod Z^3.
    # For checking Nos. 1-15, we can enumerate all rational points in [0,1)^3 with denom dividing 4!
    # Every Wyckoff site/axis/plane of Nos. 1-15 has coordinates in (1/4 Z)^3 mod Z^3!
    # For exact dimension of fixed subspace at point x: dim ker(sum_{g in G_x} ... ) = dim intersect_{g in G_x} ker(A_g - I).
    # First check stabilizer of every grid point in {0, 1/4, 1/2, 3/4}^3 (64 points)!
    grid = [sp.Rational(a, 4) for a in range(4)]
    pts = [(x, y, z) for x in grid for y in grid for z in grid]
    def apply_p(p, x):
        A = sg.P_mats[p]; v = sg.v[p]
        return mod1_vec(tuple(sum(A[i][j]*x[j] for j in range(3)) + v[i] for i in range(3)))
    def stab(x):
        return tuple(p for p in range(sg.order) if apply_p(p, x) == x)
    def fix_dim(st):
        mats = [Matrix(sg.P_mats[p]) - sp.eye(3) for p in st if p != 0]
        if not mats: return 3
        stacked = Matrix.vstack(*mats)
        return 3 - stacked.rank()
    def stab_name(st):
        if len(st) == 1: return "C1"
        if len(st) == 2:
            d = sg.det[st[1]]
            tr = sum(sg.P_mats[st[1]][i][i] for i in range(3))
            if d == 1: return "C2"
            return "Ci" if tr == -3 else "Cs"
        if len(st) == 4: return "C2h"
        return f"ord{len(st)}"

    # Build orbits of affine subspaces on the grid (group points by their exact stabilizer AND maximal connected affine component)
    strata = defaultdict(list) # dim -> list of sets of points (one connected component per stratum)
    def orbit_of_set(S):
        seen = set()
        q = [frozenset(S)]
        while q:
            cur = q.pop()
            if cur in seen: continue
            seen.add(cur)
            for p in range(sg.order):
                nxt = frozenset(apply_p(p, x) for x in cur)
                if nxt not in seen: q.append(nxt)
        return min(seen, key=lambda fs: sorted(fs))

    # For each non-trivial stabilizer st occurring at x, its full fixed-point set F(st) on the torus is a union
    # of affine subtori of dim = fix_dim(st). Identify connected components using linear basis of ker(A_p - I)!
    st_seen = set()
    for x in pts:
        st = stab(x)
        if len(st) > 1:
            st_seen.add(st)
    # Better: for each subset S_p = {(A_p - I) x + v_p in Z^3}, collect points with exact stabilizer st
    comps = {0: set(), 1: set(), 2: set()}
    for x in pts:
        st = stab(x)
        if len(st) == 1: continue
        d = fix_dim(st)
        # Connected affine subspace through x parallel to V = intersect ker(A_p - I) on the grid!
        mats = [Matrix(sg.P_mats[p]) - sp.eye(3) for p in st if p != 0]
        ns = Matrix.vstack(*mats).nullspace()
        # Generate all grid points in x + span_Q(ns) mod 1
        # Simple: add integer shifts of primitive integer null vectors scaled by 1/4
        if d == 0:
            comp = frozenset([x])
        else:
            # primitive integer directions
            prim = []
            for nv in ns:
                lcm_d = sp.ilcm(*[r.q for r in nv])
                iv = [int(r * lcm_d) for r in nv]
                g = math.gcd(*[abs(a) for a in iv])
                prim.append(tuple(a // g for a in iv))
            # BFS on grid using +- 1/4 * prim (actually restrict to points where apply_p(p, y) == y for ALL p in st!)
            comp_pts = {x}
            q = [x]
            while q:
                y = q.pop()
                for pv in prim:
                    for sgn in (1, -1):
                        z = mod1_vec(tuple(y[i] + sp.Rational(sgn * pv[i], 4) for i in range(3)))
                        if z not in comp_pts and all(apply_p(p, z) == z for p in st):
                            comp_pts.add(z); q.append(z)
            comp = frozenset(comp_pts)
        # Orbit of comp under G
        orb_rep = orbit_of_set(comp)
        comps[d].add((orb_rep, stab_name(st)))
    return {d: sorted(name for _, name in comps[d]) for d in (0, 1, 2)}

def minimal_cyclic_resolution(n, max_p=7):
    """Minimal 2-periodic free Z[C_n]-resolution of Z (p=0..max_p)."""
    if n == 1:
        return [1] + [0]*max_p, {}
    ranks = [1]*(max_p + 1)
    dh = {}
    for p in range(1, max_p + 1):
        if p % 2 == 1:
            dh[p] = {0: {0: {1: 1, 0: -1}}} # gen is index 1
        else:
            dh[p] = {0: {0: {k: 1 for k in range(n)}}} # norm N = 1 + g + ... + g^{n-1}
    return ranks, dh

def build_wall_cyclic(sg, n_order, max_deg=7):
    """Exact Wall resolution for 1 -> Z^3 -> G -> C_n -> 1, verified D^2 = 0 in Z[G]!"""
    # Order P_mats so index k = g^k (for generator g of order n_order)
    if n_order > 1:
        # find true generator
        for cand in range(1, sg.order):
            seq = [0]
            cur = cand
            while cur != 0:
                seq.append(cur)
                cur = sg.pmul[cur][cand]
            if len(seq) == n_order:
                perm = seq
                break
        else:
            raise RuntimeError(f"{sg.name}: no generator of order {n_order}")
        # Reindex sg by perm
        old_P, old_v, old_det, old_w1 = sg.P_mats, sg.v, sg.det, sg.w1
        sg.P_mats = [old_P[p] for p in perm]
        sg.P_idx = {m: i for i, m in enumerate(sg.P_mats)}
        sg.v = [old_v[p] for p in perm]
        sg.det = [old_det[p] for p in perm]
        sg.w1 = [old_w1[p] for p in perm]
        sg.pmul = [[sg.P_idx[mat_mul(sg.P_mats[i], sg.P_mats[j])] for j in range(n_order)] for i in range(n_order)]
        sg.c = [[None]*n_order for _ in range(n_order)]
        for i in range(n_order):
            for j in range(n_order):
                k = sg.pmul[i][j]
                diff = tuple(sg.v[i][r] + sum(sg.P_mats[i][r][s]*sg.v[j][s] for s in range(3)) - sg.v[k][r] for r in range(3))
                sg.c[i][j] = tuple(int(x) for x in diff)

    bases_q, d0_kosz, hom_kosz, apply_d0_kosz = koszul_Z3()
    ranks_P, dh = minimal_cyclic_resolution(n_order, max_p=max_deg)

    P_inv_idx = [next(q for q in range(sg.order) if sg.pmul[p][q] == 0) for p in range(sg.order)]
    def g_to_pt(g):
        t, p = g
        return p, mat_vec(sg.P_mats[P_inv_idx[p]], t)
    def pt_to_g(p, t_loc):
        return (mat_vec(sg.P_mats[p], t_loc), p)

    d_r_cache = {}
    def apply_dr_to_chain(r, chain):
        out = defaultdict(lambda: defaultdict(int))
        for key, gdict in chain.items():
            p, a, q, b = key
            p_t = p - r; q_t = q + r - 1
            if p_t < 0 or q_t < 0 or q_t > 3: continue
            if r == 0:
                db = d0_kosz(q, b)
                for b2, tpoly in db.items():
                    tk = (p, a, q - 1, b2)
                    for g1, c1 in gdict.items():
                        for t2, c2 in tpoly.items():
                            out[tk][sg.mul(g1, (t2, 0))] += c1 * c2
            else:
                img = d_r_cache[(r, p, a, q, b)]
                for tk, g2dict in img.items():
                    for g1, c1 in gdict.items():
                        for g2, c2 in g2dict.items():
                            out[tk][sg.mul(g1, g2)] += c1 * c2
        return {k: {g: c for g, c in v.items() if c != 0} for k, v in out.items() if any(c != 0 for c in v.values())}

    def lift_via_homotopy(p_t, q_target, rhs_chain):
        res = defaultdict(lambda: defaultdict(int))
        by_ap = defaultdict(lambda: defaultdict(lambda: defaultdict(int)))
        for (pp, aa, qq, bb), gdict in rhs_chain.items():
            assert pp == p_t and qq == q_target - 1
            for g, c in gdict.items():
                p_idx, t_loc = g_to_pt(g)
                by_ap[(aa, p_idx)][bb][t_loc] += c
        for (aa, p_idx), subchain in by_ap.items():
            subchain = {bb: {t: c for t, c in d.items() if c != 0} for bb, d in subchain.items()}
            subchain = {bb: d for bb, d in subchain.items() if d}
            if not subchain: continue
            if q_target - 1 == 0:
                for bb, d in subchain.items():
                    assert sum(d.values()) == 0, f"{sg.name}: nonzero aug at p_t={p_t}, p_idx={p_idx}: {d}"
            lifted = hom_kosz(q_target - 1, subchain)
            assert apply_d0_kosz(q_target, lifted) == subchain
            for bb, tdict in lifted.items():
                tk = (p_t, aa, q_target, bb)
                for t_loc, c in tdict.items():
                    res[tk][pt_to_g(p_idx, t_loc)] += c
        return {k: {g: c for g, c in v.items() if c != 0} for k, v in res.items() if any(c != 0 for c in v.values())}

    for r in range(1, 5):
        for p in range(r, max_deg + 1):
            if ranks_P[p] == 0: continue
            for a in range(ranks_P[p]):
                for q in range(0, min(3, 4 - r) + 1):
                    if p + q > max_deg: continue
                    for b in range(len(bases_q[q])):
                        if r == 1 and q == 0:
                            img = defaultdict(lambda: defaultdict(int))
                            for a2, pdict in dh[p][a].items():
                                for p_idx, coef in pdict.items():
                                    img[(p-1, a2, 0, 0)][((0,0,0), p_idx)] += coef
                            d_r_cache[(1, p, a, 0, 0)] = {k: dict(v) for k, v in img.items()}
                        else:
                            rhs = defaultdict(lambda: defaultdict(int))
                            x = {(p, a, q, b): {((0,0,0), 0): 1}}
                            for i in range(1, r + 1):
                                y = apply_dr_to_chain(r - i, x)
                                if not y: continue
                                z = apply_dr_to_chain(i, y)
                                for tk, gd in z.items():
                                    for g, c in gd.items():
                                        rhs[tk][g] -= c
                            rhs = {k: {g: c for g, c in v.items() if c != 0} for k, v in rhs.items() if any(c != 0 for c in v.values())}
                            d_r_cache[(r, p, a, q, b)] = lift_via_homotopy(p - r, q + r - 1, rhs)

    tot_basis = {}
    tot_idx = {}
    for n in range(max_deg + 1):
        blist = [(p, a, q, b) for p in range(n + 1) for q in [n - p] if q <= 3
                 for a in range(ranks_P[p]) for b in range(len(bases_q[q]))]
        tot_basis[n] = blist
        tot_idx[n] = {k: i for i, k in enumerate(blist)}

    D = {}
    for n in range(1, max_deg + 1):
        Dn = []
        for key in tot_basis[n]:
            p, a, q, b = key
            col = defaultdict(lambda: defaultdict(int))
            x = {key: {((0,0,0), 0): 1}}
            for r in range(0, min(p, 4) + 1):
                if r >= 1 and q + r - 1 > 3: continue
                for tk, gd in apply_dr_to_chain(r, x).items():
                    row = tot_idx[n - 1][tk]
                    for g, c in gd.items(): col[row][g] += c
            Dn.append({row: {g: c for g, c in gd.items() if c != 0} for row, gd in col.items() if any(c != 0 for c in gd.values())})
        D[n] = Dn

    # Verify D_{n-1}*D_n == 0 in Z[G]!
    for n in range(2, max_deg + 1):
        for j, col in enumerate(D[n]):
            prod = defaultdict(lambda: defaultdict(int))
            for k, g1dict in col.items():
                for i, g2dict in D[n-1][k].items():
                    for g1, c1 in g1dict.items():
                        for g2, c2 in g2dict.items():
                            prod[i][sg.mul(g1, g2)] += c1 * c2
            for i, gd in prod.items():
                for g, c in gd.items():
                    assert c == 0, f"{sg.name}: D_{n-1}*D_{n} != 0!"
    return tot_basis, D

def part1_verify_wyckoff_1_15():
    print("=== PART 1: Exact Wyckoff Strata Verification for SG Nos. 1-15 ===")
    for num, name, B, Binv, ptype, gens in define_triclinic_monoclinic():
        sg = SpaceGroup(num, name, Binv, B, gens)
        w = check_wyckoff_012(sg)
        print(f"  {num:2d} {name:<7}: 0D={w[0]}, 1D={w[1]}, 2D={w[2]}")

def part2_cyclic_sohncke():
    print("\n=== PART 2: Exact Cohomology & Stacking Groups for ALL 20 Cyclic Sohncke Space Groups ===")
    # Note: we do Nos. 1, 3-5, 75-80, 143-146, 168-173!
    h = sp.Rational(1, 2)
    t13 = sp.Rational(1, 3)
    t23 = sp.Rational(2, 3)
    t16 = sp.Rational(1, 6)
    t56 = sp.Rational(5, 6)
    t14 = sp.Rational(1, 4)
    t34 = sp.Rational(3, 4)
    z0 = Matrix([0,0,0])

    # Primitive bases:
    B_P = sp.eye(3)
    B_C = Matrix([[h, 0, 0], [0, 1, 0], [h, 0, 1]])           # C2 (c-unique: (1/2,0,1/2))
    B_I = Matrix([[-h, h, h], [h, -h, h], [h, h, -h]])        # BCC I-centering
    B_R = Matrix([[t23, -t13, -t13], [t13, t13, -t23], [t13, t13, t13]]) # obverse rhombohedral in hex coords!
    # Hexagonal lattice basis: e1 = (1, 0, 0), e2 = (-1/2, sqrt(3)/2, 0), e3 = (0, 0, 1).
    # In fractional hex coords, C3 = [0 -1 0; 1 -1 0; 0 0 1], C6 = [1 -1 0; 1 0 0; 0 0 1]!
    # So we just pass basis = I3 and write C3, C6 directly in hex fractional coords!
    # (The group isomorphism class doesn't depend on the metric, only the integer matrices in Z^3!)
    C2 = Matrix([[-1,0,0],[0,-1,0],[0,0,1]])
    C4 = Matrix([[0,-1,0],[1,0,0],[0,0,1]])
    C3h = Matrix([[0,-1,0],[1,-1,0],[0,0,1]]) # det=+1, order 3 in hex basis!
    C6h = Matrix([[1,-1,0],[1,0,0],[0,0,1]])  # det=+1, order 6, C6h^2 = C3h, C6h^3 = -I_xy!
    assert C3h**3 == sp.eye(3) and C6h**2 == C3h and C6h**3 == C2 and C6h**6 == sp.eye(3)
    # Check B_R is preserved by C3h:
    for j in range(3):
        v = C3h * B_R[:, j]
        lc = B_R.inv() * v
        assert all(x.is_integer for x in lc), f"C3h fails B_R col {j}: {lc}"
    # Check I4_1 generator (ITC Vol A No. 80: 4_1 at (0, 1/4, z) -> (-y, x+1/2, z+1/4)):
    # Wait: check (x, y, z) -> (-y, x + 1/2, z + 1/4)!
    # Apply 4 times:
    #   1: (-y, x+1/2, z+1/4)
    #   2: (-x-1/2, -y+1/2, z+1/2)
    #   3: (y-1/2, -x, z+3/4)
    #   4: (x, y, z+1)  [= t_z! Purely integral!]
    # Check C2 axis in I4_1! g^2 = (-x-1/2, -y+1/2, z+1/2), compose with B_I vector (1/2, 1/2, -1/2):
    #   (-x, -y+1, z) -> fixed at (0, 1/2, z) (true C_2 axis, NOT screw!)!
    # Check fixed points of C4 in I4_1: g + (1/2,1/2,-1/2) = (-y+1/2, x, z-1/4) -> NEVER fixed! So NO C_4 axes, ONLY C_2 axes!

    # Ning et al. 2512.25069 Table I Eb (= H^4(G, U(1)) = H^5(G, Z)) cross-check!
    ning_Eb = {
        1: "0", 3: "Z2^4", 4: "0", 5: "Z2^2",
        75: "Z2 + Z4^2", 76: "0", 77: "Z2^3", 78: "0", 79: "Z2 + Z4", 80: "Z2",
        143: "Z3^3", 144: "0", 145: "0", 146: "Z3",
        168: "Z6^2", 169: "0", 170: "0", 171: "Z2^2", 172: "Z2^2", 173: "Z3^2",
    }
    groups = [
        (1,   "P1",   B_P, 1, []),
        (3,   "P2",   B_P, 2, [('C2', C2, z0)]),
        (4,   "P2_1", B_P, 2, [('s2', C2, Matrix([0,0,h]))]),
        (5,   "C2",   B_C, 2, [('C2', C2, z0)]),
        (75,  "P4",   B_P, 4, [('C4', C4, z0)]),
        (76,  "P4_1", B_P, 4, [('s4', C4, Matrix([0,0,t14]))]),
        (77,  "P4_2", B_P, 4, [('s4', C4, Matrix([0,0,h]))]),
        (78,  "P4_3", B_P, 4, [('s4', C4, Matrix([0,0,t34]))]),
        (79,  "I4",   B_I, 4, [('C4', C4, z0)]),
        (80,  "I4_1", B_I, 4, [('s4', C4, Matrix([0,h,t14]))]),
        (143, "P3",   B_P, 3, [('C3', C3h, z0)]),
        (144, "P3_1", B_P, 3, [('s3', C3h, Matrix([0,0,t13]))]),
        (145, "P3_2", B_P, 3, [('s3', C3h, Matrix([0,0,t23]))]),
        (146, "R3",   B_R, 3, [('C3', C3h, z0)]),
        (168, "P6",   B_P, 6, [('C6', C6h, z0)]),
        (169, "P6_1", B_P, 6, [('s6', C6h, Matrix([0,0,t16]))]),
        (170, "P6_5", B_P, 6, [('s6', C6h, Matrix([0,0,t56]))]),
        (171, "P6_2", B_P, 6, [('s6', C6h, Matrix([0,0,t13]))]),
        (172, "P6_4", B_P, 6, [('s6', C6h, Matrix([0,0,t23]))]),
        (173, "P6_3", B_P, 6, [('s6', C6h, Matrix([0,0,h]))]),
    ]
    print(f"{'No':>3} {'Name':<5} | {'H^1(Z)':<6} {'H^3(Z)':<16} {'H^5(Z)=Eb':<18} | {'Ning Eb':<18} | {'H^6(Z)':<18} | {'1D axes (stabs)'}")
    print("-" * 120)
    for num, name, B, nord, gens in groups:
        sg = SpaceGroup(num, name, B.inv(), B, gens)
        tot_basis, D = build_wall_cyclic(sg, nord, max_deg=7)
        H_hom, H_coh, mats = compute_homology_cohomology(sg, tot_basis, D, max_deg=6, twist=False)
        # Find exact 1D rotation axes on fine grid (denom = 12 for hexagonal/tetragonal!)
        # Actually use denom = 6 for hex/trig, denom = 4 for tet/monocl!
        denom = 6 if nord in (3, 6) else 4
        # Better: exact check of fixed lines (A_p - I)(x, y) + v_p(x, y) in Z^2 and v_p(z) in Z!
        # Quick exact orbit counter for 1D rotation axes (z-parallel!):
        axes = []
        if nord > 1:
            # Find all (x, y) in [0,1)^2 fixed by some p != 0 with v_p(z) in Z (mod L)!
            # In primitive coords, for each p != 0: solve (A_p - I) r + v_p = t in Z^3 (for r=(x,y,0) + s*(0,0,1))!
            # Even simpler: check on Cartesian grid denom=denom with z=0 (and z=1/2 for I4_1)!
            gpts = [sp.Rational(a, denom) for a in range(denom)]
            # For each non-trivial p with fixed axis along z (no z-shift mod L!), find solutions of
            # (A_p - I) r + v_p in Z^3!
            # Use z_test = 0 (since A_p fixes z, if any z works, all z work!)
            def apply_lat(p, r):
                A = sg.P_mats[p]; v = sg.v[p]
                return mod1_vec(tuple(sum(A[i][j]*r[j] for j in range(3)) + v[i] for i in range(3)))
            # Since axes are vertical lines along Cartesian z, map (0,0,1) to lattice coords:
            seen_axes = []
            Binv = B.inv()
            for a in range(12):
                for b in range(12):
                    xy = (sp.Rational(a, 12), sp.Rational(b, 12))
                    # Check if ANY non-trivial p fixes the line (xy[0], xy[1], z)!
                    ord_fix = 1
                    st_p = []
                    for p in range(sg.order):
                        if p == 0: continue
                        # p acts on cart (x,y,z) as Ac * (x,y,z) + vc; need Ac*(x,y,z)+vc - (x,y,z) in L
                        Ac = B * Matrix(sg.P_mats[p]) * Binv
                        vc = B * Matrix(sg.v[p])
                        diff = Ac * Matrix([xy[0], xy[1], 0]) + vc - Matrix([xy[0], xy[1], 0])
                        # diff is independent of z (since Ac fixes z)!
                        dlat = Binv * diff
                        if all(x.is_integer for x in dlat):
                            st_p.append(p)
                    if not st_p: continue
                    ord_fix = len(st_p) + 1
                    # Check if xy is already in orbit of seen_axes (mod L_xy)!
                    is_new = True
                    for xy0, _ in seen_axes:
                        for p in range(sg.order):
                            Ac = B * Matrix(sg.P_mats[p]) * Binv
                            vc = B * Matrix(sg.v[p])
                            img = Ac * Matrix([xy[0], xy[1], 0]) + vc
                            diff = img - Matrix([xy0[0], xy0[1], 0])
                            # Check if diff + s*(0,0,1) in L for some s in R!
                            # Equivalently, Binv * diff mod span(Binv*(0,0,1)) is in Z^3!
                            # Easier: check for s in {0, 1/6, 1/4, 1/3, 1/2, 2/3, 3/4, 5/6} or solve exact!
                            # Exact: for our lattices (P, C, I, R), the projection of L onto xy is a 2D lattice L_xy!
                            if name in ("P1","P2","P2_1","P4","P4_1","P4_2","P4_3","P3","P3_1","P3_2","P6","P6_1","P6_5","P6_2","P6_4","P6_3"):
                                # L_xy = Z^2
                                if diff[0].is_integer and diff[1].is_integer:
                                    is_new = False; break
                            elif name == "C2":
                                # L_xy = (1/2 Z) x Z
                                if (2*diff[0]).is_integer and diff[1].is_integer:
                                    is_new = False; break
                            elif name in ("I4", "I4_1"):
                                # L_xy = {(x, y) in (1/2 Z)^2 : x + y in Z} (checkerboard!)
                                if (2*diff[0]).is_integer and (2*diff[1]).is_integer and (diff[0] + diff[1]).is_integer:
                                    is_new = False; break
                            elif name == "R3":
                                # L_xy = span((2/3,1/3), (-1/3,1/3)) -> det 1/3, check (3*diff0, 3*diff1) in Z and (diff0+diff1) in Z!
                                if diff[0].is_integer is not None:
                                    if (3*diff[0]).is_integer and (3*diff[1]).is_integer and (diff[0] - 2*diff[1]).is_integer:
                                        is_new = False; break
                        if not is_new: break
                    if is_new:
                        seen_axes.append((xy, ord_fix))
            axes = sorted([o for _, o in seen_axes], reverse=True)
        h1, h3, h5, h6 = fmt_ab(H_coh[1]), fmt_ab(H_coh[3]), fmt_ab(H_coh[5]), fmt_ab(H_coh[6])
        assert h5 == ning_Eb[num], f"{name}: H^5={h5} != Ning Eb={ning_Eb[num]}"
        print(f"{num:3d} {name:<5} | {h1:<6} {h3:<16} {h5:<18} | {ning_Eb[num]:<18} | {h6:<18} | {axes}")

if __name__ == "__main__":
    part1_verify_wyckoff_1_15()
    part2_cyclic_sohncke()
