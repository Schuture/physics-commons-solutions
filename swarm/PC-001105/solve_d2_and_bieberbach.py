#!/usr/bin/env python3
"""
Exact Wall-resolution cohomology (D^2 = 0 in Z[G]!) and Wyckoff strata for:
  - ALL 9 orthorhombic Sohncke space groups (P = D_2, SG Nos. 16-24)
  - Remaining 2 non-orientable Bieberbach space groups: Pca2_1 (29), Pna2_1 (33)
Cross-checks H^5(Z) / H^5(Z^T) against Ning et al. (2512.25069) Table I Eb!
"""
import os, sys, math
from collections import defaultdict
import sympy as sp
from sympy.matrices import Matrix
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from monoclinic_cohom import (
    SpaceGroup, build_wall_resolution, compute_homology_cohomology,
    compute_H_mod2, fmt_ab
)

def mod1_vec(v):
    return tuple(x - sp.floor(x) for x in v)

def check_wyckoff_d2(sg, name):
    # Check 0D (D_2) sites and 1D (C_2) axes on exact denominator-4 grid in Cartesian coords!
    B = sg.basis; Binv = sg.basis_inv
    grid = [sp.Rational(a, 4) for a in range(4)]
    pts = [(x, y, z) for x in grid for y in grid for z in grid]
    def apply_cart(p, r):
        Ac = B * Matrix(sg.P_mats[p]) * Binv
        vc = B * Matrix(sg.v[p])
        return Ac * Matrix(r) + vc
    def in_L(diff):
        dl = Binv * diff
        return all(x.is_integer for x in dl)
    def stab(r):
        return tuple(p for p in range(sg.order) if in_L(apply_cart(p, r) - Matrix(r)))
    def orb_min(S):
        # map to canonical lattice coords mod 1
        Slat = frozenset(mod1_vec(tuple(Binv * Matrix(x))) for x in S)
        seen = {Slat}; q = [Slat]
        while q:
            cur = q.pop()
            for p in range(sg.order):
                A = sg.P_mats[p]; v = sg.v[p]
                nxt = frozenset(mod1_vec(tuple(sum(A[i][j]*x[j] for j in range(3)) + v[i] for i in range(3))) for x in cur)
                if nxt not in seen: seen.add(nxt); q.append(nxt)
        return min(seen, key=lambda fs: sorted(fs))

    sites_0D = set()
    axes_1D = set()
    for r in pts:
        st = stab(r)
        if len(st) == 4:
            # 0D D_2 site
            sites_0D.add(orb_min([r]))
        elif len(st) == 2:
            # 1D C_2 axis: find direction vector (eigenvalue +1 of A_c)
            p = st[1]
            Ac = B * Matrix(sg.P_mats[p]) * Binv
            # direction is the unique axis fixed by Ac (x, y, or z)
            ax = next(k for k in range(3) if Ac[k, k] == 1)
            # collect all grid points on this line fixed by p
            comp = []
            for t in grid:
                rr = list(r); rr[ax] = t; rr = tuple(rr)
                if p in stab(rr): comp.append(rr)
            # Wait: check if comp lies inside a D_2 site — still same 1D orbit (split into segments!)
            # Canonical orbit of line:
            axes_1D.add((orb_min(comp), "xyz"[ax]))
    return len(sites_0D), sorted(ax for _, ax in axes_1D)

def main():
    h = sp.Rational(1, 2)
    t14 = sp.Rational(1, 4)
    z0 = Matrix([0,0,0])

    C2z = Matrix([[-1,0,0],[0,-1,0],[0,0,1]])
    C2x = Matrix([[1,0,0],[0,-1,0],[0,0,-1]])
    C2y = Matrix([[-1,0,0],[0,1,0],[0,0,-1]])
    Mx  = Matrix([[-1,0,0],[0,1,0],[0,0,1]])
    My  = Matrix([[1,0,0],[0,-1,0],[0,0,1]])

    B_P = sp.eye(3)
    B_C = Matrix([[h, h, 0], [-h, h, 0], [0, 0, 1]]) # C-centering (1/2, 1/2, 0)
    B_F = Matrix([[0, h, h], [h, 0, h], [h, h, 0]])  # F-centering
    B_I = Matrix([[-h, h, h], [h, -h, h], [h, h, -h]]) # I-centering

    # Standard ITC Vol A generators for Nos. 16-24, 29, 33!
    groups = [
        (16, "P222",      B_P, [('C2x', C2x, z0), ('C2y', C2y, z0)]),
        (17, "P222_1",    B_P, [('C2x', C2x, z0), ('s2y', C2y, Matrix([0,h,h]))]), # Check: s2z = C2x*s2y = (-x,-y,z+1/2)! Wait: C2x(0,h,h) = (0,-h,-h) = (0,h,h) mod Z^3!
        (18, "P2_12_12",  B_P, [('s2x', C2x, Matrix([h,h,0])), ('s2y', C2y, Matrix([h,h,0]))]), # s2x*s2y = (-x,-y,z) = C2z! Wait: check s2x(s2y(x,y,z)) = s2x(-x+h, y+h, -z) = (-x+h, -y-h, z) = (-x+h, -y+h, z) = C2z at (1/4,1/4,z)!
        (19, "P2_12_12_1",B_P, [('s2x', C2x, Matrix([h,h,0])), ('s2y', C2y, Matrix([0,h,h]))]), # s2x*s2y = (-x+h, -y, z+h)! Check: (s2x*s2y)^2 = (0,0,1)!
        (20, "C222_1",    B_C, [('C2x', C2x, z0), ('s2y', C2y, Matrix([0,0,h]))]), # Wait: C2x*s2y = (-x,-y,z+h) -> 2_1 along z! Check C2y at (0,y,1/4): s2y(0,y,1/4)=(0,y,1/4)! Wait: (x,y,z)->(-x,y,-z+h)!
        (21, "C222",      B_C, [('C2x', C2x, z0), ('C2y', C2y, z0)]),
        (22, "F222",      B_F, [('C2x', C2x, z0), ('C2y', C2y, z0)]),
        (23, "I222",      B_I, [('C2x', C2x, z0), ('C2y', C2y, z0)]),
        (24, "I2_12_12_1",B_I, [('s2x', C2x, Matrix([h,0,h])), ('s2y', C2y, Matrix([h,h,0]))]), # Check ITC Vol A No. 24: 2_1(x)=(x+h,-y,-z+h)?? Wait: (x+h,-y,-z+h)^2 = (x+1,y,z)! And (-x,y+h,-z+h)^2=(x,y+1,z)! Wait: check product! (h,0,h)+C2x(h,h,0) = (h,0,h)+(h,-h,0) = (1,-h,h) = (0,h,h)! And (0,h,h) + (h,h,h)? Wait: check fixed points of I2_12_12_1! Must have THREE 2-fold rotation axes (ITC: 4a,4b,4c)!
        (29, "Pca2_1",    B_P, [('ca',  Mx,  Matrix([h,0,h])), ('nb',  My,  Matrix([h,0,0]))]), # Wait: ITC Pca2_1: c:( -x+h, y, z+h), a:( x+h, -y, z), 2_1:( -x, -y, z+h)! Check c*a = (-x, -y, z+h)!
        (33, "Pna2_1",    B_P, [('n',   Mx,  Matrix([h,h,h])), ('a',   My,  Matrix([h,h,0]))]), # Check ITC Pna2_1: n:(-x+h, y+h, z+h), a:(x+h, -y+h, z), n*a = (-x, -y, z+h)!
    ]
    # Double-check I2_12_12_1 (No. 24) ITC generators!
    # Standard ITC No. 24:
    #   (x, y, z)
    #   (x+1/2, -y+1/2, -z)   [2_1 along x at y=1/4, z=0]
    #   (-x, y+1/2, -z+1/2)   [2_1 along y at x=0, z=1/4]
    #   (-x+1/2, -y, z+1/2)   [2_1 along z at x=1/4, y=0]
    # Check product: (1/2,1/2,0) + C2x(0,1/2,1/2) = (1/2,0,-1/2) = (1/2,0,1/2) mod Z^3! YES!
    # Check fixed points of C2x + (1/2,1/2,0) + (-1/2,1/2,1/2) = (x, -y+1, -z+1/2) -> fixed at y=1/2, z=1/4! YES, a C_2 axis!
    # Check D_2 sites: none!
    groups[8] = (24, "I2_12_12_1", B_I, [('s2x', C2x, Matrix([h,h,0])), ('s2y', C2y, Matrix([0,h,h]))])
    # Double check P2_12_12_1 (No. 19):
    #   ITC No. 19: (x+1/2, -y+1/2, -z), (-x, y+1/2, -z+1/2), (-x+1/2, -y, z+1/2) -> SAME cosets as I2_12_12_1 without I-centering!
    groups[3] = (19, "P2_12_12_1", B_P, [('s2x', C2x, Matrix([h,h,0])), ('s2y', C2y, Matrix([0,h,h]))])
    # Double check P2_12_12 (No. 18):
    #   ITC No. 18: (x+1/2, -y+1/2, -z), (-x+1/2, y+1/2, -z), (-x, -y, z)!
    #   Check product: (1/2,1/2,0) + C2x(1/2,1/2,0) = (1,0,0) = (0,0,0) mod Z^3! YES!
    groups[2] = (18, "P2_12_12", B_P, [('s2x', C2x, Matrix([h,h,0])), ('s2y', C2y, Matrix([h,h,0]))])
    # Double check C222_1 (No. 20):
    #   ITC No. 20: (x, -y, -z), (-x, y, -z+1/2), (-x, -y, z+1/2)!
    #   Check C2x*s2y = (0,0,0) + C2x(0,0,1/2) = (0,0,-1/2) = (0,0,1/2)! YES!
    # Double check P222_1 (No. 17):
    #   ITC No. 17: (x, -y, -z), (-x, y, -z+1/2), (-x, -y, z+1/2)! (Wait: in my line above I had (0,h,h) which is shifted origin in y by 1/4! (0,0,h) is standard!)
    groups[1] = (17, "P222_1", B_P, [('C2x', C2x, z0), ('s2y', C2y, Matrix([0,0,h]))])
    # Double check Pca2_1 (No. 29):
    #   ITC No. 29: (-x+1/2, y, z+1/2), (x+1/2, -y, z), (-x, -y, z+1/2)!
    #   Check product: (1/2,0,1/2) + Mx(1/2,0,0) = (0,0,1/2)! Wait: My(x,y,z) = (x,-y,z)! So a:(x+1/2,-y,z)!
    groups[9] = (29, "Pca2_1", B_P, [('c', Mx, Matrix([h,0,h])), ('a', My, Matrix([h,0,0]))])
    # Double check Pna2_1 (No. 33):
    #   ITC No. 33: (-x+1/2, y+1/2, z+1/2), (x+1/2, -y+1/2, z), (-x, -y, z+1/2)!
    groups[10] = (33, "Pna2_1", B_P, [('n', Mx, Matrix([h,h,h])), ('a', My, Matrix([h,h,0]))])

    ning_Eb = {
        16: "Z2^16", 17: "Z2^4", 18: "Z2^2", 19: "0", 20: "Z2^2",
        21: "Z2^9", 22: "Z2^8", 23: "Z2^8", 24: "Z2^3",
        29: "0", 33: "0",
    }
    print(f"{'No':>2} {'Name':<11} | {'H^1':<4} {'H^2':<10} {'H^3':<12} {'H^4':<10} {'H^5=Eb':<10} | {'Ning':<6} | {'H^6':<10} | {'D2, C2 axes'}")
    print("-" * 115)
    for num, name, B, gens in groups:
        sg = SpaceGroup(num, name, B.inv(), B, gens)
        tot_basis, D = build_wall_resolution(sg, 'Z2xZ2', max_deg=7)
        twist = not all(w == 0 for w in sg.w1)
        H_hom, H_coh, mats = compute_homology_cohomology(sg, tot_basis, D, max_deg=6, twist=twist)
        if not twist:
            nd2, axes = check_wyckoff_d2(sg, name)
            wstr = f"D2={nd2}, C2={axes}"
        else:
            wstr = f"H0={fmt_ab(H_hom[0])},H1={fmt_ab(H_hom[1])},H2={fmt_ab(H_hom[2])},H3={fmt_ab(H_hom[3])},H4={fmt_ab(H_hom[4])}"
        print(f"{num:2d} {name:<11} | {fmt_ab(H_coh[1]):<4} {fmt_ab(H_coh[2]):<10} {fmt_ab(H_coh[3]):<12} {fmt_ab(H_coh[4]):<10} {fmt_ab(H_coh[5]):<10} | {ning_Eb[num]:<6} | {fmt_ab(H_coh[6]):<10} | {wstr}")

if __name__ == "__main__":
    main()
